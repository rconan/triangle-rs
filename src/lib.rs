//! A Rust library wrapped around the 2D mesh generator and Delaunay triangulator [Triangle](https://www.cs.cmu.edu/~quake/triangle.html)
//!
//! # License
//!
//! The Rust code is under the MIT license. Triangle's C source, which is compiled into
//! every program that uses this crate, is under
//! [Triangle's own license](https://github.com/rconan/triangle-rs/blob/main/LICENSE-TRIANGLE):
//! it may only be redistributed free of charge, and **distributing it as part of a commercial
//! system requires an arrangement with Triangle's author**. Private, research and
//! institutional use is free.
//!
//! # Features
//!
//! - `rayon` (default): parallel iterators `Delaunay::vertex_par_iter` and `Delaunay::triangle_par_iter`
//! - `pickle` (default): `Delaunay::dump` to a Python pickle file; enables `serde`
//! - `serde`: `Serialize` and `Deserialize` for [`Delaunay`]

#[cfg(feature = "rayon")]
use rayon::prelude::*;
use std::fmt;

mod builder;
mod ffi;
mod locator;
pub use builder::{Builder, Error};
pub use locator::PointLocator;

/// Tolerance of the point-in-triangle test, see [`Delaunay::is_point_inside`]
pub(crate) const POINT_INSIDE_TOLERANCE: f64 = 1e-9;

/// Delaunay triangulation
#[derive(Default, Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Delaunay {
    /// Vertices `[x, y]`
    pub points: Vec<[f64; 2]>,
    /// Vertex boundary markers (one per vertex, empty with the `B` switch):
    /// 1 for vertices on the mesh boundary or a segment, 0 otherwise
    pub point_markers: Vec<i32>,
    /// Triangles, as the indices in `points` of their 3 vertices, counter-clockwise
    pub triangles: Vec<[usize; 3]>,
    /// Neighbors of each triangle, as indices in `triangles` (`None` on the mesh boundary);
    /// neighbor `k` is opposite vertex `k`. Computed with [`Builder::neighbors`].
    pub neighbors: Option<Vec<[Option<usize>; 3]>>,
    /// Edges, as the indices in `points` of their 2 endpoints. Computed with [`Builder::edges`].
    ///
    /// Each edge appears once, but the order of the edges and of their endpoints depends on
    /// where Triangle's memory was allocated, so it may differ between two builds of the same mesh.
    pub edges: Option<Vec<[usize; 2]>>,
}

impl Delaunay {
    /// Creates a new empty Delaunay triangulation
    pub fn new() -> Self {
        Self::default()
    }
    /// Returns the `Delaunay` builder
    pub fn builder() -> Builder {
        Builder::new()
    }
    /// Returns the number of vertices
    pub fn n_vertices(&self) -> usize {
        self.points.len()
    }
    /// Returns the number of Delaunay triangles
    pub fn n_triangles(&self) -> usize {
        self.triangles.len()
    }
    /// Returns an iterator over the vertices `[x, y]`
    pub fn vertex_iter(&self) -> std::slice::Iter<'_, [f64; 2]> {
        self.points.iter()
    }
    /// Returns an iterator over mutable vertices `[x, y]`
    pub fn vertex_iter_mut(&mut self) -> std::slice::IterMut<'_, [f64; 2]> {
        self.points.iter_mut()
    }
    #[cfg(feature = "rayon")]
    /// Returns a parallel iterator over the vertices `[x, y]`
    ///
    /// Requires the `rayon` feature (on by default).
    pub fn vertex_par_iter(&self) -> rayon::slice::Iter<'_, [f64; 2]> {
        self.points.par_iter()
    }
    /// Returns an iterator over the triangles, each item is the indices of the vertices in `points`
    pub fn triangle_iter(&self) -> std::slice::Iter<'_, [usize; 3]> {
        self.triangles.iter()
    }
    /// Returns an iterator over mutable triangles, each item is the indices of the vertices in `points`
    pub fn triangle_iter_mut(&mut self) -> std::slice::IterMut<'_, [usize; 3]> {
        self.triangles.iter_mut()
    }
    #[cfg(feature = "rayon")]
    /// Returns a parallel iterator over the triangles, each item is the indices of the vertices in `points`
    ///
    /// Requires the `rayon` feature (on by default).
    pub fn triangle_par_iter(&self) -> rayon::slice::Iter<'_, [usize; 3]> {
        self.triangles.par_iter()
    }
    /// Gets node x coordinates
    pub fn x(&self) -> Vec<f64> {
        self.vertex_iter().map(|xy| xy[0]).collect()
    }
    /// Gets node y coordinates
    pub fn y(&self) -> Vec<f64> {
        self.vertex_iter().map(|xy| xy[1]).collect()
    }
    /// Returns an iterator over the triangles, each item is the `[x, y]` coordinates of the 3 triangle vertices
    pub fn triangle_vertex_iter(
        &self,
    ) -> impl ExactSizeIterator<Item = [[f64; 2]; 3]> + DoubleEndedIterator + '_ {
        self.triangle_iter().map(move |t| t.map(|i| self.points[i]))
    }

    /// Returns the triangle areas
    pub fn triangle_areas(&self) -> Vec<f64> {
        self.triangle_iter()
            .map(|t| self.triangle_area(t))
            .collect()
    }
    /// Returns the area of the triangle with vertex indices `t`
    #[inline]
    fn triangle_area(&self, t: &[usize; 3]) -> f64 {
        let [a, b, c] = t.map(|i| self.points[i]);
        0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs()
    }
    /// Returns the area covered by the mesh as the sum of the triangle area
    pub fn area(&self) -> f64 {
        self.triangle_iter()
            .fold(0., |s, t| s + self.triangle_area(t))
    }
    /// Returns the integral over the mesh of the piecewise-linear function with values `data` at the vertices
    ///
    /// The integral is the sum over the triangles of the triangle area times the mean of `data` at its
    /// 3 vertices, which is exact for piecewise-linear data.
    ///
    /// # Panics
    /// If `data` does not have one value per vertex.
    pub fn integral(&self, data: &[f64]) -> f64 {
        self.integral_with(data, |x| x)
    }
    /// Returns the integral over the mesh of the piecewise-linear function with values `f(data)` at the vertices
    ///
    /// Same as [`integral`](Delaunay::integral) with `f` applied to `data`, without allocating.
    ///
    /// # Panics
    /// If `data` does not have one value per vertex.
    pub fn integral_with<F: Fn(f64) -> f64>(&self, data: &[f64], f: F) -> f64 {
        assert_eq!(data.len(), self.n_vertices());
        self.triangle_iter().fold(0., |s, t| {
            let ta = self.triangle_area(t);
            let sa = t.iter().fold(0., |m, i| m + f(data[*i])) / 3.;
            s + ta * sa
        })
    }
    /// Returns the mean over the mesh of the piecewise-linear function with values `data` at the vertices
    ///
    /// This is the [`integral`](Delaunay::integral) divided by the mesh [`area`](Delaunay::area).
    ///
    /// # Panics
    /// If `data` does not have one value per vertex.
    pub fn average(&self, data: &[f64]) -> f64 {
        self.average_with(data, |x| x)
    }
    /// Returns the mean over the mesh of the piecewise-linear function with values `f(data)` at the vertices
    ///
    /// Same as [`average`](Delaunay::average) with `f` applied to `data`, without allocating.
    /// For example, `average_with(data, |x| x * x).sqrt()` is the RMS of `data`.
    ///
    /// # Panics
    /// If `data` does not have one value per vertex.
    pub fn average_with<F: Fn(f64) -> f64>(&self, data: &[f64], f: F) -> f64 {
        assert_eq!(data.len(), self.n_vertices());
        let (integral, area) = self.triangle_iter().fold((0., 0.), |(s, area), t| {
            let ta = self.triangle_area(t);
            let sa = t.iter().fold(0., |m, i| m + f(data[*i])) / 3.;
            (s + ta * sa, area + ta)
        });
        integral / area
    }
    /// Returns the mean over the mesh of the product of the piecewise-linear functions with
    /// values `v_a` and `v_b` at the vertices
    ///
    /// Each triangle contributes its area times the product of the means of `v_a` and `v_b`
    /// at its 3 vertices; the sum is divided by the mesh [`area`](Delaunay::area).
    ///
    /// # Panics
    /// If `v_a` or `v_b` does not have one value per vertex.
    pub fn dot(&self, v_a: &[f64], v_b: &[f64]) -> f64 {
        assert_eq!(v_a.len(), self.n_vertices());
        assert_eq!(v_b.len(), self.n_vertices());
        // Mesh area summed in the same pass, in the same order as `area()`
        let (dot, area) = self.triangle_iter().fold((0., 0.), |(s, area), t| {
            let ta = self.triangle_area(t);
            let sa = t.iter().fold(0., |m, i| m + v_a[*i]) / 3.;
            let sb = t.iter().fold(0., |m, i| m + v_b[*i]) / 3.;
            (s + ta * sa * sb, area + ta)
        });
        dot / area
    }
    /// Returns true if `point` is inside (or on the boundary of) the triangle with vertex indices `triangle`
    ///
    /// The triangle vertices are assumed counter-clockwise, as output by Triangle.
    /// A point outside an edge is still considered inside if the cross product of the edge with
    /// the vector from the edge origin to the point is above `-POINT_INSIDE_TOLERANCE`.
    #[inline]
    pub(crate) fn triangle_contains(&self, point: [f64; 2], triangle: &[usize; 3]) -> bool {
        for i in 0..3 {
            let vi = self.points[triangle[i]];
            let vj = self.points[triangle[(i + 1) % 3]];
            let d = (vj[0] - vi[0]) * (point[1] - vi[1]) - (vj[1] - vi[1]) * (point[0] - vi[0]);
            if d < 0. && d.abs() > POINT_INSIDE_TOLERANCE {
                return false;
            }
        }
        true
    }
    /// Returns true if `point` is inside the triangle with index `triangle_id` in `triangles`
    ///
    /// Points on the triangle edges, or outside by less than a small tolerance, are inside.
    pub fn is_point_inside(&self, point: [f64; 2], triangle_id: usize) -> bool {
        self.triangle_contains(point, &self.triangles[triangle_id])
    }
    /// Finds the index in `triangles` of the triangle that contains `point`
    ///
    /// If the point is on an edge or a vertex shared by several triangles, the lowest index is returned.
    /// This is a linear search over all the triangles: for many queries on the same mesh,
    /// use a [`PointLocator`] (see [`Delaunay::point_locator`]).
    pub fn which_contains_point(&self, point: [f64; 2]) -> Option<usize> {
        self.triangle_iter()
            .position(|triangle| self.triangle_contains(point, triangle))
    }
    /// Returns a [`PointLocator`] for fast repeated [`which_contains_point`](Delaunay::which_contains_point)
    /// and [`barycentric_interpolation`](Delaunay::barycentric_interpolation) queries
    ///
    /// Building the locator costs about as much as a few linear searches.
    pub fn point_locator(&self) -> PointLocator<'_> {
        PointLocator::new(self)
    }
    /// Returns the barycentric coordinates of `point` with respect to the triangle with vertex indices `triangle`
    pub fn point_into_barycentric(&self, point: [f64; 2], triangle: [usize; 3]) -> [f64; 3] {
        let v = triangle.map(|i| self.points[i]);
        let area =
            (v[1][1] - v[2][1]) * (v[0][0] - v[2][0]) + (v[2][0] - v[1][0]) * (v[0][1] - v[2][1]);
        let w0 = ((v[1][1] - v[2][1]) * (point[0] - v[2][0])
            + (v[2][0] - v[1][0]) * (point[1] - v[2][1]))
            / area;
        let w1 = ((v[2][1] - v[0][1]) * (point[0] - v[2][0])
            + (v[0][0] - v[2][0]) * (point[1] - v[2][1]))
            / area;
        [w0, w1, 1. - w0 - w1]
    }
    /// Linearly interpolates at `point` the values `val_at_vertices` at the mesh vertices
    ///
    /// The linear interpolation is based on the barycentric coordinates of the point.
    /// Returns NaN if the point is outside the mesh.
    /// For many queries on the same mesh, use a [`PointLocator`] (see [`Delaunay::point_locator`]).
    pub fn barycentric_interpolation(&self, point: [f64; 2], val_at_vertices: &[f64]) -> f64 {
        match self.which_contains_point(point) {
            Some(tid) => self.interpolate_in(tid, point, val_at_vertices),
            None => f64::NAN,
        }
    }
    /// Barycentric interpolation of `val_at_vertices` at `point` inside triangle `tid`
    #[inline]
    pub(crate) fn interpolate_in(
        &self,
        tid: usize,
        point: [f64; 2],
        val_at_vertices: &[f64],
    ) -> f64 {
        let triangle = self.triangles[tid];
        self.point_into_barycentric(point, triangle)
            .iter()
            .zip(triangle.iter().map(|&i| val_at_vertices[i]))
            .fold(0., |a, (w, v)| a + w * v)
    }
    #[cfg(feature = "pickle")]
    /// Writes the triangulation to `filename` in Python pickle format
    ///
    /// The pickle is a dictionary with the [`Delaunay`] field names as keys: lists of
    /// `(x, y)` points, of `(i, j, k)` triangles, etc., and `None` for absent values.
    /// Requires the `pickle` feature (on by default).
    pub fn dump<T: AsRef<std::path::Path>>(
        &self,
        filename: T,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mut file = std::io::BufWriter::new(std::fs::File::create(filename)?);
        serde_pickle::to_writer(&mut file, self, serde_pickle::SerOptions::new())?;
        std::io::Write::flush(&mut file)?;
        Ok(())
    }
}

impl fmt::Display for Delaunay {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let areas = self.triangle_areas();
        let areas_min = areas.iter().cloned().fold(f64::INFINITY, f64::min);
        let areas_max = areas.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let areas_sum = areas.iter().sum::<f64>();
        let areas_mean = areas_sum / areas.len() as f64;
        write!(
            f,
            r#"Delaunay triangulation:
 - vertices: {}
 - triangles: {}
 - triangles area: 
   - min : {:.6}
   - max : {:.6}
   - mean: {:.6}
   - sum : {:.6}"#,
            self.n_vertices(),
            self.n_triangles(),
            areas_min,
            areas_max,
            areas_mean,
            areas_sum
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `triangle_areas`, `area` and `dot` before 0.2.4, kept as references
    fn reference_triangle_areas(tri: &Delaunay) -> Vec<f64> {
        let vertices: Vec<Vec<f64>> = tri.vertex_iter().map(|x| x.to_vec()).collect();
        tri.triangle_iter()
            .map(|t| {
                let (a, b, c) = (&vertices[t[0]], &vertices[t[1]], &vertices[t[2]]);
                0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs()
            })
            .collect()
    }
    fn reference_area(tri: &Delaunay) -> f64 {
        let vertices: Vec<Vec<f64>> = tri.vertex_iter().map(|x| x.to_vec()).collect();
        tri.triangle_iter().fold(0., |s, t| {
            let (a, b, c) = (&vertices[t[0]], &vertices[t[1]], &vertices[t[2]]);
            s + 0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs()
        })
    }
    fn reference_dot(tri: &Delaunay, v_a: &[f64], v_b: &[f64]) -> f64 {
        let vertices: Vec<Vec<f64>> = tri.vertex_iter().map(|x| x.to_vec()).collect();
        tri.triangle_iter().fold(0., |s, t| {
            let (a, b, c) = (&vertices[t[0]], &vertices[t[1]], &vertices[t[2]]);
            let ta = 0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs();
            let sa = t.iter().fold(0., |m, i| m + v_a[*i]) / 3.;
            let sb = t.iter().fold(0., |m, i| m + v_b[*i]) / 3.;
            s + ta * sa * sb
        }) / reference_area(tri)
    }

    /// `average` before 0.3.0 (an integral, with the areas of separate `[x, y, z]` vertices)
    fn reference_average(vertices: &[[f64; 3]], tri: &Delaunay, data: &[f64]) -> f64 {
        tri.triangle_iter().fold(0., |s, t| {
            let (a, b, c) = (&vertices[t[0]], &vertices[t[1]], &vertices[t[2]]);
            let ta = 0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs();
            let sa = t.iter().fold(0., |m, i| m + data[*i]) / 3.;
            s + ta * sa
        })
    }

    /// Deterministic pseudo-random numbers in [0, 1)
    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }

    fn meshes() -> Vec<Delaunay> {
        let mut seed = 11;
        let mut meshes: Vec<Delaunay> = [3, 100, 20_000]
            .iter()
            .map(|&n| {
                let points: Vec<[f64; 2]> = (0..n)
                    .map(|_| [2. * lcg(&mut seed) - 1., 2. * lcg(&mut seed) - 1.])
                    .collect();
                Builder::from(points).build().unwrap()
            })
            .collect();
        meshes.push(
            Builder::new()
                .add_polygon(&[[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]])
                .add_polygon(&[[0.5, 0.], [0., 0.5], [-0.5, 0.], [0., -0.5]])
                .add_hole([0., 0.])
                .min_angle(20.)
                .max_area(0.001)
                .conforming_delaunay(true)
                .build()
                .unwrap(),
        );
        meshes
    }

    #[test]
    fn areas_match_reference_exactly() {
        for tri in meshes() {
            let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(
                bits(&tri.triangle_areas()),
                bits(&reference_triangle_areas(&tri))
            );
            assert_eq!(tri.area().to_bits(), reference_area(&tri).to_bits());
        }
    }

    #[test]
    fn dot_matches_reference_exactly() {
        let mut seed = 12;
        for tri in meshes() {
            let n = tri.n_vertices();
            let a: Vec<f64> = (0..n).map(|_| lcg(&mut seed) - 0.5).collect();
            let b: Vec<f64> = (0..n).map(|_| lcg(&mut seed) - 0.5).collect();
            assert_eq!(
                tri.dot(&a, &b).to_bits(),
                reference_dot(&tri, &a, &b).to_bits()
            );
            // Constant vectors: dot(1, c) = c over the mesh
            let ones = vec![1.; n];
            let twos = vec![2.; n];
            assert!((tri.dot(&ones, &twos) - 2.).abs() < 1e-12);
        }
    }

    #[test]
    fn triangle_vertex_iter_matches_reference() {
        for tri in meshes() {
            // Implementation before 0.3.0
            let (x, y) = (tri.x(), tri.y());
            let reference: Vec<Vec<(f64, f64)>> = tri
                .triangle_iter()
                .map(|t| t.iter().map(|&i| (x[i], y[i])).collect())
                .collect();
            let iter = tri.triangle_vertex_iter();
            assert_eq!(iter.len(), tri.n_triangles());
            let new: Vec<[[f64; 2]; 3]> = iter.collect();
            assert_eq!(new.len(), reference.len());
            for (a, b) in new.iter().zip(&reference) {
                let a: Vec<(f64, f64)> = a.iter().map(|&[x, y]| (x, y)).collect();
                assert_eq!(&a, b);
            }
            let last = tri.triangle_vertex_iter().next_back();
            assert_eq!(last, new.last().copied());
        }
    }

    #[test]
    fn integral_matches_reference_exactly() {
        let mut seed = 13;
        for tri in meshes() {
            let n = tri.n_vertices();
            let data: Vec<f64> = (0..n).map(|_| lcg(&mut seed) - 0.5).collect();
            let vertices: Vec<[f64; 3]> = tri.vertex_iter().map(|&[x, y]| [x, y, 0.]).collect();
            let reference = reference_average(&vertices, &tri, &data);
            assert_eq!(tri.integral(&data).to_bits(), reference.to_bits());
            let squared: Vec<f64> = data.iter().map(|x| x * x).collect();
            assert_eq!(
                tri.integral_with(&data, |x| x * x).to_bits(),
                reference_average(&vertices, &tri, &squared).to_bits()
            );
            assert_eq!(
                tri.average(&data).to_bits(),
                (reference / reference_area(&tri)).to_bits()
            );
        }
    }

    #[test]
    fn integral_of_linear_function() {
        for tri in meshes() {
            let ones = vec![1.; tri.n_vertices()];
            assert!((tri.integral(&ones) - tri.area()).abs() < 1e-12);
            assert!((tri.average(&ones) - 1.).abs() < 1e-12);
            assert!((tri.average_with(&ones, |_| 4.) - 4.).abs() < 1e-12);
        }
        // f(x, y) = 1 + 2x - 3y over the square with a diamond hole, both centred on the
        // origin: the means of x and y vanish, and the area is 4 - 0.5
        let tri = meshes().pop().unwrap();
        let data: Vec<f64> = tri
            .vertex_iter()
            .map(|&[x, y]| 1. + 2. * x - 3. * y)
            .collect();
        assert!((tri.average(&data) - 1.).abs() < 1e-9);
        assert!((tri.integral(&data) - 3.5).abs() < 1e-9);
    }

    #[cfg(feature = "pickle")]
    #[test]
    fn dump_round_trip() {
        let tri = Builder::new()
            .add_polygon(&[[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]])
            .max_area(0.1)
            .neighbors(true)
            .build()
            .unwrap();
        let path = std::env::temp_dir().join(format!("triangle-rs-{}.pkl", std::process::id()));
        tri.dump(&path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        let back: Delaunay = serde_pickle::from_slice(&bytes, Default::default()).unwrap();
        assert_eq!(back, tri);
    }
}
