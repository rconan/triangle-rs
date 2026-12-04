//! A Rust library wrapped around the 2D mesh generator and Delaunay triangulator [Triangle](https://www.cs.cmu.edu/~quake/triangle.html)

use rayon::prelude::*;
use serde::Serialize;
use serde_pickle as pkl;
use std::{error::Error as StdError, fmt, fs::File, path::Path};

mod builder;
mod ffi;
mod locator;
pub use builder::{Builder, Error};
pub use locator::PointLocator;

/// Tolerance of the point-in-triangle test, see [`Delaunay::is_point_inside`]
pub(crate) const POINT_INSIDE_TOLERANCE: f64 = 1e-9;

/// Delaunay triangulation
#[derive(Default, Debug, Serialize)]
pub struct Delaunay {
    /// Triangulation vertices as [x0,y0,x1,y1,...]
    pub points: Vec<f64>,
    /// Indices in `points.chunks(2)`, the first 3 indices correspond to the vertices of the 1st triangle, the next 3 to the 2nd triangle, etc...
    pub point_markers: Vec<i32>,
    pub triangles: Vec<usize>,
    /// List of triangles neighbors: indices in triangles.chunks(3) (3 integers per triangle)
    pub neighbors: Option<Vec<i32>>,
    /// Edges endpoints: indices in points.chunks(2) (2 integers per edge)
    pub edges: Option<Vec<usize>>,
}

impl Delaunay {
    /// Creates a new empty Delaunay triangulation
    pub fn new() -> Self {
        Self {
            points: vec![],
            point_markers: vec![],
            triangles: vec![],
            neighbors: None,
            edges: None,
        }
    }
    /// Returns the `Delaunay` builder
    pub fn builder() -> Builder {
        Builder::new()
    }
    /// Returns the number of vertices
    pub fn n_vertices(&self) -> usize {
        self.points.len() / 2
    }
    /// Returns the number of Delaunay triangles
    pub fn n_triangles(&self) -> usize {
        self.triangles.len() / 3
    }
    /// Returns an iterator over the vertices, each item is a vertex (x,y) coordinates
    pub fn vertex_iter(&self) -> std::slice::Chunks<'_, f64> {
        self.points.chunks(2)
    }
    /// Returns an iterator over mutable vertices, each item is a vertex (x,y) coordinates
    pub fn vertex_iter_mut(&mut self) -> std::slice::ChunksMut<'_, f64> {
        self.points.chunks_mut(2)
    }
    /// Returns a parallel iterator over the vertices, each item is a vertex (x,y) coordinates
    pub fn vertex_par_iter(&self) -> rayon::slice::Chunks<'_, f64> {
        self.points.par_chunks(2)
    }
    /// Returns an iterator over the triangles, each item is the indices of the vertices in `vertex_iter`
    pub fn triangle_iter(&self) -> std::slice::Chunks<'_, usize> {
        self.triangles.chunks(3)
    }
    /// Returns an iterator over mutable triangles, each item is the indices of the vertices in `vertex_iter`
    pub fn triangle_iter_mut(&mut self) -> std::slice::ChunksMut<'_, usize> {
        self.triangles.chunks_mut(3)
    }
    /// Returns a parallel iterator over the triangles, each item is the indices of the vertices in `vertex_iter`
    pub fn triangle_par_iter(&self) -> rayon::slice::Chunks<'_, usize> {
        self.triangles.par_chunks(3)
    }
    /// Gets node x coordinates
    pub fn x(&self) -> Vec<f64> {
        self.vertex_iter().map(|xy| xy[0]).collect()
    }
    /// Gets node y coordinates
    pub fn y(&self) -> Vec<f64> {
        self.vertex_iter().map(|xy| xy[1]).collect()
    }
    /// Returns an iterator over the triangles, each item is the `(x,y)` coordinates of the 3 triangle vertices
    pub fn triangle_vertex_iter(
        &self,
    ) -> impl ExactSizeIterator<Item = [(f64, f64); 3]> + DoubleEndedIterator + '_ {
        self.triangle_iter().map(move |t| {
            [t[0], t[1], t[2]].map(|i| {
                let [x, y] = self.vertex(i);
                (x, y)
            })
        })
    }

    /// Returns the triangle areas
    pub fn triangle_areas(&self) -> Vec<f64> {
        self.triangle_iter()
            .map(|t| self.triangle_area(t))
            .collect()
    }
    /// Returns the area of the triangle with vertex indices `t`
    #[inline]
    fn triangle_area(&self, t: &[usize]) -> f64 {
        let (a, b, c) = (self.vertex(t[0]), self.vertex(t[1]), self.vertex(t[2]));
        0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs()
    }
    /// Returns the area covered by the mesh as the sum of the triangle area
    pub fn area(&self) -> f64 {
        self.triangle_iter()
            .fold(0., |s, t| s + self.triangle_area(t))
    }
    /// Returns the area covered by the mesh as the sum of the Delaunay triangles area
    ///
    /// Same as [`Delaunay::area`]
    pub fn mesh_area(&self) -> f64 {
        self.area()
    }
    pub fn average(&self, vertices: &[[f64; 3]], data: &[f64]) -> f64 {
        self.triangle_iter().fold(0., |s, t| {
            let (a, b, c) = (&vertices[t[0]], &vertices[t[1]], &vertices[t[2]]);
            let ta = 0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs();
            let sa = t.iter().fold(0., |m, i| m + data[*i]) / 3.;
            s + ta * sa
        })
    }
    pub fn average_with<F: Fn(f64) -> f64>(
        &self,
        vertices: &[[f64; 3]],
        data: &[f64],
        f: F,
    ) -> f64 {
        self.triangle_iter().fold(0., |s, t| {
            let (a, b, c) = (&vertices[t[0]], &vertices[t[1]], &vertices[t[2]]);
            let ta = 0.5 * ((a[0] - c[0]) * (b[1] - a[1]) - (a[0] - b[0]) * (c[1] - a[1])).abs();
            let sa = t.iter().fold(0., |m, i| m + f(data[*i])) / 3.;
            s + ta * sa
        })
    }
    /// Returns the dot product of two vector `a` and `b` sampled on the Delaunay mesh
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
    /// Returns the `(x,y)` coordinates of the vertex with index `i` in `vertex_iter`
    #[inline]
    fn vertex(&self, i: usize) -> [f64; 2] {
        [self.points[2 * i], self.points[2 * i + 1]]
    }
    /// Returns true if `point` is inside (or on the boundary of) the triangle with vertex indices `triangle`
    ///
    /// The triangle vertices are assumed counter-clockwise, as output by Triangle.
    /// A point outside an edge is still considered inside if the cross product of the edge with
    /// the vector from the edge origin to the point is above `-POINT_INSIDE_TOLERANCE`.
    #[inline]
    pub(crate) fn triangle_contains(&self, point: &[f64], triangle: &[usize]) -> bool {
        for i in 0..3 {
            let vi = self.vertex(triangle[i]);
            let vj = self.vertex(triangle[(i + 1) % 3]);
            let d = (vj[0] - vi[0]) * (point[1] - vi[1]) - (vj[1] - vi[1]) * (point[0] - vi[0]);
            if d < 0. && d.abs() > POINT_INSIDE_TOLERANCE {
                return false;
            }
        }
        true
    }
    /// Returns the vertex indices of the triangle with index `triangle_id` in `triangle_iter`
    #[inline]
    fn triangle(&self, triangle_id: usize) -> &[usize] {
        &self.triangles[3 * triangle_id..3 * triangle_id + 3]
    }
    /// Returns true if a point `[x,y]` is inside the triangle given by its index (`triangle_id`) in `triangles_iter`, otherwise returns false
    pub fn is_point_inside(&self, point: &[f64], triangle_id: usize) -> bool {
        self.triangle_contains(point, self.triangle(triangle_id))
    }
    /// Finds the index of the triangle in `triangles_iter` that contains the given point `[x,y]`
    ///
    /// If the point is on an edge or a vertex shared by several triangles, the lowest index is returned.
    /// This is a linear search over all the triangles: for many queries on the same mesh,
    /// use a [`PointLocator`] (see [`Delaunay::point_locator`]).
    pub fn which_contains_point(&self, point: &[f64]) -> Option<usize> {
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
    /// Returns the barycentric coordinates of a point `[x,y]` with respect to the triangle that contains it
    ///
    /// The triangle that contains the point is specified with the indices `triangle_ids` in `vertex_iter` of the triangle vertices
    pub fn point_into_barycentric(&self, point: &[f64], triangle_ids: &[usize]) -> [f64; 3] {
        let v = [
            self.vertex(triangle_ids[0]),
            self.vertex(triangle_ids[1]),
            self.vertex(triangle_ids[2]),
        ];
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
    /// Linearly interpolates at a given point `[x,y]`, values `val_at_vertices` at the Delaunay mesh vertices
    ///
    /// The linear interpolation is based on the barycentric coordinates of the point.
    /// Returns NaN if the point is outside the mesh.
    /// For many queries on the same mesh, use a [`PointLocator`] (see [`Delaunay::point_locator`]).
    pub fn barycentric_interpolation(&self, point: &[f64], val_at_vertices: &[f64]) -> f64 {
        match self.which_contains_point(point) {
            Some(tid) => self.interpolate_in(tid, point, val_at_vertices),
            None => f64::NAN,
        }
    }
    /// Barycentric interpolation of `val_at_vertices` at `point` inside triangle `tid`
    #[inline]
    pub(crate) fn interpolate_in(&self, tid: usize, point: &[f64], val_at_vertices: &[f64]) -> f64 {
        let triangle_ids = self.triangle(tid);
        self.point_into_barycentric(point, triangle_ids)
            .iter()
            .zip(triangle_ids.iter().map(|&i| val_at_vertices[i]))
            .fold(0., |a, (w, v)| a + w * v)
    }
    /*
    pub fn linear_interpolation(&self, point: &[f64], val_at_points: &[f64]) -> f64 {
        match self.contain_point(point) {
            Some(tid) => {
                println!("Triangle #{}", tid);
                let ipts = self.triangles[tid].clone();
                let mut wgts = vec![0f64; 3];
                for i in 0..3 {
                    //let j = if i + 1 == 3 { 0 } else { i + 1 };
                    //let k = if i + 2 == 3 { 0 } else { i + 2 };
                    let j = (i + 1) % 3;
                    let k = (i + 2) % 3;
                    wgts[k] = (self.points[ipts[j]][0] - self.points[ipts[i]][0])
                        * (point[1] - self.points[ipts[i]][1])
                        - (self.points[ipts[j]][1] - self.points[ipts[i]][1])
                            * (point[0] - self.points[ipts[i]][0]);
                }
                println!("weights: {:?}", wgts);
                let sum: f64 = wgts.iter().sum();
                let values: Vec<f64> = ipts.iter().map(|k| val_at_points[*k]).collect();
                println!("values: {:?}", values);
                wgts.iter()
                    .zip(values.iter())
                    .fold(0f64, |a, (w, v)| a + w * v / sum)
            }
            None => f64::NAN,
        }
    }
     */
    pub fn dump<T: AsRef<Path>>(&self, filename: T) -> Result<(), Box<dyn StdError>> {
        pkl::to_writer(&mut File::create(filename)?, self, true)?;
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

pub enum TriangulateIO {
    Points(Vec<f64>),
}

/*
impl TriPlot for Delaunay {
    fn mesh<'a, D: DrawingBackend>(
        &self,
        x: &[f64],
        y: &[f64],
        color: [u8; 3],
        chart: &mut ChartContext<'a, D, Cartesian2d<RangedCoordf64, RangedCoordf64>>,
    ) -> &Self {
        let color = RGBColor(color[0], color[1], color[2]);
        self.triangle_iter()
            .map(|t| t.iter().map(|&i| (x[i], y[i])).collect::<Vec<(f64, f64)>>())
            .for_each(|v| {
                chart
                    .draw_series(LineSeries::new(
                        v.iter().cycle().take(4).map(|(x, y)| (*x, *y)),
                        &color,
                    ))
                    .unwrap();
            });
        self
    }
    fn map<'a, D: DrawingBackend>(
        &self,
        _x: &[f64],
        _y: &[f64],
        _z: &[f64],
        _chart: &mut ChartContext<'a, D, Cartesian2d<RangedCoordf64, RangedCoordf64>>,
    ) -> &Self {
        self
    }
    fn heatmap(
        &self,
        _x: &[f64],
        _y: &[f64],
        _z: &[f64],
        _range: Range<f64>,
        _config: Option<Config>,
    ) -> Result<(), Box<dyn StdError>> {
        Ok(())
    }
}
 */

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
            let sa = t.iter().fold(0., |m, i| m + v_a[*i]) / 3 as f64;
            let sb = t.iter().fold(0., |m, i| m + v_b[*i]) / 3 as f64;
            s + ta * sa * sb
        }) / reference_area(tri)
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
                let points: Vec<f64> = (0..2 * n).map(|_| 2. * lcg(&mut seed) - 1.).collect();
                Builder::from(points).build().unwrap()
            })
            .collect();
        meshes.push(
            Builder::new()
                .add_polygon(&[1., 1., -1., 1., -1., -1., 1., -1.])
                .add_polygon(&[0.5, 0., 0., 0.5, -0.5, 0., 0., -0.5])
                .add_holes(0., 0.)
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
            assert_eq!(tri.mesh_area().to_bits(), reference_area(&tri).to_bits());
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
            let new: Vec<[(f64, f64); 3]> = iter.collect();
            assert_eq!(new.len(), reference.len());
            for (a, b) in new.iter().zip(&reference) {
                assert_eq!(&a[..], &b[..]);
            }
            let last = tri.triangle_vertex_iter().next_back();
            assert_eq!(last, new.last().copied());
        }
    }
}
