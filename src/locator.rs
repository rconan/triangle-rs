//! Fast point location in a [`Delaunay`] mesh

use crate::{Delaunay, POINT_INSIDE_TOLERANCE};

/// Triangles covering more grid cells than this are checked on every query instead
const MAX_CELLS_PER_TRIANGLE: usize = 256;
/// Upper bound on the number of grid cells
const MAX_CELLS: usize = 1 << 24;

/// Point locator for a [`Delaunay`] mesh
///
/// Buckets the triangles into a uniform grid so that each query only tests the few triangles
/// overlapping the cell of the query point, instead of all of them.
/// Queries give exactly the same results as [`Delaunay::which_contains_point`] and
/// [`Delaunay::barycentric_interpolation`], including the lowest-index rule for points on shared
/// edges and the tolerance of [`Delaunay::is_point_inside`].
///
/// ```
/// use triangle_rs::Builder;
///
/// let tri = Builder::from(vec![[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
///     .build()
///     .unwrap();
/// let locator = tri.point_locator();
/// assert!(locator.which_contains_point([0.25, 0.25]).is_some());
/// assert_eq!(locator.which_contains_point([2., 2.]), None);
/// let z = [0., 1., 2., 3.]; // z = x + 2y at the vertices
/// assert!((locator.barycentric_interpolation([0.5, 0.25], &z) - 1.).abs() < 1e-12);
/// ```
#[derive(Debug, Clone)]
pub struct PointLocator<'a> {
    mesh: &'a Delaunay,
    origin: [f64; 2],
    inv_cell_size: [f64; 2],
    n_cells: [usize; 2],
    /// `cells[offsets[c]..offsets[c + 1]]` are the triangles overlapping cell `c`, in increasing order
    offsets: Vec<usize>,
    cells: Vec<usize>,
    /// Triangles not stored in the grid (degenerate or very large), in increasing order
    always_checked: Vec<usize>,
}

impl<'a> PointLocator<'a> {
    /// Builds the locator for `mesh`
    pub fn new(mesh: &'a Delaunay) -> Self {
        let n_triangles = mesh.n_triangles();
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for p in mesh.vertex_iter() {
            for k in 0..2 {
                if p[k].is_finite() {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
        if n_triangles == 0 || !(lo[0] <= hi[0] && lo[1] <= hi[1]) {
            return Self {
                mesh,
                origin: [0.; 2],
                inv_cell_size: [0.; 2],
                n_cells: [1, 1],
                offsets: vec![0, 0],
                cells: vec![],
                always_checked: (0..n_triangles).collect(),
            };
        }

        // About one cell per triangle, with square-ish cells
        let width = [hi[0] - lo[0], hi[1] - lo[1]];
        let target = n_triangles.min(MAX_CELLS) as f64;
        let n_cells = match (width[0] > 0., width[1] > 0.) {
            (true, true) => {
                let nx = (target * width[0] / width[1])
                    .sqrt()
                    .ceil()
                    .clamp(1., target);
                [nx as usize, (target / nx).ceil().max(1.) as usize]
            }
            (true, false) => [target as usize, 1],
            (false, true) => [1, target as usize],
            (false, false) => [1, 1],
        };
        let inv_cell_size = [0, 1].map(|k| {
            if width[k] > 0. {
                n_cells[k] as f64 / width[k]
            } else {
                0.
            }
        });
        let cell_size = [0, 1].map(|k| width[k] / n_cells[k] as f64);
        let scale = lo.iter().chain(hi.iter()).fold(0f64, |m, x| m.max(x.abs()));
        // Margin for floating point rounding in the point-in-triangle test
        let pad = 1e-6 * cell_size[0].max(cell_size[1]) + 64. * f64::EPSILON * scale;

        let mut locator = Self {
            mesh,
            origin: lo,
            inv_cell_size,
            n_cells,
            offsets: vec![0; n_cells[0] * n_cells[1] + 1],
            cells: vec![],
            always_checked: vec![],
        };

        // Range of cells overlapped by each triangle, or None if it is checked on every query
        let ranges: Vec<Option<[usize; 4]>> = mesh
            .triangle_iter()
            .map(|t| {
                let [x0, x1, y0, y1] = tolerance_bounds(mesh, t)?;
                let (i0, i1) = (locator.cell(x0 - pad, 0), locator.cell(x1 + pad, 0));
                let (j0, j1) = (locator.cell(y0 - pad, 1), locator.cell(y1 + pad, 1));
                if (i1 - i0 + 1) * (j1 - j0 + 1) > MAX_CELLS_PER_TRIANGLE {
                    None
                } else {
                    Some([i0, i1, j0, j1])
                }
            })
            .collect();

        // Compressed sparse rows: count, prefix sum, fill (in increasing triangle order)
        for range in &ranges {
            if let Some([i0, i1, j0, j1]) = *range {
                for j in j0..=j1 {
                    for i in i0..=i1 {
                        locator.offsets[j * n_cells[0] + i + 1] += 1;
                    }
                }
            }
        }
        for c in 1..locator.offsets.len() {
            locator.offsets[c] += locator.offsets[c - 1];
        }
        let mut next = locator.offsets.clone();
        locator.cells = vec![0; *locator.offsets.last().unwrap()];
        for (k, range) in ranges.iter().enumerate() {
            match *range {
                Some([i0, i1, j0, j1]) => {
                    for j in j0..=j1 {
                        for i in i0..=i1 {
                            let c = j * n_cells[0] + i;
                            locator.cells[next[c]] = k;
                            next[c] += 1;
                        }
                    }
                }
                None => locator.always_checked.push(k),
            }
        }
        locator
    }

    /// Grid cell index along `axis` of coordinate `x`, clamped to the grid
    #[inline]
    fn cell(&self, x: f64, axis: usize) -> usize {
        let f = ((x - self.origin[axis]) * self.inv_cell_size[axis]).floor();
        if f > 0. {
            (f as usize).min(self.n_cells[axis] - 1)
        } else {
            0
        }
    }

    /// Finds the index in `triangles` of the triangle that contains `point`
    ///
    /// Same result as [`Delaunay::which_contains_point`]
    pub fn which_contains_point(&self, point: [f64; 2]) -> Option<usize> {
        if !(point[0].is_finite() && point[1].is_finite()) {
            return self.mesh.which_contains_point(point);
        }
        let c = self.cell(point[1], 1) * self.n_cells[0] + self.cell(point[0], 0);
        let contains = |&&k: &&usize| self.mesh.is_point_inside(point, k);
        let in_grid = self.cells[self.offsets[c]..self.offsets[c + 1]]
            .iter()
            .find(contains);
        let in_list = self.always_checked.iter().find(contains);
        match (in_grid, in_list) {
            (Some(&a), Some(&b)) => Some(a.min(b)),
            (a, b) => a.or(b).copied(),
        }
    }

    /// Linearly interpolates at `point` the values `val_at_vertices` at the mesh vertices
    ///
    /// Same result as [`Delaunay::barycentric_interpolation`]: NaN if the point is outside the mesh
    pub fn barycentric_interpolation(&self, point: [f64; 2], val_at_vertices: &[f64]) -> f64 {
        match self.which_contains_point(point) {
            Some(tid) => self.mesh.interpolate_in(tid, point, val_at_vertices),
            None => f64::NAN,
        }
    }

    /// Returns the mesh the locator was built for
    pub fn mesh(&self) -> &'a Delaunay {
        self.mesh
    }
}

/// Bounding box `[xmin, xmax, ymin, ymax]` of all the points that
/// [`Delaunay::is_point_inside`] accepts for triangle `t`, or `None` if it cannot be bounded
///
/// A point is accepted when, for each edge `a->b`, `cross(b - a, p - a) >= -tol`.
/// That region is the triangle bounded by the 3 edge lines shifted by `tol`, whose corners are
/// `b + tol * (u - w) / cross(u, w)` for consecutive edges `u = b - a` and `w = c - b`.
fn tolerance_bounds(mesh: &Delaunay, t: &[usize; 3]) -> Option<[f64; 4]> {
    let v = t.map(|i| mesh.points[i]);
    let edge = |i: usize| {
        let (a, b) = (v[i], v[(i + 1) % 3]);
        [b[0] - a[0], b[1] - a[1]]
    };
    let e = [edge(0), edge(1), edge(2)];
    let det = e[0][0] * e[1][1] - e[0][1] * e[1][0];
    if det == 0. || !det.is_finite() {
        return None;
    }
    let s = POINT_INSIDE_TOLERANCE / det;
    let mut bounds = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    for i in 0..3 {
        // Corner at the end of edge i, between edges i and i + 1
        let (u, w) = (e[i], e[(i + 1) % 3]);
        let corner = v[(i + 1) % 3];
        for p in [
            corner,
            [corner[0] + s * (u[0] - w[0]), corner[1] + s * (u[1] - w[1])],
        ] {
            bounds[0] = bounds[0].min(p[0]);
            bounds[1] = bounds[1].max(p[0]);
            bounds[2] = bounds[2].min(p[1]);
            bounds[3] = bounds[3].max(p[1]);
        }
    }
    if bounds.iter().all(|x| x.is_finite()) {
        Some(bounds)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use crate::{Builder, Delaunay};

    /// The point-in-triangle test before 0.2.3, kept as the reference (same arithmetic;
    /// the vertex list is built once per mesh instead of once per triangle tested)
    fn reference_is_point_inside(points: &[&[f64]], triangle: &[usize], point: &[f64]) -> bool {
        for i in 0..3 {
            let j = (i + 1) % 3;
            let vi = triangle[i];
            let vj = triangle[j];
            let d = (points[vj][0] - points[vi][0]) * (point[1] - points[vi][1])
                - (points[vj][1] - points[vi][1]) * (point[0] - points[vi][0]);
            if d < 0. && d.abs() > 1e-9 {
                return false;
            }
        }
        true
    }
    fn reference_which_contains_point(
        tri: &Delaunay,
        points: &[&[f64]],
        point: &[f64],
    ) -> Option<usize> {
        tri.triangle_iter()
            .position(|t| reference_is_point_inside(points, t, point))
    }

    /// Pairs up flat coordinates [x0,y0,x1,y1,...]
    fn pairs(flat: Vec<f64>) -> Vec<[f64; 2]> {
        (0..flat.len() / 2)
            .map(|i| [flat[2 * i], flat[2 * i + 1]])
            .collect()
    }

    /// Deterministic pseudo-random numbers in [0, 1)
    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Query points that exercise the tricky cases: vertices, edge midpoints, points just
    /// inside and outside the tolerance zone around edges, and points outside the mesh
    fn query_points(tri: &Delaunay, seed: &mut u64) -> Vec<[f64; 2]> {
        let mut q: Vec<[f64; 2]> = tri.vertex_iter().map(|p| [p[0], p[1]]).collect();
        for t in tri.triangle_iter().take(2000) {
            let (a, b) = (tri.points[t[0]], tri.points[t[1]]);
            let m = [(a[0] + b[0]) / 2., (a[1] + b[1]) / 2.];
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let len = (dx * dx + dy * dy).sqrt();
            q.push(m);
            // Outside of edge a->b (to its right), by a fraction or a multiple of the tolerance distance
            for f in [0.5, 0.999, 1.001, 2., 1e3] {
                let dist = f * 1e-9 / len;
                q.push([m[0] + dist * dy / len, m[1] - dist * dx / len]);
            }
        }
        for _ in 0..5000 {
            q.push([3. * lcg(seed) - 1.5, 3. * lcg(seed) - 1.5]);
        }
        q
    }

    fn check(tri: &Delaunay, seed: &mut u64) {
        let locator = tri.point_locator();
        let values: Vec<f64> = (0..tri.n_vertices()).map(|_| lcg(seed)).collect();
        let points: Vec<&[f64]> = tri.vertex_iter().map(|p| &p[..]).collect();
        for p in query_points(tri, seed) {
            let expected = reference_which_contains_point(tri, &points, &p);
            assert_eq!(
                tri.which_contains_point(p),
                expected,
                "linear search at {:?}",
                p
            );
            assert_eq!(
                locator.which_contains_point(p),
                expected,
                "locator at {:?}",
                p
            );
            let (a, b) = (
                tri.barycentric_interpolation(p, &values),
                locator.barycentric_interpolation(p, &values),
            );
            assert!(
                a.to_bits() == b.to_bits(),
                "interpolation at {:?}: {} != {}",
                p,
                a,
                b
            );
        }
    }

    #[test]
    fn matches_reference_random_points() {
        let mut seed = 1;
        for n in [3, 10, 1000, 5000] {
            let points: Vec<f64> = (0..2 * n).map(|_| 2. * lcg(&mut seed) - 1.).collect();
            let tri = Builder::from(pairs(points)).build().unwrap();
            check(&tri, &mut seed);
        }
    }

    #[test]
    fn matches_reference_refined_mesh_with_hole() {
        let tri = Builder::new()
            .add_polygon(&[[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]])
            .add_polygon(&[[0.5, 0.], [0., 0.5], [-0.5, 0.], [0., -0.5]])
            .add_hole([0., 0.])
            .min_angle(20.)
            .max_area(0.001)
            .conforming_delaunay(true)
            .build()
            .unwrap();
        let mut seed = 2;
        check(&tri, &mut seed);
        // Inside the hole
        assert_eq!(tri.point_locator().which_contains_point([0.1, 0.1]), None);
    }

    #[test]
    fn matches_reference_thin_and_tiny_meshes() {
        let mut seed = 3;
        // Long thin strip: many sliver triangles along the hull
        let points: Vec<f64> = (0..2000)
            .flat_map(|_| [1e3 * lcg(&mut seed), 1e-3 * lcg(&mut seed)])
            .collect();
        check(&Builder::from(pairs(points)).build().unwrap(), &mut seed);
        // Tiny triangles, where the tolerance zone is larger than the triangles
        let points: Vec<f64> = (0..400).map(|_| 1e-6 * lcg(&mut seed)).collect();
        check(&Builder::from(pairs(points)).build().unwrap(), &mut seed);
    }

    #[test]
    fn interpolates_linear_function_exactly() {
        let mut seed = 4;
        let points: Vec<f64> = (0..2000).map(|_| 2. * lcg(&mut seed) - 1.).collect();
        let tri = Builder::from(pairs(points)).build().unwrap();
        let f = |x: f64, y: f64| 2. * x - 3. * y + 1.;
        let z: Vec<f64> = tri.vertex_iter().map(|p| f(p[0], p[1])).collect();
        let locator = tri.point_locator();
        for _ in 0..1000 {
            let p = [1.6 * lcg(&mut seed) - 0.8, 1.6 * lcg(&mut seed) - 0.8];
            let zi = locator.barycentric_interpolation(p, &z);
            if tri.which_contains_point(p).is_some() {
                assert!((zi - f(p[0], p[1])).abs() < 1e-12);
            } else {
                assert!(zi.is_nan());
            }
        }
    }

    #[test]
    fn empty_and_non_finite() {
        let empty = Delaunay::new();
        assert_eq!(empty.point_locator().which_contains_point([0., 0.]), None);
        let tri = Builder::from(vec![[0., 0.], [1., 0.], [0., 1.]])
            .build()
            .unwrap();
        let locator = tri.point_locator();
        for p in [[f64::NAN, 0.], [f64::INFINITY, 0.], [0., f64::NEG_INFINITY]] {
            assert_eq!(locator.which_contains_point(p), tri.which_contains_point(p));
        }
    }
}
