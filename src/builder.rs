use std::{
    error,
    ffi::CString,
    fmt,
    os::raw::c_int,
    slice,
    sync::{Mutex, PoisonError},
};

use crate::{
    ffi::{triangle_rs_triangulate, triangulateio, trifree},
    Delaunay,
};

/// Triangle keeps global state (random seed, exact arithmetic error bounds,
/// the abort jump buffer), so calls into it must be serialized.
static TRIANGLE_LOCK: Mutex<()> = Mutex::new(());

/// Error returned by [`Builder::build`]
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// Triangle aborted with the given exit status; its message is printed on stdout.
    ///
    /// Typical causes are fewer than 3 vertices, an invalid switch or running out of memory.
    /// Memory Triangle allocated internally for the aborted triangulation is not reclaimed.
    Aborted(i32),
    /// The triangulation switches contain a NUL byte
    InvalidSwitches,
}
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Aborted(status) => write!(
                f,
                "Triangle aborted with exit status {} (see its message on stdout)",
                status
            ),
            Error::InvalidSwitches => write!(f, "triangulation switches contain a NUL byte"),
        }
    }
}
impl error::Error for Error {}

/// Output of `triangulate`: frees the arrays Triangle allocated when dropped
struct TriangleOutput(triangulateio);
impl TriangleOutput {
    fn new() -> Self {
        Self(triangulateio::default())
    }
}
impl Drop for TriangleOutput {
    fn drop(&mut self) {
        let io = &self.0;
        // `holelist` and `regionlist` are not freed: Triangle copies the
        // input pointers into the output, so they belong to the `Builder`.
        unsafe {
            free(io.pointlist);
            free(io.pointattributelist);
            free(io.pointmarkerlist);
            free(io.trianglelist);
            free(io.triangleattributelist);
            free(io.trianglearealist);
            free(io.neighborlist);
            free(io.segmentlist);
            free(io.segmentmarkerlist);
            free(io.edgelist);
            free(io.edgemarkerlist);
            free(io.normlist);
        }
    }
}
/// Frees memory allocated by Triangle, ignoring null pointers
unsafe fn free<T>(ptr: *mut T) {
    if !ptr.is_null() {
        trifree(ptr as *mut c_int);
    }
}
/// Pointer to an input array for Triangle, null if the array is empty
fn input_ptr<T>(v: &[T]) -> *mut T {
    if v.is_empty() {
        std::ptr::null_mut()
    } else {
        v.as_ptr() as *mut T
    }
}
/// Copies `len` items out of an array allocated by Triangle (empty if the array is null)
unsafe fn copy<T: Copy>(ptr: *const T, len: c_int) -> Vec<T> {
    if ptr.is_null() || len <= 0 {
        Vec::new()
    } else {
        slice::from_raw_parts(ptr, len as usize).to_vec()
    }
}

/// Delaunay triangulation builder
///
/// All the methods take and return the builder by value, so calls can be chained,
/// and [`build`](Builder::build) borrows it, so the same input can be triangulated again.
///
/// ```
/// use triangle_rs::Builder;
///
/// let tri = Builder::new()
///     .add_polygon(&[1., 1., -1., 1., -1., -1., 1., -1.])
///     .add_polygon(&[0.5, 0., 0., 0.5, -0.5, 0., 0., -0.5])
///     .add_holes(0., 0.)
///     .set_switches("QpDqa0.01")
///     .build()?;
/// assert!((tri.area() - 3.5).abs() < 1e-12);
/// # Ok::<(), triangle_rs::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Builder {
    /// Vertices as [x0,y0,x1,y1,...]
    points: Vec<f64>,
    /// Segments as pairs of vertex indices
    segments: Vec<i32>,
    /// Hole seed points as [x0,y0,x1,y1,...]
    holes: Vec<f64>,
    switches: String,
}
impl Default for Builder {
    fn default() -> Self {
        Self::new()
    }
}
impl Builder {
    /// Creates a new Delaunay triangulation builder
    pub fn new() -> Self {
        Self {
            points: vec![],
            segments: vec![],
            holes: vec![],
            switches: "z".to_owned(),
        }
    }
    /// Adds vertices given as [x0,y0,x1,y1,...]
    pub fn add_nodes(mut self, nodes: &[f64]) -> Self {
        self.points.extend(nodes);
        self
    }
    /// Sets the segments, given as the indices of their first (`x`) and second (`y`) vertices
    ///
    /// Replaces any segments added before, including the ones added by [`add_polygon`](Builder::add_polygon).
    /// Segments are only used with the `p` switch.
    ///
    /// # Panics
    ///
    /// Panics if `x` and `y` don't have the same length
    pub fn set_segments(mut self, x: Vec<i32>, y: Vec<i32>) -> Self {
        assert!(x.len() == y.len(), "x and y are not the same length.");
        self.segments = x.into_iter().zip(y).flat_map(|(x, y)| [x, y]).collect();
        self
    }
    /// Adds a hole seed point `(x, y)`
    ///
    /// The triangles that can be reached from the seed point without crossing a segment are
    /// removed. Holes are only used with the `p` switch.
    pub fn add_holes(mut self, x: f64, y: f64) -> Self {
        self.holes.extend([x, y]);
        self
    }
    /// Sets the vertices as [x0,y0,x1,y1,...], replacing any vertices added before
    pub fn set_tri_points(mut self, points: Vec<f64>) -> Self {
        self.points = points;
        self
    }
    /// Adds a closed polygon given its vertices [x1,y1,x2,y2,...]
    ///
    /// The polygon edges are added as segments, which are only used with the `p` switch.
    pub fn add_polygon(mut self, vertices: &[f64]) -> Self {
        let a = (self.points.len() / 2) as i32;
        let n_segments = (vertices.len() / 2) as i32;
        self.segments
            .extend((0..n_segments).flat_map(|k| [a + k, a + (k + 1) % n_segments]));
        self.points.extend(vertices);
        self
    }
    /// Sets triangulation [switches](https://www.cs.cmu.edu/~quake/triangle.switch.html)
    ///
    /// `z` (zero-based indices) is always added.
    pub fn set_switches(mut self, switches: &str) -> Self {
        self.switches = format!("z{}", switches);
        self
    }
    /// Computes the Delaunay mesh
    ///
    /// # Errors
    ///
    /// Returns [`Error::Aborted`] if Triangle aborts, for example with fewer than 3 vertices,
    /// and [`Error::InvalidSwitches`] if the switches contain a NUL byte.
    pub fn build(&self) -> Result<Delaunay, Error> {
        let switches = CString::new(self.switches.as_str()).map_err(|_| Error::InvalidSwitches)?;

        // Triangle only reads the input arrays: it never writes to or frees them
        let mut input = triangulateio {
            numberofpoints: (self.points.len() / 2) as c_int,
            pointlist: input_ptr(&self.points),
            numberofsegments: (self.segments.len() / 2) as c_int,
            segmentlist: input_ptr(&self.segments),
            numberofholes: (self.holes.len() / 2) as c_int,
            holelist: input_ptr(&self.holes),
            ..triangulateio::default()
        };

        let mut output = TriangleOutput::new();
        let mut voronoi = TriangleOutput::new();
        let mut exit_status: c_int = 0;
        let aborted = {
            let _guard = TRIANGLE_LOCK.lock().unwrap_or_else(PoisonError::into_inner);
            unsafe {
                triangle_rs_triangulate(
                    switches.as_ptr() as *mut _,
                    &mut input,
                    &mut output.0,
                    &mut voronoi.0,
                    &mut exit_status,
                )
            }
        };
        if aborted != 0 {
            return Err(Error::Aborted(exit_status));
        }

        let out = &output.0;
        unsafe {
            Ok(Delaunay {
                points: copy(out.pointlist, out.numberofpoints * 2),
                point_markers: copy(out.pointmarkerlist, out.numberofpoints),
                triangles: copy(
                    out.trianglelist,
                    out.numberoftriangles * out.numberofcorners,
                )
                .into_iter()
                .map(|i| i as usize)
                .collect(),
                neighbors: if out.neighborlist.is_null() {
                    None
                } else {
                    Some(copy(out.neighborlist, out.numberoftriangles * 3))
                },
                edges: if out.edgelist.is_null() {
                    None
                } else {
                    Some(
                        copy(out.edgelist, out.numberofedges * 2)
                            .into_iter()
                            .map(|i| i as usize)
                            .collect(),
                    )
                },
            })
        }
    }
}
impl From<Vec<f64>> for Builder {
    fn from(points: Vec<f64>) -> Self {
        Self {
            points,
            ..Self::new()
        }
    }
}
impl From<&[f64]> for Builder {
    fn from(points: &[f64]) -> Self {
        Self {
            points: points.to_owned(),
            ..Self::new()
        }
    }
}

/// Writes the builder input in Triangle's [.poly](https://www.cs.cmu.edu/~quake/triangle.poly.html) format
impl fmt::Display for Builder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fn section<T: fmt::Display>(
            f: &mut fmt::Formatter<'_>,
            header: String,
            data: &[T],
        ) -> fmt::Result {
            writeln!(f, "{}", header)?;
            for (k, xy) in data.chunks(2).enumerate() {
                writeln!(f, "{}  {} {}", k, xy[0], xy[1])?;
            }
            Ok(())
        }
        let (segments, holes) = (&self.segments, &self.holes);
        section(f, format!("{} 2 0 0", self.points.len() / 2), &self.points)?;
        section(f, format!("{} 0", segments.len() / 2), segments)?;
        section(f, format!("{}", holes.len() / 2), holes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn area() {
        let tri = Builder::new()
            .add_nodes(&[0., 0.])
            .add_polygon(&[1., 0., 0., 1., -1., 0., 0., -1.])
            .build()
            .unwrap();
        assert_eq!(tri.area(), 2.)
    }

    fn box_with_hole() -> Builder {
        Builder::new()
            .add_polygon(&[1., 1., -1., 1., -1., -1., 1., -1.])
            .add_polygon(&[0.5, 0., 0., 0.5, -0.5, 0., 0., -0.5])
            .add_holes(0., 0.)
    }

    #[test]
    fn hole_is_removed() {
        let tri = box_with_hole().set_switches("QpDqa0.01").build().unwrap();
        assert!((tri.area() - 3.5).abs() < 1e-12);
    }

    #[test]
    fn optional_outputs() {
        let points = [0., 0., 1., 0., 0., 1., 1., 1., 0.4, 0.6];
        let tri = Builder::from(&points[..])
            .set_switches("Q")
            .build()
            .unwrap();
        assert!(tri.neighbors.is_none() && tri.edges.is_none());
        assert_eq!(tri.point_markers.len(), tri.n_vertices());

        let tri = Builder::from(&points[..])
            .set_switches("Qne")
            .build()
            .unwrap();
        let neighbors = tri.neighbors.as_ref().unwrap();
        assert_eq!(neighbors.len(), 3 * tri.n_triangles());
        assert!(neighbors
            .iter()
            .all(|&n| n >= -1 && n < tri.n_triangles() as i32));
        let edges = tri.edges.as_ref().unwrap();
        // Euler's formula for a triangulated convex region: E = V + T - 1
        assert_eq!(edges.len() / 2, tri.n_vertices() + tri.n_triangles() - 1);
        assert!(edges.iter().all(|&v| v < tri.n_vertices()));
    }

    #[test]
    fn no_boundary_markers() {
        // `B` tells Triangle not to output markers: the marker array is null
        let tri = Builder::from(vec![0., 0., 1., 0., 0., 1.])
            .set_switches("QB")
            .build()
            .unwrap();
        assert!(tri.point_markers.is_empty());
        assert_eq!(tri.n_triangles(), 1);
    }

    #[test]
    fn abort_returns_error() {
        // Fewer than 3 vertices makes Triangle call exit(1)
        let err = Builder::from(vec![0., 0., 1., 0.])
            .set_switches("Q")
            .build()
            .unwrap_err();
        assert_eq!(err, Error::Aborted(1));
        // Triangle is still usable afterwards
        let tri = box_with_hole().set_switches("Qpq").build().unwrap();
        assert!((tri.area() - 3.5).abs() < 1e-12);
    }

    #[test]
    fn abort_message() {
        let err = Builder::new().set_switches("Q").build().unwrap_err();
        assert!(err
            .to_string()
            .starts_with("Triangle aborted with exit status 1"));
    }

    #[test]
    fn builder_is_reusable() {
        let builder = box_with_hole().set_switches("QpDqa0.01");
        let (a, b) = (builder.build().unwrap(), builder.build().unwrap());
        assert_eq!(a.points, b.points);
        assert_eq!(a.triangles, b.triangles);
        // Adding to a clone leaves the original untouched
        let more = builder.clone().add_nodes(&[0.9, 0.9]);
        assert_ne!(more, builder);
        assert_eq!(builder.build().unwrap().triangles, a.triangles);
    }

    #[test]
    fn send_and_sync() {
        fn check<T: Send + Sync>() {}
        check::<Builder>();
        check::<Delaunay>();
        check::<crate::PointLocator<'static>>();
        check::<Error>();
    }

    #[test]
    fn nul_in_switches() {
        let err = box_with_hole().set_switches("p\0").build().unwrap_err();
        assert_eq!(err, Error::InvalidSwitches);
    }

    #[test]
    fn concurrent_builds() {
        let expected = box_with_hole().set_switches("QpDqa0.001").build().unwrap();
        let handles: Vec<_> = (0..8)
            .map(|_| {
                std::thread::spawn(|| box_with_hole().set_switches("QpDqa0.001").build().unwrap())
            })
            .collect();
        for h in handles {
            let tri = h.join().unwrap();
            assert_eq!(tri.points, expected.points);
            assert_eq!(tri.triangles, expected.triangles);
        }
    }

    #[test]
    fn poly_format() {
        let poly = box_with_hole().to_string();
        let lines: Vec<&str> = poly.lines().collect();
        assert_eq!(lines[0], "8 2 0 0");
        assert_eq!(lines[9], "8 0");
        assert_eq!(lines[10], "0  0 1");
        assert_eq!(lines[18], "1");
        assert_eq!(lines[19], "0  0 0");
        assert_eq!(lines.len(), 20);
        // No segments or holes: the sections are still present, and empty
        let poly = Builder::from(vec![0., 0., 1., 0., 0., 1.]).to_string();
        assert_eq!(poly.lines().skip(4).collect::<Vec<_>>(), ["0 0", "0"]);
    }
}
