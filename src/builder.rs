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

/// Error returned by [`Builder::try_build`]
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
/// Copies `len` items out of an array allocated by Triangle (empty if the array is null)
unsafe fn copy<T: Copy>(ptr: *const T, len: c_int) -> Vec<T> {
    if ptr.is_null() || len <= 0 {
        Vec::new()
    } else {
        slice::from_raw_parts(ptr, len as usize).to_vec()
    }
}

/// Delaunay triangulation builder
#[derive(Debug)]
#[allow(dead_code)]
pub struct Builder {
    points: Vec<f64>,
    segments: Option<Vec<i32>>,
    holes: Option<Vec<f64>>,
    switches: String,
    boundary_marker: i32,
    point_markers: Option<Vec<i32>>,
    segment_markers: Option<Vec<i32>>,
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
            switches: "z".to_owned(),
            points: vec![],
            segments: None,
            holes: None,
            boundary_marker: 1i32,
            point_markers: None,
            segment_markers: None,
        }
    }
    /// Sets the Delaunay mesh `x` and `y` vertices coordinates
    pub fn add_nodes(mut self, nodes: &[f64]) -> Self {
        self.points.extend(nodes);
        self
    }
    pub fn set_segments(self, x: Vec<i32>, y: Vec<i32>) -> Self {
        assert!(x.len() == y.len(), "x and y are not the same length.");
        let xy = x
            .into_iter()
            .zip(y.into_iter())
            .flat_map(|(x, y)| [x, y])
            .collect();
        Self {
            segments: Some(xy),
            ..self
        }
    }
    pub fn add_holes(&mut self, x: f64, y: f64) -> &mut Self {
        self.holes.get_or_insert_with(Vec::new).extend([x, y]);
        self
    }
    /// Sets the Delaunay mesh vertices as [x0,y0,x1,y1,...]
    pub fn set_tri_points(self, points: Vec<f64>) -> Self {
        Self { points, ..self }
    }
    /// Adds a closed polygon given its vertices [x1,y1,x2,y2,...]
    pub fn add_polygon(&mut self, vertices: &[f64]) -> &mut Self {
        let a = (self.points.len() / 2) as i32;
        let n_segments = (vertices.len() / 2) as i32;
        let segments_vertices = (0..n_segments).flat_map(|k| [a + k, a + (k + 1) % n_segments]);
        self.segments
            .get_or_insert_with(Vec::new)
            .extend(segments_vertices);
        self.points.extend(vertices);
        self
    }
    /// Sets triangulation [switches](https://www.cs.cmu.edu/~quake/triangle.switch.html)
    pub fn set_switches(mut self, switches: &str) -> Self {
        self.switches = format!("z{}", switches);
        self
    }
    /// Computes the Delaunay mesh and returns a `Delaunay` structure
    ///
    /// # Panics
    ///
    /// Panics if Triangle aborts, see [`Builder::try_build`]
    pub fn build(&mut self) -> Delaunay {
        self.try_build()
            .unwrap_or_else(|e| panic!("Delaunay triangulation failed: {}", e))
    }
    /// Computes the Delaunay mesh and returns a `Delaunay` structure, or an error if Triangle aborts
    pub fn try_build(&mut self) -> Result<Delaunay, Error> {
        let switches = CString::new(self.switches.as_str()).map_err(|_| Error::InvalidSwitches)?;

        let mut input = triangulateio::default();
        input.numberofpoints = (self.points.len() / 2) as c_int;
        input.pointlist = self.points.as_mut_ptr();
        if let Some(ref mut s) = self.segments {
            input.numberofsegments = (s.len() / 2) as c_int;
            input.segmentlist = s.as_mut_ptr();
        }
        if let Some(ref mut h) = self.holes {
            input.numberofholes = (h.len() / 2) as c_int;
            input.holelist = h.as_mut_ptr();
        }

        let mut output = TriangleOutput::new();
        let mut voronoi = TriangleOutput::new();
        let mut exit_status: c_int = 0;
        let aborted = {
            let _guard = TRIANGLE_LOCK
                .lock()
                .unwrap_or_else(PoisonError::into_inner);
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
                triangles: copy(out.trianglelist, out.numberoftriangles * out.numberofcorners)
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
        let segments = self.segments.as_deref().unwrap_or(&[]);
        let holes = self.holes.as_deref().unwrap_or(&[]);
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
            .build();
        assert_eq!(tri.area(), 2.)
    }

    fn box_with_hole() -> Builder {
        let mut builder = Builder::new();
        builder
            .add_polygon(&[1., 1., -1., 1., -1., -1., 1., -1.])
            .add_polygon(&[0.5, 0., 0., 0.5, -0.5, 0., 0., -0.5])
            .add_holes(0., 0.);
        builder
    }

    #[test]
    fn hole_is_removed() {
        let tri = box_with_hole().set_switches("QpDqa0.01").build();
        assert!((tri.area() - 3.5).abs() < 1e-12);
    }

    #[test]
    fn optional_outputs() {
        let points = [0., 0., 1., 0., 0., 1., 1., 1., 0.4, 0.6];
        let tri = Builder::from(&points[..]).set_switches("Q").build();
        assert!(tri.neighbors.is_none() && tri.edges.is_none());
        assert_eq!(tri.point_markers.len(), tri.n_vertices());

        let tri = Builder::from(&points[..]).set_switches("Qne").build();
        let neighbors = tri.neighbors.as_ref().unwrap();
        assert_eq!(neighbors.len(), 3 * tri.n_triangles());
        assert!(neighbors.iter().all(|&n| n >= -1 && n < tri.n_triangles() as i32));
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
            .build();
        assert!(tri.point_markers.is_empty());
        assert_eq!(tri.n_triangles(), 1);
    }

    #[test]
    fn abort_returns_error() {
        // Fewer than 3 vertices makes Triangle call exit(1)
        let err = Builder::from(vec![0., 0., 1., 0.])
            .set_switches("Q")
            .try_build()
            .unwrap_err();
        assert_eq!(err, Error::Aborted(1));
        // Triangle is still usable afterwards
        let tri = box_with_hole().set_switches("Qpq").build();
        assert!((tri.area() - 3.5).abs() < 1e-12);
    }

    #[test]
    #[should_panic(expected = "Triangle aborted")]
    fn build_panics_on_abort() {
        Builder::new().set_switches("Q").build();
    }

    #[test]
    fn nul_in_switches() {
        let err = box_with_hole().set_switches("p\0").try_build().unwrap_err();
        assert_eq!(err, Error::InvalidSwitches);
    }

    #[test]
    fn concurrent_builds() {
        let expected = box_with_hole().set_switches("QpDqa0.001").build();
        let handles: Vec<_> = (0..8)
            .map(|_| {
                std::thread::spawn(|| box_with_hole().set_switches("QpDqa0.001").build())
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
