use std::{
    error,
    ffi::CString,
    fmt,
    os::raw::c_int,
    slice,
    sync::{Mutex, PoisonError},
};

use crate::{
    Delaunay,
    ffi::{triangle_rs_triangulate, triangulateio, trifree},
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
    /// A typed option has an invalid value, see the option's documentation
    InvalidParameter(String),
    /// The raw switches given to [`Builder::switches`] are invalid or not supported
    InvalidSwitches(String),
}
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Aborted(status) => write!(
                f,
                "Triangle aborted with exit status {} (see its message on stdout)",
                status
            ),
            Error::InvalidParameter(msg) => write!(f, "invalid parameter: {}", msg),
            Error::InvalidSwitches(msg) => write!(f, "invalid switches: {}", msg),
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
///
/// # Safety
/// `ptr` must be null or allocated by Triangle and not freed yet.
unsafe fn free<T>(ptr: *mut T) {
    if !ptr.is_null() {
        // SAFETY: `ptr` was allocated by Triangle's `trimalloc` (the caller's contract)
        unsafe { trifree(ptr as *mut c_int) };
    }
}
fn check_min_angle(angle: f64) -> Result<(), String> {
    if (0. ..60.).contains(&angle) {
        Ok(())
    } else {
        Err(format!(
            "min_angle must be in [0, 60) degrees, got {}",
            angle
        ))
    }
}
fn check_max_area(area: f64) -> Result<(), String> {
    if area.is_finite() && area > 0. {
        Ok(())
    } else {
        Err(format!(
            "max_area must be finite and positive, got {}",
            area
        ))
    }
}
/// Checks that the `[x, y]` coordinates are finite and within [`Builder::MAX_COORDINATE`]
fn check_coordinates(what: &str, points: &[[f64; 2]]) -> Result<(), Error> {
    match points
        .iter()
        .enumerate()
        .find(|(_, p)| !p.iter().all(|x| x.abs() <= Builder::MAX_COORDINATE))
    {
        Some((i, p)) => Err(Error::InvalidParameter(format!(
            "{} #{} {:?} must have finite coordinates of at most {:e} in absolute value",
            what,
            i,
            p,
            Builder::MAX_COORDINATE
        ))),
        None => Ok(()),
    }
}
/// Longest number accepted in raw switches (Triangle copies numbers into a fixed-size buffer)
const MAX_SWITCH_NUMBER_LEN: usize = 64;

/// Checks raw switches: only Triangle's switches, numbers only where Triangle reads them,
/// and no switch whose output `Delaunay` can't represent
fn check_raw_switches(switches: &str) -> Result<(), String> {
    let chars: Vec<char> = switches.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        i += 1;
        match c {
            'N' => return Err("`N` (no vertices output) is not supported".into()),
            'E' => return Err("`E` (no triangles output) is not supported".into()),
            'o' => return Err("`o2` (second-order triangles) is not supported".into()),
            'r' => return Err("`r` (refine a previous mesh) is not supported".into()),
            'q' | 'a' | 'S' => {
                let start = i;
                while i < chars.len()
                    && (chars[i].is_ascii_digit() || (chars[i] == '.' && c != 'S'))
                {
                    i += 1;
                }
                let number: String = chars[start..i].iter().collect();
                if number.len() > MAX_SWITCH_NUMBER_LEN {
                    return Err(format!("the number after `{}` is too long", c));
                }
                if !number.is_empty() {
                    let value: f64 = number
                        .parse()
                        .map_err(|_| format!("invalid number after `{}`: {}", c, number))?;
                    match c {
                        'q' => check_min_angle(value)?,
                        'a' => check_max_area(value)?,
                        _ => {
                            if value > i32::MAX as f64 {
                                return Err(format!("`S` must be at most {}", i32::MAX));
                            }
                        }
                    }
                }
            }
            'p' | 'u' | 'A' | 'c' | 'w' | 'W' | 'j' | 'z' | 'e' | 'v' | 'n' | 'g' | 'B' | 'P'
            | 'I' | 'O' | 'X' | 'Y' | 'i' | 'F' | 'l' | 's' | 'D' | 'L' | 'C' | 'Q' | 'V' => {}
            _ => return Err(format!("unknown switch {:?}", c)),
        }
    }
    Ok(())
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
///
/// # Safety
/// `ptr` must be null or point to at least `len` initialized items of type `T`.
unsafe fn copy<T: Copy>(ptr: *const T, len: c_int) -> Vec<T> {
    if ptr.is_null() || len <= 0 {
        Vec::new()
    } else {
        // SAFETY: `ptr` is non-null and points to `len > 0` items (the caller's contract)
        unsafe { slice::from_raw_parts(ptr, len as usize) }.to_vec()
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
///     .add_polygon(&[[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]])
///     .add_polygon(&[[0.5, 0.], [0., 0.5], [-0.5, 0.], [0., -0.5]])
///     .add_hole([0., 0.])
///     .min_angle(20.)
///     .max_area(0.01)
///     .conforming_delaunay(true)
///     .build()?;
/// assert!((tri.area() - 3.5).abs() < 1e-12);
/// # Ok::<(), triangle_rs::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Builder {
    points: Vec<[f64; 2]>,
    /// Segments, as the indices in `points` of their endpoints
    segments: Vec<[usize; 2]>,
    /// Hole seed points
    holes: Vec<[f64; 2]>,
    min_angle: Option<f64>,
    max_area: Option<f64>,
    max_steiner_points: Option<usize>,
    conforming_delaunay: bool,
    neighbors: bool,
    edges: bool,
    verbose: bool,
    /// Raw switches appended to the generated ones
    extra_switches: String,
}
impl Default for Builder {
    fn default() -> Self {
        Self::new()
    }
}
impl Builder {
    /// Largest absolute value of a vertex or hole coordinate accepted by [`build`](Builder::build)
    ///
    /// Triangle's geometric predicates multiply up to four coordinate differences, which
    /// overflows for coordinates of about `1e77` and crashes or hangs Triangle.
    pub const MAX_COORDINATE: f64 = 1e60;
    /// Creates a new Delaunay triangulation builder
    pub fn new() -> Self {
        Self {
            points: vec![],
            segments: vec![],
            holes: vec![],
            min_angle: None,
            max_area: None,
            max_steiner_points: None,
            conforming_delaunay: false,
            neighbors: false,
            edges: false,
            verbose: false,
            extra_switches: String::new(),
        }
    }
    /// Adds vertices `[x, y]`
    pub fn add_points(mut self, points: &[[f64; 2]]) -> Self {
        self.points.extend_from_slice(points);
        self
    }
    /// Sets the vertices `[x, y]`, replacing any vertices added before
    pub fn set_points(mut self, points: Vec<[f64; 2]>) -> Self {
        self.points = points;
        self
    }
    /// Adds segments, given as the indices of their endpoints in the vertices added so far
    /// or later
    ///
    /// Segments are edges the mesh must contain. [`build`](Builder::build) returns
    /// [`Error::InvalidParameter`] if an index is not a vertex index.
    pub fn add_segments(mut self, segments: &[[usize; 2]]) -> Self {
        self.segments.extend_from_slice(segments);
        self
    }
    /// Adds a closed polygon given its vertices `[x, y]`
    ///
    /// The vertices are added, and the polygon edges are added as segments.
    pub fn add_polygon(mut self, vertices: &[[f64; 2]]) -> Self {
        let (a, n) = (self.points.len(), vertices.len());
        self.segments
            .extend((0..n).map(|k| [a + k, a + (k + 1) % n]));
        self.points.extend_from_slice(vertices);
        self
    }
    /// Adds a hole seed point `[x, y]`
    ///
    /// The triangles that can be reached from the seed point without crossing a segment are
    /// removed.
    pub fn add_hole(mut self, point: [f64; 2]) -> Self {
        self.holes.push(point);
        self
    }
    /// Refines the mesh until no triangle has an angle smaller than `degrees`
    ///
    /// Triangle's `q` switch. Must be in `[0, 60)`. Triangle guarantees termination up to about
    /// 20.7°, works in practice up to about 33°, and may run forever above that.
    pub fn min_angle(mut self, degrees: f64) -> Self {
        self.min_angle = Some(degrees);
        self
    }
    /// Refines the mesh until no triangle is larger than `area`
    ///
    /// Triangle's `a` switch. Must be finite and positive.
    pub fn max_area(mut self, area: f64) -> Self {
        self.max_area = Some(area);
        self
    }
    /// Limits the number of vertices added by the refinement
    ///
    /// Triangle's `S` switch. With a limit, the angle and area constraints may not be met.
    /// Must be at most `i32::MAX`.
    pub fn max_steiner_points(mut self, n: usize) -> Self {
        self.max_steiner_points = Some(n);
        self
    }
    /// Makes every triangle Delaunay, not only constrained Delaunay, by splitting segments
    ///
    /// Triangle's `D` switch
    pub fn conforming_delaunay(mut self, enable: bool) -> Self {
        self.conforming_delaunay = enable;
        self
    }
    /// Computes the triangle neighbors, see [`Delaunay::neighbors`]
    ///
    /// Triangle's `n` switch
    pub fn neighbors(mut self, enable: bool) -> Self {
        self.neighbors = enable;
        self
    }
    /// Computes the mesh edges, see [`Delaunay::edges`]
    ///
    /// Triangle's `e` switch
    pub fn edges(mut self, enable: bool) -> Self {
        self.edges = enable;
        self
    }
    /// Prints Triangle's progress and statistics on stdout (quiet by default)
    ///
    /// Triangle's `V` switch, instead of `Q`
    pub fn verbose(mut self, enable: bool) -> Self {
        self.verbose = enable;
        self
    }
    /// Appends raw Triangle [switches](https://www.cs.cmu.edu/~quake/triangle.switch.html)
    /// after the ones generated from the typed options, replacing any set before
    ///
    /// For switches without a typed option, such as `Y` (no Steiner points on the boundary)
    /// or `j` (drop unused vertices). A switch given both ways takes the value given here.
    /// `N`, `E`, `o2` and `r` are rejected by [`build`](Builder::build): they produce output
    /// that [`Delaunay`] can't represent.
    pub fn switches(mut self, switches: &str) -> Self {
        self.extra_switches = switches.to_owned();
        self
    }
    /// Returns the switches passed to Triangle
    ///
    /// Always `z` (zero-based indices) and `Q` (quiet) or `V` (verbose), then `p` if there are
    /// segments or holes, the typed options, and the raw switches.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] or [`Error::InvalidSwitches`] for invalid options
    pub fn triangle_switches(&self) -> Result<String, Error> {
        let mut sw = String::from(if self.verbose { "zV" } else { "zQ" });
        if !self.segments.is_empty() || !self.holes.is_empty() {
            sw.push('p');
        }
        if let Some(angle) = self.min_angle {
            check_min_angle(angle).map_err(Error::InvalidParameter)?;
            // `Display` for f64 never uses an exponent, which Triangle can't parse
            sw.push_str(&format!("q{}", angle));
        }
        if let Some(area) = self.max_area {
            check_max_area(area).map_err(Error::InvalidParameter)?;
            sw.push_str(&format!("a{}", area));
        }
        if self.conforming_delaunay {
            sw.push('D');
        }
        if let Some(n) = self.max_steiner_points {
            if n > i32::MAX as usize {
                return Err(Error::InvalidParameter(format!(
                    "max_steiner_points must be at most {}, got {}",
                    i32::MAX,
                    n
                )));
            }
            sw.push_str(&format!("S{}", n));
        }
        if self.neighbors {
            sw.push('n');
        }
        if self.edges {
            sw.push('e');
        }
        check_raw_switches(&self.extra_switches).map_err(Error::InvalidSwitches)?;
        sw.push_str(&self.extra_switches);
        Ok(sw)
    }
    /// Computes the Delaunay mesh
    ///
    /// # Errors
    ///
    /// Returns [`Error::Aborted`] if Triangle aborts, for example with fewer than 3 vertices,
    /// and [`Error::InvalidParameter`] or [`Error::InvalidSwitches`] for invalid options.
    /// Vertex and hole coordinates must be finite and at most [`Builder::MAX_COORDINATE`]
    /// in absolute value, and segments must refer to existing vertices.
    pub fn build(&self) -> Result<Delaunay, Error> {
        // Checked by `triangle_switches`: ASCII letters, digits and dots only, so no NUL byte
        let switches = CString::new(self.triangle_switches()?).expect("switches contain NUL");

        let n_points = self.points.len();
        if n_points > c_int::MAX as usize {
            return Err(Error::InvalidParameter(format!(
                "at most {} vertices are supported, got {}",
                c_int::MAX,
                n_points
            )));
        }
        check_coordinates("vertex", &self.points)?;
        check_coordinates("hole", &self.holes)?;
        let segments = self
            .segments
            .iter()
            .map(|&[a, b]| {
                if a < n_points && b < n_points {
                    Ok([a as c_int, b as c_int])
                } else {
                    Err(Error::InvalidParameter(format!(
                        "segment [{}, {}] refers to a vertex that does not exist ({} vertices)",
                        a, b, n_points
                    )))
                }
            })
            .collect::<Result<Vec<[c_int; 2]>, Error>>()?;

        // Triangle only reads the input arrays: it never writes to or frees them.
        // `[T; 2]` has the layout of two consecutive `T`s.
        let mut input = triangulateio {
            numberofpoints: n_points as c_int,
            pointlist: input_ptr(&self.points) as *mut f64,
            numberofsegments: segments.len() as c_int,
            segmentlist: input_ptr(&segments) as *mut c_int,
            numberofholes: self.holes.len() as c_int,
            holelist: input_ptr(&self.holes) as *mut f64,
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
        // `o2` (6 corners per triangle) is rejected by `triangle_switches`
        assert_eq!(
            out.numberofcorners, 3,
            "triangles with {} corners",
            out.numberofcorners
        );
        let index = |i: c_int| i as usize;
        // Triangle's arrays hold consecutive tuples: read them as arrays of `[T; N]`
        unsafe {
            Ok(Delaunay {
                points: copy(out.pointlist as *const [f64; 2], out.numberofpoints),
                point_markers: copy(out.pointmarkerlist, out.numberofpoints),
                triangles: copy(out.trianglelist as *const [c_int; 3], out.numberoftriangles)
                    .into_iter()
                    .map(|t| t.map(index))
                    .collect(),
                neighbors: if out.neighborlist.is_null() {
                    None
                } else {
                    let neighbor = |i: c_int| if i < 0 { None } else { Some(i as usize) };
                    Some(
                        copy(out.neighborlist as *const [c_int; 3], out.numberoftriangles)
                            .into_iter()
                            .map(|n| n.map(neighbor))
                            .collect(),
                    )
                },
                edges: if out.edgelist.is_null() {
                    None
                } else {
                    Some(
                        copy(out.edgelist as *const [c_int; 2], out.numberofedges)
                            .into_iter()
                            .map(|e| e.map(index))
                            .collect(),
                    )
                },
            })
        }
    }
}
impl From<Vec<[f64; 2]>> for Builder {
    fn from(points: Vec<[f64; 2]>) -> Self {
        Self::new().set_points(points)
    }
}
impl From<&[[f64; 2]]> for Builder {
    fn from(points: &[[f64; 2]]) -> Self {
        Self::new().add_points(points)
    }
}

/// Writes the builder input in Triangle's [.poly](https://www.cs.cmu.edu/~quake/triangle.poly.html) format
impl fmt::Display for Builder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fn section<T: fmt::Display>(
            f: &mut fmt::Formatter<'_>,
            header: String,
            data: &[[T; 2]],
        ) -> fmt::Result {
            writeln!(f, "{}", header)?;
            for (k, [a, b]) in data.iter().enumerate() {
                writeln!(f, "{}  {} {}", k, a, b)?;
            }
            Ok(())
        }
        section(f, format!("{} 2 0 0", self.points.len()), &self.points)?;
        section(f, format!("{} 0", self.segments.len()), &self.segments)?;
        section(f, format!("{}", self.holes.len()), &self.holes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn area() {
        let tri = Builder::new()
            .add_points(&[[0., 0.]])
            .add_polygon(&[[1., 0.], [0., 1.], [-1., 0.], [0., -1.]])
            .build()
            .unwrap();
        assert_eq!(tri.area(), 2.)
    }

    fn box_with_hole() -> Builder {
        Builder::new()
            .add_polygon(&[[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]])
            .add_polygon(&[[0.5, 0.], [0., 0.5], [-0.5, 0.], [0., -0.5]])
            .add_hole([0., 0.])
    }

    #[test]
    fn hole_is_removed() {
        let tri = box_with_hole()
            .min_angle(20.)
            .max_area(0.01)
            .conforming_delaunay(true)
            .build()
            .unwrap();
        assert!((tri.area() - 3.5).abs() < 1e-12);
    }

    #[test]
    fn optional_outputs() {
        let points = [[0., 0.], [1., 0.], [0., 1.], [1., 1.], [0.4, 0.6]];
        let tri = Builder::from(&points[..]).build().unwrap();
        assert!(tri.neighbors.is_none() && tri.edges.is_none());
        assert_eq!(tri.point_markers.len(), tri.n_vertices());

        let tri = Builder::from(&points[..])
            .neighbors(true)
            .edges(true)
            .build()
            .unwrap();
        let neighbors = tri.neighbors.as_ref().unwrap();
        assert_eq!(neighbors.len(), tri.n_triangles());
        assert!(
            neighbors
                .iter()
                .flatten()
                .flatten()
                .all(|&n| n < tri.n_triangles())
        );
        let edges = tri.edges.as_ref().unwrap();
        // Euler's formula for a triangulated convex region: E = V + T - 1
        assert_eq!(edges.len(), tri.n_vertices() + tri.n_triangles() - 1);
        assert!(edges.iter().flatten().all(|&v| v < tri.n_vertices()));
    }

    #[test]
    fn no_boundary_markers() {
        // `B` tells Triangle not to output markers: the marker array is null
        let tri = Builder::from(vec![[0., 0.], [1., 0.], [0., 1.]])
            .switches("B")
            .build()
            .unwrap();
        assert!(tri.point_markers.is_empty());
        assert_eq!(tri.n_triangles(), 1);
    }

    #[test]
    fn abort_returns_error() {
        // Fewer than 3 vertices makes Triangle call exit(1)
        let err = Builder::from(vec![[0., 0.], [1., 0.]]).build().unwrap_err();
        assert_eq!(err, Error::Aborted(1));
        // Triangle is still usable afterwards
        let tri = box_with_hole().min_angle(20.).build().unwrap();
        assert!((tri.area() - 3.5).abs() < 1e-12);
    }

    #[test]
    fn abort_message() {
        let err = Builder::new().build().unwrap_err();
        assert!(
            err.to_string()
                .starts_with("Triangle aborted with exit status 1")
        );
    }

    #[test]
    fn builder_is_reusable() {
        let builder = box_with_hole()
            .min_angle(20.)
            .max_area(0.01)
            .conforming_delaunay(true);
        let (a, b) = (builder.build().unwrap(), builder.build().unwrap());
        assert_eq!(a.points, b.points);
        assert_eq!(a.triangles, b.triangles);
        // Adding to a clone leaves the original untouched
        let more = builder.clone().add_points(&[[0.9, 0.9]]);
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
    fn generated_switches() {
        assert_eq!(Builder::new().triangle_switches().unwrap(), "zQ");
        assert_eq!(box_with_hole().triangle_switches().unwrap(), "zQp");
        let b = box_with_hole()
            .min_angle(25.5)
            .max_area(0.00001)
            .conforming_delaunay(true)
            .max_steiner_points(100)
            .neighbors(true)
            .edges(true)
            .verbose(true)
            .switches("Yj");
        assert_eq!(b.triangle_switches().unwrap(), "zVpq25.5a0.00001DS100neYj");
        // Holes alone also need `p`
        let b = Builder::from(vec![[0., 0.], [1., 0.], [0., 1.]]).add_hole([0.1, 0.1]);
        assert_eq!(b.triangle_switches().unwrap(), "zQp");
    }

    #[test]
    fn typed_options_match_raw_switches() {
        let typed = box_with_hole()
            .min_angle(20.)
            .max_area(0.001)
            .conforming_delaunay(true)
            .neighbors(true)
            .edges(true)
            .build()
            .unwrap();
        let raw = box_with_hole().switches("pDqa0.001ne").build().unwrap();
        assert_eq!(typed.points, raw.points);
        assert_eq!(typed.triangles, raw.triangles);
        assert_eq!(typed.neighbors, raw.neighbors);
        // The edge order depends on memory addresses: compare the sets
        let edge_set = |t: &Delaunay| {
            let mut e: Vec<[usize; 2]> = t
                .edges
                .as_ref()
                .unwrap()
                .iter()
                .map(|&[a, b]| [a.min(b), a.max(b)])
                .collect();
            e.sort_unstable();
            e
        };
        assert_eq!(edge_set(&typed), edge_set(&raw));
        // Tiny areas are written without an exponent, which Triangle can't parse
        let tri = box_with_hole().max_area(1e-5).build().unwrap();
        assert!(tri.triangle_areas().iter().all(|&a| a <= 1e-5));
    }

    #[test]
    fn invalid_parameters() {
        let invalid = |b: Builder| match b.build() {
            Err(Error::InvalidParameter(_)) => (),
            other => panic!("expected InvalidParameter, got {:?}", other.map(|_| ())),
        };
        for angle in [-1., 60., 70., f64::NAN, f64::INFINITY] {
            invalid(box_with_hole().min_angle(angle));
        }
        for area in [0., -1., f64::NAN, f64::INFINITY] {
            invalid(box_with_hole().max_area(area));
        }
        invalid(box_with_hole().max_steiner_points(i32::MAX as usize + 1));
        // Non-finite or too large coordinates crash or hang Triangle
        let too_large = Builder::MAX_COORDINATE * (1. + f64::EPSILON);
        for x in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            too_large,
            -too_large,
        ] {
            invalid(box_with_hole().add_points(&[[x, 0.5]]));
            invalid(box_with_hole().add_points(&[[0.5, x]]));
            invalid(box_with_hole().add_hole([x, 0.5]));
        }
        let m = Builder::MAX_COORDINATE;
        Builder::from(vec![[-m, -m], [m, -m], [0., m]])
            .build()
            .unwrap();
        box_with_hole().min_angle(0.).build().unwrap();
        box_with_hole().max_steiner_points(0).build().unwrap();
    }

    #[test]
    fn invalid_switches() {
        let long_number = format!("a0.{}1", "0".repeat(70));
        for sw in [
            "N",
            "E",
            "o2",
            "r",
            "h",
            "pq70",
            "q60",
            "a0",
            "a.",
            "a..1",
            "S1.5",
            "p\0",
            "-p",
            "p q",
            "é",
            &long_number,
        ] {
            match box_with_hole().switches(sw).build() {
                Err(Error::InvalidSwitches(_)) => (),
                other => panic!(
                    "{:?}: expected InvalidSwitches, got {:?}",
                    sw,
                    other.map(|_| ())
                ),
            }
        }
        for sw in ["", "pq", "pq33.5a0.1", "pa", "YjBS10", "pDqa.5", "OXlsiCF"] {
            box_with_hole()
                .switches(sw)
                .build()
                .unwrap_or_else(|e| panic!("{:?}: {}", sw, e));
        }
    }

    #[test]
    fn concurrent_builds() {
        let expected = box_with_hole()
            .min_angle(20.)
            .max_area(0.001)
            .conforming_delaunay(true)
            .build()
            .unwrap();
        let handles: Vec<_> = (0..8)
            .map(|_| {
                std::thread::spawn(|| {
                    box_with_hole()
                        .min_angle(20.)
                        .max_area(0.001)
                        .conforming_delaunay(true)
                        .build()
                        .unwrap()
                })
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
        let poly = Builder::from(vec![[0., 0.], [1., 0.], [0., 1.]]).to_string();
        assert_eq!(poly.lines().skip(4).collect::<Vec<_>>(), ["0 0", "0"]);
    }

    #[test]
    fn neighbors_are_opposite_vertices() {
        let tri = box_with_hole()
            .min_angle(20.)
            .max_area(0.01)
            .neighbors(true)
            .build()
            .unwrap();
        let neighbors = tri.neighbors.as_ref().unwrap();
        let mut boundary = 0;
        for (i, (t, n)) in tri.triangles.iter().zip(neighbors).enumerate() {
            for k in 0..3 {
                match n[k] {
                    // Neighbor k shares the edge opposite vertex k, and not vertex k
                    Some(j) => {
                        let other = tri.triangles[j];
                        assert!(!other.contains(&t[k]));
                        assert!(other.contains(&t[(k + 1) % 3]) && other.contains(&t[(k + 2) % 3]));
                        assert!(neighbors[j].contains(&Some(i)));
                    }
                    None => boundary += 1,
                }
            }
        }
        // The outer square and the hole are both boundaries
        assert!(boundary > 8);
    }

    #[test]
    fn segments() {
        let square = [[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]];
        let with_segments = Builder::new()
            .add_points(&square)
            .add_segments(&[[0, 1], [1, 2], [2, 3], [3, 0]])
            .max_area(0.01)
            .build()
            .unwrap();
        let with_polygon = Builder::new()
            .add_polygon(&square)
            .max_area(0.01)
            .build()
            .unwrap();
        assert_eq!(with_segments, with_polygon);
        // Indices can refer to vertices added after the segments
        let later = Builder::new()
            .add_segments(&[[0, 1], [1, 2], [2, 3], [3, 0]])
            .add_points(&square)
            .max_area(0.01)
            .build()
            .unwrap();
        assert_eq!(later, with_segments);
        match Builder::new()
            .add_points(&square)
            .add_segments(&[[0, 4]])
            .build()
        {
            Err(Error::InvalidParameter(msg)) => assert!(msg.contains("[0, 4]")),
            other => panic!("expected InvalidParameter, got {:?}", other.map(|_| ())),
        }
    }
}
