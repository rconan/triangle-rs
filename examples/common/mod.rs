//! Minimal SVG plot of a triangulation, shared by the examples
use std::{fs, io};
use triangle_rs::Delaunay;

/// Writes the mesh edges of `tri` to an SVG file, mapping `[xmin, xmax, ymin, ymax]` to a 600x600 canvas
pub fn mesh_svg(tri: &Delaunay, bounds: [f64; 4], path: &str) -> io::Result<()> {
    let [x0, x1, y0, y1] = bounds;
    let size = 600.;
    let px = |x: f64| (x - x0) / (x1 - x0) * size;
    let py = |y: f64| (y1 - y) / (y1 - y0) * size;
    let mut svg = format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{0}" height="{0}"><rect width="100%" height="100%" fill="white"/><g fill="none" stroke="black" stroke-width="0.5">"#,
        size
    );
    for t in tri.triangle_vertex_iter() {
        let pts: Vec<String> = t
            .iter()
            .map(|&(x, y)| format!("{:.2},{:.2}", px(x), py(y)))
            .collect();
        svg.push_str(&format!(r#"<polygon points="{}"/>"#, pts.join(" ")));
    }
    svg.push_str("</g></svg>\n");
    fs::write(path, svg)
}
