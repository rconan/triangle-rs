mod common;
use triangle_rs as dtri;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let nodes = [
        [1.5, 1.5],
        [1., 0.],
        [0., 1.],
        [-1., 0.],
        [0., -1.5],
        [0., 0.],
        [-0.5, -0.5],
    ];
    let tri = dtri::Builder::new().add_points(&nodes).build()?;

    println!("Delaunay: {:#?}", tri);
    println!(
        "Found in triangle #{:?}",
        tri.which_contains_point([0.6, 0.5])
    );

    common::mesh_svg(&tri, [-2., 2., -2., 2.], "examples/delaunay.svg")?;
    Ok(())
}
