mod common;
use triangle_rs::Builder;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let p0 = [[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]];
    let p1 = [[0.5, 0.], [0., 0.5], [-0.5, 0.], [0., -0.5]];
    let tri = Builder::new()
        .add_polygon(&p0)
        .add_polygon(&p1)
        .add_hole([0., 0.])
        .min_angle(20.)
        .max_area(0.01)
        .conforming_delaunay(true)
        .build()?;
    println!("{}", tri);
    common::mesh_svg(&tri, [-2., 2., -2., 2.], "examples/box.svg")?;
    Ok(())
}
