mod common;
use triangle_rs::Builder;

fn main() {
    let p0 = [1., 1., -1., 1., -1., -1., 1., -1.];
    let p1 = [0.5, 0., 0., 0.5, -0.5, 0., 0., -0.5];
    let mut builder = Builder::new();
    builder
        .add_polygon(&p0)
        .add_polygon(&p1)
        .add_holes(0., 0.);
    let tri = builder.set_switches("pDqa0.01").build();
    println!("{}", tri);
    common::mesh_svg(&tri, [-2., 2., -2., 2.], "examples/box.svg").unwrap();
}
