//! Properties of the meshes built by Triangle, checked through the public API only

use std::collections::{BTreeSet, HashSet};
use triangle_rs::{Builder, Delaunay};

/// Deterministic pseudo-random numbers in [0, 1)
fn lcg(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}

fn random_points(n: usize, seed: u64) -> Vec<[f64; 2]> {
    let mut seed = seed;
    (0..n)
        .map(|_| [2. * lcg(&mut seed) - 1., 2. * lcg(&mut seed) - 1.])
        .collect()
}

const SQUARE: [[f64; 2]; 4] = [[1., 1.], [-1., 1.], [-1., -1.], [1., -1.]];
const DIAMOND: [[f64; 2]; 4] = [[0.5, 0.], [0., 0.5], [-0.5, 0.], [0., -0.5]];

/// The square [-1, 1]² with a diamond hole of area 0.5 at the center
fn square_with_hole() -> Builder {
    Builder::new()
        .add_polygon(&SQUARE)
        .add_polygon(&DIAMOND)
        .add_hole([0., 0.])
}

/// Twice the signed area of triangle `abc`, positive if counter-clockwise
fn orient(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Positive if `d` is inside the circumcircle of the counter-clockwise triangle `abc`
fn incircle(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    let [adx, ady] = [a[0] - d[0], a[1] - d[1]];
    let [bdx, bdy] = [b[0] - d[0], b[1] - d[1]];
    let [cdx, cdy] = [c[0] - d[0], c[1] - d[1]];
    let (al, bl, cl) = (
        adx * adx + ady * ady,
        bdx * bdx + bdy * bdy,
        cdx * cdx + cdy * cdy,
    );
    adx * (bdy * cl - bl * cdy) - ady * (bdx * cl - bl * cdx) + al * (bdx * cdy - bdy * cdx)
}

/// Undirected edges of the triangles, as `[min, max]` vertex indices
fn triangle_edges(tri: &Delaunay) -> BTreeSet<[usize; 2]> {
    tri.triangle_iter()
        .flat_map(|t| (0..3).map(move |i| [t[i], t[(i + 1) % 3]]))
        .map(|[a, b]| [a.min(b), a.max(b)])
        .collect()
}

/// Smallest angle of the triangle, in degrees
fn min_angle([a, b, c]: [[f64; 2]; 3]) -> f64 {
    let angle = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
        let u = [q[0] - p[0], q[1] - p[1]];
        let v = [r[0] - p[0], r[1] - p[1]];
        let cos = (u[0] * v[0] + u[1] * v[1]) / (u[0].hypot(u[1]) * v[0].hypot(v[1]));
        cos.clamp(-1., 1.).acos().to_degrees()
    };
    angle(a, b, c).min(angle(b, c, a)).min(angle(c, a, b))
}

/// Area of the convex hull of `points` (Andrew's monotone chain)
fn convex_hull_area(points: &[[f64; 2]]) -> f64 {
    let mut p = points.to_vec();
    p.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut hull: Vec<[f64; 2]> = Vec::new();
    for pass in 0..2 {
        let start = hull.len();
        for &q in &p {
            while hull.len() >= start + 2
                && orient(hull[hull.len() - 2], hull[hull.len() - 1], q) <= 0.
            {
                hull.pop();
            }
            hull.push(q);
        }
        hull.pop();
        if pass == 0 {
            p.reverse();
        }
    }
    (0..hull.len())
        .map(|i| {
            let (a, b) = (hull[i], hull[(i + 1) % hull.len()]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum::<f64>()
        / 2.
}

#[test]
fn triangles_are_counter_clockwise() {
    for tri in [
        Builder::from(random_points(500, 1)).build().unwrap(),
        square_with_hole()
            .min_angle(30.)
            .max_area(0.01)
            .build()
            .unwrap(),
    ] {
        for v in tri.triangle_vertex_iter() {
            assert!(orient(v[0], v[1], v[2]) > 0., "{:?}", v);
        }
    }
}

#[test]
fn empty_circumcircles() {
    // Plain Delaunay triangulation, and conforming Delaunay refinement of a domain with a hole
    for tri in [
        Builder::from(random_points(300, 2)).build().unwrap(),
        square_with_hole()
            .min_angle(25.)
            .max_area(0.02)
            .conforming_delaunay(true)
            .build()
            .unwrap(),
    ] {
        assert!(tri.n_triangles() > 100);
        for [a, b, c] in tri.triangle_vertex_iter() {
            // Sign check: the centroid is inside the circumcircle
            let g = [(a[0] + b[0] + c[0]) / 3., (a[1] + b[1] + c[1]) / 3.];
            assert!(incircle(a, b, c, g) > 0.);
            for &d in tri.vertex_iter() {
                assert!(
                    incircle(a, b, c, d) < 1e-12,
                    "{:?} in circle {:?}",
                    d,
                    [a, b, c]
                );
            }
        }
    }
}

#[test]
fn input_points_are_kept_and_cover_their_convex_hull() {
    let points = random_points(1000, 3);
    let tri = Builder::from(points.clone()).build().unwrap();
    assert_eq!(tri.points, points);
    let used: HashSet<usize> = tri.triangle_iter().flatten().copied().collect();
    assert_eq!(used.len(), points.len());
    let hull = convex_hull_area(&points);
    assert!(
        (tri.area() - hull).abs() < 1e-12 * hull,
        "{} {}",
        tri.area(),
        hull
    );
}

#[test]
fn quality_constraints_are_met() {
    let (angle, area) = (30., 0.005);
    let tri = square_with_hole()
        .min_angle(angle)
        .max_area(area)
        .build()
        .unwrap();
    assert!((tri.area() - 3.5).abs() < 1e-12);
    for v in tri.triangle_vertex_iter() {
        assert!(min_angle(v) >= angle - 1e-9, "{} {:?}", min_angle(v), v);
        assert!(orient(v[0], v[1], v[2]) / 2. <= area * (1. + 1e-12));
    }
    // The constraints are active: without them, the mesh has smaller angles and larger triangles
    let coarse = square_with_hole().build().unwrap();
    assert!(coarse.triangle_vertex_iter().any(|v| min_angle(v) < angle));
    assert!(coarse.triangle_areas().iter().any(|&a| a > area));
}

#[test]
fn steiner_points_are_limited() {
    let unlimited = square_with_hole()
        .min_angle(30.)
        .max_area(0.005)
        .build()
        .unwrap();
    assert!(unlimited.n_vertices() > 100);
    for k in [0, 1, 10, 50] {
        let tri = square_with_hole()
            .min_angle(30.)
            .max_area(0.005)
            .max_steiner_points(k)
            .build()
            .unwrap();
        assert!(
            tri.n_vertices() <= 8 + k,
            "{} > 8 + {}",
            tri.n_vertices(),
            k
        );
        assert!((tri.area() - 3.5).abs() < 1e-12);
    }
}

#[test]
fn segments_are_kept() {
    // The square boundary, random interior points, and an x-monotone polyline through some of them
    let interior: Vec<[f64; 2]> = random_points(200, 4)
        .into_iter()
        .map(|[x, y]| [0.9 * x, 0.9 * y])
        .collect();
    let mut chain: Vec<usize> = (4..204).step_by(10).collect();
    chain.sort_by(|&a, &b| interior[a - 4][0].partial_cmp(&interior[b - 4][0]).unwrap());
    let polyline: Vec<[usize; 2]> = chain.windows(2).map(|w| [w[0], w[1]]).collect();
    let boundary: Vec<[usize; 2]> = (0..4).map(|i| [i, (i + 1) % 4]).collect();
    let builder = Builder::new()
        .add_points(&SQUARE)
        .add_points(&interior)
        .add_segments(&boundary)
        .add_segments(&polyline);

    // Without refinement, every segment is a mesh edge
    let tri = builder.clone().edges(true).build().unwrap();
    let edges = triangle_edges(&tri);
    for &[a, b] in boundary.iter().chain(&polyline) {
        assert!(
            edges.contains(&[a.min(b), a.max(b)]),
            "segment {:?}",
            [a, b]
        );
    }

    // With refinement, segments may be split: the mesh vertices on each segment
    // must be joined by mesh edges from one end to the other
    let tri = builder.min_angle(30.).max_area(0.001).build().unwrap();
    assert!(tri.n_vertices() > 1000);
    let edges = triangle_edges(&tri);
    for &[a, b] in boundary.iter().chain(&polyline) {
        let (pa, pb) = (tri.points[a], tri.points[b]);
        let length2 = (pb[0] - pa[0]).powi(2) + (pb[1] - pa[1]).powi(2);
        let mut on_segment: Vec<(f64, usize)> = tri
            .vertex_iter()
            .enumerate()
            .filter_map(|(i, &p)| {
                let t =
                    ((p[0] - pa[0]) * (pb[0] - pa[0]) + (p[1] - pa[1]) * (pb[1] - pa[1])) / length2;
                let on = (0. ..=1.).contains(&t) && orient(pa, pb, p).abs() < 1e-12;
                on.then_some((t, i))
            })
            .collect();
        on_segment.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
        assert_eq!(on_segment.first().map(|x| x.1), Some(a));
        assert_eq!(on_segment.last().map(|x| x.1), Some(b));
        for w in on_segment.windows(2) {
            let (i, j) = (w[0].1, w[1].1);
            assert!(edges.contains(&[i.min(j), i.max(j)]), "piece {:?}", [i, j]);
        }
    }
}

#[test]
fn edges_and_neighbors_match_triangles() {
    let tri = square_with_hole()
        .min_angle(25.)
        .max_area(0.01)
        .neighbors(true)
        .edges(true)
        .build()
        .unwrap();
    let edges: Vec<[usize; 2]> = tri.edges.clone().unwrap();
    let unique: BTreeSet<[usize; 2]> = edges.iter().map(|&[a, b]| [a.min(b), a.max(b)]).collect();
    assert_eq!(unique.len(), edges.len());
    assert_eq!(unique, triangle_edges(&tri));
    // Euler characteristic of a disk with one hole: V - E + F = 0
    let (v, e, f) = (tri.n_vertices(), edges.len(), tri.n_triangles());
    assert_eq!(v as isize - e as isize + f as isize, 0);
    // Each boundary edge has a triangle on one side only
    let boundary_edges = tri
        .neighbors
        .as_ref()
        .unwrap()
        .iter()
        .flatten()
        .filter(|n| n.is_none())
        .count();
    let markers = tri.point_markers.iter().filter(|&&m| m == 1).count();
    // The outer and inner boundaries are closed loops: as many edges as vertices
    assert_eq!(boundary_edges, markers);
}

#[test]
fn boundary_markers() {
    let tri = square_with_hole()
        .min_angle(25.)
        .max_area(0.01)
        .build()
        .unwrap();
    assert_eq!(tri.point_markers.len(), tri.n_vertices());
    for (&[x, y], &marker) in tri.vertex_iter().zip(&tri.point_markers) {
        let on_square = x.abs().max(y.abs()) > 1. - 1e-12;
        let on_diamond = (x.abs() + y.abs() - 0.5).abs() < 1e-12;
        assert_eq!(marker == 1, on_square || on_diamond, "{:?}", [x, y]);
        assert!(marker == 0 || marker == 1);
    }
}

#[test]
fn duplicate_points() {
    let points = [[0., 0.], [1., 0.], [0., 1.], [1., 0.], [1., 1.]];
    // Duplicates are kept in `points` but not used by any triangle
    let tri = Builder::from(&points[..]).build().unwrap();
    assert_eq!(tri.points, points);
    let used: HashSet<usize> = tri.triangle_iter().flatten().copied().collect();
    assert_eq!(used.len(), 4);
    assert!(!(used.contains(&1) && used.contains(&3)));
    assert!((tri.area() - 1.).abs() < 1e-15);
    // With the `j` switch, they are removed from the output
    let tri = Builder::from(&points[..]).switches("j").build().unwrap();
    assert_eq!(tri.n_vertices(), 4);
    assert!((tri.area() - 1.).abs() < 1e-15);
}

#[test]
fn collinear_points_have_no_triangles() {
    let tri = Builder::from(vec![[0., 0.], [1., 1.], [2., 2.], [3., 3.]])
        .build()
        .unwrap();
    assert_eq!(tri.n_vertices(), 4);
    assert_eq!(tri.n_triangles(), 0);
    assert_eq!(tri.area(), 0.);
}

#[test]
fn builds_are_deterministic() {
    let builder = square_with_hole()
        .add_points(&random_points(100, 5))
        .min_angle(30.)
        .max_area(0.01)
        .neighbors(true)
        .edges(true);
    // The edge order depends on memory addresses (see `Delaunay::edges`): compare the sets
    let normalized = |mut tri: Delaunay| {
        let edges: BTreeSet<[usize; 2]> = tri
            .edges
            .take()
            .unwrap()
            .into_iter()
            .map(|[a, b]| [a.min(b), a.max(b)])
            .collect();
        (tri, edges)
    };
    let first = normalized(builder.build().unwrap());
    for _ in 0..3 {
        assert_eq!(normalized(builder.build().unwrap()), first);
    }
}

#[test]
fn large_and_small_coordinates() {
    // Scale invariance of the plain triangulation, up to the largest accepted coordinates
    let points = random_points(200, 6);
    let reference = Builder::from(points.clone()).build().unwrap();
    for scale in [Builder::MAX_COORDINATE, 1e30, 1e-30] {
        let scaled: Vec<[f64; 2]> = points
            .iter()
            .map(|&[x, y]| [x * scale, y * scale])
            .collect();
        let tri = Builder::from(scaled).build().unwrap();
        assert_eq!(tri.triangles, reference.triangles, "scale {:e}", scale);
    }
    // Refinement at the largest accepted coordinates
    let m = Builder::MAX_COORDINATE;
    let tri = Builder::new()
        .add_polygon(&SQUARE.map(|[x, y]| [x * m, y * m]))
        .min_angle(30.)
        .max_area(m * m / 50.)
        .build()
        .unwrap();
    assert!(tri.n_triangles() > 100);
    assert!((tri.area() / (4. * m * m) - 1.).abs() < 1e-12);
}

#[test]
fn queries() {
    let tri = square_with_hole()
        .min_angle(25.)
        .max_area(0.01)
        .build()
        .unwrap();
    let locator = tri.point_locator();
    // In the hole and outside the mesh
    for p in [[0., 0.], [0.2, 0.2], [1.5, 0.], [0., -1.01]] {
        assert_eq!(tri.which_contains_point(p), None);
        assert_eq!(locator.which_contains_point(p), None);
        let ones = vec![1.; tri.n_vertices()];
        assert!(tri.barycentric_interpolation(p, &ones).is_nan());
        assert!(locator.barycentric_interpolation(p, &ones).is_nan());
    }
    // Barycentric coordinates are the identity at the vertices and sum to 1 inside
    let mut seed = 7;
    for (id, t) in tri.triangle_iter().enumerate() {
        for (k, &i) in t.iter().enumerate() {
            let w = tri.point_into_barycentric(tri.points[i], *t);
            for (j, &wj) in w.iter().enumerate() {
                assert!((wj - (j == k) as u8 as f64).abs() < 1e-12);
            }
        }
        let (u, v) = (lcg(&mut seed), lcg(&mut seed));
        let (u, v) = if u + v > 1. { (1. - u, 1. - v) } else { (u, v) };
        let [a, b, c] = t.map(|i| tri.points[i]);
        let p = [
            a[0] + u * (b[0] - a[0]) + v * (c[0] - a[0]),
            a[1] + u * (b[1] - a[1]) + v * (c[1] - a[1]),
        ];
        let w = tri.point_into_barycentric(p, *t);
        assert!((w.iter().sum::<f64>() - 1.).abs() < 1e-12);
        assert!(w.iter().all(|&x| x > -1e-12));
        assert!(tri.is_point_inside(p, id));
    }
}

#[test]
fn empty_mesh() {
    let tri = Delaunay::new();
    assert_eq!(tri.n_vertices(), 0);
    assert_eq!(tri.n_triangles(), 0);
    assert_eq!(tri.area(), 0.);
    assert_eq!(tri.integral(&[]), 0.);
    assert_eq!(tri.triangle_vertex_iter().len(), 0);
    assert_eq!(tri.which_contains_point([0., 0.]), None);
    assert_eq!(tri.point_locator().which_contains_point([0., 0.]), None);
    assert!(tri.barycentric_interpolation([0., 0.], &[]).is_nan());
}

#[test]
fn display() {
    let tri = square_with_hole().max_area(0.1).build().unwrap();
    let text = tri.to_string();
    assert!(text.contains(&format!("vertices: {}", tri.n_vertices())));
    assert!(text.contains(&format!("triangles: {}", tri.n_triangles())));
    assert!(text.contains("sum : 3.500000"));
}
