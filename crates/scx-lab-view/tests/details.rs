// Written for solidcorex. Apache-2.0.
//! The details a hover or a pick shows (row PF5985): a box with a cylindrical hole through it
//! names each face's surface and parameters, each edge's curve, length and faces, each
//! vertex's position and edges, and the case's shapes each face came from; the details travel
//! with the scene from the build worker; and an edge or a vertex behind the body is not picked.

use scx_lab::{Mode, Point};
use scx_lab_view::app::{Pick, details};
use scx_lab_view::job::{Request, show};
use scx_lab_view::scene::Scene;
use scx_lab_view::wire::{shown_of, shown_text};

/// A 10 mm cube from the origin with a hole of radius 2 through it along z, about (5, 5).
const HOLED: &str = r#"
describe("holed_box", "A cube with a hole through it");
let cube = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 10.0, 10.0, 10.0);
let bore = cylinder(frame([5.0, 5.0, -1.0], [0.0, 0.0, 1.0]), 2.0, 12.0);
show(subtract(cube, bore));
"#;

fn holed() -> Scene {
    let b = show(&Request {
        seq: 1,
        case: usize::MAX,
        source: HOLED.into(),
        point: Point::new(),
        mode: Mode::Sample,
    });
    assert!(b.failed.is_none(), "{:?}", b.failed);
    b.scene.unwrap_or_else(|e| unreachable!("no scene: {e}"))
}

fn has(lines: &[String], want: &str) -> bool {
    lines.iter().any(|l| l == want)
}

#[test]
fn a_holed_boxs_details_name_each_kind_and_its_parameters() {
    let s = holed();
    // six planes and the bore
    assert_eq!(s.faces.len(), 7);
    let bore: Vec<usize> = (0..s.faces.len())
        .filter(|&i| s.faces.get(i).is_some_and(|f| f.kind == "cylinder"))
        .collect();
    let [bore] = bore.as_slice() else {
        unreachable!("one cylinder face: {:?}", s.faces)
    };
    let d = details(&s, &s.verts, Pick::Face(*bore));
    assert!(d.first().is_some_and(|h| h.starts_with("face ")), "{d:?}");
    assert!(has(&d, "radius 2"), "{d:?}");
    assert!(
        has(&d, "axis (0, 0, 1)") || has(&d, "axis (0, 0, -1)"),
        "{d:?}"
    );
    // the axis passes through (5, 5)
    assert!(
        d.iter().any(|l| l.starts_with("axis point (5, 5, ")),
        "{d:?}"
    );
    assert!(has(&d, "from node 1 (cylinder r 2, h 12)"), "{d:?}");
    // the bore's area from the drawn mesh: 2 pi r h = 40 pi, the chords a little inside it
    let area = d
        .iter()
        .find_map(|l| l.strip_prefix("area ")?.strip_suffix(" (drawn mesh)"))
        .and_then(|a| a.parse::<f64>().ok())
        .unwrap_or(0.0);
    let exact = 40.0 * std::f64::consts::PI;
    assert!(
        area <= exact * (1.0 + 1e-9) && area > exact * 0.98,
        "{area}"
    );
    // the top face: a plane at z = 10 facing up, made by the cube
    let top = (0..s.faces.len())
        .map(|i| details(&s, &s.verts, Pick::Face(i)))
        .find(|d| has(d, "normal (0, 0, 1)") && d.iter().any(|l| l.ends_with(", 10)")))
        .unwrap_or_else(|| unreachable!("no top face"));
    assert!(has(&top, "plane"), "{top:?}");
    assert!(has(&top, "from node 0 (block 10 x 10 x 10)"), "{top:?}");
    // its edges: four lines and the bore's rim
    assert!(has(&top, "5 edges") || has(&top, "6 edges"), "{top:?}");
}

#[test]
fn a_holed_boxs_edges_and_vertices_say_their_curve_length_faces_and_place() {
    let s = holed();
    let edges: Vec<Vec<String>> = (0..s.edges.len())
        .map(|i| details(&s, &s.verts, Pick::Edge(i)))
        .collect();
    // the cube's 12 edges and the bore's seam are lines of length 10; each cube edge lies
    // between two faces, the seam between the bore and itself
    let lines: Vec<&Vec<String>> = edges.iter().filter(|d| has(d, "line")).collect();
    assert_eq!(lines.len(), 13, "{edges:?}");
    let mut seams = 0;
    for d in &lines {
        assert!(has(d, "length 10"), "{d:?}");
        let faces = d
            .iter()
            .find_map(|l| l.strip_prefix("faces: "))
            .unwrap_or_default();
        let [a, b] = faces.split(", ").collect::<Vec<_>>()[..] else {
            unreachable!("two faces: {d:?}")
        };
        if a == b {
            seams += 1;
            assert!(has(d, "direction (0, 0, 12)"), "{d:?}");
        }
    }
    assert_eq!(seams, 1, "{edges:?}");
    // the rims are circles of radius 2 about the axis; whole or in arcs, their lengths add
    // up to two circumferences
    let rims: Vec<&Vec<String>> = edges
        .iter()
        .filter(|d| d.iter().any(|l| l.starts_with("circle")))
        .collect();
    assert!(!rims.is_empty(), "{edges:?}");
    let mut total = 0.0;
    for d in &rims {
        assert!(has(d, "radius 2"), "{d:?}");
        assert!(d.iter().any(|l| l.starts_with("centre (5, 5, ")), "{d:?}");
        total += d
            .iter()
            .find_map(|l| l.strip_prefix("length "))
            .and_then(|l| l.parse::<f64>().ok())
            .unwrap_or(0.0);
    }
    let want = 8.0 * std::f64::consts::PI;
    // each length is written to 6 decimals
    assert!((total - want).abs() < 1e-5, "{total} {want}");
    // the cube's corner at the origin: three edges
    let corner = (0..s.verts.len())
        .map(|i| details(&s, &s.verts, Pick::Vertex(i)))
        .find(|d| has(d, "at (0, 0, 0)"))
        .unwrap_or_else(|| unreachable!("no corner at the origin: {:?}", s.verts));
    assert!(
        corner.first().is_some_and(|h| h.starts_with("vertex ")),
        "{corner:?}"
    );
    let edges_line = corner
        .iter()
        .find_map(|l| l.strip_prefix("edges: "))
        .unwrap_or_default();
    assert_eq!(edges_line.split(", ").count(), 3, "{corner:?}");
}

#[test]
fn the_details_travel_with_the_scene_from_the_build_worker() {
    let s = holed();
    let text = shown_text(4, &Ok(s.clone()), None);
    let (seq, back, _) = shown_of(&text).unwrap_or_else(|| unreachable!("unread"));
    assert_eq!(seq, 4);
    let back = back.unwrap_or_else(|e| unreachable!("{e}"));
    assert!(back.faces.iter().all(|f| !f.about.is_empty()));
    assert_eq!(back, s);
}

#[test]
fn an_edge_hidden_behind_the_body_is_not_picked() {
    let s = holed();
    // looking along +y at the cube's front face (y = 0), x and z the screen, just above its
    // bottom: the front bottom edge (y = 0) and the back one (y = 10) both project onto the
    // pointer's row; the back one, listed first, is behind the front face
    let project = |p: [f64; 3]| Some([p[0], p[2]]);
    let ray = ([5.0, -100.0, 0.1], [0.0, 1.0, 0.0]);
    let bottom =
        |d: &Vec<String>| has(d, "direction (10, 0, 0)") || has(d, "direction (-10, 0, 0)");
    let order: Vec<String> = s
        .edges
        .iter()
        .filter(|e| bottom(&e.about) && e.about.get(1).is_some_and(|l| l.ends_with(", 0)")))
        .filter_map(|e| e.about.get(1).cloned())
        .collect();
    assert_eq!(order, ["point (10, 10, 0)", "point (0, 0, 0)"], "{order:?}");
    let picked = s
        .pick_edge([5.0, 0.1], 0.5, ray, project)
        .and_then(|i| s.edges.get(i))
        .map_or_else(Vec::new, |e| e.about.clone());
    assert!(has(&picked, "point (0, 0, 0)"), "{picked:?}");
}

#[test]
fn a_vertex_hidden_behind_the_body_is_not_picked() {
    let s = holed();
    // looking down z from above the corner at the origin, straight on (x, y the screen):
    // the corner on top is seen, the one under it is behind the top face
    let project = |p: [f64; 3]| Some([p[0], p[1]]);
    let ray = ([0.1, 0.1, 100.0], [0.0, 0.0, -1.0]);
    let i = s
        .pick_vertex(&s.verts, [0.1, 0.1], 0.5, ray, project)
        .unwrap_or_else(|| unreachable!("no vertex picked"));
    assert_eq!(s.verts.get(i).map(|v| v.at), Some([0.0, 0.0, 10.0]));
    // from below, the other
    let ray = ([0.1, 0.1, -100.0], [0.0, 0.0, 1.0]);
    let i = s
        .pick_vertex(&s.verts, [0.1, 0.1], 0.5, ray, project)
        .unwrap_or_else(|| unreachable!("no vertex picked"));
    assert_eq!(s.verts.get(i).map(|v| v.at), Some([0.0, 0.0, 0.0]));
}
