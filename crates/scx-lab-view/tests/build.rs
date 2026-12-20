// Written for solidcorex. Apache-2.0.
//! The viewer's build of a case: the drawn mesh matches the lab's report of the body (faces,
//! edges, surface kinds), lies where the case's closed form puts it, and picks the faces a
//! ray must meet.

use std::collections::BTreeMap;

use scx_lab::run::Scope;
use scx_lab::{Mode, Point, Value, load};
use scx_lab_view::CASES;
use scx_lab_view::job::{Request, check, show};
use scx_lab_view::scene::{Scene, norm};
use scx_num::budget::Stop;

fn index(name: &str) -> usize {
    CASES
        .iter()
        .position(|(n, _)| *n == name)
        .unwrap_or(usize::MAX)
}

fn source(name: &str) -> &'static str {
    CASES
        .iter()
        .find(|(n, _)| *n == name)
        .map_or("", |(_, s)| s)
}

fn built(name: &str, point: Point, mode: Mode) -> (scx_lab::run::ModeReport, Scene) {
    let b = show(&Request {
        seq: 1,
        case: index(name),
        source: source(name).into(),
        point,
        mode,
    });
    assert_eq!(b.seq, 1);
    assert!(b.failed.is_none(), "{:?}", b.failed);
    let case = b
        .case
        .unwrap_or_else(|e| unreachable!("{name}: case refused: {e}"));
    let report = check(&case, mode, Scope::Feature, &Stop::new());
    let scene = b
        .scene
        .unwrap_or_else(|e| unreachable!("{name}: no scene: {e}"));
    (report, scene)
}

/// The scene lists every face and edge of the body with the kinds the lab counted, meshes
/// every face, and draws every edge that has a curve.
fn agrees(report: &scx_lab::run::ModeReport, s: &Scene) {
    let [f, e, _] = report.counts.unwrap_or_default();
    assert_eq!(s.faces.len(), f);
    assert_eq!(s.edges.len(), e);
    let mut kinds = BTreeMap::new();
    for face in &s.faces {
        *kinds.entry(face.kind.to_string()).or_insert(0_usize) += 1;
    }
    assert_eq!(kinds, report.surfaces);
    assert!(s.unmeshed.is_empty(), "{:?}", s.unmeshed);
    for (i, face) in s.faces.iter().enumerate() {
        assert!(s.face_of.contains(&i), "face {} has no triangle", face.id);
    }
    for edge in &s.edges {
        if edge.kind != "collapsed" {
            assert!(edge.points.len() >= 2, "edge {} not drawn", edge.id);
        }
    }
}

#[test]
fn sphere_box_fillet_is_drawn_as_built_and_picked_where_its_faces_are() {
    // defaults: sphere radius 10 at the origin, box 6 x 4 with its top 3 above the sphere
    for mode in Mode::BOTH {
        let (report, s) = built("sphere_box_fillet", Point::new(), mode);
        assert!(report.not_made.is_none(), "{:?}", report.not_made);
        agrees(&report, &s);
        // Every point is within the farthest of the sphere (10) and the box's top corners
        // (sqrt(3² + 2² + 13²)), plus the display chord (far below 0.1 at this size).
        let reach = (3.0_f64 * 3.0 + 2.0 * 2.0 + 13.0 * 13.0).sqrt() + 0.1;
        assert!(s.positions.iter().all(|p| norm(*p) <= reach));
        // Straight down the axis: the box's top, a plane at z = 13.
        let (f, t) = s
            .pick_face([0.0, 0.0, 100.0], [0.0, 0.0, -1.0])
            .unwrap_or_else(|| unreachable!("the axis misses"));
        assert_eq!(s.faces.get(f).map(|f| f.kind), Some("plane"));
        assert!((t - 87.0).abs() < 1e-9, "{t}");
        // Along -x at z = -5: the sphere, at x = sqrt(100 - 25), within the chord.
        let (f, t) = s
            .pick_face([100.0, 0.0, -5.0], [-1.0, 0.0, 0.0])
            .unwrap_or_else(|| unreachable!("the side misses"));
        assert_eq!(s.faces.get(f).map(|f| f.kind), Some("sphere"));
        assert!((t - (100.0 - 75.0_f64.sqrt())).abs() < 0.1, "{t}");
        // The round's faces are there (the union alone has none).
        assert!(
            s.faces
                .iter()
                .any(|f| f.kind != "plane" && f.kind != "sphere")
        );
    }
}

#[test]
fn every_bundled_case_builds_at_its_defaults_and_is_drawn_as_built() {
    assert!(CASES.len() >= 2);
    for (name, _) in CASES {
        let (report, s) = built(name, Point::new(), Mode::Prove);
        agrees(&report, &s);
    }
}

#[test]
fn a_point_the_script_refuses_is_reported_and_nothing_is_drawn() {
    let mut p = Point::new();
    p.insert("no_such_parameter".into(), Value::Num(1.0));
    let b = show(&Request {
        seq: 2,
        case: index("sphere_box_fillet"),
        source: source("sphere_box_fillet").into(),
        point: p,
        mode: Mode::Sample,
    });
    assert!(b.case.is_err());
    assert!(b.scene.is_err());
    assert!(b.failed.is_none());
}

/// The entities a failed node's error names (row `PF5779`) are marked on the inputs drawn,
/// each on its own operand: a round too large for a box on a box names one edge it took and
/// the face its rail runs off; a subtraction leaving a slab under the resolution names the
/// slab's face on the body and on the tool. The line says how many are marked.
#[test]
fn what_a_failed_nodes_error_names_is_marked_on_its_inputs() {
    use scx_lab_view::job::failed_inputs;
    let step = "describe(\"step\", \"a box on a box, rounded too large\");\n\
        let a = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0, 2.0, 1.0);\n\
        let b = box(frame([0.5, 0.5, 1.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
        let u = union(a, b);\n\
        show(round(u, between(a, b), 3.0));";
    let slab = "describe(\"slab\", \"a block less all of it but a slab\");\n\
        let a = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
        let b = box(frame([0.00001, -1.0, -1.0], [0.0, 0.0, 1.0]), 2.0, 3.0, 3.0);\n\
        show(subtract(a, b));";
    for (source, faces, edges) in [
        (step, vec!["input f0"], vec!["input e17"]),
        (slab, vec!["body f2", "tool f2"], vec![]),
    ] {
        let case = load(source, &Point::new()).unwrap_or_else(|e| unreachable!("{}", e.message));
        let failed = scx_lab::run::shown_body(&case, Mode::Sample)
            .map(|_| ())
            .unwrap_err();
        let (s, what) = failed_inputs(&case, &failed, Mode::Sample)
            .unwrap_or_else(|| unreachable!("no inputs"));
        let named_faces: Vec<&str> = s
            .faces
            .iter()
            .filter(|f| f.named)
            .map(|f| f.id.as_str())
            .collect();
        let named_edges: Vec<&str> = s
            .edges
            .iter()
            .filter(|e| e.named)
            .map(|e| e.id.as_str())
            .collect();
        assert_eq!(named_faces, faces, "{what}");
        assert_eq!(named_edges, edges, "{what}");
        assert!(s.vertices.is_empty(), "{what}");
        let n = faces.len() + edges.len();
        assert!(
            what.ends_with(&format!("; the {n} entities the error names marked")),
            "{what}"
        );
    }
}

/// Only marks drawn are counted (t2 1218zzHC): a named face the mesh left out (no triangle)
/// and a named edge with no segment (collapsed, or not meshed) are marked but not counted.
#[test]
fn a_named_face_with_no_mesh_or_edge_with_no_segment_is_not_counted() {
    use scx_brep::Entity;
    let step = "describe(\"step\", \"a box on a box, rounded too large\");\n\
        let a = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0, 2.0, 1.0);\n\
        let b = box(frame([0.5, 0.5, 1.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
        let u = union(a, b);\n\
        show(round(u, between(a, b), 3.0));";
    let case = load(step, &Point::new()).unwrap_or_else(|e| unreachable!("{}", e.message));
    let (body, edges) = scx_lab::run::blend_targets(&case, 3, Mode::Sample)
        .unwrap_or_else(|e| unreachable!("{e:?}"));
    let face = body
        .faces()
        .next()
        .map_or_else(|| unreachable!(), scx_brep::Face::id);
    let edge = *edges.first().unwrap_or_else(|| unreachable!());
    let named = [Entity::Face(face), Entity::Edge(edge)];
    let fresh = || Scene::of(&body).unwrap_or_else(|e| unreachable!("{e}"));
    assert_eq!(fresh().name(&body, &named), 2);
    // the face's mesh missing
    let mut s = fresh();
    let slot = s.faces.iter().position(|f| f.id == face.to_string());
    let kept: Vec<bool> = s.face_of.iter().map(|&f| Some(f) != slot).collect();
    let mut k = kept.iter();
    s.triangles.retain(|_| *k.next().unwrap_or(&true));
    let mut k = kept.iter();
    s.normals.retain(|_| *k.next().unwrap_or(&true));
    s.face_of.retain(|&f| Some(f) != slot);
    assert_eq!(s.name(&body, &named), 1);
    assert!(s.faces.iter().any(|f| f.named && f.id == face.to_string()));
    // the edge collapsed to a point
    let mut s = fresh();
    for e in &mut s.edges {
        if e.id == edge.to_string() {
            e.points.truncate(1);
        }
    }
    assert_eq!(s.name(&body, &named), 1);
    assert!(s.edges.iter().any(|e| e.named && e.id == edge.to_string()));
}

#[test]
fn a_failed_steps_inputs_are_drawn_as_they_stood_the_tool_tinted() {
    use scx_lab::case::Node;
    use scx_lab_view::job::{TOOL_TINT, failed_inputs};
    let case = load(source("sphere_box_fillet"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let node = |want: fn(&Node) -> bool| {
        case.nodes
            .iter()
            .position(want)
            .unwrap_or_else(|| unreachable!("no such node"))
    };
    // The round's input: the sphere and box united, before the round (6 faces: the sphere's
    // and five of the box's, its bottom inside the sphere).
    let blend = node(|n| matches!(n, Node::Blend { .. }));
    let at = |node: usize| scx_lab::run::NotMade {
        node,
        kind: "refused".into(),
        name: "test".into(),
        entities: Vec::new(),
    };
    let (s, what) =
        failed_inputs(&case, &at(blend), Mode::Sample).unwrap_or_else(|| unreachable!("no inputs"));
    assert_eq!(s.faces.len(), 6, "{what}");
    assert!(
        s.faces
            .iter()
            .all(|f| f.tint.is_none() && f.id.starts_with("input "))
    );
    assert!(s.faces.iter().any(|f| f.kind == "sphere"));
    // the edges the round took (scx_lab::run::blend_targets): the junction loop, marked
    let marked = s.edges.iter().filter(|e| e.target).count();
    assert!(marked >= 4, "{marked} marked");
    assert!(
        s.edges
            .iter()
            .filter(|e| e.target)
            .all(|e| e.points.len() >= 2)
    );
    // The union's inputs: the sphere as the body, the box as the tool, tinted.
    let union = node(|n| matches!(n, Node::Boolean { .. }));
    let (s, _) =
        failed_inputs(&case, &at(union), Mode::Sample).unwrap_or_else(|| unreachable!("no inputs"));
    let tools: Vec<_> = s
        .faces
        .iter()
        .filter(|f| f.tint == Some(TOOL_TINT))
        .collect();
    assert_eq!(tools.len(), 6);
    assert!(
        tools
            .iter()
            .all(|f| f.kind == "plane" && f.id.starts_with("tool "))
    );
    assert_eq!(s.faces.len(), 7);
    // Picked where its parts are: the box's top (z = 13) straight down the axis.
    let (f, t) = s
        .pick_face([0.0, 0.0, 100.0], [0.0, 0.0, -1.0])
        .unwrap_or_else(|| unreachable!("the axis misses"));
    assert_eq!(s.faces.get(f).and_then(|f| f.tint), Some(TOOL_TINT));
    assert!((t - 87.0).abs() < 1e-9, "{t}");
}

#[test]
fn the_workers_answer_is_the_feature_check_of_the_case_asked() {
    use scx_lab::run::run_mode_check;
    use scx_lab_view::job::serve;
    use scx_lab_view::wire::{Ask, ask_text, failed_of, report_of};
    let ask = Ask {
        seq: 5,
        scope: Scope::Feature,
        case: index("two_cylinders"),
        mode: Mode::Sample,
        point: Point::new(),
        source: None,
    };
    let answer = serve(&ask_text(&ask));
    let (seq, scope, report) = report_of(&answer).unwrap_or_else(|| unreachable!("{answer}"));
    let case = load(source("two_cylinders"), &Point::new())
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let (direct, _) = run_mode_check(&case, Mode::Sample, Scope::Feature, &Stop::new());
    assert_eq!((seq, scope), (5, Scope::Feature));
    assert_eq!(report, direct);
    // a message it cannot read, or a case refused, is answered as failed: never silence
    assert_eq!(
        failed_of(&serve("ask\tnonsense")),
        Some((None, "the worker could not read the ask".to_string()))
    );
    let bad = Ask {
        case: CASES.len(),
        ..ask
    };
    assert_eq!(
        failed_of(&serve(&ask_text(&bad))),
        Some((Some(5), "no such case".to_string()))
    );
}

/// The native check queue (t2 1218zzFB): taken one at a time in order, a stopped check
/// skipped, so whichever order the build thread's automatic Feature check and the button's
/// Full check arrive in, the live one runs.
#[test]
fn the_live_check_runs_whatever_order_the_checks_were_queued_in() {
    use std::sync::Arc;
    use std::sync::mpsc::channel;

    use scx_lab_view::job::next_live;
    let stopped = || {
        let s = Arc::new(Stop::new());
        s.set();
        s
    };
    let live = || Arc::new(Stop::new());
    let order = |queued: Vec<(&'static str, Scope, Arc<Stop>)>| {
        let (tx, rx) = channel();
        for q in queued {
            let _ = tx.send(q);
        }
        drop(tx);
        let mut ran = Vec::new();
        while let Some((name, scope, _)) = next_live(&rx) {
            ran.push((name, scope));
        }
        ran
    };
    // Full asked after the build, its Feature cancelled before it was queued
    assert_eq!(
        order(vec![
            ("feature", Scope::Feature, stopped()),
            ("full", Scope::Full, live()),
        ]),
        [("full", Scope::Full)]
    );
    // the late Feature: the build thread passed its flag test, then Full was asked and
    // queued first; the stale Feature behind it must not displace it
    assert_eq!(
        order(vec![
            ("full", Scope::Full, live()),
            ("feature", Scope::Feature, stopped()),
        ]),
        [("full", Scope::Full)]
    );
    // a later edit cancels Full: its Feature runs
    assert_eq!(
        order(vec![
            ("full", Scope::Full, stopped()),
            ("edit", Scope::Feature, live()),
        ]),
        [("edit", Scope::Feature)]
    );
}

/// The build worker's answer (the browser's build off the page's thread) carries the scene
/// exactly as built: a clean body, and a failed Boolean's inputs with the tool's tint.
#[test]
fn the_build_workers_answer_is_the_scene_as_built() {
    use scx_lab_view::job::serve;
    use scx_lab_view::wire::{Ask, build_text, shown_of, shown_text};
    for name in ["sphere_box_fillet", "two_cylinders"] {
        let ask = Ask {
            seq: 3,
            scope: Scope::Feature,
            case: index(name),
            mode: Mode::Sample,
            point: Point::new(),
            source: None,
        };
        let direct = show(&Request {
            seq: 3,
            case: index(name),
            source: source(name).into(),
            point: Point::new(),
            mode: Mode::Sample,
        });
        let answer = serve(&build_text(&ask));
        let (seq, scene, failed) = shown_of(&answer).unwrap_or_else(|| unreachable!("{name}"));
        assert_eq!(seq, 3);
        assert_eq!(scene, direct.scene, "{name}");
        assert_eq!(failed, direct.failed, "{name}");
    }
    // a scene with tints, targets, marks and unmeshed faces, and none at all
    let mut s = Scene::default();
    s.faces.push(scx_lab_view::scene::FaceInfo {
        id: "tool f1".into(),
        kind: "torus",
        tint: Some(scx_lab_view::job::TOOL_TINT),
        named: true,
        about: vec!["torus".into(), "a\ttabbed \\ line".into()],
    });
    s.edges.push(scx_lab_view::scene::EdgeInfo {
        id: "input e2".into(),
        kind: "circle",
        points: vec![[0.1, 0.2, 0.3], [1.0, -0.0, 5e-324]],
        target: true,
        differs: true,
        unresolved: false,
        named: true,
        about: vec!["circle".into()],
    });
    s.vertices.push(scx_lab_view::scene::VertexMark {
        id: "tool v4".into(),
        at: [-1.5, 0.0, 2.0],
    });
    s.verts.push(scx_lab_view::scene::VertexInfo {
        id: "tool v4".into(),
        at: [-1.5, 0.0, 2.0],
        about: vec!["at (-1.5, 0, 2)".into(), "edges: e1, e2".into()],
    });
    s.unmeshed.push("f9 not meshed:\ttab".into());
    s.centre = [1.0, 2.0, 3.0];
    s.radius = 4.5;
    let failed = Some(("not made: node 2".to_string(), "showing\r".to_string()));
    let back = shown_of(&shown_text(8, &Ok(s.clone()), failed.as_ref()));
    assert_eq!(back, Some((8, Ok(s), failed)));
    let back = shown_of(&shown_text(9, &Err("refused".into()), None));
    assert_eq!(back, Some((9, Err("refused".to_string()), None)));
}

/// A build worker's failure (t2 1218zzFP): its own failure ends it even while idle and fails
/// the build awaited; a numbered failure fails that build only if it is the one awaited (a
/// late failure of 7 with 8 building leaves the worker and 8 alone).
#[test]
fn a_build_workers_failure_ends_only_the_build_it_names() {
    use scx_lab_view::job::{BuildFailure, build_failure};
    let f = |retire, fail| BuildFailure { retire, fail };
    assert_eq!(build_failure(Some(8), Some(7)), f(false, None));
    assert_eq!(build_failure(Some(8), Some(8)), f(false, Some(8)));
    assert_eq!(build_failure(None, Some(8)), f(false, None));
    assert_eq!(build_failure(Some(8), None), f(true, Some(8)));
    assert_eq!(build_failure(None, None), f(true, None));
}

fn sphere_box(seq: u64, mode: Mode) -> Request {
    Request {
        seq,
        case: index("sphere_box_fillet"),
        source: source("sphere_box_fillet").into(),
        point: Point::new(),
        mode,
    }
}

/// A build whose flag is set is not made and draws nothing, its inputs not built either (row
/// PF5901: a build for a value the drag has passed is cancelled through the kernel's own
/// checks).
#[test]
fn a_stopped_build_is_not_made_and_draws_nothing() {
    use scx_lab_view::job::show_until;
    let stop = Stop::new();
    stop.set();
    for mode in Mode::BOTH {
        let b = show_until(&sphere_box(3, mode), &stop);
        assert!(b.case.is_ok(), "{mode:?}");
        assert!(b.failed.is_none(), "{mode:?}: {:?}", b.failed);
        let e = b.scene.err().unwrap_or_default();
        assert!(e.contains("stop"), "{mode:?}: {e}");
    }
}

/// The runner's cancel is real (row PF5901): a build cancelled at once never answers, while
/// the same build started just after it does. Had the first not stopped, it would have come
/// first: it started earlier and costs the same; it is waited for as long again after the
/// second came.
#[test]
fn a_cancelled_build_never_answers() {
    use scx_lab_view::job::{Done, Runner};
    use std::time::Duration;
    let mut runner = Runner::new(|| {});
    runner.start(sphere_box(1, Mode::Prove));
    runner.cancel(1);
    runner.start(sphere_box(2, Mode::Prove));
    let mut got = Vec::new();
    // polls of 5 ms each: until the second came, then as many again
    let (mut polls, mut until) = (0_u32, 120_000_u32);
    while polls < until {
        for d in runner.poll() {
            if let Done::Shown(b) = d {
                got.push(b.seq);
                if b.seq == 2 {
                    until = 2 * polls + 40;
                }
            }
        }
        polls += 1;
        std::thread::sleep(Duration::from_millis(5));
    }
    assert_eq!(got, [2]);
}

/// How long a cancelled build takes to free its thread (row PF5901), on `sphere_box_fillet`
/// under Prove, the slow case: cancelled at fractions of its build time. A measurement, run
/// by hand (`cargo test --release --test build -- --ignored cancel_latency --nocapture`).
#[test]
#[ignore = "a measurement, run by hand"]
#[allow(
    clippy::disallowed_types,
    reason = "a measurement of time, printed, never asserted"
)]
fn cancel_latency() {
    use scx_lab_view::job::show_until;
    use std::sync::Arc;
    use std::time::Instant;
    for mode in Mode::BOTH {
        let t = Instant::now();
        let b = show_until(&sphere_box(1, mode), &Stop::new());
        let whole = t.elapsed();
        assert!(b.scene.is_ok());
        println!("{mode:?}: whole build {:.1} ms", whole.as_secs_f64() * 1e3);
        for f in [0.05, 0.1, 0.25, 0.5, 0.75, 0.9] {
            let stop = Arc::new(Stop::new());
            let s = stop.clone();
            let h = std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn(move || show_until(&sphere_box(1, mode), &s).scene.is_ok())
                .unwrap_or_else(|e| unreachable!("{e}"));
            std::thread::sleep(whole.mul_f64(f));
            let c = Instant::now();
            stop.set();
            let made = h.join().unwrap_or_default();
            let free = c.elapsed();
            println!(
                "{mode:?}: cancelled at {:.0}% ({:.1} ms): free after {:.2} ms{}",
                f * 100.0,
                whole.mul_f64(f).as_secs_f64() * 1e3,
                free.as_secs_f64() * 1e3,
                if made { " (made anyway)" } else { "" }
            );
        }
    }
}

/// PF5922: the curvature read at each mesh vertex from its face's exact surface is the closed
/// form's: a plane is flat; a sphere (radius 10 by the case's defaults, convex) is `+1/10`
/// both ways; a cylinder bends one way only, the same at every vertex of its face; and every
/// triangle has its corners' parameters and curvatures.
#[test]
fn curvature_at_the_mesh_vertices_is_the_closed_forms() {
    let mut seen = BTreeMap::<&str, usize>::new();
    for name in ["sphere_box_fillet", "two_cylinders"] {
        let (_, s) = built(name, Point::new(), Mode::Prove);
        assert_eq!(s.bend.corners.len(), s.triangles.len(), "{name}");
        assert_eq!(s.bend.iso.len(), s.faces.len(), "{name}");
        let mut bends = BTreeMap::<usize, f64>::new();
        for (c, f) in s.bend.corners.iter().zip(&s.face_of) {
            let kind = s.faces.get(*f).map_or("", |f| f.kind);
            for k in c.iter().map(|c| c.k) {
                match kind {
                    "plane" => assert!(k[0].abs() < 1e-12 && k[1].abs() < 1e-12, "{name} {k:?}"),
                    "sphere" => assert!(
                        (k[0] - 0.1).abs() < 1e-9 && (k[1] - 0.1).abs() < 1e-9,
                        "{name} {k:?}"
                    ),
                    "cylinder" => {
                        assert!(k[1].abs() < 1e-12 || k[0].abs() < 1e-12, "{name} {k:?}");
                        let big = if k[0].abs() > k[1].abs() { k[0] } else { k[1] };
                        let first = *bends.entry(*f).or_insert(big);
                        assert!((first - big).abs() < 1e-9, "{name} {first} {big}");
                    }
                    _ => {}
                }
            }
            *seen.entry(kind).or_default() += 1;
        }
    }
    for kind in ["plane", "sphere", "cylinder"] {
        assert!(
            seen.get(kind).is_some_and(|n| *n > 0),
            "{kind} not drawn: {seen:?}"
        );
    }
}
