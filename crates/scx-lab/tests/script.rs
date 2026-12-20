// Written for solidcorex. Apache-2.0.
//! The script host: what a case declares, and the errors a bad script or point gets.

use scx_lab::case::{Node, Range, Value};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/two_cylinders.rhai");

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

#[test]
fn the_two_cylinders_declare_their_parameters_and_recipe() {
    let c = load(CASE, &Point::new()).unwrap_or_default();
    assert_eq!(c.name, "two_cylinders");
    let names: Vec<&str> = c.params.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["rb", "lean", "blend", "size", "nurbs"]);
    assert!(matches!(c.params.get(2).map(|p| &p.range), Some(Range::Choice(o)) if o.len() == 3));
    // Two cylinders, their union and the round (the default blend).
    assert_eq!(c.nodes.len(), 4);
    assert!(matches!(
        c.nodes.last(),
        Some(Node::Blend {
            from: scx_lab::case::Edges::Between(0, 1),
            ..
        })
    ));
    assert_eq!(c.shown(), Some(3));
    assert_eq!(
        c.sweeps.first().and_then(scx_lab::case::Sweep::size),
        Some(4 * 3 * 3 * 2)
    );
    assert_eq!(c.gates.len(), 3);
}

#[test]
fn a_point_sets_the_values_and_the_recipe_follows() {
    let c = load(
        CASE,
        &at(&[
            ("blend", Value::Text("none".into())),
            ("lean", Value::Num(30.0)),
        ]),
    )
    .unwrap_or_default();
    assert_eq!(c.nodes.len(), 3);
    assert_eq!(c.point.get("lean"), Some(&Value::Num(30.0)));
    let Some(Node::Cylinder { at, height, .. }) = c.nodes.get(1) else {
        panic!("b is not a cylinder: {:?}", c.nodes.get(1));
    };
    // B leans 30 degrees off A's axis and ends 2 past A's wall: 1 / sin 30 + 2.
    assert!(
        (at.z[0] - 3f64.sqrt() / 2.0).abs() < 1e-15 && (height - 4.0).abs() < 1e-14,
        "{at:?} {height}"
    );
}

#[test]
fn values_outside_a_range_and_unknown_names_are_refused() {
    let e = load(CASE, &at(&[("rb", Value::Num(3.0))]))
        .err()
        .map(|e| e.message);
    assert!(
        e.as_deref()
            .is_some_and(|m| m.contains("param rb = 3.0: outside its range")),
        "{e:?}"
    );
    let e = load(CASE, &at(&[("blend", Value::Text("weld".into()))]))
        .err()
        .map(|e| e.message);
    assert!(
        e.as_deref()
            .is_some_and(|m| m.contains("outside its range")),
        "{e:?}"
    );
    let e = load(CASE, &at(&[("height", Value::Num(1.0))]))
        .err()
        .map(|e| e.message);
    assert_eq!(e.as_deref(), Some("no parameter height"));
}

#[test]
fn a_bad_script_names_its_line_and_a_runaway_one_stops() {
    let e = load(
        "describe(\"x\", \"y\");\nlet a = cylinder(frame([0, 0], [0, 0, 1]), 1.0, 2.0);",
        &Point::new(),
    )
    .err();
    assert!(
        e.as_ref()
            .is_some_and(|e| e.line == Some(2) && e.message.contains("not three numbers")),
        "{e:?}"
    );
    let e = load("describe(\"x\", \"y\"); loop { }", &Point::new()).err();
    assert!(e.is_some_and(|e| e.message.contains("operations")));
    // No platform maths and no files: only what the lab registers.
    let e = load("describe(\"x\", \"y\"); let t = exp(1.0);", &Point::new()).err();
    assert!(e.is_some_and(|e| e.message.contains("exp")));
}

#[test]
fn the_sphere_case_crosses_the_seam_where_it_says() {
    let src = include_str!("../cases/sphere_box_fillet.rhai");
    // the old drop-down's positions, as the angle and poles that give them at the default
    // sizes (w 6, d 4): the box turned by 360 - atan2(k d, w) degrees
    let turn = |k: f64| 360.0 - scx_num::fmath::atan2(k * 4.0, 6.0).to_degrees();
    let at = |angle: f64, poles: &str| {
        let p: Point = [
            ("angle".to_string(), Value::Num(angle)),
            ("poles".to_string(), Value::Text(poles.to_string())),
        ]
        .into();
        load(src, &p)
    };
    for (name, angle, poles) in [
        ("face_mid", 0.0, "vertical"),
        ("face_near_corner", turn(0.9), "vertical"),
        ("corner", turn(1.0), "vertical"),
        ("clear", 0.0, "horizontal"),
    ] {
        let case = at(angle, poles);
        assert!(
            case.as_ref().is_ok_and(|c| c.shown().is_some()),
            "{name}: {case:?}"
        );
    }
    // an angle is a number of degrees from 0 to 359
    assert!(at(360.0, "vertical").is_err());
    assert!(at(-1.0, "vertical").is_err());
    // At the corner the box is turned so a corner lies on +x, the seam's half-plane: the box
    // frame's x axis is (cos t, sin t, 0) with t = -atan2(d, w).
    let Ok(case) = at(turn(1.0), "vertical") else {
        panic!()
    };
    let boxes: Vec<_> = case
        .nodes
        .iter()
        .filter_map(|n| match n {
            Node::Block { at, size } => Some((*at, *size)),
            _ => None,
        })
        .collect();
    let [(at, size)] = boxes.as_slice() else {
        panic!("{boxes:?}")
    };
    let corner = [
        at.origin[0] + size[0] * at.x[0] - size[1] * at.x[1],
        at.origin[1] + size[0] * at.x[1] + size[1] * at.x[0],
    ];
    assert!(corner[1].abs() < 1e-12 && corner[0] > 0.0, "{corner:?}");
    // A box too wide for the sphere is the script's error, not a kernel run.
    let wide: Point = [
        ("w".to_string(), Value::Num(18.0)),
        ("d".to_string(), Value::Num(18.0)),
    ]
    .into();
    assert!(load(src, &wide).is_err());
    // Every sweep and gate point lies in range and loads.
    let Ok(defaults) = load(src, &Point::new()) else {
        panic!()
    };
    for p in defaults
        .sweeps
        .iter()
        .flat_map(scx_lab::case::Sweep::points)
        .chain(defaults.gates.clone())
    {
        assert!(load(src, &p).is_ok(), "{p:?}");
    }
}

#[test]
fn a_sweep_past_the_host_limit_is_refused_before_it_is_made() {
    // 10 000 x 10 000 points: refused from the axes' lengths alone, at once.
    let source = "describe(\"big\", \"a big sweep\");\n\
        let a = param(\"a\", 1.0, #{ min: 0.0, max: 2.0, unit: \"mm\" });\n\
        let b = param(\"b\", 1.0, #{ min: 0.0, max: 2.0, unit: \"mm\" });\n\
        show(sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), a + b));\n\
        sweep(\"grid\", #{ a: steps(0.1, 2.0, 10000), b: steps(0.1, 2.0, 10000) });";
    let e = load(source, &Point::new());
    assert!(
        e.as_ref()
            .is_err_and(|e| e.message.contains("more than 65536 points")),
        "{e:?}"
    );
    // a value outside its range on one axis is found without expanding the grid
    let source = source.replace("steps(0.1, 2.0, 10000) })", "[0.5, 3.0] })");
    let e = load(&source, &Point::new());
    assert!(
        e.as_ref()
            .is_err_and(|e| e.message.contains("outside its range")),
        "{e:?}"
    );
}

#[test]
fn a_shared_operand_is_walked_once() {
    // x = union(x, x) forty times: 2^40 paths to the box, one primitive.
    let source = "describe(\"shared\", \"a doubled recipe\");\n\
        let x = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);\n\
        let i = 0; while i < 40 { x = union(x, x); i += 1; }\n\
        show(x);";
    let c = load(source, &Point::new()).unwrap_or_default();
    assert_eq!(c.nodes.len(), 41);
    assert_eq!(c.primitives(40), std::collections::BTreeSet::from([0]));
}

#[test]
fn a_sweep_naming_no_parameter_or_with_no_values_is_refused() {
    // t2 1218zzDJ: `typo: []` names no parameter and has no values; it ran zero points.
    let base = "describe(\"typo\", \"a sweep with a bad axis\");\n\
        let r = param(\"r\", 1.0, #{ min: 0.5, max: 2.0, unit: \"mm\" });\n\
        show(sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), r));\n";
    for (sweep, says) in [
        ("sweep(\"grid\", #{ typo: [] });", "names no parameter typo"),
        (
            "sweep(\"grid\", #{ typo: [1.0] });",
            "names no parameter typo",
        ),
        ("sweep(\"grid\", #{ r: [] });", "axis r has no values"),
        ("sweep(\"grid\", #{});", "no axes"),
    ] {
        let e = load(&format!("{base}{sweep}"), &Point::new());
        assert!(
            e.as_ref().is_err_and(|e| e.message.contains(says)),
            "{sweep}: {e:?}"
        );
    }
    // the same script with a declared, non-empty axis loads
    let ok = load(
        &format!("{base}sweep(\"grid\", #{{ r: [1.0, 1.5] }});"),
        &Point::new(),
    );
    assert!(ok.is_ok_and(|c| c.sweeps[0].size() == Some(2)));
}
