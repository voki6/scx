// Written for solidcorex. Apache-2.0.
//! The NURBS switch (PF5895): the standard parameter `nurbs`, the final operation's inputs
//! converted to NURBS by scx's own conversion, and volume and area unchanged by it, against
//! closed forms; and the sphere-and-box case's `fillet_top`, its box's top edges picked by plane.

use scx_lab::case::{Edges, NURBS, Node, Range};
use scx_lab::run::{blend_targets, final_inputs, run_mode, surfaces};
use scx_lab::{Mode, Point, Value, load};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};

const SPHERE_BOX: &str = include_str!("../cases/sphere_box_fillet.rhai");
const TWO_CYLINDERS: &str = include_str!("../cases/two_cylinders.rhai");

fn at(pairs: &[(&str, &str)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| {
            let v = v
                .parse::<f64>()
                .map_or_else(|_| Value::Text((*v).to_string()), Value::Num);
            ((*k).to_string(), v)
        })
        .collect()
}

/// The volume and area of `body`, with their estimated errors.
fn measures(body: &scx_brep::Brep) -> ((f64, f64), (f64, f64)) {
    let acc = RelAccuracy::new(1e-10).unwrap_or_else(|e| unreachable!("{e:?}"));
    let mut scratch = scx_brep::op::Scratch::new();
    let v = scx_mass::volume(
        body,
        acc,
        &mut scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| unreachable!("volume: {e:?}"));
    let a = scx_mass::area(
        body,
        acc,
        &mut scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| unreachable!("area: {e:?}"));
    ((v.value, v.error), (a.value, a.error))
}

/// `got` within `slack` times its estimated error, plus 1e-9 relative, of `truth`.
fn near(what: &str, (got, err): (f64, f64), truth: f64) {
    let allowed = 4.0 * err + 1e-9 * truth.abs();
    assert!(
        (got - truth).abs() <= allowed,
        "{what}: {got} vs {truth} (gap {:.3e}, allowed {allowed:.3e})",
        (got - truth).abs()
    );
}

#[test]
fn every_case_has_the_nurbs_switch_last_and_off() {
    for src in [SPHERE_BOX, TWO_CYLINDERS] {
        let c = load(src, &Point::new()).unwrap_or_else(|e| unreachable!("{}", e.message));
        let last = c.params.last().unwrap_or_else(|| unreachable!("no params"));
        assert_eq!(last.name, NURBS);
        assert_eq!(last.default, Value::Text("off".into()));
        assert!(matches!(&last.range, Range::Choice(o) if o == &["off", "on"]));
        assert!(!c.nurbs());
        assert_eq!(c.point.get(NURBS), Some(&Value::Text("off".into())));
        let on =
            load(src, &at(&[("nurbs", "on")])).unwrap_or_else(|e| unreachable!("{}", e.message));
        assert!(on.nurbs());
        assert!(load(src, &at(&[("nurbs", "maybe")])).is_err());
    }
    // a script may not declare it itself
    let own = "describe(\"x\", \"y\"); let n = choice(\"nurbs\", \"off\", [\"off\", \"on\"]);";
    assert!(load(own, &Point::new()).is_err_and(|e| e.message.contains("twice")));
}

#[test]
fn the_final_operation_is_the_shown_shape_and_its_operands() {
    let round = load(SPHERE_BOX, &Point::new()).unwrap_or_else(|e| unreachable!("{}", e.message));
    // sphere 0, box 1, union 2, round 3: the round's input is the union
    assert_eq!(round.final_operation(), Some((3, vec![2])));
    let union = load(SPHERE_BOX, &at(&[("blend", "none")]))
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    assert_eq!(union.final_operation(), Some((2, vec![0, 1])));
}

/// The sphere and the box before their union, converted: each face a NURBS surface, the
/// volumes and areas those of the closed forms (4/3 pi R^3, 4 pi R^2; w d h, 2(wd + wh + dh)).
#[test]
fn converted_primitives_keep_their_closed_form_volume_and_area() {
    let case = load(SPHERE_BOX, &at(&[("blend", "none"), ("nurbs", "on")]))
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let inputs = final_inputs(&case, Mode::Sample).unwrap_or_else(|e| unreachable!("{e:?}"));
    assert_eq!(inputs.len(), 2);
    let (r, w, d, rise, sink) = (10.0_f64, 6.0_f64, 4.0_f64, 3.0_f64, 1.0_f64);
    let hd = (w * w + d * d).sqrt() / 2.0;
    let h = (r + rise) - ((r * r - hd * hd).sqrt() - sink);
    let pi = std::f64::consts::PI;
    let truth = [
        (4.0 / 3.0 * pi * r * r * r, 4.0 * pi * r * r),
        (w * d * h, 2.0 * (w * d + w * h + d * h)),
    ];
    for ((node, body, report), (volume, area)) in inputs.iter().zip(truth) {
        assert!(report.inexact.is_empty(), "node {node}: {report:?}");
        assert_eq!(report.exact + report.already, report.faces, "node {node}");
        let kinds = surfaces(body);
        assert_eq!(
            kinds.keys().collect::<Vec<_>>(),
            ["nurbs"],
            "node {node}: {kinds:?}"
        );
        let (v, a) = measures(body);
        near(&format!("node {node} volume"), v, volume);
        near(&format!("node {node} area"), a, area);
    }
}

/// The union before the round, converted: only NURBS faces, the same volume and area as the
/// union as built (whose own are checked against the sphere's and box's closed forms by the
/// union's construction: the conversion is what is tested here).
#[test]
fn a_converted_union_keeps_its_volume_and_area() {
    let off = load(SPHERE_BOX, &Point::new()).unwrap_or_else(|e| unreachable!("{}", e.message));
    let on =
        load(SPHERE_BOX, &at(&[("nurbs", "on")])).unwrap_or_else(|e| unreachable!("{}", e.message));
    let (built, _) = blend_targets(&off, 3, Mode::Sample).unwrap_or_else(|e| unreachable!("{e:?}"));
    let (converted, edges) =
        blend_targets(&on, 3, Mode::Sample).unwrap_or_else(|e| unreachable!("{e:?}"));
    // the same edges are taken: the twin keeps every id and every face's origin
    assert!(edges.len() >= 4, "{edges:?}");
    let kinds = surfaces(&converted);
    assert_eq!(kinds.keys().collect::<Vec<_>>(), ["nurbs"], "{kinds:?}");
    let ((v0, _), (a0, _)) = measures(&built);
    let (v, a) = measures(&converted);
    near("union volume", v, v0);
    near("union area", a, a0);
    let report = run_mode(&on, Mode::Sample);
    let c = report
        .nurbs
        .unwrap_or_else(|| unreachable!("no conversion reported"));
    assert_eq!((c.node, c.inputs.len()), (3, 1));
    assert!(c.exact(), "{c:?}");
    // scx's conversion rewrites surfaces only (module docs of scx_lab::nurbs)
    assert!(c.inputs.iter().all(|i| i.curves_left > 0));
    // switch off, nothing is converted or said
    assert_eq!(run_mode(&off, Mode::Sample).nurbs, None);
}

/// `fillet_top`: the box's four top edges, picked by the plane of its top face, are rounded
/// before the union.
#[test]
fn fillet_top_rounds_the_four_edges_of_the_boxs_top() {
    let case = load(SPHERE_BOX, &at(&[("fillet_top", "on")]))
        .unwrap_or_else(|e| unreachable!("{}", e.message));
    let top = case
        .nodes
        .iter()
        .position(|n| {
            matches!(
                n,
                Node::Blend {
                    from: Edges::InPlane { .. },
                    ..
                }
            )
        })
        .unwrap_or_else(|| unreachable!("no top round"));
    let (body, edges) =
        blend_targets(&case, top, Mode::Sample).unwrap_or_else(|e| unreachable!("{e:?}"));
    assert_eq!(body.faces().len(), 6, "the box alone");
    assert_eq!(edges.len(), 4, "{edges:?}");
    // too big a top round for the box is the script's error
    assert!(
        load(
            SPHERE_BOX,
            &at(&[("fillet_top", "on"), ("d", "1.0"), ("top_fillet", "0.5")])
        )
        .is_err()
    );
}
