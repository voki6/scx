// Written for solidcorex. Apache-2.0.
//! Pinned cases: the gate over every pin a person approved (`baselines/`), and recording and
//! comparing with bodies built here (no pin is committed until one is approved in the viewer).

use std::path::Path;

use scx_brep::Brep;
use scx_lab::case::Value;
use scx_lab::pin::{Allowance, Comparison, Pin, Verdict, compare, compare_within};
use scx_lab::run::{Mode, shown_body};
use scx_lab::{Point, load, sweep};
use scx_num::budget::Budget;

const CASE: &str = include_str!("../cases/two_cylinders.rhai");

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn union_at(rb: f64) -> Point {
    at(&[
        ("blend", Value::Text("none".into())),
        ("rb", Value::Num(rb)),
    ])
}

/// The gate: every pinned case rebuilt and each edge within reach of its recorded body.
#[test]
fn every_pin_holds() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut failed = Vec::new();
    // the folder is committed (empty until a pin is approved): a missing or unreadable one
    // fails here rather than passing as an empty set
    let files = sweep::pin_files(&root.join("baselines"));
    let Ok(files) = files else {
        panic!("{files:?}");
    };
    for path in files {
        let text = std::fs::read_to_string(&path).unwrap_or_default();
        match Pin::parse(&text)
            .map_err(|e| e.to_string())
            .and_then(|p| sweep::rebuild(root, &p))
        {
            Ok(c) if c.holds() => {}
            Ok(c) => failed.push(format!("{}: {}", path.display(), c.json().line())),
            Err(e) => failed.push(format!("{}: {e}", path.display())),
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

#[test]
fn a_pin_reads_back_and_its_rebuild_holds_exactly() {
    let pin = sweep::record(
        CASE,
        "cases/two_cylinders.rhai",
        &union_at(0.5),
        Mode::Sample,
        "0000000000",
        "a test",
        Allowance::NONE,
    );
    let pin = pin.and_then(|p| p.to_text().map_err(|e| e.to_string()));
    let back = pin
        .as_ref()
        .map_err(Clone::clone)
        .and_then(|t| Pin::parse(t).map_err(|e| e.to_string()));
    let Ok(back) = back else {
        panic!("{back:?}");
    };
    // Every parameter is recorded, defaults too, the standard nurbs switch among them.
    assert_eq!(back.point.len(), 5);
    assert_eq!(back.point.get("nurbs"), Some(&Value::Text("off".into())));
    assert_eq!(back.point.get("lean"), Some(&Value::Num(90.0)));
    // The record keeps every bit: written again, the same text.
    assert_eq!(back.to_text().ok(), pin.ok());
    let c = sweep::rebuild(Path::new(env!("CARGO_MANIFEST_DIR")), &back);
    assert!(
        c.as_ref().is_ok_and(|c| c.holds() && c.worst == 0.0),
        "{c:?}"
    );
}

fn body(rb: f64) -> Brep {
    let b = load(CASE, &union_at(rb))
        .ok()
        .and_then(|c| shown_body(&c, Mode::Prove).ok());
    let Some(b) = b else {
        panic!("not built at rb {rb}");
    };
    b
}

/// The union at rb 0.5 against a rebuild at `rb`, with `allowance` mm.
fn against_by(rb: f64, allowance: f64) -> Comparison {
    let Some(a) = Allowance::new(allowance) else {
        panic!("allowance {allowance}");
    };
    let c = compare(&body(0.5), &body(rb), a);
    let Ok(c) = c else {
        panic!("{c:?}");
    };
    c
}

/// The union at rb 0.5 against a rebuild at `rb`.
fn against(rb: f64) -> Comparison {
    against_by(rb, 0.0)
}

#[test]
fn a_deviation_inside_twice_the_resolution_holds() {
    // B's edges move by 1e-5 mm: inside the two bodies' resolutions summed (each 1e-5).
    let c = against(0.500_01);
    assert_eq!(c.reach, 2.0 * c.resolutions[0], "{c:?}");
    assert!(c.reach > 1e-5, "{c:?}");
    assert!(c.holds(), "{}", c.json().line());
    assert!(c.worst > 0.0, "{c:?}");
}

#[test]
fn a_moved_edge_fails_and_is_named_with_its_distance() {
    // 3e-5 mm: just past twice the resolution.
    let c = against(0.500_03);
    assert!(!c.holds(), "{c:?}");
    // The same topology: only B's edges moved.
    assert_eq!(c.counts[0], c.counts[1]);
    // B's top rim and the joint moved by about the change of radius, past the reach; A's
    // edges stayed where they were.
    assert!(
        !c.moved.is_empty() && c.moved.len() < c.counts[0][1],
        "{c:?}"
    );
    assert!(
        c.moved
            .iter()
            .all(|d| d.distance > c.reach && d.distance < 1e-4 && d.nearest.is_some()),
        "{c:?}"
    );
    // Proved, not sampled: the verdict is a failure, and each moved edge carries a point
    // proved past the reach from its nearest edge.
    assert_eq!(c.verdict, Verdict::Fails, "{c:?}");
    assert!(
        c.moved
            .iter()
            .all(|d| d.apart.is_some_and(|w| w.at_least > c.reach)),
        "{}",
        c.json().line()
    );
    // With an allowance past the move it holds.
    assert!(against_by(0.500_03, 1e-4).holds());
}

#[test]
fn an_allowance_is_finite_and_not_negative() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1e-9] {
        assert_eq!(Allowance::new(bad), None, "{bad}");
    }
    for bad in ["inf", "NaN", "-0.1", "", "1e400"] {
        assert_eq!(Allowance::parse(bad), None, "{bad}");
    }
    assert_eq!(Allowance::parse("-0").map(Allowance::mm), Some(0.0));
    assert_eq!(Allowance::parse("1e-4").map(Allowance::mm), Some(1e-4));
}

const BOX: &str = "describe(\"slab\", \"a box moved along x\");\n\
    let dx = param(\"dx\", 0.0, #{ min: -2.0, max: 2.0, unit: \"mm\" });\n\
    show(box(frame([dx, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0, 3.0, 4.0));";

fn slab(dx: f64) -> Brep {
    let b = load(BOX, &at(&[("dx", Value::Num(dx))]))
        .ok()
        .and_then(|c| shown_body(&c, Mode::Prove).ok());
    let Some(b) = b else {
        panic!("no box at {dx}");
    };
    b
}

#[test]
fn a_box_moved_one_millimetre_fails() {
    // t2's case: a NaN or infinite allowance let it pass; neither is an allowance now.
    let c = compare(&slab(0.0), &slab(1.0), Allowance::NONE);
    let Ok(c) = c else {
        panic!("{c:?}");
    };
    assert_eq!(c.verdict, Verdict::Fails, "{}", c.json().line());
    // the edges along x overlap their moved selves only in part: every edge is moved
    assert!(!c.moved.is_empty() && !c.extra.is_empty(), "{c:?}");
    // nothing moved in part is proved within reach: the proved pairing covers no side
    assert!(!c.proved_covers_both(), "{c:?}");
    let c = compare(&slab(0.0), &slab(0.0), Allowance::NONE);
    assert!(c.as_ref().is_ok_and(Comparison::holds), "{c:?}");
    assert!(
        c.as_ref()
            .is_ok_and(|c| c.proved_covers_both() && c.proved == c.counts[0][1]),
        "{c:?}"
    );
}

#[test]
fn a_comparison_out_of_work_is_inconclusive() {
    let c = compare_within(&slab(0.0), &slab(0.0), Allowance::NONE, &mut Budget::new(3));
    let Ok(c) = c else {
        panic!("{c:?}");
    };
    assert_eq!(c.verdict, Verdict::Inconclusive, "{}", c.json().line());
    assert!(!c.holds());
    assert!(!c.unresolved.is_empty(), "{c:?}");
    // the work ran out before every pair was proved: the proved pairing does not cover
    assert!(
        c.proved < c.counts[0][1] && !c.proved_covers_both(),
        "{c:?}"
    );
    // with none, nothing is proved, and the lists stay as the verdict leaves them
    let c = compare_within(&slab(0.0), &slab(0.0), Allowance::NONE, &mut Budget::new(0));
    let Ok(c) = c else {
        panic!("{c:?}");
    };
    assert_eq!((c.verdict, c.proved), (Verdict::Inconclusive, 0), "{c:?}");
}

fn pinned_text() -> String {
    let pin = sweep::record(
        BOX,
        "cases/slab.rhai",
        &Point::new(),
        Mode::Prove,
        "0000000000",
        "a test",
        Allowance::NONE,
    )
    .and_then(|p| p.to_text().map_err(|e| e.to_string()));
    let Ok(pin) = pin else {
        panic!("{pin:?}");
    };
    pin
}

#[test]
fn a_header_field_given_twice_or_unknown_is_refused() {
    let text = pinned_text();
    assert!(Pin::parse(&text).is_ok());
    for (from, to, why) in [
        (
            "mode: prove\n",
            "mode: prove\nmode: sample\n",
            "mode given twice",
        ),
        ("allowance: 0.0\n", "allowance: inf\n", "allowance"),
        ("allowance: 0.0\n", "allowance: NaN\n", "allowance"),
        (
            "allowance: 0.0\n",
            "allowance: 0.0\ncolour: red\n",
            "no field colour",
        ),
        (
            "param: dx num 0.0\n",
            "param: dx num 0.0\nparam: dx num 1.0\n",
            "param dx given twice",
        ),
    ] {
        assert!(text.contains(from), "{from}");
        let e = Pin::parse(&text.replacen(from, to, 1));
        assert!(
            e.as_ref().is_err_and(|e| e.0.contains(why)),
            "{from} -> {to}: {e:?}"
        );
    }
}

#[test]
fn the_header_resolution_is_authoritative() {
    // The record holds no second resolution: an edited header reads the body at the
    // edited resolution (the approved file is trusted as written).
    let text = pinned_text();
    let res = format!("resolution: {:?}\n", 1e-5);
    assert!(text.contains(&res), "{res}");
    let edited = Pin::parse(&text.replacen(&res, "resolution: 0.001\n", 1));
    assert!(edited.is_ok_and(|p| (scx_lab::pin::resolution(&p.body) - 0.001).abs() < 1e-15),);
}

#[test]
fn an_unreadable_pin_folder_is_an_error_not_an_empty_set() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    assert!(sweep::pin_files(&root.join("no-such-folder")).is_err());
    // the committed folder reads, empty until a pin is approved
    assert!(sweep::pin_files(&root.join("baselines")).is_ok());
}

/// A unit sphere about `(x, 0, 0)`: axis z, y as the x hint (t2's frame).
fn ball_at(x: f64) -> Brep {
    use scx_num::vector3d::{Point3, Vec3};
    let doc = scx_brep::Document::default();
    let made =
        scx_num::frame::Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::Y).and_then(|f| {
            scx_make::sphere(
                &f,
                scx_num::units::Length::from_mm(1.0),
                &mut scx_brep::op::PlainCx::new().cx(&doc),
            )
            .ok()
        });
    let Some(made) = made else {
        panic!("no sphere at {x:e}");
    };
    made.body
}

#[test]
fn poles_whose_squared_distance_overflows_are_not_proved_apart() {
    // t2 1218zzDU: unit spheres at (-d, 0, 0) and (d, 0, 0), allowance 3d. The poles are 2d
    // apart, inside the reach; at d = 2^511 the square of 2d passes the largest double and
    // read as infinitely far (Apart, at_least = inf, Fails). Now unresolved: inconclusive.
    let d = scx_num::fmath::powi(2.0, 511);
    let (Some(allow), left, right) = (Allowance::new(3.0 * d), ball_at(-d), ball_at(d)) else {
        panic!("an allowance of 3d");
    };
    let c = compare_within(&left, &right, allow, &mut Budget::new(500));
    let Ok(c) = c else {
        panic!("{c:?}");
    };
    assert_eq!(c.verdict, Verdict::Inconclusive, "{}", c.json().line());
    // the control at 2^510: proved within, holds
    let d = scx_num::fmath::powi(2.0, 510);
    let (Some(allow), left, right) = (Allowance::new(3.0 * d), ball_at(-d), ball_at(d)) else {
        panic!("an allowance of 3d");
    };
    let c = compare_within(&left, &right, allow, &mut Budget::new(500));
    let Ok(c) = c else {
        panic!("{c:?}");
    };
    assert_eq!(c.verdict, Verdict::Holds, "{}", c.json().line());
}
