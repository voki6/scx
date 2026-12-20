// Written for solidcorex. Apache-2.0.
//! Brett's picked cases of 12-20 (PF5978): each runs on scx at its default point and gives
//! what its points file records. The pin's answers are in the points files (taken by
//! `scx-lab-pin points add`); tests/points.rs judges every point against them.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// The case `name` at `values`, run in Sample: its one mode's report.
fn sample(name: &str, values: &[(&str, Value)]) -> scx_lab::run::ModeReport {
    let path = format!("{}/cases/{name}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let case = load(&source, &at(values)).unwrap_or_default();
    assert_eq!(case.name, name);
    let r = run(&case, &[Mode::Sample]);
    r.modes
        .into_iter()
        .next()
        .unwrap_or_else(|| panic!("{name}: no mode"))
}

/// Each picked case is published and has its points file beside it.
#[test]
fn the_picked_cases_are_published_with_points() {
    let dir = format!("{}/cases", env!("CARGO_MANIFEST_DIR"));
    let published = std::fs::read_to_string(format!("{dir}/published.txt")).unwrap_or_default();
    for name in [
        "post_cross_cut_seam",
        "crossed_bores",
        "wedge_dimple_notch",
        "groove_tip_in_sphere",
        "hole_tangent_wall",
    ] {
        assert!(published.lines().any(|l| l.trim() == name), "{name}");
        assert!(
            std::path::Path::new(&format!("{dir}/{name}.points")).exists(),
            "{name}"
        );
    }
}

/// The unblended bodies: each made, with the faces its shapes give.
#[test]
fn the_picked_cases_bodies_are_made_clean() {
    // post: its wall, top and bottom, and the cut's wall
    let m = sample("post_cross_cut_seam", &[("blend", text("none"))]);
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
    assert_eq!(m.counts.map(|c| c[0]), Some(4), "{m:?}");
    // cube: six planes (at rb 5.5 the bores' crossing is traced sampled: rank 3, owed)
    let m = sample("crossed_bores", &[("blend", text("none"))]);
    assert!(m.outcome.rank >= 3 && m.unmet.is_empty(), "{m:?}");
    assert_eq!(m.surfaces.get("plane"), Some(&6), "{m:?}");
    // the sphere's two walls and the ball (expected 3 faces by the case itself)
    let m = sample("groove_tip_in_sphere", &[("blend", text("none"))]);
    assert_eq!(m.outcome.rank, 4, "{m:?}");
    assert!(m.unmet.is_empty(), "{m:?}");
    let m = sample("wedge_dimple_notch", &[("blend", text("none"))]);
    assert_eq!(m.outcome.rank, 4, "{m:?}");
    assert_eq!(m.surfaces.get("sphere"), Some(&1), "{m:?}");
}

/// The default points: each blended and made (the viewer shows them). The equal crossed
/// bores, rounded 0.5, are refused (`blend_via_setback`, PF5982: g1093 built it).
#[test]
fn the_picked_cases_default_points() {
    for name in [
        "post_cross_cut_seam",
        "crossed_bores",
        "wedge_dimple_notch",
        "groove_tip_in_sphere",
    ] {
        let m = sample(name, &[]);
        assert!(m.not_made.is_none(), "{name}: {m:?}");
        assert!(m.outcome.rank >= 3, "{name}: {m:?}");
    }
    let m = sample(
        "crossed_bores",
        &[("rb", Value::Num(6.0)), ("r", Value::Num(0.5))],
    );
    assert_eq!(
        m.not_made.as_ref().map(|n| n.name.as_str()),
        Some("blend_via_setback"),
        "{m:?}"
    );
}

/// PF5460: the post's seam ending on the cut's curved edge once split that edge's round in
/// two. At every seam the curve's round is one face (the one procedural face; the straight
/// edge across the top is rounded by a cylinder), the body has 6 faces, and its volume is
/// the same.
#[test]
fn the_post_cut_round_is_one_face_at_every_seam() {
    let mut first = None;
    for k in 0..8_i32 {
        let seam = 45.0 * f64::from(k);
        let m = sample("post_cross_cut_seam", &[("seam", Value::Num(seam))]);
        assert!(m.not_made.is_none() && m.unmet.is_empty(), "{seam}: {m:?}");
        assert_eq!(m.counts.map(|c| c[0]), Some(6), "{seam}: {m:?}");
        assert_eq!(m.surfaces.get("procedural"), Some(&1), "{seam}: {m:?}");
        assert_eq!(m.surfaces.get("cylinder"), Some(&3), "{seam}: {m:?}");
        let v = m.volume.map_or(f64::NAN, |v| v.0);
        let v0 = *first.get_or_insert(v);
        assert!((v - v0).abs() <= 1e-9 * v0, "{seam}: {v} against {v0}");
    }
}

/// Gauss-Legendre nodes and weights on [-1, 1] (Newton on the Legendre polynomial).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(core::f64::consts::PI * (i as f64 - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The integral of `f` over [lo, hi], with rho = lo + (hi - lo) u^2, so the square-root
/// onset of a cut-off at `lo` is smooth in u; 200 panels of 20-point Gauss-Legendre.
fn integral(f: &dyn Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    let rule = gauss_legendre(20);
    let (w, panels) = (hi - lo, 200_i32);
    let mut sum = 0.0;
    for j in 0..panels {
        let (u0, u1) = (
            f64::from(j) / f64::from(panels),
            f64::from(j + 1) / f64::from(panels),
        );
        for &(x, wt) in &rule {
            let u = 0.5 * (u0 + u1) + 0.5 * (u1 - u0) * x;
            sum += wt * 0.5 * (u1 - u0) * f(lo + w * u * u) * 2.0 * w * u;
        }
    }
    sum
}

/// `hole_tangent_wall`'s removed volume by the IW2 rule (the case's header): the blend's
/// depth h(rho) over the plate's top, around the hole's axis, less the arcs each wall cuts
/// off; `walls` are (distance from the axis to the wall's foot, the wall's direction). The
/// arcs are merged, so overlapping cut-offs count once.
fn removed(a: f64, s: f64, walls: &[(f64, f64)], round: bool) -> f64 {
    let pi = core::f64::consts::PI;
    let kept = |rho: f64| {
        let mut arcs: Vec<(f64, f64)> = walls
            .iter()
            .filter(|&&(d, _)| rho > d)
            .map(|&(d, at)| {
                let w = fmath::acos(d / rho);
                (at - w, at + w)
            })
            .collect();
        arcs.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut cut = 0.0;
        let mut open: Option<(f64, f64)> = None;
        for (lo, hi) in arcs {
            open = match open {
                Some((l, h)) if lo <= h => Some((l, h.max(hi))),
                Some((l, h)) => {
                    cut += h - l;
                    Some((lo, hi))
                }
                None => Some((lo, hi)),
            };
        }
        cut += open.map_or(0.0, |(l, h)| h - l);
        2.0 * pi - cut
    };
    let h = |rho: f64| {
        if round {
            s - (s * s - fmath::powi(a + s - rho, 2)).max(0.0).sqrt()
        } else {
            a + s - rho
        }
    };
    let mut breaks = vec![a, a + s];
    for (i, &(d, _)) in walls.iter().enumerate() {
        breaks.push(d);
        for &(e, _) in &walls[i + 1..] {
            breaks.push(fmath::hypot(d, e));
        }
    }
    breaks.retain(|&b| b >= a && b <= a + s);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    breaks
        .windows(2)
        .map(|w| integral(&|rho| h(rho) * rho * kept(rho), w[0], w[1]))
        .sum()
}

/// `hole_tangent_wall` at the given values: the volume by the closed form and the faces the
/// case's own count gives, against scx's build.
#[test]
fn hole_tangent_wall_meets_the_closed_form() {
    let pi = core::f64::consts::PI;
    let n = |x: f64| Value::Num(x);
    // (walls, gap, side_gap, s, round, faces)
    let cases = [
        ("back", 0.0, 0.0, 1.0, false, 11),
        ("back", 0.0, 0.0, 2.0, false, 11),
        ("back", 0.0, 0.0, 2.0, true, 11),
        ("back", 0.0, 0.0, 4.0, false, 11),
        ("back", 1.0, 0.0, 3.0, false, 11),
        // the default: the blend stops short of the wall (the whole ring)
        ("back", 1.0, 0.0, 0.5, false, 11),
        // the corner: the cut-offs apart (a + s = 7 < 5 sqrt 2), then overlapping (9 > 5 sqrt 2)
        ("back+side", 0.0, 0.0, 2.0, false, 14),
        ("back+side", 0.0, 0.0, 4.0, false, 13),
        ("back+side", 0.0, 1.0, 3.0, false, 12),
        ("back+side", 0.5, 0.5, 1.0, false, 13),
        ("back+sides", 1.0, 0.5, 2.5, true, 15),
    ];
    let a = 5.0;
    for (walls, gap, side_gap, s, round, faces) in cases {
        let blend = if round { "round" } else { "chamfer" };
        let m = sample(
            "hole_tangent_wall",
            &[
                ("walls", text(walls)),
                ("gap", n(gap)),
                ("side_gap", n(side_gap)),
                ("s", n(s)),
                ("blend", text(blend)),
            ],
        );
        let at = format!("{walls} gap {gap} side_gap {side_gap} s {s} {blend}");
        // the plate and back wall less the hole, plus each side wall's part in front of the
        // back wall (y 0..20)
        let mut body = 40.0 * 30.0 * 10.0 + 40.0 * 10.0 * 10.0 - pi * a * a * 5.0;
        let mut cut = vec![(a + gap, pi / 2.0)];
        if walls != "back" {
            body += (20.0 - a - side_gap) * 20.0 * 10.0;
            cut.push((a + side_gap, 0.0));
        }
        if walls == "back+sides" {
            body += (20.0 - a - side_gap) * 20.0 * 10.0;
            cut.push((a + side_gap, pi));
        }
        let truth = body - removed(a, s, &cut, round);
        let v = m.volume.map_or(f64::NAN, |v| v.0);
        // scx's volume integrates to about 1e-10 relative; the quadrature is better than 1e-11
        assert!(
            (v - truth).abs() <= 1e-8 * truth,
            "{at}: {v} against {truth}"
        );
        assert_eq!(m.counts.map(|c| c[0]), Some(faces), "{at}: {m:?}");
        assert!(m.unmet.is_empty(), "{at}: {m:?}");
    }
}

/// The closed form's own checks: the draft's back-wall values, and with no wall in reach the
/// whole ring (chamfer: pi s^2 (a + s/3)).
#[test]
fn the_iw2_closed_form_holds_its_known_values() {
    let pi = core::f64::consts::PI;
    let back = [(5.0, pi / 2.0)];
    let v = 16000.0 - pi * 125.0;
    for (s, round, want) in [
        (1.0, false, 15592.314391792),
        (2.0, false, 15546.538019442),
        (4.0, false, 15352.727014971),
        (1.0, true, 15600.857051143),
        (2.0, true, 15581.424948297),
        (4.0, true, 15501.154560427),
    ] {
        let got = v - removed(5.0, s, &back, round);
        assert!((got - want).abs() < 2e-9, "s {s} round {round}: {got}");
    }
    let ring = removed(5.0, 2.0, &[(50.0, 0.0)], false);
    let want = pi * 4.0 * (5.0 + 2.0 / 3.0);
    assert!((ring - want).abs() < 1e-11 * want, "{ring} {want}");
}
