// Written for solidcorex. Apache-2.0.
//! Truth tests for surface knot removal and joining ([`NurbsSurface::remove_knot`],
//! [`NurbsSurface::remove_knots`], [`NurbsSurface::joined`], [`NurbsSurface::distance_along`]):
//! the pin's `srf_tool` p2, p3 and p4 tests ported on its sample surface, each result checked
//! against the input on a grid and against its own certified bound.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_num::fmath;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis, SurfaceRemoval};

type P = [f64; 3];

const BELOW: [Approach; 2] = [Approach::Below, Approach::Below];
const U: ParamAxis = ParamAxis::U;
const V: ParamAxis = ParamAxis::V;

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

/// The pin's sample: bicubic by quadratic over a 5 x 4 net, `z = sin(0.7 x - 0.3 y)`.
fn sample() -> NurbsSurface<3> {
    let mut pts = Vec::new();
    for i in 0..5 {
        for j in 0..4 {
            let (x, y) = (f64::from(i), f64::from(j));
            pts.push([x, y, fmath::sin(x * 0.7 - y * 0.3)]);
        }
    }
    NurbsSurface::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]),
        kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
        Net::new(5, 4, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// The sample with u knots 0.2, 0.7, 0.7 and v knots 0.25, 0.8 inserted (the pin's
/// `refined`).
fn refined() -> NurbsSurface<3> {
    let s = sample();
    let s = s.insert_knot(U, 0.2, 1).unwrap();
    let s = s.insert_knot(U, 0.7, 2).unwrap();
    let s = s.insert_knot(V, 0.25, 1).unwrap();
    s.insert_knot(V, 0.8, 1).unwrap()
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> P {
    s.point([u, v], BELOW).unwrap()
}

/// The largest distance on the pin's 11 x 11 grid over the unit square.
fn max_dist(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> f64 {
    let mut d: f64 = 0.0;
    for k in 0..=10 {
        for l in 0..=10 {
            let (u, v) = (f64::from(k) / 10.0, f64::from(l) / 10.0);
            let (p, q) = (at(a, u, v), at(b, u, v));
            let e = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
            d = d.max((e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt());
        }
    }
    d
}

/// The grid distance is within the certified bound, and the bound within `tolerance`.
fn certified(s: &NurbsSurface<3>, r: &SurfaceRemoval<3>, tolerance: f64) {
    assert!(r.bound <= tolerance, "{} > {tolerance}", r.bound);
    assert!(max_dist(s, &r.surface) <= r.bound, "{}", r.bound);
}

#[test]
fn an_inserted_knot_is_removed_again() {
    let s = sample();
    let e = s.elevate(U, 1).unwrap();
    let ins = e.insert_knot(U, 0.7, 2).unwrap();
    let rm = ins.remove_knot(U, 0.7, 2, 1e-9).unwrap();
    assert_eq!(rm.removed, [2, 0]);
    assert_eq!(rm.surface.knot_vector(U), e.knot_vector(U));
    assert_eq!(rm.surface.points().nrows(), e.points().nrows());
    assert!(max_dist(&s, &rm.surface) < 1e-9);
    certified(&ins, &rm, 1e-9);
}

#[test]
fn a_genuine_knot_stays_at_a_tight_tolerance() {
    let s = sample();
    // 0.4 is a genuine knot of the cubic: not removable at 1e-12.
    let rm = s.remove_knot(U, 0.4, 1, 1e-12).unwrap();
    assert_eq!(rm.removed, [0, 0]);
    assert_eq!(rm.surface, s);
    assert_eq!(rm.bound, 0.0);
    // ... and removable with room enough, within its bound.
    let rm = s.remove_knot(U, 0.4, 1, 1.0).unwrap();
    assert_eq!(rm.removed, [1, 0]);
    certified(&s, &rm, 1.0);
    // A parameter that is no knot, an end, a bad tolerance (the pin gives 0 removed for the
    // first; here it is the knot vector's refusal, as a curve's removal).
    assert!(matches!(
        s.remove_knot(V, 0.3, 1, 1.0),
        Err(NurbsSurfaceError::Edit { axis: V, .. })
    ));
    assert!(matches!(
        s.remove_knot(U, 0.0, 1, 1.0),
        Err(NurbsSurfaceError::Edit { axis: U, .. })
    ));
    assert!(matches!(
        s.remove_knot(U, 0.4, 1, -1.0),
        Err(NurbsSurfaceError::Tolerance { .. })
    ));
}

#[test]
fn remove_all_undoes_insertion() {
    let s = sample();
    let a = refined();
    let rm = a.remove_knots(&[U, V], [&[], &[]], 1e-9).unwrap();
    assert_eq!(rm.removed, [3, 2]);
    assert_eq!(rm.surface.knot_vector(U), s.knot_vector(U));
    assert_eq!(rm.surface.knot_vector(V), s.knot_vector(V));
    assert!(max_dist(&s, &rm.surface) < 1e-9);
    certified(&a, &rm, 1e-9);

    let ru = a.remove_knots(&[U], [&[], &[]], 1e-9).unwrap();
    assert_eq!(ru.surface.knot_vector(U), s.knot_vector(U));
    assert_eq!(ru.surface.knot_vector(V), a.knot_vector(V));
    let rv = a.remove_knots(&[V], [&[], &[]], 1e-9).unwrap();
    assert_eq!(rv.surface.knot_vector(U), a.knot_vector(U));
    assert_eq!(rv.surface.knot_vector(V), s.knot_vector(V));
    // Nothing removable at a zero tolerance on the original.
    let none = s.remove_knots(&[U, V], [&[], &[]], 0.0).unwrap();
    assert_eq!((none.surface, none.removed), (s, [0, 0]));
}

#[test]
fn kept_knots_survive() {
    let a = refined();
    let r = a
        .remove_knots(&[U, V], [&[0.2, 0.7], &[0.8]], 1e-9)
        .unwrap();
    let (ku, kv) = (r.surface.knots(U), r.surface.knots(V));
    assert!(ku.contains(&0.2) && ku.contains(&0.7));
    assert!(kv.contains(&0.8));
    assert!(!kv.contains(&0.25));
    certified(&a, &r, 1e-9);
}

#[test]
fn split_then_join_round_trips() {
    let s = sample();
    for (axis, t) in [(U, 0.4), (V, 0.3)] {
        let (a, b) = s.split(axis, t).unwrap();
        let j = a.joined(&b, axis, 1e-9).unwrap();
        assert_eq!(j.surface.knot_vector(axis), s.knot_vector(axis), "{axis}");
        assert!(max_dist(&s, &j.surface) < 1e-9, "{axis}");
        assert!(j.bound <= 1e-9, "{axis}");
    }
    // Pieces whose lines do not pair up across the joint.
    let (a, _) = s.split(V, 0.3).unwrap();
    assert!(matches!(
        s.joined(&a, U, 1e-9),
        Err(NurbsSurfaceError::LinesUnpaired { axis: U })
    ));
}

/// The pin's #33811 `a_join_keeps_both_pieces_when_their_knots_across_differ`: two pieces of
/// one surface, each with a knot across the joint the other lacks (the first at 0.5, the
/// second at 0.2). Knot insertion moves neither, so they still meet exactly, and their join is
/// the surface they were cut from, along either axis.
#[test]
fn a_join_keeps_both_pieces_when_their_knots_across_differ() {
    let s = sample();
    for (axis, across, t) in [(V, U, 0.3), (U, V, 0.4)] {
        let (a, b) = s.split(axis, t).unwrap();
        let a = a.insert_knot(across, 0.5, 1).unwrap();
        let b = b.insert_knot(across, 0.2, 1).unwrap();
        let j = a.joined(&b, axis, 1e-9).unwrap();
        let d = max_dist(&s, &j.surface);
        assert!(d < 1e-9, "{axis}: the join is {d} off the surface cut");
        assert!(j.bound <= 1e-9, "{axis}: bound {}", j.bound);
    }
}

/// `s` made rational with every weight `1`.
fn rational(s: &NurbsSurface<3>) -> NurbsSurface<3> {
    let (r, c) = (s.points().nrows(), s.points().ncols());
    NurbsSurface::from_homogeneous(
        s.knot_vector(U).clone(),
        s.knot_vector(V).clone(),
        s.points().clone(),
        Net::new(r, c, vec![1.0; r * c]).unwrap(),
    )
    .unwrap()
}

#[test]
fn rational_and_polynomial_halves_join_as_rational() {
    let s = sample();
    for (t, axis, rational_first) in [(0.4, U, true), (0.3, V, false)] {
        let (a, b) = s.split(axis, t).unwrap();
        let (a, b) = if rational_first {
            (rational(&a), b)
        } else {
            (a, rational(&b))
        };
        let j = a.joined(&b, axis, 1e-9).unwrap();
        // The joint knot is removed again and every weight is the 1 of `s`.
        assert!(j.surface.is_rational(), "{axis}");
        assert_eq!(j.surface.knot_vector(axis), s.knot_vector(axis), "{axis}");
        assert!(
            j.surface
                .weights()
                .unwrap()
                .points()
                .iter()
                .all(|&w| w == 1.0)
        );
        assert!(max_dist(&s, &j.surface) < 1e-9, "{axis}");
    }
    // A rational piece keeps its own weights; at a zero tolerance no knot goes, so the joined
    // net is `a`'s points, the averaged joint line, then `b`'s with weight 1.
    let (a, b) = s.split(V, 0.3).unwrap();
    let (r, c) = (a.points().nrows(), a.points().ncols());
    let mut weights = Vec::new();
    let mut weighted = Vec::new();
    for i in 0..r {
        let w = 2.0 + 0.25 * f64::from(u32::try_from(i).unwrap());
        for p in a.points().row(i).unwrap() {
            weights.push(w);
            weighted.push([p[0] * w, p[1] * w, p[2] * w]);
        }
    }
    let a = NurbsSurface::from_homogeneous(
        a.knot_vector(U).clone(),
        a.knot_vector(V).clone(),
        Net::new(r, c, weighted).unwrap(),
        Net::new(r, c, weights).unwrap(),
    )
    .unwrap();
    let j = a.joined(&b, V, 0.0).unwrap();
    assert_eq!(j.removed, [0, 0]);
    let (jw, jp) = (
        j.surface.weights().unwrap(),
        j.surface.weighted_points().unwrap(),
    );
    let (aw, ap) = (a.weights().unwrap(), a.weighted_points().unwrap());
    let m1 = c - 1;
    assert_eq!(jw.ncols(), m1 + b.points().ncols());
    for i in 0..r {
        for k in 0..m1 {
            assert_eq!(jw.get(i, k), aw.get(i, k));
            assert_eq!(jp.get(i, k), ap.get(i, k));
        }
        let (wa, pa, pb) = (
            *aw.get(i, m1).unwrap(),
            ap.get(i, m1).unwrap(),
            b.points().get(i, 0).unwrap(),
        );
        assert_eq!(*jw.get(i, m1).unwrap(), 0.5 * wa + 0.5);
        for d in 0..3 {
            assert_eq!(jp.get(i, m1).unwrap()[d], 0.5 * pa[d] + 0.5 * pb[d]);
        }
        for k in 1..b.points().ncols() {
            assert_eq!(*jw.get(i, m1 + k).unwrap(), 1.0);
            assert_eq!(jp.get(i, m1 + k), b.points().get(i, k));
        }
    }
}

#[test]
fn the_lines_distance_bounds_a_moved_surface() {
    let s = sample();
    let moved = s.insert_knot(U, 0.7, 1).unwrap();
    // The same surface on more knots along u: the bound is rounding only.
    let d = s.distance_along(&moved, U).unwrap();
    assert!(d < 1e-12, "{d}");
    // A surface lifted 0.25 in z: the bound covers the lift and is near it.
    let lifted = s
        .with_points(s.points().map(|p| [p[0], p[1], p[2] + 0.25]))
        .unwrap();
    let d = s.distance_along(&lifted, U).unwrap();
    assert!((0.25..0.25 + 1e-12).contains(&d), "{d}");
    // Rational, through the homogeneous forms.
    let d = rational(&s).distance_along(&lifted, V).unwrap();
    assert!((0.25..0.26).contains(&d), "{d}");
    // Across knots that differ, the lines do not pair up.
    let across = s.insert_knot(V, 0.3, 1).unwrap();
    assert!(matches!(
        s.distance_along(&across, U),
        Err(NurbsSurfaceError::LinesUnpaired { axis: U })
    ));
}
