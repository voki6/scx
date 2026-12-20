// Written for solidcorex. Apache-2.0.
//! Truth tests for the extents (research 83, TV3; 02 §8.5): lattice laws, containment,
//! monotonicity under union, translation and scale covariance, exact small cases on integer
//! and dyadic boxes, and brute-force references. No number is read from the pin or from an
//! older run of scx.
//!
//! `truth_oracles.rs` holds the NaN and edge-value oracles (hull, expand, scale); this file
//! holds what a box must satisfy whatever its values are.
//!
//! Boxes here have integer ends, so every comparison is exact and a brute-force scan over
//! integer (or half-integer) points decides each question without rounding.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::type_complexity,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::extent1d::{AtSeam, Extent1d, ExtentNd, ExtentPointType, Hull1d};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::{Extent3d, LineHit};
use scx_num::hash::Rng;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

const CASES: usize = 400;

/// An integer in `lo..=hi`.
fn ri(rng: &mut Rng, lo: i64, hi: i64) -> f64 {
    (lo + (rng.next_u64() % ((hi - lo + 1) as u64)) as i64) as f64
}

/// An interval with integer ends in `-8..=8`, degenerate one time in nine.
fn iv(rng: &mut Rng) -> Extent1d {
    let (a, b) = (ri(rng, -8, 8), ri(rng, -8, 8));
    Extent1d::spanning(a, b).unwrap()
}

fn e2(rng: &mut Rng) -> Extent2d {
    Extent2d::from_intervals(iv(rng), iv(rng))
}

fn e3(rng: &mut Rng) -> Extent3d {
    Extent3d::from_intervals(iv(rng), iv(rng), iv(rng))
}

fn ends1(e: &Extent1d) -> [f64; 2] {
    [e.min(), e.max()]
}

fn ends3(e: &Extent3d) -> [f64; 6] {
    [
        e.x_min(),
        e.y_min(),
        e.z_min(),
        e.x_max(),
        e.y_max(),
        e.z_max(),
    ]
}

/// Whether the integer `k` lies in `[lo, hi]`: the brute-force membership every question
/// below is judged against.
fn has(e: &Extent1d, k: i64) -> bool {
    (e.min() as i64..=e.max() as i64).contains(&k)
}

// ----- Extent1d ---------------------------------------------------------------------------

#[test]
fn e1_union_and_intersect_obey_the_lattice_laws() {
    let mut rng = Rng::new(0x71);
    for _ in 0..CASES {
        let (a, b, c) = (iv(&mut rng), iv(&mut rng), iv(&mut rng));
        // union: commutative, associative, idempotent
        assert_eq!(a.union(b), b.union(a));
        assert_eq!(a.union(b).union(c), a.union(b.union(c)));
        assert_eq!(a.union(a), a);
        // intersect: commutative, idempotent, associative where both sides exist
        assert_eq!(a.intersect(b), b.intersect(a));
        assert_eq!(a.intersect(a), Some(a));
        let left = a.intersect(b).and_then(|ab| ab.intersect(c));
        let right = b.intersect(c).and_then(|bc| a.intersect(bc));
        assert_eq!(left, right);
        // absorption: a v (a ^ b) = a and a ^ (a v b) = a
        if let Some(ab) = a.intersect(b) {
            assert_eq!(a.union(ab), a);
        }
        assert_eq!(a.intersect(a.union(b)), Some(a));
    }
}

#[test]
fn e1_intersect_is_empty_exactly_when_no_integer_is_common() {
    // ends are integers, so two intervals share a point iff they share an integer
    let mut rng = Rng::new(0x72);
    for _ in 0..CASES {
        let (a, b) = (iv(&mut rng), iv(&mut rng));
        let common = (-10..=10).any(|k| has(&a, k) && has(&b, k));
        assert_eq!(a.intersect(b).is_some(), common, "{a:?} {b:?}");
        assert_eq!(a.are_disjoint(&b, 0.0), !common, "{a:?} {b:?}");
        if let Some(i) = a.intersect(b) {
            // the overlap holds exactly the common integers
            for k in -10..=10 {
                assert_eq!(has(&i, k), has(&a, k) && has(&b, k));
            }
        }
    }
}

#[test]
fn e1_union_is_the_least_upper_bound_and_intersect_the_greatest_lower() {
    let mut rng = Rng::new(0x73);
    for _ in 0..CASES {
        let (a, b, c) = (iv(&mut rng), iv(&mut rng), iv(&mut rng));
        let u = a.union(b);
        assert!(a.is_contained_by(&u, 0.0) && b.is_contained_by(&u, 0.0));
        // any upper bound holds the union
        if a.is_contained_by(&c, 0.0) && b.is_contained_by(&c, 0.0) {
            assert!(u.is_contained_by(&c, 0.0), "{a:?} {b:?} {c:?}");
        }
        // monotone: growing an operand cannot shrink the union
        assert!(u.is_contained_by(&a.union(c).union(b), 0.0));
        if let Some(i) = a.intersect(b) {
            assert!(i.is_contained_by(&a, 0.0) && i.is_contained_by(&b, 0.0));
            // any lower bound sits inside the overlap
            if c.is_contained_by(&a, 0.0) && c.is_contained_by(&b, 0.0) {
                assert!(c.is_contained_by(&i, 0.0));
            }
        }
        // containment is the order the union induces: a <= b iff a v b = b
        assert_eq!(a.is_contained_by(&b, 0.0), a.union(b) == b);
    }
}

#[test]
fn e1_point_queries_match_a_scan_of_the_integers() {
    let mut rng = Rng::new(0x74);
    for _ in 0..CASES {
        let e = iv(&mut rng);
        let (lo, hi) = (e.min() as i64, e.max() as i64);
        for k in -12..=12_i64 {
            let v = k as f64;
            // the nearest integer of the interval, by scan
            let nearest = (lo..=hi).min_by_key(|j| (j - k).abs()).unwrap() as f64;
            assert_eq!(e.clamp_value(v), nearest, "{e:?} {k}");
            assert_eq!(e.distance_from(v), (nearest - v).abs(), "{e:?} {k}");
            assert_eq!(e.contains_value(v, 0.0), has(&e, k));
            // growing the tolerance to the distance admits the point, one step less does not
            let d = e.distance_from(v);
            assert!(e.contains_value(v, d));
            if d > 0.0 {
                assert!(!e.contains_value(v, d - 0.5));
            }
            let want = if has(&e, k) {
                if lo == hi {
                    ExtentPointType::Both
                } else if k == lo {
                    ExtentPointType::Start
                } else if k == hi {
                    ExtentPointType::End
                } else {
                    ExtentPointType::Inside
                }
            } else {
                ExtentPointType::Outside
            };
            assert_eq!(e.classify_point(v, 0.0), want, "{e:?} {k}");
            // a value is on the boundary (strictly within 0.5) iff it is an end
            let (on, other) = e.is_value_on_boundary(v, 0.5);
            assert_eq!(on, k == lo || k == hi);
            if on {
                assert!(other == e.min() || other == e.max());
            }
        }
    }
}

#[test]
fn e1_translation_scale_and_negation_move_the_interval_as_the_map_moves_a_set() {
    let mut rng = Rng::new(0x75);
    for _ in 0..CASES {
        let (a, b) = (iv(&mut rng), iv(&mut rng));
        let d = ri(&mut rng, -9, 9);
        let t = a.translated(d).unwrap();
        assert_eq!(ends1(&t), [a.min() + d, a.max() + d]);
        assert_eq!(t.length(), a.length());
        // the image of a point set: translation commutes with the lattice operations
        assert_eq!(
            a.union(b).translated(d),
            Some(t.union(b.translated(d).unwrap()))
        );
        assert_eq!(
            a.intersect(b).and_then(|i| i.translated(d)),
            t.intersect(b.translated(d).unwrap())
        );
        for k in -12..=12 {
            let v = k as f64;
            assert_eq!(t.distance_from(v + d), a.distance_from(v));
        }
        // a scale by any sign, any dyadic factor: ends are the images, put in order
        for s in [-4.0, -1.0, -0.5, 0.0, 0.25, 1.0, 2.0, 3.0] {
            let sc = a.scaled(s).unwrap();
            let lo = (a.min() * s).min(a.max() * s);
            let hi = (a.min() * s).max(a.max() * s);
            assert_eq!(ends1(&sc), [lo, hi]);
            assert_eq!(sc.length(), a.length() * s.abs());
            // a scale keeps the order, so it commutes with union (and with intersect for s != 0)
            assert_eq!(a.union(b).scaled(s), Some(sc.union(b.scaled(s).unwrap())));
            if s != 0.0 {
                assert_eq!(
                    a.intersect(b).and_then(|i| i.scaled(s)),
                    sc.intersect(b.scaled(s).unwrap())
                );
                for k in -12..=12 {
                    let v = k as f64;
                    assert_eq!(sc.distance_from(v * s), a.distance_from(v) * s.abs());
                }
            }
        }
        // negation is the scale by -1 and an involution
        assert_eq!(a.negated(), a.scaled(-1.0).unwrap());
        assert_eq!(a.negated().negated(), a);
    }
}

#[test]
fn e1_evaluate_and_inversion_are_inverse_on_dyadic_parameters() {
    let mut rng = Rng::new(0x76);
    for _ in 0..CASES {
        let e = iv(&mut rng);
        assert_eq!(e.evaluate(0.0), e.min());
        assert_eq!(e.evaluate(1.0), e.max());
        assert_eq!(e.evaluate(0.5), e.mid());
        for k in -16..=24 {
            let t = k as f64 / 8.0;
            let v = e.evaluate(t);
            let inv = e.inversion(v);
            if e.length() == 0.0 {
                // a point interval has no parameter, even at its own point
                assert_eq!(inv.parameter, None, "{e:?} {v}");
            } else {
                // evaluate is affine and inversion its inverse: exact for these dyadic values
                assert_eq!(inv.parameter, Some(t), "{e:?} {t}");
                assert_eq!(inv.contained, (0.0..=1.0).contains(&t));
            }
        }
    }
}

#[test]
fn e1_expand_and_shrink_undo_each_other_and_change_the_length_by_the_distance() {
    let mut rng = Rng::new(0x77);
    for _ in 0..CASES {
        let e = iv(&mut rng);
        let d = ri(&mut rng, 1, 6);
        let big = e.expanded(d).unwrap();
        assert_eq!(big.length(), e.length() + 2.0 * d);
        assert!(e.is_contained_by(&big, 0.0));
        assert_eq!(big.shrunk(d), Some(e));
        // shrinking past the middle would invert the interval: it answers None, never an
        // inverted pair
        match e.shrunk(d) {
            Some(s) => {
                assert!(2.0 * d <= e.length());
                assert_eq!(s.length(), e.length() - 2.0 * d);
                assert!(s.is_contained_by(&e, 0.0));
            }
            None => assert!(2.0 * d > e.length()),
        }
        let f = [0.25, 0.5, 1.0, 2.0][(rng.next_u64() % 4) as usize];
        let rel = e.expanded_relative(f).unwrap();
        assert_eq!(rel.length(), e.length() * (1.0 + 2.0 * f));
        assert_eq!(rel.mid(), e.mid());
    }
}

#[test]
fn e1_hull_is_the_smallest_interval_holding_the_values_and_folds_associatively() {
    let mut rng = Rng::new(0x78);
    assert_eq!(Extent1d::hull(core::iter::empty()), None);
    for _ in 0..CASES {
        let n = 1 + (rng.next_u64() % 9) as usize;
        let vals: Vec<f64> = (0..n).map(|_| ri(&mut rng, -9, 9)).collect();
        let h = Extent1d::hull(vals.iter().copied()).unwrap();
        // holds every value, and each end is one of them: nothing smaller holds them all
        assert!(vals.iter().all(|&v| h.contains_value(v, 0.0)));
        assert!(vals.contains(&h.min()) && vals.contains(&h.max()));
        // folding two halves and joining them is the fold of the whole
        let cut = (rng.next_u64() % (n as u64 + 1)) as usize;
        let left: Hull1d = vals[..cut].iter().copied().collect();
        let right: Hull1d = vals[cut..].iter().copied().collect();
        assert_eq!(left.union(right).finish(), Some(h));
    }
}

#[test]
fn e1_periodic_membership_is_membership_of_some_translate_by_the_period() {
    const P: i64 = 8;
    let mut rng = Rng::new(0x79);
    for _ in 0..CASES {
        // an interval no longer than one period, anywhere in two periods
        let lo = ri(&mut rng, -8, 8);
        let len = ri(&mut rng, 1, P);
        let e = Extent1d::new(lo, lo + len).unwrap();
        for k in -24..=24_i64 {
            let want = (-4..=4).any(|m| has(&e, k + m * P));
            let got = e.contains_periodic_value(k as f64, P as f64, 1e-9);
            assert_eq!(got.contained, want, "{e:?} {k}");
            if got.contained {
                // the value it reports is the same point of the circle and lies in the interval
                assert!(e.contains_value(got.periodic_value, 1e-9), "{e:?} {k}");
                let shift = (got.periodic_value - k as f64) / P as f64;
                assert_eq!(shift, shift.round(), "{e:?} {k}");
            }
            // clamping a periodic value gives a member of the interval
            assert!(e.contains_value(e.clamp_periodic_value(k as f64, P as f64, 1e-9), 1e-9));
        }
        // wrap by the interval's own length lands in it, a whole number of lengths away
        for k in -24..=24_i64 {
            let w = e.periodic_wrap(k as f64);
            assert!(e.contains_value(w, 0.0), "{e:?} {k} -> {w}");
            let shift = (w - k as f64) / e.length();
            assert_eq!(shift, shift.round(), "{e:?} {k} -> {w}");
        }
        // a window of exactly one period is closed, a shorter one is not
        assert_eq!(e.is_closed(P as f64), len == P as f64);
    }
}

#[test]
fn e1_periodic_intersection_holds_the_sampled_common_points_of_the_circle() {
    const P: i64 = 8;
    let mut rng = Rng::new(0x7a);
    for _ in 0..CASES {
        let la = ri(&mut rng, -8, 8);
        let a = Extent1d::new(la, la + ri(&mut rng, 1, P)).unwrap();
        let lb = ri(&mut rng, -8, 8);
        let b = Extent1d::new(lb, lb + ri(&mut rng, 1, P)).unwrap();
        for seam in [AtSeam::Join, AtSeam::Split] {
            let Ok(pieces) = a.intersect_periodic(&b, P as f64, seam) else {
                // the only failure is the empty intersection: no integer of a is in b mod P
                assert!(
                    !(a.min() as i64..=a.max() as i64)
                        .any(|k| (-4..=4).any(|m| has(&b, k + m * P))),
                    "{a:?} {b:?} {seam:?}"
                );
                continue;
            };
            // every piece is a sub-interval of the circle that both intervals hold
            for p in &pieces {
                assert!(p.length() >= 0.0 && p.length() <= P as f64);
            }
            // every integer of a that b also holds (mod the period) is in some piece, up to a
            // shift by whole periods (Join may carry a piece across a's end)
            for k in a.min() as i64..=a.max() as i64 {
                let in_b = (-4..=4).any(|m| has(&b, k + m * P));
                let covered = pieces.iter().any(|p| (-4..=4).any(|m| has(p, k + m * P)));
                assert_eq!(covered, in_b, "{a:?} {b:?} {seam:?} k={k} {pieces:?}");
            }
        }
    }
}

#[test]
fn e1_nd_clamp_vector_clamps_each_axis_and_wraps_the_periodic_ones() {
    let mut rng = Rng::new(0x7b);
    for _ in 0..CASES {
        let ivs = [iv(&mut rng), iv(&mut rng), iv(&mut rng)];
        let nd = ExtentNd::new(ivs.to_vec());
        assert_eq!(nd.dimension(), 3);
        let vals: Vec<f64> = (0..3).map(|_| ri(&mut rng, -12, 12)).collect();
        let mut out = Vec::new();
        let any = nd.clamp_vector(&vals, None, &mut out, None).unwrap();
        for i in 0..3 {
            assert_eq!(out[i], ivs[i].clamp_value(vals[i]));
        }
        // it reports a clamp exactly when a value was outside its interval
        assert_eq!(any, (0..3).any(|i| !ivs[i].contains_value(vals[i], 0.0)));
        // a short list of values is refused, not read past
        assert!(nd.clamp_vector(&vals[..2], None, &mut out, None).is_err());
    }
}

// ----- Extent2d ---------------------------------------------------------------------------

fn pt2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

#[test]
fn e2_lattice_laws_and_containment_hold_per_axis() {
    let mut rng = Rng::new(0x81);
    for _ in 0..CASES {
        let (a, b, c) = (e2(&mut rng), e2(&mut rng), e2(&mut rng));
        assert_eq!(a.union(b), b.union(a));
        assert_eq!(a.union(b).union(c), a.union(b.union(c)));
        assert_eq!(a.union(a), a);
        assert_eq!(a.intersect(b), b.intersect(a));
        assert_eq!(a.intersect(a.union(b)), Some(a));
        let u = a.union(b);
        assert!(a.is_contained_by(&u, 0.0) && b.is_contained_by(&u, 0.0));
        // a box is the product of its intervals: so is the union, and the overlap exists iff
        // both axes overlap
        assert_eq!(u.x_interval(), a.x_interval().union(b.x_interval()));
        assert_eq!(u.y_interval(), a.y_interval().union(b.y_interval()));
        let both = a.x_interval().intersect(b.x_interval()).is_some()
            && a.y_interval().intersect(b.y_interval()).is_some();
        assert_eq!(a.intersect(b).is_some(), both);
        assert_eq!(a.are_disjoint(&b, 0.0), !both);
        if let Some(i) = a.intersect(b) {
            assert!(i.is_contained_by(&a, 0.0) && i.is_contained_by(&b, 0.0));
            assert_eq!(
                i.x_interval(),
                a.x_interval().intersect(b.x_interval()).unwrap()
            );
        }
        assert_eq!(a.max_boundary_dist(&a), 0.0);
        assert_eq!(a.max_boundary_dist(&b), b.max_boundary_dist(&a));
    }
}

#[test]
fn e2_point_queries_match_a_scan_of_the_integer_grid() {
    let mut rng = Rng::new(0x82);
    for _ in 0..CASES / 4 {
        let e = e2(&mut rng);
        let (xi, yi) = (e.x_interval(), e.y_interval());
        for kx in -10..=10_i64 {
            for ky in -10..=10_i64 {
                let p = pt2(kx as f64, ky as f64);
                let inside = has(&xi, kx) && has(&yi, ky);
                assert_eq!(e.contains_point(p, 0.0), inside);
                // the nearest point of the box, by a scan of its integer grid
                let (mut best, mut at) = (f64::INFINITY, p);
                for gx in xi.min() as i64..=xi.max() as i64 {
                    for gy in yi.min() as i64..=yi.max() as i64 {
                        let d = ((gx - kx).pow(2) + (gy - ky).pow(2)) as f64;
                        if d < best {
                            (best, at) = (d, pt2(gx as f64, gy as f64));
                        }
                    }
                }
                assert_eq!(e.clamp_point(p), at, "{e:?} {kx} {ky}");
                let (ok, dist) = e.contains_point_dist(p, 0.0);
                assert_eq!(ok, inside);
                assert!(
                    (dist * dist - best).abs() <= 1e-9 * (1.0 + best),
                    "{e:?} {kx} {ky}"
                );
                // boundary bits: one per side's line the point is on, even outside the other axis
                let want = u32::from(kx as f64 == e.x_min())
                    + u32::from(ky as f64 == e.y_min())
                    + u32::from(kx as f64 == e.x_max())
                    + u32::from(ky as f64 == e.y_max());
                assert_eq!(e.point_boundaries(p, 0.0).count_ones(), want);
                // on the boundary: on a side's line and within the side's span (#33809)
                let x_in = (e.x_min()..=e.x_max()).contains(&(kx as f64));
                let y_in = (e.y_min()..=e.y_max()).contains(&(ky as f64));
                let on = (y_in && (kx as f64 == e.x_min() || kx as f64 == e.x_max()))
                    || (x_in && (ky as f64 == e.y_min() || ky as f64 == e.y_max()));
                assert_eq!(e.is_point_on_boundary(p, 0.0).0, on);
            }
        }
    }
}

#[test]
fn e2_evaluate_and_inversion_round_trip_and_transposition_is_an_involution() {
    let mut rng = Rng::new(0x83);
    for _ in 0..CASES {
        let e = e2(&mut rng);
        assert_eq!(e.transposed().transposed(), e);
        assert_eq!(e.transposed().x_interval(), e.y_interval());
        assert_eq!(e.evaluate(0.0, 0.0), e.min());
        assert_eq!(e.evaluate(1.0, 1.0), e.max());
        assert_eq!(e.evaluate(0.5, 0.5), e.mid());
        // a covariant map: scaling an axis scales that axis's length
        let (sx, sy) = (-2.0, 0.5);
        let s = e.scaled_xy(sx, sy).unwrap();
        assert_eq!(s.x_length(), e.x_length() * 2.0);
        assert_eq!(s.y_length(), e.y_length() * 0.5);
        if e.x_length() > 0.0 && e.y_length() > 0.0 {
            for (nx, ny) in [(0.0, 0.0), (0.25, 0.75), (0.5, 1.0), (1.0, 0.125)] {
                let p = e.evaluate(nx, ny);
                let back = e.inversion(p, 0.0).unwrap();
                assert_eq!((back.x, back.y), (nx, ny), "{e:?}");
            }
            // a point outside has no normalised coordinates
            assert!(e.inversion(pt2(e.x_max() + 1.0, e.mid().y), 0.0).is_err());
        }
    }
}

#[test]
fn e2_hull_is_the_smallest_box_holding_the_points() {
    let mut rng = Rng::new(0x84);
    for _ in 0..CASES {
        let n = 1 + (rng.next_u64() % 8) as usize;
        let pts: Vec<Point2> = (0..n)
            .map(|_| pt2(ri(&mut rng, -9, 9), ri(&mut rng, -9, 9)))
            .collect();
        let h = Extent2d::hull(pts.iter().copied()).unwrap();
        assert!(pts.iter().all(|&p| h.contains_point(p, 0.0)));
        // each of the four sides is touched by a point, so no smaller box holds them
        assert!(pts.iter().any(|p| p.x == h.x_min()));
        assert!(pts.iter().any(|p| p.x == h.x_max()));
        assert!(pts.iter().any(|p| p.y == h.y_min()));
        assert!(pts.iter().any(|p| p.y == h.y_max()));
        // the hull of two groups is the union of their hulls
        let cut = (rng.next_u64() % n as u64) as usize + 1;
        let parts = [&pts[..cut], &pts[cut..]].map(|s| Extent2d::hull(s.iter().copied()));
        match parts {
            [Some(a), Some(b)] => assert_eq!(a.union(b), h),
            [Some(a), None] | [None, Some(a)] => assert_eq!(a, h),
            [None, None] => unreachable!(),
        }
    }
}

#[test]
fn e2_clip_line_stops_on_the_first_boundary_crossing() {
    // box [0,4] x [0,4]; a segment from an inside integer point, direction (dx, dy) with
    // dyadic components: the crossing parameter is the least positive t at which a coordinate
    // reaches a side, and the point there is on the boundary
    let e = Extent2d::from_bounds(0.0, 0.0, 4.0, 4.0).unwrap();
    let mut rng = Rng::new(0x85);
    for _ in 0..CASES {
        let p = pt2(ri(&mut rng, 1, 3), ri(&mut rng, 1, 3));
        let v = Vec2::new(
            [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0][(rng.next_u64() % 7) as usize],
            [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0][(rng.next_u64() % 7) as usize],
        );
        if v.x == 0.0 && v.y == 0.0 {
            continue;
        }
        // the exit parameter by a scan of eighths, then exactly by the sides
        let exit = [(v.x, p.x), (v.y, p.y)]
            .iter()
            .filter(|(d, _)| *d != 0.0)
            .map(|(d, o)| ((if *d > 0.0 { 4.0 } else { 0.0 }) - o) / d)
            .fold(f64::INFINITY, f64::min);
        // a segment ending short of the exit is returned whole; one past it stops at it
        assert_eq!(e.clip_line(p, v, exit / 2.0), exit / 2.0);
        assert_eq!(e.clip_line(p, v, exit * 2.0), exit);
        let at = pt2(p.x + exit * v.x, p.y + exit * v.y);
        assert!(e.is_point_on_boundary(at, 0.0).0);
    }
}

// ----- Extent3d ---------------------------------------------------------------------------

fn pt3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn e3_lattice_laws_and_the_hull_hold_per_axis() {
    let mut rng = Rng::new(0x91);
    for _ in 0..CASES {
        let (a, b, c) = (e3(&mut rng), e3(&mut rng), e3(&mut rng));
        assert_eq!(a.union(b), b.union(a));
        assert_eq!(a.union(b).union(c), a.union(b.union(c)));
        assert_eq!(a.union(a), a);
        assert_eq!(a.intersect(b), b.intersect(a));
        assert_eq!(a.intersect(a.union(b)), Some(a));
        let u = a.union(b);
        assert!(a.is_contained_by(&u, 0.0) && b.is_contained_by(&u, 0.0));
        let both = [
            (a.x_interval(), b.x_interval()),
            (a.y_interval(), b.y_interval()),
            (a.z_interval(), b.z_interval()),
        ]
        .iter()
        .all(|(p, q)| p.intersect(*q).is_some());
        assert_eq!(a.intersect(b).is_some(), both);
        assert_eq!(a.are_disjoint(&b, 0.0), !both);
        if let Some(i) = a.intersect(b) {
            assert!(i.is_contained_by(&a, 0.0) && i.is_contained_by(&b, 0.0));
        }
        // the hull of points holds each and touches all six sides
        let pts: Vec<Point3> = (0..5)
            .map(|_| {
                pt3(
                    ri(&mut rng, -9, 9),
                    ri(&mut rng, -9, 9),
                    ri(&mut rng, -9, 9),
                )
            })
            .collect();
        let h = Extent3d::hull(pts.iter().copied()).unwrap();
        assert!(pts.iter().all(|&p| h.contains_point(p, 0.0)));
        for axis in 0..3 {
            let coord = |p: &Point3| [p.x, p.y, p.z][axis];
            assert!(pts.iter().any(|p| coord(p) == ends3(&h)[axis]));
            assert!(pts.iter().any(|p| coord(p) == ends3(&h)[axis + 3]));
        }
    }
}

/// The squared distance between the nearest integer points of two integer boxes, by scan.
fn scan_min_distance_squared(a: &Extent3d, b: &Extent3d) -> f64 {
    let range = |e: &Extent3d, axis: usize| (ends3(e)[axis] as i64)..=(ends3(e)[axis + 3] as i64);
    let mut best = i64::MAX;
    for ax in range(a, 0) {
        for bx in range(b, 0) {
            let dx = (ax - bx).pow(2);
            for ay in range(a, 1) {
                for by in range(b, 1) {
                    let dy = (ay - by).pow(2);
                    for az in range(a, 2) {
                        for bz in range(b, 2) {
                            best = best.min(dx + dy + (az - bz).pow(2));
                        }
                    }
                }
            }
        }
    }
    best as f64
}

#[test]
fn e3_box_distances_match_a_scan_and_the_corner_maximum() {
    let mut rng = Rng::new(0x92);
    for _ in 0..CASES / 8 {
        let (a, b) = (e3(&mut rng), e3(&mut rng));
        assert_eq!(
            a.min_distance_squared(&b),
            scan_min_distance_squared(&a, &b)
        );
        assert_eq!(a.min_distance_squared(&b), b.min_distance_squared(&a));
        assert!(
            (a.min_distance(&b).powi(2) - a.min_distance_squared(&b)).abs()
                <= 1e-12 * (1.0 + a.min_distance_squared(&b))
        );
        // boxes that overlap are at distance zero
        assert_eq!(a.intersect(b).is_some(), a.min_distance_squared(&b) == 0.0);
        // the largest distance between a corner of one and a corner of the other is the
        // farthest two points can be; MaximumDistance is the diagonal of the union, an upper
        // bound of that, equal to it when the union's ends come from opposite boxes
        let far = a
            .corners()
            .iter()
            .flat_map(|p| b.corners().map(|q| (*p - q).length_squared()))
            .fold(0.0, f64::max);
        let diag = a.max_distance_squared(&b);
        assert!(diag >= far, "{a:?} {b:?}");
        assert_eq!(diag, (a.union(b).max() - a.union(b).min()).length_squared());
        assert!((a.max_distance(&b).powi(2) - diag).abs() <= 1e-12 * (1.0 + diag));
        // a box against itself: its own diagonal, the farthest corner pair
        assert_eq!(
            a.max_distance_squared(&a),
            (a.max() - a.min()).length_squared()
        );
    }
}

#[test]
fn e3_corners_edges_planes_and_spheres_follow_from_the_definition_of_a_box() {
    let mut rng = Rng::new(0x93);
    for _ in 0..CASES {
        let e = e3(&mut rng);
        let corners = e.corners();
        // every corner is on the box, takes each end on each axis, and a box with all sides
        // positive has eight distinct ones
        for c in &corners {
            assert!(e.contains_point(*c, 0.0));
            assert!([e.x_min(), e.x_max()].contains(&c.x));
            assert!([e.y_min(), e.y_max()].contains(&c.y));
            assert!([e.z_min(), e.z_max()].contains(&c.z));
        }
        let lens = [e.x_length(), e.y_length(), e.z_length()];
        if lens.iter().all(|&l| l > 0.0) {
            for i in 0..8 {
                for j in i + 1..8 {
                    assert_ne!(corners[i], corners[j]);
                }
            }
        }
        // the 24 points are 12 edges, each joining two corners that differ on one axis
        let edges = e.edges();
        for pair in edges.chunks(2) {
            assert!(corners.contains(&pair[0]) && corners.contains(&pair[1]));
            let d = pair[1] - pair[0];
            let moved = [d.x, d.y, d.z].iter().filter(|&&c| c != 0.0).count();
            assert!(moved <= 1);
        }
        // the six faces: each plane holds four corners and its normal points into the box
        let (points, normals) = e.planes();
        for (p, n) in points.iter().zip(normals) {
            assert_eq!(n.dot(n), 1.0);
            let on = corners.iter().filter(|c| n.dot(**c - *p) == 0.0).count();
            assert!(on >= 4);
            assert!(corners.iter().all(|c| n.dot(*c - *p) >= 0.0));
        }
        // the sphere about the centre: the radius reaches a corner, the inner one the nearest side
        let s = e.sphere_bound();
        assert_eq!(s.center, e.mid());
        let reach = corners
            .iter()
            .map(|c| (*c - s.center).length())
            .fold(0.0, f64::max);
        assert!((s.radius - reach).abs() <= 1e-12 * (1.0 + reach));
        let half = lens.iter().map(|l| l / 2.0).fold(f64::INFINITY, f64::min);
        assert_eq!(s.min_radius, half);
        assert!(s.min_radius <= s.radius);
        // the largest distance to a point is the farthest corner's
        let p = pt3(
            ri(&mut rng, -12, 12),
            ri(&mut rng, -12, 12),
            ri(&mut rng, -12, 12),
        );
        let far = corners
            .iter()
            .map(|c| (*c - p).length())
            .fold(0.0, f64::max);
        assert!((e.max_distance_to_point(p) - far).abs() <= 1e-12 * (1.0 + far));
    }
}

#[test]
fn e3_distance_to_plane_and_span_along_match_a_scan_of_the_corners() {
    let mut rng = Rng::new(0x94);
    let units = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(0.0, -0.6, 0.8),
    ];
    for _ in 0..CASES {
        let e = e3(&mut rng);
        let origin = pt3(
            ri(&mut rng, -9, 9),
            ri(&mut rng, -9, 9),
            ri(&mut rng, -9, 9),
        );
        let n = units[(rng.next_u64() % 5) as usize];
        let along: Vec<f64> = e.corners().iter().map(|c| n.dot(*c - origin)).collect();
        let (lo, hi) = (
            along.iter().cloned().fold(f64::INFINITY, f64::min),
            along.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        );
        // the box's signed distance from a plane: zero when corners lie on both sides
        // (or on it), else the signed distance of the nearest corner
        let want = if lo <= 0.0 && hi >= 0.0 {
            0.0
        } else if lo > 0.0 {
            lo
        } else {
            hi
        };
        let got = e.distance_to_plane(origin, n);
        assert!(
            (got - want).abs() <= 1e-12,
            "{e:?} {origin:?} {n:?}: {got} {want}"
        );
        // the reach along a direction is the least and the greatest corner projection
        let [low, high] = e.span_along(origin, n);
        assert!((low - lo).abs() <= 1e-12 && (high - hi).abs() <= 1e-12);
    }
}

#[test]
fn e3_a_line_meets_the_box_where_a_scan_of_its_points_does() {
    // integer boxes and dyadic lines: p + t d is exact at every t = k/16, so a scan of the
    // line decides membership with no rounding
    let mut rng = Rng::new(0x95);
    let dirs = [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0];
    for _ in 0..CASES {
        let e = e3(&mut rng);
        let p = pt3(
            ri(&mut rng, -12, 12),
            ri(&mut rng, -12, 12),
            ri(&mut rng, -12, 12),
        );
        let d = Vec3::new(
            dirs[(rng.next_u64() % 7) as usize],
            dirs[(rng.next_u64() % 7) as usize],
            dirs[(rng.next_u64() % 7) as usize],
        );
        if d.length_squared() == 0.0 {
            assert!(e.intersect_line(p, d).is_err());
            continue;
        }
        let inside: Vec<f64> = (-640..=640)
            .map(|k| k as f64 / 16.0)
            .filter(|&t| e.contains_point(p + t * d, 0.0))
            .collect();
        let hit = e.intersect_line(p, d).unwrap();
        match hit {
            LineHit::Miss => assert!(inside.is_empty(), "{e:?} {p:?} {d:?}"),
            LineHit::Touch { t } => {
                // a single contact: the point is on the box and no other scanned t is
                assert!(e.contains_point(p + t * d, 1e-9), "{e:?} {p:?} {d:?} {t}");
                assert!(inside.len() <= 1, "{e:?} {p:?} {d:?}");
            }
            LineHit::Through { enter, exit } => {
                assert!(enter < exit);
                // the scan finds exactly the grid values between the two parameters
                let want: Vec<f64> = (-640..=640)
                    .map(|k| k as f64 / 16.0)
                    .filter(|&t| t >= enter && t <= exit)
                    .collect();
                assert_eq!(inside, want, "{e:?} {p:?} {d:?} [{enter}, {exit}]");
                // both ends are on the box, and the centre is inside
                assert!(e.contains_point(p + enter * d, 1e-9));
                assert!(e.contains_point(p + exit * d, 1e-9));
            }
        }
        // a ray test never culls a box the line (taken forward) hits
        if inside.iter().any(|&t| t >= 0.0) {
            assert!(e.meets_ray(p, d, 0.0), "{e:?} {p:?} {d:?}");
        }
        // a segment with both ends in the box is in the box
        if let [first, .., last] = inside.as_slice() {
            assert!(e.contains_line_seg(p + *first * d, p + *last * d, 0.0));
        }
    }
}

#[test]
fn e3_expansion_and_point_size_follow_the_side_lengths() {
    let mut rng = Rng::new(0x96);
    for _ in 0..CASES {
        let e = e3(&mut rng);
        let d = ri(&mut rng, 1, 5);
        let big = e.expanded(d).unwrap();
        for (a, b) in [
            (big.x_length(), e.x_length()),
            (big.y_length(), e.y_length()),
            (big.z_length(), e.z_length()),
        ] {
            assert_eq!(a, b + 2.0 * d);
        }
        assert!(e.is_contained_by(&big, 0.0));
        assert_eq!(big.shrunk(d), Some(e));
        let longest = e.x_length().max(e.y_length()).max(e.z_length());
        // point sized: no side longer than the tolerance
        assert!(e.is_point_sized(longest));
        if longest > 0.0 {
            assert!(!e.is_point_sized(longest - 0.5));
        }
        // a box is disjoint from its translate by more than its width, touching otherwise
        let shift = Vec3::new(e.x_length() + 1.0, 0.0, 0.0);
        let moved = Extent3d::from_corners(e.min() + shift, e.max() + shift).unwrap();
        assert!(e.are_disjoint(&moved, 0.0));
        assert!(!e.are_disjoint(&moved, 1.0));
    }
}

/// A point 1 outside the box in x, on its low y side, is outside it with tolerance 0 (a point
/// is inside iff every coordinate is). The pin's boundary snap clamped every coordinate of a
/// point on any one boundary, so it accepted this point (fixed in TV3b).
#[test]
fn e2_inversion_refuses_a_point_outside_on_one_axis_even_when_on_a_boundary_of_another() {
    let e = Extent2d::from_bounds(0.0, 0.0, 4.0, 4.0).unwrap();
    assert!(e.inversion(pt2(5.0, 0.0), 0.0).is_err());
    assert!(e.inversion(pt2(-1.0, 4.0), 0.0).is_err());
}

/// A point interval has no parameter ([`Extent1d::inversion`] documents `None` for a
/// zero-length interval), at its own point as anywhere: the quotient there is 0/0.
#[test]
fn e1_a_point_interval_has_no_parameter_even_at_its_own_point() {
    let e = Extent1d::point(3.0).unwrap();
    assert_eq!(e.inversion(3.0).parameter, None);
}

/// #33809: a point on a side's line but past the side's end is not on the boundary, and
/// `inversion` refuses it; a point on a corner, or within `tol` of a side, is.
#[test]
fn a_point_on_a_sides_line_past_the_side_is_not_on_the_boundary() {
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let tol = 1e-9;
    for q in [
        pt2(100.0, 0.0),
        pt2(-3.0, 1.0),
        pt2(0.0, 7.0),
        pt2(1.0, -0.5),
    ] {
        assert_eq!(
            e.is_point_on_boundary(q, tol),
            (false, Vec2::new(0.0, 0.0)),
            "{q:?}"
        );
        assert!(e.inversion(q, tol).is_err(), "{q:?}");
    }
    assert_eq!(
        e.is_point_on_boundary(pt2(1.0, 0.0), tol),
        (true, Vec2::new(-1.0, 1.0))
    );
    assert_eq!(
        e.is_point_on_boundary(pt2(0.5, 1.0 + 1e-10), tol),
        (true, Vec2::new(0.0, -1.0))
    );
    assert_eq!(
        e.is_point_on_boundary(pt2(1.0 + 1e-10, -1e-10), tol),
        (true, Vec2::new(-1.0, 1.0))
    );
    assert_eq!(
        e.inversion(pt2(0.5, 1.0 + 1e-10), tol).unwrap(),
        pt2(0.5, 1.0)
    );
}
