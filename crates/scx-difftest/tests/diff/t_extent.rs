// Written for solidcorex. Apache-2.0.
//! `extent1d.rs`, `extent2d.rs`, `extent3d.rs`, `periodic_extent1d.rs`.
//!
//! The diff bodies call scx's API. [`crate::pin_extent`] gives the pin the same names, made of the
//! pin's own calls. An input box that is inverted, or has an end that is not finite or is the
//! pin's `SM_INFINITE_PARAMETER` marker, is `None` on both sides ([`crate::facade::plain_ends`]),
//! since scx holds no inverted extent and no end that is not a finite value. A result with an
//! end that is not finite is `None` on both sides too. A transform that only grows
//! (`expanded`) is given `|d|`; the shrinking direction is `shrunk`.

use crate::diff;
use crate::harness::{Bits, Law, List, Out, Tol};
use crate::holds;
use scx_num::extent1d::ExtentPointType;

type I = [f64; 2];
type Extent1d = scx_num::extent1d::Extent1d;
type R = [f64; 4];
type B = [f64; 6];
type V = [f64; 3];
type P = [f64; 2];

/// `got` is `want`, down to a NaN's sign (a zero's sign is not read: [`z`]).
fn is<T: std::fmt::Debug>(got: &T, want: &T) -> Result<(), String> {
    let (g, w) = (format!("{got:?}"), format!("{want:?}"));
    if g == w {
        Ok(())
    } else {
        Err(format!("got {g}, the definition gives {w}"))
    }
}
/// An end with its zero unsigned: `min(0, -0)` may give either, and nothing reads the sign.
fn z(x: f64) -> f64 {
    x + 0.0
}
/// scx's interval as its ends.
fn ends(e: Option<Extent1d>) -> Option<[f64; 2]> {
    e.map(|e| [z(e.min()), z(e.max())])
}
/// The interval `[lo, hi]` as its ends: finite and not inverted.
fn model(lo: f64, hi: f64) -> Option<[f64; 2]> {
    (lo.is_finite() && hi.is_finite() && lo <= hi).then_some([z(lo), z(hi)])
}
/// The interval `[a[0], a[1]]`, `None` when an end is not finite or it is inverted: scx's
/// own constructor, which knows no end that the pin reserves for itself.
fn xe1(a: I) -> Option<Extent1d> {
    Extent1d::new(a[0], a[1])
}
fn same_to_tol(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol.abs()
}
/// `|a - b|` within `EFF_ZERO` scaled by `1 + max(|a|, |b|)`.
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= scx_num::math::EFF_ZERO * (1.0 + a.abs().max(b.abs()))
}
fn disjoint(a: I, b: I, t: f64) -> bool {
    (a[0] > b[1] - t) || (a[1] < b[0] + t)
}

type O1 = Option<Extent1d>;
#[allow(clippy::type_complexity)]
fn e1_constructors_law() -> Law<(f64, f64), (O1, O1, O1, O1)> {
    Law::new(
        "a point, the spanned pair, the ordered pair, nothing",
        |&(a, b), (p, s, n, h)| {
            let span = (a.is_finite() && b.is_finite()).then(|| {
                let (lo, hi) = if a > b { (b, a) } else { (a, b) };
                [z(lo), z(hi)]
            });
            is(
                &(ends(*p), ends(*s), ends(*n), ends(*h)),
                &(model(a, a), span, model(a, b), None),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn e1_queries_law() -> Law<(I,), Option<(f64, f64)>> {
    Law::new(
        "the centre (max + min) / 2 and the length max - min",
        |&(a,), got| {
            let want = model(a[0], a[1]).map(|_| ((a[1] + a[0]) / 2.0, a[1] - a[0]));
            is(
                &got.map(|(m, l)| (z(m), z(l))),
                &want.map(|(m, l)| (z(m), z(l))),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn e1_max_dimension_law() -> Law<(I,), Option<f64>> {
    Law::new("the larger absolute end", |&(a,), got| {
        is(got, &model(a[0], a[1]).map(|_| a[1].abs().max(a[0].abs())))
    })
}
#[allow(clippy::type_complexity)]
fn e1_transforms_law() -> Law<(I, f64), Option<((Extent1d, O1, O1), O1)>> {
    Law::new(
        "negation, shift, scaling and shrinking of each end",
        |&(a, v), got| {
            let (lo, hi) = (a[0], a[1]);
            let span = |x: f64, y: f64| {
                let (l, h) = if x > y { (y, x) } else { (x, y) };
                (x.is_finite() & y.is_finite()).then_some([z(l), z(h)])
            };
            let d = v.abs();
            let want = model(lo, hi).map(|_| {
                (
                    (
                        Some([z(-hi), z(-lo)]),
                        model(lo + v, hi + v),
                        span(lo * v, hi * v),
                    ),
                    model(lo - -d, hi + -d),
                )
            });
            let have = got.map(|((n, t, s), k)| {
                ((Some([z(n.min()), z(n.max())]), ends(t), ends(s)), ends(k))
            });
            is(&have, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e1_snap_value_law() -> Law<(I, f64, f64), Option<f64>> {
    Law::new(
        "the end within the tolerance of it, else the value",
        |&(a, v, t), got| {
            let want = model(a[0], a[1]).map(|_| {
                if v < a[0] + t {
                    a[0]
                } else if v > a[1] - t {
                    a[1]
                } else {
                    v
                }
            });
            is(&got.map(z), &want.map(z))
        },
    )
}
#[allow(clippy::type_complexity)]
fn e1_with_bounds_law() -> Law<(I, f64, f64), Option<(O1, O1, O1)>> {
    Law::new(
        "the interval with one end replaced, refused when inverted",
        |&(a, x, y), got| {
            let want = model(a[0], a[1]).map(|_| (model(x, y), model(x, a[1]), model(a[0], y)));
            is(&got.map(|(p, q, r)| (ends(p), ends(q), ends(r))), &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e1_pair_law() -> Law<(I, I), Option<bool>> {
    Law::new("both ends equal to the scaled zero", |&(a, b), got| {
        let want = model(a[0], a[1])
            .zip(model(b[0], b[1]))
            .map(|_| same(a[0], b[0]) && same(a[1], b[1]));
        is(got, &want)
    })
}
#[allow(clippy::type_complexity)]
fn e1_union_intersect_law() -> Law<(I, I), Option<(Extent1d, O1)>> {
    Law::new(
        "the hull of the two, and their overlap when they touch",
        |&(a, b), got| {
            let want = model(a[0], a[1]).zip(model(b[0], b[1])).map(|_| {
                (
                    Some([z(a[0].min(b[0])), z(a[1].max(b[1]))]),
                    (!disjoint(a, b, 0.0)).then(|| [z(a[0].max(b[0])), z(a[1].min(b[1]))]),
                )
            });
            let have = got.map(|(u, i)| (Some([z(u.min()), z(u.max())]), ends(i)));
            is(&have, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e1_pair_tol_law() -> Law<(I, I, f64), Option<(bool, bool, bool)>> {
    Law::new(
        "separated, equal to the tolerance, inside the other grown by it",
        |&(a, b, t), got| {
            let want = model(a[0], a[1]).zip(model(b[0], b[1])).map(|_| {
                (
                    disjoint(a, b, t),
                    same_to_tol(a[0], b[0], t) && same_to_tol(a[1], b[1], t),
                    b[0] - t <= a[0] && b[1] + t >= a[1],
                )
            });
            is(got, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e1_are_equal_bounds_law() -> Law<(I, f64, f64, f64), Option<bool>> {
    Law::new(
        "each end within the tolerance of the bound",
        |&(a, x, y, t), got| {
            let want =
                model(a[0], a[1]).map(|_| same_to_tol(a[0], x, t) && same_to_tol(a[1], y, t));
            is(got, &want)
        },
    )
}
type Value = (bool, (bool, f64), ExtentPointType, bool);
#[allow(clippy::type_complexity)]
fn e1_value_tol_law() -> Law<(I, f64, f64), Option<Value>> {
    Law::new(
        "containment, boundary, class and degeneracy by the definitions",
        |&(a, v, t), got| {
            let (lo, hi) = (a[0], a[1]);
            let on_min = (v - lo).abs() < t;
            let on_max = (v - hi).abs() < t;
            let other = if on_min && on_max {
                if (v - lo).abs() < (v - hi).abs() {
                    hi
                } else {
                    lo
                }
            } else if on_min {
                hi
            } else {
                lo
            };
            let class = if (v - lo).abs() <= t && (v - hi).abs() <= t {
                ExtentPointType::Both
            } else if (v - lo).abs() <= t {
                ExtentPointType::Start
            } else if (v - hi).abs() <= t {
                ExtentPointType::End
            } else if v - lo >= 0.0 && hi - v >= 0.0 {
                ExtentPointType::Inside
            } else {
                ExtentPointType::Outside
            };
            let want = model(lo, hi).map(|_| {
                (
                    v >= lo - t && v <= hi + t,
                    (on_min || on_max, z(other)),
                    class,
                    (lo >= hi - t) && (lo <= hi + t),
                )
            });
            let have = got.map(|(c, (b, o), k, d)| (c, (b, z(o)), k, d));
            is(&have, &want)
        },
    )
}

/// scx's result judged by an oracle of `pin_truths`: a total, scx-free recomputation of the
/// true result (those oracles judged the inputs where the pin was wrong; here they judge
/// every input, at the tolerance the pin comparison used).
fn oracle<A, Got: Bits>(truth: fn(&A) -> Out, a: &A, got: &Got) -> Result<(), String> {
    let mut have = Out::default();
    got.bits(&mut have);
    let want = truth(a);
    if Tol::DEFAULT.agree(&have, &want) {
        Ok(())
    } else {
        Err(format!("the truth is {want:?}"))
    }
}
macro_rules! oracle_law {
    ($law:ident, $truth:path, $a:ty) => {
        fn $law<Got: Bits>() -> Law<$a, Got> {
            Law::new("the truth (a total oracle, pin_truths)", |a, got| {
                oracle($truth().truth, a, got)
            })
        }
    };
}
oracle_law!(e1_hull_law, crate::pin_truths::e1_hull, (f64, f64));
oracle_law!(e1_expanded_law, crate::pin_truths::e1_expanded, (I, f64));
oracle_law!(
    e1_hull_value_law,
    crate::pin_truths::e1_hull_value,
    (I, f64)
);
oracle_law!(e2_hull_law, crate::pin_truths::e2_hull, (P, P));
oracle_law!(e2_hull_point_law, crate::pin_truths::e2_hull_point, (R, P));
oracle_law!(
    e2_expand_scale_law,
    crate::pin_truths::e2_expand_scale,
    (R, f64, Option<f64>)
);
oracle_law!(
    e2_expanded_vec_law,
    crate::pin_truths::e2_expanded_vec,
    (R, P)
);
oracle_law!(
    e2_intersect_with_infinite_line_law,
    crate::pin_truths::e2_intersect_with_infinite_line,
    (R, P, P, Option<f64>, Option<f64>)
);
oracle_law!(e3_hull_law, crate::pin_truths::e3_hull, (V, V));
oracle_law!(e3_hull_point_law, crate::pin_truths::e3_hull_point, (B, V));
oracle_law!(e3_expand_law, crate::pin_truths::e3_expand, (B, f64));
oracle_law!(
    pe_set_min_max_law,
    crate::pin_truths::pe_set_min_max,
    (V, bool, f64, f64, Option<f64>, bool)
);

type O2 = Option<scx_num::extent2d::Extent2d>;
type O3 = Option<scx_num::extent3d::Extent3d>;
/// The rectangle with corners `(a[0], a[1])` and `(a[2], a[3])`, scx's own constructor.
fn xe2(a: R) -> O2 {
    scx_num::extent2d::Extent2d::from_corners(
        scx_num::vector2d::Point2::new(a[0], a[1]),
        scx_num::vector2d::Point2::new(a[2], a[3]),
    )
}
/// The box with corners `a[..3]` and `a[3..]`.
fn xe3(a: B) -> O3 {
    scx_num::extent3d::Extent3d::from_corners(
        scx_num::vector3d::Point3::new(a[0], a[1], a[2]),
        scx_num::vector3d::Point3::new(a[3], a[4], a[5]),
    )
}
/// A rectangle as `[xmin, ymin, xmax, ymax]`, zeros unsigned.
fn r2(e: &scx_num::extent2d::Extent2d) -> [f64; 4] {
    [z(e.x_min()), z(e.y_min()), z(e.x_max()), z(e.y_max())]
}
fn or2(e: &O2) -> Option<[f64; 4]> {
    e.as_ref().map(r2)
}
/// A box as `[xmin, ymin, zmin, xmax, ymax, zmax]`, zeros unsigned.
fn r3(e: &scx_num::extent3d::Extent3d) -> [f64; 6] {
    let (lo, hi) = (e.min(), e.max());
    [z(lo.x), z(lo.y), z(lo.z), z(hi.x), z(hi.y), z(hi.z)]
}
fn or3(e: &O3) -> Option<[f64; 6]> {
    e.as_ref().map(r3)
}
/// The rectangle `[xmin, ymin, xmax, ymax]` where each axis is finite and ordered.
fn m2(a: R) -> Option<[f64; 4]> {
    (model(a[0], a[2]).is_some() && model(a[1], a[3]).is_some()).then(|| a.map(z))
}
/// The box `[min.., max..]` where each axis is finite and ordered.
fn m3(a: B) -> Option<[f64; 6]> {
    (model(a[0], a[3]).is_some() && model(a[1], a[4]).is_some() && model(a[2], a[5]).is_some())
        .then(|| a.map(z))
}
fn sorted(a: f64, b: f64) -> (f64, f64) {
    if a > b { (b, a) } else { (a, b) }
}
fn same2(a: R, b: R) -> bool {
    same(a[0], b[0]) && same(a[1], b[1]) && same(a[2], b[2]) && same(a[3], b[3])
}
fn disjoint2(a: R, b: R, t: f64) -> bool {
    a[0] > b[2] + t || a[1] > b[3] + t || a[2] < b[0] - t || a[3] < b[1] - t
}
fn disjoint3(a: B, b: B, t: f64) -> bool {
    a[0] > b[3] + t
        || a[1] > b[4] + t
        || a[2] > b[5] + t
        || a[3] < b[0] - t
        || a[4] < b[1] - t
        || a[5] < b[2] - t
}
/// The value at normalised `t` of `[lo, hi]`: the end at 0 and 1, else `lo + t (hi - lo)`.
fn along(lo: f64, hi: f64, t: f64) -> f64 {
    if t == 0.0 {
        lo
    } else if t == 1.0 {
        hi
    } else {
        lo + t * (hi - lo)
    }
}

#[allow(clippy::type_complexity)]
fn e2_constructors_law() -> Law<(P, P), (O2, O2, O2)> {
    Law::new(
        "the spanned box, the ordered box, nothing",
        |&(a, b), (s, c, h)| {
            let span =
                (a[0].is_finite() && a[1].is_finite() && b[0].is_finite() && b[1].is_finite())
                    .then(|| {
                        let (x0, x1) = sorted(a[0], b[0]);
                        let (y0, y1) = sorted(a[1], b[1]);
                        [z(x0), z(y0), z(x1), z(y1)]
                    });
            is(
                &(or2(s), or2(c), or2(h)),
                &(span, m2([a[0], a[1], b[0], b[1]]), None),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_from_point_law() -> Law<(P,), O2> {
    Law::new("the point, where finite", |&(a,), got| {
        is(
            &or2(got),
            &(a[0].is_finite() && a[1].is_finite()).then(|| [z(a[0]), z(a[1]), z(a[0]), z(a[1])]),
        )
    })
}
#[allow(clippy::type_complexity)]
fn e2_from_bounds_law() -> Law<(R,), O2> {
    Law::new("the four bounds, where finite and ordered", |&(a,), got| {
        is(&or2(got), &m2(a))
    })
}
#[allow(clippy::type_complexity)]
fn e2_transposed_law() -> Law<(R,), O2> {
    Law::new("x and y exchanged", |&(a,), got| {
        is(&or2(got), &m2(a).map(|r| [r[1], r[0], r[3], r[2]]))
    })
}
type Q2 = (
    (f64, f64, f64, f64),
    (Extent1d, Extent1d, scx_num::vector2d::Vec2),
    (f64, f64),
);
#[allow(clippy::type_complexity)]
fn e2_queries_law() -> Law<(R,), Option<Q2>> {
    Law::new(
        "the bounds, the intervals, the diagonal and the lengths",
        |&(a,), got| {
            let want = m2(a).map(|_| {
                (
                    (z(a[0]), z(a[2]), z(a[1]), z(a[3])),
                    (
                        [z(a[0]), z(a[2])],
                        [z(a[1]), z(a[3])],
                        [z(a[2] - a[0]), z(a[3] - a[1])],
                    ),
                    (z(a[2] - a[0]), z(a[3] - a[1])),
                )
            });
            let have = got.as_ref().map(|((a, b, c, d), (x, y, sz), (l, m))| {
                (
                    (z(*a), z(*b), z(*c), z(*d)),
                    (
                        [z(x.min()), z(x.max())],
                        [z(y.min()), z(y.max())],
                        [z(sz.x), z(sz.y)],
                    ),
                    (z(*l), z(*m)),
                )
            });
            is(&have, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_max_dimension_law() -> Law<(R,), Option<f64>> {
    Law::new("the largest absolute coordinate", |&(a,), got| {
        let big = |lo: f64, hi: f64| hi.abs().max(lo.abs());
        is(got, &m2(a).map(|_| big(a[0], a[2]).max(big(a[1], a[3]))))
    })
}
#[allow(clippy::type_complexity)]
fn e2_with_intervals_law() -> Law<
    (R, I),
    Option<(
        scx_num::extent2d::Extent2d,
        scx_num::extent2d::Extent2d,
        scx_num::extent2d::Extent2d,
    )>,
> {
    Law::new("the box with an interval replaced", |&(a, i), got| {
        let want = m2(a).zip(model(i[0], i[1])).map(|(r, _)| {
            (
                Some([z(i[0]), r[1], z(i[1]), r[3]]),
                Some([r[0], z(i[0]), r[2], z(i[1])]),
                Some([r[1], z(i[0]), r[3], z(i[1])]),
            )
        });
        let have = got
            .as_ref()
            .map(|(p, q, r)| (Some(r2(p)), Some(r2(q)), Some(r2(r))));
        is(&have, &want)
    })
}
#[allow(clippy::type_complexity)]
fn e2_with_bounds_law() -> Law<(R, f64), Option<((O2, O2), (O2, O2))>> {
    Law::new(
        "each interval with one bound moved, refused when inverted",
        |&(a, x), got| {
            let put = |ok: bool, r: [f64; 4]| ok.then_some(r);
            let want = m2(a).map(|r| {
                (
                    (
                        put(model(x, a[2]).is_some(), [z(x), r[1], r[2], r[3]]),
                        put(model(a[0], x).is_some(), [r[0], r[1], z(x), r[3]]),
                    ),
                    (
                        put(model(x, a[3]).is_some(), [r[0], z(x), r[2], r[3]]),
                        put(model(a[1], x).is_some(), [r[0], r[1], r[2], z(x)]),
                    ),
                )
            });
            let have = got
                .as_ref()
                .map(|((p, q), (r, s))| ((or2(p), or2(q)), (or2(r), or2(s))));
            is(&have, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_pair_law() -> Law<(R, R), Option<(bool, f64)>> {
    Law::new(
        "equality to the scaled zero and the largest bound gap",
        |&(a, b), got| {
            let mut d = 0.0;
            for t in [
                (a[0] - b[0]).abs(),
                (a[2] - b[2]).abs(),
                (a[1] - b[1]).abs(),
                (a[3] - b[3]).abs(),
            ] {
                if t > d {
                    d = t;
                }
            }
            is(got, &m2(a).zip(m2(b)).map(|_| (same2(a, b), d)))
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_union_intersect_law() -> Law<(R, R), Option<(scx_num::extent2d::Extent2d, O2)>> {
    Law::new("the hull of the two and their overlap", |&(a, b), got| {
        let want = m2(a).zip(m2(b)).map(|_| {
            (
                Some([
                    z(a[0].min(b[0])),
                    z(a[1].min(b[1])),
                    z(a[2].max(b[2])),
                    z(a[3].max(b[3])),
                ]),
                (!disjoint2(a, b, 0.0)).then(|| {
                    [
                        z(a[0].max(b[0])),
                        z(a[1].max(b[1])),
                        z(a[2].min(b[2])),
                        z(a[3].min(b[3])),
                    ]
                }),
            )
        });
        let have = got.as_ref().map(|(u, i)| (Some(r2(u)), or2(i)));
        is(&have, &want)
    })
}
#[allow(clippy::type_complexity)]
fn e2_pair_tol_law() -> Law<(R, R, f64), Option<(bool, bool, bool, bool)>> {
    Law::new(
        "separated, equal, contained and degenerate by the definitions",
        |&(a, b, t), got| {
            let want = m2(a).zip(m2(b)).map(|_| {
                (
                    disjoint2(a, b, t),
                    (0..4).all(|k| (a[k] - b[k]).abs() <= t.abs()),
                    !(a[0] < b[0] - t || a[1] < b[1] - t || a[2] > b[2] + t || a[3] > b[3] + t),
                    a[0] >= a[2] - t || a[1] >= a[3] - t,
                )
            });
            is(got, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_clamp_point_law() -> Law<(R, P), Option<scx_num::vector2d::Point2>> {
    Law::new("the point with each coordinate clamped", |&(a, p), got| {
        let clamp = |v: f64, lo: f64, hi: f64| {
            let mut r = v;
            if v < lo {
                r = lo;
            }
            if v > hi {
                r = hi;
            }
            r
        };
        let want = m2(a).map(|_| [z(clamp(p[0], a[0], a[2])), z(clamp(p[1], a[1], a[3]))]);
        is(&got.map(|q| [z(q.x), z(q.y)]), &want)
    })
}
#[allow(clippy::type_complexity)]
fn e2_left_eval_law() -> Law<(R, f64), Option<(bool, bool)>> {
    Law::new(
        "not above the middle (NaN is on the left)",
        |&(a, x), got| {
            let left = |lo: f64, hi: f64| {
                let mid = (lo + hi) / 2.0;
                x <= mid || x.is_nan() || mid.is_nan()
            };
            is(got, &m2(a).map(|_| (left(a[0], a[2]), left(a[1], a[3]))))
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_classify_point_law()
-> Law<(R, P, f64, Option<f64>), Option<(ExtentPointType, ExtentPointType)>> {
    Law::new(
        "each coordinate classed against its interval",
        |&(a, p, t, w), got| {
            let class = |v: f64, lo: f64, hi: f64, t: f64| {
                if (v - lo).abs() <= t && (v - hi).abs() <= t {
                    ExtentPointType::Both
                } else if (v - lo).abs() <= t {
                    ExtentPointType::Start
                } else if (v - hi).abs() <= t {
                    ExtentPointType::End
                } else if v - lo >= 0.0 && hi - v >= 0.0 {
                    ExtentPointType::Inside
                } else {
                    ExtentPointType::Outside
                }
            };
            let tv = w.unwrap_or(t);
            is(
                got,
                &m2(a).map(|_| (class(p[0], a[0], a[2], t), class(p[1], a[1], a[3], tv))),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_shrunk_law() -> Law<(R, f64), Option<O2>> {
    Law::new(
        "each interval moved inwards by |d|, refused when it inverts",
        |&(a, d), got| {
            let d = d.abs();
            let want = m2(a).map(|_| {
                let x = model(a[0] - -d, a[2] + -d);
                let y = model(a[1] - -d, a[3] + -d);
                x.zip(y).map(|(x, y)| [x[0], y[0], x[1], y[1]])
            });
            is(&got.as_ref().map(or2), &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e2_evaluate_law() -> Law<(R, f64, f64), Option<scx_num::vector2d::Point2>> {
    Law::new(
        "the point at the normalised coordinates, clamped to the box",
        |&(a, x, y), got| {
            let clamp = |v: f64, lo: f64, hi: f64| {
                let mut r = v;
                if v < lo {
                    r = lo;
                }
                if v > hi {
                    r = hi;
                }
                r
            };
            let want = m2(a).map(|_| {
                [
                    z(clamp(along(a[0], a[2], x), a[0], a[2])),
                    z(clamp(along(a[1], a[3], y), a[1], a[3])),
                ]
            });
            is(&got.map(|q| [z(q.x), z(q.y)]), &want)
        },
    )
}

#[allow(clippy::type_complexity)]
fn e3_constructors_law() -> Law<(V, V), (O3, O3, O3)> {
    Law::new(
        "the spanned box, the ordered box, nothing",
        |&(a, b), (s, c, h)| {
            let span = (a.iter().chain(&b).all(|v| v.is_finite())).then(|| {
                let (x0, x1) = sorted(a[0], b[0]);
                let (y0, y1) = sorted(a[1], b[1]);
                let (z0, z1) = sorted(a[2], b[2]);
                [z(x0), z(y0), z(z0), z(x1), z(y1), z(z1)]
            });
            is(
                &(or3(s), or3(c), or3(h)),
                &(span, m3([a[0], a[1], a[2], b[0], b[1], b[2]]), None),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn e3_from_point_law() -> Law<(V,), O3> {
    Law::new("the point, where finite", |&(a,), got| {
        is(
            &or3(got),
            &a.iter()
                .all(|v| v.is_finite())
                .then(|| [z(a[0]), z(a[1]), z(a[2]), z(a[0]), z(a[1]), z(a[2])]),
        )
    })
}
#[allow(clippy::type_complexity)]
fn e3_from_bounds_law() -> Law<(B,), O3> {
    Law::new("the six bounds, where finite and ordered", |&(a,), got| {
        is(&or3(got), &m3(a))
    })
}
#[allow(clippy::type_complexity)]
fn e3_max_length_law() -> Law<(B,), Option<f64>> {
    Law::new("the longest side", |&(a,), got| {
        is(
            got,
            &m3(a).map(|_| (a[3] - a[0]).max(a[4] - a[1]).max(a[5] - a[2])),
        )
    })
}
#[allow(clippy::type_complexity)]
fn e3_evaluate_law() -> Law<(B, f64, f64, f64), Option<scx_num::vector3d::Point3>> {
    Law::new(
        "the point at the normalised coordinates",
        |&(a, x, y, w), got| {
            let want = m3(a).map(|_| {
                [
                    z(along(a[0], a[3], x)),
                    z(along(a[1], a[4], y)),
                    z(along(a[2], a[5], w)),
                ]
            });
            is(&got.map(|q| [z(q.x), z(q.y), z(q.z)]), &want)
        },
    )
}
type U3 = (scx_num::extent3d::Extent3d, O3, f64, f64);
#[allow(clippy::type_complexity)]
fn e3_union_intersect_far_law() -> Law<(B, B), Option<U3>> {
    Law::new(
        "the hull, the overlap, and the squared and plain diagonal of the hull",
        |&(a, b), got| {
            let want = m3(a).zip(m3(b)).map(|_| {
                let u = [
                    a[0].min(b[0]),
                    a[1].min(b[1]),
                    a[2].min(b[2]),
                    a[3].max(b[3]),
                    a[4].max(b[4]),
                    a[5].max(b[5]),
                ];
                let (dx, dy, dz) = (u[3] - u[0], u[4] - u[1], u[5] - u[2]);
                let sq = (dx * dx) + (dy * dy) + (dz * dz);
                (
                    Some(u.map(z)),
                    (!disjoint3(a, b, 0.0)).then(|| {
                        [
                            z(a[0].max(b[0])),
                            z(a[1].max(b[1])),
                            z(a[2].max(b[2])),
                            z(a[3].min(b[3])),
                            z(a[4].min(b[4])),
                            z(a[5].min(b[5])),
                        ]
                    }),
                    z(sq),
                    z(if sq <= 0.0 { 0.0 } else { sq.sqrt() }),
                )
            });
            let have = got
                .as_ref()
                .map(|(u, i, sq, d)| (Some(r3(u)), or3(i), z(*sq), z(*d)));
            is(&have, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e3_pair_tol_law() -> Law<(B, B, f64), Option<(bool, bool, bool)>> {
    Law::new(
        "separated, contained and point sized by the definitions",
        |&(a, b, t), got| {
            let want = m3(a).zip(m3(b)).map(|_| {
                (
                    disjoint3(a, b, t),
                    !(a[0] < b[0] - t
                        || a[1] < b[1] - t
                        || a[2] < b[2] - t
                        || a[3] > b[3] + t
                        || a[4] > b[4] + t
                        || a[5] > b[5] + t),
                    !((a[3] - a[0]).abs() > t
                        || (a[4] - a[1]).abs() > t
                        || (a[5] - a[2]).abs() > t),
                )
            });
            is(got, &want)
        },
    )
}
/// The distance from `p` to the farthest of the box's eight corners.
#[allow(clippy::type_complexity)]
fn e3_point_law() -> Law<(B, V), Option<f64>> {
    Law::new(
        "the distance to the farthest of the eight corners",
        |&(a, p), got| {
            let mut far = 0.0_f64;
            for k in 0..8 {
                let c = [
                    if k & 1 == 0 { a[0] } else { a[3] },
                    if k & 2 == 0 { a[1] } else { a[4] },
                    if k & 4 == 0 { a[2] } else { a[5] },
                ];
                let (dx, dy, dz) = (p[0] - c[0], p[1] - c[1], p[2] - c[2]);
                let sq = (dx * dx) + (dy * dy) + (dz * dz);
                let d = if sq <= 0.0 { 0.0 } else { sq.sqrt() };
                // a NaN distance (a NaN point) is every corner's, and the box's
                far = if d.is_nan() || far.is_nan() {
                    f64::NAN
                } else {
                    far.max(d)
                };
            }
            is(got, &m3(a).map(|_| far))
        },
    )
}
#[allow(clippy::type_complexity)]
fn e3_point_tol_law() -> Law<(B, V, f64), Option<(bool, (bool, scx_num::vector3d::Vec3))>> {
    Law::new(
        "inside the grown box, and on a side with the inward direction",
        |&(a, p, t), got| {
            let inside = !(p[0] < a[0] - t
                || p[1] < a[1] - t
                || p[2] < a[2] - t
                || p[0] > a[3] + t
                || p[1] > a[4] + t
                || p[2] > a[5] + t);
            let mut on = false;
            let mut side = |v: f64, lo: f64, hi: f64| {
                if (v - lo).abs() <= t {
                    on = true;
                    1.0
                } else if (v - hi).abs() <= t {
                    on = true;
                    -1.0
                } else {
                    0.0
                }
            };
            let du = [
                side(p[0], a[0], a[3]),
                side(p[1], a[1], a[4]),
                side(p[2], a[2], a[5]),
            ];
            let want = m3(a).map(|_| (inside, (on, du)));
            let have = got.as_ref().map(|(c, (o, v))| (*c, (*o, v.to_array())));
            is(&have, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e3_shrunk_law() -> Law<(B, f64), Option<O3>> {
    Law::new(
        "each interval moved inwards by |d|, refused when it inverts",
        |&(a, d), got| {
            let d = d.abs();
            let want = m3(a).map(|_| {
                let x = model(a[0] - -d, a[3] + -d);
                let y = model(a[1] - -d, a[4] + -d);
                let w = model(a[2] - -d, a[5] + -d);
                x.zip(y)
                    .zip(w)
                    .map(|((x, y), w)| [x[0], y[0], w[0], x[1], y[1], w[1]])
            });
            is(&got.as_ref().map(or3), &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn e3_min_max_at_law() -> Law<(B, usize), Option<(f64, f64)>> {
    Law::new("the bounds on the axis, 0 past the last", |&(a, i), got| {
        let want = m3(a).map(|_| if i < 3 { (a[i], a[i + 3]) } else { (0.0, 0.0) });
        is(
            &got.map(|(l, h)| (z(l), z(h))),
            &want.map(|(l, h)| (z(l), z(h))),
        )
    })
}

// --- Extent1d
holds!(e1_constructors, e1_constructors_law, |a: f64, b: f64| (
    m::extent1d::Extent1d::point(a),
    m::extent1d::Extent1d::spanning(a, b),
    xe1([a, b]),
    m::extent1d::Hull1d::EMPTY.finish()
));
holds!(e1_hull, e1_hull_law, |a: f64, b: f64| {
    m::extent1d::Extent1d::hull([a, b])
});
holds!(e1_queries, e1_queries_law, |a: I| xe1(a)
    .map(|e| (e.mid(), e.length())));
holds!(e1_max_dimension, e1_max_dimension_law, |a: I| xe1(a)
    .map(|e| e.max_dimension()));
holds!(e1_transforms, e1_transforms_law, |a: I, v: f64| xe1(a).map(
    |e| (
        (e.negated(), e.translated(v), e.scaled(v)),
        e.shrunk(v.abs()),
    )
));
holds!(e1_expanded, e1_expanded_law, |a: I, v: f64| m::e1(a)
    .map(|e| (e.expanded(v.abs()), e.expanded_relative(v.abs()))));
diff!(
    e1_value_ops,
    recorded,
    pin_defect = crate::pin_defects::e1_point_inversion,
    |a: I, v: f64| m::e1(a).map(|e| (
        (
            e.t_left_eval(v),
            e.clamp_value(v),
            e.evaluate(v),
            e.distance_from(v),
        ),
        (e.inversion(v), e.periodic_wrap(v), e.is_closed(v)),
    ))
);
holds!(e1_hull_value, e1_hull_value_law, |a: I, v: f64| m::e1(a)
    .map(|e| {
        let mut h = m::extent1d::Hull1d::EMPTY;
        h.add_extent(e);
        let u = h.union([v].into_iter().collect());
        h.add(v);
        (h.finish(), u.finish())
    }));
holds!(e1_snap_value, e1_snap_value_law, |a: I, v: f64, t: f64| {
    xe1(a).map(|e| e.snap_value(v, t))
});
holds!(
    e1_with_bounds,
    e1_with_bounds_law,
    |a: I, x: f64, y: f64| xe1(a).map(|e| (xe1([x, y]), e.with_min(x), e.with_max(y)))
);
holds!(e1_pair, e1_pair_law, |a: I, b: I| xe1(a)
    .zip(xe1(b))
    .map(|(e, f)| e.are_same(&f)));
holds!(e1_union_intersect, e1_union_intersect_law, |a: I, b: I| {
    xe1(a)
        .zip(xe1(b))
        .map(|(e, f)| (e.union(f), e.intersect(f)))
});
holds!(e1_pair_tol, e1_pair_tol_law, |a: I, b: I, t: f64| xe1(a)
    .zip(xe1(b))
    .map(|(e, f)| (
        e.are_disjoint(&f, t),
        e.are_equal(&f, t),
        e.is_contained_by(&f, t),
    )));
holds!(
    e1_are_equal_bounds,
    e1_are_equal_bounds_law,
    |a: I, x: f64, y: f64, t: f64| xe1(a).map(|e| e.are_equal_bounds(x, y, t))
);
holds!(e1_value_tol, e1_value_tol_law, |a: I, v: f64, t: f64| xe1(
    a
)
.map(|e| (
    e.contains_value(v, t),
    e.is_value_on_boundary(v, t),
    e.classify_point(v, t),
    e.is_degenerate(t),
)));
diff!(
    e1_are_disjoint_periodic,
    recorded,
    |a: I, b: I, p: f64, t: f64| {
        m::e1(a)
            .zip(m::e1(b))
            .map(|(e, f)| e.are_disjoint_periodic(&f, p, t))
    }
);
diff!(
    e1_intersect_periodic,
    recorded,
    pin_defect = crate::pin_defects::e1_intersect_periodic,
    |a: I, b: I, p: f64, d: bool| {
        let at = if d {
            m::extent1d::AtSeam::Split
        } else {
            m::extent1d::AtSeam::Join
        };
        m::e1(a)
            .zip(m::e1(b))
            .map(|(e, f)| e.intersect_periodic(&f, p, at))
    }
);
diff!(
    e1_periodic_value,
    recorded,
    |a: I, v: f64, p: f64, t: f64| m::e1(a).map(|e| (
        e.clamp_periodic_value(v, p, t),
        e.contains_periodic_value(v, p, t),
    ))
);
diff!(
    e1_periodic_boundary,
    recorded,
    |a: I, v: f64, p: f64, t: f64| m::e1(a).map(|e| e.is_value_on_periodic_boundary(v, p, t))
);
diff!(end_new_get, recorded, |d: usize, i: usize, a: I| m::e1(a)
    .map(|e| {
        let mut n = m::end(vec![e; d]);
        if let Some(s) = n.get_mut(i) {
            *s = s.negated();
        }
        (n.get(i), n)
    }));
diff!(
    end_clamp_vector,
    recorded,
    |a: I, b: I, vals: List<f64>, per: Option<bool>, counts: bool| {
        m::e1(a).zip(m::e1(b)).map(|(e, f)| {
            let n = m::end(vec![e, f]);
            let flags = per.map(|p| vec![p; vals.0.len()]);
            let mut out = Vec::new();
            let mut c = vec![0u64; 2];
            let r = n.clamp_vector(
                &vals.0,
                flags.as_deref(),
                &mut out,
                counts.then_some(&mut c),
            );
            (r, out, c)
        })
    }
);

// --- Extent2d
holds!(e2_constructors, e2_constructors_law, |a: P, b: P| (
    m::extent2d::Extent2d::spanning(m::p2(a), m::p2(b)),
    m::extent2d::Extent2d::from_corners(m::p2(a), m::p2(b)),
    m::extent2d::Hull2d::EMPTY.finish()
));
// scx's `from_point` refuses a point that is not finite; the pin's stores any.
holds!(e2_from_point, e2_from_point_law, |a: P| {
    m::extent2d::Extent2d::from_point(m::p2(a))
});
holds!(e2_hull, e2_hull_law, |a: P, b: P| {
    m::extent2d::Extent2d::hull([m::p2(a), m::p2(b)])
});
// scx's four bounds against the pin's `set_min_max_coords` (the pin's `from_bounds` stores
// any four numbers), refused where an end is not finite.
holds!(e2_from_bounds, e2_from_bounds_law, |a: R| {
    m::extent2d::Extent2d::from_bounds(a[0], a[1], a[2], a[3])
});
diff!(e2_from_extent3d, recorded, |b: B| m::e3(b).map(|e| (
    m::extent2d::Extent2d::from_extent3d(&e),
    m::extent2d::Extent2d::from(e),
)));
holds!(e2_transposed, e2_transposed_law, |a: R| xe2(a)
    .map(|e| e.transposed()));
diff!(
    e2_mid,
    recorded,
    pin_defect = crate::pin_defects::e2_mid,
    |a: R| m::e2(a).map(|e| e.mid())
);
holds!(e2_queries, e2_queries_law, |a: R| xe2(a).map(|e| (
    (e.x_min(), e.x_max(), e.y_min(), e.y_max()),
    (e.x_interval(), e.y_interval(), e.size()),
    (e.x_length(), e.y_length()),
)));
holds!(e2_max_dimension, e2_max_dimension_law, |a: R| xe2(a)
    .map(|e| e.max_dimension()));
holds!(e2_hull_point, e2_hull_point_law, |a: R, p: P| m::e2(a).map(
    |e| {
        let mut h = m::extent2d::Hull2d::EMPTY;
        h.add_extent(e);
        let u = h.union([m::p2(p)].into_iter().collect());
        h.add(m::p2(p));
        (h.finish(), u.finish())
    }
));
holds!(e2_with_intervals, e2_with_intervals_law, |a: R, i: I| xe2(
    a
)
.zip(xe1(i))
.map(|(e, i)| (
    e.with_x_interval(i),
    e.with_y_interval(i),
    m::extent2d::Extent2d::from_intervals(e.y_interval(), i),
)));
// One bound moved: the interval's `with_min`/`with_max`, set back on its axis.
holds!(e2_with_bounds, e2_with_bounds_law, |a: R, x: f64| xe2(a)
    .map(|e| (
        (
            e.x_interval().with_min(x).map(|i| e.with_x_interval(i)),
            e.x_interval().with_max(x).map(|i| e.with_x_interval(i)),
        ),
        (
            e.y_interval().with_min(x).map(|i| e.with_y_interval(i)),
            e.y_interval().with_max(x).map(|i| e.with_y_interval(i)),
        ),
    )));
holds!(
    e2_expand_scale,
    e2_expand_scale_law,
    |a: R, d: f64, w: Option<f64>| m::e2(a).map(|e| (
        e.expanded(d.abs()),
        e.expanded_relative(d.abs()),
        w.map_or_else(|| e.scaled(d), |w| e.scaled_xy(d, w)),
    ))
);
holds!(e2_shrunk, e2_shrunk_law, |a: R, d: f64| xe2(a)
    .map(|e| e.shrunk(d.abs())));
holds!(e2_expanded_vec, e2_expanded_vec_law, |a: R, d: P| m::e2(a)
    .map(|e| e.expanded_vec(m::v2([d[0].abs(), d[1].abs()]))));
holds!(e2_pair, e2_pair_law, |a: R, b: R| xe2(a)
    .zip(xe2(b))
    .map(|(e, f)| (e.are_same(&f), e.max_boundary_dist(&f))));
holds!(e2_union_intersect, e2_union_intersect_law, |a: R, b: R| {
    xe2(a)
        .zip(xe2(b))
        .map(|(e, f)| (e.union(f), e.intersect(f)))
});
holds!(e2_pair_tol, e2_pair_tol_law, |a: R, b: R, t: f64| xe2(a)
    .zip(xe2(b))
    .map(|(e, f)| (
        e.are_disjoint(&f, t),
        e.are_equal(&f, t),
        e.is_contained_by(&f, t),
        e.is_degenerate(t),
    )));
diff!(
    e2_point_tol,
    recorded,
    pin_defect = crate::pin_defects::e2_point_tol,
    |a: R, p: P, t: f64| m::e2(a).map(|e| {
        let p = m::p2(p);
        (
            (
                e.contains_point(p, t),
                e.contains_point_dist(p, t),
                e.is_point_on_boundary(p, t),
            ),
            (e.point_boundaries(p, t), e.inversion(p, t)),
        )
    })
);
holds!(e2_classify_point, e2_classify_point_law, |a: R,
                                                  p: P,
                                                  t: f64,
                                                  w: Option<
    f64,
>| xe2(a)
    .map(|e| e.classify_point(m::p2(p), t, w)));
diff!(
    e2_contains_periodic_point,
    recorded,
    |a: R, p: P, u: f64, v: f64, t: f64| m::e2(a).map(|e| e.contains_periodic_point(
        m::p2(p),
        u,
        v,
        t
    ))
);
holds!(e2_evaluate, e2_evaluate_law, |a: R, x: f64, y: f64| xe2(a)
    .map(|e| e.evaluate(x, y)));
holds!(e2_clamp_point, e2_clamp_point_law, |a: R, p: P| xe2(a)
    .map(|e| e.clamp_point(m::p2(p))));
diff!(e2_clip_line, recorded, |a: R, p: P, v: P, t: f64| m::e2(a)
    .map(|e| e.clip_line(m::p2(p), m::v2(v), t)));
holds!(
    e2_intersect_with_infinite_line,
    e2_intersect_with_infinite_line_law,
    |a: R, p: P, v: P, tu: Option<f64>, tv: Option<f64>| {
        m::e2(a).map(|e| e.intersect_with_infinite_line(m::p2(p), m::v2(v), tu, tv))
    }
);
holds!(e2_left_eval, e2_left_eval_law, |a: R, x: f64| xe2(a)
    .map(|e| (e.x_left_eval(x), e.y_left_eval(x))));
diff!(
    e2_point_map_to_domain,
    recorded,
    |a: R, p: P, b: R, sw: bool| {
        let order = if sw {
            m::extent2d::ParamOrder::Swapped
        } else {
            m::extent2d::ParamOrder::Kept
        };
        m::e2(a)
            .zip(m::e2(b))
            .map(|(e, f)| e.point_map_to_domain(m::p2(p), &f, order))
    }
);
diff!(e2_consts, recorded, || [
    m::extent2d::SS_NONE,
    m::extent2d::SS_UMIN,
    m::extent2d::SS_VMIN,
    m::extent2d::SS_UMAX,
    m::extent2d::SS_VMAX
]);

// --- Extent3d
holds!(e3_constructors, e3_constructors_law, |a: V, b: V| (
    m::extent3d::Extent3d::spanning(m::p3(a), m::p3(b)),
    m::extent3d::Extent3d::from_corners(m::p3(a), m::p3(b)),
    m::extent3d::Hull3d::EMPTY.finish()
));
// scx's `from_point` refuses a point that is not finite; the pin's stores any.
holds!(e3_from_point, e3_from_point_law, |a: V| {
    m::extent3d::Extent3d::from_point(m::p3(a))
});
holds!(e3_hull, e3_hull_law, |a: V, b: V| {
    m::extent3d::Extent3d::hull([m::p3(a), m::p3(b)])
});
// scx's six bounds against the pin's `set_min_max_coords` (the pin's `from_bounds` stores
// any six numbers), refused where an end is not finite.
holds!(e3_from_bounds, e3_from_bounds_law, |a: B| {
    m::extent3d::Extent3d::from_bounds(a[0], a[1], a[2], a[3], a[4], a[5])
});
diff!(e3_queries, recorded, |a: B| m::e3(a).map(|e| (
    (e.mid(), e.x_min(), e.x_max(), e.y_min(), e.y_max()),
    (e.z_min(), e.z_max(), e.x_interval(), e.y_interval()),
    (e.z_interval(), e.max_dimension(), e.size(), e.corners()),
    (e.edges(), e.planes(), e.x_length(), e.y_length()),
)));
holds!(e3_max_length, e3_max_length_law, |a: B| xe3(a)
    .map(|e| e.max_length()));
diff!(e3_queries2, recorded, |a: B| m::e3(a).map(|e| {
    let b = e.sphere_bound();
    (e.z_length(), b.center, b.radius)
}));
diff!(e3_sphere_min_radius, recorded, |a: B| m::e3(a)
    .map(|e| e.sphere_bound().min_radius));
holds!(e3_min_max_at, e3_min_max_at_law, |a: B, i: usize| xe3(a)
    .map(|e| m::e3_at(&e, i)));
diff!(e3_with_intervals, recorded, |a: B, i: I| m::e3(a)
    .zip(m::e1(i))
    .map(|(e, i)| (
        e.with_x_interval(i),
        e.with_y_interval(i),
        m::extent3d::Extent3d::from_intervals(e.z_interval(), i, e.x_interval()),
    )));
holds!(e3_hull_point, e3_hull_point_law, |a: B, p: V| m::e3(a).map(
    |e| {
        let mut h = m::extent3d::Hull3d::EMPTY;
        h.add_extent(e);
        let u = h.union([m::p3(p)].into_iter().collect());
        h.add(m::p3(p));
        (h.finish(), u.finish())
    }
));
// One bound moved: the interval's `with_min`/`with_max`, set back on its axis.
diff!(e3_with_bounds, recorded, |a: B, x: f64| m::e3(a).map(|e| (
    (
        e.x_interval().with_min(x).map(|i| e.with_x_interval(i)),
        e.x_interval().with_max(x).map(|i| e.with_x_interval(i)),
    ),
    (
        e.y_interval().with_min(x).map(|i| e.with_y_interval(i)),
        e.y_interval().with_max(x).map(|i| e.with_y_interval(i)),
    ),
)));
holds!(
    e3_evaluate,
    e3_evaluate_law,
    |a: B, x: f64, y: f64, z: f64| xe3(a).map(|e| e.evaluate(x, y, z))
);
// The cone's axis as plain numbers, so the check can read both sides' (`EC2b`: the pin reads
// a small centre offset of overlapping boxes as none).
diff!(
    e3_pair,
    recorded,
    better = crate::pin_defects::e3_pair,
    |a: B, b: B| m::e3(a).zip(m::e3(b)).map(|(e, f)| (
        (e.min_distance_squared(&f), e.min_distance(&f)),
        e.cone_bound_to(&f).ok().map(|(v, t)| ([v.x, v.y, v.z], t)),
    ))
);
holds!(
    e3_union_intersect_far,
    e3_union_intersect_far_law,
    |a: B, b: B| xe3(a).zip(xe3(b)).map(|(e, f)| (
        e.union(f),
        e.intersect(f),
        e.max_distance_squared(&f),
        e.max_distance(&f),
    ))
);
holds!(e3_pair_tol, e3_pair_tol_law, |a: B, b: B, t: f64| xe3(a)
    .zip(xe3(b))
    .map(|(e, f)| (
        e.are_disjoint(&f, t),
        e.is_contained_by(&f, t),
        e.is_point_sized(t),
    )));
holds!(e3_point, e3_point_law, |a: B, p: V| xe3(a)
    .map(|e| e.max_distance_to_point(m::p3(p))));
holds!(e3_point_tol, e3_point_tol_law, |a: B, p: V, t: f64| xe3(a)
    .map(|e| (
        e.contains_point(m::p3(p), t),
        e.is_point_on_boundary(m::p3(p), t),
    )));
/// The pin's `SM_UNDEF_DOUBLE` sentinel.
const UNDEF_DOUBLE: f64 = 1.23456e-61;
/// A box the pin's `is_defined` refuses: a minimum at `SM_UNDEF_DOUBLE` or a maximum at its
/// negation. scx has no such sentinel, so `intersect_line` is compared on other boxes only.
fn pin_undefined(a: B) -> bool {
    let u = UNDEF_DOUBLE;
    a[..3].contains(&u) || a[3..].contains(&-u)
}
diff!(e3_line, recorded, |a: B, p: V, d: V| m::e3(a).map(|e| (
    e.span_along(m::p3(p), m::v3(d)),
    e.distance_to_plane(m::p3(p), m::v3(d)),
)));
diff!(
    e3_intersect_line,
    recorded,
    pin_defect = crate::pin_defects::e3_intersect_line,
    |a: B, p: V, d: V| {
        m::e3(a)
            .filter(|_| !pin_undefined(a))
            .map(|e| e.intersect_line(m::p3(p), m::v3(d)))
    }
);
diff!(
    e3_line_hit_count,
    recorded,
    pin_defect = crate::pin_defects::e3_line_hit_count,
    |a: B, p: V, d: V| m::e3(a).filter(|_| !pin_undefined(a)).map(|e| e
        .intersect_line(m::p3(p), m::v3(d))
        .map(m::extent3d::LineHit::count))
);
diff!(e3_line_tol, recorded, |a: B, p: V, d: V, t: f64| m::e3(a)
    .map(|e| (
        e.contains_line_seg(m::p3(p), m::p3(d), t),
        e.meets_ray(m::p3(p), m::v3(d), t),
    )));
holds!(e3_expand, e3_expand_law, |a: B, d: f64| m::e3(a)
    .map(|e| (e.expanded_relative(d.abs()), e.expanded(d.abs()),)));
holds!(e3_shrunk, e3_shrunk_law, |a: B, d: f64| xe3(a)
    .map(|e| e.shrunk(d.abs())));

// --- PeriodicExtent1d
diff!(pe_constructors, recorded, |a: V, f: bool| (
    m::periodic_extent1d::PeriodicExtent1d::full(a[2]),
    m::pe(a, f)
));
diff!(pe_queries, recorded, |a: V, f: bool| {
    let e = m::pe(a, f);
    (e.is_empty(), e.is_full_period(), e.crosses_seam(), e.mid())
});
diff!(
    pe_set_full_complement,
    recorded,
    |a: V, f: bool, g: bool| {
        let (mut p, mut q) = (m::pe(a, f), m::pe(a, f));
        p.set_full_period(g);
        q.complement();
        (p, q)
    }
);
diff!(
    pe_values,
    recorded,
    truth_defect = crate::pin_truths::pe_values,
    |a: V, f: bool, v: f64| {
        let e = m::pe(a, f);
        (e.map_value(v), e.normalize_value(v), e.contains_value(v))
    }
);
diff!(
    pe_add_interval,
    recorded,
    |a: V, f: bool, x: f64, y: f64, fw: bool| {
        let mut e = m::pe(a, f);
        (e.add_interval(x, y, fw), e)
    }
);
/// Spans disjoint from the extent, in each of the four seam cases (the random draws
/// rarely give one): `(min, max, period, from, to)`.
const PE_DISJOINT: &[[f64; 5]] = &[
    [2.0, 3.0, core::f64::consts::TAU, 5.0, 1.0],
    [5.0, 1.0, core::f64::consts::TAU, 2.0, 3.0],
    [2.0, 3.0, core::f64::consts::TAU, 4.0, 5.0],
    [5.0, 1.0, core::f64::consts::TAU, 6.0, 4.0],
    [1.0e20, -1.0e20, core::f64::consts::TAU, 1.0, 2.0],
];
diff!(pe_add_interval_disjoint, recorded, |i: usize, fw: bool| {
    PE_DISJOINT.get(i).map(|&[a, b, p, x, y]| {
        let mut e = m::pe([a, b, p], false);
        (e.add_interval(x, y, fw), e)
    })
});
holds!(
    pe_set_min_max,
    pe_set_min_max_law,
    |a: V, f: bool, x: f64, y: f64, p: Option<f64>, sp: bool| {
        let mut e = m::pe(a, f);
        (e.set_min_max(x, y, p, sp), e)
    }
);
diff!(
    pe_pair,
    recorded,
    truth_defect = crate::pin_truths::pe_pair,
    |a: V, f: bool, b: V, g: bool| {
        let (e, h) = (m::pe(a, f), m::pe(b, g));
        (e.is_contained_by(&h), e.are_disjoint(&h))
    }
);

crate::diff_recorder!(
    e1_value_ops,
    e1_are_disjoint_periodic,
    e1_intersect_periodic,
    e1_periodic_value,
    e1_periodic_boundary,
    end_new_get,
    end_clamp_vector,
    e2_from_extent3d,
    e2_mid,
    e2_point_tol,
    e2_contains_periodic_point,
    e2_clip_line,
    e2_point_map_to_domain,
    e2_consts,
    e3_queries,
    e3_queries2,
    e3_sphere_min_radius,
    e3_with_intervals,
    e3_with_bounds,
    e3_pair,
    e3_line,
    e3_intersect_line,
    e3_line_hit_count,
    e3_line_tol,
    pe_constructors,
    pe_queries,
    pe_set_full_complement,
    pe_values,
    pe_add_interval,
    pe_add_interval_disjoint,
    pe_pair
);
