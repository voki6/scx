// Written for solidcorex. Apache-2.0.
// Whole-span test for the speed and curvature-radius minima.
// Used only after the pole and corner checks. A failed bound defers
// to the original searches and never waives a test.
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_nurbs::NurbsCurve;
type V = Vec3<I>;
fn pt(x: [f64; 3]) -> V {
    Vec3::from_array(x).map(I::from)
}
fn hull(a: V, b: V) -> V {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn mag(v: V) -> I {
    (v.x.square() + v.y.square() + v.z.square()).sqrt()
}
#[derive(Copy, Clone, Default)]
struct Hom {
    h: V,
    w: I,
}
impl Hom {
    fn delta(self, b: Self) -> Self {
        Self {
            h: self.h - b.h,
            w: self.w - b.w,
        }
    }
    fn fixed(self, q: V) -> V {
        self.h - q * self.w
    }
}

/// Only tests 12 and 14. The ordinary scan retains its end, corner,
/// conic, minimum-speed stop and internal-pole decisions. Use at most
/// 1/256 of the available work across *all* spans and subdivisions.
pub(super) fn clear(
    curve: &crate::Curve,
    speed: f64,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    let crate::Curve::Nurbs(c) = curve else {
        return false;
    };
    let d = c.degree();
    let n = c.points().len();
    if !(2..=17).contains(&d)
        || n <= d
        || (d <= 3 && n == d + 1)
        || c.knot_vector().is_periodic()
        || !c.knot_vector().is_clamped()
        || c.weights().is_some() != c.weighted_points().is_some()
        || !(speed.is_finite() && speed > 0. && radius.is_finite() && radius > 0.)
    {
        return false;
    }
    let mut trial = Budget::new(budget.remaining() / 256);
    let fee = crate::enclosure_units(curve);
    if trial.remaining() < fee || stop.check().is_err() {
        return false;
    }
    let mut work = Refinement {
        fee,
        budget: &mut trial,
        stop,
    };
    let done = work.spans(c, speed, radius).is_some();
    budget.record(trial.used().min(trial.limit()));
    done
}

struct Refinement<'a> {
    fee: u64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Refinement<'_> {
    fn spans(&mut self, c: &NurbsCurve<3>, speed: f64, radius: f64) -> Option<()> {
        let d = c.degree();
        let k = c.knots();
        let knot = |i: usize| k.get(i).copied();
        let n = c.points().len();
        let point = |i: usize| -> Option<Hom> {
            let w = match c.weights() {
                Some(w) => *w.get(i)?,
                None => 1.,
            };
            if !w.is_finite() || w <= 0. {
                return None;
            }
            let w = I::from(w);
            let p = pt(*c.points().get(i)?);
            let h = match c.weighted_points() {
                Some(q) => hull(p * w, pt(*q.get(i)?)),
                None => p,
            };
            Some(Hom { h, w })
        };
        let mut cp = [Hom::default(); 18];
        let row = cp.get_mut(..=d)?;
        let mut seen = false;
        for end in d..n {
            self.stop.check().ok()?;
            let a = knot(end)?;
            let b = knot(end + 1)?;
            if a == b {
                continue;
            }
            if b <= a || !a.is_finite() || !b.is_finite() {
                return None;
            }
            self.budget.charge(self.fee).ok()?;
            seen = true;
            let first = end - d;
            let origin = pt(*c.points().get(first)?);
            for (j, m) in row.iter_mut().enumerate() {
                let p = point(first + j)?;
                *m = Hom {
                    h: p.fixed(origin),
                    w: p.w,
                };
            }
            if knot(first + 1)? == a && knot(end + d)? == b {
                // Both knots have full multiplicity. These are the
                // Bernstein controls themselves, no fitting or insertion.
                if !self.prove(row, I::from(b) - I::from(a), speed, radius, 10) {
                    return None;
                }
            } else {
                polynomial(row, k.get(first..=end + d)?, speed, radius)?;
            }
        }
        seen.then_some(())
    }
    // Every subdivision restricts the SAME homogeneous polynomial.
    // Halving a span halves the parameter length as well. The original
    // curve's two thresholds, margin and end conditions never change.
    fn prove(&mut self, cp: &[Hom], width: I, tol: f64, radius: f64, depth: usize) -> bool {
        if local(cp, width, tol, radius) {
            return true;
        }
        if depth == 0
            || self.stop.check().is_err()
            || self.budget.charge(self.fee.saturating_mul(2)).is_err()
        {
            return false;
        }
        let d = cp.len() - 1;
        let half = I::from(0.5);
        let mut work = [Hom::default(); 18];
        let mut l = work;
        let mut r = work;
        let (Some(row), Some(left), Some(right)) =
            (work.get_mut(..=d), l.get_mut(..=d), r.get_mut(..=d))
        else {
            return false;
        };
        row.copy_from_slice(cp);
        for (i, (low, high)) in left.iter_mut().zip(right.iter_mut().rev()).enumerate() {
            let Some(active) = row.get_mut(..=d - i) else {
                return false;
            };
            let Some((head, tail)) = active.split_first_mut() else {
                return false;
            };
            *low = *head;
            *high = tail.last().copied().unwrap_or(*head);
            let mut last = head;
            for next in tail {
                *last = Hom {
                    h: (last.h + next.h) * half,
                    w: if last.w == next.w {
                        last.w
                    } else {
                        (last.w + next.w) * half
                    },
                };
                last = next;
            }
        }
        self.prove(left, width * half, tol, radius, depth - 1)
            && self.prove(right, width * half, tol, radius, depth - 1)
    }
}
// H and W are homogeneous position and positive weight. P=H/W.
// On t in [0,1], D=(H'-P W')/d, E=(H''-P W'')/(d(d-1)).
// Then |P'|=d |D|/W and |P' x P''|=d²(d-1)|D x E|/W².
// The acceleration term along P' drops out, even with varying W.
fn local(cp: &[Hom], width: I, tol: f64, radius: f64) -> bool {
    let d = cp.len() - 1;
    let zero = pt([0.; 3]);
    let mut max_w = 0f64;
    let Some(first) = cp.first() else {
        return false;
    };
    let constant = cp.iter().all(|p| p.w == first.w && p.w.lo == p.w.hi);
    let mut q = if constant { zero } else { first.h / first.w };
    for p in cp {
        if !(p.w.lo > 0. && p.w.hi.is_finite()) {
            return false;
        }
        if !constant {
            q = hull(q, p.h / p.w);
        }
        max_w = max_w.max(p.w.hi);
    }
    let mut velocity = [zero; 17];
    let mut second = [zero; 16];
    let (Some(delta), Some(acc)) = (velocity.get_mut(..d), second.get_mut(..d - 1)) else {
        return false;
    };
    for ([a, b], v) in cp.array_windows().zip(delta.iter_mut()) {
        *v = b.delta(*a).fixed(q);
    }
    for ([a, b, c], v) in cp.array_windows().zip(acc.iter_mut()) {
        *v = c.delta(*b).delta(b.delta(*a)).fixed(q);
    }
    let (Some(v), Some(s)) = (
        delta.iter().copied().reduce(hull),
        acc.iter().copied().reduce(hull),
    ) else {
        return false;
    };
    let m = mag(v).lo;
    let degree = I::from(d as f64);
    let numerator = degree * I::from(m);
    let w = I::from(max_w);
    let limit = I::from(1. + 1e-9);
    if !(m.is_finite()
        && m > 0.
        && width.lo > 0.
        && numerator.lo > (w * width * I::from(tol) * limit).hi)
    {
        return false;
    }

    let den = I::from(radius) * limit * I::from((d - 1) as f64) * w;
    // Radius = d |D|^3 / ((d-1) W |D x E|). Only one factor of d
    // remains after cancelling d^2 from the cross product.
    let quadratic = numerator * I::from(m);
    if quadratic.lo > (mag(s) * den).hi {
        return true;
    }
    // Longitudinal acceleration can be large on a small geometric arc.
    // The product Bernstein basis makes each cross a convex combination
    // of the control-vector crosses, without assuming independent axes.
    let target = (quadratic * I::from(m)).lo;
    delta
        .iter()
        .all(|v| acc.iter().all(|a| target > (mag(v.cross(*a)) * den).hi))
}
// On each nonempty B-spline span the derivatives lie in the convex
// hulls of the active derivative controls. Equal weights cancel.
fn polynomial(row: &[Hom], knots: &[f64], speed: f64, radius: f64) -> Option<()> {
    let d = row.len() - 1;
    let weight = row.first()?.w;
    if row.iter().any(|p| p.w != weight) {
        return None;
    }
    let width = |i: usize, j: usize| -> Option<I> {
        let span = I::from(*knots.get(i + d + 1)?) - I::from(*knots.get(i + j)?);
        (span.lo > 0.).then_some(span)
    };
    let mut controls = [pt([0.; 3]); 17];
    let a = controls.get_mut(..d)?;
    for (i, ([p, q], x)) in row.array_windows().zip(a.iter_mut()).enumerate() {
        *x = (q.h - p.h) * (I::from(d as f64) / (weight * width(i, 1)?));
    }
    let margin = I::from(1. + 1e-9);
    let lower = mag(a.iter().copied().reduce(hull)?).lo;
    if !(lower.is_finite() && lower > (I::from(speed) * margin).hi) {
        return None;
    }
    let squared = I::from(lower).square().lo;
    for (i, [p, q]) in a.array_windows().enumerate() {
        let accel = (*q - *p) * (I::from((d - 1) as f64) / width(i, 2)?);
        // |P'|^3 / |P' x P''| >= |P'|^2 / |P''|.
        if (I::from(radius) * margin * mag(accel))
            .hi
            .partial_cmp(&squared)
            != Some(std::cmp::Ordering::Less)
        {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
fn cleared(check: &super::ShapeCheck, budget: &mut Budget, stop: &Stop) -> bool {
    use scx_num::vector3d::Point3;
    let c = &check.curve;
    let points = c
        .points()
        .iter()
        .map(|&q| Point3::from_array(q))
        .collect::<Vec<_>>();
    let (a, b) = super::polygon_box(&points);
    let size = super::box_diagonal(c, a, b);
    let dt = c.domain().length();
    clear(
        &crate::Curve::Nurbs(c.clone()),
        (size / dt) / super::BOUNDED_SCALE_PARTS,
        super::bounded_radius_tol(size, dt),
        budget,
        stop,
    )
}
#[cfg(test)]
mod polys {
    use super::*;
    use crate::{EndSupport, ShapeCheck, ShapeVerdict};
    use scx_num::Resolution;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    fn path(d: usize, weight: Option<f64>, offset: f64, angle: f64, defect: usize) -> ShapeCheck {
        let mut knots = vec![0.; d + 1];
        for t in [0.09, 0.2, 0.37, 0.73, 0.91] {
            knots.extend(vec![t; d - 1]);
        }
        knots.extend(vec![1.; d + 1]);
        let k = KnotVector::new(d, knots).unwrap();
        let n = d + 1 + 5 * (d - 1);
        let (s, c) = scx_num::fmath::sin_cos(angle);
        let mut points = (0..n)
            .map(|j| {
                let x = j as f64;
                let y = 0.25 * scx_num::fmath::sin(x * 0.2);
                [offset + c * x - s * y, -offset + s * x + c * y, 0.1 * x]
            })
            .collect::<Vec<_>>();
        let mut w = weight.map(|u| vec![u; n]);
        match defect {
            1 => points[0] = points[1],
            2 => points[n - 1] = points[n - 2],
            3 => {
                for i in d..2 * d {
                    points[i] = points[d - 1];
                }
            }
            4 => points.reverse(),
            5 => w.as_mut().unwrap()[d] *= 0.97,
            6 => {
                for i in n / 2..n {
                    points[i] = points[n - i - 1];
                }
            }
            _ => {}
        }
        ShapeCheck {
            curve: Arc::new(NurbsCurve::new(k, points, w).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        }
    }
    #[test]
    fn repeated_knots_use_bounds_on_every_active_derivative_net() {
        let stop = Stop::new();
        for d in [2, 3, 4, 5, 6, 9] {
            for w in [None, Some(0.82)] {
                for (offset, angle) in [(0., 0.), (1e4, 0.7), (1e5, 1.9)] {
                    for mode in [0, 4] {
                        let c = path(d, w, offset, angle, mode);
                        assert!(
                            cleared(&c, &mut Budget::unlimited(), &stop),
                            "{d} {w:?} {offset} {mode}"
                        );
                        assert!(
                            matches!(
                                c.run(&mut Budget::new(1_000_000), &stop),
                                Ok(ShapeVerdict::Passes)
                            ),
                            "{d} {w:?} {offset} {mode}"
                        );
                    }
                }
            }
        }
    }
    #[test]
    fn endpoints_collapsed_runs_and_turnbacks_cannot_be_cleared() {
        let s = Stop::new();
        for d in [2, 3, 4, 5, 6, 9] {
            for mode in [1, 2, 3, 5, 6] {
                let c = path(d, Some(0.86), 123., 0.4, mode);
                assert!(!cleared(&c, &mut Budget::unlimited(), &s), "{d} {mode}");
            }
        }
        let c = path(3, None, 0., 0., 0);
        assert!(!cleared(&c, &mut Budget::new(0), &s));
        s.set();
        assert!(!cleared(&c, &mut Budget::unlimited(), &s));
    }

    #[test]
    fn corner_between_two_regular_spans_still_requires_native_tangents() {
        let c = ShapeCheck {
            curve: Arc::new(
                NurbsCurve::new(
                    KnotVector::new(2, vec![0., 0., 0., 0.4, 0.4, 1., 1., 1.]).unwrap(),
                    vec![
                        [0., 0., 0.],
                        [1., 0., 0.],
                        [2., 0., 0.],
                        [2., 1., 0.],
                        [2., 2., 0.],
                    ],
                    None,
                )
                .unwrap(),
            ),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        };
        let s = Stop::new();
        // The native corner test must still report the kink.
        assert!(matches!(
            c.run(&mut Budget::new(1_000), &s),
            Ok(ShapeVerdict::Fails { .. })
        ));
    }
}
#[cfg(test)]
mod curvature {
    use super::*;
    use crate::{EndSupport, ShapeCheck, ShapeTest, ShapeVerdict};
    use scx_num::Resolution;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    // (h t, h t^2/2), t in [0,1], followed by a tangent of length sqrt(2).
    // The minimum radius h must be compared with the whole curve's scale.
    // Geometrically spaced weights induce a fractional-linear change of t.
    fn rail(d: usize, h: f64, k: f64, reverse: bool) -> ShapeCheck {
        let join = if reverse { 0.875 } else { 0.125 };
        let knots = KnotVector::new(
            d,
            [vec![0.; d + 1], vec![join; d], vec![1.; d + 1]].concat(),
        )
        .unwrap();
        let mut row = Vec::new();
        for j in 0..=d {
            let t = j as f64 / d as f64;
            row.push([h * t, 0.5 * h * t * (j as f64 - 1.) / (d - 1) as f64, 0.]);
        }
        for j in 1..=d {
            let x = j as f64 / d as f64;
            row.push([h + x, h * 0.5 + x, 0.]);
        }
        let mut weights = (0..=2 * d)
            .map(|j| (0..j.min(d)).fold(1., |v, _| v * k))
            .collect::<Vec<_>>();
        if reverse {
            row.reverse();
            weights.reverse();
        }
        let w = (k != 1.).then_some(weights);
        ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, row, w).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        }
    }
    #[test]
    fn degree_cancels_out_of_the_radius_of_a_parabola() {
        let stop = Stop::new();
        for d in [4, 5, 7, 9, 13, 17] {
            for k in [0.5, 1., 2.] {
                for rev in [false, true] {
                    for h in [0.00005, 0.00014] {
                        let check = rail(d, h, k, rev);
                        assert!(!cleared(&check, &mut Budget::unlimited(), &stop));
                        if k == 1. {
                            assert!(matches!(
                                check.run(&mut Budget::unlimited(), &stop),
                                Ok(ShapeVerdict::Fails {
                                    test: ShapeTest::Radius,
                                    ..
                                })
                            ));
                        }
                    }
                }
            }
        }
    }
    #[test]
    fn safe_rational_radius_converges_on_restricted_intervals() {
        let stop = Stop::new();
        for d in [4, 5, 7, 9] {
            for k in [0.5, 1., 2.] {
                for rev in [false, true] {
                    let check = rail(d, 0.00015, k, rev);
                    let mut b = Budget::unlimited();
                    assert!(cleared(&check, &mut b, &stop), "{d} {k} {rev}");
                    assert!(b.used() > 0);
                    assert!(!cleared(&check, &mut Budget::new(b.used() - 1), &stop));
                    let cancel = Stop::new();
                    cancel.set();
                    assert!(!cleared(&check, &mut Budget::unlimited(), &cancel));
                }
            }
        }
    }
}
