// Written for solidcorex. Apache-2.0.
//! A straight trim following a parameter line in a spline chart.
//! Compare the two homogeneous descriptions on their common knot partition.
use super::{Curve, Curve2, D, Encl, I, N, NurbsSurface, Surface, U, V, basis, eligible, ii};
use scx_brep::{EdgeShape, Use, UseGeom};
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Vec3,
};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::ParamAxis;

/// Keep an ordinary walk in reserve, and spend at most a sixteenth
/// of the remaining budget. Pay also for inconclusive spans.
pub(in crate::gaps) fn upper(
    u: Use<'_>,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let UseGeom::Pcurve {
        curve: Curve2::Line(pc),
        interval: uv,
    } = u.geom()
    else {
        return None;
    };
    let EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        interval,
    } = u.edge().shape()
    else {
        return None;
    };
    let Surface::Nurbs(w) = u.face().surface() else {
        return None;
    };
    if interval != uv {
        return None;
    }
    trial(
        w,
        c,
        pc,
        (interval.min(), interval.max()),
        limit,
        budget,
        stop,
    )
}

fn trial(
    w: &NurbsSurface<3>,
    c: &NurbsCurve<3>,
    pc: &scx_curve::Line2,
    over: (f64, f64),
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let left = budget.remaining();
    // Reserve the ordinary piece count of the surface gap search.
    // It is a reserve, not a bound on all possible adaptive walks.
    let grant = (left / 16)
        .min(left.saturating_sub(1 << 15))
        .min(super::super::LIFT_WORK);
    if grant == 0 {
        return None;
    }
    // Ordinary whole-row checks already cover matching weights without
    // subdivision. A cheap first-column comparison decides only whether
    // to leave the question to them. It never certifies a gap.
    stop.check().ok()?;
    let run = if pc.direction().x == 1. { U } else { V };
    if over == c.knot_vector().ends()
        && over == w.knot_vector(run).ends()
        && w.degree(run) == c.degree()
        && w.knots(run).len() == c.knots().len()
        && weight(c, 0)?
            == match w.weights() {
                Some(z) => *z.get(0, 0)?,
                None => 1.,
            }
    {
        return None;
    }
    let mut trial = Budget::new(grant);
    let answer = verify(w, c, pc, over, limit, &mut trial, stop);
    budget.charge(trial.used()).ok()?;
    stop.check().ok()?;
    answer
}

struct Row<'a> {
    w: &'a NurbsSurface<3>,
    fixed: ParamAxis,
    value: f64,
    c: &'a NurbsCurve<3>,
}
impl Row<'_> {
    fn index(&self, fixed: usize, run: usize) -> (usize, usize) {
        if self.fixed == U {
            (fixed, run)
        } else {
            (run, fixed)
        }
    }
    // Local knot equality is enough for all nonzero basis functions
    // on one span. This avoids comparing whole vectors on clipped uses.
    fn aligned(&self, i: usize, j: usize) -> Option<()> {
        let run = self.fixed.opposite();
        let d = self.c.degree();
        if self.w.degree(run) != d
            || self.w.knots(run).get(i.checked_sub(d)?..=i + d + 1)?
                != self.c.knots().get(j.checked_sub(d)?..=j + d + 1)?
        {
            return None;
        }
        Some(())
    }
    fn identical(&self, i: usize, j: usize) -> Option<()> {
        let Self { w, c, fixed, value } = *self;
        self.aligned(i, j)?;
        let k = w.knot_vector(fixed);
        let (a, b) = k.ends();
        let line = if !k.is_clamped() || w.period(fixed).is_some() {
            return None;
        } else if value == a {
            0
        } else if value == b {
            w.knots(fixed).len().checked_sub(w.degree(fixed) + 2)?
        } else {
            return None;
        };
        let hp = w.weighted_points().unwrap_or_else(|| w.points());
        let hc = c.weighted_points().unwrap_or_else(|| c.points());
        for l in 0..=c.degree() {
            let (r, s) = self.index(line, i - l);
            let edge = j - l;
            let wt = match w.weights() {
                Some(w) => *w.get(r, s)?,
                None => 1.,
            };
            if w.points().get(r, s)? != c.points().get(edge)?
                || hp.get(r, s)? != hc.get(edge)?
                || wt <= 0.
                || wt != weight(c, edge)?
            {
                return None;
            }
        }
        Some(())
    }
    /// Constant weights along each active row leave a single positive
    /// denominator. The residual is a convex combination of the individual
    /// column differences. Test every active column in both representations.
    fn columns(&self, i: usize, j: usize, span: usize, blend: &[[I; N]; N]) -> Option<f64> {
        self.aligned(i, j)?;
        let Self { w, c, fixed, .. } = *self;
        let wc = weight(c, j)?;
        if wc <= 0. {
            return None;
        }
        let d = w.degree(fixed);
        let hp = w.weighted_points().unwrap_or_else(|| w.points());
        let mut max = 0_f64;
        for l in 0..=c.degree() {
            if weight(c, j - l)? != wc {
                return None;
            }
            let p = *c.points().get(j - l)?;
            let q = if let Some(ctrl) = c.weighted_points() {
                let h = ctrl.get(j - l)?;
                [
                    ii(p[0]).hull(ii(h[0]) / ii(wc)),
                    ii(p[1]).hull(ii(h[1]) / ii(wc)),
                    ii(p[2]).hull(ii(h[2]) / ii(wc)),
                ]
            } else {
                p.map(ii)
            };
            let mut r = [ii(0.); 3];
            let mut denom = ii(0.);
            for (x, base) in blend.iter().take(d + 1).enumerate() {
                let t = span + x - d;
                let (a, b) = self.index(t, i - l);
                let mut wt = 1.;
                if let Some(net) = w.weights() {
                    let (u, v) = self.index(t, i);
                    wt = *net.get(u, v)?;
                    if wt <= 0. || *net.get(a, b)? != wt {
                        return None;
                    }
                }
                let f = base[0];
                denom = denom + f * ii(wt);
                let pos = w.points().get(a, b)?;
                let h = hp.get(a, b)?;
                for (((r, x), h), q) in r.iter_mut().zip(pos).zip(h).zip(q) {
                    let delta = (ii(*h) - ii(wt) * q).hull(ii(wt) * (ii(*x) - q));
                    *r = *r + f * delta;
                }
            }
            if !denom.is_finite() || denom.lo <= 0. {
                return None;
            }
            let bound = Vec3::from_array(r).norm() / denom;
            if !bound.is_finite() {
                return None;
            }
            max = max.max(bound.hi);
        }
        Some(max)
    }
}
fn weight(c: &NurbsCurve<3>, i: usize) -> Option<f64> {
    Some(match c.weights() {
        Some(v) => *v.get(i)?,
        None => 1.,
    })
}
fn verify(
    w: &NurbsSurface<3>,
    c: &NurbsCurve<3>,
    pc: &scx_curve::Line2,
    (mut a, end): (f64, f64),
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    if !std::ptr::eq(w, w.formula())
        || !limit.is_finite()
        || limit <= 0.
        || c.knot_vector().is_periodic()
    {
        return None;
    }
    let p = pc.origin();
    let t = pc.direction();
    let (fixed, run, value) = match (t.x, t.y) {
        (1., 0.) if p.x == 0. => (V, U, p.y),
        (0., 1.) if p.y == 0. => (U, V, p.x),
        _ => return None,
    };
    let (lo, hi) = w.knot_vector(run).ends();
    if !(a < end
        && a >= c.domain().min()
        && end <= c.domain().max()
        && a >= lo
        && end <= hi
        && w.period_meets_knots(run))
    {
        return None;
    }
    let seam = w.period(run).is_some() && (a == lo || end == hi);
    if seam {
        let pts = c.points();
        let h = c.weighted_points().unwrap_or(pts);
        if w.steps_at_cut(run)
            || c.knot_vector().ends() != (lo, hi)
            || !c.knot_vector().is_clamped()
            || pts.first() != pts.last()
            || h.first() != h.last()
            || c.weights().is_some_and(|q| q.first() != q.last())
        {
            return None;
        }
    }
    let row = Row { w, fixed, value, c };
    let k = w.knots(run);
    let mut max = 0_f64;
    let mut cached = None;
    while a < end {
        stop.check().ok()?;
        if budget.remaining() == 0 {
            return None;
        }
        budget.charge(1).ok()?;
        let i = k.partition_point(|&x| x <= a).checked_sub(1)?;
        let j = c.knots().partition_point(|&x| x <= a).checked_sub(1)?;
        let b = end.min(*k.get(i + 1)?).min(*c.knots().get(j + 1)?);
        if b <= a {
            return None;
        }
        if row.identical(i, j).is_some() {
            a = b;
            continue;
        }
        if seam || !eligible(w) || !(1..=D).contains(&c.degree()) {
            return None;
        }
        let (span, blend) = if let Some(x) = cached {
            x
        } else {
            let span = super::conic::cell(w, fixed, ii(value))?;
            let blend = basis(w.knots(fixed), span, value, w.degree(fixed))?;
            cached = Some((span, blend));
            (span, blend)
        };
        let bound = if let Some(z) = row.columns(i, j, span, &blend) {
            z
        } else {
            row.compare(i, j, span, &blend, a, b)?
        };
        if !bound.is_finite() || bound > limit {
            return None;
        }
        max = max.max(bound);
        a = b;
    }
    Some(max)
}
impl Row<'_> {
    /// Multiply out the two homogeneous B-splines before subtracting.
    /// Both use the same normalized local parameter over this subspan.
    fn compare(
        &self,
        i: usize,
        j: usize,
        span: usize,
        blend: &[[I; N]; N],
        a: f64,
        b: f64,
    ) -> Option<f64> {
        let Self { w, c, fixed, .. } = *self;
        let m = a.midpoint(b);
        let r = ii((I::new(a, b) - ii(m)).mag());
        let origin = *c.points().get(j)?;
        let control = |p: [f64; 3], h: [f64; 3], wt: I| {
            let mut v = [wt; 4];
            for (((x, h), p), o) in v.iter_mut().zip(h).zip(p).zip(origin) {
                *x = (ii(h) - wt * ii(o)).hull(wt * (ii(p) - ii(o)));
            }
            v
        };
        let eval = |knots: &[f64], i: usize, d: usize, base: &dyn Fn(usize) -> Option<[I; 4]>| {
            let f = basis(knots, i, m, d)?;
            let mut coeff = [[ii(0.); N]; 4];
            for (l, active) in f.iter().take(d + 1).enumerate() {
                let v = base(i + l - d)?;
                let mut power = ii(1.);
                for (t, x) in active.iter().take(d + 1).enumerate() {
                    let z = power * *x;
                    for (poly, q) in coeff.iter_mut().zip(v) {
                        let slot = poly.get_mut(t)?;
                        *slot = *slot + q * z;
                    }
                    power = power * r;
                }
            }
            Some(coeff.map(Encl::coeff))
        };
        let run = fixed.opposite();
        let s = eval(w.knots(run), i, w.degree(run), &|at| {
            let mut section = [ii(0.); 4];
            for (t, h) in blend.iter().take(w.degree(fixed) + 1).enumerate() {
                let (r, s) = self.index(span + t - w.degree(fixed), at);
                let v = control(
                    *w.points().get(r, s)?,
                    *w.weighted_points()
                        .unwrap_or_else(|| w.points())
                        .get(r, s)?,
                    ii(match w.weights() {
                        Some(z) => *z.get(r, s)?,
                        None => 1.,
                    }),
                );
                for (a, b) in section.iter_mut().zip(v) {
                    *a = *a + b * h[0];
                }
            }
            Some(section)
        })?;
        let h = eval(c.knots(), j, c.degree(), &|at| {
            Some(control(
                *c.points().get(at)?,
                *c.weighted_points().unwrap_or_else(|| c.points()).get(at)?,
                ii(weight(c, at)?),
            ))
        })?;
        let (sd, hd) = (s[3].range(), h[3].range());
        if !(sd.lo > 0. && hd.lo > 0. && sd.is_finite() && hd.is_finite()) {
            return None;
        }
        let delta = |x: Encl, y: Encl| (x * h[3] - y * s[3]).range();
        let diff = Vec3::new(delta(s[0], h[0]), delta(s[1], h[1]), delta(s[2], h[2]));
        Some((diff.norm() / sd / hd).hi)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    #[test]
    fn a_uniform_change_of_weight_gets_a_trial_only_out_of_spare_work() {
        let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let grid = Net::new(
            2,
            3,
            [0., 1.]
                .into_iter()
                .flat_map(|x| [[x, 0., 0.], [x, 1., 0.], [x, 2., 0.]])
                .collect(),
        )
        .unwrap();
        let n = NurbsSurface::new(u, v.clone(), grid, None).unwrap();
        let line = scx_curve::Line2::new(Point2::new(0.5, 0.), Vec2::new(0., 1.)).unwrap();
        let s = Stop::new();
        let ask = |weight, lift, work| {
            let c = NurbsCurve::new(
                v.clone(),
                vec![[0.5, 0., 0.], [0.5, 1., lift], [0.5, 2., 0.]],
                Some(vec![weight; 3]),
            )
            .unwrap();
            let mut b = Budget::new(work);
            let accepted = trial(&n, &c, &line, (0., 1.), 1e-8, &mut b, &s).is_some();
            (accepted, b.used())
        };
        let spare = 1 << 15;
        assert_eq!(ask(1., 0., u64::MAX), (false, 0));
        assert_eq!(ask(2., 0., spare), (false, 0));
        assert_eq!(ask(2., 0., spare + 1), (false, 1));
        assert_eq!(ask(2., 0., spare + 2), (true, 2));
        assert_eq!(ask(2., 0.1, spare + 2), (false, 1));
        s.set();
        assert_eq!(ask(2., 0., spare + 2), (false, 0));
    }
    #[test]
    fn degree_elevation_does_not_hide_an_interior_perturbation() {
        let k = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let q = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let line = scx_curve::Line2::new(Point2::new(0.5, 0.), Vec2::new(0., 1.)).unwrap();
        let p = Net::new(
            2,
            2,
            vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]],
        )
        .unwrap();
        let w = NurbsSurface::new(k.clone(), k, p, None).unwrap();
        let test = |lift, wt, b: &mut Budget, s: &Stop| {
            let c = NurbsCurve::new(
                q.clone(),
                vec![[0.5, 0., 0.], [0.5, 0.5, lift], [0.5, 1., 0.]],
                Some(vec![1., wt, 1.]),
            )
            .unwrap();
            verify(&w, &c, &line, (0., 1.), 1e-8, b, s)
        };
        let s = Stop::new();
        assert!(test(0., 1., &mut Budget::unlimited(), &s).is_some());
        assert!(test(3e-8, 1., &mut Budget::unlimited(), &s).is_none());
        assert!(test(0., 1.001, &mut Budget::unlimited(), &s).is_none());
        assert!(test(0., 1., &mut Budget::new(0), &s).is_none());
        s.set();
        assert!(test(0., 1., &mut Budget::unlimited(), &s).is_none());
    }
    #[test]
    fn exact_clamped_row_needs_active_positions_weights_and_budget() {
        let u = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let grid = Net::new(
            3,
            2,
            vec![
                [0., 0., 0.],
                [0., 1., 0.],
                [0.5, 0., 0.],
                [0.5, 1., 0.],
                [1., 0., 0.],
                [1., 1., 0.],
            ],
        )
        .unwrap();
        let weights = Net::new(3, 2, vec![1., 1., 2., 2., 1., 1.]).unwrap();
        let w = NurbsSurface::new(u.clone(), v, grid, Some(weights)).unwrap();
        let zero = scx_curve::Line2::new(Point2::new(0., 0.), Vec2::new(1., 0.)).unwrap();
        let check = |z, wt, lo, hi, cost, stop: &Stop| {
            let c = NurbsCurve::new(
                u.clone(),
                vec![[0., 0., 0.], [0.5, 0., 0.], [1., 0., z]],
                Some(vec![1., wt, 1.]),
            )
            .unwrap();
            let mut work = Budget::new(cost);
            let q = verify(&w, &c, &zero, (lo, hi), 1e-10, &mut work, stop);
            (q, work.used())
        };
        let s = Stop::new();
        assert_eq!(check(0., 2., 0.25, 0.75, 2, &s), (Some(0.), 2));
        assert_eq!(check(0.1, 2., 0.25, 0.5, 1, &s), (Some(0.), 1));
        assert!(check(0.1, 2., 0.25, 0.75, 2, &s).0.is_none());
        assert!(check(0., 2.01, 0.25, 0.75, 2, &s).0.is_none());
        assert!(check(0., 2., 0.25, 0.75, 1, &s).0.is_none());
        s.set();
        assert!(check(0., 2., 0.25, 0.75, 2, &s).0.is_none());
    }
    #[test]
    fn exact_boundary_is_independent_of_polynomial_expansion_order() {
        for p in (D + 1)..=scx_nurbs::MAX_DEGREE {
            let axis = |p: usize| {
                let mut k = vec![0.; p + 1];
                k.extend(std::iter::repeat_n(0.5, p));
                k.extend(std::iter::repeat_n(1., p + 1));
                KnotVector::new(p, k).unwrap()
            };
            let u = axis(p);
            let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
            let n = 2 * p + 1;
            let controls = (0..n)
                .map(|i| [i as f64, 0., (i % 5) as f64])
                .collect::<Vec<_>>();
            let weights = (0..n).map(|i| 1. + (i % 4) as f64 / 8.).collect::<Vec<_>>();
            let net = Net::new(
                n,
                2,
                controls
                    .iter()
                    .flat_map(|&[x, y, z]| [[x, y, z], [x, 1., z]])
                    .collect(),
            )
            .unwrap();
            let wt = Net::new(n, 2, weights.iter().flat_map(|&x| [x, x]).collect()).unwrap();
            let s = NurbsSurface::new(u.clone(), v, net, Some(wt)).unwrap();
            let line = scx_curve::Line2::new(Point2::new(0., 0.), Vec2::new(1., 0.)).unwrap();
            let stop = Stop::new();
            let ask = |dz: f64, dw: f64, end: f64, cost: u64| {
                let mut q = controls.clone();
                let mut w = weights.clone();
                q[p + 1][2] += dz;
                w[p + 1] += dw;
                let c = NurbsCurve::new(u.clone(), q, Some(w)).unwrap();
                verify(
                    &s,
                    &c,
                    &line,
                    (0.2, end),
                    1e-8,
                    &mut Budget::new(cost),
                    &stop,
                )
            };
            assert_eq!(ask(0., 0., 0.9, 2), Some(0.));
            assert_eq!(ask(0.1, 0., 0.49, 1), Some(0.));
            assert_eq!(ask(0.1, 0., 0.9, 2), None);
            assert_eq!(ask(0., 0.01, 0.9, 2), None);
            assert_eq!(ask(0., 0., 0.9, 1), None);
            stop.set();
            assert_eq!(ask(0., 0., 0.9, 2), None);
        }
    }
    #[test]
    fn both_limits_of_a_periodic_row_must_be_identical() {
        let u = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let grid = Net::new(
            3,
            2,
            vec![
                [0., 0., 0.],
                [0., 1., 0.],
                [0.5, 0., 0.],
                [0.5, 1., 0.],
                [0., 0., 0.],
                [0., 1., 0.],
            ],
        )
        .unwrap();
        let w = NurbsSurface::new(u.clone(), v, grid, None)
            .unwrap()
            .with_period(U)
            .unwrap();
        let line = scx_curve::Line2::new(Point2::new(0., 0.), Vec2::new(1., 0.)).unwrap();
        let s = Stop::new();
        let check = |z, span| {
            let c = NurbsCurve::new(
                u.clone(),
                vec![[0., 0., 0.], [0.5, 0., 0.], [0., 0., z]],
                None,
            )
            .unwrap();
            verify(&w, &c, &line, span, 1e-10, &mut Budget::new(2), &s)
        };
        assert_eq!(check(0., (0., 0.5)), Some(0.));
        assert_eq!(check(0., (0.5, 1.)), Some(0.));
        assert_eq!(check(0., (0., 1.)), Some(0.));
        assert!(check(1e-13, (0., 0.5)).is_none());
        assert!(check(0., (0., 1.01)).is_none());
    }
}
#[cfg(test)]
mod column_tests {
    use super::*;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    #[test]
    fn a_mismatch_in_one_active_column_is_not_averaged_away() {
        for degree in 1..=D {
            let len = degree + 3;
            let v = KnotVector::new(
                degree,
                [vec![0.; degree + 1], vec![0.1, 0.7], vec![1.; degree + 1]].concat(),
            )
            .unwrap();
            let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
            for swapped in [false, true] {
                for rational in [false, true] {
                    let pc = if swapped {
                        scx_curve::Line2::new(Point2::new(0., 0.5), Vec2::new(1., 0.))
                    } else {
                        scx_curve::Line2::new(Point2::new(0.5, 0.), Vec2::new(0., 1.))
                    }
                    .unwrap();
                    let test = |move_mid: bool, weight: f64, budget: &mut Budget, stop: &Stop| {
                        let pts = (0..2 * len)
                            .map(|j| [(j / len) as f64, (j % len) as f64, 0.])
                            .collect();
                        let mut weights = [vec![1.; len], vec![3.; len]].concat();
                        weights[len + 1] = weight;
                        let surface = NurbsSurface::new(
                            u.clone(),
                            v.clone(),
                            Net::new(2, len, pts).unwrap(),
                            Some(Net::new(2, len, weights).unwrap()),
                        )
                        .unwrap();
                        let s = if swapped { surface.swapped() } else { surface };
                        let points = (0..len)
                            .map(|j| [0.75, j as f64, if move_mid && j == 1 { 0.25 } else { 0. }])
                            .collect();
                        let c =
                            NurbsCurve::new(v.clone(), points, rational.then(|| vec![0.83; len]))
                                .unwrap();
                        verify(&s, &c, &pc, (0.025, 0.9), 1e-7, budget, stop)
                    };
                    let stop = Stop::new();
                    let mut work = Budget::unlimited();
                    assert!(test(false, 3., &mut work, &stop).is_some());
                    assert_eq!(work.used(), 3);
                    assert!(test(false, 3., &mut Budget::new(2), &stop).is_none());
                    assert!(test(true, 3., &mut Budget::unlimited(), &stop).is_none());
                    assert!(test(false, 4., &mut Budget::unlimited(), &stop).is_none());
                    stop.set();
                    assert!(test(false, 3., &mut Budget::unlimited(), &stop).is_none());
                }
            }
        }
    }
}
