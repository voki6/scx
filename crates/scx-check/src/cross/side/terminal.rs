// Written for solidcorex. Apache-2.0.
//! An end region on a monotone NURBS trim.
//! Only values before a certified fence can reach the strip. A second
//! enclosure covers all those values, including any off-domain continuation.
use super::{Budget, Curve2, Extent2d, Ivl, Strip, Surface, Vec3};
use scx_curve::Curve;
use scx_nurbs::Approach;
fn close(
    s: &Surface,
    pc: &Curve2,
    edge: &Curve,
    a: f64,
    b: f64,
    limit: f64,
    budget: &mut Budget,
) -> Option<()> {
    if a >= b || !a.is_finite() || !b.is_finite() {
        return None;
    }
    budget.charge(1).ok()?;
    let uv = pc.enclose_over(a, b);
    let cell = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
    let w = s.box_over(cell)?;
    let (l, h) = (w.min(), w.max());
    let p = edge.enclose_over(a, b);
    let delta = Vec3::new(
        p.x - Ivl::new(l.x, h.x),
        p.y - Ivl::new(l.y, h.y),
        p.z - Ivl::new(l.z, h.z),
    );
    (delta.norm().hi < limit).then_some(())
}
pub(super) fn under(
    s: &Surface,
    pc: &Curve2,
    edge: &Curve,
    (a, b): (f64, f64),
    strip: Strip,
    limit: f64,
    budget: &mut Budget,
) -> Option<()> {
    let Curve2::Nurbs(p) = pc else { return None };
    if p.weights().is_some() || p.degree() == 0 || !(a < b && limit > 0. && limit.is_finite()) {
        return None;
    }
    let (l, h) = (p.domain().min(), p.domain().max());
    if b <= l || a >= h {
        return None;
    }
    p.knot_vector().check_continuous().ok()?;
    let axis = [strip.at.x_interval(), strip.at.y_interval()];
    for j in 0..2 {
        if (*strip.periods.get(j)?).is_some() {
            continue;
        }
        let q = p.points();
        let rise = (*q.first()?.get(j)?) < (*q.last()?.get(j)?);
        let between = |x: f64, y: f64| if rise { x <= y } else { x >= y };
        if !q
            .array_windows::<2>()
            .all(|[a, b]| a.get(j).zip(b.get(j)).is_some_and(|(&x, &y)| between(x, y)))
        {
            continue;
        }
        let on = *axis.get(j)?;
        let at_start =
            (on.mid() - (*q.first()?.get(j)?)).abs() < (on.mid() - (*q.last()?.get(j)?)).abs();
        let t = if at_start { a } else { b };
        let velocity = edge.jet::<1>(t, Approach::Above).d[0].length();
        // The velocity is used only to propose the cut. The proof
        // below encloses both subintervals, irrespective of this choice.
        let dt = if velocity.is_finite() && velocity > 0. {
            limit / (32. * velocity)
        } else {
            (b - a) * f64::EPSILON.sqrt()
        };
        let fence = if at_start { a + dt } else { b - dt };
        if !(a < fence && fence < b) {
            continue;
        }
        let high = rise == at_start;
        let leaves = |x: Ivl| {
            x.is_finite()
                && if high {
                    x.lo > on.max()
                } else {
                    x.hi < on.min()
                }
        };
        let select = |v: scx_num::vector2d::Point2<Ivl>| if j == 0 { v.x } else { v.y };
        let (u, v) = if at_start { (fence, b) } else { (a, fence) };
        budget.charge(1).ok()?;
        if (u < l && !leaves(select(pc.enclose_over(u, l.min(v)))))
            || (v > h && !leaves(select(pc.enclose_over(h.max(u), v))))
        {
            continue;
        }
        if u <= h && v >= l {
            let edge_of_piece = if at_start { u.max(l) } else { v.min(h) };
            if !leaves(select(pc.point_over(Ivl::from(edge_of_piece)))) {
                continue;
            }
        }
        let (lo, hi) = if at_start { (a, fence) } else { (fence, b) };
        if close(s, pc, edge, lo, hi, limit, budget).is_some() {
            return Some(());
        }
    }
    None
}

// Positive non-rational basis functions form a partition of unity
// inside the knot domain. Outside, evaluate the actual continuation.
pub(super) fn cover(pc: &Curve2, a: f64, b: f64) -> Option<scx_num::vector2d::Point2<Ivl>> {
    let Curve2::Nurbs(p) = pc else { return None };
    let d = p.domain();
    if !(a < b && a < d.max() && b > d.min()) || p.weights().is_some() {
        return None;
    }
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for q in p.points() {
        for j in 0..2 {
            if !(*q.get(j)?).is_finite() {
                return None;
            }
            *lo.get_mut(j)? = (*lo.get(j)?).min(*q.get(j)?);
            *hi.get_mut(j)? = (*hi.get(j)?).max(*q.get(j)?);
        }
    }
    let mut x = Ivl::new(lo[0], hi[0]);
    let mut y = Ivl::new(lo[1], hi[1]);
    for (l, r) in [(a, d.min()), (d.max(), b)] {
        if l < r {
            let q = pc.enclose_over(l, r);
            x = x.hull(q.x);
            y = y.hull(q.y);
        }
    }
    Some(scx_num::vector2d::Point2::new(x, y))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;
    #[test]
    fn a_remote_return_or_a_bad_end_never_certifies() {
        let k = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let n = Net::new(
            2,
            2,
            vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]],
        )
        .unwrap();
        let w = Surface::Nurbs(Arc::new(NurbsSurface::new(k.clone(), k, n, None).unwrap()));
        let line = |margin| {
            Curve::Line(scx_curve::Line::new(Point3::new(0., 0., margin), Vec3::X).unwrap())
        };
        let trim = |inner| {
            Curve2::Nurbs(Arc::new(
                NurbsCurve::new(
                    KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                    vec![[0., 0.], [inner, 0.], [1., 0.]],
                    None,
                )
                .unwrap(),
            ))
        };
        for (lo, hi) in [(0., 1e-10), (1. - 1e-10, 1.)] {
            let strip = Strip {
                at: Extent2d::from_bounds(lo, 0., hi, 1.).unwrap(),
                periods: [None, None],
            };
            let test = |p: &Curve2, c: &Curve, s: Strip, b: &mut Budget| {
                under(&w, p, c, (0., 1.), s, 1e-5, b).is_some()
            };
            let p = trim(0.5);
            assert!(test(&p, &line(0.), strip, &mut Budget::unlimited()));
            assert!(!test(&p, &line(2e-5), strip, &mut Budget::unlimited()));
            assert!(!test(&p, &line(0.), strip, &mut Budget::new(0)));
            assert!(!test(
                &p,
                &line(0.),
                Strip {
                    periods: [Some(1.), None],
                    ..strip
                },
                &mut Budget::unlimited()
            ));
            let crossing = trim(if lo == 0. { -2. } else { 3. });
            assert!(!test(&crossing, &line(0.), strip, &mut Budget::unlimited()));
        }
    }
}
