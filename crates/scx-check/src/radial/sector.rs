// Written for solidcorex. Apache-2.0.
//! Cones of derivatives on polynomial ruled strips. Only the signs of
//! the departure tests matter. Positive scaling of either derivative,
//! normal or the space tangent cannot change a sign or relative margin.
use super::{Budget, Curve, Curve2, Edgewise, Extent2d, Ivl, Pair, Surface, Vec3};
use scx_nurbs_surface::ParamAxis::{U, V};
type X = Vec3<Ivl>;
fn hull(a: X, b: X) -> X {
    X::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn iv(x: f64) -> Ivl {
    Ivl::from(x)
}
fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
// Include both sides when a support endpoint is a knot.
fn active(k: &[f64], d: usize, a: f64, b: f64) -> Option<(usize, usize)> {
    let n = k.len().checked_sub(d + 1)?;
    if d == 0 || n <= d || !(*k.get(d)? <= a && a <= b && b <= *k.get(n)?) {
        return None;
    }
    let first = k.partition_point(|&x| x < a).saturating_sub(1).max(d);
    let last = k.partition_point(|&x| x <= b).checked_sub(1)?.min(n - 1);
    (first <= last).then_some((first - d, last))
}
// At an internal trim endpoint the edge jet on the other side
// must agree as well. A C0 knot can have a different tangent.
fn smooth_at(k: &[f64], d: usize, x: f64) -> bool {
    k.get(d) == Some(&x)
        || k.iter().rev().nth(d) == Some(&x)
        || k.partition_point(|&y| y <= x) - k.partition_point(|&y| y < x) < d
}
pub(super) fn kept(w: &Edgewise<'_>, pair: Pair, budget: &mut Budget) -> Option<()> {
    let Curve::Nurbs(c) = w.curve else {
        return None;
    };
    if w.legs.len() != 2
        || w.legs.iter().any(|l| l.stalled)
        || !w.kinks.is_empty()
        || c.weights().is_some()
        || c.degree() < 2
        || c.degree() > 16
        || c.knot_vector().is_periodic()
        || !c.knot_vector().is_clamped()
        || c.points().len() <= c.degree() + 1
        || !smooth_at(c.knots(), c.degree(), w.lo)
        || !smooth_at(c.knots(), c.degree(), w.hi)
    {
        return None;
    }
    let (a, b) = (w.legs.get(pair.a)?, w.legs.get(pair.b)?);
    let (wall, other) = if matches!(a.surface, Surface::Nurbs(_)) {
        (a, b)
    } else {
        (b, a)
    };
    let (Surface::Nurbs(s), Curve2::Nurbs(pc), Surface::Cylinder(_), Curve2::OnChart(_)) =
        (wall.surface, wall.pc, other.surface, other.pc)
    else {
        return None;
    };
    if pc.weights().is_some()
        || pc.knot_vector().is_periodic()
        || !pc.knot_vector().is_clamped()
        || pc.degree() == 0
        || pc.degree() > 16
        || !std::ptr::eq(s.as_ref(), s.formula())
        || s.weights().is_some()
        || [U, V]
            .iter()
            .any(|&axis| s.period(axis).is_some() || !s.knot_vector(axis).is_clamped())
    {
        return None;
    }
    let (line, rail, axis) = if s.degree(U) == 1 && s.points().nrows() == 2 {
        (U, V, 0)
    } else if s.degree(V) == 1 && s.points().ncols() == 2 {
        (V, U, 1)
    } else {
        return None;
    };
    let [_, low, high, _] = *s.knots(line) else {
        return None;
    };
    if high <= low || s.degree(rail) > 16 {
        return None;
    }
    let point = |i, j| {
        Some(vec(*if axis == 0 {
            s.points().get(i, j)?
        } else {
            s.points().get(j, i)?
        }))
    };
    let (i0, end) = active(c.knots(), c.degree(), w.lo, w.hi)?;
    let (mut positive, mut negative, mut opposed) = (true, true, true);
    for j in i0 + c.degree()..=end {
        let a = c.knots().get(j)?.max(w.lo);
        let b = c.knots().get(j + 1)?.min(w.hi);
        if a >= b {
            continue;
        }
        budget.charge(2).ok()?;
        let (p0, p1) = active(pc.knots(), pc.degree(), a, b)?;
        if p1 - p0 > 32 {
            return None;
        }
        let uv = pc.points().get(p0..=p1)?;
        let [x, y] = super::direction::uv_box(uv)?;
        let (u, v) = if axis == 0 { (x, y) } else { (y, x) };
        if !(low <= u.lo && u.hi <= high) {
            return None;
        }
        let (r0, r1) = active(s.knots(rail), s.degree(rail), v.lo, v.hi)?;
        if r1 - r0 > 32 {
            return None;
        }
        let f = (u - iv(low)) / (iv(high) - iv(low));
        // The derivative in the linear coordinate is a positive
        // multiple of the blend of the two rails' point differences.
        // The other derivative blends their *step differences* with
        // the SAME linear coordinate, in a positive combination.
        // A separate positive scale for each step bounds its
        // direction without assuming equal neighbouring span sizes.
        let across = |j| Some(point(1, j)? - point(0, j)?);
        let step = |j| {
            let a = point(0, j + 1)? - point(0, j)?;
            let b = point(1, j + 1)? - point(1, j)?;
            let p = a + (b - a) * f;
            let scale = p.map(Ivl::mid).length().recip();
            (scale > 0. && scale.is_finite()).then_some(p * iv(scale))
        };
        let du = (r0 + 1..=r1).try_fold(across(r0)?, |h, i| Some(hull(h, across(i)?)))?;
        let dv = (r0 + 1..r1).try_fold(step(r0)?, |h, i| Some(hull(h, step(i)?)))?;
        let n = if axis == 0 {
            du.cross(dv)
        } else {
            dv.cross(du)
        };
        let p = other.pc.enclose_boxed_over(a, b);
        let rect = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
        let m = other
            .surface
            .normal_over(super::one_period(other.surface, rect))?;
        let t = super::direction::tangents(c.points().get(j - c.degree()..=j)?)?;
        let (s, c, limit) =
            super::across::oriented_parts(t, n, m, [wall.sense, other.sense], pair.spread)?;
        opposed &= c.hi < 0.;
        positive &= s.lo > limit;
        negative &= s.hi < -limit;
        if !(opposed || positive || negative) {
            return None;
        }
    }
    (w.lo < w.hi).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn both_limits_of_the_derivative_are_required_at_a_knot() {
        let k = [0., 0., 0., 0., 0.25, 0.25, 0.25, 0.75, 0.75, 1., 1., 1., 1.];
        assert!(!smooth_at(&k, 3, 0.25));
        assert!(smooth_at(&k, 3, 0.75));
        assert!(smooth_at(&k, 3, 0.));
        assert!(smooth_at(&k, 3, 1.));
        assert_eq!(active(&k, 3, 0.25, 0.25), Some((0, 6)));
        assert_eq!(active(&k, 3, 0.25, 0.75), Some((0, 8)));
        assert_eq!(
            active(&k, 3, 0.25_f64.next_up(), 0.75_f64.next_down()),
            Some((3, 6))
        );
        assert_eq!(active(&k, 3, 0., 1_f64.next_up()), None);
        assert_eq!(active(&k, 3, 0.75, 0.25), None);
    }
    #[test]
    fn singular_or_reversed_tangents_cannot_be_separated() {
        let a = vec([0., 0., 1.]);
        let b = vec([0., 1., 0.]);
        let t = vec([1., 0., 0.]);
        let separated = |t, n| {
            let Some((s, c, m)) = super::super::across::oriented_parts(t, n, b, [iv(1.); 2], 0.1)
            else {
                return false;
            };
            c.hi < 0. || s.lo > m || s.hi < -m
        };
        assert!(separated(t, a));
        assert!(!separated(hull(t, -t), a));
        assert!(!separated(t, hull(a, -a)));
        assert!(!separated(t, b));
        assert!(!separated(t, vec([0., 1., 0.01])));
    }
}
