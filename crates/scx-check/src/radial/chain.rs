// Written for solidcorex. Apache-2.0.
//! Opposed departures on a rational strip whose boundary is piecewise polynomial.
//! The proof covers all one-sided derivatives, including the other side of a C0 knot.
use super::direction::{control, tangent};
use super::{Budget, Curve, Curve2, Edgewise, Extent2d, Ivl, Surface, Vec3};
use scx_nurbs_surface::ParamAxis::{U, V};
type X = Vec3<Ivl>;
fn i(t: f64) -> Ivl {
    Ivl::from(t)
}
fn v(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(i)
}
fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn opposed(t: X, n: X, b: X) -> bool {
    let dot = n.cross(t).dot(b.cross(t));
    dot.is_finite() && dot.hi < 0.
}
// At a common Bezier knot the first derivatives along the edge
// are the final and initial control steps (up to positive scales).
// The boundary and adjacent columns meet at a common pair of poles.
// Keep both sides, including crossed combinations, without carrying
// the whole of both cells into this one-point test.
fn joint(a: X, b: X, across: X, right: X) -> bool {
    opposed(hull(a, b), hull(a.cross(across), b.cross(across)), right)
}
pub(super) fn kept(w: &Edgewise<'_>, budget: &mut Budget) -> Option<()> {
    let Curve::Nurbs(c) = w.curve else {
        return None;
    };
    if w.legs.len() != 2
        || w.legs.iter().any(|l| l.stalled)
        || c.weights().is_some()
        || c.degree() > 32
        || c.degree() == 0
    {
        return None;
    }
    let g = w.legs.iter().position(|l| {
        matches!(l.pc,Curve2::Nurbs(q) if q.degree()==1&&q.weights().is_none()&&q.points().len()==2)
            && matches!(l.surface, Surface::Nurbs(_))
    })?;
    let (a, b) = (w.legs.get(g)?, w.legs.get(1 - g)?);
    let (Surface::Nurbs(n), Curve2::Nurbs(line), Curve2::Nurbs(q)) = (a.surface, a.pc, b.pc) else {
        return None;
    };
    let k = c.knots();
    let d = c.degree();
    let p = c.points();
    let rows = p.len();
    let h = n.domain();
    let (low, high) = (h.x_min(), h.x_max());
    if !std::ptr::eq(n.as_ref(), n.formula())
        || n.degree(V) == 0
        || !n.knot_vector(V).is_clamped()
        || n.period(V).is_some()
        || n.period(U).is_some()
        || w.lo < low
        || w.hi > high
        || line.knots() != [low, low, high, high]
        || n.degree(U) != d
        || n.knots(U) != k
        || !k.get(..=d)?.iter().all(|&x| x == low)
        || !k.get(rows..)?.iter().all(|&x| x == high)
        || !(rows - 1).is_multiple_of(d)
        || q.degree() != d
        || q.weights().is_some()
        || q.knots() != k
    {
        return None;
    }
    let y = line.points().first()?[1];
    if line.points() != [[low, y], [high, y]] {
        return None;
    }
    // At a clamped end of any positive transverse degree the
    // inward derivative is a positive multiple of the displacement
    // towards the adjacent control column. Unweighted nets have unit
    // weight exactly, so the covariance term vanishes.
    let last = n.points().ncols().checked_sub(1)?;
    let (col, next, sign) = if y == h.y_min() {
        (0, 1, 1.)
    } else if y == h.y_max() {
        (last, last.checked_sub(1)?, -1.)
    } else {
        return None;
    };
    if !n.points().column(col)?.eq(p) {
        return None;
    }
    let weighted = match (n.weights(), n.weighted_points()) {
        (Some(weight), Some(homogeneous))
            if homogeneous.column(col)?.eq(p) && weight.column(col)?.all(|&x| x == 1.) =>
        {
            Some((weight, homogeneous))
        }
        (None, None) => None,
        _ => return None,
    };
    let mut prev = None;
    for end in (d..rows).step_by(d) {
        let (lo, hi) = (*k.get(end)?, *k.get(end + 1)?);
        if !(lo < hi && k.get(end + 1..=end + d)?.iter().all(|&s| s == hi)) {
            return None;
        }
        if lo > w.hi || hi < w.lo {
            continue;
        }
        budget.charge(2).ok()?;
        let start = end - d;
        // C' is a positive combination of first differences. Positive rescaling preserves
        // the direction cone and therefore the sign of the outgoing dot product.
        let section = p.get(start..=end)?;
        let mut tangents = section.array_windows::<2>().map(|&[a, b]| tangent(a, b));
        let initial = tangents.next()??;
        let t = tangents.try_fold(initial, |u, next| Some(hull(u, next?)))?;
        let rail = section.iter().map(|&x| v(x)).reduce(hull)?;
        let mut first = None;
        let mut middle = None;
        let mut w_range: Option<Ivl> = None;
        for (offset, &point) in section.iter().enumerate() {
            let j = start + offset;
            let q = *n.points().get(j, next)?;
            let (wt, pos) = if let Some((weight, homogeneous)) = weighted {
                let wt = *weight.get(j, next)?;
                if !(wt > 0. && wt.is_finite()) {
                    return None;
                }
                (wt, control(q, *homogeneous.get(j, next)?, wt)?)
            } else {
                (1., v(q))
            };
            let x = pos - v(point);
            if j == start {
                first = Some(x);
            }
            w_range = Some(w_range.map_or_else(|| i(wt), |w| w.hull(i(wt))));
            middle = Some(middle.map_or(x, |v| hull(v, x)));
        }
        // In the transverse direction the weighted mean of middle controls minus the
        // unweighted boundary is the weighted mean of pairwise differences plus
        // Cov(weight,boundary)/mean(weight). Centre the latter at the span mid-box.
        let r = w_range?;
        let mean = r; // The sample and its mean independently lie in this range.
        let change = (rail - rail.map(|x| i(x.mid()))) * ((r - mean) / mean);
        let left = t.cross((middle? + change) * i(sign)) * a.sense;
        let uv = q.points().get(start..=end)?;
        let (x, y) = (
            uv.iter().map(|p| i(p[0])).reduce(Ivl::hull)?,
            uv.iter().map(|p| i(p[1])).reduce(Ivl::hull)?,
        );
        let range = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?;
        let right = b.surface.normal_over(range)? * b.sense;
        // Inside a span the edge derivative T is tangent to the
        // strip, hence left.T=0. Lagrange's identity gives
        // (left x T).(right x T) = (left.right)|T|^2. A strictly
        // negative dot also proves T nonzero via left=T x across.
        let direct = left.dot(right);
        if !(direct.is_finite() && direct.hi < 0. || opposed(t, left, right)) {
            return None;
        }
        if let Some((t0, a0, b0)) = prev
            && !opposed(hull(t0, t), hull(a0, left), hull(b0, right))
        {
            budget.charge(2).ok()?;
            let before = tangent(*p.get(start.checked_sub(1)?)?, *section.first()?)?;
            let after = initial;
            let across = first? * i(sign) * a.sense;
            if !joint(before, after, across, hull(b0, right)) {
                return None;
            }
        }
        prev = Some((t, left, right));
    }
    prev.map(|_| ())
}
#[cfg(test)]
mod endpoint_tests {
    use super::*;
    #[test]
    fn both_tangents_and_both_limits_must_be_separated() {
        let a = v([1., 0., 0.]);
        let across = v([0., 1., 0.]);
        let other = v([0., 0., -1.]);
        let b = v([1., 0.125, 0.]);
        assert!(joint(a, b, across, other));
        assert!(joint(b, a, -across, -other));
        // A reversal in either limit, a stalled end, an ambiguous
        // transverse step, or a zero crossing cannot be certified.
        for bad in [v([-1., 0., 0.]), v([0.; 3]), v([0., 1., 0.])] {
            assert!(!joint(a, bad, across, other));
            assert!(!joint(bad, a, across, other));
        }
        assert!(!joint(a, b, across, -other));
        assert!(!joint(a, b, across, hull(other, -other)));
        assert!(!joint(a, b, hull(across, -across), other));
    }
}
