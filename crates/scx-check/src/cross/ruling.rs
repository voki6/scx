// Written for solidcorex. Apache-2.0.
//! A planar shared trim can separate a cylindrical round from a
//! spline corner, even at a pole where the spline collapses.

use scx_brep::{EdgeId, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl,
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;

// The scan and the general intersector spend one pair share. A miss
// still pays for every visited span, hull and gap subdivision. The
// optional proof alone cannot distinguish a miss from a refused tick.
pub(super) fn scan(
    budget: &mut Budget,
    stop: &Stop,
    proof: impl FnOnce(&mut Budget) -> Option<()>,
) -> Result<bool, super::Halt> {
    let found = proof(budget).is_some();
    stop.check().map_err(|_| super::Halt::Cancelled)?;
    if budget.used() > budget.limit() {
        return Err(super::Halt::Exhausted);
    }
    Ok(found)
}

/// Bound travel along a generator. For plane normal n and ruling
/// direction z the absolute rate per unit length is
/// |n.z| / (|n| |z|). A parallel ruling proves nothing.
fn travel(n: Vec3, z: Vec3, past: f64, reach: f64) -> Option<f64> {
    let n = n.map(Ivl::from);
    let z = z.map(Ivl::from);
    let dot = z.dot(n);
    let speed = dot.lo.max(-dot.hi);
    if !speed.is_finite() || speed <= 0. || !past.is_finite() || !reach.is_finite() {
        return None;
    }
    let along = (Ivl::from(past) + Ivl::from(reach)) * n.norm() * z.norm() / Ivl::from(speed);
    along.hi.is_finite().then_some(along.hi)
}

/// Along a parameter line of a blend with strictly monotone signed
/// height, a height change of h takes at most h |n| sup |S'| / inf
/// |n.S'| of arc length. Either parameter direction suffices. Require
/// continuity in that direction, and stay inside the exact placed net.
fn along_blend(
    s: &Surface,
    wall: Face<'_>,
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Ivl> {
    use scx_nurbs_surface::ParamAxis;
    let Surface::Nurbs(net) = s else { return None };
    let uv = wall.uv_box()?;
    let domain = net.domain();
    if !(domain.min().x <= uv.min().x
        && uv.max().x <= domain.max().x
        && domain.min().y <= uv.min().y
        && uv.max().y <= domain.max().y)
    {
        return None;
    }
    // Reserve the knot rectangles before the enclosure allocates its
    // work list. The stopping predicate runs on each rectangle.
    let spans = |axis, a: f64, b: f64| {
        let mut count = 1u64;
        for (t, _) in net.knot_vector(axis).breakpoints_from(a) {
            stop.check().ok()?;
            if t >= b {
                break;
            }
            if t > a {
                count = count.checked_add(1)?;
            }
        }
        Some(count)
    };
    let us = spans(ParamAxis::U, uv.x_min(), uv.x_max())?;
    let vs = spans(ParamAxis::V, uv.y_min(), uv.y_max())?;
    budget.charge(us.checked_mul(vs)?).ok()?;
    let jet = s.jet1_over_unless(uv, |_| stop.is_set())?;
    let normal = n.map(Ivl::from);
    let mut best = f64::INFINITY;
    for (axis, derivative) in [(ParamAxis::U, jet.su), (ParamAxis::V, jet.sv)] {
        let d = derivative.dot(normal);
        let speed = derivative.norm().hi;
        let rate = d.lo.max(-d.hi);
        if d.is_finite()
            && rate > 0.
            && speed.is_finite()
            && net.knot_vector(axis).check_continuous().is_ok()
        {
            best = best.min((Ivl::from(speed) * n.map(Ivl::from).norm() / Ivl::from(rate)).hi);
        }
    }
    best.is_finite().then(|| Ivl::from(best))
}

/// A cylinder or an exact blend net and a spline patch meeting
/// along a planar trim. Follow a ruling or a monotone parameter
/// line from a common point towards the spline side. In that
/// direction signed height increases strictly. The finite face
/// must end by its greatest boundary height. The first exit may
/// be through a side edge instead of the shared trim.
pub(super) fn near_trim(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let &[id] = shared else { return None };
    let (wall, patch, net) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(_) | Surface::Procedural(_), Surface::Nurbs(n)) => (a, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(_) | Surface::Procedural(_)) => (b, a, n),
        _ => return None,
    };
    let placed;
    let surface = match wall.surface() {
        Surface::Cylinder(_) => wall.surface(),
        Surface::Procedural(p) => {
            placed = Surface::Nurbs(p.exact_shared_net()?.clone());
            &placed
        }
        _ => return None,
    };
    let edge = wall.uses().find(|u| u.edge().id() == id)?.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let Curve::Nurbs(trim) = curve else {
        return None;
    };
    if edge.fins().len() != 2 {
        return None;
    }
    let mut step = || {
        stop.check().ok()?;
        budget.charge(1).ok()
    };
    step()?;
    // Three samples only propose a plane. Prove the bound using all
    // enclosed control points, one nonempty span at a time so even a
    // long traced trim can be interrupted.
    let (a, b) = (interval.min(), interval.max());
    let o = curve.point(a);
    let chord = curve.point(b) - o;
    let across = curve.point(a.midpoint(b)) - o;
    let n = chord.cross(across).normalized()?.as_vec();
    wall.uv_box()?;
    let blend = matches!(surface, Surface::Nurbs(_));
    let norm = n.map(Ivl::from).norm();
    let origin = o.map(Ivl::from);
    let signed = |p: Point3<Ivl>| (p - origin).dot(n.map(Ivl::from)) / norm;
    let mut low = 0f64;
    let mut high = 0f64;
    let ks = trim.knots();
    let mut from = a;
    let inside = ks.get(ks.partition_point(|&u| u <= a)..ks.partition_point(|&u| u < b))?;
    for to in inside.iter().copied().chain([b]) {
        if to <= from {
            continue;
        }
        step()?;
        let (points, err) = curve.hull_points(from, to)?;
        if points.is_empty() || !err.is_finite() {
            return None;
        }
        let pad = Ivl::new(-err, err);
        for p in points {
            let h = signed(p.map(|x| Ivl::from(x) + pad));
            if !h.is_finite() || h.hi > allowed || -h.lo > allowed {
                return None;
            }
            low = low.max(-h.lo);
            high = high.max(h.hi);
        }
        from = to;
    }
    for u in wall.uses() {
        step()?;
        if u.edge().id() == id {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let (a, b) = (interval.min(), interval.max());
        let h = if blend {
            // A box loses the correlation of the coordinates on an
            // oblique rim. Bound its signed height on the control hull.
            let (pts, err) = curve.hull_points(a, b)?;
            if pts.is_empty() || !err.is_finite() {
                return None;
            }
            let mut range = Ivl::from(0.);
            for p in pts {
                let d = signed(p.map(|x| Ivl::from(x) + Ivl::new(-err, err)));
                if !d.is_finite() {
                    return None;
                }
                range = Ivl::new(range.lo.min(d.lo), range.hi.max(d.hi));
            }
            range
        } else if matches!(curve, Curve::Line(_)) {
            let x = signed(curve.enclose_over(a, a));
            let y = signed(curve.enclose_over(b, b));
            Ivl::new(x.lo.min(y.lo), x.hi.max(y.hi))
        } else {
            signed(curve.enclose_over(a, b))
        };
        if !h.lo.is_finite() || !h.hi.is_finite() {
            return None;
        }
        low = low.max(-h.lo);
        high = high.max(h.hi);
        if low > allowed && high > allowed {
            return None;
        }
    }
    // A wall bounded below by -low meets the net only up to the
    // net's greatest height. Reverse both signs for the upper bound.
    // As in hulls_in_domain, a continued or wrapped net cannot
    // be bounded by the patches in its original domain alone.
    let uv = patch.uv_box()?;
    let d = net.domain();
    if !(d.min().x <= uv.min().x
        && uv.max().x <= d.max().x
        && d.min().y <= uv.min().y
        && uv.max().y <= d.max().y)
    {
        return None;
    }
    let zo = origin.x * Ivl::from(n.x) + origin.y * Ivl::from(n.y) + origin.z * Ivl::from(n.z);
    let mut above = 0f64;
    let mut below = 0f64;
    net.visit_hulls_over(&uv, |hull| {
        step()?;
        let h = (hull.range_along(n) - zo) / norm;
        if !h.is_finite() {
            return None;
        }
        above = above.max(h.hi);
        below = below.max(-h.lo);
        if (above > allowed || low > allowed) && (below > allowed || high > allowed) {
            return None;
        }
        Some(())
    })?;
    let slope = if blend {
        Some(along_blend(surface, wall, n, budget, stop)?)
    } else {
        None
    };
    let sides = [(above, low), (below, high)];
    let cap = allowed * 0.25;
    // For a blend with travel factor m we need
    // m (past + reach + gap) + gap <= allowed. Use the resulting
    // target only to guide a search. The interval test below still
    // has to certify the measured upper bound for the whole wall.
    let target = slope.map(|m| {
        sides
            .into_iter()
            .filter(|&(_, reach)| reach <= allowed)
            .map(|(past, reach)| (allowed - m.hi * (past + reach)) / (1. + m.hi))
            .fold(0., f64::max)
            .min(cap)
    });
    let mut gap = 0f64;
    // No recorded bound does not imply a zero gap. Measure every
    // use, including the shared trim. The gap enters twice, once
    // for the height range and once to reach the edge in space.
    for u in wall.uses() {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let scx_brep::UseGeom::Pcurve {
            curve: q,
            interval: on,
        } = u.geom()
        else {
            return None;
        };
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        if on != interval {
            return None;
        }
        // A placed blend is read as its exact net. Compare a rail
        // with its boundary row or compose a traced trim over knot
        // cells. Allow one search unit per edge knot before falling
        // back to the derivative bound on the remaining budget.
        if let (Some(goal), Curve::Nurbs(edge)) = (target, curve)
            && goal > 0.
        {
            let count = u64::try_from(edge.knots().len()).ok()?;
            // Even a boundary row settled without subdivision reads
            // the knot vector and the controls.
            budget.charge(count).ok()?;
            let mut search = Budget::new(count.min(budget.remaining()));
            let proved = scx_surface::pcurve_edge_gap(
                surface,
                q,
                curve,
                on,
                scx_surface::Aim::near(goal),
                &mut search,
                stop,
            );
            budget.charge(search.used()).ok()?;
            stop.check().ok()?;
            if let Ok(bound) = proved
                && bound.upper() <= goal
                && bound.upper() < cap
            {
                gap = gap.max(bound.upper());
                continue;
            }
        }
        gap = gap.max(super::band::image_gap(
            surface,
            q,
            curve,
            (on.min(), on.max()),
            if blend { cap * 0.1 } else { cap },
            cap,
            || {
                stop.check().ok()?;
                budget.charge(1).ok()
            },
        )?);
    }
    for (past, reach) in sides {
        if reach > allowed {
            continue;
        }
        let depth = Ivl::from(reach) + Ivl::from(gap);
        let dist = match (surface, slope) {
            (Surface::Cylinder(c), _) => travel(n, c.frame().z().as_vec(), past, depth.hi)?,
            (_, Some(mult)) => ((Ivl::from(past) + depth) * mult).hi,
            _ => return None,
        };
        if (Ivl::from(dist) + Ivl::from(gap)).hi <= allowed {
            return Some(());
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_late_miss_leaves_only_the_balance_for_intersection() {
        let mut budget = Budget::new(11);
        assert!(budget.charge(2).is_ok());
        let proved = scan(&mut budget, &Stop::new(), |share| {
            for _ in 0..7 {
                share.charge(1).ok()?;
            }
            None
        });
        assert!(matches!(proved, Ok(false)));
        assert_eq!(budget.used(), 9);
        assert!(budget.charge(2).is_ok());
        assert!(budget.charge(1).is_err());
    }

    #[test]
    fn a_refused_tick_ends_the_pair_and_cancellation_keeps_spent_work() {
        let stop = Stop::new();
        let mut budget = Budget::new(2);
        let result = scan(&mut budget, &stop, |share| {
            share.charge(2).ok()?;
            share.charge(1).ok()
        });
        assert!(matches!(result, Err(super::super::Halt::Exhausted)));
        let mut budget = Budget::new(3);
        let result = scan(&mut budget, &stop, |share| {
            share.charge(2).ok()?;
            stop.set();
            None
        });
        assert!(matches!(result, Err(super::super::Halt::Cancelled)));
        assert_eq!(budget.used(), 2);
    }

    #[test]
    fn travel_includes_both_sides_and_the_slope() {
        let n = Vec3::new(3., 0., 4.);
        let allowance = 1e-5;
        for z in [Vec3::Z, -Vec3::Z] {
            let d = travel(n, z, 3e-6, 4e-6);
            assert!(d.is_some_and(|x| (8.75e-6..allowance).contains(&x)));
            assert!(travel(n, z, 4.1e-6, 4e-6).is_some_and(|x| x > allowance));
        }
        assert!(travel(n, Vec3::Y, 0., 0.).is_none());
    }
}
