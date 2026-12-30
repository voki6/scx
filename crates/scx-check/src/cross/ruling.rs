// Written for solidcorex. Apache-2.0.
//! A planar shared trim can separate a cylindrical round from a
//! spline corner, even at a pole where the spline collapses.

use scx_brep::{EdgeId, EdgeShape, Face, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    extent2d::Extent2d,
    frame::Sense,
    interval::Ivl,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Surface,
    patch::{Jet1, Patch, pieces_met},
};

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

pub(super) mod linear;
pub(super) mod surface_joint;
mod trace_strip;
pub(super) mod transverse;
mod wall_strip;

/// A blend beyond the end of a cylinder (#798). Read the cylinder's
/// axial extent on the trim itself: pulling a space arc's box through
/// a tilted frame can carry the cylinder far past its end. Cut only
/// the usual wide rim strips, leaving a side near a seam whole.
/// The blend is kept whole, including any continuation of its net.
/// A common point outside the strips must project into both intervals
/// after widening by the travel past the net. A strict gap rules it out.
/// Only used at a shared edge, where there is no shell contact to test.
pub(super) fn past_end(
    [(a, wa), (b, wb)]: [(Face<'_>, f64); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    use std::{collections::BTreeMap, sync::Arc};

    let (wall, wide, patch, net) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(_), Surface::Procedural(p)) => (a, wa, b, p.exact_shared_net()?),
        (Surface::Procedural(p), Surface::Cylinder(_)) => (b, wb, a, p.exact_shared_net()?),
        _ => return None,
    };
    // Each read of a face's box below runs through its trims without a poll.
    for face in [wall, patch] {
        trims_read(face.uses().map(Use::geom), &mut paid(budget, stop))?;
    }
    let uv = wall.uv_enclosure_within(budget, stop).ok()??;
    let s = wall.surface();
    let axes = super::band::axis_speeds(s, uv)?;
    let cut = super::inner(wall, s, uv, Some(&axes), 0., wide, (wide, &[], &[]))?;
    stop.check().ok()?;
    let whole = patch.uv_whole()?;
    let on = whole.intersect(net.domain())?;
    // no width either way leaves no span of the net to read, and shows no gap
    if on.min().x >= on.max().x || on.min().y >= on.max().y {
        return None;
    }
    let surface = Surface::Nurbs(Arc::clone(net));
    // perf: a round that runs along the wall, not past its end, has its middle beside what is left
    // of the wall: no gap along the axis, told by one point and not by every hull of its net.
    if let Surface::Cylinder(c) = s {
        let f = c.frame();
        let at = (surface.point(on.mid()) - f.origin()).dot(f.z().as_vec()) * c.sense().sign();
        if cut.y_min() <= at && at <= cut.y_max() {
            return None;
        }
    }
    let off = {
        let mut pay = paid(budget, stop);
        overhang(&surface, whole, on, &mut || pay(1))?
    };
    super::apart_along_axis(
        [s, &surface],
        [cut, on],
        off,
        &mut BTreeMap::new(),
        budget,
        stop,
    )
    .ok()?
    .then_some(())
}

/// Polls `stop`, then charges `budget` for the work that follows.
fn paid<'a>(budget: &'a mut Budget, stop: &'a Stop) -> impl FnMut(u64) -> Option<()> + 'a {
    move |work| {
        stop.check().ok()?;
        budget.charge(work).ok()
    }
}

/// The most a face's trims may take to read for [`past_end`], in [`trims_read`]'s units: each read of
/// them is one run with no poll. Far more than a round's or a corner's own trims.
const MOST_TRIMS: u64 = 4096;

/// Pays for the trims `uses`, each as it is reached: one, and a spline's knots times the points a
/// span reads. `None` past [`MOST_TRIMS`], the rest neither counted nor read, and where `charge`
/// refuses.
fn trims_read<'a>(
    uses: impl Iterator<Item = &'a UseGeom>,
    charge: &mut impl FnMut(u64) -> Option<()>,
) -> Option<()> {
    let spline = |knots: usize, degree: usize| (knots as u64).saturating_mul(degree as u64 + 1);
    let mut left = MOST_TRIMS;
    for geom in uses {
        let size = match geom {
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(c),
                ..
            } => spline(c.knots().len(), c.degree()),
            UseGeom::Pcurve {
                curve: Curve2::OnChart(c),
                ..
            } => match c.curve() {
                Curve::Nurbs(n) => spline(n.knots().len(), n.degree()),
                _ => 0,
            },
            _ => 0,
        };
        let size = size.saturating_add(1);
        // one unit to have looked at a trim too large to read
        charge(if size > left { 1 } else { size })?;
        left = left.checked_sub(size)?;
    }
    Some(())
}

/// At most how far a point of the net `s` over `whole` is from one over `on`, the part of `whole` in
/// its domain: zero where they are one. `None` for a net with a period.
///
/// A trim can pass an open end by a rounding. Follow the end polynomial back to the domain, one
/// coordinate at a time, and bound its speed over the continuation too. Extending the homogeneous
/// net first multiplies its rounding by the reach of the placed points when it is converted back to
/// mm. The speeds are read a knot rectangle at a time ([`cells`]), each paid for by `step` and read
/// once: one whose weights are not proved positive as it stands is not cut, and leaves no bound.
fn overhang(
    s: &Surface,
    whole: Extent2d,
    on: Extent2d,
    step: &mut impl FnMut() -> Option<()>,
) -> Option<f64> {
    if whole == on {
        return Some(0.);
    }
    let Surface::Nurbs(net) = s else { return None };
    if [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|&axis| net.period(axis).is_some())
    {
        return None;
    }
    let (mut du, mut dv) = (0f64, 0f64);
    cells(s, &whole, step, |jet| {
        let [u, v] = [jet.su, jet.sv].map(|d| d.norm().hi);
        // a bound not finite, or no number, is none
        if !(u.is_finite() && v.is_finite()) {
            return None;
        }
        (du, dv) = (du.max(u), dv.max(v));
        Some(())
    })?;
    let past = |x: Extent1d, y: Extent1d| {
        (Ivl::from(y.min()) - Ivl::from(x.min())).hull(Ivl::from(x.max()) - Ivl::from(y.max()))
    };
    let u = past(whole.x_interval(), on.x_interval());
    let v = past(whole.y_interval(), on.y_interval());
    let off = (u * Ivl::from(du) + v * Ivl::from(dv)).hi;
    off.is_finite().then_some(off)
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

/// The point and first partials of `s` over `uv`, one knot rectangle
/// of a net at a time, each paid for before it is read. In particular
/// a refused tick must not first count or allocate the remaining grid.
fn cells(
    s: &Surface,
    uv: &Extent2d,
    step: &mut impl FnMut() -> Option<()>,
    mut read: impl FnMut(Jet1) -> Option<()>,
) -> Option<()> {
    let Surface::Nurbs(net) = s else {
        step()?;
        let (u, v) = (uv.x_interval(), uv.y_interval());
        let (u, v) = (Ivl::new(u.min(), u.max()), Ivl::new(v.min(), v.max()));
        return read(Patch::new(s, uv)?.jet1_tight(u, v)?);
    };
    if [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|&k| net.period(k).is_some())
    {
        return cells_on_copies(s, net, uv, step, read);
    }
    let ends = |axis, lo, hi| {
        net.knot_vector(axis)
            .breakpoints_from(lo)
            .map(|(t, _)| t)
            .take_while(move |&t| t < hi)
            .filter(move |&t| t > lo)
            .chain([hi])
    };
    let mut u = uv.x_min();
    for x in ends(ParamAxis::U, u, uv.x_max()) {
        let mut v = uv.y_min();
        for y in ends(ParamAxis::V, v, uv.y_max()) {
            step()?;
            read(Patch::at(s, Point2::new(u, v))?.jet1_tight(Ivl::new(u, x), Ivl::new(v, y))?)?;
            v = y;
        }
        u = x;
    }
    Some(())
}

/// [`cells`] of a net with a period: cut at the lines of every copy `uv` meets, not at the net's own
/// knots alone, which past the cut are none of its lines (row `PF8464`). A copy's lines are rounded
/// as written, so a cell there is read through every span it may meet, each paid for.
fn cells_on_copies(
    s: &Surface,
    net: &NurbsSurface<3>,
    uv: &Extent2d,
    step: &mut impl FnMut() -> Option<()>,
    mut read: impl FnMut(Jet1) -> Option<()>,
) -> Option<()> {
    let mut u = uv.x_min();
    let across = net.knot_lines(ParamAxis::U, u, uv.x_max())?.map(|k| k.at);
    for x in across.chain([uv.x_max()]) {
        let mut v = uv.y_min();
        let along = net.knot_lines(ParamAxis::V, v, uv.y_max())?.map(|k| k.at);
        for y in along.chain([uv.y_max()]) {
            let (iu, iv) = (Ivl::new(u, x), Ivl::new(v, y));
            for _ in 0..pieces_met(s, iu, iv)? {
                step()?;
            }
            let jet = Patch::jet1_tight_over_pieces(s, iu, iv, &mut Budget::unlimited());
            read(jet.ok()??)?;
            v = y;
        }
        u = x;
    }
    Some(())
}

/// Along a parameter line of a blend with strictly monotone signed
/// height, a height change of h takes at most h |n| sup |S'| / inf
/// |n.S'| of arc length. Either parameter direction that `along` still
/// allows ([`joins`]) suffices. Require continuity in that direction,
/// and stay inside the exact placed net.
fn along_blend(
    s: &Surface,
    wall: Face<'_>,
    n: Vec3,
    along: [bool; 2],
    step: &mut impl FnMut() -> Option<()>,
) -> Option<Ivl> {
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
    let mut jet: Option<Jet1> = None;
    cells(s, &uv, step, |piece| {
        jet = Some(jet.map_or(piece, |h| h.hull(&piece)));
        Some(())
    })?;
    let jet = jet?;
    // Continuity also reads the part of a knot vector beyond the trim.
    let mut continuous = |axis| {
        let knots = net.knot_vector(axis);
        let d = knots.domain();
        for (at, mult) in knots.breakpoints() {
            step()?;
            if d.min() < at && at < d.max() && mult > knots.degree() {
                return Some(false);
            }
        }
        Some(true)
    };
    let normal = n.map(Ivl::from);
    let mut best = f64::INFINITY;
    let ways = [(ParamAxis::U, jet.su), (ParamAxis::V, jet.sv)];
    for ((axis, derivative), open) in ways.into_iter().zip(along) {
        if !open {
            continue;
        }
        let d = derivative.dot(normal);
        let speed = derivative.norm().hi;
        let rate = d.lo.max(-d.hi);
        if d.is_finite() && rate > 0. && speed.is_finite() && continuous(axis)? {
            best = best.min((Ivl::from(speed) * n.map(Ivl::from).norm() / Ivl::from(rate)).hi);
        }
    }
    best.is_finite().then(|| Ivl::from(best))
}

/// Whether the walks in u and in v run along `q`: its v, or its u, is
/// one constant exactly ([`Curve2::held`]). Any other curve is taken to
/// cross both.
fn runs_along(q: &Curve2) -> [bool; 2] {
    let [u, v] = q.held();
    [v.is_some(), u.is_some()]
}

/// The parameter at which the loop leaves `u` (`last`) or enters it.
fn end_of(u: Use<'_>, last: bool) -> Option<(f64, &Curve2)> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let t = if last == (u.sense() == Sense::Forward) {
        interval.max()
    } else {
        interval.min()
    };
    Some((t, curve))
}

/// The rest of the wall's boundary: the straight joins in uv between
/// consecutive pcurves, which no edge's image bound speaks of, and the
/// seams, which the pair's allowance is not measured to.
///
/// A walk that ends on a join is as near a real edge as the join's whole
/// image is to the end of one that it joins. The largest such distance
/// is returned, and counts as an image gap: it bounds the join's height
/// too, since that edge's end is among the heights. A walk along a seam
/// ends where the seam does, on the next real edge or a join to one, so
/// `along` keeps the directions in which every seam runs. A seam that
/// both walks can cross, a join between two seams, and a region that is
/// not proved to end by its loops leave nothing to say.
fn joins(
    surface: &Surface,
    wall: Face<'_>,
    along: &mut [bool; 2],
    step: &mut impl FnMut() -> Option<()>,
) -> Option<f64> {
    if wall.record().is_bounded_region() != Some(true) {
        return None;
    }
    let region = wall.uv_box()?;
    let mut far = 0f64;
    for l in wall.loops() {
        for (a, b) in l.uses().zip(l.uses().cycle().skip(1)) {
            step()?;
            let (at, image) = end_of(a, true)?;
            let (next, onto) = end_of(b, false)?;
            if super::seam(a.edge(), wall) {
                for (way, runs) in along.iter_mut().zip(runs_along(image)) {
                    *way &= runs;
                }
                if *along == [false; 2] {
                    return None;
                }
            }
            let mut ends = [(a, at), (b, next)].map(|(u, t)| {
                let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
                    return None;
                };
                let p = curve.point_over(Ivl::from(t));
                (!super::seam(u.edge(), wall)).then_some((Vec3::new(p.x, p.y, p.z), 0f64))
            });
            if ends.iter().all(Option::is_none) {
                return None;
            }
            let (p, q) = (
                image.point_over(Ivl::from(at)),
                onto.point_over(Ivl::from(next)),
            );
            if p == q && p.x.lo == p.x.hi && p.y.lo == p.y.hi {
                continue;
            }
            let (x, y) = (p.x.hull(q.x), p.y.hull(q.y));
            let uv = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?.intersect(region)?;
            cells(surface, &uv, step, |image| {
                for (end, off) in ends.iter_mut().flatten() {
                    *off = off.max((image.p - *end).norm().hi);
                }
                Some(())
            })?;
            let near = ends
                .iter()
                .flatten()
                .map(|e| e.1)
                .fold(f64::INFINITY, f64::min);
            if !near.is_finite() {
                return None;
            }
            far = far.max(near);
        }
    }
    Some(far)
}

// A knot interval at a time, even on a boundary other than the
// shared one. Keep just the accumulated range and this span's hull.
// Include zero so the two ends record excursions from the plane.
fn heights(
    curve: &Curve,
    (a, b): (f64, f64),
    signed: impl Fn(Point3<Ivl>) -> Ivl,
    limit: f64,
    mut step: impl FnMut() -> Option<()>,
) -> Option<Ivl> {
    if a >= b {
        return None;
    }
    let ks = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let inside = ks.get(ks.partition_point(|&u| u <= a)..ks.partition_point(|&u| u < b))?;
    let mut from = a;
    let mut range = Ivl::from(0.);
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
            if !h.is_finite() || h.hi > limit || -h.lo > limit {
                return None;
            }
            range = range.hull(h);
        }
        from = to;
    }
    Some(range)
}

/// A cylinder or an exact blend net and a spline patch meeting
/// along a planar trim. Follow a ruling or a monotone parameter
/// line from a common point towards the spline side. In that
/// direction signed height increases strictly. The finite face
/// must end by its greatest boundary height. The first exit may
/// be through a side edge instead of the shared trim, or between
/// two of them where their images do not meet ([`joins`]).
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
    let Curve::Nurbs(_) = curve else {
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
    let shared = heights(curve, (a, b), signed, allowed, &mut step)?;
    let (mut low, mut high) = (-shared.lo, shared.hi);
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
            heights(curve, (a, b), signed, f64::INFINITY, &mut step)?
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
    // Past an open end of the net the face is on the exact
    // continuation, which is bounded there by patches of its own (the
    // uv box is cut at that end and does not tell). A wrapped net
    // cannot be bounded by the patches in its original domain alone.
    // perf: the continuation is made for a face past an end by however little.
    let uv = patch.net_reach()?;
    let domain = net.domain();
    let longer;
    let (net, off) = if uv.is_contained_by(&domain, 0.0) {
        (&**net, 0.0)
    } else {
        let wraps = |axis, have: Extent1d, want: Extent1d| {
            net.period(axis).is_some() && (want.min() < have.min() || want.max() > have.max())
        };
        if wraps(ParamAxis::U, domain.x_interval(), uv.x_interval())
            || wraps(ParamAxis::V, domain.y_interval(), uv.y_interval())
        {
            return None;
        }
        step()?;
        let (net, off) = net.extended_within(uv).ok()?;
        longer = net;
        (&longer, off?)
    };
    let zo = origin.x * Ivl::from(n.x) + origin.y * Ivl::from(n.y) + origin.z * Ivl::from(n.z);
    let mut above = 0f64;
    let mut below = 0f64;
    net.visit_hulls_over(&uv, |hull| {
        step()?;
        let h = (hull.range_along(n) - zo) / norm + Ivl::new(-off, off);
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
    // A ruling is a line of constant u.
    let mut along = [blend, true];
    let joined = joins(surface, wall, &mut along, &mut step)?;
    if joined > allowed {
        return None;
    }
    let slope = if blend {
        Some(along_blend(surface, wall, n, along, &mut step)?)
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
    if target.is_some_and(|goal| goal <= 0.) {
        return None;
    }
    let mut gap = joined;
    // No recorded bound does not imply a zero gap. Measure every
    // use, including the shared trim. The gap enters twice, once
    // for the height range and once to reach the edge in space.
    for u in wall.uses() {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let UseGeom::Pcurve {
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
        // Decided by the wall: a placed blend is read as its exact net, whose
        // rail is its boundary row and whose traced trim composes over the
        // knot cells; a cylinder's image is bounded by its derivatives.
        if let Some(goal) = target {
            let trim = match q {
                Curve2::Nurbs(trim) => trim.knots().len(),
                _ => 0,
            };
            let edge = match curve {
                Curve::Nurbs(edge) => edge.knots().len(),
                _ => 0,
            };
            // The search sorts both knot sequences before its first unit.
            let work = u64::try_from(edge.checked_add(trim)?).ok()?;
            budget.charge(work).ok()?;
            let aim = scx_surface::Aim::near(goal);
            let bound =
                scx_surface::pcurve_edge_gap(surface, q, curve, on, aim, budget, stop).ok()?;
            if bound.upper() > goal {
                return None;
            }
            gap = gap.max(bound.upper());
            continue;
        }
        gap = gap.max(super::band::image_gap(
            surface,
            q,
            curve,
            (on.min(), on.max()),
            cap,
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

mod controls;
mod outside;
mod sectorplane;
/// Squared length of the rational trigonometric pair, enclosing
/// all four rounded rotations of the cylinder's unit quarter.
fn arc_scale(c: &scx_surface::Cylinder) -> Option<Ivl> {
    let arcs = c.arcs();
    let mut r = None;
    for k in 0..4 {
        let t = (f64::from(k) + 0.5) * arcs.span();
        let (p, q) = arcs.cos_sin(Ivl::from(t), arcs.piece(t, scx_nurbs::Approach::Above));
        let m = p.square() + q.square();
        r = Some(r.map_or(m, |v: Ivl| v.hull(m)));
    }
    r
}

/// Width of |(P-O) x Z| on the cylinder. Do not assume the stored frame
/// is orthonormal. Each rational quarter rotates a unit pair by its
/// rounded midpoint pair, whose squared length is constant on the arc.
fn radial_width(c: &scx_surface::Cylinder) -> Option<Ivl> {
    let f = c.frame();
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|v| v.as_vec().map(Ivl::from));
    let (a, b) = (x.cross(z), y.cross(z));
    let one = Ivl::from(1.);
    let err = Ivl::from((a.dot(a) - one).mag()) + Ivl::from((b.dot(b) - one).mag());
    let delta = err + Ivl::from(2.) * Ivl::from(a.dot(b).mag());
    let rho = arc_scale(c)?;
    let bound = (rho * (one + Ivl::new(-delta.hi, delta.hi))).sqrt() * Ivl::from(c.radius().mm());
    (bound.is_finite() && bound.lo > 0.).then_some(bound)
}
// Keep the same proof order for every grant. Cap only this scan,
// and let the caller report exhaustion of the pair budget.
const CYLINDER_WORK: u64 = 1 << 12;
pub(super) fn far_cylinder(
    a: Face<'_>,
    b: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let mut share = Budget::new(budget.remaining().min(CYLINDER_WORK));
    let (w, f) = if matches!(a.surface(), Surface::Cylinder(_)) {
        (a, b)
    } else {
        (b, a)
    };
    let ok = match f.surface() {
        Surface::Nurbs(_) => sectorplane::prove(w, f, allowed, &mut share, stop),
        Surface::Plane(_) => outside::prove(w, f, allowed, &mut share, stop),
        _ => None,
    };
    budget.record(share.used().min(CYLINDER_WORK));
    ok.filter(|()| share.used() <= share.limit())
}

#[cfg(test)]
mod exits;

#[cfg(test)]
mod tests {
    use super::*;

    /// The four walls of a unit square tube along `y`, one whole period of `u` in `[0, 4]`, a side to a
    /// unit from the floor's `(0, 0)`.
    fn tube() -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)];
        let points = corners
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let ku = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let n = NurbsSurface::new(
            KnotVector::new(1, ku).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, points).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n.with_period(ParamAxis::U).unwrap()))
    }

    /// Row `PF8464`: the cells of a box round a corner of the tube hold its points up to 0.3 over the
    /// floor, past the cut as on the net's own copy, and pay a step for each.
    #[test]
    fn the_cells_past_a_cut_are_cut_at_the_lines_there() {
        let s = tube();
        for at in [0.0, 4.0, -4.0, 40.0] {
            let uv = Extent2d::from_bounds(at + 0.4, 0.2, at + 1.3, 0.6).unwrap();
            // the box's end as `f64` has it, over the corner: exact
            let top = uv.x_max() - (at + 1.0);
            let (mut steps, mut z) = (0, Ivl::from(0.0));
            let mut step = || {
                steps += 1;
                Some(())
            };
            cells(&s, &uv, &mut step, |j| {
                z = z.hull(j.p.z);
                Some(())
            })
            .unwrap();
            assert!(
                z.lo > -1e-9 && z.hi >= top && z.hi < top + 1e-9,
                "{at}: {z:?}"
            );
            assert_eq!(steps, 2, "{at}");
        }
    }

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
    #[allow(clippy::unwrap_used)]
    fn a_partial_boundary_range_proves_nothing() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let knots = KnotVector::new(1, vec![0., 0., 1., 2., 3., 3.]).unwrap();
        let points = vec![[0., 0., 0.], [1., 0., -1.], [2., 0., 0.], [3., 0., 8.]];
        let curve = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
        let read = |budget: &mut Budget| {
            heights(
                &curve,
                (0., 3.),
                |p| p.z,
                f64::INFINITY,
                || budget.charge(1).ok(),
            )
        };
        let mut short = Budget::new(2);
        assert!(read(&mut short).is_none());
        // Budget includes the refused charge for the last span.
        assert_eq!(short.used(), 3);
        let mut full = Budget::new(3);
        let all = read(&mut full).unwrap();
        assert_eq!(full.used(), 3);
        assert!(all.lo <= -1. && all.hi >= 8.);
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

    /// #798: the trims are paid for one at a time as they are reached. A short grant and a stop end
    /// the walk there, and too many trims, or one too large, leave the pair undecided.
    #[test]
    fn dense_trims_are_paid_for_as_they_are_reached() {
        use scx_curve::Line2;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::{KnotVector, NurbsCurve};

        let side = |curve| UseGeom::Pcurve {
            curve,
            interval: Extent1d::new(0., 1.).unwrap(),
        };
        let spline = |points: usize| {
            let mut knots = vec![0.; 2];
            knots.extend((1..points - 1).map(|k| k as f64));
            knots.extend([(points - 1) as f64; 2]);
            let at = (0..points).map(|k| [k as f64, 0.]).collect();
            let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), at, None).unwrap();
            side(Curve2::Nurbs(std::sync::Arc::new(c)))
        };
        let line = side(Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::X).unwrap()));
        // what the scan says, the trims reached and the units spent; the stop set at a trim
        let read = |trims: &[UseGeom], limit, halt: Option<usize>| {
            let (mut budget, stop, mut seen) = (Budget::new(limit), Stop::new(), 0);
            let told = scan(&mut budget, &stop, |share| {
                let reached = trims.iter().inspect(|_| {
                    seen += 1;
                    if halt == Some(seen) {
                        stop.set();
                    }
                });
                trims_read(reached, &mut paid(share, &stop))
            });
            (told, seen, budget.used())
        };
        let few = vec![line.clone(); 9];
        assert!(matches!(read(&few, 9, None), (Ok(true), 9, 9)));
        let dense = vec![line.clone(); 100_000];
        let short = read(&dense, 5, None);
        assert!(matches!(short, (Err(super::super::Halt::Exhausted), 6, 6)));
        let stopped = read(&dense, u64::MAX, Some(4));
        assert!(matches!(
            stopped,
            (Err(super::super::Halt::Cancelled), 4, 3)
        ));
        let most = MOST_TRIMS as usize;
        let (told, seen, used) = read(&dense, u64::MAX, None);
        assert!(matches!(told, Ok(false)));
        assert_eq!((seen, used), (most + 1, MOST_TRIMS + 1));
        // a spline of ten points has twelve knots, two points to a span
        let own = [line.clone(), spline(10)];
        assert!(matches!(read(&own, 26, None), (Ok(true), 2, 26)));
        assert!(matches!(
            read(&own, 25, None),
            (Err(super::super::Halt::Exhausted), 2, 26)
        ));
        let large = [spline(most), line];
        assert!(matches!(read(&large, u64::MAX, None), (Ok(false), 1, 1)));
    }

    /// #798: a trim a hair past the open side of a net of many spans. The speeds there are read a
    /// knot rectangle at a time, so a short grant and a stop end the read where they fall.
    #[test]
    fn a_continuation_over_many_spans_is_paid_for_by_the_piece() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;

        let spans = 3000u32;
        let mut ku = vec![0.; 2];
        ku.extend((1..spans).map(f64::from));
        ku.extend([f64::from(spans); 2]);
        let points = (0..=spans)
            .flat_map(|x| [0., 3.].map(|y| [f64::from(x), y, 0.]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, ku).unwrap(),
            KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
            Net::new(spans as usize + 1, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let on = net.domain();
        let s = Surface::Nurbs(std::sync::Arc::new(net));
        let past = 1e-6;
        let whole = Extent2d::from_bounds(0., 0., f64::from(spans), 1. + past).unwrap();
        let read = |whole, limit, halt: Option<u64>| {
            let (mut budget, stop, mut off) = (Budget::new(limit), Stop::new(), None);
            let told = scan(&mut budget, &stop, |share| {
                let (mut pay, mut steps) = (paid(share, &stop), 0);
                off = overhang(&s, whole, on, &mut || {
                    steps += 1;
                    if halt == Some(steps) {
                        stop.set();
                    }
                    pay(1)
                });
                off.map(|_| ())
            });
            (told, off, budget.used())
        };
        // nothing past the net costs nothing
        assert!(matches!(read(on, 0, None), (Ok(true), Some(0.), 0)));
        // each span, and its continuation
        let all = 2 * u64::from(spans);
        let (told, off, used) = read(whole, all, None);
        assert!(matches!(told, Ok(true)));
        assert_eq!(used, all);
        // the net runs 3 mm a unit of v
        assert!(off.is_some_and(|d| d >= 3. * (whole.y_max() - 1.) && d < 3.001 * past));
        let short = read(whole, 7, None);
        assert!(matches!(
            short,
            (Err(super::super::Halt::Exhausted), None, 8)
        ));
        let stopped = read(whole, u64::MAX, Some(5));
        assert!(matches!(
            stopped,
            (Err(super::super::Halt::Cancelled), None, 4)
        ));
    }
}
