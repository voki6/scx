// Written for solidcorex. Apache-2.0.
//! Directional exclusion across a nonlinear support trim. In wall
//! parameters (s,t), every point satisfies t >= t0 - k|s-s0| - e at
//! every point of the shared edge, with t oriented into the wall.
//! In world space the divided partial derivatives enclose all secants.
//! Their duals convert displacement of the ribbon to wall coordinates.
use super::controls::{X, hull, iv, reduce, stencil, vec};
use super::trace_strip::piece;
use scx_brep::{EdgeShape, Face, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    frame::Sense,
    interval::Ivl as I,
    vector2d::Point2,
};
use scx_nurbs_surface::ParamAxis::{U, V};
pub(super) fn line(u: Use<'_>) -> Option<(Point2<I>, Point2<I>, Point2<I>)> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let (a, b) = (interval.min(), interval.max());
    let (h, j) = (curve.enclose_over(a, a), curve.enclose_over(b, b));
    let (h, j) = if u.sense() == Sense::Forward {
        (h, j)
    } else {
        (j, h)
    };
    Some((curve.enclose_over(a, b), h, j))
}
fn slope(w: Face<'_>, rail: Use<'_>) -> Option<(f64, I, I)> {
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(p),
        ..
    } = rail.geom()
    else {
        return None;
    };
    if p.weights().is_some()
        || w.loops().len() != 1
        || !w.loops().next()?.record().is_outer(w.surface())?
    {
        return None;
    }
    let mut k = 0f64;
    let mut dir = 0.;
    for pair in p.points().windows(2) {
        let dy = iv((*pair.get(1)?)[1]) - iv((*pair.first()?)[1]);
        if dy.mig() <= 0. {
            return None;
        }
        if dir == 0. {
            dir = dy.lo.signum();
        }
        if dir != dy.lo.signum() {
            return None;
        }
        let dx = iv((*pair.get(1)?)[0]) - iv((*pair.first()?)[0]);
        k = k.max((dx / dy).mag());
    }
    let k = iv(k);
    if !k.is_finite() {
        return None;
    }
    let (bounds, a, b) = line(rail)?;
    let mut sides = RailBounds::default();
    let mut join = 0f64;
    let uses: Vec<_> = w.uses().collect();
    for i in 0..uses.len() {
        let (r, h, _) = line(*uses.get(i)?)?;
        let (_, _, prev) = line(*uses.get((i + uses.len() - 1) % uses.len())?)?;
        let dy = h.y - prev.y;
        if !dy.is_finite() {
            return None;
        }
        join = join.max(dy.mag());
        if (*uses.get(i)?).edge().id() == rail.edge().id() {
            continue;
        }
        sides.include(bounds.x, [a, b], r, k)?;
    }
    let (dir, err) = sides.tighter();
    Some((dir, k, with_joins(iv(err), k, iv(join))))
}

// A bowed trim can start on the opposite side of the chart midpoint
// from most of the trim. Bound the other uses in both orientations in
// one pass. Each bound holds for the whole wall, including the joins
// accounted for above. Only the tighter one is sent to the separation
// proof, which still has to show a positive margin over the whole strip.
#[derive(Default)]
struct RailBounds {
    errors: [f64; 2],
}

impl RailBounds {
    fn include(&mut self, x: I, ends: [Point2<I>; 2], r: Point2<I>, k: I) -> Option<()> {
        for (error, sign) in self.errors.iter_mut().zip([iv(1.), iv(-1.)]) {
            let mut slip = (sign * x - sign * r.x).hi;
            for p in ends {
                slip = slip.min((sign * (p.x - r.x) + k * iv((p.y - r.y).mag())).hi);
            }
            if !slip.is_finite() {
                return None;
            }
            *error = error.max(slip);
        }
        Some(())
    }

    fn tighter(&self) -> (f64, f64) {
        let [pos, neg] = self.errors;
        if pos <= neg { (1., pos) } else { (-1., neg) }
    }
}

// The support inequality at both ends of a straight gap in the trim
// extends to its interior by linear interpolation. At fraction u,
// the extra Lipschitz cost from the two ends is at most
// ((1-u) u + u (1-u)) k |y1-y0| <= k |y1-y0| / 2.
// A large excursion on an unrelated trim is not another gap.
fn with_joins(endpoint: I, k: I, largest_gap: I) -> I {
    endpoint + iv(0.5) * k * largest_gap
}
// On the entire bounded chart, dist(u,[lo,hi]) <= leak + ratio * v,
// where v is the signed fraction from the rail toward the other side.
// These two affine inequalities extend from control hulls to the trims,
// across any straight joins, then into the face. At nonpositive v add
// the full excursion below zero so opposite signs cannot cancel the
// bound when their convex combination reaches v = 0.
#[derive(Default)]
struct Overhang {
    leak: f64,
    below: f64,
    ratio: f64,
}
impl Overhang {
    fn include(&mut self, u: I, v: I, lo: f64, hi: f64) -> Option<()> {
        if !v.is_finite() || !u.is_finite() {
            return None;
        }
        let err = (iv(lo) - u).hi.max((u - iv(hi)).hi).max(0.);
        if v.lo <= 0. {
            self.below = self.below.max(-v.lo);
            self.leak = self.leak.max(err);
        } else {
            self.ratio = self.ratio.max((iv(err) / iv(v.lo)).hi);
        }
        Some(())
    }
    fn bound(&self) -> Option<(I, I)> {
        let fixed = iv(self.leak) + iv(self.below) * iv(self.ratio);
        (fixed.is_finite() && self.ratio.is_finite()).then_some((fixed, iv(self.ratio)))
    }
}
pub(super) fn outside(f: Face<'_>, lo: f64, hi: f64, at: f64, other: f64) -> Option<(I, I)> {
    let mut overhang = Overhang::default();
    let width = iv(other) - iv(at);
    let mut feed = |x: I, y: I| overhang.include(x, (y - iv(at)) / width, lo, hi);
    for u in f.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let (r, a, b) = line(u)?;
        feed(a.x, a.y)?;
        feed(b.x, b.y)?;
        match curve {
            Curve2::Nurbs(q)
                if q.degree() > 1
                    && q.weights().is_none()
                    && q.domain().min() <= interval.min()
                    && q.domain().max() >= interval.max() =>
            {
                for &[x, y] in q.points() {
                    feed(iv(x), iv(y))?;
                }
            }
            _ => feed(r.x, r.y)?,
        }
    }
    overhang.bound()
}
#[cfg(test)]
mod overhang_tests {
    use super::*;
    #[test]
    fn a_slanted_trim_can_pass_the_edge_end_even_at_zero_height() {
        let mut h = Overhang::default();
        h.include(iv(0.), iv(-1.), 0., 1.).unwrap();
        h.include(iv(3.), iv(1.), 0., 1.).unwrap();
        let (leak, ratio) = h.bound().unwrap();
        // Halfway is (1.5, 0), hence a slope alone is not enough.
        assert!(leak.hi >= 0.5);
        for i in 0..=32 {
            let t = f64::from(i) / 32.;
            let slack = leak + ratio * iv(2. * t - 1.);
            assert!(slack.hi >= (3. * t - 1.).max(0.));
        }
    }
    #[test]
    fn a_shortened_rail_requires_a_nonzero_end_bound() {
        let mut h = Overhang::default();
        for x in [0., 1.] {
            h.include(iv(x), iv(0.), 0.125, 0.75).unwrap();
        }
        let (leak, _) = h.bound().unwrap();
        assert!(leak.hi >= 0.25 && leak.hi < 0.251);
    }
}
struct Cell {
    lo: f64,
    hi: f64,
    space: X,
    dt: X,
    da: [X; 3],
    dd: [X; 3],
}
fn apart(a: X, b: X) -> bool {
    (a - b)
        .to_array()
        .iter()
        .any(|d| d.mig() > 0. && d.is_finite())
}
// Cap speculative work without changing the order of proofs on small
// grants. Forward an overrun of the caller’s remaining work to scan.
const WORK: u64 = 1 << 14;
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if !allowed.is_finite() || allowed <= 0. {
        return None;
    }
    let mut share = Budget::new(budget.remaining().min(WORK));
    let ok = trial(a, b, id, allowed, zone, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|_| share.used() <= share.limit()).map(|_| ())
}
fn trial(
    a: Face<'_>,
    b: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let m = a.surface().exact_net()?;
    let n = b.surface().exact_net()?;
    let (w, f, m, n) = if m.degree(U) == 1 {
        (a, b, m, n)
    } else {
        (b, a, n, m)
    };
    if m.degree(U) != 1
        || m.degree(V) != 3
        || !matches!((n.degree(U), n.degree(V)), (3 | 7, 1) | (7, 2))
    {
        return None;
    }
    for face in [w, f] {
        super::trims_read(face.uses().map(Use::geom), &mut super::paid(budget, stop))?;
        if face.record().is_bounded_region() != Some(true) {
            return None;
        }
    }
    let edge = f.uses().find(|u| u.edge().id() == id)?.edge();
    if super::super::seam(edge, f) || super::super::seam(edge, w) {
        return None;
    }
    for net in [m, n] {
        budget.charge(net.points().points().len() as u64).ok()?;
    }
    if n.degree(V) == 1 {
        super::wall_strip::prove(w, f, id, allowed, budget, stop)
    } else {
        rational(w, f, id, allowed, zone, budget, stop)
    }
}
fn rational(
    w: Face<'_>,
    f: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let n = f.surface().exact_net()?;
    let dom = n.domain();
    if !std::ptr::eq(n, n.formula())
        || n.degree(U) != 7
        || n.degree(V) != 2
        || n.period(U).is_some()
        || n.period(V).is_some()
        || n.points().ncols() != 3
    {
        return None;
    }
    let b = f.uv_whole()?;
    if dom.intersect(b)? != b {
        return None;
    }
    if f.loops().len() != 1 || !f.loops().next()?.record().is_outer(f.surface())? {
        return None;
    }
    let wt = n.weights()?;
    let hp = n.weighted_points()?;
    let edge = w.uses().find(|t| t.edge().id() == id)?;
    if edge.edge().fins().len() != 2 {
        return None;
    }
    let EdgeShape::Curve {
        curve: Curve::Nurbs(q),
        interval,
    } = edge.edge().shape()
    else {
        return None;
    };
    let original = interval;

    let col = [0, 2]
        .into_iter()
        .find(|&col| n.points().column(col).is_some_and(|p| p.eq(q.points())))?;
    if q.weighted_points().is_some_and(|p| p != q.points())
        || q.knots() != n.knots(U)
        || q.degree() != 7
        || q.weights().is_some_and(|w| w.iter().any(|&v| v != 1.))
        || interval.min() < q.domain().min()
        || interval.max() > q.domain().max()
        || !wt.column(col)?.all(|&x| x == 1.)
        || !hp.column(col)?.eq(q.points())
    {
        return None;
    }
    let k = n.knots(U);
    let len = n.points().nrows();
    if (len - 1) % 7 != 0
        || !k.get(..8)?.iter().all(|&x| x == dom.x_min())
        || !k.get(len..)?.iter().all(|&x| x == dom.x_max())
        || !n.knot_vector(V).is_clamped()
    {
        return None;
    }
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(pc),
        interval: trim,
    } = edge.geom()
    else {
        return None;
    };
    if original != trim
        || pc.knots() != k
        || pc.degree() != 7
        || pc.weights().is_some()
        || !wt.points().iter().all(|&w| w > 0. && w.is_finite())
    {
        return None;
    }
    let m = w.surface().exact_net()?;
    let wd = m.domain();
    let wb = w.uv_whole()?;
    if !std::ptr::eq(m, m.formula())
        || m.degree(U) != 1
        || m.degree(V) != 3
        || m.period(V).is_some()
        || m.period(U).is_some()
        || m.points().nrows() != 2
        || m.weights().is_some()
        || m.knots(U) != [wd.x_min(), wd.x_min(), wd.x_max(), wd.x_max()]
        || !m.knot_vector(V).is_clamped()
    {
        return None;
    }
    let (dir, lip, eps) = slope(w, edge)?;
    let at = if col == 0 { dom.y_min() } else { dom.y_max() };
    let (leak, ratio) = outside(
        f,
        interval.min(),
        interval.max(),
        at,
        if col == 2 { dom.y_min() } else { dom.y_max() },
    )?;
    let gap = iv(allowed) * iv(0.05);

    if !crate::gaps::trim_within(edge, gap.lo, zone, budget, stop).ok()? {
        return None;
    }
    let scale = iv(wd.x_max()) - iv(wd.x_min());
    let range = (I::new(wb.x_min(), wb.x_max()) - iv(wd.x_min())) / scale;
    let wk = m.knots(V);
    let mut cells = Vec::new();
    let mut lo = wb.y_min().min(wd.y_min());
    let end = wb.y_max().max(wd.y_max());
    if wk
        .get(1..wk.len() - 1)?
        .windows(4)
        .any(|a| a.first() == a.last())
    {
        return None;
    }
    for &hi in wk.get(4..wk.len() - 4)?.iter().chain([&end]) {
        if lo >= hi {
            continue;
        }
        budget.charge(1).ok()?;
        let p = piece::<4>(wk, m.points().row(0)?, lo, hi)?;
        let q = piece::<4>(wk, m.points().row(1)?, lo, hi)?;
        let d: [X; 4] = stencil(|j| Some((*q.get(j)?) - (*p.get(j)?)))?;
        let fac = iv(3.) / (iv(hi) - iv(lo));
        let diff = |a: [X; 4]| stencil(|i| Some(((*a.get(i + 1)?) - (*a.get(i)?)) * fac));
        let space = reduce(0..4, |i| Some((*p.get(i)?) + (*d.get(i)?) * range), hull)?;
        cells.push(Cell {
            lo,
            hi,
            da: diff(p)?,
            dd: diff(d)?,
            dt: d.into_iter().reduce(hull)?,
            space,
        });
        lo = hi;
    }
    let mut speed: f64 = 0.;
    for i in (0..len - 1).step_by(7) {
        if !((*k.get(i + 7)?) < (*k.get(i + 8)?) && (*k.get(i + 8)?) == (*k.get(i + 14)?)) {
            return None;
        }
        for j in i..i + 7 {
            speed = speed.max(
                ((vec(*q.points().get(j + 1)?) - vec(*q.points().get(j)?)).norm() * iv(7.)
                    / (iv(*k.get(i + 8)?) - iv(*k.get(i + 7)?)))
                .hi,
            );
        }
    }
    let mut worst: f64 = 0.;
    for i in (0..len - 1).step_by(7) {
        stop.check().ok()?;
        budget.charge(cells.len() as u64).ok()?;
        let (l, r) = ((*k.get(i + 7)?), (*k.get(i + 8)?));
        if l > b.x_max() || r < b.x_min() {
            continue;
        }
        let points: [X; 8] = stencil(|j| Some(vec(*q.points().get(i + j)?)))?;
        let rail = points.into_iter().reduce(hull)?;
        let mut space = rail;
        let mut high = 1f64;
        let mut arrow = |col| {
            let weights: [I; 8] = stencil(|j| Some(iv(*wt.get(i + j, col)?)))?;
            let p: [X; 8] = stencil(|j| Some(vec(*hp.get(i + j, col)?)))?;
            for j in 0..8 {
                space = hull(space, (*p.get(j)?) / (*weights.get(j)?));
                high = high.max(weights.get(j)?.hi);
            }
            let weights_box = weights.into_iter().reduce(I::hull)?;
            let err = (weights_box - iv(weights_box.mid())).mag();
            let drift = (rail + (-rail)) * iv(err);
            let shift = reduce(
                0..8,
                |j| Some((*p.get(j)?) - (*points.get(j)?) * (*weights.get(j)?)),
                hull,
            )?;
            Some(shift + drift)
        };
        let e1 = arrow(1)? * iv(2.);
        let e2 = arrow(2 - col)?;
        let (l, r) = (
            l.clamp(interval.min(), interval.max()),
            r.clamp(interval.min(), interval.max()),
        );
        let uv = if l < r {
            let p = pc.points().get(i..i + 8)?;
            Point2::new(
                p.iter().map(|v| iv(v[0])).reduce(I::hull)?,
                p.iter().map(|v| iv(v[1])).reduce(I::hull)?,
            )
        } else {
            let UseGeom::Pcurve { curve, .. } = edge.geom() else {
                return None;
            };
            curve.enclose_over(l, r)
        };
        let fixed = (uv.x - iv(wd.x_min())) / scale;
        let mut lo = uv.y.lo.max(wb.y_min());
        let mut hi = uv.y.hi.min(wb.y_max());
        if lo > hi {
            return None;
        }
        let mut found = false;
        for c in &cells {
            if !apart(c.space, space) {
                found = true;
                lo = lo.min(c.lo);
                hi = hi.max(c.hi);
            }
        }
        if !found {
            continue;
        }
        let mut dt = None;
        let mut ds = None;
        for c in &cells {
            if c.hi <= lo || c.lo >= hi {
                continue;
            }
            let tangent = reduce(
                0..3,
                |j| Some((*c.da.get(j)?) + (*c.dd.get(j)?) * fixed),
                hull,
            )?;
            dt = Some(dt.map_or(c.dt, |d| hull(d, c.dt)));
            ds = Some(ds.map_or(tangent, |a| hull(a, tangent)));
        }
        let d = dt? * iv(dir) / scale;
        let a = ds?;
        let mid = |v: X| v.map(|p| iv(p.mid()));
        let m = mid(d).cross(mid(a));
        let q = mid(a).cross(m);
        let h = m.cross(mid(d));
        let mut alpha = None;
        let mut norm = None;
        for c in &cells {
            if c.hi <= lo || c.lo >= hi {
                continue;
            }
            for j in 0..3 {
                let tangent = (*c.da.get(j)?) + (*c.dd.get(j)?) * fixed;
                let den = tangent.dot(h);
                if den.lo <= 0. {
                    return None;
                }
                let coeff = tangent.dot(q) / den;
                alpha = Some(alpha.map_or(coeff, |v: I| v.hull(coeff)));
                norm = Some(norm.map_or(den, |v: I| v.hull(den)));
            }
        }
        let tx = q - h * alpha?;
        let aa = norm?;
        let det = tx.dot(d);
        if !det.is_finite() || det.lo <= 0. {
            return None;
        }
        let sy = (h * det - tx * d.dot(h)) / aa;
        let correction = if i == 0
            || i + 8 == len
            || (*k.get(i + 7)?) < interval.min()
            || (*k.get(i + 8)?) > interval.max()
        {
            ratio * iv(speed) * iv(high)
        } else {
            iv(0.)
        };
        let error = gap + leak * iv(speed);
        let tf = tx.norm() + lip * sy.norm();
        let margin = |e: X| -(tx.dot(e)) - lip * iv(sy.dot(e).mag()) - tf * correction;
        let h = margin(e1).lo.min(margin(e2).lo);
        let reach = iv(e1.norm().hi.max(e2.norm().hi)) + correction;
        let bound = ((eps * det + tf * error) / iv(h)) * reach + leak * iv(speed);
        if !bound.is_finite() || h <= 0. || bound.hi > allowed {
            return None;
        }
        worst = worst.max(bound.hi);
    }
    Some(worst)
}

#[cfg(test)]
mod join_tests {
    use super::{I, Point2, RailBounds, iv, with_joins};

    #[test]
    fn a_narrow_wall_is_not_its_first_station() {
        // x = 1/4 + 3y/4 against x = 0. The start lies left of
        // the chart midpoint even though the entire wall lies to
        // the left of the rail. Also reflect and reverse the rail.
        for sign in [1., -1.] {
            let point = |x, y| Point2::new(iv(sign * x), iv(y));
            let (a, b) = (point(0.25, 0.), point(1., 1.));
            for ends in [[a, b], [b, a]] {
                let mut sides = RailBounds::default();
                let x = a.x.hull(b.x);
                for r in [
                    Point2::new(iv(0.).hull(a.x), a.y),
                    Point2::new(iv(0.).hull(b.x), b.y),
                    Point2::new(iv(0.), I::new(0., 1.)),
                ] {
                    sides.include(x, ends, r, iv(0.75)).unwrap();
                }
                let (dir, err) = sides.tighter();
                assert!(dir * sign < 0. && err < 1e-12);
                // A trim beyond the rail has to count on this side.
                sides.include(x, ends, point(1.125, 1.), iv(0.75)).unwrap();
                assert!(sides.tighter().1 >= 0.125);
            }
        }
    }

    #[test]
    fn halfway_across_a_gap_needs_the_full_half_width() {
        // The majorant touches both ends at y = +/- 1 and drops
        // exactly k below the chord at the centre.
        let allowed = with_joins(iv(0.25), iv(1.5), iv(2.));
        assert!(allowed.lo <= 1.75 && allowed.hi >= 1.75);
        assert!(allowed.hi > 1.749 && allowed.hi < 1.751);
    }

    #[test]
    fn a_closed_trim_does_not_double_its_excursion() {
        let allowed = with_joins(iv(0.25), iv(8.), iv(0.));
        assert!(allowed.hi >= 0.25 && allowed.hi < 0.251);
    }

    #[test]
    fn interpolated_support_stays_below_the_join_enclosure() {
        // Dyadic values make the lower witness exact, including
        // both directions of traversal, nonzero gaps and zero slope.
        for k in [0., 0.125, 2., 32.] {
            for gap in [0., 0.25, 4., -0.125_f64, -8.] {
                let bound = with_joins(iv(0.125), iv(k), iv(gap.abs()));
                for i in -32..=32 {
                    let y = f64::from(i) / 4.;
                    for j in 0..=32 {
                        let t = f64::from(j) / 32.;
                        let before = (1. - t) * y.abs() + t * (y - gap).abs();
                        let excess = 0.125 + k * (before - (y - t * gap).abs());
                        assert!(excess <= bound.hi);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod ends;
