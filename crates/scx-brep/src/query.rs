// Written for solidcorex. Apache-2.0.
//! The reads cells serve (research 63 §6.9): a face's accuracy, uv box, box and
//! point-in-face test, an edge's box. Every box is a certified enclosure, grown by the
//! entity's accuracy and the body's resolution, so it holds every point of the exact entity
//! and every place within the resolution of one.

use core::convert::Infallible;

use scx_curve::{AngleAxis, Curve, Curve2, CurveError, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_up};
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::boundary::{Boundary, Enclosed, UvSide};
use crate::cells::{FaceCell, SurfaceBox, UvExtent, curve_box, grown};
use crate::content::{Pay, in_blocks};
use crate::id::ShellId;
use crate::paying::READ_PER_UNIT;
use crate::record::{EdgeGeom, EdgeShape, FaceRecord, FaceSide, LoopRecord, UseGeom, VertexRecord};
use crate::tables::Tables;
use crate::view::{Edge, Face, Finished, Stage, Vertex};

impl LoopRecord {
    /// Whether this loop alone bounds a region from outside on `surface`, proved:
    /// [`FaceRecord::is_bounded_region`] of a face of this one loop. `Some(true)` when the
    /// loop runs counter-clockwise in uv (an outer loop), `Some(false)` when it runs
    /// clockwise (a hole), and `None` when the sign does not show (a sliver whose area is
    /// within the enclosures' width, a loop that does not close in uv). The decision a loop
    /// sampled into a polygon would take from the polygon's area, which a chord's sag can
    /// turn (research 80, EC2). Each call encloses the loop afresh.
    #[must_use]
    pub fn is_outer(&self, surface: &Surface) -> Option<bool> {
        match self.is_outer_paid(surface, |_| Ok::<_, Infallible>(())) {
            Ok(outer) => outer,
            Err(never) => match never {},
        }
    }

    /// [`LoopRecord::is_outer`], with `each` asked before every enclosure of a part of a curved pcurve
    /// (its box, and its area at every refinement), for a caller that pays for the read, bounds it or may
    /// stop it: a thin loop is refined through more than a hundred parts for each piece. `each` is told what
    /// the part comes to against one on a single knot span, by the knots it holds. What is not
    /// asked for goes with the loop's uses and stored poles alone: a few passes over them.
    ///
    /// # Errors
    ///
    /// `each`'s, at once.
    pub fn is_outer_paid<E>(
        &self,
        surface: &Surface,
        mut each: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<bool>, E> {
        let sides = [ShellId::from_raw(0); 2]; // unread by the area
        let face = FaceRecord::new(surface.clone(), sides, vec![self.clone()]);
        let mut ended = None;
        let outer = crate::boundary::is_bounded(&face, &mut |work| match each(work) {
            Ok(()) => true,
            Err(e) => {
                ended = Some(e);
                false
            }
        });
        ended.map_or(Ok(outer), Err)
    }
}

impl FaceRecord {
    /// Whether the loops bound the region from outside, proved: `Some(true)` when their
    /// signed area in uv is positive (the outer loop runs counter-clockwise about the
    /// natural normal, the region is the inside), `Some(false)` when it is negative or there
    /// are no loops (the region is holes in the whole domain), and `None` when the sign does
    /// not show. An importer reads it to tell a face whose `same_sense` disagrees with its
    /// loops, and, one loop at a time, which loop is the outer one. Filled on first read.
    #[must_use]
    pub fn is_bounded_region(&self) -> Option<bool> {
        let b = Boundary::of(self);
        b.is_decided().then(|| b.is_bounded_region())
    }

    /// Where `p` lies against the region the record's loops bound in uv, as
    /// [`Face::contains_uv`] answers it for a face of a body; for a record in no body, such
    /// as one loop being nested while a face is traced. The boundary tree is filled on
    /// first read.
    #[must_use]
    pub fn contains_uv(&self, p: Point2) -> Option<UvSide> {
        Boundary::of(self).side(self, p)
    }

    /// A box outside which [`Self::contains_uv`] answers [`UvSide::Outside`] for
    /// every finite point. Only for a region bounded by its loops, without periodic
    /// lifts. Use the same boxes as the ray test, before clipping to the domain.
    #[must_use]
    pub fn containment_box(&self) -> Option<Extent2d> {
        let hull = self.winding_box()?;
        self.is_bounded_region()?.then_some(hull)
    }

    /// The unclipped enclosure of the boundary used by the winding test, for
    /// either loop direction. A finite point in the surface domain strictly
    /// outside this box has zero winding. For a clockwise loop that point is
    /// in the surrounding region, possibly on the domain edge.
    ///
    /// Returns `None` on periodic surfaces or when the winding test has no
    /// certified box. For a box of the region itself use [`Self::containment_box`].
    #[must_use]
    pub fn winding_box(&self) -> Option<Extent2d> {
        let d = self.surface.domain();
        if d.u.period().is_some() || d.v.period().is_some() {
            return None;
        }
        Boundary::of(self).winding_hull()
    }

    /// [`Self::winding_box`] on a periodic surface too: the box of the boundary where its pcurves
    /// are written, not taken into the domain. A point has zero winding where no lift of it, moved
    /// by whole periods, lies in the box.
    #[doc(hidden)]
    #[must_use]
    pub fn winding_box_of_lifts(&self) -> Option<Extent2d> {
        Boundary::of(self).winding_hull()
    }

    /// The extent the face's region actually reaches in uv, where its loops bound it from
    /// outside: the box of its loops' points and pcurves, each side a coordinate of a point
    /// on them, within a tolerance of `1e-12` times the uv box's largest coordinate (at
    /// least 1) of the true extreme ([`Curve2::extent_over`]: closed form for lines, circles
    /// and ellipses, a certified search otherwise). Unlike `Face::uv_box` it is not an
    /// enclosure (a side may fall short of the true extreme by that tolerance), and it is
    /// filled on first read (a face cell: it reads this record alone, so a write resets it). Where the region is not proved bounded by its loops (holes in
    /// the whole domain, an undecided sign), it is `Face::uv_box`; `None` where that is
    /// or a pcurve's extent cannot be found.
    ///
    /// [`Curve2::extent_over`]: scx_curve::Curve2::extent_over
    #[must_use]
    pub fn uv_extent(&self) -> Option<Extent2d> {
        UvExtent::of(self).0
    }

    /// [`FaceRecord::uv_extent`] grown by its tolerance on every side, within
    /// [`Face::uv_box`]: an enclosure of the face's region, as tight as the extent. The uv box
    /// holds the pcurves' enclosures, which may pass the region far (a circle charted on a
    /// cylinder through turned frames: 16 times the width of a 4e-3 strip, `PF2716`); this
    /// holds the region's own points. `None` where the extent is.
    #[must_use]
    pub fn uv_enclosure(&self) -> Option<Extent2d> {
        self.enclose_extent(self.uv_extent()?)
    }

    fn enclose_extent(&self, extent: Extent2d) -> Option<Extent2d> {
        let loose = Boundary::of(self).uv_box()?;
        extent.expanded(extent_tol(loose))?.intersect(loose)
    }

    /// The record's boundary, `charge` told of its work ([`Face::uv_box_by`]).
    fn boundary_by<E>(&self, mut charge: impl FnMut(u64) -> Result<(), E>) -> Result<&Boundary, E> {
        let slot = Boundary::slot(&self.cells);
        if let Some(made) = slot.get() {
            if made.work() > 0 {
                charge(made.work() as u64)?;
            }
            return Ok(made);
        }
        let made = Boundary::made_by(self, self.cells.seed(), |w| charge(w as u64))?;
        // A concurrent reader can only have stored the same boundary.
        Ok(slot.get_or_init(|| Box::new(made)))
    }

    /// Reads the record's region, `pay` asked before each step of it ([`Face::read_region_within`]).
    pub(crate) fn region_by<E>(&self, mut pay: impl FnMut(u64) -> Result<(), E>) -> Result<(), E> {
        for u in self.loops.iter().flat_map(|l| &l.uses) {
            pay(crate::boundary::outline_work(&u.geom) as u64)?;
        }
        pay(crate::boundary::undone_work(self) as u64)?;
        self.boundary_by(pay).map(|_| ())
    }

    /// [`Face::read_region_within`] of the record.
    pub(crate) fn region_within(&self, budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
        self.region_by(|units| {
            stop.check()?;
            // a boundary read before is asked for whole: it ends at the unit a first read ends at
            budget.charge(units.min(budget.remaining().saturating_add(1)))?;
            Ok(())
        })
    }

    /// A cache hit must fail at the same unit as a cold search, even
    /// when the remaining grant covers only part of the recorded work.
    fn extent_within(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, CurveError> {
        stop.check()?;
        let slot = UvExtent::slot(&self.cells);
        if let Some(value) = slot.get() {
            // Even charge(0) fails on an already overdrawn budget.
            // A closed-form cold read never charges it at all.
            if value.1 != 0 {
                budget.charge(value.1.min(budget.remaining().saturating_add(1)))?;
            }
            return Ok(value.0);
        }
        let before = budget.used();
        let extent = self.find_uv_extent(budget, stop)?;
        // A saturated counter cannot tell us the cost to replay.
        if budget.used() == u64::MAX {
            return Ok(extent);
        }
        // A concurrent reader can only have stored the same completed search.
        Ok(slot
            .get_or_init(|| Box::new(UvExtent(extent, budget.used() - before)))
            .0)
    }

    /// [`FaceRecord::uv_extent`]'s value, found from the record's boundary.
    pub(crate) fn find_uv_extent(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, CurveError> {
        let b = Boundary::of(self);
        let Some(loose) = b.uv_box() else {
            return Ok(None);
        };
        if !(b.is_decided() && b.is_bounded_region()) {
            return Ok(Some(loose));
        }
        let tol = extent_tol(loose);
        let mut out: Option<Extent2d> = None;
        for (lp, l) in self.loops.iter().enumerate() {
            // A loop whose box lies within the extent found so far cannot widen it: a hole, once
            // the outline is read.
            // perf: a box test for each such hole, in place of a search along each of its pcurves
            // (#2478).
            if out
                .zip(b.loop_box(lp))
                .is_some_and(|(o, bx)| o.union(bx) == o)
            {
                continue;
            }
            for u in &l.uses {
                let Some(e) = (match &u.geom {
                    UseGeom::Pcurve { curve, interval } => curve.extent_over_within(
                        interval.min(),
                        interval.max(),
                        tol,
                        budget,
                        stop,
                    )?,
                    UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y),
                }) else {
                    return Ok(None);
                };
                out = Some(out.map_or(e, |o| o.union(e)));
            }
        }
        Ok(out.and_then(|o| o.intersect(loose)))
    }
}

impl UseGeom {
    /// Enclose the use even beyond the surface's ends. On a turn the
    /// unwrapped arc parameter and the other, affine coordinate are both
    /// monotone (as in `stays`). Enclose the ends separately: over a
    /// quarter, bounding the sine and cosine of the same angle separately
    /// can put the trim well past a spindle's end (#798). A single arc
    /// or half turn can run past a pole on its continuation.
    fn whole_image(&self) -> Point2<Ivl> {
        match self {
            Self::Point(p) => Point2::new(Ivl::from(p.x), Ivl::from(p.y)),
            Self::Pcurve {
                curve: Curve2::AngleLine(line),
                interval,
            } if line.arcs().is_turn() => {
                let [a, b] =
                    [interval.min(), interval.max()].map(|t| line.point_over(Ivl::from(t)));
                Point2::new(a.x.hull(b.x), a.y.hull(b.y))
            }
            Self::Pcurve { curve, interval } => curve.enclose_over(interval.min(), interval.max()),
        }
    }

    /// How many control points the enclosure of the use reads, its own or those of the curve on the chart: what a
    /// caller pays for before the first read of the face's box ([`Face::uv_box`]).
    #[must_use]
    pub fn stored_points(&self) -> u64 {
        #[cfg(test)]
        tests::count();
        let Self::Pcurve { curve, .. } = self else {
            return 0;
        };
        let points = match curve {
            Curve2::Nurbs(c) => c.points().len(),
            Curve2::OnChart(c) => match c.curve() {
                Curve::Nurbs(n) => n.points().len(),
                _ => 0,
            },
            _ => 0,
        };
        points as u64
    }

    /// Whether the whole of the use's image in uv is proved at `knot` or on one side of it along
    /// `axis`: `above` it or below. A line is read at its two ends and a NURBS curve by its
    /// control points (it lies in their hull), on the stored numbers with no rounding
    /// ([`Expansion`]); an angle line is read at its two ends too ([`scx_curve::AngleLine2::stays`]: exactly in
    /// its affine coordinate and at a break of its arcs); any other kind by its enclosure.
    ///
    /// A rational curve is `sum N_i q_i / sum N_i w_i` of its stored homogeneous points `q_i`, so
    /// with positive weights it stays where every `q_i - knot w_i` does. Its points `P_i` do not
    /// tell: `q_i = P_i w_i` and `P_i = q_i / w_i` are rounded, and a curve whose points are all
    /// on the knot can cross it.
    #[must_use]
    pub fn stays(&self, axis: ParamAxis, knot: f64, above: bool) -> bool {
        let Ok(stays) = self.stays_by(axis, knot, above, &mut |_| Ok::<_, Infallible>(()));
        stays
    }

    /// [`UseGeom::stays`], told by `charge` how many weights, control points or spans it reads next,
    /// at most [`READ_AT_ONCE`] and one more; its error ends the read. A chart's spline whose knots
    /// crowd on the pcurve's parameter, so that a part of it takes in more, is not read and not said to
    /// stay.
    fn stays_by<E>(
        &self,
        axis: ParamAxis,
        knot: f64,
        above: bool,
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<bool, E> {
        let along = |x: f64, y: f64| match axis {
            ParamAxis::U => x,
            ParamAxis::V => y,
        };
        let side = |s: i32| if above { s >= 0 } else { s <= 0 };
        // The sign of a difference of two finite stored coordinates
        // is exactly their order. Only computed coordinates such as
        // affine evaluations or a weighted knot need expansions.
        let ordered = |x: f64| if above { x >= knot } else { x <= knot };
        let near = |x: &Expansion| side(x.sub(&Expansion::of(knot)).sign());
        let (curve, over) = match self {
            Self::Point(p) => return Ok(near(&Expansion::of(along(p.x, p.y)))),
            Self::Pcurve { curve, interval } => (curve, *interval),
        };
        match curve {
            Curve2::Line(l) => {
                let (o, d) = (l.origin(), l.direction());
                let (o, d) = (
                    Expansion::of(along(o.x, o.y)),
                    Expansion::of(along(d.x, d.y)),
                );
                return Ok([over.min(), over.max()]
                    .iter()
                    .all(|t| near(&o.add(&d.mul(&Expansion::of(*t))))));
            }
            Curve2::Nurbs(c)
                if c.domain().min() <= over.min()
                    && over.max() <= c.domain().max()
                    && match c.weights() {
                        None => true,
                        Some(w) => all_by(w, charge, |w| *w > 0.0)?,
                    } =>
            {
                return match c.weighted_points().zip(c.weights()) {
                    None => all_by(c.points(), charge, |p| ordered(along(p[0], p[1]))),
                    Some((q, w)) => {
                        for (q, w) in q.chunks(READ_AT_ONCE).zip(w.chunks(READ_AT_ONCE)) {
                            charge(q.len() as u64)?;
                            if !q.iter().zip(w).all(|(q, w)| {
                                if *w == 1.0 {
                                    return ordered(along(q[0], q[1]));
                                }
                                let on = Expansion::of(knot).mul(&Expansion::of(*w));
                                side(Expansion::of(along(q[0], q[1])).sub(&on).sign())
                            }) {
                                return Ok(false);
                            }
                        }
                        Ok(true)
                    }
                };
            }
            Curve2::AngleLine(l) => {
                let along = match axis {
                    ParamAxis::U => AngleAxis::U,
                    ParamAxis::V => AngleAxis::V,
                };
                return Ok(l.stays(along, over, knot, above));
            }
            _ => {}
        }
        // by its enclosure, so many spans of a spline at once
        let (knots, shift, chart) = match curve {
            Curve2::Nurbs(c) => (c.knots(), ParamShift::NONE, None),
            Curve2::OnChart(c) => match c.curve() {
                Curve::Nurbs(n) => (n.knots(), c.shift(), Some(c)),
                _ => (&[][..], ParamShift::NONE, None),
            },
            _ => (&[][..], ParamShift::NONE, None),
        };
        // a chart's part reads a span or so more at its ends, where its shift is taken back
        let batch = chart.map_or(READ_AT_ONCE, |_| READ_AT_ONCE / 2);
        let mut inner = knots
            .get(
                knots.partition_point(|&k| shift.apply(k) <= over.min())
                    ..knots.partition_point(|&k| shift.apply(k) < over.max()),
            )
            .unwrap_or_default();
        let mut from = over.min();
        loop {
            let (some, more) = inner.split_at(inner.len().min(batch));
            let to = match some.last() {
                Some(&k) if !more.is_empty() => shift.apply(k),
                _ => over.max(),
            };
            if to > from || from == over.min() {
                let spans = chart.map_or(some.len() + 1, |c| c.spans_over(from, to));
                if spans > READ_AT_ONCE + 1 {
                    return Ok(false);
                }
                charge(spans as u64)?;
                let p = curve.enclose_over(from, to);
                let x = match axis {
                    ParamAxis::U => p.x,
                    ParamAxis::V => p.y,
                };
                if !(if above { x.lo >= knot } else { x.hi <= knot }) {
                    return Ok(false);
                }
            }
            if more.is_empty() {
                return Ok(true);
            }
            (inner, from) = (more, to);
        }
    }

    /// How far at most the use's image in uv runs past `knot` along `axis` (it is asked to be `above` it, or
    /// below), where that is no more than `most`: zero where [`UseGeom::stays`] proves it, else the
    /// greatest excess of its enclosure over parts of its interval, halved where a part's is over `most`.
    /// `None` where a part runs further, or is not enclosed so close down to neighbouring parameters or
    /// in 512 parts. With `most` zero it is a proof that the use stays, finer than the whole's enclosure.
    #[must_use]
    pub fn overrun(&self, axis: ParamAxis, knot: f64, above: bool, most: f64) -> Option<f64> {
        if self.stays(axis, knot, above) {
            return Some(0.0);
        }
        // how far past the knot a stretch of the axis reaches, at least and at most
        let past = |x: Ivl| {
            let d = if above {
                Ivl::from(knot) - x
            } else {
                x - Ivl::from(knot)
            };
            (d.lo, d.hi)
        };
        let along = |p: Point2<Ivl>| match axis {
            ParamAxis::U => p.x,
            ParamAxis::V => p.y,
        };
        let (curve, over) = match self {
            Self::Point(p) => {
                let far = past(along(Point2::new(p.x.into(), p.y.into()))).1;
                return (far <= most).then_some(far.max(0.0));
            }
            Self::Pcurve { curve, interval } => (curve, *interval),
        };
        let (mut parts, mut worst) = (vec![(over.min(), over.max())], 0.0_f64);
        for _ in 0..512 {
            let Some((a, b)) = parts.pop() else {
                return Some(worst);
            };
            let (least, far) = past(along(curve.enclose_held_over(a, b)));
            if far <= most {
                worst = worst.max(far);
                continue;
            }
            let m = 0.5 * (a + b);
            if least > most || !(a < m && m < b) {
                return None;
            }
            parts.extend([(a, m), (m, b)]);
        }
        None
    }
}

/// How many of a pcurve's stored numbers, or knots inside a part of its spline (so one span more), are
/// read between two charges ([`Face::uv_reach_by`]).
const READ_AT_ONCE: usize = 256;

/// No meter, for a read that nobody pays for ([`Face::net_cover_past_by`]).
const UNPAID: Option<fn(u64) -> Result<(), Infallible>> = None;

/// Whether `holds` holds of every one of `all`, each batch of them charged before it is read.
fn all_by<T, E>(
    all: &[T],
    charge: &mut impl FnMut(u64) -> Result<(), E>,
    holds: impl Fn(&T) -> bool,
) -> Result<bool, E> {
    for some in all.chunks(READ_AT_ONCE) {
        charge(some.len() as u64)?;
        if !some.iter().all(&holds) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How far a side of [`FaceRecord::uv_extent`] may fall short of the true extreme: `1e-12`
/// times the largest coordinate of the uv box `loose` (at least 1), the extent search's
/// tolerance ([`scx_curve::Curve2::extent_over`]).
fn extent_tol(loose: Extent2d) -> f64 {
    let scale = [loose.min().x, loose.min().y, loose.max().x, loose.max().y]
        .iter()
        .fold(1.0_f64, |m, c| m.max(c.abs()));
    1e-12 * scale
}

/// The part `[from, to]` of a net's direction as a stretch of the net's own parameters, along
/// `axis`, and how far its continuation past an open end leaves the control points' hull and the
/// net: see [`Face::net_cover_past`]. The second is `(1 + 2t)^p - 1` rounded up, `p` the degree and
/// `t` how far past in parts of the last span kept.
fn on_net(net: &NurbsSurface<3>, axis: ParamAxis, [from, to]: [f64; 2]) -> Option<([f64; 2], f64)> {
    let (domain, knots) = (net.domain(), net.knots(axis));
    let [lo, hi] = match axis {
        ParamAxis::U => [domain.x_min(), domain.x_max()],
        ParamAxis::V => [domain.y_min(), domain.y_max()],
    };
    if from >= lo && to <= hi {
        return Some(([from, to], 0.0));
    }
    if net.period(axis).is_some() {
        return Some(([lo, hi], 0.0));
    }
    let (a, b) = (from.max(lo), to.min(hi));
    let first = knots.iter().find(|&&k| k > lo)?.min(b) - lo;
    let last = hi - knots.iter().rev().find(|&&k| k < hi)?.max(a);
    // Finite knots can lie further apart than the number range. Over such a span any share would
    // read as nothing, so it is declined.
    let share = |over: f64, span: f64| {
        let over = over.max(0.0);
        let share = over / span;
        (span > 0.0 && span.is_finite() && over.is_finite() && share.is_finite()).then_some(share)
    };
    // It runs past, so this is over 0: a share that rounds to nothing or to a subnormal is
    // raised to the least normal number, which is over it.
    let t = share(lo - from, first)?
        .max(share(to - hi, last)?)
        .max(f64::MIN_POSITIVE);
    // the mean value of the power's slope, at most its last: no digits lost for a small `t`
    let p = net.degree(axis);
    #[allow(clippy::cast_precision_loss)]
    let slope = (1..p).fold(2.0 * p as f64, |x, _| x * (1.0 + 2.0 * t));
    Some(([a, b], slope * t * (1.0 + 1e-12)))
}

/// The plane that the net `net` of `s` lies in over `cover`, as [`Face::outward_flat`] reads it, for a face
/// that runs on past it by `past`; the normal is the net's own.
fn flat_over<E>(
    (s, net): (&Surface, &NurbsSurface<3>),
    (cover, past): (Extent2d, f64),
    res: Resolution,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<(Point3, Vec3)>, E> {
    let (lo, hi) = (cover.min(), cover.max());
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let Some(n) = s.normal(mid, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let (at, n) = (s.point(mid), n.as_vec());
    // the points' heights are twice this apart at most
    let near = 1e-3 * res.zone().mm() / (1.0 + 2.0 * past);
    let on = |[x, y, z]: [f64; 3], w: f64| {
        w > 0.0 && (Vec3::new(x, y, z) - at.to_vec() * w).dot(n).abs() <= near * w
    };
    let flat = match (net.weighted_points(), net.weights()) {
        (Some(p), Some(w)) => {
            let (p, w) = (p.points().chunks(READ_AT_ONCE), w.points());
            let mut flat = true;
            for (p, w) in p.zip(w.chunks(READ_AT_ONCE)) {
                charge(p.len() as u64)?;
                flat = p.iter().zip(w).all(|(&p, &w)| on(p, w));
                if !flat {
                    break;
                }
            }
            flat
        }
        _ => all_by(net.points().points(), &mut charge, |&p| on(p, 1.0))?,
    };
    Ok(flat.then_some((at, n)))
}

/// The plane `surface` lies in, by a point of it and its unit normal: its own, or the one its net lies in
/// over the whole of its domain, by the rule of [`Face::outward_flat`]. For a surface that is not on a face
/// yet, as a draft's before it is put in; a face is read by that. `None` for one that is not flat so.
///
/// `charge` is told before each read how many control points of a net it takes; a plane costs nothing.
///
/// # Errors
///
/// The one `charge` gives, which ends the read: it says nothing of whether the surface is flat.
// perf: a net's control points, read once until one stands off.
pub fn flat_surface_by<E>(
    surface: &Surface,
    res: Resolution,
    charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<(Point3, Vec3)>, E> {
    match surface {
        Surface::Plane(p) => Ok(Some((p.frame().origin(), p.frame().z().as_vec()))),
        Surface::Nurbs(net) => flat_over((surface, net), (net.domain(), 0.0), res, charge),
        _ => Ok(None),
    }
}

impl Face<'_> {
    /// Parameters of the face's net, inside its domain, over which the net holds the whole face:
    /// what a caller has to read the control points of to speak of the face (they enclose it
    /// where no weight is under zero). `None` for a face on no net, and for one that runs on past
    /// an open end of its net, however little: there the net goes on as its last span's
    /// polynomial, which leaves the hull ([`Face::net_cover_past`] bounds by how much). A face that
    /// crosses the cut of a direction with a period gets the whole of it.
    #[must_use]
    pub fn net_cover(self) -> Option<Extent2d> {
        let (uv, past) = self.net_cover_past()?;
        (past == 0.0).then_some(uv)
    }

    /// [`Face::net_cover`], cut to the net's domain where the face runs on past an open end, and
    /// how far the face is then from the net over it at most, as a share of the diameter of the
    /// control points there: 0 only where it does not run past, or past the cut of a direction with
    /// a period.
    ///
    /// The uv box and [`Face::uv_cover`] do not tell: both are cut to the domain's open ends. A
    /// loop written on an end passes it by a rounding, and a finished body may run on past one by
    /// as much as its use's bound, a zone where none is recorded, which can be many times the
    /// net's last span. A loop on the end whose box is only loose does not pass it
    /// ([`UseGeom::stays`]).
    ///
    /// Past the end by `t` of its last span a polynomial of degree `p` is its last span's control
    /// points weighed by Bernstein's polynomials at `1 + t`, which sum to 1 and in size to
    /// `(1 + 2t)^p`. The difference to the net's point at the end weighs them by numbers that sum
    /// to 0 and in size to at most `N = (1 + 2t)^p - 1` in all, so it is at most `N / 2` of their
    /// diameter; past ends of both directions `1 + N` is the two sizes' product. Over a net with
    /// weights, the largest `r` times the least, it is `N r / (1 - N r)`; `None` where that is over 1.
    ///
    /// perf: the loops' stored numbers read once for a side cut to an open end, and the weights
    /// where one is passed.
    #[must_use]
    pub fn net_cover_past(self) -> Option<(Extent2d, f64)> {
        let mut unpaid = UNPAID;
        let Ok(cover) = self.net_cover_past_by(&mut unpaid);
        cover
    }

    /// [`Face::net_cover_past`] for a caller that pays for it or may stop it: `charge` is told before each read
    /// how much it is, as [`Face::outward_flat_by`] tells it but for the control points, which are not read. A
    /// face on no net costs nothing. The sum is the same whether an earlier read has filled the loops' box or not.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the read.
    pub fn net_cover_past_within<E>(
        self,
        charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<(Extent2d, f64)>, E> {
        self.net_cover_past_by(&mut Some(charge))
    }

    /// [`Face::net_cover_past`], with `meter` told how much it reads next, as [`Face::uv_reach_by`] does; its
    /// error ends the read. The loops' box is paid for before it is asked for, whether an earlier read
    /// has filled it or not: 1 for each use, and the control points of its pcurve, then what [`Face::uv_box_by`]
    /// tells.
    ///
    /// perf: with no meter those are not counted, so a box that is filled and not cut is read off.
    fn net_cover_past_by<E, F: FnMut(u64) -> Result<(), E>>(
        self,
        meter: &mut Option<F>,
    ) -> Result<Option<(Extent2d, f64)>, E> {
        let Surface::Nurbs(net) = self.surface() else {
            return Ok(None);
        };
        if let Some(charge) = meter {
            for u in self.uses() {
                charge(1 + u.geom().stored_points())?;
            }
            self.uv_box_by(&mut *charge)?;
        }
        let mut charge = |n| meter.as_mut().map_or(Ok(()), |m| m(n));
        let Some(reach) = self.uv_reach_by(&mut charge)? else {
            return Ok(None);
        };
        let on = || {
            let (u, nu) = on_net(net, ParamAxis::U, [reach.x_min(), reach.x_max()])?;
            let (v, nv) = on_net(net, ParamAxis::V, [reach.y_min(), reach.y_max()])?;
            let uv = Extent2d::from_bounds(u[0], v[0], u[1], v[1])?;
            Some((uv, nu * (1.0 + nv) + nv))
        };
        let Some((uv, size)) = on() else {
            return Ok(None);
        };
        if size == 0.0 {
            return Ok(Some((uv, 0.0)));
        }
        let past = match net.weights() {
            None => 0.5 * size,
            Some(w) => {
                let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
                for some in w.points().chunks(READ_AT_ONCE) {
                    charge(some.len() as u64)?;
                    for &w in some {
                        (least, most) = (least.min(w), most.max(w));
                    }
                }
                // The ratio first: it is 1 or more, whatever the weights' common scale. `size` times
                // a small weight can round to nothing.
                let share = size * ((most / least) * (1.0 + 1e-12));
                if !(least > 0.0 && share <= 0.5) {
                    return Ok(None);
                }
                share / (1.0 - share)
            }
        };
        Ok(past.is_finite().then_some((uv, past * (1.0 + 1e-12))))
    }

    /// The plane the face lies in, by a point of it and its unit normal out of the solid: its
    /// own, or the one its net lies in. A net with no weight under zero lies in the hull of its
    /// control points over its own parameters, and every one of them is read, as it is stored,
    /// within a thousandth of the zone of the plane, or so much nearer that the face is too where it
    /// runs on past its net ([`Face::net_cover_past`]); the normal is the net's own in the middle of
    /// the face. `None` for a face that is not flat so, or has solid on both sides or on neither.
    // perf: a net's control points, read once until one stands off.
    #[must_use]
    pub fn outward_flat(self) -> Option<(Point3, Vec3)> {
        let Ok(flat) = self.outward_flat_with(UNPAID);
        flat.map(|(at, n, _)| (at, n))
    }

    /// [`Face::outward_flat`], and how far the face runs on past its net ([`Face::net_cover_past`]; 0 on a plane):
    /// that is read for the plane already, and to read it again costs the loops' stored numbers once more.
    ///
    /// `charge` is told before each read how much it is. A plane costs nothing. A net costs 1 for each use of the
    /// face and the control points of its pcurve, for the loops' box, and what [`Face::uv_box_by`] tells of finding it;
    /// what [`Face::uv_reach_by`] tells; and the net's own weights, where the face runs on past it, and control points. All that is the same whether an earlier read has
    /// filled the box or not.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the read: it says nothing of whether the face is flat.
    pub fn outward_flat_by<E>(
        self,
        charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<(Point3, Vec3, f64)>, E> {
        self.outward_flat_with(Some(charge))
    }

    fn outward_flat_with<E, F: FnMut(u64) -> Result<(), E>>(
        self,
        mut meter: Option<F>,
    ) -> Result<Option<(Point3, Vec3, f64)>, E> {
        let solid = |side| self.shell(side).region().is_solid();
        let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => 1.0,
            (true, false) => -1.0,
            _ => return Ok(None),
        };
        let (at, n, past) = match self.surface() {
            Surface::Plane(p) => (p.frame().origin(), p.frame().z().as_vec(), 0.0),
            s @ Surface::Nurbs(net) => {
                let Some((over, body)) = self.net_cover_past_by(&mut meter)?.zip(self.at.body)
                else {
                    return Ok(None);
                };
                let charge = |n| meter.as_mut().map_or(Ok(()), |m| m(n));
                let Some((at, n)) = flat_over((s, net), over, body.resolution, charge)? else {
                    return Ok(None);
                };
                (at, n, over.1)
            }
            _ => return Ok(None),
        };
        Ok(Some((at, n * sign, past)))
    }
}

impl<S: Stage> Face<'_, S> {
    /// [`Face::uv_cover`] of a face on a net, not cut where the face runs on past an open end: a
    /// box holding all of the face, for a caller that reads the net's continuation there. `None`
    /// for a face on no net.
    ///
    /// perf: the loops' stored numbers read once for a side cut to an open end.
    #[must_use]
    pub fn net_reach(self) -> Option<Extent2d> {
        let Surface::Nurbs(_) = self.surface() else {
            return None;
        };
        let Ok(reach) = self.uv_reach_by(|_| Ok::<_, Infallible>(()));
        reach
    }

    /// A box of uv that holds all of the face, on any surface: [`Face::uv_box`], but where that is cut
    /// to an open end or at a net's period, a side stays on the cut only if every use is proved on the
    /// near side of it ([`UseGeom::stays`]), and is the loops' own enclosure otherwise. The box that
    /// the face is stored with is over the uv box, so where the two differ it may not hold the face.
    /// `None` where the uv box is.
    ///
    /// `charge` is told before each read how much it is: 1 for each use at each side that was cut,
    /// and the weights, control points and spans of its pcurve, some hundreds at once. A side that was
    /// not cut costs nothing.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the read.
    pub fn uv_reach_by<E>(
        self,
        mut charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Extent2d>, E> {
        let (Some(cut), Some(whole)) = (self.uv_box(), self.uv_uncut()) else {
            return Ok(None);
        };
        let mut side = |axis, cut: f64, whole: f64, above| {
            if cut == whole {
                return Ok(cut);
            }
            for u in self.uses() {
                charge(1)?;
                if !u.geom().stays_by(axis, cut, above, &mut charge)? {
                    return Ok(whole);
                }
            }
            Ok(cut)
        };
        let (u, v) = (ParamAxis::U, ParamAxis::V);
        Ok(Extent2d::from_bounds(
            side(u, cut.x_min(), whole.x_min(), true)?,
            side(v, cut.y_min(), whole.y_min(), true)?,
            side(u, cut.x_max(), whole.x_max(), false)?,
            side(v, cut.y_max(), whole.y_max(), false)?,
        ))
    }

    /// Whether [`Face::uv_box`] has been read, so that reading it again costs nothing: for a test that a
    /// caller pays for the first read before it makes it.
    #[doc(hidden)]
    #[must_use]
    pub fn uv_box_is_read(self) -> bool {
        self.rec.cells.has_boundary()
    }

    /// A box holding the face's region in uv: the hull of its loops when it has an outer
    /// loop, one window of its surface's domain when it is holes in the whole domain, and
    /// `None` when that is unbounded or a pcurve cannot be enclosed. Filled on first read.
    #[must_use]
    pub fn uv_box(self) -> Option<Extent2d> {
        Boundary::of(self.rec).uv_box()
    }

    /// Pays for reading the face's region ([`Face::uv_box`], [`Face::contains_uv`],
    /// [`Face::side_of_cell`]) and fills what those keep, so that the reads after it are short: the
    /// passes over its uses and their stored points, then each enclosure of a part of a pcurve as
    /// [`Face::uv_box_by`] tells it. The sum is the same whether or not an earlier read has filled it.
    /// `stop` is polled before each; an interrupted read keeps nothing.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] or [`CurveError::Stopped`] if interrupted.
    pub fn read_region_within(self, budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
        self.rec.region_within(budget, stop)
    }

    /// [`Face::uv_box`] for a caller that pays for it or may stop it: the boundary it is read from is
    /// what every other read of the face's uv starts with, and on a thin loop of many curves its area
    /// takes hundreds of enclosures a curve before its sign shows.
    ///
    /// `charge` is told before each enclosure of a part of a curved pcurve what it comes to, 1 for a
    /// part on a single knot span. A boundary read before, by any read, is charged whole at once: the
    /// sum is the same. The rest is not told: a few passes over the uses and their stored poles.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the read; nothing of the boundary is kept then.
    pub fn uv_box_by<E>(
        self,
        charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Extent2d>, E> {
        Ok(self.rec.boundary_by(charge)?.uv_box())
    }

    /// [`Face::uv_box`] for a caller that proves something of the whole face from it: nothing
    /// of the face is left out at the cut of a closed net. The uv box takes off what passes the
    /// cut by a rounding's bar, and that bar grows with the parameters: on a net of period 1
    /// whose knots stand about `2^45` it is 1/32, and a face that really runs that far past the
    /// cut lost its end there (row `PF7782`). Here a side is put on the cut only where every use
    /// is proved on the near side of it ([`UseGeom::stays`]; the joins between uses are then
    /// too), and is the loops' own enclosure otherwise.
    ///
    /// perf: the loops' stored numbers read once for a side the uv box took back, nothing for
    /// any other face.
    #[must_use]
    pub fn uv_cover(self) -> Option<Extent2d> {
        let b = Boundary::of(self.rec);
        let (cut, whole) = (b.uv_box()?, b.uncut_box(self.rec)?);
        let domain = self.rec.surface.domain();
        let side = |axis, d: ParamDomain, (cut, whole): (f64, f64), above| {
            let took = matches!(d, ParamDomain::Periodic { .. }) && cut != whole;
            if took && !self.uses().all(|u| u.geom().stays(axis, cut, above)) {
                whole
            } else {
                cut
            }
        };
        let (u, v) = (ParamAxis::U, ParamAxis::V);
        Extent2d::from_bounds(
            side(u, domain.u, (cut.x_min(), whole.x_min()), true),
            side(v, domain.v, (cut.y_min(), whole.y_min()), true),
            side(u, domain.u, (cut.x_max(), whole.x_max()), false),
            side(v, domain.v, (cut.y_max(), whole.y_max()), false),
        )
    }

    /// [`Face::uv_box`] before it is cut to the surface's domain: the loops' own enclosure, with
    /// what of it lies past an end or a cut, whether the loops pass it or only their rounding does.
    /// For a caller that charges a bound for the part past an end.
    #[must_use]
    pub fn uv_uncut(self) -> Option<Extent2d> {
        Boundary::of(self.rec).uncut_box(self.rec)
    }

    /// [`Face::uv_cover`] with nothing of the face left out past an open end of its surface
    /// either, where the surface runs on by its end piece: every other box of a face is cut to
    /// its surface's domain. A side is on an end only where every use is proved on the near side
    /// of it ([`UseGeom::stays`]; the face lies within its loops), and is the loops' own
    /// enclosure otherwise, so a box that passes an end is a face that may (rows `PF7720`,
    /// `PF8713`). `None` where there is no box or a loop is not enclosed.
    ///
    /// perf: at a face that reaches an open end its loops' stored numbers read once, and their
    /// enclosures once more where one is not proved to stay; nothing for any other face.
    #[must_use]
    pub fn uv_whole(self) -> Option<Extent2d> {
        let over = self.uv_cover()?;
        let domain = self.rec.surface.domain();
        let side = |axis: ParamAxis, d: ParamDomain, lo: f64, hi: f64| {
            let ParamDomain::Bounded(d) = d else {
                return Some((lo, hi));
            };
            let on = |k: f64, above: bool| self.uses().all(|u| u.geom().stays(axis, k, above));
            let below = lo <= d.min() && !on(d.min(), true);
            let above = hi >= d.max() && !on(d.max(), false);
            if !below && !above {
                return Some((lo, hi));
            }
            let reach = self.uses().try_fold(Ivl::new(lo, hi), |all, u| {
                let p = u.geom().whole_image();
                let x = match axis {
                    ParamAxis::U => p.x,
                    ParamAxis::V => p.y,
                };
                (x.lo.is_finite() && x.hi.is_finite()).then(|| all.hull(x))
            })?;
            Some((
                if below { reach.lo } else { lo },
                if above { reach.hi } else { hi },
            ))
        };
        let (u0, u1) = side(ParamAxis::U, domain.u, over.x_min(), over.x_max())?;
        let (v0, v1) = side(ParamAxis::V, domain.v, over.y_min(), over.y_max())?;
        Extent2d::from_bounds(u0, v0, u1, v1)
    }

    /// The extent the face's region actually reaches in uv: [`FaceRecord::uv_extent`].
    #[must_use]
    pub fn uv_extent(self) -> Option<Extent2d> {
        self.rec.uv_extent()
    }

    /// An enclosure of the face's region as tight as its extent: [`FaceRecord::uv_enclosure`].
    #[must_use]
    pub fn uv_enclosure(self) -> Option<Extent2d> {
        self.rec.uv_enclosure()
    }

    /// [`Face::uv_enclosure`] charging one unit per extent search cell,
    /// including on cache hits. An interrupted search is never cached.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] or [`CurveError::Stopped`] if interrupted.
    pub fn uv_enclosure_within(
        self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, CurveError> {
        Ok(self
            .rec
            .extent_within(budget, stop)?
            .and_then(|e| self.rec.enclose_extent(e)))
    }

    /// Whether the face's region is proved: its loops' signed area (enclosed, refined
    /// until its sign shows) decides which side of them the face lies on. Unproved for a
    /// loop that does not close in uv or a sliver whose area the enclosures cannot sign;
    /// [`Face::contains_uv`] then answers `None` everywhere. Filled on first read.
    #[must_use]
    pub fn is_region_proved(self) -> bool {
        Boundary::of(self.rec).is_decided()
    }

    /// Where `p` lies against the face's region in uv: inside, outside, or near the
    /// boundary, as the pcurves' enclosures prove. `None` when they cannot tell (a loop
    /// whose orientation does not show, a point level with a vertex on every ray tried).
    /// The boundary tree is filled on first read.
    #[must_use]
    pub fn contains_uv(self, p: Point2) -> Option<UvSide> {
        Boundary::of(self.rec).side(self.rec, p)
    }

    /// [`Face::contains_uv`] for a caller that pays for it or may stop it: `charge` is told before each step
    /// of the look what it comes to, each loop's part of the boundary and each part of a pcurve enclosed near
    /// the point. The answer is the same.
    ///
    /// The boundary itself is not told: where no read has filled it yet, this fills it first, whole and
    /// before `charge` is asked at all. A caller with a budget or a stop calls
    /// [`Face::read_region_within`] before.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the look.
    pub fn contains_uv_by<E>(
        self,
        p: Point2,
        mut charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        Boundary::of(self.rec).side_by(self.rec, p, &mut charge)
    }
}

impl<'a, S: Stage> Face<'a, S> {
    /// Where the whole of the uv box `cell` lies against the face's region:
    /// [`UvSide::Outside`] or [`UvSide::Inside`] only when no piece of the boundary can
    /// reach the cell and the pcurves' enclosures show the side, else [`UvSide::Near`]
    /// (the cell may meet the boundary); `None` when they cannot tell (see
    /// [`Face::contains_uv`]). A cell proved `Outside` holds no point of the face.
    #[must_use]
    pub fn side_of_cell(self, cell: Extent2d) -> Option<UvSide> {
        Boundary::of(self.rec).side_cell(self.rec, cell)
    }

    /// [`Face::side_of_cell`] for a caller that pays for it or may stop it, as [`Face::contains_uv_by`]
    /// pays for a point: `charge` is told before each step of the look what it comes to. The answer is
    /// the same, and [`Face::read_region_within`] pays for the boundary before it.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the look.
    pub fn side_of_cell_by<E>(
        self,
        cell: Extent2d,
        mut charge: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        Boundary::of(self.rec).side_cell_by(self.rec, cell, &mut charge)
    }

    /// [`Face::side_of_cell`] (and [`Face::contains_uv`]) for many cells and points, the
    /// pcurves' enclosures each query works out kept for the next ([`CellSides`]).
    #[must_use]
    pub fn cell_sides(self) -> CellSides<'a> {
        CellSides {
            rec: self.rec,
            kept: Enclosed::default(),
        }
    }
}

/// A face's [`Face::side_of_cell`] asked of many cells ([`Face::cell_sides`]): each answer
/// the same, bit for bit, as [`Face::side_of_cell`]'s, the pcurves' enclosures its halvings
/// work out kept for the next query (a quadtree's cells near one point halve the same
/// pieces down the same ranges). Memory grows with the distinct enclosures asked: drop it
/// with the batch of cells.
#[derive(Debug)]
pub struct CellSides<'a> {
    rec: &'a FaceRecord,
    kept: Enclosed,
}

impl CellSides<'_> {
    /// [`Face::side_of_cell`] of `cell`.
    pub fn side_of(&mut self, cell: Extent2d) -> Option<UvSide> {
        Boundary::of(self.rec).side_cell_kept(self.rec, cell, Some(&mut self.kept))
    }

    /// [`Face::contains_uv`] of `p`, the enclosures kept as for cells: points and cells
    /// asked near one stretch of the boundary halve the same pieces down the same ranges.
    pub fn side_of_point(&mut self, p: Point2) -> Option<UvSide> {
        Boundary::of(self.rec).side_kept(self.rec, p, Some(&mut self.kept))
    }

    /// Whether these are the queries of `face` (the same face record).
    #[must_use]
    pub fn is_of<S: Stage>(&self, face: Face<'_, S>) -> bool {
        core::ptr::eq(self.rec, face.rec)
    }
}

impl Face<'_, Finished> {
    /// The face's accuracy: the largest recorded pcurve bound of its uses (how far a
    /// boundary curve's image on the surface lies from the edge's curve) that its edge's own
    /// record does not already hold, which may be
    /// inside the body's resolution; `None` when none is recorded. An edge's or vertex's
    /// own record does not enter: a test at the boundary reads that entity's record
    /// (research 98). Derived on each read, in time linear in its uses.
    #[must_use]
    pub fn accuracy(self) -> Option<Accuracy> {
        face_accuracy(self.at.t, self.rec)
    }

    /// The largest record of the face's rim: its accuracy, its edges' and their end
    /// vertices' records. The reach of a test that places a point against the face as a
    /// whole, boundary included, without naming which boundary entity it is near (research
    /// 98 §5); a test at a named edge or vertex reads that entity's record instead.
    #[must_use]
    pub fn rim_accuracy(self) -> Option<Accuracy> {
        rim_accuracy(self.at.t, self.rec)
    }

    /// A box holding the face and its rim: grown by its accuracy, its edges' and their end
    /// vertices' records and the body's resolution, so a broad phase that finds boundary
    /// entities through face boxes finds each within its own record (research 98 §5 point 2);
    /// `None` for a face that reaches infinity or cannot be enclosed.
    #[must_use]
    pub fn bounding_box(self) -> Option<Extent3d> {
        face_box(self.at.t, self.rec, Finished::look(self.at.body).resolution)
    }

    /// A box holding every place a search for the face's nearest point can answer with: its
    /// surface over its uv box, its edges and their end vertices themselves. `None` where one
    /// of them has no box.
    ///
    /// [`Face::bounding_box`] is grown by the largest record of the rim. A finished body lets a
    /// vertex stand off a face by the face's, the edge's and its own record added up.
    #[must_use]
    pub fn box_with_rim(self) -> Option<Extent3d> {
        let mut all = self.bounding_box()?;
        for u in self.uses() {
            let edge = u.edge();
            all = all.union(edge.bounding_box()?);
            all = all.union(edge.start().bounding_box()?);
            all = all.union(edge.end().bounding_box()?);
        }
        Some(all)
    }

    /// A box holding the face's surface over its uv region, not grown by any accuracy or
    /// the resolution (the box [`Face::bounding_box`] grows); `None` for a face that reaches
    /// infinity or cannot be enclosed. For a test of the face's own size, as a rebase's
    /// preview reads it (row `PF2790`).
    #[must_use]
    pub fn surface_box(self) -> Option<Extent3d> {
        SurfaceBox::of(self.rec).get()
    }
}

impl Edge<'_, Finished> {
    /// A box holding the edge, grown by its accuracy and the body's resolution (for a
    /// collapsed edge, its vertex's box); `None` for a curve that cannot be enclosed.
    #[must_use]
    pub fn bounding_box(self) -> Option<Extent3d> {
        edge_box(
            self.at.t,
            self.geom,
            Finished::look(self.at.body).resolution,
        )
    }

    /// A box holding the edge's curve over its interval, not grown by any accuracy or the
    /// resolution (the box [`Edge::bounding_box`] grows); `None` for a collapsed edge or a
    /// curve that cannot be enclosed. For a test of the edge's own size, as a rebase's
    /// preview reads it (row `PF2790`).
    #[must_use]
    pub fn curve_box(self) -> Option<Extent3d> {
        curve_box(self.geom)
    }
}

impl Vertex<'_, Finished> {
    /// A box holding the vertex, grown by its accuracy and the body's resolution.
    #[must_use]
    pub fn bounding_box(self) -> Option<Extent3d> {
        vertex_box(self.record(), Finished::look(self.at.body).resolution)
    }
}

/// The larger of two recorded accuracies, either optional.
fn worse(a: Option<Accuracy>, r: Option<&Recorded>) -> Option<Accuracy> {
    match (a, r.map(|r| r.acc)) {
        (Some(a), Some(b)) => Some(if b > a { b } else { a }),
        (a, b) => a.or(b),
    }
}

/// The face's accuracy (see [`Face::accuracy`]).
///
/// The uses' pcurve bounds only, as the pin's face tolerance (`SmFace::GetTolerance`): a
/// face takes the gap of its boundary curves to its surface, never its edges' or vertices'
/// own records (an edge's miss, where its faces fail to meet or where it ends off its
/// vertex, stays on the edge; research 98, PF2329). A reader at the boundary reads that
/// edge's or vertex's record.
///
/// A use's bound that its edge's record already holds (the record at least as wide) is
/// skipped (research 98 (a1e)): the use's image on the surface then lies inside the edge's
/// own tube, so a reader at that edge reaches it through the edge's record, and the face
/// away from that edge is not loosened by it (a chamfer's 4e-5 pcurves on the wall above
/// it, PF2329 step (a1e)).
pub(crate) fn face_accuracy(t: &Tables, rec: &FaceRecord) -> Option<Accuracy> {
    rec.loops
        .iter()
        .flat_map(|l| &l.uses)
        .filter(|u| {
            let held = t
                .edges
                .get(u.edge)
                .and_then(|g| g.accuracy.as_deref())
                .map(|r| r.acc);
            match (held, u.bound.as_deref()) {
                (Some(e), Some(b)) => e < b.acc,
                _ => true,
            }
        })
        .fold(None, |acc, u| worse(acc, u.bound.as_deref()))
}

/// How far to grow a box for `acc` under `resolution`, rounded up.
fn margin(acc: Option<Accuracy>, resolution: Resolution) -> f64 {
    round_up(acc.map_or(0.0, |a| a.length().mm()) + resolution.zone().mm())
}

/// The largest record of the face's rim: its uses' bounds (its accuracy), its edges' and
/// their end vertices' records. Read only to grow the face's box.
fn rim_accuracy(t: &Tables, rec: &FaceRecord) -> Option<Accuracy> {
    let mut acc = face_accuracy(t, rec);
    for u in rec.loops.iter().flat_map(|l| &l.uses) {
        if let Some(g) = t.edges.get(u.edge) {
            acc = worse(acc, g.accuracy.as_deref());
            for v in g.ends {
                acc = worse(acc, t.vertices.get(v).and_then(|v| v.accuracy.as_deref()));
            }
        }
    }
    acc
}

/// The face's grown box (see [`Face::bounding_box`]).
pub(crate) fn face_box(t: &Tables, rec: &FaceRecord, resolution: Resolution) -> Option<Extent3d> {
    let bx = SurfaceBox::of(rec).get();
    grown(bx?, margin(rim_accuracy(t, rec), resolution))
}

/// The edge's grown box (see [`Edge::bounding_box`]).
pub(crate) fn edge_box(t: &Tables, g: &EdgeGeom, resolution: Resolution) -> Option<Extent3d> {
    let own = g.accuracy.as_deref().map(|r| r.acc);
    match g.shape {
        EdgeShape::Curve { .. } => grown(curve_box(g)?, margin(own, resolution)),
        EdgeShape::Collapsed => {
            let v = t.vertices.get(g.ends[0])?;
            let acc = worse(own, v.accuracy.as_deref());
            grown(Extent3d::from_point(v.point)?, margin(acc, resolution))
        }
    }
}

/// Pays for a first building of the body's boxes and fills what it keeps of each face and edge, so that the
/// building after it only puts kept boxes together ([`crate::Brep::read_boxes_by`]).
pub(crate) fn read_boxes_by<E>(t: &Tables, pay: &mut Pay<'_, E>) -> Result<(), E> {
    let mut faces = 0_usize;
    for slot in 0..t.faces.slots() {
        pay(1)?;
        let Some((_, rec)) = t.faces.at(slot) else {
            continue;
        };
        faces += 1;
        // the loops and uses of the rim, read for its largest record
        in_blocks(rec.loops.len(), pay)?;
        for l in &rec.loops {
            in_blocks(l.uses.len(), pay)?;
        }
        rec.region_by(|n| pay(usize::try_from(n).unwrap_or(usize::MAX)))?;
        let b = Boundary::of(rec);
        in_blocks(b.pieces(), pay)?;
        // perf: one read of the net, paid whole before it
        pay(b.uv_box().map_or(0, |uv| rec.surface.box_work(uv)))?;
        SurfaceBox::of(rec);
    }
    for slot in 0..t.edges.slots() {
        pay(1)?;
        if let Some((_, g)) = t.edges.at(slot) {
            if let EdgeShape::Curve { curve, .. } = &g.shape
                && let Curve::Nurbs(n) = curve
            {
                pay((n.points().len() + n.knots().len()) / READ_PER_UNIT)?;
            }
            curve_box(g);
        }
    }
    in_blocks(t.vertices.slots(), pay)?;
    // the tree over the faces, each looked at once a level
    in_blocks(
        faces * (1 + faces.checked_ilog2().unwrap_or(0) as usize),
        pay,
    )
}

/// The vertex's grown box.
pub(crate) fn vertex_box(v: &VertexRecord, resolution: Resolution) -> Option<Extent3d> {
    let acc = v.accuracy.as_deref().map(|r| r.acc);
    grown(Extent3d::from_point(v.point)?, margin(acc, resolution))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::{AngleLine2, arcs::Arcs};
    use scx_num::{extent1d::Extent1d, frame::Sense, rational::scale_by_pow2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// The threads that counted a use's points, for a meter: once for each use.
    static COUNTED: std::sync::Mutex<Vec<std::thread::ThreadId>> = std::sync::Mutex::new(vec![]);

    /// Notes one use counted.
    pub(super) fn count() {
        COUNTED.lock().unwrap().push(std::thread::current().id());
    }

    /// How many uses this thread has counted.
    fn counted() -> usize {
        let me = std::thread::current().id();
        COUNTED.lock().unwrap().iter().filter(|t| **t == me).count()
    }

    /// A body of one face on `net`, solid behind it, its loop the straight sides between `corners` in uv.
    fn face_on(net: NurbsSurface<3>, corners: &[Point2]) -> (crate::Brep, crate::FaceId) {
        let mut draft = crate::Draft::new();
        let solid = draft.add_region(true).unwrap();
        let sides = [crate::RegionId::OUTSIDE, solid]
            .map(|r| draft.add_shell(crate::ShellRecord::new(r)).unwrap());
        let at = VertexRecord::new(Point3::new(0., 0., 0.));
        let v = draft.add_vertex(at).unwrap();
        let next = corners.iter().cycle().skip(1);
        let uses = corners.iter().zip(next).map(|(&a, &b)| {
            let edge = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
            let edge = draft.add_edge(edge).unwrap();
            let line = scx_curve::Line2::new(a, b - a).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: Extent1d::new(0., 1.).unwrap(),
            };
            crate::EdgeUse::new(edge, Sense::Forward, geom)
        });
        let uses = LoopRecord::new(uses.collect());
        let face = FaceRecord::new(net.into(), sides, vec![uses]);
        let face = draft.add_face(face).unwrap();
        let (body, _) = draft
            .finish_references_only(crate::Document::default())
            .unwrap();
        (body, face)
    }

    /// What the paid reading of `face` is charged, and what it ends with where it halts at the charge `halt`.
    fn paid(face: Face<'_>, halt: usize) -> (Vec<u64>, Result<Option<f64>, &'static str>) {
        let mut told = Vec::new();
        let flat = face.outward_flat_by(|n| {
            told.push(n);
            if told.len() == halt {
                Err("halted")
            } else {
                Ok(())
            }
        });
        (told, flat.map(|f| f.map(|(_, _, past)| past)))
    }

    /// A polygon of 500 sides inside a flat net, whose box is so not cut: the paid reading costs the same each time, a
    /// unit a side and the four poles. The plain ones count no side.
    #[test]
    fn a_plain_reading_of_a_flat_net_counts_no_uses() {
        let n = 500_u32;
        let corners: Vec<Point2> = (0..n)
            .map(|k| {
                let turn = core::f64::consts::TAU * f64::from(k) / f64::from(n);
                let (s, c) = scx_num::fmath::sin_cos(turn);
                Point2::new(0.5 + 0.25 * c, 0.5 + 0.25 * s)
            })
            .collect();
        let (body, face) = face_on(flat_net(0., 1.), &corners);
        let face = body.face(face).unwrap();
        assert!(face.outward_flat().is_some() && face.outward_flat().is_some());
        assert_eq!(face.net_cover_past().unwrap().1, 0.);
        assert_eq!(counted(), 0);
        let first = paid(face, 0);
        assert_eq!(first.0.iter().sum::<u64>(), 504);
        assert_eq!(first.1, Ok(Some(0.)));
        assert_eq!(counted(), 500);
        assert_eq!(paid(face, 0), first);
    }

    /// A flat net of 600 weights that its face runs on past: they are paid for in blocks before each is read, and
    /// a halt at the second is that halt, not a face that is not flat.
    #[test]
    fn the_weights_of_a_net_run_past_are_paid_for_in_blocks() {
        let rows = 300_u32;
        let at = |k: u32| f64::from(k) / f64::from(rows - 1);
        let knots = [vec![0.], (0..rows).map(at).collect(), vec![1.]].concat();
        let points = (0..rows)
            .flat_map(|k| [0., 1.].map(|y| [16. * at(k), y, 0.]))
            .collect();
        let weights = (0..2 * rows).map(|k| 1. + 0.5 * f64::from(k / 2 % 2));
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
            Net::new(rows as usize, 2, points).unwrap(),
            Some(Net::new(rows as usize, 2, weights.collect()).unwrap()),
        )
        .unwrap();
        let end = 1. + 1e-9;
        let corners = [[0.25, 0.25], [end, 0.25], [end, 0.75], [0.25, 0.75]];
        let (body, face) = face_on(net, &corners.map(|[u, v]| Point2::new(u, v)));
        let face = body.face(face).unwrap();
        let (told, flat) = paid(face, 0);
        let past = flat.unwrap().unwrap();
        assert!(past > 0. && face.net_cover_past().unwrap().1 == past);
        // The weights, and then the points.
        let blocks = [256, 256, 88, 256, 256, 88];
        assert_eq!(told[told.len() - 6..], blocks);
        for halt in told.len() - 5..=told.len() {
            assert_eq!(paid(face, halt), (told[..halt].to_vec(), Err("halted")));
        }
        // The cover alone: the same charges up to the points, and a halt at any of them ends it.
        let cover = |halt: usize| {
            let mut seen = Vec::new();
            let cover = face.net_cover_past_within(|n| {
                seen.push(n);
                if seen.len() == halt {
                    Err("halted")
                } else {
                    Ok(())
                }
            });
            (seen, cover)
        };
        let all = told[..told.len() - 3].to_vec();
        for halt in 1..=all.len() {
            assert_eq!(cover(halt), (all[..halt].to_vec(), Err("halted")));
        }
        assert_eq!(cover(0), (all, Ok(face.net_cover_past())));
    }

    /// A flat net 16 by 1 whose first direction has the knots `[lo, lo, hi, hi]`.
    fn flat_net(lo: f64, hi: f64) -> NurbsSurface<3> {
        let points = vec![[0., 0., 0.], [0., 1., 0.], [16., 0., 0.], [16., 1., 0.]];
        NurbsSurface::new(
            KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap(),
            KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
            Net::new(2, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// An eighth of the span past either end, over the widest span whose length is a number and
    /// over one twice as wide, whose length is not.
    #[test]
    fn a_span_longer_than_the_number_range_is_declined() {
        for (exp, answered) in [(1022, true), (1023, false)] {
            let h = scale_by_pow2(1., exp);
            let net = flat_net(-h, h);
            for asked in [[-1.25 * h, h], [-h, 1.25 * h]] {
                let got = on_net(&net, ParamAxis::U, asked);
                assert_eq!(got.is_some(), answered, "2^{exp}, {asked:?}");
                if let Some((kept, size)) = got {
                    assert_eq!(kept, [-h, h]);
                    assert!((0.25..=0.25 * (1. + 1e-11)).contains(&size), "{size:e}");
                }
            }
        }
    }

    /// The least number past either end of a span of 16: the share rounds to nothing, and what is
    /// told is still over it.
    #[test]
    fn a_share_that_rounds_to_nothing_is_told_as_a_positive_number() {
        let least = f64::from_bits(1);
        assert_eq!(least / 16., 0.);
        for (lo, hi, asked) in [(0., 16., [-least, 16.]), (-16., 0., [-16., least])] {
            let (kept, size) = on_net(&flat_net(lo, hi), ParamAxis::U, asked).unwrap();
            assert_eq!(kept, [lo, hi]);
            assert!((f64::MIN_POSITIVE..1e-300).contains(&size), "{size:e}");
        }
    }

    /// A chart's pcurve at a shifted parameter is read by the spans its 3-D spline has there. Where they
    /// are told apart on the shifted parameter each batch is charged; where 65,535 of them are one
    /// number on it (t2 1340E) no part is read, whatever may be spent, and it is not said to stay.
    #[test]
    fn a_shifted_chart_s_spline_is_charged_by_its_own_spans() {
        const SPANS: u32 = 65_536;
        let pcurve = |step: f64, shift: Option<f64>| {
            let inner = (0..SPANS).map(|k| f64::from(k) * step);
            let ts: Vec<f64> = inner.chain([1.0]).collect();
            let points = ts.iter().map(|&t| [t, 0.0, 0.0]).collect();
            let knots = [vec![0.0], ts, vec![1.0]].concat();
            let knots = KnotVector::new(1, knots).unwrap();
            let curve = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            let chart = scx_curve::Chart::new(
                scx_num::frame::Frame::WORLD,
                Sense::Forward,
                scx_curve::ChartKind::Plane,
            )
            .unwrap();
            let on = scx_curve::OnChart::new(
                Curve::Nurbs(std::sync::Arc::new(curve)),
                chart,
                Extent1d::new(0.0, 1.0).unwrap(),
                [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
            )
            .unwrap();
            let by = shift.unwrap_or(0.0);
            let on = match shift {
                Some(by) => on
                    .reparametrized(ParamShift::try_affine(by, 1.0).unwrap())
                    .unwrap(),
                None => on,
            };
            UseGeom::Pcurve {
                curve: Curve2::OnChart(std::sync::Arc::new(on)),
                interval: Extent1d::new(by, by + 1.0).unwrap(),
            }
        };
        // what it says and was charged, with `budget` and stopped at the call `stop`
        let read = |geom: &UseGeom, budget: u64, stop: Option<usize>| {
            let (mut spent, mut calls) = (0, 0);
            let stays = geom.stays_by(ParamAxis::V, -0.5, true, &mut |n| {
                assert!(n <= READ_AT_ONCE as u64 + 1);
                (calls, spent) = (calls + 1, spent + n);
                if stop == Some(calls) {
                    Err("stopped")
                } else if spent > budget {
                    Err("exhausted")
                } else {
                    Ok(())
                }
            });
            (stays, spent, calls)
        };
        let (even, crowded) = (1.0 / f64::from(SPANS), f64::EPSILON / 524_288.0);
        for (step, shift) in [(even, None), (even, Some(1.0)), (crowded, None)] {
            let geom = pcurve(step, shift);
            let (stays, spent, calls) = read(&geom, u64::MAX, None);
            assert_eq!(stays, Ok(true), "{step} {shift:?}");
            assert!(spent >= u64::from(SPANS) && calls >= 256, "{spent} {calls}");
            assert_eq!(read(&geom, 1000, None).0, Err("exhausted"));
            assert_eq!(read(&geom, u64::MAX, Some(2)).0, Err("stopped"));
        }
        let geom = pcurve(crowded, Some(1.0));
        for (budget, stop) in [(u64::MAX, None), (1000, None), (u64::MAX, Some(2))] {
            assert_eq!(read(&geom, budget, stop), (Ok(false), 0, 0));
        }
    }

    #[test]
    fn a_trim_on_a_knot_and_one_float_to_either_side() {
        for k in [1.25_f64, -3.5] {
            for x in [k.next_down(), k, k.next_up()] {
                for weights in [None, Some(vec![1.; 3])] {
                    for axis in [ParamAxis::U, ParamAxis::V] {
                        let points = [0., 0.5, 1.].map(|y| match axis {
                            ParamAxis::U => [x, y],
                            ParamAxis::V => [y, x],
                        });
                        let c = scx_nurbs::NurbsCurve::new(
                            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                            points.to_vec(),
                            weights.clone(),
                        )
                        .unwrap();
                        let geom = UseGeom::Pcurve {
                            curve: Curve2::Nurbs(std::sync::Arc::new(c)),
                            interval: Extent1d::new(0., 1.).unwrap(),
                        };
                        assert_eq!(geom.stays(axis, k, true), x >= k);
                        assert_eq!(geom.stays(axis, k, false), x <= k);
                    }
                }
            }
        }
    }

    /// A pcurve run on past its spline is read by its enclosure, some hundreds of spans at once,
    /// each charged before it: one span past the knot is seen, wherever it is.
    #[test]
    fn a_long_spline_read_by_its_enclosure_is_charged_in_batches() {
        let spans = 1000_u32;
        let read = |low: Option<u32>, fail: Option<usize>| {
            let at = |k: u32| f64::from(k) / f64::from(spans);
            let knots = [vec![0.0], (0..=spans).map(at).collect(), vec![1.0]].concat();
            let points = (0..=spans)
                .map(|k| [at(k), if low == Some(k) { -1.0 } else { 0.0 }])
                .collect();
            let knots = KnotVector::new(1, knots).unwrap();
            let curve = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(std::sync::Arc::new(curve)),
                interval: Extent1d::new(0.0, 1.0 + 1e-9).unwrap(),
            };
            let mut told = Vec::new();
            let stays = geom.stays_by(ParamAxis::V, -0.5, true, &mut |n| {
                told.push(n);
                if fail == Some(told.len()) {
                    Err(())
                } else {
                    Ok(())
                }
            });
            (stays, told)
        };
        let (stays, told) = read(None, None);
        assert_eq!(stays, Ok(true));
        assert!(told.iter().all(|n| *n <= 1 + READ_AT_ONCE as u64));
        assert!(told.iter().sum::<u64>() >= u64::from(spans));
        for low in [1, 256, 257, 600, 999] {
            assert_eq!(read(Some(low), None).0, Ok(false), "{low}");
        }
        assert_eq!(read(None, Some(2)), (Err(()), told[..2].to_vec()));
    }

    #[test]
    fn a_quarter_across_an_arc_break_keeps_only_its_real_overhang() {
        use core::f64::consts::{FRAC_PI_2, TAU};

        let arcs = Arcs::turn(TAU);
        let (a, b) = (3.725, 3.725 + FRAC_PI_2);
        let (lo, hi) = (arcs.parameter(a), arcs.parameter(b));
        for sense in [Sense::Forward, Sense::Reversed] {
            let line = AngleLine2::new(arcs, AngleAxis::U, 0., sense, 2., 0.25).unwrap();
            let s = sense.sign();
            let trim = |extra| UseGeom::Pcurve {
                curve: Curve2::AngleLine(line),
                interval: Extent1d::spanning(s * (a - extra), s * (b + extra)).unwrap(),
            };
            let u = trim(0.).whole_image().x;
            assert!((u.lo - lo).abs() < 1e-12 && (u.hi - hi).abs() < 1e-12);
            let past = trim(1e-4);
            assert!(!past.stays(ParamAxis::U, lo, true));
            assert!(!past.stays(ParamAxis::U, hi, false));
            let u = past.whole_image().x;
            assert!(u.lo < lo - 5e-5 && u.hi > hi + 5e-5);
        }
    }

    #[test]
    fn a_single_arc_inside_its_patch_and_one_reaching_beyond_it() {
        // For span 1 the arc parameter at angle 1/4 is
        // tan(1/8)/(2 tan(pi/8)) = 0.15167916745076236... .
        // These adjacent doubles bracket it for both the defining
        // formula and the stored rate. Ordinary intervals straddle both.
        let room = 0.151_679_167_450_762_38_f64;
        for (axis, along, fixed) in [
            (AngleAxis::U, ParamAxis::U, ParamAxis::V),
            (AngleAxis::V, ParamAxis::V, ParamAxis::U),
        ] {
            for sense in [Sense::Forward, Sense::Reversed] {
                for r in [room, room.next_down()] {
                    let line = AngleLine2::on_arc(
                        Arcs::mobius(1.).unwrap(),
                        r,
                        axis,
                        -0.25 * sense.sign(),
                        sense,
                        1.,
                    )
                    .unwrap();
                    let geom = UseGeom::Pcurve {
                        curve: Curve2::AngleLine(line),
                        interval: Extent1d::new(0., 0.5).unwrap(),
                    };
                    assert_eq!(geom.stays(along, 0., true), r == room);
                    assert_eq!(geom.stays(along, 2. * r, false), r == room);
                    assert!(geom.stays(fixed, 1., false));
                    assert!(!geom.stays(fixed, 1.0_f64.next_down(), false));
                }
            }
        }
    }
}
