// Written for solidcorex. Apache-2.0.
//! The certified gaps of a body (research 74 §28, `CF2a`): each edge against its faces, its
//! uses and its vertices, its own extent, and (under [`Scope::Full`]) the ratio limit.
//!
//! **The allowances are finish's** (09 §3: a vertex is a ball, an edge a tube, distances
//! add), with the reach of a recorded accuracy `max(acc, zone)`:
//!
//! | question | measured | allowed |
//! |---|---|---|
//! | the edge lies on the face | the curve's largest distance from the kind's whole surface | `re` |
//! | the use follows the edge | the pcurve's lift against the curve at the same parameter | `rb` |
//! | a collapsed edge's use | the lift against the vertex | `rb + re + rv` |
//! | the edge ends at its vertex | the curve's end against the vertex | `re + rv` |
//! | the edge is not degenerate | the curve's diameter | above `re` |
//!
//! **Edge against face, without a trimmed gap.** The face's own gap (from the trimmed face)
//! is bounded below by the whole surface's ([`scx_surface::curve_surface_gap`]) and above by
//! the pcurve's ([`scx_surface::pcurve_edge_gap`]: the lift lies in the face). The edge is
//! taken to lie on its face when one of the two upper bounds is within `re`; a finding needs
//! the surface's lower bound past `re`. What neither decides is [`Undecided::EdgeOffFace`]:
//! no trim-restricted gap is built (74 §28 argues why the check does not need one).
//!
//! **A recorded certificate** (04 SP2, 74 §35): under [`Scope::Import`] and
//! [`Scope::Stitched`], a gap the body records with a [`Cert`](scx_num::cert::Cert) of the question's claim whose
//! bound is within the question's allowance is taken as decided, not proved again: a use's
//! [`Claim::PcurveOnSurface`] answers the use (and the face, within `re`), an edge's
//! [`Claim::CurveToIntersection`] or [`Claim::CurveOnSurfaces`] answers its faces. Any other basis, another claim or a
//! bound past the allowance is proved as before. [`Scope::Full`] proves everything, and
//! reads a use's certified record only where its own search leaves the lift at that
//! record's bound, to within the search's width (row `PF3098`, [`at_own_record`]). Where
//! that bound is within `re`, the record then also answers the edge-on-face question for
//! that edge under Full, as under the other scopes. An edge's own certified record decides its
//! face question the same way, only where the surface search leaves it at that bound (row
//! `PF3159`: an opened mouth's curve the zone off the plane).
//!
//! **A builder's proof** (`PF107`): under the same scopes, a use with no recorded bound is
//! taken as decided by a [`UseProof`] its builder handed in ([`crate::check_proved`]) whose
//! values are exactly the use's (its pcurve, the edge's curve and interval, the face's
//! surface) and whose bound is within the zone. The proof answers the use and, as a
//! recorded one does, the face. Only a pcurve writer makes one, of a pcurve it computed, so
//! a pcurve read from a file is always proved here.
//!
//! **A deferred record** (row `PF3242`, notes fast-check-1 D1): a check of an operation's own
//! result ([`Scope::Feature`], [`Scope::Full`]) run in a [`Cx`](scx_brep::op::Cx) under
//! [`Proofs::Defer`](scx_num::cert::Proofs::Defer) ([`DeferredRecords::TakeStated`]) takes a
//! use whose record is [`Basis::Deferred`] with its accuracy within `min(rb, re)` as stated
//! (as does an import's check, [`Scope::Import`], row `PF2830`: such a record is the
//! importer's fitting writer's own, stated from its samples as the pin samples a trim on
//! import),
//! `[0, acc]`, and lists it with the proof it owes in [`Found::unchecked`] (the pin's
//! `unchecked_faces`): the operation skipped that same refinement-only proof, and proving it
//! here would pay it back. The use is screened first ([`scx_surface::pcurve_seen_gap`]): an
//! image seen farther than the stated accuracy is proved as under Prove, so a gross fault keeps
//! its certified finding. The route is chosen before any proof runs. An edge's own record is
//! never taken so, whatever its basis: a [`Basis::Deferred`] edge record may carry a face- or
//! body-level deferral (`Brep::owe` places one on the first free edge, at accuracy zero) that
//! says nothing of the edge's distance from its faces, so the face question is proved as under
//! Prove (defer-review-1). Every other question, and every other basis, is proved in both
//! modes.
//!
//! **Budget** (74 R6): each edge in id order gets an equal share of what is left; what it
//! does not spend passes on. An edge whose share runs out lists what it reached.

pub(crate) mod compose;

use core::cell::OnceCell;
use core::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};
use std::sync::Arc;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId, Fin, Use, UseGeom, UseProof};
use scx_curve::{ChartKind, Circle, Curve, Curve2, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Licence, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Bracket, GapError, Short, Surface};

use crate::error::CheckError;
use crate::findings::{Finding, Scope, Undecided, VanishingTouch, Why};

/// A bracket that straddles its allowance ends as undecided ([`Why::AtAllowance`]) once it
/// is at most this times the allowance wide: the surface crate's share, one constant.
pub(crate) use scx_surface::NEAR;

/// Pieces a degenerate edge's diameter is first bounded over; doubled twice at most.
const DIAMETER_PIECES: usize = 16;

/// Points a curve's diameter is bounded below by.
const DIAMETER_SAMPLES: usize = 9;

/// What a pair of faces' search says of itself besides its answer (`cross::run_pairs`).
#[derive(Default)]
pub(crate) struct PairAsked {
    /// Its allowance, in mm.
    pub(crate) allowed: f64,
    /// It lost an optional proof to a part of its grant (`cross::band::Banded::short`): left
    /// open, it is open for the grant's limit (`cross::Grant::limit`).
    pub(crate) short: bool,
    /// The units its crease proof may spend, set before it is asked (`cross::CREASE_SHARE`), less
    /// what that has spent.
    pub(crate) crease: u64,
    /// The units set aside for the proof asked last (`cross::HALVES_SHARE`), taken off its grant as
    /// if spent, and the pair's shared edges, which that proof reads; `None` where it is not asked.
    pub(crate) last: Option<(u64, Arc<Vec<EdgeId>>)>,
    /// The units the proof asked last was handed and whether it proved the pair, for a test to see that
    /// it was asked; `None` where it was not.
    #[cfg(test)]
    pub(crate) settled: Option<(u64, bool)>,
}

/// The gaps' findings and what they left undecided.
#[derive(Default)]
pub(crate) struct Found {
    pub(crate) list: Vec<Finding>,
    pub(crate) undecided: Vec<Undecided>,
    /// The shared regions read as a touch at a vanishing face's vertex ([`VanishingTouch`]):
    /// the face pairs' alone.
    pub(crate) touches: Vec<VanishingTouch>,
    /// What the pair of faces now asked says of itself besides its answer.
    pub(crate) asked: PairAsked,
    /// The edges whose gap was taken from a [`Basis::Deferred`] record unproved
    /// ([`DeferredRecords::TakeStated`]), with the proof each owes: one entry per use
    /// record so taken; and (`crate::curves`, row PF4439) the edges whose tests 12 and 14 the
    /// pin's sampled minimiser read under `Proofs::Sample`.
    pub(crate) unchecked: Vec<(EdgeId, Owed)>,
    /// The faces of the pairs whose answer owes a proof, with the proof: the face pairs' alone.
    pub(crate) owed: Vec<(Entity, Owed)>,
    /// Whether an item asked for more than its share of the budget, whatever its entry then
    /// says or if it has none ([`Findings::ran_short`](crate::Findings::ran_short)): the
    /// boundaries' pairs and the orders about an edge tell it here.
    pub(crate) short: bool,
}

/// How [`run`] answers a gap whose record is [`Basis::Deferred`] (module doc).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum DeferredRecords {
    /// Proved as every other record is: a check under [`Proofs::Prove`](scx_num::cert::Proofs),
    /// or of a body that is not the operation's own result.
    Prove,
    /// Taken as stated where within its allowance and screened, listed in
    /// [`Found::unchecked`]: a check of an operation's own result under
    /// [`Proofs::Defer`](scx_num::cert::Proofs::Defer).
    TakeStated,
}

/// How [`run`] answers a use's or a face's gap its certified search leaves open (row
/// `PF3509`, the edge/face gap site).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum OpenGaps {
    /// Left undecided ([`Undecided::PcurveOffEdge`], [`Undecided::EdgeOffFace`]): the Prove arm,
    /// under [`Proofs::Prove`](scx_num::cert::Proofs) and [`Proofs::Defer`](scx_num::cert::Proofs::Defer).
    Undecided,
    /// Decided by the pin's samples ([`sampled_within`], [`sampled_use`]), the Sample arm, under
    /// [`Proofs::Sample`](scx_num::cert::Proofs::Sample): the edge is listed in
    /// [`Found::unchecked`] owing [`Owed::EdgeFaceGap`].
    PinSample,
}

/// What a record states, in mm: its accuracy as given, and the zone where there is none
/// (row `PF2744`). The one reading of an entity's record in the check: an edge, a vertex or
/// a use with no record lies within the body's resolution (`scx_brep::Edge::accuracy`), not
/// on its geometry exactly, so `None` is never read as 0, nor is a record made only to carry a
/// debt ([`Recorded::stated`]). A proof that bounds a distance by
/// records reads them so ([`trim_bound`]); an allowance floors them at the zone too
/// ([`reach`]).
pub(crate) fn stated(recorded: Option<&Recorded>, zone: f64) -> f64 {
    recorded
        .and_then(Recorded::stated)
        .map_or(zone, |a| a.length().mm())
}

/// The reach of a recorded accuracy: finish's rule, [`stated`] and at least the zone.
pub(crate) fn reach(recorded: Option<&Recorded>, res: Resolution) -> f64 {
    reach_mm(recorded, res.zone().mm())
}

/// [`reach`] with the zone in mm, for readers handed the zone alone.
pub(crate) fn reach_mm(recorded: Option<&Recorded>, zone: f64) -> f64 {
    stated(recorded, zone).max(zone)
}

/// The allowance [`run`] proves use `u`'s lift within, in mm (module doc's table): the
/// pcurve's image against its edge's curve at the same parameter within the use's reach
/// `rb`; a collapsed edge's use against its point within `rb + re + rv`. The certified
/// bound on a trim's distance from its edge wherever the body passes its gaps (a cross
/// proof reads the gaps as holding, as it reads every record), whatever the records say:
/// a record under it (one smaller than the zone, or an edge's where the use's bound is
/// larger) is not proved (row `PF2744`).
pub(crate) fn allowance(u: Use<'_>, zone: f64) -> f64 {
    let rb = reach_mm(u.bound(), zone);
    let e = u.edge();
    match e.shape() {
        EdgeShape::Curve { .. } => rb,
        EdgeShape::Collapsed => {
            rb + reach_mm(e.accuracy(), zone) + reach_mm(e.start().accuracy(), zone)
        }
    }
}

/// A certified bound, in mm, on how far use `u`'s trim (its pcurve's image) lies from its
/// edge's curve at the same parameter (a collapsed edge's: from its point), raised to the
/// largest of the `records` a reader takes the distance at (row `PF2744`). The certified
/// part is the gaps' [`allowance`], or the lift measured ([`lift`]) where smaller: no
/// record caps it, since none is proved under the allowance. The records only raise it:
/// any value past a bound is one too, and a band laid at the records' width keeps the reach
/// it had (rig 1207's corner rims, 26766's shell corner). The lift is measured only where
/// the records' largest is under the allowance, decided up front by the records alone, not
/// after a failure. `None` where the bound is not finite.
// perf: one lift search per use whose records are under its allowance (any term missing,
// a record under the zone, or an edge record under a larger use bound), at every banded
// edge, edge ball and half-space rim (most made bodies). Figures in docs/research/88
// "edge-acc-1 slice 1" and "edge-acc-2 slice 1".
pub(crate) fn trim_bound<'r>(
    u: Use<'_>,
    records: impl IntoIterator<Item = Option<&'r Recorded>>,
    zone: f64,
) -> Option<f64> {
    trim_bound_by(u, records, zone, Lifts::SEARCHED, &KeptLifts::default())
}

/// How a crossing search reads a use's lift where [`trim_bound`] measures it: by the certified
/// search ([`Lifts::SEARCHED`], every mode's but one fork's), or, on a [`costly`] use, by the
/// pin's trim samples first ([`Lifts::sampled`]: the sampled arm of the decision site
/// `GateLiftSampled`, row `PF4905`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct Lifts(bool);

impl Lifts {
    /// Every lift by the certified search ([`lift`]).
    pub(crate) const SEARCHED: Self = Self(false);

    /// A costly use's lift read at the pin's trim samples (`sampled_trim_gap`), doubled, where
    /// within its allowance; the certified search decides the rest. Made only with the licence
    /// of the fork whose sampled arm reads it.
    #[must_use]
    pub(crate) const fn sampled(_lic: &Licence<'_>) -> Self {
        Self(true)
    }

    /// Whether lifts are read by the pin's samples.
    #[must_use]
    pub(crate) const fn samples(self) -> bool {
        self.0
    }
}

/// [`trim_bound`] with the lift read as `lifts` says, a searched one kept in `kept`. Under
/// [`Lifts::sampled`] a [`costly`]
/// use's lift is the pin's trim samples' largest distance, doubled ([`sampled_use`]'s reading,
/// the pin's `sampled_trim_gap`), where that is within the allowance; a use not seen, or seen
/// past it, is searched as under [`Lifts::SEARCHED`]. One seen within it but past [`SEEN_SHARE`]
/// of it is searched too, and the smaller of the two taken: both hold, and the doubled reading
/// alone would leave no band where the search leaves one (row PF9058: the mitre of two rounds,
/// traced 3.65e-6 off, was undecided under Sample and proved apart under Prove). The samples
/// pick the route before any search runs; nothing runs twice.
// perf: the pin's trim samples (point evaluations, no foot search) in place of the certified
// search under the sampled arm only (row PF4905: seam pin alone -0.2, the gate's two lifts
// 0.75 s of the op's 1.15 s). perf: a use seen past the share is searched as well (PF9058).
pub(crate) fn trim_bound_by<'r>(
    u: Use<'_>,
    records: impl IntoIterator<Item = Option<&'r Recorded>>,
    zone: f64,
    lifts: Lifts,
    kept: &KeptLifts,
) -> Option<f64> {
    raised(u, records, zone, |allowed| {
        match lifts.samples().then(|| seen_lift(u, allowed)).flatten() {
            Some(seen) if seen < SEEN_SHARE * allowed => Some(seen),
            Some(seen) => Some(kept.lift(u, zone).map_or(seen, |g| g.min(seen))),
            None => kept.lift(u, zone),
        }
    })
}

/// The lifts one pair's proofs have searched ([`lift`]), by use, each searched once: it is of
/// the use alone, and the pair's bands and each of its corners at the edge's ends ask it (row
/// `PF7996`). A lift charges no budget, so a kept one changes no answer and no count.
#[derive(Default)]
pub(crate) struct KeptLifts(BTreeMap<(EdgeId, FaceId, bool), OnceCell<Option<f64>>>);

impl KeptLifts {
    /// Room for every use of `edges`, none searched yet.
    pub(crate) fn of(body: &Brep, edges: &[EdgeId]) -> Self {
        let uses = edges.iter().filter_map(|&e| body.edge(e));
        let uses = uses.flat_map(Edge::uses);
        Self(uses.map(|u| (Self::key(u), OnceCell::new())).collect())
    }

    /// A seam's two uses on one face differ by sense.
    fn key(u: Use<'_>) -> (EdgeId, FaceId, bool) {
        let fin = u.fin();
        (u.edge().id(), fin.face, fin.sense == Sense::Forward)
    }

    /// [`lift`] of `u`, as first searched; searched afresh for an edge there is no room for.
    // perf: a search over the edge's every span, asked eight times of each cut of a round
    // over a bitten disc's rim (some 3800 knots) before.
    fn lift(&self, u: Use<'_>, zone: f64) -> Option<f64> {
        match self.0.get(&Self::key(u)) {
            Some(kept) => *kept.get_or_init(|| lift(u, zone)),
            None => lift(u, zone),
        }
    }
}

/// [`trim_bound`], the lift it measures charged to `budget`: the points the search evaluated, and
/// at least one unit; nothing where the records alone give the bound. A search `budget` cuts short
/// leaves the allowance as the bound, and `budget` run out.
pub(crate) fn trim_bound_charged<'r>(
    u: Use<'_>,
    records: impl IntoIterator<Item = Option<&'r Recorded>>,
    zone: f64,
    budget: &mut Budget,
) -> Option<f64> {
    trim_bound_until(u, records, zone, budget, &Stop::new())
}

/// [`trim_bound_charged`], the search ended by `stop` too. The bound is then the allowance as where
/// the budget ends it: the caller asks `stop` before it takes the bound.
pub(crate) fn trim_bound_until<'r>(
    u: Use<'_>,
    records: impl IntoIterator<Item = Option<&'r Recorded>>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    raised(u, records, zone, |_| {
        let mut own = Budget::new(LIFT_WORK.min(budget.remaining()));
        let found = lift_in(u, JOINT_WIDTH * zone, &mut own, stop);
        budget.record(own.used().max(1));
        found
    })
}

/// Whether use `u`'s trim is proved within `limit` of its edge's curve, at the same parameter: by its
/// [`allowance`], or else by the search [`trim_bound_charged`] makes, which here only decides `limit`,
/// to within the same width. `false` where that is not proved, a search `budget` cuts short among
/// them, and for a collapsed edge past its allowance. The points the search evaluates are charged.
pub(crate) fn trim_within(
    u: Use<'_>,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    if allowance(u, zone) <= limit {
        return Ok(true);
    }
    let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: pc, .. }) =
        (u.edge().shape(), u.geom())
    else {
        return Ok(false);
    };
    if limit.is_nan() || limit <= 0.0 {
        return Ok(false);
    }
    // perf: a few sums in place of a search of thousands of points at a radius of 5000, for a corner
    // ball's rim on its leaning chart.
    if round_on_ball(u.face().surface(), pc, curve, interval).is_some_and(|by| by <= limit) {
        return Ok(true);
    }
    let aim = Aim::Decide {
        allowance: limit,
        // A contact proof can require a smaller gap than the face allowance.
        // Resolve that request before stopping on the bracket width.
        width: JOINT_WIDTH * zone.min(limit),
    };
    let mut own = Budget::new(LIFT_WORK.min(budget.remaining()));
    let surface = u.face().surface();
    if compose::upper(u, limit, &mut own, stop).is_some() {
        budget.record(own.used());
        return Ok(true);
    }
    let found = scx_surface::pcurve_edge_gap(surface, pc, curve, interval, aim, &mut own, stop);
    budget.record(own.used().max(1));
    match found {
        Ok(b) => Ok(b.upper() <= limit),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(CheckError::Cancelled),
        Err(_) => Ok(false),
    }
}

/// How far an edge's circle lies from its use's image on a ball, at most and at the same parameter,
/// where `pc` is a circle through a ball's chart. A point's image on the chart's own ball is the ball's
/// point on its ray from the centre, so it lies as far off as its distance from the centre differs from
/// the radius. The circle's distances run from `hypot(r - d, n)` to `hypot(r + d, n)`, `d` and `n` its
/// centre's offset from the ball's in the circle's plane and square to it.
///
/// A moved body keeps its uses as they were: the chart and its circle stand where the body was built,
/// the ball and the edge where it is now. The image is the same in the ball's own axes, so the two
/// circles are compared there, each in the axes of its own ball, and what they differ by is added.
///
/// The image is the ball's point at the turn as stored: the fraction and the whole turns that bring it
/// nearest the use's reference line in one double, which rounds by up to half an ulp of the sum. That
/// moves the point along the ball, off the ray, by the ball's radius times the angle's greatest speed on
/// a rational quarter arc, `16 tan(pi/8)`, under 8 a turn. So a copy many turns up pays for them, the
/// line's run past its own span to the ends of `over` too, and one too far up is left to the search.
/// Widened by the rounding of the coordinates, as the search's own closed forms widen theirs. `None`
/// for any other use.
fn round_on_ball(surface: &Surface, pc: &Curve2, curve: &Curve, over: &Extent1d) -> Option<f64> {
    let (Surface::Sphere(ball), Curve2::OnChart(on), Curve::Circle(edge)) = (surface, pc, curve)
    else {
        return None;
    };
    let (Curve::Circle(c), chart) = (on.curve(), on.chart()) else {
        return None;
    };
    if chart.kind() != ChartKind::Sphere || on.shift() != ParamShift::NONE {
        return None;
    }
    // A circle's centre and its two axes, `y` as its sense takes it, in a ball's own axes.
    let within = |c: &Circle, f: &Frame, way: f64| -> [Vec3; 3] {
        let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec() * way);
        let own = |v: Vec3| Vec3::new(v.dot(x), v.dot(y), v.dot(z));
        let (g, turn) = (c.frame(), c.sense().sign());
        [
            own(g.origin() - f.origin()),
            own(g.x().as_vec()),
            own(g.y().as_vec() * turn),
        ]
    };
    let (r, whole) = (c.radius().mm(), ball.radius().mm());
    let [o, x, y] = within(c, chart.frame(), chart.sense().sign());
    let [eo, ex, ey] = within(edge, ball.frame(), ball.sense().sign());
    let n = o.dot(x.cross(y));
    let d = fmath::hypot(o.dot(x), o.dot(y));
    let [least, most] = [r - d, r + d].map(|x| (fmath::hypot(x, n) - whole).abs());
    let apart = (eo - o).length()
        + (edge.radius().mm() - r).abs()
        + r * ((ex - x).length() + (ey - y).length());
    let from = [
        c.frame().origin(),
        chart.frame().origin(),
        edge.frame().origin(),
        ball.frame().origin(),
    ];
    let size = from.iter().fold(r + whole, |s, p| s + p.to_vec().length());
    // The most turns the lifted `u` stands at: the reference line's, and at most half a turn from it.
    let (line, [a, b]) = (on.over(), on.reference());
    let run = (over.min() - line.min())
        .abs()
        .max((over.max() - line.min()).abs());
    let turns = 1.0 + a.x.abs() + (b.x - a.x).abs() * (run / line.length());
    // Twice the half ulp, for the few roundings of `turns` itself.
    let lifted = 8.0 * whole * f64::EPSILON * turns;
    Some(least.max(most) + apart + lifted + 64.0 * f64::EPSILON * size)
}

/// [`trim_bound`] with the lift as `measure` reads it, given the allowance, where it is read.
fn raised<'r>(
    u: Use<'_>,
    records: impl IntoIterator<Item = Option<&'r Recorded>>,
    zone: f64,
    measure: impl FnOnce(f64) -> Option<f64>,
) -> Option<f64> {
    let given = records
        .into_iter()
        .fold(0.0f64, |g, r| g.max(r.map_or(0.0, |r| r.acc.length().mm())));
    let allowed = allowance(u, zone);
    let b = if given >= allowed {
        given
    } else {
        given.max(measure(allowed).map_or(allowed, |g| g.min(allowed)))
    };
    Some(b).filter(|b| b.is_finite())
}

/// The share of a use's allowance its doubled samples must be under to stand alone for its lift
/// ([`trim_bound_by`]): a band through an edge holds at least `2 acc + acc'` for its two sides'
/// bounds, so two sides at a third of the allowance each leave none.
const SEEN_SHARE: f64 = 1.0 / 3.0;

/// A [`costly`] use's lift as the pin's trim samples read it, doubled, where within `allowed`
/// ([`sampled_use`]'s reading); `None` for any other use, one not seen, or one seen past it.
fn seen_lift(u: Use<'_>, allowed: f64) -> Option<f64> {
    let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: pc, .. }) =
        (u.edge().shape(), u.geom())
    else {
        return None;
    };
    let surface = u.face().surface();
    if !costly(curve, surface) {
        return None;
    }
    let seen = scx_surface::pcurve_trim_seen_gap(surface, pc, curve, interval)?.mm() * 2.0;
    (seen.is_finite() && seen <= allowed).then_some(seen)
}

/// Whether `body` has a use [`Lifts::sampled`] reads by samples: a curve edge [`costly`]
/// against a face that uses it. Decided from the geometry before anything is asked.
pub(crate) fn lifts_by_samples(body: &Brep) -> bool {
    body.edges().any(|e| match e.shape() {
        EdgeShape::Curve { curve, .. } => e.uses().any(|u| costly(curve, u.face().surface())),
        EdgeShape::Collapsed => false,
    })
}

/// How much work [`lift`] may spend on one use: a bound on the work, not a tolerance.
const LIFT_WORK: u64 = 100_000;

/// The share of the zone [`lift`] narrows its bracket to: a choice of method (the bound
/// holds at any width), not a tolerance. A lift within a quarter of the zone leaves a band's
/// least bound, `2 acc + acc'` (`band::least_of`), at three quarters of it, under the
/// allowance. A thousandth of the zone cost up to four times the check of a NURBS pair for no
/// verdict gained (docs/research/88 "edge-acc-1 slice 1").
const LIFT_WIDTH: f64 = 0.25;

/// [`LIFT_WIDTH`] for a whole pair's proof beside its edges ([`trim_bound_charged`]), whose bound
/// is both lifts over the sine between the faces: a quarter of the zone lost a pair of a thickened
/// loft (0.64 of the zone where the gap is 0.49), and with it 24e9 instructions of its search.
const JOINT_WIDTH: f64 = 0.0625;

/// A certified bound, in mm, on how far use `u`'s pcurve image lies from its edge's curve at
/// the same parameter (the lift [`run`] proves within the use's reach), searched until its
/// bracket is [`LIFT_WIDTH`] of the zone wide (or [`JOINT_WIDTH`] near the corner band's
/// limit), where a proof needs the distance and the body
/// states only that it is within the zone ([`trim_bound`]). A collapsed edge's use is
/// measured against its point. A search that does not end in its work gives the upper end it
/// reached, a bound as any: a finer width takes more work, and must not lose a bound the wider
/// one found. `None` for a curve edge's use with no pcurve, or where no finite end was reached.
pub(crate) fn lift(u: Use<'_>, zone: f64) -> Option<f64> {
    // At a smooth joint even two flat graphs give a corner band bound of
    // sqrt(2) times the trim bound when both lifts are alike. A quarter-zone
    // bracket above a recorded half-zone gap can already lose that proof.
    // The band along the joint is lost from nearer still (row PF9821). Linked through
    // the two images, which lie up to twice the record `a` apart, its bound is half the
    // link and a trim's bound (`band` module doc, "Both sides at once"): with the wide
    // bracket up to `a + (a + w)`, over the zone from `a = (1 - w) / 2` on. That is
    // under where the flat limit asks it, so it alone says where the finer search
    // starts, up to the flat limit. The record predicts work only, never a bound.
    let near_limit = u.edge().accuracy().is_some_and(|r| {
        let a = r.acc.length().mm();
        2.0 * a + LIFT_WIDTH * zone >= zone && a < zone * core::f64::consts::FRAC_1_SQRT_2
    });
    // perf: the finer width where the record is near the limit: 2 % more units over 1920 edits
    // of a rounded block's end, 40 % more on the lab's `disc_rim_overflow` (46 of 108 lifts).
    let width = if near_limit { JOINT_WIDTH } else { LIFT_WIDTH };
    let found = lift_bracket(u, width * zone, &mut Budget::new(LIFT_WORK), &Stop::new())?;
    let (Ok(reached)
    | Err(GapError::Undecided {
        reached,
        why: Short::Exhausted(_),
    })) = found
    else {
        return None;
    };
    Some(reached.upper()).filter(|b| b.is_finite())
}

/// [`lift`] searched until its bracket is `width` wide.
pub(crate) fn lift_to(u: Use<'_>, width: f64) -> Option<f64> {
    lift_in(u, width, &mut Budget::new(LIFT_WORK), &Stop::new())
}

/// [`lift_to`] on `budget`, until `stop` is set.
fn lift_in(u: Use<'_>, width: f64, budget: &mut Budget, stop: &Stop) -> Option<f64> {
    let found = lift_bracket(u, width, budget, stop)?;
    Some(found.ok()?.upper()).filter(|b| b.is_finite())
}

/// The bracket on a use's lift, searched on `budget` until it is `width` wide; `None` for a
/// curve edge's use with no pcurve.
fn lift_bracket(
    u: Use<'_>,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Result<Bracket, GapError>> {
    let surface = u.face().surface();
    if let Some(b) = compose::upper(u, width, budget, stop).and_then(|gap| Bracket::new(0.0, gap)) {
        return Some(Ok(b));
    }
    Some(match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                return None;
            };
            scx_surface::pcurve_edge_gap(
                surface,
                pc,
                curve,
                interval,
                Aim::Width(width),
                budget,
                stop,
            )
        }
        // A collapsed edge's use against its point, decided at the same width.
        EdgeShape::Collapsed => lift_gap(
            surface,
            lift_of(u),
            Target::Point(u.edge().start().point()),
            width,
            budget,
            stop,
        ),
    })
}

/// Every gap of `body`, the edges sharing what is left of `budget`: of every edge, or under
/// [`Scope::Feature`] with `only` of the edges `only` names alone (an edit's, `check_since`),
/// with the ratio limit of every edge and vertex either way.
pub(crate) fn run(
    body: &Brep,
    scope: Scope,
    proved: &[UseProof],
    only: Option<&[EdgeId]>,
    deferred: DeferredRecords,
    open: OpenGaps,
    budget: &mut Budget,
    stop: &Stop,
    pass: Option<&mut crate::preview::Pass<'_>>,
) -> Result<Found, CheckError> {
    let res = body.resolution();
    let mut out = Found::default();
    if scope.own_result() {
        wide(body, res, &mut out);
    }
    let mut by_edge: BTreeMap<EdgeId, Vec<&UseProof>> = BTreeMap::new();
    if !scope.own_result() {
        for p in proved {
            by_edge.entry(p.edge()).or_default().push(p);
        }
    }
    let edges: Vec<Edge<'_>> = match only {
        Some(ids) => ids.iter().filter_map(|&e| body.edge(e)).collect(),
        None => body.edges().collect(),
    };
    // An operation's own result takes a deferred record as stated, and an import's (row
    // PF2830): a use's record is Deferred only where the importer's fitting writer stated it
    // from its samples, never from the file.
    let deferred = if scope.own_result() || scope == Scope::Import {
        deferred
    } else {
        DeferredRecords::Prove
    };
    each_edge(
        edges, res, scope, &by_edge, deferred, open, budget, stop, &mut out, pass,
    )?;
    Ok(out)
}

/// The gaps of the edges `only` alone ([`run`]'s per-edge questions under [`Scope::Full`],
/// no ratio limit), the edges sharing what is left of `budget`.
pub(crate) fn run_on(
    body: &Brep,
    only: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let mut out = Found::default();
    let edges: Vec<Edge<'_>> = only.iter().filter_map(|&e| body.edge(e)).collect();
    let none = BTreeMap::new();
    each_edge(
        edges,
        body.resolution(),
        Scope::Full,
        &none,
        DeferredRecords::Prove,
        OpenGaps::Undecided,
        budget,
        stop,
        &mut out,
        None,
    )?;
    Ok(out)
}

/// `edges`' questions in order, each getting an equal share of what is left of `budget`.
#[allow(clippy::too_many_arguments)]
fn each_edge(
    edges: Vec<Edge<'_>>,
    res: Resolution,
    scope: Scope,
    by_edge: &BTreeMap<EdgeId, Vec<&UseProof>>,
    deferred: DeferredRecords,
    open: OpenGaps,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
    mut pass: Option<&mut crate::preview::Pass<'_>>,
) -> Result<(), CheckError> {
    let n = edges.len();
    for (i, edge) in edges.into_iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        let id = edge.id();
        if let Some(known) = pass.as_ref().and_then(|p| p.gap(id, share)) {
            sub = known;
        } else {
            let proofs = by_edge.get(&id).map_or(&[][..], Vec::as_slice);
            edge_gaps(
                edge, res, scope, proofs, deferred, open, &mut sub, stop, out,
            )?;
        }
        if let Some(p) = pass.as_deref_mut() {
            p.keep_gap(id, sub);
        }
        // A share is at most what is left, so this charge fits.
        budget.record(sub.used().min(share));
    }
    Ok(())
}

/// The ratio limit (09 §6), free: an edge's recorded accuracy at or past 1000 zones, a
/// vertex's past twice that (the pin's Test #82 with `GROWTH_PAST_RATIO`; from once to twice
/// it the vertex is held by its clearance, [`crate::tube`]); and an edge's past the zone but
/// short of the limit whose curve ends off its vertex past the zone, [`Finding::LooseEdge`]
/// (`PF3406`, [`bridged`]: the pin has no such test, its tolerances being raised freely).
fn wide(body: &Brep, res: Resolution, out: &mut Found) {
    let limit = crate::tube::limit(res);
    let over = |r: Option<&Recorded>| {
        r.map(|r| r.acc.length())
            .filter(|acc| acc.mm().partial_cmp(&limit) != Some(Ordering::Less))
    };
    let past = crate::tube::PAST_RATIO * limit;
    for v in body.vertices() {
        if let Some(accuracy) = v.accuracy().map(|r| r.acc.length())
            && accuracy.mm() > past
        {
            out.list.push(Finding::WideVertex {
                vertex: v.id(),
                accuracy,
                limit: Length::from_mm(past),
            });
        }
    }
    let zone = res.zone();
    for e in body.edges() {
        if let Some(accuracy) = over(e.accuracy()) {
            out.list.push(Finding::WideEdge {
                edge: e.id(),
                accuracy,
                limit: Length::from_mm(limit),
            });
        } else if let Some(accuracy) = e
            .accuracy()
            .map(|r| r.acc.length())
            .filter(|acc| acc.mm() > zone.mm() && constructed(e) && bridged(e, zone.mm()))
        {
            out.list.push(Finding::LooseEdge {
                edge: e.id(),
                accuracy,
                zone,
            });
        }
    }
}

/// Whether `e`'s record is its construction's, not an importer's statement: a `Stated`
/// record is the import's tube, raised only to an enclosed gap and recorded (09 §6), and
/// stands as stated (an imported model's edges at its `4e-5`, their ends `2.5e-5` off
/// their exact vertices, `pt-09b6b4217e1cedce`).
fn constructed(e: Edge<'_>) -> bool {
    e.accuracy()
        .is_some_and(|r| !matches!(r.basis, Basis::Stated))
}

/// Whether an end of the curve edge `e` stands off its vertex past the zone and the
/// vertex's own record (with the rounding of the two points): a gap only the edge's own
/// record reaches across (`PF3406`). An edge whose recorded accuracy is past the zone is
/// legitimate where the record is its construction's bound (a blend traced to its
/// tolerance, a section through nets, 09 §3); where its curve does not run to its vertex,
/// the record is a raise covering that gap, which a constructed edge may not make (09 §6).
/// Two curve points per edge past the zone.
fn bridged(e: Edge<'_>, zone: f64) -> bool {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return false;
    };
    [(e.start(), interval.min()), (e.end(), interval.max())]
        .into_iter()
        .any(|(v, t)| {
            let p = v.point();
            let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
            let reach = zone
                + v.accuracy().map_or(0.0, |r| r.acc.length().mm())
                + scx_num::certified::gamma(64) * size;
            p.distance(curve.point(t)) > reach
        })
}

/// How a bracket stands against its allowance.
#[derive(Clone, Copy)]
enum Verdict {
    Clean(Bracket),
    Over(Bracket),
    Open(Bracket, Why),
    Procedural,
    NotFinite,
}

impl Verdict {
    /// The best upper bound known, where there is one.
    fn upper(self) -> Option<f64> {
        match self {
            Self::Clean(b) | Self::Over(b) | Self::Open(b, _) => Some(b.upper()),
            Self::Procedural | Self::NotFinite => None,
        }
    }
}

/// `b` against `allowed`, `why` when it straddles.
fn against(b: Bracket, allowed: f64, why: Why) -> Verdict {
    match b.exceeds(allowed) {
        Some(true) => Verdict::Over(b),
        Some(false) => Verdict::Clean(b),
        None => Verdict::Open(b, why),
    }
}

/// A gap search's result against `allowed`; a reached bracket still counts.
fn verdict(r: Result<Bracket, GapError>, allowed: f64) -> Result<Verdict, CheckError> {
    match r {
        Ok(b) => Ok(against(b, allowed, Why::AtAllowance)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(CheckError::Cancelled),
        Err(GapError::Undecided { reached, why }) => Ok(against(
            reached,
            allowed,
            match why {
                Short::Exhausted(_) => Why::Exhausted,
                _ => Why::Precision,
            },
        )),
        Err(GapError::Procedural) => Ok(Verdict::Procedural),
        Err(_) => Ok(Verdict::NotFinite),
    }
}

/// Whether `claim`, of an edge use, bounds its pcurve's lift from the edge's curve.
const fn on_edge(claim: Claim) -> bool {
    match claim {
        Claim::PcurveOnSurface => true,
        Claim::CurveToIntersection
        | Claim::CurveOnSurfaces
        | Claim::NetToDefinition
        | Claim::EndsAtVertex(_)
        | Claim::Outward
        | Claim::BackwardTangent
        | Claim::CutAtBoundary => false,
    }
}

/// Whether `claim`, of an edge, bounds its curve's distance from each of its faces.
const fn on_faces(claim: Claim) -> bool {
    match claim {
        Claim::CurveToIntersection | Claim::CurveOnSurfaces => true,
        Claim::PcurveOnSurface
        | Claim::NetToDefinition
        | Claim::EndsAtVertex(_)
        | Claim::Outward
        | Claim::BackwardTangent
        | Claim::CutAtBoundary => false,
    }
}

/// The bracket `[0, bound]` of a recorded certificate of `claim` whose bound is within
/// `allowed`, where `scope` takes one as decided; `None` when the question must be proved.
fn certified(
    recorded: Option<&Recorded>,
    answers: fn(Claim) -> bool,
    allowed: f64,
    scope: Scope,
) -> Option<Bracket> {
    if scope.own_result() {
        return None;
    }
    let Basis::Certified(cert) = recorded?.basis else {
        return None;
    };
    let bound = cert.bound.mm();
    (answers(cert.claim) && bound <= allowed)
        .then(|| Bracket::new(0.0, bound))
        .flatten()
}

/// A use's lift its search leaves at its allowance ([`Why::AtAllowance`]: the bracket straddles
/// `allowed` and is at most [`NEAR`] of it wide, checked here: a procedural net's search
/// widens its stop by its pad ([`Aim`]'s `widened`, row `PF1648`), and a wider straddling
/// bracket stays open, so a record can hide at most `NEAR * allowed` of an overrun), decided
/// by the use's own certified record of
/// that question (row `PF3098`): a [`Claim::PcurveOnSurface`] certificate whose bound is within
/// `allowed` and at or past the bracket's lower end. The search proved the lift at least
/// `lower`, the certificate proves it at most `bound`, so it lies in `[lower, bound]`, within
/// the allowance: a gap equal to its own proved bound is within it. Two certified searches of
/// the same maximum differ in their rounding, so one cannot narrow past the other's upper end
/// (the fitted use of `PF3098` is proved at most 5.091586137769697e-5 by the import's fit, and
/// the check's bracket is [5.0915861334e-5, 5.0915861380e-5]). Every scope: under
/// [`Scope::Import`] and [`Scope::Stitched`] such a record is taken before any search
/// ([`certified`]); under [`Scope::Full`] and [`Scope::Feature`] only here, after the search,
/// so the record never decides what the search can: a bracket wholly past the bound, or
/// over the allowance, keeps its verdict, and any other basis, claim or reason stays open.
/// Where `bound` is within `re`, a use decided here also answers the edge-on-face question
/// for its edge under [`Scope::Full`]: the face's search is skipped, as for any use whose
/// upper end is within `re`.
///
/// The same for an edge's curve against one of its faces (row `PF3159`): `answers` is
/// [`on_faces`] there, and the record the edge's own [`Claim::CurveToIntersection`] or
/// [`Claim::CurveOnSurfaces`] certificate (an opened mouth's curve, placed the zone off the
/// plane and bounded in outward-rounded intervals at construction, whose own record is below
/// the zone while the surface search straddles it by its rounding).
fn at_own_record(
    v: Verdict,
    recorded: Option<&Recorded>,
    allowed: f64,
    answers: fn(Claim) -> bool,
) -> Verdict {
    let Verdict::Open(b, Why::AtAllowance) = v else {
        return v;
    };
    let Some(Basis::Certified(cert)) = recorded.map(|r| r.basis) else {
        return v;
    };
    let bound = cert.bound.mm();
    if !(answers(cert.claim) && bound <= allowed && b.width() <= NEAR * allowed) {
        return v;
    }
    Bracket::new(b.lower(), bound).map_or(v, Verdict::Clean)
}

/// The bracket `[0, bound]` of the builder's proof of `u`, a use with no recorded bound:
/// one of `proofs` of exactly the use's values, with a bound within the zone. `proofs` are
/// only ever given under [`Scope::Import`] and [`Scope::Stitched`].
fn builder_proved(
    proofs: &[&UseProof],
    u: Use<'_>,
    surface: &Surface,
    curve: &Curve,
    interval: &Extent1d,
    res: Resolution,
) -> Option<Bracket> {
    if proofs.is_empty() || u.bound().is_some() {
        return None;
    }
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return None;
    };
    let cert = proofs
        .iter()
        .find_map(|p| p.cert_for(surface, curve, interval, pc))?;
    let bound = cert.bound.mm();
    (on_edge(cert.claim) && bound <= res.zone().mm())
        .then(|| Bracket::new(0.0, bound))
        .flatten()
}

const fn decide(allowance: f64) -> Aim {
    Aim::Decide {
        allowance,
        width: NEAR * allowance,
    }
}

#[allow(clippy::too_many_arguments)]
fn edge_gaps(
    edge: Edge<'_>,
    res: Resolution,
    scope: Scope,
    proofs: &[&UseProof],
    deferred: DeferredRecords,
    open: OpenGaps,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let id = edge.id();
    let re = reach(edge.accuracy(), res);
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        let v = edge.start();
        let (p, rv) = (v.point(), reach(v.accuracy(), res));
        for u in edge.uses() {
            let rb = reach(u.bound(), res);
            let allowed = rb + re + rv;
            let lift = lift_of(u);
            let r = lift_gap(
                u.face().surface(),
                lift,
                Target::Point(p),
                allowed,
                budget,
                stop,
            );
            use_verdict(id, u.fin(), allowed, verdict(r, allowed)?, out);
        }
        return Ok(());
    };
    // The ends against their vertices.
    for (v, at) in [(edge.start(), interval.min()), (edge.end(), interval.max())] {
        let allowed = re + reach(v.accuracy(), res);
        budget.record(1);
        match scx_surface::vertex_curve_gap(v.point(), curve, at) {
            Ok(gap) => match gap.exceeds(allowed) {
                Some(true) => out.list.push(Finding::VertexOffEdge {
                    vertex: v.id(),
                    edge: id,
                    at,
                    gap,
                    allowed: Length::from_mm(allowed),
                }),
                Some(false) => {}
                None => out.undecided.push(Undecided::VertexOffEdge {
                    vertex: v.id(),
                    edge: id,
                    at,
                    gap,
                    allowed: Length::from_mm(allowed),
                    why: Why::Precision,
                }),
            },
            Err(_) => out.undecided.push(Undecided::NotFinite {
                edge: id,
                face: None,
            }),
        }
    }
    // The uses, and through them the faces; a seam's two uses share their face's answer.
    let mut faces: Vec<(FaceId, Option<f64>)> = Vec::new();
    // The pin's sampled gap of the curve from each face's surface, once a face (a seam's two
    // uses and the face's own question read the same sample), under `OpenGaps::PinSample`.
    let mut seen: Vec<(FaceId, Option<f64>)> = Vec::new();
    for u in edge.uses() {
        let surface = u.face().surface();
        let rb = reach(u.bound(), res);
        let stated = match deferred {
            DeferredRecords::TakeStated => stated_deferred(u, surface, curve, interval, rb.min(re)),
            DeferredRecords::Prove => None,
        };
        let p = if let Some((b, owed)) = stated {
            out.unchecked.push((id, owed));
            Verdict::Clean(b)
        } else if let Some(b) = certified(u.bound(), on_edge, rb, scope)
            .or_else(|| builder_proved(proofs, u, surface, curve, interval, res))
        {
            Verdict::Clean(b)
        } else {
            let screen = open == OpenGaps::PinSample && costly(curve, surface);
            let sampled = screen
                .then(|| sampled_use(id, u, surface, curve, interval, rb, out))
                .flatten();
            if let Some(v) = sampled {
                v
            } else {
                at_own_record(
                    use_gap(surface, u, curve, interval, rb, re, budget, stop)?,
                    u.bound(),
                    rb,
                    on_edge,
                )
            }
        };
        let p = match (p, open) {
            (Verdict::Open(..), OpenGaps::PinSample) => sampled_within(
                id,
                u.face().id(),
                curve,
                interval,
                surface,
                rb,
                &mut seen,
                budget,
                stop,
                out,
            )?
            .unwrap_or(p),
            _ => p,
        };
        use_verdict(id, u.fin(), rb, p, out);
        let face = u.face().id();
        let best = p.upper();
        match faces.iter_mut().find(|(f, _)| *f == face) {
            Some((_, b)) => *b = min_opt(*b, best),
            None => faces.push((face, best)),
        }
    }
    let by_record = certified(edge.accuracy(), on_faces, re, scope).is_some();
    for (face, through_use) in faces {
        if by_record || through_use.is_some_and(|b| b <= re) {
            continue;
        }
        let Some(surface) = edge
            .uses()
            .find(|u| u.face().id() == face)
            .map(|u| u.face().surface())
        else {
            continue;
        };
        let allowed = Length::from_mm(re);
        // The pin samples first; on a procedural face its route is the net's certified bound
        // (its `blend_rail_gap`), which the certified search below reads, so the sample there
        // (a station solve a foot) stays last.
        let first = open == OpenGaps::PinSample
            && costly(curve, surface)
            && !matches!(surface, Surface::Procedural(_));
        let sampled = if first {
            sampled_within(
                id, face, curve, interval, surface, re, &mut seen, budget, stop, out,
            )?
        } else {
            None
        };
        let v = if let Some(v) = sampled {
            v
        } else {
            let r =
                scx_surface::curve_surface_gap(curve, interval, surface, decide(re), budget, stop);
            at_own_record(verdict(r, re)?, edge.accuracy(), re, on_faces)
        };
        let v = match (v, open, first) {
            (v @ Verdict::Open(..), OpenGaps::PinSample, false) => sampled_within(
                id, face, curve, interval, surface, re, &mut seen, budget, stop, out,
            )?
            .unwrap_or(v),
            (v, ..) => v,
        };
        match v {
            Verdict::Clean(_) => {}
            Verdict::Over(gap) => out.list.push(Finding::EdgeOffFace {
                edge: id,
                face,
                gap,
                allowed,
            }),
            Verdict::Open(gap, why) => out.undecided.push(Undecided::EdgeOffFace {
                edge: id,
                face,
                gap,
                allowed,
                why,
            }),
            Verdict::Procedural => out.undecided.push(Undecided::Procedural { edge: id, face }),
            Verdict::NotFinite => out.undecided.push(Undecided::NotFinite {
                edge: id,
                face: Some(face),
            }),
        }
    }
    degenerate(id, curve, interval, re, budget, out);
    Ok(())
}

/// The Sample arm of the edge/face gap site (row `PF3509`, [`OpenGaps::PinSample`]): the pin's
/// sampled edge/face gap of `face` ([`scx_surface::sampled_curve_surface_gap`], the pin's
/// `calc_max_edge_face_gap`, which its model check holds to the edge's tolerance, test 13).
/// Clean, `[0, sample]`, where the sample is within `allowed`; `None` where it is past it, not
/// finite, or its foot search fails: a sample past the allowance is not a proved finding.
/// Read where the pin reads it (row `PF4440`): a face's question on a [`costly`] pair and not
/// a procedural face takes it before any certified search (the pin runs none there), and the
/// search decides only what the sample leaves past the allowance; any other question, use or
/// face, takes it only once its certified search left the question open (a procedural face's
/// pin route is the net's certified bound, its `blend_rail_gap`, which the search reads, where
/// a sample costs a station solve a foot). Either way one method follows the other only where
/// the first decided nothing, so nothing runs twice. The edge is listed in [`Found::unchecked`]
/// owing [`Owed::EdgeFaceGap`] as the arm starts (sites-review-1 R1), whatever it decides. One
/// sample a face an edge (`seen`): a seam's two uses and the face's own question read the same
/// curve against the same surface.
// perf: one sample of 20 feet (more on a NURBS curve with many spans) per face an edge under
// Proofs::Sample only, in place of the certified searches it settles on a costly pair; Prove
// and Defer never run it.
#[allow(clippy::too_many_arguments)]
fn sampled_within(
    id: EdgeId,
    face: FaceId,
    curve: &Curve,
    interval: &Extent1d,
    surface: &Surface,
    allowed: f64,
    seen: &mut Vec<(FaceId, Option<f64>)>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<Option<Verdict>, CheckError> {
    let gap = if let Some(&(_, g)) = seen.iter().find(|(f, _)| *f == face) {
        g
    } else {
        let g = pin_sample(id, curve, interval, surface, budget, stop, out)?;
        seen.push((face, g));
        g
    };
    Ok(gap
        .filter(|&g| g <= allowed)
        .and_then(|g| Bracket::new(0.0, g))
        .map(Verdict::Clean))
}

/// Whether an edge's certified gap searches against `surface` cost more than the pin's samples
/// (row `PF4440`): a NURBS curve, or a NURBS or procedural surface. An analytic curve on an
/// analytic surface is settled in closed form or a few pieces, so it stays proved, and owes
/// nothing, in every mode.
const fn costly(curve: &Curve, surface: &Surface) -> bool {
    matches!(curve, Curve::Nurbs(_))
        || matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_))
}

/// A use's lift read at the pin's trim samples first, under [`OpenGaps::PinSample`]
/// ([`scx_surface::pcurve_trim_seen_gap`], the pin's `sampled_trim_gap`, the gate of the
/// sampled arm of `BoundSite::PcurveEdgeGap`, row `PF3744`): Clean `[0, 2 s]` where twice the
/// largest distance seen is within `allowed`, and the edge is listed owing
/// [`Owed::PcurveTrimSampled`]; `None` (not seen, or past it), and the certified search decides.
/// The samples pick the route before any search runs; nothing runs twice.
// perf: the pin's trim samples (point evaluations, no foot search) per use under
// Proofs::Sample only, in place of the certified search they settle (row PF4440).
fn sampled_use(
    id: EdgeId,
    u: Use<'_>,
    surface: &Surface,
    curve: &Curve,
    interval: &Extent1d,
    allowed: f64,
    out: &mut Found,
) -> Option<Verdict> {
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return None;
    };
    let seen = scx_surface::pcurve_trim_seen_gap(surface, pc, curve, interval)?.mm() * 2.0;
    if seen.is_nan() || seen > allowed {
        return None;
    }
    out.unchecked.push((id, Owed::PcurveTrimSampled));
    Bracket::new(0.0, seen).map(Verdict::Clean)
}

/// The pin's sampled edge/face gap in mm ([`scx_surface::sampled_curve_surface_gap`]); the
/// edge is listed owing [`Owed::EdgeFaceGap`] as the arm starts. `None` where a distance is
/// not finite or a foot search fails.
fn pin_sample(
    id: EdgeId,
    curve: &Curve,
    interval: &Extent1d,
    surface: &Surface,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<Option<f64>, CheckError> {
    out.unchecked.push((id, Owed::EdgeFaceGap));
    match scx_surface::sampled_curve_surface_gap(curve, interval, surface, budget, stop) {
        Ok(gap) => Ok(gap.map(Length::mm)),
        Err(scx_surface::SurfaceError::Stopped) => Err(CheckError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// The bracket `[0, acc]` of use `u`'s record where it is [`Basis::Deferred`] with its accuracy
/// within `allowed` (`min(rb, re)`: a stated bound between `re` and `rb` would leave the face's
/// question open and buy a curve-to-surface search instead), and the proof the record owes;
/// `None` where the use is proved. Screened first: a pcurve image seen
/// ([`scx_surface::pcurve_seen_gap`]) farther from the curve than the stated accuracy, or one
/// the screen cannot read, is proved, so a fault keeps its certified finding. The screen picks
/// the route before any proof runs; it decides no finding.
// perf: the screen's 16 point evaluations a span, on each Deferred use read under Defer
// (PF3242 figures in docs/research/88 "fast-check-2").
fn stated_deferred(
    u: Use<'_>,
    surface: &Surface,
    curve: &Curve,
    interval: &Extent1d,
    allowed: f64,
) -> Option<(Bracket, Owed)> {
    let r = u.bound()?;
    let owed = r.basis.deferred()?;
    let acc = r.acc.length().mm();
    if acc > allowed {
        return None;
    }
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return None;
    };
    let seen = scx_surface::pcurve_seen_gap(surface, pc, curve, interval)?;
    if seen.mm() > acc {
        return None;
    }
    Some((Bracket::new(0.0, acc)?, owed))
}

fn min_opt(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// A curve edge's use against the edge, to `rb`. Where the use's bound is wider than the
/// edge's, the search aims at the edge's reach first: a lift within it settles the face too.
#[allow(clippy::too_many_arguments)]
fn use_gap(
    surface: &Surface,
    u: Use<'_>,
    curve: &Curve,
    interval: &Extent1d,
    rb: f64,
    re: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, CheckError> {
    let run = |a: f64, budget: &mut Budget| -> Result<Bracket, GapError> {
        match u.geom() {
            UseGeom::Pcurve { curve: pc, .. } => {
                scx_surface::pcurve_edge_gap(surface, pc, curve, interval, decide(a), budget, stop)
            }
            UseGeom::Point(p) => lift_gap(
                surface,
                Lift::Point(*p),
                Target::Curve(curve, interval),
                a,
                budget,
                stop,
            ),
        }
    };
    let first = rb.min(re);
    if let Some(b) = compose::upper(u, first, budget, stop).and_then(|gap| Bracket::new(0.0, gap)) {
        return Ok(Verdict::Clean(b));
    }
    let v = verdict(run(first, budget), rb)?;
    if first < rb
        && let Verdict::Open(..) = v
    {
        return verdict(run(rb, budget), rb);
    }
    Ok(v)
}

fn use_verdict(edge: EdgeId, fin: Fin, allowed: f64, v: Verdict, out: &mut Found) {
    let allowed = Length::from_mm(allowed);
    match v {
        Verdict::Clean(_) => {}
        Verdict::Over(gap) => out.list.push(Finding::PcurveOffEdge {
            edge,
            fin,
            gap,
            allowed,
        }),
        Verdict::Open(gap, why) => out.undecided.push(Undecided::PcurveOffEdge {
            edge,
            fin,
            gap,
            allowed,
            why,
        }),
        Verdict::Procedural => out.undecided.push(Undecided::Procedural {
            edge,
            face: fin.face,
        }),
        Verdict::NotFinite => out.undecided.push(Undecided::NotFinite {
            edge,
            face: Some(fin.face),
        }),
    }
}

/// What a use lifts from its face.
#[derive(Clone, Copy)]
enum Lift<'a> {
    Pcurve(&'a Curve2, Extent1d),
    Point(Point2),
}

fn lift_of(u: Use<'_>) -> Lift<'_> {
    match u.geom() {
        UseGeom::Pcurve { curve, interval } => Lift::Pcurve(curve, *interval),
        UseGeom::Point(p) => Lift::Point(*p),
    }
}

/// What the lift is measured against.
#[derive(Clone, Copy)]
enum Target<'a> {
    Point(Point3),
    Curve(&'a Curve, &'a Extent1d),
}

/// A piece of a lift search: its range and the upper bound over it.
struct Piece {
    a: f64,
    b: f64,
    upper: f64,
    /// The distance's lower bound at the piece's middle.
    low: f64,
}

impl PartialEq for Piece {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Piece {}
impl PartialOrd for Piece {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Piece {
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.a.total_cmp(&self.a))
    }
}

fn ivl_box(e: Option<scx_num::extent3d::Extent3d>) -> Option<[Ivl; 3]> {
    e.map(|e| {
        let (lo, hi) = (e.min(), e.max());
        [
            Ivl::new(lo.x, hi.x),
            Ivl::new(lo.y, hi.y),
            Ivl::new(lo.z, hi.z),
        ]
    })
}

fn norm(v: [Ivl; 3]) -> Ivl {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// The pcurve's points over `t`. A line's coordinate that is constant, or the parameter
/// itself or its negative, is exact: a collapsed side's pcurve runs on the surface's domain
/// from corner to corner, and outward rounding would take it past the net there, where the
/// surface has no control hull to bound it by.
fn image_over(pc: &Curve2, t: Ivl) -> Point2<Ivl> {
    let p = pc.point_over(t);
    let Curve2::Line(l) = pc else { return p };
    let (o, d) = (l.origin(), l.direction());
    let exact = |o: f64, d: f64, rounded: Ivl| match (o, d) {
        (_, 0.0) => Ivl::from(o),
        (0.0, 1.0) => t,
        (0.0, -1.0) => -t,
        _ => rounded,
    };
    Point2::new(exact(o.x, d.x, p.x), exact(o.y, d.y, p.y))
}

/// The enclosed distance between the lift and the target over `t`.
fn lift_at(surface: &Surface, lift: Lift<'_>, target: Target<'_>, t: Ivl) -> Option<Ivl> {
    let uv = match lift {
        Lift::Pcurve(pc, _) => image_over(pc, t),
        Lift::Point(p) => Point2::new(Ivl::from(p.x), Ivl::from(p.y)),
    };
    let s = ivl_box(
        Extent2d::from_corners(Point2::new(uv.x.lo, uv.y.lo), Point2::new(uv.x.hi, uv.y.hi))
            .and_then(|e| surface.box_over(e)),
    )?;
    let c = match target {
        Target::Point(p) => [Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)],
        Target::Curve(c, _) => {
            let p = c.point_over(t);
            [p.x, p.y, p.z]
        }
    };
    let d = norm([s[0] - c[0], s[1] - c[1], s[2] - c[2]]);
    (d.lo.is_finite() && d.hi.is_finite()).then_some(d)
}

/// The largest distance of a use's lift from `target`, by branch and bound on the direct
/// enclosure (first order: these are short, or constant, lifts), to
/// [`decide`]`(allowed)`, one budget unit per piece.
fn lift_gap(
    surface: &Surface,
    lift: Lift<'_>,
    target: Target<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    let range = match (lift, target) {
        (Lift::Pcurve(_, i), _) | (Lift::Point(_), Target::Curve(_, &i)) => (i.min(), i.max()),
        (Lift::Point(_), Target::Point(_)) => (0.0, 0.0),
    };
    let width = NEAR * allowed;
    let mut lower = 0.0_f64;
    let mut heap = BinaryHeap::new();
    // A piece's evaluation fails short (`Some`) or not finite (`None`).
    let eval = |a: f64, b: f64, budget: &mut Budget| -> Result<Piece, Option<Short>> {
        budget.charge(1).map_err(|e| Some(Short::Exhausted(e)))?;
        let at = lift_at(surface, lift, target, Ivl::from(0.5 * (a + b))).ok_or(None)?;
        let over = lift_at(surface, lift, target, Ivl::new(a, b)).ok_or(None)?;
        Ok(Piece {
            a,
            b,
            upper: over.hi,
            low: at.lo.max(0.0),
        })
    };
    let short = |reached: Option<Bracket>, why: Option<Short>| match (reached, why) {
        (Some(reached), Some(why)) => GapError::Undecided { reached, why },
        _ => GapError::NotFinite,
    };
    let first = eval(range.0, range.1, budget)
        .map_err(|why| short(Bracket::new(0.0, f64::INFINITY), why))?;
    lower = lower.max(first.low);
    heap.push(first);
    loop {
        let upper = heap.peek().map_or(0.0, |p| p.upper).max(lower);
        let reached = Bracket::new(lower, upper).ok_or(GapError::NotFinite)?;
        if reached.exceeds(allowed).is_some() || reached.width() <= width {
            return Ok(reached);
        }
        if stop.is_set() {
            return Err(short(Some(reached), Some(Short::Stopped)));
        }
        let Some(top) = heap.pop() else {
            return Ok(reached);
        };
        let m = 0.5 * (top.a + top.b);
        if !(top.a < m && m < top.b) {
            return Err(short(Some(reached), Some(Short::Precision)));
        }
        for (a, b) in [(top.a, m), (m, top.b)] {
            let p = eval(a, b, budget).map_err(|why| short(Some(reached), why))?;
            lower = lower.max(p.low);
            heap.push(p);
        }
    }
}

/// A curve edge no wider than its reach (74 Q5). Its diameter is bounded below by points and
/// above by the farthest pair of piece boxes; a lower bound past the reach (every real edge)
/// ends it at once.
fn degenerate(
    edge: EdgeId,
    curve: &Curve,
    interval: &Extent1d,
    re: f64,
    budget: &mut Budget,
    out: &mut Found,
) {
    // A span with a closed form (a line's, a circle's over half a turn) is decided exactly
    // from the curve's stored data (row PF3449): an edge the zone long to the last bit of its
    // coordinates, where every double enclosure of its points straddles the reach, is a real
    // edge or a degenerate one, as scx-local's replacement decides it when it makes the edge.
    if let Some(span) = curve.exact_span(interval) {
        budget.record(1);
        if span.within(re) {
            // The exact span is within the reach, so its enclosure is cut to it.
            let length = span.length();
            let lower = length.lo.max(0.0).min(re);
            if let Some(extent) = Bracket::new(lower, length.hi.clamp(lower, re)) {
                out.list.push(Finding::DegenerateEdge {
                    edge,
                    extent,
                    allowed: Length::from_mm(re),
                });
            }
        }
        return;
    }
    let (lo, hi) = (interval.min(), interval.max());
    let at = |k: usize, n: usize| lo + (hi - lo) * (k as f64 / n as f64);
    let point = |t: Ivl| {
        let p = curve.point_over(t);
        [p.x, p.y, p.z]
    };
    let samples: Vec<[Ivl; 3]> = (0..DIAMETER_SAMPLES)
        .map(|k| point(Ivl::from(at(k, DIAMETER_SAMPLES - 1))))
        .collect();
    budget.record(DIAMETER_SAMPLES as u64);
    let mut lower = 0.0_f64;
    for p in [samples.first(), samples.get(DIAMETER_SAMPLES / 2)]
        .into_iter()
        .flatten()
    {
        for q in &samples {
            let d = norm([p[0] - q[0], p[1] - q[1], p[2] - q[2]]);
            if d.lo.is_finite() {
                lower = lower.max(d.lo);
            }
        }
    }
    if lower > re {
        return;
    }
    let allowed = Length::from_mm(re);
    let mut upper = f64::INFINITY;
    let mut n = DIAMETER_PIECES;
    for _ in 0..3 {
        if budget.charge(n as u64).is_err() {
            break;
        }
        let boxes: Vec<[Ivl; 3]> = (0..n)
            .map(|k| point(Ivl::new(at(k, n), at(k + 1, n))))
            .collect();
        let mut far = 0.0_f64;
        for (i, a) in boxes.iter().enumerate() {
            for b in boxes.iter().skip(i) {
                // The farthest two points of the boxes: per axis the larger end difference.
                let axis = |a: Ivl, b: Ivl| {
                    let x = (b - Ivl::from(a.lo)).hi.max((a - Ivl::from(b.lo)).hi);
                    Ivl::from(x.max(0.0))
                };
                far = far.max(norm([axis(a[0], b[0]), axis(a[1], b[1]), axis(a[2], b[2])]).hi);
            }
        }
        upper = upper.min(if far.is_nan() { f64::INFINITY } else { far });
        if upper <= re {
            break;
        }
        n *= 2;
    }
    match Bracket::new(lower, upper.max(lower)) {
        Some(extent) if upper <= re => out.list.push(Finding::DegenerateEdge {
            edge,
            extent,
            allowed,
        }),
        Some(extent) => out.undecided.push(Undecided::DegenerateEdge {
            edge,
            extent,
            allowed,
            why: if upper.is_finite() {
                Why::Enclosure
            } else {
                Why::Exhausted
            },
        }),
        None => out
            .undecided
            .push(Undecided::NotFinite { edge, face: None }),
    }
}

/// The sort key of a finding: kind, then the entities it names, then the parameter.
pub(crate) fn finding_key(f: &Finding) -> (u8, Entity, Option<Entity>, u8, u64) {
    let fin = |fin: &Fin| (Some(Entity::Face(fin.face)), fin.sense as u8);
    match f {
        Finding::VertexNotManifold { vertex, .. } => (0, Entity::Vertex(*vertex), None, 0, 0),
        Finding::NotSolid { shell } => (1, Entity::Shell(*shell), None, 0, 0),
        Finding::InsideOut { shell, .. } => (29, Entity::Shell(*shell), None, 0, 0),
        Finding::ShellMisplaced { shell } => (30, Entity::Shell(*shell), None, 0, 0),
        Finding::EdgeOffFace { edge, face, .. } => {
            (2, Entity::Edge(*edge), Some(Entity::Face(*face)), 0, 0)
        }
        Finding::PcurveOffEdge { edge, fin: f, .. } => {
            let (face, sense) = fin(f);
            (3, Entity::Edge(*edge), face, sense, 0)
        }
        Finding::VertexOffEdge {
            vertex, edge, at, ..
        } => (
            4,
            Entity::Edge(*edge),
            Some(Entity::Vertex(*vertex)),
            0,
            at.to_bits(),
        ),
        Finding::DegenerateEdge { edge, .. } => (5, Entity::Edge(*edge), None, 0, 0),
        Finding::WideVertex { vertex, .. } => (6, Entity::Vertex(*vertex), None, 0, 0),
        Finding::WideEdge { edge, .. } => (7, Entity::Edge(*edge), None, 0, 0),
        Finding::LooseEdge { edge, .. } => (8, Entity::Edge(*edge), None, 0, 0),
        Finding::VerticesWithinCoincidence { a, b, .. } => {
            (10, Entity::Vertex(*a), Some(Entity::Vertex(*b)), 0, 0)
        }
        Finding::EdgesWithinCoincidence { a, b, .. } => {
            (22, Entity::Edge(*a), Some(Entity::Edge(*b)), 0, 0)
        }
        Finding::EdgeAlongChain { edge, chain, .. } => chain_key(*edge, *chain),
        Finding::OddEuler { face, .. } => (23, Entity::Face(*face), None, 0, 0),
        Finding::TubeNotClear {
            entity, reaches, ..
        } => (15, *entity, Some(*reaches), 0, 0),
        Finding::FacesCross { a, b, .. } => (11, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Finding::ShellsTouch { a, b, .. } => (21, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Finding::RadialOrder { edge, at, .. } => {
            (14, Entity::Edge(*edge), None, 0, at.lo.to_bits())
        }
        Finding::LoopsCross { face, a, b, .. } => loops_key(18, *face, *a, *b),
        Finding::EdgesOverlap { face, a, b, .. } => loops_key(19, *face, *a, *b),
        Finding::SurfaceFlaw { face, .. } => (16, Entity::Face(*face), None, 0, 0),
        Finding::FaceFolds { face, .. } => (26, Entity::Face(*face), None, 0, 0),
        Finding::FacePinched { face, at } => (28, Entity::Face(*face), None, 0, at.z.to_bits()),
        Finding::Slit { face, edge, .. } => {
            (27, Entity::Face(*face), Some(Entity::Edge(*edge)), 0, 0)
        }
        Finding::LoopNotNested { face, inner, .. } => {
            (20, Entity::Face(*face), None, 0, *inner as u64)
        }
        Finding::TrimShape {
            face,
            edge,
            fault,
            at,
            ..
        } => (
            17,
            Entity::Face(*face),
            Some(Entity::Edge(*edge)),
            *fault as u8,
            at.to_bits(),
        ),
        Finding::CurveShape { edge, test, at } => {
            (24, Entity::Edge(*edge), None, test.pin_test(), at.to_bits())
        }
    }
}

/// Two edges of a face; two crossings of one pair stay in the order they were found.
/// The sort key of an edge along a chain (`PF2767`): the edge, the chain's first edge, then
/// its second.
fn chain_key(edge: EdgeId, [a, b]: [EdgeId; 2]) -> (u8, Entity, Option<Entity>, u8, u64) {
    (
        25,
        Entity::Edge(edge),
        Some(Entity::Edge(a)),
        0,
        u64::from(b.raw()),
    )
}

fn loops_key(
    kind: u8,
    face: FaceId,
    a: EdgeId,
    b: EdgeId,
) -> (u8, Entity, Option<Entity>, u8, u64) {
    let b = u64::from(b.raw());
    (kind, Entity::Face(face), Some(Entity::Edge(a)), 0, b)
}

/// The sort key of an undecided question, as [`finding_key`].
pub(crate) fn undecided_key(u: &Undecided) -> (u8, Entity, Option<Entity>, u8, u64) {
    match u {
        Undecided::EdgeOffFace { edge, face, .. } => {
            (2, Entity::Edge(*edge), Some(Entity::Face(*face)), 0, 0)
        }
        Undecided::PcurveOffEdge { edge, fin, .. } => (
            3,
            Entity::Edge(*edge),
            Some(Entity::Face(fin.face)),
            fin.sense as u8,
            0,
        ),
        Undecided::VertexOffEdge {
            vertex, edge, at, ..
        } => (
            4,
            Entity::Edge(*edge),
            Some(Entity::Vertex(*vertex)),
            0,
            at.to_bits(),
        ),
        Undecided::DegenerateEdge { edge, .. } => (5, Entity::Edge(*edge), None, 0, 0),
        Undecided::Procedural { edge, face } => {
            (8, Entity::Edge(*edge), Some(Entity::Face(*face)), 0, 0)
        }
        Undecided::NotFinite { edge, face } => {
            (9, Entity::Edge(*edge), face.map(Entity::Face), 0, 0)
        }
        Undecided::VerticesWithinCoincidence { a, b, .. } => {
            (10, Entity::Vertex(*a), Some(Entity::Vertex(*b)), 0, 0)
        }
        Undecided::EdgesWithinCoincidence { a, b, .. } => {
            (22, Entity::Edge(*a), Some(Entity::Edge(*b)), 0, 0)
        }
        Undecided::EdgeAlongChain { edge, chain, .. } => chain_key(*edge, *chain),
        Undecided::TubeNotClear {
            entity, reaches, ..
        } => (15, *entity, Some(*reaches), 0, 0),
        Undecided::FacesCross { a, b, .. } => (11, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Undecided::ShellsTouch { a, b, .. } => (21, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Undecided::SsiRefused { a, b, .. } => (12, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Undecided::FacesTangent { a, b, .. } => {
            (13, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0)
        }
        Undecided::LoopsCross { face, a, b, .. } => loops_key(18, *face, *a, *b),
        Undecided::RadialOrder { edge, at, .. } => {
            (14, Entity::Edge(*edge), None, 0, at.lo.to_bits())
        }
        Undecided::FaceFolds { face } => (26, Entity::Face(*face), None, 0, 0),
        Undecided::CurveShape { edge, .. } => (24, Entity::Edge(*edge), None, 0, 0),
        Undecided::InsideOut { shell, .. } => (29, Entity::Shell(*shell), None, 0, 0),
        Undecided::ShellMisplaced { shell, .. } => (30, Entity::Shell(*shell), None, 0, 0),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::Vec3;
    use scx_surface::Sphere;

    use super::*;

    fn circle(r: f64) -> Curve {
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// The arc of radius `r` over `[0, PI]`: the double `PI` is under the true half turn, so
    /// the arc has no exact span and its diameter (`2 r` to `1e-32` of itself) is enclosed.
    fn degenerate_of(r: f64, re: f64, budget: &mut Budget) -> Found {
        let mut out = Found::default();
        let half = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
        degenerate(EdgeId::from_raw(0), &circle(r), &half, re, budget, &mut out);
        out
    }

    use scx_brep::EdgeId;

    /// A half circle's diameter is `2 r`: one of radius `r` in `(re / 6.1, re / 2]` passes
    /// finish's 8-segment length test (`6.12 r > re`) and is degenerate; one of `0.6 re` is
    /// not, and is ended by its samples alone.
    #[test]
    fn a_circle_within_its_reach_is_degenerate() {
        let re = 1e-5;
        for r in [0.2 * re, 0.4 * re, 0.45 * re] {
            let out = degenerate_of(r, re, &mut Budget::unlimited());
            let [
                Finding::DegenerateEdge {
                    extent, allowed, ..
                },
            ] = out.list[..]
            else {
                panic!("{r}: {:?} {:?}", out.list, out.undecided);
            };
            assert!(extent.lower() <= 2.0 * r && 2.0 * r <= extent.upper());
            assert_eq!(allowed.mm(), re);
        }
        for r in [0.6 * re, 1.0, 100.0] {
            let mut b = Budget::unlimited();
            let out = degenerate_of(r, re, &mut b);
            assert!(out.list.is_empty() && out.undecided.is_empty(), "{r}");
            assert_eq!(b.used(), DIAMETER_SAMPLES as u64);
        }
        // At the allowance the boxes cannot decide: undecided, never a finding.
        let out = degenerate_of(0.5 * re, re, &mut Budget::unlimited());
        assert!(out.list.is_empty(), "{:?}", out.list);
        // The whole turn's diameter is `2 r` exactly (row PF3449): at the allowance a finding,
        // a unit in the last place over it none, each for one unit.
        let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        for (r, found) in [(0.5 * re, 1), (0.5 * f64::next_up(re), 0)] {
            let (mut out, mut b) = (Found::default(), Budget::unlimited());
            degenerate(EdgeId::from_raw(0), &circle(r), &turn, re, &mut b, &mut out);
            assert!(out.undecided.is_empty() && b.used() == 1, "{r}");
            assert_eq!(out.list.len(), found, "{r}");
        }
        // Out of budget: undecided with why.
        let out = degenerate_of(0.2 * re, re, &mut Budget::new(10));
        assert!(matches!(
            out.undecided[..],
            [Undecided::DegenerateEdge {
                why: Why::Exhausted,
                ..
            }]
        ));
    }

    /// A line edge the zone long at coordinates near 10, where a double enclosure of its
    /// points straddles the reach by a unit or two in their last place (row PF3449): one ulp
    /// past the zone is no finding and nothing undecided, one ulp short of it is degenerate,
    /// each for one budget unit.
    #[test]
    fn a_line_the_zone_long_to_one_ulp_is_decided() {
        let re = 1e-5;
        let mut past = 10.0 + re;
        while past - 10.0 <= re {
            past = f64::next_up(past);
        }
        while f64::next_down(past) - 10.0 > re {
            past = f64::next_down(past);
        }
        let line = Curve::Line(
            scx_curve::Line::new(Point3::new(3.0, 10.0, -7.0), Vec3::new(0.0, 1.0, 0.0)).unwrap(),
        );
        for (end, degenerate_edge) in [(past, false), (f64::next_down(past), true)] {
            let mut out = Found::default();
            let mut b = Budget::unlimited();
            let over = Extent1d::new(10.0, end).unwrap();
            degenerate(EdgeId::from_raw(0), &line, &over, re, &mut b, &mut out);
            assert!(out.undecided.is_empty(), "{end}: {:?}", out.undecided);
            assert_eq!(out.list.len(), usize::from(degenerate_edge), "{end}");
            assert_eq!(b.used(), 1);
        }
    }

    fn sphere() -> Surface {
        Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap())
    }

    /// A pole's lift against its vertex: a point use and a pcurve along the pole's line are
    /// the pole, to rounding; a vertex moved `d` off is `d` off.
    #[test]
    fn a_pole_lift_is_bracketed_against_its_vertex() {
        let s = sphere();
        let pole = Point3::new(0.0, 0.0, 2.0);
        let line = Curve2::Line(
            scx_curve::Line2::new(
                Point2::new(0.0, 1.0),
                scx_num::vector2d::Vec2::new(1.0, 0.0),
            )
            .unwrap(),
        );
        let lifts = [
            Lift::Point(Point2::new(0.3, 1.0)),
            Lift::Pcurve(&line, Extent1d::new(0.0, 0.9).unwrap()),
        ];
        for lift in lifts {
            for (d, allowed, over) in [(0.0, 1e-9, false), (1e-4, 1e-5, true), (1e-6, 1e-5, false)]
            {
                let target = pole + Vec3::new(0.0, d, 0.0);
                let mut budget = Budget::unlimited();
                let b = lift_gap(
                    &s,
                    lift,
                    Target::Point(target),
                    allowed,
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap();
                assert!(b.lower() <= d && d <= b.upper() + 1e-15, "{d}: {b:?}");
                assert_eq!(b.exceeds(allowed), Some(over), "{d}: {b:?}");
                assert!(budget.used() < 1000, "{}", budget.used());
            }
        }
    }

    /// The collapsed side of a net (a round that closes to a point) is its vertex whichever
    /// way its pcurve runs, and is read at the side's own control points: no subdivision.
    #[test]
    fn a_nets_collapsed_side_is_its_vertex() {
        let knots = |p: usize| {
            let k = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            scx_nurbs::KnotVector::new(p, k).unwrap()
        };
        let pts = (0..3)
            .flat_map(|i| {
                let x = f64::from(i);
                [[x, 0.0, 1.0], [x, x, 1.0], [x, x, 1.0 + x]]
            })
            .collect();
        let net = scx_nurbs_surface::Net::new(3, 3, pts).unwrap();
        let net = scx_nurbs_surface::NurbsSurface::new(knots(2), knots(2), net, None).unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        for (dir, over) in [(1.0, (0.0, 1.0)), (-1.0, (-1.0, 0.0))] {
            let line = scx_curve::Line2::new(
                Point2::new(0.0, 0.0),
                scx_num::vector2d::Vec2::new(0.0, dir),
            );
            let line = Curve2::Line(line.unwrap());
            let over = Extent1d::new(over.0, over.1).unwrap();
            let mut budget = Budget::unlimited();
            let b = lift_gap(
                &s,
                Lift::Pcurve(&line, over),
                Target::Point(Point3::new(0.0, 0.0, 1.0)),
                1e-5,
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(b.exceeds(1e-5), Some(false), "{b:?}");
            assert!(budget.used() < 100, "{}", budget.used());
        }
    }

    /// Row `PF3098` (gap-review-1 F1): a straddling bracket is decided by the use's own
    /// certified record only when it is at most [`NEAR`] of its allowance wide. A wider one, as
    /// a procedural net's padded search can leave, stays open though the record is within the
    /// allowance and past the bracket's lower end.
    #[test]
    fn a_record_decides_only_a_straddle_at_most_near_wide() {
        use scx_num::cert::{Cert, Method, Reads};
        use scx_num::units::Accuracy;

        let allowed = 5e-5;
        let record = Recorded {
            acc: Accuracy::new(Length::from_mm(allowed)).unwrap(),
            basis: Basis::Certified(Cert {
                claim: Claim::PcurveOnSurface,
                bound: Length::from_mm(allowed),
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        };
        let straddle = |half: f64| {
            let b = Bracket::new(allowed * (1.0 - half), allowed * (1.0 + half)).unwrap();
            (b, Verdict::Open(b, Why::AtAllowance))
        };
        // A tenth of NEAR wide: decided as [lower, bound].
        let (b, v) = straddle(0.05 * NEAR);
        let Verdict::Clean(c) = at_own_record(v, Some(&record), allowed, on_edge) else {
            panic!("a narrow straddle stays open");
        };
        assert_eq!((c.lower(), c.upper()), (b.lower(), allowed));
        // Twice NEAR wide, and a padded search's wide bracket: both stay open, as they were.
        for half in [NEAR, 0.5] {
            let (b, v) = straddle(half);
            assert!(
                matches!(
                    at_own_record(v, Some(&record), allowed, on_edge),
                    Verdict::Open(w, Why::AtAllowance) if w == b
                ),
                "{half}"
            );
        }
    }

    /// Row `PF3159`: an edge's face question left straddling its allowance is decided by the
    /// edge's own certified record of that question ([`Claim::CurveToIntersection`] or
    /// [`Claim::CurveOnSurfaces`], [`on_faces`]), as a use's is by its own; a use's claim
    /// ([`Claim::PcurveOnSurface`]) does not answer it, nor a record past the allowance or
    /// below the bracket's lower end.
    #[test]
    fn an_edge_record_decides_its_face_straddle() {
        use scx_num::cert::{Cert, Method, Reads};
        use scx_num::units::Accuracy;

        let allowed = 1e-5;
        let record = |claim: Claim, bound: f64| Recorded {
            acc: Accuracy::new(Length::from_mm(bound)).unwrap(),
            basis: Basis::Certified(Cert {
                claim,
                bound: Length::from_mm(bound),
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        };
        // An opened mouth's circle (thin_at_the_zone's ball): recorded 9.9999999996e-6, the
        // surface search's bracket [9.99999999074e-6, 1.0000000011e-5].
        let b = Bracket::new(9.999_999_990_74e-6, 1.000_000_001_1e-5).unwrap();
        let v = Verdict::Open(b, Why::AtAllowance);
        for claim in [Claim::CurveToIntersection, Claim::CurveOnSurfaces] {
            let r = record(claim, 9.999_999_999_6e-6);
            let Verdict::Clean(c) = at_own_record(v, Some(&r), allowed, on_faces) else {
                panic!("{claim:?}: the straddle stays open");
            };
            assert_eq!((c.lower(), c.upper()), (b.lower(), 9.999_999_999_6e-6));
            // The use's question is not the face's.
            assert!(matches!(
                at_own_record(v, Some(&r), allowed, on_edge),
                Verdict::Open(..)
            ));
        }
        for r in [
            record(Claim::PcurveOnSurface, 9.999_999_999_6e-6),
            record(Claim::CurveToIntersection, 1.000_000_000_1e-5),
            record(Claim::CurveToIntersection, 9.999_999_99e-6),
        ] {
            assert!(
                matches!(at_own_record(v, Some(&r), allowed, on_faces), Verdict::Open(w, _) if w == b),
                "{r:?}"
            );
        }
    }
}

/// Row `PF2744` (ea-review-1's F1-F3): [`trim_bound`] as its callers read it is a bound on
/// the trim's true distance from its edge wherever the body passes its gaps, whatever the
/// records say. Each body passes [`run`] at [`Scope::Full`]; the true lift is read from
/// below by points of the use's image (each a lower bound on its largest distance).
#[cfg(test)]
mod trim_tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::{Document, Draft};
    use scx_curve::Line2;
    use scx_num::units::Accuracy;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::{Kind, generate};

    use super::*;

    fn rec(mm: f64) -> Arc<Recorded> {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    }

    fn fin(d: Draft) -> Brep {
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    fn zone() -> f64 {
        Document::default().resolution().zone().mm()
    }

    /// The gaps pass, at every scope's strictest.
    fn passes(body: &Brep) {
        let g = run(
            body,
            Scope::Full,
            &[],
            None,
            DeferredRecords::Prove,
            OpenGaps::Undecided,
            &mut Budget::unlimited(),
            &Stop::new(),
            None,
        )
        .unwrap();
        assert!(
            g.list.is_empty() && g.undecided.is_empty(),
            "{:?} {:?}",
            g.list,
            g.undecided
        );
    }

    /// The largest distance, at 65 parameters, of `u`'s image from its edge (a curve edge's
    /// point at the same parameter, a collapsed edge's point): a lower bound on the lift.
    fn sampled(u: Use<'_>) -> f64 {
        let s = u.face().surface();
        let UseGeom::Pcurve {
            curve: pc,
            interval,
        } = u.geom()
        else {
            panic!("a pcurve use")
        };
        (0..=64)
            .map(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                let x = s.point(pc.point(t));
                let on = match u.edge().shape() {
                    EdgeShape::Curve { curve, .. } => curve.point(t),
                    EdgeShape::Collapsed => u.edge().start().point(),
                };
                (x - on).length()
            })
            .fold(0.0, f64::max)
    }

    /// A block's first face's first use bumped `off` across its line in uv at one knot, its
    /// bound recorded `bound`; the use's edge and its ends recorded `edge` where given.
    fn bumped_block(off: f64, bound: f64, edge: Option<f64>) -> (Brep, FaceId, EdgeId) {
        bumped_at(off, Some(bound), edge, 8.0)
    }

    fn bumped_at(
        off: f64,
        bound: Option<f64>,
        edge: Option<f64>,
        divisions: f64,
    ) -> (Brep, FaceId, EdgeId) {
        with_bump(off, bound, edge, |l, a, b, side| {
            let h = (b - a) / divisions;
            let at = [a, a + h, a + 2.0 * h, a + 3.0 * h, b];
            let pts = at
                .iter()
                .enumerate()
                .map(|(i, &t)| l.point(t) + if i == 2 { side } else { Vec2::new(0.0, 0.0) })
                .map(|p| [p.x, p.y])
                .collect();
            let mut knots = vec![a];
            knots.extend(at);
            knots.push(b);
            let knots = KnotVector::new(1, knots).unwrap();
            NurbsCurve::new(knots, pts, None).unwrap()
        })
    }

    fn with_bump(
        off: f64,
        bound: Option<f64>,
        edge: Option<f64>,
        bump: impl FnOnce(&Line2, f64, f64, Vec2) -> NurbsCurve<2>,
    ) -> (Brep, FaceId, EdgeId) {
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        let f = d.faces().next().unwrap().id();
        let u = &mut d.face_mut(f).unwrap().loops[0].uses[0];
        let UseGeom::Pcurve {
            curve: Curve2::Line(l),
            interval,
        } = &u.geom
        else {
            panic!("a block's use is a line")
        };
        let (a, b) = (interval.min(), interval.max());
        let dir = l.direction();
        let side = Vec2::new(-dir.y, dir.x) * (off / fmath::hypot(dir.x, dir.y));
        let bumped = bump(l, a, b, side);
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(bumped)),
            interval: *interval,
        };
        u.bound = bound.map(rec);
        let id = u.edge;
        if let Some(acc) = edge {
            let g = d.edge_mut(id).unwrap();
            g.accuracy = Some(rec(acc));
            for v in g.ends {
                d.vertex_mut(v).unwrap().accuracy = Some(rec(acc));
            }
        }
        (fin(d), f, id)
    }

    #[test]
    fn preview_rechecks_a_bumped_pcurve_on_an_unchanged_edge() {
        use scx_brep::op::PlainCx;
        let mut history = crate::PreviewChecks::default();
        let doc = Document::default();
        let clean = fin(generate(Kind::Block, 0, 1).unwrap().draft);
        // Endpoints and the eight equal steps at finish agree. Only the
        // pcurve changes, with an excursion between consecutive samples.
        let (bad, _, id) = bumped_at(10.0 * zone(), None, None, 16.0 * 2.0);
        let inspect =
            |b: &Brep| crate::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(inspect(&clean).is_proved());
        assert!(inspect(&bad).list.iter().any(|f| matches!(f,
            Finding::PcurveOffEdge { edge, .. } if *edge == id)));
        for b in [&clean, &bad, &clean] {
            assert_eq!(
                inspect(b),
                history.inspect(b, &mut PlainCx::new().cx(&doc)).unwrap()
            );
        }
    }

    /// One cubic control point off the line by 1.2 zones gives a lift of
    /// 1.2 * 3t(1-t)² zones. Its peak at t = 1/3 is above the edge record
    /// but still admits a flat corner band. A quarter-zone bracket lost it.
    #[test]
    fn a_half_zone_trim_leaves_room_for_its_corner_band() {
        let z = zone();
        let off = 1.2 * z;
        let (body, f, id) = with_bump(off, None, Some(0.5 * z), |l, a, b, side| {
            let h = (b - a) / 3.0;
            let pts = [
                l.point(a),
                l.point(a + h) + side,
                l.point(a + 2.0 * h),
                l.point(b),
            ]
            .map(|p| [p.x, p.y]);
            let knots = KnotVector::new(3, vec![a, a, a, a, b, b, b, b]).unwrap();
            NurbsCurve::new(knots, pts.to_vec(), None).unwrap()
        });
        passes(&body);
        let e = body.edge(id).unwrap();
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        let b = trim_bound(u, [e.accuracy()], z).unwrap();
        assert!(
            b >= off * (4.0 / 9.0) && b * core::f64::consts::SQRT_2 < z,
            "{b:e}"
        );
    }

    /// Row PF9821: a trim 0.36 zones off its edge, recorded at 0.38, is bounded to the finer width.
    #[test]
    fn a_trim_recorded_past_three_eighths_of_the_zone_is_bounded_closely() {
        let z = zone();
        // a cubic with one control point off by `off` stands off by `4/9 off` at most
        let (body, f, id) = with_bump(0.81 * z, None, Some(0.38 * z), |l, a, b, side| {
            let h = (b - a) / 3.0;
            let pts = [
                l.point(a),
                l.point(a + h) + side,
                l.point(a + 2.0 * h),
                l.point(b),
            ]
            .map(|p| [p.x, p.y]);
            let knots = KnotVector::new(3, vec![a, a, a, a, b, b, b, b]).unwrap();
            NurbsCurve::new(knots, pts.to_vec(), None).unwrap()
        });
        let e = body.edge(id).unwrap();
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        let b = lift(u, z).unwrap() / z;
        assert!((0.3599..=0.3601 + JOINT_WIDTH).contains(&b), "{b}");
    }

    /// One cubic control point displaced by `off` gives a maximum
    /// displacement of 4/9 of `off`. Both questions are finer than
    /// the width used when measuring a trim against the entire zone.
    #[test]
    fn a_small_joint_gap_is_decided_against_its_own_limit() {
        let z = zone();
        let off = 0.02 * z;
        let (body, f, id) = with_bump(off, None, None, |l, a, b, side| {
            let h = (b - a) / 3.0;
            let pts = [
                l.point(a),
                l.point(a + h) + side,
                l.point(a + 2.0 * h),
                l.point(b),
            ]
            .map(|p| [p.x, p.y]);
            let knots = KnotVector::new(3, vec![a, a, a, a, b, b, b, b]).unwrap();
            NurbsCurve::new(knots, pts.to_vec(), None).unwrap()
        });
        let e = body.edge(id).unwrap();
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        let fits =
            |limit| trim_within(u, limit, z, &mut Budget::new(1 << 14), &Stop::new()).unwrap();
        assert!(!fits(0.4 * off));
        assert!(fits(0.5 * off));
    }

    /// A trim of 22500 cubic spans, bumped up to 0.55 zones along its line beside an edge
    /// recorded at half a zone. The finer width takes more work than [`LIFT_WORK`] (the wider
    /// one, at 20000 spans, 80001 units against 91541), so the finer search gives the end it reached, not no bound.
    #[test]
    fn a_long_trim_near_the_limit_keeps_the_bound_its_search_reached() {
        const SPANS: usize = 22_500;
        let z = zone();
        let (body, f, id) = with_bump(0.55 * z, None, Some(0.5 * z), |l, a, b, side| {
            let last = 3 * SPANS;
            let pts = (0..=last)
                .map(|i| {
                    let w = 0.8 + 0.2 * ((i * 7919) % 1000) as f64 / 1000.0;
                    let on = i % 2 == 1 && i < last;
                    let p = l.point(a + (b - a) * i as f64 / last as f64);
                    p + if on { side * w } else { Vec2::new(0.0, 0.0) }
                })
                .map(|p| [p.x, p.y])
                .collect();
            let mut knots = vec![a; 4];
            for i in 1..SPANS {
                knots.extend([a + (b - a) * i as f64 / SPANS as f64; 3]);
            }
            knots.extend([b; 4]);
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap()
        });
        let e = body.edge(id).unwrap();
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        assert!(lift_to(u, JOINT_WIDTH * z).is_none(), "the finer does not");
        let got = lift(u, z);
        assert!(got.is_some_and(|b| b < 0.85 * z), "{got:?} of {z:e}");
    }

    /// Row PF7996: a use's lift is searched once for a pair and given again as found: each
    /// use of its own (a wall's seam has two on one face), the bound `trim_bound` gives.
    #[test]
    fn a_kept_lift_is_the_one_searched() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let made = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(5.0), mm(3.0), &doc);
        let body = made.unwrap().body;
        let zone = body.resolution().zone().mm();
        let edges: Vec<EdgeId> = body.edges().map(Edge::id).collect();
        let kept = KeptLifts::of(&body, &edges);
        let mut uses = 0;
        for u in body.faces().flat_map(scx_brep::Face::uses) {
            uses += 1;
            for _ in 0..3 {
                let got = trim_bound_by(u, [None], zone, Lifts::SEARCHED, &kept);
                assert_eq!(got, trim_bound(u, [None], zone));
            }
        }
        let searched = kept.0.values().filter(|k| k.get().is_some()).count();
        assert_eq!((uses, searched), (6, 6));
    }

    /// F1: the use's bound recorded at 100 zones and its lift 50, the edge unrecorded. The
    /// half-space rim and the edge ball pass the edge's record alone: that read the zone.
    #[test]
    fn a_use_bound_past_an_unrecorded_edge_bounds_its_trim() {
        let z = zone();
        let (body, f, id) = bumped_block(50.0 * z, 100.0 * z, None);
        passes(&body);
        let e = body.edge(id).unwrap();
        assert!(e.accuracy().is_none());
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        let truth = sampled(u);
        assert!(truth > 40.0 * z, "{truth:e}");
        let b = trim_bound(u, [e.accuracy()], z).unwrap();
        assert!(b >= truth && b <= allowance(u, z), "{b:e} vs {truth:e}");
    }

    /// F3: every record (the use's, the edge's, its ends') at 1e-9 mm, far under the zone,
    /// and the lift half a zone: the gaps prove only the zone, so no record caps the bound.
    #[test]
    fn records_under_the_zone_do_not_cap_a_trim() {
        let z = zone();
        let (body, f, id) = bumped_block(0.5 * z, 1e-9, Some(1e-9));
        passes(&body);
        let e = body.edge(id).unwrap();
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        let truth = sampled(u);
        assert!(truth > 0.4 * z, "{truth:e}");
        for b in [
            trim_bound(u, [e.accuracy()], z),
            trim_bound(
                u,
                [
                    e.accuracy(),
                    e.start().accuracy(),
                    e.end().accuracy(),
                    u.bound(),
                ],
                z,
            ),
        ] {
            let b = b.unwrap();
            assert!(b >= truth && b <= z, "{b:e} vs {truth:e}");
        }
    }

    /// F2: a cone's apex use (a collapsed edge, nothing recorded) moved two zones off the
    /// apex: the gaps allow `rb + re + rv`, three zones, and the half-space rim reads the
    /// use's distance from the apex.
    #[test]
    fn a_collapsed_use_off_its_point_within_its_allowance_bounds_its_trim() {
        let z = zone();
        let mut d = generate(Kind::Cone, 0, 1).unwrap().draft;
        let b0 = fin(d.clone());
        let (fid, eid) = b0
            .faces()
            .find_map(|f| {
                f.uses()
                    .find(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
                    .map(|u| (f.id(), u.edge().id()))
            })
            .unwrap();
        let surf = b0.face(fid).unwrap().surface().clone();
        let apex = b0.edge(eid).unwrap().start().point();
        let u = d
            .face_mut(fid)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| l.uses.iter_mut())
            .find(|u| u.edge == eid)
            .unwrap();
        let UseGeom::Pcurve {
            curve: Curve2::Line(l),
            interval,
        } = &u.geom
        else {
            panic!("the apex use is a line")
        };
        let (l, interval) = (*l, *interval);
        let p0 = l.point(0.5 * (interval.min() + interval.max()));
        // The step along -v that takes the image two zones from the apex.
        let off = |s: f64| (surf.point(p0 + Vec2::new(0.0, -s)) - apex).length();
        let mut hi = 1e-9;
        while off(hi) <= 2.0 * z {
            hi *= 1.5;
        }
        let mut lo = 0.0;
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if off(m) > 2.0 * z { hi = m } else { lo = m }
        }
        let moved = Line2::new(l.origin() + Vec2::new(0.0, -lo), l.direction()).unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Line(moved),
            interval,
        };
        let body = fin(d);
        passes(&body);
        let e = body.edge(eid).unwrap();
        let u = e.uses().find(|x| x.face().id() == fid).unwrap();
        let truth = sampled(u);
        assert!(truth > 1.5 * z, "{truth:e}");
        let b = trim_bound(u, [e.accuracy()], z).unwrap();
        assert!(b >= truth && b <= 3.0 * z, "{b:e} vs {truth:e}");
    }

    /// Row PF10201: the closed form of a ball's rim on a leaning chart is over every point's distance
    /// from its image, and no more than the largest of a whole turn's and what the turned copies differ
    /// by, where the circle stands off the ball, and where the ball and the edge were moved and the use
    /// was not.
    #[test]
    fn a_ball_s_rim_on_a_leaning_chart_is_bounded_in_closed_form() {
        let mm = Length::from_mm;
        let axis = |z: [f64; 3], x: [f64; 3]| {
            let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
            (v(z), v(x))
        };
        let (cz, cx) = axis([0.7, 0.1, 0.7], [-0.5, -0.6, 0.5]);
        let (rz, rx) = axis([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        // A turn and a shift.
        let to = [
            Vec3::new(0.6, 0.8, 0.0),
            Vec3::new(-0.224, 0.168, 0.96),
            Vec3::new(0.768, -0.576, 0.28),
        ];
        let turned = |v: Vec3| to[0] * v.x + to[1] * v.y + to[2] * v.z;
        let moved = |f: &Frame| {
            let o = Point3::new(1e3, -2e3, 5e2) + turned(f.origin().to_vec());
            Frame::new(o, turned(f.z().as_vec()), turned(f.x().as_vec())).unwrap()
        };
        let mut asked = 0;
        for (r, far) in [(2.0, 0.0), (5000.0, 0.0), (5000.0, 2e5)] {
            let c = Point3::new(far, -far, 0.5 * far);
            for (off, hair) in [(0.0, 0.0), (4e-6, 0.0), (0.0, 1e-9), (3e-6, 1e-10)] {
                for (up, out, sense) in [
                    (0.0, 0.0, Sense::Forward),
                    (0.4, 0.0, Sense::Reversed),
                    (0.0, 1e-3, Sense::Forward),
                ] {
                    let ball = Surface::Sphere(
                        scx_surface::Sphere::new(
                            moved(&Frame::new(c, cz, cx).unwrap()),
                            mm(r),
                            Sense::Forward,
                        )
                        .unwrap(),
                    );
                    let chart = scx_curve::Chart::new(
                        Frame::new(c, cz + rx * hair, cx).unwrap(),
                        Sense::Forward,
                        ChartKind::Sphere,
                    )
                    .unwrap();
                    let o = c + rz * (r * up) + rx * out;
                    let rim = r * (1.0f64 - up * up).sqrt() + off;
                    let circle = |f: Frame| Curve::Circle(Circle::new(f, mm(rim), sense).unwrap());
                    let edge = circle(moved(&Frame::new(o, rz, rx).unwrap()));
                    let near = rx + Vec3::new(0.0, hair, 0.0);
                    let own = circle(Frame::new(o, rz, near).unwrap());
                    let over = Extent1d::new(0.0, 1.5).unwrap();
                    let ends = [0.0, 1.5].map(|t| chart.inverse(own.point(t)));
                    let on = scx_curve::OnChart::new(own, chart, over, ends).unwrap();
                    let pc = Curve2::OnChart(Arc::new(on));
                    let bound = round_on_ball(&ball, &pc, &edge, &over).unwrap();
                    let seen = |to: f64| {
                        (0..=400)
                            .map(|i| to * f64::from(i) / 400.0)
                            .map(|t| (ball.point(pc.point(t)) - edge.point(t)).length())
                            .fold(0.0, f64::max)
                    };
                    let tag = format!("r {r} far {far} off {off} hair {hair} up {up} out {out}");
                    assert!(bound >= seen(1.5), "{tag}: {bound:e} {:e}", seen(1.5));
                    let slack = 4.0 * r * hair + 1e-10 * (1.0 + 1e-3 * (r + far));
                    let whole = off + out + slack;
                    assert!(bound <= whole, "{tag}: {bound:e} {whole:e}");
                    asked += 1;
                }
            }
        }
        assert_eq!(asked, 36);
        // Another curve, or another surface, has none.
        let line = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let f = Frame::new(Point3::ORIGIN, cz, cx).unwrap();
        let ball = scx_surface::Sphere::new(f, mm(2.0), Sense::Forward).unwrap();
        let circle = Curve::Circle(Circle::new(f, mm(2.0), Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let ball = Surface::Sphere(ball);
        assert_eq!(round_on_ball(&ball, &line, &circle, &over), None);
    }

    /// Row PF10201: a use on a copy whole turns up is evaluated at one double for the turns and the
    /// fraction, and its image leaves the edge by that rounding: the closed form pays for it, and is
    /// past what a use of the zone asks where the copy is too far up. Also where only the reference line's run
    /// past its own span brings the edge that far up.
    #[test]
    fn a_ball_s_rim_many_turns_up_pays_for_the_turns_rounding() {
        let r = 5000.0;
        let mm = Length::from_mm;
        let (z, x) = (Vec3::new(0.7, 0.1, 0.7), Vec3::new(-0.5, -0.6, 0.5));
        let f = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let ball = Surface::Sphere(scx_surface::Sphere::new(f, mm(r), Sense::Forward).unwrap());
        let chart = scx_curve::Chart::new(f, Sense::Forward, ChartKind::Sphere).unwrap();
        let edge = Curve::Circle(Circle::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, 1.5).unwrap();
        let ends = [0.0, 1.5].map(|t| chart.inverse(edge.point(t)));
        let on = |span: Extent1d, ends| {
            scx_curve::OnChart::new(edge.clone(), chart, span, ends).unwrap()
        };
        let ask = |on: scx_curve::OnChart, at: f64| {
            let pc = Curve2::OnChart(Arc::new(on));
            let seen = (ball.point(pc.point(at)) - edge.point(at)).length();
            (round_on_ball(&ball, &pc, &edge, &over).unwrap(), seen)
        };
        // What a use of the zone asks of the bound, for a rim at the plane it is read against.
        let limit = 0.5 * zone();
        for (turns, at, off) in [
            (0.0, 1.0, 0.0),
            (1.0, 1.0, 0.0),
            (-3.0, 1.0, 0.0),
            (2_097_152.0, 1.4925, 7.5e-6),
            (16_777_216.0, 1.0, 2.2e-5),
        ] {
            let up = on(over, ends).shifted([turns, 0.0]).unwrap();
            let (bound, seen) = ask(up, at);
            assert!(seen >= off, "{turns}: {seen:e}");
            assert!(bound >= seen, "{turns}: {bound:e} {seen:e}");
            assert_eq!(bound <= limit, off == 0.0, "{turns}: {bound:e}");
            assert!(off > 0.0 || bound < 1e-9, "{turns}: {bound:e}");
        }
        // A turn in every 1e-6 of the parameter, from a line made over no more than that.
        let span = Extent1d::new(0.0, 1e-6).unwrap();
        let steep = [ends[0], ends[0] + Vec2::new(1.0, 0.0)];
        for i in 0..=400 {
            let (bound, seen) = ask(on(span, steep), 1.5 * f64::from(i) / 400.0);
            assert!(bound >= seen && bound > limit, "{i}: {bound:e} {seen:e}");
        }
    }
}
