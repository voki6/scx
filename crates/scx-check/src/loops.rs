// Written for solidcorex. Apache-2.0.
//! A face's boundary crossing itself (row `PF776`): under [`Scope::Full`](crate::Scope), two
//! edges of one face that pass through each other, or that lie along each other, away from
//! a vertex they share. Neither `Draft::finish` nor the contract asks this: the records of
//! such a face are consistent, its loops close, and its volume is a number.
//!
//! **Which pairs.** Every edge with a curve that bounds the face, each once, of every loop,
//! against every other whose box comes within the pair's allowance: neighbours too, and a
//! NURBS edge against itself (a line or a conic over at most a period does not cross
//! itself). The pair's allowance `allowed` is the sum of the two edges' reaches: the true
//! edges lie anywhere within them. All of it is read in space, so a seam, a pole or a
//! pcurve's parameterization does not matter.
//!
//! **A crossing** ([`Finding::LoopsCross`]). Take a frame on the surface where the edges
//! meet: `T` along both, `N` across them, `up` the normal. Over a window of `x = T . p` where
//! both edges move along `T`, they are graphs `y_a(x)` and `y_b(x)`, and `D = y_a - y_b`.
//! With `D'` enclosed clear of zero over the window and `D` of opposite signs at its ends,
//! the pieces cross exactly once. Each graph's slope is enclosed, so an end of one piece
//! lies at least `|D| / sqrt(1 + slope^2)` from the whole of the other piece. Where that is past
//! `allowed` at both ends of the window, no movement of the two edges by their reaches
//! takes an end of one across the other, so the parity of their crossings cannot change: the
//! true edges cross. The window's patch of the surface must be one sheet over the frame's
//! plane, which its enclosed partials prove (a map of a convex box whose preconditioned
//! Jacobian has a positive definite symmetric part is one to one). The window is doubled
//! while the proof holds, and `depth` is the best bound reached.
//!
//! **Clear.** A pair of pieces is dropped when
//!
//! - their boxes are further apart than `allowed`, or their heights off the frame's plane are
//!   (each piece's height enclosed over its box and, about its middle, by the mean value
//!   theorem: two edges round a thin tube lie side by side in the frame's plane and apart
//!   along its normal, row `PF1541`);
//! - they leave a shared vertex with no chord of one along a chord of the other (the enclosed
//!   derivatives' cross product or scalar product is clear of zero): they meet there only.
//!   An edge stopping at the vertex with zero speed exactly (a collapsed handle, row
//!   `PF3223`) has its chords there read from its second derivative instead (`Piece::chord`);
//! - the whole of the first edge's piece, by the enclosure of its arm from a vertex the two
//!   share, lies within that vertex's allowance: a crossing there is at the vertex, as one
//!   found by halving would be read (row `PF3333`: a cavity just past the resolution across,
//!   its rims wholly beside the seam's end, cut 4096 times without it);
//! - a piece that runs from its own edge's end lies wholly, by its enclosure, within the
//!   allowance at an edge's end of that vertex: where the pieces meet, the vertex lies within
//!   that allowance of the other edge, the stop the readings below take as no crossing. Two
//!   loops that touch where one has a vertex and the other runs on are cut there into pieces
//!   that share only the vertex's `x`, whose `D` no reading tells the sign of;
//! - the edges leave a vertex they share as a tangent departure: from the vertex past the
//!   pieces, `D` keeps within the sum of the two edges' recorded accuracies on one side of
//!   zero and ends clear on the other (`Pair::departs`, row `PF3041`: a round's sampled end
//!   edge 7e-7 to the wrong side of the certified edge it leaves tangent);
//! - read in the frame turned a quarter about `T` (`N` along the normal), `D` is clear of
//!   zero, or monotone with one strict sign at both ends, or bends one way with both ends
//!   strictly on the side it bends from: these say only that the pieces do not meet, so
//!   they hold in any frame. The readings that bound a crossing's depth by `D` (a stop, a
//!   dip) do not, as there `D` is the gap along the normal, not across the face: they are
//!   taken only with `D` across the face (the search frame's window) so that the two gaps
//!   together keep within the allowance, a stop only at a vertex both pieces share, and a
//!   dip only with such a stop at one end.
//!   Tried where the pieces lie further apart along the normal than across it and cannot be
//!   read across (`Pair::clear_across`, row `PF3541`: a spindle's meridians or a horn
//!   torus's rims leaving the axis in one plane through it);
//! - `D` is clear of zero over the window, or is monotone with one sign at both ends;
//! - `D` is monotone or bends one way, and the crossings that leaves are no deeper than the
//!   allowance: the dip between two of them is within it (a tangent contact), or an edge
//!   ends within it of the other (a vertex on an edge, two edges leaving a shared vertex in
//!   one direction). A crossing's depth is at most the distance its shortest arm gets to.
//!
//! `D'` is enclosed as the difference of the slopes and, to second order, as its value at
//! the window's middle plus the difference of the bends times the window: two arcs that
//! run beside each other 1e-4 apart are parted over windows of a hundredth of their
//! radius, not of 1e-4 (a piece's slope alone varies more than the arcs' directions
//! differ). Other pairs are halved, the longer piece first.
//!
//! **An overlap** ([`Finding::EdgesOverlap`]) is looked for first, since halving never ends on
//! one. The run goes from one end of an edge to another, both within `same` of the other
//! edge, and the whole of it is within `same` of the other edge by the certified one-sided
//! Hausdorff distance (`scx_surface::curve_curve_gap`). `same` is the wider of the two
//! edges' reaches, not their sum: one edge lies inside the other's own reach. Two edges
//! further apart than that are two, as two vertices are (a coil whose end stands a hair
//! past a resolution over its start has such a wall), though neither is proved clear of
//! the other. It must be longer than [`LONG`]` same`. A run that starts or stops because the edges part is none: a tangent
//! contact, and two edges that leave a vertex at a small angle, are within any allowance
//! of each other over some length. A vertex splitting an edge does not change that (row
//! `PF1693`: a seam vertex a little off a touch), so past each end of a run that one edge has
//! and the other passes, the face's boundary is read on (`Pair::onward`, row `PF6521`):
//!
//! - *the boundary turns there*, by more than the recorded accuracies of the edges on either
//!   side can, each read over a length of its edge (`Strand::joins`, `Bound::lean`): the run ends
//!   with both edges still within `same`, the finding, however the edges lean (a rail 1e-14 out
//!   of line with the side it runs back along). A turn inside an edge, at a knot, is one too;
//! - *it goes on*, its recorded directions one ([`PARALLEL`]), and the two part: over some
//!   window of the edges as trimmed, the slope of the gap is clear of zero and takes it past
//!   `same`, across the edges or along the surface's normal. A contact, where the crossing
//!   rules read the run itself clear and `D` changes over it by more than the rounding of the
//!   recorded coordinates; else undecided, as the part along the other edge and the part that
//!   leaves it are both there;
//! - *it goes on to a vertex both have* without parting: the finding as for a contact line
//!   below where the run's gap is nothing but rounding, else undecided ([`Why::Contact`]);
//! - none of these is proved, as at a kink that only the accuracies could excuse: undecided,
//!   at the run's end.
//!
//! **The rule for a contact line.** A solid may touch itself along a line (two round holes
//! that meet along a ruling). The face may then have two edges that lie along each other
//! from one vertex to another, and the records tell it by three things:
//!
//! - *both edges end at both ends of the overlap.* Where only one does, the other passes the
//!   vertex without ending, so the boundary folds back along itself (a spike) or runs along
//!   another loop unsplit: the finding;
//! - *in uv the two lie whole periods apart, in one loop.* A loop is a closed chain in uv, so
//!   the face goes all the way round its surface from one to the other: a wall that
//!   touches itself, and no entry;
//! - otherwise the two coincide in uv too, with none of the face between them or all of it.
//!   A lens of no width has the same records as a contact there: undecided
//!   ([`Why::Contact`]).
//!
//! **Budget** (74 R6): each face in order gets an equal share of what is left, and each of its
//! pairs an equal share of that; one unit per piece enclosed, and one per [`BLOCK`] spans of the
//! face's edges. A pair that spends its share is [`Why::Exhausted`]; one that reaches a limit
//! of its own, [`PIECES`] pieces for each half turn of the longer edge's tangent or [`CUTS`]
//! halvings of an edge against itself, is [`Why::Ceiling`]. Each pair has at most one undecided
//! entry, its first; a share spent after that is told apart from it ([`Found::short`]).

use std::collections::BTreeSet;
use std::collections::btree_map::{BTreeMap, Entry};
use std::rc::Rc;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Aim, Bracket, GapError, Short, Surface, curve_curve_gap, point_curve_gap};

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, NEAR, reach, stated};

mod departure;
mod halves;
mod rail_away;
mod separate;
mod spans;

use spans::{BLOCK, Pay, Spans, unpaid};

/// An overlap is longer than this many times the distance its edges lie within.
pub(crate) const LONG: f64 = 10.0;

/// The most piece pairs one pair of edges is cut into, for each run of the edge of more runs
/// (its stretches of at most half a turn of tangent, `radial::bends`): a coil's two helices of
/// hundreds of turns are cut that many times finer than two short edges (row PF3298).
const PIECES: u32 = 4096;

/// The most times one piece is halved.
const CUTS: u32 = 40;

/// The boundary goes on without a turn where the recorded directions differ by no more than
/// this sine: the parallel tolerance the makers use (`scx_make::sweep_solid::PARALLEL`).
const PARALLEL: f64 = 1e-9;

/// The windows a crossing's proof is tried on, each twice the last.
const WINDOWS: usize = 40;

/// What the frame's rounding can take off a distance, as a share of it: the frame's vectors
/// are unit and perpendicular to a few ulps, and this is thousands.
const FRAME: f64 = 1e-12;

/// Every crossing and overlap of a face's own edges (see the module doc).
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    let mut out = Found::default();
    let n = body.faces().len();
    let mut read = Read::new();
    for (i, f) in body.faces().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i).max(1) as u64;
        let mut sub = Budget::new(share);
        face(body, f, &mut read, &mut sub, stop, &mut out)?;
        // A share is at most what is left, so this charge fits.
        budget.record(sub.used().min(share));
    }
    Ok(out)
}

/// The edges' enclosures, which the two faces of an edge share.
type Read<'a> = BTreeMap<EdgeId, Rc<Spans<'a>>>;

/// A boundary edge of the face.
#[derive(Clone)]
struct Bound<'a> {
    id: EdgeId,
    curve: &'a Curve,
    spans: Rc<Spans<'a>>,
    /// Its pcurves on the face, one a use, and the loop each is in.
    uv: Vec<(usize, &'a Curve2)>,
    lo: f64,
    hi: f64,
    ends: [VertexId; 2],
    /// The edges the face's loops go on to past each end, and the end of theirs that is there:
    /// one a use, point edges passed over.
    next: [Vec<(EdgeId, usize)>; 2],
    bx: Point3<Ivl>,
    reach: f64,
    /// Its recorded accuracy as [`stated`] reads it: the true edge lies within this of the
    /// curve.
    stated: f64,
    /// The derivative is continuous, so a second-order form holds over any piece.
    smooth: bool,
    /// Whether the curve stops at each end with zero speed, exactly ([`Curve::stops_at`],
    /// row `PF3223`): a piece from such an end has its chords read from `C''`.
    stops: [bool; 2],
}

/// A piece of an edge: its box, its derivative's, and whether it holds the edge's ends.
#[derive(Clone, Copy)]
struct Piece {
    lo: f64,
    hi: f64,
    p: Point3<Ivl>,
    d: Vec3<Ivl>,
    /// A box holding a positive multiple of every chord of the piece, taken the edge's way:
    /// `d`, or on a piece from an end where the edge stops with zero speed exactly, `C''`
    /// over the piece (signed the edge's way): there `C'(t) = (t - e) M`, `M` in the hull of
    /// `C''` between `e` and `t`, so a chord, the integral of `C'` over a run of one sign
    /// of `t - e`, is a positive multiple of a mean of `M` (row `PF3223`: a collapsed handle
    /// leaving a shared vertex, whose `d` holds zero there however fine the piece).
    chord: Vec3<Ivl>,
    ends: [bool; 2],
    cuts: u32,
}

impl Bound<'_> {
    fn piece(&self, lo: f64, hi: f64, ends: [bool; 2], cuts: u32) -> Piece {
        let j = self.spans.jet(lo, hi);
        let [d] = j.d;
        let from = |k: usize| {
            ends.get(k).copied().unwrap_or(false) && self.stops.get(k).copied().unwrap_or(false)
        };
        let chord = match (from(0), from(1)) {
            (true, false) => self.spans.jet2(lo, hi).d[1],
            (false, true) => {
                let m = self.spans.jet2(lo, hi).d[1];
                let zero = Ivl::from(0.0);
                Vec3::new(zero - m.x, zero - m.y, zero - m.z)
            }
            _ => d,
        };
        Piece {
            lo,
            hi,
            p: j.point,
            d,
            chord,
            ends,
            cuts,
        }
    }

    fn whole(&self) -> Piece {
        self.piece(self.lo, self.hi, [true; 2], 0)
    }

    fn halves(&self, p: &Piece) -> [Piece; 2] {
        let m = p.lo + 0.5 * (p.hi - p.lo);
        let [first, last] = p.ends;
        [
            self.piece(p.lo, m, [first, false], p.cuts + 1),
            self.piece(m, p.hi, [false, last], p.cuts + 1),
        ]
    }

    /// The edge's parameter at an end.
    const fn end(&self, i: usize) -> f64 {
        if i == 0 { self.lo } else { self.hi }
    }

    /// The parameter of the point nearest `p`, as Newton's steps find it from the nearest of
    /// a few samples: a guess, never part of a proof.
    fn foot(&self, p: Point3) -> f64 {
        self.foot_in(p, [self.lo, self.hi])
    }

    /// [`Self::foot`] between two parameters, in either order.
    fn foot_in(&self, p: Point3, [x, y]: [f64; 2]) -> f64 {
        const SAMPLES: u32 = 16;
        let (lo, hi) = (x.min(y), x.max(y));
        let w = hi - lo;
        let mut s = lo;
        let mut best = f64::INFINITY;
        for k in 0..=SAMPLES {
            let t = lo + w * f64::from(k) / f64::from(SAMPLES);
            let d = self.curve.point(t).distance_squared(p);
            if d < best {
                (best, s) = (d, t);
            }
        }
        let newton = |mut s: f64| {
            for _ in 0..24 {
                let j = self.curve.jet::<1>(s, Approach::Above);
                let [d] = j.d;
                let next = (s + (p - j.point).dot(d) / d.dot(d)).clamp(lo, hi);
                if next.is_nan() || (next - s).abs() <= 1e-15 * w {
                    break;
                }
                s = next;
            }
            s
        };
        let from = |t: f64| self.curve.point(t).distance_squared(p);
        // a whole closed curve's two ends are one place, and the samples do not say on which side of
        // it the nearest is (row `PF11409`)
        let other = if s == lo { hi } else { lo };
        if (s == lo || s == hi)
            && lo == self.lo
            && hi == self.hi
            && self.ends.first() == self.ends.last()
        {
            let (one, two) = (newton(s), newton(other));
            return if from(two) < from(one) { two } else { one };
        }
        newton(s)
    }

    /// Positive multiple of the first derivative for a clamped, rational curve.
    /// Both neighbouring homogeneous poles are translated by exactly the same
    /// binary origin before projection. A fused multiply-add with directed
    /// neighbours bounds each translated coordinate even in a distant frame.
    fn local_heading(&self, t: f64, i: usize, out: bool) -> Option<Vec3<Ivl>> {
        let Curve::Nurbs(n) = self.curve else {
            return None;
        };
        if !n.knot_vector().is_clamped()
            || n.degree() == 0
            || self.stops.get(i) == Some(&true)
            || !((i == 0 && t == n.domain().min()) || (i == 1 && t == n.domain().max()))
        {
            return None;
        }
        let h = n.weighted_points()?;
        let w = n.weights()?;
        let a = if i == 0 { 0 } else { h.len().checked_sub(1)? };
        let b = if i == 0 { 1 } else { a.checked_sub(1)? };
        let origin = *n.points().get(a)?;
        let shift = |id: usize| {
            let weight = *w.get(id)?;
            let raw = *n.points().get(id)?;
            let stored = *h.get(id)?;
            if weight <= 0. || !weight.is_finite() {
                return None;
            }
            let mut xyz = [Ivl::from(0.); 3];
            for (((dst, o), p), q) in xyz.iter_mut().zip(origin).zip(raw).zip(stored) {
                let x = scx_num::eft::fma(-o, weight, q);
                let bound = Ivl::new(x.next_down(), x.next_up()) / Ivl::from(weight);
                *dst = bound.hull(Ivl::from(p) - Ivl::from(o));
            }
            Some(Vec3::from_array(xyz))
        };
        let v = shift(b)? - shift(a)?;
        if v.norm().lo.partial_cmp(&0.) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        Some(if out { -v } else { v })
    }

    /// The direction the edge is gone along at `t`, on the side `i` of it (0: the piece that
    /// starts there, 1: the one that ends there): into that piece, or (`out`) out of it. A
    /// positive multiple of it: `C'`, or `C''` at an end where the edge stops with zero speed
    /// exactly.
    fn heading(&self, t: f64, i: usize, out: bool) -> Vec3<Ivl> {
        let side = if i == 0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let j = self.curve.jet_over::<Ivl, 2>(Ivl::from(t), side);
        let [d, dd] = j.d;
        let stops = t.to_bits() == self.end(i).to_bits() && self.stops.get(i) == Some(&true);
        let (v, back) = if stops {
            (dd, out)
        } else {
            (d, (i == 0) == out)
        };
        if back { -v } else { v }
    }

    /// How far a chord of the true edge from `t`, on the side `i` of it and no further than
    /// `far`, may lie off the recorded direction there ([`Self::heading`]): a bound on the sum
    /// of the sines of its parts, infinite where none is proved.
    ///
    /// An accuracy bounds the edge's place and not its tangent, so it is read over a length:
    /// the recorded chord of a piece `L` long lies in the cone about the heading that holds the
    /// piece's enclosed derivative, and the true ends, each within the accuracy `e` of the
    /// recorded, turn it by a sine of at most `2 e / L`. The piece is halved from `far` while
    /// that can win. One budget unit a piece.
    fn lean(&self, t: f64, i: usize, far: f64, budget: &mut Budget) -> f64 {
        let h = self.heading(t, i, false);
        let from = self.curve.point_over(Ivl::from(t));
        let mut best = f64::INFINITY;
        let mut to = far;
        for _ in 0..CUTS {
            if to.to_bits() == t.to_bits() || budget.charge(1).is_err() {
                break;
            }
            let (lo, hi) = (t.min(to), t.max(to));
            let long = (self.curve.point_over(Ivl::from(to)) - from).norm().lo;
            if long > 0.0 {
                let moved = round_up(2.0 * self.stated / long);
                if moved >= best {
                    break;
                }
                let c = self.piece(lo, hi, [lo <= self.lo, hi >= self.hi], 0).chord;
                let c = if i == 0 { c } else { -c };
                let sine = h.cross(c).norm() / (h.norm() * c.norm());
                if h.dot(c).lo > 0.0 && sine.is_finite() {
                    best = best.min(round_up(sine.hi + moved));
                }
            }
            to = t + 0.5 * (to - t);
        }
        best
    }

    /// The knot inside the edge nearest past `t` where its direction may break, or the end.
    fn corner(&self, t: f64, up: bool) -> f64 {
        let end = self.end(usize::from(up));
        if self.smooth {
            return end;
        }
        // The spans may reach past the edge, as those of an edge's half do.
        let all = self.spans.corners();
        if up {
            let next = all.partition_point(|c| *c <= t.max(self.lo));
            all.get(next).map_or(end, |c| c.min(end))
        } else {
            let past = all.partition_point(|c| *c < t.min(self.hi));
            let last = past.checked_sub(1).and_then(|i| all.get(i));
            last.map_or(end, |c| c.max(end))
        }
    }

    /// Whether the edge between two parameters, enclosed, lies within `r` of `p`.
    fn within(&self, p: Point3, x: f64, y: f64, r: f64) -> bool {
        let on = if x.to_bits() == y.to_bits() {
            self.curve.point_over(Ivl::from(x))
        } else {
            self.spans.jet(x.min(y), x.max(y)).point
        };
        let off = |x: Ivl, y: f64| x - Ivl::from(y);
        Vec3::new(off(on.x, p.x), off(on.y, p.y), off(on.z, p.z))
            .norm()
            .hi
            <= r
    }
}

const fn clear(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

/// A lower bound on the distance between two boxes.
fn gap(a: &Point3<Ivl>, b: &Point3<Ivl>) -> f64 {
    let g = |x: Ivl, y: Ivl| {
        round_down(x.lo - y.hi)
            .max(round_down(y.lo - x.hi))
            .max(0.0)
    };
    let (x, y, z) = (g(a.x, b.x), g(a.y, b.y), g(a.z, b.z));
    let sum = round_down(round_down(round_down(x * x) + round_down(y * y)) + round_down(z * z));
    round_down(sum.max(0.0).sqrt()).max(0.0)
}

/// The longest side of a box.
fn side(a: &Point3<Ivl>) -> f64 {
    let w = |x: Ivl| x.hi - x.lo;
    w(a.x).max(w(a.y)).max(w(a.z))
}

/// `dir . v`.
fn along(dir: Vec3, v: Vec3<Ivl>) -> Ivl {
    v.x.times_point(dir.x) + v.y.times_point(dir.y) + v.z.times_point(dir.z)
}

/// No chord of a piece with derivatives `a` is parallel to a chord of one with `b`.
fn skew(a: Vec3<Ivl>, b: Vec3<Ivl>) -> bool {
    clear(a.y * b.z - a.z * b.y) || clear(a.z * b.x - a.x * b.z) || clear(a.x * b.y - a.y * b.x)
}

/// Directions on the surface where two pieces meet (module doc).
#[derive(Clone, Copy)]
struct Frame {
    o: Point3,
    t: Vec3,
    n: Vec3,
    up: Vec3,
}

impl Frame {
    fn new(surface: &Surface, a: &Bound<'_>, s: f64, b: &Bound<'_>, t: f64) -> Option<Self> {
        let (ja, jb) = (
            a.curve.jet::<1>(s, Approach::Above),
            b.curve.jet::<1>(t, Approach::Above),
        );
        let ([da], [db]) = (ja.d, jb.d);
        let (da, db) = (da.normalized()?.as_vec(), db.normalized()?.as_vec());
        let db = if da.dot(db) < 0.0 { -db } else { db };
        let dir = (da + db).normalized()?.as_vec();
        let up =
            a.uv.first()
                .and_then(|(_, c)| surface.normal(c.point(s), [Approach::Above; 2]))
                .map(UnitVec3::as_vec)
                .filter(|n| dir.dot(*n).abs() < 0.5)?;
        let n = up.cross(dir).normalized()?.as_vec();
        let up = dir.cross(n).normalized()?.as_vec();
        Some(Self {
            o: ja.point,
            t: dir,
            n,
            up,
        })
    }

    /// The frame turned a quarter about `t`: `n` along the surface's normal (`Pair::clear_across`).
    const fn across(&self) -> Self {
        Self {
            o: self.o,
            t: self.t,
            n: self.up,
            up: Vec3::new(-self.n.x, -self.n.y, -self.n.z),
        }
    }

    fn at(&self, dir: Vec3, p: Point3<Ivl>) -> Ivl {
        along(
            dir,
            Vec3::new(
                p.x - Ivl::from(self.o.x),
                p.y - Ivl::from(self.o.y),
                p.z - Ivl::from(self.o.z),
            ),
        )
    }
}

/// A piece of an edge as a graph `y(x)` in a frame.
struct Graph<'a> {
    curve: &'a Curve,
    frame: Frame,
    lo: f64,
    hi: f64,
    /// Whether `x` rises with the parameter.
    up: bool,
    /// `x` at the left and right ends, and whether the edge ends there.
    left: (Ivl, bool),
    right: (Ivl, bool),
    slope: Ivl,
    /// `y''`, for a smooth edge.
    bend: Option<Ivl>,
    /// The height off the frame's plane.
    z: Ivl,
}

impl<'a> Graph<'a> {
    fn new(b: &Bound<'a>, lo: f64, hi: f64, ends: [bool; 2], f: Frame) -> Option<Self> {
        let (p, d, dd) = if b.smooth {
            let j = b.spans.jet2(lo, hi);
            let [d, dd] = j.d;
            (j.point, d, Some(dd))
        } else {
            let j = b.spans.jet(lo, hi);
            let [d] = j.d;
            (j.point, d, None)
        };
        let (dx, dy) = (along(f.t, d), along(f.n, d));
        if !clear(dx) {
            return None;
        }
        let x = |t: f64| f.at(f.t, b.curve.point_over(Ivl::from(t)));
        let [first, last] = ends;
        let (l, r) = ((x(lo), first), (x(hi), last));
        let up = dx.lo > 0.0;
        let (left, right) = if up { (l, r) } else { (r, l) };
        let bend = dd
            .map(|dd| (along(f.n, dd) * dx - dy * along(f.t, dd)) / (dx * dx * dx))
            .filter(|b| b.is_finite());
        // The height's mean value form about the middle too: across an arc's piece the
        // height off the frame's plane varies at second order where the box's does at first
        // (two edges round a tube, apart along its normal, PF1541).
        let m = lo + 0.5 * (hi - lo);
        let off = Ivl::new(round_down(lo - m), round_up(hi - m));
        let z = f
            .at(f.up, p)
            .narrowed(f.at(f.up, b.curve.point_over(Ivl::from(m))) + along(f.up, d) * off);
        let mut g = Self {
            curve: b.curve,
            frame: f,
            lo,
            hi,
            up,
            left,
            right,
            slope: dy / dx,
            bend,
            z,
        };
        if !g.slope.is_finite() || !left.0.is_finite() || !right.0.is_finite() {
            return None;
        }
        // The slope's mean value form about the middle.
        if let Some(bend) = g.bend {
            let m = left.0.hull(right.0).mid();
            let (_, at) = g.read(m);
            let s = at + bend * (left.0.hull(right.0) - Ivl::from(m));
            g.slope = g.slope.narrowed(s);
        }
        Some(g)
    }

    /// `y` and `y'` at `x` (past the piece's ends, of its continuation within its bounds).
    fn read(&self, x: f64) -> (Ivl, Ivl) {
        let f = &self.frame;
        let (l, r) = (self.left.0.mid(), self.right.0.mid());
        let share = if r > l { (x - l) / (r - l) } else { 0.5 };
        let share = if self.up { share } else { 1.0 - share };
        let mut t = (self.lo + share * (self.hi - self.lo)).clamp(self.lo, self.hi);
        for _ in 0..8 {
            let j = self.curve.jet::<1>(t, Approach::Above);
            let [d] = j.d;
            let next = (t + (x - f.t.dot(j.point - f.o)) / f.t.dot(d)).clamp(self.lo, self.hi);
            if next.is_nan() || (next - t).abs() <= 1e-15 * (self.hi - self.lo) {
                break;
            }
            t = next;
        }
        let t = if t.is_nan() { self.lo } else { t };
        let j = self.curve.jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
        let [d] = j.d;
        let off = Ivl::from(x) - f.at(f.t, j.point);
        let y = f.at(f.n, j.point) + self.slope * off;
        let slope = self.bend.map_or(self.slope, |b| {
            self.slope.narrowed(along(f.n, d) / along(f.t, d) + b * off)
        });
        (y, slope)
    }
}

/// Two graphs over the `x` they share.
struct Window {
    lo: f64,
    hi: f64,
    /// `D` at the ends, and whether an edge ends there.
    left: (Ivl, bool),
    right: (Ivl, bool),
    /// `D` over the window.
    all: Ivl,
    /// `D'` and `D''` over the window.
    slope: Ivl,
    bend: Option<Ivl>,
    /// The largest slope of either graph.
    steep: f64,
}

impl Window {
    /// `None` when the pieces share no `x`.
    fn new(a: &Graph<'_>, b: &Graph<'_>) -> Option<Self> {
        let lo = a.left.0.lo.max(b.left.0.lo);
        let hi = a.right.0.hi.min(b.right.0.hi);
        if lo > hi {
            return None;
        }
        let m = lo + 0.5 * (hi - lo);
        let diff = |x: f64| {
            let ((ya, sa), (yb, sb)) = (a.read(x), b.read(x));
            (ya - yb, sa - sb)
        };
        let off = Ivl::new(round_down(lo - m), round_up(hi - m));
        let (ym, sm) = diff(m);
        let mut slope = a.slope - b.slope;
        let bend = a.bend.zip(b.bend).map(|(x, y)| x - y);
        if let Some(c) = bend {
            slope = slope.narrowed(sm + c * off);
        }
        let mut all = ym + slope * off;
        if let Some(c) = bend {
            let sq = Ivl::new(0.0, round_up(off.mag() * off.mag()));
            all = all.narrowed(ym + sm * off + c * sq * Ivl::from(0.5));
        }
        let ends = |x: f64, p: (Ivl, bool), q: (Ivl, bool)| {
            // The edge whose piece stops there, if it is the edge's end.
            (
                diff(x).0,
                (p.1 && p.0.lo <= x && x <= p.0.hi) || (q.1 && q.0.lo <= x && x <= q.0.hi),
            )
        };
        Some(Self {
            lo,
            hi,
            left: ends(lo, a.left, b.left),
            right: ends(hi, a.right, b.right),
            all,
            slope,
            bend,
            steep: a.slope.mag().max(b.slope.mag()),
        })
    }

    /// A lower bound on how much `D` changes over the window: between its ends, or from its
    /// chord where it bends one way.
    fn changes(&self, a: &Graph<'_>, b: &Graph<'_>) -> f64 {
        // The hull is appropriate for the search, not for a lower
        // bound on how much the physical gap actually changes.
        let lo = a.left.0.hi.max(b.left.0.hi);
        let hi = a.right.0.lo.min(b.right.0.lo);
        if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
            return 0.0;
        }
        let gap = |x| a.read(x).0 - b.read(x).0;
        let ends = (gap(lo) - gap(hi)).mig();
        let long = round_down(hi - lo).max(0.0);
        let sag = self.bend.map_or(0.0, |c| {
            round_down(round_down(c.mig() * round_down(long * long)) / 8.0)
        });
        ends.max(sag)
    }

    /// A lower bound on the distance from an end to the whole of the other piece.
    fn apart(&self, d: Ivl) -> f64 {
        let s = round_up(round_up(1.0 + round_up(self.steep * self.steep)).sqrt());
        round_down(round_down(d.mig() / s) * (1.0 - FRAME)).max(0.0)
    }

    /// The zero of a monotone `D`: Newton's steps, or the chord's where one leaves the
    /// bracket. A guess.
    fn root(&self, a: &Graph<'_>, b: &Graph<'_>) -> f64 {
        let (mut lo, mut hi) = (self.lo, self.hi);
        let (l, r) = (self.left.0.mid(), self.right.0.mid());
        let inside = |x: f64, lo: f64, hi: f64| {
            if lo <= x && x <= hi {
                x
            } else {
                lo + 0.5 * (hi - lo)
            }
        };
        let mut x = inside(lo + (hi - lo) * (l / (l - r)), lo, hi);
        for _ in 0..24 {
            let ((ya, sa), (yb, sb)) = (a.read(x), b.read(x));
            let d = (ya - yb).mid();
            if (d > 0.0) == (l > 0.0) {
                lo = x;
            } else {
                hi = x;
            }
            let next = inside(x - d / (sa - sb).mid(), lo, hi);
            let step = (next - x).abs();
            x = next;
            if step <= 1e-12 * (self.hi - self.lo) {
                break;
            }
        }
        x
    }
}

/// A lower bound on the gap variation from the mean value theorem.
/// Use the *inner* common interval: both graphs are defined from the
/// later possible start to the earlier possible stop. The outer bounds
/// used to search the window would overstate this length. A slope
/// interval containing zero establishes no change.
fn drift(left: [Ivl; 2], right: [Ivl; 2], slope: Ivl) -> f64 {
    let [a, b] = left;
    let [c, d] = right;
    let lo = a.hi.max(b.hi);
    let hi = c.lo.min(d.lo);
    if lo < hi && lo.is_finite() && hi.is_finite() && slope.is_finite() {
        round_down(round_down(hi - lo) * slope.mig()).max(0.0)
    } else {
        0.0
    }
}

/// What a window says of its two pieces.
enum Look {
    /// Nothing in them is a crossing deeper than the allowance.
    Clear,
    /// At most one crossing: `D` is monotone.
    Once,
    /// Cut finer.
    Cut,
}

/// A short gap in projection alone does not make an end contact.
/// Use a Newton step just to choose a point on the other curve. The
/// actual endpoint and that point must be certified close in space.
/// If both graphs can end at this abscissa, certify both readings.
fn ends_by(x: f64, a: &Graph<'_>, b: &Graph<'_>, end: f64) -> bool {
    let candidate = |from: &Graph<'_>, onto: &Graph<'_>| {
        let covers = |(p, edge): (Ivl, bool)| edge && p.lo <= x && x <= p.hi;
        let at = match (covers(from.left), covers(from.right)) {
            (false, false) => return None,
            (true, true) => return Some(false),
            (left, _) => {
                if from.up == left {
                    from.lo
                } else {
                    from.hi
                }
            }
        };
        let u = param(onto, x);
        let j = onto.curve.jet::<1>(u, Approach::Above);
        let [d] = j.d;
        let t = u + (from.curve.point(at) - j.point).dot(d) / d.dot(d);
        if !t.is_finite() {
            return Some(false);
        }
        let p = from.curve.point_over(Ivl::from(at));
        let q = onto.curve.point_over(Ivl::from(t.clamp(onto.lo, onto.hi)));
        Some((p - q).norm().hi <= end)
    };
    match (candidate(a, b), candidate(b, a)) {
        (None, None) => false,
        (x, y) => x.unwrap_or(true) && y.unwrap_or(true),
    }
}

/// Reads a window (module doc, **Clear**). `end` is the allowance at an edge's end.
fn look(
    w: &Window,
    a: &Graph<'_>,
    b: &Graph<'_>,
    allowed: f64,
    end: f64,
    bounds: [&Bound<'_>; 2],
    sheet: impl FnOnce() -> bool,
) -> Look {
    if clear(w.all) {
        return Look::Clear;
    }
    let ((l, l_end), (r, r_end)) = (w.left, w.right);
    let stops = |d: Ivl, e: bool, x: f64| e && d.mag() <= end && ends_by(x, a, b, end);
    let same = (l.lo > 0.0 && r.lo > 0.0) || (l.hi < 0.0 && r.hi < 0.0);
    if clear(w.slope) {
        if same || stops(l, l_end, w.lo) || stops(r, r_end, w.hi) {
            return Look::Clear;
        }
        return Look::Once;
    }
    if let Some(c) = w.bend.filter(|c| clear(*c)) {
        // Bends up: look at it upside down where it bends down.
        let (l, r, all) = if c.lo > 0.0 {
            (l, r, w.all)
        } else {
            (-l, -r, -w.all)
        };
        let (below_l, below_r) = (l.hi < 0.0, r.hi < 0.0);
        if (below_r && (below_l || stops(l, l_end, w.lo))) || (below_l && stops(r, r_end, w.hi)) {
            return Look::Clear;
        }
        let (above_l, above_r) = (
            l.lo > 0.0 || stops(l, l_end, w.lo),
            r.lo > 0.0 || stops(r, r_end, w.hi),
        );
        if above_l && above_r && all.lo >= -allowed {
            // The plane at mid-run can almost hide the gap between
            // the arms of a twisted strip. Bound the depth of the dip
            // in both transverse directions over the whole run.
            let dip = all.lo.min(0.0);
            let shallow = |z: f64| {
                let far = round_up(round_up(dip * dip) + round_up(z * z));
                round_up(round_up(far.sqrt()) * (1.0 + FRAME)) <= allowed
            };
            // Two arms following the same curved surface can rise and
            // fall together. Subtract their heights at the same x on
            // the entire window before bounding the difference. Turning
            // about t preserves x, both graphs and the domain of the dip.
            let correlated = || {
                let [ea, eb] = bounds;
                let f = a.frame.across();
                let ga = Graph::new(ea, a.lo, a.hi, [false; 2], f)?;
                let gb = Graph::new(eb, b.lo, b.hi, [false; 2], f)?;
                let across = Window::new(&ga, &gb)?;
                (across.lo <= w.lo && w.hi <= across.hi).then(|| across.all.mag())
            };
            // A second projected zero on a turning surface need not
            // represent a return through the first edge. Verify that
            // the projection is injective throughout the window.
            if (shallow((a.z - b.z).mag()) || correlated().is_some_and(shallow)) && sheet() {
                return Look::Clear;
            }
        }
    }
    Look::Cut
}

/// The uv box of the window's two pieces, the second moved by whole periods next to the
/// first.
fn patch(surface: &Surface, a: (&Curve2, f64, f64), b: (&Curve2, f64, f64)) -> Option<Extent2d> {
    let (p, q) = (a.0.enclose_over(a.1, a.2), b.0.enclose_over(b.1, b.2));
    let domain = surface.domain();
    let near = |x: Ivl, y: Ivl, period: Option<f64>| {
        let k = period.map_or(0.0, |w| ((x.mid() - y.mid()) / w).round() * w);
        x.hull(y + Ivl::from(k))
    };
    let (u, v) = (
        near(p.x, q.x, domain.u.period()),
        near(p.y, q.y, domain.v.period()),
    );
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// Whether the surface over `uv` is one sheet over the frame's plane (module doc).
fn one_sheet(surface: &Surface, uv: Extent2d, f: &Frame, budget: &mut Budget) -> bool {
    if let Surface::Nurbs(net) = surface {
        // Count before building the tensor product of knot intervals.
        // Include each copy of a period. Limit even the knot search
        // to what this pair has left. An untold count is no proof.
        let left = budget.remaining();
        let most = usize::try_from(left).unwrap_or(usize::MAX);
        let Some(parts) = surface.jet_parts(uv, most) else {
            // An unlocatable periodic copy also has no count. It
            // prevents this proof but need not exhaust the pair.
            use scx_nurbs_surface::ParamAxis::{U, V};
            let known = |axis, lo, hi| {
                net.read_in_place(axis, lo, hi) || net.parts_read(axis, Ivl::new(lo, hi)).is_some()
            };
            if known(U, uv.min().x, uv.max().x) && known(V, uv.min().y, uv.max().y) {
                budget.record(left.saturating_add(1));
            }
            return false;
        };
        if budget.charge(parts as u64).is_err() {
            return false;
        }
    }
    let Some(j) = surface.jet1_over(uv) else {
        return false;
    };
    let (a, b) = (along(f.t, j.su), along(f.t, j.sv));
    let (c, d) = (along(f.n, j.su), along(f.n, j.sv));
    let (ma, mb, mc, md) = (a.mid(), b.mid(), c.mid(), d.mid());
    let det = ma * md - mb * mc;
    if det == 0.0 || !det.is_finite() {
        return false;
    }
    // The inverse at the middle, times the enclosure.
    let (ia, ib, ic, id) = (md / det, -mb / det, -mc / det, ma / det);
    let xx = a.times_point(ia) + c.times_point(ib);
    let xy = b.times_point(ia) + d.times_point(ib);
    let yx = a.times_point(ic) + c.times_point(id);
    let yy = b.times_point(ic) + d.times_point(id);
    let off = xy + yx;
    xx.lo > 0.0 && yy.lo > 0.0 && (xx * yy * Ivl::from(4.0) - off * off).lo > 0.0
}

/// What a crossing turned out to be.
enum Settled {
    /// No deeper than the allowance, or none.
    Shallow,
    Crossing {
        at: Point3,
        depth: Bracket,
        /// The parameters of the first edge it was proved over, and of the second.
        over: Over,
    },
    Open(Why),
}

/// A place on the face's boundary, and the way it is gone along: `up` the edge's parameter
/// or down it.
#[derive(Clone, Copy)]
struct Strand<'a, 'b> {
    e: &'b Bound<'a>,
    at: f64,
    up: bool,
}

impl Strand<'_, '_> {
    /// Whether the boundary turns between the piece that comes to this place and the one
    /// that leaves `go`'s. It goes on where the recorded directions are one to [`PARALLEL`]. It
    /// turns where the angle between them is past what the true edges' chords on either side
    /// can lie off them ([`Bound::lean`]; the sines of angles that sum to an angle sum to at
    /// least its sine, and to 1 where it is not acute). A kink the accuracies could make is
    /// neither.
    fn joins(&self, go: Strand<'_, '_>, budget: &mut Budget) -> Joins {
        let d = self.e.heading(self.at, self.ahead(), true);
        let c = go.e.heading(go.at, 1 - go.ahead(), false);
        let dot = d.dot(c);
        let sine = d.cross(c).norm() / (d.norm() * c.norm());
        if dot.lo > 0.0 && sine.hi <= PARALLEL {
            return Joins::Smooth;
        }
        let dh = self.e.local_heading(self.at, self.ahead(), true);
        let ch = go.e.local_heading(go.at, 1 - go.ahead(), false);
        if dh.is_some() || ch.is_some() {
            let x = dh.unwrap_or(d);
            let y = ch.unwrap_or(c);
            if x.dot(y).lo > 0. && (x.cross(y).norm() / (x.norm() * y.norm())).hi <= PARALLEL {
                return Joins::Smooth;
            }
        }
        let back = self.e.corner(self.at, !self.up);
        let most = round_up(
            self.e.lean(self.at, self.ahead(), back, budget)
                + go.e.lean(go.at, 1 - go.ahead(), go.stop(), budget),
        );
        if most < 1.0 && (dot.hi <= 0.0 || sine.lo > most) {
            Joins::Turns
        } else {
            Joins::Unsure
        }
    }

    /// Which end of the edge is ahead.
    fn ahead(&self) -> usize {
        usize::from(self.up)
    }

    /// Where the edge ends ahead, or may turn inside.
    fn stop(&self) -> f64 {
        self.e.corner(self.at, self.up)
    }

    /// Whether the strand is at its stop, but for a rest that lies, all of it, within `r` of
    /// the stop.
    fn ended(&self, r: f64) -> bool {
        let stop = self.stop();
        self.at.to_bits() == stop.to_bits()
            || self.e.within(self.e.curve.point(stop), self.at, stop, r)
    }
}

/// Half a unit in the last place of the largest value `x` holds: the rounding of a recorded
/// number to a double.
fn half_ulp(x: f64) -> f64 {
    round_up(0.5 * (x.abs().next_up() - x.abs()))
}

/// How far the rounding to doubles of what is recorded of an edge's curve moves its points
/// along the unit `n`: a bound, `None` for a curve that has none here.
///
/// - A NURBS point is a mean of the poles, so out by at most a pole's rounding; the weights'
///   own, `2^-53` of each, moves it by that share of twice the largest coordinate.
/// - A line's is its origin's, and the parameter times its direction's.
/// - A circle's or an ellipse's is its centre's, its radii's, and the radii times the axes',
///   which are unit and square to each other to a few units in the last place: 8 are taken.
/// - A hyperbola's and a parabola's are an ellipse's, each size and axis times what its parameter makes
///   of it, at most, over the edge: `cosh t`, over `sinh t`; `t^2` and `2t`.
fn stored(e: &Bound<'_>, n: Vec3) -> Option<f64> {
    let across = |x: f64, y: f64, z: f64| {
        let part = |n: f64, v: f64| round_up(n.abs() * v);
        round_up(round_up(part(n.x, x) + part(n.y, y)) + part(n.z, z))
    };
    let of = |x: f64, y: f64, z: f64| across(half_ulp(x), half_ulp(y), half_ulp(z));
    let round = |c: Point3, a: f64, b: f64| {
        let r = a.max(b);
        let axes = round_up(8.0 * f64::EPSILON * r);
        round_up(of(c.x, c.y, c.z) + round_up(2.0 * round_up(half_ulp(r) + axes)))
    };
    let open = |c: Point3, [a, b]: [f64; 2], most: f64| {
        let sizes = round_up(half_ulp(a) + half_ulp(b));
        let axes = round_up(8.0 * f64::EPSILON * round_up(a + b));
        round_up(of(c.x, c.y, c.z) + round_up(most * round_up(sizes + axes)))
    };
    let by = match e.curve {
        Curve::Nurbs(c) => {
            let m = c.points().iter().fold([0.0_f64; 3], |m, p| {
                let [x, y, z] = *p;
                let [a, b, c] = m;
                [a.max(x.abs()), b.max(y.abs()), c.max(z.abs())]
            });
            let [x, y, z] = m;
            let weights = if c.weights().is_some() {
                across(2.0 * x, 2.0 * y, 2.0 * z) * f64::EPSILON
            } else {
                0.0
            };
            round_up(of(x, y, z) + round_up(weights))
        }
        Curve::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            let t = e.lo.abs().max(e.hi.abs());
            round_up(of(o.x, o.y, o.z) + round_up(t * of(d.x, d.y, d.z)))
        }
        Curve::Circle(c) => round(c.frame().origin(), c.radius().mm(), 0.0),
        Curve::Ellipse(c) => round(c.frame().origin(), c.semi_x().mm(), c.semi_y().mm()),
        Curve::Hyperbola(c) => {
            // the hyperbolic cosine's own rounding is a few units in the last place
            let most = fmath::sinh_cosh(e.lo.abs().max(e.hi.abs())).1 * (1.0 + 8.0 * f64::EPSILON);
            open(c.frame().origin(), [c.semi_x().mm(), c.semi_y().mm()], most)
        }
        Curve::Parabola(c) => {
            let t = e.lo.abs().max(e.hi.abs());
            let most = round_up(round_up(t * t) + 2.0 * t);
            open(c.frame().origin(), [c.focal().mm(); 2], most)
        }
        _ => return None,
    };
    by.is_finite().then_some(by)
}

/// How the gap between two edges changes over a run ([`Pair::changes`]).
enum Change {
    /// It opens one way, as the crossing rules read it, and by more than the rounding.
    Opens,
    /// None but the rounding: the two are one line.
    None,
    /// Not told.
    Unsure,
}

/// How one strand goes on to the next ([`Strand::joins`]).
enum Joins {
    Smooth,
    Turns,
    Unsure,
}

/// What the face's boundary does past the end of a run ([`Pair::onward`]).
enum Onward {
    /// It turns off there, or ends.
    Turns,
    /// It goes on and the two edges part.
    Parts,
    /// It goes on to a vertex both have, within `same` all the way.
    Meets,
    /// Not told.
    Open(Why),
}

/// What a run is, read on past its ends ([`Pair::past`]).
enum Past {
    /// The edges lie along each other.
    Stays,
    /// They touch, and part.
    Contact,
    /// Not told, at this parameter of the edge the run is of.
    Open(f64, Why),
}

/// What one edge does along another.
enum Lies {
    /// No run, or one that is a contact.
    Off,
    Along(Run),
    /// A run not told from a contact, at its end.
    Open(Point3, Why),
}

/// Two edges of the face.
struct Pair<'a, 'b> {
    surface: &'a Surface,
    /// The face's edges, by id.
    edges: &'b [Bound<'a>],
    a: &'b Bound<'a>,
    b: &'b Bound<'a>,
    /// `joint[i][j]`: end `i` of `a` is end `j` of `b`.
    joint: [[bool; 2]; 2],
    allowed: f64,
    /// What an overlap's edges lie within: the wider reach.
    same: f64,
    /// The allowance at an edge's end: a shared vertex's own reach is added on both sides.
    end: f64,
    /// The sum of the two edges' recorded accuracies, for a tangent departure from a vertex
    /// they share ([`Self::departs`]); `None` for the two halves of one edge.
    slack: Option<f64>,
}

impl<'a, 'b> Pair<'a, 'b> {
    fn one_patch(
        &self,
        a: &Graph<'_>,
        b: &Graph<'_>,
        ea: &Bound<'_>,
        eb: &Bound<'_>,
        budget: &mut Budget,
    ) -> bool {
        matches!(self.surface, Surface::Plane(_))
            || ea.uv.iter().any(|(_, ca)| {
                eb.uv.iter().any(|(_, cb)| {
                    patch(self.surface, (ca, a.lo, a.hi), (cb, b.lo, b.hi))
                        .is_some_and(|uv| one_sheet(self.surface, uv, &a.frame, budget))
                })
            })
    }

    /// The one crossing of `a` near `s` and `b` near `t`, over windows doubled while the
    /// proof holds.
    fn settle(&self, f: Frame, s: f64, t: f64, budget: &mut Budget) -> Settled {
        let (a, b) = (self.a, self.b);
        let speed = |c: &Curve, t: f64| {
            let [d] = c.jet::<1>(t, Approach::Above).d;
            (f.t.dot(d).abs(), f.n.dot(d) / f.t.dot(d))
        };
        let ((va, sa), (vb, sb)) = (speed(a.curve, s), speed(b.curve, t));
        let (at_a, at_b) = (a.curve.point(s), b.curve.point(t));
        let mut h = 2.0 * self.allowed / (sa - sb).abs();
        let mut best: Option<(f64, [(f64, f64); 2])> = None;
        let mut why = Why::Precision;
        for step in 0..WINDOWS {
            if budget.charge(2).is_err() {
                why = Why::Exhausted;
                break;
            }
            let over = |c: &Bound<'_>, m: f64, v: f64| {
                let (lo, hi) = (m - h / v, m + h / v);
                (lo.max(c.lo), hi.min(c.hi), [lo <= c.lo, hi >= c.hi])
            };
            let (ia, ib) = (over(a, s, va), over(b, t, vb));
            if !(ia.0 < ia.1 && ib.0 < ib.1) {
                break;
            }
            let graphs = Graph::new(a, ia.0, ia.1, ia.2, f).zip(Graph::new(b, ib.0, ib.1, ib.2, f));
            let Some((ga, gb)) = graphs else {
                break;
            };
            let Some(w) = Window::new(&ga, &gb).filter(|w| clear(w.slope)) else {
                break;
            };
            // Over the first windows: passing one above the other is not meeting.
            if step < 4 && (ga.z - gb.z).mig() > self.allowed {
                return Settled::Shallow;
            }
            let ((l, l_end), (r, r_end)) = (w.left, w.right);
            let whole = ia.2 == [true; 2] && ib.2 == [true; 2];
            if (l.lo > 0.0 && r.lo > 0.0) || (l.hi < 0.0 && r.hi < 0.0) {
                if whole {
                    return Settled::Shallow;
                }
                h *= 2.0;
                continue;
            }
            if best.is_none()
                && ((l_end && ends_by(w.lo, &ga, &gb, self.end))
                    || (r_end && ends_by(w.hi, &ga, &gb, self.end)))
            {
                return Settled::Shallow;
            }
            let depth = w.apart(l).min(w.apart(r));
            if depth > self.allowed && clear(l) && clear(r) && best.is_none_or(|(d, _)| depth > d) {
                let sheet = a.uv.iter().any(|(_, ca)| {
                    b.uv.iter().any(|(_, cb)| {
                        patch(self.surface, (ca, ia.0, ia.1), (cb, ib.0, ib.1))
                            .is_some_and(|uv| one_sheet(self.surface, uv, &f, budget))
                    })
                });
                if sheet {
                    best = Some((depth, [(ia.0, ia.1), (ib.0, ib.1)]));
                } else {
                    if budget.used() > budget.limit() {
                        return Settled::Open(Why::Exhausted);
                    }
                    why = Why::Enclosure;
                }
            }
            if whole {
                if best.is_none() && depth <= self.allowed {
                    why = Why::AtAllowance;
                }
                break;
            }
            h *= 2.0;
        }
        let Some((depth, over)) = best else {
            return Settled::Open(why);
        };
        // No arm gets further from the crossing than it is long.
        let arm = |c: &Bound<'_>, lo: f64, hi: f64| {
            let [p, q] = [c.spans.jet(lo.min(hi), lo.max(hi)).point; 2];
            (q - p).norm().hi
        };
        let longest = [
            arm(a, a.lo, s),
            arm(a, s, a.hi),
            arm(b, b.lo, t),
            arm(b, t, b.hi),
        ]
        .into_iter()
        .fold(f64::INFINITY, f64::min);
        Settled::Crossing {
            at: at_a.midpoint(at_b),
            depth: Bracket::new(depth, longest.max(depth))
                .unwrap_or_else(|| unreachable!("a finite lower bound")),
            over,
        }
    }

    /// Whether `at` is within a shared vertex's reach.
    fn at_joint(&self, at: Point3) -> bool {
        self.joint.iter().enumerate().any(|(i, row)| {
            row.iter().any(|j| *j) && self.a.curve.point(self.a.end(i)).distance(at) <= self.end
        })
    }

    /// Whether edge `e`, from its end `i` to the far end of piece `p`, stays within the
    /// allowance at a joint of that end, by the enclosure of that arm.
    fn arm_within(&self, e: &Bound<'_>, p: &Piece, i: usize) -> bool {
        let (lo, hi) = if i == 0 { (e.lo, p.hi) } else { (p.lo, e.hi) };
        let at = e.curve.point(e.end(i));
        let arm = e.spans.jet(lo, hi).point;
        let off = |x: Ivl, y: f64| x - Ivl::from(y);
        Vec3::new(off(arm.x, at.x), off(arm.y, at.y), off(arm.z, at.z))
            .norm()
            .hi
            <= self.end
    }

    /// Whether one edge, from a vertex both have to the far end of its piece, stays within the
    /// allowance of the vertex: a crossing there has an arm no longer than that.
    fn by_joint(&self, pa: &Piece, pb: &Piece) -> bool {
        self.joint.iter().enumerate().any(|(i, row)| {
            row.iter().enumerate().any(|(j, hit)| {
                *hit && (self.arm_within(self.a, pa, i) || self.arm_within(self.b, pb, j))
            })
        })
    }

    /// Whether the whole of `a`'s piece lies within the allowance of a vertex `a` shares with
    /// `b`, so that every point a crossing of the two pieces could be told at is within that
    /// vertex's reach ([`Self::at_joint`], read here from the piece's certified enclosure, not
    /// a point): the pieces hold nothing to report, however finely they are cut (row
    /// `PF3333`: a cavity just past the resolution, its rim edges wholly beside the seam's end).
    fn in_joint(&self, pa: &Piece) -> bool {
        // A piece whose box is wider than the vertex's ball is not read (only work is saved:
        // a piece left unread is searched as before).
        if side(&pa.p) > 2.0 * self.end {
            return false;
        }
        self.joint
            .iter()
            .enumerate()
            .any(|(i, row)| row.iter().any(|hit| *hit) && self.arm_within(self.a, pa, i))
    }

    /// Whether either piece runs from its own edge's end and lies wholly within the allowance
    /// at an edge's end of that vertex, by the piece's certified enclosure: wherever the two
    /// pieces meet, that vertex lies within the allowance of the other edge, a stop
    /// ([`look`]), however finely they are cut (module doc, **Clear**).
    fn at_own_end(&self, pa: &Piece, pb: &Piece) -> bool {
        let held = |e: &Bound<'_>, p: &Piece| {
            side(&p.p) <= 2.0 * self.end
                && (0..2).any(|i| p.ends.get(i) == Some(&true) && self.arm_within(e, p, i))
        };
        held(self.a, pa) || held(self.b, pb)
    }

    /// Whether the two pieces lie where the edges leave a vertex they share as a tangent
    /// departure (row `PF3041`): over a window from the vertex past the pieces' far ends, in
    /// frame `f`, `D` is enclosed at most [`Self::slack`] on one side of zero, the sum of the
    /// two edges' recorded accuracies, and clear of zero on the other side at the window's
    /// far end. The window is the arms to the pieces' far ends, then past them by the pieces'
    /// own lengths, doubled until its far end is clear (at most [`WINDOWS`] tries); `D` over
    /// it is enclosed piece by piece ([`Self::one_side`]).
    ///
    /// **Why that is no crossing.** Both arms start at the vertex, so every point where the
    /// pieces meet has an `x` in the window, and `D` there is within the enclosure. Say `D`
    /// is at most `slack` over the window and below zero at its far end (the other side is
    /// the same upside down). The true edges lie within their accuracies of the curves, so
    /// moving the first edge by at most `slack` across the frame (each edge within its own
    /// accuracy) leaves `D` at most zero over the whole window and below zero at its far end,
    /// where the edges go on as recorded: they touch at the vertex and wherever `D` is `slack`
    /// exactly, and never pass through each other. A sign change of `D` there, a bump of the
    /// recorded curve to the wrong side by less than the accuracies (a sampled edge's polyline
    /// beside a certified one that it leaves tangent), is not a crossing the records prove;
    /// nor can one be proved deeper than the allowance, which needs `D` past it on both
    /// sides. A far end on the bump's side is not read: the crossing may lie just past the
    /// window. A bump past `slack` on both sides of zero is read as before: a crossing once
    /// it is proved deeper than the allowance, else undecided.
    ///
    /// **Arms already proved** (row `PF4073`). The proof is of the two arms, not of the
    /// pieces or the frame: no point of one arm passes through the other. So pieces that lie
    /// within the arms of an earlier departure of this search (`proved`) depart as well, and
    /// are not read again. The search cuts from the far end of a pair first, so along a run
    /// where the edges lie within the accuracies of each other the first finest pair's arms
    /// hold every later one; each was read from the vertex out before, so the reads grew as
    /// the square of the run (a sliver's rim edges beside each other: 128 departures and
    /// 25,698 pieces read over a 2 cm run, 4 times as many for each doubling).
    fn departs(
        &self,
        f: Frame,
        (pa, pb): (&Piece, &Piece),
        proved: &mut Vec<Departed>,
        budget: &mut Budget,
    ) -> bool {
        let Some(slack) = self.slack else {
            return false;
        };
        let within = |p: &Piece, [lo, hi]: [f64; 2]| lo <= p.lo && p.hi <= hi;
        if proved
            .iter()
            .any(|(ra, rb)| within(pa, *ra) && within(pb, *rb))
        {
            return true;
        }
        // The arm from end `i` past the far end of piece `p` by `k` times the piece.
        let arm = |e: &Bound<'_>, p: &Piece, i: usize, k: f64| {
            let w = k * (p.hi - p.lo);
            if i == 0 {
                [e.lo, (p.hi + w).min(e.hi)]
            } else {
                [(p.lo - w).max(e.lo), e.hi]
            }
        };
        self.joint.iter().enumerate().any(|(i, row)| {
            row.iter().enumerate().any(|(j, hit)| {
                if !*hit {
                    return false;
                }
                // The vertex's `x`, to tell the window's far end: a guess, never part of a
                // proof.
                let x = f.t.dot(self.a.curve.point(self.a.end(i)) - f.o);
                let mut k = 0.0;
                let mut last = None;
                for _ in 0..WINDOWS {
                    let arms = (arm(self.a, pa, i, k), arm(self.b, pb, j, k));
                    // Both arms whole already: no further to go.
                    if last == Some(arms) {
                        return false;
                    }
                    last = Some(arms);
                    // One unit for each of the two enclosures.
                    if budget.charge(2).is_err() {
                        return false;
                    }
                    let (Some(ga), Some(gb)) = (piece(self.a, arms.0, f), piece(self.b, arms.1, f))
                    else {
                        return false;
                    };
                    let Some(w) = Window::new(&ga, &gb) else {
                        return false;
                    };
                    let far = if (w.lo - x).abs() > (w.hi - x).abs() {
                        w.left.0
                    } else {
                        w.right.0
                    };
                    // The side the edges go on past the window: `D` must keep within `slack`
                    // of zero on the other.
                    if far.lo > 0.0 || far.hi < 0.0 {
                        let up = far.lo > 0.0;
                        let held = self.one_side(f, arms.0, &gb, [w.lo, w.hi], (up, slack), budget);
                        if held {
                            proved.push(arms);
                        }
                        return held;
                    }
                    k = if k == 0.0 { 1.0 } else { 2.0 * k };
                }
                false
            })
        })
    }

    /// Whether `D` is at least `-slack` (`up`) or at most `slack` over the window `x` of
    /// `a`'s arm `run` and `b`'s arm `gb`, by the enclosures of the windows of `a`'s pieces
    /// against pieces of `b`'s arm proved to cover their `x`: the pieces are halved where an
    /// enclosure is too loose to tell, and the answer is no where `D` at a piece's middle is
    /// past `slack`, a piece is cut [`CUTS`] times, [`PIECES`] pieces are read or the budget
    /// (one unit a piece) is spent.
    fn one_side(
        &self,
        f: Frame,
        run: [f64; 2],
        gb: &Graph<'_>,
        x: [f64; 2],
        (up, slack): (bool, f64),
        budget: &mut Budget,
    ) -> bool {
        let (a, b) = (self.a, self.b);
        let mut stack = vec![(run, 0)];
        let mut read = 0;
        while let Some(([lo, hi], cuts)) = stack.pop() {
            read += 1;
            if read > PIECES || budget.charge(1).is_err() {
                return false;
            }
            let Some(ga) = piece(a, [lo, hi], f) else {
                return false;
            };
            // The `x` of this piece inside the window.
            let (l, r) = (ga.left.0.lo.max(x[0]), ga.right.0.hi.min(x[1]));
            if l > r {
                continue;
            }
            // A piece of `b`'s arm whose `x` holds `[l, r]`: from the guessed feet, widened
            // twice over until it does, up to the whole arm.
            let (u, v) = (param(gb, l), param(gb, r));
            let (mut s, mut t) = (u.min(v), u.max(v));
            let sub = loop {
                // One unit for each enclosure.
                if budget.charge(1).is_err() {
                    return false;
                }
                let g = piece(b, [s, t], f);
                if g.as_ref()
                    .is_some_and(|g| g.left.0.lo <= l && g.right.0.hi >= r)
                {
                    break g;
                }
                // Twice over: the piece's width, or the arm's where it has none.
                let w = if t > s { t - s } else { gb.hi - gb.lo };
                let wider = ((s - w).max(gb.lo), (t + w).min(gb.hi));
                if wider == (s, t) {
                    break None;
                }
                (s, t) = wider;
            };
            let Some(w) = sub.and_then(|gs| Window::new(&ga, &gs)) else {
                return false;
            };
            let held = if up {
                w.all.lo >= -slack
            } else {
                w.all.hi <= slack
            };
            if held {
                continue;
            }
            let m = lo + 0.5 * (hi - lo);
            let at = f.t.dot(a.curve.point(m) - f.o);
            let d = ga.read(at).0 - gb.read(at).0;
            let past = if up { d.hi < -slack } else { d.lo > slack };
            if past || cuts >= CUTS {
                return false;
            }
            stack.extend([([lo, m], cuts + 1), ([m, hi], cuts + 1)]);
        }
        true
    }

    /// Whether the two pieces, read as graphs in the frame `g` (the search's frame turned so
    /// that `y` runs along the surface's normal, [`Frame::across`]), are clear (row
    /// `PF3541`). Two edges a face takes round opposite sides of a needle point lie in one
    /// plane through its axis, the gap between them along the surface's normal and under the
    /// allowance: a spindle wall's two meridians leaving its pole `2 sqrt(2 e / r)` apart, a
    /// horn torus wall's start and end rims leaving the axis tangent. Read across the surface,
    /// `D` is zero to rounding and halving ended at the precision; read along the normal, it
    /// is their gap.
    ///
    /// `D` here is the gap along the normal, which on a face sloped across the edges is a
    /// fraction of the gap across it. Of [`look`]'s readings, three say only that the
    /// pieces do not meet in space: `D` clear of zero, monotone with one strict sign at both
    /// ends, or bending one way with both ends strictly on the side it bends from. They say
    /// nothing of the face: below the allowance along the normal two edges can cross in the
    /// face while apart in space, and a crossing whose arms leave the window is then lost,
    /// the windows beside it reading clear across (review: `y = s x + c x^3 / 6` and
    /// `y = 0`, `2h` apart along the normal, `an_offset_crossing_in_the_face_is_not_cleared_along_the_normal`).
    /// So they are taken only where the search frame's window bounds the crossings in the
    /// face: its `D` has one strict sign at both ends (an even number of crossings, each
    /// loop no deeper than `across`, which keeps within the allowance), or one end is a
    /// stop at a shared vertex with `hypot(D over the window, across)` within the end's
    /// allowance (every crossing's arms back to the vertex keep within it).
    ///
    /// The two that bound a crossing's depth by `D` (an edge ending within the allowance of
    /// the other; a dip within it) bound nothing in the face, and are taken only with the gap
    /// across the face too: `across`, `D` over the search frame's window, which has the same
    /// origin and `x` (row `PF3541`, review). The bound: at each `x` of the window the two
    /// pieces' points differ by `D` here along the normal and by at most `across` across the
    /// face, so they are within `hypot(|D|, across)` of each other in space.
    ///
    /// - *A stop*: `D` monotone (or bending one way, the other end strictly on the side it
    ///   bends from) has at most one zero, and from it to the stop `|D|` keeps within its
    ///   value at the stop. Taken only where both pieces end there at a vertex their edges
    ///   share and `hypot(|D|, across)` keeps within the end's allowance: the arms from a
    ///   crossing to the vertex stay within it of each other, as [`look`]'s stop asks.
    /// - *A dip*: `D` bending one way with both ends on the other side, its least value
    ///   `m`. Taken only with one end a stop as above and `hypot(m, across)` within the
    ///   allowance: between the stop and any zero `D` lies between `m` and its value at the
    ///   stop (convexity), so the arms from a crossing back to the vertex stay within the
    ///   end's allowance. A dip with no such stop bounds a loop only between two zeros of
    ///   `D`, and here a crossing can sit at one tangential zero (two edges crossing in the
    ///   face, both tangent to it, read along its normal), its arms leaving the window.
    ///
    /// A crossing deeper than the allowance across the face makes `across` pass it, so
    /// neither reading clears it (`a_double_crossing_on_a_sloped_face_is_not_cleared_along_the_normal`).
    ///
    /// One unit for each of the two graphs, spent only where some reading can hold: the
    /// search frame's ends one strict sign, or both pieces ending at a shared vertex.
    fn clear_across(
        &self,
        g: Frame,
        (pa, pb): (&Piece, &Piece),
        search: &Window,
        budget: &mut Budget,
    ) -> bool {
        let (a, b) = (self.a, self.b);
        let across = search.all.mag();
        // Within `room` in space: `d` along the normal, at most `across` across the face.
        let within = |d: f64, room: f64| {
            let far = round_up(round_up(d * d) + round_up(across * across));
            round_up(round_up(far.sqrt()) * (1.0 + FRAME)) <= room
        };
        // The search frame's window bounds the crossings in the face (above).
        let (sl, sr) = (search.left.0, search.right.0);
        let even = ((sl.lo > 0.0 && sr.lo > 0.0) || (sl.hi < 0.0 && sr.hi < 0.0))
            && within(0.0, self.allowed);
        // Every other reading needs both pieces to end at a vertex their edges share.
        let ([a0, a1], [b0, b1]) = (pa.ends, pb.ends);
        let [[j00, j01], [j10, j11]] = self.joint;
        let joined = (a0 && ((j00 && b0) || (j01 && b1))) || (a1 && ((j10 && b0) || (j11 && b1)));
        if !(even || joined) {
            return false;
        }
        if budget.charge(2).is_err() {
            return false;
        }
        let Some(ga) = Graph::new(a, pa.lo, pa.hi, pa.ends, g) else {
            return false;
        };
        let Some(gb) = Graph::new(b, pb.lo, pb.hi, pb.ends, g) else {
            return false;
        };
        let Some(w) = Window::new(&ga, &gb) else {
            return true;
        };
        // Which end of each edge's piece lies at the window's left or right.
        let end_of = |e: [bool; 2], last: bool| {
            let [first, other] = e;
            if last { other } else { first }
        };
        let shared = |left: bool| {
            let (ka, kb) = (left != ga.up, left != gb.up);
            let [j0, j1] = self.joint;
            end_of(pa.ends, ka) && end_of(pb.ends, kb) && end_of(if ka { j1 } else { j0 }, kb)
        };
        let stops =
            |(d, e): (Ivl, bool), left: bool| e && shared(left) && within(d.mag(), self.end);
        let (l, r) = (w.left, w.right);
        // The frame-free readings hold in the face only where the search frame's window
        // bounds its crossings (above).
        let in_face = || {
            let vertex = |e: bool, left: bool| e && shared(left) && within(w.all.mag(), self.end);
            even || vertex(l.1, true) || vertex(r.1, false)
        };
        if clear(w.all) {
            return in_face();
        }
        if clear(w.slope) {
            let same = (l.0.lo > 0.0 && r.0.lo > 0.0) || (l.0.hi < 0.0 && r.0.hi < 0.0);
            return (same && in_face()) || stops(l, true) || stops(r, false);
        }
        w.bend.filter(|c| clear(*c)).is_some_and(|c| {
            // Bends up: look at it upside down where it bends down.
            let flip = |(d, e): (Ivl, bool)| if c.lo > 0.0 { (d, e) } else { (-d, e) };
            let (l, r, all) = (flip(l), flip(r), if c.lo > 0.0 { w.all } else { -w.all });
            let (below_l, below_r) = (l.0.hi < 0.0, r.0.hi < 0.0);
            if (below_l && below_r && in_face())
                || (below_r && stops(l, true))
                || (below_l && stops(r, false))
            {
                return true;
            }
            let (stop_l, stop_r) = (stops(l, true), stops(r, false));
            let (above_l, above_r) = (l.0.lo > 0.0 || stop_l, r.0.lo > 0.0 || stop_r);
            (stop_l || stop_r) && above_l && above_r && within(-all.lo.min(0.0), self.allowed)
        })
    }

    /// The most piece pairs this pair's search is cut into: [`PIECES`] for each run of the
    /// edge of more runs.
    fn most_pieces(&self) -> u32 {
        let runs = |e: &Bound<'_>| crate::radial::bends(e.curve, e.lo, e.hi).len() + 1;
        let runs = runs(self.a).max(runs(self.b));
        PIECES.saturating_mul(u32::try_from(runs).unwrap_or(u32::MAX))
    }

    /// The crossings of the two pieces, halved until each pair of parts is told.
    fn search(&self, start: &(Piece, Piece), budget: &mut Budget) -> Told {
        let (a, b) = (self.a, self.b);
        let mut found: Vec<(Point3, Bracket, Over)> = Vec::new();
        let mut open: Option<(Point3, Why)> = None;
        let mut stack = vec![*start];
        // The arms proved a tangent departure so far (`Pair::departs`).
        let mut proved: Vec<Departed> = Vec::new();
        let mut used = 0;
        // Read only once the first PIECES are spent (`Pair::most_pieces`).
        let mut most = PIECES;
        while let Some((pa, pb)) = stack.pop() {
            if gap(&pa.p, &pb.p) > self.allowed {
                continue;
            }
            let mut shared = None;
            let mut joints = 0;
            for (i, row) in self.joint.iter().enumerate() {
                for (j, hit) in row.iter().enumerate() {
                    let at = |e: &[bool; 2], i: usize| e.get(i).copied().unwrap_or(false);
                    if *hit && at(&pa.ends, i) && at(&pb.ends, j) {
                        shared = Some((i, j));
                        joints += 1;
                    }
                }
            }
            // Every crossing told here would be within a shared vertex's reach, so dropped.
            if self.in_joint(&pa) {
                continue;
            }
            // Every crossing here is an edge's end vertex on the other edge, within the allowance.
            if self.at_own_end(&pa, &pb) {
                continue;
            }
            if let (Some((i, j)), 1) = (shared, joints) {
                // Directed away from the vertex both have: no chord of one along the other's.
                let d = pa.chord.dot(pb.chord);
                let against = if i == j { d.hi < 0.0 } else { d.lo > 0.0 };
                if against || skew(pa.chord, pb.chord) {
                    continue;
                }
            }
            used += 1;
            let middle = |p: &Piece| p.lo + 0.5 * (p.hi - p.lo);
            if used > most && most == PIECES {
                most = self.most_pieces();
            }
            let stopped = if used > most {
                Some(Why::Ceiling)
            } else {
                budget.charge(2).is_err().then_some(Why::Exhausted)
            };
            if let Some(why) = stopped {
                open = open.or_else(|| Some((a.curve.point(middle(&pa)), why)));
                break;
            }
            let (s, t) = (middle(&pa), middle(&pb));
            // Reject only a chart whose same dx enclosure would be
            // rejected after constructing the second derivative tree.
            let impossible = |e: &Bound<'_>, v: &Piece, axis: Vec3| {
                e.smooth && !clear(along(axis, v.d)) && e.spans.same_first(v.lo, v.hi)
            };
            if let Some(f) = Frame::new(self.surface, a, s, b, t)
                && !impossible(a, &pa, f.t)
                && !impossible(b, &pb, f.t)
                && let Some(ga) = Graph::new(a, pa.lo, pa.hi, pa.ends, f)
                && let Some(gb) = Graph::new(b, pb.lo, pb.hi, pb.ends, f)
            {
                // Heights off the frame's plane further apart than the allowance: the pieces
                // are, in space (module doc, **Clear**).
                if round_down((ga.z - gb.z).mig() * (1.0 - FRAME)) > self.allowed {
                    continue;
                }
                let Some(w) = Window::new(&ga, &gb) else {
                    continue;
                };
                match look(&w, &ga, &gb, self.allowed, self.end, [a, b], || {
                    self.one_patch(&ga, &gb, a, b, budget)
                }) {
                    _ if budget.used() > budget.limit() => {
                        open = open.or_else(|| Some((a.curve.point(s), Why::Exhausted)));
                        break;
                    }
                    Look::Clear => continue,
                    Look::Once => {
                        let x = w.root(&ga, &gb);
                        let (s, t) = (param(&ga, x), param(&gb, x));
                        let inside = |c: &Over| {
                            let [p, q] = c;
                            p.0 <= s && s <= p.1 && q.0 <= t && t <= q.1
                        };
                        if found.iter().any(|(_, _, over)| inside(over)) {
                            continue;
                        }
                        if self.at_joint(a.curve.point(s)) {
                            continue;
                        }
                        match self.settle(f, s, t, budget) {
                            Settled::Shallow => continue,
                            Settled::Crossing { at, depth, over } => {
                                found.push((at, depth, over));
                                continue;
                            }
                            // A crossing left open may be a tangent departure (no crossing
                            // settled deeper than the allowance is one: `Pair::departs`). Asked
                            // only while the pair holds no undecided entry: the first is kept,
                            // so a later answer could not change the result.
                            Settled::Open(_)
                                if open.is_none()
                                    && self.departs(f, (&pa, &pb), &mut proved, budget) =>
                            {
                                continue;
                            }
                            Settled::Open(why @ (Why::AtAllowance | Why::Exhausted)) => {
                                open = open.or_else(|| Some((a.curve.point(s), why)));
                                continue;
                            }
                            Settled::Open(_) => {}
                        }
                    }
                    // Apart along the surface's normal more than across it: read the pieces
                    // across that normal too (a guess picks the pairs; only a clear reading
                    // is taken, never a crossing).
                    Look::Cut
                        if (ga.z - gb.z).mid().abs() > w.all.mag()
                            && self.clear_across(f.across(), (&pa, &pb), &w, budget) =>
                    {
                        continue;
                    }
                    Look::Cut => {}
                }
            }
            let (la, lb) = (side(&pa.p), side(&pb.p));
            if pa.cuts.min(pb.cuts) >= CUTS || la.max(lb) <= NEAR * self.allowed {
                // A tangent departure is read only here, where the pieces are as fine as
                // they get, and where a crossing is left open: elsewhere they are cut as before.
                let mut departs = || {
                    Frame::new(self.surface, a, s, b, t)
                        .is_some_and(|f| self.departs(f, (&pa, &pb), &mut proved, budget))
                };
                if shared.is_none() && !self.by_joint(&pa, &pb) && (open.is_some() || !departs()) {
                    open = open.or_else(|| Some((a.curve.point(s), Why::Precision)));
                }
                continue;
            }
            if budget.charge(2).is_err() {
                open = open.or_else(|| Some((a.curve.point(s), Why::Exhausted)));
                break;
            }
            if (la >= lb && pa.cuts < CUTS) || pb.cuts >= CUTS {
                stack.extend(a.halves(&pa).map(|h| (h, pb)));
            } else {
                stack.extend(b.halves(&pb).map(|h| (pa, h)));
            }
        }
        (found.into_iter().map(|(p, d, _)| (p, d)).collect(), open)
    }

    /// The run of one edge along the other from an end to an end, if there is one.
    fn overlap(&self, budget: &mut Budget, stop: &Stop) -> Result<Lies, CheckError> {
        let (a, b) = (self.a, self.b);
        // The ends of either edge on the other: the parameters, and whether both end there.
        let mut marks: Vec<(f64, f64, bool)> = Vec::new();
        for (i, row) in self.joint.iter().enumerate() {
            for (j, hit) in row.iter().enumerate() {
                if *hit {
                    marks.push((a.end(i), b.end(j), true));
                }
            }
        }
        let [a0, a1] = [0, 1].map(|i| self.joint.get(i).is_some_and(|r| r.contains(&true)));
        let [b0, b1] = [0, 1].map(|j| self.joint.iter().any(|r| r.get(j) == Some(&true)));
        for (from, onto, i, shared) in [(a, b, 0, a0), (a, b, 1, a1), (b, a, 0, b0), (b, a, 1, b1)]
        {
            if shared {
                continue;
            }
            let p = from.curve.point(from.end(i));
            let boxed = Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z));
            if gap(&boxed, &onto.bx) > self.same {
                continue;
            }
            let t = onto.foot(p);
            if onto.curve.point(t).distance(p) > self.same {
                continue;
            }
            let own = from.end(i);
            marks.push(if core::ptr::eq(from, a) {
                (own, t, false)
            } else {
                (t, own, false)
            });
        }
        // The furthest two apart along `a`, then along `b` (where `a` is closed).
        let far = |key: fn(&(f64, f64, bool)) -> f64| {
            let by = |x: &&(f64, f64, bool), y: &&(f64, f64, bool)| key(x).total_cmp(&key(y));
            marks
                .iter()
                .min_by(by)
                .zip(marks.iter().max_by(by))
                .map(|(p, q)| (*p, *q))
        };
        let (Some((p, q)), Some((u, v))) = (far(|m| m.0), far(|m| m.1)) else {
            return Ok(Lies::Off);
        };
        for (on, other, (lo, hi), (from, to), shared) in [
            (a, b, (p.0, q.0), (p.1, q.1), [p.2, q.2]),
            (b, a, (u.1, v.1), (u.0, v.0), [u.2, v.2]),
        ] {
            if let Some((length, gap)) = self.run_along(on, other, lo, hi, budget, stop)? {
                let [from, to] = abreast(on, other, [lo, hi], [from, to], shared);
                let joints = shared == [true; 2];
                let ends = [(lo, from, shared[0]), (hi, to, shared[1])];
                match self.past(on, other, ends, budget) {
                    Past::Contact => continue,
                    Past::Open(w, why) => return Ok(Lies::Open(on.curve.point(w), why)),
                    Past::Stays => {}
                }
                return Ok(Lies::Along(Run {
                    ends: [on.curve.point(lo), on.curve.point(hi)],
                    length,
                    gap,
                    joints,
                }));
            }
        }
        Ok(Lies::Off)
    }

    /// Reads a run of `on` along `other` on past each of its ends (the parameter on either edge,
    /// and whether both edges end there), module doc, **An overlap**.
    fn past(
        &self,
        on: &'b Bound<'a>,
        other: &'b Bound<'a>,
        [first, last]: [(f64, f64, bool); 2],
        budget: &mut Budget,
    ) -> Past {
        if first.2 && last.2 {
            return Past::Stays;
        }
        let (run, over) = ([first.0, last.0], [first.1, last.1]);
        // The end the edges are read to part at.
        let mut parts = None;
        for ((v, over_v, _), (w, over_w, shared)) in [(first, last), (last, first)] {
            if shared {
                continue;
            }
            let strand = |e, v: f64, w: f64| Strand {
                e,
                at: w,
                up: w > v,
            };
            match self.onward(strand(on, v, w), strand(other, over_v, over_w), budget) {
                Onward::Turns => return Past::Stays,
                Onward::Open(why) => return Past::Open(w, why),
                Onward::Parts => parts = Some(w),
                Onward::Meets => {}
            }
        }
        let last = if last.2 { first.0 } else { last.0 };
        let change = self.changes(on, other, run, over, parts.is_some(), budget);
        if budget.used() > budget.limit() {
            return Past::Open(last, Why::Exhausted);
        }
        match (parts, change) {
            (Some(_), Change::Opens) => Past::Contact,
            (Some(w), _) => Past::Open(w, Why::Precision),
            (None, Change::None) => Past::Stays,
            (None, _) => Past::Open(last, Why::Contact),
        }
    }

    /// How the gap `D` between `on` over `run` and `other` over `over` changes, over one window
    /// in the frame at the run's start. `D` is enclosed with its arithmetic, but the recorded
    /// coordinates are themselves rounded: a change is one of the edges' only past what that
    /// rounding ([`stored`]) can make at two places on both, and none only within it and the
    /// enclosure's own width at the ends. What lies between is not told (row `PF6521`: 1.4e-14
    /// over 20 mm).
    fn changes(
        &self,
        on: &Bound<'_>,
        other: &Bound<'_>,
        run: [f64; 2],
        over: [f64; 2],
        parted: bool,
        budget: &mut Budget,
    ) -> Change {
        // One curve over one range (the second's is a foot, right to a rounding): no gap, however
        // it bends, where no single window could be read.
        let long = on.hi - on.lo;
        let abreast = |(s, t): (&f64, &f64)| (s - t).abs() <= 1e-12 * long;
        if on.curve == other.curve && run.iter().zip(&over).all(abreast) {
            return Change::None;
        }
        let mut at = |i: usize| {
            let Some((&x, &y)) = run.get(i).zip(over.get(i)) else {
                return Change::Unsure;
            };
            let Some(f) = Frame::new(self.surface, on, x, other, y) else {
                return Change::Unsure;
            };
            self.change_in_frame([on, other], run, over, parted, f, budget)
        };
        let start = at(0);
        // Which end supplied the tangent plane depends on the edge
        // direction in the record. A narrow, curved strip can turn its
        // normal a long way even on a short run. Only after a certified
        // departure, try the other endpoint's surface frame. Demand
        // the SAME full-run gap, storage and crossing proofs there.
        if parted && !matches!(start, Change::Opens) {
            if matches!(at(1), Change::Opens) {
                return Change::Opens;
            }
            // On a twisted strip both endpoint planes can create a
            // spurious return. An interior frame must meet the same
            // full-run conditions as each endpoint frame.
            if let Some(mid) = Frame::new(
                self.surface,
                on,
                run[0].midpoint(run[1]),
                other,
                over[0].midpoint(over[1]),
            ) && matches!(
                self.change_in_frame([on, other], run, over, true, mid, budget),
                Change::Opens
            ) {
                return Change::Opens;
            }
        }
        start
    }

    fn change_in_frame(
        &self,
        [on, other]: [&Bound<'_>; 2],
        run: [f64; 2],
        over: [f64; 2],
        parted: bool,
        f: Frame,
        budget: &mut Budget,
    ) -> Change {
        if budget.used() > budget.limit() {
            return Change::Unsure;
        }
        let (Some(ga), Some(gb)) = (piece(on, run, f), piece(other, over, f)) else {
            return Change::Unsure;
        };
        let Some(w) = Window::new(&ga, &gb) else {
            return Change::Unsure;
        };
        let Some((x, y)) = stored(on, f.n).zip(stored(other, f.n)) else {
            return Change::Unsure;
        };
        let most = round_up(2.0 * round_up(x + y));
        let width = |d: Ivl| round_up(d.hi - d.lo);
        let read = round_up(width(w.left.0) + width(w.right.0));
        // The endpoint readings may both be wider than the variation,
        // especially in a distant frame. Once the continuation has been
        // proved to part, a certified slope can still show that the gap
        // changes by more than storage rounding. It cannot certify a
        // turn, a common contact line, or the absence of a crossing.
        if parted
            && drift(
                [ga.left.0, gb.left.0],
                [ga.right.0, gb.right.0],
                ga.slope - gb.slope,
            ) > most
            && matches!(
                look(&w, &ga, &gb, self.allowed, self.end, [on, other], || self
                    .one_patch(&ga, &gb, on, other, budget)),
                Look::Clear
            )
        {
            return Change::Opens;
        }
        if w.all.mag() <= round_up(most + read) {
            Change::None
        } else if w.changes(&ga, &gb) > most
            && matches!(
                look(&w, &ga, &gb, self.allowed, self.end, [on, other], || self
                    .one_patch(&ga, &gb, on, other, budget)),
                Look::Clear
            )
        {
            Change::Opens
        } else {
            Change::Unsure
        }
    }

    /// What the face's boundary does past the end of a run, from `p` on one edge and `q`
    /// abreast of it on the other, one of them at its edge's end (module doc, **An overlap**).
    /// Both are followed from edge to edge while neither turns, over windows of the edges as
    /// trimmed: the rest of the two edges, halved until the window says one thing
    /// ([`Self::part`]). A rest passed over unread at an edge's end lies, enclosed, within
    /// [`NEAR`] of `same` of it. Four budget units a window, at most [`PIECES`] windows.
    fn onward(&self, mut p: Strand<'a, 'b>, mut q: Strand<'a, 'b>, budget: &mut Budget) -> Onward {
        let (mut cuts, mut share) = (0, 1.0);
        let rest = NEAR * self.same;
        for _ in 0..PIECES {
            let (p_ends, q_ends) = (p.ended(rest), q.ended(rest));
            if p_ends || q_ends {
                // Both go to one vertex, and all that is left of either is within reach of it.
                let ahead = |s: &Strand<'_, '_>| s.e.ends.get(s.ahead()).copied();
                let vertex = p.e.curve.point(p.e.end(p.ahead()));
                let left =
                    |s: &Strand<'_, '_>| s.e.within(vertex, s.at, s.e.end(s.ahead()), self.same);
                if ahead(&p) == ahead(&q) && left(&p) && left(&q) {
                    return Onward::Meets;
                }
                for (s, ends) in [(&mut p, p_ends), (&mut q, q_ends)] {
                    if ends {
                        match self.turn(s, budget) {
                            Ok(next) => *s = next,
                            Err(told) => return told,
                        }
                    }
                }
                (cuts, share) = (0, 1.0);
                continue;
            }
            if budget.charge(4).is_err() {
                return Onward::Open(Why::Exhausted);
            }
            // The first's rest, or a part of it, and the second's as far as abreast of that.
            let (p_end, q_end) = (p.stop(), q.stop());
            let mut to = p.at + (p_end - p.at) * share;
            let over = q.e.foot_in(p.e.curve.point(to), [q.at, q_end]);
            if over.to_bits() == q_end.to_bits() {
                to = p.e.foot_in(q.e.curve.point(q_end), [p.at, to]);
            }
            match self.part(p, q, to, over) {
                Some(true) => return Onward::Parts,
                Some(false) => {
                    (p.at, q.at) = (to, over);
                    (cuts, share) = (0, 1.0);
                }
                None if cuts < CUTS => (cuts, share) = (cuts + 1, 0.5 * share),
                None => return Onward::Open(Why::Precision),
            }
        }
        Onward::Open(Why::Ceiling)
    }

    /// Over the pieces from `p` to its edge's `to` and from `q` to `over`: whether the two
    /// part (`true`), or lie within `same` all the way (`false`); `None` where neither is told.
    ///
    /// The gap is read as two graphs over one `x`: `D` across the edges in the surface and `H`
    /// along its normal. They part where either has a slope clear of zero, away from it, and at
    /// the far end is past `same` from the whole of the other piece. They lie within `same`
    /// where the two enclosures together do. A stretch of one piece past the other's `x`, `u`
    /// long, is `u` further along and `u` times its slope further off.
    fn part(&self, p: Strand<'_, '_>, q: Strand<'_, '_>, to: f64, over: f64) -> Option<bool> {
        let f = Frame::new(self.surface, p.e, p.at, q.e, q.at)?;
        let read = |f: Frame| {
            let (a, b) = (piece(p.e, [p.at, to], f)?, piece(q.e, [q.at, over], f)?);
            // Both go one way in the frame.
            if (a.up == p.up) != (b.up == q.up) {
                return None;
            }
            let past = (a.left.0 - b.left.0)
                .mag()
                .max((a.right.0 - b.right.0).mag());
            Some((Window::new(&a, &b)?, a.up == p.up, past))
        };
        let (d, ahead, u) = read(f)?;
        let (h, _, _) = read(f.across())?;
        let leaves = |w: &Window| {
            let far = if ahead { w.right.0 } else { w.left.0 };
            let grows = clear(w.slope) && (((w.slope.lo > 0.0) == ahead) == (far.lo > 0.0));
            grows && clear(far) && w.apart(far) > self.same
        };
        if leaves(&d) || leaves(&h) {
            return Some(true);
        }
        let most = |w: &Window| Ivl::from(round_up(w.all.mag() + round_up(w.steep * u)));
        let far = Vec3::new(Ivl::from(u), most(&d), most(&h)).norm().hi;
        (round_up(far * (1.0 + FRAME)) <= self.same).then_some(false)
    }

    /// The strand past the stop of `s`: inside its edge, or on the edge that every loop which
    /// passes the end goes on to, the same way. Past a turn there is none
    /// ([`Strand::joins`]).
    ///
    /// A turn too short to be told may be told past it: the links after it are passed while
    /// each lies, whole, within `same` of the place, and the turn is then between what comes
    /// before them and after. Nothing but a turn is told so. One budget unit a link.
    fn turn(&self, s: &Strand<'a, 'b>, budget: &mut Budget) -> Result<Strand<'a, 'b>, Onward> {
        let nexts = |e: &'b Bound<'a>, i: usize| e.next.get(i).map_or(&[][..], Vec::as_slice);
        let open = Err(Onward::Open(Why::Precision));
        let at = s.stop();
        let come = Strand { at, ..*s };
        if at.to_bits() != s.e.end(s.ahead()).to_bits() {
            return match come.joins(come, budget) {
                Joins::Smooth => Ok(come),
                Joins::Turns => Err(Onward::Turns),
                Joins::Unsure => open,
            };
        }
        let place = s.e.curve.point(at);
        let mut on: Option<Strand<'a, 'b>> = None;
        let mut unsure = false;
        for start in nexts(s.e, s.ahead()) {
            let mut link = *start;
            let mut smooth = None;
            for k in 0..self.edges.len() {
                if budget.charge(1).is_err() {
                    return Err(Onward::Open(Why::Exhausted));
                }
                let (id, i) = link;
                let Some(e) = self.edge(id) else {
                    break;
                };
                let next = Strand {
                    e,
                    at: e.end(i),
                    up: i == 0,
                };
                match come.joins(next, budget) {
                    Joins::Turns => return Err(Onward::Turns),
                    Joins::Smooth if k == 0 => {
                        smooth = Some(next);
                        break;
                    }
                    Joins::Smooth | Joins::Unsure => {}
                }
                match nexts(e, 1 - i) {
                    [one] if e.within(place, e.lo, e.hi, self.same) => link = *one,
                    _ => break,
                }
            }
            let one_way = |o: Strand<'_, '_>, n: Strand<'_, '_>| (o.e.id, o.up) == (n.e.id, n.up);
            match smooth {
                Some(n) if on.is_none_or(|o| one_way(o, n)) => on = Some(n),
                _ => unsure = true,
            }
        }
        match on {
            Some(next) if !unsure => Ok(next),
            None if !unsure => Err(Onward::Turns),
            _ => open,
        }
    }

    fn edge(&self, id: EdgeId) -> Option<&'b Bound<'a>> {
        let k = self.edges.binary_search_by_key(&id, |e| e.id).ok()?;
        self.edges.get(k)
    }

    /// Whether the face goes round its surface from one edge to the other: in uv, where a
    /// loop is a closed chain, each use of one lies whole periods from each use of the
    /// other, in one loop (module doc, the contact line).
    fn round(&self) -> bool {
        let d = self.surface.domain();
        let turns = |x: Point2, y: Point2| {
            let k = |x: f64, y: f64, w: Option<f64>| w.map_or(0.0, |w| ((x - y) / w).round());
            [k(x.x, y.x, d.u.period()), k(x.y, y.y, d.v.period())]
        };
        // `a`'s ends as ends of `b`: the same vertex at the same end, or the other way.
        let [[same, _], [_, too]] = self.joint;
        let (b0, b1) = if same && too {
            (self.b.lo, self.b.hi)
        } else {
            (self.b.hi, self.b.lo)
        };
        let apart = |(i, p): &(usize, &Curve2), (j, q): &(usize, &Curve2)| {
            let k = turns(p.point(self.a.lo), q.point(b0));
            i == j && k != [0.0; 2] && k == turns(p.point(self.a.hi), q.point(b1))
        };
        let mut uses = self.a.uv.iter().zip(core::iter::repeat(&self.b.uv));
        !self.a.uv.is_empty()
            && !self.b.uv.is_empty()
            && uses.all(|(p, all)| all.iter().all(|q| apart(p, q)))
    }

    /// The length and gap of `on` over `[lo, hi]` along `other`, when it is proved within
    /// `same` all the way and long enough.
    fn run_along(
        &self,
        on: &Bound<'_>,
        other: &Bound<'_>,
        lo: f64,
        hi: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Bracket, Bracket)>, CheckError> {
        const PARTS: u32 = 8;
        // A single marked parameter has no positive-length run.
        // This only rejects an overlap in this direction. The caller
        // still checks the other curve (including a closed one), and
        // the usual search for crossings remains in force.
        if lo == hi {
            return Ok(None);
        }
        let at = |k: u32| {
            on.curve
                .point(lo + (hi - lo) * f64::from(k) / f64::from(PARTS))
        };
        let mut length = 0.0;
        let mut p = at(0);
        for k in 1..=PARTS {
            let q = at(k);
            let d = |x: f64, y: f64| Ivl::from(x) - Ivl::from(y);
            length =
                round_down(length + Vec3::new(d(p.x, q.x), d(p.y, q.y), d(p.z, q.z)).norm().lo);
            p = q;
        }
        if length.is_nan() || length <= LONG * self.same {
            return Ok(None);
        }
        let (Some(over), Some(range)) = (Extent1d::new(lo, hi), Extent1d::new(other.lo, other.hi))
        else {
            return Ok(None);
        };
        let aim = Aim::Decide {
            allowance: self.same,
            width: NEAR * self.same,
        };
        // A few points first: a chain's neighbours and a lens's two sides are out at once.
        for k in [PARTS / 2, 1, PARTS - 1] {
            let p = at(k);
            if other.curve.point(other.foot(p)).distance(p) <= self.same {
                continue;
            }
            match point_curve_gap(p, other.curve, &range, aim, budget, stop) {
                Ok(g) if g.exceeds(self.same) == Some(false) => {}
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(CheckError::Cancelled),
                _ => return Ok(None),
            }
        }
        match curve_curve_gap(on.curve, &over, other.curve, &range, aim, budget, stop) {
            Ok(g) if g.exceeds(self.same) == Some(false) => {
                let j = on.spans.jet(lo, hi);
                let [d] = j.d;
                let most = round_up(d.norm().hi * round_up(hi - lo)).max(length);
                Ok(Bracket::new(length, most).map(|l| (l, g)))
            }
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(CheckError::Cancelled),
            _ => Ok(None),
        }
    }
}

/// The graph of an edge between two parameters in either order.
fn piece<'c>(e: &Bound<'c>, [x, y]: [f64; 2], f: Frame) -> Option<Graph<'c>> {
    let (lo, hi) = (x.min(y), x.max(y));
    let ends = [lo <= e.lo, hi >= e.hi];
    (lo < hi).then(|| Graph::new(e, lo, hi, ends, f)).flatten()
}

/// An edge along another.
struct Run {
    ends: [Point3; 2],
    length: Bracket,
    gap: Bracket,
    /// Both edges end at both ends of it.
    joints: bool,
}

/// The parameter of the graph's edge at `x`: a guess.
fn param(g: &Graph<'_>, x: f64) -> f64 {
    let f = &g.frame;
    let mut t = g.lo + 0.5 * (g.hi - g.lo);
    for _ in 0..24 {
        let j = g.curve.jet::<1>(t, Approach::Above);
        let [d] = j.d;
        let next = (t + (x - f.t.dot(j.point - f.o)) / f.t.dot(d)).clamp(g.lo, g.hi);
        if next.is_nan() || (next - t).abs() <= 1e-15 * (g.hi - g.lo) {
            break;
        }
        t = next;
    }
    t
}

/// The face's edges with a curve, each once, by id, or the first that has no box. The knots and spans not
/// in `read` yet are paid for by the block; the uses are the caller's to pay.
fn bounds<'a>(
    body: &Brep,
    f: Face<'a>,
    read: &mut Read<'a>,
    pay: Pay<'_>,
) -> Result<Result<Vec<Bound<'a>>, EdgeId>, CheckError> {
    let mut out: BTreeMap<EdgeId, Bound<'a>> = BTreeMap::new();
    let mut nexts: Vec<[(EdgeId, usize); 2]> = Vec::new();
    for (k, l) in f.loops().enumerate() {
        // Where each use of an edge with a curve starts and ends: the edge and its end.
        let ways: Vec<[(EdgeId, usize); 2]> = l
            .uses()
            .filter(|u| matches!(u.edge().shape(), EdgeShape::Curve { .. }))
            .map(|u| {
                let last = usize::from(u.sense() == Sense::Forward);
                [(u.edge().id(), 1 - last), (u.edge().id(), last)]
            })
            .collect();
        let after = ways.iter().cycle().skip(1);
        nexts.extend(
            ways.iter()
                .zip(after)
                .map(|([_, out], [into, _])| [*out, *into]),
        );
        for u in l.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let uv = match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some((k, curve)),
                UseGeom::Point(_) => None,
            };
            if let Some(b) = out.get_mut(&e.id()) {
                b.uv.extend(uv);
                continue;
            }
            let (lo, hi) = (interval.min(), interval.max());
            let spans = match read.entry(e.id()) {
                Entry::Occupied(at) => at.into_mut(),
                Entry::Vacant(at) => at.insert(Rc::new(Spans::new(curve, lo, hi, pay)?)),
            };
            spans.index(false, pay)?;
            let bx = spans.jet(lo, hi).point;
            if !(bx.x.is_finite() && bx.y.is_finite() && bx.z.is_finite()) {
                return Ok(Err(e.id()));
            }
            let bound = Bound {
                id: e.id(),
                curve,
                spans: Rc::clone(spans),
                uv: uv.into_iter().collect(),
                lo,
                hi,
                ends: e.ends(),
                next: [Vec::new(), Vec::new()],
                bx,
                reach: reach(e.accuracy(), body.resolution()),
                stated: stated(e.accuracy(), body.resolution().zone().mm()),
                smooth: spans.corners().is_empty(),
                stops: [curve.stops_at(lo), curve.stops_at(hi)],
            };
            out.insert(e.id(), bound);
        }
    }
    for [x, y] in nexts {
        for ((id, i), to) in [(x, y), (y, x)] {
            if let Some(ends) = out.get_mut(&id).and_then(|b| b.next.get_mut(i)) {
                ends.push(to);
            }
        }
    }
    Ok(Ok(out.into_values().collect()))
}

/// The face's pairs (see the module doc).
fn face<'a>(
    body: &Brep,
    f: Face<'a>,
    read: &mut Read<'a>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let edges = match bounds(body, f, read, &mut unpaid)? {
        Ok(e) => e,
        Err(edge) => {
            out.undecided.push(Undecided::NotFinite {
                edge,
                face: Some(f.id()),
            });
            return Ok(());
        }
    };
    let spans: usize = edges.iter().map(|e| e.spans.count() / BLOCK).sum();
    budget.record(budget.remaining().min(spans as u64));
    // The boxes that meet, by a sweep along x.
    let mut order: Vec<(usize, &Bound<'_>)> = edges.iter().enumerate().collect();
    order.sort_by(|(i, a), (j, b)| a.bx.x.lo.total_cmp(&b.bx.x.lo).then(i.cmp(j)));
    let widest = edges.iter().map(|b| b.reach).fold(0.0, f64::max);
    let mut near: Vec<(usize, usize)> = Vec::new();
    for (k, &(i, a)) in order.iter().enumerate() {
        if matches!(a.curve, Curve::Nurbs(_)) {
            near.push((i, i));
        }
        for &(j, b) in order.iter().skip(k + 1) {
            if b.bx.x.lo > a.bx.x.hi + 2.0 * widest {
                break;
            }
            if gap(&a.bx, &b.bx) <= round_up(a.reach + b.reach) {
                near.push((i.min(j), i.max(j)));
            }
        }
    }
    near.sort_unstable();
    each_pair(body, f, &edges, near, budget, stop, out)
}

/// The pairs `near` of the face's `edges`, by index, each given an equal share of what is left.
fn each_pair<'a>(
    body: &Brep,
    f: Face<'a>,
    edges: &[Bound<'a>],
    near: Vec<(usize, usize)>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let n = near.len();
    for (k, (i, j)) in near.into_iter().enumerate() {
        let (Some(a), Some(b)) = (edges.get(i), edges.get(j)) else {
            continue;
        };
        let share = budget.remaining() / (n - k).max(1) as u64;
        let mut sub = Budget::new(share);
        if i == j {
            own(body, f, a, &mut sub, stop, out)?;
        } else {
            two(body, f, [a, b], edges, &mut sub, stop, out)?;
        }
        // The pair's entry keeps its first reason; that its share ran out is told here.
        out.short |= sub.used() > share;
        budget.record(sub.used().min(share));
    }
    Ok(())
}

/// Optional proofs never own the rest of the search. Keep at least
/// 63/64 of the remaining grant for the ordinary path, including
/// when an enclosure fails after doing work.
fn attempt(budget: &mut Budget, prove: impl FnOnce(&mut Budget) -> Option<()>) -> bool {
    let grant = (budget.remaining() / 64).min(1024);
    if grant == 0 {
        return false;
    }
    let mut trial = Budget::new(grant);
    let ok = prove(&mut trial).is_some();
    budget.record(trial.used().min(grant));
    ok && trial.used() <= grant
}

/// One pair of different edges of the face's `edges`.
fn two<'a>(
    body: &Brep,
    f: Face<'a>,
    [a, b]: [&Bound<'a>; 2],
    edges: &[Bound<'a>],
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let joint = a.ends.map(|x| b.ends.map(|y| x == y));
    let allowed = round_up(a.reach + b.reach);
    if attempt(budget, |budget| separate::disjoint(a, b, allowed, budget)) {
        return Ok(());
    }
    let wide = a
        .ends
        .iter()
        .filter(|v| b.ends.contains(v))
        .filter_map(|v| body.vertex(*v))
        .map(|v| reach(v.accuracy(), body.resolution()))
        .fold(0.0, f64::max);
    let pair = Pair {
        surface: f.surface(),
        edges,
        a,
        b,
        joint,
        allowed,
        same: a.reach.max(b.reach),
        end: 2.0 * wide + allowed,
        slack: Some(round_up(a.stated + b.stated)),
    };
    let mm = Length::from_mm(allowed);
    if attempt(budget, |budget| halves::lens(&pair, budget)) {
        return Ok(());
    }
    let lies = pair.overlap(budget, stop)?;
    if let Lies::Along(run) = lies {
        let [from, to] = run.ends;
        if run.joints && pair.round() {
            return Ok(());
        }
        if run.joints {
            out.undecided.push(Undecided::LoopsCross {
                face: f.id(),
                a: a.id,
                b: b.id,
                near: from.midpoint(to),
                allowed: mm,
                why: Why::Contact,
            });
        } else {
            out.list.push(Finding::EdgesOverlap {
                face: f.id(),
                a: a.id,
                b: b.id,
                ends: [from, to],
                length: run.length,
                gap: run.gap,
                allowed: Length::from_mm(pair.same),
            });
        }
        return Ok(());
    }
    if matches!(lies, Lies::Off)
        && (nested(a.curve, b.curve)
            || planes_part(a.curve, b.curve)
            || crosses_no_deeper((a.curve, [a.lo, a.hi]), b.curve, allowed)
            || crosses_no_deeper((b.curve, [b.lo, b.hi]), a.curve, allowed))
    {
        return Ok(());
    }
    if budget.charge(2).is_err() {
        out.undecided.push(starved(f, a, b, mm));
        return Ok(());
    }
    if matches!(lies, Lies::Off) && attempt(budget, |budget| departure::clear(&pair, budget)) {
        return Ok(());
    }
    if matches!(lies, Lies::Off) && attempt(budget, |budget| rail_away::clear(&pair, budget)) {
        return Ok(());
    }
    let (crossings, open) = pair.search(&(a.whole(), b.whole()), budget);
    let open = match lies {
        Lies::Open(at, why) => Some((at, why)),
        _ => open,
    };
    report(f, &pair, (crossings, open), out);
    Ok(())
}

/// The work [`loops_crossed`] gives one pair of edges: two edges that cross at an angle are told in
/// some tens of units, and a pair not told in this many is left to the check.
const CROSSED: u64 = 1 << 10;

/// The work [`loops_touching`] gives one pair of edges.
const TOUCHING: u64 = 1 << 16;

/// The sine of the turn between the normals on a closed face's two sides past which they are read as a sharp edge
/// ([`chart_seam`]).
const SHARP: f64 = 1e-3;

/// Whether the edge `e` of `face` is only where the face's chart closes: used twice by it, at two places of its chart,
/// and at no place read is the surface shown to turn there. It bounds nothing. A closed spline whose two sides
/// meet at an angle has a real edge there, and so has a slit, both of whose sides lie at one place of the chart.
///
/// Only a turn is a proof, one place being enough. A face taken for smooth is left to [`check`](crate::check).
fn chart_seam(e: scx_brep::Edge<'_>, face: Face<'_>) -> bool {
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return false;
    };
    if e.fins().len() < 2 {
        return false;
    }
    let sides: Vec<&Curve2> = e
        .uses()
        .filter(|u| u.face().id() == face.id())
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some(curve),
            UseGeom::Point(_) => None,
        })
        .collect();
    let [one, other] = sides[..] else {
        return false;
    };
    let surface = face.surface();
    let normal = |uv, from| surface.normal(uv, [from; 2]).map(UnitVec3::as_vec);
    [0.5, 0.25, 0.75, 0.0625, 0.9375].iter().all(|k| {
        let t = interval.min() + k * (interval.max() - interval.min());
        let [p, q] = [one, other].map(|c| c.point(t));
        if p == q {
            return false;
        }
        // at a side of the chart both limits are the one there is; at a knot within it the two are read apart
        let ways = [Approach::Below, Approach::Above];
        let turns = |a, b| match (normal(p, a), normal(q, b)) {
            (Some(m), Some(n)) => m.cross(n).length() > SHARP || m.dot(n) < 0.,
            _ => false,
        };
        !ways.iter().all(|&a| ways.iter().all(|&b| turns(a, b)))
    })
}

/// Two edges of `face` with no vertex in common that are proved to cross or to lie along each other
/// ([`Finding::LoopsCross`], [`Finding::EdgesOverlap`]), the lower first: its loops, or one loop and
/// itself, bound no region of the surface, whatever its kind. `None` proves nothing. Neighbours are left
/// to [`check`](crate::check), and so is an edge where the face's chart closes smoothly ([`chart_seam`]): it bounds
/// nothing, so a loop across it leaves the region what it is, cut open in a bad place.
///
/// Every edge of the face, and every pair met on the way, one passed over too, takes a unit of `budget` and
/// polls `stop`; a pair searched takes its search as well, [`CROSSED`] units at most, and one not told in
/// those is left to the check.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `stop` is set, [`CheckError::Exhausted`] when `budget` runs out.
pub fn loops_crossed(
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[EdgeId; 2]>, CheckError> {
    pairs_met(body, face, CROSSED, budget, stop, |pair, met, _| {
        Ok(match met {
            Met::Along | Met::Crossed => Some([pair.a.id, pair.b.id]),
            Met::Near(_) | Met::Apart => None,
        })
    })
}

/// How two edges of a face with no vertex in common meet ([`loops_touching`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LoopTouch {
    /// They are proved to cross.
    Crossing,
    /// They come within the resolution of each other at a point, and are not proved to cross.
    AtPoint,
    /// They run along each other.
    Along,
}

/// Two edges of `face` with no vertex in common that cross, lie along each other, or come within the
/// resolution of each other, the lower first: where a search for a crossing ends undecided it leaves the
/// place, and two points of the edges there that near are the proof. `None` proves nothing.
///
/// As [`loops_crossed`], with more work for each pair ([`TOUCHING`]), as an undecided one is searched to
/// the end.
///
/// # Errors
///
/// [`loops_crossed`]'s.
pub fn loops_touching(
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([EdgeId; 2], LoopTouch)>, CheckError> {
    let zone = body.resolution().zone().mm();
    pairs_met(body, face, TOUCHING, budget, stop, |pair, met, budget| {
        let how = match met {
            Met::Along => LoopTouch::Along,
            Met::Crossed => LoopTouch::Crossing,
            Met::Apart => return Ok(None),
            Met::Near(at) => {
                let mut foot = |e: &Bound<'_>, p: Point3| {
                    let Some(over) = Extent1d::new(e.lo, e.hi) else {
                        return Ok(None);
                    };
                    match e.curve.invert_within(p, Some(&over), budget, stop) {
                        Ok(i) => Ok(Some(i.foot().point)),
                        Err(CurveError::Stopped) => Err(CheckError::Cancelled),
                        Err(CurveError::Exhausted(e)) => {
                            Err(CheckError::Exhausted { limit: e.limit })
                        }
                        Err(_) => Ok(None),
                    }
                };
                let Some(p) = foot(pair.a, at)? else {
                    return Ok(None);
                };
                if !foot(pair.b, p)?.is_some_and(|q| p.distance(q) <= zone) {
                    return Ok(None);
                }
                LoopTouch::AtPoint
            }
        };
        Ok(Some(([pair.a.id, pair.b.id], how)))
    })
}

/// How a pair of edges came out of its search ([`pairs_met`]).
enum Met {
    Along,
    Crossed,
    /// Undecided, with the place.
    Near(Point3),
    Apart,
}

/// What `told` first answers of the pairs of edges of `face` with no vertex in common, each searched on
/// `share` units at most ([`loops_crossed`]).
fn pairs_met<T>(
    body: &Brep,
    face: Face<'_>,
    share_of: u64,
    budget: &mut Budget,
    stop: &Stop,
    mut told: impl FnMut(&Pair<'_, '_>, Met, &mut Budget) -> Result<Option<T>, CheckError>,
) -> Result<Option<T>, CheckError> {
    let step = |budget: &mut Budget, work: u64| {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        (budget.charge(work)).map_err(|e| CheckError::Exhausted { limit: e.limit })
    };
    for _ in face.uses() {
        step(budget, 1)?;
    }
    let mut read = Read::new();
    let Ok(edges) = bounds(body, face, &mut read, &mut unpaid)? else {
        return Ok(None);
    };
    // in the order they come to along x, so that an edge is met only by those that begin before it ends
    let mut order: Vec<&Bound<'_>> = edges.iter().collect();
    order.retain(|b| !(body.edge(b.id)).is_some_and(|e| chart_seam(e, face)));
    order.sort_by(|a, b| a.bx.x.lo.total_cmp(&b.bx.x.lo).then(a.id.cmp(&b.id)));
    let widest = order.iter().map(|b| b.reach).fold(0., f64::max);
    for (i, &one) in order.iter().enumerate() {
        let past = round_up(one.bx.x.hi + round_up(one.reach + widest));
        for &other in order.iter().skip(i + 1) {
            step(budget, 1)?;
            if other.bx.x.lo > past {
                break;
            }
            let (a, b) = if one.id < other.id {
                (one, other)
            } else {
                (other, one)
            };
            let allowed = round_up(a.reach + b.reach);
            if a.ends.iter().any(|v| b.ends.contains(v))
                || gap(&a.bx, &b.bx) > allowed
                || nested(a.curve, b.curve)
            {
                continue;
            }
            let pair = Pair {
                surface: face.surface(),
                edges: &edges,
                a,
                b,
                joint: [[false; 2]; 2],
                allowed,
                same: a.reach.max(b.reach),
                end: allowed,
                slack: Some(round_up(a.stated + b.stated)),
            };
            let mut share = Budget::new(share_of.min(budget.remaining()));
            let met = match pair.overlap(&mut share, stop) {
                Ok(Lies::Along(run)) if run.joints => Met::Apart,
                Ok(Lies::Along(_)) => Met::Along,
                // only now: two edges may lie along each other in planes a hair apart
                Ok(Lies::Off) if planes_part(a.curve, b.curve) => Met::Apart,
                Ok(_) => match pair.search(&(a.whole(), b.whole()), &mut share) {
                    (crossings, _) if !crossings.is_empty() => Met::Crossed,
                    (_, Some((near, _))) => Met::Near(near),
                    (_, None) => Met::Apart,
                },
                Err(CheckError::Cancelled) => return Err(CheckError::Cancelled),
                Err(_) => Met::Apart,
            };
            // a share cut short by the caller's own limit ends here
            step(budget, share.used())?;
            if let Some(said) = told(&pair, met, budget)? {
                return Ok(Some(said));
            }
        }
    }
    Ok(None)
}

/// The part of [`loops_cross`](crate::loops_cross) that `face` has a hand in: its own edges against each other,
/// and on each face beside it the edges the two share against all that face's. For a caller that knows which face
/// it left thin; what stands elsewhere on the body is not read, and not told.
///
/// Every use and every pair met on the way takes a unit of `budget` and polls `stop`, one whose boxes lie
/// apart too, so a face of many edges beside this one is paid for before it is read. So are an edge's knots and
/// spans inside its trim, a unit a block. A pair searched takes its search as well, an equal share of what is
/// left at most.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `stop` is set. [`CheckError::Exhausted`] when `budget` runs out, and also when no
/// finding is made and a pair's share ran out: an empty list always means that every pair was read to its end.
pub fn loops_cross_beside(
    body: &Brep,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Finding>, Vec<Undecided>), CheckError> {
    let step = |budget: &mut Budget, work: u64| {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        (budget.charge(work)).map_err(|e| CheckError::Exhausted { limit: e.limit })
    };
    let (mut own, mut faces) = (BTreeSet::new(), BTreeSet::from([face.id()]));
    for u in face.uses() {
        step(budget, 1)?;
        own.insert(u.edge().id());
        for fin in u.edge().fins() {
            step(budget, 1)?;
            faces.insert(fin.face);
        }
    }
    let (mut read, mut out) = (Read::new(), Found::default());
    let n = faces.len();
    for (k, f) in faces.into_iter().filter_map(|f| body.face(f)).enumerate() {
        for _ in f.uses() {
            step(budget, 1)?;
        }
        let edges = match bounds(body, f, &mut read, &mut |_| step(budget, 1))? {
            Ok(edges) => edges,
            Err(edge) => {
                out.undecided.push(Undecided::NotFinite {
                    edge,
                    face: Some(f.id()),
                });
                continue;
            }
        };
        let mut near = Vec::new();
        for (i, a) in edges
            .iter()
            .enumerate()
            .filter(|(_, a)| own.contains(&a.id))
        {
            for (j, b) in edges.iter().enumerate() {
                step(budget, 1)?;
                let asked = match i.cmp(&j) {
                    std::cmp::Ordering::Equal => matches!(a.curve, Curve::Nurbs(_)),
                    // two shared edges are one pair
                    std::cmp::Ordering::Greater if own.contains(&b.id) => false,
                    _ => gap(&a.bx, &b.bx) <= round_up(a.reach + b.reach),
                };
                if asked {
                    near.push((i.min(j), i.max(j)));
                }
            }
        }
        near.sort_unstable();
        // The searches read second derivatives, of these edges alone.
        for e in near.iter().flat_map(|&(i, j)| [i, j]) {
            if let Some(e) = edges.get(e) {
                e.spans.index(true, &mut |_| step(budget, 1))?;
            }
        }
        let share = budget.remaining() / (n - k).max(1) as u64;
        let mut sub = Budget::new(share);
        each_pair(body, f, &edges, near, &mut sub, stop, &mut out)?;
        step(budget, sub.used().min(share))?;
    }
    if out.list.is_empty() && (out.short || out.undecided.iter().any(Undecided::ran_short)) {
        return Err(CheckError::Exhausted {
            limit: budget.limit(),
        });
    }
    Ok((out.list, out.undecided))
}

/// The parameters on `other` of a run's two ends, where one is the vertex a closed `other` starts and
/// ends at: of its two parameters there, the one the run goes to along `other` (row `PF11409`: a
/// round's whole ring that touches a side at its own vertex). Told at the run's other end, which is
/// one place of `other` alone, by which way the run leaves it: the run is proved along `other` all the
/// way, and that vertex is where it ends. As given where the two directions there are not within 60
/// degrees of one line, or that end is by the vertex too.
fn abreast(
    on: &Bound<'_>,
    other: &Bound<'_>,
    [lo, hi]: [f64; 2],
    [from, to]: [f64; 2],
    shared: [bool; 2],
) -> [f64; 2] {
    let told = [from, to];
    if other.ends[0] != other.ends[1] || shared[0] == shared[1] {
        return told;
    }
    let (side, at, onto) = if shared[0] {
        (1, hi, to)
    } else {
        (0, lo, from)
    };
    if !(other.lo < onto && onto < other.hi) {
        return told;
    }
    let (run, along) = (on.heading(at, side, false), other.heading(onto, 0, false));
    let (dot, least) = (run.dot(along), Ivl::from(0.5) * run.norm() * along.norm());
    let end = if dot.lo > least.hi {
        other.hi
    } else if dot.hi < -least.hi {
        other.lo
    } else {
        return told;
    };
    if shared[0] { [end, to] } else { [from, end] }
}

/// Whether two circles do not meet: the points of the second are between `r2 - d` and `r2 + d`
/// from the first's centre, `d` the centres' distance, and the first's all at `r1`. The rims of a
/// ring 2e-5 wide at a radius of 12200 (PF7887) are parted so at once, and by no number of
/// boxes this search takes.
fn nested(a: &Curve, b: &Curve) -> bool {
    let (Curve::Circle(a), Curve::Circle(b)) = (a, b) else {
        return false;
    };
    let apart = (a.radius().mm() - b.radius().mm()).abs();
    apart > a.frame().origin().distance(b.frame().origin()) + written(a, b)
}

/// The farthest parameter [`crosses_no_deeper`] takes an arc's whole turns off at: the rounding of that is
/// some ulps of the parameter, 1e-12 here, far below the 1e-9 the arc is asked wider by.
const FAR_OUT: f64 = 1e3;

/// Whether the arc `a` stays, on one side at least, within `allowed` of the whole circle `b` in its plane, so
/// that no crossing of the two is deeper than that (the module's **Clear**). How far a point of
/// `a` stands outside `b` runs one way between the two places where the centres' line meets `a`'s circle,
/// so it is widest at one of those or at an end. Two rims that part by the resolution over a quarter turn
/// of 1500 mm (PF12533) are told so at once, and by no number of boxes this search takes. Not asked of an
/// arc more than [`FAR_OUT`] along its parameter.
// perf: one closed form per pair of circles not nested nor in planes apart, two arcs' ends each.
fn crosses_no_deeper((a, [lo, hi]): (&Curve, [f64; 2]), b: &Curve, allowed: f64) -> bool {
    let (Curve::Circle(ca), Curve::Circle(cb)) = (a, b) else {
        return false;
    };
    // Written so that a NaN declines.
    if !(lo.abs() <= FAR_OUT && hi.abs() <= FAR_OUT) {
        return false;
    }
    let (fa, fb) = (ca.frame(), cb.frame());
    let (ra, rb) = (ca.radius().mm(), cb.radius().mm());
    let (z, d) = (fa.z().as_vec(), fa.origin() - fb.origin());
    // What the reading in one plane leaves out: the rounding, the planes' offset and their lean.
    let lean = z.cross(fb.z().as_vec()).length() + 8.0 * f64::EPSILON;
    let slack = 4.0 * written(ca, cb) + d.dot(z).abs() + 2.0 * lean * (ra + rb);
    let past = |arm: Vec3| {
        let rise = d.dot(d) + 2.0 * d.dot(arm);
        rise / ((d + arm).length() + ra) + (ra - rb)
    };
    let [from, to] = [lo, hi].map(|t| past(a.point(t) - fa.origin()));
    let (mut least, mut most) = (from.min(to), from.max(to));
    let out = fmath::atan2(
        ca.sense().sign() * d.dot(fa.y().as_vec()),
        d.dot(fa.x().as_vec()),
    );
    let turn = 2.0 * core::f64::consts::PI;
    // Asked a hair wider than the arc: one place too many only leaves the pair to the search.
    let holds = |at: f64| at + turn * ((lo - 1e-9 - at) / turn).ceil() <= hi + 1e-9;
    if holds(out) {
        most = most.max(d.length() + (ra - rb));
    }
    if holds(out + core::f64::consts::PI) {
        least = least.min((ra - d.length()).abs() - rb);
    }
    most + slack <= allowed || least - slack >= -allowed
}

/// How far a point of either circle may be from where its centre's coordinates and radius put it:
/// some ulps of them.
fn written(a: &Circle, b: &Circle) -> f64 {
    let far = [a, b]
        .map(|c| c.frame().origin())
        .map(|c| c.x.abs().max(c.y.abs()).max(c.z.abs()));
    16.0 * f64::EPSILON * (far[0].max(far[1]) + a.radius().mm().max(b.radius().mm()))
}

/// Whether a plane across the axis of either of two circles has the whole of one on each side, clear by more
/// than they are [`written`] to: they do not cross. Close parallels seen obliquely overlap in every
/// coordinate box (#825). They may still lie along each other, which [`Pair::overlap`] tells and is asked first.
fn planes_part(a: &Curve, b: &Curve) -> bool {
    let (Curve::Circle(a), Curve::Circle(b)) = (a, b) else {
        return false;
    };
    let slack = written(a, b);
    let centres = b.frame().origin().map(Ivl::from) - a.frame().origin().map(Ivl::from);
    let wave = Ivl::new(-1.0, 1.0);
    let apart = |n: Vec3| {
        // both radial terms, even of the circle whose axis it is: a stored frame need not be exactly square
        let span = |c: &Circle| {
            let f = c.frame();
            let x = along(n, f.x().as_vec().map(Ivl::from));
            let y = along(n, f.y().as_vec().map(Ivl::from));
            (wave * x + wave * y).times_point(c.radius().mm())
        };
        let gap = along(n, centres) + span(b) - span(a);
        gap.is_finite() && (gap.lo > slack || gap.hi < -slack)
    };
    apart(*a.frame().z()) || apart(*b.frame().z())
}

fn starved(f: Face<'_>, a: &Bound<'_>, b: &Bound<'_>, allowed: Length) -> Undecided {
    Undecided::LoopsCross {
        face: f.id(),
        a: a.id,
        b: b.id,
        near: a.curve.point(a.lo),
        allowed,
        why: Why::Exhausted,
    }
}

/// The parameter ranges of the two edges one crossing was told over.
type Over = [(f64, f64); 2];

/// Two arms from a vertex the edges share that [`Pair::departs`] proved a tangent departure:
/// the first edge's parameter range and the second's.
type Departed = ([f64; 2], [f64; 2]);

/// The crossings of a pair, and where and why it is undecided.
type Told = (Vec<(Point3, Bracket)>, Option<(Point3, Why)>);

fn report(f: Face<'_>, pair: &Pair<'_, '_>, told: Told, out: &mut Found) {
    let (found, open) = told;
    let (face, a, b) = (f.id(), pair.a.id, pair.b.id);
    let allowed = Length::from_mm(pair.allowed);
    out.list.extend(
        found
            .into_iter()
            .map(|(witness, depth)| Finding::LoopsCross {
                face,
                a,
                b,
                witness,
                depth,
                allowed,
            }),
    );
    if let Some((near, why)) = open {
        out.undecided.push(Undecided::LoopsCross {
            face,
            a,
            b,
            near,
            allowed,
            why,
        });
    }
}

/// A NURBS edge against itself: cut until each piece moves one way along an axis (and so
/// does not cross itself), each cut's two sides searched as two edges that share the cut.
fn own(
    body: &Brep,
    f: Face<'_>,
    e: &Bound<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let allowed = 2.0 * e.reach;
    let mm = Length::from_mm(allowed);
    let [v0, v1] = e.ends;
    let wide = body
        .vertex(v0)
        .map_or(0.0, |v| reach(v.accuracy(), body.resolution()));
    let mut all: Told = (Vec::new(), None);
    let mut stack = vec![e.whole()];
    while let Some(p) = stack.pop() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        if clear(p.d.x) || clear(p.d.y) || clear(p.d.z) || side(&p.p) <= allowed {
            continue;
        }
        let stopped = if p.cuts >= CUTS {
            Some(Why::Ceiling)
        } else {
            budget.charge(2).is_err().then_some(Why::Exhausted)
        };
        if let Some(why) = stopped {
            all.1 = all.1.or_else(|| Some((e.curve.point(p.lo), why)));
            break;
        }
        let [mut l, mut r] = e.halves(&p);
        stack.extend([r, l]);
        // The two sides as two edges with the cut a vertex of both, and the whole of a
        // closed edge its own vertex.
        let closed = v0 == v1 && p.cuts == 0;
        (l.ends, r.ends) = ([true; 2], [true; 2]);
        let part = |q: &Piece| Bound {
            lo: q.lo,
            hi: q.hi,
            bx: q.p,
            ..e.clone()
        };
        let (a, b) = (part(&l), part(&r));
        let pair = Pair {
            surface: f.surface(),
            edges: &[],
            a: &a,
            b: &b,
            joint: [[false, closed], [true, false]],
            allowed,
            same: e.reach,
            end: if closed {
                2.0 * wide + allowed
            } else {
                allowed
            },
            slack: None,
        };
        if attempt(budget, |budget| halves::clear(&pair, l, r, budget)) {
            continue;
        }
        let (found, open) = pair.search(&(l, r), budget);
        all.0.extend(found);
        all.1 = all.1.or(open);
    }
    let (found, open) = all;
    out.list.extend(
        found
            .into_iter()
            .map(|(witness, depth)| Finding::LoopsCross {
                face: f.id(),
                a: e.id,
                b: e.id,
                witness,
                depth,
                allowed: mm,
            }),
    );
    out.undecided
        .extend(open.map(|(near, why)| Undecided::LoopsCross {
            face: f.id(),
            a: e.id,
            b: e.id,
            near,
            allowed: mm,
            why,
        }));
    Ok(())
}

#[cfg(test)]
mod tests;
