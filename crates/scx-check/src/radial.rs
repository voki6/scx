// Written for solidcorex. Apache-2.0.
//! Radial order along the whole edge (research 74 §3.3, task `CF2c`).
//!
//! `Draft::finish` reads the order of an edge's fins at one parameter (the middle, then a
//! quarter either side while undecided), and the pin reads it at `0.456` of every edge
//! (74 §3.4). Both pass a body whose faces leave an edge in the right order at the middle
//! and swap past each other further along. This pass certifies the order over the whole
//! interval.
//!
//! **The leaving directions.** At a parameter `s` each fin's face leaves the edge in
//! `p = sense (N x T)`, with `N = S_u x S_v` the face's normal at its use's pcurve and `T`
//! the curve's derivative. Consecutive fins in the edge's order (every pair round the edge
//! when it has three or more fins, the one pair when it has two) part by the angle `theta`
//! from `p_a` to `p_b` counter-clockwise about `T`, with `S = (p_a x p_b) . T` its sine and
//! `C = p_a . p_b` its cosine, each times `|p_a| |p_b| |T|`.
//!
//! **The certificate.** Over a piece `[a, b]` of the interval the pass encloses `T`
//! ([`Curve::enclose_jet_over`]), each use's uv ([`Curve2::enclose_over`]) and the normal
//! over that box ([`Surface::normal_less_travel_over`]; an offset's direction from its base's,
//! [`Surface::normal_direction_over`]), and so `S` and `C`. A pair keeps its order over
//! the piece when its angle stays out of `[-w, w]` (mod a turn), `w` the pair's spread:
//! `C < 0` (the angle is past a quarter turn either way), or `S > m`, or `S < -m`, with
//! `m = w |p_a| |p_b| |T|` (`sin w <= w`). A piece that does not pass is halved. With every
//! pair's angle continuous and never crossing zero, the gaps keep the sum they have at the
//! middle, so the fins turn once about the edge everywhere and each sector keeps its side.
//!
//! **The spread** `w` of a pair is the sum of its fins': `2 k rho + TIED / 2`, with `k`
//! the surface's largest curvature at the middle and `rho` the edge's reach (a lift within
//! `rho` of the edge turns its normal by about `k rho`; finish's radial check spreads by
//! `k rho` and rounding). The curvature is read at the middle, as finish reads it: a
//! surface whose curvature grows along the edge is bounded there only.
//!
//! **A swap is proved, not guessed.** A failing piece over which `C > 0` (the angle within
//! a quarter turn of zero) and whose ends have `S` past `m` with opposite signs has the
//! pair's angle cross zero inside it: the faces pass through each other there. The bracket
//! is then narrowed by halving between the two signs.
//!
//! **Two fins** have one order however their angle moves: they swap only where it passes
//! zero. So a two-fin pair over a piece where its angle is inside its spread is kept when
//! `S` is certified nonzero there with its sign at the middle (PF2846, `Edgewise::parted`);
//! how near the faces come is the contact classifier's, as for a pair tied at the middle.
//!
//! **The centred form** (PF2785). A piece whose boxes do not show a pair is read again by
//! the mean value theorem, `S(c) + dS/ds [a - c, b - c]` (`c` its middle, the slope as the
//! tie stretches enclose it), before it is halved ([`Edgewise::centred`]). The boxes' width
//! grows with how fast the leavings turn about the edge, which cancels in `S`; the centred
//! form's with how fast `S` changes. Two faces leaving a weld's circle a thousandth of a
//! radian apart, their leavings turning a whole turn round it, needed more than
//! [`MAX_PIECES`] boxes and take 50 to 1,400 pieces this way (240 random frames, PF2785).
//!
//! **Excused and undecided.** A piece at an end of the interval that cannot be halved
//! further, where some fin's normal box at the end holds the zero vector (a cone's apex, a
//! sphere's pole: the surface is degenerate there and the order is the limit's), is
//! excused. Any other piece that cannot be halved is [`Why::Precision`]; a share of the
//! budget spent is [`Why::Exhausted`], and [`MAX_PIECES`] is [`Why::Ceiling`]; a use without a pcurve or a curve
//! with no tangent at the middle is [`Why::Enclosure`].
//!
//! **Kinks.** A NURBS curve is only `C^0` across a knot of multiplicity at least its degree:
//! its derivative jumps there, so a piece holding such a knot encloses both sides' `T` and
//! never narrows, however small (FIX-main, 11-30: a cubic edge with a short middle span was
//! [`Why::Precision`] at its knot). The interval is cut at those knots first and each run
//! certified alone (a piece ending at a knot reads its own span's derivative). At a cut the
//! angle may jump without passing zero inside a run; a jump between two one-sided angles
//! both within a quarter turn of zero (`C > 0`) and with opposite certified signs is the
//! faces passing through each other at the kink, a proved swap there, as inside a piece.
//!
//! **A stationary piece** (the curve's derivative box no longer than [`SMALL`] of the edge's
//! mean speed, its chord over its interval) is excused as a degenerate normal is: the edge
//! does not move over it, so its leaving directions `N x T` order nothing there (an empty
//! span, all its control points one point, is such a piece).
//!
//! **A piece whose normal cannot be enclosed** is halved too (CF2h): an exact pcurve on a
//! chart has no finite uv box where the piece's 3-D box holds the chart's axis, as a whole
//! turn of a circle on a cylinder does, and the halves (or their halves) do not. The halving
//! on such a failure goes at most [`MAX_MISSES`] levels deep along any one line of pieces,
//! so a normal that is never enclosable (a curve through the surface's pole, say) is still
//! [`Why::Enclosure`] after about `2 * MAX_MISSES` more enclosures, not a search to the floor.
//! Two fins whose faces leave in one direction at the middle (within their spread) are
//! [`Why::Tangent`] when the edge has three or more fins; a two-fin edge folded that way is
//! the contact classifier's (`CF3`, [`Undecided::FacesTangent`]), not this pass's.

use core::f64::consts::TAU;

use scx_brep::{Brep, Edge, EdgeShape, Fin, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Definition, Surface, one_period};

use scx_brep::radial_tie::Lens;
use scx_num::cert::{Basis, BoundSite, Owed, Proofs};

use crate::Scope;
use crate::TIED;
use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, reach_mm};

mod across;
mod ball;
mod chain;
mod coaxial;
mod coil;
mod crossbar;
mod direction;
mod ident;
#[cfg(test)]
mod kinked;
mod rail;
mod sections;
mod sector;
mod sides;

/// The most pieces each run of one edge's certificate (the stretch between two kinks or
/// bends, [`bends`]) is cut into, in all over the edge; past it the edge is
/// [`Why::Ceiling`]. Per run, so a coil's edge of hundreds of turns, cut every half turn of
/// its tangent, gets the pieces a short one gets for each half turn (row PF3298).
pub(crate) const MAX_PIECES: usize = 4096;

/// The narrowest piece, relative to the interval: past it a piece is not halved.
const FLOOR: f64 = 1.0 / (1u64 << 40) as f64;

/// How small, relative to the normal at the middle, a fin's normal over a piece may be
/// and still count as degenerate there (a pole or apex the edge passes or stops beside).
const SMALL: f64 = 1.0 / (1u64 << 16) as f64;

/// The most halvings, along one line of pieces, made because a piece's normal could not be
/// enclosed (its interval is then `1 / 2^MAX_MISSES` of its run's: the stretch between two
/// kinks or bends, [`bends`]); past it the edge is [`Why::Enclosure`].
const MAX_MISSES: u8 = 6;

/// The most a run's tangent turns, by its certified bound ([`bends`]): half a turn, what an
/// edge of a screw's half-turn face turned when the halvings were set (`PF1727`).
const RUN_TURN: f64 = core::f64::consts::PI;

/// The most halvings of the run from an end tried for a tied pair's stretch
/// ([`Edgewise::tie_stretch`]), as [`FLOOR`] bounds a piece.
const TIE_HALVINGS: usize = 40;

/// The most halvings a proved swap's bracket is narrowed by.
pub(crate) const NARROW: usize = 48;

/// One fin's geometry along the edge.
struct Leg<'a> {
    fin: Fin,
    surface: &'a Surface,
    pc: &'a Curve2,
    sense: Ivl,
    /// The fin's spread (see the module doc).
    spread: f64,
    /// Its face's bend toward the counter-clockwise side past its leaving direction at the
    /// middle, and its largest principal curvature there, as the lens rule reads them
    /// ([`scx_brep::radial_tie`]); not finite along a stalled side.
    leave: scx_brep::radial_tie::Leave,
    /// Whether the use runs along a stalled side of its surface, whose normal is read as
    /// the limit across it ([`leg_normal`]).
    stalled: bool,
    /// The use's reach: how far its pcurve's image may lie from the edge's curve at the same
    /// parameter (the gaps pass proves it within that, [`crate::gaps`]).
    lift: f64,
}

/// An edge set up for the certificate: its curve, interval, fins and their middle angles.
pub(crate) struct Edgewise<'a> {
    curve: &'a Curve,
    lo: f64,
    hi: f64,
    legs: Vec<Leg<'a>>,
    /// The consecutive pairs, each with its angle at the middle and its spread.
    pairs: Vec<Pair>,
    /// The curve's `C^0` knots strictly inside the interval, in order (see the module doc).
    kinks: Vec<f64>,
    /// Where the runs between kinks are cut so each turns at most [`RUN_TURN`] ([`bends`]).
    bends: Vec<f64>,
    /// The edge's mean speed, its chord over its interval (`0` for a closed edge).
    speed: f64,
    /// The edge's reach (see the module doc).
    reach: f64,
}

/// Two consecutive fins and how they part at the middle.
#[derive(Clone, Copy)]
pub(crate) struct Pair {
    a: usize,
    b: usize,
    /// The angle from `a`'s leaving direction to `b`'s at the middle, in `(-pi, pi]`.
    pub(crate) theta: f64,
    /// The pair's spread.
    pub(crate) spread: f64,
}

impl Pair {
    /// Whether the faces leave in one direction at the middle, within the spread.
    pub(crate) fn tied(self) -> bool {
        self.theta.abs() <= self.spread
    }
}

/// What the certificate says of an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Verdict {
    /// Every pair asked keeps its order over the whole interval (excused ends aside).
    Kept,
    /// The pair's angle crosses zero inside `at`.
    Swapped {
        /// The pair's fins.
        fins: [Fin; 2],
        /// The bracket on the parameter.
        at: Ivl,
    },
    /// Not decided over `at`.
    Open {
        /// The piece left.
        at: Ivl,
        /// Why.
        why: Why,
    },
}

impl<'a> Edgewise<'a> {
    /// Sets up `edge` (a curve edge with at least two fins); `zone` is the body's
    /// resolution. `None` when a use has no pcurve or the middle has no tangent or normal.
    pub(crate) fn new(edge: Edge<'a>, zone: f64) -> Option<Self> {
        Self::with_turns(edge, zone, &Turns::default())
    }
    fn with_turns(edge: Edge<'a>, zone: f64, turns: &Turns<'_>) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (lo, hi) = (interval.min(), interval.max());
        let s = 0.5 * (lo + hi);
        let tan = curve.tangent_dir(s, Approach::Above)?.as_vec();
        let rho = reach_mm(edge.accuracy(), zone);
        let mut legs = Vec::with_capacity(edge.fins().len());
        let mut dirs = Vec::with_capacity(edge.fins().len());
        for (fin, u) in edge.fins().zip(edge.uses()) {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                return None;
            };
            let surface = u.face().surface();
            let uv = pc.point(s);
            let sense = u.sense().sign();
            // A use along a stalled side (PF3223, `scx_surface::Stall`): its exact limit
            // normal, read over pieces as `sigma (S_uu x S_v)` ([`leg_normal`]). Its
            // curvature is unbounded at the side, so its spread is the turn of its normal
            // within the reach ([`Surface::stalled_turn`]).
            let (n, stalled) = match surface.normal(uv, [Approach::Above; 2]) {
                Some(n) => (n, false),
                None => (surface.stalled_normal(uv)?, true),
            };
            let d = (n.as_vec().cross(tan) * sense).normalized()?.as_vec();
            let (spread, leave) = if stalled {
                let leave = scx_brep::radial_tie::Leave {
                    bend: f64::NAN,
                    kmax: f64::NAN,
                    quadric: None,
                };
                (surface.stalled_turn(uv, rho)? + 0.5 * TIED, leave)
            } else {
                let k = surface.normal_curvature(uv, [Approach::Above; 2], d)?;
                let leave = scx_brep::radial_tie::Leave {
                    bend: k.along * sense,
                    kmax: k.largest,
                    quadric: surface.quadric_tan(),
                };
                (2.0 * k.largest * rho + 0.5 * TIED, leave)
            };
            dirs.push(d);
            legs.push(Leg {
                fin,
                surface,
                pc,
                sense: Ivl::from(sense),
                spread,
                leave,
                stalled,
                lift: reach_mm(u.bound(), zone),
            });
        }
        let n = legs.len();
        let count = if n == 2 { 1 } else { n };
        let mut pairs = Vec::with_capacity(count);
        for a in 0..count {
            let b = (a + 1) % n;
            let (da, db) = (*dirs.get(a)?, *dirs.get(b)?);
            pairs.push(Pair {
                a,
                b,
                theta: fmath::atan2(da.cross(db).dot(tan), da.dot(db)),
                spread: legs.get(a)?.spread + legs.get(b)?.spread,
            });
        }
        let kinks = kinks(curve, lo, hi);
        let bends = match curve {
            Curve::Nurbs(n) => from_prefix(n, lo, hi, turns.get(n)),
            _ => bends(curve, lo, hi),
        };
        let speed = (curve.point(hi) - curve.point(lo)).length() / (hi - lo);
        Some(Self {
            curve,
            lo,
            hi,
            legs,
            pairs,
            kinks,
            bends,
            speed,
            reach: rho,
        })
    }

    /// A pair's angle read by bend where its faces leave further apart than its spread but,
    /// their bends ordering them against their directions, part by no more than the reach
    /// between their two crossings (a lens under the reach, [`scx_brep::radial_tie`],
    /// PF3410): the build's and the finish's rule. Its sign is the bends' order (the one
    /// bending further counter-clockwise lies past), its size the directions'. `None` for
    /// any other pair. Such a pair's order is the bends', not certified along the edge, and the
    /// caller records what the lens owes.
    // perf: one closed form per untied pair with more than two fins.
    pub(crate) fn lens_theta(&self, p: &Pair) -> Option<(f64, Lens)> {
        if p.tied() || self.pairs.len() < 2 {
            return None;
        }
        let (la, lb) = (self.legs.get(p.a)?, self.legs.get(p.b)?);
        let by_bend = (lb.leave.bend - la.leave.bend).signum();
        if by_bend == p.theta.signum() {
            return None;
        }
        let lens = scx_brep::radial_tie::lens_tied(
            p.theta.abs() + p.spread,
            [la.leave, lb.leave],
            self.reach,
        )?;
        Some((by_bend * p.theta.abs(), lens))
    }

    /// An untied pair's angle: a lens's where it is one ([`Edgewise::lens_theta`]), else as its
    /// directions show it.
    fn untied_theta(&self, p: &Pair) -> f64 {
        self.lens_theta(p).map_or(p.theta, |(theta, _)| theta)
    }

    /// The proof owed by the pairs [`Edgewise::lens_theta`] orders, where one rests on an estimate.
    pub(crate) fn lens_owed(&self) -> Option<Owed> {
        self.pairs
            .iter()
            .find_map(|p| self.lens_theta(p).and_then(|(_, lens)| lens.owed()))
    }

    /// The proof owed by the pairs within their spread among three or more fins, taken in the order
    /// of their bends ([`scx_brep::radial_tie::spread_tied`], row PF6972): for a reader that does not
    /// certify them otherwise.
    // perf: one closed form a tied pair with more than two fins
    pub(crate) fn spread_owed(&self) -> Option<Owed> {
        if self.pairs.len() < 2 {
            return None;
        }
        self.pairs.iter().filter(|p| p.tied()).find_map(|p| {
            let pair = [self.legs.get(p.a)?.leave, self.legs.get(p.b)?.leave];
            scx_brep::radial_tie::spread_tied(p.theta.abs() + p.spread, pair, self.reach).owed()
        })
    }

    /// Each consecutive pair's angle at `s`, read as the middle's are ([`Edgewise::new`]):
    /// from each face's leaving direction `sigma N x T` there. `None` where the curve has no
    /// tangent or a face no normal at `s`.
    pub(crate) fn thetas_at(&self, s: f64) -> Option<Vec<f64>> {
        let tan = self.curve.tangent_dir(s, Approach::Above)?.as_vec();
        let mut dirs = Vec::with_capacity(self.legs.len());
        for leg in &self.legs {
            let uv = leg.pc.point(s);
            let n = match leg.surface.normal(uv, [Approach::Above; 2]) {
                Some(n) => n,
                None => leg.surface.stalled_normal(uv)?,
            };
            dirs.push(
                (n.as_vec().cross(tan) * leg.sense.mid())
                    .normalized()?
                    .as_vec(),
            );
        }
        self.pairs
            .iter()
            .map(|p| {
                let (da, db) = (*dirs.get(p.a)?, *dirs.get(p.b)?);
                Some(fmath::atan2(da.cross(db).dot(tan), da.dot(db)))
            })
            .collect()
    }

    /// The parameter `at` of the way along the interval.
    pub(crate) fn along(&self, at: f64) -> f64 {
        self.lo + at * (self.hi - self.lo)
    }

    /// The fins of the pair at `k` of [`Edgewise::pairs`].
    pub(crate) fn fins(&self, k: usize) -> Option<[Fin; 2]> {
        let p = self.pairs.get(k)?;
        Some([self.legs.get(p.a)?.fin, self.legs.get(p.b)?.fin])
    }

    /// The consecutive pairs with their middle angles.
    pub(crate) fn pairs(&self) -> &[Pair] {
        &self.pairs
    }

    /// The whole interval.
    pub(crate) fn interval(&self) -> Ivl {
        Ivl::new(self.lo, self.hi)
    }

    // For a plane and a tensor surface on opposite sides of a
    // conic, test the determinant before introducing correlated
    // interval copies of T. With the two oriented normals A,B,
    // [(A x T) x (B x T)] . T = det(A,B,T) |T|^2. The spread test
    // needs at most spread |A| |B| |T|^3 on the right, so dividing
    // both sides by |T|^2 gives a sufficient first-jet condition.
    fn plane_angle(&self, pair: Pair, budget: &mut Budget) -> Option<()> {
        if self.legs.len() != 2
            || self.legs.iter().any(|l| l.stalled)
            || !self.kinks.is_empty()
            || !matches!(self.curve, Curve::Circle(_) | Curve::Ellipse(_))
        {
            return None;
        }
        let (a, b) = (self.legs.get(pair.a)?, self.legs.get(pair.b)?);
        let (plane, wall) = match (a.surface, b.surface) {
            (Surface::Plane(_), Surface::Nurbs(_)) => (a, b),
            (Surface::Nurbs(_), Surface::Plane(_)) => (b, a),
            _ => return None,
        };
        let Curve2::Nurbs(q) = wall.pc else {
            return None;
        };
        if q.weights().is_some()
            || q.domain().min() > self.lo
            || q.domain().max() < self.hi
            || q.points().len() <= q.degree() + 1
            || q.degree() > 16
        {
            return None;
        }
        let axis = plane
            .surface
            .normal_over(Extent2d::from_bounds(0., 0., 1., 1.)?)?;
        let limit = Ivl::from(pair.spread) * Ivl::from(length_hi(axis));
        let mut sign = 0;
        let mut chart = crate::gaps::compose::Chart::default();
        for j in q.degree()..q.points().len() {
            let (lo, hi) = (
                q.knots().get(j)?.max(self.lo),
                q.knots().get(j + 1)?.min(self.hi),
            );
            if hi <= lo {
                continue;
            }
            let controls = q.points().get(j - q.degree()..=j)?;

            let mut work = vec![(lo, hi, 0)];
            while let Some((a, b, depth)) = work.pop() {
                budget.charge(2).ok()?;
                let (x, y) = if depth == 0 {
                    {
                        let [x, y] = direction::uv_box(controls)?;
                        (x, y)
                    }
                } else {
                    let h = wall.pc.enclose_over(a, b);
                    (h.x, h.y)
                };
                let tangent = self.curve.enclose_jet_over(a, b).d[0];
                let check = |normal: Vec3<Ivl>| {
                    let det = axis.cross(normal).dot(tangent);
                    let m =
                        (limit * Ivl::from(length_hi(normal)) * Ivl::from(length_hi(tangent))).hi;
                    if !det.is_finite() || !m.is_finite() {
                        0
                    } else if det.lo > m {
                        1
                    } else if det.hi < -m {
                        -1
                    } else {
                        0
                    }
                };
                let mut s = chart.normal(wall.surface, x, y).map_or(0, check);
                if s == 0 {
                    s = wall
                        .surface
                        .normal_over(Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?)
                        .map_or(0, check);
                }
                if s == 0 {
                    let mid = (a + b) * 0.5;
                    if depth == 4 || !(mid > a && b > mid) {
                        return None;
                    }
                    work.push((mid, b, depth + 1));
                    work.push((a, mid, depth + 1));
                } else if sign == 0 || sign == s {
                    sign = s;
                } else {
                    return None;
                }
            }
        }
        (sign != 0).then_some(())
    }
    /// Test local hulls before the global subdivision. The same
    /// separation must hold on every active span. This uses precisely
    /// the factors and margin of `Leaves::test`, with the additional
    /// requirement that a single separating inequality hold globally.
    fn ordered_spans(&self, ask: &[usize], budget: &mut Budget) -> Option<()> {
        if self.legs.len() != 2 || !self.kinks.is_empty() {
            return None;
        }
        let [k] = ask else { return None };
        let pair = *self.pairs.get(*k)?;
        if sector::kept(self, pair, budget).is_some() {
            return Some(());
        }
        if self.end_row(pair, budget).is_some() {
            return Some(());
        }
        if self.plane_angle(pair, budget).is_some() {
            return Some(());
        }
        match self.curve {
            // Knot density alone says nothing about either normal. On
            // analytic and procedural charts the ordinary turning runs
            // can certify many spans at once, even on a long screw sweep.
            Curve::Nurbs(c)
                if self
                    .legs
                    .iter()
                    .any(|leg| matches!(leg.surface, Surface::Nurbs(_)))
                    && self.lo >= c.domain().min()
                    && self.hi <= c.domain().max()
                    && c.points().len() > c.degree() + 1 =>
            {
                let ends = c.knots().get(c.degree() + 1..=c.points().len())?;
                self.ordered_intervals(ask, pair, ends.iter().copied(), budget)
            }
            // A conic has no knots to guide subdivision. On a
            // multi-span chart its slope test can enclose second
            // derivatives over the whole surface. Try angular cells
            // first, using the same certified first-order test.
            // A seam of one surface uses the ordinary normal test.
            Curve::Circle(_) | Curve::Ellipse(_)
                if self.legs.get(pair.a)?.fin.face != self.legs.get(pair.b)?.fin.face
                    && self.legs.iter().any(|leg| {
                        use scx_nurbs_surface::ParamAxis::{U, V};
                        matches!(leg.surface, Surface::Nurbs(n)
                    if n.points().nrows() > 2*(n.degree(U)+1)
                    || n.points().ncols() > 2*(n.degree(V)+1))
                    }) =>
            {
                let cells = ((self.hi - self.lo).abs() * 16. / std::f64::consts::PI)
                    .ceil()
                    .clamp(2., 64.) as usize;
                let ends = (1..=cells).map(|i| {
                    if i == cells {
                        self.hi
                    } else {
                        self.along(i as f64 / cells as f64)
                    }
                });
                self.ordered_intervals(ask, pair, ends, budget)
            }
            _ => None,
        }
    }

    // A line or conic arc can run along a rational end row.
    // The projected dot product is linear in that row's normal
    // numerator. Negative everywhere implies opposed departures.
    fn end_row(&self, pair: Pair, budget: &mut Budget) -> Option<()> {
        use scx_nurbs_surface::{
            Boundary::{UMax, UMin, VMax, VMin},
            ParamAxis::{U, V},
        };
        if !matches!(
            self.curve,
            Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)
        ) {
            return None;
        }
        let [a, b] = [self.legs.get(pair.a)?, self.legs.get(pair.b)?];
        let (leg, other) = if matches!(a.surface, Surface::Nurbs(_)) {
            (a, b)
        } else {
            (b, a)
        };
        let (Surface::Nurbs(n), Curve2::Nurbs(pc)) = (leg.surface, leg.pc) else {
            return None;
        };
        if leg.stalled
            || other.stalled
            || leg.fin.face == other.fin.face
            || !matches!(
                other.surface,
                Surface::Torus(_) | Surface::Cylinder(_) | Surface::Plane(_)
            )
            || pc.weights().is_some()
            || !pc.knot_vector().is_clamped()
            || pc.degree() == 0
            || pc.domain().min() > self.lo
            || pc.domain().max() < self.hi
            || !((n.degree(V) == 2 && n.points().ncols() == 3)
                || (n.degree(U) == 2 && n.points().nrows() == 3))
        {
            return None;
        }
        let rect = n.domain();
        budget
            .charge((pc.points().len() as u64).saturating_add(2))
            .ok()?;
        let (mut x0, mut x1, mut y0, mut y1) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for &[x, y] in pc.points() {
            x0 = x0.min(x);
            x1 = x1.max(x);
            y0 = y0.min(y);
            y1 = y1.max(y);
        }
        let (side, lo, hi) = if y0 == y1 && x0 < x1 {
            (
                if y0 == rect.y_min() {
                    VMin
                } else if y0 == rect.y_max() {
                    VMax
                } else {
                    return None;
                },
                x0,
                x1,
            )
        } else if x0 == x1 && y0 < y1 {
            (
                if x0 == rect.x_min() {
                    UMin
                } else if x0 == rect.x_max() {
                    UMax
                } else {
                    return None;
                },
                y0,
                y1,
            )
        } else {
            return None;
        };
        let t = self.curve.enclose_jet_over(self.lo, self.hi).d[0];
        let b = leg_normal(other, self.lo, self.hi)?.vec().cross(t) * other.sense;
        let meets = |p: Vec3<Ivl>| {
            let d = b.dot(p.cross(t) * leg.sense);
            d.is_finite() && d.hi < 0.
        };
        // A clamped, positive-degree polynomial pcurve has
        // positive total basis weight off its first (last) pole
        // at every interior parameter. A unique minimum on an
        // end pole thus excludes the stationary corner along the
        // whole open trim, also for the reverse parameterization.
        let axis = match side {
            VMax | VMin => 0,
            UMax | UMin => 1,
        };
        let open = pc
            .points()
            .iter()
            .skip(1)
            .all(|p| p.get(axis).is_some_and(|&x| x > lo))
            || pc
                .points()
                .iter()
                .rev()
                .skip(1)
                .all(|p| p.get(axis).is_some_and(|&x| x > lo));
        crate::fold::boundary_normals(open, n, side, lo, hi, meets, budget)
    }
    fn ordered_intervals(
        &self,
        ask: &[usize],
        pair: Pair,
        ends: impl Iterator<Item = f64>,
        budget: &mut Budget,
    ) -> Option<()> {
        let mut a = self.lo;
        let sides = across::Sides::select(self, pair);
        let (mut opposed, mut left, mut right) = (true, true, true);
        for t in ends {
            let b = self.hi.min(t);
            if b <= a {
                continue;
            }
            let (s, c, m) = if budget.remaining() >= 2
                && let Some(values) = sides
                    .as_ref()
                    .and_then(|side| side.parts(self, pair, a, b))
                    .filter(|&(s, c, m)| {
                        s.is_finite()
                            && c.is_finite()
                            && m.is_finite()
                            && (opposed && c.hi < 0. || left && s.lo > m || right && s.hi < -m)
                    }) {
                budget.charge(2).ok()?;
                values
            } else {
                let at = self.enclose(a, b, ask, budget).ok()?;
                at.parts(*at.p.get(pair.a)?, *at.p.get(pair.b)?, pair.spread)
            };
            if !(s.is_finite() && c.is_finite() && m.is_finite()) {
                return None;
            }
            opposed &= c.hi < 0.;
            left &= s.lo > m;
            right &= s.hi < -m;
            if !(opposed || left || right) {
                return None;
            }
            if b == self.hi {
                return Some(());
            }
            a = b;
        }
        None
    }
    /// The certificate over the whole interval for the pairs `ask` (indices into
    /// [`Edgewise::pairs`]), one unit of `budget` per fin enclosure, read or not; pieces in
    /// order from the start, so the answer is the same on every run. A set `stop` ends it at
    /// the next piece as a spent budget does, for the caller to tell from it.
    pub(crate) fn certify(&self, ask: &[usize], budget: &mut Budget, stop: &Stop) -> Verdict {
        if ask.is_empty() {
            return Verdict::Kept;
        }
        let ask: Vec<usize> = ask.iter().copied().filter(|&k| !self.opposed(k)).collect();
        if ask.is_empty() {
            return Verdict::Kept;
        }
        // Try only sufficient tests. If an attempted proof runs out of
        // work, no other test may spend another allowance on the edge.
        let exhausted = |b: &Budget| stop.is_set() || b.used() > b.limit();
        for prove in [
            ident::kept,
            chain::kept,
            crossbar::kept,
            rail::kept,
            crossbar::rim::kept,
        ] {
            if exhausted(budget) {
                return open(self.lo, self.hi, Why::Exhausted);
            }
            if prove(self, budget).is_some() {
                return Verdict::Kept;
            }
        }
        if exhausted(budget) {
            return open(self.lo, self.hi, Why::Exhausted);
        }
        if self.ordered_spans(&ask, budget).is_some() {
            return Verdict::Kept;
        }
        if exhausted(budget) {
            return open(self.lo, self.hi, Why::Exhausted);
        }
        // A two-fin circle about the axis its faces turn about: the order at the middle is
        // the order all round (PF5220, [`coaxial`]), chosen by the geometry before any piece.
        if let Some(read) = coaxial::Coaxial::read(self, budget) {
            return read.verdict(self);
        }
        let floor = (self.hi - self.lo) * FLOOR;
        // Pieces still to prove, the last first: halves are pushed right then left.
        // Each piece carries how many of its ancestors were halved for an enclosure that failed.
        // The runs between kinks go in from the last; between two runs, the kink itself as
        // an empty piece `(k, k)`, whose one-sided angles are compared there.
        let mut stack: Vec<(f64, f64, Vec<usize>, u8)> = Vec::new();
        // A bend only cuts a run in two: no empty piece there, the curve being smooth.
        let mut ends: Vec<(f64, bool)> =
            Vec::with_capacity(self.kinks.len() + self.bends.len() + 2);
        ends.push((self.lo, false));
        ends.extend(self.kinks.iter().map(|&k| (k, true)));
        ends.extend(
            self.bends
                .iter()
                .filter(|b| !self.kinks.contains(b))
                .map(|&b| (b, false)),
        );
        ends.push((self.hi, false));
        ends.sort_by(|a, b| a.0.total_cmp(&b.0));
        for w in ends.windows(2).rev() {
            let [(a, kink), (b, _)] = *w else { continue };
            stack.push((a, b, ask.clone(), 0));
            if kink {
                stack.push((a, a, ask.clone(), 0));
            }
        }
        let most = MAX_PIECES.saturating_mul(ends.len().saturating_sub(1).max(1));
        let mut pieces = 0usize;
        // Per pair, the stretches from each end that its first-order term proves (see
        // [`Edgewise::tie_stretch`]), found when the pair first fails a piece.
        let mut ties: Vec<Option<[f64; 2]>> = vec![None; self.pairs.len()];
        // Per leg, the lower bound of its chart's normal's length at the edge's middle
        // ([`Edgewise::excused`]), read and paid for when first asked.
        let mut middles: Vec<Option<f64>> = vec![None; self.legs.len()];
        while let Some((a, b, todo, misses)) = stack.pop() {
            if stop.is_set() {
                return open(a, b, Why::Exhausted);
            }
            if a == b {
                if let Some(v) = self.kink(a, &todo, budget) {
                    return v;
                }
                continue;
            }
            pieces += 1;
            if pieces > most {
                return open(a, b, Why::Ceiling);
            }
            let at = match self.enclose(a, b, &todo, budget) {
                Ok(at) => at,
                Err(Miss::Budget) => return open(a, b, Why::Exhausted),
                Err(Miss::Enclosure) => {
                    let mid = 0.5 * (a + b);
                    if misses < MAX_MISSES && a < mid && mid < b && b - a > floor {
                        stack.push((mid, b, todo.clone(), misses + 1));
                        stack.push((a, mid, todo, misses + 1));
                        continue;
                    }
                    return open(a, b, Why::Enclosure);
                }
            };
            let mut left = Vec::new();
            for &k in &todo {
                let Some(&p) = self.pairs.get(k) else {
                    continue;
                };
                match at.test(p) {
                    Test::Clear => {}
                    Test::Near { cos_positive } => {
                        if self.parted(p, &at)
                            || self.within_tie(k, a, b, &mut ties, budget)
                            || self.centred(k, &at, a, b, budget)
                        {
                            continue;
                        }
                        if cos_positive && let Some(v) = self.swap(p, a, b, budget) {
                            return v;
                        }
                        left.push(k);
                    }
                }
            }
            if left.is_empty() {
                continue;
            }
            let mid = 0.5 * (a + b);
            let halves = a < mid && mid < b && b - a > floor;
            match self.excused(&at, &left, !halves, &mut middles, budget) {
                Some(true) => continue,
                Some(false) => {}
                None => return open(a, b, Why::Exhausted),
            }
            if self.at_vertex(a, b) {
                continue;
            }
            if halves {
                stack.push((mid, b, left.clone(), misses));
                stack.push((a, mid, left, misses));
                continue;
            }
            return open(a, b, Why::Precision);
        }
        Verdict::Kept
    }

    /// **A two-fin pair within its spread** over a piece (PF2846): kept when its sine is
    /// certified nonzero over the piece with the sign it has at the middle. Two fins have one
    /// order however their angle moves, so they can only swap by the angle passing zero, `S =
    /// 0`; a sine bounded away from zero keeps it from doing so over the piece. How close the
    /// faces come there (within the spread, a near-tangency along the edge) is the contact
    /// classifier's and the crossing search's, as a two-fin pair tied at the middle is (74
    /// §66.2, decisions 1 and 2): this pass reports on a two-fin edge only a proved sign
    /// change. An oblique sweep near its fold limit leaves its cap at about a thousandth of a
    /// radian where its wall is about to fold, under the wall's spread `2 k rho` (its
    /// curvature there is large) though the angle never nears zero.
    fn parted(&self, p: Pair, at: &Leaves) -> bool {
        let (true, Some(&pa), Some(&pb)) = (self.legs.len() == 2, at.p.get(p.a), at.p.get(p.b))
        else {
            return false;
        };
        let (sine, _, _) = at.parts(pa, pb, p.spread);
        if p.theta > 0.0 {
            sine.lo > 0.0
        } else {
            sine.hi < 0.0
        }
    }

    /// **The centred form** (PF2785): pair `k` over `[a, b]`, whose box `at` did not show it,
    /// read by the mean value theorem, `S([a, b])` within `S(c) + dS/ds([a, b]) [a - c, b - c]`
    /// with `c` the middle, `S(c)` enclosed at that one parameter and `dS/ds` over the piece
    /// ([`Edgewise::slope`]). The box form's width grows with the piece times how fast the
    /// leavings turn (their common turn about the edge cancels in `S` but not in its box);
    /// this one's with the piece times how fast `S` itself changes, and with the square of the
    /// piece. So two faces leaving a curved edge a small angle apart all along it (a weld's
    /// crevice, about a thousandth of a radian, its leavings turning a whole turn round the
    /// weld's circle) are shown in hundreds of pieces where boxes need more than [`MAX_PIECES`]. Kept when the
    /// enclosed `S` clears the piece's margin `m` ([`Leaves::parts`] over `at`, an upper bound
    /// of the margin at every parameter of the piece), or, for two fins, is certified nonzero
    /// with its sign at the middle ([`Edgewise::parted`]'s reading). A sound enclosure, no
    /// tolerance chosen; four units of `budget` (the middle's two enclosures and the slope).
    ///
    /// The mean value form needs `S` continuous over the piece. `T` is (the runs are cut at
    /// the curve's kinks, [`kinks`]) and so are the pcurves, so `S` is wherever each leg's
    /// `N = S_u x S_v` is continuous over its use's uv box ([`smooth_normal`]). Across a
    /// knot line where a NURBS face is only `C^0` (a full-multiplicity knot, the face perhaps
    /// still `G^1`) `N` jumps in length and `S` with it (weld-review-5 F1: 24 of 252 pieces of
    /// a 90° edge missed `S` across one), and the slope's hull holds the two sides'
    /// derivatives but not the jump; such a piece is declined here and left to the box form,
    /// which holds both sides, and to halving.
    ///
    /// The form adds `S(c)`, the slope and the margin, so all three must be in one scale:
    /// the slope is the chart's (`N = S_u x S_v`), and a piece or middle where either fin's
    /// normal was read about a ball's axis ([`Normal::Scaled`], about `r` where the chart's is
    /// about `r^2`) is declined too (pole-defect-review-1 F1).
    // perf: four more enclosures on each piece the boxes do not show, also where the centred
    // form does not show it either; rig checks of booleans/4879 and 23062 took 32.6 s -> 40.5 s
    // and 32.4 s -> 38.7 s (1140: 88 s, unchanged). Slow-down declared with PF2785's weld fix.
    fn centred(&self, k: usize, at: &Leaves, a: f64, b: f64, budget: &mut Budget) -> bool {
        let Some(&p) = self.pairs.get(k) else {
            return false;
        };
        let (Some(&pa), Some(&pb)) = (at.p.get(p.a), at.p.get(p.b)) else {
            return false;
        };
        let smooth = |i: usize| self.legs.get(i).is_some_and(|leg| smooth_normal(leg, a, b));
        if !(smooth(p.a) && smooth(p.b)) {
            return false;
        }
        if !(at.charted(p.a) && at.charted(p.b)) {
            return false;
        }
        let (_, _, m) = at.parts(pa, pb, p.spread);
        let c = 0.5 * (a + b);
        let Ok(mid) = self.enclose(c, c, &[k], budget) else {
            return false;
        };
        if !(mid.charted(p.a) && mid.charted(p.b)) {
            return false;
        }
        let (Some(&qa), Some(&qb)) = (mid.p.get(p.a), mid.p.get(p.b)) else {
            return false;
        };
        let (s0, _, _) = mid.parts(qa, qb, p.spread);
        let Some((slope, _)) = self.slope(p, a, b, budget) else {
            return false;
        };
        let sine = s0 + slope * (Ivl::new(a, b) - Ivl::from(c));
        if !sine.is_finite() {
            return false;
        }
        if self.legs.len() == 2 && p.theta > 0.0 {
            sine.lo > 0.0
        } else if self.legs.len() == 2 {
            sine.hi < 0.0
        } else {
            sine.lo > m || sine.hi < -m
        }
    }

    /// Whether `[a, b]` lies in a stretch from an end of the edge where pair `k` is proved
    /// by its first-order term ([`Edgewise::tie_stretch`]); the stretches are found on the
    /// pair's first failing piece and kept in `ties`.
    fn within_tie(
        &self,
        k: usize,
        a: f64,
        b: f64,
        ties: &mut [Option<[f64; 2]>],
        budget: &mut Budget,
    ) -> bool {
        let Some(slot) = ties.get_mut(k) else {
            return false;
        };
        let [lo, hi] = *slot.get_or_insert_with(|| {
            [
                self.tie_stretch(k, true, budget).unwrap_or(self.lo),
                self.tie_stretch(k, false, budget).unwrap_or(self.hi),
            ]
        });
        b <= lo || a >= hi
    }

    /// **A pair tied at an end** (the faces tangent at the edge's vertex, so the pair's
    /// angle goes to zero there and no piece at that end clears the spread, PF2437): the
    /// stretch from the end `e` (`lo` with `at_lo`, else `hi`) to an `x` over which its order
    /// is proved by the first-order term, `x` returned; `None` where the pair is not tied at
    /// `e` or nothing is proved.
    ///
    /// The pair is tied at `e` when `S(e)` lies within the margin and `C(e) > 0`. Then `x`
    /// is tried at `e` plus half, a quarter, ... of the run from `e` (to the first kink or
    /// bend), at most [`TIE_HALVINGS`] times, and taken where
    /// - `S(x)` clears the margin, with sign `sigma` (nearer `x` are not tried once it does
    ///   not: over a stretch proved monotone `|S|` only shrinks toward `e`), and
    /// - `dS/ds` over `[e, x]`, enclosed from the curve's second derivative, the pcurves'
    ///   first and the surfaces' second partials ([`Edgewise::slope`]), has the sign of
    ///   `sigma` away from `e`, so `S` is monotone there and `|S|` grows from `e` to `x`;
    /// - where `S` may still vanish, within `|S(e)| / min |dS/ds|` of `e` in the parameter,
    ///   lies within the edge's reach of the vertex (that length times `max |T|`): the
    ///   tangency itself, where the order is the vertex's, as at a pole.
    ///
    /// So the angle keeps its sign over `(e, x]` save at the vertex. Inside the stretch the
    /// spread's margin is not asked: the spread bounds a tie that persists along the edge,
    /// and here the certified first-order term shows the faces part from the vertex. No
    /// tolerance is chosen; each try is decided from enclosures alone, not a retry after a
    /// refusal (the stretch is a finer certificate for the pieces the margin cannot reach).
    /// `|S(e)| / min |dS/ds|` divides an `S` by its slope, so both are read in the chart's
    /// scale: an end where either fin's normal was read about a ball's axis
    /// ([`Normal::Scaled`]) proves no stretch (pole-defect-review-1 F1).
    fn tie_stretch(&self, k: usize, at_lo: bool, budget: &mut Budget) -> Option<f64> {
        let p = *self.pairs.get(k)?;
        let (e, side, dir) = if at_lo {
            (self.lo, Approach::Above, 1.0)
        } else {
            (self.hi, Approach::Below, -1.0)
        };
        let at = self.enclose_at(e, side, &[k], budget).ok()?;
        if !(at.charted(p.a) && at.charted(p.b)) {
            return None;
        }
        let (pa, pb) = (*at.p.get(p.a)?, *at.p.get(p.b)?);
        let (s0, c0, m0) = at.parts(pa, pb, p.spread);
        if !(c0.lo > 0.0 && s0.lo <= m0 && s0.hi >= -m0) {
            return None;
        }
        // The run from `e`: to the nearest kink or bend, else the other end.
        let cuts = self.kinks.iter().chain(&self.bends).copied();
        let far = if at_lo {
            cuts.filter(|&c| c > e).fold(self.hi, f64::min)
        } else {
            cuts.filter(|&c| c < e).fold(self.lo, f64::max)
        };
        let gap = s0.lo.abs().max(s0.hi.abs());
        let mut len = far - e;
        for _ in 0..TIE_HALVINGS {
            len *= 0.5;
            let x = e + len;
            if x == e {
                return None;
            }
            let at_x = self.enclose(x, x, &[k], budget).ok()?;
            let (px, qx) = (*at_x.p.get(p.a)?, *at_x.p.get(p.b)?);
            let (sx, _, mx) = at_x.parts(px, qx, p.spread);
            let sigma = if sx.lo > mx {
                1.0
            } else if sx.hi < -mx {
                -1.0
            } else {
                return None;
            };
            let (a, b) = if at_lo { (e, x) } else { (x, e) };
            let Some((slope, speed)) = self.slope(p, a, b, budget) else {
                continue;
            };
            // `dS/ds` signed away from `e`, with `S`'s sign at `x`.
            let away = slope * Ivl::from(dir * sigma);
            if away.lo > 0.0 && gap / away.lo * speed <= self.reach {
                return Some(x);
            }
        }
        None
    }

    /// `dS/ds` of pair `p` over `[a, b]` and the upper bound of `|T|` there: with
    /// `p_i = sense_i N_i x T`, `N_i = S_u x S_v` at the use's uv, `dS/ds = ((p_a' x p_b +
    /// p_a x p_b') . T + (p_a x p_b) . T'`, `p_i' = sense_i (N_i' x T + N_i x T')`,
    /// `N_i' = (S_uu u' + S_uv v') x S_v + S_u x (S_uv u' + S_vv v')`. Each factor is
    /// enclosed over the piece (the curve's jet to order 2, each pcurve's to order 1, each
    /// surface's to order 2 over the pcurve's box, [`Surface::swept_jet_over`]); `None`
    /// where one cannot be, two units of `budget` per call.
    ///
    /// The curve's jet is its control hulls' with `T'` centred on `T'''`
    /// ([`Curve::enclose_jet2_hull_centred`]) and each pcurve's its hull's
    /// ([`Curve2::enclose_jet_over`]), as the pieces' boxes read them ([`Edgewise::enclose`],
    /// [`leg_normal`]); row PF5304. The interval evaluator's jet over a piece of a span
    /// grows with the control points' size over the knot spacing, not with the curve's own
    /// variation, and `N x T'` multiplies `T'`'s width by the chart normal's length: on a
    /// traced edge of 407 spans 2.3e5 from the origin, where a ball and a cylinder part by
    /// 6e-5 rad beside a grazing contact (its tangent turning 0.4 rad per mm there), the
    /// slope over a piece 2.6e-4 long was `[-6.6e8, 6.6e8]` against `S = 1.65e5` at its
    /// middle, so the centred form took pieces 5e-4 long and the edge ran past
    /// [`MAX_PIECES`] ([`Why::Ceiling`]); the hulls' slope is `C'''`'s size times the
    /// piece, and the whole edge is certified in 1,107 pieces (a torus cut's three traced
    /// edges, past 12,289, 4,097 and 4,097 before, in 947, 375 and 375).
    fn slope(&self, p: Pair, a: f64, b: f64, budget: &mut Budget) -> Option<(Ivl, f64)> {
        budget.charge(2).ok()?;
        let [t, dt] = self.curve.enclose_jet2_hull_centred(Ivl::new(a, b)).d;
        let leave = |i: usize| -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
            let leg = self.legs.get(i)?;
            let pj = leg.pc.enclose_jet_over(a, b);
            let (uv, [duv]) = (pj.point, pj.d);
            let bx = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
            let j = leg.surface.swept_jet_over(one_period(leg.surface, bx))?;
            let n = j.su.cross(j.sv);
            let dn = (j.suu * duv.x + j.suv * duv.y).cross(j.sv)
                + j.su.cross(j.suv * duv.x + j.svv * duv.y);
            Some((
                n.cross(t) * leg.sense,
                (dn.cross(t) + n.cross(dt)) * leg.sense,
            ))
        };
        let (pa, da) = leave(p.a)?;
        let (pb, db) = leave(p.b)?;
        let slope = (da.cross(pb) + pa.cross(db)).dot(t) + pa.cross(pb).dot(dt);
        let speed = length_hi(t);
        (slope.is_finite() && speed.is_finite()).then_some((slope, speed))
    }

    /// The verdict at kink `k` between two certified runs: [`Verdict::Swapped`] for a pair of
    /// `todo` whose one-sided angles there are both within a quarter turn of zero with
    /// opposite certified signs (see the module doc); `None` otherwise, or when a side's
    /// leavings cannot be enclosed (each run already holds its side at `k`).
    fn kink(&self, k: f64, todo: &[usize], budget: &mut Budget) -> Option<Verdict> {
        let below = self.enclose_at(k, Approach::Below, todo, budget).ok()?;
        let above = self.enclose_at(k, Approach::Above, todo, budget).ok()?;
        for &i in todo {
            let p = *self.pairs.get(i)?;
            let sign = |at: &Leaves| -> Option<bool> {
                let (pa, pb) = (*at.p.get(p.a)?, *at.p.get(p.b)?);
                let (sine, cosine, m) = at.parts(pa, pb, p.spread);
                if cosine.lo <= 0.0 {
                    return None;
                }
                if sine.lo > m {
                    Some(true)
                } else if sine.hi < -m {
                    Some(false)
                } else {
                    None
                }
            };
            if let (Some(x), Some(y)) = (sign(&below), sign(&above))
                && x != y
            {
                let fins = [self.legs.get(p.a)?.fin, self.legs.get(p.b)?.fin];
                return Some(Verdict::Swapped {
                    fins,
                    at: Ivl::from(k),
                });
            }
        }
        None
    }

    /// `T` and each fin's leaving over `[a, b]` for the pairs `todo`.
    fn enclose(&self, a: f64, b: f64, todo: &[usize], budget: &mut Budget) -> Result<Leaves, Miss> {
        let t = self.curve.enclose_jet_over(a, b).d[0];
        self.leaves(a, b, t, todo, budget)
    }

    /// [`Edgewise::enclose`] at the one parameter `s`, `T` the limit from `side`.
    fn enclose_at(
        &self,
        s: f64,
        side: Approach,
        todo: &[usize],
        budget: &mut Budget,
    ) -> Result<Leaves, Miss> {
        let t = self.curve.jet_over::<Ivl, 1>(Ivl::from(s), side).d[0];
        self.leaves(s, s, t, todo, budget)
    }

    /// Each fin's leaving over `[a, b]` for the pairs `todo`, with `T` enclosed as `t`.
    fn leaves(
        &self,
        a: f64,
        b: f64,
        t: Vec3<Ivl>,
        todo: &[usize],
        budget: &mut Budget,
    ) -> Result<Leaves, Miss> {
        let mut need = vec![false; self.legs.len()];
        for p in todo.iter().filter_map(|&k| self.pairs.get(k)) {
            for i in [p.a, p.b] {
                if let Some(x) = need.get_mut(i) {
                    *x = true;
                }
            }
        }
        let used = need.iter().filter(|&&x| x).count() as u64;
        budget.charge(used).map_err(|_| Miss::Budget)?;
        let zero = Ivl::from(0.0);
        let mut p = vec![Vec3::new(zero, zero, zero); self.legs.len()];
        let mut normals = vec![None; self.legs.len()];
        for (((leg, &want), slot), normal) in self
            .legs
            .iter()
            .zip(&need)
            .zip(p.iter_mut())
            .zip(normals.iter_mut())
        {
            if !want {
                continue;
            }
            let n = leg_normal(leg, a, b).ok_or(Miss::Enclosure)?;
            *slot = n.vec().cross(t) * leg.sense;
            *normal = Some(n);
        }
        Ok(Leaves { t, p, normals })
    }

    /// Tries to prove `p`'s angle crosses zero inside `[a, b]` (over which `C > 0`): `S` past
    /// its margin with opposite signs at the two ends; the bracket is narrowed by halving.
    fn swap(&self, p: Pair, a: f64, b: f64, budget: &mut Budget) -> Option<Verdict> {
        let sa = self.side(p, a, budget)?;
        let sb = self.side(p, b, budget)?;
        if sa == sb {
            return None;
        }
        let (mut lo, mut hi) = (a, b);
        for _ in 0..NARROW {
            let mid = 0.5 * (lo + hi);
            if !(lo < mid && mid < hi) {
                break;
            }
            match self.side(p, mid, budget) {
                Some(x) if x == sa => lo = mid,
                Some(_) => hi = mid,
                None => break,
            }
        }
        let fins = [self.legs.get(p.a)?.fin, self.legs.get(p.b)?.fin];
        Some(Verdict::Swapped {
            fins,
            at: Ivl::new(lo, hi),
        })
    }

    /// The sign of `p`'s `S` at `s` where it is past the margin; `None` where it is not, a
    /// normal cannot be enclosed or the budget runs out.
    fn side(&self, p: Pair, s: f64, budget: &mut Budget) -> Option<bool> {
        let k = self.pairs.iter().position(|q| q.a == p.a && q.b == p.b)?;
        let at = self.enclose(s, s, &[k], budget).ok()?;
        let (pa, pb) = (*at.p.get(p.a)?, *at.p.get(p.b)?);
        let (sine, _, m) = at.parts(pa, pb, p.spread);
        if sine.lo > m {
            Some(true)
        } else if sine.hi < -m {
            Some(false)
        } else {
            None
        }
    }

    /// **A piece at the vertex** (row PF5124): a piece whose stretch from the nearer end of
    /// the interval (the end to the piece's far side) lies within the edge's reach of the
    /// vertex there, its parameter length times `max |T|` over it. The faces may part from
    /// the vertex more slowly than [`Edgewise::tie_stretch`]'s first-order term shows, as at
    /// a tacnode of a torus and a cylinder, where the edge's two faces share their tangent
    /// plane at the vertex and their angle grows as the square of the distance from it: the
    /// pieces past the reach are certified, and within it the order is the vertex's, as at a
    /// pole (the pin reads the order at one inner point of the edge,
    /// `assert_valid/edge.rs::radial_order`, never at a vertex).
    fn at_vertex(&self, a: f64, b: f64) -> bool {
        let (lo, hi) = if a - self.lo <= self.hi - b {
            (self.lo, b)
        } else {
            (a, self.hi)
        };
        let t = self
            .curve
            .jet_over::<Ivl, 1>(Ivl::new(lo, hi), Approach::Above)
            .d[0];
        length_hi(t) * (hi - lo) <= self.reach
    }

    /// Whether a piece whose test failed is excused: a fin of one of the pairs `left` has a
    /// degenerate normal over the piece, its box no longer than [`SMALL`] of the normal at
    /// the middle, or (only for a piece that cannot be halved, `floor`) holding zero. The
    /// piece then lies within about [`SMALL`] of the edge's scale from a pole or apex of
    /// that face's parameterization, where the normal orders nothing; the pieces either
    /// side still carry the certificate. A wide piece's box may hold zero by
    /// overestimation alone, so above the floor only the length counts.
    /// A piece over which the curve is stationary is excused too (see the module doc).
    ///
    /// Only a normal read on the chart ([`Normal::Chart`]) is asked, against the chart's
    /// normal at the middle (`0` where the middle is not read there, as when it has none):
    /// one scale. A ball's normal read about its axis ([`Normal::Scaled`]) is never
    /// degenerate, `|sense (p - o)| = r` at every point, so it excuses nothing; its
    /// direction is decided or the piece is halved (pole-defect-review-1 F1).
    ///
    /// A leg's middle (`0` where its chart's normal is not read there) is read once a
    /// certificate, for one unit, and kept in `middles`; `None` where `budget` does not hold it.
    fn excused(
        &self,
        at: &Leaves,
        left: &[usize],
        floor: bool,
        middles: &mut [Option<f64>],
        budget: &mut Budget,
    ) -> Option<bool> {
        if length_hi(at.t) <= SMALL * self.speed {
            return Some(true);
        }
        let mid = 0.5 * (self.lo + self.hi);
        for i in (left.iter().filter_map(|&k| self.pairs.get(k))).flat_map(|p| [p.a, p.b]) {
            let (Some(leg), Some(Some(n))) = (
                self.legs.get(i),
                at.normals.get(i).map(|n| n.and_then(Normal::chart)),
            ) else {
                continue;
            };
            if floor && holds_zero(n) {
                return Some(true);
            }
            let slot = middles.get_mut(i)?;
            let m = if let Some(m) = *slot {
                m
            } else {
                budget.charge(1).ok()?;
                let own = leg_normal(leg, mid, mid).and_then(Normal::chart);
                *slot.insert(own.map_or(0.0, length_lo))
            };
            if length_hi(n) <= SMALL * m {
                return Some(true);
            }
        }
        Some(false)
    }

    /// Whether pair `k` keeps its order along the whole edge in closed form: both fins lie
    /// on one analytic surface that meets itself nowhere (a seam, or a face split along
    /// the edge) and run opposite ways. Both uvs then name the same point up to a period,
    /// so the normals agree and the leaving directions are exact opposites everywhere
    /// (`C = -|p|^2`, angle pi), save where the normal vanishes (a pole or apex), which
    /// orders nothing. A face that uses the edge twice with pcurves not a period apart (a
    /// slit, not a seam) is opposed too: its order is right, and [`crate::slits`] reports it.
    fn opposed(&self, k: usize) -> bool {
        let Some(p) = self.pairs.get(k) else {
            return false;
        };
        let (Some(a), Some(b)) = (self.legs.get(p.a), self.legs.get(p.b)) else {
            return false;
        };
        let simple = match a.surface {
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => {
                true
            }
            Surface::Torus(t) => t.minor().mm() <= t.major().mm(),
            _ => false,
        };
        simple && a.surface == b.surface && a.sense.lo * b.sense.lo < 0.0
    }
}

/// The knots strictly inside `(lo, hi)` across which `curve` is only `C^0` (a NURBS curve's
/// knots of multiplicity at least its degree), in order; none for the analytic kinds.
fn kinks(curve: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let Curve::Nurbs(n) = curve else {
        return Vec::new();
    };
    let p = n.degree();
    let mut out: Vec<f64> = Vec::new();
    let knots = n.knots();
    // Exclude whole runs at either end. Inside the open
    // interval every multiple knot still has all its copies, and
    // jumps receives the same global first index as a full scan.
    let first = knots.partition_point(|&k| k <= lo);
    let mut run = (f64::NAN, 0usize);
    for (i, &k) in knots.iter().enumerate().skip(first) {
        if k >= hi {
            break;
        }
        run = if k == run.0 { (k, run.1 + 1) } else { (k, 1) };
        // The run's last copy is `i`; `i + 1 - run` its first.
        if run.1 == p.max(1) && lo < k && k < hi && jumps(n, k, (i + 1).saturating_sub(run.1)) {
            out.push(k);
        }
    }
    out
}

/// Where `curve`'s runs over `(lo, hi)` are cut so that each turns at most [`RUN_TURN`]
/// (`PF1727`), by a bound on the turning of its tangent: the halvings an enclosure may make
/// ([`MAX_MISSES`]) are then counted from a run that turns half a turn at most, however
/// many turns the edge makes (a thread's helix, one edge round all its turns, `PF1713`).
///
/// - **A circle** turns by its parameter, an angle: a cut every [`RUN_TURN`] of it.
/// - **A spline** with positive weights turns no more over a stretch than the control
///   polygon of the stretch does: a rational B-spline is variation diminishing, so a height
///   along any direction has no more extrema on the curve than on its polygon, and the
///   total turning of a curve is the mean count of those extrema times `pi` (Fary); knot
///   insertion cuts corners, so the stretch's own polygon turns no more than the original
///   legs over it. A cut goes at the first knot at which the turning of the legs since the
///   last cut (the corners from the first control point of the last cut's span to the last
///   of the knot's) passes [`RUN_TURN`]; one span that turns further alone is one run.
///   For a helix (a screw's path row, rational quadratic arcs) that is about half a turn.
/// - **Other curves** (lines; ellipses, parabolas and hyperbolas, each under a turn) are not
///   cut, as before.
///
/// The cuts only seed the certificate's pieces: every piece is still proved on its own, so a
/// loose bound costs pieces, never soundness.
pub(crate) fn bends(curve: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    match curve {
        Curve::Circle(_) => {
            let n = ((hi - lo) / RUN_TURN).ceil();
            if !(n.is_finite() && n > 1.0) {
                return Vec::new();
            }
            (1..n as usize)
                .map(|k| lo + k as f64 * RUN_TURN)
                .filter(|&t| t < hi)
                .collect()
        }
        Curve::Nurbs(n) => spline_bends(n, lo, hi),
        _ => Vec::new(),
    }
}

type Spline = scx_nurbs::NurbsCurve<3>;
type Prefix = std::sync::OnceLock<Vec<f64>>;

/// One check can see many intervals on the very same immutable spline.
/// A key only locates a candidate. The owner is borrowed for this check
/// and verified by pointer identity before consulting its prefix.
#[derive(Default)]
struct Turns<'a>(std::collections::BTreeMap<usize, (&'a Spline, Prefix)>);
impl<'a> Turns<'a> {
    fn new(edges: &[Edge<'a>]) -> Self {
        if edges.len() < 2 {
            return Self::default();
        }
        let mut rows = std::collections::BTreeMap::new();
        let mut seen = std::collections::BTreeSet::new();
        let mut left = 65536usize;
        for edge in edges {
            let EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                interval,
            } = edge.shape()
            else {
                continue;
            };
            let count = n.points().len();
            if count < 32 || count > left {
                continue;
            }
            let knots = n.knots();
            let first = knots.partition_point(|&k| k <= interval.min());
            if knots.get(first).is_none_or(|&k| k >= interval.max()) {
                continue;
            }
            let key = std::sync::Arc::as_ptr(n) as usize;
            if !seen.insert(key) {
                rows.entry(key).or_insert_with(|| {
                    left -= count;
                    (n.as_ref(), Prefix::new())
                });
            }
        }
        Self(rows)
    }
    fn get(&self, n: &Spline) -> Option<&Prefix> {
        let (owner, v) = self.0.get(&(std::ptr::from_ref(n) as usize))?;
        std::ptr::eq(*owner, n).then_some(v)
    }
}

fn prefix(n: &Spline) -> Vec<f64> {
    let pts = n.points();
    // The turn at each control point: between the last non-zero leg before it and the
    // first after it (zero where there is none).
    let leg = |i: usize| -> Option<Vec3> {
        let (a, b) = (pts.get(i)?, pts.get(i + 1)?);
        let d = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        (d.length() > 0.0).then_some(d)
    };
    let mut upto = Vec::with_capacity(pts.len());
    let mut sum = 0.0;
    let mut before: Option<Vec3> = None;
    for i in 0..pts.len().saturating_sub(1) {
        if let Some(d) = leg(i) {
            if let Some(b) = before {
                sum += fmath::atan2(b.cross(d).length(), b.dot(d));
            }
            before = Some(d);
        }
        upto.push(sum);
    }
    upto.push(sum);
    upto
}

/// [`bends`] for a spline.
fn spline_bends(n: &Spline, lo: f64, hi: f64) -> Vec<f64> {
    from_prefix(n, lo, hi, None)
}
fn from_prefix(n: &Spline, lo: f64, hi: f64, shared: Option<&Prefix>) -> Vec<f64> {
    // A cut must be at a knot strictly inside the active interval.
    // A trimmed edge on a single span cannot have one. Avoid walking
    // the entire parent spline and computing every control leg's turn.
    let knots = n.knots();
    let first = knots.partition_point(|&k| k <= lo);
    if knots.get(first).is_none_or(|&k| k >= hi) {
        return Vec::new();
    }
    if n.weights()
        .is_some_and(|w| w.iter().any(|&w| w <= 0.0 || w.is_nan()))
    {
        return Vec::new();
    }
    let p = n.degree();
    let local;
    let upto = if let Some(row) = shared {
        row.get_or_init(|| prefix(n))
    } else {
        local = prefix(n);
        &local
    };
    let through = |i: usize| upto.get(i.min(upto.len().saturating_sub(1))).copied();
    let mut out = Vec::new();
    // The first control point the current run's first span depends on.
    let mut from: Option<usize> = None;
    for (j, w) in knots.windows(2).enumerate().skip(first.saturating_sub(1)) {
        let [a, b] = *w else { continue };
        if a >= hi {
            break;
        }
        // Span `j` is `[a, b]`, on control points `j - p ..= j`.
        if b <= a || b <= lo || a >= hi {
            continue;
        }
        let first = j.saturating_sub(p);
        let start = *from.get_or_insert(first);
        let (Some(end), Some(base)) = (through(j), start.checked_sub(1).map_or(Some(0.0), through))
        else {
            return out;
        };
        if end - base > RUN_TURN && a > lo && start < first {
            out.push(a);
            from = Some(first);
        }
    }
    out
}

/// Whether the derivative of `n` jumps at knot `k`, whose run of copies starts at index
/// `first` of the knots: its one-sided values differ by more than [`TIED`] of the larger, or
/// either cannot be read. A traced edge stores its Hermite pieces as Bezier spans, every
/// inner knot at full multiplicity with the derivative continuous across it (research 74
/// §89: 22,000 such knots on one edge, each a run of its own, spent [`MAX_PIECES`] a quarter
/// of the way along). Leaving such a knot uncut is sound either way: a piece over it
/// encloses both sides' derivatives.
///
/// **The derivatives from the control legs** (research 74, `MR1v`). Where `k` has
/// multiplicity exactly the degree `p`, the curve passes through the one control point
/// `P_j` there (`j = first - 1`), and its one-sided derivatives are its legs (the first
/// derivative's control points, Piegl-Tiller (3.4), with the quotient rule at `w = w_j`):
///
/// `C'(k-) = p w_{j-1} (P_j - P_{j-1}) / (w_j (U_{j+p} - U_j))`,
/// `C'(k+) = p w_{j+1} (P_{j+1} - P_j) / (w_j (U_{j+p+1} - U_{j+1}))`.
///
/// Only differences of neighbouring points enter, so the rounding is relative to the legs
/// and the answer does not depend on where the curve sits. Evaluating the jet instead sums
/// `w P` about the origin: a body taken 1e6 out reads a smooth knot's derivative with a
/// relative error near 1e-7, past [`TIED`], and the fillets' far rails had 7,411 false
/// kinks on two edges (74 §105). Any other run (a degree-0 curve, a run past the degree,
/// legs off the ends) reads the jet as before.
fn jumps(n: &scx_nurbs::NurbsCurve<3>, k: f64, first: usize) -> bool {
    let legs = legs(n, k, first).or_else(|| {
        let (Ok((_, [below])), Ok((_, [above]))) = (
            n.jet::<1>(k, Approach::Below),
            n.jet::<1>(k, Approach::Above),
        ) else {
            return None;
        };
        Some((below, above))
    });
    let Some((below, above)) = legs else {
        return true;
    };
    let (mut gap, mut size) = (0.0f64, 0.0f64);
    for (x, y) in below.iter().zip(&above) {
        gap = gap.max((x - y).abs());
        size = size.max(x.abs()).max(y.abs());
    }
    // A NaN fails the comparison and reads as a jump.
    let tied = gap <= TIED * size;
    !tied
}

/// The one-sided derivatives at `k` from the control legs (see [`jumps`]), or `None`
/// where the run starting at `first` is not exactly `p` long, `p` is 0, or a leg would
/// reach off the control points.
fn legs(n: &scx_nurbs::NurbsCurve<3>, k: f64, first: usize) -> Option<([f64; 3], [f64; 3])> {
    let p = n.degree();
    let u = n.knots();
    let pts = n.points();
    let j = first.checked_sub(1)?;
    if p == 0 || u.get(j + p) != Some(&k) || u.get(j + p + 1).is_none_or(|&x| x == k) {
        return None;
    }
    let (Some(a), Some(b), Some(c)) = (pts.get(j.checked_sub(1)?), pts.get(j), pts.get(j + 1))
    else {
        return None;
    };
    let w = |i: usize| n.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let (wa, wb, wc) = (w(j - 1)?, w(j)?, w(j + 1)?);
    let d0 = k - *u.get(j)?;
    let d1 = *u.get(j + p + 1)? - k;
    let pf = p as f64;
    let (fa, fc) = (pf * wa / (wb * d0), pf * wc / (wb * d1));
    let [ax, ay, az] = *a;
    let [bx, by, bz] = *b;
    let [cx, cy, cz] = *c;
    Some((
        [fa * (bx - ax), fa * (by - ay), fa * (bz - az)],
        [fc * (cx - bx), fc * (cy - by), fc * (cz - bz)],
    ))
}

/// [`Verdict::Open`] over `[a, b]`.
const fn open(a: f64, b: f64, why: Why) -> Verdict {
    Verdict::Open {
        at: Ivl::new(a, b),
        why,
    }
}

/// The normal box of `leg`'s face over its use's uv over `[a, b]`, the box cut to the
/// surface's domain ([`one_period`]): an enclosure of a pcurve ending on the domain's edge
/// may poke past it by its rounding, where a bounded surface has no normal.
fn leg_normal(leg: &Leg<'_>, a: f64, b: f64) -> Option<Normal> {
    let uv = leg.pc.enclose_over(a, b);
    if let Surface::Sphere(sphere) = leg.surface
        && !(uv.x.lo.is_finite() && uv.x.hi.is_finite())
    {
        return ball_normal_about_axis(leg.surface, sphere, uv.y).map(Normal::Scaled);
    }
    let bx = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
    let bx = one_period(leg.surface, bx);
    if leg.stalled {
        return leg.surface.stalled_normal_over(bx).map(Normal::Chart);
    }
    // An offset's own partials are not enclosed; its base's normal, a positive multiple of its
    // own where it does not fold, is (row PF7151: no edge between two offsets was decided).
    match leg.surface {
        Surface::Procedural(p) if matches!(p.definition(), Definition::Offset(_)) => {
            leg.surface.normal_direction_over(bx).map(Normal::Scaled)
        }
        // A long narrow round's normal along its rim, without the rim's own length in it (row
        // `PF10743`).
        s => s.normal_less_travel_over(bx).map(Normal::Chart),
    }
}

/// A ball's normal over a piece of a use whose uv box has no bound on `u` ([`leg_normal`]):
/// the piece's box in space holds the ball's axis, so the chart's angle is not enclosed
/// there, and no uv box gives a normal however often the piece is halved until the box
/// clears the axis (PF4171: a weld's circle cut 1e-5 beside a ball's pole, its first
/// piece `1 / 128` of a turn, about 3e-4 long, still holding the axis when the halvings
/// [`MAX_MISSES`] allows ran out: `Why::Enclosure`). Every `u` is taken over the use's `v`
/// box (cut to the domain, [`one_period`]): the surface's box `B` over that holds every
/// point the use lifts to over the piece. The ball's normal at a point `p` of it, as
/// [`scx_surface::Sphere::normal`] gives it, is `sense (p - o) / r`, so `sense (B - o)`
/// holds a positive multiple of `S_u x S_v` at each of those points (`r cos(lat)` times
/// it, the latitude's cosine not negative on the domain) and, at a pole, where `S_u x S_v`
/// vanishes, that direction's limit. The order reads only the leavings' directions (`S`
/// and `C` against a margin scaled by their lengths), so a positive multiple serves; its
/// length is never compared with a chart normal's ([`Normal::Scaled`]).
// perf: one surface box over the use's v band, only on a piece whose u box is unbounded,
// where no normal was read at all before.
fn ball_normal_about_axis(
    surface: &Surface,
    sphere: &scx_surface::Sphere,
    v: Ivl,
) -> Option<Vec3<Ivl>> {
    let scx_num::domain::ParamDomain::Periodic { period, base, .. } = surface.domain().u else {
        return None;
    };
    let bx = one_period(
        surface,
        Extent2d::from_bounds(base, v.lo, base + period, v.hi)?,
    );
    let b = surface.box_over(bx)?;
    let o = sphere.frame().origin();
    let sense = Ivl::from(sphere.sense().sign());
    let from_centre = |lo: f64, hi: f64, c: f64| (Ivl::new(lo, hi) - Ivl::from(c)) * sense;
    Some(Vec3::new(
        from_centre(b.x_min(), b.x_max(), o.x),
        from_centre(b.y_min(), b.y_max(), o.y),
        from_centre(b.z_min(), b.z_max(), o.z),
    ))
}

/// Whether `leg`'s face normal `N = S_u x S_v` is continuous over its use's uv box over
/// `[a, b]` ([`Edgewise::centred`]): an analytic kind's partials are smooth everywhere (a
/// periodic seam included; a pole gives `N = 0`, which fails closed); a NURBS face's are
/// where the box crosses no inner knot line of multiplicity at least the degree in its
/// direction and no place one period meets the next (a closed net need not cross its seam smoothly),
/// [`NurbsSurface::knot_lines`](scx_nurbs_surface::NurbsSurface::knot_lines). Such a knot
/// line counts whether or not the partials jump there: declining costs pieces, never
/// soundness. A procedural face (its definition's profile may have such knots) and a box
/// that is not finite, or whose knot lines cannot be told, are not shown smooth.
fn smooth_normal(leg: &Leg<'_>, a: f64, b: f64) -> bool {
    match leg.surface {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => true,
        Surface::Nurbs(n) => {
            let uv = leg.pc.enclose_over(a, b);
            [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)]
                .into_iter()
                .all(|(axis, r)| {
                    let (lo, hi) = n.knot_vector(axis).ends();
                    let (p, seam) = (n.degree(axis), n.period(axis).is_some());
                    // A bounded direction's ends are no crossing: the box past one is its
                    // rounding, cut off where the normal is read ([`leg_normal`]).
                    r.lo.is_finite()
                        && r.hi.is_finite()
                        && n.knot_lines(axis, r.lo, r.hi).is_some_and(|mut lines| {
                            lines.all(|l| {
                                if l.own == lo || l.own == hi {
                                    !seam
                                } else {
                                    l.times < p
                                }
                            })
                        })
                })
        }
        // A procedural face, and any kind to come.
        _ => false,
    }
}

/// Whether every component's interval holds zero.
fn holds_zero(n: Vec3<Ivl>) -> bool {
    [n.x, n.y, n.z].iter().all(|c| c.lo <= 0.0 && 0.0 <= c.hi)
}

/// The lower bound of a vector's length.
fn length_lo(v: Vec3<Ivl>) -> f64 {
    let low = |c: Ivl| {
        if c.lo > 0.0 {
            c.lo
        } else if c.hi < 0.0 {
            -c.hi
        } else {
            0.0
        }
    };
    let (x, y, z) = (low(v.x), low(v.y), low(v.z));
    (x * x + y * y + z * z).sqrt()
}

/// The upper bound of a vector's length.
fn length_hi(v: Vec3<Ivl>) -> f64 {
    (v.x * v.x + v.y * v.y + v.z * v.z).sqrt().hi
}

/// Why a piece's leavings were not enclosed.
enum Miss {
    /// The budget ran out.
    Budget,
    /// A normal could not be enclosed.
    Enclosure,
}

/// The tangent and each fin's leaving over a piece (zero for fins not asked).
struct Leaves {
    t: Vec3<Ivl>,
    p: Vec<Vec3<Ivl>>,
    /// Each enclosed fin's normal box over the piece.
    normals: Vec<Option<Normal>>,
}

/// A fin's normal box over a piece, and how it was read ([`leg_normal`]).
///
/// The leavings' directions are all the order reads, and within one [`Leaves`] `S`, `C`
/// and the margin scale alike with each normal ([`Leaves::parts`]), so either reading
/// serves there. Their **lengths** are another matter: `S_u x S_v` on a ball is about
/// `r^2` long and its `sense (B - o)` about `r`, so a length (or an `S`) read one way is
/// never compared with one read the other (pole-defect-review-1 F1: at `R` 9000 and
/// 10000 the axis reading's `r` fell under [`SMALL`] of the chart's `r^2` normal at the
/// middle, two half-turn runs of a ring were excused whole, and a disc passing through
/// the ball along the ring checked clean).
#[derive(Clone, Copy)]
enum Normal {
    /// `N = S_u x S_v` over the use's uv box (a stalled side's limit along it): the
    /// surface's own normal, whose length is comparable along the edge.
    Chart(Vec3<Ivl>),
    /// A positive multiple of `N`, of another scale: a ball's `sense (B - o)` read about its
    /// axis ([`ball_normal_about_axis`]), never degenerate, or an offset's read from its
    /// base ([`Surface::normal_direction_over`]).
    Scaled(Vec3<Ivl>),
}

impl Normal {
    /// The box, however read.
    const fn vec(self) -> Vec3<Ivl> {
        match self {
            Self::Chart(n) | Self::Scaled(n) => n,
        }
    }

    /// The box where it is the chart's `N`.
    const fn chart(self) -> Option<Vec3<Ivl>> {
        match self {
            Self::Chart(n) => Some(n),
            Self::Scaled(_) => None,
        }
    }
}

/// How a pair stands over a piece.
enum Test {
    /// Its angle stays out of `[-w, w]`.
    Clear,
    /// Not shown; `cos_positive` when `C > 0` over the piece (the angle is within a quarter
    /// turn of zero, so a sign change of `S` is a crossing of zero).
    Near { cos_positive: bool },
}

impl Leaves {
    /// Whether fin `i`'s normal over the piece was read on its chart ([`Normal::Chart`]),
    /// so its `S`, `C` and margin are in the surface's own scale.
    fn charted(&self, i: usize) -> bool {
        matches!(self.normals.get(i), Some(Some(Normal::Chart(_))))
    }

    /// `S`, `C` and the margin `m` of the leavings `pa`, `pb` with spread `w`.
    fn parts(&self, pa: Vec3<Ivl>, pb: Vec3<Ivl>, w: f64) -> (Ivl, Ivl, f64) {
        Self::parts_with(self.t, pa, pb, w)
    }

    fn parts_with(t: Vec3<Ivl>, pa: Vec3<Ivl>, pb: Vec3<Ivl>, w: f64) -> (Ivl, Ivl, f64) {
        let sine = pa.cross(pb).dot(t);
        let cosine = pa.dot(pb);
        let m = (Ivl::from(w)
            * Ivl::from(length_hi(pa))
            * Ivl::from(length_hi(pb))
            * Ivl::from(length_hi(t)))
        .hi;
        (sine, cosine, m)
    }

    fn test(&self, p: Pair) -> Test {
        let (Some(&pa), Some(&pb)) = (self.p.get(p.a), self.p.get(p.b)) else {
            return Test::Near {
                cos_positive: false,
            };
        };
        let (sine, cosine, m) = self.parts(pa, pb, p.spread);
        if !(sine.is_finite() && cosine.is_finite() && m.is_finite()) {
            return Test::Near {
                cos_positive: false,
            };
        }
        if cosine.hi < 0.0 || sine.lo > m || sine.hi < -m {
            Test::Clear
        } else {
            Test::Near {
                cos_positive: cosine.lo > 0.0,
            }
        }
    }
}

/// The radial order of every curve edge of `body` with two fins or more, the edges sharing
/// what is left of `budget` as the gaps do (74 R6).
pub(crate) fn run(
    body: &Brep,
    scope: Scope,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
    mut pass: Option<&mut crate::preview::Pass<'_>>,
) -> Result<Found, CheckError> {
    let zone = body.resolution().zone().mm();
    let contact = body.resolution().contact();
    let mut out = Found::default();
    let edges: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| e.fins().len() >= 2 && matches!(e.shape(), EdgeShape::Curve { .. }))
        .collect();
    let n = edges.len();
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let turns = Turns::new(&edges);
    for (i, edge) in edges.into_iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        // Ties with more fins can consult other boundaries of the faces.
        let reuse = pass.as_deref_mut().filter(|_| edge.fins().len() == 2);
        if let Some(known) = reuse.as_ref().and_then(|p| p.order(edge.id(), share)) {
            sub = known;
        } else {
            one(edge, zone, contact, scope, proofs, &mut sub, stop, &mut out, &turns);
        }
        if let Some(p) = reuse {
            p.keep_order(edge.id(), sub);
        }
        out.short |= sub.used() > share;
        hand_back(budget, &sub, stop)?;
    }
    Ok(out)
}

/// Charges `budget` with what an edge's certificate spent of its share `sub`, then asks `stop`:
/// the certificate ends at a set flag as at a spent share, so no answer is made of it, and its
/// work is told all the same.
fn hand_back(budget: &mut Budget, sub: &Budget, stop: &Stop) -> Result<(), CheckError> {
    // A share is at most what is left, so this charge fits.
    budget.record(sub.used().min(sub.limit()));
    stop.check().map_err(|_| CheckError::Cancelled)
}

/// Whether the angles of an edge's consecutive pairs, none tied, turn once about it
/// (always so with one pair, the two gaps of a two-fin edge).
fn turns_once(thetas: &[f64]) -> bool {
    if thetas.len() < 2 {
        return true;
    }
    let turn: f64 = thetas.iter().map(|&t| gap(t)).sum();
    (0.5 * TAU..1.5 * TAU).contains(&turn)
}

/// The counter-clockwise gap of a pair whose angle is `theta`.
fn gap(theta: f64) -> f64 {
    if theta > 0.0 { theta } else { theta + TAU }
}

/// Whether the fins may turn once about the edge, each angle's sign an estimate where its flag says
/// so (row PF6831): a ring out of order by those signs alone is not proved to be. An angle read
/// either way is a gap of `|theta|` or of a turn less that, so the sum goes from the least to the
/// most in steps of `TAU - 2 |theta|`, shorter than the turn [`turns_once`] takes it in, and one of
/// them falls there where the two ends lie either side of it.
fn may_turn_once(thetas: impl Iterator<Item = (f64, bool)>) -> bool {
    let (mut least, mut most) = (0.0, 0.0);
    for (theta, estimated) in thetas {
        if estimated {
            least += theta.abs();
            most += TAU - theta.abs();
        } else {
            least += gap(theta);
            most += gap(theta);
        }
    }
    least < 1.5 * TAU && most >= 0.5 * TAU
}

/// One edge's order into `out`; `contact` is the body's contact tolerance, which a tie is
/// read past ([`sections`]).
fn one(
    edge: Edge<'_>,
    zone: f64,
    contact: Length,
    scope: Scope,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
    turns: &Turns<'_>,
) {
    let id = edge.id();
    let Some(w) = Edgewise::with_turns(edge, zone, turns) else {
        let at = match edge.shape() {
            EdgeShape::Curve { interval, .. } => Ivl::new(interval.min(), interval.max()),
            EdgeShape::Collapsed => Ivl::from(0.0),
        };
        out.undecided.push(Undecided::RadialOrder {
            edge: id,
            at,
            why: Why::Enclosure,
        });
        return;
    };
    settle(&w, edge, zone, contact, scope, proofs, budget, stop, out);
}

/// The rest of [`one`], for the edge as `w` reads it.
fn settle(
    w: &Edgewise<'_>,
    edge: Edge<'_>,
    zone: f64,
    contact: Length,
    scope: Scope,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) {
    let id = edge.id();
    let two = w.pairs().len() == 1;
    // Each pair's angle, and whether an untied pair's was read by the lens rule, its sign then the
    // bends': the sections read every pair past the faces' band, whatever their directions.
    // Where the tie is read at one place alone (its order changes along the edge), that place; and
    // the pairs whose faces are not seen to part, whose order proves no fault.
    let (mut place, mut faint) = (None, Vec::new());
    let (thetas, by_lens): (Vec<f64>, bool) = if w.pairs().iter().any(|p| p.tied()) {
        // A two-fin fold is the contact classifier's; a tie among more fins is read past
        // the tangent faces' band where their sections allow, else not decided.
        if two {
            return;
        }
        // Faces whose sections change along the edge (a cone's on its ruling) are read by
        // how they bend off their shared tangent plane (PF3355, PF7645); a ball inscribed in a
        // torus's tube, along the meridian of contact, by the torus's side of the ball
        // (PF4414); a coil's wall and the cylinder it touches, along their helix, by the side
        // of the radius its profile bends to (PF7888).
        let read = sections::tie_angles(w, edge, zone, contact).map(|(angles, touch)| {
            if touch {
                faint = w.pairs().iter().map(|p| p.tied()).collect();
            }
            (angles, false)
        });
        let read = read.or_else(|| {
            let read = match sides::tie_angles(w, edge, zone, contact) {
                Some(read) => {
                    (place, faint) = (read.at, read.faint);
                    Some(read.angles)
                }
                None => ball::tie_angles(w, contact).or_else(|| coil::tie_angles(w, contact)),
            };
            read.map(|read| (read, true))
        });
        let Some(read) = read else {
            out.undecided.push(Undecided::RadialOrder {
                edge: id,
                at: w.interval(),
                why: Why::Tangent,
            });
            return;
        };
        read
    } else {
        (w.pairs().iter().map(|p| w.untied_theta(p)).collect(), true)
    };
    if !turns_once(&thetas) {
        // out of order by the sign an estimate gave a pair, and by nothing else: no proof of it
        // under any mode (row PF6831)
        let estimated =
            |p: &Pair| by_lens && (w.lens_theta(p)).is_some_and(|(_, lens)| lens.owed().is_some());
        if may_turn_once(
            thetas
                .iter()
                .zip(w.pairs())
                .enumerate()
                .map(|(k, (&t, p))| (t, estimated(p) || faint.get(k) == Some(&true))),
        ) {
            out.undecided.push(Undecided::RadialOrder {
                edge: id,
                at: w.interval(),
                why: Why::Tangent,
            });
            return;
        }
        let s = place.unwrap_or(0.5 * (w.lo + w.hi));
        out.list.push(Finding::RadialOrder {
            edge: id,
            fins: None,
            at: Ivl::from(s),
        });
        return;
    }
    // an order read by an estimated lens owes its proof under every mode (row PF6831); a pair
    // within its spread was certified above by its faces' sections, or the edge left undecided
    out.unchecked.extend(w.lens_owed().map(|owed| (id, owed)));
    // A tied pair's order holds along the whole line edge: its faces' sections are the same at
    // every point of it ([`sections`]), or the difference of their bends is linear along it and
    // has one sign at both ends, or the plane supports the whole cone up to its apex
    // ([`sides`]), or they are a ball and its torus ([`ball`]). The others are certified.
    let ask: Vec<usize> = (0..w.pairs().len())
        .filter(|&k| {
            w.pairs()
                .get(k)
                .is_some_and(|p| !p.tied() && w.lens_theta(p).is_none())
        })
        .collect();
    // The bound site RadialOrderAtPoint (row PF4440, Owed 242, as CrossPairs): a per-feature
    // check under Defer or Sample reads the order at the pin's one point
    // (`sampled::radial_order_at_point`); every other check certifies it over the whole edge.
    let (verdict, stamp) = proofs
        .fork_bound_when(
            BoundSite::RadialOrderAtPoint,
            &mut *budget,
            (w, ask.as_slice()),
            |_, _| Ok(scope == Scope::Feature),
            |budget, (w, ask)| Ok(w.certify(ask, budget, stop)),
            |_, lic, (w, ask)| crate::sampled::radial_order_at_point(lic, w, ask),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
        .into_parts();
    // the edge is listed owed, by the stamp's kind: the check reads, it records nothing on
    // the body
    if let Some(Basis::Deferred { owed }) = stamp.into_basis() {
        out.unchecked.push((id, owed));
    }
    match verdict {
        Verdict::Kept => {}
        Verdict::Swapped { fins, at } => out.list.push(Finding::RadialOrder {
            edge: id,
            fins: Some(fins),
            at,
        }),
        Verdict::Open { at, why } => {
            out.undecided
                .push(Undecided::RadialOrder { edge: id, at, why });
        }
    }
}

/// Whether a pair's angle read `mid` at the middle and `at` at the pin's point, both in
/// `(-pi, pi]`, has passed through zero between the two: both outside `spread`, of opposite
/// signs, the shorter way between them through zero. A change of sign through `pi` (two faces
/// leaving nearly opposite, as along a smooth edge) is no crossing.
pub(crate) fn crossed(mid: f64, at: f64, spread: f64) -> bool {
    at.abs() > spread
        && mid.abs() > spread
        && at.signum() != mid.signum()
        && at.abs() + mid.abs() < core::f64::consts::PI
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::interval::Ivl;
    use scx_testkit::bodies::{Kind, generate};

    use super::kinked::{self, Cfg};
    use super::{Edgewise, ball_normal_about_axis, bends, crossed, kinks, smooth_normal};

    /// Row PF6831: a sheet that leaves an edge a thousandth of a radian behind a plane and bends past
    /// it, listed before the plane: a ring out of order by the bends alone. On a cylinder that is
    /// proved, and found; where the bends are an estimate it is undecided, under every mode. A ring
    /// that is out of order whichever way that pair lies is found all the same.
    #[test]
    fn a_ring_out_of_order_by_an_estimated_lens_is_undecided() {
        use super::{Finding, Found, Pair, Proofs, Scope, Undecided, Why, settle};
        use core::f64::consts::TAU;
        let body = kinked::finish(generate(Kind::Touching, 0, 1).unwrap().draft);
        let edge = body.edges().find(|e| e.fins().len() == 4).unwrap();
        let zone = body.resolution().zone().mm();
        let read = |angles: [f64; 4], quadric, proofs| {
            let mut w = Edgewise::new(edge, zone).unwrap();
            for (leg, bend) in w.legs.iter_mut().zip([1.0, 0.0, 0.0, 0.0]) {
                leg.leave.bend = bend;
                leg.leave.kmax = bend;
                leg.leave.quadric = if bend == 0.0 { Some(0.0) } else { quadric };
            }
            w.pairs = (0..4)
                .map(|a| {
                    let b = (a + 1) % 4;
                    let theta = angles[b] - angles[a];
                    let theta = theta - TAU * (theta / TAU).round();
                    Pair {
                        a,
                        b,
                        theta,
                        spread: 1e-5,
                    }
                })
                .collect();
            let mut out = Found::default();
            let mut budget = Budget::unlimited();
            let contact = scx_num::units::Length::from_mm(zone);
            settle(
                &w,
                edge,
                zone,
                contact,
                Scope::Full,
                proofs,
                &mut budget,
                &Stop::new(),
                &mut out,
            );
            let found = (out.list.iter()).any(|f| matches!(f, Finding::RadialOrder { .. }));
            let open = (out.undecided.iter()).any(|u| {
                matches!(
                    u,
                    Undecided::RadialOrder {
                        why: Why::Tangent,
                        ..
                    }
                )
            });
            (found, open)
        };
        // the sheet, the plane, and two more
        let ring = [0.0, 1e-3, 2.0, 4.0];
        let worse = [0.0, 1e-3, 4.0, 2.0];
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            assert_eq!(read(ring, Some(0.0), proofs), (true, false), "{proofs:?}");
            assert_eq!(read(ring, None, proofs), (false, true), "{proofs:?}");
            for quadric in [Some(0.0), None] {
                assert_eq!(read(worse, quadric, proofs), (true, false), "{proofs:?}");
            }
        }
    }

    /// PF7645: faces that part by less than the contact tolerance inside their trims are ordered by
    /// their curvatures, a convention, and a ring listed the other way round is not proved wrong by
    /// it, however far the uses' bounds let the first step go. Faces that part by more are found,
    /// and so is a ring that the other fins alone put out of order.
    #[test]
    fn a_tie_read_as_touching_proves_no_fault() {
        use super::{Finding, Found, Pair, Proofs, Scope, Undecided, Why, sections, settle};
        use super::{Length, TAU, Vec3, turns_once};
        use core::f64::consts::FRAC_PI_2;
        use scx_brep::EdgeShape;
        use scx_curve::{Curve2, Line, Line2};
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector2d::{Point2, Vec2};
        use scx_num::vector3d::Point3;
        use scx_surface::{Cylinder, Plane, Surface};

        let body = kinked::finish(generate(Kind::Touching, 0, 1).unwrap().draft);
        let edge = body.edges().find(|e| e.fins().len() == 4).unwrap();
        let zone = body.resolution().zone().mm();
        let contact = Length::from_mm(zone);
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("a curve edge");
        };
        let end = curve.point(interval.max());
        let t = (end - curve.point(interval.min())).normalized().unwrap();
        let t = t.as_vec();
        let n = t.cross(Vec3::new(0.3, 0.5, 0.7)).normalized().unwrap();
        let n = n.as_vec();
        // A wall through the line leaving along `n x t`, bent toward `-n` with radius `r` (flat
        // for `None`), `off` along `n`; a flat one leaving along `n` or `-n`.
        let wall = |p: Point3, r: Option<f64>, off: f64| match r {
            Some(r) => {
                let frame = Frame::new(p + n * (off - r), t, n).unwrap();
                Surface::Cylinder(Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
            }
            None => Surface::Plane(Plane::new(Frame::new(p + n * off, n, t).unwrap())),
        };
        let square = |p: Point3, side: f64| {
            Surface::Plane(Plane::new(Frame::new(p, t.cross(n) * side, t).unwrap()))
        };
        let curved = |s: &Surface| {
            let along = if matches!(s, Surface::Cylinder(_)) {
                Vec2::new(0.0, 1.0)
            } else {
                Vec2::new(1.0, 0.0)
            };
            Curve2::Line(Line2::new(Point2::new(0.0, 0.0), along).unwrap())
        };
        // the first two fins' walls, the angles of the others, how far in from the edge's end, and
        // each use's bound: whether read as touching and in order, found, and left open
        let read = |walls: [(Option<f64>, f64); 2], rest: &[f64], out: f64, lift: f64| {
            let p = end - t * out;
            let line = Curve::Line(Line::new(p, t).unwrap());
            let mut faces: Vec<Surface> = (walls.iter()).map(|&(r, off)| wall(p, r, off)).collect();
            faces.extend(rest.iter().map(|&a| square(p, a.signum())));
            let pcs: Vec<Curve2> = faces.iter().map(curved).collect();
            let mut w = Edgewise::new(edge, zone).unwrap();
            (w.curve, w.lo, w.hi) = (&line, -0.5 * out, 0.5 * out);
            w.legs.truncate(faces.len());
            for (leg, (surface, pc)) in w.legs.iter_mut().zip(faces.iter().zip(&pcs)) {
                (leg.surface, leg.pc, leg.sense) = (surface, pc, Ivl::from(1.0));
                leg.lift = lift;
            }
            let angles = [&[0.0, 0.0], rest].concat();
            w.pairs = (0..angles.len())
                .map(|a| {
                    let b = (a + 1) % angles.len();
                    let theta = angles[b] - angles[a];
                    Pair {
                        a,
                        b,
                        theta: theta - TAU * (theta / TAU).round(),
                        spread: 1e-5,
                    }
                })
                .collect();
            let how = sections::tie_angles(&w, edge, zone, contact)
                .map(|(angles, touch)| (touch, turns_once(&angles)));
            let (mut out, mut budget) = (Found::default(), Budget::unlimited());
            settle(
                &w,
                edge,
                zone,
                contact,
                Scope::Full,
                Proofs::Prove,
                &mut budget,
                &Stop::new(),
                &mut out,
            );
            let found = (out.list.iter()).any(|f| matches!(f, Finding::RadialOrder { .. }));
            let open = (out.undecided.iter()).any(|u| {
                matches!(
                    u,
                    Undecided::RadialOrder {
                        why: Why::Tangent,
                        ..
                    }
                )
            });
            (how, found, open)
        };
        let (touch, right, wrong) = (true, true, false);
        let third = [FRAC_PI_2];
        // radii 10 and 10.001 part by 1.25e-8 over 0.05; the tighter one's start 1e-6 out turns
        // their true order round, which the convention does not see
        for off in [0.0, 1e-6] {
            let (tight, slack) = ((Some(10.0), off), (Some(10.001), 0.0));
            for lift in [zone, 1e-3, 1e-2] {
                let (how, found, _) = read([slack, tight], &third, 0.05, lift);
                assert!(!found, "{off} {lift}: {how:?}");
                let (how, found, _) = read([tight, slack], &third, 0.05, lift);
                assert!(!found, "{off} {lift}: {how:?}");
            }
            let got = read([tight, slack], &third, 0.05, 1e-2);
            assert_eq!(got.0, Some((touch, right)), "{off}");
            assert!(!got.2, "{off}");
            let got = read([slack, tight], &third, 0.05, 1e-2);
            assert_eq!(got, (Some((touch, wrong)), false, true), "{off}");
        }
        // the plane 1e-8 inside a cylinder of 1 that ends 1e-3 out
        let (round, flat) = ((Some(1.0), 0.0), (None, -1e-8));
        let got = read([round, flat], &third, 1.05e-3, zone);
        assert!(got.0 == Some((touch, right)) && !got.1 && !got.2, "{got:?}");
        let got = read([flat, round], &third, 1.05e-3, zone);
        assert_eq!(got, (Some((touch, wrong)), false, true));
        // seen past the tolerance apart: 1.2e-4 at 0.05
        let (tight, slack) = ((Some(5.0), 0.0), (Some(10.0), 0.0));
        let got = read([tight, slack], &third, 0.05, zone);
        assert!(got.0 == Some((false, right)) && !got.1 && !got.2, "{got:?}");
        let got = read([slack, tight], &third, 0.05, zone);
        assert_eq!(got, (Some((false, wrong)), true, false));
        // two more fins the wrong way round, whichever way the tie lies
        let (tight, slack) = ((Some(10.0), 0.0), (Some(10.001), 0.0));
        for walls in [[tight, slack], [slack, tight]] {
            let got = read(walls, &[-FRAC_PI_2, FRAC_PI_2], 0.05, 1e-2);
            assert_eq!(got, (Some((touch, wrong)), true, false));
        }
    }

    /// PF10801 (#656): a plane on a cone along its seam ruling, up to the tip. The faces' own order
    /// round it is kept, and none of the five others here is: found where the two part by more than
    /// the contact tolerance, else left open. The faces are right in all of them, only their order
    /// is changed. So for steep, flat and tiny cones, the
    /// tip at either end, a cone as wide at its foot as it is high, the plane's normal either way,
    /// and the plane tilted within the contact tolerance over the ruling. The edge's line may stand
    /// off the ruling, along the normal or across, its accuracy stating how far: at thirty times
    /// the contact tolerance the order is left open. So it is where the plane leaves the tip and the
    /// line leaves the ruling, each by less than the tolerance and the line's end by more off the
    /// plane, and is read where that end is within it.
    #[test]
    fn four_fins_put_out_of_order_round_a_ruling_to_the_tip_are_not_kept() {
        use super::{Finding, Found, Leg, Pair, Proofs, Scope, settle, sides};
        use scx_curve::{Curve2, Line, Line2};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_num::vector3d::{Point3, Vec3};
        use scx_nurbs::Approach;
        use scx_surface::{Plane, Surface};
        use scx_testkit::bodies::made::cone;

        let mm = Length::from_mm;
        let doc = Document::default();
        let mut found_wrong = 0;
        for (r, h) in [
            (5.0, 10.0),
            (1.0, 1.0),
            (0.01, 0.02),
            (0.002, 0.002),
            (10.0, 1.0),
            (0.5, 100.0),
            (500.0, 1000.0),
        ] {
            for tip_first in [true, false] {
                let radii = if tip_first { [0.0, r] } else { [r, 0.0] };
                let at = Frame::new(
                    Point3::new(3.0, -2.0, 1.0),
                    Vec3::new(1.0, 2.0, 3.0),
                    Vec3::X,
                );
                let body = cone(&at.unwrap(), radii.map(mm), mm(h), &doc).unwrap().body;
                let straight = |e: &scx_brep::Edge<'_>| {
                    matches!(
                        e.shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                };
                let edge = body.edges().find(straight).unwrap();
                let contact = body.resolution().contact();
                let zone = body.resolution().zone().mm();
                let seam = Edgewise::new(edge, zone).unwrap();
                let (lo, hi) = (seam.lo, seam.hi);
                let mid = 0.5 * (lo + hi);
                let tan = seam
                    .curve
                    .tangent_dir(mid, Approach::Above)
                    .unwrap()
                    .as_vec();
                let out = seam.legs[0]
                    .surface
                    .normal(seam.legs[0].pc.point(mid), [Approach::Above; 2])
                    .unwrap()
                    .as_vec();
                let foot = seam.curve.point(lo);
                let speed = (seam.curve.point(hi) - foot).length() / (hi - lo);
                let c = contact.mm();
                let lines = [
                    (0.0, out),
                    (0.3 * c, out),
                    (-0.3 * c, out),
                    (0.3 * c, out.cross(tan)),
                    (30.0 * c, out),
                    (-30.0 * c, out),
                    (30.0 * c, out.cross(tan)),
                    (0.06 * c, out),
                    (-0.06 * c, out),
                ]
                .map(|(off, way)| {
                    let line = Line::new(seam.curve.point(0.0) + way * off, tan * speed);
                    (off, Curve::Line(line.unwrap()))
                });
                let mut tilts = vec![0.0, 1e-9, -1e-9];
                // the plane leaves the tip by nearly the contact tolerance, and the line both
                let long = speed * (hi - lo);
                if !tip_first && r == 5.0 {
                    tilts.extend([0.985, -0.985, 0.9, -0.9].map(|share| share * c / long));
                }
                for flip in [1.0, -1.0] {
                    for tilt in tilts.iter().copied() {
                        let m = (out + tan * tilt).normalized().unwrap().as_vec() * flip;
                        let plane = Surface::Plane(Plane::new(Frame::new(foot, m, tan).unwrap()));
                        let pc = Curve2::Line(
                            Line2::new(Point2::new(-speed * lo, 0.0), Vec2::new(speed, 0.0))
                                .unwrap(),
                        );
                        // the ring of the four fins, the plane's added to the seam's two
                        let ring = |order: [usize; 4]| {
                            let mut w = Edgewise::new(edge, zone).unwrap();
                            for sense in [1.0, -1.0] {
                                let leave = scx_brep::radial_tie::Leave {
                                    bend: 0.0,
                                    kmax: 0.0,
                                    quadric: Some(0.0),
                                };
                                w.legs.push(Leg {
                                    fin: w.legs[0].fin,
                                    surface: &plane,
                                    pc: &pc,
                                    sense: Ivl::from(sense),
                                    spread: w.legs[0].spread,
                                    leave,
                                    stalled: false,
                                    lift: w.legs[0].lift,
                                });
                            }
                            let mut legs: Vec<_> = w.legs.drain(..).map(Some).collect();
                            w.legs = order.map(|k| legs[k].take().unwrap()).into();
                            let dirs: Vec<Vec3> = (w.legs.iter())
                                .map(|l| {
                                    let n = l.surface.normal(l.pc.point(mid), [Approach::Above; 2]);
                                    n.unwrap().as_vec().cross(tan) * l.sense.lo
                                })
                                .collect();
                            let from = |a: Vec3, b: Vec3| {
                                scx_num::fmath::atan2(a.cross(b).dot(tan), a.dot(b))
                            };
                            w.pairs = (0..4)
                                .map(|a| {
                                    let b = (a + 1) % 4;
                                    Pair {
                                        a,
                                        b,
                                        theta: from(dirs[a], dirs[b]),
                                        spread: w.legs[a].spread + w.legs[b].spread,
                                    }
                                })
                                .collect();
                            w
                        };
                        // The cone lies on the -out side: from the plane's fin along `d` round by
                        // `-out` the cone's fin along `d`, its fin along `-d`, the plane's.
                        let w = ring([0, 1, 2, 3]);
                        let d = out.cross(tan);
                        let along = |k: usize| {
                            let l = &w.legs[k];
                            let n = l.surface.normal(l.pc.point(mid), [Approach::Above; 2]);
                            (n.unwrap().as_vec().cross(tan) * l.sense.lo).dot(d) > 0.0
                        };
                        let of = |from: [usize; 2], way| {
                            from.into_iter().find(|&k| along(k) == way).unwrap()
                        };
                        // `d` turned a quarter about `tan` is `out`, so counter-clockwise from the
                        // plane's fin along `-d` comes `-out`
                        let kept = [
                            of([2, 3], false),
                            of([0, 1], false),
                            of([0, 1], true),
                            of([2, 3], true),
                        ];
                        for p in [
                            [0, 1, 2, 3],
                            [0, 1, 3, 2],
                            [0, 2, 1, 3],
                            [0, 2, 3, 1],
                            [0, 3, 1, 2],
                            [0, 3, 2, 1],
                        ] {
                            for (off, line) in &lines {
                                let leaves = tilt.abs() > 1e-8;
                                let slight = off.abs() == 0.06 * c;
                                if leaves != slight || (leaves && off.signum() != tilt.signum()) {
                                    continue;
                                }
                                let what = format!("{r} {h} {tip_first} {flip} {tilt} {off} {p:?}");
                                let mut w = ring(p.map(|k| kept[k]));
                                if *off != 0.0 {
                                    w.curve = line;
                                    for leg in &mut w.legs {
                                        leg.lift = leg.lift.max(off.abs()).max(2.0 * c);
                                    }
                                }
                                for proofs in [Proofs::Prove, Proofs::Sample] {
                                    let mut out = Found::default();
                                    let mut budget = Budget::unlimited();
                                    settle(
                                        &w,
                                        edge,
                                        zone,
                                        contact,
                                        Scope::Full,
                                        proofs,
                                        &mut budget,
                                        &Stop::new(),
                                        &mut out,
                                    );
                                    let found = (out.list.iter())
                                        .any(|f| matches!(f, Finding::RadialOrder { .. }));
                                    let open = !out.undecided.is_empty();
                                    if p == [0, 1, 2, 3] {
                                        let read = sides::tie_angles(&w, edge, zone, contact);
                                        assert!(!found, "{what}: {read:?}");
                                        if leaves {
                                            // 1.045 of the tolerance off the plane at the tip, or 0.96
                                            let far = (tilt * long + off).abs() > c;
                                            assert_eq!(open, far, "{what}: {read:?}");
                                        }
                                        assert!(!open || *off != 0.0, "{what}: {read:?}");
                                        assert!(open || off.abs() < c, "{what}: {read:?}");
                                    } else {
                                        assert!(found || open, "{what}: a changed order is kept");
                                        found_wrong += usize::from(found);
                                        assert!(found || r < 0.1 || *off != 0.0, "{what}: open");
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(found_wrong > 0);
    }

    /// Row PF6831: beside a cone and a cylinder touching along the edge, whose tie is read by their
    /// sides ([`super::sides`]), a sheet a thousandth of a radian behind a plane that bends past it
    /// is read by its bends all the same: listed before the plane it is out of order, by a proof on a
    /// cylinder and by an estimate on a surface of no known form. By its directions it was in order.
    #[test]
    fn a_lens_beside_a_tie_is_read_by_its_bends() {
        use super::{Finding, Found, Pair, Proofs, Scope, Undecided, Why, settle, sides};
        use scx_curve::{Curve2, Line, Line2};
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_num::vector3d::{Point3, Vec3};
        use scx_surface::{Cone, Cylinder, Surface};

        let body = kinked::finish(generate(Kind::Touching, 0, 1).unwrap().draft);
        let edge = body.edges().find(|e| e.fins().len() == 4).unwrap();
        let zone = body.resolution().zone().mm();
        // the ruling through (0, 4, 0) of a cone of radius 4 to 1 over a height of 6, and a
        // cylinder outside it on that ruling
        let axis = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let slope = -scx_num::fmath::atan(0.5);
        let cone = Cone::new(axis, Length::from_mm(4.0), slope, Sense::Forward).unwrap();
        let s5 = 5.0f64.sqrt();
        let along = Vec3::new(0.0, -1.0 / s5, 2.0 / s5);
        let out = Vec3::new(0.0, 2.0 / s5, 1.0 / s5);
        let start = Point3::new(0.0, 4.0, 0.0);
        let frame = Frame::new(start + out, along, out).unwrap();
        let cylinder = Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let (cone, cylinder) = (Surface::Cone(cone), Surface::Cylinder(cylinder));
        let line = Curve::Line(Line::new(start, along).unwrap());
        let ruling =
            |u: f64| Curve2::Line(Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        let on_cone = ruling(0.25);
        let on_cylinder = ruling(0.5);
        for (quadric, says) in [(Some(0.0), (true, false)), (None, (false, true))] {
            let mut w = Edgewise::new(edge, zone).unwrap();
            (w.curve, w.lo, w.hi) = (&line, 1.0, 4.0);
            for (leg, (surface, pc)) in
                (w.legs.iter_mut()).zip([(&cone, &on_cone), (&cylinder, &on_cylinder)])
            {
                (leg.surface, leg.pc, leg.sense) = (surface, pc, Ivl::from(1.0));
            }
            for (leg, bend) in w.legs.iter_mut().skip(2).zip([1.0, 0.0]) {
                (leg.leave.bend, leg.leave.kmax) = (bend, bend);
                leg.leave.quadric = if bend == 0.0 { Some(0.0) } else { quadric };
            }
            w.pairs = [0.0, 2.0, 1e-3, -2.001]
                .into_iter()
                .enumerate()
                .map(|(a, theta)| Pair {
                    a,
                    b: (a + 1) % 4,
                    theta,
                    spread: 1e-5,
                })
                .collect();
            let contact = Length::from_mm(zone);
            let read = sides::tie_angles(&w, edge, zone, contact).unwrap().angles;
            assert_eq!(read, [1e-5, 2.0, -1e-3, -2.001], "{quadric:?}");
            let (mut out, mut budget) = (Found::default(), Budget::unlimited());
            settle(
                &w,
                edge,
                zone,
                contact,
                Scope::Full,
                Proofs::Prove,
                &mut budget,
                &Stop::new(),
                &mut out,
            );
            let found = (out.list.iter()).any(|f| matches!(f, Finding::RadialOrder { .. }));
            let open = (out.undecided.iter()).any(|u| {
                let Undecided::RadialOrder { why, .. } = u else {
                    return false;
                };
                *why == Why::Tangent
            });
            assert_eq!((found, open), says, "{quadric:?}");
        }
    }

    /// PF4171: the ball's normal box over a band of latitude about a pole
    /// ([`ball_normal_about_axis`]) holds `sense (p - o)` at every point of the band, the
    /// direction of the ball's unit normal there ([`scx_surface::Sphere::normal`]), poles
    /// included, in a far frame and both senses.
    #[test]
    fn a_balls_normal_about_its_axis_holds_the_normal_of_the_band() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector2d::Point2;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_surface::{Sphere, Surface};
        let z = Vec3::new(0.3, -0.5, 0.81);
        let z = z * (1.0 / z.length());
        let x = Vec3::new(0.0, 0.0, 1.0).cross(z);
        let x = x * (1.0 / x.length());
        let o = Point3::new(731.3, -412.7, 255.9);
        let frame = Frame::new(o, z, x).unwrap();
        let r = 0.5;
        let mut asked = 0;
        for sense in [Sense::Forward, Sense::Reversed] {
            let sphere = Sphere::new(frame, Length::from_mm(r), sense).unwrap();
            let surface = Surface::Sphere(sphere);
            for (lo, hi) in [(0.999, 1.0), (0.0, 4e-5), (0.4, 0.6)] {
                let b = ball_normal_about_axis(&surface, &sphere, Ivl::new(lo, hi)).unwrap();
                for i in 0..=16 {
                    for j in 0..=8 {
                        let uv =
                            Point2::new(f64::from(i) / 16.0, lo + (hi - lo) * f64::from(j) / 8.0);
                        let n = sphere.normal(uv).as_vec() * r;
                        let slack = 1e-9;
                        for (c, w) in [(b.x, n.x), (b.y, n.y), (b.z, n.z)] {
                            assert!(
                                c.lo - slack <= w && w <= c.hi + slack,
                                "{sense:?} band [{lo}, {hi}] at {uv:?}: {w} not in {c:?}"
                            );
                        }
                        asked += 1;
                    }
                }
            }
        }
        assert!(asked > 100, "{asked}");
    }

    /// `S` of pair `k` at the one parameter `s`.
    fn sine_at(w: &Edgewise<'_>, k: usize, s: f64) -> Ivl {
        let p = w.pairs[k];
        let at = w
            .enclose(s, s, &[k], &mut Budget::unlimited())
            .ok()
            .unwrap();
        at.parts(at.p[p.a], at.p[p.b], p.spread).0
    }

    /// PF2437: the first-order term `dS/ds` ([`Edgewise::slope`]) over a piece holds the
    /// difference quotient of `S` between the piece's ends (the mean value theorem), on
    /// every pair of every curve edge of a cylinder, a sphere and a torus body, so its sign
    /// is a sound reading of which way the pair's angle moves.
    #[test]
    fn a_pairs_slope_holds_its_difference_quotient() {
        let mut asked = 0;
        for kind in [Kind::Cylinder, Kind::Sphere, Kind::Torus] {
            let body = generate(kind, 1, 2)
                .unwrap()
                .draft
                .finish(&Document::default())
                .map_err(|u| u.cause)
                .unwrap()
                .0;
            let zone = body.resolution().zone().mm();
            for edge in body.edges().filter(|e| e.fins().len() >= 2) {
                let Some(w) = Edgewise::new(edge, zone) else {
                    continue;
                };
                for k in 0..w.pairs.len() {
                    for f in [0.1, 0.37, 0.8] {
                        let a = w.lo + f * (w.hi - w.lo);
                        let b = a + 1e-3 * (w.hi - w.lo);
                        let Some((slope, _)) = w.slope(w.pairs[k], a, b, &mut Budget::unlimited())
                        else {
                            continue;
                        };
                        let q = (sine_at(&w, k, b) - sine_at(&w, k, a)) / Ivl::from(b - a);
                        assert!(
                            q.lo <= slope.hi && slope.lo <= q.hi,
                            "{kind:?} {:?} pair {k}: quotient {q:?} slope {slope:?}",
                            edge.id()
                        );
                        asked += 1;
                    }
                }
            }
        }
        assert!(asked > 20, "{asked}");
    }

    fn cubic(knots: Vec<f64>) -> Curve {
        let n = knots.len() - 4;
        let pts = (0..n).map(|i| [i as f64, 0.0, 0.0]).collect();
        through(knots, pts)
    }

    fn through(knots: Vec<f64>, pts: Vec<[f64; 3]>) -> Curve {
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap(),
        ))
    }

    /// A cubic is `C^0` across a knot of multiplicity 3 and `C^1` or smoother across one of
    /// 2 or 1: only the first can be kinks, only those strictly inside the interval, and
    /// only where the derivative does jump (the left and right control legs differ).
    #[test]
    fn kinks_are_the_knots_where_the_derivative_jumps() {
        let c = cubic(vec![
            0., 0., 0., 0., 0.5, 1., 1., 1., 2., 2., 2.5, 3., 3., 3., 3.,
        ]);
        assert_eq!(kinks(&c, 0.0, 3.0), vec![1.0]);
        assert_eq!(kinks(&c, 1.0, 3.0), Vec::<f64>::new());
        let knots = vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.];
        // Bezier spans with a corner at each inner knot: legs (1, 0) in, (0, 1) out at 1,
        // (0, 1) in, (2, 1) out at 2.
        let corners = through(
            knots.clone(),
            [
                [0., 0.],
                [1., 0.],
                [2., 0.],
                [3., 0.],
                [3., 1.],
                [3., 2.],
                [3., 3.],
                [5., 4.],
                [7., 5.],
                [9., 6.],
            ]
            .map(|[x, y]| [x, y, 0.0])
            .to_vec(),
        );
        assert_eq!(kinks(&corners, 0.0, 3.0), vec![1.0, 2.0]);
        assert_eq!(kinks(&corners, 0.0, 1.5), vec![1.0]);
        // The same knots on points evenly spaced along a line: every leg is (1, 0), the
        // derivative is continuous, and no knot is a kink (a traced edge's Bezier spans).
        assert_eq!(kinks(&cubic(knots), 0.0, 3.0), Vec::<f64>::new());
    }

    /// Rational Bezier spans of a parabola's Hermite pieces, `n` spans `h` long (`h` a
    /// power of two), the whole moved by `o`. Each junction `J` is placed first (rounded to
    /// its place) and its two inner neighbours at `J -+ (h / 2) T`, `T = (1, t / 4, 0)`,
    /// which is exact; with the inner weights both 0.9, the legs into and out of `J` are
    /// equal, so the curve is exactly `C^1` at its knots wherever it sits, as a traced
    /// blend rail is.
    fn hermite(n: usize, h: f64, o: [f64; 3]) -> Curve {
        let mut knots = vec![0.0; 4];
        for m in 1..n {
            knots.extend([m as f64; 3]);
        }
        knots.extend([n as f64; 4]);
        let junction = |m: usize| {
            let t = m as f64 * h;
            let j = [t + o[0], 0.125 * t * t + o[1], o[2]];
            let l = [0.5 * h, 0.125 * h * t, 0.0];
            (j, l)
        };
        let mut pts = Vec::new();
        let mut weights = Vec::new();
        for m in 0..n {
            let (j0, l0) = junction(m);
            let (j1, l1) = junction(m + 1);
            if m == 0 {
                pts.push(j0);
                weights.push(1.0);
            }
            pts.push([j0[0] + l0[0], j0[1] + l0[1], j0[2]]);
            pts.push([j1[0] - l1[0], j1[1] - l1[1], j1[2]]);
            pts.push(j1);
            weights.extend([0.9, 0.9, 1.0]);
        }
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, Some(weights)).unwrap(),
        ))
    }

    /// `MR1v`: a smooth knot is smooth wherever the curve sits. In place and a million out
    /// the Hermite junctions are no kinks (the jet, its weighted points summed about the
    /// origin, read the far ones as jumps), and the legs' derivatives are the jet's in place.
    #[test]
    fn smooth_knots_stay_smooth_far_out() {
        let n = 40;
        let near = hermite(n, 1.0 / 64.0, [0.0; 3]);
        let far = hermite(n, 1.0 / 64.0, [1.0e6 / 3.0, -1.0e6, 1.0e6 + 0.1]);
        let top = n as f64;
        assert_eq!(kinks(&near, 0.0, top), Vec::<f64>::new());
        assert_eq!(kinks(&far, 0.0, top), Vec::<f64>::new());
        let Curve::Nurbs(c) = &near else {
            unreachable!()
        };
        for m in 1..n {
            let k = m as f64;
            let (below, above) = super::legs(c, k, 3 * m + 1).unwrap();
            let (_, [jb]) = c.jet::<1>(k, scx_nurbs::Approach::Below).unwrap();
            let (_, [ja]) = c.jet::<1>(k, scx_nurbs::Approach::Above).unwrap();
            for i in 0..3 {
                assert!((below[i] - jb[i]).abs() <= 1e-12, "{m} {below:?} {jb:?}");
                assert!((above[i] - ja[i]).abs() <= 1e-12, "{m} {above:?} {ja:?}");
            }
        }
        // A corner far out is still a kink: bend the legs out of one junction.
        let Curve::Nurbs(f) = &far else {
            unreachable!()
        };
        let mut pts = f.points().to_vec();
        pts[3 * 7 + 1][2] += 0.001;
        let bent = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(3, f.knots().to_vec()).unwrap(),
                pts,
                f.weights().map(<[f64]>::to_vec),
            )
            .unwrap(),
        ));
        assert_eq!(kinks(&bent, 0.0, top), vec![7.0]);
    }

    /// A spline's runs are cut where its control polygon has turned past half a turn
    /// (`PF1727`): the unit circle as four rational quarter arcs turns a quarter at each
    /// square corner, so it is cut once, half way; twice round (a helix's path row is the
    /// same arcs, lifted) it is cut every half turn; a line is not cut.
    #[test]
    fn bends_cut_a_spline_every_half_turn_of_its_polygon() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let circle = |turns: usize| {
            let corners = [
                [1., 0.],
                [1., 1.],
                [0., 1.],
                [-1., 1.],
                [-1., 0.],
                [-1., -1.],
                [0., -1.],
                [1., -1.],
            ];
            let mut pts = Vec::new();
            let mut weights = Vec::new();
            let mut knots = vec![0.0; 3];
            for q in 0..4 * turns {
                let [a, b] = [corners[(2 * q) % 8], corners[(2 * q + 1) % 8]];
                pts.push([a[0], a[1], q as f64]);
                pts.push([b[0], b[1], q as f64 + 0.5]);
                weights.extend([1.0, w]);
                if q > 0 {
                    knots.extend([q as f64; 2]);
                }
            }
            pts.push([1.0, 0.0, (4 * turns) as f64]);
            weights.push(1.0);
            knots.extend([(4 * turns) as f64; 3]);
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, Some(weights)).unwrap(),
            ))
        };
        let helix = circle(20);
        for span in 0..80 {
            let a = f64::from(span);
            assert!(bends(&helix, a, a + 1.0).is_empty());
            assert!(bends(&helix, a + 0.25, a + 0.75).is_empty());
        }
        if let Curve::Nurbs(n) = &helix {
            let shared = super::Prefix::new();
            assert!(super::from_prefix(n, 2., 3., Some(&shared)).is_empty());
            assert!(shared.get().is_none());
            for (lo, hi) in [(40., 44.), (1.25, 55.8), (0., 80.), (28., 30.), (71., 79.)] {
                assert_eq!(
                    super::from_prefix(n, lo, hi, Some(&shared)),
                    bends(&helix, lo, hi)
                );
            }
            assert!(shared.get().is_some());
        }
        assert_eq!(bends(&helix, 40.0, 44.0), vec![42.0]);
        assert_eq!(bends(&circle(1), 0.0, 4.0), vec![2.0]);
        assert_eq!(bends(&circle(3), 0.0, 12.0), vec![2.0, 4.0, 6.0, 8.0, 10.0]);
        assert_eq!(bends(&circle(3), 1.0, 5.0), vec![3.0]);
        let line = through(
            vec![0., 0., 0., 0., 1., 1., 1., 1.],
            (0..4).map(|i| [f64::from(i), 0.0, 0.0]).collect(),
        );
        assert!(bends(&line, 0.0, 1.0).is_empty());
    }

    /// weld-review-5 F1: the centred form ([`Edgewise::centred`]) reads `S` by the mean value
    /// theorem, so it holds `S` only where `S` is continuous over the piece. On a block edge
    /// whose bumped faces cross along it ([`kinked`]), one face reparameterised along the edge
    /// with a knot of full multiplicity (`G^1`, its partial along the edge jumping, so its
    /// normal's length and `S` jump there; 24 of 252 pieces of a flat 90° edge missed `S`
    /// before the fix), every dyadic piece the form is asked on ([`smooth_normal`] for both
    /// fins) holds `S` at 63 points inside it, and the pieces across the knot line are
    /// declined. Without the knot nothing is declined.
    #[test]
    fn the_centred_form_is_asked_only_where_it_holds_s() {
        let b = kinked::finish(generate(Kind::Block, 0, 1).unwrap().draft);
        let edges: Vec<_> = b
            .edges()
            .filter(|e| {
                matches!(e.shape(), scx_brep::EdgeShape::Curve { .. }) && e.fins().len() == 2
            })
            .map(scx_brep::Edge::id)
            .take(4)
            .collect();
        let configs = [
            (0.0, None),
            (0.0, Some((0.1, 0.5))),
            (110.0, None),
            (110.0, Some((0.1, 0.5))),
            (110.0, Some((0.3, 0.7))),
            (110.0, Some((0.5, 0.02))),
        ];
        for (k, kink) in configs {
            let (mut asked, mut declined) = (0, 0);
            for &edge in &edges {
                let body = kinked::swapped(&b, edge, Cfg { k, a: 0.6, kink });
                let e = body.edge(edge).unwrap();
                let w = Edgewise::new(e, body.resolution().zone().mm()).unwrap();
                for (kk, p) in w.pairs.iter().enumerate() {
                    for depth in 0..6 {
                        let n = 1u32 << depth;
                        for i in 0..n {
                            let at = |j: u32| w.lo + (w.hi - w.lo) * f64::from(j) / f64::from(n);
                            let (a, bb) = (at(i), at(i + 1));
                            if !(smooth_normal(&w.legs[p.a], a, bb)
                                && smooth_normal(&w.legs[p.b], a, bb))
                            {
                                declined += 1;
                                continue;
                            }
                            let c = 0.5 * (a + bb);
                            let s0 = sine_at(&w, kk, c);
                            let (slope, _) = w.slope(*p, a, bb, &mut Budget::unlimited()).unwrap();
                            let bound = s0 + slope * (Ivl::new(a, bb) - Ivl::from(c));
                            asked += 1;
                            // Inside the piece: an end on the knot line reads the side past it.
                            for j in 1..64 {
                                let x = a + (bb - a) * f64::from(j) / 64.0;
                                let sx = sine_at(&w, kk, x);
                                assert!(
                                    sx.hi >= bound.lo && sx.lo <= bound.hi,
                                    "K {k} kink {kink:?} edge {edge:?} [{a}, {bb}] x {x}: \
                                     S {sx:?} outside {bound:?}"
                                );
                            }
                        }
                    }
                }
            }
            assert!(asked > 200, "K {k} kink {kink:?}: {asked} asked");
            if kink.is_some() {
                assert!(declined > 0, "K {k} kink {kink:?}: none declined");
            } else {
                assert_eq!(declined, 0, "K {k}");
            }
        }
    }

    /// Two faces of a block that pass through each other along their edge. A budget that ends while
    /// the place is narrowed leaves the finding with a wide bracket and no entry that says why: on
    /// any limit the orders are the whole answer or are told short.
    #[test]
    fn a_share_spent_as_a_swap_is_narrowed_is_told() {
        use super::{Finding, Proofs, Scope, Undecided, run};
        let b = kinked::finish(generate(Kind::Block, 0, 1).unwrap().draft);
        let edge = b.edges().find(|e| e.fins().len() == 2).unwrap().id();
        let (k, a, kink) = (110.0, 0.6, None);
        let body = kinked::swapped(&b, edge, Cfg { k, a, kink });
        let ask = |limit: u64| {
            let mut budget = Budget::new(limit);
            let (scope, proofs, stop) = (Scope::Full, Proofs::Prove, Stop::new());
            let found = run(&body, scope, proofs, &mut budget, &stop, None).unwrap();
            (found, budget.used())
        };
        let (whole, used) = ask(1 << 30);
        assert!(!whole.short && whole.undecided.is_empty());
        assert!(matches!(*whole.list, [Finding::RadialOrder { .. }]));
        let mut hidden = 0;
        // each edge has an equal share of what is left, so the last limits are past every need
        let most = 2 * used * body.edges().count() as u64;
        for limit in
            core::iter::successors(Some(16_u64), |l| Some(l + l / 64 + 1)).take_while(|&l| l < most)
        {
            let (found, _) = ask(limit);
            if found.short {
                hidden += usize::from(!found.undecided.iter().any(Undecided::ran_short));
            } else {
                assert_eq!(found.list, whole.list, "limit {limit}");
                assert!(found.undecided.is_empty(), "limit {limit}");
            }
        }
        assert!(hidden > 0, "no limit ended while the swap was narrowed");
        assert!(!ask(most).0.short);
    }

    /// A cylinder's rim, its faces square to each other, read with a spread so near the sine of
    /// their angle that only very short pieces clear it: the certificate stops at its own most
    /// pieces with budget left, and a larger budget does not move it. A smaller one runs out.
    #[test]
    fn the_most_pieces_of_an_edge_are_no_spent_budget() {
        use super::{Verdict, Why};
        let body = kinked::finish(generate(Kind::Cylinder, 1, 2).unwrap().draft);
        let rim = |e: &scx_brep::Edge<'_>| {
            let round = matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            );
            round && e.fins().len() == 2
        };
        let edge = body.edges().find(rim).unwrap();
        let mut w = Edgewise::new(edge, body.resolution().zone().mm()).unwrap();
        // no use is this far off its edge: the closed form for a circle does not hold, and the
        // rim is cut into pieces
        w.legs[0].lift = f64::INFINITY;
        // the other sign than the pair's own, so it is not kept as two fins that never meet
        w.pairs[0].spread = scx_num::fmath::sin(w.pairs[0].theta).abs() * (1.0 - 1e-5);
        w.pairs[0].theta = -w.pairs[0].theta;
        let ask = |limit: u64| {
            let mut budget = Budget::new(limit);
            let Verdict::Open { why, .. } = w.certify(&[0], &mut budget, &Stop::new()) else {
                panic!("decided");
            };
            (why, budget.used())
        };
        let (why, used) = ask(1 << 40);
        assert_eq!(why, Why::Ceiling);
        assert!(used < 1 << 30, "{used}");
        assert_eq!(ask(used), (Why::Ceiling, used));
        assert_eq!(ask(used / 2).0, Why::Exhausted);
    }

    /// A quarter round of radius 0.01 on the rim of a post of radius 10, 0.07 radians of it in
    /// one span, read along the lid: its normal there is the lid's all along, and the box says
    /// so whole. The normal of the net's own partials holds the rim's length across the round
    /// and does not tell up from down.
    #[test]
    fn a_small_rounds_normal_is_told_along_its_whole_rim() {
        use super::{Normal, leg_normal};
        use scx_curve::{Curve2, Line2};
        use scx_num::extent2d::Extent2d;
        use scx_num::fmath::{cos, sin};
        use scx_num::vector2d::{Point2, Vec2};
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::Surface;
        let (post, r, a) = (10.0, 0.01, 0.035);
        let h = core::f64::consts::FRAC_1_SQRT_2;
        // The rim's arc about z, and the section from the post's wall up to the lid z = 0: the
        // middle poles stand out where the end tangents meet.
        let arc = [(-a, 1.0), (0.0, cos(a)), (a, 1.0)];
        let section = [(post, -r, 1.0), (post, 0.0, h), (post - r, 0.0, 1.0)];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (turn, wu) in arc {
            for (out, z, wv) in section {
                let out = out / wu;
                points.push([out * cos(turn), out * sin(turn), z]);
                weights.push(wu * wv);
            }
        }
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(
            knots(),
            knots(),
            Net::new(3, 3, points).unwrap(),
            Some(Net::new(3, 3, weights).unwrap()),
        )
        .unwrap();
        let round: Surface = Arc::new(net).into();
        let lid = Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
        let body = kinked::finish(generate(Kind::Block, 0, 1).unwrap().draft);
        let edge = body.edges().find(|e| e.fins().len() == 2).unwrap();
        let mut w = Edgewise::new(edge, body.resolution().zone().mm()).unwrap();
        w.legs[0].surface = &round;
        w.legs[0].pc = &lid;
        w.legs[0].stalled = false;
        let Some(Normal::Chart(n)) = leg_normal(&w.legs[0], 0.0, 1.0) else {
            panic!("no normal")
        };
        // |S_u x S_v| at the rim's middle: the arc's speed there, 4 (post - r) tan(a / 2),
        // by the section's at its end, 2 h r.
        let half = 0.5 * a;
        let length = 4.0 * (post - r) * sin(half) / cos(half) * 2.0 * h * r;
        assert!(n.z.lo > 0.0, "{n:?}");
        assert!(n.z.lo < length && length < n.z.hi, "{length} {n:?}");
        let rim = Extent2d::from_bounds(0.0, 1.0, 1.0, 1.0).unwrap();
        let own = round.normal_over(rim).unwrap();
        assert!(own.z.lo < 0.0 && own.z.hi > 0.0, "{own:?}");
    }

    /// A stop that comes in an edge's certificate ends the check, and what the edge spent is told.
    #[test]
    fn a_stopped_edges_work_is_charged() {
        let (run, set) = (Stop::new(), Stop::new());
        set.set();
        // spent within the share, and past it: a charge that fails is recorded, the share is told
        for (spent, told) in [(4, 4), (11, 10)] {
            for stop in [&run, &set] {
                let mut budget = Budget::new(100);
                budget.record(7);
                let mut sub = Budget::new(10);
                sub.record(spent);
                let ended = super::hand_back(&mut budget, &sub, stop);
                assert_eq!(ended.is_err(), stop.check().is_err());
                assert_eq!(budget.used(), 7 + told);
            }
        }
    }

    /// Refining only an edge gives neither incident chart more detail.
    /// The planes have constant normals. The ordinary enclosure proves
    /// the entire interval within a small grant, regardless of the number
    /// of knots in the line's exact spline representation.
    #[test]
    fn a_refined_edge_between_planes_keeps_its_small_grant() {
        use super::{Verdict, Why};

        let body = kinked::finish(generate(Kind::Block, 0, 1).unwrap().draft);
        let edge = body.edges().find(|e| e.fins().len() == 2).unwrap();
        let mut w = Edgewise::new(edge, body.resolution().zone().mm()).unwrap();
        let (lo, hi) = (w.lo, w.hi);
        let at = |i| lo + (hi - lo) * f64::from(i) / 128.;
        let mut knots = vec![lo];
        knots.extend((0..=128).map(at));
        knots.push(hi);
        let poles = (0..=128).map(|i| w.curve.point(at(i)).to_array()).collect();
        let spline = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), poles, None).unwrap(),
        ));
        w.curve = &spline;
        w.kinks = kinks(&spline, lo, hi);
        w.bends = bends(&spline, lo, hi);
        let mut work = Budget::new(8);
        assert_eq!(w.certify(&[0], &mut work, &Stop::new()), Verdict::Kept);
        assert!((1..=8).contains(&work.used()));
        assert!(matches!(
            w.certify(&[0], &mut Budget::new(0), &Stop::new()),
            Verdict::Open {
                why: Why::Exhausted,
                ..
            }
        ));
    }

    /// An edge of a block, one use straight along a net of 4,096 spans in the other face's own
    /// plane, the faces folded on each other so that no piece is decided. Every read is paid for
    /// before it is made, a leg's middle and a read that gives no normal too: a short grant ends
    /// the certificate within a piece of it, a set flag before the first.
    #[test]
    fn a_dense_nets_certificate_ends_with_its_grant_and_its_flag() {
        use super::{Verdict, Why};
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::{Point2, Vec2};
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::Surface;
        const SPANS: usize = 4096;
        let body = kinked::finish(generate(Kind::Block, 0, 1).unwrap().draft);
        let edge = body.edges().find(|e| e.fins().len() == 2).unwrap();
        let mut w = Edgewise::new(edge, body.resolution().zone().mm()).unwrap();
        let (lo, hi) = (w.lo, w.hi);
        let (from, to) = (w.curve.point(lo), w.curve.point(hi));
        // `far` is the weight on the strip's far side: 1e-20 beside 1 is lost in the rounding, so
        // no box that reaches that side has a normal.
        let strip = |side: scx_num::vector3d::Vec3, far: f64| -> Surface {
            let at = |k: usize| k as f64 / SPANS as f64;
            let mut knots = vec![0.0];
            knots.extend((0..=SPANS).map(at));
            knots.push(1.0);
            let points = (0..=SPANS)
                .flat_map(|k| {
                    let p = from + (to - from) * at(k);
                    [p, p + side].map(|p| [p.x, p.y, p.z])
                })
                .collect();
            let weights = (0..=SPANS).flat_map(|_| [1.0, far]).collect();
            let net = NurbsSurface::new(
                KnotVector::new(1, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(SPANS + 1, 2, points).unwrap(),
                Some(Net::new(SPANS + 1, 2, weights).unwrap()),
            );
            Arc::new(net.unwrap()).into()
        };
        let along = |v0: f64, v1: f64| {
            let d = Vec2::new(1.0 / (hi - lo), (v1 - v0) / (hi - lo));
            Curve2::Line(Line2::new(Point2::new(-lo * d.x, v0 - lo * d.y), d).unwrap())
        };
        let (straight, slant) = (along(0.0, 0.0), along(1.0, 0.1));
        let all = &mut Budget::unlimited();
        let leaving = |w: &Edgewise<'_>, i: usize, budget: &mut Budget| {
            let p = w.enclose(lo, hi, &[0], budget).ok().unwrap().p[i];
            scx_num::vector3d::Vec3::new(p.x.mid(), p.y.mid(), p.z.mid())
        };
        let own = leaving(&w, 1, all);
        let side = own * (1.0 / own.length());
        // the use leaves the edge to the side the other does, whichever way its sense runs
        let toward = if w.legs[0].sense.lo * w.legs[1].sense.lo > 0.0 {
            side
        } else {
            -side
        };
        let mut sheets = [strip(toward, 0.5), strip(toward, 1e-20)];
        w.legs[0].stalled = false;
        w.legs[0].pc = &straight;
        w.pairs[0].spread = 4.0;
        {
            let mut trial = Edgewise::new(edge, body.resolution().zone().mm()).unwrap();
            trial.legs[0].surface = &sheets[0];
            trial.legs[0].pc = &straight;
            if leaving(&trial, 0, all).dot(own) < 0.0 {
                sheets = [strip(-toward, 0.5), strip(-toward, 1e-20)];
            }
        }
        let (run, set) = (Stop::new(), Stop::new());
        set.set();
        for (sheet, pc, ends) in [
            (&sheets[0], &straight, Why::Precision),
            (&sheets[1], &slant, Why::Enclosure),
        ] {
            w.legs[0].surface = sheet;
            w.legs[0].pc = pc;
            let ask = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let Verdict::Open { why, .. } = w.certify(&[0], &mut budget, stop) else {
                    panic!("decided");
                };
                (why, budget.used())
            };
            let (why, used) = ask(1 << 40, &run);
            assert_eq!(why, ends);
            assert!(used >= 8, "{used}");
            for limit in [0, 1, 3, used / 2] {
                let (why, spent) = ask(limit, &run);
                assert_eq!(why, Why::Exhausted, "grant {limit} of {used}");
                assert!(limit < spent && spent <= limit + 8, "{spent} of {limit}");
            }
            assert_eq!(ask(1 << 40, &set), (Why::Exhausted, 0));
        }
        // each leg's middle: one unit, once a certificate, and none read past the grant
        w.legs[0].surface = &sheets[0];
        w.legs[0].pc = &straight;
        let at = w.enclose(lo, hi, &[0], all).ok().unwrap();
        let mut read = vec![None; w.legs.len()];
        let mut ask = |budget: &mut Budget| w.excused(&at, &[0], false, &mut read, budget);
        assert_eq!(ask(&mut Budget::new(0)), None);
        let mut grant = Budget::new(2);
        for _ in 0..2 {
            assert_eq!(ask(&mut grant), Some(false));
            assert_eq!(grant.used(), 2);
        }
    }

    #[test]
    fn a_pair_crosses_through_zero_but_not_through_pi() {
        use core::f64::consts::PI;
        assert!(crossed(0.2, -0.3, 0.01));
        assert!(!crossed(PI - 0.1, -(PI - 0.1), 0.01));
        assert!(!crossed(0.2, 0.3, 0.01));
        assert!(!crossed(0.2, -0.005, 0.01));
    }
}
