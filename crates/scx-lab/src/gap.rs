// Written for solidcorex. Apache-2.0.
//! How far apart two edges are, proved: the measure of the pin gate ([`crate::pin`]).
//!
//! Two edges are **within** a reach when every point of each lies within the reach of the
//! other: proved both ways, span by span, never sampled. They are **apart** when some point
//! of one is proved farther than the reach from every point of the other. Neither proved
//! before the work budget runs out leaves them **unresolved**; the gate then reports the
//! comparison as inconclusive, never as holding.
//!
//! **Within.** Each edge's interval is cut at its curve's hull breaks (a NURBS curve's
//! knots, a circle or an ellipse every quarter turn), so every span, however short, is
//! looked at. Each span is handed to the kernel's proof [`Curve::proved_near`]: the span's
//! tube against a facing piece of the other curve, both enclosed with their rounding (the
//! witnesses are those real pieces, chosen by the feet of the span's ends). A span it does
//! not prove is first tried for a point proved too far (below); if there is none, it is
//! halved and each half tried again, at most [`HALVINGS`] times.
//!
//! **Apart.** A point `x` of one curve is farther than the reach from the other when every
//! piece of the other's tube cover is: the distance from `x` to a piece is at least its
//! distance to the piece's chord less the tube's radius, rounded down. The pieces near `x`
//! are halved until each is proved past the reach, or the curve's point in a piece's middle
//! is within the reach (then `x` proves nothing). The point tried in an unresolved span is
//! the span's farthest from the other curve among [`PROBES`] samples: sampling only chooses
//! where to look, a verdict always comes from a bound. The point tried is never the rounded
//! `curve.point(t)` taken as exact: it is enclosed, a ball from [`Curve::piece_ball`] at
//! `[t, t]`, and the ball's radius is taken off the lower bound (t2 1218zzDJ: a line
//! evaluated with cancellation lands far from its true point). No enclosure, no witness.
//!
//! **Scale.** Lengths are square roots of summed squares, and squares below the normal
//! range lose their relative precision (t2 1218zzDJ: two lines `2^-600` apart read as
//! touching). The error this leaves is absolute, below [`FLOOR`]: every lower bound here
//! is lowered by it, and a reach below [`MIN_REACH`] is outside the supported range
//! (unresolved). The kernel's proof is asked for a reach shrunk by [`SHRINK`], which takes
//! off far more than [`FLOOR`] for a reach in range.
//!
//! **A collapsed edge** (a single point, a pole's) has its vertex as its location: two
//! collapsed edges are within the reach when their points are, and a collapsed edge is never
//! matched with a curve (**unlike**).
//!
//! The sampled distances of [`Track::sampled_gap`] are diagnostics for the report (which edge
//! is nearest, by how much): the Hausdorff distance at [`SAMPLES`] points per edge, each
//! sample's distance found from the nearest of the other's dense points refined by a
//! golden-section search. They miss a deviation between their samples (t2 1218zzCW: a 0.001
//! mm bump on a cubic, between the samples, read as 1e-16), so no verdict reads them.

use scx_brep::Edge;
use scx_brep::EdgeShape;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

/// The points each edge is sampled at for the sampled (diagnostic) distance.
pub const SAMPLES: usize = 33;

/// The dense points the nearest sample of a curve is first found among (diagnostic).
const DENSE: usize = 256;

/// The samples of an unresolved span searched for its farthest point from the other curve.
pub const PROBES: usize = 8;

/// How many times a span the kernel's proof leaves unresolved is halved here.
pub const HALVINGS: usize = 40;

/// How many times a piece of the other curve is halved to prove a point past the reach:
/// enough to take a piece of an edge a few metres long down to below a micrometre.
const DEPTH: usize = 52;

/// An absolute bound, with room to spare, on what squares below the normal range take off
/// a length: a sum of squares off by a few `2^-1075` units has a square root off by
/// under `2^-530`.
pub const FLOOR: f64 = f64::from_bits((1023 - 500) << 52); // 2^-500

/// The least reach compared (`2^-400` mm): below it, a bound's own rounding no longer
/// covers [`FLOOR`], so a smaller reach is unresolved.
pub const MIN_REACH: f64 = f64::from_bits((1023 - 400) << 52); // 2^-400

/// The reach handed to the kernel's proof is the reach times this: for a reach of at least
/// [`MIN_REACH`] it is smaller by at least `2^-451`, past [`FLOOR`] (module docs, "Scale").
const SHRINK: f64 = 1.0 - f64::from_bits((1023 - 50) << 52); // 1 - 2^-50

/// The work a comparison may charge by default: the kernel's units (its point drops) plus
/// one for each piece tried here.
pub const WORK: u64 = 1 << 26;

/// An edge as the gate sees it.
#[derive(Debug, Clone)]
pub struct Track<'a> {
    /// The edge's id in its body.
    pub id: u32,
    shape: Shape<'a>,
    dense: Vec<(f64, Point3)>,
}

#[derive(Debug, Clone, Copy)]
enum Shape<'a> {
    Curve { curve: &'a Curve, lo: f64, hi: f64 },
    Point(Point3),
}

/// A point proved farther than the reach from the other edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Witness {
    /// The edge the point lies on: 0 the first edge compared, 1 the second.
    pub side: usize,
    /// Its parameter on that edge's curve (0 for a collapsed edge).
    pub t: f64,
    /// The point: the centre of a ball of [`Witness::radius`] that holds the true point of
    /// the curve at `t` (its evaluation enclosed, never the rounded point taken as exact).
    pub point: [f64; 3],
    /// The radius of that ball (mm); `at_least` has it taken off.
    pub radius: f64,
    /// Its distance from the other edge is at least this (mm), proved.
    pub at_least: f64,
}

/// Two edges' gap against a reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Gap {
    /// Every point of each within the reach of the other, proved.
    Within,
    /// A point of one proved past the reach from the other.
    Apart(Witness),
    /// A collapsed edge against a curve: never the same edge.
    Unlike,
    /// Neither proved within the work allowed.
    Unresolved,
}

impl Gap {
    /// Whether the two may still be the same edge: within, or unresolved.
    #[must_use]
    pub const fn possible(self) -> bool {
        matches!(self, Self::Within | Self::Unresolved)
    }
}

impl<'a> Track<'a> {
    /// An edge of a body.
    #[must_use]
    pub fn of(edge: Edge<'a>) -> Self {
        let shape = match edge.shape() {
            EdgeShape::Curve { curve, interval } => Shape::Curve {
                curve,
                lo: interval.min(),
                hi: interval.max(),
            },
            EdgeShape::Collapsed => Shape::Point(edge.start().point()),
        };
        Self::new(edge.id().raw(), shape)
    }

    /// A curve over `[lo, hi]` as an edge (for tests and probes).
    #[must_use]
    pub fn curve(id: u32, curve: &'a Curve, lo: f64, hi: f64) -> Self {
        Self::new(id, Shape::Curve { curve, lo, hi })
    }

    fn new(id: u32, shape: Shape<'a>) -> Self {
        let dense = match shape {
            Shape::Curve { curve, lo, hi } => (0..=DENSE)
                .map(|i| {
                    let t = lo + (hi - lo) * (i as f64) / (DENSE as f64);
                    (t, curve.point(t))
                })
                .collect(),
            Shape::Point(p) => vec![(0.0, p)],
        };
        Self { id, shape, dense }
    }

    /// Whether the edge is collapsed to a point.
    #[must_use]
    pub const fn collapsed(&self) -> bool {
        matches!(self.shape, Shape::Point(_))
    }

    fn samples(&self) -> impl Iterator<Item = Point3> + '_ {
        let step = DENSE / (SAMPLES - 1);
        self.dense.iter().step_by(step.max(1)).map(|(_, p)| *p)
    }

    /// The edge's curve and interval; `None` for a collapsed edge.
    #[must_use]
    pub fn span(&self) -> Option<(&'a Curve, f64, f64)> {
        match self.shape {
            Shape::Curve { curve, lo, hi } => Some((curve, lo, hi)),
            Shape::Point(_) => None,
        }
    }

    /// The sampled distance from `p` to the edge (diagnostic): the nearest dense point,
    /// then a golden-section search over the dense intervals either side of it.
    fn sampled_distance(&self, p: Point3) -> f64 {
        self.sampled_foot(p).1
    }

    /// The parameter of the edge's point nearest `p` and their distance, sampled as
    /// [`Track::sampled_distance`] finds it: it only chooses where to look (a piece's end
    /// for [`crate::split`]), never a verdict. A collapsed edge's parameter is 0.
    #[must_use]
    pub fn sampled_foot(&self, p: Point3) -> (f64, f64) {
        let (curve, lo, hi) = match self.shape {
            Shape::Point(q) => return (0.0, (q - p).length()),
            Shape::Curve { curve, lo, hi } => (curve, lo, hi),
        };
        let d = |t: f64| (curve.point(t) - p).length();
        let Some((k, _)) = self
            .dense
            .iter()
            .enumerate()
            .map(|(k, (_, q))| (k, (*q - p).length()))
            .min_by(|a, b| a.1.total_cmp(&b.1))
        else {
            return (lo, f64::INFINITY);
        };
        let at = |k: usize| self.dense.get(k).map_or(lo, |x| x.0);
        let (mut a, mut b) = (
            at(k.saturating_sub(1)),
            self.dense.get(k + 1).map_or(hi, |x| x.0),
        );
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let (mut c, mut e) = (b - g * (b - a), a + g * (b - a));
        let (mut fc, mut fe) = (d(c), d(e));
        for _ in 0..80 {
            if fc < fe {
                b = e;
                e = c;
                fe = fc;
                c = b - g * (b - a);
                fc = d(c);
            } else {
                a = c;
                c = e;
                fc = fe;
                e = a + g * (b - a);
                fe = d(e);
            }
        }
        [(c, fc), (e, fe), (at(k), d(at(k)))]
            .into_iter()
            .min_by(|x, y| x.1.total_cmp(&y.1))
            .unwrap_or((lo, f64::INFINITY))
    }

    /// The sampled two-sided distance between this edge and `other` (diagnostic only:
    /// module docs). A collapsed edge against a curve is infinitely far.
    #[must_use]
    pub fn sampled_gap(&self, other: &Track<'_>) -> f64 {
        if self.collapsed() != other.collapsed() {
            return f64::INFINITY;
        }
        let one = self
            .samples()
            .map(|p| other.sampled_distance(p))
            .fold(0.0, f64::max);
        let two = other
            .samples()
            .map(|p| self.sampled_distance(p))
            .fold(0.0, f64::max);
        one.max(two)
    }
}

/// A lower bound on the distance from `p` to the segment `[a, b]`, rounding and [`FLOOR`]
/// taken off.
fn below_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    let along = b - a;
    let w = p - a;
    let len2 = along.dot(along);
    let t = if len2 > 0.0 {
        (w.dot(along) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let lower = ((w - along * t).length() - gamma(4) * (w.length() + along.length()))
        * (1.0 - gamma(2))
        - FLOOR;
    // an overflowed square proves nothing (t2 1218zzDU)
    if lower.is_finite() {
        lower
    } else {
        f64::NEG_INFINITY
    }
}

/// The point of `curve` at `t`, enclosed: a ball's centre and radius holding the true
/// point, or `None` where it has no enclosure (then it witnesses nothing).
fn source(curve: &Curve, t: f64) -> Option<(Point3, f64)> {
    curve.piece_ball(t, t)
}

/// A witness at `t` on side `side`: the source enclosed ([`source`]), and a lower bound past
/// `reach` on its distance from `other`, the ball's radius taken off.
fn witness(
    side: usize,
    (curve, t): (&Curve, f64),
    other: (&Curve, f64, f64),
    reach: f64,
    budget: &mut Budget,
) -> Option<Witness> {
    let (p, radius) = source(curve, t)?;
    // the centre must clear the reach by the radius: ask for that much, then take it off
    let far = beyond(p, other, reach + radius * (1.0 + gamma(1)), budget)?;
    let at_least = (far - radius) * (1.0 - gamma(1)) - FLOOR;
    (at_least.is_finite() && at_least > reach).then_some(Witness {
        side,
        t,
        point: [p.x, p.y, p.z],
        radius,
        at_least,
    })
}

/// A proved lower bound past `reach` on the distance from `p` to `curve` over `[lo, hi]`,
/// or `None`: a point of the curve lies within `reach`, or nothing is proved within
/// [`DEPTH`] halvings or the budget.
fn beyond(
    p: Point3,
    (curve, lo, hi): (&Curve, f64, f64),
    reach: f64,
    budget: &mut Budget,
) -> Option<f64> {
    let cuts = curve.hull_breaks(lo, hi)?;
    let mut stack: Vec<(f64, f64, usize)> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .map(|(&a, &b)| (a, b, 0))
        .collect();
    if stack.is_empty() {
        // a single break: a piece of no length
        stack.push((lo, hi, 0));
    }
    let mut least = f64::INFINITY;
    while let Some((a, b, depth)) = stack.pop() {
        budget.charge(1).ok()?;
        let ([s, e], rho) = curve.piece_tube(a, b)?;
        let size = p.to_vec().length() + s.to_vec().length() + e.to_vec().length();
        let lower =
            (below_segment(p, s, e) - rho * (1.0 + gamma(1)) - gamma(4) * size) * (1.0 - gamma(1));
        if lower.is_finite() && lower > reach {
            least = least.min(lower);
            continue;
        }
        let m = 0.5 * (a + b);
        // NaN is not within: it proves nothing either way, and is not split past DEPTH
        if curve.point(m).distance(p) <= reach || depth >= DEPTH || !(a < m && m < b) {
            return None;
        }
        stack.push((m, b, depth + 1));
        stack.push((a, m, depth + 1));
    }
    (least.is_finite() && least > reach).then_some(least)
}

/// One way: whether every point of `from` lies within `reach` of `to` (both curves).
enum Way {
    Within,
    Apart(Witness),
    Unresolved,
}

#[allow(clippy::too_many_arguments)]
fn way(
    side: usize,
    (curve, lo, hi): (&Curve, f64, f64),
    to: &Track<'_>,
    (other, olo, ohi): (&Curve, f64, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Way {
    let (Some(cuts), Some(o_ext)) = (curve.hull_breaks(lo, hi), Extent1d::new(olo, ohi)) else {
        return Way::Unresolved;
    };
    let mut stack: Vec<(f64, f64, usize)> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .map(|(&a, &b)| (a, b, 0))
        .collect();
    if stack.is_empty() {
        stack.push((lo, hi, 0));
    }
    let mut unresolved = false;
    while let Some((a, b, depth)) = stack.pop() {
        if budget.charge(1).is_err() {
            return Way::Unresolved;
        }
        let Some(ext) = Extent1d::new(a, b) else {
            unresolved = true;
            continue;
        };
        // the reach shrunk past FLOOR (module docs, "Scale")
        match curve.proved_near(&ext, other, &o_ext, reach * SHRINK, &[], budget, stop) {
            Ok(true) => continue,
            Ok(false) => {}
            // out of work, or stopped
            Err(_) => return Way::Unresolved,
        }
        // where to try a proof of distance: the span's farthest sample from the other edge
        // (sampling only chooses; the parameter is kept in the span)
        let t = (0..=PROBES)
            .map(|i| (a + (b - a) * (i as f64) / (PROBES as f64)).clamp(a, b))
            .map(|t| (t, to.sampled_distance(curve.point(t))))
            .max_by(|x, y| x.1.total_cmp(&y.1))
            .map_or(a, |x| x.0);
        if let Some(w) = witness(side, (curve, t), (other, olo, ohi), reach, budget) {
            return Way::Apart(w);
        }
        let m = 0.5 * (a + b);
        if depth >= HALVINGS || !(a < m && m < b) {
            unresolved = true;
            continue;
        }
        stack.push((m, b, depth + 1));
        stack.push((a, m, depth + 1));
    }
    if unresolved {
        Way::Unresolved
    } else {
        Way::Within
    }
}

/// The gap between edges `a` and `b` against `reach` (mm), charging `budget`.
#[must_use]
pub fn gap(a: &Track<'_>, b: &Track<'_>, reach: f64, budget: &mut Budget, stop: &Stop) -> Gap {
    // outside the supported range (module docs, "Scale"), or not a reach
    if !(reach.is_finite() && reach >= MIN_REACH) {
        return Gap::Unresolved;
    }
    let (ca, cb) = match (a.shape, b.shape) {
        (Shape::Point(p), Shape::Point(q)) => {
            let d = (p - q).length();
            let size = p.to_vec().length() + q.to_vec().length();
            // a square past the largest double (t2 1218zzDU: poles 2^512 apart read as
            // infinitely far): no bound is derived from it
            if !(d.is_finite() && size.is_finite()) {
                return Gap::Unresolved;
            }
            let (lo, hi) = (
                d * (1.0 - gamma(3)) - gamma(3) * size - FLOOR,
                d * (1.0 + gamma(3)) + gamma(3) * size + FLOOR,
            );
            return if hi <= reach {
                Gap::Within
            } else if lo > reach {
                Gap::Apart(Witness {
                    side: 0,
                    t: 0.0,
                    point: [p.x, p.y, p.z],
                    radius: 0.0,
                    at_least: lo,
                })
            } else {
                Gap::Unresolved
            };
        }
        (
            Shape::Curve { curve, lo, hi },
            Shape::Curve {
                curve: c,
                lo: l,
                hi: h,
            },
        ) => ((curve, lo, hi), (c, l, h)),
        _ => return Gap::Unlike,
    };
    // spans that are not finite and ordered (a public `Track::curve`) prove nothing
    if Extent1d::new(ca.1, ca.2).is_none() || Extent1d::new(cb.1, cb.2).is_none() {
        return Gap::Unresolved;
    }
    // A quick refusal first: the ends and middle of each, against the other.
    for (side, (curve, lo, hi), other) in [(0, ca, cb), (1, cb, ca)] {
        for t in [lo, (0.5 * (lo + hi)).clamp(lo, hi), hi] {
            if let Some(w) = witness(side, (curve, t), other, reach, budget) {
                return Gap::Apart(w);
            }
        }
    }
    let one = way(0, ca, b, cb, reach, budget, stop);
    if let Way::Apart(w) = one {
        return Gap::Apart(w);
    }
    match (one, way(1, cb, a, ca, reach, budget, stop)) {
        (_, Way::Apart(w)) => Gap::Apart(w),
        (Way::Within, Way::Within) => Gap::Within,
        _ => Gap::Unresolved,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath::powi;

    fn points(p: Point3, q: Point3, reach: f64) -> Gap {
        let (a, b) = (
            Track::new(1, Shape::Point(p)),
            Track::new(2, Shape::Point(q)),
        );
        gap(&a, &b, reach, &mut Budget::new(WORK), &Stop::new())
    }

    #[test]
    fn collapsed_points_at_a_tiny_scale_are_never_within() {
        // t2 1218zzDJ: the collapsed-point check squared unscaled components; 2^-600 apart
        // read as 0. A reach under MIN_REACH is outside the supported range.
        let o = Point3::new(0.0, 0.0, 0.0);
        for e in [-600, -540] {
            let q = powi(2.0, e);
            let g = points(o, Point3::new(0.0, q, 0.0), q / 4.0);
            assert_eq!(g, Gap::Unresolved, "q = 2^{e}");
        }
        // in range: proved apart, and a reach past the gap is within
        let q = powi(2.0, -380);
        assert!(matches!(
            points(o, Point3::new(0.0, q, 0.0), q / 4.0),
            Gap::Apart(w) if w.at_least > q / 4.0 && w.at_least <= q
        ));
        assert_eq!(points(o, Point3::new(0.0, q, 0.0), 2.0 * q), Gap::Within);
        // a point 2^-600 off, against a reach in range, is within (truly so)
        assert_eq!(
            points(o, Point3::new(0.0, powi(2.0, -600), 0.0), MIN_REACH),
            Gap::Within
        );
    }

    #[test]
    fn the_floor_and_the_least_reach_are_the_powers_documented() {
        assert_eq!(FLOOR, powi(2.0, -500));
        assert_eq!(MIN_REACH, powi(2.0, -400));
        assert_eq!(SHRINK, 1.0 - powi(2.0, -50));
        // a reach in range shrinks by more than the floor
        let least = std::hint::black_box(MIN_REACH);
        assert!(least - least * SHRINK > FLOOR);
    }
}
