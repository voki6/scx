// Written for solidcorex. Apache-2.0.
//! Certified gaps (research 74 §17): how far a curve strays from a surface, a pcurve's image
//! from its edge's curve, a vertex from a curve's end and one curve from another, each as a
//! [`Bracket`] that holds the true gap, never a sampled guess (74 R2). The gap is to the surface as
//! defined; where a definition rests on an estimate, [`Surface::rests_on`] says so beside it (row
//! `PF7215`), and a body's check lists the face.
//!
//! Every gap is a largest distance over a parameter range, `sup_t d(t)`, found by one branch
//! and bound over pieces of the range: a max-heap of pieces keyed by an upper bound on `d`
//! over the piece, the lower bound the largest certified `d` at a piece end. A piece's upper
//! bound is the chord bound: for `g` with a bounded second derivative on `[a, b]`,
//! `|g(t)| <= max(|g(a)|, |g(b)|) + (b - a)^2 / 8 sup |g''|`, the second derivative enclosed
//! by forward differentiation in intervals ([`Jet2`]), and the smaller of that and the
//! direct interval enclosure of `|g|` over the piece. Pieces never straddle a NURBS knot,
//! where the second derivative may not be bounded. The search ends when the [`Aim`] is met;
//! otherwise it is [`GapError::Undecided`] with the bracket it reached: the budget ran out
//! (74 R6), the caller stopped it, or the pieces cannot be cut finer in floating point.
//!
//! The gap of a curve from a surface is from the kind's whole surface: the plane, the
//! cylinder and the cone's nappe unbounded, the sphere and torus whole; the face's trim is
//! not this crate's (it sits below the Brep). The distance is the kind's closed form in its
//! own frame (`z` for a plane, `|p| - r` for a sphere, `rho - r` for a cylinder, the torus's
//! tube, the cone's generator or apex), so `d` is smooth where the curve is. A line, circle
//! or ellipse is first written as a polynomial or trigonometric series in its own parameter
//! with interval coefficients, and the squares the closed forms need are taken on the
//! coefficients: a circle coaxial with a cylinder is then a constant to rounding, and its
//! bracket closes at once. A pcurve shares its edge's parameter, so the pcurve gap is
//! `sup_t |S(p(t)) - C(t)|` at the same `t`, and it is an upper bound on the edge's gap from
//! the face too (the pcurve lies in it).
//!
//! **A lift with a series** (74 §35, `CF2b`). Where the pcurve is a constant-height or
//! constant-angle line in an analytic kind's angle uv, or a cylinder's or cone's wave, or a
//! circle or ellipse in a plane, and the edge's curve is a circle or ellipse, `S(p(t)) - C(t)`
//! is a trigonometric series in `t` of degree at most 2 and is built on its coefficients, as
//! the curve-to-surface gap is: a coaxial circle is then zero to rounding and closes at once.
//! The kinds' quarter-arc uv composed with the pcurve's angle map is the angle itself up to
//! the formulas' rounded constants (a fixed turn and scale of a few ulps per arc), which the
//! series' bound is padded by ([`angle_pad`]). A procedural revolution's parallel (an angle
//! line in `u` at a fixed `v`) is the same series on the definition's own turn (row
//! `PF1620`). Every other pcurve goes through [`Surface::box_over`] and the jets as before;
//! on a revolution whose generator's spans the pcurve's arcs hold, through the definition's
//! own formula on each arc for an angle line along the generator ([`revolution_arcs`]), not
//! its net.
//!
//! **Through the axis** (PF1152). `rho = sqrt(x^2 + y^2)` has no bounded derivatives where a
//! curve meets the axis, so beside a horn torus's pinch pole the chord bound fails and the
//! pieces were cut to picometres. A line, circle or ellipse also carries its coordinates
//! along a direction across the axis and the normal to it in the axis's plane, `along` and
//! `off` (`rho^2 = along^2 + off^2` exactly); the torus's distance through `|along|` on one
//! side of the axis is smooth there, within `|off| + 2 max(0, -along)` of the true one (the
//! distance is 1-Lipschitz in `rho`). Each point's bracket and each piece's bound is the
//! tighter of the two enclosures; for a curve in a plane through the axis (a meridian) `off`
//! is zero to rounding.
//!
//! **A line against a plane, sphere or cylinder** (PF2235) is not searched: its gap is
//! closed ([`line_closed_form`]): in intervals, or where those do not meet the aim, in exact
//! sums, a few units of its own last place wide, where the series' squares leave the search
//! a floor of about `eps rho^2` at the axis.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `distance_bound::surface_distance_lower_bound`, `face_distance_lower_bound`: a lower bound on a point's distance to a surface piece by Bezier hulls | [`point_curve_gap`] for curves (a bracket); a point to an analytic surface is its closed form ([`Surface::invert`]); to a NURBS surface, [`Surface::invert`]'s certified nearest |
//! | `curve_surface_gap::curve_face_gap_bound(_within)`: `Option<f64>`, an upper bound through a 257-point correspondence and the chord bound, `None` when it gives up | [`curve_surface_gap`]: a bracket to the kind's surface, or a typed [`GapError`]; the face's gap is bounded above by [`pcurve_edge_gap`] |
//! | `curve_surface_gap::trim_same_parameter_gap_bound_within` | [`pcurve_edge_gap`] |
//! | `curve_gap::curve_face_gap_bound` (ops' `GapCurve` wrapper) | [`curve_surface_gap`] on a [`Curve`] directly |
//! | none: vertex distances are sampled in the checker | [`vertex_curve_gap`] |
//! | none: curve-to-curve distance (the stitcher's pairing) by samples | [`curve_curve_gap`]: the one-sided Hausdorff distance, bracketed |
//! | `seam_bound::seam_angle_enclosure`, `_within`, `_lower_bound`: a seam's largest normal angle | [`seam_angle`]: a bracket, [`seam_proved_within`] for `_within`, the bracket's lower end for `_lower_bound` ([`seam`]) |
//! | `MAX_PIECES = 1 << 15`, `MAX_PATCHES = 4096` | the caller's [`Budget`]: one unit per point evaluated |
//!
//! **A NURBS surface** (77 FT4, [`nurbs`]): the same search, a piece's bound through the
//! surface's partials over the piece's uv box (`partials_over_piece` on each knot piece the
//! box meets, hulled) by the chain rule; a point's distance from the surface through
//! [`Surface::invert`]'s certified nearest, and a piece's through the feet of its ends.

use core::cmp::Ordering;
use core::f64::consts::{PI, TAU};
use core::fmt;
use std::collections::BinaryHeap;

use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{BoundSite, Estimate, MarkSampled, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::{CurveJet, Jet2, chord, norm, square as sq, vector_bound, vector_bound_kinked};
use scx_num::ring::Ring;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::span_tree::{SpanBox, span_box};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;

use crate::common::Axes;
use crate::procedural::{Definition, Generator, NetProof, Procedural, TURN};
use crate::surface::Surface;
use crate::{cone, sphere, torus};

/// Pieces each knot span or range starts as.
const FIRST: usize = 4;

/// An enclosure of a gap: the true gap is at least `lower` and at most `upper`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bracket {
    lower: f64,
    upper: f64,
}

impl Bracket {
    /// The bracket `[lower, upper]` of a distance a caller enclosed by its own means (an
    /// interval box): `None` unless `0 <= lower <= upper`, `lower` finite (`upper` may be
    /// infinite). It is only as certified as the caller's enclosure.
    #[must_use]
    pub fn new(lower: f64, upper: f64) -> Option<Self> {
        (lower.is_finite() && lower >= 0.0 && upper >= lower).then_some(Self { lower, upper })
    }

    /// The gap is at least this.
    #[must_use]
    pub const fn lower(&self) -> f64 {
        self.lower
    }

    /// The gap is at most this.
    #[must_use]
    pub const fn upper(&self) -> f64 {
        self.upper
    }

    /// `upper - lower`.
    #[must_use]
    pub fn width(&self) -> f64 {
        self.upper - self.lower
    }

    /// Whether the gap exceeds `allowance`: `Some(true)` when the lower bound is above it,
    /// `Some(false)` when the upper bound is not, `None` when the bracket straddles it.
    #[must_use]
    pub fn exceeds(&self, allowance: f64) -> Option<bool> {
        if self.lower > allowance {
            Some(true)
        } else if self.upper <= allowance {
            Some(false)
        } else {
            None
        }
    }
}

/// The share of an allowance at which a bracket still straddling it decides nothing finer:
/// [`Aim::near`]'s width, and the width scx-check leaves to `AtAllowance` (row PF1895).
pub const NEAR: f64 = 1e-3;

/// When a gap search is done.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Aim {
    /// When `upper - lower` is at most this (finite, above zero).
    Width(f64),
    /// When the bracket decides [`Bracket::exceeds`] for this allowance (finite, not
    /// negative): the check's question. A gap equal to the allowance is never decided, so
    /// the search then ends only on the budget or on [`Short::Precision`]; a caller with
    /// an unlimited budget asks [`Aim::Decide`].
    Against(f64),
    /// As [`Aim::Against`], or when the bracket still straddles the allowance but is at
    /// most `width` wide: the gap is then the allowance to within `width`, and the caller
    /// reads [`Bracket::exceeds`] as `None` (74 §28). Where the points themselves are read no
    /// finer than `width` it may end on [`Short::Precision`] instead, the bracket reached
    /// straddling the allowance. `allowance` finite and not negative, `width` finite and above
    /// zero.
    Decide {
        /// The allowance.
        allowance: f64,
        /// The width at which a straddling bracket ends the search.
        width: f64,
    },
    /// As [`Aim::Against`], but a bracket under the allowance ends the search only once it is
    /// at most `width` wide: the check's question and, where the gap is within the
    /// allowance, the bound to record, in one search (row PF3550: a loops writer's record
    /// of an edge the zone to rounding off a face, asked to [`Aim::finest`]'s width rather
    /// than the share of the zone that decided it). A bracket past the allowance ends it
    /// at once; a gap equal to the allowance ends, as for [`Aim::Against`], only on the
    /// budget or on [`Short::Precision`]. `allowance` finite and not negative, `width`
    /// finite and above zero.
    Bound {
        /// The allowance.
        allowance: f64,
        /// The width a bracket under the allowance ends at.
        width: f64,
    },
}

impl Aim {
    /// [`Aim::Decide`] for `allowance` at the width [`NEAR`] times it: a gap within that
    /// share of the allowance is left straddling ([`Bracket::exceeds`] `None`), where
    /// [`Aim::Against`] would search on until the budget, which a caller may leave
    /// unlimited (row PF1895). An allowance with no such width (zero, or not finite) is
    /// asked as [`Aim::Against`], decided up front.
    #[must_use]
    pub fn near(allowance: f64) -> Self {
        let width = NEAR * allowance;
        if width.is_finite() && width > 0.0 {
            Self::Decide { allowance, width }
        } else {
            Self::Against(allowance)
        }
    }

    /// [`Aim::near`] for `allowance`, its width no finer than [`Aim::finest`]'s at `scale` (the
    /// largest coordinate the search reads): a claim of a gap a few times the search's own
    /// resolution is asked again (a refitted curve's claim kept where its moved spans are
    /// proved within it, PF3845) without asking for a width the points' searches never give.
    #[must_use]
    pub fn near_at(allowance: f64, scale: f64) -> Self {
        let floor = 4.0 * point_floor(scale);
        match Self::near(allowance) {
            Self::Decide { allowance, width } => Self::Decide {
                allowance,
                width: width.max(floor),
            },
            other => other,
        }
    }

    /// [`Aim::Width`] at four times the floor of a point's own distance search at `scale`
    /// (the largest coordinate the search reads), `1e-12 (1 + scale)`: the finest width whose
    /// inner searches still aim at a quarter of it, so a narrower width is met, where it is,
    /// only by the pieces between points held at their floor. A caller recording a gap as a bound asks this, so the bound
    /// is the gap to the search's own resolution at that scale, past it by at most this width
    /// (row PF3159: a mouth's corner records, a gap the zone to rounding, where a width as a
    /// share of the zone would state the zone raised by that share).
    #[must_use]
    pub fn finest(scale: f64) -> Self {
        Self::Width(4.0 * point_floor(scale))
    }

    /// [`Aim::Bound`] for `allowance` at [`Aim::finest`]'s width at `scale`: the check's
    /// question, and where the gap is within the allowance, the bracket to the search's own
    /// resolution, so the bound a caller records is past the gap by at most that width.
    /// `None` where that width is not under `under` (the width the caller's own aim already
    /// asks: a far frame's resolution, `scale` 1e5, is 4e-7, wider than a 64th of the zone,
    /// row PF3550), or where `surface` is not of an analytic kind: a NURBS or procedural
    /// surface's point is a search of its own whose bracket is about that width wide, so a
    /// search to it may never end (a rational quarter cylinder of radius 5 at the zone off a
    /// line, its bracket held at 2.82e-11 against a width of 2.8e-11 through 5e7 units).
    /// There the caller asks [`Aim::Against`] the allowance.
    #[must_use]
    pub fn bound_at(allowance: f64, scale: f64, surface: &Surface, under: f64) -> Option<Self> {
        let width = 4.0 * point_floor(scale);
        (width < under && kind_of(surface).is_some()).then_some(Self::Bound { allowance, width })
    }

    fn check(self) -> Result<Self, GapError> {
        match self {
            Self::Width(w) if w.is_finite() && w > 0.0 => Ok(self),
            Self::Against(a) if a.is_finite() && a >= 0.0 => Ok(self),
            Self::Decide { allowance, .. } | Self::Bound { allowance, .. }
                if !(allowance.is_finite() && allowance >= 0.0) =>
            {
                Err(GapError::BadAim { value: allowance })
            }
            Self::Decide { width, .. } | Self::Bound { width, .. }
                if !(width.is_finite() && width > 0.0) =>
            {
                Err(GapError::BadAim { value: width })
            }
            Self::Decide { .. } | Self::Bound { .. } => Ok(self),
            Self::Width(value) | Self::Against(value) => Err(GapError::BadAim { value }),
        }
    }

    /// Whether `b` straddles the aim's allowance ([`Bracket::exceeds`] undecided); never for
    /// [`Aim::Width`], which has none.
    fn straddles(self, b: Bracket) -> bool {
        self.unbounded_meets_past()
            .is_some_and(|a| b.exceeds(a).is_none())
    }

    /// Whether the bracket `b` meets the aim: the search ends there.
    #[must_use]
    pub fn met(self, b: Bracket) -> bool {
        match self {
            Self::Width(w) => b.width() <= w,
            Self::Against(a) => b.exceeds(a).is_some(),
            Self::Decide { allowance, width } => {
                b.exceeds(allowance).is_some() || b.width() <= width
            }
            Self::Bound { allowance, width } => match b.exceeds(allowance) {
                Some(true) => true,
                Some(false) => b.width() <= width,
                None => false,
            },
        }
    }

    /// The lower end a bracket whose upper end is not finite must pass to meet the aim: the
    /// allowance of [`Aim::Against`], [`Aim::Decide`] and [`Aim::Bound`], which such a
    /// bracket meets only by exceeding it ([`Bracket::exceeds`]); `None` for [`Aim::Width`],
    /// which it never meets.
    const fn unbounded_meets_past(self) -> Option<f64> {
        match self {
            Self::Width(_) => None,
            Self::Against(a)
            | Self::Decide { allowance: a, .. }
            | Self::Bound { allowance: a, .. } => Some(a),
        }
    }

    /// The gap a point's own search may leave (the NURBS nearest point search's
    /// certified gap, through which the point's bracket is padded by about twice it): an
    /// eighth of the width the search ends at, so the points' brackets keep three quarters of
    /// it for the pieces between them. None (the search's own relative gap) for
    /// [`Aim::Against`], which ends at a bracket of any width, and for [`Aim::Decide`], whose
    /// callers want the allowance decided where they can and read a straddle as undecided: a
    /// wider point gap would leave more brackets straddling it (row SD157).
    fn point_gap(self) -> f64 {
        match self {
            Self::Width(w) => 0.125 * w,
            Self::Against(_) | Self::Decide { .. } | Self::Bound { .. } => 0.0,
        }
    }

    /// The width a bracket at a point has to come under for the aim to be met in all but a sliver
    /// of cases: its own, and for [`Aim::Against`], which has none, the share of the allowance
    /// [`Aim::near`] stops at.
    fn asks(self) -> f64 {
        match self {
            Self::Width(width) | Self::Decide { width, .. } | Self::Bound { width, .. } => width,
            Self::Against(allowance) => NEAR * allowance,
        }
    }

    /// The aim for a bracket that can never be narrower than `by` more than the aim's width:
    /// a distance read through a net within `bound` of the surface is bracketed at least
    /// `2 bound` wide (the net's gap less and plus the bound), so a width the net's own gap
    /// would have to meet is asked of it, and the search ends there (`PF1648`), never
    /// refining pieces that cannot narrow the bracket. The allowance is not moved.
    fn widened(self, by: f64) -> Self {
        match self {
            Self::Width(w) => Self::Width(round_up(w + by)),
            Self::Against(_) => self,
            Self::Decide { allowance, width } => Self::Decide {
                allowance,
                width: round_up(width + by),
            },
            Self::Bound { allowance, width } => Self::Bound {
                allowance,
                width: round_up(width + by),
            },
        }
    }

    /// Whether a bracket under the allowance is wider than the width asked of a straddling one.
    fn loose(self, b: Bracket) -> bool {
        matches!(self, Self::Decide { allowance, width } if b.upper <= allowance && b.width() > width)
    }

    /// The upper bound at or under which a bracket from zero meets the aim.
    fn reach(self) -> f64 {
        match self {
            Self::Width(w) => w,
            Self::Against(a)
            | Self::Decide { allowance: a, .. }
            | Self::Bound { allowance: a, .. } => a,
        }
    }

    /// A bound on a distance's piece at or under which a search never cuts that piece:
    /// every lower end is at least zero, so the bracket then meets the aim's width or
    /// decides its allowance.
    fn fine(self) -> f64 {
        match self {
            Self::Width(w) => w,
            Self::Against(a) => a,
            Self::Decide { allowance, width } | Self::Bound { allowance, width } => {
                allowance.max(width)
            }
        }
    }

    /// The narrowest bracket the aim may need: its width, or for [`Aim::Against`] its
    /// allowance (a bracket that wide about the allowance decides nothing). A read through a
    /// net within `bound` is never narrower than `2 bound`, so where that is past this the
    /// net cannot answer and a definition's own formula is read instead (row PF1756).
    fn precision(self) -> f64 {
        match self {
            Self::Width(w) | Self::Decide { width: w, .. } | Self::Bound { width: w, .. } => w,
            Self::Against(a) => a,
        }
    }

    /// The distance at a point under which an outer search to this aim never reads the
    /// point's lower end, so the point's own search (its distance to a curve) may end on
    /// its upper end alone: [`Aim::Against`] `a` and [`Aim::Decide`] end on a lower end past
    /// the allowance, and [`Aim::Decide`] on a straddling bracket at most `width` wide, whose
    /// lower end is past `allowance - width`; a point whose distance is at most that raises
    /// the search's lower end to neither, and its upper end is the bound either way. `None`
    /// for [`Aim::Width`] and [`Aim::Bound`], which narrow the bracket below the allowance
    /// too. Rounded down, so that a point at the line is still searched (row PF5215).
    fn point_enough(self) -> Option<f64> {
        match self {
            Self::Against(a) => Some(a.next_down()),
            Self::Decide { allowance, width } => {
                let e = round_down(allowance - width).next_down();
                (e > 0.0).then_some(e)
            }
            Self::Width(_) | Self::Bound { .. } => None,
        }
    }

    /// The width an inner search (a point's distance to a curve) aims for.
    fn inner(self, scale: f64) -> f64 {
        let floor = point_floor(scale);
        match self {
            Self::Width(w) => (w / 4.0).max(floor),
            Self::Against(a) => (a * 1e-3).max(floor),
            Self::Decide { allowance, width } | Self::Bound { allowance, width } => {
                (allowance * 1e-3).min(width / 4.0).max(floor)
            }
        }
    }
}

/// The width under which an inner search (a point's distance to a curve or surface) at
/// `scale`, the largest coordinate it reads, is not asked to narrow: rounding at that scale.
/// Only a point that holds up a curve pair's decision is read finer ([`Field::refined`]).
fn point_floor(scale: f64) -> f64 {
    1e-12 * (1.0 + scale)
}

/// Why a gap search ended before its [`Aim`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Short {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
    /// The pieces that keep the bracket open cannot be cut finer in floating point, or a
    /// point or such a piece holds its upper end unbounded where no cut could meet the aim
    /// (row PF5558).
    Precision,
    /// A search inside the gap's (the nearest point of a NURBS surface) failed: the
    /// kernel's own fault.
    Defect(&'static str),
    /// A seam reaches a side of a NURBS surface collapsed to a point where the net does not
    /// prove the normal has a limit along it (its `S_t` or `S_st × S_t` may vanish there):
    /// the seam's angle at that point is not bounded by the proof ([`seam_angle`]).
    DegenerateApex,
}

impl fmt::Display for Short {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("the caller stopped the search"),
            Self::Precision => f.write_str(
                "the pieces that keep the bracket open cannot be cut finer in floating point",
            ),
            Self::Defect(what) => write!(f, "the search failed inside: {what}"),
            Self::DegenerateApex => f.write_str(
                "the seam reaches a collapsed side whose normal the net does not prove has a limit",
            ),
        }
    }
}

/// Why a gap has no bracket that meets its aim.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum GapError {
    /// The search ended first; `reached` holds the gap.
    Undecided {
        /// The bracket reached.
        reached: Bracket,
        /// Why it ended.
        why: Short,
    },
    /// The range is not finite, or the geometry over it cannot be enclosed (a value
    /// overflows).
    NotFinite,
    /// The aim's value is not finite, or not above zero (a width) or negative (an
    /// allowance).
    BadAim {
        /// The value given.
        value: f64,
    },
    /// The surface is procedural, not exactly its net (a blend's is, and is read as that
    /// NURBS surface), and its net's bound is not certified over its whole domain: a
    /// curve's gap from it ([`curve_surface_gap`]) would need the nearest point past the
    /// net's box too, and that arm is not built. A pcurve's gap ([`pcurve_edge_gap`])
    /// reads the net, widened by its bound.
    Procedural,
}

impl GapError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Undecided {
                why: Short::Exhausted(_),
                ..
            } => ErrorKind::Exhausted,
            Self::Undecided {
                why: Short::Stopped,
                ..
            } => ErrorKind::Cancelled,
            Self::Undecided {
                why: Short::Precision | Short::DegenerateApex,
                ..
            }
            | Self::Procedural => ErrorKind::Unsupported,
            Self::Undecided {
                why: Short::Defect(_),
                ..
            } => ErrorKind::Defect,
            Self::NotFinite | Self::BadAim { .. } => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Undecided {
                why: Short::Exhausted(_),
                ..
            } => "gap_exhausted",
            Self::Undecided {
                why: Short::Stopped,
                ..
            } => "gap_stopped",
            Self::Undecided {
                why: Short::Precision,
                ..
            } => "gap_precision",
            Self::Undecided {
                why: Short::DegenerateApex,
                ..
            } => "gap_degenerate_apex",
            Self::Undecided {
                why: Short::Defect(_),
                ..
            } => "gap_defect",
            Self::NotFinite => "gap_not_finite",
            Self::BadAim { .. } => "gap_bad_aim",
            Self::Procedural => "gap_procedural",
        }
    }
}

impl fmt::Display for GapError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Undecided { reached, why } => {
                let why = match why {
                    Short::Exhausted(_) => "the budget ran out",
                    Short::Stopped => "it was stopped",
                    Short::Precision => "floating point cannot cut finer",
                    Short::DegenerateApex => "a collapsed side's normal has no proved limit",
                    Short::Defect(reason) => reason,
                };
                write!(
                    f,
                    "the gap is undecided in [{}, {}]: {why}",
                    reached.lower, reached.upper
                )
            }
            Self::NotFinite => f.write_str("the range or the geometry over it is not finite"),
            Self::BadAim { value } => {
                write!(f, "the aim {value} is not a valid width or allowance")
            }
            Self::Procedural => f.write_str("the gap to a procedural surface is not built"),
        }
    }
}

impl std::error::Error for GapError {}

// ---------------------------------------------------------------------------------------
// Second-order forward differentiation in intervals: [`Jet2`] and the bounds from it live in
// `scx_num::jet` (moved there for FT3's fit certificate, 77 §1.1).

fn jets3(p: Point3<Ivl>, d1: Vec3<Ivl>, d2: Vec3<Ivl>) -> [Jet2; 3] {
    [
        Jet2::new(p.x, d1.x, d2.x),
        Jet2::new(p.y, d1.y, d2.y),
        Jet2::new(p.z, d1.z, d2.z),
    ]
}

// ---------------------------------------------------------------------------------------
// The search.

/// What a search maximizes: `d` at a point (with a mark the piece bound may use) and an
/// upper bound on `d` over a piece between two marked points.
trait Field {
    type Mark: Copy;
    fn at(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<(Bracket, Self::Mark), Short>;
    /// An upper bound on `d` over the piece `[a, b]` (infinite where none is proved), or
    /// why the field cannot bound it: a field whose bound does work of its own charges
    /// `budget` and polls `stop`.
    fn over(
        &self,
        a: (f64, Self::Mark),
        b: (f64, Self::Mark),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Short>;
    /// As [`Field::at`] at `t` strictly between the evaluated points `a` and `b`, whose
    /// marks a field with a search of its own at a point may start that search from.
    fn between(
        &self,
        t: f64,
        _a: (f64, Self::Mark),
        _b: (f64, Self::Mark),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Bracket, Self::Mark), Short> {
        self.at(t, budget, stop)
    }
    /// A point `t` strictly between the evaluated points `a` and `b` (or, where `a` is `b`,
    /// the next cut of a run after it) shown by less work than
    /// [`Field::between`] to be at most `floor`, the largest lower end the search has seen:
    /// a bracket of `d` there with its upper end at most `floor` (its lower end is then no
    /// use to the search), and a mark the piece bounds may use; `None` where the field has no
    /// such shortcut or could not show it. Taking it never moves the search's lower end
    /// ([`Field::between`]'s lower end there is at most the distance, so at most `floor`,
    /// too) and never raises its upper end (`floor` is under it already); only the marks,
    /// and so the piece bounds after, may differ, each still a bound (row SD157, ruled
    /// 12-07 (2): decisions and geometry the same, recorded brackets may move).
    fn under(
        &self,
        _t: f64,
        _a: (f64, Self::Mark),
        _b: (f64, Self::Mark),
        _floor: f64,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<Option<(Bracket, Self::Mark)>, Short> {
        Ok(None)
    }
    /// Whether a point's bracket leaves the aim open and could be read finer than
    /// [`Field::at`] reads it ([`Field::refined`]).
    fn open(&self, _: Bracket) -> bool {
        false
    }
    /// The bracket at the [`Field::open`] point `t` read finer from its mark, or `None` where
    /// rounding keeps it open.
    fn refined(
        &self,
        _t: f64,
        _mark: Self::Mark,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<Option<Bracket>, Short> {
        Ok(None)
    }
}

/// A field searched through a borrow ([`search_from`]'s callers keep theirs).
impl<F: Field> Field for &F {
    type Mark = F::Mark;
    fn at(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<(Bracket, Self::Mark), Short> {
        (**self).at(t, budget, stop)
    }
    fn over(
        &self,
        a: (f64, Self::Mark),
        b: (f64, Self::Mark),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Short> {
        (**self).over(a, b, budget, stop)
    }
    fn between(
        &self,
        t: f64,
        a: (f64, Self::Mark),
        b: (f64, Self::Mark),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Bracket, Self::Mark), Short> {
        (**self).between(t, a, b, budget, stop)
    }
    fn under(
        &self,
        t: f64,
        a: (f64, Self::Mark),
        b: (f64, Self::Mark),
        floor: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Bracket, Self::Mark)>, Short> {
        (**self).under(t, a, b, floor, budget, stop)
    }
    fn open(&self, b: Bracket) -> bool {
        (**self).open(b)
    }
    fn refined(
        &self,
        t: f64,
        mark: Self::Mark,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Bracket>, Short> {
        (**self).refined(t, mark, budget, stop)
    }
}

#[derive(Clone, Copy)]
struct Piece<M> {
    upper: f64,
    a: (f64, M),
    b: (f64, M),
}

impl<M> PartialEq for Piece<M> {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl<M> Eq for Piece<M> {}
impl<M> PartialOrd for Piece<M> {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl<M> Ord for Piece<M> {
    /// The larger bound first, then the earlier piece: deterministic.
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.a.0.total_cmp(&self.a.0))
    }
}

/// `sup_t d(t)` over the pieces between consecutive `cuts`, to `aim`, and the `t` of the
/// largest lower bound at a point. The bracket is of `d` as the field gives it (a negated
/// distance for a nearest): the callers clamp.
fn search<F: Field>(
    field: &F,
    cuts: &[f64],
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Bracket, f64), GapError> {
    search_from(field, &[cuts], None, aim, budget, stop)
}

/// As [`search`], over the pieces of several `runs` of cuts (none between two runs), with
/// `given`, a point already evaluated (its parameter and bracket), counted among the points
/// but not cut at: its lower end can end the search early, and the pieces are the cuts'
/// alone.
fn search_from<F: Field, C: AsRef<[f64]>>(
    field: &F,
    runs: &[C],
    given: Option<(f64, Bracket)>,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Bracket, f64), GapError> {
    Search::start(field, runs, given, budget, stop)?.run(aim, budget, stop)
}

/// A search's points and pieces between aims: [`Search::run`] refines them until an aim is
/// met and leaves them as they are, so a further aim carries on from there, not from the
/// cuts again (row SD157). A piece is dropped only where its bound is at or under the
/// largest lower end seen, which no later aim lowers, so what is left holds the gap's
/// supremum for any aim.
struct Search<F: Field> {
    field: F,
    /// The largest lower end at a point, and its parameter.
    lower: (f64, f64),
    /// The largest upper end at a point, but for those in `open`.
    upper_pts: f64,
    /// The points that may still be read finer.
    open: Open<F::Mark>,
    /// The largest bound of a piece too narrow to cut.
    stuck: f64,
    heap: BinaryHeap<Piece<F::Mark>>,
    /// A further aim watched for while [`Search::run`] runs to another, and the first
    /// bracket that met it (with the `t` of its lower end): the bracket a search run to the
    /// watched aim from the start ends at, as the pieces are cut in the same order whatever
    /// the aim.
    watch: Option<(Aim, Option<(Bracket, f64)>)>,
    /// Where set, a carried run's check that its bracket narrows ([`Narrowing`]).
    narrowing: Option<Narrowing>,
    /// The budget's units used when the search began.
    began: u64,
    /// Once the bracket's upper end is held ([`Search::run`]), the check that the search
    /// still closes on its allowance ([`Held`]).
    held: Option<Held>,
}

/// The points of a search whose own brackets leave its aim open ([`Field::open`], row
/// PF10652). A point's upper end stays in the search's bracket however the pieces are cut. Far
/// from the origin a point is read only to rounding there ([`point_floor`]), which can be wider
/// than the width asked, and then no cut decides the gap: a spline half a zone off an arc at
/// z 10,000 ran to its budget on the bracket it had after 2,000 units. So such a point is read
/// finer, but only once it holds the bracket's upper end: most searches end first, on a
/// lower end past the allowance.
struct Open<M> {
    /// Each a piece of no length, bounded by the point's upper end.
    points: BinaryHeap<Piece<M>>,
    /// Whether points are still kept here: until rounding or the work held one.
    kept: bool,
    /// The largest upper end, as first read, of a point read finer.
    first: f64,
    /// The units spent on reading points finer.
    spent: u64,
}

/// The work [`Open`]'s points may take in a search that has done less itself, in budget units;
/// past it they take no more than the rest of the search has, so they at most double it.
const REFINE: u64 = 1 << 8;

impl<M: Copy> Open<M> {
    const fn new() -> Self {
        Self {
            points: BinaryHeap::new(),
            kept: true,
            first: f64::NEG_INFINITY,
            spent: 0,
        }
    }

    /// The work at which a search ends that had done `used` units when it first read a point
    /// finer: twice that, or twice [`WITNESS`], or [`REFINE`] where no piece is left bounded
    /// past the allowance. As first read, that point would have ended it near there
    /// ([`Search::run`]); a gap at its allowance to rounding ran on 190 times as long, to a
    /// bracket that straddles it all the same.
    fn end(used: u64, past: bool) -> u64 {
        let least = if past { WITNESS } else { REFINE };
        used.max(least).saturating_mul(2)
    }

    /// Takes the point `t` of mark `m` with the upper end `upper`.
    fn push(&mut self, t: f64, m: M, upper: f64) {
        self.points.push(Piece {
            upper,
            a: (t, m),
            b: (t, m),
        });
    }

    /// The largest upper end of a point here.
    fn upper(&self) -> f64 {
        self.points.peek().map_or(f64::NEG_INFINITY, |p| p.upper)
    }

    /// The bracket at `p` read finer by `field`, within the work these points may take in a
    /// search that has used `used` units; `None` where it stays open, for its rounding or
    /// because that share ran out. [`Short::Exhausted`] where `budget` itself ran out. `stop`
    /// is polled before and after, so whatever `field` answers, a stop set meanwhile is a stop.
    fn read<F: Field<Mark = M>>(
        &mut self,
        field: &F,
        p: &Piece<M>,
        used: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Bracket>, Short> {
        stop.check().map_err(|_| Short::Stopped)?;
        self.first = self.first.max(p.upper);
        let most = used.saturating_sub(self.spent).max(REFINE);
        let share = most.saturating_sub(self.spent);
        let short = budget.remaining() < share;
        let mut own = Budget::new(share.min(budget.remaining()));
        let got = field.refined(p.a.0, p.a.1, &mut own, stop);
        // The unit that did not fit was not done: it is charged only where `budget` refused it.
        let took = own.used().min(own.limit());
        self.spent = self.spent.saturating_add(took);
        budget.record(took);
        stop.check().map_err(|_| Short::Stopped)?;
        match got {
            Ok(b) => Ok(b.filter(|&b| !field.open(b))),
            Err(Short::Exhausted(_)) if short => {
                let over = own.used().saturating_sub(took);
                budget.charge(over).map_err(Short::Exhausted)?;
                Ok(None)
            }
            Err(Short::Exhausted(_)) => Ok(None),
            Err(why) => Err(why),
        }
    }
}

/// The work past which a search for [`Aim::Against`] is asked, each time its work has doubled,
/// whether its bracket still narrows ([`Search::run`], row PF7383).
const LONG: u64 = 1 << 16;

/// The least extra work a search held by a point's own upper end is given to find a witness
/// ([`Search::run`], row PF7383), in budget units: far more cuts than a peak past the allowance
/// needs, each halving the piece it lies in.
const WITNESS: u64 = 1 << 12;

/// A carried run's guard ([`staged`], row PF3550): each time the work since the search
/// began has doubled, the bracket must be narrower than it was the last time, else the run
/// ends [`Short::Precision`]. A bracket held by its points' own enclosures (a NURBS point's
/// distance is a search of its own, its lower end padded by its rounding) narrows no
/// further however its pieces are cut: a rational quarter cylinder the zone off a line held
/// its bracket at 2.82e-11 against an asked 2.8e-11 through 5e7 units. A bracket that is
/// narrowing does so as its top pieces are cut, which costs no more than the work that
/// made them, so a doubling of the work narrows it. Only a run carried to an
/// [`Aim::Bound`] is guarded: that aim's width is the search's own resolution, where a
/// bracket may stop; a run carried to [`Aim::Against`] or [`Aim::Width`] ends as before (on
/// its aim, the budget or [`Short::Precision`]), so its callers' answers do not move.
#[derive(Clone, Copy)]
struct Narrowing {
    /// The budget's units used when the search began.
    began: u64,
    /// The budget's units used at which the bracket is next compared.
    next: u64,
    /// The bracket's width when it was last compared.
    width: f64,
}

/// A held search's guard (row PF5628), on the work past the point where the search used to
/// end. Once no piece left is bounded above `stuck` (the largest bound of a piece too narrow
/// to cut), no cut lowers the bracket's upper end, and the search ended there undecided.
/// Only a lower end past the allowance can still meet the aim, and it lies in a piece
/// bounded past the allowance; such pieces are now cut on, the search up to that point
/// unchanged. Each time the work since the search began has doubled, the largest bound left
/// must be past the allowance by at most half what it was the last time, else the search
/// ends [`Short::Precision`], as [`Narrowing`] ends a bracket that stopped narrowing: a
/// resource policy on the extra work, not a proof that no witness is left (a finite plateau
/// cut on may yet expose a peak). An excess still infinite at a check (`stuck` infinite and
/// a piece bounded by infinity) has not halved: one uncuttable piece bounded by infinity
/// does not show that the others cannot be cut to a witness, but the search had already
/// ended there, and the extra work it is given is bounded so. A lower end past the
/// allowance under a peak is read as its top pieces are cut, at a cost no more than the
/// work that made them (t2 1218zz97: one cut); a gap that runs at the allowance to rounding
/// is not. There every piece's bound sits a few roundings over the allowance, and its
/// points' lower ends a few under: a join's column on a curved wall held every bound
/// 2.8e-17 over an allowance of 1.0000000107e-5 through ten million units, and a wall
/// block's crevice closed in on its allowance by 3% each time the work doubled.
#[derive(Clone, Copy)]
struct Held {
    /// The budget's units used at which the search is next compared.
    next: u64,
    /// How far the largest bound left was past the allowance when last compared.
    over: f64,
}

impl<F: Field> Search<F> {
    /// The points of `runs` (and `given`, see [`search_from`]) evaluated, and the pieces
    /// between them bounded.
    fn start<C: AsRef<[f64]>>(
        field: F,
        runs: &[C],
        given: Option<(f64, Bracket)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, GapError> {
        let first = runs.first().and_then(|r| r.as_ref().first().copied());
        let mut lower = (f64::NEG_INFINITY, first.unwrap_or(0.0));
        let mut upper_pts = f64::NEG_INFINITY;
        if let Some((t, b)) = given {
            lower = (b.lower, t);
            upper_pts = b.upper;
        }
        let began = budget.used();
        let stuck = f64::NEG_INFINITY;
        let mut heap = BinaryHeap::new();
        let mut open = Open::new();
        for cuts in runs {
            let cuts = cuts.as_ref();
            let mut marks = Vec::with_capacity(cuts.len());
            for &t in cuts {
                let undecided = |why| GapError::Undecided {
                    reached: Bracket {
                        lower: lower.0,
                        upper: f64::INFINITY,
                    },
                    why,
                };
                // A cut shown cheaply to be within the largest lower end so far raises
                // neither end of the bracket ([`Field::under`], from the cut before it).
                let cheap = match marks.last() {
                    Some(&prev) => field
                        .under(t, prev, prev, lower.0, budget, stop)
                        .map_err(undecided)?,
                    None => None,
                };
                let (b, m) = match cheap {
                    Some(got) => got,
                    None => field.at(t, budget, stop).map_err(undecided)?,
                };
                if b.lower > lower.0 {
                    lower = (b.lower, t);
                }
                if field.open(b) {
                    open.push(t, m, b.upper);
                } else {
                    upper_pts = upper_pts.max(b.upper);
                }
                marks.push((t, m));
            }
            for (&a, &b) in marks.iter().zip(marks.iter().skip(1)) {
                let upper = field
                    .over(a, b, budget, stop)
                    .map_err(|why| GapError::Undecided {
                        reached: Bracket {
                            lower: lower.0,
                            upper: f64::INFINITY,
                        },
                        why,
                    })?;
                heap.push(Piece { upper, a, b });
            }
        }
        Ok(Self {
            field,
            lower,
            upper_pts,
            open,
            stuck,
            heap,
            watch: None,
            narrowing: None,
            began,
            held: None,
        })
    }

    /// The bracket once it meets `aim`, from the points and pieces as they are, and the
    /// `t` of the largest lower end at a point.
    ///
    /// From the first point read finer ([`Open`]) the search works under a limit of its own,
    /// the caller's or [`Open::end`], whichever is less, and everything it asks (a reading, a
    /// cut, the searches inside them) is charged against that. Where the limit ends it, a
    /// bracket that already meets the aim is the answer, and the unit that did not fit is not
    /// charged: an answer never uses more than it was granted. Without one it ends
    /// [`Short::Exhausted`] where the caller's limit was the one, else [`Short::Precision`].
    /// A stop is a stop, whatever was reached. Such a search may end inside a cut, the piece
    /// taken, so it is not run again; only curve pairs have such points, each run once.
    fn run(
        &mut self,
        aim: Aim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Bracket, f64), GapError> {
        let mut met = None;
        // On the caller's own count, so what is due at so many units is due when it was.
        let mut own = *budget;
        let got = self.run_on(aim, &mut met, &mut own, stop);
        let spent = own.used().saturating_sub(budget.used());
        let fits = spent.min(own.limit().saturating_sub(budget.used()));
        let Err(GapError::Undecided { reached, why }) = got else {
            budget.record(spent);
            return got;
        };
        let private = own.limit() < budget.limit();
        match (why, met) {
            (Short::Precision | Short::Exhausted(_), Some(met)) => {
                budget.record(fits);
                if stop.is_set() {
                    let why = Short::Stopped;
                    return Err(GapError::Undecided { reached, why });
                }
                Ok(met)
            }
            (Short::Exhausted(_), None) if private => {
                budget.record(fits);
                let why = Short::Precision;
                Err(GapError::Undecided { reached, why })
            }
            _ => {
                budget.record(spent);
                got
            }
        }
    }

    /// [`Search::run`]; `met` is set to a bracket that meets [`Aim::Decide`] by its width
    /// alone where a lower end past the allowance is still looked for.
    fn run_on(
        &mut self,
        aim: Aim,
        met: &mut Option<(Bracket, f64)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Bracket, f64), GapError> {
        let Self {
            field,
            lower,
            upper_pts: firm,
            open,
            stuck,
            heap,
            watch,
            narrowing,
            began,
            held: held_since,
        } = self;
        // a further aim's allowance is its own
        *held_since = None;
        let mut by_point: Option<Held> = None;
        let mut long = LONG;
        let mut last = f64::INFINITY;
        let mut witness: Option<Held> = None;
        loop {
            let largest = heap.peek().map_or(f64::NEG_INFINITY, |p| p.upper);
            let upper_pts = firm.max(open.upper());
            let top = largest.max(upper_pts).max(*stuck).max(lower.0);
            let now = Bracket {
                lower: lower.0,
                upper: top,
            };
            if let Some((w, seen @ None)) = watch
                && w.met(now)
            {
                *seen = Some((now, lower.1));
            }
            if aim.met(now) {
                // The width alone meets the aim, and only because a point was read finer: as
                // first read, that point kept the search looking for a lower end past the
                // allowance, which says more than a straddling bracket. It is looked for as
                // long as the pieces close on the allowance ([`Held`]).
                let over = match aim {
                    Aim::Decide { allowance, width }
                        if now.exceeds(allowance).is_none()
                            && round_down(open.first - lower.0) > width =>
                    {
                        largest - allowance
                    }
                    _ => 0.0,
                };
                let used = budget.used();
                let ends = match witness {
                    _ if over <= 0.0 => true,
                    Some(h) => used >= h.next && !(over.is_finite() && over <= 0.5 * h.over),
                    None => false,
                };
                if ends {
                    return Ok((now, lower.1));
                }
                if witness.is_none_or(|h| used >= h.next) {
                    let more = used.saturating_sub(*began).max(WITNESS);
                    witness = Some(Held {
                        next: used.saturating_add(more),
                        over,
                    });
                }
                *met = Some((now, lower.1));
            }
            let undecided = |why| GapError::Undecided { reached: now, why };
            // A point whose bracket has no finite upper end, or a piece too narrow to cut
            // that has none (a pcurve enclosed a rounding past a net's box, row PF5558),
            // holds the bracket's upper end at infinity for good: no cut lowers either. The
            // aim is then met only by a lower end past its allowance ([`Aim::met`]), and a
            // lower end is a point's, at most the bound of the piece the point lies in. So
            // where no piece left is bounded above the allowance, or the aim asks a width,
            // nothing the search could still do meets it: it ends here, as it would on the
            // budget, with the bracket it has. Exact: the answer is the same undecided gap
            // (only its reached lower end, and the budget left for the questions after,
            // may differ; SD157's rule, 12-07 (2)).
            // perf: row PF5558 (a screw blade's round rail on its flank spent the check's
            // whole budget, 9.7M units, ~235 s, on one use before this).
            if upper_pts.max(*stuck) == f64::INFINITY {
                let futile = match aim.unbounded_meets_past() {
                    None => true,
                    Some(a) => largest <= a,
                };
                if futile {
                    return Err(undecided(Short::Precision));
                }
            }
            // An open point holds the bracket's upper end ([`Open`]). Where one stays open, the
            // others are left as they are: the bracket straddles the allowance for good.
            // perf: row PF10652, at most the work of the search so far, or `REFINE`; and the
            // search ends at `Open::end`.
            if open.upper() >= largest.max(*stuck).max(*firm)
                && let Some(p) = open.points.pop()
            {
                let used = budget.used().saturating_sub(*began);
                if open.first == f64::NEG_INFINITY {
                    let past = aim.unbounded_meets_past().is_some_and(|a| largest > a);
                    let end = began.saturating_add(Open::<F::Mark>::end(used, past));
                    let mut own = Budget::new(end.min(budget.limit()));
                    own.record(budget.used());
                    *budget = own;
                }
                if let Some(b) = open
                    .read(field, &p, used, budget, stop)
                    .map_err(undecided)?
                {
                    if b.lower > lower.0 {
                        *lower = (b.lower, p.a.0);
                    }
                    *firm = firm.max(b.upper.min(p.upper));
                } else {
                    *firm = p.upper;
                    open.points.clear();
                    open.kept = false;
                }
                continue;
            }
            if let Some(n) = narrowing
                && budget.used() >= n.next
            {
                if now.width() >= n.width {
                    return Err(undecided(Short::Precision));
                }
                let used = budget.used();
                n.width = now.width();
                n.next = used.saturating_add((used - n.began).max(1));
            }
            // An allowance rounding cannot reach (row PF7383: a seam's touch 2e-15 past a wall,
            // asked against the 7e-14 two copies may differ by): the search has to end on it.
            // A point's own upper end past the allowance holds the bracket's there for good, so
            // only a witness can meet the aim: none is left where no piece is bounded past the
            // allowance, else it is looked for while the bounds close on it, as under `stuck`
            // below, whose own rule runs as it did. And a search that long has cut its largest
            // pieces, whichever hold it: one whose bracket is not a quarter narrower for twice
            // the work is stopped as too slow, at its rounding or not.
            // perf: no work of its own; the first ends after about `WITNESS` units more, the
            // second within twice the work at which the bracket stopped, `LONG` at least.
            // [`Aim::Decide`] is held the same way where a point's own bracket is wider than the
            // width asked (row PF8341: a line half the zone off a net, its points read to 2e-10
            // and asked to 5e-12): such a point keeps the bracket straddling and wide until a
            // lower end comes past the allowance, or to within the width of that point's upper
            // end. perf: such a search ran on to the budget, for good where that has no limit; it
            // ends after `WITNESS` units more, twice that where it is still closing.
            let past = match aim {
                Aim::Against(a) => Some(a),
                Aim::Decide { allowance, width } => {
                    let near = round_down(upper_pts - width);
                    (lower.0 < near).then(|| allowance.min(near))
                }
                Aim::Width(_) | Aim::Bound { .. } => None,
            };
            if let Some(a) = past {
                let used = budget.used();
                let held = match aim {
                    Aim::Decide { allowance, .. } => upper_pts > allowance,
                    _ => upper_pts > a,
                };
                if held {
                    let over = largest - a;
                    let slow = match by_point {
                        None => false,
                        Some(h) if used < h.next => false,
                        Some(h) => !(over.is_finite() && over <= 0.5 * h.over),
                    };
                    if largest <= a || slow {
                        return Err(undecided(Short::Precision));
                    }
                    if by_point.is_none_or(|h| used >= h.next) {
                        let more = used.saturating_sub(*began).max(WITNESS);
                        by_point = Some(Held {
                            next: used.saturating_add(more),
                            over,
                        });
                    }
                }
                let spent = used.saturating_sub(*began);
                if matches!(aim, Aim::Against(_)) && spent >= long {
                    let width = now.width();
                    if !(width.is_finite() && width <= 0.75 * last) {
                        return Err(undecided(Short::Precision));
                    }
                    last = width;
                    long = spent.saturating_mul(2);
                }
            }
            // Where no piece left is bounded above `stuck`, the largest bound of a piece too
            // narrow to cut, no cut lowers the bracket's upper end: the search used to end
            // here, undecided, and everything before this point is as it was. What it could
            // still find is a strict witness, a lower end past the aim's allowance
            // ([`Aim::unbounded_meets_past`]), at most the largest bound left; where a piece
            // left is bounded past the allowance it is cut on (row PF5628, t2 1218zz97: a
            // piece under a narrow piece's bound held the witness) while it closes on the
            // allowance ([`Held`]), and the search ends where it did otherwise. So it decides
            // whatever it decided before, and more only past that point; the extra work
            // takes budget from the questions after (SD157's rule, 12-07 (2)). A width aim
            // still ends here. With `stuck` infinite it cannot be met; with `stuck` finite,
            // a lower end rising to it could meet it (an uncuttable piece bounded by 1 at
            // `d = 0`, beside a piece bounded by 1 whose middle reads 1, closes the width in
            // one read), so ending here keeps the old cutoff, nothing more; [`Aim::Decide`]'s
            // width has the same caveat.
            if held_since.is_some() || largest <= *stuck {
                let Some(past) = aim.unbounded_meets_past().filter(|&a| largest > a) else {
                    return Err(undecided(Short::Precision));
                };
                // perf: row PF5628, the extra work is about the work before (doubled again
                // each time the excess halves); it ended at once before.
                let over = largest - past;
                let used = budget.used();
                let next = used.saturating_add(used.saturating_sub(*began).max(1));
                match held_since {
                    None => *held_since = Some(Held { next, over }),
                    Some(h) if used >= h.next => {
                        if !(over.is_finite() && over <= 0.5 * h.over) {
                            return Err(undecided(Short::Precision));
                        }
                        *h = Held { next, over };
                    }
                    Some(_) => {}
                }
            }
            let Some(p) = heap.pop() else {
                return Err(undecided(Short::Precision));
            };
            let (a, b) = (p.a.0, p.b.0);
            let m = a + (b - a) / 2.0;
            if !(m > a && m < b) {
                *stuck = stuck.max(p.upper);
                continue;
            }
            stop.check().map_err(|_| undecided(Short::Stopped))?;
            // A middle shown cheaply to be within the largest lower end raises neither end
            // of the bracket, so it needs no full evaluation ([`Field::under`]).
            let (bm, mark) = match field
                .under(m, p.a, p.b, lower.0, budget, stop)
                .map_err(undecided)?
            {
                Some(got) => got,
                None => field
                    .between(m, p.a, p.b, budget, stop)
                    .map_err(undecided)?,
            };
            if bm.lower > lower.0 {
                *lower = (bm.lower, m);
            }
            if open.kept && field.open(bm) {
                open.push(m, mark, bm.upper);
            } else {
                *firm = firm.max(bm.upper);
            }
            for (x, y) in [(p.a, (m, mark)), ((m, mark), p.b)] {
                let upper = field.over(x, y, budget, stop).map_err(undecided)?;
                if upper > lower.0 {
                    heap.push(Piece { upper, a: x, b: y });
                }
            }
        }
    }
}

/// A distance's bracket from [`search`], its lower bound not below zero.
fn distance(r: Result<(Bracket, f64), GapError>) -> Result<Bracket, GapError> {
    let clamp = |b: Bracket| Bracket {
        lower: b.lower.max(0.0),
        upper: b.upper,
    };
    match r {
        Ok((b, _)) => Ok(clamp(b)),
        Err(GapError::Undecided { reached, why }) => Err(GapError::Undecided {
            reached: clamp(reached),
            why,
        }),
        Err(e) => Err(e),
    }
}

/// `[lo, hi]` cut at the given breaks strictly inside it, each part in [`FIRST`].
fn cuts_of(lo: f64, hi: f64, breaks: &[f64]) -> Vec<f64> {
    cuts_in(lo, hi, breaks, |_, _| FIRST)
}

/// `[lo, hi]` cut at a polynomial edge's C1 breaks strictly inside it, each part in
/// [`FIRST`]; but where the edge has [`MANY`] parts or more there (a traced curve), a part
/// across which it is a chord, its middle within [`CHORD`] of `reach` of the middle of its
/// ends, starts as one piece. A chord's bound is not widened by a second hodograph, and the
/// search cuts a piece further wherever its bound needs it; so such an edge starts from
/// its corners alone, not from four times as many points. An edge of few parts, or a
/// curved part, starts as before: there the four pieces are fewer tests than the search
/// splitting one piece down. Which cuts start the search is a choice of method only: the
/// bracket meets the aim either way.
fn cuts_at_breaks(lo: f64, hi: f64, breaks: &[f64], curve: &Curve, reach: f64) -> Vec<f64> {
    let inside = breaks.iter().filter(|&&k| k > lo && k < hi).count();
    if inside + 1 < MANY {
        return cuts_of(lo, hi, breaks);
    }
    cuts_in(lo, hi, breaks, |a, b| {
        let (pa, pb) = (curve.point(a), curve.point(b));
        let chord = pa + (pb - pa) * 0.5;
        if curve.point(a + (b - a) * 0.5).distance(chord) <= reach * CHORD {
            1
        } else {
            FIRST
        }
    })
}

/// Parts of a range from which [`cuts_at_breaks`] starts its chord parts as one piece, and
/// spans of a curve from which [`nearest`] drops the far ones.
const MANY: usize = 16;

/// The share of the aim's reach within which a part of an edge is read as a chord
/// ([`cuts_at_breaks`]): a traced curve's chord pieces are straight to rounding, while a
/// curved part within the reach still needs its four pieces.
const CHORD: f64 = 1e-3;

/// `[lo, hi]` cut at the given breaks strictly inside it, each part `[a, b]` in `each(a, b)`
/// equal pieces.
fn cuts_in(lo: f64, hi: f64, breaks: &[f64], each: impl Fn(f64, f64) -> usize) -> Vec<f64> {
    let mut ends = vec![lo];
    ends.extend(breaks.iter().copied().filter(|&k| k > lo && k < hi));
    ends.push(hi);
    ends.sort_by(f64::total_cmp);
    ends.dedup();
    let mut out = vec![lo];
    for (&a, &b) in ends.iter().zip(ends.iter().skip(1)) {
        let each = each(a, b).max(1);
        for i in 1..=each {
            let x = if i == each {
                b
            } else {
                a + (b - a) * (i as f64 / each as f64)
            };
            if x > *out.last().unwrap_or(&lo) {
                out.push(x);
            }
        }
    }
    out
}

/// The knots of a NURBS curve (where its second derivative may jump), else none.
fn knots3(c: &Curve) -> Vec<f64> {
    match c {
        Curve::Nurbs(n) => n.knots().to_vec(),
        _ => Vec::new(),
    }
}

fn knots2(c: &Curve2) -> Vec<f64> {
    match c {
        Curve2::Nurbs(n) => n.knots().to_vec(),
        _ => Vec::new(),
    }
}

fn range(over: &Extent1d) -> Result<(f64, f64), GapError> {
    let (lo, hi) = (over.min(), over.max());
    if lo.is_finite() && hi.is_finite() {
        Ok((lo, hi))
    } else {
        Err(GapError::NotFinite)
    }
}

fn ivl3(p: Point3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

fn ivl3v(p: Vec3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

fn sub3(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

// ---------------------------------------------------------------------------------------
// A curve in a surface's frame.

/// A coordinate as a series in the curve's parameter, interval coefficients: `k0 + k1 t +
/// k2 t^2`, or `k0 + k1 cos t + k2 sin t + k3 cos 2t + k4 sin 2t`.
#[derive(Clone, Copy, Debug)]
enum Series {
    Poly([Ivl; 3]),
    Trig([Ivl; 5]),
}

impl Series {
    fn jet(&self, t: Ivl) -> Jet2 {
        let (two, four) = (Ivl::from(2.0), Ivl::from(4.0));
        match *self {
            Self::Poly(k) => Jet2::new(
                k[0] + (k[1] + k[2] * t) * t,
                k[1] + two * k[2] * t,
                two * k[2],
            ),
            Self::Trig(k) => {
                let (s1, c1) = t.sin_cos();
                let (s2, c2) = (two * t).sin_cos();
                Jet2::new(
                    k[0] + k[1] * c1 + k[2] * s1 + k[3] * c2 + k[4] * s2,
                    k[2] * c1 - k[1] * s1 + two * (k[4] * c2 - k[3] * s2),
                    Ivl::from(0.0) - (k[1] * c1 + k[2] * s1 + four * (k[3] * c2 + k[4] * s2)),
                )
            }
        }
    }

    /// The product of two first-degree series of the same basis.
    fn times(&self, b: &Self) -> Self {
        let h = Ivl::from(0.5);
        match (*self, *b) {
            (Self::Poly(p), Self::Poly(q)) => {
                Self::Poly([p[0] * q[0], p[0] * q[1] + p[1] * q[0], p[1] * q[1]])
            }
            (Self::Trig(p), Self::Trig(q)) => Self::Trig([
                p[0] * q[0] + h * (p[1] * q[1] + p[2] * q[2]),
                p[0] * q[1] + p[1] * q[0],
                p[0] * q[2] + p[2] * q[0],
                h * (p[1] * q[1] - p[2] * q[2]),
                h * (p[1] * q[2] + p[2] * q[1]),
            ]),
            _ => unreachable!("one curve's series share their basis"),
        }
    }

    /// `k0 + k1 cos t + k2 sin t`.
    fn trig(k0: Ivl, k1: Ivl, k2: Ivl) -> Self {
        let z = Ivl::from(0.0);
        Self::Trig([k0, k1, k2, z, z])
    }

    /// `k` times the series; the series itself for one, with no rounding.
    fn scaled(&self, k: Ivl) -> Self {
        if k == Ivl::from(1.0) {
            return *self;
        }
        match *self {
            Self::Poly(p) => Self::Poly(p.map(|x| x * k)),
            Self::Trig(p) => Self::Trig(p.map(|x| x * k)),
        }
    }

    /// A bound on `|series|` over every `t`: the sum of the coefficients' magnitudes (a
    /// trigonometric series only; a polynomial's is infinite).
    fn sup(&self) -> f64 {
        match self {
            Self::Poly(_) => f64::INFINITY,
            Self::Trig(k) => k.iter().fold(0.0, |a, x| round_up(a + x.mag())),
        }
    }

    fn plus(&self, b: &Self) -> Self {
        match (*self, *b) {
            (Self::Poly(p), Self::Poly(q)) => Self::Poly([p[0] + q[0], p[1] + q[1], p[2] + q[2]]),
            (Self::Trig(p), Self::Trig(q)) => Self::Trig([
                p[0] + q[0],
                p[1] + q[1],
                p[2] + q[2],
                p[3] + q[3],
                p[4] + q[4],
            ]),
            _ => unreachable!("one curve's series share their basis"),
        }
    }
}

/// Enclose the stored centre and axes directly. Reconstructing the centre
/// from opposite points widens its enclosure with the major radius, even
/// for a short arc beside the minor axis.
fn conic_parts(curve: &Curve) -> Option<[[Ivl; 3]; 3]> {
    let (frame, a, b, sense) = match curve {
        Curve::Circle(c) => (c.frame(), c.radius(), c.radius(), c.sense()),
        Curve::Ellipse(c) => (c.frame(), c.semi_x(), c.semi_y(), c.sense()),
        _ => return None,
    };
    let (r, s) = (Ivl::from(a.mm()), Ivl::from(b.mm() * sense.sign()));
    Some([
        vec3(frame.origin().to_vec()),
        vec3(*frame.x()).map(|x| r * x),
        vec3(*frame.y()).map(|y| s * y),
    ])
}

/// The same basis for a conic in a plane's parameter space.
fn planar_conic(curve: &Curve2) -> Option<[Series; 2]> {
    let (frame, a, b, sense) = match curve {
        Curve2::Circle(c) => (c.frame(), c.radius(), c.radius(), c.sense()),
        Curve2::Ellipse(c) => (c.frame(), c.semi_x(), c.semi_y(), c.sense()),
        _ => return None,
    };
    let (o, x, y) = (frame.origin(), frame.x(), frame.y());
    let (r, s) = (Ivl::from(a.mm()), Ivl::from(b.mm() * sense.sign()));
    let at =
        |c: f64, u: f64, v: f64| Series::trig(Ivl::from(c), r * Ivl::from(u), s * Ivl::from(v));
    Some([at(o.x, x.x, y.x), at(o.y, x.y, y.y)])
}

/// `f` of `a` and `b` coordinate by coordinate.
fn each<const N: usize>(a: [Ivl; N], b: [Ivl; N], f: impl Fn(Ivl, Ivl) -> Ivl) -> [Ivl; N] {
    let mut out = a;
    for (o, y) in out.iter_mut().zip(b) {
        *o = f(*o, y);
    }
    out
}

/// Where a kind's distance is measured from: a centre or an origin, and the line along the frame's
/// `z` through it.
///
/// A frame keeps axes some roundings off unit and square, and coordinates along them are lengths of
/// another shape: `2^20` up a cylinder's axis, an `x` leaning `2^-51` along it moves the wall by
/// 4.7e-10. So `x` and `y` are not read, and the length of `z` is divided out: every distance is one
/// in space, as [`curve_point_past`] compares it.
#[derive(Clone, Copy, Debug)]
struct About {
    o: Point3,
    z: Vec3,
    /// [`radii`], and one over the square of the length they carry.
    radii: [Vec3; 3],
    over: Ivl,
    /// One over the length of `z`.
    unit: Ivl,
}

impl About {
    fn new(kind: Kind, axes: &Axes) -> Self {
        let one = Ivl::from(1.0);
        let over = one.div_ulp(exact_dot(axes.z, axes.z).enclosed());
        let ball = matches!(kind, Kind::Sphere { .. });
        Self {
            o: axes.o,
            z: axes.z,
            radii: radii(kind, axes.z),
            over: if ball { one } else { over },
            unit: if over == one { one } else { over.sqrt_ulp() },
        }
    }

    /// The local coordinates of a point `d` from the origin.
    fn loc(&self, d: [Jet2; 3]) -> Loc {
        let along = |w: Vec3| {
            let [x, y, z] = d;
            let by = |j: Jet2, c: f64| {
                let c = Ivl::from(c);
                Jet2::new(j.f * c, j.d1 * c, j.d2 * c)
            };
            by(x, w.x) + by(y, w.y) + by(z, w.z)
        };
        let z = times(along(self.z), self.unit);
        let [x, y, w] = self.radii.map(along);
        let rr = times(x * x + y * y + w * w, self.over);
        Loc {
            z,
            rr,
            q: rr + z * z,
            plane: None,
        }
    }
}

/// The directions the squares of whose coordinates sum to the squared distance from a sphere's
/// centre, those of space, or from the axis along `z`: the rows of `v x z`, which sum to it times
/// `z . z`.
fn radii(kind: Kind, z: Vec3) -> [Vec3; 3] {
    if matches!(kind, Kind::Sphere { .. }) {
        return [Vec3::X, Vec3::Y, Vec3::Z];
    }
    [
        Vec3::new(0.0, z.z, -z.y),
        Vec3::new(-z.z, 0.0, z.x),
        Vec3::new(z.y, -z.x, 0.0),
    ]
}

/// `a . b`, exactly.
fn exact_dot(a: Vec3, b: Vec3) -> Expansion {
    let by = |p: f64, q: f64| <Expansion as Exact>::of(p).times(&<Expansion as Exact>::of(q));
    by(a.x, b.x).plus(&by(a.y, b.y)).plus(&by(a.z, b.z))
}

/// `j` times `k`; `j` itself for one, with no rounding.
fn times(j: Jet2, k: Ivl) -> Jet2 {
    if k == Ivl::from(1.0) {
        return j;
    }
    Jet2::new(j.f * k, j.d1 * k, j.d2 * k)
}

/// The local coordinates of a curve point and the squares the closed forms take, lengths in space
/// ([`About`]).
#[derive(Clone, Copy, Debug)]
struct Loc {
    z: Jet2,
    /// The squared distance from the axis, or from a sphere's centre.
    rr: Jet2,
    /// `rr + z^2`: from the origin, for a kind with an axis.
    q: Jet2,
    /// The curve's coordinates across the axis in a plane through it ([`Plane`]).
    plane: Option<Plane<Jet2>>,
}

/// A curve's coordinates across a kind's axis along a direction `e` and its turn `n` (both
/// across the axis): `rho = sqrt(along^2 + off^2)` exactly, so `|along| <= rho <= |along| +
/// |off|`. For a curve in a plane through the axis `off` is zero to rounding and `rho` is
/// `|along|`, smooth where the curve meets the axis, where `sqrt(x^2 + y^2)` has no bounded
/// derivatives (a meridian through a horn torus's pinch, PF1152).
#[derive(Clone, Copy, Debug)]
struct Plane<T> {
    along: T,
    off: T,
}

/// A curve in a surface's frame: its series where the kind has one, else its jet.
enum Source<'a> {
    Series {
        z: Series,
        rr: Series,
        q: Series,
        plane: Option<Box<Plane<Series>>>,
    },
    Jet {
        curve: &'a Curve,
        about: About,
    },
}

impl<'a> Source<'a> {
    fn new(curve: &'a Curve, kind: Kind, about: About) -> Self {
        let dot = |v: [Ivl; 3], w: [Ivl; 3]| v[0] * w[0] + v[1] * w[1] + v[2] * w[2];
        let o = [about.o.x, about.o.y, about.o.z].map(Ivl::from);
        let at = |t: Ivl| ivl3(curve.point_over(t));
        // The coefficient vectors, each an enclosure from the curve's own formula at exact or
        // enclosed parameters (a line is affine, a circle or ellipse `c + a cos + b sin`).
        let coeffs: Option<(bool, [[Ivl; 3]; 3])> = match curve {
            Curve::Line(_) => {
                let (p0, p1) = (at(Ivl::from(0.0)), at(Ivl::from(1.0)));
                Some((false, [sub3(p0, o), sub3(p1, p0), [Ivl::from(0.0); 3]]))
            }
            _ => conic_parts(curve).map(|[c, a, b]| (true, [sub3(c, o), a, b])),
        };
        let Some((trig, [c, a, b])) = coeffs else {
            return Self::Jet { curve, about };
        };
        let along = |w: [Ivl; 3]| {
            let k = [dot(c, w), dot(a, w), dot(b, w)];
            if trig {
                Series::trig(k[0], k[1], k[2])
            } else {
                Series::Poly(k)
            }
        };
        let z = along(vec3(about.z)).scaled(about.unit);
        let [x, y, w] = about.radii.map(|w| {
            let x = along(vec3(w));
            x.times(&x)
        });
        let rr = x.plus(&y).plus(&w).scaled(about.over);
        let q = rr.plus(&z.times(&z));
        // `e`: along the part across the axis of the widest there of the coefficient vectors, so a
        // curve in a plane through the axis has `off` zero to rounding. `(k x z) x z` over its
        // enclosed length is square to `z` whatever the first product rounds to; the other
        // direction is `e x z`. So `along^2 + off^2` encloses `rr` (any `e` is sound, a poor one
        // only loose).
        // perf: for the kinds that read it alone ([`Kind::planar`], [`Kind::cone_planar`]).
        let reads = matches!(kind, Kind::Cone { .. } | Kind::Torus { .. });
        let wide = [c, a, b]
            .map(|k| Vec3::new(k[0].mid(), k[1].mid(), k[2].mid()).cross(about.z))
            .into_iter()
            .max_by(|p, q| p.length_squared().total_cmp(&q.length_squared()))
            .filter(|_| reads);
        let plane = wide.and_then(|k| {
            let [u, v, w] = about.radii.map(|r| exact_dot(k, r).enclosed());
            let len = (u * u + v * v + w * w).sqrt();
            (len.lo > 0.0).then(|| {
                let e = [u / len, v / len, w / len];
                Box::new(Plane {
                    along: along(e),
                    off: along(about.radii.map(|r| dot(e, vec3(r)))).scaled(about.unit),
                })
            })
        });
        Self::Series { z, rr, q, plane }
    }

    /// Whether a conic's series loses more than half its digits to cancellation in the
    /// squared distance from the axis at `t`, or reads the gap there wider than an eighth of
    /// `width`, the finest its question asks ([`Aim::asks`]): a circle far larger than its distance from the axis (a short arc of a
    /// 7000 mm circle along a 0.2 mm cylinder) sums terms of `R^2` to `rho^2`, so its
    /// brackets cannot narrow past about `eps R^2 / rho` (PF2034), where the curve's own jet,
    /// whose coordinates are `rho` to `eps R`, can. Lines are not asked: their cancellation
    /// at the axis is the plane coordinates' ([`Kind::cone_planar`]).
    ///
    /// The digits alone do not tell: with half of them kept a distance of 1000 mm is read to
    /// 7e-6, and the jet, which reads it to 1e-9 there, was not asked (row PF10536).
    ///
    /// perf: one point of the series more for a question of a conic, uncharged; and two readings
    /// a point where the series alone is too wide for the aim.
    fn cancels(&self, kind: Kind, t: f64, width: f64) -> bool {
        if !matches!(
            self,
            Self::Series {
                z: Series::Trig(_),
                ..
            }
        ) {
            return false;
        }
        let l = self.loc(Ivl::from(t));
        let f = l.rr.f;
        let b = bracket_of(&kind.dist(&l));
        // NaN (an enclosure that holds nothing) cancels too.
        let kept =
            f.hi - f.lo <= f.mag() * f64::EPSILON.sqrt() && b.upper - b.lower <= 0.125 * width;
        !kept
    }

    /// Whether the curve is a line (its series polynomial).
    fn is_line(&self) -> bool {
        matches!(
            self,
            Self::Series {
                z: Series::Poly(_),
                ..
            }
        )
    }

    fn loc(&self, t: Ivl) -> Loc {
        match self {
            Self::Series { z, rr, q, plane } => Loc {
                z: z.jet(t),
                rr: rr.jet(t),
                q: q.jet(t),
                plane: plane.as_ref().map(|p| Plane {
                    along: p.along.jet(t),
                    off: p.off.jet(t),
                }),
            },
            Self::Jet { curve, about } => {
                // `C''` over a piece met with its centred form, as the NURBS gap fields take it
                // (research 80, EC2d; PF2338): the basis form of a NURBS curve's `C''` over a
                // piece far shorter than its span is as wide as its control points over the
                // span squared, and the chord bound on the gap scales with it (SD242). A point
                // is read as it is.
                let j = nurbs::jet2_centred(curve, t);
                let o = [about.o.x, about.o.y, about.o.z].map(Ivl::from);
                let d = sub3(ivl3(j.point), o);
                let (d1, d2) = (ivl3v(j.d[0]), ivl3v(j.d[1]));
                about.loc([
                    Jet2::new(d[0], d1[0], d2[0]),
                    Jet2::new(d[1], d1[1], d2[1]),
                    Jet2::new(d[2], d1[2], d2[2]),
                ])
            }
        }
    }
}

/// A kind's distance in its frame.
#[derive(Clone, Copy, Debug)]
enum Kind {
    Plane,
    Sphere {
        r: f64,
    },
    Cylinder {
        r: f64,
    },
    /// `rho = r + k v`.
    Cone {
        r: f64,
        k: f64,
    },
    Torus {
        major: f64,
        minor: f64,
    },
}

/// A distance as the kind gives it.
enum Dist {
    /// `d = |g|`.
    Exact(Jet2),
    /// The cone: `d = |perp|` where the foot `w > 0` is on the nappe, else `apex`; always
    /// `|perp| <= d <= apex`.
    Cone { perp: Jet2, apex: Jet2, w: Ivl },
}

impl Kind {
    fn dist(self, l: &Loc) -> Dist {
        match self {
            Self::Plane => Dist::Exact(l.z),
            Self::Sphere { r } | Self::Cylinder { r } => Dist::Exact(l.rr.sqrt() - Jet2::lift(r)),
            Self::Torus { major, minor } => {
                let rho = l.rr.sqrt();
                let tube = l.q - rho.scale(2.0 * major) + Jet2::lift(major * major);
                Dist::Exact(tube.sqrt() - Jet2::lift(minor))
            }
            Self::Cone { r, k } => {
                let rho = l.rr.sqrt();
                let s = (1.0 + k * k).sqrt();
                let perp = (rho - Jet2::lift(r) - l.z.scale(k)) / Jet2::lift(s);
                let v = ((rho - Jet2::lift(r)).scale(k) + l.z) / Jet2::lift(k * k + 1.0);
                let w = Ivl::from(r) + Ivl::from(k) * v.f;
                let a = -r / k;
                let apex = (l.q - l.z.scale(2.0 * a) + Jet2::lift(a * a)).sqrt();
                Dist::Cone { perp, apex, w }
            }
        }
    }
}

impl Kind {
    /// The torus's distance through the curve's [`Plane`] coordinates on the side `sign` of
    /// the axis, `g = sqrt((sign along - R)^2 + z^2) - r`, smooth across the axis, and the pad
    /// `|g_true - g| <= |off| + 2 max(0, -sign along)`: the distance is 1-Lipschitz in `rho`,
    /// and `| |along| - sign along |` is twice the part on the other side. `None` for other
    /// kinds and for curves with no plane.
    fn planar(self, l: &Loc, sign: f64) -> Option<(Jet2, f64)> {
        let (Self::Torus { major, minor }, Some(p)) = (self, l.plane) else {
            return None;
        };
        let rho = p.along.scale(sign);
        let across = rho - Jet2::lift(major);
        let g = (across * across + l.z * l.z).sqrt() - Jet2::lift(minor);
        let other = rho.f.lo.min(0.0);
        let pad = round_up(p.off.f.mag() + round_up(-2.0 * other));
        pad.is_finite().then_some((g, pad))
    }

    /// The cone's upper bound through the curve's [`Plane`] coordinates on the side `sign` of
    /// the axis, and `g`, its part that varies along the curve.
    ///
    /// In the plane through the axis, `g = sign along - r - k z` is `s = sqrt(1 + k^2)` times
    /// the distance to the generator on the side `sign`, and its foot's radius is `foot = r +
    /// k v`, `v = ((sign along - r) k + z) / (k^2 + 1)`. That generator from the apex out
    /// (`foot >= 0`) lies on the cone, so the gap is at most the distance to it, `sqrt((g /
    /// s)^2 + (max(0, -foot) s / |k|)^2)`, plus `|off|`, the curve's distance from the plane
    /// (the gap is 1-Lipschitz). For a line through the axis `along` and `z` are affine, so `g`
    /// is too and bounds over a piece converge without the second derivatives of `rho =
    /// sqrt(x^2 + y^2)`, which `perp` and `apex` need and which have no bound where the curve
    /// meets the axis (a ruling ending at the apex, row PF2033). `None` for other kinds and for
    /// curves with no plane.
    fn cone_planar(self, l: &Loc, sign: f64) -> Option<ConePlanar> {
        let (Self::Cone { r, k }, Some(p)) = (self, l.plane) else {
            return None;
        };
        let rho = p.along.scale(sign);
        let g = rho - Jet2::lift(r) - l.z.scale(k);
        let (ri, ki) = (Ivl::from(r), Ivl::from(k));
        let v = ((rho.f - ri) * ki + l.z.f) / (ki * ki + Ivl::from(1.0));
        let foot = ri + ki * v;
        let off = p.off.f.mag();
        (off.is_finite() && foot.lo.is_finite()).then_some(ConePlanar { g, foot, off, k })
    }

    /// The side of the axis the curve's [`Plane`] coordinate `along` is mostly on there.
    fn side(l: &Loc) -> f64 {
        l.plane.map_or(1.0, |p| {
            if p.along.f.hi >= -p.along.f.lo {
                1.0
            } else {
                -1.0
            }
        })
    }
}

/// [`Kind::cone_planar`]'s parts at a point or over a piece.
struct ConePlanar {
    g: Jet2,
    foot: Ivl,
    off: f64,
    k: f64,
}

impl ConePlanar {
    /// The upper bound, given `g_max >= |g|` where it is asked (at a point or over a piece);
    /// `foot` and `off` are this enclosure's, over the same.
    fn upper(&self, g_max: f64) -> f64 {
        let ki = Ivl::from(self.k);
        let s = (Ivl::from(1.0) + ki * ki).sqrt();
        let across = Ivl::from(g_max) / s;
        let past = Ivl::from((-self.foot.lo).max(0.0)) * s / Ivl::from(self.k.abs());
        let u = (across * across + past * past).sqrt() + Ivl::from(self.off);
        if u.hi.is_nan() { f64::INFINITY } else { u.hi }
    }
}

/// `b` narrowed by a second enclosure of the same gap, `|g|` within `pad`.
fn narrowed(b: Bracket, planar: Option<(Jet2, f64)>) -> Bracket {
    let Some((g, pad)) = planar else {
        return b;
    };
    let lower = round_down(g.f.mig() - pad);
    let upper = round_up(g.f.mag() + pad);
    let lower = if lower.is_nan() {
        b.lower
    } else {
        b.lower.max(lower)
    };
    let upper = if upper.is_nan() {
        b.upper
    } else {
        b.upper.min(upper)
    };
    // Both hold the gap; rounding apart, they meet.
    Bracket {
        lower: lower.min(upper),
        upper,
    }
}

fn bracket_of(d: &Dist) -> Bracket {
    let (lower, upper) = match d {
        Dist::Exact(g) => (g.f.mig(), g.f.mag()),
        Dist::Cone { perp, apex, w } => {
            let mut lo = perp.f.mig();
            let mut hi = apex.f.mag();
            if w.lo > 0.0 {
                hi = hi.min(perp.f.mag());
            }
            if w.hi < 0.0 {
                lo = lo.max(apex.f.mig());
            }
            (lo, hi)
        }
    };
    Bracket {
        lower,
        upper: if upper.is_nan() { f64::INFINITY } else { upper },
    }
}

/// `max |g|` over `[a, a + h]` for a convex `g` with the jets `ga`, `gb` at the ends: the
/// ends bound it above, and the tangents at the ends below (where they cross).
///
/// A line's signed distance across a cone's generator, `(rho - r - k z) / sqrt(1 + k^2)`, is
/// convex in the line's parameter: `rho` is the norm of an affine map of it and `z` is
/// affine. Its closed bound converges at the second order with no second derivative, where
/// the chord bound's enclosure of `rho''` (zero in truth along a generator, wide in
/// intervals) needs a piece per few microns (`CF2a` §28.8: 158k units for a generator).
fn convex_bound(ga: &Jet2, gb: &Jet2, h: f64) -> f64 {
    let (fa, fb, sa, sb) = (ga.f, gb.f, ga.d1, gb.d1);
    if ![fa, fb, sa, sb]
        .iter()
        .all(|x| x.lo.is_finite() && x.hi.is_finite())
    {
        // `max` passes a NaN over: an end the jets do not hold (on the axis) decides nothing.
        return f64::INFINITY;
    }
    let hi = fa.hi.max(fb.hi);
    let h_up = Ivl::from(h);
    // Each tangent's lowest point over the piece bounds `g` below.
    let along_a = fa + Ivl::from(sa.lo.min(0.0)) * h_up;
    let along_b = fb - Ivl::from(sb.hi.max(0.0)) * h_up;
    let mut lo = along_a.lo.max(along_b.lo);
    if sa.hi <= 0.0 && sb.lo >= 0.0 && sb.lo > sa.hi {
        // The tangents cross where `(fa sb - fb sa + sa sb h) / (sb - sa)`.
        let cross = (fa * sb - fb * sa + sa * sb * h_up) / (sb - sa);
        lo = lo.max(cross.lo);
    }
    let lo = if lo.is_nan() { f64::NEG_INFINITY } else { lo };
    round_up(hi.max(-lo))
}

struct ToSurface<'a> {
    src: Source<'a>,
    /// The curve's jet too, where its series cancels ([`Source::cancels`]): both enclose the
    /// gap, so a point's bracket is their meet and a piece's bound the smaller (row PF2034).
    alt: Option<Source<'a>>,
    kind: Kind,
}

/// The curve's [`Loc`] at a point through [`ToSurface`]'s source, and through its `alt` where
/// it has one: the piece bounds on either side of the point read them again, so they are the
/// point's mark, computed once per point, not once per piece (row SD157).
#[derive(Clone, Copy, Debug)]
struct Locs {
    src: Loc,
    alt: Option<Loc>,
}

impl Field for ToSurface<'_> {
    type Mark = Locs;

    fn at(&self, t: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, Locs), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        let l = self.src.loc(Ivl::from(t));
        let b = bracket_of(&self.kind.dist(&l));
        let sign = Kind::side(&l);
        let mut b = narrowed(b, self.kind.planar(&l, sign));
        if let Some(c) = self.kind.cone_planar(&l, sign) {
            b.upper = b.upper.min(c.upper(c.g.f.mag()));
        }
        let alt = self.alt.as_ref().map(|alt| alt.loc(Ivl::from(t)));
        if let Some(al) = &alt {
            let j = bracket_of(&self.kind.dist(al));
            b.lower = b.lower.max(j.lower);
            b.upper = b.upper.min(j.upper);
        }
        // Each holds the gap; rounding apart, they meet.
        b.lower = b.lower.min(b.upper);
        Ok((b, Locs { src: l, alt }))
    }

    fn over(&self, a: (f64, Locs), b: (f64, Locs), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(self.piece(a, b))
    }
}

impl ToSurface<'_> {
    /// [`Field::over`]'s bound, which does no work to charge: the smaller of the series'
    /// and, where it cancels, the jet's.
    fn piece(&self, (a, ma): (f64, Locs), (b, mb): (f64, Locs)) -> f64 {
        let by = self.piece_by(&self.src, (a, ma.src), (b, mb.src));
        // [`Field::at`] marks a point with `alt`'s location exactly where there is an `alt`.
        match (&self.alt, ma.alt, mb.alt) {
            (Some(alt), Some(la), Some(lb)) => by.min(self.piece_by(alt, (a, la), (b, lb))),
            _ => by,
        }
    }

    /// [`Self::piece`] through `src`, from its locations at the ends.
    fn piece_by(&self, src: &Source<'_>, (a, la): (f64, Loc), (b, lb): (f64, Loc)) -> f64 {
        let h = b - a;
        let li = src.loc(Ivl::new(a, b));
        // Through the curve's plane, on one side of the axis over the whole piece: the pad
        // over the piece holds at its ends too.
        let sign = Kind::side(&li);
        let planar = match (
            self.kind.planar(&la, sign),
            self.kind.planar(&lb, sign),
            self.kind.planar(&li, sign),
        ) {
            (Some((ga, _)), Some((gb, _)), Some((gi, pad))) => {
                round_up(chord((ga.f, gb.f), gi.d2.mag(), gi.f, h) + pad)
            }
            _ => f64::INFINITY,
        };
        // The cone through the curve's plane (row PF2033): `g` over the piece by its ends and
        // its second derivative, or for a line (`g` affine, so convex) by its ends' tangents.
        let cone_planar = match (
            self.kind.cone_planar(&la, sign),
            self.kind.cone_planar(&lb, sign),
            self.kind.cone_planar(&li, sign),
        ) {
            (Some(ca), Some(cb), Some(ci)) => {
                let mut g = chord((ca.g.f, cb.g.f), ci.g.d2.mag(), ci.g.f, h);
                if src.is_line() {
                    g = g.min(convex_bound(&ca.g, &cb.g, h));
                }
                ci.upper(g)
            }
            _ => f64::INFINITY,
        };
        let planar = planar.min(cone_planar);
        let d = |l: &Loc| self.kind.dist(l);
        let direct = match (d(&la), d(&lb), d(&li)) {
            (Dist::Exact(ga), Dist::Exact(gb), Dist::Exact(gi)) => {
                chord((ga.f, gb.f), gi.d2.mag(), gi.f, h)
            }
            (
                Dist::Cone {
                    perp: pa, apex: aa, ..
                },
                Dist::Cone {
                    perp: pb, apex: ab, ..
                },
                Dist::Cone {
                    perp: pi,
                    apex: ai,
                    w,
                },
            ) => {
                let apex = chord((aa.f, ab.f), ai.d2.mag(), ai.f, h);
                if w.lo > 0.0 {
                    let mut perp = chord((pa.f, pb.f), pi.d2.mag(), pi.f, h);
                    if src.is_line() {
                        perp = perp.min(convex_bound(&pa, &pb, h));
                    }
                    apex.min(perp)
                } else {
                    apex
                }
            }
            _ => f64::INFINITY,
        };
        direct.min(planar)
    }
}

/// The kind of an analytic surface and its frame's axes; `None` for a NURBS surface (its
/// own arm, [`nurbs`]).
fn kind_of(s: &Surface) -> Option<(Kind, Axes)> {
    Some(match s {
        Surface::Plane(p) => (
            Kind::Plane,
            Axes::new(p.frame(), scx_num::frame::Sense::Forward),
        ),
        Surface::Sphere(k) => (Kind::Sphere { r: k.radius().mm() }, k.axes()),
        Surface::Cylinder(k) => (Kind::Cylinder { r: k.radius().mm() }, k.axes()),
        Surface::Cone(k) => (
            Kind::Cone {
                r: k.radius().mm(),
                k: k.slope(),
            },
            k.axes(),
        ),
        Surface::Torus(k) => (
            Kind::Torus {
                major: k.major().mm(),
                minor: k.minor().mm(),
            },
            k.axes(),
        ),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    })
}

/// The largest distance of `curve` over `over` from `surface` (the kind's whole surface; see
/// the module), to `aim`, one budget unit per point evaluated.
///
/// # Errors
///
/// [`GapError::Undecided`] with the bracket reached when the budget runs out, `stop` is
/// set or floating point cannot cut finer (on a NURBS surface, also when the nearest
/// point search runs out or fails); [`GapError::NotFinite`] for an infinite range;
/// [`GapError::BadAim`]; [`GapError::Procedural`] for a procedural surface that is not
/// exactly its net (a blend's is: [`Procedural::exact_net`](crate::Procedural::exact_net),
/// read as that NURBS surface) and whose net is not certified over its whole domain (a
/// revolution's or extrusion's is: the gap to its net widened by
/// [`Procedural::bound`](crate::Procedural::bound)).
pub fn curve_surface_gap(
    curve: &Curve,
    over: &Extent1d,
    surface: &Surface,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    curve_surface_gap_then(curve, over, surface, aim, aim, |_| false, budget, stop).map(|(b, _)| b)
}

/// As [`curve_surface_gap`] to `first`; then, where `carry_on` asks it of that bracket, to
/// `then`, the bracket [`curve_surface_gap`] to `then` gives. A gap that needs both aims (the
/// import's question to its zone, then the bracket it records) is searched once: the search
/// to `first` is carried on to `then`, not started again (row SD157), and its points are
/// those a search to `then` evaluates (on a NURBS surface, a point's own search to
/// [`Aim::point_gap`] of `then`), so it cuts the pieces in the order that search does and ends
/// where it ends, though `first` stopped it on the way. Where those points cannot decide
/// `first` (a gap within their wider ends of its allowance, [`Short::Precision`]), `first`
/// is searched as [`curve_surface_gap`] searches it, and `then` afresh. The first bracket,
/// and the second where asked.
///
/// # Errors
///
/// As [`curve_surface_gap`], for either aim.
#[allow(clippy::too_many_arguments)]
pub fn curve_surface_gap_then(
    curve: &Curve,
    over: &Extent1d,
    surface: &Surface,
    first: Aim,
    then: Aim,
    carry_on: impl Fn(Bracket) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Bracket, Option<Bracket>), GapError> {
    let first = first.check()?;
    let then = then.check()?;
    let (lo, hi) = range(over)?;
    let cuts = cuts_of(lo, hi, &knots3(curve));
    let Some((kind, axes)) = kind_of(surface) else {
        let n = match surface {
            Surface::Nurbs(n) => Some((&**n, 0.0)),
            Surface::Procedural(p) => Some(through_net(p)?),
            _ => None,
        };
        let Some((n, pad)) = n else {
            return Err(GapError::Undecided {
                reached: Bracket {
                    lower: 0.0,
                    upper: f64::INFINITY,
                },
                why: Short::Defect("a surface kind with no gap arm"),
            });
        };
        let to = |aim: Aim| nurbs::CurveToNurbs::new(curve, n, aim.point_gap());
        let once = staged(to(then), &cuts, (first, then, &carry_on), pad, budget, stop);
        let wider = then.point_gap() > first.point_gap();
        return match once {
            Err(GapError::Undecided {
                why: Short::Precision,
                ..
            }) if wider => {
                let alone = |aim: Aim, budget: &mut Budget| {
                    staged(to(aim), &cuts, (aim, aim, |_| false), pad, budget, stop).map(|(b, _)| b)
                };
                let a = alone(first, budget)?;
                if !carry_on(a) {
                    return Ok((a, None));
                }
                Ok((a, Some(alone(then, budget)?)))
            }
            once => once,
        };
    };
    // A line's closed form: in intervals, and where that bracket does not meet the aims, in
    // exact sums (both certified; the exact one is a few units of its last place wide). Each
    // read is charged before it is made, as the search charges the points it evaluates: the
    // two ends and the foot, [`CLOSED_FORM_POINTS`]. A read the budget cannot pay is not
    // made, and the gap is undecided with the bracket known before it.
    let meets = |b: Bracket| first.met(b) && (!carry_on(b) || then.met(b));
    // An interval bracket that meets an aim by its width while it straddles the aim's
    // allowance is read again in exact sums too (row PF5872): a gap exactly at the allowance
    // (an edge the resolution off a plane) is decided there, as the sampled arm decides it.
    let straddles = |b: Bracket| first.straddles(b) || (carry_on(b) && then.straddles(b));
    let charge = |known: Bracket, budget: &mut Budget| {
        stop.check().map_err(|_| GapError::Undecided {
            reached: known,
            why: Short::Stopped,
        })?;
        budget
            .charge(CLOSED_FORM_POINTS)
            .map_err(|e| GapError::Undecided {
                reached: known,
                why: Short::Exhausted(e),
            })
    };
    let unknown = Bracket {
        lower: 0.0,
        upper: f64::INFINITY,
    };
    let mut closed = None;
    if line_closed_form_applies(curve, kind) {
        charge(unknown, budget)?;
        closed = line_closed_form::<Ivl>(curve, (lo, hi), kind, &axes);
        if let Some(b) = closed
            && (!meets(b) || straddles(b))
        {
            charge(b, budget)?;
            closed = line_closed_form::<Expansion>(curve, (lo, hi), kind, &axes).or(closed);
        }
    } else if square_circle_applies(curve, kind, &axes) {
        charge(unknown, budget)?;
        closed = square_circle_closed_form(curve, (lo, hi), kind, &axes);
    }
    if let Some(b) = closed {
        let met = |aim: Aim| {
            if aim.met(b) {
                Ok(b)
            } else {
                Err(GapError::Undecided {
                    reached: b,
                    why: Short::Precision,
                })
            }
        };
        let a = met(first)?;
        return Ok((a, if carry_on(a) { Some(met(then)?) } else { None }));
    }
    let local = if matches!(kind, Kind::Torus { .. }) {
        relative_trim(curve, axes.o, stop).map_err(|Stopped| GapError::Undecided {
            reached: unknown,
            why: Short::Stopped,
        })?
    } else {
        None
    };
    let (curve, axes) = match &local {
        Some((c, o)) => (c, Axes { o: *o, ..axes }),
        None => (curve, axes),
    };
    let about = About::new(kind, &axes);
    let src = Source::new(curve, kind, about);
    let alt = src
        .cancels(kind, lo + (hi - lo) / 2.0, first.asks().min(then.asks()))
        .then_some(Source::Jet { curve, about });
    let field = ToSurface { src, alt, kind };
    staged(field, &cuts, (first, then, carry_on), 0.0, budget, stop)
}

/// A polynomial spline and the surface's origin `o`, both moved by the same vector: along each
/// axis by `-o` where every pole's difference from `o` is exact there ([`exact_sub`]), else not
/// at all. `None` where no axis moves, and for any other curve.
///
/// The basis of a polynomial spline sums to one at every parameter, on an unclamped knot vector
/// and past the domain too, so moving every pole by a vector moves the curve by it and leaves the
/// derivatives as they are. The gap is then the same number, read without the rounding of a
/// distant placement. A rational curve holds its numerators `w P`, whose move rounds: it is left
/// as it is.
///
/// perf: no budget is charged, as none is for the caller's pass over the knots; charged, a short
/// range of a long spline, which the search settles in a few points, would run out here. The work
/// goes with the poles: up to three passes over them for the exactness, one an axis, each ended at
/// its first inexact pole and none made for an axis `o` stands at 0 on; then the poles are copied and
/// the curve is made again from them.
///
/// # Errors
///
/// [`Stopped`], asked before the poles are copied.
fn relative_trim(
    curve: &Curve,
    o: Point3,
    stop: &Stop,
) -> Result<Option<(Curve, Point3)>, Stopped> {
    let Curve::Nurbs(net) = curve else {
        return Ok(None);
    };
    if net.is_rational() {
        return Ok(None);
    }
    let by = |along: fn([f64; 3]) -> f64, o: f64| {
        let exact = |&p: &[f64; 3]| exact_sub(along(p), o).is_some();
        if o != 0.0 && net.points().iter().all(exact) {
            o
        } else {
            0.0
        }
    };
    let (x, y, z) = (
        by(|[x, _, _]| x, o.x),
        by(|[_, y, _]| y, o.y),
        by(|[_, _, z]| z, o.z),
    );
    if (x, y, z) == (0.0, 0.0, 0.0) {
        return Ok(None);
    }
    stop.check()?;
    let less = |&[a, b, c]: &[f64; 3]| [a - x, b - y, c - z];
    let poles = net.points().iter().map(less).collect();
    let Ok(moved) = NurbsCurve::new(net.knot_vector().clone(), poles, None) else {
        return Ok(None);
    };
    let home = Point3::new(o.x - x, o.y - y, o.z - z);
    Ok(Some((Curve::Nurbs(std::sync::Arc::new(moved)), home)))
}

/// The distances of `curve` from `surface` (the kind's whole surface) at the two ends of `over`, where
/// the largest over all of `over` is proved to be at one of them; `None` where it is not proved,
/// and [`curve_surface_gap`] answers.
///
/// Proved from the derivative of the signed distance, enclosed over the whole of `over` with its
/// rounding: where it is nowhere negative or nowhere positive the signed distance only grows or only
/// falls, so its size is largest at an end, a crossing between them or not. No turning point is
/// looked for, so none can be missed; a turn, or an enclosure too wide to tell, is `None`. Each end is
/// a bracket of its own: near an allowance the caller sees which end is not decided, where the one
/// bracket of the search does not say.
///
/// `None` too for the pairs [`curve_surface_gap`] reads in closed form (a line against a plane, a sphere or
/// a cylinder, a circle square to a cylinder), whose brackets are the narrower; for a NURBS or
/// procedural surface; and where a knot lies inside `over`.
///
/// perf: [`CLOSED_FORM_POINTS`] budget units: one enclosure over `over`, one at each end where that proves
/// it.
///
/// # Errors
///
/// [`GapError::Undecided`] when the budget runs out or `stop` is set; [`GapError::NotFinite`] for an
/// infinite range.
pub fn curve_surface_end_gaps(
    curve: &Curve,
    over: &Extent1d,
    surface: &Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Bracket; 2]>, GapError> {
    let (lo, hi) = range(over)?;
    let Some((kind, axes)) = kind_of(surface) else {
        return Ok(None);
    };
    if line_closed_form_applies(curve, kind)
        || square_circle_applies(curve, kind, &axes)
        || knots3(curve).iter().any(|&k| lo < k && k < hi)
    {
        return Ok(None);
    }
    let undecided = |why| GapError::Undecided {
        reached: Bracket {
            lower: 0.0,
            upper: f64::INFINITY,
        },
        why,
    };
    stop.check().map_err(|_| undecided(Short::Stopped))?;
    budget
        .charge(1)
        .map_err(|e| undecided(Short::Exhausted(e)))?;
    let about = About::new(kind, &axes);
    let src = Source::new(curve, kind, about);
    let alt = src
        // The callers compare the ends' brackets with one another: as fine as they come.
        .cancels(kind, lo + (hi - lo) / 2.0, 0.0)
        .then_some(Source::Jet { curve, about });
    let field = ToSurface { src, alt, kind };
    let one_way = |src: &Source<'_>| {
        let d = match kind.dist(&src.loc(Ivl::new(lo, hi))) {
            Dist::Exact(g) => g.d1,
            // Off the nappe's own feet the distance is the apex's.
            Dist::Cone { perp, w, .. } if w.lo > 0.0 => perp.d1,
            Dist::Cone { .. } => return false,
        };
        d.is_finite() && (d.lo >= 0.0 || d.hi <= 0.0)
    };
    if !(one_way(&field.src) || field.alt.as_ref().is_some_and(one_way)) {
        return Ok(None);
    }
    let (a, _) = field.at(lo, budget, stop).map_err(undecided)?;
    let (b, _) = field.at(hi, budget, stop).map_err(undecided)?;
    Ok(Some([a, b]))
}

/// Whether the point of `curve` at `t` is farther than `within` from `surface` (the kind's whole
/// surface): the comparison of an end that [`curve_surface_end_gaps`]'s bracket leaves open. For a circle or an
/// ellipse against a plane, a sphere or a cylinder; `None` for any other pair, and where this
/// reading too leaves it open.
///
/// The surface is the kind's own point set: at the radius from the centre, or from the line along the
/// frame's `z`, or square to it at the origin, distances measured in space, as the gap search
/// measures them ([`About`]). The frame's axes are not taken for unit or square: a sphere is read in
/// the coordinates of space, and `z` is divided out.
///
/// Read from the stored numbers, summed exactly from the surface's origin on, so neither the
/// roundings of a double nor the place of the two in space is in it: only the sine and cosine
/// round, at `2^-150`, and what is dropped of a coordinate past its three leading doubles. A
/// point at `within` exactly is not past it.
///
/// perf: a sine and a cosine at 256 bits and some hundred exact sums, for an end at the
/// allowance to rounding alone.
#[must_use]
pub fn curve_point_past(curve: &Curve, t: f64, surface: &Surface, within: f64) -> Option<bool> {
    let (kind, axes) = kind_of(surface)?;
    let (frame, a, b, sense) = match curve {
        Curve::Circle(c) => (c.frame(), c.radius(), c.radius(), c.sense()),
        Curve::Ellipse(c) => (c.frame(), c.semi_x(), c.semi_y(), c.sense()),
        _ => return None,
    };
    if !(t.is_finite() && within.is_finite()) {
        return None;
    }
    let (a, b) = (a.mm(), b.mm() * sense.sign());
    let of = <Expansion as Exact>::of;
    let sum = |v: [f64; 3]| v.iter().fold(of(0.0), |s, &x| s.plus(&of(x)));
    let (sin, cos) = fmath::sin_cos_terms(t);
    let (sin, cos) = (sum(sin).times(&of(b)), sum(cos).times(&of(a)));
    let dot = |v: [Expansion; 3], w: Vec3| {
        let [x, y, z] = v;
        x.times(&of(w.x))
            .plus(&y.times(&of(w.y)))
            .plus(&z.times(&of(w.z)))
    };
    let (o, about) = (frame.origin(), axes.o);
    let from = [
        <Expansion as Exact>::difference(o.x, about.x),
        <Expansion as Exact>::difference(o.y, about.y),
        <Expansion as Exact>::difference(o.z, about.z),
    ];
    let plain = |v: Vec3| [of(v.x), of(v.y), of(v.z)];
    let (ex, ey) = (plain(frame.x().as_vec()), plain(frame.y().as_vec()));
    // `2^-140`, over every relative rounding below.
    let eps = fmath::powi(2.0, -140);
    // A coordinate along `w`, and how far it may be off: the sine's and cosine's share, and
    // what its three leading doubles leave.
    let along = |w: Vec3| {
        let whole = dot(from.clone(), w)
            .plus(&dot(ex.clone(), w).times(&cos))
            .plus(&dot(ey.clone(), w).times(&sin));
        let (mut kept, mut rest) = (of(0.0), whole);
        for _ in 0..3 {
            let head = of(rest.quotient(&of(1.0)));
            (kept, rest) = (kept.plus(&head), rest.minus(&head));
        }
        let dropped = if rest.sign() == 0 {
            0.0
        } else {
            kept.enclosed().mag() * eps
        };
        let turned = if t == 0.0 {
            0.0
        } else {
            2.0 * (a + b.abs()) * eps
        };
        (kept, dropped + turned)
    };
    // Whether `f`, off by `err` at most, is above zero.
    let above = |f: &Expansion, err: f64| {
        let v = f.enclosed();
        if v.lo > err {
            Some(true)
        } else if v.hi < -err {
            Some(false)
        } else {
            (err == 0.0).then(|| f.sign() > 0)
        }
    };
    // No distance is under zero.
    if within < 0.0 {
        return Some(true);
    }
    // The distance from the plane, the centre or the axis, squared, is the sum of the squares of the
    // coordinates along these, over `scale`, the square of the length of `z` where they carry it:
    // the plane's is along `z`, and the cylinder's are the parts of the product with `z`.
    let z = axes.z;
    let (r, coordinates, scale) = match kind {
        Kind::Plane => (0.0, vec![z], exact_dot(z, z)),
        Kind::Sphere { r } => (r, radii(kind, z).to_vec(), of(1.0)),
        Kind::Cylinder { r } => (r, radii(kind, z).to_vec(), exact_dot(z, z)),
        Kind::Cone { .. } | Kind::Torus { .. } => return None,
    };
    let (mut square, mut err) = (of(0.0), 0.0);
    for w in coordinates {
        let (x, off) = along(w);
        // `(x + e)^2 - x^2` for `|e| <= off`, doubled over its own rounding.
        err += 2.0 * off * (2.0 * x.enclosed().mag() + off);
        square = square.plus(&x.times(&x));
    }
    let far = of(r).plus(&of(within));
    let past = above(&square.minus(&far.times(&far).times(&scale)), err);
    let near = of(r).minus(&of(within));
    let short = if near.sign() > 0 {
        above(&near.times(&near).times(&scale).minus(&square), err)
    } else {
        Some(false)
    };
    match (past, short) {
        (Some(true), _) | (_, Some(true)) => Some(true),
        (Some(false), Some(false)) => Some(false),
        _ => None,
    }
}

/// A number [`line_closed_form`] reads its gap in: an interval (cheap, the rounding of each
/// step outward) or an exact sum ([`Expansion`], read once).
trait Exact: Sized {
    fn of(x: f64) -> Self;
    fn difference(x: f64, y: f64) -> Self;
    fn plus(&self, b: &Self) -> Self;
    fn minus(&self, b: &Self) -> Self;
    fn times(&self, b: &Self) -> Self;
    /// An interval holding the value.
    fn enclosed(&self) -> Ivl;
}

impl Exact for Ivl {
    fn of(x: f64) -> Self {
        Ivl::from(x)
    }
    fn difference(x: f64, y: f64) -> Self {
        Ivl::from(x) - Ivl::from(y)
    }
    fn plus(&self, b: &Self) -> Self {
        *self + *b
    }
    fn minus(&self, b: &Self) -> Self {
        *self - *b
    }
    fn times(&self, b: &Self) -> Self {
        *self * *b
    }
    fn enclosed(&self) -> Ivl {
        *self
    }
}

impl Exact for Expansion {
    fn of(x: f64) -> Self {
        Expansion::of(x)
    }
    fn difference(x: f64, y: f64) -> Self {
        Expansion::difference(x, y)
    }
    fn plus(&self, b: &Self) -> Self {
        self.add(b)
    }
    fn minus(&self, b: &Self) -> Self {
        self.sub(b)
    }
    fn times(&self, b: &Self) -> Self {
        self.mul(b)
    }
    /// Exactly the value where it is a double (row `PF5872`: an edge exactly the resolution
    /// off a plane, whose padded enclosure straddled its own allowance).
    fn enclosed(&self) -> Ivl {
        self.exact_double()
            .map_or_else(|| self.enclosure(), Ivl::from)
    }
}

/// Whether [`line_closed_form`] reads `curve` against `kind`: a line against a plane, sphere
/// or cylinder.
const fn line_closed_form_applies(curve: &Curve, kind: Kind) -> bool {
    matches!(curve, Curve::Line(_))
        && matches!(
            kind,
            Kind::Plane | Kind::Sphere { .. } | Kind::Cylinder { .. }
        )
}

/// Whether [`square_circle_closed_form`] reads `curve`'s gap from `kind`: a circle whose
/// plane is square to a cylinder's axis, its frame's z along the axis in floats (row PF6232), or a
/// circle about the axis of any kind with one: square to it to rounding, its centre nearer the axis
/// than an eighth of its radius, so that no term of `rho^2` cancels (row PF8448). What it gives holds
/// for any circle; these are the ones it reads closer than the search.
fn square_circle_applies(curve: &Curve, kind: Kind, axes: &Axes) -> bool {
    let Curve::Circle(c) = curve else {
        return false;
    };
    let lean = c.frame().z().as_vec().cross(axes.z);
    let about = || {
        let off = (c.frame().origin() - axes.o).cross(axes.z).length();
        lean.length() <= 8.0 * f64::EPSILON && off < c.radius().mm() / 8.0
    };
    match kind {
        Kind::Plane => false,
        Kind::Cylinder { .. } => lean == Vec3::ZERO || about(),
        Kind::Sphere { .. } | Kind::Cone { .. } | Kind::Torus { .. } => about(),
    }
}

/// A circle's gap over `[lo, hi]` from a cylinder, a sphere, a cone or a torus whose axis it is square
/// to, in closed form in intervals (row PF6232): no search; the caller charges
/// [`CLOSED_FORM_POINTS`]. `None` for any other pair, where an enclosure is not finite, or where a
/// foot on the cone is not proved to be past its apex.
///
/// Two cylinders overlapping by the zone (acid-4 stage 4) leave the arcs of one's rims
/// inside the lens `1.0000000003e-5` off the other's wall, under an allowance `1.4e-13`
/// past it; the search's enclosure of `rho^2` at that scale is `3e-13` wide and cannot
/// decide it. Here, across the cylinder's axis ([`About`]), the circle's point at `t` is `p(t) = C + cos t U + sin t V` across the axis: `C`
/// its centre's offset, `U` and `V` its frame's x and y scaled by its radius and sense
/// (`R` long, square, to the frame's rounding). So `rho^2 = |C|^2 + R^2 + e(t) + 2 h(t)`,
/// with `e` the frame's defect, everywhere within
/// `delta = ||U|^2 - R^2| + ||V|^2 - R^2| + 2 |U.V|`, and
/// `h = alpha cos t + beta sin t` (`alpha = C.U`, `beta = C.V`), within
/// `m = |(alpha, beta)|`: `m` at `t* = atan2(beta, alpha)`, `-m` half a turn on.
///
/// Over the arc `rho^2` is read at its two ends (the circle's own enclosure of its point
/// there), and at `t*` and `t* + pi` where they may lie in the arc; between those `h` is
/// monotone, so `rho^2` stands within `2 delta` of an end's. Where it is not decided
/// whether an extreme lies in the arc it is taken: it bounds `rho^2` everywhere, so the
/// upper end is sound, and only a point certainly inside raises the lower end. Each
/// `rho - r` is `(rho^2 - r^2) / (rho + r)`; the gap is the largest `|rho - r|`.
///
/// Off the other kinds the circle's height `z` along the axis counts too, all but the same all round
/// ([`off_kind`]). There the signed distance grows with `rho`, so its size is largest at the same
/// places; a torus's is convex in `rho`, least at `rho = R`, which is taken as well where the
/// circle may pass it (row PF8448: a rim of 10 the zone off a ring of 8 and 2, the search's enclosure
/// `1.6e-13` wide, the coincidence `7.1e-14` past the zone).
fn square_circle_closed_form(
    curve: &Curve,
    (lo, hi): (f64, f64),
    kind: Kind,
    axes: &Axes,
) -> Option<Bracket> {
    let Curve::Circle(circle) = curve else {
        return None;
    };
    let f = circle.frame();
    let rad = circle.radius().mm();
    // across the axis for a sphere too, whose own [`radii`] are space's
    let about = About::new(Kind::Cylinder { r: rad }, axes);
    // One ulp outward for each step and none for an exact zero or one: along an axis of space
    // the third coordinate, zero, then widens nothing.
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| {
        let [x, y, z] = each(a, b, Ivl::mul_ulp);
        x.add_ulp(y).add_ulp(z)
    };
    let across = |v: [Ivl; 3]| about.radii.map(|w| dot(v, vec3(w)).mul_ulp(about.unit));
    let rel = |p: Point3<Ivl>| {
        across([
            p.x.sub_ulp(Ivl::from(axes.o.x)),
            p.y.sub_ulp(Ivl::from(axes.o.y)),
            p.z.sub_ulp(Ivl::from(axes.o.z)),
        ])
    };
    let lift = |w: Vec3, k: f64| [w.x, w.y, w.z].map(|x| Ivl::from(x).mul_ulp(Ivl::from(k)));
    let q = f.origin();
    let up = |v: [Ivl; 3]| dot(v, vec3(axes.z)).mul_ulp(about.unit);
    let z = {
        let o = up([
            Ivl::difference(q.x, axes.o.x),
            Ivl::difference(q.y, axes.o.y),
            Ivl::difference(q.z, axes.o.z),
        ]);
        let lean = up(lift(f.x().as_vec(), rad)).mag() + up(lift(f.y().as_vec(), rad)).mag();
        let lean = round_up(lean);
        o + Ivl::new(-lean, lean)
    };
    let c = rel(Point3::new(Ivl::from(q.x), Ivl::from(q.y), Ivl::from(q.z)));
    let u = across(lift(f.x().as_vec(), rad));
    let v = across(lift(f.y().as_vec(), rad * circle.sense().sign()));
    let rr = Ivl::from(rad).mul_ulp(Ivl::from(rad));
    let delta = (dot(u, u) - rr).mag() + (dot(v, v) - rr).mag() + 2.0 * dot(u, v).mag();
    let delta = round_up(delta * (1.0 + f64::EPSILON));
    let delta = Ivl::new(-delta, delta);
    let (alpha, beta) = (dot(c, u), dot(c, v));
    let m = (alpha * alpha + beta * beta).sqrt();
    let base = dot(c, c) + rr + delta;
    let mut taken = Taken::new(kind, z);
    // The ends, from the circle's own enclosure of its point. Between them, away from `t*`
    // and `t* + pi`, `h` runs monotone, so `rho^2` stands within `2 delta` of an end's.
    // Every point of the circle has its `rho^2` within the extremes' hull, so an end's
    // enclosure, wide where `t` is far out, is cut to it.
    let two_delta = delta + delta;
    let (least, most) = (base - Ivl::from(2.0) * m, base + Ivl::from(2.0) * m);
    let cut = |q2: Ivl| Ivl::new(q2.lo.max(least.lo), q2.hi.min(most.hi));
    for t in [lo, hi] {
        let p = rel(circle.point_over(Ivl::from(t)));
        let q2 = dot(p, p);
        taken.take(cut(q2), true);
        taken.take(cut(q2 + two_delta), false);
    }
    // `t*` and `t* + pi`, each placed within `mu` of the true angle: the box of `(alpha,
    // beta)` turns its direction by at most its widths over `m`'s least (an arcsine, at most
    // `pi / 2` of its sine), and atan2 and the turn's sums round by a few ulps. A copy of
    // the angle within `mu` of the arc may hold the extreme; one whose whole `mu` lies in it
    // does.
    let star = fmath::atan2(beta.mid(), alpha.mid());
    let wid = (alpha.hi - alpha.lo) + (beta.hi - beta.lo);
    let mu = (m.lo > 0.0)
        .then(|| 2.0 * wid / m.lo + 16.0 * f64::EPSILON * (1.0 + lo.abs().max(hi.abs())));
    // An arc of a whole turn or more holds both extremes (`hi - lo` rounded down by at most
    // a unit in its last place). Else a bounded number of copies is read: the arc and its
    // `mu` on each side span under two turns, so at most three copies fall in it from the
    // first; where `mu` reaches half a turn, or the turn's number is past the floats' whole
    // numbers, the copies cannot be placed and each extreme may lie in the arc, not surely.
    let whole = hi - lo >= TAU * (1.0 + 4.0 * f64::EPSILON);
    for (turn, sign) in [(0.0, 1.0), (PI, -1.0)] {
        let at = star + turn;
        let (maybe, sure) = match mu {
            _ if whole => (true, true),
            Some(mu) if mu < PI => {
                let first = ((lo - at - mu) / TAU).floor() - 1.0;
                if !first.is_finite() || first + 1.0 == first {
                    (true, false)
                } else {
                    (0..4).fold((false, false), |(maybe, sure), k| {
                        let x = at + (first + f64::from(k)) * TAU;
                        (
                            maybe || (x + mu >= lo && x - mu <= hi),
                            sure || (x - mu >= lo && x + mu <= hi),
                        )
                    })
                }
            }
            _ => (true, false),
        };
        if maybe {
            taken.take(base + Ivl::from(2.0 * sign) * m, sure);
        }
    }
    if let Kind::Torus { major, .. } = kind {
        taken.pass(Ivl::from(major).square());
    }
    let b = Bracket::new(taken.lower.max(0.0), taken.upper)?;
    b.upper.is_finite().then_some(b)
}

/// The gap of [`square_circle_closed_form`] over the places of its circle taken so far, at the height
/// `z` off `kind`.
struct Taken {
    kind: Kind,
    z: Ivl,
    lower: f64,
    upper: f64,
    /// The least and the most `rho^2` may be at any of them.
    may: (f64, f64),
    /// A `rho^2` the arc surely comes down to, and one it surely comes up to.
    does: (f64, f64),
}

impl Taken {
    const fn new(kind: Kind, z: Ivl) -> Self {
        let none = (f64::INFINITY, f64::NEG_INFINITY);
        Self {
            kind,
            z,
            lower: 0.0,
            upper: 0.0,
            may: none,
            does: none,
        }
    }

    /// Takes a place whose `rho^2` is in `q2`, `sure` where the arc has it.
    fn take(&mut self, q2: Ivl, sure: bool) {
        // An enclosure that says nothing decides nothing.
        let g = off_kind(self.kind, q2, self.z).unwrap_or(Ivl::whole());
        self.upper = self.upper.max(g.hi).max(-g.lo);
        self.may = (self.may.0.min(q2.lo), self.may.1.max(q2.hi));
        if sure {
            self.lower = self.lower.max(g.lo).max(-g.hi);
            self.does = (self.does.0.min(q2.hi), self.does.1.max(q2.lo));
        }
    }

    /// Takes the place where `rho^2` is `at` if the arc may pass it, surely where it has a place on
    /// either side: `rho` runs through all between.
    fn pass(&mut self, at: Ivl) {
        if self.may.0 <= at.hi && at.lo <= self.may.1 {
            self.take(at, self.does.0 <= at.lo && at.hi <= self.does.1);
        }
    }
}

/// The signed distance off a kind with an axis of a point at `z` along it whose squared distance from
/// it is `q2`: each difference of lengths as that of their squares over their sum, which loses
/// nothing where they are near. `None` for a plane, and for a cone where the point's foot is not
/// proved past the apex.
fn off_kind(kind: Kind, q2: Ivl, z: Ivl) -> Option<Ivl> {
    let less = |sq: Ivl, r: f64| {
        let r = Ivl::from(r);
        (sq - r.square()) / (sq.sqrt() + r)
    };
    match kind {
        Kind::Plane => None,
        Kind::Cylinder { r } => Some(less(q2, r)),
        Kind::Sphere { r } => Some(less(q2 + z.square(), r)),
        Kind::Torus { major, minor } => Some(less(less(q2, major).square() + z.square(), minor)),
        Kind::Cone { r, k } => {
            let (past, k) = (less(q2, r), Ivl::from(k));
            let turn = k.square() + Ivl::from(1.0);
            let foot = Ivl::from(r) + k * ((past * k + z) / turn);
            (foot.lo > 0.0).then(|| (past - k * z) / turn.sqrt())
        }
    }
}

/// The budget units one closed-form read of a line's gap is charged: its two ends and the
/// foot of the perpendicular, one unit per point as the search charges.
const CLOSED_FORM_POINTS: u64 = 3;

/// A line's gap over `[lo, hi]` from a plane, sphere or cylinder in closed form, read in `N`
/// (row PF2235): no search; the caller charges [`CLOSED_FORM_POINTS`] per read. `None` for any
/// other curve or kind, or where an enclosure is not finite (the search answers those).
///
/// The search's brackets cannot close past the rounding of the series' squares, about
/// `eps rho^2` at the axis's scale (a seam line 1e-5 off a 31 mm cylinder brackets 8.8e-13
/// wide, `pt-e3856ff3`); read in exact sums ([`Expansion`]) the gap here is held to a few
/// units of its own last place, and in intervals about as wide as the search's floor, at a
/// fraction of its cost. A plane's height `z` is affine along the line, so its largest `|z|`
/// is at an end. A sphere's distance from its centre (world coordinates: no frame) and a
/// cylinder's from its axis (the product with its frame's `z`, [`radii`]) are `rho = |c + a t|`, convex in `t`: `rho - r` is largest at an end and
/// least at `t* = -c.a / a.a` where that lies inside, `rho^2 = (c.c a.a - (c.a)^2) / a.a`
/// there. Each `rho - r` is read as `(rho^2 - r^2) / (rho + r)`, the numerator in `N`, so in
/// exact sums a gap far below `r` keeps its digits. A plane's and a cylinder's lengths come out
/// `|z|` times those in space and are divided by it where the stored `z` is not exactly unit
/// ([`About`]). The gap is the larger of the largest
/// `rho - r` and the largest `r - rho`.
fn line_closed_form<N: Exact>(
    curve: &Curve,
    (lo, hi): (f64, f64),
    kind: Kind,
    axes: &Axes,
) -> Option<Bracket> {
    let Curve::Line(l) = curve else {
        return None;
    };
    let (p, d) = (l.origin(), l.direction());
    let rel = [
        N::difference(p.x, axes.o.x),
        N::difference(p.y, axes.o.y),
        N::difference(p.z, axes.o.z),
    ];
    let dir = [N::of(d.x), N::of(d.y), N::of(d.z)];
    let on = |w: Vec3, v: &[N; 3]| {
        v[0].times(&N::of(w.x))
            .plus(&v[1].times(&N::of(w.y)))
            .plus(&v[2].times(&N::of(w.z)))
    };
    // `z . z` where it is not 1 exactly: the plane's and the cylinder's lengths below are `|z|`
    // times those in space.
    let z = axes.z;
    let squared = || {
        let one = <Expansion as Exact>::of(1.0);
        let off = exact_dot(z, z).minus(&one);
        (off.sign() != 0).then(|| on(z, &[N::of(z.x), N::of(z.y), N::of(z.z)]))
    };
    let in_space = |b: Bracket, zz: Option<N>| match zz {
        None => Some(b),
        Some(zz) => {
            let b = Ivl::new(b.lower, b.upper).div_ulp(zz.enclosed().sqrt_ulp());
            Bracket::new(b.lo.max(0.0), b.hi)
        }
    };
    let b = match kind {
        Kind::Plane => {
            let (c, a) = (on(z, &rel), on(z, &dir));
            let z = |t: f64| c.plus(&a.times(&N::of(t))).enclosed();
            let (za, zb) = (z(lo), z(hi));
            if !(za.is_finite() && zb.is_finite()) {
                return None;
            }
            let b = Bracket::new(za.mig().max(zb.mig()), za.mag().max(zb.mag()))?;
            in_space(b, squared())
        }
        Kind::Sphere { r } => radial(&rel, &dir, r, None, (lo, hi)),
        Kind::Cylinder { r } => {
            let (zz, rows) = (squared(), radii(kind, z));
            let (c, a) = (rows.map(|w| on(w, &rel)), rows.map(|w| on(w, &dir)));
            in_space(radial(&c, &a, r, zz.as_ref(), (lo, hi))?, zz)
        }
        Kind::Cone { .. } | Kind::Torus { .. } => None,
    }?;
    b.upper.is_finite().then_some(b)
}

/// [`line_closed_form`]'s gap of `rho = |c + a t|` from `r` over `[lo, hi]`, or `None` where
/// an enclosure is not finite. Where the sign that places `t*` inside or outside the range
/// is not decided, or `a.a` may be zero (in intervals), the least is read over the whole
/// range at once. With `scale`, `c` and `a` are its square root times as long as in space, and
/// so is the gap returned.
fn radial<N: Exact>(
    c: &[N],
    a: &[N],
    r: f64,
    scale: Option<&N>,
    (lo, hi): (f64, f64),
) -> Option<Bracket> {
    let dot = |u: &[N], v: &[N]| {
        u.iter()
            .zip(v)
            .fold(N::of(0.0), |s, (p, q)| s.plus(&p.times(q)))
    };
    let (mut r_, mut r2) = (Ivl::from(r), N::of(r).times(&N::of(r)));
    if let Some(s) = scale {
        (r_, r2) = (r_ * s.enclosed().sqrt(), r2.times(s));
    }
    // `rho - r` at `t`: `(rho^2 - r^2) / (rho + r)`.
    let at = |t: f64| {
        let tt = N::of(t);
        let q: Vec<N> = c
            .iter()
            .zip(a)
            .map(|(ci, ai)| ci.plus(&ai.times(&tt)))
            .collect();
        let q2 = dot(&q, &q);
        q2.minus(&r2).enclosed() / (q2.enclosed().sqrt() + r_)
    };
    let (ga, gb) = (at(lo), at(hi));
    let ends = Ivl::new(ga.lo.min(gb.lo), ga.hi.min(gb.hi));
    // the least `rho - r`: at `t*` where it lies inside, else at an end.
    let aa = dot(a, a);
    let ca = dot(c, a);
    let sign = |v: Ivl| {
        if v.lo >= 0.0 {
            Some(true)
        } else if v.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    let ae = aa.enclosed();
    let inside = if ae.hi <= 0.0 {
        Some(false)
    } else {
        let past_lo = sign(
            ca.times(&N::of(-1.0))
                .minus(&aa.times(&N::of(lo)))
                .enclosed(),
        );
        let short_of_hi = sign(aa.times(&N::of(hi)).plus(&ca).enclosed());
        match (past_lo, short_of_hi) {
            (Some(false), _) | (_, Some(false)) => Some(false),
            (Some(true), Some(true)) => Some(true),
            _ => None,
        }
    };
    let foot = || {
        let n = dot(c, c).times(&aa).minus(&ca.times(&ca));
        let ne = n.enclosed();
        n.minus(&r2.times(&aa)).enclosed() / (ae * ((ne / ae).sqrt() + r_))
    };
    // Over the whole range at once: `rho^2` from the coordinates' enclosures there.
    let whole = || {
        let t = Ivl::new(lo, hi);
        let q2 = c.iter().zip(a).fold(Ivl::from(0.0), |s, (ci, ai)| {
            let x = ci.enclosed() + ai.enclosed() * t;
            let (m, big) = (x.mig(), x.mag());
            s + Ivl::checked(m * m, big * big)
        });
        (q2 - r2.enclosed()) / (q2.sqrt() + r_)
    };
    let least = match inside {
        Some(false) => ends,
        Some(true) => Some(foot()).filter(|g| g.is_finite()).unwrap_or_else(whole),
        None => whole(),
    };
    if !(ga.is_finite() && gb.is_finite() && least.is_finite()) {
        return None;
    }
    let lower = ga.lo.max(gb.lo).max(-least.hi).max(0.0);
    let upper = ga.hi.max(gb.hi).max(-least.lo);
    Bracket::new(lower, upper)
}

/// [`curve_surface_gap_then`] on `field`: the search to `first`, watching for `then`, and
/// where `carry_on` asks it, the bracket that met `then` on the way or the search carried on
/// to it; each bracket a distance's ([`distance`]) widened by `pad` ([`widened`]).
fn staged<F: Field>(
    field: F,
    cuts: &[f64],
    (first, then, carry_on): (Aim, Aim, impl Fn(Bracket) -> bool),
    pad: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Bracket, Option<Bracket>), GapError> {
    let done = |r| widened(distance(r), pad);
    let began = budget.used();
    let mut s = match Search::start(field, &[cuts], None, budget, stop) {
        Ok(s) => s,
        Err(e) => return done(Err(e)).map(|b| (b, None)),
    };
    s.watch = Some((then, None));
    let a = done(s.run(first, budget, stop))?;
    if !carry_on(a) {
        return Ok((a, None));
    }
    let b = if let Some(seen) = s.watch.and_then(|(_, seen)| seen) {
        done(Ok(seen))?
    } else {
        // perf: none; a guard that ends a carried run to a bound whose bracket stopped
        // narrowing ([`Narrowing`]), not later on the budget.
        if matches!(then, Aim::Bound { .. }) {
            s.narrowing = Some(Narrowing {
                began,
                next: budget.used(),
                width: f64::INFINITY,
            });
        }
        done(s.run(then, budget, stop))?
    };
    Ok((a, Some(b)))
}

/// A procedural surface as its net and the bound of the net's gap from it: a blend's exact
/// net with none; else the net built by rule (a revolution's or extrusion's, rounded once) or
/// fitted, where its bound is certified ([`NetProof::Certified`]) and the net covers the
/// surface's whole domain, so every point of the surface is within the bound of the net and
/// back. A point's distance from the surface is then within the bound of its distance from
/// the net (io4, ruled 12-05). Anything else is [`GapError::Procedural`].
fn through_net(p: &Procedural) -> Result<(&NurbsSurface<3>, f64), GapError> {
    if let Some(n) = p.exact_net() {
        return Ok((n, 0.0));
    }
    let NetProof::Certified { bound } = p.proof() else {
        return Err(GapError::Procedural);
    };
    let whole = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        _ => None,
    };
    let dom = p.domain();
    let (Some(u), Some(v)) = (whole(dom.u), whole(dom.v)) else {
        return Err(GapError::Procedural);
    };
    let have = p.net().domain();
    let (lo, hi) = (have.min(), have.max());
    let covers = lo.x <= u.min() && u.max() <= hi.x && lo.y <= v.min() && v.max() <= hi.y;
    if !covers || !bound.is_finite() {
        return Err(GapError::Procedural);
    }
    Ok((p.net(), bound))
}

/// A gap to a net, widened by `pad` both ways into the gap to the surface the net is within
/// `pad` of.
fn widened(r: Result<Bracket, GapError>, pad: f64) -> Result<Bracket, GapError> {
    if pad == 0.0 {
        return r;
    }
    let widen = |b: Bracket| Bracket {
        lower: round_down(b.lower - pad).max(0.0),
        upper: round_up(b.upper + pad),
    };
    match r {
        Ok(b) => Ok(widen(b)),
        Err(GapError::Undecided { reached, why }) => Err(GapError::Undecided {
            reached: widen(reached),
            why,
        }),
        Err(e) => Err(e),
    }
}

// ---------------------------------------------------------------------------------------
// A pcurve against its edge's curve.

/// The arcs of a kind's `u` and `v`, where its formula changes.
pub(crate) fn arcs_of(s: &Surface) -> (Option<Arcs>, Option<Arcs>) {
    match s {
        Surface::Cylinder(c) => (Some(c.arcs()), None),
        Surface::Cone(_) => (Some(cone::U), None),
        Surface::Sphere(_) => (Some(sphere::U), Some(sphere::V)),
        Surface::Torus(_) => (Some(torus::TURN), Some(torus::TURN)),
        Surface::Plane(_) | Surface::Nurbs(_) | Surface::Procedural(_) => (None, None),
    }
}

/// The arcs a revolution's `uv` is cut at for its own formula ([`Procedural::eval`]) under
/// an angle line in `v` (a rim along the generator), where each part lies on one arc of the
/// turn and one span of the generator: the turn's quarter arcs in `u`; in `v` the line's
/// arcs, which must be a conic generator's quarter arcs, or for a NURBS generator have
/// breaks holding every interior knot (a circle's exact form, a spindle's generator, row
/// `PF1620`); under any pcurve inside its range ([`v_within`] over `over`), a line
/// generator's turn alone (row `PF1766`). `None` for any other pcurve, definition or
/// generator.
fn revolution_arcs(
    p: &Procedural,
    pcurve: &Curve2,
    over: (f64, f64),
) -> Option<(Option<Arcs>, Option<Arcs>)> {
    let Definition::Revolution(r) = p.definition() else {
        return None;
    };
    // A line generator has no arcs in `v`: the definition's formula holds over a pcurve
    // inside its range, cut at the turn's quarter arcs as a cone's is, and on either side of
    // its seam (row `PF1766`: its net covers one period, so a pcurve across the seam leaves
    // it). A pcurve past the range is past the surface: left to the net, undecided there.
    if let Generator::Line { .. } = r.generator() {
        let range = r.range();
        return v_within(pcurve, over, range.min(), range.max()).then_some((Some(TURN), None));
    }
    let Curve2::AngleLine(l) = pcurve else {
        return None;
    };
    if l.axis() != AngleAxis::V || l.arcs().is_mobius() {
        return None;
    }
    let ((u, _), (v, _)) = p.cuts(1);
    if v.is_some() {
        return (v == Some(l.arcs())).then_some((u, v));
    }
    let g = r.generator_nurbs()?;
    let d = g.domain();
    let k = g.knots();
    let inner: Vec<f64> = k
        .iter()
        .copied()
        .filter(|&x| x > d.min() && x < d.max())
        .collect();
    let breaks = l.arcs().breaks(d.min(), d.max())?;
    inner
        .iter()
        .all(|x| breaks.contains(x))
        .then_some((u, Some(l.arcs())))
}

/// Whether every value of `pcurve`'s `v` over `over` is within `[lo, hi]`: a NURBS pcurve's
/// control points (positive weights: the hull holds the curve), a line's ends, a `u` angle
/// line's fixed `v`. `false` for any other pcurve.
fn v_within(pcurve: &Curve2, (a, b): (f64, f64), lo: f64, hi: f64) -> bool {
    let inside = |v: f64| lo <= v && v <= hi;
    match pcurve {
        Curve2::Nurbs(c) => {
            c.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0))
                && c.points().iter().all(|q| inside(q[1]))
        }
        Curve2::Line(l) => inside(l.point(a).y) && inside(l.point(b).y),
        Curve2::AngleLine(l) => l.axis() == AngleAxis::U && l.rate() == 0.0 && inside(l.other()),
        _ => false,
    }
}

/// `i` cut at the breaks of `a` strictly inside it, each part on one arc; `None` past a few
/// (a piece that long gains nothing from the jets). A part may come from rounding alone, as
/// a seam's `u` enclosed a few ulps either side of its break.
fn on_arcs(a: Option<Arcs>, i: Ivl) -> Option<Vec<Ivl>> {
    let Some(a) = a else {
        return Some(vec![i]);
    };
    let breaks = a.breaks(i.lo, i.hi)?;
    if breaks.len() > 4 {
        return None;
    }
    let mut cuts = Vec::with_capacity(breaks.len() + 2);
    cuts.push(i.lo);
    cuts.extend(breaks);
    cuts.push(i.hi);
    Some(
        cuts.iter()
            .zip(cuts.iter().skip(1))
            .map(|(&a, &b)| Ivl::new(a, b))
            .collect(),
    )
}

/// Whether a procedural surface is read by its own formula here: a revolution
/// ([`revolution_arcs`]), a closed-form extrusion ([`extrusion_arcs`]) or a one-piece path
/// sweep ([`Procedural::one_piece_sweep_arcs`]).
fn own_formula(p: &Procedural) -> bool {
    matches!(p.definition(), Definition::Revolution(_))
        || extrusion_arcs(p).is_some()
        || p.one_piece_sweep_arcs().is_some()
}

/// The arcs an extrusion of a line or conic is cut at for its own formula `C(u) + v E`
/// ([`Procedural::eval`]): the conic's quarter arcs in `u`, none in `v`. The formula holds
/// at every `u` and `v` (a conic's turn is periodic, a line and the slide unbounded), so
/// unlike the net it has no box a pcurve could leave: a slid arc cut on its silhouette has
/// a rim pcurve at its range's end, which an enclosure a rounding wide leaves (row
/// `PF2021`). `None` for any other definition or a NURBS generator.
fn extrusion_arcs(p: &Procedural) -> Option<(Option<Arcs>, Option<Arcs>)> {
    if !matches!(p.definition(), Definition::Extrusion(_)) {
        return None;
    }
    p.closed_form()?;
    let ((u, _), (v, _)) = p.cuts(1);
    Some((u, v))
}

fn eval_jet(s: &Surface, u: Jet2, v: Jet2, near: Point2) -> Option<[Jet2; 3]> {
    let p = match s {
        Surface::Plane(k) => k.eval(u, v, near),
        Surface::Cylinder(k) => k.eval(u, v, near),
        Surface::Cone(k) => k.eval(u, v, near),
        Surface::Sphere(k) => k.eval(u, v, near),
        Surface::Torus(k) => k.eval(u, v, near),
        Surface::Procedural(k) if own_formula(k) => k.eval(u, v, near),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    };
    Some([p.x, p.y, p.z])
}

/// The kind's formula over `u × v` on the arc holding `near` (a revolution's definition,
/// [`revolution_arcs`]); `None` for a NURBS face or any other procedural one.
fn eval_ivl(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<[Ivl; 3]> {
    let p = match s {
        Surface::Plane(k) => k.eval(u, v, near),
        Surface::Cylinder(k) => k.eval(u, v, near),
        Surface::Cone(k) => k.eval(u, v, near),
        Surface::Sphere(k) => k.eval(u, v, near),
        Surface::Torus(k) => k.eval(u, v, near),
        Surface::Procedural(k) if own_formula(k) => k.eval(u, v, near),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    };
    Some([p.x, p.y, p.z])
}

/// `[|S over the uv box - C over t|]`: the direct bound, through [`Surface::box_over`].
fn direct(s: &Surface, uv: Point2<Ivl>, c: [Ivl; 3]) -> Ivl {
    let b = Extent2d::from_corners(Point2::new(uv.x.lo, uv.y.lo), Point2::new(uv.x.hi, uv.y.hi))
        .and_then(|e| s.box_over(e));
    match b {
        Some(b) => {
            let (lo, hi) = (b.min(), b.max());
            norm(sub3(
                [
                    Ivl::new(lo.x, hi.x),
                    Ivl::new(lo.y, hi.y),
                    Ivl::new(lo.z, hi.z),
                ],
                c,
            ))
        }
        None => Ivl::whole(),
    }
}

struct PcurveField<'a> {
    surface: &'a Surface,
    pcurve: &'a Curve2,
    curve: &'a Curve,
    arcs: (Option<Arcs>, Option<Arcs>),
    lift: Option<Lift>,
}

/// Arcs past this many turn-quarters from the start of their angle are left to the
/// general path (the pad grows with the arc's index).
const MAX_ARC_INDEX: f64 = 64.0;

/// The pad on a lift through quarter arcs whose index is at most `k` in size, per unit of
/// the radius it turns: at least the composed map's departure from the angle.
///
/// The pcurve's angle coordinate on arc `k` is `(k + 1/2) L + tan(psi / 2) / a` with
/// `psi = phi - s0 - c_k`, where `s0` is the rounded start of the arcs (`0` or `-pi/2`) and
/// `c_k` the rounded `k pi/2 + pi/4`; the kind's formula takes the same `(k + 1/2) L` and
/// `a` back to `tau = tan(psi / 2)`, so (in exact arithmetic on those constants) its
/// `(cos, sin)` is `(cos psi, sin psi)` turned by the arc's middle angle, whose rounded
/// `(+-1/sqrt 2, +-1/sqrt 2)` is the true turn scaled by `1 + d`, `|d| <= 2^-53`. The point is
/// then at angle `phi + e_k` with `|e_k| <= |s0 - true| + |c_k - true|
/// <= (|k| + 2) 2^-52 pi/2`, radius scaled by `1 + d`. Where the pcurve's arc and the kind's
/// differ (a parameter a few ulps past a break) both formulas meet at the break to the same
/// order. `(|k| + 4) 2^-48` covers the sum more than five times over.
fn angle_pad(k: f64) -> f64 {
    round_up((k + 4.0) * f64::EPSILON * 16.0)
}

/// The largest arc index `phi` meets over `t` in `[lo, hi]` with `phi = start + sign t` on
/// `arcs`, or `None` past [`MAX_ARC_INDEX`] or (on the half turn) where the angle leaves
/// `[-pi/2 - 1/2, pi/2 + 1/2]`, the end arcs' formulas continuing past the poles.
fn arc_index(arcs: Arcs, start: f64, sign: f64, (lo, hi): (f64, f64)) -> Option<f64> {
    use core::f64::consts::FRAC_PI_2;
    let ends = [start + sign * lo, start + sign * hi];
    if !ends.iter().all(|e| e.is_finite()) {
        return None;
    }
    let from = if arcs.is_turn() { 0.0 } else { -FRAC_PI_2 };
    if !arcs.is_turn() && ends.iter().any(|e| e.abs() > FRAC_PI_2 + 0.5) {
        return None;
    }
    let k = ends
        .iter()
        .map(|e| ((e - from).abs() / FRAC_PI_2).ceil() + 1.0)
        .fold(0.0, f64::max);
    (k <= MAX_ARC_INDEX).then_some(k)
}

/// `(cos phi, sin phi)` with `phi = start + sign t`, as series in `t`.
fn angle_series(start: f64, sign: f64) -> (Series, Series) {
    let (sn, cs) = Ivl::from(start).sin_cos();
    let s = Ivl::from(sign);
    let z = Ivl::from(0.0);
    (Series::trig(z, cs, z - s * sn), Series::trig(z, sn, s * cs))
}

/// `(cos, sin)` of `arcs` at the parameter `x`, the kind's own formula on either arc at a
/// break, hulled.
fn arc_cos_sin(arcs: Arcs, x: f64) -> (Ivl, Ivl) {
    let t = Ivl::from(x);
    let a = arcs.cos_sin(t, arcs.piece(x, Approach::Above));
    let b = arcs.cos_sin(t, arcs.piece(x, Approach::Below));
    (a.0.hull(b.0), a.1.hull(b.1))
}

/// `S(p(t)) - C(t)` as series in `t`, each world coordinate, and the pad its bound takes.
struct Lift {
    d: [Series; 3],
    pad: f64,
}

impl Lift {
    /// `O + f (cos X + sin Y) + g Z - C` with `f` and `g` and `(cos, sin)` series of the
    /// first degree, `C` the curve's.
    fn of(
        axes: &Axes,
        f: Series,
        g: Series,
        cs: (Series, Series),
        c: &[Series; 3],
        pad: f64,
    ) -> Self {
        let o = [axes.o.x, axes.o.y, axes.o.z];
        let (x, y, z) = (vec3(axes.x), vec3(axes.y), vec3(axes.z));
        let minus = Ivl::from(-1.0);
        let zero = Ivl::from(0.0);
        let at = |o: f64, x: Ivl, y: Ivl, z: Ivl, c: &Series| {
            let dir = cs.0.scaled(x).plus(&cs.1.scaled(y));
            Series::trig(Ivl::from(o), zero, zero)
                .plus(&f.times(&dir))
                .plus(&g.scaled(z))
                .plus(&c.scaled(minus))
        };
        let d = [
            at(o[0], x[0], y[0], z[0], &c[0]),
            at(o[1], x[1], y[1], z[1], &c[1]),
            at(o[2], x[2], y[2], z[2], &c[2]),
        ];
        Self { d, pad }
    }

    /// The lift of `pcurve` on `surface` against `curve` over `range`, where it has one.
    fn new(surface: &Surface, pcurve: &Curve2, curve: &Curve, range: (f64, f64)) -> Option<Self> {
        let [k, a, b] = conic_parts(curve)?;
        let c = [
            Series::trig(k[0], a[0], b[0]),
            Series::trig(k[1], a[1], b[1]),
            Series::trig(k[2], a[2], b[2]),
        ];
        let zero = Ivl::from(0.0);
        let konst = |k: Ivl| Series::trig(k, zero, zero);
        if let Surface::Plane(p) = surface {
            // `S = O + u X + v Y`, exact: no pad.
            let [u, v] = planar_conic(pcurve)?;
            let f = p.frame();
            let (o, x, y) = (f.origin(), vec3(*f.x()), vec3(*f.y()));
            let o = [o.x, o.y, o.z];
            let at = |o: f64, x: Ivl, y: Ivl, c: &Series| {
                konst(Ivl::from(o))
                    .plus(&u.scaled(x))
                    .plus(&v.scaled(y))
                    .plus(&c.scaled(Ivl::from(-1.0)))
            };
            let d = [
                at(o[0], x[0], y[0], &c[0]),
                at(o[1], x[1], y[1], &c[1]),
                at(o[2], x[2], y[2], &c[2]),
            ];
            return Some(Self { d, pad: 0.0 });
        }
        let (u_arcs, v_arcs) = arcs_of(surface);
        match pcurve {
            Curve2::AngleLine(l) if l.rate() == 0.0 => {
                let sign = l.sense().sign();
                let k = arc_index(l.arcs(), l.start(), sign, range)?;
                let cs = angle_series(l.start(), sign);
                let at = Ivl::from(l.other());
                match l.axis() {
                    AngleAxis::U
                        if l.arcs() == TURN
                            && let Surface::Procedural(p) = surface
                            && let Some((o, r, q)) = p.parallel(l.other()) =>
                    {
                        // A revolution's parallel at the generator's `other`: `K + R cos +
                        // Q sin` on the definition's own quarter arcs (row `PF1620`).
                        let minus = Ivl::from(-1.0);
                        let at = |k: Ivl, r: Ivl, q: Ivl, c: &Series| {
                            konst(k)
                                .plus(&cs.0.scaled(r))
                                .plus(&cs.1.scaled(q))
                                .plus(&c.scaled(minus))
                        };
                        let d = [
                            at(o.x, r.x, q.x, &c[0]),
                            at(o.y, r.y, q.y, &c[1]),
                            at(o.z, r.z, q.z, &c[2]),
                        ];
                        let f = (r.x * r.x + r.y * r.y + r.z * r.z).sqrt();
                        let pad = round_up(2.0 * f.mag() * angle_pad(k));
                        Some(Self { d, pad })
                    }
                    AngleAxis::U if u_arcs == Some(l.arcs()) => {
                        // The angle runs round the axis at the fixed height `other`.
                        let (axes, f, g) = match surface {
                            Surface::Cylinder(s) => (s.axes(), Ivl::from(s.radius().mm()), at),
                            Surface::Cone(s) => (
                                s.axes(),
                                Ivl::from(s.radius().mm()) + Ivl::from(s.slope()) * at,
                                at,
                            ),
                            Surface::Sphere(s) => {
                                let (cl, sl) = arc_cos_sin(sphere::V, l.other());
                                let r = Ivl::from(s.radius().mm());
                                (s.axes(), r * cl, r * sl)
                            }
                            Surface::Torus(s) => {
                                let (cw, sw) = arc_cos_sin(torus::TURN, l.other());
                                let r = Ivl::from(s.minor().mm());
                                (s.axes(), Ivl::from(s.major().mm()) + r * cw, r * sw)
                            }
                            Surface::Plane(_) | Surface::Nurbs(_) | Surface::Procedural(_) => {
                                return None;
                            }
                        };
                        let pad = round_up(2.0 * f.mag() * angle_pad(k));
                        Some(Self::of(&axes, konst(f), konst(g), cs, &c, pad))
                    }
                    AngleAxis::V if v_arcs == Some(l.arcs()) => {
                        // The angle runs round the meridian at the fixed `u = other`.
                        let u_arcs = u_arcs?;
                        let (c0, s0) = arc_cos_sin(u_arcs, l.other());
                        let (axes, big, r) = match surface {
                            Surface::Sphere(s) => (s.axes(), 0.0, s.radius().mm()),
                            Surface::Torus(s) => (s.axes(), s.major().mm(), s.minor().mm()),
                            _ => return None,
                        };
                        let ri = Ivl::from(r);
                        let f = konst(Ivl::from(big)).plus(&cs.0.scaled(ri));
                        let g = cs.1.scaled(ri);
                        let turn = (konst(c0), konst(s0));
                        let pad = round_up(4.0 * r.abs() * angle_pad(k));
                        Some(Self::of(&axes, f, g, turn, &c, pad))
                    }
                    _ => None,
                }
            }
            Curve2::AngleWave(w) if u_arcs == Some(w.arcs()) => {
                let sign = w.sense().sign();
                let k = arc_index(w.arcs(), w.start(), sign, range)?;
                let (ac, as_) = w.amplitudes();
                let v = Series::trig(Ivl::from(w.mean()), Ivl::from(ac), Ivl::from(as_));
                let (axes, f) = match surface {
                    Surface::Cylinder(s) => (s.axes(), konst(Ivl::from(s.radius().mm()))),
                    Surface::Cone(s) => (
                        s.axes(),
                        konst(Ivl::from(s.radius().mm())).plus(&v.scaled(Ivl::from(s.slope()))),
                    ),
                    _ => return None,
                };
                let pad = round_up(2.0 * f.sup() * angle_pad(k));
                Some(Self::of(
                    &axes,
                    f,
                    v,
                    angle_series(w.start(), sign),
                    &c,
                    pad,
                ))
            }
            _ => None,
        }
    }

    /// `D` and its derivatives over `t`.
    fn jets(&self, t: Ivl) -> [Jet2; 3] {
        [self.d[0].jet(t), self.d[1].jet(t), self.d[2].jet(t)]
    }
}

fn vec3(v: Vec3) -> [Ivl; 3] {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

impl PcurveField<'_> {
    fn gap_at(&self, t: f64) -> Ivl {
        let ti = Ivl::from(t);
        let uv = self.pcurve.point_over(ti);
        let c = ivl3(self.curve.point_over(ti));
        // The uv at one parameter is a box a few roundings wide: the kind's formula on each
        // arc it meets encloses the surface over it as `box_over`'s parts would, without
        // cutting a box that narrow into `box_over`'s many parts (BO24b).
        let (Some(us), Some(vs)) = (on_arcs(self.arcs.0, uv.x), on_arcs(self.arcs.1, uv.y)) else {
            return direct(self.surface, uv, c);
        };
        let mut hull: Option<[Ivl; 3]> = None;
        for &ui in &us {
            for &vi in &vs {
                let Some(part) = eval_ivl(self.surface, ui, vi, Point2::new(ui.lo, vi.lo)) else {
                    return direct(self.surface, uv, c);
                };
                hull = Some(match hull {
                    None => part,
                    Some(h) => [h[0].hull(part[0]), h[1].hull(part[1]), h[2].hull(part[2])],
                });
            }
        }
        match hull {
            Some(h) => norm(sub3(h, c)),
            None => direct(self.surface, uv, c),
        }
    }

    /// A lower bound of [`direct`]'s bound over `[a, b]`: that box holds `S(p(a))` and the
    /// curve's box holds `C(b)`, so it reaches at least `|C(a) - C(b)| - |S(p(a)) - C(a)|`,
    /// and likewise from `b` (`BO24b`).
    fn direct_at_least(&self, (a, ga): (f64, Ivl), (b, gb): (f64, Ivl)) -> f64 {
        let ca = ivl3(self.curve.point_over(Ivl::from(a)));
        let cb = ivl3(self.curve.point_over(Ivl::from(b)));
        let chord = norm(sub3(ca, cb)).lo;
        let low = round_down(chord - ga.hi.max(gb.hi));
        if low.is_nan() { f64::NEG_INFINITY } else { low }
    }
}

impl Field for PcurveField<'_> {
    /// The gap at the point, kept for the chord bound of the pieces it ends.
    type Mark = Ivl;

    fn at(&self, t: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, Ivl), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        if let Some(lift) = &self.lift {
            // The mark is the series' own `|D|`; the pad goes on the bracket.
            let d = lift.jets(Ivl::from(t));
            let g = norm([d[0].f, d[1].f, d[2].f]);
            let upper = round_up(g.hi + lift.pad);
            return Ok((
                Bracket {
                    lower: round_down(g.lo - lift.pad).max(0.0),
                    upper: if upper.is_nan() { f64::INFINITY } else { upper },
                },
                g,
            ));
        }
        let g = self.gap_at(t);
        let upper = if g.hi.is_nan() { f64::INFINITY } else { g.hi };
        Ok((
            Bracket {
                lower: g.lo.max(0.0),
                upper,
            },
            g,
        ))
    }

    fn over(&self, a: (f64, Ivl), b: (f64, Ivl), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(self.piece(a, b))
    }
}

impl PcurveField<'_> {
    /// [`Field::over`]'s bound, which does no work to charge.
    fn piece(&self, (a, ga): (f64, Ivl), (b, gb): (f64, Ivl)) -> f64 {
        let i = Ivl::new(a, b);
        if let Some(lift) = &self.lift {
            let bound = round_up(vector_bound(lift.jets(i), (ga, gb), b - a) + lift.pad);
            return if bound.is_nan() { f64::INFINITY } else { bound };
        }
        let p = self.pcurve.jet_over::<Ivl, 2>(i, Approach::Above);
        // A rational edge's jets are its control hulls', the second derivative centred on the
        // third about the piece's middle (row PF2661): the interval evaluator's quotient rule
        // widens a rational span's second derivative hundreds of times past its variation (a
        // coil's seam of arcs, its pieces halved five times over), and a span a few ulps long
        // has a weight box reaching zero (row PF1602, pt-7985d500), which the hull of positive
        // weights is not. A polynomial edge keeps the evaluator's jets, met with its hulls only
        // where they are not finite: the hulls on every piece were a quarter of a round's op
        // (row PF2578, `report-peg-step-front-round-r2`).
        let c = if matches!(self.curve, Curve::Nurbs(n) if n.weights().is_some()) {
            self.curve.enclose_jet2_hull_centred(i)
        } else {
            let c = self.curve.jet_over::<Ivl, 2>(i, Approach::Above);
            if curve_jet_finite(&c) {
                c
            } else {
                self.curve.enclose_derivs_over::<2>(i)
            }
        };
        let natural = || {
            let natural = direct(self.surface, p.point, ivl3(c.point)).mag();
            if natural.is_nan() {
                f64::INFINITY
            } else {
                natural
            }
        };
        // The jets on each arc the uv box meets, hulled: at every `t` the point lies on one
        // of them, so the hull encloses `S(p(t))` and its derivatives there.
        let (Some(us), Some(vs)) = (
            on_arcs(self.arcs.0, p.point.x),
            on_arcs(self.arcs.1, p.point.y),
        ) else {
            return natural();
        };
        let mut s: Option<[Jet2; 3]> = None;
        for &ui in &us {
            for &vi in &vs {
                let u = Jet2::new(ui, p.d[0].x, p.d[1].x);
                let v = Jet2::new(vi, p.d[0].y, p.d[1].y);
                let Some(part) = eval_jet(self.surface, u, v, Point2::new(ui.lo, vi.lo)) else {
                    return natural();
                };
                s = Some(match s {
                    None => part,
                    Some(h) => [h[0].hull(part[0]), h[1].hull(part[1]), h[2].hull(part[2])],
                });
            }
        }
        let Some(s) = s else {
            return natural();
        };
        let cj = jets3(c.point, c.d[0], c.d[1]);
        let d = [s[0] - cj[0], s[1] - cj[1], s[2] - cj[2]];
        // A formula read as one smooth piece that is C1 only to its rounding (a screw's
        // stations): `D'` may jump by `S_u`'s jump times `|u'|` inside the piece (PF1756).
        let kink = match self.surface {
            Surface::Procedural(q) => {
                let j = q.su_jump(
                    p.point.x,
                    p.point.y,
                    Point2::new(p.point.x.lo, p.point.y.lo),
                );
                if j == 0.0 {
                    0.0
                } else {
                    round_up(j * p.d[0].x.mag())
                }
            }
            _ => 0.0,
        };
        let jets = vector_bound_kinked(d, (ga, gb), b - a, kink);
        // The direct bound is the costlier and, on a piece short enough for the jets, the
        // looser: it is taken only where it could be the smaller (BO24b).
        if jets <= self.direct_at_least((a, ga), (b, gb)) {
            jets
        } else {
            jets.min(natural())
        }
    }
}

/// Whether every coordinate of `c`'s point and derivatives is a finite interval.
fn curve_jet_finite<const K: usize>(c: &CurveJet<K, Ivl>) -> bool {
    let v = |x: Ivl, y: Ivl, z: Ivl| x.is_finite() && y.is_finite() && z.is_finite();
    v(c.point.x, c.point.y, c.point.z) && c.d.iter().all(|d| v(d.x, d.y, d.z))
}

/// Samples [`pcurve_seen_gap`] takes inside each span between the knots of the curve and its
/// pcurve, as the fit's span certificate does (`EdgeGap::seen`).
const SEEN_PER_SPAN: u32 = 16;

/// Spans [`pcurve_seen_gap`] reads at most; past it the caller proves the gap instead.
const SEEN_SPANS: usize = 512;

/// The largest same-parameter distance `|S(p(t)) - C(t)|` seen at [`SEEN_PER_SPAN`] points
/// inside each span of `over` between the knots of `curve` and `pcurve` (the pin's
/// `sampled_trim_gap` measures a trim the same way). A distance the pcurve's image is known
/// to reach, never a bound: a caller decides a route up front from it (scx-brep's fitting
/// writer under `Proofs::Defer`, scx-check's screen of a deferred record), and anything it
/// cannot settle is proved by [`pcurve_edge_gap`]. `None` for a distance not finite or more
/// than [`SEEN_SPANS`] spans.
#[must_use]
pub fn pcurve_seen_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
) -> Option<Length> {
    let (lo, hi) = (over.min(), over.max());
    let mut breaks = vec![lo, hi];
    if let Curve::Nurbs(n) = curve {
        breaks.extend(n.knots().iter().copied());
    }
    if let Curve2::Nurbs(n) = pcurve {
        breaks.extend(n.knots().iter().copied());
    }
    breaks.retain(|&k| k >= lo && k <= hi);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    if breaks.len() > SEEN_SPANS + 1 {
        return None;
    }
    let ts = breaks.windows(2).flat_map(|w| {
        let (a, b) = (
            w.first().copied().unwrap_or(lo),
            w.last().copied().unwrap_or(hi),
        );
        (1..=SEEN_PER_SPAN).map(move |i| {
            let s = (f64::from(i) - 0.5) / f64::from(SEEN_PER_SPAN);
            a * (1.0 - s) + b * s
        })
    });
    largest_seen(surface, pcurve, curve, ts)
}

/// The largest same-parameter distance `|S(p(t)) - C(t)|` at the parameters `ts`; `None` for
/// one not finite.
fn largest_seen(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    ts: impl IntoIterator<Item = f64>,
) -> Option<Length> {
    let mut most = 0.0_f64;
    for t in ts {
        let d = (surface.point(pcurve.point(t)) - curve.point(t)).length();
        if !d.is_finite() {
            return None;
        }
        most = most.max(d);
    }
    Some(Length::from_mm(most))
}

/// How many equal pieces of the interval [`pcurve_trim_seen_gap`] samples at, at least (the
/// pin's `TRIM_GAP_SAMPLES`, `topology::edgeuse::p3`).
const TRIM_GAP_SAMPLES: u32 = 32;

/// How many equal pieces of each knot span of the pcurve and of a NURBS curve
/// [`pcurve_trim_seen_gap`] samples besides (the pin's `TRIM_GAP_SPAN_SAMPLES`).
const TRIM_GAP_SPAN_SAMPLES: u32 = 4;

/// The most parameters [`pcurve_trim_seen_gap`] samples at: a curve whose spans would pass it
/// is sampled by the even pieces only (the pin's `TRIM_GAP_MAX_SAMPLES`).
const TRIM_GAP_MAX_SAMPLES: usize = 4096;

/// The pin's measure of a trim with "Certify geometry" off (`sampled_trim_gap` and its
/// `trim_gap_parameters`, `solidcore::topology::edgeuse::p3`): the largest distance seen
/// between `pcurve`'s image on `surface` and `curve` at the ends of [`TRIM_GAP_SAMPLES`]
/// equal pieces of `over`, and of [`TRIM_GAP_SPAN_SAMPLES`] equal pieces of each knot span of
/// the pcurve and of the curve, each of the two only where its spans keep the samples within
/// [`TRIM_GAP_MAX_SAMPLES`]. Unlike [`pcurve_seen_gap`] it never gives up on a curve of many
/// spans: a traced edge of thousands of knots is seen at the even pieces, as the pin sees it.
/// The distance is at the same parameter (a pcurve shares its edge's), where the pin takes
/// the nearest of a few Newton steps from it toward the curve: never less than the pin's.
/// MEASURED, not a bound: the sampled arm of [`pcurve_gap_under`]. `None` for an interval or
/// a distance not finite.
#[must_use]
pub fn pcurve_trim_seen_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
) -> Option<Length> {
    let (lo, hi) = (over.min(), over.max());
    if !(lo.is_finite() && hi.is_finite()) {
        return None;
    }
    let mut ts: Vec<f64> = (0..=TRIM_GAP_SAMPLES)
        .map(|i| {
            let s = f64::from(i) / f64::from(TRIM_GAP_SAMPLES);
            lo * (1.0 - s) + hi * s
        })
        .collect();
    let knots = [
        match pcurve {
            Curve2::Nurbs(n) => Some(n.knots()),
            _ => None,
        },
        match curve {
            Curve::Nurbs(n) => Some(n.knots()),
            _ => None,
        },
    ];
    for k in knots.into_iter().flatten() {
        let mut breaks = vec![lo];
        breaks.extend(k.iter().copied().filter(|&t| t > lo && t < hi));
        breaks.push(hi);
        breaks.dedup();
        let span = TRIM_GAP_SPAN_SAMPLES as usize;
        if ts.len() + breaks.len() * span > TRIM_GAP_MAX_SAMPLES {
            continue;
        }
        for w in breaks.windows(2) {
            let &[a, b] = w else { continue };
            for j in 1..TRIM_GAP_SPAN_SAMPLES {
                ts.push(a + (b - a) * f64::from(j) / f64::from(TRIM_GAP_SPAN_SAMPLES));
            }
            ts.push(b);
        }
    }
    ts.retain(|t| t.is_finite());
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    largest_seen(surface, pcurve, curve, ts)
}

/// The sample site [`BoundSite::PcurveEdgeGap`] for a caller that bounds a use's gap
/// `|S(p(t)) - C(t)|` of `pcurve` on `surface` from `curve` over `over` to `reach` (row
/// PF3744; the Boolean's imprint write takes it next, row PF3758).
///
/// - Prove arm: `prove`, the caller's certified search ([`pcurve_edge_gap`] or a reading of
///   it), run as it is.
/// - Sampled arm, under [`Proofs::Sample`] only: the pin's trim with "Certify geometry" off
///   (`solidcore::topology::edgeuse::p3::sampled_trim_raise_distance`). The gap is seen at
///   the pin's samples ([`pcurve_trim_seen_gap`], its `sampled_trim_gap`) and the use is
///   left covering twice the largest distance seen, `2 s`, which `stated` turns into the
///   caller's value; the [`Estimate`] carries the mark, and its stamp
///   ([`Estimate::into_parts`]) is `Deferred { PcurveEdgeGap }` for the record the value lands
///   on. It is measured, not a bound.
/// - The gate, decided up front from the samples: a use not seen ([`pcurve_trim_seen_gap`] gives
///   `None`) or seen with `2 s` past `reach` takes the Prove arm (the pin's
///   `sampled_trim_raise_distance` gives `None` past the edge tolerance limit and its caller
///   proves the trim), so a refusal for a gap past the reach is always proved. Not a retry:
///   nothing runs twice.
///
/// [`Proofs::Defer`] keeps the Prove arm here, although a bound site's sampled arm may run
/// under it: the callers' Defer results stay as they were (row PF3744's brief).
///
/// # Errors
///
/// `prove`'s, where it runs.
pub fn pcurve_gap_under<T, E: MarkSampled>(
    proofs: Proofs,
    (surface, pcurve, curve, over): (&Surface, &Curve2, &Curve, &Extent1d),
    reach: Length,
    prove: impl FnOnce() -> Result<T, E>,
    stated: impl FnOnce(Length) -> T,
) -> Result<Estimate<T>, E> {
    proofs.fork_bound_when(
        BoundSite::PcurveEdgeGap,
        &mut None::<Length>,
        (),
        |seen, ()| {
            *seen = proofs
                .samples()
                .then(|| pcurve_trim_seen_gap(surface, pcurve, curve, over))
                .flatten();
            Ok(seen.is_some_and(|s| s * 2.0 <= reach))
        },
        |_, ()| prove(),
        |seen, lic, ()| sampled::trim_stated(lic, *seen, reach, stated),
    )
}

/// The largest distance `|S(p(t)) - C(t)|` over `over` between a pcurve's image on
/// `surface` and its edge's `curve` at the same parameter (a pcurve shares its edge's
/// parameter), to `aim`, one budget unit per point evaluated. It is also an upper bound on
/// the edge's gap from the face the pcurve lies in.
///
/// On a NURBS surface the gap is bounded in closed form over each of the pcurve's pieces
/// (`compose`, `PF109`, `PF524`), and only what has no closed form is searched.
///
/// On a procedural surface that is not exactly its net (the pin's lift through an
/// approximate or offset net), the gap is its net's widened by
/// [`Procedural::bound`](crate::Procedural::bound) on both sides, which holds where the
/// pcurve's enclosure stays inside the net's box: a piece leaving it is unbounded, so such
/// a pcurve is [`GapError::Undecided`], never a pass. Such a bracket is never narrower than
/// twice the bound, so an aim's width is asked of the net's own gap: a straddling bracket
/// ends at most the width plus twice the bound wide (`PF1648`).
///
/// The answer is proved whatever mode the surface was made in. An offset's net fitted without
/// its proof states an estimate, twice the largest distance seen at samples
/// ([`Procedural::pad_is_estimate`]): it is never read here. The net's gap is proved over the
/// cells the pcurve runs through, on `budget`, and kept with the surface (row PF7877). That proof
/// holds at the parameters of the net's box: a pcurve past an end that is no period's by a
/// parameter's rounding is read on the end, and one further out is not read through the net. A mode
/// that takes a use's gap from samples asks [`pcurve_gap_under`], whose answer carries its debt.
///
/// # Errors
///
/// As [`curve_surface_gap`], but a procedural surface is never [`GapError::Procedural`].
pub fn pcurve_edge_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    span_gaps(surface, pcurve, curve, aim)(over, budget, stop)
}

/// The gap on each requested span of one pcurve. The surface and hence
/// its net on each knot cell stay fixed for the lifetime of the reader.
/// Each span has its own bounds, search and work charges.
pub(crate) fn span_gaps<'a>(
    surface: &'a Surface,
    pcurve: &'a Curve2,
    curve: &'a Curve,
    aim: Aim,
) -> impl FnMut(&Extent1d, &mut Budget, &Stop) -> Result<Bracket, GapError> + 'a {
    let mut nets = compose::Nets::new();
    move |over, budget, stop| gap_over(surface, pcurve, curve, over, aim, &mut nets, budget, stop)
}

fn gap_over(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
    aim: Aim,
    nets: &mut compose::Nets,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    let aim = aim.check()?;
    let (lo, hi) = range(over)?;
    let (n, pad) = match way(surface, pcurve, curve, (lo, hi), aim.precision()) {
        Way::Field(field) => {
            let mut breaks = knots3(curve);
            breaks.extend(knots2(pcurve));
            return distance(search(&field, &cuts_of(lo, hi, &breaks), aim, budget, stop));
        }
        Way::Net(n, pad) => (n, pad),
        Way::Analytic => {
            return analytic_gap(surface, pcurve, curve, (lo, hi), aim, budget, stop);
        }
    };
    // A net fitted without its proof states an estimate: its gap is proved where the pcurve
    // runs, whatever the mode (row PF7877).
    let pad = match (pad, surface) {
        (Some(pad), Surface::Procedural(p)) => {
            let open = |why| GapError::Undecided {
                reached: Bracket {
                    lower: 0.0,
                    upper: f64::INFINITY,
                },
                why,
            };
            let pad = pad
                .proved(p, pcurve, (lo, hi), budget, stop)
                .map_err(open)?;
            if pad.bound == f64::INFINITY {
                return Err(open(Short::Precision));
            }
            Some(pad)
        }
        (pad, _) => pad,
    };
    // Through a net within its bound, a bracket is never narrower than twice the bound:
    // the width asked is the net's own gap's ([`Aim::widened`], `PF1648`).
    let aim = match pad {
        Some(p) => aim.widened(round_up(2.0 * p.bound)),
        None => aim,
    };
    // A polynomial edge is cut only where it is not C1: across its other knots a piece
    // takes the second hodograph's hull ([`nurbs::second_over_run`]).
    let mut breaks = nurbs::breaks_c1(curve).unwrap_or_else(|| knots3(curve));
    breaks.extend(knots2(pcurve));
    // A first pass from the control points alone: a blend's rail is the row of its net
    // the pcurve runs along, and that bound needs no search; so is a screw wall's row
    // through a profile point, inside its net or through a procedural surface's (`PF34`).
    let row = match pad {
        None => nurbs::row_gap(n, pcurve, curve, (lo, hi))
            .or_else(|| nurbs::iso_row_gap(n, pcurve, curve, (lo, hi), None)),
        Some(_) => nurbs::iso_row_gap(n, pcurve, curve, (lo, hi), pad),
    };
    if let Some(upper) = row {
        let b = Bracket { lower: 0.0, upper };
        if aim.met(b) {
            return Ok(b);
        }
    }
    let field = nurbs::PcurveOnNurbs {
        n,
        pcurve,
        curve,
        net: pad,
        kept: nurbs::kept_in(n, pcurve, pad.is_some()),
        past: match surface {
            Surface::Procedural(p) if pad.is_some() && nurbs::reads_past_box(p) => Some(p),
            _ => None,
        },
    };
    let cells = compose::PcurveOnCells(&field);
    // One parameter has no piece to compose: the search reads the point (row PF7877).
    if lo < hi && cells.composes() {
        // A plane's chart of a NURBS curve is a polynomial only inside the curve's spans.
        if let Curve2::OnChart(o) = pcurve
            && let Some(Curve::Nurbs(c)) = compose::on_plane(o)
        {
            breaks.extend_from_slice(c.knots());
        }
        let cuts = cuts_in(lo, hi, &breaks, |_, _| 1);
        let found = cells
            .gap(&cuts, aim, nets, budget, stop)
            .map_err(|(reached, why)| GapError::Undecided { reached, why })?;
        if found.left.is_empty() {
            return Ok(found.bracket);
        }
        // The rest by the search, the closed form's bracket counted.
        let given = Some((lo, found.bracket));
        return distance(search_from(&field, &found.left, given, aim, budget, stop));
    }
    let cuts = cuts_at_breaks(lo, hi, &breaks, curve, aim.reach());
    distance(search(&field, &cuts, aim, budget, stop))
}

/// The answers of [`pcurve_edge_gap_then`]: the first aim's, and the second's where it was
/// asked.
pub type GapThen = (Result<Bracket, GapError>, Option<Result<Bracket, GapError>>);

/// [`pcurve_edge_gap`] to `first`, and then, where `carry_on` asks it of that bracket, to
/// `then`: each answer as [`pcurve_edge_gap`] gives it to that aim alone on `budget`. A gap
/// read by the definition's own formula at both aims' precisions ([`GapRoute::Search`]) is
/// searched once: its points and pieces, cut in the same order whatever the aim, are carried
/// on from where `first` met to where `then` meets (row SD157), not cut again from the start
/// (row PF4074: a twisted sweep's rim edges, each searched twice by the writer). `budget` is
/// charged for the points of both, which is what the search to `then` alone charges, so the
/// second ends where that search would, budget included. A first search that ends short of its
/// aim leaves no search to carry on: `then` is not asked (the caller asks it afresh). `None`
/// on any other route, where nothing is carried: the caller asks [`pcurve_edge_gap`] once per
/// aim.
///
/// # Errors
///
/// None of its own: each answer is [`pcurve_edge_gap`]'s for its aim.
#[allow(clippy::too_many_arguments)]
pub fn pcurve_edge_gap_then(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
    (first, then): (Aim, Aim),
    carry_on: impl Fn(Bracket) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<GapThen> {
    let (field, cuts, first, then) = (|| {
        let first = first.check().ok()?;
        let then = then.check().ok()?;
        let (lo, hi) = range(over).ok()?;
        // The field is the same at both precisions where both read it: its arcs do not
        // depend on the precision, only whether the formula is read at all.
        let (Way::Field(field), Way::Field(_)) = (
            way(surface, pcurve, curve, (lo, hi), first.precision()),
            way(surface, pcurve, curve, (lo, hi), then.precision()),
        ) else {
            return None;
        };
        let mut breaks = knots3(curve);
        breaks.extend(knots2(pcurve));
        let cuts = cuts_of(lo, hi, &breaks);
        Some((field, cuts, first, then))
    })()?;
    let mut search = match Search::start(field, &[&cuts[..]], None, budget, stop) {
        Ok(s) => s,
        Err(e) => return Some((distance(Err(e)), None)),
    };
    let a = distance(search.run(first, budget, stop));
    let b = match &a {
        Ok(g) if carry_on(*g) => Some(distance(search.run(then, budget, stop))),
        _ => None,
    };
    Some((a, b))
}

/// [`pcurve_edge_gap`] on a plane, cylinder, cone, sphere or torus ([`GapRoute::Analytic`]).
fn analytic_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    // A first pass for a pcurve that is the edge's curve through the surface's own chart:
    // a Bernstein bound per span, no search (74 §109); on a plane, also for the projected
    // B-spline that shares the curve's knots (PF1512). Matched cubic splines on
    // a cylinder use a common Taylor parameter on each span.
    let stopped = |_| GapError::Undecided {
        reached: Bracket {
            lower: 0.0,
            upper: f64::INFINITY,
        },
        why: Short::Stopped,
    };
    let spans = chart::spans_in(curve, (lo, hi), || stop.check()).map_err(stopped)?;
    // The splines are compared and gathered once for the pass and the search after it.
    let own = chart::OnOwnChart::of(surface, pcurve, curve, (lo, hi), || stop.check())
        .map_err(stopped)?;
    if budget.remaining() >= spans
        && let Some(g) = own
            .as_ref()
            .and_then(|own| own.bound((lo, hi), aim.reach(), stop))
            .or_else(|| chart::plane_spline_gap(surface, pcurve, curve, (lo, hi)))
            .or_else(|| cubic::gap(surface, pcurve, curve, (lo, hi), aim.reach(), stop))
    {
        let b = Bracket {
            lower: 0.0,
            upper: g.upper,
        };
        if aim.met(b) {
            // Never more than the spans the check above found remaining.
            budget.charge(g.spans).map_err(|e| GapError::Undecided {
                reached: Bracket {
                    lower: 0.0,
                    upper: f64::INFINITY,
                },
                why: Short::Exhausted(e),
            })?;
            return Ok(b);
        }
    }
    if let Some(upper) = chart::placed_chart(surface, pcurve, curve, (lo, hi), spans, budget, stop)
        && aim.met(Bracket { lower: 0., upper })
    {
        return Ok(Bracket { lower: 0., upper });
    }
    // The same spans searched to the aim, where the pass's shapes apply (row PF3790): its
    // Bernstein bounds and the values at the pieces' ends, not the field's interval jets.
    // One parameter has no Bézier piece to search.
    if let Some(own) = own.filter(|_| lo < hi) {
        let found = own.search((lo, hi), aim, budget, || stop.check());
        return found.map_err(|(reached, why)| GapError::Undecided { reached, why });
    }
    let field = PcurveField {
        surface,
        pcurve,
        curve,
        arcs: arcs_of(surface),
        lift: Lift::new(surface, pcurve, curve, (lo, hi)),
    };
    if let Some(section) = cubic::Quartic::new(&field, aim) {
        return distance(search(&section, &section.cuts(lo, hi), aim, budget, stop));
    }
    let mut breaks = knots3(curve);
    breaks.extend(knots2(pcurve));
    distance(search(&field, &cuts_of(lo, hi, &breaks), aim, budget, stop))
}

/// Which route [`pcurve_edge_gap`] takes for a pcurve, and so what it reads of its aim
/// besides when to stop (row PF2299). A caller that asks two aims of one gap and reads only
/// one decision of each (`scx_brep::within_reach`) can tell from it whether a search to
/// the wider aim alone decides whatever the narrower one does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GapRoute {
    /// A search over the field `S(p(t)) - C(t)` by the definition's own formula (a
    /// procedural surface's lift, a revolution's or a closed-form extrusion's arcs, a one-piece
    /// sweep): the points and pieces it reads, the order it cuts them in and the budget it
    /// charges do not depend on the aim, which only says when it stops.
    Search,
    /// On a plane, cylinder, cone, sphere or torus: a closed form, then [`GapRoute::Search`].
    /// The chart pcurve and matched cubic cylinder passes halve a span while its bound
    /// is above the aim's reach, a few times at most, so a larger reach
    /// halves a subset of the same pieces. The projected spline's closed form on a plane, which
    /// applies only to a spline pcurve, not to a chart one, does not read it. Where the chart
    /// pcurve's closed form does not meet the aim, its spans are searched on their Bézier
    /// pieces (row PF3790), cut in the same order whatever the aim, as the search's are.
    /// An analytic surface in a changed frame refines a fixed envelope over its spans.
    /// There the aim tests only the resulting bracket.
    Analytic,
    /// Through a NURBS net (a NURBS surface, or a procedural one read through its net): the
    /// aim's reach chooses the first cuts of a traced edge and a composed bound under the
    /// allowance is narrowed further, so the steps themselves depend on the allowance.
    Net,
}

/// The route [`pcurve_edge_gap`] takes for these inputs and `aim` ([`GapRoute`]).
///
/// # Errors
///
/// As [`pcurve_edge_gap`] for a bad aim or range.
pub fn pcurve_gap_route(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
    aim: Aim,
) -> Result<GapRoute, GapError> {
    let aim = aim.check()?;
    let range = range(over)?;
    Ok(match way(surface, pcurve, curve, range, aim.precision()) {
        Way::Field(_) => GapRoute::Search,
        Way::Analytic => GapRoute::Analytic,
        Way::Net(..) => GapRoute::Net,
    })
}

/// What [`pcurve_edge_gap`] has to prove of `surface` before it reads a pcurve's gap over `over`
/// through a net that states an estimate ([`Procedural::pad_is_estimate`]): the proved distance of
/// the net from the surface along the pcurve, at the parameters of it that lie in the net's box
/// or a whole number of shared periods from it (mm, infinite where none is proved), and the budget
/// units the proof is charged. Nothing is said of a part of the pcurve past the box. An `over` of
/// one parameter is that point. `None` where the gap is not read so. For a caller that sizes its
/// budget by the search alone, or reads how wide a bracket through the net must stay
/// (row PF7877). The proof is kept with the surface, so asking first costs nothing twice.
// perf: 37M instructions a cell of the net on PF7071's 12 x 12 sheet, once a cell
#[must_use]
pub fn pcurve_net_proof(surface: &Surface, pcurve: &Curve2, over: &Extent1d) -> Option<(f64, u64)> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    if !p.pad_is_estimate() {
        return None;
    }
    let range = range(over).ok()?;
    let mut budget = Budget::unlimited();
    let pad = nurbs::NetPad::of(p)
        .proved(p, pcurve, range, &mut budget, &Stop::new())
        .map_or(f64::INFINITY, |pad| pad.bound);
    Some((pad, budget.used()))
}

/// A route of [`pcurve_edge_gap`] ([`GapRoute`]), with what it reads by. One lives for one
/// call, on the stack, so its field is not boxed.
#[allow(clippy::large_enum_variant)]
enum Way<'a> {
    /// [`GapRoute::Search`] over this field.
    Field(PcurveField<'a>),
    /// [`GapRoute::Analytic`].
    Analytic,
    /// [`GapRoute::Net`] through this net, with its pad where it is within a bound of the
    /// surface.
    Net(&'a NurbsSurface<3>, Option<nurbs::NetPad>),
}

/// [`pcurve_edge_gap`]'s route for a pcurve over `(lo, hi)`, its aim's precision `precision`.
fn way<'a>(
    surface: &'a Surface,
    pcurve: &'a Curve2,
    curve: &'a Curve,
    (lo, hi): (f64, f64),
    precision: f64,
) -> Way<'a> {
    let p = match surface {
        Surface::Nurbs(n) => return Way::Net(n, None),
        Surface::Procedural(p) => p,
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => return Way::Analytic,
    };
    // A revolution's rim (an angle line at a fixed `v`) is the definition's own parallel, a
    // series in `t` like an analytic kind's (module doc, "A lift with a series"), not read
    // through the net (row `PF1620`).
    if let Some(lift) = Lift::new(surface, pcurve, curve, (lo, hi)) {
        return Way::Field(PcurveField {
            surface,
            pcurve,
            curve,
            arcs: arcs_of(surface),
            lift: Some(lift),
        });
    }
    // A rim along a revolution's generator, cut at the generator's arcs: the definition's
    // own formula on each arc, as an analytic kind's (row `PF1620`).
    // So is a closed-form extrusion's, everywhere (`C(u) + v E`, row `PF2021`).
    // A path sweep of one smooth piece (a twisted sweep's wall): the definition's own
    // formula, as a revolution's rim above, not its fitted net (row PF1739); a screw smooth
    // across its stations the same where its net is too coarse for the ask (row PF1756),
    // decided up front from the net's bound and the aim.
    if let Some(arcs) = revolution_arcs(p, pcurve, (lo, hi))
        .or_else(|| extrusion_arcs(p))
        .or_else(|| p.formula_arcs_for(precision))
    {
        return Way::Field(PcurveField {
            surface,
            pcurve,
            curve,
            arcs,
            lift: None,
        });
    }
    match p.exact_net() {
        Some(n) => Way::Net(n, None),
        // Through the net, widened by its bound inside its box.
        None => Way::Net(p.net(), Some(nurbs::NetPad::of(p))),
    }
}

// ---------------------------------------------------------------------------------------
// Points and curves.

/// The distance from `point` to `curve` at `t` (a vertex against its edge's end), enclosed
/// in intervals; no search, so no budget.
///
/// # Errors
///
/// [`GapError::NotFinite`] when `t` or the curve's point there is not finite.
pub fn vertex_curve_gap(point: Point3, curve: &Curve, t: f64) -> Result<Bracket, GapError> {
    if !t.is_finite() {
        return Err(GapError::NotFinite);
    }
    let c = ivl3(curve.point_over(Ivl::from(t)));
    let g = norm(sub3(
        c,
        [Ivl::from(point.x), Ivl::from(point.y), Ivl::from(point.z)],
    ));
    if g.is_finite() {
        Ok(Bracket {
            lower: g.lo.max(0.0),
            upper: g.hi,
        })
    } else {
        Err(GapError::NotFinite)
    }
}

/// The farthest `point` is from `surface` over the uv box `uv`, enclosed from above: the
/// surface's certified box there ([`Surface::box_over`]) against the point, at the box's
/// farthest corner (every point of the surface over `uv` is in the box). No search, so no
/// budget. Over a pole's collapsed iso line, how far a collapsed edge at a vertex stands off
/// the pole its use lifts to (row PF2928).
///
/// # Errors
///
/// [`GapError::NotFinite`] where the box cannot be enclosed or the distance overflows.
pub fn point_patch_reach(surface: &Surface, uv: Extent2d, point: Point3) -> Result<f64, GapError> {
    let b = surface.box_over(uv).ok_or(GapError::NotFinite)?;
    let p = [Ivl::from(point.x), Ivl::from(point.y), Ivl::from(point.z)];
    let far = b
        .corners()
        .iter()
        .map(|c| norm(sub3([Ivl::from(c.x), Ivl::from(c.y), Ivl::from(c.z)], p)).hi)
        .fold(0.0, f64::max);
    if far.is_finite() {
        Ok(far)
    } else {
        Err(GapError::NotFinite)
    }
}

/// The distance between two points, enclosed in intervals; no search, so no budget. The
/// vertex-to-vertex gap of 74 SU8 (`vertex_meet`): the same enclosure as [`vertex_curve_gap`].
///
/// # Errors
///
/// [`GapError::NotFinite`] when a coordinate is not finite or the distance overflows.
pub(crate) fn point_point_gap(a: Point3, b: Point3) -> Result<Bracket, GapError> {
    let at = |p: Point3| [Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)];
    if a == b && a.is_finite() {
        // The same point: the distance is exactly zero, not a widened enclosure of it.
        return Ok(Bracket {
            lower: 0.0,
            upper: 0.0,
        });
    }
    let (p, q) = (at(a), at(b));
    let g = norm([p[0].sub_ulp(q[0]), p[1].sub_ulp(q[1]), p[2].sub_ulp(q[2])]);
    if g.is_finite() {
        Ok(Bracket {
            lower: g.lo.max(0.0),
            upper: g.hi,
        })
    } else {
        Err(GapError::NotFinite)
    }
}

/// What [`nearest`] narrows its bracket to: `width`, or, given an `allowance`, until the
/// bracket is on one side of it ([`Aim::Decide`], row PF4804). A point's search against a
/// stretch or branch ([`point_curve_gap`] under `Aim::Decide`) wants only that side: narrowed
/// to the width as well, a point the tolerance off a rational circle cut its pieces until the
/// bracket was a few nanometres wide, 62% of a union of two swept tubes. The decision is the
/// one the narrowed bracket gives (both hold the nearest distance), and a bracket on the
/// allowance itself still narrows to the width, as before.
///
/// `enough`: a bracket whose upper end is at most this is the answer whatever its lower end
/// ([`Aim::point_enough`]): an outer search that only asks whether its gap passes an
/// allowance never reads a point's lower end that low (row PF5215).
#[derive(Clone, Copy, Debug)]
struct Ask {
    /// An explicit width below the rounding floor of an inner search.
    fine_point: bool,
    width: f64,
    allowance: Option<f64>,
    enough: Option<f64>,
}

impl Ask {
    /// Narrowed to `width`, but a bracket whose upper end is at most `enough` ends at once.
    const fn enough(width: f64, enough: Option<f64>) -> Self {
        Self {
            fine_point: false,
            width,
            allowance: None,
            enough,
        }
    }

    /// What a point of a curve pair is read to where it holds up [`Aim::Decide`]: a side of
    /// the allowance, else a quarter of the width, which its rounding at `scale` kept
    /// [`Aim::inner`] from asking. `None` where a point is read as narrow already.
    fn finer(aim: Aim, scale: f64) -> Option<Self> {
        let Aim::Decide { allowance, width } = aim else {
            return None;
        };
        let target = width / 4.0;
        (target > 0.0 && aim.inner(scale) > target).then(|| Self {
            allowance: Some(allowance),
            ..Self::enough(target, aim.point_enough())
        })
    }

    /// Whether the bracket `[0, reached]` (the distance at one point of the curve) is
    /// already the answer: as narrow as asked, within the allowance, or at most `enough`.
    fn settled(self, reached: f64) -> bool {
        reached <= self.width
            || self.allowance.is_some_and(|a| reached <= a)
            || self.enough.is_some_and(|e| reached <= e)
    }

    /// The search's aim on `sup -d`. `d`'s bracket exceeds `a` (`lower > a`) where `-d`'s
    /// upper end is below `-a`, and is within it (`upper <= a`) where `-d`'s lower end is at
    /// or above `-a`: [`Bracket::exceeds`] at the float just under `-a` reads both the same
    /// way.
    fn aim(self) -> Aim {
        match self.allowance {
            Some(a) => Aim::Decide {
                allowance: (-a).next_down(),
                width: self.width,
            },
            None => Aim::Width(self.width),
        }
    }
}

/// The nearest distance from the points of a box `p` to `curve` over its parameters, as
/// `sup -d`: a mark is the parameter, so the nearest's place comes back with it.
struct Nearest<'a> {
    fine_point: bool,
    p: [Ivl; 3],
    curve: &'a Curve,
}

impl Nearest<'_> {
    fn q(&self, t: Ivl) -> (Jet2, Ivl) {
        let j = self.curve.jet_over::<Ivl, 2>(t, Approach::Above);
        let e = sub3(ivl3(j.point), self.p);
        let (d1, d2) = (ivl3v(j.d[0]), ivl3v(j.d[1]));
        let mut q = Jet2::lift(0.0);
        for ((&f, &g), &h) in e.iter().zip(&d1).zip(&d2) {
            let c = Jet2::new(f, g, h);
            q = q + c * c;
        }
        (q, norm(e))
    }
}

/// A point's mark is the lower end of `q` there, which the piece bounds on either side of it
/// read again: kept, it is computed once per point, not once per piece (row SD157).
impl Field for Nearest<'_> {
    type Mark = f64;

    fn at(&self, t: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, f64), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        // Only the value enters the chord at an endpoint. The jet on
        // the open piece still bounds its second derivative. Rounding a
        // distant spline in world coordinates here can keep every child
        // wider than the requested bracket, even at a single parameter.
        let (lower, d) = if self.fine_point
            && let Curve::Nurbs(n) = self.curve
        {
            let e = sub3(n.point_enclosed_at(t, Approach::Above), self.p);
            let [x, y, z] = e;
            ((x.square() + y.square() + z.square()).lo, norm(e))
        } else {
            let (q, d) = self.q(Ivl::from(t));
            (q.f.lo, d)
        };
        Ok((
            Bracket {
                lower: -d.hi,
                upper: -d.lo.max(0.0),
            },
            lower,
        ))
    }

    /// `-` a lower bound on `d` over the piece: the chord bound on `q = d^2` from below,
    /// `min q >= min(q(a), q(b)) - h^2/8 sup |q''|`, and the box's distance, the larger.
    ///
    /// Its three jet evaluations charge nothing of their own: the search bounds at most two
    /// pieces per point it evaluates, and each point charges a unit ([`Field::at`]), so the
    /// bounds are within a fixed multiple of the units charged (PF1434). It polls `stop`.
    fn over(
        &self,
        a: (f64, f64),
        b: (f64, f64),
        _: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Short> {
        stop.check().map_err(|_| Short::Stopped)?;
        Ok(self.piece(a, b))
    }
}

impl Nearest<'_> {
    /// [`Field::over`]'s bound, charged there.
    fn piece(&self, (a, qa): (f64, f64), (b, qb): (f64, f64)) -> f64 {
        let h = b - a;
        let (qi, di) = self.q(Ivl::new(a, b));
        let ends = qa.min(qb);
        let low_q = round_down(ends - round_up(round_up(h * h) * qi.d2.mag() / 8.0));
        let by_chord = if low_q > 0.0 {
            round_down(low_q.sqrt())
        } else {
            0.0
        };
        let low = by_chord.max(di.lo);
        let m = a + (b - a) / 2.0;
        let low = if m > a && m < b {
            low
        } else {
            low.max(self.span_below(a, b))
        };
        if low.is_nan() { 0.0 } else { -low }
    }

    /// A lower bound on `d` over `[a, b]`, no float between them, read off the box of the control
    /// points where that is a whole span of the curve; zero elsewhere. A curve trimmed a rounding
    /// from a knot keeps a span that wide, whose jets are divided by the width: it was bounded by
    /// zero for good, and a point 1 mm off the curve ended undecided (row PF8409). A piece cut
    /// down to one rounding of a wider span is left at its jets' bound: the search has reached
    /// its rounding there and ends on it ([`Search::run`]), where a better bound for that piece
    /// alone had it cut every other piece as far.
    fn span_below(&self, a: f64, b: f64) -> f64 {
        let Curve::Nurbs(n) = self.curve else {
            return 0.0;
        };
        let ends = n.domain();
        if !(a >= ends.min() && a < ends.max()) {
            return 0.0;
        }
        let Ok(s) = n.knot_vector().span(a, Approach::Above) else {
            return 0.0;
        };
        if n.knots().get(s..=s + 1) != Some(&[a, b][..]) {
            return 0.0;
        }
        box_below(&self.p, &span_box(n, s))
    }
}

/// The nearest distance from every point of the box `p` to `curve` over `[lo, hi]`, and the
/// parameter where its upper bound is reached. A search floating point cannot finish still
/// gives its (valid, wider) bracket.
fn nearest(
    p: [Ivl; 3],
    curve: &Curve,
    (lo, hi): (f64, f64),
    ask: Ask,
    seed: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Bracket, f64), Short> {
    let field = Nearest {
        p,
        curve,
        fine_point: ask.fine_point,
    };
    // A guess at the nearest parameter is one more point, not a cut: a point near the
    // nearest at once gives the bracket its lower end, which is what the search otherwise
    // halves towards (where the curves meet, that ends it), and the pieces stay the same.
    let given = match seed.filter(|&s| s > lo && s < hi) {
        Some(s) => Some((s, field.at(s, budget, stop)?.0)),
        None => None,
    };
    // The distance at the guess bounds the nearest from above: where that already settles
    // the ask ([`Ask::settled`]: an outer search that reads no lower end there), it is the
    // answer, and the curve is not searched (row PF5215: a check's branch beside its edge
    // of 10^6 knots, every point of it within the allowance).
    if let Some((s, known)) = given
        && ask.settled(-known.lower)
    {
        let b = Bracket {
            lower: 0.0,
            upper: -known.lower,
        };
        return Ok((b, s));
    }
    if let Curve::Nurbs(n) = curve
        && n.span_tree().spans().len() >= MANY
    {
        return nearest_of_many(&field, n, (lo, hi), ask, given, budget, stop);
    }
    let cuts = cuts_of(lo, hi, &knots3(curve));
    nearest_from(&field, &[cuts], given, lo, ask, budget, stop)
}

/// [`nearest`]'s search over `runs` of cuts; `lo` is the parameter given where floating
/// point cannot finish it.
fn nearest_from<C: AsRef<[f64]>>(
    field: &Nearest<'_>,
    runs: &[C],
    given: Option<(f64, Bracket)>,
    lo: f64,
    ask: Ask,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Bracket, f64), Short> {
    let flip = |b: Bracket| Bracket {
        lower: (-b.upper).max(0.0),
        upper: -b.lower,
    };
    match search_from(field, runs, given, ask.aim(), budget, stop) {
        Ok((b, t)) => Ok((flip(b), t)),
        Err(GapError::Undecided {
            reached,
            why: Short::Precision,
        }) => Ok((flip(reached), lo)),
        Err(GapError::Undecided { why, .. }) => Err(why),
        Err(_) => Err(Short::Precision),
    }
}

/// [`nearest`] on a curve of [`MANY`] spans or more (a traced curve has up to 10^5). The
/// distance at the foot [`Curve::invert_within`] finds is an upper bound on the nearest, so a span
/// whose control points' box is farther than that holds no nearer point: the search runs
/// over the other spans alone, found by walking the curve's span tree. The foot is only a
/// point of the search, so a poor one keeps more spans and changes no bound; `given`, a
/// point already evaluated (a guess from the neighbours), is kept where it is nearer. What of
/// the range lies past an end of the curve is in no span's box: it is searched whole.
fn nearest_of_many(
    field: &Nearest<'_>,
    n: &NurbsCurve<3>,
    (lo, hi): (f64, f64),
    ask: Ask,
    given: Option<(f64, Bracket)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Bracket, f64), Short> {
    let [x, y, z] = field.p.map(Ivl::mid);
    let over = Extent1d::new(lo, hi);
    let foot = match field
        .curve
        .invert_within(Point3::new(x, y, z), over.as_ref(), budget, stop)
    {
        Ok(f) => f.into_foot().at,
        Err(CurveError::Exhausted(e)) => return Err(Short::Exhausted(e)),
        Err(CurveError::Stopped) => return Err(Short::Stopped),
        Err(_) => lo,
    };
    let at = if foot.is_finite() {
        foot.clamp(lo, hi)
    } else {
        lo
    };
    let (known, _) = field.at(at, budget, stop)?;
    let (at, known) = match given {
        Some((s, g)) if g.lower > known.lower => (s, g),
        _ => (at, known),
    };
    let reached = -known.lower;
    if ask.settled(reached) {
        // The nearest is in `[0, reached]`, which is as narrow as was asked, decided
        // within the allowance, or at most what the asker needs no lower end under.
        let b = Bracket {
            lower: 0.0,
            upper: reached,
        };
        return Ok((b, at));
    }
    let tree = n.span_tree();
    let (knots, spans, nodes) = (n.knots(), tree.spans(), tree.nodes());
    // The run's part of the range, when it has one.
    let part = |first: usize, last: usize| {
        let (&a, &b) = (knots.get(first)?, knots.get(last + 1)?);
        let (a, b) = (a.max(lo), b.min(hi));
        (a < b).then_some((a, b))
    };
    let ends = n.domain();
    let mut runs: Vec<Vec<f64>> = Vec::new();
    if lo < ends.min() {
        runs.push(cuts_of(lo, hi.min(ends.min()), knots));
    }
    // In pre-order, the left half first, so the spans kept come in order. Each node visited
    // (a box test, or a leaf's spans' box tests) charges one unit and polls `stop` (PF1434):
    // the tree of a traced curve holds up to 10^5 spans.
    let mut stack = vec![0_usize];
    while let Some(node) = stack.pop().and_then(|i| nodes.get(i)) {
        stop.check().map_err(|_| Short::Stopped)?;
        budget.charge(1).map_err(Short::Exhausted)?;
        let Some(held) = spans.get(node.run.clone()) else {
            continue;
        };
        let (Some(&first), Some(&last)) = (held.first(), held.last()) else {
            continue;
        };
        if part(first, last).is_none() || box_below(&field.p, &node.bbox) > reached {
            continue;
        }
        if let Some([l, r]) = node.halves {
            stack.extend([r, l]);
            continue;
        }
        for &s in held {
            let Some((a, b)) = part(s, s) else { continue };
            if box_below(&field.p, &span_box(n, s)) > reached {
                continue;
            }
            match runs.last_mut() {
                Some(run) if run.last() == Some(&a) => run.push(b),
                _ => runs.push(vec![a, b]),
            }
        }
    }
    if hi > ends.max() {
        let past = cuts_of(lo.max(ends.max()), hi, knots);
        match runs.last_mut() {
            Some(run) if run.last() == past.first() => run.extend(past.into_iter().skip(1)),
            _ => runs.push(past),
        }
    }
    nearest_from(field, &runs, Some((at, known)), at, ask, budget, stop)
}

/// A lower bound on the distance from the points of `p` to the piece of a curve whose
/// control points' box is `b`, which holds a rational curve read either way ([`span_box`]).
fn box_below(p: &[Ivl; 3], b: &SpanBox<3>) -> f64 {
    let mut sum = 0.0;
    for ((c, &l), &h) in p.iter().zip(&b.lo).zip(&b.hi) {
        let g = round_down(l - c.hi).max(round_down(c.lo - h)).max(0.0);
        sum = round_down(sum + round_down(g * g));
    }
    round_down(sum.max(0.0).sqrt()).max(0.0)
}

/// The distance from `point` to `curve` over `over`: the nearest, bracketed to `aim`, one
/// budget unit per point evaluated.
///
/// # Errors
///
/// As [`curve_surface_gap`] (no surface, so never pending).
pub fn point_curve_gap(
    point: Point3,
    curve: &Curve,
    over: &Extent1d,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    let aim = aim.check()?;
    let r = range(over)?;
    let p = [Ivl::from(point.x), Ivl::from(point.y), Ivl::from(point.z)];
    let scale = point.x.abs().max(point.y.abs()).max(point.z.abs());
    let width = match aim {
        Aim::Width(w) => w,
        Aim::Against(_) | Aim::Decide { .. } | Aim::Bound { .. } => aim.inner(scale),
    };
    let undecided = |reached, why| GapError::Undecided { reached, why };
    if matches!(curve, Curve::Line(_)) {
        let unknown = Bracket {
            lower: 0.0,
            upper: f64::INFINITY,
        };
        stop.check()
            .map_err(|_| undecided(unknown, Short::Stopped))?;
        budget
            .charge(1)
            .map_err(|e| undecided(unknown, Short::Exhausted(e)))?;
        if let Some(b) = point_line_closed_form(p, curve, r) {
            return if aim.met(b) {
                Ok(b)
            } else {
                Err(undecided(b, Short::Precision))
            };
        }
    }
    let allowance = match aim {
        Aim::Decide { allowance, .. } => Some(allowance),
        Aim::Width(_) | Aim::Against(_) | Aim::Bound { .. } => None,
    };
    // The search's enclosures are of the stored curve. `off`, how far that lies at most from the
    // curve of the control points, was needed while they were of the latter (before PF9132); it is
    // kept, and only widens the bracket.
    let off = match curve {
        Curve::Nurbs(n) => n.numerators_off(r.0, r.1),
        _ => 0.0,
    };
    let left = round_down(width - 2.0 * off);
    let search = match aim {
        Aim::Width(_) if off > 0.0 && left > 0.0 => left,
        _ => width,
    };
    // Only a direct width request can ask for more than the working
    // precision at this placement. Keep the same endpoint arithmetic
    // for decisions and curve pairs as for their piece bounds.
    let ask = Ask {
        fine_point: width < point_floor(scale),
        width: search,
        allowance,
        enough: None,
    };
    let (b, _) = nearest(p, curve, r, ask, None, budget, stop).map_err(|why| {
        undecided(
            Bracket {
                lower: 0.0,
                upper: f64::INFINITY,
            },
            why,
        )
    })?;
    let b = if off > 0.0 {
        Bracket {
            lower: round_down(b.lower - off).max(0.0),
            upper: round_up(b.upper + off),
        }
    } else {
        b
    };
    if aim.met(b) {
        Ok(b)
    } else {
        Err(undecided(b, Short::Precision))
    }
}

/// A point's distance from a line over `[lo, hi]` in closed form, in intervals: with `w` the
/// point less the line's origin and `d` its direction, the foot is at `t = w.d / d.d` and
/// the distance `|w x d| / |d|`, held to the rounding of a few products at the point's scale
/// (a search's bracket closes only to its width, which near an allowance leaves a gap
/// 1e-10 past it undecided: a sliver 1.00001e-5 wide at a 1e-5 reach, PF2788). The distance
/// along the line is convex in `t`, so a foot proved before `lo` (after `hi`) has the nearest
/// point at that end, and the distance is the end's (PF4150). A foot straddling an end is
/// bracketed by the line's distance below and the nearer of the ends and the clamped foot
/// above. `None` where an enclosure is not finite.
fn point_line_closed_form(p: [Ivl; 3], curve: &Curve, (lo, hi): (f64, f64)) -> Option<Bracket> {
    let at = |t: f64| ivl3(curve.point_over(Ivl::from(t)));
    let o = at(0.0);
    let d = sub3(at(1.0), o);
    let w = sub3(p, o);
    let dot = |u: [Ivl; 3], v: [Ivl; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let dd = dot(d, d);
    if !dd.is_positive() {
        return None;
    }
    let t = dot(w, d) / dd;
    let end = |e: f64| {
        let g = norm(sub3(p, at(e)));
        g.is_finite().then_some(g)
    };
    if !t.is_finite() {
        return None;
    }
    // The foot proved past an end: the nearest point is that end (convexity).
    if t.hi <= lo || t.lo >= hi {
        let g = end(if t.hi <= lo { lo } else { hi })?;
        return Bracket::new(g.mig(), g.mag());
    }
    let x = [
        w[1] * d[2] - w[2] * d[1],
        w[2] * d[0] - w[0] * d[2],
        w[0] * d[1] - w[1] * d[0],
    ];
    let g = (dot(x, x) / dd).sqrt();
    if !g.is_finite() {
        return None;
    }
    if t.lo > lo && t.hi < hi {
        return Bracket::new(g.mig(), g.mag());
    }
    // The foot straddles an end: the line's distance is a lower bound, and any point of the
    // range (an end, the foot's middle clamped into it) an upper one.
    let mid = (0.5 * (t.lo + t.hi)).clamp(lo, hi);
    let upper = [lo, hi, mid]
        .into_iter()
        .filter_map(end)
        .map(Ivl::mag)
        .fold(f64::INFINITY, f64::min);
    Bracket::new(g.mig(), upper.max(g.mig()))
}

/// The one-sided gap of the line `a` over `[lo, hi]` from the line `b` over `b_range`, in
/// closed form (PF4150): a point's distance from a segment is convex along a line, so its
/// largest over `a`'s piece is at one of the piece's ends, each read by
/// [`point_line_closed_form`]. `None` unless both are lines, or where an enclosure is not
/// finite. Two near-parallel edges a zone apart (a sliver's rims) otherwise cost the
/// general search a point's nearest search per point, and the bracket closes only to its
/// width near the allowance.
fn line_line_gap(
    a: &Curve,
    (lo, hi): (f64, f64),
    b: &Curve,
    b_range: (f64, f64),
) -> Option<Bracket> {
    if !(matches!(a, Curve::Line(_)) && matches!(b, Curve::Line(_))) {
        return None;
    }
    let [x, y] =
        [lo, hi].map(|t| point_line_closed_form(ivl3(a.point_over(Ivl::from(t))), b, b_range));
    let (x, y) = (x?, y?);
    Some(Bracket {
        lower: x.lower.max(y.lower),
        upper: x.upper.max(y.upper),
    })
}

/// How far the points of the circle `a` stand from the whole circle `b`, in closed form: every one
/// of these distances is in the interval. `None` unless both are circles. A point of `a` is at a
/// height over `b`'s plane and a distance from `b`'s axis known to within the two axes' offset and
/// tilt, and its nearest point of `b` is in its own direction from the axis. Two circles on one
/// axis are so read to rounding, wherever they stand (PF10289).
fn circle_distances(a: &Curve, b: &Curve) -> Option<Ivl> {
    let [beyond, height, round] = circle_offsets(a, b)?;
    let far = norm([beyond, height, Ivl::from(0.0)]) + round;
    far.is_finite().then_some(far)
}

/// How much farther from `b`'s axis than `b` itself the points of the circle `a` stand, negative
/// within it: the least and the most, in closed form, each a bound. `None` unless both are circles.
/// Of two circles in one plane that is how far `a` reaches past `b` (row PF11386).
#[must_use]
pub fn circle_beyond(a: &Curve, b: &Curve) -> Option<(f64, f64)> {
    let [beyond, _, round] = circle_offsets(a, b)?;
    let past = beyond + round;
    past.is_finite().then_some((past.lo, past.hi))
}

/// Of the points of the circle `a` against the circle `b`: how much farther from `b`'s axis they are
/// than `b`, their height over its plane, and what `b`'s own frame may be out of round.
fn circle_offsets(a: &Curve, b: &Curve) -> Option<[Ivl; 3]> {
    let (Curve::Circle(ca), Curve::Circle(cb)) = (a, b) else {
        return None;
    };
    let wide = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
    let dot = |p: [Ivl; 3], q: [Ivl; 3]| p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    let (fa, fb) = (ca.frame(), cb.frame());
    let (ra, rb) = (Ivl::from(ca.radius().mm()), Ivl::from(cb.radius().mm()));
    let one = Ivl::from(1.0);
    let z = wide(*fb.z());
    let long = norm(z);
    let n = z.map(|c| c / long);
    // how far a circle's `cos x + sin y` is from a unit vector, and from square to `n`
    let bent = |f: &scx_num::frame::Frame| {
        let (x, y) = (wide(*f.x()), wide(*f.y()));
        let size = |c: Ivl| Ivl::from(c.mag());
        let off = size(dot(x, x) - one) + size(dot(y, y) - one) + size(dot(x, y));
        let tilt = size(dot(x, n)) + size(dot(y, n));
        (Ivl::from(off.hi), Ivl::from(tilt.hi))
    };
    let ((off_a, tilt_a), (off_b, tilt_b)) = (bent(fa), bent(fb));
    let d = sub3(wide(fa.origin().to_vec()), wide(fb.origin().to_vec()));
    let along = dot(d, n);
    let across = norm(sub3(d, n.map(|c| c * along)));
    let either = |r: Ivl| Ivl::new(-r.hi, r.hi);
    // a point of `a`: its distance from `b`'s axis and its height over `b`'s plane
    // (two circles beside each other: at least what the offset is more than `a`'s radius)
    let own = ra * Ivl::new((one - off_a - tilt_a).lo, (one + off_a).hi);
    let mut from_axis = own + either(across);
    from_axis.lo = from_axis.lo.max((across - own).lo);
    let height = along + either(ra * tilt_a);
    Some([from_axis - rb, height, either(rb * (off_b + tilt_b))])
}

/// The least distance any point of the circle `a` has from the circle `b`, proved: `None` unless
/// both are circles, and 0 where nothing above it is proved, as for two that touch or cross. A part
/// of either stands off the other at least as far. What a one-sided gap does not say: that is its
/// largest distance, and two circles all of whose points are close may still touch (PF10289).
#[must_use]
pub fn circles_clear(a: &Curve, b: &Curve) -> Option<f64> {
    circle_distances(a, b).map(|d| d.lo.max(0.0))
}

/// The one-sided gap of the circle `a` (any part of it) from the circle `b`, by
/// [`circle_distances`]: `None` unless both are circles and `b_range` is a whole turn. A flat ring's
/// two rims, whose width the search of nearest points otherwise closes on piece by piece.
fn circle_circle_gap(a: &Curve, b: &Curve, b_range: (f64, f64)) -> Option<Bracket> {
    let Curve::Circle(cb) = b else {
        return None;
    };
    // the turn `b_range` lacks, a rounding of its two ends at most
    let lacks = (Ivl::new(TAU, TAU.next_up()) - (Ivl::from(b_range.1) - Ivl::from(b_range.0)))
        .hi
        .max(0.0);
    if lacks > 8.0 * f64::EPSILON * (1.0 + b_range.0.abs().max(b_range.1.abs())) {
        return None;
    }
    let far = circle_distances(a, b)?;
    let lacks = Ivl::from(cb.radius().mm()) * Ivl::from(lacks);
    Bracket::new(far.lo.max(0.0), (far + lacks).hi)
}

/// One curve's largest distance from another: `sup_t min_s |a(t) - b(s)|`, each `t`'s
/// nearest by an inner search, a piece bounded through the correspondence `s(t)` linear
/// between its ends' nearest parameters (the chord bound on `a(t) - b(s(t))`).
struct CurveCurve<'a> {
    a: &'a Curve,
    b: &'a Curve,
    b_range: (f64, f64),
    width: f64,
    /// A point's distance at or under this needs no lower end ([`Aim::point_enough`]).
    enough: Option<f64>,
    /// Where a point is read only to a rounding wider than [`Aim::Decide`]'s width needs: the
    /// ask a point that holds up the decision is read by ([`Field::refined`]).
    finer: Option<Ask>,
    /// A piece bound at or under this is never cut: the aim is met below it.
    fine: f64,
}

impl CurveCurve<'_> {
    fn gap(&self, t: f64, s: f64) -> Ivl {
        norm(sub3(
            ivl3(self.a.point_over(Ivl::from(t))),
            ivl3(self.b.point_over(Ivl::from(s))),
        ))
    }
}

impl Field for CurveCurve<'_> {
    type Mark = f64;

    fn at(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<(Bracket, f64), Short> {
        let p = ivl3(self.a.point_over(Ivl::from(t)));
        nearest(
            p,
            self.b,
            self.b_range,
            Ask::enough(self.width, self.enough),
            None,
            budget,
            stop,
        )
    }

    /// The inner search seeded with the nearest parameter of `a(t)` guessed from the
    /// neighbours' marks: their linear interpolation, polished by Newton steps on
    /// `(b(s) - a(t)) . b'(s) = 0` in floating point. The seed is only one more point of
    /// the inner search, so a poor guess costs one evaluation and changes no bound.
    fn between(
        &self,
        t: f64,
        (ta, sa): (f64, f64),
        (tb, sb): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Bracket, f64), Short> {
        let p = ivl3(self.a.point_over(Ivl::from(t)));
        let seed = self.foot(t, sa + (sb - sa) * ((t - ta) / (tb - ta)));
        nearest(
            p,
            self.b,
            self.b_range,
            Ask::enough(self.width, self.enough),
            seed,
            budget,
            stop,
        )
    }

    fn open(&self, b: Bracket) -> bool {
        self.finer.is_some_and(|k| {
            b.width() > k.width && k.allowance.is_some_and(|a| b.exceeds(a).is_none())
        })
    }

    /// The distance read at the mark `s`, the point's nearest so far, shows the rounding any
    /// reading has here: where that alone straddles the allowance, wider than the width
    /// needed, no search of `b` closes it, and none is made.
    fn refined(
        &self,
        t: f64,
        s: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Bracket>, Short> {
        let Some(ask) = self.finer else {
            return Ok(None);
        };
        budget.charge(1).map_err(Short::Exhausted)?;
        let g = self.gap(t, s);
        let here = Bracket {
            lower: g.lo.max(0.0),
            upper: g.hi,
        };
        if self.open(here) {
            return Ok(None);
        }
        let p = ivl3(self.a.point_over(Ivl::from(t)));
        nearest(p, self.b, self.b_range, ask, Some(s), budget, stop).map(|(b, _)| Some(b))
    }

    /// The smallest of three correspondences' bounds: `s` linear between the ends'
    /// nearest parameters (where `b` has no knot between them), and `s` held at either.
    fn over(&self, a: (f64, f64), b: (f64, f64), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(self.piece(a, b))
    }
}

impl CurveCurve<'_> {
    /// [`Field::over`]'s bound, which does no work to charge.
    fn piece(&self, (ta, sa): (f64, f64), (tb, sb): (f64, f64)) -> f64 {
        let h = tb - ta;
        let Some((ap, a1, a2)) = jet2_over(self.a, ta, tb) else {
            return f64::INFINITY;
        };
        let a = jets3(ap, a1, a2);
        let minus = |b: [Jet2; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let ends = (self.gap(ta, sa), self.gap(tb, sb));
        let held = |s: f64, end: (Ivl, Ivl)| {
            let p = ivl3(self.b.point_over(Ivl::from(s)));
            let b = p.map(Jet2::lift_ivl);
            vector_bound(minus(b), end, h)
        };
        let mut best =
            held(sa, (ends.0, self.gap(tb, sa))).min(held(sb, (self.gap(ta, sb), ends.1)));
        let (s0, s1) = (sa.min(sb), sa.max(sb));
        if let Some((bp, b1, b2)) = jet2_over(self.b, s0, s1) {
            let k = (Ivl::from(sb) - Ivl::from(sa)) / (Ivl::from(tb) - Ivl::from(ta));
            let k2 = sq(k);
            let b = jets3(bp, b1, b2).map(|j| Jet2::new(j.f, j.d1 * k, j.d2 * k2));
            best = best.min(vector_bound(minus(b), ends, h));
        }
        // Where the piece may still be cut (its bound above `fine`) and the chord term,
        // not the ends, holds the bound up (the curves agree but their parameters do not
        // run in proportion): a cubic correspondence that also matches the nearest's
        // slope at each end, whose miss is third order in `h` where the linear one's is
        // second.
        if best > self.fine
            && best > 2.0 * ends.0.hi.max(ends.1.hi)
            && let Some(b) = self.hermite((ta, sa), (tb, sb))
        {
            best = best.min(vector_bound(minus(b), ends, h));
        }
        // Where the piece may still be cut: the bound from `a`'s hull, which reads only
        // where `a` lies, not how fast its parameter runs (row PF5215).
        if best > self.fine {
            best = best.min(self.hull_bound((ta, sa), (tb, sb)));
        }
        best
    }
}

impl CurveCurve<'_> {
    /// A bound over the piece `[ta, tb]` of a NURBS `a` from its hull ([`Curve::hull_points`],
    /// the control points of the piece's own spans): with `Q` the chord of `b` from `b(s0)`
    /// to `b(s1)` (the ends' nearest parameters in order), every point `q` of `Q` lies within
    /// `(s1 - s0)^2 / 8 sup |b''|` of `b` over `[s0, s1]` (the chord bound), and `|p - Q|`,
    /// convex in `p`, is greatest over the hull at a control point; so each point of the
    /// piece lies within the largest control point's distance from `Q`, plus that, of `b`.
    /// A control point's distance is read to the point of `Q` at the share its float
    /// projection gives, in intervals with the hull's rounding: any point of `Q` bounds it.
    /// Unlike the jets' bound, nothing here reads how fast `a`'s parameter runs: a traced
    /// curve whose speed swings within a span (a check's branch beside its edge, its second
    /// derivative 140 over spans of 2e-4, row PF5215) is bounded by where it lies, and its
    /// pieces are not cut far below the span to tame that speed. `INFINITY` for another
    /// kind of `a`, a piece over more than [`HULL_SPANS`] knots (its hull is wide, and its
    /// cuts are read first), or where a bound cannot be had.
    fn hull_bound(&self, (ta, sa): (f64, f64), (tb, sb): (f64, f64)) -> f64 {
        let Curve::Nurbs(n) = self.a else {
            return f64::INFINITY;
        };
        let ks = n.knots();
        let inside = ks
            .partition_point(|&k| k < tb)
            .saturating_sub(ks.partition_point(|&k| k <= ta));
        if inside > HULL_SPANS {
            return f64::INFINITY;
        }
        let Some((pts, e)) = self.a.hull_points(ta, tb) else {
            return f64::INFINITY;
        };
        let (s0, s1) = (sa.min(sb), sa.max(sb));
        let (b0, b1) = (
            ivl3(self.b.point_over(Ivl::from(s0))),
            ivl3(self.b.point_over(Ivl::from(s1))),
        );
        let Some(dev) = self.chord_off(s0, s1, b0, b1) else {
            return f64::INFINITY;
        };
        let pad = Ivl::new(-e, e);
        let mut worst = 0.0_f64;
        for p in pts {
            let pi = [p.x, p.y, p.z].map(|c| Ivl::from(c) + pad);
            worst = worst.max(to_chord(pi, b0, b1));
        }
        let out = (Ivl::from(worst) + Ivl::from(dev)).hi;
        if out.is_finite() { out } else { f64::INFINITY }
    }

    /// How far a point of the chord of `b` from `b0 = b(s0)` to `b1 = b(s1)` may lie from
    /// `b` over `[s0, s1]`, rounded up: `(s1 - s0)^2 / 8 sup |b''|` where the second
    /// derivative is had ([`jet2_over`]); across one knot `k` where it is not (a rational
    /// edge's joint), the chord's distance from `b(k)` plus the larger of the two halves'
    /// bounds, as each point `A + l (C - A)` of a chord `AC` lies within `|B - P|` of the
    /// path `A B C`, `P = A + m (C - A)` for any `m` in `[0, 1]` (the point at share `l / m`
    /// of `AB`, or at `(l - m) / (1 - m)` of `BC`, is `P - B` scaled by at most 1 away).
    /// `None` across more knots, or where a bound cannot be had: the piece is cut.
    fn chord_off(&self, s0: f64, s1: f64, b0: [Ivl; 3], b1: [Ivl; 3]) -> Option<f64> {
        let plain = |lo: f64, hi: f64| -> Option<f64> {
            if hi <= lo {
                return Some(0.0);
            }
            let (_, _, d2) = jet2_over(self.b, lo, hi)?;
            let m = norm([d2.x, d2.y, d2.z].map(|c| Ivl::from(c.mag())));
            Some((sq(Ivl::from(hi) - Ivl::from(lo)) * m / Ivl::from(8.0)).hi)
        };
        if let Some(d) = plain(s0, s1) {
            return Some(d);
        }
        let Curve::Nurbs(n) = self.b else {
            return None;
        };
        let ks = n.knots();
        let (i, j) = (
            ks.partition_point(|&k| k <= s0),
            ks.partition_point(|&k| k < s1),
        );
        let inner = ks.get(i..j)?;
        let k = *inner.first()?;
        if inner.iter().any(|&x| x != k) {
            return None;
        }
        let bk = ivl3(self.b.point_over(Ivl::from(k)));
        let halves = plain(s0, k)?.max(plain(k, s1)?);
        let out = (Ivl::from(to_chord(bk, b0, b1)) + Ivl::from(halves)).hi;
        out.is_finite().then_some(out)
    }
}

/// The distance from `p` to the point of the chord from `b0` to `b1` at the share `p`'s
/// float projection gives (clamped to the chord), rounded up: a bound on `p`'s distance
/// from the chord, as any point of it bounds that.
fn to_chord(p: [Ivl; 3], b0: [Ivl; 3], b1: [Ivl; 3]) -> f64 {
    let [x0, y0, z0] = b0;
    let [x1, y1, z1] = b1;
    let [px, py, pz] = p;
    let d = Vec3::new(
        x1.mid() - x0.mid(),
        y1.mid() - y0.mid(),
        z1.mid() - z0.mid(),
    );
    let len2 = d.dot(d);
    let lam = if len2 > 0.0 {
        let v = Vec3::new(
            px.mid() - x0.mid(),
            py.mid() - y0.mid(),
            pz.mid() - z0.mid(),
        );
        (v.dot(d) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let l = Ivl::from(if lam.is_finite() { lam } else { 0.0 });
    let q = [x0 + (x1 - x0) * l, y0 + (y1 - y0) * l, z0 + (z1 - z0) * l];
    norm(sub3(p, q)).hi
}

impl CurveCurve<'_> {
    /// `ds/dt` of the nearest point `s` of `b` to `a(t)`, from `(a(t) - b(s)) . b'(s) = 0`:
    /// `a' . b' / (|b'|^2 + (b - a) . b'')`. Only a guide for [`CurveCurve::hermite`], so
    /// plain floating point; `None` where it is not finite.
    fn slope(&self, t: f64, s: f64) -> Option<f64> {
        let a = self.a.jet::<1>(t, Approach::Above);
        let b = self.b.jet::<2>(s, Approach::Above);
        let den = b.d[0].dot(b.d[0]) + (b.point - a.point).dot(b.d[1]);
        let m = a.d[0].dot(b.d[0]) / den;
        m.is_finite().then_some(m)
    }

    /// The nearest parameter of `b` to `a(t)` from the guess `s`: two Newton steps on
    /// `(b(s) - a(t)) . b'(s) = 0` in floating point, kept in `b`'s range. A guide only
    /// (a seed of the certified inner search); `None` where a step is not finite.
    fn foot(&self, t: f64, mut s: f64) -> Option<f64> {
        let p = self.a.point(t);
        for _ in 0..2 {
            let b = self.b.jet::<2>(s, Approach::Above);
            let e = b.point - p;
            let step = e.dot(b.d[0]) / (b.d[0].dot(b.d[0]) + e.dot(b.d[1]));
            s = (s - step).clamp(self.b_range.0, self.b_range.1);
            if !s.is_finite() {
                return None;
            }
        }
        Some(s)
    }

    /// `b(s(t))` over `[ta, tb]` as jets in `t`, for the cubic Hermite correspondence `s`
    /// with `s(ta) = sa`, `s(tb) = sb` and the nearest's slopes at both ends. The cubic's
    /// value and derivatives are enclosed by the hulls of its Bernstein coefficients and
    /// their differences, in interval arithmetic, so `s` passes through `sa` and `sb`
    /// exactly. `None` where a slope is not finite, or the enclosure of `s` leaves `b`'s
    /// range or holds a knot of `b`.
    fn hermite(&self, (ta, sa): (f64, f64), (tb, sb): (f64, f64)) -> Option<[Jet2; 3]> {
        let h = Ivl::from(tb) - Ivl::from(ta);
        let (ma, mb) = (self.slope(ta, sa)?, self.slope(tb, sb)?);
        let (two, three, six) = (Ivl::from(2.0), Ivl::from(3.0), Ivl::from(6.0));
        let c0 = Ivl::from(sa);
        let c3 = Ivl::from(sb);
        let c1 = c0 + Ivl::from(ma) * h / three;
        let c2 = c3 - Ivl::from(mb) * h / three;
        let f = c0.hull(c1).hull(c2).hull(c3);
        let d1 = ((c1 - c0) * three)
            .hull((c2 - c1) * three)
            .hull((c3 - c2) * three)
            / h;
        let d2 = ((c2 - c1 * two + c0) * six).hull((c3 - c2 * two + c1) * six) / (h * h);
        if !(f.is_finite() && d1.is_finite() && d2.is_finite())
            || f.lo < self.b_range.0
            || f.hi > self.b_range.1
        {
            return None;
        }
        let (bp, bd1, bd2) = jet2_over(self.b, f.lo, f.hi)?;
        let (p, b1, b2) = (ivl3(bp), ivl3v(bd1), ivl3v(bd2));
        let d1s = sq(d1);
        let jet = |p, b1, b2| Jet2::new(p, b1 * d1, b2 * d1s + b1 * d2);
        let ([p0, p1, p2], [u0, u1, u2], [v0, v1, v2]) = (p, b1, b2);
        Some([jet(p0, u0, v0), jet(p1, u1, v1), jet(p2, u2, v2)])
    }
}

/// How far `a` over `a_over` strays from `b` over `b_over`: the one-sided Hausdorff
/// distance `sup_t min_s |a(t) - b(s)|`, to `aim`, one budget unit per point of either
/// search. The symmetric distance is the larger of both ways. The same curve over a part
/// of `b_over` is exactly zero, with no search.
///
/// # Errors
///
/// As [`curve_surface_gap`] (never pending).
pub fn curve_curve_gap(
    a: &Curve,
    a_over: &Extent1d,
    b: &Curve,
    b_over: &Extent1d,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    let aim = aim.check()?;
    let (lo, hi) = range(a_over)?;
    let b_range = range(b_over)?;
    // The same curve over a part of its own range: every point of `a` is a point of `b`,
    // so the gap is exactly zero (a stitch's two copies of one edge).
    if a == b && b_range.0 <= lo && hi <= b_range.1 {
        return Ok(Bracket {
            lower: 0.0,
            upper: 0.0,
        });
    }
    // The same curve over a range that overlaps `b_over` and runs past it at one end or
    // both (two pieces of one cut curve whose ends were found a rounding apart, PF2558's
    // sewn lamina, SD300): a point of the overlap is a point of `b`, and a point past `b`'s
    // end is within the overhang's enclosure of that end, which lies on `b`; the gap is at
    // most the larger overhang enclosure's diagonal. Where that bracket meets the aim it is
    // the answer and nothing is searched.
    if let Some(upper) = same_curve_overhang(a, (lo, hi), b, b_range) {
        let bracket = Bracket { lower: 0.0, upper };
        if aim.met(bracket) {
            return Ok(bracket);
        }
    }
    // Two NURBS curves of one net shape (one knot vector and one set of weights, either way
    // round): at each parameter both points are the same convex combination of their
    // control points, so the gap is at most the farthest corresponding pair. Where that bracket already meets the aim (a
    // stitch's two fits of one shared edge), it is the answer and nothing is searched.
    if let Some(upper) = shared_net_bound(a, (lo, hi), b, b_range) {
        let bracket = Bracket { lower: 0.0, upper };
        if aim.met(bracket) {
            return Ok(bracket);
        }
    }
    // Two fits of one edge where one is the other with knots inserted or the edge split in
    // two (a refined sheet beside an unrefined one, PF2391): the same bound on the pieces,
    // the coarser net refined to the finer's knots.
    if let Some(upper) = refined_net_bound(a, (lo, hi), b, b_range) {
        let bracket = Bracket { lower: 0.0, upper };
        if aim.met(bracket) {
            return Ok(bracket);
        }
    }
    // Two fits of one edge span for span (knots that agree only to rounding, as a fit run
    // backwards whose reflected knots are not exact, or one span at a higher degree,
    // PF2623): each span's Bezier points bound the gap.
    if let Some(upper) = segment_bound(a, (lo, hi), b, b_range) {
        let bracket = Bracket { lower: 0.0, upper };
        if aim.met(bracket) {
            return Ok(bracket);
        }
    }
    // A line and a polynomial fit of it (PF5265): the same pairing, the line cut where the
    // fit's spans end.
    if let Some(upper) = line_segment_bound(a, (lo, hi), b, b_range) {
        let bracket = Bracket { lower: 0.0, upper };
        if aim.met(bracket) {
            return Ok(bracket);
        }
    }
    // Two lines: the closed form, as narrow as the rounding allows, so what it does not
    // meet no search would.
    if let Some(bracket) = line_line_gap(a, (lo, hi), b, b_range) {
        stop.check().map_err(|_| GapError::Undecided {
            reached: bracket,
            why: Short::Stopped,
        })?;
        budget.charge(1).map_err(|e| GapError::Undecided {
            reached: bracket,
            why: Short::Exhausted(e),
        })?;
        return if aim.met(bracket) {
            Ok(bracket)
        } else {
            Err(GapError::Undecided {
                reached: bracket,
                why: Short::Precision,
            })
        };
    }
    // Two circles: the closed form, where the aim is met by it. Tilted or offset axes are read
    // more finely by the search.
    if let Some(bracket) = circle_circle_gap(a, b, b_range)
        && aim.met(bracket)
    {
        stop.check().map_err(|_| GapError::Undecided {
            reached: bracket,
            why: Short::Stopped,
        })?;
        budget.charge(1).map_err(|e| GapError::Undecided {
            reached: bracket,
            why: Short::Exhausted(e),
        })?;
        return Ok(bracket);
    }
    let scale = [a.point(lo), a.point(hi)]
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0, f64::max);
    let field = CurveCurve {
        a,
        b,
        b_range,
        width: aim.inner(scale),
        enough: aim.point_enough(),
        finer: Ask::finer(aim, scale),
        fine: aim.fine(),
    };
    distance(search(&field, &curve_cuts(a, lo, hi), aim, budget, stop))
}

/// The most knots a piece of [`curve_curve_gap`]'s `a` may hold inside for its hull bound
/// (`CurveCurve::hull_bound`) to be read: a wider piece's hull is wide, and is cut first.
const HULL_SPANS: usize = MANY;

/// Where [`curve_curve_gap`]'s search starts on `a` over `[lo, hi]`: each knot span in
/// [`FIRST`] parts; but where a polynomial NURBS curve has [`MANY`] knots or more inside
/// (a traced curve: a check's branch of 147644 knots beside its edge, row PF5215), only its
/// breaks where it is not C1 ([`nurbs::breaks_c1`]), each part one piece. Across its other
/// knots a piece's second derivative is the second hodograph's hull ([`jet2_over`]), so
/// the chord bound holds over the piece; the search cuts it further wherever its bound needs
/// it, rather than reading a nearest point at four places in every span first. Which cuts
/// start the search is a choice of method only: the bracket meets the aim either way.
fn curve_cuts(a: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let knots = knots3(a);
    let inside = knots.iter().filter(|&&k| k > lo && k < hi).count();
    match (nurbs::breaks_c1(a), a) {
        (Some(breaks), Curve::Nurbs(n)) if inside >= MANY => {
            cuts_in(lo, hi, &thin_breaks(n.knots(), &breaks), |_, _| 1)
        }
        _ => cuts_of(lo, hi, &knots),
    }
}

/// The breaks of [`curve_cuts`] kept: a break is dropped where the piece it would end and
/// the next one together hold no more than [`HULL_SPANS`] knots, so a curve C0 at every
/// knot (a traced torus branch of 931637 knots, row PF5215) starts in pieces of a few
/// spans each bounded by their hull, not one nearest point per span.
fn thin_breaks(knots: &[f64], breaks: &[f64]) -> Vec<f64> {
    let count = |a: f64, b: f64| {
        knots
            .partition_point(|&k| k < b)
            .saturating_sub(knots.partition_point(|&k| k <= a))
    };
    let mut out = Vec::new();
    let mut last = f64::NEG_INFINITY;
    for (i, &b) in breaks.iter().enumerate() {
        let next = breaks.get(i + 1).copied().unwrap_or(f64::INFINITY);
        if count(last, next) > HULL_SPANS {
            out.push(b);
            last = b;
        }
    }
    out
}

/// `c`'s point and first two derivatives enclosed over `[lo, hi]`: where a polynomial NURBS
/// curve has knots inside, the second derivative is the hull of its second hodograph over
/// those spans ([`nurbs::second_over_run`]; it may jump at a knot where the curve is C1, and
/// the chord bound needs it only bounded), the point and first derivative the curve's own
/// enclosure, which holds both sides' values at a knot. `None` where a knot lies inside and
/// no hull is had (a rational curve, or a knot where the first derivative breaks): a piece
/// across it is cut.
fn jet2_over(c: &Curve, lo: f64, hi: f64) -> Option<(Point3<Ivl>, Vec3<Ivl>, Vec3<Ivl>)> {
    let i = Ivl::new(lo, hi);
    if let Some(d2) = nurbs::second_over_run(c, lo, hi) {
        let j = c.jet_over::<Ivl, 1>(i, Approach::Above);
        return Some((j.point, j.d[0], d2));
    }
    if let Curve::Nurbs(n) = c {
        let ks = n.knots();
        let next = ks.partition_point(|&k| k <= lo);
        if ks.get(next).is_some_and(|&k| k < hi) {
            return None;
        }
    }
    let j = c.jet_over::<Ivl, 2>(i, Approach::Above);
    Some((j.point, j.d[0], j.d[1]))
}

/// A certified upper bound on the one-sided gap of `a` over `[lo, hi]` from `b` over
/// `b_range` where they are the same curve and the ranges overlap ([`curve_curve_gap`]):
/// every point of `a` over the overlap is a point of `b`, and every point over an overhang
/// `[lo, b_lo]` (or `[b_hi, hi]`) lies in [`Curve::enclose_over`]'s box of that overhang,
/// which also holds `b`'s end point there, so it is within the box's diagonal (rounded up)
/// of `b`. `None` for different curves, ranges that do not overlap, or a box that is not
/// finite.
fn same_curve_overhang(
    a: &Curve,
    (lo, hi): (f64, f64),
    b: &Curve,
    (b_lo, b_hi): (f64, f64),
) -> Option<f64> {
    if a != b || hi < b_lo || b_hi < lo {
        return None;
    }
    let diagonal = |s: f64, t: f64| -> Option<f64> {
        if s >= t {
            return Some(0.0);
        }
        let e = a.enclose_over(s, t);
        let side = |i: Ivl| Ivl::from(i.hi) - Ivl::from(i.lo);
        let (x, y, z) = (side(e.x), side(e.y), side(e.z));
        let r = (x * x + y * y + z * z).sqrt();
        // The square root rounds to nearest: one step up keeps the bound.
        r.is_finite().then(|| round_up(r.hi))
    };
    Some(diagonal(lo, b_lo)?.max(diagonal(b_hi, hi)?))
}

/// A certified upper bound on the one-sided gap of `a` over `[lo, hi]` from `b` over
/// `b_range`, read off the control points where both are NURBS curves of one net shape: one
/// degree, and one knot vector and one set of weights (both polynomial, or both rational
/// with the same positive weights), either as they stand or with `b` run backwards (its knots
/// reflected about its domain, its weights and points reversed). At each parameter both
/// points are then the same convex combination (the basis functions, weighted alike, are not
/// negative and sum to one) of corresponding control points, so the farthest such pair
/// bounds `|a(t) - b(t')|` with `t'` the corresponding parameter. Forwards `t' = t`, so
/// `[lo, hi]` must lie within `b_range`; backwards `t'` is `t` reflected, so `b_range` must
/// hold `b`'s whole domain. `None` for any other pair.
fn shared_net_bound(
    a: &Curve,
    (lo, hi): (f64, f64),
    b: &Curve,
    b_range: (f64, f64),
) -> Option<f64> {
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (a, b) else {
        return None;
    };
    if a.degree() != b.degree() || a.points().len() != b.points().len() {
        return None;
    }
    let forwards =
        a.knots() == b.knots() && a.weights() == b.weights() && b_range.0 <= lo && hi <= b_range.1;
    let d = b.domain();
    let ends = d.min() + d.max();
    let backwards = a
        .knots()
        .iter()
        .zip(b.knots().iter().rev())
        .all(|(x, y)| *x == ends - *y)
        && match (a.weights(), b.weights()) {
            (None, None) => true,
            (Some(x), Some(y)) => x.iter().eq(y.iter().rev()),
            _ => false,
        }
        && b_range.0 <= d.min()
        && d.max() <= b_range.1;
    let n = b.points().len();
    let farthest = |reversed: bool| {
        let mut upper = 0.0_f64;
        for (i, p) in a.points().iter().enumerate() {
            let q = b.points().get(if reversed { n - 1 - i } else { i })?;
            let d = |k: usize| Some(Ivl::from(*p.get(k)?) - Ivl::from(*q.get(k)?));
            let (x, y, z) = (d(0)?, d(1)?, d(2)?);
            let r = (x * x + y * y + z * z).sqrt();
            if !r.is_finite() {
                return None;
            }
            // The square root rounds to nearest: one step up keeps the bound.
            upper = upper.max(round_up(r.hi));
        }
        Some(upper)
    };
    let f = if forwards { farthest(false) } else { None };
    let r = if backwards { farthest(true) } else { None };
    match (f, r) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (x, y) => x.or(y),
    }
}

/// [`shared_net_bound`] for two polynomial NURBS curves of one degree, each over a piece
/// that starts and ends at its domain's ends or at a knot of multiplicity at least the
/// degree (an edge's fit and a fit of the same edge split in two, PF2391). Each piece is a
/// curve of its own: a run of its control points on its knots between the ends, padded,
/// carried to `[0, 1]` exactly (refused where a knot does not map exactly). Where one
/// piece's knots are the other's or the other's with knots inserted, either way round (`b`
/// run backwards: its knots reflected, its points reversed), the coarser net is refined to
/// the finer's by Boehm's insertion carried in intervals: the same curve on the same knots,
/// so as there the farthest corresponding pair of points bounds the gap. A curve stored
/// rational with one weight throughout is polynomial. `None` for any other pair.
fn refined_net_bound(
    a: &Curve,
    (lo, hi): (f64, f64),
    b: &Curve,
    b_range: (f64, f64),
) -> Option<f64> {
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (a, b) else {
        return None;
    };
    let p = a.degree();
    if p != b.degree() {
        return None;
    }
    let (ka, na) = piece(a, (lo, hi))?;
    let (kb, nb) = piece(b, b_range)?;
    let forwards = refined_farthest(p, &ka, &na, &kb, &nb);
    let flipped = kb
        .iter()
        .rev()
        .map(|&u| exact_sub(1.0, u))
        .collect::<Option<Vec<f64>>>();
    let backwards = flipped.and_then(|k| {
        let reversed: Vec<[Ivl; 3]> = nb.iter().rev().copied().collect();
        refined_farthest(p, &ka, &na, &k, &reversed)
    });
    match (forwards, backwards) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (x, y) => x.or(y),
    }
}

/// The piece of a polynomial NURBS curve over `(lo, hi)` as a curve of its own on `[0, 1]`
/// ([`refined_net_bound`]): its knots and the net it is evaluated from (a rational curve's
/// stored `w P` over its one weight, each point enclosed). `None` where an end is neither a
/// domain end nor a knot of multiplicity at least the degree, the weights differ, or a knot
/// does not map to `[0, 1]` exactly.
fn piece(c: &NurbsCurve<3>, (lo, hi): (f64, f64)) -> Option<(Vec<f64>, Vec<[Ivl; 3]>)> {
    let p = c.degree();
    let k = c.knots();
    let (pts, w) = match (c.weighted_points(), c.weights()) {
        (Some(wp), Some(w)) => {
            let first = *w.first()?;
            if !(first > 0.0 && w.iter().all(|&x| x == first)) {
                return None;
            }
            (wp, Ivl::from(first))
        }
        _ => (c.points(), Ivl::from(1.0)),
    };
    // `lo`'s last copy and `hi`'s first, each at least `p` copies (the domain's ends have
    // `p + 1`): the piece's points run from `last - p` to `first - 1`.
    let last = k.iter().rposition(|&u| u == lo)?;
    let first = k.iter().position(|&u| u == hi)?;
    let copies = |u: f64| k.iter().filter(|&&x| x == u).count();
    if lo >= hi || copies(lo) < p || copies(hi) < p || last < p || first <= last - p {
        return None;
    }
    let span = exact_sub(hi, lo)?;
    let map = |u: f64| exact_div(exact_sub(u, lo)?, span);
    let inner = k.get(last + 1..first)?;
    let mut knots = vec![0.0; p + 1];
    for &u in inner {
        knots.push(map(u)?);
    }
    knots.extend(std::iter::repeat_n(1.0, p + 1));
    let net: Vec<[Ivl; 3]> = pts
        .get(last - p..first)?
        .iter()
        .map(|q| q.map(|x| Ivl::from(x) / w))
        .collect();
    (net.len() + p + 1 == knots.len()).then_some((knots, net))
}

/// A certified upper bound on the one-sided gap of `a` over `[lo, hi]` from `b` over
/// `b_range`, read off their Bezier segments, where both are polynomial NURBS curves (or
/// stored rational with one weight throughout). Each curve's net over its range is split into
/// one Bezier segment per span by Boehm's insertion carried in intervals ([`segments`]), the
/// lower degree's segments raised to the higher ([`elevated`]), and a run of `a`'s segments is
/// set against a run of as many of `b`'s, in order (or `b` run backwards: its segments and
/// their points reversed). Mapping each span of `a` affinely onto the span of `b` it is set
/// against, both points at a local parameter are the same Bernstein combination of their
/// segments' points, so the farthest corresponding pair bounds `|a(t) - b(t')|`, wherever the
/// spans' knots lie: unlike [`shared_net_bound`] the knots need not agree exactly, and unlike
/// [`refined_net_bound`] a range may end anywhere (a piece cut at a vertex's foot). Where the
/// counts differ by the spans at one end (a cut a rounding step from a knot leaves a sliver
/// span): `b`'s extra segments are left out (the gap is one-sided), and each extra segment
/// of `a` lies in its points' hull, so it is within the farthest of those points from the end
/// point of `b` beside it, a point of `b`. The least bound over these pairings; `None` where
/// no pairing is read (other curve kinds, unequal weights, an unclamped curve).
fn segment_bound(a: &Curve, (lo, hi): (f64, f64), b: &Curve, b_range: (f64, f64)) -> Option<f64> {
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (a, b) else {
        return None;
    };
    let q = a.degree().max(b.degree());
    let sa = segments(a, (lo, hi), q)?;
    let forwards = segments(b, b_range, q)?;
    let backwards: Vec<Vec<[Ivl; 3]>> = forwards
        .iter()
        .rev()
        .map(|s| s.iter().rev().copied().collect())
        .collect();
    let mut best: Option<f64> = None;
    for sb in [&forwards, &backwards] {
        let (na, nb) = (sa.len(), sb.len());
        let shifts: &[usize] = if na == nb { &[0] } else { &[0, 1] };
        for &at_end in shifts {
            let bound = if na <= nb {
                // `a` against `nb - na` of `b`'s segments left out at the start or the end
                let skip = if at_end == 1 { 0 } else { nb - na };
                farthest_pair(
                    sa.iter()
                        .zip(sb.get(skip..)?)
                        .flat_map(|(x, y)| x.iter().copied().zip(y.iter().copied())),
                )
            } else {
                // `a`'s extra segments at the start (beside `b`'s first point) or the end
                // (beside its last)
                let extra = na - nb;
                let (paired, rest, beside) = if at_end == 1 {
                    (sa.get(..nb)?, sa.get(nb..)?, *sb.last()?.last()?)
                } else {
                    (sa.get(extra..)?, sa.get(..extra)?, *sb.first()?.first()?)
                };
                let pairs = paired
                    .iter()
                    .zip(sb.iter())
                    .flat_map(|(x, y)| x.iter().copied().zip(y.iter().copied()));
                let hull = rest
                    .iter()
                    .flat_map(|x| x.iter().copied().map(move |p| (p, beside)));
                farthest_pair(pairs.chain(hull))
            };
            if let Some(u) = bound {
                best = Some(best.map_or(u, |x: f64| x.min(u)));
            }
        }
    }
    best
}

/// [`segment_bound`] for a line against a polynomial NURBS curve (or one stored rational with
/// one weight throughout): a straight edge of one sheet and the same edge fitted on its
/// neighbour (a box's wall against a form patch's straight rim, PF5265). The line over its
/// range is one degree-1 Bezier segment; cut where the curve's spans end, mapped affinely
/// from the curve's range onto the line's (forwards or backwards), each piece is raised to
/// the curve's degree and set against the curve's segment of that span, so the farthest
/// corresponding pair bounds the gap either way, as [`segment_bound`]'s pairing does. The cut
/// points are any parameters of the line (each piece is an exact piece of it, enclosed), so
/// the bound is certified for any cut; it is tight where the curve runs along the line at
/// the line's own pace. The lesser bound of the two directions; `None` where neither curve
/// is a line or the other's segments are not read ([`segments`]).
fn line_segment_bound(
    a: &Curve,
    a_range: (f64, f64),
    b: &Curve,
    b_range: (f64, f64),
) -> Option<f64> {
    let (line, (s0, s1), curve, (lo, hi)) = match (a, b) {
        (Curve::Line(_), Curve::Nurbs(c)) => (a, a_range, c, b_range),
        (Curve::Nurbs(c), Curve::Line(_)) => (b, b_range, c, a_range),
        _ => return None,
    };
    let q = curve.degree();
    let net = segments(curve, (lo, hi), q)?;
    // the parameters where the curve's segments meet, as fractions of its range
    let mut cuts = vec![0.0];
    cuts.extend(
        curve
            .knots()
            .iter()
            .copied()
            .filter(|&k| lo < k && k < hi)
            .scan(lo, |last, k| {
                let new = k > *last;
                *last = k;
                Some(new.then_some((k - lo) / (hi - lo)))
            })
            .flatten(),
    );
    cuts.push(1.0);
    if cuts.len() != net.len() + 1 {
        return None;
    }
    let mut best: Option<f64> = None;
    for backwards in [false, true] {
        let ends: Vec<[Ivl; 3]> = cuts
            .iter()
            .map(|&f| {
                let s = if backwards {
                    s1 - f * (s1 - s0)
                } else {
                    s0 + f * (s1 - s0)
                };
                ivl3(line.point_over(Ivl::from(s)))
            })
            .collect();
        let pieces: Option<Vec<Vec<[Ivl; 3]>>> = ends
            .windows(2)
            .map(|w| elevated(1, q, w.to_vec()))
            .collect();
        let bound = farthest_pair(
            net.iter()
                .zip(pieces?.iter())
                .flat_map(|(x, y)| x.iter().copied().zip(y.iter().copied())),
        );
        if let Some(u) = bound {
            best = Some(best.map_or(u, |x: f64| x.min(u)));
        }
    }
    best
}

/// The farthest of the pairs of enclosed points, rounded up; `None` where a distance is not
/// finite.
fn farthest_pair(pairs: impl Iterator<Item = ([Ivl; 3], [Ivl; 3])>) -> Option<f64> {
    let mut upper = 0.0_f64;
    for ([qx, qy, qz], [rx, ry, rz]) in pairs {
        let (x, y, z) = (qx - rx, qy - ry, qz - rz);
        let len = (x * x + y * y + z * z).sqrt();
        if !len.is_finite() {
            return None;
        }
        // The square root rounds to nearest: one step up keeps the bound.
        upper = upper.max(round_up(len.hi));
    }
    Some(upper)
}

/// The Bezier segments of a polynomial NURBS curve (or one stored rational with one weight
/// throughout) over `(lo, hi)`, in order, each raised to degree `to` ([`segment_bound`]):
/// each span of positive length within the range, cut at the range's ends, as its Bezier
/// net, blossomed from the span's own `p + 1` points in intervals ([`blossoms`]). `None`
/// where the knots are not clamped, the range runs past the domain, a weight differs, or
/// `to` is below the degree.
///
/// Each span costs its own `p + 1` points (row PF2747): Boehm's insertion of every inner
/// knot copied the whole net and knot vector at each insertion, `O(n^2)` in the spans, and a
/// traced branch of 28 916 knots took 121 ms a bound.
fn segments(c: &NurbsCurve<3>, (lo, hi): (f64, f64), to: usize) -> Option<Vec<Vec<[Ivl; 3]>>> {
    let p = c.degree();
    let (pts, w) = match (c.weighted_points(), c.weights()) {
        (Some(wp), Some(w)) => {
            let first = *w.first()?;
            if !(first > 0.0 && w.iter().all(|&x| x == first)) {
                return None;
            }
            (wp, Ivl::from(first))
        }
        _ => (c.points(), Ivl::from(1.0)),
    };
    let knots = c.knots();
    let n = pts.len();
    let (first, last) = (*knots.get(p)?, *knots.get(n)?);
    // clamped ends: each span's Bezier net then depends on its own `p + 1` points and `2 p`
    // knots alone
    if knots.get(..=p)?.iter().any(|&u| u != first) || knots.get(n..)?.iter().any(|&u| u != last) {
        return None;
    }
    // the range's spans, the range's ends (a piece cut at a vertex's foot, which need not be a
    // knot) made span ends: the spans of positive length within it cover it end to end
    // exactly where both ends lie in the domain and `lo < hi`
    if !(first <= lo && lo < hi && hi <= last) {
        return None;
    }
    let mut out = Vec::new();
    // the span holding `lo`: knots[i] <= lo < knots[i + 1], p <= i < n
    let mut i = p + knots
        .get(p..n)?
        .partition_point(|&u| u <= lo)
        .checked_sub(1)?;
    let mut k0 = lo;
    while k0 < hi {
        let k1 = knots.get(i + 1)?.min(hi);
        if k1 > k0 {
            let net = pts.get(i - p..=i)?;
            let bezier = blossoms(p, knots, net, i, k0, k1, w)?;
            out.push(elevated(p, to, bezier)?);
            k0 = k1;
        }
        i += 1;
    }
    Some(out)
}

/// The Bezier points of span `i` over `[k0, k1]` (within the span) of a degree-`p` B-spline
/// with these `knots`, `net` its points `i - p ..= i` (each over the weight `w`): point `j` is
/// the blossom at `k0` taken `p - j` times and `k1` taken `j` times, by de Boor's corner cutting
/// in intervals (Boehm's insertion of `k0` and `k1` up to the degree, done on the span's own
/// points): each new point a convex combination of enclosed points, so it encloses the exact
/// one. Against Boehm's insertion over the whole net the enclosures are narrower in total
/// (about 0.6 times the summed width over random curves, review gh-review-1), not point by
/// point: about a quarter of the coordinates come out wider, up to 22 times.
fn blossoms(
    p: usize,
    knots: &[f64],
    net: &[[f64; 3]],
    i: usize,
    k0: f64,
    k1: f64,
    w: Ivl,
) -> Option<Vec<[Ivl; 3]>> {
    let mut left: Vec<_> = net.iter().map(|q| q.map(|x| Ivl::from(x) / w)).collect();
    let mut out = left.clone();
    // At level r, entry m combines the previous entries m and m + 1. Read
    // left to right so both still hold their values from level r - 1.
    let level = |d: &mut [[Ivl; 3]], r: usize, u: f64| -> Option<()> {
        let u = Ivl::from(u);
        for m in 0..=p - r {
            let g = i - p + r + m;
            let (ug, ugp) = (*knots.get(g)?, *knots.get(g + p + 1 - r)?);
            if ugp <= ug {
                return None;
            }
            let span = Ivl::from(ugp) - Ivl::from(ug);
            let alpha = (u - Ivl::from(ug)) / span;
            let beta = (Ivl::from(ugp) - u) / span;
            let ([ix, iy, iz], [mx, my, mz]) = (*d.get(m + 1)?, *d.get(m)?);
            *d.get_mut(m)? = [
                alpha * ix + beta * mx,
                alpha * iy + beta * my,
                alpha * iz + beta * mz,
            ];
        }
        Some(())
    };
    // Share the levels at k0. After r of them the first j + 1 entries are
    // live. Finish j at k1, keeping the points to its right untouched.
    for r in 0..p {
        let j = p - r;
        for k in r + 1..=p {
            level(&mut out, k, k1)?;
        }
        *out.get_mut(j)? = *out.first()?;
        level(&mut left, r + 1, k0)?;
        out.get_mut(..j)?.copy_from_slice(left.get(..j)?);
    }
    Some(out)
}

/// A Bezier net of degree `from` raised to degree `to` (at least `from`), a degree at a
/// time: `Q_i = i/(n+1) P_(i-1) + (1 - i/(n+1)) P_i` in intervals, so each new point encloses
/// the exact convex combination and the curve is unchanged.
fn elevated(from: usize, to: usize, mut net: Vec<[Ivl; 3]>) -> Option<Vec<[Ivl; 3]>> {
    if from > to || net.len() != from + 1 {
        return None;
    }
    for n in from..to {
        let m = Ivl::from((n + 1) as f64);
        let mut up = Vec::with_capacity(n + 2);
        up.push(*net.first()?);
        for i in 1..=n {
            let a = Ivl::from(i as f64) / m;
            let b = Ivl::from((n + 1 - i) as f64) / m;
            let ([qx, qy, qz], [rx, ry, rz]) = (*net.get(i - 1)?, *net.get(i)?);
            up.push([a * qx + b * rx, a * qy + b * ry, a * qz + b * rz]);
        }
        up.push(*net.last()?);
        net = up;
    }
    Some(net)
}

/// `a - b` where floating point gives it exactly (its two-sum error is zero), else `None`.
fn exact_sub(a: f64, b: f64) -> Option<f64> {
    let (d, err) = scx_num::eft::two_sum(a, -b);
    (d.is_finite() && err == 0.0).then_some(d)
}

/// `a / b` where floating point gives it exactly (the fused residual `q b - a` is zero),
/// else `None`.
fn exact_div(a: f64, b: f64) -> Option<f64> {
    let q = a / b;
    (q.is_finite() && scx_num::eft::fma(q, b, -a) == 0.0).then_some(q)
}

/// The farthest corresponding pair of two nets of degree `p` once the coarser is refined
/// to the finer's knots ([`refined_net_bound`]), rounded up; `None` when neither knot
/// vector holds the other.
fn refined_farthest(
    p: usize,
    ka: &[f64],
    na: &[[Ivl; 3]],
    kb: &[f64],
    nb: &[[Ivl; 3]],
) -> Option<f64> {
    let (coarse, fine) = if ka.len() < kb.len() {
        ((ka, na), (kb, nb))
    } else {
        ((kb, nb), (ka, na))
    };
    let extra = inserted(coarse.0, fine.0)?;
    let mut knots = coarse.0.to_vec();
    let mut pts = coarse.1.to_vec();
    for u in extra {
        (knots, pts) = boehm(p, &knots, &pts, u)?;
    }
    if knots.as_slice() != fine.0 || pts.len() != fine.1.len() {
        return None;
    }
    let mut upper = 0.0_f64;
    for (q, r) in pts.iter().zip(fine.1) {
        let ([qx, qy, qz], [rx, ry, rz]) = (*q, *r);
        let (x, y, z) = (qx - rx, qy - ry, qz - rz);
        let len = (x * x + y * y + z * z).sqrt();
        if !len.is_finite() {
            return None;
        }
        // The square root rounds to nearest: one step up keeps the bound.
        upper = upper.max(round_up(len.hi));
    }
    Some(upper)
}

/// The knots of `fine` not matched in `coarse` (both sorted, multiplicity counted), when
/// every knot of `coarse` is matched; `None` otherwise.
fn inserted(coarse: &[f64], fine: &[f64]) -> Option<Vec<f64>> {
    let mut extra = Vec::new();
    let mut c = coarse.iter().peekable();
    for &u in fine {
        if c.peek().is_some_and(|&&k| k == u) {
            c.next();
        } else {
            extra.push(u);
        }
    }
    c.next().is_none().then_some(extra)
}

/// Boehm's insertion of `u` once into the degree-`p` net `pts` on `knots`, carried in
/// intervals: each new point encloses the exact convex combination. `None` where `u` is not
/// strictly inside the domain or a span has no length.
fn boehm(p: usize, knots: &[f64], pts: &[[Ivl; 3]], u: f64) -> Option<(Vec<f64>, Vec<[Ivl; 3]>)> {
    let n = pts.len();
    let (first, last) = (*knots.get(p)?, *knots.get(n)?);
    if !(first < u && u < last) {
        return None;
    }
    // the span: knots[k] <= u < knots[k + 1], p <= k < n
    let k = (p..n)
        .rev()
        .find(|&k| knots.get(k).is_some_and(|&x| x <= u))?;
    let mut out = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let q = if i + p <= k {
            *pts.get(i)?
        } else if i > k {
            *pts.get(i - 1)?
        } else {
            let (ui, uip) = (*knots.get(i)?, *knots.get(i + p)?);
            if uip <= ui {
                return None;
            }
            let alpha = (Ivl::from(u) - Ivl::from(ui)) / (Ivl::from(uip) - Ivl::from(ui));
            let beta = (Ivl::from(uip) - Ivl::from(u)) / (Ivl::from(uip) - Ivl::from(ui));
            let (pi, pm) = (pts.get(i)?, pts.get(i - 1)?);
            let ([ix, iy, iz], [mx, my, mz]) = (*pi, *pm);
            [
                alpha * ix + beta * mx,
                alpha * iy + beta * my,
                alpha * iz + beta * mz,
            ]
        };
        out.push(q);
    }
    let mut kn = knots.to_vec();
    kn.insert(k + 1, u);
    Some((kn, out))
}

/// The largest acute angle between the unit normals of two NURBS sides along `curve` over
/// `over` (radians, in `[0, π / 2]`), each read at the side's nearest point to `C(t)` near
/// the correspondence the stations' certified feet join (see [`seam`]), to `aim`; one budget
/// unit per point evaluated and the nearest point searches' own. A bracket is a proof: where
/// a fact does not close, the search cuts finer or runs out.
///
/// # Errors
///
/// [`GapError::Undecided`] with the bracket reached when the budget runs out, `stop` is set,
/// floating point cannot cut finer or a nearest point search fails; [`GapError::NotFinite`]
/// for an infinite range; [`GapError::BadAim`].
pub fn seam_angle(
    curve: &Curve,
    over: &Extent1d,
    sides: [&NurbsSurface<3>; 2],
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    let aim = aim.check()?;
    let (lo, hi) = range(over)?;
    let field = seam::Seam::new(curve, sides, aim.fine());
    distance(search(
        &field,
        &cuts_of(lo, hi, &knots3(curve)),
        aim,
        budget,
        stop,
    ))
}

/// Whether the proof in [`seam_angle`] establishes that the largest acute
/// angle is at most `limit` radians. A negative answer does not certify a
/// crease. Use [`seam_angle`] when a witness to exceeding the limit matters.
///
/// # Errors
///
/// As [`seam_angle`] with [`Aim::Against`], including cancellation and
/// exhaustion. An inconclusive initial point bound gives `Ok(false)`.
pub fn seam_proved_within(
    curve: &Curve,
    over: &Extent1d,
    sides: [&NurbsSurface<3>; 2],
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GapError> {
    let aim = Aim::Against(limit).check()?;
    let (lo, hi) = range(over)?;
    let field = seam::Seam::new(curve, sides, aim.fine());
    let cuts = cuts_of(lo, hi, &knots3(curve));
    let mut search = Search::start(&field, &[cuts], None, budget, stop)?;
    // A station is evaluated once and the bracket's upper end is never under the largest of
    // the stations' ([`Search::run`]), whichever station holds it: once that is past the
    // limit no cut can end the search with the angle proved within it.
    // perf: a nearly collapsed end of a blend otherwise keeps the search cutting for a
    // counterexample that the caller never uses.
    if search.upper_pts > limit {
        return Ok(false);
    }
    Ok(search.run(aim, budget, stop)?.0.exceeds(limit) == Some(false))
}

pub use sheet::{CellPlace, Region, SheetGap, WholeCell, sheet_surface_gap};

pub use sampled::{
    CurveGapSamples, EDGE_FACE_SAMPLES, TOL_GAP_GAIN, edge_face_sample_params,
    knot_span_sample_params, sampled_curve_curve_gap, sampled_curve_surface_gap,
};

mod chart;
mod compose;
mod cubic;
mod nurbs;
mod sampled;
mod seam;
mod sheet;
mod whole_turn;

pub use whole_turn::{conic_off_wall, wave_gap};

#[cfg(test)]
mod tests;
