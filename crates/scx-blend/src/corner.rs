// Written for solidcorex. Apache-2.0.
//! Corners (row `BL9`; research 80 §5.6, R11-R17): [`classify`] routes every planned corner
//! to the builder that takes it, [`setbacks`] gives the setback distances along each round
//! at a corner in closed form, and the corner solves (crate-private) trim the rounds at a
//! mitre or a ball and give the ribs and faces they meet on.
//!
//! **Routes.** [`classify`] is total: an exhaustive match on the plan's [`CornerKind`], with
//! no arm that refuses. A corner is [`CornerRoute::Built`] where this row builds it: an end
//! cut by one end face at a vertex of three edges, a plain join, a turn of two equal plane
//! rounds meeting on one sharp edge (a mitre: the two cylinders meet on their bisector plane,
//! in one ellipse), and three equal plane rounds of one convexity meeting at a vertex of
//! three edges (a ball: the sphere of the same radius about the point the three axes meet,
//! the zero-setback case; or, where two equal rounds `r` meet a larger round `R >= 2 r`
//! square to both, a suitcase corner: the torus the small ball sweeps about the large round's
//! axis, row `BL13`; or four or more equal plane rounds of one convexity at a vertex of no
//! other edge whose supports one ball touches, row `BL29b`, the shrunk solid's corner a
//! point, where without one ball the corner splits and goes to the setback vertex blend
//! (`BL29c`); or three equal rounds beside faces of which one or more is a cylinder, a cone or
//! a sphere, on the ball that touches all three, row `PF898`), and a corner where rounds of both convexities meet, built in two
//! passes, the concave rounds first and the convex ones on that body (row `BL11`: each
//! pass's corners are of one convexity, and the convex round ends on the fillet's tangent
//! line, an end or a smooth end the passes build in closed form). A corner the vertex blend
//! fills (row `BL14d`) is [`CornerRoute::ViaSetback`], with why it cannot take a closed form
//! ([`SetbackWhy`]). A corner another row builds without a setback is
//! [`CornerRoute::Unsupported`] with that row (`BL10`: ends that run out, and smooth ends
//! other than the plane round along a line, whose plane cap is built here; `BL12`: a cliff
//! other than two concave rounds run on onto plane cliffs meeting on a
//! line in their shared support, which is built here;
//! `BL22b`: a chord's or a chamfer's corner off the closed forms `BL15` and `BL22` build,
//! the mitre of two, the facet and the apex of three or more). A corner where a
//! round sized by a law or a chord width ([`SetbackWhy::SizeNotRadius`]) or a Smooth or Conic
//! round ([`SetbackWhy::Section`]) meets is the vertex blend's: a law's rail tilts by its
//! slope and its surface is the net's, so no sphere or bisector plane meets it tangentially
//! (research 80 `BL17c`). Blends of both convexities whose rails cross across a cusp before
//! the corner are [`CornerRoute::RailsCross`], refused by that cause.
//!
//! **Setbacks.** For a corner of plane rounds on line edges, each round's rail lies
//! `r cot(φ/2)` into each face (`φ` the wedge the round sits in). On a face between round `i`
//! and edge `j` (a round or a sharp edge, whose rail is zero) at angle `θ`, the least
//! distance along `i` at which `i`'s section clears `j`'s rail is
//! `(rail_j + rail_i cos θ) / sin θ`; the default is `max(1.5 r, least + r/4)`, the
//! distances measured on the app's three-edge corners (research 80, `BL21`). An asked
//! [`SetBack`] overrides the default and is refused below the least, and past the edge's
//! room: its length less the far end's claim (the setback asked there, else the far corner's
//! own least, where its rails cut the round) and a margin of a thousand edge tolerances.
//!
//! Any size the trace takes has rails at the wedge (`BL17c`): a ball's `r cot(φ/2)` (any
//! section of radius `r`), a chord width's `w / 2 sin(φ/2)`, a chamfer's own setbacks per
//! face. A linear law's rail is a straight line `ρ(x) = α + β x` in each face, and the rails
//! of `i` and `j` meet where `x (sin θ - β_i cos θ - β_j cos θ - β_i β_j sin θ) =
//! α_j + α_i cos θ + β_j α_i sin θ`, closed form; rails that run apart never clear
//! ([`SetbackError::NeverClears`]), and a law that is not linear has no straight rail
//! ([`SetbackError::LawNotLinear`]). The default's `r` is the round's radius at the vertex.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub(crate) mod curved;
pub(crate) mod quadric_ball;
pub(crate) mod saddle;
mod support_ball;
mod swept;

use core::f64::consts::FRAC_PI_2;
use core::fmt;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, ShellId, VertexId};
use scx_curve::{Circle, Curve, Curve2, Ellipse, Line, Line2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_ssi::SsiError;
use scx_surface::blend::{ExactRound, Measure, NetFit, Section};
use scx_surface::{Aim, PcurveError, Plane, Sphere, Surface, curve_surface_gap, pcurve_of};

pub use swept::SweptRefusal;
pub(crate) use swept::out_of_reach;
pub(crate) use swept::swept_turn;

use crate::mixed::MixedError;
use crate::retried::Retried;
use crate::rib_march::Miss;
use crate::size::{Chamfer, Size, SizeError};
use crate::{
    Bend, BlendAsk, BlendFace, Corner, CornerKind, EndKind, FaceEnd, FaceRail, JoinKind, Overflow,
    Plan, Rib,
};
use crate::{PlanError, Run, TraceEnd, TraceError};

/// How a turn of two rounds is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TurnKind {
    /// The two rounds meet on their bisector plane; two chords or chamfers, on the line their
    /// planes meet in (row `BL15`).
    Mitre,
    /// The two rounds end apart, each on its own free cap square to its edge, the caps
    /// meeting on the one edge their supports share at the vertex: an opening in their
    /// shared floor starts at the vertex (row `BL38b`, the pin's separate ends).
    Apart,
    /// Two equal rounds end on their sections through the sharp side edge, and the corner
    /// is the end section revolved about that edge: a horn torus G1 to both rounds and to
    /// their shared face (row `PT8b`, the pin's Swept turn; [`TurnChoice`]).
    Swept,
}

impl fmt::Display for TurnKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Mitre => "a mitre turn",
            Self::Apart => "a turn of rounds ending apart",
            Self::Swept => "a swept turn",
        })
    }
}

/// How a turn of two rounds is asked to be built (the pin's `TurnChoice`, row `PT8b`).
///
/// The default is [`TurnChoice::Auto`] (row `PF505`), the rolling ball's corner: where the
/// side edge and the rounds differ in convexity (a convex top's rounds across an L prism's
/// concave upright edge, a boss base's concave rounds about its convex upright edge) the ball
/// swings round the edge and the corner is the swept turn's horn torus, which the mitre on
/// the bisector plane misses (gouging past the ball, or filling short of it). Where they
/// agree no ball passes the edge and the mitre is the corner. The pin's default is the
/// mitre everywhere.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum TurnChoice {
    /// The mitre, or whatever closed form or fill the turn routes to without the choice.
    Mitre,
    /// The swept turn ([`TurnKind::Swept`]); a turn it does not build is refused by why
    /// ([`SweptRefusal`]).
    Swept,
    /// The swept turn where it is built, else as [`TurnChoice::Mitre`] (the default). A turn
    /// with a setback asked at its vertex, along a round or its sharp edge, takes the setback
    /// fill where that setback can be honoured (its hole is laid out: the setback within its
    /// least and its room, the sharp edge long enough), as the mitre does with it; where it
    /// cannot, the turn is as without the setback, swept where that is built, and the setback
    /// is named ([`NotHonoured::SetbackAtSweptTurn`](scx_brep::op::NotHonoured)), not refused
    /// (row `PF3149`).
    #[default]
    Auto,
    /// Every turn [`TurnChoice::Mitre`]; only where that blend is refused (a size too large
    /// included) is it built again on the untouched body with [`TurnChoice::Auto`]'s turns
    /// (the pin's `Turn::MitreFirst`, #27140, row `PF2086`; [`crate::blend_with`]). That second
    /// run is the pin's own retry, recorded owing
    /// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry). Where both are refused the refusal is
    /// the mitre's, or of two [`InsertError::TooLarge`](crate::InsertError::TooLarge) the one
    /// whose `fits` is larger. Blends that are not all rounds are mitred. A corner reading this
    /// choice reads it as the mitre, but for the setback corner style, which takes the turn as
    /// under [`TurnChoice::Auto`] (row `PF5594`).
    MitreFirst,
}

impl TurnChoice {
    /// The pin's tie order between choices of one group (`resolve_turn_choice`,
    /// `EdgeEndTurns::max_turn`): `Mitre < MitreFirst < Auto < Swept`.
    const fn rank(self) -> u8 {
        match self {
            Self::Mitre => 0,
            Self::MitreFirst => 1,
            Self::Auto => 2,
            Self::Swept => 3,
        }
    }

    /// This choice with [`TurnChoice::MitreFirst`] made `to` (the pin's `mitre_first_as`).
    const fn mitre_first_as(self, to: Self) -> Self {
        match self {
            Self::MitreFirst => to,
            t => t,
        }
    }
}

/// One asked edge's turn rule when one blend re-runs edges from several earlier operations
/// together (the pin's `EdgeTurn`, `blend_with_turns`, row `PF1268`): at a turn of two rounds,
/// the corner takes the [`TurnChoice`] of whichever blended edge meeting there carries the
/// highest `group`, ties going `Mitre < Auto < Swept`. So earlier rounds keep their own
/// choice at the corners they formed, and corners formed by or meeting a later group take
/// that group's. A turn none of whose edges has a rule takes [`BlendOptions::turn`].
///
/// A rule may hold at one end of its edge only ([`EdgeTurn::vertex`], the pin's
/// `EdgeEndTurns`): where the blend first takes out the splits between two asked edges and
/// joins them into one ([`crate::own_splits`], the pin's `without_splits_with_ends`), each end of
/// the joined edge keeps the rule of the asked edge it was the end of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EdgeTurn {
    /// The asked edge.
    pub edge: EdgeId,
    /// How the turns this edge's group owns are built.
    pub turn: TurnChoice,
    /// The chronological precedence group: higher wins where two groups meet at one turn.
    pub group: u32,
    /// The end of the edge the rule holds at; `None`: both ends.
    pub vertex: Option<VertexId>,
}

impl EdgeTurn {
    /// The rule `turn` in `group` at both ends of `edge`.
    #[must_use]
    pub const fn new(edge: EdgeId, turn: TurnChoice, group: u32) -> Self {
        Self {
            edge,
            turn,
            group,
            vertex: None,
        }
    }
}

/// How three or more chords or chamfers meeting at a corner are built (rows `BL15`,
/// `BL22`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChamferCorner {
    /// Each chamfer's plane runs on until it meets the others: the corner is the polyhedron
    /// the chamfers' planes cut, each face ending on a chain of ridges with its neighbours
    /// (one apex for three, row `BL22` for any number).
    #[default]
    Mitre,
    /// The plane through the points where the chamfers' rails cross on the supports: a
    /// polygon at the corner, each chamfer ending on one straight edge of it. Four or more
    /// chamfers take it only where their crossings lie on one plane.
    Facet,
}

/// The event a corner is, as its builder names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerEvent {
    /// One chain ends.
    End(EndKind),
    /// Two faces of one chain, or two chains running on into each other.
    Join(JoinKind),
    /// Two rounds of one convexity turn at a vertex with one sharp edge.
    Turn(TurnKind),
    /// Three rounds of one convexity meet at a ball: three equal rounds on a sphere, or two
    /// equal rounds and a larger one square to both on a torus (a suitcase corner, row
    /// `BL13`); or four or more equal rounds whose supports one ball touches, on its sphere
    /// (row `BL29b`; where none does, the corner splits and the setback vertex blend fills
    /// it, row `BL29c`). The
    /// one builder reads which from the rounds' radii.
    Ball,
    /// Rounds of both convexities meet: built concave first (row `BL11`).
    Mixed,
    /// Three or more chords or chamfers meet on the plane through their rails' crossings
    /// ([`ChamferCorner::Facet`], rows `BL15`, `BL22`).
    Facet,
    /// Three or more chords or chamfers run on until their planes meet
    /// ([`ChamferCorner::Mitre`], row `BL22`).
    Apex,
    /// Rounds meet where no closed form takes them: the vertex blend's.
    Setback,
    /// A chain's round runs into a corner cylinder tighter than its ball: the flanks end on
    /// planes through the arc's ends and one patch bridges the arc (row `PF102`, the `tight`
    /// module docs).
    Bridge,
}

impl fmt::Display for CornerEvent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::End(end) => write!(f, "{end}"),
            Self::Join(join) => write!(f, "{join}"),
            Self::Turn(turn) => write!(f, "{turn}"),
            Self::Ball => f.write_str("a ball corner of equal rounds"),
            Self::Mixed => f.write_str("a meeting of a convex and a concave round"),
            Self::Facet => f.write_str("a facet corner of chords or chamfers"),
            Self::Apex => f.write_str("an apex corner of chords or chamfers"),
            Self::Setback => f.write_str("a corner no closed form takes"),
            Self::Bridge => f.write_str("a round bridged over a tighter corner cylinder"),
        }
    }
}

/// Why a corner goes to the vertex blend.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SetbackWhy {
    /// The rounds are of different sizes.
    UnequalSizes,
    /// A round is not between two planes along a line.
    NotPlanar,
    /// The vertex has more edges than the closed form takes.
    Crowded,
    /// A setback was asked at the corner ([`BlendOptions::setbacks`]).
    AskedSetback,
    /// Rounds of both convexities meet.
    MixedConvexity,
    /// The end face does not cut both rails: the round's end needs a cap.
    CapNeedsFill,
    /// A round's size is not one radius: a chord width, or a law varying along the edge
    /// (research 80 `BL17c`). Its rail tilts or its radius follows the wedge, so neither the
    /// sphere nor the mitre's bisector plane meets it tangentially.
    SizeNotRadius,
    /// A round's section is not a circle (Smooth or Conic): its surface is the net's, with
    /// no closed form for a sphere or a plane to meet (research 80 `BL17c`); or a chord or
    /// chamfer meets a round, whose ball no plane face meets tangentially (row `BL15`).
    Section,
    /// Two equal rounds `r` meet a larger round `R` square to both, but `R < 2 r`: the torus
    /// the small ball sweeps about the large round's axis would be a spindle torus, whose
    /// tube crosses the axis (row `BL13`).
    SpindleTorus,
    /// Rounds that run to zero at the vertex (an end where their faces meet tangentially, or
    /// a law's zero) leave rails on a face they share that are not proved apart there: they
    /// would need a corner between them, however narrow (row PF1255).
    RailsNotApart,
    /// A setback was asked at a vertex where its round ends rather than meets another: the
    /// blend sets back only corners of blended edges, so the setback has nothing to set back
    /// (the pin refuses it as `CornerRefused`, its argument check after #3145; a chamfer's
    /// setback there is refused as unsupported).
    AtEnd,
    /// The setback corner was asked at the vertex ([`CornerChoice::Setback`], row `PF5508`)
    /// where a closed form would take it otherwise.
    SetbackStyle,
}

impl fmt::Display for SetbackWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UnequalSizes => "the rounds are of different sizes",
            Self::NotPlanar => "a round is not between two planes along a line",
            Self::Crowded => "the vertex has more edges than the closed form takes",
            Self::AskedSetback => "a setback was asked at the corner",
            Self::MixedConvexity => "rounds of both convexities meet",
            Self::CapNeedsFill => "the end face does not cut both rails",
            Self::SizeNotRadius => "a round's size is not one radius",
            Self::Section => "a round's section is not a circle",
            Self::SpindleTorus => "the torus of the small ball would be a spindle torus",
            Self::AtEnd => "a setback was asked where its round ends, not at a corner",
            Self::RailsNotApart => "the rounds' rails at the vertex are not proved apart",
            Self::SetbackStyle => "the setback corner was asked",
        })
    }
}

/// What the vertex blend falls back on where it refuses a corner.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fallback {
    /// Round the concave edges first, then the convex ones on the result: each pass's
    /// corners are of one convexity.
    ConcaveFirst {
        /// The concave rounds, first.
        concave: Vec<EdgeId>,
        /// The convex rounds, after.
        convex: Vec<EdgeId>,
    },
}

/// Which builder takes a corner ([`classify`]).
#[derive(Debug, Clone, PartialEq)]
pub enum CornerRoute {
    /// [`blend`](crate::blend) builds it, in closed form.
    Built(CornerEvent),
    /// The vertex blend fills it (row `BL14d`), from the setbacks ([`setbacks`]).
    ViaSetback {
        /// The event.
        event: CornerEvent,
        /// Why no closed form takes it.
        why: SetbackWhy,
        /// What the fill falls back on where it refuses the corner.
        fallback: Option<Fallback>,
    },
    /// Two blends of opposite convexity that leave the vertex along one tangent, so their
    /// common face closes to a cusp there and their rails cross on it before the vertex
    /// (the tangent peg's front edge and concave arc, research 80 "`BL35j` as built"). Their
    /// corner is the pin's Mixed corner of two Coons patches, which nothing here builds
    /// with a certificate yet: refused as
    /// [`InsertError::RailsCross`](crate::InsertError::RailsCross).
    RailsCross {
        /// The two blended edges, as the plan lists them.
        edges: [EdgeId; 2],
    },
    /// Two rounds of opposite convexity and one unblended edge at the vertex: the pin's 3x2
    /// mixed corner (`fillet_corner::topology::mixed_3x2`, row `PT11e`). One round crosses
    /// the other's rail on their common face, the other runs on past it to the unblended
    /// edge's extension, and one plane face through the unblended edge closes the corner
    /// ([`crate::mixed::three_two`]).
    ThreeTwo {
        /// The two blended edges, as the plan lists them.
        edges: [EdgeId; 2],
    },
    /// Every edge at the vertex rounded, of both convexities, where the wrap of the two-pass
    /// blend (row `BL32`) cannot take the corner (row `PT67f`): the pin's concave N x N corner
    /// (`FilletCornerKind::ConcaveNByN`; `fillet_corner::topology::concave_nxn` and the
    /// default corner patch), blended in one pass with all the rounds (row `PT67g'a`).
    /// Its corner face is one tangent Coons patch (rows `PT67g'b1`, `PT67g'b2`,
    /// `crate::mixed::concave_nxn`).
    ConcaveNxN,
    /// Three blends of one convexity along lines between planes, every edge at the vertex
    /// blended, a chord or a chamfer among ball rounds, so no ball meets them all (row
    /// `PF2442`): the pin's convex N x N corner (`FilletCornerKind::ConvexNByN`, of one
    /// convexity whichever it is; `fillet_corner::topology::make_convex_nxn_corner_topology`
    /// and `create_corner_patch_default_with`'s three-sided patch), one face between the
    /// three rails' crossings ([`crate::mixed::convex_nxn`]).
    ConvexNxN,
    /// A swept turn asked ([`TurnChoice::Swept`]) where it is not built, by why (row
    /// `PT8b`): refused as [`InsertError::TurnRefused`](crate::InsertError::TurnRefused).
    TurnRefused(SweptRefusal),
    /// Another row builds it, without a setback.
    Unsupported {
        /// The event.
        event: CornerEvent,
        /// The row that builds it.
        row: &'static str,
    },
    /// The rolling ball's corner was asked ([`CornerChoice::RollingBall`]) where no rolling
    /// ball builds it (rows `PF5508`, Brett D65, D66): refused as
    /// [`FillError::RollingBall`](crate::FillError::RollingBall), naming the vertex and why.
    RollingBallRefused(crate::rolling_corner::RollingBallWhy),
    /// The setback corner was asked ([`CornerChoice::Setback`]) at a corner of rounds the
    /// setback fill does not take (row `PF5890`, Brett D85 12-19): refused as
    /// [`FillError::Setback`](crate::FillError::Setback), naming the vertex and why, never
    /// built by `Auto`'s route in its place.
    SetbackRefused(SetbackStyleWhy),
}

/// Why the setback corner ([`CornerChoice::Setback`]) is not built at a corner of two or
/// more rounds (row `PF5890`, Brett D85 12-19: an explicit corner style that cannot build
/// refuses; only [`CornerChoice::Auto`] chooses another corner). Decided from the corner as
/// planned on the body given, before any pass takes it apart (`classify`); each offers `Auto`
/// to try instead, which may build the corner another way or refuse it too.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SetbackStyleWhy {
    /// Rounds of both convexities meet: the setback fill of circle rounds bends one way only
    /// (`PlanarFillRefusal::MixedConvexity`); `Auto` builds them in two passes (row `BL11`).
    Mixed,
    /// The turn was asked explicitly ([`TurnChoice::Mitre`] or [`TurnChoice::Swept`]), which
    /// the setback corner would replace.
    ExplicitTurn,
    /// The rounds end at the vertex rather than meet ([`CornerKind::End`]).
    End,
    /// A round runs into a corner cylinder tighter than its ball ([`CornerKind::Bridge`]),
    /// bridged by one patch to the arc's other end, which no setback lays out.
    Bridge,
    /// Two rounds join where both supports bend, each across one of the two other edges, so
    /// the rounds share no support and meet on a mitre (the pin's bevel N x 2 corner, #19144;
    /// `auto_route`'s crossed cliff): no mitre was asked there, and the setback corner does
    /// not lay it out.
    CrossedCliff,
}

impl SetbackStyleWhy {
    /// The kind.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::Mixed | Self::ExplicitTurn | Self::End | Self::Bridge | Self::CrossedCliff => {
                ErrorKind::Unsupported
            }
        }
    }

    /// The stable name of the reason.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Mixed => "mixed",
            Self::ExplicitTurn => "explicit_turn",
            Self::End => "end",
            Self::Bridge => "bridge",
            Self::CrossedCliff => "crossed_cliff",
        }
    }
}

impl fmt::Display for SetbackStyleWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Mixed => {
                "rounds of both convexities meet there, which the setback fill does not bend \
                 both ways; try Auto"
            }
            Self::ExplicitTurn => {
                "the turn there was asked as a mitre or a swept turn, which the setback corner \
                 would replace; try Auto"
            }
            Self::End => "the rounds end there rather than meet; try Auto",
            Self::Bridge => {
                "a round runs into a tighter corner cylinder there, which no setback lays out; \
                 try Auto"
            }
            Self::CrossedCliff => {
                "the two rounds share no support there and meet on a mitre, which the setback \
                 corner does not lay out; try Auto"
            }
        })
    }
}

/// A setback asked along one round.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SetBack {
    /// The round's edge.
    pub edge: EdgeId,
    /// The corner it is asked at; `None` for both ends.
    pub vertex: Option<VertexId>,
    /// The distance from the vertex along the edge.
    pub distance: Length,
}

/// The choices [`blend_with`](crate::blend_with) takes besides the asks.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BlendOptions {
    /// Setbacks asked along single rounds, overriding the default at their corners. A corner
    /// with one goes to the vertex blend.
    pub setbacks: Vec<SetBack>,
    /// What a net face's spans may spend (row BL26): exact, reduce or taper, the caller's
    /// choice, with no retry. An exact round (a cylinder or a torus) has no net and is
    /// the same under every fit. A Gⁿ section asked with reduce or taper answers
    /// [`GeomError::Net`](crate::GeomError::Net) naming
    /// [`NetError::ContactNeedsExact`](scx_surface::blend::NetError::ContactNeedsExact).
    pub fit: NetFit,
    /// How three or more chords or chamfers meet at a corner (rows `BL15`, `BL22`).
    pub chamfer_corner: ChamferCorner,
    /// How a turn of two rounds is built (row `PT8b`), where no edge of the turn has a rule
    /// in [`BlendOptions::edge_turns`].
    pub turn: TurnChoice,
    /// Per-edge turn rules (row `PF1268`, the pin's `blend_with_turns`): a turn takes the rule
    /// of its edge in the highest group ([`EdgeTurn`]). Empty: every turn takes
    /// [`BlendOptions::turn`].
    pub edge_turns: Vec<EdgeTurn>,
    /// How the order-2 fill of a corner of Gⁿ rounds between planes is built (row
    /// `PF2650`): the pin's planar fill unless the caller asks otherwise.
    pub order2_fill: Order2Fill,
    /// What becomes of an asked edge that a wider round of the same request, going first,
    /// takes away whole (row `PF3045`): carried (the default) or left out.
    pub taken_whole: TakenWhole,
    /// What a lone round bigger than a face beside its edge does at that face's far edge
    /// (row `PF3892`, the pin's `EdgeOverflow`): keeps it (the default) or rolls past it.
    pub edge_overflow: EdgeOverflow,
    /// Whether a refusal as too large names its fit only where the fit is shown to build
    /// (the default) or names the kernel's estimate unbuilt, for a caller that searches the
    /// sizes itself (row `PF4351`, [`crate::fit_search`]).
    pub named_fit: NamedFit,
    /// How selected rounds close where two or more meet at a vertex (rows `PF5190`, `PF5508`,
    /// Brett 12-17, 12-18): as each corner's kind builds it today (the default), set back
    /// with one patch, or the rolling ball's. [`BlendOptions::corner_at`] overrides it per
    /// vertex.
    pub corner: CornerChoice,
    /// Per-vertex corner styles (row `PF5508`): a corner at a listed vertex takes its style
    /// there, else [`BlendOptions::corner`]. Each vertex is listed at most once: blend input
    /// with a vertex listed twice is refused before anything is built
    /// ([`crate::InsertError::CornerPick`], [`crate::CornerPickWhy::Twice`]), as is a vertex
    /// not in the body or where no blended edge ends. Every entry is a pick, taken as the
    /// user's: one of the setback's or the rolling ball's corner at a vertex with nothing to
    /// style (one blended edge ending there, or chords and chamfers alone) is refused
    /// ([`crate::CornerPickWhy::Inapplicable`], row `PF5890`, Brett D90), where
    /// [`BlendOptions::corner`] leaves it alone. An `Auto` entry is never refused so.
    pub corner_at: Vec<CornerAt>,
    /// What a convex blend does where its band reaches the foot of a wall standing on a face
    /// it rolls on (row `PF5612`, Brett D69 12-18): one setting for rounds and chamfers of
    /// every section, one value per blend call.
    pub wall_foot: WallFoot,
}

/// What a convex blend does where its band, from the edge to its contact or setback line on a
/// face it rolls on, reaches the foot of a wall standing on that face (row `PF5612`, Brett D69
/// 12-18). One setting for rounds and chamfers of every section.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum WallFoot {
    /// The blend stops on the wall carried on down through the face: the material under the
    /// wall's foot stays (the pin's rounds; new designs, and saved designs reopened).
    #[default]
    Stop,
    /// The blend's exact section is cut under the wall's foot too, the wall standing whole
    /// over it (the pin's chamfers, the owner's ruling d7 of 2026-10-30).
    CutUnder,
}

impl WallFoot {
    /// Whether this is [`WallFoot::Stop`], the default (a saved form's `skip_serializing_if`).
    #[must_use]
    pub const fn is_stop(&self) -> bool {
        matches!(self, Self::Stop)
    }
}

/// A corner style asked at one vertex ([`BlendOptions::corner_at`], row `PF5508`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CornerAt {
    /// The corner's vertex on the body blended.
    pub vertex: VertexId,
    /// Its style.
    pub corner: CornerChoice,
}

/// How selected rounds close at a vertex where two or more meet (rows `PF5190`, `PF5508`,
/// Brett 12-17, 12-18: a user parameter of the blend, read by [`classify`] before anything is
/// built; beyond the pin, which has no setback corner by choice and refuses the rolling
/// ball's). Each style has one construction per corner kind, or a typed refusal naming it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerChoice {
    /// The corner each kind builds by default, as before the choice existed: a ball's sphere,
    /// a suitcase's torus, a turn's mitre or swept torus, the two passes of mixed rounds;
    /// rounds that no closed form takes set back and filled ([`crate::fill`]). Saved designs
    /// keep their results.
    #[default]
    Auto,
    /// Every corner of two or more rounds set back: each round stops at its setback and one
    /// smooth patch, tangent to every round and face, fills the hole between them (row
    /// `PF5177`; [`crate::fill`]); a sharp edge entering the corner is set back too and ends
    /// in a cusp at the patch. Setbacks not asked take the corner's default distances
    /// ([`setbacks`]). Corners of chords and chamfers alone are built as under `Auto`, and
    /// so are joins where the rounds run on into each other. Other corners of two or more
    /// rounds it does not set back are refused by name before anything is built
    /// ([`crate::FillError::Setback`], `setback_unsupported`; row `PF5890`, Brett D85): rounds
    /// of both convexities, an explicitly asked turn ([`TurnChoice::Mitre`],
    /// [`TurnChoice::Swept`]), rounds ending at the vertex, a bridge, a join whose rounds
    /// share no support and meet on a mitre ([`SetbackStyleWhy`]). Each refusal offers `Auto`
    /// to try instead.
    Setback,
    /// The corner a ball of the rounds' radius leaves where it rolls through it, built where
    /// the corner's own construction is the ball's (rows `PF5508`, Brett D65, D66 12-18):
    /// the sphere of equal rounds (the ridge apex's two spheres and ridge among them), the
    /// suitcase's torus (an equal pair beside a round at least twice their radius, or of the
    /// other convexity), the swept turn's horn torus, and mixed rounds' passes, each as
    /// under `Auto`. Elsewhere it is refused by name before anything is built
    /// ([`crate::FillError::RollingBall`]): a sharp edge of the rounds' convexity entering the
    /// corner (a turn about it, the concave saddle with its convex edges sharp:
    /// `rolling_ball_sharp_edge`), other unequal radii (`rolling_ball_unequal_radii`), and any
    /// other corner (`rolling_ball_shape`). The setback corner takes each of them.
    RollingBall,
}

/// What size a blend of one size refused as too large names (row `PF4351`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum NamedFit {
    /// The fit is built once and named only where it builds, else no size (the pin's
    /// `blend_impl`, #27797): one blend more for a refusal.
    #[default]
    Built,
    /// The kernel's estimate is named as it is, not built (the pin's
    /// `with_estimated_sizes`): for [`crate::fit_search::largest_that_fits`], which reads a
    /// refusal only for where to look next and builds the sizes itself.
    Estimated,
}

/// What a lone convex round does where the ball runs past the far edge of a face beside its
/// edge (row `PF3892`, the pin's `EdgeOverflow`, #30567; [`crate::blend_with`]'s module
/// `outline`). Only a request of one edge keeps the edge; a request of several rolls past
/// whatever this asks, as the pin's does.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum EdgeOverflow {
    /// The ball touches the far edge and stays tangent to the other face: the edge is kept
    /// and the round ends on the body's outline (an exact cylinder or torus).
    #[default]
    KeepEdges,
    /// The round is built on the face continued past its far edge and trimmed at its crease
    /// with the face beyond (the older result, the crease trim of row `BL36c`).
    RollPast,
}

/// What a blend does with an asked edge that a round of the same request wider than its
/// faces, going first, takes away whole (row `PF3045`; the owner's 12-12 ruling on a picked
/// edge another round removes). A pick whose round adds nothing to the result is named by a
/// [`NotHonoured::TakenByRound`](scx_brep::op::NotHonoured::TakenByRound) warning.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum TakenWhole {
    /// Its round alone is carried into the result, the intersection of the single rounds
    /// (row `PF2798`, docs/07 §12; the owner's rule, each edge rounded alone and the results
    /// intersected): the 20 mm cube's R25 with R2 beside it has R2 take the 0.442 mm³ of
    /// its region R25 leaves, a sixth face. Named by a warning only where the round adds
    /// nothing (nothing of its region left, or thinner than the resolution).
    #[default]
    Carry,
    /// It is left out, the rest of the request built as the pin builds it (its `dropped`,
    /// row `PF1271`; docs/12 `overflowed-round-drops-an-asked-edge`): the cube's R25 alone,
    /// every such pick named by a warning. Kept for the owner's comparison, not the default.
    Drop,
}

/// How the order-2 fill of a corner of three or more Gⁿ rounds between planes is built (row
/// `PF2650`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum Order2Fill {
    /// The pin's fill: the least degree of graph fill certified to bend one way at a corner of
    /// one convexity, else the least that builds, owing that certificate
    /// ([`Owed::ConvexFill`]).
    #[default]
    Planar,
    /// The 3D minimum-variation fill (contributed by `@AlexMitchellMus`, scx PR #3): a
    /// vector-valued degree-6 map over the regular n-gon, its boundary on each face a
    /// symmetric quintic spring curve, its interior the least third-derivative energy. Beyond
    /// the pin. It is held to every check the planar fill is (fold, clear of the faces, nets
    /// that do not turn back), and at a corner of one convexity it must also be certified to
    /// bend one way, else the corner refuses
    /// ([`PlanarFillRefusal::MinimumVariationNotCertified`](crate::PlanarFillRefusal::MinimumVariationNotCertified)).
    /// It never falls back to the planar fill.
    MinimumVariation,
}

impl BlendOptions {
    /// The corner style at `v` (row `PF5508`): the [`BlendOptions::corner_at`] there, else
    /// [`BlendOptions::corner`].
    #[must_use]
    pub fn corner_style(&self, v: VertexId) -> CornerChoice {
        self.corner_at
            .iter()
            .rev()
            .find(|c| c.vertex == v)
            .map_or(self.corner, |c| c.corner)
    }

    /// The turn choice at a turn at `v` whose blended edges are `blended`: the rule of the
    /// edge in the highest group that holds at `v`, ties by [`TurnChoice::rank`], else
    /// [`BlendOptions::turn`] (the pin's `resolve_turn_choice`).
    pub(crate) fn turn_at(&self, blended: &[EdgeId], v: VertexId) -> TurnChoice {
        self.edge_turns
            .iter()
            .filter(|t| blended.contains(&t.edge) && t.vertex.is_none_or(|x| x == v))
            .max_by_key(|t| (t.group, t.turn.rank()))
            .map_or(self.turn, |t| t.turn)
    }

    /// Whether any turn may take [`TurnChoice::MitreFirst`] (the pin's `any_mitre_first`):
    /// the blend's turn where no edge has a rule, else any edge's rule.
    pub(crate) fn any_mitre_first(&self) -> bool {
        if self.edge_turns.is_empty() {
            self.turn == TurnChoice::MitreFirst
        } else {
            self.edge_turns
                .iter()
                .any(|t| t.turn == TurnChoice::MitreFirst)
        }
    }

    /// Whether any turn may be swept (the pin's `any_swept`): the blend's turn where no edge
    /// has a rule, else any edge's rule.
    pub(crate) fn any_swept(&self) -> bool {
        if self.edge_turns.is_empty() {
            self.turn == TurnChoice::Swept
        } else {
            self.edge_turns.iter().any(|t| t.turn == TurnChoice::Swept)
        }
    }

    /// These options with each [`TurnChoice::MitreFirst`] made `to` (the pin's
    /// `mitre_first_as`).
    pub(crate) fn mitre_first_as(&self, to: TurnChoice) -> Self {
        let mut out = self.clone();
        out.turn = out.turn.mitre_first_as(to);
        for t in &mut out.edge_turns {
            t.turn = t.turn.mitre_first_as(to);
        }
        out
    }

    pub(crate) fn asked(&self, edge: EdgeId, v: VertexId) -> Option<Length> {
        self.setbacks
            .iter()
            .find(|s| s.edge == edge && s.vertex.is_none_or(|x| x == v))
            .map(|s| s.distance)
    }
}

/// The turn `corner` is asked (its edges' rules, row `PF1268`, else the blend's) and, unless
/// that is the mitre, whether the swept turn builds it.
///
/// Under [`TurnChoice::Auto`] a turn with a setback asked at its vertex, along a round or its
/// sharp edge, is not swept where the setback can be honoured: the turn goes where the
/// mitre's does with that setback, the setback fill (row `PF3149`, 07 §12 rule 4). Whether it
/// can is decided here, before anything is built, by the fill's own hole
/// ([`crate::setback::setback_hole`]: the tests that refuse the mitre's setback as too short,
/// too long or pinched). Where the hole is not laid out the turn is Auto's as without the
/// setback (swept where that is built) and the setback is named, as at an asked swept turn
/// (`NotHonoured::SetbackAtSweptTurn`, `crate::blend_with`); not a retry, nothing is built
/// twice.
fn asked_turn(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> (TurnChoice, Option<Result<(), SweptRefusal>>) {
    // MitreFirst is the mitre in its first pass (kept as asked, as the pin's `pass_on` reads
    // it) and made Auto for its second (`crate::blend_with`)
    let v = corner.vertex();
    let turn = opts
        .turn_at(corner.blended(), v)
        .mitre_first_as(TurnChoice::Mitre);
    let set_back = || {
        corner
            .blended()
            .iter()
            .chain(corner.others())
            .any(|&e| opts.asked(e, v).is_some())
    };
    // perf: where a setback is asked at an Auto turn, its hole is laid out here and again by
    // the fill that takes it (row `PF3149`)
    let honoured =
        || set_back() && crate::setback::setback_hole(body, plan, asks, corner, opts).is_ok();
    let swept = match turn {
        TurnChoice::Mitre => false,
        TurnChoice::Auto => !honoured(),
        _ => true,
    };
    let swept = swept.then(|| swept::classify(body, plan, asks, corner, turn == TurnChoice::Auto));
    (turn, swept)
}

/// Whether every edge of `blended` is a line by [`crate::flat::line_of`]: a corner BL60
/// puts on its planes first (`flat::corner_flats`), not on its nets.
pub(crate) fn all_lines(body: &Brep, blended: &[EdgeId]) -> bool {
    let tol = body.resolution().approx().mm();
    blended.iter().all(|&e| {
        body.edge(e).is_some_and(|edge| match edge.shape() {
            EdgeShape::Curve { curve, interval } => {
                crate::flat::line_of(curve, *interval, tol).is_some()
            }
            EdgeShape::Collapsed => false,
        })
    })
}

/// Routes `corner` of `plan` (planned from `asks` on `body`) to the builder that takes it.
/// Total: every corner gets a route, read from the plan and the body.
///
/// The corner style at its vertex ([`BlendOptions::corner_style`], row `PF5508`) is read
/// here, before anything is built:
/// - [`CornerChoice::Auto`]: the fixed table of the corner kinds (`auto_route`).
/// - [`CornerChoice::RollingBall`]: the table's route where it is the ball's own corner,
///   else a refusal by name ([`CornerRoute::RollingBallRefused`], `rolling_ball_route`),
///   never the setback fill.
/// - [`CornerChoice::Setback`]: a corner of two or more blended edges of one convexity, not
///   all chords or chamfers, where they meet ([`CornerKind::Meet`]) or turn under
///   [`TurnChoice::Auto`] or [`TurnChoice::MitreFirst`] ([`CornerKind::Turn`]), goes to the setback fill
///   ([`SetbackWhy::SetbackStyle`]) whatever closed form the table names; where the table
///   sends it there itself, with its own why. A route the table refuses (the rails crossing,
///   a row's) stays refused. The fill builds it or refuses it by name; nothing else is tried.
///   Any other corner of two or more rounds, not chords alone and not a join, is refused by
///   name ([`CornerRoute::SetbackRefused`], `setback_refused`; row `PF5890`, Brett D85), never
///   built by the table's route in its place, unless the table sets it back itself.
#[must_use]
pub fn classify(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let route = auto_route(body, plan, asks, corner, opts);
    match opts.corner_style(corner.vertex()) {
        CornerChoice::Auto => return route,
        CornerChoice::RollingBall => return rolling_ball_route(body, plan, asks, corner, route),
        CornerChoice::Setback => {
            if let Some(why) = setback_refused(plan, asks, corner, opts, &route) {
                return CornerRoute::SetbackRefused(why);
            }
            if !setback_style_takes(plan, asks, corner, opts) {
                return route;
            }
        }
    }
    let event = match route {
        CornerRoute::Built(event) => event,
        CornerRoute::ThreeTwo { .. } | CornerRoute::ConcaveNxN => CornerEvent::Mixed,
        CornerRoute::ConvexNxN => CornerEvent::Ball,
        CornerRoute::ViaSetback { .. }
        | CornerRoute::RailsCross { .. }
        | CornerRoute::TurnRefused(_)
        | CornerRoute::Unsupported { .. }
        | CornerRoute::RollingBallRefused(_)
        | CornerRoute::SetbackRefused(_) => return route,
    };
    CornerRoute::ViaSetback {
        event,
        why: SetbackWhy::SetbackStyle,
        fallback: None,
    }
}

/// The rolling ball's route at `corner` (row `PF5508`, [`CornerChoice::RollingBall`]; Brett
/// D65, D66 12-18; t2 1218zq), decided from the corner as planned on the body given, before any
/// pass of the blend takes it apart ([`crate::blend_with`] reads it there first), and from the
/// fixed table's `route` only for which construction builds it. For two or more rounds (not
/// chords alone), in this order:
/// - a sharp edge of the rounds' convexity entering the corner: a turn the table does not
///   sweep, or rounds of one convexity meeting with a sharp edge among them (the concave
///   saddle with its three convex edges; three of four rounds at an apex): refused,
///   [`RollingBallWhy::SharpEdge`] (D65; the mitre stays under Auto);
/// - rounds of unequal radii, unless they are the suitcase ([`suitcase_rolls`]): refused,
///   [`RollingBallWhy::UnequalRadii`] (D66; a variable ball is row `PF5525`), whatever cause
///   the table would set the corner back for, or none;
/// - the ball's own corners, recognised by the table's route: the sphere of equal rounds (a
///   quadric ball, the ridge apex's two spheres and ridge, a law ball) or the suitcase's
///   torus ([`CornerEvent::Ball`]), the swept turn's horn torus, mixed rounds' passes (the
///   ball rolling round the odd round), the concave and convex `N x N` corners, ends, joins
///   and bridges (no corner of rounds meeting); a refusal the table gives stands;
/// - a mitre the table gives where no turn is (a cliff crossed by its sharp edges): refused
///   [`RollingBallWhy::SharpEdge`];
/// - any other route (the setback fill): no rolling ball builds it, refused
///   [`RollingBallWhy::Shape`].
///
/// [`RollingBallWhy::SharpEdge`]: crate::rolling_corner::RollingBallWhy::SharpEdge
/// [`RollingBallWhy::UnequalRadii`]: crate::rolling_corner::RollingBallWhy::UnequalRadii
/// [`RollingBallWhy::Shape`]: crate::rolling_corner::RollingBallWhy::Shape
fn rolling_ball_route(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    route: CornerRoute,
) -> CornerRoute {
    use crate::rolling_corner::RollingBallWhy;
    let blended = corner.blended();
    if blended.len() < 2 || all_chords(plan, asks, blended) {
        return route;
    }
    let refused = CornerRoute::RollingBallRefused;
    let swept = route == CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept));
    match (corner.kind(), &route) {
        (CornerKind::Turn, CornerRoute::TurnRefused(_) | CornerRoute::Unsupported { .. }) => {
            return route;
        }
        (CornerKind::Turn, _) if !swept => return refused(RollingBallWhy::SharpEdge),
        (CornerKind::Meet { bend: Some(_) }, _) if !corner.others().is_empty() => {
            return refused(RollingBallWhy::SharpEdge);
        }
        _ => {}
    }
    // laws ending on one common ball are that ball's sphere (row `PF1244`), whatever their
    // sizes along the edges (t2 1218zz); laws ending on different balls are not
    // (`law_coons` shares the Ball route and stays refused)
    if !equal_sizes(plan, asks, blended)
        && !crate::law_ball::takes(body, plan, asks, corner)
        && !suitcase_rolls(body, plan, asks, corner)
    {
        return refused(RollingBallWhy::UnequalRadii);
    }
    match route {
        CornerRoute::Built(
            CornerEvent::Ball
            | CornerEvent::Turn(TurnKind::Swept)
            | CornerEvent::Mixed
            | CornerEvent::End(_)
            | CornerEvent::Join(_)
            | CornerEvent::Bridge,
        )
        | CornerRoute::ThreeTwo { .. }
        | CornerRoute::ConcaveNxN
        | CornerRoute::ConvexNxN
        | CornerRoute::RailsCross { .. }
        | CornerRoute::TurnRefused(_)
        | CornerRoute::Unsupported { .. }
        | CornerRoute::RollingBallRefused(_)
        | CornerRoute::SetbackRefused(_) => route,
        // a mitre where no turn is (a cliff crossed by its two sharp edges, row `BL12`)
        CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre | TurnKind::Apart)) => {
            refused(RollingBallWhy::SharpEdge)
        }
        CornerRoute::Built(CornerEvent::Facet | CornerEvent::Apex | CornerEvent::Setback)
        | CornerRoute::ViaSetback { .. } => refused(RollingBallWhy::Shape),
    }
}

/// Whether the rounds at `corner`, their radii unequal, are the suitcase the rolling ball
/// builds (row `PF5508`, Brett D66; the saddle passes' `rolls`, [`saddle`]): three circle
/// rounds, two of one convexity and one radius (the pair) and the third (the odd round)
/// either of the other convexity, the ball rolling round its cylinder (built in one pass, or
/// in the saddle passes past the fold), or of the pair's convexity, at least twice the pair's
/// radius and square to both: the torus the small ball sweeps about its axis
/// ([`suitcase`]). Three distinct radii have no pair, so no single ball.
fn suitcase_rolls(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let &[a, b, c] = corner.blended() else {
        return false;
    };
    if ![a, b, c].iter().all(|&e| ball_round(plan, asks, e)) {
        return false;
    }
    let bends = [a, b, c].map(|e| bend_of(plan, e));
    if bends.contains(&None) {
        return false;
    }
    let [ba, bb, bc] = bends;
    if ba == bb && bb == bc {
        return suitcase(body, plan, asks, corner).is_ok();
    }
    // both convexities: the pair is the two of one convexity
    let pair = if ba == bb {
        [a, b]
    } else if ba == bc {
        [a, c]
    } else {
        [b, c]
    };
    equal_sizes(plan, asks, &pair)
}

/// Whether the setback style takes `corner` (row `PF5508`, [`CornerChoice::Setback`]): two
/// or more blended edges, not chords or chamfers alone, of one convexity meeting at the
/// vertex, or turning there under [`TurnChoice::Auto`] or [`TurnChoice::MitreFirst`] (row
/// `PF5594`: both passes of `MitreFirst` take it; an explicitly asked mitre or swept turn is
/// built as asked). Rounds of both convexities keep their corner (the two passes of
/// row `BL11`, tangent torus pieces; the Gⁿ ones' order-2 fill): the setback fill of circle
/// rounds bends one way only (`PlanarFillRefusal::MixedConvexity`), so it is not asked.
fn setback_style_takes(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let blended = corner.blended();
    let kind = match corner.kind() {
        CornerKind::Meet { bend } => bend.is_some(),
        CornerKind::Turn => matches!(
            opts.turn_at(blended, corner.vertex()),
            TurnChoice::Auto | TurnChoice::MitreFirst
        ),
        CornerKind::Mixed | CornerKind::End(_) | CornerKind::Join(_) | CornerKind::Bridge => false,
    };
    kind && blended.len() >= 2 && !all_chords(plan, asks, blended)
}

/// Why the setback style refuses `corner` (row `PF5890`, Brett D85 12-19), from the corner
/// as planned and `Auto`'s `route` there, or `None` where it builds or does not read it. The
/// style is read at a corner of two or more blended edges, not chords or chamfers alone (as
/// the rolling ball's, `rolling_ball_route`). There, where [`setback_style_takes`] does not
/// set it back, the corner is refused by kind ([`SetbackStyleWhy`]), unless `Auto`'s own
/// route is already the setback fill or a set-back closed form (the setback builds it then).
/// A join (two rounds running on into each other, [`CornerKind::Join`]) is no corner to set
/// back: its rounds continue whatever the style, so it is not refused there, unless `Auto`
/// cuts them on a mitre (the crossed cliff, [`SetbackStyleWhy::CrossedCliff`]).
fn setback_refused(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    route: &CornerRoute,
) -> Option<SetbackStyleWhy> {
    let blended = corner.blended();
    if blended.len() < 2 || all_chords(plan, asks, blended) {
        return None;
    }
    setback_refused_kind(corner.kind(), opts.turn_at(blended, corner.vertex()), route)
}

/// [`setback_refused`] at a corner of two or more rounds, by its kind, the turn asked there
/// and `Auto`'s `route`.
fn setback_refused_kind(
    kind: CornerKind,
    turn: TurnChoice,
    route: &CornerRoute,
) -> Option<SetbackStyleWhy> {
    let why = match kind {
        CornerKind::Meet { bend: Some(_) } => return None,
        // a join's rounds run on into each other whatever the style; but where both supports
        // bend across the two other edges (the crossed cliff, #19144) `Auto` cuts them on a
        // mitre, which was not asked
        CornerKind::Join(_) => {
            return matches!(route, CornerRoute::Built(CornerEvent::Turn(_)))
                .then_some(SetbackStyleWhy::CrossedCliff);
        }
        CornerKind::Turn => match turn {
            TurnChoice::Auto | TurnChoice::MitreFirst => return None,
            TurnChoice::Mitre | TurnChoice::Swept => SetbackStyleWhy::ExplicitTurn,
        },
        CornerKind::Meet { bend: None } | CornerKind::Mixed => SetbackStyleWhy::Mixed,
        CornerKind::End(_) => SetbackStyleWhy::End,
        CornerKind::Bridge => SetbackStyleWhy::Bridge,
    };
    match route {
        CornerRoute::ViaSetback { .. } | CornerRoute::Built(CornerEvent::Setback) => None,
        _ => Some(why),
    }
}

/// The fixed table of corner routes by kind and input geometry ([`CornerChoice::Auto`], the
/// routes before the corner style existed): [`classify`]'s for every style but the
/// setback's corners.
fn auto_route(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let v = corner.vertex();
    let blended = corner.blended();
    let via = |event, why| CornerRoute::ViaSetback {
        event,
        why,
        fallback: None,
    };
    // equal rounds, or a ball's suitcase (only read where the sizes differ)
    let sizes = |event: CornerEvent| {
        if equal_sizes(plan, asks, blended) {
            Ok(())
        } else if event == CornerEvent::Ball {
            suitcase(body, plan, asks, corner).map(|_| ())
        } else {
            Err(SetbackWhy::UnequalSizes)
        }
    };
    // plane rounds; at a turn, also a cylinder and a torus on one plane support (row `BL54d`)
    // a turn of two net rounds whose side rails leave at one point (row BL61): the pin's
    // two-fillet mitre, the nets' intersection ([`crate::turn::net_mitre`]); not where every
    // blended edge is a line, which BL60 puts on its planes first (`flat::corner_flats`)
    // a turn of two cylinder rounds whose side rails leave apart (row BL64a): the pin's
    // side-face turn ([`side_turn`])
    // a turn of two analytic rounds on one curved support (row NP1): the pin's two-fillet
    // mitre, marched, its side rails leaving at one point or a cylinder cut by the other's
    // plane side face ([`crate::turn::exact_turn`])
    let lines = || all_lines(body, blended);
    // a ball of three rounds beside planes, cylinders, cones and spheres (row PF898): the
    // pin's `classify_ball` ([`quadric_ball`])
    let planar = |event: CornerEvent, sharp: usize| {
        blended.iter().all(|&e| plane_round(body, e))
            || (event == CornerEvent::Ball && quadric_ball::takes(body, plan, asks, corner))
            || (matches!(event, CornerEvent::Turn(_))
                && sharp == 1
                && (crate::turn::plane_turn(body, plan, corner)
                    || (!lines() && crate::turn::closes(body, plan, corner))
                    || crate::turn::side_face_turn(body, plan, corner)
                    // two nets on one plane support, their side rails leaving apart (row
                    // `PF4342`, the pin's bevel-gap patch)
                    || crate::turn::nets_side_turn(body, plan, corner)
                    || crate::turn::exact_turn(body, plan, corner)
                    || crate::turn::mixed_round_turn(body, plan, corner)
                    // two rounds that share no support, stepped (row `PF2459`, the pin's
                    // `calc_rail_limited_fillet_pair` for rounds as for chamfers)
                    || crate::turn::stepped(body, plan, corner)))
            // a turn ending on the face between its two side edges (row `PF1619`)
            || (matches!(event, CornerEvent::Turn(_)) && crate::end_face::takes(body, corner))
    };
    // the closed forms' conditions, in the order they are refused
    let closed = |event: CornerEvent, sharp: usize| {
        let ask = |e: EdgeId| ask_of(plan, asks, e);
        let chords = blended
            .iter()
            .filter(|&&e| ask(e).is_some_and(|a| a.section == Section::Chord))
            .count();
        if chords > 0 && chords == blended.len() {
            // chords and chamfers alone: plane faces, a corner of their own
            chord_corner(body, plan, asks, corner, opts)
        } else if chords > 0
            && event == CornerEvent::Ball
            && corner.others().is_empty()
            && blended.iter().all(|&e| {
                plane_round(body, e)
                    && (ball_round(plan, asks, e)
                        || ask(e).is_some_and(|a| a.section == Section::Chord))
            })
            && !blended.iter().any(|&e| opts.asked(e, v).is_some())
        {
            // a chord or chamfer among ball rounds of one convexity along lines between
            // planes, every edge there blended (row `PF2442`): the pin's convex N x N corner,
            // its three-sided patch between the rails' crossings
            CornerRoute::ConvexNxN
        } else if chords > 0 {
            // a chord meeting rounds: no sphere or bisector plane meets both tangentially
            via(event, SetbackWhy::Section)
        } else if matches!(event, CornerEvent::Turn(_))
            && crate::law_turn::takes(body, plan, asks, corner)
            && !blended
                .iter()
                .chain(corner.others())
                .any(|&e| opts.asked(e, v).is_some())
        {
            // law rounds at a turn (row `PF712`): the pin's two-fillet mitre, as for radii
            CornerRoute::Built(event)
        } else if event == CornerEvent::Ball
            && !blended.iter().any(|&e| opts.asked(e, v).is_some())
            && (crate::law_ball::takes(body, plan, asks, corner)
                || crate::law_coons::takes(body, plan, asks, corner))
        {
            // three law rounds ending on one ball (row `PF1244`): its sphere; or one round
            // ending on both its crossings and the other two apart on their shared face: the
            // pin's four-sided Coons corner
            CornerRoute::Built(event)
        } else if blended
            .iter()
            .any(|&e| ask(e).is_some_and(|a| a.size.radius().is_none()))
        {
            via(event, SetbackWhy::SizeNotRadius)
        } else if matches!(event, CornerEvent::Turn(TurnKind::Mitre))
            && matches!(
                opts.turn_at(blended, v),
                TurnChoice::Mitre | TurnChoice::MitreFirst | TurnChoice::Auto
            )
            && blended
                .iter()
                .all(|&e| ask(e).is_some_and(|a| matches!(a.section, Section::Smooth { .. })))
            && !blended
                .iter()
                .chain(corner.others())
                .any(|&e| opts.asked(e, v).is_some())
            && corner.others().len() == sharp
            && crate::turn::closes(body, plan, corner)
        {
            // a mitre asked of two smooth-section rounds whose side rails meet at one point
            // (row `PF1971`, from PR #1 by `@AlexMitchellMus`): the two nets' rib
            // ([`crate::turn::net_mitre`]), as asked, not a setback fill. The pin refuses it
            // (`NotSolid`); the mitre is the body less both rounds' regions cut on the
            // bisector, at the closed form for a box's turn (`g2_turn_mitre.rs`). Auto takes
            // it too (PF1969): the swept turn takes no smooth section, and the setback fill
            // at a turn is tangent only, so the mitre is the one route that keeps the
            // rounds' order of contact; decided here, before anything is built.
            CornerRoute::Built(event)
        } else if !blended.iter().all(|&e| ball_round(plan, asks, e)) {
            via(event, SetbackWhy::Section)
        } else if blended.iter().any(|&e| opts.asked(e, v).is_some())
            // at a turn, a setback asked on its sharp edge too (row `PF933`): the pin refuses
            // it, and scx keeps the setback and its fill where one is asked
            || (matches!(event, CornerEvent::Turn(_))
                && corner.others().iter().any(|&e| opts.asked(e, v).is_some()))
        {
            via(event, SetbackWhy::AskedSetback)
        } else if let Err(why) = sizes(event)
            // a turn crosses a sharp edge, so not every edge at the vertex is blended: the pin
            // sets none back (`classify_setback`) and mitres it, whatever the radii (row `PF933`)
            && !matches!(event, CornerEvent::Turn(_))
        {
            via(event, why)
        } else if !planar(event, sharp) {
            via(event, SetbackWhy::NotPlanar)
        } else if corner.others().len() != sharp
            // a turn of two rounds crossed by its two other edges (row PF35)
            && !(sharp == 1 && crate::turn::crossed(body, corner))
            && !crate::end_face::takes(body, corner)
        {
            via(event, SetbackWhy::Crowded)
        } else {
            CornerRoute::Built(event)
        }
    };
    // a setback asked at this very vertex where the round only ends: there is no corner to set
    // back. `crate::blend_with` takes such setbacks out up front from the plan of the asks on
    // the body it is given and names each (row `PF3126`), so this is met only on a body a pass
    // made (its plan differs) or where that plan refused: refused there, as the pin refuses
    // it, never left unread (the pin's `arguments_are_checked_before_the_kernel`, PF1372). A
    // setback with no vertex asks for whichever of its edge's ends are set back, so it is not
    // read here.
    if let CornerKind::End(kind) = corner.kind()
        && blended.iter().any(|&e| {
            opts.setbacks
                .iter()
                .any(|s| s.edge == e && s.vertex == Some(v))
        })
    {
        return via(CornerEvent::End(kind), SetbackWhy::AtEnd);
    }
    match corner.kind() {
        CornerKind::End(EndKind::OnEndFace) => {
            let event = CornerEvent::End(EndKind::OnEndFace);
            let supports = |e: &EdgeId| -> Option<[FaceId; 2]> {
                let faces: Vec<FaceId> = body.edge(*e)?.fins().map(|f| f.face).collect();
                faces.try_into().ok()
            };
            // two end faces (row BL14h): the round is cut by each, the geometry step's
            // One face across its own seam (row PF5293) is taken as two end faces only
            // where the round meets that face across the vertex. At a cusp, where a side
            // edge leaves along the round's edge, the turn stays refused
            // (`bug:turned-over-chamfers-at-a-seam-built-together`: the pin builds a wrong
            // corner there).
            let two = match blended {
                [e] => supports(e)
                    .and_then(|s| two_end_faces(body, corner.others(), s))
                    .is_some_and(|(x, [f, g])| {
                        f != g
                            || !corner.others().iter().any(|&o| {
                                o != x && crate::chain::touch(body, *e, o, v).unwrap_or(true)
                            })
                    }),
                _ => false,
            };
            // a crowded end whose sides are lines through the feet: the free cap (row BL14i),
            // whatever the section (row PF5182): the pin's free cap is bounded by the end's
            // rib, a chamfer's chord as a round's arc, so a chamfer ends flush there as a
            // round does
            let free = || match blended {
                [e] => matches!(crate::free_cap::free_cap(body, plan, v, *e), Ok(Some(_))),
                _ => false,
            };
            // faces between two end faces, the end on one's plane, built or refused by that
            // face in the geometry step (row PF976)
            let plane = || match blended {
                [e] => {
                    corner.others().len() > 3 && crate::free_cap::on_end_plane(body, plan, v, *e)
                }
                _ => false,
            };
            if corner.others().len() == 2 || two || plane() || free() {
                CornerRoute::Built(event)
            } else {
                via(event, SetbackWhy::Crowded)
            }
        }
        CornerKind::End(kind @ EndKind::AtSmooth { .. }) => {
            let event = CornerEvent::End(kind);
            // the edge run on into shares a face with the round's (the plan's, row PF982):
            // the cap at the vertex
            match blended {
                [e] if smooth_cap(body, plan, v, *e).is_some_and(|c| spokes_hold(body, &c))
                    && join_read(body, plan, v, *e) =>
                {
                    CornerRoute::Built(event)
                }
                // a convex ball round wider than its face, or leaving it, that the crease trim
                // takes: cut there by its section through the vertex (the pin's section end in a
                // cliff overflow, `fillet_cliff_overflow::section_end`, a fillet's). A concave
                // round or a chamfer stays with its other paths (`crate::rollover::concave`, the
                // refusal)
                [e] if ball_round(plan, asks, *e)
                    && bend_of(plan, *e) == Some(Bend::Convex)
                    && crease_takes(body, plan, *e) =>
                {
                    CornerRoute::Built(event)
                }
                _ => CornerRoute::Unsupported { event, row: "BL10" },
            }
        }
        // rounds that vanish at a tangent vertex (research 80 `BL52d`, `BL52e`): each closes
        // to one point, a collapsed rib between its rails; where two vanish there, all four
        // rails meet at that one vertex
        // and a sheet's free edge at the vertex (#24959): the round open on its section there,
        // built by the geometry step where the section's ends are on the free edges
        // and the second pass's end of a 3x2 corner split across the mixed passes (row
        // PF2005): the corner's patch re-trims the finished round
        // ([`crate::mixed::three_two::after`])
        CornerKind::End(kind @ (EndKind::Vanishes | EndKind::Open | EndKind::OnRound { .. })) => {
            CornerRoute::Built(CornerEvent::End(kind))
        }
        // a run-out end at one end face (row BL35, crate::runout): that face's cut
        CornerKind::End(kind @ EndKind::RunsOut) => {
            let event = CornerEvent::End(kind);
            match blended {
                [e] if crate::runout::end_face(body, plan, v, *e).is_some() => {
                    CornerRoute::Built(event)
                }
                // no end face cuts it, but a plane cap through the vertex closes it (pin
                // `blend_corner::end`, row PT6): the smooth vertex's cap (row BL10), for a
                // chamfer as for a round, the pin ending both with the same code (#17605,
                // row PF1169)
                [e] if runout_cap(body, plan, v, *e).is_some() => CornerRoute::Built(event),
                _ => CornerRoute::Unsupported { event, row: "BL10" },
            }
        }
        // the plan bridges an arc only where every check of the closed form holds
        CornerKind::Bridge => CornerRoute::Built(CornerEvent::Bridge),
        CornerKind::Join(JoinKind::Plain) => CornerRoute::Built(CornerEvent::Join(JoinKind::Plain)),
        CornerKind::Join(JoinKind::Unequal) => via(
            CornerEvent::Join(JoinKind::Unequal),
            SetbackWhy::UnequalSizes,
        ),
        CornerKind::Join(JoinKind::Cliff) => {
            let event = CornerEvent::Join(JoinKind::Cliff);
            // two equal ball rounds between planes along lines, a tangent cliff or square
            // cliffs (crate::cliff), else the row's (no setback: a cliff is no corner of rounds)
            let rounds = blended
                .iter()
                .all(|&e| ball_round(plan, asks, e) && plane_round(body, e));
            if (rounds && equal_sizes(plan, asks, blended) && plane_cliff(body, plan, corner))
                || crate::cliff::tangent(body, plan, corner)
                || crate::cliff::square(body, plan, corner)
            {
                CornerRoute::Built(event)
            } else if rounds
                && equal_sizes(plan, asks, blended)
                && corner.others().len() == 2
                && crate::turn::crossed(body, corner)
            {
                // a join where both supports bend, each across one of the two other edges
                // (the pin's bevel N x 2 corner, #19144): the two links' rounds share no
                // support, so they meet as a crossed turn's do, on the mitre, each pair of side
                // rails apart cut as the pin's `calc_rail_limited_fillet_pair` cuts it
                // ([`crossed_apart`])
                CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre))
            } else {
                CornerRoute::Unsupported { event, row: "BL12" }
            }
        }
        // two rounds that end apart, each on its own free cap (row BL38b): only where no
        // closed form takes the turn, as a crowded one
        // the swept turn where it is asked and built (row PT8b); refused by why where it is
        // asked alone, else the turn's other routes (the pin's Auto)
        // the turn the edges' rules give (row PF1268), else the blend's
        CornerKind::Turn => match asked_turn(body, plan, asks, corner, opts) {
            (_, Some(Ok(()))) => CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept)),
            (TurnChoice::Swept, Some(Err(why))) => CornerRoute::TurnRefused(why),
            _ => match closed(CornerEvent::Turn(TurnKind::Mitre), 1) {
                CornerRoute::ViaSetback {
                    why: SetbackWhy::Crowded,
                    ..
                } if blended.iter().all(|&e| ball_round(plan, asks, e))
                    && crate::free_cap::two_caps(body, plan, v).is_some() =>
                {
                    CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
                }
                route => route,
            },
        },
        // three equal convex rounds beside a straight tangent seam of a plane into a cylinder
        // (row `PF2`, #19092): the pin's support change ([`support_ball`]), a torus about the
        // cylinder's axis and a sphere
        CornerKind::Meet { bend: Some(_) }
            if blended.len() == 3 && support_ball::takes(body, plan, asks, corner) =>
        {
            CornerRoute::Built(CornerEvent::Ball)
        }
        CornerKind::Meet { bend: Some(_) } if blended.len() == 3 => closed(CornerEvent::Ball, 0),
        CornerKind::Meet { bend: Some(_) } if all_chords(plan, asks, blended) => {
            chord_corner(body, plan, asks, corner, opts)
        }
        // four or more equal rounds between spheres whose offsets meet in one point, and no
        // other edge (row `PF5326`): the pin's `classify_ball` ([`quadric_ball`])
        CornerKind::Meet { bend: Some(_) }
            if blended.len() >= 4 && quadric_ball::takes(body, plan, asks, corner) =>
        {
            closed(CornerEvent::Ball, 0)
        }
        // four or more equal plane rounds and no other edge (row BL29b): one ball where the
        // planes `r` inside the faces meet in one point; four whose planes meet on one short
        // ridge instead, two balls and a round along it (row BL29c); else the corner splits
        // further and the setback vertex blend fills it (BL29c, ruled 12-06: a fill, not
        // the rolling ball; the pin fills it with its own N-sided patch)
        CornerKind::Meet { bend: Some(_) }
            if blended.len() >= 4
                && closed(CornerEvent::Ball, 0) == CornerRoute::Built(CornerEvent::Ball)
                && let Some(apex) = apex_of(body, plan, asks, corner) =>
        {
            match apex {
                Apex::One | Apex::Ridge(_) => CornerRoute::Built(CornerEvent::Ball),
                Apex::Split => via(CornerEvent::Setback, SetbackWhy::Crowded),
            }
        }
        CornerKind::Meet { bend: Some(_) } => via(CornerEvent::Setback, SetbackWhy::Crowded),
        // three chamfers of both convexities mitred, alone at the vertex (row BL22b, the
        // pin's #23136 mitre): the pair's planes run on over the odd one's wedge until all
        // three meet in one point ([`mixed_ends`])
        CornerKind::Meet { bend: None }
            if blended.len() == 3
                && corner.others().is_empty()
                && all_chords(plan, asks, blended)
                && opts.chamfer_corner == ChamferCorner::Mitre =>
        {
            chord_corner(body, plan, asks, corner, opts)
        }
        // the rest of three or more chamfers of both convexities: a facet the pin refuses,
        // four or more it declines, an unblended edge besides (row BL22b)
        CornerKind::Mixed | CornerKind::Meet { bend: None }
            if blended.len() >= 3 && all_chords(plan, asks, blended) =>
        {
            CornerRoute::Unsupported {
                event: CornerEvent::Mixed,
                row: "BL22b",
            }
        }
        // blends of both convexities that continue each other across a cusp, one running
        // out: their rails cross before the corner (research 80 "`BL35j` as built")
        CornerKind::Mixed | CornerKind::Meet { bend: None }
            if let Some(edges) = crate::runout::rails_cross(body, plan, v, blended) =>
        {
            CornerRoute::RailsCross { edges }
        }
        // two rounds of opposite convexity and one unblended edge (row PT11e): the pin's 3x2
        // mixed corner, one plane face through the unblended edge
        // ([`crate::mixed::three_two`])
        CornerKind::Mixed
            if corner.others().len() == 1
                && let [a, b] = *blended
                && ball_round(plan, asks, a)
                && ball_round(plan, asks, b) =>
        {
            CornerRoute::ThreeTwo { edges: [a, b] }
        }
        // curvature-continuous rounds of both convexities along every edge there, lines between
        // planes: set back, in one pass (the pin's `blend_corner::setback::classify_setback`,
        // its `mixed` with the fill of order 2)
        CornerKind::Meet { bend: None } if smooth_mixed(body, plan, asks, corner) => {
            via(CornerEvent::Setback, SetbackWhy::Section)
        }
        // concave rounds first, then the convex ones on that body (row BL11)
        CornerKind::Mixed | CornerKind::Meet { bend: None } => {
            CornerRoute::Built(CornerEvent::Mixed)
        }
    }
}

/// Whether `corner` is of both convexities and every edge there, three or more, carries a
/// round of a Gⁿ section along a line between planes, each of a constant radius.
pub(crate) fn smooth_mixed(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && smooth_rounds(plan, asks, corner, |e| plane_round(body, e))
}

/// Whether a setback is asked at `corner` along one of its rounds where the rounds are of both
/// convexities, a corner the blend does not set back (row `PF5803`). The pin sets back a
/// corner only where it is its same-convexity N x N corner, all convex or all concave, or a
/// corner whose event is the setback, curvature-continuous rounds of both convexities between
/// planes ([`smooth_mixed`]), and refuses a setback at any other (solidcore-ops `blend.rs`
/// `corners`, `CornerRefused`), before its session takes the rounds in passes; so here,
/// before [`Fallback::ConcaveFirst`]'s passes take the corner apart. A chord or chamfer at
/// the corner is left to its own route (the pin refuses a chamfer's setback before it reads
/// a corner).
pub(crate) fn mixed_setback(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let v = corner.vertex();
    let blended = corner.blended();
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && blended.iter().any(|&e| opts.asked(e, v).is_some())
        && !blended
            .iter()
            .any(|&e| ask_of(plan, asks, e).is_none_or(|a| a.section == Section::Chord))
        && !smooth_mixed(body, plan, asks, corner)
}

/// Whether every edge at `corner`, three or more, carries a round of a Gⁿ section along a
/// line between planes, each of a constant radius, of one convexity or both: the corners the
/// order-2 fill between planes takes (PF911; the pin's `fill_hole_with` at order 2, no face
/// curved).
pub(crate) fn smooth_planar(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let tol = body.resolution().approx().mm();
    smooth_rounds(plan, asks, corner, |e| straight_plane_round(body, e, tol))
}

/// Whether `corner` is a meeting of three or more rounds and nothing else, each of a Gⁿ
/// section (of any order and fullness: the pin's one kind, `SM_FSG_BLEND_CURVE`, whatever its
/// sections' own; `classify_setback`, PF1005) and a constant radius, each on an edge that
/// `between_planes`.
fn smooth_rounds(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    between_planes: impl Fn(EdgeId) -> bool,
) -> bool {
    let blended = corner.blended();
    matches!(corner.kind(), CornerKind::Mixed | CornerKind::Meet { .. })
        && corner.others().is_empty()
        && blended.len() >= 3
        && blended.iter().all(|&e| {
            ask_of(plan, asks, e).is_some_and(|a| {
                a.size.radius().is_some() && matches!(a.section, Section::Smooth { .. })
            }) && between_planes(e)
        })
}

/// [`plane_round`], the edge straight as [`crate::flat::line_of`] proves it within `tol`: a
/// recorded body's straight edge may be a NURBS curve of degree 1.
fn straight_plane_round(body: &Brep, e: EdgeId, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let fins: Vec<_> = edge.fins().collect();
    crate::flat::line_of(curve, *interval, tol).is_some()
        && fins.len() == 2
        && fins.iter().all(|f| {
            body.face(f.face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        })
}

/// Whether `corner` is the pin's concave N x N corner (`SmFilletCorner::Create`, its
/// `FilletCornerKind::ConcaveNByN`): three or more edges at the vertex, every one blended,
/// of both convexities, not all chamfers (the pin's chamfer corner is its convex one).
pub(crate) fn concave_nxn(plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && corner.others().is_empty()
        && corner.blended().len() >= 3
        && !all_chords(plan, asks, corner.blended())
}

/// The sine of the pin's fillet tangency, 10 degrees (`edge_refusals::DEFAULT_TANGENCY`),
/// which its Mixed corner ([`mixed_rounds`]) and its End at a smooth vertex (the crease trim's
/// `smooth`) read.
pub(crate) const PIN_TANGENCY_SIN: f64 = 0.173_648_177_666_930_35;
/// The cosine of the pin's tangency angle, 10 degrees (`cos(10 deg)`, of the same angle as
/// [`PIN_TANGENCY_SIN`]).
pub(crate) const PIN_TANGENCY_COS: f64 = 0.984_807_753_012_208;

/// The ring of a corner where a convex and a concave blend meet (the pin's `mixed_ring`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct MixedRing {
    /// `B1`'s edge, between `T` and `f1`.
    pub(crate) convex: EdgeId,
    /// `B2`'s edge, between `T` and `f2`.
    pub(crate) concave: EdgeId,
    /// `T`'s other face at each: `B1`'s and `B2`'s.
    pub(crate) f1: FaceId,
    pub(crate) f2: FaceId,
    /// The unblended edge on `f1`.
    pub(crate) seam: EdgeId,
    /// Of four edges, the unblended edge on `f2`, with one face between it and the seam.
    pub(crate) beyond: Option<EdgeId>,
}

/// The ring at `corner`: two blends of opposite convexity, not both chamfers, with a common
/// plane face `T`, and an unblended seam between their other faces; or, of four edges, the
/// seam on the convex blend's other face and an edge beyond it on the concave blend's, with
/// one face between them. `None` for any other corner. Work: topology.
pub(crate) fn mixed_ring(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<MixedRing> {
    let (CornerKind::Mixed, &[a, b]) = (corner.kind(), corner.blended()) else {
        return None;
    };
    if all_chords(plan, asks, corner.blended()) {
        return None;
    }
    let (convex, concave) = match (bend_of(plan, a), bend_of(plan, b)) {
        (Some(Bend::Convex), Some(Bend::Concave)) => (a, b),
        (Some(Bend::Concave), Some(Bend::Convex)) => (b, a),
        _ => return None,
    };
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fins: Vec<_> = body.edge(e)?.fins().collect();
        match fins.as_slice() {
            [f, g] if f.face != g.face => Some([f.face, g.face]),
            _ => None,
        }
    };
    let (fx, fc) = (faces(convex)?, faces(concave)?);
    // T: the blends' common face, a plane
    let t = fx.iter().copied().find(|f| fc.contains(f))?;
    if !matches!(body.face(t)?.surface(), Surface::Plane(_)) {
        return None;
    }
    let other = |fs: [FaceId; 2], not: FaceId| match fs {
        [f, g] if f == not => Some(g),
        [f, g] if g == not => Some(f),
        _ => None,
    };
    let (f1, f2) = (other(fx, t)?, other(fc, t)?);
    if f1 == f2 {
        return None;
    }
    // which unblended edge is the seam
    let (seam, beyond) = match *corner.others() {
        [seam] => {
            let fs = faces(seam)?;
            (fs.contains(&f1) && fs.contains(&f2)).then_some((seam, None))?
        }
        [x, y] => [(x, y), (y, x)].into_iter().find_map(|(seam, beyond)| {
            let (sf, bf) = (faces(seam)?, faces(beyond)?);
            let between = other(sf, f1)?;
            (between != t && other(bf, f2) == Some(between)).then_some((seam, Some(beyond)))
        })?,
        _ => return None,
    };
    Some(MixedRing {
        convex,
        concave,
        f1,
        f2,
        seam,
        beyond,
    })
}

/// The two blended edges of `corner` where it is the pin's Mixed corner of rounds (row
/// `PT15f`; the pin's `blend::blend_corner::mixed::classify_mixed` and its session refusal,
/// #22151): a [`MixedRing`] whose blends are tangent to each other at the vertex, with a
/// straight seam tangent there, and of four edges its line run on past the vertex (the edge
/// beyond, also straight and tangent there). The pin refuses that corner before it
/// builds either round (`MIXED_ROUNDS_NOT_BUILT`). `None` where any test of the shape fails.
///
/// Work: topology, one leaving tangent per edge, the seam's (and the edge beyond's) faces
/// read at the vertex, and a line test of each.
///
/// # Errors
///
/// A spent budget or a stop while the faces are read.
pub(crate) fn mixed_rounds(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<MixedRing>>, crate::InsertError> {
    let v = corner.vertex();
    let Some(ring) = mixed_ring(body, plan, asks, corner) else {
        return Ok(Retried::clean(None));
    };
    // G1 at the vertex: the blended edges leave it along one tangent, in either sense (the
    // pin's `test_g1_continuity`)
    let leave = |e: EdgeId| crate::runout::leaving(body, e, v);
    let parallel = |p: Vec3, q: Vec3| p.cross(q).length() <= PIN_TANGENCY_SIN;
    let (Some(lx), Some(lc)) = (leave(ring.convex), leave(ring.concave)) else {
        return Ok(Retried::clean(None));
    };
    if !parallel(lx, lc) {
        return Ok(Retried::clean(None));
    }
    let mut retried = None;
    for e in core::iter::once(ring.seam).chain(ring.beyond) {
        if !straight(body, e, tol) || !smooth_at(body, e, v, budget, stop)?.owing(&mut retried) {
            return Ok(Retried {
                value: None,
                retried,
            });
        }
    }
    if let Some(beyond) = ring.beyond {
        let (Some(down), Some(up)) = (leave(ring.seam), leave(beyond)) else {
            return Ok(Retried {
                value: None,
                retried,
            });
        };
        if down.dot(up) >= 0.0 || !parallel(down, up) {
            return Ok(Retried {
                value: None,
                retried,
            });
        }
    }
    Ok(Retried {
        value: Some(ring),
        retried,
    })
}

/// Whether edge `e` is a line, or a NURBS curve proved within `tol` of one
/// ([`crate::flat::line_of`]).
pub(crate) fn straight(body: &Brep, e: EdgeId, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    match edge.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } => true,
        EdgeShape::Curve {
            curve: c @ Curve::Nurbs(_),
            interval,
        } => crate::flat::line_of(c, *interval, tol).is_some(),
        _ => false,
    }
}

/// [`tangent_at`] for a blend's own refusals.
pub(crate) fn smooth_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, crate::InsertError> {
    tangent_at(body, e, v, budget, stop).map_err(|e| match e {
        TraceError::Exhausted(x) => x.into(),
        _ => crate::InsertError::Stopped,
    })
}

/// Whether edge `e`'s two faces meet tangentially at its end `v`, to the pin's tangency. An
/// edge that is gone, has no curve or is not between two faces is decided not tangent (by its
/// topology). Retry, declared (RD18, PF1205): a face whose foot at `v` is refused
/// ([`TraceError::NoFoot`]) is read as not tangent, as the pin's
/// `check_tangential_edgeuse_at_vertex` (`fillet_corner/topology.rs`) reads its failed binormal
/// evaluation as `FALSE` (`or_false`); the answer is then handed up owing [`Owed::PinRetry`].
///
/// # Errors
///
/// [`TraceError::Exhausted`] or [`TraceError::Stopped`] where the read runs out or is
/// stopped.
pub(crate) fn tangent_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, TraceError> {
    tangent_within(body, e, v, PIN_TANGENCY_SIN, budget, stop)
}

/// [`tangent_at`] to the angle whose sine is `sin`: the faces' normals at `v` within it.
///
/// # Errors
///
/// As [`tangent_at`].
pub(crate) fn tangent_within(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    sin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, TraceError> {
    let Some(edge) = body.edge(e) else {
        return Ok(Retried::clean(false));
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(Retried::clean(false));
    };
    let t = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    match crate::chain::read(body, e, t, budget, stop) {
        Ok(r) => {
            let [n0, n1] = r.n;
            Ok(Retried::clean(n0.cross(n1).length() <= sin))
        }
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(TraceError::NoFoot { .. }) => Ok(Retried {
            value: false,
            retried: Some(Owed::PinRetry),
        }),
        Err(_) => Ok(Retried::clean(false)),
    }
}

/// The convex and the concave blended edge of `corner` where it is a convex and a concave
/// blend, not both chamfers, meeting at a vertex of four edges (two blended, two not): the
/// pin's `FilletCorner::create` refuses that corner, other than its Mixed one
/// ([`mixed_rounds`], read first by the caller), with `MIXED_CORNER_OF_FOUR_EDGES` (#10876).
/// `None` for any other corner. Work: topology and the plan's convexities.
pub(crate) fn mixed_of_four_edges(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<[EdgeId; 2]> {
    let (CornerKind::Mixed, &[a, b]) = (corner.kind(), corner.blended()) else {
        return None;
    };
    if corner.others().len() != 2 || all_chords(plan, asks, corner.blended()) {
        return None;
    }
    match (bend_of(plan, a)?, bend_of(plan, b)?) {
        (Bend::Convex, Bend::Concave) => Some([a, b]),
        (Bend::Concave, Bend::Convex) => Some([b, a]),
        _ => None,
    }
}

/// Whether every edge at the corner is blended by a chord or a chamfer.
fn all_chords(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    !blended.is_empty()
        && blended
            .iter()
            .all(|&e| ask_of(plan, asks, e).is_some_and(|a| a.section == Section::Chord))
}

/// Routes a corner where chords and chamfers alone meet (rows `BL15`, `BL22`). Each is a
/// plane face between plane supports along a line edge, so the corner is a polyhedron's: two
/// at a turn mitre on the line their planes meet in, where both rails beside the sharp edge
/// reach it ([`chord_turn_reaches`]: at one point, or apart, where the
/// deeper is cut by the shallower one's side face, row `PT8`); three or more at a vertex of as many edges
/// take the facet through their rails' crossings where those lie on one plane
/// ([`ChamferCorner::Facet`]; at a crowded vertex of one sharp edge, its third corner where
/// both rails beside that edge reach it, row `PF1297`), or run on until their planes meet, each ending on its chain
/// of ridges ([`ChamferCorner::Mitre`], [`apex_ends`]; at a crowded vertex of one sharp
/// edge, the ridge between the two chamfers beside it ending where both their rails reach it,
/// row `PF1297`). Two at a vertex of four edges, across from each other, mitre on the ridge
/// their planes meet in where it runs from one sharp edge to the other (row `PF1297`). With a curved support the faces are
/// nets, cones or planes, and two at a turn whose side rails leave at one point
/// ([`crate::turn::chord_turn`]) mitre on the curve they meet in: two nets' (row `BL9n`) or
/// two analytic faces' (row `PF901`). An analytic face and a net that share no support, two of
/// their supports lying on one surface, end on the seam they share and a cut each
/// ([`crate::turn::stepped`], row `PF528`); on one curved support with their side rails
/// apart, the analytic one is cut by the net's side face, a plane (row `PF962`) or curved (row
/// `PF1192`). The rest (a turn on
/// curved supports whose rails reach the sharp edge apart, a law's ruled chord, three or more on curved supports, a crowded
/// vertex other than the facet's above, skew crossings under the facet, a mitre whose ridges leave the vertex's cone) are
/// row `BL22b`'s, or the vertex blend's where a setback is asked.
fn chord_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let v = corner.vertex();
    let blended = corner.blended();
    let (event, sharp) = match (corner.kind(), blended.len()) {
        (CornerKind::Turn, _) => (CornerEvent::Turn(TurnKind::Mitre), 1),
        (CornerKind::Meet { .. }, 3..) => match opts.chamfer_corner {
            ChamferCorner::Facet => (CornerEvent::Facet, 0),
            ChamferCorner::Mitre => (CornerEvent::Apex, 0),
        },
        _ => (CornerEvent::Setback, 0),
    };
    let later = CornerRoute::Unsupported {
        event,
        row: "BL22b",
    };
    let law = blended
        .iter()
        .any(|&e| ask_of(plan, asks, e).is_none_or(|a| matches!(a.size, Size::Law(_))));
    // a curved support: a turn of two nets or of two analytic faces ([`crate::turn`])
    let curved = || !blended.iter().all(|&e| plane_round(body, e));
    if blended.iter().any(|&e| opts.asked(e, v).is_some()) {
        CornerRoute::ViaSetback {
            event,
            why: SetbackWhy::AskedSetback,
            fallback: None,
        }
    } else if corner.kind() == CornerKind::Turn
        && corner.others().len() >= 2
        && !law
        && crate::free_cap::two_caps(body, plan, v).is_some()
    {
        // two chords or chamfers that end apart, each on its own free cap (row `BL38b`'s
        // separate ends, for chords: row `PT8`)
        CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
    } else if event == CornerEvent::Apex
        && !law
        && crate::saddle_mitre::mitred(body, plan, v).is_some()
    {
        // three concave chords or chamfers at a saddle vertex, each ending apart on its free
        // cap, mitred over the corner their caps face (rows PF5183, PF5184, D58)
        CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
    } else if corner.kind() == CornerKind::Turn
        && !law
        && curved()
        && crate::turn::stepped(body, plan, corner)
    {
        CornerRoute::Built(event)
    } else if corner.kind() == CornerKind::Turn
        && corner.others().len() == 2
        && !law
        && !curved()
        && apex_route(body, plan, asks, corner).is_some()
    {
        // two chamfers at a vertex of four edges whose ridge runs from one sharp edge to the
        // other, both rails beside each reaching it at one point (row PF1297): they mitre on
        // the line their planes meet in ([`apex_ends`])
        CornerRoute::Built(CornerEvent::Apex)
    } else if event == CornerEvent::Apex
        && !law
        && curved()
        && blended.len() == 3
        && corner.others().is_empty()
    {
        // three chamfers of one convexity at a vertex of three edges, a support curved (the
        // pin's bevel N x N corner, `calc_fillet_int_2_fillets`): they meet on their sections
        // from each support's crossing ([`crate::turn::curved_apex`])
        CornerRoute::Built(event)
    } else if event == CornerEvent::Setback
        || law
        || (corner.others().len() != sharp
            && !(matches!(event, CornerEvent::Facet | CornerEvent::Apex)
                && corner.others().len() == 1
                && !curved()))
        || (if curved() {
            sharp != 1
                || !(crate::turn::chord_turn(body, plan, corner)
                    || crate::turn::chamfer_side_turn(body, plan, corner)
                    || crate::turn::nets_side_turn(body, plan, corner))
        } else {
            sharp == 1 && !chord_turn_reaches(body, plan, asks, corner)
        })
        // a chamfer as deep as its neighbours together (the facet lies along it, or beyond),
        // or four whose crossings lie on no one plane
        || (event == CornerEvent::Facet && facet_crossings(body, plan, asks, corner).is_none())
        || (event == CornerEvent::Apex && apex_route(body, plan, asks, corner).is_none())
    {
        later
    } else {
        CornerRoute::Built(event)
    }
}

/// A size scaled by `k`; `None` for a law, which has no one scale.
pub(crate) fn scaled_size(size: &Size, k: f64) -> Option<Size> {
    let by = |l: Length| Length::from_mm(l.mm() * k);
    match *size {
        Size::Radius(l) => Some(Size::Radius(by(l))),
        Size::ChordWidth(l) => Some(Size::ChordWidth(by(l))),
        Size::Chamfer(Chamfer::Equal(l)) => Some(Size::Chamfer(Chamfer::Equal(by(l)))),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => Some(Size::Chamfer(Chamfer::Distances {
            first: by(first),
            second: by(second),
            along,
        })),
        Size::Chamfer(Chamfer::Offsets {
            first,
            second,
            along,
        }) => Some(Size::Chamfer(Chamfer::Offsets {
            first: by(first),
            second: by(second),
            along,
        })),
        Size::Chamfer(Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        }) => Some(Size::Chamfer(Chamfer::DistanceAngle {
            distance: by(distance),
            angle,
            along,
        })),
        _ => None,
    }
}

/// The chamfer whose size is too large for a facet's or a mitre's corner (row `BL43`: the
/// mitre point of its planes would lie outside the corner), and the largest size it builds
/// at with the others held: the edge and that size's [`Size::scale`]. A refusal that names
/// where the corner closes instead of a corner no builder takes.
///
/// The corner is judged by [`chord_corner`] itself, one chamfer's size scaled at a time:
/// scanned down in sixteenths to the first scale it routes to [`CornerRoute::Built`], then
/// bisected to the build's edge (the closed form's tests are linear in the scale, so the
/// built scales are an interval). Where no scale of any one chamfer builds, the corner is
/// not refused for a size and `None` is answered; the least fit of the chamfers is the
/// one named. Called on a refusal only, never on a corner that builds. A crowded vertex
/// (a sharp edge among the chamfers, row `PF1297`) is not refused for a size: its forms need
/// the rails beside the sharp edge to reach it at one point, one scale and not an interval.
pub(crate) fn too_large(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Option<(EdgeId, Length)> {
    if !corner.others().is_empty() {
        return None;
    }
    let routes = |at: usize, size: Size| {
        let mut moved = asks.to_vec();
        moved.get_mut(at)?.size = size;
        Some(matches!(
            chord_corner(body, plan, &moved, corner, opts),
            CornerRoute::Built(_)
        ))
    };
    let mut best: Option<(f64, EdgeId, Length)> = None;
    for &e in corner.blended() {
        let at = planned_of(plan, e)?.ask();
        let size = &asks.get(at)?.size;
        let builds = |k: f64| scaled_size(size, k).and_then(|s| routes(at, s));
        let Some(k_ok) = (1..16)
            .map(|i| 1.0 - f64::from(i) / 16.0)
            .find(|&k| builds(k) == Some(true))
        else {
            continue;
        };
        let (mut lo, mut hi) = (k_ok, k_ok + 1.0 / 16.0);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if builds(mid) == Some(true) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        // the build's edge is where a mitre's ridge has no length: stand off it
        let fit = scaled_size(size, lo)?.scale();
        let fit = Length::from_mm((fit.mm() - 4.0 * body.resolution().approx().mm()).max(0.0));
        if best.is_none_or(|(k, _, _)| lo < k) {
            best = Some((lo, e, fit));
        }
    }
    best.map(|(_, e, fit)| (e, fit))
}

/// Whether two chords at a turn mitre: on each face beside the sharp edge, the chord's rail
/// `d` back from its edge, at angle `θ` to the sharp edge, reaches it `d / sin θ` from the
/// vertex. The mitre closes where both reach it at one point; where they reach it apart,
/// the deeper chord is cut by the shallower one's side face ([`chord_side_turn`], row
/// `PT8`). `false` where a rail misses the sharp edge.
fn chord_turn_reaches(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let Ok((us, beside_s)) = away(body, *s, v) else {
        return false;
    };
    let reach = |e: EdgeId| -> Option<f64> {
        let (ue, faces) = away(body, e, v).ok()?;
        let side = faces.into_iter().find(|f| beside_s.contains(f))?;
        let rails = rails_at(body, plan, asks, corner.blended(), e, v).ok()?;
        let [d, _] = rails.on(side)?;
        let sin = ue.cross(us).length();
        (sin > 1e-9).then(|| d / sin)
    };
    reach(*a).is_some() && reach(*b).is_some()
}

/// How the facet of chords or chamfers closes a corner ([`facet_crossings`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FacetForm {
    /// The plane through the rails' crossings ([`facet`]).
    Plane,
    /// Four or more chamfers whose crossings are skew: the bilinear patch through four, or
    /// quadrilaterals round their centre at five or more ([`patch`]), each chamfer ending on its
    /// straight end section between its two crossings (the pin's `classify_chamfer` corner
    /// patch, `chamfer.rs` `corner_patch`, row `PF1298`).
    Patch,
}

/// How the facet closes `corner` from the points where the chords' rails cross, one per
/// support. Where they lie on one plane (to the body's resolution; three always do) and
/// every chord's edge runs through it to the same side, so each chord ends on a proper side
/// of the polygon: [`FacetForm::Plane`]. Where four or more crossings are skew, each strictly on the
/// kept side (the vertex's far side, by more than the resolution) of the two chamfers not
/// through it (the pin's `corner_patch` test: else the chamfers' ends overlap and no patch
/// closes them): [`FacetForm::Patch`]. `None` where the facet lies along a chord or tilts past
/// it (one chamfer as deep as its two neighbours together, on a cube corner), or where the
/// ends overlap.
fn facet_crossings(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<FacetForm> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body.vertex(v)?.point();
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(blended.len());
    let mut dirs = Vec::with_capacity(blended.len());
    let mut strips = Vec::with_capacity(blended.len());
    for &e in blended {
        let (a, faces) = away(body, e, v).ok()?;
        dirs.push(a);
        strips.push((a, faces));
        let mine = rails_at(body, plan, asks, blended, e, v).ok()?;
        for face in faces {
            if cross.iter().any(|(f, _)| *f == face) {
                continue;
            }
            let j = beside(body, face, e, v).ok()?;
            let (b, _) = away(body, j, v).ok()?;
            let [di, _] = mine.on(face)?;
            // a sharp edge beside it (a crowded vertex): the rail meets that edge itself
            let dj = if blended.contains(&j) {
                let theirs = rails_at(body, plan, asks, blended, j, v).ok()?;
                theirs.on(face)?[0]
            } else {
                0.0
            };
            let (cos, sin) = (a.dot(b), a.cross(b).length());
            if !(sin > 1e-9) {
                return None;
            }
            let w = (b - a * cos).normalized()?.as_vec();
            cross.push((face, at + a * ((dj + di * cos) / sin) + w * di));
        }
    }
    let points: Vec<Point3> = cross.iter().map(|(_, p)| *p).collect();
    let (_, n, gap) = plane_through(&points)?;
    let gate = body.resolution().approx().mm();
    if !corner.others().is_empty() {
        // a crowded vertex (row PF1297): one sharp edge, both rails beside it reaching it at
        // one point, the facet's corner there
        let [sharp] = corner.others() else {
            return None;
        };
        let on_sharp: Vec<Point3> = cross
            .iter()
            .filter(|(f, _)| {
                body.face(*f)
                    .is_some_and(|g| g.uses().any(|u| u.edge().id() == *sharp))
            })
            .map(|(_, p)| *p)
            .collect();
        let [p, q] = on_sharp.as_slice() else {
            return None;
        };
        if !((*p - *q).length() <= gate && gap <= gate) {
            return None;
        }
    }
    if !(gap <= gate) {
        return (points.len() >= 4 && ends_apart(at, &strips, &cross, gate))
            .then_some(FacetForm::Patch);
    }
    let ups: Vec<f64> = dirs.iter().map(|d| d.dot(n)).collect();
    let one_side = ups.iter().all(|u| *u > 1e-9) || ups.iter().all(|u| *u < -1e-9);
    one_side.then_some(FacetForm::Plane)
}

/// Whether each crossing in `cross` (by support) lies strictly, by more than `gate`, on the
/// kept side of every chamfer not through it: the side of its plane away from the vertex `at`
/// (the pin's `corner_patch`, which refuses the patch otherwise: the chamfers' ends would
/// overlap). Each chamfer is its edge's direction away from the vertex and its two supports
/// (`strips`); its plane holds its two crossings and runs along its edge.
fn ends_apart(
    at: Point3,
    strips: &[(Vec3, [FaceId; 2])],
    cross: &[(FaceId, Point3)],
    gate: f64,
) -> bool {
    let on = |f: FaceId| cross.iter().find(|(g, _)| *g == f).map(|(_, p)| *p);
    strips.iter().all(|&(a, [f0, f1])| {
        let (Some(x0), Some(x1)) = (on(f0), on(f1)) else {
            return false;
        };
        let Some(n) = a.cross(x1 - x0).normalized() else {
            return false;
        };
        let n = n.as_vec();
        let back = n.dot(at - x0);
        cross
            .iter()
            .filter(|(g, _)| *g != f0 && *g != f1)
            .all(|(_, x)| -back.signum() * n.dot(*x - x0) > gate)
    })
}

/// The plane through `points` (three or more): through the first, its normal from the
/// farthest point and the one farthest off their line; with the largest distance of any
/// point off it. `None` where the points lie on one line.
fn plane_through(points: &[Point3]) -> Option<(Point3, Vec3, f64)> {
    let &x0 = points.first()?;
    let far = |key: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .copied()
            .max_by(|a, b| key(*a).total_cmp(&key(*b)))
    };
    let x1 = far(&|p| (p - x0).length())?;
    let x2 = far(&|p| (x1 - x0).cross(p - x0).length())?;
    let n = (x1 - x0).cross(x2 - x0).normalized()?.as_vec();
    let gap = points
        .iter()
        .fold(0.0_f64, |m, p| m.max(n.dot(*p - x0).abs()));
    Some((x0, n, gap))
}

/// One chamfer at a mitred corner: its edge's direction away from the vertex, its plane
/// (a point and the normal), and its two rails, each a support and a point on the rail's
/// line, which runs along `dir`.
#[derive(Debug, Clone, Copy)]
struct Strip {
    dir: Vec3,
    plane: (Point3, Vec3),
    rails: [(FaceId, Point3); 2],
}

/// The label of a side of a chamfer's polygon as the other planes clip it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Rail(usize),
    Far,
    Back,
    Ridge(usize),
    Cut(FaceId),
}

/// What lies across one side of a chamfer's end at a mitred corner: the chamfer (by index)
/// it shares a ridge with, or the support whose plane cuts it there (a chamfer crossing a
/// sharp edge onto a third support, row `PF1297`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Across {
    Ridge(usize),
    Cut(FaceId),
}

/// The chamfers' ends at a mitred corner ([`apex_ends`]): the ridges' end points, and per
/// chamfer the chain of point indices from its rail 0's end to its rail 1's, with what lies
/// across each side.
#[derive(Debug, Clone, PartialEq)]
struct ApexEnds {
    points: Vec<Point3>,
    chains: Vec<(Vec<usize>, Vec<Across>)>,
}

/// Solves where chamfers of one convexity mitre at a vertex `at` of as many edges (row
/// `BL22`): each chamfer's plane runs on until the others cut it. In its plane, the strip
/// between its rails, long both ways, is clipped by every other chamfer's plane to the side
/// away from the vertex (the side its own chamfer keeps, convex or concave alike); what
/// stays of the strip's far side is the chamfer's end, a chain of ridges, each shared with
/// the chamfer that cut it. The points are merged across chamfers within `reach` (four planes
/// through one point, an octahedron's equal apex), a ridge shorter than that dropped.
///
/// At a vertex with sharp edges (`sharp`, each with its direction and two supports; row
/// `PF1297`) the corner is the half-space polytope: the strip is also clipped by each support
/// at the vertex it does not rest on (`faced`: each support's normal into the cone, which is
/// convex), so a chamfer may cross a sharp edge and cut a third support (an [`Across::Cut`]).
/// A rail on a support of a sharp edge may then end on the chamfer or the cut of that edge's
/// other support: where it reaches the sharp edge (within `reach`), or where a cut of its own
/// support ends. Each support's cuts must run as one chain between its boundary near the
/// vertex: rails' ends on it, or points on its sharp edges.
///
/// `None` (the corner is not this closed form) where a plane passes through the vertex, a
/// chain does not run from rail 0 to rail 1 on ridges and cuts alone, a rail is cut first
/// other than as above, an inner point leaves the cone the vertex's edges span (but onto the
/// support cutting it there), a ridge is not met from both of its chamfers, or a support's
/// cuts are not one such chain.
fn apex_ends(
    at: Point3,
    strips: &[Strip],
    faced: &[(FaceId, Vec3)],
    sharp: &[(Vec3, [FaceId; 2])],
    reach: f64,
) -> Option<ApexEnds> {
    let scale = strips
        .iter()
        .flat_map(|s| s.rails.iter().map(|(_, p)| (*p - at).length()))
        .fold(reach, f64::max);
    let long = 1e3 * scale;
    // each plane's side away from the vertex: `side(j, p) >= 0`
    let mut signs = Vec::with_capacity(strips.len());
    for s in strips {
        let (q, n) = s.plane;
        let h = n.dot(at - q);
        if !(h.abs() > 1e-9 * scale) {
            return None;
        }
        signs.push(-h.signum());
    }
    let side = |j: usize, p: Point3| -> Option<f64> {
        let s = strips.get(j)?;
        Some(signs.get(j)? * s.plane.1.dot(p - s.plane.0))
    };
    // the supports a chamfer may cross onto: only beside a sharp edge, each once
    let mut cutting: Vec<(FaceId, Vec3)> = Vec::new();
    if !sharp.is_empty() {
        for &(f, c) in faced {
            if !cutting.iter().any(|(g, _)| *g == f) {
                cutting.push((f, c));
            }
        }
    }
    let on_sharp = |p: Point3, f: FaceId| {
        sharp
            .iter()
            .any(|(b, g)| g.contains(&f) && (p - at).cross(*b).length() <= reach)
    };
    let mut points: Vec<Point3> = Vec::new();
    let mut index = |p: Point3| -> usize {
        if let Some(k) = points.iter().position(|q| (*q - p).length() <= reach) {
            return k;
        }
        points.push(p);
        points.len() - 1
    };
    let mut chains = Vec::with_capacity(strips.len());
    // per chain, its two ends' points with their rails' supports
    let mut ends: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(strips.len());
    for (i, s) in strips.iter().enumerate() {
        let foot = |o: Point3| o + s.dir * s.dir.dot(at - o);
        let [(f0, o0), (f1, o1)] = s.rails;
        let (r0, r1) = (foot(o0), foot(o1));
        let mut poly = vec![
            (r0 + s.dir * long, Side::Rail(0)),
            (r0 - s.dir * long, Side::Far),
            (r1 - s.dir * long, Side::Rail(1)),
            (r1 + s.dir * long, Side::Back),
        ];
        let others = (0..strips.len())
            .filter(|&j| j != i)
            .map(|j| (Side::Ridge(j), j, None))
            .chain(
                cutting
                    .iter()
                    .filter(|(g, _)| *g != f0 && *g != f1)
                    .map(|&(g, c)| (Side::Cut(g), usize::MAX, Some(c))),
            );
        for (label, j, normal) in others {
            let cut_side = |p: Point3| match normal {
                Some(c) => Some(c.dot(p - at)),
                None => side(j, p),
            };
            let mut out = Vec::with_capacity(poly.len() + 1);
            for (k, &(a, lab)) in poly.iter().enumerate() {
                let &(b, _) = poly.get((k + 1) % poly.len())?;
                let (sa, sb) = (cut_side(a)?, cut_side(b)?);
                let cut = || a + (b - a) * (sa / (sa - sb));
                match (sa >= 0.0, sb >= 0.0) {
                    (true, true) => out.push((a, lab)),
                    (true, false) => {
                        out.push((a, lab));
                        out.push((cut(), label));
                    }
                    (false, true) => out.push((cut(), lab)),
                    (false, false) => {}
                }
            }
            poly = out;
        }
        // the chain: from the end of rail 0 to the start of rail 1, on ridges and cuts alone
        let m = poly.len();
        let k0 = poly.iter().position(|(_, l)| *l == Side::Rail(0))?;
        let &(p, mut lab) = poly.get((k0 + 1) % m)?;
        let mut chain = vec![index(p)];
        let mut last = p;
        let mut across = Vec::new();
        let mut step = 1;
        loop {
            match lab {
                Side::Rail(1) => break,
                Side::Ridge(_) | Side::Cut(_) if step < m => {}
                _ => return None,
            }
            step += 1;
            let &(q, next) = poly.get((k0 + step) % m)?;
            last = q;
            let id = index(q);
            if chain.last() != Some(&id) {
                chain.push(id);
                match lab {
                    Side::Ridge(j) => across.push(Across::Ridge(j)),
                    Side::Cut(g) => across.push(Across::Cut(g)),
                    _ => return None,
                }
            }
            lab = next;
        }
        if chain.len() < 2 {
            return None;
        }
        chains.push((chain, across));
        ends.push([(f0, p), (f1, last)]);
    }
    // each support's cuts: (support, from, to) by point index
    let mut cuts: Vec<(FaceId, usize, usize)> = Vec::new();
    for (chain, across) in &chains {
        for (w, a) in chain.windows(2).zip(across) {
            if let (&[x, y], Across::Cut(g)) = (w, a) {
                cuts.push((*g, x, y));
            }
        }
    }
    let cut_end = |k: usize, f: FaceId| cuts.iter().any(|&(g, x, y)| g == f && (x == k || y == k));
    // each rail is cut first by the chamfer sharing its support, or beside a sharp edge by
    // what stands on its other support, reaching the sharp edge or a cut of its own support
    let shares = |j: usize, f: FaceId| {
        strips
            .get(j)
            .is_some_and(|t| t.rails.iter().any(|r| r.0 == f))
    };
    let tol = 1e-9 * scale;
    for ((chain, across), rails) in chains.iter().zip(&ends) {
        let firsts = [
            (across.first(), chain.first(), rails[0]),
            (across.last(), chain.last(), rails[1]),
        ];
        for (a, k, (f, p)) in firsts {
            let (Some(&a), Some(&k)) = (a, k) else {
                return None;
            };
            let beside = |g: FaceId| {
                sharp
                    .iter()
                    .any(|(_, h)| h.contains(&f) && h.contains(&g) && f != g)
            };
            let fine = match a {
                Across::Ridge(j) if shares(j, f) => true,
                Across::Ridge(j) => strips.get(j).is_some_and(|t| {
                    t.rails.iter().any(|r| beside(r.0)) && (on_sharp(p, f) || cut_end(k, f))
                }),
                Across::Cut(g) => beside(g) && on_sharp(p, f),
            };
            if !fine {
                return None;
            }
        }
    }
    // inner points inside the cone (but on the support cutting there); each ridge met from
    // both its chamfers
    let mut ridges: Vec<(usize, usize, usize, usize)> = Vec::new();
    for (i, (chain, across)) in chains.iter().enumerate() {
        for &k in chain.iter().skip(1).take(chain.len().saturating_sub(2)) {
            let p = *points.get(k)?;
            if !faced
                .iter()
                .all(|&(f, c)| c.dot(p - at) > tol || (cut_end(k, f) && c.dot(p - at) > -reach))
            {
                return None;
            }
        }
        for (w, a) in chain.windows(2).zip(across) {
            let &[x, y] = w else {
                return None;
            };
            if let Across::Ridge(j) = *a {
                ridges.push((i.min(j), i.max(j), x.min(y), x.max(y)));
            }
        }
    }
    ridges.sort_unstable();
    let paired = ridges.len().is_multiple_of(2)
        && ridges.chunks(2).all(|c| matches!(c, [x, y] if x == y))
        && ridges.windows(3).all(|w| !matches!(w, [x, _, z] if x == z));
    // each support's cuts one chain, each of its ends a rail's end on it or on its sharp edge
    let mut faces: Vec<FaceId> = cuts.iter().map(|c| c.0).collect();
    faces.sort_unstable();
    faces.dedup();
    for g in faces {
        let mine: Vec<(usize, usize)> = cuts
            .iter()
            .filter(|c| c.0 == g)
            .map(|c| (c.1, c.2))
            .collect();
        let mut count: Vec<(usize, usize)> = Vec::new();
        for &(x, y) in &mine {
            for k in [x, y] {
                match count.iter_mut().find(|c| c.0 == k) {
                    Some(c) => c.1 += 1,
                    None => count.push((k, 1)),
                }
            }
        }
        let tips: Vec<usize> = count.iter().filter(|c| c.1 == 1).map(|c| c.0).collect();
        let [a, b] = tips.as_slice() else {
            return None;
        };
        if count.iter().any(|c| c.1 > 2) || count.len() != mine.len() + 1 {
            return None;
        }
        let bounds = |k: usize| {
            points.get(k).is_some_and(|&p| {
                on_sharp(p, g)
                    || ends
                        .iter()
                        .flatten()
                        .any(|&(f, q)| f == g && (q - p).length() <= reach)
            })
        };
        if !(bounds(*a) && bounds(*b)) {
            return None;
        }
    }
    paired.then_some(ApexEnds { points, chains })
}

/// The cone the edges `edges` at `v` span: each support's normal into it, the one side of
/// the support every other edge leaves on, with its support: one per edge and support, in
/// edge order. `None` where an edge does not leave strictly inside a support's side (a cone
/// that is not convex, or a support's edges in line).
fn faced_cone(body: &Brep, v: VertexId, edges: &[EdgeId]) -> Option<Vec<(FaceId, Vec3)>> {
    let mut dirs = Vec::with_capacity(edges.len());
    for &e in edges {
        let (a, faces) = away(body, e, v).ok()?;
        dirs.push((e, a, faces));
    }
    let mut out = Vec::with_capacity(edges.len());
    for &(e, a, faces) in &dirs {
        for f in faces {
            let j = beside(body, f, e, v).ok()?;
            let &(_, b, _) = dirs.iter().find(|d| d.0 == j)?;
            let c = a.cross(b).normalized()?.as_vec();
            let rest: Vec<Vec3> = dirs
                .iter()
                .filter(|d| d.0 != e && d.0 != j)
                .map(|d| d.1)
                .collect();
            let sum = rest.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, d| s + *d);
            let c = if c.dot(sum) < 0.0 { -c } else { c };
            if !rest.iter().all(|d| c.dot(*d) > 1e-9) {
                return None;
            }
            out.push((f, c));
        }
    }
    Some(out)
}

/// The mitre's ends at `corner`, from the body: each chamfer's rails at the wedge
/// ([`rails_at`]) on its supports, its plane through them ([`apex_ends`]).
fn apex_route(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<ApexEnds> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body.vertex(v)?.point();
    let mut strips = Vec::with_capacity(blended.len());
    for &e in blended {
        let (a, faces) = away(body, e, v).ok()?;
        let mine = rails_at(body, plan, asks, blended, e, v).ok()?;
        let [first, _] = faces;
        let mut rails = [(first, at); 2];
        for ((slot, face), [d, slope]) in rails.iter_mut().zip(faces).zip(mine.line) {
            if slope != 0.0 {
                return None;
            }
            let w = into_face(body, face, e, v).ok()?;
            *slot = (face, at + w * d);
        }
        let [(_, o0), (_, o1)] = rails;
        let n = a.cross(o1 - o0).normalized()?.as_vec();
        strips.push(Strip {
            dir: a,
            plane: (o0, n),
            rails,
        });
    }
    let res = body.resolution().approx().mm();
    mitre_ends(body, v, at, &strips, blended, res, res)
}

/// Whether plane face `face`'s angle at `v` is reflex (above a half turn): its loop turns
/// right at `v` about the plane's front normal (each loop runs with the face on its left,
/// the outer one counter-clockwise about that normal). `None` where the face is not a
/// plane, its loops pass `v` other than once, an edge there is not a curve, or the loop
/// runs straight on at `v`.
pub(crate) fn reflex_at(body: &Brep, face: FaceId, v: VertexId) -> Option<bool> {
    let f = body.face(face)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let mut found = None;
    for u in f.uses().filter(|u| u.end().id() == v) {
        if found.is_some() {
            return None;
        }
        let arrive = -crate::runout::leaving(body, u.edge().id(), v)?;
        let leave = crate::runout::leaving(body, u.next().edge().id(), v)?;
        let turn = arrive.cross(leave).dot(n);
        if !(turn.abs() > 1e-9) {
            return None;
        }
        found = Some(turn < 0.0);
    }
    found
}

/// The pin's `CONCAVITY_ANGLE_LIMIT_DEG` (`blend/fillet_corner/p1.rs`): a face's corner is
/// concave where the sine of its angle is below minus this many degrees, read in radians as
/// the pin compares it.
const CONCAVITY_LIMIT_DEG: f64 = 2.0;

/// Whether the turn at `v` of the faces at `[a, b]` is the pin's concave corner of a bevel
/// (`adjust_topology_nx2`'s test before its `adjust_concave_corner_topology`, the fork's
/// WR-644; row `PF5738`): `v` has three edges, the two rounded ones and one other, and the
/// support the two rounds share has a concave corner at `v` between the two rounded edges
/// (the pin's `check_face_complimentary_corner_concavity`): its angle there is past a half
/// turn by more than [`CONCAVITY_LIMIT_DEG`]. The angle's sine is read off the face's loop at
/// `v` about the support's normal there, as [`reflex_at`] reads a plane's: the loop arriving
/// along one rounded edge and leaving along the other turns right by it. `false` where the
/// vertex has other edges, the two share no support, or the loop or the normal cannot be read.
///
/// # Errors
///
/// [`CornerError::Faces`] where a face at `a` or `b` is missing.
fn concave_support_corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    if !plan
        .corner(v)
        .is_some_and(|c| c.blended().len() == 2 && c.others().len() == 1)
    {
        return Ok(false);
    }
    let edges = [face_at(all, a)?.edge, face_at(all, b)?.edge];
    let on_b: Vec<FaceId> = face_at(all, b)?.rails.iter().map(|r| r.face).collect();
    let Some(shared) = face_at(all, a)?
        .rails
        .iter()
        .map(|r| r.face)
        .find(|f| on_b.contains(f))
    else {
        return Ok(false);
    };
    match concave_turn(body, shared, v, edges, budget, stop) {
        Ok(turn) => Ok(turn.is_some()),
        Err(TraceError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(_) => Err(CornerError::Stopped),
    }
}

/// The pin's concave corner of support `face` at `v` between edges `edges`
/// (`check_face_complimentary_corner_concavity`, `blend/fillet_corner/p1.rs`): the face's
/// normal there and the loop's unit directions arriving along one of the edges and leaving
/// along the other, where the loop turns right between them by more than
/// [`CONCAVITY_LIMIT_DEG`] (its angle's sine read in radians, as the pin compares it).
/// `None` where it does not, or the loop or the normal cannot be read.
///
/// # Errors
///
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`] from the vertex's inversion onto
/// the face; no other.
pub(crate) fn concave_turn(
    body: &Brep,
    face: FaceId,
    v: VertexId,
    edges: [EdgeId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ConcaveTurn>, TraceError> {
    let (Some(f), Some(at)) = (body.face(face), body.vertex(v).map(scx_brep::Vertex::point)) else {
        return Ok(None);
    };
    let uv = match f.surface().invert(at, None, None, budget, stop) {
        Ok(uv) => uv,
        Err(e) => return crate::closed::surface_err(e).map_or(Ok(None), Err),
    };
    let Some(n) = f
        .surface()
        .normal(uv.into_foot().at, [Approach::Above; 2])
        .map(Vec3::from)
    else {
        return Ok(None);
    };
    let mut found = None;
    for u in f.uses().filter(|u| u.end().id() == v) {
        let (x, y) = (u.edge().id(), u.next().edge().id());
        if !(edges.contains(&x) && edges.contains(&y) && x != y) {
            continue;
        }
        let (Some(arrive), Some(leave)) = (
            crate::runout::leaving(body, x, v).map(|d| -d),
            crate::runout::leaving(body, y, v),
        ) else {
            return Ok(None);
        };
        found = Some(ConcaveTurn {
            normal: n,
            arrive: (x, arrive),
            leave: (y, leave),
        });
    }
    Ok(found.filter(|t| t.arrive.1.cross(t.leave.1).dot(n) < -CONCAVITY_LIMIT_DEG.to_radians()))
}

/// A support's concave corner between two blended edges ([`concave_turn`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct ConcaveTurn {
    /// The support's normal at the vertex.
    pub(crate) normal: Vec3,
    /// The edge the face's loop arrives along, and its unit direction into the vertex.
    pub(crate) arrive: (EdgeId, Vec3),
    /// The edge it leaves along, and its unit direction away from the vertex.
    pub(crate) leave: (EdgeId, Vec3),
}

/// The unit direction into `face` from line edge `e`, square to it at its end `v`: towards
/// the face's other edge at `v` where the face's angle there is below a half turn, away from
/// it where the angle is reflex ([`reflex_at`]; the pin's `chamfer_planes_at`, #23136), the
/// face then lying on the far side of the edge's line from the other edge. Where the other
/// edge runs straight on from `e` (a plane face's angle of a half turn at `v`, as a support
/// whose side edge continues the blended edge, row `PF1300`), the direction is the face's
/// normal crossed with the loop's way along the two, the face lying to the loop's left.
pub(crate) fn into_face(
    body: &Brep,
    face: FaceId,
    e: EdgeId,
    v: VertexId,
) -> Result<Vec3, SetbackError> {
    let (a, _) = away(body, e, v)?;
    let (b, _) = away(body, beside(body, face, e, v)?, v)?;
    let Some(w) = (b - a * b.dot(a)).normalized() else {
        return straight_into(body, face, a, v).ok_or(SetbackError::FaceCorner { face });
    };
    let w = w.as_vec();
    Ok(if reflex_at(body, face, v) == Some(true) {
        -w
    } else {
        w
    })
}

/// The unit direction into plane `face` square to `a` (a line's direction away from `v`)
/// where the face's two edges at `v` run straight on through it ([`into_face`]): the face's
/// normal crossed with the way its loop arrives at `v`, the face to the loop's left, as
/// [`reflex_at`] reads the loop. `None` for a face that is no plane, or no one loop arrives at
/// `v` along `a`'s line.
fn straight_into(body: &Brep, face: FaceId, a: Vec3, v: VertexId) -> Option<Vec3> {
    let f = body.face(face)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let mut found = None;
    for u in f.uses().filter(|u| u.end().id() == v) {
        if found.is_some() {
            return None;
        }
        let arrive = -crate::runout::leaving(body, u.edge().id(), v)?;
        // the edge lies along `a`'s line, by the bound [`reflex_at`] reads a straight turn by
        if arrive.cross(a).length() > 1e-9 {
            return None;
        }
        found = n
            .cross(arrive)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec);
    }
    found
}

/// Solves where three chamfers of both convexities mitre at a vertex `at` of three edges
/// (row `BL22b`, the pin's #23136 mitre): one face's angle at the vertex is reflex (`reflex`,
/// the face between the two chamfers of one convexity, the pair; the third is the odd one).
/// The corner is the odd chamfer's wedge added (or taken off) and the pair's taken off (or
/// added), the pair's planes running on over the odd one's wedge until all three meet in
/// one point `M`; the mitre is the three lines from the rails' crossing on each support to
/// `M`, each chamfer's chain its two crossings and `M`. It exists where (the pin's
/// `MitreForms` of both convexities, each strictly by more than `gate`): `M` is on the
/// odd chamfer's side of each of its supports (between its rails), on the pair's side of
/// the reflex face, and each crossing lies on the vertex's side of the third chamfer's
/// plane (the line of the pair is a crease of the other convexity, so the opposite sign to
/// [`apex_ends`]'s). `M` lies past the pair's rails on the odd chamfer's supports: their
/// planes run on there, which is no test. `None` where it does not exist, the planes do
/// not meet in one point, a rail lies in a support it does not touch, or two of the points
/// lie within `reach`.
fn mixed_ends(
    at: Point3,
    strips: &[Strip],
    supports: &[(FaceId, Vec3)],
    reflex: FaceId,
    gate: f64,
    reach: f64,
) -> Option<ApexEnds> {
    let [s0, s1, s2] = strips else {
        return None;
    };
    let rows = [s0.plane.1, s1.plane.1, s2.plane.1];
    let h = |s: &Strip| s.plane.1.dot(s.plane.0 - at);
    let m = at + solve3_rows(rows, Vec3::new(h(s0), h(s1), h(s2)))?;
    let on = |s: &Strip, f: FaceId| s.rails.iter().find(|r| r.0 == f).map(|r| r.1);
    let other = |i: usize, f: FaceId| {
        (0..3).find(|&j| j != i && strips.get(j).is_some_and(|s| on(s, f).is_some()))
    };
    let normal = |f: FaceId| supports.iter().find(|(g, _)| *g == f).map(|(_, n)| *n);
    // `p` strictly on the side of support `f` (through the vertex) that `by` lies on
    let beside_of = |f: FaceId, p: Point3, by: Point3| -> Option<bool> {
        let n = normal(f)?;
        let lean = n.dot(by - at);
        let scale = (by - at).length();
        (lean.abs() > 1e-9 * scale).then(|| n.dot(p - at) * lean.signum() > gate)
    };
    // the pair: the chamfers with a rail on the reflex face; the odd one has none
    let odd = (0..3).find(|&i| strips.get(i).is_some_and(|s| on(s, reflex).is_none()))?;
    let pair: Vec<usize> = (0..3).filter(|&i| i != odd).collect();
    let [(fa, oa), (fb, ob)] = strips.get(odd)?.rails;
    let mut holds = beside_of(fa, m, ob)? && beside_of(fb, m, oa)?;
    for &i in &pair {
        let s = strips.get(i)?;
        let (_, rest) = *s.rails.iter().find(|r| r.0 != reflex)?;
        holds &= beside_of(reflex, m, rest)?;
    }
    // each support's crossing: the rail of one of its chamfers where the other's plane cuts it
    let mut faces: Vec<FaceId> = Vec::with_capacity(3);
    let mut points: Vec<Point3> = Vec::with_capacity(4);
    for (i, s) in strips.iter().enumerate() {
        for (f, o) in s.rails {
            if faces.contains(&f) {
                continue;
            }
            let j = other(i, f)?;
            let t = strips.get(j)?;
            let along = t.plane.1.dot(s.dir);
            if !(along.abs() > 1e-12) {
                return None;
            }
            let x = o + s.dir * (t.plane.1.dot(t.plane.0 - o) / along);
            // the third chamfer's plane: the crossing on the vertex's side of it
            let k = (0..3).find(|&k| k != i && k != j)?;
            let (q, n) = strips.get(k)?.plane;
            let side = n.dot(at - q);
            if !(side.abs() > 0.0) {
                return None;
            }
            holds &= n.dot(x - q) * side.signum() > gate;
            faces.push(f);
            points.push(x);
        }
    }
    if !holds || faces.len() != 3 {
        return None;
    }
    points.push(m);
    for (k, p) in points.iter().enumerate() {
        if points
            .iter()
            .skip(k + 1)
            .any(|q| (*q - *p).length() <= reach)
        {
            return None;
        }
    }
    let mut chains = Vec::with_capacity(3);
    for (i, s) in strips.iter().enumerate() {
        let [(f0, _), (f1, _)] = s.rails;
        let index = |f: FaceId| faces.iter().position(|g| *g == f);
        chains.push((
            vec![index(f0)?, 3, index(f1)?],
            vec![Across::Ridge(other(i, f0)?), Across::Ridge(other(i, f1)?)],
        ));
    }
    Some(ApexEnds { points, chains })
}

/// The mitre's ends at chamfers `strips` at vertex `v` (at `at`) of the edges `edges`: three
/// of both convexities' ([`mixed_ends`]) where three plane supports meet and exactly one's
/// angle at `v` is reflex, else one convexity's ([`apex_ends`]) where the edges span a
/// convex cone. Three edges span a cone whatever their faces, so the reflex face decides:
/// at a vertex of three edges all of one convexity no face's angle is reflex (the solid
/// near it, or its complement, is three half-spaces' meet), and one with a reflex face and
/// curved or more supports is not solved here.
fn mitre_ends(
    body: &Brep,
    v: VertexId,
    at: Point3,
    strips: &[Strip],
    edges: &[EdgeId],
    gate: f64,
    reach: f64,
) -> Option<ApexEnds> {
    let mut supports: Vec<(FaceId, Vec3)> = Vec::with_capacity(strips.len());
    let mut reflex = Vec::with_capacity(1);
    for s in strips {
        for (f, _) in s.rails {
            if supports.iter().any(|(g, _)| *g == f) {
                continue;
            }
            let normal = match body.face(f)?.surface() {
                Surface::Plane(p) => Vec3::from(p.normal(Point2::new(0.0, 0.0))),
                _ => Vec3::new(0.0, 0.0, 0.0),
            };
            supports.push((f, normal));
            if reflex_at(body, f, v) == Some(true) {
                reflex.push(f);
            }
        }
    }
    // a crowded vertex (row PF1297): one sharp edge, its two supports
    let mut all = Vec::with_capacity(edges.len() + 1);
    for e in body.vertex(v)?.edges() {
        if !all.contains(&e.id()) {
            all.push(e.id());
        }
    }
    let sharp: Vec<(Vec3, [FaceId; 2])> = all
        .iter()
        .filter(|e| !edges.contains(e))
        .map(|&e| away(body, e, v).ok())
        .collect::<Option<_>>()?;
    match (strips.len(), supports.len(), reflex.as_slice(), sharp.len()) {
        (3, 3, &[r], 0) => mixed_ends(at, strips, &supports, r, gate, reach),
        (..=3, _, [_, ..], _) | (_, _, _, 3..) => None,
        _ => apex_ends(at, strips, &faced_cone(body, v, &all)?, &sharp, reach),
    }
}

/// Whether the crease trim takes the round of `e` ([`crate::crease::leaves`]): every
/// overflow of the plan is a rail leaving its face or a round wider than its face, the trim
/// takes one, and one is on `e`'s chain. The trim then builds the round continued and cut at
/// its creases, its ends included, before any corner is built here.
fn crease_takes(body: &Brep, plan: &Plan, e: EdgeId) -> bool {
    let Some(mine) = plan
        .chains()
        .iter()
        .position(|c| c.chain().links().iter().any(|l| l.edge() == e))
    else {
        return false;
    };
    crate::crease::leaves(body, plan).is_some()
        && plan.overflows().iter().any(|o| match o {
            Overflow::Off { chain, .. } | Overflow::Leaves { chain, .. } => *chain == mine,
            Overflow::Unsettled { .. } | Overflow::End { .. } | Overflow::Crosses { .. } => false,
        })
}

/// The planned chain holding `e`.
pub(crate) fn planned_of(plan: &Plan, e: EdgeId) -> Option<&crate::Planned> {
    plan.chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == e))
}

pub(crate) fn bend_of(plan: &Plan, e: EdgeId) -> Option<Bend> {
    planned_of(plan, e).map(crate::Planned::bend)
}

/// The ask that blends `e`.
pub(crate) fn ask_of<'a>(plan: &Plan, asks: &'a [BlendAsk], e: EdgeId) -> Option<&'a BlendAsk> {
    planned_of(plan, e).and_then(|c| asks.get(c.ask()))
}

/// The ball's radius of the ask that blends `e`; `None` for a size that is not a ball's.
pub(crate) fn size_of(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> Option<Length> {
    ask_of(plan, asks, e).and_then(|a| a.size.radius())
}

/// Whether `e` is blended by a ball's circular round, the only one the closed corners take.
pub(crate) fn ball_round(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> bool {
    planned_of(plan, e)
        .and_then(|c| asks.get(c.ask()))
        .is_some_and(|a| a.section == Section::Circle && a.size.radius().is_some())
}

/// Whether every round at the corner has one size (to a part in 10^12).
pub(crate) fn equal_sizes(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    let sizes: Option<Vec<f64>> = blended
        .iter()
        .map(|&e| size_of(plan, asks, e).map(Length::mm))
        .collect();
    sizes.is_some_and(|s| {
        s.windows(2)
            .all(|w| matches!(w, [a, b] if (a - b).abs() <= 1e-12 * a.abs().max(b.abs())))
    })
}

/// A suitcase corner at `corner` (row `BL13`): three convex plane rounds on line edges, two
/// of one radius `r` and the third, the returned edge, of radius `R >= 2 r` square to both.
/// The torus the small ball sweeps about the large round's axis meets all three: its outer
/// equator is the large round's section, its meridians the small rounds' sections, and its
/// top circle lies on the small rounds' shared face. `R = 2 r` is the horn torus.
///
/// # Errors
///
/// [`SetbackWhy::SpindleTorus`] where `r < R < 2 r`; [`SetbackWhy::UnequalSizes`] for any
/// other unequal corner (no pair of equal radii, the odd one smaller, a round not a plane
/// round along a line, an edge not square to the others, or concave rounds).
fn suitcase(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<EdgeId, SetbackWhy> {
    let no = SetbackWhy::UnequalSizes;
    let v = corner.vertex();
    let [a, b, c] = *corner.blended() else {
        return Err(no);
    };
    if corner.kind()
        != (CornerKind::Meet {
            bend: Some(Bend::Convex),
        })
    {
        return Err(no);
    }
    let size = |e| size_of(plan, asks, e).map(Length::mm).ok_or(no);
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (sa, sb, sc) = (size(a)?, size(b)?, size(c)?);
    let (big, small, big_r, r) = if same(sa, sb) {
        (c, [a, b], sc, sa)
    } else if same(sa, sc) {
        (b, [a, c], sb, sa)
    } else if same(sb, sc) {
        (a, [b, c], sa, sb)
    } else {
        return Err(no);
    };
    if !(big_r > r) || ![a, b, c].iter().all(|&e| plane_round(body, e)) {
        return Err(no);
    }
    let dir = |e| away(body, e, v).map(|(d, _)| d).map_err(|_| no);
    let ub = dir(big)?;
    for e in small {
        if !(dir(e)?.dot(ub).abs() <= SQUARE) {
            return Err(no);
        }
    }
    if !(big_r >= 2.0 * r) && !same(big_r, 2.0 * r) {
        return Err(SetbackWhy::SpindleTorus);
    }
    Ok(big)
}

/// The shrunk solid's corner at `corner`, a vertex of four or more equal plane rounds of one
/// convexity on line edges and no other edge ([`shrunk_apex`]); `None` where the cone is not
/// convex ([`faced_cone`]).
fn apex_of(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<Apex> {
    let blended = corner.blended();
    let r = size_of(plan, asks, *blended.first()?)?.mm();
    let at = body.vertex(corner.vertex())?.point();
    let floor = RIDGE * body.resolution().approx().mm();
    shrunk_apex(body, corner.vertex(), at, blended, r, floor)
}

/// What the solid shrunk by `r` has where the supports of `edges` meet at `v` (at `at`), a
/// vertex of four or more equal plane rounds (rows `BL29b`, `BL29c`). Rounding every edge is
/// the shrunk solid grown back by `r` (research 80 "`BL29b` as built"), so its corner is a
/// sphere patch about each vertex of the shrunk solid there and a round about each edge:
///
/// - [`Apex::One`]: one point `x` at `r` into the cone from every support, `c · (x - at) =
///   r` for each support's normal `c` into the cone ([`faced_cone`]), solved by least squares
///   and kept where every support's residual is within [`ONE_BALL`] of `r`: one ball;
/// - [`Apex::Ridge`]: four supports whose planes `r` inside meet on one edge longer than
///   `floor`, two balls and a round along that edge ([`ridge`]); one no longer than the
///   approximation tolerance (`floor / RIDGE`) is [`Apex::One`];
/// - [`Apex::Split`]: anything else (more supports whose planes meet on more than one
///   edge, or a ridge between the two lengths).
///
/// `None` where the cone is not convex.
fn shrunk_apex(
    body: &Brep,
    v: VertexId,
    at: Point3,
    edges: &[EdgeId],
    r: f64,
    floor: f64,
) -> Option<Apex> {
    let supports = faced_cone(body, v, edges)?;
    // (sum c c^T) y = r sum c, y = x - v; the matrix is symmetric, so its columns are rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for (_, c) in &supports {
        c0 += *c * c.x;
        c1 += *c * c.y;
        c2 += *c * c.z;
        rhs += *c * r;
    }
    if let Some(y) = solve3([c0, c1, c2], rhs)
        && supports
            .iter()
            .all(|(_, c)| (c.dot(y) - r).abs() <= ONE_BALL * r)
    {
        return Some(Apex::One);
    }
    let mut faces: Vec<(FaceId, Vec3)> = Vec::with_capacity(4);
    for &(f, c) in &supports {
        if !faces.iter().any(|(g, _)| *g == f) {
            faces.push((f, c));
        }
    }
    Some(match ridge(at, &faces, r) {
        Some(ridge) if ridge.span() > floor => Apex::Ridge(ridge),
        // a ridge no longer than the approximation tolerance: one ball at the centres' mean
        // stands within half of it from every inner plane, so the corner is one ball
        Some(ridge) if ridge.span() <= floor / RIDGE => Apex::One,
        _ => Apex::Split,
    })
}

/// The ridge the planes `r` inside four supports (each its face and normal into the cone
/// at `at`) meet on, where they meet on one edge (row `BL29c`): the two
/// supports `pair` whose inner planes cross on a line inside the other two, and on it the
/// two points `centres` where each other support's inner plane cuts it, `third` the
/// support each centre also touches. Every other inner plane must stand beyond `r`
/// (by more than [`ONE_BALL`]) from each centre, so exactly one pair qualifies; `None`
/// where none does (or both).
fn ridge(at: Point3, faces: &[(FaceId, Vec3)], r: f64) -> Option<Ridge> {
    let [s0, s1, s2, s3] = *faces else {
        return None;
    };
    let mut found = None;
    for (p, q, s, t) in [(s0, s1, s2, s3), (s0, s2, s1, s3), (s0, s3, s1, s2)] {
        for (p, q, s, t) in [(p, q, s, t), (s, t, p, q)] {
            let corner = |third: Vec3| solve3_rows([p.1, q.1, third], Vec3::new(r, r, r));
            let (Some(a), Some(b)) = (corner(s.1), corner(t.1)) else {
                continue;
            };
            let beyond = |c: Vec3, y: Vec3| c.dot(y) > r * (1.0 + ONE_BALL);
            if beyond(t.1, a) && beyond(s.1, b) {
                if found.is_some() {
                    return None;
                }
                found = Some(Ridge {
                    pair: [p.0, q.0],
                    third: [s.0, t.0],
                    centres: [at + a, at + b],
                });
            }
        }
    }
    found
}

/// The solution of `m y = rhs`, `m` given by its columns (or, symmetric, its rows), by
/// Cramer's rule; `None` where `m` is singular.
fn solve3([c0, c1, c2]: [Vec3; 3], rhs: Vec3) -> Option<Vec3> {
    let d = c0.dot(c1.cross(c2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    Some(Vec3::new(
        rhs.dot(c1.cross(c2)) / d,
        c0.dot(rhs.cross(c2)) / d,
        c0.dot(c1.cross(rhs)) / d,
    ))
}

/// The solution of `n_i · y = rhs_i` for the rows `n`; `None` where they are dependent.
pub(crate) fn solve3_rows([n0, n1, n2]: [Vec3; 3], rhs: Vec3) -> Option<Vec3> {
    let d = n0.dot(n1.cross(n2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    Some((n1.cross(n2) * rhs.x + n2.cross(n0) * rhs.y + n0.cross(n1) * rhs.z) / d)
}

/// The shrunk solid's corner at a vertex of four or more equal plane rounds ([`shrunk_apex`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Apex {
    /// One point: one ball touches every support (row `BL29b`).
    One,
    /// One edge: two balls and a round along it (row `BL29c`).
    Ridge(Ridge),
    /// More than one edge, or an edge too short to build as a round yet longer than the
    /// approximation tolerance: the setback vertex blend fills the corner (row `BL29c`).
    Split,
}

/// The shrunk solid's one edge at a four-support vertex ([`ridge`]): the supports it lies
/// `r` inside of, the support each end's ball also touches, and its ends (the balls'
/// centres).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Ridge {
    pair: [FaceId; 2],
    third: [FaceId; 2],
    centres: [Point3; 2],
}

impl Ridge {
    /// The ridge's length, between its balls' centres.
    fn span(&self) -> f64 {
        let [a, b] = self.centres;
        (a - b).length()
    }
}

/// The shortest ridge built, as a multiple of the resolution's approximation: a shorter one
/// leaves its round a sliver between vertices the insertion may not tell apart.
const RIDGE: f64 = 100.0;

/// How far, as a part of the radius, a support may stand from the one ball of a corner of
/// four or more rounds ([`shrunk_apex`]): rounding, far under any resolution.
const ONE_BALL: f64 = 1e-9;

/// The cosine below which a suitcase's small edges are square to its large one.
const SQUARE: f64 = 1e-9;

/// One side of a cap at a smooth vertex ([`cap_spokes`]): the support `face`, the rail's
/// foot on it at the vertex, its edge `next` at the vertex besides the round's, and how
/// the spoke lies along that edge ([`SpokeKind`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Spoke {
    pub(crate) face: FaceId,
    pub(crate) foot: Point3,
    /// The spine parameter of the foot.
    pub(crate) t: f64,
    pub(crate) next: EdgeId,
    pub(crate) kind: SpokeKind,
}

impl Spoke {
    /// Whether the spoke runs along its next edge (split there, or the whole of it).
    pub(crate) fn along(&self) -> bool {
        matches!(
            self.kind,
            SpokeKind::Split | SpokeKind::Whole | SpokeKind::Chain { .. }
        )
    }
}

/// How a cap's spoke lies against its support's next edge at the vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum SpokeKind {
    /// The edge leans away from the round: the spoke is a new line on the support from the
    /// foot to the vertex (on a cylinder along the round, its arc in the cap's plane).
    Lean,
    /// The edge is a line from the vertex through the foot and on past it: it is split at
    /// the foot, and its piece to the vertex is the spoke, between the cap and its other
    /// face.
    Split,
    /// The edge is a line from the vertex whose far vertex is the foot (row `BL38c`): the
    /// whole edge is the spoke, between the cap and its other face, and the rail ends on
    /// that vertex. Read only beside a loop's neighbour ([`Next::InLoop`]).
    Whole,
    /// The edge is a line from the vertex toward the foot that ends short of it, `room`
    /// long (row `BL38c`): the size is too large for the support. Read only beside a
    /// loop's neighbour ([`Next::InLoop`]); no cap is built on it.
    Short {
        /// The edge's length, in mm.
        room: f64,
    },
    /// The edge is a line from the vertex toward the foot that ends short of it, at its far
    /// vertex `far`, where the line edge `on` runs on along it through the foot (row
    /// `PF4356`): the short edge and `on`'s piece to the foot are the spoke, the short edge
    /// going and `on` re-ending at the foot. Read only for an end's free cap on a step
    /// ([`Next::Chained`]).
    Chain {
        /// The short edge's far vertex.
        far: VertexId,
        /// The edge on past it through the foot.
        on: EdgeId,
    },
}

/// The least cosine between the edge's direction out through a smooth vertex and a next
/// edge that leans away from the round there (a next edge square to it lies in the cap
/// plane, and is a spoke or crosses the round).
const LEAN: f64 = 1e-9;

/// The largest cosine between a plane cliff's apex line and its shared support's normal
/// (the line lies in the support).
const APEX: f64 = 1e-9;

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), read off the
/// body before anything is written.
#[derive(Debug, Clone)]
pub(crate) struct Cap {
    pub(crate) vertex: VertexId,
    /// The round's edge.
    pub(crate) edge: EdgeId,
    pub(crate) point: Point3,
    /// The spokes, in the run's support order.
    pub(crate) spokes: [Spoke; 2],
    /// The plane through the vertex square to the edge, one holding a support's crease there
    /// ([`smooth_cap`]), or that of the end face `on`, its normal out of the solid.
    pub(crate) plane: Surface,
    /// The plane end face the cap is on (row `PF922`); `None` for the plane square to the
    /// edge.
    pub(crate) on: Option<FaceId>,
    /// The face the cap is built into ([`crate::FaceEnd::Capped`]'s `wall`, row
    /// `PF934`): set only by [`crate::free_cap::two_caps`], on each of two rounds that end
    /// apart whose cap has a flush wall (rows `PF993`, `PF1018`). `None` for every other cap.
    pub(crate) wall: Option<FaceId>,
    /// Its sides: support 0's, turned where support 0's front is the solid's.
    pub(crate) sides: [ShellId; 2],
    /// The proofs owed for retries taken on the way to it, each kind once, for the caller
    /// holding `cx` to note on its operation ([`crate::retried`]): [`Owed::ScxRetry`] where
    /// a spoke's foot is the rail's crossing in the run's spans after [`station_on`]'s moves
    /// did not settle ([`cap_by`], RD50), [`Owed::PinRetry`] where a held cap read a refused
    /// foot as no crease ([`held`], RD19). Empty where none was taken.
    pub(crate) retried: Vec<Owed>,
}

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), its spokes in
/// the run's support order; `None` where no plane cap closes it: a support with
/// no one edge at `v` besides `e` (collapsed edges, a sphere's poles, not counted), or one whose edge leans over the round (the cap would cut
/// it: a held cap, research 80 `BL10` Open), or runs through the foot but is no line or ends
/// short of it.
pub(crate) fn cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    cap_by(body, plan, v, e, Next::One, CapOn::Square)
}

/// The cap of an End at the smooth vertex `v` (row `BL10`, the pin's `make_end_at_smooth_vertex`):
/// [`cap`], on the plane that holds a support's crease leaning over the round where one ends
/// there ([`held`], the pin's `end_cap`).
pub(crate) fn smooth_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    cap_by(body, plan, v, e, Next::One, CapOn::Held)
}

/// The plane a cap lies on ([`cap_by`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum CapOn {
    /// Square to the edge.
    Square,
    /// Square to the edge, or holding a support's crease at the vertex ([`held`]): a smooth
    /// End's.
    Held,
    /// An end face's plane (row `PF922`).
    End(EndPlane),
}

/// The largest sine between a cap's normal and a flush face's ([`runout_cap`]), or the axis
/// of a cylinder it cuts square: a
/// comparison to rounding of directions read from exact data, not a tolerance.
pub(crate) const FLUSH: f64 = 1e-9;

/// The cap of a run-out end at `v` that no end face of two other edges cuts
/// ([`crate::runout::plain_end_face`]):
/// [`cap`]'s plane through the vertex, square to `e`, where a planar face at `v` other than
/// the round's supports lies in that plane, so the round ends flush with it (row PT6, pin
/// `blend_corner::end`'s End at a vertex its round runs out at, built at the vertex: a round
/// past the vertex would leave the material through that face). `None` where an end face
/// cuts it, no cap closes it, or no face is flush with the cap: the round runs on past the
/// vertex there until it leaves the material, which no cap builds.
pub(crate) fn runout_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    if crate::runout::plain_end_face(body, plan, v, e).is_some() {
        return None;
    }
    let c = cap(body, plan, v, e)?;
    let Surface::Plane(p) = &c.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let supports: Vec<FaceId> = c.spokes.iter().map(|s| s.face).collect();
    let flush = body.vertex(v)?.edges().any(|x| {
        x.fins()
            .any(|f| !supports.contains(&f.face) && flush_with(body, f.face, n))
    });
    flush.then_some(c)
}

/// The samples of a side edge the search for its nearest approach to a rail starts from (the
/// pin's `NEAREST_APPROACH_SAMPLES`, `blend_corner::end`).
pub(crate) const NEAREST_APPROACH_SAMPLES: usize = 64;

/// The golden-section steps that refine a nearest approach between two samples (the pin's
/// `END_FACE_SOLVE_STEPS`).
pub(crate) const NEAREST_APPROACH_STEPS: usize = 60;

/// The cap of a run-out end at `v` on its one end face whose rail misses its side edge with
/// the edge nearest the rail at the vertex itself (row PF4311): [`smooth_cap`], the smooth
/// End's cap through the vertex, both rails ending on its plane and its spokes running to
/// the vertex. The pin's `cap_end_whose_rail_misses_side_edge`'s branch for `Q` at the
/// vertex (`blend_corner::end`, `end_cap_surface` the held plane): a rail on its face `F`
/// that ran out at the vertex, crossing no point of `F`'s side
/// edge on the end face `E` (scx's [`crate::runout::crossing`] reads it as
/// [`Missed::NoCrossing`](crate::runout::Missed::NoCrossing)), where that edge leaves the
/// vertex away from the rail (its point nearest the rail, `Q`, is the vertex to the
/// tolerance) and is of the round's convexity, the round's faces not closing there: the round
/// run on past the vertex would never leave the part through `E`, so it is cut by the plane
/// through the vertex as at a smooth vertex. F21's round of 134 on the hole and F20's chamfer:
/// at each end the chamfer-side rail leaves its chamfer onto the next one at the square
/// plane, and the hole's side edge with that next chamfer turns away from the hole-side rail.
/// The nearest approach is read as the pin reads it, by samples of the side edge and a golden
/// section between the nearest one's neighbours, each sample's distance to the rail by its
/// least over the run's span ends refined by a golden section between that one's neighbours
/// (the pin drops the point on its traced rail curve). `None` where any of these fails, or
/// the cap does not close ([`smooth_cap`]) or its spokes do not hold ([`spokes_hold`]).
///
/// perf: 65 side-edge samples, each read against every span end of the run, and two golden
/// sections: once per run-out end with an end face whose rail ran out (not measured apart).
pub(crate) fn missed_side_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    let f = crate::runout::plain_end_face(body, plan, v, e)?;
    let (run, seam) = planned_of(plan, e)?.run_ending(e, v)?;
    if seam.is_some() || run.edge() != e || run.closes().iter().any(Option::is_some) {
        return None;
    }
    let edge = body.edge(e)?;
    let end = usize::from(edge.start().id() != v);
    let point = body.vertex(v)?.point();
    let tol = body.resolution().approx().mm();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    // one rail ran out at this end, the other left its face: where both ran out the pin
    // refuses past the side edges first (`!both_miss`)
    let out = |k: usize| {
        run.ends()
            .get(k)
            .and_then(|x| x.get(end))
            .and_then(|x| match x {
                TraceEnd::RunsOut { t } => Some(*t),
                _ => None,
            })
    };
    if out(0).is_some() == out(1).is_some() {
        return None;
    }
    let t_v = match edge.shape() {
        EdgeShape::Curve { interval, .. } => {
            if end == 0 {
                interval.min()
            } else {
                interval.max()
            }
        }
        EdgeShape::Collapsed => return None,
    };
    let reach = 4.0 * tol + run.bound();
    let mut missed = false;
    for (k, s) in run.blend().supports().iter().enumerate() {
        // a rail that ran out at this end: the pin's rail end looked for on its side edge
        let Some(reached) = out(k) else {
            continue;
        };
        // the pin's last resort: the rail crosses neither its side edge nor its line past the
        // far end (scx's end-face crossing finds none), so the other routes of a run-out end
        // have not taken it (`end_refusal_past_side_edge` found nothing)
        let inner = *run.rails().get(k)?.get(1 - end)?;
        let crossed = crate::runout::crossing(
            body,
            run,
            k,
            f,
            v,
            [t_v, reached, inner],
            reach,
            false,
            &mut budget,
            &stop,
        );
        if crossed.retried.is_some()
            || !matches!(crossed.value, Err(crate::runout::Missed::NoCrossing))
        {
            return None;
        }
        let face = *run.faces().get(k)?;
        let side = body.vertex(v)?.edges().find(|x| {
            x.id() != e && x.fins().any(|g| g.face == face) && x.fins().any(|g| g.face == f)
        })?;
        let EdgeShape::Curve { curve, interval } = side.shape() else {
            return None;
        };
        let rail = |t: f64| s.surface().point(s.rail().point(t));
        let [lo, hi] = run.rails().get(k).copied()?;
        let mut ts: Vec<f64> = run
            .spans()
            .iter()
            .flat_map(scx_surface::blend::RailSpan::t)
            .filter(|t| (lo.min(hi)..=lo.max(hi)).contains(t))
            .collect();
        ts.sort_by(f64::total_cmp);
        ts.dedup();
        if ts.len() < 2 {
            return None;
        }
        // the distance from `p` to the rail: least over the span ends, then a golden section
        // between that end's neighbours
        let gap = |p: Point3| -> f64 {
            let d = |t: f64| (rail(t) - p).length();
            let (i, _) = ts
                .iter()
                .enumerate()
                .map(|(i, &t)| (i, d(t)))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap_or((0, f64::INFINITY));
            let a = ts.get(i.saturating_sub(1)).copied().unwrap_or(lo);
            let b = ts.get(i + 1).copied().unwrap_or(hi);
            golden_least(d, [a, b])
        };
        // Q, the side edge's point nearest the rail: the nearest of the samples, then the
        // golden section between its neighbours
        let (t0, t1) = (interval.min(), interval.max());
        let step = (t1 - t0) / NEAREST_APPROACH_SAMPLES as f64;
        let (best, _) = (0..=NEAREST_APPROACH_SAMPLES)
            .map(|i| {
                let t = (t0 + step * i as f64).min(t1);
                (t, gap(curve.point(t)))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        let at = golden_arg(
            |t| gap(curve.point(t)),
            [(best - step).max(t0), (best + step).min(t1)],
        );
        let q = curve.point(at);
        // the side edge touching the rail (the pin snaps the rail's end there) or nearest it
        // away from the vertex is not this end
        if gap(q) <= tol || q.distance(point) > tol {
            return None;
        }
        // the side edge of the round's convexity (the pin's `same_convexity_edges`), read at
        // the rail's distance from the edge
        let size = (rail(if end == 0 { lo.min(hi) } else { lo.max(hi) }) - point).length();
        let size = size.max(tol);
        let ce = crate::plan::character(body, e, size, &mut budget, &stop).ok()?;
        // not an End of mixed convexity (the pin's `make_nx1_corner_topology`, `mixed`):
        // every rail's side edge on the end face bends as the round does, or its faces meet
        // tangentially at the vertex (`tangent_sides_same_convexity`, which counts that as
        // the round's convexity). Where one does not, the pin seeks the other rail's end on
        // the end face continued (`RailXExtendedEdgeuse`), not on its side edge, and never
        // reaches this branch. A tangency read that fell back (RD18) takes no cap
        for g in run.faces() {
            let side = body.vertex(v)?.edges().find(|x| {
                x.id() != e && x.fins().any(|h| h.face == g) && x.fins().any(|h| h.face == f)
            })?;
            let tangent = tangent_at(body, side.id(), v, &mut budget, &stop).ok()?;
            if tangent.retried.is_some() {
                return None;
            }
            if tangent.value {
                continue;
            }
            let cs = crate::plan::character(body, side.id(), size, &mut budget, &stop).ok()?;
            if ce != cs {
                return None;
            }
        }
        // the pin's order: the End refused past its side edge's far end, naming the radius
        // whose rail reaches it, comes first; the cap only where that finds nothing
        // (`end_refusal_past_side_edge`, taken on `Ok(None)` only)
        let accuracy = crate::chain::accuracy(body, edge);
        match crate::runout::past_side_fit(body, run, k, f, v, t_v, accuracy, &mut budget, &stop) {
            Ok(None) => {}
            Ok(Some(_)) | Err(_) => return None,
        }
        missed = true;
    }
    if !missed {
        return None;
    }
    smooth_cap(body, plan, v, e).filter(|c| spokes_hold(body, c))
}

/// The golden-section least of `f` over `[a, b]` ([`NEAREST_APPROACH_STEPS`] steps).
fn golden_least(f: impl Fn(f64) -> f64, ab: [f64; 2]) -> f64 {
    f(golden_arg(&f, ab))
}

/// Where the golden section finds `f` least over `[a, b]` ([`NEAREST_APPROACH_STEPS`] steps;
/// the pin's search for a side edge's nearest approach).
fn golden_arg(f: impl Fn(f64) -> f64, [mut lo, mut hi]: [f64; 2]) -> f64 {
    let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut c = hi - gold * (hi - lo);
    let mut d = lo + gold * (hi - lo);
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..NEAREST_APPROACH_STEPS {
        if fc <= fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - gold * (hi - lo);
            fc = f(c);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + gold * (hi - lo);
            fd = f(d);
        }
    }
    if fc <= fd { c } else { d }
}

/// Whether `face` is a plane square to the unit direction `n`.
pub(crate) fn flush_with(body: &Brep, face: FaceId, n: Vec3) -> bool {
    body.face(face).is_some_and(|f| match f.surface() {
        Surface::Plane(q) => {
            n.cross(Vec3::from(q.normal(Point2::new(0.0, 0.0))))
                .length()
                <= FLUSH
        }
        _ => false,
    })
}

/// The end face whose plane `cap`, the free cap of the round of `e` at `v`, lies on, where
/// the round ends there though the cut of both end faces would close it too (row `PF923`):
/// the end face the pin puts its own cap on, which the cap is built into (row `PF934`).
/// `None` where the round does not end so.
///
/// The pin (`make_nx1_corner_topology`, `finish_nx1_end`) asks of each support's edge at the
/// vertex whether it bends as the round's edge does, a smooth one counting as if it did
/// (WR-600). Where one does and the other does not (a cliff), the round is closed on the
/// extended surface of the end face at the cliff's edge, whatever lies at the smooth one: a
/// flat top that runs on into a round past the end of the edge is not cut. With two cliffs
/// the pin closes the round on one of the two end faces, which one by the order of the
/// vertex's edges; here that end is the cut of both faces, or the plane of the squarer one
/// where neither side edge leaves the vertex in the other's end face
/// ([`crate::free_cap::end_plane`], row `PF922`).
pub(crate) fn cliff_face(body: &Brep, plan: &Plan, cap: &Cap) -> Option<FaceId> {
    let corner = plan.corner(cap.vertex)?;
    let supports = cap.spokes.map(|s| s.face);
    let (_, ends) = two_end_faces(body, corner.others(), supports)?;
    // the plan's reading of each side ([`crate::Corner::same_side`])
    let [Some(a), Some(b)] = supports.map(|s| corner.same_side(s)) else {
        return None;
    };
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let [f, g] = ends;
    match [a, b] {
        [true, false] => Some(g).filter(|&g| flush_with(body, g, n)),
        [false, true] => Some(f).filter(|&f| flush_with(body, f, n)),
        _ => None,
    }
}

/// How a cap's spoke finds its support's next edge at the vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Next {
    /// The support's one edge at the vertex besides the round's (row `BL10`); for a smooth
    /// End's cap ([`CapOn::Held`]) where the support passes through the vertex more than
    /// once (not across a seam's vertex, `chain::across_seam_vertex`), the one beside the
    /// round's in its loop, as [`Next::InLoop`] finds it, its spoke kinds still `BL10`'s.
    One,
    /// The edge beside the round's in the support's loop at the vertex: the edge that
    /// bounds the same sector of the support there, where the support passes through the
    /// vertex more than once (row `BL38b`).
    InLoop,
    /// [`Next::One`], a short line edge whose far vertex's line edge runs on through the
    /// foot read as one spoke along both ([`SpokeKind::Chain`], row `PF4356`): an end's free
    /// cap on a step ([`crate::free_cap::free_cap`]).
    Chained,
}

/// The edge beside `e` in `face`'s loop at `v`; `None` where `e` is used other than once in
/// the face or its use does not end at `v` on one side only.
fn in_loop(body: &Brep, face: FaceId, v: VertexId, e: EdgeId) -> Option<EdgeId> {
    let f = body.face(face)?;
    let mut found = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| u.record().edge == e);
    let u = found.next()?;
    if found.next().is_some() {
        return None;
    }
    let at_end = u.end().id() == v;
    let at_start = u.start().id() == v;
    let beside = match (at_start, at_end) {
        (false, true) => u.next(),
        (true, false) => u.prev(),
        _ => return None,
    };
    let id = beside.record().edge;
    (id != e).then_some(id)
}

/// A plane end face the cap of a round is put on, in place of the plane square to its edge
/// (row `PF922`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct EndPlane {
    pub(crate) face: FaceId,
    /// Its unit normal, on the side the edge runs out through the vertex.
    pub(crate) out: Vec3,
}

/// The normal, along `out` (the edge `e`'s direction out through its end `v`), of the plane
/// a smooth vertex's cap lies on where a support ends at `v` in a crease that leans over the
/// round (the pin's `end_smooth::end_cap`, tangency-labs/solidcraft#15437): the round ends where
/// its first rail reaches the end of its face. An edge at `v` on a support, other than `e`, is
/// such an end where its faces meet at more than the tolerance over the round's radius (the
/// pin's `is_crease_at`; a tangent end is rolled over), it leaves `v` off `e`'s line by more
/// than the pin's tangency, and leans over the round by more than the tolerance at the rail's
/// distance from `e`; the cap holds the point where the rail meets it. One such end: the plane
/// through it otherwise square to `e`; two: the plane through both. `None` where none, the cap
/// square to `e`. A face whose foot at `v` is refused reads as no crease, as the pin reads
/// it (RD19): the answer is then handed up owing [`Owed::PinRetry`].
/// [`held`] for the plan's stall at the vertex `v` of `run`'s edge (row PF4311): the held
/// cap's unit normal out through `v`, `Some(None)` where the cap is square to the edge;
/// `None` where the edge's direction there is not read or a foot was refused (a read the
/// plan does not settle on).
#[allow(clippy::option_option)] // none read / square cap / the cap's normal
pub(crate) fn held_out(body: &Brep, run: &Run, v: VertexId) -> Option<Option<Vec3>> {
    let out = -crate::runout::leaving(body, run.edge(), v)?;
    let tol = body.resolution().approx().mm();
    let h = held(body, run, run.edge(), v, out, tol);
    h.retried.is_none().then_some(h.value)
}

fn held(
    body: &Brep,
    run: &Run,
    e: EdgeId,
    v: VertexId,
    out: Vec3,
    tol: f64,
) -> Retried<Option<Vec3>> {
    let mut retried = None;
    let value = (|| {
        let point = body.vertex(v)?.point();
        let edge = body.edge(e)?;
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            return None;
        };
        let t = if edge.start().id() == v {
            interval.min()
        } else {
            interval.max()
        };
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let [s0, s1] = run.blend().supports();
        let feet = [s0, s1].map(|s| s.surface().point(s.rail().point(t)));
        // the round's radius at the vertex, and the angle past which a face's end is a crease;
        // the pin's tangency where the section has none
        let crease_sin = match run
            .blend()
            .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
        {
            Ok(st) if st.radius() > 0.0 => fmath::sin((tol / st.radius()).min(FRAC_PI_2)),
            _ => PIN_TANGENCY_SIN,
        };
        let cos = (1.0 - PIN_TANGENCY_SIN * PIN_TANGENCY_SIN).sqrt();
        let onto = -out;
        let mut held: Vec<Vec3> = Vec::new();
        for (k, &face) in run.faces().iter().enumerate() {
            // the rail's distance from the edge at the vertex
            let reach = (*feet.get(k)? - point).length();
            for x in body.vertex(v)?.edges() {
                if x.id() == e || !x.fins().any(|f| f.face == face) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    continue;
                };
                let at = if x.start().id() == v {
                    interval.min()
                } else {
                    interval.max()
                };
                let crease = match crate::chain::read(body, x.id(), at, budget, stop) {
                    Ok(r) => {
                        let [n0, n1] = r.n;
                        n0.cross(n1).length() > crease_sin * n0.length() * n1.length()
                    }
                    // Retry, declared (RD19, PF1205): a face whose foot is refused is read as no
                    // crease, as the pin's `is_crease_at` reads a failed callee as `FALSE`
                    // (`or_false`); the cap is handed up owing [`Owed::PinRetry`]
                    Err(TraceError::NoFoot { .. }) => {
                        retried = Some(Owed::PinRetry);
                        false
                    }
                    // an edge of no two faces, or no curve, has no crease to read (decided by
                    // its topology); the budget is unlimited and the stop never set
                    Err(_) => false,
                };
                if !crease {
                    continue;
                }
                let Some(d) = crate::runout::leaving(body, x.id(), v) else {
                    continue;
                };
                let lean = d.dot(onto);
                // tangent to the edge's line: the edge the round runs on into, or a face's end
                // closing to a cusp, which no rail reaches
                if lean.abs() >= cos {
                    continue;
                }
                // the square plane's trace stays on the face, or the plane holding the end meets
                // it at the rail's distance within the tolerance of the square one
                let side = (1.0 - lean * lean).sqrt();
                if lean <= 0.0 || reach * lean <= tol * side {
                    continue;
                }
                // where the rail meets the face's end: the end at the rail's distance from the edge
                let near = point + d * (reach / side);
                let met = met_on_end(curve, interval, near)?;
                let dir = (met - point).normalized().map_or(d, |u| *u);
                if !held.iter().any(|h| h.cross(dir).length() <= 1e-12) {
                    held.push(dir);
                }
            }
        }
        let tangent = out;
        let through = match held.as_slice() {
            [] => return None,
            [d] => tangent - *d * tangent.dot(*d),
            [d0, d1, ..] => {
                let both = d0.cross(*d1);
                if both.length() <= 1e-12 {
                    tangent - *d0 * tangent.dot(*d0)
                } else {
                    both
                }
            }
        };
        let n = *through.normalized()?;
        Some(if n.dot(out) < 0.0 { -n } else { n })
    })();
    Retried { value, retried }
}

/// Where a rail meets a face's end `curve` over `interval`, from `near`, the point at the
/// rail's distance along the end's line out of the vertex: the end's own nearest point to
/// `near`, as the pin's `edge_closest_point` minimises over the edge's interval, so a point
/// past the end's far vertex meets it there, not on its curve run on (row `PF1507`). `None`
/// where the inversion is refused.
fn met_on_end(curve: &Curve, interval: &Extent1d, near: Point3) -> Option<Point3> {
    let inv = curve.invert(near, Some(interval)).ok()?;
    Some(curve.foot_within(interval, near, inv).point)
}

/// The spine parameter where `rail` crosses the plane through `at` with normal `m`, from the
/// vertex's `t0`, the spine straight and run at `d` ([`straight_rate`]): the parameter moved by the point's distance
/// from the plane along the spine until it comes no nearer (one move for a rail parallel to
/// the spine). `None` where it does not come within `tol` of the plane.
fn station_on(
    rail: impl Fn(f64) -> Point3,
    (at, m): (Point3, Vec3),
    t0: f64,
    d: Vec3,
    tol: f64,
) -> Option<f64> {
    let rate = d.dot(m);
    let off = |t: f64| (rail(t) - at).dot(m);
    let (mut t, mut left) = (t0, off(t0));
    for _ in 0..STATION_STEPS {
        let next = t - left / rate;
        let now = off(next);
        if !(now.abs() < left.abs()) {
            break;
        }
        (t, left) = (next, now);
    }
    (left.abs() <= tol).then_some(t)
}

/// How far a straight edge runs per unit of its parameter: a line's direction, or the chord
/// of a NURBS curve proved within `tol` of a line ([`crate::flat::line_of`]) over the length
/// of its interval. `None` for any other curve.
pub(crate) fn straight_rate(curve: &Curve, interval: Extent1d, tol: f64) -> Option<Vec3> {
    if let Curve::Line(l) = curve {
        return Some(l.direction());
    }
    crate::flat::line_of(curve, interval, tol)?;
    let chord = curve.point(interval.max()) - curve.point(interval.min());
    Some(chord * (1.0 / interval.length()))
}

/// The most work [`curved_in_plane`] may take to find the foot on the next edge.
const IN_PLANE_WORK: u64 = 100_000;

/// Whether a curved next edge `nc` (over `ni`, at the vertex at `nt`) that leaves the vertex
/// along the cap's plane through `point` square to `m` lies in that plane up to the rail's
/// foot, so that the spoke on its face is a piece of it (the pin's `side_edge_in_cap`, the
/// cap edge `SM_FE_ON_EDGE`): `Some(true)` where the edge runs on past the foot
/// ([`SpokeKind::Split`]), `Some(false)` where the foot is its far end ([`SpokeKind::Whole`]),
/// `None` where the edge misses the foot or is not proved in the plane between
/// ([`proved_in_plane`]).
fn curved_in_plane(
    nc: &Curve,
    ni: Extent1d,
    nt: f64,
    foot: Point3,
    point: Point3,
    m: Vec3,
    tol: f64,
) -> Option<bool> {
    let (mut budget, stop) = (Budget::new(IN_PLANE_WORK), Stop::new());
    let i = nc.invert_within(foot, Some(&ni), &mut budget, &stop).ok()?;
    // the foot on the edge itself: one past its end (or a turn round) is the nearer end's
    // (row `PF1492`), so an edge that stops short of the foot misses it
    let f = nc.foot_within(&ni, foot, i);
    if f.distance > tol {
        return None;
    }
    let tf = f.at;
    let over = Extent1d::new(nt.min(tf), nt.max(tf))?;
    if !proved_in_plane(nc, over, point, m, tol) {
        return None;
    }
    let far = if (nt - ni.min()).abs() < (nt - ni.max()).abs() {
        ni.max()
    } else {
        ni.min()
    };
    let room = (nc.point(far) - foot).length();
    Some(room > tol)
}

/// Whether every point of `curve` over `over` is proved within `tol` of the plane through
/// `point` square to `m`. A line by its two ends (the distance is affine along it); a circle
/// or ellipse in a frame of normal `n` by its centre's distance plus its larger semi-axis
/// times `|n x m|`, which bounds how far any point of it leans off the plane past the
/// centre; a NURBS curve with positive weights by its control points over `over`
/// ([`scx_nurbs::NurbsCurve::trimmed`]), whose convex hull holds that piece. Any other kind
/// proves nothing.
fn proved_in_plane(curve: &Curve, over: Extent1d, point: Point3, m: Vec3, tol: f64) -> bool {
    let len = m.length();
    if !(len > 0.0 && len.is_finite()) {
        return false;
    }
    let m = m / len;
    let off = |p: Point3| (p - point).dot(m).abs();
    let conic = |frame: &Frame, semi: f64| {
        let n = Vec3::from(frame.z());
        off(frame.origin()) + semi * n.cross(m).length() <= tol
    };
    match curve {
        Curve::Line(_) => {
            off(curve.point(over.min())) <= tol && off(curve.point(over.max())) <= tol
        }
        Curve::Circle(c) => conic(c.frame(), c.radius().mm()),
        Curve::Ellipse(e) => conic(e.frame(), e.semi_x().mm().max(e.semi_y().mm())),
        Curve::Nurbs(n) => {
            if n.weights()
                .is_some_and(|w| w.iter().any(|w| w.is_nan() || *w <= 0.0))
            {
                return false;
            }
            n.trimmed(over).is_ok_and(|piece| {
                piece
                    .points()
                    .iter()
                    .all(|p| off(Point3::new(p[0], p[1], p[2])) <= tol)
            })
        }
        _ => false,
    }
}

/// Where [`station_on`]'s moves do not settle (row `PF1087`: on a centre-curve spine the rail
/// on a convex round crosses the End's plane well back along the run's extension, some 60
/// degrees round the round from the vertex, and the plane's distance is not monotone on the
/// way): the crossing of the plane through `at` with normal `m` in the run's `spans` nearest
/// the vertex's `t0`, bracketed by a span whose ends lie on either side and refined in it by
/// regula falsi (Illinois). The spans are the march's own certified steps, so a crossing
/// shows as a change of side between two span ends. `None` where no span brackets one or the
/// refinement does not come within `tol`.
pub(crate) fn crossing_in_spans(
    rail: impl Fn(f64) -> Point3,
    plane: (Point3, Vec3),
    t0: f64,
    spans: &[scx_surface::blend::RailSpan],
    tol: f64,
) -> Option<f64> {
    crossing_refined(
        rail,
        plane,
        t0,
        spans.iter().map(scx_surface::blend::RailSpan::t),
        tol,
        false,
    )
}

/// [`crossing_in_spans`] refined until the bracket stops shrinking, not only until the rail
/// comes within `tol` of the plane: the crossing to rounding, where the rail's end at it must
/// lie on the plane as a face's vertex does (row SD8: the cone wall's caps on the end faces'
/// planes, whose sections run to the rails' ends). `None` where no span brackets one or the
/// settled end is not within `tol`.
pub(crate) fn crossing_settled(
    rail: impl Fn(f64) -> Point3,
    plane: (Point3, Vec3),
    t0: f64,
    spans: &[scx_surface::blend::RailSpan],
    tol: f64,
) -> Option<f64> {
    crossing_refined(
        rail,
        plane,
        t0,
        spans.iter().map(scx_surface::blend::RailSpan::t),
        tol,
        true,
    )
}

/// [`crossing_in_spans`] and [`crossing_settled`] over the spans' spine parameters `spans`:
/// the first end within `tol`, or (`settle`) the end nearer the plane once the bracket no
/// longer shrinks.
fn crossing_refined(
    rail: impl Fn(f64) -> Point3,
    (at, m): (Point3, Vec3),
    t0: f64,
    spans: impl IntoIterator<Item = [f64; 2]>,
    tol: f64,
    settle: bool,
) -> Option<f64> {
    let off = |t: f64| (rail(t) - at).dot(m);
    let gap = |[a, b]: [f64; 2]| {
        if t0 < a {
            a - t0
        } else if t0 > b {
            t0 - b
        } else {
            0.0
        }
    };
    let [mut a, mut b] = spans
        .into_iter()
        .filter(|&[a, b]| off(a) * off(b) <= 0.0)
        .min_by(|x, y| gap(*x).total_cmp(&gap(*y)))?;
    let (mut fa, mut fb) = (off(a), off(b));
    // a bisection halves the bracket each move: a double's 52 bits and more settle it
    for _ in 0..2 * STATION_STEPS {
        if !settle && fa.abs() <= tol {
            return Some(a);
        }
        if fb.abs() <= tol && (!settle || fb == 0.0) {
            return Some(b);
        }
        let c = if fb == fa {
            0.5 * (a + b)
        } else {
            b - fb * (b - a) / (fb - fa)
        };
        let c = if c > a.min(b) && c < a.max(b) {
            c
        } else {
            0.5 * (a + b)
        };
        // the bracket is two neighbouring doubles: settled
        if settle && (c == a || c == b) {
            break;
        }
        let fc = off(c);
        if fc * fb < 0.0 {
            (a, fa) = (b, fb);
        } else {
            fa *= 0.5;
        }
        (b, fb) = (c, fc);
    }
    if !settle {
        return None;
    }
    // the Illinois step halves `fa`: the ends' own distances decide
    let (da, db) = (off(a).abs(), off(b).abs());
    let near = if da < db { (a, da) } else { (b, db) };
    (near.1 <= tol).then_some(near.0)
}

/// How an open end whose free edges leave the vertex's section is ended ([`open_end`]).
#[derive(Clone, Copy, Debug)]
pub(crate) enum OpenEnd {
    /// Both free edges on one plane (row `BCE3-1`): the round cut by that plane, and each
    /// rail's spine parameter where it crosses it.
    Cut(Frame, [f64; 2]),
    /// On no one plane (row `BCE5-1`, the pin's `calc_fillet_end_with_lookup`): the pin's uv
    /// conic or Hermite between the rails' crossings of their free edges. Each rail's spine
    /// parameter there, and its free edge's unit tangent there, pointing along the edge
    /// toward the vertex.
    Hermite([f64; 2], [Vec3; 2]),
}

impl OpenEnd {
    /// Each rail's spine parameter where it ends.
    pub(crate) const fn ts(&self) -> [f64; 2] {
        match self {
            Self::Cut(_, ts) | Self::Hermite(ts, _) => *ts,
        }
    }
}

/// The end of an open end whose free edges leave the vertex's section: at the open vertex
/// `v` of `run`'s edge `e` ([`crate::EndKind::Open`]), each support's one free edge there (an
/// edge of one fin, on that support). The route is decided once, from the edges:
///
/// - both edges proved within `tol` of one plane ([`scx_curve::plane_of`]), as the edges a
///   planar cap left when it was taken off (row `BCE3-1`, the pin's `calc_fillet_end` where
///   its end curve is planar): the round cut by that plane is the end. Its ends are the
///   rails' crossings of the plane, which lie on the free edges, and it leaves each there
///   along its free edge, since the round is tangent to its support along the rail
///   ([`OpenEnd::Cut`]). The pin's own end there is its uv curve, off the plane
///   (`docs/12-solidcore-bugs.md`, `open-end-off-its-cap-plane`).
/// - on no one plane (row `BCE5-1`): the pin's end, its uv conic or Hermite between the
///   rails' crossings of their free edges ([`OpenEnd::Hermite`]). Each rail's crossing is the
///   root of its side of the free edge ([`crate::runout::across`]), the pin's fillet vertex
///   on its side edge: sought past the vertex's section out to where the trace stopped,
///   then back toward the spine's middle.
///
/// `None` where a support has no one free edge at `v`, the plane test is not decided, a rail
/// does not cross the plane, or a rail's crossing of its free edge is not found there.
///
/// # Errors
///
/// [`GeomError::Exhausted`](crate::GeomError::Exhausted) and
/// [`GeomError::Stopped`](crate::GeomError::Stopped).
pub(crate) fn open_end(
    body: &Brep,
    run: &Run,
    (e, v, end): (EdgeId, VertexId, usize),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OpenEnd>, crate::GeomError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let (t, side) = if edge.start().id() == v {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    let mut pieces = Vec::with_capacity(2);
    let mut toward = Vec::with_capacity(2);
    for face in run.faces() {
        let mut free = vertex.edges().filter(|x| {
            x.id() != e && x.fins().nth(1).is_none() && x.fins().any(|f| f.face == face)
        });
        let (Some(x), None) = (free.next(), free.next()) else {
            return Ok(None);
        };
        let Ok((c, [a, b])) = crate::chain::curve_of(body, x.id()) else {
            return Ok(None);
        };
        let Some(over) = Extent1d::new(a, b) else {
            return Ok(None);
        };
        pieces.push((c, over));
        // the edge's parameter runs toward `v` where `v` is its end
        toward.push(if x.end().id() == v { 1.0 } else { -1.0 });
    }
    let Ok(plane) = scx_curve::plane_of::plane_of(&pieces, tol) else {
        return Ok(None);
    };
    let Some(plane) = plane else {
        let mid = 0.5 * (interval.min() + interval.max());
        return hermite_ends(run, (end, t, mid), &pieces, &toward, budget, stop);
    };
    let n = Vec3::from(plane.normal);
    let point = vertex.point();
    let rate = curve.jet::<1>(t, side).d[0];
    let mut ts = [t; 2];
    for (slot, s) in ts.iter_mut().zip(run.blend().supports()) {
        let rail = |t: f64| s.surface().point(s.rail().point(t));
        let Some(at) = station_on(rail, (point, n), t, rate, tol) else {
            return Ok(None);
        };
        *slot = at;
    }
    let hint = if n.cross(Vec3::X).length() > 0.5 {
        Vec3::X
    } else {
        Vec3::Y
    };
    Ok(Frame::new(point, n, hint).map(|f| OpenEnd::Cut(f, ts)))
}

/// [`OpenEnd::Hermite`] at `run`'s end `end`: each rail's crossing of its free edge
/// (`pieces`, in support order, `toward` the sign that turns each edge's own direction toward
/// the vertex) inside the bracket where its trace left its face, and the edge's tangent there.
fn hermite_ends(
    run: &Run,
    (end, tv, mid): (usize, f64, f64),
    pieces: &[(&Curve, Extent1d)],
    toward: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OpenEnd>, crate::GeomError> {
    let mut ts = [0.0; 2];
    let mut dirs = [Vec3::ZERO; 2];
    let rails = run
        .blend()
        .supports()
        .iter()
        .zip(run.ends())
        .zip(pieces)
        .zip(toward);
    for ((((s, traced), (c, _)), sign), (t, dir)) in rails.zip(ts.iter_mut().zip(&mut dirs)) {
        // a stated search, not a retry: past the vertex first, out to where the trace
        // stopped; then back toward the spine's middle, for a rail that leaves its face short
        // of the vertex's section. Only `NoCrossing` (the side read with one sign at both
        // ends of a bracket, decided) moves on to the next bracket; `Unread` (undecided) and
        // the variants `across` never gives refuse the end. No pin twin: the pin reads the
        // fillet edge's end vertex its trim already made.
        let reached = match traced.get(end) {
            Some(TraceEnd::Boundary { bracket: [_, out] }) => *out,
            Some(TraceEnd::RunsOut { t }) => *t,
            _ => return Ok(None),
        };
        let mut found = None;
        for bracket in [[tv, reached], [mid, tv]] {
            match crate::runout::across(s, c, bracket, budget, stop) {
                Ok(t) => {
                    found = Some(t);
                    break;
                }
                Err(crate::runout::Missed::NoCrossing) => {}
                Err(crate::runout::Missed::Exhausted(x)) => {
                    return Err(crate::GeomError::Exhausted(x));
                }
                Err(crate::runout::Missed::Stopped) => return Err(crate::GeomError::Stopped),
                Err(
                    crate::runout::Missed::Unread
                    | crate::runout::Missed::PastFar(_)
                    | crate::runout::Missed::Crest(_),
                ) => return Ok(None),
            }
        }
        let Some(found) = found else {
            return Ok(None);
        };
        *t = found;
        let p = s.surface().point(s.rail().point(*t));
        // a failed inversion is the step's refusal, not no foot (row `PF1555`)
        let i = crate::foot::on_curve(c.invert_within(p, None, budget, stop))?;
        let foot = i.foot().at;
        let Some(tau) = c.tangent_dir(foot, Approach::Above) else {
            return Ok(None);
        };
        *dir = Vec3::from(tau) * *sign;
    }
    Ok(Some(OpenEnd::Hermite(ts, dirs)))
}

/// Whether the curve `nc`, leaving its vertex at `nt` (from `side`) along a plane square to
/// unit `m`, bends off it to `m`'s side: its second derivative there leans along `m` by more
/// than [`LEAN`] of its length, the second order of the first-order test `lean > LEAN` on its
/// tangent. Either end's parameter direction gives the same second derivative.
fn bends_off(nc: &Curve, nt: f64, side: Approach, m: Vec3) -> bool {
    let d2 = nc.jet::<2>(nt, side).d[1];
    let len = d2.length();
    len.is_finite() && d2.dot(m) > LEAN * len
}

/// The most moves [`station_on`] makes.
const STATION_STEPS: usize = 32;

/// [`cap`], the spokes' next edges found as `next` says, on the plane square to the edge, or
/// on the plane of the end face `on`: each foot is then where its rail crosses that plane,
/// and a spoke leans away by the plane's normal. On the square plane a foot the plane holds
/// at the vertex's parameter stays there; one off it (row `PF973`) is the crossing too.
pub(crate) fn cap_by(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
    next: Next,
    on: CapOn,
) -> Option<Cap> {
    let tol = body.resolution().approx().mm();
    let next_rule = next;
    let cap_on = on;
    // a piece rolled on over a seam to this end (row PF1002) is capped, not the run, and the
    // seam it crossed bounds the round, not the cap
    let (run, seam) = planned_of(plan, e).and_then(|p| p.run_ending(e, v))?;
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let at_start = edge.start().id() == v;
    let (t, side, sign) = if at_start {
        (interval.min(), Approach::Above, -1.0)
    } else {
        (interval.max(), Approach::Below, 1.0)
    };
    // the edge's direction out through the vertex
    let out = Vec3::from(curve.tangent_dir(t, side)?) * sign;
    let point = body.vertex(v)?.point();
    let rate = curve.jet::<1>(t, side).d[0];
    // the proofs owed for the retries taken on the way (the field's docs)
    let mut retried = Vec::new();
    let along = match &on {
        CapOn::Square => None,
        // a crease of a support at the vertex that leans over the round is held by the cap
        // (the pin's `end_cap`), the rails crossing that plane as on a slanted one (PF973)
        CapOn::Held => {
            let h = held(body, run, e, v, out, tol);
            retried.extend(h.retried);
            h.value.map(|m| (m, rate))
        }
        CapOn::End(p) => Some((p.out, straight_rate(curve, *interval, tol)?)),
    };
    // a collapsed edge at the vertex (a sphere's pole, row PF974) has no direction the cap
    // could cut: no spoke runs along it, and it is passed over as the pin's cap edges, the
    // side faces cut by the cap's plane (`calc_end_cap_edges`), pass over every edge there
    let others: Vec<EdgeId> = body
        .vertex(v)?
        .edges()
        .filter(|x| !matches!(x.shape(), EdgeShape::Collapsed))
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e && Some(x) != seam)
        .collect();
    // a run on a centre spine (rows `PF1087`, `PF1144`): its station at the vertex's parameter
    // is the centre curve's normal plane there, not the plane square to the edge, so a rail
    // ends where it crosses that plane, found even where its foot at the vertex's parameter
    // lies within the tolerance of it, as the pin finds an End's rail ends on its plane once
    // the round is made (`c2_trace_to_edge_ends`, row `PF1568`)
    // (a centre spine whose plane there is the edge's, a roll-on piece's to the End, holds
    // its feet as the edge's own does)
    let spine = run.blend().spine();
    let centre = spine.single() != Some(curve)
        && spine
            .tangent_dir(t, side)
            .is_none_or(|d| Vec3::from(d).cross(out).length() > FLUSH);
    let mut spokes = Vec::with_capacity(2);
    for (k, (s, face)) in run.blend().supports().iter().zip(run.faces()).enumerate() {
        let rail = |t: f64| s.surface().point(s.rail().point(t));
        // row PF4311: a rail whose trace runs out (a limit point of the sections past the
        // edge's end, [`TraceEnd::RunsOut`]) with its end on the cap's plane ends there: the
        // plane holds the rail's last point, where the rail reaches its face's corner (F21's
        // round of 132 at V88, its rail on F54 at F54's corner with the next chamfer), as the
        // pin's End finds its rail ends on its plane (`create_end_cap_patch`)
        let plane_n = along.map_or(out, |(m, _)| m);
        let ran_out = run.ends().get(k).and_then(|ends| {
            ends.iter()
                .filter_map(|x| match x {
                    TraceEnd::RunsOut { t: te } => Some(*te),
                    _ => None,
                })
                .filter(|&te| (rail(te) - point).dot(plane_n).abs() <= tol)
                .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
        });
        let t = match along {
            _ if let Some(te) = ran_out => te,
            // on the plane square to the edge, where the round's section at the vertex leans
            // off it (a cylinder that runs on at a slant, row PF973), the rail's crossing of
            // it, the spine run at its rate there; a foot the plane holds stays at the vertex
            None if !centre && (rail(t) - point).dot(out).abs() <= tol => t,
            None => station_on(rail, (point, out), t, rate, tol).or_else(|| {
                // Retry, declared (RD50, PF1205; scx's own, [`Owed::ScxRetry`]): where the
                // moves do not settle, the crossing in the run's spans (row PF1087)
                retried.push(Owed::ScxRetry);
                crossing_in_spans(rail, (point, out), t, run.spans(), tol)
            })?,
            Some((m, d)) => station_on(rail, (point, m), t, d, tol).or_else(|| {
                // Retry, declared (RD50, PF1205; scx's own, [`Owed::ScxRetry`]), as above
                retried.push(Owed::ScxRetry);
                crossing_in_spans(rail, (point, m), t, run.spans(), tol)
            })?,
        };
        let foot = rail(t);
        let w = foot - point;
        let d = w.length();
        let on: Vec<EdgeId> = match next {
            Next::One | Next::Chained => {
                let mut on: Vec<EdgeId> = others
                    .iter()
                    .copied()
                    .filter(|&x| {
                        body.edge(x)
                            .is_some_and(|g| g.fins().any(|f| f.face == face))
                    })
                    .collect();
                // a smooth End's support passing through the vertex more than once: the pin
                // cuts it by the cap's plane whatever its edges (`make_end_at_smooth_vertex`,
                // `calc_end_cap_edges`), so the spoke lies in the sector the rail is on, the one
                // the round's edge bounds, whose other edge is the one beside it in the loop.
                // Not where the edge runs on across a seam's vertex (a support's own seam is
                // its second pass there): the pin builds no cap there (`calc_end_edge_geom`'s
                // `runs_on_across_seam`, #2864), and neither is one built here
                if on.len() > 1
                    && matches!(cap_on, CapOn::Held)
                    // (an edge missing from the body gives no cap, as main's `None`: not a
                    // fallback, the same answer either way)
                    && crate::chain::across_seam_vertex(body, e, v).ok()?.is_none()
                {
                    on.retain(|&x| in_loop(body, face, v, e) == Some(x));
                }
                on
            }
            Next::InLoop => in_loop(body, face, v, e).into_iter().collect(),
        };
        let [next] = on.as_slice() else {
            return None;
        };
        let g = body.edge(*next)?;
        let EdgeShape::Curve {
            curve: nc,
            interval: ni,
        } = g.shape()
        else {
            return None;
        };
        let (nt, nside, nsign) = if g.start().id() == v {
            (ni.min(), Approach::Above, 1.0)
        } else {
            (ni.max(), Approach::Below, -1.0)
        };
        let tau = Vec3::from(nc.tangent_dir(nt, nside)?) * nsign;
        let lean = tau.dot(along.map_or(out, |(m, _)| m));
        // along the spoke: the edge's line holds the foot, and reaches past it (split), ends
        // on it (whole) or short of it (row BL38c: short beside a loop's neighbour only, so
        // BL10's and BL14i's caps keep their rule)
        let line = matches!(nc, Curve::Line(_))
            || (along.is_some() && crate::flat::line_of(nc, *ni, tol).is_some());
        let on_line = line && tau.dot(w) > 0.0 && (tau.cross(w)).length() <= tol;
        let len = (g.start().point() - g.end().point()).length();
        let m = along.map_or(out, |(m, _)| m);
        let kind = if on_line && len > d + tol {
            SpokeKind::Split
        } else if on_line && len >= d - tol {
            // the foot is the edge's far vertex: under either rule, the whole edge (a smooth
            // End's support as high as the round, row `PF1855`, #10843: a plate's corner arc
            // rounded at its thickness, its wall rail on the wall's bottom edge)
            SpokeKind::Whole
        } else if on_line && next_rule == Next::InLoop {
            SpokeKind::Short { room: len }
        } else if on_line && next_rule == Next::Chained {
            chain_on(g, v, tau, foot, tol)?
        } else if !line && lean.abs() <= LEAN {
            // a curved next edge along the cap's plane at the vertex (a round's tangent edge
            // across the End): the spoke is its piece where it lies in the plane up to the foot
            match curved_in_plane(nc, *ni, nt, foot, point, m, tol) {
                Some(true) => SpokeKind::Split,
                Some(false) => SpokeKind::Whole,
                // not in the plane: it bends off it, to the side a leaning edge leaves to
                // ([`bends_off`]), and the spoke is the plane's section as for a lean
                None if bends_off(nc, nt, nside, m) => SpokeKind::Lean,
                None => return None,
            }
        } else if lean > LEAN {
            SpokeKind::Lean
        } else {
            return None;
        };
        spokes.push(Spoke {
            face,
            foot,
            t,
            next: *next,
            kind,
        });
    }
    let spokes: [Spoke; 2] = spokes.try_into().ok()?;
    // the solid lies beyond the cap where the round cuts material away (convex), before it
    // where the round fills (concave)
    let out = along.map_or(out, |(m, _)| m);
    let normal = match bend_of(plan, e) {
        Some(Bend::Concave) => out,
        _ => -out,
    };
    let frame = Frame::new(point, normal, spokes[0].foot - point)?;
    let f0 = body.face(spokes[0].face)?;
    let [front, back] = f0.record().sides;
    let sides = if f0.shell(FaceSide::Front).region().is_solid() {
        [back, front]
    } else {
        [front, back]
    };
    Some(Cap {
        vertex: v,
        edge: e,
        point,
        spokes,
        plane: Surface::Plane(Plane::new(frame)),
        on: match on {
            CapOn::End(p) => Some(p.face),
            CapOn::Square | CapOn::Held => None,
        },
        wall: None,
        sides,
        retried: {
            retried.sort();
            retried.dedup();
            retried
        },
    })
}

/// The curve of a cap's spoke from its rail's end `at` to the vertex `point`, and its
/// interval: a line, or on a cylinder that the cap's `plane` cuts, the arc it cuts square to
/// the axis, the ellipse it cuts at a slant (row `PF973`), and a line along a ruling where it
/// holds the axis's direction; on a sphere, the arc of the circle it cuts (row `PF974`); on
/// any other curved `support` (a cone, a torus), the piece of the plane's section of it
/// ([`section_spoke`]). Where that has no piece through both ends the line is off the
/// support, which [`spokes_hold`] refuses.
pub(crate) fn spoke_curve(
    plane: &Surface,
    point: Point3,
    kind: SpokeKind,
    support: &Surface,
    at: Point3,
    res: Resolution,
) -> Option<SpokePiece> {
    // a round's face is read on its exact net, whose points are its own at the same `uv`
    // (row `PF1250`), so a spoke traced on the net has its pcurve on the round
    let net = crate::geom::exact_net(support).map(|(n, _)| n);
    let support = net.as_ref().unwrap_or(support);
    let closed = |(curve, over): (Curve, Extent1d)| SpokePiece {
        curve,
        over,
        traced: None,
        owed: None,
    };
    if let (SpokeKind::Lean, Surface::Cylinder(c), Surface::Plane(p)) = (kind, support, plane) {
        let axis = Vec3::from(c.frame().z());
        let n = Vec3::from(p.frame().z());
        let o = c.frame().origin();
        if axis.cross(n).length() <= FLUSH {
            let centre = o + axis * (point - o).dot(axis);
            return arc(centre, axis, c.radius().mm(), at, point)
                .ok()
                .map(closed);
        }
        // a plane across the axis at a slant cuts the cylinder in an ellipse (row PF973),
        // centred where the plane meets the axis
        let across = axis.dot(n);
        if across.abs() > FLUSH {
            let centre = o + axis * ((point - o).dot(n) / across);
            // the ellipse turned so that its short arc runs from the rail's end to the vertex
            for n in [n, -n] {
                let cut =
                    plane_cut(centre, n, axis, c.radius().mm(), c.frame().x().as_vec()).ok()?;
                let over = cut.arc(at, point).ok()?;
                let start = cut.curve.point(over.min());
                if start.distance(at) < start.distance(point) {
                    return Some(closed((cut.curve, over)));
                }
            }
            return None;
        }
    }
    // a plane cuts a sphere in a circle about the plane's normal, centred at the sphere's
    // centre's foot on the plane (row PF974; the pin's `calc_end_cap_edges` cuts every side
    // face by the cap's plane, here in closed form): the short arc from the rail's end
    if let (SpokeKind::Lean, Surface::Sphere(s), Surface::Plane(p)) = (kind, support, plane) {
        let n = Vec3::from(p.frame().z());
        let o = s.frame().origin();
        let d = (point - o).dot(n);
        let r = s.radius().mm();
        let rho = (r * r - d * d).max(0.0).sqrt();
        return arc(o + n * d, n, rho, at, point).ok().map(closed);
    }
    // another curved support (a cone, a torus): the plane's section of it
    if let (SpokeKind::Lean, Surface::Plane(p)) = (kind, plane)
        && !matches!(
            support,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
        )
        && let Some(found) = section_spoke(p, plane, point, support, at, res)
    {
        return Some(found);
    }
    let line = Line::through(at, point).ok()?;
    Some(closed((Curve::Line(line), Extent1d::new(0.0, 1.0)?)))
}

/// A cap's spoke ([`spoke_curve`]): its curve over `over`, run from the rail's end to the
/// vertex, and, where it is the general intersector's branch ([`section_spoke`]), that
/// branch's pcurve on the support over the same parameter, certified with it to the
/// approximation tolerance on both surfaces (as the rib's cut keeps its own, `geom`'s
/// `cut_pieces`). `traced` is `None` for a closed form, whose pcurves are [`pcurve_of`]'s;
/// the pcurve on the cap's plane is always the plane's closed form.
#[derive(Debug, Clone)]
pub(crate) struct SpokePiece {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    /// The traced pcurve on the support (its exact net for a round, the same `uv`).
    pub(crate) traced: Option<Curve2>,
    /// What the edge made from the spoke owes for a retry its tracing took, `None` where it
    /// took none ([`scx_ssi::general::Traced::owed`]: [`Owed::ScxRetry`] where the branch was
    /// written by the dense cubic after the march's proof of it refused, row PF1216). The
    /// caller holding the operation's `cx` notes it there.
    pub(crate) owed: Option<Owed>,
}

/// `e` met with `domain`'s bounded directions (a periodic or open one is left as it is);
/// `None` where nothing is left.
fn within_domain(
    e: scx_num::extent2d::Extent2d,
    domain: &scx_num::domain::UvDomain,
) -> Option<scx_num::extent2d::Extent2d> {
    let meet = |lo: f64, hi: f64, d: &scx_num::domain::ParamDomain| match d {
        scx_num::domain::ParamDomain::Bounded(b) => (lo.max(b.min()), hi.min(b.max())),
        _ => (lo, hi),
    };
    let (u0, u1) = meet(e.x_min(), e.x_max(), &domain.u);
    let (v0, v1) = meet(e.y_min(), e.y_max(), &domain.v);
    if !(u0 < u1 && v0 < v1) {
        return None;
    }
    scx_num::extent2d::Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1))
}

/// The most work the general intersector may take for one spoke ([`section_spoke`]).
const SECTION_WORK: u64 = 4_000_000;

/// The spoke where the cap's plane `ps` (`plane`) cuts a curved `support` that has no closed
/// form of [`spoke_curve`]'s own (a cone off its rulings, a torus): the piece of the plane's
/// section of the support from the rail's end `at` to the vertex `point`, as the pin's
/// `calc_end_cap_edges` cuts every side face by the cap's plane. It is the analytic section's
/// closed form where it has one, else the general intersector's branch, certified to the
/// approximation tolerance on both surfaces as the rib's cut is
/// ([`crate::geom`]'s `cut_pieces`). On a closed curve the span is the short one, under a
/// half turn: the arc that leaves the vertex into the face (the pin's `cap_edge_heading`
/// picks it by the face's normal across the plane's). The span is run from `at` to `point`.
/// `None` where no piece runs through both points within the approximation tolerance, or
/// the piece is a line (the chord, which [`spoke_curve`] builds as before).
fn section_spoke(
    plane: &Plane,
    ps: &Surface,
    point: Point3,
    support: &Surface,
    at: Point3,
    res: Resolution,
) -> Option<SpokePiece> {
    let (mut budget, stop) = (Budget::new(SECTION_WORK), Stop::new());
    let near = res.approx().mm();
    let (se, pe) = section_windows(ps, point, support, at, res, &mut budget, &stop)?;
    let fine = Resolution::new(res.approx()).unwrap_or(res);
    let (curves, owed): (Vec<(Curve, Option<Curve2>)>, Option<Owed>) =
        match scx_ssi::analytic::section_by_plane(support, &se, plane, &pe, fine) {
            scx_surface::Closed::Solved(scx_ssi::analytic::Intersection::Pieces {
                curves, ..
            }) => (
                curves
                    .into_iter()
                    .filter(|c| c.near == Length::ZERO)
                    .map(|c| (c.curve, None))
                    .collect(),
                None,
            ),
            scx_surface::Closed::Solved(_) => return None,
            _ => {
                // every branch past the tolerance is dropped (`spoke_traced`), so the
                // intersector leaves such a branch as traced rather than refit it (row SD293)
                let traced = scx_ssi::general::intersect_within(
                    support,
                    &se,
                    ps,
                    &pe,
                    [Accuracy::ZERO; 2],
                    res,
                    res.approx(),
                    &mut budget,
                    &stop,
                )
                .ok()?;
                let within = res.approx();
                // the tracing's own retry (PF1216), owed by the spoke's edge
                let owed = traced.owed;
                let curves = traced
                    .branches
                    .into_iter()
                    .filter(|b| spoke_traced(b, within))
                    .map(|b| {
                        let [on_support, _] = b.pcurves;
                        (Curve::Nurbs(b.curve), Some(on_support))
                    })
                    .collect();
                (curves, owed)
            }
        };
    for (curve, traced) in curves {
        if matches!(curve, Curve::Line(_)) {
            return None;
        }
        let ends = [at, point];
        let mut t = [0.0; 2];
        let mut on = true;
        for (slot, p) in t.iter_mut().zip(ends) {
            match curve.invert_within(p, None, &mut budget, &stop) {
                Ok(i) if i.foot().distance <= near => *slot = i.foot().at,
                _ => on = false,
            }
        }
        if !on {
            continue;
        }
        let [ta, mut tp] = t;
        if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
            let tau = core::f64::consts::TAU;
            tp += tau * ((ta - tp) / tau).round();
        }
        let (curve, over, traced) = if tp >= ta {
            (curve, Extent1d::new(ta, tp), traced)
        } else {
            let back = traced.map(|pc| pc.reversed());
            (curve.reversed(), Extent1d::new(-ta, -tp), back)
        };
        if let Some(over) = over.filter(|o| o.length() > 0.0) {
            return Some(SpokePiece {
                curve,
                over,
                traced,
                owed,
            });
        }
    }
    None
}

/// Whether [`section_spoke`] keeps the general intersector's branch `b`: certified to `within`
/// on both surfaces, where they cross and on each. A crossing branch past it is dropped
/// whether or not it was refitted, which is why the spoke asks
/// [`scx_ssi::general::intersect_within`].
fn spoke_traced(b: &scx_ssi::general::Branch, within: Length) -> bool {
    let c = &b.certificate;
    c.curve.to_surfaces() <= within
        && c.on_surface
            .iter()
            .all(|o| !matches!(o, scx_ssi::general::OnSurface::Within(w) if !(*w <= within)))
}

/// The uv windows [`section_spoke`] traces the cap's plane `ps` across `support` in: about the
/// feet of the rail's end `at` and the vertex `point` on each, the support's taken the short
/// way across a seam and kept inside its bounded parameters. `None` where either point is
/// off either surface by more than the approximation tolerance.
fn section_windows(
    ps: &Surface,
    point: Point3,
    support: &Surface,
    at: Point3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(scx_num::extent2d::Extent2d, scx_num::extent2d::Extent2d)> {
    let near = res.approx().mm();
    let mut foot = |p: Point3| -> Option<(Point2, Point2)> {
        let s = support
            .invert(p, None, None, budget, stop)
            .ok()?
            .into_foot();
        let q = ps.invert(p, None, None, budget, stop).ok()?.into_foot();
        (s.distance <= near && q.distance <= near).then_some((s.at, q.at))
    };
    let (s0, p0) = foot(at)?;
    let (s1, p1) = foot(point)?;
    let mut uv_s = [s0, s1];
    let uv_p = [p0, p1];
    // the second end's uv brought within half a period of the first's, so that the box
    // between them holds the short way across a seam
    let domain = support.domain();
    for (period, pick) in [(domain.u.period(), 0_usize), (domain.v.period(), 1_usize)] {
        if let Some(period) = period {
            let (a, b) = if pick == 0 {
                (uv_s[0].x, &mut uv_s[1].x)
            } else {
                (uv_s[0].y, &mut uv_s[1].y)
            };
            *b += period * ((a - *b) / period).round();
        }
    }
    let boxed = |[a, b]: [Point2; 2], grow: f64| {
        let (lo, hi) = (
            Point2::new(a.x.min(b.x), a.y.min(b.y)),
            Point2::new(a.x.max(b.x), a.y.max(b.y)),
        );
        // as wide across as along (row PF1160): a section between two points of nearly one
        // parameter line bows off that line, out of a box as thin as the points span there
        let wide = grow * (hi.x - lo.x).max(hi.y - lo.y) + 1e-6;
        let pad = scx_num::vector2d::Vec2::new(wide, wide);
        scx_num::extent2d::Extent2d::from_corners(lo - pad, hi + pad)
    };
    // within the support's own bounded parameters (row `PF1250`): the spoke lies on the face,
    // inside them, and a box past a NURBS net's rim has cells the intersector cannot
    // enclose, so it refused the whole pair (the plane square to a round's end at its rim
    // corner, where the section leaves along the rim)
    let se = within_domain(boxed(uv_s, 0.25)?, &domain)?;
    let pe = boxed(uv_p, 1.0)?;
    Some((se, pe))
}

/// The most points [`spoke_holds`] evaluates to prove one spoke on its support: a line or an
/// arc on a plane or a cylinder takes a few.
const SPOKE_WORK: u64 = 4096;

/// Whether each new edge of `cap` is proved on its support ([`spoke_holds`]). A spoke that is
/// a piece of the support's own edge ([`SpokeKind::Split`]) is on it already.
fn spokes_hold(body: &Brep, cap: &Cap) -> bool {
    let res = body.resolution();
    cap.spokes.iter().all(|s| {
        s.along()
            || body.face(s.face).is_some_and(|f| {
                spoke_holds(&cap.plane, cap.point, s.kind, f.surface(), s.foot, res)
            })
    })
}

/// The spoke along the short line edge `g` from `v` (direction `tau`) and on through `foot`
/// along the one line edge at `g`'s far vertex that continues it ([`SpokeKind::Chain`], row
/// `PF4356`): that edge runs on from the far vertex along `tau`, past the foot by more than
/// `tol`. `None` where no one edge so continues it.
fn chain_on(
    g: scx_brep::Edge<'_>,
    v: VertexId,
    tau: Vec3,
    foot: Point3,
    tol: f64,
) -> Option<SpokeKind> {
    let far = if g.start().id() == v {
        g.end()
    } else {
        g.start()
    };
    let at = far.point();
    let mut on = far.edges().filter(|h| h.id() != g.id()).filter(|h| {
        let other = if h.start().id() == far.id() {
            h.end().point()
        } else {
            h.start().point()
        };
        let w = other - at;
        matches!(
            h.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) && w.dot(tau) > (foot - at).dot(tau) + tol
            && w.cross(tau).length() <= tol
    });
    let (Some(h), None) = (on.next(), on.next()) else {
        return None;
    };
    // the foot past the far vertex, on the line
    let w = foot - at;
    (w.dot(tau) > tol && w.cross(tau).length() <= tol).then_some(SpokeKind::Chain {
        far: far.id(),
        on: h.id(),
    })
}

/// Whether the spoke from `foot` to `point` ([`spoke_curve`]) is proved on `support` as the
/// edge it becomes: its ends within the approximation tolerance of both, its gap to it
/// certified within the same all along, rounding counted, and its pcurve there of a closed
/// form ([`pcurve_of`]) that lifts onto it within the same. A line on a plane, a ruling, or
/// the arc or ellipse where the plane cuts a cylinder (row `PF973`); a line's miss from its
/// plane's or ruling's pcurve is affine along it, so the lifting check's samples at its ends
/// bound it. A spoke traced by the general intersector ([`SpokePiece::traced`]) is held by its
/// branch's certificate and pcurves, as the rib's cut is, not checked again (row `PF1250`).
fn spoke_holds(
    plane: &Surface,
    point: Point3,
    kind: SpokeKind,
    support: &Surface,
    foot: Point3,
    res: Resolution,
) -> bool {
    let near = res.approx().mm();
    // a check only: the spoke's edge, and what it owes, are made by the insert
    let Some(SpokePiece {
        curve,
        over,
        traced,
        owed: _,
    }) = spoke_curve(plane, point, kind, support, foot, res)
    else {
        return false;
    };
    let ends = curve.point(over.min()).distance(foot) <= near
        && curve.point(over.max()).distance(point) <= near;
    // a traced branch is held by its own certificate, to the same tolerance on both surfaces,
    // with its pcurves (row `PF1250`); a closed form is checked here
    ends && (traced.is_some()
        || curve_surface_gap(
            &curve,
            &over,
            support,
            Aim::Against(near),
            &mut Budget::new(SPOKE_WORK),
            &Stop::new(),
        )
        .is_ok_and(|g| g.upper() <= near)
            && pcurve_of(&curve, support, over, res).is_ok())
}

/// Whether each rail of `e`'s run that leaves its face at the end away from `v`, where the
/// chain runs on into its next link, has its crossing there read. Beside the tangent edge a cap
/// is cut on, a rail has no crossing, and the plan then reads none of the run's crossings of
/// smooth edges: one at the join is missing too, and with it the section the links meet on.
fn join_read(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> bool {
    let Some((edge, chain)) = body.edge(e).zip(planned_of(plan, e)) else {
        return false;
    };
    let (end, at) = if edge.start().id() == v {
        (1, edge.end().id())
    } else {
        (0, edge.start().id())
    };
    if !matches!(plan.corner(at).map(Corner::kind), Some(CornerKind::Join(_))) {
        return true;
    }
    let runs = chain.trace().map_or(&[][..], crate::Trace::runs);
    runs.iter()
        .zip(chain.leaves())
        .filter(|(run, _)| run.edge() == e)
        .all(|(run, read)| {
            // row PF4846: the first link at a Join across a sharp side edge ends on its own
            // section where its rail crosses that edge, read by the trace itself
            // (`Run::joined_feet`, row PF4403), not by the plan's crossings
            run.joined_feet(at).is_some()
                || run.ends().iter().enumerate().all(|(j, rail)| {
                    !matches!(rail.get(end), Some(TraceEnd::Boundary { .. }))
                        || read.iter().any(|l| l.rail() == j && l.end() == end)
                })
        })
}

/// The faces on `e`, sorted, each once.
fn faces_on(body: &Brep, e: EdgeId) -> Option<Vec<FaceId>> {
    let mut f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    f.sort_unstable();
    f.dedup();
    Some(f)
}

/// Whether a cliff join is the plane cliff this row builds (row `BL12`): two concave rounds
/// sharing one support `S`, each other support `L_i` pinched at the vertex by one plane cliff
/// face `W_i` (the corner's edge between `L_i` and `W_i`), the two cliffs meeting on the
/// corner's third edge, a line in `S`'s plane. Each round runs on onto its cliff and is cut
/// by it; the cuts meet on `S`'s rail where the line, run on, crosses it. The rounds' own
/// conditions (equal ball radii, planes along lines) are checked by [`classify`].
fn plane_cliff(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let ([a, b], others @ [_, _, _]) = (corner.blended(), corner.others()) else {
        return false;
    };
    if a == b
        || [a, b]
            .iter()
            .any(|&&e| bend_of(plan, e) != Some(Bend::Concave))
    {
        return false;
    }
    let (Some(fa), Some(fb)) = (faces_on(body, *a), faces_on(body, *b)) else {
        return false;
    };
    let ([a0, a1], [b0, b1]) = (fa.as_slice(), fb.as_slice()) else {
        return false;
    };
    let shared: Vec<FaceId> = fa.iter().filter(|f| fb.contains(f)).copied().collect();
    let [s] = shared[..] else {
        return false;
    };
    let la = if *a0 == s { *a1 } else { *a0 };
    let lb = if *b0 == s { *b1 } else { *b0 };
    // the one other edge on `l`, and the cliff face across it
    let rim = |l: FaceId| -> Option<(EdgeId, FaceId)> {
        let mut hit = None;
        for &o in others {
            let f = faces_on(body, o)?;
            if let [f0, f1] = f[..]
                && (f0 == l || f1 == l)
            {
                if hit.is_some() {
                    return None;
                }
                hit = Some((o, if f0 == l { f1 } else { f0 }));
            }
        }
        hit
    };
    let (Some((ea, wa)), Some((eb, wb))) = (rim(la), rim(lb)) else {
        return false;
    };
    if ea == eb || wa == wb || [wa, wb].iter().any(|w| [s, la, lb].contains(w)) {
        return false;
    }
    let Some(&apex) = others.iter().find(|&&o| o != ea && o != eb) else {
        return false;
    };
    let mut cliffs = vec![wa, wb];
    cliffs.sort_unstable();
    if faces_on(body, apex) != Some(cliffs) {
        return false;
    }
    let plane = |f: FaceId| {
        body.face(f).and_then(|x| match x.surface() {
            Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
            _ => None,
        })
    };
    let (Some(n), Some(_), Some(_)) = (plane(s), plane(wa), plane(wb)) else {
        return false;
    };
    let Some(EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    }) = body.edge(apex).map(|e| e.shape().clone())
    else {
        return false;
    };
    line.direction()
        .normalized()
        .is_some_and(|d| Vec3::from(d).dot(n).abs() <= APEX)
}

/// At an end vertex whose other edges are `others`, for the round on `supports`: the faces
/// round the vertex from support 0 to support 1, each next to the last along one of `others`
/// and every one of `others` taken once, and the edges between them in turn (the pin's end
/// faces between the corner's two side edges, `make_nx1_corner_topology`). One face for a
/// corner of two other edges, two for three (row `BL14h`), more where a plane cuts the
/// corner between them (row `PF976`). A seam of an end face itself (both fins on it) through
/// the vertex stands between that face's two sectors there, so the face is met once each side
/// of it (row `PF5293`: a closed wall's seam through the end; the pin's corner ring of
/// edge-uses). `None` for any other corner: a face met twice elsewhere, an edge left over, or
/// an end face that is a support.
pub(crate) fn faces_round(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(Vec<FaceId>, Vec<EdgeId>)> {
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        fs.try_into().ok()
    };
    let pairs = others
        .iter()
        .map(|&e| Some((e, faces(e)?)))
        .collect::<Option<Vec<_>>>()?;
    let [s0, s1] = supports;
    let mut used = vec![false; pairs.len()];
    let mut path: Vec<FaceId> = Vec::with_capacity(pairs.len());
    let mut between = Vec::with_capacity(pairs.len());
    let mut face = s0;
    loop {
        // the one edge not yet taken on `face`; a seam of `face` itself (both fins on it, row
        // PF5293: a closed wall's seam through the vertex) stands between the face's two
        // sectors at the vertex, as the pin's ring of edge-uses counts it, so it is taken
        // before the face's other edge
        let mut found = None;
        let mut seam = None;
        for (i, (_, p)) in pairs.iter().enumerate() {
            if !used.get(i).copied().unwrap_or(true) && p.contains(&face) {
                if p[0] == p[1] {
                    if seam.is_some() {
                        return None;
                    }
                    seam = Some(i);
                } else if found.is_some() {
                    return None;
                } else {
                    found = Some(i);
                }
            }
        }
        let i = seam.or(found)?;
        *used.get_mut(i)? = true;
        let &(edge, [a, b]) = pairs.get(i)?;
        let next = if a == face { b } else { a };
        if next == s1 {
            break;
        }
        if next == s0 || (next != face && path.contains(&next)) {
            return None;
        }
        if !path.is_empty() {
            between.push(edge);
        }
        path.push(next);
        face = next;
    }
    if used.contains(&false) || path.is_empty() {
        return None;
    }
    Some((path, between))
}

/// The two end faces `[F, G]` of a corner of three other edges and the edge they share
/// (row `BL14h`, [`faces_round`]'s two-face case), in the supports' order.
pub(crate) fn two_end_faces(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(EdgeId, [FaceId; 2])> {
    if others.len() != 3 {
        return None;
    }
    let (faces, edges) = faces_round(body, others, supports)?;
    match (faces.as_slice(), edges.as_slice()) {
        (&[f, g], &[x]) => Some((x, [f, g])),
        _ => None,
    }
}

/// The end faces `[F, G]` the rails leave onto and the edges between them, where faces stand
/// between `F` and `G` too (row `PF976`; [`faces_round`] with two faces or more).
pub(crate) fn end_faces(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(Vec<EdgeId>, [FaceId; 2])> {
    let (faces, edges) = faces_round(body, others, supports)?;
    let ends = [*faces.first()?, *faces.last()?];
    (faces.len() >= 2).then_some((edges, ends))
}

/// The end faces a round's cut crosses in turn at an end vertex, from rail 0's end to rail
/// 1's: the faces round the vertex ([`faces_round`]; one, two or more), with the face a rail
/// leaves onto past the first or the last of them added at that side, each with the edge it
/// shares with its neighbour (rows `BL16-cove` and `PF953`: a rail runs past its end face onto
/// the face beyond; the pin's Nx1 end on an end face that holds neither side edge alone,
/// `finish_nx1_end`). `onto` is the faces the rails leave onto, in the supports' order. `None`
/// where a rail leaves onto any other face, or where neither runs past.
pub(crate) fn end_chain(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    onto: [FaceId; 2],
) -> Option<(Vec<FaceId>, Vec<EdgeId>)> {
    let (round, between) = faces_round(body, others, supports)?;
    let (f, g) = (*round.first()?, *round.last()?);
    let beyond = |h: FaceId| !round.contains(&h) && !supports.contains(&h);
    let [a, b] = onto;
    let (mut faces, mut edges) = (
        Vec::with_capacity(round.len() + 2),
        Vec::with_capacity(round.len() + 1),
    );
    if beyond(a) {
        faces.push(a);
        edges.push(shared_edge(body, a, f)?);
    } else if a != f {
        return None;
    }
    faces.extend_from_slice(&round);
    edges.extend_from_slice(&between);
    if beyond(b) {
        faces.push(b);
        edges.push(shared_edge(body, g, b)?);
    } else if b != g {
        return None;
    }
    (faces.len() > round.len()).then_some((faces, edges))
}

/// The one edge faces `f` and `g` share, `None` for none or more.
pub(crate) fn shared_edge(body: &Brep, f: FaceId, g: FaceId) -> Option<EdgeId> {
    let mut found = None;
    for lp in body.face(f)?.loops() {
        for u in lp.uses() {
            let edge = u.edge();
            if found == Some(edge.id()) || !edge.fins().any(|fin| fin.face == g) {
                continue;
            }
            if found.is_some() {
                return None;
            }
            found = Some(edge.id());
        }
    }
    found
}

/// Whether `e` is a line between two plane faces (its round a cylinder).
pub(crate) fn plane_round(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    // a straight edge stored as a NURBS curve is the line it is ([`Curve::as_line`]), as its
    // run reads it (row `SD20`: both runs of a turn then closed-form lines)
    let line = matches!(edge.shape(), EdgeShape::Curve { curve, .. } if curve.as_line().is_some());
    let fins: Vec<_> = edge.fins().collect();
    line && fins.len() == 2
        && fins.iter().all(|f| {
            body.face(f.face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        })
}

/// One round's setback at a corner ([`setbacks`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeSetback {
    /// The round's edge.
    pub edge: EdgeId,
    /// The least distance along the edge at which its section clears the rails of the
    /// edges beside it.
    pub least: Length,
    /// The default distance.
    pub default: Length,
    /// The distance taken: the asked one ([`BlendOptions::setbacks`]), else the default.
    pub chosen: Length,
    /// The round's two supports, in the edge's fin order.
    pub faces: [FaceId; 2],
    /// The rail ends at the chosen distance, on each support: the hole's corners there.
    pub section: [Point3; 2],
}

/// Why [`setbacks`] gives no distances.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SetbackError {
    /// The edge is not a line in the body, or not between two faces.
    NotLine {
        /// The edge.
        edge: EdgeId,
    },
    /// A face at the corner is not a plane.
    NotPlanar {
        /// The face.
        face: FaceId,
    },
    /// A face's corner at the vertex is not between two edges of the vertex, or its angle
    /// there is not inside `(0, π)`.
    FaceCorner {
        /// The face.
        face: FaceId,
    },
    /// The corner's vertex is not in the body.
    NoVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// The round's edge has no planned size.
    NoSize {
        /// The edge.
        edge: EdgeId,
    },
    /// The asked setback does not reach past the least, where the rails of the rounds beside
    /// one of the corner's edges cross it: one at the crossing (to a millionth of it,
    /// `past_crossing`) leaves the rails crossing at their ends (the pin's `RailsCross`).
    TooShort {
        /// The edge.
        edge: EdgeId,
        /// The least.
        least: Length,
    },
    /// The asked setback reaches past the edge's room: its length less the far end's claim
    /// (the setback asked there, or where the far corner's rails cut the round) and the fit
    /// margin (the pin's `SetbackTooLong`, #13649).
    TooLong {
        /// The edge.
        edge: EdgeId,
        /// The largest setback that fits.
        largest: Length,
    },
    /// The round's size gives no rail at the corner's wedge.
    Size {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: SizeError,
    },
    /// The round's law is not linear along the edge, so its rail is no straight line and
    /// the least has no closed form (research 80 `BL17c`, Open).
    LawNotLinear {
        /// The edge.
        edge: EdgeId,
    },
    /// The round's section never clears the rail of the edge beside it: the rails run
    /// apart along the edges.
    NeverClears {
        /// The round's edge.
        edge: EdgeId,
        /// The edge beside it.
        beside: EdgeId,
    },
}

impl SetbackError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooShort { .. } | Self::TooLong { .. } | Self::NeverClears { .. } => {
                ErrorKind::Refused
            }
            Self::Size { cause, .. } => cause.kind(),
            _ => ErrorKind::Unsupported,
        }
    }
}

impl fmt::Display for SetbackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotLine { .. } => write!(f, "the edge is not a line between two faces"),
            Self::NotPlanar { .. } => write!(f, "the face at the corner is not a plane"),
            Self::FaceCorner { .. } => {
                write!(f, "the face has no convex corner at the vertex")
            }
            Self::NoVertex { .. } => write!(f, "the vertex is not in the body"),
            Self::NoSize { .. } => write!(f, "the edge has no planned size"),
            Self::TooShort { least, .. } => write!(
                f,
                "the setback asked along the edge must be more than {} mm: the rounds' rails \
                 cross there",
                least.mm()
            ),
            Self::TooLong { largest, .. } => write!(
                f,
                "the setback asked along the edge reaches past its room: at most {} mm fits",
                largest.mm()
            ),
            Self::Size { cause, .. } => {
                write!(f, "the size along the edge gives no rail: {cause}")
            }
            Self::LawNotLinear { .. } => {
                write!(f, "the law along the edge is not linear")
            }
            Self::NeverClears { .. } => write!(
                f,
                "the round along the edge never clears the rail of the neighbouring edge"
            ),
        }
    }
}

impl std::error::Error for SetbackError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Size { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

/// The unit direction of line edge `e` away from its end `v`, and its faces: a line, or a
/// NURBS curve proved to lie on one ([`crate::flat::line_of`], row `PT12`).
fn away(body: &Brep, e: EdgeId, v: VertexId) -> Result<(Vec3, [FaceId; 2]), SetbackError> {
    let bad = SetbackError::NotLine { edge: e };
    let (dir, edge) = line_away(body, e, v).ok_or(bad)?;
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = fins.as_slice() else {
        return Err(bad);
    };
    Ok((dir, [f0.face, f1.face]))
}

/// The unit direction of line edge `e` away from its end `v`, and the edge: a line, or a
/// NURBS curve proved to lie on one ([`crate::flat::line_of`], row `PT12`). The direction is
/// the line's own, turned toward the edge's other end, as the pin's `sm_SbAwayFrom` takes
/// the curve's end tangent: not the chord between the vertices, which a tolerant vertex
/// (one an intersection placed off the line within its accuracy) tilts off the faces' line
/// (row PF2044).
pub(crate) fn line_away(body: &Brep, e: EdgeId, v: VertexId) -> Option<(Vec3, scx_brep::Edge<'_>)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (_, dir) = crate::flat::line_of(curve, *interval, body.resolution().approx().mm())?;
    let [a, b] = edge.ends();
    let to = if a == v { b } else { a };
    let chord = body.vertex(to)?.point() - body.vertex(v)?.point();
    let along = dir.dot(chord);
    if !(along.abs() > 0.0) {
        return None;
    }
    Some((if along > 0.0 { dir } else { dir * -1.0 }, edge))
}

/// The edge of `face` other than `e` that ends at `v`.
fn beside(body: &Brep, face: FaceId, e: EdgeId, v: VertexId) -> Result<EdgeId, SetbackError> {
    let bad = SetbackError::FaceCorner { face };
    let f = body.face(face).ok_or(bad)?;
    let mut found = None;
    for u in f.uses() {
        let x = u.edge().id();
        if x != e && (u.start().id() == v || u.end().id() == v) {
            if found.is_some_and(|y| y != x) {
                return Err(bad);
            }
            found = Some(x);
        }
    }
    found.ok_or(bad)
}

/// The setback of each round at `corner` of `plan` (planned from `asks` on `body`), in
/// closed form for plane rounds on line edges (module doc).
///
/// # Errors
///
/// [`SetbackError::NotLine`], [`SetbackError::NotPlanar`] and [`SetbackError::FaceCorner`]
/// where the closed form does not hold; [`SetbackError::NoSize`] for a round the plan does
/// not hold; [`SetbackError::TooShort`] for an asked setback under the least, and
/// [`SetbackError::TooLong`] for one past the edge's room ([`room`]).
pub fn setbacks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<Vec<EdgeSetback>, SetbackError> {
    // beside a curved face (#2343): its own setbacks, where the corner is in its terms
    if let Some(c) = curved::curved_setbacks(body, plan, asks, corner, opts)? {
        return Ok(c.ends.into_iter().map(|e| e.set).collect());
    }
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body
        .vertex(v)
        .map(scx_brep::Vertex::point)
        .ok_or(SetbackError::NoVertex { vertex: v })?;
    let mut out = Vec::with_capacity(blended.len());
    for &e in blended {
        let Clearing {
            along: a,
            faces,
            rails: mine,
            least,
            into,
        } = clearing(body, plan, asks, blended, e, v)?;
        let r = mine.radius;
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(e, v) {
            // a setback at the crossing leaves the rails crossing at their ends, with no
            // corner region between them: it must reach past it (the pin's `past_crossing`,
            // #28329), to the rounding of the crossing's closed form, as before
            Some(d) if !(d.mm() >= past_crossing(least) * (1.0 - 1e-12)) => {
                return Err(SetbackError::TooShort {
                    edge: e,
                    least: Length::from_mm(least),
                });
            }
            Some(d) => {
                let largest = room(body, plan, asks, opts, e, v)?;
                if !(d.mm() <= largest) {
                    return Err(SetbackError::TooLong {
                        edge: e,
                        largest: Length::from_mm(largest),
                    });
                }
                d.mm()
            }
            // the rule's default, held to its room less a quarter of the radius, and refused
            // where that is under the least: the rounds beside the edge cross past its room,
            // which also holds the far corner's rail cut (the pin's unasked `fits` false,
            // `build_setback_fill`'s overflow refusal; row `PF1286`)
            None => {
                let largest = room(body, plan, asks, opts, e, v)?;
                default_within(e, default, largest, r, least)?
            }
        };
        let foot = at + a * chosen;
        let [p0, p1] = [0, 1].map(|k| {
            let [al, be] = mine.line.get(k).copied().unwrap_or([0.0; 2]);
            foot + into.get(k).copied().unwrap_or(a) * (al + be * chosen)
        });
        out.push(EdgeSetback {
            edge: e,
            least: Length::from_mm(least),
            default: Length::from_mm(default),
            chosen: Length::from_mm(chosen),
            faces,
            section: [p0, p1],
        });
    }
    Ok(out)
}

/// The least setback at `corner` of `plan` (planned from `asks` on `body`): the largest of
/// its rounds' leasts, each where the rails beside the round cross along it, so a setback
/// asked there must reach past it ([`setbacks`] refuses one under it,
/// [`SetbackError::TooShort`]). The same leasts [`setbacks`] gives, by the same route:
/// beside a curved face its own (`curved`, the pin's `curved_least`), else the closed form
/// for plane rounds on line edges ([`clearing`]; the pin's app `setback_minimum`: a rail
/// `r tan(psi / 2)` from its edge, the rails of edges at `alpha` on a face, `d1` and `d2`
/// from them, crossing `(d2 + d1 cos alpha) / sin alpha` along the first).
///
/// # Errors
///
/// As [`setbacks`], less the refusals of an asked or default setback: the closed form's
/// [`SetbackError::NotLine`], [`SetbackError::NotPlanar`], [`SetbackError::FaceCorner`]
/// and [`SetbackError::NeverClears`], and [`SetbackError::NoSize`].
pub fn least_setback(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<Length, SetbackError> {
    if let Some(least) = curved::curved_least(body, plan, asks, corner) {
        return Ok(Length::from_mm(least.into_iter().fold(0.0, f64::max)));
    }
    let v = corner.vertex();
    let blended = corner.blended();
    let mut least = 0.0_f64;
    for &e in blended {
        least = least.max(clearing(body, plan, asks, blended, e, v)?.least);
    }
    Ok(Length::from_mm(least))
}

/// The least setback a corner of rounds of `radius` along every edge at `vertex` takes
/// ([`least_setback`]): what a form shows before a setback fillet runs (the pin's app
/// `fillet_least_setback`). The rounds are planned to the document's approximation.
///
/// # Errors
///
/// [`LeastSetbackError::Plan`] where the rounds are not planned;
/// [`LeastSetbackError::NotMeet`] where `vertex` is not in the body or its rounds do not
/// meet there as three or more (no setback corner); [`LeastSetbackError::Setback`] for
/// [`least_setback`]'s refusals.
pub fn vertex_least_setback(
    body: &Brep,
    vertex: VertexId,
    radius: Length,
    cx: &mut Cx<'_>,
) -> Result<Length, LeastSetbackError> {
    let not_meet = LeastSetbackError::NotMeet { vertex };
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| e.ends().contains(&vertex))
        .map(scx_brep::Edge::id)
        .collect();
    if edges.len() < 3 {
        return Err(not_meet);
    }
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(radius),
        section: Section::Circle,
    }];
    let tolerance = cx.doc.resolution().approx();
    let plan = crate::plan::plan_under(
        body,
        &asks,
        tolerance,
        &mut cx.budget(),
        cx.stop,
        cx.settings.proofs,
    )
    .map_err(LeastSetbackError::Plan)?;
    let corner = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == vertex && matches!(c.kind(), CornerKind::Meet { .. }))
        .ok_or(not_meet)?;
    least_setback(body, &plan, &asks, corner).map_err(LeastSetbackError::Setback)
}

/// Why [`vertex_least_setback`] gives no least.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LeastSetbackError {
    /// The rounds along the vertex's edges are not planned.
    Plan(PlanError),
    /// The vertex is not in the body, or fewer than three rounds meet there.
    NotMeet {
        /// The vertex.
        vertex: VertexId,
    },
    /// The corner's least is refused ([`least_setback`]).
    Setback(SetbackError),
}

impl LeastSetbackError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Plan(cause) => cause.kind(),
            Self::NotMeet { .. } => ErrorKind::Unsupported,
            Self::Setback(cause) => cause.kind(),
        }
    }
}

impl fmt::Display for LeastSetbackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Plan(cause) => write!(f, "the rounds at the vertex are not planned: {cause}"),
            Self::NotMeet { .. } => {
                write!(f, "fewer than three rounds meet at the vertex")
            }
            Self::Setback(cause) => write!(f, "{cause}"),
        }
    }
}

impl std::error::Error for LeastSetbackError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Plan(cause) => Some(cause),
            Self::NotMeet { .. } => None,
            Self::Setback(cause) => Some(cause),
        }
    }
}

/// Round `e` at its end `v`, cleared of the edges beside it ([`clearing`]).
struct Clearing {
    /// The unit direction of `e` away from `v`.
    along: Vec3,
    /// Its faces, in fin order.
    faces: [FaceId; 2],
    /// Its rails at `v`.
    rails: Rails,
    /// The least setback along `e` at which its section clears the rails of the edges
    /// beside it on its faces.
    least: f64,
    /// On each face, the unit direction into it square to `e`.
    into: [Vec3; 2],
}

/// The least setback that reaches past rails crossing `least` along an edge from its corner:
/// a millionth of `least` past it (of a unit, below one). A setback at the crossing leaves
/// the rails crossing at their ends, with no corner region between them, and the crossing is
/// known only to the rails' accuracy (the pin's `blend_setback::past_crossing` and its
/// millionth, #28329).
fn past_crossing(least: f64) -> f64 {
    least + 1.0e-6 * least.abs().max(1.0)
}

/// The least setback of round `e` at its end `v`, where `blended` are the rounds there
/// (module doc): on each face, where `e`'s rail meets the rail of the edge beside it, zero
/// for a sharp edge.
fn clearing(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    blended: &[EdgeId],
    e: EdgeId,
    v: VertexId,
) -> Result<Clearing, SetbackError> {
    // each edge's rails at `v`: per face (fin order), the rail's distance from the edge
    // `x` along it as `alpha + beta x`, and the round's radius at `v`; zero for a sharp edge
    let rails = |e: EdgeId| rails_at(body, plan, asks, blended, e, v);
    let (a, faces) = away(body, e, v)?;
    let mine = rails(e)?;
    let mut least = 0.0_f64;
    let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
    for ((slot, face), [ai, bi]) in into.iter_mut().zip(faces).zip(mine.line) {
        if !body
            .face(face)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        {
            return Err(SetbackError::NotPlanar { face });
        }
        let j = beside(body, face, e, v)?;
        let (b, _) = away(body, j, v)?;
        let cos = a.dot(b);
        let sin = a.cross(b).length();
        if !(sin > 1e-9) {
            return Err(SetbackError::FaceCorner { face });
        }
        // the rail of `e` meets the rail of `j` on this face where
        // `x sin - rho_e(x) cos = rho_j(y)`, `y = x cos + rho_e(x) sin` along `j`:
        // linear in `x`, the constant rails' `(rho_j + rho_e cos) / sin`
        let theirs = rails(j)?;
        let [aj, bj] = theirs.on(face).ok_or(SetbackError::FaceCorner { face })?;
        let slope = sin - bi * cos - bj * cos - bj * bi * sin;
        let reach = aj + ai * cos + bj * ai * sin;
        if !(slope > 1e-12) {
            return Err(SetbackError::NeverClears { edge: e, beside: j });
        }
        least = least.max(reach / slope);
        // the rail lies on the face: past the edge's line from `j` where the angle is reflex
        *slot = into_face(body, face, e, v)?;
    }
    Ok(Clearing {
        along: a,
        faces,
        rails: mine,
        least,
        into,
    })
}

/// The rule's `default` setback along round `e` of radius `r` held to its `room` less a
/// quarter of the radius (the pin's `set_backs` unasked: `fit = room - 0.25 r`, the setback
/// shrunk to it where longer): [`SetbackError::TooLong`] naming the room where that is under
/// the `least`, where the rounds beside the edge cross past its room (the pin's `fits` false,
/// refused by `build_setback_fill` as overflowing).
pub(crate) fn default_within(
    e: EdgeId,
    default: f64,
    room: f64,
    r: f64,
    least: f64,
) -> Result<f64, SetbackError> {
    let d = default.min(room - 0.25 * r);
    if !(d >= least) {
        return Err(SetbackError::TooLong {
            edge: e,
            largest: Length::from_mm(room),
        });
    }
    Ok(d)
}

/// How many of an edge's tolerances a setback keeps short of its room ([`room`]): the
/// bound is open, as a refusal's fit size is (the pin's fit margin).
const ROOM_MARGIN: f64 = 1000.0;

/// The largest setback that may be asked along line round `e` at its end `v` (the pin's
/// `overlap_largest` and its far cut, #13649): the edge's length less the far end's claim
/// on it and [`ROOM_MARGIN`] of the edge's tolerances. The far end claims the setback asked
/// there; else where the far corner's rails cut `e`'s round, the least setback there
/// ([`clearing`] at the far vertex, zero where its faces open past square or it has no
/// closed form). A closed edge has no far end.
pub(crate) fn room(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    v: VertexId,
) -> Result<f64, SetbackError> {
    room_and_cut(body, plan, asks, opts, e, v).map(|(room, _)| room)
}

/// [`room`], and how much of the far end's claim in it is where the far corner's rails cut
/// `e`'s round (zero where the claim is a setback asked there, or none): where it is not
/// zero, the room is the round's rail reach (the pin's `gather_ends`, #13647).
pub(crate) fn room_and_cut(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    v: VertexId,
) -> Result<(f64, f64), SetbackError> {
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let [a, b] = edge.ends();
    let far = if a == v { b } else { a };
    let point = |x: VertexId| {
        body.vertex(x)
            .map(scx_brep::Vertex::point)
            .ok_or(SetbackError::NoVertex { vertex: x })
    };
    let length = (point(far)? - point(v)?).length();
    let (claim, cut) = if far == v {
        (0.0, 0.0)
    } else if let Some(d) = opts.asked(e, far) {
        (d.mm(), 0.0)
    } else {
        let cut = plan
            .corners()
            .iter()
            .find(|c| c.vertex() == far)
            .and_then(|c| clearing(body, plan, asks, c.blended(), e, far).ok())
            .map_or(0.0, |c| c.least);
        (cut, cut)
    };
    Ok((
        length - claim - ROOM_MARGIN * crate::chain::accuracy(body, edge),
        cut,
    ))
}

/// An edge's rails at a corner: on each face (fin order) the rail's distance from the edge
/// at `x` along it from the vertex, `alpha + beta x`, and the round's radius at the vertex
/// (the default setback's scale).
struct Rails {
    faces: [FaceId; 2],
    line: [[f64; 2]; 2],
    radius: f64,
}

impl Rails {
    /// The rail on `face`.
    fn on(&self, face: FaceId) -> Option<[f64; 2]> {
        self.faces
            .iter()
            .zip(self.line)
            .find_map(|(f, l)| (*f == face).then_some(l))
    }
}

/// The rails of edge `e` at its end `v`, per face (fin order): a round's of `blended`
/// ([`rails_of`], at the wedge its faces' other edges at `v` span), zero for a sharp edge.
fn rails_at(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    blended: &[EdgeId],
    e: EdgeId,
    v: VertexId,
) -> Result<Rails, SetbackError> {
    let (_, faces) = away(body, e, v)?;
    if !blended.contains(&e) {
        return Ok(Rails {
            faces,
            line: [[0.0; 2]; 2],
            radius: 0.0,
        });
    }
    let ask = ask_of(plan, asks, e).ok_or(SetbackError::NoSize { edge: e })?;
    let mut w = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (slot, face) in w.iter_mut().zip(faces) {
        *slot = into_face(body, face, e, v)?;
    }
    let phi = fmath::acos(w[0].dot(w[1]).clamp(-1.0, 1.0));
    rails_of(body, e, v, ask, faces, phi)
}

/// The rails of round `e` (asked by `ask`) at its end `v`, between planes `faces` meeting
/// at the wedge `phi` (module docs): a size's setbacks at the wedge ([`Size::at_wedge`](crate::Size::at_wedge)),
/// constant along the line; a law's run linearly from its value at `v` to its value at the
/// edge's other end, where the law's piece on the edge is linear.
fn rails_of(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    ask: &BlendAsk,
    faces: [FaceId; 2],
    phi: f64,
) -> Result<Rails, SetbackError> {
    let size = |cause| SetbackError::Size { edge: e, cause };
    let Size::Law(law) = &ask.size else {
        let at = ask
            .size
            .at_wedge(e, faces, phi, ask.section)
            .map_err(size)?;
        let [d0, d1] = at.setbacks;
        return Ok(Rails {
            faces,
            line: [[d0, 0.0], [d1, 0.0]],
            radius: at.offsets[0].max(at.offsets[1]),
        });
    };
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let ends = edge.ends();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Err(SetbackError::NotLine { edge: e });
    };
    let [ta, tb] = [interval.min(), interval.max()];
    // the piece of the law on this edge, over its parameter
    let law = law.on(e, [ta, tb], ends).map_err(size)?;
    // a polynomial in Bernstein form is linear where its values step evenly
    let vals = law.values();
    let (Some(&first), Some(&last)) = (vals.first(), vals.last()) else {
        return Err(SetbackError::LawNotLinear { edge: e });
    };
    let n = vals.len().saturating_sub(1).max(1) as f64;
    let tol = 1e-12 * vals.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let linear = vals
        .iter()
        .enumerate()
        .all(|(i, x)| (x - (first + (last - first) * i as f64 / n)).abs() <= tol);
    if !linear {
        return Err(SetbackError::LawNotLinear { edge: e });
    }
    let [p0, p1] = ends.map(|x| body.vertex(x).map(scx_brep::Vertex::point));
    let (Some(p0), Some(p1)) = (p0, p1) else {
        return Err(SetbackError::NotLine { edge: e });
    };
    let length = (p1 - p0).length();
    let (here, there) = if ends[0] == v {
        (law.at(ta), law.at(tb))
    } else {
        (law.at(tb), law.at(ta))
    };
    if !(here.is_finite() && here > 0.0 && length > 0.0) {
        return Err(size(SizeError::LawNotPositive { edge: e, low: here }));
    }
    // the rail and the radius are each a fixed multiple of the law's value at the wedge
    // (crate::size): a radius `r` lies `r cot(phi/2)` back; a chord width `w`, `w / 2 sin(phi/2)`
    if !(phi.is_finite() && phi > 0.0 && phi <= core::f64::consts::PI) {
        return Err(size(SizeError::NoWedge {
            edge: e,
            wedge: phi,
        }));
    }
    let half_tan = fmath::tan(0.5 * phi);
    let (k, kr) = match law.measure() {
        Measure::Radius => (1.0 / half_tan, 1.0),
        Measure::ChordWidth => {
            let k = 1.0 / (2.0 * fmath::sin(0.5 * phi));
            (k, k * half_tan)
        }
    };
    let slope = (there - here) / length * k;
    Ok(Rails {
        faces,
        line: [[here * k, slope]; 2],
        radius: here * kr,
    })
}

/// Why a built corner's closed form does not close.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CornerError {
    /// A face at the corner is not a cylinder on line rails, or ends there otherwise.
    NotCylinder {
        /// The round's edge.
        edge: EdgeId,
    },
    /// A face at a chamfer's corner is not a plane.
    NotPlane {
        /// The chamfer's edge.
        edge: EdgeId,
    },
    /// The faces at the corner are not the ones its route names.
    Faces,
    /// No ball of the rounds' radius touches the corner's three faces: their offsets do not
    /// meet by the vertex, or where they do is not proved (row `PF898`).
    NoBall,
    /// The rounds' axes do not meet within the reach: their gap.
    AxesApart {
        /// The gap, in mm.
        gap: f64,
    },
    /// A rail does not cross the corner's plane, or crosses it outside its run.
    Trim {
        /// The round's edge.
        edge: EdgeId,
    },
    /// Two rounds turn so near straight that where their axes meet is not certified within
    /// the reach (row `BL39`): the sine of their turn and the bound on the meet's drift along
    /// them, in mm.
    NearStraight {
        /// The sine of the angle between the axes.
        sine: f64,
        /// The bound on the meet's drift along the axes, in mm.
        drift: f64,
    },
    /// Two rails that should end at one point do not: their gap.
    Apart {
        /// The gap, in mm.
        gap: f64,
    },
    /// The ball's feet are not inside one open hemisphere.
    Wide,
    /// A rib or ball has no closed-form curve or surface.
    Shape,
    /// A rib has no closed-form pcurve.
    Pcurve(PcurveError),
    /// A face at a turn of curved supports is not its blend's net (row `BL9n`).
    NotNet {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The curve two chamfer faces meet in leaves one of them, a flat ring between two
    /// circles, before it is across (row `PF901`).
    Leaves {
        /// The chamfer's edge.
        edge: EdgeId,
    },
    /// The general intersector refuses the two nets, or no branch joins the mitre's ends
    /// certified to the resolution's approximation tolerance (row `BL9n`).
    Trace(SsiError),
    /// The mitre of a cylinder and a torus round on one plane support (row `BL54d`) is not
    /// fitted within half the resolutions approximation tolerance: the fits certified
    /// bound, in mm (infinite where the fit refused).
    Fit {
        /// The bound, in mm.
        bound: f64,
    },
    /// Two plane rounds in the tangent tee (row `PF1004`, [`analytic::tangent_tee`]) whose
    /// closed-form section is not answered within a sixteenth of the tolerance: the rounding
    /// of its control points is not bounded so, or its crossings with the faces' boxes are
    /// not isolated. The pin's march finds no curve there (`SurfIntFailure`).
    ///
    /// [`analytic::tangent_tee`]: scx_ssi::analytic::tangent_tee
    TeeUnanswered,
    /// Two plane rounds in the tangent tee (row `PF1004`) whose section holds not exactly one
    /// run from the side point to the shared rails' crossing between both rounds' rails: how
    /// many it holds.
    TeeRuns {
        /// The runs that qualify.
        runs: usize,
    },
    /// A Mixed corner (row `BL65`, [`CornerRoute::RailsCross`]) has no closed-form edges.
    Mixed(MixedError),
    /// Two circle-section rounds on one plane support whose section mitre is not proved (the
    /// pin's `section_mitre_curve` refusal, #23151): why.
    SectionMitre {
        /// Why the section mitre does not give the rib.
        reason: crate::turn::SectionMiss,
    },
    /// A Mixed corner's Coons patch, or a pcurve fitted on it, is not made within the
    /// resolution (row `BL65`).
    Patch,
    /// A stepped turn's analytic chamfer is cut by the net's curved side face, whose own
    /// surface must hold the cut's two ends, and an end lies off that face (the pin's
    /// `SplitEndSupportNotPlanar`, `curved_split_end_support`): decided before the cut.
    SplitEndOffSupport {
        /// The side face.
        face: FaceId,
    },
    /// A turn ending on the face between its side edges (row `PF1619`) is not that mitre:
    /// the pin's step.
    EndFace(crate::end_face::EndFaceStep),
    /// A side-face turn's small side rail (row `PF1631`) meets the large round past its run,
    /// on its side face's surface continued, and that surface is a net or procedural one
    /// whose continuation over the face's box grown by ten times the side-end gap (the pin's
    /// `extended_sides`, row `PF1726`) is refused ([`scx_surface::extend`]: a continued
    /// weight not positive, or a sweep with no exact continuation).
    SideCutOffFace {
        /// The side face.
        face: FaceId,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
    /// A foot the step needs was not read: its inversion failed for a cause other than the
    /// budget or a stop, which is not "no foot" (row `PF1555`).
    Foot(crate::Unread),
}

impl fmt::Display for CornerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotCylinder { .. } => write!(f, "the round of the edge is not a cylinder"),
            Self::NotPlane { .. } => write!(f, "the chamfer of the edge is not a plane"),
            Self::Faces => write!(f, "the faces at the corner are not its route's"),
            Self::NoBall => f.write_str("no ball touches the corner's three faces"),
            Self::AxesApart { gap } => write!(f, "the rounds' axes pass {gap} mm apart"),
            Self::Trim { .. } => write!(f, "a rail of the edge does not cross the corner"),
            Self::NearStraight { sine, drift } => write!(
                f,
                "the rounds turn by a sine of {sine:e}: their meet may drift {drift:e} mm along them"
            ),
            Self::Apart { gap } => write!(f, "two rail ends are {gap} mm apart"),
            Self::Wide => write!(f, "the ball's feet span a hemisphere"),
            Self::Shape => write!(f, "a rib or ball has no closed form"),
            Self::Pcurve(c) => write!(f, "a rib has no closed-form pcurve: {c}"),
            Self::NotNet { .. } => write!(f, "the face of the edge is not a net"),
            Self::Leaves { .. } => write!(
                f,
                "the mitre of two chamfers leaves the face of the edge between its ends"
            ),
            Self::Trace(c) => write!(f, "the mitre of two nets is not traced: {c}"),
            Self::Fit { bound } => write!(
                f,
                "the mitre of two rounds is fitted only within {bound:e} mm"
            ),
            Self::TeeUnanswered => {
                f.write_str("the section of the two rounds is not answered in closed form")
            }
            Self::SectionMitre { reason } => {
                write!(
                    f,
                    "the section mitre of the two rounds is not proved: {}",
                    match reason {
                        crate::turn::SectionMiss::NoEnds => "its stations miss the ends",
                        crate::turn::SectionMiss::NoStation => "a station does not settle",
                        crate::turn::SectionMiss::Grazes => {
                            "the rails' crossing does not settle: they graze, and the Join over \
                             the gap (row PF1613) is not built"
                        }
                        crate::turn::SectionMiss::NotProved => "its rib is not proved on both nets",
                    }
                )
            }
            Self::TeeRuns { runs } => write!(
                f,
                "the section of the two rounds holds {runs} runs between their ends, not one"
            ),
            Self::Mixed(c) => write!(f, "the Mixed corner has no closed-form edges: {c}"),
            Self::Patch => write!(f, "the Mixed corner's patch or a pcurve on it is not made"),
            Self::SplitEndOffSupport { .. } => {
                f.write_str("an end of the chamfer's cut lies off its curved side face")
            }
            Self::EndFace(step) => write!(f, "the turn ending on its end face: {step}"),
            Self::SideCutOffFace { .. } => {
                f.write_str("the side-face turn's cut starts off the side face (row PF1631)")
            }
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
            Self::Foot(cause) => write!(f, "{cause} (row PF1555)"),
        }
    }
}

impl std::error::Error for CornerError {}

/// A face the corner adds: its surface and its loop of the corner's ribs, by slot, each with
/// its pcurve on the face.
pub(crate) struct CornerFace {
    pub(crate) vertex: VertexId,
    pub(crate) surface: Surface,
    pub(crate) ribs: Vec<(usize, Curve2)>,
    /// The blend face (chain, run, end) it sits beside.
    pub(crate) like: (usize, usize, usize),
    /// Where it reads its sides from.
    pub(crate) sides: SidesFrom,
    /// New edges it meets a support face on (a suitcase's top circle, a split apex's ridge
    /// lines), in the loop's gap there between two rails' ends.
    pub(crate) contacts: Vec<Contact>,
    /// Ribs it shares with another face of the same corner (a split apex's sphere ends of
    /// its ridge round, row `BL29c`), by slot: made by the first face that names them.
    pub(crate) seams: Vec<Seam>,
    /// Whether the loop passes its surface's pole where two of its ribs meet (a swept turn's
    /// horn torus, row `PT8b`): a collapsed edge there, its use the pole's line in uv.
    pub(crate) pole: bool,
}

/// Where a corner face reads its sides from: where its normal agrees with a neighbour's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SidesFrom {
    /// The blend face `like` across its rib there.
    Rib,
    /// The support face of its first contact, across that contact.
    Contact,
}

/// A rib between two faces of one corner, at `slot` past its rounds' slots: its curve over
/// `over`.
pub(crate) struct Seam {
    pub(crate) slot: usize,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
}

/// A corner face's new edge on a support face: its curve over `over`, and its pcurves on
/// the corner face and on the support.
pub(crate) struct Contact {
    pub(crate) face: FaceId,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on_corner: Curve2,
    pub(crate) on_face: Curve2,
}

/// A face end at the corner: chain, run, end.
pub(crate) type At = (usize, usize, usize);

/// The face ends at vertex `v`, in chain and run order.
pub(crate) fn ends_at(all: &[Vec<BlendFace>], v: VertexId) -> Vec<At> {
    let mut out = Vec::new();
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            for (k, end) in f.ends.iter().enumerate() {
                if matches!(end, FaceEnd::Corner { vertex } if *vertex == v) {
                    out.push((c, r, k));
                }
            }
        }
    }
    out
}

pub(crate) fn face_at(all: &mut [Vec<BlendFace>], at: At) -> Result<&mut BlendFace, CornerError> {
    all.get_mut(at.0)
        .and_then(|f| f.get_mut(at.1))
        .ok_or(CornerError::Faces)
}

/// The cylinder of a face, and its axis direction toward its end `k`.
pub(crate) fn axis(f: &BlendFace, k: usize) -> Result<(scx_surface::Cylinder, Vec3), CornerError> {
    let bad = CornerError::NotCylinder { edge: f.edge };
    let Some(ExactRound::Cylinder(c)) = f.exact else {
        return Err(bad);
    };
    let rail = &f.rails[0];
    let Curve::Line(l) = &rail.curve else {
        return Err(bad);
    };
    let (lo, hi) = (rail.over.min(), rail.over.max());
    let toward = if k == 0 {
        l.point(lo) - l.point(hi)
    } else {
        l.point(hi) - l.point(lo)
    };
    let z = c.frame().z().as_vec();
    Ok((c, if toward.dot(z) >= 0.0 { z } else { -z }))
}

/// The point nearest the lines `(o_i, z_i)` (unit `z_i`) in least squares, and its largest
/// distance from one of them.
fn meet(lines: &[(Point3, Vec3)]) -> Option<(Point3, f64)> {
    // sum (I - z z^T) c = sum (I - z z^T) o, M symmetric: its columns are its rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for (o, z) in lines {
        let o = *o - Point3::ORIGIN;
        c0 = c0 + Vec3::new(1.0, 0.0, 0.0) - *z * z.x;
        c1 = c1 + Vec3::new(0.0, 1.0, 0.0) - *z * z.y;
        c2 = c2 + Vec3::new(0.0, 0.0, 1.0) - *z * z.z;
        rhs = rhs + o - *z * z.dot(o);
    }
    // Cramer's rule by triple products
    let d = c0.dot(c1.cross(c2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    let p = Point3::new(
        rhs.dot(c1.cross(c2)) / d,
        c0.dot(rhs.cross(c2)) / d,
        c0.dot(c1.cross(rhs)) / d,
    );
    let gap = lines
        .iter()
        .map(|(o, z)| {
            let w = p - *o;
            (w - *z * w.dot(*z)).length()
        })
        .fold(0.0, f64::max);
    Some((p, gap))
}

/// Where two lines meet near a corner ([`meet_two`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Meet {
    /// The midpoint of the lines' closest points.
    pub(crate) point: Point3,
    /// The distance between those points.
    pub(crate) gap: f64,
    /// The sine of the angle between the lines.
    pub(crate) sine: f64,
    /// A bound on how far along the lines `point` may stand from the exact meet: the gap and
    /// the rounding of the inputs' scale, over the sine.
    pub(crate) drift: f64,
}

/// The meet of two lines `(o_i, z_i)` (unit `z_i`) near point `near` (row BL39). Each line's
/// origin is first moved to its foot of `near`, so the solve works on the short vector
/// between the feet; the closest points then follow in closed form with one division by the
/// squared sine, an error of order the rounding over the sine. (The normal equations of
/// [`meet`] square that: their determinant is `2 sin² θ`, which at a near-straight turn loses
/// the meet's place along the axes by millimetres.)
pub(crate) fn meet_two(near: Point3, [(oa, za), (ob, zb)]: [(Point3, Vec3); 2]) -> Option<Meet> {
    let pa = oa + za * za.dot(near - oa);
    let pb = ob + zb * zb.dot(near - ob);
    let c = za.cross(zb);
    let s2 = c.dot(c);
    if !(s2 > 0.0) {
        return None;
    }
    let w = pb - pa;
    let ta = w.cross(zb).dot(c) / s2;
    let tb = w.cross(za).dot(c) / s2;
    let (qa, qb) = (pa + za * ta, pb + zb * tb);
    let gap = (qb - qa).length();
    let point = qa + (qb - qa) * 0.5;
    let sine = s2.sqrt();
    let scale = (near - Point3::ORIGIN).length() + w.length() + ta.abs().max(tb.abs());
    let drift = (gap + 8.0 * f64::EPSILON * scale) / sine;
    Some(Meet {
        point,
        gap,
        sine,
        drift,
    })
}

/// Moves rail end `k` of `rail` (a line, by the spine parameter) to where it crosses the
/// plane through `q` normal to `n`, and rebuilds its pcurves there. A Gⁿ round's rail on a
/// straight spine (its net's row, a closed-form NURBS curve by the spine parameter, row
/// `PF2327`) crosses it where [`station_on`] finds, on the rail itself run at its proved
/// straight rate ([`straight_rate`]), within the body's zone.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_rail(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    q: Point3,
    n: Vec3,
    res: Resolution,
    edge: EdgeId,
) -> Result<Point3, CornerError> {
    let bad = CornerError::Trim { edge };
    if !rail.closed_form {
        return Err(bad);
    }
    let t = match &rail.curve {
        Curve::Line(l) => {
            let along = n.dot(l.direction());
            if !(along.abs() > 1e-12) {
                return Err(bad);
            }
            n.dot(q - l.origin()) / along
        }
        Curve::Nurbs(_) => {
            let tol = res.zone().mm();
            let rate = straight_rate(&rail.curve, rail.over, tol).ok_or(bad)?;
            if !(n.dot(rate).abs() > 1e-12) {
                return Err(bad);
            }
            let t0 = if k == 0 {
                rail.over.min()
            } else {
                rail.over.max()
            };
            station_on(|t| rail.curve.point(t), (q, n), t0, rate, tol).ok_or(bad)?
        }
        _ => return Err(bad),
    };
    trim_rail_at(body, surface, rail, k, t, res, edge)
}

/// Moves rail end `k` of line, circle or NURBS rail `rail` to spine parameter `t` (a
/// circle past its run as well, in the period of its run), and rebuilds its
/// pcurves there ([`retrim`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_rail_at(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<Point3, CornerError> {
    let bad = CornerError::Trim { edge };
    if !rail.closed_form
        || !matches!(
            rail.curve,
            Curve::Line(_) | Curve::Circle(_) | Curve::Nurbs(_)
        )
    {
        return Err(bad);
    }
    retrim(body, surface, rail, k, t, res, edge)?;
    Ok(rail.curve.point(t))
}

/// Moves end `k` of `rail` to spine parameter `t` and rebuilds its closed-form pcurves on
/// the blend's `surface` and its support there; a pcurve that is not a closed form (on a
/// net, or a traced rail on the support) is kept, by the same parameter, and the run of a
/// NURBS rail may then only shorten (row `PF1717`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn retrim(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    let support = body.face(rail.face).ok_or(bad)?.surface();
    // a NURBS rail (a net round's) keeps the pcurves that are not closed forms, which are by
    // the same parameter (the line `v = const` on a net, the traced rail on the support):
    // the trim only shortens its run
    let nurbs = matches!(rail.curve, Curve::Nurbs(_));
    let net = matches!(surface, Surface::Procedural(_) | Surface::Nurbs(_));
    if nurbs && !over.is_contained_by(&rail.over, 0.0) {
        return Err(bad);
    }
    if !(nurbs && net) {
        rail.on_blend = pcurve_of(&rail.curve, surface, over, res).map_err(CornerError::Pcurve)?;
    }
    if !nurbs || rail.closed_form {
        rail.on_support =
            pcurve_of(&rail.curve, support, over, res).map_err(CornerError::Pcurve)?;
    }
    rail.over = over;
    Ok(())
}

/// The rib of `curve` over `over` on blend face `f`.
pub(crate) fn rib_on(
    f: &BlendFace,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
) -> Result<Rib, CornerError> {
    Ok(Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend: pcurve_of(curve, &f.surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: None,
        sampled: None,
        stands: None,
        standoff: None,
        corner: None,
    })
}

/// The arc `[s, s + d]` of a closed curve from parameter `a` to `b` the short way, `d < π`.
pub(crate) fn short_arc(a: f64, b: f64) -> Option<Extent1d> {
    let tau = core::f64::consts::TAU;
    let d = (b - a).rem_euclid(tau);
    let (s, d) = if d <= core::f64::consts::PI {
        (a, d)
    } else {
        (b, tau - d)
    };
    Extent1d::new(s, s + d).filter(|x| x.length() > 0.0)
}

/// Whether faces `[a, b]` share a support that is not a plane (row `NP1`).
fn curved_shared(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let on_b: Vec<FaceId> = face_at(all, b)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, a)?
        .rails
        .iter()
        .find(|r| on_b.contains(&r.face))
        .and_then(|r| body.face(r.face))
        .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_))))
}

/// Whether faces `[a, b]` have a rail on one support face, and it is a plane.
fn plane_shared(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let on_b: Vec<FaceId> = face_at(all, b)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, a)?
        .rails
        .iter()
        .find(|r| on_b.contains(&r.face))
        .and_then(|r| body.face(r.face))
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_))))
}

/// Whether faces `[a, b]` have a rail on one support face.
fn shares_support(all: &mut [Vec<BlendFace>], [a, b]: [At; 2]) -> Result<bool, CornerError> {
    let on_a: Vec<FaceId> = face_at(all, a)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, b)?
        .rails
        .iter()
        .any(|r| on_a.contains(&r.face)))
}

/// Solves a mitre at `v`: trims both rounds' rails at their bisector plane and ends both on
/// the one ellipse they meet in there; two plane rounds of unequal radii on one support,
/// whose axes pass apart, on their intersection ([`crate::turn::exact_mitre`], row `PF933`).
/// Answers the proof owed where two nets' mitre is the march's after the intersector declined
/// ([`crate::turn::net_mitre`], [`Owed::ScxRetry`], RD48), for the caller to note on its
/// operation; `None` otherwise.
#[allow(clippy::too_many_arguments)]
pub(crate) fn mitre(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    proofs: Proofs,
) -> Result<Option<Owed>, CornerError> {
    // row PF5210: the smooth splits of the support the two rounds share, read as one support
    let seams = plan.corner(v).map_or(&[][..], Corner::turn_seams);
    let at = ends_at(all, v);
    let [a, b] = at.as_slice() else {
        return Err(CornerError::Faces);
    };
    let (a, b) = (*a, *b);
    // a turn ending on the face between its two side edges (row `PF1619`)
    let edges = [face_at(all, a)?.edge, face_at(all, b)?.edge];
    if let Some(ring) = crate::end_face::ring(body, v, edges) {
        return crate::end_face::mitre(body, all, v, [a, b], &ring, reach, res, budget, stop)
            .map(|()| None);
    }
    if let (Some(pa), Some(pb)) = (plane_of(face_at(all, a)?), plane_of(face_at(all, b)?)) {
        return chord_mitre(body, all, v, [a, b], [pa, pb], reach, res).map(|()| None);
    }
    // two nets (chamfers or chords on curved supports, row `BL9n`); two that share no
    // support, stepped (row `PF1192` a, the pin's `calc_rail_limited_fillet_pair`)
    if face_at(all, a)?.exact.is_none() && face_at(all, b)?.exact.is_none() {
        // on one plane support, the side rails of two rounds close within the pin's corner
        // tolerance: its concave corner keeps them on one vertex (row `PF4528`; chords and
        // chamfers keep the bevel-gap patch, `turn::Sides::merged`)
        let plane = plane_shared(body, all, [a, b])?;
        let rounds = crate::turn::circle_section(face_at(all, a)?)
            && crate::turn::circle_section(face_at(all, b)?);
        let within = if plane && rounds {
            reach.max(crate::turn::corner_tol(body, edges))
        } else {
            reach
        };
        // apart where their side rails cross the side edge apart (the pin's
        // `adjust_topology_nx2`, [`crate::turn::side_ends_on_edge`])
        let ([xa, xb], _) =
            crate::turn::side_ends_on_edge(body, v, seams, all, [a, b], reach, budget, stop)?;
        let apart = !((xa - xb).length() <= within);
        // on one plane support, their side rails leaving apart: the pin's concave corner
        // with its bevel-gap patch (row `PF4342`, #31415), as a round and a net's (row
        // `PF1144`); on a curved support the same where the vertex has the two rounded edges
        // and one sharp edge and the support's corner between the two is concave, the pin's
        // own test for that route (`adjust_topology_nx2`, `blend/fillet_corner/p3.rs`, the
        // fork's WR-644; row `PF5738`)
        if apart && (plane || concave_support_corner(body, plan, all, v, [a, b], budget, stop)?) {
            return crate::turn::net_side_turn(
                body,
                all,
                v,
                seams,
                [a, b],
                reach,
                res,
                budget,
                stop,
                proofs,
            );
        }
        if (crate::turn::share_no_support(all, [a, b])?
            && !crate::turn::split_shared(body, seams, all, [a, b])?)
            || apart
        {
            return crate::turn::stepped_mitre(
                body,
                plan,
                all,
                v,
                [a, b],
                reach,
                res,
                budget,
                stop,
                proofs,
            )
            .map(|()| None);
        }
        return crate::turn::net_mitre(
            body,
            all,
            v,
            seams,
            [a, b],
            (reach, within),
            res,
            budget,
            stop,
            proofs,
        );
    }
    // a cylinder round and a spindle band on one plane support, their side rails leaving at
    // one point (row `PF3164`, the pin's #17511): the band's face is its net (row
    // `PF1080b`) but its round is the spindle torus's apple, so the turn is `BL54d`'s
    if crate::turn::cylinder_and_spindle(all, [a, b])?
        && plane_shared(body, all, [a, b])?
        && let Ok([xa, xb]) = crate::turn::side_ends(body, v, seams, all, [a, b])
        && (xa - xb).length() <= reach
    {
        return crate::turn::plane_mitre(body, all, v, [a, b], reach, res, budget, stop)
            .map(|()| None);
    }
    // an analytic chamfer and a net: met on the analytic one's surface where their side
    // rails leave at one point (SolidCraft #19691), else stepped where they share no
    // support or their rails reach the sharp edge apart (rows `PF528`, `PF962`)
    if face_at(all, a)?.exact.is_none() != face_at(all, b)?.exact.is_none() {
        if let Ok([xa, xb]) = crate::turn::side_ends(body, v, seams, all, [a, b])
            && (xa - xb).length() <= reach
        {
            return crate::turn::net_mitre(
                body,
                all,
                v,
                seams,
                [a, b],
                (reach, reach),
                res,
                budget,
                stop,
                proofs,
            );
        }
        // a cylinder or torus round and a net round on one support, their side rails leaving
        // apart: the pin's side-face turn (rows `PF1144`, `PF1631`); so too an analytic
        // chamfer and a held chamfer's net on one plane support (row `PF5596`)
        if (crate::turn::round_and_net(all, [a, b])? && shares_support(all, [a, b])?)
            || (crate::turn::chamfer_and_net(all, [a, b])? && plane_shared(body, all, [a, b])?)
        {
            return crate::turn::net_side_turn(
                body,
                all,
                v,
                seams,
                [a, b],
                reach,
                res,
                budget,
                stop,
                proofs,
            );
        }
        return crate::turn::stepped_mitre(
            body,
            plan,
            all,
            v,
            [a, b],
            reach,
            res,
            budget,
            stop,
            proofs,
        )
        .map(|()| None);
    }
    // two analytic chamfers, or two analytic rounds on one curved support (rows `PF901`,
    // `NP1`), or two tori on one plane support (row `PF1595`, [`crate::turn::exact_turn`])
    if let (Some(ea), Some(eb)) = (
        face_at(all, a)?.exact.clone(),
        face_at(all, b)?.exact.clone(),
    ) && (crate::turn::chamfered([&ea, &eb])
        || curved_shared(body, all, [a, b])?
        || (matches!((&ea, &eb), (ExactRound::Torus(_), ExactRound::Torus(_)))
            && plane_shared(body, all, [a, b])?))
    {
        return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop);
    }
    // a cylinder and a torus on one plane support (row `BL54d`); where their side rails
    // leave apart, the torus cut by the cylinder's side face ([`crate::turn::exact_turn`])
    if matches!(
        (
            face_at(all, a)?.exact.clone(),
            face_at(all, b)?.exact.clone()
        ),
        (Some(ExactRound::Cylinder(_)), Some(ExactRound::Torus(_)))
            | (Some(ExactRound::Torus(_)), Some(ExactRound::Cylinder(_)))
    ) {
        if let Ok([xa, xb]) = crate::turn::side_ends(body, v, seams, all, [a, b])
            && !((xa - xb).length() <= reach)
        {
            return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop);
        }
        return crate::turn::plane_mitre(body, all, v, [a, b], reach, res, budget, stop)
            .map(|()| None);
    }
    let (ca, ua) = axis(face_at(all, a)?, a.2)?;
    let (cb, ub) = axis(face_at(all, b)?, b.2)?;
    let r = ca.radius().mm();
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let two = meet_two(
        vertex,
        [(ca.frame().origin(), ua), (cb.frame().origin(), ub)],
    )
    .ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    let (m, gap) = (two.point, two.gap);
    if !(gap <= reach) {
        // two rounds of unequal radii on one plane support (row `PF933`): their axes pass
        // apart and they meet in a quartic, not an ellipse; the pin's mitre, the two
        // surfaces' intersection
        if shares_support(all, [a, b])? {
            return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop);
        }
        return Err(CornerError::AxesApart { gap });
    }
    // a turn so near straight that the meet's place along the axes is not certified within
    // the reach (row BL39): refused by name, never built with its ends apart
    if !(two.drift <= reach) {
        return Err(CornerError::NearStraight {
            sine: two.sine,
            drift: two.drift,
        });
    }
    let n = (ua - ub).normalized().ok_or(CornerError::Shape)?.as_vec();
    // trim the four rails; the two on the shared support must meet, and the other two
    // (or, where they end apart beside a sharp edge, the side face's turn, row `BL64a`)
    let mut points: Vec<(FaceId, Point3)> = Vec::with_capacity(4);
    for x in [a, b] {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        for rail in &mut f.rails {
            let p = trim_rail(body, &surface, rail, x.2, m, n, res, edge)?;
            points.push((rail.face, p));
        }
    }
    let [(fa0, pa0), (fa1, pa1), (fb0, pb0), (fb1, pb1)] = points.as_slice() else {
        return Err(CornerError::Faces);
    };
    // each face's side rail (the one off the shared support), by index
    let (shared, side, [ia, ib]) = if fa0 == fb0 || fa0 == fb1 {
        let other = if fa0 == fb0 { *pb0 } else { *pb1 };
        let rest = if fa0 == fb0 { *pb1 } else { *pb0 };
        ((*pa0, other), (*pa1, rest), [1, usize::from(fa0 == fb0)])
    } else if fa1 == fb0 || fa1 == fb1 {
        let other = if fa1 == fb0 { *pb0 } else { *pb1 };
        let rest = if fa1 == fb0 { *pb1 } else { *pb0 };
        ((*pa1, other), (*pa0, rest), [0, usize::from(fa1 == fb0)])
    } else {
        // no shared support: a crossed turn (row `PF35`), each rail meeting the other
        // round's across one of the corner's two other edges; where a pair reaches its sharp
        // edge apart, the pin's split end (`calc_rail_limited_fillet_pair`, [`crossed_apart`])
        let pairs = if (*pa0 - *pb0).length() + (*pa1 - *pb1).length()
            <= (*pa0 - *pb1).length() + (*pa1 - *pb0).length()
        {
            [(0, 0), (1, 1)]
        } else {
            [(0, 1), (1, 0)]
        };
        let ellipse = plane_cut(m, n, ua, r, ca.frame().x().as_vec())?;
        return crossed_apart(
            body,
            all,
            v,
            [a, b],
            [[*pa0, *pa1], [*pb0, *pb1]],
            pairs,
            [(ca, ua), (cb, ub)],
            &ellipse,
            reach,
            res,
            budget,
            stop,
        )
        .map(|()| None);
    };
    let gap = (shared.0 - shared.1).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    // the ellipse: centre m, semi-axis r / |u.n| along u's part in the plane, r across
    let ellipse = plane_cut(m, n, ua, r, ca.frame().x().as_vec())?;
    let side_gap = (side.0 - side.1).length();
    if !(side_gap <= reach) {
        return side_turn(
            body,
            all,
            v,
            [a, b],
            [ia, ib],
            [(ca, ua), (cb, ub)],
            &ellipse,
            shared.0,
            side,
            side_gap,
            reach,
            res,
            budget,
            stop,
        )
        .map(|()| None);
    }
    ends_rounded(all, v, [a, b], &ellipse, shared.0, side.0, res).map(|()| None)
}

/// A crossed turn of two equal plane rounds (row `PF35`), each rail of `a` meeting a rail of
/// `b` across one of the corner's two other edges, by `pairs` (rail of `a`, rail of `b`), the
/// rails already trimmed at the mitre plane, at `points` (`a`'s, then `b`'s). Where both pairs
/// meet, the rounds end on the mitre ellipse between them. Where a pair reaches its sharp edge
/// apart (both supports bend there, the pin's #19144), its split end is the pin's
/// `calc_rail_limited_fillet_pair` (`fillet_geom/p5.rs`): the rail nearer the other pair
/// along the mitre (the shallower round's) ends where it meets the other round, on the
/// ellipse, and the deeper round runs on to the shallower one's side face and is cut by it
/// ([`deep_cut`], as [`side_turn`] cuts one side). The mitre runs between the two ends. A
/// round deeper beside both edges ends on its two cuts and the mitre between
/// ([`FaceEnd::SideCuts`]); deeper beside one, on the mitre and that cut
/// ([`FaceEnd::SideCut`]); else on the mitre alone. The pin marches the two rounds' seam
/// (`srf_srf_intersection`); here it is the ellipse they meet in, exact.
///
/// # Errors
///
/// Those of [`deep_cut`] and [`rib_on`]; [`CornerError::Faces`] where a rail is missing;
/// [`CornerError::Shape`] where the mitre's arc between its ends is not found.
#[allow(clippy::too_many_arguments)]
fn crossed_apart(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    points: [[Point3; 2]; 2],
    pairs: [(usize, usize); 2],
    axes: [(scx_surface::Cylinder, Vec3); 2],
    ellipse: &PlaneCut,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let [pa, pb] = points;
    let ends = pairs.map(|(i, j)| (pa.get(i).copied(), pb.get(j).copied()));
    let [(Some(p0), Some(q0)), (Some(p1), Some(q1))] = ends else {
        return Err(CornerError::Faces);
    };
    let apart = |p: Point3, q: Point3| !((p - q).length() <= reach);
    let gaps = [apart(p0, q0), apart(p1, q1)];
    // each pair's inner end, the one nearer the other pair along the mitre: of the four
    // pairings of a pair's points, the shortest arc (a met pair's two points are one)
    let span = |x: Point3, y: Point3| ellipse.arc(x, y).map_or(f64::INFINITY, |o| o.length());
    let mut best: Option<(f64, [usize; 2])> = None;
    for k0 in 0..2 {
        for k1 in 0..2 {
            let x = if k0 == 0 { p0 } else { q0 };
            let y = if k1 == 0 { p1 } else { q1 };
            let l = span(x, y);
            if best.is_none_or(|(b, _)| l < b) {
                best = Some((l, [k0, k1]));
            }
        }
    }
    let Some((_, inner)) = best else {
        return Err(CornerError::Shape);
    };
    let at = |k: usize, which: usize| match (k, which) {
        (0, 0) => p0,
        (0, _) => q0,
        (_, 0) => p1,
        _ => q1,
    };
    let (x0, x1) = (at(0, inner[0]), at(1, inner[1]));
    // per side: the deeper face (0 for `a`, 1 for `b`), its rail there, its cut's face and rib
    let mut cut: [Option<(usize, usize, FaceId, Rib)>; 2] = [None, None];
    for (k, slot) in cut.iter_mut().enumerate() {
        if !gaps.get(k).copied().unwrap_or(false) {
            continue;
        }
        let (i, j) = pairs.get(k).copied().ok_or(CornerError::Faces)?;
        let ik = inner.get(k).copied().ok_or(CornerError::Faces)?;
        // the inner point is the shallower round's; the other round is the deeper
        let (deep, shallow, i_deep, i_shallow, d) = if ik == 0 {
            (b, a, j, i, 1)
        } else {
            (a, b, i, j, 0)
        };
        let axis = axes.get(d).copied().ok_or(CornerError::Faces)?;
        let adjust = at(k, ik);
        let gap = (at(k, 0) - at(k, 1)).length();
        let (face_s, rib) = deep_cut(
            body,
            all,
            [deep, shallow],
            [i_deep, i_shallow],
            axis,
            adjust,
            gap,
            reach,
            res,
            budget,
            stop,
        )?;
        *slot = Some((d, i_deep, face_s, rib));
    }
    let over = ellipse.arc(x0, x1)?;
    let curve = ellipse.curve.clone();
    for (d, x) in [a, b].into_iter().enumerate() {
        let f = face_at(all, x)?;
        let shared = rib_on(f, &curve, over, res)?;
        let mut own: Vec<(usize, FaceId, Rib)> = cut
            .iter()
            .flatten()
            .filter(|c| c.0 == d)
            .map(|c| (c.1, c.2, c.3.clone()))
            .collect();
        own.sort_by_key(|c| c.0);
        let end = match own.as_mut_slice() {
            [] => FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib: shared,
            },
            [(i, face, rib)] => FaceEnd::SideCut {
                vertex: v,
                slot: 0,
                face: *face,
                ribs: Box::new([shared, rib.clone()]),
                // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
                cut_first: *i == 0,
                off: [None; 2],
                gap: None,
            },
            [(_, f0, r0), (_, f1, r1)] => FaceEnd::SideCuts {
                vertex: v,
                slot: 0,
                faces: [*f0, *f1],
                ribs: Box::new([r0.clone(), shared, r1.clone()]),
            },
            _ => return Err(CornerError::Faces),
        };
        if let Some(e) = f.ends.get_mut(x.2) {
            *e = end;
        }
    }
    Ok(())
}

/// Ends both rounds of a mitre at `v` on the one arc of `ellipse` from `p` to `q`, the
/// short way.
fn ends_rounded(
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    ends: [At; 2],
    ellipse: &PlaneCut,
    p: Point3,
    q: Point3,
    res: Resolution,
) -> Result<(), CornerError> {
    let over = ellipse.arc(p, q)?;
    let curve = ellipse.curve.clone();
    for x in ends {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// The section of a cylinder of radius `r` and axis direction `u` (unit) by the plane
/// through `m` (on the axis) normal to `n`: the ellipse centred at `m`, semi-axis
/// `r / |u.n|` along `u`'s part in the plane and `r` across; the circle of radius `r`
/// centred at `m` where the plane is square to the axis.
pub(crate) struct PlaneCut {
    pub(crate) curve: Curve,
    centre: Point3,
    j: Vec3,
    y: Vec3,
    semi: f64,
    r: f64,
}

/// `x` is the circle's frame x (the cylinder's), where the plane is square to the axis:
/// there `u` has no part in the plane to turn the frame by (a part too short to normalise,
/// with the cosine within `1e-12` of one). A longer part, however short, keeps the ellipse
/// along it.
pub(crate) fn plane_cut(
    m: Point3,
    n: Vec3,
    u: Vec3,
    r: f64,
    x: Vec3,
) -> Result<PlaneCut, CornerError> {
    let along = (u - n * u.dot(n)).normalized();
    if along.is_none() && (u.dot(n).abs() - 1.0).abs() <= 1e-12 {
        return square_cut(m, n, r, x).ok_or(CornerError::Shape);
    }
    let j = along.ok_or(CornerError::Shape)?.as_vec();
    let semi = r / u.dot(n).abs();
    let frame = Frame::new(m, n, j).ok_or(CornerError::Shape)?;
    let curve = Ellipse::new(
        frame,
        Length::from_mm(semi),
        Length::from_mm(r),
        Sense::Forward,
    )
    .map_err(|_| CornerError::Shape)?;
    Ok(PlaneCut {
        curve: Curve::Ellipse(curve),
        centre: m,
        j,
        y: frame.y().as_vec(),
        semi,
        r,
    })
}

/// The circle of radius `r` centred at `m` in the plane normal to `n`, its frame x along `x`.
fn square_cut(m: Point3, n: Vec3, r: f64, x: Vec3) -> Option<PlaneCut> {
    let frame = Frame::new(m, n, x)?;
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    Some(PlaneCut {
        curve: Curve::Circle(circle),
        centre: m,
        j: frame.x().as_vec(),
        y: frame.y().as_vec(),
        semi: r,
        r,
    })
}

impl PlaneCut {
    /// The angle of `p` on the ellipse.
    pub(crate) fn param(&self, p: Point3) -> f64 {
        let w = p - self.centre;
        fmath::atan2(w.dot(self.y) / self.r, w.dot(self.j) / self.semi)
    }

    /// The short arc from `p` to `q`.
    pub(crate) fn arc(&self, p: Point3, q: Point3) -> Result<Extent1d, CornerError> {
        short_arc(self.param(p), self.param(q)).ok_or(CornerError::Shape)
    }
}

/// A turn of two plane rounds (cylinders) whose side rails reach the sharp edge between
/// their side faces apart (row `BL64a`; the pin's `FilletXSideFace` corner edge,
/// `blend/fillet_corner/p2.rs` and `topology/end_smooth.rs`, its cut
/// `fillet_geom::calc_fillet_int_side_face`). The rounds meet in the mitre ellipse from
/// their shared support's crossing to the first side rail's end along it, the shallower
/// round's; the deeper round runs on past that point and is cut by the shallower one's side
/// face, from it to where the deeper round's own side rail meets that face. The shallower
/// round ends on the mitre alone; the deeper one on the mitre and the cut
/// ([`FaceEnd::SideCut`]), and the shallower one's side face takes the cut in the gap
/// between its rail's end and the sharp edge's new end.
///
/// A plane side face cuts the cylinder in an exact ellipse, certified as the mitre is (a
/// circle where the face is square to the cylinder's axis, as the #2364 plate's top is to
/// the upright tip round's: row `PF1141`); a
/// cylinder side face's cut is the pin's march of the two surfaces
/// ([`crate::rib_march`]), sampled and owed its certificate ([`Owed::SideFaceTurn`]).
///
/// # Errors
///
/// [`CornerError::Apart`] (`gap`, the side rails' ends at the mitre plane) where the side
/// face is neither a plane nor a cylinder, the deeper rail misses it, the cut's ends miss
/// the cut or the march finds no cut; [`CornerError::Shape`], [`CornerError::Trim`],
/// [`CornerError::Pcurve`], [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
fn side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [ia, ib]: [usize; 2],
    axes: [(scx_surface::Cylinder, Vec3); 2],
    ellipse: &PlaneCut,
    crossing: Point3,
    (sa, sb): (Point3, Point3),
    gap: f64,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    // the shallower round: its side end comes first along the mitre from the crossing
    let c0 = ellipse.param(crossing);
    let along = |p: Point3| short_arc(c0, ellipse.param(p)).map_or(f64::INFINITY, |x| x.length());
    let [ax, bx] = axes;
    let (deep, shallow, i_deep, i_shallow, adjust, (cyl, u)) = if along(sb) <= along(sa) {
        (a, b, ia, ib, sb, ax)
    } else {
        (b, a, ib, ia, sa, bx)
    };
    let (face_s, cut) = deep_cut(
        body,
        all,
        [deep, shallow],
        [i_deep, i_shallow],
        (cyl, u),
        adjust,
        gap,
        reach,
        res,
        budget,
        stop,
    )?;
    let mitre_over = ellipse.arc(crossing, adjust)?;
    let mitre = ellipse.curve.clone();
    let f = face_at(all, shallow)?;
    let rib = rib_on(f, &mitre, mitre_over, res)?;
    if let Some(end) = f.ends.get_mut(shallow.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    let f = face_at(all, deep)?;
    let shared = rib_on(f, &mitre, mitre_over, res)?;
    // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
    let cut_first = i_deep == 0;
    if let Some(end) = f.ends.get_mut(deep.2) {
        *end = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: face_s,
            ribs: Box::new([shared, cut]),
            cut_first,
            off: [None; 2],
            gap: None,
        };
    }
    Ok(())
}

/// The deeper round's cut by the shallower one's side face beside one sharp edge (row
/// `BL64a`, the pin's `calc_fillet_int_side_face`; both sides of a crossed turn, the pin's
/// `calc_rail_limited_fillet_pair`): the deeper round's side rail `i_deep` run on to the side
/// face of the shallower round's rail `i_shallow`, and the cut from `adjust` (the shallower
/// side rail's end on the mitre) to that rail's new end. Answers the side face and the cut.
///
/// # Errors
///
/// As [`side_turn`]'s, `gap` the [`CornerError::Apart`] named where the side face is neither
/// a plane nor a cylinder or the deeper rail misses it.
#[allow(clippy::too_many_arguments)]
fn deep_cut(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    [deep, shallow]: [At; 2],
    [i_deep, i_shallow]: [usize; 2],
    (cyl, u): (scx_surface::Cylinder, Vec3),
    adjust: Point3,
    gap: f64,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceId, Rib), CornerError> {
    let apart = CornerError::Apart { gap };
    let face_s = face_at(all, shallow)?
        .rails
        .get(i_shallow)
        .map(|r| r.face)
        .ok_or(CornerError::Faces)?;
    let side = body
        .face(face_s)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    // the deeper round's side rail runs on to the shallower one's side face
    let f = face_at(all, deep)?;
    let (surface, edge) = (f.surface.clone(), f.edge);
    let rail = f.rails.get_mut(i_deep).ok_or(CornerError::Faces)?;
    let t = rail_meets(rail, deep.2, &side).ok_or(apart)?;
    let low = trim_rail_at(body, &surface, rail, deep.2, t, res, edge)?;
    let (cut_curve, cut_over, on_blend, on_face, sampled) = match &side {
        Surface::Plane(p) => {
            let (q, ns) = (p.frame().origin(), p.frame().z().as_vec());
            let along_axis = u.dot(ns);
            if !(along_axis.abs() > 1e-12) {
                return Err(apart);
            }
            let o = cyl.frame().origin();
            let centre = o + u * (ns.dot(q - o) / along_axis);
            let cut = plane_cut(centre, ns, u, cyl.radius().mm(), cyl.frame().x().as_vec())?;
            for p in [adjust, low] {
                let on = (cut.curve.point(cut.param(p)) - p).length();
                if !(on <= reach) {
                    return Err(CornerError::Apart { gap: on });
                }
            }
            let over = cut.arc(adjust, low)?;
            let curve = cut.curve;
            let on_blend = pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?;
            let on_face = pcurve_of(&curve, &side, over, res).map_err(CornerError::Pcurve)?;
            (curve, over, on_blend, on_face, None)
        }
        Surface::Cylinder(_) => {
            let m = side_march(&surface, &side, [adjust, low], reach, res, budget, stop)?
                .ok_or(apart)?;
            let acc = Accuracy::new(Length::from_mm(m.gap)).ok_or(CornerError::Shape)?;
            let [on_blend, on_face] = m.on;
            let rec = Recorded {
                acc,
                basis: Basis::Sampled {
                    owed: m.owed.unwrap_or(Owed::SideFaceTurn),
                },
            };
            (m.curve, m.over, on_blend, on_face, Some(Arc::new(rec)))
        }
        _ => return Err(apart),
    };
    Ok((
        face_s,
        Rib {
            grown: None,
            curve: cut_curve,
            over: cut_over,
            on_blend,
            on_face: Some(on_face),
            sampled,
            stands: None,
            standoff: None,
            corner: None,
        },
    ))
}

/// The spine parameter where line rail `rail` meets `side` (a plane or a cylinder), nearest
/// its end `k`.
pub(crate) fn rail_meets(rail: &FaceRail, k: usize, side: &Surface) -> Option<f64> {
    let Curve::Line(l) = &rail.curve else {
        return None;
    };
    let (lo, d) = (l.origin(), l.direction());
    let end = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    match side {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            let along = n.dot(d);
            (along.abs() > 1e-12).then(|| n.dot(p.frame().origin() - lo) / along)
        }
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            let w = lo - c.frame().origin();
            let (w, d) = (w - z * z.dot(w), d - z * z.dot(d));
            let r = c.radius().mm();
            let (qa, qb, qc) = (d.dot(d), 2.0 * w.dot(d), w.dot(w) - r * r);
            let disc = qb * qb - 4.0 * qa * qc;
            if !(qa > 1e-24) || !(disc >= 0.0) {
                return None;
            }
            let root = disc.sqrt();
            let [t0, t1] = [(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)];
            Some(if (t0 - end).abs() <= (t1 - end).abs() {
                t0
            } else {
                t1
            })
        }
        _ => None,
    }
}

/// The pin's march of the deeper round `blend` and the side face `side` from `ends[0]` to
/// `ends[1]` ([`crate::rib_march::between`]); `None` where it finds no cut.
pub(crate) fn side_march(
    blend: &Surface,
    side: &Surface,
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<crate::rib_march::Marched>, CornerError> {
    let origin = Point2::new(0.0, 0.0);
    let mut at = ends.map(|p| (p, [origin; 2]));
    for (q, uv) in &mut at {
        for (slot, s) in uv.iter_mut().zip([blend, side]) {
            // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
            let Some(i) = crate::foot::on_surface(s.invert(*q, None, None, budget, stop))? else {
                return Ok(None);
            };
            *slot = i.into_foot().at;
        }
    }
    let tol = res.approx().mm();
    match crate::rib_march::between(
        blend,
        side,
        [None, None],
        at,
        tol,
        reach,
        None,
        budget,
        stop,
    ) {
        Ok(m) => Ok(Some(m)),
        Err(Miss::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(Miss::Stopped) => Err(CornerError::Stopped),
        Err(Miss::Declined) => Ok(None),
    }
}

/// The cut of cylinder `cyl` by plane `plane` (row `NP1`): a circle where the plane is
/// square to the axis (within `1e-12` in the cosine), else [`plane_cut`]'s ellipse; `None`
/// where the plane runs along the axis.
pub(crate) fn cylinder_cut(cyl: &scx_surface::Cylinder, plane: &Plane) -> Option<Curve> {
    let (q, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let (o, u) = (cyl.frame().origin(), cyl.frame().z().as_vec());
    let along = u.dot(n);
    if !(along.abs() > 1e-12) {
        return None;
    }
    let centre = o + u * (n.dot(q - o) / along);
    let (r, x) = (cyl.radius().mm(), cyl.frame().x().as_vec());
    if (along.abs() - 1.0).abs() <= 1e-12 {
        return square_cut(centre, n, r, x).map(|c| c.curve);
    }
    plane_cut(centre, n, u, r, x).ok().map(|c| c.curve)
}

/// The plane of a chord's or a chamfer's face, as a point on it and its unit normal.
/// Whether every face that ends at corner `v` is a plane chamfer ([`apex`]'s faces; else
/// [`crate::turn::curved_apex`]'s).
pub(crate) fn plane_chamfers(all: &[Vec<BlendFace>], v: VertexId) -> bool {
    ends_at(all, v).iter().all(|x| {
        all.get(x.0)
            .and_then(|f| f.get(x.1))
            .is_some_and(|f| plane_of(f).is_some())
    })
}

fn plane_of(f: &BlendFace) -> Option<(Point3, Vec3)> {
    match f.exact {
        Some(ExactRound::Plane(p)) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// Trims both rails of face end `x` at the plane through `q` normal to `n`, and gives their
/// new ends, by support.
fn trim_both(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    x: At,
    q: Point3,
    n: Vec3,
    res: Resolution,
) -> Result<[(FaceId, Point3); 2], CornerError> {
    let f = face_at(all, x)?;
    let (surface, edge) = (f.surface.clone(), f.edge);
    let [r0, r1] = &mut f.rails;
    let p0 = trim_rail(body, &surface, r0, x.2, q, n, res, edge)?;
    let p1 = trim_rail(body, &surface, r1, x.2, q, n, res, edge)?;
    Ok([(r0.face, p0), (r1.face, p1)])
}

/// The straight rib from `p` to `q`.
fn segment(p: Point3, q: Point3) -> Result<(Curve, Extent1d), CornerError> {
    let line = Line::through(p, q).map_err(|_| CornerError::Shape)?;
    let over = Extent1d::new(0.0, 1.0).ok_or(CornerError::Shape)?;
    Ok((Curve::Line(line), over))
}

/// Solves the mitre of two chords or chamfers at `v` (row `BL15`): each face's rails are
/// trimmed at the other's plane, and both end on the line the planes meet in, from their
/// rails' crossing on the shared support to the sharp edge, where [`classify`] found both
/// side rails arrive at one point.
fn chord_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [(qa, na), (qb, nb)]: [(Point3, Vec3); 2],
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let ends_a = trim_both(body, all, a, qb, nb, res)?;
    let ends_b = trim_both(body, all, b, qa, na, res)?;
    // pair the ends by support: one shared, and the two beside the sharp edge
    let mut shared = None;
    let mut side = Vec::with_capacity(2);
    for (f, p) in ends_a {
        match ends_b.iter().find(|(g, _)| *g == f) {
            Some((_, q)) => shared = Some((p, *q)),
            None => side.push(p),
        }
    }
    for (g, q) in ends_b {
        if !ends_a.iter().any(|(f, _)| *f == g) {
            side.push(q);
        }
    }
    let (Some(shared), [s0, s1]) = (shared, side.as_slice()) else {
        return Err(CornerError::Faces);
    };
    let gap = (shared.0 - shared.1).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    // side rails that reach the sharp edge apart: the side-face turn (row PT8)
    let side_gap = (*s0 - *s1).length();
    if !(side_gap <= reach) {
        let side_of = |ends: &[(FaceId, Point3); 2], other: &[(FaceId, Point3); 2]| {
            ends.iter()
                .position(|(f, _)| !other.iter().any(|(g, _)| g == f))
        };
        let (Some(ia), Some(ib)) = (side_of(&ends_a, &ends_b), side_of(&ends_b, &ends_a)) else {
            return Err(CornerError::Faces);
        };
        return chord_side_turn(
            body,
            all,
            v,
            [a, b],
            [ia, ib],
            shared.0,
            side_gap,
            reach,
            res,
        );
    }
    let (curve, over) = segment(shared.0, *s0)?;
    for x in [a, b] {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// Solves the side-face turn of two chords or chamfers at `v` whose side rails reach the
/// sharp edge apart (row `PT8`; the pin's `FilletXSideFace` edge, the plane case of
/// [`side_turn`]). Each face's rails are trimmed at the other's plane already, so both side
/// ends lie on the mitre line from the shared support's crossing `crossing`; the shallower
/// face's side end (`ia`/`ib` index each face's side rail) comes first along it. The
/// shallower face ends on the mitre from the crossing to its side end; the deeper face's
/// side rail runs on to the shallower one's side face (a plane), and the deeper face ends on
/// the mitre and then the line its plane cuts that side face in, from the shallower side end
/// to its own rail's new end ([`FaceEnd::SideCut`]). Plane meets plane in a line, so every
/// rib is exact.
///
/// # Errors
///
/// [`CornerError::Apart`] (`gap`, the side ends' distance) where the side face is not a
/// plane or the deeper rail misses it; [`CornerError::Shape`], [`CornerError::Trim`] and
/// [`CornerError::Pcurve`].
#[allow(clippy::too_many_arguments)]
fn chord_side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [ia, ib]: [usize; 2],
    crossing: Point3,
    gap: f64,
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let apart = CornerError::Apart { gap };
    let side_end =
        |all: &mut [Vec<BlendFace>], x: At, i: usize| -> Result<(FaceId, Point3), CornerError> {
            let f = face_at(all, x)?;
            let rail = f.rails.get(i).ok_or(CornerError::Faces)?;
            let t = if x.2 == 0 {
                rail.over.min()
            } else {
                rail.over.max()
            };
            Ok((rail.face, rail.curve.point(t)))
        };
    let (fa, pa) = side_end(all, a, ia)?;
    let (fb, pb) = side_end(all, b, ib)?;
    let (deep, shallow, i_deep, face_s, adjust) =
        if (pb - crossing).length() <= (pa - crossing).length() {
            (a, b, ia, fb, pb)
        } else {
            (b, a, ib, fa, pa)
        };
    let side = body
        .face(face_s)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    let Surface::Plane(side_plane) = &side else {
        return Err(apart);
    };
    let (qs, ns) = (side_plane.frame().origin(), side_plane.frame().z().as_vec());
    // the deeper face's side rail runs on to the shallower one's side face
    let f = face_at(all, deep)?;
    let (qd, nd) = plane_of(f).ok_or(CornerError::NotPlane { edge: f.edge })?;
    let (surface, edge) = (f.surface.clone(), f.edge);
    let rail = f.rails.get_mut(i_deep).ok_or(CornerError::Faces)?;
    let t = rail_meets(rail, deep.2, &side).ok_or(apart)?;
    let low = trim_rail_at(body, &surface, rail, deep.2, t, res, edge)?;
    // the cut: the deeper plane on the side face, from the shallower side end to `low`
    let (cut_curve, cut_over) = segment(adjust, low)?;
    let on_blend = pcurve_of(&cut_curve, &surface, cut_over, res).map_err(CornerError::Pcurve)?;
    let on_face = pcurve_of(&cut_curve, &side, cut_over, res).map_err(CornerError::Pcurve)?;
    // the cut's ends on both planes: the shallower side end on the deeper plane, and the
    // deeper rail's new end on the side face
    for ((q, n), p) in [((qd, nd), adjust), ((qs, ns), low), ((qs, ns), adjust)] {
        let off = n.dot(p - q).abs();
        if !(off <= reach) {
            return Err(CornerError::Apart { gap: off });
        }
    }
    let (mitre, mitre_over) = segment(crossing, adjust)?;
    let f = face_at(all, shallow)?;
    let rib = rib_on(f, &mitre, mitre_over, res)?;
    if let Some(end) = f.ends.get_mut(shallow.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    let f = face_at(all, deep)?;
    let shared = rib_on(f, &mitre, mitre_over, res)?;
    let cut = Rib {
        grown: None,
        curve: cut_curve,
        over: cut_over,
        on_blend,
        on_face: Some(on_face),
        sampled: None,
        stands: None,
        standoff: None,
        corner: None,
    };
    // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
    let cut_first = i_deep == 0;
    if let Some(end) = f.ends.get_mut(deep.2) {
        *end = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: face_s,
            ribs: Box::new([shared, cut]),
            cut_first,
            off: [None; 2],
            gap: None,
        };
    }
    Ok(())
}

/// Solves the facet of three or more chords or chamfers at `v` (rows `BL15`, `BL22`,
/// [`ChamferCorner::Facet`]): on each support two chamfers' rails cross (at a crowded vertex,
/// row `PF1297`, the two supports of its one sharp edge each have one rail, which meets that
/// edge at the one point both reach); the facet is the plane through the crossings (on one plane within the reach, as [`classify`] found), and
/// each chamfer, trimmed there, ends on the straight rib between its two crossings, one side
/// of the facet's polygon. Four or more chamfers whose crossings are skew (off one plane by
/// more than the reach, [`FacetForm::Patch`]) end there on the corner patch instead
/// ([`patch`]).
pub(crate) fn facet(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<Vec<CornerFace>, CornerError> {
    let at = ends_at(all, v);
    if at.len() < 3 {
        return Err(CornerError::Faces);
    }
    let mut planes = Vec::with_capacity(at.len());
    for &x in &at {
        let f = face_at(all, x)?;
        planes.push(plane_of(f).ok_or(CornerError::NotPlane { edge: f.edge })?);
    }
    // each support's crossing, where one chamfer's rail on it meets the other's plane; the
    // other's rail meets the first's plane there too, within the reach
    let mut rails: Vec<(FaceId, usize, Point3, Vec3)> = Vec::with_capacity(2 * at.len());
    for (k, &x) in at.iter().enumerate() {
        let f = face_at(all, x)?;
        for rail in &f.rails {
            let Curve::Line(l) = &rail.curve else {
                return Err(CornerError::Trim { edge: f.edge });
            };
            rails.push((rail.face, k, l.origin(), l.direction()));
        }
    }
    let hit = |o: Point3, d: Vec3, (q, n): (Point3, Vec3)| {
        let along = n.dot(d);
        (along.abs() > 1e-12).then(|| o + d * (n.dot(q - o) / along))
    };
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(at.len() + 1);
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    for (k, &(s, i, o, d)) in rails.iter().enumerate() {
        if rails.iter().filter(|r| r.0 == s).count() == 1 {
            // a crowded vertex's sharp edge on this support (row PF1297): the rail meets it
            let e = face_at(all, at.get(i).copied().ok_or(CornerError::Faces)?)?.edge;
            let j = beside(body, s, e, v).map_err(|_| CornerError::Faces)?;
            let (b, _) = away(body, j, v).map_err(|_| CornerError::Faces)?;
            let m = d.cross(b);
            let mm = m.dot(m);
            if !(mm > 1e-18) {
                return Err(CornerError::Shape);
            }
            cross.push((s, o + d * ((vertex - o).cross(b).dot(m) / mm)));
            continue;
        }
        let Some(&(_, j, oj, dj)) = rails.iter().skip(k + 1).find(|r| r.0 == s) else {
            continue;
        };
        let (Some(&pi), Some(&pj)) = (planes.get(i), planes.get(j)) else {
            return Err(CornerError::Faces);
        };
        let (Some(x), Some(y)) = (hit(o, d, pj), hit(oj, dj, pi)) else {
            return Err(CornerError::Shape);
        };
        let gap = (x - y).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
        cross.push((s, x));
    }
    let sharp = cross.len() != at.len();
    if sharp && cross.len() != at.len() + 1 {
        return Err(CornerError::Faces);
    }
    let points: Vec<Point3> = cross.iter().map(|(_, p)| *p).collect();
    let (x0, n, gap) = plane_through(&points).ok_or(CornerError::Shape)?;
    if !(gap <= reach) {
        if at.len() >= 4 && !sharp {
            return patch(body, all, v, &at, &cross, &planes, reach, res);
        }
        return Err(CornerError::Apart { gap });
    }
    let x1 = points
        .iter()
        .copied()
        .find(|p| (*p - x0).length() > reach)
        .ok_or(CornerError::Shape)?;
    let frame = Frame::new(x0, n, x1 - x0).ok_or(CornerError::Shape)?;
    let plane = Surface::Plane(Plane::new(frame));
    let at_support = |f: FaceId| {
        cross
            .iter()
            .find(|(g, _)| *g == f)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let mut ribs = Vec::with_capacity(at.len());
    for (slot, &x) in at.iter().enumerate() {
        let ends = trim_both(body, all, x, x0, n, res)?;
        let mut feet = [x0; 2];
        for (foot, (f, p)) in feet.iter_mut().zip(ends) {
            *foot = at_support(f)?;
            let gap = (p - *foot).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let [f0, f1] = feet;
        let (curve, over) = segment(f0, f1)?;
        end_on(all, x, v, slot, &curve, over, &plane, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(vec![CornerFace {
        vertex: v,
        surface: plane,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }])
}

/// Solves the corner patch of four or more chamfers at `v` whose rails' crossings `cross`
/// (one per support) are skew (the pin's `classify_chamfer` corner patch, `chamfer.rs`
/// `corner_patch`, `patch_faces` and #2345 section 6, row `PF1298`): each chamfer stops at its
/// two crossings, trimmed by the plane through them square to its own (`planes`, by end), and
/// ends on the straight section between them.
///
/// At four the sections bound the bilinear map of the crossings, the patch of least degree
/// whose sides are those sections (the hyperbolic paraboloid through them), one face G0 to
/// each chamfer. At five or more no one patch carries the straight sections, so the corner is
/// `n` bilinear quadrilaterals round the crossings' centroid `C`: quadrilateral `i` between
/// `C`, the middle `M_(i-1)` of the section before crossing `X_i`, `X_i` and the middle `M_i`
/// of the section after it, each chamfer ending on its section's two halves
/// ([`FaceEnd::Mitred`]), the quadrilaterals G0 to each other along the spokes `C M_i`
/// ([`Seam`]s). Each patch's uv is the unit square, its corners at the square's corners, so
/// every side is a straight side of the square and its pcurve exact.
#[allow(clippy::too_many_arguments)]
fn patch(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    cross: &[(FaceId, Point3)],
    planes: &[(Point3, Vec3)],
    reach: f64,
    res: Resolution,
) -> Result<Vec<CornerFace>, CornerError> {
    // each end's two supports, in its rails' order
    let mut supports = Vec::with_capacity(at.len());
    for &x in at {
        let f = face_at(all, x)?;
        let [r0, r1] = &f.rails;
        supports.push([r0.face, r1.face]);
    }
    // the crossings in turn round the polygon: from end 0's first support, each next end the
    // one sharing the last support
    let n = at.len();
    let mut order: Vec<FaceId> = Vec::with_capacity(n);
    let mut used = vec![false; n];
    let &[first, mut last] = supports.first().ok_or(CornerError::Faces)?;
    order.extend([first, last]);
    if let Some(u) = used.first_mut() {
        *u = true;
    }
    while order.len() < n {
        let k = (0..n)
            .find(|&k| {
                !used.get(k).copied().unwrap_or(true)
                    && supports.get(k).is_some_and(|s| s.contains(&last))
            })
            .ok_or(CornerError::Faces)?;
        if let Some(u) = used.get_mut(k) {
            *u = true;
        }
        let s = supports.get(k).ok_or(CornerError::Faces)?;
        last = if s[0] == last { s[1] } else { s[0] };
        order.push(last);
    }
    let point_on = |f: FaceId| {
        cross
            .iter()
            .find(|(g, _)| *g == f)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let index_of = |f: FaceId| order.iter().position(|g| *g == f).ok_or(CornerError::Faces);
    let corners: Vec<Point3> = order
        .iter()
        .map(|&f| point_on(f))
        .collect::<Result<_, _>>()?;
    for (i, a) in corners.iter().enumerate() {
        for b in corners.iter().skip(i + 1) {
            if !((*b - *a).length() > reach) {
                return Err(CornerError::Shape);
            }
        }
    }
    // each chamfer trimmed at its crossings: the plane through both square to the chamfer's
    // cuts its plane on the line between them, so both rails end there
    for ((&x, &[s0, s1]), &(_, m)) in at.iter().zip(&supports).zip(planes) {
        let (f0, f1) = (point_on(s0)?, point_on(s1)?);
        let cut = (f1 - f0)
            .cross(m)
            .normalized()
            .ok_or(CornerError::Shape)?
            .as_vec();
        let ends = trim_both(body, all, x, f0, cut, res)?;
        for ((_, p), foot) in ends.iter().zip([f0, f1]) {
            let gap = (*p - foot).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
    }
    let square = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    // crossing `i` (mod n) and the square's corner `i`
    let x_at = |i: usize| corners.get(i % n).copied().ok_or(CornerError::Faces);
    let corner_of = |i: usize| square.get(i).copied().ok_or(CornerError::Faces);
    if n == 4 {
        let surface = bilinear([x_at(0)?, x_at(1)?, x_at(2)?, x_at(3)?])?;
        let mut ribs = Vec::with_capacity(n);
        for (slot, (&x, &[s0, s1])) in at.iter().zip(&supports).enumerate() {
            let (curve, over) = segment(point_on(s0)?, point_on(s1)?)?;
            let (i0, i1) = (index_of(s0)?, index_of(s1)?);
            let side =
                Line2::through(corner_of(i0)?, corner_of(i1)?).map_err(|_| CornerError::Shape)?;
            end_on_with(
                all,
                x,
                v,
                slot,
                &curve,
                over,
                Curve2::Line(side),
                res,
                &mut ribs,
            )?;
        }
        let like = at.first().copied().ok_or(CornerError::Faces)?;
        return Ok(vec![CornerFace {
            vertex: v,
            surface,
            ribs,
            like,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: Vec::new(),
            pole: false,
        }]);
    }
    // five or more: side i runs from X_i to X_(i+1), its halves slots 2i (from X_i) and 2i + 1
    // (to X_(i+1)); the spoke from M_i to C is slot 2n + i
    let k = 1.0 / n as f64;
    let (sx, sy, sz) = corners
        .iter()
        .fold((0.0, 0.0, 0.0), |(x, y, z), p| (x + p.x, y + p.y, z + p.z));
    let centre = Point3::new(sx * k, sy * k, sz * k);
    let middle = |i: usize| Ok::<_, CornerError>(x_at(i)?.midpoint(x_at(i + 1)?));
    // each chamfer's side and its end on the two halves, from its rail 0's end
    let mut side_of = vec![0usize; n];
    for (k, (&x, &[s0, s1])) in at.iter().zip(&supports).enumerate() {
        let (i0, i1) = (index_of(s0)?, index_of(s1)?);
        let i = if (i0 + 1) % n == i1 {
            i0
        } else if (i1 + 1) % n == i0 {
            i1
        } else {
            return Err(CornerError::Faces);
        };
        if let Some(slot) = side_of.get_mut(i) {
            *slot = k;
        }
        let m = middle(i)?;
        let (a, b) = (segment(x_at(i)?, m)?, segment(m, x_at(i + 1)?)?);
        let f = face_at(all, x)?;
        let (ra, rb) = (rib_on(f, &a.0, a.1, res)?, rib_on(f, &b.0, b.1, res)?);
        let ribs = if i0 == i {
            vec![(2 * i, ra), (2 * i + 1, rb)]
        } else {
            vec![(2 * i + 1, rb), (2 * i, ra)]
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Mitred {
                vertex: v,
                ribs,
                cuts: Vec::new(),
            };
        }
    }
    let line = |a: Point2, b: Point2| {
        Line2::through(a, b)
            .map(Curve2::Line)
            .map_err(|_| CornerError::Shape)
    };
    let [s00, s10, s11, s01] = square;
    let mut faces = Vec::with_capacity(n);
    for i in 0..n {
        let before = (i + n - 1) % n;
        // P00 = X_i, P10 = M_i, P11 = C, P01 = M_(i-1)
        let surface = bilinear([x_at(i)?, middle(i)?, centre, middle(before)?])?;
        let ribs = vec![
            // X_i to M_i, the first half of side i
            (2 * i, line(s00, s10)?),
            // M_(i-1) to X_i, the second half of side i - 1
            (2 * before + 1, line(s01, s00)?),
            // the spokes, each from its middle to C
            (2 * n + i, line(s10, s11)?),
            (2 * n + before, line(s01, s11)?),
        ];
        let (curve, over) = segment(middle(i)?, centre)?;
        let like = *side_of
            .get(i)
            .and_then(|&k| at.get(k))
            .ok_or(CornerError::Faces)?;
        faces.push(CornerFace {
            vertex: v,
            surface,
            ribs,
            like,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: vec![Seam {
                slot: 2 * n + i,
                curve,
                over,
            }],
            pole: false,
        });
    }
    Ok(faces)
}

/// The bilinear NURBS patch over the unit square with corners `p` in turn: `p[0]` at
/// `(0, 0)`, `p[1]` at `(1, 0)`, `p[2]` at `(1, 1)` and `p[3]` at `(0, 1)`, linear along each
/// side of the square.
fn bilinear(p: [Point3; 4]) -> Result<Surface, CornerError> {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|_| CornerError::Shape);
    let xyz = |q: Point3| [q.x, q.y, q.z];
    let net = Net::new(2, 2, vec![xyz(p[0]), xyz(p[3]), xyz(p[1]), xyz(p[2])])
        .map_err(|_| CornerError::Shape)?;
    Ok(Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots()?, knots()?, net, None).map_err(|_| CornerError::Shape)?,
    )))
}

/// Solves the mitre of three or more chamfers at `v` (row `BL22`, [`ChamferCorner::Mitre`]):
/// [`apex_ends`] from the faces' own planes and rails gives each its chain of ridges; each
/// rail is trimmed at the plane of the chamfer across its first ridge (the one sharing its
/// support), and each face ends on its chain ([`FaceEnd::Mitred`]), each ridge one straight
/// rib shared by its two faces, by slot. The faces' planes are the chamfers' own: no face is
/// added.
pub(crate) fn apex(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let at = ends_at(all, v);
    let n = at.len();
    if n < 2 {
        return Err(CornerError::Faces);
    }
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut strips = Vec::with_capacity(n);
    let mut edges = Vec::with_capacity(n);
    for &x in &at {
        let f = face_at(all, x)?;
        let plane = plane_of(f).ok_or(CornerError::NotPlane { edge: f.edge })?;
        let (dir, _) = away(body, f.edge, v).map_err(|_| CornerError::Trim { edge: f.edge })?;
        let line = |r: &FaceRail| match &r.curve {
            Curve::Line(l) => Ok((r.face, l.origin())),
            _ => Err(CornerError::Trim { edge: f.edge }),
        };
        let [ra, rb] = &f.rails;
        let rails = [line(ra)?, line(rb)?];
        edges.push(f.edge);
        strips.push(Strip { dir, plane, rails });
    }
    let ends =
        mitre_ends(body, v, vertex, &strips, &edges, 0.0, reach).ok_or(CornerError::Shape)?;
    // a support's plane: through the vertex, as each support at it is
    let support = |g: FaceId| -> Result<(Point3, Vec3, Surface), CornerError> {
        let surface = body.face(g).ok_or(CornerError::Faces)?.surface().clone();
        let Surface::Plane(p) = &surface else {
            return Err(CornerError::Shape);
        };
        Ok((vertex, Vec3::from(p.normal(Point2::new(0.0, 0.0))), surface))
    };
    let mut cut_slot = n + n * n;
    for (i, (&x, (chain, across))) in at.iter().zip(&ends.chains).enumerate() {
        // each rail ends on the plane across its end: the chamfer's across its end's ridge,
        // or the support cutting it there (row PF1297)
        let (Some(&a0), Some(&a1), Some(&p0), Some(&p1)) =
            (across.first(), across.last(), chain.first(), chain.last())
        else {
            return Err(CornerError::Faces);
        };
        let plane = |a: Across| -> Result<(Point3, Vec3), CornerError> {
            match a {
                Across::Ridge(j) => strips.get(j).map(|c| c.plane).ok_or(CornerError::Faces),
                Across::Cut(g) => support(g).map(|(q, m, _)| (q, m)),
            }
        };
        let (c0, c1) = (plane(a0)?, plane(a1)?);
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let e0 = trim_rail(body, &surface, r0, x.2, c0.0, c0.1, res, edge)?;
        let e1 = trim_rail(body, &surface, r1, x.2, c1.0, c1.1, res, edge)?;
        for (e, k) in [(e0, p0), (e1, p1)] {
            let q = ends.points.get(k).copied().ok_or(CornerError::Faces)?;
            let gap = (e - q).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        // each ridge one curve for both its faces: from its lower point to its higher; each
        // cut its own, with its curve on the support too
        let mut ribs = Vec::with_capacity(across.len());
        let mut cuts = Vec::new();
        for (w, &a) in chain.windows(2).zip(across) {
            let &[p, q] = w else {
                return Err(CornerError::Faces);
            };
            let (lo, hi) = (p.min(q), p.max(q));
            let (Some(&p), Some(&q)) = (ends.points.get(lo), ends.points.get(hi)) else {
                return Err(CornerError::Faces);
            };
            let (curve, over) = segment(p, q)?;
            let mut rib = rib_on(f, &curve, over, res)?;
            let slot = match a {
                Across::Ridge(j) => n + n * i.min(j) + i.max(j),
                Across::Cut(g) => {
                    let (_, _, on) = support(g)?;
                    rib.on_face =
                        Some(pcurve_of(&curve, &on, over, res).map_err(CornerError::Pcurve)?);
                    cut_slot += 1;
                    cuts.push((cut_slot, g));
                    cut_slot
                }
            };
            ribs.push((slot, rib));
        }
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Mitred {
                vertex: v,
                ribs,
                cuts,
            };
        }
    }
    Ok(())
}

/// Solves a ball at `v`: trims each of the three or more equal rounds at its section through
/// the point their axes meet, ends each on that section's arc, and gives the sphere they
/// meet on (four or more where [`classify`] found one ball touching every support, row
/// `BL29b`). Where three radii differ (a suitcase corner [`classify`] routed here, row
/// `BL13`), the torus instead ([`suitcase_ball`]); where four supports' inner planes meet
/// on one ridge, two spheres and the round along it ([`ridge_ball`], row `BL29c`): one
/// builder for all, read from the radii and the supports. Three rounds beside curved faces are
/// [`quadric_ball`]'s, and three beside a plane's tangent seam into a cylinder
/// [`support_ball`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn ball(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CornerFace>, CornerError> {
    // three law rounds ending on one ball (row `PF1244`)
    if let Some(face) = crate::law_ball::solve(body, plan, asks, all, v, reach, res)? {
        return Ok(vec![face]);
    }
    // three law rounds whose end balls differ, one ending on both its crossings (row `PF1244`)
    if let Some(face) = crate::law_coons::solve(body, plan, asks, all, v, reach, res)? {
        return Ok(vec![face]);
    }
    if let Some(faces) = support_ball::solve(body, plan, asks, all, v, reach, res, budget, stop)? {
        return Ok(faces);
    }
    if let Some(face) = quadric_ball::solve(body, plan, asks, all, v, reach, res, budget, stop)? {
        return Ok(vec![face]);
    }
    let at = ends_at(all, v);
    let n = at.len();
    if n < 3 {
        return Err(CornerError::Faces);
    }
    let mut axes = Vec::with_capacity(n);
    for &x in &at {
        let (c, u) = axis(face_at(all, x)?, x.2)?;
        axes.push((c, u));
    }
    let r = axes.first().map_or(0.0, |(c, _)| c.radius().mm());
    let equal = axes
        .iter()
        .all(|(c, _)| (c.radius().mm() - r).abs() <= 1e-12 * r.abs().max(c.radius().mm()));
    if !equal {
        if n != 3 {
            return Err(CornerError::Faces);
        }
        // two equal rounds and a larger one: the suitcase corner classify routed here
        return Ok(vec![suitcase_ball(body, all, v, &at, &axes, reach, res)?]);
    }
    if n >= 4 {
        let point = body.vertex(v).ok_or(CornerError::Faces)?.point();
        let edges: Vec<EdgeId> = at
            .iter()
            .map(|&x| face_at(all, x).map(|f| f.edge))
            .collect::<Result<_, _>>()?;
        let floor = RIDGE * res.approx().mm();
        match shrunk_apex(body, v, point, &edges, r, floor) {
            Some(Apex::One) => {}
            Some(Apex::Ridge(ridge)) => {
                return ridge_ball(body, all, v, &at, &axes, &ridge, reach, res);
            }
            Some(Apex::Split) | None => return Err(CornerError::Faces),
        }
    }
    let lines: Vec<(Point3, Vec3)> = axes.iter().map(|(c, u)| (c.frame().origin(), *u)).collect();
    let (centre, gap) = meet(&lines).ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    if !(gap <= reach) {
        return Err(CornerError::AxesApart { gap });
    }
    // trim each round's rails at its section through the centre
    let mut feet: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(n);
    for (&x, (_, u)) in at.iter().zip(&axes) {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, centre, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, centre, *u, res, edge)?;
        feet.push([(r0.face, p0), (r1.face, p1)]);
    }
    // each support's two rail ends are one foot
    let mut points: Vec<(FaceId, Point3)> = Vec::with_capacity(n);
    for &(face, p) in feet.iter().flatten() {
        match points.iter().find(|(g, _)| *g == face) {
            Some((_, q)) => {
                let gap = (p - *q).length();
                if !(gap <= reach) {
                    return Err(CornerError::Apart { gap });
                }
            }
            None => points.push((face, p)),
        }
    }
    if points.len() != n {
        return Err(CornerError::Faces);
    }
    let dirs: Vec<Vec3> = points.iter().map(|(_, p)| *p - centre).collect();
    let sphere = sphere_on(centre, r, &dirs)?;
    let mut ribs = Vec::with_capacity(n);
    for (slot, ((&x, (_, u)), pair)) in at.iter().zip(&axes).zip(&feet).enumerate() {
        let [(_, p), (_, q)] = *pair;
        let (curve, over) = arc(centre, *u, r, p, q)?;
        end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(vec![CornerFace {
        vertex: v,
        surface: sphere,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }])
}

/// Solves a corner of four equal rounds whose supports' inner planes meet on one ridge
/// (row `BL29c`; [`shrunk_apex`] found it): the shrunk solid's corner is that edge, so the rounded
/// corner is the sphere about each of its ends and the round about it, `r` from both
/// supports of `ridge.pair` (research 80 "`BL29c` as built").
///
/// Each ball's two rounds (those on its third support) are trimmed at their sections
/// through the point their axes meet, checked within `reach` of the ridge's end and to
/// leave one foot on the third support; each round ends on its section's arc on that
/// sphere. The ridge round's ends are its sections through the two centres, arcs between
/// the feet on the pair's supports, each shared by a sphere and the round; it meets each
/// support of the pair on the line between that support's two feet, each foot checked
/// within `reach` of its end's section of the round. Three faces: two spheres and a
/// cylinder.
#[allow(clippy::too_many_arguments)]
fn ridge_ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    axes: &[(scx_surface::Cylinder, Vec3)],
    ridge: &Ridge,
    reach: f64,
    res: Resolution,
) -> Result<Vec<CornerFace>, CornerError> {
    let n = at.len();
    let r = axes.first().map_or(0.0, |(c, _)| c.radius().mm());
    // the ball each round ends on: the one whose third support it rests on
    let mut side = Vec::with_capacity(n);
    for &x in at {
        let f = face_at(all, x)?;
        let faces = [f.rails[0].face, f.rails[1].face];
        let (k, third) = ridge
            .third
            .iter()
            .enumerate()
            .find(|(_, t)| faces.contains(t))
            .ok_or(CornerError::Faces)?;
        let other = faces.iter().find(|g| *g != third);
        if !other.is_some_and(|g| ridge.pair.contains(g)) {
            return Err(CornerError::Faces);
        }
        side.push(k);
    }
    // each ball's centre: where its two rounds' axes meet, by the ridge's end
    let mut centres = ridge.centres;
    for (k, centre) in centres.iter_mut().enumerate() {
        let lines: Vec<(Point3, Vec3)> = axes
            .iter()
            .zip(&side)
            .filter(|(_, s)| **s == k)
            .map(|((c, u), _)| (c.frame().origin(), *u))
            .collect();
        if lines.len() != 2 {
            return Err(CornerError::Faces);
        }
        let (c, gap) = meet(&lines).ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
        let gap = gap.max((c - *centre).length());
        if !(gap <= reach) {
            return Err(CornerError::AxesApart { gap });
        }
        *centre = c;
    }
    let [c0, c1] = centres;
    let u = (c1 - c0).normalized().ok_or(CornerError::Shape)?.as_vec();
    // trim each round at its section through its ball's centre
    let mut feet: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(n);
    for ((&x, (_, w)), &k) in at.iter().zip(axes).zip(&side) {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let c = centres.get(k).copied().ok_or(CornerError::Faces)?;
        let p0 = trim_rail(body, &surface, r0, x.2, c, *w, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, c, *w, res, edge)?;
        feet.push([(r0.face, p0), (r1.face, p1)]);
    }
    // each ball's foot on a support, one for both its rounds there
    let foot = |k: usize, g: FaceId| -> Result<Point3, CornerError> {
        let mut found: Option<Point3> = None;
        for (pair, _) in feet.iter().zip(&side).filter(|(_, s)| **s == k) {
            for &(h, p) in pair {
                if h != g {
                    continue;
                }
                if let Some(q) = found {
                    let gap = (p - q).length();
                    if !(gap <= reach) {
                        return Err(CornerError::Apart { gap });
                    }
                } else {
                    found = Some(p);
                }
            }
        }
        found.ok_or(CornerError::Faces)
    };
    let [fp, fq] = ridge.pair;
    let mut on_pair = Vec::with_capacity(2);
    let mut faces = Vec::with_capacity(3);
    let mut seams = Vec::with_capacity(2);
    for (k, (&centre, &third)) in centres.iter().zip(&ridge.third).enumerate() {
        let (p, q, t) = (foot(k, fp)?, foot(k, fq)?, foot(k, third)?);
        // the ridge round's end: both feet in its section through the centre, `r` from it
        for w in [p, q] {
            let d = w - centre;
            let gap = d.dot(u).abs().max((d.length() - r).abs());
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        on_pair.push([p, q]);
        let sphere = sphere_on(centre, r, &[p - centre, q - centre, t - centre])?;
        let mut ribs = Vec::with_capacity(3);
        for (slot, ((&x, (_, w)), pair)) in at.iter().zip(axes).zip(&feet).enumerate() {
            if side.get(slot) != Some(&k) {
                continue;
            }
            let [(_, a), (_, b)] = *pair;
            let (curve, over) = arc(centre, *w, r, a, b)?;
            end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
        }
        let (curve, over) = arc(centre, u, r, p, q)?;
        ribs.push((
            n + k,
            pcurve_of(&curve, &sphere, over, res).map_err(CornerError::Pcurve)?,
        ));
        seams.push(Seam {
            slot: n + k,
            curve,
            over,
        });
        let like = at
            .iter()
            .zip(&side)
            .find(|(_, s)| **s == k)
            .map(|(x, _)| *x)
            .ok_or(CornerError::Faces)?;
        faces.push(CornerFace {
            vertex: v,
            surface: sphere,
            ribs,
            like,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: Vec::new(),
            pole: false,
        });
    }
    // the ridge round: about the line through the centres, its seam opposite the patch
    let [[p0, q0], [p1, q1]] = *on_pair.as_slice() else {
        return Err(CornerError::Faces);
    };
    let mid = (p0 - c0) + (q0 - c0);
    let frame = Frame::new(c0, u, -mid).ok_or(CornerError::Shape)?;
    let round = Surface::Cylinder(
        scx_surface::Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
            .map_err(|_| CornerError::Shape)?,
    );
    let mut ribs = Vec::with_capacity(2);
    for s in &seams {
        ribs.push((
            s.slot,
            pcurve_of(&s.curve, &round, s.over, res).map_err(CornerError::Pcurve)?,
        ));
    }
    let mut contacts = Vec::with_capacity(2);
    for (g, a, b) in [(fp, p0, p1), (fq, q0, q1)] {
        let (curve, over) = segment(a, b)?;
        let support = body.face(g).ok_or(CornerError::Faces)?.surface();
        contacts.push(Contact {
            face: g,
            on_corner: pcurve_of(&curve, &round, over, res).map_err(CornerError::Pcurve)?,
            on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
            curve,
            over,
        });
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    faces.push(CornerFace {
        vertex: v,
        surface: round,
        ribs,
        like,
        sides: SidesFrom::Contact,
        contacts,
        seams,
        pole: false,
    });
    Ok(faces)
}

/// The sphere of radius `r` about `centre` whose patch's feet lie along `dirs` from it: the
/// seam opposite the feet, the poles a quarter turn from their middle, the direction as far
/// from every foot (the least-squares solution of `w · d = r²`, exact for three feet). The
/// patch is the feet's spherical polygon (a convex vertex's normals), inside the hemisphere
/// about that middle wherever the feet are. `Wide` where they span a hemisphere.
pub(crate) fn sphere_on(centre: Point3, r: f64, dirs: &[Vec3]) -> Result<Surface, CornerError> {
    // (sum w w^T) d = r² sum w, symmetric: its columns are its rows. Solved for the feet
    // over r (u = w / r: (sum u u^T) d = r sum u, the same direction), so the system is of
    // unit size whatever the radius: a round of 0.001 mm made it of size 1e-6 and its
    // determinant 1e-18, under `solve3`'s floor, read as feet spanning a hemisphere
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for w in dirs {
        let u = *w / r;
        c0 += u * u.x;
        c1 += u * u.y;
        c2 += u * u.z;
        rhs += u;
    }
    let d = solve3([c0, c1, c2], rhs)
        .and_then(Vec3::normalized)
        .ok_or(CornerError::Wide)?
        .as_vec();
    if !dirs.iter().all(|w| w.dot(d) > 1e-9 * r) {
        return Err(CornerError::Wide);
    }
    let first = dirs.first().copied().ok_or(CornerError::Faces)?;
    let frame = Frame::new(centre, d.cross(first), -d).ok_or(CornerError::Shape)?;
    Ok(Surface::Sphere(
        Sphere::new(frame, Length::from_mm(r), Sense::Forward).map_err(|_| CornerError::Shape)?,
    ))
}

/// The circle about `axis` through `centre` from `p` to `q` (both at `radius`), the short way
/// round (under a half turn), and its arc.
pub(crate) fn arc(
    centre: Point3,
    axis: Vec3,
    radius: f64,
    p: Point3,
    q: Point3,
) -> Result<(Curve, Extent1d), CornerError> {
    let (wp, wq) = (p - centre, q - centre);
    let z = if axis.dot(wp.cross(wq)) >= 0.0 {
        axis
    } else {
        -axis
    };
    let frame = Frame::new(centre, z, wp).ok_or(CornerError::Shape)?;
    let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)
        .map_err(|_| CornerError::Shape)?;
    let y = frame.y().as_vec();
    let x_axis = frame.x().as_vec();
    let angle = fmath::atan2(wq.dot(y), wq.dot(x_axis));
    let over = Extent1d::new(0.0, angle)
        .filter(|o| o.length() > 0.0 && angle < core::f64::consts::PI)
        .ok_or(CornerError::Shape)?;
    Ok((Curve::Circle(circle), over))
}

/// Ends face end `x` on rib `curve` over `over` at `slot`, and adds the rib's pcurve on the
/// corner's `surface` to `ribs`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn end_on(
    all: &mut [Vec<BlendFace>],
    x: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    surface: &Surface,
    res: Resolution,
    ribs: &mut Vec<(usize, Curve2)>,
) -> Result<(), CornerError> {
    let on_corner = pcurve_of(curve, surface, over, res).map_err(CornerError::Pcurve)?;
    end_on_with(all, x, v, slot, curve, over, on_corner, res, ribs)
}

/// [`end_on`] with the rib's pcurve on the corner's surface given (`on_corner`, exact by
/// construction: a side of a patch's domain).
#[allow(clippy::too_many_arguments)]
fn end_on_with(
    all: &mut [Vec<BlendFace>],
    x: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    on_corner: Curve2,
    res: Resolution,
    ribs: &mut Vec<(usize, Curve2)>,
) -> Result<(), CornerError> {
    ribs.push((slot, on_corner));
    let f = face_at(all, x)?;
    let rib = rib_on(f, curve, over, res)?;
    if let Some(end) = f.ends.get_mut(x.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot,
            rib,
        };
    }
    Ok(())
}

/// Solves a suitcase corner at `v` (row `BL13`; [`suitcase`] routed it): the large round `R`
/// is trimmed at its section through the torus's centre, where its axis meets the plane of
/// the small axes, and each small round `r` at its section through its axis's foot from the
/// large axis, `R - r` from the centre. The torus (major `R - r`, minor `r`, a horn torus at
/// `R = 2 r`) meets the large round on its outer equator, each small round on a meridian,
/// and the small rounds' shared face on its top circle, a new edge there.
fn suitcase_ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    axes: &[(scx_surface::Cylinder, Vec3)],
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let radius = |k: usize| axes.get(k).map_or(0.0, |(c, _)| c.radius().mm());
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (big, small) = if same(radius(0), radius(1)) {
        (2, [0, 1])
    } else if same(radius(0), radius(2)) {
        (1, [0, 2])
    } else {
        (0, [1, 2])
    };
    let (big_r, r) = (radius(big), radius(small[0]));
    let m = big_r - r;
    let (cb, ub) = axes.get(big).ok_or(CornerError::Faces)?;
    let ob = cb.frame().origin();
    // the centre: the large axis meets the plane of the small axes (square to it)
    let (c0, _) = axes.get(small[0]).ok_or(CornerError::Faces)?;
    let centre = ob + *ub * ub.dot(c0.frame().origin() - ob);
    // each small axis's foot from the large axis, R - r out in that plane
    let mut feet_axis = [centre; 2];
    for (foot, &k) in feet_axis.iter_mut().zip(&small) {
        let (c, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let o = c.frame().origin();
        let f = o + *u * u.dot(centre - o);
        let w = f - centre;
        let gap = w.dot(*ub).abs().max((w.length() - m).abs());
        if !(gap <= reach) {
            return Err(CornerError::AxesApart { gap });
        }
        *foot = f;
    }
    // trim: the large round at the centre's section, each small one at its foot's
    let mut ends: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(3);
    for (k, (&x, (_, u))) in at.iter().zip(axes).enumerate() {
        let q = match small.iter().position(|&s| s == k) {
            Some(i) => feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
            None => centre,
        };
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, q, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, q, *u, res, edge)?;
        ends.push([(r0.face, p0), (r1.face, p1)]);
    }
    let get = |k: usize| ends.get(k).copied().ok_or(CornerError::Faces);
    let (eb, e0, e1) = (get(big)?, get(small[0])?, get(small[1])?);
    // the shared face of the small rounds, and each one's foot there
    let top = e0
        .iter()
        .map(|(g, _)| *g)
        .find(|g| e1.iter().any(|(h, _)| h == g))
        .ok_or(CornerError::Faces)?;
    let on = |e: [(FaceId, Point3); 2], g: FaceId| {
        e.iter()
            .find(|(h, _)| *h == g)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let off = |e: [(FaceId, Point3); 2]| {
        e.iter()
            .find(|(h, _)| *h != top)
            .copied()
            .ok_or(CornerError::Faces)
    };
    let (t0, t1) = (on(e0, top)?, on(e1, top)?);
    // each small round's other foot is the large round's on that face
    for e in [e0, e1] {
        let (g, p) = off(e)?;
        let gap = (p - on(eb, g)?).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    // the torus: z along the large axis toward the corner, the seam opposite the patch
    let mid = (feet_axis[0] - centre) + (feet_axis[1] - centre);
    let frame = Frame::new(centre, *ub, -mid).ok_or(CornerError::Shape)?;
    let torus = if same(m, r) {
        scx_surface::Torus::horn(frame, Length::from_mm(r), Sense::Forward)
    } else {
        scx_surface::Torus::new(
            frame,
            Length::from_mm(m),
            Length::from_mm(r),
            Sense::Forward,
        )
    }
    .map_err(|_| CornerError::Shape)?;
    let surface = Surface::Torus(torus);
    let mut ribs = Vec::with_capacity(3);
    for (k, &x) in at.iter().enumerate() {
        let (_, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let [(_, p), (_, q)] = get(k)?;
        let (curve, over) = match small.iter().position(|&s| s == k) {
            Some(i) => arc(
                feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
                *u,
                r,
                p,
                q,
            )?,
            None => arc(centre, *u, big_r, p, q)?,
        };
        end_on(all, x, v, k, &curve, over, &surface, res, &mut ribs)?;
    }
    // the top circle, R - r about the large axis on the shared face
    let support = body.face(top).ok_or(CornerError::Faces)?.surface();
    let lift = t0 - feet_axis[0];
    let (curve, over) = arc(centre + lift, *ub, m, t0, t1)?;
    let contact = Contact {
        face: top,
        on_corner: pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
        curve,
        over,
    };
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(CornerFace {
        vertex: v,
        surface,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: false,
    })
}

/// Solves a setback corner at `v` (row `BL14d`) on its `hole`: each round's rails trimmed at
/// its section's plane (through the ball's centre, square to the edge), each rail end checked
/// against the section's end on its face within `reach`, and the face's end at `v` the
/// section arc as rib `slot` `i` (section `i`'s round). Gives each section's face end, in
/// the hole's loop order.
pub(crate) fn setback(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    hole: &crate::SetbackHole,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<At>, CornerError> {
    let at = ends_at(all, v);
    if at.len() != hole.sections.len() {
        return Err(CornerError::Faces);
    }
    let mut out = Vec::with_capacity(at.len());
    for (slot, section) in hole.sections.iter().enumerate() {
        let x = *at
            .iter()
            .find(|x| {
                all.get(x.0)
                    .and_then(|f| f.get(x.1))
                    .is_some_and(|f| f.edge == section.edge)
            })
            .ok_or(CornerError::Faces)?;
        let (q, n) = section.plane();
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let net = f.exact.is_none();
        for r in &mut f.rails {
            let want = section
                .faces
                .iter()
                .zip(section.ends)
                .find_map(|(g, e)| (*g == r.face).then_some(e))
                .ok_or(CornerError::Faces)?;
            // a net round's rail (a Gⁿ section's, row PT12) at its foot of the section's end
            let p = if net {
                crate::turn::trim_net_to(body, r, x.2, want, reach, res, edge, budget, stop)?
            } else if matches!(r.curve, Curve::Line(_)) {
                trim_rail(body, &surface, r, x.2, q, n, res, edge)?
            } else {
                // an analytic round on a curved edge (a circle rail, row `PF1128`): its rail at
                // its own foot of the sections end, in the runs period (row `PF898`)
                crate::turn::trim_exact_to(
                    body, &surface, r, x.2, want, reach, res, edge, budget, stop,
                )?;
                r.curve
                    .point(if x.2 == 0 { r.over.min() } else { r.over.max() })
            };
            let gap = (p - want).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let rib = if net {
            crate::turn::rib_on_net(f, &section.curve, section.over, res, budget, stop)?
        } else {
            rib_on(f, &section.curve, section.over, res)?
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib,
            };
        }
        out.push(x);
    }
    Ok(out)
}

impl scx_brep::Located for CornerError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotCylinder { edge }
            | Self::NotPlane { edge }
            | Self::Trim { edge }
            | Self::NotNet { edge }
            | Self::Leaves { edge } => edge.loci(),
            Self::Trace(c0) => c0.at().loci(),
            Self::Mixed(c0) => c0.loci(),
            Self::SplitEndOffSupport { face } | Self::SideCutOffFace { face } => face.loci(),
            Self::Faces
            | Self::NoBall
            | Self::AxesApart { .. }
            | Self::NearStraight { .. }
            | Self::Apart { .. }
            | Self::Wide
            | Self::Shape
            | Self::Pcurve(..)
            | Self::Fit { .. }
            | Self::TeeUnanswered
            | Self::TeeRuns { .. }
            | Self::SectionMitre { .. }
            | Self::Patch
            | Self::EndFace(..)
            | Self::Exhausted(..)
            | Self::Stopped
            | Self::Foot(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for CornerEvent {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::End(c0) => c0.loci(),
            Self::Join(..)
            | Self::Turn(..)
            | Self::Ball
            | Self::Mixed
            | Self::Facet
            | Self::Apex
            | Self::Setback
            | Self::Bridge => Vec::new(),
        }
    }
}

impl scx_brep::Located for LeastSetbackError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Plan(c0) => c0.loci(),
            Self::NotMeet { vertex } => vertex.loci(),
            Self::Setback(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for SetbackError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotLine { edge }
            | Self::NoSize { edge }
            | Self::TooShort { edge, .. }
            | Self::TooLong { edge, .. }
            | Self::LawNotLinear { edge } => edge.loci(),
            Self::NotPlanar { face } | Self::FaceCorner { face } => face.loci(),
            Self::NoVertex { vertex } => vertex.loci(),
            Self::Size { edge, cause } => [edge.loci(), cause.loci()].concat(),
            Self::NeverClears { edge, beside } => [edge.loci(), beside.loci()].concat(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod spokes {
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    const R: f64 = 10.0;

    /// The frame at `o` whose normal leans off z by `tilt` towards x.
    fn frame(o: Point3, tilt: f64) -> Frame {
        let z = Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt));
        Frame::new(o, z, Vec3::new(0.0, 1.0, 0.0)).unwrap()
    }

    fn cylinder(tilt: f64) -> Surface {
        let c = Cylinder::new(
            frame(Point3::ORIGIN, tilt),
            Length::from_mm(R),
            Sense::Forward,
        );
        Surface::Cylinder(c.unwrap())
    }

    fn res() -> Resolution {
        Resolution::DEFAULT
    }

    fn holds(plane: &Surface, support: &Surface, point: Point3, foot: Point3) -> bool {
        spoke_holds(plane, point, SpokeKind::Lean, support, foot, res())
    }

    /// A line on a plane: its far end stands `h` off it, within the approximation tolerance and
    /// past it by a part in a thousand.
    #[test]
    fn a_line_is_held_to_a_plane_within_the_approximation_tolerance() {
        let support = Surface::Plane(Plane::new(frame(Point3::ORIGIN, 0.0)));
        let cut = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap(),
        ));
        for (h, on) in [(0.0, true), (0.999, true), (1.001, false)] {
            let foot = Point3::new(0.0, 3.0, h * res().approx().mm());
            assert_eq!(holds(&cut, &support, Point3::ORIGIN, foot), on, "{h}");
        }
    }

    /// A ruling is held, and a line that drifts off it by up to the approximation tolerance at
    /// its far end, short or long. Past that it is refused, though a short one is near the
    /// cylinder: no edge on the cylinder has such a line.
    #[test]
    fn a_line_on_a_cylinder_is_held_along_a_ruling_only() {
        let support = cylinder(0.0);
        // a plane through the axis
        let axial = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let at = |angle: f64, z: f64| Point3::new(R * fmath::cos(angle), R * fmath::sin(angle), z);
        let drift = res().approx().mm() / R;
        for z in [1.0, 40.0] {
            assert!(holds(&axial, &support, at(0.0, 0.0), at(0.0, z)));
            assert!(holds(&axial, &support, at(0.0, 0.0), at(0.9 * drift, z)));
            assert!(!holds(&axial, &support, at(0.0, 0.0), at(1.1 * drift, z)));
        }
        assert!(!holds(&axial, &support, at(0.0, 0.0), at(0.5, 0.0)));
    }

    /// The arc where a plane cuts a cylinder square is held, and the ellipse where it cuts it
    /// at a slant (row `PF973`), from rounding off square to well off it. A foot off that
    /// ellipse by twice the approximation tolerance is not.
    #[test]
    fn a_square_or_slanted_cut_is_held_and_a_foot_off_it_is_not() {
        let cut = Surface::Plane(Plane::new(frame(Point3::ORIGIN, 0.0)));
        let off = 2.0 * res().approx().mm();
        for tilt in [0.0, 0.9 * FLUSH, 1.1 * FLUSH, 1e-3, 0.3, -0.3] {
            // the plane z = 0 cuts the cylinder where x cos(tilt) and y lie on the circle of R
            let on = |angle: f64, out: f64| {
                Point3::new(
                    (R + out) * fmath::cos(angle) / fmath::cos(tilt),
                    (R + out) * fmath::sin(angle),
                    0.0,
                )
            };
            let support = cylinder(tilt);
            assert!(holds(&cut, &support, on(0.0, 0.0), on(0.5, 0.0)), "{tilt}");
            assert!(holds(&cut, &support, on(0.5, 0.0), on(-1.0, 0.0)), "{tilt}");
            assert!(!holds(&cut, &support, on(0.0, 0.0), on(0.5, off)), "{tilt}");
        }
    }

    /// A plane cuts a sphere in a circle (row `PF974`): the arc of a great circle and of a
    /// small one is held, a foot off the small one by twice the approximation tolerance is
    /// not.
    #[test]
    fn a_planes_cut_of_a_sphere_is_held_and_a_foot_off_it_is_not() {
        let s = Surface::Sphere(
            Sphere::new(
                frame(Point3::ORIGIN, 0.0),
                Length::from_mm(R),
                Sense::Forward,
            )
            .unwrap(),
        );
        let off = 2.0 * res().approx().mm();
        for h in [0.0, 0.6 * R, -0.3 * R] {
            let cut = Surface::Plane(Plane::new(frame(Point3::new(0.0, 0.0, h), 0.0)));
            let rho = (R * R - h * h).sqrt();
            let on = |angle: f64, out: f64| {
                Point3::new(
                    (rho + out) * fmath::cos(angle),
                    (rho + out) * fmath::sin(angle),
                    h,
                )
            };
            assert!(holds(&cut, &s, on(0.0, 0.0), on(0.3, 0.0)), "{h}");
            assert!(holds(&cut, &s, on(1.0, 0.0), on(-0.5, 0.0)), "{h}");
            assert!(!holds(&cut, &s, on(0.0, 0.0), on(0.3, off)), "{h}");
        }
    }

    fn cut(o: Point3, n: Vec3) -> Surface {
        let x = if n.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        Surface::Plane(Plane::new(Frame::new(o, n, x).unwrap()))
    }

    fn torus() -> Surface {
        let t = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(3.0),
            Sense::Forward,
        );
        Surface::Torus(t.unwrap())
    }

    /// The spoke on a torus from `foot` to `point` by the plane `plane`, held on it, with its
    /// ends where they belong and every point of it on the plane.
    fn spoke_on(plane: &Surface, support: &Surface, point: Point3, foot: Point3) -> Curve {
        assert!(holds(plane, support, point, foot));
        let SpokePiece { curve, over, .. } =
            spoke_curve(plane, point, SpokeKind::Lean, support, foot, res()).unwrap();
        let near = res().approx().mm();
        assert!(curve.point(over.min()).distance(foot) <= near);
        assert!(curve.point(over.max()).distance(point) <= near);
        let Surface::Plane(p) = plane else { panic!() };
        let n = Vec3::from(p.frame().z());
        for i in 0..=16 {
            let q = curve.point(over.min() + over.length() * f64::from(i) / 16.0);
            assert!((q - p.frame().origin()).dot(n).abs() <= near, "{i}");
        }
        curve
    }

    /// A plane through a torus's axis cuts it in a meridian: the spoke is the short arc of the
    /// tube's circle from the foot to the vertex (the pin's `calc_end_cap_edges` cuts every side
    /// face by the cap's plane), where the chord was refused.
    #[test]
    fn a_plane_through_a_torus_s_axis_gives_the_tube_s_arc() {
        let support = torus();
        let plane = cut(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0));
        let point = Point3::new(10.0, 0.0, 3.0);
        let a = 0.7_f64;
        let foot = Point3::new(10.0 + 3.0 * fmath::sin(a), 0.0, 3.0 * fmath::cos(a));
        let curve = spoke_on(&plane, &support, point, foot);
        assert!(matches!(curve, Curve::Circle(_)), "{curve:?}");
        let chord = Line::through(foot, point).unwrap();
        let gap = curve_surface_gap(
            &Curve::Line(chord),
            &Extent1d::new(0.0, 1.0).unwrap(),
            &support,
            Aim::Against(res().approx().mm()),
            &mut Budget::new(SPOKE_WORK),
            &Stop::new(),
        );
        assert!(gap.is_ok_and(|g| !(g.upper() <= res().approx().mm())));
    }

    /// A plane along the axis but off it (`x = 8`, between the tube's inner and outer
    /// equators) cuts a torus in a spiric section, which has no closed form: the spoke is the
    /// general intersector's branch, certified on both surfaces, from the foot to the vertex.
    #[test]
    fn a_plane_off_a_torus_s_axis_gives_the_traced_spiric_piece() {
        let support = torus();
        let plane = cut(Point3::new(8.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let point = Point3::new(8.0, 6.0, 3.0);
        let rho = (64.0_f64 + 49.0).sqrt();
        let foot = Point3::new(8.0, 7.0, (9.0 - (rho - 10.0) * (rho - 10.0)).sqrt());
        let curve = spoke_on(&plane, &support, point, foot);
        assert!(matches!(curve, Curve::Nurbs(_)), "{curve:?}");
    }

    /// Row SD293: the spoke's tracing asks `intersect_within`, which leaves a crossing branch
    /// past the tolerance as traced instead of refitting it; the spoke drops every such branch
    /// either way (`spoke_traced`), so the branches it keeps are those of `intersect`, to the
    /// bit, and the traced spiric spoke is one of them.
    #[test]
    fn the_spoke_keeps_the_same_branches_whether_or_not_loose_ones_are_refitted() {
        let support = torus();
        let plane = cut(Point3::new(8.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let point = Point3::new(8.0, 6.0, 3.0);
        let rho = (64.0_f64 + 49.0).sqrt();
        let foot = Point3::new(8.0, 7.0, (9.0 - (rho - 10.0) * (rho - 10.0)).sqrt());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (se, pe) =
            section_windows(&plane, point, &support, foot, res(), &mut budget, &stop).unwrap();
        let within = res().approx();
        let kept = |within_only: bool| {
            let ask = if within_only {
                scx_ssi::general::intersect_within
            } else {
                scx_ssi::general::intersect
            };
            let traced = ask(
                &support,
                &se,
                &plane,
                &pe,
                [Accuracy::ZERO; 2],
                res(),
                within,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let kept: Vec<_> = traced
                .branches
                .into_iter()
                .filter(|b| spoke_traced(b, within))
                .collect();
            (kept, traced.owed)
        };
        let (refitted, owed) = kept(false);
        assert!(!refitted.is_empty());
        assert_eq!(kept(true), (refitted.clone(), owed));
        let Surface::Plane(p) = &plane else { panic!() };
        let piece = section_spoke(p, &plane, point, &support, foot, res()).unwrap();
        assert!(
            refitted.iter().any(|b| {
                let c = Curve::Nurbs(b.curve.clone());
                c == piece.curve || c.reversed() == piece.curve
            }),
            "{:?}",
            piece.curve
        );
    }

    /// A circle lies in the cap's plane by its frame (`proved_in_plane`): its own plane, or
    /// one leaning off it by less than the tolerance over its radius; tilted farther, or
    /// off the plane, it is not, and the next edge is no spoke's.
    #[test]
    fn a_circle_is_proved_in_the_cap_plane_by_its_frame() {
        let circle = |n: Vec3| {
            let f = Frame::new(Point3::new(0.0, 0.0, 7.0), n, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap())
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (tol, z) = (1e-5, Vec3::new(0.0, 0.0, 1.0));
        let on = |c: &Curve, at: f64| proved_in_plane(c, over, Point3::new(5.0, 3.0, at), z, tol);
        assert!(on(&circle(z), 7.0));
        assert!(on(&circle(Vec3::new(0.0, 0.5e-6, 1.0)), 7.0));
        assert!(!on(&circle(Vec3::new(0.0, 2e-6, 1.0)), 7.0));
        assert!(!on(&circle(z), 7.0 + 2e-5));
    }

    /// A slanted plane cuts a cone in an ellipse: the spoke is its short arc.
    #[test]
    fn a_slanted_plane_gives_the_cone_s_ellipse_arc() {
        let half = 0.5_f64;
        let t = fmath::tan(half);
        let cone = scx_surface::Cone::new(Frame::WORLD, Length::from_mm(5.0), half, Sense::Forward);
        let support = Surface::Cone(cone.unwrap());
        let n = Vec3::new(-0.2, 0.0, 1.0);
        let plane = cut(Point3::new(0.0, 0.0, 1.0), n);
        // the point of the cut at azimuth `a`: radius `5 + z t` with `z = 0.2 x + 1`
        let on = |a: f64| {
            let (c, s) = (fmath::cos(a), fmath::sin(a));
            let rho = (5.0 + t) / (1.0 - 0.2 * t * c);
            Point3::new(rho * c, rho * s, 0.2 * rho * c + 1.0)
        };
        let curve = spoke_on(&plane, &support, on(0.3), on(1.1));
        assert!(matches!(curve, Curve::Ellipse(_)), "{curve:?}");
    }

    /// Row `PF1492`: a curved next edge in the cap's plane is split only where the rail's
    /// foot is on the edge itself. An arc that stops a quarter turn short of a foot on its
    /// circle misses it (the circle's own foot there, past the arc's end, is not on it).
    #[test]
    fn curved_in_plane_reads_the_foot_on_the_edge() {
        let arc =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap());
        let ni = Extent1d::new(0.0, scx_num::math::HALF_PI).unwrap();
        let point = Point3::new(R, 0.0, 0.0);
        let at = |a: f64| Point3::new(R * fmath::cos(a), R * fmath::sin(a), 0.0);
        let tol = res().approx().mm();
        let split = |foot: Point3| curved_in_plane(&arc, ni, 0.0, foot, point, Vec3::Z, tol);
        assert_eq!(split(at(0.25 * scx_num::math::PI)), Some(true));
        assert_eq!(split(at(scx_num::math::HALF_PI)), Some(false));
        // half a turn on: on the circle, a quarter turn past the arc's end
        assert_eq!(split(at(scx_num::math::PI)), None);
    }

    /// Row `PF1507`: a rail meets a curved face end on the end itself. A point half a turn
    /// round the end's circle from a quarter arc meets it at the arc's nearer end, not at
    /// the circle's own foot past it; a point beside the arc meets it at its foot.
    #[test]
    fn a_rail_meets_a_curved_end_on_the_end_itself() {
        let arc =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap());
        let ni = Extent1d::new(0.0, scx_num::math::HALF_PI).unwrap();
        let at = |a: f64, r: f64| Point3::new(r * fmath::cos(a), r * fmath::sin(a), 0.0);
        let past = met_on_end(&arc, &ni, at(0.9 * scx_num::math::PI, 1.5 * R)).unwrap();
        assert!(
            (past - at(scx_num::math::HALF_PI, R)).length() < 1e-12,
            "{past:?}"
        );
        let beside = met_on_end(&arc, &ni, at(0.25 * scx_num::math::PI, 1.5 * R)).unwrap();
        assert!(
            (beside - at(0.25 * scx_num::math::PI, R)).length() < 1e-12,
            "{beside:?}"
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tangency {
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::*;

    /// A prism 4 high over the profile through `points`.
    fn prism(points: &[[f64; 2]]) -> Brep {
        let doc = Document::default();
        let n = points.len();
        let segs = (0..n)
            .map(|i| {
                let (a, b) = (points[i], points[(i + 1) % n]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The upright edge over `(x, y)`.
    fn upright(body: &Brep, x: f64, y: f64) -> EdgeId {
        body.edges()
            .find(|e| {
                [e.start().point(), e.end().point()]
                    .iter()
                    .all(|p| (p.x - x).abs() < 1e-9 && (p.y - y).abs() < 1e-9)
            })
            .unwrap()
            .id()
    }

    /// RD18: a decided answer owes nothing. The upright edge in the middle of a straight side
    /// split in two lies between two faces on one plane, so it is tangent; a corner's is not.
    /// Neither read refuses a foot, so neither is handed up owing [`Owed::PinRetry`] (the
    /// refused foot itself is not built here: coord test-gaps).
    #[test]
    fn a_decided_tangency_owes_no_retry() {
        let b = prism(&[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for ((x, y), want) in [
            ((5.0, 0.0), true),
            ((10.0, 0.0), false),
            ((0.0, 6.0), false),
        ] {
            let e = upright(&b, x, y);
            let v = b.edge(e).unwrap().start().id();
            let got = tangent_at(&b, e, v, &mut budget, &stop).unwrap();
            assert_eq!(got, Retried::clean(want), "({x}, {y})");
        }
    }
}

#[cfg(test)]
mod crossing {
    use super::*;

    /// A rail bent along x (`t^3 + t`), crossing the plane `x = 0.3` once in `[0, 1]`.
    fn rail(t: f64) -> Point3 {
        Point3::new(t * t * t + t, t * t, 0.0)
    }

    /// Row SD8: the settled crossing lies on the plane to rounding, where the first end within
    /// `tol` may stand anywhere within it; neither is found where no span brackets the plane.
    #[test]
    fn a_settled_crossing_lies_on_the_plane_to_rounding() {
        let plane = (Point3::new(0.3, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let off = |t: f64| rail(t).x - 0.3;
        let tol = 1e-3;
        let within = crossing_refined(rail, plane, 0.0, [[0.0, 1.0]], tol, false).unwrap();
        assert!(off(within).abs() <= tol, "{}", off(within));
        let settled = crossing_refined(rail, plane, 0.0, [[0.0, 1.0]], tol, true).unwrap();
        assert!(off(settled).abs() <= 4.0 * f64::EPSILON, "{}", off(settled));
        assert!(off(settled).abs() <= off(within).abs());
        assert_eq!(
            crossing_refined(rail, plane, 0.0, [[0.5, 1.0]], tol, true),
            None
        );
    }
}

#[cfg(test)]
mod setback_style {
    use super::*;

    /// The setback style's refusals by corner kind (row `PF5890`, Brett D85), read at a corner
    /// of two or more rounds, with `Auto`'s route a closed form: every kind it does not set
    /// back is refused by name, the end's among them (two rounds vanishing at one vertex,
    /// which no plain solid reaches), unless `Auto`'s route is already the setback fill; a
    /// join only where `Auto` cuts it on a mitre (the crossed cliff).
    #[test]
    fn the_setback_style_refuses_each_kind_it_does_not_set_back() {
        let built = |e| CornerRoute::Built(e);
        let ball = built(CornerEvent::Ball);
        let auto = TurnChoice::Auto;
        let read = |kind, turn, route: &CornerRoute| setback_refused_kind(kind, turn, route);
        let cases = [
            (
                CornerKind::Meet {
                    bend: Some(Bend::Convex),
                },
                auto,
                None,
            ),
            (CornerKind::Turn, auto, None),
            (CornerKind::Turn, TurnChoice::MitreFirst, None),
            (
                CornerKind::Turn,
                TurnChoice::Mitre,
                Some(SetbackStyleWhy::ExplicitTurn),
            ),
            (
                CornerKind::Turn,
                TurnChoice::Swept,
                Some(SetbackStyleWhy::ExplicitTurn),
            ),
            (CornerKind::Mixed, auto, Some(SetbackStyleWhy::Mixed)),
            (
                CornerKind::Meet { bend: None },
                auto,
                Some(SetbackStyleWhy::Mixed),
            ),
            (
                CornerKind::End(EndKind::Vanishes),
                auto,
                Some(SetbackStyleWhy::End),
            ),
            (CornerKind::Bridge, auto, Some(SetbackStyleWhy::Bridge)),
        ];
        for (kind, turn, why) in cases {
            assert_eq!(read(kind, turn, &ball), why, "{kind:?} {turn:?}");
        }
        // joins by `Auto`'s own route there: a continuation (plain, a cliff, the step) is not
        // refused, nor the unequal join `Auto` sets back; the crossed cliff `Auto` cuts on a
        // mitre (#19144) is
        let mitre = built(CornerEvent::Turn(TurnKind::Mitre));
        let unequal = CornerRoute::ViaSetback {
            event: CornerEvent::Join(JoinKind::Unequal),
            why: SetbackWhy::UnequalSizes,
            fallback: None,
        };
        let joins = [
            (
                JoinKind::Plain,
                built(CornerEvent::Join(JoinKind::Plain)),
                None,
            ),
            (
                JoinKind::Cliff,
                built(CornerEvent::Join(JoinKind::Cliff)),
                None,
            ),
            (JoinKind::Unequal, unequal, None),
            (JoinKind::Cliff, mitre, Some(SetbackStyleWhy::CrossedCliff)),
        ];
        for (join, route, why) in joins {
            assert_eq!(
                read(CornerKind::Join(join), auto, &route),
                why,
                "{join:?} {route:?}"
            );
        }
        // `Auto` sets it back itself: the setback builds it
        let filled = CornerRoute::ViaSetback {
            event: CornerEvent::Mixed,
            why: SetbackWhy::MixedConvexity,
            fallback: None,
        };
        assert_eq!(read(CornerKind::Mixed, auto, &filled), None);
        assert_eq!(
            read(
                CornerKind::End(EndKind::Vanishes),
                auto,
                &built(CornerEvent::Setback)
            ),
            None
        );
        for why in [
            SetbackStyleWhy::Mixed,
            SetbackStyleWhy::ExplicitTurn,
            SetbackStyleWhy::End,
            SetbackStyleWhy::Bridge,
            SetbackStyleWhy::CrossedCliff,
        ] {
            assert!(why.to_string().ends_with("try Auto"), "{why:?}");
            assert_eq!(why.kind(), ErrorKind::Unsupported);
        }
    }
}
