// Written for solidcorex. Apache-2.0.
//! Faces deleted and the gap closed by their neighbours (research 78 LO5, §2.6):
//! [`delete_faces`].
//!
//! With `G` the deleted faces and `N` the faces left that share an edge with them, the
//! neighbours' uses of edges on `G` chain into closed gap cycles, one or more per connected
//! piece of `G`. A piece closes in one of these ways, each exact:
//!
//! - **Loop drop.** Every cycle of the piece is a whole loop of one neighbour and that loop
//!   is a hole of it (a boss's foot, a pocket's or hole's rim): the loop is taken off and the
//!   neighbour's own surface covers the gap. No geometry is computed, so the neighbour may be
//!   any surface.
//! - **Collapse.** One cycle runs over distinct neighbours with a single
//!   spoke outside the gap at each junction. Three analytic or NURBS
//!   neighbours, or more planes around a truncated apex, can meet in
//!   a point. The junctions merge there and the spokes extend to it.
//!   Four neighbours close to an edge: for each pair of opposite neighbours `(n_t, n_t+2)`
//!   the two junction pairs move to where the spokes meet the opposite face, and the new
//!   edge is the closed-form intersection of the pair through both points. Exactly one
//!   pair must close; two is [`DeleteUnsupported::Ambiguous`] and none is
//!   [`DeleteRefusal::GapDoesNotClose`]. A chamfer and a frustum's top close so. Of three
//!   runs, one junction may be kept instead, its two runs' faces already meeting through it
//!   and a face beyond met there only (a notch beside a plug, #26099): the other two merge
//!   at the point and the kept one takes a new edge to it ([`kept_corner`]).
//! - **Lens.** The cycle runs over two neighbours whose junctions' spokes are two edges of
//!   one closed curve the deleted face cut short (a flat across a cylinder's rim): one spoke
//!   runs on along the curve to the other's junction ([`lens`]).
//! - **Ring** (LO6). The piece has two cycles of one closed edge each, on two distinct
//!   analytic neighbours (a ring round's rails): they close to one closed edge, the closed
//!   piece of the neighbours' closed-form section nearest the gap, and the two cycles'
//!   vertices merge on it, each carrying at most one spoke (a seam) along.
//! - **Split ring** (`CO34b`). A ring round split by seams into `n >= 2` faces: two cycles of
//!   `n` edges each, on two distinct analytic neighbours, whose vertices the round's cross
//!   edges pair one to one. The neighbours close to the same closed piece of their section
//!   as a ring's, cut at the `n` junctions, where each pair of vertices merges (on a spoke's
//!   hit with the other neighbour, else at their midpoint's foot) and each rail is replaced by
//!   the new edge between its ends' junctions.
//! - **Seam in a run** (PF645, #23106). A collapse's run may hold a vertex its own face's seam
//!   ends on (a cylinder wall a notch cuts): the seam is carried along its line to the new
//!   edge, which is cut there. A fuse carries it so too, onto a side face's new edge (a slot
//!   across a screw head over the head's seam).
//! - **Ring with holes** (PF646, PF677, #23106). A rim round that holes cut has a cycle for
//!   each hole through it alone, and a rail broken by the wall's arcs where a hole lies across
//!   that rail. The side and the top close to the sharp rim as a ring's neighbours do, and
//!   each hole wall runs on to the one of them it comes out through ([`mouths`]).
//! - **Fuse** (LO12). Where a four-run collapse has no meeting pair, or a ring's neighbours'
//!   section is the whole surface, because the two neighbours are one surface (decided
//!   exactly on their stored numbers: one plane, one cylinder or one cone, however their
//!   frames are placed), they become one face: a collapse's other two neighbours take a new
//!   edge straight on along their spokes, and the far neighbour of the pair takes those edges
//!   and the near one's run in place of its own; a ring keeps one rail, which the other
//!   neighbour takes in place of its own, its seam run on to the kept vertex. The fused faces
//!   take one stored surface and the heal merges them across the kept edges. Surfaces meant
//!   to be one but rounded apart are not one, and the gap stays refused. A face paired with
//!   itself fuses the short way round its turn, or past half a turn where it closes round
//!   over the gap, bounded by the new edges' circles alone (a shaft's flat past the axis,
//!   PF3099, the pin's `wraps_loops`).
//! - **Continued neighbours.** A collapse's NURBS neighbour is continued past its domain
//!   before its meets are sought, as the pin's fillet removal grows a face
//!   (`blend/fillet_removal.rs`, `grow_face`, `intersect_tangent_surfaces`): its domain grows
//!   by twice its length each way (the pin's `expand_relative(2.0)`) and its end pieces'
//!   polynomials run on over the growth ([`scx_surface::extend`], exact). The continued
//!   surface is the one the meets are traced on and the one the face keeps; a refused
//!   extension leaves the surface as it was. Edges on a continued or NURBS surface take
//!   fitted pcurves.
//!
//! The predicate of §2.6 (a closure through other faces needs the Boolean branch) is checked
//! conservatively: a face outside `G` and `N` whose box meets the closing patch's box (the
//! deleted faces' boxes, a NURBS one's met with its control points' box over its uv box
//! (`gap_box`), the new points and the new edge) is
//! [`DeleteUnsupported::MeetsOtherFaces`], unless it is a polygon certified clear of the heal
//! (`clears`), a cylinder wider than the heal (`beyond`), or a face whose exact NURBS image
//! keeps out of the heal's boxes patch by patch on its control net (`net_apart`, the pin's
//! patch validation); a cap's gate takes only the box certificates, a surface keeping out of
//! the boxes (`misses_boxes`) and `net_apart` (PF2113).
//! A collapse's NURBS spoke runs on along its two faces' meet past its
//! knots (`run_on`). The exact geometry reuses LO3's engine: the
//! closed-form section of two surfaces, the curve-surface hit nearest the old point, and an
//! edge's interval between moved ends (refused where the ends cross).
//!
//! Every edge of `G` goes, every vertex left on no edge goes, the touched neighbours get
//! exact pcurves ([`Draft::write_pcurves`](scx_brep::Draft::write_pcurves)), the spokes and
//! the new edge are healed across and the draft finishes.
//!
//! [`Rebuild::PlanarCap`] (for [`crate::defeature`]) asks instead that each cycle be capped by
//! its plane: a cycle off every plane is [`DeleteRefusal::LoopNotPlanar`], a cap on a plane
//! neighbour's own plane is its loop dropped, and any other cap is a new plane face on the gap
//! edges (`capped`); a face whose box meets a capped piece's is named. The result contract is not run
//! (research 78 R11). The input is read only.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Raise, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, FaceSide, Given,
    LoopRecord, ShellId, UseGeom, VertexId, VertexRecord,
};
use scx_curve::plane_of::PlaneError;
use scx_curve::{Curve, Curve2, CurveError, Unsupported as CurveUnsupported};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Mark, Proofs, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::patch_tree::patch_box;
use scx_ssi::analytic::Contact;
use scx_surface::{Cylinder, Plane, Surface, SurfaceError};

use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::reach::SupportReach;
use crate::replace::{
    NewCurve, ReplaceRefusal, ReplaceUnsupported, Sampled, Taken, Work, absent, closure,
    is_analytic, run_holding, uses_within,
};
pub(crate) use held::Held;

pub(crate) mod extended;
mod flat;
mod held;
mod lens;
mod mouths;
mod prism;
mod rebuild;
mod rejoin;
mod sections;
impl scx_brep::Located for DeleteRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::PatchIntersectsFace { face }
            | Self::PatchEnclosesFace { face }
            | Self::IncompleteChain { face }
            | Self::BadReach { face }
            | Self::Disconnected { face } => face.loci(),
            Self::GapDoesNotClose { faces, .. } | Self::LoopNotPlanar { faces } => faces.loci(),
            Self::InsufficientReach { faces, supports } => [faces.loci(), supports.loci()].concat(),
            Self::LoopDoesNotSplit { edge }
            | Self::NotALoopEdge { edge }
            | Self::LoopRebuildsDiffer { edge } => edge.loci(),
            Self::LaterRoundCorner { face, by } => [face.loci(), by.loci()].concat(),
            Self::NoNeighbours | Self::LoopCount { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for DeleteUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NeighbourCount { faces, .. }
            | Self::MixedLoops { faces }
            | Self::MeetsOtherFaces { faces }
            | Self::Ambiguous { faces }
            | Self::PlanarCap { faces } => faces.loci(),
            Self::LoopRebuild { edge }
            | Self::TangentMeet { edge }
            | Self::NonManifold { edge } => edge.loci(),
            Self::RepeatedNeighbour { face }
            | Self::Surface { face }
            | Self::LoopSense { face }
            | Self::Interacting { face }
            | Self::BlendSideUnextended { face, .. } => face.loci(),
            Self::Junction { vertex } | Self::Pinched { vertex } => vertex.loci(),
        }
    }
}

#[cfg(test)]
mod tests;
mod tips;

/// Nothing is skipped by a deletion: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Deleted {}

impl scx_brep::op::NoSkips for Deleted {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// Why a gap does not close.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NoClosure {
    /// The neighbours do not meet where the gap could close: parallel or missing meets, a
    /// spoke that would run backwards, or a new edge through neither point.
    NoMeet,
    /// The cycle is a neighbour's outer loop: dropping it leaves the face unbounded.
    OuterBoundary,
    /// The cycle is one circle round a cylinder neighbour's axis (the wall of a deleted
    /// cap) and the cap is not one [`NoClosure::NotEnclosed`] decides (a plane cap is that
    /// case, as the pin names it): the cylinder runs on without end past it, so nothing
    /// closes the gap.
    Unbounded,
    /// Every neighbour holds the lines along one direction, and the gap's cycle winds round
    /// it. However far they run on, the neighbours never enclose the gap ([`prism`], PF1245,
    /// the pin's `open_piece_limit` `NotEnclosed`).
    NotEnclosed,
    /// The neighbours extended round the gap leave a piece open off it, and two of them meet
    /// there within the parallel angle ([`scx_num::consts::PARALLEL_ANGLE_DEG`]) all along an
    /// edge: they meet only tangentially (the pin's `open_piece_limit` `TangentNeighbours`).
    TangentNeighbours,
}

/// Why a deletion is refused: the input asks for a gap that cannot be closed.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum DeleteRefusal {
    /// A retained face crosses, or touches at a point, a surface the heal extends, inside the
    /// patch's reach: the healed body would have the face through its own new face (or a
    /// pinch where a point of it meets the new face). Named for the least such face.
    PatchIntersectsFace {
        /// The face the patch meets.
        face: FaceId,
    },
    /// A retained face lies wholly inside the material the heal adds: the healed body would
    /// swallow it. Named for the least such face.
    PatchEnclosesFace {
        /// The face the patch swallows.
        face: FaceId,
    },
    /// The faces' gap does not close by its neighbours alone.
    GapDoesNotClose {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
        /// Why.
        why: NoClosure,
    },
    /// The faces share an edge with no face left: they are whole shells.
    NoNeighbours,
    /// The faces are rounds of one tangent chain that runs on into a round left in the
    /// body: the gap does not close until every round of the chain goes too (the pin's
    /// fillet-chain removal refuses a band whose end is tangent to an unselected round,
    /// `blend/fillet_removal/chain.rs`, `AdjacentEdgesTangent`). Named for the least
    /// such round left.
    IncompleteChain {
        /// A round of the chain that is not among the faces.
        face: FaceId,
    },
    /// The reach given a ring's supports does not close its gap (`PT39`, the pin's
    /// `InsufficientAnnularReach`): each support with the reach given and a reach that,
    /// with the other's, is enough ([`crate::delete_faces_within`]).
    InsufficientReach {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
        /// The supports given a reach (a ring's two; a collapse's run faces), ascending by
        /// face.
        supports: Vec<SupportReach>,
    },
    /// A reach that is not a length of zero or more.
    BadReach {
        /// The face it was given.
        face: FaceId,
    },
    /// A planar cap is asked for and a gap cycle does not lie in a plane (the pin's
    /// `DefeatureFailure::LoopNotPlanar`): no plane holds the cycle's edges within the
    /// intersection tolerance, shown on their control hulls ([`scx_curve::plane_of`]).
    LoopNotPlanar {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
    },
    /// A feature's loop edge does not part the faces reached from its seed from the rest
    /// ([`crate::Feature::bounded_by`], the pin's `LoopDoesNotSplitBody`): it has other than
    /// two fins, or both lie on one side.
    LoopDoesNotSplit {
        /// The edge.
        edge: EdgeId,
    },
    /// The faces are not one connected group: a removal that takes a feature as one group
    /// ([`crate::remove_round_junction`], [`crate::remove_crossing_pair`]) does not take some
    /// of it and leave the rest (the pin's `remove_extended_feature`, which refuses a feature
    /// its `add_feature` grew from the first face short of the selection).
    Disconnected {
        /// The least face not joined to the least face of the selection.
        face: FaceId,
    },
    /// The faces' boundary has other than the loops the removal is for: one for a round
    /// junction, two for a crossing pair (the pin's `remove_extended_feature`
    /// `boundary_count`).
    LoopCount {
        /// The loops the removal is for.
        want: usize,
        /// The loops the faces' boundary has.
        got: usize,
    },
    /// A loop's own rebuild ([`crate::Feature::loop_closed_by`]) names an edge on no gap cycle
    /// of the deleted faces.
    NotALoopEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// Two loops' own rebuilds name edges of one gap cycle and differ (the pin's loop has one
    /// rebuild type).
    LoopRebuildsDiffer {
        /// The second edge read.
        edge: EdgeId,
    },
    /// A deleted round ends in `face`, the free-form corner patch of a round made after it
    /// (another radius), and neither its neighbours close the gap nor taking that later round
    /// off and putting it back on the sharp edge does (pin #30837, SolidCraft's
    /// `corner_patch_refusal`; `scx_blend::delete_faces_past_later_round`). Take the later round
    /// off first, or the feature that made `by`.
    LaterRoundCorner {
        /// The later round's corner patch.
        face: FaceId,
        /// The deleted face that ends in it.
        by: FaceId,
    },
}

/// What a deletion does not heal yet.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeleteUnsupported {
    /// A piece's gap runs over other than three or four neighbours in one cycle (a slot
    /// end over five, a ring groove over two), and is not a ring of two single-edge cycles
    /// nor a lens whose two spokes lie on one closed curve.
    NeighbourCount {
        /// The deleted faces of the piece.
        faces: Vec<FaceId>,
        /// The runs of the cycle.
        count: usize,
    },
    /// A cycle closed by the feature's own patch ([`Rebuild::FromFeature`], for the cycle or
    /// under it) that the patch does not take yet: on one deleted face but not the whole of
    /// one of its inner loops, whose loop reversed bounds no region (a band's circle), over
    /// deleted faces whose rings the extended closure does not take, or with a gap edge cut
    /// short by another ring.
    LoopRebuild {
        /// The loop's edge.
        edge: EdgeId,
    },
    /// A piece has several cycles and not all of them are whole hole loops.
    MixedLoops {
        /// The deleted faces of the piece.
        faces: Vec<FaceId>,
    },
    /// A neighbour comes twice round one cycle.
    RepeatedNeighbour {
        /// The face.
        face: FaceId,
    },
    /// A junction with other than one spoke between its two runs, or a vertex inside a run
    /// with an edge off the gap.
    Junction {
        /// The vertex.
        vertex: VertexId,
    },
    /// Two gap uses start at one vertex, or a chain does not close.
    Pinched {
        /// The vertex.
        vertex: VertexId,
    },
    /// A collapsing neighbour is on a surface that is neither analytic nor NURBS (a procedural one).
    Surface {
        /// The face.
        face: FaceId,
    },
    /// A hole loop whose sense does not show (a loop round a cylinder, an unproved area).
    LoopSense {
        /// The face.
        face: FaceId,
    },
    /// Faces outside the gap meet the closing patch's box: the Boolean branch (§2.6, Q3).
    MeetsOtherFaces {
        /// The faces, ascending.
        faces: Vec<FaceId>,
    },
    /// Both pairs of opposite neighbours close the gap.
    Ambiguous {
        /// The deleted faces of the piece.
        faces: Vec<FaceId>,
    },
    /// Two pieces share a junction, a spoke or a loop.
    Interacting {
        /// A face of the second piece.
        face: FaceId,
    },
    /// The new edge's surfaces meet tangent.
    TangentMeet {
        /// A gap edge of the face pair.
        edge: EdgeId,
    },
    /// An edge with other than two fins.
    NonManifold {
        /// The edge.
        edge: EdgeId,
    },
    /// A planar cap whose cycle's edges have no control hull to show a plane on (a weight
    /// not positive), or whose plane's tests overflow.
    PlanarCap {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
    },
    /// A band's blend side whose own extension to the cap is refused or not supported
    /// (row PF2431): the band is not closed on a side it cannot grow.
    BlendSideUnextended {
        /// The blend face.
        face: FaceId,
        /// The extension's cause, by its stable name ([`SurfaceError::name`]).
        cause: &'static str,
    },
}

/// How a deletion closes its gap: the pin's base rebuild type (`blend/feature_executive.rs`,
/// `RebuildBrepType`), for [`crate::defeature`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum Rebuild {
    /// The neighbours run on to close it (module docs), the pin's `ExtendSurface`.
    #[default]
    Extend,
    /// Each gap cycle is capped by the plane it lies in, the pin's `PlanarCap`: a cycle off
    /// every plane is [`DeleteRefusal::LoopNotPlanar`]. A cap on a plane neighbour's own
    /// plane, the cycle a whole loop of it, is that loop dropped; any other is a new face.
    PlanarCap,
    /// The gap is left open, the pin's `None` (an empty patch, `build_patch`): the body less
    /// the faces, open along the edges they shared with the faces left, as
    /// [`crate::remove_faces`] gives it. A solid becomes a sheet. For one loop
    /// ([`crate::Feature::loop_closed_by`]) only that loop is left open; the others close.
    None,
    /// The gap is closed by the feature's own faces running on past its loops, the pin's
    /// `FromOtherBrep` with the feature B-rep rebuilt by `ExtendSurface`: the body less the
    /// feature's own body ([`crate::defeature`]'s module docs). Only [`crate::defeature`] and
    /// [`crate::separate`] take it; a deletion of faces alone closes as [`Rebuild::Extend`].
    /// With loops of their own ([`crate::Feature::loop_closed_by`]), each cycle it closes is
    /// the deleted face's own surface inside it, where the cycle is one of that face's inner
    /// loops (the pin's per-loop `FromOtherBrep`, PF2133, PF2134).
    FromFeature,
}

/// `body` less `faces`, the gap left open ([`Rebuild::None`]): [`crate::remove_faces`]'s
/// body, changes and work.
fn left_open(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Done<Deleted>, LocalError> {
    let open = crate::remove_faces(body, faces, cx)?.done;
    let report = Report {
        warnings: open.report.warnings,
        skipped: Vec::new(),
        raised: open.report.raised,
        work: open.report.work,
    };
    Ok(Done::new(open.body, open.changes, report))
}

/// `body` less `faces`, the gap closed by the neighbours (module docs).
///
/// `faces` may come in any order; a face listed twice is one pick. The work in the report is the
/// closed-form surface intersections plus the curve-surface intersections made.
///
/// # Errors
///
/// - [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`]
///   and [`LocalRefusal::EveryFace`] as [`remove_faces`](crate::remove_faces);
///   [`LocalRefusal::Delete`] for a gap that does not close ([`DeleteRefusal`]). A face
///   listed twice is one pick.
/// - [`LocalCause::WireOrVertex`] for a body with a wire edge or a lone vertex, and
///   [`LocalCause::Delete`] for gaps not healed yet ([`DeleteUnsupported`]).
/// - A [`LocalDefect`] when a stage's own postcondition failed; [`LocalError::Stopped`] when
///   the stop flag was set.
pub fn delete_faces(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    delete_faces_within(body, faces, &BTreeMap::new(), cx)
}

/// [`delete_faces`] at the extended closure's automatic distance alone
/// ([`Distances::Automatic`]): for the operations built on a deletion (a round junction's or a
/// blend's removal, a pass, a draft's rim), whose pin routes do not retry shorter distances.
pub(crate) fn delete_once(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    delete_by(
        body,
        faces,
        &BTreeMap::new(),
        true,
        (Rebuild::Extend, &[]),
        cx,
    )
}

/// [`delete_faces`] with each face of `reach` grown at most that far (`PT39`, the pin's
/// support extension distance): a ring's supports along their meridians from their rims
/// ([`crate::reach`]'s module docs). A face not in `reach` grows without bound, and one the
/// closure does not grow meets any reach.
///
/// # Errors
///
/// Those of [`delete_faces`]; [`DeleteRefusal::InsufficientReach`] with a reach that is
/// enough, [`DeleteRefusal::BadReach`] for a negative or not finite reach and
/// [`LocalRefusal::NoFace`] for a reach on a face not in `body`.
pub fn delete_faces_within(
    body: &Brep,
    faces: &[FaceId],
    reach: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    delete_facing(
        body,
        faces,
        reach,
        true,
        (Rebuild::Extend, &[]),
        (Facing::Out, Distances::Shorter),
        cx,
    )
    .map(|(done, _)| done)
}

/// [`delete_faces_within`] with the gap closed as `rebuild` says: each gap cycle holding an
/// edge of its loops as that edge's rebuild says, every other cycle as its first (the pin's
/// per-loop `base_rb_type`, PF1184). A reach that is not `strict` bounds only the closures
/// that measure their growth (a ring's); the others take no reach, as though none were given.
pub(crate) fn delete_by(
    body: &Brep,
    faces: &[FaceId],
    reach: &BTreeMap<FaceId, Length>,
    strict: bool,
    rebuild: (Rebuild, &[(EdgeId, Rebuild)]),
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    delete_facing(
        body,
        faces,
        reach,
        strict,
        rebuild,
        (Facing::Out, Distances::Automatic),
        cx,
    )
    .map(|(done, _)| done)
}

/// The extension distances the extended closure tries ([`extended`]): the pin's Delete Face
/// tries shorter ones where its own leaves the patch open (`heal_extending_curved`, with
/// `remove_extending_neighbours_retrying`); its defeature (`remove_extending_neighbours`,
/// the feature executive) takes its own alone.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Distances {
    /// The automatic distance alone.
    Automatic,
    /// The automatic distance, then the shorter ones.
    Shorter,
}

/// Which way the body a closure leaves may face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Facing {
    /// Out, as the body was: a closure that encloses the side its faces look away from is
    /// refused at the finish (an inward shell).
    Out,
    /// Either way: a solid region the closure leaves inside out is turned the right way out
    /// ([`Draft::turn_inside_out`], the pin's `stitch_and_orient`), for a feature's own body
    /// closed round its hollow ([`crate::defeature`]).
    Either,
}

/// [`delete_by`] with the closure's body facing as `facing` says, and whether a region was
/// turned the right way out.
pub(crate) fn delete_facing(
    body: &Brep,
    faces: &[FaceId],
    reach: &BTreeMap<FaceId, Length>,
    strict: bool,
    rebuild: (Rebuild, &[(EdgeId, Rebuild)]),
    facing: (Facing, Distances),
    cx: &mut Cx<'_>,
) -> Result<(Done<Deleted>, bool), LocalError> {
    // the notes of the operations run inside the closures (the trims' sections and splits,
    // read and set aside) are the result's (row PF3476)
    let mark = cx.scratch.owed_mark();
    let (mut done, turned) = closed_facing(body, faces, reach, strict, rebuild, facing, cx)?;
    done.settle(cx.scratch, mark);
    Ok((done, turned))
}

/// [`delete_facing`] before its notes are settled.
fn closed_facing(
    body: &Brep,
    faces: &[FaceId],
    reach: &BTreeMap<FaceId, Length>,
    strict: bool,
    (rebuild, loops): (Rebuild, &[(EdgeId, Rebuild)]),
    (facing, distances): (Facing, Distances),
    cx: &mut Cx<'_>,
) -> Result<(Done<Deleted>, bool), LocalError> {
    for (&f, l) in reach {
        if body.face(f).is_none() {
            return Err(LocalRefusal::NoFace(f).into());
        }
        if !(l.mm() >= 0.0 && l.mm().is_finite()) {
            return Err(DeleteRefusal::BadReach { face: f }.into());
        }
    }
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    // A face picked twice is one pick (docs/07 section 12 rule 5).
    let mut gone = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(LocalRefusal::NoFace(f).into());
        }
        gone.insert(f);
    }
    if gone.len() == body.faces().len() {
        return Err(LocalRefusal::EveryFace.into());
    }
    if rebuild == Rebuild::None && loops.iter().all(|(_, r)| *r == Rebuild::None) {
        let once: Vec<FaceId> = gone.iter().copied().collect();
        return left_open(body, &once, cx).map(|done| (done, false));
    }
    let wired = body
        .shells()
        .any(|s| s.wires().next().is_some() || s.lone_vertices().next().is_some());
    if wired {
        return Err(LocalCause::WireOrVertex.into());
    }
    // Deleted pieces of a split plane face, each joined on its plane to a piece that stays:
    // that piece covers them, and nothing else moves (#32212, the pin's `rejoin_split_pieces`,
    // tried before any other heal). Only the plain heal: no reach, no other rebuild.
    let plain = rebuild == Rebuild::Extend
        && loops.iter().all(|(_, r)| *r == Rebuild::Extend)
        && reach.is_empty()
        && facing == Facing::Out;
    if plain && let Some(done) = rejoin::rejoin_split_pieces(body, &gone, cx)? {
        return Ok((done, false));
    }
    let tol = res.xsect().mm();
    if let Some(wider) = round_junction(body, &gone, tol) {
        gone = wider;
    }
    // Pieces joined by shared edges that touch only at vertices (two rounds of a mitre's
    // halves, meeting at its tips) pinch the gap there: each piece is taken off on its own, in
    // turn, as the pin's fillet removal takes its groups (`joined_groups`, `delete_group`).
    if let Some(groups) = pinched_groups(body, &gone)? {
        return delete_groups(
            body,
            &groups,
            reach,
            strict,
            (rebuild, loops),
            (facing, distances),
            cx,
        );
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut budget: Budget = cx.budget();
    let mut work = planning(body, (res, tol), &mut budget, cx.stop, distances);
    // What `apply` refuses is returned as it is; the fallbacks below are for the plan, and for
    // the loops it leaves to be checked once built.
    let made = plan(&mut work, &gone, reach, strict, (rebuild, loops), cx)
        .map_err(lift)
        .and_then(
            |plan| match apply(body, &gone, &plan, facing, work.budget, cx) {
                Ok(made) => {
                    let crossed = plan
                        .apart
                        .iter()
                        .find(|&(&n, _)| !bounds_region(&made.0, n));
                    match crossed {
                        None => Ok(Ok(made)),
                        Some((_, &Some(face))) => {
                            Err(DeleteRefusal::PatchIntersectsFace { face }.into())
                        }
                        Some((_, None)) => Err(DeleteUnsupported::MixedLoops {
                            faces: gone.iter().copied().collect(),
                        }
                        .into()),
                    }
                }
                Err(e) => Ok(Err(e)),
            },
        );
    // The deletion report counts intersections. A metered caller also
    // needs the work actually charged while planning and fitting pcurves,
    // including the part spent before a refusal.
    cx.scratch.note_charged(work.budget.used());
    let made = match made {
        Ok(made) => made,
        // The grown walls would run through the part: one face between two walls closes
        // by its wedge instead (#23071, [`crate::wedge`]).
        Err(
            e @ LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::PatchIntersectsFace {
                ..
            })),
        ) => {
            let mut one = gone.iter().copied();
            let extend = rebuild == Rebuild::Extend && loops.iter().all(|l| l.1 == Rebuild::Extend);
            if let (Some(face), None, true, true) =
                (one.next(), one.next(), reach.is_empty() || !strict, extend)
                && let Some(done) =
                    crate::wedge::heal_by_wedge(body, face, |f| out_reversed(body, f), tol, cx)?
            {
                return Ok((done, false));
            }
            return Err(e);
        }
        Err(e @ LocalError::Unsupported(_)) => {
            return Err(incomplete_chain(body, &gone, cx)?.map_or(e, Into::into));
        }
        Err(e) => return Err(e),
    };
    let calls = work.calls;
    let (made, changes, raised, turned) = made?;
    // what the plan's continuations owe (a band's blend side, [`continue_blend`])
    for o in std::mem::take(&mut work.owed) {
        cx.scratch.owe(o, None);
    }
    Ok((
        Done::new(
            made,
            changes,
            Report::new(Vec::new(), Vec::new(), raised, calls),
        ),
        turned,
    ))
}

/// The work a deletion plans in: nothing known yet, the heal held in the world frame.
fn planning<'a, 'b>(
    body: &'a Brep,
    (res, tol): (Resolution, f64),
    budget: &'b mut Budget,
    stop: &'b Stop,
    distances: Distances,
) -> Work<'a, 'b> {
    Work {
        body,
        new: BTreeMap::new(),
        res,
        tol,
        budget,
        stop,
        calls: 0,
        carry: None,
        given: BTreeMap::new(),
        images: BTreeMap::new(),
        wide: BTreeMap::new(),
        no_wide: false,
        owed: Vec::new(),
        feet: crate::feet::Feet::default(),
        sampled: None,
        fits: BTreeMap::new(),
        definitions: Vec::new(),
        reaches: BTreeMap::new(),
        proposed: None,
        noded: Vec::new(),
        node_runs: Vec::new(),
        held: Held::WORLD,
        open: BTreeSet::new(),
        inverts: false,
        cut: BTreeSet::new(),
        distances,
    }
}

/// Where the closure of `faces`' gap moves the body's vertices (for
/// [`crate::emptied_rounds`], PF4915): the plain deletion's plan (no reach, every cycle run
/// on) read, not built, for each independent part of the gap on its own (its pieces joined by
/// shared edges, and pieces that share a vertex taken together), so that one part's refusal
/// does not hide the others. A part whose plan closes gives the plan's own choice: its
/// survivors' points and the vertices merged into them ([`placed`]). A part whose plan is
/// refused gives the junction moves its closure candidates found before their spokes were
/// checked (`Work::proposed`, from [`meet_point`] and [`meet_edge`]), each kept only where it
/// is unambiguous: a candidate that puts a vertex some other candidate puts elsewhere (two
/// collapses of one cycle, mutually exclusive) is dropped with that other. The parts share
/// no vertex, so their moves are one map. Faces not in `body` or every face give none. Every
/// part's plan draws on `budget`, the caller's running total for its whole query.
///
/// # Errors
///
/// [`LocalError::Stopped`] when the stop flag was set; a defect (the budget exhausted among
/// them) or a Boolean's or sew's failure in a part's plan as it is. A refusal or an
/// unsupported case of a part's plan is the deletion's answer, not this query's: it is read
/// as above.
pub(crate) fn closure_moves(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<VertexId, Point3>, LocalError> {
    let mut moved = BTreeMap::new();
    if faces.is_empty()
        || faces.len() >= body.faces().len()
        || faces.iter().any(|f| body.face(*f).is_none())
    {
        return Ok(moved);
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let res = cx.doc.resolution();
    let tol = res.xsect().mm();
    // the caller's budget over every part, as one deletion's plan has one
    for part in vertex_parts(body, faces)? {
        let mut work = planning(body, (res, tol), budget, cx.stop, Distances::Automatic);
        work.proposed = Some(Vec::new());
        let planned = plan(
            &mut work,
            &part,
            &BTreeMap::new(),
            true,
            (Rebuild::Extend, &[]),
            cx,
        );
        match planned {
            Ok(chosen) => {
                let mut at = placed(&chosen);
                for (absorbed, survivor) in &chosen.merges {
                    if !at.contains_key(absorbed)
                        && let Some(v) = body.vertex(*survivor)
                    {
                        at.insert(*absorbed, v.point());
                    }
                }
                moved.extend(at);
            }
            Err(LocalError::Refused(_) | LocalError::Unsupported(_)) => {
                let proposals = work.proposed.take().unwrap_or_default();
                moved.extend(unambiguous(&proposals, tol));
            }
            Err(e) => return Err(e),
        }
    }
    Ok(moved)
}

/// The deleted faces in independent parts: their pieces joined by shared edges
/// ([`pieces`]), with pieces that share a vertex in one part.
fn vertex_parts(body: &Brep, gone: &BTreeSet<FaceId>) -> Result<Vec<BTreeSet<FaceId>>, LocalError> {
    let piece = pieces(body, gone)?;
    let count = piece.values().max().map_or(0, |m| m + 1);
    // each piece's part, as the least piece it is joined to through shared vertices
    let mut part: Vec<usize> = (0..count).collect();
    let root = |part: &[usize], mut i: usize| {
        while let Some(&up) = part.get(i)
            && up != i
        {
            i = up;
        }
        i
    };
    let mut first: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (&f, &p) in &piece {
        for v in face_vertex_ids(body, f)? {
            let q = *first.entry(v).or_insert(p);
            let (a, b) = (root(&part, p), root(&part, q));
            if a != b
                && let Some(slot) = part.get_mut(a.max(b))
            {
                *slot = a.min(b);
            }
        }
    }
    let mut parts: BTreeMap<usize, BTreeSet<FaceId>> = BTreeMap::new();
    for (&f, &p) in &piece {
        parts.entry(root(&part, p)).or_default().insert(f);
    }
    Ok(parts.into_values().collect())
}

/// The union of the `proposals` no other proposal contradicts: one that puts a vertex more
/// than `tol` from where another puts it is an alternative to that other, and neither is kept.
fn unambiguous(proposals: &[BTreeMap<VertexId, Point3>], tol: f64) -> BTreeMap<VertexId, Point3> {
    let clash = |a: &BTreeMap<VertexId, Point3>, b: &BTreeMap<VertexId, Point3>| {
        a.iter()
            .any(|(v, p)| b.get(v).is_some_and(|q| q.distance(*p) > tol))
    };
    let mut out = BTreeMap::new();
    for (i, a) in proposals.iter().enumerate() {
        let alone = proposals
            .iter()
            .enumerate()
            .all(|(j, b)| i == j || !clash(a, b));
        if alone {
            out.extend(a.iter().map(|(v, p)| (*v, *p)));
        }
    }
    out
}

/// The deleted faces in their pieces joined by shared edges (pieces by their lowest face),
/// where there is more than one and two of them share a vertex; else `None`.
fn pinched_groups(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
) -> Result<Option<Vec<Vec<FaceId>>>, LocalError> {
    let piece = pieces(body, gone)?;
    let mut groups: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for (&f, &p) in &piece {
        groups.entry(p).or_default().push(f);
    }
    if groups.len() < 2 {
        return Ok(None);
    }
    let mut vertices: BTreeMap<VertexId, BTreeSet<usize>> = BTreeMap::new();
    for (&f, &p) in &piece {
        for v in face_vertex_ids(body, f)? {
            vertices.entry(v).or_default().insert(p);
        }
    }
    if vertices.values().all(|ps| ps.len() < 2) {
        return Ok(None);
    }
    Ok(Some(groups.into_values().collect()))
}

/// [`delete_facing`] of each of `groups` in turn, on the body the one before left (module
/// docs of [`pinched_groups`]); the changes composed, the reports joined.
fn delete_groups(
    body: &Brep,
    groups: &[Vec<FaceId>],
    reach: &BTreeMap<FaceId, Length>,
    strict: bool,
    rebuild: (Rebuild, &[(EdgeId, Rebuild)]),
    facing: (Facing, Distances),
    cx: &mut Cx<'_>,
) -> Result<(Done<Deleted>, bool), LocalError> {
    let mut at = body.clone();
    let mut changes: Option<scx_brep::Changes> = None;
    let (mut raised, mut work, mut turned) = (Vec::new(), 0, false);
    let mut budget = cx.budget();
    for g in groups {
        // a face of a later group is untouched by the earlier ones, its id kept
        if g.iter().any(|&f| at.face(f).is_none()) {
            return Err(LocalDefect::Boundary.into());
        }
        let (done, t) = cx.metered(&mut budget, |cx| {
            delete_facing(&at, g, reach, strict, rebuild, facing, cx)
        })?;
        turned |= t;
        work += done.report.work;
        raised.extend(done.report.raised);
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, |o| o),
        });
        at = done.body;
    }
    let changes = changes.ok_or(LocalDefect::Boundary)?;
    Ok((
        Done::new(
            at,
            changes,
            Report::new(Vec::new(), Vec::new(), raised, work),
        ),
        turned,
    ))
}

/// The faces sharing an edge with `f`, less `f`.
fn adjacent(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    if let Some(face) = body.face(f) {
        for u in face.uses() {
            if let Some(e) = body.edge(u.record().edge) {
                out.extend(e.fins().map(|x| x.face).filter(|&x| x != f));
            }
        }
    }
    out
}

/// A ball between three round strips (the pin's kernel `ball_end`, `crates/kernel/src/
/// delete_face.rs`): a sphere face with three neighbours, each a cylinder of its radius whose
/// axis runs through its centre.
fn ball_end(body: &Brep, f: FaceId, tol: f64) -> bool {
    let Some(Surface::Sphere(ball)) = body.face(f).map(scx_brep::Face::surface) else {
        return false;
    };
    let around = adjacent(body, f);
    let c = ball.frame().origin();
    around.len() == 3
        && around.iter().all(|&n| {
            let Some(Surface::Cylinder(q)) = body.face(n).map(scx_brep::Face::surface) else {
                return false;
            };
            let d = c - q.frame().origin();
            let z = q.frame().z().as_vec();
            (q.radius().mm() - ball.radius().mm()).abs() <= tol
                && (d - z * d.dot(z)).length() <= tol
        })
}

/// The pin's round-junction selection (kernel `round_junction_faces`): deleting a straight
/// round strip that ends in rolling-ball corners also deletes those balls, and the other
/// strips at each corner extend to meet. `Some` (the selection with its balls) when every
/// selected face is a ball corner or a cylinder strip with four neighbours, two of them
/// planes it rolls on and each of the others a plane or a ball corner, and some ball is in.
fn round_junction(body: &Brep, gone: &BTreeSet<FaceId>, tol: f64) -> Option<BTreeSet<FaceId>> {
    let mut removed = gone.clone();
    let mut has_corner = false;
    for &f in gone {
        if ball_end(body, f, tol) {
            has_corner = true;
            continue;
        }
        let Some(Surface::Cylinder(q)) = body.face(f).map(scx_brep::Face::surface) else {
            return None;
        };
        let (o, a, r) = (q.frame().origin(), q.frame().z().as_vec(), q.radius().mm());
        let around = adjacent(body, f);
        if around.len() != 4 {
            return None;
        }
        let rolls = |n: &FaceId| {
            matches!(body.face(*n).map(scx_brep::Face::surface), Some(Surface::Plane(pl))
            if {
                let nz = pl.frame().z().as_vec();
                nz.dot(a).abs() * r <= tol
                    && ((o - pl.frame().origin()).dot(nz).abs() - r).abs() <= tol
            })
        };
        if around.iter().filter(|n| rolls(n)).count() != 2 {
            return None;
        }
        for &end in &around {
            if ball_end(body, end, tol) {
                removed.insert(end);
                has_corner = true;
            } else if !matches!(
                body.face(end).map(scx_brep::Face::surface),
                Some(Surface::Plane(_))
            ) {
                return None;
            }
        }
    }
    has_corner.then_some(removed)
}

/// The pin's chain rule (`DeleteRefusal::IncompleteChain`), asked only of a gap this build
/// does not close: two or more faces, none planar, whose fillet chain (`crate::blend::identify`
/// through each face) holds a round that is not among them.
fn incomplete_chain(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<DeleteRefusal>, LocalError> {
    let planar = |f: &FaceId| {
        body.face(*f)
            .is_none_or(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    if gone.len() < 2 || gone.iter().any(planar) {
        return Ok(None);
    }
    let mut left: Option<FaceId> = None;
    let mut seen = BTreeSet::new();
    for &g in gone {
        if seen.contains(&g) {
            continue;
        }
        let crate::blend::Recognised::Found(chain) = crate::blend::identify(body, g, cx)? else {
            continue;
        };
        seen.extend(chain.faces().iter().copied());
        if let Some(&f) = chain.faces().iter().find(|f| !gone.contains(f)) {
            left = Some(left.map_or(f, |l| l.min(f)));
        }
    }
    Ok(left.map(|face| DeleteRefusal::IncompleteChain { face }))
}

/// A neighbour's use of an edge on the gap, read the way out of the material: `sense`,
/// `from` and `to` run as the face's loop would about its outward normal, so the gap's
/// bounds chain end to start whichever way each neighbour's natural normal points (a
/// Boolean result's pocket walls are the tool's faces, material in front). The loop itself
/// runs against `sense` on a face with its material in front ([`out_reversed`]).
#[derive(Clone, Copy, Debug)]
struct Bound {
    face: FaceId,
    lp: usize,
    pos: usize,
    sense: Sense,
    from: VertexId,
    to: VertexId,
}

/// Whether face `f` has its material in front of its natural normal and none behind: its
/// loops then run clockwise about the way out, and its bounds take their uses reversed.
fn out_reversed(body: &Brep, f: FaceId) -> Result<bool, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    Ok(face.shell(FaceSide::Front).region().is_solid()
        && !face.shell(FaceSide::Back).region().is_solid())
}

/// The neighbour's use a bound names, its sense read the way out (as the bound's).
fn bound_use(body: &Brep, b: &Bound) -> Result<EdgeUse, LocalError> {
    let mut u = body
        .face(b.face)
        .and_then(|f| f.record().loops.get(b.lp))
        .and_then(|l| l.uses.get(b.pos))
        .cloned()
        .ok_or(LocalDefect::Boundary)?;
    u.sense = b.sense;
    Ok(u)
}

/// An edge a closure puts into a loop: a new one, by its index into [`Plan::edges`], or one
/// of the gap's own edges kept as the seam between two neighbours that become one face.
#[derive(Clone, Copy, Debug)]
enum Ins {
    New(usize),
    Old(EdgeId),
    /// A new collapsed edge, by its index into [`Plan::poles`].
    Pole(usize),
}

/// One loop's change: the uses taken out, and each closure's edges put where the first use
/// of its run stood (by that position, in order, each with its sense). A loop met by several
/// gaps (a side between two deleted corner rounds) takes one run per gap.
#[derive(Clone, Debug, Default)]
struct LoopEdit {
    out: BTreeSet<usize>,
    new: BTreeMap<usize, Vec<(Ins, Sense)>>,
}

/// A new loop of `face`, of new edges alone (each by its index in [`Plan::edges`], with its
/// sense, read the way out).
#[derive(Clone, Debug)]
struct NewLoop {
    face: FaceId,
    /// It goes round the face's first loop and takes its place in the face's loop order.
    first: bool,
    uses: Vec<(usize, Sense)>,
}

/// Everything the draft is given.
#[derive(Clone, Debug, Default)]
struct Plan {
    /// Loops taken off, by face.
    drops: BTreeMap<FaceId, BTreeSet<usize>>,
    /// Loops edited, by face and loop.
    edits: BTreeMap<(FaceId, usize), LoopEdit>,
    /// Vertices merged, absorbed to survivor.
    merges: BTreeMap<VertexId, VertexId>,
    /// Survivors' new points.
    points: BTreeMap<VertexId, Point3>,
    /// Spokes' new curves, intervals and ends.
    spokes: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// New edges: curve, interval, ends.
    edges: Vec<(Curve, Extent1d, [VertexId; 2])>,
    /// New loops.
    loops: Vec<NewLoop>,
    /// Plane faces whose new loops must be shown to bound a region, and the face whose
    /// clearance rests on it, if one does ([`clears`]).
    apart: BTreeMap<FaceId, Option<FaceId>>,
    /// Neighbours whose loops change shape.
    touched: BTreeSet<FaceId>,
    /// Gap edges kept: each becomes the seam between two neighbours on one surface.
    kept: BTreeSet<EdgeId>,
    /// Edges the heal may join across though no closure moved them (a fused pair's spokes).
    open: BTreeSet<EdgeId>,
    /// Faces that meet a gap only at a ridge junction (their two ridge edges slide along the
    /// ridge line with the junction) or at a kept corner junction: not other faces for the
    /// patch's box test.
    ridges: BTreeSet<FaceId>,
    /// New vertices (a corner closure's meeting point), and the new edges' ends they take:
    /// (index into `edges`, end slot).
    fresh: Vec<(Point3, Vec<(usize, usize)>)>,
    /// Neighbour pairs on one surface (exactly, [`one_surface`]) that become one face: every
    /// face of a connected group takes its least face's surface and the heal merges them.
    fuse: Vec<(FaceId, FaceId)>,
    /// NURBS neighbours continued past their domains ([`continue_nurbs`]): each takes its
    /// continued surface where its new loops leave its own domain.
    wide: BTreeMap<FaceId, Surface>,
    /// Planar caps, each a new face ([`capped`]).
    caps: Vec<Cap>,
    /// New collapsed edges (a sphere's pole), each on a new edge's end vertex: (index into
    /// `edges`, end slot).
    poles: Vec<(usize, usize)>,
    /// NURBS faces written on the analytic surface they are proved to be within the zone
    /// (`scx_surface::recognize`): a rim round's hole wall ([`mouths`], PF2072).
    exact: BTreeMap<FaceId, Surface>,
    /// Gap edges of the cycles left open ([`Rebuild::None`] for a loop, PF2132): each stays,
    /// on its neighbour alone, so the body is open there.
    left: BTreeSet<EdgeId>,
    /// The deleted faces of the pieces with a cycle left open: the regions on their two sides
    /// become one ([`crate::remove`]'s regions merged), so the solid they bounded is opened.
    opened: BTreeSet<FaceId>,
    /// New edges (by index into `edges`) between two neighbours on one surface that stay
    /// two faces: a stack's split carried across the gap ([`fuse_stack`], PF3200). The heal
    /// does not merge across them.
    splits: BTreeSet<usize>,
    /// The pcurves a ring's traced section gives its new edge ([`ring`]).
    traced: Vec<Traced>,
    /// The records of new edges (by index into `edges`) built on a section traced by the
    /// pin's span test ([`ring`] under `Proofs::Sample`); every other new edge is exact.
    records: BTreeMap<usize, Arc<Recorded>>,
    /// The marks of such sections that built no edge: the body records them.
    unbuilt: Vec<Mark>,
}

/// A new edge's pcurve on one of its faces as the section was traced: the face's uses of the
/// edge take it where the face's surface is still the one traced on.
#[derive(Clone, Debug)]
struct Traced {
    face: FaceId,
    /// Index into [`Plan::edges`].
    edge: usize,
    /// The surface the section was traced on.
    on: Surface,
    pcurve: Arc<NurbsCurve<2>>,
}

/// The rebuild of each of `cycles`: the one of a loop in `loops` whose edge it holds, else
/// `rebuild` (the pin's per-loop `base_rb_type`, set by `set_base_rb_types`, PF1184).
///
/// # Errors
///
/// [`DeleteRefusal::NotALoopEdge`] for a loop edge on no cycle, and
/// [`DeleteRefusal::LoopRebuildsDiffer`] for two loop edges of one cycle with different
/// rebuilds.
fn cycle_rebuilds(
    body: &Brep,
    cycles: &[Vec<Bound>],
    rebuild: Rebuild,
    loops: &[(EdgeId, Rebuild)],
) -> Result<Vec<Rebuild>, LocalError> {
    let mut out: Vec<Option<Rebuild>> = vec![None; cycles.len()];
    for &(edge, r) in loops {
        let mut on = None;
        for (i, c) in cycles.iter().enumerate() {
            for b in c {
                if bound_use(body, b)?.edge == edge {
                    on = Some(i);
                }
            }
        }
        let i = on.ok_or(DeleteRefusal::NotALoopEdge { edge })?;
        let slot = out.get_mut(i).ok_or(LocalDefect::Boundary)?;
        if slot.is_some_and(|s| s != r) {
            return Err(DeleteRefusal::LoopRebuildsDiffer { edge }.into());
        }
        *slot = Some(r);
    }
    Ok(out.into_iter().map(|r| r.unwrap_or(rebuild)).collect())
}

/// A cap: a new face over a gap cycle, on its gap edges, which stay.
#[derive(Clone, Debug)]
struct Cap {
    /// What it lies on.
    on: CapOn,
    /// The shells on each side: front (the way out), then back.
    sides: [ShellId; 2],
    /// The loop: the gap edges in turn, each used the way the deleted face used it.
    uses: Vec<(EdgeId, Sense)>,
    /// The deleted face along the cycle's first gap edge, named for the cap's refusals.
    of: FaceId,
}

/// The surface a [`Cap`] lies on.
#[derive(Clone, Debug)]
enum CapOn {
    /// A plane through the cycle ([`Rebuild::PlanarCap`]): its frame, the normal the way out
    /// once the loop is read ([`apply`]).
    Plane(Frame),
    /// The deleted face's own surface inside the cycle, one of its inner loops
    /// ([`own_capped`]): the surface, and the loop's uses as the face had them, reversed, so
    /// the region inside it is bounded about the surface's natural normal and each pcurve is
    /// the face's own.
    Own(Surface, Vec<EdgeUse>),
    /// A kept piece of a deleted face's ring, a face of the feature's own patch over several
    /// deleted faces ([`extended::feature_patch`], PF2134 step 2): the piece's surface, and its
    /// loops as the piece runs them, each edge a gap edge or a new one shared with another
    /// piece. Its pcurves are written once the edges stand.
    Piece(Surface, Vec<Vec<(Ins, Sense)>>),
}

/// The gap cycles of each piece, then the closure of each.
fn plan(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    reach: &BTreeMap<FaceId, Length>,
    strict: bool,
    (rebuild, loops): (Rebuild, &[(EdgeId, Rebuild)]),
    cx: &mut Cx<'_>,
) -> Result<Plan, LocalError> {
    let body = work.body;
    let bounds = bounds(work, gone)?;
    if bounds.is_empty() {
        return Err(DeleteRefusal::NoNeighbours.into());
    }
    let cycles = cycles(&bounds)?;
    let rebuilds = cycle_rebuilds(body, &cycles, rebuild, loops)?;
    let piece = pieces(body, gone)?;
    let mut by_piece: BTreeMap<usize, Vec<Vec<Bound>>> = BTreeMap::new();
    // The cycles capped, each with how: by a plane, or on its deleted face's own surface.
    let mut capped_cycles: BTreeMap<(usize, usize), Rebuild> = BTreeMap::new();
    let mut plan = Plan::default();
    for (c, r) in cycles.into_iter().zip(rebuilds) {
        let first = c.first().copied().ok_or(LocalDefect::Boundary)?;
        let g = gap_face(body, gone, first)?;
        let p = *piece.get(&g).ok_or_else(|| absent(g.into()))?;
        if r == Rebuild::None {
            // A loop left open (the pin's per-loop `None`, an empty patch, PF2132): its gap
            // edges stay, each on its neighbour alone, and nothing closes it.
            for b in &c {
                plan.left.insert(bound_use(body, b)?.edge);
            }
            plan.opened
                .extend(piece.iter().filter(|(_, q)| **q == p).map(|(f, _)| *f));
            continue;
        }
        let list = by_piece.entry(p).or_default();
        if matches!(r, Rebuild::PlanarCap | Rebuild::FromFeature) {
            capped_cycles.insert((p, list.len()), r);
        }
        list.push(c);
    }
    let neighbours: BTreeSet<FaceId> = bounds.iter().map(|b| b.face).collect();
    for (p, cycles) in &by_piece {
        let faces: Vec<FaceId> = piece
            .iter()
            .filter(|(_, q)| *q == p)
            .map(|(f, _)| *f)
            .collect();
        // The frame every box of this piece is held in, decided before its closure (PF808).
        work.held = Held::of(body, &faces);
        let held = work.held;
        let caps = plan.caps.len();
        let of = |want: Option<Rebuild>| -> Vec<Vec<Bound>> {
            cycles
                .iter()
                .enumerate()
                .filter(|(i, _)| capped_cycles.get(&(*p, *i)).copied() == want)
                .map(|(_, c)| c.clone())
                .collect()
        };
        // A cycle closed by its deleted face's own surface (the pin's per-loop
        // `FromOtherBrep`, PF2133), each on its own; the rest as before.
        let to_own = of(Some(Rebuild::FromFeature));
        let (to_cap, to_run) = (of(Some(Rebuild::PlanarCap)), of(None));
        let rest: Vec<Vec<Bound>> = to_cap.iter().chain(&to_run).cloned().collect();
        // One rim of a whole-turn torus face own, the other run on: the band trimmed by the
        // neighbour's run on (PF2133).
        let banded = if let ([o], [r], true) =
            (to_own.as_slice(), to_run.as_slice(), to_cap.is_empty())
            && let Some(a) = along_gone(body, gone, o)?
        {
            extended::own_band_run(work, &a, r, &mut plan, cx)?
        } else {
            None
        };
        let own = if to_own.is_empty() || banded.is_some() {
            None
        } else {
            Some(own_capped(
                work,
                (&faces, gone),
                &to_own,
                loops,
                &mut plan,
                cx,
            )?)
        };
        let added = if let Some(r) = banded {
            Reach::whole(r)
        } else if rest.is_empty() {
            Reach::whole(own.ok_or(LocalDefect::Boundary)?)
        } else if to_run.is_empty() {
            capped(work, &faces, &rest, (reach, strict), &mut plan, cx)?
        } else if !to_cap.is_empty() {
            // Loops of their own kinds (PF1184): the capped cycles as a cap closes them, the
            // others as the run-on does, each on the faces' piece; what they add together is
            // one box over both, as a cap over a plane's own loop and others gives it.
            let a = capped(work, &faces, &to_cap, (reach, strict), &mut plan, cx)?;
            let b = close(work, &faces, &to_run, (reach, strict), &mut plan, cx)?;
            let mut parts = a.parts.into_iter().chain(b.parts);
            let first = parts.next().ok_or(LocalDefect::Boundary)?;
            Reach::whole(parts.fold(first, Extent3d::union))
        } else {
            let tol = work.tol;
            match close(work, &faces, &rest, (reach, strict), &mut plan, cx) {
                Err(e) if no_meet(&e) && never_closes(body, &faces, &rest, tol)? => {
                    return Err(DeleteRefusal::GapDoesNotClose {
                        faces: faces.clone(),
                        why: NoClosure::NotEnclosed,
                    }
                    .into());
                }
                r => r?,
            }
        };
        // A cycle on its deleted face's own surface adds that face's box to the others'.
        let added = match own {
            Some(o) if !rest.is_empty() => {
                Reach::whole(added.parts.iter().fold(o, |a, b| a.union(*b)))
            }
            _ => added,
        };
        let cap = plan.caps.len() > caps;
        let mut hull = *nth(&added.parts, 0)?;
        for p in &added.parts {
            hull = hull.union(*p);
        }
        let mut gap: Option<Extent3d> = None;
        let mut boxes = Vec::with_capacity(faces.len());
        // A piece with a loop left open (PF2132) is filled by nothing: what its closed cycles
        // add is all the heal puts there, so the gate reads that alone, not the deleted faces'
        // boxes (the pin's per-loop `validate_patch` checks each loop's own patch, PF2136).
        if faces.iter().any(|f| plan.opened.contains(f)) {
            boxes.clone_from(&added.parts);
            gap = Some(hull);
        } else {
            for &g in &faces {
                let b = gap_box(body, held, g)?;
                hull = hull.union(b);
                gap = Some(gap.map_or(b, |x| x.union(b)));
                boxes.push(b);
            }
        }
        let gap = gap.ok_or(LocalDefect::NoBox)?;
        // A band's reach is its pieces, each deleted face's box with each piece it meets (a
        // strip round a rim, not the box over the whole rim: two pieces that meet one corner
        // round's box from either side reach no farther than each does with it); else the
        // one hull.
        let (zones, gaps) = if added.fine {
            (added.parts.clone(), boxes.clone())
        } else if added.split {
            let mut zones: Vec<Extent3d> = Vec::new();
            for b in &boxes {
                zones.push(*b);
                zones.extend(
                    added
                        .parts
                        .iter()
                        .filter(|p| !p.are_disjoint(b, 0.0))
                        .map(|p| b.union(*p)),
                );
            }
            zones.extend(
                added
                    .parts
                    .iter()
                    .filter(|p| boxes.iter().all(|b| p.are_disjoint(b, 0.0))),
            );
            (zones, boxes)
        } else {
            (vec![hull], vec![gap])
        };
        let split = added.split;
        // A plane face is also held in its own plane ([`flat::Flat`], read only for a face
        // whose box meets): a box that meets the zone along the axes may still keep apart from
        // it across them (a body turned in space, PF808).
        let meets_box = |b: &Extent3d, flat: Option<&flat::Flat>, z: &Extent3d, by: f64| {
            !b.are_disjoint(z, by) && !flat.is_some_and(|x| x.misses(z, by))
        };
        let meets_zone = |b: &Extent3d, flat: Option<&flat::Flat>, by: f64| {
            !split || zones.iter().any(|z| meets_box(b, flat, z, by))
        };
        // Face boxes are grown by the zone, so two that only touch (an outer wall ending on
        // a neighbour's plane at the patch's height) overlap by twice it; a true overlap
        // under four zones (rounding room) is below the resolution.
        let touch = -4.0 * work.res.zone().mm();
        let ridges = &plan.ridges;
        let others = || {
            body.faces().filter(|f| {
                !gone.contains(&f.id())
                    && !neighbours.contains(&f.id())
                    && !ridges.contains(&f.id())
            })
        };
        // Faces whose boxes meet the hull at all (touching ones too): a face that crosses a
        // surface the heal extends, or touches it at a point of the deleted faces' own box, is named.
        let mut near = Vec::new();
        let mut meets = Vec::new();
        let zone = work.res.zone().mm();
        for f in others() {
            let b = held.face(f, zone);
            let flat = std::cell::OnceCell::new();
            let within = |by: f64| {
                b.as_ref().is_none_or(|b| {
                    meets_box(b, None, &hull, by)
                        && meets_zone(b, None, by)
                        && flat
                            .get_or_init(|| flat::Flat::of(f, zone).map(|x| x.held(held)))
                            .as_ref()
                            .is_none_or(|h| {
                                meets_box(b, Some(h), &hull, by) && meets_zone(b, Some(h), by)
                            })
                })
            };
            let core = || added.core.as_ref().zip(b.as_ref());
            if within(0.0) && !core().is_some_and(|(c, b)| c.holds(&held.corners(b), work.tol)) {
                near.push(f.id());
                if within(touch) {
                    meets.push(f.id());
                }
            }
        }
        meets.sort_unstable();
        // A sphere or cylinder can keep clear of the filled material
        // (filled_clear, #19692). For planar strips, try pairing the
        // ridges only if a face survived both coarse tests.
        let strip = std::cell::OnceCell::new();
        let mut apart = BTreeSet::new();
        for &f in &near {
            if filled_clear(body, f, &faces, held, zone, work.tol)? {
                apart.insert(f);
                continue;
            }
            if gone.len() < 2 || plan.edges.is_empty() || plan.edges.len() > gone.len() {
                continue;
            }
            work.stop.check().map_err(|_| LocalError::Stopped)?;
            if strip.get().is_none() {
                work.budget
                    .charge(gone.len() as u64)
                    .map_err(CurveError::Exhausted)?;
            }
            if let Some(parts) = strip.get_or_init(|| {
                if faces.len() == gone.len() {
                    return strip_boxes(body, gone, &plan);
                }
                // The plan accumulates pieces in key order. Prove the
                // entire prefix, including any earlier disjoint spans.
                let covered = piece
                    .iter()
                    .filter_map(|(&id, k)| (k <= p).then_some(id))
                    .collect();
                strip_boxes(body, &covered, &plan)
            }) {
                let face = body.face(f).ok_or_else(|| absent(f.into()))?;
                let mut clear = true;
                for (frame, b) in parts {
                    work.stop.check().map_err(|_| LocalError::Stopped)?;
                    work.budget.charge(1).map_err(CurveError::Exhausted)?;
                    if !frame
                        .face(face, zone)
                        .is_some_and(|own| own.are_disjoint(b, work.tol))
                        && !misses_boxes(face.surface(), *frame, std::slice::from_ref(b), work.tol)
                    {
                        clear = false;
                        break;
                    }
                }
                if clear {
                    apart.insert(f);
                }
            }
        }
        near.retain(|f| !apart.contains(f));
        meets.retain(|f| !apart.contains(f));
        // A cap is a new face where the deleted ones were: no neighbour moves, so the
        // closures' certificates (each about a neighbour's growth) do not speak for it, and a
        // face whose box meets its piece's is named.
        if cap && !meets.is_empty() {
            // Unless its surface keeps out of every box the cap and the heal add to (the
            // deleted faces' and the pieces'): the cap lies in its loop's box, which the
            // deleted faces' holds, so such a face meets none of it (PF2113: the rim of a
            // disc whose bore is capped under a cone top).
            let reached: Vec<Extent3d> = if split { zones.clone() } else { vec![hull] };
            let mut apart = BTreeSet::new();
            for &f in &meets {
                let face = body.face(f).ok_or_else(|| absent(f.into()))?;
                if misses_boxes(face.surface(), held, &reached, work.tol)
                    || net_apart(work, f, &reached, touch)?
                {
                    apart.insert(f);
                }
            }
            meets.retain(|f| !apart.contains(f));
            near.retain(|f| !apart.contains(f));
            if !meets.is_empty() {
                return Err(DeleteUnsupported::MeetsOtherFaces { faces: meets }.into());
            }
        }
        // A face the gate names is certified apart from the heal, or it refuses.
        let mut clear = BTreeSet::new();
        // What the heal adds lies in these boxes: its pieces' and the deleted faces'.
        let reached: Vec<Extent3d> = if split { zones.clone() } else { vec![hull] };
        if !near.is_empty() {
            let (carriers, every) = carriers(body, cycles, &faces, gone)?;
            let on_gap: BTreeSet<VertexId> = cycles
                .iter()
                .flatten()
                .flat_map(|b| [b.from, b.to])
                .collect();
            let mut rest = near.as_slice();
            while let Some((at, r)) = patch_meets(
                work,
                rest,
                &meets,
                (&carriers, every, &on_gap),
                &gaps,
                &zones,
                added.fine.then_some(reached.as_slice()),
                added.band.as_ref(),
            )? {
                let f = *nth(rest, at)?;
                let Some(rests) = clears(body, f, cycles, gone, (held, &hull), work.tol)? else {
                    return Err(r.into());
                };
                clear.insert(f);
                plan.apart.extend(rests.into_iter().map(|n| (n, Some(f))));
                rest = rest.get(at + 1..).unwrap_or_default();
            }
        }
        // A face whose surface keeps out of every box the heal adds to is clear of it (CO28:
        // the tube's outer wall round a bore groove; PF1129: a ball round a cup's floor).
        for &f in &meets {
            if clear.contains(&f) {
                continue;
            }
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            let surface = face.surface();
            if misses_boxes(surface, held, &reached, work.tol)
                || added.band.is_some_and(|b| b.clears(face, work.tol))
            {
                clear.insert(f);
            } else if let Some(rests) = clears(body, f, cycles, gone, (held, &hull), work.tol)? {
                clear.insert(f);
                plan.apart.extend(rests.into_iter().map(|n| (n, Some(f))));
            } else if net_apart(work, f, &reached, touch)?
                || flat_apart(body, f, &added.pieces, &faces, zone, work.tol)
                || rim_apart(body, f, held, &hull, zone, work.tol).unwrap_or(false)
                || outside_trim(work, f, held, &hull)?
            {
                clear.insert(f);
            }
        }
        meets.retain(|f| !clear.contains(f));
        if !meets.is_empty() {
            return Err(DeleteUnsupported::MeetsOtherFaces { faces: meets }.into());
        }
    }
    Ok(plan)
}

/// A planar strip can turn around an unrelated wall. Pair each deleted
/// quadrilateral with its own new ridge. Each transverse edge must
/// collapse to a single junction, and the two rails must be replaced
/// on their original supports.
/// Joining each old rail to its replacement sweeps a subset of the
/// convex hull of the quad and the ridge. At the ends the same hull
/// contains the closing triangle. Adjacent spans share the connector
/// at their common junction. Straight spokes move along their lines.
fn strip_boxes(body: &Brep, gone: &BTreeSet<FaceId>, plan: &Plan) -> Option<Vec<(Held, Extent3d)>> {
    if plan.edges.len() != gone.len()
        || !plan.fresh.is_empty()
        || !plan.caps.is_empty()
        || !plan.kept.is_empty()
        || !plan.opened.is_empty()
        || !plan.fuse.is_empty()
        || !plan.poles.is_empty()
        || !plan.ridges.is_empty()
    {
        return None;
    }
    let straight = |edge: scx_brep::Edge<'_>| {
        matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    };
    for (id, (curve, _)) in &plan.spokes {
        if !matches!(curve, Curve::Line(_)) || !straight(body.edge(*id)?) {
            return None;
        }
    }
    // A replacement may be spliced into a surviving loop or
    // inserted as part of a whole replacement loop.
    let mut sides = vec![[None; 2]; plan.edges.len()];
    let mut record = |i: usize, f| {
        let slots = sides.get_mut(i)?;
        *slots.iter_mut().find(|v| v.is_none())? = Some(f);
        Some(())
    };
    for (&(f, _), edit) in &plan.edits {
        for (ins, _) in edit.new.values().flatten() {
            let Ins::New(i) = ins else {
                return None;
            };
            record(*i, f)?;
        }
    }
    for lp in &plan.loops {
        for &(i, _) in &lp.uses {
            record(i, lp.face)?;
        }
    }
    let mut ridges = BTreeMap::new();
    for ((curve, _, [a, b]), [l, r]) in plan.edges.iter().zip(sides) {
        let mut pair = [l?, r?];
        if !matches!(curve, Curve::Line(_)) || a == b {
            return None;
        }
        pair.sort_unstable();
        if ridges.insert((*a.min(b), *a.max(b)), pair).is_some() {
            return None;
        }
    }
    // When only one vertex survives, the other must disappear with
    // the strip. A stationary spoke could otherwise be dragged along.
    let mut mapped = BTreeMap::new();
    let mut end = |e: scx_brep::Edge<'_>| {
        let at = |v| {
            let k = *plan.merges.get(&v).unwrap_or(&v);
            plan.points.contains_key(&k).then_some(k)
        };
        let key = match (at(e.start().id()), at(e.end().id())) {
            (Some(a), Some(b)) if a == b => Some(a),
            (Some(a), None) | (None, Some(a)) => Some(a),
            _ => None,
        }?;
        for v in [e.start(), e.end()] {
            if mapped.insert(v.id(), key).is_some_and(|k| k != key) {
                return None;
            }
            if at(v.id()).is_none()
                && v.edges()
                    .any(|edge| !edge.fins().any(|fin| gone.contains(&fin.face)))
            {
                return None;
            }
        }
        Some(key)
    };
    let mut parts = Vec::with_capacity(gone.len());
    for &g in gone {
        let f = body.face(g)?;
        if !matches!(f.surface(), Surface::Plane(_)) || f.loops().len() != 1 {
            return None;
        }
        let mut edges = f.loops().next()?.uses();
        if edges.len() != 4 {
            return None;
        }
        let mut ring = [edges.next()?, edges.next()?, edges.next()?, edges.next()?];
        let other = |u: scx_brep::Use<'_>| {
            let e = u.edge();
            if e.fins().len() != 2 || !straight(e) {
                return None;
            }
            let n = e.fins().find(|fin| fin.face != g)?.face;
            matches!(body.face(n)?.surface(), Surface::Plane(_)).then_some(n)
        };
        let follows = |u: scx_brep::Use<'_>| {
            let v = u.start().id();
            let key = *plan.merges.get(&v).unwrap_or(&v);
            plan.points.contains_key(&key).then_some(key)
        };
        // At a single bevel both transverse ends can meet a
        // stationary face. Its two old endpoints must agree on one
        // surviving corner, unlike the long sides of the strip.
        let [first, second, ..] = ring;
        if let (Some(a), Some(b)) = (follows(first), follows(second)) {
            if a != b {
                ring.rotate_left(1);
            }
        } else {
            let i = ring
                .iter()
                .position(|&u| other(u).is_some_and(|k| gone.contains(&k)))?;
            ring.rotate_left(i);
        }
        let [a, r, b, s] = ring;
        other(a)?;
        other(b)?;
        let mut walls = [other(r)?, other(s)?];
        walls.sort_unstable();
        let (x, y) = (end(a.edge())?, end(b.edge())?);
        if walls[0] == walls[1]
            || walls.iter().any(|k| gone.contains(k))
            || ridges.remove(&(x.min(y), x.max(y)))? != walls
        {
            return None;
        }
        // A single world box can still span the middle of a turned
        // part. Bound each strip along its ridge and a support normal.
        let normal = |id| {
            let Surface::Plane(p) = body.face(id)?.surface() else {
                return None;
            };
            Some(*p.frame().z())
        };
        let z = normal(walls[0])?;
        let along = z.cross(normal(walls[1])?);
        if along.length() < 1e-6 {
            return None;
        }
        let across = *z.cross(along).normalized()?;
        let frame = Held::along([across.cross(z), across, z]);
        let old = ring.map(|u| u.start().point());
        let points = [*plan.points.get(&x)?, *plan.points.get(&y)?];
        let grow = body.resolution().zone().mm() + f.accuracy().map_or(0., |a| a.length().mm());
        let area = frame.hull(old.into_iter().chain(points))?.expanded(grow)?;
        parts.push((frame, area));
    }
    if !plan.points.keys().all(|v| mapped.contains_key(v)) {
        return None;
    }
    ridges.is_empty().then_some(parts)
}

/// Whether the heal shows no contact with the polygon face `f` (a plane's, every edge a
/// line), though its box meets the heal's (the back wall of a notch across a rim round,
/// #23106: the round's box is the whole rim's). What the heal adds or takes off is bounded by
/// the deleted faces and by what the neighbours round the gap gain or lose, so `f`, with a vertex
/// outside its `hull`, keeps clear of it when it crosses no neighbour's surface there:
///
/// - it lies strictly inside a cylinder or a sphere (convex, so its vertices say it);
/// - it lies on one side of a plane and reaches it only at vertices and edges it shares with
///   that neighbour, none at the gap. Such an edge bounds the neighbour before and after, on
///   the same side, so the neighbour gains or loses nothing at it as long as its new loops
///   bound a region.
///
/// The planes it so rests on, whose loops are checked once built; `None` when it is not
/// shown clear.
fn clears(
    body: &Brep,
    f: FaceId,
    cycles: &[Vec<Bound>],
    gone: &BTreeSet<FaceId>,
    (held, hull): (Held, &Extent3d),
    tol: f64,
) -> Result<Option<Vec<FaceId>>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    // The cheapest test first: most faces a heal meets lie in its hull.
    if face
        .uses()
        .all(|u| held.contains(hull, u.start().point(), tol))
    {
        return Ok(None);
    }
    let polygon = matches!(face.surface(), Surface::Plane(_))
        && face.uses().all(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && !u
                .start()
                .edges()
                .any(|e| e.fins().any(|x| gone.contains(&x.face)))
        });
    if !polygon {
        return Ok(None);
    }
    let around: BTreeSet<FaceId> = cycles.iter().flatten().map(|b| b.face).collect();
    let mut rests = Vec::new();
    for n in around {
        let nf = body.face(n).ok_or_else(|| absent(n.into()))?;
        let c = Carrier {
            surface: nf.surface().clone(),
            inside: 1.0,
            kept: BTreeSet::new(),
        };
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in face.uses() {
            let Some(d) = c.dist(u.start().point()) else {
                return Ok(None);
            };
            (lo, hi) = (lo.min(d), hi.max(d));
        }
        if hi < -tol {
            continue;
        }
        if !matches!(c.surface, Surface::Plane(_)) {
            return Ok(None);
        }
        if lo > tol {
            continue;
        }
        if (lo < -tol) == (hi > tol) {
            return Ok(None);
        }
        let on = |p: Point3| c.dist(p).is_some_and(|d| d.abs() <= tol);
        let shared = face.uses().all(|u| {
            let (s, e) = (u.start(), u.end());
            !on(s.point())
                || (s.edges().any(|x| x.fins().any(|y| y.face == n))
                    && (!on(e.point()) || u.edge().fins().any(|y| y.face == n)))
        });
        if !shared {
            return Ok(None);
        }
        rests.push(n);
    }
    Ok(Some(rests))
}

/// Whether plane face `f` of `made` is shown to bound a region: its edges are lines, circles,
/// ellipse arcs and polynomial NURBS edges of degree at most 3 (read by their Bezier spans,
/// [`crate::loops::plane_region_loops`]: a recorded body's straight edges are often such
/// curves), and no loop crosses or touches itself or another.
fn bounds_region(made: &Brep, f: FaceId) -> bool {
    let tol = made.resolution().xsect().mm();
    let Some(mut loops) = made
        .face(f)
        .and_then(|face| crate::loops::plane_region_loops(face, tol))
    else {
        return false;
    };
    if loops.is_empty() {
        return false;
    }
    let outer = loops.remove(0);
    scx_planar::Region::new(outer, loops, made.resolution()).is_ok()
}

/// Whether face `f` keeps out of every box of `reached` grown by `by` (a negative `by`, as
/// the box gate's, takes a contact of a few zones for none), shown on the exact NURBS image of
/// its surface over its box: with every weight positive, each patch lies in the box of its
/// control points ([`scx_nurbs_surface::patch_tree`]), so a patch whose box keeps out keeps
/// out. A patch whose box does not is split in halves both ways and tried again; a point of
/// the surface inside a box, or a piece no wider than the zone that still meets one, means
/// the face is not shown apart (`false`). Each patch box read charges one unit of the
/// operation's budget, and running out is not apart. The material the heal adds or takes
/// off lies in those boxes (the deleted faces' and the patch's), so a face apart from them
/// meets none of it, whatever its kind (the pin builds the patch and never rejects it on a
/// contact, `SmFeatureExecutive::ValidatePatch`, WR-640).
fn net_apart(
    work: &mut Work<'_, '_>,
    f: FaceId,
    reached: &[Extent3d],
    by: f64,
) -> Result<bool, LocalError> {
    let face = work.body.face(f).ok_or_else(|| absent(f.into()))?;
    let Some(over) = face.uv_box() else {
        return Ok(false);
    };
    let s = face.surface();
    let over = match s {
        Surface::Nurbs(n) => match over.intersect(n.domain()) {
            Some(x) => x,
            None => return Ok(false),
        },
        other => crate::blend::one_turn(other, over),
    };
    let held = work.held;
    let Some(image) = s.to_nurbs(&over).ok().and_then(|n| held.net(n)) else {
        return Ok(false);
    };
    let zone = work.res.zone().mm();
    let Some(grown) = reached
        .iter()
        .map(|z| z.expanded(by))
        .collect::<Option<Vec<Extent3d>>>()
    else {
        return Ok(false);
    };
    let inside = |p: Point3| grown.iter().any(|z| z.contains_point(p, 0.0));
    let mut todo = vec![image];
    while let Some(piece) = todo.pop() {
        if work.stop.check().is_err() {
            return Err(LocalError::Stopped);
        }
        let (ku, kv) = (piece.knots(ParamAxis::U), piece.knots(ParamAxis::V));
        for &[su, sv] in piece.patch_tree().patches() {
            if work.budget.charge(1).is_err() {
                return Ok(false);
            }
            let b = patch_box(&piece, su, sv);
            if b.weights[0].partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                return Ok(false);
            }
            let (lo, hi) = (b.bbox.lo, b.bbox.hi);
            let Some(pb) = Extent3d::hull([
                Point3::new(lo[0], lo[1], lo[2]),
                Point3::new(hi[0], hi[1], hi[2]),
            ]) else {
                return Ok(false);
            };
            if grown.iter().all(|z| pb.are_disjoint(z, 0.0)) {
                continue;
            }
            let (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) =
                (ku.get(su), ku.get(su + 1), kv.get(sv), kv.get(sv + 1))
            else {
                return Ok(false);
            };
            let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
            if inside(held.point(s.point(Point2::new(um, vm)))) {
                return Ok(false);
            }
            if pb.max_length() <= zone {
                return Ok(false);
            }
            for (a, c) in [(u0, um), (um, u1)] {
                for (d, e) in [(v0, vm), (vm, v1)] {
                    let Some(q) = Extent1d::new(a, c).zip(Extent1d::new(d, e)) else {
                        return Ok(false);
                    };
                    match piece.restrict(&Extent2d::from_intervals(q.0, q.1)) {
                        Ok(x) => todo.push(x),
                        Err(_) => return Ok(false),
                    }
                }
            }
        }
    }
    Ok(true)
}

/// A surface the heal extends, as a signed distance (outside positive), and the side of the
/// deleted faces: the material the heal adds lies on that side.
struct Carrier {
    surface: Surface,
    /// `-1.0` or `1.0`: the side the deleted faces' points lie on.
    inside: f64,
    /// The vertices of the neighbour this surface carries that no deleted face reaches: the
    /// heal grows the neighbour only off its old face, so a face meeting the surface at one of
    /// them meets the neighbour where it already stood, not the patch (PF1879: a boss's wall
    /// standing on a top whose rim rounds are deleted). Empty where no face is named.
    kept: BTreeSet<VertexId>,
}

impl Carrier {
    /// Signed distance of `p` (plane along its normal, cylinder and sphere radially, torus
    /// from its tube's centre circle).
    fn dist(&self, p: Point3) -> Option<f64> {
        match &self.surface {
            Surface::Plane(s) => {
                let f = s.frame();
                Some((p - f.origin()).dot(*f.z()))
            }
            Surface::Cylinder(s) => {
                let f = s.frame();
                let q = p - f.origin();
                let z = *f.z();
                let h = q.dot(z);
                Some((q - z * h).length() - s.radius().mm())
            }
            Surface::Sphere(s) => Some((p - s.frame().origin()).length() - s.radius().mm()),
            Surface::Torus(s) => {
                let f = s.frame();
                let q = p - f.origin();
                let z = *f.z();
                let h = q.dot(z);
                let rho = (q - z * h).length() - s.major().mm();
                Some((rho * rho + h * h).sqrt() - s.minor().mm())
            }
            _ => None,
        }
    }
}

/// The plane, cylinder, sphere and torus neighbours of a piece's cycles, each with the side
/// its deleted faces lie on (taken at the deleted vertex farthest from it), and whether every
/// neighbour is analytic (a NURBS neighbour has no distance here, so no test may rest on
/// every carrier).
fn carriers(
    body: &Brep,
    cycles: &[Vec<Bound>],
    gone: &[FaceId],
    every_gone: &BTreeSet<FaceId>,
) -> Result<(Vec<Carrier>, bool), LocalError> {
    let mut pts = Vec::new();
    for &g in gone {
        pts.extend(face_points(body, g)?);
    }
    let seen: BTreeSet<FaceId> = cycles.iter().flatten().map(|b| b.face).collect();
    let mut out = Vec::new();
    let mut every = true;
    for f in seen {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        every &= is_analytic(face.surface());
        let kept = face
            .uses()
            .map(scx_brep::Use::start)
            .filter(|v| {
                !v.edges()
                    .any(|e| e.fins().any(|x| every_gone.contains(&x.face)))
            })
            .map(scx_brep::Vertex::id)
            .collect();
        let c = Carrier {
            surface: face.surface().clone(),
            inside: 1.0,
            kept,
        };
        let far = pts
            .iter()
            .filter_map(|p| c.dist(*p))
            .fold(0.0_f64, |m, d| if d.abs() > m.abs() { d } else { m });
        if far != 0.0 && c.dist(Point3::ORIGIN).is_some() {
            out.push(Carrier {
                inside: far.signum(),
                ..c
            });
        }
    }
    Ok((out, every))
}

/// The first face of `near` the heal's extended surfaces meet inside the patch's reach, if any,
/// with its place in `near`. Certificates only, from the face's own vertices and box: vertices strictly
/// on both sides of a carrier, or one on it and inside the hull (not on the gap's loop), mean the face meets the
/// patch; a face whose box lies strictly on the material side of a carrier, with every
/// vertex there, is swallowed. A face with no certificate is left to the box test. Where the
/// reach is a ring's pieces (`pieces`, [`ring_pieces`]), a face whose surface keeps out of
/// every piece is not named as met, wherever its vertices lie. Over one coarse box the
/// exclusion is not drawn here: a face it clears there is still left to the box test, which
/// cannot clear what such a box crosses (the sleeve over a groove,
/// `issue_3218_defeature_limits.rs`, would go from a refusal to unsupported).
fn patch_meets(
    work: &Work<'_, '_>,
    near: &[FaceId],
    meets: &[FaceId],
    (carriers, every, on_gap): (&[Carrier], bool, &BTreeSet<VertexId>),
    gaps: &[Extent3d],
    zones: &[Extent3d],
    pieces: Option<&[Extent3d]>,
    band: Option<&Band>,
) -> Result<Option<(usize, DeleteRefusal)>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let held = work.held;
    let zone = work.res.zone().mm();
    for (at, &f) in near.iter().enumerate() {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let pts = face_points(body, f)?;
        let ids = face_vertex_ids(body, f)?;
        let b = held.face(face, zone).ok_or(LocalDefect::NoBox)?;
        let wide = meets.binary_search(&f).is_ok();
        for c in carriers {
            let d: Vec<f64> = pts.iter().filter_map(|p| c.dist(*p)).collect();
            // A vertex the face shares with the carrier's own face, away from the gap, is
            // where the two already meet ([`Carrier::kept`]), no certificate of the patch;
            // nor is one on the gap's own loop, where the patch ends at the face (PF4971: the
            // front of a block at the foot of its rounded upright, where the later round's
            // corner patch closes to a point on the bottom round; the pin has no such test).
            let on_in_hull = ids.iter().zip(&pts).zip(&d).any(|((v, p), d)| {
                d.abs() <= tol
                    && !c.kept.contains(v)
                    && !on_gap.contains(v)
                    && gaps.iter().any(|g| held.contains(g, *p, 0.0))
            });
            let both = d.iter().any(|&x| x > tol) && d.iter().any(|&x| x < -tol);
            // A face whose surface keeps out of every box the heal adds to cannot meet the
            // patch, however its vertices fall about a carrier (PF1129: a ball crossing the
            // floor's plane far outside the round between the floor and a boss on it).
            if (on_in_hull || (wide && both) || ball_meets(body, f, c, (held, gaps), tol)?)
                && !pieces.is_some_and(|p| misses_boxes(face.surface(), held, p, tol))
                && !band.is_some_and(|b| b.clears(face, tol))
            {
                return Ok(Some((at, DeleteRefusal::PatchIntersectsFace { face: f })));
            }
            // Wholly on the material side: every corner of the box (the farthest point of a
            // convex distance), and every vertex, strictly inside, and the box within the
            // patch's reach (a bore under a rim band is on the side wall's material side but
            // nowhere near the material the band adds).
            let side = c.inside;
            let corners = held.corners(&b);
            let inner = !d.is_empty()
                && d.iter().all(|&x| x * side > tol)
                && corners
                    .iter()
                    .all(|p| c.dist(*p).is_some_and(|x| x * side > tol))
                && zones
                    .iter()
                    .chain(gaps)
                    .any(|z| box_corners(&b).iter().all(|p| z.contains_point(*p, 0.0)));
            if inner && c.inside < 0.0 {
                return Ok(Some((at, DeleteRefusal::PatchEnclosesFace { face: f })));
            }
        }
        // The heal takes material away (every carrier has the deleted faces on its outer
        // side): a face strictly outside every carrier, with its box inside the deleted
        // faces' boxes, lies in the material taken off and would be left floating (the pin's
        // defeature refuses a cavity in a removed bevel, `issue_3218_defeature_limits.rs`).
        let removal = every && !carriers.is_empty() && carriers.iter().all(|c| c.inside > 0.0);
        let corners = held.corners(&b);
        let own = box_corners(&b);
        let within = |g: &Extent3d| own.iter().all(|p| g.contains_point(*p, 0.0));
        if removal && gaps.iter().any(within) {
            let outside = carriers.iter().all(|c| {
                pts.iter()
                    .chain(&corners)
                    .all(|p| c.dist(*p).is_some_and(|x| x > tol))
            });
            if outside {
                return Ok(Some((at, DeleteRefusal::PatchEnclosesFace { face: f })));
            }
        }
    }
    Ok(None)
}

/// Whether face `f` keeps out of all the heal fills when `gone` is deleted (#19692: holes
/// beside a cut ball's rim and beside each other, deleted to fill them). Every face beside
/// the gap must be a plane whose loops meeting it run wholly along it, so the heal only drops
/// those loops, adding each plane's ground inside its loop. The filled material is then
/// bounded by `gone` and that ground, both within the hull of `gone`, and `f` is clear of a
/// convex set holding that hull:
///
/// - a sphere `f`, when every face of `gone` lies strictly inside its ball. A face's farthest
///   point from the centre is bounded in closed form: a cylinder's by its radius plus the
///   axis's distance from the centre, with its box's reach along the axis; any other face's
///   by its box's corners.
/// - a cylinder `f`, when `gone` is one cylinder face and planes whose edges all lie on it
///   (a hole's wall and floor), so the hull lies in that cylinder's tube over its box's reach
///   along the axis, and the tube's axis there keeps more than both radii from `f`'s axis.
/// - a cylinder `f`, when every face of `gone` lies strictly inside its solid cylinder (a
///   dimple sunk in a disc's top, near its wall: PF2060, [`in_tube`]).
/// - a cone `f`, when `gone` is such a hole whose tube lies strictly inside one nappe of the
///   cone (a hole drilled in a frustum's top, near its wall: the pin's #24675), [`in_cone`].
///
/// Certificates only: anything else is not cleared.
fn filled_clear(
    body: &Brep,
    f: FaceId,
    gone: &[FaceId],
    held: Held,
    zone: f64,
    tol: f64,
) -> Result<bool, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    if !matches!(
        face.surface(),
        Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_)
    ) {
        return Ok(false);
    }
    let is_gone = |g: FaceId| gone.contains(&g);
    let mut faces = Vec::with_capacity(gone.len());
    for &g in gone {
        let gf = body.face(g).ok_or_else(|| absent(g.into()))?;
        for u in gf.uses() {
            let e = u.edge();
            for x in e.fins().filter(|x| !is_gone(x.face)) {
                let n = body.face(x.face).ok_or_else(|| absent(x.face.into()))?;
                if !matches!(n.surface(), Surface::Plane(_)) {
                    return Ok(false);
                }
                let whole = n
                    .loops()
                    .filter(|lp| lp.uses().any(|w| w.edge().id() == e.id()))
                    .all(|lp| lp.uses().all(|w| w.edge().fins().any(|y| is_gone(y.face))));
                if !whole {
                    return Ok(false);
                }
            }
        }
        let Some(b) = held.face(gf, zone) else {
            return Ok(false);
        };
        faces.push((gf, held.corners(&b)));
    }
    match face.surface() {
        Surface::Sphere(ball) => Ok(in_ball(
            &faces,
            ball.frame().origin(),
            ball.radius().mm() - tol,
        )),
        Surface::Cylinder(other) => Ok(off_tube(&faces, other, tol) || in_tube(&faces, other, tol)),
        Surface::Cone(cone) => Ok(in_cone(&faces, cone, tol)),
        _ => Ok(false),
    }
}

/// Whether every face of `faces` (each with its box's corners) lies strictly within `reach`
/// of `o` ([`filled_clear`]).
fn in_ball(faces: &[(scx_brep::Face<'_>, Vec<Point3>)], o: Point3, reach: f64) -> bool {
    faces.iter().all(|(gf, corners)| {
        let far = match gf.surface() {
            Surface::Cylinder(c) => {
                let a = c.frame().z().as_vec();
                let w = o - c.frame().origin();
                let off = (w - a * w.dot(a)).length();
                let along = corners
                    .iter()
                    .map(|p| (*p - o).dot(a).abs())
                    .fold(0.0, f64::max);
                scx_num::fmath::hypot(off + c.radius().mm(), along)
            }
            _ => corners
                .iter()
                .map(|p| (*p - o).length())
                .fold(0.0, f64::max),
        };
        far < reach
    })
}

/// Whether `faces` are one cylinder face and planes whose edges all lie on it, and that
/// cylinder's tube over the faces' reach along its axis keeps more than both radii and `tol`
/// from `other`'s axis ([`filled_clear`]). A point of the tube is within its radius of the
/// axis segment, and a point of `other`'s solid within its radius of its axis, so they share
/// no point. The segment's nearest approach to a line is in closed form.
fn off_tube(faces: &[(scx_brep::Face<'_>, Vec<Point3>)], other: &Cylinder, tol: f64) -> bool {
    let Some(Tube {
        o,
        a,
        radius,
        t0,
        t1,
    }) = tube_of(faces)
    else {
        return false;
    };
    // The distance from `o + t a` to `other`'s axis is |w + t u| with the parts square to it.
    let b = other.frame().z().as_vec();
    let w = o - other.frame().origin();
    let w = w - b * w.dot(b);
    let u = a - b * a.dot(b);
    let uu = u.dot(u);
    let t = if uu > 0.0 {
        (-w.dot(u) / uu).clamp(t0, t1)
    } else {
        t0
    };
    let near = (w + u * t).length();
    near > radius + other.radius().mm() + tol
}

/// Whether every face of `faces` (each with its box's corners) lies strictly within `other`'s
/// radius less `tol` of its axis ([`filled_clear`]): the filled material is then inside the
/// open solid cylinder and `other`'s surface keeps out of it. A face's farthest distance from
/// the axis is bounded in closed form: a sphere's by its centre's distance plus its radius, a
/// cylinder's along the same axis direction by its axis's distance plus its radius, and every
/// face's by its box's corners (the distance from a line is convex), the least bound taken.
fn in_tube(faces: &[(scx_brep::Face<'_>, Vec<Point3>)], other: &Cylinder, tol: f64) -> bool {
    let o = other.frame().origin();
    let b = other.frame().z().as_vec();
    let off = |p: Point3| {
        let w = p - o;
        (w - b * w.dot(b)).length()
    };
    let reach = other.radius().mm() - tol;
    faces.iter().all(|(gf, corners)| {
        let boxed = corners.iter().map(|p| off(*p)).fold(0.0, f64::max);
        let own = match gf.surface() {
            Surface::Sphere(ball) => off(ball.frame().origin()) + ball.radius().mm(),
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(b).length() == 0.0 => {
                off(c.frame().origin()) + c.radius().mm()
            }
            _ => f64::INFINITY,
        };
        boxed.min(own) < reach
    })
}

/// A hole's tube: the points within `radius` of the axis segment `o + t a`, `t` in
/// `[t0, t1]`, holding its wall and floor ([`tube_of`]).
struct Tube {
    o: Point3,
    a: Vec3,
    radius: f64,
    t0: f64,
    t1: f64,
}

/// The tube of `faces` when they are one cylinder face and planes whose edges all lie on it
/// (a hole's wall and floor): the cylinder's tube over the faces' boxes' reach along its
/// axis, which holds them and their hull.
fn tube_of(faces: &[(scx_brep::Face<'_>, Vec<Point3>)]) -> Option<Tube> {
    let mut tubes = faces.iter().filter_map(|(gf, _)| match gf.surface() {
        Surface::Cylinder(c) => Some((gf.id(), c)),
        _ => None,
    });
    let (Some((wall, tube)), None) = (tubes.next(), tubes.next()) else {
        return None;
    };
    let on_wall = faces.iter().all(|(gf, _)| {
        gf.id() == wall
            || (matches!(gf.surface(), Surface::Plane(_))
                && gf.uses().all(|u| u.edge().fins().any(|x| x.face == wall)))
    });
    if !on_wall {
        return None;
    }
    let (o, a) = (tube.frame().origin(), tube.frame().z().as_vec());
    let (mut t0, mut t1) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in faces.iter().flat_map(|(_, c)| c.iter()) {
        let t = (*p - o).dot(a);
        t0 = t0.min(t);
        t1 = t1.max(t);
    }
    if t0.is_nan() || t1.is_nan() || t0 > t1 {
        return None;
    }
    Some(Tube {
        o,
        a,
        radius: tube.radius().mm(),
        t0,
        t1,
    })
}

/// Whether `faces` are a hole's tube ([`tube_of`]) lying strictly inside one nappe of `cone`
/// by more than `tol` ([`filled_clear`]). With `s` the height along the cone's axis and `rho`
/// the distance from it, a point inside the nappe where the cone's radius `R(s) = r + k s` is
/// above zero lies at least `(R(s) - rho) cos(half_angle)` from the cone (its distance to the
/// generator in its own meridian plane; the opposite one is farther). A tube point
/// `o + t a + v`, `v` square to `a` and `|v| <= r_t`, has `rho <= rho(t) + r_t` and `s` within
/// `r_t e` of the axis point's `s(t)`, `e = |a x b|` the tilt, so
/// `R(s) - rho >= g(t) = R(s(t)) - |k| r_t e - rho(t) - r_t`. `R(s(t))` is linear in `t` and
/// `rho(t)` convex (a distance to a line), so `g` is concave and its least value over
/// `[t0, t1]` is at an end: both ends with `g cos(half_angle) > tol` clear the tube.
fn in_cone(
    faces: &[(scx_brep::Face<'_>, Vec<Point3>)],
    cone: &scx_surface::Cone,
    tol: f64,
) -> bool {
    let Some(Tube {
        o,
        a,
        radius,
        t0,
        t1,
    }) = tube_of(faces)
    else {
        return false;
    };
    let (c, b) = (cone.frame().origin(), cone.frame().z().as_vec());
    let (r0, k) = (cone.radius().mm(), cone.slope());
    let cos = scx_num::fmath::cos(cone.half_angle());
    let spread = radius * a.cross(b).length();
    let clear = |t: f64| {
        let w = o + a * t - c;
        let s = w.dot(b);
        let rho = (w - b * s).length();
        let big = r0 + k * s - k.abs() * spread;
        big > 0.0 && (big - rho - radius) * cos > tol
    };
    clear(t0) && clear(t1)
}

/// Whether `surface` keeps strictly out of every box in `boxes`: a plane with each box's
/// corners strictly on one side of it, a sphere or cylinder with them strictly inside (the
/// inside is convex, so the box lies in it and the surface misses the box), or a cylinder
/// with the box strictly outside it ([`outside_cylinder`]: a bore beside a ring round's
/// pieces, PF1841). Certificates only; any other surface, or a corner within `tol`, is not
/// cleared.
fn misses_boxes(surface: &Surface, held: Held, boxes: &[Extent3d], tol: f64) -> bool {
    if !matches!(
        surface,
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
    ) {
        return false;
    }
    let own = Carrier {
        surface: surface.clone(),
        inside: 1.0,
        kept: BTreeSet::new(),
    };
    let plane = matches!(surface, Surface::Plane(_));
    !boxes.is_empty()
        && boxes.iter().all(|g| {
            let d: Vec<f64> = held
                .corners(g)
                .iter()
                .filter_map(|p| own.dist(*p))
                .collect();
            d.len() == 8
                && (d.iter().all(|&x| x < -tol)
                    || (plane && d.iter().all(|&x| x > tol))
                    || matches!(surface, Surface::Cylinder(c) if outside_cylinder(c, &held.corners(g), tol)))
        })
}

/// Whether the box of `corners` lies strictly outside cylinder `c`, farther than `tol` from
/// it: the box's shadow along the axis is the convex hull of its corners' shadows (a box is
/// the hull of its corners, and the shadow of a hull is the hull of the shadows), so the box
/// keeps out of the cylinder exactly when that polygon keeps more than the radius plus `tol`
/// from the axis. `false` for a polygon holding the axis or a point not finite.
fn outside_cylinder(c: &Cylinder, corners: &[Point3], tol: f64) -> bool {
    let f = c.frame();
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    let mut pts: Vec<(f64, f64)> = corners
        .iter()
        .map(|&p| {
            let q = p - f.origin();
            (q.dot(x), q.dot(y))
        })
        .collect();
    if pts.iter().any(|p| !(p.0.is_finite() && p.1.is_finite())) {
        return false;
    }
    let hull = convex_hull(&mut pts);
    let reach = c.radius().mm() + tol;
    let Some(&last) = hull.last() else {
        return false;
    };
    // each edge of the polygon, closing from the last point to the first
    let edges = || {
        core::iter::once(last)
            .chain(hull.iter().copied())
            .zip(hull.iter().copied())
    };
    // the axis inside the polygon (or on it): no edge has it strictly on its right
    let holds = hull.len() >= 3
        && edges().all(|(a, b)| (b.0 - a.0) * (0.0 - a.1) - (b.1 - a.1) * (0.0 - a.0) >= 0.0);
    !holds && edges().all(|(a, b)| segment_from_origin(a, b) > reach)
}

/// The convex hull of `pts`, counter-clockwise (Andrew's monotone chain), with no repeated
/// or collinear points.
fn convex_hull(pts: &mut [(f64, f64)]) -> Vec<(f64, f64)> {
    pts.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let turns_left = |h: &[(f64, f64)], p: (f64, f64)| match h {
        [.., o, a] => (a.0 - o.0) * (p.1 - o.1) - (a.1 - o.1) * (p.0 - o.0) > 0.0,
        _ => true,
    };
    let mut hull: Vec<(f64, f64)> = Vec::with_capacity(2 * pts.len());
    let chain = |hull: &mut Vec<(f64, f64)>, p: (f64, f64), start: usize| {
        while hull.len() >= start + 2 && !turns_left(hull.get(start..).unwrap_or_default(), p) {
            hull.pop();
        }
        hull.push(p);
    };
    for &p in pts.iter() {
        chain(&mut hull, p, 0);
    }
    hull.pop();
    let start = hull.len();
    for &p in pts.iter().rev() {
        chain(&mut hull, p, start);
    }
    hull.pop();
    hull.dedup();
    hull
}

/// The distance from the origin to the segment from `a` to `b`.
fn segment_from_origin(a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    let t = if len2 > 0.0 {
        (-(a.0 * dx + a.1 * dy) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    scx_num::fmath::hypot(a.0 + t * dx, a.1 + t * dy)
}

/// Whether plane face `f` keeps apart from the heal where the closure built its patch as faces
/// (`pieces`, [`Reach::pieces`]): each piece and each deleted face (`gone`) boxed in the
/// plane's own frame ([`Held::of`] the face: its normal one of the axes) lies wholly on one
/// side of the plane by more than `tol` ([`misses_boxes`]). The patch is the kept pieces, and
/// the neighbours grow by exactly them, so nothing the heal adds lies outside them; the boxes
/// the gate holds in the deleted faces' frame are larger than a piece turned against it (a
/// plane piece ending just above a bottom face, `fillet1019_6`).
fn flat_apart(
    body: &Brep,
    f: FaceId,
    pieces: &[(Brep, Vec<FaceId>)],
    gone: &[FaceId],
    zone: f64,
    tol: f64,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    if pieces.is_empty() || !matches!(face.surface(), Surface::Plane(_)) {
        return false;
    }
    let held = Held::of(body, &[f]);
    let mut boxes = Vec::new();
    let made = pieces
        .iter()
        .flat_map(|(b, fs)| fs.iter().map(move |&p| b.face(p)));
    for p in made.chain(gone.iter().map(|&g| body.face(g))) {
        let Some(b) = p.and_then(|p| held.face(p, zone)) else {
            return false;
        };
        boxes.push(b);
    }
    misses_boxes(face.surface(), held, &boxes, tol)
}

/// A planar component can share a support with a growing neighbour
/// but be on the far side of a cut. Its rectangular bounds may cover
/// the gap. Try a separating direction in the plane, chosen from the
/// two box centres. Every linear extremum on a bounded plane patch
/// lies on its rim. Enclose the full curves, including their accuracy,
/// and all eight corners of the reach in this frame.
fn rim_apart(
    body: &Brep,
    f: FaceId,
    held: Held,
    hull: &Extent3d,
    zone: f64,
    tol: f64,
) -> Option<bool> {
    let face = body.face(f)?;
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    if face.record().is_bounded_region() != Some(true) {
        return None;
    }
    let d = held.world(hull.mid()) - face.bounding_box()?.mid();
    let z = plane.frame().z().as_vec();
    let y = z.cross(d).normalized()?.as_vec();
    let x = y.cross(z).normalized()?.as_vec();
    let frame = Held::along([x, y, z]);
    let extent = frame.hull(held.corners(hull))?;
    let uses: Vec<_> = face.uses().map(|u| u.record().clone()).collect();
    let rim = edges_box(body, frame, &uses).ok()?;
    let grow = face.accuracy().map_or(0., |a| a.length().mm()) + zone;
    Some(rim.expanded(grow)?.are_disjoint(&extent, tol))
}

/// No single separating axis need exist for a concave planar trim.
/// The projection of the reach lies in the rectangle enclosing its
/// eight projected corners. Only accept a proof for the entire cell,
/// including the accuracy of the rim and the distance allowance.
fn outside_trim(
    work: &mut Work<'_, '_>,
    f: FaceId,
    held: Held,
    hull: &Extent3d,
) -> Result<bool, LocalError> {
    let face = work.body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = face.surface() else {
        return Ok(false);
    };
    for _ in face.uses() {
        work.stop.check().map_err(|_| LocalError::Stopped)?;
        if work.budget.charge(1).is_err() {
            return Ok(false);
        }
    }
    let grow =
        face.rim_accuracy().map_or(0., |a| a.length().mm()) + work.res.zone().mm() + work.tol;
    let mut bounds: Option<Extent2d> = None;
    for p in held.corners(hull) {
        let Some(point) = Extent3d::hull([p]) else {
            return Ok(false);
        };
        let [u, v] = plane.foot_over(&point, grow);
        let Some(b) = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi) else {
            return Ok(false);
        };
        bounds = Some(bounds.map_or(b, |r| r.union(b)));
    }
    let outside =
        bounds.and_then(|cell| face.side_of_cell(cell)) == Some(scx_brep::UvSide::Outside);
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(outside)
}

/// Whether face `f` is a whole sphere (each edge collapsed or a seam of `f` alone) that
/// touches or crosses carrier `c` where the heal reaches: its closed-form distance to the
/// carrier's surface within `tol`, and its point nearest that surface in a gap box. Its
/// vertices (the poles) need not be on the carrier, so the vertex certificates miss a touch
/// inside the face (the pin refuses a point contact, `ValidatePatch`, #20656). A plane's,
/// cylinder's or sphere's distance from the ball's centre `d`, with `rho` the centre's distance
/// from the axis or centre (none for a plane) and `big` the carrier's radius, gives the gap
/// `max(|d| - r, r - rho - big)`.
fn ball_meets(
    body: &Brep,
    f: FaceId,
    c: &Carrier,
    (held, gaps): (Held, &[Extent3d]),
    tol: f64,
) -> Result<bool, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Sphere(ball) = face.surface() else {
        return Ok(false);
    };
    let whole = face.uses().all(|u| {
        matches!(u.edge().shape(), EdgeShape::Collapsed) || u.edge().fins().all(|x| x.face == f)
    });
    if !whole {
        return Ok(false);
    }
    let (o, r) = (ball.frame().origin(), ball.radius().mm());
    let Some(d) = c.dist(o) else {
        return Ok(false);
    };
    // The unit direction in which the carrier's distance grows at the centre, and the
    // centre's distance from its axis or centre with the carrier's radius.
    let (up, inner) = match &c.surface {
        Surface::Plane(s) => (*s.frame().z(), None),
        Surface::Cylinder(s) => {
            let z = *s.frame().z();
            let q = o - s.frame().origin();
            let radial = q - z * q.dot(z);
            (radial, Some((radial.length(), s.radius().mm())))
        }
        Surface::Sphere(s) => {
            let q = o - s.frame().origin();
            (q, Some((q.length(), s.radius().mm())))
        }
        _ => return Ok(false),
    };
    let near = d.abs() - r;
    let gap = inner.map_or(near, |(rho, big)| near.max(r - rho - big));
    if gap > tol {
        return Ok(false);
    }
    // A centre on the axis or at the centre has no nearest point; no certificate then.
    let Some(up) = up.normalized() else {
        return Ok(false);
    };
    let foot = if d > 0.0 { o - up * r } else { o + up * r };
    Ok(gaps.iter().any(|g| held.contains(g, foot, tol)))
}

/// A box holding deleted face `g`: its stored box, met, on a NURBS surface, with the box of
/// that surface's control points restricted to the face's uv box, grown as the stored box is
/// (by the face's accuracy and the zone). With every weight positive the restricted surface
/// lies in its control points' box (the convex-hull property, as [`net_apart`] reads it), and
/// the face lies on it. The stored box encloses the whole uv box at once and can run far past
/// the face along a rolling ball's rails (a top round ending on a corner round, the pin's
/// `issue_3218_defeature_limits.rs`), so a
/// wall beside the round that the heal never reaches would be named.
fn gap_box(body: &Brep, held: Held, g: FaceId) -> Result<Extent3d, LocalError> {
    let face = body.face(g).ok_or_else(|| absent(g.into()))?;
    let zone = body.resolution().zone().mm();
    let stored = held.face(face, zone).ok_or(LocalDefect::NoBox)?;
    // A ruled face lies in its edges' box (a window's cubic arch, PF1485); every one of its
    // edges bounds it.
    if ruled(face.surface()) {
        let uses: Vec<EdgeUse> = face.uses().map(|u| u.record().clone()).collect();
        let own = edges_box(body, held, &uses)?
            .expanded(zone)
            .ok_or(LocalDefect::NoBox)?;
        return Ok(own.intersect(stored).unwrap_or(stored));
    }
    let (Surface::Nurbs(n), Some(uv)) = (face.surface(), face.uv_box()) else {
        return Ok(stored);
    };
    // A face on the surface's continuation past its domain is not in the restricted net.
    let d = n.domain();
    if !(d.contains_point(uv.min(), 0.0) && d.contains_point(uv.max(), 0.0)) {
        return Ok(stored);
    }
    let Ok(net) = face.surface().to_nurbs(&uv) else {
        return Ok(stored);
    };
    let positive = |w: &f64| w.partial_cmp(&0.0) == Some(std::cmp::Ordering::Greater);
    if net
        .weights()
        .is_some_and(|w| !w.points().iter().all(positive))
    {
        return Ok(stored);
    }
    let grow = face.accuracy().map_or(0.0, |a| a.length().mm()) + body.resolution().zone().mm();
    let points = net.points().points().iter();
    let tight = held
        .hull(points.map(|p| Point3::new(p[0], p[1], p[2])))
        .and_then(|b| b.expanded(grow))
        .and_then(|b| b.intersect(stored));
    Ok(tight.unwrap_or(stored))
}

/// The points of a face's vertices.
fn face_points(body: &Brep, f: FaceId) -> Result<Vec<Point3>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let mut out = Vec::new();
    for u in face.uses() {
        let e = u.record().edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        for v in edge.ends() {
            out.push(body.vertex(v).ok_or_else(|| absent(v.into()))?.point());
        }
    }
    Ok(out)
}

/// The vertices of face `f`, in [`face_points`]' order.
fn face_vertex_ids(body: &Brep, f: FaceId) -> Result<Vec<VertexId>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let mut out = Vec::new();
    for u in face.uses() {
        let e = u.record().edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        out.extend(edge.ends());
    }
    Ok(out)
}

/// The eight corners of a box.
fn box_corners(b: &Extent3d) -> Vec<Point3> {
    let mut v = Vec::with_capacity(8);
    for i in [b.x_min(), b.x_max()] {
        for j in [b.y_min(), b.y_max()] {
            for k in [b.z_min(), b.z_max()] {
                v.push(Point3::new(i, j, k));
            }
        }
    }
    v
}

/// The neighbours' uses of gap edges, by neighbour, loop and position.
fn bounds(work: &Work<'_, '_>, gone: &BTreeSet<FaceId>) -> Result<Vec<Bound>, LocalError> {
    let body = work.body;
    let mut neighbours = BTreeSet::new();
    for &g in gone {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        for u in face.uses() {
            let e = u.record().edge;
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            // A pole (a collapsed edge only the gone faces use) goes with them.
            if matches!(edge.shape(), EdgeShape::Collapsed)
                && edge.fins().all(|f| gone.contains(&f.face))
            {
                continue;
            }
            if edge.fins().count() != 2 {
                return Err(DeleteUnsupported::NonManifold { edge: e }.into());
            }
            neighbours.extend(edge.fins().map(|f| f.face).filter(|f| !gone.contains(f)));
        }
    }
    let mut out = Vec::new();
    for &n in &neighbours {
        let face = body.face(n).ok_or_else(|| absent(n.into()))?;
        let flip = out_reversed(body, n)?;
        for (lp, l) in face.record().loops.iter().enumerate() {
            for (pos, u) in l.uses.iter().enumerate() {
                let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                if edge.fins().any(|f| gone.contains(&f.face)) {
                    let geom = edge.geometry();
                    let sense = if flip { u.sense.reversed() } else { u.sense };
                    out.push(Bound {
                        face: n,
                        lp,
                        pos,
                        sense,
                        from: geom.start(sense),
                        to: geom.end(sense),
                    });
                }
            }
        }
    }
    Ok(out)
}

/// The bounds chained end to start into closed cycles, each from its lowest bound.
fn cycles(bounds: &[Bound]) -> Result<Vec<Vec<Bound>>, LocalError> {
    let mut by_from: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, b) in bounds.iter().enumerate() {
        if by_from.insert(b.from, i).is_some() {
            return Err(DeleteUnsupported::Pinched { vertex: b.from }.into());
        }
    }
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for start in 0..bounds.len() {
        if seen.contains(&start) {
            continue;
        }
        let mut c = Vec::new();
        let mut i = start;
        loop {
            let b = *nth(bounds, i)?;
            if !seen.insert(i) {
                if i == start {
                    break;
                }
                return Err(DeleteUnsupported::Pinched { vertex: b.from }.into());
            }
            c.push(b);
            let to = b.to;
            i = *by_from
                .get(&to)
                .ok_or(DeleteUnsupported::Pinched { vertex: to })?;
        }
        out.push(c);
    }
    Ok(out)
}

/// The deleted faces in pieces joined by shared edges, each face's piece number (pieces by
/// their lowest face).
fn pieces(body: &Brep, gone: &BTreeSet<FaceId>) -> Result<BTreeMap<FaceId, usize>, LocalError> {
    let mut piece: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut next = 0;
    for &start in gone {
        if piece.contains_key(&start) {
            continue;
        }
        let mut stack = vec![start];
        piece.insert(start, next);
        while let Some(f) = stack.pop() {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for u in face.uses() {
                let e = u.record().edge;
                let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
                for fin in edge.fins() {
                    if gone.contains(&fin.face) && !piece.contains_key(&fin.face) {
                        piece.insert(fin.face, next);
                        stack.push(fin.face);
                    }
                }
            }
        }
        next += 1;
    }
    Ok(piece)
}

/// The deleted face on the other side of a bound's edge.
fn gap_face(body: &Brep, gone: &BTreeSet<FaceId>, b: Bound) -> Result<FaceId, LocalError> {
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let u = face
        .record()
        .loops
        .get(b.lp)
        .and_then(|l| l.uses.get(b.pos))
        .ok_or(LocalDefect::Boundary)?;
    let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
    edge.fins()
        .map(|f| f.face)
        .find(|f| gone.contains(f))
        .ok_or_else(|| LocalDefect::Boundary.into())
}

/// What a closure adds: one box over all of it, or a band's pieces (LO14), each taken with
/// the deleted faces' boxes it meets.
struct Reach {
    parts: Vec<Extent3d>,
    split: bool,
    /// The parts hold the deleted faces too (a ring's spans, [`ring_pieces`]), so they stand
    /// for the deleted faces' boxes as well.
    fine: bool,
    /// The middle of a shaft nothing the closure adds or takes off reaches.
    core: Option<mouths::Core>,
    /// The patch's own faces, where the closure builds them as faces of their own (the
    /// extended rings' kept pieces, [`extended`]): a plane the boxes name is apart from the
    /// heal when each of them and each deleted face keeps to one side of it ([`flat_apart`]).
    pieces: Vec<(Brep, Vec<FaceId>)>,
    /// The radial band a coaxial ring's heal keeps to ([`ring_band`], PF1841).
    band: Option<Band>,
}

impl Reach {
    fn whole(b: Extent3d) -> Self {
        Self {
            parts: vec![b],
            split: false,
            fine: false,
            core: None,
            pieces: Vec::new(),
            band: None,
        }
    }
}

/// What a coaxial ring's heal adds or takes off lies between `lo` and `hi` from `axis`'s z
/// axis ([`ring_band`]): a face whose surface keeps strictly out of that shell keeps clear
/// of the heal, wherever its box lies (PF1841: a bore beside a rim round, inside the
/// quarter-turn boxes of the round's pieces but clear of the annulus the round sweeps).
#[derive(Clone, Copy, Debug)]
struct Band {
    axis: Frame,
    lo: f64,
    hi: f64,
}

impl Band {
    /// The distance from the band's axis to `p`.
    fn rho(&self, p: Point3) -> f64 {
        (p - self.axis.origin())
            .cross(self.axis.z().as_vec())
            .length()
    }

    /// Whether `surface` keeps out of the band by more than `tol`: a cylinder parallel to
    /// the axis or a sphere, whose distances from the axis run over `d - r ..= d + r` (`d`
    /// its axis's or centre's distance, `r` its radius), wholly inside `lo` or outside `hi`.
    /// Any other surface is not cleared.
    fn misses(&self, surface: &Surface, tol: f64) -> bool {
        let (d, r) = match surface {
            Surface::Cylinder(c) if parallel(c.frame(), &self.axis) => {
                (self.rho(c.frame().origin()), c.radius().mm())
            }
            Surface::Sphere(s) => (self.rho(s.frame().origin()), s.radius().mm()),
            _ => return false,
        };
        d.is_finite() && (d + r < self.lo - tol || d - r > self.hi + tol)
    }

    /// Whether `face` keeps out of the band by more than `tol`: its surface does
    /// ([`Self::misses`]), or it is a NURBS or procedural face lying wholly inside `lo`
    /// ([`Self::net_inside`] over its uv box): a bore whose wall is a NURBS cylinder, as the
    /// #24675 frustum drilled by a NURBS-sided hole has.
    fn clears(&self, face: scx_brep::Face<'_>, tol: f64) -> bool {
        let s = face.surface();
        self.misses(s, tol)
            || face
                .uv_box()
                .is_some_and(|over| self.net_inside(s, over, tol))
    }

    /// Whether NURBS or procedural `surface` over `over` lies wholly inside `lo` by more than
    /// `tol`, read on its exact NURBS image there: with every weight positive the surface lies
    /// in its control points' convex hull, and the distance from the axis is convex, so its
    /// greatest value over the hull is at a control point. One pass over the control points,
    /// no search; any other surface is not read here (`false`).
    fn net_inside(&self, surface: &Surface, over: Extent2d, tol: f64) -> bool {
        let over = match surface {
            Surface::Nurbs(n) => over.intersect(n.domain()),
            Surface::Procedural(_) => Some(crate::blend::one_turn(surface, over)),
            _ => None,
        };
        let Some(image) = over.and_then(|over| surface.to_nurbs(&over).ok()) else {
            return false;
        };
        let positive = |w: &f64| w.partial_cmp(&0.0) == Some(std::cmp::Ordering::Greater);
        if image
            .weights()
            .is_some_and(|w| !w.points().iter().all(positive))
        {
            return false;
        }
        let mut far = 0.0_f64;
        for &[x, y, z] in image.points().points() {
            let r = self.rho(Point3::new(x, y, z));
            if !r.is_finite() {
                return false;
            }
            far = far.max(r);
        }
        far < self.lo - tol
    }
}

/// Whether `g`'s z axis runs along `f`'s, either way, exactly.
fn parallel(f: &Frame, g: &Frame) -> bool {
    let (d, e) = (f.z(), g.z());
    (d.x == e.x && d.y == e.y && d.z == e.z) || (d.x == -e.x && d.y == -e.y && d.z == -e.z)
}

/// The band about a ring's axis its heal keeps to (PF1841), where the ring is coaxial: the
/// new closed edge `curve` a circle, each deleted face (`faces`) a torus, cylinder or cone
/// on its axis, and each neighbour (`sides`) a plane across the axis or a cylinder or cone
/// on it. Then what the heal adds is a solid of revolution whose meridian section is bounded
/// by the deleted faces' meridian arcs and by straight segments of the neighbours' meridians
/// from the rails (on the deleted faces) to the new edge, so its distance from the axis takes
/// its extremes on those: over the deleted faces' `v` ranges (their `uv_box`es, which hold
/// them) and at the circle's radius. The spokes' growth (a seam run on to the new edge) lies
/// on the neighbours between rail and new edge, on that boundary, so inside the band too.
/// `None` otherwise (a ring off its axis keeps to the box test, which is sound and may
/// refuse).
fn ring_band(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    sides: &[FaceId],
    curve: &Curve,
) -> Result<Option<Band>, LocalError> {
    let Curve::Circle(c) = curve else {
        return Ok(None);
    };
    let axis = *c.frame();
    let on = |f: &Frame| on_axis(&axis, f).is_some();
    // How far along the axis the heal runs: between the deleted faces (their boxes) and the
    // new edge's plane.
    let along = |p: Point3| (p - axis.origin()).dot(axis.z().as_vec());
    let (mut z0, mut z1) = (0.0_f64, 0.0_f64);
    for &g in faces {
        let face = work.body.face(g).ok_or_else(|| absent(g.into()))?;
        let Some(b) = face.bounding_box() else {
            return Ok(None);
        };
        for p in box_corners(&b) {
            (z0, z1) = (z0.min(along(p)), z1.max(along(p)));
        }
    }
    for &f in sides {
        let ok = match work.surface_of(f)? {
            Surface::Plane(p) => parallel(p.frame(), &axis),
            Surface::Cylinder(s) => on(s.frame()),
            // A cone's meridian runs through its apex: its distance from the axis is linear
            // only on one side of it, so the apex must lie past the heal's reach along the
            // axis (a side drafted in so far that it closes below the top, the closure
            // running on through the apex to the other nappe).
            Surface::Cone(s) if on(s.frame()) => {
                let k = s.slope();
                k != 0.0 && {
                    let a = along(s.point(Point2::new(0.0, -s.radius().mm() / k)));
                    a.is_finite() && (a < z0 - work.tol || a > z1 + work.tol)
                }
            }
            _ => false,
        };
        if !ok {
            return Ok(None);
        }
    }
    let mut band = Band {
        axis,
        lo: c.radius().mm(),
        hi: c.radius().mm(),
    };
    for &g in faces {
        let face = work.body.face(g).ok_or_else(|| absent(g.into()))?;
        let Some(over) = face.uv_box() else {
            return Ok(None);
        };
        let (v0, v1) = (over.y_min(), over.y_max());
        // The meridian's turning points inside the range: a torus's tube is farthest from
        // the axis at its outer equator (`v` a whole turn) and nearest at its inner one
        // (half a turn); a cylinder or cone has none (its distance is linear in `v`).
        let mut at = vec![v0, v1];
        let s = face.surface();
        match s {
            Surface::Torus(t) if on(t.frame()) => {
                let mut k = (2.0 * v0).ceil();
                while k <= 2.0 * v1 && at.len() < 8 {
                    at.push(0.5 * k);
                    k += 1.0;
                }
                if k <= 2.0 * v1 {
                    return Ok(None);
                }
            }
            Surface::Cylinder(x) if on(x.frame()) => {}
            Surface::Cone(x) if on(x.frame()) => {}
            _ => return Ok(None),
        }
        let u = over.x_min();
        for v in at {
            let r = band.rho(s.point(Point2::new(u, v)));
            if !r.is_finite() {
                return Ok(None);
            }
            band.lo = band.lo.min(r);
            band.hi = band.hi.max(r);
        }
    }
    Ok(Some(band))
}

/// A planar cap (the pin's `planar_cap_rebuild`, `blend/feature_executive.rs`): each cycle
/// lies in a plane, shown on its edges' control hulls within the intersection tolerance
/// ([`scx_curve::plane_of`], the pin's own planarity proof), else
/// [`DeleteRefusal::LoopNotPlanar`].
///
/// A cycle that is a whole loop of a plane neighbour lies in that neighbour's plane (its
/// edges are the neighbour's): [`close`] drops it, as it drops any such loop (an outer loop
/// is refused there). The pin makes that cap a face of its own beside the neighbour (one
/// plane in two faces); scx's loop drop gives the neighbour the capped ground.
///
/// Any other cycle is capped by a new plane face on its gap edges, as the pin's
/// (`CreatePlanarFaceWith3DCurves`): the edges stay, each used the way the deleted face
/// used it, and the cap takes the deleted face's shells, the way out in front. The plane's
/// normal is set to the way out once the loop's pcurves show its sense ([`apply`]).
fn capped(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Reach, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut own = Vec::new();
    let mut caps = Vec::new();
    let mut cover: Option<Extent3d> = None;
    for c in cycles {
        let mut pieces = Vec::with_capacity(c.len());
        let mut uses = Vec::with_capacity(c.len());
        for b in c {
            let u = bound_use(body, b)?;
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            if let EdgeShape::Curve {
                curve, interval, ..
            } = &edge.geometry().shape
            {
                pieces.push((curve, *interval));
            }
            // The bound reads the neighbour's use the way out; the cap's runs the other way.
            uses.push((u.edge, u.sense.reversed()));
        }
        let plane = match scx_curve::plane_of::plane_of(&pieces, work.tol) {
            Ok(Some(p)) => p,
            Ok(None) => {
                return Err(DeleteRefusal::LoopNotPlanar {
                    faces: faces.to_vec(),
                }
                .into());
            }
            Err(PlaneError::NoHull { .. } | PlaneError::Overflow) => {
                return Err(DeleteUnsupported::PlanarCap {
                    faces: faces.to_vec(),
                }
                .into());
            }
            Err(_) => return Err(LocalDefect::Boundary.into()),
        };
        let first = *nth(c, 0)?;
        let face = body
            .face(first.face)
            .ok_or_else(|| absent(first.face.into()))?;
        let whole = face
            .record()
            .loops
            .get(first.lp)
            .is_some_and(|l| l.uses.len() == c.len())
            && c.iter().all(|x| x.face == first.face && x.lp == first.lp);
        if whole && matches!(face.surface(), Surface::Plane(_)) {
            own.push(c.clone());
            continue;
        }
        uses.reverse();
        for (curve, interval) in &pieces {
            let b = work.held.curve(curve, interval.min(), interval.max())?;
            cover = Some(cover.map_or(b, |x| x.union(b)));
        }
        let of = gap_face(body, &gone, first)?;
        let sides = body
            .face(of)
            .ok_or_else(|| absent(of.into()))?
            .record()
            .sides;
        let sides = if out_reversed(body, of)? {
            [sides[1], sides[0]]
        } else {
            sides
        };
        let normal = plane.normal.as_vec();
        let [_, across, _] = normal
            .make_unit_ortho_vectors(None)
            .map_err(|_| LocalDefect::Boundary)?;
        let frame =
            Frame::new(plane.origin, normal, across.as_vec()).ok_or(LocalDefect::Boundary)?;
        caps.push(Cap {
            on: CapOn::Plane(frame),
            sides,
            uses,
            of,
        });
    }
    let Some(mut cover) = cover else {
        return close(work, faces, cycles, given, plan, cx);
    };
    if !own.is_empty() {
        for p in close(work, faces, &own, given, plan, cx)?.parts {
            cover = cover.union(p);
        }
    }
    plan.caps.extend(caps);
    Ok(Reach::whole(cover))
}

/// The caps of `cycles`, each on its deleted face's own surface: the pin's per-loop
/// `FromOtherBrep` patch (`build_patch` to `ext_surface_rebuild` over the feature B-rep's loop
/// edges) where the loop is an inner loop of one feature face, which it copies with that loop
/// flipped to its outer loop and the others dropped (PF2133). The face's region with the hole
/// filled is where the face and the patch lie, so the face's box holds what the cap adds.
///
/// A cycle over several deleted faces, or on one face's outer loop, takes the pin's extended
/// branch: each deleted face along it extended less itself, the rings cut by each other and
/// trimmed by the gap, the pieces kept faces of their own ([`extended::feature_patch`],
/// PF2134 step 2).
///
/// # Errors
///
/// [`DeleteRefusal::GapDoesNotClose`] ([`NoClosure::NotEnclosed`]) for a cycle along one
/// deleted face round its whole turn whose extension keeps an open piece, as the pin
/// (PF2133: a bore's rim). [`DeleteUnsupported::LoopRebuild`] for a cycle neither route takes: on one deleted face,
/// not the whole of one of its inner loops, or whose loop reversed bounds no region of the
/// face's surface; over rings [`extended::feature_patch`] does not take. It names the loop's
/// edge `loops` gives, or else the cycle's first. The extended branch's refusals as
/// [`extended::feature_patch`]'s.
fn own_capped(
    work: &mut Work<'_, '_>,
    (faces, gone): (&[FaceId], &BTreeSet<FaceId>),
    cycles: &[Vec<Bound>],
    loops: &[(EdgeId, Rebuild)],
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    // Both rims of one torus face round its whole turn: one band over the rest of the tube.
    if let [c0, c1] = cycles
        && let (Some(a), Some(b)) = (along_gone(body, gone, c0)?, along_gone(body, gone, c1)?)
        && let Some(reach) = extended::own_band(work, [&a, &b], plan, cx)?
    {
        return Ok(reach);
    }
    let mut cover: Option<Extent3d> = None;
    for c in cycles {
        let edges = c
            .iter()
            .map(|b| bound_use(body, b).map(|u| u.edge))
            .collect::<Result<BTreeSet<EdgeId>, _>>()?;
        let first = *nth(c, 0)?;
        let edge = loops
            .iter()
            .map(|l| l.0)
            .find(|e| edges.contains(e))
            .map_or_else(|| bound_use(body, &first).map(|u| u.edge), Ok)?;
        let owed = || LocalError::from(DeleteUnsupported::LoopRebuild { edge });
        let of = gap_face(body, gone, first)?;
        let face = body.face(of).ok_or_else(|| absent(of.into()))?;
        let rec = face.record();
        let Some(lp) = rec.loops.iter().skip(1).find(|l| {
            l.uses.len() == edges.len() && l.uses.iter().all(|u| edges.contains(&u.edge))
        }) else {
            // Over several deleted faces, or on a face's outer loop: the pin's extended branch
            // (PF2134 step 2).
            let along = along_gone(body, gone, c)?.ok_or_else(owed)?;
            // One deleted face round a cylinder's or NURBS surface's whole turn, its loop
            // crossing the seam (a bore's wall, the cycle one of its rims): the pin's patch is
            // that face extended along its open direction less itself, and the band beyond the
            // rim ends in a rim off the loop, an open piece (`open_piece_limit`, `NotEnclosed`).
            // Decided up front, as for a lone neighbour ([`extended::lone_turn`]).
            if extended::lone_turn(body, &along, cx)? {
                return Err(DeleteRefusal::GapDoesNotClose {
                    faces: faces.to_vec(),
                    why: NoClosure::NotEnclosed,
                }
                .into());
            }
            // A sphere's or cone's face round its whole turn, the cycle one of its rims: the
            // band beyond it runs to the pole or apex and closes there.
            if let Some(b) = extended::own_pole(work, &along, plan, cx)? {
                cover = Some(cover.map_or(b, |x| x.union(b)));
                continue;
            }
            let b =
                extended::feature_patch(work, faces, &along, edge, plan, cx)?.ok_or_else(owed)?;
            cover = Some(cover.map_or(b, |x| x.union(b)));
            continue;
        };
        let uses: Vec<EdgeUse> = lp
            .uses
            .iter()
            .rev()
            .map(|u| {
                let mut u = u.clone();
                u.sense = u.sense.reversed();
                u
            })
            .collect();
        // The material left lies across the face's surface from the feature's: the sides
        // swap.
        let sides = [rec.sides[1], rec.sides[0]];
        let made = FaceRecord::new(
            rec.surface.clone(),
            sides,
            vec![LoopRecord::new(uses.clone())],
        );
        if made.is_bounded_region() != Some(true) {
            return Err(owed());
        }
        let b = gap_box(body, work.held, of)?;
        cover = Some(cover.map_or(b, |x| x.union(b)));
        plan.caps.push(Cap {
            sides,
            uses: uses.iter().map(|u| (u.edge, u.sense)).collect(),
            on: CapOn::Own(rec.surface.clone(), uses),
            of,
        });
    }
    cover.ok_or_else(|| LocalDefect::Boundary.into())
}

/// Cycle `c` read along its deleted faces: each bound the deleted face's use of the same edge,
/// read its way out, in the order the deleted faces run them (against the neighbours'), so the
/// rings of [`extended::feature_patch`] are theirs. `None` where a deleted face uses one of the
/// edges twice (a seam).
fn along_gone(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    c: &[Bound],
) -> Result<Option<Vec<Bound>>, LocalError> {
    let mut out = Vec::with_capacity(c.len());
    for b in c.iter().rev() {
        let e = bound_use(body, b)?.edge;
        let g = gap_face(body, gone, *b)?;
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        let mut at = None;
        for (lp, l) in face.record().loops.iter().enumerate() {
            for (pos, u) in l.uses.iter().enumerate() {
                if u.edge == e {
                    if at.is_some() {
                        return Ok(None);
                    }
                    at = Some((lp, pos, u.sense));
                }
            }
        }
        let (lp, pos, sense) = at.ok_or(LocalDefect::Boundary)?;
        let sense = if out_reversed(body, g)? {
            sense.reversed()
        } else {
            sense
        };
        let geom = body.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
        out.push(Bound {
            face: g,
            lp,
            pos,
            sense,
            from: geom.start(sense),
            to: geom.end(sense),
        });
    }
    let n = out.len();
    for (i, b) in out.iter().enumerate() {
        if nth(&out, (i + 1) % n)?.from != b.to {
            return Err(LocalDefect::Boundary.into());
        }
    }
    Ok(Some(out))
}

/// Whether `e` is a gap refused because two of its neighbours do not meet.
fn no_meet(e: &LocalError) -> bool {
    matches!(
        e,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why: NoClosure::NoMeet,
            ..
        }))
    )
}

/// Whether one of a piece's gap cycles is proved to close on no patch of its neighbours
/// (the pin's `open_piece_limit` cause `NotEnclosed`): for one cycle, its neighbours all
/// hold one direction and the deleted planes face one strict side of it
/// ([`prism::never_encloses`]), or its plane neighbours hold one direction the cycle winds
/// round ([`prism::walls_never_enclose`]), or a section across it parts its crossings
/// ([`sections::never_encloses`], within the pin's extension distance, judged with the
/// delete's tolerance `tol`); for several, a cycle that is one loop of a deleted plane
/// so held ([`prism::cycle_never_encloses`]) or the whole outer loop of one plane
/// neighbour ([`prism::lone_plane`]). Asked only once the closures refused the gap
/// `NoMeet` (PF1228 slice 2, PF1566): the proof names the pin's cause, it builds nothing.
fn never_closes(
    body: &Brep,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    tol: f64,
) -> Result<bool, LocalError> {
    if let [c] = cycles {
        let neighbours: BTreeSet<FaceId> = c.iter().map(|b| b.face).collect();
        return Ok(prism::never_encloses(body, faces, &neighbours)?
            || prism::walls_never_enclose(body, c, tol)?
            || sections::never_encloses(body, c, extended::extension(body, c)?, tol)?);
    }
    for c in cycles {
        if prism::cycle_never_encloses(body, faces, c)? || prism::lone_plane(body, c)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Plans the closure of one piece into `plan`; returns what it adds.
fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    (reach, strict): (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Reach, LocalError> {
    let body = work.body;
    let whole = |c: &[Bound]| -> bool {
        let Some(b) = c.first() else { return false };
        let len = body
            .face(b.face)
            .and_then(|f| f.record().loops.get(b.lp).map(|l| l.uses.len()));
        c.iter().all(|x| x.face == b.face && x.lp == b.lp) && len == Some(c.len())
    };
    if cycles.iter().all(|c| whole(c)) {
        let mut patch: Option<Extent3d> = None;
        for (i, c) in cycles.iter().enumerate() {
            let b = *nth(c, 0)?;
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            match alone.is_bounded_region() {
                Some(false) => {}
                Some(true) => {
                    // Every cycle an outer loop (each a plane's, [`rebuild`]): new loops for all.
                    if i == 0
                        && let Some(cover) = rebuild::close(work, faces, cycles, plan)?
                    {
                        return Ok(Reach::whole(cover));
                    }
                    // The whole outer loop of one plane: the pin's patch for it is that plane
                    // grown less the face, open off the loop (PF1566,
                    // `single_face_cyl_on_box_w_fillet_3`: a boss's top disc).
                    let why = if prism::lone_plane(body, c)? {
                        NoClosure::NotEnclosed
                    } else {
                        NoClosure::OuterBoundary
                    };
                    return Err(DeleteRefusal::GapDoesNotClose {
                        faces: faces.to_vec(),
                        why,
                    }
                    .into());
                }
                None => return Err(DeleteUnsupported::LoopSense { face: b.face }.into()),
            }
            if !plan.drops.entry(b.face).or_default().insert(b.lp) {
                return Err(DeleteUnsupported::Interacting {
                    face: *nth(faces, 0)?,
                }
                .into());
            }
            let cover = loop_cover(body, work.held, &rec.surface, lp)?;
            patch = Some(patch.map_or(cover, |p| p.union(cover)));
        }
        return patch
            .map(Reach::whole)
            .ok_or_else(|| LocalDefect::Boundary.into());
    }
    if let [c0, c1] = cycles
        && let ([b0], [b1]) = (&c0[..], &c1[..])
        && b0.face != b1.face
    {
        let measure = ring_reach(work, faces, [*b0, *b1], reach)?;
        return ring(
            work,
            faces,
            ([*b0, *b1], [&[], &[]]),
            measure,
            (plan, cx.settings.proofs),
        );
    }
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut rails = [None, None];
    if let [c0, c1] = cycles {
        if let Some(chain) = chain_of(body, &gone, [c0, c1])? {
            let measure = ring_reach(
                work,
                faces,
                [*nth(&chain.rails[0], 0)?, *nth(&chain.rails[1], 0)?],
                reach,
            )?;
            return ring_chain(work, faces, &chain, measure, plan);
        }
        // A ring whose rails are cut by vertices nothing else meets (#22985: a slanted rim's
        // round, its seam apart from the cylinder's): each rail closes as one edge.
        rails = [rail_of(body, &gone, c0)?, rail_of(body, &gone, c1)?];
        if let [Some((b0, r0)), Some((b1, r1))] = &rails
            && b0.face != b1.face
        {
            let measure = ring_reach(work, faces, [*b0, *b1], reach)?;
            return ring(
                work,
                faces,
                ([*b0, *b1], [r0, r1]),
                measure,
                (plan, cx.settings.proofs),
            );
        }
    }
    if let Some(r) = mouths::ring(work, faces, cycles, &rails, reach, plan)? {
        return Ok(r);
    }
    // Neighbours joined round a cycle by kept edges, every round between two of them ([`rebuild`]).
    if cycles.len() > 1
        && let Some(cover) = rebuild::close(work, faces, cycles, plan)?
    {
        return Ok(Reach::whole(cover));
    }
    let [c] = cycles else {
        let mixed = DeleteUnsupported::MixedLoops {
            faces: faces.to_vec(),
        };
        return match banded(work, faces, cycles, reach, plan, mixed.into()) {
            // No band closes the cycles together: the pin builds a patch per loop, and a loop
            // whose neighbours never enclose it refuses the delete (PF1228).
            Err(
                e @ LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::MixedLoops {
                    ..
                })),
            ) => {
                for c in cycles {
                    if prism::cycle_never_encloses(work.body, faces, c)?
                        || prism::lone_plane(work.body, c)?
                    {
                        return Err(DeleteRefusal::GapDoesNotClose {
                            faces: faces.to_vec(),
                            why: NoClosure::NotEnclosed,
                        }
                        .into());
                    }
                }
                Err(e)
            }
            r => r,
        };
    };
    if let Some(patch) = round_ends(work, faces, c, reach, plan)? {
        return Ok(Reach::whole(patch));
    }
    // The cap rim's face grows over a footprint inside its own outer loop: the pin extends no
    // surface there, so it checks no reach (any reach is enough).
    if let Some(patch) = cap_rim(work, faces, c, plan)? {
        return Ok(Reach::whole(patch));
    }
    // A NURBS or procedural face met twice round four runs: decided on shape, the pin's
    // extended-surface rebuild (`remove_extending_neighbours` adds its feature as
    // `RebuildBrepType::ExtendSurface`, [`extended`]); no collapse is tried first.
    if let Some(face) = curved_wrap(work.body, c) {
        return match extended::close(work, faces, c, plan, cx)? {
            Some(reach) => Ok(reach),
            None => Err(DeleteUnsupported::RepeatedNeighbour { face }.into()),
        };
    }
    match collapse(work, faces, c, (reach, strict), plan) {
        Err(LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::NeighbourCount {
            faces: f,
            count,
        }))) if count >= 5 || count == 1 => {
            // A cycle no exact closure takes, its count read from the topology alone: where
            // the neighbours are a prism round it, nothing closes it (PF1245).
            let neighbours: BTreeSet<FaceId> = c.iter().map(|b| b.face).collect();
            if prism::never_encloses(work.body, faces, &neighbours)? {
                return Err(DeleteRefusal::GapDoesNotClose {
                    faces: faces.to_vec(),
                    why: NoClosure::NotEnclosed,
                }
                .into());
            }
            // A cap that is not a plane on its cylinder's own circle: the cylinder runs on past
            // it all the same.
            if count == 1 && unbounded(work.body, c)? {
                return Err(DeleteRefusal::GapDoesNotClose {
                    faces: faces.to_vec(),
                    why: NoClosure::Unbounded,
                }
                .into());
            }
            let e = DeleteUnsupported::NeighbourCount { faces: f, count };
            if count == 1 {
                // One neighbour round a sphere's whole turn (a ball's flat), or a cone's
                // narrowing toward the gap: the pin's extended-surface rebuild runs it on to its
                // pole or apex ([`extended::pole`]).
                if let Some(reach) = extended::pole(work, c, plan, cx)? {
                    return Ok(reach);
                }
                // One neighbour round a NURBS surface's, a cylinder's or a ring torus's whole
                // turn, its extension with no pole: the pin's one sheet keeps an open piece
                // (PF1228).
                if extended::lone_turn(work.body, c, cx)? || extended::lone_torus(work.body, c)? {
                    return Err(DeleteRefusal::GapDoesNotClose {
                        faces: faces.to_vec(),
                        why: NoClosure::NotEnclosed,
                    }
                    .into());
                }
                return Err(e.into());
            }
            // Where no band closes it, five or more neighbours round one cycle, each along one
            // run of it: the pin's extended-surface rebuild (`ext_surface_rebuild`,
            // [`extended`]), decided from the topology and the surfaces' kinds alone. A band
            // is the exact closure, so it is asked first.
            match banded(work, faces, cycles, reach, plan, e.into()) {
                Err(LocalError::Unsupported(LocalCause::Delete(
                    DeleteUnsupported::NeighbourCount { faces: f, count },
                ))) => match extended::close(work, faces, c, plan, cx)? {
                    Some(reach) => Ok(reach),
                    None => Err(DeleteUnsupported::NeighbourCount { faces: f, count }.into()),
                },
                r => r,
            }
        }
        // Two neighbours round one cycle that no lens closes (each along a run of several
        // gap edges): the pin's extended-surface rebuild, decided from the topology and
        // kinds as for five or more.
        Err(LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::NeighbourCount {
            faces: f,
            count: 2,
        }))) => match extended::close(work, faces, c, plan, cx)? {
            Some(reach) => Ok(reach),
            None => Err(DeleteUnsupported::NeighbourCount { faces: f, count: 2 }.into()),
        },
        // A collapse whose new edge's surfaces meet tangent (each pair parallel or touching)
        // has no exact closure: the pin's extended-surface rebuild, as above
        // (extended_surface_8_LShape_II: a slot's two floors parallel, its walls tangent).
        Err(LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::TangentMeet {
            edge,
        }))) => match extended::close(work, faces, c, plan, cx)? {
            Some(reach) => Ok(reach),
            None => Err(DeleteUnsupported::TangentMeet { edge }.into()),
        },
        r => r.map(Reach::whole),
    }
}

/// The face met on both opposite runs of a four-run cycle with three neighbours (a keyway
/// through a shaft's whole length, the side on both its runs), where that face is NURBS or
/// procedural: `collapse` fuses such a face with itself only on an analytic surface (its
/// spokes run straight to the next junction), so the cycle goes to the pin's extended-surface
/// rebuild from the start. `None` for any other cycle.
fn curved_wrap(body: &Brep, c: &[Bound]) -> Option<FaceId> {
    let runs = runs_of(c)?;
    let [a, b, x, y] = &runs[..] else { return None };
    if [a, b, x, y]
        .iter()
        .map(|r| r.face)
        .collect::<BTreeSet<_>>()
        .len()
        != 3
    {
        return None;
    }
    let f = if a.face == x.face {
        a.face
    } else if b.face == y.face {
        b.face
    } else {
        return None;
    };
    body.face(f)
        .is_some_and(|g| matches!(g.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
        .then_some(f)
}

/// A cap whose rim is a closed run of one loop of one face, not the whole loop (the pin's
/// #23121, `remove_cap_rims`: a boss on a face whose footprint touches the face's rim at a
/// vertex): the run is taken out of the loop, which closes through that vertex, and the face
/// runs on across the footprint as it does over a dropped inner loop. The face is a plane and
/// the run, read as a loop of its own, bounds a hole of it, as a dropped loop must. `None`
/// when the cycle is not such a run (the other closures then try it).
fn cap_rim(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let Some(b) = c.first() else { return Ok(None) };
    if c.iter().any(|x| x.face != b.face || x.lp != b.lp) {
        return Ok(None);
    }
    let rec = body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?
        .record();
    if !matches!(rec.surface, Surface::Plane(_)) {
        return Ok(None);
    }
    let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
    let n = lp.uses.len();
    let out: BTreeSet<usize> = c.iter().map(|x| x.pos).collect();
    if out.len() != c.len() || out.len() >= n {
        return Ok(None);
    }
    // One run round the loop: exactly one kept use is followed by a taken one.
    let starts = (0..n)
        .filter(|&i| !out.contains(&i) && out.contains(&((i + 1) % n)))
        .count();
    if starts != 1 {
        return Ok(None);
    }
    let run: Vec<EdgeUse> = (0..n)
        .filter(|i| out.contains(i))
        .filter_map(|i| lp.uses.get(i).cloned())
        .collect();
    let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![LoopRecord::new(run)]);
    if alone.is_bounded_region() != Some(false) {
        return Ok(None);
    }
    let cover = loop_cover(
        work.body,
        work.held,
        &rec.surface,
        alone.loops.first().ok_or(LocalDefect::Boundary)?,
    )?;
    let edit = plan.edits.entry((b.face, b.lp)).or_default();
    if !edit.out.is_disjoint(&out) || !edit.new.is_empty() {
        return Err(DeleteUnsupported::Interacting {
            face: *nth(faces, 0)?,
        }
        .into());
    }
    edit.out.extend(out);
    plan.touched.insert(b.face);
    // The faces through the vertex the run closes at touch the footprint there alone: the
    // footprint is the cap's base, under its material, so no face of the body crosses it.
    let ran: BTreeSet<VertexId> = c.iter().flat_map(|x| [x.from, x.to]).collect();
    let mut junction: BTreeSet<VertexId> = BTreeSet::new();
    for (i, u) in lp.uses.iter().enumerate() {
        if edit_out_has(plan, b.face, b.lp, i) {
            continue;
        }
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        for v in [e.start().id(), e.end().id()] {
            if ran.contains(&v) {
                junction.insert(v);
            }
        }
    }
    for f in body.faces() {
        let at = |u: scx_brep::Use<'_>| {
            let e = u.edge();
            junction.contains(&e.start().id()) || junction.contains(&e.end().id())
        };
        if f.id() != b.face && !faces.contains(&f.id()) && f.uses().any(at) {
            plan.ridges.insert(f.id());
        }
    }
    Ok(Some(cover))
}

/// Whether the plan takes use `pos` out of loop `lp` of `face`.
fn edit_out_has(plan: &Plan, face: FaceId, lp: usize, pos: usize) -> bool {
    plan.edits
        .get(&(face, lp))
        .is_some_and(|e| e.out.contains(&pos))
}

/// A ring's supports, each with its rim's vertex, against the reach given (`PT39`), as the
/// pin's annular closure checks coaxial cylinders and cones: `None` where that decides it,
/// else the reach for the ring's closure to measure its supports' growth against
/// ([`ring_grown`]).
fn ring_reach<'r>(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    b: [Bound; 2],
    reach: &'r BTreeMap<FaceId, Length>,
) -> Result<Option<&'r BTreeMap<FaceId, Length>>, LocalError> {
    if !b.iter().any(|x| reach.contains_key(&x.face)) {
        return Ok(None);
    }
    let shared = one_surface(work, b[0].face, b[1].face)?;
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(work.body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let annular = crate::reach::ring(
        [
            (b[0].face, work.surface_of(b[0].face)?, point(b[0].from)?),
            (b[1].face, work.surface_of(b[1].face)?, point(b[1].from)?),
        ],
        shared,
        faces,
        reach,
        work.tol,
    )?;
    Ok((!annular).then_some(reach))
}

/// A ring's supports' growth against `reach` (`PT39`; the pin extends each by it,
/// `ext_surface_rebuild`): each support from its rails to the new closed `curve` over
/// `ivl`, and over the added parts of the spokes it holds ([`grown_reach`]).
fn ring_grown(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    rails: [&[Bound]; 2],
    (curve, ivl): (&Curve, Extent1d),
    extended: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    reach: &BTreeMap<FaceId, Length>,
) -> Result<(), LocalError> {
    let body = work.body;
    let mut each = Vec::with_capacity(2);
    for r in rails {
        let face = nth(r, 0)?.face;
        let mut pieces = vec![(curve.clone(), ivl.min(), ivl.max())];
        for (e, (c, i)) in extended {
            if !work.fins(*e)?.contains(&face) {
                continue;
            }
            let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
            let EdgeShape::Curve { interval: old, .. } = edge.shape() else {
                return Err(absent((*e).into()));
            };
            for (lo, hi, _) in growth(work, c, *i, *old)? {
                pieces.push((c.clone(), lo, hi));
            }
        }
        each.push((face, face_curves(body, face)?, pieces));
    }
    grown_reach(work, faces, &each, reach)
}

/// A band's closure (LO14) where `band` finds one, else `old`: the cause the gap had before.
/// A refusal on the way (a meet that runs backwards) keeps `old`, since the band is only one
/// way such a gap might close; a band found but grown beyond the reach is that refusal.
fn banded(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
    old: LocalError,
) -> Result<Reach, LocalError> {
    match band(work, faces, cycles, reach, plan) {
        Ok(Some(parts)) => Ok(Reach {
            parts,
            split: true,
            fine: false,
            core: None,
            pieces: Vec::new(),
            band: None,
        }),
        Err(
            e @ LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
                ..
            })),
        ) => Err(e),
        Ok(None) | Err(LocalError::Refused(_)) => Err(old),
        Err(e) => Err(e),
    }
}

/// Plans a ring's closure (research 78 LO6): two cycles of one closed edge each, on two
/// neighbours, close to one closed edge where the neighbours meet. Each cycle's vertex moves
/// to the new edge, carrying at most one spoke with it, and merges with the other's. Where
/// `reach` is given, the supports' growth is measured against it ([`ring_grown`]).
fn ring(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    (b, rest): ([Bound; 2], [&[Bound]; 2]),
    reach: Option<&BTreeMap<FaceId, Length>>,
    (plan, proofs): (&mut Plan, Proofs),
) -> Result<Reach, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let mut rails = Vec::with_capacity(2);
    for x in b {
        let s = body
            .face(x.face)
            .ok_or_else(|| absent(x.face.into()))?
            .surface();
        // A NURBS side is continued past its domain, as the pin's ring removal grows its
        // tangent faces ("Continued neighbours"); a procedural one is refused.
        if matches!(s, Surface::Nurbs(_)) {
            continue_nurbs(work, x.face)?;
        } else if !is_analytic(s) {
            return Err(DeleteUnsupported::Surface { face: x.face }.into());
        }
        rails.push(bound_use(body, &x)?);
    }
    // The spokes: edges off the gap at either cycle's vertex, at most one each.
    let mut spokes: Vec<(EdgeId, Curve, VertexId, usize)> = Vec::new();
    for (i, x) in b.iter().enumerate() {
        let vx = body.vertex(x.from).ok_or_else(|| absent(x.from.into()))?;
        let off: Vec<EdgeId> = vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect();
        match off[..] {
            [] => {}
            [s] => {
                let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
                let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                    return Err(DeleteUnsupported::Junction { vertex: x.from }.into());
                };
                let curve = &spoke_curve(work, s, curve, *interval)?;
                if spokes.iter().any(|q| q.0 == s) || !shared_ok(body, plan, s, x.from)? {
                    return Err(DeleteUnsupported::Junction { vertex: x.from }.into());
                }
                spokes.push((s, curve.clone(), x.from, i));
            }
            _ => return Err(DeleteUnsupported::Junction { vertex: x.from }.into()),
        }
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let gap = nth(&rails, 0)?.edge;
    // The decision site MarchCert's fork (rows PF3302, PF3762, PF1146): the section is traced
    // through the march's fork, as the face replacement traces its own. Under
    // `Proofs::Sample` its spans are taken by the pin's span test and the new edge records
    // what was taken (`Basis::Decided` owing `Owed::MarchCert`); under Prove and Defer the
    // fork proves them, as before, and nothing is taken.
    let outer = work.sampled.replace(Sampled::marching(proofs));
    let section = work.section(gap, b[0].face, b[1].face, &corners);
    let (taken, unbuilt) =
        std::mem::replace(&mut work.sampled, outer).map_or_default(Sampled::into_taken);
    plan.unbuilt.extend(unbuilt);
    // The new edge's record: what every branch taken so read, joined (over-marking is safe).
    let record = taken
        .iter()
        .map(|(_, t)| *t)
        .reduce(Taken::join)
        .map(Taken::record);
    let pieces = match section? {
        NewCurve::Pieces(pieces, _) => pieces,
        NewCurve::Coincident if rest.iter().all(|r| r.is_empty()) => {
            return ring_fuse(work, faces, b, &rails, &spokes, plan)?.ok_or_else(refuse);
        }
        _ => return Err(refuse()),
    };
    let old = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let (p0, p1) = (old(b[0].from)?, old(b[1].from)?);
    let mid = Point3::new(
        0.5 * (p0.x + p1.x),
        0.5 * (p0.y + p1.y),
        0.5 * (p0.z + p1.z),
    );
    if pieces.iter().any(|pc| pc.contact == Contact::Tangent) {
        return Err(DeleteUnsupported::TangentMeet { edge: gap }.into());
    }
    // The closed meet: a closed form's periodic piece nearest the rails, else (a NURBS side,
    // or an analytic pair with no closed form) the traced pieces joined into the closed curve
    // (as a mouth's, [`mouths::closed_from`]) from the foot of the first cycle's vertex on
    // the nearest piece.
    let traced = closed_near(&pieces, mid)?.is_none();
    let first = if traced {
        let mut near: Option<(f64, Point3)> = None;
        for pc in &pieces {
            let inv = work.foot_on(&pc.curve, p0)?;
            let f = inv.foot();
            if near.is_none_or(|(d, _)| f.distance < d) {
                near = Some((f.distance, pc.curve.point(f.at)));
            }
        }
        let (_, q) = near.ok_or_else(refuse)?;
        mouths::closed_from(work, &pieces, q)?.ok_or_else(refuse)?
    } else {
        closed_near(&pieces, mid)?.ok_or_else(refuse)?.curve.clone()
    };
    // The new vertex: where a spoke reaches the other neighbour, else the foot of the first
    // cycle's vertex on the new edge.
    let p = match spokes.first() {
        Some((_, c, v, i)) => {
            let far = work.surface_of(nth(&b, 1 - i)?.face)?.clone();
            let Some(p) = work.hit(c, &far, old(*v)?, &corners)? else {
                return Err(refuse());
            };
            p
        }
        None => first.point(work.foot_on(&first, p0)?.foot().at),
    };
    if work.foot_on(&first, p)?.foot().distance > work.tol {
        return Err(refuse());
    }
    // A second spoke at another turn of the new edge (a countersink's cone turned against its
    // well, whose seams meet the ring at other angles, #25602): each cycle's vertex goes to
    // where its own spoke reaches the other neighbour, and the new edge is cut there into two
    // arcs, as the pin's `band_pairs` splits each side at the angles of the other's vertices.
    let second = match spokes.get(1) {
        Some((_, c, v, i)) if !traced => {
            let far = work.surface_of(nth(&b, 1 - i)?.face)?.clone();
            let Some(q) = work.hit(c, &far, old(*v)?, &corners)? else {
                return Err(refuse());
            };
            if work.foot_on(&first, q)?.foot().distance > work.tol {
                return Err(refuse());
            }
            (q.distance(p) > work.tol).then_some(q)
        }
        _ => None,
    };
    let keep = b[0].from.min(b[1].from);
    let moved: BTreeMap<VertexId, Point3> = match second {
        // Two spokes, one at each cycle's vertex, pushed in the cycles' order.
        Some(q) => [(b[0].from, p), (b[1].from, q)].into_iter().collect(),
        None => b.iter().map(|x| (x.from, p)).collect(),
    };
    let pairs: Vec<(EdgeId, Curve)> = spokes.iter().map(|q| (q.0, q.1.clone())).collect();
    let prior = placed(plan);
    let Some(extended) = extend(work, &pairs, &moved, &prior)? else {
        return Err(refuse());
    };
    // The new closed edge from `p`, run the way the first cycle's rail ran: a periodic curve
    // over the turn from `p`, a traced one rejoined to start at `p`.
    let mut traced_pcurves = [None, None];
    let (curve, ivl) = if traced {
        let closed =
            mouths::closed_from_traced(work, &pieces, p, record.is_some())?.ok_or_else(refuse)?;
        let curve = closed.curve;
        let Curve::Nurbs(n) = &curve else {
            return Err(refuse());
        };
        let ivl = n.domain();
        // Each side's pcurve on the surface the section was traced on, for that face's
        // new uses where it stays on that surface ([`Plan::traced`]).
        for (k, pc) in closed.pcurves.into_iter().enumerate() {
            if let (Some(pc), Some(x)) = (pc, b.get(k)) {
                let on = work.surface_of(x.face)?.clone();
                if let Some(slot) = traced_pcurves.get_mut(k) {
                    *slot = Some((x.face, on, pc));
                }
            }
        }
        (curve, ivl)
    } else {
        let t0 = first.invert(p, None)?.foot().at;
        let period = first.domain().period().ok_or_else(refuse)?;
        (first, Extent1d::new(t0, t0 + period).ok_or_else(refuse)?)
    };
    let mut senses = Vec::with_capacity(2);
    for (k, u) in rails.iter().enumerate() {
        let from = *nth(&[p0, p1], k)?;
        let t = work.foot_on(&curve, from)?.foot().at;
        senses.push(rail_sense(body, u, t, &curve)?);
    }
    let [s0, s1] = senses[..] else {
        return Err(LocalDefect::Boundary.into());
    };
    // The new edge's two uses, read the way out (as the rails), run opposite ways (CO28: a
    // countersink's top plane and its bore, whose natural normals point out of and into the
    // material, take them alike in their loops); neighbours on other shells are refused.
    let sides = |x: &Bound| -> Result<[ShellId; 2], LocalError> {
        Ok(body
            .face(x.face)
            .ok_or_else(|| absent(x.face.into()))?
            .record()
            .sides)
    };
    let (f0, f1) = (sides(&b[0])?, sides(&b[1])?);
    if (f0 != f1 && f0 != [f1[1], f1[0]]) || s0 == s1 {
        return Err(refuse());
    }
    if let Some(reach) = reach {
        let mut rails: [Vec<Bound>; 2] = [vec![b[0]], vec![b[1]]];
        for (all, r) in rails.iter_mut().zip(rest) {
            all.extend_from_slice(r);
        }
        let [r0, r1] = &rails;
        ring_grown(work, faces, [r0, r1], (&curve, ivl), &extended, reach)?;
    }
    let mut grown = Vec::new();
    for (e, (c, i)) in extended {
        grown.extend(spoke_growth(body, work.held, e, &c, i)?);
        plan.spokes.insert(e, (c, i));
    }
    let sides: Vec<FaceId> = b
        .iter()
        .chain(rest.iter().copied().flatten())
        .map(|x| x.face)
        .collect();
    let added = ring_added(work, (faces, &sides), (&curve, ivl), grown)?;
    if let Some(q) = second {
        let tq = curve.invert(q, None)?.foot().at;
        let cut = [(b[0], rest[0], s0, p), (b[1], rest[1], s1, q)];
        let first = plan.edges.len();
        ring_split(plan, (&curve, ivl), tq, cut).ok_or_else(refuse)?;
        if let Some(r) = &record {
            for idx in first..plan.edges.len() {
                plan.records.insert(idx, Arc::clone(r));
            }
        }
        for x in b {
            plan.touched.insert(x.face);
            if let Some(w) = work.wide.get(&x.face) {
                plan.wide.insert(x.face, w.clone());
            }
        }
        return Ok(added);
    }
    for x in b.iter().chain(rest.iter().copied().flatten()) {
        if x.from != keep {
            plan.merges.insert(x.from, keep);
        }
    }
    plan.points.insert(keep, p);
    let idx = plan.edges.len();
    plan.edges.push((curve, ivl, [keep, keep]));
    if let Some(r) = &record {
        plan.records.insert(idx, Arc::clone(r));
    }
    for (face, on, pc) in traced_pcurves.into_iter().flatten() {
        plan.traced.push(Traced {
            face,
            edge: idx,
            on,
            pcurve: Arc::new(pc),
        });
    }
    for ((x, r), sense) in b.iter().zip(rest).zip([s0, s1]) {
        plan.touched.insert(x.face);
        if let Some(w) = work.wide.get(&x.face) {
            plan.wide.insert(x.face, w.clone());
        }
        let ed = plan.edits.entry((x.face, x.lp)).or_default();
        ed.out.insert(x.pos);
        ed.out.extend(r.iter().map(|y| y.pos));
        ed.new
            .entry(x.pos)
            .or_default()
            .push((Ins::New(idx), sense));
    }
    Ok(added)
}

/// A ring closed to `curve` (over one turn `ivl` from the first cycle's point) cut at its
/// two cycles' points ([`ring`], a second spoke at another turn): each cycle `(x, rest,
/// sense, at)` keeps its own vertex, moved to `at`, the rest of its rail merged into it; the
/// new edge is two arcs, from the first point to the second and back, and each side's loop
/// takes both from its own vertex, the way its rail ran.
/// `None` (nothing planned) where the second point's parameter `tq` does not cut the turn.
fn ring_split(
    plan: &mut Plan,
    (curve, ivl): (&Curve, Extent1d),
    tq: f64,
    cycles: [(Bound, &[Bound], Sense, Point3); 2],
) -> Option<()> {
    let [(x0, _, _, p), (x1, _, _, q)] = cycles;
    let (t0, t1) = (ivl.min(), ivl.max());
    let period = t1 - t0;
    // The second point's parameter within the turn from the first.
    let tq = tq - ((tq - t0) / period).floor() * period;
    (tq > t0 && tq < t1).then_some(())?;
    let (a, b) = (Extent1d::new(t0, tq)?, Extent1d::new(tq, t1)?);
    let ia = plan.edges.len();
    plan.edges.push((curve.clone(), a, [x0.from, x1.from]));
    plan.edges.push((curve.clone(), b, [x1.from, x0.from]));
    plan.points.insert(x0.from, p);
    plan.points.insert(x1.from, q);
    for (k, (x, rest, sense, _)) in cycles.into_iter().enumerate() {
        for y in rest {
            if y.from != x.from {
                plan.merges.insert(y.from, x.from);
            }
        }
        // From its own vertex along the turn: the first cycle's runs the first arc first
        // forward, the second's the second arc; run backward, the other one first.
        let order = match (k, sense) {
            (0, Sense::Forward) | (1, Sense::Reversed) => [ia, ia + 1],
            _ => [ia + 1, ia],
        };
        let ed = plan.edits.entry((x.face, x.lp)).or_default();
        ed.out.insert(x.pos);
        ed.out.extend(rest.iter().map(|y| y.pos));
        let new = ed.new.entry(x.pos).or_default();
        for i in order {
            new.push((Ins::New(i), sense));
        }
    }
    Some(())
}

/// What a ring adds (`ring`, [`ring_chain`], [`ring_fuse`]): the box of the closed edge
/// `curve` over `ivl` and of what its spokes gain (`grown`), in pieces where
/// [`ring_pieces`] cuts it, else as one box.
fn ring_added(
    work: &mut Work<'_, '_>,
    (faces, sides): (&[FaceId], &[FaceId]),
    (curve, ivl): (&Curve, Extent1d),
    grown: Vec<Extent3d>,
) -> Result<Reach, LocalError> {
    let band = ring_band(work, faces, sides, curve)?;
    if let Some(mut parts) = ring_pieces(work, faces, curve, ivl)? {
        parts.extend(grown);
        return Ok(Reach {
            parts,
            split: true,
            fine: true,
            core: None,
            pieces: Vec::new(),
            band,
        });
    }
    let mut patch = work.held.curve(curve, ivl.min(), ivl.max())?;
    for g in grown {
        patch = patch.union(g);
    }
    Ok(Reach {
        band,
        ..Reach::whole(patch)
    })
}

/// The most pieces a ring's reach is cut into ([`ring_pieces`]): spans past it are taken
/// together, consecutive ones in each piece.
const RING_PIECES: usize = 64;

/// A ring's reach in pieces along it (PF1129): each Bezier patch of each deleted face's
/// exact NURBS image (its knot spans; at most [`RING_PIECES`] pieces, consecutive patches
/// taken together past that), its control points' box grown as [`gap_box`] grows it,
/// with the box of the arc of the new closed edge `curve` (over `ivl`) between the feet of
/// the patches' corners. The whole box (today's premise: what a neighbour gains between a
/// rail and the new edge lies in their boxes) holds piece by piece: each piece holds its
/// part of the face and of the new edge, so a face beside a curved ring, inside the one box
/// over the whole ring but apart from every piece, is not named. `None` where a face has
/// no such image (no uv box, a weight not positive) or a piece's feet span half the closed
/// edge or more: the one box then.
fn ring_pieces(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    curve: &Curve,
    ivl: Extent1d,
) -> Result<Option<Vec<Extent3d>>, LocalError> {
    let period = ivl.length();
    if period.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Ok(None);
    }
    let zone = work.res.zone().mm();
    let mut out = Vec::new();
    for &g in faces {
        let face = work.body.face(g).ok_or_else(|| absent(g.into()))?;
        let Some(over) = face.uv_box() else {
            return Ok(None);
        };
        let s = face.surface();
        let over = match s {
            Surface::Nurbs(n) => match over.intersect(n.domain()) {
                Some(x) => x,
                None => return Ok(None),
            },
            other => crate::blend::one_turn(other, over),
        };
        let grow = face.accuracy().map_or(0.0, |a| a.length().mm()) + zone;
        let Some(pieces) = surface_pieces(work, s, over, grow, (curve, ivl))? else {
            return Ok(None);
        };
        out.extend(pieces);
    }
    Ok(Some(out))
}

/// [`ring_pieces`] of one deleted face: its surface `s` over `over`, each piece's box grown
/// by `grow`; `None` where it has no exact NURBS image or a piece's feet on the closed
/// edge `curve` (over `ivl`) span half of it or more.
fn surface_pieces(
    work: &mut Work<'_, '_>,
    s: &Surface,
    over: Extent2d,
    grow: f64,
    (curve, ivl): (&Curve, Extent1d),
) -> Result<Option<Vec<Extent3d>>, LocalError> {
    let period = ivl.length();
    let mut out = Vec::new();
    let held = work.held;
    let Some(net) = s.to_nurbs(&over).ok().and_then(|n| held.net(n)) else {
        return Ok(None);
    };
    let (ku, kv) = (net.knots(ParamAxis::U), net.knots(ParamAxis::V));
    let patches = net.patch_tree().patches();
    let each = patches.len().div_ceil(RING_PIECES).max(1);
    for group in patches.chunks(each) {
        let mut piece: Option<Extent3d> = None;
        let mut feet = Vec::with_capacity(4 * group.len());
        for &[su, sv] in group {
            if work.budget.charge(1).is_err() {
                return Ok(None);
            }
            let b = patch_box(&net, su, sv);
            if b.weights[0].partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                return Ok(None);
            }
            let (lo, hi) = (b.bbox.lo, b.bbox.hi);
            let Some(pb) = Extent3d::hull([
                Point3::new(lo[0], lo[1], lo[2]),
                Point3::new(hi[0], hi[1], hi[2]),
            ])
            .and_then(|x| x.expanded(grow)) else {
                return Ok(None);
            };
            piece = Some(piece.map_or(pb, |x| x.union(pb)));
            let (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) =
                (ku.get(su), ku.get(su + 1), kv.get(sv), kv.get(sv + 1))
            else {
                return Ok(None);
            };
            for (u, v) in [(u0, v0), (u0, v1), (u1, v0), (u1, v1)] {
                let p = s.point(Point2::new(u, v));
                feet.push(work.foot_on(curve, p)?.foot().at);
            }
        }
        let (Some(piece), Some(&t0)) = (piece, feet.first()) else {
            return Ok(None);
        };
        // Each foot taken within half a turn of the first: the arc through them.
        let half = 0.5 * period;
        let (mut lo, mut hi) = (t0, t0);
        for &t in &feet {
            let t = t0 + (t - t0 + half).rem_euclid(period) - half;
            (lo, hi) = (lo.min(t), hi.max(t));
        }
        if hi - lo >= half {
            return Ok(None);
        }
        out.push(piece.union(enclose_arc(held, curve, ivl, lo, hi)?));
    }
    Ok(Some(out))
}

/// The box of the closed curve `c` over `[a, b]`, a range within one turn of its domain
/// `ivl` that may run past either end: the part past it is taken a turn back.
fn enclose_arc(
    held: Held,
    c: &Curve,
    ivl: Extent1d,
    a: f64,
    b: f64,
) -> Result<Extent3d, LocalError> {
    let (lo, hi, period) = (ivl.min(), ivl.max(), ivl.length());
    let (a, b) = if a < lo && b <= lo {
        (a + period, b + period)
    } else if a >= hi {
        (a - period, b - period)
    } else {
        (a, b)
    };
    if a < lo {
        Ok(held
            .curve(c, a + period, hi)?
            .union(held.curve(c, lo, b.max(lo))?))
    } else if b > hi {
        Ok(held.curve(c, a, hi)?.union(held.curve(c, lo, b - period)?))
    } else if b > a {
        held.curve(c, a, b)
    } else {
        let p = c.point(a);
        held.hull([p]).ok_or_else(|| LocalDefect::NoBox.into())
    }
}
/// The piece within its reach of every point of `on`, each given with that reach.
fn piece_through<'p>(
    work: &mut Work<'_, '_>,
    pieces: &'p [scx_ssi::analytic::IntersectionCurve],
    on: &[(Point3, f64)],
) -> Option<&'p scx_ssi::analytic::IntersectionCurve> {
    pieces.iter().find(|pc| {
        on.iter().all(|&(p, reach)| {
            work.foot_on(&pc.curve, p)
                .is_ok_and(|i| i.foot().distance <= reach)
        })
    })
}

/// The arc of a closed curve that two edges on it leave open ([`open_arc`]).
struct OpenArc<'a> {
    curve: &'a Curve,
    ivl: Extent1d,
    /// It runs from the second edge to the first.
    flip: bool,
    /// What its high end is past the start of the edge it runs into: whole periods.
    turns: f64,
}

/// The arc of a closed curve between two edges on it, each given with its end at the gap:
/// from where the one that stops there (its interval's high end) stops to where the other
/// starts. `None` when the two are not on one closed curve or do not both leave the gap.
fn open_arc(
    body: &Brep,
    a: (EdgeId, VertexId),
    b: (EdgeId, VertexId),
) -> Result<Option<OpenArc<'_>>, LocalError> {
    let read =
        |(e, v): (EdgeId, VertexId)| -> Result<Option<(&Curve, Extent1d, bool)>, LocalError> {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return Ok(None);
            };
            Ok(match edge.geometry().ends {
                [s, t] if s == t => None,
                [_, t] if t == v => Some((curve, *interval, true)),
                [s, _] if s == v => Some((curve, *interval, false)),
                _ => None,
            })
        };
    let (Some((ca, ia, a_stops)), Some((cb, ib, b_stops))) = (read(a)?, read(b)?) else {
        return Ok(None);
    };
    let Some(per) = ca.domain().period() else {
        return Ok(None);
    };
    if ca != cb || a_stops == b_stops {
        return Ok(None);
    }
    let (stop, start) = if a_stops {
        (ia.max(), ib.min())
    } else {
        (ib.max(), ia.min())
    };
    let end = within(ca, stop, start);
    Ok(Extent1d::new(stop, end)
        .filter(|_| end > stop && end < stop + per)
        .map(|ivl| OpenArc {
            curve: ca,
            ivl,
            flip: !a_stops,
            turns: end - start,
        }))
}

/// The closed piece nearest `at`.
fn closed_near(
    pieces: &[scx_ssi::analytic::IntersectionCurve],
    at: Point3,
) -> Result<Option<&scx_ssi::analytic::IntersectionCurve>, LocalError> {
    let mut best: Option<(f64, &scx_ssi::analytic::IntersectionCurve)> = None;
    for pc in pieces {
        if pc.curve.domain().period().is_none() {
            continue;
        }
        let d = pc.curve.invert(at, None)?.foot().distance;
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, pc));
        }
    }
    Ok(best.map(|(_, pc)| pc))
}

/// The way the rail's use `u`, which starts over the parameter `at` of the closed `curve`
/// (the foot of its start there), runs along it.
fn rail_sense(body: &Brep, u: &EdgeUse, at: f64, curve: &Curve) -> Result<Sense, LocalError> {
    let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
    let EdgeShape::Curve {
        curve: rc,
        interval,
    } = &edge.geometry().shape
    else {
        return Err(LocalDefect::Boundary.into());
    };
    // The rail's vertex is where its use starts: no inversion (a rail on a round may be a
    // spline, #22985).
    let t = if u.sense == Sense::Forward {
        interval.min()
    } else {
        interval.max()
    };
    let d = rc.jet::<1>(t, Approach::Above).d[0];
    let d = if u.sense == Sense::Forward { d } else { -d };
    // The new curve's direction where the rail's vertex stands over it, not at the new
    // vertex: a ring's two vertices may sit at different turns of it (CO28: a countersink's
    // rim vertex and its bore's seam).
    let along = curve.jet::<1>(at, Approach::Above).d[0];
    Ok(if d.dot(along) >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    })
}

/// The box of what spoke `e` gains as it becomes `i` of `c`, read in the old interval's
/// period: a periodic spoke (a sphere's meridian) may come back a whole period on, which
/// compared as is would take in nearly the whole circle and meet faces the closure never
/// reaches. `None` when it gains nothing.
fn spoke_growth(
    body: &Brep,
    held: Held,
    e: EdgeId,
    c: &Curve,
    i: Extent1d,
) -> Result<Option<Extent3d>, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { interval: was, .. } = &edge.geometry().shape else {
        return Err(absent(e.into()));
    };
    let shift = c
        .domain()
        .period()
        .map_or(0.0, |per| ((was.mid() - i.mid()) / per).round() * per);
    let (lo, hi) = (i.min() + shift, i.max() + shift);
    let mut out: Option<Extent3d> = None;
    if lo < was.min() {
        out = Some(held.curve(c, lo, was.min())?);
    }
    if hi > was.max() {
        let b = held.curve(c, was.max(), hi)?;
        out = Some(out.map_or(b, |o| o.union(b)));
    }
    Ok(out)
}

/// A ring's rail cut into several edges (#22985): the cycle `c` on one neighbour's loop,
/// every vertex but at most one met by nothing off the gap. The bound from that one vertex
/// (else the first) and the rest, which go with it as the rail closes to one edge; `None`
/// for any other cycle.
fn rail_of(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    c: &[Bound],
) -> Result<Option<(Bound, Vec<Bound>)>, LocalError> {
    let Some(&first) = c.first() else {
        return Ok(None);
    };
    if c.iter().any(|x| x.face != first.face || x.lp != first.lp) {
        return Ok(None);
    }
    let mut met = None;
    for (i, x) in c.iter().enumerate() {
        let vx = body.vertex(x.from).ok_or_else(|| absent(x.from.into()))?;
        if vx
            .edges()
            .any(|e| !e.fins().any(|f| gone.contains(&f.face)))
        {
            if met.is_some() {
                return Ok(None);
            }
            met = Some(i);
        }
    }
    let at = met.unwrap_or(0);
    let mut rest = c.to_vec();
    let chosen = rest.remove(at);
    Ok(Some((chosen, rest)))
}

/// A ring round split by seams into several faces (`CO34b`): its two rails, each cut into the
/// same number `n >= 2` of edges, and the round's cross edges pairing their vertices.
struct Chain {
    /// The two cycles, each all on one loop of one neighbour.
    rails: [Vec<Bound>; 2],
    /// The junctions: a vertex of each rail, joined by one cross edge of the round.
    joins: Vec<[VertexId; 2]>,
}

/// The chain of a two-cycle piece, if it is one: each cycle on one loop of one neighbour
/// (two neighbours), both with `n >= 2` uses, and every cycle vertex on exactly one edge of
/// the deleted faces alone (the cross edge between two of the round's faces, or a face's
/// seam), which runs to a vertex of the other cycle, one to one. `None` for any other shape.
fn chain_of(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    c: [&Vec<Bound>; 2],
) -> Result<Option<Chain>, LocalError> {
    let on_one = |c: &[Bound]| {
        c.first()
            .filter(|b| c.iter().all(|x| x.face == b.face && x.lp == b.lp))
            .map(|b| b.face)
    };
    let (Some(fa), Some(fb)) = (on_one(c[0]), on_one(c[1])) else {
        return Ok(None);
    };
    if fa == fb || c[0].len() < 2 || c[0].len() != c[1].len() {
        return Ok(None);
    }
    // The one cross edge at `v`, and the vertex it runs to.
    let cross = |v: VertexId| -> Result<Option<VertexId>, LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut on = vx
            .edges()
            .filter(|e| e.fins().all(|f| gone.contains(&f.face)));
        let (Some(e), None) = (on.next(), on.next()) else {
            return Ok(None);
        };
        let [s, t] = e.geometry().ends;
        let w = if s == v { t } else { s };
        Ok((w != v).then_some(w))
    };
    let other: BTreeSet<VertexId> = c[1].iter().map(|b| b.from).collect();
    let mut met = BTreeSet::new();
    let mut joins = Vec::with_capacity(c[0].len());
    for b in c[0] {
        let Some(w) = cross(b.from)? else {
            return Ok(None);
        };
        if !other.contains(&w) || cross(w)? != Some(b.from) || !met.insert(w) {
            return Ok(None);
        }
        joins.push([b.from, w]);
    }
    Ok(Some(Chain {
        rails: [c[0].clone(), c[1].clone()],
        joins,
    }))
}

/// Plans a split ring's closure (`CO34b`): as [`ring`], the two neighbours close to their
/// section's closed piece nearest the gap, but cut at the chain's `n` junctions into `n` new
/// edges. Each junction's two vertices merge on the section where a spoke at either reaches
/// the other neighbour (the first such spoke; any other runs on to the same point), else at
/// the foot of their midpoint; each rail is replaced by the new edge between its ends'
/// junctions that holds its middle's foot. The pin's chain removal
/// (`blend/fillet_removal/chain.rs`, after SMLib) meets the sharp curve with each cross
/// edge's plane instead; the spoke's hit is the point the seam must reach anyway.
fn ring_chain(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    chain: &Chain,
    reach: Option<&BTreeMap<FaceId, Length>>,
    plan: &mut Plan,
) -> Result<Reach, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let b0 = *nth(&chain.rails[0], 0)?;
    let side = [b0.face, nth(&chain.rails[1], 0)?.face];
    for f in side {
        if !is_analytic(work.surface_of(f)?) {
            return Err(DeleteUnsupported::Surface { face: f }.into());
        }
    }
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let mid = |j: &[VertexId; 2]| -> Result<Point3, LocalError> {
        let (p, q) = (point(j[0])?, point(j[1])?);
        Ok(Point3::new(
            0.5 * (p.x + q.x),
            0.5 * (p.y + q.y),
            0.5 * (p.z + q.z),
        ))
    };
    // The spokes: edges off the gap at a junction's vertices, at most one each.
    let mut spokes: Vec<(EdgeId, Curve, VertexId, usize)> = Vec::new();
    for j in &chain.joins {
        for (i, &v) in j.iter().enumerate() {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let off: Vec<EdgeId> = vx
                .edges()
                .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
                .map(scx_brep::Edge::id)
                .collect();
            match off[..] {
                [] => {}
                [s] => {
                    let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
                    let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                        return Err(DeleteUnsupported::Junction { vertex: v }.into());
                    };
                    let curve = &spoke_curve(work, s, curve, *interval)?;
                    if spokes.iter().any(|q| q.0 == s) || !shared_ok(body, plan, s, v)? {
                        return Err(DeleteUnsupported::Junction { vertex: v }.into());
                    }
                    spokes.push((s, curve.clone(), v, i));
                }
                _ => return Err(DeleteUnsupported::Junction { vertex: v }.into()),
            }
        }
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let gap = body
        .face(b0.face)
        .and_then(|f| f.record().loops.get(b0.lp))
        .and_then(|l| l.uses.get(b0.pos))
        .map(|u| u.edge)
        .ok_or(LocalDefect::Boundary)?;
    let NewCurve::Pieces(pieces, _) = work.section(gap, side[0], side[1], &corners)? else {
        return Err(refuse());
    };
    // The closed piece nearest the first junction.
    let m0 = mid(nth(&chain.joins, 0)?)?;
    let mut best: Option<(f64, &scx_ssi::analytic::IntersectionCurve)> = None;
    for pc in &pieces {
        if pc.curve.domain().period().is_none() {
            continue;
        }
        let d = pc.curve.invert(m0, None)?.foot().distance;
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, pc));
        }
    }
    let Some((_, pc)) = best else {
        return Err(refuse());
    };
    if pc.contact == Contact::Tangent {
        return Err(DeleteUnsupported::TangentMeet { edge: gap }.into());
    }
    let curve = pc.curve.clone();
    let period = curve.domain().period().ok_or_else(refuse)?;
    // Each junction's point and parameter on the new curve, and its surviving vertex.
    let mut at: Vec<(f64, usize)> = Vec::with_capacity(chain.joins.len());
    let mut moved = BTreeMap::new();
    let mut keep = Vec::with_capacity(chain.joins.len());
    let mut places = Vec::with_capacity(chain.joins.len());
    for (k, j) in chain.joins.iter().enumerate() {
        let p = match spokes.iter().find(|q| j.contains(&q.2)) {
            Some((_, c, v, i)) => {
                let far = work.surface_of(*nth(&side, 1 - i)?)?.clone();
                work.hit(c, &far, point(*v)?, &corners)?
                    .ok_or_else(refuse)?
            }
            None => curve.point(curve.invert(mid(j)?, None)?.foot().at),
        };
        let inv = curve.invert(p, None)?;
        let foot = inv.foot();
        if foot.distance > work.tol {
            return Err(refuse());
        }
        at.push((foot.at, k));
        keep.push(j[0].min(j[1]));
        places.push(p);
        moved.insert(j[0], p);
        moved.insert(j[1], p);
    }
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Junctions apart: no new edge shrinks to a point.
    let n = at.len();
    for s in 0..n {
        let (k, l) = (nth(&at, s)?.1, nth(&at, (s + 1) % n)?.1);
        if nth(&places, k)?.distance(*nth(&places, l)?) <= work.tol {
            return Err(refuse());
        }
    }
    let pairs: Vec<(EdgeId, Curve)> = spokes.iter().map(|q| (q.0, q.1.clone())).collect();
    let prior = placed(plan);
    let Some(extended) = extend(work, &pairs, &moved, &prior)? else {
        return Err(refuse());
    };
    // The new edges, arc `s` from the `s`th junction along the curve to the next.
    let arcs: Vec<Extent1d> = (0..n)
        .map(|s| {
            let t0 = nth(&at, s)?.0;
            let t1 = if s + 1 == n {
                nth(&at, 0)?.0 + period
            } else {
                nth(&at, s + 1)?.0
            };
            Extent1d::new(t0, t1).ok_or_else(refuse)
        })
        .collect::<Result<_, _>>()?;
    let junction: BTreeMap<VertexId, usize> = chain
        .joins
        .iter()
        .enumerate()
        .flat_map(|(k, j)| [(j[0], k), (j[1], k)])
        .collect();
    // Each rail's arc and sense: the arc holding its middle's foot, run from its start's
    // junction to its end's (forward) or back.
    let mut uses: Vec<[Option<Sense>; 2]> = vec![[None, None]; n];
    let mut put: Vec<(Bound, usize, Sense)> = Vec::with_capacity(2 * n);
    for (i, rails) in chain.rails.iter().enumerate() {
        for x in rails {
            let u = body
                .face(x.face)
                .and_then(|f| f.record().loops.get(x.lp))
                .and_then(|l| l.uses.get(x.pos))
                .ok_or(LocalDefect::Boundary)?;
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let EdgeShape::Curve {
                curve: rc,
                interval,
            } = &edge.geometry().shape
            else {
                return Err(LocalDefect::Boundary.into());
            };
            let tm = curve.invert(rc.point(interval.mid()), None)?.foot().at;
            let Some(s) = arcs.iter().position(|a| {
                let rel = (tm - a.min()).rem_euclid(period);
                rel > 0.0 && rel < a.max() - a.min()
            }) else {
                return Err(refuse());
            };
            let (js, je) = (nth(&at, s)?.1, nth(&at, (s + 1) % n)?.1);
            let (jf, jt) = (
                *junction.get(&x.from).ok_or_else(refuse)?,
                *junction.get(&x.to).ok_or_else(refuse)?,
            );
            let sense = if (jf, jt) == (js, je) {
                Sense::Forward
            } else if (jf, jt) == (je, js) {
                Sense::Reversed
            } else {
                return Err(refuse());
            };
            let slot = uses
                .get_mut(s)
                .and_then(|w| w.get_mut(i))
                .ok_or(LocalDefect::Boundary)?;
            if slot.replace(sense).is_some() {
                return Err(refuse());
            }
            put.push((*x, s, sense));
        }
    }
    // Every new edge has one use on each neighbour, read the way out: opposite (as
    // [`ring`]).
    let sides = |f: FaceId| -> Result<[ShellId; 2], LocalError> {
        Ok(body.face(f).ok_or_else(|| absent(f.into()))?.record().sides)
    };
    let (f0, f1) = (sides(side[0])?, sides(side[1])?);
    if f0 != f1 && f0 != [f1[1], f1[0]] {
        return Err(refuse());
    }
    for w in &uses {
        let [Some(s0), Some(s1)] = *w else {
            return Err(refuse());
        };
        if s0 == s1 {
            return Err(refuse());
        }
    }
    let whole = Extent1d::new(nth(&at, 0)?.0, nth(&at, 0)?.0 + period).ok_or_else(refuse)?;
    if let Some(reach) = reach {
        let rails = [&chain.rails[0][..], &chain.rails[1][..]];
        ring_grown(work, faces, rails, (&curve, whole), &extended, reach)?;
    }
    let mut grown = Vec::new();
    for (e, (c, i)) in extended {
        grown.extend(spoke_growth(body, work.held, e, &c, i)?);
        plan.spokes.insert(e, (c, i));
    }
    let sides: Vec<FaceId> = chain.rails.iter().flatten().map(|x| x.face).collect();
    let added = ring_added(work, (faces, &sides), (&curve, whole), grown)?;
    for (k, j) in chain.joins.iter().enumerate() {
        let kv = *nth(&keep, k)?;
        for &v in j {
            if v != kv {
                plan.merges.insert(v, kv);
            }
        }
        plan.points.insert(kv, *nth(&places, k)?);
    }
    let base = plan.edges.len();
    for (s, ivl) in arcs.iter().enumerate() {
        let (ks, ke) = (nth(&at, s)?.1, nth(&at, (s + 1) % n)?.1);
        plan.edges
            .push((curve.clone(), *ivl, [*nth(&keep, ks)?, *nth(&keep, ke)?]));
    }
    for (x, s, sense) in put {
        plan.touched.insert(x.face);
        let ed = plan.edits.entry((x.face, x.lp)).or_default();
        ed.out.insert(x.pos);
        ed.new
            .entry(x.pos)
            .or_default()
            .push((Ins::New(base + s), sense));
    }
    Ok(added)
}

/// A ring whose two neighbours lie on one surface (exactly, [`one_surface`]; LO12): the
/// neighbours' section is the whole surface, so no edge closes it. Instead one rail is kept
/// and the other neighbour takes it in place of its own, its spoke (a seam, if the rails have
/// spokes) run on to the kept rail's vertex; the fused pair becomes one face in the heal.
/// `None` when the surfaces are not one or no side's seam runs on to the other's vertex.
fn ring_fuse(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    b: [Bound; 2],
    rails: &[EdgeUse],
    spokes: &[(EdgeId, Curve, VertexId, usize)],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    if !one_surface(work, b[0].face, b[1].face)? {
        return Ok(None);
    }
    let count = |i: usize| spokes.iter().filter(|q| q.3 == i).count();
    if count(0) != count(1) {
        return Err(DeleteUnsupported::Junction { vertex: b[0].from }.into());
    }
    let rail = |u: &EdgeUse| -> Result<(Curve, Extent1d), LocalError> {
        let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        match &edge.geometry().shape {
            EdgeShape::Curve { curve, interval } => Ok((curve.clone(), *interval)),
            EdgeShape::Collapsed => Err(LocalDefect::Boundary.into()),
        }
    };
    let prior = placed(plan);
    for k in 0..2 {
        let o = 1 - k;
        let (bk, bo) = (*nth(&b, k)?, *nth(&b, o)?);
        let (rk, ro) = (nth(rails, k)?, nth(rails, o)?);
        let pk = body
            .vertex(bk.from)
            .ok_or_else(|| absent(bk.from.into()))?
            .point();
        // The other side's seam runs on to the kept vertex.
        let mut extended = None;
        if let (Some(sk), Some(so)) = (
            spokes.iter().find(|q| q.3 == k),
            spokes.iter().find(|q| q.3 == o),
        ) {
            let seam =
                |s: EdgeId, f: FaceId| -> Result<bool, LocalError> { Ok(work.fins(s)? == [f, f]) };
            if !seam(sk.0, bk.face)? || !seam(so.0, bo.face)? {
                continue;
            }
            let moved = BTreeMap::from([(bo.from, pk)]);
            let Some(x) = extend(work, &[(so.0, so.1.clone())], &moved, &prior)? else {
                continue;
            };
            extended = Some((sk.0, x));
        }
        // The other side's use of the kept rail runs the way its own rail ran, and against
        // the kept side's use.
        let ((ck, _), (co, _)) = (rail(rk)?, rail(ro)?);
        let dk = ck
            .jet::<1>(ck.invert(pk, None)?.foot().at, Approach::Above)
            .d[0];
        let d = co
            .jet::<1>(co.invert(pk, None)?.foot().at, Approach::Above)
            .d[0];
        let along = dk.dot(if ro.sense == Sense::Forward { d } else { -d });
        let sense = if along > 0.0 {
            Sense::Forward
        } else if along < 0.0 {
            Sense::Reversed
        } else {
            continue;
        };
        if sense != rk.sense.reversed() {
            continue;
        }
        let (curve, ivl) = rail(rk)?;
        let mut grown = Vec::new();
        if let Some((sk, x)) = extended {
            for (e, (c, i)) in x {
                grown.push(work.held.curve(&c, i.min(), i.max())?);
                plan.spokes.insert(e, (c, i));
            }
            plan.merges.insert(bo.from, bk.from);
            plan.open.insert(sk);
        }
        plan.kept.insert(rk.edge);
        plan.fuse.push((bk.face, bo.face));
        plan.touched.insert(bo.face);
        let ed = plan.edits.entry((bo.face, bo.lp)).or_default();
        ed.out.insert(bo.pos);
        ed.new
            .entry(bo.pos)
            .or_default()
            .push((Ins::Old(rk.edge), sense));
        return ring_added(work, (faces, &[b[0].face, b[1].face]), (&curve, ivl), grown).map(Some);
    }
    Ok(None)
}

/// Whether faces `fa` and `fb` lie on one surface, decided exactly on their stored numbers:
/// one point set with the same normal everywhere (LO12). Planes: equal normals and the second
/// origin on the first plane. Cylinders: one axis line (equal or opposite directions), equal
/// radii and senses. Any other pair is not one surface, and rounding between two meant-equal
/// planes or cylinders makes them not one: the caller refuses.
///
/// Cones (CO28): one axis line and equal senses read along the first axis, exactly, and the
/// second cone's radius within the tolerance of the first's over every height either face
/// reaches, proved exactly by [`cones_within`]. A tapered profile revolved in two pieces
/// rounds its slopes and radii apart by an ulp or two, so an exact test refused every such
/// cone; the proof bounds the rounding instead, and the fused face takes the first surface,
/// which then holds the second face's edges within the tolerance over the whole span.
fn one_surface(work: &Work<'_, '_>, fa: FaceId, fb: FaceId) -> Result<bool, LocalError> {
    let face = |f: FaceId| work.body.face(f).ok_or_else(|| absent(f.into()));
    let (a, b) = (face(fa)?.surface(), face(fb)?.surface());
    Ok(match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => one_plane(p, q),
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            p.radius().mm() == q.radius().mm()
                && p.sense() == q.sense()
                && on_axis(p.frame(), q.frame()).is_some()
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            let Some(flip) = on_axis(p.frame(), q.frame()) else {
                return Ok(false);
            };
            let (slope, sense) = if flip {
                (-q.slope(), q.sense().reversed())
            } else {
                (q.slope(), q.sense())
            };
            if sense != p.sense() {
                return Ok(false);
            }
            // The heights both faces reach along the first axis: their boxes' corners.
            let (Some(ba), Some(bb)) = (face(fa)?.bounding_box(), face(fb)?.bounding_box()) else {
                return Ok(false);
            };
            let bx = ba.union(bb);
            let (o, z) = (p.frame().origin(), *p.frame().z());
            let (lo, hi) = (bx.min(), bx.max());
            let mut span = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let h = z.x * (c.x - o.x) + z.y * (c.y - o.y) + z.z * (c.z - o.z);
                span = [span[0].min(h), span[1].max(h)];
            }
            // Rounded heights only widen or shift the span by an ulp of the box; the margin
            // keeps it a superset.
            let m = work.tol + 1e-9 * (span[0].abs() + span[1].abs());
            cones_within(
                p,
                q.radius().mm(),
                slope,
                q.frame().origin(),
                [span[0] - m, span[1] + m],
                work.tol,
            )
        }
        _ => false,
    })
}

/// Whether planes `p` and `q` are one, exactly on their stored numbers: equal normals and
/// `q`'s origin on `p` ([`one_surface`]'s planes).
fn one_plane(p: &Plane, q: &Plane) -> bool {
    let (f, g) = (p.frame(), q.frame());
    let (n, m) = (*f.z(), *g.z());
    n.x == m.x && n.y == m.y && n.z == m.z && dot_from(f, g.origin()).sign() == 0
}

/// Whether the cone of radius `r` (at its origin `oq`) and slope `k` (both read along `p`'s
/// axis, on that axis line) stays within `tol` of `p`'s radius over the heights `span` of
/// `p`'s frame, exactly. The radial gap at height `v` is the line
/// `d(v) = (r - p.r - k h) + (k - p.k) v`, `h` the height of `oq`, so it is within `tol`
/// over the span when it is at both ends; each end is two exact signs. The surfaces' normal
/// distance is at most the radial gap.
fn cones_within(
    p: &scx_surface::Cone,
    r: f64,
    k: f64,
    oq: Point3,
    span: [f64; 2],
    tol: f64,
) -> bool {
    if !span.iter().all(|v| v.is_finite()) {
        return false;
    }
    let h = dot_from(p.frame(), oq);
    let base = Expansion::of(r)
        .sub(&Expansion::of(p.radius().mm()))
        .sub(&Expansion::of(k).mul(&h));
    let dk = Expansion::difference(k, p.slope());
    span.iter().all(|&v| {
        let d = base.add(&dk.mul(&Expansion::of(v)));
        d.sub(&Expansion::of(tol)).sign() <= 0 && d.add(&Expansion::of(tol)).sign() >= 0
    })
}

/// `z · (p - origin)` of the frame `f`, exactly.
fn dot_from(f: &Frame, p: Point3) -> Expansion {
    let (z, o) = (*f.z(), f.origin());
    Expansion::of(z.x)
        .mul(&Expansion::difference(p.x, o.x))
        .add(&Expansion::of(z.y).mul(&Expansion::difference(p.y, o.y)))
        .add(&Expansion::of(z.z).mul(&Expansion::difference(p.z, o.z)))
}

/// Whether `g`'s z axis lies on `f`'s z axis line, exactly: `Some(opposite)` when the
/// directions are equal or opposite and `g`'s origin is on `f`'s line.
pub(crate) fn on_axis(f: &Frame, g: &Frame) -> Option<bool> {
    let (d, e) = (*f.z(), *g.z());
    let opposite = if d.x == e.x && d.y == e.y && d.z == e.z {
        false
    } else if d.x == -e.x && d.y == -e.y && d.z == -e.z {
        true
    } else {
        return None;
    };
    let (o, q) = (f.origin(), g.origin());
    let (dx, dy, dz) = (
        Expansion::difference(q.x, o.x),
        Expansion::difference(q.y, o.y),
        Expansion::difference(q.z, o.z),
    );
    let cross = |a: f64, u: &Expansion, b: f64, v: &Expansion| {
        Expansion::of(a).mul(u).sub(&Expansion::of(b).mul(v)).sign()
    };
    let on = cross(d.y, &dz, d.z, &dy) == 0
        && cross(d.z, &dx, d.x, &dz) == 0
        && cross(d.x, &dy, d.y, &dx) == 0;
    on.then_some(opposite)
}

/// Whether every point of `s` lies on a segment of `s` along which each coordinate is linear:
/// a plane, cylinder or cone, or a NURBS surface of degree one in `u` or `v` whose weights are
/// positive (a rational segment is still a segment). Over any region of such a surface a
/// coordinate (in any frame) takes its extremes on the region's boundary: from a point
/// inside, the segment through it runs on to the boundary without lowering it one way.
fn ruled(s: &Surface) -> bool {
    match s {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => true,
        Surface::Nurbs(n) => {
            let positive = |w: &f64| w.partial_cmp(&0.0) == Some(std::cmp::Ordering::Greater);
            (n.degree(ParamAxis::U) == 1 || n.degree(ParamAxis::V) == 1)
                && n.weights().is_none_or(|w| w.points().iter().all(positive))
        }
        _ => false,
    }
}

/// The box in `held`'s frame of the edges of `uses`, grown by their uses' recorded bounds:
/// over a region of a [`ruled`] surface bounded by those edges, it holds the region (PF1485:
/// a hole whose seam is turned had its uv box turned with it, reaching a neighbouring round;
/// a window's arch, a cubic, had its control points' box).
fn edges_box(body: &Brep, held: Held, uses: &[EdgeUse]) -> Result<Extent3d, LocalError> {
    let mut cover: Option<Extent3d> = None;
    let mut grow: f64 = 0.0;
    for u in uses {
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        grow = grow
            .max(e.accuracy().map_or(0.0, |a| a.acc.length().mm()))
            .max(u.bound.as_deref().map_or(0.0, |a| a.acc.length().mm()));
        let b = match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                // Both hold the edge: the curve's own box (a circle's tight whatever its
                // seam) and, in world coordinates, its stored box (a cubic's tight where its
                // control points' box is not).
                let own = held.curve(curve, interval.min(), interval.max())?;
                match e.bounding_box() {
                    Some(stored) if held.is_world() => own.intersect(stored).unwrap_or(own),
                    _ => own,
                }
            }
            EdgeShape::Collapsed => {
                let v = body.vertex(e.ends()[0]).ok_or(LocalDefect::NoBox)?;
                held.hull([v.point()]).ok_or(LocalDefect::NoBox)?
            }
        };
        cover = Some(cover.map_or(b, |c| c.union(b)));
    }
    cover
        .and_then(|c| c.expanded(grow))
        .ok_or_else(|| LocalDefect::NoBox.into())
}

/// A box over the part of `s` inside the loop, in the frame `held`: on a [`ruled`] surface
/// its edges' box ([`edges_box`]), elsewhere the surface over the uv box of its pcurves.
fn loop_cover(
    body: &Brep,
    held: Held,
    s: &Surface,
    lp: &LoopRecord,
) -> Result<Extent3d, LocalError> {
    if ruled(s) {
        return edges_box(body, held, &lp.uses);
    }
    let mut uv: Option<Extent2d> = None;
    for u in &lp.uses {
        let b = match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_over(interval.min(), interval.max());
                Extent2d::from_intervals(span(p.x)?, span(p.y)?)
            }
            UseGeom::Point(p) => Extent2d::hull([*p]).ok_or(LocalDefect::NoBox)?,
        };
        uv = Some(uv.map_or(b, |a| a.union(b)));
    }
    let uv = uv.ok_or(LocalDefect::NoBox)?;
    held.surface(s, uv).ok_or_else(|| LocalDefect::NoBox.into())
}

fn span(i: Ivl) -> Result<Extent1d, LocalError> {
    Extent1d::new(i.lo, i.hi).ok_or_else(|| LocalDefect::NoBox.into())
}

/// One run of a cycle: consecutive bounds on one neighbour.
#[derive(Clone)]
struct Run {
    face: FaceId,
    bounds: Vec<Bound>,
    /// The vertex at its end, where the next run starts.
    junction: VertexId,
}

/// The cycle `c` in runs, from a run's first bound; `None` when it lies on one face.
fn runs_of(c: &[Bound]) -> Option<Vec<Run>> {
    let n = c.len();
    let start =
        (0..n).find(|&i| c.get(i).map(|b| b.face) != c.get((i + n - 1) % n).map(|b| b.face))?;
    let mut runs: Vec<Run> = Vec::with_capacity(n.min(4));
    for k in 0..n {
        let b = *c.get((start + k) % n)?;
        match runs.last_mut() {
            Some(r) if r.face == b.face => {
                r.bounds.push(b);
                r.junction = b.to;
            }
            _ => runs.push(Run {
                face: b.face,
                bounds: vec![b],
                junction: b.to,
            }),
        }
    }
    Some(runs)
}

/// Whether the cycle `c` is one circle about its cylinder neighbour's axis, exactly (centre
/// on the axis line, plane square to it): the cylinder runs on past it without end.
fn unbounded(body: &Brep, c: &[Bound]) -> Result<bool, LocalError> {
    let [b] = c else { return Ok(false) };
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let Surface::Cylinder(cyl) = face.surface() else {
        return Ok(false);
    };
    let e = face
        .record()
        .loops
        .get(b.lp)
        .and_then(|l| l.uses.get(b.pos))
        .map(|u| u.edge)
        .ok_or(LocalDefect::Boundary)?;
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circle),
        ..
    } = &edge.geometry().shape
    else {
        return Ok(false);
    };
    Ok(on_axis(cyl.frame(), circle.frame()).is_some())
}

#[derive(Clone, Copy)]
enum PlanarEnd {
    Apex,
    Ridge(usize),
}

/// A polygon truncating an apex has one straight spoke per vertex.
/// Four spokes can also meet in two pairs very close to a tip.
/// Choose the first meetings along the spokes before testing their
/// separation. A small miss from one spoke does not bound the ridge.
fn planar_end(body: &Brep, faces: &[FaceId], runs: &[Run], tol: f64) -> Option<PlanarEnd> {
    let [id] = faces else { return None };
    let cap = body.face(*id)?;
    if cap.loops().len() != 1 || !matches!(cap.surface(), Surface::Plane(_)) {
        return None;
    }
    let ray = |r: &Run| {
        let v = body.vertex(r.junction)?;
        let mut edges = v.edges().filter(|e| e.fins().all(|f| f.face != *id));
        let e = edges.next()?;
        if edges.next().is_some()
            || e.fins().len() != 2
            || !matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        {
            return None;
        }
        let other = if e.start().id() == v.id() {
            e.end()
        } else {
            e.start()
        };
        Some((
            v.point(),
            (v.point() - other.point()).normalized()?.as_vec(),
        ))
    };
    let hit = |i: usize| {
        let (a, t) = ray(runs.get(i)?)?;
        let Surface::Plane(plane) = body.face(runs.get((i + 2) % runs.len())?.face)?.surface()
        else {
            return None;
        };
        let n = plane.frame().z().as_vec();
        let den = n.dot(t);
        if den.abs() <= 128. * f64::EPSILON {
            return None;
        }
        let travel = (plane.frame().origin() - a).dot(n) / den;
        (travel.is_finite() && travel > tol).then_some(a + t * travel)
    };
    if runs.len() > 4 {
        // A small perpendicular miss from every infinite line does not
        // put the finite ends together, particularly for shallow spokes.
        // Parameterize the rays by the travel of the cap. The first
        // closing side gives the event at which to compare all vertices.
        let Surface::Plane(plane) = cap.surface() else {
            return None;
        };
        let axis = plane.frame().z().as_vec();
        let normal = axis * ray(runs.first()?)?.1.dot(axis).signum();
        let mut spokes = Vec::with_capacity(runs.len());
        for r in runs {
            let (p, v) = ray(r)?;
            let speed = v.dot(normal);
            if speed <= 128. * f64::EPSILON {
                return None;
            }
            spokes.push((p, v / speed));
        }
        let mut first = f64::INFINITY;
        for (&(p, u), &(q, v)) in spokes.iter().zip(spokes.iter().cycle().skip(1)) {
            let edge = q - p;
            let rate = edge.dot(u - v);
            if rate > 0. {
                first = first.min(edge.dot(edge) / rate);
            }
        }
        if !first.is_finite() || first <= 0. {
            return None;
        }
        // The diagonal bounds every pair, in linear time and with no
        // dependence on which lid vertex started the walk. A finite
        // multi-sided ridge needs a separate construction.
        let ends = Extent3d::hull(spokes.into_iter().map(|(p, v)| p + v * first))?;
        if ends.min().distance(ends.max()) > body.resolution().zone().mm() {
            return None;
        }
    }
    let tip = hit(0)?;
    let zone = body.resolution().zone().mm();
    let mut seen = BTreeSet::new();
    for r in runs {
        if r.bounds.len() != 1
            || !seen.insert(r.face)
            || !matches!(body.face(r.face)?.surface(), Surface::Plane(_))
        {
            return None;
        }
        let (p, v) = ray(r)?;
        let to = tip - p;
        if !to.is_finite() || to.dot(v) <= tol || to.cross(v).length() > tol {
            return None;
        }
    }
    if let [r0, r1, r2, r3] = runs {
        // Point i lies on spokes i and i+1. For each of the two
        // possible ridges the ends are opposite points in this list.
        let points = [tip, hit(1)?, hit(2)?, hit(3)?];
        let mut pick = None;
        for (i, r) in [r0, r1, r2, r3].into_iter().enumerate() {
            let (origin, dir) = ray(r)?;
            let previous = (i + 3) % 4;
            let here = *points.get(i)?;
            let back = *points.get(previous)?;
            let delta = (here - back).dot(dir);
            if delta.abs() <= 128. * f64::EPSILON * here.distance(origin) {
                continue;
            }
            let t = if delta < 0. { i % 2 } else { previous % 2 };
            if pick.is_some_and(|p| p != t) {
                return None;
            }
            pick = Some(t);
        }
        // Meeting points are obtained by extending the finite
        // spokes. Allow for rounding in those extensions right at
        // the coincidence threshold.
        let scale = runs
            .iter()
            .filter_map(|r| body.vertex(r.junction))
            .map(|v| tip.distance(v.point()))
            .fold(0., f64::max);
        if let Some(t) = pick
            && points.get(t)?.distance(*points.get(t + 2)?) > zone + 128. * f64::EPSILON * scale
        {
            return Some(PlanarEnd::Ridge(t));
        }
    }
    Some(PlanarEnd::Apex)
}

/// Plans a collapse of the one cycle `c` (module docs).
fn collapse(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let Some(runs) = runs_of(c) else {
        return Err(DeleteUnsupported::NeighbourCount {
            faces: faces.to_vec(),
            count: 1,
        }
        .into());
    };
    let k = runs.len();
    // a round narrowing to nothing at both ends closes along the neighbours' meeting, its
    // tips kept (the pin's `lens_plan`, tried first as the pin tries it)
    if k == 2
        && let Some(patch) = tips::close(work, faces, &runs, plan)?
    {
        return Ok(patch);
    }
    if k == 2
        && let Some(patch) = lens::close(work, faces, &runs, given, plan)?
    {
        return Ok(patch);
    }
    // A stack of faces each met twice round the cycle, between two caps (a shaft's flat
    // whose wall is split across it, PF3200): read from the faces alone ([`stack_at`]). Its
    // faces fuse with themselves only on analytic surfaces, as a four-run wrap does
    // ([`curved_wrap`]): a NURBS or procedural one is the neighbour count's, as before.
    let stack = k >= 6
        && !stack_at(&runs).is_empty()
        && runs.iter().all(|r| {
            work.body
                .face(r.face)
                .is_some_and(|f| is_analytic(f.surface()))
        });
    let end = (k >= 4 && !stack)
        .then(|| planar_end(work.body, faces, &runs, work.tol))
        .flatten();
    if k != 3 && k != 4 && !stack && end.is_none() {
        return Err(DeleteUnsupported::NeighbourCount {
            faces: faces.to_vec(),
            count: k,
        }
        .into());
    }
    // A stack that does not fuse is the cycle `plan` read before the stack closure existed:
    // its refusals and failures are the neighbour count's, so `plan` routes it on to a band
    // and the extended-surface rebuild as it always did (a route, not a retry). Only a stop
    // and an exhausted budget are the caller's, and pass. The stack's attempt is all or
    // nothing: what it wrote into `plan` and continued into `work.wide` before it failed is
    // put back, so the route on reads the plan and surfaces it would have read had the
    // stack never been tried.
    // perf: a stack cycle (six runs or more read as a stack, PF3200) copies the plan and the
    // continued surfaces once before its attempt; no other cycle does.
    let before = stack.then(|| (plan.clone(), work.wide.clone()));
    let closed = collapse_runs(work, faces, (runs, stack, end), given, plan);
    match closed {
        Err(
            LocalError::Stopped
            | LocalError::Defect(
                LocalDefect::Curve(CurveError::Exhausted(_))
                | LocalDefect::Surface(SurfaceError::Exhausted(_)),
            )
            | LocalError::Boolean(_),
        ) => closed,
        Err(_) if stack => {
            if let Some((p, w)) = before {
                *plan = p;
                work.wide = w;
            }
            Err(DeleteUnsupported::NeighbourCount {
                faces: faces.to_vec(),
                count: k,
            }
            .into())
        }
        closed => closed,
    }
}

/// [`collapse`] on the runs of the cycle: `stack` where they read as a stack ([`stack_at`]).
fn collapse_runs(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    (runs, stack, end): (Vec<Run>, bool, Option<PlanarEnd>),
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let k = runs.len();
    // One face on both opposite runs of four (a flat or keyway across a shaft or bore, CO28):
    // the face closes round on itself, so the only closure is the fuse with itself.
    let wraps = k == 4
        && (0..2).any(|t| runs.get(t).map(|r| r.face) == runs.get(t + 2).map(|r| r.face))
        && runs.iter().map(|r| r.face).collect::<BTreeSet<_>>().len() == 3;
    let mut seen = BTreeSet::new();
    for r in &runs {
        if !seen.insert(r.face) && !wraps && !stack {
            return Err(DeleteUnsupported::RepeatedNeighbour { face: r.face }.into());
        }
        let s = body
            .face(r.face)
            .ok_or_else(|| absent(r.face.into()))?
            .surface();
        if !matches!(s, Surface::Nurbs(_)) && !is_analytic(s) {
            return Err(DeleteUnsupported::Surface { face: r.face }.into());
        }
    }
    // A NURBS neighbour is continued past its domain by its end pieces before its meets are
    // sought, as the pin's fillet removal does (module docs, "Continued neighbours").
    for r in &runs {
        continue_nurbs(work, r.face)?;
    }
    // The spoke at each junction, and no other edge off the gap inside a run.
    let off_gap = |v: VertexId| -> Result<Vec<EdgeId>, LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        Ok(vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect())
    };
    let mut spokes: Vec<(EdgeId, Curve)> = Vec::new();
    // A ridge junction's second line edge, which slides with the spoke, and the face the two
    // ridge edges bound.
    let mut riders: Vec<(EdgeId, Curve)> = Vec::new();
    let mut ridge_faces: BTreeSet<FaceId> = BTreeSet::new();
    // Junctions with two edges off the gap and no ridge: kept, for a corner closure.
    let mut kept = 0;
    // The last kept junction's run, and each spoke's junction (by run).
    let mut kept_at = 0;
    let mut spoke_at: Vec<usize> = Vec::new();
    // Vertices inside a run met by the run face's own seam alone (#23106: a cylinder's seam
    // on a rim round's rail, the round cut by a notch): carried up the seam to the new edge.
    let mut carried: Vec<Carry> = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        for (j, b) in r
            .bounds
            .iter()
            .enumerate()
            .take(r.bounds.len().saturating_sub(1))
        {
            match off_gap(b.to)?[..] {
                [] => {}
                [s] if k == 4 && work.fins(s).is_ok_and(|f| f == [r.face, r.face]) => {
                    carried.push(own_seam(body, i, j, b.to, s)?);
                }
                _ => return Err(junction_at(&carried, b.to)),
            }
        }
        let next = nth(&runs, (i + 1) % k)?.face;
        let off = off_gap(r.junction)?;
        let (s, ridge) = match off[..] {
            [s] => (s, None),
            [a, b] => match ridge(work, r.junction, [r.face, next], [a, b])? {
                Some((face, rider)) => (if rider == b { a } else { b }, Some((face, rider))),
                // Of four runs, one kept junction only (`kept_side`).
                None if k == 3 || (k == 4 && kept == 0) => {
                    kept += 1;
                    kept_at = i;
                    continue;
                }
                None => return Err(junction_at(&carried, r.junction)),
            },
            _ => return Err(junction_at(&carried, r.junction)),
        };
        let fins = work.fins(s)?;
        let pair = ridge.is_some()
            || (fins[0] == r.face && fins[1] == next)
            || (fins[1] == r.face && fins[0] == next);
        if let Some((face, rider)) = ridge {
            let e = body.edge(rider).ok_or_else(|| absent(rider.into()))?;
            let EdgeShape::Curve { curve, .. } = &e.geometry().shape else {
                return Err(junction_at(&carried, r.junction));
            };
            riders.push((rider, curve.clone()));
            ridge_faces.insert(face);
        }
        let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
            return Err(junction_at(&carried, r.junction));
        };
        // Round a wrapping face, one rim edge may be the spoke at both its ends.
        let again = spokes.iter().any(|(e, _)| *e == s) && !wraps && !stack;
        if !pair || again || !shared_ok(body, plan, s, r.junction)? {
            return Err(junction_at(&carried, r.junction));
        }
        spokes.push((s, curve.clone()));
        spoke_at.push(i);
    }
    // A carried seam closes only on a four-run edge with no ridge (on a fuse too: a slot
    // across a head, the wall's seam standing on its floor): anything else keeps the cause it
    // had.
    if let Some(c) = carried.first()
        && (kept > 0 || !riders.is_empty())
    {
        return Err(junction_at(&carried, c.vertex));
    }
    if kept == k && k == 3 {
        return corner(work, faces, &runs, given.0, plan);
    }
    // One kept junction of three, its two runs' faces already meeting there, and nothing
    // else on the gap but two spokes: the kept corner ([`kept_corner`]).
    let one_kept = k == 3 && kept == 1 && riders.is_empty() && carried.is_empty();
    // One kept junction of four likewise, the kept corner with a side edge (`kept_side`).
    let one_kept_of_four = k == 4 && kept == 1 && riders.is_empty() && carried.is_empty() && !wraps;
    if kept > 0 && !one_kept && !one_kept_of_four {
        let j = runs
            .iter()
            .find(|r| off_gap(r.junction).is_ok_and(|o| o.len() == 2))
            .map_or(nth(&runs, 0)?.junction, |r| r.junction);
        return Err(DeleteUnsupported::Junction { vertex: j }.into());
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let prior = placed(plan);
    for (e, curve) in &mut spokes {
        if let Some(on) = run_on(work, *e, curve, &corners)? {
            *curve = on;
        }
    }

    // One point for three runs or a common apex, opposite pairs for a ridge.
    let mut found: Vec<Candidate> = Vec::new();
    if stack {
        // Each stacked face is one surface with itself, and the caps are apart across the
        // stack: nothing meets; the stack fuses below ([`fuse_stack`]), on its spokes alone.
        if !riders.is_empty() || spokes.len() != k {
            return Err(DeleteUnsupported::NeighbourCount {
                faces: faces.to_vec(),
                count: k,
            }
            .into());
        }
    } else if wraps {
        // The repeated face is one surface with itself: nothing meets across it. The other
        // pair, two distinct faces, may close to an edge with the repeated face's rim run on
        // round to it (PF1796: a chamfer between a shaft flat's top and the shaft's wall at
        // both ends of the flat); where it does not, the repeated face fuses with itself
        // below (a flat across a shaft deleted).
        for t in 0..2 {
            if runs.get(t).map(|r| r.face) == runs.get(t + 2).map(|r| r.face) {
                continue;
            }
            if let Some(cand) = meet_edge(work, &runs, &spokes, &carried, &corners, t, &prior)? {
                found.push(cand);
            }
        }
    } else if one_kept {
        let junctions = (&spokes[..], &spoke_at[..]);
        if let Some(cand) = kept_corner(work, &runs, kept_at, junctions, &corners, &prior)? {
            found.push(cand);
        }
    } else if one_kept_of_four {
        let junctions = (&spokes[..], &spoke_at[..]);
        for mirror in [false, true] {
            let at = (kept_at, mirror);
            if let Some(cand) = kept_side(work, &runs, at, junctions, &corners, &prior)? {
                found.push(cand);
            }
        }
        // Where it does not close so, main's refusal stands.
        if found.is_empty() {
            return Err(DeleteUnsupported::Junction {
                vertex: nth(&runs, kept_at)?.junction,
            }
            .into());
        }
    } else if k == 3 || matches!(end, Some(PlanarEnd::Apex)) {
        if let Some(cand) = meet_point(work, &runs, &spokes, &corners, &prior)? {
            found.push(cand);
        }
    } else {
        for t in 0..2 {
            if matches!(end, Some(PlanarEnd::Ridge(pick)) if t != pick) {
                continue;
            }
            match meet_edge(work, &runs, &spokes, &carried, &corners, t, &prior) {
                Ok(Some(cand)) => found.push(cand),
                Ok(None) => {}
                Err(LocalError::Unsupported(_) | LocalError::Refused(_)) if !carried.is_empty() => {
                    found.clear();
                    break;
                }
                Err(e) => return Err(e),
            }
        }
    }
    if let Some(c) = carried.first()
        && found.len() != 1
        && !wraps
    {
        return Err(junction_at(&carried, c.vertex));
    }
    let cand = match found.len() {
        0 => {
            let near = (&spokes[..], &carried[..], &corners);
            return fuse_pair(work, faces, &runs, near, given.0, plan)?.ok_or_else(|| {
                carried
                    .first()
                    .map_or_else(refuse, |c| junction_at(&carried, c.vertex))
            });
        }
        1 => found.remove(0),
        2 if k == 4 && !stack && !wraps && kept == 0 && riders.is_empty() && carried.is_empty() => {
            match met_first(work, &runs, &spokes, &found)? {
                Some(i) => found.swap_remove(i),
                None => {
                    return Err(DeleteUnsupported::Ambiguous {
                        faces: faces.to_vec(),
                    }
                    .into());
                }
            }
        }
        _ => {
            return Err(DeleteUnsupported::Ambiguous {
                faces: faces.to_vec(),
            }
            .into());
        }
    };

    // Into the plan.
    let mut patch = work
        .held
        .hull(cand.places.values().copied())
        .ok_or(LocalDefect::NoBox)?;
    for (j, s) in &cand.survivor {
        if j != s {
            plan.merges.insert(*j, *s);
        }
    }
    for (v, p) in &cand.places {
        plan.points.insert(*v, *p);
    }
    let mut cand = cand;
    // Each spoke's added parts: how far its two faces grow along it.
    let mut grown: Vec<(EdgeId, Curve, f64, f64)> = Vec::new();
    if !riders.is_empty() {
        let moved: BTreeMap<VertexId, Point3> = cand
            .survivor
            .iter()
            .filter_map(|(j, s)| cand.places.get(s).map(|p| (*j, *p)))
            .collect();
        let Some(ridden) = extend(work, &riders, &moved, &prior)? else {
            return Err(refuse());
        };
        cand.spokes.extend(ridden);
        plan.ridges.extend(ridge_faces.iter().copied());
        plan.touched.extend(ridge_faces.iter().copied());
    }
    for (e, (curve, ivl)) in cand.spokes {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: own,
            interval: old,
        } = &edge.geometry().shape
        else {
            return Err(absent(e.into()));
        };
        // A spoke run on along another curve ([`run_on`]): its old run read on that curve,
        // between the feet of its old ends.
        let old = &if *own == curve {
            *old
        } else {
            let a = work.foot_on(&curve, own.point(old.min()))?.foot().at;
            let b = work.foot_on(&curve, own.point(old.max()))?.foot().at;
            let m = work.foot_on(&curve, own.point(old.mid()))?.foot().at;
            let (lo, hi) = run_holding(&curve, a, b, m, work.tol);
            Extent1d::new(lo, hi).ok_or(LocalDefect::Boundary)?
        };
        // The part added to the spoke, with the new interval taken in the old one's period
        // (a closed spoke's new interval may come a whole turn on: a quarter turn's cap
        // meeting a torus).
        let near = match curve.domain().period() {
            Some(per) => {
                let turns = ((old.mid() - ivl.mid()) / per).round();
                Extent1d::new(ivl.min() + turns * per, ivl.max() + turns * per).unwrap_or(ivl)
            }
            None => ivl,
        };
        for (lo, hi, part) in growth(work, &curve, near, *old)? {
            patch = patch.union(part);
            grown.push((e, curve.clone(), lo, hi));
        }
        plan.spokes.insert(e, (curve, ivl));
    }
    collapse_reach(work, faces, &runs, &grown, &cand.edges, given.0)?;
    if one_kept || one_kept_of_four {
        // The faces at the kept junction, met only there.
        let v = nth(&runs, kept_at)?.junction;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        for e in vx.edges() {
            for f in e.fins() {
                if !faces.contains(&f.face) && !runs.iter().any(|x| x.face == f.face) {
                    plan.ridges.insert(f.face);
                }
            }
        }
    }
    for r in &runs {
        plan.touched.insert(r.face);
        if let Some(x) = work.wide.get(&r.face) {
            plan.wide.insert(r.face, x.clone());
        }
        for b in &r.bounds {
            let ed = plan.edits.entry((r.face, b.lp)).or_default();
            ed.out.insert(b.pos);
        }
    }
    for new in &cand.edges {
        patch = patch.union(new.write(work.held, &runs, plan)?);
    }
    Ok(patch)
}

/// A collapse's growth against the reach given its neighbours (`PT39`): each run face with a
/// reach grows over its spokes' added parts and the new edge between its runs, and must keep
/// each point of them within its reach of the edges it had ([`farthest`], its whole old
/// boundary, PF1527): a distance in space, from the old edges rather than the whole old face,
/// so never less than the face's own growth. Where one does not, [`DeleteRefusal::InsufficientReach`] names every run face with
/// a reach, each with an upper bound of how far it grows (its own reach where that is enough).
fn collapse_reach(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    grown: &[(EdgeId, Curve, f64, f64)],
    edges: &[NewEdge],
    reach: &BTreeMap<FaceId, Length>,
) -> Result<(), LocalError> {
    if !runs.iter().any(|r| reach.contains_key(&r.face)) {
        return Ok(());
    }
    let mut each = Vec::with_capacity(runs.len());
    for (i, r) in runs.iter().enumerate() {
        let mut pieces: Vec<(Curve, f64, f64)> = Vec::new();
        for (e, curve, lo, hi) in grown {
            if work.fins(*e)?.contains(&r.face) {
                pieces.push((curve.clone(), *lo, *hi));
            }
        }
        for ne in edges.iter().filter(|ne| ne.runs.contains(&i)) {
            for cut in &ne.cuts {
                pieces.push((ne.curve.clone(), cut.ivl.min(), cut.ivl.max()));
            }
        }
        each.push((r.face, face_curves(work.body, r.face)?, pieces));
    }
    grown_reach(work, faces, &each, reach)
}

/// A face, the old edges it grows from (each curve with its interval: the face's whole old
/// boundary, [`face_curves`]), and the parts it grows to (each curve between two parameters):
/// what [`grown_reach`] measures.
type Grown = (FaceId, Vec<(Curve, Extent1d)>, Vec<(Curve, f64, f64)>);

/// The curves of every edge face `f`'s loops use in `body`, each with its interval (a
/// collapsed edge has none).
fn face_curves(body: &Brep, f: FaceId) -> Result<Vec<(Curve, Extent1d)>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let mut old: Vec<(Curve, Extent1d)> = Vec::new();
    let mut seen = BTreeSet::new();
    for u in face.uses() {
        let e = u.record().edge;
        if !seen.insert(e) {
            continue;
        }
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        if let EdgeShape::Curve {
            curve, interval, ..
        } = &edge.geometry().shape
        {
            old.push((curve.clone(), *interval));
        }
    }
    Ok(old)
}

/// The curves of the edges `bounds` run on, each with its interval.
fn bound_curves(body: &Brep, bounds: &[Bound]) -> Result<Vec<(Curve, Extent1d)>, LocalError> {
    let mut old = Vec::with_capacity(bounds.len());
    for b in bounds {
        let u = bound_use(body, b)?;
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        if let EdgeShape::Curve {
            curve, interval, ..
        } = &e.geometry().shape
        {
            old.push((curve.clone(), *interval));
        }
    }
    Ok(old)
}

/// [`DeleteRefusal::InsufficientReach`] when a face of `each` given a reach grows beyond it:
/// each entry is a face, the old edges it grows from, and the parts it grows to ([`farthest`]).
/// The old edges are the face's whole old boundary ([`face_curves`]), each over its own
/// interval (PF1527: the gap edges alone leave out a hole's mouth the face also grows from,
/// and an edge read past its ends is nearer than the face is).
/// The refusal names every face given a reach, sorted, with what it would need.
fn grown_reach(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    each: &[Grown],
    reach: &BTreeMap<FaceId, Length>,
) -> Result<(), LocalError> {
    let mut supports = Vec::new();
    let mut short = false;
    for (face, old, pieces) in each {
        let Some(&available) = reach.get(face) else {
            continue;
        };
        let need = farthest(work, pieces, old, available.mm())?;
        short |= need.is_some();
        supports.push(SupportReach {
            face: *face,
            available: Some(available),
            sufficient: need.map_or(available, Length::from_mm),
        });
    }
    if !short {
        return Ok(());
    }
    supports.sort_by_key(|s| s.face);
    Err(DeleteRefusal::InsufficientReach {
        faces: faces.to_vec(),
        supports,
    }
    .into())
}

/// How far the points of `pieces` (each a curve between two parameters) lie from the nearest
/// of the curve runs `old`, against `cap`: `None` when every point is within `cap` to the
/// intersection tolerance, else an upper bound of the farthest, within the tolerance of it.
/// Each run is read over its own interval only ([`Curve::foot_within`]: a foot past a run's
/// ends is the nearer end, exact on a line or circle, from above on another kind).
///
/// Branch and bound on the pieces' parameters: a span's middle point gives its distance
/// exactly (the certified foot on each old run, [`Curve::invert_within`]), and every point of
/// the span lies within its box's diagonal of that point, so the distance plus the diagonal
/// bounds the span. The span with the greatest bound is halved until the bounds decide; a
/// span whose box is within the tolerance is not halved (its bound is its middle's distance).
/// A straight piece against a straight run is bounded by its ends instead (distance to a
/// convex set is convex along a line), so a piece that keeps its distance, as a collapse's new
/// edge beside the old one does, is decided at once rather than halved to the tolerance. Any
/// piece is also bounded to second order about its middle (the squared distance less the
/// squared norm is concave), so one that keeps its distance on a curve, as a ring beside the
/// rail it grew from, is halved only to the square root of the tolerance.
///
/// [`Curve::invert_within`]: scx_curve::Curve::invert_within
/// [`Curve::foot_within`]: scx_curve::Curve::foot_within
fn farthest(
    work: &mut Work<'_, '_>,
    pieces: &[(Curve, f64, f64)],
    old: &[(Curve, Extent1d)],
    cap: f64,
) -> Result<Option<f64>, LocalError> {
    struct Span {
        piece: usize,
        lo: f64,
        hi: f64,
        far: f64,
        bound: f64,
        whole: bool,
    }
    let tol = work.tol;
    // The distance from `p` to each old run, in `old`'s order, with its foot.
    let feet = |work: &mut Work<'_, '_>, p: Point3| {
        let mut d = Vec::with_capacity(old.len());
        for (c, ivl) in old {
            work.calls += 1;
            // Bounded to the edge's own stretch: a foot past its ends is its nearer end
            // (PF1527; an unbounded foot read a skewed notch's cap as nearer than it is).
            let inv = work.foot_within(c, p, Some(ivl))?;
            let foot = c.foot_within(ivl, p, inv);
            d.push((foot.distance, foot.point));
        }
        Ok::<_, LocalError>(d)
    };
    let nearest = |d: &[(f64, Point3)]| d.iter().map(|x| x.0).fold(f64::INFINITY, f64::min);
    let straight = old.iter().any(|(c, _)| matches!(c, Curve::Line(_)));
    let span = |work: &mut Work<'_, '_>, piece: usize, lo: f64, hi: f64| {
        let (curve, _, _) = nth(pieces, piece)?;
        let mid = 0.5 * (lo + hi);
        let p = curve.point(mid);
        let at_mid = feet(work, p)?;
        let mut far = nearest(&at_mid);
        let Some(&(_, q)) = at_mid.iter().find(|x| x.0 == far) else {
            return Err::<Span, LocalError>(LocalDefect::Boundary.into());
        };
        let size = enclose(curve, lo, hi)?.size().length();
        // The squared distance less the squared norm is concave (the distance to any set), so
        // over the span, `h` either side of the middle, with the curve's speed at most `v` and
        // its second derivative at most `a`, the squared distance is at most
        // `far^2 + 2 |(p - q).C'(mid)| h + (far a + v^2) h^2`: second order where the
        // distance keeps still, as a ring beside a ring.
        let jet = curve.enclose_derivs_over::<2>(Ivl::new(lo, hi));
        let mag = |v: &Vec3<Ivl>| {
            let [x, y, z] = [v.x.mag(), v.y.mag(), v.z.mag()];
            (x * x + y * y + z * z).sqrt()
        };
        let (v, a) = (mag(&jet.d[0]), mag(&jet.d[1]));
        let slope = (p - q).dot(curve.jet::<1>(mid, Approach::Above).d[0]).abs();
        let h = 0.5 * (hi - lo);
        let second = (far * far + 2.0 * slope * h + (far * a + v * v) * h * h).sqrt();
        let mut bound = if second.is_finite() {
            (far + size).min(second)
        } else {
            far + size
        };
        // A line's distance to a straight run (a convex set) is convex along it, so the
        // greater of its ends' distances to any one straight run bounds the span.
        if straight && matches!(curve, Curve::Line(_)) {
            let a = feet(work, curve.point(lo))?;
            let b = feet(work, curve.point(hi))?;
            far = far.max(nearest(&a)).max(nearest(&b));
            let ends = old
                .iter()
                .zip(a.iter().zip(&b))
                .filter(|((c, _), _)| matches!(c, Curve::Line(_)))
                .map(|(_, (x, y))| x.0.max(y.0))
                .fold(f64::INFINITY, f64::min);
            bound = bound.min(ends);
        }
        let tiny = size <= tol || !(lo < mid && mid < hi);
        if tiny {
            bound = far;
        }
        Ok(Span {
            piece,
            lo,
            hi,
            far,
            bound,
            whole: tiny || bound - far <= tol,
        })
    };
    let mut open = Vec::with_capacity(pieces.len());
    for (i, (_, lo, hi)) in pieces.iter().enumerate() {
        open.push(span(work, i, *lo, *hi)?);
    }
    let mut least = 0.0_f64;
    loop {
        work.stop.check().map_err(|_| LocalError::Stopped)?;
        least = open.iter().fold(least, |m, s| m.max(s.far));
        let Some((at, worst)) = open
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.bound.total_cmp(&b.1.bound))
        else {
            return Ok(None);
        };
        let top = worst.bound;
        if least > cap + tol {
            if top - least <= tol || worst.whole {
                return Ok(Some(top));
            }
        } else if top <= cap + tol || worst.whole {
            return Ok(None);
        }
        let s = open.swap_remove(at);
        let mid = 0.5 * (s.lo + s.hi);
        open.push(span(work, s.piece, s.lo, mid)?);
        open.push(span(work, s.piece, mid, s.hi)?);
    }
}

/// A round strip deleted with its ball corners ([`round_junction`]; the pin's
/// `remove_round_junction`, `solidcore-ops/src/trim.rs`, which extends the neighbours into the
/// one boundary loop): the cycle runs `[A, X1, Y1, B, X2, Y2]`, `A` and `B` the planes the strip
/// rolls on, `Xi` and `Yi` the other strips at corner `i`. `A` and `B` meet on a new edge
/// between points `P1` and `P2`, where the rails of `X1` on `A` and of `Y1` on `B` run on to
/// cross; at each corner `Xi` and `Yi` meet on a new edge from their shared corner vertex to
/// `Pi`, the rails run on to `Pi`, and the corner's two vertices on `A` and `B` merge there.
/// `None` for any other gap.
fn round_ends(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let kind = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let balls = faces
        .iter()
        .filter(|&&f| matches!(kind(f), Some(Surface::Sphere(_))))
        .count();
    if faces.len() != 3 || balls != 2 {
        return Ok(None);
    }
    let Some(runs) = runs_of(c) else {
        return Ok(None);
    };
    let plane = |r: &Run| matches!(kind(r.face), Some(Surface::Plane(_)));
    let cyl = |r: &Run| matches!(kind(r.face), Some(Surface::Cylinder(_)));
    if runs.len() != 6 || runs.iter().any(|r| r.bounds.len() != 1) {
        return Ok(None);
    }
    let Some(t) = (0..3).find(|&t| {
        (0..6).all(|i| {
            runs.get((t + i) % 6).is_some_and(|r| {
                if i.is_multiple_of(3) {
                    plane(r)
                } else {
                    cyl(r)
                }
            })
        })
    }) else {
        return Ok(None);
    };
    let r = |i: usize| nth(&runs, (t + i) % 6);
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // The one edge off the gap at `v`, between faces `p` and `q`.
    let rail = |v: VertexId, p: FaceId, q: FaceId| -> Result<(EdgeId, Curve), LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let off: Vec<_> = vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .collect();
        let [e] = off[..] else {
            return Err(DeleteUnsupported::Junction { vertex: v }.into());
        };
        let fins: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        let EdgeShape::Curve { curve, .. } = &e.geometry().shape else {
            return Err(DeleteUnsupported::Junction { vertex: v }.into());
        };
        if fins != BTreeSet::from([p, q]) {
            return Err(DeleteUnsupported::Junction { vertex: v }.into());
        }
        Ok((e.id(), curve.clone()))
    };
    let corners = work.work_box(&BTreeSet::new())?;
    let prior = placed(plan);
    let mut rails = Vec::with_capacity(4);
    let mut moved = BTreeMap::new();
    // Per corner: P, survivor, the X/Y meeting vertex.
    let mut ends = Vec::with_capacity(2);
    for e in [0, 3] {
        let (a, x, y, b) = (r(e)?.face, r(e + 1)?.face, r(e + 2)?.face, r(e + 3)?.face);
        let (va, vc, vb) = (r(e)?.junction, r(e + 1)?.junction, r(e + 2)?.junction);
        let (ra, rb) = (rail(va, a, x)?, rail(vb, y, b)?);
        let sb = work.surface_of(b)?.clone();
        let Some(p) = work.hit(&ra.1, &sb, point(va)?, &corners)? else {
            return Err(refuse());
        };
        if rb.1.invert(p, None)?.foot().distance > tol {
            return Err(refuse());
        }
        rails.push(ra);
        rails.push(rb);
        moved.insert(va, p);
        moved.insert(vb, p);
        ends.push((p, va.min(vb), [va, vb], vc));
    }
    let Some(spokes) = extend(work, &rails, &moved, &prior)? else {
        return Err(refuse());
    };
    // The new edges: A with B from P2 to P1 (forward on A), and Xi with Yi from Pi to the
    // corner vertex (forward on Xi).
    let [(p1, s1, _, _), (p2, s2, _, _)] = ends[..] else {
        return Err(LocalDefect::Boundary.into());
    };
    let mut made: Vec<(Curve, Extent1d, [VertexId; 2], usize, usize)> = Vec::with_capacity(3);
    let mut new_edge = |work: &mut Work<'_, '_>,
                        i: usize,
                        from: Point3,
                        to: Point3,
                        ends: [VertexId; 2]|
     -> Result<(), LocalError> {
        let (ri, rj) = (r(i)?, r(i + 1 + usize::from(i.is_multiple_of(3)) * 2)?);
        let ge = gap_edge(body, ri)?;
        let NewCurve::Pieces(pieces, _) = work.section(ge, ri.face, rj.face, &corners)? else {
            return Err(refuse());
        };
        let near = run_mid(body, ri)?;
        let on = |c: &Curve, q: Point3| c.invert(q, None).is_ok_and(|i| i.foot().distance <= tol);
        // The section may give one curve more than once (each sense of a conic); arcs of
        // one point set agree, and two different arcs as near `near` are ambiguous.
        let mut best: Option<(f64, Point3, Curve, Extent1d)> = None;
        let mut tie = false;
        for pc in &pieces {
            if !(on(&pc.curve, from) && on(&pc.curve, to)) {
                continue;
            }
            if i.is_multiple_of(3) && pc.contact == Contact::Tangent {
                return Err(DeleteUnsupported::TangentMeet { edge: ge }.into());
            }
            let Some((curve, ivl)) = arc(work, &pc.curve, from, to, near)? else {
                continue;
            };
            let mid = curve.point(0.5 * (ivl.min() + ivl.max()));
            let d = mid.distance(near);
            match &best {
                Some((_, bm, ..)) if mid.distance(*bm) <= tol => {}
                Some((bd, ..)) if (d - bd).abs() <= tol => tie = true,
                Some((bd, ..)) if d > *bd => {}
                _ => {
                    tie = false;
                    best = Some((d, mid, curve, ivl));
                }
            }
        }
        if tie {
            return Err(DeleteUnsupported::Ambiguous {
                faces: faces.to_vec(),
            }
            .into());
        }
        let Some((_, _, curve, ivl)) = best else {
            return Err(refuse());
        };
        made.push((
            curve,
            ivl,
            ends,
            (t + i) % 6,
            (t + i + 1 + usize::from(i.is_multiple_of(3)) * 2) % 6,
        ));
        Ok(())
    };
    new_edge(work, 0, p2, p1, [s2, s1])?;
    for (k, e) in [0, 3].into_iter().enumerate() {
        let (p, s, _, vc) = *nth(&ends, k)?;
        new_edge(work, e + 1, p, point(vc)?, [s, vc])?;
    }
    // Each rail's added parts, and each run's face against the reach: it grows over its
    // rails' added parts and to the new edges it takes.
    let mut grown = Vec::new();
    for (e, (curve, ivl)) in &spokes {
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        let EdgeShape::Curve { interval: old, .. } = &edge.geometry().shape else {
            return Err(absent((*e).into()));
        };
        for (lo, hi, part) in growth(work, curve, *ivl, *old)? {
            grown.push((*e, curve.clone(), lo, hi, part));
        }
    }
    if runs.iter().any(|r| reach.contains_key(&r.face)) {
        let mut each = Vec::with_capacity(runs.len());
        for (k, run) in runs.iter().enumerate() {
            let mut pieces = Vec::new();
            for (e, curve, lo, hi, _) in &grown {
                if work.fins(*e)?.contains(&run.face) {
                    pieces.push((curve.clone(), *lo, *hi));
                }
            }
            for (curve, ivl, _, fwd, rev) in &made {
                if *fwd == k || *rev == k {
                    pieces.push((curve.clone(), ivl.min(), ivl.max()));
                }
            }
            each.push((run.face, face_curves(body, run.face)?, pieces));
        }
        grown_reach(work, faces, &each, reach)?;
    }

    // Into the plan.
    let mut patch = work.held.hull([p1, p2]).ok_or(LocalDefect::NoBox)?;
    for (p, s, vs, vc) in &ends {
        for v in vs {
            if v != s {
                plan.merges.insert(*v, *s);
            }
        }
        plan.points.insert(*s, *p);
        // The faces that meet the corner only at its kept vertex keep their loops.
        let vx = body.vertex(*vc).ok_or_else(|| absent((*vc).into()))?;
        for e in vx.edges() {
            for f in e.fins() {
                if !gone.contains(&f.face) && !runs.iter().any(|r| r.face == f.face) {
                    plan.ridges.insert(f.face);
                }
            }
        }
    }
    for (.., part) in grown {
        patch = patch.union(part);
    }
    plan.spokes.extend(spokes);
    for r in &runs {
        plan.touched.insert(r.face);
        for b in &r.bounds {
            plan.edits
                .entry((r.face, b.lp))
                .or_default()
                .out
                .insert(b.pos);
        }
    }
    for (curve, ivl, ends, fwd, rev) in made {
        patch = patch.union(work.held.curve(&curve, ivl.min(), ivl.max())?);
        let idx = plan.edges.len();
        plan.edges.push((curve, ivl, ends));
        for (run, sense) in [(fwd, Sense::Forward), (rev, Sense::Reversed)] {
            let b0 = *nth(&nth(&runs, run)?.bounds, 0)?;
            plan.edits
                .entry((b0.face, b0.lp))
                .or_default()
                .new
                .entry(b0.pos)
                .or_default()
                .push((Ins::New(idx), sense));
        }
    }
    Ok(Some(patch))
}

/// A ridge junction (the pin's kernel `delete_faces`: three or more planes kept at a gap
/// vertex that all run through one line slide it along that line, `crates/kernel/src/
/// delete_face.rs`): the junction `v` between runs on faces `runs` has two edges off the gap,
/// both lines on one line, one between `runs[0]` and a plane `S`, the other between `runs[1]`
/// and `S`, with `v` between them on the line. Both runs' surfaces are planes holding the
/// line. The junction then slides along the line, as along a spoke between the runs: the
/// first edge is the spoke, the second rides with it. Returns `S` and the rider.
fn ridge(
    work: &mut Work<'_, '_>,
    v: VertexId,
    runs: [FaceId; 2],
    edges: [EdgeId; 2],
) -> Result<Option<(FaceId, EdgeId)>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let line_of = |e: EdgeId| -> Option<scx_curve::Line> {
        match &body.edge(e)?.geometry().shape {
            EdgeShape::Curve {
                curve: Curve::Line(l),
                ..
            } => Some(*l),
            _ => None,
        }
    };
    let (Some(la), Some(lb)) = (line_of(edges[0]), line_of(edges[1])) else {
        return Ok(None);
    };
    // One line: each edge's far end on the other's line, and the vertex between them.
    let far = |e: EdgeId| -> Option<Point3> {
        let g = body.edge(e)?.geometry();
        let other = if g.ends[0] == v { g.ends[1] } else { g.ends[0] };
        Some(body.vertex(other)?.point())
    };
    let (Some(pa), Some(pb)) = (far(edges[0]), far(edges[1])) else {
        return Ok(None);
    };
    let at = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
    let on = |l: &scx_curve::Line, p: Point3| -> Result<bool, LocalError> {
        let c = Curve::Line(*l);
        Ok(c.invert(p, None)?.foot().distance <= tol)
    };
    if !on(&la, pb)? || !on(&lb, pa)? || (pa - at).dot(pb - at) >= 0.0 {
        return Ok(None);
    }
    let fa = work.fins(edges[0])?.to_vec();
    let fb = work.fins(edges[1])?.to_vec();
    let third = |fs: &[FaceId], run: FaceId| -> Option<FaceId> {
        match fs {
            [x, y] if *x == run => Some(*y),
            [x, y] if *y == run => Some(*x),
            _ => None,
        }
    };
    let (rider, s) = match (third(&fa, runs[0]), third(&fb, runs[1])) {
        (Some(s), Some(t)) if s == t => (edges[1], s),
        _ => match (third(&fa, runs[1]), third(&fb, runs[0])) {
            (Some(s), Some(t)) if s == t => (edges[0], s),
            _ => return Ok(None),
        },
    };
    let planar = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    if !planar(s) || !planar(runs[0]) || !planar(runs[1]) {
        return Ok(None);
    }
    // Every plane holds the line: the far ends and the vertex lie on all three.
    for f in [s, runs[0], runs[1]] {
        let surface = work.surface_of(f)?.clone();
        for p in [pa, pb, at] {
            if work.foot(&surface, p)?.1 > tol {
                return Ok(None);
            }
        }
    }
    Ok(Some((s, rider)))
}

/// A corner closure (the pin's `remove_round_junction`, `crates/kernel/src/delete_face.rs`:
/// a ball corner's rounds extended until they meet, by ExtendSurface): three runs, every
/// junction kept with its two edges off the gap. The runs' surfaces meet at one point `T`
/// (the one nearest the junctions' centroid), and each junction takes a new edge to `T` on
/// the section of its two runs' surfaces; each run's face takes the two new edges at its
/// ends in place of its run. Faces at the junctions keep their loops.
fn corner(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let corners = work.work_box(&BTreeSet::new())?;
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let mut js = Vec::with_capacity(3);
    for r in runs {
        js.push(point(r.junction)?);
    }
    let centroid = Point3::new(
        js.iter().map(|p| p.x).sum::<f64>() / 3.0,
        js.iter().map(|p| p.y).sum::<f64>() / 3.0,
        js.iter().map(|p| p.z).sum::<f64>() / 3.0,
    );
    // Each junction's section pieces through it.
    let mut through: Vec<Vec<Curve>> = Vec::with_capacity(3);
    for i in 0..3 {
        let (r, n) = (nth(runs, i)?, nth(runs, (i + 1) % 3)?);
        let j = *nth(&js, i)?;
        let NewCurve::Pieces(pieces, _) =
            work.section(gap_edge(body, r)?, r.face, n.face, &corners)?
        else {
            return Err(refuse());
        };
        let mut on = Vec::new();
        for pc in pieces {
            if pc.contact != Contact::Tangent && pc.curve.invert(j, None)?.foot().distance <= tol {
                on.push(pc.curve);
            }
        }
        through.push(on);
    }
    // T: junction 0's pieces hit by the third surface, nearest the centroid.
    let s2 = work.surface_of(nth(runs, 2)?.face)?.clone();
    let mut best: Option<(f64, Point3)> = None;
    let mut tie = false;
    for c in nth(&through, 0)?.clone() {
        let Some(t) = work.hit_toward(&c, &s2, *nth(&js, 0)?, Some(centroid), &corners)? else {
            continue;
        };
        let d = t.distance(centroid);
        match best {
            Some((bd, bt)) if (d - bd).abs() <= tol && bt.distance(t) > tol => tie = true,
            Some((bd, _)) if d >= bd => {}
            _ => {
                tie = false;
                best = Some((d, t));
            }
        }
    }
    let Some((_, t)) = best else {
        return Err(refuse());
    };
    if tie {
        return Err(DeleteUnsupported::Ambiguous {
            faces: faces.to_vec(),
        }
        .into());
    }
    for r in runs {
        let s = work.surface_of(r.face)?.clone();
        if work.foot(&s, t)?.1 > tol {
            return Err(refuse());
        }
    }
    // Each junction's new edge to T.
    let mut patch = work.held.hull([t]).ok_or(LocalDefect::NoBox)?;
    let mut made = Vec::with_capacity(3);
    for i in 0..3 {
        let j = *nth(&js, i)?;
        if j.distance(t) <= tol {
            return Err(refuse());
        }
        let mid = Point3::new(0.5 * (j.x + t.x), 0.5 * (j.y + t.y), 0.5 * (j.z + t.z));
        let mut found = None;
        for c in nth(&through, i)? {
            if c.invert(t, None)?.foot().distance > tol {
                continue;
            }
            if let Some(a) = arc(work, c, j, t, mid)? {
                found = Some(a);
                break;
            }
        }
        let Some((curve, ivl)) = found else {
            return Err(refuse());
        };
        patch = patch.union(work.held.curve(&curve, ivl.min(), ivl.max())?);
        let idx = plan.edges.len();
        let v = nth(runs, i)?.junction;
        plan.edges.push((curve, ivl, [v, v]));
        made.push(idx);
    }
    // Each run's face grows from its run to the new edges at its ends.
    let mut each = Vec::with_capacity(3);
    for (i, r) in runs.iter().enumerate() {
        let mut pieces = Vec::with_capacity(2);
        for idx in [*nth(&made, (i + 2) % 3)?, *nth(&made, i)?] {
            let (c, ivl, _) = nth(&plan.edges, idx)?;
            pieces.push((c.clone(), ivl.min(), ivl.max()));
        }
        each.push((r.face, face_curves(body, r.face)?, pieces));
    }
    grown_reach(work, faces, &each, reach)?;
    plan.fresh
        .push((t, made.iter().map(|&idx| (idx, 1)).collect()));
    for (i, r) in runs.iter().enumerate() {
        plan.touched.insert(r.face);
        let b0 = *nth(&r.bounds, 0)?;
        let ed = plan.edits.entry((r.face, b0.lp)).or_default();
        for b in &r.bounds {
            ed.out.insert(b.pos);
        }
        let (before, after) = (*nth(&made, (i + 2) % 3)?, *nth(&made, i)?);
        let at = ed.new.entry(b0.pos).or_default();
        at.push((Ins::New(before), Sense::Forward));
        at.push((Ins::New(after), Sense::Reversed));
        // The faces at the junction, met only there.
        let vx = body
            .vertex(r.junction)
            .ok_or_else(|| absent(r.junction.into()))?;
        for e in vx.edges() {
            for f in e.fins() {
                if !faces.contains(&f.face) && !runs.iter().any(|x| x.face == f.face) {
                    plan.ridges.insert(f.face);
                }
            }
        }
    }
    Ok(patch)
}

/// A band's closure found, before it goes into the plan.
struct BandPlan {
    /// The cap and its bounds taken out (a whole loop, or its run).
    cap: (FaceId, Vec<Bound>),
    /// Every run's face and bounds taken out (the sides' and the ends').
    out: Vec<(FaceId, Vec<Bound>)>,
    /// Each side's first bound and its new edge: curve, interval, ends.
    sides: Vec<(Bound, Curve, Extent1d, [VertexId; 2])>,
    merges: BTreeMap<VertexId, VertexId>,
    places: BTreeMap<VertexId, Point3>,
    spokes: Extended,
}

/// Plans a band's closure (LO14): a strip of deleted faces between one cap face and a chain
/// of sides, as a rim round's rounds between a top and the walls. Two forms:
///
/// - **Closed.** Two cycles: the cap's whole loop, and the sides' cycle of `k >= 2` runs
///   with one spoke at each junction. Each spoke runs on to the cap's surface; each side
///   meets the cap on the closed-form section between its two junctions' points, and the cap's
///   loop becomes those edges.
/// - **Open.** One cycle of runs `[cap, end, side_1 .. side_k, end]`, `k >= 2`: as closed,
///   and at each end the end's two junctions merge where the spoke on the cap's side meets
///   the end side's surface (on the other spoke too), as a three-run collapse. `side_k` may be
///   `side_1` again, a plane a notch cuts (PF735), where the two new edges keep apart on their
///   line ([`follows`]).
///
/// `None` when the gap is not such a band or a meet is missing; every rotation of an open
/// cycle is tried and exactly one must close ([`DeleteUnsupported::Ambiguous`] otherwise).
fn band(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Vec<Extent3d>>, LocalError> {
    let body = work.body;
    let found = match cycles {
        [c0, c1] => {
            let on_one = |c: &[Bound]| {
                c.first()
                    .is_some_and(|b| c.iter().all(|x| x.face == b.face))
            };
            let (cap, sides) = match (on_one(c0), on_one(c1)) {
                (true, false) => (c0, c1),
                (false, true) => (c1, c0),
                _ => return Ok(None),
            };
            let Some(runs) = runs_of(sides) else {
                return Ok(None);
            };
            band_try(work, faces, &runs, Some(cap), plan)?
        }
        [c] => {
            let Some(runs) = runs_of(c) else {
                return Ok(None);
            };
            let n = runs.len();
            let mut hits = Vec::new();
            for t in 0..n {
                let mut rot: Vec<Run> = Vec::with_capacity(n);
                for i in 0..n {
                    let r = nth(&runs, (t + i) % n)?;
                    rot.push(Run {
                        face: r.face,
                        bounds: r.bounds.clone(),
                        junction: r.junction,
                    });
                }
                if let Some(f) = band_try(work, faces, &rot, None, plan)? {
                    hits.push(f);
                }
            }
            if hits.len() > 1 {
                return Err(DeleteUnsupported::Ambiguous {
                    faces: faces.to_vec(),
                }
                .into());
            }
            hits.pop()
        }
        _ => None,
    };
    let Some(found) = found else {
        return Ok(None);
    };
    // Each spoke's added parts, and each face's growth against the reach: a face grows over
    // the added parts of its spokes and to the new edges it takes (a side its own, the cap
    // every side's).
    let mut grown = Vec::new();
    for (e, (curve, ivl)) in &found.spokes {
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        let EdgeShape::Curve { interval: old, .. } = &edge.geometry().shape else {
            return Err(absent((*e).into()));
        };
        for (lo, hi, part) in growth(work, curve, *ivl, *old)? {
            grown.push((*e, curve.clone(), lo, hi, part));
        }
    }
    if found
        .out
        .iter()
        .chain([&found.cap])
        .any(|(f, _)| reach.contains_key(f))
    {
        let mut each = Vec::with_capacity(found.out.len() + 1);
        for (face, _) in found.out.iter().chain([&found.cap]) {
            let mut pieces = Vec::new();
            for (e, curve, lo, hi, _) in &grown {
                if work.fins(*e)?.contains(face) {
                    pieces.push((curve.clone(), *lo, *hi));
                }
            }
            for (b0, curve, ivl, _) in &found.sides {
                if b0.face == *face || found.cap.0 == *face {
                    pieces.push((curve.clone(), ivl.min(), ivl.max()));
                }
            }
            each.push((*face, face_curves(body, *face)?, pieces));
        }
        grown_reach(work, faces, &each, reach)?;
    }
    // Into the plan.
    let mut parts = Vec::new();
    for (v, p) in &found.places {
        parts.extend(work.held.hull([*p]));
        plan.points.insert(*v, *p);
    }
    plan.merges
        .extend(found.merges.iter().map(|(a, b)| (*a, *b)));
    parts.extend(grown.into_iter().map(|(.., b)| b));
    plan.spokes.extend(found.spokes);
    for (face, bounds) in found.out.iter().chain([&found.cap]) {
        plan.touched.insert(*face);
        if let Some(x) = work.wide.get(face) {
            plan.wide.insert(*face, x.clone());
        }
        for b in bounds {
            plan.edits
                .entry((*face, b.lp))
                .or_default()
                .out
                .insert(b.pos);
        }
    }
    let mut made = Vec::with_capacity(found.sides.len());
    for (b0, curve, ivl, ends) in found.sides {
        parts.push(work.held.curve(&curve, ivl.min(), ivl.max())?);
        let idx = plan.edges.len();
        plan.edges.push((curve, ivl, ends));
        plan.edits
            .entry((b0.face, b0.lp))
            .or_default()
            .new
            .entry(b0.pos)
            .or_default()
            .push((Ins::New(idx), Sense::Forward));
        made.push(idx);
    }
    // The cap runs the sides' chain backwards.
    let c0 = *nth(&found.cap.1, 0)?;
    let at = plan.edits.entry((c0.face, c0.lp)).or_default();
    for idx in made.into_iter().rev() {
        at.new
            .entry(c0.pos)
            .or_default()
            .push((Ins::New(idx), Sense::Reversed));
    }
    Ok(Some(parts))
}

/// One band closure of `runs` (with `cap` the cap's cycle, closed; else `runs[0]` is the cap
/// and `runs[1]`, `runs[n - 1]` the ends), or `None` (docs of [`band`]).
fn band_try(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    cap: Option<&Vec<Bound>>,
    plan: &Plan,
) -> Result<Option<BandPlan>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let n = runs.len();
    let (cap_face, cap_bounds, sides): (FaceId, Vec<Bound>, Vec<usize>) = if let Some(c) = cap {
        if n < 2 {
            return Ok(None);
        }
        (nth(c, 0)?.face, c.clone(), (0..n).collect())
    } else {
        if n < 5 {
            return Ok(None);
        }
        let r0 = nth(runs, 0)?;
        (r0.face, r0.bounds.clone(), (2..n - 1).collect())
    };
    // The cap and the sides: surfaces the sections and hits take; sides distinct, but an open
    // chain may come back to the plane it left (a notch in one of the sides it goes round).
    let mut seen = BTreeSet::from([cap_face]);
    let mut back = false;
    for &i in &sides {
        let f = nth(runs, i)?.face;
        if !seen.insert(f) {
            back = cap.is_none()
                && i == n - 2
                && f == nth(runs, 2)?.face
                && matches!(work.surface_of(f)?, Surface::Plane(_));
            if !back {
                return Ok(None);
            }
        }
    }
    if cap.is_none() {
        for i in [1, n - 1] {
            if seen.contains(&nth(runs, i)?.face) {
                return Ok(None);
            }
        }
    }
    for f in &seen {
        let s = work.surface_of(*f)?;
        let nurbs = matches!(s, Surface::Nurbs(_));
        let round = is_blend(s);
        if !(nurbs || round || is_analytic(s))
            || matches!(s, Surface::Sphere(_) | Surface::Torus(_))
        {
            return Ok(None);
        }
        if nurbs {
            continue_nurbs(work, *f)?;
        } else if round {
            continue_blend(work, *f)?;
        }
    }
    let off_gap = |v: VertexId| -> Result<Vec<EdgeId>, LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        Ok(vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect())
    };
    // Nothing off the gap inside a run or round the cap's loop; one spoke per junction.
    for r in runs {
        for b in r.bounds.iter().take(r.bounds.len().saturating_sub(1)) {
            if !off_gap(b.to)?.is_empty() {
                return Ok(None);
            }
        }
    }
    if let Some(c) = cap {
        for b in c {
            if !off_gap(b.to)?.is_empty() {
                return Ok(None);
            }
        }
    }
    let mut spokes: Vec<(EdgeId, Curve)> = Vec::with_capacity(n);
    for (i, r) in runs.iter().enumerate() {
        let next = nth(runs, (i + 1) % n)?.face;
        let [s] = off_gap(r.junction)?[..] else {
            return Ok(None);
        };
        let fins = work.fins(s)?;
        let pair = (fins[0] == r.face && fins[1] == next) || (fins[1] == r.face && fins[0] == next);
        let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
            return Ok(None);
        };
        if !pair || !shared_ok(body, plan, s, r.junction)? {
            return Ok(None);
        }
        spokes.push((s, curve.clone()));
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let tol = work.tol;
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let cap_s = work.surface_of(cap_face)?.clone();
    // Where junction `i`'s spoke meets `s`, `None` if it does not.
    let meet =
        |work: &mut Work<'_, '_>, i: usize, s: &Surface| -> Result<Option<Point3>, LocalError> {
            let j = nth(runs, i)?.junction;
            match work.hit(&nth(&spokes, i)?.1, s, point(j)?, &corners) {
                // A meet the intersector does not decide (a spoke lying along a continued
                // neighbour's crease, tangent to it): unsupported, as `Work` reads an undecided
                // hit at a vertex; not a defect, and never a lost meet.
                Err(LocalError::Defect(LocalDefect::Surface(
                    SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. },
                ))) => Err(ReplaceUnsupported::Undecided { vertex: j }.into()),
                r => r,
            }
        };
    let mut merges = BTreeMap::new();
    let mut places = BTreeMap::new();
    let mut moved = BTreeMap::new();
    // The chain's points and vertices: one per side end.
    let mut chain: Vec<(VertexId, Point3)> = Vec::with_capacity(sides.len() + 1);
    if cap.is_some() {
        for i in 0..n {
            let Some(p) = meet(work, i, &cap_s)? else {
                return Ok(None);
            };
            let j = nth(runs, i)?.junction;
            places.insert(j, p);
            moved.insert(j, p);
        }
        let last = nth(runs, n - 1)?.junction;
        chain.push((last, *places.get(&last).ok_or(LocalDefect::Boundary)?));
        for i in 0..n {
            let j = nth(runs, i)?.junction;
            chain.push((j, *places.get(&j).ok_or(LocalDefect::Boundary)?));
        }
    } else {
        // An end: junctions `a` (cap | end) and `b` (end | side) merge where spoke `a` meets
        // the side `x` (also on spoke `b`).
        let mut end = |work: &mut Work<'_, '_>,
                       a: usize,
                       b: usize,
                       x: usize|
         -> Result<Option<(VertexId, Point3)>, LocalError> {
            let sx = work.surface_of(nth(runs, x)?.face)?.clone();
            let Some(p) = meet(work, a, &sx)? else {
                return Ok(None);
            };
            if work.foot_on(&nth(&spokes, b)?.1, p)?.foot().distance > tol {
                return Ok(None);
            }
            let (ja, jb) = (nth(runs, a)?.junction, nth(runs, b)?.junction);
            let keep = ja.min(jb);
            for j in [ja, jb] {
                moved.insert(j, p);
                if j != keep {
                    merges.insert(j, keep);
                }
            }
            places.insert(keep, p);
            Ok(Some((keep, p)))
        };
        let Some(first) = end(work, 0, 1, 2)? else {
            return Ok(None);
        };
        let Some(last) = end(work, n - 1, n - 2, n - 2)? else {
            return Ok(None);
        };
        chain.push(first);
        for i in 2..n - 2 {
            let Some(p) = meet(work, i, &cap_s)? else {
                return Ok(None);
            };
            let j = nth(runs, i)?.junction;
            places.insert(j, p);
            moved.insert(j, p);
            chain.push((j, p));
        }
        chain.push(last);
    }
    // Spokes once each (a cap's edge between the two ends is the spoke at both).
    let mut once: Vec<(EdgeId, Curve)> = Vec::with_capacity(n);
    for s in &spokes {
        if !once.iter().any(|o| o.0 == s.0) {
            once.push(s.clone());
        }
    }
    let Some(extended) = extend(work, &once, &moved, &placed(plan))? else {
        return Ok(None);
    };
    // Each side meets the cap between its chain points.
    let mut made = Vec::with_capacity(sides.len());
    for (k, &i) in sides.iter().enumerate() {
        let r = nth(runs, i)?;
        let ((va, pa), (vb, pb)) = (*nth(&chain, k)?, *nth(&chain, k + 1)?);
        if pa.distance(pb) <= tol {
            return Ok(None);
        }
        let gap = gap_edge(body, r)?;
        let NewCurve::Pieces(pieces, _) = work.section(gap, r.face, cap_face, &corners)? else {
            return Ok(None);
        };
        // Feet by the operation's inversion, which a traced (NURBS) piece needs.
        let mut through = None;
        for pc in &pieces {
            if pc.contact == Contact::Tangent {
                continue;
            }
            let on = |work: &mut Work<'_, '_>, p: Point3| -> Result<bool, LocalError> {
                Ok(work.foot_on(&pc.curve, p)?.foot().distance <= tol)
            };
            if on(work, pa)? && on(work, pb)? {
                through = Some(pc);
                break;
            }
        }
        let Some(pc) = through else {
            return Ok(None);
        };
        let Some((curve, ivl)) = side_arc(work, r, &pc.curve, pa, pb)? else {
            return Ok(None);
        };
        made.push((*nth(&r.bounds, 0)?, curve, ivl, [va, vb]));
    }
    if back
        && let [(_, first, i, _), .., (_, last, j, _)] = &made[..]
        && !follows(first, *i, last, *j, tol)?
    {
        return Ok(None);
    }
    let out = runs
        .iter()
        .enumerate()
        .filter(|(i, _)| cap.is_some() || *i != 0)
        .map(|(_, r)| (r.face, r.bounds.clone()))
        .collect();
    Ok(Some(BandPlan {
        cap: (cap_face, cap_bounds),
        out,
        sides: made,
        merges,
        places,
        spokes: extended,
    }))
}

/// A band side's new edge on its section `c` with the cap, from `from` to `to`: of the two arcs
/// between them, the one the side's face grows over. A side on a turned surface (a cylinder or
/// cone, as a floor round is) grows along its rulings only, so its new edge keeps within the
/// turn the face covers: where exactly one arc's middle lies within the face's own turn (its
/// uv extent across the turn), that arc (PF2808: a floor round's end on the wall it runs into,
/// a quarter of the ellipse, where the arc whose middle is nearest the run's gap edge is the
/// other three quarters). Any other side, or a turn neither or both arcs keep to, takes the
/// arc whose middle is nearest the middle of the run's gap edge ([`arc`]), as before.
fn side_arc(
    work: &mut Work<'_, '_>,
    r: &Run,
    c: &Curve,
    from: Point3,
    to: Point3,
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    let body = work.body;
    let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
    let surface = face.surface().clone();
    let turn = match &surface {
        Surface::Cylinder(_) | Surface::Cone(_) => {
            let d = surface.domain();
            match (d.u.period(), d.v.period(), face.uv_extent()) {
                (Some(per), None, Some(ext)) => Some((per, ext.x_interval(), false)),
                (None, Some(per), Some(ext)) => Some((per, ext.y_interval(), true)),
                _ => None,
            }
        }
        _ => None,
    };
    if let Some((per, span, along_v)) = turn
        && span.length() < per
    {
        let mut kept = Vec::with_capacity(2);
        for cand in [c.clone(), c.reversed()] {
            let Some(ivl) = span_of(work, &cand, from, to)? else {
                continue;
            };
            let (uv, _) = work.foot(&surface, cand.point(ivl.mid()))?;
            let at = if along_v { uv.y } else { uv.x };
            if span.contains_periodic_value(at, per, 0.0).contained {
                kept.push((cand, ivl));
            }
        }
        if let [one] = &kept[..] {
            return Ok(Some(one.clone()));
        }
    }
    arc(work, c, from, to, run_mid(body, r)?)
}

/// Whether two edges on one line run one way along it, `last` ending more than `tol` before
/// `first` starts: the ends of a chain that comes back to the plane it left.
fn follows(
    first: &Curve,
    i: Extent1d,
    last: &Curve,
    j: Extent1d,
    tol: f64,
) -> Result<bool, LocalError> {
    let at = |p: Point3| -> Result<f64, LocalError> { Ok(first.invert(p, None)?.foot().at) };
    let (from, to) = (last.point(j.min()), last.point(j.max()));
    let (s0, s1) = (at(from)?, at(to)?);
    Ok(matches!(first, Curve::Line(_))
        && s0 < s1
        && s1 < i.min()
        && to.distance(first.point(i.min())) > tol)
}

/// The middle of a run's middle gap edge.
fn run_mid(body: &Brep, r: &Run) -> Result<Point3, LocalError> {
    let b = nth(&r.bounds, r.bounds.len() / 2)?;
    let e = body
        .face(b.face)
        .and_then(|f| f.record().loops.get(b.lp))
        .and_then(|l| l.uses.get(b.pos))
        .map(|u| u.edge)
        .ok_or(LocalDefect::Boundary)?;
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
        return Err(LocalDefect::Boundary.into());
    };
    Ok(curve.point(0.5 * (interval.min() + interval.max())))
}

/// A new edge on `c`, the curve of spoke `s` (an edge with `from` at one end), from `from` to
/// `to`, both on it within the tolerance: its curve, interval, ends and the sense that runs it
/// from `from`. `None` when either point is off the curve or they coincide on it.
///
/// A periodic spoke (a circle, as a cap's rim between two flats; CO28) runs on from `from`
/// away from its own interval, so the new edge is the part of the circle the spoke does not
/// cover that starts at `from`: from its high end forwards, or from its low end backwards,
/// to `to`'s parameter read in that part, or round to the spoke's own other end (one rim
/// edge left round a single flat). `None` for a closed spoke or a `to` inside the spoke.
type Straight = (Curve, Extent1d, [VertexId; 2], Sense);

fn straight(
    work: &Work<'_, '_>,
    s: EdgeId,
    c: &Curve,
    from: VertexId,
    to: VertexId,
) -> Result<Option<Straight>, LocalError> {
    if let Some(per) = c.domain().period() {
        return onward(work, s, c, per, from, to);
    }
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(work.body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // A NURBS curve of degree 2 or more has no closed-form inversion: where a point's reach
    // along it is unknown, there is no reach (`None`), not a defect.
    let (ip, iq) = match (c.invert(point(from)?, None), c.invert(point(to)?, None)) {
        (Ok(ip), Ok(iq)) => (ip, iq),
        (Err(CurveError::Unsupported(CurveUnsupported::NurbsInversion)), _)
        | (_, Err(CurveError::Unsupported(CurveUnsupported::NurbsInversion))) => return Ok(None),
        (Err(e), _) | (_, Err(e)) => return Err(e.into()),
    };
    let (fp, fq) = (ip.foot(), iq.foot());
    if fp.distance > work.tol || fq.distance > work.tol {
        return Ok(None);
    }
    let (tp, tq) = (fp.at, fq.at);
    let (lo, hi, ends, sense) = if tp < tq {
        (tp, tq, [from, to], Sense::Forward)
    } else if tq < tp {
        (tq, tp, [to, from], Sense::Reversed)
    } else {
        return Ok(None);
    };
    Ok(Extent1d::new(lo, hi).map(|i| (c.clone(), i, ends, sense)))
}

/// [`straight`] on a periodic spoke: the arc on from `from` (module docs of [`straight`]).
fn onward(
    work: &Work<'_, '_>,
    s: EdgeId,
    c: &Curve,
    per: f64,
    from: VertexId,
    to: VertexId,
) -> Result<Option<Straight>, LocalError> {
    let edge = work.body.edge(s).ok_or_else(|| absent(s.into()))?;
    let EdgeShape::Curve { interval, .. } = &edge.geometry().shape else {
        return Ok(None);
    };
    let [v0, v1] = edge.geometry().ends;
    if v0 == v1 {
        return Ok(None);
    }
    let q = work
        .body
        .vertex(to)
        .ok_or_else(|| absent(to.into()))?
        .point();
    let inv = c.invert(q, None)?;
    let foot = inv.foot();
    if foot.distance > work.tol {
        return Ok(None);
    }
    let (lo, hi) = (interval.min(), interval.max());
    // `to`'s parameter in the part of the turn the spoke leaves free, `(hi, lo + per)`; the
    // spoke's own other end closes the turn.
    let t = if [from, to] == [v1, v0] {
        lo + per
    } else if [from, to] == [v0, v1] {
        hi
    } else {
        let mut t = foot.at;
        t -= ((t - hi) / per).floor() * per;
        if t <= hi || t >= lo + per {
            return Ok(None);
        }
        t
    };
    let (ivl, ends, sense) = if from == v1 {
        (Extent1d::new(hi, t), [from, to], Sense::Forward)
    } else if from == v0 {
        (Extent1d::new(t - per, lo), [to, from], Sense::Reversed)
    } else {
        return Ok(None);
    };
    Ok(ivl.map(|i| (c.clone(), i, ends, sense)))
}

/// A four-run cycle whose opposite runs `t` and `t + 2` lie on one surface (exactly,
/// [`one_surface`]; LO12) closes by fusing them: the other two runs' faces each take a new
/// edge straight on along the spoke at the run's start to the next junction, the far one of
/// the pair takes those two edges and the near one's run (kept, reversed) in place of its own
/// run, and the heal merges the pair into one face. `None` when no pair is one surface or a
/// spoke's line does not reach the next junction; two pairs closing is ambiguous. A seam
/// `carried` on a side face's run is carried up its line to the pair's surface, which cuts that
/// side's new edge there (as [`meet_edge`] cuts a collapse's); `None` where one stands on no
/// side run or its line meets the side's new edge nowhere inside it.
fn fuse_pair(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    (spokes, carried, corners): (&[(EdgeId, Curve)], &[Carry], &[Point3; 8]),
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    if runs.len() >= 6 && carried.is_empty() {
        return fuse_stack(work, faces, runs, spokes, reach, plan);
    }
    if runs.len() != 4 {
        return Ok(None);
    }
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut found = Vec::new();
    for t in 0..2 {
        let (a, b, c, d) = (
            nth(runs, t)?,
            nth(runs, t + 1)?,
            nth(runs, t + 2)?,
            nth(runs, (t + 3) % 4)?,
        );
        if !one_surface(work, a.face, c.face)? {
            continue;
        }
        let (sb, sd) = (nth(spokes, t)?, nth(spokes, t + 2)?);
        let eb = straight(work, sb.0, &sb.1, a.junction, b.junction)?;
        let ed = straight(work, sd.0, &sd.1, c.junction, d.junction)?;
        if let (Some(eb), Some(ed)) = (eb, ed) {
            // A face paired with itself (one face met twice round the cycle: a shaft's flat,
            // a hub's keyway) fuses across the gap, the short way round its spokes' turns. A
            // new edge longer than half a turn runs round the far side of the face, through
            // its other walls (a slot wall deleted between two arcs of the slot's own
            // cylinder), so that self-pair is not a fuse and the cycle falls to the gap's own
            // refusal.
            // A cylinder or cone face that closes round over the gap ([`closes_round`]: a
            // shaft's flat past the axis, PF3099) is bounded by the two new edges' circles
            // alone, so its turn round the far side meets none of its own walls.
            // perf: a refused self fuse past half a turn walks the face's loop first (a slot
            // wall, +1.65K instructions, 2.4% of its op; PF3099).
            if a.face == c.face
                && [&eb, &ed].iter().any(|e| past_half_turn(&e.0, e.1))
                && !closes_round(work, &gone, a.face, [&eb.0, &ed.0])?
            {
                continue;
            }
            // A self pair's new edge runs over the gap, never over the face itself: a spoke
            // that is a pocket's wall edge runs on round the strip the face keeps past the
            // pocket's floor (PF3648: a shaft's floor past the axis, the walls grown over the
            // strip and the strip dropped). Then the pair is not a fuse; the gap is the
            // pocket's, which the pin refuses (`wraps_loops`: the end walls stand past the
            // rims).
            // perf: a self fuse reads each new edge's middle against the pair's face (one
            // foot and the face's loop edges; PF3648).
            if a.face == c.face
                && (on_own_face(work, a.face, &eb)? || on_own_face(work, a.face, &ed)?)
            {
                continue;
            }
            // Carried seams stand on the side runs only.
            if carried
                .iter()
                .any(|x| x.run != t + 1 && x.run != (t + 3) % 4)
            {
                continue;
            }
            found.push((t, eb, ed));
        }
    }
    let (t, eb, ed) = match found.len() {
        0 => return Ok(None),
        1 => found.remove(0),
        _ => {
            return Err(DeleteUnsupported::Ambiguous {
                faces: faces.to_vec(),
            }
            .into());
        }
    };
    let prior = placed(plan);
    let moved = runs.iter().any(|r| prior.contains_key(&r.junction))
        || carried.iter().any(|x| prior.contains_key(&x.vertex));
    // A neighbouring collapse may have extended the other end of a
    // straight spoke. shared_ok checked which end it took. This fuse
    // keeps its own junction and adds a new edge there, leaving the
    // spoke's interval alone. A changed curve or turn is still refused.
    let conflict = spokes.iter().any(|(e, curve)| {
        plan.spokes
            .get(e)
            .is_some_and(|(prior, _)| !matches!(curve, Curve::Line(_)) || prior != curve)
    });
    if moved || conflict {
        return Err(DeleteUnsupported::Interacting {
            face: *nth(faces, 0)?,
        }
        .into());
    }
    let (a, b, c, d) = (
        nth(runs, t)?,
        nth(runs, t + 1)?,
        nth(runs, t + 2)?,
        nth(runs, (t + 3) % 4)?,
    );
    // The carried seams' new points on the pair's surface, each on its side's new edge.
    let pair_surface = work.surface_of(a.face)?.clone();
    let mut lifted: [Vec<(f64, &Carry)>; 2] = [Vec::new(), Vec::new()];
    let mut moved = BTreeMap::new();
    for x in carried {
        let (side, e) = if x.run == t + 1 { (0, &eb) } else { (1, &ed) };
        let old = body
            .vertex(x.vertex)
            .ok_or_else(|| absent(x.vertex.into()))?
            .point();
        let Some(q) = work.hit(&x.curve, &pair_surface, old, corners)? else {
            return Ok(None);
        };
        let inv = work.foot_on(&e.0, q)?;
        let foot = inv.foot();
        let at = within(&e.0, e.1.min(), foot.at);
        if foot.distance > work.tol || at <= e.1.min() || at >= e.1.max() {
            return Ok(None);
        }
        if let Some(l) = lifted.get_mut(side) {
            l.push((at, x));
        }
        moved.insert(x.vertex, q);
    }
    let seams: Vec<(EdgeId, Curve)> = carried.iter().map(|x| (x.seam, x.curve.clone())).collect();
    let Some(seams) = extend(work, &seams, &moved, &prior)? else {
        return Ok(None);
    };
    let [lb, ld] = lifted;
    let (Some(cb), Some(cd)) = (side_cuts(&eb, lb), side_cuts(&ed, ld)) else {
        return Ok(None);
    };
    // As in the other closures, read the old boundaries only for a reach
    // check. A long side may be shared by every gap closed in this move.
    if runs.iter().any(|r| reach.contains_key(&r.face)) {
        // The side faces grow from their runs to the new edges (and a side face up its carried
        // seams); the pair, one face once fused, grows from either run to both.
        let (pb, pd) = (
            (eb.0.clone(), eb.1.min(), eb.1.max()),
            (ed.0.clone(), ed.1.min(), ed.1.max()),
        );
        let mut up: [Vec<(Curve, f64, f64)>; 2] = [vec![pb.clone()], vec![pd.clone()]];
        for x in carried {
            if let (Some((curve, ivl)), Some(u)) =
                (seams.get(&x.seam), up.get_mut(usize::from(x.run != t + 1)))
            {
                u.push((curve.clone(), ivl.min(), ivl.max()));
            }
        }
        let [ub, ud] = up;
        let mut pair = face_curves(body, a.face)?;
        pair.extend(face_curves(body, c.face)?);
        let each = [
            (a.face, pair.clone(), vec![pb.clone(), pd.clone()]),
            (b.face, face_curves(body, b.face)?, ub),
            (c.face, pair, vec![pb, pd]),
            (d.face, face_curves(body, d.face)?, ud),
        ];
        grown_reach(work, faces, &each, reach)?;
    }
    let held = work.held;
    let mut patch = held.curve(&eb.0, eb.1.min(), eb.1.max())?.union(held.curve(
        &ed.0,
        ed.1.min(),
        ed.1.max(),
    )?);
    for (e, (curve, ivl)) in seams {
        patch = patch.union(held.curve(&curve, ivl.min(), ivl.max())?);
        plan.spokes.insert(e, (curve, ivl));
    }
    plan.points.extend(moved);
    // Each side's new edge, in its pieces: (plan index, the bound of the side run it stands
    // at), in the side run's order.
    let mut put = |e: &Straight, cuts: Vec<(Extent1d, [VertexId; 2], usize)>| {
        let base = plan.edges.len();
        let n = cuts.len();
        let mut at = Vec::with_capacity(n);
        for (k, (ivl, ends, bound)) in cuts.into_iter().enumerate() {
            plan.edges.push((e.0.clone(), ivl, ends));
            at.push((base + k, bound));
        }
        // The cuts come along the curve: the side run takes them so where it runs along it.
        if e.3 == Sense::Reversed {
            at.reverse();
        }
        at
    };
    let (sb, sd) = (eb.3, ed.3);
    let (pieces_b, pieces_d) = (put(&eb, cb), put(&ed, cd));
    // The far face's run: back along the first new edge, the near run reversed, back along
    // the second.
    let mut back: Vec<(Ins, Sense)> = pieces_b
        .iter()
        .rev()
        .map(|&(i, _)| (Ins::New(i), sb.reversed()))
        .collect();
    for x in a.bounds.iter().rev() {
        let u = bound_use(body, x)?;
        back.push((Ins::Old(u.edge), u.sense.reversed()));
        plan.kept.insert(u.edge);
    }
    back.extend(
        pieces_d
            .iter()
            .rev()
            .map(|&(i, _)| (Ins::New(i), sd.reversed())),
    );
    let side = |pieces: &[(usize, usize)], sense: Sense| -> Vec<(usize, Vec<(Ins, Sense)>)> {
        pieces
            .iter()
            .map(|&(i, bound)| (bound, vec![(Ins::New(i), sense)]))
            .collect()
    };
    for (r, ins) in [
        (b, side(&pieces_b, sb)),
        (c, vec![(0, back)]),
        (d, side(&pieces_d, sd)),
    ] {
        plan.touched.insert(r.face);
        let b0 = *nth(&r.bounds, 0)?;
        let ed = plan.edits.entry((r.face, b0.lp)).or_default();
        ed.out.extend(r.bounds.iter().map(|x| x.pos));
        for (bound, list) in ins {
            let pos = nth(&r.bounds, bound)?.pos;
            ed.new.entry(pos).or_default().extend(list);
        }
    }
    plan.open.extend(spokes.iter().map(|(e, _)| *e));
    plan.fuse.push((a.face, c.face));
    Ok(Some(patch))
}

/// Run `r`'s bounds taken out of its loop, `list` put in their place.
fn put_run(plan: &mut Plan, r: &Run, list: Vec<(Ins, Sense)>) -> Result<(), LocalError> {
    plan.touched.insert(r.face);
    let b0 = *nth(&r.bounds, 0)?;
    let ed = plan.edits.entry((r.face, b0.lp)).or_default();
    ed.out.extend(r.bounds.iter().map(|x| x.pos));
    ed.new.entry(b0.pos).or_default().extend(list);
    Ok(())
}

/// The starts `s` (`s <= n`, of the two mirror readings) at which the cycle's `k = 2n + 2`
/// runs (`n >= 2`) read as a stack: a cap `runs[s]`, the faces `P_1 .. P_n` on
/// `runs[s + 1 ..= s + n]`, a second cap `runs[s + n + 1]`, then the same faces back down,
/// `P_i` on `runs[s + 2n + 2 - i]` too; each cap met on that one run alone. From the faces
/// alone: no geometry is read.
fn stack_at(runs: &[Run]) -> Vec<usize> {
    let k = runs.len();
    if k < 6 || !k.is_multiple_of(2) {
        return Vec::new();
    }
    let n = (k - 2) / 2;
    let face = |i: usize| runs.get(i % k).map(|r| r.face);
    (0..=n)
        .filter(|&s| {
            let caps = [face(s), face(s + n + 1)];
            caps[0] != caps[1]
                && (1..=n).all(|i| {
                    face(s + i) == face(s + 2 * n + 2 - i)
                        && !caps.contains(&face(s + i))
                        && (1..i).all(|j| face(s + j) != face(s + i))
                })
        })
        .collect()
}

/// A stack's fuse (PF3200; the four-run self fuse of [`fuse_pair`] for `n` faces): a shaft's
/// flat whose wall is split across it deleted. Each stacked face `P_i` fuses with itself
/// across the gap as a face paired with itself does in a four-run fuse, the short way round
/// (or past half a turn where it closes round, [`closes_round`]); its two rungs are the new
/// edges straight on along the spokes at its run's two ends ([`straight`]). The bottom and
/// top rungs are the caps' new edges, each taking its cap's run; a middle rung, between
/// `P_i` and `P_{i+1}`, carries their split across the gap and stays an edge between two
/// faces ([`Plan::splits`]), on one surface though they are. Each far run takes its upper
/// rung, the near run reversed (kept: the face's seam) and its lower rung. `None` where a
/// rung does not reach its far junction, a self fuse is refused as in [`fuse_pair`], or the
/// cycle is no stack; two readings are ambiguous.
fn fuse_stack(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let k = runs.len();
    let n = (k - 2) / 2;
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let run = |i: usize| nth(runs, i % k);
    let spoke = |i: usize| nth(spokes, i % k);
    let mut found = Vec::new();
    'start: for s in stack_at(runs) {
        // Rung j: the new edge from the near junction (where P_j meets P_{j+1}, or the
        // caps') to the far one, with the sense a run from the near side takes it.
        let mut rungs: Vec<(Straight, Sense)> = Vec::with_capacity(n + 1);
        for j in 0..=n {
            let got = if j == 0 {
                // The bottom cap's run, from the far junction to the near one.
                let (sp, from, to) = (spoke(s + 2 * n + 1)?, run(s + 2 * n + 1)?, run(s)?);
                straight(work, sp.0, &sp.1, from.junction, to.junction)?
                    .map(|e| (e.3.reversed(), e))
            } else {
                let (sp, from, to) = (spoke(s + j)?, run(s + j)?, run(s + 2 * n + 1 - j)?);
                straight(work, sp.0, &sp.1, from.junction, to.junction)?.map(|e| (e.3, e))
            };
            let Some((near, e)) = got else {
                continue 'start;
            };
            rungs.push((e, near));
        }
        for i in 1..=n {
            let f = run(s + i)?.face;
            let (lo, hi) = (&nth(&rungs, i - 1)?.0, &nth(&rungs, i)?.0);
            if [lo, hi].iter().any(|e| past_half_turn(&e.0, e.1))
                && !closes_round(work, &gone, f, [&lo.0, &hi.0])?
            {
                continue 'start;
            }
            // perf: a stack reads each rung's middle against the faces it bounds, as a self
            // fuse does (one foot and the face's loop edges per rung and face; PF3200).
            if on_own_face(work, f, lo)? || on_own_face(work, f, hi)? {
                continue 'start;
            }
        }
        found.push((s, rungs));
    }
    let (s, rungs) = match found.len() {
        0 => return Ok(None),
        1 => found.remove(0),
        _ => {
            return Err(DeleteUnsupported::Ambiguous {
                faces: faces.to_vec(),
            }
            .into());
        }
    };
    let prior = placed(plan);
    if runs.iter().any(|r| prior.contains_key(&r.junction))
        || spokes.iter().any(|(e, _)| plan.spokes.contains_key(e))
    {
        return Err(DeleteUnsupported::Interacting {
            face: *nth(faces, 0)?,
        }
        .into());
    }
    let piece = |j: usize| -> Result<(Curve, f64, f64), LocalError> {
        let e = &nth(&rungs, j)?.0;
        Ok((e.0.clone(), e.1.min(), e.1.max()))
    };
    let (bottom, top) = (run(s)?, run(s + n + 1)?);
    let mut each = vec![
        (
            bottom.face,
            face_curves(body, bottom.face)?,
            vec![piece(0)?],
        ),
        (top.face, face_curves(body, top.face)?, vec![piece(n)?]),
    ];
    for i in 1..=n {
        let f = run(s + i)?.face;
        each.push((f, face_curves(body, f)?, vec![piece(i - 1)?, piece(i)?]));
    }
    grown_reach(work, faces, &each, reach)?;
    let held = work.held;
    let mut patch: Option<Extent3d> = None;
    let mut at = Vec::with_capacity(n + 1);
    for (j, (e, _)) in rungs.iter().enumerate() {
        let b = held.curve(&e.0, e.1.min(), e.1.max())?;
        patch = Some(patch.map_or(b, |p| p.union(b)));
        if j != 0 && j != n {
            plan.splits.insert(plan.edges.len());
        }
        at.push(plan.edges.len());
        plan.edges.push((e.0.clone(), e.1, e.2));
    }
    let new =
        |j: usize| -> Result<(usize, Sense), LocalError> { Ok((*nth(&at, j)?, nth(&rungs, j)?.1)) };
    // The caps: the bottom's run goes from the far side to the near, the top's from the near.
    let (i0, s0) = new(0)?;
    put_run(plan, bottom, vec![(Ins::New(i0), s0.reversed())])?;
    let (i1, s1) = new(n)?;
    put_run(plan, top, vec![(Ins::New(i1), s1)])?;
    for i in 1..=n {
        let (near, far) = (run(s + i)?, run(s + 2 * n + 2 - i)?);
        let ((up, su), (down, sd)) = (new(i)?, new(i - 1)?);
        let mut back = vec![(Ins::New(up), su.reversed())];
        for x in near.bounds.iter().rev() {
            let u = bound_use(body, x)?;
            back.push((Ins::Old(u.edge), u.sense.reversed()));
            plan.kept.insert(u.edge);
        }
        back.push((Ins::New(down), sd));
        plan.touched.insert(near.face);
        put_run(plan, far, back)?;
        plan.fuse.push((near.face, far.face));
    }
    // The caps' spokes; a middle spoke stays the split it is.
    for i in [s + 2 * n + 1, s, s + n, s + n + 1] {
        plan.open.insert(spoke(i)?.0);
    }
    patch.map(Some).ok_or_else(|| LocalDefect::NoBox.into())
}

/// A fuse's side edge `e` (its curve, interval, ends in the curve's order and the sense its side
/// run takes it in) cut at the carried seams' points `at` on it: each piece's interval, ends
/// and the bound of the side run (by index) whose place it takes, in the curve's order. A run
/// takes its pieces from its first bound on, each piece after a seam at the bound past it;
/// `None` when the seams come in an order the run does not.
fn side_cuts(
    e: &Straight,
    mut at: Vec<(f64, &Carry)>,
) -> Option<Vec<(Extent1d, [VertexId; 2], usize)>> {
    at.sort_by(|p, q| p.0.total_cmp(&q.0));
    // Along the run: along the curve for a forward run, against it for a reversed one.
    if e.3 == Sense::Reversed {
        at.reverse();
    }
    if !at.is_sorted_by(|p, q| p.1.after < q.1.after) {
        return None;
    }
    // The run's stops in its own order, each piece the bound past the seam behind it.
    let (first, last) = if e.3 == Sense::Reversed {
        (e.2[1], e.2[0])
    } else {
        (e.2[0], e.2[1])
    };
    let mut stops: Vec<(f64, VertexId, usize)> = Vec::with_capacity(at.len() + 2);
    let (t0, t1) = if e.3 == Sense::Reversed {
        (e.1.max(), e.1.min())
    } else {
        (e.1.min(), e.1.max())
    };
    stops.push((t0, first, 0));
    stops.extend(at.iter().map(|(t, x)| (*t, x.vertex, x.after + 1)));
    stops.push((t1, last, 0));
    let mut out = Vec::with_capacity(stops.len() - 1);
    for w in stops.windows(2) {
        let [(ta, va, bound), (tb, vb, _)] = w else {
            return None;
        };
        let (ivl, ends) = if tb > ta {
            (Extent1d::new(*ta, *tb)?, [*va, *vb])
        } else {
            (Extent1d::new(*tb, *ta)?, [*vb, *va])
        };
        out.push((ivl, ends, *bound));
    }
    // In the curve's order.
    if e.3 == Sense::Reversed {
        out.reverse();
    }
    Some(out)
}

/// Whether cylinder or cone face `f` closes round over the gap (the pin's `wraps_loops`,
/// `kernel-solidcore/src/delete_face.rs`, whose `Gap::new` heals such a cylinder round its
/// whole turn; the pin's `heal_extending_curved` builds the cone's the same): one loop meets
/// the gap along two edges, apart in the loop, that one deleted plane borders; every other
/// edge of that loop lies on one of the circles `rims` (the fuse's new edges' curves, read by
/// [`same_circle`](scx_curve::circle_gap::same_circle)) or is the face's own seam, a line
/// met twice; and every vertex of the face lies between the two circles' heights (a pocketed
/// flat's end walls stand inside the solid, past them). Then the face grown round to the new
/// edges covers only the part of the turn it leaves free, so a fuse past half a turn meets
/// none of its own walls. The pin asks its cylinder's two gap edges to be rulings; the cone's
/// are a plane's section (a hyperbola), so the form is not asked of either. `false` for any
/// other surface, or circles that are not two square to the axis, centred on it and on the
/// surface.
fn closes_round(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    f: FaceId,
    rims: [&Curve; 2],
) -> Result<bool, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let surface = face.surface();
    let frame = match surface {
        Surface::Cylinder(s) => s.frame(),
        Surface::Cone(s) => s.frame(),
        _ => return Ok(false),
    };
    // The loops' topology first, in one walk that stops at the first edge that is neither
    // on the gap, on a circle nor the face's seam (a slot's other wall), before any geometry
    // is read; the circles met are held to the rims after.
    let mut arcs = Vec::new();
    let mut met = false;
    for lp in &face.record().loops {
        let mut on: Vec<(usize, FaceId)> = Vec::with_capacity(2);
        for (i, u) in lp.uses.iter().enumerate() {
            if let Some(g) = work.fins(u.edge)?.into_iter().find(|g| gone.contains(g)) {
                // At most two gap edges, of one loop, across one deleted face.
                if met || on.len() == 2 || on.first().is_some_and(|&(_, h)| h != g) {
                    return Ok(false);
                }
                on.push((i, g));
                continue;
            }
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            match &edge.geometry().shape {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => arcs.push(c),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } if lp.uses.iter().filter(|x| x.edge == u.edge).count() == 2 => {}
                _ => return Ok(false),
            }
        }
        match on[..] {
            [] => continue,
            // Apart in the loop, across a plane.
            [(i, g), (j, _)]
                if j - i != 1
                    && !(i == 0 && j + 1 == lp.uses.len())
                    && matches!(work.surface_of(g)?, Surface::Plane(_)) => {}
            _ => return Ok(false),
        }
        met = true;
    }
    if !met {
        return Ok(false);
    }
    // A point's distance from the face's surface.
    let off_surface = |p: Point3| match surface {
        Surface::Cylinder(s) => s.invert(p, None).foot().distance,
        Surface::Cone(s) => s.invert(p, None).foot().distance,
        _ => f64::INFINITY,
    };
    let (o, z) = (frame.origin(), frame.z().as_vec());
    let height = |p: Point3| (p - o).dot(z);
    let mut circles = Vec::with_capacity(2);
    for rim in rims {
        let Curve::Circle(c) = rim else {
            return Ok(false);
        };
        // Square to the axis, centred on it, on the surface.
        let off = c.frame().origin() - o;
        let n = c.frame().z().as_vec();
        if n.cross(z).length() > tol / c.radius().mm()
            || (off - z * off.dot(z)).length() > tol
            || off_surface(c.point(0.0)) > tol
        {
            return Ok(false);
        }
        circles.push((c, height(c.frame().origin())));
    }
    let [(c0, h0), (c1, h1)] = circles[..] else {
        return Ok(false);
    };
    let (lo, hi) = (h0.min(h1), h0.max(h1));
    if hi - lo <= tol
        || !arcs.iter().all(|e| {
            [c0, c1]
                .iter()
                .any(|c| scx_curve::circle_gap::same_circle(e, c, tol))
        })
    {
        return Ok(false);
    }
    for v in face_vertex_ids(body, f)? {
        let p = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let h = height(p);
        if h < lo - tol || h > hi + tol {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether new edge `e`'s middle lies on face `f` ([`scx_bodyq::face_contains`]: on its
/// surface inside its loops, or on one of its edges). A query the face cannot answer (a
/// surface the foot does not take) is not proved off the face, so it counts as on it: the
/// fuse is then not taken and the gap refuses as it would without it.
fn on_own_face(work: &mut Work<'_, '_>, f: FaceId, e: &Straight) -> Result<bool, LocalError> {
    let mid = e.0.point(0.5 * (e.1.min() + e.1.max()));
    match scx_bodyq::face_contains(work.body, f, mid, work.budget, work.stop) {
        Ok(on) => Ok(on),
        Err(scx_bodyq::BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(CurveError::Exhausted(scx_num::budget::Exhausted { limit }).into())
        }
        Err(_) => Ok(true),
    }
}

/// Whether `ivl` of `c` runs over more than half of `c`'s turn (never for a curve that does
/// not close).
fn past_half_turn(c: &Curve, ivl: Extent1d) -> bool {
    c.domain()
        .period()
        .is_some_and(|per| ivl.max() - ivl.min() > 0.5 * per)
}

/// Where earlier closures placed each vertex they moved, merged ones included.
fn placed(plan: &Plan) -> BTreeMap<VertexId, Point3> {
    let mut out = plan.points.clone();
    for (absorbed, survivor) in &plan.merges {
        if let Some(p) = plan.points.get(survivor) {
            out.insert(*absorbed, *p);
        }
    }
    out
}

/// Whether spoke `s`, met at `at`, is free for this closure: unclaimed, or claimed by an
/// earlier closure only at its other end (a spoke running between two gaps, as a side's top
/// edge between two deleted corner rounds).
fn shared_ok(body: &Brep, plan: &Plan, s: EdgeId, at: VertexId) -> Result<bool, LocalError> {
    if !plan.spokes.contains_key(&s) {
        return Ok(true);
    }
    let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
    let [v0, v1] = edge.geometry().ends;
    let other = if v0 == at { v1 } else { v0 };
    Ok(v0 != v1
        && !plan.points.contains_key(&at)
        && !plan.merges.contains_key(&at)
        && (plan.points.contains_key(&other) || plan.merges.contains_key(&other)))
}

/// A closure found: where the junctions go and what the spokes become.
struct Candidate {
    /// Each junction's survivor.
    survivor: BTreeMap<VertexId, VertexId>,
    /// Each survivor's point.
    places: BTreeMap<VertexId, Point3>,
    spokes: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// The new edges, each in pieces where seams were carried onto it, in the order each run
    /// takes them.
    edges: Vec<NewEdge>,
}

/// Three runs closing at one point: spoke 0 meets the third face.
fn meet_point(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    corners: &[Point3; 8],
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Candidate>, LocalError> {
    let body = work.body;
    let j0 = body
        .vertex(nth(runs, 0)?.junction)
        .ok_or(LocalDefect::Boundary)?;
    let s2 = work.surface_of(nth(runs, 2)?.face)?.clone();
    let Some(p) = work.hit(&nth(spokes, 0)?.1, &s2, j0.point(), corners)? else {
        return Ok(None);
    };
    for r in runs {
        let s = work.surface_of(r.face)?.clone();
        if work.foot(&s, p)?.1 > work.tol {
            return Ok(None);
        }
    }
    let keep = runs
        .iter()
        .map(|r| r.junction)
        .min()
        .ok_or(LocalDefect::Boundary)?;
    let moved: BTreeMap<VertexId, Point3> = runs.iter().map(|r| (r.junction, p)).collect();
    if let Some(seen) = &mut work.proposed {
        seen.push(moved.clone());
    }
    let Some(spokes) = extend(work, spokes, &moved, prior)? else {
        return Ok(None);
    };
    Ok(Some(Candidate {
        survivor: runs.iter().map(|r| (r.junction, keep)).collect(),
        places: BTreeMap::from([(keep, p)]),
        spokes,
        edges: Vec::new(),
    }))
}

/// Three runs closing at one point `T` with one junction kept (#26099: a notch's ceiling and
/// wall deleted beside a wall that rises past them and a plug whose top meets the wall at the
/// ceiling's corner): the kept junction, run `q`'s, has two edges off the gap onto a face
/// met only there, and its two runs' faces already meet through it. The spoke at the next
/// junction meets run `q`'s surface at `T`, which every run's surface holds; both spoke
/// junctions merge there, their spokes extended ([`extend`]), and the kept junction takes a
/// new edge to `T` on the closed-form section of its two runs' surfaces through it (one
/// piece through both, else `None`). Run `q + 1` takes the new edge forwards in place of its run
/// and run `q` backwards; the third run's face closes to `T`. It is the pin's corner closure
/// (`remove_round_junction`, [`corner`]) at the kept junction and its three-run collapse at
/// the others, decided from the topology before any geometry. `None` where no such `T` or
/// no arc is found; `spokes` are the two spokes with the run of each one's junction.
fn kept_corner(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    q: usize,
    (spokes, spoke_at): (&[(EdgeId, Curve)], &[usize]),
    corners: &[Point3; 8],
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Candidate>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let (ra, rb) = (nth(runs, q)?, nth(runs, (q + 1) % 3)?);
    let next = (q + 1) % 3;
    let Some(i) = spoke_at.iter().position(|&j| j == next) else {
        return Ok(None);
    };
    let spoke = nth(spokes, i)?;
    let jn = body
        .vertex(nth(runs, next)?.junction)
        .ok_or(LocalDefect::Boundary)?
        .point();
    let sa = work.surface_of(ra.face)?.clone();
    let Some(t) = work.hit(&spoke.1, &sa, jn, corners)? else {
        return Ok(None);
    };
    for r in runs {
        let s = work.surface_of(r.face)?.clone();
        if work.foot(&s, t)?.1 > tol {
            return Ok(None);
        }
    }
    let v = ra.junction;
    let j = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
    if j.distance(t) <= tol {
        return Ok(None);
    }
    // The arc of the section through the kept junction and `T` whose middle is nearest
    // their midpoint, as the corner closure takes it.
    let NewCurve::Pieces(pieces, _) =
        work.section(gap_edge(body, ra)?, ra.face, rb.face, corners)?
    else {
        return Ok(None);
    };
    let mid = Point3::new(0.5 * (j.x + t.x), 0.5 * (j.y + t.y), 0.5 * (j.z + t.z));
    let mut found = None;
    for pc in pieces {
        if pc.contact == Contact::Tangent
            || pc.curve.invert(j, None)?.foot().distance > tol
            || pc.curve.invert(t, None)?.foot().distance > tol
        {
            continue;
        }
        if let Some(a) = arc(work, &pc.curve, j, t, mid)? {
            if found.is_some() {
                return Ok(None);
            }
            found = Some(a);
        }
    }
    let Some((curve, ivl)) = found else {
        return Ok(None);
    };
    let others: Vec<VertexId> = spoke_at
        .iter()
        .map(|&x| nth(runs, x).map(|r| r.junction))
        .collect::<Result<_, _>>()?;
    let keep = others.iter().copied().min().ok_or(LocalDefect::Boundary)?;
    let moved: BTreeMap<VertexId, Point3> = others.iter().map(|&x| (x, t)).collect();
    let Some(spokes) = extend(work, spokes, &moved, prior)? else {
        return Ok(None);
    };
    let last = ra
        .bounds
        .len()
        .checked_sub(1)
        .ok_or(LocalDefect::Boundary)?;
    Ok(Some(Candidate {
        survivor: others.iter().map(|&x| (x, keep)).collect(),
        places: BTreeMap::from([(keep, t)]),
        spokes,
        edges: vec![NewEdge {
            curve,
            cuts: vec![Cut {
                ivl,
                ends: [v, keep],
                at: [0, last],
            }],
            runs: [(q + 1) % 3, q],
        }],
    }))
}

/// Four runs with one junction kept (#26102: the gusset's base root round deleted beside the
/// wall root round it is mitred with, the round's end at the wall's foot, where the base's top,
/// the wall and the wall round meet): the kept junction, run `q`'s, has two edges off the gap
/// onto a face met only there. Two runs opposite each other meet in the side edge: runs `q`
/// and `q + 2` (`mirror` false) or `q + 1` and `q + 3` (`mirror` true). At its end `T` near
/// the kept junction the side run's spoke meets the side edge, which the kept junction reaches
/// by a new edge on the closed-form section of its own two runs' surfaces (the kept corner,
/// [`kept_corner`]); at its far end `T'` the other two spokes meet, both junctions merged
/// there, and the run between them closes to `T'` (the four-run collapse, [`meet_edge`]).
/// `None` where no such `T`, `T'` or arcs are
/// found. `spokes` are the three spokes with the run of each one's junction.
fn kept_side(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    (q, mirror): (usize, bool),
    (spokes, spoke_at): (&[(EdgeId, Curve)], &[usize]),
    corners: &[Point3; 8],
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Candidate>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let at = |i: usize| (q + i) % 4;
    let spoke = |j: usize| -> Option<&(EdgeId, Curve)> {
        spoke_at
            .iter()
            .position(|&x| x == j)
            .and_then(|i| spokes.get(i))
    };
    // The side edge's runs (`main`), the junction whose spoke ends it at `T`, the two whose
    // spokes end it at `T'`, and the runs meeting at each.
    let (main, near_j, far_j) = if mirror {
        ([at(1), at(3)], at(3), [at(2), at(1)])
    } else {
        ([at(0), at(2)], at(1), [at(2), at(3)])
    };
    let (Some(sn), Some(sf), Some(sg)) = (spoke(near_j), spoke(far_j[0]), spoke(far_j[1])) else {
        return Ok(None);
    };
    let junction = |j: usize| -> Result<(VertexId, Point3), LocalError> {
        let v = nth(runs, j)?.junction;
        Ok((v, body.vertex(v).ok_or_else(|| absent(v.into()))?.point()))
    };
    let on_all = |work: &mut Work<'_, '_>, p: Point3, of: &[usize]| -> Result<bool, LocalError> {
        for &r in of {
            let s = work.surface_of(nth(runs, r)?.face)?.clone();
            if work.foot(&s, p)?.1 > tol {
                return Ok(false);
            }
        }
        Ok(true)
    };
    let s_main = work.surface_of(nth(runs, main[0])?.face)?.clone();
    let (vn, pn) = junction(near_j)?;
    let Some(t) = work.hit(&sn.1, &s_main, pn, corners)? else {
        return Ok(None);
    };
    let (vf, pf) = junction(far_j[0])?;
    let Some(t2) = work.hit(&sf.1, &s_main, pf, corners)? else {
        return Ok(None);
    };
    let (vg, _) = junction(far_j[1])?;
    // `T` is on every run's face but the one across from it, `T'` likewise.
    let (skip_near, skip_far) = if mirror {
        (at(2), at(0))
    } else {
        (at(3), at(1))
    };
    let others = [at(0), at(1), at(2), at(3)];
    let near_runs: Vec<usize> = others.into_iter().filter(|&r| r != skip_near).collect();
    let far_runs: Vec<usize> = others.into_iter().filter(|&r| r != skip_far).collect();
    if work.foot_on(&sg.1, t2)?.foot().distance > tol
        || !on_all(work, t, &near_runs)?
        || !on_all(work, t2, &far_runs)?
    {
        return Ok(None);
    }
    let (v, j) = junction(q)?;
    if j.distance(t) <= tol || t.distance(t2) <= tol {
        return Ok(None);
    }
    // The side edge: the arc of the main runs' section from `T'` to `T` (`mirror`: `T` to
    // `T'`) on the deleted strip's side, as the four-run collapse takes it.
    let (ra, rb) = (nth(runs, main[0])?, nth(runs, main[1])?);
    let NewCurve::Pieces(pieces, _) =
        work.section(gap_edge(body, ra)?, ra.face, rb.face, corners)?
    else {
        return Ok(None);
    };
    let Some(pc) = piece_through(work, &pieces, &[(t, tol), (t2, tol)]) else {
        return Ok(None);
    };
    if pc.contact == Contact::Tangent {
        return Ok(None);
    }
    let near = [
        edge_middle(body, gap_edge(body, ra)?)?,
        edge_middle(body, gap_edge(body, rb)?)?,
    ];
    let (from, to) = if mirror { (t, t2) } else { (t2, t) };
    let Some((side_curve, side_ivl)) = arc_near(work, &pc.curve.clone(), from, to, &near)? else {
        return Ok(None);
    };
    // The kept junction's edge: the arc of its own two runs' section from `T` to it.
    let (rq, rq1) = (nth(runs, at(0))?, nth(runs, at(1))?);
    let NewCurve::Pieces(pieces, _) =
        work.section(gap_edge(body, rq)?, rq.face, rq1.face, corners)?
    else {
        return Ok(None);
    };
    let mid = Point3::new(0.5 * (j.x + t.x), 0.5 * (j.y + t.y), 0.5 * (j.z + t.z));
    let mut found = None;
    for pc in pieces {
        if pc.contact == Contact::Tangent
            || pc.curve.invert(j, None)?.foot().distance > tol
            || pc.curve.invert(t, None)?.foot().distance > tol
        {
            continue;
        }
        if let Some(a) = arc(work, &pc.curve, t, j, mid)? {
            if found.is_some() {
                return Ok(None);
            }
            found = Some(a);
        }
    }
    let Some((kept_curve, kept_ivl)) = found else {
        return Ok(None);
    };
    let keep_far = vf.min(vg);
    let moved: BTreeMap<VertexId, Point3> = BTreeMap::from([(vn, t), (vf, t2), (vg, t2)]);
    let all = [sn.clone(), sf.clone(), sg.clone()];
    let Some(spokes) = extend(work, &all, &moved, prior)? else {
        return Ok(None);
    };
    // Run `q` ends at the kept junction and run `q + 1` starts there; each takes its edges in
    // its own order (the side edge before the kept one on run `q`, after it on run `q + 1`).
    let kept_edge = NewEdge {
        curve: kept_curve,
        cuts: vec![Cut {
            ivl: kept_ivl,
            ends: [vn, v],
            at: [0, 0],
        }],
        runs: [at(0), at(1)],
    };
    let side_edge = NewEdge {
        curve: side_curve,
        cuts: vec![Cut {
            ivl: side_ivl,
            ends: if mirror {
                [vn, keep_far]
            } else {
                [keep_far, vn]
            },
            at: [0, 0],
        }],
        runs: main,
    };
    let edges = if mirror {
        vec![kept_edge, side_edge]
    } else {
        vec![side_edge, kept_edge]
    };
    Ok(Some(Candidate {
        survivor: BTreeMap::from([(vn, vn), (vf, keep_far), (vg, keep_far)]),
        places: BTreeMap::from([(vn, t), (keep_far, t2)]),
        spokes,
        edges,
    }))
}

/// The curve a NURBS spoke runs on past its knots: the piece of its two faces' meet (their
/// surfaces as the operation holds them, a NURBS neighbour's continued) through both its
/// ends, turned to run as it does. The pin extends the surfaces and intersects them
/// (`RingFilletRemoval::find_side_edge_extension`, `SmFeatureExecutive`'s extended
/// surfaces); a NURBS edge curve itself stops at its knots, so a meet past them is found on
/// the faces' meet. `None` for any other curve, which runs on as it is, and where no piece
/// passes through both ends (the spoke keeps its curve, as before).
/// The curve a spoke runs on: the edge's own, except a seam written as a spline, which runs
/// on its surface's closed-form line ([`seam_iso`]). Decided before any tracing.
fn spoke_curve(
    work: &mut Work<'_, '_>,
    s: EdgeId,
    curve: &Curve,
    interval: Extent1d,
) -> Result<Curve, LocalError> {
    if let Curve::Nurbs(n) = curve {
        let [fa, fb] = work.fins(s)?;
        if fa == fb
            && let Some(iso) = seam_iso(work, fa, n, curve, interval)?
        {
            return Ok(iso);
        }
    }
    Ok(curve.clone())
}

/// The closed-form line a spline seam runs on (the pin's ring removal, `SeamIso` with
/// `extend_line_seam` and `extend_circular_seam` in `blend/fillet_removal/ring.rs`): the seam
/// of one face on a sphere, a torus (major radius above minor), a cylinder or a cone lies on
/// the meridian or ruling in the half-plane through the axis that holds it. A file may write
/// that seam as a spline, which its two fins on the one face give no meet to trace by.
///
/// The half-plane is the one through the edge's middle. The spline lies in it to `allow` (the
/// tolerance, or the face's accuracy where wider) when every control point does and every
/// weight is positive, a NURBS curve lying in its control points' hull; the face's accuracy
/// holds it on the surface, so it is that surface's line in the half-plane, run the edge's
/// way. `None` otherwise, and the spline is kept.
fn seam_iso(
    work: &mut Work<'_, '_>,
    face: FaceId,
    n: &NurbsCurve<3>,
    curve: &Curve,
    interval: Extent1d,
) -> Result<Option<Curve>, LocalError> {
    let f = work.body.face(face).ok_or_else(|| absent(face.into()))?;
    let allow = work.tol.max(f.accuracy().map_or(0.0, |a| a.length().mm()));
    let surface = work.surface_of(face)?;
    let frame = match surface {
        Surface::Sphere(s) => *s.frame(),
        Surface::Torus(t) if t.major().mm() > t.minor().mm() => *t.frame(),
        Surface::Cylinder(c) => *c.frame(),
        Surface::Cone(c) => *c.frame(),
        _ => return Ok(None),
    };
    if n.weights()
        .is_some_and(|w| w.iter().any(|&w| w <= 0.0 || w.is_nan()))
    {
        return Ok(None);
    }
    let (o, z) = (frame.origin(), frame.z().as_vec());
    let rel = curve.point(interval.mid()) - o;
    let Some(d) = (rel - z * rel.dot(z)).normalized() else {
        return Ok(None);
    };
    let d = d.as_vec();
    let Some(normal) = z.cross(d).normalized() else {
        return Ok(None);
    };
    let normal = normal.as_vec();
    for p in n.points() {
        let q = Point3::new(p[0], p[1], p[2]) - o;
        if q.dot(normal).abs() > allow || q.dot(d) < -allow {
            return Ok(None);
        }
    }
    let line = |at: Point3, along: Vec3| scx_curve::Line::new(at, along).ok().map(Curve::Line);
    let circle = |at: Point3, r: Length| {
        Frame::new(at, normal, d)
            .and_then(|fr| scx_curve::Circle::new(fr, r, Sense::Forward).ok())
            .map(Curve::Circle)
    };
    let iso = match surface {
        Surface::Sphere(s) => circle(o, s.radius()),
        Surface::Torus(t) => circle(o + d * t.major().mm(), t.minor()),
        Surface::Cylinder(c) => line(o + d * c.radius().mm(), z),
        Surface::Cone(c) => line(o + d * c.radius().mm(), z + d * c.slope()),
        _ => None,
    };
    let Some(iso) = iso else { return Ok(None) };
    let t0 = interval.min();
    let at = work.foot_on(&iso, curve.point(t0))?.foot().at;
    let along = curve.jet::<1>(t0, Approach::Above).d[0];
    let ahead = iso.jet::<1>(at, Approach::Above).d[0].dot(along) > 0.0;
    Ok(Some(if ahead { iso } else { iso.reversed() }))
}

fn run_on(
    work: &mut Work<'_, '_>,
    e: EdgeId,
    curve: &Curve,
    corners: &[Point3; 8],
) -> Result<Option<Curve>, LocalError> {
    if !matches!(curve, Curve::Nurbs(_)) {
        return Ok(None);
    }
    let edge = work.body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { interval, .. } = &edge.geometry().shape else {
        return Ok(None);
    };
    let (t0, t1) = (interval.min(), interval.max());
    let ends = [curve.point(t0), curve.point(t1)];
    let [fa, fb] = work.fins(e)?;
    if fa == fb
        && let Curve::Nurbs(n) = curve
        && let Some(iso) = seam_iso(work, fa, n, curve, *interval)?
    {
        return Ok(Some(iso));
    }
    let NewCurve::Pieces(pieces, _) = work.section(e, fa, fb, corners)? else {
        return Ok(None);
    };
    // Each end is on the meet within the tolerance or within its vertex's recorded accuracy,
    // whichever is wider: a vertex recorded off its edges by that much stands for any point
    // so near (a rolling ball's corner read from a file).
    let reach = |v: VertexId| -> Result<f64, LocalError> {
        let x = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let acc = x.accuracy().map_or(0.0, |r| r.acc.length().mm());
        Ok(work.tol.max(acc))
    };
    let [v0, v1] = edge.geometry().ends;
    let on = [(ends[0], reach(v0)?), (ends[1], reach(v1)?)];
    let Some(pc) = piece_through(work, &pieces, &on) else {
        return Ok(None);
    };
    let on = pc.curve.clone();
    let a = work.foot_on(&on, ends[0])?.foot().at;
    let b = work.foot_on(&on, ends[1])?.foot().at;
    // Its run from the first end toward the second, as the spoke's; a closed meet (a period,
    // or a curve closed on a point, whose point there has two parameters) by its direction
    // there.
    let ahead = if on.domain().period().is_none() && closure(&on, work.tol).is_none() {
        b > a
    } else {
        let d = curve.jet::<1>(t0, Approach::Above).d[0];
        on.jet::<1>(a, Approach::Above).d[0].dot(d) > 0.0
    };
    Ok(Some(if ahead { on } else { on.reversed() }))
}

/// Four runs closing to an edge between runs `t` and `t + 2`.
fn meet_edge(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    carried: &[Carry],
    corners: &[Point3; 8],
    t: usize,
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Candidate>, LocalError> {
    let body = work.body;
    let at = |i: usize| i % 4;
    let tol = work.tol;
    // Point A where runs t, t+1, t+2 meet; point B where t+2, t+3, t meet. Each is where its
    // spoke crosses the far run's surface on the other spoke of the pair too (not another
    // branch of the same surfaces), nearest its old junction first.
    let mut hits: Vec<(Point3, Vec<Point3>)> = Vec::with_capacity(2);
    for (i, far, also) in [(t, at(t + 2), at(t + 1)), (at(t + 2), t, at(t + 3))] {
        let j = nth(runs, i)?.junction;
        let old = body.vertex(j).ok_or_else(|| absent(j.into()))?.point();
        let s = work.surface_of(nth(runs, far)?.face)?.clone();
        let other = &nth(spokes, also)?.1;
        let mut on = Vec::new();
        for p in work.hits(&nth(spokes, i)?.1, &s, old, corners)? {
            if work.foot_on(other, p)?.foot().distance <= tol {
                on.push(p);
            }
        }
        if on.is_empty() {
            return Ok(None);
        }
        hits.push((old, on));
    }
    let [(old_a, ref at_a), (old_b, ref at_b)] = hits[..] else {
        return Err(LocalDefect::Boundary.into());
    };
    // The new edge on runs t and t+2's surfaces, from B to A.
    let (ft, fo) = (nth(runs, t)?.face, nth(runs, at(t + 2))?.face);
    let gap_edge = gap_edge(body, nth(runs, t)?)?;
    // A and B close on one piece of that section. A spoke crossing the far surface more than
    // once (a line through a cylinder) gives more than one pair: of the pairs that close, the
    // one nearest the old junctions (PF1795: a bevel's side meets its round's circle nearer
    // its old end on the circle's far crossing, the round's arc meets the side on the near
    // one). Every pair is decided exactly; with one crossing each there is one pair, held to
    // the piece below as before.
    let mut pieces = None;
    let (pa, pb) = if let ([pa], [pb]) = (&at_a[..], &at_b[..]) {
        (*pa, *pb)
    } else {
        let NewCurve::Pieces(found, _) = work.section(gap_edge, ft, fo, corners)? else {
            return Ok(None);
        };
        let mut pairs: Vec<(f64, Point3, Point3)> = at_a
            .iter()
            .flat_map(|&pa| {
                at_b.iter()
                    .map(move |&pb| (pa.distance(old_a) + pb.distance(old_b), pa, pb))
            })
            .filter(|(_, pa, pb)| pa.distance(*pb) > tol)
            .collect();
        pairs.sort_by(|x, y| x.0.total_cmp(&y.0));
        let Some(&(_, pa, pb)) = pairs
            .iter()
            .find(|(_, pa, pb)| piece_through(work, &found, &[(*pa, tol), (*pb, tol)]).is_some())
        else {
            return Ok(None);
        };
        pieces = Some(found);
        (pa, pb)
    };
    // The intersection tolerance bounds the surface residual.
    // The length of a straight ridge uses the coincidence zone.
    let reach = if spokes.iter().all(|(_, c)| matches!(c, Curve::Line(_)))
        && runs.iter().all(|r| {
            body.face(r.face)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        }) {
        work.res.zone().mm()
    } else {
        tol
    };
    if pa.distance(pb) <= reach {
        return Ok(None);
    }
    let (ja, jb) = (
        [nth(runs, t)?.junction, nth(runs, at(t + 1))?.junction],
        [
            nth(runs, at(t + 2))?.junction,
            nth(runs, at(t + 3))?.junction,
        ],
    );
    let (va, vb) = (ja[0].min(ja[1]), jb[0].min(jb[1]));
    // A carried seam stands on run t or t + 2 and runs up to the other's surface.
    let mut lifted: Vec<(Point3, &Carry)> = Vec::with_capacity(carried.len());
    for c in carried {
        let far = if c.run == t {
            at(t + 2)
        } else if c.run == at(t + 2) {
            t
        } else {
            return Ok(None);
        };
        let s = work.surface_of(nth(runs, far)?.face)?.clone();
        let old = body
            .vertex(c.vertex)
            .ok_or_else(|| absent(c.vertex.into()))?
            .point();
        let Some(q) = work.hit(&c.curve, &s, old, corners)? else {
            return Ok(None);
        };
        lifted.push((q, c));
    }
    let mut moved = BTreeMap::new();
    for j in ja {
        moved.insert(j, pa);
    }
    for j in jb {
        moved.insert(j, pb);
    }
    for (q, c) in &lifted {
        moved.insert(c.vertex, *q);
    }
    if let Some(seen) = &mut work.proposed {
        seen.push(moved.clone());
    }
    let mut all = spokes.to_vec();
    all.extend(carried.iter().map(|c| (c.seam, c.curve.clone())));
    let Some(spokes) = extend(work, &all, &moved, prior)? else {
        return Ok(None);
    };
    let pieces = if let Some(pieces) = pieces {
        pieces
    } else {
        let NewCurve::Pieces(pieces, _) = work.section(gap_edge, ft, fo, corners)? else {
            return Ok(None);
        };
        pieces
    };
    let on: Vec<Point3> = [pa, pb]
        .into_iter()
        .chain(lifted.iter().map(|(q, _)| *q))
        .collect();
    let on: Vec<(Point3, f64)> = on.into_iter().map(|p| (p, work.tol)).collect();
    let Some(pc) = piece_through(work, &pieces, &on) else {
        return Ok(None);
    };
    if pc.contact == Contact::Tangent {
        return Err(DeleteUnsupported::TangentMeet { edge: gap_edge }.into());
    }
    // The new edge stands for runs t and t + 2, so it is the arc on the deleted strip's side:
    // the one whose middle is nearest the middle of either run's gap edge. One run's gap edge
    // may run far along the strip, its middle off the arc's side (a plane run along a slot
    // whose bore is the other run: extended_surface_7_LShape_I); the bore's own rim is on it.
    // The junctions' centroid is not that side when the strip turns more than half way round
    // (a round of three quarters of a post's rim, the pin's #17650): its ends' centroid lies
    // off the short arc's middle. With seams carried, the arc through their new points.
    let (curve, ivl) = if lifted.is_empty() {
        let near = [
            edge_middle(body, gap_edge)?,
            edge_middle(body, self::gap_edge(body, nth(runs, at(t + 2))?)?)?,
        ];
        let Some(a) = arc_near(work, &pc.curve, pb, pa, &near)? else {
            return Ok(None);
        };
        a
    } else {
        let qs: Vec<Point3> = lifted.iter().map(|(q, _)| *q).collect();
        let Some(a) = arc_through(work, &pc.curve, pb, pa, &qs)? else {
            return Ok(None);
        };
        a
    };
    let Some(cuts) = cut_at(work, &curve, ivl, &lifted, [vb, va], [t, at(t + 2)])? else {
        return Ok(None);
    };
    let mut survivor = BTreeMap::new();
    for j in ja {
        survivor.insert(j, va);
    }
    for j in jb {
        survivor.insert(j, vb);
    }
    let mut places = BTreeMap::from([(va, pa), (vb, pb)]);
    places.extend(lifted.iter().map(|(q, c)| (c.vertex, *q)));
    Ok(Some(Candidate {
        survivor,
        places,
        spokes,
        edges: vec![NewEdge {
            curve,
            cuts,
            runs: [t, at(t + 2)],
        }],
    }))
}

/// Of the two pairs of a four-run collapse that both close ([`meet_edge`] for `t` 0 and 1),
/// the one every spoke meets first (PF4140): the index in `found` of the candidate that moves
/// each junction, along its spoke and the same way as the other candidate, the shorter
/// distance. Run on from its junction, a spoke lies on its two runs' faces until it meets the
/// first far face; the other pair's meet lies past that, so its patch crosses the first pair's
/// faces (a narrow flat across a block's corner whose top rises away from the flat: the two
/// sides meet at the sharp corner, the top and the bottom only far beyond it). `None` where
/// the spokes disagree, a junction stays put or the two move it opposite ways, or a spoke is
/// periodic (its parameter has no one order): the collapse stays ambiguous. Decided on the
/// spokes' own parameters, no constant.
fn met_first(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    found: &[Candidate],
) -> Result<Option<usize>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    if runs.len() != 4 || spokes.len() != 4 || found.len() != 2 {
        return Ok(None);
    }
    let mut pick: Option<usize> = None;
    for (r, (_, curve)) in runs.iter().zip(spokes) {
        if matches!(curve.domain(), ParamDomain::Periodic { .. }) {
            return Ok(None);
        }
        let j = r.junction;
        let old = body.vertex(j).ok_or_else(|| absent(j.into()))?.point();
        let at_old = work.foot_on(curve, old)?.foot().at;
        let mut moves = [0.0; 2];
        for (m, c) in moves.iter_mut().zip(found) {
            let place = c
                .survivor
                .get(&j)
                .and_then(|s| c.places.get(s))
                .ok_or(LocalDefect::Boundary)?;
            let foot = work.foot_on(curve, *place)?;
            let foot = foot.foot();
            if foot.distance > tol || place.distance(old) <= tol {
                return Ok(None);
            }
            *m = foot.at - at_old;
        }
        let [m0, m1] = moves;
        if m0.signum() != m1.signum() || m0.abs() == m1.abs() {
            return Ok(None);
        }
        let first = usize::from(m1.abs() < m0.abs());
        if pick.is_some_and(|p| p != first) {
            return Ok(None);
        }
        pick = Some(first);
    }
    Ok(pick)
}

/// A vertex inside a run met by the run face's own seam alone (#23106: a cylinder's seam on a
/// rim round's rail), carried up the seam to the new edge, which it cuts.
struct Carry {
    /// The run it stands in.
    run: usize,
    /// The bound of the run (by its index in the run) that ends at it.
    after: usize,
    vertex: VertexId,
    seam: EdgeId,
    curve: Curve,
}

/// The carry of `vertex`, met by `seam` inside run `run` after its bound `after`.
fn own_seam(
    body: &Brep,
    run: usize,
    after: usize,
    vertex: VertexId,
    seam: EdgeId,
) -> Result<Carry, LocalError> {
    let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
    let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
        return Err(DeleteUnsupported::Junction { vertex }.into());
    };
    Ok(Carry {
        run,
        after,
        vertex,
        seam,
        curve: curve.clone(),
    })
}

/// The cause of a junction refused at `v`: the first carried seam's vertex where one came
/// before it (the vertex main refused at).
fn junction_at(carried: &[Carry], v: VertexId) -> LocalError {
    DeleteUnsupported::Junction {
        vertex: carried.first().map_or(v, |c| c.vertex),
    }
    .into()
}

/// A collapse's new edge, cut at the seams carried onto it.
struct NewEdge {
    curve: Curve,
    cuts: Vec<Cut>,
    /// The run it replaces forwards and the one it replaces reversed.
    runs: [usize; 2],
}

impl NewEdge {
    /// Puts the edge's pieces into `plan`, in place of its two runs' bounds (whose edits are
    /// there already); the box they add. The forward run takes the pieces in order, the
    /// reversed one backwards, each where its bound stood.
    fn write(&self, held: Held, runs: &[Run], plan: &mut Plan) -> Result<Extent3d, LocalError> {
        let base = plan.edges.len();
        for cut in &self.cuts {
            plan.edges.push((self.curve.clone(), cut.ivl, cut.ends));
        }
        let mut put = |run: usize, at: usize, j: usize, sense: Sense| -> Result<(), LocalError> {
            let r = nth(runs, run)?;
            let b = nth(&r.bounds, at)?;
            plan.edits
                .get_mut(&(r.face, b.lp))
                .ok_or(LocalDefect::Boundary)?
                .new
                .entry(b.pos)
                .or_default()
                .push((Ins::New(base + j), sense));
            Ok(())
        };
        for (j, cut) in self.cuts.iter().enumerate() {
            put(self.runs[0], cut.at[0], j, Sense::Forward)?;
        }
        for (j, cut) in self.cuts.iter().enumerate().rev() {
            put(self.runs[1], cut.at[1], j, Sense::Reversed)?;
        }
        let mut patch: Option<Extent3d> = None;
        for cut in &self.cuts {
            let b = held.curve(&self.curve, cut.ivl.min(), cut.ivl.max())?;
            patch = Some(patch.map_or(b, |p| p.union(b)));
        }
        patch.ok_or_else(|| LocalDefect::Boundary.into())
    }
}

/// One piece of a new edge, from its start to its end along the curve, and the bound (by
/// index in each of the two runs) whose place it takes.
struct Cut {
    ivl: Extent1d,
    ends: [VertexId; 2],
    at: [usize; 2],
}

/// The arc of `c` from `from` to `to` (either sense of `c`) that holds every point of
/// `through` inside it.
fn arc_through(
    work: &mut Work<'_, '_>,
    c: &Curve,
    from: Point3,
    to: Point3,
    through: &[Point3],
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    for cand in [c.clone(), c.reversed()] {
        let Some(ivl) = span_of(work, &cand, from, to)? else {
            continue;
        };
        let mut inside = true;
        for &q in through {
            let t = within(&cand, ivl.min(), work.foot_on(&cand, q)?.foot().at);
            inside &= t > ivl.min() && t < ivl.max();
        }
        if inside {
            return Ok(Some((cand, ivl)));
        }
    }
    Ok(None)
}

/// The interval of `c` from `from` to `to`, a closed curve's taken onwards from `from`.
fn span_of(
    work: &mut Work<'_, '_>,
    c: &Curve,
    from: Point3,
    to: Point3,
) -> Result<Option<Extent1d>, LocalError> {
    let t0 = work.foot_on(c, from)?.foot().at;
    let mut t1 = work.foot_on(c, to)?.foot().at;
    if let Some(per) = c.domain().period() {
        while t1 <= t0 {
            t1 += per;
        }
        while t1 > t0 + per {
            t1 -= per;
        }
    }
    Ok(if t1 > t0 { Extent1d::new(t0, t1) } else { None })
}

/// `t` taken into the period of `c` from `t0`.
fn within(c: &Curve, t0: f64, t: f64) -> f64 {
    let Some(per) = c.domain().period() else {
        return t;
    };
    let mut t = t;
    while t < t0 {
        t += per;
    }
    while t >= t0 + per {
        t -= per;
    }
    t
}

/// The new edge `ivl` of `curve` from `ends[0]` to `ends[1]` cut at the carried seams' new
/// points, each piece with the bound of each run whose place it takes: run `runs[0]` runs
/// along the curve, `runs[1]` against it. `None` when a run's seams come in the wrong order.
fn cut_at(
    work: &mut Work<'_, '_>,
    curve: &Curve,
    ivl: Extent1d,
    lifted: &[(Point3, &Carry)],
    ends: [VertexId; 2],
    runs: [usize; 2],
) -> Result<Option<Vec<Cut>>, LocalError> {
    let mut at: Vec<(f64, &Carry)> = Vec::with_capacity(lifted.len());
    for (q, c) in lifted {
        at.push((
            within(curve, ivl.min(), work.foot_on(curve, *q)?.foot().at),
            c,
        ));
    }
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Each run's seams in its own order: along the curve for the first, against it for the
    // second.
    for (k, &r) in runs.iter().enumerate() {
        let mine = at.iter().filter(|(_, c)| c.run == r).map(|(_, c)| c.after);
        let ordered = if k == 0 {
            mine.is_sorted_by(|a, b| a < b)
        } else {
            mine.is_sorted_by(|a, b| a > b)
        };
        if !ordered {
            return Ok(None);
        }
    }
    let mut stops: Vec<(f64, VertexId)> = vec![(ivl.min(), ends[0])];
    stops.extend(at.iter().map(|(t, c)| (*t, c.vertex)));
    stops.push((ivl.max(), ends[1]));
    let mut cuts = Vec::with_capacity(stops.len() - 1);
    for (j, w) in stops.windows(2).enumerate() {
        let (Some(&(a, va)), Some(&(b, vb))) = (w.first(), w.get(1)) else {
            return Err(LocalDefect::Boundary.into());
        };
        let Some(piece) = Extent1d::new(a, b).filter(|_| b > a) else {
            return Ok(None);
        };
        // The bound a piece takes the place of: past the run's last seam before it, which
        // is the nearest one behind it along the curve for the first run, ahead for the second.
        let (behind, ahead) = at.split_at(j);
        let past = |c: Option<&(f64, &Carry)>| c.map_or(0, |(_, c)| c.after + 1);
        let fwd = past(behind.iter().rfind(|(_, c)| c.run == runs[0]));
        let rev = past(ahead.iter().find(|(_, c)| c.run == runs[1]));
        cuts.push(Cut {
            ivl: piece,
            ends: [va, vb],
            at: [fwd, rev],
        });
    }
    Ok(Some(cuts))
}

/// The first gap edge of a run (named by causes about its face pair).
fn gap_edge(body: &Brep, r: &Run) -> Result<EdgeId, LocalError> {
    let b = *nth(&r.bounds, 0)?;
    body.face(b.face)
        .and_then(|f| f.record().loops.get(b.lp))
        .and_then(|l| l.uses.get(b.pos))
        .map(|u| u.edge)
        .ok_or_else(|| LocalDefect::Boundary.into())
}

/// Edges' new curves and intervals, by edge.
type Extended = BTreeMap<EdgeId, (Curve, Extent1d)>;

/// The spokes' new intervals with their junctions moved, `None` when one would run
/// backwards or shrink to a point. `prior` holds the places earlier closures gave, so a spoke
/// between two gaps takes both its new ends. A periodic spoke whose new ends passed each
/// other is refused ([`ReplaceRefusal::EndsPassed`], or `SeamPassed`; [`Work::passed_ends`]).
// perf: two feet per open periodic spoke, on every extension; PF3477.
fn extend(
    work: &mut Work<'_, '_>,
    spokes: &[(EdgeId, Curve)],
    moved: &BTreeMap<VertexId, Point3>,
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Extended>, LocalError> {
    let mut all = prior.clone();
    all.extend(moved.iter().map(|(v, p)| (*v, *p)));
    let mut out = BTreeMap::new();
    for (e, curve) in spokes {
        let body = work.body;
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        // A spoke given a curve other than its own (a NURBS spoke run on, [`run_on`]) runs
        // on that one.
        let given = match &edge.geometry().shape {
            EdgeShape::Curve { curve: own, .. } if own != curve => {
                Some(NewCurve::Given(curve.clone()))
            }
            _ => None,
        };
        match work.edge(*e, given.as_ref(), &all) {
            Ok(ci) => {
                out.insert(*e, ci);
            }
            Err(LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
                ..
            }))) => return Ok(None),
            Err(e) => return Err(e),
        }
    }
    // A periodic spoke whose new ends passed each other (PF3477): `Work::edge` gives it the
    // rest of the turn, the long way round. Refused as every replacement refuses it
    // (PF1747, the pin's `Winds`), from the ends' places, before anything is built.
    if let Some(refusal) = work.passed_ends(&out)? {
        return Err(refusal.into());
    }
    Ok(Some(out))
}

/// The middle of edge `e`'s curve.
fn edge_middle(body: &Brep, e: EdgeId) -> Result<Point3, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    match &edge.geometry().shape {
        EdgeShape::Curve { curve, interval } => Ok(curve.point(interval.mid())),
        EdgeShape::Collapsed => Err(LocalDefect::Boundary.into()),
    }
}

/// The arc of `c` from `from` to `to` (either sense of `c`) whose middle is nearest `near`.
fn arc(
    work: &mut Work<'_, '_>,
    c: &Curve,
    from: Point3,
    to: Point3,
    near: Point3,
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    arc_near(work, c, from, to, &[near])
}

/// [`arc`], the arc whose middle is nearest any of `near`.
fn arc_near(
    work: &mut Work<'_, '_>,
    c: &Curve,
    from: Point3,
    to: Point3,
    near: &[Point3],
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    let mut best: Option<(f64, Curve, Extent1d)> = None;
    for cand in [c.clone(), c.reversed()] {
        let Some(ivl) = span_of(work, &cand, from, to)? else {
            continue;
        };
        let m = cand.point(ivl.mid());
        let d = near
            .iter()
            .map(|q| m.distance(*q))
            .fold(f64::INFINITY, f64::min);
        if best.as_ref().is_none_or(|(bd, ..)| d < *bd) {
            best = Some((d, cand, ivl));
        }
    }
    Ok(best.map(|(_, c, i)| (c, i)))
}

/// What a spoke gains on `curve` running `new` past its `old` run, at either end: each part's
/// parameters and box. A growth within the tolerance adds nothing: an end that stays, its
/// parameter read back a rounding past the old one, would otherwise stretch a box to that far
/// end (and count as growth against a reach).
fn growth(
    work: &Work<'_, '_>,
    curve: &Curve,
    new: Extent1d,
    old: Extent1d,
) -> Result<Vec<(f64, f64, Extent3d)>, LocalError> {
    let mut out = Vec::new();
    for (lo, hi) in [(new.min(), old.min()), (old.max(), new.max())] {
        if lo < hi {
            let part = enclose(curve, lo, hi)?;
            if part.max_length() > work.tol {
                out.push((lo, hi, work.held.curve_from(part, curve, lo, hi)?));
            }
        }
    }
    Ok(out)
}

/// The box of `c` over `[a, b]`: a circle's or an ellipse's by its extremes
/// ([`Curve::enclose_tight_over`]), any other curve's by its enclosure.
fn enclose(c: &Curve, a: f64, b: f64) -> Result<Extent3d, LocalError> {
    let p = c.enclose_tight_over(a, b);
    Ok(Extent3d::from_intervals(span(p.x)?, span(p.y)?, span(p.z)?))
}

/// LO3's causes that name a face pair said as the deletion's own.
fn lift(e: LocalError) -> LocalError {
    match e {
        LocalError::Unsupported(LocalCause::Replace(u)) => match u {
            ReplaceUnsupported::NonManifold { edge } => {
                DeleteUnsupported::NonManifold { edge }.into()
            }
            other => LocalError::Unsupported(LocalCause::Replace(other)),
        },
        other => other,
    }
}

/// Builds the plan in one draft.
fn apply(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    plan: &Plan,
    facing: Facing,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, scx_brep::Changes, Vec<Raise>, bool), LocalError> {
    let mut draft = body.edit();
    // New edges first, so the loops can use them.
    let mut new_ids = Vec::new();
    let mut fresh_ends: BTreeMap<(usize, usize), VertexId> = BTreeMap::new();
    for (p, uses) in &plan.fresh {
        let v = draft
            .add_vertex(VertexRecord::new(*p))
            .map_err(LocalDefect::Full)?;
        for &u in uses {
            fresh_ends.insert(u, v);
        }
    }
    for (idx, (curve, interval, ends)) in plan.edges.iter().enumerate() {
        let mut ends = ends.map(|v| *plan.merges.get(&v).unwrap_or(&v));
        for (slot, end) in ends.iter_mut().enumerate() {
            if let Some(v) = fresh_ends.get(&(idx, slot)) {
                *end = *v;
            }
        }
        let mut geom = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: *interval,
            },
            ends,
        );
        geom.accuracy = plan.records.get(&idx).cloned();
        let id = draft.add_edge(geom).map_err(LocalDefect::Full)?;
        new_ids.push(id);
    }
    for &m in &plan.unbuilt {
        cx.settle_mark(m, None);
    }
    let mut pole_ids = Vec::with_capacity(plan.poles.len());
    for &(idx, slot) in &plan.poles {
        let at = draft
            .edge(*nth(&new_ids, idx)?)
            .and_then(|e| e.geometry().ends.get(slot).copied())
            .ok_or(LocalDefect::Boundary)?;
        let id = draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [at, at]))
            .map_err(LocalDefect::Full)?;
        pole_ids.push(id);
    }
    let mut by_face: BTreeMap<FaceId, Vec<(usize, &LoopEdit)>> = BTreeMap::new();
    for ((f, lp), ed) in &plan.edits {
        by_face.entry(*f).or_default().push((*lp, ed));
    }
    for (face, eds) in &by_face {
        // The edits run the way out; a face with its material in front takes each run of
        // new uses backwards and reversed. Each run stands for a block of uses taken out
        // around its position, so it lands in place either way.
        let flip = out_reversed(body, *face)?;
        draft
            .edit_face(*face, |r| {
                for (lp, ed) in eds {
                    let Some(l) = r.loops.get_mut(*lp) else {
                        continue;
                    };
                    let old = std::mem::take(&mut l.uses);
                    for (pos, u) in old.into_iter().enumerate() {
                        let mut run: Vec<(Ins, Sense)> =
                            ed.new.get(&pos).into_iter().flatten().copied().collect();
                        if flip {
                            run.reverse();
                            for (_, sense) in &mut run {
                                *sense = sense.reversed();
                            }
                        }
                        for (ins, sense) in run {
                            let e = match ins {
                                Ins::New(idx) => new_ids.get(idx).copied(),
                                Ins::Old(e) => Some(e),
                                Ins::Pole(k) => pole_ids.get(k).copied(),
                            };
                            if let Some(e) = e {
                                l.uses
                                    .push(EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN)));
                            }
                        }
                        if !ed.out.contains(&pos) {
                            l.uses.push(u);
                        }
                    }
                }
            })
            .ok_or_else(|| absent((*face).into()))?;
    }
    // Loops drop after the edits: both name loops by their place in the record before the
    // delete, so a face that loses one loop (its outer loop, rebuilt) and has another edited
    // (a hole's rim) keeps the edit on the loop it names.
    for (face, lps) in &plan.drops {
        draft
            .edit_face(*face, |r| {
                for &lp in lps.iter().rev() {
                    if lp < r.loops.len() {
                        r.loops.remove(lp);
                    }
                }
            })
            .ok_or_else(|| absent((*face).into()))?;
    }
    for NewLoop { face, first, uses } in &plan.loops {
        let mut run = uses.clone();
        if out_reversed(body, *face)? {
            run.reverse();
            for (_, sense) in &mut run {
                *sense = sense.reversed();
            }
        }
        let mut lp = Vec::with_capacity(run.len());
        for (idx, sense) in run {
            let e = *nth(&new_ids, idx)?;
            lp.push(EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN)));
        }
        draft
            .edit_face(*face, |r| {
                let at = if *first { 0 } else { r.loops.len() };
                r.loops.insert(at, LoopRecord::new(lp));
            })
            .ok_or_else(|| absent((*face).into()))?;
    }
    for (e, (curve, interval)) in &plan.spokes {
        let geom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        geom.ends = geom.ends.map(|v| *plan.merges.get(&v).unwrap_or(&v));
        scx_brep::op::rewrite(&mut geom.accuracy, None);
    }
    for (absorbed, survivor) in &plan.merges {
        draft
            .merge_vertex(*absorbed, *survivor)
            .ok_or_else(|| absent((*absorbed).into()))?;
    }
    for (v, p) in &plan.points {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        scx_brep::op::rewrite(&mut rec.accuracy, None);
    }
    // The deleted faces, their edges and the vertices left on no edge.
    let mut edges = BTreeSet::new();
    for &g in gone {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    let mut kept_ends = BTreeSet::new();
    // A cap's edges stay, as they are (protected from the heal).
    let capped = plan
        .caps
        .iter()
        .flat_map(|c| c.uses.iter().map(|(e, _)| *e));
    for e in plan.kept.iter().chain(&plan.left).copied().chain(capped) {
        edges.remove(&e);
        kept_ends.extend(body.edge(e).ok_or_else(|| absent(e.into()))?.ends());
    }
    let mut vertices = BTreeSet::new();
    for &e in &edges {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        for v in edge.ends() {
            let alone = !kept_ends.contains(&v)
                && body
                    .vertex(v)
                    .is_some_and(|x| x.edges().all(|o| edges.contains(&o.id())));
            if alone && !plan.merges.contains_key(&v) && !plan.points.contains_key(&v) {
                vertices.insert(v);
            }
        }
    }
    for &g in gone {
        draft.remove_face(g);
    }
    for &e in &edges {
        draft.remove_edge(e);
    }
    for &v in &vertices {
        draft.remove_vertex(v);
    }
    let mut caps = Vec::with_capacity(plan.caps.len());
    let mut pieces = Vec::new();
    for cap in &plan.caps {
        let rec = match &cap.on {
            CapOn::Plane(frame) => {
                let lp = cap
                    .uses
                    .iter()
                    .map(|&(e, sense)| EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN)))
                    .collect();
                FaceRecord::new(
                    Surface::Plane(Plane::new(*frame)),
                    cap.sides,
                    vec![LoopRecord::new(lp)],
                )
            }
            // Its loop and pcurves are the deleted face's, as they were: nothing to write.
            CapOn::Own(surface, lp) => FaceRecord::new(
                surface.clone(),
                cap.sides,
                vec![LoopRecord::new(lp.clone())],
            ),
            CapOn::Piece(surface, loops) => {
                let mut lps = Vec::with_capacity(loops.len());
                for l in loops {
                    let mut lp = Vec::with_capacity(l.len());
                    for &(ins, sense) in l {
                        let e = match ins {
                            Ins::Old(e) => e,
                            Ins::New(i) => *nth(&new_ids, i)?,
                            Ins::Pole(k) => *nth(&pole_ids, k)?,
                        };
                        lp.push(EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN)));
                    }
                    lps.push(LoopRecord::new(lp));
                }
                FaceRecord::new(surface.clone(), cap.sides, lps)
            }
        };
        let f = draft.add_face(rec).map_err(LocalDefect::Full)?;
        match cap.on {
            CapOn::Plane(frame) => caps.push((f, cap, frame)),
            CapOn::Piece(..) => pieces.push((f, cap)),
            CapOn::Own(..) => {}
        }
    }
    // Fused groups: each face takes its group's least face's surface (one set, exactly), so
    // the heal's merge on equal surfaces joins them across the kept edges.
    let mut root: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let find = |root: &BTreeMap<FaceId, FaceId>, mut f: FaceId| {
        while let Some(&r) = root.get(&f) {
            f = r;
        }
        f
    };
    for &(a, b) in &plan.fuse {
        let (ra, rb) = (find(&root, a), find(&root, b));
        if ra != rb {
            root.insert(ra.max(rb), ra.min(rb));
        }
    }
    let mut touched = plan.touched.clone();
    for (&f, x) in plan.wide.iter().chain(&plan.exact) {
        draft
            .edit_face(f, |rec| rec.surface = x.clone())
            .ok_or_else(|| absent(f.into()))?;
        touched.insert(f);
    }
    for &f in root.keys() {
        let r = find(&root, f);
        let surface = body
            .face(r)
            .ok_or_else(|| absent(r.into()))?
            .surface()
            .clone();
        draft
            .edit_face(f, |rec| rec.surface = surface)
            .ok_or_else(|| absent(f.into()))?;
        touched.insert(f);
    }
    // A face on a NURBS surface, or with a NURBS edge, has pcurves with no closed form: they
    // are fitted (FT6), as the face replacement's are. Analytic faces try exact trims first.
    let mut raised = Vec::new();
    for &f in &touched {
        pcurves(&mut draft, f, (plan, &new_ids), cx, budget, &mut raised)?;
    }
    // A cap's loop runs counter-clockwise about the way out (its uses are the deleted face's
    // read the way out), so its region is bounded about that normal: a loop that bounds a
    // hole about the plane's normal turns the plane over.
    for (f, cap, frame) in caps {
        pcurves(&mut draft, f, (plan, &new_ids), cx, budget, &mut raised)?;
        let rec = draft.face(f).ok_or_else(|| absent(f.into()))?.record();
        match rec.is_bounded_region() {
            Some(true) => {}
            Some(false) => {
                let turned = Surface::Plane(Plane::new(frame.half_turn_about_x()));
                draft
                    .edit_face(f, |r| r.surface = turned)
                    .ok_or_else(|| absent(f.into()))?;
                pcurves(&mut draft, f, (plan, &new_ids), cx, budget, &mut raised)?;
            }
            None => return Err(DeleteUnsupported::LoopSense { face: cap.of }.into()),
        }
    }
    // A patch piece's loops are the piece's as it lay on its ring, so its region is bounded
    // about its surface's normal as there.
    for (f, cap) in pieces {
        pcurves(&mut draft, f, (plan, &new_ids), cx, budget, &mut raised)?;
        let rec = draft.face(f).ok_or_else(|| absent(f.into()))?.record();
        if rec.is_bounded_region() != Some(true) {
            return Err(DeleteUnsupported::LoopSense { face: cap.of }.into());
        }
    }
    // A continued face whose uses stay on its own surface's domain keeps that surface: the
    // continued one is the same there, bit for bit, so the pcurves hold on it.
    for &f in plan.wide.keys() {
        let own = body
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .surface()
            .clone();
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        if uses_within(&rec.loops, &own) {
            rec.surface = own;
        }
    }
    let mut open: BTreeSet<EdgeId> = plan.spokes.keys().copied().collect();
    open.extend(new_ids.iter().copied());
    open.extend(plan.kept.iter().copied());
    open.extend(plan.open.iter().copied());
    let mut protected: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !open.contains(e) && !edges.contains(e))
        .collect();
    for &i in &plan.splits {
        protected.insert(*nth(&new_ids, i)?);
    }
    // A loop left open opens the solid its piece bounded: the regions on the deleted faces'
    // two sides become one and the shells are read again, as `remove_faces` does (PF2132).
    if !plan.opened.is_empty() {
        let regions = crate::remove::Regions::merged(body, &plan.opened);
        crate::remove::reshell_draft(&mut draft, &regions)?;
    }
    draft
        .heal(&protected, cx.doc)
        .map_err(LocalDefect::Absent)?;
    // caps on separate rims can leave the body in lumps (the pin's PlanarCap, PF1196)
    draft.split_lumps().map_err(LocalDefect::Full)?;
    // A feature's own faces closed round its hollow face into it: the region they bound is
    // turned the right way out, decided by the orientation check's own volume sign before the
    // finish (the pin orients its feature B-rep so, `stitch_and_orient`), not after a refusal.
    let turned = match facing {
        Facing::Out => false,
        Facing::Either => !draft
            .turn_inside_out(cx.doc)
            .map_err(LocalDefect::Reverse)?
            .is_empty(),
    };
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok((made, changes, raised, turned))
}

/// Writes face `f`'s pcurves, preferring exact analytic trims.
fn pcurves(
    draft: &mut Draft,
    f: FaceId,
    (plan, new_ids): (&Plan, &[EdgeId]),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    raised: &mut Vec<Raise>,
) -> Result<(), LocalError> {
    let fit_error = |e: scx_brep::PcurveWriteError| match e {
        _ if cx.stop.is_set() => LocalError::Stopped,
        scx_brep::PcurveWriteError::Fit {
            cause: scx_brep::FitCause::Stopped,
            ..
        } => LocalError::Stopped,
        scx_brep::PcurveWriteError::Fit {
            cause: scx_brep::FitCause::Exhausted(x),
            ..
        } => CurveError::Exhausted(x).into(),
        other => LocalDefect::Pcurves(other).into(),
    };
    if fitted(draft, f, plan) {
        // A ring's new edge built on a decided section (row PF1146, [`ring`] under
        // `Proofs::Sample`), on a face still on the surface the section was traced on, takes
        // the traced pcurve, as the pin builds that trim from the section: its gap goes
        // through the decision site PcurveEdgeGap's fork (`pcurve_gap_under`, seen at the
        // pin's samples and deferred) rather than a fit of its own. A proved section's edge
        // is fitted as before: proving the traced pcurve's gap (over its thousand-odd spans)
        // costs as much as the fit.
        let surface = draft.face(f).map(|v| v.surface().clone());
        let given: Vec<Given> = plan
            .traced
            .iter()
            .filter(|t| t.face == f && surface.as_ref() == Some(&t.on))
            .filter_map(|t| {
                let edge = *new_ids.get(t.edge)?;
                let interval = plan.edges.get(t.edge)?.1;
                Some([Sense::Forward, Sense::Reversed].map(|sense| Given {
                    edge,
                    sense,
                    pcurve: Curve2::Nurbs(Arc::clone(&t.pcurve)),
                    interval,
                    bound: None,
                }))
            })
            .flatten()
            .collect();
        let fit = draft
            .write_pcurves_fitting_given(f, &given, cx.doc, cx.settings.proofs, budget, cx.stop)
            .map_err(fit_error)?;
        raised.extend(fit.into_iter().filter_map(|u| u.raise));
    } else {
        // A retained analytic edge need not have an exact pcurve on its
        // support (e.g. an oblique circle on a sphere). Require a proved
        // fit within the existing tolerance, even in sampling mode.
        match draft.write_pcurves(f, cx.doc) {
            Ok(()) => {}
            Err(e @ scx_brep::PcurveWriteError::NeedsFit { .. }) => {
                let fit = draft
                    .write_pcurves_fitting(f, cx.doc, Proofs::Prove, budget, cx.stop)
                    .map_err(fit_error)?;
                if !fit.iter().all(|u| u.proved && u.raise.is_none()) {
                    return Err(LocalDefect::Pcurves(e).into());
                }
            }
            Err(e) => return Err(LocalDefect::Pcurves(e).into()),
        }
    }
    Ok(())
}

/// Whether face `f` of `draft` needs the fitting pcurve writer: its surface is not analytic
/// (a NURBS neighbour, continued or not), or one of its edges is a NURBS curve.
fn fitted(draft: &Draft, f: FaceId, plan: &Plan) -> bool {
    let Some(face) = draft.face(f) else {
        return false;
    };
    if plan.wide.contains_key(&f) || !is_analytic(face.surface()) {
        return true;
    }
    face.uses().any(|u| {
        draft.edge(u.record().edge).is_some_and(|e| {
            matches!(
                &e.geometry().shape,
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
    })
}

/// The pin's fillet removal intersects its neighbours with their surfaces evaluated out of
/// bounds over their domains grown by twice their size each way
/// (`FilletRemoval::find_side_edge_extensions`, `expand_relative(2.0)`), and grows a face
/// past its domain by its boundary spans (`grow_face`, `ExpandBoundarySpan`). A NURBS
/// neighbour `f` is so continued here, by its end pieces' own polynomials
/// ([`scx_surface::extend`], exact), into [`Work::wide`]. A continuation refused (a weight
/// that would not stay positive) leaves the surface as it is, cut over its own domain.
fn continue_nurbs(work: &mut Work<'_, '_>, f: FaceId) -> Result<(), LocalError> {
    /// The pin's growth of a neighbour's domain, in its own sizes each way.
    const PIN_GROWTH: f64 = 2.0;
    if work.wide.contains_key(&f) {
        return Ok(());
    }
    let s = work.body.face(f).ok_or_else(|| absent(f.into()))?.surface();
    let Surface::Nurbs(n) = s else {
        return Ok(());
    };
    let d = n.domain();
    let grow = |e: Extent1d| {
        Extent1d::new(
            e.min() - PIN_GROWTH * e.length(),
            e.max() + PIN_GROWTH * e.length(),
        )
    };
    let (Some(u), Some(v)) = (grow(d.x_interval()), grow(d.y_interval())) else {
        return Ok(());
    };
    if let Ok(x) = scx_surface::extend(s, Extent2d::from_intervals(u, v)) {
        work.wide.insert(f, x.surface);
    }
    Ok(())
}

/// Whether `s` is a blend's face: its surface the blend's certified net, placed
/// ([`scx_surface::BlendSurface`]), so sections and hits on it are exact on the face.
fn is_blend(s: &Surface) -> bool {
    matches!(s, Surface::Procedural(p) if matches!(p.definition(), scx_surface::Definition::Blend(_)))
}

/// A blend side of a band continued past its face's box by its own extension along its spine
/// ([`scx_surface::extend_sides_over_by`], as the extended closure grows a procedural face)
/// by the body's size each way, into [`Work::wide`], so the band's meets read the side where
/// it grows to the cap (PF2431: a rim ring over a hole whose walls meet in rounds).
///
/// Only the spine's two sides (`u`) grow (row PF2414). Across its section the face already
/// runs from rail to rail, foot to foot: its two junctions' spokes are those rails, so the
/// band meets it on the cap between them, inside the section. Continuing the section past a
/// foot by the body's size was refused (a circle of radius 1 continued tangent past the
/// feet: `extension_not_exact`, the holed block's round 11) though nothing reads it there.
///
/// What the extension owes (the pin's sampled closure test, `Owed::SurfaceClosure`, as on
/// every side the extended closure grows; the pin's own retry, `Owed::PinRetry`) goes into
/// [`Work::owed`] and is noted on the operation, sampled, never refused (Prove|Sample rule,
/// 12-12).
///
/// # Errors
///
/// [`LocalCause::NoUvBox`] for a face with no box;
/// [`DeleteUnsupported::BlendSideUnextended`] where the extension is refused or not supported
/// (a side that cannot grow is not taken for "not this closure"); the extension's stop,
/// exhaustion and defects as they are.
fn continue_blend(work: &mut Work<'_, '_>, f: FaceId) -> Result<(), LocalError> {
    if work.wide.contains_key(&f) {
        return Ok(());
    }
    let face = work.body.face(f).ok_or_else(|| absent(f.into()))?;
    let uv = face
        .uv_box()
        .ok_or(LocalError::Unsupported(LocalCause::NoUvBox(f)))?;
    let b = work
        .body
        .bounding_box()
        .ok_or(LocalError::Defect(LocalDefect::NoBox))?;
    let reach = b.min().distance(b.max());
    // along the spine only (`u`, the box's first two sides; docs above)
    let grown = match scx_surface::extend_sides_over_by(
        face.surface(),
        uv,
        scx_surface::ContinueAs::Tangent,
        [Some(reach), Some(reach), None, None],
        work.budget,
        work.stop,
    ) {
        Ok(g) => g,
        Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
            return Err(DeleteUnsupported::BlendSideUnextended {
                face: f,
                cause: e.name(),
            }
            .into());
        }
        Err(e) => return Err(e.into()),
    };
    work.owed.extend(grown.owed);
    work.wide.insert(f, grown.surface);
    Ok(())
}

/// The `i`th item, a defect when it is not there.
fn nth<T>(v: &[T], i: usize) -> Result<&T, LocalError> {
    v.get(i).ok_or_else(|| LocalDefect::Boundary.into())
}
