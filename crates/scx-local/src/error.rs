// Written for solidcorex. Apache-2.0.
//! [`LocalError`]: why a local operation did not finish, in 01 §5.1's shape (research 78 §2.6).
//!
//! One error for the crate: every operation returns it. Causes every operation can meet
//! (another document, no such face, a full table, a refused curve) are its own variants; an
//! operation's own causes are its nested enum ([`DomeRefusal`], [`ReplaceUnsupported`], ...).
//! A cause's kind is computed from its variant, never stored. No variant carries a solver
//! status number.

use core::fmt;

use scx_bodyq::BodyqError;
use scx_brep::{
    Absent, EdgeId, Entity, FaceId, FinishCause, PcurveWriteError, ReverseError, TableFull,
};
use scx_curve::CurveError;
use scx_make::{EditableError, MakeError};
use scx_num::error::ErrorKind;
use scx_nurbs_surface::net_edit::NetEditError;
use scx_surface::{OffsetError, SurfaceError};

use crate::cvs::{NetRefusal, NetUnsupported};
use crate::delete::{DeleteRefusal, DeleteUnsupported};
use crate::dome::{DomeDefect, DomeRefusal, DomeUnsupported};
use crate::draft::{DraftRefusal, DraftUnsupported};
use crate::edge_edit::EdgeEditRefusal;
use crate::extend::{ExtendRefusal, ExtendUnsupported, MeetRefusal, MeetUnsupported};
use crate::fans::{FanRefusal, FanUnsupported};
use crate::motion::{MoveRefusal, MoveUnsupported};
use crate::replace::{ReplaceRefusal, ReplaceUnsupported};
use crate::untrim::LoopId;
use scx_boolean::BooleanError;
use scx_stitch::StitchError;

/// Why a local operation did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalError {
    /// The input is not one the operation takes; the caller can change it.
    Refused(LocalRefusal),
    /// The input is valid and this build cannot do it yet.
    Unsupported(LocalCause),
    /// A stage of the operation failed its own exact postcondition: a bug.
    Defect(LocalDefect),
    /// The caller's stop flag was set.
    Stopped,
    /// A Boolean the operation runs did not finish, its own cause as it is (a cancelled one
    /// is [`LocalError::Stopped`]).
    Boolean(BooleanError),
    /// A gather or sew the operation runs did not finish, its own cause as it is (a cancelled
    /// one is [`LocalError::Stopped`]).
    Stitch(StitchError),
}

/// Why the input was refused. Each is checkable before the call.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalRefusal {
    /// The body was finished under another resolution than the operation's document.
    OtherDocument,
    /// No face was named.
    NoFaces,
    /// Every face of the body was named: nothing would be left.
    EveryFace,
    /// The body has no such face.
    NoFace(FaceId),
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// The loop is not an inner loop of the face (the outer loop, or past the last).
    NotAHole {
        /// The face.
        face: FaceId,
        /// The loop.
        hole: LoopId,
    },
    /// The face has no outer loop that bounds its region, so there is nothing to put back.
    NoOuterLoop(FaceId),
    /// The holes named leave the face as it is and no outer boundary was asked for.
    NothingToUntrim(FaceId),
    /// A face or height the dome cannot take.
    Dome(DomeRefusal),
    /// New surfaces the body cannot be closed around.
    Replace(ReplaceRefusal),
    /// Faces whose gap the neighbours cannot close.
    Delete(DeleteRefusal),
    /// Edges, a distance or a shape a sheet cannot be grown by.
    Extend(ExtendRefusal),
    /// Two faces that cannot be extended at each other ([`crate::extend_each_other`]).
    Meet(MeetRefusal),
    /// Faces or a draft the face draft cannot take.
    Draft(DraftRefusal),
    /// A motion or faces a move cannot take.
    Move(MoveRefusal),
    /// A control-net edit's ([`crate::move_face_net`]).
    Net(NetRefusal),
    /// A vertex the fan split or join cannot take ([`crate::split_vertex_fans`]).
    Fans(FanRefusal),
    /// An edge the split cannot take ([`crate::split_edge`]).
    EdgeEdit(EdgeEditRefusal),
    /// A pick of a [`crate::defeature`] feature that an earlier feature of the same call took
    /// away (a loop edge) or joined to a face this feature is not named by: nothing the
    /// feature names takes its place alone, so it is neither dropped nor taken off past what
    /// was asked (docs/07 §12, PF2799).
    PickTaken {
        /// The feature, by its index in the call's list.
        feature: usize,
        /// The pick, by its id in the body the call was given.
        pick: Entity,
    },
}

/// Valid input this build cannot do.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalCause {
    /// The body has a wire edge or a lone vertex, which a sheet made of the remaining faces
    /// would have to keep in a shell of its own.
    WireOrVertex,
    /// The face's natural boundary cannot be made (its surface's own box is past what a
    /// face constructor takes: a period, a seam, a collapsed side).
    Boundary(MakeError),
    /// No box of the face's uv could be found to put the outer loop back on.
    NoUvBox(FaceId),
    /// The face is a sheet's and its outer boundary is shared with another face, so
    /// replacing it would tear the sheet.
    SharedBoundary {
        /// The face.
        face: FaceId,
        /// An edge of its outer loop that another face uses.
        edge: EdgeId,
    },
    /// A dome this build does not make.
    Dome(DomeUnsupported),
    /// A replacement this build does not make.
    Replace(ReplaceUnsupported),
    /// A deletion this build does not heal.
    Delete(DeleteUnsupported),
    /// An extension this build does not make.
    Extend(ExtendUnsupported),
    /// Two faces extended at each other this build does not make
    /// ([`crate::extend_each_other`]).
    Meet(MeetUnsupported),
    /// Faces the face draft does not handle yet.
    Draft(DraftUnsupported),
    /// A move this build does not make.
    Move(MoveUnsupported),
    /// A control-net edit's ([`crate::move_face_net`]).
    Net(NetUnsupported),
    /// A fan split this build does not make ([`crate::split_vertex_fans`]).
    Fans(FanUnsupported),
}

/// A fault of the operation itself, detected.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalDefect {
    /// A table ran out of ids.
    Full(TableFull),
    /// The draft holds no entity the operation just read from the body.
    Absent(Absent),
    /// The natural boundary's constructor failed on a surface and box it was given.
    Make(MakeError),
    /// The made boundary is not one face of one loop.
    Boundary,
    /// `Draft::finish` refused the result.
    Finish(FinishCause),
    /// A curve was refused.
    Curve(CurveError),
    /// A surface query was refused.
    Surface(SurfaceError),
    /// A face's pcurves could not be written.
    Pcurves(PcurveWriteError),
    /// The body has no box.
    NoBox,
    /// A part of the dome failed.
    Dome(DomeDefect),
    /// A tangency proof failed on a valid body.
    Tangency(BodyqError),
    /// An offset of an analytic surface failed in a way its distance cannot cause.
    Offset(OffsetError),
    /// A control-net edit the net refused for its own reason.
    NetEdit(NetEditError),
    /// A region closed inside out could not be turned the right way out.
    Reverse(ReverseError),
    /// An analytic face's exact form was not made for a face it takes (PF2961).
    Editable(EditableError),
    /// A side's corner could not be read on a valid body ([`scx_bodyq::past_corner`]).
    Corner(BodyqError),
}

impl LocalError {
    /// The kind: [`ErrorKind::Refused`], [`ErrorKind::Unsupported`], [`ErrorKind::Defect`]
    /// or [`ErrorKind::Cancelled`]; a Boolean's own kind for [`LocalError::Boolean`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Boolean(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
        }
    }
}

impl From<LocalRefusal> for LocalError {
    fn from(r: LocalRefusal) -> Self {
        Self::Refused(r)
    }
}

impl From<LocalCause> for LocalError {
    fn from(c: LocalCause) -> Self {
        Self::Unsupported(c)
    }
}

impl From<LocalDefect> for LocalError {
    fn from(d: LocalDefect) -> Self {
        Self::Defect(d)
    }
}

impl From<DomeRefusal> for LocalError {
    fn from(r: DomeRefusal) -> Self {
        Self::Refused(LocalRefusal::Dome(r))
    }
}

impl From<DomeUnsupported> for LocalError {
    fn from(u: DomeUnsupported) -> Self {
        Self::Unsupported(LocalCause::Dome(u))
    }
}

impl From<DomeDefect> for LocalError {
    fn from(d: DomeDefect) -> Self {
        Self::Defect(LocalDefect::Dome(d))
    }
}

impl From<ReplaceRefusal> for LocalError {
    fn from(r: ReplaceRefusal) -> Self {
        Self::Refused(LocalRefusal::Replace(r))
    }
}

impl From<ReplaceUnsupported> for LocalError {
    fn from(u: ReplaceUnsupported) -> Self {
        Self::Unsupported(LocalCause::Replace(u))
    }
}

impl From<DeleteRefusal> for LocalError {
    fn from(r: DeleteRefusal) -> Self {
        Self::Refused(LocalRefusal::Delete(r))
    }
}

impl From<DeleteUnsupported> for LocalError {
    fn from(u: DeleteUnsupported) -> Self {
        Self::Unsupported(LocalCause::Delete(u))
    }
}

impl From<MoveRefusal> for LocalError {
    fn from(r: MoveRefusal) -> Self {
        Self::Refused(LocalRefusal::Move(r))
    }
}

impl From<MoveUnsupported> for LocalError {
    fn from(u: MoveUnsupported) -> Self {
        Self::Unsupported(LocalCause::Move(u))
    }
}

impl From<FanRefusal> for LocalError {
    fn from(r: FanRefusal) -> Self {
        Self::Refused(LocalRefusal::Fans(r))
    }
}

impl From<EdgeEditRefusal> for LocalError {
    fn from(r: EdgeEditRefusal) -> Self {
        Self::Refused(LocalRefusal::EdgeEdit(r))
    }
}

impl From<FanUnsupported> for LocalError {
    fn from(u: FanUnsupported) -> Self {
        Self::Unsupported(LocalCause::Fans(u))
    }
}

impl From<NetUnsupported> for LocalError {
    fn from(u: NetUnsupported) -> Self {
        Self::Unsupported(LocalCause::Net(u))
    }
}

impl From<ExtendRefusal> for LocalError {
    fn from(r: ExtendRefusal) -> Self {
        Self::Refused(LocalRefusal::Extend(r))
    }
}

impl From<MeetRefusal> for LocalError {
    fn from(r: MeetRefusal) -> Self {
        Self::Refused(LocalRefusal::Meet(r))
    }
}

impl From<MeetUnsupported> for LocalError {
    fn from(u: MeetUnsupported) -> Self {
        Self::Unsupported(LocalCause::Meet(u))
    }
}

impl From<ExtendUnsupported> for LocalError {
    fn from(u: ExtendUnsupported) -> Self {
        Self::Unsupported(LocalCause::Extend(u))
    }
}

impl From<CurveError> for LocalError {
    fn from(e: CurveError) -> Self {
        match e {
            CurveError::Stopped => Self::Stopped,
            e => Self::Defect(LocalDefect::Curve(e)),
        }
    }
}

impl From<SurfaceError> for LocalError {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Stopped => Self::Stopped,
            e => Self::Defect(LocalDefect::Surface(e)),
        }
    }
}

impl From<TableFull> for LocalError {
    fn from(e: TableFull) -> Self {
        Self::Defect(LocalDefect::Full(e))
    }
}

impl From<Absent> for LocalError {
    fn from(e: Absent) -> Self {
        Self::Defect(LocalDefect::Absent(e))
    }
}

impl fmt::Display for LocalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(LocalRefusal::OtherDocument) => {
                f.write_str("the body was finished under another document's resolution")
            }
            Self::Refused(LocalRefusal::NoFaces) => f.write_str("no face named"),
            Self::Refused(LocalRefusal::EveryFace) => {
                f.write_str("every face of the body named: nothing would be left")
            }
            Self::Refused(LocalRefusal::NoFace(face)) => {
                write!(f, "{face}: not a face of the body")
            }
            Self::Refused(LocalRefusal::PickTaken { feature, pick }) => write!(
                f,
                "feature {feature}: {pick} was taken by an earlier feature of the same call"
            ),
            Self::Refused(LocalRefusal::NoEdge(_)) => {
                f.write_str("an edge named is not the body's")
            }
            Self::Refused(LocalRefusal::NotAHole { face, hole }) => {
                write!(f, "{face}: loop {} is not an inner loop", hole.index())
            }
            Self::Refused(LocalRefusal::NoOuterLoop(face)) => {
                write!(f, "{face}: no outer loop bounds its region")
            }
            Self::Refused(LocalRefusal::NothingToUntrim(face)) => {
                write!(
                    f,
                    "{face}: the holes named change nothing and no outer boundary was asked for"
                )
            }
            Self::Unsupported(LocalCause::WireOrVertex) => {
                f.write_str("the body has a wire edge or a lone vertex")
            }
            Self::Unsupported(LocalCause::Boundary(e)) => {
                write!(f, "the face's natural boundary is not made: {}", e.name())
            }
            Self::Unsupported(LocalCause::NoUvBox(face)) => write!(f, "{face}: no box of its uv"),
            Self::Unsupported(LocalCause::SharedBoundary { face, edge }) => {
                write!(
                    f,
                    "{face}: its outer boundary edge {edge} is shared with another face"
                )
            }
            Self::Refused(LocalRefusal::Dome(r)) => write!(f, "dome refused: {r}"),
            Self::Refused(LocalRefusal::Replace(r)) => write!(f, "replace refused: {r}"),
            Self::Refused(LocalRefusal::Delete(r)) => write!(f, "delete refused: {r}"),
            Self::Refused(LocalRefusal::Extend(r)) => write!(f, "extend refused: {r}"),
            Self::Refused(LocalRefusal::Meet(r)) => write!(f, "extend at each other refused: {r}"),
            Self::Refused(LocalRefusal::Draft(r)) => write!(f, "draft refused: {r}"),
            Self::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend { .. })) => f.write_str(
                "the move would tear faces tangent to the curved faces: remove the \
                     fillets first, or move with reblend",
            ),
            Self::Refused(LocalRefusal::Move(r)) => write!(f, "move refused: {r}"),
            Self::Refused(LocalRefusal::Fans(r)) => write!(f, "vertex fans refused: {r}"),
            Self::Refused(LocalRefusal::EdgeEdit(r)) => write!(f, "split an edge refused: {r}"),
            Self::Refused(LocalRefusal::Net(NetRefusal::Edit(e))) => {
                write!(f, "net edit refused: {e}")
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::Rebuild)) => f.write_str(
                "rebuild refused: a degree of 0, no spans, a tolerance not finite or \
                 negative, or too many samples",
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::TooLarge { count, max })) => {
                write!(f, "net read refused: {count} points, past the {max} asked")
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::PastTolerance { face, bound, tol })) => {
                write!(
                    f,
                    "rebuild refused: the refit of {face} is up to {bound} from its surface, past {tol}"
                )
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::SpansDiffer { edge, faces })) => write!(
                f,
                "rebuild refused: edge {edge} has other degrees, spans or held knots along it on {} and {}",
                faces[0], faces[1]
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::TooManySamples { samples, max })) => {
                write!(
                    f,
                    "rebuild refused: {samples} samples, past the {max} taken"
                )
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::HeldEdge { edge, neighbour })) => write!(
                f,
                "rebuild refused: edge {edge} can neither be held nor stay on {neighbour}, \
                 which was not given"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::ContinuityLost {
                edge,
                before,
                after,
                angle_before_deg,
                angle_after_deg,
            })) => write!(
                f,
                "rebuild refused: edge {edge} was {} and is {} after \
                 (normals up to {angle_before_deg} then {angle_after_deg} degrees apart)",
                order_name(Some(*before)),
                order_name(*after)
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::InsideOut { volume })) => write!(
                f,
                "edit refused: the body would be inside out (its shell encloses {volume} cubic mm \
                 on the wrong side)"
            ),
            Self::Unsupported(LocalCause::Dome(DomeUnsupported::Unproven { edge, limit })) => {
                write!(
                    f,
                    "the outline's star shape was not decided on edge {edge} within {limit} subdivisions"
                )
            }
            Self::Unsupported(LocalCause::Dome(u)) => write!(f, "dome not supported: {u}"),
            Self::Unsupported(LocalCause::Replace(u)) => {
                write!(f, "replace not supported: {u}")
            }
            Self::Unsupported(LocalCause::Move(u)) => write!(f, "move not supported: {u}"),
            Self::Unsupported(LocalCause::Net(u)) => write!(f, "net edit not supported: {u}"),
            Self::Unsupported(LocalCause::Fans(u)) => write!(f, "vertex fans not supported: {u}"),
            Self::Unsupported(LocalCause::Draft(u)) => write!(f, "draft not supported: {u}"),
            Self::Unsupported(LocalCause::Delete(u)) => write!(f, "delete not supported: {u}"),
            Self::Unsupported(LocalCause::Extend(u)) => write!(f, "extend not supported: {u}"),
            Self::Unsupported(LocalCause::Meet(u)) => {
                write!(f, "extend at each other not supported: {u}")
            }
            Self::Defect(d) => write!(f, "defect: {d}"),
            Self::Stopped => f.write_str("stopped"),
            Self::Boolean(e) => write!(f, "boolean: {e}"),
            Self::Stitch(e) => write!(f, "stitch: {e}"),
        }
    }
}

impl core::error::Error for LocalError {}

impl fmt::Display for LocalDefect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Full(e) => write!(f, "{e}"),
            Self::Absent(e) => write!(f, "{e}"),
            Self::Make(e) => write!(f, "the natural boundary could not be made: {e}"),
            Self::Boundary => f.write_str("the made boundary is not one face of one loop"),
            Self::Finish(c) => write!(f, "the result did not finish: {c}"),
            Self::Curve(e) => write!(f, "a curve was refused: {e}"),
            Self::Surface(e) => write!(f, "a surface query was refused: {e}"),
            Self::Pcurves(e) => write!(f, "a face's pcurves could not be written: {e}"),
            Self::NoBox => f.write_str("the body has no box"),
            Self::Dome(d) => write!(f, "a part of the dome failed: {d}"),
            Self::Tangency(e) => write!(f, "a tangency proof failed on a valid body: {e}"),
            Self::Offset(e) => write!(f, "an offset of an analytic surface failed: {e}"),
            Self::NetEdit(e) => write!(f, "a control-net edit was refused: {e}"),
            Self::Editable(e) => write!(f, "the face's exact form: {e}"),
            Self::Corner(e) => write!(f, "a side's corner could not be read: {e}"),
            Self::Reverse(e) => write!(f, "a region inside out could not be turned: {e}"),
        }
    }
}

impl fmt::Display for DomeUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Inward => f.write_str("a dome cut into the body is not made"),
            Self::EdgeCurve { .. } => {
                f.write_str("an outline edge's curve has no exact NURBS form here")
            }
            Self::Unproven { limit, .. } => write!(
                f,
                "the outline's star shape was not decided on an edge within {limit} subdivisions"
            ),
        }
    }
}

impl fmt::Display for DomeDefect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Absent => f.write_str("an entity the dome just read or made is not in the draft"),
            Self::Nurbs(e) => write!(f, "the dome's curve failed: {e}"),
            Self::Surface(e) => write!(f, "the dome's surface failed: {e}"),
            Self::Lineage(e) => write!(f, "the dome's lineage was refused: {e}"),
            Self::Orientation => f.write_str("the outline runs clockwise about the outward normal"),
        }
    }
}

impl fmt::Display for MoveRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("the motion is not finite"),
            Self::NoMaterialSide { .. } => f.write_str("a face has solid on both sides or neither"),
            Self::OffsetCollapses { at, .. } => {
                write!(f, "a face's offset collapses at a distance of {at}")
            }
            Self::OffsetFolds { radius, .. } => {
                write!(f, "a face's offset folds at a radius of {radius}")
            }
            Self::OffsetOverflow { .. } => f.write_str("a face's offset overflows"),
            Self::TouchesBlend { .. } => {
                f.write_str("the move would tear faces tangent to a blend")
            }
            Self::LooseTangentEdge { edge, gap } => write!(
                f,
                "the moved face no longer meets the round it was tangent to along edge {edge}: \
                 it moved {gap:e} mm off, turned, and nothing closes the gap"
            ),
        }
    }
}

impl fmt::Display for MoveUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NurbsOffset { .. } => {
                "a NURBS or procedural face with no bounded box has no offset here"
            }
            Self::OffsetFit { .. } => "a curved face's offset could not be fitted",
            Self::OffsetUnproven { .. } => {
                "a curved face's offset is not proved within the tolerance"
            }
            Self::SpindleOffset { .. } => "a face's offset would be a spindle torus",
            Self::ClipBudget { .. } => "the budget ran out before the tilted section closed",
            Self::CarryExhausted => "the budget ran out before the parallel ends could turn",
            Self::TangencyUndecided { .. } => {
                "the budget ran out before a tangent edge was decided"
            }
        })
    }
}

impl fmt::Display for DeleteRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::PatchIntersectsFace { .. } => {
                "a retained face meets the surface the heal extends"
            }
            Self::PatchEnclosesFace { .. } => {
                "a retained face lies inside the material the heal adds"
            }
            Self::GapDoesNotClose { .. } => "the faces' gap does not close by its neighbours alone",
            Self::NoNeighbours => "the faces share an edge with no face left",
            Self::IncompleteChain { .. } => {
                "the faces are rounds of a tangent chain that runs on into a round left in the body"
            }
            Self::InsufficientReach { .. } => {
                "the reach given a ring's supports does not close its gap"
            }
            Self::BadReach { .. } => "a reach is not a length of zero or more",
            Self::LoopNotPlanar { .. } => "a gap cycle a planar cap is asked for lies in no plane",
            Self::LoopDoesNotSplit { .. } => {
                "a feature's loop edge does not part its faces from the rest of the body"
            }
            Self::Disconnected { .. } => "the faces are not one connected group",
            Self::LoopCount { .. } => {
                "the faces' boundary has other than the loops the removal is for"
            }
            Self::NotALoopEdge { .. } => "a loop's own rebuild names an edge on no gap cycle",
            Self::LoopRebuildsDiffer { .. } => "two loop rebuilds of one gap cycle differ",
            Self::LaterRoundCorner { .. } => {
                "a deleted round ends in the corner of a round made after it, which could not \
                 be rebuilt for a sharp edge; take off the later round first"
            }
        })
    }
}

impl fmt::Display for DeleteUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NeighbourCount { count, .. } => {
                write!(
                    f,
                    "the gap runs over {count} neighbours, which this build does not heal"
                )
            }
            Self::LoopRebuild { .. } => {
                f.write_str("a loop closed by the feature's own faces run on is not built yet")
            }
            Self::MixedLoops { .. } => {
                f.write_str("a piece has several cycles and not all are whole hole loops")
            }
            Self::RepeatedNeighbour { .. } => {
                f.write_str("a neighbour comes twice round one cycle")
            }
            Self::Junction { .. } => {
                f.write_str("a junction of the gap has other than one spoke between its runs")
            }
            Self::Pinched { .. } => {
                f.write_str("two gap uses start at one vertex, or a chain does not close")
            }
            Self::Surface { .. } => {
                f.write_str("a collapsing neighbour is not on a plane, cylinder or cone")
            }
            Self::LoopSense { .. } => f.write_str("a hole loop's sense does not show"),
            Self::MeetsOtherFaces { .. } => {
                f.write_str("faces outside the gap meet the closing patch's box")
            }
            Self::Ambiguous { .. } => {
                f.write_str("both pairs of opposite neighbours close the gap")
            }
            Self::Interacting { .. } => {
                f.write_str("two pieces share a junction, a spoke or a loop")
            }
            Self::TangentMeet { .. } => f.write_str("the new edge's surfaces meet tangent"),
            Self::NonManifold { .. } => {
                f.write_str("an edge has a number of fins this build does not handle")
            }
            Self::PlanarCap { .. } => {
                f.write_str("a planar cap's cycle has no control hull to show its plane on")
            }
            Self::BlendSideUnextended { cause, .. } => {
                write!(f, "a blend side does not extend to the cap ({cause})")
            }
        }
    }
}

impl fmt::Display for DraftRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::AngleOutOfRange => "the draft angle is not finite or not under a quarter turn",
            Self::NoMaterialSide { .. } => "a face has solid on both sides or neither",
            Self::NotPlaneOrCone { .. } => "a face is not a plane, cylinder or cone",
            Self::PlaneAcrossPull { .. } => "a planar face does not hold the pull",
            Self::PullInNeutralPlane { .. } => "the pull direction lies in the neutral plane",
            Self::PlaneParallelToNeutral { .. } => {
                "a planar face is parallel to the neutral plane, or its hinge is not proved"
            }
            Self::HingeAlongPull { .. } => {
                "the hinge lies along the pull, so the face leans to neither side"
            }
            Self::AngleTooSteep { .. } => "the draft angle is steeper than a face's hinge allows",
            Self::AxisNotAlongPull { .. } => "an axis is not along the pull",
            Self::AxisInNeutralPlane { .. } => "an axis lies in the neutral plane",
            Self::NeutralPlanePastApex { .. } => {
                "the neutral plane meets a cone's axis at or past its apex"
            }
            Self::ConeCloses { .. } => "a drafted cone's half-angle reaches a quarter turn",
            Self::NotSweptAlongPull { .. } => {
                "a NURBS face is not swept straight along the pull from a section across it"
            }
            Self::WallFolds { .. } => "a swept face's drafted wall folds over its heights",
            Self::WallNet { .. } => "a swept face's drafted wall has no net its shape allows",
            Self::BreaksThrough { .. } => {
                "a drafted face's new surface meets another face it shares no vertex with"
            }
            Self::MissesWall { .. } => {
                "a drafted face's new surface passes a kept wall it met at a corner"
            }
        })
    }
}

impl fmt::Display for DraftUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAnalytic { .. } => f.write_str(
                "a drafted face is not analytic or NURBS, or a face it may cross is procedural",
            ),
            Self::WallUndecided { .. } => {
                f.write_str("the fold check of a swept face's drafted wall did not decide")
            }
            Self::WallNotCertified { .. } => {
                f.write_str("a swept face's drafted wall's net is not certified")
            }
            Self::WallNet { cause, .. } => {
                write!(f, "a swept face's drafted wall's net was not made: {cause}")
            }
            Self::Section { cause, .. } => {
                write!(
                    f,
                    "the general section with the other face is not made: {cause}"
                )
            }
            Self::EdgeCut { .. } => f.write_str(
                "the section across an edge is a NURBS curve on a NURBS surface both ways",
            ),
            Self::Coincident { .. } => f.write_str(
                "a drafted face's new surface is the other face's surface where their boxes meet",
            ),
            Self::Roof { .. } => {
                f.write_str("the roof the drafted sides of a prism make failed its check")
            }
            Self::RimRebuilt { .. } => f.write_str(
                "the round bar rebuilt for a flat drafted past its rim failed its check",
            ),
        }
    }
}

impl fmt::Display for MeetRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TwoEdges => f.write_str(
                "extending at each other takes two edges: the end edge of each of two faces at \
                 the corner they share",
            ),
            Self::NotOnFace { edge, face } => {
                write!(f, "edge {edge} is not on face {face}'s outer loop")
            }
            Self::OneFace(_) => f.write_str(
                "the two edges are on one face: pick the end edge of each of two faces at the \
                 corner they share",
            ),
            Self::NoCorner => f.write_str(
                "the two edges don't meet at a corner: pick the end edges of two faces where \
                 they leave one corner",
            ),
            Self::AlreadyMeet(_) => f.write_str("the two faces already meet at that corner"),
            Self::ReEntrant { edge, side } => write!(
                f,
                "extending past edge {edge} would run its side {side} on across a face next to \
                 it, which turns a re-entrant corner there or goes on past it"
            ),
            Self::Behind(_) => f.write_str(
                "the other face's surface cuts into this face itself: the two faces meet behind \
                 their end edges, not past them",
            ),
            Self::Apart { within } => write!(
                f,
                "the two faces don't meet within {within:.6} mm past their end edges"
            ),
            Self::InPart(_) => f.write_str(
                "the other face's surface meets this face's extension only in part: it doesn't \
                 run right across it",
            ),
            Self::Farther { within, farther } => write!(
                f,
                "the two faces don't meet right across each other within {within:.6} mm past \
                 their end edges, and can't be continued farther as the mode says ({farther})"
            ),
            Self::Crosses(face) => {
                write!(
                    f,
                    "the extended face would cross face {face} of the surface"
                )
            }
            Self::MoreFaces => f.write_str(
                "the faces extended at each other come apart into more faces than they were",
            ),
            Self::Parts => {
                f.write_str("the faces extended at each other part from a face they were sewn to")
            }
            Self::SewnTo(face) => write!(
                f,
                "the faces extended at each other would be sewn to face {face} of the surface, \
                 which they didn't meet before"
            ),
            Self::NotClosed { new, from_corner } => write!(
                f,
                "the two faces' extensions don't close the corner: they meet along {new} new \
                 edges, {from_corner} of them from the corner, not one"
            ),
            Self::TooLarge { reach } => write!(
                f,
                "the two faces are too large to extend at each other: they would be continued \
                 {reach:.0} mm, past 1000000 mm"
            ),
        }
    }
}

impl fmt::Display for MeetUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GrowsWith {
                edge,
                side,
                goes_on,
            } => write!(
                f,
                "extending at each other past edge {edge}, whose side {side} is shared with a \
                 face whose edge {goes_on} goes on past that end: that face would have to grow \
                 with it"
            ),
            Self::Tangent { edge, side } => write!(
                f,
                "extending at each other past edge {edge}, whose face runs on tangent into the \
                 face next to it along edge {side}"
            ),
            Self::Along { edge, side } => write!(
                f,
                "extending past edge {edge}, whose side {side} would run on along an edge of a \
                 face next to it"
            ),
            Self::OnlySide(side) => write!(
                f,
                "extending along edge {side}, the only side of the face next to it"
            ),
            Self::NoRest => {
                f.write_str("extending at each other two faces with no other face joined to them")
            }
        }
    }
}

impl fmt::Display for ExtendRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoEdges => "no edge was named",
            Self::NoEdge(_) => "the body has no such edge",
            Self::Repeated(_) => "an edge is named twice",
            Self::NotBoundary(_) => "an edge is not a boundary edge of the sheet",
            Self::NotPositive => "the distance is not positive",
            Self::BelowResolution => "the distance is below the resolution",
            Self::PastCentre(_) => "an arc would shrink to its centre or past it",
            Self::Wraps(_) => "the face would wrap round its surface onto itself",
            Self::NeverMeets(_) => {
                "a neighbour never meets the moved edge's wall within the work box"
            }
            Self::WallsDisagree(_) => {
                "the walls the picked edges move to do not meet on the seam at a vertex"
            }
            Self::Flips(_) => "an edge's moved ends meet or cross",
            Self::Crosses(_) => "a face's grown loops cross or touch",
            Self::Folds(_) => {
                "the edge's offset along its face folds over itself: the distance is past the edge's radius of curvature on the surface"
            }
            Self::NoSection(_) => "the face's surface does not meet the mating surface",
            Self::OnMating(_) => "the face's surface is the mating surface",
            Self::TooFar(_) => {
                "the face's surface cannot be continued that far past the edge's side"
            }
            Self::Parts(_) => {
                "the faces grown on either side of a seam part along it: their extensions do not meet again"
            }
            Self::PickAcross(_) => {
                "the grown face lengthens along a crease with the face beside it: pick that face's edge too"
            }
            Self::ReEntrant(_) => {
                "a side running on past a corner would run across a face next to it, which turns a re-entrant corner there or goes on past it"
            }
            Self::CrossesAtCorner(_) => {
                "two faces grow past the corner where a side runs on free: their extensions would cross there (extend them at each other)"
            }
            Self::CrossesFace(_) => "the extended face would cross another face of the sheet",
            Self::PastEnd(_) => "the extension runs past the end of the face next to it: the lengthened side would run on to the end of that face's edge or past it",
        })
    }
}

impl fmt::Display for ExtendUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Surface(_) => "a procedural face, or a NURBS face with holes, beside faces other than planes or with several picks, has no distance across it built",
            Self::Curve(_) => "an edge's curves at the distance are not known in closed form on this face",
            Self::Neighbour(_) => "a NURBS neighbour edge would leave a curved surface",
            Self::Kinked(_) => "the picked edge turns at a corner within it: its offsets either side do not meet",
            Self::OffSurface(_) => "a moved edge is proved farther than the body's tolerance from the surface",
            Self::Vertex(_) => "a vertex has an arrangement of edges this build does not follow",
            Self::Continuation(_) => "a NURBS face continues other than naturally only past the end of its net",
            Self::NotSide(_) => "the picked edge is not all of one side of the NURBS face's whole box",
            Self::NotExact(_) => "the length across the NURBS face's side is not measured to the stop",
            Self::Offset(_) => "a curved edge on a plane has no offset proved within a tenth of the tolerance",
            Self::Unchecked(_) => "a planar face has an edge other than a line, an arc, an ellipse arc or a polynomial cubic, so its loops are not checked",
            Self::TangentPastCorner(_) => "a side running on past a corner meets the face beside it tangent: that face would grow with it, past an edge between two faces",
            Self::Along(_) => "a side running on past a corner would run along an edge of a face next to it",
            Self::CornerSecondPick(_) => "the extended faces can't meet at their corner: a face with another picked edge would have to move on to meet its neighbour at a corner (it grows once, by one distance, past all its picked edges)",
            Self::CornerShallow(_) => "the extended faces can't meet at their corner: a face would have to move its edge more than four times the distance to meet its neighbour at the corner (they meet the side they share at very different angles)",
            Self::CornerStill(_) => "the extended faces can't meet at their corner: a face's corner does not move along the side as its edge moves out",
            Self::CornerUnmet(_) => "the extended faces can't be made to meet exactly at their corner: a face's moved edge can't be found to the kernel's tolerance",
        })
    }
}

impl fmt::Display for ReplaceRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Repeated { .. } => "a face is named twice",
            Self::ConePastApex { .. } => "a vertex of a face would lie at or past its new cone's apex",
            Self::SeamOpens { .. } => "a face has a seam and its new surface does not close around it",
            Self::ClosesBand { .. } => "a closed edge between two faces would shrink to a point",
            Self::GapDoesNotClose { .. } => "the new surfaces do not meet the faces' neighbours where the edges and vertices can follow",
            Self::LoopsCross { .. } => "two loops of a face cross or touch on the new surface",
            Self::LoopCrossesItself { .. } => "a loop of a face crosses or touches itself on the new surface",
            Self::LoopsUnchecked { .. } => "a curved face's loops could not be told apart within the check's budget",
            Self::SeamPassed { .. } => "a seam's end on a broken rim was passed by the rim's next vertex",
            Self::EndsPassed { .. } => "an arc's new ends passed each other, consuming its rim",
        })
    }
}

impl fmt::Display for ReplaceUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Procedural { .. } => f.write_str("a replaced face, its new surface or a neighbour is procedural"),
            Self::Section { cause, .. } => write!(f, "an edge's section is not made: {cause}"),
            Self::Undecided { .. } => f.write_str("no curve at a vertex was found to meet a surface there, and the intersection was not decided"),
            Self::NodeRunPastLimit { .. } => f.write_str("a vertex at a crossing node would need an accuracy past the ratio limit to hold the node run"),
            Self::ClosedTraced { .. } => f.write_str("a closed edge's new curve is a traced section that does not close"),
            Self::KeptEdgeUnproved { .. } => f.write_str("a recorded edge kept on its curve is not proved within the ratio limit of its faces over its new run"),
            Self::Collapsed { .. } => f.write_str("a collapsed edge at a vertex must be met by a curve"),
            Self::NonManifold { .. } => f.write_str("an edge has a number of fins this build does not handle"),
            Self::Seam { .. } => f.write_str("a seam or lone vertex on a new surface has no iso-line rule"),
            Self::Orientation { .. } => f.write_str("the new surface stands square to the old one, or neither has a normal, at the face's vertices and its edges' middles"),
        }
    }
}

/// An order of contact as a word: `G0` to `G4`, or `none` where not even G0 is proved.
const fn order_name(order: Option<scx_bodyq::Order>) -> &'static str {
    match order {
        None => "none",
        Some(scx_bodyq::Order::G0) => "G0",
        Some(scx_bodyq::Order::G1) => "G1",
        Some(scx_bodyq::Order::G2) => "G2",
        Some(scx_bodyq::Order::G3) => "G3",
        Some(scx_bodyq::Order::G4) => "G4",
    }
}

impl scx_brep::Located for LocalCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Boundary(c0) => c0.loci(),
            Self::NoUvBox(c0) => c0.loci(),
            Self::SharedBoundary { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::Dome(c0) => c0.loci(),
            Self::Replace(c0) => c0.loci(),
            Self::Delete(c0) => c0.loci(),
            Self::Extend(c0) => c0.loci(),
            Self::Meet(c0) => c0.loci(),
            Self::Draft(c0) => c0.loci(),
            Self::Move(c0) => c0.loci(),
            Self::Net(c0) => c0.loci(),
            Self::WireOrVertex | Self::Fans(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for LocalDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Absent(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Finish(c0) => c0.loci(),
            Self::Pcurves(c0) => c0.loci(),
            Self::Dome(c0) => c0.loci(),
            Self::Tangency(c0) | Self::Corner(c0) => c0.loci(),
            Self::Reverse(c0) => c0.loci(),
            Self::Editable(c0) => c0.loci(),
            Self::Full(..)
            | Self::Boundary
            | Self::Curve(..)
            | Self::Surface(..)
            | Self::NoBox
            | Self::Offset(..)
            | Self::NetEdit(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for LocalError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::Stitch(c0) => c0.loci(),
            Self::Stopped => Vec::new(),
        }
    }
}

impl scx_brep::Located for LocalRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace(c0) | Self::NoOuterLoop(c0) | Self::NothingToUntrim(c0) => c0.loci(),
            Self::NoEdge(c0) => c0.loci(),
            Self::NotAHole { face, .. } => face.loci(),
            Self::Replace(c0) => c0.loci(),
            Self::Delete(c0) => c0.loci(),
            Self::Extend(c0) => c0.loci(),
            Self::Meet(c0) => c0.loci(),
            Self::Draft(c0) => c0.loci(),
            Self::Move(c0) => c0.loci(),
            Self::Net(c0) => c0.loci(),
            Self::PickTaken { pick, .. } => pick.loci(),
            Self::OtherDocument
            | Self::NoFaces
            | Self::EveryFace
            | Self::Dome(..)
            | Self::Fans(..)
            | Self::EdgeEdit(..) => Vec::new(),
        }
    }
}
