// Written for solidcorex. Apache-2.0.
//! The boundary representation (01 §2): typed ids, records with their geometry by value, the
//! immutable [`Brep`] and the editable [`Draft`], and the views and iterators over both.
//!
//! - A body is regions, shells, faces, edges and vertices, each in a table by id
//!   ([`id`], [`record`]). A face is one `Arc` record holding its loops of uses (C4); an
//!   edge is a geometry part and an adjacency part, the radial order of its fins.
//! - Reads take `&Brep`; every write goes through a [`Draft`], and [`Draft::finish`] checks
//!   it and stamps its resolution (01 §2.3). Both are `Send + Sync`, and cloning either
//!   bumps reference counts.
//! - A view ([`Face`], [`Edge`], ...) is a borrowed handle on one entity. Over a finished
//!   body a reference across records is the record itself; over a draft it is an `Option`
//!   ([`Stage`]).
//!
//! - Every draft write is recorded: [`Draft::finish`] says what the edit changed
//!   ([`Changes`]), and [`carry`] takes an application's data across it (01 §2.6).
//!
//! Seams for the tasks that follow (research 63 §6.5): the structure and geometry checks
//! (BR2) go in `check` and [`finish`]; cells (BR4, 63 §6.9) in `cells`, `boundary`, `body`
//! and the reads in `query`; pcurves (BR5) and `transform` (BR6) build records through
//! [`Draft`].

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod body;
mod boundary;
mod brep;
mod cells;
mod changes;
mod check;
mod content;
mod cross_proof;
mod document;
mod draft;
pub mod error;
mod fill_shells;
pub mod finish;
mod first_uses;
pub mod id;
mod inner;
pub mod iso_face;
mod line_piece;
pub mod locus;
/// Pieces of loops chained end to start: [`loop_chain::closed_chains`].
pub mod loop_chain;
mod made;
mod meeting;
pub mod need;
pub mod op;
mod part;
mod paying;
pub mod pcurve;
mod pinch;
mod proof;
mod query;
pub mod radial_tie;
pub mod record;
pub mod seam;
mod since;
mod slit;
mod table;
mod tables;
mod touched;
mod use_pairs;
mod use_proof;
mod view;

pub use body::{FaceNode, FaceTree};
pub use boundary::{PaidRegion, UvSide};
pub use brep::Brep;
pub use cells::knot_point;
pub use changes::{
    Carry, Changes, Coincidence, EntityChanges, KeptIndex, LineageError, Merge, Operand, Origin,
    Origins, Split, Touch, Tracked, carry,
};
pub use check::{edge_too_short, least_pole_reach};
pub use cross_proof::{CrossProof, CrossWhy, OperandFace};
pub use document::Document;
pub use draft::{
    Coincident, Draft, EdgeJoin, FaceMerge, FinOrderError, Healed, JoinedRegions, Left, OpenError,
    RadialOrder, Refusal, ReverseError, SplitError, TransformError, Voids, Why,
};
pub use error::{Absent, TableFull};
pub use fill_shells::FillShellsError;
pub use finish::{FinishCause, GeometryCause, OrientationCause, StructureCause, Unfinished};
pub use first_uses::FirstUses;
pub use id::{EdgeId, Entity, EntityKind, FaceId, IdMap, RegionId, ShellId, VertexId};
pub use line_piece::LinePiece;
pub use locus::{Located, Locus};
pub use meeting::{EdgeMeeting, MeetingOff};
pub use part::{Contact, PartError, RegionContact, compound};
pub use pcurve::Start;
pub use pcurve::{
    Between, ExactLoop, FitCause, FittedUse, Given, KeptUses, PROJECTED_GAP_WIDTH,
    PcurveWriteError, Projected, Written, between_samples, between_sections, chart_gap,
    turns_past_check, undecided, within_reach,
};
pub use pinch::{Pinch, pinched};
pub use proof::{Contacts, ContractProof};
pub use query::{CellSides, flat_surface_by};
pub use record::{
    CrossingRun, CrossingRuns, EdgeAdj, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, FaceSide, Fin,
    LoopRecord, MadeOver, RegionRecord, ShellRecord, UseGeom, VertexRecord,
};
pub use since::Since;
pub use use_pairs::{Across, EdgePairs, Piece, UsePair, UsePairs};
pub use use_proof::{OnSurface, UseProof};
pub use view::{Drafting, Edge, Face, Finished, Loop, Region, Shell, Stage, Use, Vertex};

// A body crosses threads whole (01 §2.3, §8): every public type is `Send + Sync`.
const _: () = {
    const fn ok<T: Send + Sync>() {}
    ok::<Brep>();
    ok::<Draft>();
    ok::<Unfinished>();
    ok::<FinishCause>();
    ok::<GeometryCause>();
    ok::<Changes>();
    ok::<CrossProof>();
    ok::<EntityChanges<FaceId>>();
    ok::<Origins>();
    ok::<Split<EdgeId>>();
    ok::<Merge<VertexId>>();
    ok::<Coincidence<FaceId>>();
    ok::<LineageError>();
    ok::<PcurveWriteError>();
    ok::<TransformError>();
    ok::<Healed>();
    ok::<Refusal>();
    ok::<Document>();
    ok::<op::Settings>();
    ok::<op::Scratch>();
    ok::<op::Report<()>>();
    ok::<op::Done<()>>();
    ok::<IdMap>();
    ok::<FaceRecord>();
    ok::<EdgeGeom>();
    ok::<EdgeAdj>();
    ok::<VertexRecord>();
    ok::<ShellRecord>();
    ok::<RegionRecord>();
    ok::<Face<'static>>();
    ok::<Loop<'static>>();
    ok::<Use<'static>>();
    ok::<Edge<'static>>();
    ok::<Vertex<'static>>();
    ok::<Shell<'static>>();
    ok::<Region<'static>>();
    ok::<Face<'static, Drafting<'static>>>();
    ok::<Edge<'static, Drafting<'static>>>();
};

#[cfg(test)]
mod tests;
