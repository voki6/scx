// Written for solidcorex. Apache-2.0.
//! The law extension of a sheet's boundary edges (row `KC-23`; SolidCraft's kernel
//! `surface_extend`, its `ExtendMode::Law` by a distance, the logic Surface > Extend ran on the
//! pin): a strip built from the picked edges' own curves, never from the source surface's
//! parameter box, so a trimmed edge extends too. Each ruling leaves its edge square to it at
//! `angle` to the surface (0: tangent to it; positive turns toward the side the face's normal
//! points to), `distance` long: the ruled strip of [`ruled_strip_close`] on the chain of the
//! picked edges, at the ruled angle `pi/2 - angle` from the face's normal
//! ([`scx_surface::ruled_strip::ruling_angle`]), its free far curves following the rulings'
//! ends within [`scx_surface::ruled_strip::far_tolerance`] of the body's size and the length.
//! On a straight edge of a plane the strip is a plane; on an arc whose rulings keep their angle
//! to its axis a plane ring, a cylinder or a cone; elsewhere the ruled surface to a fitted far
//! curve (Sampled, [`scx_num::cert::Owed::RuledFarCurve`]). The strip is then stitched to the
//! sheet along the picked edges ([`scx_stitch::stitch`]): the sheet's faces are kept as they
//! are, and a strip that does not join along every picked edge is refused.
//!
//! | SolidCraft kernel at the pin (`surface_extend.rs`) | here |
//! |---|---|
//! | `extend_surface`'s law arm by a distance, `law` | [`law_extend`] (whole) |
//! | `picked_edges`' refusals (an edge between two faces, an edge of a hole) | [`law_extend`] by edge ids (the pick by points is app level) |
//! | `law_rulings` | [`Rulings::Angle`] with the ruled angle, mitred (whole) |
//! | `law_strip` | [`ruled_strip_close`] with `far_tolerance` (whole); the pin's message rewording of a chain refusal is app level |
//! | `sewn_to` (SMLib `sheet_of`, the face and edge counts) | [`scx_stitch::stitch`] with [`Want::Sheets`] and the same counts (whole) |
//! | `law_up_to` (up to a plane, a face's surface or sketch curves' sweep) | [`law_up_to`] with a [`Tool`] (whole); turning the face or the sketch curves into a tool is app level |
//! | `keeps_far_edge` (sampled points of a far edge near the cut) | [`law_up_to`]'s far-edge check by the trim's lineage: a piece of a far edge still in the cut (exact, no samples) |
//! | `law_up_to_body`, `reach_of` | [`law_up_to_body`] (whole), stopped by [`scx_boolean::stop::stop_extension`] (the pin's ops `stop_extension`) |
//! | `noted`, `kept_refusal`, `reached_body` | `law::noted`, `law::kept_refusal`, `law::reached_body` (whole; the pin's internal failure is scx's defect kind) |
//! | `law_up_to_tools` | `law::up_to_tools` (whole; [`law_up_to`] is it with one tool) |
//! | `law_past_the_body`, `stopping_faces`, `ends_on`, `on_tolerance`, `inside_points` (#31350) | `law::law_past_the_body`, `law::stopping_faces`, `law::ends_on`, `law::on_tolerance`, `law::inside_points` (whole; faces met first by [`scx_boolean::stop::faces_met_first`], the pin's ops `faces_met_first`; a face's point by [`scx_bodyq::face_point_clear_of_edges`] where the pin asks SMLib) |
//!
//! The pin's body size (the diagonal of its vertices' box, 1 where that is empty) is kept for
//! the far tolerance.

use core::fmt;

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, BodyqRefusal};
use scx_boolean::stop::{MetFirst, Stop, StopError, faces_met_first, stop_extension};
use scx_boolean::{BooleanError, BooleanRefusal, Tool, TrimRefusal, split_faces, trim_by};
use scx_brep::op::{Cx, Done, Event, OwedMark, Report, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, Operand, Origin, VertexId};
use scx_make::{MakeError, Refusal};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Degenerate, PlanarError};
use scx_stitch::{NoItems, StitchError, Want, stitch};
use scx_surface::Surface;
use scx_surface::ruled_strip::{Reach, far_tolerance, ruling_angle, up_to_target};

use crate::ruled::{RuledStrip, Rulings, StripError, StripRefusal, ruled_strip_close};

/// The farthest a law extension reaches (mm; the pin's `extend_surface` distance check).
const MAX_DISTANCE: f64 = 1e6;

/// How many body sizes a strip up to a target is first built long (the pin's `REACH` in
/// `surface_extend.rs`): a target farther than that is not reached.
pub const REACH: f64 = 50.0;

/// What a law extension refuses, as data.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LawRefusal {
    /// The distance is not finite, positive and at most [`MAX_DISTANCE`].
    Distance(f64),
    /// The angle is not finite or lies past
    /// [`ANGLE_LIMIT`](scx_surface::ruled_strip::ANGLE_LIMIT), a right angle, either way.
    Angle(f64),
    /// No edge is picked.
    NoEdges,
    /// The edge does not lie on the sheet's boundary: it lies between two faces (or none).
    NotBoundary(EdgeId),
    /// The edge bounds a hole: the pin does not extend those (untrim takes holes away).
    HoleEdge(EdgeId),
    /// The strip did not join the sheet along every picked edge.
    NotSewn,
    /// Up to a target: the target never reaches the strip, wholly or in part (the piece kept
    /// still holds part of the strip's far edge).
    Missed,
    /// Up to a target: the strip folds over itself (or its corners cut a strip away) before it
    /// reaches the target, or so near that it can't be built.
    FoldsBefore,
    /// Up to a body smaller than the extension: more of the body's faces met first than
    /// [`MAX_STOP_FACES`] (the pin's limit).
    TooManyFaces(usize),
    /// Up to a body smaller than the extension: every face it meets first has a surface that,
    /// extended, cuts or runs into the sheet itself (this face of the target, the first such).
    CutsSheet(FaceId),
    /// Up to a body smaller than the extension: part of the strip runs on past the body and
    /// past the surfaces of the faces it meets first, extended.
    RunsPast,
    /// Up to a body smaller than the extension: the surfaces of the faces it meets first,
    /// extended, stop it elsewhere than on those faces where it meets them (one stops it short
    /// of another, or a curved face's surface cuts it where there is no body).
    StopsOff,
    /// Up to a body smaller than the extension: this face of the sheet has no point clear of
    /// its edges to tell the pieces of the strip joined to the sheet from the rest (the pin's
    /// face points, one inside each face, fail as well).
    NoPointInside(FaceId),
}

/// Why a law extension was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LawError {
    /// The input is wrong.
    Refused(LawRefusal),
    /// The strip was not made.
    Strip(StripError),
    /// The strip did not stitch to the sheet.
    Stitch(StitchError),
    /// The strip was not trimmed by the target, other than by missing it.
    Trim(BooleanError),
    /// Up to a body: the stop at the body refused or failed.
    Stop(StopError),
    /// Up to a body smaller than the extension: a point inside a face of the sheet, or the
    /// distance of a point the strip meets the body at to an edge of the result, was not read.
    Query(BodyqError),
}

impl fmt::Display for LawRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance(d) => write!(
                f,
                "the law extension's distance {d} is not finite, positive and at most {MAX_DISTANCE}"
            ),
            Self::Angle(a) => write!(
                f,
                "the law extension's angle {a} does not lie between -90 and 90 degrees"
            ),
            Self::NoEdges => f.write_str("pick the edges to extend"),
            Self::NotBoundary(_) => f.write_str(
                "an edge between two faces can't be extended: pick edges on the surface's boundary",
            ),
            Self::HoleEdge(_) => f.write_str(
                "not supported yet: extending an edge of a hole (untrim takes holes away)",
            ),
            Self::NotSewn => {
                f.write_str("the extension can't be sewn to the surface along the picked edges")
            }
            Self::Missed => f.write_str(
                "the extension never reaches the target it extends up to (all along the edges)",
            ),
            Self::FoldsBefore => f.write_str(
                "the strip would fold over itself before it reaches the target: use a smaller angle",
            ),
            Self::TooManyFaces(n) => write!(
                f,
                "not supported yet: an extension that meets more than {MAX_STOP_FACES} faces of the body it extends up to first ({n})"
            ),
            Self::CutsSheet(face) => write!(
                f,
                "the surface of face {} of the body it extends up to, extended, cuts the surface itself: extend up to a face that passes it by instead",
                face.raw()
            ),
            Self::RunsPast => f.write_str(
                "part of the extension runs on past the body it would extend up to, and no surface of the faces it meets first, extended, stops it there",
            ),
            Self::StopsOff => f.write_str(
                "the surfaces of the faces of the body the extension meets first, extended, don't stop it on those faces: one stops it short of another, or a curved face's surface cuts it where there is no body (extend up to one face instead)",
            ),
            Self::NoPointInside(face) => write!(
                f,
                "face {} of the surface has no point clear of its edges to tell where the extension starts from",
                face.raw()
            ),
        }
    }
}

impl fmt::Display for LawError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "law extension refused: {r}"),
            Self::Strip(e) => write!(f, "law extension's strip: {e}"),
            Self::Stitch(e) => write!(f, "law extension's sew: {e}"),
            Self::Trim(e) => write!(f, "law extension's cut at the target: {e}"),
            Self::Stop(e) => write!(f, "law extension's stop at the body: {e}"),
            Self::Query(e) => write!(f, "law extension's read past the body: {e}"),
        }
    }
}

impl core::error::Error for LawError {}

impl LawRefusal {
    /// What the caller can do about it: [`ErrorKind::Unsupported`] for what this build does
    /// not extend yet (a hole's edge, more faces than [`MAX_STOP_FACES`]), else
    /// [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::HoleEdge(_) | Self::TooManyFaces(_) => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }
}

impl LawError {
    /// What the caller can do about it, read from the cause (a nested one's own kind).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(r) => r.kind(),
            Self::Strip(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
            Self::Trim(e) => e.kind(),
            Self::Stop(e) => e.kind(),
            Self::Query(e) => e.kind(),
        }
    }
}

impl From<StripError> for LawError {
    fn from(e: StripError) -> Self {
        Self::Strip(e)
    }
}

impl From<StitchError> for LawError {
    fn from(e: StitchError) -> Self {
        Self::Stitch(e)
    }
}

const fn refused<T>(r: LawRefusal) -> Result<T, LawError> {
    Err(LawError::Refused(r))
}

/// The pin's body size: the diagonal of the box of its vertices, 1 where that is empty or not
/// finite.
fn size_of(body: &Brep) -> f64 {
    let d = Extent3d::hull(body.vertices().map(scx_brep::Vertex::point))
        .map_or(0.0, |b| (b.max() - b.min()).length());
    if d.is_finite() && d > 0.0 { d } else { 1.0 }
}

/// The sheet `body` with its boundary `edges` (one chain) extended by the law strip at `angle`
/// (radians, within a right angle either way, where it stands along the surface's normal; 0
/// tangent to the surface) reaching
/// `distance` (the pin's `extend_surface` in `ExtendMode::Law` by a distance; the
/// [module](self) says how). The result is one sheet: `body`'s faces kept (operand 0 of the
/// changes), the strip's faces made from the edges they stand on (operand 1).
///
/// # Errors
///
/// - [`LawRefusal`] for a distance or angle out of range, no edges, an edge between two faces
///   or of a hole, and a strip that does not join along every edge.
/// - [`LawError::Strip`] as [`ruled_strip_close`] refuses (a fold, far curves straying, the
///   chain).
/// - [`LawError::Stitch`] as [`stitch`] refuses.
pub fn law_extend(
    body: &Brep,
    edges: &[EdgeId],
    angle: f64,
    distance: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    if !(distance.is_finite() && distance > 0.0 && distance <= MAX_DISTANCE) {
        return refused(LawRefusal::Distance(distance));
    }
    let ruled = picked(body, edges, angle)?;
    let mark = cx.scratch.owed_mark();
    let strip = strip(body, edges, ruled, distance, cx)?;
    sewn_to(body, &strip, edges.len(), mark, cx)
}

/// The ruled angle of a law extension at `angle`, once `edges` are checked as the pin's
/// `picked_edges` checks them (some edge, each on the sheet's boundary and not of a hole).
fn picked(body: &Brep, edges: &[EdgeId], angle: f64) -> Result<f64, LawError> {
    let Ok(ruled) = ruling_angle(angle) else {
        return refused(LawRefusal::Angle(angle));
    };
    if edges.is_empty() {
        return refused(LawRefusal::NoEdges);
    }
    for &e in edges {
        let edge = body
            .edge(e)
            .ok_or(LawError::Refused(LawRefusal::NotBoundary(e)))?;
        let [fin] = edge.fins().collect::<Vec<_>>()[..] else {
            return refused(LawRefusal::NotBoundary(e));
        };
        // A face's outer loop is its first.
        let outer = body.face(fin.face).and_then(|f| {
            f.record()
                .loops
                .first()
                .map(|l| l.uses.iter().any(|u| u.edge == e))
        });
        if outer != Some(true) {
            return refused(LawRefusal::HoleEdge(e));
        }
    }
    Ok(ruled)
}

/// The law strip alone off `edges` at the ruled angle `ruled`, `length` long (the pin's
/// `law_strip`).
fn strip(
    body: &Brep,
    edges: &[EdgeId],
    ruled: f64,
    length: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, LawError> {
    let r = RuledStrip::new(
        length,
        Rulings::Angle {
            angle: ruled,
            reference: None,
        },
    );
    let tol = far_tolerance(size_of(body), length);
    Ok(ruled_strip_close(body, edges, &r, tol, cx)?.done.body)
}

/// `strip` stitched to `body` along the `count` edges it stands on (the pin's `sewn_to`), the
/// notes owed since `mark` settled on the result.
fn sewn_to(
    body: &Brep,
    strip: &Brep,
    count: usize,
    mark: OwedMark,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    let mut done = stitch(&[body, strip], Want::Sheets, cx)?.done;
    let faces = body.faces().len() + strip.faces().len();
    let joined = done.body.edges().len() + count == body.edges().len() + strip.edges().len();
    if done.body.faces().len() != faces || !joined {
        return refused(LawRefusal::NotSewn);
    }
    let mut warnings = settle(&mut done.body, cx.scratch, mark);
    if !warnings.is_empty() {
        warnings.extend(core::mem::take(&mut done.report.warnings));
        warnings.sort();
        warnings.dedup();
        let rep = core::mem::replace(&mut done.report, Report::empty(0));
        done.report = Report::new(warnings, rep.skipped, rep.raised, rep.work);
    }
    Ok(done)
}

/// Whether a strip refusal is one of a strip that folds over itself, or whose corners cut a
/// strip away (the pin's `folds` in `law_up_to`): a shorter strip may not. A planar strip
/// whose far edge has shrunk to a point (its face's profile refused with a segment too
/// short) is one built so near its fold that it can't be: the pin's length search takes any
/// strip that fails in its bisection as folded, and [`up_to_target`] asks the caller to name
/// that failure here.
const fn folds(e: &LawError) -> bool {
    matches!(
        e,
        LawError::Strip(
            StripError::Refused(StripRefusal::Folds { .. } | StripRefusal::CutAway { .. })
                | StripError::Make(MakeError::Refused(Refusal::Profile(
                    PlanarError::Degenerate {
                        why: Degenerate::Short,
                        ..
                    }
                )))
        )
    )
}

/// The sheet `body` with its boundary `edges` (one chain) extended by the law strip at `angle`
/// up to `tool`: a plane, a face's surface (over its whole domain) or a sheet such as sketch
/// curves swept along their normal (the pin's `extend_surface` in `ExtendMode::Law` up to a
/// `SplitTool`, its `law_up_to`). The strip is built [`REACH`] body sizes long, trimmed by the
/// tool keeping the piece on the edges (each edge's middle picks it), and stitched to `body`
/// as [`law_extend`] stitches it; `body` itself is never cut.
///
/// A strip the tool misses, wholly or in part (a piece of the strip's far edge is still in
/// the piece kept), is refused [`LawRefusal::Missed`]. Where the long strip folds over itself
/// (or its corners cut a strip away) a shorter one is built by the pin's length search
/// ([`up_to_target`]): only a target the strip reaches before it folds is taken, else
/// [`LawRefusal::FoldsBefore`]. That search builds strips of other lengths after a fold
/// refusal: the pin's retry, ported as written, and the result owes [`Owed::PinRetry`] when
/// it ran more than one strip (RD62).
///
/// # Errors
///
/// - [`LawRefusal`]: the angle, no edges, an edge between two faces or of a hole, a miss, a
///   fold before the target, a strip that does not join along every edge.
/// - [`LawError::Strip`] as [`ruled_strip_close`] refuses other than by folding.
/// - [`LawError::Trim`] as [`trim_by`] fails other than by a refusal (a refusal is a miss).
/// - [`LawError::Stitch`] as [`stitch`] refuses.
pub fn law_up_to(
    body: &Brep,
    edges: &[EdgeId],
    angle: f64,
    tool: Tool<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    let ruled = picked(body, edges, angle)?;
    let reach = size_of(body).max(1e-6) * REACH;
    up_to_tools(body, edges, ruled, &[tool], reach, cx)
}

/// [`law_up_to`] with the strip built up to `reach` long and cut by each of `tools` in turn,
/// keeping the piece on the edges, so that it stops where it first meets one of them (the
/// pin's `law_up_to_tools`). With several tools, one that no longer crosses the strip
/// (another cut it shorter) cuts nothing; a strip one of them misses in part, after all the
/// cuts, is refused [`LawRefusal::Missed`], as [`law_up_to`] refuses it.
fn up_to_tools(
    body: &Brep,
    edges: &[EdgeId],
    ruled: f64,
    tools: &[Tool<'_>],
    reach: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    let mark = cx.scratch.owed_mark();
    let size = size_of(body);
    let on_edges: Vec<Point3> = edges
        .iter()
        .map(|&e| {
            scx_bodyq::edge_middle(body, e).ok_or(LawError::Refused(LawRefusal::NotBoundary(e)))
        })
        .collect::<Result<_, _>>()?;
    let ends = edge_ends(body, edges);
    let mut tries = 0_usize;
    let attempt = |length: f64| -> Result<Option<Brep>, LawError> {
        tries += 1;
        let long = strip(body, edges, ruled, length, cx)?;
        // The cuts so far, their changes against `long`.
        let mut cut: Option<Done<scx_boolean::NoItems>> = None;
        for &tool in tools {
            let from = cut.as_ref().map_or(&long, |c| &c.body);
            let next = match trim_by(from, tool, &on_edges, cx) {
                Ok(next) => next,
                Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::DoesNotCut)))
                    if tools.len() > 1 =>
                {
                    continue;
                }
                Err(BooleanError::Refused(_)) => return Ok(None),
                Err(e) => return Err(LawError::Trim(e)),
            };
            cut = Some(match cut {
                None => next,
                Some(c) => {
                    let changes = c.changes.then(next.changes, &next.body, |op| op);
                    Done::new(next.body, changes, next.report)
                }
            });
        }
        let Some(cut) = cut else {
            // No tool cut the strip: it runs on past them all.
            return Ok(None);
        };
        if keeps_far_edge(&long, &cut, &ends, far_tolerance(size, length)) {
            return Ok(None);
        }
        Ok(Some(cut.body))
    };
    // The pin's own retry (RD62): strips of other lengths after a fold refusal.
    let reached = up_to_target(reach, attempt, folds)?;
    if tries > 1 {
        cx.scratch.owe(Owed::PinRetry, None);
    }
    let cut = match reached {
        Reach::Cut(cut) => cut,
        Reach::Missed => return refused(LawRefusal::Missed),
        Reach::Folded => return refused(LawRefusal::FoldsBefore),
    };
    sewn_to(body, &cut, edges.len(), mark, cx)
}

/// The points at the ends of `edges` of `body`.
fn edge_ends(body: &Brep, edges: &[EdgeId]) -> Vec<Point3> {
    edges
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .filter_map(|v| body.vertex(v).map(scx_brep::Vertex::point))
        .collect()
}

/// Whether `cut`, the strip `long` trimmed at a target, still holds a piece of the strip's far
/// edge, so the target missed the strip there (the pin's `keeps_far_edge`). A far edge is a
/// boundary edge of `long` with neither end within `tol` of the picked edges' ends `ends`
/// (the rulings' far ends and the far curves between them). The trim's changes are against
/// `long`: a far edge kept is an edge of `cut` it did not create with the far edge's id, a
/// piece of one an edge it created with the far edge among its origins. Read off the lineage,
/// with no samples (the pin samples points of each far edge near the cut).
fn keeps_far_edge(
    long: &Brep,
    cut: &Done<scx_boolean::NoItems>,
    ends: &[Point3],
    tol: f64,
) -> bool {
    let on_edge = |v: VertexId| {
        long.vertex(v)
            .map(scx_brep::Vertex::point)
            .is_some_and(|p| ends.iter().any(|q| (p - *q).length() <= tol))
    };
    let far: BTreeSet<EdgeId> = long
        .edges()
        .filter(|e| e.fins().len() == 1 && !e.ends().into_iter().any(on_edge))
        .map(scx_brep::Edge::id)
        .collect();
    cut.body
        .edges()
        .any(|e| match cut.changes.edges.origins(e.id()) {
            None => far.contains(&e.id()),
            Some(o) => o
                .iter()
                .any(|x| matches!(x, Origin::Edge(f) if far.contains(f))),
        })
}

/// How far a law strip off `body`'s edges (`from`, a point on them) reaches to pass all of
/// `target` (the pin's `reach_of`): [`REACH`] body sizes, or past the farthest corner of the
/// target's box from `from` with two body sizes to spare, when that is farther.
fn reach_of(body: &Brep, from: Point3, target: &Brep) -> f64 {
    let size = size_of(body).max(1e-6);
    let own = size * REACH;
    target
        .bounding_box()
        .map_or(own, |b| own.max(b.max_distance_to_point(from) + 2.0 * size))
}

/// Whether `e` is a defect (the pin's internal failure), a nested one too.
fn defect(e: &LawError) -> bool {
    e.kind() == ErrorKind::Defect
}

/// Whether `e` ends a law extension wherever it happens, never read as a geometric answer (a
/// fold, a miss): the caller stopped it, its budget ran out, or a defect. A strip of another
/// length would not be built either.
fn ends_search(e: &LawError) -> bool {
    matches!(
        e.kind(),
        ErrorKind::Cancelled | ErrorKind::Exhausted | ErrorKind::Defect
    )
}

/// `e`, a failure of a law strip up to a body (`stopped`: the stop's, else building the
/// strip), noted in `refused` ([`kept_refusal`]) unless it is a strip that could not be built
/// short of a defect (the pin's `noted`): one so near its fold it can't be built is a fold,
/// never told.
fn noted(refused: &mut Option<LawError>, e: LawError, stopped: bool) -> LawError {
    if stopped || defect(&e) {
        *refused = Some(kept_refusal(refused.take(), &e));
    }
    e
}

/// The refusal kept of `saved` and a new one `e`: the first defect, else the first refusal
/// (the pin's `kept_refusal`).
fn kept_refusal(saved: Option<LawError>, e: &LawError) -> LawError {
    match saved {
        Some(s) if defect(&s) || !defect(e) => s,
        _ => e.clone(),
    }
}

/// What a law extension up to a body comes to (the pin's `reached_body`): the strip cut, a
/// miss, or a fold, unless the stop refused a strip it was given (`refused`), whose reason is
/// told. A strip found later still stands over a refusal of a longer one; a defect of the stop
/// is never hidden by one.
fn reached_body<T>(reach: Reach<T>, refused: Option<LawError>) -> Result<T, LawError> {
    match (reach, refused) {
        (_, Some(e)) if defect(&e) => Err(e),
        (Reach::Cut(cut), _) => Ok(cut),
        (_, Some(e)) => Err(e),
        (Reach::Missed, None) => refused_(LawRefusal::Missed),
        (Reach::Folded, None) => refused_(LawRefusal::FoldsBefore),
    }
}

const fn refused_<T>(r: LawRefusal) -> Result<T, LawError> {
    refused(r)
}

/// A strip's attempt as the pin's length search sees it: a fold (or, once some strip was
/// built, any failure: the pin's bisection takes every failure as folding), or a failure that
/// ends the search.
enum Probe {
    Fold,
    Fail(LawError),
}

/// The sheet `body` with its boundary `edges` (one chain) extended by the law strip at `angle`
/// up to the whole body `target`, stopped where it first runs into `target`'s faces as they are,
/// never extended (the pin's `extend_surface` in `ExtendMode::Law` up to `UpToBody`, its
/// `law_up_to_body`): the strip built long enough to pass all of `target` ([`reach_of`]) and
/// stitched to `body` ([`law_extend`]), then stopped by [`stop_extension`], keeping the pieces
/// `body`'s faces lie in. `body` itself is never cut (the stop refuses a target that cuts it).
///
/// A strip that meets no face of the target from in front is refused [`LawRefusal::Missed`]. Where the
/// long strip folds over itself, the pin's length search ([`up_to_target`], RD62, as
/// [`law_up_to`]) builds shorter ones: only a target the strip reaches before it folds is
/// taken, else [`LawRefusal::FoldsBefore`]. As in the pin, once some strip was built every
/// later failure counts as folding in the search, and the first refusal of the stop is told
/// instead of a miss or a fold, unless a strip found later is cut ([`reached_body`]). A stop,
/// a spent budget or a defect, the stop's or one nested in a strip's maker, ends the search
/// wherever it happens and is told as it is ([`ends_search`]): never a fold or a miss.
///
/// Where no strip that was built meets the body all along (a body smaller than the extension,
/// the long strip folding or not) and the stop refused none, the longest of them that the body
/// missed in part is cut by the surfaces of the faces it meets first, extended
/// ([`law_past_the_body`], the pin's #31350), never a longer one that folds.
///
/// The stop's side test is Sampled ([`scx_num::cert::Owed::ExtensionSide`]): the pin's, at
/// seven fractions of each cut edge.
///
/// # Errors
///
/// As [`law_up_to`], with [`LawError::Stop`] for the stop's refusals and failures (a piece
/// that runs on past a side of the body, a target cutting `body`).
pub fn law_up_to_body(
    body: &Brep,
    edges: &[EdgeId],
    angle: f64,
    target: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    let ruled = picked(body, edges, angle)?;
    let mark = cx.scratch.owed_mark();
    let size = size_of(body);
    let from = edges
        .first()
        .and_then(|&e| scx_bodyq::edge_middle(body, e))
        .ok_or(LawError::Refused(LawRefusal::NoEdges))?;
    let reach = reach_of(body, from, target);
    let ends = edge_ends(body, edges);
    // Rulings that all run one way, decided up front: one straight edge of a plane, whose
    // strip is a plane (each ruling the same direction). The stop then proves sides against
    // that direction; every other strip takes the pin's sampled side test. Straight is decided
    // from the curve exactly: a line, a NURBS curve of degree 1 with two control points of one
    // weight (`as_line`), or one whose control points lie exactly on the line through its ends
    // and run along it one way (`line_within` at zero; the convex hull property), as recorded
    // bodies carry straight edges.
    let one_way = match edges {
        [e] => body.edge(*e).is_some_and(|edge| {
            matches!(
                edge.shape(),
                EdgeShape::Curve { curve, interval }
                    if curve.as_line().is_some() || curve.line_within(*interval, 0.0).is_some()
            ) && edge
                .uses()
                .all(|u| matches!(u.face().surface(), Surface::Plane(_)))
        }),
        _ => false,
    };
    let mut refused: Option<LawError> = None;
    // The longest strip that was built and that the body missed in part.
    let mut longest_missed: Option<f64> = None;
    let mut built = false;
    let mut tries = 0_usize;
    let attempt = |length: f64| -> Result<Option<Done<NoItems>>, Probe> {
        tries += 1;
        cx.trace.event(Event::Phase("law.strip"));
        let probe = |e: LawError, built: bool| {
            if ends_search(&e) {
                Probe::Fail(e)
            } else if built || folds(&e) {
                Probe::Fold
            } else {
                Probe::Fail(e)
            }
        };
        let was = built;
        let long = strip(body, edges, ruled, length, cx)
            .and_then(|s| {
                let m = cx.scratch.owed_mark();
                sewn_to(body, &s, edges.len(), m, cx)
            })
            .map_err(|e| probe(noted(&mut refused, e, false), was))?;
        let tol = far_tolerance(size, length);
        let (seeds, far, ruling) = seeds_and_far(&long.body, &long.changes, &ends, tol);
        let along = if one_way { ruling } else { None };
        let stopped = stop_extension(&long.body, body, &seeds, &far, along, target, cx)
            .map_err(|e| probe(noted(&mut refused, LawError::Stop(e), true), was))?;
        built = true;
        Ok(match stopped {
            Stop::Clear { .. } => {
                cx.trace.event(Event::Phase("law.missed"));
                longest_missed = Some(longest_missed.map_or(length, |l| l.max(length)));
                None
            }
            Stop::Stopped(cut) => {
                let cut = *cut;
                let changes = long.changes.then(cut.changes, &cut.body, |op| {
                    if op.raw() == 1 {
                        Operand::from_raw(2)
                    } else {
                        op
                    }
                });
                Some(Done::new(
                    cut.body,
                    changes,
                    Report::new(
                        cut.report.warnings,
                        Vec::new(),
                        cut.report.raised,
                        cut.report.work,
                    ),
                ))
            }
        })
    };
    // The pin's own retry (RD62): strips of other lengths after a fold refusal.
    let reached = up_to_target(reach, attempt, |p| matches!(p, Probe::Fold));
    if tries > 1 {
        cx.scratch.owe(Owed::PinRetry, None);
    }
    let reached = match reached {
        Ok(r) => r,
        Err(Probe::Fail(e)) => return Err(e),
        // `up_to_target` passes on only what is not a fold.
        Err(Probe::Fold) => Reach::Folded,
    };
    // Missed, or folded past a strip the body missed in part, the stop refusing none.
    let short = matches!(reached, Reach::Missed | Reach::Folded) && refused.is_none();
    let mut done = match (reached_body(reached, refused), longest_missed) {
        (Ok(cut), _) => cut,
        (Err(missed), Some(length)) if short => {
            law_past_the_body(body, edges, ruled, target, length, missed, cx)?
        }
        (Err(e), _) => return Err(e),
    };
    let mut warnings = settle(&mut done.body, cx.scratch, mark);
    if !warnings.is_empty() {
        warnings.extend(core::mem::take(&mut done.report.warnings));
        warnings.sort();
        warnings.dedup();
        let rep = core::mem::replace(&mut done.report, Report::empty(0));
        done.report = Report::new(warnings, rep.skipped, rep.raised, rep.work);
    }
    Ok(done)
}

/// The most faces of a target whose surfaces, extended, cut an extension past it (the pin's
/// `MAX_STOP_FACES` in `surface_extend.rs`).
pub const MAX_STOP_FACES: usize = 64;

/// A law extension up to a whole body smaller than it ([`law_up_to_body`] found part of the
/// strip that never meets it; the pin's `law_past_the_body`, #31350): the strip `reach` long
/// (one that was built and that the body missed in part, so short of any fold), stitched to
/// the sheet, meets `target` first on some faces ([`faces_met_first`], from a point inside
/// each of `body`'s faces); of those whose surfaces pass the sheet by ([`stopping_faces`]),
/// the strip is cut by the surfaces, each extended over its whole domain as up to one face,
/// and stitched to the sheet ([`up_to_tools`]). `missed` (the search's miss or fold) is told
/// where the strip can't be built or meets no face from in front, as in the pin. Refused
/// [`LawRefusal::RunsPast`] where part of it still runs on past every such surface, and
/// [`LawRefusal::StopsOff`] where the cut does not end on those faces where the strip meets
/// them ([`ends_on`]). A stop, a spent budget or a defect anywhere in it (the rebuild
/// included) is told as it is, never as `missed`.
///
/// Sampled as [`faces_met_first`] is ([`Owed::ExtensionSide`], owed when it sampled a side).
fn law_past_the_body(
    body: &Brep,
    edges: &[EdgeId],
    ruled: f64,
    target: &Brep,
    reach: f64,
    missed: LawError,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    cx.trace.event(Event::Phase("law.past_the_body"));
    let mark = cx.scratch.owed_mark();
    let long = match strip(body, edges, ruled, reach, cx)
        .and_then(|s| sewn_to(body, &s, edges.len(), mark, cx))
    {
        Ok(long) => long,
        // Stopped, out of budget or a defect: told as it is.
        Err(e) if ends_search(&e) => return Err(e),
        // As the pin: a strip that can't be built at the length it was built at before tells
        // the search's refusal.
        Err(_) => return Err(missed),
    };
    let inside = inside_points(body, cx)?;
    let met = faces_met_first(&long.body, body, &inside, target, cx).map_err(LawError::Stop)?;
    if let Some(owed) = met.owed {
        cx.scratch.owe(owed, None);
    }
    let met = stopping_faces(body, target, met.faces, missed, cx)?;
    let tools: Vec<Tool<'_>> = met
        .iter()
        .filter_map(|m| target.face(m.face))
        .map(|f| Tool::Surface(f.surface()))
        .collect();
    let out = up_to_tools(body, edges, ruled, &tools, reach, cx).map_err(|e| match e {
        LawError::Refused(LawRefusal::Missed) => LawError::Refused(LawRefusal::RunsPast),
        e => e,
    })?;
    let points: Vec<Point3> = met.iter().flat_map(|m| m.points.iter().copied()).collect();
    if !ends_on(&out.body, &points, on_tolerance(&out.body, target), cx)? {
        return refused(LawRefusal::StopsOff);
    }
    Ok(out)
}

/// A point inside each face of `body`, clear of its edges (the pin's `inside_points`, a face
/// point of each face): [`scx_bodyq::face_point_clear_of_edges`] near the face's first vertex,
/// as far in as the face has room for, up to the body's size. Every face gets one, as the
/// pin's face points require (a face left out could lose a piece of the strip joined to the
/// sheet, and with it the faces it meets first): a face with none is refused
/// [`LawRefusal::NoPointInside`].
fn inside_points(body: &Brep, cx: &mut Cx<'_>) -> Result<Vec<Point3>, LawError> {
    let reach = size_of(body);
    let mut budget = cx.budget();
    let mut inside = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let near = face
            .record()
            .loops
            .first()
            .and_then(|l| l.uses.first())
            .and_then(|u| body.edge(u.edge))
            .and_then(|e| body.vertex(e.ends()[0]))
            .map(scx_brep::Vertex::point)
            .ok_or_else(|| LawError::Refused(LawRefusal::NoPointInside(face.id())))?;
        let p = scx_bodyq::face_point_clear_of_edges(
            body,
            face.id(),
            near,
            reach,
            &mut budget,
            cx.stop,
        )
        .map_err(LawError::Query)?
        .ok_or_else(|| LawError::Refused(LawRefusal::NoPointInside(face.id())))?;
        inside.push(p);
    }
    Ok(inside)
}

/// Of the faces of `target` a strip off `body` meets first (`met`, each with points along
/// where it does: [`faces_met_first`]), those whose surfaces, extended, pass `body` by (the
/// pin's `stopping_faces`): [`split_faces`] by the face's surface over its whole domain cuts
/// none of `body`'s faces. A face whose extended surface cuts or runs into the sheet (a side
/// the strip runs nearly along, a face slanting back over the edge) is left out while others
/// are left to stop the strip; where none is left, that is refused
/// [`LawRefusal::CutsSheet`]. `missed` (the search's refusal) is told where no face is met
/// from in front at all.
fn stopping_faces(
    body: &Brep,
    target: &Brep,
    met: Vec<MetFirst>,
    missed: LawError,
    cx: &mut Cx<'_>,
) -> Result<Vec<MetFirst>, LawError> {
    if met.is_empty() {
        return Err(missed);
    }
    if met.len() > MAX_STOP_FACES {
        return refused(LawRefusal::TooManyFaces(met.len()));
    }
    let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let mut kept = Vec::with_capacity(met.len());
    let mut crossing = None;
    for m in met {
        // A face `faces_met_first` names is the target's.
        let Some(face) = target.face(m.face) else {
            return Err(LawError::Query(BodyqError::Refused(
                BodyqRefusal::NoEntity {
                    entity: scx_brep::Entity::Face(m.face),
                },
            )));
        };
        match split_faces(body, &all, &[Tool::Surface(face.surface())], cx) {
            Ok(done) if done.changes.is_empty() => kept.push(m),
            // It crosses the sheet, or runs into it and ends there.
            Ok(_) | Err(BooleanError::Refused(_)) => {
                crossing.get_or_insert(m.face);
            }
            Err(e) => return Err(LawError::Trim(e)),
        }
    }
    match (kept.is_empty(), crossing) {
        (true, Some(face)) => refused(LawRefusal::CutsSheet(face)),
        _ => Ok(kept),
    }
}

/// How near a point must be to an edge to lie on it (the pin's `on_tolerance`): ten times the
/// larger zone of `a`'s and `b`'s resolutions, and at least a ten-millionth of `a`'s size.
fn on_tolerance(a: &Brep, b: &Brep) -> f64 {
    let zone = a.resolution().zone().mm().max(b.resolution().zone().mm());
    (10.0 * zone).max(1e-7 * size_of(a))
}

/// Whether every one of `points` lies within `tol` of a boundary edge of `cut` (one used by
/// one face; [`scx_bodyq::edge_distance`]), the pin's `ends_on`: where the strip meets the
/// faces it was cut by, it ends there, neither short of them (a face set back behind
/// another's extended surface) nor past them (a curved face's surface, extended, cutting
/// where there is no body).
fn ends_on(cut: &Brep, points: &[Point3], tol: f64, cx: &mut Cx<'_>) -> Result<bool, LawError> {
    let edges: Vec<EdgeId> = cut
        .edges()
        .filter(|e| e.fins().len() == 1)
        .map(scx_brep::Edge::id)
        .collect();
    let mut budget = cx.budget();
    for &p in points {
        let mut on = false;
        for &e in &edges {
            let d = scx_bodyq::edge_distance(cut, e, p, &mut budget, cx.stop)
                .map_err(LawError::Query)?;
            if d.mm() <= tol {
                on = true;
                break;
            }
        }
        if !on {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The faces of `long` (the sheet and strip stitched, `changes` against them) that are the
/// sheet's (operand 0, edited in place: the faces the stitch did not create), its far edges: the strip's (operand 1) boundary edges with neither
/// end within `tol` of the picked edges' ends `ends` (the rulings' far ends and the far curves
/// between them), and the direction of a side ruling (a strip boundary edge with one end on
/// the edges), base to far end, where there is one.
fn seeds_and_far(
    long: &Brep,
    changes: &Changes,
    ends: &[Point3],
    tol: f64,
) -> (Vec<FaceId>, Vec<EdgeId>, Option<Vec3<f64>>) {
    let of = |o: Option<&scx_brep::Origins>, raw: u32| {
        o.is_some_and(|o| {
            o.iter()
                .any(|x| matches!(x, Origin::Operand(op, _) if op.raw() == raw))
        })
    };
    let seeds = long
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| changes.faces.origins(f).is_none())
        .collect();
    let point = |v: VertexId| long.vertex(v).map(scx_brep::Vertex::point);
    let on_edge =
        |v: VertexId| point(v).is_some_and(|p| ends.iter().any(|q| (p - *q).length() <= tol));
    let mut far = Vec::new();
    let mut ruling = None;
    for e in long.edges() {
        if e.fins().len() != 1 || !of(changes.edges.origins(e.id()), 1) {
            continue;
        }
        let [a, b] = e.ends();
        match (on_edge(a), on_edge(b)) {
            (false, false) => far.push(e.id()),
            (true, true) => {}
            (base_a, _) => {
                let (base, tip) = if base_a { (a, b) } else { (b, a) };
                if ruling.is_none()
                    && let (Some(p), Some(q)) = (point(base), point(tip))
                {
                    ruling = Some(q - p);
                }
            }
        }
    }
    (seeds, far, ruling)
}

impl scx_brep::Located for LawError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Strip(c0) => c0.loci(),
            Self::Stitch(c0) => c0.loci(),
            Self::Trim(c0) => c0.loci(),
            Self::Stop(c0) => c0.loci(),
            Self::Query(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for LawRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotBoundary(c0) | Self::HoleEdge(c0) => c0.loci(),
            Self::NoPointInside(c0) => c0.loci(),
            Self::Distance(..)
            | Self::Angle(..)
            | Self::NoEdges
            | Self::NotSewn
            | Self::Missed
            | Self::FoldsBefore
            | Self::TooManyFaces(..)
            | Self::RunsPast
            | Self::StopsOff
            // A face of the target, not of the sheet extended: no place on the result.
            | Self::CutsSheet(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_boolean::stop::{Phase, StopCause};
    use scx_make::RuledError;

    fn stop(cause: StopCause) -> LawError {
        LawError::Stop(StopError {
            phase: Phase::Select,
            cause,
        })
    }

    /// The pin's `a_law_extension_up_to_a_body_tells_the_stops_refusal`: a law extension up to
    /// a body that the stop refused a strip for says why, not that the strip folds or misses;
    /// a cut found later stands over a refusal but never over a defect; the first defect is
    /// kept over a refusal and over a later defect, the first refusal over a later one;
    /// building a strip notes only a defect, the stop every failure.
    #[test]
    fn a_law_extension_up_to_a_body_tells_the_stops_refusal() {
        let past = stop(StopCause::PartialShadow(EdgeId::from_raw(3)));
        for reach in [Reach::<()>::Folded, Reach::Missed] {
            assert_eq!(reached_body(reach, Some(past.clone())), Err(past.clone()));
        }
        assert_eq!(
            reached_body(Reach::<()>::Folded, None),
            Err(LawError::Refused(LawRefusal::FoldsBefore))
        );
        assert_eq!(
            reached_body(Reach::<()>::Missed, None),
            Err(LawError::Refused(LawRefusal::Missed))
        );
        assert_eq!(reached_body(Reach::Cut(7), Some(past.clone())), Ok(7));
        let internal = stop(StopCause::Build);
        assert!(defect(&internal));
        assert_eq!(
            reached_body(Reach::Cut(7), Some(internal.clone())),
            Err(internal.clone())
        );
        let other = stop(StopCause::Build);
        assert_eq!(kept_refusal(Some(past.clone()), &internal), internal);
        assert_eq!(kept_refusal(Some(internal.clone()), &past), internal);
        assert_eq!(kept_refusal(Some(internal.clone()), &other), internal);
        assert_eq!(kept_refusal(None, &past), past);
        let first = stop(StopCause::CutsOriginal { body: 0 });
        assert_eq!(kept_refusal(Some(first.clone()), &past), first);
        let near_fold = LawError::Strip(StripError::Refused(StripRefusal::Folds { strip: 0 }));
        let mut refused = None;
        assert_eq!(noted(&mut refused, near_fold.clone(), false), near_fold);
        assert_eq!(refused, None);
        noted(&mut refused, past.clone(), true);
        assert_eq!(refused, Some(past));
        noted(&mut refused, internal.clone(), false);
        assert_eq!(refused, Some(internal.clone()));
        assert_eq!(reached_body(Reach::Cut(7), refused), Err(internal));
    }

    /// A stop, a spent budget or a defect, nested in a strip's maker or the stop's, ends the
    /// search and is told as it is; a fold, a miss or another refusal does not. A defect nested
    /// in a strip is one (it is noted, as the stop's are).
    #[test]
    fn a_stop_a_spent_budget_or_a_defect_ends_the_search() {
        let stopped = LawError::Strip(StripError::Make(MakeError::Stopped(
            scx_num::budget::Stopped,
        )));
        assert_eq!(stopped.kind(), ErrorKind::Cancelled);
        assert!(ends_search(&stopped));
        assert!(!defect(&stopped));
        for (e, kind) in [
            (stop(StopCause::Cancelled), ErrorKind::Cancelled),
            (stop(StopCause::Exhausted), ErrorKind::Exhausted),
            (stop(StopCause::Build), ErrorKind::Defect),
        ] {
            assert_eq!(e.kind(), kind);
            assert!(ends_search(&e), "{e:?}");
        }
        let nested = LawError::Strip(StripError::Ruled(RuledError::Defect { why: "test" }));
        assert!(ends_search(&nested));
        assert!(defect(&nested));
        let mut refused = None;
        noted(&mut refused, nested.clone(), false);
        assert_eq!(refused, Some(nested));
        for e in [
            LawError::Strip(StripError::Refused(StripRefusal::Folds { strip: 0 })),
            LawError::Refused(LawRefusal::Missed),
            LawError::Refused(LawRefusal::NoPointInside(FaceId::from_raw(2))),
            stop(StopCause::PartialShadow(EdgeId::from_raw(3))),
        ] {
            assert!(!ends_search(&e), "{e:?}");
        }
        assert_eq!(
            LawError::Refused(LawRefusal::TooManyFaces(65)).kind(),
            ErrorKind::Unsupported
        );
    }
}
