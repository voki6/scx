// Written for solidcorex. Apache-2.0.
//! Direct edits of a solid. The move is evaluated on the original body at
//! each drag position. A refused contact does not become the next input.
//!
//! The local edit owns ordinary retrimming. Recognised blends follow their
//! supports even when a strict local move would leave a sharp intersection.
//! A planar end that runs past the opposite end can change the number of
//! walls. A translated feature can open on the outside or leave altogether.
//! The result includes every separated solid (see [`Brep::lumps`]), even
//! a small corner left beyond a cut. A zero-thickness contact may be
//! refused. Advance the motion on the original body across that sample.
//!
//! The extra routes are deliberately bounded. A tilted end needs a
//! straight extrusion with a planar base and planar or cylindrical walls.
//! Every side must meet both ends. An extra shelf or a boss rules this
//! out. A translating pocket or boss must have complete inner rims on
//! invariant planes. A bore on a curved support needs two closed rims
//! on one sphere (two faces in all), cylinder or cone (at most four
//! faces, all others planar). A cylindrical notch can close again on
//! an extrusion with just two end planes and two planar neighbours of
//! the notch between them.
//! A planar patch whose stationary sides meet in one ridge or
//! apex is healed when the parallel motion reaches that event.
//! Other inputs go to the local operator.
//!
//! Changes are relative to the original body, including re-created faces.
//! Use `done.changes.faces.kept(old)` to follow an old face through an
//! edit. The list can be empty or contain several pieces. Brand new
//! intersections need not correspond to any original edge.

use std::collections::BTreeSet;

use scx_brep::{
    Brep, FaceId,
    op::{Cx, Done},
};
use scx_local::{LocalRefusal, Motion, Moved, ReplaceRefusal};
use scx_num::{math::Affine, vector3d::Vec3};
use scx_surface::Surface;

use crate::OffsetError;

mod end;
mod feature;
mod vanish;

/// Move a selection as one operation, preserving the sizes of recognised
/// adjacent rounds. Use the same input for each sample of a drag.
///
/// # Errors
///
/// Invalid picks and unsupported changes are refused. A blend that cannot
/// be rebuilt at its size, an undecidable intersection, cancellation and
/// exhaustion are reported to the caller.
pub fn move_faces(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    edit(body, faces, Request::Motion(by), cx)
}

/// Replace supports together. A hinge edit supplies the new plane through
/// the fixed hinge and the moved edge. Its old finite boundary is not a
/// limit on the extension of the adjacent faces.
///
/// # Errors
///
/// As for [`move_faces`]. Repeated picks are rejected.
pub fn replace_faces(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let ids: Vec<_> = with.iter().map(|(id, _)| *id).collect();
    edit(body, &ids, Request::Supports(with), cx)
}

#[derive(Clone, Copy)]
enum Request<'a> {
    Motion(Motion),
    Supports(&'a [(FaceId, Surface)]),
}

/// Some constructors charge scratch, others return their spend in
/// the report. Account for the part of the report not already charged
/// before handing the remaining allowance to the next stage.
pub(crate) fn stage<T, K>(
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
    op: impl FnOnce(&mut Cx<'_>) -> Result<T, OffsetError>,
    report: impl FnOnce(&T) -> Option<&scx_brep::op::Report<K>>,
) -> Result<T, OffsetError> {
    let before = budget.used();
    let out = cx.metered(budget, op)?;
    // Borrow the full report. The caller retains the step for Done::then,
    // including its warnings, skipped items and accuracy raises.
    let work = report(&out).map_or(0, |r| r.work);
    let extra = work.saturating_sub(budget.used() - before);
    cx.scratch.note_charged(extra);
    budget.charge(extra).map_err(|_| OffsetError::Exhausted)?;
    Ok(out)
}

fn edit(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    validate(body, faces, cx)?;
    let mark = cx.scratch.owed_mark();
    let step = |b: &Brep, cx: &mut Cx<'_>| bare(b, faces, request, cx);
    let mut budget = cx.budget();
    let turn = cx.metered(&mut budget, |cx| {
        crate::blends::prepare_turn(body, faces, &[], cx)
    })?;
    let mut made = cx.metered(&mut budget, |cx| match turn {
        Some(turn) => turn.once(body, cx, step),
        None => step(body, cx),
    })?;
    made.settle(cx.scratch, mark);
    Ok(made)
}

fn validate(body: &Brep, faces: &[FaceId], cx: &Cx<'_>) -> Result<(), OffsetError> {
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if faces.is_empty() {
        return Err(OffsetError::NoFaces);
    }
    let mut seen = BTreeSet::new();
    for &id in faces {
        if body.face(id).is_none() {
            return Err(OffsetError::Local(LocalRefusal::NoFace(id).into()));
        }
        if !seen.insert(id) {
            return Err(OffsetError::Local(
                ReplaceRefusal::Repeated { face: id }.into(),
            ));
        }
    }
    Ok(())
}

/// A reusable analysis for the lifetime of one drag. No mutable global
/// cache or previous preview is involved. Keep the document and algorithm
/// settings fixed and evaluate each motion relative to the original.
#[derive(Debug)]
pub struct Prepared<'a> {
    body: &'a Brep,
    faces: Vec<FaceId>,
    turn: Option<crate::blends::Turn>,
}

/// Read the selected faces and heal their recognised blends once.
///
/// # Errors
///
/// Fails on an invalid selection or a blend that cannot be taken off.
pub fn prepare<'a>(
    body: &'a Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Prepared<'a>, OffsetError> {
    prepare_with_chamfers(body, faces, &[], cx)
}

/// As [`prepare`], also preserving the equal setbacks of named planar
/// chamfers. An untagged flat bevel is otherwise an ordinary plane:
/// geometry alone cannot decide which inclined faces are design bevels.
/// The kernel infers both supports and measures the setback.
///
/// # Errors
///
/// As for [`prepare`]. An ambiguous, non-planar or unequal bevel is refused.
pub fn prepare_with_chamfers<'a>(
    body: &'a Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Prepared<'a>, OffsetError> {
    validate(body, faces, cx)?;
    let turn = crate::blends::prepare_turn(body, faces, chamfers, cx)?;
    Ok(Prepared {
        body,
        faces: faces.to_vec(),
        turn,
    })
}

impl Prepared<'_> {
    /// Move the original selection, reusing the analysis and healed body.
    ///
    /// # Errors
    ///
    /// As for [`move_faces`]. A failure leaves this preparation usable.
    pub fn apply(&self, by: Motion, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        if self.body.resolution() != cx.doc.resolution() {
            return Err(OffsetError::OtherDocument);
        }
        let mark = cx.scratch.owed_mark();
        let step = |b: &Brep, cx: &mut Cx<'_>| bare(b, &self.faces, Request::Motion(by), cx);
        let mut made = match &self.turn {
            Some(turn) => turn.apply(self.body, cx, step),
            None => step(self.body, cx),
        }?;
        made.settle(cx.scratch, mark);
        Ok(made)
    }
}

fn bare(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let mut budget = cx.budget();
    // A declined search also spends part of this call's allowance.
    let closes = vanish::all(body, faces, request, cx, &mut budget)?;
    let scan = budget.used();
    let mut made = cx.metered(&mut budget, |cx| {
        construct(body, faces, request, closes.as_deref(), cx)
    })?;
    made.report = made.report.plus_work(scan);
    Ok(made)
}

fn construct(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    closes: Option<&[FaceId]>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    if let Some(closed) = closes {
        let mut budget = cx.budget();
        let mut made = stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::delete_faces(body, closed, cx).map_err(|error| match error {
                    scx_local::LocalError::Stopped => OffsetError::Stopped,
                    scx_local::LocalError::Defect(scx_local::LocalDefect::Curve(
                        scx_curve::CurveError::Exhausted(_),
                    )) => OffsetError::Exhausted,
                    other => OffsetError::Local(other),
                })
            },
            |d| Some(&d.report),
        )?;
        cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
        // The local report counts intersections. The shared meter also
        // covers planning, fitting and the final crossing check.
        made.report = scx_brep::op::Report {
            work: budget.used(),
            ..made.report
        };
        return Ok(made.kind());
    }
    let mut shift = match request {
        Request::Motion(Motion::Translate(v)) => Some(v),
        _ => None,
    };
    if let [id] = faces
        && let Some(s) = body.face(*id).map(scx_brep::Face::surface)
    {
        let target = match request {
            Request::Supports([(_, new)]) => {
                if let (Surface::Cylinder(a), Surface::Cylinder(b)) = (s, new)
                    && a.radius() == b.radius()
                    && a.frame().z() == b.frame().z()
                    && a.sense() == b.sense()
                {
                    shift = Some(b.frame().origin() - a.frame().origin());
                }
                Some(new.clone())
            }
            Request::Motion(by) if matches!(s, Surface::Plane(_)) => {
                rigid(by).and_then(|m| s.transformed(&m).ok().map(|v| v.0))
            }
            _ => None,
        };
        if let Some(new @ Surface::Plane(_)) = target.as_ref()
            && let Some(made) = end::trim(body, *id, new, cx)?
        {
            return Ok(own(made));
        }
    }
    if let Some(v) = shift
        && v.is_finite()
        && v.length() > 0.
        && let Some(made) = feature::translate(body, faces, v, cx)?
    {
        return Ok(own(made));
    }
    stage(
        cx,
        &mut cx.budget(),
        |cx| {
            match request {
                Request::Motion(by) => scx_local::move_faces(body, faces, by, cx),
                Request::Supports(with) => scx_local::replace_faces(body, with, cx).map(Done::kind),
            }
            .map_err(OffsetError::Local)
        },
        |d| Some(&d.report),
    )
}

/// Replacement faces already name their original supports. The tool
/// is private, including at the new rims.
fn own(mut made: Done<Moved>) -> Done<Moved> {
    made.changes = crate::shell::one_operand(made.changes);
    made
}

fn topology(faces: &[FaceId]) -> OffsetError {
    OffsetError::Unsupported(crate::OffsetUnsupported::TopologyChanges {
        faces: faces.to_vec(),
    })
}

fn rigid(m: Motion) -> Option<Affine> {
    match m {
        Motion::Translate(v) => Some(Affine::translation(v)),
        Motion::Rotate { point, axis, angle } => Affine::rotation(point, axis.as_vec(), angle).ok(),
        Motion::TurnThenShift {
            point,
            axis,
            angle,
            shift,
        } => Some(Affine::translation(shift) * Affine::rotation(point, axis.as_vec(), angle).ok()?),
        Motion::Offset(_) => None,
    }
}
