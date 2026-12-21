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
//! the notch between them. A planar end takes a parallel shoulder
//! with it after closing the step between them.
//! A single bore may cross straight or circular risers and open corners
//! in stock with a common interior section (up to two supports at
//! each height). A partially exposed
//! floor keeps its depth when the wall moves across the step.
//! Other inputs go to the local operator.
//!
//! Changes are relative to the original body, including re-created faces.
//! Use `done.changes.faces.kept(old)` to follow an old face through an
//! edit. The list can be empty or contain several pieces. Brand new
//! intersections need not correspond to any original edge.

use std::collections::{BTreeMap, BTreeSet};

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
mod shoulder;
mod slide;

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

/// Delete the selected faces and heal the opening. A complete corner
/// round with both its end patches is removed between the two rims.
/// Other selections use the ordinary local face deletion.
///
/// # Errors
///
/// Invalid picks, failed closure or a rim which cannot be restored
/// on both supports are refused. Cancellation and work limits apply.
pub fn delete_faces(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    validate(body, faces, cx)?;
    evaluate(cx, |cx| crate::blends::heal(body, faces, cx))
}

/// Replace supports together. A hinge edit supplies the new plane through
/// the fixed hinge and the moved edge. Its old finite boundary is not a
/// limit on the extension of the adjacent faces. A cylinder supplied
/// with its plane in a closed chain of rounds sets the new radius.
/// The rebuilt round must lie on that cylinder. On an open round the
/// supplied cylinder must remain tangent to both planar supports,
/// including a stationary wall outside the selection.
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
    evaluate(cx, |cx| {
        let mut budget = cx.budget();
        if let Request::Supports(with) = request
            && let Some(out) = cx.metered(&mut budget, |cx| replace_chain(body, with, cx))?
        {
            return Ok(out);
        }
        if let Some(done) = cx.metered(&mut budget, |cx| {
            slide::slide(body, faces, request, &[], cx)
        })? {
            return Ok(done);
        }
        let step = |b: &Brep, cx: &mut Cx<'_>| bare(b, faces, request, cx);

        let turn = cx.metered(&mut budget, |cx| {
            crate::blends::prepare_turn(body, faces, &[], cx)
        })?;
        cx.metered(&mut budget, |cx| match turn {
            Some(turn) => turn.once(body, cx, step),
            None => step(body, cx),
        })
    })
}

/// A loop of rails stays closed even after a change of radius splits
/// it into several equal-radius chains. Record open contacts as well:
/// a round on either kind of boundary can be explicitly constrained.
fn rail_candidates(body: &Brep, with: &[(FaceId, Surface)]) -> BTreeMap<FaceId, bool> {
    let mut rounds = BTreeMap::new();
    if !with.iter().any(|(_, s)| matches!(s, Surface::Cylinder(_))) {
        return rounds;
    }
    for (id, new) in with {
        let Some(face) = body.face(*id) else { continue };
        if !matches!(
            (face.surface(), new),
            (Surface::Plane(_), Surface::Plane(_))
        ) {
            continue;
        }
        for ring in face.loops() {
            let mut peers = BTreeSet::new();
            let mut closed = true;
            for u in ring.uses() {
                let edge = u.edge();
                if let Some(other) = edge.fins().find(|f| f.face != *id)
                    && let Some(wall) = body.face(other.face)
                    && crate::blends::rules(wall.surface(), edge.shape())
                {
                    peers.insert(other.face);
                } else {
                    closed = false;
                }
            }
            closed &= peers.len() > 1;
            for peer in peers {
                if matches!(
                    body.face(peer).map(scx_brep::Face::surface),
                    Some(Surface::Cylinder(_))
                ) {
                    *rounds.entry(peer).or_default() |= closed;
                }
            }
        }
    }
    rounds
}

/// A retrim can leave a perfectly valid solid with a sharp cut in
/// place of a rail. A tangent plane must be parallel to the cylinder
/// axis and one radius away, even on the unpicked side of the round.
fn keeps_rails(
    body: &Brep,
    cylinder: &scx_surface::Cylinder,
    supports: &BTreeSet<FaceId>,
    targets: &BTreeMap<FaceId, &Surface>,
) -> bool {
    supports.iter().all(|id| {
        let surface = targets
            .get(id)
            .copied()
            .or_else(|| body.face(*id).map(scx_brep::Face::surface));
        let Some(Surface::Plane(p)) = surface else {
            return true;
        };
        let axis = cylinder.frame();
        let n = p.frame().z().as_vec();
        let d = (axis.origin() - p.frame().origin()).dot(n).abs();
        axis.z().as_vec().dot(n).abs() <= scx_local::TANGENT_ANGLE
            && (d - cylinder.radius().mm()).abs() <= body.resolution().zone().mm()
    })
}

/// A named cylinder on a closed chain cannot stay behind when its
/// neighbours come off. Rebuild the chain on the new supports, then
/// check the whole cylinder: a radius alone does not fix its axis.
fn replace_chain(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let rails = rail_candidates(body, with);
    if rails.is_empty() {
        return Ok(None);
    }
    let targets: BTreeMap<_, _> = with.iter().map(|(id, s)| (*id, s)).collect();
    let mut budget = cx.budget();
    let mut constrained = BTreeSet::new();
    let mut seen = BTreeSet::new();
    for &id in rails.keys() {
        if seen.contains(&id) || !matches!(targets.get(&id), Some(Surface::Cylinder(_))) {
            continue;
        }
        let scx_local::blend::Recognised::Found(chain) = cx
            .metered(&mut budget, |cx| scx_local::blend::identify(body, id, cx))
            .map_err(OffsetError::Local)?
        else {
            continue;
        };
        for (&round, supports) in chain.faces().iter().zip(chain.supports()) {
            let (Some(&closed), Some(Surface::Cylinder(c))) =
                (rails.get(&round), targets.get(&round))
            else {
                continue;
            };
            seen.insert(round);
            if closed {
                constrained.insert(round);
            } else if !keeps_rails(body, c, supports, &targets) {
                return Err(crate::blends::unsupported(round, crate::BlendWhy::Supports));
            }
        }
    }
    let Some(&first) = constrained.first() else {
        return Ok(None);
    };
    let remaining: Vec<_> = with
        .iter()
        .filter(|(id, _)| !constrained.contains(id))
        .cloned()
        .collect();
    let ids: Vec<_> = remaining.iter().map(|(id, _)| *id).collect();
    let invalid = |face| crate::blends::unsupported(face, crate::BlendWhy::Supports);
    let mut turn = cx
        .metered(&mut budget, |cx| {
            crate::blends::prepare_turn(body, &ids, &[], cx)
        })?
        .ok_or_else(|| invalid(first))?;
    let targets = || with.iter().filter(|(id, _)| constrained.contains(id));
    for (id, s) in targets() {
        if let Surface::Cylinder(c) = s {
            turn.set_radius(*id, c.radius())?;
        }
    }
    let out = cx.metered(&mut budget, |cx| {
        turn.once(body, cx, |b, cx| {
            bare(b, &ids, Request::Supports(&remaining), cx)
        })
    })?;
    for (id, s) in targets() {
        let kept = out.changes.faces.kept(*id);
        if kept.is_empty()
            || !kept.iter().all(|&f| {
                out.body.face(f).is_some_and(|face| {
                    face.bounding_box().is_some_and(|over| {
                        scx_surface::same_surface(face.surface(), s, &over, body.resolution())
                    })
                })
            })
        {
            return Err(invalid(*id));
        }
    }
    Ok(Some(out))
}

/// The budget covers exactly this call, including the final crossing
/// check. A prepared sample carries the heal's provenance and warnings
/// without charging its work again.
fn evaluate<K>(
    cx: &mut Cx<'_>,
    op: impl FnOnce(&mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let before = cx.scratch.charged();
    let mut made = op(cx)?;
    let report = &mut made.report;
    report.work = cx.scratch.charged().saturating_sub(before);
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
    chamfers: Vec<FaceId>,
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
        chamfers: chamfers.to_vec(),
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
        let step = |b: &Brep, cx: &mut Cx<'_>| bare(b, &self.faces, Request::Motion(by), cx);
        evaluate(cx, |cx| {
            let mut budget = cx.budget();
            if let Some(done) = cx.metered(&mut budget, |cx| {
                slide::slide(
                    self.body,
                    &self.faces,
                    Request::Motion(by),
                    &self.chamfers,
                    cx,
                )
            })? {
                return Ok(done);
            }
            match &self.turn {
                Some(turn) => turn.apply(self.body, cx, step),
                None => step(self.body, cx),
            }
        })
    }
}

/// A single replacement vector must reproduce the cylinder origins.
/// Use the same representative in either selection order.
fn translated_walls(body: &Brep, with: &[(FaceId, Surface)]) -> Option<Vec3> {
    let pair = |(id, s): &(FaceId, Surface)| {
        let Surface::Cylinder(old) = body.face(*id)?.surface() else {
            return None;
        };
        let Surface::Cylinder(new) = s else {
            return None;
        };
        (old.radius() == new.radius()
            && old.sense() == new.sense()
            && old.frame().z() == new.frame().z())
        .then_some((old.frame().origin(), new.frame().origin()))
    };
    if let [one] = with {
        let (a, b) = pair(one)?;
        return Some(b - a);
    }
    // A translated coordinate farther from zero can lose more of
    // the displacement to rounding. Take each component from the
    // finest destination, then require exact agreement throughout.
    let pairs = with
        .iter()
        .map(|item| pair(item).map(|(x, y)| (item.0, x, y)))
        .collect::<Option<Vec<_>>>()?;
    let component = |coord: fn(scx_num::vector3d::Point3) -> f64| {
        let &(_, a, b) = pairs.iter().min_by(|p, q| {
            coord(p.2)
                .abs()
                .total_cmp(&coord(q.2).abs())
                .then(p.0.cmp(&q.0))
        })?;
        let delta = coord(b) - coord(a);
        // A sum at a coarser spacing can land on a tie. Try the
        // immediate neighbours of this difference, always demanding
        // the exact given destination at every origin.
        [delta, delta.next_down(), delta.next_up()]
            .into_iter()
            .find(|&v| pairs.iter().all(|&(_, x, y)| coord(x) + v == coord(y)))
    };
    Some(Vec3::new(
        component(|p| p.x)?,
        component(|p| p.y)?,
        component(|p| p.z)?,
    ))
}

fn bare(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    // Choose from the input surfaces. Never retry a refused construction.
    let shift = match request {
        Request::Supports(with) => translated_walls(body, with),
        Request::Motion(Motion::Translate(v)) => Some(v),
        Request::Motion(_) => None,
    };
    if let [id] = faces
        && let Some(s) = body.face(*id).map(scx_brep::Face::surface)
    {
        let target = match request {
            Request::Supports([(_, new)]) => Some(new.clone()),
            Request::Motion(by) if matches!(s, Surface::Plane(_)) => {
                rigid(by).and_then(|m| s.transformed(&m).ok().map(|v| v.0))
            }
            _ => None,
        };
        if matches!(s, Surface::Plane(_))
            && let Some(made) = shoulder::move_end(body, *id, request, target.as_ref(), cx)?
        {
            return Ok(own(made));
        }
        if let Some(new @ Surface::Plane(_)) = target.as_ref()
            && let Some(made) = end::trim(body, *id, new, None, cx)?
        {
            return Ok(own(made));
        }
    }
    if let Request::Supports([a, b]) = request
        && matches!((&a.1, &b.1), (Surface::Plane(_), Surface::Plane(_)))
    {
        let (first, second) = if a.0 < b.0 { (a, b) } else { (b, a) };
        if let Some(made) = end::trim(body, first.0, &first.1, Some(second), cx)? {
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
    // Recompose after replacing tool origins. A bore can yield two
    // disjoint walls, and the split order follows their final boundaries.
    made.changes = scx_brep::Changes::default().then(
        crate::shell::one_operand(made.changes),
        &made.body,
        |o| o,
    );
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
