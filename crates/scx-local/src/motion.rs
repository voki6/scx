// Written for solidcorex. Apache-2.0.
//! Faces moved by a rigid motion or an offset (research 78 LO4, R12): [`move_faces`] computes
//! each face's moved surface and gives them to [`replace_faces`](crate::replace_faces),
//! which closes the body around them.
//!
//! - **[`Motion::Translate`], [`Motion::Rotate`] and [`Motion::TurnThenShift`]** map each
//!   face's surface by the rigid map ([`Surface::transformed`]): an exact image of a plane, cylinder, cone, sphere or torus.
//! - **[`Motion::Offset`]** is `scx_surface`'s closed-form offset (research 80 `OF2a`) along the
//!   face's outward normal, the side the material is not on: a positive distance grows the
//!   solid at that face, a negative one cuts into it. A sheet's face has no outward side
//!   ([`MoveRefusal::NoMaterialSide`]). An offset that collapses its surface (a radius to
//!   zero) is [`MoveRefusal::OffsetCollapses`], carrying the distance at which it collapses.
//!   A NURBS face's offset is PK2's certified `Definition::Offset` (`LO4n`), made over the
//!   face's uv box grown by a quarter each side; the net of its fit,
//!   proved within the document's approximation tolerance of the exact offset, is the face's
//!   new surface (the sections are traced against it, as for any NURBS face). An offset past a
//!   radius of curvature is [`MoveRefusal::OffsetFolds`]; a fit or fold check that did not
//!   finish is [`MoveUnsupported::OffsetFit`] or [`MoveUnsupported::OffsetUnproven`]. A
//!   procedural revolution's is the revolution of its offset meridian (row PF2964), any other
//!   procedural face's PK2's definition as for a NURBS face.
//!
//! **No reblend (ruling F).** A face a move would tear from a face it is tangent to is a
//! blend's: its fillet would have to be rebuilt. Each edge with exactly one face moved is
//! [`MoveRefusal::TouchesBlend`] when a face across it is read as a round by its stored
//! definition (`BL19`'s first route: a procedural face on `Definition::Blend`, its net
//! certified, the edge one of its rails to a support; no proof runs), naming that face; or when
//! a curved analytic face is on one side and the two faces' normals are within
//! [`TANGENT_ANGLE`] all along it (proved by `scx_bodyq::tangent_all_along`; an undecided edge
//! counts as tangent), naming the curved faces. A NURBS face with no definition is not read as
//! a round (as `identify` does not read it). Moving a blend with its tangent
//! neighbours together keeps its tangency (a rigid motion of both, or an offset of both) and
//! is not refused. The remedy is to remove the fillets first (`LO6`) or to move with reblend
//! (research 80's entry in `scx-offset`, translate and rotate), which composes remove, move and
//! reblend; this crate does neither.
//!
//! **A plane moved rigidly beside a cylinder round (PF1430, amends ruling F).** The pin's
//! `transform_face` runs its local operation on the face alone, with no reblend: the round's
//! cylinder stays, and the moved plane meets it again or steps away from it. So a translation
//! or rotation of a plane face across a ruling of an analytic cylinder it was tangent to is
//! decided up front ([`beside_round`]) from the moved plane and the cylinder, both parallel to
//! the ruling:
//! - the plane cuts the cylinder (the axis nearer it than the radius, on the material's side):
//!   the edge is a section, met as any other (the top lowered into its round);
//! - the plane is parallel to where it was and clear of the cylinder on the side it was on: a
//!   step wall closes the gap (the replacement's [`step`](crate::replace) across the edge, as
//!   the pin's local operation steps it: the top lifted beside its round);
//! - the plane is clear of the cylinder but turned: [`MoveRefusal::LooseTangentEdge`], with the
//!   gap, the pin's `LooseTangentEdge` (nothing closes the gap).
//!
//! Anything else (an offset, a moved face that is not a plane, a round that is not an analytic
//! cylinder or is a stored blend, a plane that turns off the ruling's direction, one tangent to
//! the cylinder again) stays [`MoveRefusal::TouchesBlend`].
//!
//! **Rigid carry (LO3s).** A translation or rotation is passed on with the moved faces: an
//! edge between two of them, and a vertex all of whose faces move, is carried by the map
//! instead of met again. So a blend moved with its tangent sides keeps its tangent edges
//! without a tangent meet, and every face moved is `Draft::transform`'s body to the bit with
//! no intersection. An offset has no map and is met as before.
//!
//! **The offset's passes (PF3485).** An offset, or a translation of plane faces, first reads
//! the faces that close on the way and the planes that land ([`crate::passes`], the reading
//! `scx-offset` makes), so a move and an offset of the same planes by the same distance make
//! the same body: a face left under the resolution is gone with a warning and a record, not
//! refused.
//!
//! The cost is the tangency proofs of the edges between a moved and an unmoved face when one
//! of the two is curved (none for planes alone), plus the replacement's own work, which
//! carry lowers. When all the parallel ends of a straight extrusion turn
//! together, `ends` carries the body along its rulings for one unit
//! per vertex, edge and face.

mod cap;
mod ends;
pub use cap::clip_end;

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{OffsetError, Surface, same_surface};

use crate::blend::stored_supports;
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::passes::{PassError, Squeezed};
use crate::replace::{Carry, ReplaceRefusal, absent, is_analytic, replace_carrying};

/// The most the normals of two faces across an edge may differ, radians, for the edge to be
/// taken as a tangent joint of a blend.
pub const TANGENT_ANGLE: f64 = 1.0e-8;

/// The result kind of [`move_faces`]: its report has nothing besides its work.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Moved {}

/// How faces move.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Motion {
    /// Every named face moves by this vector.
    Translate(Vec3),
    /// Every named face turns by `angle` radians, right-handed about the line through `point`
    /// along `axis`.
    Rotate {
        /// A point of the axis.
        point: Point3,
        /// The axis's direction.
        axis: UnitVec3,
        /// The turn, radians.
        angle: f64,
    },
    /// Every named face turns as [`Motion::Rotate`] does, then moves by `shift`: the pin's
    /// `FaceMotion` (`transform_face`'s rotation about the axis, then its translation), one
    /// rigid map.
    TurnThenShift {
        /// A point of the axis.
        point: Point3,
        /// The axis's direction.
        axis: UnitVec3,
        /// The turn, radians.
        angle: f64,
        /// The move after the turn.
        shift: Vec3,
    },
    /// Every named face moves along its outward normal by this distance: positive grows the
    /// solid there.
    Offset(Length),
}

/// Why a move is refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MoveRefusal {
    /// The motion has a number that is not finite (or a translation too large to represent).
    NotFinite,
    /// The face has solid on both sides or neither, so it has no outward normal to offset along.
    NoMaterialSide {
        /// The face.
        face: FaceId,
    },
    /// The offset would collapse the face's surface (a radius or tube to zero or less).
    OffsetCollapses {
        /// The face.
        face: FaceId,
        /// The signed distance at which it collapses along the surface's own normal; the face's
        /// outward distance is this times the face's side.
        at: f64,
    },
    /// The offset of a NURBS face folds over the face: the distance is past a radius of
    /// curvature, so the offset is not a surface (`LO4n`).
    OffsetFolds {
        /// The face.
        face: FaceId,
        /// The least radius of curvature found on the offset's side.
        radius: f64,
    },
    /// The offset's size or origin is past what a number holds.
    OffsetOverflow {
        /// The face.
        face: FaceId,
    },
    /// The move would tear a face from a curved face it is tangent to: a blend. Remove the
    /// fillets first (`LO6`), or move with reblend (research 80's entry in `scx-offset`).
    TouchesBlend {
        /// The curved faces of the tangent edges the move would break, in id order.
        faces: Vec<FaceId>,
    },
    /// A plane moved rigidly off a cylinder round it was tangent to, turned so that no step
    /// closes the gap (module docs; the pin's `LooseTangentEdge`).
    LooseTangentEdge {
        /// The tangent edge.
        edge: EdgeId,
        /// The farther of the edge's ends from the moved plane, mm.
        gap: f64,
    },
}

/// What a move does not do yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MoveUnsupported {
    /// Not enough work remains to carry all records of a straight extrusion.
    CarryExhausted,
    /// A tilted section ran out of work.
    ClipBudget {
        /// The moving end.
        face: FaceId,
    },
    /// A NURBS or procedural face with no bounded box to offset over.
    NurbsOffset {
        /// The face.
        face: FaceId,
    },
    /// A NURBS face's offset could not be fitted: the base has no normal at a corner of the
    /// box, the fit or the fold check met its limits, or the budget ran out (`LO4n`).
    OffsetFit {
        /// The face.
        face: FaceId,
    },
    /// A NURBS face's offset was made but not proved within the document's tolerance: its fit
    /// ended past the aim or its fold check left a piece undecided (`LO4n`).
    OffsetUnproven {
        /// The face.
        face: FaceId,
    },
    /// The offset would make a spindle torus.
    SpindleOffset {
        /// The face.
        face: FaceId,
    },
    /// The budget ran out before a tangent edge was decided.
    TangencyUndecided {
        /// The edge.
        edge: EdgeId,
    },
}

/// `body` with each of `faces` moved by `by` and the body closed around them (module docs). A
/// motion that leaves every surface as it was returns the body as it was.
///
/// The work in the report is [`replace_faces`](crate::replace_faces)'.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`],
/// [`ReplaceRefusal::Repeated`] and [`LocalRefusal::Move`] ([`MoveRefusal`]);
/// [`LocalCause::Move`](crate::LocalCause::Move) ([`MoveUnsupported`]); every error of
/// [`replace_faces`](crate::replace_faces); [`LocalError::Stopped`].
pub fn move_faces(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    let mut moved: BTreeSet<FaceId> = BTreeSet::new();
    for &f in faces {
        body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        if !moved.insert(f) {
            return Err(ReplaceRefusal::Repeated { face: f }.into());
        }
    }
    let map = match by {
        Motion::Translate(d) => {
            if !d.is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            Some(Affine::translation(d))
        }
        Motion::Rotate { point, axis, angle } => Some(
            Affine::rotation(point, axis.as_vec(), angle)
                .map_err(|_| LocalError::from(MoveRefusal::NotFinite))?,
        ),
        Motion::TurnThenShift {
            point,
            axis,
            angle,
            shift,
        } => {
            if !shift.is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            let turn = Affine::rotation(point, axis.as_vec(), angle)
                .map_err(|_| LocalError::from(MoveRefusal::NotFinite))?;
            let map = Affine::translation(shift) * turn;
            if !map.is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            Some(map)
        }
        Motion::Offset(d) => {
            if !d.mm().is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            None
        }
    };
    // The faces that close on the way and the planes that land are read first, as the offset
    // reads them (row PF3485, [`crate::passes`]): a move and an offset of the same planes by
    // the same distance make the same body. Chosen from the motion and the faces, up front.
    if let Some(asks) = level_asks(body, faces, by)? {
        match crate::passes::squeezed::<Moved>(body, &asks, cx).map_err(pass_error)? {
            Some(Squeezed::Landed(done)) => return Ok(done),
            Some(Squeezed::Closed(pre)) => {
                // The planes that landed are gone; the rest move on, on the body the passes
                // leave.
                let rest: Vec<FaceId> = faces
                    .iter()
                    .copied()
                    .filter(|&f| pre.body.face(f).is_some())
                    .collect();
                if rest.is_empty() {
                    return Ok(pre);
                }
                let done = moved_as_given(&pre.body, &rest, by, map, cx)?;
                return Ok(pre.then(done));
            }
            None => {}
        }
    }
    moved_as_given(body, faces, by, map, cx)
}

/// The asks the passes read for a move ([`crate::passes::squeezed`]): an offset moves every
/// face by its distance along its outward normal, as `scx-offset` asks; a translation moves
/// a plane face onto its plane offset by the translation's part along its outward normal,
/// the same plane, so a translation of plane faces is read as that offset. `None` for a
/// rotation, or a translation of a face that is no plane or has no material side: those are
/// met as given.
fn level_asks(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
) -> Result<Option<Vec<(FaceId, Length)>>, LocalError> {
    match by {
        Motion::Offset(d) => Ok(Some(faces.iter().map(|&f| (f, d)).collect())),
        Motion::Translate(t) => {
            let mut asks = Vec::with_capacity(faces.len());
            for &f in faces {
                let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
                let Surface::Plane(p) = face.surface() else {
                    return Ok(None);
                };
                let Some(out) = out_side(body, f)? else {
                    return Ok(None);
                };
                asks.push((f, Length::from_mm(out * p.frame().z().as_vec().dot(t))));
            }
            Ok(Some(asks))
        }
        Motion::Rotate { .. } | Motion::TurnThenShift { .. } => Ok(None),
    }
}

/// A pass's error as a move's: a gap that does not close is
/// [`ReplaceRefusal::GapDoesNotClose`] naming the faces, as the replacement names the faces
/// whose gap it cannot close; a record that did not finish the body
/// [`LocalDefect::Finish`]; the deletion's own error as it is.
fn pass_error(e: PassError) -> LocalError {
    match e {
        PassError::DoesNotClose { faces } => ReplaceRefusal::GapDoesNotClose { faces }.into(),
        PassError::Finish(cause) => LocalDefect::Finish(cause).into(),
        PassError::Local(e) => e,
        PassError::Stopped => LocalError::Stopped,
    }
}

/// [`move_faces`] on `faces` as given, after the passes: each face's moved surface given to
/// the replacement, `map` the rigid motion's, `None` for an offset.
fn moved_as_given(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    map: Option<Affine>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let moved: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut budget = cx.budget();
    let mut with: Vec<(FaceId, Surface)> = Vec::with_capacity(faces.len());
    for &f in faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let surface = match (&map, by) {
            (Some(a), _) => face.surface().transformed(a)?.0,
            (None, Motion::Offset(d)) => {
                let out = out_side(body, f)?.ok_or(MoveRefusal::NoMaterialSide { face: f })?;
                if !is_analytic(face.surface()) {
                    let aim = cx.doc.resolution().approx().mm();
                    let by = Length::from_mm(out * d.mm());
                    // A procedural revolution (a revolved Bezier, conic or spline profile) is
                    // offset as the revolution of its offset meridian, as `scx-offset` takes it
                    // (the pin's face is a NURBS net its offset reads as a revolution,
                    // `derive_revolution`); every other procedural and NURBS face by PK2's
                    // definition over its box (row PF2964).
                    let s = if face.surface().offsets_as_revolution() {
                        revolved_offset(face.surface(), f, by, aim, &mut budget, cx.stop)?
                    } else {
                        nurbs_offset(face.surface(), f, by, aim, &mut budget, cx.stop)?
                    };
                    with.push((f, s));
                    continue;
                }
                let over = unit_box().ok_or_else(|| LocalError::from(LocalDefect::NoBox))?;
                face.surface()
                    .offset(
                        Length::from_mm(out * d.mm()),
                        over,
                        0.0,
                        &mut budget,
                        cx.stop,
                    )
                    .map_err(|e| offset_cause(e, f))?
                    .0
            }
            (None, _) => return Err(MoveRefusal::NotFinite.into()),
        };
        with.push((f, surface));
    }
    // A face moved onto its own surface (equal, or by a rigid motion the same surface, its
    // frame slid or turned in it) is no change; only the others can tear a blend. A motion
    // that changes no face's surface leaves the body as it was (the pin's `transform_face` on
    // an invariant support).
    let over = body.bounding_box();
    let changed: BTreeSet<FaceId> = with
        .iter()
        .filter(|(f, s)| {
            body.face(*f).is_some_and(|face| {
                face.surface() != s
                    && !(map.is_some()
                        && over.is_some_and(|o| {
                            same_surface(face.surface(), s, &o, cx.doc.resolution())
                        }))
            })
        })
        .map(|(f, _)| *f)
        .collect();
    if changed.is_empty() {
        return Ok(Done::new(
            body.clone(),
            scx_brep::Changes::default(),
            Report::empty(budget.used()),
        ));
    }
    let rigid = map.is_some();
    let torn = touches_blend(body, &changed, (&with, rigid), &mut budget, cx)?;
    if !torn.is_empty() {
        return Err(MoveRefusal::TouchesBlend { faces: torn }.into());
    }
    // perf: a turn of all parallel ends can carry each shared wall once.
    if with.len() >= 2 && changed.len() == with.len() && matches!(by, Motion::Rotate { .. }) {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        let plan = ends::plan(body, &with, cx);
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        if let Some(plan) = plan {
            return plan.apply(body, cx, &mut budget);
        }
    }
    // A rigid motion carries the edges and vertices between the faces it moves (LO3s).
    let carry = map.map(|map| Carry { map, faces: moved });
    let done = replace_carrying(body, &with, carry, cx)?;
    // The replacement already read this body's records in Done::new.
    // A clean report has exactly the work the move returns. For any
    // other report rebuild the move's own warnings as before.
    if done.report.is_clean() {
        return Ok(done.kind());
    }
    Ok(Done::new(
        done.body,
        done.changes,
        Report::empty(done.report.work),
    ))
}

/// The share of a NURBS face's uv width its offset is made past each side of the face: the
/// reach of the neighbours' sections past the face's edges.
const MARGIN: f64 = 0.25;

/// A NURBS face's offset by `d` along its surface's own normal (`LO4n`): PK2's
/// `Definition::Offset` over the surface's uv box grown by [`MARGIN`] each side, and the net of that definition as the
/// face's surface once proved within `aim` of the definition.
fn nurbs_offset(
    s: &Surface,
    face: FaceId,
    d: Length,
    aim: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Surface, LocalError> {
    use scx_surface::{Definition, OffsetProof};
    let (base, over) = continued(s, face)?;
    let (made, _) = base
        .offset(d, over, aim, budget, stop)
        .map_err(|e| nurbs_offset_cause(e, face))?;
    let Surface::Procedural(p) = &made else {
        return Ok(made);
    };
    let Definition::Offset(o) = p.definition() else {
        return Err(MoveUnsupported::OffsetFit { face }.into());
    };
    match o.proof() {
        OffsetProof::Certified if o.bound() <= aim => {}
        _ => return Err(MoveUnsupported::OffsetUnproven { face }.into()),
    }
    Ok(Surface::Nurbs(std::sync::Arc::clone(o.shared_net())))
}

/// A procedural revolution's offset by `d` along its own normal: the revolution of its offset
/// meridian over the whole surface, fitted and proved within `aim` ([`Surface::offset`]'s
/// revolution route, the one `scx-offset` takes; row PF2964), after the revolution is
/// continued along its generator as a NURBS face is ([`continued`]): an offset toward the
/// axis moves the meridian's ends off the end faces, and the continued meridian still meets
/// them.
fn revolved_offset(
    s: &Surface,
    face: FaceId,
    d: Length,
    aim: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Surface, LocalError> {
    use scx_surface::RevolvedError;
    // The route reads the whole (continued) surface; the box is not read.
    let (base, over) = continued(s, face)?;
    match base.offset(d, over, aim, budget, stop) {
        // The replacement traces NURBS faces, not procedural ones: the revolution's net (its
        // exact rational image, its control data rounded once, within `bound` of it), as the
        // pin's face is that net, where the bound is within `aim`.
        Ok((Surface::Procedural(p), _)) if p.bound() <= aim => {
            Ok(Surface::Nurbs(std::sync::Arc::clone(p.shared_net())))
        }
        Err(OffsetError::Revolved(
            RevolvedError::Fold { radius, .. } | RevolvedError::Collapses { radius },
        )) => Err(MoveRefusal::OffsetFolds { face, radius }.into()),
        Err(OffsetError::Revolved(RevolvedError::Stopped)) => Err(LocalError::Stopped),
        Ok((Surface::Procedural(_), _))
        | Err(OffsetError::Revolved(
            RevolvedError::Undecided { .. }
            | RevolvedError::NotWithin { .. }
            | RevolvedError::Exhausted,
        )) => Err(MoveUnsupported::OffsetUnproven { face }.into()),
        Ok((made, _)) => Ok(made),
        Err(e) => Err(nurbs_offset_cause(e, face)),
    }
}

/// `s` continued by [`MARGIN`] of its uv width past each side that is not periodic (LO1,
/// where it continues), and the box it is continued over; `s` and its own box where the
/// continuation is refused. The offset is then made over that box: the traced sections of
/// the new surface and its neighbours lie inside one smooth piece, not along the knot lines
/// a later continuation would put on the old edges, and an offset that moves the surface's
/// edges inward still reaches its neighbours.
fn continued(s: &Surface, face: FaceId) -> Result<(Surface, Extent2d), LocalError> {
    use scx_num::domain::ParamDomain;
    use scx_surface::extend;
    let dom = s.domain();
    // A net closed in a direction runs over one period of it, from its cut.
    let whole = |d: ParamDomain| match d {
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        _ => None,
    };
    let (Some(u), Some(v)) = (whole(dom.u), whole(dom.v)) else {
        return Err(MoveUnsupported::NurbsOffset { face }.into());
    };
    let margin = |d: ParamDomain, e: Extent1d| match d {
        ParamDomain::Periodic { .. } => 0.0,
        _ => MARGIN * e.length(),
    };
    let (w, h) = (margin(dom.u, u), margin(dom.v, v));
    let to = Extent2d::from_bounds(u.min() - w, v.min() - h, u.max() + w, v.max() + h);
    let (base, over) = match to.and_then(|to| extend(s, to).ok().map(|x| (x.surface, to))) {
        Some(x) => x,
        None => (s.clone(), Extent2d::from_intervals(u, v)),
    };
    Ok((base, over))
}

fn nurbs_offset_cause(e: OffsetError, face: FaceId) -> LocalError {
    use scx_num::error::ErrorKind;
    match e {
        OffsetError::NotFinite { .. } => MoveRefusal::NotFinite.into(),
        OffsetError::Overflow => MoveRefusal::OffsetOverflow { face }.into(),
        OffsetError::Definition(scx_surface::ProceduralError::SelfIntersecting {
            radius, ..
        }) => MoveRefusal::OffsetFolds { face, radius }.into(),
        OffsetError::Definition(c) if c.kind() == ErrorKind::Cancelled => LocalError::Stopped,
        _ => MoveUnsupported::OffsetFit { face }.into(),
    }
}

/// A box of uv the analytic offsets do not read.
fn unit_box() -> Option<Extent2d> {
    Some(Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0)?,
        Extent1d::new(0.0, 1.0)?,
    ))
}

fn offset_cause(e: OffsetError, face: FaceId) -> LocalError {
    match e {
        OffsetError::NotFinite { .. } => MoveRefusal::NotFinite.into(),
        OffsetError::Collapses { at, .. } => MoveRefusal::OffsetCollapses { face, at }.into(),
        OffsetError::Spindle { .. } => MoveUnsupported::SpindleOffset { face }.into(),
        OffsetError::Overflow => MoveRefusal::OffsetOverflow { face }.into(),
        e => LocalDefect::Offset(e).into(),
    }
}

/// The blends torn by moving `moved`: across each edge between a face of `moved` and a face
/// outside it, a round read by its stored definition whose support is the face across, and
/// the curved analytic faces of the edges proved tangent.
fn touches_blend(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    (with, rigid): (&[(FaceId, Surface)], bool),
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let tol = cx.doc.resolution().zone().mm();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in moved {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    let mut torn: BTreeSet<FaceId> = BTreeSet::new();
    for e in edges {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [a, b] = fins[..] else { continue };
        if moved.contains(&a) == moved.contains(&b) {
            continue;
        }
        let (Some(sa), Some(sb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        // A round by its stored definition (BL19's first route): the edge is a rail when the
        // face across is one of its supports. No proof runs.
        let rail = |x: FaceId, y: FaceId| stored_supports(body, x).is_some_and(|s| s.contains(&y));
        let (ra, rb) = (rail(a, b), rail(b, a));
        if ra || rb {
            torn.extend([(a, ra), (b, rb)].into_iter().filter(|x| x.1).map(|x| x.0));
            continue;
        }
        let curved = |s: &Surface| is_analytic(s) && !matches!(s, Surface::Plane(_));
        let (ca, cb) = (curved(sa.surface()), curved(sb.surface()));
        if !(ca || cb) || !is_analytic(sa.surface()) || !is_analytic(sb.surface()) {
            continue;
        }
        match tangent_all_along(body, e, TANGENT_ANGLE, budget, cx.stop) {
            Ok(Tangency::NotTangent { .. }) => {}
            Ok(_) => {
                // A plane moved rigidly beside a cylinder round: decided up front (PF1430).
                let (m, r) = if moved.contains(&a) { (a, b) } else { (b, a) };
                let new = with.iter().find(|x| x.0 == m).map(|x| &x.1);
                let at = edge_ends(&edge);
                let met = match (rigid, new, at) {
                    (true, Some(new), Some(at)) => {
                        body.face(m).zip(body.face(r)).and_then(|(fm, fr)| {
                            beside_round(fm.surface(), new, fr.surface(), at, tol)
                        })
                    }
                    _ => None,
                };
                match met {
                    Some(Beside::Section | Beside::Step) => {}
                    Some(Beside::Loose { gap }) => {
                        return Err(MoveRefusal::LooseTangentEdge { edge: e, gap }.into());
                    }
                    None => {
                        torn.extend([(a, ca), (b, cb)].into_iter().filter(|x| x.1).map(|x| x.0));
                    }
                }
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { .. }) => {
                return Err(MoveUnsupported::TangencyUndecided { edge: e }.into());
            }
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        }
    }
    Ok(torn.into_iter().collect())
}

/// The ends of a straight edge's curve, or `None` for another edge.
fn edge_ends(edge: &scx_brep::Edge<'_>) -> Option<[Point3; 2]> {
    match &edge.geometry().shape {
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Line(l),
            interval,
        } => Some([l.point(interval.min()), l.point(interval.max())]),
        _ => None,
    }
}

/// How a plane moved rigidly beside a cylinder round meets it again ([`beside_round`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Beside {
    /// The moved plane cuts the cylinder: the edge is a section.
    Section,
    /// The moved plane is parallel to the old one and clear of the cylinder on the old side:
    /// a step wall closes the gap.
    Step,
    /// The moved plane is clear of the cylinder but turned: nothing closes the gap.
    Loose {
        /// The farther of the edge's ends from the moved plane, mm.
        gap: f64,
    },
}

/// How the plane `old`, moved rigidly to `new`, meets again the cylinder `round` it was
/// tangent to along the straight edge `at` (module docs, PF1430). `None` where this is not that
/// case: a surface that is not a plane or not a cylinder, an edge off the cylinder's ruling's
/// direction, a moved plane not parallel to the axis or past it to the other side, or one
/// tangent to the cylinder again (within `tol`, the document's zone).
pub(crate) fn beside_round(
    old: &Surface,
    new: &Surface,
    round: &Surface,
    at: [Point3; 2],
    tol: f64,
) -> Option<Beside> {
    let (Surface::Plane(op), Surface::Plane(np), Surface::Cylinder(c)) = (old, new, round) else {
        return None;
    };
    let z = *c.frame().z();
    let run = at[1] - at[0];
    let len = run.length();
    if len <= tol || z.cross(run).length() > tol {
        return None;
    }
    let (n0, p0) = (*op.frame().z(), op.frame().origin());
    let (n, p) = (*np.frame().z(), np.frame().origin());
    // Parallel to the axis over the edge's length.
    if n.dot(z).abs() * len > tol {
        return None;
    }
    let o = c.frame().origin();
    let r = c.radius().mm();
    let (side0, side) = ((o - p0).dot(n0), (o - p).dot(n));
    if side0 * side <= 0.0 {
        return None;
    }
    let d = side.abs();
    if d < r - tol {
        return Some(Beside::Section);
    }
    if d <= r + tol {
        return None;
    }
    let off = |q: Point3| (q - p).dot(n).abs();
    let gap = off(at[0]).max(off(at[1]));
    // Parallel to where it was over the edge and the radius.
    if n.cross(n0).length() * len.max(r) <= tol {
        Some(Beside::Step)
    } else {
        Some(Beside::Loose { gap })
    }
}

impl scx_brep::Located for MoveRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoMaterialSide { face }
            | Self::OffsetCollapses { face, .. }
            | Self::OffsetFolds { face, .. }
            | Self::OffsetOverflow { face } => face.loci(),
            Self::TouchesBlend { faces } => faces.loci(),
            Self::LooseTangentEdge { edge, .. } => edge.loci(),
            Self::NotFinite => Vec::new(),
        }
    }
}

impl scx_brep::Located for MoveUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NurbsOffset { face }
            | Self::OffsetFit { face }
            | Self::OffsetUnproven { face }
            | Self::ClipBudget { face }
            | Self::SpindleOffset { face } => face.loci(),
            Self::CarryExhausted => Vec::new(),
            Self::TangencyUndecided { edge } => edge.loci(),
        }
    }
}
