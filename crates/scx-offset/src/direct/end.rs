// Written for solidcorex. Apache-2.0.
//! A section across the rulings of a straight extrusion. Extend its
//! selected end beyond the entire requested section before cutting.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use crate::OffsetDefect;
use scx_brep::{FaceSide, Origin, Origins, PartError, op::Report};
use std::collections::BTreeSet;

fn plan(
    b: &Brep,
    id: FaceId,
    target: &Surface,
    other: Option<&(FaceId, Surface)>,
) -> Option<(scx_num::vector3d::Vec3, bool)> {
    let f = b.face(id)?;
    let (Surface::Plane(old), Surface::Plane(new)) = (f.surface(), target) else {
        return None;
    };
    let side = match (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let n = old.frame().z().as_vec() * side;
    let m = new.frame().z().as_vec() * side;
    if b.lumps().count() != 1 {
        return None;
    }
    let adjacent = |g: scx_brep::Face<'_>| {
        g.uses()
            .flat_map(|u| u.edge().fins())
            .filter(|u| u.face != g.id())
            .map(|u| u.face)
            .collect::<BTreeSet<_>>()
    };
    let walls = adjacent(f);
    // The moving lid may have been tilted in an earlier edit. Read
    // the extrusion direction from the fixed end and certify every
    // ruling. No intermediate shelf or other shell may be swallowed.
    let base = b
        .faces()
        .find(|g| g.id() != id && !walls.contains(&g.id()))?;
    if adjacent(base) != walls || walls.len() + 2 != b.faces().len() {
        return None;
    }
    let Surface::Plane(bottom) = base.surface() else {
        return None;
    };
    let dir = bottom.frame().z().as_vec()
        * if base.shell(FaceSide::Front).region().is_solid() {
            1.
        } else {
            -1.
        };
    let lower = if let Some((other_id, Surface::Plane(lower))) = other {
        if *other_id != base.id()
            || n.cross(dir).length() > 64. * f64::EPSILON
            || lower.frame().z().as_vec().dot(bottom.frame().z().as_vec()) <= f64::EPSILON.sqrt()
        {
            return None;
        }
        lower
    } else {
        bottom
    };
    let axis = lower.frame().z().as_vec();
    let (before, cos) = (n.dot(dir), m.dot(dir));
    if before <= f64::EPSILON.sqrt() || cos <= f64::EPSILON.sqrt() {
        return None;
    }
    let eps = 64. * f64::EPSILON;
    for id in walls {
        match b.face(id)?.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().dot(dir).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(dir).length() <= eps => {}
            _ => return None,
        }
    }
    let p = old.frame().origin();
    let mut h = 0_f64;
    // Projection to the old plane followed by the signed distance
    // along a ruling is affine. Its maximum over the box is at a corner.
    let mut lift = 0_f64;
    let mut minimum = f64::INFINITY;
    for x in b.bounding_box()?.corners() {
        let y = x - dir * ((x - p).dot(n) / before);
        let height = (x - bottom.frame().origin()).dot(dir);
        h = h.max(height);
        let low = (lower.frame().origin() - x).dot(axis) / axis.dot(dir);
        minimum = minimum.min((new.frame().origin() - x).dot(m) / cos - low);
        lift = lift.max((lower.frame().origin() - y).dot(axis) / axis.dot(dir));
        lift = lift.max((new.frame().origin() - y).dot(m) / cos);
    }
    // The target height above the fixed end is affine along the
    // projected stock box. Ordinary edits clear of the base stay local.
    if minimum > b.resolution().zone().mm() || m.cross(axis).length() <= eps {
        return None;
    }
    let step = lift + h;
    if !step.is_finite() || step * eps > b.resolution().zone().mm() {
        return None;
    }
    Some((dir * step, side > 0.))
}

pub(super) fn trim(
    b: &Brep,
    id: FaceId,
    target: &Surface,
    other: Option<&(FaceId, Surface)>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((lift, behind)) = plan(b, id, target, other) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    if other.is_none() {
        let before = budget.used();
        let clipped =
            scx_local::clip_end(b, id, target, cx, &mut budget).map_err(OffsetError::Local)?;
        cx.scratch.note_charged(budget.used() - before);
        if let Some(done) = clipped {
            cx.metered(&mut budget, |cx| crate::join::gate(&done.body, cx))?;
            return Ok(Some(done));
        }
    }
    let raised = super::stage(
        cx,
        &mut budget,
        |cx| {
            if let Some(other) = other {
                let raised = b
                    .face(id)
                    .ok_or_else(|| super::topology(&[id]))?
                    .surface()
                    .transformed(&scx_num::math::Affine::translation(lift))
                    .map_err(|_| super::topology(&[id]))?
                    .0;
                scx_local::replace_faces(b, &[(id, raised), other.clone()], cx)
                    .map(Done::kind)
                    .map_err(OffsetError::Local)
            } else {
                scx_local::move_faces(b, &[id], Motion::Translate(lift), cx)
                    .map_err(OffsetError::Local)
            }
        },
        |d| Some(&d.report),
    )?;
    let cut = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_boolean::split(&raised.body, &scx_boolean::Tool::Surface(target), cx)
                .map_err(OffsetError::Boolean)
        },
        |s| Some(&s.done.report),
    )?;
    let keep = if behind { &cut.back } else { &cut.front };
    if keep.is_empty() {
        return Err(OffsetError::NoSolid);
    }
    let (part, changes) = cut.done.body.part(keep, cx.doc).map_err(|e| match e {
        PartError::TableFull(t) => OffsetError::Defect(OffsetDefect::Table(t)),
        PartError::Unfinished(u) => OffsetError::Defect(OffsetDefect::Finish(u.cause)),
        _ => OffsetError::NoSolid,
    })?;
    let mut made = raised
        .then(cut.done.kind())
        .then(Done::new(part, changes, Report::empty(0)));
    // A cut creates its own plane. It replaces the picked support
    // even when one top loop separates into several islands.
    let mut found = false;
    let bounds = made.body.bounding_box().ok_or(OffsetError::NoSolid)?;
    for (g, src) in &mut made.changes.faces.created {
        if src
            .as_slice()
            .iter()
            .any(|o| matches!(o, Origin::Operand(..)))
            && made.body.face(*g).is_some_and(|x| {
                scx_surface::same_surface(x.surface(), target, &bounds, cx.doc.resolution())
            })
        {
            *src = Origins::new(vec![Origin::Face(id)]);
            found = true;
        }
    }
    if !found || made.body.face(id).is_some() {
        return Err(super::topology(&[id]));
    }
    cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
    Ok(Some(made))
}
