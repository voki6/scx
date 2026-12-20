// Written for solidcorex. Apache-2.0.
//! Advance a planar support through a step. At contact the adjacent
//! treads become one face. Past it the *whole* joined area advances.
//! Between successive levels the side surfaces are invariant. Use
//! the current footprint only as far as the next change of section.
use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use crate::thin::outward_plane;
use scx_brep::{Face, Origin};
use scx_num::math::Affine;
use scx_num::{budget::Budget, units::Length};

fn neighbours(face: Face<'_>) -> BTreeSet<FaceId> {
    face.uses()
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .filter(|&id| id != face.id())
        .collect()
}

/// Positive distance to the next parallel end, on either side of the
/// material. A side can disappear as well as join another tread.
fn level(end: Face<'_>, b: &Brep, direction: f64) -> Option<(f64, bool)> {
    let (p, out) = outward_plane(end)?;
    let eps = 64. * f64::EPSILON;
    let mut next = f64::INFINITY;
    let mut tread = false;
    for w in neighbours(end) {
        let wall = b.face(w)?;
        match wall.surface() {
            Surface::Plane(t) if t.frame().z().as_vec().dot(out).abs() <= eps => {}
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(out).length() <= eps => {}
            _ => return None,
        }
        for g in neighbours(wall) {
            if g == end.id() {
                continue;
            }
            let Some((q, n)) = outward_plane(b.face(g)?) else {
                continue;
            };
            let z = (q - p).dot(out) * direction;
            if n.cross(out).length() <= eps && z > b.resolution().zone().mm() {
                next = next.min(z);
                if n.dot(out) > 0. {
                    tread = true;
                }
            }
        }
    }
    // On a fresh gesture a side may vanish before the next tread.
    Some((next, tread))
}

fn advance(
    b: &Brep,
    id: FaceId,
    distance: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let face = b.face(id).ok_or_else(invalid)?;
    let Surface::Plane(s) = face.surface() else {
        return Err(invalid());
    };
    let frame = s.frame();
    let (_, out) = outward_plane(face).ok_or_else(invalid)?;
    let rise = distance * frame.z().as_vec().dot(out);
    let span = scx_make::Span::new(Length::from_mm(rise.min(0.)), Length::from_mm(rise.max(0.)));
    let plane = face
        .surface()
        .transformed(&Affine::translation(out * distance))
        .map_err(|_| invalid())?
        .0;
    let pieces: Vec<_> = face
        .uses()
        .filter_map(|u| match u.edge().shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
            scx_brep::EdgeShape::Collapsed => None,
        })
        .collect();
    let before = budget.used();
    let regions = scx_planar::regions_in_frame(&pieces, frame, b.resolution(), budget, cx.stop)
        .map_err(|_| {
            if cx.stop.is_set() {
                OffsetError::Stopped
            } else if budget.remaining() == 0 {
                OffsetError::Exhausted
            } else {
                invalid()
            }
        })?;
    cx.scratch.note_charged(budget.used() - before);
    let [profile] = regions.as_slice() else {
        return Err(invalid());
    };
    let tool = cx
        .metered(budget, |cx| {
            scx_make::extrude_joined(&profile.region, &profile.joins, frame, span, cx)
        })
        .map_err(|e| super::feature::construction(&e))?;
    let op = if distance > 0. {
        scx_boolean::BooleanOp::Union
    } else {
        scx_boolean::BooleanOp::Subtract
    };
    let mut made: Done<Moved> = super::stage(
        cx,
        budget,
        |cx| crate::shell::solid_boolean(b, &tool.body, op, cx).map_err(OffsetError::Boolean),
        |d| Some(&d.report),
    )?
    .kind();
    if made.body.lumps().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    let bounds = b.bounding_box().ok_or_else(invalid)?;
    let same =
        |f: Face<'_>| scx_surface::same_surface(f.surface(), &plane, &bounds, b.resolution());
    let faces = &mut made.changes.faces;
    for (g, src) in &mut faces.created {
        if src.iter().any(|o| matches!(o, Origin::Operand(..)))
            && made.body.face(*g).is_some_and(same)
        {
            *src = scx_brep::Origins::new(vec![Origin::Face(id)]);
        }
    }
    for m in &mut faces.merged {
        if made.body.face(m.survivor).is_some_and(same)
            && m.taken.iter().any(|o| matches!(o, Origin::Operand(..)))
        {
            m.taken.retain(|o| !matches!(o, Origin::Operand(..)));
            faces.removed.retain(|&g| g != id);
            m.absorbed.push(id);
            m.absorbed.sort_unstable();
        }
    }
    if faces.kept(id).is_empty() || made.body.face(id).is_some() {
        return Err(invalid());
    }
    Ok(super::own(made))
}

/// A cap cut at an intermediate level has a new id. If the next
/// level absorbs it into an existing floor, composition forwards its
/// origins as material from the new face. Transfer the original caps
/// themselves when they travelled as a whole, so selection follows
/// the floor both at contact and on the next step.
fn join_steps(first: Done<Moved>, cap: FaceId, step: Done<Moved>) -> Done<Moved> {
    let before = &first.changes.faces;
    let transfer = step
        .changes
        .faces
        .merged
        .iter()
        .find(|m| m.absorbed.contains(&cap))
        .and_then(|m| Some((m.survivor, before.origins(cap)?)))
        .map(|(survivor, origins)| {
            let sources: BTreeSet<_> = origins
                .iter()
                .filter_map(|&o| match o {
                    Origin::Face(f) if before.kept(f) == [cap] => Some(f),
                    _ => None,
                })
                .collect();
            (survivor, sources)
        });
    let mut result = first.then(step);
    let faces = &mut result.changes.faces;
    if let Some((id, sources)) = transfer
        && let Some(m) = faces.merged.iter_mut().find(|m| m.survivor == id)
    {
        m.taken
            .retain(|o| !matches!(o,Origin::Face(f) if sources.contains(f)));
        faces.removed.retain(|f| !sources.contains(f));
        m.absorbed.extend(sources);
        m.absorbed.sort_unstable();
        m.absorbed.dedup();
    }
    result
}

pub(super) fn move_end(
    b: &Brep,
    id: FaceId,
    request: Request<'_>,
    target: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let invalid = || super::topology(&[id]);
    let end = b.face(id).ok_or_else(invalid)?;
    let Some((p, out)) = outward_plane(end) else {
        return Ok(None);
    };
    let signed = match (request, target) {
        (Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(t)))
            if t.frame().z().as_vec().cross(out).length() <= 64. * f64::EPSILON =>
        {
            (t.frame().origin() - p).dot(out)
        }
        _ => return Ok(None),
    };
    let zone = b.resolution().zone().mm();
    let mut travel = signed.abs();
    let direction = signed.signum();
    if !travel.is_finite() || travel <= zone {
        return Ok(None);
    }
    let Some((first, true)) = level(end, b, direction) else {
        return Ok(None);
    };
    if travel + zone < first {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let mut made = advance(b, id, first * direction, cx, &mut budget)?;
    travel -= first;
    for _ in 0..b.faces().len() {
        if travel <= zone {
            cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
            return Ok(Some(made));
        }
        let kept = made.changes.faces.kept(id);
        let [next] = kept.as_slice() else {
            return Err(invalid());
        };
        let (until, _) = level(
            made.body.face(*next).ok_or_else(invalid)?,
            &made.body,
            direction,
        )
        .ok_or_else(invalid)?;
        // A disappearing wall can uncover a new rail on the other
        // side of a post. Continue with the actual joined footprint,
        // even on the last interval, where the old rails need not
        // extend to the requested support.
        let distance = if travel + zone < until { travel } else { until };
        let step = advance(&made.body, *next, distance * direction, cx, &mut budget)?;
        travel -= distance;
        made = join_steps(made, *next, step);
    }
    Err(invalid())
}
