// Written for solidcorex. Apache-2.0.
//! Move the material of a closed pocket or projection in its support.
//! A tool is bounded by the actual gap closures, not an arbitrary depth.
use super::{Affine, BTreeSet, Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, Vec3};
use crate::OffsetDefect;
use scx_boolean::BooleanOp;
use scx_brep::{FaceSide, Origin, Origins, op::Report};
use scx_num::{frame::Frame, units::Length};

/// Subtraction of the two rounded cylinder origins can leave a
/// small axial component in a replacement's recovered displacement.
fn axial_slack(body: &Brep, selected: &[FaceId], v: Vec3) -> f64 {
    let origin = selected
        .iter()
        .filter_map(|&id| bore(body, id))
        .map(|(_, c)| c.frame().origin().max_dimension())
        .fold(0., f64::max);
    (64. * f64::EPSILON * (origin + v.length())).min(body.resolution().zone().mm())
}

/// The rims at which the selected faces leave the rest of the body must
/// be complete inner loops on supports invariant under this motion.
/// A blind feature's planar floor can run with its walls.
fn bounded(b: &Brep, selected: &[FaceId], v: Vec3) -> Option<(Vec<FaceId>, BTreeSet<FaceId>)> {
    let slack = axial_slack(b, selected, v);
    let mut picked: BTreeSet<_> = selected.iter().copied().collect();
    let mut supports = BTreeSet::new();
    for f in b.faces() {
        if picked.contains(&f.id()) {
            continue;
        }
        for lp in f.loops() {
            let meets = |e: scx_brep::Edge<'_>| e.fins().any(|fin| picked.contains(&fin.face));
            if !lp.uses().any(|u| meets(u.edge())) {
                continue;
            }
            let Surface::Plane(p) = f.surface() else {
                return None;
            };
            if p.frame().z().as_vec().dot(v).abs() > slack || !lp.uses().all(|u| meets(u.edge())) {
                return None;
            }
            if lp.record().is_outer(f.surface()) == Some(false) {
                supports.insert(f.id());
            } else if f.loops().count() == 1 {
                picked.insert(f.id());
            } else {
                return None;
            }
        }
    }
    (!supports.is_empty()).then(|| (picked.into_iter().collect(), supports))
}

fn internal_contact(b: &Brep, stock: &Brep, picked: &[FaceId], delta: Vec3) -> bool {
    let zone = b.resolution().zone().mm();
    picked.iter().filter_map(|&id| b.face(id)).any(|wall| {
        let Surface::Cylinder(c) = wall.surface() else {
            return false;
        };
        let axis = c.frame().z().as_vec();
        let centre = c.frame().origin() + delta;
        stock.faces().any(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let sign = if f.shell(FaceSide::Front).region().is_solid() {
                -1.
            } else {
                1.
            };
            let n = p.frame().z().as_vec() * sign;
            let r = c.radius().mm();
            if n.dot(axis).abs() > 64. * f64::EPSILON
                || ((p.frame().origin() - centre).dot(n) - r).abs() > zone
            {
                return false;
            }
            // The plane alone is not enough. Project the finite rim
            // across the tangent ruling. At a gap of r - zone a disk
            // grown to r + zone cuts a half-chord of 2 sqrt(r zone).
            let across = axis.cross(n);
            let strip = 2. * (r * zone).sqrt();
            ![across, -across].into_iter().any(|side| {
                let clear = |p: scx_num::vector3d::Point3| (p - centre).dot(side) > strip;
                f.uses().all(|u| {
                    let edge = u.edge();
                    if matches!(
                        edge.shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Line(_),
                            ..
                        }
                    ) {
                        clear(edge.start().point()) && clear(edge.end().point())
                    } else {
                        edge.bounding_box()
                            .is_some_and(|b| b.corners().into_iter().all(clear))
                    }
                })
            })
        })
    })
}

/// A bounded planar or cylindrical face lies in the convex hull of
/// its rim. To clear a plane over the whole translation, clear it at
/// both ends of every line and over each circular edge's entire disk.
fn clears_plane(face: scx_brep::Face<'_>, v: Vec3, plane: &Frame, inward: Vec3, gap: f64) -> bool {
    use scx_curve::Curve;
    if !matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_))
        || face.bounding_box().is_none()
    {
        return false;
    }
    let reach = gap + face.rim_accuracy().map_or(0., |a| a.length().mm()) - v.dot(inward).min(0.);
    let height = |p: scx_num::vector3d::Point3| (p - plane.origin()).dot(inward);
    face.uses().all(|u| {
        let e = u.edge();
        let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
            return false;
        };
        match curve {
            Curve::Line(_) => height(e.start().point()) > reach && height(e.end().point()) > reach,
            Curve::Circle(c) => {
                height(c.frame().origin())
                    > reach + c.radius().mm() * inward.cross(c.frame().z().as_vec()).length()
            }
            _ => false,
        }
    })
}

/// The rims slide in the planes found by `bounded`. Every stationary
/// edge of those planes must also bound a face the moving feature clears.
/// Thus no rim can leave its support or reach a stationary opening.
fn clear(body: &Brep, picked: &[FaceId], supports: &BTreeSet<FaceId>, v: Vec3) -> bool {
    let clearance = body.resolution().zone().mm() + axial_slack(body, picked, v);
    for f in body
        .faces()
        .filter(|f| picked.binary_search(&f.id()).is_err() && !supports.contains(&f.id()))
    {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let n = p.frame().z().as_vec();
        let inward = if f.shell(FaceSide::Front).region().is_solid() {
            n
        } else {
            -n
        };
        let gap = clearance + f.rim_accuracy().map_or(0., |a| a.length().mm());
        if !picked.iter().all(|&id| {
            body.face(id)
                .is_some_and(|g| clears_plane(g, v, p.frame(), inward, gap))
        }) {
            return false;
        }
    }
    supports.iter().all(|&id| {
        body.face(id).is_some_and(|f| {
            f.uses()
                .all(|u| u.edge().fins().any(|a| !supports.contains(&a.face)))
        })
    })
}

fn bore(body: &Brep, id: FaceId) -> Option<(scx_brep::Face<'_>, &scx_surface::Cylinder)> {
    let wall = body.face(id)?;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    (wall.shell(FaceSide::Front).region().is_solid() == (c.sense().sign() > 0.))
        .then_some((wall, c))
}

pub(super) fn translate(
    body: &Brep,
    ids: &[FaceId],
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((picked, supports)) = bounded(body, ids, v) else {
        return match section::restore(body, ids, v) {
            Some(section::Plan::Contact) => Err(super::topology(ids)),
            Some(section::Plan::Cut(plan)) => plan.cut(body, ids, cx).map(Some),
            _ => through(body, ids, v, cx),
        };
    };
    let mut budget = cx.budget();
    // A translated inner wall wholly clear of the stock needs
    // only the heal. Use its conservative, tolerance-grown face box.
    // Never use this for a boss: it would lose detached material.
    if picked.len() == ids.len()
        && ids.iter().all(|&id| bore(body, id).is_some())
        && let Some(b) = body.bounding_box()
        && ids.iter().all(|&id| {
            body.face(id)
                .and_then(scx_brep::Face::bounding_box)
                .and_then(|a| scx_num::extent3d::Extent3d::from_corners(a.min() + v, a.max() + v))
                .is_some_and(|moved| moved.min_distance(&b) > body.resolution().zone().mm())
        })
    {
        return heal(body, &picked, cx);
    }
    if clear(body, &picked, &supports, v) {
        if picked.len() == ids.len() {
            return Ok(None);
        }
        // Include the planar closure inferred by bounded.
        let local = super::stage(
            cx,
            &mut budget,
            |cx| {
                scx_local::move_faces(body, &picked, scx_local::Motion::Translate(v), cx)
                    .map_err(OffsetError::Local)
            },
            |d| Some(&d.report),
        )?;
        return Ok(Some(local));
    }
    if picked.len() == ids.len()
        && let Some(plan) = section::read(body, &picked, &supports, v)
    {
        return match plan {
            section::Plan::Contact => Err(super::topology(ids)),
            section::Plan::Inside => Ok(None),
            section::Plan::Outside => heal(body, &picked, cx),
            section::Plan::Cut(section) => section.cut(body, &picked, cx).map(Some),
        };
    }
    // A bore landing entirely on a tread now has one intact mouth
    // and a complete floor. Keep the same section construction on the
    // next gesture, including a move clear of the whole stock.
    if ids.len() == 1
        && matches!((picked.len(), supports.len()), (1, 2) | (2, 1))
        && let Some(made) = through(body, ids, v, cx)?
    {
        return Ok(Some(made));
    }
    let sep = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::separate(body, &scx_local::Feature::extended(picked.clone()), cx)
                .map_err(OffsetError::Local)
        },
        |s| Some(&s.base.report),
    )?;
    if internal_contact(body, &sep.base.body, &picked, v) {
        return Err(super::topology(ids));
    }
    let counts = (sep.filled.faces().len(), sep.stood.faces().len());
    let (piece, op) = match counts {
        (0, 0) => return Err(super::topology(ids)),
        (_, 0) => (sep.filled, BooleanOp::Subtract),
        (0, _) => (sep.stood, BooleanOp::Union),
        _ => return Err(super::topology(ids)),
    };
    let map = Affine::translation(v);
    let mut draft = piece.edit();
    draft
        .transform(&map, cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
    let (tool, _) = draft
        .finish(cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Finish(e.cause)))?;
    let cut = super::stage(
        cx,
        &mut budget,
        |cx| {
            crate::shell::solid_boolean(&sep.base.body, &tool, op, cx).map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    cx.metered(&mut budget, |cx| {
        finish(body, &picked, &map, sep.base.kind().then(cut.kind()), cx)
    })
}

/// Through a curved wall the original piece is too short on one side
/// and too long on the other. Extend the *surface* across the healed
/// stock. Certify the wall spans the stock: a second wall behind a
/// blind hole must not be cut.
fn through(
    body: &Brep,
    ids: &[FaceId],
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [id] = ids else { return Ok(None) };
    let Some(wall) = body.face(*id) else {
        return Ok(None);
    };
    let Surface::Cylinder(c) = wall.surface() else {
        return Ok(None);
    };
    let inward = |f: scx_brep::Face<'_>, sign: f64| {
        f.shell(FaceSide::Front).region().is_solid() == (sign > 0.)
    };
    if !inward(wall, c.sense().sign()) || body.lumps().count() != 1 || wall.loops().count() != 1 {
        return Ok(None);
    }
    let rims: Vec<_> = wall
        .uses()
        .flat_map(|u| {
            u.edge()
                .fins()
                .filter(|n| n.face != *id)
                .map(move |n| (n.face, u.edge()))
        })
        .collect();
    let mut depth = (None, None);
    let mut budget = cx.budget();
    let base = super::stage(
        cx,
        &mut budget,
        |cx| {
            if open_bore(body, &rims, c.frame().z().as_vec()) {
                // The old notch interrupts the very side that can
                // become tangent on the way back. Test the healed side.
                let base = scx_local::delete_faces(body, ids, cx).map_err(OffsetError::Local)?;
                if internal_contact(body, &base.body, ids, v) {
                    return Err(super::topology(ids));
                }
                return Ok(Some(base.kind()));
            }
            if let Some(plug) = stepped::read(body, c, &rims) {
                // Translating the cylindrical support along its own
                // axis leaves it unchanged. Keep both depths in the
                // original axial frame even during a free drag.
                let dz = c.frame().z().as_vec().dot(v);
                depth = (plug.floor.map(|h| h - dz), plug.roof.map(|h| h - dz));
                let base = plug.fill(body, cx)?;
                if internal_contact(body, &base.body, ids, v) {
                    return Err(super::topology(ids));
                }
                return Ok(Some(base));
            }
            closed_bore(body, ids, &rims, cx)
        },
        |base| base.as_ref().map(|d| &d.report),
    )?;
    let Some(base) = base else { return Ok(None) };
    let bounds = base.body.bounding_box().ok_or(OffsetError::NoSolid)?;
    let o = c.frame().origin() + v;
    let axis = c.frame().z().as_vec();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in bounds.corners() {
        let z = (p - o).dot(axis);
        lo = lo.min(z);
        hi = hi.max(z);
    }
    lo = depth.0.unwrap_or_else(|| lo - c.radius().mm());
    hi = depth.1.unwrap_or_else(|| hi + c.radius().mm());
    let frame = Frame::new(o + axis * lo, axis, c.frame().x().as_vec())
        .ok_or_else(|| super::topology(ids))?;
    let tool = cx
        .metered(&mut budget, |cx| {
            scx_make::cylinder(&frame, c.radius(), Length::from_mm(hi - lo), cx)
        })
        .map_err(|e| construction(&e))?;
    let cut = super::stage(
        cx,
        &mut budget,
        |cx| {
            crate::shell::solid_boolean(&base.body, &tool.body, BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    cx.metered(&mut budget, |cx| {
        finish(
            body,
            ids,
            &Affine::translation(v),
            base.then(cut.kind()),
            cx,
        )
    })
}

/// A new gesture may start on a bore already opened into a notch.
/// Its remaining cylindrical arc alone does not describe the material
/// that must be cut if the bore is dragged back into the stock.
fn open_bore(body: &Brep, rims: &[(FaceId, scx_brep::Edge<'_>)], axis: Vec3) -> bool {
    let eps = 64. * f64::EPSILON;
    let mut ends = BTreeSet::new();
    for f in body.faces() {
        match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().cross(axis).length() <= eps => {
                ends.insert(f.id());
            }
            Surface::Plane(p) if p.frame().z().as_vec().dot(axis).abs() <= eps => {}
            Surface::Cylinder(q) if q.frame().z().as_vec().cross(axis).length() <= eps => {}
            _ => return false,
        }
    }
    ends.len() == 2
        && ends.iter().all(|id| rims.iter().any(|(n, _)| n == id))
        && rims.iter().filter(|(id, _)| !ends.contains(id)).count() == 2
        && rims.iter().all(|(id, _)| {
            body.face(*id)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        })
}

fn closed_bore(
    body: &Brep,
    ids: &[FaceId],
    rims: &[(FaceId, scx_brep::Edge<'_>)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [id] = ids else { return Ok(None) };
    let inward = |f: scx_brep::Face<'_>, sign: f64| {
        f.shell(FaceSide::Front).region().is_solid() == (sign > 0.)
    };
    let [(a, first), (b, last)] = rims else {
        return Ok(None);
    };
    if a != b
        || first.id() == last.id()
        || first.start().id() != first.end().id()
        || last.start().id() != last.end().id()
    {
        return Ok(None);
    }
    let Some(host) = body.face(*a) else {
        return Ok(None);
    };
    let base: Done<Moved> = match host.surface() {
        Surface::Sphere(ball) if body.faces().len() == 2 && !inward(host, ball.sense().sign()) => {
            // The common support runs through both poles. There is
            // no inner loop to drop on this chart. Complete that support.
            let solid = scx_make::sphere(ball.frame(), ball.radius(), cx)
                .map_err(|e| construction(&e))?
                .body;
            let origins: Vec<_> = solid
                .faces()
                .map(|g| (g.id(), vec![Origin::Face(*a)]))
                .collect();
            let (shape, changes) = crate::regions::transplant(body, &solid, &origins, cx)
                .map_err(OffsetError::Defect)?;
            Done::new(shape, changes, Report::empty(0))
        }
        surface => {
            let sense = match surface {
                Surface::Cylinder(q) => q.sense(),
                Surface::Cone(q) => q.sense(),
                _ => return Ok(None),
            };
            if inward(host, sense.sign())
                || body.faces().any(|g| {
                    g.id() != *id && g.id() != *a && !matches!(g.surface(), Surface::Plane(_))
                })
                || body.faces().len() > 4
            {
                return Ok(None);
            }
            scx_local::delete_faces(body, ids, cx)
                .map_err(OffsetError::Local)?
                .kind()
        }
    };

    Ok(Some(base))
}

pub(super) fn construction(e: &scx_make::MakeError) -> OffsetError {
    match e {
        scx_make::MakeError::Stopped(_) => OffsetError::Stopped,
        scx_make::MakeError::Full(t) => OffsetError::Defect(OffsetDefect::Table(*t)),
        _ => OffsetError::Defect(OffsetDefect::Geometry),
    }
}

fn finish(
    body: &Brep,
    picked: &[FaceId],
    map: &Affine,
    mut made: Done<Moved>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    if made.body.lumps().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    crate::join::gate(&made.body, cx)?;
    // Replace tool-local origins by the original moving faces. A wall
    // that left the stock has no descendant.
    let bounds = made.body.bounding_box().ok_or(OffsetError::NoSolid)?;
    let moved: Vec<_> = picked
        .iter()
        .filter_map(|&id| {
            let (surface, _) = body.face(id)?.surface().transformed(map).ok()?;
            Some((id, surface))
        })
        .collect();
    for (id, source) in &mut made.changes.faces.created {
        let Some(face) = made.body.face(*id) else {
            continue;
        };
        if !source
            .as_slice()
            .iter()
            .any(|o| matches!(o, Origin::Operand(..)))
        {
            continue;
        }
        let mut old: Vec<_> = source
            .iter()
            .copied()
            .filter(|o| !matches!(o, Origin::Operand(..)))
            .collect();
        for (g, surface) in &moved {
            if scx_surface::same_surface(surface, face.surface(), &bounds, cx.doc.resolution()) {
                old.push(Origin::Face(*g));
            }
        }
        *source = Origins::new(old);
    }
    Ok(Some(made))
}

mod section;
mod stepped;
fn heal(
    body: &Brep,
    picked: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let healed = super::stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(body, picked, cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    cx.metered(&mut budget, |cx| crate::join::gate(&healed.body, cx))?;
    Ok(Some(healed.kind()))
}
