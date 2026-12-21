// Written for solidcorex. Apache-2.0.
//! A section across the rulings of a straight extrusion. Extend its
//! selected end beyond the entire requested section before cutting.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Surface};
use crate::OffsetDefect;
use scx_brep::{FaceSide, Origin, Origins, PartError, op::Report};
use std::collections::BTreeSet;

fn plan(b: &Brep, id: FaceId, target: &Surface) -> Option<(scx_num::vector3d::Vec3, bool)> {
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
        minimum = minimum.min(height + (new.frame().origin() - x).dot(m) / cos);
        lift = lift.max((new.frame().origin() - y).dot(m) / cos);
    }
    // The target height above the fixed end is affine along the
    // projected stock box. Ordinary edits clear of the base stay local.
    if minimum > b.resolution().zone().mm() || m.cross(dir).length() <= eps {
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
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((lift, behind)) = plan(b, id, target) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let raised = super::stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::move_faces(b, &[id], Motion::Translate(lift), cx).map_err(OffsetError::Local)
        },
        |d| Some(&d.report),
    )?;
    section(raised, id, target, behind, cx, budget)
}

fn section(
    raised: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    cx: &mut Cx<'_>,
    mut budget: scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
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

/// An inward plane can run into a new rim on a neighbouring wall.
/// Extending only the old rails would then leave a self-crossing
/// loop. Split only if the moving face supports the whole cap and
/// unrelated features stay clear of its sweep.
pub(super) fn recess(
    b: &Brep,
    id: FaceId,
    request: super::Request<'_>,
    moved: Option<&Surface>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(face) = b.face(id) else {
        return Ok(None);
    };
    let Some((p, n)) = crate::thin::outward_plane(face) else {
        return Ok(None);
    };
    let d = match (request, moved) {
        (super::Request::Motion(Motion::Offset(d)), _) => d.mm(),
        (_, Some(Surface::Plane(t)))
            if t.frame().z().as_vec().cross(n).length() <= 64. * f64::EPSILON =>
        {
            (t.frame().origin() - p).dot(n)
        }
        _ => return Ok(None),
    };
    if !d.is_finite() || d.abs() <= b.resolution().zone().mm() {
        return Ok(None);
    }
    // Both the clearance test and the section must use the same
    // plane. A tiny tilt about a distant origin can change the cut.
    if let Some(target) = moved
        && !super::parallel_target(b, face.surface(), target, n * d)
    {
        return Ok(None);
    }
    if d > 0. {
        if let Some(holes) = closing(b, face, p, n, d, b.resolution().zone().mm()) {
            return close(b, id, holes, request, cx);
        }
        return super::return_bevel::restore(b, id, p, n, d, request, cx);
    }
    if crosses(b, face, p, n, d).is_none() {
        return Ok(None);
    }
    let translated;
    let target = if let super::Request::Supports([(_, target)]) = request {
        target
    } else {
        translated = face
            .surface()
            .transformed(&scx_num::math::Affine::translation(n * d))
            .map_err(|_| super::topology(&[id]))?
            .0;
        &translated
    };
    let Surface::Plane(plane) = target else {
        return Ok(None);
    };
    let behind = plane.frame().z().as_vec().dot(n) > 0.;
    let stock = Done::new(b.clone(), scx_brep::Changes::default(), Report::empty(0));
    section(stock, id, target, behind, cx, cx.budget())
}

struct Window {
    other: FaceId,
    flat: usize,
    round: usize,
    edge: scx_brep::EdgeId,
    vertex: scx_brep::VertexId,
}

/// A circular opening into a spherical cavity can shrink to nothing.
/// Retire both uses only for a complete, isolated inner ring on both
/// faces. The opposite hemisphere and a rim tied to another edge are
/// different topology events.
fn closing(
    b: &Brep,
    face: scx_brep::Face<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
    d: f64,
    zone: f64,
) -> Option<Vec<Window>> {
    if face.loops().len() < 2 {
        return None;
    }
    let mut holes = Vec::new();
    let mut spheres = BTreeSet::new();
    for (i, lp) in face.loops().enumerate() {
        if lp.len() != 1 {
            continue;
        }
        let edge = lp.uses().next()?.edge();
        if edge.fins().len() != 2
            || edge.start().id() != edge.end().id()
            || edge.start().edges().any(|e| e.id() != edge.id())
            || !matches!(
                edge.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            )
        {
            continue;
        }
        let other = b.face(edge.fins().find(|u| u.face != face.id())?.face)?;
        let Surface::Sphere(s) = other.surface() else {
            continue;
        };
        let h = (p - s.frame().origin()).dot(n);
        if lp.record().is_outer(face.surface()) != Some(false)
            || other.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.)
            || h <= zone
            || h + d <= s.radius().mm() + zone
            || other.loops().len() < 2
        {
            continue;
        }
        let j = other.loops().position(|l| {
            l.len() == 1
                && l.record().is_outer(other.surface()) == Some(false)
                && l.uses().any(|u| u.edge().id() == edge.id())
        })?;
        if !spheres.insert(other.id()) {
            return None;
        }
        holes.push(Window {
            other: other.id(),
            flat: i,
            round: j,
            edge: edge.id(),
            vertex: edge.start().id(),
        });
    }
    (!holes.is_empty()).then_some(holes)
}

fn close(
    b: &Brep,
    id: FaceId,
    holes: Vec<Window>,
    request: super::Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let mut draft = b.edit();
    let invalid = || super::topology(&[id]);
    // Descending positions on the plane. Each sphere occurs once.
    for ring in holes.into_iter().rev() {
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        cx.scratch.note_charged(1);
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        draft
            .face_mut(id)
            .ok_or_else(invalid)?
            .loops
            .remove(ring.flat);
        draft
            .face_mut(ring.other)
            .ok_or_else(invalid)?
            .loops
            .remove(ring.round);
        draft.remove_edge(ring.edge).ok_or_else(invalid)?;
        draft.remove_vertex(ring.vertex).ok_or_else(invalid)?;
    }
    // Until the plane reaches its new support it cuts through the
    // restored cap. Only the final body may pass the geometric gate.
    let (base, changes) = draft.finish(cx.doc).map_err(|_| invalid())?;
    let moved = super::stage(
        cx,
        &mut budget,
        |cx| {
            match request {
                super::Request::Motion(by) => scx_local::move_faces(&base, &[id], by, cx),
                super::Request::Supports(with) => {
                    scx_local::replace_faces(&base, with, cx).map(Done::kind)
                }
            }
            .map_err(OffsetError::Local)
        },
        |out| Some(&out.report),
    )?;
    cx.metered(&mut budget, |cx| crate::join::gate(&moved.body, cx))?;
    Ok(Some(
        Done::<Moved>::new(base, changes, Report::empty(0)).then(moved),
    ))
}

fn edge_height(
    e: scx_brep::Edge<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
) -> Option<f64> {
    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    // A plane cuts the conical lip in a hyperbola. Bound height in
    // the cut direction before boxing, even on rotated stock.
    if let scx_curve::Curve::Hyperbola(h) = curve {
        let frame = h.frame();
        let x = frame.x().as_vec().dot(n) * h.semi_x().mm();
        let y = frame.y().as_vec().dot(n) * h.semi_y().mm() * h.sense().sign();
        let height = |t: f64| (h.point(t) - p).dot(n);
        let (a, b) = (height(interval.min()), height(interval.max()));
        if !a.is_finite() || !b.is_finite() || !x.is_finite() || !y.is_finite() {
            return None;
        }
        let mut hi = a.max(b);
        // The derivative of x cosh(t) + y sinh(t) has at most one
        // zero. It gives a maximum only for x < -|y|.
        if x < -y.abs() {
            let t = 0.5 * (scx_num::fmath::ln(y - x) - scx_num::fmath::ln(-x - y));
            if !t.is_finite() {
                return None;
            }
            if t > interval.min() && t < interval.max() {
                let h = height(t);
                if !h.is_finite() {
                    return None;
                }
                hi = hi.max(h);
            }
        }
        return hi.is_finite().then_some(hi);
    }
    scx_curve::circle_gap::distance_range(curve, *interval, p, n)
        .map(|(_, hi)| hi)
        .or_else(|| Some(e.curve_box()?.span_along(p, n)[1]))
        .filter(|h| h.is_finite())
}

fn crosses(
    b: &Brep,
    face: scx_brep::Face<'_>,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
    d: f64,
) -> Option<()> {
    let zone = b.resolution().zone().mm();
    let mut pockets = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let round = |f: scx_brep::Face<'_>| {
        let sign = match f.surface() {
            Surface::Sphere(s) => s.sense().sign(),
            Surface::Cylinder(s) => s.sense().sign(),
            Surface::Cone(s) => s.sense().sign(),
            _ => return false,
        };
        f.shell(FaceSide::Front).region().is_solid() == (sign > 0.)
    };
    for u in face.uses() {
        let w = u.edge().fins().find(|f| f.face != face.id())?.face;
        let g = b.face(w)?;
        if matches!(g.surface(), Surface::Sphere(_) | Surface::Cone(_)) {
            if !round(g) {
                return None;
            }
            pockets.insert(w);
            continue;
        }
        // A split of the picked plane is a separate patch. A
        // section through both would move an unselected face.
        let (_, wall) = crate::thin::outward_plane(b.face(w)?)?;
        if wall.cross(n).length() <= 64. * f64::EPSILON {
            return None;
        }
        walls.insert(w);
    }

    for &w in &walls {
        for u in b.face(w)?.uses() {
            let scx_brep::EdgeShape::Curve {
                curve: curve @ (scx_curve::Curve::Circle(_) | scx_curve::Curve::Ellipse(_)),
                interval,
            } = u.edge().shape()
            else {
                continue;
            };
            let (lo, hi) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
            if lo >= d - zone || hi <= d + zone {
                continue;
            }
            let f = b.face(u.edge().fins().find(|f| f.face != w)?.face)?;
            if !round(f) {
                return None;
            }
            pockets.insert(f.id());
        }
    }
    // A round cavity can first meet the plane in its interior, with no
    // old rim to follow. Test the support point on the *trimmed* sphere
    // and its projection on the selected face, not just their boxes.
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    let bounds = face.bounding_box()?;
    let swept = bounds.union(scx_num::extent3d::Extent3d::from_corners(
        bounds.min() + n * d,
        bounds.max() + n * d,
    )?);
    for f in b.faces_meeting(swept) {
        let Surface::Sphere(s) = f.surface() else {
            continue;
        };
        if pockets.contains(&f.id()) || !round(f) {
            continue;
        }
        let pole = s.frame().origin() + n * s.radius().mm();
        let h = (pole - p).dot(n);
        if h < -zone
            && h > d + zone
            && f.contains_uv(s.invert(pole, None).foot().at) == Some(scx_brep::UvSide::Inside)
            && face.contains_uv(plane.invert(pole, None).foot().at)
                == Some(scx_brep::UvSide::Inside)
        {
            pockets.insert(f.id());
        }
    }
    // Keep an ordinary bevel on its own local path unless the
    // section also encounters the curved recess behind it.
    if !pockets.iter().any(|&id| {
        b.face(id)
            .is_some_and(|f| !matches!(f.surface(), Surface::Cone(_)))
    }) || b.lumps().count() != 1
    {
        return None;
    }
    // Linear height on a plane peaks on its boundary. The interior
    // of an inward-facing round wall cannot support the solid.
    for f in b.faces() {
        if pockets.contains(&f.id()) {
            // An edge between two inward round walls has no planar
            // neighbour to check it. Bound that ridge here instead.
            for u in f.uses() {
                if u.edge()
                    .fins()
                    .any(|fin| fin.face != f.id() && pockets.contains(&fin.face))
                    && edge_height(u.edge(), p, n)? > zone
                {
                    return None;
                }
            }
            continue;
        }
        let local = f.id() == face.id() || walls.contains(&f.id());
        if !local
            && f.bounding_box()
                .is_some_and(|bx| bx.span_along(p, n)[1] < d - zone)
        {
            continue;
        }
        // A trimmed cone is ruled. Even if its world box reaches
        // into the sweep, height along each generator is linear.
        if !matches!(f.surface(), Surface::Plane(_) | Surface::Cone(_)) {
            return None;
        }
        for u in f.uses() {
            let hi = edge_height(u.edge(), p, n)?;
            if hi > zone || (!local && hi >= d - zone) {
                return None;
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };

    #[test]
    fn an_inward_section_must_match_the_clearance_plane() {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let b = scx_make::block(&Frame::WORLD, [Length::from_mm(10.); 3], cx)
            .unwrap()
            .body;
        let centre = Point3::new(5., 5., 10.);
        let frame = Frame::new(centre, Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::sphere(&frame, Length::from_mm(2.), cx)
            .unwrap()
            .body;
        let body = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let id = body
            .faces()
            .find(|f| crate::thin::outward_plane(*f).is_some_and(|(_, n)| n.z > 0.99))
            .unwrap()
            .id();
        for tilt in [0., 1e-14] {
            let frame = Frame::new(
                centre - Vec3::Z * 0.5 - Vec3::X * if tilt > 0. { 1e14 } else { 2. },
                Vec3::Z + Vec3::X * tilt,
                Vec3::Y,
            )
            .unwrap();
            let target = Surface::Plane(scx_surface::Plane::new(frame));
            let with = [(id, target.clone())];
            let out = recess(
                &body,
                id,
                super::super::Request::Supports(&with),
                Some(&target),
                cx,
            )
            .unwrap();
            assert_eq!(out.is_some(), tilt == 0.);
        }
    }
}
