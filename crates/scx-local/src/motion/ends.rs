// Written for solidcorex. Apache-2.0.
//! Turning all parallel ends of a straight extrusion, keeping its walls.
//!
//! Write n and m for an end's old and new unit normals and d for the
//! direction of the rulings. For a point x, let y be on x + t d with
//! `m . (y - new_origin) = n . (x - old_origin)`. This is one affine map
//! for every parallel end under the same rigid motion. Its determinant
//! (n . d) / (m . d) must stay positive. Each wall contains its whole
//! ruling, so the map preserves it. Every edge is carried once, including
//! a seam shared by the two ends of a cylinder.
//!
//! Only take closed bodies with line rulings between the ends. Check
//! that every wall is parallel to those rulings, and write all face
//! loops against the original walls and the requested end planes.

use super::{Affine, Brep, Cx, Done, FaceId, Moved, Point3, Report, Surface, Vec3};
use super::{LocalDefect, LocalError, MoveRefusal, MoveUnsupported, absent};
use scx_brep::EdgeShape;
use scx_curve::Curve;
use scx_num::budget::Budget;
use std::collections::BTreeMap;

// Angular round-off after rigid placement.
const ROUND_OFF: f64 = 64. * f64::EPSILON;

/// A single orientation-preserving map for the entire solid.
pub(super) struct Turn<'a> {
    aff: Affine,
    planes: BTreeMap<FaceId, &'a Surface>,
}

/// The common motion along the walls. Leave nearly tangent sections to
/// the regular intersection path, with its own square-angle test.
pub(super) fn plan<'a>(
    body: &Brep,
    with: &'a [(FaceId, Surface)],
    cx: &Cx<'_>,
) -> Option<Turn<'a>> {
    let planes: BTreeMap<_, _> = with.iter().map(|(id, p)| (*id, p)).collect();
    let (&id, &first) = planes.first_key_value()?;
    let Surface::Plane(old) = body.face(id)?.surface() else {
        return None;
    };
    let Surface::Plane(new) = first else {
        return None;
    };
    let n = old.frame().z().as_vec();
    let m = new.frame().z().as_vec();
    let zone = cx.doc.resolution().zone().mm();
    if body
        .faces()
        .any(|f| super::out_side(body, f.id()).ok().flatten().is_none())
    {
        return None;
    }
    let dir = rulings(
        body.faces()
            .filter(|f| !planes.contains_key(&f.id()))
            .map(scx_brep::Face::surface),
    )?;
    let cos = m.dot(dir);
    if n.dot(dir) * cos <= 0.
        || n.dot(dir).abs() <= crate::replace::SQUARE
        || cos.abs() <= crate::replace::SQUARE
    {
        return None;
    }
    let map = |v: Vec3| v + dir * ((n - m).dot(v) / cos);
    let shift = dir
        * ((new.frame().origin() - Point3::ORIGIN).dot(m)
            - (old.frame().origin() - Point3::ORIGIN).dot(n))
        / cos;
    let aff = Affine::from_axes(
        map(Vec3::X),
        map(Vec3::Y),
        map(Vec3::Z),
        Point3::ORIGIN + shift,
    );
    // Bound the effect of any angular round-off over the whole part,
    // including long travel when an end turns nearly edge-on.
    let corners = body.bounding_box()?.corners();
    let mut travel = 0_f64;
    for x in corners {
        let y = aff.apply(x);
        if !y.is_finite() {
            return None;
        }
        travel = travel.max(x.distance(y));
    }
    for (&id, &s) in &planes {
        let Surface::Plane(other) = body.face(id)?.surface() else {
            return None;
        };
        let Surface::Plane(second) = s else {
            return None;
        };
        if n.cross(other.frame().z().as_vec()).length() > ROUND_OFF
            || m.cross(second.frame().z().as_vec()).length() > ROUND_OFF
            || corners.iter().any(|&x| {
                let before = (x - other.frame().origin()).dot(other.frame().z().as_vec());
                let after =
                    (aff.apply(x) - second.frame().origin()).dot(second.frame().z().as_vec());
                (after - before).abs() > zone
            })
        {
            return None;
        }
    }
    // Every other face must run from one selected plane to another.
    // In particular, leave a partially selected compound alone.
    for f in body.faces().filter(|f| !planes.contains_key(&f.id())) {
        let skew = match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().dot(dir).abs(),
            Surface::Cylinder(c) => c.frame().z().as_vec().cross(dir).length(),
            _ => return None,
        };
        if skew > ROUND_OFF || travel * skew > zone {
            return None;
        }
        let mut ends = f
            .uses()
            .flat_map(|u| u.edge().fins())
            .filter(|u| planes.contains_key(&u.face));
        let first = ends.next()?.face;
        if !ends.any(|u| u.face != first) {
            return None;
        }
    }

    for v in body.vertices() {
        cx.stop.check().ok()?;
        if v.accuracy().is_some() || v.edges().next().is_none() {
            return None;
        }
    }
    for e in body.edges() {
        cx.stop.check().ok()?;
        if e.fins().len() != 2 || e.accuracy().is_some() {
            return None;
        }
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            return None;
        };
        if !matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        match e.fins().filter(|u| planes.contains_key(&u.face)).count() {
            0 => {
                let Curve::Line(line) = curve else {
                    return None;
                };
                let start = e.start().point();
                let end = e.end().point();
                let span = start.distance(end);
                // As in the draft's ruling test, allow four ulps on the
                // points whose difference gave the velocity. Bound the
                // angle by sqrt(eps) and the drift by the document zone.
                let v = line.direction();
                let noise = 4.
                    * f64::EPSILON
                    * line
                        .origin()
                        .max_dimension()
                        .max((line.origin() + v).max_dimension());
                let speed = v.length();
                let limit = (ROUND_OFF * speed + noise).min(f64::EPSILON.sqrt() * speed);
                if span == 0.
                    || speed == 0.
                    || v.cross(dir).length() > limit.min(zone * speed / span)
                {
                    return None;
                }
            }
            1 => {}
            _ => return None,
        }
    }
    Some(Turn { aff, planes })
}

impl Turn<'_> {
    /// The geometry has already selected this construction. A stopped
    /// operation, a failed curve map or a failed loop is final.
    pub(super) fn apply(
        self,
        body: &Brep,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Done<Moved>, LocalError> {
        let Self { aff, planes } = self;
        let cost =
            body.vertices().len() as u64 + body.edges().len() as u64 + body.faces().len() as u64;
        budget
            .charge(cost)
            .map_err(|_| MoveUnsupported::CarryExhausted)?;
        let mut d = body.edit();
        for v in body.vertices() {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            d.vertex_mut(v.id())
                .ok_or_else(|| absent(v.id().into()))?
                .point = aff.apply(v.point());
        }
        for e in body.edges() {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Err(LocalDefect::Boundary.into());
            };
            let (curve, shift) = curve.transformed(&aff)?;
            d.edge_mut(e.id())
                .ok_or_else(|| absent(e.id().into()))?
                .shape = EdgeShape::Curve {
                curve,
                interval: interval
                    .translated(shift.by())
                    .ok_or(MoveRefusal::NotFinite)?,
            };
        }
        for f in body.faces() {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            let s = planes.get(&f.id()).copied().unwrap_or_else(|| f.surface());
            let paths = f
                .record()
                .loops
                .iter()
                .map(|lp| lp.uses.iter().map(|u| (u.edge, u.sense)).collect())
                .collect::<Vec<_>>();
            let loops = d
                .exact_loops(s, &paths, cx.doc)
                .map_err(LocalDefect::Pcurves)?;
            d.edit_face(f.id(), |r| {
                r.surface = s.clone();
                r.loops = loops;
            })
            .ok_or_else(|| absent(f.id().into()))?;
        }
        let (out, changes) = d
            .finish_sides_carried(cx.doc, &[body])
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        Ok(Done::new(out, changes, Report::empty(budget.used())))
    }
}

fn rulings<'a>(walls: impl Iterator<Item = &'a Surface>) -> Option<Vec3> {
    // A short seam far from the origin may lose digits when its
    // endpoints are subtracted. Take the direction from a wall.
    let mut normal = None::<Vec3>;
    let mut along = None;
    for surface in walls {
        match surface {
            Surface::Cylinder(c) => {
                along = Some(c.frame().z().as_vec());
                break;
            }
            Surface::Plane(p) => {
                let v = p.frame().z().as_vec();
                if let Some(u) = normal {
                    let d = u.cross(v);
                    if d.length_squared() > along.map_or(0., Vec3::length_squared) {
                        along = Some(d);
                    }
                } else {
                    normal = Some(v);
                }
            }
            _ => return None,
        }
    }

    Some(along?.normalized()?.as_vec())
}
