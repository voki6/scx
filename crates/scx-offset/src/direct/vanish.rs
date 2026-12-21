// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use std::collections::BTreeMap;

use super::{Brep, Cx, FaceId, Motion, OffsetError, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::vector3d::Point3;

fn straight(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

fn distance(request: Request<'_>, index: usize, p: Point3, n: Vec3) -> Option<f64> {
    match request {
        Request::Motion(Motion::Offset(d)) => Some(d.mm()),
        Request::Motion(Motion::Translate(v)) => Some(v.dot(n)),
        Request::Supports(with) => {
            let (_, Surface::Plane(q)) = with.get(index)? else {
                return None;
            };
            (q.frame().z().as_vec().cross(n).length() <= 64. * f64::EPSILON)
                .then(|| (q.frame().origin() - p).dot(n))
        }
        Request::Motion(_) => None,
    }
}

fn closes(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    index: usize,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let f = b.face(id)?;
    let (p, n) = outward_plane(f)?;
    let d = distance(request, index, p, n)?;
    let zone = b.resolution().zone().mm();
    if !d.is_finite() || d.abs() <= zone || f.loops().len() != 1 {
        return None;
    }
    // A circular end can run arbitrarily fast near a tangency.
    // Allow only rounding in the contact calculation, capped at
    // a millionth of the zone, not a zone of normal travel.
    if let Some(at) = rail_meeting(b, id, ids, p, n) {
        return Some(
            at.is_finite()
                && at * d > 0.
                && at.abs() > zone
                && at.abs() - d.abs() <= (128. * f64::EPSILON * at.abs()).min(zone * 1e-6),
        );
    }
    // A shared end can have four incident planes. Recognize it
    // before following the spokes of individual vertices.
    if !ids.is_empty() && f.loops().next()?.uses().len() == 4 {
        let mut edges = f.loops().next()?.uses();
        let mut uses = [edges.next()?, edges.next()?, edges.next()?, edges.next()?];
        for (i, u) in uses.iter().enumerate() {
            tick()?;
            if u.edge().fins().len() != 2 {
                return None;
            }
            let neighbor = u.edge().fins().find(|fin| fin.face != id)?.face;
            if ids.contains_key(&neighbor) {
                uses.rotate_left(i);
                return joined(b, id, ids, request, uses, tick);
            }
        }
    }
    let moves = n * d.signum();
    let mut ring = Vec::new();
    let mut next_vertex = f64::INFINITY;
    for u in f.uses() {
        tick()?;
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if !straight(edge)
            || edge.fins().len() != 2
            || ids.contains_key(&other)
            || !matches!(b.face(other)?.surface(), Surface::Plane(_))
        {
            return None;
        }
        let v = u.start();
        let mut found = None;
        for e in v.edges() {
            tick()?;
            if e.fins().len() != 2 {
                return None;
            }
            if e.fins().all(|fin| fin.face != id) && (!straight(e) || found.replace(e).is_some()) {
                return None;
            }
        }
        let spoke = found?;
        let far = if spoke.start().id() == v.id() {
            spoke.end()
        } else {
            spoke.start()
        };
        let r = far.point() - v.point();
        let speed = r.dot(moves);
        // A re-entrant end can shorten a spoke even while both
        // supporting faces extend. Stop before any far endpoint.
        if speed.abs() <= zone {
            return None;
        }
        if speed > 0. {
            next_vertex = next_vertex.min(speed);
        }
        ring.push((v.point(), r / speed));
    }
    let mut first = f64::INFINITY;
    for (&(a, x), &(b, y)) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        tick()?;
        let along = b - a;
        let rate = along.dot(x - y);
        if rate > 0. {
            first = first.min(along.dot(along) / rate);
        }
    }
    if !first.is_finite() || first <= zone || first + zone >= next_vertex {
        return None;
    }
    // A small gap along the normal need not be small along the
    // spokes of an oblique cap. Before contact, bound the whole
    // straight rim by its endpoints, including both ridge ends.
    let mut ends = [None, None];
    for (q, v) in ring {
        tick()?;
        if d.abs() < first && v.length() * (first - d.abs()) > zone {
            return None;
        }
        let at = q + v * first;
        if ends
            .iter()
            .flatten()
            .all(|&end: &Point3| (at - end).length() > zone)
        {
            *ends.iter_mut().find(|x| x.is_none())? = Some(at);
        }
    }
    Some(true)
}

/// Face IDs and replacement supports are in the same order. Index
/// neighbours once, even when the selection contains many separate
/// patches. A resource limit must propagate through a geometric miss.
pub(super) fn all(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    if !matches!(
        request,
        Request::Motion(Motion::Translate(_) | Motion::Offset(_)) | Request::Supports(_)
    ) {
        return Ok(false);
    }
    let mut ids = BTreeMap::new();
    let mut tick = || {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        cx.scratch.note_charged(1);
        budget.charge(1).map_err(|_| OffsetError::Exhausted)
    };
    if faces.len() > 1 {
        for (i, &id) in faces.iter().enumerate() {
            tick()?;
            ids.insert(id, i);
        }
    }
    for (index, &id) in faces.iter().enumerate() {
        tick()?;
        let mut status = Ok(());
        let closed = closes(body, id, &ids, request, index, &mut || {
            status = tick();
            status.as_ref().ok().copied()
        });
        status?;
        if closed != Some(true) {
            return Ok(false);
        }
    }
    Ok(!faces.is_empty())
}

/// A cylindrical or spherical end can give the bevel a curved boundary and curved
/// spokes. Its two planar rails still meet on a straight line. Intersect
/// the supports in a section normal to that line. The ordinary deletion
/// must then certify the finite ends on the trimmed neighbouring faces.
fn rail_meeting(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    p: Point3,
    n: Vec3,
) -> Option<f64> {
    let f = b.face(id)?;
    let edges = f.loops().next()?.uses();
    if edges.len() != 4 {
        return None;
    }
    let mut rails = [None; 4];
    let mut curved = false;
    let mut generator = None;
    for (i, (rail, u)) in rails.iter_mut().zip(edges).enumerate() {
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if edge.fins().len() != 2 || ids.contains_key(&other) {
            return None;
        }
        let face = b.face(other)?;
        match face.surface() {
            Surface::Plane(_) if straight(edge) => *rail = outward_plane(face),
            Surface::Sphere(_) => curved = true,
            Surface::Cylinder(c) => {
                let axis = c.frame().z().as_vec();
                if straight(edge) && axis.dot(n).abs() <= 128. * f64::EPSILON {
                    generator = Some((face, edge.start().point(), i));
                }
                curved = true;
            }
            _ => return None,
        }
    }
    if !curved {
        return None;
    }
    if let Some((wall, q, i)) = generator {
        rails.rotate_left(i);
        let [None, Some((_, a)), Some(opposite), Some((_, b))] = rails else {
            return None;
        };
        return axial_meeting(wall, q, n, opposite, [a, b]);
    }
    let [a, b, c, d] = rails;
    let ((x, u), (y, v)) = match (a, b, c, d) {
        (Some(a), _, Some(c), _) => (a, c),
        (_, Some(b), _, Some(d)) => (b, d),
        _ => return None,
    };
    planar_meeting(p, n, (x, u), (y, v))
}

fn planar_meeting(
    p: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    (y, v): (Point3, Vec3),
) -> Option<f64> {
    let along = u.cross(v);
    let vv = along.dot(along);
    let eps = 128. * f64::EPSILON;
    if vv <= eps || along.dot(n).abs() > eps * vv.sqrt() {
        return None;
    }
    // The moving plane must separate the two supports as a bevel.
    let alpha = n.cross(v).dot(along) / vv;
    let beta = u.cross(n).dot(along) / vv;
    if alpha <= eps || beta <= eps {
        return None;
    }
    Some(alpha * (x - p).dot(u) + beta * (y - p).dot(v))
}

/// For a chain of planar bevels the two rails of each face stay on
/// fixed supports. A transverse end can itself be moving. At contact
/// its two vertices must reach one point on every stationary plane
/// incident at either vertex, including the next bevel's far wall.
fn joined(
    body: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    [a, r, b, s]: [scx_brep::Use<'_>; 4],
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let f = body.face(id)?;
    let (p, n) = outward_plane(f)?;
    let d = distance(request, *ids.get(&id)?, p, n)?;
    let zone = body.resolution().zone().mm();
    let other = |u: scx_brep::Use<'_>| {
        let e = u.edge();
        if e.fins().len() != 2 || !straight(e) {
            return None;
        }
        e.fins().find(|fin| fin.face != id).map(|fin| fin.face)
    };
    let fixed = |u| {
        let k = other(u)?;
        if ids.contains_key(&k) {
            return None;
        }
        outward_plane(body.face(k)?)
    };
    let (x, u) = fixed(r)?;
    let (y, v) = fixed(s)?;
    let at = planar_meeting(p, n, (x, u), (y, v))?;
    if !at.is_finite() || at * d <= 0. || at.abs() <= zone {
        return None;
    }
    let time = at / d;
    if !time.is_finite() || time <= 0. {
        return None;
    }
    let along = u.cross(v);
    let mut meet = |end: scx_brep::Use<'_>| {
        let fid = other(end)?;
        let (z, w) = outward_plane(body.face(fid)?)?;
        let shift = if let Some(&j) = ids.get(&fid) {
            distance(request, j, z, w)? * time
        } else {
            0.
        };
        let base = end.start().point();
        let det = along.dot(w);
        if det.abs() <= 128. * f64::EPSILON {
            return None;
        }
        // Intersect both stationary rails with the transverse
        // plane at the instant they meet the moving bevel.
        let q = base
            + (v.cross(w) * (x - base).dot(u)
                + w.cross(u) * (y - base).dot(v)
                + along * ((z - base).dot(w) + shift))
                / det;
        let gap = (q - p).dot(n) - at;
        if !gap.is_finite() || gap.abs() > zone {
            return None;
        }
        // Fixed supports must specify one corner even when the
        // neighbouring bevel is removed at the same time.
        let mut pinned = false;
        for vertex in [end.start(), end.end()] {
            let from = vertex.point();
            let mut independent = false;
            if time > 1. && (q - from).length() * (1. - 1. / time) > zone {
                return None;
            }
            for e in vertex.edges() {
                tick()?;
                if e.fins().len() != 2 || !straight(e) {
                    return None;
                }
                let mut fixed = true;
                for fin in e.fins() {
                    if ids.contains_key(&fin.face) {
                        if fin.face != id && fin.face != fid {
                            return None;
                        }
                        fixed = false;
                    } else {
                        let (o, m) = outward_plane(body.face(fin.face)?)?;
                        let gap = (q - o).dot(m);
                        if !gap.is_finite() || gap.abs() > zone {
                            return None;
                        }
                        pinned |= along.dot(m).abs() > 128. * f64::EPSILON;
                        independent |= n.cross(w).dot(m).abs() > 128. * f64::EPSILON;
                    }
                }
                if fixed {
                    let far = if e.start().id() == vertex.id() {
                        e.end()
                    } else {
                        e.start()
                    };
                    let delta = far.point() - from;
                    if (far.point() - q).dot(delta) <= zone * delta.length() {
                        return None;
                    }
                    // A shortening spoke needs a fixed far end.
                    if (q - from).dot(delta) > 0. {
                        for next in far.edges() {
                            tick()?;
                            if next.fins().len() != 2
                                || next.fins().any(|fin| ids.contains_key(&fin.face))
                            {
                                return None;
                            }
                        }
                    }
                }
            }
            if !independent {
                return None;
            }
        }
        pinned.then_some(q)
    };
    let ridge = meet(b)? - meet(a)?;
    Some([r, s].into_iter().zip([ridge, -ridge]).all(|(edge, dir)| {
        let rail = edge.end().point() - edge.start().point();
        rail.dot(dir) > zone * rail.length()
    }))
}

/// A bevel running along the generator of a cylinder meets a plane
/// parallel to its axis. In a normal section the sharp corner is one
/// of two line-circle intersections. Keep the branch of the original
/// rail and require the moving normal between both support normals
/// throughout the sweep. The transverse caps stay fixed.
fn axial_meeting(
    wall: scx_brep::Face<'_>,
    q: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    ends: [Vec3; 2],
) -> Option<f64> {
    use scx_brep::FaceSide;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let origin = c.frame().origin();
    let eps = 128. * f64::EPSILON;
    if u.dot(axis).abs() > eps || ends.iter().any(|e| e.cross(axis).length() > eps) {
        return None;
    }
    let solid = |side| wall.shell(side).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let t = axis.cross(u);
    let at = (x - origin).dot(u);
    let r = c.radius().mm();
    let d = (r - at.abs()) * (r + at.abs());
    if d <= eps * r * r {
        return None;
    }
    let from = q - origin;
    let y = from.dot(t);
    if y.abs() <= eps * r {
        return None;
    }
    let to = u * at + t * d.sqrt().copysign(y);
    let between = |v: Vec3| {
        let v = v * (sign * c.sense().sign() / r);
        let direction = u.cross(v);
        u.cross(n).dot(direction) > eps && n.cross(v).dot(direction) > eps
    };
    if !between(from - axis * from.dot(axis)) || !between(to) {
        return None;
    }
    Some((to - from).dot(n))
}
