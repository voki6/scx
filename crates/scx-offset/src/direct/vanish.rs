// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use std::{borrow::Cow, collections::BTreeMap};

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

#[derive(Default)]
struct Contacts {
    // Junction target and number of its incident moving faces still to see.
    tips: BTreeMap<FaceId, (Point3, usize)>,
    // Projected loss of length at each end of a shared spoke.
    lengths: BTreeMap<scx_brep::EdgeId, [Option<f64>; 2]>,
}

impl Contacts {
    // Separate patches can share a spoke even if none of their
    // selected faces meet. Both kinds of patch report each end.
    fn spoke(
        &mut self,
        e: Edge<'_>,
        vertex: scx_brep::Vertex<'_>,
        q: Point3,
        ids: &BTreeMap<FaceId, usize>,
        zone: f64,
        tick: &mut impl FnMut() -> Option<()>,
    ) -> Option<()> {
        let from = vertex.point();
        let far = if e.start().id() == vertex.id() {
            e.end()
        } else {
            e.start()
        };
        let delta = far.point() - from;
        let len = delta.length();
        let projected = (q - from).dot(delta) / len;
        if !projected.is_finite() || len - projected <= zone {
            return None;
        }
        if ids.len() < 2 {
            return Some(());
        }
        let mut moves = false;
        for next in far.edges() {
            tick()?;
            if next.fins().len() != 2 {
                return None;
            }
            if next.fins().any(|f| ids.contains_key(&f.face)) {
                moves = true;
                break;
            }
        }
        if moves {
            // Each endpoint may move. Charge only the part of
            // each journey that shortens the original span.
            let lost = projected.max(0.);
            let [a, b] = self.lengths.entry(e.id()).or_default();
            let (this, other) = if vertex.id() == e.start().id() {
                (a, b)
            } else {
                (b, a)
            };
            if this.is_some_and(|prior| (prior - lost).abs() > zone)
                || other.is_some_and(|prior| prior + lost >= len - zone)
            {
                return None;
            }
            *this = Some(lost);
        }

        Some(())
    }
}

fn closes(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    index: usize,
    contacts: &mut Contacts,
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
    if f.loops().next()?.uses().len() == 4 {
        let mut edges = f.loops().next()?.uses();
        let mut uses = [edges.next()?, edges.next()?, edges.next()?, edges.next()?];
        let mut joint = None;
        let mut tip = None;
        for (i, u) in uses.iter().enumerate() {
            tick()?;
            if u.edge().fins().len() != 2 {
                return None;
            }
            let neighbor = u.edge().fins().find(|fin| fin.face != id)?.face;
            if ids.contains_key(&neighbor) {
                joint = Some(i);
                break;
            }
            let side = b.face(neighbor)?;
            if side.loops().len() == 1 && side.loops().next()?.uses().len() == 3 {
                // A short end patch can separate two selected bevels,
                // or terminate the chain against the old corner.
                let mut adjacent = false;
                for u in side.uses() {
                    tick()?;
                    if u.edge().fins().len() != 2 {
                        return None;
                    }
                    adjacent |= u
                        .edge()
                        .fins()
                        .any(|fin| fin.face != id && ids.contains_key(&fin.face));
                }
                if adjacent {
                    joint = Some(i);
                    continue;
                }
                let apex = side
                    .uses()
                    .map(scx_brep::Use::start)
                    .find(|v| v.id() != u.start().id() && v.id() != u.end().id())?;
                let travel = (apex.point() - p).dot(n);
                if travel * d > 0. && travel.abs() <= d.abs() + zone {
                    tip = Some(i);
                }
            }
        }
        if let Some(i) = joint.or(tip) {
            // An unrelated triangle may lie along an ordinary moving
            // polygon. Preserve that event if no spoke hits its far
            // endpoint before the polygon closes.
            if joint.is_none()
                && let Some(closed) = isolated(b, f, ids, n, d, contacts, tick)
            {
                return Some(closed);
            }
            uses.rotate_left(i);
            let one;
            let ids = if ids.is_empty() {
                one = BTreeMap::from([(id, index)]);
                &one
            } else {
                ids
            };
            return joined(b, id, ids, request, uses, contacts, tick);
        }
    }
    isolated(b, f, ids, n, d, contacts, tick)
}

fn isolated(
    b: &Brep,
    f: scx_brep::Face<'_>,
    ids: &BTreeMap<FaceId, usize>,
    n: Vec3,
    d: f64,
    contacts: &mut Contacts,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let id = f.id();
    let zone = b.resolution().zone().mm();
    let moves = n * d.signum();
    let mut ring = Vec::with_capacity(f.loops().next()?.uses().len());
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
        ring.push((v.point(), r / speed, v, spoke));
    }
    let mut first = f64::INFINITY;
    for (&(a, x, ..), &(b, y, ..)) in ring.iter().zip(ring.iter().cycle().skip(1)) {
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
    for &(q, v, ..) in &ring {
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
    if !ids.is_empty() {
        for (p, velocity, vertex, edge) in ring {
            if contacts
                .spoke(edge, vertex, p + velocity * first, ids, zone, tick)
                .is_none()
            {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Face IDs and replacement supports are in the same order. Index
/// neighbours once, even when the selection contains many separate
/// patches. A resource limit must propagate through a geometric miss.
pub(super) fn all<'a>(
    body: &Brep,
    faces: &'a [FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Cow<'a, [FaceId]>>, OffsetError> {
    if !matches!(
        request,
        Request::Motion(Motion::Translate(_) | Motion::Offset(_)) | Request::Supports(_)
    ) {
        return Ok(None);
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
    let mut contacts = Contacts::default();
    for (index, &id) in faces.iter().enumerate() {
        tick()?;
        let mut status = Ok(());
        let closed = closes(body, id, &ids, request, index, &mut contacts, &mut || {
            if status.is_ok() {
                status = tick();
            }
            status.as_ref().ok().copied()
        });
        status?;
        if closed != Some(true) {
            return Ok(None);
        }
    }
    if faces.is_empty()
        || contacts.lengths.values().flatten().any(Option::is_none)
        || contacts.tips.values().any(|&(_, left)| left != 0)
    {
        return Ok(None);
    }
    // Only the deletion consumes the additional faces. The motion
    // and the replacement list still refer to the selection.
    let mut remove = Cow::Borrowed(faces);
    if !contacts.tips.is_empty() {
        remove.to_mut().extend(contacts.tips.into_keys());
    }
    Ok(Some(remove))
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
    contacts: &mut Contacts,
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
        // A triangular end vanishes only if its third vertex
        // is the stationary apex, or both moving sides reach the
        // same point at the same time. Account for each side once.
        let mut across = None;
        let mut tip = false;
        if !ids.contains_key(&fid) {
            let face = body.face(fid)?;
            if face.loops().len() == 1 && face.loops().next()?.uses().len() == 3 {
                let mut remaining = 0usize;
                let mut collapse = true;
                for u in face.uses() {
                    tick()?;
                    let edge = u.edge();
                    if !straight(edge) || edge.fins().len() != 2 {
                        return None;
                    }
                    let neighbor = edge.fins().find(|f| f.face != fid)?.face;
                    if ids.contains_key(&neighbor) {
                        remaining += 1;
                        if neighbor != id {
                            let (o, m) = outward_plane(body.face(neighbor)?)?;
                            let travel = distance(request, *ids.get(&neighbor)?, o, m)?;
                            let gap = (q - o).dot(m) - travel * time;
                            if !gap.is_finite() || gap.abs() > zone {
                                return None;
                            }
                            across = Some(neighbor);
                        }
                    }
                }
                if remaining == 1 {
                    let apex = face
                        .uses()
                        .map(scx_brep::Use::start)
                        .find(|v| v.id() != end.start().id() && v.id() != end.end().id())?;
                    collapse = (apex.point() - q).length() <= zone;
                }
                if collapse {
                    let (prior, left) = contacts.tips.entry(fid).or_insert((q, remaining));
                    if remaining == 0 || remaining > 2 || *left == 0 || (*prior - q).length() > zone
                    {
                        return None;
                    }
                    *left -= 1;
                    tip = true;
                }
            }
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
                        if fin.face != id && fin.face != fid && Some(fin.face) != across {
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
                if fixed && (!tip || !e.fins().any(|f| f.face == fid)) {
                    contacts.spoke(e, vertex, q, ids, zone, tick)?;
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
