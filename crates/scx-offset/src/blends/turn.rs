// Written for solidcorex. Apache-2.0.
//! Prepare one selection and require every carried blend on the new supports.
use super::{
    AskSize, BlendWhy, Brep, Carried, Cx, Done, EdgeShape, FaceId, Length, Moves, OffsetError,
    Picks, Section, Surface, found, rebuild, unsupported,
};
use scx_curve::Curve;

/// A fixed selection during a drag. The original body stays borrowed by
/// the caller, so this cannot be reused with a different set of faces.
#[derive(Debug)]
pub(crate) struct Turn {
    carried: Vec<Carried>,
    sharp: Done<scx_local::Deleted>,
}

pub(crate) fn prepare_turn(
    body: &Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Turn>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let asks: Vec<_> = faces.iter().map(|&id| (id, Length::ZERO)).collect();
    let mut budget = cx.budget();
    let mut carried = cx.metered(&mut budget, |cx| {
        found(body, &asks, Moves::Turned, Picks::Not, cx)
    })?;
    for &id in chamfers {
        if faces.contains(&id) || carried.iter().any(|c| c.face == id) {
            return Err(unsupported(id, BlendWhy::Supports));
        }
        carried.push(bevel(body, id, faces).ok_or_else(|| unsupported(id, BlendWhy::Size))?);
    }
    if carried.is_empty() {
        return Ok(None);
    }
    let gone = swept_ends(body, &carried);
    let mut sharp = crate::direct::stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(body, &gone, cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    sharp.settle(cx.scratch, mark);
    Ok(Some(Turn { carried, sharp }))
}

// A swept corner can end both neighbouring cylinders at a single point.
// The horn between them is not itself a two-support round. Remove it with
// those rounds only if both are carried around the very same planar cap.
fn swept_ends(body: &Brep, carried: &[Carried]) -> Vec<FaceId> {
    use std::collections::{BTreeMap, BTreeSet};
    let faces: BTreeMap<_, _> = carried.iter().map(|c| (c.face, c)).collect();
    let mut gone: BTreeSet<_> = faces.keys().copied().collect();
    for c in carried {
        let Some(f) = body.face(c.face) else { continue };
        let Surface::Cylinder(side) = f.surface() else {
            continue;
        };
        for u in f.uses() {
            for fin in u.edge().fins() {
                if gone.contains(&fin.face) {
                    continue;
                }
                let Some(corner) = body.face(fin.face) else {
                    continue;
                };
                let Surface::Torus(t) = corner.surface() else {
                    continue;
                };
                if t.major() != t.minor() || t.minor() != side.radius() || t.pole().is_none() {
                    continue;
                }
                let peers: BTreeSet<_> = corner
                    .uses()
                    .flat_map(|u| u.edge().fins())
                    .map(|other| other.face)
                    .filter(|&id| id != fin.face)
                    .collect();
                if peers.len() != 3 || !peers.contains(&c.face) {
                    continue;
                }
                for &cap in &c.supports {
                    if !peers.contains(&cap)
                        || !body
                            .face(cap)
                            .is_some_and(|p| matches!(p.surface(), Surface::Plane(_)))
                    {
                        continue;
                    }
                    let paired = peers.iter().any(|&id| {
                        id != c.face
                            && id != cap
                            && faces.get(&id).is_some_and(|other| other.supports.contains(&cap))
                            && body.face(id).is_some_and(|g| {
                                matches!(g.surface(), Surface::Cylinder(s) if s.radius() == side.radius())
                            })
                    });
                    if paired {
                        gone.insert(fin.face);
                    }
                }
            }
        }
    }
    gone.into_iter().collect()
}

impl Turn {
    pub(crate) fn set_radius(&mut self, face: FaceId, radius: Length) -> Result<(), OffsetError> {
        let c = self
            .carried
            .iter_mut()
            .find(|c| c.face == face && matches!(c.size, AskSize::Radius(_)))
            .ok_or_else(|| unsupported(face, BlendWhy::Chain))?;
        // A changed radius may join a neighbouring equal-size group.
        // Keep the mitre when that happens, including on a later edit.
        c.linked = true;
        c.size = AskSize::Radius(radius);
        Ok(())
    }

    pub(crate) fn apply(
        &self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        apply_turn(
            body,
            &self.carried,
            self.sharp.clone().kind(),
            &[],
            cx,
            |b, cx| step(b, cx).map(Some),
        )
    }

    pub(crate) fn once(
        self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        apply_turn(body, &self.carried, self.sharp.kind(), &[], cx, |b, cx| {
            step(b, cx).map(Some)
        })
    }
}

/// A valid sharp crease is still a failed direct edit. Require the
/// descendants on *both* supports, including after a change of topology.
fn apply_turn<K>(
    body: &Brep,
    carried: &[Carried],
    sharp: Done<K>,
    bridges: &[FaceId],
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let out = rebuild(body, carried, sharp, bridges, cx, step)?;
    for c in carried {
        let mut found = false;
        for id in out.changes.faces.kept(c.face) {
            let Some(face) = out.body.face(id) else {
                continue;
            };
            for support in c.supports {
                let peers = out.changes.faces.kept(support);
                if !face.uses().any(|u| {
                    u.edge()
                        .fins()
                        .any(|n| n.face != id && peers.contains(&n.face))
                }) {
                    return Err(unsupported(c.face, BlendWhy::Supports));
                }
            }
            found = true;
        }
        if !found {
            return Err(unsupported(c.face, BlendWhy::NoEdge));
        }
    }
    Ok(out)
}

/// A flat face has no intrinsic chamfer tag. When named, read a pair
/// of parallel straight rails. The distance from one to the opposite
/// plane divided by the sine of the wedge angle is its setback.
fn bevel(body: &Brep, id: FaceId, picks: &[FaceId]) -> Option<Carried> {
    let f = body.face(id)?;
    if !matches!(f.surface(), Surface::Plane(_)) || f.loops().count() != 1 {
        return None;
    }
    let rails: Vec<_> = f
        .uses()
        .filter_map(|u| {
            let e = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = e.shape()
            else {
                return None;
            };
            let other = e.fins().find(|n| n.face != id)?.face;
            let Surface::Plane(p) = body.face(other)?.surface() else {
                return None;
            };
            let a = e.start().point();
            Some((
                other,
                p.frame(),
                a,
                (e.end().point() - a).normalized()?.as_vec(),
            ))
        })
        .collect();
    let mut result = None;
    for &(a, p, x, u) in &rails {
        if !picks.contains(&a) {
            continue;
        }
        for &(b, q, y, v) in &rails {
            if a == b
                || (picks.contains(&b) && a > b)
                || u.cross(v).length() > scx_local::TANGENT_ANGLE
            {
                continue;
            }
            let n = p.z().as_vec();
            let m = q.z().as_vec();
            let sine = n.cross(m).length();
            if sine <= scx_local::TANGENT_ANGLE {
                continue;
            }
            let left = (x - q.origin()).dot(m).abs() / sine;
            let right = (y - p.origin()).dot(n).abs() / sine;
            let tol = body.resolution().zone().mm();
            if left <= tol || (left - right).abs() > tol {
                continue;
            }
            if result.is_some() {
                return None;
            }
            result = Some(Carried {
                face: id,
                supports: [a, b],
                size: AskSize::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(left))),
                section: Section::Chord,
                route: super::Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            });
        }
    }
    result
}

// A complete upright round between two rims has two planar side rails
// and one return patch at each end. Only take this path for an exact
// selection. A neighbouring patch must not stand in for a missing end.
fn upright(body: &Brep, faces: &[FaceId]) -> Option<(FaceId, [FaceId; 2])> {
    use std::collections::BTreeSet;
    let [_, _, _] = faces else { return None };
    let mut walls = faces.iter().copied().filter(|&id| {
        body.face(id)
            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
    });
    let wall = walls.next()?;
    if walls.next().is_some() {
        return None;
    }
    let adjacent = |id| {
        Some(
            body.face(id)?
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|n| n.face)
                .filter(|&n| n != id)
                .collect::<BTreeSet<_>>(),
        )
    };
    let planar = |&id: &FaceId| {
        body.face(id)
            .is_some_and(|p| matches!(p.surface(), Surface::Plane(_)))
    };
    let sides = adjacent(wall)?;
    if sides.len() != 4 || sides.iter().copied().filter(planar).count() != 2 {
        return None;
    }
    let mut caps = BTreeSet::new();
    for &end in faces.iter().filter(|&&id| id != wall) {
        if !sides.contains(&end)
            || !matches!(
                body.face(end)?.surface(),
                Surface::Torus(_) | Surface::Procedural(_)
            )
        {
            return None;
        }
        let mut planes = adjacent(end)?.into_iter().filter(planar);
        let cap = planes.next()?;
        if planes.next().is_some() || !caps.insert(cap) {
            return None;
        }
    }
    Some((wall, [*caps.first()?, *caps.last()?]))
}

pub(crate) fn heal(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<scx_local::Deleted>, OffsetError> {
    let Some((wall, caps)) = upright(body, faces) else {
        return scx_local::delete_faces(body, faces, cx).map_err(OffsetError::Local);
    };
    let lost = || unsupported(wall, BlendWhy::Supports);
    let mut budget = cx.budget();
    let mut turn = cx
        .metered(&mut budget, |cx| prepare_turn(body, &caps, &[], cx))?
        .ok_or_else(lost)?;
    let mut patches = Vec::new();
    for &cap in &caps {
        let mut ends = turn
            .carried
            .iter()
            .filter(|c| c.supports.contains(&wall) && c.supports.contains(&cap));
        let end = ends.next().ok_or_else(lost)?;
        if ends.next().is_some()
            || !faces.contains(&end.face)
            || end.section != Section::Circle
            || !matches!(end.size, AskSize::Radius(_))
        {
            return Err(lost());
        }
        patches.push(end.face);
    }
    // Both patches have already gone with their rims. The upright
    // now ends on planes and the local heal can extend the side walls.
    turn.carried.retain(|c| !patches.contains(&c.face));
    let mapped = turn.sharp.changes.faces.kept(wall);
    let [pick] = mapped.as_slice() else {
        return Err(lost());
    };
    let deleted = crate::direct::stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(&turn.sharp.body, &[*pick], cx).map_err(OffsetError::Local),
        |d| Some(&d.report),
    )?;
    let sharp = turn.sharp.then(deleted);
    cx.metered(&mut budget, |cx| {
        apply_turn(body, &turn.carried, sharp, &patches, cx, |_, _| Ok(None))
    })
}
