// Written for solidcorex. Apache-2.0.
//! Move a rounded end without healing and rolling it again.
//!
//! Find two transverse cuts in a region containing only straight rulings.
//! Below the first cut nothing moves. Above the second, translate rigidly.
//! In between, stretch along the rulings by a positive factor. This is a
//! homeomorphism of space. No other boundary may enter this band.

use super::{BTreeSet, Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface, Vec3};
use crate::OffsetDefect;
use scx_brep::{EdgeId, EdgeShape, FaceSide, op::Report};
use scx_curve::Curve;
use scx_local::blend::{Identified, Recognised};
use scx_num::extent1d::Extent1d;
use std::collections::BTreeMap;

const ANGLE: f64 = 64. * f64::EPSILON;

struct Band {
    moving: BTreeSet<FaceId>,
    walls: BTreeSet<FaceId>,
    trims: BTreeMap<EdgeId, Extent1d>,
    delta: Vec3,
}

fn wall(s: &Surface, n: Vec3) -> bool {
    match s {
        Surface::Plane(p) => p.frame().z().as_vec().dot(n).abs() <= ANGLE,
        Surface::Cylinder(c) => c.frame().z().as_vec().cross(n).length() <= ANGLE,
        _ => false,
    }
}

fn band(b: &Brep, moving: BTreeSet<FaceId>, n: Vec3, distance: f64) -> Option<Band> {
    let delta = n * distance;
    let zone = b.resolution().zone().mm();
    let mut edges = BTreeSet::new();
    let mut vertices = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let mut low = f64::INFINITY;
    for &id in &moving {
        let f = b.face(id)?;
        for p in f.bounding_box()?.corners() {
            low = low.min(p.to_vec().dot(n));
        }
        for u in f.uses() {
            let e = u.edge();
            edges.insert(e.id());
            vertices.extend(e.ends());
            walls.extend(e.fins().map(|a| a.face).filter(|id| !moving.contains(id)));
        }
    }
    let cut = low + distance.min(0.) - zone;
    let mut trims = BTreeMap::new();
    for f in b.faces() {
        if moving.contains(&f.id()) {
            continue;
        }
        if !walls.contains(&f.id()) {
            if f.bounding_box()?
                .corners()
                .iter()
                .any(|p| p.to_vec().dot(n) >= cut)
            {
                return None;
            }
            continue;
        }
        if !wall(f.surface(), n) {
            return None;
        }
        for u in f.uses() {
            let e = u.edge();
            if edges.contains(&e.id()) || trims.contains_key(&e.id()) {
                continue;
            }
            let [a, z] = e.ends().map(|v| vertices.contains(&v));
            if !a && !z {
                if e.bounding_box()?
                    .corners()
                    .iter()
                    .any(|p| p.to_vec().dot(n) >= cut)
                {
                    return None;
                }
                continue;
            }
            let EdgeShape::Curve {
                curve: Curve::Line(l),
                interval,
            } = e.shape()
            else {
                return None;
            };
            let v = l.direction();
            let fixed = if a { e.end() } else { e.start() };
            if a == z
                || e.geometry().accuracy.is_some()
                || v.cross(n).length() > ANGLE * v.length()
                || fixed
                    .bounding_box()?
                    .corners()
                    .iter()
                    .any(|p| p.to_vec().dot(n) >= cut)
            {
                return None;
            }
            let shift = v.dot(delta) / v.length_squared();
            let range = Extent1d::new(
                interval.min() + if a { shift } else { 0. },
                interval.max() + if z { shift } else { 0. },
            )?;
            trims.insert(e.id(), range);
        }
    }
    (!trims.is_empty()).then_some(Band {
        moving,
        walls,
        trims,
        delta,
    })
}

pub(super) fn slide(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let [id] = ids else { return Ok(None) };
    let Some(f) = b.face(*id) else {
        return Ok(None);
    };
    let Surface::Plane(p) = f.surface() else {
        return Ok(None);
    };
    let side = match (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return Ok(None),
    };
    let n = p.frame().z().as_vec() * side;
    let distance = match request {
        Request::Motion(Motion::Offset(d)) => d.mm(),
        Request::Motion(Motion::Translate(v)) if v.cross(n).length() <= ANGLE * v.length() => {
            v.dot(n)
        }
        Request::Supports([(_, Surface::Plane(q))])
            if (q.frame().z().as_vec() - p.frame().z().as_vec()).length() <= ANGLE =>
        {
            (q.frame().origin() - p.frame().origin()).dot(n)
        }
        _ => return Ok(None),
    };
    if !distance.is_finite()
        || distance == 0.
        || ANGLE * distance.abs() > b.resolution().zone().mm()
    {
        return Ok(None);
    }
    let mut moving = BTreeSet::from([*id]);
    let near = f
        .uses()
        .flat_map(|u| u.edge().fins().map(|a| a.face))
        .collect::<BTreeSet<_>>();
    for &other in &near {
        if moving.contains(&other) {
            continue;
        }
        let Some(g) = b.face(other) else {
            return Ok(None);
        };
        if wall(g.surface(), n) {
            continue;
        }
        if chamfers.contains(&other) {
            moving.insert(other);
            continue;
        }
        let Recognised::Found(chain) =
            scx_local::blend::identify(b, other, cx).map_err(OffsetError::Local)?
        else {
            return Ok(None);
        };
        if matches!(chain.how(), Identified::Sampled) {
            return Ok(None);
        }
        for ((&member, rails), r) in chain
            .faces()
            .iter()
            .zip(chain.supports())
            .zip(chain.circles())
        {
            if !near.contains(&member) || !rails.contains(id) || r.is_none() {
                return Ok(None);
            }
            moving.insert(member);
        }
    }
    if moving.len() == 1 {
        return Ok(None);
    }
    let Some(plan) = band(b, moving, n, distance) else {
        return Ok(None);
    };
    plan.apply(b, cx).map(Some)
}

impl Band {
    fn apply(self, b: &Brep, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        let work = (self.trims.len() + self.moving.len() + self.walls.len()) as u64;
        cx.budget()
            .charge(work)
            .map_err(|_| OffsetError::Exhausted)?;
        cx.scratch.note_charged(work);
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        let mut d = b.edit();
        d.translate_patch(&self.moving, self.delta, cx.doc)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Transform(e)))?;
        let absent = || OffsetError::Defect(OffsetDefect::Geometry);
        for (id, new) in self.trims {
            let EdgeShape::Curve { interval, .. } = &mut d.edge_mut(id).ok_or_else(absent)?.shape
            else {
                return Err(absent());
            };
            *interval = new;
        }
        for id in self.walls {
            if cx.stop.is_set() {
                return Err(OffsetError::Stopped);
            }
            let f = b.face(id).ok_or_else(absent)?;
            let paths = f
                .record()
                .loops
                .iter()
                .map(|lp| lp.uses.iter().map(|u| (u.edge, u.sense)).collect())
                .collect::<Vec<_>>();
            let loops = d
                .exact_loops(f.surface(), &paths, cx.doc)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
            d.edit_face(id, |r| r.loops = loops).ok_or_else(absent)?;
        }
        let finished = if b.sides_hold() {
            d.finish_sides_carried(cx.doc, &[b])
        } else {
            d.finish(cx.doc)
        };
        let (body, changes) =
            finished.map_err(|u| OffsetError::Defect(OffsetDefect::Finish(u.cause)))?;
        Ok(Done::new(body, changes, Report::empty(work)))
    }
}
