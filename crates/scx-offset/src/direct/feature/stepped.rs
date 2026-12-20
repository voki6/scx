// Written for solidcorex. Apache-2.0.
//! Close a bore whose mouth crosses a step. Each complete section of
//! the missing material is a disk. A partial section is that disk on
//! the material side of the riser. Never carry the old step to the
//! destination: the new rim belongs to the stationary stock.
use super::{
    BooleanOp, Brep, Cx, Done, FaceId, FaceSide, Frame, Length, Moved, OffsetError, Report,
    Surface, construction,
};
use crate::thin::outward_plane;
use scx_brep::{Edge, Face};
use scx_num::{budget::Budget, vector3d::Point3};
use scx_surface::Cylinder;
use std::collections::{BTreeMap, BTreeSet};

const EPS: f64 = 64. * f64::EPSILON;

struct Layer<'a> {
    sides: Vec<Face<'a>>,
    union: bool,
    low: f64,
    high: f64,
}

pub(super) struct Plug<'a> {
    bore: &'a Cylinder,
    pub(super) floor: Option<f64>,
    pub(super) roof: Option<f64>,
    layers: Vec<Layer<'a>>,
}

/// Require a common interior plane between *all* up and down faces.
/// Then no axial line can leave and re-enter the stock. In particular
/// extending the cutter cannot drill a second, unrelated wall.
pub(super) fn read<'a>(
    body: &'a Brep,
    c: &'a Cylinder,
    rims: &[(FaceId, Edge<'_>)],
) -> Option<Plug<'a>> {
    let n = c.frame().z().as_vec();
    let z = |p: Point3| (p - c.frame().origin()).dot(n);
    let zone = body.resolution().zone().mm();

    let mut levels = BTreeMap::new();
    for f in body.faces() {
        match f.surface() {
            Surface::Cylinder(q) if n.cross(q.frame().z().as_vec()).length() <= EPS => {}
            Surface::Plane(_) => {
                let (p, out) = outward_plane(f)?;
                if n.cross(out).length() <= EPS {
                    let up = out.dot(n) > 0.;
                    levels.insert(f.id(), (up, z(p)));
                } else if out.dot(n).abs() > EPS {
                    return None;
                }
            }
            _ => return None,
        }
    }
    if levels.len() < 3 {
        return None;
    }
    let adjacent: BTreeSet<_> = rims.iter().map(|(id, _)| *id).collect();
    let mut mouths: Vec<_> = rims
        .iter()
        .filter_map(|(id, _)| levels.get(id).copied())
        .collect();
    mouths.sort_by(|a, b| a.1.total_cmp(&b.1));
    // At a partially open floor an outward land and the bottom of
    // the cut share a plane, with opposite normals. Keep that depth.
    let mixed = |h: f64| {
        mouths.iter().any(|&(up, x)| up && (x - h).abs() <= zone)
            && mouths.iter().any(|&(up, x)| !up && (x - h).abs() <= zone)
    };
    let disk_end = |h: f64, front: bool| {
        rims.iter().any(|&(id, _)| {
            levels
                .get(&id)
                .is_some_and(|&(up, z)| up == front && (z - h).abs() <= zone)
                && body.face(id).is_some_and(|f| {
                    f.loops().count() == 1
                        && f.uses()
                            .all(|u| rims.iter().any(|(_, e)| e.id() == u.edge().id()))
                })
        })
    };
    let floor = Some(mouths.first()?.1).filter(|&h| mixed(h) || disk_end(h, true));
    let roof = Some(mouths.last()?.1).filter(|&h| mixed(h) || disk_end(h, false));
    let mut bottom = f64::NEG_INFINITY;
    let mut top = f64::INFINITY;
    for (id, (up, h)) in &mut levels {
        if adjacent.contains(id) {
            if floor.is_some_and(|x| (x - *h).abs() <= zone) {
                *up = false;
            }
            if roof.is_some_and(|x| (x - *h).abs() <= zone) {
                *up = true;
            }
        }
        if *up {
            top = top.min(*h);
        } else {
            bottom = bottom.max(*h);
        }
    }
    if top - bottom <= zone {
        return None;
    }
    let mut heights: Vec<_> = mouths.into_iter().map(|(_, z)| z).collect();
    heights.dedup_by(|a, b| (*a - *b).abs() <= zone);
    if heights.len() < 2 || *heights.first()? > bottom + zone || *heights.last()? < top - zone {
        return None;
    }
    let mut walls = Vec::new();
    for &(id, e) in rims {
        if levels.contains_key(&id) {
            continue;
        }
        let (p, q) = (e.start().point(), e.end().point());
        if (p - q).cross(n).length() > zone {
            return None;
        }
        let (a, b) = (z(p), z(q));
        if ![a, b]
            .iter()
            .all(|t| heights.iter().any(|h| (t - h).abs() <= zone))
        {
            return None;
        }
        walls.push((body.face(id)?, a.min(b), a.max(b), p));
    }
    let mut layers = Vec::new();
    let bounds = body.bounding_box()?;
    for &[low, high] in heights.array_windows::<2>() {
        let mut sides: Vec<Face<'_>> = Vec::new();
        let mut crossings = Vec::new();
        for &(side, a, b, point) in &walls {
            if low < a - zone || high > b + zone {
                continue;
            }
            let i = sides
                .iter()
                .position(|g| {
                    g.id() == side.id()
                        || scx_surface::same_surface(
                            g.surface(),
                            side.surface(),
                            &bounds,
                            body.resolution(),
                        )
                })
                .unwrap_or(sides.len());
            if let Some(&prior) = sides.get(i) {
                if !same_side(prior, side)? {
                    return None;
                }
            } else {
                sides.push(side);
            }
            if sides.len() > 2 {
                return None;
            }
            crossings.push((i, point));
        }
        // On a convex corner each exposed ruling lies on the material
        // side of the other support. On a reentrant one it lies outside.
        // Require agreement at every crossing before extending either.
        let union = match sides.as_slice() {
            [] => false,
            [_] if crossings.len() == 2 => false,
            [first, second] if matches!(crossings.len(), 2 | 4) => {
                let mut sense = None;
                for (i, p) in crossings {
                    let other = if i == 0 { *second } else { *first };
                    let d = distance(other, p)?;
                    if d.abs() <= zone || sense.replace(d > 0.).is_some_and(|old| old != (d > 0.)) {
                        return None;
                    }
                }
                sense?
            }
            _ => return None,
        };
        layers.push(Layer {
            sides,
            union,
            low,
            high,
        });
    }
    Some(Plug {
        bore: c,
        layers,
        floor,
        roof,
    })
}

// Geometric coincidence alone does not imply the same material side.
fn same_side(a: Face<'_>, b: Face<'_>) -> Option<bool> {
    match (a.surface(), b.surface()) {
        (Surface::Cylinder(c), Surface::Cylinder(d)) => Some(inward(a, c) == inward(b, d)),
        _ => Some(outward_plane(a)?.1.dot(outward_plane(b)?.1) > 0.),
    }
}

fn inward(side: Face<'_>, c: &Cylinder) -> bool {
    side.shell(FaceSide::Front).region().is_solid() == (c.sense().sign() > 0.)
}

fn distance(side: Face<'_>, point: Point3) -> Option<f64> {
    if let Surface::Cylinder(c) = side.surface() {
        let d = (point - c.frame().origin())
            .cross(c.frame().z().as_vec())
            .length()
            - c.radius().mm();
        let hole = inward(side, c);
        Some(if hole { -d } else { d })
    } else {
        let (p, out) = outward_plane(side)?;
        Some((point - p).dot(out))
    }
}

fn combine(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    super::super::stage(
        cx,
        budget,
        |cx| crate::shell::solid_boolean(a, b, op, cx).map_err(OffsetError::Boolean),
        |d| Some(&d.report),
    )
    .map(Done::kind)
}

impl Plug<'_> {
    fn disk(&self, lo: f64, hi: f64, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
        let f = self.bore.frame();
        let n = f.z().as_vec();
        let frame =
            Frame::new(f.origin() + n * lo, n, f.x().as_vec()).ok_or(OffsetError::NoSolid)?;
        Ok(
            scx_make::cylinder(&frame, self.bore.radius(), Length::from_mm(hi - lo), cx)
                .map_err(|e| construction(&e))?
                .body,
        )
    }

    fn mask(
        &self,
        side: Face<'_>,
        layer: &Layer<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, BooleanOp), OffsetError> {
        let f = self.bore.frame();
        let n = f.z().as_vec();
        let r = self.bore.radius().mm();
        let start = f.origin() + n * (layer.low - r);
        let height = Length::from_mm(layer.high - layer.low + 2. * r);
        if let Surface::Cylinder(c) = side.surface() {
            let q = c.frame().origin();
            let axis = Frame::new(q + n * (start - q).dot(n), n, f.x().as_vec())
                .ok_or(OffsetError::NoSolid)?;
            let hole = inward(side, c);
            let mask = scx_make::cylinder(&axis, c.radius(), height, cx)
                .map_err(|e| construction(&e))?
                .body;
            Ok((
                mask,
                if hole {
                    BooleanOp::Subtract
                } else {
                    BooleanOp::Intersect
                },
            ))
        } else {
            let (p, out) = outward_plane(side).ok_or(OffsetError::NoSolid)?;
            let inside = -out;
            let at = start + inside * (p - start).dot(inside) - n.cross(inside) * (2. * r);
            let axis = Frame::new(at, n, inside).ok_or(OffsetError::NoSolid)?;
            let span = Length::from_mm(4. * r);
            let mask = scx_make::block(&axis, [span, span, height], cx)
                .map_err(|e| construction(&e))?
                .body;
            Ok((mask, BooleanOp::Intersect))
        }
    }

    pub(super) fn fill(&self, b: &Brep, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        let mut budget = cx.budget();
        let mut plug: Option<Brep> = None;
        let mut report: Report<Moved> = Report::empty(0);
        for layer in &self.layers {
            let disk = cx.metered(&mut budget, |cx| self.disk(layer.low, layer.high, cx))?;
            let mut section: Option<Brep> = None;
            for &side in &layer.sides {
                let (mask, op) = cx.metered(&mut budget, |cx| self.mask(side, layer, cx))?;
                let src = if layer.union {
                    &disk
                } else {
                    section.as_ref().unwrap_or(&disk)
                };
                let clipped = combine(src, &mask, op, cx, &mut budget)?;
                report.extend(clipped.report);
                section = Some(
                    if layer.union
                        && let Some(part) = section
                    {
                        let joined =
                            combine(&part, &clipped.body, BooleanOp::Union, cx, &mut budget)?;
                        report.extend(joined.report);
                        joined.body
                    } else {
                        clipped.body
                    },
                );
            }
            let piece = section.unwrap_or(disk);
            plug = Some(if let Some(prev) = plug {
                let joined = combine(&prev, &piece, BooleanOp::Union, cx, &mut budget)?;
                report.extend(joined.report);
                joined.body
            } else {
                piece
            });
        }
        let mut base = combine(
            b,
            &plug.ok_or(OffsetError::NoSolid)?,
            BooleanOp::Union,
            cx,
            &mut budget,
        )?;
        base.report = report.then(base.report);
        Ok(base)
    }
}
