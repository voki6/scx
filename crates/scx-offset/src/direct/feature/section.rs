// Written for solidcorex. Apache-2.0.
//! Move the circular through cuts in the section of a straight prism.
use super::{
    BTreeSet, Brep, Cx, Done, FaceId, FaceSide, Frame, Length, Moved, OffsetError, Origin, Report,
    Surface, Vec3,
};
use scx_num::{frame::Sense, vector2d::Point2, vector3d::Point3};
use scx_planar::{Region, RegionBooleanError, Segment, Which};

pub(super) enum Plan {
    Contact,
    Inside,
    Outside,
    Cut(Section),
}
pub(super) struct Section {
    caps: [FaceId; 2],
    sides: Vec<Side>,
    bore_ids: Vec<FaceId>,
    frame: Frame,
    h: f64,
    outline: Vec<Segment>,
    tools: Vec<Segment>,
}

/// The pieces of one straight side, in order along its supporting line.
/// A notch can divide one old piece or unite several old pieces. Only
/// transfer a face to intervals where some of its material remains.
struct Side {
    start: Point2,
    along: scx_num::vector2d::Vec2,
    spans: Vec<(f64, f64, FaceId)>,
}

impl Side {
    fn parents(&self, piece: &Segment, zone: f64) -> impl Iterator<Item = FaceId> + '_ {
        let a = (piece.start() - self.start).dot(self.along);
        let b = (piece.end() - self.start).dot(self.along);
        let (lo, hi) = (a.min(b) + zone, a.max(b) - zone);
        let skip = self.spans.partition_point(|&(_, end, _)| end <= lo);
        self.spans
            .iter()
            .skip(skip)
            .take_while(move |&&(begin, _, _)| begin < hi)
            .map(|&(_, _, id)| id)
    }
}

/// A second gesture can start after a through hole has cut the side
/// into coplanar pieces. Each notch must have two coplanar
/// flanks, whether it moves or stays put.
pub(super) fn restore(body: &Brep, ids: &[FaceId], v: Vec3) -> Option<Plan> {
    let (_, wall) = super::bore(body, *ids.first()?)?;
    let n = wall.frame().z().as_vec();
    let eps = 64. * f64::EPSILON;
    if n.dot(v).abs() > super::axial_slack(body, ids, v) {
        return None;
    }
    let caps = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().cross(n).length() <= eps => Some(f.id()),
            _ => None,
        })
        .collect();
    let mut picked = ids.to_vec();
    picked.sort_unstable();
    read_prism(body, &picked, &caps, v, true)
}

/// A single prism. Each cap has a polygonal outside boundary and
/// one complete circular rim per bore. Every wall spans both caps.
pub(super) fn read(
    body: &Brep,
    picked: &[FaceId],
    supports: &BTreeSet<FaceId>,
    v: Vec3,
) -> Option<Plan> {
    read_prism(body, picked, supports, v, false)
}

fn read_prism(
    body: &Brep,
    picked: &[FaceId],
    supports: &BTreeSet<FaceId>,
    v: Vec3,
    restore: bool,
) -> Option<Plan> {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    if supports.len() != 2
        || body.lumps().count() != 1
        || body.vertices().any(|a| a.edges().next().is_none())
    {
        return None;
    }
    let mut caps = supports.iter();
    let base = body.face(*caps.next()?)?;
    let top = body.face(*caps.next()?)?;
    let Surface::Plane(a) = base.surface() else {
        return None;
    };
    let Surface::Plane(b) = top.surface() else {
        return None;
    };
    let frame = *a.frame();
    let n = frame.z().as_vec();
    let o = frame.origin();
    let h = (b.frame().origin() - o).dot(n);
    let eps = 64. * f64::EPSILON;
    let zone = body.resolution().zone().mm();
    let reach = body.bounding_box()?.max_dimension().max(o.max_dimension()) + v.length();
    if h.abs() <= zone || eps * reach > zone || n.cross(b.frame().z().as_vec()).length() > eps {
        return None;
    }
    let mut sides = BTreeSet::new();
    let mut bores = Vec::new();
    let mut notches = BTreeSet::new();
    for f in body.faces() {
        if f.shell(FaceSide::Front).region().is_solid()
            == f.shell(FaceSide::Back).region().is_solid()
            || f.rim_accuracy().is_some()
        {
            return None;
        }
        if supports.contains(&f.id()) {
            if picked.binary_search(&f.id()).is_ok() {
                return None;
            }
            continue;
        }
        let moves = picked.binary_search(&f.id()).is_ok();
        match f.surface() {
            Surface::Cylinder(c)
                if c.frame().z().as_vec().cross(n).length() <= eps
                    && super::bore(body, f.id()).is_some() =>
            {
                let centre = if moves {
                    c.frame().origin() + v
                } else {
                    c.frame().origin()
                };
                bores.push((f.id(), centre, c.radius().mm(), moves));
            }
            Surface::Plane(p) if !moves && p.frame().z().as_vec().dot(n).abs() <= eps => {
                sides.insert(f.id());
            }
            _ => return None,
        }
        let mut rims = [0, 0];
        if f.loops().len() != 1 || f.uses().count() != 4 {
            return None;
        }
        for u in f.uses() {
            let e = u.edge();
            if e.fins().len() != 2 {
                return None;
            }
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                return None;
            };
            if let Some(cap) = e.fins().find(|fin| supports.contains(&fin.face)) {
                if cap.face == top.id() {
                    rims[1] += 1;
                } else {
                    rims[0] += 1;
                }
                match (f.surface(), curve) {
                    (Surface::Cylinder(_), Curve::Circle(_)) if e.start().id() == e.end().id() => {}
                    (Surface::Cylinder(_), Curve::Circle(_)) => {
                        notches.insert(f.id());
                    }
                    (Surface::Plane(_), Curve::Line(_)) => {}
                    _ => return None,
                }
            } else if !matches!(curve, Curve::Line(_))
                || (e.end().point() - e.start().point()).cross(n).length() > zone
            {
                return None;
            }
        }
        if rims != [1, 1] {
            return None;
        }
    }
    if (restore && notches.is_empty())
        || bores.is_empty()
        || [base, top]
            .iter()
            .any(|f| f.loops().len() + notches.len() != bores.len() + 1)
    {
        return None;
    }
    if !notches.is_empty()
        && bores.iter().enumerate().any(|(i, &(_, p, r, moving))| {
            moving
                && bores
                    .iter()
                    .skip(i + 1)
                    .any(|&(_, q, s, other)| other && (q - p).cross(n).length() <= r + s + zone)
        })
    {
        return None;
    }
    // Moving circles remain mutually disjoint. A collision with a
    // fixed hole needs the full feature operation.
    for &(_, p, r, _) in bores.iter().filter(|b| b.3) {
        if bores
            .iter()
            .any(|&(_, q, s, moving)| !moving && (q - p).cross(n).length() <= r + s + zone)
        {
            return None;
        }
    }
    let xy = |q: Point3| {
        Point2::new(
            (q - o).dot(frame.x().as_vec()),
            (q - o).dot(frame.y().as_vec()),
        )
    };
    let lp = base
        .loops()
        .find(|l| l.record().is_outer(base.surface()) == Some(true))?;
    let mut ids = Vec::new();
    let mut outline = Vec::new();
    let mut gaps = vec![(f64::INFINITY, 0_usize); bores.len()];
    let rounding = eps * reach;
    let mut rim = lp
        .uses()
        .map(|u| {
            Some((
                u.edge().fins().find(|f| f.face != base.id())?.face,
                u.start().point(),
                u.end().point(),
            ))
        })
        .collect::<Option<Vec<_>>>()?;
    let mut past = None;
    if !notches.is_empty() {
        // Start on a full corner, so no joined run wraps around.
        let mut last = rim.last()?.0;
        let first = rim.iter().position(|&(id, _, _)| {
            let ok = sides.contains(&id) && sides.contains(&last);
            last = id;
            ok
        })?;
        rim.rotate_left(first);
    }
    let mut spans: Vec<Vec<(FaceId, Point3, Point3)>> = Vec::new();
    let mut used = BTreeSet::new();
    for (id, a, b) in rim {
        if notches.contains(&id) {
            if !used.insert(id) {
                return None;
            }
            if past.is_some() {
                return None;
            }
            past = Some((a, b));
        } else if let Some((from, to)) = past.take() {
            let group = spans.last_mut()?;
            let &(first, start, _) = group.first()?;
            let &(_, _, end) = group.last()?;
            let old = body.face(first)?;
            let new = body.face(id)?;
            let (Surface::Plane(p), Surface::Plane(q)) = (old.surface(), new.surface()) else {
                return None;
            };
            let v = p.frame().z().as_vec();
            if (a - p.frame().origin()).dot(v).abs() > eps * reach
                || (b - p.frame().origin()).dot(v).abs() > eps * reach
                || (from - q.frame().origin())
                    .dot(q.frame().z().as_vec())
                    .abs()
                    > eps * reach
                || (end - start).dot(to - from) <= 0.
                || (end - start).dot(b - a) <= 0.
                || !sides.remove(&id)
            {
                return None;
            }
            group.push((id, a, b));
        } else {
            spans.push(vec![(id, a, b)]);
        }
    }
    if past.is_some() || used != notches {
        return None;
    }
    for group in spans {
        let &(id, start, _) = group.first()?;
        let &(_, _, end) = group.last()?;
        if !sides.remove(&id) {
            return None;
        }
        let f = body.face(id)?;
        let Surface::Plane(p) = f.surface() else {
            return None;
        };
        let z = p.frame().z().as_vec();
        let outward = if f.shell(FaceSide::Front).region().is_solid() {
            -z
        } else {
            z
        };
        let gap = |q: Point3| (p.frame().origin() - q).dot(outward);
        // Convex blank. A disk crossing two sides can cut off a
        // corner. Leave all multi-piece cases to the solid Boolean.
        if lp.uses().any(|a| gap(a.start().point()) < -zone) {
            return None;
        }
        for ((nearest, hits), &(_, centre, r, _)) in gaps.iter_mut().zip(&bores) {
            let g = gap(centre);
            if g <= r + zone + rounding {
                *nearest = nearest.min(g);
                *hits += 1;
            }
        }
        let start = xy(start);
        let end = xy(end);
        let along = (end - start).normalized()?.as_vec();
        let mut spans = Vec::with_capacity(group.len());
        let mut last = None;
        for (old, a, b) in group {
            let from = (xy(a) - start).dot(along);
            let to = (xy(b) - start).dot(along);
            if to - from <= zone || last.is_some_and(|x| from <= x) {
                return None;
            }
            spans.push((from, to, old));
            last = Some(to);
        }
        ids.push(Side {
            start,
            along,
            spans,
        });
        outline.push(Segment::line(start, end));
    }
    if !sides.is_empty() {
        return None;
    }
    let mut opened = false;
    let mut outside = BTreeSet::new();
    for (&(wall, _, r, moves), (g, hits)) in bores.iter().zip(gaps) {
        if !moves && notches.contains(&wall) != (hits != 0) {
            return None;
        }
        // Once a disk clears any supporting half-space it is outside
        // the convex blank, even across the extension of a bevel.
        if moves && g <= -r + rounding {
            outside.insert(wall);
        } else if hits > 1 {
            return None;
        } else if hits == 1 {
            if (g.abs() - r).abs() <= zone + rounding {
                return Some(Plan::Contact);
            }
            if g.abs() >= r {
                return None;
            }
            opened = true;
        }
    }
    if notches.is_empty() && !opened {
        if outside.is_empty() {
            return Some(Plan::Inside);
        }
        if outside.len() == picked.len() {
            return Some(Plan::Outside);
        }
    }
    let (bore_ids, tools) = bores
        .into_iter()
        .filter(|b| !outside.contains(&b.0))
        .map(|(id, centre, r, _)| (id, Segment::circle(xy(centre), r, Sense::Forward)))
        .unzip();
    let caps = if h > 0. {
        [base.id(), top.id()]
    } else {
        [top.id(), base.id()]
    };
    Some(Plan::Cut(Section {
        caps,
        sides: ids,
        bore_ids,
        frame,
        h,
        outline,
        tools,
    }))
}

impl Section {
    pub(super) fn cut(
        self,
        body: &Brep,
        picked: &[FaceId],
        cx: &mut Cx<'_>,
    ) -> Result<Done<Moved>, OffsetError> {
        let refuse = || super::super::topology(picked);
        let res = body.resolution();
        let stock = Region::new(self.outline, vec![], res).map_err(|_| refuse())?;
        let holes = self
            .tools
            .into_iter()
            .map(|s| Region::new(vec![s], vec![], res))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|_| refuse())?;
        let tools: Vec<_> = holes.iter().collect();
        let mut budget = cx.budget();
        let result = scx_planar::boolean_with_sources(
            &[&stock],
            &tools,
            scx_planar::RegionOp::Subtract,
            res,
            &mut budget,
            cx.stop,
        );
        cx.scratch.note_charged(budget.used());
        let pieces = result.map_err(|e| match e {
            RegionBooleanError::Stopped => OffsetError::Stopped,
            RegionBooleanError::Exhausted(_) => OffsetError::Exhausted,
            _ => refuse(),
        })?;
        let [piece] = pieces.as_slice() else {
            return Err(refuse());
        };
        if !piece.region.pinches().is_empty() {
            return Err(refuse());
        }
        let sources = piece.sources.as_ref().ok_or_else(refuse)?;
        let span = scx_make::Span::new(
            Length::from_mm(self.h.min(0.)),
            Length::from_mm(self.h.max(0.)),
        );
        let (mut draft, faces) = cx
            .metered(&mut budget, |cx| {
                scx_make::extrude_in(body.edit_empty(), &piece.region, &self.frame, span, cx)
            })
            .map_err(|e| super::construction(&e))?;
        let mut derive = |new_face: FaceId, old_face: FaceId| {
            draft
                .derive(new_face, Origin::Face(old_face))
                .map_err(|e| OffsetError::Defect(crate::OffsetDefect::Lineage(e)))
        };
        derive(faces.start, self.caps[0])?;
        derive(faces.end, self.caps[1])?;
        if sources.holes.len() + 1 != faces.walls.len() {
            return Err(refuse());
        }
        // Sources follow the oriented loops. The maker indexes the
        // walls in the order supplied before Region turned each loop.
        let reversed = core::iter::once(piece.region.outer_reversed())
            .chain(piece.region.holes_reversed().iter().copied());
        let loops = core::iter::once(&sources.outer)
            .chain(&sources.holes)
            .zip(reversed);
        let shapes = core::iter::once(piece.region.outer()).chain(piece.region.holes());
        for (((lp, turned), shape), walls) in loops.zip(shapes).zip(&faces.walls) {
            if lp.len() != walls.len() || lp.len() != shape.segments().len() {
                return Err(refuse());
            }
            let mut segments = lp.iter().zip(shape.segments());
            for &id in walls {
                let (segs, segment) = if turned {
                    segments.next_back()
                } else {
                    segments.next()
                }
                .ok_or_else(refuse)?;
                if segs.is_empty() {
                    return Err(refuse());
                }
                for s in segs {
                    if s.operand == Which::B {
                        derive(id, *self.bore_ids.get(s.region).ok_or_else(refuse)?)?;
                    } else {
                        for old in self
                            .sides
                            .get(s.segment)
                            .ok_or_else(refuse)?
                            .parents(segment, res.zone().mm())
                        {
                            derive(id, old)?;
                        }
                    }
                }
            }
        }
        let (shape, changes) = draft
            .finish(cx.doc)
            .map_err(|u| OffsetError::Defect(crate::OffsetDefect::Finish(u.cause)))?;
        cx.metered(&mut budget, |cx| crate::join::gate(&shape, cx))?;
        Ok(Done::new(shape, changes, Report::empty(0)))
    }
}
