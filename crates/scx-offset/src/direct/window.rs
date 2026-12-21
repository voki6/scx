// Written for solidcorex. Apache-2.0.
//! Isolated circular windows between a plane and an inward sphere.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use scx_brep::{EdgeGeom, EdgeShape, FaceSide, Origin, Origins, VertexRecord, op::Report};
use scx_num::error::ErrorKind;
use scx_num::{
    budget::Budget,
    cert::{Basis, Cert, Claim, Method, Reads, Recorded},
    frame::Sense,
    units::Accuracy,
};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::Closed;
use std::collections::{BTreeMap, BTreeSet};

struct Window {
    plane: FaceId,
    other: FaceId,
    flat: usize,
    rim: Mouth,
}

enum Mouth {
    Inner(usize, Rim),
    Cap(BTreeSet<scx_brep::EdgeId>),
}

/// A moving sphere with a single oblique rim needs that rim as a
/// parallel so the local solver can bound the new loop.
fn skew_cap(b: &Brep, sphere: scx_brep::Face<'_>, plane: FaceId) -> bool {
    let Surface::Sphere(s) = sphere.surface() else {
        return false;
    };
    let mut neighbours = sphere
        .uses()
        .flat_map(|u| u.edge().fins())
        .map(|w| w.face)
        .filter(|&f| f != plane && f != sphere.id());
    let Some(wall) = neighbours.next() else {
        return false;
    };
    let Some(Surface::Plane(p)) = b.face(wall).map(scx_brep::Face::surface) else {
        return false;
    };
    neighbours.all(|f| f == wall)
        && p.frame()
            .z()
            .as_vec()
            .cross(s.frame().z().as_vec())
            .length()
            > f64::EPSILON.sqrt()
}

/// Return the corresponding hole index only for a free closed edge.
/// A meridian attached to its vertex needs a new cap instead.
fn inner(sphere: scx_brep::Face<'_>, edge: scx_brep::Edge<'_>) -> Option<usize> {
    if edge.start().id() != edge.end().id() || edge.start().edges().any(|e| e.id() != edge.id()) {
        return None;
    }
    sphere.loops().enumerate().position(|(j, l)| {
        l.len() == 1
            && l.uses().any(|u| u.edge().id() == edge.id())
            && (j != 0 || l.record().is_outer(sphere.surface()) == Some(false))
    })
}

/// Retrim on approach to, and departure from, material-side contact.
/// A near window represents contact within tolerance. Reconstruct
/// its intersection from the new supports when the gap changes.
fn closing(b: &Brep, ids: &[FaceId], request: Request<'_>) -> Option<Vec<Window>> {
    let zone = b.resolution().zone().mm();
    let mut holes = Vec::new();
    let mut lookup = None;
    // A window can be part of the outer loop of a periodic face.
    // Read its full circle on the plane, including arcs split by the seam.
    let mut planes = BTreeSet::new();
    for &id in ids {
        let f = b.face(id)?;
        match f.surface() {
            Surface::Plane(_) if f.loops().len() > 1 => {
                planes.insert(id);
            }
            Surface::Sphere(_) => {
                for u in f.uses() {
                    for w in u.edge().fins().filter(|w| w.face != id) {
                        if matches!(b.face(w.face)?.surface(), Surface::Plane(_)) {
                            planes.insert(w.face);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    for id in planes {
        let face = b.face(id)?;
        for (i, lp) in face.loops().enumerate().skip(1) {
            let edge = lp.uses().next()?.edge();
            let Some(fin) = edge.fins().find(|u| u.face != id) else {
                continue;
            };
            let other = b.face(fin.face)?;
            let Surface::Sphere(s) = other.surface() else {
                continue;
            };
            if other.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.)
                || !lp.uses().all(|u| {
                    let e = u.edge();
                    matches!(
                        e.shape(),
                        EdgeShape::Curve {
                            curve: scx_curve::Curve::Circle(_),
                            ..
                        }
                    ) && e.fins().len() == 2
                        && e.fins().any(|x| x.face == other.id())
                })
            {
                continue;
            }
            let (p, n) = crate::thin::outward_plane(face)?;
            let centre = s.frame().origin();
            let radius = s.radius().mm();
            let before = (p - centre).dot(n);
            if before <= zone {
                continue;
            }
            let (mut q, mut m, mut c, mut r) = (p, n, centre, radius);
            let picked = lookup.get_or_insert_with(|| {
                ids.iter()
                    .enumerate()
                    .map(|(i, &id)| (id, i))
                    .collect::<BTreeMap<_, _>>()
            });
            let plane_moves = picked.contains_key(&id);
            let sphere_moves = picked.contains_key(&fin.face);
            if !plane_moves && !sphere_moves {
                continue;
            }
            match request {
                Request::Supports(with) => {
                    if let Some(&i) = picked.get(&face.id()) {
                        let (key, Surface::Plane(a)) = with.get(i)? else {
                            return None;
                        };
                        if *key != face.id() {
                            return None;
                        }
                        q = a.frame().origin();
                        m = a.frame().z().as_vec();
                        if m.dot(n) < 0. {
                            m = -m;
                        }
                    }
                    if let Some(&i) = picked.get(&other.id()) {
                        let (key, Surface::Sphere(a)) = with.get(i)? else {
                            return None;
                        };
                        if *key != other.id() {
                            return None;
                        }
                        c = a.frame().origin();
                        r = a.radius().mm();
                    }
                }
                Request::Motion(Motion::Offset(d)) => {
                    if plane_moves {
                        q = p + n * d.mm();
                    }
                    if sphere_moves {
                        r -= d.mm();
                    }
                }
                Request::Motion(by) => {
                    if plane_moves && sphere_moves {
                        continue;
                    }
                    let a = super::rigid(by)?;
                    if plane_moves {
                        (q, m) = a.apply_line(p, n);
                    } else {
                        c = a.apply(centre);
                    }
                }
            }
            let h = (q - c).dot(m);
            if !h.is_finite()
                || !r.is_finite()
                || r <= zone
                || m.dot(n) <= f64::EPSILON.sqrt()
                || h <= zone
                || (h < r - zone && before < radius - zone)
            {
                continue;
            }
            let rim = if lp.len() == 1
                && let Some(j) = inner(other, edge)
                && !(sphere_moves && skew_cap(b, other, id))
            {
                Mouth::Inner(j, (edge.id(), edge.start().id()))
            } else {
                Mouth::Cap(lp.uses().map(|u| u.edge().id()).collect())
            };
            holes.push(Window {
                plane: id,
                other: other.id(),
                flat: i,
                rim,
            });
        }
    }
    (!holes.is_empty()).then_some(holes)
}

fn tick(cx: &mut Cx<'_>, budget: &mut Budget) -> Result<(), OffsetError> {
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    cx.scratch.note_charged(1);
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

type Pair = (FaceId, FaceId);
type Rim = (scx_brep::EdgeId, scx_brep::VertexId);

fn ring(
    body: &Brep,
    draft: &mut scx_brep::Draft,
    by_face: &mut BTreeMap<FaceId, Vec<scx_brep::LoopRecord>>,
    (flat, round): Pair,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Rim>, OffsetError> {
    let invalid = || super::topology(&[flat, round]);
    let a = body.face(flat).ok_or_else(invalid)?;
    let b = body.face(round).ok_or_else(invalid)?;
    let (Surface::Plane(p), Surface::Sphere(s)) = (a.surface(), b.surface()) else {
        return Err(invalid());
    };
    let (q, n) = crate::thin::outward_plane(a).ok_or_else(invalid)?;
    let res = body.resolution();
    let zone = res.zone().mm();
    let h = (q - s.frame().origin()).dot(n);
    let r = s.radius().mm();
    if h >= r + zone {
        return Ok(None);
    }
    if h <= zone {
        return Err(invalid());
    }
    let pole = s.frame().origin() + n * r;
    if a.contains_uv(p.invert(pole, None).foot().at) != Some(scx_brep::UvSide::Inside)
        || b.contains_uv(s.invert(pole, None).foot().at) != Some(scx_brep::UvSide::Inside)
    {
        return Ok(None);
    }
    tick(cx, budget)?;
    let u = a.uv_extent().ok_or_else(invalid)?;
    let v = b.uv_extent().ok_or_else(invalid)?;
    let acc = [res.zone_accuracy(); 2];
    // A wall thinner than the resolution gives the manifold mouth
    // of the Boolean operation (PF2786). Let the same intersector
    // decide where the opening runs, including its certified gap.
    let section = if h >= r - zone {
        analytic::opened(a.surface(), &u, b.surface(), &v, acc, res).ok_or_else(invalid)?
    } else {
        analytic::intersect(a.surface(), &u, b.surface(), &v, acc, res)
    };
    let Closed::Solved(Intersection::Pieces { curves, points }) = section else {
        return Err(invalid());
    };
    let [cut] = curves.as_slice() else {
        return Err(invalid());
    };
    let scx_curve::Curve::Circle(c) = &cut.curve else {
        return Err(invalid());
    };
    if !points.is_empty() || (cut.span.max() - cut.span.min() - std::f64::consts::TAU).abs() > 1e-12
    {
        return Err(invalid());
    }
    let vertex = draft
        .add_vertex(VertexRecord::new(c.point(cut.span.min())))
        .map_err(|_| invalid())?;
    let shape = EdgeShape::Curve {
        curve: cut.curve.clone(),
        interval: cut.span,
    };
    let mut geom = EdgeGeom::new(shape, [vertex, vertex]);
    if cut.near.mm() > 0. {
        let cert = Cert {
            claim: Claim::CurveToIntersection,
            bound: cut.near,
            method: Method::Interval,
            reads: Reads::NONE,
        };
        geom.accuracy = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(cut.near).ok_or_else(invalid)?,
            basis: Basis::Certified(cert),
        }));
    }
    let edge = draft.add_edge(geom).map_err(|_| invalid())?;
    for (f, normal) in [(a, p.frame().z().as_vec()), (b, n * s.sense().sign())] {
        let side = c.frame().z().as_vec().dot(normal) * c.sense().sign();
        let sense = if side > 0. {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let before = budget.used();
        let wrote = draft.fitted_loops(
            f.surface(),
            &[vec![(edge, sense)]],
            &[],
            cx.doc,
            cx.settings.proofs,
            budget,
            cx.stop,
        );
        cx.scratch.note_charged(budget.used() - before);
        let (mut loops, fits) = wrote.map_err(|e| match e.kind() {
            ErrorKind::Cancelled => OffsetError::Stopped,
            ErrorKind::Exhausted => OffsetError::Exhausted,
            _ => invalid(),
        })?;
        // Only the exact projection is admissible on the displaced
        // plane. Its interval proof is recorded on the new use.
        if fits
            .iter()
            .any(|f| f.raise.is_some() || !f.proved || f.fits != 0)
        {
            return Err(invalid());
        }
        let lp = loops.pop().ok_or_else(invalid)?;
        // The inverse chart preserves the chosen clockwise winding
        // over a spherical cap clear of both poles. A full turn then
        // lifts to a closed hole even when it straddles the seam.
        let cap = f.id() == round
            && cut.near.mm() == 0.
            && c.radius().mm() > zone
            && s.poles().iter().all(|pole| (q - pole.point).dot(n) > zone)
            && matches!(lp.uses.as_slice(), [u] if matches!(&u.geom,
                scx_brep::UseGeom::Pcurve { curve: scx_curve::Curve2::OnChart(path), .. }
                if path.curve() == &cut.curve));
        if !cap && lp.is_outer(f.surface()) != Some(false) {
            return Err(invalid());
        }
        by_face.entry(f.id()).or_default().push(lp);
        draft
            .derive(vertex, Origin::Face(f.id()))
            .map_err(|_| invalid())?;
        draft
            .derive(edge, Origin::Face(f.id()))
            .map_err(|_| invalid())?;
    }
    Ok(Some((edge, vertex)))
}

/// Query the original face tree for stationary neighbours. A sphere
/// and a plane can also both move into a previously empty region. In
/// that case their new boxes must be compared with each other.
fn opened(before: &Brep, after: &Brep, ids: &[FaceId], check: &mut BTreeSet<Pair>) {
    let zone = before.resolution().zone().mm();
    let mut consider = |plane: FaceId, sphere: FaceId| {
        let Some((p, n)) = before.face(plane).and_then(crate::thin::outward_plane) else {
            return;
        };
        let Some(Surface::Sphere(prev)) = before.face(sphere).map(scx_brep::Face::surface) else {
            return;
        };
        if (p - prev.frame().origin()).dot(n) < prev.radius().mm() + zone {
            return;
        }
        let Some((q, m)) = after.face(plane).and_then(crate::thin::outward_plane) else {
            return;
        };
        let Some(g) = after.face(sphere) else { return };
        let Surface::Sphere(s) = g.surface() else {
            return;
        };
        if g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.) {
            return;
        }
        let h = (q - s.frame().origin()).dot(m);
        if h < s.radius().mm() + zone && h > zone {
            check.insert((plane, sphere));
        }
    };
    let moved_sphere = ids.iter().any(|&id| {
        matches!(
            after.face(id).map(scx_brep::Face::surface),
            Some(Surface::Sphere(_))
        )
    });
    // With a moving sphere, the new tree accounts for simultaneous
    // motions without a quadratic pass through all selected pairs.
    let tree = if moved_sphere { after } else { before };
    for &id in ids {
        let Some(f) = after.face(id) else { continue };
        if !matches!(f.surface(), Surface::Plane(_) | Surface::Sphere(_)) {
            continue;
        }
        let Some(bx) = f.bounding_box() else { continue };
        for g in tree.faces_meeting(bx) {
            match (f.surface(), g.surface()) {
                (Surface::Plane(_), Surface::Sphere(_)) => consider(id, g.id()),
                (Surface::Sphere(_), Surface::Plane(_)) => consider(g.id(), id),
                _ => {}
            }
        }
    }
}

pub(super) fn local(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    let invalid = || super::topology(ids);
    let mut old = BTreeMap::new();
    // A draft without the circles is only an intermediate carrier.
    // The local edit reintersects every other rail once. Only the
    // retrimmed result is checked and returned.
    let pre = if let Some(holes) = closing(body, ids, request) {
        let mut draft = body.edit();
        let mut retired = BTreeMap::<FaceId, BTreeSet<usize>>::new();
        let mut caps = BTreeMap::<FaceId, BTreeSet<scx_brep::EdgeId>>::new();
        for w in &holes {
            tick(cx, budget)?;
            retired.entry(w.plane).or_default().insert(w.flat);
            if let Mouth::Cap(edges) = &w.rim {
                caps.entry(w.other).or_default().extend(edges);
            }
        }
        for w in &holes {
            if let Mouth::Inner(j, rim) = w.rim {
                if let Some(edges) = caps.get_mut(&w.other) {
                    edges.insert(rim.0);
                } else {
                    retired.entry(w.other).or_default().insert(j);
                }
            }
        }
        // Keep the enclosures of surviving loops and update fins once
        // per face, even when many openings close in one move.
        for (f, removed) in retired {
            draft
                .edit_face(f, |rec| {
                    let mut i = 0;
                    rec.loops.retain(|_| {
                        let keep = !removed.contains(&i);
                        i += 1;
                        keep
                    });
                    (!rec.loops.is_empty()).then_some(())
                })
                .flatten()
                .ok_or_else(invalid)?;
        }
        for w in holes {
            if let Mouth::Inner(_, (edge, vertex)) = w.rim
                && !caps.contains_key(&w.other)
            {
                draft.remove_edge(edge).ok_or_else(invalid)?;
                draft.remove_vertex(vertex).ok_or_else(invalid)?;
            }
            old.insert((w.plane, w.other), w.rim);
        }
        for (id, removed) in caps {
            scx_local::restore_sphere_cap(body, &mut draft, id, &removed, cx)
                .ok_or_else(invalid)?;
        }
        let (base, changes) = draft.finish(cx.doc).map_err(|_| invalid())?;
        Some(Done::<Moved>::new(base, changes, Report::empty(0)))
    } else {
        None
    };
    let base = pre.as_ref().map_or(body, |a| &a.body);
    let moved = super::stage(
        cx,
        budget,
        |cx| {
            match request {
                Request::Motion(by) => scx_local::move_faces(base, ids, by, cx),
                Request::Supports(with) => scx_local::replace_faces(base, with, cx).map(Done::kind),
            }
            .map_err(OffsetError::Local)
        },
        |out| Some(&out.report),
    )?;
    let mut made = if let Some(pre) = pre {
        pre.then(moved)
    } else {
        moved
    };
    let mut check: BTreeSet<Pair> = old.keys().copied().collect();
    opened(body, &made.body, ids, &mut check);
    if check.is_empty() {
        return Ok(made);
    }
    let mut draft = made.body.edit();
    let mut added = BTreeMap::new();
    let mut by_face = BTreeMap::new();
    for pair in check {
        if let Some(r) = ring(&made.body, &mut draft, &mut by_face, pair, cx, budget)? {
            added.insert(pair, r);
        }
    }
    if !added.is_empty() {
        for (face, loops) in by_face {
            draft
                .edit_face(face, |rec| rec.loops.extend(loops))
                .ok_or_else(invalid)?;
        }
        let (out, changes) = draft.finish(cx.doc).map_err(|_| invalid())?;
        made = made.then(Done::new(out, changes, Report::empty(0)));
        // Preserve the selectable rim when a near window persists.
        for (key, (e, v)) in added {
            if let Some(rim) = old.get(&key) {
                let (from_edges, from_vertices) = match rim {
                    Mouth::Inner(_, (oe, ov)) => {
                        (vec![Origin::Edge(*oe)], vec![Origin::Vertex(*ov)])
                    }
                    Mouth::Cap(arcs) => {
                        let mut vertices = Vec::new();
                        for &arc in arcs {
                            let edge = body.edge(arc).ok_or_else(invalid)?;
                            vertices.extend(edge.geometry().ends.map(Origin::Vertex));
                        }
                        (arcs.iter().copied().map(Origin::Edge).collect(), vertices)
                    }
                };
                let edges = &mut made.changes.edges.created;
                let i = edges
                    .binary_search_by_key(&e, |x| x.0)
                    .map_err(|_| invalid())?;
                edges.get_mut(i).ok_or_else(invalid)?.1 = Origins::new(from_edges);
                let vertices = &mut made.changes.vertices.created;
                let i = vertices
                    .binary_search_by_key(&v, |x| x.0)
                    .map_err(|_| invalid())?;
                vertices.get_mut(i).ok_or_else(invalid)?.1 = Origins::new(from_vertices);
            }
        }
    }
    cx.metered(budget, |cx| crate::join::gate(&made.body, cx))?;
    Ok(super::own(made))
}
