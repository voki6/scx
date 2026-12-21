// Written for solidcorex. Apache-2.0.
//! [`tessellate`]: a body's faces triangulated on its [`wireframe`](crate::wireframe)
//! (research 72 TS2, TS3).
//!
//! A planar face is a constrained Delaunay triangulation ([`crate::cdt`]) of its loops'
//! edge polylines in the plane's `uv`, with no point added. A cylinder, cone, sphere or
//! torus face is triangulated in its own `uv` with interior points, refined until every
//! triangle is within the chord ([`crate::curved`]). Either way every triangle side on the
//! boundary is a polyline segment, so two faces meeting at an edge use the same indices
//! and a closed body gives a closed mesh by construction. NURBS and procedural faces are
//! meshed through their nets with a proved bound ([`crate::grid`]).

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::Sense;
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, SurfaceKind};
use scx_tess_model::{EdgeIndex, FaceIndex};

use crate::boundary::{Cut, Reach, faulty, hopeful, mendable, repair};
use crate::cdt::{CdtError, Lenient, Refine};
use crate::chart::Chart;
pub(crate) use crate::curved::Written;
use crate::curved::{
    Capping, CornerPole, Corners, Held, Lines, Points, Rules, SLACK, Split, TriCorners,
    curved_face, folds, gather, refine, side_folds, side_key,
};
use crate::error::{TessDefect, TessError, TessRefusal, TessUnsupported};
use crate::grid::{Grid, Grids};
use crate::guided::FaceGuides;
use crate::ids::{edge_id, edge_index, face_id, face_index};
use crate::mesh::{EdgePolyline, Mesh};
use crate::parts::Parts;
use crate::sampled::Quality;
use crate::spec::{Ask, SpecAsk as _, TessSpec};
use crate::stats::{
    AveragedPole, OverChord, PinchedSide, PlanStats, RefineCap, RefusedFace, Unshaped,
};
use crate::wire::{wire, wire_for, wire_levels_for};

/// The mesh of every face of `body` under `spec`: [`wireframe`](crate::wireframe)'s points
/// and polylines, then each face's triangles in face id order. The budget charges
/// are those of [`tessellate_faces`].
///
/// # Errors
///
/// As [`tessellate_faces`] over every face.
pub fn tessellate(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
    tessellate_faces(body, spec, &faces, budget, stop)
}

/// The mesh of the listed faces of `body`: the whole [`wireframe`](crate::wireframe), then
/// the triangles of each listed face in face id order, whatever the list's order or repeats.
///
/// Each triangle is counter-clockwise seen from outside the solid (from the face's front
/// when neither or both sides are solid). A plane's normals are the plane's on that side; a
/// curved face's are the surface's at each corner: on a pole or apex its limit along the
/// triangle's way in (on a net to order three; past it the mean of its triangles' normals
/// there, named in [`PlanStats::averaged_poles`]), on a NURBS face's C0 knot line its
/// triangle's side's.
///
/// On top of the wireframe, triangulation charges one unit of `budget` per point
/// inserted and per flip, including each new triangulation during refinement.
/// A cylinder strip instead charges one unit per initial triangle. Refining
/// an uncapped strip in place also charges one unit per
/// triangle indexed, per queue entry taken, per neighbour examined while
/// propagating a split and per triangle in the final scan. These scans cost
/// work even when no point is inserted.
///
/// # Errors
///
/// [`TessRefusal::NoFace`] for an id that is not a live face; [`TessUnsupported::FaceKind`]
/// for a listed NURBS or procedural face with no bound (no net over it, second partials
/// that cannot be enclosed, or under an angle bound a pole's turn not proved or a C0 knot
/// line not kept as triangle sides); [`TessRefusal::FaceTooFine`] when a curved face would need more
/// points than a mesh indexes; [`TessDefect::Crossing`] when two of a face's polyline
/// segments cross: on a plane, two edges not proved apart, or still crossing after the most
/// rounds of points put between; on a curved face, two edges closer than their chords
/// allow; [`TessDefect::Duplicate`]
/// when two of a face's points coincide in `uv`, or a plane's triangle is flat to rounding;
/// [`TessDefect::Refinement`] when a curved
/// face still has a triangle outside its bound after the most rounds;
/// [`TessDefect::Folded`] when two triangles still fold back on each other after the most rounds
/// of mending and of halving the edge segments they lean on; [`TessDefect::Doubled`] when two faces' triangles still share a chord off every edge after
/// one of them was meshed again with a point on it; otherwise as
/// [`wireframe`](crate::wireframe).
pub fn tessellate_faces(
    body: &Brep,
    spec: &TessSpec,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let mut ids = faces.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let grids = Grids::new(body);
    let mut jobs = Vec::with_capacity(ids.len());
    for &id in &ids {
        let face = body.face(id).ok_or_else(|| {
            TessError::Refused(TessRefusal::NoFace {
                face: face_index(id),
            })
        })?;
        let work = work_of(face, spec, &grids).ok_or_else(|| unsupported(face))?;
        jobs.push((face, work));
    }
    let mut on = wire(body, spec, &grids, budget, stop)?;
    let points = on.0.positions.len();
    let first = match mesh_all(body, spec, &ids, &jobs, &mut on, budget, stop) {
        Err(e) if mendable(body, &e) => e,
        done => return done,
    };
    let on = if on.0.edges.is_empty() {
        // Shaping cut an edge of it, or a whole mesh was refused and went with it.
        wire(body, spec, &grids, budget, stop)?
    } else {
        // The wireframe, with the faces before the refused one on it.
        on.0.positions.truncate(points);
        on.0.triangles.clear();
        on.0.normals.clear();
        on.0.face_of.clear();
        on.0.chord_bound.clear();
        on
    };
    match mend_edges(body, spec, &ids, faulty(&first), on, stop)? {
        Some(mut on) => mesh_all(body, spec, &ids, &jobs, &mut on, budget, stop),
        None => Err(first),
    }
}

/// A wireframe and its sample parameters, as [`wire`] gives them.
type Wire = (Mesh, Vec<Vec<f64>>);

/// The mesh of the faces `ids` (their `jobs`) on the wireframe `on`.
fn mesh_all(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    jobs: &[(Face<'_>, Work<'_>)],
    on: &mut Wire,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let mut scratch = FaceScratch::default();
    let meshed = |mesh: &mut Mesh,
                  lines: &Lines<'_>,
                  points: &mut Points,
                  parts: &mut Parts,
                  budget: &mut Budget| {
        for (face, work) in jobs {
            stop.check()?;
            parts.face(mesh, points, face.id(), budget, |mesh, points, budget| {
                mesh_face(
                    mesh,
                    lines,
                    *face,
                    work,
                    &mut scratch,
                    points,
                    spec,
                    budget,
                    stop,
                )
            })?;
        }
        Ok(())
    };
    let met = |run: &mut Run<()>, budget: &mut Budget| {
        if let Some(&face) = run.points.flat.first() {
            return Err(TessError::Defect(TessDefect::Duplicate {
                face: face_index(face),
            }));
        }
        let met = meet(body, spec, ids, jobs, run, budget, stop);
        whole(run, met)
    };
    Ok(rounds(body, spec, Capture::default(), on, budget, meshed, met)?.mesh)
}

/// [`meet`]'s answer `met` for a strict run, which meshes every face or none: a face whose
/// mend refused ([`mend`] took it out of the mesh, into [`Points::refused`]) refuses the run
/// with its reason, as it would have in its own round. [`plan_run`] names such a face among the
/// unmeshed instead. A budget or a stop from `meet` ends the run first.
fn whole<T>(run: &mut Run<T>, met: Result<Vec<Again>, TessError>) -> Result<Vec<Again>, TessError> {
    match met {
        Err(e) if e.ends_run() => Err(e),
        met => match core::mem::take(&mut run.points.refused).into_iter().next() {
            Some(refused) => Err(refused.reason),
            None => met,
        },
    }
}

/// The wireframe `on` with its polylines [`repair`]ed, `None` for nothing to mend.
#[cold]
fn mend_edges(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    must: Option<FaceId>,
    mut on: Wire,
    stop: &Stop,
) -> Result<Option<Wire>, TessError> {
    let line_of = lines_of(body, &on.0);
    let put = |on: &mut Wire, cuts: &[Cut]| cut_edges(body, &mut on.0, &mut on.1, cuts).map(drop);
    Ok(repair(
        body,
        Reach::of(spec),
        ids,
        must,
        &mut on,
        &line_of,
        put,
        stop,
    )?
    .then_some(on))
}

/// A display plan of `body` under `spec`: the mesh of every face that can be meshed, and
/// [`PlanStats`] naming how each was meshed and what was left out.
///
/// As [`tessellate`], but a face or edge that cannot be meshed is left out and named, not
/// the end of the run, so a viewport still draws the rest (the pin's `plan`): a face of a
/// kind with no bound, its edges then sampled for their other faces alone; an edge that
/// cannot be sampled, with no polyline in the mesh's `edges`, and its faces; a face whose
/// own triangulation fails, with no triangles. Nothing is substituted for what is left
/// out: every face and polyline in the mesh holds `spec` as [`tessellate`]'s do, and the
/// mesh of a body with nothing left out is [`tessellate`]'s, bit for bit.
///
/// # Errors
///
/// [`TessRefusal::Resolution`] for a body of another resolution than the spec's;
/// [`TessError::Exhausted`], [`TessError::Cancelled`]; [`TessDefect::Crack`] when the faces
/// meshed do not meet along an edge.
pub fn plan(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats), TessError> {
    plan_with(body, spec, &[], &[], budget, stop)
}

/// [`plan`] with `stations[e]` made samples of the edge of slot `e`, and each of `guides`
/// (sorted by face) held as triangle sides of its face, its points written to it (the pin's
/// `plan_with_stations`, [`crate::guided`]). A guided face meshed by another rule than the
/// grid's is refused.
pub(crate) fn plan_with(
    body: &Brep,
    spec: &TessSpec,
    stations: &[Vec<f64>],
    guides: &[FaceGuides],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats), TessError> {
    let (mesh, stats, _) = plan_run(
        body,
        spec,
        stations,
        guides,
        Capture::default(),
        Quality::Proved,
        Proofs::Prove,
        None,
        budget,
        stop,
    )?;
    Ok((mesh, stats))
}

/// What a run captured of its triangles for `uv` (empty when not asked): each written
/// triangle's record (the display isoparms, [`crate::isoparms`]) and each final mesh
/// triangle's corners, one per triangle of the mesh (a display plan, [`crate::plan`]).
#[derive(Debug, Default)]
pub(crate) struct Captured {
    pub(crate) written: Vec<Written>,
    pub(crate) corners: Vec<TriCorners>,
}

/// What a run keeps of its triangles' `uv`, beside the mesh ([`Captured`]).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Capture {
    /// The triangles the faces' meshing wrote ([`Written`]).
    pub(crate) written: bool,
    /// The final mesh's triangles' corners ([`TriCorners`]).
    pub(crate) corners: bool,
}

/// [`plan_with`], its NURBS faces held to the chord as `quality` asks ([`Quality`]), its sites
/// under the mode `proofs`: its NURBS edges sampled where it takes their bound site (each named
/// in [`PlanStats::sampled_edges`]), a crowded face's turning bound relaxed where it takes that
/// decision site ([`wire_levels_for`]), and with
/// `uv` what [`Capture`] asks: the triangles the faces' meshing wrote,
/// each with its corners' `uv` ([`Written`]), for the display isoparm lines
/// ([`crate::isoparms`]); each mesh triangle's corners, for a display plan ([`crate::plan`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn plan_run(
    body: &Brep,
    spec: &TessSpec,
    stations: &[Vec<f64>],
    guides: &[FaceGuides],
    uv: Capture,
    quality: Quality,
    proofs: Proofs,
    mut cache: Option<&mut crate::DisplayCache>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats, Captured), TessError> {
    let mut stats = PlanStats::default();
    let mut keep = vec![false; body.face_slots()];
    let grids = Grids::of_quality(body, spec, quality, proofs);
    let mut jobs = Vec::with_capacity(body.faces().len());
    let mut prepare = cache
        .as_deref_mut()
        .map(|c| c.plan_grids(body, spec, &grids));
    for face in body.faces() {
        if let Some(plan) = &mut prepare {
            plan(face);
        }
        let guided = guides
            .binary_search_by_key(&face.id(), FaceGuides::face)
            .ok()
            .and_then(|k| guides.get(k));
        let work = match (work_of(face, spec, &grids), guided) {
            (Some(Work::Grid(grid, None)), Some(g)) => Some(Work::Grid(grid, Some(g))),
            (_, Some(_)) => None,
            (work, None) => work,
        };
        match work {
            Some(work) => {
                if let Some(k) = keep.get_mut(face.id().index()) {
                    *k = true;
                }
                jobs.push((face, work));
            }
            None => stats.unmeshed.push(RefusedFace {
                face: face_index(face.id()),
                reason: unsupported(face),
            }),
        }
    }
    drop(prepare);
    let kept = |keep: &[bool], f: FaceId| keep.get(f.index()).copied().unwrap_or(false);
    let wired = wire_levels_for(
        body,
        spec,
        |f| kept(&keep, f),
        &grids,
        stations,
        Some(&mut stats.unsampled_edges),
        proofs,
        cache.as_deref_mut(),
        budget,
        stop,
    )?;
    stats.relaxed_faces = relax_jobs(&mut jobs, &wired.levels, spec, &grids);
    stats.relaxed_basis = wired.relaxed_basis;
    stats.sampled_edges = wired.sampled_edges;
    stats.edges_basis = wired.edges_basis;
    let mut on = (wired.mesh, wired.params);
    for refused in &stats.unsampled_edges {
        let Some(edge) = body.edge(edge_id(refused.edge)) else {
            continue;
        };
        for u in edge.uses() {
            let f = u.face().id();
            if let Some(k) = keep.get_mut(f.index())
                && *k
            {
                *k = false;
                stats.unmeshed.push(RefusedFace {
                    face: face_index(f),
                    reason: refused.reason,
                });
            }
        }
    }
    let mut made = plan_all(
        body,
        spec,
        &jobs,
        &keep,
        uv,
        Lenient::No,
        cache.and_then(|c| {
            if stats.relaxed_faces.is_empty() {
                Some((c, grids.most()))
            } else {
                // A relaxed face may have different effective rules even at the same spec.
                *c = crate::DisplayCache::default();
                None
            }
        }),
        &mut on,
        budget,
        stop,
    );
    // Any face refused for its edges' polylines, or a crack: mended, the whole is meshed once
    // more.
    let amiss = match &made {
        Ok((_, round, ..)) => round.unmeshed.iter().any(|r| mendable(body, &r.reason)),
        Err(e) => mendable(body, e),
    };
    if amiss {
        let ids: Vec<FaceId> = jobs.iter().map(|(face, _)| face.id()).collect();
        let on_again = match &made {
            // The wireframe is the mesh's first points and its polylines, as a fold's cuts left
            // it: unshaped, nothing else cuts it.
            Ok((mesh, _, _, points)) if spec.min_angle().is_none() => {
                let wire = Mesh {
                    positions: mesh.positions.iter().take(*points).copied().collect(),
                    edges: mesh.edges.clone(),
                    ..Mesh::default()
                };
                // perf: the parameters are copied, not taken, so a lenient fill after an
                // unmended plan still has them (on a body with a face to mend only).
                (wire, on.1.clone())
            }
            _ => wire_for(
                body,
                spec,
                |f| ids.binary_search(&f).is_ok(),
                &grids,
                stations,
                Some(&mut Vec::new()),
                budget,
                stop,
            )?,
        };
        let ids: Vec<FaceId> = ids.into_iter().filter(|f| kept(&keep, *f)).collect();
        let hope = match &made {
            Ok((_, round, ..)) => {
                let refused = round.unmeshed.iter().filter(|r| mendable(body, &r.reason));
                let line_of = lines_of(body, &on_again.0);
                hopeful(
                    body,
                    Reach::of(spec),
                    refused.map(|r| face_id(r.face)),
                    &on_again,
                    &line_of,
                    stop,
                )?
            }
            Err(_) => true,
        };
        if hope && let Some(mended) = mend_edges(body, spec, &ids, None, on_again, stop)? {
            on = mended;
            made = plan_all(
                body,
                spec,
                &jobs,
                &keep,
                uv,
                Lenient::No,
                None,
                &mut on,
                budget,
                stop,
            );
        }
    }
    // A face whose boundary still crosses itself is filled leniently (the pin's
    // `plan_or_fill`), the whole planned once more on the wireframe the last plan met.
    let crossed = |round: &PlanStats| {
        round
            .unmeshed
            .iter()
            .any(|r| matches!(r.reason, TessError::Defect(TessDefect::Crossing { .. })))
    };
    if let Ok((mesh, round, _, points)) = &made
        && crossed(round)
    {
        // perf: a second plan of the whole body, only where a face crossed itself (0 of the
        // 1367 rig bodies, PF1475).
        let mut on = if spec.min_angle().is_none() {
            let wire = Mesh {
                positions: mesh.positions.iter().take(*points).copied().collect(),
                edges: mesh.edges.clone(),
                ..Mesh::default()
            };
            (wire, core::mem::take(&mut on.1))
        } else {
            wire_for(
                body,
                spec,
                |f| kept(&keep, f),
                &grids,
                stations,
                Some(&mut Vec::new()),
                budget,
                stop,
            )?
        };
        made = plan_all(
            body,
            spec,
            &jobs,
            &keep,
            uv,
            Lenient::Yes,
            None,
            &mut on,
            budget,
            stop,
        );
    }
    let (mut mesh, round, written, _) = made?;
    // A collapsed edge (a sphere's or a cone's pole) is not drawn: a display mesh has no
    // polyline for it, as the pin's plan has none (PF4707). It stays in the topology, and its
    // vertex is the mesh's point all the same.
    mesh.edges.retain(|line| {
        body.edge(edge_id(line.edge))
            .is_none_or(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
    });
    stats.planar = round.planar;
    stats.curved = round.curved;
    stats.grid = round.grid;
    stats.unmeshed.extend(round.unmeshed);
    stats.lenient = round.lenient;
    stats.owed = round.owed;
    stats.unshaped = round.unshaped;
    stats.over_chord = round.over_chord;
    stats.over_chord_basis = round.over_chord_basis;
    stats.side_middle_basis = round.side_middle_basis;
    stats.folds_held = round.folds_held;
    stats.folds_held.sort_unstable();
    stats.folds_held.dedup();
    stats.folds_basis = stats.folds_held.first().and_then(|_| grids.folds());
    stats.searched = round.searched;
    stats.averaged_poles = round.averaged_poles;
    stats.pinched = round.pinched;
    stats.unmeshed.sort_unstable_by_key(|r| r.face);
    Ok((mesh, stats, written))
}

/// The mesh of those of `jobs` that are kept and can be meshed on the wireframe `on`, how each
/// was meshed or why not, and the count of the mesh's first points that are the wireframe's.
/// Leaves the mesh's polylines' parameters in `on`.
fn plan_all(
    body: &Brep,
    spec: &TessSpec,
    jobs: &[(Face<'_>, Work<'_>)],
    keep: &[bool],
    uv: Capture,
    lenient: Lenient,
    mut cache: Option<(&mut crate::DisplayCache, f64)>,
    on: &mut Wire,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats, Captured, usize), TessError> {
    let mut scratch = FaceScratch::default();
    let meshed = |mesh: &mut Mesh,
                  lines: &Lines<'_>,
                  points: &mut Points,
                  parts: &mut Parts,
                  budget: &mut Budget| {
        let mut first = cache.take();
        let wire = mesh.positions.len();
        if let Some((c, most)) = first.as_mut() {
            c.begin(body, spec, *most, mesh, lines, parts);
        }
        let mut round = PlanStats::default();
        let mut ids = Vec::with_capacity(jobs.len());
        for (face, work) in jobs {
            if !keep.get(face.id().index()).copied().unwrap_or(false) {
                continue;
            }
            stop.check()?;
            let at = [
                mesh.positions.len(),
                mesh.triangles.len(),
                mesh.chord_bound.len(),
            ];
            let back = |mesh: &mut Mesh, points: &mut Points| {
                // Back to the mesh before the face: its points and triangles go with it.
                let [p, t, c] = at;
                mesh.positions.truncate(p);
                mesh.triangles.truncate(t);
                mesh.normals.truncate(t);
                if let Some(k) = points.corners.as_mut() {
                    k.truncate(t);
                }
                mesh.face_of.truncate(t);
                mesh.chord_bound.truncate(c);
            };
            let mut made = parts.face(mesh, points, face.id(), budget, |mesh, points, budget| {
                points.interior = crate::curved::Interior::default();
                if let Some((c, _)) = first.as_ref() {
                    c.prepare_interior(face.id(), points);
                }
                let result = mesh_face(
                    mesh,
                    lines,
                    *face,
                    work,
                    &mut scratch,
                    points,
                    spec,
                    budget,
                    stop,
                );
                if let Some((c, _)) = first.as_mut() {
                    c.charge_interior(points);
                }
                result
            });
            // The pin's last resort (`plan_or_fill`): a face whose boundary still crosses
            // itself once the edges are mended is filled leniently, and named with its first
            // refusal.
            if lenient == Lenient::Yes
                && let Err(first @ TessError::Defect(TessDefect::Crossing { .. })) = made
            {
                back(mesh, points);
                points.lenient = Lenient::Yes;
                let again = mesh_face(
                    mesh,
                    lines,
                    *face,
                    work,
                    &mut scratch,
                    points,
                    spec,
                    budget,
                    stop,
                );
                points.lenient = Lenient::No;
                made = match again {
                    Ok(()) => {
                        round.lenient.push(RefusedFace {
                            face: face_index(face.id()),
                            reason: first,
                        });
                        round.owed = Some(Owed::LenientFill);
                        Ok(())
                    }
                    Err(e) if e.ends_run() => Err(e),
                    Err(_) => {
                        back(mesh, points);
                        Err(first)
                    }
                };
            }
            match made {
                Ok(()) => {
                    ids.push(face.id());
                    match work {
                        Work::Plane(..) => round.planar += 1,
                        Work::Curved(_) => round.curved += 1,
                        Work::Grid(..) => round.grid += 1,
                    }
                    // A capped face's sag: a sampled grid's, or (PF4476) an analytic face's
                    // sampled bound's.
                    let thinned = match work {
                        Work::Grid(grid, _) => grid.thinned(),
                        _ => None,
                    };
                    // Named where the face's lattice was thinned or its refinement stopped
                    // short; a sampled face that met the chord within the cap is as any other.
                    if let (Some(o), Work::Grid(..) | Work::Curved(_)) = (points.over, work)
                        && (o.capped || thinned.is_some())
                    {
                        round.over_chord.push(OverChord {
                            face: face_index(face.id()),
                            sag: Length::from_mm(o.sag),
                            within: o.unmeasured == 0 && o.sag <= spec.chord().mm() * (1.0 + SLACK),
                            caps: thinned
                                .into_iter()
                                .chain(o.capped.then_some(RefineCap::Refine))
                                .collect(),
                        });
                        if o.basis.is_some() {
                            round.over_chord_basis = o.basis;
                        }
                    }
                    // The display fold's decision site (PF4501): a face that kept a triangle
                    // facing away, held by its sag under the site's Sample arm.
                    let keeps_folds = match work {
                        Work::Curved(rules) => rules.folds,
                        Work::Grid(grid, _) => grid.folds().is_some(),
                        Work::Plane(..) => false,
                    };
                    if points.folded && keeps_folds {
                        round.folds_held.push(face_index(face.id()));
                    }
                    // The side middle's bound site (PF4310 (b)): a sampled grid's sides read at
                    // their middles alone where the mode takes the site.
                    if let Work::Grid(grid, _) = work
                        && grid.is_sampled()
                        && let (_, Some(basis)) = grid.side_reads()
                    {
                        round.side_middle_basis = Some(basis);
                    }
                    if let Some(angle) = points.unshaped {
                        round.unshaped.push(Unshaped {
                            face: face_index(face.id()),
                            angle,
                            limits: points.limits.clone(),
                        });
                    }
                    round
                        .averaged_poles
                        .extend(points.averaged.drain(..).map(|a| AveragedPole {
                            face: face_index(face.id()),
                            point: a.point,
                            uv: a.uv,
                            reason: a.reason,
                        }));
                }
                Err(e) if e.ends_run() => return Err(e),
                Err(reason) => {
                    back(mesh, points);
                    round.unmeshed.push(RefusedFace {
                        face: face_index(face.id()),
                        reason,
                    });
                }
            }
        }
        if let Some((c, most)) = first {
            c.finish(body, spec, most, wire, mesh, lines, points, parts);
        }
        Ok((ids, round))
    };
    let met = |run: &mut Run<(Vec<FaceId>, PlanStats)>, budget: &mut Budget| {
        let (ids, round) = &mut run.out;
        for face in core::mem::take(&mut run.points.flat) {
            // Out of the finished mesh, as a face that failed is out of its round's.
            let kept = run.points.corners.as_mut().map(core::mem::take);
            let span = replace(&mut run.mesh, body.vertices().len(), face, |mesh| {
                mesh.chord_bound
                    .push((face_index(face), Length::from_mm(0.0)));
                Ok(())
            })?;
            splice(&mut run.points.corners, kept, span, face)?;
            run.mesh.chord_bound.retain(|c| c.0 != face_index(face));
            ids.retain(|f| *f != face);
            round.unshaped.retain(|u| u.face != face_index(face));
            round.averaged_poles.retain(|a| a.face != face_index(face));
            round.planar -= 1;
            round.unmeshed.push(RefusedFace {
                face: face_index(face),
                reason: TessError::Defect(TessDefect::Duplicate {
                    face: face_index(face),
                }),
            });
        }
        let ids = core::mem::take(&mut run.out.0);
        // A face filled leniently does not hold its boundary's sides: its edges are met by
        // its neighbours alone, as a face left out's are.
        let lenient = &run.out.1.lenient;
        let held: Vec<FaceId> = ids
            .iter()
            .copied()
            .filter(|f| lenient.iter().all(|l| l.face != face_index(*f)))
            .collect();
        let met = meet(body, spec, &held, jobs, run, budget, stop);
        let (_, round) = &mut run.out;
        // A face whose mend refused is out of the mesh already ([`mend`]): out of the round's
        // faces too, named as a face that failed in its round is.
        let mut ids = ids;
        for refused in core::mem::take(&mut run.points.refused) {
            let face = refused.face;
            if !ids.contains(&face_id(face)) {
                continue;
            }
            ids.retain(|f| *f != face_id(face));
            round.unshaped.retain(|u| u.face != face);
            round.over_chord.retain(|o| o.face != face);
            round.folds_held.retain(|f| *f != face);
            round.averaged_poles.retain(|a| a.face != face);
            match jobs
                .iter()
                .find(|(f, _)| f.id() == face_id(face))
                .map(|(_, w)| w)
            {
                Some(Work::Plane(..)) => round.planar -= 1,
                Some(Work::Curved(_)) => round.curved -= 1,
                Some(Work::Grid(..)) => round.grid -= 1,
                None => {}
            }
            round.unmeshed.push(refused);
        }
        run.out.0 = ids;
        met
    };
    let mut run = rounds(body, spec, uv, on, budget, meshed, met)?;
    let (_, mut round) = core::mem::take(&mut run.out);
    round.pinched = run.pinched;
    let mut searched = core::mem::take(&mut run.points.searched);
    searched.sort_unstable();
    searched.dedup();
    if !searched.is_empty() {
        round.owed.get_or_insert(Owed::UvGridStart);
    }
    round.searched = searched;
    on.1 = run.params;
    Ok((
        run.mesh,
        round,
        Captured {
            written: run.points.written.take().unwrap_or_default(),
            corners: run.points.corners.take().unwrap_or_default(),
        },
        run.wire_points,
    ))
}

/// How `face` is triangulated under `spec`, or `None` for a kind with no bound.
fn work_of<'b>(face: Face<'b>, spec: &TessSpec, grids: &'b Grids) -> Option<Work<'b>> {
    let surface = face.surface();
    if let Surface::Plane(plane) = surface {
        Some(Work::Plane(plane, grids.plane_fill()))
    } else if let Some(rules) = Rules::of(surface, spec) {
        // perf: a display mesh spaces the lattice at the pin's size (PF2607): fewer triangles
        // and less work on most bodies, but the notched block's rounds
        // (`rails_run_along_each_other`) take +40% instructions for 774 triangles, not 1454.
        Some(Work::Curved(
            rules
                .with_most(grids.most())
                .with_cap(grids.refine_cap())
                .with_folds(grids.folds().is_some()),
        ))
    } else {
        grids.of(face, spec).map(|g| Work::Grid(g, None))
    }
}

/// Each curved face a crowded face's relaxing reached ([`wire_levels_for`], the Sample arm)
/// held to the turning bound relaxed to its edges' level ([`TessSpec::relaxed`]), as the pin's
/// face keeps the nodes its relaxed edges got: otherwise its triangles would cut those edges
/// back to the full bound. A plane has no turning bound; a NURBS face keeps its grid (the pin
/// relaxes only edges). Gives every face with a level, relaxed, in face order.
fn relax_jobs<'b>(
    jobs: &mut [(Face<'b>, Work<'b>)],
    levels: &[u8],
    spec: &TessSpec,
    grids: &'b Grids,
) -> Vec<FaceIndex> {
    let mut relaxed = Vec::new();
    for (face, work) in jobs {
        let level = levels.get(face.id().index()).copied().unwrap_or(0);
        if level == 0 {
            continue;
        }
        relaxed.push(face_index(face.id()));
        if matches!(work, Work::Curved(_))
            && let Some(rules) = Rules::of(face.surface(), &spec.relaxed(level))
        {
            *work = Work::Curved(
                rules
                    .with_most(grids.most())
                    .with_cap(grids.refine_cap())
                    .with_folds(grids.folds().is_some()),
            );
        }
    }
    relaxed.sort_unstable();
    relaxed
}

fn unsupported(face: Face<'_>) -> TessError {
    TessError::Unsupported(TessUnsupported::FaceKind {
        face: face_index(face.id()),
        kind: SurfaceKind::of(face.surface()),
    })
}

/// Each edge slot's place in `mesh.edges`, `usize::MAX` for none.
pub(crate) fn lines_of(body: &Brep, mesh: &Mesh) -> Vec<usize> {
    let mut line_of = vec![usize::MAX; body.edge_slots()];
    for (i, line) in mesh.edges.iter().enumerate() {
        if let Some(slot) = line_of.get_mut(line.edge.index()) {
            *slot = i;
        }
    }
    line_of
}

/// The most rounds of edge cuts shaping asks for ([`crate::shape`]) before what is left
/// sharper is named.
pub(crate) const CUT_ROUNDS: usize = 16;

/// A meshed body before its faces are checked to meet.
struct Run<T> {
    mesh: Mesh,
    /// The wireframe's sample parameters, as [`wire`] gives them, edge cuts included.
    params: Vec<Vec<f64>>,
    points: Points,
    /// What the faces' closure returned.
    out: T,
    /// The count of the mesh's first points that are the wireframe's.
    wire_points: usize,
    /// The edge segments where the faces touch ([`pinch`]), as [`meet`] last found them.
    pinched: Vec<PinchedSide>,
}

/// Meshes the faces by `run` onto the wireframe `on`, taken out of it, and checks them by
/// `finish`, which answers the triangles still folded back on another face's ([`meet`]).
/// While a shaped face asks for an edge cut, or a fold is left, and [`CUT_ROUNDS`] allow, cuts
/// those edges and runs again from the wireframe. A fold left after the mend leans on an edge
/// segment, which is halved: a long segment of a curved edge leaves the triangle on its chord
/// nearly flat where its face narrows to a wedge against the next face, and a shorter one sags
/// less than the wedge is wide. A fold left at the last round is [`TessDefect::Folded`].
/// Unshaped, the first run is on `wire` itself. An error leaves the wireframe in `on`, unshaped
/// with what was added to it, unless an edge of it was cut or the faces were meshed.
fn rounds<T>(
    body: &Brep,
    spec: &TessSpec,
    uv: Capture,
    on: &mut Wire,
    budget: &mut Budget,
    mut run: impl FnMut(
        &mut Mesh,
        &Lines<'_>,
        &mut Points,
        &mut Parts,
        &mut Budget,
    ) -> Result<T, TessError>,
    mut finish: impl FnMut(&mut Run<T>, &mut Budget) -> Result<Vec<Again>, TessError>,
) -> Result<Run<T>, TessError> {
    let line_of = lines_of(body, &on.0);
    let mut points = Points::default();
    points.shape = spec.min_angle();
    points.tol = spec.chord().mm();
    points.vertices = body.vertices().len();
    points.written = uv.written.then(Vec::new);
    points.corners = uv.corners.then(Vec::new);
    let (mut wire, mut params) = core::mem::take(on);
    let mut parts = Parts::default();
    let mut cuts = 0;
    loop {
        // Unshaped and uncut, the faces are meshed onto the wireframe itself: it is the mesh's
        // first points and its polylines.
        let first = points.shape.is_none() && cuts == 0;
        let mut mesh = if first {
            core::mem::take(&mut wire)
        } else {
            wire.clone()
        };
        let wire_points = mesh.positions.len();
        let lines = Lines {
            line_of: &line_of,
            params: &params,
        };
        points.cut_folds = cuts < CUT_ROUNDS;
        points.beside.clear();
        points.flat.clear();
        points.refused.clear();
        if let Some(w) = points.written.as_mut() {
            w.clear();
        }
        if let Some(k) = points.corners.as_mut() {
            k.clear();
        }
        let out = match run(&mut mesh, &lines, &mut points, &mut parts, budget) {
            Ok(out) => out,
            Err(e) => {
                if cuts == 0 {
                    *on = (if first { mesh } else { wire }, params);
                }
                return Err(e);
            }
        };
        let mut done = Run {
            mesh,
            params,
            points,
            out,
            wire_points,
            pinched: Vec::new(),
        };
        // A face meshed before a cusp strip's face in this round may have asked a cut of the
        // strip's unresolved part ([`crate::curved::Points::unresolved`]): it is not made.
        if !done.points.unresolved.is_empty() {
            let positions = &done.mesh.positions;
            let unresolved = &done.points.unresolved;
            let kept = |c: &Split| match (
                positions.get(c.ends[0] as usize),
                positions.get(c.ends[1] as usize),
            ) {
                (Some(&p), Some(&q)) => unresolved.binary_search(&side_key(p, q)).is_err(),
                _ => true,
            };
            done.points.splits.retain(kept);
            done.points.stations.retain(kept);
        }
        let asked = !(done.points.splits.is_empty() && done.points.stations.is_empty());
        if !asked || cuts >= CUT_ROUNDS {
            // The mend may mesh faces again in place: every face is meshed in the next round.
            parts.clear();
            let folds = finish(&mut done, budget)?;
            let Some(fold) = folds.first() else {
                return Ok(done);
            };
            let face = fold.face;
            if cuts >= CUT_ROUNDS {
                return Err(TessError::Defect(TessDefect::Folded {
                    face: face_index(face),
                }));
            }
            let leaned = folds.iter().map(|f| Split {
                ends: f.side,
                at: 0.5,
            });
            done.points.splits.extend(leaned);
            done.points
                .splits
                .retain(|s| s.ends.iter().all(|&i| (i as usize) < wire_points));
            if done.points.splits.is_empty() {
                return Err(TessError::Defect(TessDefect::Folded {
                    face: face_index(face),
                }));
            }
        }
        let Run {
            mut mesh,
            params: p,
            points: q,
            ..
        } = done;
        (params, points) = (p, q);
        if first {
            wire = Mesh {
                positions: mesh
                    .positions
                    .get(..wire_points)
                    .unwrap_or_default()
                    .to_vec(),
                edges: core::mem::take(&mut mesh.edges),
                ..Mesh::default()
            };
        }
        let halves = halves(&wire, &mut points.splits, &mut points.stations);
        let moved = cut_edges(body, &mut wire, &mut params, &halves)?;
        // Only the faces of the edges cut are meshed again (the pin's `again`); a cut keeps
        // each polyline's place and edge.
        parts.keep(
            body,
            &mesh,
            &points,
            &wire.edges,
            halves.iter().map(|c| c.line),
            &moved,
            wire.positions.len(),
        );
        cuts += 1;
    }
}

/// The wireframe segments named in `splits` and `stations` (both emptied), each cut, read the
/// way its polyline runs: a segment with stations at each of them (once each, whichever end
/// it is read from), in order along it, else at the first fraction `splits` asks of it.
fn halves(wire: &Mesh, splits: &mut Vec<Split>, stations: &mut Vec<Split>) -> Vec<Cut> {
    let key = |s: &Split| (s.ends[0].min(s.ends[1]), s.ends[0].max(s.ends[1]));
    splits.sort_by_key(key);
    splits.dedup_by_key(|s| key(s));
    // Each station read from its smaller end, so one asked from either end is one cut.
    for s in stations.iter_mut() {
        if s.ends[0] > s.ends[1] {
            *s = Split {
                ends: [s.ends[1], s.ends[0]],
                at: 1.0 - s.at,
            };
        }
    }
    stations.sort_by(|a, b| a.ends.cmp(&b.ends).then(a.at.total_cmp(&b.at)));
    stations.dedup_by(|a, b| a.ends == b.ends && a.at.to_bits() == b.at.to_bits());
    let mut cuts = Vec::with_capacity(splits.len() + stations.len());
    for (line, l) in wire.edges.iter().enumerate() {
        for (segment, w) in l.points.windows(2).enumerate() {
            let [p, q] = *w else { continue };
            let k = (p.min(q), p.max(q));
            let from = stations.partition_point(|s| key(s) < k);
            let mine: Vec<Split> = stations
                .iter()
                .skip(from)
                .take_while(|s| key(s) == k)
                .copied()
                .collect();
            let asked = if mine.is_empty() {
                splits
                    .binary_search_by_key(&k, key)
                    .ok()
                    .and_then(|i| splits.get(i))
                    .map_or_else(Vec::new, |s| vec![*s])
            } else {
                mine
            };
            let first = cuts.len();
            for split in asked {
                let at = if split.ends == [p, q] {
                    split.at
                } else {
                    1.0 - split.at
                };
                cuts.push(Cut {
                    line,
                    segment,
                    at,
                    vertex: None,
                });
            }
            if let Some(mine) = cuts.get_mut(first..) {
                mine.sort_by(|a, b| a.at.total_cmp(&b.at));
            }
        }
    }
    splits.clear();
    stations.clear();
    cuts
}

/// Puts the points of `cuts` ([`Cut::order`]) into `wire`'s polylines, keeping its layout (the
/// vertices, then each edge's samples in order). A segment's parts keep the edge's chord bound:
/// every curve's bound grows with the step. A vertex put in adds its distance from the curve.
/// A cut at its segment's end makes that end, a sample, its vertex, wherever the sample is.
///
/// Two straight edges with one segment between the same points (one runs back along the other)
/// keep one: the first one's point is the other's too.
///
/// Returns each old point's new index (`None` for a vertex, which keeps its own, and for a point
/// on no polyline of a curve, which is dropped).
fn cut_edges(
    body: &Brep,
    wire: &mut Mesh,
    params: &mut [Vec<f64>],
    cuts: &[Cut],
) -> Result<Vec<Option<u32>>, TessError> {
    let vertices = body.vertices().len();
    let mut positions: Vec<Point3> = wire.positions.get(..vertices).unwrap_or_default().to_vec();
    // The new index of each sample, and of each straight segment's cut by its ends and place.
    let mut moved: Vec<Option<u32>> = vec![None; wire.positions.len()];
    let mut shared: BTreeMap<([u32; 2], u64), u32> = BTreeMap::new();
    // A sample a cut at its segment's end names (a touch at a node) is that node, of lower
    // index, so a chain of names ends.
    let mut named: BTreeMap<u32, u32> = BTreeMap::new();
    for cut in cuts.iter().filter(|c| c.at >= 1.0) {
        let end = wire
            .edges
            .get(cut.line)
            .and_then(|l| l.points.get(cut.segment + 1));
        if let (Some((v, _)), Some(&q)) = (cut.vertex, end)
            && v < q
        {
            named.entry(q).or_insert(v);
        }
    }
    let node = |mut v: u32| {
        while let Some(&w) = named.get(&v) {
            v = w;
        }
        v
    };
    // A node of one polyline put into another ([`crate::boundary`]'s pinch) keeps one index
    // for both.
    for cut in cuts {
        let Some(v) = cut
            .vertex
            .map(|v| node(v.0))
            .filter(|&v| v as usize >= vertices)
        else {
            continue;
        };
        // A cut off every polyline is never made.
        let Some(edge) = wire.edges.get(cut.line).map(|l| l.edge) else {
            continue;
        };
        let lost = || TessError::Defect(TessDefect::Unindexed { edge });
        let slot = moved.get_mut(v as usize).ok_or_else(lost)?;
        if slot.is_none() {
            let p = *wire.positions.get(v as usize).ok_or_else(lost)?;
            *slot = Some(index(positions.len(), edge_id(edge))?);
            positions.push(p);
        }
    }
    for (&q, &v) in &named {
        let v = node(v);
        let to = if (v as usize) < vertices {
            Some(v)
        } else {
            moved.get(v as usize).copied().flatten()
        };
        if let Some(slot) = moved.get_mut(q as usize) {
            *slot = to;
        }
    }
    let mut cuts = cuts.iter().peekable();
    for (at, (line, inner)) in wire.edges.iter_mut().zip(params.iter_mut()).enumerate() {
        let edge = line.edge;
        let lost = || TessError::Defect(TessDefect::Unindexed { edge });
        let shape = body.edge(edge_id(edge)).map(scx_brep::Edge::shape);
        let Some(EdgeShape::Curve { curve, interval }) = shape else {
            continue;
        };
        if line.points.len() != inner.len() + 2 {
            return Err(lost());
        }
        let ts: Vec<f64> = core::iter::once(interval.min())
            .chain(inner.iter().copied())
            .chain(core::iter::once(interval.max()))
            .collect();
        let mut new_points = Vec::with_capacity(line.points.len());
        let mut new_inner = Vec::with_capacity(inner.len());
        let last = line.points.len() - 1;
        let mut off: f64 = 0.0;
        new_points.extend(line.points.first().copied());
        for k in 0..last {
            let (Some(&p), Some(&q), Some(&t), Some(&u)) = (
                line.points.get(k),
                line.points.get(k + 1),
                ts.get(k),
                ts.get(k + 1),
            ) else {
                return Err(lost());
            };
            while let Some(cut) = cuts.next_if(|c| (c.line, c.segment) == (at, k)) {
                // At the segment's end: the end is the node named, put in below.
                if cut.at >= 1.0 {
                    off = off.max(cut.vertex.map_or(0.0, |v| v.1));
                    continue;
                }
                let t = (1.0 - cut.at) * t + cut.at * u;
                let i = if let Some((vertex, d)) = cut.vertex {
                    off = off.max(d);
                    match moved.get(vertex as usize).copied().flatten() {
                        Some(i) => i,
                        None => vertex,
                    }
                } else {
                    let place = if p < q { cut.at } else { 1.0 - cut.at };
                    let key = ([p.min(q), p.max(q)], place.to_bits());
                    let straight = matches!(curve, Curve::Line(_));
                    match shared.get(&key) {
                        Some(&i) if straight => i,
                        _ => {
                            let i = index(positions.len(), edge_id(edge))?;
                            positions.push(curve.point(t));
                            if straight {
                                shared.insert(key, i);
                            }
                            i
                        }
                    }
                };
                new_points.push(i);
                new_inner.push(t);
            }
            if k + 1 == last {
                new_points.push(q);
            } else {
                let i = if (q as usize) < vertices {
                    q
                } else {
                    let slot = moved.get_mut(q as usize).ok_or_else(lost)?;
                    if let Some(i) = *slot {
                        i
                    } else {
                        let i = index(positions.len(), edge_id(edge))?;
                        positions.push(*wire.positions.get(q as usize).ok_or_else(lost)?);
                        *slot = Some(i);
                        i
                    }
                };
                new_points.push(i);
                new_inner.push(u);
            }
        }
        line.points = new_points;
        *inner = new_inner;
        if off > 0.0 {
            line.chord = Length::from_mm(round_up(line.chord.mm() + off));
        }
    }
    wire.positions = positions;
    Ok(moved)
}

/// The index of the point after `count`, refused past what a mesh indexes.
fn index(count: usize, edge: scx_brep::EdgeId) -> Result<u32, TessError> {
    u32::try_from(count).map_err(|_| {
        TessError::Refused(TessRefusal::TooFine {
            edge: edge_index(edge),
            needed: count as f64,
        })
    })
}

/// Whether `face`'s triangles are turned over: the solid is on its front alone.
pub(crate) fn flipped(face: Face<'_>) -> bool {
    let solid = |side| face.shell(side).region().is_solid();
    solid(FaceSide::Front) && !solid(FaceSide::Back)
}

/// Triangulates `face` onto `mesh` by `work`.
#[allow(clippy::too_many_arguments)]
fn mesh_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    work: &Work<'_>,
    scratch: &mut FaceScratch,
    points: &mut Points,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    points.flat_areas = None;
    points.structured = None;
    match work {
        Work::Plane(plane, fill) => {
            let from = mesh.triangles.len();
            if points.shape.is_some() || spec.size_field().is_some() {
                shaped_plane_face(
                    mesh,
                    lines.line_of,
                    face,
                    plane,
                    scratch,
                    points,
                    &spec.ask(),
                    spec.resolution().zone().mm(),
                    budget,
                    stop,
                )?;
            } else {
                plane_face(
                    mesh,
                    lines.line_of,
                    face,
                    plane,
                    scratch,
                    &mut points.written,
                    &mut points.corners,
                    points.lenient,
                    (*fill, spec.chord().mm()),
                    &mut points.flat_areas,
                    &mut points.interior,
                    budget,
                )?;
            }
            if !flat(mesh, from, face.id())? {
                return Ok(());
            }
            if points.shape.is_some() {
                points.flat.push(face.id());
                return Ok(());
            }
            Err(TessError::Defect(TessDefect::Duplicate {
                face: face_index(face.id()),
            }))
        }
        Work::Curved(rules) => curved_face(mesh, lines, face, rules, points, budget, stop),
        Work::Grid(grid, guides) => {
            grid_face(mesh, lines, face, grid, *guides, points, budget, stop)
        }
    }
}

/// The height of a planar face's triangle over its longest side, at the least: a flatter one is
/// three points of a line, rounded, and a side that short joins one point to itself. Far below what points within the resolution of each other
/// leave, which are a triangle with a normal of its own.
const LEAST_HEIGHT: f64 = 1e-9;

/// Whether a triangle of the planar `face`, `mesh`'s from `from`, is flat ([`LEAST_HEIGHT`]):
/// two of its edges touch where the body has no vertex for both, and the triangle between their
/// samples there, two at one point or one on the other edge, has no normal. Three points of one
/// straight edge leave none: the circle through them holds the rest of the face.
///
/// # Errors
///
/// [`TessDefect::Duplicate`] for two at one point: no cut of an edge takes them apart, so no
/// later round is run for it.
fn flat(mesh: &Mesh, from: usize, face: FaceId) -> Result<bool, TessError> {
    const LEAST: f64 = LEAST_HEIGHT * LEAST_HEIGHT;
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(face),
        })
    };
    let mut found = false;
    for &[a, b, c] in mesh.triangles.get(from..).unwrap_or_default() {
        let at = |i: u32| mesh.positions.get(i as usize).copied().ok_or_else(lost);
        let (a, b, c) = (at(a)?, at(b)?, at(c)?);
        let (ab, bc, ca) = (b - a, c - b, a - c);
        let n = ab.cross(bc);
        let sides = [ab.dot(ab), bc.dot(bc), ca.dot(ca)];
        let [x, y, z] = sides;
        // Twice the area is the height times the longest side, whose square is at most the sum:
        // the longest is looked for only where that does not settle it.
        let (area, sum) = (n.dot(n), x + y + z);
        if area <= LEAST * sum * sum {
            let longest = x.max(y).max(z);
            if area > LEAST * longest * longest {
                continue;
            }
            if sides.iter().any(|s| *s <= LEAST * longest) {
                return Err(TessError::Defect(TessDefect::Duplicate {
                    face: face_index(face),
                }));
            }
            found = true;
        }
    }
    Ok(found)
}

/// Checks that the meshed faces `ids` meet ([`cracks`]) and that no triangle folds back on
/// another face's ([`folded`]), and mends either once, by meshing one face again, so only its
/// own triangles change.
///
/// Where two faces each cut the same corner of the edge between them, both have the triangle on
/// that corner's three points, one on the other, and the chord across it is a side of four
/// triangles. One of the two, a curved one, gets a point of its surface at the chord's middle.
/// A chord still shared then is [`TessDefect::Doubled`]. A folded triangle's face gets the
/// normal it folds back on ([`Points::across`]); those still folded then are answered, for
/// [`rounds`] to cut the edge segments they lean on. A face meshed again that refuses leaves
/// the mesh ([`mend`]) and the faces met are those left.
fn meet<T>(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    jobs: &[(Face<'_>, Work<'_>)],
    run: &mut Run<T>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Again>, TessError> {
    let Met {
        doubled,
        pinched,
        along,
    } = cracks(body, &run.mesh, ids)?;
    run.pinched = pinched;
    // A point in a plane would leave its two triangles where they were: curved faces alone.
    let curved = |face: &FaceId| {
        let work = jobs.iter().find(|(f, _)| f.id() == *face);
        work.is_some_and(|(_, w)| !matches!(w, Work::Plane(..)))
    };
    // A chord along an edge is split in its face, as a chord two faces share is (below); in a
    // plane it is a crack.
    let mut split = Vec::with_capacity(along.len());
    for a in along {
        if !curved(&a.face) {
            return Err(TessError::Defect(TessDefect::Crack { edge: a.edge }));
        }
        split.push(Again {
            face: a.face,
            side: a.side,
            across: None,
        });
    }
    if !doubled.is_empty() {
        // The first curved one.
        split.extend(doubled.iter().filter_map(|&side| {
            let face = faces_on(&run.mesh, side).find(curved)?;
            Some(Again {
                face,
                side,
                across: None,
            })
        }));
    }
    if !split.is_empty() {
        // perf: a face meshed again only where a chord lies on an edge or two faces share one.
        mend(body, spec, split, jobs, run, budget, stop)?;
        run.pinched = meets(body, &run.mesh, &kept(ids, &run.points.refused))?;
    }
    // After the chords: two triangles on one chord fold on each other too.
    let folds = folded(&run.mesh, &run.points);
    if folds.is_empty() {
        return Ok(folds);
    }
    mend(body, spec, folds, jobs, run, budget, stop)?;
    run.pinched = meets(body, &run.mesh, &kept(ids, &run.points.refused))?;
    Ok(folded(&run.mesh, &run.points))
}

/// The faces of `ids` not among those whose mend refused (`refused`).
fn kept(ids: &[FaceId], refused: &[RefusedFace]) -> Vec<FaceId> {
    let out = |f: &FaceId| refused.iter().any(|r| r.face == face_index(*f));
    ids.iter().copied().filter(|f| !out(f)).collect()
}

/// Refuses a chord two of the meshed faces `ids` still share inside; the edge segments where
/// they touch.
fn meets(body: &Brep, mesh: &Mesh, ids: &[FaceId]) -> Result<Vec<PinchedSide>, TessError> {
    let Met {
        doubled,
        pinched,
        along,
    } = cracks(body, mesh, ids)?;
    if let Some(a) = along.first() {
        return Err(TessError::Defect(TessDefect::Crack { edge: a.edge }));
    }
    match doubled.first().and_then(|c| faces_on(mesh, *c).next()) {
        None => Ok(pinched),
        Some(face) => Err(TessError::Defect(TessDefect::Doubled {
            face: face_index(face),
        })),
    }
}

/// A face to mesh again for one triangle side.
struct Again {
    face: FaceId,
    side: [u32; 2],
    /// The normal of the triangle across the side that the face's own folds back on; `None` to
    /// split the side.
    across: Option<Vec3>,
}

/// The leaning triangles that fold back on another face's across an edge.
fn folded(mesh: &Mesh, points: &Points) -> Vec<Again> {
    const NONE: usize = usize::MAX;
    let mut found = Vec::new();
    if points.beside.is_empty() {
        return found;
    }
    // Each sample's first side of those kept by it, and each side's next of the same sample.
    let mut first = vec![NONE; mesh.positions.len()];
    let mut next = vec![NONE; points.beside.len()];
    for ((k, b), next) in points.beside.iter().enumerate().zip(&mut next) {
        if let Some(first) = points.sample(b.side).and_then(|i| first.get_mut(i)) {
            *next = core::mem::replace(first, k);
        }
    }
    let kept = |i: usize| first.get(i).copied().unwrap_or(NONE);
    // The kept sides more than two triangles have (an edge more than two faces use), found the
    // first time a pair runs one the same way.
    let mut crowded: Option<Vec<[u32; 2]>> = None;
    for (&[a, b, c], face) in mesh.triangles.iter().zip(&mesh.face_of) {
        // The sample of a side is one of its ends: all NONE, and no side of the triangle is kept.
        if kept(a as usize) & kept(b as usize) & kept(c as usize) == NONE {
            continue;
        }
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let side = [p.min(q), p.max(q)];
            let mut k = points.sample(side).map_or(NONE, kept);
            while let Some(lean) = points.beside.get(k) {
                k = next.get(k).copied().unwrap_or(NONE);
                let at = |i: u32| mesh.positions.get(i as usize).copied();
                if lean.side != side || lean.face == face_id(*face) {
                    continue;
                }
                // Two triangles running a side the same way, where more than two have it, are
                // not beside each other about its edge: each is across from one running it the
                // other way, and two faces that only touch along the edge (two bosses meeting
                // along a line, PF3144) stand back to back across it, a fold in no mesh.
                if lean.up == (p < q)
                    && crowded
                        .get_or_insert_with(|| crowded_sides(mesh, points))
                        .binary_search(&side)
                        .is_ok()
                {
                    continue;
                }
                if let (Some(a), Some(b), Some(c)) = (at(a), at(b), at(c)) {
                    let n = (b - a).cross(c - a);
                    // A neighbour that folds against the leaning face's own surface at the
                    // triangle's middle, not only against the triangle, meets it at a knife
                    // edge the surfaces make at the mesh's scale (a ribbon thinner than the
                    // chord, its rim turning within a triangle): no point or cut mends it, and
                    // halving the edge only fans the fold, twice as many each round (PF4030).
                    if folds(n, lean.normal) && !lean.surface.is_some_and(|m| folds(n, m)) {
                        found.push(Again {
                            face: lean.face,
                            side,
                            across: Some(n),
                        });
                    }
                }
            }
        }
    }
    found
}

/// The sides of `points.beside`, sorted, that more than two triangles of `mesh` have.
#[cold]
fn crowded_sides(mesh: &Mesh, points: &Points) -> Vec<[u32; 2]> {
    let mut sides: Vec<[u32; 2]> = points.beside.iter().map(|b| b.side).collect();
    sides.sort_unstable();
    sides.dedup();
    let mut count = vec![0usize; sides.len()];
    for &[a, b, c] in &mesh.triangles {
        for (p, q) in [(a, b), (b, c), (c, a)] {
            if let Ok(k) = sides.binary_search(&[p.min(q), p.max(q)])
                && let Some(n) = count.get_mut(k)
            {
                *n += 1;
            }
        }
    }
    let mut more = count.iter().map(|&n| n > 2);
    sides.retain(|_| more.next().unwrap_or(false));
    sides
}

/// The face of each triangle of `mesh` with the side `[a, b]`, in either direction.
fn faces_on(mesh: &Mesh, [a, b]: [u32; 2]) -> impl Iterator<Item = FaceId> + '_ {
    mesh.triangles
        .iter()
        .zip(&mesh.face_of)
        .filter(move |(t, _)| t.contains(&a) && t.contains(&b))
        .map(|(_, f)| face_id(*f))
}

/// Meshes the faces of `again` again, each once. A face that refuses (but for the budget or a
/// stop, which end the run) is taken out of the mesh and kept in [`Points::refused`], to be
/// named among the round's unmeshed faces: the wireframe's points, which its neighbours share,
/// stay as they were (PF1587).
#[cold]
fn mend<T>(
    body: &Brep,
    spec: &TessSpec,
    mut again: Vec<Again>,
    jobs: &[(Face<'_>, Work<'_>)],
    run: &mut Run<T>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    // The last face first: a face's place in the mesh moves only those after it.
    again.sort_by_key(|a| (a.face, a.side));
    let line_of = lines_of(body, &run.mesh);
    let lines = Lines {
        line_of: &line_of,
        params: &run.params,
    };
    let mut scratch = FaceScratch::default();
    for group in again.chunk_by(|a, b| a.face == b.face).rev() {
        let Some((face, work)) = group
            .first()
            .and_then(|a| jobs.iter().find(|(face, _)| face.id() == a.face))
        else {
            continue;
        };
        stop.check()?;
        run.points.splits.clear();
        run.points.stations.clear();
        run.points.apart.clear();
        run.points.across.clear();
        let flip = flipped(*face);
        for &Again { side, across, .. } in group {
            match across {
                None => run.points.apart.push(side),
                Some(n) => run.points.across.push((side, if flip { -n } else { n })),
            }
        }
        run.points.beside.retain(|b| b.face != face.id());
        let kept = run.points.corners.as_mut().map(core::mem::take);
        let mut refused = None;
        let id = face.id();
        let span = replace(&mut run.mesh, body.vertices().len(), id, |mesh| {
            let at = [
                mesh.positions.len(),
                mesh.triangles.len(),
                mesh.chord_bound.len(),
            ];
            let made = mesh_face(
                mesh,
                &lines,
                *face,
                work,
                &mut scratch,
                &mut run.points,
                spec,
                budget,
                stop,
            );
            match made {
                Err(e) if !e.ends_run() => {
                    // Out of the mesh, as a face that fails in its round is: its points and
                    // triangles go, the wireframe's points its neighbours share stay as they
                    // are. A bound of none stands for it till it is taken out below.
                    let [p, t, c] = at;
                    mesh.positions.truncate(p);
                    mesh.triangles.truncate(t);
                    mesh.normals.truncate(t);
                    mesh.face_of.truncate(t);
                    mesh.chord_bound.truncate(c);
                    if let Some(k) = run.points.corners.as_mut() {
                        k.clear();
                    }
                    mesh.chord_bound
                        .push((face_index(id), Length::from_mm(0.0)));
                    refused = Some(e);
                    Ok(())
                }
                made => made,
            }
        })?;
        splice(&mut run.points.corners, kept, span, id)?;
        run.points.apart.clear();
        run.points.across.clear();
        if let Some(reason) = refused {
            run.mesh.chord_bound.retain(|c| c.0 != face_index(id));
            run.points.refused.push(RefusedFace {
                face: face_index(id),
                reason,
            });
        }
    }
    Ok(())
}

/// Puts the corners [`replace`] wrote for a face (in `slot`, begun empty) in the place of its
/// old ones in `kept`, the whole mesh's taken out of `slot` before it: `span` is where the
/// face's old triangles were, as [`replace`] returns it. Nothing where no plan asked.
fn splice(
    slot: &mut Option<Vec<TriCorners>>,
    kept: Option<Vec<TriCorners>>,
    [from, count]: [usize; 2],
    face: FaceId,
) -> Result<(), TessError> {
    let (Some(new), Some(mut kept)) = (slot.take(), kept) else {
        return Ok(());
    };
    if kept.len() < from + count {
        return Err(TessError::Defect(TessDefect::Triangulation {
            face: face_index(face),
        }));
    }
    let tail = kept.split_off(from + count);
    kept.truncate(from);
    kept.extend(new);
    kept.extend(tail);
    *slot = Some(kept);
    Ok(())
}

/// Takes `face`'s triangles, inner points and chord bound out of `mesh`, runs `again` to mesh
/// it anew, and puts what it wrote in their place, so the mesh keeps its order. `vertices` is
/// the body's count of them, the mesh's first points. Returns where the face's old triangles
/// were: the first and how many.
fn replace(
    mesh: &mut Mesh,
    vertices: usize,
    face: FaceId,
    again: impl FnOnce(&mut Mesh) -> Result<(), TessError>,
) -> Result<[usize; 2], TessError> {
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(face),
        })
    };
    // Its triangles are one run; its inner points too, the points no other face names past
    // the wireframe's.
    let from = mesh
        .face_of
        .iter()
        .position(|f| *f == face_index(face))
        .ok_or_else(lost)?;
    let count = mesh
        .face_of
        .iter()
        .filter(|f| **f == face_index(face))
        .count();
    let last_wire = mesh.edges.iter().flat_map(|l| &l.points).copied().max();
    let wire = last_wire.map_or(0, |m| m as usize + 1).max(vertices);
    let before = mesh.triangles.get(..from).ok_or_else(lost)?;
    let first = before.iter().flatten().map(|&i| i as usize + 1).max();
    let first = first.map_or(wire, |m| m.max(wire));
    let own = mesh.triangles.get(from..from + count).ok_or_else(lost)?;
    let end = own.iter().flatten().map(|&i| i as usize + 1).max();
    let end = end.map_or(first, |m| m.max(first));

    let points = mesh.positions.split_off(end);
    let triangles = mesh.triangles.split_off(from + count);
    let normals = mesh.normals.split_off(from + count);
    let face_of = mesh.face_of.split_off(from + count);
    mesh.positions.truncate(first);
    mesh.triangles.truncate(from);
    mesh.normals.truncate(from);
    mesh.face_of.truncate(from);
    again(mesh)?;

    let slot = mesh
        .chord_bound
        .iter()
        .position(|c| c.0 == face_index(face));
    let new = mesh.chord_bound.pop().ok_or_else(lost)?;
    *slot
        .and_then(|k| mesh.chord_bound.get_mut(k))
        .ok_or_else(lost)? = new;
    let now = mesh.positions.len();
    let moved = |i: u32| {
        let i = i as usize;
        if i < end {
            Ok(i as u32)
        } else {
            u32::try_from(i - end + now).map_err(|_| {
                TessError::Refused(TessRefusal::FaceTooFine {
                    face: face_index(face),
                    needed: (i - end + now) as f64,
                })
            })
        }
    };
    mesh.positions.extend(points);
    for [a, b, c] in triangles {
        mesh.triangles.push([moved(a)?, moved(b)?, moved(c)?]);
    }
    mesh.normals.extend(normals);
    mesh.face_of.extend(face_of);
    Ok([from, count])
}

/// What [`cracks`] finds of meshed faces that meet.
#[derive(Debug, Default, PartialEq)]
struct Met {
    /// The chords that are a side more than once the same way round, each as its lower index
    /// first: a side inside two faces (or twice inside one), not one on an edge.
    doubled: Vec<[u32; 2]>,
    /// The edge segments where the body touches itself ([`pinch`]).
    pinched: Vec<PinchedSide>,
    /// The edge segments a third face's triangles also have as a side inside it ([`along`]).
    along: Vec<Along>,
}

/// An edge segment `side` (mesh indices, the lower first) of `edge`'s polyline that `face`, not
/// one of the edge's faces, has as a side of two of its triangles (one each way round): a chord
/// of `face` between two of its boundary nodes, as straight as the edge there and so the same
/// segment of the mesh. Splitting the chord at its `uv` middle in `face` takes it off the edge.
#[derive(Debug, PartialEq)]
struct Along {
    edge: EdgeIndex,
    face: FaceId,
    side: [u32; 2],
}

/// The crack statement, checked: each segment of each edge's polyline is a triangle side
/// once on each of its listed faces, the two (an edge with two) the opposite way round (the
/// same way where the faces' fins and sides say they run the same way, a sheet turned over on
/// one face), or is a [`pinch`]. An edge with more than two uses (non-manifold) is checked for their number,
/// not direction.
fn cracks(body: &Brep, mesh: &Mesh, ids: &[FaceId]) -> Result<Met, TessError> {
    let mut found = Vec::new();
    // A side as one number, its start the high half: sorted in half the time of a pair.
    let key = |a: u32, b: u32| u64::from(a) << 32 | u64::from(b);
    let mut sides: Vec<u64> = Vec::with_capacity(3 * mesh.triangles.len());
    // Only the triangles of `ids`: a face filled leniently ([`PlanStats::lenient`]) has
    // triangles and is not held to its edges.
    // perf: one slot lookup per triangle, where every triangle was counted.
    let slots = body.face_slots();
    let mut held = vec![false; slots];
    for f in ids {
        if let Some(h) = held.get_mut(f.index()) {
            *h = true;
        }
    }
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        if !held.get(f.index()).copied().unwrap_or(false) {
            continue;
        }
        let [a, b, c] = *t;
        sides.extend([key(a, b), key(b, c), key(c, a)]);
    }
    sides.sort_unstable();
    // `most` stands for any more.
    let count = |k: u64, most: usize| {
        let from = sides.partition_point(|s| *s < k);
        let here = sides.iter().skip(from).take(most);
        here.take_while(|s| **s == k).count()
    };
    let mut pinched = Vec::new();
    for line in &mesh.edges {
        let Some(edge) = body.edge(edge_id(line.edge)) else {
            continue;
        };
        // A fin already has the face and sense. Following it to the use
        // would search the face's loops once per edge of the wireframe.
        let fins = || {
            edge.fins()
                .filter(|fin| held.get(fin.face.index()).copied().unwrap_or(false))
        };
        let uses = fins().count();
        if uses == 0 {
            continue;
        }
        // The two faces' triangles running the edge the same way: each runs it as its fin
        // does, turned back on a face whose triangles are turned over ([`flipped`]). On a
        // sheet with one face turned over (the pin's `turn_over_listed`) they do.
        let same_way = uses == 2 && {
            let mut s = fins().map(|fin| {
                (fin.sense == Sense::Forward) != body.face(fin.face).is_some_and(flipped)
            });
            s.next() == s.next()
        };
        for w in line.points.windows(2) {
            let (p, q) = match *w {
                [p, q] if p != q => (p, q),
                _ => continue,
            };
            let most = uses.max(2);
            let (f, r) = (count(key(p, q), most), count(key(q, p), most));
            let ok = match uses {
                2 if f == 2 && r == 2 && pinch(body, mesh, ids, edge, [p, q]) => {
                    pinched.push(PinchedSide {
                        edge: line.edge,
                        ends: [p, q],
                    });
                    true
                }
                2 if same_way => (f, r) == (2, 0) || (f, r) == (0, 2),
                2 => f == 1 && r == 1,
                1 => f + r == 1,
                _ => {
                    f + r == uses || {
                        let all = |p, q| count(key(p, q), usize::MAX);
                        shared_uses(body, mesh, ids, [p, q]) == Some(all(p, q) + all(q, p))
                    }
                }
            };
            if ok {
                continue;
            }
            if uses == 2
                && let Some(face) = along(body, mesh, ids, edge, [p, q], same_way)
            {
                found.push(Along {
                    edge: line.edge,
                    face,
                    side: [p.min(q), p.max(q)],
                });
                continue;
            }
            return Err(TessError::Defect(TessDefect::Crack { edge: line.edge }));
        }
    }
    let mut doubled = Vec::new();
    for w in sides.windows(2) {
        if let [p, q] = w
            && p == q
        {
            let (a, b) = ((p >> 32) as u32, *p as u32);
            doubled.push([a.min(b), a.max(b)]);
        }
    }
    if !doubled.is_empty() {
        off_edges(mesh, &mut doubled);
    }
    Ok(Met {
        doubled,
        pinched,
        along: found,
    })
}

/// The face, not one of `edge`'s two, whose triangles have the segment `pq` of `edge`'s
/// polyline as a side once each way round, where `edge`'s faces have it as their own
/// (one each, the opposite way round, or the same way where `same_way`): a chord of that
/// face lying on the edge ([`Along`]). `None` for any other count, a crack.
#[cold]
fn along(
    body: &Brep,
    mesh: &Mesh,
    ids: &[FaceId],
    edge: scx_brep::Edge<'_>,
    [p, q]: [u32; 2],
    same_way: bool,
) -> Option<FaceId> {
    let own: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
    // Each held triangle on the side: its face and whether it runs `p` to `q`.
    let mut on = Vec::new();
    for (&[a, b, c], f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let f = face_id(*f);
        if ids.binary_search(&f).is_err() {
            continue;
        }
        for (x, y) in [(a, b), (b, c), (c, a)] {
            if (x, y) == (p, q) || (x, y) == (q, p) {
                on.push((f, x == p));
            }
        }
    }
    if on.len() != 4 {
        return None;
    }
    let (mine, other): (Vec<_>, Vec<_>) = on.into_iter().partition(|(f, _)| own.contains(f));
    let [(f0, d0), (f1, d1)] = *mine.as_slice() else {
        return None;
    };
    let [(g0, e0), (g1, e1)] = *other.as_slice() else {
        return None;
    };
    let edge_ok = f0 != f1 && (d0 == d1) == same_way;
    // The other face's two triangles on the side: one each way round, as at a chord inside it.
    let chord = g0 == g1 && e0 != e1 && body.face(g0).is_some();
    (edge_ok && chord).then_some(g0)
}

/// Whether the segment `pq` of `edge`'s polyline, a side of two triangles each way round
/// where it should be one, is where the body touches itself at the spec's resolution (the
/// pin meshes it so, a side of four triangles): two lobes meeting along the edge. Each of the
/// edge's two faces has one triangle on it, the two the opposite way round, as at any edge;
/// the other two are of one more face, one each way round, which runs across the edge from
/// one of its ends to the other; and each end is a pinch node of that face: a node inside the
/// polyline of one of its edges that bounds a plane too, put there where the edge's chord met
/// another edge's end ([`crate::boundary`]'s pinch, the pin's `snap_touches`). Anything else,
/// a third triangle on a side or two the same way round on one face, is still a crack.
#[cold]
fn pinch(
    body: &Brep,
    mesh: &Mesh,
    ids: &[FaceId],
    edge: scx_brep::Edge<'_>,
    [p, q]: [u32; 2],
) -> bool {
    let mut own: Vec<FaceId> = edge
        .uses()
        .map(|u| u.face().id())
        .filter(|f| ids.binary_search(f).is_ok())
        .collect();
    own.sort_unstable();
    if own.len() != 2 || own.first() == own.last() {
        return false;
    }
    // Each triangle on the side: its face, and whether it runs it from `p`.
    let mut on = Vec::new();
    for (&[a, b, c], &face) in mesh.triangles.iter().zip(&mesh.face_of) {
        for (x, y) in [(a, b), (b, c), (c, a)] {
            if [x, y] == [p, q] || [x, y] == [q, p] {
                on.push((face_id(face), x == p));
            }
        }
    }
    let one_each_way = |of: &[(FaceId, bool)]| matches!(of, [(_, a), (_, b)] if a != b);
    let (mine, other): (Vec<_>, Vec<_>) = on.iter().partition(|(f, _)| own.contains(f));
    let lobe = match other.as_slice() {
        [(f, _), (g, _)] if f == g => *f,
        _ => return false,
    };
    let mine_once = own
        .iter()
        .all(|f| mine.iter().filter(|m| m.0 == *f).count() == 1);
    if !(one_each_way(&mine) && mine_once && one_each_way(&other)) {
        return false;
    }
    let Some(face) = body.face(face_id(face_index(lobe))) else {
        return false;
    };
    let edges: Vec<_> = face
        .loops()
        .flat_map(|l| l.uses().map(scx_brep::Use::edge))
        .collect();
    let pinch_node = |i: u32| {
        edges.iter().any(|e| {
            let planar = e
                .uses()
                .any(|u| matches!(u.face().surface(), Surface::Plane(_)));
            let line = mesh.edges.iter().find(|l| l.edge == edge_index(e.id()));
            let inside = line.is_some_and(|l| {
                let n = l.points.len();
                l.points
                    .iter()
                    .skip(1)
                    .take(n.saturating_sub(2))
                    .any(|&k| k == i)
            });
            planar && inside
        })
    };
    pinch_node(p) && pinch_node(q)
}

/// How many triangle sides the segment `pq` of several edges' polylines is, each one's faces
/// meeting along it: none of a face on two of them, which runs back along itself there. `None`
/// for a segment of one edge.
#[cold]
fn shared_uses(body: &Brep, mesh: &Mesh, ids: &[FaceId], [p, q]: [u32; 2]) -> Option<usize> {
    let on = |l: &&EdgePolyline| {
        let mut sides = l.points.windows(2);
        sides.any(|w| *w == [p, q] || *w == [q, p])
    };
    let mut lines = 0;
    let mut faces = Vec::new();
    for edge in mesh
        .edges
        .iter()
        .filter(on)
        .filter_map(|l| body.edge(edge_id(l.edge)))
    {
        lines += 1;
        let uses = edge.uses().map(|u| u.face().id());
        faces.extend(
            uses.filter(|f| ids.binary_search(f).is_ok())
                .map(|f| (f, edge.id())),
        );
    }
    faces.sort_unstable();
    let back = faces
        .windows(2)
        .filter(|w| matches!(w, [a, b] if a.0 == b.0 && a.1 != b.1));
    (lines > 1).then(|| faces.len().saturating_sub(2 * back.count()))
}

/// Sorts `chords`, each kept once, without those on an edge's polyline (an edge with more
/// than two uses).
#[cold]
fn off_edges(mesh: &Mesh, chords: &mut Vec<[u32; 2]>) {
    chords.sort_unstable();
    chords.dedup();
    let mut on_edge = vec![false; chords.len()];
    for line in &mesh.edges {
        for w in line.points.windows(2) {
            if let [p, q] = *w
                && let Ok(k) = chords.binary_search(&[p.min(q), p.max(q)])
                && let Some(on) = on_edge.get_mut(k)
            {
                *on = true;
            }
        }
    }
    let mut on_edge = on_edge.into_iter();
    chords.retain(|_| !on_edge.next().unwrap_or(false));
}

/// How one face is triangulated.
enum Work<'b> {
    Plane(&'b Plane, PlaneFill),
    Curved(Rules),
    /// Under its grid, with the display guides it holds.
    Grid(&'b Grid, Option<&'b FaceGuides>),
}

/// Triangulates the NURBS (or procedural) `face` onto `mesh` under `grid`.
#[allow(clippy::too_many_arguments)]
fn grid_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    grid: &Grid,
    guides: Option<&FaceGuides>,
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let surface = face.surface();
    let chord = gather(mesh, lines, face, s, &|a, b| grid.pole_steps(a, b))?;
    let first = s.uv.len();
    grid.lattice(surface, s, budget)
        .map_err(|needed| crate::grid::too_many(face_index(id), needed, budget))?;
    // A crease not kept as edges leaves both bounds unproved across it: the chord's Taylor
    // form needs the surface C1 along a triangle, the angle its normal continuous. After the
    // lattice, so the lattice's points on a crease become its stops.
    if grid.constrain(surface, s).is_err() {
        return Err(TessError::Unsupported(TessUnsupported::FaceKind {
            face: face_index(id),
            kind: SurfaceKind::of(surface),
        }));
    }
    let on = grid.on_face(surface);
    let plain = |c: &Corners| on.bound(c);
    let sized = |c: &Corners| {
        if grid.ask().long_corners(c.at, SLACK) {
            None
        } else {
            on.bound(c)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<Held> =
        if grid.ask().is_set() { &sized } else { &plain };
    // Display guides: placed as constraints after the crease lines, so a crossing of one
    // splits both, then read back off the triangles.
    if let Some(g) = guides {
        g.place(mesh, lines, face, s, grid, budget)?;
    } else {
        grid.remember_lattice(surface, s, first);
    }
    let from = mesh.triangles.len();
    let side = |c: &Corners, i: usize, j: usize| side_folds(surface, c, i, j);
    // The refinement cap's bound site (PF4324, PF4476): a sampled lattice, thinned or not, is
    // refined by at most the pin's `MAX_REFINE` points where the mode takes the site.
    let (most, basis) = grid.refine_cap();
    let measure = |c: &Corners| on.measured(c);
    let cap = most.map(|most| Capping {
        most,
        measure: &measure,
    });
    refine(
        mesh,
        face,
        s,
        &grid.chart(),
        chord,
        bound,
        &side,
        None,
        grid.is_sampled(),
        grid.zone,
        None,
        cap.as_ref(),
        grid.folds().is_some(),
        budget,
        stop,
    )?;
    if let Some(o) = s.over.as_mut() {
        o.basis = basis;
    }
    guides.map_or(Ok(()), |g| g.collect(mesh, from, face.id(), s))
}

/// Buffers reused from face to face.
#[derive(Default)]
struct FaceScratch {
    /// Each loop's ring of mesh indices, one after another.
    ring: Vec<u32>,
    /// Where each loop's ring starts in `ring`.
    starts: Vec<usize>,
    /// The face's distinct mesh indices, sorted: a local index is a place in it.
    locals: Vec<u32>,
    uv: Vec<Point2>,
    segments: Vec<[u32; 2]>,
}

/// Gathers the planar `face`'s boundary into `s`: its distinct mesh indices (`locals`),
/// their `uv` in the plane, and its segments between them. Returns the largest chord of its
/// edges' polylines.
fn plane_boundary(
    mesh: &Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
) -> Result<Length, TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    s.ring.clear();
    s.starts.clear();
    let mut chord = Length::ZERO;
    for lp in face.loops() {
        s.starts.push(s.ring.len());
        for u in lp.uses() {
            let edge = u.edge().id();
            let line = line_of
                .get(edge.index())
                .and_then(|&i| mesh.edges.get(i))
                .ok_or_else(|| {
                    defect(TessDefect::Unindexed {
                        edge: edge_index(edge),
                    })
                })?;
            chord = chord.max(line.chord);
            // Each use's points but its last, which is the next use's first.
            let pts = line.points.get(..line.points.len().saturating_sub(1));
            match u.sense() {
                Sense::Forward => s.ring.extend_from_slice(pts.unwrap_or_default()),
                Sense::Reversed => s.ring.extend(line.points.iter().skip(1).rev().copied()),
            }
        }
    }
    s.starts.push(s.ring.len());

    s.locals.clear();
    s.locals.extend_from_slice(&s.ring);
    s.locals.sort_unstable();
    s.locals.dedup();
    let frame = plane.frame();
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    s.uv.clear();
    for &i in &s.locals {
        let d = *mesh.positions.get(i as usize).ok_or_else(|| {
            defect(TessDefect::Triangulation {
                face: face_index(id),
            })
        })? - o;
        s.uv.push(Point2::new(d.dot(x), d.dot(y)));
    }
    let local = |i: u32| s.locals.binary_search(&i).map(|l| l as u32);
    s.segments.clear();
    for w in s.starts.windows(2) {
        let ring = match *w {
            [from, to] => s.ring.get(from..to).unwrap_or_default(),
            _ => &[],
        };
        // Each point to the next, the last back to the first.
        let next = ring.iter().cycle().skip(1);
        for (&a, &b) in ring.iter().zip(next) {
            if let (Ok(a), Ok(b)) = (local(a), local(b)) {
                s.segments.push([a, b]);
            }
        }
    }

    Ok(chord)
}

/// The planar `face` triangulated with inner points, shaped to `points.shape`
/// ([`crate::shape`]): its boundary as [`plane_face`]'s, a plane's triangles holding any chord.
#[allow(clippy::too_many_arguments)]
fn shaped_plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    points: &mut Points,
    ask: &Ask,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(face.id()),
        })
    };
    let at = s
        .locals
        .iter()
        .map(|&i| mesh.positions.get(i as usize).copied())
        .collect::<Option<Vec<Point3>>>()
        .ok_or_else(lost)?;
    // Each loop's points as local indices, in order.
    let local = |i: u32| {
        s.locals
            .binary_search(&i)
            .ok()
            .and_then(|l| u32::try_from(l).ok())
    };
    let loops: Vec<Vec<u32>> = s
        .starts
        .windows(2)
        .map(|w| match *w {
            [from, to] => s
                .ring
                .get(from..to)
                .unwrap_or_default()
                .iter()
                .filter_map(|&i| local(i))
                .collect(),
            _ => Vec::new(),
        })
        .collect();
    points.load(
        &s.uv,
        &at,
        &s.locals,
        &s.segments,
        loops.iter().map(Vec::as_slice),
    );
    let plain = |_: &Corners| Some(Held::FLAT);
    let sized = |t: &Corners| {
        if ask.long_corners(t.at, SLACK) {
            None
        } else {
            Some(Held::FLAT)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<Held> = if ask.is_set() { &sized } else { &plain };
    refine(
        mesh,
        face,
        points,
        &Chart::Scaled(1.0, 1.0),
        chord,
        // A plane holds any chord; a side longer than the size field asks at its middle
        // gets a point.
        bound,
        &|_, _, _| false,
        None,
        false,
        zone,
        None,
        None,
        false,
        budget,
        stop,
    )
}

/// How a display plan fills a planar face with no size asked of it ([`plane_face`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PlaneFill {
    /// The constrained Delaunay triangulation of its boundary alone (a certified mesh, and a
    /// proved display plan).
    Boundary,
    /// That triangulation refined to [`FLAT_MIN_ANGLE`] with its boundary kept whole, at most
    /// as many points added as it has boundary points, triangles under
    /// [`flat_least_area`] left as they are: the pin's flat fill of a sampled display plan
    /// (`solidcore_tess::mesher::plan_face`, `cdt::Flat`, spade's refinement). A plane's
    /// triangles are exact whatever their points, so no proof is owed: only the placement
    /// is the pin's.
    Flat,
}

/// The smallest angle (degrees) the pin's flat fill keeps where the boundary allows (its
/// `FLAT_MIN_ANGLE_DEG`).
const FLAT_MIN_ANGLE: f64 = 15.0;

/// The smallest triangle (mm²) the flat fill still refines: a side a thousandth of the chord,
/// squared (the pin's `cdt::smallest_area`).
fn flat_least_area(chord: f64) -> f64 {
    if chord.is_finite() && chord > 0.0 {
        let side = 1e-3 * chord;
        side * side
    } else {
        0.0
    }
}

/// A flat display fill reads the chord only through the lower area
/// limit. A new limit must still reject all skipped areas and accept
/// every admitted area. The strict comparison matters at equality.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FlatAreas {
    skipped: f64,
    admitted: f64,
}

impl FlatAreas {
    pub(crate) fn accepts(self, chord: f64) -> bool {
        let least = flat_least_area(chord);
        self.skipped < least && least <= self.admitted
    }
}

#[allow(clippy::too_many_arguments)]
fn plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    written: &mut Option<Vec<Written>>,
    captured: &mut Option<Vec<TriCorners>>,
    lenient: Lenient,
    (fill, tol): (PlaneFill, f64),
    areas: &mut Option<FlatAreas>,
    interior: &mut crate::curved::Interior,
    budget: &mut Budget,
) -> Result<(), TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;

    let made = interior
        .initial_flat(&s.uv, &s.segments, lenient, budget)
        .and_then(|mut t| {
            // The pin's flat fill, not on a lenient fill (its `lenient == Lenient::No`).
            if fill == PlaneFill::Flat && lenient == Lenient::No {
                let rule = Refine {
                    angle: FLAT_MIN_ANGLE.to_radians(),
                    least_area: flat_least_area(tol),
                    most: s.ring.len(),
                };
                if interior.allowance == 0 {
                    t.refine_kept(&rule, budget)?;
                } else {
                    let mut range = FlatAreas {
                        skipped: f64::NEG_INFINITY,
                        admitted: f64::INFINITY,
                    };
                    t.refine_kept_observing(&rule, budget, |area| {
                        if area < rule.least_area {
                            range.skipped = range.skipped.max(area);
                        } else {
                            range.admitted = range.admitted.min(area);
                        }
                    })?;
                    *areas = Some(range);
                }
            }
            let tris = t.triangles()?;
            Ok((tris, t))
        });
    let (tris, t) = made.map_err(|f| match f {
        CdtError::Duplicate { .. } => defect(TessDefect::Duplicate {
            face: face_index(id),
        }),
        CdtError::Crossing => defect(TessDefect::Crossing {
            face: face_index(id),
        }),
        CdtError::Exhausted(e) => e.into(),
        // The mesher's own points and segments are finite and in range: as before the
        // entry was public, any other cause (`Lost`, `Parity`, `NotFinite`, `TooLarge`,
        // `NoSuchPoint`) is the triangulation's fault.
        _ => defect(TessDefect::Triangulation {
            face: face_index(id),
        }),
    })?;
    // The points the fill added, after the boundary's: their places on the plane, their
    // mesh indices after the mesh's.
    let frame = plane.frame();
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let uv = t.points();
    for q in uv.get(s.uv.len()..).unwrap_or_default() {
        let at = u32::try_from(mesh.positions.len()).map_err(|_| {
            TessError::Refused(TessRefusal::FaceTooFine {
                face: face_index(id),
                needed: (mesh.positions.len() + uv.len() - s.uv.len()) as f64,
            })
        })?;
        s.locals.push(at);
        mesh.positions.push(o + x * q.x + y * q.y);
    }

    let flip = flipped(face);
    let n: Vec3 = plane.normal(Point2::new(0.0, 0.0)).as_vec();
    let n = if flip { -n } else { n };
    mesh.triangles.reserve(tris.len());
    for tri in tris {
        let mut corners = [0; 3];
        for (m, l) in corners.iter_mut().zip(tri) {
            *m = *s.locals.get(l as usize).ok_or_else(|| {
                defect(TessDefect::Triangulation {
                    face: face_index(id),
                })
            })?;
        }
        let [a, b, c] = corners;
        mesh.triangles
            .push(if flip { [a, c, b] } else { [a, b, c] });
        mesh.normals.push([n; 3]);
        mesh.face_of.push(face_index(id));
        if let Some(k) = captured.as_mut() {
            let local = tri.map(|l| uv.get(l as usize).copied());
            let [Some(p), Some(q), Some(r)] = local else {
                return Err(defect(TessDefect::Triangulation {
                    face: face_index(id),
                }));
            };
            k.push(TriCorners {
                uv: if flip { [p, r, q] } else { [p, q, r] },
                pole: [CornerPole::Off; 3],
            });
        }
        if let Some(w) = written.as_mut() {
            let local = tri.map(|l| uv.get(l as usize).copied());
            let [Some(p), Some(q), Some(r)] = local else {
                return Err(defect(TessDefect::Triangulation {
                    face: face_index(id),
                }));
            };
            let at = |i: u32| mesh.positions.get(i as usize).copied();
            let (Some(x), Some(y), Some(z)) = (at(a), at(b), at(c)) else {
                return Err(defect(TessDefect::Triangulation {
                    face: face_index(id),
                }));
            };
            w.push(if flip {
                Written::new(id, [x, z, y], [p, r, q], [false; 3])
            } else {
                Written::new(id, [x, y, z], [p, q, r], [false; 3])
            });
        }
    }
    mesh.chord_bound.push((face_index(id), chord));
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::block;

    use super::*;
    use crate::curved::Beside;

    /// A chord of a third face lying on an edge segment (two of its triangles on the segment,
    /// one each way round: PF3640's ball strip over a box corner) is found as [`Along`] that
    /// face, not a crack; a third triangle of it there, or two the same way round, is a crack.
    #[test]
    fn a_chord_of_another_face_on_an_edge_is_along_not_a_crack() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut base = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let mut ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        ids.sort_unstable();
        let line = base.edges[0].clone();
        let (p, q) = (line.points[0], line.points[1]);
        let edge = body.edge(edge_id(line.edge)).unwrap();
        let own: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        let third = ids.iter().copied().find(|f| !own.contains(f)).unwrap();
        // A point of the mesh on no polyline: the chord's triangles' third corner.
        let x = u32::try_from(base.positions.len()).unwrap();
        base.positions.push(Point3::new(5.0, 5.0, 5.0));
        let with = |tris: &[[u32; 3]]| {
            let mut m = base.clone();
            for t in tris {
                m.triangles.push(*t);
                m.face_of.push(face_index(third));
            }
            m
        };
        let met = cracks(&body, &with(&[[p, q, x], [q, p, x]]), &ids).unwrap();
        assert_eq!(
            met.along,
            vec![Along {
                edge: line.edge,
                face: third,
                side: [p.min(q), p.max(q)],
            }]
        );
        for bad in [
            with(&[[p, q, x], [q, p, x], [p, q, x]]),
            with(&[[p, q, x], [p, q, x]]),
        ] {
            assert!(matches!(
                cracks(&body, &bad, &ids),
                Err(TessError::Defect(TessDefect::Crack { .. }))
            ));
        }
    }

    /// A face whose mend refused is out of the mesh ([`mend`], PF1587): the check of the faces
    /// kept passes the mesh with its hole, so the strict run refuses with the mend's reason
    /// ([`whole`], tess-review-1 F1); a budget or a stop from the check ends the run first, and
    /// with no face refused the check's answer stands.
    #[test]
    fn a_face_whose_mend_refused_refuses_the_strict_run() {
        /// `v` without the entries `keep` does not hold.
        fn pick<X>(v: &mut Vec<X>, keep: &[bool]) {
            let mut k = keep.iter();
            v.retain(|_| *k.next().unwrap());
        }

        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        let gone = face_index(ids[0]);
        // Out of the mesh as `mend` takes a face whose re-mesh refused.
        let keep: Vec<bool> = mesh.face_of.iter().map(|f| *f != gone).collect();
        pick(&mut mesh.triangles, &keep);
        pick(&mut mesh.normals, &keep);
        pick(&mut mesh.face_of, &keep);
        mesh.chord_bound.retain(|c| c.0 != gone);
        let reason = TessError::Defect(TessDefect::Refinement { face: gone });
        let mut run = Run {
            mesh,
            params: Vec::new(),
            points: Points::default(),
            out: (),
            wire_points: 0,
            pinched: Vec::new(),
        };
        run.points.refused.push(RefusedFace { face: gone, reason });
        // The faces kept meet: the hole alone would pass.
        let kept_ids = kept(&ids, &run.points.refused);
        assert_eq!(kept_ids.len(), ids.len() - 1);
        assert!(meets(&body, &run.mesh, &kept_ids).is_ok());
        assert_eq!(whole(&mut run, Ok(Vec::new())).err(), Some(reason));
        // Taken: a second answer has nothing refused left.
        assert!(whole(&mut run, Ok(Vec::new())).is_ok());
        run.points.refused.push(RefusedFace { face: gone, reason });
        assert_eq!(
            whole(&mut run, Err(TessError::Cancelled)).err(),
            Some(TessError::Cancelled)
        );
    }

    /// A block's mesh passes the crack check; the same mesh with one triangle turned over
    /// is a crack on the edges along that triangle.
    #[test]
    fn a_triangle_turned_over_is_a_crack() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        assert_eq!(cracks(&body, &mesh, &ids), Ok(Met::default()));
        let [a, b, c] = mesh.triangles[0];
        mesh.triangles[0] = [a, c, b];
        assert!(matches!(
            cracks(&body, &mesh, &ids),
            Err(TessError::Defect(TessDefect::Crack { .. }))
        ));
    }

    /// A quarter disc of radius 10 with a notch cut from below, its corners at the arc's start
    /// standing 4 zones inside it, extruded 4 mm, and read into a document whose resolution
    /// is twice that gap: each cap is pinched at those corners (`tests/mend.rs`'s `notched`).
    fn touching() -> Brep {
        use scx_num::units::Resolution;
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};
        let mm = Length::from_mm;
        let gap = 4.0 * Resolution::DEFAULT.zone().mm();
        let doc = scx_brep::Document::default();
        let at = Point2::new;
        let t = 0.025;
        let r = (10.0 - gap) / (1.0 + t * t);
        let corner = at(r * (1.0 - t * t), r * 2.0 * t);
        let ends = [
            at(10.0, 0.0),
            at(0.0, 10.0),
            at(0.0, 0.0),
            at(4.0, 0.0),
            at(4.0, corner.y),
            corner,
            at(corner.x, 0.0),
        ];
        let mut ring = vec![Segment::arc(ends[2], ends[0], ends[1], Sense::Forward)];
        ring.extend((1..7).map(|k| Segment::line(ends[k], ends[(k + 1) % 7])));
        let region = Region::new(ring, vec![], doc.resolution()).unwrap();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let made = extrude(&region, &frame, Span::new(mm(0.0), mm(4.0)), &doc)
            .unwrap()
            .body;
        let text = scx_record::write_text(&made).unwrap();
        let coarse = scx_brep::Document::with_resolution(Resolution::new(mm(gap / 0.5)).unwrap());
        scx_record::read_text(&text, &coarse, scx_record::Limits::default()).unwrap()
    }

    /// Where the body touches itself along an upright edge at a pinched corner, a side of the
    /// edge's two walls' triangles (one each way round) and two of the round wall's (one each
    /// way round) is a pinch, not a crack. A fifth triangle there, the round wall's two the
    /// same way round, or the two of two faces, is still a crack; and a chord doubled beside
    /// the pinch is still found.
    #[test]
    fn a_touch_along_an_edge_is_a_pinch_and_nothing_beside_it_is() {
        let body = touching();
        let spec = TessSpec::new(Length::from_mm(0.5), body.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let mut ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        ids.sort_unstable();
        assert_eq!(cracks(&body, &mesh, &ids), Ok(Met::default()));
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id();
        let on_wall: Vec<&EdgePolyline> = wall
            .loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .filter_map(|e| mesh.edges.iter().find(|l| l.edge == edge_index(e)))
            .collect();
        let inside = |i: u32| {
            on_wall.iter().any(|l| {
                let n = l.points.len();
                l.points[1..n - 1].contains(&i)
            })
        };
        // An upright edge at a pinched corner: one segment, its ends inside the two arcs'
        // chords (not both inside one: a cap's edge between two pinched corners).
        let apart = |p: u32, q: u32| {
            !on_wall
                .iter()
                .any(|l| l.points.contains(&p) && l.points.contains(&q))
        };
        let upright = mesh
            .edges
            .iter()
            .find(|l| {
                matches!(l.points.as_slice(),
                    [p, q] if inside(*p) && inside(*q) && apart(*p, *q))
            })
            .unwrap();
        let (edge, [p, q]) = (upright.edge, [upright.points[0], upright.points[1]]);
        // A node of the wall on no polyline, so the sides to it are inside the wall.
        let polylines: Vec<u32> = mesh.edges.iter().flat_map(|l| l.points.clone()).collect();
        let free = |i: &u32| !polylines.contains(i);
        let wall_nodes = mesh.triangles.iter().zip(&mesh.face_of);
        let mut nodes = wall_nodes
            .filter(|(_, f)| **f == face_index(wall.id()))
            .flat_map(|(t, _)| *t);
        let x = nodes.find(free).unwrap();
        let y = nodes.find(|i| free(i) && *i != x).unwrap();
        let push = |mesh: &mut Mesh, t: [u32; 3], face: FaceId| {
            mesh.triangles.push(t);
            mesh.face_of.push(face_index(face));
        };
        let base = mesh.clone();
        push(&mut mesh, [p, q, x], wall.id());
        push(&mut mesh, [q, p, x], wall.id());
        let pinched = vec![PinchedSide { edge, ends: [p, q] }];
        let met = cracks(&body, &mesh, &ids).unwrap();
        assert_eq!(met.pinched, pinched);
        let crack = |m: &Mesh| {
            matches!(
                cracks(&body, m, &ids),
                Err(TessError::Defect(TessDefect::Crack { edge: e })) if e == edge
            )
        };
        // A fifth triangle on the side.
        let mut fifth = mesh.clone();
        push(&mut fifth, [p, q, y], wall.id());
        assert!(crack(&fifth));
        // The round wall's two the same way round.
        let mut same = base.clone();
        push(&mut same, [p, q, x], wall.id());
        push(&mut same, [p, q, y], wall.id());
        assert!(crack(&same));
        // The two of two faces.
        let mut two = base.clone();
        push(&mut two, [p, q, x], wall.id());
        push(&mut two, [q, p, x], cap);
        assert!(crack(&two));
        // A chord doubled beside the pinch: the side `q x` of `p q x` again the same way round.
        let mut doubled = mesh.clone();
        push(&mut doubled, [q, x, y], wall.id());
        let met = cracks(&body, &doubled, &ids).unwrap();
        assert_eq!(met.pinched, pinched);
        assert!(met.doubled.contains(&[q.min(x), q.max(x)]));
    }

    /// A side on two faces of a block is a fold only for a normal opposite the other face's
    /// triangle there, and never against a face's own triangles.
    #[test]
    fn a_fold_across_an_edge_is_found_against_the_other_face_alone() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let normal = |k: usize| {
            let [a, b, c] = mesh.triangles[k].map(|i| mesh.positions[i as usize]);
            (b - a).cross(c - a)
        };
        // The first triangle's side on an edge, and the other face's triangle there.
        let [a, b, c] = mesh.triangles[0];
        let (side, other, up) = [[a, b], [b, c], [c, a]]
            .into_iter()
            .find_map(|[p, q]| {
                let back = |t: &[u32; 3]| t.contains(&p) && t.contains(&q);
                let other = (1..mesh.triangles.len()).find(|&k| back(&mesh.triangles[k]))?;
                (mesh.face_of[other] != mesh.face_of[0]).then_some((
                    [p.min(q), p.max(q)],
                    other,
                    p < q,
                ))
            })
            .unwrap();
        let found_on = |normal: Vec3, face: FaceId, surface: Option<Vec3>| {
            let mut points = Points::default();
            points.vertices = body.vertices().len();
            points.beside.push(Beside {
                side,
                normal,
                face,
                up,
                surface,
            });
            let found = folded(&mesh, &points);
            let found = found.iter().map(|f| (f.face, f.side, f.across));
            found.collect::<Vec<_>>()
        };
        let found = |normal: Vec3, face: FaceId| found_on(normal, face, None);
        let (mine, n) = (mesh.face_of[0], normal(other));
        assert_eq!(
            found(-n, face_id(mine)),
            vec![(face_id(mine), side, Some(n))]
        );
        assert_eq!(found(normal(0), face_id(mine)), vec![]);
        assert_eq!(found(-normal(0), face_id(mesh.face_of[0])), vec![]);
        // PF4030: where the leaning face's own surface folds against the neighbour too, the
        // two meet at a knife edge finer than the mesh, which no cut mends: no fold. Where the
        // surface turns with the neighbour, the triangle alone folds: still one.
        assert_eq!(found_on(-n, face_id(mine), Some(-n)), vec![]);
        assert_eq!(
            found_on(-n, face_id(mine), Some(n)),
            vec![(face_id(mine), side, Some(n))]
        );
    }
}
