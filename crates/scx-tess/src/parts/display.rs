// Written for solidcorex. Apache-2.0.
//! First-round parts across consecutive display requests. Recheck the
//! wireframe and run the ordinary closure and repair passes every time.

use super::{Part, Parts};
use crate::curved::{Lines, Points, Rules};
use crate::face::flipped;
use crate::{EdgePolyline, Mesh, TessSpec};
use scx_brep::{Brep, Edge};
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use std::sync::Arc;

// Share the two display rounds' site allowance. A single large display
// may borrow the unused space without increasing the two-round bound.
const SITES: usize = 65_536;
fn remaining(other: usize) -> usize {
    (2 * SITES).saturating_sub(other)
}

/// Optional cache for [`crate::display_mesh_cached`]. A clone shares
/// immutable snapshots. Updating either copy leaves the other alone.
/// When alternating quality levels, one additional first round can
/// be kept for bodies with sampled edges, up to 65536 positions and
/// 131072 triangles in that round. Each hit is revalidated as usual.
/// Only successful first-round parts with no pending repairs are retained.
/// Requests with a minimum angle or a size field always run from scratch.
#[derive(Clone, Debug, Default)]
pub struct DisplayCache {
    last: Option<Arc<Snapshot>>,
    other: Option<(Arc<Snapshot>, SampleGrids)>,
    reused: usize,
    replayed: usize,
    triangle_checks: usize,
    lattice_points: usize,
    available: usize,
    reused_edges: usize,
    reused_edge_points: usize,
    grids: SampleGrids,
    reused_grids: usize,
}

type SampleGrids = Arc<std::collections::BTreeMap<scx_brep::FaceId, crate::grid::SampleGrid>>;

#[derive(Debug)]
struct Snapshot {
    retainable: bool,
    sites: usize,
    body: Brep,
    spec: TessSpec,
    most: f64,
    positions: Vec<Point3>,
    edges: Vec<EdgePolyline>,
    params: Vec<Vec<f64>>,
    parts: Vec<Option<Part>>,
}

impl Snapshot {
    // Deletion changes dense ranks, but surviving ids can still match.
    fn rank(&self, hint: usize, id: usize) -> Option<usize> {
        if self.edges.get(hint).is_some_and(|e| e.edge.index() == id) {
            Some(hint)
        } else {
            self.edges
                .binary_search_by_key(&id, |e| e.edge.index())
                .ok()
        }
    }
}

fn bits(p: Point3) -> [u64; 3] {
    p.to_array().map(f64::to_bits)
}

impl DisplayCache {
    /// Edges whose interior points were read from the previous wire.
    #[must_use]
    pub const fn reused_edges(&self) -> usize {
        self.reused_edges
    }

    /// Interior wire points read at identical curve parameters,
    /// including individual samples on edges whose spacing changed.
    #[must_use]
    pub const fn reused_edge_points(&self) -> usize {
        self.reused_edge_points
    }

    /// Sampled spline grids whose lattice and chart were retained.
    /// Their final triangles may still require refinement.
    #[must_use]
    pub const fn reused_grids(&self) -> usize {
        self.reused_grids
    }

    // Choose the previous round before preparing spline grids. An
    // exact spec match only selects a candidate. Edges, face content,
    // thresholds and the current wire are still checked on every call.
    fn select(&mut self, body: &Brep, spec: &TessSpec) {
        let eligible = spec.min_angle().is_none() && spec.size_field().is_none();
        let Some(last) = self
            .last
            .as_ref()
            .filter(|s| eligible && s.body.resolution() == body.resolution())
        else {
            self.other = None;
            return;
        };
        if last.spec == *spec {
            return;
        }
        let keep = last
            .retainable
            .then(|| (Arc::clone(last), Arc::clone(&self.grids)));
        if let Some((round, grids)) = self.other.take().filter(|(s, _)| s.spec == *spec) {
            self.last = Some(round);
            self.grids = grids;
        }
        self.other = keep;
    }

    // Prime the cells on the normal face walk, before edges ask for
    // their sizes. No extra traversal for bodies without splines.
    pub(crate) fn plan_grids<'a>(
        &'a mut self,
        body: &Brep,
        spec: &'a TessSpec,
        grids: &'a crate::grid::Grids,
    ) -> impl FnMut(scx_brep::Face<'_>) + 'a {
        self.select(body, spec);
        self.reused_grids = 0;
        let old = std::mem::take(&mut self.grids);
        let eligible = spec.min_angle().is_none() && spec.size_field().is_none();
        let prior = self
            .last
            .as_ref()
            .filter(|s| s.body.resolution() == body.resolution());
        let (kept, next) = (&mut self.reused_grids, &mut self.grids);
        move |f| {
            if !eligible || !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
                return;
            }
            let prev = prior
                .and_then(|s| s.body.face(f.id()))
                // Grid::sampled rechecks the trimmed parameter box. A
                // different inner loop need not invalidate the net itself.
                .filter(|before| f.surface() == before.surface())
                .and_then(|_| old.get(&f.id()));
            if let Some((grid, reused)) = grids.prepare(f, spec, prev) {
                *kept += usize::from(reused);
                Arc::make_mut(next).insert(f.id(), grid);
            }
        }
    }

    pub(crate) fn start_wire(&mut self, body: &Brep, spec: &TessSpec) {
        self.reused_edges = 0;
        self.reused_edge_points = 0;
        if spec.min_angle().is_some()
            || spec.size_field().is_some()
            || self
                .last
                .as_ref()
                .is_some_and(|old| old.body.resolution() != body.resolution())
        {
            self.last = None;
        }
    }

    // The new incident faces and body size may ask different spacing.
    // Always plan and charge it. Only replay evaluation of the same
    // curve at exactly the same parameters, before trimming at the ends.
    pub(crate) fn edge_points(
        &mut self,
        e: Edge<'_>,
        hint: usize,
        params: &[f64],
    ) -> Option<Vec<Point3>> {
        let old = self.last.as_ref()?;
        let j = old.rank(hint, e.id().index())?;
        let prior = old.params.get(j)?;
        if prior.is_empty() || !e.same_content(old.body.edge(e.id())?) {
            return None;
        }
        // A shared cut can interrupt the run of wire samples.
        let [_, interior @ .., _] = old.edges.get(j)?.points.as_slice() else {
            return None;
        };
        let start = *interior.first()? as usize;
        let range = start..start.checked_add(prior.len())?;
        if !interior.iter().map(|&i| i as usize).eq(range.clone()) {
            return None;
        }
        let points = old.positions.get(range)?;
        if prior.len() == params.len()
            && prior
                .iter()
                .zip(params)
                .all(|(a, b)| a.to_bits() == b.to_bits())
        {
            self.reused_edges += 1;
            self.reused_edge_points += params.len();
            return Some(points.to_vec());
        }
        let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
            return None;
        };

        // Refinement and coarsening can retain only part of a run.
        // Merge in parameter order. A near match is a fresh evaluation.
        let mut saved = prior.iter().zip(points).peekable();
        let mut result = Vec::with_capacity(params.len());
        for &t in params {
            while saved.peek().is_some_and(|(u, _)| u.total_cmp(&t).is_lt()) {
                saved.next();
            }
            if let Some((_, point)) = saved.next_if(|(u, _)| u.to_bits() == t.to_bits()) {
                self.reused_edge_points += 1;
                result.push(*point);
            } else {
                result.push(curve.point(t));
            }
        }
        Some(result)
    }

    /// Number of faces put back in the last call's first round, before
    /// checking how they meet. An edge cut may require another round.
    #[must_use]
    pub const fn reused_faces(&self) -> usize {
        self.reused
    }

    /// Initial point insertions retained inside planar faces which needed
    /// meshing, excluding whole faces counted by [`Self::reused_faces`].
    #[must_use]
    pub const fn reused_insertions(&self) -> usize {
        self.replayed
    }

    /// Interior triangles whose surface bounds were reused while
    /// remeshing curved faces, excluding whole faces counted above.
    #[must_use]
    pub const fn reused_triangle_checks(&self) -> usize {
        self.triangle_checks
    }

    /// Previously evaluated interior positions used when remeshing
    /// sampled grids, excluding reuse of entire faces.
    #[must_use]
    pub const fn reused_lattice_points(&self) -> usize {
        self.lattice_points
    }

    pub(crate) fn prepare_interior(&self, face: scx_brep::FaceId, points: &mut Points) {
        points.interior.allowance = self.available.min(SITES);
        let prior = self
            .last
            .as_ref()
            .and_then(|s| s.parts.get(face.index()))
            .and_then(Option::as_ref);
        points.interior.prior = prior.and_then(|p| p.notes.interior.clone());
        points.interior.previous = prior.and_then(|p| p.notes.checks.clone());
    }

    pub(crate) fn charge_interior(&mut self, points: &Points) {
        self.lattice_points += points.interior.samples;
        if let Some(data) = &points.interior.checks {
            self.available = self.available.saturating_sub(data.len());
            self.triangle_checks += data.hits;
        }
        if let Some(data) = &points.interior.made {
            self.available = self.available.saturating_sub(data.len());
            self.replayed += data.reused();
        }
    }

    pub(crate) fn begin(
        &mut self,
        body: &Brep,
        spec: &TessSpec,
        most: f64,
        mesh: &Mesh,
        lines: &Lines<'_>,
        parts: &mut Parts,
    ) {
        self.reused = 0;
        self.replayed = 0;
        self.triangle_checks = 0;
        self.lattice_points = 0;
        // Bound the additional history independently of the face count.
        self.available = if spec.min_angle().is_none() && spec.size_field().is_none() {
            remaining(self.other.as_ref().map_or(0, |(s, _)| s.sites))
        } else {
            0
        };
        let Some(old) = self.last.as_ref() else {
            return;
        };
        let changed_spec = old.spec != *spec;
        // A changed edge can shift the indices of every later sample.
        // Match a whole line at once, including its curve parameters.
        // A common point must keep one image and the numbering must
        // preserve order, as it does between rounds in Parts::keep.
        let mut stable = vec![None; body.edge_slots()];
        let mut moved = vec![None; old.positions.len()];
        for (i, line) in mesh.edges.iter().enumerate() {
            let Some(j) = old.rank(i, line.edge.index()) else {
                continue;
            };
            let Some(before) = old.edges.get(j) else {
                continue;
            };
            if before.chord != line.chord
                || before.points.len() != line.points.len()
                || old.params.get(j) != lines.params.get(i)
            {
                continue;
            }
            let pairs = before.points.iter().zip(&line.points);
            if !pairs.clone().all(|(&x, &y)| {
                old.positions
                    .get(x as usize)
                    .zip(mesh.positions.get(y as usize))
                    .is_some_and(|(a, b)| bits(*a) == bits(*b))
            }) {
                continue;
            }
            for (&x, &y) in pairs {
                let Some(slot) = moved.get_mut(x as usize) else {
                    return;
                };
                if slot.replace(y).is_some_and(|was| was != y) {
                    // A split vertex has no single image. Only faces
                    // touching it must be remeshed.
                    *slot = Some(u32::MAX);
                }
            }
            if let Some(s) = stable.get_mut(line.edge.index()) {
                *s = Some(j);
            }
        }
        let ordered =
            !moved.contains(&Some(u32::MAX)) && moved.iter().flatten().is_sorted_by(|a, b| a < b);
        let mut boundary = Vec::new();
        let Ok(wire) = u32::try_from(mesh.positions.len()) else {
            return;
        };
        parts.kept.resize_with(body.face_slots(), || None);
        for f in body.faces() {
            let i = f.id().index();
            let Some(part) = old.parts.get(i).and_then(Option::as_ref) else {
                continue;
            };
            let Some(prior) = old.body.face(f.id()) else {
                continue;
            };
            if !f.same_content(prior) || flipped(f) != flipped(prior) {
                continue;
            }
            // Match decisions, not just the final error. Coarsening can
            // remove an interior point even if every old triangle passes.
            if matches!(f.surface(), Surface::Plane(_)) {
                if changed_spec
                    && !part
                        .notes
                        .flat_areas
                        .is_some_and(|range| range.accepts(spec.chord().mm()))
                {
                    continue;
                }
            } else if changed_spec || old.most != most {
                let unchanged_limits = !changed_spec
                    && matches!(f.surface(), Surface::Cylinder(_))
                    && Rules::of(f.surface(), spec).is_some_and(|rules| {
                        let step = |limit| rules.clone().with_most(limit).spacing([0.0; 2]);
                        step(old.most) == step(most)
                    });
                if !unchanged_limits
                    && ((changed_spec
                        && (old.spec.angle().is_some()
                            || spec.angle().is_some()
                            || old.spec.edge_length() != spec.edge_length()))
                        || !part
                            .notes
                            .structured
                            .as_ref()
                            .is_some_and(|grid| grid.accepts(f.surface(), spec, most)))
                {
                    continue;
                }
            }
            boundary.clear();
            if f.uses().zip(prior.uses()).all(|(a, b)| {
                let e = a.edge();
                let Some(&Some(j)) = stable.get(e.id().index()) else {
                    return false;
                };
                if !ordered && let Some(line) = old.edges.get(j) {
                    boundary.extend_from_slice(&line.points);
                }
                e.id() == b.edge().id() && e.same_content(b.edge())
            }) && let Some(slot) = parts.kept.get_mut(i)
            {
                if !ordered && !ordered_on(&mut boundary, &moved) {
                    continue;
                }
                let mut part = part.clone();
                let from = part.from;
                if !part.renumber(|idx| {
                    if idx >= from {
                        (idx - from).checked_add(wire)
                    } else {
                        moved.get(idx as usize).copied().flatten()
                    }
                }) {
                    continue;
                }
                if let Some(data) = &part.notes.checks {
                    self.available = self.available.saturating_sub(data.len());
                }
                if let Some(data) = &part.notes.interior {
                    self.available = self.available.saturating_sub(data.len());
                }
                part.from = wire;
                *slot = Some(part);
                self.reused += 1;
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn finish(
        &mut self,
        body: &Brep,
        spec: &TessSpec,
        most: f64,
        wire: usize,
        mesh: &Mesh,
        lines: &Lines<'_>,
        points: &Points,
        parts: &Parts,
    ) {
        // Quality refinement can change later decisions even if the
        // samples around a face agree. Do not retain such a round.
        if spec.min_angle().is_some() || spec.size_field().is_some() {
            return;
        }
        let mut saved = Vec::new();
        saved.resize_with(body.face_slots(), || None);
        for m in &parts.made {
            if m.notes.made.is_err()
                || m.notes.unresolved != 0
                || m.end.unresolved != 0
                || m.end.splits != m.at.splits
                || m.end.stations != m.at.stations
                || m.at.flat != m.end.flat
            {
                continue;
            }
            if let Some(slot) = saved.get_mut(m.face.index()) {
                *slot = Part::of(m.clone(), mesh, points);
            }
        }
        // Count only histories actually kept. Unmeshed faces and ones
        // awaiting repairs can spend working space without entering the
        // snapshot. Leave room for a full round at the other quality.
        let sites = saved
            .iter()
            .flatten()
            .map(|p| {
                p.notes.interior.as_ref().map_or(0, |i| i.len())
                    + p.notes.checks.as_ref().map_or(0, |c| c.len())
            })
            .sum();
        let retainable = sites <= SITES
            && mesh.positions.len() <= 65536
            && mesh.triangles.len() <= 131072
            && saved.len() <= 65536
            && mesh.edges.len() <= 65536
            && lines.params.iter().any(|p| !p.is_empty());
        self.last = Some(Arc::new(Snapshot {
            retainable,
            sites,
            body: body.clone(),
            spec: spec.clone(),
            most,
            positions: mesh.positions.iter().take(wire).copied().collect(),
            edges: mesh.edges.clone(),
            params: lines.params.to_vec(),
            parts: saved,
        }));
    }
}

// Numbering on other faces cannot affect this face's tie breaks.
fn ordered_on(boundary: &mut Vec<u32>, moved: &[Option<u32>]) -> bool {
    boundary.sort_unstable();
    boundary.dedup();
    let mut prev = None;
    boundary.iter().all(|&x| {
        let Some(&Some(y)) = moved.get(x as usize) else {
            return false;
        };
        y != u32::MAX && prev.replace(y).is_none_or(|p| p < y)
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use crate::{display_mesh, display_mesh_cached};
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{block, cylinder};

    #[test]
    fn an_interrupted_wire_sample_run_is_not_a_slice() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let spec = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let body = cylinder(&Frame::WORLD, mm(3.), mm(8.), &doc).unwrap().body;
        let mut cache = DisplayCache::default();
        let stop = Stop::new();
        display_mesh_cached(&body, &spec, &mut cache, &mut Budget::unlimited(), &stop).unwrap();
        let saved = cache.last.as_ref().unwrap();
        let (rank, params) = saved
            .params
            .iter()
            .enumerate()
            .find(|(_, p)| p.len() > 2)
            .unwrap();
        let params = params.clone();
        let edge = body.edges().nth(rank).unwrap();
        assert!(cache.edge_points(edge, rank, &params).is_some());
        // Model a shared cut at a different wire index. Parameters and
        // endpoints are unchanged, but reading through the first index
        // would now silently substitute a different sample.
        let saved = Arc::get_mut(cache.last.as_mut().unwrap()).unwrap();
        let line = saved.edges.get_mut(rank).unwrap();
        let shared = *line.points.first().unwrap();
        *line.points.get_mut(2).unwrap() = shared;
        assert!(cache.edge_points(edge, rank, &params).is_none());
    }

    #[test]
    fn vertex_conflicts_only_affect_their_own_boundaries() {
        let map = [Some(1), Some(0), Some(2), Some(u32::MAX), Some(4), Some(4)];
        assert!(ordered_on(&mut vec![4, 2, 1, 2], &map));
        assert!(!ordered_on(&mut vec![1, 0], &map));
        assert!(!ordered_on(&mut vec![2, 3], &map));
        assert!(!ordered_on(&mut vec![4, 5], &map));
    }

    #[test]
    fn renumbering_two_vertices_keeps_distant_faces() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let spec = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let body = block(&Frame::WORLD, [mm(10.); 3], &doc).unwrap().body;
        let mut edit = body.edit();
        let edge = body.edges().next().unwrap();
        let [a, b] = edge.ends();
        edit.vertex_mut(a).unwrap().point = edge.end().point();
        edit.vertex_mut(b).unwrap().point = edge.start().point();
        for e in body.edges() {
            edit.edge_mut(e.id()).unwrap().ends = e.ends().map(|v| {
                if v == a {
                    b
                } else if v == b {
                    a
                } else {
                    v
                }
            });
        }
        let (after, _) = edit.finish(&doc).unwrap();
        let mut cache = DisplayCache::default();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        display_mesh_cached(&body, &spec, &mut cache, &mut budget, &stop).unwrap();
        let got = display_mesh_cached(&after, &spec, &mut cache, &mut budget, &stop).unwrap();
        assert_eq!(
            got,
            display_mesh(&after, &spec, &mut budget, &stop).unwrap()
        );
        assert!((1..body.faces().len()).contains(&cache.reused_faces()));
    }

    #[test]
    fn curved_parts_and_wires_match_fresh_displays() {
        use scx_testkit::bodies::made::{cone, sphere, torus};
        let doc = Document::default();
        let mm = Length::from_mm;
        let spec = TessSpec::new(mm(0.05), doc.resolution()).unwrap();
        let stop = Stop::new();
        let mut cache = DisplayCache::default();
        for body in [
            sphere(&Frame::WORLD, mm(3.), &doc).unwrap().body,
            torus(&Frame::WORLD, mm(6.), mm(2.), &doc).unwrap().body,
            cone(&Frame::WORLD, [mm(5.), mm(3.)], mm(6.), &doc)
                .unwrap()
                .body,
        ] {
            let mut fresh = Budget::unlimited();
            let expected = display_mesh(&body, &spec, &mut fresh, &stop).unwrap();
            for repeated in [false, true] {
                let mut budget = Budget::new(fresh.used());
                let got =
                    display_mesh_cached(&body, &spec, &mut cache, &mut budget, &stop).unwrap();
                assert_eq!(got, expected);
                assert_eq!(budget.used(), fresh.used());
                if repeated {
                    assert_eq!(cache.reused_faces(), body.faces().len());
                    assert!(cache.reused_edges() > 0);
                }
            }
        }
    }

    #[test]
    fn alternate_displays_share_the_bounded_site_history() {
        use scx_testkit::bodies::made::cut_sphere;
        let doc = Document::default();
        let mm = Length::from_mm;
        let body = cut_sphere(&Frame::WORLD, mm(10.), mm(6.), &doc)
            .unwrap()
            .body;
        let stop = Stop::new();
        let mut cache = DisplayCache::default();
        for (i, c) in [0.02, 0.04, 0.02, 0.04, 0.025].into_iter().enumerate() {
            let spec = TessSpec::new(mm(c), doc.resolution()).unwrap();
            let mut plain = Budget::unlimited();
            let expected = display_mesh(&body, &spec, &mut plain, &stop).unwrap();
            let mut budget = Budget::new(plain.used());
            let got = display_mesh_cached(&body, &spec, &mut cache, &mut budget, &stop).unwrap();
            assert_eq!(got, expected);
            assert_eq!(budget.used(), plain.used());
            let primary = cache.last.as_ref().unwrap().sites;
            let reserved = cache.other.as_ref().map_or(0, |(s, _)| s.sites);
            assert!(primary > 0);
            assert_eq!(reserved > 0, i != 0);
            assert_eq!(cache.available + primary + reserved, 2 * SITES);
        }
        assert_eq!(remaining(0), 2 * SITES);
        assert_eq!(remaining(SITES), SITES);
        assert_eq!(remaining(2 * SITES), 0);
    }

    #[test]
    fn changing_chord_keeps_independent_triangle_decisions() {
        use scx_testkit::bodies::made::cut_sphere;
        let doc = Document::default();
        let mm = Length::from_mm;
        let cut = |y| {
            cut_sphere(&Frame::WORLD, mm(10.), mm(y), &doc)
                .unwrap()
                .body
        };
        let (a, b) = (cut(6.), cut(5.9));
        let stop = Stop::new();
        let mut cache = DisplayCache::default();
        let mut counts = Vec::new();
        for (body, chord) in [(&a, 0.01), (&b, 0.0102), (&a, 0.0099), (&b, 0.01)] {
            let spec = TessSpec::new(mm(chord), doc.resolution()).unwrap();
            let mut fresh = Budget::unlimited();
            let expected = display_mesh(body, &spec, &mut fresh, &stop).unwrap();
            let mut budget = Budget::new(fresh.used());
            let got = display_mesh_cached(body, &spec, &mut cache, &mut budget, &stop).unwrap();
            assert_eq!(got, expected);
            assert_eq!(fresh.used(), budget.used());
            if !counts.is_empty() {
                assert!(cache.reused_lattice_points() > 0);
            }
            counts.push(cache.reused_triangle_checks());
        }
        assert!(counts.into_iter().skip(1).all(|n| n > 100));
    }

    #[test]
    fn moving_a_trim_only_rechecks_changed_lattice_triangles() {
        use scx_testkit::bodies::made::cut_sphere;
        let doc = Document::default();
        let mm = Length::from_mm;
        let cut = |radius, offset| {
            cut_sphere(&Frame::WORLD, mm(radius), mm(offset), &doc)
                .unwrap()
                .body
        };
        let a = cut(10., 6.);
        let b = cut(10., 5.9);
        let other = cut(10.2, 5.9);
        let spec = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let coarse = TessSpec::new(mm(0.025), doc.resolution()).unwrap();
        let angle = spec.clone().with_angle(0.3).unwrap();
        let stop = Stop::new();
        let mut cache = DisplayCache::default();
        for (body, ask, reuse) in [
            (&a, &spec, false),
            (&b, &spec, true),
            (&a, &spec, true),
            (&a, &spec, false),
            (&b, &angle, false),
            (&a, &coarse, false),
            (&other, &coarse, false),
        ] {
            let mut fresh = Budget::unlimited();
            let expected = display_mesh(body, ask, &mut fresh, &stop).unwrap();
            let mut limited = Budget::new(fresh.used() - 1);
            let mut cold = Budget::new(fresh.used() - 1);
            assert_eq!(
                display_mesh_cached(body, ask, &mut cache.clone(), &mut limited, &stop)
                    .unwrap_err(),
                display_mesh(body, ask, &mut cold, &stop).unwrap_err()
            );
            assert_eq!(limited.used(), cold.used());
            let mut budget = Budget::new(fresh.used());
            let got = display_mesh_cached(body, ask, &mut cache, &mut budget, &stop).unwrap();
            assert_eq!(got, expected);
            assert_eq!(budget.used(), fresh.used());
            if reuse {
                assert!(cache.reused_triangle_checks() > 100);
                assert!(cache.reused_triangle_checks() < got.0.triangles().len());
            } else {
                assert_eq!(cache.reused_triangle_checks(), 0);
            }
        }
    }

    #[test]
    fn curved_thresholds_match_fresh_displays_in_both_directions() {
        use scx_testkit::bodies::made::{cone, sphere, torus};
        let doc = Document::default();
        let mm = Length::from_mm;
        let stop = Stop::new();
        for body in [
            sphere(&Frame::WORLD, mm(3.), &doc).unwrap().body,
            torus(&Frame::WORLD, mm(6.), mm(2.), &doc).unwrap().body,
            cone(&Frame::WORLD, [mm(5.), mm(3.)], mm(6.), &doc)
                .unwrap()
                .body,
            cylinder(&Frame::WORLD, mm(3.), mm(0.25), &doc)
                .unwrap()
                .body,
            cylinder(&Frame::WORLD, mm(3.), mm(18.), &doc).unwrap().body,
        ] {
            let mut cache = DisplayCache::default();
            let chords = [0.05, 0.050001, 0.049, 0.03, 0.030001, 0.04, 0.08];
            for chord in chords.into_iter().chain(chords.into_iter().rev()) {
                let spec = TessSpec::new(mm(chord), doc.resolution()).unwrap();
                let mut fresh = Budget::unlimited();
                let expected = display_mesh(&body, &spec, &mut fresh, &stop).unwrap();
                let mut budget = Budget::new(fresh.used());
                let got =
                    display_mesh_cached(&body, &spec, &mut cache, &mut budget, &stop).unwrap();
                assert_eq!(got, expected);
                assert_eq!(budget.used(), fresh.used());
                if chord == 0.050001
                    && body
                        .faces()
                        .any(|f| matches!(f.surface(), Surface::Torus(_)))
                {
                    assert_eq!(cache.reused_faces(), body.faces().len());
                }
            }
        }
    }

    #[test]
    fn changing_spacing_reuses_the_common_wire_points() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let stop = Stop::new();
        let body = cylinder(&Frame::WORLD, mm(3.), mm(8.), &doc).unwrap().body;
        let mut cache = DisplayCache::default();
        for chord in [0.01, 0.0025, 0.01] {
            // Compare against a cache containing just the previous spacing.
            cache.other = None;
            let before = cache.last.clone();
            let spec = TessSpec::new(mm(chord), doc.resolution()).unwrap();
            let mut plain = Budget::unlimited();
            let want = display_mesh(&body, &spec, &mut plain, &stop).unwrap();
            let mut warm = Budget::new(plain.used());
            let got = display_mesh_cached(&body, &spec, &mut cache, &mut warm, &stop).unwrap();
            assert_eq!(got, want);
            assert_eq!(plain.used(), warm.used());
            if let Some(old) = before {
                let next = cache.last.as_ref().unwrap();
                let mut expected = 0;
                let mut partial = 0;
                for (a, b) in old.params.iter().zip(&next.params) {
                    let matched = b
                        .iter()
                        .filter(|t| a.iter().any(|u| u.to_bits() == t.to_bits()))
                        .count();
                    if a.len() != b.len() && matched != 0 {
                        partial += 1;
                    }
                    expected += matched;
                }
                assert!(partial >= 2);
                assert_eq!(cache.reused_edge_points(), expected);
            }
        }
    }

    #[test]
    fn alternating_quality_rechecks_the_matched_wire() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let stop = Stop::new();
        let mut cache = DisplayCache::default();
        for (h, chord, kept) in [
            (8., 0.01, 0),
            (8., 0.0025, 0),
            (8., 0.01, 3),
            (10., 0.0025, 1),
            (8., 0.01, 3),
        ] {
            let body = cylinder(&Frame::WORLD, mm(3.), mm(h), &doc).unwrap().body;
            let spec = TessSpec::new(mm(chord), doc.resolution()).unwrap();
            let mut plain = Budget::unlimited();
            let want = display_mesh(&body, &spec, &mut plain, &stop).unwrap();
            let mut warm = Budget::new(plain.used());
            let got = display_mesh_cached(&body, &spec, &mut cache, &mut warm, &stop).unwrap();
            assert_eq!(got, want);
            assert_eq!(plain.used(), warm.used());
            assert_eq!(cache.reused_faces(), kept);
        }
    }

    #[test]
    fn cached_first_round_matches_a_fresh_display() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let spec = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let shaft = |h| cylinder(&Frame::WORLD, mm(5.), mm(h), &doc).unwrap().body;
        let mut cache = DisplayCache::default();
        let stop = Stop::new();
        let check = |cache: &mut DisplayCache, b: &Brep, s: &TessSpec| {
            let full = display_mesh(b, s, &mut Budget::unlimited(), &stop).unwrap();
            let kept = display_mesh_cached(b, s, cache, &mut Budget::unlimited(), &stop).unwrap();
            assert_eq!(kept, full);
            cache.reused_faces()
        };
        let a = shaft(6.);
        assert_eq!(check(&mut cache, &a, &spec), 0);
        let mut fork = cache.clone();
        let b = shaft(8.);
        assert_eq!(check(&mut cache, &b, &spec), 1);
        assert_eq!(check(&mut fork, &a, &spec), 3);
        let adjusted = TessSpec::new(mm(0.010001), doc.resolution()).unwrap();
        assert_eq!(check(&mut cache, &b, &adjusted), 3);
        assert!(cache.reused_edges() >= 2);
        let finer = TessSpec::new(mm(0.005), doc.resolution()).unwrap();
        assert_eq!(check(&mut cache, &b, &finer), 0);
        let thin = shaft(0.25);
        let mut walls = DisplayCache::default();
        assert_eq!(check(&mut walls, &thin, &spec), 0);
        assert_eq!(check(&mut walls, &thin, &adjusted), 3);
        assert_eq!(check(&mut walls, &thin, &spec), 3);
        assert_eq!(check(&mut walls, &thin, &finer), 0);
        let other = block(&Frame::WORLD, [mm(10.); 3], &doc).unwrap().body;
        assert_eq!(check(&mut cache, &other, &finer), 0);
        let shaped = spec.clone().with_min_angle(0.35).unwrap();
        assert_eq!(check(&mut fork, &a, &shaped), 0);
        assert_eq!(check(&mut fork, &a, &shaped), 0);
        let cancelled = Stop::new();
        cancelled.set();
        assert!(
            display_mesh_cached(&a, &spec, &mut cache, &mut Budget::unlimited(), &cancelled)
                .is_err()
        );
        assert_eq!(check(&mut cache, &other, &finer), 6);
    }

    #[test]
    fn changing_chord_preserves_only_equivalent_flat_fills() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let mut cache = DisplayCache::default();
        let stop = Stop::new();
        let b = block(&Frame::WORLD, [mm(10.), mm(2.), mm(1.)], &doc)
            .unwrap()
            .body;
        for (i, chord) in [0.01, 0.02, 0.001, 0.1, 0.01].into_iter().enumerate() {
            let spec = TessSpec::new(mm(chord), doc.resolution()).unwrap();
            let mut fresh = Budget::unlimited();
            let want = display_mesh(&b, &spec, &mut fresh, &stop).unwrap();
            let mut exact = Budget::new(fresh.used());
            let got = display_mesh_cached(&b, &spec, &mut cache, &mut exact, &stop).unwrap();
            assert_eq!(got, want);
            assert_eq!(fresh.used(), exact.used());
            if i != 0 {
                assert_eq!(cache.reused_faces(), 6);
            }
        }
        // The chord threshold sweeps over every original triangle.
        let small = block(&Frame::WORLD, [mm(1.), mm(0.01), mm(0.005)], &doc)
            .unwrap()
            .body;
        let mut cache = DisplayCache::default();
        for chord in [0.01, 1000., 0.01] {
            let spec = TessSpec::new(mm(chord), doc.resolution()).unwrap();
            let mut work = Budget::unlimited();
            let want = display_mesh(&small, &spec, &mut work, &stop).unwrap();
            let got = display_mesh_cached(&small, &spec, &mut cache, &mut work, &stop).unwrap();
            assert_eq!(got, want);
            assert_eq!(cache.reused_faces(), 0);
        }
    }

    #[test]
    fn moving_one_outline_vertex_reuses_part_of_the_cap() {
        use scx_num::vector2d::Point2;
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};

        let doc = Document::default();
        let mm = Length::from_mm;
        let spec = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let mut cache = DisplayCache::default();
        let stop = Stop::new();
        for change in [0., 0.01, -0.01] {
            let at = |i: i32| {
                let t = f64::from(i % 600) * std::f64::consts::TAU / 600.;
                let r = 100.
                    + if i == 42 {
                        change
                    } else if i % 2 == 0 {
                        1.
                    } else {
                        0.
                    };
                Point2::new(r * scx_num::fmath::cos(t), r * scx_num::fmath::sin(t))
            };
            let outer = (0..600).map(|i| Segment::line(at(i), at(i + 1))).collect();
            let section = Region::new(outer, vec![], doc.resolution()).unwrap();
            let b = extrude(&section, &Frame::WORLD, Span::new(mm(0.), mm(10.)), &doc)
                .unwrap()
                .body;
            let mut work = Budget::unlimited();
            let expected = display_mesh(&b, &spec, &mut work, &stop).unwrap();
            let mut budget = Budget::new(work.used());
            let actual = display_mesh_cached(&b, &spec, &mut cache, &mut budget, &stop).unwrap();
            assert_eq!(actual, expected);
            assert_eq!(budget.used(), work.used());
            if change != 0. {
                assert!(cache.reused_insertions() > 0);
            }
        }
    }

    #[test]
    fn cylinder_spacing_and_budget_follow_the_current_display() {
        use scx_num::{frame::Sense, vector2d::Point2};
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};

        let doc = Document::default();
        let mm = Length::from_mm;
        let plate = |width: f64, drag: f64| {
            let pt = Point2::new;
            let [a, b, c, d] = [pt(0., 0.), pt(width, 0.), pt(width, 60.), pt(0., 60.)];
            let outer = [(a, b), (b, c), (c, d), (d, a)]
                .into_iter()
                .map(|(p, q)| Segment::line(p, q))
                .collect();
            let holes = (0..25)
                .map(|i| {
                    let x = 10. + 20. * f64::from(i % 5);
                    let y = 6. + 12. * f64::from(i / 5);
                    let by = if i == 0 { drag } else { 0. };
                    vec![Segment::circle(
                        pt(x - 0.2 * by, y - 0.1 * by),
                        2.,
                        Sense::Reversed,
                    )]
                })
                .collect();
            let section = Region::new(outer, holes, doc.resolution()).unwrap();
            extrude(&section, &Frame::WORLD, Span::new(mm(0.), mm(10.)), &doc)
                .unwrap()
                .body
        };
        let stop = Stop::new();
        let fine = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let coarse = TessSpec::new(mm(0.05), doc.resolution())
            .unwrap()
            .with_angle(0.35)
            .unwrap();
        for spec in [&fine, &coarse] {
            let mut cache = DisplayCache::default();
            for (width, drag) in [
                (100., 0.),
                (120., 0.),
                (102.895, 0.),
                (102.895, 1.),
                (102.895, 2.),
            ] {
                let body = plate(width, drag);
                let mut fresh = Budget::unlimited();
                let expected = display_mesh(&body, spec, &mut fresh, &stop).unwrap();
                for repeated in [false, true] {
                    let mut budget = Budget::new(fresh.used());
                    let actual =
                        display_mesh_cached(&body, spec, &mut cache, &mut budget, &stop).unwrap();
                    assert!(
                        actual == expected,
                        "width {width}, drag {drag}, repeated {repeated}"
                    );
                    assert_eq!(budget.used(), fresh.used());
                    if !repeated && drag > 0. && spec == &fine {
                        assert!(cache.reused_insertions() > 0);
                    }
                    if repeated || drag > 0. {
                        assert!(cache.reused_faces() >= 24);
                        assert!(cache.reused_edges() >= 48);
                    }
                }
            }
            let body = plate(102.895, 2.);
            let mut full = Budget::unlimited();
            display_mesh(&body, spec, &mut full, &stop).unwrap();
            for limit in [0, 1, full.used() * 9 / 10, full.used() - 1] {
                let mut fresh = Budget::new(limit);
                let mut warm = Budget::new(limit);
                let expected = display_mesh(&body, spec, &mut fresh, &stop).unwrap_err();
                let err =
                    display_mesh_cached(&body, spec, &mut cache, &mut warm, &stop).unwrap_err();
                assert_eq!(err, expected);
                assert_eq!(warm.used(), fresh.used());
            }
        }
    }
}
