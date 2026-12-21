// Written for solidcorex. Apache-2.0.
//! Keep local triangle readings through trim edits. Sampled nets use a
//! compact lattice index. Analytic displays can also revisit triangles
//! from later rounds and points on a wire, with their full input state.

use super::{Held, NormalRead, Point2, Point3, Points, Read, Rules, SLACK, Surface, Vec3};
use crate::sampled::Limits;
use std::cell::OnceCell;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::hash::BuildHasherDefault;
use std::sync::Arc;

// Two slots per vertex (about two triangles per point on a large grid).
// Overflow is just a miss. Keep the actual order, even the first corner:
// rotating a triangle can change the last bit of its bound.
#[derive(Clone, Copy, Debug, Default)]
struct Entry {
    corners: [u16; 3],
    leans: bool,
    valid: bool,
    sag: f64,
}

// The inputs of the bound, including the sampled fallback. The body's
// spacing cap only places points; the refinement cap governs later rounds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Bounds {
    Analytic {
        zone: f64,
        chord: f64,
        edge: Option<f64>,
        angle: Option<f64>,
        floor: f64,
        folds: bool,
    },
    Sampled {
        zone: f64,
        chord: f64,
        edge: Option<f64>,
        floor: f64,
        mode: scx_num::cert::Proofs,
    },
}

#[derive(Debug)]
pub(crate) struct Checks {
    surface: Surface,
    bounds: Bounds,
    first: usize,
    points: Vec<Point2>,
    // On sampled grids the evaluation may need the whole net or a
    // procedural definition. Analytic points are cheaper to recompute.
    positions: Vec<Point3>,
    normals: Vec<Option<Vec3>>,
    buckets: Vec<[Entry; 2]>,
    pub(crate) hits: usize,
    patch: Option<Box<Patch>>,
}

impl Bounds {
    pub(super) fn analytic(rules: &Rules) -> Self {
        Bounds::Analytic {
            zone: rules.zone,
            chord: rules.chord,
            edge: rules.edge,
            angle: rules.angle,
            floor: rules.floor,
            folds: rules.folds,
        }
    }
}
// Allow the initial lattice to use the whole site budget too. If a
// chart grows past it, only the retained prefix can supply a hit.
const PATCH_SITES: usize = 8192;
pub(super) const MIN_SITES: usize = 193;

impl Checks {
    pub(crate) fn prepare(s: &mut Points, surface: &Surface, first: usize, bounds: Bounds) {
        // For moderate charts retain all corner inputs through refinement.
        // On larger charts use the compact initial row index below.
        if s.shape.is_none()
            && matches!(bounds, Bounds::Analytic { .. })
            && (MIN_SITES..=s.interior.allowance.min(PATCH_SITES)).contains(&s.uv.len())
            && s.segments.len() <= 2 * s.uv.len()
        {
            s.interior.checks = Some(Arc::new(Self {
                surface: surface.clone(),
                bounds,
                first,
                points: Vec::new(),
                positions: Vec::new(),
                normals: Vec::new(),
                buckets: Vec::new(),
                hits: 0,
                patch: Some(Box::new(Patch {
                    division: s.interior.division.take(),
                    ..Patch::default()
                })),
            }));
        } else if s.shape.is_none()
            && let Some(points) = s.uv.get(first..)
            && let Some(at) = s.at.get(first..first + points.len())
            && (513..=s.interior.allowance.min(usize::from(u16::MAX))).contains(&points.len())
        {
            s.interior.checks = Some(Arc::new(Self {
                surface: surface.clone(),
                bounds,
                first,
                points: points.to_vec(),
                positions: at.to_vec(),
                normals: Vec::new(),
                buckets: Vec::new(),
                hits: 0,
                patch: None,
            }));
        }
    }

    pub(super) fn division(&self, surface: &Surface) -> Option<&Arc<super::Division>> {
        self.patch
            .as_ref()?
            .division
            .as_ref()
            .filter(|_| &self.surface == surface)
    }

    pub(super) fn has_patch(&self) -> bool {
        self.patch.is_some()
    }

    // Geometry and every bound except the chord must still agree. Each
    // stored reading carries its own interval of equivalent chord limits.
    fn compatible(&self, mut next: Bounds) -> bool {
        let (Bounds::Analytic { chord: old, .. }, Bounds::Analytic { chord, .. }) =
            (self.bounds, &mut next)
        else {
            return false;
        };
        *chord = old;
        self.bounds == next
    }

    pub(crate) fn len(&self) -> usize {
        self.patch
            .as_ref()
            .map_or_else(|| self.points.len(), |p| p.sites.len())
    }

    // Only the lattice, excluding all preceding boundary points. The
    // caller caps this slice at u16::MAX points, reserving MAX for a miss.
    fn local(&self, t: [u32; 3]) -> Option<[u16; 3]> {
        let local = t.map(|i| (i as usize).wrapping_sub(self.first));
        let [a, b, c] = local;
        (a.max(b).max(c) < self.len()).then_some(local.map(|i| i as u16))
    }

    pub(super) fn record(&mut self, fresh: &[([u32; 3], Held)]) {
        self.buckets = vec![[Entry::default(); 2]; self.len()];
        for &(t, h) in fresh {
            let Some(corners) = self.local(t) else {
                continue;
            };
            let [a, b, c] = corners;
            if let Some(bucket) = self.buckets.get_mut(usize::from(a.min(b).min(c)))
                && let Some(entry) = bucket.iter_mut().find(|e| !e.valid)
            {
                *entry = Entry {
                    corners,
                    leans: h.leans,
                    sag: h.sag,
                    valid: true,
                };
            }
        }
    }

    // Merge the rows in parameter order. total_cmp requires the same
    // bits, including signed zeros. An unordered row can only lose hits.
    pub(super) fn match_rows<'a>(&self, previous: &'a Self) -> Option<Matches<'a>> {
        if self.bounds != previous.bounds || self.surface != previous.surface {
            return None;
        }
        let mut cursor = 0;
        let indices = self
            .points
            .iter()
            .map(|&p| previous.find(p, &mut cursor).map_or(u16::MAX, |i| i as u16))
            .collect();
        Some(Matches { previous, indices })
    }

    // The positions and ordinary normals depend only on the surface
    // and exact parameters. Even a new chord may use a subset of them.
    fn find(&self, p: Point2, cursor: &mut usize) -> Option<usize> {
        while let Some(q) = self.points.get(*cursor) {
            match q.y.total_cmp(&p.y).then_with(|| q.x.total_cmp(&p.x)) {
                Ordering::Less => *cursor += 1,
                Ordering::Equal => return Some(*cursor),
                Ordering::Greater => break,
            }
        }
        None
    }

    pub(super) fn restore_normals(
        &self,
        s: &Points,
        previous: &Self,
        normals: &mut [Option<NormalRead>],
    ) {
        if previous.normals.is_empty() || self.surface != previous.surface {
            return;
        }
        let uv = &s.uv;
        if let Some(patch) = &self.patch {
            // A fold can still move a point after the refinement walk.
            for (((site, &prior), &p), n) in patch
                .sites
                .iter()
                .zip(&s.interior.indices)
                .zip(uv)
                .zip(normals)
            {
                if site.matches(p)
                    && let Some(&Some(normal)) = previous.normals.get(usize::from(prior))
                {
                    *n = Some(NormalRead(Some(normal)));
                }
            }
            return;
        }
        if self.positions.is_empty() {
            return;
        }
        let range = self.first..self.first + self.len();
        if let Some(now) = uv.get(range.clone())
            && let Some(dest) = normals.get_mut(range)
        {
            let mut cursor = 0;
            for (&p, n) in now.iter().zip(dest) {
                if let Some(i) = previous.find(p, &mut cursor)
                    && let Some(&Some(normal)) = previous.normals.get(i)
                {
                    *n = Some(NormalRead(Some(normal)));
                }
            }
        }
    }

    // Refinement may move or drop points. Keep only direct readings
    // at the original parameters, never per-triangle fallback normals.
    pub(super) fn keep_normals(&mut self, uv: &[Point2], normals: &[Option<NormalRead>]) {
        if let Some(patch) = &self.patch {
            self.normals = patch
                .sites
                .iter()
                .zip(uv)
                .zip(normals)
                .map(|((site, &p), n)| {
                    if !site.pole && site.matches(p) {
                        n.and_then(|r| r.0)
                    } else {
                        None
                    }
                })
                .collect();
            return;
        }
        if self.positions.is_empty() {
            return;
        }
        let range = self.first..self.first + self.len();
        if let Some(now) = uv.get(range.clone())
            && let Some(read) = normals.get(range)
        {
            self.normals = self
                .points
                .iter()
                .zip(now)
                .zip(read)
                .map(|((p, q), n)| {
                    if p.x.to_bits() == q.x.to_bits() && p.y.to_bits() == q.y.to_bits() {
                        n.and_then(|read| read.0)
                    } else {
                        None
                    }
                })
                .collect();
        }
    }
}

pub(crate) struct Samples<'a> {
    surface: &'a Surface,
    old: Option<Arc<Checks>>,
    index: usize,
}

impl<'a> Samples<'a> {
    pub(crate) fn new(s: &Points, surface: &'a Surface) -> Self {
        let old = s
            .interior
            .previous
            .as_ref()
            .filter(|v| (v.has_patch() || !v.positions.is_empty()) && &v.surface == surface)
            .cloned();
        let index = old
            .as_ref()
            .filter(|v| v.has_patch())
            .map_or(0, |v| v.first);
        Self {
            surface,
            old,
            index,
        }
    }
    // Only the original lattice has row order. A seam or a later
    // insertion can share its parameters without being a grid sample.
    fn known(&mut self, uv: Point2) -> Option<Point3> {
        let old = self.old.as_ref()?;
        if let Some(patch) = &old.patch {
            while self.index < patch.rows {
                let v = patch.sites.get(self.index)?;
                let [x, y] = v.uv.map(f64::from_bits);
                match y.total_cmp(&uv.y).then_with(|| x.total_cmp(&uv.x)) {
                    Ordering::Less => self.index += 1,
                    Ordering::Equal => return v.point(),
                    Ordering::Greater => return None,
                }
            }
            return None;
        }
        old.positions.get(old.find(uv, &mut self.index)?).copied()
    }
    pub(crate) fn push(&mut self, s: &mut Points, uv: Point2) {
        let known = self.known(uv);
        if known.is_some() {
            s.interior.samples += 1;
        }
        s.push(
            uv,
            known.unwrap_or_else(|| self.surface.point(uv)),
            None,
            false,
        );
    }
}

pub(super) struct Matches<'a> {
    previous: &'a Checks,
    indices: Vec<u16>,
}

impl Matches<'_> {
    pub(super) fn lookup(&self, current: &Checks, t: [u32; 3]) -> Option<Held> {
        let [a, b, c] = current.local(t)?;
        let at = |i| self.indices.get(usize::from(i)).copied();
        let corners = [at(a)?, at(b)?, at(c)?];
        let [i, j, k] = corners;
        let entries = self.previous.buckets.get(usize::from(i.min(j).min(k)))?;
        let e = entries.iter().find(|e| e.valid && e.corners == corners)?;
        Some(Held {
            sag: e.sag,
            leans: e.leans,
        })
    }
}

// A chart may contain a fixed wire and a moving one. A point on
// either can keep its parameters while its mesh position changes.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Site {
    uv: [u64; 2],
    xyz: [u64; 3],
    edge: bool,
    pole: bool,
    constrained: bool,
}

// Unchanged rows often need no lookup at all. Build an index only
// when a free site moves to another slot or a centroid is requested.
#[derive(Default)]
struct Index(OnceCell<SiteMap>);
type SiteMap = HashMap<(u32, u32, u32, u32), u32, BuildHasherDefault<crate::shape::SideHasher>>;

impl Index {
    fn find(&self, old: &Patch, uv: [u64; 2]) -> Option<u32> {
        self.0
            .get_or_init(|| {
                old.sites
                    .iter()
                    .zip(0_u32..)
                    .map(|(site, i)| (Site::key(site.uv), i))
                    .collect()
            })
            .get(&Site::key(uv))
            .copied()
    }
}

// Group by the first vertex. A triangle can return in a different
// order after a trim edit, so the other two indices remain ordered.
// The patch holds at most 8,192 sites and three readings per site.
#[derive(Debug)]
struct Reading {
    tail: [u16; 2],
    next: u16,
    leans: Option<bool>,
    sag: f64,
    limits: Limits,
}

#[derive(Debug, Default)]
struct Patch {
    division: Option<Arc<super::Division>>,
    sites: Vec<Site>,
    rows: usize,
    segments: Vec<[u32; 2]>,
    heads: Vec<u16>,
    tests: Vec<Reading>,
    size: f64,
}

pub(super) struct Pass {
    old: Option<Arc<Checks>>,
    index: Index,
    earlier: Vec<u16>,
    next: Checks,
    same_wire: bool,
    threshold: f64,
    limit: usize,
}

impl Site {
    fn matches(&self, p: Point2) -> bool {
        self.uv == [p.x.to_bits(), p.y.to_bits()]
    }
    fn point(&self) -> Option<Point3> {
        if self.edge || self.pole || self.constrained {
            return None;
        }
        let [x, y, z] = self.xyz.map(f64::from_bits);
        Some(Point3::new(x, y, z))
    }
    fn key([a, b]: [u64; 2]) -> (u32, u32, u32, u32) {
        (a as u32, (a >> 32) as u32, b as u32, (b >> 32) as u32)
    }
}

impl Pass {
    // A cached result includes the effect of the boundary, except
    // for explicit cut requests. Only use this for sampled analytic
    // displays, where the edge sampler owns all boundary cuts.
    pub(super) fn take(s: &Points, initial: &mut Option<Arc<Checks>>, size: f64) -> Option<Self> {
        initial.as_ref()?.patch.as_ref()?;
        let mut next = Arc::try_unwrap(initial.take()?).ok()?;
        let Bounds::Analytic { chord, .. } = next.bounds else {
            return None;
        };
        let old = s
            .interior
            .previous
            .as_ref()
            .filter(|v| v.surface == next.surface && v.compatible(next.bounds))
            .cloned();
        let limit = s.interior.allowance.min(PATCH_SITES);
        let patch = next.patch.as_mut()?;
        patch.segments.clone_from(&s.segments);
        patch.size = size;
        patch.rows = s.uv.len().min(limit);
        patch.tests.reserve((3 * s.uv.len()).min(limit * 3));
        let mut same_wire = false;
        if let Some(p) = old.as_ref().and_then(|v| v.patch.as_ref()) {
            same_wire = p.segments == s.segments;
        }
        Some(Self {
            old,
            index: Index::default(),
            earlier: Vec::new(),
            next,
            same_wire,
            threshold: chord * (1. + SLACK),
            limit,
        })
    }
    // Centroids are not in row order. The exact parameter index
    // used for matching triangles covers these points too.
    pub(super) fn point(&self, uv: Point2) -> Option<Point3> {
        let old = self.old.as_ref()?;
        let i = self
            .index
            .find(old.patch.as_ref()?, [uv.x.to_bits(), uv.y.to_bits()])? as usize;
        if i < old.first {
            return None;
        }
        old.patch.as_ref()?.sites.get(i)?.point()
    }

    pub(super) fn started(&self) -> bool {
        self.next
            .patch
            .as_ref()
            .is_some_and(|p| !p.sites.is_empty())
    }
    pub(super) fn extend(&mut self, s: &Points) -> Option<()> {
        let p = self.next.patch.as_mut()?;
        let start = p.sites.len();
        let end = s.uv.len().min(self.limit);
        if start >= end {
            return Some(());
        }
        for i in start..end {
            let uv = s.uv.get(i)?;
            let at = s.at.get(i)?;
            p.sites.push(Site {
                uv: [uv.x.to_bits(), uv.y.to_bits()],
                xyz: [at.x.to_bits(), at.y.to_bits(), at.z.to_bits()],
                edge: s.mesh.get(i)?.is_some(),
                pole: *s.pole.get(i)?,
                constrained: false,
            });
        }
        p.heads.resize(end, u16::MAX);
        if start == 0 {
            for &v in s.segments.iter().flatten() {
                if let Some(site) = p.sites.get_mut(v as usize) {
                    site.constrained = true;
                }
            }
        }
        if let Some(prev) = self.old.as_ref().and_then(|v| v.patch.as_ref()) {
            self.earlier.reserve(end - start);
            // An index change is safe away from all constrained sides.
            // On a side also require its place in the same segment list.
            // A pole reads the scale of the whole chart in along_ruling.
            for (i, site) in p.sites.iter().enumerate().skip(start) {
                let found = (if prev.sites.get(i) == Some(site) {
                    Some(i as u32)
                } else if site.constrained {
                    None
                } else {
                    self.index.find(prev, site.uv)
                })
                .filter(|&j| {
                    (!site.constrained || (self.same_wire && i == j as usize))
                        && (!site.pole || p.size == prev.size)
                        && prev.sites.get(j as usize) == Some(site)
                });
                self.earlier.push(found.map_or(u16::MAX, |v| v as u16));
            }
        }
        Some(())
    }
    pub(super) fn get(&mut self, t: [u32; 3]) -> Option<(Read, Limits)> {
        let prev = self.old.as_ref()?.patch.as_ref()?;
        let [a, b, c] = t;
        let id = |v: u32| self.earlier.get(v as usize).copied();
        let mut at = *prev.heads.get(usize::from(id(a)?))?;
        let tail = [id(b)?, id(c)?];
        // A high-valence pole cannot make lookup quadratic. A longer
        // walk is just a miss and the ordinary bound runs again.
        for _ in 0..16 {
            let item = prev.tests.get(usize::from(at))?;
            if item.tail == tail {
                if !item.limits.accepts(self.threshold) {
                    return None;
                }
                let read = if let Some(leans) = item.leans {
                    self.next.hits += 1;
                    Read::Holds(Held {
                        sag: item.sag,
                        leans,
                    })
                } else {
                    Read::Fails
                };
                return Some((read, item.limits));
            }
            at = item.next;
        }
        None
    }
    pub(super) fn keep(&mut self, t: [u32; 3], read: &Read, limits: Limits) {
        let Some(p) = self.next.patch.as_mut() else {
            return;
        };
        let [a, b, c] = t;
        if p.tests.len() < 3 * p.sites.len() && (a.max(b).max(c) as usize) < p.sites.len() {
            let (leans, sag) = match read {
                Read::Holds(h) => (Some(h.leans), h.sag),
                Read::Fails => (None, 0.),
                Read::Cut(_) => return,
            };
            if let Some(head) = p.heads.get_mut(a as usize) {
                let next = *head;
                *head = p.tests.len() as u16;
                p.tests.push(Reading {
                    tail: [b as u16, c as u16],
                    next,
                    leans,
                    sag,
                    limits,
                });
            }
        }
    }
    pub(super) fn finish(self, s: &mut Points) {
        s.interior.indices = self.earlier;
        s.interior.checks = Some(Arc::new(self.next));
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
    };

    fn begin(s: &mut Points, chord: f64, size: f64) -> Pass {
        let surface = Surface::from(
            scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward).unwrap(),
        );
        Checks::prepare(
            s,
            &surface,
            3,
            Bounds::Analytic {
                zone: 1e-7,
                chord,
                edge: None,
                angle: None,
                floor: 0.,
                folds: false,
            },
        );
        let mut initial = s.interior.checks.take();
        let mut pass = Pass::take(s, &mut initial, size).unwrap();
        pass.extend(s).unwrap();
        pass
    }

    #[test]
    fn analytic_samples_exclude_wire_points_and_stale_normals() {
        let surface = Surface::from(
            scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward).unwrap(),
        );
        let mut s = Points::default();
        s.interior.allowance = 1024;
        for i in 0..200u32 {
            let p = Point2::new(f64::from(i) / 256., 0.);
            s.push(p, surface.point(p), (i < 3).then_some(i), false);
        }
        let mut first = begin(&mut s, 0.01, 0.);
        let extra = Point2::new(0.7, 0.5);
        s.push(extra, surface.point(extra), None, false);
        first.extend(&s).unwrap();
        first.finish(&mut s);
        let mut history = s.interior.checks.take().unwrap();
        let mut readings = vec![None; s.uv.len()];
        let p = Point2::new(0.5, 0.);
        *readings.get_mut(128).unwrap() = Some(NormalRead(Some(Vec3::Y)));
        Arc::get_mut(&mut history)
            .unwrap()
            .keep_normals(&s.uv, &readings);
        s.interior.previous = Some(history);
        let mut samples = Samples::new(&s, &surface);
        assert!(samples.known(Point2::new(0., 0.)).is_none());
        assert!(samples.known(Point2::new(0.5, -0.)).is_none());
        assert_eq!(samples.known(p), Some(surface.point(p)));
        assert!(samples.known(extra).is_none());
        let next = begin(&mut s, 0.012, 0.);
        assert!(next.index.0.get().is_none());
        assert_eq!(next.point(extra), Some(surface.point(extra)));
        assert!(next.index.0.get().is_some());
        assert!(next.point(Point2::new(0., 0.)).is_none());
        next.finish(&mut s);
        let old = s.interior.previous.as_ref().unwrap();
        let new = s.interior.checks.as_ref().unwrap();
        readings.fill(None);
        new.restore_normals(&s, old, &mut readings);
        assert_eq!(
            readings.get(128).copied().flatten().and_then(|r| r.0),
            Some(Vec3::Y)
        );
        readings.fill(None);
        s.uv.get_mut(128).unwrap().x += 1e-12;
        new.restore_normals(&s, old, &mut readings);
        assert!(readings.get(128).unwrap().is_none());
    }

    #[test]
    fn refined_triangles_need_the_same_sites_wire_and_decisions() {
        let mut s = Points::default();
        s.interior.allowance = 1024;
        for i in 0..200u32 {
            let u = f64::from(i) / 256.;
            s.push(
                Point2::new(u, 0.),
                Point3::new(u, 0., 0.),
                (i < 3).then_some(i),
                i == 0,
            );
        }
        s.segments.extend([[0, 1], [1, 2], [2, 0]]);
        let mut first = begin(&mut s, 0.01, 2.);
        let ok = Read::Holds(Held {
            sag: 0.005,
            leans: false,
        });
        first.keep([0, 1, 2], &ok, Limits::default());
        first.keep([1, 2, 3], &ok, Limits::default());
        first.keep([2, 4, 5], &Read::Fails, Limits::default());
        first.keep([3, 5, 4], &Read::Cut(Vec::new()), Limits::default());
        s.push(Point2::new(0.2, 0.5), Point3::new(1., 2., 3.), None, false);
        first.extend(&s).unwrap();
        first.keep(
            [3, 4, 200],
            &ok,
            Limits {
                passed: 0.008,
                failed: 0.012,
            },
        );
        first.finish(&mut s);
        let prior = s.interior.checks.take().unwrap();
        s.interior.previous = Some(prior);
        let mut next = begin(&mut s, 0.011, 2.);
        assert!(matches!(next.get([0, 1, 2]), Some((Read::Holds(_), _))));
        assert!(matches!(next.get([2, 4, 5]), Some((Read::Fails, _))));
        assert!(next.get([3, 5, 4]).is_none());
        assert!(next.get([4, 200, 3]).is_none());
        assert!(next.get([3, 4, 200]).is_some());
        let (hit, interval) = next.get([3, 4, 200]).unwrap();
        next.keep([3, 4, 200], &hit, interval);
        next.keep([1, 2, 3], &ok, Limits::default());
        next.finish(&mut s);
        let intermediate = s.interior.checks.take();
        let mut smaller = begin(&mut s, 0.01, 1.);
        assert!(smaller.get([0, 1, 2]).is_none());
        assert!(smaller.get([1, 2, 3]).is_some());
        s.at.get_mut(1).unwrap().y = 1e-12;
        assert!(begin(&mut s, 0.01, 2.).get([1, 2, 3]).is_none());
        s.at.get_mut(1).unwrap().y = 0.;
        s.segments.pop();
        let mut wire = begin(&mut s, 0.01, 2.);
        assert!(wire.get([1, 2, 3]).is_none());
        assert!(wire.get([3, 4, 200]).is_some());
        s.uv.swap(199, 200);
        s.at.swap(199, 200);
        let mut shifted = begin(&mut s, 0.01, 2.);
        assert!(shifted.get([3, 4, 200]).is_none());
        assert!(shifted.get([3, 4, 199]).is_some());
        // The intermediate pass reused the old reading, so its original
        // thresholds must survive even without a new comparison.
        s.interior.previous = intermediate;
        assert!(begin(&mut s, 0.009, 2.).get([3, 4, 199]).is_some());
        assert!(begin(&mut s, 0.007, 2.).get([3, 4, 199]).is_none());
        // The chord crosses the failed threshold of one triangle.
        // Another reading on the same face is still valid.
        let mut coarse = begin(&mut s, 0.013, 2.);
        assert!(coarse.get([3, 4, 199]).is_none());
        assert!(coarse.get([1, 2, 3]).is_none());
        s.segments.push([2, 0]);
        let mut coarse = begin(&mut s, 0.013, 2.);
        assert!(coarse.get([3, 4, 199]).is_none());
        assert!(coarse.get([1, 2, 3]).is_some());
    }
}
