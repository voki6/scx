// Written for solidcorex. Apache-2.0.
//! Reuse accepted interior triangle readings across edits of a curved
//! face. Rebuild the boundary and triangulation normally. Only points
//! appended by the initial lattice have no wire, pole or crease semantics
//! and are exactly the surface at their parameters.

use super::{Held, NormalRead, Point2, Point3, Points, Rules, Surface, Vec3};
use std::cmp::Ordering;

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
impl Checks {
    pub(crate) fn prepare(s: &mut Points, surface: &Surface, first: usize, bounds: Bounds) {
        if s.shape.is_none()
            && let Some(points) = s.uv.get(first..)
            && let Some(at) = s.at.get(first..first + points.len())
            && (513..=s.interior.allowance.min(usize::from(u16::MAX))).contains(&points.len())
        {
            s.interior.checks = Some(std::sync::Arc::new(Self {
                surface: surface.clone(),
                bounds,
                first,
                points: points.to_vec(),
                positions: if matches!(bounds, Bounds::Sampled { .. }) {
                    at.to_vec()
                } else {
                    Vec::new()
                },
                normals: Vec::new(),
                buckets: Vec::new(),
                hits: 0,
            }));
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.points.len()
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
        uv: &[Point2],
        previous: &Self,
        normals: &mut [Option<NormalRead>],
    ) {
        if self.positions.is_empty()
            || previous.normals.is_empty()
            || self.surface != previous.surface
        {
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
    old: Option<std::sync::Arc<Checks>>,
    index: usize,
}

impl<'a> Samples<'a> {
    pub(crate) fn new(s: &Points, surface: &'a Surface) -> Self {
        Self {
            surface,
            old: s
                .interior
                .previous
                .as_ref()
                .filter(|v| !v.positions.is_empty() && &v.surface == surface)
                .cloned(),
            index: 0,
        }
    }
    pub(crate) fn push(&mut self, s: &mut Points, uv: Point2) {
        let known = self
            .old
            .as_ref()
            .and_then(|old| old.positions.get(old.find(uv, &mut self.index)?))
            .copied();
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
