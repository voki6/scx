// Written for solidcorex. Apache-2.0.
//! Each face's part of a round of [`crate::face`]'s meshing, kept for the next round when no
//! edge of the face was cut between them (the pin's `mesher` plans again only the faces of the
//! edges that took new nodes: its `again`, from `moved`).
//!
//! A face is meshed from its edges' polylines and its own surface alone: the points it adds
//! come after the wireframe's, and every comparison it makes of mesh indices is of their order,
//! which cutting the edges keeps (the vertices, then each edge's samples in order). So a face
//! none of whose edges was cut meshes again to the same triangles, renumbered, and its part is
//! put back as it was made instead (PF4162).

mod display;
pub use display::DisplayCache;

use scx_brep::{Brep, FaceId};
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::FaceIndex;
use crate::ShapeLimit;
use crate::curved::{AveragedPoint, Beside, Over, Points, Split, TriCorners, Written};
use crate::error::TessError;
use crate::ids::edge_id;
use crate::mesh::{EdgePolyline, Mesh};

/// The test watching one thread's meshing: the thread, whether it keeps no part (meshing
/// every face again each round, the whole re-mesh compared with), and the parts it put back.
#[cfg(test)]
static WATCH: std::sync::Mutex<Option<(std::thread::ThreadId, bool, usize)>> =
    std::sync::Mutex::new(None);

/// Runs `f` on the watched thread: with the watch's flag and count, if this thread is watched.
#[cfg(test)]
fn watched<T>(f: impl FnOnce(&mut bool, &mut usize) -> T) -> Option<T> {
    let mut w = WATCH
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    match w.as_mut() {
        Some((t, whole, put)) if *t == std::thread::current().id() => Some(f(whole, put)),
        _ => None,
    }
}

/// Where a face's part starts (or ends) in the mesh and in each list of [`Points`] it adds to.
#[derive(Clone, Copy, Debug)]
struct At {
    positions: usize,
    triangles: usize,
    chord_bound: usize,
    corners: usize,
    written: usize,
    beside: usize,
    flat: usize,
    searched: usize,
    splits: usize,
    stations: usize,
    unresolved: usize,
}

impl At {
    fn of(mesh: &Mesh, points: &Points) -> Self {
        Self {
            positions: mesh.positions.len(),
            triangles: mesh.triangles.len(),
            chord_bound: mesh.chord_bound.len(),
            corners: points.corners.as_ref().map_or(0, Vec::len),
            written: points.written.as_ref().map_or(0, Vec::len),
            beside: points.beside.len(),
            flat: points.flat.len(),
            searched: points.searched.len(),
            splits: points.splits.len(),
            stations: points.stations.len(),
            unresolved: points.unresolved.len(),
        }
    }
}

/// What a face's meshing left beside its span of the mesh: the lists the round empties before
/// its edges are cut (`splits`, `stations`), and the face's own notes the closure reads.
#[derive(Clone, Debug)]
struct Notes {
    checks: Option<std::sync::Arc<crate::curved::Checks>>,
    interior: Option<std::sync::Arc<crate::cdt::InsertionCache>>,
    flat_areas: Option<crate::face::FlatAreas>,
    structured: Option<Box<crate::curved::Structured>>,
    /// Charge to replay when crossing a display request boundary.
    work: u64,
    splits: Vec<Split>,
    stations: Vec<Split>,
    unshaped: Option<f64>,
    over: Option<Over>,
    limits: Vec<ShapeLimit>,
    averaged: Vec<AveragedPoint>,
    /// The count of [`Points::unresolved`] when the face's meshing began: one found since
    /// (by the face itself too) could change what it asks.
    unresolved: usize,
    made: Result<(), TessError>,
}

impl Notes {
    fn of(at: At, points: &Points, made: Result<(), TessError>) -> Option<Self> {
        Some(Self {
            checks: points.interior.checks.clone(),
            interior: points.interior.made.clone(),
            flat_areas: points.flat_areas,
            structured: points.structured.map(Box::new),
            work: 0,
            splits: tail(&points.splits, at.splits)?,
            stations: tail(&points.stations, at.stations)?,
            unshaped: points.unshaped,
            over: points.over,
            limits: points.limits.clone(),
            averaged: points.averaged.clone(),
            unresolved: at.unresolved,
            made,
        })
    }
}

/// A face's part of this round: its spans, read once the round is over ([`Parts::keep`]).
#[derive(Clone, Debug)]
struct Made {
    face: FaceId,
    at: At,
    end: At,
    notes: Notes,
}

/// A face's part of the last round, renumbered onto this round's wireframe.
#[derive(Clone, Debug)]
struct Part {
    /// Its first own point: an index from it on is one of `positions`, one below it the
    /// wireframe's.
    from: u32,
    positions: Vec<Point3>,
    triangles: Vec<[u32; 3]>,
    normals: Vec<[Vec3; 3]>,
    face_of: Vec<FaceIndex>,
    chord_bound: Vec<(FaceIndex, Length)>,
    corners: Vec<TriCorners>,
    written: Vec<Written>,
    beside: Vec<Beside>,
    flat: Vec<FaceId>,
    searched: Vec<FaceIndex>,
    notes: Notes,
}

/// What `v` gained from `from` on; `None` if it lost any of what it had.
fn tail<T: Clone>(v: &[T], from: usize) -> Option<Vec<T>> {
    v.get(from..).map(<[T]>::to_vec)
}

/// `v[from..to]`; `None` past its end.
fn span<T: Clone>(v: &[T], from: usize, to: usize) -> Option<Vec<T>> {
    v.get(from..to).map(<[T]>::to_vec)
}

/// [`span`] of a list kept only when asked: empty when not.
fn span_of<T: Clone>(v: Option<&[T]>, from: usize, to: usize) -> Option<Vec<T>> {
    v.map_or(Some(Vec::new()), |v| span(v, from, to))
}

impl Part {
    /// The part `m` made in the round's `mesh` and `points`, as they are once it is over and
    /// before its edges are cut. A face that refused left no triangles or points (they were
    /// taken back), but what it added to the other lists stays. `None` past a list's end.
    fn of(m: Made, mesh: &Mesh, points: &Points) -> Option<Self> {
        let (a, e) = (m.at, m.end);
        let meshed = m.notes.made.is_ok();
        let (pe, te, ce, ke) = if meshed {
            (e.positions, e.triangles, e.chord_bound, e.corners)
        } else {
            (a.positions, a.triangles, a.chord_bound, a.corners)
        };
        Some(Self {
            from: u32::try_from(a.positions).ok()?,
            positions: span(&mesh.positions, a.positions, pe)?,
            triangles: span(&mesh.triangles, a.triangles, te)?,
            normals: span(&mesh.normals, a.triangles, te)?,
            face_of: span(&mesh.face_of, a.triangles, te)?,
            chord_bound: span(&mesh.chord_bound, a.chord_bound, ce)?,
            corners: span_of(points.corners.as_deref(), a.corners, ke)?,
            written: span_of(points.written.as_deref(), a.written, e.written)?,
            beside: span(&points.beside, a.beside, e.beside)?,
            flat: span(&points.flat, a.flat, e.flat)?,
            searched: span(&points.searched, a.searched, e.searched)?,
            notes: m.notes,
        })
    }

    /// Each mesh index the part names, renumbered by `to`; `false`, and the part half
    /// renumbered, where `to` has no number for one.
    fn renumber(&mut self, mut to: impl FnMut(u32) -> Option<u32>) -> bool {
        let indices = self
            .triangles
            .iter_mut()
            .flatten()
            .chain(self.beside.iter_mut().flat_map(|b| b.side.iter_mut()))
            .chain(
                self.notes
                    .splits
                    .iter_mut()
                    .chain(self.notes.stations.iter_mut())
                    .flat_map(|s| s.ends.iter_mut()),
            );
        for i in indices {
            match to(*i) {
                Some(n) => *i = n,
                None => return false,
            }
        }
        true
    }

    /// Puts the part onto `mesh` and `points` as its meshing left them, its own points from the
    /// mesh's end: what it left beside them; `None` where they would pass what a mesh indexes
    /// (nothing put).
    fn put(mut self, mesh: &mut Mesh, points: &mut Points) -> Option<Notes> {
        let start = u32::try_from(mesh.positions.len()).ok()?;
        start.checked_add(u32::try_from(self.positions.len()).ok()?)?;
        let from = self.from;
        self.renumber(|i| Some(if i >= from { i - from + start } else { i }));
        mesh.positions.extend_from_slice(&self.positions);
        mesh.triangles.extend_from_slice(&self.triangles);
        mesh.normals.extend_from_slice(&self.normals);
        mesh.face_of.extend_from_slice(&self.face_of);
        mesh.chord_bound.extend_from_slice(&self.chord_bound);
        if let Some(c) = points.corners.as_mut() {
            c.extend_from_slice(&self.corners);
        }
        if let Some(w) = points.written.as_mut() {
            w.extend_from_slice(&self.written);
        }
        points.beside.extend_from_slice(&self.beside);
        points.flat.extend_from_slice(&self.flat);
        points.searched.extend_from_slice(&self.searched);
        let notes = self.notes;
        points.splits.extend_from_slice(&notes.splits);
        points.stations.extend_from_slice(&notes.stations);
        points.unshaped = notes.unshaped;
        points.over = notes.over;
        points.limits.clone_from(&notes.limits);
        points.averaged.clone_from(&notes.averaged);
        Some(notes)
    }
}

/// The faces' parts of the round being meshed, and the last round's kept for it.
#[derive(Debug, Default)]
pub(crate) struct Parts {
    /// This round's, in the order made.
    made: Vec<Made>,
    /// The last round's, by face slot: each face none of whose edges was cut, renumbered onto
    /// this round's wireframe.
    kept: Vec<Option<Part>>,
}

impl Parts {
    /// Meshes `face` by `mesh_face`, or puts back its part kept from the last round; either
    /// way notes its part of this round.
    pub(crate) fn face(
        &mut self,
        mesh: &mut Mesh,
        points: &mut Points,
        face: FaceId,
        budget: &mut Budget,
        mesh_face: impl FnOnce(&mut Mesh, &mut Points, &mut Budget) -> Result<(), TessError>,
    ) -> Result<(), TessError> {
        let at = At::of(mesh, points);
        let before = budget.used();
        let put = self
            .kept
            .get_mut(face.index())
            .and_then(Option::take)
            // If it would exhaust, run the real face so that even the
            // failing charge and the reported spend match the fresh run.
            .filter(|part| part.notes.work <= budget.remaining())
            .and_then(|part| part.put(mesh, points));
        let (made, notes) = match put {
            Some(notes) => {
                #[cfg(test)]
                watched(|_, put| *put += 1);
                budget.record(notes.work);
                (notes.made, Some(notes))
            }
            None => (mesh_face(mesh, points, budget), None),
        };
        if made.is_err_and(|e| e.ends_run()) {
            return made;
        }
        let notes = match notes {
            Some(n) => Some(n),
            None => Notes::of(at, points, made),
        };
        if let Some(mut notes) = notes {
            notes.work = budget.used() - before;
            self.made.push(Made {
                face,
                at,
                end: At::of(mesh, points),
                notes,
            });
        }
        made
    }

    /// Meshes every face again in the next round: the round's mesh was mended after it was
    /// made, so its spans no longer hold the faces' parts.
    pub(crate) fn clear(&mut self) {
        self.made.clear();
        self.kept.clear();
    }

    /// Once the round is over, its `mesh` and `points` as it left them, and its edges cut:
    /// keeps the part of each face none of whose edges `cut` names (places in `edges`),
    /// renumbered by `moved` (each wireframe sample's new index, as [`crate::face`]'s
    /// `cut_edges` gives them; a vertex keeps its own) onto a wireframe of `wire` points. A face
    /// meshed before [`Points::unresolved`] had all its `unresolved` segments is meshed again.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn keep(
        &mut self,
        body: &Brep,
        mesh: &Mesh,
        points: &Points,
        edges: &[EdgePolyline],
        cut: impl Iterator<Item = usize>,
        moved: &[Option<u32>],
        wire: usize,
    ) {
        let vertices = points.vertices;
        let unresolved = points.unresolved.len();
        let mut touched = vec![false; body.face_slots()];
        for line in cut {
            let Some(edge) = edges.get(line).and_then(|l| body.edge(edge_id(l.edge))) else {
                continue;
            };
            for u in edge.uses() {
                if let Some(t) = touched.get_mut(u.face().id().index()) {
                    *t = true;
                }
            }
        }
        self.kept.clear();
        self.kept.resize_with(body.face_slots(), || None);
        let made = core::mem::take(&mut self.made);
        #[cfg(test)]
        if watched(|whole, _| *whole) == Some(true) {
            return;
        }
        let Ok(wire) = u32::try_from(wire) else {
            return;
        };
        for m in made {
            let slot = m.face.index();
            if touched.get(slot) != Some(&false) {
                continue;
            }
            let Some(mut part) = Part::of(m, mesh, points) else {
                continue;
            };
            // Within one display, earlier rounds already paid for this face.
            part.notes.work = 0;
            if part.notes.unresolved != unresolved {
                continue;
            }
            let from = part.from;
            let to = |i: u32| {
                if i >= from {
                    (i - from).checked_add(wire)
                } else if (i as usize) < vertices {
                    Some(i)
                } else {
                    moved.get(i as usize).copied().flatten()
                }
            };
            if part.renumber(to)
                && let Some(k) = self.kept.get_mut(slot)
            {
                part.from = wire;
                *k = Some(part);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::cone;

    use super::WATCH;
    use crate::{TessSpec, plan};

    /// A plan with each round's untouched faces put back is the plan with every face meshed
    /// again, bit for bit: the same points, triangles, normals and bounds, the same notes
    /// (PF4162). The frustum's shaping cuts edges, so later rounds keep some faces.
    #[test]
    fn faces_kept_between_rounds_mesh_as_meshed_again() {
        let doc = Document::default();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mm = Length::from_mm;
        let body = cone(&frame, [mm(10.0), mm(5.0)], mm(12.0), &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(mm(0.01), Resolution::DEFAULT)
            .unwrap()
            .with_min_angle(0.35)
            .unwrap();
        let run = |whole: bool| {
            *WATCH.lock().unwrap() = Some((std::thread::current().id(), whole, 0));
            let made = plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let (_, _, put) = WATCH.lock().unwrap().take().unwrap();
            (format!("{made:?}"), put)
        };
        let (kept, put) = run(false);
        let (again, none) = run(true);
        assert!(put > 0, "no face was kept");
        assert_eq!(none, 0);
        assert!(kept == again, "a kept face meshed otherwise");
    }
}
