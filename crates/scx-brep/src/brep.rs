// Written for solidcorex. Apache-2.0.
//! The finished body (01 §2.3): immutable, shared, stamped with its resolution.
//!
//! A `Brep` is reached only through [`Draft::finish`], which proved every reference
//! resolves, so its views answer records where a draft's answer options. Cloning one bumps
//! reference counts; editing one starts a [`Draft`] that shares every table until it writes.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_num::cert::{Basis, Recorded};
use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;

use crate::body::{BodyCells, FaceTree, Seed};
use crate::draft::Draft;
use crate::id::{EdgeId, Entity, FaceId, IdMap, RegionId, ShellId, VertexId};
use crate::op::{Removed, owing};
use crate::record::{EdgeAdj, EdgeGeom, EdgeShape, FaceRecord, ShellRecord};
use crate::table::{Id, Table};
use crate::tables::Tables;
use crate::view::{At, Body, Edge, Face, Finished, Region, Shell, Stage, Vertex};

/// Whether a record owes no proof.
fn free(r: Option<&Arc<Recorded>>) -> bool {
    r.is_none_or(|r| r.basis.owed().is_none() && r.basis.decided().is_none())
}

/// A finished body.
///
/// Beside its tables it keeps its body cells (research 63 §6.9): vertex stars, shells'
/// faces, boxes, filled on first read and shared by its clones. Reads take `&Brep`.
#[derive(Debug, Clone)]
pub struct Brep {
    t: Tables,
    resolution: Resolution,
    cells: Arc<BodyCells>,
    /// Whether its closed shells' sides hold: checked by `finish`, or carried by
    /// [`Draft::finish_sides_carried`] from bodies whose sides hold
    /// ([`Draft::finish_unoriented`] neither checks nor carries them).
    oriented: bool,
}

impl Brep {
    pub(crate) fn from_tables(t: Tables, resolution: Resolution, oriented: bool) -> Self {
        Self {
            t,
            resolution,
            cells: Arc::default(),
            oriented,
        }
    }

    /// A body finished from a draft of another, whose boxes start from `seed`.
    pub(crate) fn from_tables_seeded(
        t: Tables,
        resolution: Resolution,
        seed: Option<Seed>,
        oriented: bool,
    ) -> Self {
        Self {
            t,
            resolution,
            cells: Arc::new(BodyCells::seeded(seed)),
            oriented,
        }
    }

    /// Whether the closed shells' sides were checked by [`Draft::finish`]
    /// or carried from such bodies by [`Draft::finish_sides_carried`].
    /// False means the orientation is unknown, as after [`Draft::finish_unoriented`].
    #[must_use]
    pub const fn sides_hold(&self) -> bool {
        self.oriented
    }

    fn at(&self) -> At<'_, Finished> {
        At::finished(
            &self.t,
            Body {
                cells: &self.cells,
                resolution: self.resolution,
            },
        )
    }

    /// The resolution the body was finished under: an accuracy of `None` means within it.
    #[must_use]
    pub const fn resolution(&self) -> Resolution {
        self.resolution
    }

    /// A draft sharing every table with this body until it writes one.
    #[must_use]
    pub fn edit(&self) -> Draft {
        Draft::from_body(
            self.t.clone(),
            self.resolution,
            Arc::clone(&self.cells),
            self.oriented,
        )
    }

    /// An edit starting with every entity but the outside region removed.
    /// New ids follow all old slots, including deleted ones. Body notes
    /// and omitted features carry over. Removed faces, edges and vertices
    /// can still be named as origins by [`Draft::derive`].
    #[must_use]
    pub fn edit_empty(&self) -> Draft {
        Draft::replacing(&self.t)
    }

    /// A draft of this body that writes in place wherever the body held the only reference.
    #[must_use]
    pub fn into_draft(self) -> Draft {
        Draft::from_body(self.t, self.resolution, self.cells, self.oriented)
    }

    /// The same body with its ids renumbered densely, keeping their order, and how. A body
    /// with no empty slot keeps every id. Never done implicitly (01 §2.2).
    #[must_use]
    pub fn compact(&self) -> (Self, IdMap) {
        let map = IdMap {
            regions: renumber(&self.t.regions),
            shells: renumber(&self.t.shells),
            faces: renumber(&self.t.faces),
            edges: renumber(&self.t.edges),
            vertices: renumber(&self.t.vertices),
        };
        if map.is_identity() {
            return (self.clone(), map);
        }
        let region = |r| Finished::look(map.region(r));
        let shell = |s| Finished::look(map.shell(s));
        let face = |f| Finished::look(map.face(f));
        let edge = |e| Finished::look(map.edge(e));
        let vertex = |v| Finished::look(map.vertex(v));
        let t = Tables {
            regions: rebuilt(&self.t.regions, Clone::clone),
            shells: rebuilt(&self.t.shells, |s: &ShellRecord| {
                let mut s = s.clone();
                s.region = region(s.region);
                s.wires.iter_mut().for_each(|e| *e = edge(*e));
                s.lone_vertices.iter_mut().for_each(|v| *v = vertex(*v));
                s
            }),
            faces: rebuilt(&self.t.faces, |f: &Arc<FaceRecord>| {
                let mut f = FaceRecord::clone(f);
                f.sides = f.sides.map(shell);
                for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    u.edge = edge(u.edge);
                }
                Arc::new(f)
            }),
            edges: rebuilt(&self.t.edges, |g: &EdgeGeom| {
                let mut g = g.clone();
                g.ends = g.ends.map(vertex);
                g
            }),
            adjacency: rebuilt(&self.t.adjacency, |a: &EdgeAdj| {
                let mut a = a.clone();
                a.fins.iter_mut().for_each(|fin| fin.face = face(fin.face));
                a
            }),
            vertices: rebuilt(&self.t.vertices, Clone::clone),
            removed: self.t.removed.clone(),
            noted: self.t.noted.clone(),
        };
        (Self::from_tables(t, self.resolution, self.oriented), map)
    }

    /// The region `id`.
    #[must_use]
    pub fn region(&self, id: RegionId) -> Option<Region<'_>> {
        self.at().region(id)
    }

    /// The shell `id`.
    #[must_use]
    pub fn shell(&self, id: ShellId) -> Option<Shell<'_>> {
        self.at().shell(id)
    }

    /// The face `id`.
    #[must_use]
    pub fn face(&self, id: FaceId) -> Option<Face<'_>> {
        self.at().face(id)
    }

    /// The edge `id`.
    #[must_use]
    pub fn edge(&self, id: EdgeId) -> Option<Edge<'_>> {
        self.at().edge(id)
    }

    /// The vertex `id`.
    #[must_use]
    pub fn vertex(&self, id: VertexId) -> Option<Vertex<'_>> {
        self.at().vertex(id)
    }

    /// The outside region: always there.
    #[must_use]
    pub fn outside(&self) -> Region<'_> {
        Finished::look(self.at().region(RegionId::OUTSIDE))
    }

    /// The features the operations making this body left out: those thinner than the
    /// resolution (12-10 sub-resolution ruling (a), (d)), and a narrow flat a round asked
    /// across it took whole ([`Removal::Rounded`](crate::op::Removal::Rounded), bound 0: its
    /// result is exact). Each with its area and the bound it puts
    /// on how far the body's volume may stand from the exact one ([`Removed`]), in the order
    /// they were left out. A body made from a draft of another carries that body's list on
    /// (an operation's result answers for every feature left out on its way). An operation
    /// whose result is built from several bodies, or afresh from one, carries the list of
    /// each body it is built from, in operand order ([`Draft::carry`], PF2821): the
    /// Boolean's, the intersection's wire, the section, the stitch, the sew. A body read only
    /// as a reference (a split's, trim's or imprint's tool, a squeeze's or a narrowing's other
    /// operand, a law strip's stop) is not carried: its features are not in the result. Empty for a body nothing was left out
    /// of. Saved and reloaded with the body (`scx-record`, format 15; `Rounded` from 16).
    ///
    /// [`Draft::carry`]: crate::Draft::carry
    #[must_use]
    pub fn removed(&self) -> &[Removed] {
        &self.t.removed
    }

    /// The sampled decisions and retries the operations making this body took, each once, in
    /// the order first noted (row PF3476): every [`Basis::Sampled`] note (a retry,
    /// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) or `ScxRetry`, or a ported pin method
    /// noted at body level) and every [`Basis::Decided`] note (a decision site's sampled arm)
    /// an operation settled on it ([`crate::op::settle`]), whatever entity the note was placed
    /// on and whether that entity is still there. A note is a fact about how the body was made,
    /// not about one entity: an operation that rebuilds or cuts away the edge a note was placed
    /// on keeps the note here, so [`crate::op::marked`] still warns of it. Carried as
    /// [`Brep::removed`] is: by a draft of the body, by [`Draft::carry`] for a result built
    /// afresh or from several bodies, and, for an operation run inside another, by the outer
    /// operation's settle ([`crate::op::Scratch::owed_mark`]). Deferred proofs are not listed:
    /// they are bounds a later proof may discharge on the entities that carry them
    /// ([`crate::op::deferred`]). Empty for a body built under [`Proofs::Prove`] with no retry.
    /// Saved and reloaded with the body (`scx-record`, format 18).
    ///
    /// [`Draft::carry`]: crate::Draft::carry
    /// [`Proofs::Prove`]: scx_num::cert::Proofs::Prove
    #[must_use]
    pub fn noted(&self) -> &[Basis] {
        self.t.noted()
    }

    /// The live regions in id order, the outside first.
    pub fn regions(
        &self,
    ) -> impl ExactSizeIterator<Item = Region<'_>> + DoubleEndedIterator + Clone {
        self.at().regions()
    }

    /// The live shells in id order.
    pub fn shells(&self) -> impl ExactSizeIterator<Item = Shell<'_>> + DoubleEndedIterator + Clone {
        self.at().shells()
    }

    /// The live faces in id order.
    pub fn faces(&self) -> impl ExactSizeIterator<Item = Face<'_>> + DoubleEndedIterator + Clone {
        self.at().faces()
    }

    /// The live edges in id order.
    pub fn edges(&self) -> impl ExactSizeIterator<Item = Edge<'_>> + DoubleEndedIterator + Clone {
        self.at().edges()
    }

    /// The sheet of this body's faces but `gone`: those faces removed, with the edges no
    /// other face uses and the vertices left on no edge, and every region void. What is left
    /// bounds no material (a lamina, or a sheet with free edges) and keeps its records' ids.
    ///
    /// # Errors
    ///
    /// [`Unfinished`] where what is left does not finish under `doc`.
    pub fn without_faces(
        &self,
        gone: &[FaceId],
        doc: &crate::Document,
    ) -> Result<Self, Box<crate::Unfinished>> {
        let orphan: Vec<EdgeId> = self
            .edges()
            .filter(|e| e.fins().all(|f| gone.contains(&f.face)))
            .map(Edge::id)
            .collect();
        let lone: Vec<VertexId> = self
            .vertices()
            .filter(|v| v.edges().all(|e| orphan.contains(&e.id())))
            .map(Vertex::id)
            .collect();
        // each kept face bounds its void side on both sides, as a sheet's face does: the
        // shell on its void side (a sheet's face has the same shell on both)
        let mut sides: Vec<(FaceId, ShellId)> = Vec::new();
        for f in self.faces().filter(|f| !gone.contains(&f.id())) {
            let front = f.shell(crate::FaceSide::Front);
            let back = f.shell(crate::FaceSide::Back);
            let void = if front.region().is_solid() {
                back
            } else {
                front
            };
            sides.push((f.id(), void.id()));
        }
        let kept: Vec<ShellId> = {
            let mut k: Vec<ShellId> = sides.iter().map(|&(_, s)| s).collect();
            k.sort_unstable();
            k.dedup();
            k
        };
        let unused: Vec<ShellId> = self
            .shells()
            .map(Shell::id)
            .filter(|s| kept.binary_search(s).is_err())
            .collect();
        // a shell left in pieces is one shell a piece: faces joined at a common vertex (as
        // the finish check joins them) stay in one
        let mut parent: Vec<usize> = (0..sides.len()).collect();
        let root = |parent: &mut Vec<usize>, mut i: usize| {
            while let Some(&p) = parent.get(i).filter(|&&p| p != i) {
                if let Some(&g) = parent.get(p)
                    && let Some(slot) = parent.get_mut(i)
                {
                    *slot = g;
                }
                i = p;
            }
            i
        };
        let mut at: Vec<(VertexId, usize)> = Vec::new();
        for (i, &(f, _)) in sides.iter().enumerate() {
            if let Some(face) = self.face(f) {
                for l in face.loops() {
                    for u in l.uses() {
                        at.push((u.edge().start().id(), i));
                        at.push((u.edge().end().id(), i));
                    }
                }
            }
        }
        at.sort_unstable();
        for w in at.windows(2) {
            if let [(v0, a), (v1, b)] = *w
                && v0 == v1
            {
                let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
                if let Some(slot) = parent.get_mut(ra.max(rb)) {
                    *slot = ra.min(rb);
                }
            }
        }
        let mut draft = self.edit();
        // each piece after a shell's first gets a shell of its own in the same region
        let mut first: Vec<(ShellId, usize)> = Vec::new();
        let mut moved: Vec<(usize, ShellId)> = Vec::new();
        for i in 0..sides.len() {
            let r = root(&mut parent, i);
            let Some(&(_, s)) = sides.get(i) else {
                continue;
            };
            match first.iter().find(|&&(fs, _)| fs == s) {
                None => first.push((s, r)),
                Some(&(_, fr)) if fr == r => {}
                Some(_) => {
                    let to = if let Some(&(_, to)) = moved.iter().find(|&&(mr, _)| mr == r) {
                        to
                    } else {
                        let region = self.shell(s).map_or(RegionId::OUTSIDE, |x| x.region().id());
                        // a full table leaves the piece in its shell: the finish refuses it
                        let Ok(to) = draft.add_shell(ShellRecord::new(region)) else {
                            continue;
                        };
                        moved.push((r, to));
                        to
                    };
                    if let Some(slot) = sides.get_mut(i) {
                        slot.1 = to;
                    }
                }
            }
        }
        for &f in gone {
            draft.remove_face(f);
        }
        for e in orphan {
            draft.remove_edge(e);
        }
        for v in lone {
            draft.remove_vertex(v);
        }
        for (f, s) in sides {
            if let Some(rec) = draft.face_mut(f) {
                rec.sides = [s; 2];
            }
        }
        for s in unused {
            draft.remove_shell(s);
        }
        // a region left with no shell is gone; every other one is void
        for r in self.regions() {
            let id = r.id();
            if r.shells().all(|s| kept.binary_search(&s.id()).is_err()) {
                draft.remove_region(id);
            } else if let Some(rec) = draft.region_mut(id) {
                rec.solid = false;
            }
        }
        draft.finish(doc).map(|(b, _)| b)
    }

    /// The body's own splits (`PF1686`): each edge with exactly two fins on two different
    /// faces whose surfaces are equal (`==`, [`Draft::heal`]'s test of one surface), ascending.
    /// A face merge would take such an edge out; an operation keeps it unless its caller
    /// asks ([`MergeFaces`](crate::op::MergeFaces)), as it is a split the body was given
    /// (drawn by the user, or imported).
    #[must_use]
    pub fn splits(&self) -> BTreeSet<EdgeId> {
        self.edges()
            .filter(|e| {
                let mut fins = e.fins();
                let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                    return false;
                };
                a.face != b.face
                    && self
                        .face(a.face)
                        .zip(self.face(b.face))
                        .is_some_and(|(fa, fb)| fa.surface() == fb.surface())
            })
            .map(Edge::id)
            .collect()
    }

    /// The live vertices in id order.
    pub fn vertices(
        &self,
    ) -> impl ExactSizeIterator<Item = Vertex<'_>> + DoubleEndedIterator + Clone {
        self.at().vertices()
    }

    /// A box holding the whole body (every face, edge and vertex, each grown by its
    /// accuracy and the resolution); `None` for an empty body or one that reaches infinity.
    /// Filled with every other box on first read.
    #[must_use]
    pub fn bounding_box(&self) -> Option<Extent3d> {
        self.cells.boxes(&self.t, self.resolution).body()
    }

    /// The points a body's size is read from: its vertices, and each edge's curve at a quarter,
    /// a half and three quarters of its interval (a collapsed edge adds none), finite ones only.
    /// The pin's measure of a body (SolidCraft's `span_of` on solidcore, `mesher::size::extent`
    /// in its mesher): three points along a closed edge keep a cylinder or a sphere, whose
    /// vertices can all sit on one seam, as wide as it is.
    #[must_use]
    pub fn span_points(&self) -> Vec<Point3> {
        let mut points: Vec<Point3> = self.vertices().map(Vertex::point).collect();
        for e in self.edges() {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                let (t0, t1) = (interval.min(), interval.max());
                points.extend((1..4).map(|i| curve.point(t0 + (t1 - t0) * f64::from(i) / 4.0)));
            }
        }
        points.retain(|p| p.is_finite());
        points
    }

    /// The body's size (mm): the diagonal of the axis box of [`Brep::span_points`], as the pin
    /// measures a body for its tolerances (a display mesh's chord is a thousandth of it). Not
    /// [`Brep::bounding_box`]'s, which holds every face grown by its accuracy and so is larger
    /// (a circle's box is its control net's). Zero for a body with no point.
    #[must_use]
    pub fn span(&self) -> f64 {
        let points = self.span_points();
        let Some(first) = points.first() else {
            return 0.0;
        };
        let (mut lo, mut hi) = (*first, *first);
        for p in &points {
            lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        (hi - lo).length()
    }

    /// The faces whose box ([`Face::bounding_box`]) meets `b`, and every face with no box,
    /// in id order: every face with a point within the resolution of `b` is among them.
    /// Walks a box tree over the faces, built on first read.
    pub fn faces_meeting(&self, b: Extent3d) -> impl ExactSizeIterator<Item = Face<'_>> {
        let at = self.at();
        self.cells
            .boxes(&self.t, self.resolution)
            .faces_meeting(b)
            .into_iter()
            .map(move |f| Finished::look(at.face(f)))
    }

    /// The face box tree [`faces_meeting`](Self::faces_meeting) walks, read-only: for a
    /// query that descends two bodies' trees together (research 74 §48). Built on first
    /// read.
    #[must_use]
    pub fn face_tree(&self) -> FaceTree<'_> {
        self.cells.boxes(&self.t, self.resolution).face_tree()
    }

    /// Empties every cell: the body cells, and the cells of each record this body alone
    /// holds. What is shed is filled again on the next read that needs it.
    pub fn shed_cells(&mut self) {
        self.cells = Arc::default();
        for f in self.t.faces.unique_mut() {
            if let Some(f) = Arc::get_mut(f) {
                f.cells.reset();
            }
        }
        for g in self.t.edges.unique_mut() {
            g.cells.reset();
        }
    }

    /// Adds a Sampled or Decided `note` to [`Brep::noted`] where it is not there yet: one an
    /// operation run inside the one finishing settled on its own result.
    pub(crate) fn note(&mut self, note: Basis) {
        self.t.note(note);
    }

    /// Adds `from`'s notes ([`Brep::noted`]) to this body's, those it has already kept once:
    /// for an operation whose result reads a body it neither builds on nor takes as an operand
    /// (a body its tools were sized or placed from), so the notes made building that body
    /// are the result's too (row PF3476).
    pub fn note_all(&mut self, from: &Brep) {
        for &n in from.noted() {
            self.note(n);
        }
    }

    /// Records that `at` owes the proof `note` names ([`crate::op::settle`]): `note` is
    /// [`Basis::Sampled`] for a retry, [`Basis::Deferred`] for a proof skipped under
    /// `Proofs::Defer` or [`Basis::Decided`] for a sampled decision under `Proofs::Sample`. A
    /// decision is placed on `at` whatever it owes (research 105 §3.4): nothing more where an
    /// edge of `at` records a decision of its kind already; else a face's goes on the first
    /// edge of its loops that owes no proof, so a debt already recorded there keeps its name
    /// (row PF3627), and only where every one owes one on its first edge, the join raising the
    /// record to Decided. An edge or vertex takes it joined to its record ([`Basis::join`]), its
    /// accuracy kept, where it owes no proof of that sort yet; a face, on the first edge of its
    /// loops that owes none. Where `at` is gone, a region, a shell, a face with no edge or
    /// `None`, the note is the whole body's: it goes on the body's first edge that owes none
    /// (as the boolean's imprint records a face pair it cannot place). Only the basis changes,
    /// never an accuracy, a shape or a reference, so no cell is reset and the changes stand.
    /// A deferral goes only where [`crate::op::deferred`] will list it (row PF2852): on an
    /// edge none of whose records owes a proof (its own nor its uses' bounds), else on an end
    /// of one of those edges that owes none; where every one is taken it is not recorded and
    /// `false` is returned, so the caller warns of it rather than drop it. Otherwise `false`
    /// only for a body with no edge. A decision takes an edge whose record is not `Stated`
    /// before one whose record is (row PF5119): joined over an importer's statement it would
    /// erase it. A Sampled or Decided note is also kept at body level ([`Brep::noted`])
    /// wherever it is placed.
    pub(crate) fn owe(&mut self, at: Option<Entity>, note: Basis) -> bool {
        // the body keeps every Sampled and Decided note whatever becomes of its entity (PF3476)
        self.t.note(note);
        // A retry's note goes where no Sampled debt is; a deferral's where nothing is owed
        // (by the join order a Sampled record absorbs it).
        // A decision goes on its entity whatever it owes (research 105 §3.4): the join raises
        // the record to Decided, so a decision is never dropped for want of a free edge.
        let free = |r: Option<&Arc<Recorded>>| match note {
            Basis::Deferred { .. } => r.is_none_or(|r| r.basis.owes().is_none()),
            Basis::Decided { .. } => true,
            Basis::Measured
            | Basis::Certified(_)
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Sampled { .. } => free(r),
        };
        let edges: Vec<EdgeId> = match at {
            Some(Entity::Vertex(id)) if self.t.vertices.get(id).is_some() => {
                if let Some(v) = self.t.vertices.get_mut(id)
                    && free(v.accuracy.as_ref())
                {
                    v.accuracy = Some(owing(note, v.accuracy.as_deref()));
                }
                return true;
            }
            Some(Entity::Edge(id)) if self.t.edges.get(id).is_some() => vec![id],
            Some(Entity::Face(id)) => self.t.faces.get(id).map_or_else(Vec::new, |f| {
                f.loops
                    .iter()
                    .flat_map(|l| l.uses.iter().map(|u| u.edge))
                    .collect()
            }),
            _ => Vec::new(),
        };
        let edges = if edges.is_empty() {
            self.t.edges.iter().map(|(id, _)| id).collect()
        } else {
            edges
        };
        let Some(&first) = edges.first() else {
            return false;
        };
        if let Basis::Deferred { .. } = note {
            return self.owe_deferred(&edges, note);
        }
        // one owed proof per entity: an edge already owing one keeps it; a decision, which
        // goes on whatever it owes, takes an edge owing none first, so no debt loses its name
        let owes_none = |e: EdgeId| {
            self.t
                .edges
                .get(e)
                .is_some_and(|g| g.accuracy.as_ref().is_none_or(|r| r.basis.owes().is_none()))
        };
        // a decision of a kind one of them records already is recorded: the check asks those
        // faces again whatever the number of decisions taken on them
        if let Basis::Decided { owed } = note
            && edges.iter().any(|&e| {
                self.t
                    .edges
                    .get(e)
                    .and_then(|g| g.accuracy.as_ref())
                    .is_some_and(|r| r.basis.decided() == Some(owed))
            })
        {
            return true;
        }
        // an edge whose record is an importer's statement last: a decision joined over it
        // would erase the statement, and the check would read the import's own record as a
        // raise of the construction's (`LooseEdge`, row PF5119)
        let made = |e: EdgeId| {
            owes_none(e)
                && self.t.edges.get(e).is_some_and(|g| {
                    !g.accuracy
                        .as_ref()
                        .is_some_and(|r| matches!(r.basis, Basis::Stated))
                })
        };
        let edge = match note {
            Basis::Decided { .. } => edges
                .iter()
                .copied()
                .find(|&e| made(e))
                .or_else(|| edges.iter().copied().find(|&e| owes_none(e))),
            Basis::Measured
            | Basis::Certified(_)
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Sampled { .. }
            | Basis::Deferred { .. } => None,
        }
        .or_else(|| {
            edges.iter().copied().find(|&e| {
                self.t
                    .edges
                    .get(e)
                    .is_some_and(|g| free(g.accuracy.as_ref()))
            })
        })
        .unwrap_or(first);
        if let Some(e) = self.t.edges.get_mut(edge)
            && free(e.accuracy.as_ref())
        {
            e.accuracy = Some(owing(note, e.accuracy.as_deref()));
        }
        true
    }

    /// [`Brep::owe`] for a deferral among `edges`: on the first edge none of whose records
    /// owes a proof, else on the first end of them whose record owes none, so that
    /// [`crate::op::deferred`], which lists one skipped proof per entity, lists this one;
    /// `false` where every such entity already owes one.
    fn owe_deferred(&mut self, edges: &[EdgeId], note: Basis) -> bool {
        let owes = |r: Option<&Arc<Recorded>>| r.is_some_and(|r| r.basis.owes().is_some());
        // perf: one pass over the loops' uses per deferral noted (only under Proofs::Defer).
        let mut taken: BTreeSet<EdgeId> = BTreeSet::new();
        for (_, f) in self.t.faces.iter() {
            for u in f.loops.iter().flat_map(|l| l.uses.iter()) {
                if owes(u.bound.as_ref()) {
                    taken.insert(u.edge);
                }
            }
        }
        let open = |e: EdgeId, g: &EdgeGeom| !taken.contains(&e) && !owes(g.accuracy.as_ref());
        if let Some(e) = edges
            .iter()
            .copied()
            .find(|&e| self.t.edges.get(e).is_some_and(|g| open(e, g)))
            && let Some(g) = self.t.edges.get_mut(e)
        {
            g.accuracy = Some(owing(note, g.accuracy.as_deref()));
            return true;
        }
        let ends: Vec<VertexId> = edges
            .iter()
            .filter_map(|&e| self.t.edges.get(e).map(|g| g.ends))
            .flatten()
            .collect();
        for v in ends {
            if let Some(r) = self.t.vertices.get_mut(v)
                && !owes(r.accuracy.as_ref())
            {
                r.accuracy = Some(owing(note, r.accuracy.as_deref()));
                return true;
            }
        }
        false
    }

    #[cfg(test)]
    pub(crate) fn body_cells(&self) -> &BodyCells {
        &self.cells
    }

    /// One past the highest region id ever given, the outside's included.
    #[must_use]
    pub fn region_slots(&self) -> usize {
        self.t.regions.slots()
    }

    /// One past the highest shell id ever given.
    #[must_use]
    pub fn shell_slots(&self) -> usize {
        self.t.shells.slots()
    }

    /// One past the highest face id ever given: the length of a dense side table or bitset
    /// keyed by face id.
    #[must_use]
    pub fn face_slots(&self) -> usize {
        self.t.faces.slots()
    }

    /// One past the highest edge id ever given.
    #[must_use]
    pub fn edge_slots(&self) -> usize {
        self.t.edges.slots()
    }

    /// One past the highest vertex id ever given.
    #[must_use]
    pub fn vertex_slots(&self) -> usize {
        self.t.vertices.slots()
    }

    pub(crate) const fn tables(&self) -> &Tables {
        &self.t
    }

    /// The body's content hash cell (`content`).
    pub(crate) fn body_content(&self) -> &std::sync::OnceLock<u64> {
        self.cells.content()
    }

    /// The body's contract proof cell (`proof`).
    pub(crate) fn proof_cell(&self) -> &std::sync::OnceLock<crate::proof::ContractProof> {
        self.cells.proof()
    }
}

/// Each slot's new number: live slots numbered in order, empty ones `None`.
fn renumber<I: Id, T>(table: &Table<I, T>) -> Vec<Option<u32>> {
    let mut map = vec![None; table.slots()];
    for (new, (old, _)) in table.iter().enumerate() {
        if let Some(slot) = map.get_mut(old.slot()) {
            *slot = Some(new as u32);
        }
    }
    map
}

/// The live records of `table`, each rewritten by `f`, in fresh dense slots.
fn rebuilt<I: Id, T: Clone>(table: &Table<I, T>, f: impl Fn(&T) -> T) -> Table<I, T> {
    let mut out = Table::default();
    for (_, record) in table.iter() {
        // Fewer slots than the source, which fit in a `u32`.
        out.push(f(record)).ok();
    }
    out
}
