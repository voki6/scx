// Written for solidcorex. Apache-2.0.
//! The editable body (01 §2.3): every write goes through a [`Draft`], and
//! [`Draft::finish`] checks it and gives back an immutable [`Brep`].
//!
//! A draft made by [`Brep::edit`] shares every table with its body until it writes one;
//! [`Brep::into_draft`] writes in place where the body held the only reference.
//!
//! The cell rules (01 §3.2, research 63 §6.9) live here: the mutable accessors are the only
//! way to write a record, and each resets what the write could make stale. A record's cells
//! read that record alone, so [`Draft::face_mut`] and [`Draft::edge_mut`] reset the cells
//! of the record they hand out and nothing else, `add_face` and `add_edge` reset the
//! incoming record's, and an adjacency or vertex write resets none. A draft has no body
//! cells; `finish` starts the body's empty, seeded with the boxes of the body it was made
//! from where the edit left them standing.
//!
//! A draft made from a finished body also notes, at each first write to a record that body
//! had, which check instances read it, so `finish` checks only those and the records the
//! draft made (research 63 §6.14).

mod curve_join;
mod heal;
mod lumps;
mod radial;
mod reverse;
mod split;
mod transform;

pub(crate) use heal::{joined_geom, larger};

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::cert::Basis;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Resolution;

use crate::body::BodyCells;
use crate::brep::Brep;
use crate::cells::FaceCells;
use crate::changes::{Changes, LineageError, Log, Operand, Origin, Tracked};
use crate::check;
use crate::document::Document;
use crate::error::{Absent, TableFull};
use crate::finish::Unfinished;
use crate::id::{EdgeId, Entity, EntityKind, FaceId, RegionId, ShellId, VertexId};
use crate::op::Removed;
use crate::record::{
    EdgeAdj, EdgeGeom, EdgeShape, FaceRecord, Fin, RegionRecord, ShellRecord, VertexRecord,
};
use crate::tables::Tables;
use crate::touched::Touched;
use crate::view::{At, Drafting, Edge, Face, Region, Shell, Vertex};

pub use heal::{EdgeJoin, FaceMerge, Healed, Left, Refusal, Why};
pub use radial::FinOrderError;
pub use reverse::ReverseError;
pub use split::SplitError;
pub use transform::TransformError;

/// A body being edited.
#[derive(Debug, Clone)]
pub struct Draft {
    t: Tables,
    /// Edges whose curve is not yet attached (63 A10): their stored shape is a placeholder
    /// no view shows.
    pending: BTreeSet<EdgeId>,
    /// What the edit has done, for [`Changes`].
    log: Log,
    /// What the draft touched of the body it was made from, for `finish`.
    touched: Touched,
}

/// How a finish settles the sides of the closed shells.
#[derive(Debug, Clone, Copy)]
enum Sides {
    /// By the orientation check.
    Checked,
    /// Taken from the bodies the draft was made of, unchecked; `held` where every one of
    /// them had its sides hold.
    Carried { held: bool },
}

impl Sides {
    /// Whether the finished body's sides hold, for its next edit.
    const fn hold(self) -> bool {
        match self {
            Self::Checked => true,
            Self::Carried { held } => held,
        }
    }
}

impl Default for Draft {
    fn default() -> Self {
        Self::new()
    }
}

impl Draft {
    /// An empty draft: the outside region alone.
    #[must_use]
    pub fn new() -> Self {
        let t = Tables::empty();
        Self {
            log: Log::new(&t),
            t,
            pending: BTreeSet::new(),
            touched: Touched::whole(),
        }
    }

    /// A complete replacement. Keep the same log as removing every live
    /// face, edge and vertex in turn, including across holes in the tables.
    pub(crate) fn replacing(t: &Tables) -> Self {
        let mut log = Log::new(t);
        for (f, _) in t.faces.iter() {
            log.removed(f.into());
        }
        for (e, _) in t.edges.iter() {
            log.removed(e.into());
        }
        for (v, _) in t.vertices.iter() {
            log.removed(v.into());
        }
        let mut regions = t.regions.clone();
        for (id, _) in t.regions.iter().skip(1) {
            regions.remove(id);
        }
        // perf: the old geometry and adjacency would be copied on first
        // write, only to be discarded. No old fin or shell survives.
        Self {
            t: Tables {
                regions,
                shells: t.shells.vacated(),
                faces: t.faces.vacated(),
                edges: t.edges.vacated(),
                adjacency: t.adjacency.vacated(),
                vertices: t.vertices.vacated(),
                removed: t.removed.clone(),
                noted: t.noted.clone(),
            },
            log,
            pending: BTreeSet::new(),
            touched: Touched::whole(),
        }
    }

    /// A draft of the finished body `t`, stamped `resolution`, with its body cells.
    ///
    /// A body whose sides do not hold ([`Draft::finish_unoriented`], or
    /// [`Draft::finish_sides_carried`] from such a body) is drafted as a whole: the next
    /// `finish` has nothing proved to build on.
    pub(crate) fn from_body(
        t: Tables,
        resolution: Resolution,
        cells: Arc<BodyCells>,
        oriented: bool,
    ) -> Self {
        Self {
            log: Log::new(&t),
            touched: if oriented {
                Touched::of(&t, resolution, cells)
            } else {
                Touched::whole()
            },
            t,
            pending: BTreeSet::new(),
        }
    }

    fn at(&self) -> At<'_, Drafting<'_>> {
        At::drafting(&self.t, &self.pending)
    }

    /// Checks the draft and stamps it with `doc`'s resolution, and says what the edit
    /// changed since the draft was made.
    ///
    /// A draft made by [`Brep::edit`] or [`Brep::into_draft`] and finished under that
    /// body's resolution checks only the records it wrote or made and those whose rules read
    /// them, and refuses exactly when checking the whole body would, with the same cause.
    ///
    /// A closed shell must enclose the side of its region it is the boundary of: a body
    /// inside out is refused with [`FinishCause::Orientation`](crate::FinishCause::Orientation),
    /// and so is one whose side the volume cannot decide ([`Draft::finish_unoriented`] skips
    /// the check).
    ///
    /// # Errors
    ///
    /// [`Unfinished`], holding the draft unchanged and the [`FinishCause`](crate::FinishCause).
    pub fn finish(self, doc: &Document) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_with(doc.resolution(), Sides::Checked)
    }

    /// [`finish`](Self::finish) for an operation whose closed shells take their sides from
    /// the bodies `from` it was made of, as a Boolean's do (each kept face keeps its
    /// operand's side; the pin's Boolean measures no volume after it builds): every check
    /// but the orientation's, which is the caller's (ops don't self-check, Brett 12-08;
    /// `scx_check::contract` proves it). The body's sides hold, for the next edit's
    /// [`finish`](Self::finish), where every body of `from` has them held; otherwise it is
    /// as one from [`finish_unoriented`](Self::finish_unoriented), and its next edit is
    /// checked whole. `from` must hold the body the draft was made from.
    ///
    /// # Errors
    ///
    /// As [`finish`](Self::finish), but never an orientation cause.
    pub fn finish_sides_carried(
        self,
        doc: &Document,
        from: &[&Brep],
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let held = from.iter().all(|b| b.sides_hold());
        self.finish_with(doc.resolution(), Sides::Carried { held })
    }

    fn finish_with(
        self,
        res: Resolution,
        sides: Sides,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        if !self.touched.applies(res) {
            return self.finish_whole(res, sides);
        }
        let check = matches!(sides, Sides::Checked);
        match check::run_touched(&self.t, &self.pending, res, &self.touched, check) {
            Ok(dirty) => {
                let seed = self.touched.seed(dirty);
                let written = self.log.written_faces();
                let changes = self.log.changes(&self.t);
                let mut t = self.t;
                crate::made::carry(&mut t, &written, &changes);
                let held = sides.hold();
                Ok((Brep::from_tables_seeded(t, res, seed, held), changes))
            }
            Err(cause) => Err(Box::new(Unfinished { draft: self, cause })),
        }
    }

    /// [`finish`](Self::finish) checking the whole body, however the draft was made: what
    /// `finish` must agree with, for tests.
    ///
    /// # Errors
    ///
    /// As [`finish`](Self::finish).
    #[doc(hidden)]
    pub fn finish_checking_all(self, doc: &Document) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_whole(doc.resolution(), Sides::Checked)
    }

    /// [`finish`](Self::finish) without the orientation check of closed shells
    /// ([`FinishCause::Orientation`](crate::FinishCause::Orientation)): a closed shell may
    /// enclose the wrong side of its region.
    ///
    /// For a builder that labels a trial body and decides its orientation afterwards by a
    /// certified volume sign, and for tests of what reads a body inside out. The body
    /// remembers it: a draft of it is finished whole, so an edit cannot launder it.
    ///
    /// # Errors
    ///
    /// As [`finish`](Self::finish), but never an orientation cause.
    pub fn finish_unoriented(self, doc: &Document) -> Result<(Brep, Changes), Box<Unfinished>> {
        self.finish_whole(doc.resolution(), Sides::Carried { held: false })
    }

    fn finish_whole(
        self,
        res: Resolution,
        sides: Sides,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let check = matches!(sides, Sides::Checked);
        match check::run(&self.t, &self.pending, res, check) {
            Ok(()) => {
                let written = self.log.written_faces();
                let changes = self.log.changes(&self.t);
                let mut t = self.t;
                crate::made::carry(&mut t, &written, &changes);
                Ok((Brep::from_tables(t, res, sides.hold()), changes))
            }
            Err(cause) => Err(Box::new(Unfinished { draft: self, cause })),
        }
    }

    /// [`finish`](Self::finish) checking only the references (BR1's check), for the tests of
    /// `Changes`, whose edits are bookkeeping and need not leave a valid body.
    #[cfg(test)]
    pub(crate) fn finish_references_only(
        self,
        doc: Document,
    ) -> Result<(Brep, Changes), Box<Unfinished>> {
        let checked = match self.pending.first() {
            Some(&edge) => Err(crate::FinishCause::MissingCurve { edge }),
            None => check::references(&self.t).map_err(crate::FinishCause::Structure),
        };
        match checked {
            Ok(()) => {
                let changes = self.log.changes(&self.t);
                Ok((Brep::from_tables(self.t, doc.resolution(), true), changes))
            }
            Err(cause) => Err(Box::new(Unfinished { draft: self, cause })),
        }
    }

    // Adding.

    /// Adds a region, solid or void.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the region ids have run out.
    pub fn add_region(&mut self, solid: bool) -> Result<RegionId, TableFull> {
        self.t.regions.push(RegionRecord::new(solid))
    }

    /// Adds a shell.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the shell ids have run out.
    pub fn add_shell(&mut self, shell: ShellRecord) -> Result<ShellId, TableFull> {
        self.t.shells.push(shell)
    }

    /// Leaves the next `count` ids of `kind` unused, as if each had been added and removed:
    /// the next add of that kind gets the id after them. A reader that keeps a body's ids
    /// (01 §2.2) spells its deleted slots this way; no entity is created or removed, so the
    /// edit's [`Changes`] do not name them.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the ids would run past `u32`; nothing is skipped then.
    pub fn skip(&mut self, kind: EntityKind, count: u32) -> Result<(), TableFull> {
        match kind {
            EntityKind::Region => self.t.regions.skip(count),
            EntityKind::Shell => self.t.shells.skip(count),
            EntityKind::Face => self.t.faces.skip(count),
            EntityKind::Edge => {
                self.t.edges.skip(count)?;
                self.t.adjacency.skip(count)
            }
            EntityKind::Vertex => self.t.vertices.skip(count),
        }
    }

    /// Adds a vertex.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the vertex ids have run out.
    pub fn add_vertex(&mut self, vertex: VertexRecord) -> Result<VertexId, TableFull> {
        self.t.vertices.push(vertex)
    }

    /// Adds an edge with no fins; [`Draft::add_face`] adds them.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the edge ids have run out.
    pub fn add_edge(&mut self, mut edge: EdgeGeom) -> Result<EdgeId, TableFull> {
        edge.cells.reset();
        let id = self.t.edges.push(edge)?;
        // The two parts are in step, so this takes the same slot.
        self.t.adjacency.push(EdgeAdj::default())?;
        Ok(id)
    }

    /// Adds an edge from `ends[0]` to `ends[1]` whose curve comes later, from
    /// [`Draft::attach_curve`]. Until then its view's shape is `None`, and `finish` refuses
    /// the draft with [`FinishCause::MissingCurve`](crate::FinishCause::MissingCurve).
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the edge ids have run out.
    pub fn add_edge_pending(&mut self, ends: [VertexId; 2]) -> Result<EdgeId, TableFull> {
        let id = self.add_edge(EdgeGeom::new(EdgeShape::Collapsed, ends))?;
        self.pending.insert(id);
        Ok(id)
    }

    /// Gives `edge` its curve over `interval`, whether or not it had one.
    ///
    /// # Errors
    ///
    /// [`Absent`] when the draft holds no such edge.
    pub fn attach_curve(
        &mut self,
        edge: EdgeId,
        curve: Curve,
        interval: Extent1d,
    ) -> Result<(), Absent> {
        let geom = self.edge_mut(edge).ok_or_else(|| Absent {
            entity: edge.into(),
        })?;
        geom.shape = EdgeShape::Curve { curve, interval };
        self.pending.remove(&edge);
        Ok(())
    }

    /// Adds a face, and appends a fin for each of its uses to its edge's radial order, loop
    /// by loop. Where an edge has more than two fins, the caller puts them in radial order
    /// with [`Draft::adjacency_mut`].
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the face ids have run out.
    pub fn add_face(&mut self, mut face: FaceRecord) -> Result<FaceId, TableFull> {
        face.cells.reset();
        let fins: Vec<_> = face
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| (u.edge, u.sense))
            .collect();
        let id = self.t.faces.push(Arc::new(face))?;
        for (edge, sense) in fins {
            self.touched.fins(&self.t, edge);
            if let Some(adj) = self.t.adjacency.get_mut(edge) {
                adj.fins.push(Fin::new(id, sense));
            }
        }
        Ok(id)
    }

    /// For each shell of `ids`, whether it is closed and encloses a positive volume on its
    /// region's side (a solid's material shell), decided as `finish`'s orientation check
    /// decides it: `Some(false)` for a negative one (a piece laid out as a solid that is
    /// really a cavity's lining), `None` when it is not closed, has no volume to the
    /// arithmetic's precision, or the rules cannot decide it. For a builder that lays out
    /// pieces before it knows which enclose which (the pin's flux sign in its sew's
    /// `assemble`).
    #[must_use]
    pub fn shells_enclose(&self, ids: &[ShellId]) -> Vec<Option<bool>> {
        check::shells_enclose(&self.t, ids)
    }

    // Writing.

    /// The region's record, to write.
    pub fn region_mut(&mut self, id: RegionId) -> Option<&mut RegionRecord> {
        self.t.regions.get_mut(id)
    }

    /// The shell's record, to write.
    pub fn shell_mut(&mut self, id: ShellId) -> Option<&mut ShellRecord> {
        self.touched.shell(&self.t, id);
        self.t.shells.get_mut(id)
    }

    /// The face's record, to write. Resets its cells, and
    /// copies the record first if it is shared.
    ///
    /// The fins do not follow a loop edit: a caller that adds, removes or re-senses a use
    /// writes its edges' fins with [`Draft::adjacency_mut`] to match.
    ///
    /// The first write to a face the draft started with keeps its record as it was, for
    /// [`Changes`]: after [`Brep::into_draft`] that write copies the record once.
    pub fn face_mut(&mut self, id: FaceId) -> Option<&mut FaceRecord> {
        self.take_face_cells(id).map(|(face, _)| face)
    }

    /// The one write path. Leave empty cells on the record. A split can
    /// take the old cells with it to keep just the loops it did not touch.
    fn take_face_cells(&mut self, id: FaceId) -> Option<(&mut FaceRecord, FaceCells)> {
        self.touched.face(&self.t, id);
        let face = self.t.faces.get_mut(id)?;
        self.log.face_written(id, face);
        let face = Arc::make_mut(face);
        let cells = core::mem::take(&mut face.cells);
        Some((face, cells))
    }

    /// Edits the face's record with `edit`, as [`Draft::face_mut`], and then keeps its
    /// edges' fins in step with its uses: a use removed takes one fin of its sense off its
    /// edge, and a use added appends one. Where an edge has more than two fins, the caller
    /// puts them in radial order with [`Draft::adjacency_mut`]. A face whose cells were
    /// filled has them filled again for the edited record, each loop the edit kept taking
    /// its old boxes rather than enclosing its pcurves again. `None` when the draft holds no
    /// such face.
    pub fn edit_face<R>(
        &mut self,
        id: FaceId,
        edit: impl FnOnce(&mut FaceRecord) -> R,
    ) -> Option<R> {
        let before = self.t.faces.get(id)?;
        let mut was = fin_keys(before);
        // The record as it was, to seed the edited one with what its cells hold of the loops
        // the edit keeps.
        let old = before.cells.can_seed().then(|| Arc::clone(before));
        let face = self.face_mut(id)?;
        let out = edit(face);
        if let Some(old) = old {
            face.cells = FaceCells::seeded(&old, face);
        }
        let mut now = fin_keys(face);
        // The uses both lists share at their starts and ends are fins kept as they are:
        // dropping them from both leaves the same uses removed and added, in the same
        // order, and an edit of a few uses of a face of many sorts only those.
        let head = was.iter().zip(&now).take_while(|(a, b)| a == b).count();
        let tail = was
            .iter()
            .skip(head)
            .rev()
            .zip(now.iter().skip(head).rev())
            .take_while(|(a, b)| a == b)
            .count();
        was.truncate(was.len().saturating_sub(tail));
        now.truncate(now.len().saturating_sub(tail));
        let (mut was, mut now) = (was.split_off(head), now.split_off(head));
        was.sort_unstable();
        now.sort_unstable();
        let (mut i, mut j) = (0, 0);
        loop {
            match (was.get(i), now.get(j)) {
                (Some(a), Some(b)) if a == b => {
                    i += 1;
                    j += 1;
                }
                (Some(&(edge, forward)), b) if b.is_none_or(|b| (edge, forward) < *b) => {
                    let fin = Fin::new(id, sense(forward));
                    self.touched.fins(&self.t, edge);
                    if let Some(adj) = self.t.adjacency.get_mut(edge)
                        && let Some(at) = adj.fins.iter().position(|f| *f == fin)
                    {
                        adj.fins.remove(at);
                    }
                    i += 1;
                }
                (_, Some(&(edge, forward))) => {
                    self.touched.fins(&self.t, edge);
                    if let Some(adj) = self.t.adjacency.get_mut(edge) {
                        adj.fins.push(Fin::new(id, sense(forward)));
                    }
                    j += 1;
                }
                (_, None) => break,
            }
        }
        Some(out)
    }

    /// The edge's geometry part, to write. Resets its cells; no face's cell reads it.
    pub fn edge_mut(&mut self, id: EdgeId) -> Option<&mut EdgeGeom> {
        self.touched.geom(&self.t, id);
        let geom = self.t.edges.get_mut(id)?;
        self.log.edge_written(id, geom);
        geom.cells.reset();
        Some(geom)
    }

    /// The edge's adjacency part, to write: its radial order. Resets no cell.
    pub fn adjacency_mut(&mut self, id: EdgeId) -> Option<&mut EdgeAdj> {
        self.touched.fins(&self.t, id);
        self.t.adjacency.get_mut(id)
    }

    /// The vertex's record, to write. Resets no cell: no record's cell reads a vertex.
    pub fn vertex_mut(&mut self, id: VertexId) -> Option<&mut VertexRecord> {
        self.log.vertex_written(id, self.t.vertices.get(id)?);
        self.touched.vertex(id);
        self.t.vertices.get_mut(id)
    }

    /// The first end of `edge` whose curve point stands off its vertex past the edge's
    /// reach and the vertex's under `doc`, as [`Draft::finish`] refuses it
    /// ([`GeometryCause::EdgeEndOffVertex`](crate::GeometryCause::EdgeEndOffVertex), the same
    /// rule): for a caller that decides such an end before it writes the pcurves that meet
    /// there (an import's heal raises the vertex, `scx-import-sc`). `None` where both ends are
    /// within, the edge has no curve or its curve is pending, or the draft does not hold it.
    #[must_use]
    pub fn edge_end_off(&self, edge: EdgeId, doc: &Document) -> Option<crate::GeometryCause> {
        if self.pending.contains(&edge) {
            return None;
        }
        let geom = self.t.edges.get(edge)?;
        check::ends_on_vertices(&self.t, doc.resolution(), edge, geom).err()
    }

    // Removing.

    /// Removes the region. The outside region cannot be removed: `None`.
    pub fn remove_region(&mut self, id: RegionId) -> Option<RegionRecord> {
        if id == RegionId::OUTSIDE {
            return None;
        }
        let region = self.t.regions.remove(id)?;
        self.touched.region_removed(id);
        Some(region)
    }

    /// Removes the shell.
    pub fn remove_shell(&mut self, id: ShellId) -> Option<ShellRecord> {
        let shell = self.t.shells.remove(id)?;
        self.touched.shell_removed(id);
        Some(shell)
    }

    /// Removes the face, and its fins from its edges.
    pub fn remove_face(&mut self, id: FaceId) -> Option<FaceRecord> {
        let face = self.drop_face(id)?;
        self.log.removed(id.into());
        Some(face)
    }

    /// Removes the face and its fins, recording nothing.
    fn drop_face(&mut self, id: FaceId) -> Option<FaceRecord> {
        self.touched.face(&self.t, id);
        let face = self.t.faces.remove(id)?;
        let mut edges: Vec<EdgeId> = face
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .collect();
        edges.sort_unstable();
        edges.dedup();
        for e in edges {
            self.touched.fins(&self.t, e);
            if let Some(adj) = self.t.adjacency.get_mut(e) {
                adj.fins.retain(|f| f.face != id);
            }
        }
        Some(Arc::unwrap_or_clone(face))
    }

    /// Removes the edge, both parts.
    pub fn remove_edge(&mut self, id: EdgeId) -> Option<(EdgeGeom, EdgeAdj)> {
        let removed = self.drop_edge(id)?;
        self.log.removed(id.into());
        Some(removed)
    }

    fn drop_edge(&mut self, id: EdgeId) -> Option<(EdgeGeom, EdgeAdj)> {
        self.touched.edge_removed(&self.t, id);
        let geom = self.t.edges.remove(id)?;
        let adj = self.t.adjacency.remove(id).unwrap_or_default();
        self.pending.remove(&id);
        Some((geom, adj))
    }

    /// Removes the vertex.
    pub fn remove_vertex(&mut self, id: VertexId) -> Option<VertexRecord> {
        let vertex = self.t.vertices.remove(id)?;
        self.touched.vertex_removed(id);
        self.log.removed(id.into());
        Some(vertex)
    }

    // Lineage (01 §2.6): what the operation declares for `Changes`.

    /// Records that the new entity `new` came from `origin`; an entity may have several.
    /// An origin naming another new entity stands for that entity's origins as declared so
    /// far. A new entity with none declared is [`Origin::Free`].
    ///
    /// # Errors
    ///
    /// [`LineageError::NotCreated`] when `new` is not live or the draft started with it;
    /// [`LineageError::UnknownOrigin`] when `origin` names this body's entity that the draft
    /// neither started with nor holds, or a region or shell of it.
    pub fn derive<I: Tracked>(&mut self, new: I, origin: Origin) -> Result<(), LineageError> {
        let entity: Entity = new.into();
        if self.log.started_with(entity) || !self.holds(entity) {
            return Err(LineageError::NotCreated { entity });
        }
        let own = match origin {
            Origin::Offset(e) => Some(e),
            o => o.part_of(),
        };
        if let Some(e) = own
            && (Origin::of(e).is_none() || !(self.log.started_with(e) || self.holds(e)))
        {
            return Err(LineageError::UnknownOrigin { origin });
        }
        let origins = self.log.resolve(origin);
        self.log.derive(entity, origins);
        Ok(())
    }

    /// Records that `operand`'s `entity` lies on `onto`, which takes its place.
    ///
    /// # Errors
    ///
    /// [`Absent`] when the draft holds no `onto`.
    pub fn coincident<I: Tracked>(
        &mut self,
        operand: Operand,
        entity: I,
        onto: I,
    ) -> Result<(), Absent> {
        let onto: Entity = onto.into();
        if !self.holds(onto) {
            return Err(Absent { entity: onto });
        }
        self.log.coincident(operand, entity.into(), onto);
        Ok(())
    }

    /// Merges the face `absorbed` into `survivor`: removes it, and its fins, and gives it
    /// back. The caller makes `survivor`'s loops whole (with [`Draft::edit_face`]). `None`
    /// when either is not live, or they are one face.
    pub fn merge_face(&mut self, absorbed: FaceId, survivor: FaceId) -> Option<FaceRecord> {
        self.t.faces.get(survivor)?;
        if absorbed == survivor {
            return None;
        }
        let face = self.drop_face(absorbed)?;
        self.log.absorbed(absorbed.into(), survivor.into());
        Some(face)
    }

    /// Merges the edge `absorbed` into `survivor`: removes it, both parts, and gives it
    /// back, a mark its record carries (Sampled, Deferred or Decided) joined into the
    /// survivor's ([`scx_num::cert::Basis::join`], row PF3475). `None` when either is not
    /// live, or they are one edge.
    pub fn merge_edge(
        &mut self,
        absorbed: EdgeId,
        survivor: EdgeId,
    ) -> Option<(EdgeGeom, EdgeAdj)> {
        self.t.edges.get(survivor)?;
        if absorbed == survivor {
            return None;
        }
        let edge = self.drop_edge(absorbed)?;
        // the absorbed edge's mark goes on with it (row PF3475): a merge never erases one
        if let Some(r) = edge
            .0
            .accuracy
            .as_deref()
            .filter(|r| r.basis.owes().is_some())
            && let Some(s) = self.edge_mut(survivor)
        {
            s.accuracy = Some(crate::op::owing(r.basis, s.accuracy.as_deref()));
        }
        self.log.absorbed(absorbed.into(), survivor.into());
        Some(edge)
    }

    /// Merges the vertex `absorbed` into `survivor`: removes it and gives it back, a mark its
    /// record carries (Sampled, Deferred or Decided) joined into the survivor's
    /// ([`scx_num::cert::Basis::join`], row PF3475). `None` when either is not live, or they
    /// are one vertex.
    pub fn merge_vertex(&mut self, absorbed: VertexId, survivor: VertexId) -> Option<VertexRecord> {
        self.t.vertices.get(survivor)?;
        if absorbed == survivor {
            return None;
        }
        let vertex = self.t.vertices.remove(absorbed)?;
        // the absorbed vertex's mark goes on with it (row PF3475): a merge never erases one
        if let Some(r) = vertex
            .accuracy
            .as_deref()
            .filter(|r| r.basis.owes().is_some())
            && let Some(s) = self.vertex_mut(survivor)
        {
            s.accuracy = Some(crate::op::owing(r.basis, s.accuracy.as_deref()));
        }
        self.touched.vertex_removed(absorbed);
        self.log.absorbed(absorbed.into(), survivor.into());
        Some(vertex)
    }

    /// Whether the draft holds `entity`.
    fn holds(&self, entity: Entity) -> bool {
        match entity {
            Entity::Region(r) => self.t.regions.get(r).is_some(),
            Entity::Shell(s) => self.t.shells.get(s).is_some(),
            Entity::Face(f) => self.t.faces.get(f).is_some(),
            Entity::Edge(e) => self.t.edges.get(e).is_some(),
            Entity::Vertex(v) => self.t.vertices.get(v).is_some(),
        }
    }

    /// The features left out so far, those of the body the draft was made from first
    /// ([`Brep::removed`]).
    #[must_use]
    pub fn removed(&self) -> &[Removed] {
        &self.t.removed
    }

    /// Records that the operation building this draft left `r` out: the finished body carries
    /// it ([`Brep::removed`]). An operation that reads a second body (a Boolean's tool) adds
    /// that body's list too, so its result answers for both.
    pub fn note_removed(&mut self, r: Removed) {
        self.t.removed.push(r);
    }

    /// Forgets the features left out so far: the draft is one part of a body taken apart,
    /// and another part answers for them, so a result made from all the parts lists each
    /// once.
    pub fn forget_removed(&mut self) {
        self.t.removed.clear();
    }

    /// Records every feature `body` left out ([`Brep::removed`]), in its order, after those
    /// noted so far, and every sampled decision and retry it notes ([`Brep::noted`]) the draft
    /// does not hold yet: an operation whose result is not a draft of `body` (built afresh, or a
    /// draft of another operand) reads `body`, so its result answers for them too (PF2821,
    /// PF3476).
    pub fn carry(&mut self, body: &Brep) {
        self.t.removed.extend_from_slice(body.removed());
        for &n in body.noted() {
            self.t.note(n);
        }
    }

    /// The sampled decisions and retries noted so far, those of the body the draft was made
    /// from first ([`Brep::noted`]).
    #[must_use]
    pub fn noted(&self) -> &[Basis] {
        self.t.noted()
    }

    /// Records that the operation building this draft took a sampled decision or a retry, a
    /// [`Basis::Decided`] or [`Basis::Sampled`] `note`, at body level: the finished body carries
    /// it ([`Brep::noted`]) once. Any other basis is no such note and is not recorded. An
    /// operation records its notes through its settle ([`crate::op::settle`]); this is for a
    /// reader that rebuilds a body whose list was saved.
    pub fn note(&mut self, note: Basis) {
        self.t.note(note);
    }

    // Reading: the same views as a `Brep`'s, at the draft stage.

    /// The region `id`.
    #[must_use]
    pub fn region(&self, id: RegionId) -> Option<Region<'_, Drafting<'_>>> {
        self.at().region(id)
    }

    /// The shell `id`.
    #[must_use]
    pub fn shell(&self, id: ShellId) -> Option<Shell<'_, Drafting<'_>>> {
        self.at().shell(id)
    }

    /// The face `id`.
    #[must_use]
    pub fn face(&self, id: FaceId) -> Option<Face<'_, Drafting<'_>>> {
        self.at().face(id)
    }

    /// The edge `id`.
    #[must_use]
    pub fn edge(&self, id: EdgeId) -> Option<Edge<'_, Drafting<'_>>> {
        self.at().edge(id)
    }

    /// The vertex `id`.
    #[must_use]
    pub fn vertex(&self, id: VertexId) -> Option<Vertex<'_, Drafting<'_>>> {
        self.at().vertex(id)
    }

    /// The live regions in id order.
    pub fn regions(
        &self,
    ) -> impl ExactSizeIterator<Item = Region<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().regions()
    }

    /// The live shells in id order.
    pub fn shells(
        &self,
    ) -> impl ExactSizeIterator<Item = Shell<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().shells()
    }

    /// The live faces in id order.
    pub fn faces(
        &self,
    ) -> impl ExactSizeIterator<Item = Face<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().faces()
    }

    /// The live edges in id order.
    pub fn edges(
        &self,
    ) -> impl ExactSizeIterator<Item = Edge<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().edges()
    }

    /// The live vertices in id order.
    pub fn vertices(
        &self,
    ) -> impl ExactSizeIterator<Item = Vertex<'_, Drafting<'_>>> + DoubleEndedIterator + Clone {
        self.at().vertices()
    }

    pub(crate) const fn tables(&self) -> &Tables {
        &self.t
    }
}

/// The `(edge, sense)` of each of `face`'s uses: the fins it needs.
/// The sense as `Forward`, to sort by (`Sense` has no order).
fn fin_keys(face: &FaceRecord) -> Vec<(EdgeId, bool)> {
    face.loops
        .iter()
        .flat_map(|l| &l.uses)
        .map(|u| (u.edge, u.sense == Sense::Forward))
        .collect()
}

const fn sense(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}
