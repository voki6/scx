// Written for solidcorex. Apache-2.0.
//! The gap closed by its neighbours extended and cut by each other: the pin's extended-surface
//! rebuild (`blend/feature_executive.rs`, `ext_surface_rebuild`, `trim_patches`,
//! `validate_patch`, `open_piece_limit`; PF1239 slices 1 and 2, PF1361, PF1245).
//!
//! **When.** One gap cycle over two, or five or more, neighbours (or four whose collapse meets
//! tangent), each along one run of the cycle on the one loop it has or on one inner loop (its
//! disc), every neighbour a plane, a cylinder, cone, sphere or torus that leaves part of its
//! turn open, or a NURBS surface (its edges any curves); neighbours on one surface share one parameterisation,
//! keep apart from one another and leave part of a cylinder's turn open together. This is
//! decided from the topology and the surfaces' kinds alone, before any geometry is built
//! ([`super::close`] takes it where no exact closure takes the cycle by shape: for two, where
//! no lens does); what then does not close is refused. Any other cycle is `None`, and the
//! caller keeps its cause.
//!
//! **The route**, as the pin's:
//! 1. **Rings.** Each neighbour's plane over the face's box grown by `ext` on every side (the
//!    pin's `extended_sides` by `extension_distance`: twice the largest side of the gap edges'
//!    box), less the face itself: a sheet whose hole is the face's own loop, its edges and
//!    pcurves copied as the body holds them, in the delete's own document. Its sides are read
//!    the face's way out. Neighbours on one surface share one ring over their boxes together,
//!    each face a hole of it (the pin merges their extended copies, `piecewise_merge`). A
//!    neighbour holding the gap on an inner loop gives that loop's disc instead: the face on
//!    its surface with that loop alone, reversed (the pin copies the face with the loop
//!    flipped to be its outer one), not grown.
//! 2. **Cut.** Each ring cut by every other ring ([`scx_boolean::split_faces`], each other ring a
//!    [`Tool::Sheet`]): the pin's `piecewise_merge` of the rings, ring by ring.
//! 3. **Keep.** A piece is kept when one of its edges lies on a gap edge (its middle on a gap
//!    edge's curve within that edge's interval, the pin's `on_loop_curve`). The pin's second
//!    test (the piece's inner point in a neighbour face, or the face's in it) holds by
//!    construction: the face is the ring's hole.
//! 4. **Open pieces.** No piece kept is [`NoClosure::NotEnclosed`]. A kept piece with an edge
//!    that is on no gap edge and is no other kept piece's (a lamina of the merged patch) runs on
//!    to the end of its extension: [`NoClosure::TangentNeighbours`] where one of its edges to
//!    another ring's kept piece is proved smooth all along, the two rings' oriented normals
//!    within the parallel angle ([`scx_bodyq::tangent_between`]; the pin's
//!    `tangent_all_along` within `ang_tol`), or where an open edge with nothing across is
//!    proved to lie on another ring's sheet (its surface and trim, [`curve_lies_on_face`], or
//!    its surface by the certified gap where the trim is undecided at the sheet's boundary)
//!    and proved smooth along it the same way (the two neighbours met tangent there in the
//!    body, and the cut split their shared edge at different points on each sheet); else
//!    [`NoClosure::NotEnclosed`]. An edge not proved smooth, or not proved on, is not the
//!    limit, as in the pin. A piece's own ring is never matched (its sides lie on its sheet
//!    by construction).
//! 5. **Apply.** Each neighbour's run of gap uses is replaced by its kept pieces' boundary off
//!    the gap, from the run's first vertex to its last: new edges, each shared by the two
//!    pieces it lies between, ending at the gap's vertices or at new ones. Where that boundary
//!    reaches another run on the same ring (one piece over both gaps), it crosses that run's
//!    gap uses backwards, which stay as edges, and the two neighbours become one face. The
//!    heal and the draft finish as for the other closures; the patch's reach is its kept
//!    pieces' boxes, each a zone of the gate with the deleted faces it meets (as a band's
//!    pieces), not their hull, and the pieces themselves, against which a plane the gate
//!    names is tested in its own frame (`flat_apart`).
//!
//! A cylinder's, cone's, sphere's or torus's ring grows by `ext` across each side, measured
//! at the side's middle: round the axis along the parallel there, at most a quarter of the
//! turn the face leaves open; along a cylinder's line, a cone's ruling (never past its apex),
//! a sphere's meridian (never past its pole) or a torus's tube (the pin's
//! `analytic_extended_sides`, [`grown`]). A NURBS
//! neighbour's ring is its surface extended by `ext` past every side of its domain, tangent
//! continuous, a closed direction or a pole left ([`scx_surface::extend_sides`], the pin's
//! `extended_sides` with `Continuity::Tangent`): the ring is that whole surface less the face,
//! the source's net and parameters kept inside so the face's pcurves stand, and a neighbour
//! whose new loop is built on it takes the extended surface. The region
//! check after the build (`bounds_region`) reads planes only; a cylinder's pieces are judged
//! by the body check.
//!
//! A cylinder, cone, sphere or torus face round the whole turn, its one loop crossing the
//! seam, has the turn closed already: its ring runs on along the generator only, a band
//! beyond the side of the face the gap is on ([`turned`]). A NURBS face round its whole turn
//! (in `u` or in `v`) among other neighbours likewise: its surface extended past its open
//! sides, the closed turn left ([`extend_sides`]), the band beyond the gap's side made on that
//! extended surface (PF1239; the pin's `extended_sides` then `manifold_xor`). Such a
//! neighbour is no lens's ([`super::lens`] passes it here). A procedural face (a revolution,
//! extrusion, blend or offset) the same way, by its own extension ([`extend_sides_over`]: the
//! pin's non-B-spline arms of `extended_in_turn`), round its whole turn or short of it; its
//! band or ring made on the extension's exact NURBS image, then given the extension itself.
//! A NURBS or procedural face met twice round the cycle (a keyway through a NURBS shaft's
//! whole length: the side on both its runs) is one ring, its loop one hole, as the pin extends
//! each face once; `close` sends such a cycle here on its shape, before any collapse
//! (`collapse` fuses a face with itself only on an analytic surface).
//! A sphere face round the whole turn
//! alone on a gap of one closed edge (a ball's flat) runs on to its pole ([`pole`]), from
//! `close`'s one-neighbour arm.
//!
//! **The feature's own patch** (PF2134 step 2): a cycle closed by [`crate::Rebuild::FromFeature`]
//! over several deleted faces takes the same rings, but of the deleted faces along it (the
//! pin's per-loop `FromOtherBrep`, `ext_surface_rebuild` over the feature's loop edges), and
//! each kept piece becomes a face of its own instead of a neighbour's growth
//! ([`feature_patch`]).
//!
//! A cone face round the whole turn alone on its gap runs on to its apex where it narrows
//! toward the gap ([`pole`]), and is refused as the pin's open piece where it widens
//! ([`lone_turn`]). The feature's own patch over one sphere or cone face round the whole
//! turn, the cycle one of its rims, runs on from the rim to the pole or apex the same way, a
//! cap face of its own ([`own_pole`]).
//!
//! A ring torus's face round the whole turn alone on its gap is refused as the pin's open
//! piece ([`lone_torus`]).
//! The feature's own patch over a ring torus's face round the whole turn, both its rims
//! closed so, is the rest of the tube, one face over both cycles ([`own_band`]).
//!
//! Not yet: a NURBS or procedural face round its whole turn alone
//! ([`lone_turn`]: refused as the pin's open piece, as is a whole-turn cylinder alone on its
//! gap); a whole-turn face with others on its surface; neighbours on one surface that touch; a
//! disc sharing its surface with another neighbour.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::{BodyqError, Lies, Tangency, curve_lies_on_face, tangent_between};
use scx_boolean::{BooleanError, BooleanRefusal, SplitRefusal, Tool, split_faces};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, EdgeId, EdgeShape, Entity, FaceId, LoopRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, CurveError};
use scx_make::Bound as Trim;
use scx_num::budget::Exhausted;
use scx_num::cert::Owed;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Aim, ContinueAs, GapError, Short, SideGrown, Surface, curve_surface_gap, extend_sides,
    extend_sides_over, pcurve_of, same_surface,
};

use super::{
    Bound, DeleteRefusal, DeleteUnsupported, Ins, NoClosure, Plan, Reach, bound_curves, bound_use,
    box_corners, nth, out_reversed, runs_of,
};
use crate::error::{LocalCause, LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// For each kept piece of one ring and each of its sides, the ring and piece across.
type Across = Vec<Vec<Option<(usize, usize)>>>;

/// One neighbour's ring: its sheet, the sheet's face and surface (the neighbour's own), and
/// whether the face's way out is against the surface's normal (the sheet's front).
struct Ring {
    sheet: Brep,
    face: FaceId,
    surface: Surface,
    flip: bool,
}

/// One step of a neighbour's new boundary: a kept piece's side, or another run on the same
/// ring crossed backwards.
enum Step {
    Side(Side),
    Run(usize),
}

/// One directed edge of a kept piece: its ends' points, its curve over its interval as the
/// split body holds it (from `ends[0]` to `ends[1]` of the edge), and whether the piece runs it
/// forward.
#[derive(Clone)]
struct Side {
    from: Point3,
    to: Point3,
    edge: EdgeId,
    curve: Curve,
    ivl: Extent1d,
    forward: bool,
}

/// The rings of a cycle's faces, cut by each other, and the pieces kept (module docs, steps 1
/// to 4), for the closure that then writes them: by the neighbours ([`close`]) or by the
/// deleted faces ([`feature_patch`]).
struct Trimmed {
    runs: Vec<super::Run>,
    rings: Vec<Ring>,
    /// The ring each run's face lies on.
    ring_of: Vec<usize>,
    /// Each ring, cut.
    cut: Vec<Brep>,
    /// Each ring's kept pieces, each by its sides, each side marked when it lies on the gap.
    kept: Vec<Vec<Vec<(Side, bool)>>>,
    /// Each ring's kept pieces' faces in `cut`, in `kept`'s order.
    piece_faces: Vec<Vec<FaceId>>,
    across: Vec<Across>,
    /// Each kept piece's box, in the frame the delete holds its boxes in.
    parts: Vec<Extent3d>,
}

/// Steps 1 to 4 of the module docs over cycle `c`, read along each bound's face (its `face`,
/// the ring's): `None` where the cycle is not one the rings take; refused as the pin's open
/// piece where a kept piece runs on.
/// The rings grow by `asked` where it is given (the pin's `set_base_ext_dist`), else by the
/// automatic distance ([`extension`]).
fn trimmed(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    asked: Option<f64>,
    cx: &mut Cx<'_>,
) -> Result<Option<Trimmed>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let Some(runs) = runs_of(c) else {
        return Ok(None);
    };
    // Decided on shape: one run per neighbour, on one loop, a plane or a cylinder
    // (`ring_box`). A run on an inner loop is that loop's disc (`discs`).
    let mut seen = BTreeSet::new();
    let mut holes = Vec::with_capacity(runs.len());
    let mut discs = Vec::with_capacity(runs.len());
    for r in &runs {
        let lp = nth(&r.bounds, 0)?.lp;
        if r.bounds.iter().any(|b| b.lp != lp) {
            return Ok(None);
        }
        // A face met twice round the cycle (a keyway through a shaft's whole length, the side
        // on both its runs): one extended surface, as the pin extends each face once. Its runs
        // on one loop, the face's outer, short of its whole turn.
        if !seen.insert(r.face) {
            let first = runs
                .iter()
                .find(|x| x.face == r.face)
                .and_then(|x| x.bounds.first());
            let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
            if lp != 0
                || first.is_none_or(|b| b.lp != lp)
                || seam_uses(face.record()).is_some()
                || !matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
            {
                return Ok(None);
            }
        }
        let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
        // A neighbour holding the gap on its outer loop may have holes of its own: the pin
        // extends its surface and takes the face away (`manifold_xor`), which leaves the
        // holes' discs as pieces that hold no gap edge, so `trim_patches` drops them. The
        // ring here is the grown face less its outer loop alone (`ring`), the same kept
        // pieces (PF1228). A face round its whole turn (`turned`) still takes one loop.
        // perf: single_face_cyl_on_box_w_fillet_6/7 now build their rings and cut them before
        // refusing TangentNeighbours as the pin: about 0.146 G instr:u more each than main's
        // up-front NeighbourCount (whole replay case 0.070 G -> 0.216 G).
        if lp == 0 && face.record().loops.len() != 1 && seam_uses(face.record()).is_some() {
            return Ok(None);
        }
        let Some(h) = ring_box(body, r.face)? else {
            return Ok(None);
        };
        holes.push(h);
        discs.push((lp != 0).then_some(lp));
    }
    // Neighbours on one surface share one ring (their extensions would overlap, which no cut
    // takes): the pin merges the extended copies (`piecewise_merge`), here one ring over the
    // union of their regions with each face's loop a hole of it (`groups`).
    let Some(groups) = groups(body, &runs, &holes)? else {
        return Ok(None);
    };
    // A disc is its face's alone.
    if groups
        .iter()
        .any(|g| g.len() > 1 && g.iter().any(|&i| discs.get(i).is_some_and(Option::is_some)))
    {
        return Ok(None);
    }
    // The gap edges (the pin's loop curves) and the extension distance: twice the largest
    // side of their box (`extension_distance` with no distance asked).
    let gap = bound_curves(body, c)?;
    let ext = match asked {
        Some(d) => d,
        None => extension(body, c)?,
    };
    let mut gap_edges = BTreeSet::new();
    for b in c {
        gap_edges.insert(bound_use(body, b)?.edge);
    }
    // 1. Rings, one per surface.
    let mut rings: Vec<Ring> = Vec::with_capacity(groups.len());
    // The ring each run's neighbour lies on.
    let mut ring_of = vec![0; runs.len()];
    for (k, g) in groups.iter().enumerate() {
        let mut uv: Option<Extent2d> = None;
        let mut fs = Vec::with_capacity(g.len());
        for &i in g {
            let h = *nth(&holes, i)?;
            uv = Some(uv.map_or(h, |u| u.union(h)));
            let f = nth(&runs, i)?.face;
            if !fs.contains(&f) {
                fs.push(f);
            }
            if let Some(slot) = ring_of.get_mut(i) {
                *slot = k;
            }
        }
        let uv = uv.ok_or(LocalDefect::NoBox)?;
        let disc = g.first().and_then(|&i| discs.get(i).copied().flatten());
        let Some(r) = ring(work, &fs, (uv, disc), (ext, &gap_edges), cx)? else {
            return Ok(None);
        };
        rings.push(r);
    }
    // 2. Each ring cut by the others.
    // perf: a NURBS ring tangent to a plane ring (box_with_large_fillet_2/4) spends about
    // 10 G instr:u in the general SSI before it refuses the pair Unresolved at the sheet's rim
    // (main refused at 0.6 G, before any ring); SD41, PF1514. Since PF1573 the round's ring,
    // which every other ring stops short in, stays whole and the last ring is cut too before
    // the open-piece test names TangentNeighbours as the pin: the whole replay case
    // 12.68 G -> 13.79 G instr:u (_2) and 12.42 G -> 13.77 G (_4).
    let mut cut: Vec<Brep> = Vec::with_capacity(rings.len());
    for (i, r) in rings.iter().enumerate() {
        let tools: Vec<Tool<'_>> = rings
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != i)
            .map(|(_, o)| Tool::Sheet {
                sheet: &o.sheet,
                facing: o.face,
            })
            .collect();
        // A ring every other ring's cut stops short in (each ends inside it, at a tool's rim
        // or hole) is not split: the pin's `piecewise_merge` leaves it whole, its kept piece
        // then judged by step 4 as any other. `split_faces` drops such cuts itself where
        // another splits the face; where none does it names the first, which here means the
        // same, the ring as it was (box_with_large_fillet_2/4: the round's ring runs 1.118
        // past the plane rings' rims, its surface's domain being wider than the face).
        match split_faces(&r.sheet, &[r.face], &tools, cx) {
            Ok(done) => cut.push(done.body),
            Err(BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::ToolStopsShort {
                ..
            }))) => cut.push(r.sheet.clone()),
            Err(e) => return Err(LocalError::Boolean(e)),
        }
    }
    // 3. The kept pieces of each ring, by their sides.
    let on_gap = |work: &mut Work<'_, '_>, s: &Side| -> Result<bool, LocalError> {
        let mid = s.curve.point(0.5 * (s.ivl.min() + s.ivl.max()));
        for (curve, ivl) in &gap {
            // On the edge's own stretch: a foot past its ends is off the gap.
            let ft = work.foot_within(curve, mid, Some(ivl))?;
            if matches!(ft, Inversion::Inside(_)) && ft.foot().distance <= tol {
                return Ok(true);
            }
        }
        Ok(false)
    };
    let mut kept: Vec<Vec<Vec<(Side, bool)>>> = Vec::with_capacity(cut.len());
    let mut any = false;
    // Each kept piece's box, in the frame the delete holds its boxes in.
    let zone = body.resolution().zone().mm();
    let mut parts: Vec<Extent3d> = Vec::new();
    let mut piece_faces: Vec<Vec<FaceId>> = Vec::with_capacity(cut.len());
    for b in &cut {
        let mut pieces = Vec::new();
        let mut faces_kept = Vec::new();
        let flip = nth(&rings, kept.len())?.flip;
        for f in b.faces() {
            let sides = sides(b, f.id(), flip)?;
            let mut marked = Vec::with_capacity(sides.len());
            let mut on = false;
            for s in sides {
                let g = on_gap(work, &s)?;
                on |= g;
                marked.push((s, g));
            }
            if on {
                parts.push(work.held.face(f, zone).ok_or(LocalDefect::NoBox)?);
                faces_kept.push(f.id());
                pieces.push(marked);
            }
        }
        any |= !pieces.is_empty();
        kept.push(pieces);
        piece_faces.push(faces_kept);
    }
    let refuse = |why: NoClosure| -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why,
        }
        .into()
    };
    if !any {
        return Err(refuse(NoClosure::NotEnclosed));
    }
    // 4. Each side off the gap is another kept piece's: of the same ring by its edge, of
    // another by its ends and middle.
    let same = |a: &Side, b: &Side| {
        let mid = |s: &Side| s.curve.point(0.5 * (s.ivl.min() + s.ivl.max()));
        a.from.distance(b.to) <= tol
            && a.to.distance(b.from) <= tol
            && mid(a).distance(mid(b)) <= tol
    };
    // For each ring, piece and side: the ring and piece across, if any.
    let mut across: Vec<Across> = Vec::with_capacity(kept.len());
    for (i, pieces) in kept.iter().enumerate() {
        let mut ring_across = Vec::with_capacity(pieces.len());
        for (k, piece) in pieces.iter().enumerate() {
            let mut piece_across = Vec::with_capacity(piece.len());
            for (s, g) in piece {
                let mut found = None;
                if !g {
                    'rings: for (j, others) in kept.iter().enumerate() {
                        for (l, other) in others.iter().enumerate() {
                            if (i, k) == (j, l) {
                                continue;
                            }
                            let hit = other
                                .iter()
                                .any(|(o, _)| if i == j { o.edge == s.edge } else { same(s, o) });
                            if hit {
                                found = Some((j, l));
                                break 'rings;
                            }
                        }
                    }
                }
                piece_across.push(found);
            }
            ring_across.push(piece_across);
        }
        across.push(ring_across);
    }
    // Every open piece is read before the patch is called not enclosed, as the pin's loop
    // over the patch's faces: a tangent edge on any open piece is the limit.
    let mut open_any = false;
    for (i, pieces) in kept.iter().enumerate() {
        for (k, piece) in pieces.iter().enumerate() {
            let sides_across = nth(nth(&across, i)?, k)?;
            let open = piece
                .iter()
                .zip(sides_across)
                .any(|((_, g), a)| !g && a.is_none());
            if !open {
                continue;
            }
            open_any = true;
            // The pin's `open_piece_limit`: an edge to another ring's piece proved smooth
            // all along is the limit; one not proved smooth is not.
            let ri = nth(&rings, i)?;
            for ((s, _), a) in piece.iter().zip(sides_across) {
                let Some((j, _)) = *a else { continue };
                if j == i {
                    continue;
                }
                if smooth_along(work, &s.curve, s.ivl, [ri, nth(&rings, j)?])? {
                    return Err(refuse(NoClosure::TangentNeighbours));
                }
            }
            // An open side may run along another ring's sheet where the two rings touch
            // tangentially, the two sheets split at different points along that contact
            // (fillet1019_4/7): the pin's stitch makes the contact a shared edge, which its
            // `tangent_all_along` then reads. So a side proved to lie on another ring's sheet
            // (on its surface and inside its trim, `curve_lies_on_face`) and proved smooth
            // there is the limit too; only between different rings (one ring's own sides meet
            // by their edge).
            for ((s, g), a) in piece.iter().zip(sides_across) {
                if *g || a.is_some() {
                    continue;
                }
                for (j, rj) in rings.iter().enumerate() {
                    if j == i {
                        continue;
                    }
                    // perf: the side's middle off the ring's surface rules it out at one
                    // foot, before the certified gap and trim cells of `lies_on`.
                    let mid = s.curve.point(0.5 * (s.ivl.min() + s.ivl.max()));
                    if work.foot(&rj.surface, mid)?.1 > tol {
                        continue;
                    }
                    // The smoothness first: it rules most sides out before the trim's cells.
                    if smooth_along(work, &s.curve, s.ivl, [ri, rj])? && lies_on(work, s, rj, tol)?
                    {
                        return Err(refuse(NoClosure::TangentNeighbours));
                    }
                }
            }
        }
    }
    if open_any {
        return Err(refuse(NoClosure::NotEnclosed));
    }
    Ok(Some(Trimmed {
        runs,
        rings,
        ring_of,
        cut,
        kept,
        piece_faces,
        across,
        parts,
    }))
}

/// [`trimmed`] at the automatic distance, and where that is refused and a neighbour of the cycle
/// is curved, again at a quarter, a sixteenth and a sixty-fourth of the body's size (the
/// diagonal of its tight box), the first that closes taken: the pin's own retry
/// (`solidcore_ops::trim::remove_extending_neighbours_retrying` with
/// `blend::feature_executive::shorter_ext_dists`, which SolidCraft's Delete Face runs where a
/// curved neighbour stops its planar healer, `heal_extending_curved`). A long loop round a
/// small corner (a round chain ending in a later round's corner patch, row PF4899) grows its
/// curved neighbours so far that they cross the others again and leave the patch open; a
/// distance near the corner's size closes it. A closure a shorter try builds owes
/// [`Owed::PinRetry`] (row RD100). A try refused or not supported is passed over as the pin
/// passes over its failures; a stop, an exhaustion or a defect is returned as it is, and where
/// no try closes, the first refusal stands. The pin's last tries, capping a neighbour that runs
/// a picked round on past its end (`remove_extending_neighbours_capping_round_ends`,
/// `round_end_caps`), are not ported (ledger: partial; row PF4908).
///
/// Only for a deletion that asks for it ([`super::Distances::Shorter`]: [`crate::delete_faces`],
/// the pin's Delete Face; a defeature takes the automatic distance alone, as the pin's), and only
/// where a neighbour of the cycle is curved: the pin's dispatch (`curved_neighbour`) sends a gap
/// of planes to its planar healer, which has no such retry.
///
/// perf: a cycle the automatic distance does not close and a neighbour is curved pays the
/// body's tight box and up to three more ring builds and cuts before its refusal.
fn trimmed_retrying(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    cx: &mut Cx<'_>,
) -> Result<Option<Trimmed>, LocalError> {
    let first = match trimmed(work, faces, c, None, cx) {
        Err(e) if passed_over(&e) => e,
        done => return done,
    };
    if work.distances == super::Distances::Automatic {
        return Err(first);
    }
    let curved = c.iter().any(|b| {
        work.body
            .face(b.face)
            .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)))
    });
    if !curved {
        return Err(first);
    }
    let size = match scx_bodyq::tight_body_box(work.body, cx) {
        Ok(b) => b.min().distance(b.max()),
        Err(e) if e.kind() == ErrorKind::Cancelled => return Err(LocalError::Stopped),
        Err(_) => return Err(first),
    };
    // the pin's `shorter_ext_dists`: its floor of 1e-9 on the size, longest first
    let size = size.max(1e-9);
    for d in [size / 4.0, size / 16.0, size / 64.0] {
        match trimmed(work, faces, c, Some(d), cx) {
            Err(e) if passed_over(&e) => {}
            Ok(Some(t)) => {
                // the pin's shorter extension distance closed the loop (RD100)
                work.owed.push(Owed::PinRetry);
                return Ok(Some(t));
            }
            Ok(None) => return Err(first),
            Err(e) => return Err(e),
        }
    }
    Err(first)
}

/// Whether a try of the extended closure that ended in `e` is passed over for the next
/// distance: a refusal or an unsupported case, as the pin passes over its failures; a stop, an
/// exhaustion or a defect is not.
fn passed_over(e: &LocalError) -> bool {
    matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
}

/// Plans the closure of cycle `c` by its neighbours extended (module docs); the patch's reach,
/// its kept pieces' boxes one by one (the gate's zones, each piece with the deleted faces it
/// meets), or `None` where the cycle is not one this closure takes.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let Some(Trimmed {
        runs,
        rings,
        ring_of,
        cut,
        kept,
        piece_faces,
        across,
        parts,
    }) = trimmed_retrying(work, faces, c, cx)?
    else {
        return Ok(None);
    };
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // 5. Each neighbour's run replaced by its pieces' boundary off the gap.
    let mut ends: Vec<(VertexId, Point3)> = Vec::new();
    for b in c {
        for v in [b.from, b.to] {
            if !ends.iter().any(|(w, _)| *w == v) {
                ends.push((v, point(v)?));
            }
        }
    }
    let placeholder = nth(c, 0)?.from;
    let base = plan.edges.len();
    let mut made: Vec<(Point3, Point3, Point3)> = Vec::new();
    let mut fresh: Vec<(Point3, Vec<(usize, usize)>)> = Vec::new();
    // The boundary of each ring's kept pieces together, less the gap: shared out between the
    // runs on the ring, each taking the stretch from its first vertex to its last.
    let mut open_of: Vec<Vec<Side>> = Vec::with_capacity(kept.len());
    for (i, pieces) in kept.iter().enumerate() {
        let mut open: Vec<Side> = Vec::new();
        for (k, piece) in pieces.iter().enumerate() {
            let sides_across = nth(nth(&across, i)?, k)?;
            for ((s, g), a) in piece.iter().zip(sides_across) {
                if *g || a.is_some_and(|a| a.0 == i) {
                    continue;
                }
                open.push(s.clone());
            }
        }
        open_of.push(open);
    }
    // A run walked, or taken into another's walk (its face fused with that run's).
    let mut done = vec![false; runs.len()];
    for (i, r) in runs.iter().enumerate() {
        if *nth(&done, i)? {
            continue;
        }
        let ri = *nth(&ring_of, i)?;
        let open = open_of.get_mut(ri).ok_or(LocalDefect::Boundary)?;
        let first = nth(&r.bounds, 0)?;
        let last = r.bounds.last().ok_or(LocalDefect::Boundary)?;
        let (a, b) = (point(first.from)?, point(last.to)?);
        let mut chain: Vec<Step> = Vec::with_capacity(open.len());
        let mut at = a;
        loop {
            if let Some(k) = open.iter().position(|s| s.from.distance(at) <= tol) {
                let s = open.swap_remove(k);
                at = s.to;
                chain.push(Step::Side(s));
            } else {
                // Another run on this ring, whose kept piece is this one's: the walk crosses
                // its gap uses backwards (the piece runs them against the neighbour), and the
                // two neighbours, one surface, become one face.
                let mut next = None;
                for (j, o) in runs.iter().enumerate() {
                    if j == i || *nth(&done, j)? || *nth(&ring_of, j)? != ri {
                        continue;
                    }
                    let end = o.bounds.last().ok_or(LocalDefect::Boundary)?;
                    if point(end.to)?.distance(at) <= tol {
                        next = Some(j);
                        break;
                    }
                }
                let Some(j) = next else { break };
                if let Some(d) = done.get_mut(j) {
                    *d = true;
                }
                at = point(nth(&nth(&runs, j)?.bounds, 0)?.from)?;
                chain.push(Step::Run(j));
            }
            if at.distance(b) <= tol {
                break;
            }
        }
        if let Some(d) = done.get_mut(i) {
            *d = true;
        }
        if at.distance(b) > tol || chain.is_empty() {
            return Err(DeleteUnsupported::Interacting { face: r.face }.into());
        }
        let mut ins = Vec::with_capacity(chain.len());
        for step in chain {
            let s = match step {
                Step::Side(s) => s,
                Step::Run(j) => {
                    let o = nth(&runs, j)?;
                    for x in o.bounds.iter().rev() {
                        let u = bound_use(body, x)?;
                        ins.push((Ins::Old(u.edge), u.sense.reversed()));
                        plan.kept.insert(u.edge);
                    }
                    plan.fuse.push((r.face, o.face));
                    continue;
                }
            };
            let (p0, p1) = if s.forward {
                (s.from, s.to)
            } else {
                (s.to, s.from)
            };
            let mid = s.curve.point(0.5 * (s.ivl.min() + s.ivl.max()));
            let known = made.iter().position(|&(q0, q1, qm)| {
                qm.distance(mid) <= tol
                    && ((q0.distance(p0) <= tol && q1.distance(p1) <= tol)
                        || (q0.distance(p1) <= tol && q1.distance(p0) <= tol))
            });
            let (idx, sense) = if let Some(idx) = known {
                let (q0, ..) = *nth(&made, idx)?;
                let fwd = q0.distance(s.from) <= tol;
                (idx, if fwd { Sense::Forward } else { Sense::Reversed })
            } else {
                let idx = made.len();
                let mut vs = [placeholder; 2];
                for (slot, p) in [p0, p1].into_iter().enumerate() {
                    if let Some((v, _)) = ends.iter().find(|(_, q)| q.distance(p) <= tol) {
                        if let Some(x) = vs.get_mut(slot) {
                            *x = *v;
                        }
                    } else if let Some(f) = fresh.iter_mut().find(|f| f.0.distance(p) <= tol) {
                        f.1.push((base + idx, slot));
                    } else {
                        fresh.push((p, vec![(base + idx, slot)]));
                    }
                }
                made.push((p0, p1, mid));
                plan.edges.push((s.curve.clone(), s.ivl, vs));
                let fwd = s.forward;
                (idx, if fwd { Sense::Forward } else { Sense::Reversed })
            };
            ins.push((Ins::New(base + idx), sense));
        }
        plan.touched.insert(r.face);
        // The built region is checked for a plane (`bounds_region` reads planes only).
        match &nth(&rings, ri)?.surface {
            Surface::Plane(_) => {
                plan.apart.insert(r.face, None);
            }
            // The new loop runs on the extension: the face takes the extended surface.
            s @ (Surface::Nurbs(_) | Surface::Procedural(_)) => {
                plan.wide.insert(r.face, s.clone());
            }
            _ => {}
        }
        let ed = plan.edits.entry((r.face, first.lp)).or_default();
        ed.out.extend(r.bounds.iter().map(|b| b.pos));
        ed.new.entry(first.pos).or_default().extend(ins);
    }
    // Every ring's boundary off the gap is some run's.
    for (i, open) in open_of.iter().enumerate() {
        if !open.is_empty() {
            let r = runs
                .iter()
                .zip(&ring_of)
                .find(|(_, k)| **k == i)
                .map(|(r, _)| r.face)
                .ok_or(LocalDefect::Boundary)?;
            return Err(DeleteUnsupported::Interacting { face: r }.into());
        }
    }
    plan.fresh.extend(fresh);
    Ok(Some(Reach {
        parts,
        split: true,
        fine: false,
        core: None,
        pieces: cut.into_iter().zip(piece_faces).collect(),
        band: None,
    }))
}

/// Plans the closure of cycle `c` by the feature's own patch over the deleted faces along it:
/// the pin's per-loop `FromOtherBrep` patch where the loop runs over several feature faces
/// (`build_patch` to `ext_surface_rebuild`, its extended branch, then `trim_patches`; PF2134
/// step 2). The rings are the deleted faces' along the cycle (`along`, the cycle read along
/// them), each extended less itself, or the disc of the inner loop it holds the gap on, cut by
/// each other and kept by the gap (module docs, steps 1 to 4: [`trimmed`]). Each kept piece is
/// then a face of its own (a [`super::CapOn::Piece`] cap), not a neighbour's growth: the pin
/// stitches the patch's faces into the base. A piece's gap sides are the gap's edges, which
/// stay; its sides across another piece are new edges, each shared by the two. Its sides are
/// its deleted face's, swapped (the material left lies across the surface from the feature's,
/// as [`super::own_capped`]). What it adds is its kept pieces' boxes together; `None` where the
/// cycle is not one the rings take.
///
/// # Errors
///
/// As [`trimmed`]; [`DeleteUnsupported::LoopRebuild`] (naming `edge`) where a gap edge is cut
/// short on a piece (its sides on the gap are not whole gap edges).
pub(super) fn feature_patch(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    along: &[Bound],
    edge: EdgeId,
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let Some(t) = trimmed(work, faces, along, None, cx)? else {
        return Ok(None);
    };
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // The gap's edges, each with its ends' points and middle.
    let mut gap: Vec<(EdgeId, Point3, Point3, Point3)> = Vec::with_capacity(along.len());
    let mut ends: Vec<(VertexId, Point3)> = Vec::new();
    for b in along {
        let e = bound_use(body, b)?.edge;
        let g = body.edge(e).ok_or_else(|| absent(e.into()))?.geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return Ok(None);
        };
        let [v0, v1] = g.ends;
        let mid = curve.point(0.5 * (interval.min() + interval.max()));
        gap.push((e, point(v0)?, point(v1)?, mid));
        for v in [v0, v1] {
            if !ends.iter().any(|(w, _)| *w == v) {
                ends.push((v, point(v)?));
            }
        }
    }
    let curves = bound_curves(body, along)?;
    let placeholder = nth(along, 0)?.from;
    let base = plan.edges.len();
    // New edges made so far: their ends' points (from the curve's start) and middle.
    let mut made: Vec<(Point3, Point3, Point3)> = Vec::new();
    let mut fresh: Vec<(Point3, Vec<(usize, usize)>)> = Vec::new();
    let mut caps = Vec::new();
    for (i, pfs) in t.piece_faces.iter().enumerate() {
        let sheet = nth(&t.cut, i)?;
        // The deleted face the ring is of: its sides, swapped.
        let of = t
            .runs
            .iter()
            .zip(&t.ring_of)
            .find(|(_, k)| **k == i)
            .map(|(r, _)| r.face)
            .ok_or(LocalDefect::Boundary)?;
        let rec = body.face(of).ok_or_else(|| absent(of.into()))?.record();
        let sides = [rec.sides[1], rec.sides[0]];
        for &pf in pfs {
            let piece = sheet.face(pf).ok_or_else(|| absent(pf.into()))?;
            let mut loops = Vec::with_capacity(piece.record().loops.len());
            let mut old = Vec::new();
            for l in &piece.record().loops {
                let mut lp = Vec::with_capacity(l.uses.len());
                for u in &l.uses {
                    let g = sheet
                        .edge(u.edge)
                        .ok_or_else(|| absent(u.edge.into()))?
                        .geometry();
                    let EdgeShape::Curve { curve, interval } = &g.shape else {
                        return Err(LocalDefect::Boundary.into());
                    };
                    let p = |v: VertexId| -> Result<Point3, LocalError> {
                        Ok(sheet.vertex(v).ok_or_else(|| absent(v.into()))?.point())
                    };
                    let (p0, p1) = (p(g.ends[0])?, p(g.ends[1])?);
                    let mid = curve.point(0.5 * (interval.min() + interval.max()));
                    let near = |a: Point3, b: Point3| a.distance(b) <= tol;
                    // A gap edge, whole: the piece uses it as it runs from its start.
                    if let Some(&(e, q0, q1, _)) = gap.iter().find(|(_, q0, q1, qm)| {
                        near(*qm, mid)
                            && ((near(*q0, p0) && near(*q1, p1))
                                || (near(*q0, p1) && near(*q1, p0)))
                    }) {
                        let fwd = near(q0, p0) && near(q1, p1);
                        let sense = if fwd { u.sense } else { u.sense.reversed() };
                        lp.push((Ins::Old(e), sense));
                        old.push((e, sense));
                        continue;
                    }
                    // A side on the gap that is no whole gap edge: the cut split it.
                    for (c, ivl) in &curves {
                        let ft = work.foot_within(c, mid, Some(ivl))?;
                        if matches!(ft, Inversion::Inside(_)) && ft.foot().distance <= tol {
                            return Err(DeleteUnsupported::LoopRebuild { edge }.into());
                        }
                    }
                    let known = made.iter().position(|&(q0, q1, qm)| {
                        near(qm, mid)
                            && ((near(q0, p0) && near(q1, p1)) || (near(q0, p1) && near(q1, p0)))
                    });
                    let (idx, fwd) = if let Some(idx) = known {
                        let (q0, ..) = *nth(&made, idx)?;
                        (idx, near(q0, p0))
                    } else {
                        let idx = made.len();
                        let mut vs = [placeholder; 2];
                        for (slot, q) in [p0, p1].into_iter().enumerate() {
                            if let Some((v, _)) = ends.iter().find(|(_, w)| near(*w, q)) {
                                if let Some(x) = vs.get_mut(slot) {
                                    *x = *v;
                                }
                            } else if let Some(f) = fresh.iter_mut().find(|f| near(f.0, q)) {
                                f.1.push((base + idx, slot));
                            } else {
                                fresh.push((q, vec![(base + idx, slot)]));
                            }
                        }
                        made.push((p0, p1, mid));
                        plan.edges.push((curve.clone(), *interval, vs));
                        (idx, true)
                    };
                    let sense = if fwd { u.sense } else { u.sense.reversed() };
                    lp.push((Ins::New(base + idx), sense));
                }
                loops.push(lp);
            }
            caps.push(super::Cap {
                on: super::CapOn::Piece(piece.surface().clone(), loops),
                sides,
                uses: old,
                of,
            });
        }
    }
    plan.fresh.extend(fresh);
    plan.caps.extend(caps);
    let mut parts = t.parts.into_iter();
    let first = parts.next().ok_or(LocalDefect::NoBox)?;
    Ok(Some(parts.fold(first, Extent3d::union)))
}

/// Whether rings `r` meet smooth all along `curve` over `ivl`, their oriented normals within
/// the parallel angle ([`tangent_between`], the pin's `tangent_all_along` within `ang_tol`).
/// Not proved (refuted, undecided, or a surface with no closed-form normal) is `false`.
fn smooth_along(
    work: &mut Work<'_, '_>,
    curve: &Curve,
    ivl: Extent1d,
    r: [&Ring; 2],
) -> Result<bool, LocalError> {
    // A NURBS ring is read through the curve's exact image on its surface (the pin's
    // `tangent_all_along` reads the merged patch edge's pcurve there); with no exact image
    // (`pcurve_of`'s typed refusal) the ring is not read and the side is not proved smooth.
    let pcurve = |r: &Ring| match r.surface {
        Surface::Nurbs(_) => pcurve_of(curve, &r.surface, ivl, work.body.resolution()).ok(),
        _ => None,
    };
    let [pa, pb] = r.map(pcurve);
    let t = tangent_between(
        curve,
        ivl,
        r.map(|r| (&r.surface, r.face, r.flip)),
        [pa.as_ref(), pb.as_ref()],
        PARALLEL_ANGLE_RAD,
        work.budget,
        work.stop,
    );
    match t {
        Ok(Tangency::Tangent { .. }) => Ok(true),
        Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(BodyqError::Exhausted { limit }) => {
            Err(CurveError::Exhausted(Exhausted { limit }).into())
        }
        _ => Ok(false),
    }
}

/// Whether side `s` is proved to lie on ring `r`'s sheet within `tol`: on its surface and
/// inside its trim ([`curve_lies_on_face`]), or, where the trim is left undecided (a side
/// ending on the sheet's boundary, as at the corner the two neighbours shared), on its
/// surface by the certified gap ([`curve_surface_gap`]) and not proved outside the trim.
/// Refuted or not proved is `false`.
fn lies_on(work: &mut Work<'_, '_>, s: &Side, r: &Ring, tol: f64) -> Result<bool, LocalError> {
    match curve_lies_on_face(
        &r.sheet,
        r.face,
        &s.curve,
        s.ivl,
        Length::from_mm(tol),
        work.budget,
        work.stop,
    ) {
        Ok(Lies::Yes) => Ok(true),
        Ok(Lies::Undecided) => {
            match curve_surface_gap(
                &s.curve,
                &s.ivl,
                &r.surface,
                Aim::Against(tol),
                work.budget,
                work.stop,
            ) {
                Ok(gap) => Ok(gap.exceeds(tol) == Some(false)),
                Err(GapError::Undecided {
                    why: Short::Exhausted(x),
                    ..
                }) => Err(CurveError::Exhausted(x).into()),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => Err(LocalError::Stopped),
                Err(_) => Ok(false),
            }
        }
        Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(BodyqError::Exhausted { limit }) => {
            Err(CurveError::Exhausted(Exhausted { limit }).into())
        }
        _ => Ok(false),
    }
}

/// Face `f`'s region in its surface's uv, where the face is one whose ring this closure
/// builds (step 1): on a plane, on a cylinder, cone, sphere or torus short of the whole turn,
/// round the whole turn of a cylinder, cone, sphere, torus or NURBS surface with its one loop
/// crossing the seam ([`turned`]), each of its edges a curve, or on a NURBS or procedural
/// surface. `None` for other kinds, a collapsed edge, or a region whose extent is not found.
fn ring_box(body: &Brep, f: FaceId) -> Result<Option<Extent2d>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    // A face round its surface's whole turn, its loop crossing the seam (`turned`).
    let round = seam_uses(face.record()).is_some();
    let turn = match face.surface() {
        // A NURBS face is extended past every side of its domain (`ring`), a closed
        // direction left.
        // A procedural face likewise, by its own extension ([`extend_sides_over`]).
        Surface::Plane(_) | Surface::Nurbs(_) | Surface::Procedural(_) => false,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => !round,
        _ => return Ok(None),
    };
    for u in face.uses() {
        let e = u.record().edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        if !matches!(edge.shape(), EdgeShape::Curve { .. }) {
            return Ok(None);
        }
    }
    let uv = face.record().uv_extent();
    // A face round the whole turn with no seam in its loop (a band between two rims): its
    // ring runs on along the generator only (the pin leaves a closed direction as it is);
    // not yet here.
    if let (true, Some(uv)) = (turn, uv)
        && arc_left(face.surface(), uv) <= body.resolution().xsect().mm()
    {
        return Ok(None);
    }
    Ok(uv)
}

/// Whether region `uv` of a cylinder, cone, sphere or torus leaves less than `gap` of a turn
/// open about its axis ([`arc_left`]), or a torus's region goes round its tube's whole turn
/// less `gap` ([`tube_left`]). Never for a plane.
pub(crate) fn whole_turn(surface: &Surface, uv: Extent2d, gap: f64) -> bool {
    arc_left(surface, uv) <= gap || tube_left(surface, uv) <= gap
}

/// The arc (a length) of a torus's tube that region `uv` leaves open: the angle of the tube's
/// turn left, read through the torus's own uv, times its minor radius. Infinite for other
/// kinds.
pub(crate) fn tube_left(surface: &Surface, uv: Extent2d) -> f64 {
    match surface {
        Surface::Torus(t) => {
            let lo = t.to_step(Point2::new(uv.x_min(), uv.y_min())).y;
            let hi = t.to_step(Point2::new(uv.x_max(), uv.y_max())).y;
            (core::f64::consts::TAU - (hi - lo)) * t.minor().mm()
        }
        _ => f64::INFINITY,
    }
}

/// The arc (a length) of the turn about its axis that region `uv` of a cylinder, cone,
/// sphere or torus leaves open, at the region's widest parallel: the angle left, read through
/// the kind's own uv, times the largest radius over the region. Infinite for other kinds.
pub(crate) fn arc_left(surface: &Surface, uv: Extent2d) -> f64 {
    let (lo, hi) = (
        Point2::new(uv.x_min(), uv.y_min()),
        Point2::new(uv.x_max(), uv.y_max()),
    );
    let (a, b, rho) = match surface {
        Surface::Cylinder(c) => (c.to_step(lo).x, c.to_step(hi).x, c.radius().mm()),
        Surface::Cone(c) => {
            let at = |v: f64| (c.radius().mm() + c.slope() * v).abs();
            let rho = at(uv.y_min()).max(at(uv.y_max()));
            (c.to_step(lo).x, c.to_step(hi).x, rho)
        }
        Surface::Sphere(s) => (s.to_step(lo).x, s.to_step(hi).x, s.radius().mm()),
        Surface::Torus(t) => (
            t.to_step(lo).x,
            t.to_step(hi).x,
            t.major().mm().abs() + t.minor().mm(),
        ),
        _ => return f64::INFINITY,
    };
    (core::f64::consts::TAU - (b - a)) * rho
}

/// The runs grouped by the surface their neighbours lie on, each group in run order, the
/// groups in the order of their first runs; `None` where two neighbours on one surface are
/// not ones a shared ring takes: their surfaces not one parameterisation (the copied pcurves
/// must stand on the ring's surface as they are), their faces touching (a hole each needs
/// them apart), or their regions together round a cylinder's whole turn.
fn groups(
    body: &Brep,
    runs: &[super::Run],
    holes: &[Extent2d],
) -> Result<Option<Vec<Vec<usize>>>, LocalError> {
    let zone = body.resolution().zone().mm();
    let mut out: Vec<Vec<usize>> = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
        let fb = face.bounding_box().ok_or(LocalDefect::NoBox)?;
        let mut home = None;
        for (k, g) in out.iter().enumerate() {
            let first = nth(runs, *nth(g, 0)?)?.face;
            // The same face met again round the cycle: its own group.
            if g.iter()
                .any(|&j| runs.get(j).is_some_and(|x| x.face == r.face))
            {
                home = Some(k);
                break;
            }
            let other = body.face(first).ok_or_else(|| absent(first.into()))?;
            let ob = other.bounding_box().ok_or(LocalDefect::NoBox)?;
            let over = Extent3d::hull(box_corners(&fb).into_iter().chain(box_corners(&ob)))
                .ok_or(LocalDefect::NoBox)?;
            if same_surface(face.surface(), other.surface(), &over, body.resolution()) {
                if !same_uv(face.surface(), other.surface(), &over, zone) {
                    return Ok(None);
                }
                home = Some(k);
                break;
            }
        }
        match home.and_then(|k| out.get_mut(k)) {
            Some(g) => g.push(i),
            None => out.push(vec![i]),
        }
    }
    for g in out.iter().filter(|g| g.len() > 1) {
        // Apart: no vertex of one face's loop is another's.
        let mut seen = BTreeSet::new();
        let mut turn: Option<(f64, Extent2d)> = None;
        let mut met = BTreeSet::new();
        for &i in g {
            let f = nth(runs, i)?.face;
            // A face met twice round the cycle is one hole.
            if !met.insert(f) {
                continue;
            }
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            let mut own = BTreeSet::new();
            for u in face.uses() {
                let e = u.record().edge;
                let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
                own.extend(edge.geometry().ends);
            }
            if own.iter().any(|v| seen.contains(v)) {
                return Ok(None);
            }
            seen.extend(own);
            if let Surface::Cylinder(c) = face.surface() {
                let h = *nth(holes, i)?;
                let t = core::f64::consts::TAU * c.radius().mm();
                turn = Some(turn.map_or((t, h), |(t, u)| (t, u.union(h))));
            }
        }
        if let Some((t, u)) = turn
            && u.x_length() >= t - body.resolution().xsect().mm()
        {
            return Ok(None);
        }
    }
    Ok(Some(out))
}

/// Whether two surfaces [`same_surface`] holds for share one parameterisation over `over`:
/// planes or cylinders (of one sense) whose frames agree, origin within `zone` and each axis
/// drifting no more than `zone` across `over`.
fn same_uv(a: &Surface, b: &Surface, over: &Extent3d, zone: f64) -> bool {
    let (f, g) = match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => (p.frame(), q.frame()),
        (Surface::Cylinder(p), Surface::Cylinder(q)) if p.sense() == q.sense() => {
            (p.frame(), q.frame())
        }
        _ => return false,
    };
    let reach = over.max_distance_to_point(f.origin());
    let along = |u: Vec3, v: Vec3| u.dot(v) > 0.0 && u.cross(v).length() * reach <= zone;
    f.origin().distance(g.origin()) <= zone && along(*f.x(), *g.x()) && along(*f.z(), *g.z())
}

/// The ring of faces `fs`, all on one surface (module docs, step 1): the surface over `uv`,
/// the box of their regions together, grown by `ext` across every side, less the faces, as a
/// sheet of one face in the delete's document; `None` where the faces' ways out differ. The
/// grown box is made a face ([`scx_make::face`]) and each face's own loop, its edges,
/// vertices and pcurves as the body holds them (their recorded accuracy too), a hole of it:
/// the pin copies the face and takes it out of the extended face (`manifold_xor`), and merges
/// the copies on one surface (`piecewise_merge`). The surface is the first face's own and the
/// others share its parameterisation ([`same_uv`]), so the pcurves stand as they are, and an
/// edge the body holds only to its recorded accuracy (a loose arc, a fitted curve) is the
/// hole's as it is. With `disc`, the one face's inner loop of that index holding the gap: the
/// pin copies the face with that loop alone, flipped to be its outer loop (`ext_surface_rebuild`
/// where the face shares no outer edge with the gap), so here the face's only loop is that
/// loop reversed, the grown box's own boundary taken out.
fn ring(
    work: &mut Work<'_, '_>,
    fs: &[FaceId],
    (uv, disc): (Extent2d, Option<usize>),
    (ext, gap): (f64, &BTreeSet<EdgeId>),
    cx: &mut Cx<'_>,
) -> Result<Option<Ring>, LocalError> {
    let body = work.body;
    let f = *nth(fs, 0)?;
    let flip = out_reversed(body, f)?;
    if let Some(seam) = seam_uses(body.face(f).ok_or_else(|| absent(f.into()))?.record()) {
        return match (fs, disc) {
            ([_], None) => turned(work, (f, flip), seam, (uv, ext, gap), cx),
            _ => Ok(None),
        };
    }
    for &g in fs {
        if out_reversed(body, g)? != flip {
            return Ok(None);
        }
    }
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let mut surface = face.surface().clone();
    // A NURBS face's surface extended past every side of its domain by `ext`, tangent
    // continuous, its own net and parameters kept inside (the pin's `extended_sides` with
    // `Continuity::Tangent`, [`scx_surface::extend_sides`]): the ring is the whole extended
    // surface, as the pin makes its face from the extended surface. A disc is not grown.
    // A face round a closed direction with no seam edge then has the extended surface's seam
    // moved into the gap ([`seam_in_gap`]); the extension runs along the open direction only,
    // so the closed one's parameters are the source's.
    let mut whole: Option<Extent2d> = None;
    if disc.is_none() && matches!(surface, Surface::Nurbs(_)) {
        let grown = extend_sides(&surface, ContinueAs::Tangent, ext)?;
        for o in grown.owed {
            cx.scratch.owe(o, Some(Entity::Face(f)));
        }
        surface = grown.surface;
        whole = Some(grown.to);
        if let Surface::Nurbs(n) = &surface
            && let Some(moved) = seam_in_gap(n, uv)?
        {
            whole = Some(moved.domain());
            surface = Surface::Nurbs(Arc::new(moved));
        }
    }
    // A procedural face's surface by its own extension over the faces' box (a revolution's
    // generator continued, a blend's spine and sections, an extrusion's profile, an offset's
    // base: the pin's non-B-spline arms of `extended_in_turn`, [`extend_sides_over`]), on its
    // own parameters, so the pcurves stand.
    if disc.is_none() && matches!(surface, Surface::Procedural(_)) {
        let grown =
            extend_sides_over(&surface, uv, ContinueAs::Tangent, ext, work.budget, cx.stop)?;
        for o in grown.owed {
            cx.scratch.owe(o, Some(Entity::Face(f)));
        }
        surface = grown.surface;
        whole = Some(grown.to);
    }
    // An analytic surface grows by `ext` across each side, capped as the pin's
    // `analytic_extended_sides` (`grown`): round its axis no more than a quarter of the turn
    // the face leaves open, never past an apex or a pole. It grows from where its faces were
    // made on it as well as from their regions (PF4971): the pin grows the surface's own
    // domain, the face it was created for (a block's side before its edges were rounded),
    // `extended_sides` over every side in `ext_surface_rebuild`; scx keeps that box on the
    // face ([`scx_brep::FaceRecord::made_box`]). A disc is its loop alone, as before.
    let from = if disc.is_none() {
        let mut from = uv;
        for &g in fs {
            let face = body.face(g).ok_or_else(|| absent(g.into()))?;
            if let Some(m) = face.record().made_box() {
                from = from.union(m);
            }
        }
        // Never round a whole turn: a face made round it and since cut grows from its region.
        if whole_turn(&surface, from, body.resolution().xsect().mm()) {
            uv
        } else {
            from
        }
    } else {
        uv
    };
    let grown = match whole {
        Some(to) => to,
        None => match grown(&surface, from, ext, false) {
            Some(g) => g,
            None => return Ok(None),
        },
    };
    let made = boxed_face(&surface, grown, cx)?;
    // Each face's loop, copied in reverse: a hole of the grown face.
    let mut draft = made.body.edit();
    // The box's loop on the faces' own period (PF2370): the face maker writes a box that
    // runs past the seam on the period it chooses, so a face with a side on the seam (a
    // cylinder's `u = 0`) has its grown box a period away from its loop, and every uv test
    // on the ring then reads the hole as material.
    on_period(&mut draft, &made, &surface, grown)?;
    if matches!(surface, Surface::Procedural(_)) {
        draft
            .edit_face(made.faces, |r| r.surface = surface.clone())
            .ok_or(LocalDefect::Boundary)?;
    }
    // A disc's face drops the box's boundary: its edges and vertices go.
    let boxed: Vec<EdgeId> = if disc.is_some() {
        let f = made.body.face(made.faces).ok_or(LocalDefect::Boundary)?;
        f.uses().map(|u| u.record().edge).collect()
    } else {
        Vec::new()
    };
    if disc.is_some() {
        draft
            .edit_face(made.faces, |r| r.loops.clear())
            .ok_or(LocalDefect::Boundary)?;
        for &e in &boxed {
            if let Some((g, _)) = draft.remove_edge(e) {
                for v in g.ends {
                    draft.remove_vertex(v);
                }
            }
        }
    }
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for &g in fs {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        let lp = face
            .record()
            .loops
            .get(disc.unwrap_or(0))
            .ok_or(LocalDefect::Boundary)?;
        let uses = copied_reversed(body, &mut draft, &lp.uses, (&mut vertices, &mut edges))?;
        draft
            .edit_face(made.faces, |r| r.loops.push(LoopRecord::new(uses)))
            .ok_or(LocalDefect::Boundary)?;
    }
    let (sheet, _) = draft
        .finish(cx.doc)
        .map_err(|un| LocalDefect::Finish(un.cause))?;
    Ok(Some(Ring {
        sheet,
        face: made.faces,
        surface,
        flip,
    }))
}

/// The NURBS surface `n` with its seam moved off the faces whose regions together are `uv`
/// (PF1239): where `n` is closed in a direction and `uv` runs past an end of its domain there
/// (a face round the turn with no seam edge, its loop crossing the surface's seam inside the
/// face, its pcurves on the periodic cover), the seam goes to the middle of what the faces
/// leave open of the turn, `[hi - L, lo]` for the faces over `[lo, hi]` and period `L`
/// ([`NurbsSurface::seam_moved`]: the same point set, the parameters unchanged on the faces'
/// side). The ring is the box of the new domain less the faces, so its own seam edge then lies
/// in the gap, as where the surface's seam lay there already, and the faces' pcurves stand
/// on it as they are. The pin's `ext_surface_rebuild` copies the face onto its extended
/// surface and takes it out of it; where its seam lies is the parameterisation, not the
/// shape. `None` where no seam is crossed, the faces leave no turn open, or the new seam
/// would need the faces' pcurves moved by a period (`hi - L` and `lo` both below the
/// domain's start: the seam is left).
///
/// # Errors
///
/// Those of [`NurbsSurface::seam_moved`] (a crease at the seam).
fn seam_in_gap(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    uv: Extent2d,
) -> Result<Option<scx_nurbs_surface::NurbsSurface<3>>, LocalError> {
    use scx_nurbs_surface::ParamAxis;
    let d = n.domain();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let Some(period) = n.period(axis) else {
            continue;
        };
        let ((a, b), (lo, hi)) = match axis {
            ParamAxis::U => ((d.x_min(), d.x_max()), (uv.x_min(), uv.x_max())),
            ParamAxis::V => ((d.y_min(), d.y_max()), (uv.y_min(), uv.y_max())),
        };
        if a <= lo && hi <= b {
            continue;
        }
        let t = 0.5 * ((hi - period) + lo);
        if !(hi - lo < period && a < t && t < b) {
            return Ok(None);
        }
        return Ok(Some(
            n.seam_moved(axis, t)
                .map_err(scx_surface::SurfaceError::from)?,
        ));
    }
    Ok(None)
}

/// The pin's extended-surface rebuild for a cycle of one closed edge on one neighbour that
/// lies round a sphere's or cone's whole turn, its one loop crossing the seam (a ball's flat,
/// a cone's foot with the apex beyond it): the pin
/// extends the sphere along its meridians only, capped at the poles
/// (`analytic_extended_sides`), and the band beyond the gap holds the one kept piece; where
/// it reaches the pole that piece closes the gap, and the neighbour runs on over it. So the
/// gap use gives way to the seam run on from its end to the pole (the meridian the band's own
/// seam is), the pole, and back. Where the pin's band (out to twice the gap edge's box,
/// `extension_distance`) stops short of the pole it keeps no piece that closes the gap and
/// refuses; the sphere run on to its pole is the one closure all the same, and is made
/// (beyond the pin). A cone likewise runs on along its rulings to its apex, where the face
/// narrows toward the gap (the pin builds the cone whole when its band reaches the apex, and
/// refuses `NotEnclosed` short of it; scx runs it on all the same, as the sphere); the other
/// way the band widens without end ([`lone_turn`]). `None` where the cycle is not such a one,
/// or the gap edge is not the whole of the loop on its side of the seam.
pub(super) fn pole(
    work: &mut Work<'_, '_>,
    c: &[Bound],
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Reach>, LocalError> {
    let [b] = c else { return Ok(None) };
    let Some(run) = pole_run(work, b, plan, cx)? else {
        return Ok(None);
    };
    let ed = plan.edits.entry((b.face, b.lp)).or_default();
    ed.out.insert(b.pos);
    ed.new.entry(b.pos).or_default().extend(run.uses);
    plan.touched.insert(b.face);
    Ok(Some(Reach::whole(run.reach)))
}

/// Plans the closure of cycle `c` (read along its deleted face, `along`) by the feature's own
/// patch where that face lies round a sphere's or cone's whole turn, its one loop crossing the
/// seam, and the cycle is one of its rims (the pin's per-loop `FromOtherBrep`,
/// `ext_surface_rebuild`, PF2133): the pin's patch is the face extended along its meridians or
/// rulings less itself, and the band beyond the rim runs to the pole, or to the apex where a
/// cone narrows that way, and closes there; the band beyond the other rim is off the loop and
/// is not kept. So the cap is the face's surface from the rim to the pole: the rim used the
/// other way, the seam's meridian run on to the pole, the pole, and back ([`pole_run`]), a face
/// of its own (a [`super::CapOn::Piece`]), its sides the deleted face's swapped (as
/// [`super::own_capped`]). As for a lone neighbour ([`pole`]), scx runs on to the pole also
/// where the pin's band (twice the gap's box) stops short of it (beyond the pin). What it adds
/// is the band's box; `None` where the cycle is not such a one (a cone widening beyond the
/// rim is [`lone_turn`]'s).
pub(super) fn own_pole(
    work: &mut Work<'_, '_>,
    along: &[Bound],
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Extent3d>, LocalError> {
    let [b] = along else { return Ok(None) };
    let Some(run) = pole_run(work, b, plan, cx)? else {
        return Ok(None);
    };
    let rec = work
        .body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?
        .record();
    let u = nth(&nth(&rec.loops, b.lp)?.uses, b.pos)?;
    let rim = (u.edge, u.sense.reversed());
    let mut lp = vec![(Ins::Old(rim.0), rim.1)];
    lp.extend(run.uses);
    plan.caps.push(super::Cap {
        on: super::CapOn::Piece(rec.surface.clone(), vec![lp]),
        sides: [rec.sides[1], rec.sides[0]],
        uses: vec![rim],
        of: b.face,
    });
    Ok(Some(run.reach))
}

/// Plans the closure of both rims of one deleted ring-torus face round its whole turn about the
/// axis, its one loop crossing the seam (a groove about a drum's rim), each rim's cycle closed
/// by the feature's own patch (`along`, one cycle per rim, each read along the face): the pin's
/// per-loop `FromOtherBrep` patch is the face's torus grown along the tube by the extension
/// distance (`analytic_extended_sides`, the turn about the axis left as it is) less the face
/// itself, and once that growth passes round the tube the patch is the rest of the tube, from
/// one rim round to the other, both rims on the loop: one piece, which the pin stitches in
/// over both cycles (PF2133; pin probe: a drum of radius 8 grooved by a tube of radius 2 about
/// its top rim, both rims own, builds the drum and the whole tube). Where the pin's growth
/// (twice the gap's box) stops short of the other rim it keeps an open piece and refuses; the
/// rest of the tube is the one closure all the same, and is made (beyond the pin, as
/// [`own_pole`] runs on to a pole the pin's band stops short of). So the cap is one face of
/// its own (a [`super::CapOn::Piece`]) on the face's surface over the tube's other part: one rim
/// used the other way, the seam's meridian run on round the tube to the other rim, that rim the
/// other way, and the meridian back. Its sides are the deleted face's swapped (as
/// [`super::own_capped`]). What it adds is the band's box. `None` where the cycles are not
/// such a pair.
pub(super) fn own_band(
    work: &mut Work<'_, '_>,
    along: [&[Bound]; 2],
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Extent3d>, LocalError> {
    let ([a], [b]) = (along[0], along[1]) else {
        return Ok(None);
    };
    let body = work.body;
    if a.face != b.face || a.lp != 0 || b.lp != 0 {
        return Ok(None);
    }
    let face = body.face(a.face).ok_or_else(|| absent(a.face.into()))?;
    let Surface::Torus(t) = face.surface() else {
        return Ok(None);
    };
    if t.pole().is_some() {
        return Ok(None);
    }
    let rec = face.record();
    let Some((i, j)) = seam_uses(rec) else {
        return Ok(None);
    };
    let lp = nth(&rec.loops, 0)?;
    let n = lp.uses.len();
    // The loop is the two rims between the seam's two uses: rim, seam, rim, seam.
    let rims = [(i + 1) % n, (j + 1) % n];
    if n != 4 || (i + 2) % n != j || !(rims.contains(&a.pos) && rims.contains(&b.pos)) {
        return Ok(None);
    }
    // The seam in uv: its `u` (the band's seam stands there too) and its `v` at its two ends,
    // the face's run along the tube.
    let su = nth(&lp.uses, i)?;
    let UseGeom::Pcurve { curve, interval } = &su.geom else {
        return Err(LocalDefect::Boundary.into());
    };
    let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
    let (lo, hi) = (p.y.min(q.y), p.y.max(q.y));
    let seam = body.edge(su.edge).ok_or_else(|| absent(su.edge.into()))?;
    let at = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // The seam's ends: the one at `hi` and the one at `lo`, read where the pcurve's ends lie.
    let [s0, s1] = seam.geometry().ends;
    let top = if p.y >= q.y { p } else { q };
    let (x_hi, x_lo) = if t.point(top).distance(at(s0)?) <= t.point(top).distance(at(s1)?) {
        (s0, s1)
    } else {
        (s1, s0)
    };
    // The rest of the tube beyond the face, from `hi` round to `lo` a turn on.
    let band = Extent2d::from_corners(Point2::new(p.x, hi), Point2::new(p.x + 1.0, lo + 1.0))
        .ok_or(LocalDefect::NoBox)?;
    let made = scx_make::face(face.surface(), &Trim::Box(band), cx)
        .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?;
    let (ph, pl) = (at(x_hi)?, at(x_lo)?);
    let tol = work.tol;
    let mut meridian = None;
    for e in made.body.edges() {
        let eg = e.geometry();
        let [v0, v1] = eg.ends;
        if let (EdgeShape::Curve { curve, interval }, true) = (&eg.shape, v0 != v1) {
            let p0 = made.body.vertex(v0).ok_or(LocalDefect::Boundary)?.point();
            let p1 = made.body.vertex(v1).ok_or(LocalDefect::Boundary)?.point();
            if p0.distance(ph) <= tol && p1.distance(pl) <= tol {
                meridian = Some((curve.clone(), *interval, [x_hi, x_lo], Sense::Forward));
            } else if p1.distance(ph) <= tol && p0.distance(pl) <= tol {
                meridian = Some((curve.clone(), *interval, [x_lo, x_hi], Sense::Reversed));
            }
        }
    }
    let Some((curve, ivl, ends, down)) = meridian else {
        return Err(LocalDefect::Boundary.into());
    };
    let idx = plan.edges.len();
    plan.edges.push((curve, ivl, ends));
    // Each rim the other way round; the meridian from the rim at `hi` to the one at `lo`
    // after the first, and back after the second (the band's loop counter-clockwise in uv).
    let rim = |pos: usize| -> Result<(EdgeId, Sense), LocalError> {
        let u = nth(&lp.uses, pos)?;
        Ok((u.edge, u.sense.reversed()))
    };
    let on_hi = |pos: usize| -> Result<bool, LocalError> {
        let e = nth(&lp.uses, pos)?.edge;
        Ok(body
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .geometry()
            .ends[0]
            == x_hi)
    };
    let (r_hi, r_lo) = if on_hi(rims[0])? {
        (rim(rims[0])?, rim(rims[1])?)
    } else {
        (rim(rims[1])?, rim(rims[0])?)
    };
    let lp = vec![
        (Ins::Old(r_hi.0), r_hi.1),
        (Ins::New(idx), down),
        (Ins::Old(r_lo.0), r_lo.1),
        (Ins::New(idx), down.reversed()),
    ];
    plan.caps.push(super::Cap {
        on: super::CapOn::Piece(face.surface().clone(), vec![lp]),
        sides: [rec.sides[1], rec.sides[0]],
        uses: vec![r_hi, r_lo],
        of: a.face,
    });
    let reach = made
        .body
        .face(made.faces)
        .and_then(scx_brep::Face::bounding_box)
        .ok_or(LocalDefect::NoBox)?;
    Ok(Some(reach))
}

/// Plans the closure of a deleted ring-torus face round its whole turn about the axis (its one
/// loop rim, seam, rim, seam: a groove about a drum's rim) where one rim's cycle is closed by the
/// feature's own patch (`own`, read along the face) and the other's runs on (`run`, on one
/// neighbour: a plane square to the torus's axis, or a cylinder or cone about it or a sphere
/// centred on it, round its whole turn, its loop crossing the seam): the pin's own patch (the
/// torus grown round the tube less the face) and the neighbour's (its surface grown less the
/// face) are joined and cut by each other and kept by the loops (`join_patches`,
/// `trim_patches`), so the band beyond the own rim runs round the tube to where it first meets
/// the neighbour, and the neighbour runs on from its rim to that circle (PF2133; pin probes: a
/// drum of radius 8 grooved by a tube of radius 2 about its top rim, the top rim own and the
/// wall run on, builds the drum and the tube's quarter up to the wall's line; a cone frustum's
/// and a dome's likewise). So the cap is a face of its own (a [`super::CapOn::Piece`]) on the
/// torus from the own rim to that circle, its sides the deleted face's swapped, and the
/// neighbour's rim gives way to its seam run on to the circle, the circle, and back (a plane's
/// to the circle alone). `None` where the cycles are not such a pair, the band meets the
/// neighbour nowhere short of the other rim, or the two seams do not meet the circle at one
/// point.
pub(super) fn own_band_run(
    work: &mut Work<'_, '_>,
    own: &[Bound],
    run: &[Bound],
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Extent3d>, LocalError> {
    let ([a], [b]) = (own, run) else {
        return Ok(None);
    };
    let body = work.body;
    let tol = work.tol;
    let face = body.face(a.face).ok_or_else(|| absent(a.face.into()))?;
    let Surface::Torus(t) = face.surface() else {
        return Ok(None);
    };
    let nb = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let nframe = match nb.surface() {
        Surface::Cylinder(k) => k.frame(),
        Surface::Cone(k) => k.frame(),
        Surface::Sphere(k) => k.frame(),
        Surface::Torus(k) => k.frame(),
        Surface::Plane(pl) => pl.frame(),
        _ => return Ok(None),
    };
    if t.pole().is_some() || a.lp != 0 || !super::parallel(t.frame(), nframe) {
        return Ok(None);
    }
    let rec = face.record();
    let Some((i, j)) = seam_uses(rec) else {
        return Ok(None);
    };
    let lp = nth(&rec.loops, 0)?;
    let n = lp.uses.len();
    let rims = [(i + 1) % n, (j + 1) % n];
    if n != 4 || (i + 2) % n != j || !rims.contains(&a.pos) {
        return Ok(None);
    }
    // A cylinder's, cone's or torus's axis must be the torus's, a sphere's centre on it (a
    // plane across it is square to it already).
    let z = t.frame().z().as_vec();
    let o = t.frame().origin();
    let off = nframe.origin() - o;
    let plane = matches!(nb.surface(), Surface::Plane(_));
    if !plane && (off - z * off.dot(z)).length() > tol {
        return Ok(None);
    }
    // The seam in uv: its `u`, and its `v` at its two ends (the face's run along the tube).
    let su = nth(&lp.uses, i)?;
    let UseGeom::Pcurve { curve, interval } = &su.geom else {
        return Err(LocalDefect::Boundary.into());
    };
    let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
    let (lo, hi) = (p.y.min(q.y), p.y.max(q.y));
    let at = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let ua = nth(&lp.uses, a.pos)?;
    let rim_a = body.edge(ua.edge).ok_or_else(|| absent(ua.edge.into()))?;
    let x_own = rim_a.geometry().ends[0];
    let p_own = at(x_own)?;
    let up = t.invert(p_own, None).foot().at.y;
    // The own rim is the face's upper side in `v` when it lies at `hi`: the band runs on up.
    let near = |w: f64, v: f64| (w - v).rem_euclid(1.0).min((v - w).rem_euclid(1.0));
    let at_hi = near(up, hi) <= near(up, lo);
    let rest = 1.0 - (hi - lo);
    // The tube's meetings with the neighbour's meridian in the seam's half-plane, as (radius
    // from the axis, height along it) about the torus's centre: the tube's section is the
    // circle about `(big, 0)` of radius `small`. A cylinder's meridian is the line at its
    // radius, a plane's the line at its height, a cone's the line through two of its points, a
    // sphere's the circle about its centre, a torus's its tube's circle. The band first meets it on its way round from the
    // own rim.
    let (big, small) = (t.major().mm(), t.minor().mm());
    let w = p_own - o;
    let Some(e) = (w - z * w.dot(z)).normalized() else {
        return Ok(None);
    };
    let half = |x: Point3| -> Point2 {
        let d = x - o;
        Point2::new(d.dot(e.as_vec()), d.dot(z))
    };
    let meets = match nb.surface() {
        Surface::Cylinder(k) => tube_meets_line(
            big,
            small,
            Point2::new(k.radius().mm(), 0.0),
            Vec2::new(0.0, 1.0),
        ),
        Surface::Plane(_) => tube_meets_line(
            big,
            small,
            Point2::new(0.0, off.dot(z)),
            Vec2::new(1.0, 0.0),
        ),
        Surface::Cone(k) => {
            // The meridian in the seam's half-plane: the cone's `u` there, two heights on it.
            let u = k.invert(o + e * big + off, None).foot().at.x;
            let (m0, m1) = (
                half(k.point(Point2::new(u, 0.0))),
                half(k.point(Point2::new(u, 1.0))),
            );
            tube_meets_line(big, small, m0, m1 - m0)
                .into_iter()
                .filter(|m| m.x > tol)
                .collect()
        }
        Surface::Sphere(k) => {
            tube_meets_circle(big, small, Point2::new(0.0, off.dot(z)), k.radius().mm())
        }
        // A coaxial ring torus's meridian is its own tube's section.
        Surface::Torus(k) if k.pole().is_none() => tube_meets_circle(
            big,
            small,
            Point2::new(k.major().mm(), off.dot(z)),
            k.minor().mm(),
        ),
        _ => return Ok(None),
    };
    if meets.is_empty() {
        return Ok(None);
    }
    let mut first: Option<(f64, Point3)> = None;
    for m in meets {
        let c = o + e * m.x + z * m.y;
        let foot = t.invert(c, None);
        if foot.foot().distance > tol {
            return Ok(None);
        }
        let v = foot.foot().at.y;
        let step = if at_hi {
            (v - hi).rem_euclid(1.0)
        } else {
            (lo - v).rem_euclid(1.0)
        };
        if step > 0.0 && step < rest && first.is_none_or(|f| step < f.0) {
            first = Some((step, c));
        }
    }
    let Some((step, pc)) = first else {
        return Ok(None);
    };
    let (v0, v1) = if at_hi {
        (hi, hi + step)
    } else {
        (lo - step, lo)
    };
    let band = Extent2d::from_corners(Point2::new(p.x, v0), Point2::new(p.x + 1.0, v1))
        .ok_or(LocalDefect::NoBox)?;
    let made = scx_make::face(face.surface(), &Trim::Box(band), cx)
        .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?;
    let line = |m: &Brep,
                from: Point3,
                to: Point3|
     -> Result<Option<(Curve, Extent1d, bool)>, LocalError> {
        for e in m.edges() {
            let eg = e.geometry();
            let [v0, v1] = eg.ends;
            if let (EdgeShape::Curve { curve, interval }, true) = (&eg.shape, v0 != v1) {
                let p0 = m.vertex(v0).ok_or(LocalDefect::Boundary)?.point();
                let p1 = m.vertex(v1).ok_or(LocalDefect::Boundary)?.point();
                if p0.distance(from) <= tol && p1.distance(to) <= tol {
                    return Ok(Some((curve.clone(), *interval, true)));
                } else if p1.distance(from) <= tol && p0.distance(to) <= tol {
                    return Ok(Some((curve.clone(), *interval, false)));
                }
            }
        }
        Ok(None)
    };
    let Some(mer) = line(&made.body, p_own, pc)? else {
        return Ok(None);
    };
    // A cylinder's, cone's or sphere's seam run on from its rim to the circle (a plane has
    // none).
    let ext = if plane {
        None
    } else {
        let Some((x_b, p_b, grown)) = seam_run(work, nb, b, pc, cx)? else {
            return Ok(None);
        };
        let Some(l) = line(&grown.body, p_b, pc)? else {
            return Ok(None);
        };
        Some((x_b, l, grown))
    };
    // The circle: the band's closed side off the own rim.
    let mf = made.body.face(made.faces).ok_or(LocalDefect::Boundary)?;
    let mut circle = None;
    for u in &nth(&mf.record().loops, 0)?.uses {
        let eg = made
            .body
            .edge(u.edge)
            .ok_or(LocalDefect::Boundary)?
            .geometry();
        let [v0, v1] = eg.ends;
        if let (EdgeShape::Curve { curve, interval }, true) = (&eg.shape, v0 == v1)
            && made
                .body
                .vertex(v0)
                .ok_or(LocalDefect::Boundary)?
                .point()
                .distance(pc)
                <= tol
        {
            circle = Some((curve.clone(), *interval));
        }
    }
    let Some((ccurve, civl)) = circle else {
        return Err(LocalDefect::Boundary.into());
    };
    let dir = |fwd: bool| if fwd { Sense::Forward } else { Sense::Reversed };
    // The way a circle about the axis turns, read the way it is used: the band's loop is a box
    // in uv, so its circle turns against the own rim.
    let turn = |c: &Curve, ivl: &Extent1d, s: Sense| {
        let t0 = ivl.min();
        let (p0, p1) = (c.point(t0), c.point(t0 + 0.1 * (ivl.max() - t0)));
        let w = (p0 - o).cross(p1 - p0).dot(z);
        if s == Sense::Forward { w } else { -w }
    };
    let rim_eg = rim_a.geometry();
    let EdgeShape::Curve {
        curve: rcurve,
        interval: rivl,
    } = &rim_eg.shape
    else {
        return Err(LocalDefect::Boundary.into());
    };
    let csense =
        dir(turn(rcurve, rivl, ua.sense.reversed()) * turn(&ccurve, &civl, Sense::Forward) < 0.0);
    // Each new edge from its old end to the circle's new vertex (`fresh`).
    let (mcurve, mivl, mfwd) = mer;
    let mi = plan.edges.len();
    plan.edges.push((mcurve, mivl, [x_own; 2]));
    let ci = plan.edges.len();
    plan.edges.push((ccurve.clone(), civl, [x_own; 2]));
    let mut ends = vec![(mi, usize::from(mfwd)), (ci, 0), (ci, 1)];
    let mut reach = made
        .body
        .face(made.faces)
        .and_then(scx_brep::Face::bounding_box)
        .ok_or(LocalDefect::NoBox)?;
    let run_on = if let Some((x_b, (lcurve, livl, lfwd), grown)) = ext {
        let li = plan.edges.len();
        plan.edges.push((lcurve, livl, [x_b; 2]));
        ends.push((li, usize::from(lfwd)));
        let g = grown
            .body
            .face(grown.faces)
            .and_then(scx_brep::Face::bounding_box)
            .ok_or(LocalDefect::NoBox)?;
        reach = reach.union(g);
        Some((li, dir(lfwd)))
    } else {
        None
    };
    plan.fresh.push((pc, ends));
    // The band's loop: the own rim the other way, up the meridian, round the circle, and back.
    let rim = (ua.edge, ua.sense.reversed());
    let (m_out, c_on) = (dir(mfwd), csense);
    let lp_new = vec![
        (Ins::Old(rim.0), rim.1),
        (Ins::New(mi), m_out),
        (Ins::New(ci), c_on),
        (Ins::New(mi), m_out.reversed()),
    ];
    let band_sides = [rec.sides[1], rec.sides[0]];
    plan.caps.push(super::Cap {
        on: super::CapOn::Piece(face.surface().clone(), vec![lp_new]),
        sides: band_sides,
        uses: vec![rim],
        of: a.face,
    });
    // The neighbour's rim gives way to the circle, on a cylinder between its seam run on and
    // back: used the band's way where their sides are each other's swapped (the band's are the
    // deleted face's swapped), else the other way.
    let c_nb = if band_sides == nb.record().sides {
        c_on.reversed()
    } else {
        c_on
    };
    let ed = plan.edits.entry((b.face, b.lp)).or_default();
    ed.out.insert(b.pos);
    let new = ed.new.entry(b.pos).or_default();
    match run_on {
        Some((li, l_out)) => new.extend([
            (Ins::New(li), l_out),
            (Ins::New(ci), c_nb),
            (Ins::New(li), l_out.reversed()),
        ]),
        None => new.push((Ins::New(ci), c_nb)),
    }
    plan.touched.insert(b.face);
    Ok(Some(reach))
}

/// The seam of neighbour `nb` (a cylinder, cone or sphere round its whole turn about the
/// torus's axis, its loop crossing the seam, the gap use `b` alone between the seam's two uses)
/// run on from the gap rim to the circle through
/// `pc`: the rim's vertex, its point, and the cylinder's face over the run (whose one open edge is
/// the seam's run on). `None` where the face is not such a one.
fn seam_run(
    work: &Work<'_, '_>,
    nb: scx_brep::Face<'_>,
    b: &Bound,
    pc: Point3,
    cx: &mut Cx<'_>,
) -> Result<Option<(VertexId, Point3, scx_make::Made<FaceId>)>, LocalError> {
    let body = work.body;
    // The neighbour's seam use ending at its rim (the rim alone between its seam's two uses).
    let nrec = nb.record();
    let Some((ni, nj)) = seam_uses(nrec) else {
        return Ok(None);
    };
    let nlp = nth(&nrec.loops, 0)?;
    let nn = nlp.uses.len();
    let s = if (ni + 2) % nn == nj && (ni + 1) % nn == b.pos {
        ni
    } else if (nj + 2) % nn == ni && (nj + 1) % nn == b.pos {
        nj
    } else {
        return Ok(None);
    };
    let nsu = nth(&nlp.uses, s)?;
    let x_b = body
        .edge(nsu.edge)
        .ok_or_else(|| absent(nsu.edge.into()))?
        .geometry()
        .end(nsu.sense);
    let p_b = body.vertex(x_b).ok_or_else(|| absent(x_b.into()))?.point();
    // The seam run on from its rim to the circle.
    let ParamDomain::Periodic { period, .. } = nb.surface().domain().u else {
        return Ok(None);
    };
    let foot = |p: Point3| match nb.surface() {
        Surface::Cylinder(k) => Some(k.invert(p, None).foot().at),
        Surface::Cone(k) => Some(k.invert(p, None).foot().at),
        Surface::Sphere(k) => Some(k.invert(p, None).foot().at),
        Surface::Torus(k) => Some(k.invert(p, None).foot().at),
        _ => None,
    };
    let (Some(fb), Some(fc)) = (foot(p_b), foot(pc)) else {
        return Ok(None);
    };
    let (ub, vb, vc) = (fb.x, fb.y, fc.y);
    // A torus's `v` is periodic too: the run on (the plain `v` interval between the rim and
    // the circle) must lie off the face, so it must not overlap the face's own `v` span (its
    // record's, at any turn) by more than the length resolution read round the tube.
    if let (Surface::Torus(k), Some(uv)) = (nb.surface(), nrec.uv_extent()) {
        let slack = work.tol / (core::f64::consts::TAU * k.minor().mm());
        let (lo, hi) = (vb.min(vc), vb.max(vc));
        let (flo, fhi) = (uv.min().y, uv.max().y);
        for turn in [-1.0, 0.0, 1.0] {
            if hi.min(fhi + turn) - lo.max(flo + turn) > slack {
                return Ok(None);
            }
        }
    }
    let wall = Extent2d::from_corners(
        Point2::new(ub, vb.min(vc)),
        Point2::new(ub + period, vb.max(vc)),
    )
    .ok_or(LocalDefect::NoBox)?;
    let grown = scx_make::face(nb.surface(), &Trim::Box(wall), cx)
        .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?;
    Ok(Some((x_b, p_b, grown)))
}

/// Where the tube's section, the circle about `(big, 0)` of radius `small`, meets the line
/// through `m` along `d` (in a half-plane through the axis: radius, height): none, or both
/// (one where the line touches).
fn tube_meets_line(big: f64, small: f64, m: Point2, d: Vec2) -> Vec<Point2> {
    let Some(d) = d.normalized().map(scx_num::vector2d::UnitVec2::as_vec) else {
        return Vec::new();
    };
    let c = Point2::new(big, 0.0);
    // The foot of the centre on the line, and the half-chord either side of it.
    let foot = m + d * (c - m).dot(d);
    let across = (c - foot).length();
    if across >= small {
        return Vec::new();
    }
    let h = (small * small - across * across).sqrt();
    vec![foot + d * h, foot - d * h]
}

/// Where the tube's section, the circle about `(big, 0)` of radius `small`, meets the circle
/// about `c` of radius `r` (a sphere's meridian, or a coaxial torus's tube): none, or both.
fn tube_meets_circle(big: f64, small: f64, c: Point2, r: f64) -> Vec<Point2> {
    let t = Point2::new(big, 0.0);
    let dv = c - t;
    let dist = dv.length();
    if dist >= small + r || dist <= (small - r).abs() {
        return Vec::new();
    }
    let Some(u) = dv.normalized().map(scx_num::vector2d::UnitVec2::as_vec) else {
        return Vec::new();
    };
    // Along the line of centres from the tube's, and the half-chord square to it.
    let a = (small * small - r * r + dist * dist) / (2.0 * dist);
    let h = (small * small - a * a).max(0.0).sqrt();
    let mid = t + u * a;
    let n = Vec2::new(-u.y, u.x);
    vec![mid + n * h, mid - n * h]
}

/// The run on from a whole-turn face's rim to its pole or apex ([`pole`], [`own_pole`]): the
/// new uses that take the rim's place (the seam's meridian to the pole, the pole, and back),
/// and the box of the band from the rim to the pole.
struct PoleRun {
    uses: [(Ins, Sense); 3],
    reach: Extent3d,
}

/// The meridian from the gap use `b` of a sphere's or cone's face round its whole turn (its
/// one loop crossing the seam, the gap use alone between the seam's two uses) on to the pole
/// or apex beyond it, planned as a new edge to a new collapsed edge at the pole ([`pole`]).
/// `None` where the face is not such a one, or a cone widens beyond the rim.
fn pole_run(
    work: &mut Work<'_, '_>,
    b: &Bound,
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<PoleRun>, LocalError> {
    let body = work.body;
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let surface = face.surface().clone();
    if !matches!(surface, Surface::Sphere(_) | Surface::Cone(_)) {
        return Ok(None);
    }
    let Some((i, j)) = seam_uses(face.record()) else {
        return Ok(None);
    };
    let lp = face.record().loops.first().ok_or(LocalDefect::Boundary)?;
    let n = lp.uses.len();
    // The gap use alone between the seam's two uses, one way round.
    let s = if (i + 2) % n == j && (i + 1) % n == b.pos {
        i
    } else if (j + 2) % n == i && (j + 1) % n == b.pos {
        j
    } else {
        return Ok(None);
    };
    // The seam's end at the gap, in uv, and the pole the band runs to.
    let su = nth(&lp.uses, s)?;
    let UseGeom::Pcurve { curve, interval } = &su.geom else {
        return Err(LocalDefect::Boundary.into());
    };
    let (t_end, t_start) = match su.sense {
        Sense::Forward => (interval.max(), interval.min()),
        Sense::Reversed => (interval.min(), interval.max()),
    };
    let (vx, vy) = (curve.point(t_end).y, curve.point(t_start).y);
    let to = match &surface {
        Surface::Sphere(ball) => {
            let [south, north] = ball.poles();
            if vx > vy { north } else { south }
        }
        // A cone's band beyond the gap reaches its apex only where the face narrows that way;
        // the other way it widens without end (`lone_turn`).
        Surface::Cone(k) => {
            let apex = k.pole();
            if (apex.v - vx) * (vx - vy) <= 0.0 {
                return Ok(None);
            }
            apex
        }
        _ => return Ok(None),
    };
    let x = body
        .edge(su.edge)
        .ok_or_else(|| absent(su.edge.into()))?
        .geometry()
        .end(su.sense);
    let at = body.vertex(x).ok_or_else(|| absent(x.into()))?.point();
    // The band's seam: the meridian from the gap to the pole, as the sphere's face makes it.
    let ParamDomain::Periodic { period, base, .. } = surface.domain().u else {
        return Ok(None);
    };
    let (lo, hi) = (vx.min(to.v), vx.max(to.v));
    let band = Extent2d::from_corners(Point2::new(base, lo), Point2::new(base + period, hi))
        .ok_or(LocalDefect::NoBox)?;
    let made = scx_make::face(&surface, &Trim::Box(band), cx)
        .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?;
    let tol = work.tol;
    let mut meridian = None;
    for e in made.body.edges() {
        let g = e.geometry();
        let [v0, v1] = g.ends;
        if let (EdgeShape::Curve { curve, interval }, true) = (&g.shape, v0 != v1) {
            let p0 = made.body.vertex(v0).ok_or(LocalDefect::Boundary)?.point();
            let p1 = made.body.vertex(v1).ok_or(LocalDefect::Boundary)?.point();
            if p0.distance(at) <= tol && p1.distance(to.point) <= tol {
                meridian = Some((curve.clone(), *interval, Sense::Forward));
            } else if p1.distance(at) <= tol && p0.distance(to.point) <= tol {
                meridian = Some((curve.clone(), *interval, Sense::Reversed));
            }
        }
    }
    let Some((curve, ivl, up)) = meridian else {
        return Err(LocalDefect::Boundary.into());
    };
    let idx = plan.edges.len();
    let pole_slot = match up {
        Sense::Forward => 1,
        Sense::Reversed => 0,
    };
    // The pole end is a new vertex (`fresh`), the other the gap's end.
    plan.edges.push((curve, ivl, [x; 2]));
    plan.fresh.push((to.point, vec![(idx, pole_slot)]));
    let pole_idx = plan.poles.len();
    plan.poles.push((idx, pole_slot));
    let reach = made
        .body
        .face(made.faces)
        .and_then(scx_brep::Face::bounding_box)
        .ok_or(LocalDefect::NoBox)?;
    Ok(Some(PoleRun {
        uses: [
            (Ins::New(idx), up),
            (Ins::Pole(pole_idx), Sense::Forward),
            (Ins::New(idx), up.reversed()),
        ],
        reach,
    }))
}

/// `uses` of the body copied into `draft` in reverse, each use turned: the edges, vertices
/// and pcurves as the body holds them (their recorded accuracy too), each edge and vertex
/// once through `copies` (a vertex already there is used as it is).
fn copied_reversed(
    body: &Brep,
    draft: &mut scx_brep::Draft,
    uses: &[scx_brep::EdgeUse],
    (vertices, edges): (
        &mut BTreeMap<VertexId, VertexId>,
        &mut BTreeMap<EdgeId, EdgeId>,
    ),
) -> Result<Vec<scx_brep::EdgeUse>, LocalError> {
    let mut out = Vec::with_capacity(uses.len());
    for u in uses.iter().rev() {
        let e = if let Some(e) = edges.get(&u.edge) {
            *e
        } else {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let mut g = edge.geometry().clone();
            for end in &mut g.ends {
                let v = *end;
                *end = if let Some(w) = vertices.get(&v) {
                    *w
                } else {
                    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
                    let mut rec = VertexRecord::new(vx.point());
                    rec.accuracy = vx.accuracy().map(|r| Arc::new(*r));
                    let w = draft.add_vertex(rec).map_err(LocalDefect::Full)?;
                    vertices.insert(v, w);
                    w
                };
            }
            let e = draft.add_edge(g).map_err(LocalDefect::Full)?;
            edges.insert(u.edge, e);
            e
        };
        let mut turned_use = u.clone();
        turned_use.edge = e;
        turned_use.sense = match u.sense {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        out.push(turned_use);
    }
    Ok(out)
}

/// The positions of the two uses of a face's seam: its one loop runs one edge both ways (a
/// face round its surface's whole turn, crossing the seam once each way). `None` for a face
/// of other than one loop, or with no such edge or more than one.
fn seam_uses(rec: &scx_brep::FaceRecord) -> Option<(usize, usize)> {
    let [lp] = rec.loops.as_slice() else {
        return None;
    };
    let mut found = None;
    for (i, u) in lp.uses.iter().enumerate() {
        for (j, w) in lp.uses.iter().enumerate().skip(i + 1) {
            if u.edge == w.edge && u.sense != w.sense {
                if found.is_some() {
                    return None;
                }
                found = Some((i, j));
            }
        }
    }
    found
}

/// Whether gap cycle `c` lies on one neighbour alone, a NURBS face round its surface's whole
/// turn with its loop crossing the seam, whose extension leaves no pole: the pin's patch
/// (`ext_surface_rebuild`: the surface extended past its open sides by the pin's distance,
/// tangent continuous, a closed direction left, less the face) is one sheet, and every piece
/// of it beyond the face runs out to a grown side that is off the loop and meets no other
/// neighbour's, so it keeps an open piece and refuses [`NoClosure::NotEnclosed`]
/// (`open_piece_limit`). Decided from the extension's sides ([`extend_sides`]: two closed,
/// two extended), without building the band (PF1228, `single_loop_circle_defillet_2`: a
/// fillet's foot ring). A collapsed side (a pole the band could close at) is not judged here.
///
/// A cylinder face round its whole turn, its loop crossing the seam, likewise: the pin's
/// `analytic_extended_sides` leaves the closed turn and grows it along its axis alone (as
/// [`turned`]), so the band beyond the gap ends in a rim out at the extension, off the loop,
/// and no other ring meets it (a boss's wall alone round its foot, the base taken off). No
/// pole: a cylinder's generator has none. A cone face the same where its apex lies beyond its
/// other rim, the band beyond the gap widening without end (toward the apex it is
/// [`pole`]'s). A circle square to the axis is `Unbounded` before
/// this is asked (`super::unbounded`).
///
/// The same holds for a cycle read along one deleted face (the feature's own patch, the pin's
/// per-loop `FromOtherBrep`, PF2133): the face's ring is the pin's whole patch there.
pub(super) fn lone_turn(body: &Brep, c: &[Bound], cx: &mut Cx<'_>) -> Result<bool, LocalError> {
    let Some(first) = c.first() else {
        return Ok(false);
    };
    if c.iter().any(|b| b.face != first.face) {
        return Ok(false);
    }
    let face = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?;
    let surface = face.surface();
    if seam_uses(face.record()).is_none() {
        return Ok(false);
    }
    match surface {
        Surface::Cylinder(_) => return Ok(true),
        Surface::Cone(k) => {
            let at = body
                .vertex(first.from)
                .ok_or_else(|| absent(first.from.into()))?;
            return Ok(!toward_apex(body, &face, k, at.point())?);
        }
        Surface::Nurbs(_) => {}
        _ => return Ok(false),
    }
    let grown = extend_sides(surface, ContinueAs::Tangent, extension(body, c)?)?;
    for o in grown.owed {
        cx.scratch.owe(o, Some(Entity::Face(first.face)));
    }
    let count = |k: SideGrown| grown.sides.iter().filter(|&&s| s == k).count();
    Ok(count(SideGrown::Closed) == 2 && count(SideGrown::Extended) == 2)
}

/// Whether gap cycle `c` lies on one neighbour alone, a ring torus's face round its whole turn
/// about the axis, its loop crossing the seam (a groove or round about a drum's rim, the drum's
/// top taken off): the pin's `analytic_extended_sides` leaves the closed turn and grows the
/// tube's direction by the extension distance, and the band beyond the gap runs round the tube
/// to the face's other rim or to the extension's, neither on the loop, so it keeps an open
/// piece and refuses [`NoClosure::NotEnclosed`] (`open_piece_limit`; pin probe: a drum of
/// radius 8 grooved by tubes of radius 2 or 1 at its top rim, the top taken off, `NotEnclosed`
/// extended by 24 to 28). Only a neighbour's: where the torus face is the deleted one, its own
/// patch's band meets the other loop's closure ([`lone_turn`] does not take a torus). A horn
/// torus has a pole and is not judged here.
pub(super) fn lone_torus(body: &Brep, c: &[Bound]) -> Result<bool, LocalError> {
    let Some(first) = c.first() else {
        return Ok(false);
    };
    if c.iter().any(|b| b.face != first.face) {
        return Ok(false);
    }
    let face = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?;
    let Surface::Torus(t) = face.surface() else {
        return Ok(false);
    };
    Ok(t.pole().is_none() && seam_uses(face.record()).is_some())
}

/// Whether cone face `face` of `body`, round its whole turn (its one loop crossing the seam),
/// narrows toward its gap rim (through `at`, a point of it): its band beyond that rim runs to
/// the apex (the cone's domain ends there), and the other way widens without end. Read along
/// the axis (`v`, the height along it) at the seam's two ends, one on each rim.
fn toward_apex(
    body: &Brep,
    face: &scx_brep::Face<'_>,
    k: &scx_surface::Cone,
    at: Point3,
) -> Result<bool, LocalError> {
    let rec = face.record();
    let (Some((i, _)), Some(lp)) = (seam_uses(rec), rec.loops.first()) else {
        return Ok(false);
    };
    let seam = nth(&lp.uses, i)?.edge;
    let ends = body
        .edge(seam)
        .ok_or_else(|| absent(seam.into()))?
        .geometry()
        .ends;
    let v = |p: Point3| (p - k.frame().origin()).dot(k.frame().z().as_vec());
    let va = v(at);
    let [a, b] = ends;
    let wa = v(body.vertex(a).ok_or_else(|| absent(a.into()))?.point());
    let wb = v(body.vertex(b).ok_or_else(|| absent(b.into()))?.point());
    // The seam's end on the gap rim, and the one on the other.
    let (near, far) = if (wa - va).abs() <= (wb - va).abs() {
        (wa, wb)
    } else {
        (wb, wa)
    };
    // The apex read the same way (its `v` is the cone's own parameter, from its own origin).
    Ok((v(k.pole().point) - near) * (near - far) > 0.0)
}

/// The pin's extension distance with none asked (`extension_distance`): twice the largest
/// side of the gap edges' box, each edge's own box (a closed edge's whole curve, not its one
/// vertex).
pub(super) fn extension(body: &Brep, c: &[Bound]) -> Result<f64, LocalError> {
    let mut over: Option<Extent3d> = None;
    for b in c {
        let e = bound_use(body, b)?.edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let bx = edge.bounding_box().ok_or(LocalDefect::NoBox)?;
        over = Some(over.map_or(bx, |o| o.union(bx)));
    }
    Ok(2.0 * over.ok_or(LocalDefect::NoBox)?.max_length())
}

/// The ring of face `f`, round its surface's whole turn with its loop crossing the seam at
/// uses `seam`: the pin extends such a face along its open direction only, leaving the
/// closed one as it is (`analytic_extended_sides`: a quarter of no turn left open), and
/// takes the face out of it (`manifold_xor`). The seam's two uses cut the loop into two
/// chains, each round the turn from one end of the seam back to it, and the extension less
/// the face is a band beyond each. Only the band beyond the chain holding the gap can hold a
/// kept piece (step 3), so it alone is built: the surface over the whole turn from the
/// seam's end at that chain out to the face grown along its generator ([`grown`]: `ext`,
/// capped at an apex or a pole), the band's edge at the seam's end replaced by that chain
/// copied in reverse, closing at the band's own vertex there. A NURBS face's surface is
/// first extended past its open sides by `ext`, tangent continuous, its closed turn left (the
/// pin's `extended_sides`, [`extend_sides`]), and the band runs out to that extension's end;
/// the band face is made on the extension's exact piece over it and then takes the whole
/// extension, so the chain's pcurves stand as the body holds them. `None` where both chains or
/// neither hold the gap, where the seam runs along the turn (a torus face round its tube), or
/// where a NURBS surface is closed in neither or both of its parameters. A NURBS surface
/// closed in `v` (its seam along `u`) is the same with the two parameters' roles swapped.
fn turned(
    work: &mut Work<'_, '_>,
    (f, flip): (FaceId, bool),
    (i, j): (usize, usize),
    (uv, ext, gap): (Extent2d, f64, &BTreeSet<EdgeId>),
    cx: &mut Cx<'_>,
) -> Result<Option<Ring>, LocalError> {
    let body = work.body;
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    // The surface the band lies on and the face's region grown along its open direction: an
    // analytic kind's along its generator alone, capped at an apex or a pole (`grown`, the
    // pin's `analytic_extended_sides`); a NURBS surface extended past its open sides, tangent
    // continuous, its closed direction left (the pin's `extended_sides` on the B-spline,
    // [`extend_sides`]), its whole extended domain (`ExtendedSides::to`).
    // `closed_v`: the turn is the surface's `v` (a NURBS surface closed in `v`, its seam along
    // `u`); an analytic kind's turn is its `u`.
    let (surface, along, closed_v) = match face.surface() {
        Surface::Nurbs(_) => {
            let ex = extend_sides(face.surface(), ContinueAs::Tangent, ext)?;
            for o in ex.owed {
                cx.scratch.owe(o, Some(Entity::Face(f)));
            }
            // Round the turn in one parameter: closed at both its sides, as the pin's
            // `extended_sides` leaves them, the other's sides open.
            let closed = |k: usize| ex.sides.get(k..k + 2) == Some(&[SideGrown::Closed; 2]);
            let closed_v = match (closed(0), closed(2)) {
                (true, false) => false,
                (false, true) => true,
                _ => return Ok(None),
            };
            let Surface::Nurbs(n) = ex.surface else {
                return Err(LocalDefect::Boundary.into());
            };
            // Periodic round the turn where its ends join smoothly, as a face made on it is.
            (Surface::Nurbs(n.with_smooth_periods()), ex.to, closed_v)
        }
        // A procedural face by its own extension over the face's box ([`extend_sides_over`]),
        // its turn left (closed, or a revolution's sides round its axis).
        Surface::Procedural(_) => {
            let ex = extend_sides_over(
                face.surface(),
                uv,
                ContinueAs::Tangent,
                ext,
                work.budget,
                cx.stop,
            )?;
            for o in ex.owed {
                cx.scratch.owe(o, Some(Entity::Face(f)));
            }
            let left = |k: usize| {
                ex.sides.get(k..k + 2).is_some_and(|p| {
                    p.iter()
                        .all(|s| matches!(s, SideGrown::Closed | SideGrown::AroundAxis))
                })
            };
            let closed_v = match (left(0), left(2)) {
                (true, false) => false,
                (false, true) => true,
                _ => return Ok(None),
            };
            (ex.surface, ex.to, closed_v)
        }
        s => {
            let Some(along) = grown(s, uv, ext, true) else {
                return Ok(None);
            };
            (s.clone(), along, false)
        }
    };
    // A uv point's coordinate along the open direction, and the open direction's extent.
    let open = |p: Point2| if closed_v { p.x } else { p.y };
    let (open_lo, open_hi) = if closed_v {
        (along.x_min(), along.x_max())
    } else {
        (along.y_min(), along.y_max())
    };
    let lp = face.record().loops.first().ok_or(LocalDefect::Boundary)?;
    let n = lp.uses.len();
    let chain = |a: usize, b: usize| -> Vec<usize> {
        (1..n)
            .map(|k| (a + k) % n)
            .take_while(|&p| p != b)
            .collect()
    };
    let holds = |ch: &[usize]| {
        ch.iter()
            .any(|&p| lp.uses.get(p).is_some_and(|u| gap.contains(&u.edge)))
    };
    let (a, b) = (chain(i, j), chain(j, i));
    let (s, ch) = match (holds(&a), holds(&b)) {
        (true, false) => (i, a),
        (false, true) => (j, b),
        _ => return Ok(None),
    };
    // The seam's end the chain closes at, and the seam's other end, in uv.
    let su = nth(&lp.uses, s)?;
    let UseGeom::Pcurve { curve, interval } = &su.geom else {
        return Err(LocalDefect::Boundary.into());
    };
    let (t_end, t_start) = match su.sense {
        Sense::Forward => (interval.max(), interval.min()),
        Sense::Reversed => (interval.min(), interval.max()),
    };
    let (vx, vy) = (open(curve.point(t_end)), open(curve.point(t_start)));
    // A seam along the turn (a torus face round its tube) is not the turn's: not taken.
    if vx == vy {
        return Ok(None);
    }
    let (lo, hi) = if vx > vy {
        (vx, open_hi)
    } else {
        (open_lo, vx)
    };
    // A NURBS band is made on the extended surface's piece over it (exact, by knot insertion,
    // its parameters kept), which is closed round the turn over its whole domain and so made
    // seamed ([`scx_make::face`]); the face then takes the whole extended surface, on which
    // the copied chain's pcurves stand (they may run below the band's own side, where the
    // gap's neighbours dip into it).
    let made = if let Some(turn) = turn_of(&surface, closed_v) {
        let across = Extent1d::new(lo, hi).ok_or(LocalDefect::NoBox)?;
        let band = if closed_v {
            Extent2d::from_intervals(across, turn)
        } else {
            Extent2d::from_intervals(turn, across)
        };
        let piece = Surface::Nurbs(Arc::new(surface.to_nurbs(&band)?));
        scx_make::face(&piece, &Trim::Box(band), cx)
            .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?
    } else {
        let ParamDomain::Periodic { period, base, .. } = surface.domain().u else {
            return Ok(None);
        };
        let band = Extent2d::from_corners(Point2::new(base, lo), Point2::new(base + period, hi))
            .ok_or(LocalDefect::NoBox)?;
        scx_make::face(&surface, &Trim::Box(band), cx)
            .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?
    };
    let seam_edge = body.edge(su.edge).ok_or_else(|| absent(su.edge.into()))?;
    let x = seam_edge.geometry().end(su.sense);
    let xv = body.vertex(x).ok_or_else(|| absent(x.into()))?;
    let at = xv.point();
    // The band's closed edge through the seam's end: its edge at `vx`.
    let tol = body.resolution().xsect().mm();
    let rec = made
        .body
        .face(made.faces)
        .ok_or(LocalDefect::Boundary)?
        .record()
        .clone();
    let blp = rec.loops.first().ok_or(LocalDefect::Boundary)?;
    let mut rim = None;
    for (k, u) in blp.uses.iter().enumerate() {
        let e = made.body.edge(u.edge).ok_or(LocalDefect::Boundary)?;
        let g = e.geometry();
        let [v0, v1] = g.ends;
        if v0 == v1 && matches!(g.shape, EdgeShape::Curve { .. }) {
            let p = made.body.vertex(v0).ok_or(LocalDefect::Boundary)?.point();
            if p.distance(at) <= tol {
                rim = Some((k, u.edge, v0));
            }
        }
    }
    let Some((k, rim_edge, corner)) = rim else {
        return Err(LocalDefect::Boundary.into());
    };
    let mut draft = made.body.edit();
    if let (Some(acc), Some(v)) = (xv.accuracy(), draft.vertex_mut(corner)) {
        v.accuracy = Some(Arc::new(*acc));
    }
    let mut vertices = BTreeMap::from([(x, corner)]);
    let mut edges = BTreeMap::new();
    let picked: Vec<scx_brep::EdgeUse> = ch
        .iter()
        .map(|&p| nth(&lp.uses, p).cloned())
        .collect::<Result<_, _>>()?;
    let uses = copied_reversed(body, &mut draft, &picked, (&mut vertices, &mut edges))?;
    draft
        .edit_face(made.faces, |r| {
            if let Some(l) = r.loops.first_mut() {
                l.uses.splice(k..=k, uses);
            }
            if matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_)) {
                r.surface = surface.clone();
            }
        })
        .ok_or(LocalDefect::Boundary)?;
    draft.remove_edge(rim_edge).ok_or(LocalDefect::Boundary)?;
    let (sheet, _) = draft
        .finish(cx.doc)
        .map_err(|un| LocalDefect::Finish(un.cause))?;
    Ok(Some(Ring {
        sheet,
        face: made.faces,
        surface,
        flip,
    }))
}

/// The whole turn of a NURBS or procedural `surface` in its closed parameter (`v` with
/// `closed_v`, else `u`): a NURBS surface's domain there, a procedural one's period from its
/// base. `None` for the analytic kinds (their band is made on the surface itself) or a
/// procedural direction with no period.
fn turn_of(surface: &Surface, closed_v: bool) -> Option<Extent1d> {
    match surface {
        Surface::Nurbs(n) => {
            let d = n.domain();
            Some(if closed_v {
                d.y_interval()
            } else {
                d.x_interval()
            })
        }
        Surface::Procedural(_) => {
            let d = surface.domain();
            let ParamDomain::Periodic { period, base, .. } = (if closed_v { d.v } else { d.u })
            else {
                return None;
            };
            Extent1d::new(base, base + period)
        }
        _ => None,
    }
}

/// The face of `surface` over box `uv`, as a sheet ([`scx_make::face`]); a procedural surface's
/// is made on its exact NURBS image over the box (its edges that image's iso-curves, which lie
/// on the surface), for the caller to give it the surface itself.
pub(super) fn boxed_face(
    surface: &Surface,
    uv: Extent2d,
    cx: &mut Cx<'_>,
) -> Result<scx_make::Made<FaceId>, LocalError> {
    let image;
    let on = if let Surface::Procedural(_) = surface {
        image = Surface::Nurbs(Arc::new(surface.to_nurbs(&uv)?));
        &image
    } else {
        surface
    };
    scx_make::face(on, &Trim::Box(uv), cx).map_err(|e| LocalError::from(LocalCause::Boundary(e)))
}

/// The boxed face `made`'s loop in `draft` moved by whole periods so it stands over `asked`,
/// the region it was made for, where `surface` is periodic. [`scx_make::face`] writes a box
/// that runs past the surface's seam on one period of its own choosing, while the faces the
/// ring holds as holes keep their pcurves where the body has them: a box asked over
/// `[-5.8, 14.2]` on a cylinder of period `31.9` came back over `[26.1, 46.1]`, and its hole
/// over `[0, 8.5]` then lay outside it in uv (`single_face_fillet1019_1`, PF2370). The move is
/// exact ([`scx_brep::pcurve::moved_by_periods`]); a box already over `asked` is left.
pub(super) fn on_period(
    draft: &mut scx_brep::Draft,
    made: &scx_make::Made<FaceId>,
    surface: &Surface,
    asked: Extent2d,
) -> Result<(), LocalError> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    if periods == [None, None] {
        return Ok(());
    }
    let face = made.body.face(made.faces).ok_or(LocalDefect::Boundary)?;
    let at = face.record().uv_extent().ok_or(LocalDefect::Boundary)?;
    let (want, got) = (asked.mid(), at.mid());
    let whole = |gap: f64, p: Option<f64>| p.map_or(0.0, |p| (gap / p).round());
    let m = [
        whole(want.x - got.x, periods[0]),
        whole(want.y - got.y, periods[1]),
    ];
    if m == [0.0, 0.0] {
        return Ok(());
    }
    let mut moved = face.record().loops.clone();
    for u in moved.iter_mut().flat_map(|l| l.uses.iter_mut()) {
        u.geom =
            scx_brep::pcurve::moved_by_periods(surface, &u.geom, m).ok_or(LocalDefect::Boundary)?;
    }
    draft
        .edit_face(made.faces, |r| r.loops = moved)
        .ok_or(LocalDefect::Boundary)?;
    Ok(())
}

/// Region `uv` of a face on `surface` (a plane, cylinder, cone, sphere or torus) grown past
/// its sides by `ext`, as the pin's `analytic_extended_sides` grows a face's analytic surface
/// (`extend_side`): the distance is measured across each side at its middle, on the iso there,
/// in closed form, and capped.
/// - **Round the axis** (`u`, a cylinder's, cone's, sphere's or torus's angle): by `ext` along
///   the parallel at the middle of the face's `v`, an angle `ext / rho` at that parallel's
///   radius `rho`, no more than a quarter of the turn the face leaves open (it never laps
///   itself). With `round` (the face round the whole turn) the direction is left as it is.
/// - **Along the generator** (`v`): a cylinder's line by `ext`; a cone's ruling by `ext`, its
///   height `ext / sqrt(1 + k^2)` at slope `k`, never past the apex; a sphere's meridian by
///   an angle `ext / r`, never past the pole; a torus's tube by an angle `ext / r` of its
///   minor radius, no more than half the tube's turn the face leaves open (the pin caps each
///   side at the whole of it, so its two sides grown together lap each other, which no
///   face here holds).
/// - A plane by `ext` both ways.
///
/// Angles are read through each kind's own uv (its quarter arcs, [`scx_surface::Cone::to_step`] and the
/// like), so a cone's `u`, a turn over `[0, 1]`, is grown by its angle, not by `ext` in
/// `u`. `None` for any other kind, or a region that does not grow.
pub(crate) fn grown(surface: &Surface, uv: Extent2d, ext: f64, round: bool) -> Option<Extent2d> {
    use core::f64::consts::{FRAC_PI_2, TAU};
    let lo = Point2::new(uv.x_min(), uv.y_min());
    let hi = Point2::new(uv.x_max(), uv.y_max());
    let mid_v = 0.5 * (uv.y_min() + uv.y_max());
    // Each kind's STEP uv (angles in radians, a height) and back, the radius of the parallel
    // at the middle of `v`, and the side growth along `v` in STEP's `v`, with its limits.
    let (to, from): (Point2, Point2);
    let rho: f64;
    let (v_lo, v_hi): (f64, f64);
    let (mut pole_lo, mut pole_hi) = (false, false);
    match surface {
        Surface::Plane(_) => return uv.expanded_vec(Vec2::new(ext, ext)),
        Surface::Cylinder(c) => {
            (to, from) = (c.to_step(lo), c.to_step(hi));
            rho = c.radius().mm();
            (v_lo, v_hi) = (to.y - ext, from.y + ext);
        }
        Surface::Cone(c) => {
            (to, from) = (c.to_step(lo), c.to_step(hi));
            let k = c.slope();
            rho = (c.radius().mm() + k * mid_v).abs();
            let dv = ext / (1.0 + k * k).sqrt();
            // The apex caps the side it lies beyond (the domain runs from it).
            let apex = c.pole().v;
            (v_lo, v_hi) = if k > 0.0 {
                ((to.y - dv).max(apex), from.y + dv)
            } else {
                (to.y - dv, (from.y + dv).min(apex))
            };
        }
        Surface::Sphere(s) => {
            (to, from) = (s.to_step(lo), s.to_step(hi));
            let r = s.radius().mm();
            let lat = s.to_step(Point2::new(lo.x, mid_v)).y;
            rho = r * fmath::cos(lat);
            let d = ext / r;
            (v_lo, v_hi) = (to.y - d, from.y + d);
            // At or past a pole: the domain's end there, exactly.
            (pole_lo, pole_hi) = (v_lo <= -FRAC_PI_2, v_hi >= FRAC_PI_2);
        }
        Surface::Torus(t) => {
            (to, from) = (t.to_step(lo), t.to_step(hi));
            let (big, small) = (t.major().mm(), t.minor().mm());
            let w = t.to_step(Point2::new(lo.x, mid_v)).y;
            rho = (big + small * fmath::cos(w)).abs();
            let d = (ext / small).min(0.5 * (TAU - (from.y - to.y)).max(0.0));
            (v_lo, v_hi) = (to.y - d, from.y + d);
        }
        _ => return None,
    }
    let (u_lo, u_hi) = if round {
        (to.x, from.x)
    } else {
        let open = (TAU - (from.x - to.x)).max(0.0);
        let d = if rho > 0.0 { ext / rho } else { 0.0 }.min(0.25 * open);
        (to.x - d, from.x + d)
    };
    let back = |p: Point2| match surface {
        Surface::Cylinder(c) => c.from_step(p),
        Surface::Cone(c) => c.from_step(p),
        Surface::Sphere(s) => s.from_step(p),
        Surface::Torus(t) => t.from_step(p),
        _ => p,
    };
    let (a, b) = (back(Point2::new(u_lo, v_lo)), back(Point2::new(u_hi, v_hi)));
    // A whole-turn face keeps its own `u` bit for bit; the `v` ends stay in the domain.
    let (ua, ub) = if round { (lo.x, hi.x) } else { (a.x, b.x) };
    let (mut va, mut vb) = (a.y, b.y);
    if pole_lo {
        va = f64::NEG_INFINITY;
    }
    if pole_hi {
        vb = f64::INFINITY;
    }
    match surface.domain().v {
        ParamDomain::Bounded(e) => (va, vb) = (va.max(e.min()), vb.min(e.max())),
        ParamDomain::AtLeast { from, .. } => va = va.max(from),
        ParamDomain::AtMost { to, .. } => vb = vb.min(to),
        _ => {}
    }
    Extent2d::from_bounds(ua, va, ub, vb)
}

/// The sides of piece `f` of a cut ring, along its loops read the way out: each reversed
/// where the ring's front is not (`flip`).
fn sides(b: &Brep, f: FaceId, flip: bool) -> Result<Vec<Side>, LocalError> {
    let face = b.face(f).ok_or_else(|| absent(f.into()))?;
    let mut out = Vec::new();
    for l in &face.record().loops {
        for u in &l.uses {
            let edge = b.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let g = edge.geometry();
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                return Err(LocalDefect::Boundary.into());
            };
            let p = |v: VertexId| -> Result<Point3, LocalError> {
                Ok(b.vertex(v).ok_or_else(|| absent(v.into()))?.point())
            };
            let (mut from, mut to) = (p(g.start(u.sense))?, p(g.end(u.sense))?);
            let mut forward = u.sense == Sense::Forward;
            if flip {
                (from, to) = (to, from);
                forward = !forward;
            }
            out.push(Side {
                from,
                to,
                edge: u.edge,
                curve: curve.clone(),
                ivl: *interval,
                forward,
            });
        }
    }
    Ok(out)
}
