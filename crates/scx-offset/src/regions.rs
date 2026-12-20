// Written for solidcorex. Apache-2.0.
//! The shell where the faces' offsets change the body's topology (research 74 §94,
//! `CO13`): a body that is the intersection of its faces' sides, read in one plane.
//!
//! Each face's surface bounds a region of space on its material side, `R_f`; moved by the
//! wall `s` away from the material it is `R_f(s)`. Where the body is the intersection of
//! every `R_f(0)`, the sharp inward shell is the body less the cavity
//! `C = ∩ R_f(t)` over the closed faces only: an open face's side holds the whole body, so
//! dropping it changes nothing inside the body, and the cavity runs out through it. No
//! offset face is trimmed against another, so a cone past its apex, a sphere sealed below
//! its opening or a skin between a hole and a wall are no different from any other wall.
//!
//! Two kinds of body reduce to one plane, where `R_f(s)` is a half-plane, a disc or a
//! disc's complement:
//!
//! - **Revolved**: every face a plane across one axis, a cylinder, cone, sphere or torus
//!   about it, a revolution of a circular arc about it (a barrel's side), or a plane holding
//!   the axis (an open one only; the cavity turns past the
//!   body's ends, so it runs out through them). Read in the half-plane `(ρ, z)` of the
//!   meridian half way round the body's turn.
//! - **Prism**: every face a plane or cylinder along one direction, between two caps
//!   across it. Read in the section across the direction.
//!
//! **Certificate.** Every edge of such a body is a circle about the axis or a meridian
//! curve (a line along the direction for a prism), so one section `P` of the body (the
//! Boolean's plane section) is the body's every section. The route builds `Q = ∩ R_f(0)` in
//! the plane and takes the body only when `P - Q` and `Q - P` are both empty. The cavity
//! `∩ R_f(t)` over the closed faces is then revolved (or extruded between the caps) and
//! subtracted from the body by the Boolean, which keeps the lineage. An empty cavity leaves
//! the body.
//!
//! **Convex rounds** (research 74 §95, `CO12b`). A round (a torus, or a sphere tipping a
//! cone) whose material is inside its circle bounds the body only beside it: the disc is
//! not a side of the whole body, and the certificate fails. Read instead by its support
//! lines, the points `q` with `(q - c) . u <= r` for every direction `u` between its two
//! ends (less than a half turn apart), it is the two end lines and the disc inside the
//! wedge they span; moved by the wall the radius is `r + t`, and once that is zero or less
//! the end lines alone are the side (every line between is implied by theirs). The body is
//! then the intersection of convex sides, and eroding an intersection is the intersection
//! of the erosions, so the cavity is exact: a round the wall turns inside out drops out.
//! The rounds are read so only when the circles fail the certificate, and not when a
//! round ends on an open face (its lines would close the cavity across the opening). A
//! cavity that vanishes here is the wall's refusal, not the body.
//!
//! **Erosion** (research 74 §95, `CO17`). The rounded wall's cavity is the body's erosion,
//! the points at least the wall from its boundary. For a prism whose open faces are all
//! caps that is the section's erosion between the caps moved in: the section less a band
//! about each of its segments and a disc at each joint, which holds through any change of
//! topology (a neck the wall closes leaves one cavity per lobe).
//!
//! Inward only. A body the route cannot prove gives `None`, and the caller keeps the
//! offset's own refusal.

use scx_boolean::{BooleanOp, NoItems, section};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, EdgeId, Entity, Face, FaceId, FaceSide, FinishCause, Origin, RegionId, ShellId,
    ShellRecord, StructureCause, VertexId,
};
use scx_make::{Span, Turn, Wall, extrude, revolve};
use scx_num::fmath::{atan2, cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, RegionBooleanError, RegionOp, Segment};
use scx_surface::{Plane, Surface};

use crate::error::{OffsetDefect, OffsetError};
use crate::join::{Join, Offset, plane_loops_reading};
use crate::shell::{Shelled, solid_boolean as boolean};

/// How close two directions are to parallel (the sine of their angle).
const PARALLEL: f64 = 1.0e-9;

/// One face's side in the plane, at offset zero: material where `(q - p) . n <= 0` for a
/// line, inside or outside a circle for a circle.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    /// The line through `p` with unit normal `n` pointing away from the material.
    Line { p: [f64; 2], n: [f64; 2] },
    /// The circle; `inside` when the material is in the disc.
    Circle { c: [f64; 2], r: f64, inside: bool },
    /// A convex round: the arc of the circle about `c` of radius `r` between the unit
    /// directions `u[0]` and `u[1]` (counter-clockwise, less than a half turn apart), read as
    /// its support lines, the points `q` with `(q - c) . u <= r` for every `u` between the
    /// two. That is the two end lines and, inside the wedge the ends span, the disc: a
    /// convex body's section is the intersection of such sides where the disc alone is not.
    Round {
        c: [f64; 2],
        r: f64,
        u: [[f64; 2]; 2],
    },
    /// A convex round of a prism with an end on an open plane its moved circle misses
    /// (research 80 `PF119`, #25614): read as [`Side::Round`] at the end lines not `open`;
    /// at an `open` end the cavity is bounded instead by the tube of the wall's radius
    /// about the end's edge, between the opening and the moved circle it touches, so the
    /// cavity runs out through the opening. Only ever moved by the wall.
    Tubed {
        c: [f64; 2],
        r: f64,
        u: [[f64; 2]; 2],
        open: [bool; 2],
    },
    /// A prism's cylinder with its material inside, whose face is the arc of more than a
    /// half turn between two ends on one open plane its moved circle misses or touches (the
    /// pin's opening tubes, `p2::opening_tube` with `refuse_closing_opening`, row `PF1867`):
    /// `u` the unit directions of the ends, counter-clockwise across the wedge the face
    /// leaves out. Moved by the wall `s < 0`, its side is the disc of radius `r + s` and that
    /// wedge, less the tube of the wall's radius about each end's edge: every point of the
    /// cavity is at least the wall from the face, whose nearest point to a point in the wedge
    /// is an end. Only ever moved by the wall.
    Opened {
        c: [f64; 2],
        r: f64,
        u: [[f64; 2]; 2],
    },
}

impl Side {
    /// Whether two sides are one within `tol`.
    fn same(&self, o: &Self, tol: f64) -> bool {
        let near = |a: [f64; 2], b: [f64; 2]| hypot(a[0] - b[0], a[1] - b[1]) <= tol;
        match (*self, *o) {
            (Self::Line { p, n }, Self::Line { p: q, n: m }) => {
                near(n, m) && ((q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1]).abs() <= tol
            }
            (
                Self::Circle { c, r, inside },
                Self::Circle {
                    c: d,
                    r: s,
                    inside: j,
                },
            ) => inside == j && near(c, d) && (r - s).abs() <= tol,
            (Self::Round { c, r, u }, Self::Round { c: d, r: s, u: v }) => {
                near(c, d)
                    && (r - s).abs() <= tol
                    && hypot(u[0][0] - v[0][0], u[0][1] - v[0][1]) <= PARALLEL.sqrt()
                    && hypot(u[1][0] - v[1][0], u[1][1] - v[1][1]) <= PARALLEL.sqrt()
            }
            (
                Self::Tubed { c, r, u, open },
                Self::Tubed {
                    c: d,
                    r: s,
                    u: v,
                    open: o,
                },
            ) => open == o && Self::Round { c, r, u }.same(&Self::Round { c: d, r: s, u: v }, tol),
            (Self::Opened { c, r, u }, Self::Opened { c: d, r: s, u: v }) => {
                Self::Round { c, r, u }.same(&Self::Round { c: d, r: s, u: v }, tol)
            }
            _ => false,
        }
    }
}

/// The plane the body is read in.
struct Reading {
    /// Its frame: the plane's `x, y` are the reading's coordinates; for a revolve, `y` is
    /// the axis and `x` the meridian's outward direction.
    frame: Frame,
    /// Revolved (true) or a prism along the frame's `z` (false).
    revolved: bool,
    /// The angle a revolved body turns, between the planes holding its axis, the frame's
    /// `x` half way; `None` for a full turn.
    turn: Option<f64>,
    /// The sides of the faces in the plane, each with whether its face is open.
    sides: Vec<(Side, bool)>,
    /// The convex rounds among them read by their support lines instead
    /// ([`Side::Round`]): the side's index and its round reading, tried when the circles
    /// alone do not give the body.
    rounds: Vec<(usize, Side)>,
    /// Each face's side as read (a revolved body's only, by face; a round as its circle),
    /// for the lineage of a body built from the plane.
    faces: Vec<(FaceId, Side)>,
    /// A prism's cylinders with their material inside whose faces end at two points in the
    /// plane ([`Side::Opened`]).
    arcs: Vec<Arc>,
    /// A prism's caps along `z`: `(height, open)` for the bottom and the top.
    caps: Option<[(f64, bool); 2]>,
    /// The box every region is clipped to: `[x0, y0, x1, y1]`.
    bounds: [f64; 4],
}

/// A prism's cylinder face with its material inside, ending at two points in the plane.
#[derive(Debug, Clone, Copy)]
struct Arc {
    face: FaceId,
    c: [f64; 2],
    r: f64,
    /// The ends.
    ends: [[f64; 2]; 2],
    /// A point of the face, in the plane.
    mid: [f64; 2],
}

/// How [`by_regions`] finds the cavity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Route {
    /// The closed faces' sides moved by the wall (sharp, research 74 §94). With
    /// `empty_refuses`, an empty cavity is no answer (`None`), so the caller keeps its
    /// refusal: a wall too thick for the body is not the body.
    Sides { empty_refuses: bool },
    /// The section eroded by the wall: the section less every point nearer its boundary
    /// than the wall, for a prism whose open faces are all caps. That is the cavity of the
    /// rounded wall ([`crate::Join::Round`]): its offset faces are the boundary of the
    /// erosion, sharp at convex corners and round of the wall's radius at concave ones.
    Erosion,
}

/// The shell of `body` by the inward wall `t < 0` with `opened` faces open, when the body is
/// the intersection of its faces' sides read in one plane, or by the erosion of a prism's
/// section (module docs); `None` when the route does not prove it.
pub(crate) fn by_regions(
    body: &Brep,
    opened: &std::collections::BTreeSet<FaceId>,
    t: f64,
    route: Route,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    if t >= 0.0 {
        return Ok(None);
    }
    let reading = match route {
        Route::Sides { .. } => revolved(body, opened, t).or_else(|| prism(body, opened, t, false)),
        // Every side face closed: an open one would let the eroded cavity out sideways.
        Route::Erosion => prism(body, opened, t, true).filter(|r| r.sides.iter().all(|s| !s.1)),
    };
    let Some(reading) = reading else {
        return Ok(None);
    };
    let res = body.resolution();
    let tol = res.zone().mm();
    let mut budget = cx.budget();
    let planar = planar_err;
    // The body's section, in the reading's plane.
    let fr = reading.frame;
    let at = if let Some([(lo, _), (hi, _)]) = reading.caps {
        fr.origin() + fr.z().as_vec() * (0.5 * (lo + hi))
    } else {
        fr.origin()
    };
    let Some((p, mut report)) = section_regions(body, &fr, at, reading.bounds, &mut budget, cx)?
    else {
        return Ok(None);
    };
    let cavity = if route == Route::Erosion {
        // A prism's section is its every section, so the body is the section between the
        // caps, and a ball fits in it where a disc fits in the section and the wall between
        // the caps: the cavity is the eroded section between the caps moved in.
        match erode(&p, -t, res, &mut budget, cx) {
            Ok(Some(c)) => c,
            Ok(None) => return Ok(None),
            Err(e) => return planar(e).map_or(Ok(None), Err),
        }
    } else {
        let Some(sides) = proved_sides(&reading, &p, t, res, &mut budget, cx)? else {
            return Ok(None);
        };
        let sides = opened_arcs(&reading, sides, t, tol)?;
        // The cavity: the closed faces' sides moved by the wall.
        match intersect(&sides, reading.bounds, Some(t), res, &mut budget, cx) {
            Ok(c) => c,
            Err(e) => return planar(e).map_or(Ok(None), Err),
        }
    };
    report = report.plus_work(budget.used());
    let (lo, hi) = match reading.caps {
        Some([(lo, open_lo), (hi, open_hi)]) => {
            let m = reading.bounds[2] - reading.bounds[0] + (hi - lo);
            (
                if open_lo { lo - m } else { lo - t },
                if open_hi { hi + m } else { hi + t },
            )
        }
        None => (0.0, 0.0),
    };
    if cavity.is_empty() || (reading.caps.is_some() && lo >= hi - tol) {
        if matches!(
            route,
            Route::Sides {
                empty_refuses: true
            } | Route::Erosion
        ) {
            return Ok(None);
        }
        // With no face open there is no wall left but the cavity's: the body would come back
        // unhollowed, so the shell is refused, as the pin's room test refuses it (`NoRoom`,
        // `shell_wall_room` shows no cavity; PF1699). The room is not measured on this route.
        if opened.is_empty() {
            return Err(OffsetError::NoSolid);
        }
        return Ok(Some(Done::new(
            body.clone(),
            Changes::default(),
            report.kind(),
        )));
    }
    // The sides route proves one piece; the erosion's pieces (a neck closed by the wall)
    // are each taken off.
    if route != Route::Erosion && cavity.len() != 1 {
        return Ok(None);
    }
    // The pieces' solids, united into one cavity (disjoint, so each is a lump of it).
    let mut cut: Option<Brep> = None;
    for piece in &cavity {
        let solid = if reading.revolved {
            // A cavity past a body's ends turns a quarter of the rest further each way, so
            // its own ends stay clear of the body's.
            let turn = reading.turn.map_or(Turn::Full, |w| {
                let half = 0.5 * w + 0.25 * (core::f64::consts::TAU - w);
                Turn::Partial {
                    from: -half,
                    to: half,
                }
            });
            revolve(piece, &fr, turn, cx).map(|m| m.body)
        } else {
            let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
            extrude(piece, &fr, span, cx).map(|m| m.body)
        };
        let Ok(solid) = solid else {
            return Ok(None);
        };
        cut = Some(match cut {
            None => solid,
            Some(prev) => {
                let u =
                    boolean(&prev, &solid, BooleanOp::Union, cx).map_err(OffsetError::Boolean)?;
                report.extend(u.report);
                u.body
            }
        });
    }
    let Some(cut) = cut else {
        return Ok(None);
    };
    let done = boolean(body, &cut, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    Ok(Some(Done::new(
        done.body,
        done.changes,
        report.then(done.report).kind(),
    )))
}

/// Every face of a solid of revolution offset by one distance, read in its meridian plane
/// (research 74 §97, `CO18`, `CO19`): the offset where faces collapse or a cone's apex
/// rounds, which the face-by-face offset refuses; `None` when the route does not prove it,
/// and the caller keeps its refusal.
///
/// A solid of revolution's every meridian section is one section `P` (its two halves are
/// mirror images, which is checked). For [`Join::Round`] the offset is the set of points
/// within the distance of the body outward, and at least it inside inward; the nearest
/// point of the body to a point in a meridian plane lies in that plane, on the same side
/// of the axis, so the 3-D offset is the revolve of `P` dilated (or eroded) in the plane,
/// clipped to the half-plane. Eroding needs the whole `P`, both halves: the axis is no
/// boundary. For [`Join::Extend`] inward, a body proved to be the intersection of its
/// faces' sides (with convex rounds read by their support lines, research 74 §95) has
/// every edge convex, and its extended offset is the intersection of the sides moved
/// by the distance: a face whose side moves past its radius drops out, and its neighbours
/// run on to meet. The faces' lineage is by the plane: an offset face is the
/// [`Origin::Offset`] of every old face whose side, moved by the distance, it lies on; a
/// tube or ball of the round join the offset of the edge circle or vertex it is about.
pub(crate) fn by_section(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(&(_, first)) = asks.first() else {
        return Ok(None);
    };
    let d = first.mm();
    let asked: std::collections::BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
    if !d.is_finite()
        || d == 0.0
        || asks.iter().any(|a| a.1.mm().to_bits() != d.to_bits())
        || asked.len() != asks.len()
        || body.faces().count() != asks.len()
        || body.faces().any(|f| !asked.contains(&f.id()))
    {
        return Ok(None);
    }
    if join == Join::Extend && d > 0.0 {
        return Ok(None);
    }
    let Some(reading) = revolved(body, &std::collections::BTreeSet::new(), d) else {
        // A prism offset inward whole, read in its section (research 80 `OF9`).
        if join == Join::Extend && d < 0.0 {
            return by_prism_section(body, d, cx);
        }
        return Ok(None);
    };
    if reading.turn.is_some() {
        return Ok(None);
    }
    let res = body.resolution();
    let tol = res.zone().mm();
    let mut budget = cx.budget();
    let fr = reading.frame;
    let half = reading.bounds;
    let [_, y0, x1, y1] = half;
    let whole = [-x1, y0, x1, y1];
    let Some((p, mut report)) = section_regions(body, &fr, fr.origin(), whole, &mut budget, cx)?
    else {
        return Ok(None);
    };
    let (Some(right_box), Some(left_box)) = (rect(half, res), rect([-x1, y0, 0.0, y1], res)) else {
        return Ok(None);
    };
    let clipped = |q: &[Region], by: &Region, budget: &mut scx_num::budget::Budget| {
        let refs: Vec<&Region> = q.iter().collect();
        scx_planar::boolean(&refs, &[by], RegionOp::Intersect, res, budget, cx.stop)
            .map(|v| v.into_iter().map(|p| p.region).collect::<Vec<_>>())
    };
    let right = match clipped(&p, &right_box, &mut budget) {
        Ok(r) => r,
        Err(e) => return planar_err(e).map_or(Ok(None), Err),
    };
    // The two halves are mirror images: the body is one section turned.
    let left = match clipped(&p, &left_box, &mut budget) {
        Ok(l) => l,
        Err(e) => return planar_err(e).map_or(Ok(None), Err),
    };
    let Some(mirrored) = left
        .iter()
        .map(|r| mirror(r, res))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    match certified(&right, &mirrored, res, &mut budget, cx) {
        Ok(Some(true)) => {}
        Ok(_) => return Ok(None),
        Err(e) => return planar_err(e).map_or(Ok(None), Err),
    }
    let made = match join {
        Join::Round => {
            // Outward, the nearest point of the body to a point of the half-plane lies in
            // the half-plane, so the right half dilated is the offset as well as the whole:
            // tried when the whole is not decided (two halves grown to touch at the axis,
            // research 74 §99).
            let mut moved = round(&p, d, &right_box, res, &mut budget, cx);
            if d > 0.0 && matches!(moved, Err(e) if planar_err(e).is_none()) {
                moved = round(&right, d, &right_box, res, &mut budget, cx);
            }
            match moved {
                Ok(Some(m)) => m,
                Ok(None) => return Ok(None),
                Err(e) => return planar_err(e).map_or(Ok(None), Err),
            }
        }
        Join::Extend => {
            let Some(sides) = proved_sides(&reading, &right, d, res, &mut budget, cx)? else {
                return Ok(None);
            };
            match intersect(&sides, half, Some(d), res, &mut budget, cx) {
                Ok(c) => c,
                Err(e) => return planar_err(e).map_or(Ok(None), Err),
            }
        }
    };
    report = report.plus_work(budget.used());
    // One solid; an offset that leaves none, or several, keeps the refusal.
    let pieces: Vec<&Region> = made.iter().filter(|r| r.area().abs() > tol * tol).collect();
    let [piece] = pieces.as_slice() else {
        return Ok(None);
    };
    let Ok(turned) = revolve(piece, &fr, Turn::Full, cx) else {
        return Ok(None);
    };
    // Each wall's lineage, by the segment it turns.
    let y = fr.y().as_vec();
    let o = fr.origin();
    let flat = |q: Point3| {
        let v = q - o;
        let h = v.dot(y);
        [(v - y * h).length(), h]
    };
    let mut origins: Vec<(FaceId, Vec<Origin>)> = Vec::new();
    let loops = core::iter::once(piece.outer()).chain(piece.holes());
    for (lp, walls) in loops.zip(&turned.faces.walls) {
        for (seg, wall) in lp.segments().iter().zip(walls) {
            let ids = match wall {
                Wall::OnAxis | Wall::Buried => continue,
                w => w.faces(),
            };
            let from = traced(body, &reading, seg, d, &flat, tol);
            for f in ids {
                origins.push((f, from.clone()));
            }
        }
    }
    let (brep, changes) =
        transplant(body, &turned.body, &origins, cx).map_err(OffsetError::Defect)?;
    Ok(Some(Done::new(brep, changes, report.kind())))
}

/// Every face of a prism offset inward by `d < 0` with [`Join::Extend`], read in its
/// section (research 80 `OF9`): a body proved to be the intersection of its faces' sides
/// (the section's lines and circles, with the two caps) has every edge convex, so its
/// extended offset is the intersection of the sides moved by the distance, the caps moved
/// in too. A hole whose moved circle runs through a moved wall opens it into a notch, which
/// the face-by-face offset refuses as a change of topology. One piece or none; several
/// keep the refusal (`None`). The faces' lineage is by the plane: a wall the offset of the
/// faces whose sides it lies on, each cap of the caps.
fn by_prism_section(
    body: &Brep,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let none = std::collections::BTreeSet::new();
    let Some(reading) = prism(body, &none, d, true) else {
        return Ok(None);
    };
    let Some([(lo, _), (hi, _)]) = reading.caps else {
        return Ok(None);
    };
    let (lo2, hi2) = (lo - d, hi + d);
    let res = body.resolution();
    let tol = res.zone().mm();
    if hi2 <= lo2 + tol {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let fr = reading.frame;
    let at = fr.origin() + fr.z().as_vec() * (0.5 * (lo + hi));
    let Some((p, mut report)) = section_regions(body, &fr, at, reading.bounds, &mut budget, cx)?
    else {
        return Ok(None);
    };
    let Some(sides) = proved_sides(&reading, &p, d, res, &mut budget, cx)? else {
        return Ok(None);
    };
    let made = match intersect(&sides, reading.bounds, Some(d), res, &mut budget, cx) {
        Ok(c) => c,
        Err(e) => return planar_err(e).map_or(Ok(None), Err),
    };
    report = report.plus_work(budget.used());
    let pieces: Vec<&Region> = made.iter().filter(|r| r.area().abs() > tol * tol).collect();
    let [piece] = pieces.as_slice() else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(lo2), Length::from_mm(hi2));
    let Ok(prism_made) = extrude(piece, &fr, span, cx) else {
        return Ok(None);
    };
    // Each wall's lineage by the side it lies on; the caps by height.
    let (x, y, z) = (fr.x().as_vec(), fr.y().as_vec(), fr.z().as_vec());
    let o = fr.origin();
    let flat = |q: Point3| [(q - o).dot(x), (q - o).dot(y)];
    let mut origins: Vec<(FaceId, Vec<Origin>)> = Vec::new();
    let loops = core::iter::once(piece.outer()).chain(piece.holes());
    for (lp, walls) in loops.zip(&prism_made.faces.walls) {
        for (seg, &wall) in lp.segments().iter().zip(walls) {
            origins.push((wall, traced(body, &reading, seg, d, &flat, tol)));
        }
    }
    let cap_of = |h: f64| -> Vec<Origin> {
        body.faces()
            .filter(|f| match f.surface() {
                Surface::Plane(pl) => {
                    parallel(pl.frame().z().as_vec(), z)
                        && ((pl.frame().origin() - o).dot(z) - h).abs() <= tol
                }
                _ => false,
            })
            .map(|f| Origin::Offset(Entity::Face(f.id())))
            .collect()
    };
    origins.push((prism_made.faces.start, cap_of(lo)));
    origins.push((prism_made.faces.end, cap_of(hi)));
    let (brep, changes) =
        transplant(body, &prism_made.body, &origins, cx).map_err(OffsetError::Defect)?;
    Ok(Some(Done::new(brep, changes, report.kind())))
}

/// `r` mirrored across the plane's `y` axis; `None` for a segment other than a line, arc or
/// circle.
fn mirror(r: &Region, res: scx_num::units::Resolution) -> Option<Region> {
    let m = |p: Point2| Point2::new(-p.x, p.y);
    let flip = |s: Sense| match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    };
    let lp = |segs: &[Segment]| {
        segs.iter()
            .map(|s| match *s {
                Segment::Line { start, end } => Some(Segment::line(m(start), m(end))),
                Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } => Some(Segment::arc(m(centre), m(start), m(end), flip(sense))),
                Segment::Circle {
                    centre,
                    radius,
                    seam,
                    sense,
                } => Some(Segment::circle_from(
                    m(centre),
                    radius,
                    // mirrored with the points
                    Vec2::new(-seam.x, seam.y).normalized()?,
                    flip(sense),
                )),
                _ => None,
            })
            .collect::<Option<Vec<_>>>()
    };
    let outer = lp(r.outer().segments())?;
    let holes = r
        .holes()
        .iter()
        .map(|h| lp(h.segments()))
        .collect::<Option<Vec<_>>>()?;
    Region::new(outer, holes, res).ok()
}

/// Where the offset's segment `seg` comes from (the material on its left, as a region's
/// loops run): every old face whose side, moved by `d`, it lies on; else, for an arc of
/// radius `|d|`, the old vertex on the axis or the old edge circle it is about; else
/// nothing.
fn traced(
    body: &Brep,
    reading: &Reading,
    seg: &Segment,
    d: f64,
    flat: &dyn Fn(Point3) -> [f64; 2],
    tol: f64,
) -> Vec<Origin> {
    let side = match *seg {
        Segment::Line { start, end } => {
            let l = hypot(end.x - start.x, end.y - start.y);
            if l <= tol {
                return Vec::new();
            }
            Side::Line {
                p: [start.x, start.y],
                n: [(end.y - start.y) / l, -(end.x - start.x) / l],
            }
        }
        Segment::Arc {
            centre,
            start,
            sense,
            ..
        } => Side::Circle {
            c: [centre.x, centre.y],
            r: hypot(start.x - centre.x, start.y - centre.y),
            inside: sense == Sense::Forward,
        },
        Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } => Side::Circle {
            c: [centre.x, centre.y],
            r: radius,
            inside: sense == Sense::Forward,
        },
        _ => return Vec::new(),
    };
    let moved = |s: Side| match s {
        Side::Line { p, n } => Side::Line {
            p: [p[0] + n[0] * d, p[1] + n[1] * d],
            n,
        },
        Side::Circle { c, r, inside } => Side::Circle {
            c,
            r: if inside { r + d } else { r - d },
            inside,
        },
        Side::Round { c, r, .. } | Side::Tubed { c, r, .. } | Side::Opened { c, r, .. } => {
            Side::Circle {
                c,
                r: r + d,
                inside: true,
            }
        }
    };
    let mut out: Vec<Origin> = reading
        .faces
        .iter()
        .filter(|(_, s)| moved(*s).same(&side, tol))
        .map(|&(f, _)| Origin::Offset(Entity::Face(f)))
        .collect();
    if out.is_empty()
        && let Side::Circle { c, r, .. } = side
        && (r - d.abs()).abs() <= tol
    {
        let at = |q: [f64; 2]| hypot(q[0] - c[0], q[1] - c[1]) <= tol;
        // On the axis a ball about a vertex (a pole), off it a tube about an edge circle.
        if c[0].abs() <= tol {
            out.extend(
                body.vertices()
                    .filter(|v| at(flat(v.point())))
                    .map(|v| Origin::Offset(Entity::Vertex(v.id()))),
            );
        } else {
            out.extend(
                body.edges()
                    .filter(|e| at(flat(e.start().point())) && at(flat(e.end().point())))
                    .map(|e| Origin::Offset(Entity::Edge(e.id()))),
            );
        }
    }
    out
}

/// `made` written over `body`'s records (every old record removed), each new face derived
/// from its origins, so the changes are the lineage.
///
/// # Errors
///
/// A defect: a table full ([`OffsetDefect::Table`]), an origin the draft refuses
/// ([`OffsetDefect::Lineage`]), a record of `made` naming one it does not hold, or the
/// copy not finishing ([`OffsetDefect::Finish`]). `made` is a finished body, so none is
/// expected.
pub(crate) fn transplant(
    body: &Brep,
    made: &Brep,
    origins: &[(FaceId, Vec<Origin>)],
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), OffsetDefect> {
    use std::collections::BTreeMap;
    let dangling = |from: Entity, to: Entity| {
        OffsetDefect::Finish(FinishCause::Structure(StructureCause::Dangling {
            from,
            to,
        }))
    };
    let mut draft = body.edit_empty();
    let mut regions: BTreeMap<RegionId, RegionId> = BTreeMap::new();
    for r in made.regions() {
        let id = if r.is_outside() {
            RegionId::OUTSIDE
        } else {
            draft
                .add_region(r.is_solid())
                .map_err(OffsetDefect::Table)?
        };
        regions.insert(r.id(), id);
    }
    let mut shells: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for s in made.shells() {
        let to = s.region().id();
        let region = *regions
            .get(&to)
            .ok_or_else(|| dangling(Entity::Shell(s.id()), Entity::Region(to)))?;
        let id = draft
            .add_shell(ShellRecord::new(region))
            .map_err(OffsetDefect::Table)?;
        shells.insert(s.id(), id);
    }
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for v in made.vertices() {
        let id = draft
            .add_vertex(v.record().clone())
            .map_err(OffsetDefect::Table)?;
        vertices.insert(v.id(), id);
    }
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for e in made.edges() {
        let mut geom = e.geometry().clone();
        for end in &mut geom.ends {
            *end = *vertices
                .get(end)
                .ok_or_else(|| dangling(Entity::Edge(e.id()), Entity::Vertex(*end)))?;
        }
        edges.insert(e.id(), draft.add_edge(geom).map_err(OffsetDefect::Table)?);
    }
    for f in made.faces() {
        let mut rec = f.record().clone();
        for side in &mut rec.sides {
            *side = *shells
                .get(side)
                .ok_or_else(|| dangling(Entity::Face(f.id()), Entity::Shell(*side)))?;
        }
        for lp in &mut rec.loops {
            for u in &mut lp.uses {
                u.edge = *edges
                    .get(&u.edge)
                    .ok_or_else(|| dangling(Entity::Face(f.id()), Entity::Edge(u.edge)))?;
            }
        }
        let id = draft.add_face(rec).map_err(OffsetDefect::Table)?;
        for (_, from) in origins.iter().filter(|(g, _)| *g == f.id()) {
            for &o in from {
                draft.derive(id, o).map_err(OffsetDefect::Lineage)?;
            }
        }
    }
    draft
        .finish(cx.doc)
        .map_err(|un| OffsetDefect::Finish(un.cause))
}

/// A section's regions and its report ([`section_regions`]).
type Sectioned = (Vec<Region>, Report<NoItems>);

/// The body's section by the plane of `fr`'s `x, y` through `at`, in that plane's
/// coordinates, clipped to `bounds`, with the section's report (its geometry is the result's
/// profile, so what it says stands in the result's, row `PF3482`); `None` when the section or
/// its loops do not read.
fn section_regions(
    body: &Brep,
    fr: &Frame,
    at: Point3,
    bounds: [f64; 4],
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Sectioned>, OffsetError> {
    let res = body.resolution();
    let (x, y, z) = (fr.x().as_vec(), fr.y().as_vec(), fr.z().as_vec());
    let Some(cut_frame) = Frame::new(at, z, x) else {
        return Ok(None);
    };
    let Ok(cut) = section(body, &Surface::Plane(Plane::new(cut_frame)), cx) else {
        return Ok(None);
    };
    let report = cut.report;
    let mut regions = Vec::new();
    for face in cut.body.faces() {
        let Some(mut loops) = plane_loops_reading(face, at, x, y, Some(res.zone().mm())) else {
            return Ok(None);
        };
        if loops.is_empty() {
            continue;
        }
        let outer = loops.remove(0);
        let Ok(r) = Region::new(outer, loops, res) else {
            return Ok(None);
        };
        regions.push(r);
    }
    let Some(frame_box) = rect(bounds, res) else {
        return Ok(None);
    };
    let refs: Vec<&Region> = regions.iter().collect();
    match scx_planar::boolean(
        &refs,
        &[&frame_box],
        RegionOp::Intersect,
        res,
        budget,
        cx.stop,
    ) {
        Ok(p) => Ok(Some((p.into_iter().map(|p| p.region).collect(), report))),
        Err(e) => planar_err(e).map_or(Ok(None), Err),
    }
}

/// A planar Boolean's refusal as the route's: a stop or the budget stands, any other is no
/// answer (`None`).
/// `p` dilated (`d > 0`) or eroded by `|d|` in the plane, clipped to the right half-plane
/// `right_box` unless it lies there already (by [`right_of_axis`], so a section grown just
/// to touch the axis needs no tangent clip); `None` for a segment [`near`] has no band for.
fn round(
    p: &[Region],
    d: f64,
    right_box: &Region,
    res: scx_num::units::Resolution,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Region>>, RegionBooleanError> {
    let Some(near) = near(p, d.abs(), res) else {
        return Ok(None);
    };
    let (pr, nr): (Vec<&Region>, Vec<&Region>) = (p.iter().collect(), near.iter().collect());
    let op = if d > 0.0 {
        RegionOp::Union
    } else {
        RegionOp::Subtract
    };
    let m: Vec<Region> = scx_planar::boolean(&pr, &nr, op, res, budget, cx.stop)?
        .into_iter()
        .map(|p| p.region)
        .collect();
    let tol = res.zone().mm();
    if m.iter().all(|r| right_of_axis(r, tol)) {
        return Ok(Some(m));
    }
    let refs: Vec<&Region> = m.iter().collect();
    Ok(Some(
        scx_planar::boolean(
            &refs,
            &[right_box],
            RegionOp::Intersect,
            res,
            budget,
            cx.stop,
        )?
        .into_iter()
        .map(|p| p.region)
        .collect(),
    ))
}

/// Whether `r` lies at `x >= -tol`, by a lower bound of each outer segment's `x` (an arc's
/// whole circle); `false` for an ellipse or cubic.
fn right_of_axis(r: &Region, tol: f64) -> bool {
    r.outer().segments().iter().all(|s| match *s {
        Segment::Line { start, end } => start.x.min(end.x) >= -tol,
        Segment::Arc {
            centre, start, end, ..
        } => centre.x - 0.5 * (centre.distance(start) + centre.distance(end)) >= -tol,
        Segment::Circle { centre, radius, .. } => centre.x - radius >= -tol,
        _ => false,
    })
}

fn planar_err(e: RegionBooleanError) -> Option<OffsetError> {
    match e {
        RegionBooleanError::Stopped => Some(OffsetError::Stopped),
        RegionBooleanError::Exhausted(_) => Some(OffsetError::Exhausted),
        _ => None,
    }
}

/// The reading's sides when their intersection is proved to be the section `p`: with the
/// circles as read, else with the convex rounds by their support lines (module docs);
/// `None` when neither is.
///
/// A round ending on an open face is read so only where the wall `t` collapses it
/// (`r + t <= 0`): its end line on the open face is then the open face's side, dropped from
/// the cavity as that face's is, and its other end line moves with the wall (research 80
/// `OF8`). A prism's round the wall leaves standing whose moved circle misses the open
/// plane it ends on is read with a tube at that end ([`Side::Tubed`], research 80 `PF119`,
/// #25614). Any other round the wall leaves standing there would close the cavity across
/// the opening, and gives `None`.
fn proved_sides(
    reading: &Reading,
    p: &[Region],
    t: f64,
    res: scx_num::units::Resolution,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<(Side, bool)>>, OffsetError> {
    let tol = res.zone().mm();
    let mut sides = reading.sides.clone();
    for attempt in 0..2 {
        if attempt == 1 {
            if reading.rounds.is_empty()
                || reading.rounds.iter().any(|&(_, round)| {
                    let Side::Round { r, .. } = round else {
                        return false;
                    };
                    !open_ends(round, &reading.sides, tol).is_empty()
                        && r + t > tol
                        && (reading.revolved || tubes(round, &reading.sides, t, tol).is_none())
                })
            {
                break;
            }
            for &(i, round) in &reading.rounds {
                if let Some(side) = sides.get_mut(i) {
                    side.0 = round;
                }
            }
        }
        let q = match intersect(&sides, reading.bounds, None, res, budget, cx) {
            Ok(q) => q,
            Err(e) => match planar_err(e) {
                Some(e) => return Err(e),
                None => continue,
            },
        };
        match certified(p, &q, res, budget, cx) {
            Ok(Some(true)) if attempt == 1 => return Ok(Some(opened_rounds(sides, t, tol))),
            Ok(Some(true)) => return Ok(Some(sides)),
            Ok(_) => {}
            Err(e) => return planar_err(e).map_or(Ok(None), Err),
        }
    }
    Ok(None)
}

/// The proved sides with each prism cylinder whose face's two ends lie on one open plane its
/// moved circle misses or touches read as [`Side::Opened`] (row `PF1867`, the pin's
/// `p2::opening_tube`): the cavity runs out through the opening between the tubes about the
/// ends' edges. The face must be the arc of more than a half turn (its point outside the
/// wedge between the ends); a shorter one is a round's ([`tubes`]).
///
/// # Errors
///
/// [`OffsetError::FaceCloses`] where the two tubes meet across the opening: the wall is at
/// least half the opening's width, the distance between the ends (the pin's
/// `refuse_closing_opening`, which compares the original rails before either is moved).
fn opened_arcs(
    reading: &Reading,
    mut sides: Vec<(Side, bool)>,
    t: f64,
    tol: f64,
) -> Result<Vec<(Side, bool)>, OffsetError> {
    if reading.revolved {
        return Ok(sides);
    }
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    for arc in &reading.arcs {
        let circle = Side::Circle {
            c: arc.c,
            r: arc.r,
            inside: true,
        };
        let Some(i) = sides
            .iter()
            .position(|(s, open)| !open && s.same(&circle, tol))
        else {
            continue;
        };
        // The open plane both ends lie on, the centre on its material side.
        let on = |q: [f64; 2], p: [f64; 2], n: [f64; 2]| {
            ((q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1]).abs() <= tol
        };
        let Some((line_p, line_n)) = sides.iter().find_map(|&(s, open)| match s {
            Side::Line { p, n } if open && arc.ends.iter().all(|&q| on(q, p, n)) => Some((p, n)),
            _ => None,
        }) else {
            continue;
        };
        let h = (line_p[0] - arc.c[0]) * line_n[0] + (line_p[1] - arc.c[1]) * line_n[1];
        let moved = arc.r + t;
        if h < moved - tol {
            // the moved circle crosses the plane: the sharp wall meets the opening
            continue;
        }
        let dir = |q: [f64; 2]| {
            let (dx, dy) = (q[0] - arc.c[0], q[1] - arc.c[1]);
            let l = hypot(dx, dy);
            [dx / l, dy / l]
        };
        let (a, b) = (dir(arc.ends[0]), dir(arc.ends[1]));
        let [a, b] = if cross(a, b) > 0.0 { [a, b] } else { [b, a] };
        let m = [arc.mid[0] - arc.c[0], arc.mid[1] - arc.c[1]];
        if cross(a, b) <= PARALLEL || (cross(a, m) >= 0.0 && cross(m, b) >= 0.0) {
            // the face is the shorter arc, or the ends are opposite
            continue;
        }
        let [e0, e1] = arc.ends;
        let largest = 0.5 * hypot(e1[0] - e0[0], e1[1] - e0[1]);
        if -t >= largest - tol {
            let line = Side::Line {
                p: line_p,
                n: line_n,
            };
            let face = reading
                .faces
                .iter()
                .find(|(_, s)| s.same(&line, tol))
                .map(|&(f, _)| f);
            if let Some(face) = face {
                return Err(OffsetError::FaceCloses {
                    face,
                    beside: [arc.face, arc.face],
                    largest: Length::from_mm(largest),
                });
            }
        }
        if let Some(side) = sides.get_mut(i) {
            side.0 = Side::Opened {
                c: arc.c,
                r: arc.r,
                u: [a, b],
            };
        }
    }
    Ok(sides)
}

/// The ends of the round `round` (indices into its `u`) that lie on an open face's side.
fn open_ends(round: Side, sides: &[(Side, bool)], tol: f64) -> Vec<usize> {
    let Side::Round { c, r, u } = round else {
        return Vec::new();
    };
    (0..2)
        .filter(|&k| {
            let e = if k == 0 { u[0] } else { u[1] };
            let q = [c[0] + r * e[0], c[1] + r * e[1]];
            sides.iter().filter(|s| s.1).any(|&(side, _)| match side {
                Side::Line { p, n } => ((q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1]).abs() <= tol,
                Side::Circle { c, r, .. }
                | Side::Round { c, r, .. }
                | Side::Tubed { c, r, .. }
                | Side::Opened { c, r, .. } => (hypot(q[0] - c[0], q[1] - c[1]) - r).abs() <= tol,
            })
        })
        .collect()
}

/// The ends of a prism's round `round` that a tube closes at the wall `t < 0`: each end
/// on an open face lies on an open plane whose distance from the centre is more than the
/// moved radius `r + t > 0`, so the moved circle misses it (research 80 `PF119`, #25614);
/// `None` when an end on an open face is not so.
///
/// The tube is the pin's: the cavity's wall by the open end is the cylinder of the wall's
/// radius about the end's edge, from the opening to the line through the centre and the
/// end, where it touches the moved circle (their radii add to `r`). Every point between
/// the opening and that line is then the wall away from the edge, and the round's other
/// points the wall from the round.
fn tubes(round: Side, sides: &[(Side, bool)], t: f64, tol: f64) -> Option<[bool; 2]> {
    let Side::Round { c, r, u } = round else {
        return None;
    };
    let ends = open_ends(round, sides, tol);
    let mut open = [false; 2];
    for &k in &ends {
        let e = if k == 0 { u[0] } else { u[1] };
        let q = [c[0] + r * e[0], c[1] + r * e[1]];
        let missed = sides.iter().filter(|s| s.1).any(|&(side, _)| match side {
            Side::Line { p, n } => {
                ((q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1]).abs() <= tol
                    && (p[0] - c[0]) * n[0] + (p[1] - c[1]) * n[1] > r + t + tol
            }
            _ => false,
        });
        if !missed {
            return None;
        }
        if let Some(o) = open.get_mut(k) {
            *o = true;
        }
    }
    Some(open)
}

/// The proved sides with each round that ends on an open face read for the wall `t`: one
/// the wall collapses ([`proved_sides`]) as its other end line, or as open where both ends
/// are (the cavity drops an open face's side, and the round's line there with it); one the
/// wall leaves standing with a tube at each open end ([`tubes`], [`Side::Tubed`]).
fn opened_rounds(sides: Vec<(Side, bool)>, t: f64, tol: f64) -> Vec<(Side, bool)> {
    let all = sides.clone();
    sides
        .into_iter()
        .map(|(side, open)| {
            let Side::Round { c, r, u } = side else {
                return (side, open);
            };
            if r + t > tol
                && let Some(ends) = tubes(side, &all, t, tol)
                && ends.contains(&true)
            {
                return (
                    Side::Tubed {
                        c,
                        r,
                        u,
                        open: ends,
                    },
                    open,
                );
            }
            match open_ends(side, &all, tol).as_slice() {
                [] => (side, open),
                [k] => {
                    let e = if *k == 0 { u[1] } else { u[0] };
                    let line = Side::Line {
                        p: [c[0] + r * e[0], c[1] + r * e[1]],
                        n: e,
                    };
                    (line, open)
                }
                _ => (side, true),
            }
        })
        .collect()
}

/// Whether the regions `p` and `q` are one: both differences empty to the area `tol²`.
fn certified(
    p: &[Region],
    q: &[Region],
    res: scx_num::units::Resolution,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, RegionBooleanError> {
    let tol = res.zone().mm();
    let pr: Vec<&Region> = p.iter().collect();
    let qr: Vec<&Region> = q.iter().collect();
    for (a, b) in [(&pr, &qr), (&qr, &pr)] {
        match scx_planar::boolean(a, b, RegionOp::Subtract, res, budget, cx.stop) {
            Ok(left) if left.iter().all(|l| l.region.area().abs() <= tol * tol) => {}
            Ok(_) => return Ok(Some(false)),
            Err(RegionBooleanError::Stopped) => return Err(RegionBooleanError::Stopped),
            Err(RegionBooleanError::Exhausted(x)) => {
                return Err(RegionBooleanError::Exhausted(x));
            }
            Err(_) => return Ok(None),
        }
    }
    Ok(Some(true))
}

/// The points within `s > 0` of the boundary of `p`, as the union of a band about every
/// segment (a rectangle about a line, an annular sector about an arc, an annulus about a
/// circle) and a disc at every joint. `None` for a segment of another kind.
fn near(p: &[Region], s: f64, res: scx_num::units::Resolution) -> Option<Vec<Region>> {
    let tol = res.zone().mm();
    let pt = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let mut near: Vec<Region> = Vec::new();
    for region in p {
        for lp in core::iter::once(region.outer()).chain(region.holes()) {
            for seg in lp.segments() {
                let band = match *seg {
                    Segment::Line { start, end } => {
                        let (a, b) = ([start.x, start.y], [end.x, end.y]);
                        let l = hypot(b[0] - a[0], b[1] - a[1]);
                        if l <= tol {
                            continue;
                        }
                        let n = [-(b[1] - a[1]) / l * s, (b[0] - a[0]) / l * s];
                        let pts = [
                            [a[0] + n[0], a[1] + n[1]],
                            [b[0] + n[0], b[1] + n[1]],
                            [b[0] - n[0], b[1] - n[1]],
                            [a[0] - n[0], a[1] - n[1]],
                        ];
                        Region::new(ring(&pts), Vec::new(), res)
                    }
                    Segment::Arc {
                        centre,
                        start,
                        end,
                        sense,
                    } => {
                        let c = [centre.x, centre.y];
                        let r = hypot(start.x - c[0], start.y - c[1]);
                        let ua = [(start.x - c[0]) / r, (start.y - c[1]) / r];
                        let ub = [(end.x - c[0]) / r, (end.y - c[1]) / r];
                        let on = |u: [f64; 2], k: f64| pt([c[0] + u[0] * k, c[1] + u[1] * k]);
                        let back = match sense {
                            Sense::Forward => Sense::Reversed,
                            Sense::Reversed => Sense::Forward,
                        };
                        let (ro, ri) = (r + s, r - s);
                        let outer = Segment::arc(centre, on(ua, ro), on(ub, ro), sense);
                        let segs = if ri > tol {
                            vec![
                                outer,
                                Segment::line(on(ub, ro), on(ub, ri)),
                                Segment::arc(centre, on(ub, ri), on(ua, ri), back),
                                Segment::line(on(ua, ri), on(ua, ro)),
                            ]
                        } else {
                            vec![
                                outer,
                                Segment::line(on(ub, ro), centre),
                                Segment::line(centre, on(ua, ro)),
                            ]
                        };
                        Region::new(segs, Vec::new(), res)
                    }
                    Segment::Circle {
                        centre,
                        radius,
                        seam,
                        ..
                    } => {
                        let ro = Segment::circle_from(centre, radius + s, seam, Sense::Forward);
                        let holes = if radius - s > tol {
                            vec![vec![Segment::circle_from(
                                centre,
                                radius - s,
                                seam,
                                Sense::Forward,
                            )]]
                        } else {
                            Vec::new()
                        };
                        Region::new(vec![ro], holes, res)
                    }
                    _ => return None,
                };
                let band = band.ok()?;
                near.push(band);
                if let Segment::Line { start, .. } | Segment::Arc { start, .. } = *seg {
                    let Ok(disc) = Region::new(
                        vec![Segment::circle(start, s, Sense::Forward)],
                        Vec::new(),
                        res,
                    ) else {
                        return None;
                    };
                    near.push(disc);
                }
            }
        }
    }
    Some(near)
}

/// The section `p` eroded by `s > 0`: `p` less the points within `s` of its boundary
/// ([`near`]). `None` for a segment of another kind.
fn erode(
    p: &[Region],
    s: f64,
    res: scx_num::units::Resolution,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Region>>, RegionBooleanError> {
    let tol = res.zone().mm();
    let Some(near) = near(p, s, res) else {
        return Ok(None);
    };
    let pr: Vec<&Region> = p.iter().collect();
    let nr: Vec<&Region> = near.iter().collect();
    let left = scx_planar::boolean(&pr, &nr, RegionOp::Subtract, res, budget, cx.stop)?;
    Ok(Some(
        left.into_iter()
            .map(|l| l.region)
            .filter(|r| r.area().abs() > tol * tol)
            .collect(),
    ))
}

/// The intersection of the faces' sides in the box: every face's at offset zero
/// (`wall: None`), or the closed faces' moved by the wall (`Some(t)`).
fn intersect(
    sides: &[(Side, bool)],
    bounds: [f64; 4],
    wall: Option<f64>,
    res: scx_num::units::Resolution,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Region>, RegionBooleanError> {
    let tol = res.zone().mm();
    let s = wall.unwrap_or(0.0);
    let kept = sides
        .iter()
        .filter(|(_, open)| wall.is_none() || !open)
        .map(|(side, _)| *side);
    // The lines clip the box exactly; the circles go through the planar Boolean.
    let [x0, y0, x1, y1] = bounds;
    let mut poly = vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let mut circles = Vec::new();
    let mut wedges = Vec::new();
    let mut tubes: Vec<([f64; 2], f64)> = Vec::new();
    let mut opened: Vec<([f64; 2], f64, [[f64; 2]; 2])> = Vec::new();
    for side in kept {
        match side {
            Side::Line { p, n } => {
                poly = clip(&poly, p, n, s, tol);
                if poly.len() < 3 {
                    return Ok(Vec::new());
                }
            }
            Side::Circle { c, r, inside } => {
                let r = if inside { r + s } else { r - s };
                if r <= tol {
                    if inside {
                        return Ok(Vec::new());
                    }
                    continue;
                }
                circles.push((c, r, inside));
            }
            Side::Round { c, r, u } => {
                // Each support line moves with the wall: the ends' lines clip, and inside
                // the wedge the disc of the moved radius bounds. A radius gone to zero or
                // past it leaves the ends' lines alone: within a half turn every support
                // line between them is then implied by theirs.
                let r = r + s;
                for e in u {
                    poly = clip(&poly, c, e, r, tol);
                    if poly.len() < 3 {
                        return Ok(Vec::new());
                    }
                }
                if r > tol {
                    wedges.push((c, r, u));
                }
            }
            Side::Tubed { c, r, u, open } => {
                // A round with a tube at each open end: the closed ends' lines clip, the
                // wedge outside the moved disc is off, and so is the tube's disc of the
                // wall's radius about each open end (inside the wedge it lies outside the
                // moved disc, the radii adding to `r`).
                let moved = r + s;
                for (e, o) in u.into_iter().zip(open) {
                    if o {
                        tubes.push(([c[0] + r * e[0], c[1] + r * e[1]], -s));
                    } else {
                        poly = clip(&poly, c, e, moved, tol);
                        if poly.len() < 3 {
                            return Ok(Vec::new());
                        }
                    }
                }
                if moved > tol {
                    wedges.push((c, moved, u));
                }
            }
            Side::Opened { c, r, u } => {
                // The disc of the moved radius and the wedge the face leaves out, less the
                // tube of the wall's radius about each end.
                for e in u {
                    tubes.push(([c[0] + r * e[0], c[1] + r * e[1]], -s));
                }
                opened.push((c, r + s, u));
            }
        }
    }
    let segs = ring;
    let Ok(start) = Region::new(segs(&poly), Vec::new(), res) else {
        return Err(RegionBooleanError::Undecided);
    };
    let mut acc = vec![start];
    for (c, r, inside) in circles {
        let circle = vec![Segment::circle(Point2::new(c[0], c[1]), r, Sense::Forward)];
        let region = if inside {
            Region::new(circle, Vec::new(), res)
        } else {
            Region::new(
                segs(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]),
                vec![circle],
                res,
            )
        }
        .map_err(|_| RegionBooleanError::Undecided)?;
        let refs: Vec<&Region> = acc.iter().collect();
        acc = scx_planar::boolean(&refs, &[&region], RegionOp::Intersect, res, budget, cx.stop)?
            .into_iter()
            .map(|p| p.region)
            .collect();
        if acc.is_empty() {
            break;
        }
    }
    // A round's wedge outside its disc is off the side.
    let far = 4.0 * hypot(x1 - x0, y1 - y0);
    for (c, r, [a, b]) in wedges {
        if acc.is_empty() {
            break;
        }
        let m = [a[0] + b[0], a[1] + b[1]];
        let lm = hypot(m[0], m[1]);
        let cos_half = lm / 2.0;
        if cos_half <= PARALLEL {
            return Err(RegionBooleanError::Undecided);
        }
        let on = |u: [f64; 2], k: f64| Point2::new(c[0] + u[0] * k, c[1] + u[1] * k);
        let mid = [m[0] / lm, m[1] / lm];
        let outside = vec![
            Segment::line(on(a, r), on(a, far)),
            Segment::line(on(a, far), on(mid, far / cos_half)),
            Segment::line(on(mid, far / cos_half), on(b, far)),
            Segment::line(on(b, far), on(b, r)),
            Segment::arc(Point2::new(c[0], c[1]), on(b, r), on(a, r), Sense::Reversed),
        ];
        let region =
            Region::new(outside, Vec::new(), res).map_err(|_| RegionBooleanError::Undecided)?;
        let refs: Vec<&Region> = acc.iter().collect();
        acc = scx_planar::boolean(&refs, &[&region], RegionOp::Subtract, res, budget, cx.stop)?
            .into_iter()
            .map(|p| p.region)
            .collect();
    }
    for (c, r, [a, b]) in opened {
        if acc.is_empty() {
            break;
        }
        let m = [a[0] + b[0], a[1] + b[1]];
        let lm = hypot(m[0], m[1]);
        let cos_half = lm / 2.0;
        if cos_half <= PARALLEL {
            return Err(RegionBooleanError::Undecided);
        }
        let on = |u: [f64; 2], k: f64| Point2::new(c[0] + u[0] * k, c[1] + u[1] * k);
        let mid = [m[0] / lm, m[1] / lm];
        let wedge = Region::new(
            vec![
                Segment::line(on(a, 0.0), on(a, far)),
                Segment::line(on(a, far), on(mid, far / cos_half)),
                Segment::line(on(mid, far / cos_half), on(b, far)),
                Segment::line(on(b, far), on(b, 0.0)),
            ],
            Vec::new(),
            res,
        )
        .map_err(|_| RegionBooleanError::Undecided)?;
        let side = if r > tol {
            let disc = Region::new(
                vec![Segment::circle(Point2::new(c[0], c[1]), r, Sense::Forward)],
                Vec::new(),
                res,
            )
            .map_err(|_| RegionBooleanError::Undecided)?;
            scx_planar::boolean(&[&wedge], &[&disc], RegionOp::Union, res, budget, cx.stop)?
                .into_iter()
                .map(|p| p.region)
                .collect()
        } else {
            vec![wedge]
        };
        let refs: Vec<&Region> = acc.iter().collect();
        let by: Vec<&Region> = side.iter().collect();
        acc = scx_planar::boolean(&refs, &by, RegionOp::Intersect, res, budget, cx.stop)?
            .into_iter()
            .map(|p| p.region)
            .collect();
    }
    for (e, w) in tubes {
        if acc.is_empty() || w <= tol {
            break;
        }
        let disc = Region::new(
            vec![Segment::circle(Point2::new(e[0], e[1]), w, Sense::Forward)],
            Vec::new(),
            res,
        )
        .map_err(|_| RegionBooleanError::Undecided)?;
        let refs: Vec<&Region> = acc.iter().collect();
        acc = scx_planar::boolean(&refs, &[&disc], RegionOp::Subtract, res, budget, cx.stop)?
            .into_iter()
            .map(|p| p.region)
            .collect();
    }
    Ok(acc)
}

/// The convex polygon `poly` less the side of the line through `p` (unit normal `n`) past
/// `s`: the points with `(q - p) . n <= s` kept (Sutherland-Hodgman), points closer than
/// `tol` merged.
fn clip(poly: &[[f64; 2]], p: [f64; 2], n: [f64; 2], s: f64, tol: f64) -> Vec<[f64; 2]> {
    let d = |q: [f64; 2]| (q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1] - s;
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(poly.len() + 1);
    let push = |q: [f64; 2], out: &mut Vec<[f64; 2]>| {
        if out
            .last()
            .is_none_or(|l| hypot(l[0] - q[0], l[1] - q[1]) > tol)
        {
            out.push(q);
        }
    };
    for (&a, &b) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (da, db) = (d(a), d(b));
        if da <= 0.0 {
            push(a, &mut out);
        }
        if (da < 0.0 && db > 0.0) || (da > 0.0 && db < 0.0) {
            let k = da / (da - db);
            push(
                [a[0] + k * (b[0] - a[0]), a[1] + k * (b[1] - a[1])],
                &mut out,
            );
        }
    }
    while out.len() > 1
        && out
            .first()
            .zip(out.last())
            .is_some_and(|(f, l)| hypot(f[0] - l[0], f[1] - l[1]) <= tol)
    {
        out.pop();
    }
    out
}

/// The box `[x0, y0, x1, y1]` as a region.
fn rect(b: [f64; 4], res: scx_num::units::Resolution) -> Option<Region> {
    let [x0, y0, x1, y1] = b;
    let pts = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    Region::new(ring(&pts), Vec::new(), res).ok()
}

/// The closed polygon through `pts` as line segments.
fn ring(pts: &[[f64; 2]]) -> Vec<Segment> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

/// A face's point and the unit normal pointing away from its material, at the middle of
/// its box in uv.
pub(crate) fn outward(face: Face<'_>) -> Option<(Point3, Vec3)> {
    let b = face.uv_box()?;
    let uv = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
    let s = face.surface();
    let n = s.normal(uv, [Approach::Above; 2])?.as_vec();
    let front = face.shell(FaceSide::Front).region().is_solid();
    Some((s.point(uv), if front { -n } else { n }))
}

/// Whether `v` is parallel to the unit `a`.
fn parallel(v: Vec3, a: Vec3) -> bool {
    v.cross(a).length() <= PARALLEL * v.length().max(1.0)
}

/// A convex round's reading by its support lines ([`Side::Round`]): the circle about `c` of
/// radius `r` between the face's two ends in the plane (its vertices there, by `flat`, and
/// the `pole` for a cap reaching the axis), less than a half turn apart, and in a
/// meridian plane each end's direction pointing away from the axis or along it, so the
/// side holds for the section's mirror across the axis too; `None` otherwise. The arc between the ends is the shorter
/// one; the certificate settles whether that is the face.
fn round_side(
    face: Face<'_>,
    c: [f64; 2],
    r: f64,
    flat: &dyn Fn(Point3) -> [f64; 2],
    pole: Option<[f64; 2]>,
    meridian: bool,
    tol: f64,
) -> Option<Side> {
    let mut ends: Vec<[f64; 2]> = Vec::new();
    let add = |q: [f64; 2], ends: &mut Vec<[f64; 2]>| {
        if !ends.iter().any(|e| hypot(e[0] - q[0], e[1] - q[1]) <= tol) {
            ends.push(q);
        }
    };
    for lp in face.loops() {
        for u in lp.uses() {
            add(flat(u.start().point()), &mut ends);
        }
    }
    if ends.len() == 1 {
        add(pole?, &mut ends);
    }
    let [a, b] = ends.as_slice() else {
        return None;
    };
    let dir = |e: &[f64; 2]| {
        let (dx, dy) = (e[0] - c[0], e[1] - c[1]);
        let l = hypot(dx, dy);
        ((l - r).abs() <= tol && (!meridian || dx >= -PARALLEL * l)).then(|| [dx / l, dy / l])
    };
    let (ua, ub) = (dir(a)?, dir(b)?);
    let turn = atan2(ua[0] * ub[1] - ua[1] * ub[0], ua[0] * ub[0] + ua[1] * ub[1]);
    if turn.abs() <= PARALLEL || turn.abs() >= core::f64::consts::PI - 1.0e-6 {
        return None;
    }
    Some(Side::Round {
        c,
        r,
        u: if turn > 0.0 { [ua, ub] } else { [ub, ua] },
    })
}

/// Adds a face's side, and its round reading if it has one, to a reading's `sides` and
/// `rounds`.
fn add_side(
    sides: &mut Vec<(Side, bool)>,
    rounds: &mut Vec<(usize, Side)>,
    side: Side,
    open: bool,
    round: Option<Side>,
    tol: f64,
) {
    let at = if let Some(i) = sides.iter().position(|(s, _)| s.same(&side, tol)) {
        // One side from an open and a closed face: the cavity's side is the closed one's.
        if let Some(seen) = sides.get_mut(i) {
            seen.1 &= open;
        }
        i
    } else {
        sides.push((side, open));
        sides.len() - 1
    };
    if let Some(round) = round {
        // Two faces on one circle read as two rounds: neither alone is the side.
        match rounds.iter().position(|&(i, _)| i == at) {
            Some(k) if !rounds.get(k).is_some_and(|r| r.1.same(&round, tol)) => {
                rounds.retain(|&(i, _)| i != at);
            }
            Some(_) => {}
            None => rounds.push((at, round)),
        }
    }
}

/// A procedural revolution whose generator is a circular arc in a plane holding the axis (an
/// arc turned about a line in its plane: a barrel's side, a spindle torus's part), `None` for
/// any other surface: the generator as NURBS (exact for a conic) proved a circular arc within
/// `tol` ([`scx_curve::Curve::as_arc`], the pin's `create_analytic_curve` read-back).
fn arc_revolution(s: &Surface, tol: f64) -> Option<ArcRevolution> {
    let Surface::Procedural(p) = s else {
        return None;
    };
    let scx_surface::Definition::Revolution(r) = p.definition() else {
        return None;
    };
    let n = r.generator_nurbs()?;
    let domain = n.domain();
    let curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(n));
    let (circle, _) = curve.as_arc(domain, tol)?;
    let (o, axis) = (r.origin(), r.axis().as_vec());
    let fr = circle.frame();
    let (centre, plane) = (fr.origin(), fr.z().as_vec());
    let radius = circle.radius().mm();
    // the circle's plane holds the axis
    if plane.dot(axis).abs() > PARALLEL || plane.dot(centre - o).abs() > tol {
        return None;
    }
    // the generator's half-plane: its radial direction at a point of it
    let g = curve.point(0.5 * (domain.min() + domain.max())) - o;
    let radial = (g - axis * g.dot(axis)).normalized()?;
    Some(ArcRevolution {
        origin: o,
        axis,
        centre,
        rho: (centre - o).dot(radial.as_vec()),
        radius,
    })
}

/// A revolution of a circular arc ([`arc_revolution`]).
struct ArcRevolution {
    /// A point of the axis.
    origin: Point3,
    /// The axis's unit direction.
    axis: Vec3,
    /// The circle's centre.
    centre: Point3,
    /// The centre's distance from the axis in the generator's half-plane, negative past the
    /// axis.
    rho: f64,
    /// The circle's radius.
    radius: f64,
}

/// The reading of a body of revolution (module docs), or `None`.
fn revolved(body: &Brep, opened: &std::collections::BTreeSet<FaceId>, t: f64) -> Option<Reading> {
    let tol = body.resolution().zone().mm();
    // The axis: a cylinder's, cone's or torus's, else a sphere's centre across a plane.
    let mut axis: Option<(Point3, Vec3)> = None;
    for f in body.faces() {
        let fr = match f.surface() {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            Surface::Torus(c) => c.frame(),
            s => {
                if let Some(arc) = arc_revolution(s, tol) {
                    axis = Some((arc.origin, arc.axis));
                    break;
                }
                continue;
            }
        };
        axis = Some((fr.origin(), fr.z().as_vec()));
        break;
    }
    if axis.is_none() {
        let centre = body.faces().find_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(s.frame().origin()),
            _ => None,
        })?;
        let dir = body.faces().find_map(|f| match f.surface() {
            Surface::Plane(p) => Some(p.frame().z().as_vec()),
            _ => None,
        })?;
        axis = Some((centre, dir));
    }
    let (o, a) = axis?;
    let off = |p: Point3| {
        let v = p - o;
        (v - a * v.dot(a)).length()
    };
    // Each face on the axis; planes holding it are open and give the body's turn.
    let mut ends: Vec<(Vec3, bool)> = Vec::new();
    for f in body.faces() {
        let ok = match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                if parallel(n, a) {
                    true
                } else if n.dot(a).abs() <= PARALLEL && off(p.frame().origin()) <= tol {
                    if !opened.contains(&f.id()) {
                        return None;
                    }
                    let (q, out) = outward(f)?;
                    let v = q - o;
                    let u = (v - a * v.dot(a)).normalized()?.as_vec();
                    // Material at increasing angle about the axis, or decreasing.
                    ends.push((u, (-out).dot(a.cross(u)) > 0.0));
                    continue;
                } else {
                    false
                }
            }
            Surface::Cylinder(c) => {
                parallel(c.frame().z().as_vec(), a) && off(c.frame().origin()) <= tol
            }
            Surface::Cone(c) => {
                parallel(c.frame().z().as_vec(), a) && off(c.frame().origin()) <= tol
            }
            Surface::Torus(c) => {
                parallel(c.frame().z().as_vec(), a) && off(c.frame().origin()) <= tol
            }
            Surface::Sphere(s) => off(s.frame().origin()) <= tol,
            s => arc_revolution(s, tol)
                .is_some_and(|arc| parallel(arc.axis, a) && off(arc.origin) <= tol),
        };
        if !ok {
            return None;
        }
    }
    // The meridian: half way round the body's turn, or any.
    let (hint, turn) = if let Some(&(u0, _)) = ends.first() {
        let w0 = a.cross(u0);
        let angle = |u: Vec3| atan2(u.dot(w0), u.dot(u0)).rem_euclid(core::f64::consts::TAU);
        let mut starts: Vec<f64> = ends.iter().filter(|e| e.1).map(|e| angle(e.0)).collect();
        let mut stops: Vec<f64> = ends.iter().filter(|e| !e.1).map(|e| angle(e.0)).collect();
        let dedup = |v: &mut Vec<f64>| {
            v.sort_by(f64::total_cmp);
            v.dedup_by(|x, y| (*x - *y).abs() <= 1.0e-9);
        };
        dedup(&mut starts);
        dedup(&mut stops);
        let ([from], [to]) = (starts.as_slice(), stops.as_slice()) else {
            return None;
        };
        let wedge = (to - from).rem_euclid(core::f64::consts::TAU);
        let mid = from + 0.5 * wedge;
        (u0 * cos(mid) + w0 * sin(mid), Some(wedge))
    } else {
        let any = if a.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        ((any - a * any.dot(a)).normalized()?.as_vec(), None)
    };
    // The frame: x the meridian, y the axis.
    let frame = Frame::new(o, hint.cross(a), hint)?;
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let mer = |p: Point3| {
        let v = p - o;
        let h = v.dot(y);
        let r = v - y * h;
        (r.length(), h, r)
    };
    let mut sides: Vec<(Side, bool)> = Vec::new();
    let mut rounds: Vec<(usize, Side)> = Vec::new();
    let mut faces: Vec<(FaceId, Side)> = Vec::new();
    let mut reach = 0.0_f64;
    let flat = |p: Point3| {
        let (rho, h, _) = mer(p);
        [rho, h]
    };
    for f in body.faces() {
        let mut round = None;
        let side = match f.surface() {
            Surface::Plane(p) if !parallel(p.frame().z().as_vec(), y) => continue,
            Surface::Sphere(s) => {
                let (q, out) = outward(f)?;
                let c = [0.0, (s.frame().origin() - o).dot(y)];
                let (rho, h, r) = mer(q);
                let n = [out.dot(r.normalized()?.as_vec()), out.dot(y)];
                reach = reach.max(s.radius().mm());
                let inside = (rho - c[0]) * n[0] + (h - c[1]) * n[1] > 0.0;
                if inside {
                    // A cap reaching the axis ends at the pole on its own side.
                    let pole = [0.0, c[1] + s.radius().mm() * (h - c[1]).signum()];
                    round = round_side(f, c, s.radius().mm(), &flat, Some(pole), true, tol);
                }
                Side::Circle {
                    c,
                    r: s.radius().mm(),
                    inside,
                }
            }
            Surface::Torus(tr) => {
                let (q, out) = outward(f)?;
                let c = [tr.major().mm(), (tr.frame().origin() - o).dot(y)];
                let (rho, h, r) = mer(q);
                let n = [out.dot(r.normalized()?.as_vec()), out.dot(y)];
                reach = reach.max(tr.major().mm() + tr.minor().mm());
                let inside = (rho - c[0]) * n[0] + (h - c[1]) * n[1] > 0.0;
                if inside {
                    round = round_side(f, c, tr.minor().mm(), &flat, None, true, tol);
                }
                Side::Circle {
                    c,
                    r: tr.minor().mm(),
                    inside,
                }
            }
            // A revolution of a circular arc (a barrel's side, a spindle torus's lemon or
            // apple): the arc's circle in the meridian half-plane, its centre on either side
            // of the axis.
            s if arc_revolution(s, tol).is_some() => {
                let arc = arc_revolution(s, tol)?;
                let (q, out) = outward(f)?;
                let (rho, h, r) = mer(q);
                let radial = r.normalized()?.as_vec();
                let c = [arc.rho, (arc.centre - o).dot(y)];
                let n = [out.dot(radial), out.dot(y)];
                reach = reach.max(c[0].abs() + arc.radius);
                let inside = (rho - c[0]) * n[0] + (h - c[1]) * n[1] > 0.0;
                if inside {
                    round = round_side(f, c, arc.radius, &flat, None, true, tol);
                }
                Side::Circle {
                    c,
                    r: arc.radius,
                    inside,
                }
            }
            _ => {
                let (q, out) = outward(f)?;
                let (rho, h, r) = mer(q);
                let radial = r.normalized().map_or(x, UnitVec3::as_vec);
                let n = [out.dot(radial), out.dot(y)];
                let len = hypot(n[0], n[1]);
                if len <= 0.5 {
                    return None;
                }
                Side::Line {
                    p: [rho, h],
                    n: [n[0] / len, n[1] / len],
                }
            }
        };
        faces.push((f.id(), side));
        let open = opened.contains(&f.id());
        add_side(&mut sides, &mut rounds, side, open, round, tol);
    }
    let bb = body.bounding_box()?;
    let (mut r1, mut z0, mut z1) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
    for c in bb.corners() {
        let (rho, h, _) = mer(c);
        r1 = r1.max(rho);
        z0 = z0.min(h);
        z1 = z1.max(h);
    }
    let size = r1.max(z1 - z0).max(reach);
    let m = size + t.abs() + 1.0;
    let _ = x;
    Some(Reading {
        frame,
        revolved: true,
        turn,
        sides,
        rounds,
        faces,
        arcs: Vec::new(),
        caps: None,
        bounds: [0.0, z0 - m - reach, r1 + reach + m, z1 + m + reach],
    })
}

/// The reading of a prism (module docs), or `None`.
///
/// The direction is a cylinder's axis; with `planes` too, for a body of planes, the first
/// plane's normal that reads (the other faces along it, caps across it).
fn prism(
    body: &Brep,
    opened: &std::collections::BTreeSet<FaceId>,
    t: f64,
    planes: bool,
) -> Option<Reading> {
    let axis = body.faces().find_map(|f| match f.surface() {
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        _ => None,
    });
    if let Some(axis) = axis {
        return prism_along(body, opened, t, axis);
    }
    if !planes {
        return None;
    }
    // Along a plane's normal, every face across it a cap and none of the others open.
    body.faces().find_map(|f| match f.surface() {
        Surface::Plane(p) => prism_along(
            body,
            opened,
            t,
            (p.frame().origin(), p.frame().z().as_vec()),
        )
        .filter(|r| r.sides.iter().all(|s| !s.1)),
        _ => None,
    })
}

/// The reading of a prism along `d` through `o`, or `None`.
fn prism_along(
    body: &Brep,
    opened: &std::collections::BTreeSet<FaceId>,
    t: f64,
    (o, d): (Point3, Vec3),
) -> Option<Reading> {
    let tol = body.resolution().zone().mm();
    let any = if d.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let frame = Frame::new(o, d, any)?;
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    let at = |p: Point3| [(p - o).dot(x), (p - o).dot(y)];
    let mut sides: Vec<(Side, bool)> = Vec::new();
    let mut rounds: Vec<(usize, Side)> = Vec::new();
    let mut caps: [Option<(f64, bool)>; 2] = [None, None];
    let mut faces: Vec<(FaceId, Side)> = Vec::new();
    let mut reach = 0.0_f64;
    let mut arcs = Vec::new();
    for f in body.faces() {
        let open = opened.contains(&f.id());
        let mut round = None;
        let side = match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                let (q, out) = outward(f)?;
                if parallel(n, z) {
                    let h = (q - o).dot(z);
                    let slot = if out.dot(z) > 0.0 {
                        &mut caps[1]
                    } else {
                        &mut caps[0]
                    };
                    match *slot {
                        None => *slot = Some((h, open)),
                        Some((g, was)) if (g - h).abs() <= tol && was == open => {}
                        Some(_) => return None,
                    }
                    continue;
                }
                if n.dot(z).abs() > PARALLEL {
                    return None;
                }
                let m = [out.dot(x), out.dot(y)];
                let len = hypot(m[0], m[1]);
                Side::Line {
                    p: at(q),
                    n: [m[0] / len, m[1] / len],
                }
            }
            Surface::Cylinder(c) => {
                if !parallel(c.frame().z().as_vec(), z) {
                    return None;
                }
                let (q, out) = outward(f)?;
                let c0 = at(c.frame().origin());
                let p = at(q);
                let n = [out.dot(x), out.dot(y)];
                reach = reach.max(c0[0].abs().max(c0[1].abs()) + c.radius().mm());
                let inside = (p[0] - c0[0]) * n[0] + (p[1] - c0[1]) * n[1] > 0.0;
                if inside {
                    round = round_side(f, c0, c.radius().mm(), &at, None, false, tol);
                    let mut ends: Vec<[f64; 2]> = Vec::new();
                    for q in f
                        .loops()
                        .flat_map(scx_brep::Loop::uses)
                        .map(|u| at(u.start().point()))
                    {
                        if !ends.iter().any(|e| hypot(e[0] - q[0], e[1] - q[1]) <= tol) {
                            ends.push(q);
                        }
                    }
                    if let [a, b] = ends.as_slice() {
                        arcs.push(Arc {
                            face: f.id(),
                            c: c0,
                            r: c.radius().mm(),
                            ends: [*a, *b],
                            mid: p,
                        });
                    }
                }
                Side::Circle {
                    c: c0,
                    r: c.radius().mm(),
                    inside,
                }
            }
            _ => return None,
        };
        faces.push((f.id(), side));
        add_side(&mut sides, &mut rounds, side, open, round, tol);
    }
    let [Some(lo), Some(hi)] = caps else {
        return None;
    };
    if hi.0 <= lo.0 + tol {
        return None;
    }
    let bb = body.bounding_box()?;
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for c in bb.corners() {
        let p = at(c);
        b = [
            b[0].min(p[0]),
            b[1].min(p[1]),
            b[2].max(p[0]),
            b[3].max(p[1]),
        ];
    }
    let size = (b[2] - b[0]).max(b[3] - b[1]).max(reach);
    let m = size + reach + t.abs() + 1.0;
    Some(Reading {
        frame,
        revolved: false,
        turn: None,
        sides,
        rounds,
        faces,
        arcs,
        caps: Some([lo, hi]),
        bounds: [b[0] - m, b[1] - m, b[2] + m, b[3] + m],
    })
}
