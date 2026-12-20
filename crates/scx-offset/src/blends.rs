// Written for solidcorex. Apache-2.0.
//! Offset with blends (research 80 §6g, row `OF6`): a blend touched by the offset is carried
//! with its recorded [`Size`] and [`Section`], never pushed to a circle.
//!
//! **Which faces are blends.** A face whose surface is a stored blend definition
//! ([`Definition::Blend`]), its supports the faces across its edges that lie on the
//! definition's two support surfaces; and an analytic round (a cylinder between two faces it is
//! tangent to along its rulings, or a torus between two faces it is tangent to along its
//! circles, `scx_local`'s `LO6` predicate, alone or in a chain of rounds), a circle of the cylinder's
//! radius or the torus's minor radius, when one of its supports is asked (the torus since the
//! pin's #22859, and only when the torus is not asked itself, its offset being a torus: the
//! rounded flat of a ball moves, its round made again on the moved flat and the ball). Every other face is offset as
//! an ordinary face (and a procedural one stays the executive's
//! [`OffsetUnsupported::Kind`]).
//!
//! **The route, by case** (80 Q5). With `d1`, `d2` the supports' distances (zero for an
//! unasked one):
//!
//! - `d1 = d2 = d ≠ 0`: the blend face is offset by `d`. A cylinder round asked itself at
//!   `d` whose offset radius `r'` is above zero is offset in place as an ordinary face, as the
//!   pin's extended offset offsets every face of a shell: its offset is the cylinder at `r'`,
//!   the same round the exact route below makes. Otherwise a constant circle is the exact
//!   route: the ball of the offset radius `r'` rolling on the moved supports with the old
//!   spine has, as its feet, the old feet moved by `d` along the normals, so it *is* the
//!   offset of the round; it is made again on the moved supports at `r'` (zero or less
//!   leaves the edge sharp, the extended join's truth). A stored round's `r'` is the
//!   identity `r - s_0 d` of [`scx_surface::blend::Blend::offset`], read off its definition,
//!   never by offsetting its surface: a round whose net is not rebuilt (a plane and a
//!   cylinder at a slant, the pin's #22985) would offset to a procedural offset whose
//!   certification costs minutes and is no blend. Any other round (a chord's width or a
//!   conic section) is moved in place, its points along its normals, on a fitted net
//!   ([`crate::moved_round`]). A stored chamfer asked itself at `d` is offset as an ordinary
//!   face on its net, as the pin offsets a `ProceduralBlend` as its net (its
//!   `get_create_extended_surface` and `replace_implicit_offsets`; row `PF770`, #24797): the
//!   offset of a chord section is no chord of the moved supports. One not asked, and a smooth
//!   round, are not: [`BlendWhy::NotExact`].
//!   Except a constant-radius round not asked itself where faces of a body are offset and
//!   the rest kept (the pin's `OffsetFacesExecutive`): it is followed, as below, and keeps
//!   its radius (the pin's `collect` and `reblend`, row `PF4163`).
//! - Otherwise (one support moves, or neither and an end face does): the blend is removed
//!   ([`scx_local::delete_faces`], `LO5`), the other faces are offset as without blends, and
//!   the blend is made again on the supports' new edge at its recorded size and section
//!   ([`scx_blend::blend`]): a G2 round stays G2, a conic keeps its `ρ`.
//!
//! A blend face asked with a distance other than both its supports' is
//! [`BlendWhy::Distance`]: its offset alone is no blend of its supports. Except, where faces
//! of a body are offset and the rest kept (the pin's `OffsetFacesExecutive`), a clean round
//! asked without both faces it rolls on (each of them asked at its distance or not at all):
//! it is taken off and made again at `r - d` on a convex edge, `r + d` in a concave one,
//! tangent to its faces again (the pin's #25638 picked rounds, row `PF3512`, `picked`).
//!
//! **Cost.** The scan for stored blends reads each asked face's neighbours' surface kinds; an
//! analytic round adds `LO6`'s tangency proofs only when one of its rulings' (or circles')
//! faces is asked.
//! A body with neither does no more work than before.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_blend::{BlendAsk, EdgeLaw, Size as AskSize};
use scx_brep::op::{Cx, Done, NotHonoured, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Origin, VertexId};
use scx_brep::{Changes, Entity};
use scx_curve::Curve;
use scx_local::Offsetting;
use scx_local::blend::{Identified, Recognised, RoundKind};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Law, Section, Size};
use scx_surface::{Definition, Surface, same_surface};

use crate::error::{
    BlendWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
};
use crate::faces::{offset_surfaces, offsets_by};
use crate::join::{Offset, extend_resolved, gate};
use crate::law_wall::{self, Piece, Stretch};

/// A blend face the offset carries, and how.
#[derive(Debug, Clone)]
struct Carried {
    face: FaceId,
    supports: [FaceId; 2],
    /// The recorded size, as the blend asks it.
    size: AskSize,
    section: Section,
    route: Route,
    /// One of a chain of rounds, made again in one ask with the others.
    linked: bool,
    /// A round asked itself, made again at its new radius ([`picked`]).
    picked: bool,
    /// A law round's pieces whose law less the wall is above zero on some stretches only
    /// (row `PF4879`): each stretch made again on its own piece of the moved edge, the edge
    /// sharp between them; `None` for every other blend, asked at `size`.
    stretches: Option<Arc<[Stretch]>>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Route {
    /// Made again on the supports' new edge at the recorded size and section.
    Reblend,
    /// A constant circle made again at the offset radius; `None` where it collapses.
    Exact(Option<Length>),
    /// Any other round, moved in place along its normals ([`crate::moved_round`]).
    Moved(Length),
}

/// How the asked faces move, for the blends that follow them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Moves {
    /// Each offset by its distance (module docs' routes).
    Offset,
    /// Each turned onto a new surface (a draft): a blend beside one, rolled on the old surface,
    /// lies off the new one, so every blend that follows is made again.
    Turned,
}

/// Whether an asked round is read as a pick ([`picked`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Picks {
    /// Faces of a body offset, the rest kept (the pin's `OffsetFacesExecutive`): a clean round
    /// asked without both faces it rolls on is made again at its new radius.
    Read,
    /// A body offset whole, or faces turned: an asked round is offset as the routes say.
    Not,
}

impl Picks {
    /// The picks' reading for `offsetting`.
    const fn of(offsetting: Offsetting<'_>) -> Self {
        if matches!(offsetting, Offsetting::Faces) {
            Self::Read
        } else {
            Self::Not
        }
    }
}

/// The blends `asks` touch, routed (module docs); empty where there are none, so the
/// executive runs as without blends. Under [`Moves::Turned`] the distances are not read and
/// an asked face is never carried.
fn found(
    body: &Brep,
    asks: &[(FaceId, Length)],
    moves: Moves,
    picks: Picks,
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let asked: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &(id, _) in asks {
        let Some(face) = body.face(id) else { continue };
        near.insert(id);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
    }
    let mut out: Vec<Carried> = Vec::new();
    // The rounds of chains, carried together.
    let mut linked: BTreeSet<FaceId> = BTreeSet::new();
    // Under a turn a chain's rounds off the asked faces come off with it too (row `PF736`):
    // they are read after the faces near the asks, as they are found.
    // Under an offset a chain's rounds off the asked faces come off with the rounds that
    // follow them (the pin's mitred groups, row `PF1381`): read again once linked.
    let mut todo: Vec<FaceId> = near.into_iter().collect();
    let mut again: BTreeSet<FaceId> = BTreeSet::new();
    let mut next = 0;
    loop {
        for &g in &linked {
            let waiting = todo.get(next..).is_some_and(|t| t.contains(&g));
            let read = out.iter().any(|c| c.face == g);
            if !waiting && !read && (!todo.contains(&g) || again.insert(g)) {
                todo.push(g);
            }
        }
        let Some(&f) = todo.get(next) else { break };
        next += 1;
        let Some(face) = body.face(f) else { continue };
        if moves == Moves::Turned && asked.contains_key(&f) {
            continue;
        }
        if picks == Picks::Read
            && let Some(c) = picked(body, f, &asked, &mut linked, cx)?
        {
            out.push(c);
            continue;
        }
        match (moves == Moves::Offset)
            .then(|| in_place(body, f, &asked, cx))
            .transpose()?
            .flatten()
        {
            Some(InPlace::Ordinary) => continue,
            Some(InPlace::Moved { supports, size, d }) => {
                out.push(Carried {
                    face: f,
                    supports,
                    size,
                    section: Section::Circle,
                    route: Route::Moved(d),
                    linked: false,
                    picked: false,
                    stretches: None,
                });
                continue;
            }
            None => {}
        }
        let read = match face.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) if matches!(b.base().blend().size(), Size::Law(_)) => {
                    if out.iter().any(|c| c.face == f) {
                        continue;
                    }
                    let blend = b.base().blend();
                    if let Some((supports, d)) = law_in_place(body, f, blend, &asked)? {
                        let (pieces, balls, again) = law_round(body, f, supports, d, cx)?;
                        let (law, route, stretches) = match again {
                            Again::Whole(law) => (law, Route::Reblend, None),
                            Again::Stretches(law, s) => (law, Route::Reblend, Some(s)),
                            Again::Gone(law) => (law, Route::Exact(None), None),
                        };
                        for g in pieces {
                            out.push(Carried {
                                face: g,
                                supports,
                                size: AskSize::Law(Arc::clone(&law)),
                                section: Section::Circle,
                                route,
                                linked: false,
                                picked: false,
                                stretches: stretches.clone(),
                            });
                        }
                        // a corner ball goes with the pieces and is not made again itself:
                        // the reblend makes its own
                        for g in balls {
                            out.push(Carried {
                                face: g,
                                supports: [g, g],
                                size: AskSize::Law(Arc::clone(&law)),
                                section: Section::Circle,
                                route: Route::Exact(None),
                                linked: false,
                                picked: false,
                                stretches: None,
                            });
                        }
                    }
                    continue;
                }
                Definition::Blend(b) => stored(body, f, b.base().blend())?,
                _ => None,
            },
            Surface::Cylinder(c) => {
                analytic(body, f, c.radius(), (&asked, moves, &mut linked, false), cx)?
            }
            // An asked torus is offset as itself (its offset is a torus), as before #22859.
            Surface::Torus(t) if !asked.contains_key(&f) => {
                analytic(body, f, t.minor(), (&asked, moves, &mut linked, false), cx)?
            }
            // A NURBS round beside a moved face follows it as the pin's offset follows one
            // (row `PF1448`); only under an offset, and never asked itself.
            Surface::Nurbs(_) if moves == Moves::Offset && !asked.contains_key(&f) => {
                sampled(body, f, &asked, cx)?
            }
            _ => None,
        };
        let Some((supports, size, section)) = read else {
            continue;
        };
        let d = |g: FaceId| asked.get(&g).map_or(0.0, |l| l.mm());
        let (d1, d2) = (d(supports[0]), d(supports[1]));
        if let Some(db) = asked.get(&f)
            && (db.mm() != d1 || db.mm() != d2)
        {
            // A cylinder round asked with one support at its distance and the other unasked
            // (a shell's open face) is offset in place as an ordinary face, as the pin's
            // extended offset offsets every face of a shell: where the unasked support is
            // tangent to it along a ruling, the two stay parallel and apart, and the step
            // wall closes them (`scx_local` replace `step`, the pin's WR-530 addendum, PF70).
            // One whose offset radius is zero or less collapses: it is taken off and not
            // made again, the moved support meeting the one that stays at a sharp edge (the
            // extended join's truth, as for `r' <= 0` below).
            let db = db.mm();
            if moves == Moves::Offset
                && let Surface::Cylinder(c) = face.surface()
                && ((d1 == db && d2 == 0.0) || (d1 == 0.0 && d2 == db))
            {
                if c.radius().mm() + c.sense().sign() * db <= 0.0 {
                    out.push(Carried {
                        face: f,
                        supports,
                        size,
                        section,
                        route: Route::Exact(None),
                        linked: linked.contains(&f),
                        picked: false,
                        stretches: None,
                    });
                }
                continue;
            }
            return Err(unsupported(f, BlendWhy::Distance));
        }
        // A constant-radius round not asked itself, where faces of a body are offset and the
        // rest kept, is taken off and put back at its own radius even where both its supports
        // move alike, as the pin's `OffsetFacesExecutive::collect` follows every blend beside
        // a moved face (`reblend`: the round keeps the size the user gave it; row PF4163).
        let followed = picks == Picks::Read
            && !asked.contains_key(&f)
            && section == Section::Circle
            && matches!(size, AskSize::Radius(_));
        let route = if moves == Moves::Offset && d1 == d2 && d1 != 0.0 && !followed {
            // A chain is made again whole, at one size.
            if linked.contains(&f) {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            let d = Length::from_mm(d1);
            match (section, &size) {
                (Section::Circle, AskSize::Radius(_)) => {
                    Route::Exact(exact_radius(body, f, d, cx)?)
                }
                // asked itself (at `d`, the distance check above): offset on its net, as
                // the pin's (module docs)
                // perf: #24797 at y 45 now reaches the replacement and its later checks and is
                // refused Exhausted after about 450 s, where it was refused NotExact here at
                // once (row PF1677, SD106); at y 40 it builds at 3.1x the pin's op, mostly the
                // offset nets' enclosures (SD110, docs/13)
                // A smooth (Gn) round asked itself likewise: its offset is no Gn round of the
                // moved supports, and the pin offsets its `ProceduralBlend` as its net (PF2002).
                (Section::Chord | Section::Smooth { .. }, _) if asked.contains_key(&f) => {
                    continue;
                }
                (Section::Chord | Section::Smooth { .. }, _) => {
                    return Err(unsupported(f, BlendWhy::NotExact));
                }
                _ => Route::Moved(d),
            }
        } else {
            Route::Reblend
        };
        // An asked analytic round whose offset is a round (`r' > 0`) is offset in place as an
        // ordinary face, as the pin's extended offset offsets it (its offset is the cylinder
        // at `r'`); only a collapsing one is taken off. A stored blend has no offset surface
        // of its own and is made again.
        if let Route::Exact(Some(_)) = route
            && asked.contains_key(&f)
            && matches!(face.surface(), Surface::Cylinder(_))
        {
            continue;
        }
        out.push(Carried {
            face: f,
            supports,
            size,
            section,
            route,
            linked: linked.contains(&f),
            picked: false,
            stretches: None,
        });
    }
    if let Some(&left) = linked.iter().find(|l| out.iter().all(|c| c.face != **l)) {
        return Err(unsupported(left, BlendWhy::Chain));
    }
    // Under an offset, blends that meet each other are carried as one only as a chain of
    // rounds. Under a turn each is made again at its own size on the turned body, the asks in
    // one blend that meets them as it meets rounds asked apart, as the pin's `collect` takes
    // each blend beside a moved face alone and puts each back at its own size (row `PF2807`:
    // #26102's bracket with root rounds of unequal radii, the body turned first and rounded
    // after).
    // A law round's pieces and corner balls meet each other: they come off together and the
    // law is asked again whole (`law_round`).
    let of_law = |c: &Carried| matches!(c.size, AskSize::Law(_));
    let faces: BTreeSet<FaceId> = out.iter().filter(|c| !of_law(c)).map(|c| c.face).collect();
    for c in out.iter().filter(|c| moves == Moves::Offset && !of_law(c)) {
        let Some(face) = body.face(c.face) else {
            continue;
        };
        for u in face.uses() {
            if u.edge().fins().any(|n| {
                n.face != c.face
                    && faces.contains(&n.face)
                    && !(linked.contains(&c.face) && linked.contains(&n.face))
            }) {
                return Err(unsupported(c.face, BlendWhy::Chain));
            }
        }
    }
    Ok(out)
}

/// The asked face `f` as a picked round (the pin's `OffsetFacesExecutive::picked_rounds`,
/// #25638, row `PF3512`), or `None` where the routes read it as before.
///
/// A clean round is a cylinder or torus round (`LO6`, alone or in a chain of rounds none of
/// whose others is asked) or a stored constant circle, between two faces that meet at an
/// angle (the pin's `at_an_angle`: its normals at its two rails further than the pin's 2
/// degree tangency from parallel either way; a half round between parallel faces blends no
/// edge). Asked by `d` without both faces it rolls on, each of them asked by `d` or not at
/// all, it is not moved onto its offset surface, which keeps its axis and so stops short of
/// one face and passes through the other: it is taken off and made again at the radius
/// `r - d` where its outward normals point away from its section's centre (a round on a
/// convex edge) and `r + d` where they point at it (a fillet in a concave one), tangent to
/// its faces again, its axis moved along the bisector (the face moves the way it is
/// dragged). The rounds of its chain come off with it and go back at their own sizes, mitred
/// to it again (the pin's `with_rounds_at_their_ends`). A new radius under the least a round
/// on its new edge builds at (zero or less included, where the pin refuses `Collapses`; the
/// blend's own floor, [`scx_blend::least_round`]: a round within the edge's accuracy of the
/// edge, or one whose chord is under its narrowest, read in [`follow`] on the moved edge)
/// leaves no round: the edge is left sharp and the pick warned [`NotHonoured::RoundCollapses`] (the owner's 12-12
/// sub-resolution ruling).
///
/// `None` (read by the routes, as before picked rounds were read) for a face that is no clean
/// round, as the pin moves such a face as a face: one `identify` or the read refuses (the
/// pin's `recognised(..).ok()`, a classification, not a retry), a chord or smooth section, a
/// NURBS round, and a round asked with both its faces (moved as a face about its own axis)
/// or with a face at another distance.
///
/// **Cost.** Only an asked cylinder, torus or stored blend is read: `identify`'s tangency
/// proofs, two rail normals and the offset's side. A cylinder or torus asked with every face
/// along its sides, or with one of them at another distance, is no pick, decided from the
/// asks before any read. (A stored blend so asked is read here and again by the routes: its
/// supports are known only from the read, which compares surfaces and proves nothing.)
fn picked(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    linked: &mut BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let (Some(face), Some(&d)) = (body.face(f), asked.get(&f)) else {
        return Ok(None);
    };
    if d.mm() == 0.0 {
        return Ok(None);
    }
    // The faces along a cylinder's or torus's sides (across its rulings, as `analytic` reads
    // them): all asked, or one at another distance, and it is no pick.
    if let Surface::Cylinder(_) | Surface::Torus(_) = face.surface() {
        let surface = face.surface();
        let sides: Vec<Option<f64>> = face
            .uses()
            .filter(|u| rules(surface, u.edge().shape()))
            .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
            .filter(|&g| g != f && body.face(g).is_some_and(|n| n.surface() != surface))
            .map(|g| asked.get(&g).map(|e| e.mm()))
            .collect();
        if !sides.is_empty()
            && (sides.iter().all(Option::is_some) || sides.iter().flatten().any(|&e| e != d.mm()))
        {
            return Ok(None);
        }
    }
    // the chain read with this round, kept only where it is a pick
    let mut chain = linked.clone();
    // `s`: the sign of the new radius's change against the distance along the surface's
    // normal (`r' = r + s along` for a cylinder's or torus's offset, `r - s_0 along` for a
    // stored round's, `round_radius`; the pick goes the other way)
    let (read, s) = match face.surface() {
        Surface::Cylinder(c) => (
            analytic(
                body,
                f,
                c.radius(),
                (asked, Moves::Offset, &mut chain, true),
                cx,
            ),
            -c.sense().sign(),
        ),
        Surface::Torus(t) => (
            analytic(
                body,
                f,
                t.minor(),
                (asked, Moves::Offset, &mut chain, true),
                cx,
            ),
            -t.sense().sign(),
        ),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) if matches!(b.base().blend().size(), Size::Constant(_)) => {
                let [s0, _] = b.base().blend().supports();
                (stored(body, f, b.base().blend()), s0.side().sign())
            }
            _ => return Ok(None),
        },
        _ => return Ok(None),
    };
    // (a face the read refuses is not proven a round: it is read by the routes)
    let Ok(Some((supports, AskSize::Radius(r), Section::Circle))) = read else {
        return Ok(None);
    };
    let at = |g: FaceId| asked.get(&g).map(|e| e.mm());
    let [a1, a2] = supports.map(at);
    if (a1.is_some() && a2.is_some()) || [a1, a2].iter().flatten().any(|&e| e != d.mm()) {
        return Ok(None);
    }
    // The pin's `at_an_angle`, as `sampled` reads it.
    let (Ok(n1), Ok(n2)) = (
        rail_normal(body, f, supports[0], cx),
        rail_normal(body, f, supports[1], cx),
    ) else {
        return Ok(None);
    };
    let limit = fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let cos = n1.dot(n2);
    if !(cos > -limit && cos < limit) {
        return Ok(None);
    }
    let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
        .map_err(OffsetError::Faces)?
        .first()
        .map_or(d, |m| m.2);
    let radius = r.mm() + s * along.mm();
    let zone = body.resolution().zone().mm();
    *linked = chain;
    Ok(Some(Carried {
        face: f,
        supports,
        size: AskSize::Radius(r),
        section: Section::Circle,
        route: Route::Exact((radius >= zone).then(|| Length::from_mm(radius))),
        linked: linked.contains(&f),
        picked: true,
        stretches: None,
    }))
}

/// How a round moved alike with its supports is offset in place ([`in_place`]).
enum InPlace {
    /// A cylinder or torus: offset as an ordinary face, its offset the same kind at `r'`.
    Ordinary,
    /// A stored constant circle that meets another such round ([`meets_round`]): moved along
    /// its normals onto a fitted net ([`crate::moved_round`]), its rails the moved edges, as a
    /// round with no closed form is. One that meets none is remade exactly at `r'` instead.
    Moved {
        supports: [FaceId; 2],
        size: AskSize,
        d: Length,
    },
}

/// Whether the round `f` is offset in place, and how: it is asked at a distance `d`, its
/// supports (the faces along its sides: across a cylinder's rulings or a torus's circles, or
/// a stored blend's two support faces) are asked at the same `d`, and its offset by `d` is a
/// round of radius above zero (a cylinder or torus at `r'`, a stored constant circle at
/// `r - s_0 d`, [`exact_radius`]). The ball of radius `r'` on the moved supports is the round
/// moved, so nothing is made again: the pin's extended offset offsets every face of a shell
/// as itself (#23070), and a round that meets other rounds so moved (a chain, or a corner's
/// stored blend) is no chain to carry. A face across an end (a shell's opening) is not read.
/// A collapsing round is not offset in place: it is taken off and the edge made again (the
/// routes above). Decided from the asks and the round's own offset radius, before any face
/// is built.
fn in_place(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Option<InPlace>, OffsetError> {
    let (Some(face), Some(&d)) = (body.face(f), asked.get(&f)) else {
        return Ok(None);
    };
    if d.mm() == 0.0 {
        return Ok(None);
    }
    let at_d = |g: FaceId| asked.get(&g).is_some_and(|e| e.mm() == d.mm());
    let how = match face.surface() {
        Surface::Cylinder(_) | Surface::Torus(_) => {
            let mut sides = face
                .uses()
                .filter(|u| rules(face.surface(), u.edge().shape()))
                .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
                .filter(|&g| g != f)
                .peekable();
            (sides.peek().is_some() && sides.all(at_d)).then_some(InPlace::Ordinary)
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => {
                let blend = b.base().blend();
                if blend.section() == Section::Circle && matches!(blend.size(), Size::Constant(_)) {
                    // Alone, the exact route remakes it at `r'`; only one that meets
                    // another round (a corner of a chain) is moved in place.
                    stored(body, f, blend)?
                        .filter(|(supports, _, _)| supports.iter().all(|&g| at_d(g)))
                        .filter(|(supports, _, _)| meets_round(body, f, *supports, at_d))
                        .map(|(supports, size, _)| InPlace::Moved { supports, size, d })
                } else {
                    None
                }
            }
            _ => None,
        },
        _ => None,
    };
    let Some(how) = how else { return Ok(None) };
    Ok(exact_radius(body, f, d, cx)?.map(|_| how))
}

/// Whether the round `f` meets, across an edge to a face other than its `supports`, a round
/// asked at the same distance (`at_d`): a cylinder, a torus or a stored blend. Read from the
/// faces' surface kinds and the asks.
fn meets_round(
    body: &Brep,
    f: FaceId,
    supports: [FaceId; 2],
    at_d: impl Fn(FaceId) -> bool,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    face.uses()
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .filter(|g| *g != f && !supports.contains(g) && at_d(*g))
        .any(|g| {
            body.face(g).is_some_and(|n| match n.surface() {
                Surface::Cylinder(_) | Surface::Torus(_) => true,
                Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(_)),
                _ => false,
            })
        })
}

pub(crate) fn unsupported(face: FaceId, why: BlendWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Blend { face, why })
}

pub(crate) type Read = Option<([FaceId; 2], AskSize, Section)>;

/// A law round's pieces (the faces of stored blends of a size law between `supports`, in that
/// order, row `PF4819`), each with its law, in the order of the spine: one law of the round as
/// scx-blend cut it at its breaks (`scx_blend`'s `law_split`). [`BlendWhy::Size`] where they
/// are not one law along one spine: a piece run against the spine, pieces of other kinds or
/// degrees, or pieces that do not meet end to end with one value at each meet.
fn law_pieces(body: &Brep, supports: [FaceId; 2]) -> Result<Vec<(FaceId, Law)>, OffsetError> {
    let mut pieces: Vec<(FaceId, Law)> = Vec::new();
    for g in body.faces() {
        let Surface::Procedural(p) = g.surface() else {
            continue;
        };
        let Definition::Blend(b) = p.definition() else {
            continue;
        };
        let blend = b.base().blend();
        let Size::Law(law) = blend.size() else {
            continue;
        };
        if blend.section() == Section::Circle && supports_of(body, g.id(), blend)? == Some(supports)
        {
            pieces.push((g.id(), law));
        }
    }
    pieces.sort_by(|a, b| a.1.origin().total_cmp(&b.1.origin()));
    let Some(&(first, ref law0)) = pieces.first() else {
        return Ok(pieces);
    };
    let bad = || unsupported(first, BlendWhy::Size);
    for w in pieces.windows(2) {
        let [(_, a), (_, b)] = w else { continue };
        let end = a.origin() + 1.0 / a.scale();
        let (Some(last), Some(next)) = (a.values().last(), b.values().first()) else {
            return Err(bad());
        };
        // the pieces' ends are the breaks of one parameter, cut there: equal to its rounding
        let span = (1.0 / a.scale()).abs() + (1.0 / b.scale()).abs();
        if (end - b.origin()).abs() > f64::EPSILON * 8.0 * (span + end.abs())
            || last != next
            || a.measure() != b.measure()
            || a.round() != b.round()
            || a.values().len() != b.values().len()
        {
            return Err(bad());
        }
    }
    if pieces.iter().any(|(_, l)| l.scale() <= 0.0) || law0.values().len() < 2 {
        return Err(bad());
    }
    Ok(pieces)
}

/// A law round taken off: its pieces, its corner balls and what is asked again ([`law_round`]).
type TakenLaw = (Vec<FaceId>, Vec<FaceId>, Again);

/// What a law round's offset asks again on the moved edge ([`law_round`]).
#[derive(Debug, Clone)]
enum Again {
    /// The law less the wall, above zero all along: asked whole (row `PF4819`).
    Whole(Arc<EdgeLaw>),
    /// Above zero on these stretches only (row `PF4879`): each asked on its own piece of the
    /// moved edge, the edge sharp between them. The first stretch's law stands for the size.
    Stretches(Arc<EdgeLaw>, Arc<[Stretch]>),
    /// Nowhere above zero (row `PF4879`): the round collapses and the moved edge stays sharp,
    /// as a constant round's of `r <= s_0 d`. The recorded law stands for the size.
    Gone(Arc<EdgeLaw>),
}

/// The law round `f` lies in, asked at `d` with both its `supports` (row `PF4819`): its pieces,
/// its corner balls (sphere faces beside a piece other than the supports, which scx-blend's
/// `law_corner` makes where the touch circles of a law's corner lie apart) and what to ask
/// again on the supports' moved edge, the law less the wall.
///
/// A rolling ball's round is the envelope of its balls; the offset of an envelope is the
/// envelope of the balls' offsets, so the moved round is the round of the law `r(t) - s_0 d`
/// about the same centres on the moved supports (as a constant round's offset is the round of
/// `r - s_0 d`, [`scx_surface::blend::Blend::offset`]). Asked again on the moved edge,
/// the law is that round where the moved edge's stations lie on the old spine's (checked in
/// [`follow`], `law_stations_kept`). The law's values are each less `s_0 d` (the basis sums to
/// one), `d` along the round's own normal. Where the law less the wall is zero or less its
/// balls are gone and the moved supports meet at their sharp edge (row `PF4879`,
/// [`crate::law_wall`]): a law nowhere above it collapses ([`Again::Gone`]), one above it on
/// stretches only is asked on each stretch, running to zero at its ends
/// ([`Again::Stretches`]). A cross-section round of a varying law (whose section's normal is
/// not the ball's), a stretch's law scx-blend does not take, and a closed edge whose law
/// touches the wall only at its start (a round running to zero at both its ends on one vertex)
/// are [`BlendWhy::Size`], as before.
fn law_round(
    body: &Brep,
    f: FaceId,
    supports: [FaceId; 2],
    d: Length,
    cx: &mut Cx<'_>,
) -> Result<TakenLaw, OffsetError> {
    let bad = || unsupported(f, BlendWhy::Size);
    let pieces = law_pieces(body, supports)?;
    let (Some((_, first)), Some((_, last))) = (pieces.first(), pieces.last()) else {
        return Err(bad());
    };
    if first.round() != scx_surface::blend::LawRound::RollingBall
        && pieces.iter().any(|(_, l)| l.varies())
        || first.measure() != scx_surface::blend::Measure::Radius
    {
        return Err(bad());
    }
    let ids: BTreeSet<FaceId> = pieces.iter().map(|(g, _)| *g).collect();
    let mut balls: BTreeSet<FaceId> = BTreeSet::new();
    for &g in &ids {
        let Some(face) = body.face(g) else { continue };
        for u in face.uses() {
            for n in u.edge().fins().map(|n| n.face) {
                if !ids.contains(&n)
                    && !supports.contains(&n)
                    && body
                        .face(n)
                        .is_some_and(|x| matches!(x.surface(), Surface::Sphere(_)))
                {
                    balls.insert(n);
                }
            }
        }
    }
    // `d` along the round's own normal (as for a constant round's `r - s_0 d`)
    let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
        .map_err(OffsetError::Faces)?
        .first()
        .map_or(d, |m| m.2);
    let Some(Surface::Procedural(p)) = body.face(f).map(scx_brep::Face::surface) else {
        return Err(bad());
    };
    let Definition::Blend(b) = p.definition() else {
        return Err(bad());
    };
    let [s0, _] = b.base().blend().supports();
    let by = s0.side().sign() * along.mm();
    // the pieces over shares of the law's run, each Bernstein value less the wall
    let (t0, t1) = (first.origin(), last.origin() + 1.0 / last.scale());
    let n = pieces.len();
    let shares = |by: f64| -> Vec<Piece> {
        pieces
            .iter()
            .enumerate()
            .map(|(j, (_, law))| {
                let a = (law.origin() - t0) / (t1 - t0);
                let b = pieces
                    .get(j + 1)
                    .map_or(1.0, |(_, l)| (l.origin() - t0) / (t1 - t0));
                Piece {
                    a,
                    b: if j + 1 == n { 1.0 } else { b },
                    values: law.values().iter().map(|&v| v - by).collect(),
                }
            })
            .collect()
    };
    // a stand-in vertex: `follow` puts each law's start on the moved edge
    let from = body
        .face(f)
        .and_then(|x| x.uses().next())
        .map(|u| u.edge().ends()[0])
        .ok_or_else(bad)?;
    let (measure, round) = (first.measure(), first.round());
    let found = law_wall::stretches(&shares(by), true, measure, round, from).ok_or_else(bad)?;
    let again = match found.as_slice() {
        [] => {
            let recorded = law_wall::law_of(&shares(0.0), measure, round, from).ok_or_else(bad)?;
            Again::Gone(Arc::new(recorded))
        }
        [one] if one.from == 0.0 && one.to == 1.0 => {
            if one.law.zero_end() {
                return Err(bad());
            }
            Again::Whole(Arc::new(one.law.clone()))
        }
        [one, ..] => Again::Stretches(Arc::new(one.law.clone()), found.clone().into()),
    };
    Ok((
        pieces.into_iter().map(|(g, _)| g).collect(),
        balls.into_iter().collect(),
        again,
    ))
}

/// Whether the moved edge `e` of `moved` keeps the stations of the law round `piece` of `body`
/// (row `PF4819`): closed, and at each of eight places of its parameter from its vertex, run
/// the old spine's way or against it throughout, in the old spine's normal plane at the same
/// share of the law's run (from the far end where it runs against it), within the body's
/// zone. There the moved round's balls about the old centres are the law's at the same share,
/// so the law asked from the edge's vertex (reversed where the edge runs against the spine)
/// is the law less the wall. Its vertex, where the law starts on it, and whether it runs
/// against the spine; `None` where it does not keep them.
fn law_stations_kept(
    body: &Brep,
    piece: FaceId,
    moved: &Brep,
    e: EdgeId,
) -> Option<(VertexId, bool)> {
    let Surface::Procedural(p) = body.face(piece)?.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    let spine = b.base().blend().spine();
    let supports = supports_of(body, piece, b.base().blend()).ok()??;
    let pieces = law_pieces(body, supports).ok()?;
    let (first, last) = (&pieces.first()?.1, &pieces.last()?.1);
    let (t0, t1) = (first.origin(), last.origin() + 1.0 / last.scale());
    let edge = moved.edge(e)?;
    let [a, z] = edge.ends();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if a != z {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let kept = |against: bool| {
        (0..8).all(|k| {
            let share = f64::from(k) / 8.0;
            let u = interval.min() + share * (interval.max() - interval.min());
            let t = if against {
                t1 - share * (t1 - t0)
            } else {
                t0 + share * (t1 - t0)
            };
            let (Some(dn), Some(dt)) = (
                curve.tangent_dir(u, Approach::Above),
                spine.tangent_dir(t, Approach::Above),
            ) else {
                return false;
            };
            let along = Vec3::from(dn).dot(Vec3::from(dt));
            let off = curve.point(u) - spine.point(t);
            (if against { along < 0.0 } else { along > 0.0 })
                && off.dot(Vec3::from(dt)).abs() <= zone
        })
    };
    [false, true]
        .into_iter()
        .find(|&against| kept(against))
        .map(|against| (a, against))
}

/// A stored blend of a size law (row `PF4819`), read by [`found`]: its supports and distance
/// where it is asked itself at the distance both its supports are asked at ([`law_round`]
/// takes it off and asks the law again on the moved edge). Otherwise (a support or an end
/// face moved and the round not, or the faces at other distances) a law is no size a reblend
/// is asked at here: [`BlendWhy::Size`], as before. A law round with neither support beside it
/// is an ordinary face (`None`). Decided from the asks before any face is built.
fn law_in_place(
    body: &Brep,
    f: FaceId,
    blend: &Blend,
    asked: &BTreeMap<FaceId, Length>,
) -> Result<Option<([FaceId; 2], Length)>, OffsetError> {
    let Some([s1, s2]) = supports_of(body, f, blend)? else {
        return Ok(None);
    };
    let at = |g: FaceId| asked.get(&g).copied();
    let (d, d1, d2) = (at(f), at(s1), at(s2));
    if let Some(d) = d
        && d1 == Some(d)
        && d2 == Some(d)
    {
        return Ok(Some(([s1, s2], d)));
    }
    Err(unsupported(f, BlendWhy::Size))
}

/// A stored blend's supports (the faces across its edges on the definition's support
/// surfaces, one face each) and its size as the blend asks it.
pub(crate) fn stored(body: &Brep, f: FaceId, blend: &Blend) -> Result<Read, OffsetError> {
    let Some([s1, s2]) = supports_of(body, f, blend)? else {
        return Ok(None);
    };
    let size = match blend.size() {
        Size::Constant(r) => AskSize::Radius(r),
        Size::ChordWidth(w) => AskSize::ChordWidth(w),
        _ => return Err(unsupported(f, BlendWhy::Size)),
    };
    Ok(Some(([s1, s2], size, blend.section())))
}

/// A stored blend's supports: the faces across its edges on the definition's support
/// surfaces, one face each; `None` where they are not beside it (not this body's blend).
fn supports_of(body: &Brep, f: FaceId, blend: &Blend) -> Result<Option<[FaceId; 2]>, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    // A translated round stores the original blend and a separate
    // placement. Compare its supports in the same frame as the body.
    // The base radius and rail parameters are unchanged by translation.
    let placed = if let Surface::Procedural(p) = face.surface()
        && let Definition::Blend(surface) = p.definition()
        && *surface.place() != scx_num::math::Affine::IDENTITY
        && *surface.place()
            == scx_num::math::Affine::translation(surface.place().translation_part())
    {
        let [a, b] = blend.supports();
        let image = |s: &Surface| {
            s.transformed(surface.place())
                .map(|(s, _)| s)
                .map_err(|_| unsupported(f, BlendWhy::Supports))
        };
        Some([image(a.surface())?, image(b.surface())?])
    } else {
        None
    };
    let mut on: [BTreeSet<FaceId>; 2] = [BTreeSet::new(), BTreeSet::new()];
    let res = body.resolution();
    let own = face.bounding_box();
    for u in face.uses() {
        for n in u.edge().fins().filter(|n| n.face != f) {
            let Some(g) = body.face(n.face) else { continue };
            // The two faces' reach: where a support's surface must agree with the face's.
            // Without a box only the same record is the same surface.
            let over = g.bounding_box().zip(own).map(|(a, b)| a.union(b));
            for (k, s) in blend.supports().iter().enumerate() {
                let surface = placed
                    .as_ref()
                    .and_then(|v| v.get(k))
                    .unwrap_or_else(|| s.surface());
                // One point set, whatever frame: a support whose face had its seam turned
                // about its axis (the shell's seam step) is the same cylinder on another
                // frame, so its round is still this body's.
                if over.as_ref().map_or_else(
                    || g.surface() == surface,
                    |o| same_surface(g.surface(), surface, o, res),
                ) && let Some(set) = on.get_mut(k)
                {
                    set.insert(n.face);
                }
            }
        }
    }
    let [a, b] = on;
    let (Some(&s1), Some(&s2)) = (a.first(), b.first()) else {
        // Its supports are not beside it: not this body's blend; an ordinary face.
        return Ok(None);
    };
    if a.len() != 1 || b.len() != 1 || s1 == s2 {
        return Err(unsupported(f, BlendWhy::Supports));
    }
    Ok(Some([s1, s2]))
}

/// An analytic round (`LO6`, a chain of this one cylinder or torus) when a face across one of
/// its rulings (a cylinder's lines, a torus's circles) is asked; its supports are those
/// faces, its size the radius of its section. The chain may be of several rounds (put in
/// `linked`), none asked, each on an asked face. Under [`Moves::Turned`] they each lie on one
/// flat that stays instead, and those on no asked face come off and are made again with the
/// rest (row `PF736`): the body turned first and rounded after, its rounds mitred again where
/// a turned side meets one that stays.
/// With `picked`, `f` is read as a round though no face across its rulings is asked: it is
/// asked itself ([`picked`]).
fn analytic(
    body: &Brep,
    f: FaceId,
    radius: Length,
    (asked, moves, linked, picked): (
        &BTreeMap<FaceId, Length>,
        Moves,
        &mut BTreeSet<FaceId>,
        bool,
    ),
    cx: &mut Cx<'_>,
) -> Result<Read, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let surface = face.surface();
    let mut across: BTreeSet<FaceId> = BTreeSet::new();
    for u in face.uses().filter(|u| rules(surface, u.edge().shape())) {
        for n in u.edge().fins().filter(|n| n.face != f) {
            if body.face(n.face).is_some_and(|g| g.surface() != surface) {
                across.insert(n.face);
            }
        }
    }
    // A round of a chain read from another of its rounds comes off with it, on an asked face or
    // not (rows `PF736` under a turn, `PF1381` under an offset).
    let carried = linked.contains(&f);
    if !carried && !picked && !across.iter().any(|g| asked.contains_key(g)) {
        return Ok(None);
    }
    // A round of a chain read from another of its rounds is proved already.
    if linked.contains(&f) {
        across.retain(|g| !linked.contains(g));
    } else {
        let chain = match scx_local::blend::identify(body, f, cx) {
            // A NURBS round read from samples is not offset as a round (yet): offset it as
            // the face it is, as before NURBS rounds were read.
            Ok(Recognised::Found(chain)) if !matches!(chain.how(), Identified::Sampled) => chain,
            Ok(_) => return Ok(None),
            Err(e) => return Err(OffsetError::Local(e)),
        };
        debug_assert!(matches!(
            chain.how(),
            Identified::ByPredicate | Identified::Certified
        ));
        // A circular round over a tight convex corner may be stored as
        // a revolved blend (the major radius is smaller than the tube).
        // Only follow it as part of a certified, constant circular chain
        // on a turning plane. Its rails come from the stored supports.
        let rounds = chain.kinds().iter().zip(chain.circles()).all(|(k, r)| {
            matches!(k, RoundKind::Cylinder | RoundKind::Torus)
                || (moves == Moves::Turned && matches!(k, RoundKind::Blend) && r.is_some())
        });
        // Under a turn a round of the chain that is asked is a drafted face, never carried:
        // the chain that follows is the rest of it (the pin's `collect` reads each blend beside
        // a moved face alone and skips the moved ones; #26102, the gusset's base root round
        // beside its drafted wall root round, row `PF2680`).
        let members: Vec<FaceId> = chain
            .faces()
            .iter()
            .copied()
            .filter(|g| moves == Moves::Offset || !asked.contains_key(g))
            .collect();
        let alone = members == [f];
        // A chain asked whole (a shell's rounds beside the face that stays) is offset round by
        // round, each as itself or dropped, as the pin's extended offset offsets every asked
        // face: its rounds are not carried together.
        let whole = members.iter().all(|g| asked.contains_key(g));
        if !rounds || (!whole && members.iter().any(|g| *g != f && asked.contains_key(g))) {
            return Err(unsupported(f, BlendWhy::Chain));
        }
        if !alone && !whole {
            across.retain(|g| !members.contains(g));
            let stays = across.iter().find(|g| !asked.contains_key(g));
            // The common support can itself turn. Require the same
            // plane on a rail of every member, not just at an end.
            let mut common: BTreeSet<_> = across
                .iter()
                .copied()
                .filter(|g| {
                    asked.contains_key(g)
                        && body
                            .face(*g)
                            .is_some_and(|h| matches!(h.surface(), Surface::Plane(_)))
                })
                .collect();
            let mut needs_common = false;
            // Each of the chain's rounds lies on an asked face; under a turn also on the one
            // that stays, which the others lean against. The rounds end on two faces, or on none
            // in a ring: a further one is a hole's or a pocket's in the rounds, which the heal
            // does not close. Nor does it where they end on a round that is none of the chain's,
            // a cut in its contacts. It is not asked to.
            let mut sides: BTreeSet<FaceId> = BTreeSet::new();
            let mut ends: BTreeSet<FaceId> = BTreeSet::new();
            let mut ring = true;
            for (&id, rails) in chain.faces().iter().zip(chain.supports()) {
                if !members.contains(&id) {
                    continue;
                }
                let Some(g) = body.face(id) else { continue };
                let mut near: BTreeSet<FaceId> = BTreeSet::new();
                // the faces along its own sides, across its rulings
                let mut own: BTreeSet<FaceId> = BTreeSet::new();
                let stored_rails = matches!(g.surface(), Surface::Procedural(_)).then_some(rails);
                for u in g.uses() {
                    let ruling = rules(g.surface(), u.edge().shape());
                    for n in u.edge().fins().filter(|n| n.face != g.id()) {
                        near.insert(n.face);
                        if ruling || stored_rails.is_some_and(|s| s.contains(&n.face)) {
                            sides.insert(n.face);
                            own.insert(n.face);
                        } else {
                            ends.insert(n.face);
                        }
                    }
                }
                // Under an offset the rounds that follow an asked face take the rest of the
                // chain off with them, and the chain is made again on the moved body, as the
                // pin's mitred group comes off whole (row `PF1381`). Under a turn each leans on
                // the flat that stays, or lies between turned faces only (made again on their
                // new edge, as the pin's `collect` takes a round beside moved faces; #26102's
                // wall root round, row `PF2680`), and the whole chain comes off and is made
                // again on the turned body, as the body turned first and rounded after (row
                // `PF736`).
                let between_turned = !own.is_empty() && own.iter().all(|n| asked.contains_key(n));
                if moves == Moves::Turned {
                    common.retain(|s| own.contains(s));
                    needs_common |= !stays.is_some_and(|s| near.contains(s)) && !between_turned;
                }
                ring &= near.iter().filter(|n| members.contains(n)).count() > 1;
            }
            if needs_common && common.is_empty() {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            ends.retain(|n| !sides.contains(n) && !members.contains(n));
            let cut = |n: &FaceId| {
                body.face(*n).is_some_and(|g| {
                    g.uses().any(|u| {
                        rules(g.surface(), u.edge().shape())
                            && u.edge().fins().any(|o| asked.contains_key(&o.face))
                    })
                })
            };
            if moves == Moves::Offset
                && (ends.len() > if ring { 0 } else { 2 } || ends.iter().any(cut))
            {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            linked.extend(members.iter().copied());
        }
    }
    let mut it = across.iter().copied();
    let (Some(s1), Some(s2), None) = (it.next(), it.next(), it.next()) else {
        return Err(unsupported(f, BlendWhy::Supports));
    };
    Ok(Some(([s1, s2], AskSize::Radius(radius), Section::Circle)))
}

/// A NURBS face beside an asked face read as a round at samples, the pin's way (its
/// `OffsetFacesExecutive::collect`, through `identify_fillet`; row `PF1448`): a round alone
/// (no other round across its ends), its ribs rational arcs of one radius, between two faces
/// that meet at an angle. It is taken off and made again at that radius on its supports' new
/// edge, as the pin puts it back; the body is recorded owing [`Owed::FilletRibs`] (in
/// [`follow`]), the proof that its ribs between the samples are the round's.
///
/// Every other reading leaves it an ordinary face, as before NURBS rounds were followed: a
/// face that is no round, a chain, a round of another section or of a varying radius, one
/// whose supports are not two, and a half round between parallel faces (the pin's
/// `at_an_angle`, which skips it too). The pin refuses the chains and other sections
/// (`OffsetFacesRefusal::Unsupported`); scx keeps its ordinary offset there, so no case that
/// built before refuses.
///
/// **Cost.** Only a NURBS face across an edge of an asked face is read: `identify`'s sampled
/// test (its rails' tangency proofs and its ribs at the knots), and for a round two
/// inversions onto it.
fn sampled(
    body: &Brep,
    f: FaceId,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Read, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let beside = face.uses().any(|u| {
        u.edge()
            .fins()
            .any(|n| n.face != f && asked.contains_key(&n.face))
    });
    if !beside {
        return Ok(None);
    }
    let chain = match scx_local::blend::identify(body, f, cx) {
        Ok(Recognised::Found(chain)) => chain,
        Ok(_) => return Ok(None),
        Err(e) => return Err(OffsetError::Local(e)),
    };
    let ([g], [Some(radius)], [on]) = (chain.faces(), chain.circles(), chain.supports()) else {
        return Ok(None);
    };
    let mut on = on.iter().copied();
    let (Some(s1), Some(s2), None) = (on.next(), on.next(), on.next()) else {
        return Ok(None);
    };
    if *g != f || !(asked.contains_key(&s1) || asked.contains_key(&s2)) {
        return Ok(None);
    }
    // The pin's `at_an_angle`: the round's normals at its two rails, within its 2 degree
    // tangency (`TANGENCY_TOL_DEG`) of parallel either way, are a half round's.
    let (n1, n2) = (rail_normal(body, f, s1, cx)?, rail_normal(body, f, s2, cx)?);
    let limit = fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let cos = n1.dot(n2);
    if !(cos > -limit && cos < limit) {
        return Ok(None);
    }
    Ok(Some((
        [s1, s2],
        AskSize::Radius(Length::from_mm(*radius)),
        Section::Circle,
    )))
}

/// The pin's offset rail tangency, degrees (`offset_faces::TANGENCY_TOL_DEG`).
pub(crate) const PIN_TANGENCY_DEG: f64 = 2.0;

/// The normal of the round `f` at the middle of an edge it shares with `support` (one of its
/// rails), as the pin reads it at a rail's middle.
///
/// # Errors
///
/// [`BlendWhy::NoSection`] where the point does not invert onto the round, as the pin refuses
/// (`BlendSectionNotFound`).
pub(crate) fn rail_normal(
    body: &Brep,
    f: FaceId,
    support: FaceId,
    cx: &Cx<'_>,
) -> Result<Vec3, OffsetError> {
    let no_section = || unsupported(f, BlendWhy::NoSection);
    let face = body.face(f).ok_or_else(no_section)?;
    let edge = face
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|n| n.face == support))
        .ok_or_else(no_section)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(no_section());
    };
    let p = curve.point(interval.min() + interval.length() / 2.0);
    let surface = face.surface();
    let foot = surface
        .invert(p, None, None, &mut cx.budget(), cx.stop)
        .map_err(|_| no_section())?;
    surface
        .normal(foot.foot().at, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
        .ok_or_else(no_section)
}

/// Whether an edge of a round runs along it, as its contacts do: a line of a cylinder, a
/// parallel of a torus (a circle about the torus's axis, square to it). A meridian circle of a
/// torus (the tube's section, in a plane through the axis: where a round of a revolved
/// profile's edge ends on the profile's cap) crosses the round as a cylinder's end circle
/// does and is no contact (row PF5384).
pub(crate) fn rules(round: &Surface, edge: &EdgeShape) -> bool {
    match (round, edge) {
        (Surface::Cylinder(_), EdgeShape::Curve { curve, .. }) => matches!(curve, Curve::Line(_)),
        (
            Surface::Torus(t),
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            },
        ) => {
            // the circle's normal along the axis, to the angle a tangent edge is read at
            let (n, axis) = (c.frame().z().as_vec(), t.frame().z().as_vec());
            n.cross(axis).length() <= scx_local::TANGENT_ANGLE
        }
        _ => false,
    }
}

/// A constant round's radius offset by `along` along its own normal: `r - s_0 along`, the
/// first support's side `s_0` (module docs); `None` for a round whose size varies.
pub(crate) fn round_radius(blend: &Blend, along: f64) -> Option<f64> {
    let Size::Constant(r) = blend.size() else {
        return None;
    };
    let [s0, _] = blend.supports();
    Some(r.mm() - s0.side().sign() * along)
}

/// The radius of a constant circular round offset by `d` away from the material, `None`
/// where it collapses.
fn exact_radius(
    body: &Brep,
    f: FaceId,
    d: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Length>, OffsetError> {
    // A stored constant circle: `r - s_0 d`, `d` along the round's own normal (module docs).
    if let Some(Surface::Procedural(p)) = body.face(f).map(scx_brep::Face::surface)
        && let Definition::Blend(b) = p.definition()
    {
        let blend = b.base().blend();
        if !matches!(blend.size(), Size::Constant(_)) {
            return Err(unsupported(f, BlendWhy::NotExact));
        }
        let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
            .map_err(OffsetError::Faces)?
            .first()
            .map_or(d, |m| m.2);
        let r1 = round_radius(blend, along.mm()).unwrap_or(0.0);
        return Ok((r1 > 0.0).then(|| Length::from_mm(r1)));
    }
    let aim = body.resolution().xsect().mm();
    let mut budget = cx.budget();
    let made = match offset_surfaces(body, &[(f, d)], aim, &mut budget, cx.stop) {
        Ok(made) => made,
        Err(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Collapses { .. },
            ..
        }) => return Ok(None),
        Err(e) => return Err(OffsetError::Faces(e)),
    };
    let r = match made.first().map(|m| &m.offset.surface) {
        Some(Surface::Cylinder(c)) => c.radius(),
        Some(Surface::Torus(t)) => t.minor(),
        _ => return Err(unsupported(f, BlendWhy::NotExact)),
    };
    Ok(Some(r))
}

/// The offset of `asks` with the blends they touch carried (module docs), or `None` where
/// they touch none.
pub(crate) fn with_blends(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let carried = found(body, asks, Moves::Offset, Picks::of(offsetting), cx)?;
    if carried.is_empty() {
        return Ok(None);
    }
    carried_offset(body, asks, carried, offsetting, None, cx)
}

/// A step on the body with its blends off and before the move, given the asks left on it:
/// the body it leaves with its changes and report, or `None` where it declines.
pub(crate) type Prepare<'p> = &'p mut dyn FnMut(
    &Brep,
    &[(FaceId, Length)],
    &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError>;

/// The offset of `asks` as [`with_blends`] makes it, with `prepare` run on the body once the
/// blends are off (or on `body` itself where none follows) and the move made on what it
/// leaves; `None` where `prepare` declines.
pub(crate) fn moved_prepared(
    body: &Brep,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    prepare: Prepare<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let carried = found(body, asks, Moves::Offset, Picks::of(offsetting), cx)?;
    // The pin's move without holes knows no picked rounds (#25638: `offset_faces_editing`
    // skips it with one): it declines.
    if carried.iter().any(|c| c.picked) {
        return Ok(None);
    }
    carried_offset(body, asks, carried, offsetting, Some(prepare), cx)
}

/// [`with_blends`] on the blends `carried`, `prepare` (if any) run before the move.
fn carried_offset(
    body: &Brep,
    asks: &[(FaceId, Length)],
    mut carried: Vec<Carried>,
    offsetting: Offsetting<'_>,
    mut prepare: Option<Prepare<'_>>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    // The rounds moved in place are asked with their supports, not taken off.
    let mut rounds: Vec<(FaceId, Length)> = Vec::new();
    carried.retain(|c| match c.route {
        Route::Moved(d) => {
            rounds.push((c.face, d));
            false
        }
        _ => true,
    });
    let gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    let mut rest: Vec<(FaceId, Length)> = asks
        .iter()
        .copied()
        .filter(|(f, _)| !gone.contains(f))
        .collect();
    for &(f, d) in &rounds {
        if asks.iter().all(|&(a, _)| a != f) {
            rest.push((f, d));
        }
    }
    let rounds: Vec<FaceId> = rounds.into_iter().map(|(f, _)| f).collect();
    // The move on `from`, after `prepare`; `None` where it declines.
    let mut step = |from: &Brep, cx: &mut Cx<'_>| -> Result<Option<Done<Offset>>, OffsetError> {
        let Some(prepare) = prepare.as_mut() else {
            return extend_resolved(from, &rest, &rounds, offsetting, cx).map(Some);
        };
        let Some(pre) = prepare(from, &rest, cx)? else {
            return Ok(None);
        };
        let off = extend_resolved(&pre.body, &rest, &rounds, offsetting, cx)?;
        Ok(Some(pre.then(off)))
    };
    if carried.is_empty() {
        return step(body, cx);
    }
    let mut declined = false;
    let done = follow(body, &carried, cx, |removed, cx| {
        if rest.is_empty() {
            return Ok(None);
        }
        let moved = step(removed, cx)?;
        // A declined step ends the route here, before the blends go back (the error is
        // not passed on).
        declined = moved.is_none();
        moved.map(Some).ok_or(OffsetError::NoFaces)
    });
    if declined {
        return Ok(None);
    }
    done.map(Some)
}

/// `body` with the faces `faces` turned by `turn` (a draft onto new surfaces), the blends on
/// them following as they follow an offset (module docs, [`Moves::Turned`]): taken off, the
/// faces turned, each blend made again on its supports' new edge at its recorded size and
/// section. `None` where the faces carry no blend, so the turn runs alone.
pub(crate) fn turned_with_blends<K>(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
    turn: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Option<Done<K>>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    let carried = found(body, &asks, Moves::Turned, Picks::Not, cx)?;
    if carried.is_empty() {
        return Ok(None);
    }
    follow(body, &carried, cx, |removed, cx| {
        turn(removed, cx).map(Some)
    })
    .map(Some)
}

/// The blends that follow `faces` turned by a draft ([`turned_with_blends`]): made again, so
/// never a feature the draft passes (`passed`).
pub(crate) fn turned_blends(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    Ok(found(body, &asks, Moves::Turned, Picks::Not, cx)?
        .into_iter()
        .map(|c| c.face)
        .collect())
}

/// A blend that follows a draft: its face, its supports and a constant round's radius
/// ([`turned_rounds`]).
pub(crate) type TurnedRound = (FaceId, [FaceId; 2], Option<f64>);

/// The blends that follow `faces` turned by a draft ([`turned_with_blends`]), each with its
/// supports and, for a round of constant radius, that radius (the pin's `reached_features`
/// reads `identify_fillet`'s radius of a constant round, #25310; any other blend's reach is
/// not bounded there).
pub(crate) fn turned_rounds(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Vec<TurnedRound>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    Ok(found(body, &asks, Moves::Turned, Picks::Not, cx)?
        .into_iter()
        .map(|c| {
            let r = match (&c.section, &c.size) {
                (Section::Circle, AskSize::Radius(r)) => Some(r.mm()),
                _ => None,
            };
            (c.face, c.supports, r)
        })
        .collect())
}

/// The blends `carried` taken off `body`, the rest moved by `step` (`None`: nothing else
/// moves) and the blends made again on their supports' new edges; gated.
fn follow<K>(
    body: &Brep,
    carried: &[Carried],
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let gone: Vec<_> = carried.iter().map(|c| c.face).collect();
    let removed = scx_local::delete_faces(body, &gone, cx).map_err(OffsetError::Local)?;
    let mut done = rebuild(body, carried, removed.kind(), &[], cx, step)?;
    done.settle(cx.scratch, mark);
    Ok(done)
}

mod turn;
pub(crate) use turn::{Turn, heal, prepare_turn};

// When two old round faces share an edge they meet directly. A swept
// turn would put a new face between them. Recover that choice only at
// the common end of the corresponding new edges. A newly formed turn
// or a turn that already had an intervening patch keeps its own policy.
fn carried_mitres(
    body: &Brep,
    moved: &Brep,
    rounds: &[(EdgeId, FaceId)],
    bridges: &[FaceId],
) -> Vec<scx_blend::EdgeTurn> {
    let mut at = BTreeMap::<VertexId, Vec<(EdgeId, FaceId)>>::new();
    for &(id, face) in rounds {
        if let Some(edge) = moved.edge(id) {
            for vertex in edge.ends() {
                at.entry(vertex).or_default().push((id, face));
            }
        }
    }
    // When healing an upright, two previously separate rim segments
    // now meet across the deleted end patch. Join them with one mitre.
    let adjacent = |a, b| {
        body.face(a)
            .is_some_and(|f| f.uses().any(|u| u.edge().fins().any(|fin| fin.face == b)))
    };
    let mut turns = Vec::new();
    for (vertex, ends) in at {
        let &[(edge, first), (other, second)] = ends.as_slice() else {
            continue;
        };
        if first != second
            && edge != other
            && (adjacent(first, second)
                || bridges
                    .iter()
                    .any(|&patch| adjacent(first, patch) && adjacent(patch, second)))
        {
            turns.push(scx_blend::EdgeTurn {
                edge,
                vertex: Some(vertex),
                turn: scx_blend::TurnChoice::Mitre,
                group: 0,
            });
        }
    }
    turns
}

fn rebuild<K>(
    body: &Brep,
    carried: &[Carried],
    removed: Done<K>,
    bridges: &[FaceId],
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<Done<K>>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let mut budget = cx.budget();
    let gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    // sampled: a NURBS round is carried only as read at samples ([`sampled`]): its ribs
    // between them are not shown to be the round put back (Owed::FilletRibs; the pin's
    // identify_fillet::test_for_fillet_surface_u_or_v).
    let mark = cx.scratch.owed_mark();
    let ribs = |c: &Carried| {
        matches!(
            body.face(c.face).map(scx_brep::Face::surface),
            Some(Surface::Nurbs(_))
        )
    };
    let Done {
        body: mut moved,
        mut changes,
        mut report,
    } = match cx.metered(&mut budget, |cx| step(&removed.body, cx))? {
        None => removed,
        Some(done) => removed.then(done),
    };
    let mut blend_asks: Vec<BlendAsk> = Vec::with_capacity(carried.len());
    let mut rounds = Vec::new();
    let mut asks_linked: Vec<bool> = Vec::with_capacity(carried.len());
    // the asks that put back a round read at samples
    let mut asks_sampled: Vec<bool> = Vec::with_capacity(carried.len());
    // picked rounds whose new radius is under the least their new edge builds at ([`picked`])
    let mut sharp: Vec<FaceId> = Vec::new();
    for (i, c) in carried.iter().enumerate() {
        let no_edge = || unsupported(c.face, BlendWhy::NoEdge);
        // Blends between the same two faces left their edges there together: alike, one blend
        // goes on all of them; else each goes on its own piece.
        let mut beside = carried.iter().enumerate().filter(|(_, o)| {
            o.supports == c.supports || o.supports == [c.supports[1], c.supports[0]]
        });
        let alike = beside
            .clone()
            .all(|(_, o)| o.size == c.size && o.section == c.section && o.route == c.route);
        // One piece of a cut round in a chain puts every edge of its ask in the chain.
        let linked = c.linked || (alike && beside.clone().any(|(_, o)| o.linked));
        if alike && beside.next().is_some_and(|(first, _)| first != i) {
            continue;
        }
        let size = match (c.route, &c.size) {
            // a law round's law starts at the moved edge's vertex, where it keeps the stations
            (Route::Reblend, AskSize::Law(law)) => {
                let edges = made_between(body, &moved, &changes, c.supports);
                let [e] = edges.as_slice() else {
                    return Err(no_edge());
                };
                let (from, against) = law_stations_kept(body, c.face, &moved, *e)
                    .ok_or_else(|| unsupported(c.face, BlendWhy::Size))?;
                // above the wall on stretches only: the moved edge cut where they end, one
                // ask on each, the edge sharp between them (row PF4879)
                if let Some(stretches) = &c.stretches {
                    let (cut, asks) = stretch_asks(&moved, *e, against, stretches, cx)
                        .map_err(OffsetError::Local)?
                        .ok_or_else(|| unsupported(c.face, BlendWhy::Size))?;
                    if let Some(cut) = cut {
                        let done = Done::new(moved, changes, report).then(cut);
                        (moved, changes, report) = (done.body, done.changes, done.report);
                    }
                    for ask in asks {
                        asks_linked.push(false);
                        asks_sampled.push(false);
                        blend_asks.push(ask);
                    }
                    continue;
                }
                let law = if against {
                    (**law).clone().reversed()
                } else {
                    (**law).clone()
                };
                AskSize::Law(Arc::new(law.starting_at(from)))
            }
            (Route::Reblend, _) => c.size.clone(),
            (Route::Exact(Some(r)), _) => AskSize::Radius(r),
            // The round collapses and the edge stays sharp; `with_blends` keeps a round that
            // moves in place out.
            (Route::Exact(None) | Route::Moved(_), _) => continue,
        };
        let mut edges = made_between(body, &moved, &changes, c.supports);
        if !alike {
            let rivals: Vec<FaceId> = carried
                .iter()
                .filter(|o| o.supports.iter().all(|s| c.supports.contains(s)))
                .map(|o| o.face)
                .collect();
            edges = own_piece(body, &moved, (c, &rivals), &gone, &edges).ok_or_else(no_edge)?;
        }
        // An edge the input already had beside neither the blend nor its supports' meet (a
        // sharp edge the move ran a support's edge on into: a tread raised flush with the top
        // beside it, its back edge now one with the top's, rows PF3484, PF3859) would take the
        // round past the stretch it was asked on, onto an edge nobody picked. The new edge is
        // cut where that sharp edge ended, and the round goes on its own stretch alone, ending
        // where its edge runs on into the sharp one (scx-blend's `EndKind::AtSmooth`, a flat
        // end wall): the shape it had. Where that cut is not made exactly, refused, naming it.
        let running: Vec<EdgeId> = edges
            .iter()
            .copied()
            .filter(|&e| !runs_on(body, &changes, c.face, e).is_empty())
            .collect();
        for e in running {
            let olds = runs_on(body, &changes, c.face, e);
            let own = if blend_asks.iter().any(|a| a.edges.contains(&e)) {
                None
            } else {
                own_stretch(body, &moved, e, &olds, cx)?
            };
            let Some((cut, pieces)) = own else {
                return Err(unsupported(c.face, BlendWhy::RunsOn { edge: e }));
            };
            let done = Done::new(moved, changes, report).then(cut);
            (moved, changes, report) = (done.body, done.changes, done.report);
            edges.retain(|&x| x != e);
            edges.extend(pieces);
        }
        // A law runs along one edge.
        if edges.is_empty() || (edges.len() > 1 && matches!(size, AskSize::Law(_))) {
            return Err(no_edge());
        }
        // A picked round under the blend's own floor on its new edge (too close to the edge
        // to change the part, or too narrow to build) is gone, the edge left sharp, as one
        // under the resolution is: decided from the moved edge before the blend is asked.
        if c.picked
            && let AskSize::Radius(r) = size
        {
            let mut under = false;
            for &e in &edges {
                if scx_blend::least_round(&moved, e, r, cx)
                    .map_err(OffsetError::Reblend)?
                    .is_some()
                {
                    under = true;
                    break;
                }
            }
            if under {
                sharp.extend(
                    carried
                        .iter()
                        .filter(|o| {
                            o.face == c.face
                                || (alike
                                    && (o.supports == c.supports
                                        || o.supports == [c.supports[1], c.supports[0]]))
                        })
                        .map(|o| o.face),
                );
                continue;
            }
        }
        if matches!(size, AskSize::Radius(_)) && c.section == Section::Circle {
            rounds.extend(edges.iter().map(|&id| (id, c.face)));
        }
        // The rounds of a chain are one ask, so that they are mitred where they meet.
        let chained = blend_asks
            .iter_mut()
            .zip(&asks_linked)
            .find(|(a, l)| linked && **l && a.size == size && a.section == c.section);
        if let Some((ask, _)) = chained {
            ask.edges.extend(edges);
            continue;
        }
        asks_linked.push(linked);
        // (alike rounds between the same two faces share this ask)
        let shared =
            |o: &&Carried| o.supports == c.supports || o.supports == [c.supports[1], c.supports[0]];
        asks_sampled.push(ribs(c) || (alike && carried.iter().filter(shared).any(ribs)));
        blend_asks.push(BlendAsk {
            edges,
            size,
            section: c.section,
        });
    }
    let mut out = if blend_asks.is_empty() {
        cx.metered(&mut budget, |cx| gate(&moved, cx))?;
        Done::new(moved, changes, report)
    } else {
        // the reblend rolls past a face's far edge, as the pin's session nobody asks to keep
        // it does (row PF3892, `EdgeOverflow::RollPast`)
        let opts = scx_blend::BlendOptions {
            edge_overflow: scx_blend::EdgeOverflow::RollPast,
            edge_turns: carried_mitres(body, &moved, &rounds, bridges),
            ..scx_blend::BlendOptions::default()
        };
        let made = crate::direct::stage(
            cx,
            &mut budget,
            |cx| {
                scx_blend::blend_with(&moved, &blend_asks, &opts, cx).map_err(OffsetError::Reblend)
            },
            |m| Some(&m.done.report),
        )?;
        for m in &made.made {
            if asks_sampled.get(m.ask()) == Some(&true) {
                cx.scratch
                    .owe(Owed::FilletRibs, Some(Entity::Face(m.face())));
            }
        }
        let done = made.done;
        cx.metered(&mut budget, |cx| gate(&done.body, cx))?;
        let new: Vec<FaceId> = done.changes.faces.created.iter().map(|(f, _)| *f).collect();
        let mut out = Done::new(moved, changes, report).then(done.kind());
        restore(body, carried, &new, &mut out);
        out
    };
    out.settle(cx.scratch, mark);
    // A picked round whose new radius is under the resolution, or under the least its new
    // edge builds at, is gone, its edge sharp ([`picked`]).
    for c in carried {
        if c.picked && (c.route == Route::Exact(None) || sharp.contains(&c.face)) {
            out.report.warnings.push(Warning {
                entity: Entity::Face(c.face),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::RoundCollapses,
                },
            });
        }
    }
    Ok(out)
}

/// The moved closed edge `e` of `moved` (the law's run from its vertex, against the law where
/// `against`) cut where the `stretches` of a law less the wall end, and an ask of each
/// stretch's law on its pieces of the edge (row `PF4879`): a law zero at both its ends, its
/// round closing to a point on the edge there (scx-blend's zero ends), the rest of the edge
/// left sharp. A stretch through the edge's vertex is one ask on the two pieces either side of
/// it, the law placed on each by the edge's parameter. `None` where a stretch has no piece of
/// the edge (cut within the vertex's reach of another cut).
#[allow(clippy::type_complexity)]
fn stretch_asks<K>(
    moved: &Brep,
    e: EdgeId,
    against: bool,
    stretches: &[Stretch],
    cx: &mut Cx<'_>,
) -> Result<Option<(Option<Done<K>>, Vec<BlendAsk>)>, scx_local::LocalError> {
    let Some(EdgeShape::Curve { interval, .. }) = moved.edge(e).map(|g| g.shape().clone()) else {
        return Ok(None);
    };
    let (u0, length) = (interval.min(), interval.max() - interval.min());
    // each stretch as shares of the edge from its vertex, `from` in [0, 1), and its law the
    // edge's way
    let on_edge: Vec<(f64, f64, EdgeLaw)> = stretches
        .iter()
        .map(|s| {
            let w = s.to - s.from;
            if against {
                let a = 1.0 - s.to;
                let a = if a < 0.0 { a + 1.0 } else { a };
                (a, a + w, s.law.clone().reversed())
            } else {
                (s.from, s.from + w, s.law.clone())
            }
        })
        .collect();
    let mut cuts: Vec<f64> = on_edge
        .iter()
        .flat_map(|&(a, b, _)| [a, if b > 1.0 { b - 1.0 } else { b }])
        .filter(|&x| x > 0.0 && x < 1.0)
        .collect();
    // from the far end back, so `e` keeps the start and each cut makes one new piece
    cuts.sort_by(|a, b| b.total_cmp(a));
    cuts.dedup();
    let mut done: Option<Done<K>> = None;
    let mut pieces = vec![e];
    for t in cuts {
        let at = done.as_ref().map_or(moved, |d| &d.body);
        let split = scx_local::split_edge(at, e, u0 + t * length, cx)?;
        if let scx_local::SplitAt::Made { edge, .. } = split.at {
            pieces.push(edge);
        }
        let next: Done<K> = split.done.kind();
        done = Some(match done {
            None => next,
            Some(d) => d.then(next),
        });
    }
    let body = done.as_ref().map_or(moved, |d| &d.body);
    // each piece: its id, its start vertex and its share of the edge
    let mut shares: Vec<(EdgeId, VertexId, f64, f64)> = Vec::with_capacity(pieces.len());
    for &x in &pieces {
        let Some(g) = body.edge(x) else {
            return Ok(None);
        };
        let EdgeShape::Curve { interval: i, .. } = g.shape() else {
            return Ok(None);
        };
        let share = |u: f64| (u - u0) / length;
        shares.push((x, g.ends()[0], share(i.min()), share(i.max())));
    }
    let mut asks = Vec::with_capacity(on_edge.len());
    for (a, b, law) in on_edge {
        let w = b - a;
        // the pieces whose middle lies on the stretch, each with the turn it is read at
        let mine: Vec<(EdgeId, VertexId, f64, f64)> = shares
            .iter()
            .filter_map(|&(x, v, lo, hi)| {
                let mid = 0.5 * (lo + hi);
                [0.0, 1.0]
                    .into_iter()
                    .find(|&k| mid + k > a && mid + k < b)
                    .map(|k| (x, v, lo + k, hi + k))
            })
            .collect();
        let law = match mine.as_slice() {
            [] => return Ok(None),
            [(_, v, ..)] => law.starting_at(*v),
            _ => {
                // through the edge's vertex: the law placed on each piece, its start at the
                // piece where the stretch starts
                let Some(&(_, v, ..)) = mine.iter().min_by(|x, y| x.2.total_cmp(&y.2)) else {
                    return Ok(None);
                };
                let mut law = law.starting_at(v);
                for &(x, _, lo, _) in &mine {
                    let turn = lo.floor();
                    let place = [u0 + (a - turn) * length, u0 + (a + w - turn) * length];
                    law = law.placed(x, place);
                }
                law
            }
        };
        asks.push(BlendAsk {
            edges: mine.iter().map(|m| m.0).collect(),
            size: AskSize::Law(Arc::new(law)),
            section: Section::Circle,
        });
    }
    Ok(Some((done, asks)))
}

/// The lineage of the blends made again (the pin's `OffsetFacesExecutive::restore`, step 6 of
/// `OffsetFaces`, row PF4601): each face of `new` (the faces the reblend made, in `out`'s body)
/// beside both supports of a blend of `carried` is that blend made again, the first such blend
/// in `carried`'s order; its edges stand for the blend's old ones: an edge across a support for
/// the blend's rails on that support, one with the face on both sides for its seam, and one
/// across another face for its end edges across that face (or, between two blends made again,
/// for the end edges where those two blends met). `out` is the whole edit from `body`: only the
/// origins of the faces and edges it made are rewritten, so a reference to the old blend or its
/// edges finds the new ones, as the pin's tags carry it. A face beside no carried blend's two
/// supports (a corner patch) keeps what the blend gave it.
fn restore<K>(body: &Brep, carried: &[Carried], new: &[FaceId], out: &mut Done<K>) {
    let final_body = &out.body;
    let changes = &out.changes;
    // where each face of `body` went, among the faces the reblend did not make
    let now = |f: FaceId| -> Vec<FaceId> {
        changes
            .faces
            .kept(f)
            .into_iter()
            .filter(|g| !new.contains(g) && final_body.face(*g).is_some())
            .collect()
    };
    // the faces across edge `e` of `b` from face `f`
    let across = |b: &Brep, e: EdgeId, f: FaceId| -> Vec<FaceId> {
        b.edge(e).map_or_else(Vec::new, |e| {
            e.fins().map(|n| n.face).filter(|&g| g != f).collect()
        })
    };
    // each new face with the carried blend it is
    let mut faces: Vec<(FaceId, &Carried)> = Vec::new();
    for &f in new {
        let Some(face) = final_body.face(f) else {
            continue;
        };
        let beside: BTreeSet<FaceId> = face
            .uses()
            .flat_map(|u| across(final_body, u.edge().id(), f))
            .collect();
        // A mitred round can also end on the support of its neighbour.
        // When both pairs match, prefer the pair meeting along the rails:
        // a circular end on a plane is not a cylinder's line of contact.
        let mut candidates = carried.iter().filter(|c| {
            c.supports
                .iter()
                .all(|&s| now(s).iter().any(|g| beside.contains(g)))
        });
        let first = candidates.next();
        let found = if candidates.next().is_some() {
            let rails: BTreeSet<_> = face
                .uses()
                .filter(|u| rules(face.surface(), u.edge().shape()))
                .flat_map(|u| across(final_body, u.edge().id(), f))
                .collect();
            carried
                .iter()
                .find(|c| {
                    c.supports
                        .iter()
                        .all(|&s| now(s).iter().any(|g| rails.contains(g)))
                })
                .or(first)
        } else {
            first
        };
        if let Some(c) = found {
            faces.push((f, c));
        }
    }
    let mut edges: Vec<(EdgeId, Vec<EdgeId>)> = Vec::new();
    for &(f, c) in &faces {
        let Some(old) = body.face(c.face) else {
            continue;
        };
        let Some(face) = final_body.face(f) else {
            continue;
        };
        for u in face.uses() {
            let e = u.edge().id();
            let others = across(final_body, e, f);
            let olds: Vec<EdgeId> = old
                .uses()
                .map(|u| u.edge().id())
                .filter(|&o| {
                    let was = across(body, o, c.face);
                    match (others.as_slice(), was.as_slice()) {
                        // the seam for the seam
                        ([], []) => true,
                        ([g], [h]) => {
                            // the end edge where two blends made again met
                            match faces.iter().find(|(n, _)| n == g) {
                                Some((_, other)) => *h == other.face,
                                // a rail for the rail on the same support, an end edge for
                                // the end edge on the same face
                                None => now(*h).contains(g),
                            }
                        }
                        _ => false,
                    }
                })
                .collect();
            if !olds.is_empty() && !edges.iter().any(|(x, _)| *x == e) {
                edges.push((e, olds));
            }
        }
    }
    let changes = &mut out.changes;
    for (f, origins) in &mut changes.faces.created {
        if let Some((_, c)) = faces.iter().find(|(n, _)| n == f) {
            *origins = scx_brep::Origins::new(vec![Origin::Face(c.face)]);
        }
    }
    // A reblend may first have been recorded as a piece of a
    // trimmed support. Its new origin supersedes that split too,
    // otherwise selecting the support also selects its own round.
    changes.faces.split.retain_mut(|split| {
        split
            .pieces
            .retain(|id| !faces.iter().any(|(f, c)| f == id && c.face != split.from));
        split.pieces.len() >= 2
    });
    for (e, origins) in &mut changes.edges.created {
        if let Some((_, olds)) = edges.iter().find(|(x, _)| x == e) {
            *origins = scx_brep::Origins::new(olds.iter().map(|&o| Origin::Edge(o)).collect());
        }
    }
}

/// The edges of `moved` between the two faces that taking the blends off `body` made: several
/// where a cut or a carried seam leaves the meeting in pieces (#23106 marks each sharp). An edge
/// the faces already met in, or one that came from such an edge, had no blend and is left out.
fn made_between(body: &Brep, moved: &Brep, changes: &Changes, [a, b]: [FaceId; 2]) -> Vec<EdgeId> {
    let was = |e: EdgeId| {
        body.edge(e)
            .is_some_and(|e| e.fins().any(|n| n.face == a) && e.fins().any(|n| n.face == b))
    };
    // A support is itself in `moved`, or the faces made from it where the move built it
    // anew (a contracting draft's sweep, whose inner wall is the drafted face by lineage), or
    // the face that took it in (a floor raised onto the top beside it, one face there:
    // `passes::joined`, row PF3484).
    let now = |f: FaceId| -> Vec<FaceId> {
        if moved.face(f).is_some() {
            return vec![f];
        }
        changes
            .faces
            .kept(f)
            .into_iter()
            .filter(|&g| moved.face(g).is_some())
            .collect()
    };
    let (a_now, b_now) = (now(a), now(b));
    let mut found = Vec::new();
    for u in a_now
        .iter()
        .filter_map(|&f| moved.face(f))
        .flat_map(scx_brep::Face::uses)
    {
        let e = u.edge();
        let old = was(e.id())
            || changes
                .edges
                .origins(e.id())
                .is_some_and(|o| o.iter().any(|o| matches!(o, Origin::Edge(x) if was(*x))));
        if !old && e.fins().any(|n| b_now.contains(&n.face)) && !found.contains(&e.id()) {
            found.push(e.id());
        }
    }
    found
}

/// The edges of `body` that the edge `e` of the moved body is or took in and that do not
/// border the blend face `blend` there: sharp edges of the input the blend's new edge runs
/// on into ([`BlendWhy::RunsOn`]). Empty where there are none.
fn runs_on(body: &Brep, changes: &Changes, blend: FaceId, e: EdgeId) -> Vec<EdgeId> {
    let absorbed = changes
        .edges
        .merged
        .iter()
        .filter(|m| m.survivor == e)
        .flat_map(|m| m.absorbed.iter().copied());
    core::iter::once(e)
        .chain(absorbed)
        .filter(|&o| {
            body.edge(o)
                .is_some_and(|old| old.fins().all(|n| n.face != blend))
        })
        .collect()
}

/// The straight edge `e` of `moved` cut at the ends of the straight sharp edges `olds` of
/// `body` that lie inside it ([`scx_local::split_edge`]), and the pieces of it that lie on
/// none of them: the stretch the blend was asked on (row PF3859). A sharp edge's end lies
/// inside `e` where it is within its own reach (its recorded accuracy, at least the zone) of
/// the line, strictly between `e`'s ends; a piece lies on a sharp edge where its middle is
/// within the zone of it. `None` where `e` or a sharp edge is not a line, no end lies inside,
/// or the pieces do not part into some on the sharp edges and some off them: the stretch is
/// not told exactly.
#[allow(clippy::type_complexity)]
fn own_stretch<K>(
    body: &Brep,
    moved: &Brep,
    e: EdgeId,
    olds: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Option<(Done<K>, Vec<EdgeId>)>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let line_of = |b: &Brep, x: EdgeId| match b.edge(x).map(|g| g.geometry().shape.clone()) {
        Some(EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        }) => Some((l, interval)),
        _ => None,
    };
    let Some((line, interval)) = line_of(moved, e) else {
        return Ok(None);
    };
    let mut cuts: Vec<f64> = Vec::new();
    let mut sharp = Vec::with_capacity(olds.len());
    for &o in olds {
        let (Some(old), Some(on)) = (body.edge(o), line_of(body, o)) else {
            return Ok(None);
        };
        sharp.push(on);
        for v in old.ends().into_iter().filter_map(|v| body.vertex(v)) {
            let reach = v.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
            let foot = line.closest(v.point());
            if foot.distance <= reach
                && foot.at > interval.min()
                && foot.at < interval.max()
                && cuts
                    .iter()
                    .all(|&t| (line.point(t) - foot.point).length() > reach)
            {
                cuts.push(foot.at);
            }
        }
    }
    if cuts.is_empty() {
        return Ok(None);
    }
    // from the far end back, so `e` keeps the start and each cut makes one new piece
    cuts.sort_by(|a, b| b.total_cmp(a));
    let mut done: Option<Done<K>> = None;
    let mut pieces = vec![e];
    for t in cuts {
        let at = done.as_ref().map_or(moved, |d| &d.body);
        let split = scx_local::split_edge(at, e, t, cx).map_err(OffsetError::Local)?;
        if let scx_local::SplitAt::Made { edge, .. } = split.at {
            pieces.push(edge);
        }
        let next: Done<K> = split.done.kind();
        done = Some(match done {
            None => next,
            Some(d) => d.then(next),
        });
    }
    let Some(done) = done else {
        return Ok(None);
    };
    let on_sharp = |x: EdgeId| {
        let Some((l, i)) = line_of(&done.body, x) else {
            return true;
        };
        let mid = l.point(0.5 * (i.min() + i.max()));
        sharp.iter().any(|(s, si)| {
            let f = s.closest(mid);
            f.distance <= zone && f.at > si.min() && f.at < si.max()
        })
    };
    let own: Vec<EdgeId> = pieces.iter().copied().filter(|&x| !on_sharp(x)).collect();
    if own.is_empty() || own.len() == pieces.len() {
        return Ok(None);
    }
    Ok(Some((done, own)))
}

/// Of `edges`, the pieces of a parted edge of `moved` that the rounds `rivals` of `body` left,
/// the one that the round `c` left: the piece ending on the faces that cap `c`, which the heal
/// and the move keep. `None` unless that pairs every round with one piece and every piece with
/// one round.
fn own_piece(
    body: &Brep,
    moved: &Brep,
    (c, rivals): (&Carried, &[FaceId]),
    gone: &[FaceId],
    edges: &[EdgeId],
) -> Option<Vec<EdgeId>> {
    // Edges end to end (a seam of a support parts them) are one piece.
    let mut pieces: Vec<(Vec<EdgeId>, BTreeSet<VertexId>)> = Vec::new();
    for &e in edges {
        let mut piece = (vec![e], BTreeSet::from(moved.edge(e)?.ends()));
        pieces.retain(|(of, ends)| {
            let apart = ends.is_disjoint(&piece.1);
            if !apart {
                piece.0.extend(of);
                piece.1.extend(ends);
            }
            apart
        });
        pieces.push(piece);
    }
    if pieces.len() != rivals.len() {
        return None;
    }
    let ends: Vec<BTreeSet<FaceId>> = pieces
        .iter()
        .map(|(_, ends)| {
            ends.iter()
                .filter_map(|&v| moved.vertex(v))
                .flat_map(|v| v.edges().flat_map(|e| e.fins().map(|f| f.face)))
                .collect()
        })
        .collect();
    let left = |round: FaceId| -> Option<usize> {
        let caps: BTreeSet<FaceId> = body
            .face(round)?
            .uses()
            .flat_map(|u| u.edge().fins().map(|f| f.face))
            .filter(|f| !c.supports.contains(f) && !gone.contains(f))
            .collect();
        let mut on = (0..ends.len()).filter(|&i| {
            !caps.is_empty() && ends.get(i).is_some_and(|faces| caps.is_subset(faces))
        });
        on.next().filter(|_| on.next().is_none())
    };
    let mine = left(c.face)?;
    let paired = rivals
        .iter()
        .all(|&r| left(r).is_some_and(|i| (i == mine) == (r == c.face)));
    paired.then(|| pieces.swap_remove(mine).0)
}

#[cfg(test)]
mod pf3482 {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Removal, Report};
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;

    use super::*;

    /// Row PF3482: what the turn of the faces under a round says reaches the result once the
    /// round is made again (`follow`). A block's top edge rounded, the top "turned" by a step
    /// that names a feature it removed: the warning stands.
    #[test]
    fn the_turns_warning_survives_the_round_made_again() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = scx_make::block(&f, [10.0; 3].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let top_front = body
            .edges()
            .find(|e| {
                e.bounding_box()
                    .is_some_and(|b| b.min().z > 9.9 && b.max().y < 0.1 && b.max().x > 9.9)
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![top_front],
            size: AskSize::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        };
        let body = scx_blend::blend(&body, &[ask], cx).unwrap().done.body;
        let top = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.bounding_box().is_some_and(|b| b.min().z > 9.9)
            })
            .unwrap()
            .id();
        let named = Warning {
            entity: Entity::Face(FaceId::from_raw(1)),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        };
        let done = turned_with_blends(&body, &[top], cx, |b, cx| {
            let (body, changes) = b.edit().finish(cx.doc).unwrap();
            let mut report = Report::<Offset>::empty(0);
            report.warnings.push(named);
            Ok(Done::new(body, changes, report))
        })
        .unwrap()
        .unwrap();
        assert!(done.report.warnings.contains(&named), "{:?}", done.report);
    }
}
