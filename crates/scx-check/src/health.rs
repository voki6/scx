// Written for solidcorex. Apache-2.0.
//! The health of each NURBS face's surface (row `PT35`): the pin runs
//! `SmBSplineSurface::AssertValid` on the surface of every face it checks (its face test,
//! "Check Face->Surface"); [`run`] runs [`nurbs_health`] on each face whose surface is
//! [`Surface::Nurbs`] and lists each flaw as [`Finding::SurfaceFlaw`].
//!
//! Analytic surfaces are exact by construction and take no test (their domain tests are
//! the B-rep's geometry check, `OutsideDomain` and `FaceWraps`). A procedural surface takes
//! [`procedural_health`]: the generator tests of the pin's revolution and extrusion checks
//! (row `PT44b`), an offset's base tests and self-crossing, a surface in a volume's base
//! surface's tests, and a blend's B-spline tests on its net, as the pin checks its blend
//! surfaces; the rest of those checks are the constructors' refusals.
//!
//! The work charged is each net's size (its control points): the tests are linear in the
//! net, and a refinement and an offset's crossing search are capped by `scx_surface`.
//! Where a sheet has a flat corner we also charge for reading the trim and locating
//! the corners against it. This part belongs to the face and is never memoised by surface.
//!
//! **The memo (row `PF4571`).** A surface's health reads the surface and nothing else (no
//! tolerance, resolution, proofs mode or scope), so its answer is kept in the caller's
//! [`Scratch`], keyed by the surface's record bits: a later check that meets the same surface
//! (a face an operation kept, renumbered or copied, in this body or a later one) reads the
//! answer back. This is the pin's incremental check (solidcore `geom/check_memo.rs`, its
//! `face_clean` gate on the face's `surface_assert_valid`) in scx's memo: the pin keeps a
//! clean bit per 128-bit content digest; here the answer itself is kept, flaws and basis, and
//! a hit needs the full bits equal ([`Scratch::memo`]), so a flawed surface hits too and a
//! sampled verdict replays its `Owed::SurfaceHealth`. A hit charges the recorded work, the
//! same count a recompute charges, so a warm check spends and stops as a cold one.
//!
//! Only a test that runs on a net is kept ([`Tested::kept`]): the rest cost less than their
//! key. The bits are the surface's record ([`scx_record::Record::put`]); a procedural surface adds
//! its net and bound, and the net its definition holds where the test reads that one (a
//! blend's, an offset's), so every value the tests read is in the key. A surface with no
//! record (a kind the format does not write, a value not finite) is tested without the memo.

use std::collections::BTreeSet;

use scx_brep::op::{Memo, Proofs, Scratch, Weigh, bits_key};
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, FaceSide, Use, UseGeom, UvSide, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_record::{Record, Sink, WriteError, Writer};
use scx_surface::{
    Aim, Definition, Flaw, GapError, Health, Procedural, Short, Surface, crossings_beside,
    flat_corner_params, nurbs_health, partials_flat, pcurve_edge_gap, procedural_health,
};

use crate::cross::{box_lower, boxed, speeds};
use crate::error::CheckError;
use crate::findings::Finding;
use crate::gaps::{allowance, reach_mm};
use crate::trims::{BLOCK, pay};

/// A kept verdict.
#[derive(Clone)]
struct Kept(Health);

impl Weigh for Kept {
    fn heap_bytes(&self) -> usize {
        self.0.flaws.len() * size_of::<Flaw>()
    }
}

/// The flaws of the body's NURBS and procedural faces' surfaces, by face id, each surface's
/// verdict read from `scratch` when its bits were tested before, else tested and kept there.
pub(crate) fn run(
    body: &Brep,
    scratch: &mut Scratch,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    scan(body, scratch, proofs, budget, stop, 0..usize::MAX)
}
pub(crate) fn scan(
    body: &Brep,
    scratch: &mut Scratch,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
    range: core::ops::Range<usize>,
) -> Result<Vec<Finding>, CheckError> {
    // Split patches often refer to one immutable in-memory support.
    // Reuse only its raw, pre-trim test within this one scan.
    // Filtering corner and seam findings still belongs to each face.
    let mut last: Option<(&NurbsSurface<3>, Health)> = None;
    let mut out = Vec::new();
    for face in body.faces().skip(range.start).take(range.len()) {
        let surface = face.surface();
        let (tested, work) = match surface {
            Surface::Nurbs(n) => (Tested::Nurbs(n), n.points().points().len()),
            // the generator's tests are within its surface's net
            Surface::Procedural(p) => (Tested::Procedural(p), p.net().points().points().len()),
            _ => continue,
        };
        let work = work as u64;
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let exhausted = |e: Exhausted| CheckError::Exhausted { limit: e.limit };
        let health = if let Surface::Nurbs(n) = surface
            && let Some((owner, value)) = &last
            && same_net(owner, n)
        {
            budget.charge(work).map_err(exhausted)?;
            value.clone()
        } else {
            let health = match tested.kept().then(|| bits(surface)).flatten() {
                None => {
                    budget.charge(work).map_err(exhausted)?;
                    tested.health()
                }
                Some(bits) => {
                    let key = bits_key(&bits);
                    match scratch.memo_under::<Vec<u8>, Kept>(key, bits, proofs) {
                        Memo::Hit(hit) => hit.charge(|w| budget.charge(w).map_err(exhausted))?.0,
                        Memo::Miss(miss) => {
                            budget.charge(work).map_err(exhausted)?;
                            let health = tested.health();
                            miss.keep(scratch, Kept(health.clone()), work);
                            health
                        }
                    }
                }
            };
            if let Surface::Nurbs(n) = surface {
                last = Some((n.as_ref(), health.clone()));
            }
            health
        };
        for mut flaw in health.flaws {
            if matches!(flaw, Flaw::FlatCorner { .. }) {
                let Some(corner) = kept_corner(body, face, flaw, budget, stop)? else {
                    continue;
                };
                flaw = corner;
            }
            if !held_by_seam(body, face, &flaw, budget, stop)? {
                out.push(Finding::SurfaceFlaw {
                    face: face.id(),
                    flaw,
                    basis: health.basis,
                });
            }
        }
    }
    Ok(out)
}

/// `flaws` of `body`, less the creases of the surfaces `base` already has a face on: a crease is
/// the surface's alone, however the edit trimmed the face, and a control-point edit may make one
/// (the pin's `KINKS`). A crease on a surface the edit made stays, and so does every other flaw.
/// So does a crease of a procedural surface: its record holds its definition, whose size nothing
/// here states.
pub(crate) fn less_creases_of(
    flaws: Vec<Finding>,
    body: &Brep,
    base: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let creased = |f: &Finding| match f {
        Finding::SurfaceFlaw {
            face,
            flaw: Flaw::Crease { .. },
            ..
        } => body.face(*face).map(Face::surface),
        _ => None,
    };
    let mut found = Vec::new();
    for f in flaws {
        let own = match creased(&f) {
            Some(s) => record(s, budget, stop)?,
            None => None,
        };
        found.push((f, own));
    }
    // perf: only for a body with a crease
    let had = if found.iter().any(|(_, own)| own.is_some()) {
        records(base.faces().map(Face::surface), budget, stop)?
    } else {
        BTreeSet::new()
    };
    Ok(found
        .into_iter()
        .filter(|(_, own)| own.as_ref().is_none_or(|b| !had.contains(b)))
        .map(|(f, _)| f)
        .collect())
}

/// The [`record`] of each of `surfaces` that has one, every one of them charged.
fn records<'a>(
    surfaces: impl Iterator<Item = &'a Surface>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<Vec<u8>>, CheckError> {
    let mut had = BTreeSet::new();
    for s in surfaces {
        had.extend(record(s, budget, stop)?);
    }
    Ok(had)
}

/// The bits of a surface that is a net; `None` for any other. Charged before it is written: a unit
/// for the look, and one for each control point and knot.
fn record(s: &Surface, budget: &mut Budget, stop: &Stop) -> Result<Option<Vec<u8>>, CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let net = match s {
        Surface::Nurbs(n) => Some(n),
        _ => None,
    };
    let size = net.map_or(0, |n| {
        n.points().points().len() + n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len()
    });
    budget
        .charge(1 + size as u64)
        .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
    Ok(net.and_then(|_| bits(s)))
}

/// Whether `flaw`, of a face on an offset surface, is what a seam edge of the face states (row
/// `PF7493`). A sheet that closes with a corner across its seam has an offset whose two sides
/// part there, or pass each other on the corner's far side, and the one edge that joins them
/// records that gap. Two faces that cross no farther from an edge than its accuracy do not
/// cross ([`crate::cross`], "Depth": the reach they are read at is [`coincidence_reach_3d`] over
/// the accuracies recorded there), and a face that meets itself at a seam is read the same way,
/// at that one edge's own accuracy, or its two uses' bounds where it records none (a gap under
/// two zones, which the uses alone record).
///
/// - [`Flaw::SidesOverlap`]: the two sides run together, as one edge's two uses do. Held where
///   both are proved within the reach of the edge.
/// - [`Flaw::SelfIntersecting`]: held where every crossing of the surface with itself is.
///   [`crossings_beside`] bounds how far any lies from the image of each side of the domain, at
///   the same parameter along it. A use whose pcurve is that side, end to end, takes every such
///   parameter, so the crossing lies within that bound, and the pcurve's gap from the edge, of
///   the edge. The crossing is one point on both sides, so one side's proof is enough.
///
/// The gaps are certified here, whatever is recorded, the rounding of the pcurve's own enclosure
/// added: only the reach is the record's. What is not proved keeps its finding.
fn held_by_seam(
    body: &Brep,
    face: Face<'_>,
    flaw: &Flaw,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    let Surface::Procedural(p) = face.surface() else {
        return Ok(false);
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(false);
    };
    match *flaw {
        Flaw::SidesOverlap { axis } => {
            let Some(sides) = Sides::of(body, face, o.over(), axis) else {
                return Ok(false);
            };
            Ok(sides.within(0, 0.0, budget, stop)? && sides.within(1, 0.0, budget, stop)?)
        }
        Flaw::SelfIntersecting { .. } => {
            for axis in [ParamAxis::U, ParamAxis::V] {
                let Some(sides) = Sides::of(body, face, o.over(), axis) else {
                    continue;
                };
                budget
                    .charge(p.net().points().points().len() as u64)
                    .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
                let Some([low, high]) = crossings_beside(p, axis) else {
                    continue;
                };
                if sides.within(0, low, budget, stop)? || sides.within(1, high, budget, stop)? {
                    return Ok(true);
                }
            }
            Ok(false)
        }
        _ => Ok(false),
    }
}

/// The two sides of a face's domain across one direction, each a use of the same seam edge.
struct Sides<'b> {
    face: Face<'b>,
    edge: Edge<'b>,
    uses: [Use<'b>; 2],
    /// How far each use's pcurve may stand from its side, in space.
    slack: [Ivl; 2],
    /// The reach of what the edge records, in mm.
    reach: f64,
    zone: f64,
}

impl<'b> Sides<'b> {
    /// The sides of `over` across `axis`; `None` where they are not, end to end, the two uses of
    /// one edge.
    fn of(body: &'b Brep, face: Face<'b>, over: Extent2d, axis: ParamAxis) -> Option<Self> {
        let u = [over.x_min(), over.x_max()];
        let v = [over.y_min(), over.y_max()];
        let (across, ends) = match axis {
            ParamAxis::U => (u, v),
            ParamAxis::V => (v, u),
        };
        let [low, high] = across.map(|side| {
            face.uses()
                .find_map(|u| side_slack(&u, axis, side, ends).map(|s| (u, s)))
        });
        let ((low, a), (high, b)) = (low?, high?);
        let edge = low.edge();
        if edge.id() != high.edge().id() || edge.fins().count() != 2 {
            return None;
        }
        let [su, sv] = speeds(face.surface(), over)?;
        let [sk, sc] = match axis {
            ParamAxis::U => [su, sv],
            ParamAxis::V => [sv, su],
        };
        let slack =
            [a, b].map(|[k, c]| Ivl::from(k) * Ivl::from(sk) + Ivl::from(c) * Ivl::from(sc));
        let accuracy = match edge.accuracy() {
            Some(own) => own.acc,
            None => [low.bound(), high.bound()]
                .into_iter()
                .flatten()
                .map(|r| r.acc)
                .fold(Accuracy::ZERO, |x, y| if y > x { y } else { x }),
        };
        let bx = body.bounding_box()?;
        let size = [bx.min(), bx.max()]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0, |m: f64, x| m.max(x.abs()));
        let res = body.resolution();
        Some(Self {
            face,
            edge,
            uses: [low, high],
            slack,
            reach: coincidence_reach_3d(res, accuracy, accuracy, size).mm(),
            zone: res.zone().mm(),
        })
    }

    /// Whether every point within `depth` of side `i`'s image lies within the reach of the edge.
    fn within(
        &self,
        i: usize,
        depth: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CheckError> {
        let (Some(u), Some(&slack), EdgeShape::Curve { curve, .. }) =
            (self.uses.get(i), self.slack.get(i), self.edge.shape())
        else {
            return Ok(false);
        };
        let UseGeom::Pcurve {
            curve: on,
            interval,
        } = u.geom()
        else {
            return Ok(false);
        };
        let room = (Ivl::from(self.reach) - Ivl::from(depth) - slack).lo;
        if !(room.is_finite() && room > 0.0) {
            return Ok(false);
        }
        let aim = Aim::Decide {
            allowance: room,
            width: self.zone / 64.0,
        };
        match pcurve_edge_gap(self.face.surface(), on, curve, interval, aim, budget, stop) {
            Ok(b) => Ok(b.upper() <= room),
            Err(GapError::Undecided { why, .. }) => match why {
                Short::Exhausted(e) => Err(CheckError::Exhausted { limit: e.limit }),
                Short::Stopped => Err(CheckError::Cancelled),
                _ => Ok(false),
            },
            Err(_) => Ok(false),
        }
    }
}

/// How far, across and along, the use's pcurve may stand from being the side of the domain where
/// `axis` is `side` from one of `ends` to the other, the rounding of its enclosures; `None` for a
/// pcurve that is not that side.
fn side_slack(u: &Use<'_>, axis: ParamAxis, side: f64, ends: [f64; 2]) -> Option<[f64; 2]> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let split = |p: Point2<Ivl>| match axis {
        ParamAxis::U => (p.x, p.y),
        ParamAxis::V => (p.y, p.x),
    };
    let (across, _) = split(curve.enclose_over(interval.min(), interval.max()));
    let at = |t: f64| split(curve.point_over(Ivl::from(t))).1;
    let (a, b) = (at(interval.min()), at(interval.max()));
    let (a, b) = if a.mid() <= b.mid() { (a, b) } else { (b, a) };
    let [c0, c1] = ends;
    let across = (across - Ivl::from(side)).mag();
    let along = (a.hi - c0).max(c1 - b.lo).max(0.0);
    let rounding = 1e-12 * (c1 - c0).abs().max(c0.abs()).max(c1.abs()).max(side.abs());
    (across <= rounding && along <= rounding).then_some([across, along])
}

/// The first flat corner a NURBS sheet uses (#2995). The net's health names only
/// the first one, which can be outside while a later one is on the face. The trim
/// must prove a corner outside to discard it, and the rim must be proved to pass it by
/// ([`rim_clears`]). A corner on the rim still counts.
/// A solid's surface check and a procedural surface's base tests stay as they are.
fn kept_corner(
    body: &Brep,
    face: Face<'_>,
    first: Flaw,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Flaw>, CheckError> {
    let corners = flat_corner_params(face.surface());
    if corners.is_empty() {
        return Ok(Some(first));
    }
    if fades_out(body, face, &corners) {
        return Ok(None);
    }
    let Surface::Nurbs(net) = face.surface() else {
        return Ok(Some(first));
    };
    if [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .any(|side| face.shell(side).region().is_solid())
    {
        return Ok(Some(first));
    }
    // The health test uses the knot ends. Do not substitute a rounded period end.
    let (u, v) = (ParamAxis::U, ParamAxis::V);
    if !net.period_meets_knots(u) || !net.period_meets_knots(v) {
        return Ok(Some(first));
    }
    match face.read_region_within(budget, stop) {
        Ok(()) => {}
        Err(CurveError::Exhausted(e)) => return Err(CheckError::Exhausted { limit: e.limit }),
        Err(CurveError::Stopped) => return Err(CheckError::Cancelled),
        Err(_) => return Ok(Some(first)),
    }
    for uv in corners {
        let side = face.contains_uv_by(uv, |work| pay(work, budget, stop))?;
        let off = side == Some(UvSide::Outside)
            && rim_clears(body, face, face.surface().point(uv), budget, stop)?;
        if !off {
            return Ok(Some(Flaw::FlatCorner {
                u_max: uv.x == net.knot_vector(u).ends().1,
                v_max: uv.y == net.knot_vector(v).ends().1,
            }));
        }
    }
    Ok(None)
}

/// The most halvings of an edge in [`rim_clears`]: past them its parameters no longer part.
const HALVINGS: u32 = 48;

/// Whether every edge of `face` is proved to pass `at` by more than its records leave open: the
/// trim's distance from the edge and the edge's own, each at least the zone, and its ends by theirs.
/// The pcurves alone don't tell: a face cut short of a flat corner by less than that ends in it as
/// far as the body states, however clearly the corner lies outside them.
fn rim_clears(
    body: &Brep,
    face: Face<'_>,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    let zone = body.resolution().zone().mm();
    for u in face.uses() {
        let edge = u.edge();
        let reach = allowance(u, zone) + reach_mm(edge.accuracy(), zone);
        let near = |v| {
            body.vertex(v)
                .is_none_or(|x| x.point().distance(at) <= reach_mm(x.accuracy(), zone).max(reach))
        };
        if edge.ends().into_iter().any(near) {
            return Ok(false);
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let poles = match curve {
            Curve::Nurbs(n) => n.knots().len(),
            _ => 0,
        };
        let reading = 1 + (poles / BLOCK) as u64;
        let mut open = vec![(interval.min(), interval.max(), HALVINGS)];
        while let Some((a, b, left)) = open.pop() {
            pay(reading, budget, stop)?;
            if box_lower(at, &boxed(curve.enclose_over(a, b))) > reach {
                continue;
            }
            let mid = f64::midpoint(a, b);
            if left == 0 || !(a < mid && mid < b) || curve.point(mid).distance(at) <= reach {
                return Ok(false);
            }
            open.extend([(a, mid, left - 1), (mid, b, left - 1)]);
        }
    }
    Ok(true)
}

/// Whether every flat corner of `face`'s surface is where a sharp edge fades out into the face
/// (row `PF5177`, Brett D61 12-17): a setback corner across an unselected sharp edge between
/// two rounds ends the edge at its setback point `C*`, where the fill is tangent to both of
/// the edge's faces, so its surface can have no normal there (a [`Flaw::FlatCorner`]). That
/// point is accepted, and only that one: the corner is a vertex of the face, within its
/// reach, with exactly three edges, the face's two and one sharp edge `E` not on the face;
/// the face's two edges run on `E`'s two faces, one each; and the face's edges leave the
/// vertex along `E`'s line, both the same way and `E` the other way (the face's boundary is
/// a cusp closing onto `E`), by the flat-corner test's own angle ([`partials_flat`]). A flat
/// corner anywhere else has no such exemption. On sheets [`kept_corner`] also checks the trim.
fn fades_out(body: &Brep, face: Face<'_>, corners: &[Point2]) -> bool {
    let zone = body.resolution().zone().mm();
    corners.iter().all(|&uv| {
        let at = face.surface().point(uv);
        let mut ends = face.uses().flat_map(|u| u.edge().ends());
        let near = ends.find(|&v| {
            body.vertex(v)
                .is_some_and(|x| x.point().distance(at) <= reach_mm(x.accuracy(), zone))
        });
        near.is_some_and(|v| cusp_onto_edge(body, face.id(), v))
    })
}

/// Whether vertex `v` of face `face` is a cusp of the face closing onto a sharp edge that
/// ends there ([`fades_out`]).
fn cusp_onto_edge(body: &Brep, face: FaceId, v: VertexId) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let edges: Vec<Edge<'_>> = vertex.edges().collect();
    let on_face = |e: &Edge<'_>| e.fins().any(|f| f.face == face);
    let (mine, others): (Vec<Edge<'_>>, Vec<Edge<'_>>) = edges.into_iter().partition(on_face);
    let ([e1, e2], [sharp]) = (mine.as_slice(), others.as_slice()) else {
        return false;
    };
    // the sharp edge's two faces, each holding one of the face's two edges
    let faces: Vec<FaceId> = sharp.fins().map(|f| f.face).collect();
    let [f1, f2] = faces.as_slice() else {
        return false;
    };
    let other = |e: &Edge<'_>| e.fins().map(|f| f.face).find(|f| *f != face);
    let (o1, o2) = (other(e1), other(e2));
    let paired = (o1 == Some(*f1) && o2 == Some(*f2)) || (o1 == Some(*f2) && o2 == Some(*f1));
    if f1 == f2 || !paired {
        return false;
    }
    let (Some(t1), Some(t2), Some(ts)) = (away(*e1, v), away(*e2, v), away(*sharp, v)) else {
        return false;
    };
    partials_flat(t1, t2) && partials_flat(t1, ts) && t1.dot(t2) > 0.0 && t1.dot(ts) < 0.0
}

/// The unit tangent of `e` at its end `v`, pointing away from `v`; `None` for a closed edge,
/// one with no curve or no tangent there.
fn away(e: Edge<'_>, v: VertexId) -> Option<Vec3> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    match e.ends() {
        [s, t] if s == t => None,
        [s, _] if s == v => Some(curve.tangent_dir(interval.min(), Approach::Above)?.as_vec()),
        [_, t] if t == v => Some(-curve.tangent_dir(interval.max(), Approach::Below)?.as_vec()),
        _ => None,
    }
}

/// A surface that takes a health test.
#[derive(Clone, Copy)]
enum Tested<'a> {
    Nurbs(&'a NurbsSurface<3>),
    Procedural(&'a Procedural),
}

impl Tested<'_> {
    /// Whether its verdict is kept: a NURBS surface, and a procedural one whose test runs on
    /// a net (a blend's, an offset's with its crossing search, a surface in a volume's). A
    /// revolution's and an extrusion's tests read a few generator points and a sweep's and a
    /// drafted wall's read nothing, each cheaper than writing the record that keys it
    /// (check_edit-000e52442b89: 48 sweeps, 37M instructions of keys for a test of ~0).
    fn kept(self) -> bool {
        match self {
            Self::Nurbs(_) => true,
            Self::Procedural(p) => matches!(
                p.definition(),
                Definition::Blend(_) | Definition::Offset(_) | Definition::InVolume(_)
            ),
        }
    }

    /// The surface's verdict.
    fn health(self) -> Health {
        match self {
            Self::Nurbs(n) => nurbs_health(n),
            Self::Procedural(p) => procedural_health(p),
        }
    }
}

// Immutable copies of the same support can have distinct addresses.
// Match all geometry represented in the record and both control nets,
// including signed zeros. Unknown formula provenance or a canal falls
// through to the ordinary key. Neither a hash nor surface PartialEq
// suffices to establish this equivalence.
pub(crate) fn same_net(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> bool {
    use scx_nurbs_surface::ParamAxis::{U, V};
    if core::ptr::eq(a, b) {
        return true;
    }
    if !core::ptr::eq(a, a.formula())
        || !core::ptr::eq(b, b.formula())
        || a.canal().is_some()
        || b.canal().is_some()
    {
        return false;
    }
    let exact = |x: &[f64], y: &[f64]| {
        x.len() == y.len() && x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits())
    };
    for axis in [U, V] {
        if a.degree(axis) != b.degree(axis)
            || a.period(axis).map(f64::to_bits) != b.period(axis).map(f64::to_bits)
            || a.knot_vector(axis).is_periodic() != b.knot_vector(axis).is_periodic()
            || !exact(a.knots(axis), b.knots(axis))
        {
            return false;
        }
    }
    for (x, y) in a.side_origins().iter().zip(b.side_origins()) {
        if x != y
            || x.point().map(|p| p.map(f64::to_bits)) != y.point().map(|p| p.map(f64::to_bits))
        {
            return false;
        }
    }
    if !exact(
        a.points().points().as_flattened(),
        b.points().points().as_flattened(),
    ) {
        return false;
    }
    match (
        a.weights(),
        b.weights(),
        a.weighted_points(),
        b.weighted_points(),
    ) {
        (None, None, None, None) => true,
        (Some(w), Some(t), Some(p), Some(q)) => {
            exact(w.points(), t.points())
                && exact(p.points().as_flattened(), q.points().as_flattened())
        }
        _ => false,
    }
}
#[cfg(test)]
mod net_keys {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    fn net(z: f64, w: f64, k: f64) -> NurbsSurface<3> {
        let u = KnotVector::new(1, vec![0., 0., k, 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let p = (0..6)
            .map(|i| [f64::from(i / 2), f64::from(i % 2), z])
            .collect();
        NurbsSurface::new(
            u,
            v,
            Net::new(3, 2, p).unwrap(),
            Some(Net::new(3, 2, vec![w; 6]).unwrap()),
        )
        .unwrap()
    }
    #[test]
    fn exact_record_including_signed_zero_and_weights() {
        let a = net(0., 0.9, 0.3);
        let b = net(0., 0.9, 0.3);
        assert!(same_net(&a, &b));
        for other in [
            net(-0., 0.9, 0.3),
            net(0., 0.9_f64.next_up(), 0.3),
            net(0., 0.9, 0.3_f64.next_up()),
            a.clone().as_piece_of(std::sync::Arc::new(a.clone())),
        ] {
            assert!(!same_net(&a, &other));
        }
    }
}

/// The bits a surface's health reads, `None` when they cannot be written: every value of the
/// surface, so the trims' memo keys a face's surface by them too ([`crate::trims`]).
pub(crate) fn bits(surface: &Surface) -> Option<Vec<u8>> {
    let mut w = Writer::new();
    write(&mut w, surface).ok()?;
    Some(w.finish())
}

fn write(w: &mut Writer, surface: &Surface) -> Result<(), WriteError> {
    surface.put(w)?;
    if let Surface::Procedural(p) = surface {
        procedural(w, p)?;
    }
    Ok(())
}

/// A procedural surface's net and bound, and the net its definition's test reads.
fn procedural(w: &mut Writer, p: &Procedural) -> Result<(), WriteError> {
    p.net().put(w)?;
    w.f64(p.bound())?;
    match p.definition() {
        Definition::Blend(b) => b.net().put(w),
        Definition::Offset(o) => o.net().put(w),
        Definition::InVolume(v) => {
            v.net().put(w)?;
            v.base().put(w)
        }
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Extrusion, Offset, Plane, Procedural, Surface};

    use super::{bits, record, records};
    use crate::error::CheckError;

    /// A wall raised along `along` on the cubic through `pts` (in z = 0).
    fn wall(pts: [[f64; 2]; 4], along: Vec3) -> Surface {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = pts.iter().map(|q| [q[0], q[1], 0.0]).collect();
        let g = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let x = Extrusion::new(&g, unit, along, unit).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(x).unwrap()))
    }

    /// A procedural surface's key holds its definition: the same wall built twice has the
    /// same bits, and a moved generator point or another direction has others.
    #[test]
    fn a_procedural_key_follows_its_definition() {
        let pts = [[0.0, 0.0], [1.0, 0.5], [2.0, 0.5], [3.0, 0.0]];
        let up = Vec3::new(0.0, 0.0, 2.0);
        let own = bits(&wall(pts, up)).unwrap();
        assert_eq!(own, bits(&wall(pts, up)).unwrap());
        let mut moved = pts;
        moved[1][1] += 1e-12;
        assert_ne!(own, bits(&wall(moved, up)).unwrap());
        assert_ne!(own, bits(&wall(pts, Vec3::new(0.0, 0.1, 2.0))).unwrap());
    }
    /// The flat cubic net over the unit square with `n` rows of two points.
    fn flat(n: usize) -> Surface {
        #[allow(clippy::cast_precision_loss)]
        let part = |k: usize, of: usize| k as f64 / of as f64;
        let mut knots = vec![0.0; 4];
        knots.extend((1..n - 3).map(|k| part(k, n - 3)));
        knots.extend([1.0; 4]);
        // the knots' averages, so that `u` is `x`
        let at = |i: usize| (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
        let points = (0..n)
            .flat_map(|i| [[at(i), 0.0, 0.0], [at(i), 1.0, 0.0]])
            .collect();
        let net = Net::new(n, 2, points).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let u = KnotVector::new(3, knots).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// The base's surfaces are paid for one by one, planes too: a net after 1000 planes is not
    /// reached on less, and a stop is seen among them.
    #[test]
    fn the_bases_faces_are_paid_for_before_they_are_read() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let net = flat(8);
        let ask = |grant: u64, stop: &Stop| {
            let planes = std::iter::repeat_n(&plane, 1000);
            let mut budget = Budget::new(grant);
            let had = records(planes.chain([&net]), &mut budget, stop);
            (had, budget.used())
        };
        // 16 points, 12 knots and 4
        let all = 1000 + 1 + 16 + 12 + 4;
        let (had, used) = ask(all, &Stop::new());
        assert_eq!((had.unwrap().len(), used), (1, all));
        for (grant, spent) in [(all - 1, all), (999, 1000), (10, 11)] {
            let (had, used) = ask(grant, &Stop::new());
            assert!(matches!(had, Err(CheckError::Exhausted { .. })), "{grant}");
            assert_eq!(used, spent, "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        let (had, used) = ask(all, &stop);
        assert!(matches!(had, Err(CheckError::Cancelled)));
        assert_eq!(used, 0);
    }

    /// An offset's record holds its dense base under its own net: it is not written, so its crease
    /// stays listed.
    #[test]
    fn an_offsets_base_is_not_written_unpaid() {
        let n = 300;
        let base = flat(n);
        let made = Offset::new(
            base,
            Length::from_mm(0.5),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
            1e-3,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let s = Surface::Procedural(Arc::new(Procedural::new(made.unwrap()).unwrap()));
        assert!(bits(&s).unwrap().len() > 2 * n * 3 * size_of::<f64>());
        let mut budget = Budget::unlimited();
        assert!(record(&s, &mut budget, &Stop::new()).unwrap().is_none());
        assert_eq!(budget.used(), 1);
    }
}
