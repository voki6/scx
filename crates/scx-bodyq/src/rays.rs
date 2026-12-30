// Written for solidcorex. Apache-2.0.
//! Step 2: one ray's nearest hit, and whether it is clean enough to decide.

use core::f64::consts::PI;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceSide, RegionId, ShellId, UvSide};
use scx_curve::{Curve, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Contact, Cylinder, Surface, SurfaceError, TurnedHit, Turns, intersect_curve,
    intersect_line_sampled, read_as, read_stated,
};

use crate::error::{BodyqDefect, BodyqError};
use crate::geom::{
    ABOVE, coincidence, loose, may_reach, recorded, segment_distance, slab, uv_rank,
};

/// The ray directions, tried in this order (72 §12.4 row 2).
///
/// Thirteen unit vectors in general position, chosen by a seeded search that maximised the
/// worst of three margins: each is at least 10.2 degrees from every coordinate plane and
/// every diagonal plane (`x = ±y`, `y = ±z`, `z = ±x`), at least 15.5 degrees from every
/// axis, face diagonal and body diagonal, and no two are within 25.6 degrees of one line
/// (so no two are opposite either). Bodies are drawn in coordinate frames, so their faces,
/// edges and symmetry planes sit in those planes and along those lines; an axis-and-diagonal
/// table is defeated by a body such as a rhombic dodecahedron whose edges and vertices lie
/// on every one of its rays from the centre. Every direction then meets a face of a
/// generic body at a clean crossing for all but a measure-zero set of points.
pub const RAYS: [Vec3; 13] = [
    Vec3::new(-0.19650924642642, 0.4478895998904253, 0.8722264742478959),
    Vec3::new(0.2837483763251629, -0.7929026206230058, -0.5392516046726274),
    Vec3::new(
        0.17781955742845118,
        0.8524331909993891,
        -0.49166844507101426,
    ),
    Vec3::new(0.845623508021843, -0.19481005267242865, 0.4969606886450855),
    Vec3::new(
        -0.8436454464865057,
        -0.48422740528147556,
        -0.23191847834304632,
    ),
    Vec3::new(
        -0.8172256389515528,
        0.5450620560334732,
        -0.18721541099169467,
    ),
    Vec3::new(0.2643857916688676, -0.7962019964165702, 0.5442081716272682),
    Vec3::new(0.5470077413943123, 0.19196595088258755, -0.8148199829142859),
    Vec3::new(
        -0.5151796350444163,
        0.22675539916300705,
        -0.8265421541493981,
    ),
    Vec3::new(
        -0.8445626306734885,
        -0.22371829144610733,
        0.4864813346288955,
    ),
    Vec3::new(0.534897432579003, 0.26859749394763544, 0.8010868385296572),
    Vec3::new(-0.458246972149871, -0.8690469633261113, -0.1864593469074155),
    Vec3::new(0.5469130804085659, 0.8004930975647344, -0.24514665657363194),
];

/// The least `|n . d|` at a clean hit: below it the ray runs so nearly along the face that
/// its side is not read from the sign.
const GRAZE: f64 = 1e-6;

/// What one ray tells.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Cast {
    /// The ray's nearest hit is clean: the point is in this region. `None` when the ray
    /// meets nothing: the point is on the side that reaches infinity.
    Clean(Option<RegionId>),
    /// The ray decides nothing.
    Unclean,
}

/// One place the ray meets a face.
struct Hit {
    t: f64,
    /// Coincidence at the face.
    c: f64,
    /// The region on the start's side, for a clean hit.
    clean: Option<RegionId>,
}

/// How a ray reads the faces it meets.
#[derive(Clone, Copy)]
pub(crate) enum Rays<'l, 'f> {
    /// Every crossing certified, a net that states an estimate read as the mode has it
    /// ([`read_as`]).
    Certified(Proofs),
    /// In a sampled arm, under its licence: a NURBS face by the pin's ray fire, a net as it is
    /// stated ([`read_stated`]).
    Sampled(&'l Licence<'f>),
}

/// Casts the ray `p + t d`, `t` in `[0, len]`, `len` reaching past the body's box; `proofs` says
/// how a net that states an estimate is read ([`read_as`]), every crossing is certified.
pub(crate) fn cast(
    body: &Brep,
    p: Point3,
    d: Vec3,
    len: f64,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cast, BodyqError> {
    cast_read(
        body,
        None,
        p,
        d,
        len,
        Rays::Certified(proofs),
        budget,
        stop,
        None,
    )
}

/// [`cast`] against the faces of the shell `only` alone (every face when `None`), `len`
/// reaching past that shell's box: the region on the start's side of the shell's nearest
/// face, by the same rules for a clean hit (PT304).
pub(crate) fn cast_in(
    body: &Brep,
    only: Option<ShellId>,
    p: Point3,
    d: Vec3,
    len: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cast, BodyqError> {
    cast_read(
        body,
        only,
        p,
        d,
        len,
        Rays::Certified(Proofs::Prove),
        budget,
        stop,
        None,
    )
}

/// [`cast`] in the sampled arm of [`Owed::PointClass`](scx_num::cert::Owed::PointClass) (row
/// PF3769): each NURBS face the ray meets is read by the pin's ray fire
/// ([`intersect_line_sampled`]) instead of the certified search; everything else as [`cast`].
pub(crate) fn cast_sampled(
    licence: &Licence<'_>,
    body: &Brep,
    p: Point3,
    d: Vec3,
    len: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cast, BodyqError> {
    cast_read(
        body,
        None,
        p,
        d,
        len,
        Rays::Sampled(licence),
        budget,
        stop,
        None,
    )
}

/// [`cast_in`], the faces read as `rays` says.
#[allow(clippy::too_many_arguments)]
fn cast_read(
    body: &Brep,
    only: Option<ShellId>,
    p: Point3,
    d: Vec3,
    len: f64,
    rays: Rays<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
    aim: Option<scx_brep::FaceId>,
) -> Result<Cast, BodyqError> {
    let far = p + d * len;
    let Some(span) = Extent3d::spanning(p, far) else {
        return Ok(Cast::Unclean);
    };
    // The faces whose box the ray enters, by where it enters.
    let mut faces: Vec<(f64, Face<'_>)> = body
        .faces_meeting(span)
        .filter(|f| {
            only.is_none_or(|s| {
                f.shell(FaceSide::Back).id() == s || f.shell(FaceSide::Front).id() == s
            })
        })
        .filter_map(|f| match f.bounding_box() {
            Some(b) => slab(&b, p, d, len).map(|(t0, _)| (t0, f)),
            None => Some((0.0, f)),
        })
        .collect();
    faces.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.id().cmp(&b.1.id())));
    if let Some(id) = aim {
        let Some(index) = faces.iter().position(|(_, f)| f.id() == id) else {
            return Ok(Cast::Unclean);
        };
        // Establish an upper bound on the first hit. All earlier
        // candidates remain in their original distance order after it.
        let Some(prefix) = faces.get_mut(..=index) else {
            return Ok(Cast::Unclean);
        };
        prefix.rotate_right(1);
    }
    let ray = BodyqError::Defect(BodyqDefect::Ray);
    let curve = Curve::Line(Line::new(p, d).map_err(|_| ray)?);
    let ce = Extent1d::new(0.0, len).ok_or(ray)?;

    let mut hits: Vec<Hit> = Vec::new();
    // The farthest t a hit could have and still matter: the nearest hit's t plus its
    // coincidence.
    let mut horizon = len;
    for (t0, face) in &faces {
        if *t0 > horizon {
            // A preferred face, if any, was first and its entry is at
            // most len. The remaining candidates are in increasing order.
            break;
        }
        stop.check()?;
        // The face's own accuracy: an edge or vertex near the ray is read below on its own
        // record and makes the cast unclean (research 98, PF2329 S3).
        let c = coincidence(body, face.accuracy());
        let se = face
            .uv_box()
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
        // On the surface's own period, each hit moved back to the box's turn (PF9299). A box
        // that cannot be covered so leaves the ray undecided: a farther hit would be read first.
        let Ok(turns) = Turns::of(face.surface(), &se) else {
            return Ok(Cast::Unclean);
        };
        let se = *turns.window();
        // A procedural face is cast against its net (`BO32c`), `gap` the net's bound.
        let zone = body.resolution().zone().mm();
        let (target, gap) = match rays {
            Rays::Certified(proofs) => read_as(face.surface(), &se, zone, proofs, budget, stop)
                .map_err(|e| BodyqError::of_surface(e, face.id()))?,
            Rays::Sampled(_) => read_stated(face.surface(), &se, zone),
        };
        let res = body.resolution();
        if aim.is_some()
            && let Surface::Nurbs(n) = face.surface()
        {
            // A facing probe may decline cheaply. The ordinary solver
            // remains responsible for all inconclusive configurations.
            if horizon >= len || n.points().points().len() > PROBE_LIMIT {
                return Ok(Cast::Unclean);
            }
            let Curve::Line(line) = &curve else {
                return Ok(Cast::Unclean);
            };
            let guard = (c + gap).next_up();
            let upper = (horizon + guard).next_up();
            budget.charge(n.points().points().len() as u64)?;
            if !guard.is_finite()
                || guard <= 0.
                || !upper.is_finite()
                || aim::hidden(n, se, p, d, line.direction(), upper, guard, stop).is_none()
            {
                return Ok(Cast::Unclean);
            }
            continue;
        }
        let read = match rays {
            Rays::Sampled(licence) => {
                intersect_line_sampled(licence, &curve, &ce, &target, &se, res, budget, stop)
            }
            Rays::Certified(_) => intersect_curve(&curve, &ce, &target, &se, res, budget, stop),
        };
        let found = match read {
            Ok(found) => found,
            // A NURBS face the search cannot decide a box of (a ray through a pole, a
            // root it cannot certify): the ray decides nothing, and the next is tried.
            Err(SurfaceError::Undecided { .. }) => return Ok(Cast::Unclean),
            Err(e) => return Err(BodyqError::of_surface(e, face.id())),
        };
        // A hit that has no place in the box leaves the ray undecided too.
        let Ok(found) = turns.hits(found, body.resolution(), |uv| uv_rank(*face, uv)) else {
            return Ok(Cast::Unclean);
        };
        for h in found {
            let hit = match h {
                TurnedHit::Point {
                    t,
                    uv,
                    home,
                    contact,
                    ..
                } => {
                    let side = face.contains_uv(uv);
                    if side == Some(UvSide::Outside) {
                        continue;
                    }
                    let crossing =
                        contact == Contact::Crossing && side == Some(UvSide::Inside) && t > c;
                    let (clean, c) = if gap > 0.0 {
                        net_crossing(*face, &target, home, d, t, c, gap, crossing)
                    } else {
                        let clean = crossing
                            .then(|| face.surface().normal(home, ABOVE))
                            .flatten()
                            .and_then(|n| {
                                let nd = n.dot(d);
                                (nd.abs() > GRAZE).then(|| behind(*face, nd))
                            });
                        (clean, c)
                    };
                    Hit { t, c, clean }
                }
                TurnedHit::Overlap { t } => Hit {
                    t: t.min(),
                    c: c + gap,
                    clean: None,
                },
            };
            horizon = horizon.min(hit.t + hit.c);
            hits.push(hit);
        }
    }
    hits.sort_by(|a, b| a.t.total_cmp(&b.t));
    let answer = match hits.first() {
        None => None,
        Some(first) => {
            let Some(r) = first.clean else {
                return Ok(Cast::Unclean);
            };
            if hits
                .get(1)
                .is_some_and(|h| h.t <= first.t + first.c.max(h.c))
            {
                return Ok(Cast::Unclean);
            }
            Some(r)
        }
    };
    // No edge or vertex may come within coincidence of the ray before the horizon: there
    // the faces' uv tests may both miss a crossing (a crack), or the nearest hit's face may
    // end just past it.
    let mut edges: Vec<EdgeId> = faces
        .iter()
        .filter(|(t0, _)| *t0 <= horizon)
        .flat_map(|(_, f)| f.uses().map(|u| u.edge().id()))
        .collect();
    edges.sort_unstable();
    edges.dedup();
    let tube = Tube::new(p, d, horizon)?;
    for id in edges {
        let Some(edge) = body.edge(id) else { continue };
        stop.check()?;
        if let Some(b) = edge.bounding_box()
            && slab(&b, p, d, horizon).is_none()
        {
            continue;
        }
        for v in [edge.start(), edge.end()] {
            let cv = coincidence(body, recorded(v.accuracy()));
            if segment_distance(p, d, horizon, v.point()).0 <= cv {
                return Ok(Cast::Unclean);
            }
        }
        if let EdgeShape::Curve { curve, interval } = edge.shape() {
            let ce = coincidence(body, recorded(edge.accuracy()));
            // A traced edge's spans' control boxes, grown by coincidence, that the ray
            // misses before the horizon rule the edge out without the intersection.
            if !may_reach(curve, interval, ce, budget, |b| {
                slab(&loose(b, p, horizon), p, d, horizon).is_some()
            })? {
                continue;
            }
            if tube.meets(curve, interval, ce, body, budget, stop)? {
                return Ok(Cast::Unclean);
            }
        }
    }
    Ok(Cast::Clean(answer))
}

/// The region on the start's side of `face`, for a ray whose direction meets the face's
/// natural normal with dot `nd`: the normal points to the front, so a ray running along it
/// starts behind the face.
fn behind(face: Face<'_>, nd: f64) -> RegionId {
    let from = if nd > 0.0 {
        FaceSide::Back
    } else {
        FaceSide::Front
    };
    face.shell(from).region().id()
}

/// A crossing at `t` (`uv`) of the net `net` of a procedural `face`, `gap` its bound: what
/// it tells and the coincidence it is judged at (`BO32c`).
///
/// The definition lies within `gap` of the net at the same uv, and the net's search (at the
/// zone, `gap` within it) reports every place the ray comes within the zone of the net, so
/// it reports every place the ray meets the definition. Where it reports one transversal
/// crossing, the ray's stretch within the zone of the net holds every crossing of the
/// definition there, and the ray's points before and after that stretch are on the net's two
/// sides and on the definition's same two (each is farther from the net than the gap). The
/// definition's crossing is within `gap / |n . d|` of the net's along the ray, so the hit is
/// judged at its coincidence `c` plus that, and it is clean only where that is within `c`
/// (the ray meets the net at `|n . d| >= gap / c`), the net's normal and the definition's
/// agree in side, and `crossing` (a transversal crossing inside the face, past the start's
/// coincidence) holds. A ray grazing the net within its bound is unclean, never read.
#[expect(
    clippy::too_many_arguments,
    reason = "one hit's reading, as the cast has it"
)]
fn net_crossing(
    face: Face<'_>,
    net: &Surface,
    uv: Point2,
    d: Vec3,
    t: f64,
    c: f64,
    gap: f64,
    crossing: bool,
) -> (Option<RegionId>, f64) {
    let Some(n) = net.normal(uv, ABOVE) else {
        return (None, c + gap / GRAZE);
    };
    let nd = n.dot(d);
    let along = gap / nd.abs().max(GRAZE);
    let agrees = face
        .surface()
        .normal(uv, ABOVE)
        .is_some_and(|m| m.dot(d) * nd > 0.0 && m.dot(d).abs() > GRAZE);
    let clean = (crossing && nd.abs() > GRAZE && along <= c && agrees && t > c + along)
        .then(|| behind(face, nd));
    (clean, c + along)
}

/// The ray's neighbourhood an edge must keep out of: a thin cylinder about it.
struct Tube {
    horizon: f64,
    frame: Frame,
}

impl Tube {
    fn new(p: Point3, d: Vec3, horizon: f64) -> Result<Self, BodyqError> {
        // The axis the ray runs least along is a hint well off it.
        let hint = if d.x.abs() <= d.y.abs() && d.x.abs() <= d.z.abs() {
            Vec3::new(1.0, 0.0, 0.0)
        } else if d.y.abs() <= d.z.abs() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let frame = Frame::new(p, d, hint).ok_or(BodyqError::Defect(BodyqDefect::Ray))?;
        Ok(Self { horizon, frame })
    }

    /// Whether the curve over `interval` comes within `c` of the ray before the horizon:
    /// it meets the cylinder of radius `c` about the ray over that stretch. A curve wholly
    /// inside that cylinder has its ends there, which the vertex test finds.
    #[allow(clippy::too_many_arguments)]
    fn meets(
        &self,
        curve: &Curve,
        interval: &Extent1d,
        c: f64,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BodyqError> {
        let ray = BodyqError::Defect(BodyqDefect::Ray);
        let cyl = Cylinder::new(self.frame, Length::from_mm(c), Sense::Forward).map_err(|_| ray)?;
        let se = Extent2d::from_bounds(0.0, 0.0, 2.0 * PI * c, self.horizon).ok_or(ray)?;
        let hits = match intersect_curve(
            curve,
            interval,
            &Surface::Cylinder(cyl),
            &se,
            body.resolution(),
            budget,
            stop,
        ) {
            Ok(hits) => hits,
            // A root of a NURBS edge the search cannot certify apart from the tube: it may
            // be within coincidence of the ray, so the ray decides nothing.
            Err(SurfaceError::Undecided { .. }) => return Ok(true),
            Err(SurfaceError::Exhausted(x)) => return Err(BodyqError::of_budget(x)),
            Err(SurfaceError::Stopped) => return Err(BodyqError::Cancelled),
            Err(_) => return Err(ray),
        };
        Ok(!hits.is_empty())
    }
}

/// Limit the optional probe to small nets. A miss or an inconclusive
/// enclosure returns to the ordinary rays with their full shares.
pub(crate) const PROBE_LIMIT: usize = 512;

/// Try the target first. The ordinary nearest-hit, competing-face and
/// edge checks still apply to every candidate before the horizon.
pub(crate) fn cast_aim(
    body: &Brep,
    shell: ShellId,
    target: scx_brep::FaceId,
    p: Point3,
    d: Vec3,
    len: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cast, BodyqError> {
    cast_read(
        body,
        Some(shell),
        p,
        d,
        len,
        Rays::Certified(Proofs::Prove),
        budget,
        stop,
        Some(target),
    )
}

mod aim;
