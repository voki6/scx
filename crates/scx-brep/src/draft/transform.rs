// Written for solidcorex. Apache-2.0.
//! A body moved by an affine map (research 63 §6.5 BR6, §6.12): [`Draft::transform`].
//!
//! Each record is mapped by its kind's own edit: a vertex's point by the map, an edge's
//! curve by `Curve::transformed` (CU5) and a face's surface by `Surface::transformed`
//! (SU7). The topology is kept: the same ids, loops, uses and senses. What follows the
//! map:
//!
//! - **Parameters.** An edge's interval moves by its curve's [`ParamShift`]. A use's
//!   pcurve is kept where its surface's [`UvMap`] is the identity and its edge's shift is
//!   none (a sphere, a torus or a NURBS face under any map it takes, a curve that keeps its
//!   parameter): `S'(p(t)) = A S(p(t)) = A C(t) = C'(t)`. Otherwise a line in uv (every
//!   planar line's and every ruling's pcurve, and a pole's segment) is mapped by the
//!   `UvMap`, an affine map of uv that keeps the line a line and its parameter; a conic,
//!   angle line or wave, or NURBS pcurve is mapped by a diagonal `UvMap` as its kind allows
//!   (`mapped`); an exact pcurve through a chart (`OnChart`, a traced edge's) is the moved
//!   curve through the moved chart, its lift carried by the `UvMap` (row PF4213); any other
//!   pcurve is made again by `pcurve_of` on the new curve and surface and moved by whole
//!   periods to start where the `UvMap` takes the old one's start, so the loop keeps its
//!   period window.
//! - **Orientation.** A map whose determinant is negative (a mirror) turns the surface's
//!   natural normal to the image of the old back side: `S_u' x S_v'` is `det(A) A^-T`
//!   times `S_u x S_v` over the `UvMap`'s determinant, positive for every kind. So each
//!   face's two sides swap, and each edge's radial order reverses (counter-clockwise about
//!   the direction becomes clockwise). The loops, use senses and pcurves stay: the uv
//!   orientation is the `UvMap`'s, which keeps it. This is the pin's mirror (the faceuse
//!   shells swap and the radial order of the edge uses reverses).
//! - **Accuracy.** A distance grows by at most the map's largest scale: for a similarity
//!   its scale, otherwise the Frobenius norm of its linear part (an upper bound). Every
//!   recorded bound is that times its reach (the recorded one, or the resolution for
//!   `None`), kept as `None` at or under the resolution. A similarity (a rigid motion, a
//!   mirror, a uniform scale) maps every distance by its scale exactly, so a certificate on
//!   an edge or a vertex, and on a use whose pcurve the map carried exactly (kept, or mapped
//!   by the `UvMap`), stays certified with its bound times the scale, and is kept at any
//!   size, as the identity keeps it (row PF1628: the record says the edge is a fit, which
//!   routes the blend's trace, so a turned body routes as the unmoved one). The kept bound
//!   also takes the map's own arithmetic (row PF1662, [`Rounding`]): the edits build each
//!   image as a similarity once the map is one to [`SIMILAR`], and round the coordinates they
//!   map, so the image of a point `x` is within `lin |x| + base` of `A x + t`. That is added
//!   to the bound at the entity's reach (its farthest point from the origin, plus the origin
//!   of the frame its kind is built on), and the bound's own scale is taken from above. A
//!   certified use on a path sweep (row PF4157) keeps its certificate too: the image keeps
//!   the profile and the motion, its placement composed with the map (`fl(A P)`), so the
//!   image surface stands from the exact image of the old one by that product's rounding
//!   alone, which is added at the use's points ([`placed_error`]); the distance itself is
//!   carried by the scale as for any kind. A certified use on any other procedural face,
//!   whose definition's frames this does not reach, is kept as `Unproven`. Under any other
//!   map, and for a pcurve made again, the certificate read other geometry, so it is kept
//!   as `Unproven`, scaled.
//! - **What a kept certificate reads (row PF4190).** Every claim is a distance between two
//!   images the map rounds on its own: a use's curve and surface, a vertex's point and its
//!   edges' curve ends, and an edge's curve and each of its faces' surfaces. So the rounding
//!   is taken twice, at the farther reach of the two, and an edge's bound reads its faces'
//!   surfaces as a use's does (their frames' origins, a NURBS face's control points, a placed
//!   path sweep's own error); an edge on any other procedural face keeps its certificate as
//!   `Unproven`. A pcurve mapped by a `UvMap` whose products round (a scale not a power of
//!   two) is moved by that rounding, which no bound here reads, so its use keeps a
//!   certificate as `Unproven`, as for a pcurve made again. An intersection claim
//!   ([`Claim::CurveToIntersection`]) says where two surfaces meet, which moves by their
//!   images' rounding over the sine of their angle; no bound here reads that angle. So it is
//!   kept only where both faces' images are exact (a signed permutation whose shift adds to
//!   every frame origin, control point or placement exactly, [`exact_image`]), and is
//!   otherwise kept as the claim on each surface ([`Claim::CurveOnSurfaces`]), certified.
//!
//! - **Refit (04 row 128, FT6).** A cylinder, cone, sphere or torus under a map that is not
//!   a similarity has no image of its kind. Its face becomes the exact NURBS image
//!   `to_nurbs(box)` mapped by its control points, over the box of the face's uses (their
//!   pcurves' certified enclosures, padded by 1/64 of the width where the domain has
//!   room, at most a period in a turn, inside a half turn and on the apex's side of a cone),
//!   with the identity `UvMap`: the image keeps the kind's uv (63 D13). So a pcurve whose
//!   edge's parameter is unshifted is kept, `S'(p(t)) = A S(p(t)) = A C(t) = C'(t)`, and no
//!   pcurve is fitted for it. A shifted one (a circle become an ellipse on its principal
//!   axes) is moved onto the new parameter exactly (FT6b): a line's, an angle line's or
//!   wave's coefficients, a NURBS curve's knots, and an `OnChart`'s own shift
//!   ([`OnChart::reparametrized`](scx_curve::OnChart::reparametrized): the chart's uv of
//!   the old curve at `stretch t' - by`). So no pcurve is fitted and no search runs: the
//!   transform does no budgeted work. A procedural revolution stays refused (`map_not_similar`,
//!   [`ErrorKind::Unsupported`]; 04 PK1), as does a face with no loops whose domain is
//!   unbounded.
//!
//! The transform is all or nothing: every new record is made first and written only when
//! all are, through the draft's writes, so each face's and edge's cells are reset and
//! [`Draft::finish`] reports every moved record as `replaced` with `Touch::Geometry`.

use core::fmt;
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, BoostLine2, Circle2, Curve, Curve2, CurveError, Ellipse2,
    Hyperbola2, Line2, OnChart, ParamShift,
};
use scx_num::cert::{Basis, Cert, Claim, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame2, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::{
    Definition, Motion, PathMotion, PcurveError, Surface, SurfaceError, UvMap, pcurve_of,
};

use super::Draft;
use crate::document::Document;
use crate::id::{EdgeId, Entity, FaceId};
use crate::record::{EdgeShape, EdgeUse, FaceRecord, LoopRecord, MadeOver, UseGeom};

/// Why [`Draft::transform`] refused. The draft is unchanged.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TransformError {
    /// The map has an entry that is not finite.
    MapNotFinite,
    /// The map is not proved regular: it may flatten a direction.
    MapSingular,
    /// An edge's curve is not attached yet.
    Pending {
        /// The edge.
        edge: EdgeId,
    },
    /// A face's surface refused the map, or its refit image could not be made: a procedural
    /// revolution under a map that is not a similarity is [`SurfaceError::NotSimilar`]
    /// (unsupported), as is an analytic face with no loops and an unbounded domain; a refit
    /// box `to_nurbs` refuses gives its cause.
    Surface {
        /// The face.
        face: FaceId,
        /// The surface's refusal.
        cause: SurfaceError,
    },
    /// An edge's curve refused the map.
    Curve {
        /// The edge.
        edge: EdgeId,
        /// The curve's refusal.
        cause: CurveError,
    },
    /// A use's pcurve could not be made on the moved face.
    Pcurve {
        /// The face.
        face: FaceId,
        /// The use's edge.
        edge: EdgeId,
        /// Why `pcurve_of` refused.
        cause: PcurveError,
    },
    /// A use's pcurve is of a kind that cannot follow the face's parameters: a pole's
    /// segment that is not a line, or a pcurve that must move by whole periods and is
    /// neither a line nor an angle line.
    PcurveKind {
        /// The face.
        face: FaceId,
        /// The use's edge.
        edge: EdgeId,
    },
    /// A face's use names an edge the draft does not hold (a dangling reference, which
    /// `finish` would also refuse).
    MissingEdge {
        /// The face.
        face: FaceId,
        /// The missing edge.
        edge: EdgeId,
    },
    /// A point, an interval or an accuracy of the entity overflows under the map.
    Overflow {
        /// The entity.
        entity: Entity,
    },
}

impl TransformError {
    /// The kind: the surface's, curve's or pcurve's own for theirs (so a surface of
    /// revolution under a map that is not a similarity is [`ErrorKind::Unsupported`]),
    /// [`ErrorKind::Unsupported`] for a pcurve kind, and [`ErrorKind::Refused`] otherwise.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface { cause, .. } => cause.kind(),
            Self::Curve { cause, .. } => cause.kind(),
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::PcurveKind { .. } => ErrorKind::Unsupported,
            Self::MapNotFinite
            | Self::MapSingular
            | Self::Pending { .. }
            | Self::MissingEdge { .. }
            | Self::Overflow { .. } => ErrorKind::Refused,
        }
    }

    /// The stable name: the cause's own where there is one (`map_not_similar` for a
    /// surface of revolution under a map that is not a similarity).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::MapNotFinite => "map_not_finite",
            Self::MapSingular => "map_singular",
            Self::Pending { .. } => "edge_pending",
            Self::Surface { cause, .. } => cause.name(),
            Self::Curve { cause, .. } => cause.name(),
            Self::Pcurve { cause, .. } => cause.name(),
            Self::PcurveKind { .. } => "pcurve_kind_unmapped",
            Self::MissingEdge { .. } => "use_edge_missing",
            Self::Overflow { .. } => "transform_overflow",
        }
    }
}

impl fmt::Display for TransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MapNotFinite => f.write_str("transform: the map is not finite"),
            Self::MapSingular => f.write_str("transform: the map is not proved regular"),
            Self::Pending { edge } => write!(f, "transform: edge {edge} has no curve yet"),
            Self::Surface { face, cause } => write!(f, "transform: face {face}: {cause}"),
            Self::Curve { edge, cause } => write!(f, "transform: edge {edge}: {cause}"),
            Self::Pcurve { face, edge, cause } => {
                write!(f, "transform: face {face}, use of edge {edge}: {cause}")
            }
            Self::PcurveKind { face, edge } => write!(
                f,
                "transform: face {face}, use of edge {edge}: this pcurve kind cannot follow \
                 the face's parameters"
            ),
            Self::MissingEdge { face, edge } => {
                write!(
                    f,
                    "transform: face {face} uses edge {edge}, which is not in the draft"
                )
            }
            Self::Overflow { entity } => write!(f, "transform: {entity} overflows"),
        }
    }
}

impl core::error::Error for TransformError {}

type Result<T> = core::result::Result<T, TransformError>;

/// The roundings within which the map is taken as a similarity, as the curve and surface
/// edits take it (research 63 §3.9).
const SIMILAR: f64 = 16.0 * f64::EPSILON;

/// How far the map can stretch a distance, and whether it is a similarity: the scale of a
/// similarity (one within [`SIMILAR`] of one, so a rigid motion leaves every bound as it
/// was), and otherwise the Frobenius norm of the linear part, which is at least its largest
/// singular value.
fn stretch(a: &Affine) -> (f64, bool) {
    let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
    let similar = axes.iter().enumerate().all(|(i, p)| {
        axes.iter().skip(i + 1).all(|q| {
            let (pp, qq, pq) = (p.dot(*p), q.dot(*q), p.dot(*q));
            (pp - qq).abs() <= SIMILAR * (pp + qq) && pq.abs() <= SIMILAR * (pp + qq)
        })
    });
    if similar {
        let k = axes.iter().map(|v| v.length()).sum::<f64>() / 3.0;
        (if (k - 1.0).abs() <= SIMILAR { 1.0 } else { k }, true)
    } else {
        (axes.iter().map(|v| v.dot(*v)).sum::<f64>().sqrt(), false)
    }
}

/// The unit roundoff.
const UNIT: f64 = f64::EPSILON / 2.0;

/// `γ_n = n u / (1 - n u)`, the relative error of an `n`-term inner product in floating
/// point (Higham, *Accuracy and Stability of Numerical Algorithms*, §3.1).
fn gamma(n: f64) -> f64 {
    n * UNIT / (1.0 - n * UNIT)
}

/// What a similarity's edits add to a kept certificate (row PF1662, module docs, Accuracy):
/// the image of a point `x` they build is within `lin |x| + base` of the exact `A x + t`, and
/// a distance grows by at most `scale`.
///
/// - **Rounding.** Each mapped coordinate is a four-term inner product, `t_i + Σ a_ij x_j`,
///   so it is within `γ_4 (|t_i| + Σ |a_ij| |x_j|)`, and the point within
///   `γ_4 (|t| + |A|_F |x|)`. The stretch an edit scales a size by (a square root of a dot
///   product) and that product are within the same `γ_4 |A|_F` per unit of size.
/// - **Similarity.** An edit builds a similarity image (a circle stays a circle, a cylinder a
///   cylinder) once its frame axes' images are square and of one length to [`SIMILAR`]
///   (`|p·p - q·q| <= S (p·p + q·q)`, `|p·q| <= S (p·p + q·q)`): their lengths are then
///   within `S k` of their mean `k` and their cosines within `2 S`, so the frame it builds by
///   Gram-Schmidt has its axes within `S k`, `3 S k` and `5 S k` of their images, and the
///   linear part is within `√35 S k < 6 S k` of the similarity built. That is `6 S k` per unit
///   of distance from the frame's origin, and 0 where the columns are square and of one length
///   exactly (a quarter turn, a power-of-two scale, a mirror in a world plane).
/// - **Scale.** The largest stretch is within `3 S` of `k` for such a map (the Gram matrix's
///   eigenvalues, Gershgorin), and `k` is within `S` of the scale used where it is snapped to
///   one, so `grow (1 + 6 S)` bounds it; `grow (1 + γ_4)` where the columns are exact.
struct Rounding {
    lin: f64,
    base: f64,
    scale: f64,
}

impl Rounding {
    fn new(a: &Affine, grow: f64) -> Self {
        let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
        let exact = axes.iter().enumerate().all(|(i, p)| {
            axes.iter()
                .skip(i + 1)
                .all(|q| p.dot(*q) == 0.0 && p.dot(*p) == q.dot(*q))
        });
        let norm = axes.iter().map(|v| v.dot(*v)).sum::<f64>().sqrt() * (1.0 + gamma(4.0));
        let (drift, spread) = if exact {
            (0.0, gamma(4.0))
        } else {
            (6.0 * SIMILAR * grow, 6.0 * SIMILAR)
        };
        Self {
            lin: drift + gamma(4.0) * norm,
            base: gamma(4.0) * a.translation_part().length() * (1.0 + gamma(4.0)),
            scale: grow * (1.0 + spread),
        }
    }

    /// A kept bound `b` after the map, at an entity whose reach is `r.at`, plus the surface
    /// image's own error `r.own`: rounded up. A claim is a distance between two images (row
    /// PF4190): an edge's curve and each of its faces' surfaces, a vertex's point and its
    /// edges' curve ends, a use's curve and its surface at the pcurve (a pcurve the map
    /// carried exactly, [`Carried::Exact`]). Each is rounded on its own, within `lin at + base`
    /// of its exact image, so the distance takes that twice.
    fn kept(&self, b: f64, r: Reach) -> f64 {
        let rounded = 2.0 * (self.lin * r.at + self.base);
        let kept = (b * self.scale + rounded) * (1.0 + gamma(4.0));
        if r.own == 0.0 {
            kept
        } else {
            (kept + r.own) * (1.0 + gamma(1.0))
        }
    }
}

/// Where a kept certificate reads the map's arithmetic ([`Rounding::kept`]).
#[derive(Debug, Clone, Copy)]
struct Reach {
    /// How far the geometry the images are built from reaches (module docs, Accuracy).
    at: f64,
    /// How far the image surface's own definition stands from the map's exact image of the
    /// old one at the entity's points, past what `at` covers: 0 but for a placed path sweep,
    /// whose placement is composed with the map ([`placed_error`]).
    own: f64,
}

/// How far a placed path sweep's image, placed by `fl(A P)` (the map `a` composed with its
/// placement `p` in floating point, as the surface's image is built), stands
/// from the exact image `A (P x0 + t_P) + t_A` of the old surface at its points `x` within
/// `near` of the origin, where `x = P x0 + t_P` (row PF4157). The unplaced point `x0` is
/// evaluated alike on both sides, so the gap is the composition's rounding only:
///
/// - each column of the linear part is a three-term product, within `γ_3 |A| |p_j|`, so the
///   whole is within `γ_3 |A|_F |P|_F |x0|`; the shift, `fl(A t_P) + t_A`, within
///   `γ_4 (|A|_F |t_P| + |t_A|)`;
/// - `|x0| <= |x - t_P| / σ_min(P)` and `σ_min >= |det P| / (σ_1 σ_2) >= 2 |det P| / |P|_F²`.
///
/// 0 for the identity placement (`A I` is `A` exactly); `None` where `P`'s determinant is not
/// proved away from 0. Every sum and product is an interval, so the answer is rounded up.
fn placed_error(a: &Affine, p: &Affine, near: f64) -> Option<f64> {
    if *p == Affine::IDENTITY {
        return Some(0.0);
    }
    let v = |w: Vec3| [Ivl::from(w.x), Ivl::from(w.y), Ivl::from(w.z)];
    let dot = |x: [Ivl; 3], y: [Ivl; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let frob = |m: &Affine| {
        let axes = [m.x_axis(), m.y_axis(), m.z_axis()].map(v);
        axes.iter()
            .map(|&x| dot(x, x))
            .fold(Ivl::from(0.0), |s, q| s + q)
    };
    let [px, py, pz] = [p.x_axis(), p.y_axis(), p.z_axis()].map(v);
    let cross = [
        py[1] * pz[2] - py[2] * pz[1],
        py[2] * pz[0] - py[0] * pz[2],
        py[0] * pz[1] - py[1] * pz[0],
    ];
    let det = dot(px, cross);
    let det_lo = if det.lo > 0.0 {
        det.lo
    } else if det.hi < 0.0 {
        -det.hi
    } else {
        return None;
    };
    let (af, pf2) = (frob(a).sqrt(), frob(p));
    let tp = dot(v(p.translation_part()), v(p.translation_part())).sqrt();
    let ta = dot(v(a.translation_part()), v(a.translation_part())).sqrt();
    let x0 = pf2 * (Ivl::from(near) + tp) / (Ivl::from(2.0) * Ivl::from(det_lo));
    let own = Ivl::from(gamma(3.0)) * af * pf2.sqrt() * x0 + Ivl::from(gamma(4.0)) * (af * tp + ta);
    own.hi.is_finite().then_some(own.hi)
}

/// An edge's reach ([`curve_reach`] over its interval); `None` for a collapsed edge, which
/// has no curve.
fn edge_reach(g: &crate::record::EdgeGeom) -> Option<f64> {
    match &g.shape {
        EdgeShape::Curve { curve, interval } => Some(curve_reach(curve, *interval)),
        EdgeShape::Collapsed => None,
    }
}

/// How far the geometry a curve's image is built from reaches over `over`: its farthest
/// point from the origin there (a NURBS curve's control hull there, whose points the map
/// rounds), plus the origin of the frame a line or conic is built on, `|x - o| <= |x| + |o|`.
fn curve_reach(curve: &Curve, over: Extent1d) -> f64 {
    let b = curve.enclose_over(over.min(), over.max());
    let (x, y, z) = (b.x.mag(), b.y.mag(), b.z.mag());
    let far = (x * x + y * y + z * z).sqrt();
    let origin = match curve {
        Curve::Line(l) => l.origin().to_vec().length(),
        Curve::Circle(c) => c.frame().origin().to_vec().length(),
        Curve::Ellipse(c) => c.frame().origin().to_vec().length(),
        Curve::Parabola(c) => c.frame().origin().to_vec().length(),
        Curve::Hyperbola(c) => c.frame().origin().to_vec().length(),
        _ => 0.0,
    };
    (far + origin) * (1.0 + gamma(4.0))
}

/// How far the geometry a surface's image is built from reaches about points `near` from the
/// origin: `near` plus the origin of an analytic kind's frame, or a NURBS surface's farthest
/// control point; `near` for a path sweep, whose own error is apart ([`surface_own`]). `None`
/// for any other procedural surface, whose definition's frames are not read here.
fn surface_reach(surface: &Surface, near: f64) -> Option<f64> {
    let origin = |f: &scx_num::frame::Frame| f.origin().to_vec().length();
    let r = match surface {
        Surface::Plane(s) => near + origin(s.frame()),
        Surface::Cylinder(s) => near + origin(s.frame()),
        Surface::Cone(s) => near + origin(s.frame()),
        Surface::Sphere(s) => near + origin(s.frame()),
        Surface::Torus(s) => near + origin(s.frame()),
        Surface::Nurbs(n) => n
            .points()
            .points()
            .iter()
            .map(|p| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt())
            .fold(near, f64::max),
        // A path sweep: the curve's rounding at `near`, its own image's error apart
        // ([`surface_own`]).
        Surface::Procedural(_) if path_motion(surface).is_some() => near,
        _ => return None,
    };
    Some(r * (1.0 + gamma(4.0)))
}

/// The surface image's own error at points within `near` of the origin ([`Reach::own`]): a
/// placed path sweep's ([`placed_error`]), 0 for the kinds [`surface_reach`] covers; `None`
/// for any other procedural surface, whose definition's frames are not read here.
fn surface_own(surface: &Surface, a: &Affine, near: f64) -> Option<f64> {
    match surface {
        Surface::Procedural(_) => placed_error(a, path_motion(surface)?.place(), near),
        _ => Some(0.0),
    }
}

/// A path sweep's motion; `None` for any other surface.
fn path_motion(surface: &Surface) -> Option<&PathMotion> {
    let Surface::Procedural(q) = surface else {
        return None;
    };
    match q.definition() {
        Definition::Sweep(s) => match s.motion() {
            Motion::Path(m) => Some(m),
            _ => None,
        },
        _ => None,
    }
}

/// Whether the linear part is a signed permutation: each axis's image a world axis or its
/// negation, each world axis taken once. Its products and sums are then exact (each
/// coordinate of `A x` is one of `x`'s, maybe negated), so only the shift can round.
fn signed_permutation(a: &Affine) -> bool {
    let axes = [a.x_axis(), a.y_axis(), a.z_axis()].map(|v| [v.x, v.y, v.z]);
    let mut taken = [false; 3];
    axes.iter().all(|v| {
        let mut ones = v.iter().enumerate().filter(|(_, x)| **x != 0.0);
        match (ones.next(), ones.next()) {
            (Some((i, x)), None) if x.abs() == 1.0 => {
                let fresh = taken.get(i).is_some_and(|t| !t);
                if let Some(t) = taken.get_mut(i) {
                    *t = true;
                }
                fresh
            }
            _ => false,
        }
    })
}

/// Whether `a` moves `x` (a point, or a placement's shift) exactly: `A x + t` with no
/// rounding, for a signed permutation `a`, whose `A x` is exact. Each coordinate's sum is
/// checked by its error term (Knuth's two-sum), which is 0 only for an exact sum.
fn moves_exactly(a: &Affine, x: Vec3) -> bool {
    let (ax, t) = (a.apply_vec(x), a.translation_part());
    [(ax.x, t.x), (ax.y, t.y), (ax.z, t.z)]
        .iter()
        .all(|&(p, q)| {
            let s = p + q;
            let bb = s - p;
            s.is_finite() && (p - (s - bb)) + (q - bb) == 0.0
        })
}

/// Whether the face's surface image under the signed permutation `a` is the exact image of
/// the old one (row PF4190): the frame an analytic kind is built on moved exactly (its axes
/// are, [`Frame::transformed`](scx_num::frame::Frame::transformed)'s exact path), every
/// control point of a polynomial NURBS surface moved exactly (a rational one's homogeneous
/// points are formed again from the moved points, so only an unshifted map keeps them), a
/// path sweep's placement shift moved exactly (`A P`'s columns are). False for any other
/// procedural surface, whose definition's frames are not read here.
fn exact_image(surface: &Surface, a: &Affine) -> bool {
    let unshifted = a.translation_part() == Vec3::ZERO;
    let frame = |f: &scx_num::frame::Frame| moves_exactly(a, f.origin().to_vec());
    match surface {
        Surface::Plane(s) => frame(s.frame()),
        Surface::Cylinder(s) => frame(s.frame()),
        Surface::Cone(s) => frame(s.frame()),
        Surface::Sphere(s) => frame(s.frame()),
        Surface::Torus(s) => frame(s.frame()),
        Surface::Nurbs(n) if n.weights().is_some() => unshifted,
        Surface::Nurbs(n) => n
            .points()
            .points()
            .iter()
            .all(|p| moves_exactly(a, Vec3::new(p[0], p[1], p[2]))),
        _ => path_motion(surface).is_some_and(|m| moves_exactly(a, m.place().translation_part())),
    }
}

/// An edge's record with its intersection claim kept as the claim on each surface (row
/// PF4190, as a face moved under the edge keeps it, `scx-blend`'s `farther`); any other
/// record as it is.
fn on_surfaces(rec: Arc<Recorded>) -> Arc<Recorded> {
    let demoted = |c: Cert| match c.claim {
        Claim::CurveToIntersection => Some(Cert {
            claim: Claim::CurveOnSurfaces,
            ..c
        }),
        _ => None,
    };
    let basis = match rec.basis {
        Basis::Certified(c) => demoted(c).map(Basis::Certified),
        Basis::Unproven(c) => demoted(c).map(Basis::Unproven),
        Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. } => None,
    };
    match basis {
        Some(basis) => Arc::new(Recorded {
            acc: rec.acc,
            basis,
        }),
        None => rec,
    }
}

/// The sign of the linear part's determinant, for a map proved regular.
fn mirrors(a: &Affine) -> bool {
    let (x, y, z): (Vec3, Vec3, Vec3) = (a.x_axis(), a.y_axis(), a.z_axis());
    x.dot(y.cross(z)) < 0.0
}

/// The recorded bounds after the map.
struct Bounds {
    grow: f64,
    /// The map is a similarity: it scales every distance by `grow` exactly.
    similar: bool,
    zone: Length,
    /// `None`'s image where the map stretches: one record shared by every entity.
    widened_zone: Option<Arc<Recorded>>,
    /// What the map's arithmetic adds to a kept certificate.
    rounding: Rounding,
    /// The linear part is a signed permutation ([`signed_permutation`]).
    permutes: bool,
}

impl Bounds {
    fn new(a: &Affine, zone: Length) -> Option<Self> {
        let (grow, similar) = stretch(a);
        let rounding = Rounding::new(a, grow);
        let widened = zone * grow;
        let widened_zone = if grow > 1.0 {
            Some(Arc::new(Recorded {
                acc: Accuracy::new(widened)?,
                basis: Basis::Measured,
            }))
        } else {
            None
        };
        Some(Self {
            grow,
            similar,
            zone,
            widened_zone,
            rounding,
            permutes: signed_permutation(a),
        })
    }

    /// The image of an edge's or a vertex's record: [`Bounds::map_use`]'s for geometry the map
    /// carried exactly, `None` where the map changed it and took it within the resolution
    /// (never for a Sampled or Deferred record: dropping it would read as a bound; never for a certificate
    /// a similarity keeps: the identity keeps it at any size, module docs).
    fn map(
        &self,
        rec: Option<&Arc<Recorded>>,
        entity: Entity,
        reach: impl FnOnce() -> Option<Reach>,
    ) -> Result<Option<Arc<Recorded>>> {
        let image = self.map_use(rec, entity, Carried::Exact, reach)?;
        let changed =
            rec.is_some_and(|r| self.grow != 1.0 || matches!(r.basis, Basis::Certified(_)));
        Ok(image.filter(|r| {
            !changed
                || r.acc.length().mm() > self.zone.mm()
                || r.basis.owes().is_some()
                || matches!(r.basis, Basis::Certified(_))
        }))
    }

    /// A use's bound after the map, kept at any size: a use's `None` says its pcurve is exact
    /// (01 §2.1). A certificate stays one under a similarity where `carried` is
    /// [`Carried::Exact`] and `reach` gives the entity's reach (module docs): its bound then
    /// takes the map's arithmetic ([`Rounding::kept`]), and the surface image's own error
    /// where its definition is rebuilt from mapped data ([`Reach::own`]). `reach` is read only
    /// for such a certificate. `Overflow` naming `entity` where the scaled bound is not finite.
    fn map_use(
        &self,
        rec: Option<&Arc<Recorded>>,
        entity: Entity,
        carried: Carried,
        reach: impl FnOnce() -> Option<Reach>,
    ) -> Result<Option<Arc<Recorded>>> {
        let Some(rec) = rec else {
            return Ok(self.widened_zone.clone());
        };
        let certified = matches!(rec.basis, Basis::Certified(_));
        let kept_at = if self.similar && carried == Carried::Exact && certified {
            reach()
        } else {
            None
        };
        if self.grow == 1.0 && !certified {
            return Ok(Some(Arc::clone(rec)));
        }
        let (acc, basis) = match (rec.basis, kept_at) {
            (Basis::Certified(mut c), Some(r)) => {
                c.bound = Length::from_mm(self.rounding.kept(c.bound.mm(), r));
                let acc = self.rounding.kept(rec.acc.length().mm(), r);
                (Length::from_mm(acc), Basis::Certified(c))
            }
            (Basis::Certified(mut c) | Basis::Unproven(mut c), _) => {
                c.bound = c.bound * self.grow;
                (rec.acc.length() * self.grow, Basis::Unproven(c))
            }
            (b, _) => (rec.acc.length() * self.grow, b),
        };
        let acc = Accuracy::new(acc).ok_or(TransformError::Overflow { entity })?;
        Ok(Some(Arc::new(Recorded { acc, basis })))
    }

    /// The length a bound reaches: the recorded one, at least the resolution.
    fn reach(&self, rec: Option<&Arc<Recorded>>) -> Length {
        rec.map_or(self.zone, |r| r.acc.length().max(self.zone))
    }
}

/// An edge's new geometry part, and how its parameter moved.
pub(super) struct EdgeImage {
    pub(super) id: EdgeId,
    pub(super) shape: EdgeShape,
    pub(super) accuracy: Option<Arc<Recorded>>,
    pub(super) shift: ParamShift,
}

impl Draft {
    /// Moves the whole body by `a`, in place: every vertex, edge and face mapped by its
    /// kind's edit, the topology kept, and under a mirror each face's sides swapped and each
    /// edge's radial order reversed (module docs). Recorded bounds scale with the map, the
    /// resolution taken from `doc` for those within it.
    ///
    /// The identity writes nothing. A [`Draft::finish`] after it reports every record the
    /// map moved as replaced with [`Touch::Geometry`](crate::Touch::Geometry).
    ///
    /// # Errors
    ///
    /// [`TransformError`], leaving the draft unchanged: a map not finite or not proved
    /// regular, an edge with no curve, and a record whose edit refuses the map, among them
    /// a procedural revolution under a map that is not a similarity (`map_not_similar`,
    /// unsupported).
    pub fn transform(&mut self, a: &Affine, doc: &Document) -> Result<()> {
        self.transform_records(a, *doc, |_| true)
    }

    /// Translate the given faces and their bounding edges and vertices once.
    /// As with other draft writes, the caller must reconnect the rest of the
    /// body before finishing. In particular, remake the uses of shared edges
    /// on the stationary surfaces and retrim edges ending on moved vertices.
    ///
    /// # Errors
    ///
    /// As for [`Self::transform`]. Only live faces in the selection are moved.
    pub fn translate_patch(
        &mut self,
        faces: &BTreeSet<FaceId>,
        delta: Vec3,
        doc: &Document,
    ) -> Result<()> {
        let mut selected = BTreeSet::new();
        for &id in faces {
            let Some(f) = self.face(id) else { continue };
            selected.insert(Entity::Face(id));
            for u in f.uses() {
                let edge = u.record().edge;
                if selected.insert(Entity::Edge(edge))
                    && let Some(e) = self.edge(edge)
                {
                    selected.extend(e.ends().map(Entity::Vertex));
                }
            }
        }
        self.transform_records(&Affine::translation(delta), *doc, |id| {
            selected.contains(&id)
        })
    }

    fn transform_records(
        &mut self,
        a: &Affine,
        doc: Document,
        take: impl Fn(Entity) -> bool,
    ) -> Result<()> {
        if *a == Affine::IDENTITY {
            return Ok(());
        }
        if !a.is_finite() {
            return Err(TransformError::MapNotFinite);
        }
        if !a.is_regular(0.0).is_yes() {
            return Err(TransformError::MapSingular);
        }
        if let Some(&edge) = self.pending.first() {
            return Err(TransformError::Pending { edge });
        }
        let mirror = mirrors(a);
        let zone = doc.resolution().zone();
        let bounds = Bounds::new(a, zone).ok_or(TransformError::MapNotFinite)?;

        // The faces that use an edge, as its radial fins name them.
        let faces_of = |e: EdgeId| {
            self.t
                .adjacency
                .get(e)
                .into_iter()
                .flat_map(|adj| adj.fins.iter().map(|fin| fin.face))
        };

        // The faces whose images are exact, read once each (only a signed permutation has
        // any).
        let exact_faces: BTreeSet<FaceId> = if bounds.permutes {
            self.t
                .faces
                .iter()
                .filter(|(_, f)| exact_image(&f.surface, a))
                .map(|(id, _)| id)
                .collect()
        } else {
            BTreeSet::new()
        };

        // Make every new record first: nothing is written unless all are made.
        let vertices = self
            .t
            .vertices
            .iter()
            .filter(|(id, _)| take((*id).into()))
            .map(|(id, v)| {
                let overflow = || TransformError::Overflow { entity: id.into() };
                let point = a.apply(v.point);
                if !point.is_finite() {
                    return Err(overflow());
                }
                // A vertex's claim reads its point and the ends of its edges' curves.
                let reach = || {
                    let point = v.point.to_vec().length() * (1.0 + gamma(4.0));
                    let edges = self.t.edges.iter().filter(|(_, g)| g.ends.contains(&id));
                    let at = edges
                        .filter_map(|(_, g)| edge_reach(g))
                        .fold(point, f64::max);
                    Some(Reach { at, own: 0.0 })
                };
                let accuracy = bounds.map(v.accuracy.as_ref(), id.into(), reach)?;
                Ok((id, point, accuracy))
            })
            .collect::<Result<Vec<_>>>()?;
        let edges = self
            .t
            .edges
            .iter()
            .filter(|(id, _)| take((*id).into()))
            .map(|(id, g)| {
                let overflow = || TransformError::Overflow { entity: id.into() };
                let (shape, shift) = match &g.shape {
                    EdgeShape::Curve { curve, interval } => {
                        let (curve, shift) = curve
                            .transformed(a)
                            .map_err(|cause| TransformError::Curve { edge: id, cause })?;
                        let interval = shift.extent(*interval).ok_or_else(overflow)?;
                        (EdgeShape::Curve { curve, interval }, shift)
                    }
                    EdgeShape::Collapsed => (EdgeShape::Collapsed, ParamShift::NONE),
                };
                // The edge's claim reads its curve and its faces' surfaces near it (row PF4190):
                // both images' reach, and each surface image's own error. A collapsed edge has
                // no curve to build; its faces are read at its vertex.
                let reach = || {
                    let near = edge_reach(g).or_else(|| {
                        let v = self.t.vertices.get(g.ends[0])?;
                        Some(v.point.to_vec().length() * (1.0 + gamma(4.0)))
                    })?;
                    let off = g.accuracy.as_deref().map_or(0.0, |r| r.acc.length().mm());
                    let points = (near + off) * (1.0 + gamma(1.0));
                    let mut r = Reach { at: near, own: 0.0 };
                    for f in faces_of(id) {
                        let surface = &self.t.faces.get(f)?.surface;
                        r.at = r.at.max(surface_reach(surface, points)?);
                        r.own = r.own.max(surface_own(surface, a, points)?);
                    }
                    Some(r)
                };
                let accuracy = bounds.map(g.accuracy.as_ref(), id.into(), reach)?;
                // Where the two surfaces meet moves by up to their images' error over the
                // sine of their angle there, which no bound here reads: an intersection claim
                // holds only where both images are exact (row PF4190), and is otherwise kept
                // as the claim on each surface, which the bound above covers.
                let exact = bounds.permutes && faces_of(id).all(|f| exact_faces.contains(&f));
                let accuracy = if exact {
                    accuracy
                } else {
                    accuracy.map(on_surfaces)
                };
                Ok(EdgeImage {
                    id,
                    shape,
                    accuracy,
                    shift,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let edge_image = |id: EdgeId| {
            edges
                .binary_search_by_key(&id, |e| e.id)
                .ok()
                .and_then(|i| edges.get(i))
        };
        let faces = self
            .t
            .faces
            .iter()
            .filter(|(id, _)| take((*id).into()))
            .map(|(id, f)| {
                // A surface of revolution under a map that is not a similarity: its exact
                // NURBS image over the box of its uses, in the same uv (module docs, Refit).
                let (surface, uv, refit) = match f.surface.transformed(a) {
                    Ok((s, uv)) => (s, uv, false),
                    Err(SurfaceError::NotSimilar) => {
                        (refit_image(id, f, a)?, UvMap::IDENTITY, true)
                    }
                    Err(cause) => return Err(TransformError::Surface { face: id, cause }),
                };
                let [[p, q], [r, s]] = uv.matrix();
                let swap = mirror != (p * s - q * r < 0.0);
                let loops = f
                    .loops
                    .iter()
                    .map(|l| {
                        let uses = l
                            .uses
                            .iter()
                            .map(|u| {
                                let image =
                                    edge_image(u.edge).ok_or(TransformError::MissingEdge {
                                        face: id,
                                        edge: u.edge,
                                    })?;
                                // The reach a made pcurve keeps to reads the use's bound as
                                // a pcurve made again takes it (the certificate is kept
                                // only where the pcurve was carried exactly).
                                let remade = bounds.map_use(
                                    u.bound.as_ref(),
                                    u.edge.into(),
                                    Carried::Remade,
                                    || None,
                                )?;
                                // The pcurve is made to the larger of the use's and
                                // the edge's bounds: either can part it from the surface.
                                let reach = bounds
                                    .reach(remade.as_ref())
                                    .max(bounds.reach(image.accuracy.as_ref()));
                                // `pcurve_of` reads the approximation tolerance, half the zone.
                                // A reach is at least the zone, so the fallback to the document's
                                // resolution never fires.
                                let res = Resolution::new(reach * 2.0)
                                    .unwrap_or_else(|| doc.resolution());
                                let (geom, carried) = if refit {
                                    (refit_use(id, u, image)?, Carried::Exact)
                                } else {
                                    use_image(id, u, image, &surface, &uv, Some(a), res)?
                                };
                                let bound = match carried {
                                    Carried::Exact => {
                                        // The use's claim reads the edge's curve and the
                                        // face's surface near it: both images' reach.
                                        // A pole's use reads the surface at its point.
                                        let reach = || {
                                            let near = match &u.geom {
                                                UseGeom::Point(p) => {
                                                    f.surface.point(*p).to_vec().length()
                                                }
                                                UseGeom::Pcurve { .. } => {
                                                    edge_reach(self.t.edges.get(u.edge)?)?
                                                }
                                            };
                                            // The surface's points at the use lie within
                                            // the use's bound of the curve.
                                            let off = u
                                                .bound
                                                .as_deref()
                                                .map_or(0.0, |r| r.acc.length().mm());
                                            let points = (near + off) * (1.0 + gamma(1.0));
                                            Some(Reach {
                                                at: surface_reach(&f.surface, points)?,
                                                own: surface_own(&f.surface, a, points)?,
                                            })
                                        };
                                        bounds.map_use(
                                            u.bound.as_ref(),
                                            u.edge.into(),
                                            carried,
                                            reach,
                                        )?
                                    }
                                    Carried::Remade | Carried::Rounded => remade,
                                };
                                let mut out = EdgeUse::new(u.edge, u.sense, geom);
                                out.bound = bound;
                                Ok(out)
                            })
                            .collect::<Result<Vec<_>>>()?;
                        Ok(LoopRecord::new(uses))
                    })
                    .collect::<Result<Vec<_>>>()?;
                let sides = if swap {
                    [f.sides[1], f.sides[0]]
                } else {
                    f.sides
                };
                // Where the face was made, on the image surface: its box mapped by the
                // `UvMap` (an affine map of uv, so the box of its corners' images).
                let made = f.made_box().filter(|_| !refit).and_then(|b| {
                    let [[p, q], [r, s]] = uv.matrix();
                    let [cu, cv] = uv.offset();
                    let corners = [
                        (b.x_min(), b.y_min()),
                        (b.x_max(), b.y_min()),
                        (b.x_min(), b.y_max()),
                        (b.x_max(), b.y_max()),
                    ]
                    .map(|(x, y)| (p * x + q * y + cu, r * x + s * y + cv));
                    let lo = corners.iter().fold((f64::INFINITY, f64::INFINITY), |m, c| {
                        (m.0.min(c.0), m.1.min(c.1))
                    });
                    let hi = corners
                        .iter()
                        .fold((f64::NEG_INFINITY, f64::NEG_INFINITY), |m, c| {
                            (m.0.max(c.0), m.1.max(c.1))
                        });
                    Extent2d::from_bounds(lo.0, lo.1, hi.0, hi.1)
                });
                let mut record = FaceRecord::new(surface, sides, loops);
                record.made_over = made.map(|b| Arc::new(MadeOver::new(record.surface.clone(), b)));
                Ok((id, record))
            })
            .collect::<Result<Vec<_>>>()?;

        // Write them, through the writes that log each record and reset its cells.
        for (id, point, accuracy) in vertices {
            if let Some(v) = self.vertex_mut(id) {
                v.point = point;
                v.accuracy = accuracy;
            }
        }
        for e in edges {
            if let Some(g) = self.edge_mut(e.id) {
                g.shape = e.shape;
                g.accuracy = e.accuracy;
            }
            if mirror {
                self.touched.fins(&self.t, e.id);
            }
            if mirror && let Some(adj) = self.t.adjacency.get_mut(e.id) {
                adj.fins.reverse();
            }
        }
        for (id, record) in faces {
            self.put_face(id, record);
        }
        Ok(())
    }

    /// Puts `record` in the face's place as [`Draft::face_mut`] writes it, logged, with fresh
    /// cells, but without copying the record it replaces.
    fn put_face(&mut self, id: FaceId, record: FaceRecord) {
        self.touched.face(&self.t, id);
        if let Some(face) = self.t.faces.get_mut(id) {
            self.log.face_written(id, face);
            *face = Arc::new(record);
        }
    }
}

/// How a use's pcurve came through the map.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Carried {
    /// Kept, or mapped by a `UvMap` that multiplies exactly ([`exact_uv`]) (or onto the
    /// moved parameter): `S'(p'(t)) = A S(p(t))`.
    Exact,
    /// Mapped by a `UvMap` whose products round (a scale that is not a power of two): the
    /// pcurve's coefficients moved by their rounding, which no bound here covers (row
    /// PF4190), so a certificate is kept as for a pcurve made again.
    Rounded,
    /// Made again by `pcurve_of` on the moved curve and surface.
    Remade,
}

/// A use's image in its moved face's uv (module docs, Parameters), and how it was carried.
/// `map` is the body's map where the edit moves the space (a transform), `None` where it
/// keeps it (a sheet reversed).
pub(super) fn use_image(
    face: FaceId,
    u: &EdgeUse,
    edge: &EdgeImage,
    surface: &Surface,
    uv: &UvMap,
    map: Option<&Affine>,
    res: Resolution,
) -> Result<(UseGeom, Carried)> {
    let kind = || TransformError::PcurveKind { face, edge: u.edge };
    // A pcurve or point mapped by `uv` is its exact image where `uv` multiplies exactly
    // (row PF4190); otherwise its coefficients are rounded, by a part this does not bound.
    let mapped_by = if exact_uv(uv) {
        Carried::Exact
    } else {
        Carried::Rounded
    };
    let (curve, interval) = match &u.geom {
        UseGeom::Point(p) => return Ok((UseGeom::Point(uv.apply(*p)), mapped_by)),
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let unshifted = edge.shift == ParamShift::NONE;
    if unshifted && near_identity(uv) {
        return Ok((u.geom.clone(), Carried::Exact));
    }
    if unshifted && let Curve2::Line(l) = curve {
        let [[p, q], [r, s]] = uv.matrix();
        let d = l.direction();
        let line = Line2::new(
            uv.apply(l.origin()),
            Vec2::new(p * d.x + q * d.y, r * d.x + s * d.y),
        )
        .map_err(|cause| TransformError::Curve {
            edge: u.edge,
            cause,
        })?;
        return Ok((
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval,
            },
            mapped_by,
        ));
    }
    if unshifted && let Some(mapped) = mapped(curve, uv, &surface.domain()) {
        return Ok((
            UseGeom::Pcurve {
                curve: mapped,
                interval,
            },
            mapped_by,
        ));
    }
    if unshifted
        && let (Curve2::OnChart(on), Some(a)) = (curve, map)
        && let Some(made) =
            on_chart_image(on, surface, uv, a).map_err(|cause| TransformError::Curve {
                edge: u.edge,
                cause,
            })?
    {
        return Ok((
            UseGeom::Pcurve {
                curve: Curve2::OnChart(Arc::new(made)),
                interval,
            },
            Carried::Remade,
        ));
    }
    let EdgeShape::Curve {
        curve: moved,
        interval: over,
    } = &edge.shape
    else {
        return Err(kind());
    };
    let made = pcurve_of(moved, surface, *over, res).map_err(|cause| TransformError::Pcurve {
        face,
        edge: u.edge,
        cause,
    })?;
    let at = uv.apply(start(curve, interval, u.sense));
    let made = aligned(made, *over, u.sense, at, &surface.domain()).ok_or_else(kind)?;
    Ok((
        UseGeom::Pcurve {
            curve: made,
            interval: *over,
        },
        Carried::Remade,
    ))
}

/// An exact pcurve's image under a similarity `a` (row PF4213): its 3-D curve mapped by `a`
/// seen through the image surface's chart, the lift's reference mapped by `uv`
/// ([`OnChart::carried`](scx_curve::OnChart::carried)). The chart's inverse follows the
/// surface's map, `chart'⁻¹(A p) = uv(chart⁻¹(p))`, so this is the pcurve `pcurve_of` would
/// make on the moved curve and surface, with the old lift carried over rather than found
/// again; `pcurve_of` has no closed form for some curves the old pcurve was made for (a
/// traced NURBS curve on a cylinder, `NoClosedForm`). It reads the curve through the chart
/// as a made pcurve does, so it is carried as [`Carried::Remade`]. `None` (made again by
/// `pcurve_of`) where the map shifts the 3-D curve's parameter, the image surface has no
/// chart, or `uv` has a shear or an offset (a plane under a map that is not a similarity).
fn on_chart_image(
    on: &OnChart,
    surface: &Surface,
    uv: &UvMap,
    a: &Affine,
) -> core::result::Result<Option<OnChart>, CurveError> {
    let [[_, q], [r, _]] = uv.matrix();
    let Some(chart) = surface.chart() else {
        return Ok(None);
    };
    if q != 0.0 || r != 0.0 || uv.offset() != [0.0, 0.0] {
        return Ok(None);
    }
    let (curve, shift) = on.curve().transformed(a)?;
    if shift != ParamShift::NONE {
        return Ok(None);
    }
    on.carried(curve, chart, |p| uv.apply(p)).map(Some)
}

/// `uv` applied to `curve` where the image is of the same kind with the same parameter
/// (FU1, 63 §6.12 open question 2), for an edge whose parameter the map kept: then the image
/// pcurve is `uv ∘ p`, exactly as for a line, and needs no `pcurve_of`.
///
/// - A circle, an ellipse or a hyperbola's branch under a scale `(±k, ±k)`, `k > 0` (a plane
///   under a similarity; a face turned over, `(1, -1)`, row PF5391): the centre mapped, the
///   semi-axes times `k`, the x axis mapped and scaled back by `k`, and the sense flipped where
///   the map mirrors (`p s < 0`). With `D` the map, `D y = k y'` for the image frame's y when
///   the signs agree (`D = ±k I`) and `-k y'` when they differ, so the image of
///   `c + a cos t x ± b sin t y` is `D c + k a cos t x' ± (∓) k b sin t y'` at the same `t`.
/// - An angle line or an angle wave under a diagonal map (a cylinder's `(k, k)`, a cone's
///   `(1, k)`): the angle coordinate keeps its angle, on the new surface's arcs, when its
///   scale is the ratio of the new period to the old to [`SIMILAR`] and it has no offset; the
///   other coordinate is mapped as a line's.
/// - A NURBS pcurve under a diagonal map with no offset (a cylinder's `(k, k)`, a cone's
///   `(1, k)`, a plane's `(k, k)` under a similarity, a NURBS face turned over by
///   [`Draft::turn_over`](super::Draft::turn_over)): its control points scaled, the image
///   of the curve under the map (row PF4213).
///
/// `None` for anything else (a parabola, whose parameter a scale stretches, so its edge is
/// shifted; a NURBS pcurve under a map with an offset; a map with a shear), which
/// `pcurve_of` makes again.
fn mapped(curve: &Curve2, uv: &UvMap, domain: &UvDomain) -> Option<Curve2> {
    let [[p, q], [r, s]] = uv.matrix();
    if q != 0.0 || r != 0.0 {
        return None;
    }
    let [cu, cv] = uv.offset();
    // A scale by `k` in each direction, either mirrored: a conic keeps its kind and parameter.
    let k = p.abs();
    let conformal = k == s.abs() && k > 0.0;
    let placed = |frame: &Frame2, sense: Sense| -> Option<(Frame2, Sense)> {
        let x = frame.x().as_vec();
        let x = Vec2::new(p.signum() * x.x, s.signum() * x.y);
        let frame = Frame2::from_axis(uv.apply(frame.origin()), x).ok()?;
        let sense = if p * s < 0.0 {
            flip_sense(sense)
        } else {
            sense
        };
        Some((frame, sense))
    };
    match curve {
        Curve2::Circle(c) if conformal => {
            let (frame, sense) = placed(c.frame(), c.sense())?;
            Circle2::new(frame, c.radius() * k, sense)
                .ok()
                .map(Curve2::Circle)
        }
        Curve2::Ellipse(e) if conformal => {
            let (frame, sense) = placed(e.frame(), e.sense())?;
            Ellipse2::new(frame, e.semi_x() * k, e.semi_y() * k, sense)
                .ok()
                .map(Curve2::Ellipse)
        }
        Curve2::Hyperbola(h) if conformal => {
            let (frame, sense) = placed(h.frame(), h.sense())?;
            Hyperbola2::new(frame, h.semi_x() * k, h.semi_y() * k, sense)
                .ok()
                .map(Curve2::Hyperbola)
        }
        Curve2::AngleLine(l) => {
            let (scale, shift, other, at, period) = match l.axis() {
                AngleAxis::U => (p, cu, s, cv, domain.u.period()),
                AngleAxis::V => (s, cv, p, cu, domain.v.period()),
            };
            let arcs = rescaled(l.arcs(), scale, shift, period)?;
            AngleLine2::new(
                arcs,
                l.axis(),
                l.start(),
                l.sense(),
                other * l.other() + at,
                other * l.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        // The map's coordinate is a spline's own parameter: kept only where the map leaves
        // it as it is.
        Curve2::BoostLine(l) => {
            let (scale, shift, other, at) = match l.axis() {
                AngleAxis::U => (p, cu, s, cv),
                AngleAxis::V => (s, cv, p, cu),
            };
            if scale != 1.0 || shift != 0.0 {
                return None;
            }
            BoostLine2::new(
                l.boosts(),
                l.axis(),
                l.start(),
                l.sense(),
                other * l.other() + at,
                other * l.rate(),
            )
            .ok()
            .map(Curve2::BoostLine)
        }
        Curve2::AngleWave(w) => {
            let arcs = rescaled(w.arcs(), p, cu, domain.u.period())?;
            let (ac, asin) = w.amplitudes();
            AngleWave2::new(
                arcs,
                w.start(),
                w.sense(),
                s * w.mean() + cv,
                s * ac,
                s * asin,
            )
            .ok()
            .map(Curve2::AngleWave)
        }
        // Each coordinate scaled (a cylinder's arc length and height, a cone's height, a
        // plane's two under a similarity; row PF4213) or kept or negated (a face turned over,
        // `Draft::turn_over`, row `PF3566`): the control points and a rational curve's stored
        // homogeneous points are multiplied as they are (`NurbsCurve::scaled`), so the image
        // is the old pcurve's to one rounding of each coefficient, and exact, bit for bit,
        // where the scales are signed powers of two ([`exact_uv`]).
        Curve2::Nurbs(n) if [cu, cv] == [0.0; 2] => {
            n.scaled([p, s]).map(Arc::new).map(Curve2::Nurbs)
        }
        _ => None,
    }
}

/// The arcs of the new surface's angle direction, where the map scales that coordinate by
/// `scale` with no offset, and that is the ratio of its new period to the old (a turn), or
/// one (the coordinate kept).
fn rescaled(arcs: Arcs, scale: f64, shift: f64, period: Option<f64>) -> Option<Arcs> {
    if shift != 0.0 {
        return None;
    }
    // The angle coordinate left as it is (a face turned over along its other direction, row
    // PF5391, on a surface whose domain carries no period, as a procedural blend's): the
    // same arcs.
    if scale == 1.0 {
        return Some(arcs);
    }
    if !arcs.is_turn() {
        return (scale == 1.0 && period.is_none()).then_some(arcs);
    }
    let period = period?;
    ((scale * arcs.length() - period).abs() <= SIMILAR * period).then(|| Arcs::turn(period))
}

/// Whether `uv` maps every coordinate exactly: no shear and no offset, and each scale a
/// signed power of two, so every coefficient it multiplies is moved to the bit. (A product
/// under the smallest normal number can round, by at most `2^-1074`, which the doubled
/// rounding of [`Rounding::kept`] covers many times over.)
fn exact_uv(uv: &UvMap) -> bool {
    let [[p, q], [r, s]] = uv.matrix();
    let power_of_two = |x: f64| x.is_normal() && x.abs().to_bits() & ((1_u64 << 52) - 1) == 0;
    q == 0.0 && r == 0.0 && uv.offset() == [0.0, 0.0] && power_of_two(p) && power_of_two(s)
}

/// Whether `uv` is the identity to [`SIMILAR`]: a rigid motion's, whose scale is the mean
/// of lengths each within rounding of one. The pcurve kept under it is off by at most
/// `16 eps |uv|`, under the rounding of evaluating the surface there; made again by
/// `pcurve_of` it would be no nearer, at twenty times the cost.
fn near_identity(uv: &UvMap) -> bool {
    let [[p, q], [r, s]] = uv.matrix();
    let near = |x: f64, to: f64| (x - to).abs() <= SIMILAR;
    near(p, 1.0) && near(s, 1.0) && near(q, 0.0) && near(r, 0.0) && uv.offset() == [0.0, 0.0]
}

/// Where a use in `sense` over `interval` starts on `curve`.
fn start(curve: &Curve2, interval: Extent1d, sense: Sense) -> Point2 {
    match sense {
        Sense::Forward => curve.point(interval.min()),
        Sense::Reversed => curve.point(interval.max()),
    }
}

/// `curve` moved by whole periods of `domain` so that a use in `sense` over `interval`
/// starts at `at`; `None` for a kind that cannot move.
fn aligned(
    curve: Curve2,
    interval: Extent1d,
    sense: Sense,
    at: Point2,
    domain: &UvDomain,
) -> Option<Curve2> {
    let gap = at - start(&curve, interval, sense);
    let whole = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
    let (pu, pv) = (domain.u.period(), domain.v.period());
    let m = [whole(gap.x, pu), whole(gap.y, pv)];
    if m == [0.0, 0.0] {
        return Some(curve);
    }
    crate::pcurve::shifted(&curve, m, [pu, pv])
}

/// How much of its width a refit image's box reaches past its uses' on each side, where
/// the kind's domain leaves room: slack for an edit that later works near the face's edge.
const PAD: f64 = 1.0 / 64.0;

/// How many pieces each use's pcurve is enclosed over, for its box: the first, and finer
/// where the box comes out wider than a turn.
const PIECES: [u32; 3] = [8, 64, 512];

/// The relative rounding past a period a box may have and still be one turn.
const TURN_SLACK: f64 = 1e-12;

/// The NURBS image under `a` of a face's cylinder, cone, sphere or torus (module docs,
/// Refit): `to_nurbs` over [`image_box`], in the kind's own uv, then the NURBS surface's
/// own transform. Any other kind keeps `NotSimilar` (a procedural revolution, PK1).
fn refit_image(face: FaceId, f: &FaceRecord, a: &Affine) -> Result<Surface> {
    let refuse = |cause| TransformError::Surface { face, cause };
    let analytic = matches!(
        f.surface,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    );
    if !analytic {
        return Err(refuse(SurfaceError::NotSimilar));
    }
    let over = image_box(f).ok_or_else(|| refuse(SurfaceError::NotSimilar))?;
    let n = f.surface.to_nurbs(&over).map_err(refuse)?;
    let (image, _) = Surface::Nurbs(Arc::new(n)).transformed(a).map_err(refuse)?;
    Ok(image)
}

/// The uv box a refit image covers: the certified enclosure of every use's pcurve and
/// point, padded by [`PAD`] of its width where the domain has room (a turn's box at most
/// one period, centred on the uses), and clamped to the domain's ends (a half turn's, a
/// cone's apex). A face with no loops covers its domain where that is bounded or periodic
/// in both directions; `None` where it is not (an unbounded face has no finite image).
fn image_box(f: &FaceRecord) -> Option<Extent2d> {
    let domain = f.surface.domain();
    let over_turn = |d: &ParamDomain, e: Ivl| match *d {
        ParamDomain::Periodic { period, .. } => e.hi - e.lo > period * (1.0 + TURN_SLACK),
        _ => false,
    };
    // The enclosure of a curved pcurve is loose by its pieces' width: where a periodic
    // direction comes out wider than a turn, cut finer (a face's true uv is at most one).
    let mut hull = None;
    for pieces in PIECES {
        hull = uses_hull(f, pieces);
        match hull {
            Some([x, y]) if over_turn(&domain.u, x) || over_turn(&domain.v, y) => {}
            _ => break,
        }
    }
    let Some([x, y]) = hull else {
        let whole = |d: &ParamDomain| match *d {
            ParamDomain::Bounded(e) => Some(e),
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            _ => None,
        };
        return Some(Extent2d::from_intervals(
            whole(&domain.u)?,
            whole(&domain.v)?,
        ));
    };
    // Still wider than a turn: a loop that winds a whole turn (a cap's pole segment, a
    // seam's two uses) has its ends a period apart, and they are exact; the face's uv is
    // that turn.
    let ends = ends_hull(f);
    let turn = |d: &ParamDomain, e: Ivl, w: Option<Ivl>| match (*d, w) {
        (ParamDomain::Periodic { period, .. }, Some(w)) if over_turn(d, e) => {
            let width = w.hi - w.lo;
            if (width - period).abs() <= period * TURN_SLACK {
                w
            } else {
                e
            }
        }
        _ => e,
    };
    let (x, y) = (
        turn(&domain.u, x, ends.map(|e| e[0])),
        turn(&domain.v, y, ends.map(|e| e[1])),
    );
    Some(Extent2d::from_intervals(
        direction(&domain.u, x)?,
        direction(&domain.v, y)?,
    ))
}

/// The hull of every use's ends in uv (its point, or its pcurve's start and end).
fn ends_hull(f: &FaceRecord) -> Option<[Ivl; 2]> {
    let mut hull: Option<[Ivl; 2]> = None;
    let mut take = |p: Point2| {
        let (x, y) = (Ivl::from(p.x), Ivl::from(p.y));
        hull = Some(match hull {
            Some([hx, hy]) => [hx.hull(x), hy.hull(y)],
            None => [x, y],
        });
    };
    for u in f.loops.iter().flat_map(|l| &l.uses) {
        match &u.geom {
            UseGeom::Point(p) => take(*p),
            UseGeom::Pcurve { curve, interval } => {
                take(curve.point(interval.min()));
                take(curve.point(interval.max()));
            }
        }
    }
    hull
}

/// The hull of every use's point and of its pcurve's enclosures over `pieces` equal
/// pieces; `None` for a face with no uses.
fn uses_hull(f: &FaceRecord, pieces: u32) -> Option<[Ivl; 2]> {
    let mut hull: Option<[Ivl; 2]> = None;
    let mut take = |x: Ivl, y: Ivl| {
        hull = Some(match hull {
            Some([hx, hy]) => [hx.hull(x), hy.hull(y)],
            None => [x, y],
        });
    };
    for u in f.loops.iter().flat_map(|l| &l.uses) {
        match &u.geom {
            UseGeom::Point(p) => take(Ivl::from(p.x), Ivl::from(p.y)),
            UseGeom::Pcurve { curve, interval } => {
                let (lo, hi) = (interval.min(), interval.max());
                let at = |k: u32| lo + (hi - lo) * f64::from(k) / f64::from(pieces);
                for k in 0..pieces {
                    let b = curve.enclose_over(at(k), at(k + 1));
                    take(b.x, b.y);
                }
            }
        }
    }
    hull
}

/// One direction of [`image_box`]: the enclosure `e`, padded and clamped to `d`.
fn direction(d: &ParamDomain, e: Ivl) -> Option<Extent1d> {
    if !e.is_finite() {
        return None;
    }
    let (lo, hi) = (e.lo, e.hi);
    let pad = (hi - lo) * PAD;
    let (lo, hi) = match *d {
        ParamDomain::Periodic { period, .. } => {
            // At most a period, centred on the uses; a box wider than a period is left
            // for `to_nurbs` to refuse.
            let slack = (period - (hi - lo)).max(0.0);
            let grow = pad.min(0.5 * slack);
            let (a, b) = (lo - grow, hi + grow);
            if b - a <= period {
                (a, b)
            } else if hi - lo <= period * (1.0 + TURN_SLACK) {
                // A whole turn, past it only by rounding.
                (lo, lo + period)
            } else {
                (lo, hi)
            }
        }
        ParamDomain::Bounded(r) => ((lo - pad).max(r.min()), (hi + pad).min(r.max())),
        ParamDomain::AtLeast { from, .. } => ((lo - pad).max(from), hi + pad),
        ParamDomain::AtMost { to, .. } => (lo - pad, (hi + pad).min(to)),
        ParamDomain::Unbounded => (lo - pad, hi + pad),
    };
    Extent1d::new(lo, hi)
}

/// A use's image on its face's refit NURBS image, which keeps the old uv (module docs,
/// Refit): the pcurve kept where the edge's parameter is unshifted, else moved onto the
/// shifted parameter exactly ([`Curve2::reparametrized`]).
fn refit_use(face: FaceId, u: &EdgeUse, edge: &EdgeImage) -> Result<UseGeom> {
    let (curve, interval) = match &u.geom {
        UseGeom::Point(_) => return Ok(u.geom.clone()),
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let shift = edge.shift;
    if shift == ParamShift::NONE {
        return Ok(u.geom.clone());
    }
    let moved = shift
        .extent(interval)
        .ok_or_else(|| TransformError::Overflow {
            entity: u.edge.into(),
        })?;
    let curve = curve
        .reparametrized(shift)
        .ok_or(TransformError::PcurveKind { face, edge: u.edge })?;
    Ok(UseGeom::Pcurve {
        curve,
        interval: moved,
    })
}

impl crate::Located for TransformError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Pending { edge } | Self::Curve { edge, .. } => edge.loci(),
            Self::Surface { face, .. } => face.loci(),
            Self::Pcurve { face, edge, .. }
            | Self::PcurveKind { face, edge }
            | Self::MissingEdge { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::Overflow { entity } => entity.loci(),
            Self::MapNotFinite | Self::MapSingular => Vec::new(),
        }
    }
}

/// The other sense.
const fn flip_sense(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

#[cfg(test)]
mod turned_over {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::Plane;

    /// A face turned over along `v`: `(u, v) -> (u, -v)`, the map a reversed plane gives.
    fn turned() -> UvMap {
        Plane::new(Frame::WORLD).reversed(ParamAxis::V).1
    }

    /// `image` is `uv` of `curve` at each parameter, to the rounding of evaluating both.
    fn carried(curve: &Curve2, image: &Curve2, uv: &UvMap) {
        for i in 0..=16 {
            let t = -3.0 + 0.4 * f64::from(i);
            let (want, got) = (uv.apply(curve.point(t)), image.point(t));
            assert!(want.distance(got) <= 1e-14, "t {t}: {want:?} {got:?}");
        }
    }

    /// Row PF5391: a pattern's copy of a round is taken out and turned over, and the round's
    /// rim on its procedural blend face has a circle in uv on one face and an angle line on
    /// the blend. Under `(u, -v)` the circle is the mirrored circle (centre mapped, x axis
    /// mirrored, the other sense), at the same parameter, and an angle line along `u` keeps
    /// its arcs with `v` negated, on a domain with no period (a blend's). Neither is made again
    /// by `pcurve_of`, which has no closed form of a circle on a procedural surface.
    #[test]
    fn a_turned_over_face_keeps_its_circles_and_angle_lines() {
        let uv = turned();
        let frame = Frame2::new(Point2::new(1.0, 2.0), Vec2::new(0.6, -0.8)).unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let circle = Curve2::Circle(Circle2::new(frame, Length::from_mm(1.5), sense).unwrap());
            let image = mapped(
                &circle,
                &uv,
                &UvDomain::new(ParamDomain::TURN, ParamDomain::TURN),
            );
            let Some(Curve2::Circle(c)) = &image else {
                panic!("{image:?}")
            };
            assert_ne!(c.sense(), sense, "a mirror runs it the other way");
            carried(&circle, image.as_ref().unwrap(), &uv);
            let ellipse = Curve2::Ellipse(
                Ellipse2::new(frame, Length::from_mm(2.5), Length::from_mm(0.5), sense).unwrap(),
            );
            let image = mapped(
                &ellipse,
                &uv,
                &UvDomain::new(ParamDomain::TURN, ParamDomain::TURN),
            );
            carried(&ellipse, image.as_ref().unwrap(), &uv);
        }
        let blend = UvDomain::new(
            ParamDomain::Bounded(Extent1d::new(0.0, 1.5).unwrap()),
            ParamDomain::Bounded(Extent1d::new(-1.0, 1.0).unwrap()),
        );
        let rim = Curve2::AngleLine(
            AngleLine2::new(
                Arcs::turn(core::f64::consts::TAU),
                AngleAxis::U,
                0.0,
                Sense::Forward,
                0.25,
                0.0,
            )
            .unwrap(),
        );
        let image = mapped(&rim, &uv, &blend);
        assert!(matches!(image, Some(Curve2::AngleLine(_))), "{image:?}");
        carried(&rim, image.as_ref().unwrap(), &uv);
    }
}
