// Written for solidcorex. Apache-2.0.
//! Sweep paths through 3D sketch curves ([`PointPath`]), and the section of a face along a
//! direction ([`face_section_along`]) (research 88 PT41; the pin's `app/point_path.rs`).
//!
//! A [`PointPath`] is pieces end to end, each starting where the one before ended: a polyline
//! (curves that reach the kernel only as points: projected onto a face, intersection and iso
//! curves), or pieces held exactly (a body edge's line or circle, [`edge_path`]). It becomes
//! the sweep's path ([`PointPath::path`], a [`scx_surface::frames::Path`]), whose stations are
//! [`along_path`].
//!
//! | pin | here |
//! |---|---|
//! | `PathPiece::{Polyline, Segs}`, `PointPath::{segs, points}` | [`PathPiece::{Polyline, Exact}`](PathPiece), [`PointPath::path`] (the lines of a polyline between points more than 1e-9 apart, chained from the piece before) |
//! | `PathPiece::Spline`, `catmull_rom`, `SpaceBezier` and its length/along | [`PointPath::path`] refuses [`PathCause::Spline`] (scx's exact path frames are closed forms of lines, arcs and helices); a sweep along it is [`crate::sweep_point_path`], Sampled `Owed::PathSkin` (88 `PT41c`) |
//! | `along_path` | [`along_path`]: `scx_surface::frames::frames` at the fraction (a bad fraction is its `FrameError::Fraction`) |
//! | `edge_path`, `curve_path` | [`edge_path`], [`curve_path`] for a line and a circle (the pin's other curves: [`PathCause::Curve`]) |
//! | `face_section_along` | [`face_section_along`] over `scx_boolean::face_section` |
//! | `project_onto_face`, `sketch_record_curve` | not built: see 88 PT41 as built |

use std::sync::Arc;

use scx_boolean::{BooleanError, NoItems, face_section};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::frames::{FrameError, Path, Piece, Station, Stop, frames};
use scx_surface::{Inversion, Plane, Surface, SurfaceError};

use crate::error::Caused;
use crate::space_path::{PathSeg, SpaceBezier, catmull_rom};

/// One piece of a [`PointPath`], in the path's direction of travel.
#[derive(Debug, Clone, PartialEq)]
pub enum PathPiece {
    /// Points joined by straight lines.
    Polyline(Vec<Point3>),
    /// Pieces held exactly (lines, arcs, helices), end to end.
    Exact(Vec<Piece>),
    /// Segments held exactly end to end: a body edge's curve ([`edge_segs`]), arcs and free-form
    /// spans included.
    Segs(Vec<PathSeg>),
    /// A drawn 3D spline: the centripetal Catmull-Rom spline through `fit`
    /// ([`catmull_rom`]), from its last fit point back to its first when `reversed`.
    Spline {
        /// The fit points.
        fit: Vec<Point3>,
        /// Whether it runs from the last fit point to the first.
        reversed: bool,
    },
}

/// A sweep path through 3D sketch curves: its pieces end to end.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PointPath {
    /// The pieces, each starting where the one before it ended.
    pub pieces: Vec<PathPiece>,
}

/// Why a path was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PathCause {
    /// A point that is not finite (the pin's `the sweep path has a bad point`).
    BadPoint,
    /// A free-form piece (a spline, a span) as a sweep path: `scx_surface::frames` has closed
    /// forms of lines, arcs and helices only (a free-form path needs a certified frame).
    Spline,
    /// A drawn spline whose fit points do not give a finite curve.
    SplineNotFinite,
    /// An edge or curve of a kind the path has no piece for (an ellipse, a NURBS curve, a
    /// parabola or hyperbola); the name says which.
    Curve(&'static str),
    /// A curve's interval that is not finite, ordered and within 1e9.
    Interval,
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// The path's frames refused it.
    Frames(FrameError),
}

impl Caused for PathCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::BadPoint | Self::Interval | Self::NoEdge(_) | Self::Frames(_) => {
                ErrorKind::Refused
            }
            Self::Spline | Self::Curve(_) => ErrorKind::Unsupported,
            Self::SplineNotFinite => ErrorKind::Refused,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::BadPoint => "bad_point",
            Self::Spline => "spline",
            Self::SplineNotFinite => "spline_not_finite",
            Self::Curve(_) => "curve",
            Self::Interval => "interval",
            Self::NoEdge(_) => "no_edge",
            Self::Frames(e) => e.name(),
        }
    }
}

impl From<FrameError> for PathCause {
    fn from(e: FrameError) -> Self {
        Self::Frames(e)
    }
}

/// Lines shorter than this between a polyline's points are dropped (the pin's 1e-9).
const MIN_LINE: f64 = 1e-9;

impl PointPath {
    /// A path of one polyline.
    #[must_use]
    pub fn polyline(points: Vec<Point3>) -> Self {
        Self {
            pieces: vec![PathPiece::Polyline(points)],
        }
    }

    /// The path as the sweep's pieces: each polyline as the lines between its points (the
    /// first starting where the piece before ended), each exact piece as it is.
    ///
    /// # Errors
    ///
    /// [`PathCause::BadPoint`] for a point not finite, [`PathCause::Spline`] for a spline.
    pub fn pieces(&self) -> Result<Vec<Piece>, PathCause> {
        let mut out: Vec<Piece> = Vec::new();
        for piece in &self.pieces {
            match piece {
                PathPiece::Exact(ps) => out.extend(ps.iter().copied()),
                PathPiece::Spline { .. } => return Err(PathCause::Spline),
                PathPiece::Segs(segs) => {
                    for seg in segs {
                        out.push(match *seg {
                            PathSeg::Line { a, b } => Piece::Line { from: a, to: b },
                            PathSeg::Arc {
                                a,
                                centre,
                                axis,
                                angle,
                            } if angle > 0.0 => Piece::Arc {
                                centre,
                                axis: axis.normalized().ok_or(PathCause::Interval)?,
                                start: a,
                                angle,
                            },
                            PathSeg::Arc {
                                a,
                                centre,
                                axis,
                                angle,
                            } => Piece::Arc {
                                centre,
                                axis: (axis * -1.0).normalized().ok_or(PathCause::Interval)?,
                                start: a,
                                angle: -angle,
                            },
                            // a turn run backwards is the same screw about the reversed axis,
                            // its rise along that axis the same
                            PathSeg::Helix {
                                a,
                                centre,
                                axis,
                                angle,
                                rise,
                            } => Piece::Helix {
                                centre,
                                axis: (axis * angle.signum())
                                    .normalized()
                                    .ok_or(PathCause::Interval)?,
                                start: a,
                                angle: angle.abs(),
                                rise,
                            },
                            PathSeg::Bezier(_) => return Err(PathCause::Spline),
                        });
                    }
                }
                PathPiece::Polyline(pts) => {
                    if !pts.iter().all(|p| p.is_finite()) {
                        return Err(PathCause::BadPoint);
                    }
                    let mut pts = pts.clone();
                    if let (Some(end), Some(first)) = (out.last().map(end_of), pts.first_mut()) {
                        *first = end;
                    }
                    out.extend(pts.windows(2).filter_map(|w| match w {
                        [a, b] if a.distance(*b) > MIN_LINE => {
                            Some(Piece::Line { from: *a, to: *b })
                        }
                        _ => None,
                    }));
                }
            }
        }
        Ok(out)
    }

    /// The sweep's path of the pieces, at resolution `res`.
    ///
    /// # Errors
    ///
    /// [`PathCause`] as [`PointPath::pieces`]; [`PathCause::Frames`] when the pieces do not
    /// make a path (a gap, a piece with no length, none).
    pub fn path(&self, res: Resolution) -> Result<Path, PathCause> {
        Ok(Path::new(&self.pieces()?, res)?)
    }
}

/// Where a piece ends.
fn end_of(p: &Piece) -> Point3 {
    match *p {
        Piece::Line { to, .. } => to,
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        }
        | Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } => {
            let rise = if let Piece::Helix { rise, .. } = *p {
                rise
            } else {
                0.0
            };
            let n = axis.as_vec();
            let d = start - centre;
            let radial = d - n * n.dot(d);
            let foot = start - radial;
            let (s, c) = scx_num::fmath::sin_cos(angle);
            foot + radial * c + n.cross(radial) * s + n * (rise * angle)
        }
    }
}

/// The point a fraction `t` of the way along `path` by arc length, and the unit direction of
/// travel there: 0 is where the path starts, 1 where it ends.
///
/// # Errors
///
/// [`PathCause::Frames`] with [`FrameError::Fraction`] for a `t` outside 0 to 1.
pub fn along_path(path: &Path, t: f64) -> Result<(Point3, Vec3), PathCause> {
    let [Station { at, tangent, .. }] =
        <[Station; 1]>::try_from(frames(path, &[Stop::At(t)])?).map_err(|_| PathCause::Interval)?;
    Ok((at, tangent.as_vec()))
}

/// The record curve `curve` on `[t0, t1]` as path pieces: a line as one line, a circle as one
/// arc (turning counter-clockwise about its axis `sense * z`).
///
/// # Errors
///
/// [`PathCause::Interval`] for an interval not finite and ordered or beyond 1e9;
/// [`PathCause::Curve`] for a curve of another kind.
pub fn curve_path(curve: &Curve, [t0, t1]: [f64; 2]) -> Result<Vec<Piece>, PathCause> {
    if !(t0.is_finite() && t1.is_finite() && t0 < t1 && t0.abs() < 1e9 && t1.abs() < 1e9) {
        return Err(PathCause::Interval);
    }
    match curve {
        Curve::Line(l) => Ok(vec![Piece::Line {
            from: l.point(t0),
            to: l.point(t1),
        }]),
        Curve::Circle(c) => {
            let axis = if c.sense().sign() > 0.0 {
                c.frame().z()
            } else {
                -c.frame().z()
            };
            Ok(vec![Piece::Arc {
                centre: c.frame().origin(),
                axis,
                start: c.point(t0),
                angle: t1 - t0,
            }])
        }
        Curve::Ellipse(_) => Err(PathCause::Curve("an ellipse")),
        Curve::Nurbs(_) => Err(PathCause::Curve("a B-spline")),
        _ => Err(PathCause::Curve("a conic")),
    }
}

/// Edge `edge` of `body` as the path pieces that are its curve exactly, from its curve's start
/// to its end ([`curve_path`]). A collapsed edge is [`PathCause::Curve`].
///
/// # Errors
///
/// [`PathCause::NoEdge`], and [`curve_path`]'s.
pub fn edge_path(body: &Brep, edge: EdgeId) -> Result<Vec<Piece>, PathCause> {
    let e = body.edge(edge).ok_or(PathCause::NoEdge(edge))?;
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve_path(curve, [interval.min(), interval.max()]),
        EdgeShape::Collapsed => Err(PathCause::Curve("a collapsed edge")),
    }
}

/// Why a face section was refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SectionCause {
    /// The point, the direction or the body's size is not usable (not finite, or the direction
    /// is zero).
    Input,
    /// The body has no such face.
    NoFace(FaceId),
    /// The point is not on the face.
    NotOnFace,
    /// The surface has no normal there.
    NoNormal,
    /// The direction runs along the face's normal there: no plane holds both.
    AlongNormal,
    /// The section's own refusal.
    Section(BooleanError),
}

impl Caused for SectionCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Input | Self::NoFace(_) | Self::NotOnFace | Self::AlongNormal => {
                ErrorKind::Refused
            }
            Self::NoNormal => ErrorKind::Unsupported,
            Self::Section(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Input => "input",
            Self::NoFace(_) => "no_face",
            Self::NotOnFace => "not_on_face",
            Self::NoNormal => "no_normal",
            Self::AlongNormal => "along_normal",
            Self::Section(e) => e.name(),
        }
    }
}

/// The face `face` of `body` through `at` cut along `along`: by the plane through `at` that
/// holds the face's normal there (exact, from its surface) and `along`, as the wire
/// `scx_boolean::face_section` makes of the plane and the face.
///
/// # Errors
///
/// [`SectionCause`]: a point or direction that is not usable, a face the body lacks, a point
/// off the face (more than a thousandth of the body's span plus 1e-6 mm from it, or outside
/// its loops and away from them), a surface with no normal there, a direction along it; the section's refusals.
pub fn face_section_along(
    body: &Brep,
    face: FaceId,
    at: Point3,
    along: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, SectionCause> {
    if !(at.is_finite() && along.is_finite() && along.length_squared() > 0.0) {
        return Err(SectionCause::Input);
    }
    let f = body.face(face).ok_or(SectionCause::NoFace(face))?;
    let surface = f.surface();
    let size = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length())
        .max(1e-9);
    let mut budget = cx.budget();
    let foot = match surface
        .invert(at, None, None, &mut budget, cx.stop)
        .map_err(|e| match e {
            // a spent budget or a set stop is the section's own refusal, not a point off the face
            SurfaceError::Exhausted(x) => SectionCause::Section(x.into()),
            SurfaceError::Stopped => SectionCause::Section(BooleanError::Cancelled),
            _ => SectionCause::NotOnFace,
        })? {
        Inversion::Inside(foot) | Inversion::Outside(foot) => foot,
    };
    // A foot on the boundary is on the face (PF2723: a sphere's pole, its uv on the collapsed
    // edge's pcurve, is neither inside nor outside the loops).
    if foot.point.distance(at) > size * 1e-3 + 1e-6
        || !matches!(
            f.contains_uv(foot.at),
            Some(scx_brep::UvSide::Inside | scx_brep::UvSide::Near)
        )
    {
        return Err(SectionCause::NotOnFace);
    }
    let n = surface
        .normal(
            Point2::new(foot.at.x, foot.at.y),
            [Approach::Above, Approach::Above],
        )
        .ok_or(SectionCause::NoNormal)?;
    let z = n
        .as_vec()
        .cross(along)
        .normalized()
        .ok_or(SectionCause::AlongNormal)?;
    let frame = Frame::new(at, z.as_vec(), along).ok_or(SectionCause::AlongNormal)?;
    face_section(body, face, &Surface::Plane(Plane::new(frame)), cx).map_err(SectionCause::Section)
}

impl PathPiece {
    /// The piece's points in its direction of travel: the polyline, the spline's samples
    /// ([`catmull_rom::samples`]), or the segments' points to within a hundredth of a mm.
    #[must_use]
    pub fn points(&self) -> Vec<Point3> {
        match self {
            Self::Polyline(pts) => pts.clone(),
            Self::Exact(ps) => seg_points(&ps.iter().map(exact_seg).collect::<Vec<_>>()),
            Self::Spline { fit, reversed } => {
                let mut pts = catmull_rom::samples(fit);
                if *reversed {
                    pts.reverse();
                }
                pts
            }
            Self::Segs(segs) => seg_points(segs),
        }
    }

    /// The piece the other way round.
    #[must_use]
    pub fn reversed(self) -> Self {
        match self {
            Self::Polyline(mut pts) => {
                pts.reverse();
                Self::Polyline(pts)
            }
            Self::Exact(ps) => {
                Self::Segs(ps.iter().rev().map(|p| exact_seg(p).reversed()).collect())
            }
            Self::Spline { fit, reversed } => Self::Spline {
                fit,
                reversed: !reversed,
            },
            Self::Segs(segs) => Self::Segs(segs.iter().rev().map(PathSeg::reversed).collect()),
        }
    }

    /// The piece's exact segments in the direction of travel: a spline of three or more fit
    /// points as its spans, a piece held exactly as its segments; `None` for a polyline (and a
    /// spline of one or two points, a point or a line).
    ///
    /// # Errors
    ///
    /// [`PathCause::SplineNotFinite`] for a spline whose spans are not finite.
    pub fn spans(&self) -> Result<Option<Vec<PathSeg>>, PathCause> {
        let (fit, reversed) = match self {
            Self::Spline { fit, reversed } => (fit, reversed),
            Self::Segs(segs) => return Ok(Some(segs.clone())),
            Self::Exact(ps) => return Ok(Some(ps.iter().map(exact_seg).collect())),
            Self::Polyline(_) => return Ok(None),
        };
        let spans = catmull_rom::beziers(fit).ok_or(PathCause::SplineNotFinite)?;
        if spans.is_empty() {
            return Ok(None);
        }
        let seg = |p: [Point3; 4]| {
            SpaceBezier::cubic(p)
                .map(PathSeg::Bezier)
                .ok_or(PathCause::SplineNotFinite)
        };
        if *reversed {
            spans
                .into_iter()
                .rev()
                .map(|[a, b, c, d]| seg([d, c, b, a]))
                .collect::<Result<_, _>>()
                .map(Some)
        } else {
            spans
                .into_iter()
                .map(seg)
                .collect::<Result<_, _>>()
                .map(Some)
        }
    }
}

/// The points of segments end to end: the first start, then each segment's points after its
/// start to within a hundredth of a mm.
fn seg_points(segs: &[PathSeg]) -> Vec<Point3> {
    let mut pts: Vec<Point3> = segs.first().map(PathSeg::start).into_iter().collect();
    for s in segs {
        pts.extend(s.points_after_start(1e-2));
    }
    pts
}

/// A frames piece as the path segment that is the same curve (PF5848: a helix is a
/// [`PathSeg::Helix`], never dropped).
fn exact_seg(p: &Piece) -> PathSeg {
    match *p {
        Piece::Line { from, to } => PathSeg::Line { a: from, b: to },
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => PathSeg::Arc {
            a: start,
            centre,
            axis: axis.as_vec(),
            angle,
        },
        Piece::Helix {
            centre,
            axis,
            start,
            angle,
            rise,
        } => PathSeg::Helix {
            a: start,
            centre,
            axis: axis.as_vec(),
            angle,
            rise,
        },
    }
}

impl PointPath {
    /// The path as one polyline: the first piece's points, then each next piece's after its first
    /// (where the one before ended).
    #[must_use]
    pub fn points(&self) -> Vec<Point3> {
        let mut chain: Vec<Point3> = Vec::new();
        for p in &self.pieces {
            let pts = p.points();
            if chain.is_empty() {
                chain = pts;
            } else {
                chain.extend(pts.into_iter().skip(1));
            }
        }
        chain
    }

    /// The path as segments: each spline span exactly ([`PathSeg::Bezier`]), each polyline as the
    /// lines between its points (more than 1e-9 apart), starting where the piece before it ended
    /// (as [`PointPath::points`] chains them).
    ///
    /// # Errors
    ///
    /// [`PathCause::BadPoint`] for a point not finite (the length test would drop the lines
    /// beside it and leave a shorter path), [`PathCause::SplineNotFinite`].
    pub fn segs(&self) -> Result<Vec<PathSeg>, PathCause> {
        let mut out: Vec<PathSeg> = Vec::new();
        for piece in &self.pieces {
            if let Some(spans) = piece.spans()? {
                out.extend(spans);
                continue;
            }
            let mut pts = piece.points();
            if !pts.iter().all(|p| p.is_finite()) {
                return Err(PathCause::BadPoint);
            }
            if let (Some(end), Some(first)) = (out.last().map(PathSeg::end), pts.first_mut()) {
                *first = end;
            }
            out.extend(pts.windows(2).filter_map(|w| match w {
                [a, b] if a.distance(*b) > MIN_LINE => Some(PathSeg::Line { a: *a, b: *b }),
                _ => None,
            }));
        }
        Ok(out)
    }
}

/// The point a fraction `t` of the way along the segments `path` end to end by arc length, and
/// the unit direction of travel there: 0 is where the path starts, 1 where it ends. Each
/// segment's length and its point at a length ([`PathSeg::length`], [`PathSeg::along`]) are
/// closed forms for lines and arcs and the arc-length parameter of a span.
///
/// # Errors
///
/// [`PathCause::Interval`] for a `t` outside 0 to 1 (the path does not go on past its ends), a
/// segment that does not evaluate, or a path with no length.
pub fn along_segs(path: &[PathSeg], t: f64) -> Result<(Point3, Vec3), PathCause> {
    if !(0.0..=1.0).contains(&t) {
        return Err(PathCause::Interval);
    }
    let lengths: Vec<f64> = path
        .iter()
        .map(|s| s.length().ok_or(PathCause::Interval))
        .collect::<Result<_, _>>()?;
    let total: f64 = lengths.iter().sum();
    if !(total > 0.0 && total.is_finite()) {
        return Err(PathCause::Interval);
    }
    let mut left = t * total;
    let live: Vec<(&PathSeg, f64)> = path
        .iter()
        .zip(lengths.iter().copied())
        .filter(|(_, l)| *l > 0.0)
        .collect();
    let n = live.len();
    for (i, (seg, l)) in live.into_iter().enumerate() {
        if left <= l || i + 1 == n {
            return seg.along((left / l).min(1.0)).ok_or(PathCause::Interval);
        }
        left -= l;
    }
    Err(PathCause::Interval)
}

/// Most segments one edge's curve may give a path.
const MAX_EDGE_SEGS: usize = 1000;
/// Most points one NURBS curve may have.
const MAX_CURVE_POINTS: usize = 100_000;

/// The roundings of a span's largest control coordinate, squared, within which its control
/// data is read as a line's or an arc's ([`stored`]): a few products and sums of differences
/// of the coordinates, a square root and a division, each rounded.
const STORED_ROUNDINGS: usize = 64;

/// What a span's control data stores, decided in closed form to its rounding: a line where
/// every control point lies on the chord in order along it, each within half of `zone` of it
/// across and along, every rounding counted (the span lies in its control points' hull, so it
/// and the chord are within `zone` of each other both ways), or a circular arc where the span is a rational quadratic whose control
/// triangle is isosceles and whose weight in standard form, `w1 / sqrt(w0 w2)`, is the cosine
/// of the base angle (Piegl and Tiller, *The NURBS Book*, 2nd ed., §7.2). Every weight must be
/// positive, so the span lies in its control points' hull.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stored {
    Line,
    Arc,
}

fn stored(ctrl: &[(Point3, f64)], zone: f64) -> Option<Stored> {
    let (&(a, _), &(b, _)) = (ctrl.first()?, ctrl.last()?);
    if ctrl.iter().any(|&(_, w)| !(w > 0.0 && w.is_finite())) {
        return None;
    }
    let size = ctrl
        .iter()
        .map(|(q, _)| q.x.abs().max(q.y.abs()).max(q.z.abs()))
        .fold(0.0, f64::max);
    let slack = gamma(STORED_ROUNDINGS) * size * size;
    if !(slack.is_finite() && size > 0.0) {
        return None;
    }
    let chord = b - a;
    let long = chord.dot(chord);
    // half the zone, in the units of a product with the chord, less the products' rounding:
    // nothing at coordinates so large that the rounding alone is past it
    let near = 0.5 * zone * long.sqrt() - slack;
    let on_chord = ctrl
        .iter()
        .all(|&(q, _)| (q - a).cross(chord).length() <= near);
    let within = ctrl
        .iter()
        .all(|&(q, _)| (q - a).dot(chord) >= -near && (q - b).dot(chord) <= near);
    let in_order = ctrl
        .windows(2)
        .all(|w| matches!(w, [(p, _), (q, _)] if (*q - *p).dot(chord) >= -slack));
    if near > 0.0 && on_chord && within && in_order && long > slack {
        return Some(Stored::Line);
    }
    let [(p0, w0), (p1, w1), (p2, w2)] = *ctrl else {
        return None;
    };
    let (e0, e2, base) = (p1 - p0, p1 - p2, p2 - p0);
    let isosceles = (e0.dot(e0) - e2.dot(e2)).abs() <= slack;
    let weight = w1 / (w0 * w2).sqrt();
    let cosine = (weight * e0.length() * base.length() - e0.dot(base)).abs() <= slack;
    (isosceles && cosine && e0.cross(base).length() > slack).then_some(Stored::Arc)
}

/// The line or arc a NURBS span between two knots stores ([`stored`]), as a path segment, or
/// `None` for a free-form span. A path drawn of lines and arcs and stored as one B-spline (an
/// import's wire, a joined chain) so keeps its exact pieces, and the sweep along it its exact
/// walls. The segment starts at the span's first control point, where the span before it
/// ends; an arc's circle is the one proved within the zone of the span both ways
/// ([`Curve::as_arc_within`]).
fn line_or_arc(piece: NurbsCurve<3>, ctrl: &[(Point3, f64)], zone: f64) -> Option<PathSeg> {
    let (&(a, _), &(b, _)) = (ctrl.first()?, ctrl.last()?);
    match stored(ctrl, zone)? {
        Stored::Line => Some(PathSeg::Line { a, b }),
        Stored::Arc => {
            let over = piece.domain();
            let (circle, turn, _) = Curve::Nurbs(Arc::new(piece)).as_arc_within(over, zone)?;
            let axis = circle.frame().z().as_vec() * circle.sense().sign();
            Some(PathSeg::Arc {
                a,
                centre: circle.frame().origin(),
                axis,
                angle: turn.length(),
            })
        }
    }
}

/// The curve `curve` on `[t0, t1]` as the path segments that are it exactly: a line, an arc, the
/// rational quadratic spans of an ellipse (each of at most a quarter turn, the middle point at
/// the tangents' meeting, weight the cosine of half the span), and a NURBS curve's spans between
/// its knots, each the line or arc its control data stores where it is one ([`line_or_arc`],
/// an arc's circle proved within `res`'s zone) and its Bezier otherwise.
///
/// # Errors
///
/// [`PathCause::Interval`] for an interval not finite and ordered or beyond 1e9;
/// [`PathCause::Curve`] for a conic the record has no kind for, a NURBS of degree above 9 or
/// of over 1000 spans, or a curve that does not evaluate.
pub fn curve_segs(
    curve: &Curve,
    [t0, t1]: [f64; 2],
    res: Resolution,
) -> Result<Vec<PathSeg>, PathCause> {
    use scx_curve::Curve as C;
    if !(t0.is_finite() && t1.is_finite() && t0 < t1 && t0.abs() < 1e9 && t1.abs() < 1e9) {
        return Err(PathCause::Interval);
    }
    match curve {
        C::Line(_) | C::Circle(_) => {
            Ok(curve_path(curve, [t0, t1])?.iter().map(exact_seg).collect())
        }
        C::Ellipse(e) => {
            let m = (((t1 - t0) / core::f64::consts::FRAC_PI_2 - 1e-9)
                .ceil()
                .max(1.0)) as usize;
            if m > MAX_EDGE_SEGS {
                return Err(PathCause::Curve("an ellipse"));
            }
            let d = (t1 - t0) / m as f64;
            let at = |t: f64, r: f64| {
                let p = e.point(t);
                let o = e.frame().origin();
                (o + (p - o) * r).to_vec().to_point()
            };
            (0..m)
                .map(|i| {
                    let a = t0 + d * i as f64;
                    let w = scx_num::fmath::cos(d / 2.0);
                    SpaceBezier::weighted(&[
                        (at(a, 1.0), 1.0),
                        (at(a + d / 2.0, 1.0 / w), w),
                        (at(a + d, 1.0), 1.0),
                    ])
                    .map(PathSeg::Bezier)
                    .ok_or(PathCause::Curve("an ellipse"))
                })
                .collect()
        }
        C::Nurbs(n) => {
            let p = n.degree();
            if !(1..=crate::space_path::MAX_BEZIER_DEGREE).contains(&p) {
                return Err(PathCause::Curve("a B-spline of degree above 9"));
            }
            if n.points().len() > MAX_CURVE_POINTS {
                return Err(PathCause::Curve("a B-spline of too many points"));
            }
            let mut cuts = vec![t0];
            cuts.extend(n.knots().iter().copied().filter(|k| *k > t0 && *k < t1));
            cuts.push(t1);
            cuts.dedup();
            if cuts.len() > MAX_EDGE_SEGS {
                return Err(PathCause::Curve("a B-spline of more than 1000 spans"));
            }
            let bad = PathCause::Curve("a B-spline that does not evaluate");
            cuts.windows(2)
                .map(|w| {
                    let &[w0, w1] = w else {
                        return Err(bad.clone());
                    };
                    // The span over [w0, w1]: the piece of the curve between the two cuts, which
                    // has no interior knot, so its control points are the Bezier's.
                    let dom = n.domain();
                    let right = if w0 > dom.min() {
                        n.split(w0).map_err(|_| bad.clone())?.1
                    } else {
                        (**n).clone()
                    };
                    let piece = if w1 < dom.max() {
                        right.split(w1).map_err(|_| bad.clone())?.0
                    } else {
                        right
                    };
                    let ctrl: Vec<(Point3, f64)> = piece
                        .points()
                        .iter()
                        .zip(
                            piece
                                .weights()
                                .map_or_else(|| vec![1.0; piece.points().len()], <[f64]>::to_vec),
                        )
                        .map(|(q, w)| (Point3::new(q[0], q[1], q[2]), w))
                        .collect();
                    if let Some(seg) = line_or_arc(piece, &ctrl, res.zone().mm()) {
                        return Ok(seg);
                    }
                    SpaceBezier::weighted(&ctrl)
                        .map(PathSeg::Bezier)
                        .ok_or_else(|| bad.clone())
                })
                .collect()
        }
        _ => Err(PathCause::Curve("a conic")),
    }
}

/// Edge `edge` of `body` as the path segments that are its curve exactly ([`curve_segs`] within
/// `res`).
///
/// # Errors
///
/// [`PathCause::NoEdge`], and [`curve_segs`]'s.
pub fn edge_segs(body: &Brep, edge: EdgeId, res: Resolution) -> Result<Vec<PathSeg>, PathCause> {
    let e = body.edge(edge).ok_or(PathCause::NoEdge(edge))?;
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            curve_segs(curve, [interval.min(), interval.max()], res)
        }
        EdgeShape::Collapsed => Err(PathCause::Curve("a collapsed edge")),
    }
}
