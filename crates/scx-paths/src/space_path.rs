// Written for solidcorex. Apache-2.0.
//! Free-form path segments: [`SpaceBezier`] (a rational Bezier span in space), [`PathSeg`] (a
//! line, an arc or a span) and the drawn 3D spline ([`catmull_rom`]) (research 88 PT41; the
//! pin's `app/point_path.rs::SpaceBezier` and `PathSeg`, and `solidcraft_geom::catmull_rom`).
//!
//! - **Catmull-Rom.** Between fit points `P1` and `P2` the curve is the cubic of the
//!   Barry-Goldman pyramid over `P0..P3` around them, at the centripetal knots
//!   `t(i+1) = t(i) + |P(i+1) - P(i)|^(1/2)` (Barry and Goldman, SIGGRAPH 1988; Yuksel, Schaefer
//!   and Keyser, CAD 43(7), 2011). Its derivative at `P1` depends on `P1`, its two neighbours and
//!   the two knot intervals, so the spans either side of a fit point leave it with one
//!   derivative: C1, one cubic Bezier per span ([`catmull_rom::beziers`]). An open spline mirrors
//!   its end points; one of more than three points whose last point is its first (within 1e-9)
//!   is closed and wraps its neighbours.
//! - **Lengths** are the pin's: 16 pieces of the span, an 8-point Gauss-Legendre rule on each.
//!   That is a quadrature, not a bound; the numbers are queries (a length, a point at a length),
//!   recorded on no entity, so nothing is owed.
//!
//! | pin | here |
//! |---|---|
//! | `SpaceBezier` and its methods | [`SpaceBezier`] (whole) |
//! | `PathSeg::{Line, Arc, Bezier}` and `start, end, tangents, length, along, reversed, mapped` | [`PathSeg`] (whole) |
//! | `PathSeg::Curve { plane, seg }`, `of_sketch`, `space_bezier` | [`PathSeg::of_segment`]: a sketch line, arc, cubic, hyperbola arc or Bezier carried onto its plane; an ellipse arc takes its edge's curve |
//! | `catmull_rom::{is_closed, spans, samples, beziers}` | [`catmull_rom`] (whole) |

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;

/// The highest degree of a [`SpaceBezier`] (the record's).
pub const MAX_BEZIER_DEGREE: usize = 9;
/// Most control points of a [`SpaceBezier`].
pub const MAX_BEZIER_CTRL: usize = MAX_BEZIER_DEGREE + 1;
/// Pieces a span's length is integrated over (8-point Gauss-Legendre on each).
const LENGTH_PIECES: usize = 16;

/// Nodes and weights of the 8-point Gauss-Legendre rule on [-1, 1].
const GAUSS_8: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
];

/// A span's arc-length table ([`SpaceBezier::arc_table`]): the length before each of its
/// [`LENGTH_PIECES`] equal pieces of parameter, and the whole length last.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ArcTable([f64; LENGTH_PIECES + 1]);

impl ArcTable {
    /// The span's whole length.
    #[must_use]
    pub fn whole(&self) -> f64 {
        let [.., last] = self.0;
        last
    }
}

/// A homogeneous point `(x w, y w, z w, w)`.
type H = [f64; 4];

fn h_zip(a: H, b: H, f: impl Fn(f64, f64) -> f64) -> H {
    let mut out = [0.0; 4];
    for ((o, x), y) in out.iter_mut().zip(a).zip(b) {
        *o = f(x, y);
    }
    out
}

fn h_lerp(a: H, b: H, t: f64) -> H {
    h_zip(a, b, |x, y| x * (1.0 - t) + y * t)
}

/// The point at `x` of the Bezier over homogeneous `c` (de Casteljau, in place: no
/// allocation, the same sums as level by level). At most [`MAX_BEZIER_CTRL`] points are read.
fn h_point(c: &[H], x: f64) -> H {
    let mut work = [[0.0; 4]; MAX_BEZIER_CTRL];
    let n = c.len().min(MAX_BEZIER_CTRL);
    if let (Some(dst), Some(src)) = (work.get_mut(..n), c.get(..n)) {
        dst.copy_from_slice(src);
    }
    for len in (1..n).rev() {
        for i in 0..len {
            if let (Some(&a), Some(&b)) = (work.get(i), work.get(i + 1))
                && let Some(o) = work.get_mut(i)
            {
                *o = h_lerp(a, b, x);
            }
        }
    }
    let [first, ..] = work;
    first
}

/// The hodograph of the Bezier over homogeneous `c` (its derivative's control points,
/// `(c[i + 1] - c[i]) * degree`) and their count, without allocation.
fn h_hodograph(c: &[H]) -> ([H; MAX_BEZIER_CTRL], usize) {
    let mut out = [[0.0; 4]; MAX_BEZIER_CTRL];
    let n = c.len().saturating_sub(1) as f64;
    let mut k = 0;
    for (o, w) in out.iter_mut().zip(c.windows(2)) {
        if let [a, b] = w {
            *o = h_zip(*b, *a, |y, x| (y - x) * n);
            k += 1;
        }
    }
    (out, k)
}

fn xyz(h: H) -> Vec3 {
    Vec3::new(h[0], h[1], h[2])
}

/// A rational Bezier span in space: degree 1 to [`MAX_BEZIER_DEGREE`], homogeneous control
/// points `(x w, y w, z w, w)` with positive weights, on 0 to 1. A drawn 3D spline's spans are
/// cubics of weight one; an edge's NURBS curve and an ellipse are spans of their degree, exactly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpaceBezier {
    n: u8,
    p: [H; MAX_BEZIER_CTRL],
}

impl SpaceBezier {
    /// The span over `ctrl`: 2 to [`MAX_BEZIER_CTRL`] finite homogeneous points, positive weights.
    #[must_use]
    pub fn new(ctrl: &[H]) -> Option<Self> {
        let n = u8::try_from(ctrl.len().checked_sub(1)?).ok()?;
        if !(1..=MAX_BEZIER_DEGREE as u8).contains(&n)
            || ctrl
                .iter()
                .any(|q| !q.iter().all(|x| x.is_finite()) || !q.get(3).is_some_and(|w| *w > 0.0))
        {
            return None;
        }
        let mut p = [[0.0; 4]; MAX_BEZIER_CTRL];
        p.get_mut(..ctrl.len())?.copy_from_slice(ctrl);
        Some(Self { n, p })
    }

    /// The span over points with weights: `(point, weight)` pairs.
    #[must_use]
    pub fn weighted(ctrl: &[(Point3, f64)]) -> Option<Self> {
        let h: Vec<H> = ctrl
            .iter()
            .map(|(p, w)| [p.x * w, p.y * w, p.z * w, *w])
            .collect();
        Self::new(&h)
    }

    /// The cubic over `p` (weights one).
    #[must_use]
    pub fn cubic(p: [Point3; 4]) -> Option<Self> {
        Self::weighted(&p.map(|q| (q, 1.0)))
    }

    /// The degree.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.n as usize
    }

    /// The homogeneous control points.
    #[must_use]
    pub fn ctrl(&self) -> &[H] {
        self.p.get(..=self.degree()).unwrap_or(&[])
    }

    /// The point at `x` (0 to 1).
    #[must_use]
    pub fn point(&self, x: f64) -> Option<Point3> {
        let h = h_point(self.ctrl(), x);
        (h[3] > 0.0).then(|| (xyz(h) * (1.0 / h[3])).to_point())
    }

    /// Where it starts.
    #[must_use]
    pub fn start(&self) -> Point3 {
        self.point(0.0).unwrap_or(Point3::ORIGIN)
    }

    /// Where it ends.
    #[must_use]
    pub fn end(&self) -> Point3 {
        self.point(1.0).unwrap_or(Point3::ORIGIN)
    }

    /// The derivative at `x`: the quotient rule on the homogeneous curve and its hodograph.
    #[must_use]
    pub fn derivative(&self, x: f64) -> Option<Vec3> {
        let c = self.ctrl();
        let (hodograph, k) = h_hodograph(c);
        let (h, d) = (h_point(c, x), h_point(hodograph.get(..k).unwrap_or(&[]), x));
        (h[3].abs() > f64::MIN_POSITIVE)
            .then(|| (xyz(d) * h[3] - xyz(h) * d[3]) * (1.0 / (h[3] * h[3])))
            .filter(|v| v.is_finite())
    }

    /// The curvature vector at `x` (the unit tangent's rate of turn per unit of length,
    /// pointing to the centre of curvature): the quotient rule taken twice on the homogeneous
    /// curve and its first two hodographs. `None` where the span has no direction.
    #[must_use]
    pub fn curvature(&self, x: f64) -> Option<Vec3> {
        let c = self.ctrl();
        let (d1, k1) = h_hodograph(c);
        let d1 = d1.get(..k1).unwrap_or(&[]);
        let (d2, k2) = h_hodograph(d1);
        let d2 = d2.get(..k2).unwrap_or(&[]);
        let (h, h1) = (h_point(c, x), h_point(d1, x));
        let h2 = if d2.is_empty() {
            [0.0; 4]
        } else {
            h_point(d2, x)
        };
        let w = h[3];
        if w.abs() <= f64::MIN_POSITIVE {
            return None;
        }
        // P = A / w, P' = (A' - P w') / w, P'' = (A'' - 2 P' w' - P w'') / w
        let p = xyz(h) * (1.0 / w);
        let p1 = (xyz(h1) - p * h1[3]) * (1.0 / w);
        let p2 = (xyz(h2) - p1 * (2.0 * h1[3]) - p * h2[3]) * (1.0 / w);
        let speed2 = p1.dot(p1);
        let t = p1.normalized()?.as_vec();
        let k = (p2 - t * p2.dot(t)) * (1.0 / speed2);
        k.is_finite().then_some(k)
    }

    /// The span the other way round.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let mut r = *self;
        if let Some(c) = r.p.get_mut(..=self.degree()) {
            c.reverse();
        }
        r
    }

    /// The span carried by the affine map `f` of points (weights kept: an affine image of a
    /// rational Bezier is the Bezier of the images of its control points).
    #[must_use]
    pub fn mapped(&self, f: impl Fn(Point3) -> Point3) -> Option<Self> {
        let ctrl: Vec<H> = self
            .ctrl()
            .iter()
            .map(|q| {
                let p = (xyz(*q) * (1.0 / q[3])).to_point();
                let m = f(p);
                [m.x * q[3], m.y * q[3], m.z * q[3], q[3]]
            })
            .collect();
        Self::new(&ctrl)
    }

    fn speed(&self, x: f64) -> Option<f64> {
        self.derivative(x).map(Vec3::length)
    }

    /// The length from `a` to `b` (8-point Gauss-Legendre).
    fn length_between(&self, a: f64, b: f64) -> Option<f64> {
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        GAUSS_8.iter().try_fold(0.0, |sum, (x, w)| {
            Some(sum + w * half * self.speed(mid + half * x)?)
        })
    }

    /// The length before each of the pieces, and the whole length last: the table
    /// [`SpaceBezier::length_to_in`] and [`SpaceBezier::param_along_in`] read, made once by a
    /// caller that reads many points of one span.
    #[must_use]
    pub fn arc_table(&self) -> Option<ArcTable> {
        let mut out = [0.0; LENGTH_PIECES + 1];
        for i in 0..LENGTH_PIECES {
            let (a, b) = (
                i as f64 / LENGTH_PIECES as f64,
                (i + 1) as f64 / LENGTH_PIECES as f64,
            );
            let before = *out.get(i)?;
            *out.get_mut(i + 1)? = before + self.length_between(a, b)?;
        }
        out.last()
            .is_some_and(|t| t.is_finite())
            .then_some(ArcTable(out))
    }

    /// Its length (`None` for a span that does not evaluate).
    #[must_use]
    pub fn length(&self) -> Option<f64> {
        Some(self.arc_table()?.whole())
    }

    /// The point `f` (0 to 1) of the way along the span by length, and the unit direction there.
    #[must_use]
    pub fn along(&self, f: f64) -> Option<(Point3, Vec3)> {
        self.along_in(&self.arc_table()?, f)
    }

    /// [`SpaceBezier::along`] by the span's own `table` ([`SpaceBezier::arc_table`]).
    #[must_use]
    pub fn along_in(&self, table: &ArcTable, f: f64) -> Option<(Point3, Vec3)> {
        let x = self.param_along_in(table, f)?;
        Some((self.point(x)?, self.derivative(x)?.normalized()?.as_vec()))
    }

    /// The length from the start to the parameter `x` (0 to 1), by the same arc-length
    /// quadrature as [`SpaceBezier::length`] and [`SpaceBezier::param_along`] (its inverse).
    #[must_use]
    pub fn length_to(&self, x: f64) -> Option<f64> {
        self.length_to_in(&self.arc_table()?, x)
    }

    /// [`SpaceBezier::length_to`] by the span's own `table` ([`SpaceBezier::arc_table`]).
    #[must_use]
    pub fn length_to_in(&self, table: &ArcTable, x: f64) -> Option<f64> {
        let x = x.clamp(0.0, 1.0);
        let k = ((x * LENGTH_PIECES as f64).floor() as usize).min(LENGTH_PIECES - 1);
        let a = k as f64 / LENGTH_PIECES as f64;
        Some(table.0.get(k)? + self.length_between(a, x)?)
    }

    /// The parameter of the point `f` (0 to 1) of the way along the span by length (its
    /// arc-length quadrature, [`SpaceBezier::along`]'s).
    #[must_use]
    pub fn param_along(&self, f: f64) -> Option<f64> {
        self.param_along_in(&self.arc_table()?, f)
    }

    /// [`SpaceBezier::param_along`] by the span's own `table` ([`SpaceBezier::arc_table`]):
    /// the root of the length less the share wanted on the piece of the table holding it, by
    /// Newton's method (the length's derivative is the speed) kept inside the root's bracket,
    /// halving it where a step would leave it, to the last bit.
    #[must_use]
    pub fn param_along_in(&self, table: &ArcTable, f: f64) -> Option<f64> {
        let table = &table.0;
        let want = table.last()? * f.clamp(0.0, 1.0);
        let k = table
            .partition_point(|l| *l <= want)
            .saturating_sub(1)
            .min(LENGTH_PIECES - 1);
        let (a, before) = (k as f64 / LENGTH_PIECES as f64, *table.get(k)?);
        let (mut lo, mut hi) = (a, (k + 1) as f64 / LENGTH_PIECES as f64);
        let after = *table.get(k + 1)?;
        let share = if after > before {
            ((want - before) / (after - before)).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let mut x = lo + (hi - lo) * share;
        // perf: Newton converges in about five steps where halving took sixty (PF4917); the
        // cap keeps the halving's own count of steps
        for _ in 0..60 {
            let gap = before + self.length_between(a, x)? - want;
            if gap < 0.0 {
                lo = x;
            } else {
                hi = x;
            }
            let speed = self.speed(x)?;
            let step = x - gap / speed;
            let next = if speed > 0.0 && step > lo && step < hi {
                step
            } else {
                0.5 * (lo + hi)
            };
            if (next - x).abs() <= f64::EPSILON * x.abs() || hi - lo <= f64::EPSILON * hi {
                return Some(next);
            }
            x = next;
        }
        Some(x)
    }

    /// The span's piece between the parameters `a` and `b` (`0 <= a < b <= 1`), as a span of
    /// its own over `[0, 1]` (homogeneous de Casteljau, weights kept positive).
    #[must_use]
    pub fn between(&self, a: f64, b: f64) -> Option<Self> {
        if !(0.0 <= a && a < b && b <= 1.0) {
            return None;
        }
        let c = self.ctrl();
        // the part before `b`, then its part after `a / b`
        let (head, _) = split_at(c, b);
        let (_, tail) = split_at(&head, a / b);
        Self::new(&tail)
    }

    /// Points along the span, without its start, evenly in its parameter: a count aimed at
    /// chords within `tol` of it (the homogeneous second differences over the smallest weight,
    /// floored at 1e-12), at most [`MAX_SPAN_CHORDS`] chords. A heuristic, not a bound: a chord
    /// may miss `tol` (a span with unequal weights, a common weight far from one, coordinates
    /// whose second differences round away, or one past the chord cap).
    #[must_use]
    pub fn polyline(&self, tol: f64) -> Vec<Point3> {
        let k = self.chords(tol);
        (1..=k)
            .filter_map(|i| self.point(i as f64 / k as f64))
            .collect()
    }

    /// The chords [`SpaceBezier::polyline`] takes at `tol` (its heuristic count).
    fn chords(&self, tol: f64) -> usize {
        let c = self.ctrl();
        let n = self.degree() as f64;
        let wmin = c
            .iter()
            .map(|q| q[3])
            .fold(f64::INFINITY, f64::min)
            .max(1e-12);
        let bend = c
            .windows(3)
            .filter_map(|w| match w {
                [a, b, c] => {
                    Some(xyz(h_zip(h_zip(*a, *c, |x, z| x + z), *b, |s, y| s - 2.0 * y)).length())
                }
                _ => None,
            })
            .fold(0.0, f64::max)
            * n
            * (n - 1.0).max(1.0)
            / wmin;
        ((bend / (8.0 * tol.max(1e-9))).sqrt().ceil() as usize).clamp(1, MAX_SPAN_CHORDS)
    }
}

/// The most chords [`SpaceBezier::polyline`] gives a span.
pub const MAX_SPAN_CHORDS: usize = 512;

/// The homogeneous control points `c` split at `x`: the part before and the part after
/// (de Casteljau).
fn split_at(c: &[H], x: f64) -> (Vec<H>, Vec<H>) {
    let mut w = c.to_vec();
    let n = w.len();
    let (mut before, mut after) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for k in 0..n {
        if let Some(&q) = w.first() {
            before.push(q);
        }
        if let Some(&q) = w.last() {
            after.push(q);
        }
        let next: Vec<H> = w
            .windows(2)
            .filter_map(|p| match p {
                [a, b] => Some(h_lerp(*a, *b, x)),
                _ => None,
            })
            .collect();
        if k + 1 < n {
            w = next;
        }
    }
    after.reverse();
    (before, after)
}

/// A 3D path segment: a line, an arc about an axis, a helix, or a free-form span.
#[allow(clippy::large_enum_variant)] // a plain `Copy` value, as the pin's; boxing would cost a copy a span
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PathSeg {
    /// A straight line.
    Line {
        /// Start.
        a: Point3,
        /// End.
        b: Point3,
    },
    /// An arc around `centre`, turning `angle` about `axis` (right hand) from `a`.
    Arc {
        /// Start.
        a: Point3,
        /// The circle's centre.
        centre: Point3,
        /// The axis (not necessarily unit).
        axis: Vec3,
        /// The turn, signed.
        angle: f64,
    },
    /// A helix: as an arc, turning `angle` about `axis` (right hand) from `a`, rising `rise`
    /// along the unit axis per radian turned (the sign of `angle` with it: the rise is
    /// `rise * angle` in all). Its frames are closed forms (`scx_make::Piece::Helix`).
    Helix {
        /// Start.
        a: Point3,
        /// A point of the axis.
        centre: Point3,
        /// The axis (not necessarily unit).
        axis: Vec3,
        /// The turn, signed.
        angle: f64,
        /// The rise along the unit axis per radian turned.
        rise: f64,
    },
    /// A rational Bezier span of a drawn spline or of an edge's curve.
    Bezier(SpaceBezier),
}

/// `v` turned `angle` about the unit `k` through `centre`.
fn rotate_about(v: Point3, centre: Point3, k: Vec3, angle: f64) -> Point3 {
    let x = v - centre;
    let (s, c) = fmath::sin_cos(angle);
    centre + (x * c + k.cross(x) * s + k * (k.dot(x) * (1.0 - c)))
}

/// The most chords [`PathSeg::points_after_start`] gives an arc or a helix.
pub const MAX_TURN_CHORDS: usize = 4096;
/// The least turn (radians) of a chord of [`PathSeg::points_after_start`] along an arc or a
/// helix.
pub const MIN_CHORD_TURN: f64 = 1e-3;

/// The chord turn whose sag on the radius `r` is `tol`, `2 acos(1 - tol / r)` (a helix's chord
/// leaves it by the sag of its turn on the radius, its rise linear in the turn), at least
/// [`MIN_CHORD_TURN`].
fn chord_turn(r: f64, tol: f64) -> f64 {
    (2.0 * fmath::acos((1.0 - tol / r.max(1e-12)).clamp(-1.0, 1.0))).max(MIN_CHORD_TURN)
}

/// The chords of an arc or a helix of radius `r` turning `angle` within `tol`, 1 to
/// [`MAX_TURN_CHORDS`].
fn turn_chords(r: f64, angle: f64, tol: f64) -> usize {
    ((angle.abs() / chord_turn(r, tol)).ceil() as usize).clamp(1, MAX_TURN_CHORDS)
}

/// A helix's point turned `phi` from its start `a` about the unit `k` through `centre` and
/// risen `rise * phi` along it, and its radial vector there (from the axis, square to it).
/// The start's radial vector is turned and added to the start's own foot on the axis (as
/// `scx_make::Piece`'s frames place it), so a `centre` far along an axis that is a coordinate
/// axis costs no digits. On a tilted axis the start's radial projection still subtracts the
/// centre's size (as `Piece`'s does): a centre 1e12 out moves a point by about 2e-4.
fn helix_point(a: Point3, centre: Point3, k: Vec3, rise: f64, phi: f64) -> (Point3, Vec3) {
    let d = a - centre;
    let r0 = d - k * k.dot(d);
    let foot = a - r0;
    let (s, c) = fmath::sin_cos(phi);
    // r0 is square to k: Rodrigues' turn without its axial term
    let r = r0 * c + k.cross(r0) * s;
    (foot + r + k * (rise * phi), r)
}

/// A helix's unit direction of travel where its radial vector is `radial`: the turn's
/// derivative `k x radial + k rise`, against it where the turn is negative.
fn helix_tangent(k: Vec3, radial: Vec3, rise: f64, angle: f64) -> Option<Vec3> {
    Some(
        ((k.cross(radial) + k * rise) * angle.signum())
            .normalized()?
            .as_vec(),
    )
}

impl PathSeg {
    /// Where the segment starts.
    #[must_use]
    pub fn start(&self) -> Point3 {
        match *self {
            Self::Line { a, .. } | Self::Arc { a, .. } | Self::Helix { a, .. } => a,
            Self::Bezier(b) => b.start(),
        }
    }

    /// Where the segment ends.
    #[must_use]
    pub fn end(&self) -> Point3 {
        match *self {
            Self::Line { b, .. } => b,
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => axis
                .normalized()
                .map_or(a, |k| rotate_about(a, centre, k.as_vec(), angle)),
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => axis
                .normalized()
                .map_or(a, |k| helix_point(a, centre, k.as_vec(), rise, angle).0),
            Self::Bezier(b) => b.end(),
        }
    }

    /// Unit directions of the path where the segment starts and ends.
    #[must_use]
    pub fn tangents(&self) -> Option<(Vec3, Vec3)> {
        match *self {
            Self::Line { a, b } => {
                let t = (b - a).normalized()?.as_vec();
                Some((t, t))
            }
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let k = axis.normalized()?.as_vec();
                let end = rotate_about(a, centre, k, angle);
                Some((
                    k.cross(a - centre).normalized()?.as_vec(),
                    k.cross(end - centre).normalized()?.as_vec(),
                ))
            }
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let k = axis.normalized()?.as_vec();
                let (_, r0) = helix_point(a, centre, k, rise, 0.0);
                let (_, r1) = helix_point(a, centre, k, rise, angle);
                Some((
                    helix_tangent(k, r0, rise, angle)?,
                    helix_tangent(k, r1, rise, angle)?,
                ))
            }
            Self::Bezier(b) => Some((
                b.derivative(0.0)?.normalized()?.as_vec(),
                b.derivative(1.0)?.normalized()?.as_vec(),
            )),
        }
    }

    /// The path's curvature vectors where the segment starts and ends (the tangent's rate of
    /// turn per unit of length, toward the centre of curvature): none along a line, the
    /// arc's in closed form, a span's [`SpaceBezier::curvature`].
    #[must_use]
    pub fn curvatures(&self) -> Option<(Vec3, Vec3)> {
        match *self {
            Self::Line { .. } => Some((Vec3::ZERO, Vec3::ZERO)),
            Self::Arc { a, centre, .. } => {
                let to = |p: Point3| {
                    let v = centre - p;
                    v * (1.0 / v.dot(v))
                };
                let k = (to(a), to(self.end()));
                (k.0.is_finite() && k.1.is_finite()).then_some(k)
            }
            // A helix of radius r rising c per radian bends by r / (r^2 + c^2), toward its
            // axis, square to it.
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let k = axis.normalized()?.as_vec();
                let to = |phi: f64| {
                    let (_, r) = helix_point(a, centre, k, rise, phi);
                    r * (-1.0 / (r.dot(r) + rise * rise))
                };
                let k = (to(0.0), to(angle));
                (k.0.is_finite() && k.1.is_finite()).then_some(k)
            }
            Self::Bezier(b) => Some((b.curvature(0.0)?, b.curvature(1.0)?)),
        }
    }

    /// The segment's length: a line's and an arc's in closed form, a span's by its arc-length
    /// quadrature ([`SpaceBezier::length`]). `None` for a segment that does not evaluate.
    #[must_use]
    pub fn length(&self) -> Option<f64> {
        let l = match *self {
            Self::Line { a, b } => a.distance(b),
            Self::Arc {
                a, centre, angle, ..
            } => a.distance(centre) * angle.abs(),
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let k = axis.normalized()?.as_vec();
                let (_, r) = helix_point(a, centre, k, rise, 0.0);
                angle.abs() * fmath::hypot(r.length(), rise)
            }
            Self::Bezier(b) => b.length()?,
        };
        l.is_finite().then_some(l)
    }

    /// The point a fraction `f` (0 to 1) of the way along the segment by length, and the unit
    /// direction of travel there. `None` for a segment that does not evaluate or has no direction.
    #[must_use]
    pub fn along(&self, f: f64) -> Option<(Point3, Vec3)> {
        let f = f.clamp(0.0, 1.0);
        match *self {
            Self::Line { a, b } => Some((a.lerp(b, f), (b - a).normalized()?.as_vec())),
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let k = axis.normalized()?.as_vec();
                let p = rotate_about(a, centre, k, angle * f);
                Some((
                    p,
                    (k.cross(p - centre) * angle.signum())
                        .normalized()?
                        .as_vec(),
                ))
            }
            // a helix runs at one speed: the fraction of its length is that of its turn
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let k = axis.normalized()?.as_vec();
                let (p, r) = helix_point(a, centre, k, rise, angle * f);
                Some((p, helix_tangent(k, r, rise, angle)?))
            }
            Self::Bezier(b) => b.along(f),
        }
    }

    /// The span's arc-length table ([`SpaceBezier::arc_table`]) for a span, `None` for a line
    /// or an arc (whose points by length are in closed form): what [`PathSeg::along_in`]
    /// reads.
    #[must_use]
    pub fn arc_table(&self) -> Option<ArcTable> {
        match self {
            Self::Bezier(b) => b.arc_table(),
            Self::Line { .. } | Self::Arc { .. } | Self::Helix { .. } => None,
        }
    }

    /// [`PathSeg::along`], a span read by its `table` where one is given
    /// ([`PathSeg::arc_table`]; the same point, its table made once for many).
    #[must_use]
    pub fn along_in(&self, table: Option<&ArcTable>, f: f64) -> Option<(Point3, Vec3)> {
        match (self, table) {
            (Self::Bezier(b), Some(t)) => b.along_in(t, f),
            _ => self.along(f),
        }
    }

    /// The segment the other way round.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: b, b: a },
            Self::Arc {
                centre,
                axis,
                angle,
                ..
            } => Self::Arc {
                a: self.end(),
                centre,
                axis: axis * -1.0,
                angle,
            },
            // the same screw run back: about the reversed axis, its rise along it the same
            // (a helix keeps its hand either way round)
            Self::Helix {
                centre,
                axis,
                angle,
                rise,
                ..
            } => Self::Helix {
                a: self.end(),
                centre,
                axis: axis * -1.0,
                angle,
                rise,
            },
            Self::Bezier(b) => Self::Bezier(b.reversed()),
        }
    }

    /// The segment carried by the rigid motion `point` of points and `vector` of directions;
    /// `None` where a carried span no longer evaluates.
    #[must_use]
    pub fn mapped(
        &self,
        point: impl Fn(Point3) -> Point3,
        vector: impl Fn(Vec3) -> Vec3,
    ) -> Option<Self> {
        Some(match *self {
            Self::Line { a, b } => Self::Line {
                a: point(a),
                b: point(b),
            },
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => Self::Arc {
                a: point(a),
                centre: point(centre),
                axis: vector(axis),
                angle,
            },
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => Self::Helix {
                a: point(a),
                centre: point(centre),
                axis: vector(axis),
                angle,
                rise,
            },
            Self::Bezier(b) => Self::Bezier(b.mapped(point)?),
        })
    }

    /// Points along the segment after its start, its chords aimed at `tol`: a line's end, an
    /// arc's or a helix's points by its turn, a span's [`SpaceBezier::polyline`] (a heuristic
    /// count, which may miss `tol`).
    ///
    /// The limit is explicit: an arc or a helix takes at most [`MAX_TURN_CHORDS`] chords, each
    /// turning at least [`MIN_CHORD_TURN`]; one asking for more (a long coil at a fine `tol`:
    /// 100 turns of radius 5 at 0.01 asks 4967) gets that many evenly, which sag past `tol`, as
    /// do chords of a radius so large that the least turn sags past it.
    /// [`PathSeg::chords_within`] says whether `tol` is known to hold.
    #[must_use]
    pub fn points_after_start(&self, tol: f64) -> Vec<Point3> {
        match *self {
            Self::Line { b, .. } => vec![b],
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let Some(k) = axis.normalized().map(UnitVec3::as_vec) else {
                    return vec![self.end()];
                };
                let r = a.distance(centre).max(1e-12);
                // The turn per chord whose sag is `tol`: 2 acos(1 - tol / r).
                let n = turn_chords(r, angle, tol);
                (1..=n)
                    .map(|i| rotate_about(a, centre, k, angle * i as f64 / n as f64))
                    .collect()
            }
            // A chord of a helix leaves it by the sag of its turn on the radius (the rise is
            // linear in the turn): the arc's step.
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let Some(k) = axis.normalized().map(UnitVec3::as_vec) else {
                    return vec![self.end()];
                };
                let r = helix_point(a, centre, k, rise, 0.0).1.length().max(1e-12);
                let n = turn_chords(r, angle, tol);
                (1..=n)
                    .map(|i| helix_point(a, centre, k, rise, angle * i as f64 / n as f64).0)
                    .collect()
            }
            Self::Bezier(b) => b.polyline(tol),
        }
    }

    /// Whether [`PathSeg::points_after_start`] at `tol` keeps every chord within `tol`, by the
    /// chords it gives: always for a line; never for a span (unresolved: its chord count is a
    /// heuristic, with no proved bound yet); for an arc or a helix, whether the sag of each
    /// chord's turn on its radius, `2 r sin^2(turn / 4)`, or `2 r` for a chord over a whole
    /// turn or more, is within `tol` (at most [`MAX_TURN_CHORDS`] chords, each turning at least
    /// [`MIN_CHORD_TURN`], may not reach it). Below a whole turn a helix's chord leaves it
    /// furthest at its middle, by that sag, where its rise meets the chord's; from a whole turn
    /// on the diameter is an upper bound.
    #[must_use]
    pub fn chords_within(&self, tol: f64) -> bool {
        let (a, centre, axis, angle, helix) = match *self {
            Self::Line { .. } => return true,
            Self::Bezier(_) => return false,
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => (a, centre, axis, angle, false),
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                ..
            } => (a, centre, axis, angle, true),
        };
        let Some(k) = axis.normalized().map(UnitVec3::as_vec) else {
            return true;
        };
        let d = a - centre;
        let r = (d - k * k.dot(d)).length();
        // the radius the chords are counted on, as `points_after_start` counts them
        let counted = if helix {
            r.max(1e-12)
        } else {
            a.distance(centre).max(1e-12)
        };
        let n = turn_chords(counted, angle, tol);
        let turn = angle.abs() / n as f64;
        // a chord over a whole turn or more: the curve reaches across, 2r from it
        let sag = if turn < TAU {
            let q = fmath::sin(0.25 * turn);
            2.0 * r * q * q
        } else {
            2.0 * r
        };
        sag <= tol * (1.0 + 1e-9)
    }

    /// A sketch segment of `frame`'s plane as the path segment that is the same curve: a line, an
    /// arc about the plane's normal, a whole circle as one turn, a cubic, a hyperbola arc or a
    /// Bezier as its Bezier span. `None` for an ellipse (use the edge's curve instead).
    #[must_use]
    pub fn of_segment(frame: &Frame, s: &Segment) -> Option<Self> {
        let w = |p: scx_num::vector2d::Point2| {
            frame.origin() + frame.x().as_vec() * p.x + frame.y().as_vec() * p.y
        };
        let n = frame.z().as_vec();
        Some(match *s {
            Segment::Line { start, end } => Self::Line {
                a: w(start),
                b: w(end),
            },
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let mut turn = (fmath::atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y)
                    * sense.sign())
                .rem_euclid(TAU);
                if turn == 0.0 {
                    turn = TAU;
                }
                Self::Arc {
                    a: w(start),
                    centre: w(centre),
                    axis: n * sense.sign(),
                    angle: turn,
                }
            }
            Segment::Circle { centre, sense, .. } => Self::Arc {
                a: w(s.start()),
                centre: w(centre),
                axis: n * sense.sign(),
                angle: TAU,
            },
            Segment::Cubic { start, c1, c2, end } => {
                Self::Bezier(SpaceBezier::cubic([w(start), w(c1), w(c2), w(end)])?)
            }
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::Bezier(SpaceBezier::weighted(&[
                (w(start), 1.0),
                (w(apex), weight),
                (w(end), 1.0),
            ])?),
            Segment::Bezier(b) => {
                let ctrl: Vec<(Point3, f64)> = b.controls().iter().map(|&q| (w(q), 1.0)).collect();
                Self::Bezier(SpaceBezier::weighted(&ctrl)?)
            }
            _ => return None,
        })
    }
}

/// The centripetal Catmull-Rom spline through fit points (see the [module](self)).
pub mod catmull_rom {
    use scx_num::vector3d::Point3;
    use scx_num::vector3d::Vec3;

    /// Samples per span of [`samples`].
    pub const SPAN_SAMPLES: usize = 24;

    /// One span: the four points around it and their knots (`p[1]` to `p[2]` is the span).
    struct Span {
        p: [Vec3; 4],
        t: [f64; 4],
    }

    fn v(p: &Point3) -> Vec3 {
        p.to_vec()
    }

    /// Whether the spline through `fit` closes on itself: more than three points whose last is
    /// its first within 1e-9.
    #[must_use]
    pub fn is_closed(fit: &[Point3]) -> bool {
        fit.len() > 3
            && fit
                .first()
                .zip(fit.last())
                .is_some_and(|(a, b)| a.distance(*b) < 1e-9)
    }

    fn spans(fit: &[Point3]) -> Vec<Span> {
        let n = fit.len();
        let (Some(&first), Some(&second), Some(&last), Some(&before_last)) = (
            fit.first(),
            fit.get(1),
            fit.last(),
            fit.get(n.wrapping_sub(2)),
        ) else {
            return Vec::new();
        };
        let (first, second, last, before_last) = (v(&first), v(&second), v(&last), v(&before_last));
        let closed = is_closed(fit);
        let at = |i: isize| -> Vec3 {
            match usize::try_from(i) {
                Ok(i) if i < n => fit.get(i).map_or(last, v),
                Ok(_) if closed => second,
                Err(_) if closed => before_last,
                // Mirrored end tangents.
                Ok(_) => last * 2.0 - before_last,
                Err(_) => first * 2.0 - second,
            }
        };
        let tj = |a: Vec3, b: Vec3| (a - b).length().sqrt().max(1e-9);
        (0..n.saturating_sub(1))
            .map(|k| {
                let k = k as isize;
                let (p0, p1, p2, p3) = (at(k - 1), at(k), at(k + 1), at(k + 2));
                let t1 = tj(p0, p1);
                let t2 = t1 + tj(p1, p2);
                let t3 = t2 + tj(p2, p3);
                Span {
                    p: [p0, p1, p2, p3],
                    t: [0.0, t1, t2, t3],
                }
            })
            .collect()
    }

    /// The polyline of the spline through `fit`: the point itself (one point), the line (two), or
    /// [`SPAN_SAMPLES`] points per span after the first point, the last at the last fit point.
    #[must_use]
    pub fn samples(fit: &[Point3]) -> Vec<Point3> {
        if fit.len() <= 2 {
            return fit.to_vec();
        }
        let mut out: Vec<Point3> = fit.first().copied().into_iter().collect();
        for Span {
            p: [p0, p1, p2, p3],
            t: [t0, t1, t2, t3],
        } in spans(fit)
        {
            for s in 1..=SPAN_SAMPLES {
                let t = t1 + (t2 - t1) * s as f64 / SPAN_SAMPLES as f64;
                let a1 = p0 * ((t1 - t) / (t1 - t0)) + p1 * ((t - t0) / (t1 - t0));
                let a2 = p1 * ((t2 - t) / (t2 - t1)) + p2 * ((t - t1) / (t2 - t1));
                let a3 = p2 * ((t3 - t) / (t3 - t2)) + p3 * ((t - t2) / (t3 - t2));
                let b1 = a1 * ((t2 - t) / (t2 - t0)) + a2 * ((t - t0) / (t2 - t0));
                let b2 = a2 * ((t3 - t) / (t3 - t1)) + a3 * ((t - t1) / (t3 - t1));
                out.push((b1 * ((t2 - t) / (t2 - t1)) + b2 * ((t - t1) / (t2 - t1))).to_point());
            }
        }
        out
    }

    /// The spline through `fit` (three or more points) exactly, as one cubic Bezier per span from
    /// fit point to fit point: `P1`, `P1 + m1 h/3`, `P2 - m2 h/3`, `P2` (`h = t2 - t1`, `m` the
    /// derivatives of the module notes), its parameter `(t - t1) / h`. Empty for fewer than three
    /// points; `None` for a spline that does not come out finite.
    #[must_use]
    pub fn beziers(fit: &[Point3]) -> Option<Vec<[Point3; 4]>> {
        if fit.len() < 3 {
            return Some(Vec::new());
        }
        let out: Vec<[Point3; 4]> = spans(fit)
            .into_iter()
            .map(
                |Span {
                     p: [p0, p1, p2, p3],
                     t: [t0, t1, t2, t3],
                 }| {
                    let h = t2 - t1;
                    let m1 = (p1 - p0) * (1.0 / (t1 - t0)) - (p2 - p0) * (1.0 / (t2 - t0))
                        + (p2 - p1) * (1.0 / h);
                    let m2 = (p2 - p1) * (1.0 / h) - (p3 - p1) * (1.0 / (t3 - t1))
                        + (p3 - p2) * (1.0 / (t3 - t2));
                    [
                        p1.to_point(),
                        (p1 + m1 * (h / 3.0)).to_point(),
                        (p2 - m2 * (h / 3.0)).to_point(),
                        p2.to_point(),
                    ]
                },
            )
            .collect();
        out.iter().flatten().all(|p| p.is_finite()).then_some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The inversion as it was before PF4917: sixty halvings of the table's piece.
    fn by_halving(b: &SpaceBezier, f: f64) -> f64 {
        let table = b.arc_table().expect("evaluates").0;
        let want = table[LENGTH_PIECES] * f.clamp(0.0, 1.0);
        let k = table
            .partition_point(|l| *l <= want)
            .saturating_sub(1)
            .min(LENGTH_PIECES - 1);
        let (a, before) = (k as f64 / LENGTH_PIECES as f64, table[k]);
        let (mut lo, mut hi) = (a, (k + 1) as f64 / LENGTH_PIECES as f64);
        for _ in 0..60 {
            let x = 0.5 * (lo + hi);
            if before + b.length_between(a, x).expect("evaluates") < want {
                lo = x;
            } else {
                hi = x;
            }
        }
        0.5 * (lo + hi)
    }

    /// A cubic quarter (or shorter) arc of radius `rho` turning `phi`, as the skin probes
    /// draw a hairpin's U-turn and a ring (`h = 4/3 tan(phi / 4) rho`).
    fn arc_cubic(rho: f64, phi: f64) -> SpaceBezier {
        let h = 4.0 / 3.0 * fmath::tan(phi / 4.0) * rho;
        let p0 = Point3::new(0.0, 0.0, 0.0);
        let centre = Point3::new(0.0, rho, 0.0);
        let p3 = centre + Vec3::new(rho * fmath::sin(phi), -rho * fmath::cos(phi), 0.0);
        let t1 = Vec3::new(fmath::cos(phi), fmath::sin(phi), 0.0);
        SpaceBezier::cubic([p0, p0 + Vec3::X * h, p3 - t1 * h, p3]).expect("a span")
    }

    /// Newton's root (PF4917) is the halving's to within a few units of the last place, on
    /// the hairpins' and rings' cubic arcs, a straight cubic, an unevenly drawn one and a
    /// rational span; and the table made once reads as the one made per call.
    #[test]
    fn the_newton_inversion_lands_where_the_halving_did() {
        let quarter = core::f64::consts::FRAC_PI_2;
        let mut spans = vec![
            arc_cubic(4.0, quarter),
            arc_cubic(1.5, quarter),
            arc_cubic(10.0, quarter),
            arc_cubic(10.0, 350.0_f64.to_radians() / 4.0),
            SpaceBezier::cubic([
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0 / 3.0, 0.0, 0.0),
                Point3::new(20.0 / 3.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
            ])
            .expect("a span"),
            SpaceBezier::cubic([
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.1, 0.0, 0.0),
                Point3::new(5.0, 3.0, 1.0),
                Point3::new(6.0, 3.0, 4.0),
            ])
            .expect("a span"),
        ];
        let w = core::f64::consts::FRAC_1_SQRT_2;
        spans.push(
            SpaceBezier::new(&[[1.0, 0.0, 0.0, 1.0], [w, w, 0.0, w], [0.0, 1.0, 0.0, 1.0]])
                .expect("a rational span"),
        );
        let mut worst = 0.0_f64;
        for b in &spans {
            let table = b.arc_table().expect("evaluates");
            for i in 0..=2000 {
                let f = f64::from(i) / 2000.0;
                let newton = b.param_along_in(&table, f).expect("inverts");
                assert_eq!(b.param_along(f), Some(newton));
                let halved = by_halving(b, f);
                // Parameters run over [0, 1]: count in steps of the domain's ulp at 1 (the
                // halving stops 1e-20 short of 0 at f = 0, where Newton lands on 0), widened
                // where the span is slow: the length is summed to an ulp of the whole, so a
                // root is only pinned to that over the speed there.
                let slow =
                    table.whole() / b.speed(halved).expect("evaluates").max(f64::MIN_POSITIVE);
                let ulps = (newton - halved).abs() / (f64::EPSILON * slow.max(1.0));
                worst = worst.max(ulps);
                assert!(ulps <= 8.0, "{b:?} at {f}: {newton} vs {halved}");
            }
        }
        assert!(worst <= 8.0, "{worst}");
    }
}
