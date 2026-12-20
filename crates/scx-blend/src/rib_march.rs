// Written for solidcorex. Apache-2.0.
//! A rib traced from one rail end to the other (row `BL7r`, research 80 `BL7r as built`).
//!
//! The pin cuts a round by its end face, where the closed forms and its general
//! intersector decline, by marching the two surfaces' intersection from the rib's start
//! point to its end point (its two-point surface intersection). This is that march in
//! scx's terms: a predictor along `n_A x n_B`, a Newton corrector onto both surfaces in the
//! plane across the step, and the step halved until the chord's middle stays within the
//! tolerance of both surfaces and the tangent turns by less than [`TURN`]. The rib is the
//! polyline through the states. Its pcurves are read at the polyline's own parameter, along
//! which neither surface's parameters run evenly, so each step's is a parabola from the
//! feet at the step's ends and its middle ([`middle_pole`]), held to the tolerance. It answers only
//! where the certified cut (closed form, then [`scx_ssi::general::intersect`]) does not,
//! and its rib is sampled, not proved: the caller records it as owed its certificate (the
//! march's enclosure of each span, the step that lands on this path).
//!
//! The march keeps no box of its own beyond the surfaces' bounded domains: a concave
//! round's cut can leave the end face's box (row `BL7q`), and the rail ends fix which
//! piece is meant. It refuses where the surfaces are tangent along the way (no direction),
//! where the corrector does not converge on a step as short as the tolerance, and where it
//! runs past [`LONG`] times the chord without reaching the far end (another piece).

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::tol::within_contact_tol;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

/// The largest turn of the tangent over one step, in radians: 0.9 degree, so that the chord
/// before a state and the one after it ([`CHORD_COS`]) can always be brought within it by a
/// shorter step (it was 0.1, PF2117).
const TURN: f64 = 0.015_707_963_267_948_967;

/// The most a chord closing on a tangent end may leave the march's tangent ([`close`]), in
/// radians: the step's old bound, kept there, where the surfaces' normals close up.
const CLOSE_TURN: f64 = 0.1;

/// The least cosine between a marched step's chord and the one before it (0.9 degree). The
/// rib is a polyline, so each inner state is a corner, and Full's check fails a corner over
/// one degree (`AssertValid` test 8, [`scx_curve::COSINE_TOL`]; PF2117): a short rib of a
/// small radius, whose step [`march`] caps at an eighth of its chord before the sag binds,
/// turned 1.17 degrees at each state. The tenth of a degree short of the check keeps its
/// enclosure of the corner off the bound.
const CHORD_COS: f64 = 0.999_876_632_481_660_6;

/// How many chords long the march may run before it is taken to be on another piece.
const LONG: f64 = 8.0;

/// The most steps one march takes.
const STEPS: u64 = 20_000;

/// How many equal parts a step or a span is read at: a closing chord onto a tangent end, a
/// span of a rib solved from one ([`from_tangent_end`]), and the quartic of a marched step
/// ([`Pair::chord`]).
const PARTS: u32 = 32;

/// The room a reading at [`PARTS`] parts is given, since the largest distance is between the
/// places read. Of the vectors of polynomials up to degree 5 that vanish at both ends, the
/// worst found in a search reads 2.1 % low (0.9 % up to degree 4). It is no bound: a surface's
/// own knot inside the span, or a difference of higher order, is not covered.
const ROOM: f64 = 1.0 + 1.0 / 32.0;

/// The share of the tolerance a chord toward a tangent end may sag. The face the rib
/// bounds thins to nothing at that end, so the area it loses is the sag along the whole
/// rib, not a band at the tolerance; at the full tolerance a closed shoulder's volume
/// (`12060-round-closed-shoulder-at-tangent-seam`, truth to 1e-5 mm^3) missed by 3.3e-5.
const TANGENT_SAG: f64 = 0.1;

/// Where along a step its pcurves are read, as `y` in `[-1, 1]`: halfway, and where a parabola
/// through a cubic's ends and middle is furthest from it (`y^2 = 1/3`).
const READ: [f64; 3] = [-0.577_350_269_189_625_8, 0.0, 0.577_350_269_189_625_8];

/// Why a march gave no rib.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Miss {
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
    /// No rib between the ends: the caller keeps its own refusal.
    Declined,
}

impl From<Exhausted> for Miss {
    fn from(x: Exhausted) -> Self {
        Self::Exhausted(x)
    }
}

impl From<Stopped> for Miss {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// A marched rib: a polyline through points on both surfaces, its pcurves on the same
/// parameter (chord length), and the largest gap the march sampled.
#[derive(Debug, Clone)]
pub(crate) struct Marched {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on: [Curve2; 2],
    /// The largest sampled distance of the curve from either pcurve on its surface at the same
    /// parameter, and so from both surfaces, and of the curve from the cut, in mm. A chord
    /// closing on a tangent end is read against the surfaces alone: beside that end points on
    /// both to the tolerance are far from where they cross (what
    /// [`RibTangentEnd`](scx_num::cert::Owed::RibTangentEnd) owes there).
    pub(crate) gap: f64,
    /// Whether one end is a tangent end, closed by a chord (row `BL7s`).
    pub(crate) tangent_end: bool,
    /// [`Owed::ScxRetry`](scx_num::cert::Owed::ScxRetry) where the march closed on its
    /// tangent end after a step failed (RD53), for the caller's record.
    pub(crate) owed: Option<scx_num::cert::Owed>,
    /// The end surface's standoff `lambda0` from the tangent end the rib was solved with
    /// ([`Standoff`]), `None` for the rib of the surfaces as they are. [`Self::gap`] then
    /// holds it: the pcurve on the end surface is up to `|lambda0|` from the curve.
    pub(crate) standoff: Option<f64>,
    /// Where the rib turns a corner, a knot of full multiplicity: a [`Touch`]'s rib's `M`
    /// ([`between_touching`]), which the caller makes two edges. `None` elsewhere.
    pub(crate) corner: Option<f64>,
}

/// The standoff of the end surface at a tangent end whose seam the model holds as a touch
/// (the pin's `tangent_end_rib::Standoff`, #20421).
///
/// Where the end face stands off the support's face by up to what the model allows between
/// their seam and the end face (a side a hair inside or outside a cylinder's tangent plane,
/// joined along one line at the touch), the tangent end `P` is on the round and `lambda0`
/// off the end surface along its unit normal `n` at `P`'s foot. The round then meets the end
/// surface on a curve that misses `P`: no curve from `P` lies on both near `P`. The rib of
/// such an end is the round's against the end surface moved to the touch, the move taken
/// off toward the far rail: at the rib's parameter `t` the point `X` of the round's section
/// with `X + lambda(t) n` on the end surface, `lambda(t) = lambda0 (1 - t^power)`. It passes
/// through `P`, where it is a true tangent end, and ends on both surfaces at the far rail;
/// every point of it is within `|lambda0|` of the end surface.
#[derive(Debug, Clone, Copy)]
struct Standoff {
    /// The end surface's unit normal at the tangent end's foot.
    n: Vec3,
    /// The end surface's foot less the tangent end, along `n`.
    lambda0: f64,
    /// The contact order, twice it where the section runs as `t^2` (an odd order): `q` at
    /// least the order keeps the along offset's law `alpha ~ s^(k/2)` at `P`.
    power: i32,
}

impl Standoff {
    /// `lambda(t) n`, the move of the end surface at the rib's parameter `t`.
    fn shift(&self, t: f64) -> Vec3 {
        self.n * (self.lambda0 * (1.0 - fmath::powi(t, self.power)))
    }

    /// The standoff of the end surface (the pair's second) at the tangent end `p`, its foot
    /// `foot` there (the pin's `standoff_at`): where it is past what two copies of one point
    /// differ by in rounding and within `allow`, what the model allows between the seam and
    /// the end face; `None` otherwise, or where the end surface has no normal there or the
    /// order has no power.
    fn at(pair: &Pair<'_>, order: u32, p: Point3, foot: Point2, allow: f64) -> Option<Self> {
        if allow.is_nan() || allow <= 0.0 {
            return None;
        }
        let e = pair.eval(1, foot)?;
        let normal = e.su.cross(e.sv);
        let length = normal.length();
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        let n = normal * (1.0 / length);
        let lambda0 = (e.p - p).dot(n);
        let size = e.p.max_dimension().max(p.max_dimension());
        let odd = order % 2 == 1;
        let power = i32::try_from(order)
            .ok()?
            .checked_mul(if odd { 2 } else { 1 })?;
        let allow = Length::from_mm(allow);
        let held = !within_contact_tol(lambda0.abs(), Length::ZERO, size)
            && within_contact_tol(lambda0.abs(), allow, size);
        held.then_some(Self { n, lambda0, power })
    }
}

/// A point of both surfaces: its parameters on each, its place, and the surfaces there.
#[derive(Debug, Clone, Copy)]
struct State {
    uv: [Point2; 2],
    p: Point3,
    at: [Eval; 2],
}

impl State {
    /// The cross product of the two unit normals; `None` where a surface has none.
    fn turn(&self) -> Option<Vec3> {
        let [a, b] = self.at;
        let (na, nb) = (a.su.cross(a.sv), b.su.cross(b.sv));
        let (la, lb) = (na.length(), nb.length());
        (la > 0.0 && lb > 0.0).then(|| na.cross(nb) * (1.0 / (la * lb)))
    }

    /// The unit tangent here, along `along`'s side; `None` where the surfaces touch.
    fn tangent(&self, along: Vec3) -> Option<Vec3> {
        self.direction(along, 1e-3)
    }

    /// Only a march towards a tangent end with its closing chord
    /// still too oblique uses the lower floor. There the corrected
    /// crossing gives the point and the previous tangent its side.
    fn direction(&self, along: Vec3, least: f64) -> Option<Vec3> {
        let d = self.turn()?;
        let len = d.length();
        if !(len > least && len.is_finite()) {
            return None;
        }
        let d = d * (1.0 / len);
        Some(if d.dot(along) < 0.0 { d * -1.0 } else { d })
    }
}

/// One surface's point and first partials.
#[derive(Debug, Clone, Copy)]
struct Eval {
    p: Point3,
    su: Vec3,
    sv: Vec3,
}

impl Eval {
    /// The parameters' rates along `t` here (least squares).
    fn rates(&self, t: Vec3) -> Option<Point2> {
        let (g11, g12, g22) = (
            self.su.dot(self.su),
            self.su.dot(self.sv),
            self.sv.dot(self.sv),
        );
        let det = g11 * g22 - g12 * g12;
        if det.is_nan() || det.abs() <= 0.0 {
            return None;
        }
        let (r1, r2) = (self.su.dot(t), self.sv.dot(t));
        Some(Point2::new(
            (g22 * r1 - g12 * r2) / det,
            (g11 * r2 - g12 * r1) / det,
        ))
    }
}

/// The pair being marched.
struct Pair<'a> {
    s: [&'a Surface; 2],
    /// Bounded domains the march stays inside, with `slack` in parameter.
    dom: [Option<Extent2d>; 2],
    tol: f64,
}

impl Pair<'_> {
    fn eval(&self, k: usize, uv: Point2) -> Option<Eval> {
        let s = self.s.get(k)?;
        let j = s.jet::<1>(uv, [Approach::Above; 2]);
        let e = Eval {
            p: j.point().to_point(),
            su: j.get(1, 0)?,
            sv: j.get(0, 1)?,
        };
        (e.p.is_finite() && e.su.is_finite() && e.sv.is_finite()).then_some(e)
    }

    fn inside(&self, k: usize, uv: Point2) -> bool {
        let Some(Some(d)) = self.dom.get(k) else {
            return true;
        };
        let su = 1e-6 * (d.x_max() - d.x_min());
        let sv = 1e-6 * (d.y_max() - d.y_min());
        uv.x >= d.x_min() - su
            && uv.x <= d.x_max() + su
            && uv.y >= d.y_min() - sv
            && uv.y <= d.y_max() + sv
    }

    /// Whether `p`, at `uv` on surface `k` outside its bounded domain, lies within the
    /// tolerance of the surface at `uv` held to the domain: just past its side.
    fn by_side(&self, k: usize, uv: Point2, p: Point3) -> bool {
        let Some(Some(d)) = self.dom.get(k) else {
            return true;
        };
        let held = Point2::new(
            uv.x.clamp(d.x_min(), d.x_max()),
            uv.y.clamp(d.y_min(), d.y_max()),
        );
        self.eval(k, held)
            .is_some_and(|e| (e.p - p).length() <= self.tol)
    }

    /// The pair with each bounded domain widened to hold the parameters of `ends`, the rib's
    /// corrected ends: the pin's `surface_plane_curve` keeps its trace to the domain widened
    /// to the accepted end parameters (#23575), which a projection onto the end face may
    /// place within the tolerance past an open side.
    fn widened(&self, ends: [&State; 2]) -> Self {
        let mut dom = self.dom;
        for (k, d) in dom.iter_mut().enumerate() {
            if let Some(e) = d {
                let at = ends.iter().filter_map(|st| st.uv.get(k).copied());
                if let Some(w) = Extent2d::hull([e.min(), e.max()].into_iter().chain(at)) {
                    *e = w;
                }
            }
        }
        Self {
            s: self.s,
            dom,
            tol: self.tol,
        }
    }

    fn state(&self, uv: [Point2; 2]) -> Option<State> {
        let [a, b] = [self.eval(0, uv[0])?, self.eval(1, uv[1])?];
        Some(State {
            uv,
            p: a.p.midpoint(b.p),
            at: [a, b],
        })
    }

    /// The point of both surfaces nearest `guess` in the plane through `q` across `t`, by
    /// Newton's method on `A(uv_a) = B(uv_b)`, `(A - q) . t = 0`. `t` is a unit vector: the
    /// plane's row is weighed against the partials' in [`solve4`]'s singular test.
    fn correct(&self, guess: [Point2; 2], q: Point3, t: Vec3) -> Option<State> {
        self.correct_within(guess, q, t, true)
    }

    /// [`Pair::correct`], held inside the domains where `bounded`; else a point outside one
    /// is taken only within the tolerance of its side ([`Pair::by_side`]): a rib's end just
    /// past an open side (the pin's `surface_plane_curve`, #23575, takes an end within its
    /// tolerance of an open side), not one on the surface's continuation well past it.
    fn correct_within(
        &self,
        guess: [Point2; 2],
        q: Point3,
        t: Vec3,
        bounded: bool,
    ) -> Option<State> {
        let mut x = [guess[0].x, guess[0].y, guess[1].x, guess[1].y];
        for _ in 0..24 {
            let uv = [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])];
            let (a, b) = (self.eval(0, uv[0])?, self.eval(1, uv[1])?);
            let d = a.p - b.p;
            let rhs = [-d.x, -d.y, -d.z, -(a.p - q).dot(t)];
            let m = [
                [a.su.x, a.sv.x, -b.su.x, -b.sv.x],
                [a.su.y, a.sv.y, -b.su.y, -b.sv.y],
                [a.su.z, a.sv.z, -b.su.z, -b.sv.z],
                [a.su.dot(t), a.sv.dot(t), 0.0, 0.0],
            ];
            let dx = solve4(m, rhs)?;
            for (xi, di) in x.iter_mut().zip(dx) {
                *xi += di;
            }
            let moved = (a.su * dx[0] + a.sv * dx[1]).length();
            if moved <= 1e-4 * self.tol && d.length() <= 1e-3 * self.tol {
                let uv = [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])];
                let st = self.state(uv)?;
                let [a, b] = st.at;
                let ok = (a.p - b.p).length() <= 1e-2 * self.tol
                    && (0..2).all(|k| {
                        let at = uv.get(k).copied().unwrap_or(uv[0]);
                        self.inside(k, at) || (!bounded && self.by_side(k, at, st.p))
                    });
                return ok.then_some(st);
            }
        }
        None
    }

    /// The parameters on surface `k` of `q`, and the surface there, found by Gauss-Newton from
    /// `guess`; `None` unless the point there is within the tolerance of `q` and inside the
    /// domain.
    fn foot(&self, k: usize, guess: Point2, q: Point3) -> Option<(Point2, Eval)> {
        let (uv, e) = self.nearest(k, guess, q)?;
        ((e.p - q).length() <= self.tol).then_some((uv, e))
    }

    /// The point of surface `k` nearest `q` within its box, by Newton's steps from `guess`,
    /// however far from `q` it is.
    fn nearest(&self, k: usize, guess: Point2, q: Point3) -> Option<(Point2, Eval)> {
        let mut uv = guess;
        for _ in 0..24 {
            let e = self.eval(k, uv)?;
            let r = q - e.p;
            let (g11, g12, g22) = (e.su.dot(e.su), e.su.dot(e.sv), e.sv.dot(e.sv));
            let det = g11 * g22 - g12 * g12;
            if det.is_nan() || det.abs() <= 0.0 {
                return None;
            }
            let (r1, r2) = (e.su.dot(r), e.sv.dot(r));
            let du = (g22 * r1 - g12 * r2) / det;
            let dv = (g11 * r2 - g12 * r1) / det;
            uv = Point2::new(uv.x + du, uv.y + dv);
            if (e.su * du + e.sv * dv).length() <= 1e-4 * self.tol {
                break;
            }
        }
        let e = self.eval(k, uv)?;
        self.inside(k, uv).then_some((uv, e))
    }

    /// The chord from `s0` to `s1` with its pcurves' middles on the cut there. `None` where
    /// the chord's sag from the cut at its middle, or a pcurve's distance from the chord, on
    /// its surface, is over the tolerance ([`largest`], from three readings).
    fn chord(&self, s0: &State, s1: &State, t: Vec3) -> Option<Chord> {
        let mid = s0.p.midpoint(s1.p);
        let guess = [s0.uv[0].midpoint(s1.uv[0]), s0.uv[1].midpoint(s1.uv[1])];
        // The plane across the chord by its unit direction: [`Pair::correct`]'s singular test
        // weighs its plane row against the partials, so a chord's length there made the test
        // depend on the step against the parameters' scale (row PF1791: a mitre at 6000 mm
        // refused where it built at a fifth of the size).
        let across = (s1.p - s0.p).normalized().map_or(t, UnitVec3::as_vec);
        let m = self.correct(guess, mid, across)?;
        let sag = (m.p - mid).length();
        if sag.is_nan() || sag > self.tol {
            return None;
        }
        let mut gap = sag;
        for (k, ((a, b), on)) in s0.uv.iter().zip(&s1.uv).zip(&m.uv).enumerate() {
            let pole = middle_pole(*a, *on, *b);
            let off = |y: f64| {
                let f = 0.5 * (1.0 + y);
                let (wa, wm, wb) = ((1.0 - f) * (1.0 - f), 2.0 * f * (1.0 - f), f * f);
                let uv = Point2::new(
                    wa * a.x + wm * pole.x + wb * b.x,
                    wa * a.y + wm * pole.y + wb * b.y,
                );
                Some(self.eval(k, uv)?.p - s0.p.lerp(s1.p, f))
            };
            let [before, half, after] = READ;
            gap = gap.max(largest([off(before)?, off(half)?, off(after)?]));
        }
        (gap <= self.tol).then_some(Chord { sag, gap, on: m.uv })
    }

    /// How far the pcurves `on`, on their surfaces, are from `curve` over the span `over`, at
    /// the same parameter: the largest of the readings at the ends of its [`PARTS`] parts (its
    /// own ends too: a rib's last point is the one it was given, not the one solved), with
    /// [`ROOM`].
    /// `None` where a curve or a surface has no value there.
    fn apart(
        &self,
        curve: &NurbsCurve<3>,
        on: [&NurbsCurve<2>; 2],
        over: (f64, f64),
        standoff: Option<&Standoff>,
    ) -> Option<f64> {
        let mut gap: f64 = 0.0;
        for i in 0..=PARTS {
            let t = over.0 + (over.1 - over.0) * (f64::from(i) / f64::from(PARTS));
            let [x, y, z] = curve.point(t, Approach::Above).ok()?;
            let x = Point3::new(x, y, z);
            for (k, c) in on.iter().enumerate() {
                let [u, v] = c.point(t, Approach::Above).ok()?;
                // the pcurve on the end surface against the rib's foot there ([`Standoff`])
                let to = match standoff {
                    Some(s) if k == 1 => x + s.shift(t),
                    _ => x,
                };
                let off = self.eval(k, Point2::new(u, v))?.p - to;
                gap = gap.max(off.length());
            }
        }
        Some(gap * ROOM)
    }
}

/// The largest length over a step of the difference that is nothing at its ends and `d` at
/// [`READ`]: of the one quartic through those five, `(1 - y^2) (a + b y + c y^2)`, read at
/// [`PARTS`] parts with [`ROOM`]. The readings alone are no such figure: where a step's sag and
/// its cubic error lie along one line, the largest is 14 % over the largest of the three.
fn largest(d: [Vec3; 3]) -> f64 {
    let [before, half, after] = d;
    let (before, after) = (before * 1.5, after * 1.5);
    let b = (after - before) * (0.5 * 3.0_f64.sqrt());
    let c = ((after + before) * 0.5 - half) * 3.0;
    let mut most: f64 = 0.0;
    for i in 1..PARTS {
        let y = 2.0 * f64::from(i) / f64::from(PARTS) - 1.0;
        let v = (half + (b + c * y) * y) * (1.0 - y * y);
        most = most.max(v.dot(v));
    }
    most.sqrt() * ROOM
}

/// The middle control point of a step's parabola from `a` to `b`: through `m` halfway, held to
/// the box of the three feet. So the pcurve runs no further than they do: a rib that comes
/// in along its rail (a curvature-continuous round's) would else pass the end face's side.
fn middle_pole(a: Point2, m: Point2, b: Point2) -> Point2 {
    let held =
        |a: f64, m: f64, b: f64| (2.0 * m - 0.5 * (a + b)).clamp(a.min(m).min(b), a.max(m).max(b));
    Point2::new(held(a.x, m.x, b.x), held(a.y, m.y, b.y))
}

/// One step's chord ([`Pair::chord`]).
#[derive(Debug, Clone, Copy)]
struct Chord {
    /// The space chord's distance from the cut at its middle.
    sag: f64,
    /// The largest of that and of the pcurves' distances from the chord.
    gap: f64,
    /// The feet at its middle.
    on: [Point2; 2],
}

/// A march's answer: the states in order, each step's feet at its middle, and the largest
/// sampled distance between the rib's curves and from the cut.
struct Rib {
    states: Vec<State>,
    middles: Vec<[Point2; 2]>,
    gap: f64,
    /// The march closed after a step failed (RD53).
    retried: bool,
}

impl Rib {
    /// [`close`]'s run from `from` pushed, each piece's pcurves straight.
    fn close_with(&mut self, from: State, run: Vec<(State, f64)>) {
        let mut prev = from;
        for (st, gap) in run {
            self.push(st, straight(&prev, &st), gap);
            prev = st;
        }
    }

    fn push(&mut self, to: State, middle: [Point2; 2], gap: f64) {
        self.states.push(to);
        self.middles.push(middle);
        self.gap = self.gap.max(gap);
    }

    /// The same rib from its other end.
    fn reversed(mut self) -> Self {
        self.states.reverse();
        self.middles.reverse();
        self
    }
}

/// The rib of `a` and `b` from `ends[0]` to `ends[1]`, each given with its parameters on
/// `a` then `b`. `dom` bounds the parameters on each surface (`None`: unbounded); `tol` is
/// the most the polyline may stand from either surface; `reach` is how far a corrected end
/// may stand from its given point; `round`, where `a` is the round, is its box, whose
/// section parameter names the band between the rails the rib leaves its start into and
/// keeps to ([`heading`], [`Strip`]): a rib that leaves it, or ends on another turn of the
/// far rail, declines.
///
/// # Errors
///
/// [`Miss::Exhausted`] and [`Miss::Stopped`] as the budget and `stop` say; else
/// [`Miss::Declined`] where it finds no rib between the ends (see the module docs).
#[allow(clippy::too_many_arguments)]
pub(crate) fn between(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    round: Option<&Extent2d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
    };
    let [(p0, uv0), (p1, uv1)] = ends;
    let chord = p1 - p0;
    let len = chord.length();
    if len.is_nan() || len <= 4.0 * tol {
        return Err(Miss::Declined);
    }
    let start = pair.state(uv0).ok_or(Miss::Declined)?;
    let fin = pair.state(uv1).ok_or(Miss::Declined)?;
    // A tangent end (row `BL7s`) has no direction: the march runs from the other end
    // toward it and closes on it (see [`march`]); two tangent ends decline.
    match (start.tangent(chord), fin.tangent(chord)) {
        (Some(t0), Some(t1)) => {
            // the ends corrected, each inside the domains or just past a side of one, within
            // `reach` of the given points, and the domains widened to hold them (#23575)
            let first = pair
                .correct_within(uv0, p0, t0, false)
                .ok_or(Miss::Declined)?;
            let last = pair
                .correct_within(uv1, p1, t1, false)
                .ok_or(Miss::Declined)?;
            if !((first.p - p0).length() <= reach && (last.p - p1).length() <= reach) {
                return Err(Miss::Declined);
            }
            let pair = pair.widened([&first, &last]);
            let (along, strip) =
                heading(&pair, round, &first, &last, reach).ok_or(Miss::Declined)?;
            let rib = march(&pair, first, last, along, false, len, budget, stop)?;
            if strip.is_some_and(|s| !s.holds(a, &rib.states)) {
                return Err(Miss::Declined);
            }
            polyline(&rib, false).ok_or(Miss::Declined)
        }
        (Some(t0), None) => {
            let first = pair.correct(uv0, p0, t0).ok_or(Miss::Declined)?;
            let last = touching(&pair, fin, p1, reach)?;
            if (first.p - p0).length() > reach {
                return Err(Miss::Declined);
            }
            let (along, strip) =
                heading(&pair, round, &first, &last, reach).ok_or(Miss::Declined)?;
            let rib = march(&pair, first, last, along, true, len, budget, stop)?;
            if strip.is_some_and(|s| !s.holds(a, &rib.states)) {
                return Err(Miss::Declined);
            }
            polyline(&rib, true).ok_or(Miss::Declined)
        }
        (None, Some(t1)) => {
            let last = pair.correct(uv1, p1, t1).ok_or(Miss::Declined)?;
            let first = touching(&pair, start, p0, reach)?;
            if (last.p - p1).length() > reach {
                return Err(Miss::Declined);
            }
            let (along, strip) =
                heading(&pair, round, &last, &first, reach).ok_or(Miss::Declined)?;
            let rib = march(&pair, last, first, along, true, len, budget, stop)?;
            if strip.is_some_and(|s| !s.holds(a, &rib.states)) {
                return Err(Miss::Declined);
            }
            polyline(&rib.reversed(), true).ok_or(Miss::Declined)
        }
        (None, None) => Err(Miss::Declined),
    }
}

/// An end of a rib the caller has ruled one place with the end surface though the two
/// surfaces part there (row `PF4137`): a round run on past a vertex whose next edge bends
/// under the round's edge continued by no more than the zone ([`crate::plan::run_on_fin`]).
/// The material between them, `depth` deep and `length` long, is one place with the round's
/// support continued (12-10 (a)) and goes with the run-on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Touch {
    /// How deep the material the rib runs across is, in mm.
    pub(crate) depth: f64,
    /// How far past the vertex it runs along the round's edge continued, in mm.
    pub(crate) length: f64,
}

/// The rib of the round `a` (over `round`, its section's contact order `order`) and end
/// surface `b` between its rails' ends `ends`, where one end is a [`Touch`]: the end at which
/// the surfaces lie flatter (the smaller angle between their normals; the other end leaves
/// along a direction). Row `PF4137`.
///
/// The end surface leaves the round's support at the touch and comes back to it past the
/// material it takes off: the two surfaces' cut meets the round's rail line at the touch (the
/// section parameter at the touch's, the iso line the rail runs on) a second time, at `M`,
/// the fin's length past it, and there the cut leaves the rail line square to it, as a
/// tangent end's rib does (the section's circle lies in the end surface's tangent plane at
/// `M` to the first order). So the rib is two pieces with a corner at `M`:
/// - the foot, from the touch to `M` along the rail line, on the round exactly and off the
///   end surface by at most the material's depth (the rib's curve halfway, each surface half
///   that from it, recorded in [`Marched::gap`]);
/// - the cut, from `M` to the other end, solved section by section from `M` as a tangent
///   end's rib ([`from_tangent_end`]), on both surfaces.
///
/// The rib's curve and pcurves are one cubic each with a knot of full multiplicity at `M`,
/// [`Marched::corner`]; the caller makes the two pieces two edges at it. The rib is held
/// between its rails on the round (the section parameter between the ends' own): past the
/// rail the cut goes on off the round.
///
/// # Errors
///
/// As [`from_tangent_end`]'s, and [`Miss::Declined`] where `a` has no section parameter, the
/// touch is not the flatter end, the rail line does not come back to the end surface between
/// the ends, or the foot's fit is not within the tolerance of its points.
#[allow(clippy::too_many_arguments)]
pub(crate) fn between_touching(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    round: &Extent2d,
    order: u32,
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    touch: Touch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    if !(touch.depth >= 0.0 && touch.length > 0.0) {
        return Err(Miss::Declined);
    }
    let mut ends = ends;
    ends[1].1[0] = turned_to(a, ends[0].1[0], ends[1].1[0]);
    let section = section_of(a, round, ends[0].1[0], ends[1].1[0]).ok_or(Miss::Declined)?;
    let split = move |uv: Point2| {
        if section == 0 {
            (uv.x, uv.y)
        } else {
            (uv.y, uv.x)
        }
    };
    let join = move |sigma: f64, alpha: f64| {
        if section == 0 {
            Point2::new(sigma, alpha)
        } else {
            Point2::new(alpha, sigma)
        }
    };
    let mut dom = dom;
    if dom[0].is_none() {
        let d = a.domain();
        let (s0, a0) = split(ends[0].1[0]);
        let (s1, a1) = split(ends[1].1[0]);
        // along the rib, the along parameter's run is free: a period, or the whole line
        let period = if section == 0 {
            d.v.period()
        } else {
            d.u.period()
        };
        let along = match period {
            Some(p) => (a0.min(a1) - p, a0.max(a1) + p),
            None => (f64::MIN, f64::MAX),
        };
        let lo = join(s0.min(s1), along.0);
        let hi = join(s0.max(s1), along.1);
        dom[0] = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y);
        if dom[0].is_none() {
            return Err(Miss::Declined);
        }
    }
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
    };
    let start = pair.state(ends[0].1).ok_or(Miss::Declined)?;
    let fin = pair.state(ends[1].1).ok_or(Miss::Declined)?;
    let flat = |s: &State| s.turn().map(Vec3::length);
    let k = match (flat(&start), flat(&fin)) {
        (Some(x), Some(y)) if x <= y => 0,
        (Some(_), Some(_)) => 1,
        _ => return Err(Miss::Declined),
    };
    let [(p_t, at_t), (p_o, at_o)] = if k == 0 { ends } else { [ends[1], ends[0]] };
    touching(&pair, if k == 0 { start } else { fin }, p_t, reach)?;
    let (sigma, alpha_t) = split(at_t[0]);
    let (_, alpha_o) = split(at_o[0]);
    budget.charge(1)?;
    stop.check()?;
    let m = rail_meets(&pair, sigma, alpha_t, alpha_o, at_t[1], touch, &join)?;
    let (_, alpha_m) = split(m.uv[0]);
    // the cut, from `M` (its tangent end) to the other end
    let cut = from_tangent_end_at(
        a,
        b,
        dom,
        round,
        order,
        [(m.p, m.uv), (p_o, at_o)],
        tol,
        reach,
        0.0,
        Some(0),
        budget,
        stop,
    )?;
    let foot = foot_run(
        &pair, sigma, alpha_t, alpha_m, at_t[1], p_t, &m, &join, budget, stop,
    )?;
    let (Curve::Nurbs(c3), [Curve2::Nurbs(cf), Curve2::Nurbs(ce)]) = (&cut.curve, &cut.on) else {
        return Err(Miss::Declined);
    };
    // each piece on its own length (its control polygon's), so that the rib's parameter
    // runs at about its speed in space on both sides of the corner
    let (lf, lc) = (polygon(&foot.0), polygon(c3));
    let (Some(j3), Some(jf), Some(je)) = (
        joined(&foot.0, c3, lf, lc),
        joined(&foot.1, cf, lf, lc),
        joined(&foot.2, ce, lf, lc),
    ) else {
        return Err(Miss::Declined);
    };
    let corner = lf;
    let (j3, jf, je, corner) = if k == 0 {
        (j3, jf, je, corner)
    } else {
        let d = j3.domain();
        let back = d.min() + d.max() - corner;
        (j3.reversed(), jf.reversed(), je.reversed(), back)
    };
    Ok(Marched {
        over: j3.domain(),
        curve: Curve::Nurbs(Arc::new(j3)),
        on: [Curve2::Nurbs(Arc::new(jf)), Curve2::Nurbs(Arc::new(je))],
        gap: cut.gap.max(foot.3),
        tangent_end: true,
        owed: None,
        standoff: None,
        corner: Some(corner),
    })
}

/// The side of its tangent the rib leaves `from` on toward `to`, the other end, both
/// corrected onto the two surfaces, and the strip of the round it must keep to (row PF5466,
/// review CAA1). Decided once, at the start, from the geometry:
///
/// - without a round box, or where its section parameter is not read ([`section_of`]), the
///   side of the displacement `to.p - from.p` (the pin's two-point trace,
///   `two_pnts_intersection`, heads along the chord too), and no strip;
/// - else the strip is the band of the round's section parameter between the ends, `from`'s
///   rail and `to`'s ([`Strip`]), and the side is the one whose first step, the march's own
///   (a 32nd of the chord's length), corrected onto both surfaces in the plane across it,
///   lands inside its bounded domains and in the strip within the positional allowance
///   `allow`. Where exactly one side does, that side: a rib leaves a rail into the band
///   between the rails, never out of it (row PF5466: a bore's rim round ended by a screw
///   blade's helicoid flank, whose cut leaves the rail nearly square to the chord, its
///   chord side the tube's long way round). Where both sides do (the cut runs along the
///   rail there and leaves it later) or neither does, the chord's side, as before.
///
/// The step decides by where the cut is a step on, not by its rate at the start, so a cut
/// that follows a rail and turns into the band later keeps its side however small its first
/// rate is. `None` where the surfaces touch at `from`.
fn heading(
    pair: &Pair<'_>,
    round: Option<&Extent2d>,
    from: &State,
    to: &State,
    allow: f64,
) -> Option<(Vec3, Option<Strip>)> {
    let chord = to.p - from.p;
    let t = from.tangent(chord)?;
    let (Some(round), Some(a)) = (round, pair.s.first().copied()) else {
        return Some((t, None));
    };
    let Some(strip) = Strip::of(a, round, from, to, allow) else {
        return Some((t, None));
    };
    let h = chord.length() / 32.0;
    let lands = |d: Vec3| {
        pair.correct(from.uv, from.p + d * h, d)
            .is_some_and(|st| strip.within(a, &st))
    };
    let back = t * -1.0;
    Some(if !lands(t) && lands(back) {
        (back, Some(strip))
    } else {
        (t, Some(strip))
    })
}

/// The band a rib of a round keeps to (review CAA1): the round's section parameter `k`
/// between the rails its two ends stand on, `lo` at the start's and `hi` at the far end's,
/// unwrapped there, and the allowance across it, in parameter.
///
/// On a periodic section parameter the far end is read on the start's turn, the short way:
/// that holds only for a section known to span less than half a turn, a cylinder's or a
/// torus's circular round, whose section is the minor arc between its rails
/// (`scx_surface::blend::section`'s `circle`). Any other periodic section parameter, or ends
/// half a turn apart within the allowance (either way round is as short), reads no strip.
#[derive(Debug, Clone, Copy)]
struct Strip {
    k: usize,
    lo: f64,
    hi: f64,
    /// The allowance in parameter: the positional allowance over the section's speed at
    /// the start.
    slack: f64,
}

impl Strip {
    fn of(a: &Surface, round: &Extent2d, from: &State, to: &State, allow: f64) -> Option<Self> {
        let f0 = *from.uv.first()?;
        let f1 = turned_to(a, f0, *to.uv.first()?);
        let k = section_of(a, round, f0, f1)?;
        let e = from.at.first()?;
        let (lo, hi, speed) = if k == 0 {
            (f0.x, f1.x, e.su.length())
        } else {
            (f0.y, f1.y, e.sv.length())
        };
        if speed.is_nan() || speed <= 0.0 {
            return None;
        }
        let slack = allow / speed;
        // both ends on one rail: no band between rails to keep to
        if (hi - lo).abs() <= slack {
            return None;
        }
        if let Some(p) = Self::period(a, k) {
            let circular = matches!(a, Surface::Cylinder(_) | Surface::Torus(_));
            if !circular || ((hi - lo).abs() - 0.5 * p).abs() <= slack {
                return None;
            }
        }
        Some(Self { k, lo, hi, slack })
    }

    fn period(a: &Surface, k: usize) -> Option<f64> {
        let d = a.domain();
        if k == 0 { d.u.period() } else { d.v.period() }
    }

    /// `x`, the section parameter of a point, on the turn nearest `near`.
    fn unwrapped(&self, a: &Surface, x: f64, near: f64) -> f64 {
        Self::period(a, self.k).map_or(x, |p| x + p * ((near - x) / p).round())
    }

    fn section(&self, st: &State) -> Option<f64> {
        st.uv
            .first()
            .map(|uv| if self.k == 0 { uv.x } else { uv.y })
    }

    /// Whether `x` (unwrapped) lies in the band within the slack.
    fn holds_at(&self, x: f64) -> bool {
        let (lo, hi) = if self.lo <= self.hi {
            (self.lo, self.hi)
        } else {
            (self.hi, self.lo)
        };
        x >= lo - self.slack && x <= hi + self.slack
    }

    /// Whether the point `st`, a step from the start, lies in the band.
    fn within(&self, a: &Surface, st: &State) -> bool {
        self.section(st)
            .is_some_and(|x| self.holds_at(self.unwrapped(a, x, self.lo)))
    }

    /// Whether the marched `states`, their section parameter unwrapped step by step from
    /// the start, stay in the band and end on the far rail's own copy, not on another turn.
    fn holds(&self, a: &Surface, states: &[State]) -> bool {
        let mut at = self.lo;
        for st in states {
            let Some(x) = self.section(st) else {
                return false;
            };
            at = self.unwrapped(a, x, at);
            if !self.holds_at(at) {
                return false;
            }
        }
        (at - self.hi).abs() <= self.slack
    }
}

/// The section parameter of the round `a` over `round` (0 or 1), from the ends' parameters
/// on it `f0` and `f1` (the second on the first's turn): a cylinder's first, a torus's
/// second, and of any other the one across which the ends lie on the two sides of `round`.
fn section_of(a: &Surface, round: &Extent2d, f0: Point2, f1: Point2) -> Option<usize> {
    let across = |x: f64, y: f64, lo: f64, hi: f64| {
        let slack = 1e-6 * (hi - lo).abs().max(1.0);
        ((x - lo).abs() <= slack && (y - hi).abs() <= slack)
            || ((x - hi).abs() <= slack && (y - lo).abs() <= slack)
    };
    if matches!(a, Surface::Cylinder(_)) {
        Some(0)
    } else if matches!(a, Surface::Torus(_)) {
        Some(1)
    } else if across(f0.x, f1.x, round.x_min(), round.x_max()) {
        Some(0)
    } else if across(f0.y, f1.y, round.y_min(), round.y_max()) {
        Some(1)
    } else {
        None
    }
}

/// `M` of [`between_touching`]: where the round's rail line through the touch (section
/// parameter `sigma`, from `alpha_t` toward the other end's `alpha_o`) comes back to the end
/// surface past the material the touch runs across. The line's signed distance from the end
/// surface has one sign over that material (read `touch.length` past the touch, halved
/// toward it until it has) and the other at `alpha_o`; `M` is the zero between, by
/// bisection. `guess` is the touch's parameters on the end surface.
fn rail_meets(
    pair: &Pair<'_>,
    sigma: f64,
    alpha_t: f64,
    alpha_o: f64,
    guess: Point2,
    touch: Touch,
    join: &dyn Fn(f64, f64) -> Point2,
) -> Result<State, Miss> {
    // the signed distance of the line at `alpha` from the end surface, with its feet
    let off = |alpha: f64, guess: Point2| -> Option<(f64, State)> {
        let on = join(sigma, alpha);
        let ea = pair.eval(0, on)?;
        let (uv, eb) = pair.nearest(1, guess, ea.p)?;
        let n = eb.su.cross(eb.sv);
        let len = n.length();
        if len.is_nan() || len <= 0.0 {
            return None;
        }
        let st = State {
            uv: [on, uv],
            p: ea.p.midpoint(eb.p),
            at: [ea, eb],
        };
        Some(((ea.p - eb.p).dot(n) / len, st))
    };
    let (beyond, _) = off(alpha_o, guess).ok_or(Miss::Declined)?;
    if beyond.is_nan() || beyond == 0.0 {
        return Err(Miss::Declined);
    }
    // the touch's length in the along parameter, from the line's speed at the touch
    let speed = {
        let e = pair.eval(0, join(sigma, alpha_t)).ok_or(Miss::Declined)?;
        let (s0, s1) = (e.su.length(), e.sv.length());
        if join(0.0, 1.0).x == 0.0 { s1 } else { s0 }
    };
    if speed.is_nan() || speed <= 0.0 {
        return Err(Miss::Declined);
    }
    let way = (alpha_o - alpha_t).signum();
    let mut step = way * touch.length / speed;
    let mut inside = None;
    for _ in 0..16 {
        let alpha = alpha_t + 0.5 * step;
        if (alpha - alpha_t) * (alpha_o - alpha) > 0.0
            && let Some((d, _)) = off(alpha, guess)
            && d * beyond < 0.0
        {
            inside = Some(alpha);
            break;
        }
        step *= 0.5;
    }
    let mut lo = inside.ok_or(Miss::Declined)?;
    let mut hi = alpha_o;
    let mut at = guess;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if !(mid != lo && mid != hi) {
            break;
        }
        let (d, st) = off(mid, at).ok_or(Miss::Declined)?;
        at = st.uv[1];
        if d * beyond < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (_, st) = off(hi, at).ok_or(Miss::Declined)?;
    let [ea, eb] = st.at;
    if (ea.p - eb.p).length() > 1e-2 * pair.tol {
        return Err(Miss::Declined);
    }
    Ok(st)
}

/// The foot of [`between_touching`]: from the touch (`alpha_t`) to `m` along the rail line
/// (section parameter `sigma`), as cubics on `t` in `[0, 1]` in space, on the round and on
/// the end surface, and the largest distance of the curve from either surface. Each station
/// is the line's point and its foot on the end surface, the curve halfway between; the
/// spans are doubled from 8 to [`MAX_SPANS`] until each span's middle is within `tol` of the
/// exact one. The curve starts at the touch as given, `p_t`, and ends at `m`.
#[allow(clippy::too_many_arguments)]
fn foot_run(
    pair: &Pair<'_>,
    sigma: f64,
    alpha_t: f64,
    alpha_m: f64,
    guess: Point2,
    p_t: Point3,
    m: &State,
    join: &dyn Fn(f64, f64) -> Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsCurve<3>, NurbsCurve<2>, NurbsCurve<2>, f64), Miss> {
    let station = |alpha: f64, guess: Point2| -> Option<State> {
        let on = join(sigma, alpha);
        let ea = pair.eval(0, on)?;
        let (uv, eb) = pair.nearest(1, guess, ea.p)?;
        Some(State {
            uv: [on, uv],
            p: ea.p.midpoint(eb.p),
            at: [ea, eb],
        })
    };
    let tol = pair.tol;
    let mut spans = 8_u32;
    while spans as usize <= MAX_SPANS {
        budget.charge(u64::from(spans))?;
        stop.check()?;
        let mut at: Vec<State> = Vec::with_capacity(spans as usize + 1);
        let mut g = guess;
        for j in 0..=spans {
            let f = f64::from(j) / f64::from(spans);
            let st = if j == spans {
                *m
            } else {
                let mut st = station(alpha_t + (alpha_m - alpha_t) * f, g).ok_or(Miss::Declined)?;
                // the touch is the rail's end as given
                if j == 0 {
                    st.p = p_t;
                }
                st
            };
            g = st.uv[1];
            at.push(st);
        }
        let ts: Vec<f64> = (0..=spans)
            .map(|j| f64::from(j) / f64::from(spans))
            .collect();
        let xyz: Vec<[f64; 3]> = at.iter().map(|s| [s.p.x, s.p.y, s.p.z]).collect();
        let fil: Vec<[f64; 2]> = at.iter().map(|s| [s.uv[0].x, s.uv[0].y]).collect();
        let end: Vec<[f64; 2]> = at.iter().map(|s| [s.uv[1].x, s.uv[1].y]).collect();
        let (Some(c3), Some(cf), Some(ce)) = (cubic(&xyz, &ts), cubic(&fil, &ts), cubic(&end, &ts))
        else {
            return Err(Miss::Declined);
        };
        // each span's middle against the exact station there, and the pcurves against the
        // curve in space all along
        let mut gap: f64 = 0.0;
        let mut fits = true;
        for (w, s0) in ts.windows(2).zip(&at) {
            let [t0, t1] = w else {
                return Err(Miss::Declined);
            };
            let t = 0.5 * (t0 + t1);
            let exact =
                station(alpha_t + (alpha_m - alpha_t) * t, s0.uv[1]).ok_or(Miss::Declined)?;
            let (Ok(q3), Ok(qf), Ok(qe)) = (
                c3.point(t, Approach::Above),
                cf.point(t, Approach::Above),
                ce.point(t, Approach::Above),
            ) else {
                return Err(Miss::Declined);
            };
            let (Some(on_a), Some(on_b)) = (
                pair.eval(0, Point2::new(qf[0], qf[1])),
                pair.eval(1, Point2::new(qe[0], qe[1])),
            ) else {
                return Err(Miss::Declined);
            };
            let [xa, xb] = exact.at;
            let d = (Point3::new(q3[0], q3[1], q3[2]) - exact.p)
                .length()
                .max((on_a.p - xa.p).length())
                .max((on_b.p - xb.p).length());
            if d.is_nan() || d > tol {
                fits = false;
                break;
            }
            let apart = pair
                .apart(&c3, [&cf, &ce], (*t0, *t1), None)
                .ok_or(Miss::Declined)?;
            gap = gap.max(apart);
        }
        if fits {
            return Ok((c3, cf, ce, gap));
        }
        spans *= 2;
    }
    Err(Miss::Declined)
}
/// `uv` on the turn of `to` of each periodic parameter of `s`.
fn turned_to(s: &Surface, to: Point2, uv: Point2) -> Point2 {
    let d = s.domain();
    let turn = |p: Option<f64>, to: f64, x: f64| p.map_or(x, |p| x + p * ((to - x) / p).round());
    Point2::new(
        turn(d.u.period(), to.x, uv.x),
        turn(d.v.period(), to.y, uv.y),
    )
}

/// The cubic `a` on `[0, la]` then `b` on `[la, la + lb]` (each taken there from its own
/// domain, affinely), `b` from `a`'s last point: one curve with a knot of full multiplicity
/// (a corner) where they meet. `None` unless both are non-rational clamped cubics on domains
/// of some length and `la`, `lb` are lengths.
fn joined<const N: usize>(
    a: &NurbsCurve<N>,
    b: &NurbsCurve<N>,
    la: f64,
    lb: f64,
) -> Option<NurbsCurve<N>> {
    if a.degree() != 3 || b.degree() != 3 || a.is_rational() || b.is_rational() {
        return None;
    }
    let (da, db) = (a.domain(), b.domain());
    if !(la > 0.0 && lb > 0.0 && da.length() > 0.0 && db.length() > 0.0) {
        return None;
    }
    let on_a = |x: f64| (x - da.min()) / da.length() * la;
    let on_b = |x: f64| la + (x - db.min()) / db.length() * lb;
    let (ka, kb) = (a.knots(), b.knots());
    let mut knots: Vec<f64> = ka
        .get(..ka.len().checked_sub(1)?)?
        .iter()
        .map(|&x| on_a(x))
        .collect();
    knots.extend(kb.get(4..)?.iter().map(|&x| on_b(x)));
    let mut points = a.points().to_vec();
    points.extend_from_slice(b.points().get(1..)?);
    NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()
}

/// The length of `c`'s control polygon: at least its own.
fn polygon(c: &NurbsCurve<3>) -> f64 {
    c.points()
        .windows(2)
        .map(|w| match w {
            [p, q] => Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length(),
            _ => 0.0,
        })
        .sum()
}

/// The most spans [`from_tangent_end`] solves its rib at: from 8, halved (the pin's).
const MAX_SPANS: usize = 1024;

/// The most Newton steps one section's point takes (the pin's).
const SECTION_STEPS: usize = 40;

/// Which of `ends` (each a point and its feet on `a` and `b`) is the tangent end of the round
/// `a` and end surface `b`, where the other is not, and the sine of the angle between the
/// surfaces' unit normals there: within [`State::tangent`]'s thousandth of a radian, as
/// [`from_tangent_end`] reads its ends.
/// `None` where neither or both are, the ends coincide within `4 tol`, or a surface has no
/// normal at a foot. Read before any cut, so a tangent end's rib is solved from it and never
/// intersected into it (the pin's `calc_fillet_int_side_face` at a tangent end, WR-600).
pub(crate) fn tangent_end(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
) -> Option<(usize, f64)> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
    };
    let [(p0, uv0), (p1, uv1)] = ends;
    let chord = p1 - p0;
    let len = chord.length();
    if len.is_nan() || len <= 4.0 * tol {
        return None;
    }
    let (start, fin) = (pair.state(uv0)?, pair.state(uv1)?);
    start.turn()?;
    fin.turn()?;
    let sine = |s: &State| s.turn().map_or(f64::NAN, Vec3::length);
    match (start.tangent(chord), fin.tangent(chord)) {
        (None, Some(_)) => Some((0, sine(&start))),
        (Some(_), None) => Some((1, sine(&fin))),
        _ => None,
    }
}

/// The rib of the round `a` and end surface `b` from `ends[0]` to `ends[1]` where one end
/// is a tangent end (the two surfaces touch there; the flatter one, where both normals' angles
/// are under the limit), solved section by section from that
/// end outward and never marched into it: the pin's `tangent_end_rib` (WR-600, row
/// `PT11d`). The section parameter `sigma` of `a` is the one its circles run by: a
/// cylinder's first, a torus's second, and of any other the one across which the ends lie on
/// the two sides of `round`, its domain. Each other end is read on the tangent end's turn of
/// a periodic surface. With `k` = `order`, the section's order of contact with its faces
/// ([`contact_order`]), the rib leaves the tangent end as `alpha ~ s^(k/2)` (`s` the share of
/// the section from the tangent end), so it is taken at `s = t` for an even `k` and `s = t^2`
/// for an odd one, in which `alpha` is analytic in the rib's parameter `t` (the pin's
/// `tangent_end_rib_with`), each station's point
/// exact (`section_point`, Newton on the along parameter and `b`'s uv). The three curves
/// (on `t` in `[0, 1]`: in space, on `a`, on `b`) interpolate the stations' points by
/// cubics, with the exact derivative at the end away from the tangent one
/// ([`other_end_rate`]), the spans doubled from 8 to [`MAX_SPANS`] until each span's middle on each
/// curve is within `tol` of the exact point there, and either pcurve at [`PARTS`] parts of the
/// span of the one in space. For an odd `k` past 1 the curves have zero speed at the tangent
/// end (the fork's tangency-labs/smlib@cd47efd): their first derivative there is zero and their
/// second the exact `2 (s1 - s0) dX/ds` ([`zero_speed_ends`]), and only the spans off the rib
/// are halved, as at a knee. The rib is sampled: those readings are its gap, not a proof.
///
/// # Errors
///
/// [`Miss::Exhausted`] and [`Miss::Stopped`] as the budget and `stop` say; else
/// [`Miss::Declined`] where neither end is a tangent end, an end is off either
/// surface by more than `reach`, no parameter of `a` is the section's or the ends lie on one
/// section,
/// the rib does not reach its other end, or no station count gives it within `tol`; for a
/// zero-speed rib also where the end surface is singular at the tangent end (the pin's
/// `TangentEndSingular`) or the round's section leaves its tangent plane there.
#[allow(clippy::too_many_arguments)]
pub(crate) fn from_tangent_end(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    round: &Extent2d,
    order: u32,
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    allow: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    from_tangent_end_at(
        a, b, dom, round, order, ends, tol, reach, allow, None, budget, stop,
    )
}

/// [`from_tangent_end`], the tangent end `ends[k]` where `tangent` is `Some(k)` (a
/// [`Touch`]'s `M`, [`between_touching`]), however far its normals stand apart.
#[allow(clippy::too_many_arguments)]
fn from_tangent_end_at(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    round: &Extent2d,
    order: u32,
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    allow: f64,
    tangent: Option<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
    };
    let [(p0, uv0), (p1, uv1)] = ends;
    let chord = p1 - p0;
    let len = chord.length();
    if len.is_nan() || len <= 4.0 * tol {
        return Err(Miss::Declined);
    }
    let start = pair.state(uv0).ok_or(Miss::Declined)?;
    let fin = pair.state(uv1).ok_or(Miss::Declined)?;
    let reverse = match (tangent, start.tangent(chord), fin.tangent(chord)) {
        (Some(k), _, _) => k == 1,
        (None, None, Some(_)) => false,
        (None, Some(_), None) => true,
        // a rib so short that the surfaces have hardly turned apart at its other end (row
        // `PF947`): the flatter end is the tangent one, and the stations and the gap say
        // whether the rib is one
        (None, None, None) => {
            let (Some(a), Some(b)) = (start.turn(), fin.turn()) else {
                return Err(Miss::Declined);
            };
            b.length() < a.length()
        }
        (None, Some(_), Some(_)) => return Err(Miss::Declined),
    };
    let (tan, other, p_tan, p_other) = if reverse {
        (fin, start, p1, p0)
    } else {
        (start, fin, p0, p1)
    };
    touching(&pair, other, p_other, reach)?;
    // the tangent end on both surfaces, or on the round with the end surface standing off it
    // by a standoff the model allows ([`Standoff`]): which rib is decided here, from the
    // tangent end's feet, before any is solved. (The pin solves the rib of the surfaces as
    // they are first and takes the standoff's where that is not certified; its end check
    // refuses that rib wherever the end surface stands off past the tolerance, where scx
    // takes the standoff's at once, and scx keeps the plain rib within it.)
    let standoff = match touching(&pair, tan, p_tan, reach) {
        Ok(_) => None,
        Err(miss) => {
            let [on_a, _] = tan.at;
            let on_round = (on_a.p - p_tan).length() <= tol
                && pair.inside(0, tan.uv[0])
                && pair.inside(1, tan.uv[1]);
            if !on_round {
                return Err(miss);
            }
            Some(Standoff::at(&pair, order, p_tan, tan.uv[1], allow).ok_or(miss)?)
        }
    };
    // the other end on the tangent end's turn of a periodic surface (a round's section and the
    // piece of its end are each less than half a turn)
    let turned = |k: usize, to: Point2, uv: Point2| -> Point2 {
        let Some(d) = pair.s.get(k).map(|s| s.domain()) else {
            return uv;
        };
        let near =
            |p: Option<f64>, to: f64, x: f64| p.map_or(x, |p| x + p * ((to - x) / p).round());
        Point2::new(
            near(d.u.period(), to.x, uv.x),
            near(d.v.period(), to.y, uv.y),
        )
    };
    let f0 = tan.uv[0];
    let f1 = turned(0, f0, other.uv[0]);
    // an analytic round's box is wider than its rails: its section is the circle it turns by
    let section = section_of(a, round, f0, f1).ok_or(Miss::Declined)?;
    let split = |uv: Point2| {
        if section == 0 {
            (uv.x, uv.y)
        } else {
            (uv.y, uv.x)
        }
    };
    let ((sigma0, alpha0), (sigma1, alpha1)) = (split(f0), split(f1));
    if (alpha1 - alpha0).abs() <= 1e-6 * alpha0.abs().max(1.0) {
        return Err(Miss::Declined);
    }
    let on_round = |sigma: f64, alpha: f64| {
        if section == 0 {
            Point2::new(sigma, alpha)
        } else {
            Point2::new(alpha, sigma)
        }
    };
    let odd = order % 2 == 1;
    let zero_speed = odd && order > 1;
    // perf: the pin's settling of every rib's points on faces it encloses, a few Newton
    // steps per station past the residual stop ([`settled`], [`encloses`])
    let enclosed = pair.s.iter().all(|s| encloses(s));
    let end0 = tan.uv[1];
    let end1 = turned(1, end0, other.uv[1]);
    // a section that leaves its end across the end surface at a small angle: a chamfer's
    // section map without a knee, a round's knee halved where it is off (the pin's
    // `transverse_start`, #24070; for contact order 1 or 2, and not for a zero-speed rib)
    let slant = if zero_speed || standoff.is_some() {
        None
    } else {
        transverse_start(
            &pair,
            section,
            order,
            f0,
            end0,
            sigma1 - sigma0,
            alpha1 - alpha0,
        )
    };
    let lin = slant.map_or(0.0, |s| s.sigma_lin);
    // an odd order leaves the tangent end as `alpha ~ s^(k/2)`: `s = t^2` makes it analytic
    // in `t` (the pin's), and for a chamfer crossing at a slant `s = t (lin + (1 - lin) t)`
    let share = |t: f64| {
        if !odd {
            t
        } else if lin > 0.0 {
            t * (lin + (1.0 - lin) * t)
        } else {
            t * t
        }
    };
    let sigma_at = |t: f64| sigma0 + (sigma1 - sigma0) * share(t);
    // the exact point at `t` from a guess, on the other end's side of the tangent end
    // a zero-speed rib's points, and every rib's on enclosed faces, settled ([`settled`])
    let solve = |t: f64, alpha: f64, uv: Point2| {
        let sigma = sigma_at(t);
        let shift = standoff.map(|s| s.shift(t));
        section_point(&pair, section, sigma, alpha, uv, shift)
            .map(|p| {
                if zero_speed || enclosed {
                    settled(&pair, section, sigma, p, shift)
                } else {
                    p
                }
            })
            .filter(|&(x, _, _)| (x - alpha0) * (alpha1 - alpha0) > 0.0)
    };
    // only the spans off the rib are halved, not every span, at a knee
    let knee = slant.is_some_and(|s| s.adaptive);
    // a zero-speed rib's end conditions at the tangent end, and its spans halved where off
    let start = if zero_speed {
        let (d3, df, de) =
            zero_speed_ends(&pair, section, sigma1 - sigma0, f0, end0).ok_or(Miss::Declined)?;
        Some((Lead::Zero(d3), Lead::Zero(df), Lead::Zero(de)))
    } else if tangent.is_some() {
        // a touch's M, where the surfaces cross at the fin's slant: the rib leaves it along
        // their tangent planes' crossing (the section moving at its rate, the along parameter
        // not at all: the cut leaves the rail line square) and turns there as the crossing
        // does, the fit's first and second derivatives, so that its corner at M is the
        // crossing's, not the fit's (the plan's step reads that corner's radius,
        // [`crate::plan::Reach`])
        let ((a3, b3), (af, bf), (ae, be)) =
            crossing_jet(&pair, section, sigma1 - sigma0, f0, end0).ok_or(Miss::Declined)?;
        Some((
            Lead::Turning(a3, b3),
            Lead::Turning(af, bf),
            Lead::Turning(ae, be),
        ))
    } else {
        None
    };
    let adaptive = knee || zero_speed;
    // the stations' t, from the tangent end outward: from 8 even spans, halved
    let mut ts: Vec<f64> = (0..=8u32).map(|j| f64::from(j) / 8.0).collect();
    // a zero-speed rib's stations, kept from one count to the next with the exact midpoints
    // of the spans off the rib put between them (the pin's: the stations follow the rib's own
    // smoothness in `t`, and none is solved again from a guess carried past its neighbours)
    let mut kept: Option<Vec<(f64, f64, Point2, Point3)>> = None;
    while ts.len() - 1 <= MAX_SPANS {
        let spans = ts.len() - 1;
        budget.charge(spans as u64)?;
        stop.check()?;
        // the stations: (t, alpha, b's uv, point)
        let mut at: Vec<(f64, f64, Point2, Point3)> = kept
            .take()
            .unwrap_or_else(|| vec![(0.0, alpha0, end0, p_tan)]);
        let mut unsolved = None;
        for (j, &t) in ts.iter().enumerate().skip(at.len()) {
            // guess: the chord to the other end first, then the last two carried on
            let (alpha, uv) = if j == spans {
                (alpha1, end1)
            } else if let [.., (t2, a2, e2, _), (t1, a1, e1, _)] = at.as_slice() {
                // (`r` is 1 on even spans)
                let r = (t - t1) / (t1 - t2);
                let on = |x1: f64, x2: f64| (1.0 + r) * x1 - r * x2;
                (on(*a1, *a2), Point2::new(on(e1.x, e2.x), on(e1.y, e2.y)))
            } else {
                (
                    alpha0 + (alpha1 - alpha0) * t,
                    Point2::new(
                        end0.x + (end1.x - end0.x) * t,
                        end0.y + (end1.y - end0.y) * t,
                    ),
                )
            };
            let Some((x, e, q)) = solve(t, alpha, uv) else {
                unsolved = Some(j - 1);
                break;
            };
            at.push((t, x, e, q));
        }
        if let Some(j) = unsolved {
            if !halve(&mut ts, knee.then_some(&[j][..])) {
                break;
            }
            continue;
        }
        let last = at.last_mut().ok_or(Miss::Declined)?;
        if (last.3 - p_other).length() > reach {
            return Err(Miss::Declined);
        }
        last.3 = p_other;
        let xyz: Vec<[f64; 3]> = at.iter().map(|s| [s.3.x, s.3.y, s.3.z]).collect();
        let fil: Vec<[f64; 2]> = at
            .iter()
            .map(|s| {
                let q = on_round(sigma_at(s.0), s.1);
                [q.x, q.y]
            })
            .collect();
        let end: Vec<[f64; 2]> = at.iter().map(|s| [s.2.x, s.2.y]).collect();
        let Some((d3, df, de)) = at.last().and_then(|&(t, x, e, _)| {
            let on = on_round(sigma_at(t), x);
            // (ds/dt at t = 1: 2 where s = t^2, 2 - lin where s = t (lin + (1 - lin) t))
            let rate = (sigma1 - sigma0) * if odd { 2.0 - lin } else { 1.0 };
            other_end_rate(&pair, section, rate, on, e)
        }) else {
            return Err(Miss::Declined);
        };
        let (Some(c3), Some(cf), Some(ce)) = (
            cubic_to(&xyz, &ts, start.map(|z| z.0), d3),
            cubic_to(&fil, &ts, start.map(|z| z.1), df),
            cubic_to(&end, &ts, start.map(|z| z.2), de),
        ) else {
            return Err(Miss::Declined);
        };
        // each span's middle on each curve against the exact point there: the spans off the
        // rib (all of them at a knee, else the first)
        let mut gap: f64 = 0.0;
        let mut off: Vec<usize> = Vec::new();
        // the exact midpoints of the spans off the rib (a zero-speed rib's, kept)
        let mut mids: Vec<(usize, (f64, f64, Point2, Point3))> = Vec::new();
        let midpoint = |i: usize| {
            let [(t0, a0, e0, _), (t1, a1, e1, _)] = at.get(i..i + 2)? else {
                return None;
            };
            let t = 0.5 * (t0 + t1);
            solve(t, 0.5 * (a0 + a1), e0.midpoint(*e1)).map(|(x, e, q)| (t, x, e, q))
        };
        for (i, w) in at.windows(2).enumerate() {
            if !(adaptive || off.is_empty()) {
                break;
            }
            let [(t0, _, _, _), (t1, _, _, _)] = w else {
                return Err(Miss::Declined);
            };
            let t = 0.5 * (t0 + t1);
            let Some(mid) = midpoint(i) else {
                off.push(i);
                continue;
            };
            let exact = mid.3;
            let (Ok(q3), Ok(qf), Ok(qe)) = (
                c3.point(t, Approach::Above),
                cf.point(t, Approach::Above),
                ce.point(t, Approach::Above),
            ) else {
                return Err(Miss::Declined);
            };
            let (Some(on_a), Some(on_b)) = (
                pair.eval(0, Point2::new(qf[0], qf[1])),
                pair.eval(1, Point2::new(qe[0], qe[1])),
            ) else {
                return Err(Miss::Declined);
            };
            let q3 = Point3::new(q3[0], q3[1], q3[2]);
            // the rib's foot on the end surface: its point, or that point moved by the standoff
            let foot = standoff.map_or(exact, |s| exact + s.shift(t));
            let d = (q3 - exact)
                .length()
                .max((on_a.p - exact).length())
                .max((on_b.p - foot).length());
            if d.is_nan() || d > tol {
                off.push(i);
                if zero_speed {
                    mids.push((i, mid));
                }
                continue;
            }
            gap = gap.max(d);
        }
        // and the pcurves against the curve in space all along
        for (i, w) in ts.windows(2).enumerate() {
            if !(adaptive || off.is_empty()) {
                break;
            }
            if off.contains(&i) {
                continue;
            }
            let [t0, t1] = w else {
                return Err(Miss::Declined);
            };
            let d = pair
                .apart(&c3, [&cf, &ce], (*t0, *t1), standoff.as_ref())
                .ok_or(Miss::Declined)?;
            if d.is_nan() || d > tol {
                off.push(i);
                continue;
            }
            gap = gap.max(d);
        }
        if !off.is_empty() && zero_speed {
            off.sort_unstable();
            // each span off the rib halved at its exact midpoint; one with none ends the rib
            // (the pin's `RibStationNotSolved`)
            if ts.len() - 1 + off.len() > MAX_SPANS {
                break;
            }
            let mut put = Vec::with_capacity(off.len());
            for &i in &off {
                put.push(match mids.iter().find(|m| m.0 == i) {
                    Some(&(_, m)) => m,
                    None => midpoint(i).ok_or(Miss::Declined)?,
                });
            }
            for (&i, &mid) in off.iter().zip(&put).rev() {
                let (Some(&(t0, ..)), Some(&(t1, ..))) = (at.get(i), at.get(i + 1)) else {
                    return Err(Miss::Declined);
                };
                if !(t0 < mid.0 && mid.0 < t1) {
                    return Err(Miss::Declined);
                }
                at.insert(i + 1, mid);
                ts.insert(i + 1, mid.0);
            }
            kept = Some(at);
            continue;
        }
        if !off.is_empty() {
            off.sort_unstable();
            if !halve(&mut ts, adaptive.then_some(&off[..])) {
                break;
            }
            continue;
        }
        let (c3, cf, ce) = if reverse {
            (c3.reversed(), cf.reversed(), ce.reversed())
        } else {
            (c3, cf, ce)
        };
        // with a standoff the pcurve on the end surface stands up to `|lambda0|` off the
        // curve, beyond its fit to the moved rib's foot
        let lambda0 = standoff.map(|s| s.lambda0);
        return Ok(Marched {
            over: c3.domain(),
            curve: Curve::Nurbs(Arc::new(c3)),
            on: [Curve2::Nurbs(Arc::new(cf)), Curve2::Nurbs(Arc::new(ce))],
            gap: gap + lambda0.map_or(0.0, f64::abs),
            tangent_end: true,
            owed: None,
            standoff: lambda0,
            corner: None,
        });
    }
    Err(Miss::Declined)
}

/// Halves the spans between the stations `ts`: those `only` names (in order), else every
/// one. `false` where a span is too short to halve or the count would pass [`MAX_SPANS`].
fn halve(ts: &mut Vec<f64>, only: Option<&[usize]>) -> bool {
    let all: Vec<usize> = (0..ts.len().saturating_sub(1)).collect();
    let spans = only.unwrap_or(&all);
    if ts.len() - 1 + spans.len() > MAX_SPANS {
        return false;
    }
    let mut mid = Vec::with_capacity(spans.len());
    for &i in spans {
        let (Some(&t0), Some(&t1)) = (ts.get(i), ts.get(i + 1)) else {
            return false;
        };
        let t = 0.5 * (t0 + t1);
        if !(t0 < t && t < t1) {
            return false;
        }
        mid.push((i + 1, t));
    }
    for &(at, t) in mid.iter().rev() {
        ts.insert(at, t);
    }
    true
}

/// How a section leaves its tangent end across the end surface at a small angle
/// ([`transverse_start`]).
#[derive(Debug, Clone, Copy)]
struct Slant {
    /// The linear term of a chamfer's section map `s = t (lin + (1 - lin) t)` (`0` for a
    /// round, whose section is taken at `s = t`).
    sigma_lin: f64,
    /// Whether the rib bends near the end: only the spans off it are halved.
    adaptive: bool,
}

/// Whether the section of contact order `order` (1 or 2) of the blend `pair.s[0]` leaves its
/// tangent end (`f`, `e` on the two surfaces) across the end surface at a small angle instead
/// of touching it, and how its rib is taken there (the pin's `transverse_start`, #24070).
///
/// With the blend's section parameter `sigma` (its `section`-th) and the other `alpha`, the
/// blend's height over the end surface's tangent plane near the end is
/// `h ≈ c * s^k + h_a * da + h_aa * da^2 / 2` (`s` the section's share `[0, 1]` of
/// `d_sigma`, `da` the share of `d_alpha`), where `h_a` (the blend's `alpha` rate across the
/// end surface) is not zero:
/// - a chamfer (`k = 1`), where `h_a` and `h_aa` do not bend with `c`: the section taken at
///   `s = t (lin + (1 - lin) t)` with `lin = 2 |h_a| / (sqrt(h_a^2 - 2 h_aa c) + |h_a|)` turns
///   the discriminant of `da(s)` into the square `(1 + q t)^2`, so the rib has no knee in `t`
///   (`lin` is `1` for a flat end surface, and goes to `0`, `s = t^2`, as `h_a` does); the
///   spans off the rib are halved where `h_aa` bends it;
/// - a round (`k = 2`), where `h_a` and `h_aa` both bend against `c`: `da(s)` turns at
///   `s0 = |h_a| / sqrt(-2 h_aa c)`, close to the end for a shallow crossing, a knee whose
///   spans off the rib are halved.
///
/// `None` for any other order, where the blend touches the end surface (`h_a` within
/// `EFF_ZERO_SQRT` of its rate), either surface is singular there, or the signs do not
/// hold: the pin's tests and constants.
#[allow(clippy::too_many_arguments)]
fn transverse_start(
    pair: &Pair<'_>,
    section: usize,
    order: u32,
    f: Point2,
    e: Point2,
    d_sigma: f64,
    d_alpha: f64,
) -> Option<Slant> {
    if order != 1 && order != 2 {
        return None;
    }
    let [a, b] = pair.s;
    let ja = a.jet::<2>(f, [Approach::Above; 2]);
    let jb = b.jet::<2>(e, [Approach::Above; 2]);
    let (fu, fv, fuu, fvv) = (ja.get(1, 0)?, ja.get(0, 1)?, ja.get(2, 0)?, ja.get(0, 2)?);
    let (eu, ev, euu, euv, evv) = (
        jb.get(1, 0)?,
        jb.get(0, 1)?,
        jb.get(2, 0)?,
        jb.get(1, 1)?,
        jb.get(0, 2)?,
    );
    let (f_sigma, f_alpha, f_ss, f_aa) = if section == 0 {
        (fu, fv, fuu, fvv)
    } else {
        (fv, fu, fvv, fuu)
    };
    let normal = eu.cross(ev);
    let n_len = normal.length();
    if !(n_len.is_finite() && n_len > EFF_ZERO * eu.length() * ev.length()) {
        return None;
    }
    let n = normal * (1.0 / n_len);
    let f_a_len = f_alpha.length();
    if !(f_a_len.is_finite() && f_a_len > EFF_ZERO) {
        return None;
    }
    let h_a = f_alpha.dot(n);
    if !(h_a.is_finite() && h_a.abs() > EFF_ZERO_SQRT * f_a_len) {
        return None;
    }
    // the second rate along the rail against the end surface's: the end surface taken along
    // the tangential part of the blend's alpha rate
    let (g00, g01, g11) = (eu.dot(eu), eu.dot(ev), ev.dot(ev));
    let det = g00 * g11 - g01 * g01;
    if !(det.is_finite() && det > EFF_ZERO * g00 * g11) {
        return None;
    }
    let tan = f_alpha - n * h_a;
    let (ru, rv) = (eu.dot(tan), ev.dot(tan));
    let (ua, va) = ((g11 * ru - g01 * rv) / det, (g00 * rv - g01 * ru) / det);
    let e_aa = euu * (ua * ua) + euv * (2.0 * ua * va) + evv * (va * va);
    let h_aa = (f_aa - e_aa).dot(n);
    if !h_aa.is_finite() {
        return None;
    }
    let linear = h_a * d_alpha;
    let curved = (0.5 * h_aa * d_alpha * d_alpha).abs() > EFF_ZERO_SQRT * f_a_len * d_alpha.abs();
    if order == 1 {
        let c1 = f_sigma.dot(n) * d_sigma;
        if !(c1.is_finite() && linear * c1 < 0.0 && h_aa * c1 <= 0.0) {
            return None;
        }
        let a = h_a.abs();
        let prod = -2.0 * h_aa * c1;
        let b = if prod > 0.0 { prod.sqrt() } else { 0.0 };
        let denom = (a * a + b * b).sqrt() + a;
        let sigma_lin = if denom.is_finite() && denom > 0.0 {
            (2.0 * a / denom).clamp(0.0, 1.0)
        } else {
            0.0
        };
        Some(Slant {
            sigma_lin,
            adaptive: curved,
        })
    } else {
        let c2 = 0.5 * f_ss.dot(n) * d_sigma * d_sigma;
        (c2.is_finite() && curved && linear * c2 < 0.0 && h_aa * c2 < 0.0).then_some(Slant {
            sigma_lin: 0.0,
            adaptive: true,
        })
    }
}

/// The round's point at section parameter `sigma` on the end surface (the pair's second),
/// by Newton on (`alpha`, the round's other parameter; the end surface's uv) from the
/// guesses, at most [`SECTION_STEPS`] steps (the pin's `tangent_end_rib_point`). Returns
/// `(alpha, end uv, point)`, or `None` where it does not converge or the system is
/// singular. With `shift` (a standoff's `lambda(t) n` at this section, [`Standoff`]) the point
/// is the round's point `X` with `X + shift` on the end surface.
fn section_point(
    pair: &Pair<'_>,
    section: usize,
    sigma: f64,
    alpha: f64,
    uv: Point2,
    shift: Option<Vec3>,
) -> Option<(f64, Point2, Point3)> {
    let (mut alpha, mut uv) = (alpha, uv);
    for step in 0..SECTION_STEPS {
        let on = if section == 0 {
            Point2::new(sigma, alpha)
        } else {
            Point2::new(alpha, sigma)
        };
        let f = pair.eval(0, on)?;
        let e = pair.eval(1, uv)?;
        let r = shift.map_or(f.p, |m| f.p + m) - e.p;
        let d_alpha = if section == 0 { f.sv } else { f.su };
        let scale = f.p.x.abs().max(f.p.y.abs()).max(f.p.z.abs()).max(1.0);
        if r.length() <= 4e-12 * scale && step > 0 {
            // the rib's point: on both surfaces, or with a standoff the round's
            return Some((alpha, uv, if shift.is_some() { f.p } else { e.p }));
        }
        let (eu, ev) = (e.su * -1.0, e.sv * -1.0);
        let n = eu.cross(ev);
        let det = d_alpha.dot(n);
        if det.is_nan() || det.abs() <= 1e-12 * d_alpha.length() * eu.length() * ev.length() {
            return None;
        }
        let m = r * -1.0;
        alpha += m.dot(n) / det;
        uv = Point2::new(
            uv.x + d_alpha.dot(m.cross(ev)) / det,
            uv.y + d_alpha.dot(eu.cross(m)) / det,
        );
    }
    None
}

/// Whether the pin settles a rib's points on `s` ([`settled`]): the faces its certificate
/// encloses (`tangent_end_rib::certificate::Face::of`, #17744): not a cone, a cylinder (no
/// net it evaluates past its knots as the kernel does) or a blend evaluated by its
/// definition (here a procedural face).
fn encloses(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Torus(_) | Surface::Nurbs(_)
    )
}

/// A rib point of [`section_point`] with its Newton steps continued until they settle
/// ([`scx_algo::krawczyk::newton`]: the step no longer shrinks), or the point as it is where
/// they fail or do not move it (the pin's `settled_point`, #17744, row `PF1567`). The residual
/// stop leaves `alpha` off by the residual over the system's least singular value, which
/// vanishes toward a tangent end: on the peg's G3 front round a station at `t = 1/16` stood
/// 3e-5 off along the rail (its standoff from the front face 5e-11 for the `s^5` law's 3e-12),
/// and no station count fitted the rib past it. Settled, as the pin's, where both faces are
/// ones it encloses ([`encloses`]), and on a zero-speed rib ([`from_tangent_end`]), whose
/// system vanishes at its end, on any faces: on a cylinder's net too, where the pin does not
/// settle (settling every rib, a cusp's roll-over on a cylinder's net (`rails_cross`) moved a
/// point onto a rail's knot line).
fn settled(
    pair: &Pair<'_>,
    section: usize,
    sigma: f64,
    (alpha, uv, x): (f64, Point2, Point3),
    shift: Option<Vec3>,
) -> (f64, Point2, Point3) {
    let at = |y: [f64; 3]| -> Result<scx_algo::krawczyk::Linearised<3>, core::convert::Infallible> {
        let [a, u, v] = y;
        let on = if section == 0 {
            Point2::new(sigma, a)
        } else {
            Point2::new(a, sigma)
        };
        let (Some(f), Some(e)) = (pair.eval(0, on), pair.eval(1, Point2::new(u, v))) else {
            return Ok(None);
        };
        let f_a = if section == 0 { f.sv } else { f.su };
        let r = shift.map_or(f.p, |m| f.p + m) - e.p;
        let col = |c: Vec3| [c.x, c.y, c.z];
        Ok(Some((
            [r.x, r.y, r.z],
            [col(f_a), col(e.su * -1.0), col(e.sv * -1.0)],
        )))
    };
    let start = [alpha, uv.x, uv.y];
    match scx_algo::krawczyk::newton(start, at) {
        Ok(Some([a, u, v])) if [a, u, v] != start => {
            let e = Point2::new(u, v);
            // (with a standoff the rib's point is the round's, `shift` back)
            pair.eval(1, e)
                .map_or((alpha, uv, x), |q| (a, e, shift.map_or(q.p, |m| q.p - m)))
        }
        _ => (alpha, uv, x),
    }
}

/// A zero-speed rib's second derivatives in `t` at the tangent end ([`from_tangent_end`], an
/// odd contact order past 1), at `on` of the round and `uv` of the end surface: in space,
/// `X'' = 2 d_sigma dX/dsigma` along the round's section (`s = t^2`, and `alpha` moves only at
/// `t^k`); on the round, `2 d_sigma` along its section parameter; on the end surface, the uv
/// rates `E_u u'' + E_v v'' = X''` by the normal equations of its tangent plane (the pin's
/// `tangent_end_rib_with`, the fork's tangency-labs/smlib@cd47efd). `None` where the end
/// surface is singular there (the pin's `TangentEndSingular`: its `det <= EFF_ZERO a c`) or
/// `X''` leaves its tangent plane by more than `EFF_ZERO_SQRT` of its length (the round does
/// not touch it there): the pin's tests, its constants.
fn zero_speed_ends(
    pair: &Pair<'_>,
    section: usize,
    d_sigma: f64,
    on: Point2,
    uv: Point2,
) -> Option<([f64; 3], [f64; 2], [f64; 2])> {
    let f = pair.eval(0, on)?;
    let e = pair.eval(1, uv)?;
    let two = 2.0 * d_sigma;
    let x2 = if section == 0 { f.su } else { f.sv } * two;
    let on_round = if section == 0 { [two, 0.0] } else { [0.0, two] };
    let (a, b, c) = (e.su.dot(e.su), e.su.dot(e.sv), e.sv.dot(e.sv));
    let det = a * c - b * b;
    if det.is_nan() || det <= EFF_ZERO * a * c {
        return None;
    }
    let (ru, rv) = (e.su.dot(x2), e.sv.dot(x2));
    let (du, dv) = ((c * ru - b * rv) / det, (a * rv - b * ru) / det);
    let off = x2 - e.su * du - e.sv * dv;
    if off.length().is_nan() || off.length() > EFF_ZERO_SQRT * x2.length().max(1.0) {
        return None;
    }
    Some(([x2.x, x2.y, x2.z], on_round, [du, dv]))
}

/// The order of contact `k` of a round's section with its faces, which sets how its rib
/// leaves a tangent end ([`from_tangent_end`]): 1 for a chamfer's straight section, 2 for a
/// circle or a conic (the pin's `section_contact_order`), and for a Gⁿ section `n + 1`, or
/// `n + 2` between two planes, where the section's `t^(n+1)` term along each face's normal
/// vanishes (the pin's `gn_section_contact_order`, decided there from the station's jets; its
/// coefficient is zero exactly when both faces are planes). scx's own Gⁿ section may meet a
/// curved face at a higher order than `n + 1` (row `BL56`, its top jet along the normal); an
/// even order read as the odd one below it still gives a rib analytic in `t` (`s = t^2`), only
/// with more stations. `None` for a section of no known order.
pub(crate) fn contact_order(blend: &scx_surface::blend::Blend) -> Option<u32> {
    use scx_surface::blend::{Section, SmoothOrder};
    Some(match blend.section() {
        Section::Chord => 1,
        Section::Circle | Section::Conic(_) => 2,
        Section::Smooth { order, .. } => {
            let n = match order {
                SmoothOrder::G2 => 2,
                SmoothOrder::G3 => 3,
                SmoothOrder::G4 => 4,
            };
            let planes = blend
                .supports()
                .iter()
                .all(|s| matches!(s.surface(), Surface::Plane(_)));
            if planes { n + 2 } else { n + 1 }
        }
        _ => return None,
    })
}

/// The derivatives in the rib's parameter at the end away from its tangent end
/// ([`from_tangent_end`]), at `on` of the round and `uv` of the end surface: in space, on the
/// round and on the end surface. The surfaces cross there, so their tangent planes give the
/// exact direction: the section parameter moves at `rate`, and the along parameter and the end
/// surface's follow by [`section_point`]'s system. A rib fitted through its points alone leaves
/// that end off by the fit's error over a span, and a chain that runs on along the rib from
/// another edge (the cusp Roll-over's) turns there. `None` where the system is singular.
fn other_end_rate(
    pair: &Pair<'_>,
    section: usize,
    rate: f64,
    on: Point2,
    uv: Point2,
) -> Option<([f64; 3], [f64; 2], [f64; 2])> {
    let f = pair.eval(0, on)?;
    let e = pair.eval(1, uv)?;
    let (across, along) = if section == 0 {
        (f.su, f.sv)
    } else {
        (f.sv, f.su)
    };
    let moved = across * rate;
    // moved + along da = su du + sv dv
    let n = e.su.cross(e.sv);
    let det = along.dot(n);
    if det.is_nan() || det.abs() <= 1e-12 * along.length() * e.su.length() * e.sv.length() {
        return None;
    }
    let da = -moved.dot(n) / det;
    let d = moved + along * da;
    let nn = n.dot(n);
    let (du, dv) = (d.cross(e.sv).dot(n) / nn, e.su.cross(d).dot(n) / nn);
    let on_round = if section == 0 { [rate, da] } else { [da, rate] };
    Some(([d.x, d.y, d.z], on_round, [du, dv]))
}

/// The first and second derivatives, in `t`, of the two surfaces' crossing through the round's
/// `on` and the end surface's `uv` (one point), the round's section parameter moving at `rate`
/// and its along parameter as the crossing makes it: of the point, on the round and on the
/// end surface. From `f(s, a) = e(u, v)` differentiated twice, `s'' = 0`: the along
/// parameter's `a''` from the part along the end surface's normal, then the end surface's
/// `(u'', v'')` from the rest. `None` where the round's along direction lies in the end
/// surface's tangent plane (the crossing is not a curve there) or a jet does not evaluate.
fn crossing_jet(
    pair: &Pair<'_>,
    section: usize,
    rate: f64,
    on: Point2,
    uv: Point2,
) -> Option<Jets> {
    let (d3, df, de) = other_end_rate(pair, section, rate, on, uv)?;
    let jet = |k: usize, at: Point2| pair.s.get(k).map(|s| s.jet::<2>(at, [Approach::Above; 2]));
    let (f, e) = (jet(0, on)?, jet(1, uv)?);
    // the round's partials along and twice across (the section), across and along, twice along
    let (fa, fss, fsa, faa) = if section == 0 {
        (f.get(0, 1)?, f.get(2, 0)?, f.get(1, 1)?, f.get(0, 2)?)
    } else {
        (f.get(1, 0)?, f.get(0, 2)?, f.get(1, 1)?, f.get(2, 0)?)
    };
    let (eu, ev) = (e.get(1, 0)?, e.get(0, 1)?);
    let (euu, euv, evv) = (e.get(2, 0)?, e.get(1, 1)?, e.get(0, 2)?);
    let a1 = if section == 0 { df[1] } else { df[0] };
    let (u1, v1) = (de[0], de[1]);
    let k = fss * (rate * rate) + fsa * (2.0 * rate * a1) + faa * (a1 * a1)
        - (euu * (u1 * u1) + euv * (2.0 * u1 * v1) + evv * (v1 * v1));
    let n = eu.cross(ev);
    let det = fa.dot(n);
    if det.is_nan() || det.abs() <= 1e-12 * fa.length() * eu.length() * ev.length() {
        return None;
    }
    let a2 = -k.dot(n) / det;
    let rest = k + fa * a2;
    let nn = n.dot(n);
    let (u2, v2) = (rest.cross(ev).dot(n) / nn, eu.cross(rest).dot(n) / nn);
    let p2 = fss * (rate * rate) + fsa * (2.0 * rate * a1) + faa * (a1 * a1) + fa * a2;
    let on2 = if section == 0 { [0.0, a2] } else { [a2, 0.0] };
    let all = [p2.x, p2.y, p2.z];
    all.iter()
        .chain(&on2)
        .chain(&[u2, v2])
        .all(|x| x.is_finite())
        .then_some(((d3, all), (df, on2), (de, [u2, v2])))
}

/// A crossing's first and second derivatives: of the point, on the round, on the end surface
/// ([`crossing_jet`]).
type Jets = (
    ([f64; 3], [f64; 3]),
    ([f64; 2], [f64; 2]),
    ([f64; 2], [f64; 2]),
);

/// How a rib leaves its tangent end ([`cubic_to`]).
#[derive(Debug, Clone, Copy)]
enum Lead<const N: usize> {
    /// At zero speed, with this second derivative (the first two control points are then
    /// one: [`zero_speed_ends`]).
    Zero([f64; N]),
    /// With these first and second derivatives.
    Turning([f64; N], [f64; N]),
}

/// The cubic through `data` at the parameters `t` with the derivative `d` at the last, and
/// leaving the first as `lead` says where it says.
fn cubic_to<const N: usize>(
    data: &[[f64; N]],
    t: &[f64],
    lead: Option<Lead<N>>,
    d: [f64; N],
) -> Option<NurbsCurve<N>> {
    use scx_nurbs::fit::{End, interpolate};
    let first = match lead {
        None => End::Point,
        Some(Lead::Zero(d2)) => End::Curvature { d1: [0.0; N], d2 },
        Some(Lead::Turning(d1, d2)) => End::Curvature { d1, d2 },
    };
    interpolate(data, t, 3, &first, &End::Tangent { d1: d })
        .ok()?
        .into_curve()
        .ok()
}

/// The cubic through `data` at the parameters `t`.
pub(crate) fn cubic<const N: usize>(data: &[[f64; N]], t: &[f64]) -> Option<NurbsCurve<N>> {
    let end = scx_nurbs::fit::End::Point;
    scx_nurbs::fit::interpolate(data, t, 3, &end, &end)
        .ok()?
        .into_curve()
        .ok()
}

/// The tangent end `st`, given as `p`: its feet on the two surfaces must be within the
/// tolerance of each other and its place within `reach` of `p`, else declined.
fn touching(pair: &Pair<'_>, st: State, p: Point3, reach: f64) -> Result<State, Miss> {
    let [a, b] = st.at;
    let ok = (a.p - b.p).length() <= pair.tol
        && (st.p - p).length() <= reach
        && pair.inside(0, st.uv[0])
        && pair.inside(1, st.uv[1]);
    if ok { Ok(st) } else { Err(Miss::Declined) }
}

/// The closing chord from `cur` to the tangent end `last`: the end's feet are taken again
/// from `cur`'s parameters (so a periodic parameter does not wrap between them), and the
/// chord must leave `cur` within [`CLOSE_TURN`] of the march's tangent `t`. It is cut into
/// `pieces` equal pieces, checked once ([`close_in`]). A piece is a step of the march (each
/// adds one state to the rib), so the pieces are bounded by the march's steps left, not by a
/// count of their own.
/// Returns the states after `cur` to the end, each with its largest distance.
fn close(
    pair: &Pair<'_>,
    cur: &State,
    last: &State,
    t: Vec3,
    pieces: Pieces,
) -> Option<Vec<(State, f64)>> {
    let c = last.p - cur.p;
    let d = c.length();
    if d.is_nan() || d <= 0.0 || c.dot(t) <= d * fmath::cos(CLOSE_TURN) {
        return None;
    }
    let (ua, a) = pair.foot(0, cur.uv[0], last.p)?;
    let (ub, b) = pair.foot(1, cur.uv[1], last.p)?;
    let end = State {
        uv: [ua, ub],
        p: last.p,
        at: [a, b],
    };
    let n = match pieces {
        Pieces::One | Pieces::Arc => 1,
        Pieces::Bound { left } => close_pieces(pair, cur, &end, left)?,
    };
    // The close leaves `cur` along the march's tangent (row PF4046): a straight chord turns
    // from the last step by as much as it stands off `t`, up to [`CLOSE_TURN`], a corner of
    // the polyline past Full's one degree (a kinked wall's run-on cut, 2.1 degrees at eps
    // 4e-4). Where that corner is past a step's [`TURN`], the arc that leaves along `t` is
    // taken instead: it turns by twice the corner over its length, cut into pieces each
    // turning less than [`TURN`]. A smaller corner, or an arc that strays off a surface,
    // keeps the chord. A one-piece close the chord does not hold is declined as before, so
    // the march steps on and closes from nearer; the arc stands in for a failed chord in the
    // march's last close ([`Pieces::Bound`]) and where the march would otherwise refuse
    // ([`Pieces::Arc`]).
    let straight = match pieces {
        Pieces::Arc => None,
        _ => close_in(pair, cur, &end, n, None),
    };
    let corner = turn_of(cur, last, t);
    if corner > TURN && (straight.is_some() || !matches!(pieces, Pieces::One)) {
        // `2 corner / TURN` is finite and above one here; the cast saturates
        let bent = (2.0 * corner / TURN).ceil() as usize;
        let room = match pieces {
            Pieces::One | Pieces::Arc => true,
            Pieces::Bound { left } => u64::try_from(bent.max(n)).is_ok_and(|k| k <= left),
        };
        if room && let Some(run) = close_in(pair, cur, &end, bent.max(n), Some(t)) {
            return Some(run);
        }
    }
    straight
}

/// The angle between the march's tangent `t` at `cur` and the chord from `cur` to `last`.
fn turn_of(cur: &State, last: &State, t: Vec3) -> f64 {
    let c = last.p - cur.p;
    fmath::acos((c.dot(t) / c.length()).clamp(-1.0, 1.0))
}

/// How many pieces [`close`] cuts its chord into.
#[derive(Debug, Clone, Copy)]
enum Pieces {
    /// One: the march closes while it still steps.
    One,
    /// As many as [`close_pieces`]'s sag bound asks, at most `left`: the march's steps left
    /// ([`STEPS`] less the rib's states).
    Bound { left: u64 },
    /// The arc alone, never the chord: a close the march passed over, taken where it would
    /// otherwise refuse ([`march`]).
    Arc,
}

/// The pieces a closing chord from `cur` to `end` needs, from its sag bound: a pcurve's
/// straight run over `d = end - cur` in parameters maps off its chord by the surface's
/// second derivative along it, `|S''[d, d]| / 8` (Taylor's), at `cur`; doubled for what
/// changes over the run, times [`ROOM`], and a piece's sag is the run's over the square of
/// the pieces. `None` where the bound asks more than the march's `left` steps (row `PF3781`:
/// each piece is a state of the rib, as a step is, so [`STEPS`] bounds them; there was a cap
/// of 16 of their own, which refused F21's close of 58) or a surface has no second
/// derivatives there.
fn close_pieces(pair: &Pair<'_>, cur: &State, end: &State, left: u64) -> Option<usize> {
    let mut sag: f64 = 0.0;
    for ((s, a), b) in pair.s.iter().zip(cur.uv).zip(end.uv) {
        let j = s.jet::<2>(a, [Approach::Above; 2]);
        let (du, dv) = (b.x - a.x, b.y - a.y);
        let second =
            j.get(2, 0)? * (du * du) + j.get(1, 1)? * (2.0 * du * dv) + j.get(0, 2)? * (dv * dv);
        sag = sag.max(2.0 * ROOM * second.length() / 8.0);
    }
    let n = (sag / pair.tol).sqrt().ceil().max(1.0);
    // `n` is at least one and finite here; the cast saturates past `u64::MAX`
    let n = n as u64;
    (n <= left).then(|| usize::try_from(n).ok()).flatten()
}

/// [`close`]'s chord from `cur` to `end` in `n` equal pieces: the states between are the
/// chord's points' nearest points on both surfaces, put between them (the two within the
/// tolerance of each other: near a tangent end the surfaces lie together, and the chord's
/// sag off them is what the pieces cut down), and each
/// piece's pcurves' straight runs map within the tolerance of its own chord at [`PARTS`]
/// parts, with [`ROOM`].
///
/// With `along`, the pieces run on the quadratic arc from `cur` along that unit tangent to
/// `end` (its middle pole half the chord's length out along it) rather than on the chord.
fn close_in(
    pair: &Pair<'_>,
    cur: &State,
    end: &State,
    n: usize,
    along: Option<Vec3>,
) -> Option<Vec<(State, f64)>> {
    let c = end.p - cur.p;
    let pole = along.map(|t| cur.p + t * (0.5 * c.length()));
    let at = |f: f64| match pole {
        Some(m) => cur.p.lerp(m, f).lerp(m.lerp(end.p, f), f),
        None => cur.p + c * f,
    };
    let mut out: Vec<(State, f64)> = Vec::with_capacity(n);
    let mut prev = *cur;
    for i in 1..=n {
        let (next, mut gap) = if i == n {
            (*end, 0.0)
        } else {
            let x = at(i as f64 / n as f64);
            let (ua, a) = pair.nearest(0, prev.uv[0], x)?;
            let (ub, b) = pair.nearest(1, prev.uv[1], x)?;
            let apart = (a.p - b.p).length();
            if apart.is_nan() || apart > pair.tol {
                return None;
            }
            let st = State {
                uv: [ua, ub],
                p: a.p + (b.p - a.p) * 0.5,
                at: [a, b],
            };
            (st, 0.5 * apart)
        };
        let piece = next.p - prev.p;
        for j in 0..=PARTS {
            let f = f64::from(j) / f64::from(PARTS);
            let q = prev.p + piece * f;
            for k in 0..2 {
                let (u0, u1) = (prev.uv.get(k)?, next.uv.get(k)?);
                let uv = Point2::new(u0.x + (u1.x - u0.x) * f, u0.y + (u1.y - u0.y) * f);
                let off = (pair.eval(k, uv)?.p - q).length() * ROOM;
                if off.is_nan() || off > pair.tol {
                    return None;
                }
                gap = gap.max(off);
            }
        }
        out.push((next, gap));
        prev = next;
    }
    Some(out)
}

/// The march from `first` to `last`, leaving `first` on the side of `along` ([`heading`]).
/// With `tangent`, `last` is a tangent end: the march closes on it by a chord ([`close`])
/// where a step fails or comes within reach of it, rather than landing by the tangent there,
/// which does not exist.
#[allow(clippy::too_many_arguments)]
fn march(
    pair: &Pair<'_>,
    first: State,
    last: State,
    along: Vec3,
    tangent: bool,
    len: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, Miss> {
    let tol = pair.tol;
    // The angle bounds hold throughout the march.
    let turn_cos = fmath::cos(TURN);
    let close_cos = fmath::cos(CLOSE_TURN);
    let hmax = len / 8.0;
    let mut h = len / 32.0;
    let mut cur = first;
    let mut t = cur.tangent(along).ok_or(Miss::Declined)?;
    let mut rib = Rib {
        states: vec![cur],
        middles: Vec::new(),
        gap: 0.0,
        retried: false,
    };
    let mut run = 0.0;
    // the closes the march passed over, newest last: where it would refuse, it closes by the
    // arc from the nearest of them that holds ([`Pieces::Arc`], row PF4046)
    let mut passed: Vec<Passed> = Vec::new();
    // the last chord's direction, for [`CHORD_COS`]
    let mut was: Option<Vec3> = None;
    let bends = |was: Option<Vec3>, a: Point3, b: Point3| {
        was.is_some_and(|w| {
            let d = b - a;
            w.dot(d).partial_cmp(&(CHORD_COS * d.length())) != Some(std::cmp::Ordering::Greater)
        })
    };
    loop {
        budget.charge(1)?;
        stop.check()?;
        if rib.states.len() as u64 > STEPS || run > LONG * len {
            return arc_rescue(pair, rib, &passed, &last, budget);
        }
        let to_end = last.p - cur.p;
        let distance = to_end.length();
        let towards = to_end.dot(t);
        if tangent && distance <= 1.5 * h {
            if let Some(run) = close(pair, &cur, &last, t, Pieces::One) {
                rib.close_with(cur, run);
                break;
            }
            pass_over(&mut passed, &rib, cur, &last, t);
            // a tangent end is often where two branches of the cut cross: step short of
            // it so the march does not jump the crossing, and close from nearer
            if towards > 0.0 {
                h = h.min(0.5 * distance);
            }
        } else if distance <= 1.5 * h && towards > 0.0 {
            let tl = last.tangent(t).ok_or(Miss::Declined)?;
            let d = distance;
            let landed = (|| {
                let ra = cur.at[0].rates(t)?;
                let rb = cur.at[1].rates(t)?;
                let guess = [
                    Point2::new(cur.uv[0].x + ra.x * d, cur.uv[0].y + ra.y * d),
                    Point2::new(cur.uv[1].x + rb.x * d, cur.uv[1].y + rb.y * d),
                ];
                let st = pair.correct(guess, last.p, tl)?;
                ((st.p - last.p).length() <= tol).then_some(st)
            })();
            if t.dot(tl) > turn_cos
                && !bends(was, cur.p, last.p)
                && let Some(end) = landed
                && let Some(c) = pair.chord(&cur, &end, t)
            {
                rib.push(end, c.on, c.gap);
                break;
            }
        }
        let next = (|| {
            let ra = cur.at[0].rates(t)?;
            let rb = cur.at[1].rates(t)?;
            let guess = [
                Point2::new(cur.uv[0].x + ra.x * h, cur.uv[0].y + ra.y * h),
                Point2::new(cur.uv[1].x + rb.x * h, cur.uv[1].y + rb.y * h),
            ];
            let st = pair.correct(guess, cur.p + t * h, t)?;
            // The normals may come within the tangent angle before the
            // closing chord has turned toward the cut. Where that chord
            // still turns too far, keep stepping along the corrected cut.
            let tn = if tangent && towards > 0.0 && towards <= distance * close_cos {
                st.direction(t, EFF_ZERO_SQRT)?
            } else {
                st.tangent(t)?
            };
            let step = (st.p - cur.p).length();
            if !(t.dot(tn) > turn_cos && step <= 2.0 * h && step > 0.25 * h)
                || bends(was, cur.p, st.p)
            {
                return None;
            }
            let c = pair.chord(&cur, &st, t)?;
            if tangent && c.sag > TANGENT_SAG * tol {
                return None;
            }
            Some((st, tn, c, step))
        })();
        if let Some((st, tn, c, step)) = next {
            // perf: a step turning more than CHORD_COS allows is halved (PF2117), so a rib of
            // small radius takes more steps
            let d = st.p - cur.p;
            was = Some(d / step);
            run += step;
            rib.push(st, c.on, c.gap);
            cur = st;
            t = tn;
            h = (h * 1.5).min(hmax);
        } else {
            // Retry, declared (RD53, PF1493; scx's own, [`Owed::ScxRetry`] on the rib):
            // toward a tangent end the surfaces' normals close up and the step fails short of
            // it, so the march closes from here where one straight chord holds, else steps
            // shorter. Where it can step no shorter (Newton's correction has lost its footing)
            // it closes once more, the chord cut into the pieces its sag bound asks
            // ([`close_pieces`]), and refuses if that does not hold. That last close is taken
            // however far the tangent end is (row PF3781): the chord is proved piece by piece
            // on both surfaces ([`close_in`]), where surfaces that part slowly leave the march
            // short of it by more than its longest step (F21: 0.63 mm of a 4.4 mm seam).
            let near = tangent && distance <= hmax;
            if near && let Some(run) = close(pair, &cur, &last, t, Pieces::One) {
                rib.close_with(cur, run);
                rib.retried = true;
                break;
            }
            if near {
                pass_over(&mut passed, &rib, cur, &last, t);
            }
            h *= 0.5;
            if h.is_nan() || h <= tol {
                let left = STEPS.saturating_sub(rib.states.len() as u64);
                if tangent && let Some(run) = close(pair, &cur, &last, t, Pieces::Bound { left }) {
                    // each piece is charged as the step it stands for
                    budget.charge(run.len() as u64)?;
                    rib.close_with(cur, run);
                    rib.retried = true;
                    break;
                }
                return arc_rescue(pair, rib, &passed, &last, budget);
            }
        }
    }
    Ok(rib)
}

/// A one-piece close toward a tangent end the march passed over where its chord did not
/// hold: the rib's states and largest distance there, and the march's place and tangent.
#[derive(Debug, Clone, Copy)]
struct Passed {
    states: usize,
    gap: f64,
    cur: State,
    t: Vec3,
}

/// The most closes [`march`] keeps passed over: the newest, nearest the end.
const PASSED: usize = 4;

/// Keeps the close from `cur` the march passes over, if its chord turns off `t` past
/// [`TURN`] and within [`CLOSE_TURN`] (only such a close can be taken as an arc, [`close`]).
fn pass_over(passed: &mut Vec<Passed>, rib: &Rib, cur: State, last: &State, t: Vec3) {
    let turn = turn_of(&cur, last, t);
    if !(turn > TURN && turn < CLOSE_TURN) {
        return;
    }
    if passed.len() == PASSED {
        passed.remove(0);
    }
    passed.push(Passed {
        states: rib.states.len(),
        gap: rib.gap,
        cur,
        t,
    });
}

/// Where the march toward a tangent end would refuse, the rib cut back to the nearest close
/// it passed over whose arc holds ([`Pieces::Arc`]), closed by that arc, else refused.
/// Retry, declared (RD53's last close, [`Owed::ScxRetry`] on the rib, row PF4046): the arc
/// is the close the march declined while its chord did not hold, taken only where the march
/// finds no other; a march that closes is unchanged.
fn arc_rescue(
    pair: &Pair<'_>,
    mut rib: Rib,
    passed: &[Passed],
    last: &State,
    budget: &mut Budget,
) -> Result<Rib, Miss> {
    for p in passed.iter().rev() {
        if let Some(run) = close(pair, &p.cur, last, p.t, Pieces::Arc) {
            // each piece is charged as the step it stands for
            budget.charge(run.len() as u64)?;
            rib.states.truncate(p.states);
            rib.middles.truncate(p.states.saturating_sub(1));
            rib.gap = p.gap;
            rib.close_with(p.cur, run);
            rib.retried = true;
            return Ok(rib);
        }
    }
    Err(Miss::Declined)
}

/// The middles of a step whose pcurves run straight ([`close`]).
fn straight(a: &State, b: &State) -> [Point2; 2] {
    [a.uv[0].midpoint(b.uv[0]), a.uv[1].midpoint(b.uv[1])]
}

/// The degree-1 curve through the states' points, on chord length, and its pcurves, a
/// parabola each step.
fn polyline(rib: &Rib, tangent_end: bool) -> Option<Marched> {
    let states = &rib.states;
    let mut s = Vec::with_capacity(states.len());
    let mut acc = 0.0;
    let mut prev: Option<Point3> = None;
    for st in states {
        if let Some(q) = prev {
            acc += (st.p - q).length();
        }
        s.push(acc);
        prev = Some(st.p);
    }
    let mut knots = Vec::with_capacity(s.len() + 2);
    knots.push(*s.first()?);
    knots.extend(&s);
    knots.push(*s.last()?);
    let k = KnotVector::new(1, knots).ok()?;
    let p3: Vec<[f64; 3]> = states.iter().map(|st| [st.p.x, st.p.y, st.p.z]).collect();
    let (first, last) = (*s.first()?, *s.last()?);
    let mut twice = vec![first];
    twice.extend(s.iter().flat_map(|&x| [x, x]));
    twice.push(last);
    let k2 = KnotVector::new(2, twice).ok()?;
    let on = |i: usize| -> Option<Curve2> {
        let mut pts: Vec<[f64; 2]> = Vec::with_capacity(2 * states.len());
        let (start, rest) = states.split_first()?;
        let mut a = *start.uv.get(i)?;
        pts.push([a.x, a.y]);
        for (st, m) in rest.iter().zip(&rib.middles) {
            let b = *st.uv.get(i)?;
            let pole = middle_pole(a, *m.get(i)?, b);
            pts.extend([[pole.x, pole.y], [b.x, b.y]]);
            a = b;
        }
        let c = NurbsCurve::new(k2.clone(), pts, None).ok()?;
        Some(Curve2::Nurbs(Arc::new(c)))
    };
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(k, p3, None).ok()?));
    Some(Marched {
        curve,
        over: Extent1d::new(first, last)?,
        on: [on(0)?, on(1)?],
        gap: rib.gap,
        tangent_end,
        owed: rib.retried.then_some(scx_num::cert::Owed::ScxRetry),
        standoff: None,
        corner: None,
    })
}

/// `m x = r` by Cramer's rule; `None` when `m` is singular to its rounding.
fn solve4(m: [[f64; 4]; 4], r: [f64; 4]) -> Option<[f64; 4]> {
    let d = det4(m);
    let scale = m.iter().flatten().fold(0.0_f64, |acc, x| acc.max(x.abs()));
    if d.is_nan() || d.abs() <= 1e-12 * fmath::powi(scale, 4) {
        return None;
    }
    let mut x = [0.0; 4];
    for (c, xc) in x.iter_mut().enumerate() {
        let mut mc = m;
        for (row, ri) in mc.iter_mut().zip(r) {
            if let Some(v) = row.get_mut(c) {
                *v = ri;
            }
        }
        *xc = det4(mc) / d;
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The determinant of `m`, by its 2 x 2 minors.
fn det4(m: [[f64; 4]; 4]) -> f64 {
    let [
        [a0, a1, a2, a3],
        [b0, b1, b2, b3],
        [c0, c1, c2, c3],
        [d0, d1, d2, d3],
    ] = m;
    let s = [
        a0 * b1 - a1 * b0,
        a0 * b2 - a2 * b0,
        a0 * b3 - a3 * b0,
        a1 * b2 - a2 * b1,
        a1 * b3 - a3 * b1,
        a2 * b3 - a3 * b2,
    ];
    let c = [
        c0 * d1 - c1 * d0,
        c0 * d2 - c2 * d0,
        c0 * d3 - c3 * d0,
        c1 * d2 - c2 * d1,
        c1 * d3 - c3 * d1,
        c2 * d3 - c3 * d2,
    ];
    let [s0, s1, s2, s3, s4, s5] = s;
    let [k0, k1, k2, k3, k4, k5] = c;
    s0 * k5 - s1 * k4 + s2 * k3 + s3 * k2 - s4 * k1 + s5 * k0
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    const TOL: f64 = 5e-7;

    fn cylinder(r: f64) -> Surface {
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
    }

    fn plane(origin: Point3, z: Vec3) -> Surface {
        let x = if z.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        Surface::Plane(Plane::new(Frame::new(origin, z, x).unwrap()))
    }

    /// The pin's `certificate::Face::of`: a plane, sphere, torus or spline is enclosed, a
    /// cylinder or cone is not; a rib is settled only where both its faces are.
    #[test]
    fn ribs_are_settled_on_the_faces_the_pin_encloses() {
        let ball = Surface::Sphere(
            Sphere::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap(),
        );
        let flat = plane(Point3::new(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 1.0));
        assert!(encloses(&ball) && encloses(&flat));
        assert!(!encloses(&cylinder(10.0)));
        let cone = Surface::Cone(
            Cone::new(Frame::WORLD, Length::from_mm(10.0), 0.3, Sense::Forward).unwrap(),
        );
        assert!(!encloses(&cone));
        // a settled point on the ball's section `u = 0.3` where it meets z = 5: on both, no
        // farther off them than the section's own point
        let pair = Pair {
            s: [&ball, &flat],
            dom: [None, None],
            tol: TOL,
        };
        let guess = feet(&flat, &flat, Point3::new(8.0, 2.5, 5.0)).1[0];
        let at = section_point(&pair, 0, 0.3, 0.6, guess, None).unwrap();
        let off = |x: Point3| (x.z - 5.0).abs().max((x.to_vec().length() - 10.0).abs());
        let (_, _, x) = settled(&pair, 0, 0.3, at, None);
        assert!(
            off(x) <= off(at.2).max(1e-14),
            "{:e} {:e}",
            off(x),
            off(at.2)
        );
    }

    fn feet(a: &Surface, b: &Surface, p: Point3) -> (Point3, [Point2; 2]) {
        let mut budget = Budget::new(1_000_000);
        let stop = Stop::new();
        let on = |s: &Surface, budget: &mut Budget| {
            s.invert(p, None, None, budget, &stop)
                .unwrap()
                .into_foot()
                .at
        };
        let ua = on(a, &mut budget);
        let ub = on(b, &mut budget);
        (p, [ua, ub])
    }

    /// The tilted plane `z = y / 2` cuts the cylinder `x^2 + y^2 = 4` in an ellipse: the
    /// march from the point at -60 degrees to the one at 60 runs through `x > 0`, every
    /// vertex and every chord's middle on both surfaces within the tolerance, its pcurves
    /// on the vertices' parameters, its ends the given points.
    #[test]
    fn tilted_plane_across_a_cylinder_marches_the_ellipse_arc() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, -0.5, 1.0));
        let at = |deg: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            Point3::new(2.0 * c, 2.0 * s, s)
        };
        let ends = [feet(&a, &b, at(-60.0)), feet(&a, &b, at(60.0))];
        let mut budget = Budget::new(1_000_000);
        let m = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        let pts = c.points();
        assert!(pts.len() > 8);
        let on_both = |q: Point3| {
            let r = (q.x * q.x + q.y * q.y).sqrt();
            ((r - 2.0).abs(), (q.z - 0.5 * q.y).abs() / 1.25_f64.sqrt())
        };
        for w in pts.windows(2) {
            let [p, q] = [w[0], w[1]].map(|v| Point3::new(v[0], v[1], v[2]));
            let (dr, dz) = on_both(p);
            assert!(dr <= 1e-9 && dz <= 1e-9, "vertex off: {dr:e} {dz:e}");
            let (dr, dz) = on_both(p.midpoint(q));
            assert!(dr <= TOL && dz <= TOL, "chord off: {dr:e} {dz:e}");
            assert!(p.x > 0.0, "the arc through x > 0");
        }
        let first = pts.first().unwrap();
        let last = pts.last().unwrap();
        assert!((Point3::new(first[0], first[1], first[2]) - at(-60.0)).length() <= 1e-9);
        assert!((Point3::new(last[0], last[1], last[2]) - at(60.0)).length() <= 1e-9);
        assert!(m.gap <= TOL);
        // The pcurve on the cylinder, a parabola each step, reads the curve's own vertices.
        let Curve2::Nurbs(pa) = &m.on[0] else {
            panic!("a spline")
        };
        assert_eq!(pa.points().len(), 2 * pts.len() - 1);
        for (uv, p) in pa.points().iter().step_by(2).zip(pts) {
            let q = a.point(Point2::new(uv[0], uv[1]));
            assert!((q - Point3::new(p[0], p[1], p[2])).length() <= 1e-9);
        }
    }

    /// A short rib round a small radius (PF2117: a half torus's notched rim, its side ribs
    /// 0.014 mm long round 0.084 mm) turns sixteen degrees in about as many chords as its step
    /// cap allows: every corner of the polyline stays within Full's one degree (test 8).
    #[test]
    fn a_short_rib_round_a_small_radius_turns_under_a_degree_at_each_corner() {
        // a tolerance at which the sag lets the steps reach the cap (old: a 1.257 degree corner)
        let (r, tol) = (0.084, 1e-5);
        let a = cylinder(r);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, -0.5, 1.0));
        let at = |deg: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            Point3::new(r * c, r * s, 0.5 * r * s)
        };
        let ends = [feet(&a, &b, at(-8.0)), feet(&a, &b, at(8.0))];
        let mut budget = Budget::new(1_000_000);
        let m = between(
            &a,
            &b,
            [None, None],
            ends,
            tol,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        let pts: Vec<Point3> = c
            .points()
            .iter()
            .map(|v| Point3::new(v[0], v[1], v[2]))
            .collect();
        assert!(pts.len() > 9, "{} states", pts.len());
        for w in pts.windows(3) {
            let (d0, d1) = (w[1] - w[0], w[2] - w[1]);
            let cos = d0.dot(d1) / (d0.length() * d1.length());
            assert!(
                cos > scx_curve::COSINE_TOL,
                "a corner of {:.3} degrees",
                fmath::acos(cos).to_degrees()
            );
        }
        assert!(m.gap <= tol);
    }

    /// Quartics that are nothing at both ends, read at [`READ`]: the figure is at least the
    /// largest length over the step and at most [`ROOM`] times it, where the largest of the
    /// three readings is up to 14 % under (row `PF841`).
    #[test]
    fn a_steps_largest_difference_is_read_between_its_readings() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.3, 0.8, -0.5));
        let mut short: f64 = 0.0;
        for k in [-2.0, -0.9, -0.35, 0.0, 0.35, 1.0, 4.0] {
            for (b, c) in [(x * k, x * 0.0), (y * k, x * 0.2), (x * 0.4, y * k)] {
                let at = |t: f64| (x + (b + c * t) * t) * (1.0 - t * t);
                let most = (0..=20_000)
                    .map(|i| at(f64::from(i) / 10_000.0 - 1.0).length())
                    .fold(0.0, f64::max);
                let read = largest(READ.map(at));
                assert!(
                    read >= most * (1.0 - 1e-12) && read <= most * ROOM * (1.0 + 1e-12),
                    "{k}: {read} of {most}"
                );
                let three = READ.map(|t| at(t).length()).into_iter().fold(0.0, f64::max);
                short = short.max(most / three);
            }
        }
        assert!(short > 1.1, "{short}");
    }

    /// The plane `y = 2.5` cuts the torus of radii 3 and 1 in a spiric arc along which
    /// neither angle runs evenly: a pcurve straight over a step leaves the space chord by
    /// more than the chord leaves the cut. Read at one parameter, the edge's three curves stay
    /// within the tolerance of each other, and within the recorded gap (row `PF791`).
    #[test]
    fn a_marched_ribs_pcurves_follow_it() {
        let a = Surface::Torus(
            Torus::new(
                Frame::WORLD,
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let b = plane(Point3::new(0.0, 2.5, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let at = |v: f64| {
            let rho = 3.0 + fmath::cos(v);
            Point3::new((rho * rho - 6.25).sqrt(), 2.5, fmath::sin(v))
        };
        let ends = [feet(&a, &b, at(0.2)), feet(&a, &b, at(1.5))];
        let m = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap();
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        let knots = c.knots();
        let mut far: f64 = 0.0;
        for w in knots.windows(2) {
            for i in 0..=128 {
                let t = w[0] + f64::from(i) / 128.0 * (w[1] - w[0]);
                let p = m.curve.point(t);
                for (s, on) in [&a, &b].into_iter().zip(&m.on) {
                    far = far.max((s.point(on.point(t)) - p).length());
                }
            }
        }
        assert!(far <= m.gap + 1e-14 && m.gap <= TOL, "{far:e} {:e}", m.gap);
    }

    /// A cylinder of radius 1 across the y axis touching `x^2 + y^2 = 4` at `T = (2, 0, 0)`,
    /// where both normals are `+x`: their cut through `y > 0` is
    /// `(x(z), sqrt(4 - x(z)^2), z)`, `x(z) = 1 + sqrt(1 - z^2)`, and reaches `T` at `z = 0`
    /// as a tangent end. Marched either way between `z = 0.8` and `T`, it ends exactly at
    /// `T`, every vertex is on both cylinders, every chord's middle within the tolerance,
    /// and it stays on the `y > 0` branch.
    #[test]
    fn a_tangent_end_is_closed_on_by_a_chord() {
        let a = cylinder(2.0);
        let frame = Frame::new(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let b =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
        let rib = |z: f64| {
            let x = 1.0 + (1.0 - z * z).sqrt();
            Point3::new(x, (4.0 - x * x).sqrt(), z)
        };
        let t = Point3::new(2.0, 0.0, 0.0);
        let off = |q: Point3| {
            let ra = (q.x * q.x + q.y * q.y).sqrt();
            let rb = ((q.x - 1.0) * (q.x - 1.0) + q.z * q.z).sqrt();
            ((ra - 2.0).abs(), (rb - 1.0).abs())
        };
        for flip in [false, true] {
            let mut ends = [feet(&a, &b, rib(0.8)), feet(&a, &b, t)];
            if flip {
                ends.reverse();
            }
            let mut budget = Budget::new(1_000_000);
            let m = between(
                &a,
                &b,
                [None, None],
                ends,
                TOL,
                1e-6,
                None,
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert!(m.tangent_end);
            assert!(m.gap <= TOL);
            let Curve::Nurbs(c) = &m.curve else {
                panic!("a polyline")
            };
            let pts: Vec<Point3> = c
                .points()
                .iter()
                .map(|v| Point3::new(v[0], v[1], v[2]))
                .collect();
            assert!(pts.len() > 8);
            let (first, last) = (pts[0], pts[pts.len() - 1]);
            let (from, to) = if flip { (t, rib(0.8)) } else { (rib(0.8), t) };
            assert!((first - from).length() <= 1e-9 && (last - to).length() <= 1e-9);
            for w in pts.windows(2) {
                let (da, db) = off(w[0]);
                assert!(da <= 1e-9 && db <= 1e-9, "vertex off: {da:e} {db:e}");
                assert!(w[0].y >= 0.0 && w[0].z >= -1e-12, "on the y > 0 branch");
                let (da, db) = off(w[0].midpoint(w[1]));
                assert!(da <= TOL && db <= TOL, "chord off: {da:e} {db:e}");
            }
        }
    }

    /// Two equal tori a little apart. Their outside cut lies in the
    /// midplane. The normals come within the tangent angle while the chord
    /// to the top still turns too far to close.
    #[test]
    fn a_shallow_cut_keeps_turning_towards_its_tangent_end() {
        let tol = 5e-6;
        let half = 0.012;
        let ring = |x| {
            let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Surface::Torus(
                Torus::new(
                    frame,
                    Length::from_mm(6.0),
                    Length::from_mm(4.0),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        let (a, b) = (ring(-half), ring(half));
        let at = |r: f64, z| feet(&a, &b, Point3::new(0.0, (r * r - half * half).sqrt(), z));
        for ends in [[at(10.0, 0.0), at(6.0, 4.0)], [at(6.0, 4.0), at(10.0, 0.0)]] {
            let m = between(
                &a,
                &b,
                [None; 2],
                ends,
                tol,
                2e-5,
                None,
                &mut Budget::new(100_000),
                &Stop::new(),
            )
            .unwrap();
            assert!(m.tangent_end && m.gap <= tol);
            for (t, (p, _)) in [m.over.min(), m.over.max()].into_iter().zip(ends) {
                assert!(m.curve.point(t).distance(p) <= tol);
            }
            let Curve::Nurbs(c) = &m.curve else {
                panic!("a polyline")
            };
            for w in c.points().windows(2) {
                let [a, b] = [w[0], w[1]].map(|p| Point3::new(p[0], p[1], p[2]));
                for p in [a, a.midpoint(b), b] {
                    assert!(p.x.abs() <= tol && p.y > 0.0 && p.z >= -tol);
                    for x in [-half, half] {
                        let r = ((p.x - x) * (p.x - x) + p.y * p.y).sqrt() - 6.0;
                        assert!(((r * r + p.z * p.z).sqrt() - 4.0).abs() <= tol);
                    }
                }
            }
        }
    }

    /// The close onto a tangent end (RD53, row PF5486, which dropped the close-turn bound of
    /// row PF2367) where its chord turns under a step's [`TURN`]: the straight close, kept
    /// beside the arc that takes a chord turning past it (PF4046; the flat-nut groove's and
    /// 20980's closes in `flat_nut_groove_rounds.rs` and scx-difftest). On
    /// [`a_tangent_end_is_closed_on_by_a_chord`]'s cylinders, whose cut reaches `T`:
    /// - from `z = 0.001` the chord holds as one piece, ending exactly on `T`;
    /// - from `z = 0.005` it sags past the tolerance as one piece, so the last close
    ///   ([`Pieces::Bound`]) cuts it into the pieces its sag bound asks, each within the
    ///   tolerance of both cylinders and turning less than [`TURN`] from the last, ending
    ///   exactly on `T`.
    #[test]
    fn a_close_on_a_tangent_end_under_a_step_s_turn_is_the_straight_chord() {
        let a = cylinder(2.0);
        let frame = Frame::new(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let b =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
        let pair = Pair {
            s: [&a, &b],
            dom: [None, None],
            tol: TOL,
        };
        let rib = |z: f64| {
            let x = 1.0 + (1.0 - z * z).sqrt();
            Point3::new(x, (4.0 - x * x).sqrt(), z)
        };
        // the cut's unit tangent at `rib(z)`, toward `T` (decreasing z)
        let toward = |z: f64| {
            let h = 1e-6;
            let d = rib(z - h) - rib(z + h);
            d * (1.0 / d.length())
        };
        let off = |q: Point3| {
            let ra = (q.x * q.x + q.y * q.y).sqrt();
            let rb = ((q.x - 1.0) * (q.x - 1.0) + q.z * q.z).sqrt();
            (ra - 2.0).abs().max((rb - 1.0).abs())
        };
        let state = |p: Point3| pair.state(feet(&a, &b, p).1).unwrap();
        let t_end = Point3::new(2.0, 0.0, 0.0);
        let last = state(t_end);

        let turns_under = |pts: &[Point3]| {
            pts.windows(3).all(|w| {
                let (u, v) = (w[1] - w[0], w[2] - w[1]);
                u.dot(v) / (u.length() * v.length()) > fmath::cos(TURN)
            })
        };

        let cur = state(rib(0.001));
        let corner = turn_of(&cur, &last, toward(0.001));
        assert!(corner > 0.0 && corner < TURN, "corner {corner}");
        let run = close(&pair, &cur, &last, toward(0.001), Pieces::One).expect("the chord holds");
        assert_eq!(run.len(), 1, "one straight piece");
        let (st, gap) = run[0];
        assert!(
            st.p.distance(t_end) <= 1e-12 && gap <= TOL,
            "{:?} {gap:e}",
            st.p
        );

        let (cur, t) = (state(rib(0.005)), toward(0.005));
        let corner = turn_of(&cur, &last, t);
        assert!(corner > 0.0 && corner < TURN, "corner {corner}");
        assert!(
            close(&pair, &cur, &last, t, Pieces::One).is_none(),
            "one piece sags"
        );
        let run =
            close(&pair, &cur, &last, t, Pieces::Bound { left: 10_000 }).expect("the pieces hold");
        assert!(run.len() > 1, "cut into pieces");
        let pts: Vec<Point3> = core::iter::once(cur.p)
            .chain(run.iter().map(|(s, _)| s.p))
            .collect();
        assert!(pts[pts.len() - 1].distance(t_end) <= 1e-12);
        assert!(turns_under(&pts), "a piece turns past a step");
        for (p, (_, gap)) in pts[1..].iter().zip(&run) {
            assert!(
                off(*p) <= TOL && *gap <= TOL,
                "off {:e} gap {gap:e}",
                off(*p)
            );
        }
    }

    /// A plane tangent to the cylinder along a ruling has no direction to march: declined,
    /// not traced.
    #[test]
    fn a_tangent_plane_is_declined() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let ends = [
            feet(&a, &b, Point3::new(2.0, 0.0, 0.0)),
            feet(&a, &b, Point3::new(2.0, 0.0, 3.0)),
        ];
        let mut budget = Budget::new(1_000_000);
        let got = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        );
        assert_eq!(got.err(), Some(Miss::Declined));
    }

    /// Both ends tangent and no rib between them: along a ruling where the plane touches the
    /// cylinder, the surfaces do not turn apart anywhere; and where a cylinder across touches
    /// the first twice, the normals are parallel at both ends and the cut between them is a
    /// half turn of an ellipse on either side.
    #[test]
    fn two_tangent_ends_are_declined() {
        let a = cylinder(2.0);
        let touching = plane(Point3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let across =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap());
        let p = Point3::new;
        for (b, ends) in [
            (&touching, [p(2.0, 0.0, 0.0), p(2.0, 0.0, 3.0)]),
            (&across, [p(2.0, 0.0, 0.0), p(-2.0, 0.0, 0.0)]),
        ] {
            let round =
                Extent2d::from_corners(Point2::new(-4.0, -4.0), Point2::new(4.0, 4.0)).unwrap();
            let got = from_tangent_end(
                &a,
                b,
                [None, None],
                &round,
                2,
                ends.map(|q| feet(&a, b, q)),
                TOL,
                1e-6,
                0.0,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            );
            assert_eq!(got.err(), Some(Miss::Declined));
        }
    }

    /// A far end a unit off the cut (the plane across the axis meets the cylinder in one
    /// circle; the end is above it): its corrected place is past `reach`, so no rib.
    #[test]
    fn an_end_off_the_cut_is_declined() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let ends = [
            feet(&a, &b, Point3::new(2.0, 0.0, 0.0)),
            feet(&a, &b, Point3::new(0.0, 2.0, 1.0)),
        ];
        let mut budget = Budget::new(1_000_000);
        let got = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        );
        assert_eq!(got.err(), Some(Miss::Declined));
    }

    /// A round, its cut by section angle and the angle back from a point.
    type Cut<'a> = (
        &'a Surface,
        &'a dyn Fn(f64) -> Point3,
        &'a dyn Fn(Point3) -> f64,
    );

    /// The end cylinder `x^2 + y^2 = 100` touched at `(10, 0, 0)` by a round of radius 1, a
    /// cylinder about `x = 9` and a torus of major radius 20 through it. Each rib is exact at
    /// every section angle: it is a cubic within the tolerance, the curve's end away from the
    /// touching one leaves along the surfaces' own cut, and the other end's parameters may be
    /// given a turn away (row `PF901`).
    #[test]
    fn a_tangent_end_rib_follows_an_analytic_round() {
        let end = cylinder(10.0);
        let mm = Length::from_mm;
        let axis = Frame::new(
            Point3::new(9.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let straight = Surface::Cylinder(Cylinder::new(axis, mm(1.0), Sense::Forward).unwrap());
        let about = Frame::new(
            Point3::new(29.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        let turned = Surface::Torus(Torus::new(about, mm(20.0), mm(1.0), Sense::Forward).unwrap());
        // the cut at the section angle `s` from the touching point
        let on_straight = |s: f64| {
            let x = 9.0 + fmath::cos(s);
            Point3::new(x, (100.0 - x * x).max(0.0).sqrt(), fmath::sin(s))
        };
        let on_turned = |s: f64| {
            let rho = 20.0 - fmath::cos(s);
            let x = (100.0 + 29.0 * 29.0 - rho * rho) / 58.0;
            Point3::new(x, (100.0 - x * x).max(0.0).sqrt(), fmath::sin(s))
        };
        // the section angle of a point on each
        let of_straight = |q: Point3| fmath::atan2(q.z, q.x - 9.0);
        let of_turned = |q: Point3| fmath::atan2(q.z, 20.0 - fmath::hypot(29.0 - q.x, q.y));
        let cuts: [Cut<'_>; 2] = [
            (&straight, &on_straight, &of_straight),
            (&turned, &on_turned, &of_turned),
        ];
        let top = 1.2;
        let turn = |s: &Surface| s.domain().u.period().unwrap();
        for (round, cut, angle) in cuts {
            let touch = feet(round, &end, cut(0.0));
            let (p, [on, uv]) = feet(round, &end, cut(top));
            for (k, reversed) in [(0.0, false), (1.0, false), (-1.0, true)] {
                let far = (
                    p,
                    [
                        Point2::new(on.x + k * turn(round), on.y),
                        Point2::new(uv.x - k * turn(&end), uv.y),
                    ],
                );
                let ends = if reversed { [far, touch] } else { [touch, far] };
                let all = Extent2d::from_bounds(-1e3, -1e3, 1e3, 1e3).unwrap();
                let mut budget = Budget::new(1_000_000);
                let m = from_tangent_end(
                    round,
                    &end,
                    [None, None],
                    &all,
                    2,
                    ends,
                    TOL,
                    1e-6,
                    0.0,
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap();
                assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
                let Curve::Nurbs(c) = &m.curve else {
                    panic!("no spline")
                };
                assert_eq!(c.degree(), 3);
                let from = |t: f64| if reversed { -t } else { t };
                for i in 0..=200 {
                    let t = f64::from(i) / 200.0;
                    let q = m.curve.point(from(t));
                    let off = (q - cut(angle(q))).length();
                    assert!(off <= TOL, "{off:e} at {t}");
                    for (s, pc) in [round, &end].into_iter().zip(&m.on) {
                        let off = (s.point(pc.point(from(t))) - q).length();
                        assert!(off <= 2.0 * TOL, "{off:e} at {t}");
                    }
                }
                let h = 1e-5;
                let d = cut(top + h) - cut(top - h);
                let side = if reversed {
                    Approach::Above
                } else {
                    Approach::Below
                };
                let [_, [x, y, z]] = c.derivs::<2>(from(1.0), side).unwrap();
                let got = Vec3::new(x, y, z);
                let sine = got.cross(d).length() / (got.length() * d.length());
                assert!(sine <= 1e-9, "{sine:e}");
            }
        }
    }

    /// The round of `a_tangent_end_rib_follows_an_analytic_round` (the unit cylinder about
    /// `(9, 0, 0)` along y, inside the end cylinder `x^2 + y^2 = 100`): it touches the end at
    /// section angle 0 and crosses it at 1.2. [`tangent_end`] reads the touch as the tangent
    /// end in either order, before any cut (row PF4272, the pin's `calc_fillet_int_side_face`
    /// at a tangent end); two crossings (1.2 and -1.2) hold none, and neither do two ends
    /// within `4 tol`.
    #[test]
    fn tangent_end_reads_which_rail_end_the_round_touches_its_end_at() {
        let end = cylinder(10.0);
        let axis = Frame::new(
            Point3::new(9.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let round =
            Surface::Cylinder(Cylinder::new(axis, Length::from_mm(1.0), Sense::Forward).unwrap());
        let cut = |s: f64| {
            let x = 9.0 + fmath::cos(s);
            Point3::new(x, (100.0 - x * x).max(0.0).sqrt(), fmath::sin(s))
        };
        let touch = feet(&round, &end, cut(0.0));
        let cross = feet(&round, &end, cut(1.2));
        let below = feet(&round, &end, cut(-1.2));
        let read = |ends| tangent_end(&round, &end, [None, None], ends, TOL);
        let (k, sine) = read([touch, cross]).unwrap();
        assert!(k == 0 && sine <= 1e-12, "{sine:e}");
        assert_eq!(read([cross, touch]).map(|(k, _)| k), Some(1));
        assert_eq!(read([below, cross]), None);
        assert_eq!(read([touch, touch]), None);
    }

    /// The round of `a_tangent_end_rib_follows_an_analytic_round` with its axis turned by
    /// `1e-4` about `(9, 0, 0)`: it crosses the end cylinder at that small angle instead of
    /// touching it, and the rib from the crossing bends at a knee within a few thousandths of
    /// the section's start. Only the spans off the rib are halved there (the pin's
    /// `transverse_start`, #24070): the rib is a cubic within the tolerance at every section
    /// angle, where even spans run out at 1024 before the knee is followed.
    #[test]
    fn a_tangent_end_rib_follows_a_round_that_crosses_its_end_at_a_shallow_angle() {
        let end = cylinder(10.0);
        let (se, ce) = (fmath::sin(1e-4), fmath::cos(1e-4));
        let (d, x) = (Vec3::new(se, ce, 0.0), Vec3::new(ce, -se, 0.0));
        let c = Point3::new(9.0, 0.0, 0.0);
        let axis = Frame::new(c, d, x).unwrap();
        let round =
            Surface::Cylinder(Cylinder::new(axis, Length::from_mm(1.0), Sense::Forward).unwrap());
        // the cut at the section angle `s`: `a^2 + 18 sin(e) a + cos(s)^2 + 18 cos(s) cos(e)
        // - 19 = 0` along the axis, the root that grows with `s`
        let cut = |s: f64| {
            let cs = fmath::cos(s);
            let k = cs * cs + 18.0 * cs * ce - 19.0;
            let a = -9.0 * se + (81.0 * se * se - k).sqrt();
            c + d * a + x * cs + Vec3::new(0.0, 0.0, fmath::sin(s))
        };
        let angle = |q: Point3| fmath::atan2(q.z, (q - c).dot(x));
        let top = 1.2;
        let start = feet(&round, &end, cut(0.0));
        let far = feet(&round, &end, cut(top));
        let pair = Pair {
            s: [&round, &end],
            dom: [None, None],
            tol: TOL,
        };
        let (f0, e0) = (start.1[0], start.1[1]);
        let (f1, _) = (far.1[0], far.1[1]);
        assert!(
            transverse_start(&pair, 0, 2, f0, e0, f1.x - f0.x, f1.y - f0.y)
                .is_some_and(|s| s.adaptive)
        );
        let all = Extent2d::from_bounds(-1e3, -1e3, 1e3, 1e3).unwrap();
        let mut budget = Budget::new(1_000_000);
        let m = from_tangent_end(
            &round,
            &end,
            [None, None],
            &all,
            2,
            [start, far],
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
        let Curve::Nurbs(n) = &m.curve else {
            panic!("no spline")
        };
        assert!(n.points().len() < 1024, "{}", n.points().len());
        for i in 0..=2000 {
            let t = f64::from(i) / 2000.0;
            let q = m.curve.point(t);
            let off = (q - cut(angle(q))).length();
            assert!(off <= TOL, "{off:e} at {t}");
        }
    }

    /// A chamfer's flat section (the plane through `(10, 0, 0)` spanned by its section
    /// `(-sin e, 0, cos e)` and its rail, about `(sin d, cos d, 0)`) leaving the end cylinder
    /// `x^2 + y^2 = 100` at its rail end across it at a slant (`e = 4e-4`, `d = 2e-4`: its
    /// normal within a thousandth of a radian of the cylinder's, so a tangent end). Along the
    /// section the rib runs as `alpha ~ sqrt(s)` past a knee near `s = 2.5e-4`: the pin's
    /// order-1 arm of `transverse_start` (#24070) takes the section at
    /// `s = t (lin + (1 - lin) t)`, in which the rib has no knee, and halves only the spans off
    /// it. The rib is built from its tangent end within the tolerance on both surfaces.
    #[test]
    fn a_chamfer_rib_crossing_its_end_at_a_slant_is_built_from_its_tangent_end() {
        let end = cylinder(10.0);
        let (e, d) = (4e-4_f64, 2e-4_f64);
        let section = Vec3::new(-fmath::sin(e), 0.0, fmath::cos(e));
        let rail = Vec3::new(fmath::sin(d), fmath::cos(d), 0.0);
        let z = section.cross(rail);
        let z = z * (1.0 / z.length());
        let o = Point3::new(10.0, 0.0, 0.0);
        let frame = Frame::new(o, z, section).unwrap();
        let chamfer = Surface::Plane(Plane::new(frame));
        // the other rail, two along the section: its crossing with the cylinder
        let along = z.cross(section);
        let q = o + section * 2.0;
        let a = along.x * along.x + along.y * along.y;
        let b = q.x * along.x + q.y * along.y;
        let c = q.x * q.x + q.y * q.y - 100.0;
        let v = (-b + (b * b - a * c).sqrt()) / a;
        let far = q + along * v;
        let ends = [feet(&chamfer, &end, o), feet(&chamfer, &end, far)];
        let pair = Pair {
            s: [&chamfer, &end],
            dom: [None, None],
            tol: TOL,
        };
        let (f0, e0, f1) = (ends[0].1[0], ends[0].1[1], ends[1].1[0]);
        let ts = transverse_start(&pair, 0, 1, f0, e0, f1.x - f0.x, f1.y - f0.y).unwrap();
        assert!(
            ts.adaptive && 0.0 < ts.sigma_lin && ts.sigma_lin < 1.0,
            "{ts:?}"
        );
        let round = Extent2d::from_bounds(0.0, -1e3, 2.0, 1e3).unwrap();
        let mut budget = Budget::new(1_000_000);
        let m = from_tangent_end(
            &chamfer,
            &end,
            [None, None],
            &round,
            1,
            ends,
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
        let Curve::Nurbs(n) = &m.curve else {
            panic!("no spline")
        };
        assert!(n.points().len() < 128, "{}", n.points().len());
        for i in 0..=2000 {
            let t = f64::from(i) / 2000.0;
            let p = m.curve.point(t);
            let off_end = ((p.x * p.x + p.y * p.y).sqrt() - 10.0).abs();
            let off_chamfer = (p - o).dot(z).abs();
            assert!(
                off_end.max(off_chamfer) <= TOL,
                "{off_end:e} {off_chamfer:e} at {t}"
            );
        }
    }

    /// The untilted round touches the end cylinder: no knee.
    #[test]
    fn a_touching_round_has_no_knee() {
        let end = cylinder(10.0);
        let axis = Frame::new(
            Point3::new(9.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let round =
            Surface::Cylinder(Cylinder::new(axis, Length::from_mm(1.0), Sense::Forward).unwrap());
        let pair = Pair {
            s: [&round, &end],
            dom: [None, None],
            tol: TOL,
        };
        let (_, [f0, e0]) = feet(&round, &end, Point3::new(10.0, 0.0, 0.0));
        assert!(transverse_start(&pair, 0, 2, f0, e0, 1.2, 0.5).is_none());
    }

    /// The rib as `geom` asks it: marched from a tangent end, else between its ends.
    fn rib(a: &Surface, b: &Surface, ends: [(Point3, [Point2; 2]); 2], tol: f64) -> Marched {
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let mut budget = Budget::new(10_000_000);
        let stop = Stop::new();
        let got = from_tangent_end(
            a,
            b,
            [None, None],
            &unit,
            2,
            ends,
            tol,
            1e-6,
            0.0,
            &mut budget,
            &stop,
        );
        match got {
            Err(Miss::Declined) => between(
                a,
                b,
                [None, None],
                ends,
                tol,
                1e-6,
                None,
                &mut budget,
                &stop,
            ),
            got => got,
        }
        .unwrap_or_else(|e| panic!("{e:?}"))
    }

    /// A net on degree-1 or -2 knots without inner ones.
    fn net(rows: usize, cols: usize, pts: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Surface {
        let knots = |n: usize| {
            let mut k = vec![0.0; n];
            k.extend(vec![1.0; n]);
            KnotVector::new(n - 1, k).unwrap()
        };
        let w = w.map(|w| scx_nurbs_surface::Net::new(rows, cols, w).unwrap());
        let pts = scx_nurbs_surface::Net::new(rows, cols, pts).unwrap();
        let n = scx_nurbs_surface::NurbsSurface::new(knots(rows), knots(cols), pts, w).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// The pin's fixtures of #24070 (`transverse_chamfer_surfaces`, `transverse_round_surfaces`):
    /// a rational blend over `[-10, 80]` degrees about the z axis on the cylinder of radius `r`
    /// (`u = 0` there at `z = -h`, `u = 1` on `z = 0`), a chamfer of width `h` or a round of
    /// radius `h`, and the end plane `y = r cos(angle)` as a bilinear net; with the rib's ends,
    /// on the cylinder and on `z = 0`.
    fn transverse(r: f64, h: f64, angle_deg: f64, round: bool) -> (Surface, Surface, [Point3; 2]) {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let a0 = (-10.0_f64).to_radians();
        let (s0, c0) = (fmath::sin(a0), fmath::cos(a0));
        let rows: &[(f64, f64, f64)] = if round {
            &[(r, -h, 1.0), (r, 0.0, w), (r + h, 0.0, 1.0)]
        } else {
            &[(r, -h, 1.0), (r + h, 0.0, 1.0)]
        };
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for &(rho, z, wu) in rows {
            let (p0, p2) = ([rho * s0, rho * c0], [rho * c0, -rho * s0]);
            pts.extend([
                [p0[0], p0[1], z],
                [p0[0] + p2[0], p0[1] + p2[1], z],
                [p2[0], p2[1], z],
            ]);
            ws.extend([wu, wu * w, wu]);
        }
        let blend = net(rows.len(), 3, pts, Some(ws));
        let theta = angle_deg.to_radians();
        let y = r * fmath::cos(theta);
        let (x0, x1) = (-0.5 * r, r + h + 0.5 * r);
        let (z0, z1) = (-h - 0.5 * r, 0.5 * r);
        let end = net(
            2,
            2,
            vec![[x0, y, z0], [x0, y, z1], [x1, y, z0], [x1, y, z1]],
            None,
        );
        let start = Point3::new(r * fmath::sin(theta), y, -h);
        let other = Point3::new(((r + h) * (r + h) - y * y).max(0.0).sqrt(), y, 0.0);
        (blend, end, [start, other])
    }

    /// The pin's `a_chamfer_rib_at_a_shallow_transverse_crossing_certifies_cleanly` and
    /// `a_round_rib_at_a_shallow_transverse_crossing_certifies_cleanly` (#24070): a chamfer and
    /// a round on a cylinder meeting an end plane tangent to the cylinder (0 degrees) or across
    /// it at a shallow angle. Every rib is built within the tolerance, its point on both
    /// surfaces at their pcurves. A round within a thousandth of a radian of tangent is marched
    /// from its tangent end (the knee halved where it is off); a chamfer's ends are never
    /// tangent (its surface leaves the cylinder at 45 degrees), and wider angles are not, so
    /// those are marched between their ends (the pin's quadratic section map for a chamfer,
    /// contact order 1, is for a chamfer that meets its end surface within the tangent angle:
    /// `a_chamfer_rib_crossing_its_end_at_a_slant_is_built_from_its_tangent_end`).
    #[test]
    fn ribs_at_a_shallow_transverse_crossing_are_built() {
        let chamfers = [(0.45, 0.25, 1e-5), (0.45, 1.0, 1e-6)]
            .map(|(r, h, tol)| (r, h, tol, false, &[0.0, 0.01, 0.05, 0.64, 2.0, 5.0][..]));
        let rounds = [(0.45, 0.2, 1e-6), (12.5, 2.0, 1e-5)]
            .map(|(r, h, tol)| (r, h, tol, true, &[0.0, 0.05, 0.64, 2.0][..]));
        for (r, h, tol, round, angles) in chamfers.into_iter().chain(rounds) {
            for &angle in angles {
                let at = format!("r {r} h {h} round {round} angle {angle}");
                let (blend, end, [p0, p1]) = transverse(r, h, angle, round);
                let ends = [feet(&blend, &end, p0), feet(&blend, &end, p1)];
                let m = rib(&blend, &end, ends, tol);
                assert!(m.gap <= tol, "{at}: {:e}", m.gap);
                // under a thousandth of a radian: from the tangent end
                assert_eq!(m.tangent_end, round && angle < 0.06, "{at}");
                let (lo, hi) = (m.over.min(), m.over.max());
                for i in 0..=400 {
                    let t = lo + (hi - lo) * f64::from(i) / 400.0;
                    let q = m.curve.point(t);
                    for (s, pc) in [&blend, &end].into_iter().zip(&m.on) {
                        let off = (s.point(pc.point(t)) - q).length();
                        assert!(off <= 2.0 * tol, "{at}: {off:e} at {t}");
                    }
                }
            }
        }
    }

    /// The plane `z = 0` as the round, `S(u, v) = (2v - 1/2, u, 0)` (its section along `u`),
    /// and the end surface `z = x^2 - y^3` (a bicubic net over `x` in `[-1/2, 3/2]`, `y` in
    /// `[-1/5, 6/5]`): they touch at the origin, and the round stands off the end surface as
    /// `y^3` along its section, contact of order 3. The rib is `x = y^(3/2)`, from the tangent
    /// end at the origin to `(1, 1, 0)`; in `t` with `y = t^2` it is the cubic `(t^3, t^2, 0)`.
    fn cubic_contact_surfaces() -> (Surface, Surface) {
        let round = net(
            2,
            2,
            vec![
                [-0.5, 0.0, 0.0],
                [1.5, 0.0, 0.0],
                [-0.5, 1.0, 0.0],
                [1.5, 1.0, 0.0],
            ],
            None,
        );
        // z = f(x) + g(y), each in Bernstein form over its parameter
        let (x0, lx, y0, ly) = (-0.5, 2.0, -0.2, 1.4);
        let fx = [x0 * x0, x0 * x0 + x0 * lx, (x0 + lx) * (x0 + lx)];
        let (c0, c1, c2, c3) = (
            -y0 * y0 * y0,
            -3.0 * y0 * y0 * ly,
            -3.0 * y0 * ly * ly,
            -ly * ly * ly,
        );
        let gy = [
            c0,
            c0 + c1 / 3.0,
            c0 + 2.0 * c1 / 3.0 + c2 / 3.0,
            c0 + c1 + c2 + c3,
        ];
        let mut pts = Vec::new();
        for (i, f) in fx.iter().enumerate() {
            for (j, g) in gy.iter().enumerate() {
                let x = x0 + lx * i as f64 / 2.0;
                let y = y0 + ly * j as f64 / 3.0;
                pts.push([x, y, f + g]);
            }
        }
        (round, net(3, 4, pts, None))
    }

    /// The fork's tangency-labs/smlib@cd47efd (the pin's `tangent_end_rib_with`, row
    /// `PF1287`): at an odd contact order the rib is taken at `s = t^2` with zero speed at the
    /// tangent end, its second derivative there `2 (s1 - s0) dX/ds`. On
    /// [`cubic_contact_surfaces`] that rib is a cubic in `t`, so the first stations hold it;
    /// every point lies on `x = y^(3/2)`, `z = 0`, and the curve leaves the origin with zero
    /// speed along `y`.
    #[test]
    fn a_rib_of_odd_contact_order_leaves_its_tangent_end_with_zero_speed() {
        let (round, end) = cubic_contact_surfaces();
        let o = feet(&round, &end, Point3::ORIGIN);
        let far = feet(&round, &end, Point3::new(1.0, 1.0, 0.0));
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let mut budget = Budget::new(1_000_000);
        let m = from_tangent_end(
            &round,
            &end,
            [None, None],
            &unit,
            3,
            [o, far],
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
        let Curve::Nurbs(n) = &m.curve else {
            panic!("no spline")
        };
        assert!(n.points().len() <= 12, "{}", n.points().len());
        let [p0, p1] = [n.points()[0], n.points()[1]];
        let apart = (0..3).map(|k| (p1[k] - p0[k]).abs()).fold(0.0, f64::max);
        assert!(
            apart <= 1e-15,
            "zero speed at the tangent end: {p0:?} {p1:?}"
        );
        for i in 0..=400 {
            let t = f64::from(i) / 400.0;
            let q = m.curve.point(t);
            let off = (q.x - {
                let y = q.y.max(0.0);
                y * y.sqrt()
            })
            .abs()
            .max(q.z.abs());
            assert!(off <= TOL, "{off:e} at {t}");
        }
        // the round's section run linearly (an even order's) needs far more stations
        let lin = from_tangent_end(
            &round,
            &end,
            [None, None],
            &unit,
            2,
            [o, far],
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        );
        if let Ok(lin) = lin {
            let Curve::Nurbs(l) = &lin.curve else {
                panic!("no spline")
            };
            assert!(
                l.points().len() > 4 * n.points().len(),
                "{}",
                l.points().len()
            );
        }
    }

    /// The pin's `a_zero_speed_rib_at_a_singular_end_surface_is_not_built`: an end surface
    /// whose row `u = 0` collapses to the tangent end has no tangent plane there, so no
    /// zero-speed rib is solved from it (the pin's `TangentEndSingular`).
    #[test]
    fn a_zero_speed_rib_at_a_singular_end_surface_is_not_built() {
        let (round, _) = cubic_contact_surfaces();
        // E(u, v) = (u - 1/2, u, (2v - 1) u): its row u = 0 is the point (-1/2, 0, 0)
        let end = net(
            2,
            2,
            vec![
                [-0.5, 0.0, 0.0],
                [-0.5, 0.0, 0.0],
                [0.5, 1.0, -1.0],
                [0.5, 1.0, 1.0],
            ],
            None,
        );
        let pair = Pair {
            s: [&round, &end],
            dom: [None, None],
            tol: TOL,
        };
        assert!(
            zero_speed_ends(&pair, 0, 1.0, Point2::new(0.0, 0.0), Point2::new(0.0, 0.5)).is_none()
        );
        // the same at a regular point of the end surface (u = 1/2) is solved
        let flat = cubic_contact_surfaces().1;
        let pair = Pair {
            s: [&round, &flat],
            dom: [None, None],
            tol: TOL,
        };
        let (x2, on, uv) = zero_speed_ends(
            &pair,
            0,
            1.0,
            Point2::new(0.0, 0.25),
            Point2::new(0.25, 1.0 / 7.0),
        )
        .unwrap();
        assert_eq!(on, [2.0, 0.0]);
        assert!((x2[1] - 2.0).abs() < 1e-12 && x2[0].abs() < 1e-12 && x2[2].abs() < 1e-12);
        assert!(
            uv[0].abs() < 1e-12 && (uv[1] - 2.0 / 1.4).abs() < 1e-12,
            "{uv:?}"
        );
    }

    /// The pin's `standoff_surfaces` (#20421): the quarter cylinder `z = r - sqrt(r^2 - x^2)`
    /// (section `u`, along `v`) and the biquadratic `z = x^2 / (4 r) + y^2 / r + d` touching it
    /// at the origin when `d` is 0, lifted by `d` along its normal there, as the end face of a
    /// seam held as a touch stands off the tangent end. They meet on
    /// `y^2 = r z - x^2 / 4 - r d`, which misses the origin. Returned with the rib's other
    /// end, on the rail `x = z = r`.
    fn standoff_surfaces(r: f64, d: f64) -> (Surface, Surface, Point3) {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let (y0, y1) = (-r, r);
        let mut pts = Vec::new();
        for q in [[0.0, 0.0], [r, 0.0], [r, r]] {
            pts.push([q[0], y0, q[1]]);
            pts.push([q[0], y1, q[1]]);
        }
        let fillet = net(3, 2, pts, Some(vec![1.0, 1.0, w, w, 1.0, 1.0]));
        let (c, b) = (1.0 / (4.0 * r), 1.0 / r);
        let bern =
            |k: f64, x0: f64, h: f64| [k * x0 * x0, k * x0 * (x0 + h), k * (x0 + h) * (x0 + h)];
        let (x0, hx, hy) = (-0.25 * r, 1.5 * r, 2.0 * r);
        let (zx, zy) = (bern(c, x0, hx), bern(b, y0, hy));
        let halves = [0.0, 0.5, 1.0];
        let mut pts = Vec::new();
        for (fx, zi) in halves.iter().zip(zx) {
            for (fy, zj) in halves.iter().zip(zy) {
                pts.push([x0 + hx * fx, y0 + hy * fy, zi + zj + d]);
            }
        }
        let end = net(3, 3, pts, None);
        let other = Point3::new(r, ((r - c * r * r - d) / b).sqrt(), r);
        (fillet, end, other)
    }

    /// A tangent end whose end surface stands off it by `d`, past the tolerance, either way
    /// (the pin's `a_rib_at_a_standoff_within_what_the_model_allows_is_the_rib_of_that_standoff`,
    /// at a tolerance under `|d|`: scx keeps the plain rib within it). With no standoff
    /// allowed, or less than the surface's, no rib from it is solved. With the standoff
    /// allowed it is the rib of the end surface moved to the tangent end, the move taken off
    /// toward the other rail (`lambda(t) = lambda0 (1 - t^2)`, contact order 2): from the
    /// tangent end to the other end exactly, the curve and the round's pcurve within the
    /// tolerance of the closed-form rib at the same parameter, the end surface's within it
    /// of that rib's foot, and the gap it reports holding the standoff.
    #[test]
    fn a_rib_at_a_standoff_within_what_the_model_allows_is_the_rib_of_that_standoff() {
        let (tol, r) = (1e-6, 1.0);
        let p = Point3::new(0.0, 0.0, 0.0);
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        for d in [-4e-6, 4e-6] {
            let (fillet, end, other) = standoff_surfaces(r, d);
            let ends = [feet(&fillet, &end, p), feet(&fillet, &end, other)];
            let solve = |allow: f64| {
                from_tangent_end(
                    &fillet,
                    &end,
                    [None, None],
                    &unit,
                    2,
                    ends,
                    tol,
                    1e-6,
                    allow,
                    &mut Budget::new(10_000_000),
                    &Stop::new(),
                )
            };
            for allow in [0.0, 0.5 * f64::abs(d)] {
                assert_eq!(solve(allow).err(), Some(Miss::Declined), "{d:e} {allow:e}");
            }
            let m = solve(2e-5).unwrap_or_else(|e| panic!("{d:e}: {e:?}"));
            let lambda0 = m.standoff.unwrap();
            assert!(
                (lambda0.abs() - d.abs()).abs() <= 1e-15,
                "{d:e}: {lambda0:e}"
            );
            assert!(
                m.gap >= d.abs() && m.gap <= tol + d.abs(),
                "{d:e}: {:e}",
                m.gap
            );
            // (the ends to the interpolation's rounding)
            for (t, q) in [(m.over.min(), p), (m.over.max(), other)] {
                let off = (m.curve.point(t) - q).length();
                assert!(off <= 1e-15, "{d:e} at {t}: {off:e}");
            }
            for i in 0..=1000 {
                let t = f64::from(i) / 1000.0;
                // the closed-form rib: on the round's section `t`, with the point
                // `d (1 - t^2)` above it on the end surface
                let q = fillet.point(Point2::new(t, 0.5));
                let y2 = r * q.z - q.x * q.x / 4.0 - r * d * t * t;
                let x = Point3::new(q.x, y2.max(0.0).sqrt(), q.z);
                let foot = x + Vec3::new(0.0, 0.0, d * (1.0 - t * t));
                let [on_a, on_b] = [fillet.point(m.on[0].point(t)), end.point(m.on[1].point(t))];
                let off = (m.curve.point(t) - x)
                    .length()
                    .max((on_a - x).length())
                    .max((on_b - foot).length());
                assert!(off <= tol, "{d:e} at {t}: {off:e}");
            }
        }
    }

    /// The pin's `an_endpoint_slightly_past_an_open_boundary_traces_without_leaving_domain`
    /// (#23575, `surface_plane_curve`): the patch `(u, v, u^2 / 10)` over the unit square,
    /// bounded there, cut by the plane `x + 1e-5 y = 0`, from `(0, 0, 0)` on its open side
    /// `u = 0` to `(-1e-5, 1, 1e-11)`, just behind it, well within the tolerance `4e-5` (as a
    /// projection onto the plane places a rib's end at a shallow concave mitre). The end's
    /// parameters widen the domain the march keeps to (the pin's: the accepted ends' widen
    /// its trace domain): the rib runs from end to end on both surfaces.
    #[test]
    fn an_end_just_past_an_open_side_of_its_domain_is_marched_to() {
        let x = |u: f64, v: f64| [u, v, 0.1 * u * u];
        // a quadratic in u (rows) by a line in v (columns)
        let a = net(
            3,
            2,
            vec![
                x(0.0, 0.0),
                x(0.0, 1.0),
                [0.5, 0.0, 0.0],
                [0.5, 1.0, 0.0],
                x(1.0, 0.0),
                x(1.0, 1.0),
            ],
            None,
        );
        let q = a.point(Point2::new(0.3, 0.6));
        assert!(
            (q - Point3::new(0.3, 0.6, 0.009)).length() <= 1e-12,
            "{q:?}"
        );
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1e-5, 0.0));
        let tol = 4e-5;
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (start, end) = (Point3::new(0.0, 0.0, 0.0), Point3::new(-1e-5, 1.0, 1e-11));
        let mut budget = Budget::new(1_000_000);
        let stop = Stop::new();
        let on = |s: &Surface, p: Point3, d: Option<&Extent2d>, budget: &mut Budget| {
            s.invert(p, None, d, budget, &stop).unwrap().into_foot().at
        };
        let ends = [start, end].map(|p| {
            (
                p,
                [
                    on(&a, p, Some(&unit), &mut budget),
                    on(&b, p, None, &mut budget),
                ],
            )
        });
        let m = between(
            &a,
            &b,
            [Some(unit), None],
            ends,
            tol,
            4.0 * tol,
            None,
            &mut budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{e:?}"));
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        let pts: Vec<Point3> = c
            .points()
            .iter()
            .map(|v| Point3::new(v[0], v[1], v[2]))
            .collect();
        assert!((pts[0] - start).length() <= 1e-9, "{:?}", pts[0]);
        assert!(
            (pts[pts.len() - 1] - end).length() <= 1e-9,
            "{:?}",
            pts[pts.len() - 1]
        );
        for p in &pts {
            assert!((p.x + 1e-5 * p.y).abs() <= 0.1 * tol, "{p:?}");
            assert!((p.z - 0.1 * p.x * p.x).abs() <= 0.1 * tol, "{p:?}");
        }
    }

    /// The points of a marched rib's polyline.
    fn rib_points(m: &Marched) -> Vec<Point3> {
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        c.points()
            .iter()
            .map(|v| Point3::new(v[0], v[1], v[2]))
            .collect()
    }

    /// Review CAA1, item 1: the unit cylinder cut by the plane `z = k x + y` from `(1, 0, k)`
    /// to the quarter's other end, given 4e-7 off the cut (within the reach). The cut's
    /// tangent at the start, `(0, 1, 1)`, stands square to the chord to within 2e-7, on one
    /// side of the given chord and the other of the corrected one: the corrected ends' chord
    /// names the side, and the rib is the first quadrant's arc, not its complement, with no
    /// round box (the pin's two-point trace heads along the chord between its corrected
    /// points). The reviewer's repro: `k` just under 2, the far end given just inside the
    /// circle.
    #[test]
    fn a_rib_heads_along_its_corrected_ends_chord() {
        let a = cylinder(1.0);
        for (k, qy) in [(1.999_999_8, 1.0 - 4e-7)] {
            let b = plane(Point3::ORIGIN, Vec3::new(-k, -1.0, 1.0));
            let ends = [
                feet(&a, &b, Point3::new(1.0, 0.0, k)),
                feet(&a, &b, Point3::new(0.0, qy, 1.0)),
            ];
            let mut budget = Budget::unlimited();
            let m = between(
                &a,
                &b,
                [None, None],
                ends,
                1e-7,
                1e-6,
                None,
                &mut budget,
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("k {k}: {e:?}"));
            for p in rib_points(&m) {
                assert!(
                    p.x >= -1e-6 && p.y >= -1e-6,
                    "k {k}: {p:?} off the first quadrant"
                );
            }
        }
    }

    /// Review CAA1, item 2: the unit cylinder cut by a degree (1, 2) Bezier patch whose
    /// section `y = (1/2 + e) z^2 - e z` follows the cylinder's rail `u = 0` from `(1, 0, 0)`
    /// and turns off it into the band toward `(sqrt 0.75, 0.5, 1)`, its first rate across
    /// the rail `-e` (it retreats about 2e-13 before turning). The side is the one whose
    /// first step lands in the band (the other runs out of the patch through `z = 0`), so
    /// the rib marches both ways for every small `e`, and whatever the round box's padding.
    #[test]
    fn a_rib_along_a_rail_keeps_its_side_whatever_its_first_rate() {
        let a = cylinder(1.0);
        let dom = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        for e in [6.4e-7, 6.5e-7, 1e-6] {
            let row = |x: f64| [[x, 0.0, 0.0], [x, -0.5 * e, 0.5], [x, 0.5, 1.0]];
            let pts: Vec<[f64; 3]> = row(0.0).into_iter().chain(row(1.5)).collect();
            let b = net(2, 3, pts, None);
            for re in [
                Extent2d::from_corners(Point2::new(-0.134, -1.0), Point2::new(0.670, 2.0)),
                Extent2d::from_corners(Point2::new(-0.144, -1.0), Point2::new(0.680, 2.0)),
            ] {
                let re = re.unwrap();
                let start = feet(&a, &b, Point3::new(1.0, 0.0, 0.0));
                let end = feet(&a, &b, Point3::new(0.75_f64.sqrt(), 0.5, 1.0));
                for ends in [[start, end], [end, start]] {
                    let mut budget = Budget::unlimited();
                    let m = between(
                        &a,
                        &b,
                        [None, Some(dom)],
                        ends,
                        1e-7,
                        1e-6,
                        Some(&re),
                        &mut budget,
                        &Stop::new(),
                    )
                    .unwrap_or_else(|x| panic!("e {e:e}: {x:?}"));
                    for p in rib_points(&m) {
                        assert!(
                            p.z >= -1e-6 && p.z <= 1.0 + 1e-6 && p.y >= -1e-6,
                            "e {e:e}: {p:?} off the patch's cut"
                        );
                    }
                }
            }
        }
    }
}
