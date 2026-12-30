// Written for solidcorex. Apache-2.0.
//! The curve check's tests on a NURBS curve in space, each proved, refuted or undecided: the
//! pin's `BSplineCurve::assert_valid` (`nurbs::b_spline_curve::p3`, `assert_valid_with`) on a
//! 3D curve of any number of spans, which its body check runs on every edge's curve.
//! [`check_cubic`](crate::check_cubic) is the same check on one cubic span (DCS5-1); this one
//! adds what several spans bring: the kink tests at inner knots, runs between them, and the
//! pin's WR-668 zero-speed tangent ends.
//!
//! The tests, in the pin's order:
//! - test 1: the end knots held `degree + 1` times (a clamped knot vector). Tests 0, 2 and 16
//!   hold for every built [`NurbsCurve`] (it has a net, refuses an inner knot past the
//!   degree, and its counts agree);
//! - the degenerate gate: a curve whose control points' box is no wider than the
//!   intersection tolerance on every axis (`SmTol::IsDegenerate`) skips tests 3 to 14;
//! - tests 3 and 4: the first (last) two control points within the pin's scaled zero of the
//!   end point ([`ShapeTest::StartPoles`], [`ShapeTest::EndPoles`]), except at a zero-speed
//!   tangent end (below);
//! - tests 6 and 8, at each inner knot held at least `degree` times (where the curve may turn
//!   a corner): the first derivative from either side shorter than `EFF_ZERO`
//!   ([`ShapeTest::NoTangent`]), or the two tangents more than the pin's one degree apart
//!   (`SM_CONTINUITY_ANGLE`, [`ShapeTest::Kink`]);
//! - test 12: a local least of the speed inside the curve below the tolerance
//!   ([`ShapeTest::Speed`]): a ten-thousandth of the control box's diagonal over the
//!   parameter length (the pin's `bounded_scale`);
//! - test 14: the radius of curvature below the same box over at most one parameter unit (the
//!   pin's `bounded_radius_tol`, row PF4510: a radius is a length) ([`ShapeTest::Radius`]);
//! - test 15: the `degree + 1` control points of a span all within a tenth of the default zone
//!   of the first ([`ShapeTest::InnerPoles`], the pin's `HasInternalPole`).
//!
//! **Runs.** Between two knots held `degree` times the curve is `C^1`; at one it may turn
//! (tests 6 and 8). Tests 12 and 14 are decided run by run on the certified zeros of
//! [`Property::SpeedRate`] and [`Property::Radius`], as [`check_cubic`](crate::check_cubic)
//! decides them on its one span. A run's end at an inner knot is inside the curve: the speed
//! read there, from the run's side, is a least of the curve where it falls towards the knot,
//! and one below the tolerance fails test 12 (the pin's search finds it as a solution on that
//! span; only solutions at the curve's own ends are passed over).
//!
//! **Zero-speed tangent ends** (the pin's WR-668, `is_zero_speed_tangent_end` and
//! `zero_speed_radius_stretch`). An edge ending where its faces are tangent may stop there:
//! its last two control points coincide by construction, and its radius of curvature grows
//! from 0 as `rate |t - t_end|`, `rate = 2 |C''|³ / |C'' × C'''|`. The caller says which ends
//! are vertices of the curve's edge at which its faces are tangent ([`ShapeCheck`]'s
//! `ends`, [`EndSupport::FacesTangent`]); at such an end with coincident end control points and a second derivative
//! that does not vanish, test 3 (4) is passed over, and test 14 is not read over the stretch
//! where that growth puts the radius below the tolerance (`tol / rate`, kept only where the
//! radius at its far end is within half the tolerance of it, as the pin; where it is not
//! kept, the radius below the tolerance at the stop fails test 14, as the pin's solution
//! there does). Past the stretch the radius is still climbing through the tolerance: as far
//! again from the end is passed with it, and from there out it is proved at least the
//! tolerance on pieces growing geometrically from the end, until a piece is not
//! ([`ShapeCheck::cleared`]); the property search reads the rest. A regular curve
//! reparametrised to stop at the end (`C = G o h`, `h'(end) = 0`, as a kinked concave
//! N x N fill's rib edges, row `PF2421`) has `C'' x C''' = 0` there, so no such growth: its
//! radius tends to `G`'s, `3 |C''|^3 / |C'' x C''''|` (ruling 12-09), which, read enclosed
//! above the tolerance, is cleared the same way. Where the stored numbers are such a stop
//! exactly ([`ShapeCheck::stops_straight`]) it is cleared from the end itself. Where they only
//! round to one (the turn left there within the pin's zero, or within the rounding of the
//! control points by the curve's degree, size, place and weights, row `PF9038`) it is cleared
//! from twice the stretch the end's own rounding stands for
//! ([`ShapeCheck::limit_start`]), and test 14 is left undecided at the end, since nothing is
//! proved of that stretch (row `PF6654`); below the tolerance, test 14 fails at the end. The pin passes over only
//! the solutions within the stretch: a least of its sampled search in the second stretch
//! fails there and passes here. The pin's test 4 reads the start
//! pair's values (an upstream slip; a curve whose last two points coincide fails test 14 at
//! any tolerance away from a tangent end, `bug:curve-check-end-pair-reads-start-pair`); here
//! it reads the end pair, with the same tangent-end rule as test 3.
//!
//! **Zero-speed ends of a planar outline** (solidcore after tangency-labs/solidcraft#26442,
//! later than the pin: [`EndSupport::BoundsPlane`]). A font draws a letter with cubics whose
//! handle on a shared point is collapsed: the curve stops there, `P + 3u^2 a + u^3 b` near
//! it, its tangent the limit `a` and its radius growing from 0 as `u`, which no regular
//! curve through the same points does. The exact outline is the planar face's boundary, so
//! at a vertex of an edge that bounds a planar face (not where planes alone meet, whose
//! edge is a line) such an end is accepted whatever the angle between the faces, but only
//! on proof, never a threshold: the end leg is zero exactly and the next leg is not
//! (`C' = 0` and the limit tangent is that leg), and the radius is proved to grow at least
//! as `tol u / from` over the whole passed stretch ([`ShapeCheck::grows`], the solidcore
//! fix's `stretch_clears`), so a turn of the curve's own there is still found. Past it the
//! radius is cleared as at a tangent end. A pair that coincides only within the pin's zero
//! there is still a finding.
//!
//! **Basis.** Every reading is an interval enclosure, every search the certified property
//! search: nothing is sampled. The pin reads tests 12 and 14 from its sampled
//! `GlobalPropertyAnalysis`; a test the enclosures cannot settle answers
//! [`ShapeVerdict::Undecided`] with the reason, never a guess. The size behind the tolerance
//! is the diagonal of the pin's `CalculateBoundingBox`: the control points' box, or for one
//! span of degree 2 or 3 the box of its two halves' control points (as
//! [`check_cubic`](crate::check_cubic)). The pin's line case there (a straight one-span
//! curve boxed by its end points) is not ported, as in `check_cubic`: it differs only where
//! such a span runs past its ends, which a quadratic or cubic the pin takes for a line cannot
//! (it is linear in its parameter), and a quartic or higher can, the pin's box then not
//! holding it (`bug:line-bezier-box-from-its-ends`). The stretch of a tangent end is the pin's
//! floating-point reading (a place to stop looking, not a certificate): its owed proof is the
//! trims' `Owed::TrimShape` one.

use std::sync::Arc;

use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Decision, DecisionSite, Licence, Proofs};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve, bezier};

use crate::cubic::{Undecided, dot, point_sized, polygon_box, within, within_strict};
use crate::property::{charge_units, enclosure_units};
use crate::{Curve, Property, PropertyError, Zero};

/// The most pieces [`Run::enclosed_clears`] cuts one knot span into (the pin's
/// `ENCLOSED_PIECES`).
const ENCLOSED_PIECES: usize = 8;

mod bounds;
mod minimum;
pub(crate) use minimum::Named;
mod beside;
mod sampled;

/// What a scan answers: the verdict with the failures passed over, or the search's error.
type Scanned = Result<(ShapeVerdict, Vec<(ShapeTest, f64)>), PropertyError>;

/// The caller's answer about a proved failure ([`ShapeCheck::run_passing_in`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pass {
    /// It is a failure.
    No,
    /// It is passed over, and with it the rest of the test's run that the search has not read
    /// (the test reports one failure a run).
    Run,
    /// What test 14 reads between these two parameters is passed over; the search goes on on
    /// either side of them. The place asked about lies between them. For any other test as
    /// [`Pass::Run`].
    Stretch([f64; 2]),
}

/// The caller's question of a proved failure, its own work charged to the scan's budget; an error
/// ends the scan.
pub type AskPass<'a> = dyn FnMut(ShapeTest, f64, &mut Budget) -> Result<Pass, PropertyError> + 'a;

/// Why a scan ends at a failure: the answer, or the caller's question cut off.
enum Ended {
    Verdict(ShapeVerdict),
    Halted(PropertyError),
}

impl Ended {
    fn answer(self) -> Result<ShapeVerdict, PropertyError> {
        match self {
            Self::Verdict(v) => Ok(v),
            Self::Halted(e) => Err(e),
        }
    }
}

/// A scan's inputs, the fork's state ([`ShapeCheck::scan_in`]): made for the call.
struct Io<'a> {
    /// Every failure is pushed here, where listed ([`ShapeCheck::failures`]).
    all: Option<&'a mut Vec<(ShapeTest, f64)>>,
    /// The caller's pass ([`ShapeCheck::run_passing`]).
    pass: &'a mut AskPass<'a>,
    /// The budget.
    budget: &'a mut Budget,
    /// The stop.
    stop: &'a Stop,
    /// What test 14 reads its radius against.
    radius: RadiusRule,
}

/// What test 14 reads a radius of curvature against.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RadiusRule {
    /// The check's tolerance, [`bounded_radius_tol`] (the pin's `assert_valid`, row PF4510).
    Check,
    /// The full check proves test 14 on the exact conic over the used interval.
    Conic,
    /// The speed's tolerance, the control box over the parameter length (the pin's
    /// `bounded_scale`): the threshold of the pin's `split_sharp_ends` (`small_radius` and
    /// `cut_sharp_end`), row PF4556, with no degenerate gate (the pin's `small_radius` has
    /// none; `cut_sharp_end` stops at the zone). A piece cut off at a sharp end keeps its radius while
    /// this tends to a ten-thousandth of the speed there, so only a turn sharp against the
    /// whole curve's speed is cut off; against [`bounded_radius_tol`] a short enough piece
    /// round any tip would pass.
    Splitter,
}

/// The parts of a curve's average speed below which tests 12 and 14 read it slow or tight: the
/// pin's `bounded_scale` tolerance is the control box's diagonal over the parameter length over
/// this.
pub const BOUNDED_SCALE_PARTS: f64 = 10_000.0;

/// Test 14's radius tolerance for a curve whose control box has diagonal `size` over a
/// parameter length `len`: the box over at most one parameter unit, over
/// [`BOUNDED_SCALE_PARTS`] (the pin's `bounded_radius_tol`, row PF4510). A radius is a length,
/// so a parameter length below 1 does not raise it as it raises test 12's speed tolerance.
#[must_use]
pub fn bounded_radius_tol(size: f64, len: f64) -> f64 {
    (size / len.max(1.0)) / BOUNDED_SCALE_PARTS
}

/// Cosine of the pin's `SM_CONTINUITY_ANGLE` (one degree), as `AssertValid` writes it.
pub const COSINE_TOL: f64 = 0.999_847_695_156_391_3;

/// Test 15's zone ([`ShapeTest::InnerPoles`], the pin's `HasInternalPole`): a span whose
/// control points all lie within it of the first is an inner pole, and a curve no wider than
/// it is not tested for one. A tenth of the default zone, as the pin's `AssertValid` reads it.
/// Writers that cut a curve next to a vertex read it too, so that a span they write is not
/// one the check fails.
pub const INNER_POLE_ZONE: f64 = ZONE_DEFAULT / 10.0;

/// A test of the curve check on a NURBS curve ([`ShapeCheck::run`]), with the pin's
/// `AssertValid` number.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ShapeTest {
    /// Test 1: an end knot is not held `degree + 1` times (the knot vector is not clamped).
    EndKnots,
    /// Test 3: the first two control points coincide.
    StartPoles,
    /// Test 4: the last two control points coincide.
    EndPoles,
    /// Test 6: the first derivative vanishes on a side of an inner knot held `degree` times.
    NoTangent,
    /// Test 8: the tangent turns more than one degree at an inner knot held `degree` times.
    Kink,
    /// Test 12: the speed has a local least below the tolerance inside the curve.
    Speed,
    /// Test 14: the radius of curvature falls below the tolerance.
    Radius,
    /// Test 15: a span's control points all coincide.
    InnerPoles,
}

impl ShapeTest {
    /// The pin's `AssertValid` test number (a curve in space).
    #[must_use]
    pub const fn pin_test(self) -> u8 {
        match self {
            Self::EndKnots => 1,
            Self::StartPoles => 3,
            Self::EndPoles => 4,
            Self::NoTangent => 6,
            Self::Kink => 8,
            Self::Speed => 12,
            Self::Radius => 14,
            Self::InnerPoles => 15,
        }
    }
}

/// The check's verdict ([`ShapeCheck::run`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ShapeVerdict {
    /// Every test is proved to pass.
    Passes,
    /// A test is proved to fail (the first found), near the parameter `at`.
    Fails {
        /// The test.
        test: ShapeTest,
        /// Where (the curve's start for a test of the whole curve).
        at: f64,
    },
    /// No test is proved to fail, and this one (the first such) could not decide.
    Undecided {
        /// The test.
        test: ShapeTest,
        /// Why.
        why: Undecided,
    },
}

/// What a curve's edge says of one end of the curve ([`ShapeCheck::ends`], the pin's
/// `EdgeEnds`): whether a zero-speed end may stop there (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EndSupport {
    /// Not a vertex of the edge, or a vertex where neither rule below holds: a zero-speed end
    /// there fails tests 3 (4) and 14.
    Free,
    /// A vertex of the edge at which the edge's faces are tangent (the pin's
    /// `EdgeEnds::faces_tangent`, WR-668).
    FacesTangent,
    /// A vertex of an edge that bounds a planar face and is not where two or more planes alone
    /// meet (the pin's `EdgeEnds::bounds_plane`, solidcore after tangency-labs/solidcraft#26442):
    /// a planar outline drawn with a cubic whose handle on the end point is collapsed, as fonts
    /// draw letters. Held to the exact rule (module docs).
    BoundsPlane,
}

/// The curve check on a NURBS curve in space (module docs).
#[derive(Clone, Debug)]
pub struct ShapeCheck {
    /// The curve.
    pub curve: Arc<NurbsCurve<3>>,
    /// For the start (`[0]`) and the end (`[1]`): what the curve's edge says of it (the pin's
    /// `EdgeEnds`). `[EndSupport::Free; 2]` for a curve on no edge.
    pub ends: [EndSupport; 2],
    /// The resolution: its intersection tolerance is the degenerate gate's.
    pub res: Resolution,
}

impl ShapeCheck {
    /// The inner ends of test 14's runs (knots held the degree times or more, where the
    /// curve may turn a corner and the check cuts it into runs) at which the run before ends
    /// proved below test 14's tolerance ([`bounded_radius_tol`], the check's), read from that
    /// run: its tight turn reaches its end. The certified check reports the run's failure
    /// where it starts, once a run; the cusp heal also cuts here, so no piece carries the
    /// turn past the run's end into the next run (row PF5700: the pin's sampled minimiser
    /// reads that end as the least, `shape_check/sampled.rs`'s objective from below). In
    /// order; none on a curve of one run.
    #[must_use]
    pub fn radius_run_ends(&self) -> Vec<f64> {
        let c = &*self.curve;
        let p = c.degree();
        let points: Vec<Point3> = c
            .points()
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect();
        let (lo, hi) = polygon_box(&points);
        let tol = bounded_radius_tol(box_diagonal(c, lo, hi), c.domain().length());
        let curve = Curve::Nurbs(Arc::clone(&self.curve));
        distinct_inner(c.knots())
            .copied()
            .filter(|&k| c.knot_vector().multiplicity(k) >= p)
            .filter(|&k| {
                let (d1, d2) = derivs(&curve, k, Approach::Below);
                let turn = cross_ivl(d1, d2);
                let s = dot(d1, d1).sqrt();
                // radius below `tol`: `tol |C' x C''| > |C'|^3`, enclosed
                (Ivl::from(tol) * dot(turn, turn).sqrt() - s * s * s).lo > 0.0
            })
            .collect()
    }

    /// The tests (module docs), in the pin's order; the first proved failure is the answer,
    /// otherwise the first undecided test, otherwise [`ShapeVerdict::Passes`].
    ///
    /// # Errors
    ///
    /// The property searches' (the budget, one unit a piece looked at, and the stop).
    pub fn run(&self, budget: &mut Budget, stop: &Stop) -> Result<ShapeVerdict, PropertyError> {
        Ok(self
            .scan(None, &mut |_, _, _| Ok(Pass::No), budget, stop)?
            .0)
    }

    /// [`run`](Self::run), where `pass(test, at)` may pass over a proved failure: the reading
    /// goes on past it as though it had passed. For a caller that can prove a reading is the
    /// curve's definition rather than a defect (the body check's true knees, PF2147); asked
    /// only of a failure, so a curve that passes costs what [`run`](Self::run) costs. With
    /// the verdict, the failures passed over, each where the search puts it, as reading the
    /// runs in order does.
    ///
    /// `pass` is asked as a question, and may be asked of places not in that list: a run's
    /// readings prove a failure before its search (row PF4158), and one passed over there is
    /// read again where the search puts it.
    ///
    /// # Errors
    ///
    /// As [`run`](Self::run).
    pub fn run_passing(
        &self,
        pass: &mut dyn FnMut(ShapeTest, f64) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(ShapeVerdict, Vec<(ShapeTest, f64)>), PropertyError> {
        let mut pass = |test: ShapeTest, at: f64, _: &mut Budget| {
            Ok(if pass(test, at) { Pass::Run } else { Pass::No })
        };
        self.scan(None, &mut pass, budget, stop)
    }

    /// Every failure the tests prove, in the pin's order (`AssertValid` with a report list,
    /// which the pin's cusp heal reads for each test 14 parameter, `heal::curve_cusps`):
    /// where [`run`](Self::run) answers with the first, this goes on past each, so a test
    /// read run by run (12, 14) gives one failure per run, and a corner test one per knot.
    /// An unclamped knot vector (test 1) ends the reading, as the other tests then read
    /// nothing meaningful. Undecided tests are not listed. Costs what [`run`](Self::run)
    /// costs on a curve that passes.
    ///
    /// # Errors
    ///
    /// As [`run`](Self::run).
    pub fn failures(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(ShapeTest, f64)>, PropertyError> {
        let mut all = Vec::new();
        let _ = self.scan(Some(&mut all), &mut |_, _, _| Ok(Pass::No), budget, stop)?;
        Ok(all)
    }

    /// [`run_passing`](Self::run_passing) in the mode `proofs`: under [`Proofs::Prove`] and
    /// [`Proofs::Defer`] the certified tests; under [`Proofs::Sample`] tests 12 and 14 read as the pin
    /// reads them, from its sampled minimiser over the whole curve (row PF4439, the site
    /// [`DecisionSite::SampledCurveMinimum`]): each reports at most one failure, and an
    /// answer is a sample, not proved (`Owed::SampledCurveMinimum`, which the marked decision
    /// carries). The other tests are the certified ones in either mode.
    pub fn run_passing_in(
        &self,
        proofs: Proofs,
        pass: &mut AskPass<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Decision<Scanned> {
        self.scan_in(
            proofs,
            Io {
                all: None,
                pass,
                budget,
                stop,
                radius: RadiusRule::Check,
            },
        )
    }

    /// The other shape tests for a conic whose radius the full check reads
    /// separately over the used interval. The sampled mode still marks test 12.
    /// `pass` is asked as in [`run_passing_in`](Self::run_passing_in), never of test 14.
    pub fn run_except_radius_in(
        &self,
        proofs: Proofs,
        pass: &mut AskPass<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Decision<Scanned> {
        self.scan_in(
            proofs,
            Io {
                all: None,
                pass,
                budget,
                stop,
                radius: RadiusRule::Conic,
            },
        )
    }

    /// [`failures`](Self::failures) in the mode `proofs`, as
    /// [`run_passing_in`](Self::run_passing_in): under [`Proofs::Sample`] tests 12 and 14 list
    /// one failure each at most, as the pin reports; under `Prove` one a run.
    pub fn failures_in(
        &self,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Decision<Result<Vec<(ShapeTest, f64)>, PropertyError>> {
        let mut all = Vec::new();
        let scanned = self.scan_in(
            proofs,
            Io {
                all: Some(&mut all),
                pass: &mut |_, _, _| Ok(Pass::No),
                budget,
                stop,
                radius: RadiusRule::Check,
            },
        );
        scanned.map(|r| r.map(|_| all))
    }

    /// The site's one fork (module docs): the certified scan, or the sampled one.
    fn scan_in(&self, proofs: Proofs, mut io: Io<'_>) -> Decision<Scanned> {
        proofs
            .fork_decision(
                DecisionSite::SampledCurveMinimum,
                &mut io,
                (),
                |io, ()| Ok::<_, core::convert::Infallible>(self.scan_with(io, None)),
                |io, licence, ()| sampled::scan(licence, self, io),
            )
            .unwrap_or_else(|never| match never {})
    }

    /// [`run`](Self::run), or with `all` every failure pushed there and the reading carried
    /// on past it ([`failures`](Self::failures)); with the failures `pass` passed over.
    fn scan(
        &self,
        all: Option<&mut Vec<(ShapeTest, f64)>>,
        pass: &mut AskPass<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Scanned {
        self.scan_rule(all, pass, budget, stop, RadiusRule::Check)
    }

    /// [`scan`](Self::scan) with test 14 read against `radius`.
    fn scan_rule(
        &self,
        all: Option<&mut Vec<(ShapeTest, f64)>>,
        pass: &mut AskPass<'_>,
        budget: &mut Budget,
        stop: &Stop,
        radius: RadiusRule,
    ) -> Scanned {
        self.scan_with(
            &mut Io {
                all,
                pass,
                budget,
                stop,
                radius,
            },
            None,
        )
    }

    /// [`run`](Self::run) with test 14 read against `radius` (certified).
    pub(crate) fn run_rule(
        &self,
        radius: RadiusRule,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<ShapeVerdict, PropertyError> {
        Ok(self
            .scan_rule(None, &mut |_, _, _| Ok(Pass::No), budget, stop, radius)?
            .0)
    }

    /// [`failures`](Self::failures) with test 14 read against `radius` (certified).
    pub(crate) fn failures_rule(
        &self,
        radius: RadiusRule,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(ShapeTest, f64)>, PropertyError> {
        let mut all = Vec::new();
        let _ = self.scan_rule(
            Some(&mut all),
            &mut |_, _, _| Ok(Pass::No),
            budget,
            stop,
            radius,
        )?;
        Ok(all)
    }

    /// [`scan`](Self::scan) on `io`; with a licence, tests 12 and 14 by the pin's sampled
    /// minimiser (the fork's sampled arm, [`sampled::tests_12_14`]).
    fn scan_with(&self, io: &mut Io<'_>, sample: Option<&Licence<'_>>) -> Scanned {
        let mut passed = Vec::new();
        let verdict = self.scan_passing(
            io.all.as_deref_mut(),
            &mut *io.pass,
            &mut passed,
            &mut *io.budget,
            io.stop,
            sample,
            io.radius,
        )?;
        Ok((verdict, passed))
    }

    /// [`scan`](Self::scan), the failures passed over pushed to `passed`; tests 12 and 14 by
    /// the sampled minimiser with `sample`'s licence; test 14 against `radius`.
    #[allow(clippy::too_many_arguments)]
    fn scan_passing(
        &self,
        mut all: Option<&mut Vec<(ShapeTest, f64)>>,
        pass: &mut AskPass<'_>,
        passed: &mut Vec<(ShapeTest, f64)>,
        budget: &mut Budget,
        stop: &Stop,
        sample: Option<&Licence<'_>>,
        radius: RadiusRule,
    ) -> Result<ShapeVerdict, PropertyError> {
        // only the first failure is asked for: a run's readings may answer before its searches
        let first_only = all.is_none();
        // `Err(verdict)` to answer with; `Ok` when `all` takes the failure, or `pass` passes
        // over it, and reading goes on; one passed over is listed in `passed` when `kept` (not a
        // run's reading, which its search reads again)
        // `Ok` with the stretch `pass` passed over, where it named one
        let mut fail = |test: ShapeTest, at: f64, kept: bool, budget: &mut Budget| {
            let answer = pass(test, at, budget).map_err(Ended::Halted)?;
            if answer != Pass::No {
                if kept {
                    passed.push((test, at));
                }
                return Ok(match answer {
                    Pass::Stretch(over) if test == ShapeTest::Radius => Some(over),
                    _ => None,
                });
            }
            match all.as_deref_mut() {
                Some(list) => {
                    list.push((test, at));
                    Ok(None)
                }
                None => Err(Ended::Verdict(ShapeVerdict::Fails { test, at })),
            }
        };
        let c = &*self.curve;
        let domain = c.domain();
        let (lo_t, hi_t) = (domain.min(), domain.max());
        if !c.knot_vector().is_clamped() {
            let at = lo_t;
            return match fail(ShapeTest::EndKnots, at, true, budget) {
                Err(v) => v.answer(),
                Ok(_) => Ok(ShapeVerdict::Fails {
                    test: ShapeTest::EndKnots,
                    at,
                }),
            };
        }
        let mut points: Vec<Point3> = Vec::new();
        let (mut lo, mut hi) = polygon_box(&[]);
        for block in c.points().chunks(BLOCK) {
            charge_units(budget, stop, u64::from(block.len() == BLOCK))?;
            let from = points.len();
            points.extend(block.iter().map(|&[x, y, z]| Point3::new(x, y, z)));
            let (l, h) = polygon_box(points.get(from..).unwrap_or_default());
            (lo, hi) = (polygon_box(&[lo, l]).0, polygon_box(&[hi, h]).1);
        }
        let mut first_undecided: Option<(ShapeTest, Undecided)> = None;
        let mut note = |test: ShapeTest, why: Undecided| {
            first_undecided.get_or_insert((test, why));
        };
        // The splitter has no degenerate gate (row PF4556): the pin's `small_radius` reads the
        // radius of a piece however small, and its `cut_sharp_end` stops below the zone.
        let degenerate =
            radius != RadiusRule::Splitter && point_sized(lo, hi, self.res.xsect().mm());
        if !degenerate {
            let curve = Curve::Nurbs(Arc::clone(&self.curve));
            let stops = [
                self.zero_speed_end(&points, 0),
                self.zero_speed_end(&points, 1),
            ];
            // Tests 3 and 4.
            let n = points.len();
            for (test, end, next, at, stopped) in [
                (ShapeTest::StartPoles, 0, 1, lo_t, stops[0]),
                (ShapeTest::EndPoles, n - 1, n - 2, hi_t, stops[1]),
            ] {
                let (Some(&e), Some(&x)) = (points.get(end), points.get(next)) else {
                    continue;
                };
                if stopped {
                    continue;
                }
                match within(e, x, EFF_ZERO * (1.0 + e.max_dimension())) {
                    Some(true) => {
                        if let Err(v) = fail(test, at, true, budget) {
                            return v.answer();
                        }
                    }
                    Some(false) => {}
                    None => note(test, Undecided::AtThreshold),
                }
            }

            // Tests 6 and 8 at the corners, which also cut the curve into runs.
            let mut cuts = vec![lo_t];
            // the distinct inner knots, by the same walk
            let mut breaks = Breaks::default();
            for (k, corner) in inner_knots(&curve) {
                breaks.at.push(k);
                charge_units(
                    budget,
                    stop,
                    u64::from(breaks.at.len().is_multiple_of(BLOCK)),
                )?;
                let Some(verdict) = corner else { continue };
                cuts.push(k);
                if cuts.len().is_multiple_of(RUNS) {
                    charge_units(budget, stop, RUNS as u64)?;
                }
                match verdict {
                    Corner::Smooth => {}
                    Corner::Fails(test) => {
                        if let Err(v) = fail(test, k, true, budget) {
                            return v.answer();
                        }
                    }
                    Corner::Undecided(test) => note(test, Undecided::Touch { at: k }),
                }
            }
            cuts.push(hi_t);

            // Tests 12 and 14, run by run.
            let size = box_diagonal(c, lo, hi);
            let tol = (size / domain.length()) / BOUNDED_SCALE_PARTS;
            // Row PF4510: a radius is a length, so test 14's tolerance is the box over at most
            // one parameter unit (the pin's `bounded_radius_tol`): a short parameter span raises
            // the speed's tolerance, not the radius's.
            // The splitter (row PF4556) reads the speed's tolerance, as the pin's
            // `split_sharp_ends`.
            let radius_tol = match radius {
                RadiusRule::Check | RadiusRule::Conic => bounded_radius_tol(size, domain.length()),
                RadiusRule::Splitter => tol,
            };
            if let Some(licence) = sample {
                let tests = sampled::Tests {
                    conic: radius == RadiusRule::Conic,
                    tol,
                    radius_tol,
                    size,
                    stops,
                    breaks: &breaks,
                    every: !first_only,
                };
                if let Some(v) =
                    sampled::tests_12_14(licence, self, &tests, &mut fail, &mut note, budget, stop)?
                {
                    return Ok(v);
                }
            } else {
                let edge = EFF_ZERO * (1.0 + domain.length());
                // Row PF4158: every run's readings before any search ([`Run::read_slow`],
                // [`Run::read_tight`]), when only the first failure is asked for: a failure they
                // prove answers at once. One `pass` passes over (a true knee) is left to the run's
                // search, read in order below, so it is passed over where the search puts it, as
                // before. On a defective edge the search of one run of near cusps could run for
                // minutes before the run whose reading fails it is reached.
                let mut reads = vec![(None, None); cuts.len()];
                if first_only {
                    for (i, (w, read)) in cuts.windows(2).zip(reads.iter_mut()).enumerate() {
                        let [a, b] = *w else { continue };
                        if (i + 1).is_multiple_of(RUNS) {
                            charge_units(budget, stop, RUNS as u64)?;
                        }
                        if a >= b {
                            continue;
                        }
                        let run = Run {
                            curve: &curve,
                            a,
                            b,
                            inner: [a > lo_t, b < hi_t],
                            edge,
                        };
                        let stopped = (a == lo_t && stops[0]) || (b == hi_t && stops[1]);
                        *read = (
                            run.read_slow(tol),
                            (!stopped && radius != RadiusRule::Conic)
                                .then(|| run.read_tight(radius_tol, &breaks))
                                .flatten(),
                        );
                        for (test, at) in [(ShapeTest::Speed, read.0), (ShapeTest::Radius, read.1)]
                        {
                            if let Some(at) = at
                                && let Err(v) = fail(test, at, false, budget)
                            {
                                return v.answer();
                            }
                        }
                    }
                }
                // Preserve the first readings and any answer asked of a
                // crossing. Only a proof over *every* active span can
                // finish all remaining speed and radius searches at once.
                if first_only
                    && radius == RadiusRule::Check
                    && !stops.contains(&true)
                    && reads.iter().all(|&(s, r)| s.is_none() && r.is_none())
                    && bounds::clear(&curve, tol, radius_tol, budget, stop)
                {
                    reads.clear();
                }
                for (w, &(read_slow, read_tight)) in cuts.windows(2).zip(&reads) {
                    let [a, b] = *w else { continue };
                    if a >= b {
                        continue;
                    }
                    let run = Run {
                        curve: &curve,
                        a,
                        b,
                        inner: [a > lo_t, b < hi_t],
                        edge,
                    };
                    // The pin's screen first (`enclosed_bounds`, solidcraft#11574): a run whose
                    // speed and radius are proved past their tolerances piece by piece needs
                    // neither search.
                    // Not at a stopped end, whose stretch the radius test reads.
                    let stopped_end = (a == lo_t && stops[0]) || (b == hi_t && stops[1]);
                    if !stopped_end
                        && run.enclosed_clears(&breaks, tol, radius_tol, budget, stop)?
                    {
                        continue;
                    }
                    let mut slow_at = None;
                    match run.speed_test(tol, size, &breaks, budget, stop)? {
                        None => {}
                        Some(Verdict::Fails(at)) => {
                            if let Err(v) = fail(ShapeTest::Speed, at, true, budget) {
                                return v.answer();
                            }
                            slow_at = Some(at);
                        }
                        Some(Verdict::Undecided(why)) => note(ShapeTest::Speed, why),
                    }
                    // Row PF4158: a failure the run's readings prove (passed over above) where the
                    // search does not take it
                    if slow_at.is_none()
                        && let Some(at) = read_slow
                    {
                        if let Err(v) = fail(ShapeTest::Speed, at, true, budget) {
                            return v.answer();
                        }
                        slow_at = Some(at);
                    }
                    if radius == RadiusRule::Conic {
                        continue;
                    }
                    let mut skip = [None; 2];
                    let mut bent = false;
                    for (end, at, here) in [(0, lo_t, a == lo_t), (1, hi_t, b == hi_t)] {
                        if !here || !stops.get(end).copied().unwrap_or(false) {
                            continue;
                        }
                        // a straight stop in the stored numbers is a regular curve slowed: its
                        // radius is proved from the end itself, or its limit is below the
                        // tolerance, or neither is settled
                        if self.stops_straight(end) {
                            let cleared = self.proved_from_stop(end, radius_tol, budget, stop)?;
                            if cleared.is_some() {
                                if let Some(slot) = skip.get_mut(end) {
                                    *slot = cleared;
                                }
                            } else if self.tight_stop(end, radius_tol) {
                                if let Err(v) = fail(ShapeTest::Radius, at, true, budget) {
                                    return v.answer();
                                }
                            } else {
                                note(ShapeTest::Radius, Undecided::Touch { at });
                            }
                            continue;
                        }
                        // the radius vanishes at a stopped end (`C''` does not); where it does not
                        // grow as the stretch reads, it is below the tolerance there
                        let stretch = self
                            .stretch(end, radius_tol)
                            .map(|(s, local)| (2.0 * s, local));
                        // an end that only rounds to a straight stop: [`ShapeCheck::limit_start`]
                        // reads the radius from a little way in and proves nothing before that,
                        // where a real tight turn can lie, so the end stays open (row `PF6654`)
                        let from = if stretch.is_some() {
                            stretch
                        } else {
                            let read = self.limit_start(end, radius_tol);
                            if let Some((from, local)) = &read {
                                // the doubt is the end's alone: a bend of the curve's own in
                                // the piece passed over is a finding (row `PF9038`)
                                let bend = self.bends_beside(
                                    local, end, *from, radius_tol, None, budget, stop,
                                )?;
                                if let Some(t) = bend {
                                    if let Err(v) = fail(ShapeTest::Radius, t, true, budget) {
                                        return v.answer();
                                    }
                                    bent = true;
                                }
                                note(ShapeTest::Radius, Undecided::Touch { at });
                            }
                            read
                        };
                        // a planar end's passed stretch is proved to hold no turn of its own
                        // ([`ShapeCheck::grows`]); a tangent end's is the pin's reading, as it was
                        let from = match (from, self.ends.get(end)) {
                            (Some((from, local)), Some(EndSupport::BoundsPlane)) => {
                                Self::grows(&local, end, from, radius_tol, budget, stop)?
                                    .then_some((from, local))
                            }
                            (from, _) => from,
                        };
                        match from {
                            Some((from, local)) => {
                                let cleared = Self::cleared(
                                    &local,
                                    end,
                                    from,
                                    (at, b - a),
                                    radius_tol,
                                    budget,
                                    stop,
                                )?;
                                if let Some(slot) = skip.get_mut(end) {
                                    *slot = Some(cleared);
                                }
                            }
                            None => {
                                if let Err(v) = fail(ShapeTest::Radius, at, true, budget) {
                                    return v.answer();
                                }
                            }
                        }
                    }
                    // the run's one failure of test 14 is told
                    if bent {
                        continue;
                    }
                    match run.radius_test(radius_tol, skip, slow_at, budget, stop)? {
                        None => {}
                        Some(Verdict::Fails(at)) => {
                            let stretch = match fail(ShapeTest::Radius, at, true, budget) {
                                Ok(stretch) => stretch,
                                Err(v) => return v.answer(),
                            };
                            // a stretch passed over leaves both its sides to be read (row PF11407)
                            let from = a + skip[0].unwrap_or(0.0);
                            let to = b - skip[1].unwrap_or(0.0);
                            let mut left = Vec::new();
                            left.extend(stretch.map(|s| (from, to, s)));
                            while let Some((x, y, s)) = left.pop() {
                                for (a, b) in [(x, y.min(s[0])), (x.max(s[1]), y)] {
                                    if a >= b {
                                        continue;
                                    }
                                    let side = Run {
                                        curve: &curve,
                                        a,
                                        b,
                                        inner: [a > lo_t, b < hi_t],
                                        edge,
                                    };
                                    match side
                                        .radius_test(radius_tol, [None; 2], None, budget, stop)?
                                    {
                                        None => {}
                                        Some(Verdict::Fails(at)) => {
                                            match fail(ShapeTest::Radius, at, true, budget) {
                                                Ok(over) => left.extend(over.map(|s| (a, b, s))),
                                                Err(v) => return v.answer(),
                                            }
                                        }
                                        Some(Verdict::Undecided(why)) => {
                                            note(ShapeTest::Radius, why);
                                        }
                                    }
                                }
                            }
                            continue;
                        }
                        Some(Verdict::Undecided(why)) => note(ShapeTest::Radius, why),
                    }
                    // Row PF4158: as test 12's
                    if let Some(at) = read_tight
                        && let Err(v) = fail(ShapeTest::Radius, at, true, budget)
                    {
                        return v.answer();
                    }
                }
            }
        }

        // Test 15, unless the curve is degenerate at its tolerance.
        let pole_tol = INNER_POLE_ZONE;
        if !point_sized(lo, hi, pole_tol) {
            match inner_pole(c, &points, pole_tol, budget, stop)? {
                Pole::At(at) => {
                    if let Err(v) = fail(ShapeTest::InnerPoles, at, true, budget) {
                        return v.answer();
                    }
                }
                Pole::Clear => {}
                Pole::Undecided => note(ShapeTest::InnerPoles, Undecided::AtThreshold),
            }
        }

        Ok(match first_undecided {
            None => ShapeVerdict::Passes,
            Some((test, why)) => ShapeVerdict::Undecided { test, why },
        })
    }

    /// Whether end `end` (0: start, 1: end) is a zero-speed end the curve may stop at (the
    /// pin's `is_zero_speed_tangent_end`, WR-668, and its planar case after
    /// tangency-labs/solidcraft#26442). At a [`EndSupport::FacesTangent`] end, as the pin: its
    /// two end control points within the scaled zero of the end, and the second derivative
    /// there longer than it. At an [`EndSupport::BoundsPlane`] end, exactly: the two end
    /// control points the same point (a zero leg, so `C' = 0` there exactly) and the next
    /// leg not (so `C''` is a positive multiple of it there and the limit tangent is that
    /// leg's direction, proved without a threshold); the pin's thresholds are not read.
    fn zero_speed_end(&self, points: &[Point3], end: usize) -> bool {
        let n = points.len();
        let support = self.ends.get(end).copied().unwrap_or(EndSupport::Free);
        if n < 3 || support == EndSupport::Free {
            return false;
        }
        let (i, j, k) = if end == 0 {
            (0, 1, 2)
        } else {
            (n - 1, n - 2, n - 3)
        };
        let (Some(&e), Some(&x), Some(&y)) = (points.get(i), points.get(j), points.get(k)) else {
            return false;
        };
        if support == EndSupport::BoundsPlane {
            return e == x && x != y;
        }
        let zero = EFF_ZERO * (1.0 + e.max_dimension());
        if e.distance(x) > zero {
            return false;
        }
        let d = self.curve.domain();
        let (t, side) = if end == 0 {
            (d.min(), Approach::Above)
        } else {
            (d.max(), Approach::Below)
        };
        self.curve
            .derivs::<3>(t, side)
            .is_ok_and(|[_, _, d2]| norm(d2) > zero)
    }

    /// The stretch from end `end` over which the radius's growth from a zero-speed end keeps
    /// it below `tol` ([`zero_speed_stretch`] on the curve moved so the end's control point
    /// is the origin, #17744), with that moved curve; `None` where the radius does not grow
    /// so.
    fn stretch(&self, end: usize, tol: f64) -> Option<(f64, Curve)> {
        let local = self.moved(end)?;
        zero_speed_stretch(&local, end, tol).map(|s| (s, Curve::Nurbs(Arc::new(local))))
    }

    /// The curve moved so that its control point at end `end` is the origin (#17744).
    fn moved(&self, end: usize) -> Option<NurbsCurve<3>> {
        let c = &*self.curve;
        let pts = c.points();
        let o = if end == 0 { pts.first()? } else { pts.last()? };
        let moved: Vec<[f64; 3]> = pts
            .iter()
            .map(|p| [p[0] - o[0], p[1] - o[1], p[2] - o[2]])
            .collect();
        NurbsCurve::new(
            c.knot_vector().clone(),
            moved,
            c.weights().map(<[f64]>::to_vec),
        )
        .ok()
    }

    /// Where the radius's certified reading starts at the zero-speed end `end` of a curve
    /// whose radius has a finite limit there (ruling 12-09, row `PF2421`), with the curve
    /// moved to the end: a regular curve reparametrised to stop there (`C = G o h`,
    /// `h' = 0`), as a kinked concave N x N fill's rib edges leave `fa` and `fb`. Its `C''`
    /// and `C'''` are both along `G'`, so [`zero_speed_stretch`]'s growth does not apply
    /// (`C'' x C'''` within the pin's zero of it, or within what the rounding of the control
    /// points can make of it: [`rounds_to_straight`](crate::straight_stop::rounds_to_straight),
    /// row `PF9038`; a turn proved past both is the curve's own); its radius tends to `G`'s. Read on
    /// [`EndJet`]'s `A` (`C' = A / w^2`, the radius `|A|^3 / (w^2 |A x A'|)`), with `A = 0`
    /// at the end that limit is `3 |A'|^3 / (w^2 |A' x A'''|)` (for a polynomial curve
    /// `3 |C''|^3 / |C'' x C''''|`, `G`'s `|G'|^3 / |G' x G''|`), enclosed and kept only
    /// where it is above `tol`: otherwise the radius is below the tolerance at the end and
    /// test 14 fails there, as before.
    ///
    /// The reading starts twice the stretch the end's own rounding stands for, as
    /// [`zero_speed_stretch`]'s does: the pin's growth `tol w^2 |A' x A''| / (2 |A'|^3)` of
    /// the residual turn, or `(tol w^2 |A| |A'|)^(1/3) / |A'|` where the end's speed (within
    /// the scaled zero that made it a zero-speed end) would hold the radius below `tol`,
    /// whichever is longer; [`cleared`](Self::cleared) proves the radius from there. Only
    /// for an end already accepted as a tangent zero-speed end (the caller's) and a curve
    /// [`EndJet`] reads; `None` otherwise. The short piece before it is the same
    /// floating-point reading as the stretch's, owed the same proof (module docs).
    fn limit_start(&self, end: usize, tol: f64) -> Option<(f64, Curve)> {
        let local = self.moved(end)?;
        let d = local.domain();
        let (t, side) = if end == 0 {
            (d.min(), Approach::Above)
        } else {
            (d.max(), Approach::Below)
        };
        // the pin's reading of the turn: zero ([`zero_speed_stretch`]'s gate, under which no
        // growth is read), or no more than the control points' own rounding (row `PF9038`)
        let [_, _, d2, d3] = local.derivs::<4>(t, side).ok()?;
        let d2_len = norm(d2);
        if norm(cross(d2, d3)) > EFF_ZERO * d2_len * d2_len
            && !crate::straight_stop::rounds_to_straight(&self.curve, end)
        {
            return None;
        }
        let jet = EndJet::of(&local, end)?;
        let [a0, a1, a2, a3] = [0, 1, 2, 3].map(|k| jet.a.get(k).copied().unwrap_or(ZERO3));
        let w0 = jet.w.first().copied().unwrap_or_else(|| Ivl::from(1.0));
        let len = |v: Vec3<Ivl>| dot(v, v).sqrt();
        let (speed, bend) = (len(a0), len(a1));
        let cube = bend * bend * bend;
        let w2 = w0 * w0;
        // the limit 3 |A'|^3 / (w^2 |A' x A'''|) above tol
        let limit_clears =
            (Ivl::from(3.0) * cube - Ivl::from(tol) * w2 * len(cross_ivl(a1, a3))).lo > 0.0;
        if !limit_clears || bend.lo <= 0.0 {
            return None;
        }
        let turn = len(cross_ivl(a1, a2));
        let by_turn = (Ivl::from(tol) * w2 * turn / (Ivl::from(2.0) * cube)).hi;
        let by_speed = scx_num::fmath::cbrt((Ivl::from(tol) * w2 * speed * bend).hi) / bend.lo;
        // never past the first break: what lies beyond it is searched
        let from = (2.0 * by_turn.max(by_speed)).min(beside::first_span(&local, end));
        (from.is_finite() && from > 0.0 && 2.0 * by_turn.max(by_speed) < d.length())
            .then_some((from, Curve::Nurbs(Arc::new(local))))
    }

    /// Whether the stored numbers stop the curve at end `end` along a straight line
    /// ([`stops_straight`](crate::straight_stop::stops_straight), exact). [`EndJet`]'s `A` and
    /// `A' x A''` are then zero there exactly.
    fn stops_straight(&self, end: usize) -> bool {
        crate::straight_stop::stops_straight(&self.curve, end)
    }

    /// Whether the limit radius at the straight stop at end `end`
    /// ([`stops_straight`](Self::stops_straight)) is proved below `tol`: `3 |A'|^3 /
    /// (w^2 |A' x A'''|)` on [`EndJet`], as [`limit_start`](Self::limit_start) reads it.
    fn tight_stop(&self, end: usize, tol: f64) -> bool {
        let Some(jet) = EndJet::of(&self.curve, end) else {
            return false;
        };
        let [_, a1, _, a3, ..] = jet.a;
        let w = jet.w.first().copied().unwrap_or_else(|| Ivl::from(1.0));
        let len = |v: Vec3<Ivl>| dot(v, v).sqrt();
        let bend = len(a1);
        (Ivl::from(3.0) * bend * bend * bend - Ivl::from(tol) * w * w * len(cross_ivl(a1, a3))).hi
            < 0.0
    }

    /// How far from the straight stop at end `end` ([`stops_straight`](Self::stops_straight))
    /// the radius is proved at least `tol`, from the end itself out: nothing is passed over
    /// unproved. At most the first span. `None` where no first piece is proved (the limit radius
    /// is not above `tol`, or the enclosures are too wide to say) or [`EndJet`] does not read
    /// the curve.
    ///
    /// [`EndJet`] is read on the stored curve where it is, not moved to the end: `A = w P' -
    /// w' P` is the same for every origin, and moving the control points rounds them. On its
    /// [`Series`], `A(end)` and the first two terms of `v` are zero exactly (the second is half
    /// the end's `A' x A''`), so `A = u e(u)`, `A x A' = u^3 q(u)` and the radius is
    /// `|e|^3 / (w^2 |q|)`, read by interval Horner. The first piece starts at the end and is
    /// halved from the first span down until it is proved, at most [`GROWS_HALVINGS`] times;
    /// then pieces `1/16` longer than their distance from the end, as
    /// [`cleared`](Self::cleared)'s, until one is not proved. A unit of the budget each.
    fn proved_from_stop(
        &self,
        end: usize,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, PropertyError> {
        let c = &*self.curve;
        let Some(jet) = EndJet::of(c, end) else {
            return Ok(None);
        };
        let d = c.domain();
        let t_end = if end == 0 { d.min() } else { d.max() };
        let span = distinct_inner(c.knots())
            .map(|&k| (k - t_end).abs())
            .fold(d.length(), f64::min);
        let Series { e, v, omega, .. } = jet.series();
        let e = e.get(..jet.terms).unwrap_or(&e);
        let q = v.get(2..2 * jet.terms).unwrap_or(&[]);
        let mut proved = |x: f64, y: f64| -> Result<bool, PropertyError> {
            budget.charge(1).map_err(PropertyError::Exhausted)?;
            stop.check().map_err(|_| PropertyError::Stopped)?;
            let u = Ivl::new(x, y);
            let (ev, qv) = (horner(e, u), horner(q, u));
            let w = omega
                .iter()
                .rev()
                .fold(Ivl::from(0.0), |acc, &c| acc * u + c);
            let bend = Ivl::from(dot(ev, ev).sqrt().lo);
            let turn = Ivl::from(dot(qv, qv).sqrt().hi);
            let w_hi = Ivl::from(w.hi);
            Ok(bend.lo > 0.0
                && w.lo > 0.0
                && turn.hi.is_finite()
                && (bend * bend * bend - Ivl::from(tol) * w_hi * w_hi * turn).lo >= 0.0)
        };
        let mut x = span;
        let mut halvings = 0;
        while !proved(0.0, x)? {
            if halvings >= GROWS_HALVINGS {
                return Ok(None);
            }
            halvings += 1;
            x *= 0.5;
        }
        while x < span {
            let y = (x * (1.0 + 1.0 / 16.0)).min(span);
            if !proved(x, y)? {
                break;
            }
            x = y;
        }
        Ok(Some(x))
    }

    /// Whether the radius grows from the exactly stopped end `end` of `local` (the curve moved
    /// to the end, its end leg zero: [`EndSupport::BoundsPlane`]) at least as `tol u / from`
    /// over the whole passed stretch `0 <= u <= from` (`u` the distance from the end): the
    /// curve turns there only as its zero-speed end makes it, so a turn of its own inside the
    /// stretch is still found (the pin's `stretch_clears`, whose pieces ask `tol near /
    /// (2 stretch)`, the same bound at `from` twice the stretch). On [`EndJet`]'s Taylor
    /// polynomials: with `A(end) = 0` (exactly, by the zero leg) `|A| = u |e(u)|` and
    /// `|A x A'| = u^2 |v'(u)|` (`v`'s constant term vanishes exactly, module docs of
    /// [`cleared`](Self::cleared)), so the radius is `u |e|^3 / (w^2 |v'|)` and the bound
    /// holds on a piece where `from |e|^3 >= tol w^2 |v'|`, read by interval Horner over the
    /// piece, from 0 on: no threshold and no sliver left out. Pieces are halved where not
    /// proved, one unit of the budget each, within the pin's bounds ([`GROWS_PIECES`],
    /// [`GROWS_HALVINGS`]); `false` where a piece is not proved within them, or for a curve
    /// [`EndJet`] does not read.
    fn grows(
        local: &Curve,
        end: usize,
        from: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, PropertyError> {
        let Curve::Nurbs(n) = local else {
            return Ok(false);
        };
        let Some(jet) = EndJet::of(n, end) else {
            return Ok(false);
        };
        let series = jet.series();
        let terms = jet.terms;
        let v = series.v.get(1..2 * terms).unwrap_or(&[]);
        let e = series.e.get(..terms).unwrap_or(&series.e);
        let mut pieces = vec![(0.0, from, 0usize)];
        let mut read = 0usize;
        while let Some((a, b, depth)) = pieces.pop() {
            read += 1;
            if read > GROWS_PIECES {
                return Ok(false);
            }
            budget.charge(1).map_err(PropertyError::Exhausted)?;
            stop.check().map_err(|_| PropertyError::Stopped)?;
            let u = Ivl::new(a, b);
            let ev = horner(e, u);
            let vv = horner(v, u);
            let wv = series
                .omega
                .iter()
                .rev()
                .fold(Ivl::from(0.0), |acc, &c| acc * u + c);
            let bend = Ivl::from(dot(ev, ev).sqrt().lo);
            let turn = Ivl::from(dot(vv, vv).sqrt().hi);
            let w_hi = Ivl::from(wv.lo.abs().max(wv.hi.abs()));
            let proved = bend.lo > 0.0
                && wv.lo > 0.0
                && (Ivl::from(from) * bend * bend * bend - Ivl::from(tol) * w_hi * w_hi * turn).lo
                    >= 0.0;
            if proved {
                continue;
            }
            let m = 0.5 * (a + b);
            if depth >= GROWS_HALVINGS || !(a < m && m < b) {
                return Ok(false);
            }
            pieces.push((a, m, depth + 1));
            pieces.push((m, b, depth + 1));
        }
        Ok(true)
    }

    /// How far from the stopped end `end` the radius is passed: from `from` (twice the
    /// stretch: its growth, the pin's passed solutions and the climb through the tolerance,
    /// module docs; or [`limit_start`](Self::limit_start)'s), the radius proved at least `tol`
    /// piece by piece, each piece `1/16` longer than its distance from the end, out to the
    /// first inner knot (or `reach`). Stops at the first piece not proved.
    ///
    /// The property search cannot read the radius there: its enclosure of `tol κ - 1`
    /// divides by `|C'|³`, which falls as the cube of the distance to the stop, and the
    /// enclosure of `C' × C''` over a piece is as wide as the piece times `|C''|²` while the
    /// cross product itself is of the order of the distance squared (a cubic stopped at its
    /// start, stretch 1.6e-6: 2.7M pieces from 3.3e-6 on). Here the first span is read as
    /// Taylor polynomials at the end ([`EndJet`]: `C' = A / w^2`, `A = C'` and `w = 1` for a
    /// polynomial curve), on `local` (the curve moved to the end): with `u` the distance
    /// from the end, `A(u) = A(end) + u e(u)` and `A(u) × A'(u) = A(end) × A'(u) + u v(u)`,
    /// `v = e × A'` multiplied out as polynomials (its constant term `A' × A'` vanishes
    /// exactly, each pair of terms taken together), so the radius
    /// `|A|^3 / (w^2 |A × A'|)` is at least `tol` on a piece where
    /// `(u |e| - |A(end)|)³ >= tol w^2 (u |v| + |A(end)| |A'|)`, each read by interval Horner
    /// over the piece (the jet's enclosures at the end carry every rounding). At most
    /// `16 ln(reach / from) + 1` pieces, one unit of the budget each (and a poll of the
    /// stop). A curve [`EndJet`] does not read is not read so: its radius is searched from
    /// `from`.
    fn cleared(
        local: &Curve,
        end: usize,
        from: f64,
        (t_end, reach): (f64, f64),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, PropertyError> {
        let mut x = from;
        let Curve::Nurbs(n) = local else {
            return Ok(x.min(reach));
        };
        let Some(jet) = EndJet::of(n, end) else {
            return Ok(x.min(reach));
        };
        let terms = jet.terms;
        // the first span from the end
        let span = distinct_inner(n.knots())
            .map(|&k| (k - t_end).abs())
            .fold(reach, f64::min);
        let Series { e, f, v, omega } = jet.series();
        // |A(end)|: within the scaled zero, not always 0 (the end's two control points
        // coincide within it)
        let d0 = jet.a.first().copied().unwrap_or(ZERO3);
        let start = Ivl::from(dot(d0, d0).sqrt().hi);
        while x < span {
            budget.charge(1).map_err(PropertyError::Exhausted)?;
            stop.check().map_err(|_| PropertyError::Stopped)?;
            let y = (x * (1.0 + 1.0 / 16.0)).min(span);
            let u = Ivl::new(x, y);
            let ev = horner(e.get(..terms).unwrap_or(&e), u);
            let vv = horner(v.get(..2 * terms).unwrap_or(&v), u);
            let fv = horner(f.get(..terms).unwrap_or(&f), u);
            let wv = omega
                .iter()
                .rev()
                .fold(Ivl::from(0.0), |acc, &c| acc * u + c);
            let w_hi = Ivl::from(wv.lo.abs().max(wv.hi.abs()));
            let norm_hi = |v: Vec3<Ivl>| Ivl::from(dot(v, v).sqrt().hi);
            // |A| >= u |e| - |A(end)|, |A × A'| <= u |v| + |A(end)| |A'|
            let speed = u * Ivl::from(dot(ev, ev).sqrt().lo) - start;
            let least = Ivl::from(speed.lo);
            let most = (u * norm_hi(vv) + start * norm_hi(fv)) * w_hi * w_hi;
            let clears = speed.lo > 0.0
                && wv.lo > 0.0
                && most.hi.is_finite()
                && (least * least * least - Ivl::from(tol) * Ivl::from(most.hi)).lo >= 0.0;
            if !clears {
                break;
            }
            x = y;
        }
        Ok(x.min(reach))
    }
}

/// The zero vector in intervals.
const ZERO3: Vec3<Ivl> = Vec3 {
    x: Ivl::new(0.0, 0.0),
    y: Ivl::new(0.0, 0.0),
    z: Ivl::new(0.0, 0.0),
};

/// The Taylor data at a stopped end of a curve ([`ShapeCheck::cleared`]), along the
/// distance from the end (signs turned at the end `1`): `a[k]`, the `k`-th derivative of
/// `A = w P' - w' P` (`P` the weighted points' curve, `w` the weights', so
/// `C' = A / w^2`; `A = C'` for a polynomial curve), and `w[m]`, the weight's `m`-th
/// derivative (`[1]` for a polynomial curve). Both polynomials on the first span, so the
/// terms are their whole Taylor expansions there.
struct EndJet {
    a: [Vec3<Ivl>; TAYLOR_ORDER],
    w: Vec<Ivl>,
    /// The terms of `a` that can be other than 0 on the first span: `A`'s degree plus 1
    /// (a polynomial curve's degree; twice a rational one's less 1), at most
    /// [`TAYLOR_ORDER`] and at least 1.
    terms: usize,
}

impl EndJet {
    /// The jet of `n` at its end `end` (0: start, 1: end), enclosed; `None` for a curve whose
    /// `A` is of degree past the terms kept ([`TAYLOR_ORDER`]: a polynomial curve's degree,
    /// twice a rational one's).
    fn of(n: &NurbsCurve<3>, end: usize) -> Option<Self> {
        let p = n.degree();
        let d = n.domain();
        let (t, side) = if end == 0 {
            (d.min(), Approach::Above)
        } else {
            (d.max(), Approach::Below)
        };
        // along the distance from the end at `1`: the k-th derivative times (-1)^k
        let turn = |k: usize| Ivl::from(if end == 1 && k % 2 == 1 { -1.0 } else { 1.0 });
        let mut a = [ZERO3; TAYLOR_ORDER];
        let Some(weighted) = n.weighted_points() else {
            if p > TAYLOR_ORDER {
                return None;
            }
            let (_, c) = n.jet_over::<Ivl, TAYLOR_ORDER>(Ivl::from(t), side);
            for (k, (ak, ck)) in a.iter_mut().zip(c).enumerate() {
                let [x, y, z] = ck;
                *ak = scale(Vec3::new(x, y, z), turn(k + 1));
            }
            return Some(Self {
                a,
                w: vec![Ivl::from(1.0)],
                terms: p.max(1),
            });
        };
        if 2 * p > TAYLOR_ORDER {
            return None;
        }
        let weights = n.weights()?;
        let hom: Vec<[f64; 4]> = weighted
            .iter()
            .zip(weights)
            .map(|(q, &w)| [q[0], q[1], q[2], w])
            .collect();
        let h = NurbsCurve::<4>::new(n.knot_vector().clone(), hom, None).ok()?;
        let (h0, hd) = h.jet_over::<Ivl, TAYLOR_ORDER>(Ivl::from(t), side);
        // H^(m), m = 0..=TAYLOR_ORDER, along the distance
        let hm = |m: usize| -> [Ivl; 4] {
            let raw = if m == 0 {
                h0
            } else {
                hd.get(m - 1).copied().unwrap_or([Ivl::new(0.0, 0.0); 4])
            };
            raw.map(|c| c * turn(m))
        };
        let pv = |m: usize| {
            let [x, y, z, _] = hm(m);
            Vec3::new(x, y, z)
        };
        let wv = |m: usize| {
            let [_, _, _, w] = hm(m);
            w
        };
        // A^(k) = sum_j C(k, j) (w^(j) P^(k-j+1) - w^(j+1) P^(k-j))
        for (k, ak) in a.iter_mut().enumerate() {
            let mut sum = ZERO3;
            let mut binom = Ivl::from(1.0);
            for j in 0..=k {
                let term = add(
                    scale(pv(k - j + 1), wv(j)),
                    scale(pv(k - j), Ivl::from(-1.0) * wv(j + 1)),
                );
                sum = add(sum, scale(term, binom));
                binom = binom * Ivl::from((k - j) as f64) / Ivl::from((j + 1) as f64);
            }
            *ak = sum;
        }
        Some(Self {
            a,
            w: (0..=p).map(wv).collect(),
            terms: (2 * p).saturating_sub(1).max(1),
        })
    }
}

/// [`EndJet`]'s terms as the radius readings take them ([`ShapeCheck::cleared`],
/// [`ShapeCheck::grows`]), along the distance `u` from the end: `A(u) = A(end) + u e(u)`,
/// `A'(u) = f(u)`, `A(u) x A'(u) = A(end) x f(u) + u v(u)`, and the weight `w(u) = omega(u)`.
struct Series {
    /// `e_i = D[i+1] / (i+1)!`.
    e: [Vec3<Ivl>; TAYLOR_ORDER],
    /// `f_i = D[i+1] / i!`.
    f: [Vec3<Ivl>; TAYLOR_ORDER],
    /// `v = e x f` multiplied out, its constant term exactly 0.
    v: [Vec3<Ivl>; 2 * TAYLOR_ORDER],
    /// The weight's `w^(m) / m!`.
    omega: Vec<Ivl>,
}

impl EndJet {
    /// The jet's [`Series`].
    fn series(&self) -> Series {
        let (d, terms) = (&self.a, self.terms);
        let factorial = |n: usize| (1..=n).fold(Ivl::from(1.0), |acc, k| acc * Ivl::from(k as f64));
        // e_i = D[i+1] / (i+1)!, f_i = D[i+1] / i!, the weight's ω_m = w^(m) / m!
        let mut e = [ZERO3; TAYLOR_ORDER];
        let mut f = [ZERO3; TAYLOR_ORDER];
        // perf: only the terms `A` has (`terms`), not all TAYLOR_ORDER
        for i in 0..terms - 1 {
            let di = d.get(i + 1).copied().unwrap_or(ZERO3);
            if let Some(fi) = f.get_mut(i) {
                *fi = scale(di, Ivl::from(1.0) / factorial(i));
            }
            if let Some(ei) = e.get_mut(i) {
                *ei = scale(di, Ivl::from(1.0) / factorial(i + 1));
            }
        }
        let omega: Vec<Ivl> = self
            .w
            .iter()
            .enumerate()
            .map(|(m, &w)| w / factorial(m))
            .collect();
        // v_k = sum over i + j = k of e_i x f_j, each pair i < j taken together:
        // e_i x f_j + e_j x f_i = D[i+1] x D[j+1] (j - i) / ((i+1)! (j+1)!), and i = j is 0
        // (a vector crossed with itself, exactly: so `v`'s constant term and the residual
        // turn's are read without the width of an enclosure crossed with itself)
        let mut v = [ZERO3; 2 * TAYLOR_ORDER];
        for i in 0..terms - 1 {
            for j in i + 1..terms - 1 {
                let (Some(&di), Some(&dj)) = (d.get(i + 1), d.get(j + 1)) else {
                    continue;
                };
                let c = Ivl::from((j - i) as f64) / (factorial(i + 1) * factorial(j + 1));
                if let Some(vk) = v.get_mut(i + j) {
                    *vk = add(*vk, scale(cross_ivl(di, dj), c));
                }
            }
        }
        Series { e, f, v, omega }
    }
}

/// The most pieces [`ShapeCheck::grows`] reads before it gives up, and the most times it
/// halves one: the pin's `trim_image::MAX_PIECES` and `MAX_HALVINGS`, the bounds of its own
/// radius certificate over a zero-speed stretch (`radius_clears_on_surface`,
/// `radius_clears_in_space`).
const GROWS_PIECES: usize = 4096;
/// See [`GROWS_PIECES`].
const GROWS_HALVINGS: usize = 64;

/// The terms the Taylor reading of a stopped end takes ([`ShapeCheck::cleared`]): a
/// polynomial curve of degree up to this, a rational one up to half of it (its `A` is of
/// degree below twice the curve's). Within the evaluator's [`scx_nurbs::MAX_ORDER`].
const TAYLOR_ORDER: usize = 24;

/// The zero-speed stretch at end `end` (0: the start, 1: the end) of `local`, a curve in
/// the plane or in space moved so that its end control point there is the origin (the pin's
/// `zero_speed_radius_stretch`, the fork's WR-668 `sm_ZeroSpeedRadiusStretch`, #17744): with
/// the second and third derivatives `C''`, `C'''` at the end, the radius of curvature grows
/// from it as `rate |t - t_end|`, `rate = 2 |C''|^3 / |C'' x C'''|`, so it stays below `tol`
/// over `tol / rate`. `None` where it does not grow so: `|C'' x C'''|` is within
/// `EFF_ZERO |C''|^2` of 0, the stretch is not shorter than the curve's domain, or the radius
/// at the stretch's far end (read from above) is off `tol` by more than half of it. A curve
/// of a dimension other than 2 or 3 has none.
///
/// One reading for the UV trims of the body check (`scx-check`, on the trim mapped by its
/// surface's metric) and for [`ShapeCheck`] on a curve in space. The caller decides that the
/// end is a zero-speed one (its two end control points coincide and `C''` does not vanish)
/// and that it is a tangent end of its edge. It is the pin's floating-point reading, a place
/// to stop looking, not a certificate: the proof owed is `Owed::TrimShape`'s.
#[must_use]
pub fn zero_speed_stretch<const D: usize>(
    local: &NurbsCurve<D>,
    end: usize,
    tol: f64,
) -> Option<f64> {
    let d = local.domain();
    let (t, side) = if end == 0 {
        (d.min(), Approach::Above)
    } else {
        (d.max(), Approach::Below)
    };
    let [_, _, d2, d3] = local.derivs::<4>(t, side).ok()?;
    let turn = wedge(d2, d3)?;
    let d2_len = length(d2);
    if turn <= EFF_ZERO * d2_len * d2_len {
        return None;
    }
    let stretch = tol * turn / (2.0 * d2_len * d2_len * d2_len);
    if stretch.partial_cmp(&d.length()) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    let at = if end == 0 { t + stretch } else { t - stretch };
    let [_, a1, a2] = local.derivs::<3>(at, Approach::Above).ok()?;
    let speed = length(a1);
    let at_wedge = wedge(a1, a2)?;
    if at_wedge.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    ((speed * speed * speed / at_wedge - tol).abs() <= 0.5 * tol).then_some(stretch)
}

/// The length of `v`: `hypot` in the plane, the root of the sum of squares in space.
fn length<const D: usize>(v: [f64; D]) -> f64 {
    match *v.as_slice() {
        [x, y] => hypot(x, y),
        _ => v.iter().fold(0.0, |acc, x| acc + x * x).sqrt(),
    }
}

/// `|a x b|` in the plane or in space; `None` in any other dimension.
fn wedge<const D: usize>(a: [f64; D], b: [f64; D]) -> Option<f64> {
    match (a.as_slice(), b.as_slice()) {
        (&[a0, a1], &[b0, b1]) => Some((a0 * b1 - a1 * b0).abs()),
        (&[a0, a1, a2], &[b0, b1, b2]) => Some(norm(cross([a0, a1, a2], [b0, b1, b2]))),
        _ => None,
    }
}

pub(crate) fn scale(v: Vec3<Ivl>, k: Ivl) -> Vec3<Ivl> {
    Vec3::new(v.x * k, v.y * k, v.z * k)
}

pub(crate) fn add(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}

pub(crate) fn cross_ivl(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    )
}

/// `sum c[k] u^k`, by Horner's rule.
fn horner(c: &[Vec3<Ivl>], u: Ivl) -> Vec3<Ivl> {
    let zero = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
    c.iter().rev().fold(zero, |acc, &ck| add(scale(acc, u), ck))
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The diagonal of the pin's `CalculateBoundingBox` of the curve (module docs): one span of
/// degree 2 or 3 halved at its middle (in homogeneous coordinates, as the pin splits it),
/// otherwise the control points' box `lo`, `hi`.
pub(crate) fn box_diagonal(c: &NurbsCurve<3>, lo: Point3, hi: Point3) -> f64 {
    let p = c.degree();
    if !(2..=3).contains(&p) || c.knots().len() != 2 * (p + 1) {
        return (hi - lo).length();
    }
    let homogeneous: Vec<[f64; 4]> = match c.weights() {
        None => c.points().iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect(),
        Some(w) => c
            .points()
            .iter()
            .zip(w)
            .map(|(&[x, y, z], &w)| [x * w, y * w, z * w, w])
            .collect(),
    };
    let Ok((a, b)) = bezier::split(&homogeneous, 0.5) else {
        return (hi - lo).length();
    };
    let halves: Vec<Point3> = a
        .iter()
        .chain(&b)
        .map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w))
        .collect();
    let (lo, hi) = polygon_box(&halves);
    (hi - lo).length()
}

/// The control points or knots passed over for one unit of work, the stop polled as often. A
/// curve of fewer pays only for its pieces.
const BLOCK: usize = 1024;

/// The corners, and the runs' first readings, taken for as many units of work, a few enclosures
/// each, the stop polled as often.
const RUNS: usize = 64;

/// The curve's distinct inner knots, in order. A curve can have as many runs as knots, so each run
/// takes only its own part ([`Breaks::between`]).
#[derive(Debug, Default)]
struct Breaks {
    at: Vec<f64>,
    /// How many have been read, for the tests.
    #[cfg(test)]
    seen: core::sync::atomic::AtomicUsize,
}

impl Breaks {
    /// Those strictly between `a` and `b`, found by halving.
    fn between(&self, a: f64, b: f64) -> &[f64] {
        let from = self.at.partition_point(|&k| self.read(k) <= a);
        let to = self.at.partition_point(|&k| self.read(k) < b);
        let part = self.at.get(from..to).unwrap_or_default();
        #[cfg(test)]
        for &k in part {
            self.read(k);
        }
        part
    }

    /// `k`, one of them: counted in the tests.
    #[cfg_attr(not(test), allow(clippy::unused_self))]
    fn read(&self, k: f64) -> f64 {
        #[cfg(test)]
        (self.seen).fetch_add(1, core::sync::atomic::Ordering::Relaxed);
        k
    }
}

/// The distinct inner knots, in order.
fn distinct_inner(knots: &[f64]) -> impl Iterator<Item = &f64> {
    let (first, last) = (knots.first().copied(), knots.last().copied());
    let mut prev: Option<f64> = None;
    knots.iter().filter(move |&&k| {
        let fresh = prev != Some(k) && Some(k) != first && Some(k) != last;
        prev = Some(k);
        fresh
    })
}

/// The inner knots of `curve` held at least its degree times (where it may turn a corner) at
/// which tests 6 and 8 do not pass: the tangents either side are proved more than
/// [`COSINE_TOL`]'s angle apart or not proved within it, or one is not proved longer than
/// `EFF_ZERO`. The body check reads each as a finding or an undecided test; a writer that may
/// leave such a joint where its curve is smooth (a trace's chords about a tight bend) reads
/// it to refit the joint away (`scx_ssi`'s compaction, row PF2836). In order; empty for a
/// curve that is not a NURBS curve. Each knot costs the two one-sided enclosed tangents the
/// check reads there.
#[must_use]
pub fn unsmooth_corners(curve: &Curve) -> Vec<f64> {
    inner_knots(curve)
        .filter_map(|(k, corner)| {
            corner
                .is_some_and(|c| !matches!(c, Corner::Smooth))
                .then_some(k)
        })
        .collect()
}

/// The distinct inner knots in order, each held at least the degree times with its corner: the
/// same enclosed tangents for the body check and the list of corners to refit. Subtracting neighbouring controls before scaling avoids cancellation
/// in the derivative basis sum for a short handle far from the origin.
fn inner_knots(curve: &Curve) -> impl Iterator<Item = (f64, Option<Corner>)> + '_ {
    let mut r = 0;
    core::iter::from_fn(move || {
        let Curve::Nurbs(c) = curve else {
            return None;
        };
        let knots = c.knots();
        while let Some(&k) = knots.get(r) {
            let first = r;
            let held = knots.get(r..)?.iter().take_while(|&&u| u == k).count();
            r += held.max(1);
            if first == 0 || r == knots.len() {
                continue;
            }
            if held < c.degree() {
                return Some((k, None));
            }
            let verdict = match joint_tangents(c, k, first, held) {
                Some([below, above]) => tangents_corner(below, above),
                None => corner(curve, k),
            };
            return Some((k, Some(verdict)));
        }
        None
    })
}

/// The enclosed one-sided tangents at `k`, an inner knot of `c` held exactly its degree `p`
/// times, read from the control points (`P` the stored numerator over its weight): the curve passes through the joint's point `P[r-1]`
/// (the knot first at index `r`), and its first derivative from below is
/// `p w[r-2] (P[r-1] - P[r-2]) / (w[r-1] (k - u[r-1]))`, from above
/// `p w[r] (P[r] - P[r-1]) / (w[r-1] (u[r+p] - k))` (the weights 1 for a polynomial curve):
/// the derivative curve's end points, exact, where [`first_derivative`] sums a basis for each.
/// `r` is the index `k` is first at, `held` how many times it is held. `None` for a knot held
/// more than `p` times (the curve may part there) or past the points.
fn joint_tangents(c: &NurbsCurve<3>, k: f64, r: usize, held: usize) -> Option<[Vec3<Ivl>; 2]> {
    let p = c.degree();
    if held != p || p == 0 {
        return None;
    }
    let knots = c.knots();
    let (lo, hi) = (*knots.get(r.checked_sub(1)?)?, *knots.get(r + p)?);
    let i = Ivl::from;
    let points = c.points();
    let origin = *points.get(r - 1)?;
    // A rational curve is what its stored numerators `w P` give: `P` is their rounded quotient,
    // and far from the origin that rounding turns a short leg. Each is read less the joint's
    // `P`, with what the move rounds.
    let control = |j: usize| {
        let Some(weights) = c.weights() else {
            return Some(points.get(j)?.map(i));
        };
        let w = *weights.get(j)?;
        let (h, error) = scx_nurbs::less_point(*c.weighted_points()?.get(j)?, Some(w), origin);
        if !error.is_finite() || !h.iter().all(|x| x.is_finite()) {
            return None;
        }
        let off = Ivl::new(-error, error);
        Some(h.map(|num| i(num) / i(w) + off))
    };
    let (a, m, b) = (control(r.checked_sub(2)?)?, control(r - 1)?, control(r)?);
    let (wb, wa) = match c.weights() {
        None => (i(1.0), i(1.0)),
        Some(w) => {
            let wm = i(*w.get(r - 1)?);
            (i(*w.get(r - 2)?) / wm, i(*w.get(r)?) / wm)
        }
    };
    let pf = i(p as f64);
    let leg = |from: [Ivl; 3], to: [Ivl; 3], by: Ivl| {
        Vec3::new(
            (to[0] - from[0]) * by,
            (to[1] - from[1]) * by,
            (to[2] - from[2]) * by,
        )
    };
    Some([
        leg(a, m, pf * wb / (i(k) - i(lo))),
        leg(m, b, pf * wa / (i(hi) - i(k))),
    ])
}

/// A test's answer when it does not pass.
enum Verdict {
    /// Proved to fail near this parameter.
    Fails(f64),
    Undecided(Undecided),
}

/// What the tests at an inner knot held `degree` times found.
enum Corner {
    Smooth,
    Fails(ShapeTest),
    Undecided(ShapeTest),
}

/// Tests 6 and 8 at the knot `k`: each side's tangent enclosed.
fn corner(curve: &Curve, k: f64) -> Corner {
    tangents_corner(
        first_derivative(curve, k, Approach::Below),
        first_derivative(curve, k, Approach::Above),
    )
}

/// Tests 6 and 8 on the enclosed tangents either side of a knot.
fn tangents_corner(below: Vec3<Ivl>, above: Vec3<Ivl>) -> Corner {
    let (sb, sa) = (dot(below, below).sqrt(), dot(above, above).sqrt());
    if sb.hi < EFF_ZERO || sa.hi < EFF_ZERO {
        return Corner::Fails(ShapeTest::NoTangent);
    }
    if sb.lo < EFF_ZERO || sa.lo < EFF_ZERO {
        return Corner::Undecided(ShapeTest::NoTangent);
    }
    let cos = dot(below, above) / (sb * sa);
    if cos.hi < COSINE_TOL {
        Corner::Fails(ShapeTest::Kink)
    } else if cos.lo < COSINE_TOL {
        Corner::Undecided(ShapeTest::Kink)
    } else {
        Corner::Smooth
    }
}

/// The enclosed first and second derivatives at `t`, from `side`.
fn derivs(curve: &Curve, t: f64, side: Approach) -> (Vec3<Ivl>, Vec3<Ivl>) {
    let j = curve.jet_over::<Ivl, 2>(Ivl::from(t), side);
    let [d1, d2] = j.d;
    (d1, d2)
}

/// The enclosed first derivative at `t`, from `side`: the jet of order one, whose first
/// derivative is the same enclosure as [`derivs`]' (each order is summed on its own), without
/// the second derivative's basis and sums.
fn first_derivative(curve: &Curve, t: f64, side: Approach) -> Vec3<Ivl> {
    let [d1] = curve.jet_over::<Ivl, 1>(Ivl::from(t), side).d;
    d1
}

/// A run of the curve between two cuts, `C^1` inside.
struct Run<'a> {
    curve: &'a Curve,
    a: f64,
    b: f64,
    /// Whether the run's start (end) is an inner knot, not an end of the curve.
    inner: [bool; 2],
    /// How near the curve's own ends a least is passed over (the pin's
    /// `EFF_ZERO (1 + domain length)`).
    edge: f64,
}

impl Run<'_> {
    /// The side a reading at `t` is taken from: into the run.
    fn side(&self, t: f64) -> Approach {
        if t >= self.b {
            Approach::Below
        } else {
            Approach::Above
        }
    }

    fn speed(&self, t: f64) -> Ivl {
        let (d1, _) = derivs(self.curve, t, self.side(t));
        dot(d1, d1).sqrt()
    }

    fn speed_rate(&self, t: f64) -> Ivl {
        let (d1, d2) = derivs(self.curve, t, self.side(t));
        dot(d1, d2) / dot(d1, d1).sqrt()
    }

    fn radius_excess(&self, t: f64, tol: f64) -> Ivl {
        let (d1, d2) = derivs(self.curve, t, self.side(t));
        let c = Vec3::new(
            d1.y * d2.z - d1.z * d2.y,
            d1.z * d2.x - d1.x * d2.z,
            d1.x * d2.y - d1.y * d2.x,
        );
        let s = dot(d1, d1).sqrt();
        Ivl::from(tol) * (dot(c, c).sqrt() / (s * s * s)) - Ivl::from(1.0)
    }

    /// Row PF4158: a failure of test 12 the run's readings prove, before its search (for
    /// [`ShapeCheck::run`], which answers with the first failure; the list of every failure
    /// keeps the search's places). On a run between two inner knots the speed's least over
    /// the run is a least of the curve, inside (a stationary place) or at an end (a knot the
    /// speed falls towards), so a speed read below `tol`, enclosed, at the run's ends (from
    /// inside it) or middle proves one.
    fn read_slow(&self, tol: f64) -> Option<f64> {
        if self.inner != [true, true] {
            return None;
        }
        let (a, b) = (self.a, self.b);
        [a, 0.5 * a + 0.5 * b, b]
            .into_iter()
            .find(|&t| self.speed(t).hi < tol)
    }

    /// Row PF4158: a failure of test 14 the run's readings prove, before its search (as
    /// [`Run::read_slow`]): a radius read below `tol`, enclosed, at the run's ends (from inside
    /// it) or middle fails it, as a gap's middle does in [`Run::radius_test`]. The reading at
    /// the run's end is given at the start of the span ending there (the greatest of `breaks`
    /// inside the run, or its start), so that a true knee read there
    /// ([`crate::ShapeTest::Radius`] passed over by the caller) is read on that span.
    ///
    /// On the defective Fillet3 body's two hairpin edges (a 5 um turn over about 300 cubic
    /// spans 4e-8 long, each its own run with a near cusp just past its start) the search
    /// of the first such run could not separate its near cusp and ran ten minutes an edge;
    /// that run's readings hold the tolerance, but later runs' readings prove the failure,
    /// and read before any search ([`ShapeCheck::run`]) the edge answers in 3 ms. The pin's
    /// sampled search reads each edge in 27 ms.
    fn read_tight(&self, tol: f64, breaks: &Breaks) -> Option<f64> {
        let (a, b) = (self.a, self.b);
        let mid = 0.5 * a + 0.5 * b;
        let last = breaks.between(a, b).last().copied().unwrap_or(a);
        [(a, a), (mid, mid), (b, last)]
            .into_iter()
            .find(|&(t, _)| self.radius_excess(t, tol).lo > 0.0)
            .map(|(_, at)| at)
    }

    /// Test 12 on the run (as [`check_cubic`](crate::check_cubic)'s, which it generalises):
    /// the speed's stationary places are the zeros of [`Property::SpeedRate`]; a proved
    /// least below `tol` fails, one not separated or a flat stretch below both ends' speed
    /// fails, else is undecided. A run end at an inner knot is a least of the curve where the
    /// speed falls towards it, and fails below `tol`.
    fn speed_test(
        &self,
        tol: f64,
        size: f64,
        breaks: &Breaks,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Verdict>, PropertyError> {
        let (a, b) = (self.a, self.b);
        let mut undecided = None;
        // the run's inner ends
        for (inner, t, sign) in [(self.inner[0], a, 1.0), (self.inner[1], b, -1.0)] {
            if !inner {
                continue;
            }
            let s = self.speed(t);
            if s.lo >= tol {
                continue;
            }
            // falling towards the knot: the rate into the run, signed, positive
            let rising_away = self.speed_rate(t) * Ivl::from(sign);
            if rising_away.lo > 0.0 && s.hi < tol {
                return Ok(Some(Verdict::Fails(t)));
            }
            if rising_away.hi >= 0.0 {
                undecided.get_or_insert(Undecided::Touch { at: t });
            }
        }
        // The search leaves out the bands at the curve's own ends where a least is passed
        // over: at a zero-speed end the rate's enclosure, `C' · C'' / |C'|`, has no bound on a
        // piece that holds the end.
        let lo_cut = if self.inner[0] { a } else { a + self.edge };
        let hi_cut = if self.inner[1] { b } else { b - self.edge };
        let Some(over) = Extent1d::new(lo_cut, hi_cut) else {
            return Ok(undecided.map(Verdict::Undecided));
        };
        let rate_tol = EFF_ZERO * (1.0 + size);
        let ends = self.speed(a).lo.min(self.speed(b).lo);
        let below_ends = |s: Ivl| s.hi < tol && s.hi < ends;
        // A stationary place where the speed is at least `tol` is passed over below, so the
        // search looks only where it is not proved to be ([`Run::slow_pieces`]); each
        // piece's first reading is taken from its start, which no zero lies between and the
        // zero before it (perf: the search on a curve of near-constant speed, a traced
        // contact line, halves each span to the rounding; this reads each span once).
        let mut zeros = Vec::new();
        for (from, to) in self.slow_pieces(over, breaks, tol, budget, stop)? {
            let Some(piece) = Extent1d::new(from, to) else {
                continue;
            };
            let found =
                self.curve
                    .property_zeros(piece, Property::SpeedRate, rate_tol, budget, stop)?;
            zeros.push((from, found));
        }
        for (from, found) in zeros {
            let mut prev = from;
            for z in &found {
                let (za, zb) = (z.start().max(lo_cut), z.end().min(hi_cut));
                if za > zb {
                    prev = z.end();
                    continue;
                }
                let s = match *z {
                    Zero::At(t) | Zero::Near(t) => self.speed(t),
                    Zero::Along(_) => {
                        let slack = Ivl::new(-rate_tol * (zb - za), rate_tol * (zb - za));
                        self.speed(za).hull(self.speed(zb)) + slack
                    }
                };
                if s.lo >= tol {
                    prev = z.end();
                    continue;
                }
                if below_ends(s) {
                    return Ok(Some(Verdict::Fails(z.start())));
                }
                match *z {
                    Zero::At(t) => {
                        let before = self.speed_rate(0.5 * prev + 0.5 * t);
                        if before.hi < 0.0 {
                            if s.hi < tol {
                                return Ok(Some(Verdict::Fails(t)));
                            }
                            undecided.get_or_insert(Undecided::AtThreshold);
                        } else if before.lo <= 0.0 {
                            undecided.get_or_insert(Undecided::Touch { at: t });
                        }
                    }
                    Zero::Near(t) => {
                        undecided.get_or_insert(Undecided::Touch { at: t });
                    }
                    Zero::Along(e) => {
                        undecided.get_or_insert(Undecided::Flat { over: e });
                    }
                }
                prev = z.end();
            }
        }
        Ok(undecided.map(Verdict::Undecided))
    }

    /// The stretches of `over` where the speed is not proved at least `tol`, in order, those
    /// that meet joined: `over` cut at the curve's `breaks`, and a piece proved where the
    /// first derivative's enclosure over it ([`Curve::enclose_derivs_over`], the hodograph's
    /// hull) along its own middle direction is at least `tol` (`|C'| >= u . C'` for a unit
    /// `u`). [`enclosure_units`] of the budget a piece.
    fn slow_pieces(
        &self,
        over: Extent1d,
        breaks: &Breaks,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(f64, f64)>, PropertyError> {
        let (lo, hi) = (over.min(), over.max());
        let mut out: Vec<(f64, f64)> = Vec::new();
        let units = enclosure_units(self.curve);
        let mut y = lo;
        for &k in breaks.between(lo, hi).iter().chain([&hi]) {
            let x = core::mem::replace(&mut y, k);
            charge_units(budget, stop, units)?;
            if self.fast_over(x, y, tol) {
                continue;
            }
            match out.last_mut() {
                Some((_, end)) if *end == x => *end = y,
                _ => out.push((x, y)),
            }
        }
        Ok(out)
    }

    /// Whether the run's speed is proved past `tol` and its radius of curvature past
    /// `radius_tol` (row PF4510; the pin's
    /// `enclosed_bounds` and `bound_clears`, solidcraft#11574): on each knot span the first two
    /// derivatives over a piece are enclosed ([`Curve::enclose_derivs_centred`]); the speed is
    /// at least the box of `C'`'s distance from the origin, the radius `|C'|^3 / |C' x C''|` at
    /// least that distance cubed over the largest length of the box of `C' x C''`. A piece
    /// whose bounds do not clear is halved, up to [`ENCLOSED_PIECES`] pieces a span; both
    /// bounds must clear their tolerances by the pin's relative margin `1e-9` on every span. `false`, and
    /// the searches run, wherever a span does not clear.
    // perf: at most ENCLOSED_PIECES enclosures a span, in place of both property searches on
    // a run they clear (row PF4440: a blend's check spent ~76% in those searches).
    fn enclosed_clears(
        &self,
        breaks: &Breaks,
        tol: f64,
        radius_tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, PropertyError> {
        let clears = |bound: f64, tol: f64| bound >= tol * (1.0 + 1e-9);
        let piece = |x: f64, y: f64| -> bool {
            let [d1, d2] = self.curve.enclose_derivs_centred::<2>(Ivl::new(x, y)).d;
            let sq = |v: f64| Ivl::from(v) * Ivl::from(v);
            let speed = (sq(d1.x.mig()) + sq(d1.y.mig()) + sq(d1.z.mig())).sqrt().lo;
            if !(speed.is_finite() && clears(speed, tol)) {
                return false;
            }
            let cross = [
                d1.y * d2.z - d1.z * d2.y,
                d1.z * d2.x - d1.x * d2.z,
                d1.x * d2.y - d1.y * d2.x,
            ];
            let turn = (sq(cross[0].mag()) + sq(cross[1].mag()) + sq(cross[2].mag()))
                .sqrt()
                .hi;
            if turn == 0.0 {
                return true;
            }
            if !turn.is_finite() {
                return false;
            }
            let s = Ivl::from(speed);
            let radius = (s * s * s / Ivl::from(turn)).lo;
            radius.is_finite() && clears(radius, radius_tol)
        };
        let (a, b) = (self.a, self.b);
        let units = enclosure_units(self.curve);
        let mut y = a;
        for &k in breaks.between(a, b).iter().chain([&b]) {
            let x = core::mem::replace(&mut y, k);
            let mut parts = 1usize;
            loop {
                let mut all = true;
                for i in 0..parts {
                    charge_units(budget, stop, units)?;
                    let pa = if i == 0 {
                        x
                    } else {
                        x + (y - x) * i as f64 / parts as f64
                    };
                    let pb = if i + 1 == parts {
                        y
                    } else {
                        x + (y - x) * (i + 1) as f64 / parts as f64
                    };
                    if !piece(pa, pb) {
                        all = false;
                        break;
                    }
                }
                if all {
                    break;
                }
                if parts >= ENCLOSED_PIECES {
                    return Ok(false);
                }
                parts *= 2;
            }
        }
        Ok(true)
    }

    /// Whether the speed over `[x, y]` is proved at least `tol` ([`Run::slow_pieces`]).
    fn fast_over(&self, x: f64, y: f64, tol: f64) -> bool {
        let [d] = self.curve.enclose_derivs_over::<1>(Ivl::new(x, y)).d;
        let mid = [d.x.mid(), d.y.mid(), d.z.mid()];
        let len = norm(mid);
        if !(len.is_finite() && len > 0.0) {
            return false;
        }
        let u = Vec3::new(Ivl::from(mid[0]), Ivl::from(mid[1]), Ivl::from(mid[2]));
        let along = dot(u, d) / dot(u, u).sqrt();
        along.lo >= tol
    }

    /// Test 14 on the run, less the stretches `skip` at the curve's stopped ends
    /// ([`ShapeCheck::cleared`]): `tol κ - 1` ([`Property::Radius`]) keeps one sign between its
    /// zeros; a proved crossing fails, and so does a gap whose middle reads a radius below
    /// `tol`.
    fn radius_test(
        &self,
        tol: f64,
        skip: [Option<f64>; 2],
        slow_at: Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Verdict>, PropertyError> {
        let a = self.a + skip[0].unwrap_or(0.0);
        let b = self.b - skip[1].unwrap_or(0.0);
        if a >= b {
            return Ok(None);
        }
        // Where test 12 failed inside the run (a least of the speed below its tolerance, a
        // cusp where it is zero), the radius `|C'|^3 / |C' x C''|` there is read first: one
        // proved below the tolerance (there or just beside it) is the run's failure (the test
        // reports one a run). The
        // search would otherwise split towards a zero of `C'`, where the enclosure of the
        // curvature has no bound, until the budget runs out (PF2148).
        if let Some(t) = slow_at {
            // at a zero of `C'` the enclosure has no bound: the points beside it are read too
            let w = b - a;
            for d in [0.0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3, -1e-3] {
                let u = t + d * w;
                if u > a && u < b && self.radius_excess(u, tol).lo > 0.0 {
                    return Ok(Some(Verdict::Fails(u)));
                }
            }
        }
        let Some(over) = Extent1d::new(a, b) else {
            return Ok(None);
        };
        // A radius proved below the tolerance where it is read is the run's failure, so the
        // search ends at the first ([`Curve::property_zeros_to_positive`], row `PF3293`).
        let zeros = self.curve.property_zeros_to_positive(
            over,
            Property::Radius(tol),
            EFF_ZERO,
            budget,
            stop,
        )?;
        let kept = zeros.as_slice();
        if let Some(z) = kept.iter().find(|z| matches!(z, Zero::At(_))) {
            return Ok(Some(Verdict::Fails(z.start())));
        }
        let mut undecided = None;
        let (mut from, to) = (a, b);
        let mut gaps = Vec::with_capacity(kept.len() + 1);
        for z in kept {
            gaps.push((from, z.start()));
            from = z.end();
            undecided.get_or_insert(match *z {
                Zero::Along(e) => Undecided::Flat { over: e },
                Zero::At(t) | Zero::Near(t) => Undecided::Touch { at: t },
            });
        }
        gaps.push((from, to));
        for (x, y) in gaps {
            if x >= y {
                continue;
            }
            let f = self.radius_excess(0.5 * x + 0.5 * y, tol);
            if f.lo > 0.0 {
                return Ok(Some(Verdict::Fails(0.5 * x + 0.5 * y)));
            }
            if f.hi >= 0.0 {
                undecided.get_or_insert(Undecided::AtThreshold);
            }
        }
        Ok(undecided.map(Verdict::Undecided))
    }
}

/// Test 15's answer ([`inner_pole`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Pole {
    /// The span starting at this knot has its `degree + 1` control points within `tol` of
    /// its first.
    At(f64),
    /// No span has.
    Clear,
    /// A distance's enclosure holds `tol`.
    Undecided,
}

/// Test 15 (`HasInternalPole`), span by span.
fn inner_pole(
    c: &NurbsCurve<3>,
    points: &[Point3],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pole, PropertyError> {
    let p = c.degree();
    let knots = c.knots();
    let mut undecided = false;
    let mut count = 0;
    let mut i = 0;
    let mut read = 0_usize;
    while let Some(&k) = knots.get(i) {
        read += 1;
        charge_units(budget, stop, u64::from(read.is_multiple_of(BLOCK)))?;
        let m = knots.iter().skip(i).take_while(|&&x| x == k).count();
        count += m;
        i += m;
        if i >= knots.len() {
            break;
        }
        let Some(first) = count.checked_sub(1 + p) else {
            continue;
        };
        let Some(span) = points.get(first..=first + p) else {
            continue;
        };
        let Some((&p0, rest)) = span.split_first() else {
            continue;
        };
        let mut all = Some(true);
        for q in rest {
            all = match (all, within_strict(p0, *q, tol)) {
                (Some(false), _) | (_, Some(false)) => Some(false),
                (Some(true), Some(true)) => Some(true),
                _ => None,
            };
        }
        match all {
            Some(true) => return Ok(Pole::At(k)),
            Some(false) => {}
            None => undecided = true,
        }
    }
    Ok(if undecided {
        Pole::Undecided
    } else {
        Pole::Clear
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_nurbs::KnotVector;

    /// The straight line `x = t` over `[0, n]` as a quadratic with each inner whole number a
    /// double knot, so `n` runs with no knot inside any; the run from `bent`, where given, an arch
    /// whose top turns by `2.5e-5`, below the radius tolerance.
    fn many_runs(n: u32, bent: Option<u32>) -> ShapeCheck {
        let knots = (0..=n).flat_map(|i| {
            let held = if i == 0 || i == n { 3 } else { 2 };
            core::iter::repeat_n(f64::from(i), held)
        });
        let y = |i: u32| f64::from(u8::from(bent.is_some_and(|b| i == 2 * b + 1)));
        let points = (0..=2 * n)
            .map(|i| [0.5 * f64::from(i), 1e4 * y(i), 0.0])
            .collect();
        let knots = KnotVector::new(2, knots.collect()).unwrap();
        ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, points, None).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        }
    }

    /// Row PF10355, t2's curve: as many runs as knots. Each run reads its own part of the knots, so
    /// what is read grows with the runs and not with their square.
    #[test]
    fn each_of_many_runs_reads_its_own_knots() {
        let n = 10_000_u32;
        let check = many_runs(n, None);
        let curve = Curve::Nurbs(Arc::clone(&check.curve));
        let breaks = Breaks {
            at: distinct_inner(check.curve.knots()).copied().collect(),
            ..Breaks::default()
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for i in 0..n {
            let (a, b) = (f64::from(i), f64::from(i + 1));
            let run = Run {
                curve: &curve,
                a,
                b,
                inner: [i > 0, i + 1 < n],
                edge: 0.0,
            };
            assert_eq!(run.read_tight(1e-4, &breaks), None);
            assert!(
                run.enclosed_clears(&breaks, 1e-4, 1e-4, &mut budget, &stop)
                    .unwrap()
            );
            let over = Extent1d::new(a, b).unwrap();
            assert!(
                run.slow_pieces(over, &breaks, 1e-4, &mut budget, &stop)
                    .unwrap()
                    .is_empty()
            );
        }
        // three parts, each found by two halvings of at most 15 readings
        let seen = breaks.seen.load(core::sync::atomic::Ordering::Relaxed);
        assert!(seen <= 3 * 30 * n as usize, "{seen}");
    }

    /// Row PF10355: on the same curve the corners and the runs' first readings are paid for as they
    /// are taken, and a grant short of them ends there.
    #[test]
    fn many_runs_pay_before_the_first_piece() {
        let n = 10_000_u32;
        let check = many_runs(n, None);
        let run = |limit: u64| {
            let mut budget = Budget::new(limit);
            let got = check.run(&mut budget, &Stop::new());
            (got, budget.used())
        };
        let (got, full) = run(u64::MAX);
        assert_eq!(got.unwrap(), ShapeVerdict::Passes);
        // a unit a corner, a run's first readings and a piece, and the walks'
        let each = u64::from(n);
        assert!(
            (3 * each - 3 * RUNS as u64..=3 * each + 100).contains(&full),
            "{full}"
        );
        for limit in [0, 10, each / 2, 3 * each / 2, 5 * each / 2, full - 1] {
            let (got, used) = run(limit);
            assert!(
                matches!(got, Err(PropertyError::Exhausted(_))),
                "{limit}: {got:?}"
            );
            // it ends at the first charge past the grant
            assert!(used <= limit + RUNS as u64, "{limit}: {used}");
        }
    }

    /// Row PF10355: a stop set as the corners or the runs' first readings are taken ends them there.
    #[test]
    fn a_stop_ends_the_corners_and_the_first_readings() {
        let n = 10_000_u32;
        let check = many_runs(n, Some(n / 2));
        let asked = |stop_at: Option<ShapeTest>| {
            let (stop, mut budget) = (Stop::new(), Budget::unlimited());
            let mut all = Vec::new();
            let mut pass = |test, at| {
                all.push((test, at));
                if stop_at == Some(test) {
                    stop.set();
                }
                true
            };
            let got = check.run_passing(&mut pass, &mut budget, &stop);
            (got.map(|(verdict, _)| verdict), all, budget.used())
        };
        let (got, all, full) = asked(None);
        assert_eq!(got.unwrap(), ShapeVerdict::Passes);
        assert_eq!(
            all[..2].iter().map(|a| a.0).collect::<Vec<_>>(),
            [ShapeTest::Kink; 2]
        );
        assert_eq!(all[2], (ShapeTest::Radius, f64::from(n / 2) + 0.5));
        // half the corners; all of them and half the readings
        for (test, share) in [(ShapeTest::Kink, 0.5), (ShapeTest::Radius, 1.5)] {
            let (got, _, used) = asked(Some(test));
            assert!(matches!(got, Err(PropertyError::Stopped)), "{got:?}");
            let due = share * f64::from(n);
            assert!(
                (used as f64 - due).abs() < 200.0 && used < full,
                "{test:?}: {used}"
            );
        }
    }

    /// Test 15 (`HasInternalPole`): a degree-1 span whose two points are 1e-9 apart (inside a
    /// tenth of the default zone, 1e-6) is an inner pole at its knot; 1e-3 apart is not.
    #[test]
    fn a_span_of_coincident_points_is_an_inner_pole() {
        let pole = |gap: f64| {
            let knots = KnotVector::new(1, vec![0., 0., 1., 2., 2.]).unwrap();
            let pts = vec![[0., 0., 0.], [5., 0., 0.], [5. + gap, 0., 0.]];
            let c = NurbsCurve::new(knots, pts, None).unwrap();
            let points: Vec<Point3> = c
                .points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect();
            inner_pole(
                &c,
                &points,
                INNER_POLE_ZONE,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert_eq!(pole(1e-9), Pole::At(1.0));
        assert_eq!(pole(1e-3), Pole::Clear);
        assert_eq!(ShapeTest::InnerPoles.pin_test(), 15);
    }

    /// Row `PF4440` (the pin's `enclosed_bounds`, solidcraft#11574): a gently bent cubic of
    /// four spans has its speed and radius proved past the tolerance on every span, so its run
    /// needs neither property search and passes; the cusp Bezier below (zero speed at 1/2) is
    /// never cleared by the screen, whose searches then find its failures.
    #[test]
    fn a_gentle_curve_clears_the_enclosed_screen_and_a_cusp_does_not() {
        let screened = |knots: Vec<f64>, pts: Vec<[f64; 3]>| {
            let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap();
            let check = ShapeCheck {
                curve: Arc::new(c),
                ends: [EndSupport::Free; 2],
                res: Resolution::DEFAULT,
            };
            let curve = Curve::Nurbs(Arc::clone(&check.curve));
            let d = check.curve.domain();
            let run = Run {
                curve: &curve,
                a: d.min(),
                b: d.max(),
                inner: [false; 2],
                edge: EFF_ZERO * (1.0 + d.length()),
            };
            let breaks = Breaks {
                at: distinct_inner(check.curve.knots()).copied().collect(),
                ..Breaks::default()
            };
            let mut budget = Budget::new(10_000);
            let clears = run
                .enclosed_clears(&breaks, 1e-3, 1e-3, &mut budget, &Stop::new())
                .unwrap();
            let mut budget = Budget::new(100_000);
            (clears, check.run(&mut budget, &Stop::new()).unwrap())
        };
        let gentle = screened(
            vec![0., 0., 0., 0., 1., 2., 3., 4., 4., 4., 4.],
            vec![
                [0., 0., 0.],
                [1., 0.1, 0.],
                [2., 0.3, 0.],
                [3., 0.6, 0.],
                [4., 1.0, 0.],
                [5., 1.5, 0.],
                [6., 2.1, 0.],
            ],
        );
        assert_eq!(gentle, (true, ShapeVerdict::Passes));
        let cusp = screened(
            vec![0., 0., 0., 0., 1., 1., 1., 1.],
            vec![[0., 0., 0.], [1., 1., 0.], [0., 1., 0.], [1., 0., 0.]],
        );
        assert!(!cusp.0);
        assert!(matches!(cusp.1, ShapeVerdict::Fails { .. }), "{:?}", cusp.1);
    }

    /// PF2148: the Bezier `(0,0) (1,1) (0,1) (1,0)` has `C'(1/2) = 0`, an exact cusp inside.
    /// Listing every failure decides it at once (test 12 at the cusp, test 14 beside it, where
    /// the radius is proved below the tolerance), in a few hundred units of budget, not split
    /// towards the zero of `C'` until the budget runs out.
    #[test]
    fn an_exact_interior_cusp_is_listed_quickly() {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let pts = vec![[0., 0., 0.], [1., 1., 0.], [0., 1., 0.], [1., 0., 0.]];
        let check = ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        };
        let mut budget = Budget::new(10_000);
        let all = check.failures(&mut budget, &Stop::new()).unwrap();
        assert!(budget.used() < 10_000);
        assert_eq!(all.len(), 2, "{all:?}");
        for (test, at) in all {
            assert!(matches!(test, ShapeTest::Speed | ShapeTest::Radius));
            assert!((at - 0.5).abs() < 1e-5, "{test:?} {at}");
        }
    }

    /// Row PF4510: test 14's tolerance is the box over at most one parameter unit (the pin's
    /// `bounded_radius_tol`), not the speed's box over the parameter length. The parabola
    /// `(0,0) (1,h) (2,0)` has its least radius `1/h` at its apex. With `h = 30` (radius 0.033,
    /// box diagonal about 15.1: tolerance 1.5e-3) it passes on `[0, 0.01]` as on `[0, 1]`;
    /// the speed's tolerance there, 0.15, would fail it. With `h = 1000` (radius 1e-3, box
    /// about 500: tolerance 0.05) it fails on either.
    #[test]
    fn test_14_reads_its_tolerance_over_at_most_one_parameter_unit() {
        let parabola = |h: f64, len: f64| {
            let knots = KnotVector::new(2, vec![0., 0., 0., len, len, len]).unwrap();
            let pts = vec![[0., 0., 0.], [1., h, 0.], [2., 0., 0.]];
            let check = ShapeCheck {
                curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
                ends: [EndSupport::Free; 2],
                res: Resolution::DEFAULT,
            };
            check
                .run(&mut Budget::new(1_000_000), &Stop::new())
                .unwrap()
        };
        for len in [0.01, 1.0] {
            assert_eq!(parabola(30.0, len), ShapeVerdict::Passes, "{len}");
            let fails = parabola(1000.0, len);
            assert!(
                matches!(
                    fails,
                    ShapeVerdict::Fails {
                        test: ShapeTest::Radius,
                        ..
                    }
                ),
                "{len}: {fails:?}"
            );
        }
        assert!((bounded_radius_tol(20.0, 0.5) - 2e-3).abs() < 1e-15);
        assert!((bounded_radius_tol(20.0, 4.0) - 5e-4).abs() < 1e-15);
    }

    /// Three cubic spans meeting at knots held three times (`C^0`), on `[0, 3]`, through
    /// `pts` (ten points).
    fn three_spans(pts: Vec<[f64; 3]>) -> ShapeCheck {
        let knots = KnotVector::new(
            3,
            vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.],
        )
        .unwrap();
        ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        }
    }

    /// The two cubics meet with short, parallel handles. Summing the derivative
    /// basis at the translated coordinates left the angle undecided.
    #[test]
    fn a_short_joint_keeps_its_kink_verdict_after_translation() {
        for x in [0.0, 630_000.0] {
            for slope in [0.0, 0.04] {
                let points = [-0.01_f64, -0.005, -5e-6, 0.0, 5e-6, 0.005, 0.01]
                    .map(|t| [x + t, slope * t.max(0.0), 0.0]);
                let knots =
                    KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.]).unwrap();
                let check = ShapeCheck {
                    curve: Arc::new(NurbsCurve::new(knots, points.to_vec(), None).unwrap()),
                    ends: [EndSupport::Free; 2],
                    res: Resolution::DEFAULT,
                };
                let got = check.run(&mut Budget::new(100_000), &Stop::new()).unwrap();
                let cuts = unsmooth_corners(&Curve::Nurbs(check.curve));
                if slope == 0.0 {
                    assert_eq!(got, ShapeVerdict::Passes);
                    assert!(cuts.is_empty());
                } else {
                    assert_eq!(
                        got,
                        ShapeVerdict::Fails {
                            test: ShapeTest::Kink,
                            at: 1.0
                        }
                    );
                    assert_eq!(cuts, [1.0]);
                }
            }
        }
    }

    /// Row PF4158: between two inner knots the speed's least over the run is a least of the
    /// curve, so a speed read below the tolerance there fails test 12 before any search.
    /// Three spans along the x axis, the middle one 1e-5 long over a unit of parameter: its
    /// speed is 1e-5 all along, under the tolerance (the box diagonal 20 over the length 3,
    /// over 10^4: 6.7e-4). The search cannot separate a constant speed (its rate is zero all
    /// along) and left test 12 undecided; read at the run's start it fails.
    #[test]
    fn a_slow_run_between_inner_knots_fails_test_12_where_it_is_read() {
        let x = |v: f64| [v, 0., 0.];
        let e = 1e-5;
        let check = three_spans(vec![
            x(0.),
            x(10. / 3.),
            x(20. / 3.),
            x(10.),
            x(10. + e / 3.),
            x(10. + 2. * e / 3.),
            x(10. + e),
            x(10. + e + 10. / 3.),
            x(10. + e + 20. / 3.),
            x(20. + e),
        ]);
        let mut budget = Budget::new(1_000);
        let v = check.run(&mut budget, &Stop::new()).unwrap();
        let fails = ShapeVerdict::Fails {
            test: ShapeTest::Speed,
            at: 1.0,
        };
        assert_eq!(v, fails);
        assert!(budget.used() < 100, "{}", budget.used());
    }

    /// Row PF4158: a radius read below the tolerance at a run's start fails test 14 there,
    /// before the search. A straight span along x, then one turning a quarter turn within
    /// 1e-3 of its start (radius `1.5 e^2`, 1.5e-6 there, against a tolerance of about
    /// 1e-4), then a straight span along y: the failure is at the middle span's start, where
    /// the search gave the place its radius crosses the tolerance, past it.
    #[test]
    fn a_tight_turn_read_at_a_run_start_fails_test_14_there() {
        let e = 1e-3;
        let p = |x: f64, y: f64| [x, y, 0.];
        let check = three_spans(vec![
            p(-10., 0.),
            p(-20. / 3., 0.),
            p(-10. / 3., 0.),
            p(0., 0.),
            p(e, 0.),
            p(e, 1.),
            p(e, 2.),
            p(e, 2. + 10. / 3.),
            p(e, 2. + 20. / 3.),
            p(e, 12.),
        ]);
        let mut budget = Budget::new(1_000);
        let v = check.run(&mut budget, &Stop::new()).unwrap();
        let fails = ShapeVerdict::Fails {
            test: ShapeTest::Radius,
            at: 1.0,
        };
        assert_eq!(v, fails);
        // every failure keeps the search's place
        let mut budget = Budget::new(100_000);
        let all = check.failures(&mut budget, &Stop::new()).unwrap();
        assert!(
            all.iter()
                .all(|&(t, at)| t == ShapeTest::Radius && at > 1.0),
            "{all:?}"
        );
    }

    /// Row PF4158: a run's reading that `pass` passes over (a true knee, to the body check) is
    /// not listed as passed: the run's search reads it again, and the failure passed over is
    /// the search's, past the run's start, as when the runs are read in order. The curve of
    /// [`a_tight_turn_read_at_a_run_start_fails_test_14_there`].
    #[test]
    fn a_reading_passed_over_is_passed_where_the_search_puts_it() {
        let e = 1e-3;
        let p = |x: f64, y: f64| [x, y, 0.];
        let check = three_spans(vec![
            p(-10., 0.),
            p(-20. / 3., 0.),
            p(-10. / 3., 0.),
            p(0., 0.),
            p(e, 0.),
            p(e, 1.),
            p(e, 2.),
            p(e, 2. + 10. / 3.),
            p(e, 2. + 20. / 3.),
            p(e, 12.),
        ]);
        let mut asked = Vec::new();
        let mut pass = |test: ShapeTest, at: f64| {
            asked.push((test, at));
            test == ShapeTest::Radius
        };
        let mut budget = Budget::new(100_000);
        let (v, passed) = check
            .run_passing(&mut pass, &mut budget, &Stop::new())
            .unwrap();
        assert_eq!(v, ShapeVerdict::Passes);
        // asked of the reading at the run's start first, then of the search's place
        assert_eq!(asked.first(), Some(&(ShapeTest::Radius, 1.0)), "{asked:?}");
        assert_eq!(passed.len(), 1, "{passed:?}");
        assert!(
            passed
                .iter()
                .all(|&(t, at)| t == ShapeTest::Radius && at > 1.0),
            "{passed:?}"
        );
        // the same place as the list of every failure gives
        let mut budget = Budget::new(100_000);
        let all = check.failures(&mut budget, &Stop::new()).unwrap();
        assert_eq!(all, passed);
    }

    /// The curve of [`a_tight_turn_read_at_a_run_start_fails_test_14_there`].
    fn tight_turn() -> ShapeCheck {
        let e = 1e-3;
        let p = |x: f64, y: f64| [x, y, 0.];
        three_spans(vec![
            p(-10., 0.),
            p(-20. / 3., 0.),
            p(-10. / 3., 0.),
            p(0., 0.),
            p(e, 0.),
            p(e, 1.),
            p(e, 2.),
            p(e, 2. + 10. / 3.),
            p(e, 2. + 20. / 3.),
            p(e, 12.),
        ])
    }

    /// Row PF5700: a run end is listed where the run before ends below test 14's tolerance,
    /// read from that run. t2's repeated-knot cubic: the left run `[0, 1]` turns up into
    /// `(10, .01)` (radius `3e-5` there from below, against the tolerance `5.03e-4`); the
    /// right run `[1, 2]` is straight. The knot `1` is listed; the same curve's single knot
    /// lists nothing, and [`tight_turn`]'s knots, whose runs are straight to their ends, none.
    #[test]
    fn a_run_end_a_turn_reaches_is_listed() {
        let pts = vec![
            [0., 0., 0.],
            [5., -0.02, 0.],
            [10., 0., 0.],
            [10., 0.01, 0.],
            [10., 0.02, 0.],
            [10., 0.7, 0.],
            [10., 1., 0.],
        ];
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.]).unwrap();
        let check = ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, pts.clone(), None).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        };
        assert_eq!(check.radius_run_ends(), vec![1.0]);
        let single =
            KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 1., 1.5, 2., 2., 2., 2.]).unwrap();
        let check = ShapeCheck {
            curve: Arc::new(NurbsCurve::new(single, pts, None).unwrap()),
            ..check
        };
        assert!(check.radius_run_ends().is_empty());
        assert!(tight_turn().radius_run_ends().is_empty());
    }

    /// The verdict of `check` in the mode `proofs` ([`ShapeCheck::run_passing_in`]), passing
    /// nothing, and whether the sampled arm ran.
    fn verdict_in(check: &ShapeCheck, proofs: Proofs) -> (ShapeVerdict, bool) {
        let mut budget = Budget::new(1_000_000);
        let d = check.run_passing_in(
            proofs,
            &mut |_, _, _| Ok(Pass::No),
            &mut budget,
            &Stop::new(),
        );
        let sampled = d.is_sampled();
        let (v, passed) = d.settle_with(|_| {}).unwrap();
        assert!(passed.is_empty());
        (v, sampled)
    }

    /// Row PF4439, the site's twin (`Owed::SampledCurveMinimum`): under `Proofs::Sample` tests
    /// 12 and 14 are the pin's sampled minimiser, and on these curves it fails the same test
    /// as the certified search, near the same place, or passes where it passes: an exact
    /// interior cusp (test 12 at its middle), a slow middle run (test 12 at its start), a tight
    /// turn (test 14 just past its start), and a parabola whose radius clears the tolerance.
    /// Only the Sample arm is marked.
    #[test]
    fn sampled_tests_12_14_meet_the_certified_ones() {
        let cusp = {
            let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
            let pts = vec![[0., 0., 0.], [1., 1., 0.], [0., 1., 0.], [1., 0., 0.]];
            ShapeCheck {
                curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
                ends: [EndSupport::Free; 2],
                res: Resolution::DEFAULT,
            }
        };
        let x = |v: f64| [v, 0., 0.];
        let e = 1e-5;
        let slow = three_spans(vec![
            x(0.),
            x(10. / 3.),
            x(20. / 3.),
            x(10.),
            x(10. + e / 3.),
            x(10. + 2. * e / 3.),
            x(10. + e),
            x(10. + e + 10. / 3.),
            x(10. + e + 20. / 3.),
            x(20. + e),
        ]);
        let parabola = {
            let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
            let pts = vec![[0., 0., 0.], [1., 30., 0.], [2., 0., 0.]];
            ShapeCheck {
                curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
                ends: [EndSupport::Free; 2],
                res: Resolution::DEFAULT,
            }
        };
        for (name, check, near) in [
            ("cusp", cusp, Some((ShapeTest::Speed, 0.5, 1e-5))),
            ("slow", slow, Some((ShapeTest::Speed, 1.0, 1e-9))),
            (
                "tight turn",
                tight_turn(),
                Some((ShapeTest::Radius, 1.0, 1e-2)),
            ),
            ("parabola", parabola, None),
        ] {
            let (proved, marked) = verdict_in(&check, Proofs::Prove);
            assert!(!marked, "{name}");
            let (sampled, marked) = verdict_in(&check, Proofs::Sample);
            assert!(marked, "{name}");
            for v in [proved, sampled] {
                match (near, v) {
                    (None, v) => assert_eq!(v, ShapeVerdict::Passes, "{name}"),
                    (Some((test, place, within)), ShapeVerdict::Fails { test: t, at }) => {
                        assert_eq!(t, test, "{name}: {v:?}");
                        assert!((at - place).abs() <= within, "{name}: {v:?}");
                    }
                    (Some(_), v) => panic!("{name}: {v:?}"),
                }
            }
        }
    }

    /// Row PF4439: under `Proofs::Sample` each of tests 12 and 14 lists one failure at most, as
    /// the pin reports; under `Proofs::Prove` one a run. The tight turn's middle run and the
    /// cusp: the Prove list holds a failure of each test at the cusp, the Sample list one each.
    #[test]
    fn sampled_failures_list_one_a_test() {
        let knots = KnotVector::new(
            3,
            vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.],
        )
        .unwrap();
        // two cusps, one a span, on the first and last spans
        let pts = vec![
            [0., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [1., 0., 0.],
            [2., 0., 0.],
            [3., 0., 0.],
            [4., 0., 0.],
            [5., 1., 0.],
            [4., 1., 0.],
            [5., 0., 0.],
        ];
        let check = ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        };
        let count = |all: &[(ShapeTest, f64)], test| all.iter().filter(|f| f.0 == test).count();
        let mut budget = Budget::new(1_000_000);
        let proved = check
            .failures_in(Proofs::Prove, &mut budget, &Stop::new())
            .settle_with(|_| {})
            .unwrap();
        assert_eq!(count(&proved, ShapeTest::Speed), 2, "{proved:?}");
        let mut budget = Budget::new(1_000_000);
        let d = check.failures_in(Proofs::Sample, &mut budget, &Stop::new());
        assert!(d.is_sampled());
        let sampled = d.settle_with(|_| {}).unwrap();
        assert_eq!(count(&sampled, ShapeTest::Speed), 1, "{sampled:?}");
        assert_eq!(count(&sampled, ShapeTest::Radius), 1, "{sampled:?}");
    }

    /// The parabola `G(s) = (s, a s^2, 0)` reparametrised to stop at its vertex,
    /// `C(t) = G(t^2) = (t^2, a t^4, 0)` on `[0, 1]` (its quartic Bezier points), with a
    /// tangent start: `C'(0) = 0` and `C'' x C''' = 0` there, as a kinked fill's rib edge.
    fn stopped_parabola(a: f64) -> ShapeCheck {
        let knots = KnotVector::new(4, vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.]).unwrap();
        let pts = vec![
            [0., 0., 0.],
            [0., 0., 0.],
            [1. / 6., 0., 0.],
            [0.5, 0., 0.],
            [1., a, 0.],
        ];
        ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
            ends: [EndSupport::FacesTangent, EndSupport::Free],
            res: Resolution::DEFAULT,
        }
    }

    /// Row `PF2421` (ruling 12-09): at a zero-speed tangent end with `C'' x C''' = 0` the
    /// radius is read by its certified limit `3 |C''|^3 / |C'' x C''''|`, `G`'s radius at the
    /// vertex, `1 / (2a)`. With `a = 0.5` (limit 1, tolerance about 1e-4) the curve passes;
    /// before the ruling test 14 failed at the start (no growth for the stretch to read).
    /// With `a = 1000` (limit 5e-4 below its tolerance, about 0.1) test 14 still fails at
    /// the start.
    #[test]
    fn a_reparametrised_stop_reads_its_radius_by_its_limit() {
        let mut budget = Budget::new(100_000);
        let v = stopped_parabola(0.5)
            .run(&mut budget, &Stop::new())
            .unwrap();
        assert_eq!(v, ShapeVerdict::Passes);
        let mut budget = Budget::new(100_000);
        let v = stopped_parabola(1000.0)
            .run(&mut budget, &Stop::new())
            .unwrap();
        assert_eq!(
            v,
            ShapeVerdict::Fails {
                test: ShapeTest::Radius,
                at: 0.0
            }
        );
    }

    /// `3 (t^2, e t^3 + k t^4)` stopped at `t = 0`, as a quartic over a span of length `long`.
    #[derive(Debug, Clone, Copy)]
    struct Stopped {
        e: f64,
        k: f64,
        long: f64,
        weights: [f64; 5],
        at: [f64; 3],
        reversed: bool,
    }

    impl Stopped {
        fn check(self) -> ShapeCheck {
            // The Bernstein coefficients, whole in x so that a move keeps them exactly.
            let plane = [
                [0.0, 0.0],
                [0.0, 0.0],
                [0.5, 0.0],
                [1.5, 0.75 * self.e],
                [3.0, 3.0 * (self.e + self.k)],
            ];
            let [x, y, z] = self.at;
            let mut points = plane.map(|[a, b]| [a + x, b + y, z]).to_vec();
            let mut weights = self.weights.to_vec();
            let mut ends = [EndSupport::FacesTangent, EndSupport::Free];
            if self.reversed {
                points.reverse();
                weights.reverse();
                ends.reverse();
            }
            let mut knots = vec![0.0; 5];
            knots.extend([self.long; 5]);
            let knots = KnotVector::new(4, knots).unwrap();
            ShapeCheck {
                curve: Arc::new(NurbsCurve::new(knots, points, Some(weights)).unwrap()),
                ends,
                res: Resolution::DEFAULT,
            }
        }
    }

    /// The radius tolerance the check reads `check`'s curve against.
    fn radius_tol(check: &ShapeCheck) -> f64 {
        let c = &*check.curve;
        let pts: Vec<Point3> = c.points().iter().map(|&p| Point3::from(p)).collect();
        let (lo, hi) = polygon_box(&pts);
        bounded_radius_tol(box_diagonal(c, lo, hi), c.domain().length())
    }

    /// Row `PF6392` (its review): a real turn beside an end whose first leg is within the
    /// pin's zero only because the curve is far from the origin is found when sampling. About
    /// the end the curve is `(t^2 - 2 c t, a t)`, a parabola whose least radius `a^2 / 2 =
    /// 1.125e-8` is at `t = c`: at the end itself, or inside the first `3e-3` that
    /// [`ShapeCheck::limit_start`] passes over unproved.
    #[test]
    fn a_turn_beside_a_leg_that_only_rounds_to_zero_is_found() {
        let a = 1.5e-4;
        for c in [0.0, 5e-5] {
            for x in [1e8, 0.0] {
                for reversed in [false, true] {
                    let mut points = vec![
                        [x, 0.0, 0.0],
                        [x - c, 0.5 * a, 0.0],
                        [x + 1.0 - 2.0 * c, a, 0.0],
                    ];
                    let mut ends = [EndSupport::FacesTangent, EndSupport::Free];
                    if reversed {
                        points.reverse();
                        ends.reverse();
                    }
                    let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
                    let check = ShapeCheck {
                        curve: Arc::new(NurbsCurve::new(knots, points, None).unwrap()),
                        ends,
                        res: Resolution::DEFAULT,
                    };
                    let end = usize::from(reversed);
                    let what = format!("c {c} x {x} reversed {reversed}");
                    let from = check.limit_start(end, radius_tol(&check));
                    assert!(from.is_some_and(|(s, _)| s > 1e-3), "{what}");
                    // row `PF6654`: proving never passes it
                    let (v, _) = verdict_in(&check, Proofs::Prove);
                    let radius = match v {
                        ShapeVerdict::Fails { test, .. } => test == ShapeTest::Radius,
                        ShapeVerdict::Undecided { test, .. } => {
                            x > 0.0 && test == ShapeTest::Radius
                        }
                        ShapeVerdict::Passes => false,
                    };
                    assert!(radius, "{what}: {v:?}");
                    let (v, sampled) = verdict_in(&check, Proofs::Sample);
                    assert!(sampled, "{what}");
                    let ShapeVerdict::Fails { test, at } = v else {
                        panic!("{what}: {v:?}");
                    };
                    assert_eq!(test, ShapeTest::Radius, "{what}");
                    let from_end = if reversed { 1.0 - at } else { at };
                    assert!((from_end - c).abs() < 1e-4, "{what}: {at}");
                }
            }
        }
    }

    /// Row `PF6392` (its second review): control points in line with a weight whose product
    /// rounds are not a stop. The evaluated curve is the homogeneous one: here it leaves the end
    /// at a speed of `3 2^-26` across the line, with a radius of `3.3e-16`. With every weight 1
    /// the same points are a stop, passed over the whole span, and so are they with weights
    /// other than 1 past the fourth point.
    #[test]
    fn points_in_line_are_a_stop_only_as_they_are_evaluated() {
        let y = 3.0 * f64::from(1 << 26);
        let line = |xs: &[f64]| xs.iter().map(|&x| [x, y, 0.0]).collect::<Vec<_>>();
        let four = line(&[0.0, 0.0, 1.0, 2.0]);
        let mut five = line(&[0.0, 0.0, 1.0, 2.0, 3.0]);
        five[4][1] += 1.0;
        for (points, weights, stops) in [
            (four.clone(), Some(vec![1.0, 1.3, 1.0, 1.0]), false),
            (four.clone(), Some(vec![1.0, 1.0, 1.0, 1.3]), false),
            (four.clone(), Some(vec![2.0; 4]), false),
            (four.clone(), Some(vec![1.0; 4]), true),
            (four, None, true),
            (five.clone(), Some(vec![1.0, 1.0, 1.0, 1.0, 1.3]), true),
            (five, Some(vec![1.0, 1.0, 1.0, 1.3, 1.0]), false),
        ] {
            for reversed in [false, true] {
                let (mut points, mut weights) = (points.clone(), weights.clone());
                let mut ends = [EndSupport::FacesTangent, EndSupport::Free];
                if reversed {
                    points.reverse();
                    if let Some(w) = &mut weights {
                        w.reverse();
                    }
                    ends.reverse();
                }
                let degree = points.len() - 1;
                let mut knots = vec![0.0; degree + 1];
                knots.extend(vec![1.0; degree + 1]);
                let knots = KnotVector::new(degree, knots).unwrap();
                let what = format!("{weights:?} reversed {reversed}");
                let check = ShapeCheck {
                    curve: Arc::new(NurbsCurve::new(knots, points, weights).unwrap()),
                    ends,
                    res: Resolution::DEFAULT,
                };
                let end = usize::from(reversed);
                assert_eq!(check.stops_straight(end), stops, "{what}");
                assert!(!check.stops_straight(1 - end), "{what}");
                if stops {
                    let mut budget = Budget::new(1_000);
                    let tol = radius_tol(&check);
                    let past = check.proved_from_stop(end, tol, &mut budget, &Stop::new());
                    assert!(matches!(past, Ok(Some(x)) if x > 0.0), "{what}: {past:?}");
                }
            }
        }
    }

    /// Row `PF6392`: an end is read as a regular curve slowed to a stop only where
    /// `C'' x C''' = 0`. There the curve passes on its limit radius, above the tolerance
    /// (`k = 0.5`), in both modes, and not below it (`k = 200`, `1000`), whose limit the sampled
    /// search cannot answer and the sampled arm reads by itself (row `PF6634`). The tolerance is the check's own. With a cubic term across the
    /// tangent the stop is a cusp, however small the term and whatever the fourth-order term:
    /// it is not read so. Inside the pin's zero (`1e-12`) the term is taken for rounding, as
    /// `PF2421` records, and what is passed over is under `1e-12` of the span. Moved, reversed,
    /// reweighted and over a short span the answers are the same.
    #[test]
    fn a_stop_is_a_slowed_curve_only_where_its_turn_vanishes() {
        let plain = Stopped {
            e: 0.0,
            k: 0.5,
            long: 1.0,
            weights: [1.0; 5],
            at: [0.0; 3],
            reversed: false,
        };
        // the four at the stop are 1, as a stop is decided only then
        let uneven = [1.0, 1.0, 1.0, 1.0, 1.5];
        for form in [
            plain,
            Stopped {
                weights: uneven,
                ..plain
            },
            Stopped {
                long: 1.0 / 64.0,
                ..plain
            },
            Stopped {
                at: [64.0, 0.0, -8.0],
                ..plain
            },
            Stopped {
                weights: uneven,
                long: 1.0 / 64.0,
                at: [64.0, 0.0, -8.0],
                ..plain
            },
        ] {
            for reversed in [false, true] {
                for (e, k) in [
                    (0.0, 0.5),
                    (0.0, -0.5),
                    (1e-15, 0.5),
                    (-1e-15, 0.5),
                    (0.0, 200.0),
                    (0.0, 1000.0),
                    (1e-10, 0.5),
                    (-1e-10, 0.5),
                    (1e-10, -0.5),
                ] {
                    let s = Stopped {
                        e,
                        k,
                        reversed,
                        ..form
                    };
                    let check = s.check();
                    let end = usize::from(reversed);
                    let tol = radius_tol(&check);
                    let from = check.limit_start(end, tol).map(|(from, _)| from);
                    assert_eq!(check.stops_straight(end), e == 0.0, "{s:?}");
                    if e.abs() > 1e-12 {
                        assert_eq!(from, None, "{s:?}");
                        continue;
                    }
                    let (v, _) = verdict_in(&check, Proofs::Prove);
                    if k.abs() > 1.0 {
                        let test = ShapeTest::Radius;
                        let at = if reversed { form.long } else { 0.0 };
                        let tight = ShapeVerdict::Fails { test, at };
                        assert_eq!(v, tight, "{s:?}");
                        assert_eq!(verdict_in(&check, Proofs::Sample).0, tight, "sampled {s:?}");
                        // nothing is passed over beside it
                        let mut budget = Budget::new(1_000);
                        let past = check.proved_from_stop(end, tol, &mut budget, &Stop::new());
                        assert!(matches!(past, Ok(None)), "{s:?}: {past:?}");
                        continue;
                    }
                    if e != 0.0 {
                        // a cusp in the stored numbers, however small: proving leaves it open
                        // (row `PF6654`) and sampling passes nothing over for it
                        let test = ShapeTest::Radius;
                        let open =
                            matches!(v, ShapeVerdict::Undecided { test: t, .. } if t == test);
                        assert!(open, "{s:?}: {v:?}");
                        continue;
                    }
                    assert_eq!(v, ShapeVerdict::Passes, "{s:?}");
                    let (v, _) = verdict_in(&check, Proofs::Sample);
                    assert_eq!(v, ShapeVerdict::Passes, "sampled {s:?}");
                    let from = from.unwrap();
                    assert!(from <= 1e-12 * form.long, "{s:?}: {from:e}");
                }
            }
        }
    }

    /// Row `PF2421` (ruling 12-09): the three rib edges of a kinked concave N x N fill
    /// (`curved_step`'s block on a cylinder of radius 20, the three corner edges only, `K`
    /// chamfered 0.3 and `A`, `B` rounded 0.5), as built: each leaves `fa` or `fb` at zero
    /// speed, a regular curve reparametrised there (`C'' x C''' = 0`). `A`'s and `B`'s are
    /// rational (degrees 9 and 11, their round's arcs), `K`'s the line between `fa` and `fb`
    /// (degree 6, weights within an ulp of 1, stopped at both ends). Before the ruling test
    /// 14 failed at each stopped end. Its limit along the curve is above the tolerance, but the
    /// stored numbers only round to a stop, so proving leaves the end undecided (row `PF6654`:
    /// a real tight turn can be stored so).
    #[test]
    fn a_kinked_fills_rib_edges_are_left_open_when_proving() {
        // (degree, points, weights)
        let ribs: [(usize, Vec<[f64; 3]>, Vec<f64>); 3] = [
            (
                9,
                vec![
                    [4.493588689617926, 1.0, 0.2999999999999998],
                    [4.493588689617925, 1.0, 0.2999999999999998],
                    [4.512676056324827, 1.0, 0.2999999999999998],
                    [4.549852412736032, 1.0, 0.2999999999999998],
                    [4.609987417384471, 0.9962820085404492, 0.2999999999999998],
                    [4.699702154511103, 0.9811315250588035, 0.2999999999999998],
                    [4.816238526662224, 0.9351193853384323, 0.29999999999999993],
                    [4.930018360993571, 0.8305412704273166, 0.2999999999999998],
                    [4.989447189121223, 0.6678767248632366, 0.2999999999999999],
                    [4.993424297044027, 0.5128205128205099, 0.2999999999999998],
                ],
                vec![
                    1.0,
                    1.0,
                    1.0157713958866983,
                    1.0337958483286394,
                    1.0399442571530015,
                    1.0245936352974496,
                    0.995419293689759,
                    0.9799532782237436,
                    1.0,
                    1.0,
                ],
            ),
            (
                11,
                vec![
                    [4.456618411224503, 1.2999999999999996, 0.0],
                    [4.456618411224503, 1.2999999999999996, 0.0],
                    [
                        4.4693111107105885,
                        1.3008480666569677,
                        -1.8218859545819483e-16,
                    ],
                    [
                        4.494168879475174,
                        1.3025089461947665,
                        -5.389922826808115e-16,
                    ],
                    [
                        4.532783490752804,
                        1.3050889934362728,
                        -0.0014636350060772995,
                    ],
                    [4.587847110401429, 1.3087680862791438, -0.007316286331249352],
                    [4.661134111410145, 1.3136647800055505, -0.023442412088333697],
                    [4.750073868612196, 1.319607317496853, -0.059891026116229436],
                    [4.843169322243192, 1.3258275191353082, -0.12898488806728053],
                    [4.91869675288796, 1.3308739078634522, -0.23690069829142268],
                    [4.955506062794355, 1.3333333333333328, -0.37143513069335593],
                    [4.955506062794355, 1.3333333333333333, -0.5],
                ],
                vec![
                    1.0,
                    1.0,
                    1.010650662502307,
                    1.0248515458387166,
                    1.0351976475428772,
                    1.0354648837897187,
                    1.0235810482743035,
                    1.004002579314913,
                    0.9874174639651594,
                    0.9856946079199355,
                    1.0,
                    1.0,
                ],
            ),
            (
                6,
                vec![
                    [4.456618411224504, 1.2999999999999998, 0.0],
                    [4.456618411224505, 1.3, 0.0],
                    [4.464012466903188, 1.2399999999999998, 0.05999999999999998],
                    [4.475103550421216, 1.1500000000000001, 0.14999999999999997],
                    [4.486194633939242, 1.06, 0.23999999999999988],
                    [4.493588689617927, 1.0, 0.2999999999999999],
                    [4.493588689617926, 1.0, 0.2999999999999999],
                ],
                vec![
                    1.0,
                    0.9999999999999999,
                    1.0,
                    1.0,
                    1.0,
                    0.9999999999999999,
                    1.0,
                ],
            ),
        ];
        for (p, pts, w) in ribs {
            let mut knots = vec![0.0; p + 1];
            knots.extend(vec![1.0; p + 1]);
            let check = ShapeCheck {
                curve: Arc::new(
                    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts, Some(w)).unwrap(),
                ),
                ends: [EndSupport::FacesTangent; 2],
                res: Resolution::DEFAULT,
            };
            let mut budget = Budget::new(1_000_000);
            let v = check.run(&mut budget, &Stop::new()).unwrap();
            let test = ShapeTest::Radius;
            let open = matches!(v, ShapeVerdict::Undecided { test: t, .. } if t == test);
            assert!(open, "degree {p}: {v:?}");
        }
    }

    /// A Bezier of `points` and weights 1, or the given ones, whose start lies on an edge of
    /// tangent faces; turned round where `reversed`, so that the end does.
    fn leaves_at_rest(points: &[[f64; 3]], weights: Option<&[f64]>, reversed: bool) -> ShapeCheck {
        let (mut points, mut weights) = (points.to_vec(), weights.map(<[f64]>::to_vec));
        let mut ends = [EndSupport::FacesTangent, EndSupport::Free];
        if reversed {
            points.reverse();
            ends.reverse();
            if let Some(w) = &mut weights {
                w.reverse();
            }
        }
        let p = points.len() - 1;
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        let knots = KnotVector::new(p, knots).unwrap();
        ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, points, weights).unwrap()),
            ends,
            res: Resolution::DEFAULT,
        }
    }

    /// The verdict proving, as `"open"` (test 14 undecided), `"tight"` (test 14 failed at the end
    /// the curve rests at) or `"other"`.
    fn at_rest(check: &ShapeCheck, reversed: bool) -> &'static str {
        match verdict_in(check, Proofs::Prove).0 {
            ShapeVerdict::Undecided {
                test: ShapeTest::Radius,
                ..
            } => "open",
            ShapeVerdict::Fails {
                test: ShapeTest::Radius,
                at,
            } if (at == 1.0) == reversed && (at == 0.0) != reversed => "tight",
            _ => "other",
        }
    }

    /// Row `PF9038`: the first points of the two edges found too sharp at the corner of `PF2421`'s
    /// step (its chamfer 1.8 and 2.0; degree 11, rational). Each starts at rest and bends only by
    /// the rounding of its points, by `1.4e-12` and `1.8e-12` of `|C''|^2`: past the pin's zero,
    /// so test 14 failed there. The turn is within their rounding, so it is left open. The same
    /// points with the fourth put aside by `1e-12` turn by themselves, and fail as before (proving:
    /// the sampled search misses a turn that small, as it did before).
    #[test]
    fn a_start_at_rest_bent_by_rounding_alone_is_no_finding() {
        let weights = [
            1.0,
            1.0,
            1.010650662502307,
            1.0248515458387166,
            1.0351976475428772,
            1.0354648837897187,
            1.0235810482743035,
            1.004002579314913,
            0.9874174639651594,
            0.9856946079199355,
            1.0,
            1.0,
        ];
        let step = [
            [
                [4.2979273498477095, 2.799999999999999, 0.0],
                [4.2979273498477095, 2.7999999999999994, 0.0],
                [
                    4.310516525796939,
                    2.8018266051073146,
                    -1.8218859545819483e-16,
                ],
                [
                    4.335171550917929,
                    2.8054038841118043,
                    -5.389922826808115e-16,
                ],
                [4.373471215706977, 2.810960908939664, -0.0014636350060772995],
                [
                    4.4280857283185755,
                    2.8188851089089257,
                    -0.0073162863312493534,
                ],
                [4.500774989692919, 2.829431833858109, -0.023442412088333697],
                [
                    4.5889893410628435,
                    2.8422311453778373,
                    -0.059891026116229436,
                ],
                [4.681325494386158, 2.8556285027529715, -0.12898488806728053],
                [4.7562369121206265, 2.8664976477058963, -0.23690069829142266],
                [4.792745999843799, 2.8717948717948705, -0.37143513069335593],
                [4.792745999843799, 2.8717948717948705, -0.5],
            ],
            [
                [4.2678488679977, 3.0000000000000004, 0.0],
                [4.267848867997701, 3.000000000000001, 0.0],
                [
                    4.280418421979585,
                    3.0019570769006956,
                    -1.8218859545819486e-16,
                ],
                [
                    4.305035018842857,
                    3.0057898758340778,
                    -5.389922826808117e-16,
                ],
                [
                    4.343274988321039,
                    3.0117438310067843,
                    -0.0014636350060772993,
                ],
                [4.397804376680868, 3.0202340452595644, -0.007316286331249352],
                [4.470380341814156, 3.0315341077051183, -0.023442412088333697],
                [4.558457198948637, 3.04524765576197, -0.05989102611622944],
                [4.65064943363958, 3.059601967235328, -0.12898488806728053],
                [4.725444091595765, 3.071247479684891, -0.23690069829142266],
                [4.761896274869431, 3.076923076923076, -0.37143513069335593],
                [4.761896274869431, 3.076923076923076, -0.5],
            ],
        ];
        for points in step {
            for reversed in [false, true] {
                let check = leaves_at_rest(&points, Some(&weights), reversed);
                assert_eq!(at_rest(&check, reversed), "open", "reversed {reversed}");
                let sampled = verdict_in(&check, Proofs::Sample).0;
                assert!(
                    !matches!(sampled, ShapeVerdict::Fails { .. }),
                    "{sampled:?}"
                );
                let mut aside = points;
                aside[3][1] += 1e-12;
                let check = leaves_at_rest(&aside, Some(&weights), reversed);
                assert_eq!(at_rest(&check, reversed), "tight", "reversed {reversed}");
            }
        }
    }

    /// Row `PF9038`: how much turn at a start at rest is left open, on `3 u^2` along a line and a
    /// fourth point `off` it, `off` a multiple of the roundoff of the curve's place. A start that
    /// turns by itself is found just past what rounding explains, and never passes under it,
    /// wherever the curve lies: far out more is left open, as more is rounded there. The first
    /// leg is one unit in the last place, not zero, so no growth from a clean stop is read.
    #[test]
    fn a_true_turn_at_rest_is_found_past_the_rounding_and_never_passes_under_it() {
        for degree in [4_u32, 7, 11] {
            for place in [4.0_f64, 1024.0, 1_048_576.0] {
                let ulp = place * f64::EPSILON;
                // the start twice, then along x as `t^2` does, bending up gently from the fifth
                let n = f64::from(degree);
                let points = |off: f64| -> Vec<[f64; 3]> {
                    (0..=degree)
                        .map(f64::from)
                        .map(|i| {
                            // whole steps in x, so that every place holds them exactly
                            let x = place + i * (i - 1.0) * 0.5;
                            let y = if i == 1.0 {
                                ulp
                            } else if i == 3.0 {
                                off
                            } else if i > 3.0 {
                                (i - 3.0) * (i - 2.0) * 0.5
                            } else {
                                0.0
                            };
                            [x, place + y, 0.0]
                        })
                        .collect()
                };
                for reversed in [false, true] {
                    let read = |units: f64| {
                        let check = leaves_at_rest(&points(units * ulp), None, reversed);
                        at_rest(&check, reversed)
                    };
                    let what = format!("degree {degree} place {place} reversed {reversed}");
                    // What the roundings can make of the fourth point's place: half a unit for
                    // each of `degree + 4`, on the fourth point once and on the first three
                    // `1 + 3 + 3` times (a third difference). Near the origin the pin's zero is
                    // wider: `C'' x C'''` within `1e-12 |C''|^2`.
                    let rounded = 4.0 * (n + 4.0);
                    let zero = EFF_ZERO / ((n - 2.0) * ulp);
                    let expected = rounded.max(zero);
                    let (mut open, mut found) = (0.0, 1.0);
                    assert_eq!(read(open), "open", "{what}");
                    while read(found) == "open" && found < 1e5 {
                        (open, found) = (found, 2.0 * found);
                    }
                    while found - open > 1.0 {
                        let mid = (0.5 * (open + found)).floor();
                        if read(mid) == "open" {
                            open = mid;
                        } else {
                            found = mid;
                        }
                    }
                    println!("{what}: found from {found}, expected {expected}");
                    assert!(
                        (found - expected).abs() <= 8.0 + 0.1 * expected,
                        "{what}: {found} for {expected}"
                    );
                    for units in [found, found + 1.0, 2.0 * found, 16.0 * found] {
                        assert_eq!(read(units), "tight", "{what}: {units}");
                    }
                    for k in 0..16 {
                        let units = open * f64::from(k) / 16.0;
                        assert_eq!(read(units), "open", "{what}: {units}");
                    }
                }
            }
        }
    }

    /// Row `PF9038` (its review): a curve far from the origin whose first leg, `delta / 5`, may be
    /// rounding there: `x = delta t + 0.001 t^2`, `y = b t^3 + t^5`. It bends tightly well inside,
    /// at `t = 0.1` to a radius of 4.98e-5 and at 0.0524 to 6.19e-6, against a tolerance of 1e-4. The end is in
    /// doubt; the bend is not, and lies in the piece that doubt passed over, so it is found.
    #[test]
    fn a_tight_bend_beside_an_end_in_doubt_is_found() {
        for (delta, b) in [(1e-5, 1e-8), (1e-6, 0.0)] {
            let points: Vec<[f64; 3]> = (0..=5)
                .map(f64::from)
                .map(|i| {
                    let x = delta * i / 5.0 + 0.001 * i * (i - 1.0) / 20.0;
                    let last = if i == 5.0 { 1.0 } else { 0.0 };
                    let y = b * i * (i - 1.0) * (i - 2.0) / 60.0 + last;
                    [x, y, 1_073_741_824.0]
                })
                .collect();
            for reversed in [false, true] {
                let whole = leaves_at_rest(&points, None, reversed);
                // the same curve with a break before the bend, which the doubt never passes
                let at = if reversed { 0.98 } else { 0.02 };
                let broken = ShapeCheck {
                    curve: Arc::new(whole.curve.insert_knot(at, 1).unwrap()),
                    ..whole.clone()
                };
                for (check, proofs) in [
                    (&whole, Proofs::Prove),
                    (&whole, Proofs::Sample),
                    (&broken, Proofs::Prove),
                    (&broken, Proofs::Sample),
                ] {
                    let spans = check.curve.knots().len() - 11;
                    let what =
                        format!("delta {delta} reversed {reversed} {proofs:?} spans {spans}");
                    // the sampled search also reads the curve slow at the break: passed over here
                    let mut slow = |test: ShapeTest, _: f64, _: &mut Budget| {
                        Ok(match test {
                            ShapeTest::Speed => Pass::Run,
                            _ => Pass::No,
                        })
                    };
                    let mut budget = Budget::new(1_000_000);
                    let d = check.run_passing_in(proofs, &mut slow, &mut budget, &Stop::new());
                    let (v, _) = d.settle_with(|_| {}).unwrap();
                    let ShapeVerdict::Fails { test, at } = v else {
                        panic!("{what}: {v:?}");
                    };
                    println!("{what}: {test:?} at {at}");
                    assert_eq!(test, ShapeTest::Radius, "{what}");
                    let u = if reversed { 1.0 - at } else { at };
                    // the radius by hand there
                    let (dx, dy) = (delta + 0.002 * u, 3.0 * b * u * u + 5.0 * u * u * u * u);
                    let (ddx, ddy) = (0.002, 6.0 * b * u + 20.0 * u * u * u);
                    let speed = hypot(dx, dy);
                    let radius = speed * speed * speed / (dx * ddy - dy * ddx).abs();
                    assert!(radius < 1.0001e-4, "{what}: {radius:e} at {at}");
                }
            }
        }
    }

    /// A joint reads from the stored numerators, not from the rounded points. 441000 / 0.7
    /// rounds to 630000, which hides the outgoing leg's rise of about 4e-11 over 1e-9: the
    /// curve turns by more than 2 degrees there, and its rounded points do not.
    #[test]
    fn a_rational_joint_turns_as_its_stored_numerators_do() {
        let c = NurbsCurve::from_homogeneous(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 2., 2., 2.]).unwrap(),
            vec![
                [-1., 630_000., 0.],
                [-1e-9, 630_000., 0.],
                [0., 630_000., 0.],
                [7e-10, 441_000., 0.],
                [1., 630_000., 0.],
            ],
            vec![1., 1., 1., 0.7, 1.],
        )
        .unwrap();
        assert_eq!(c.points()[2][1], c.points()[3][1]);
        let [left, right] = joint_tangents(&c, 1., 3, 2).unwrap();
        // 441000 less 630000 times the double 0.7, exactly, times the degree
        assert!(
            right.y.lo > 5.5e-11 && right.y.hi < 5.7e-11,
            "{:?}",
            right.y
        );
        assert!(matches!(
            tangents_corner(left, right),
            Corner::Fails(ShapeTest::Kink)
        ));
        assert_eq!(unsmooth_corners(&Curve::Nurbs(Arc::new(c))), [1.]);
    }

    /// Whether `c`'s joint at `k` (held the degree times) is smooth by the exact angle of the
    /// curve its stored numerators give: de Boor in rationals on the numerators and weights,
    /// then the quotient rule. Asserts that the tangents read there hold the exact ones and
    /// that the verdict is decided, and is that.
    fn exact_joint(c: NurbsCurve<3>, k: f64) -> bool {
        use scx_testkit::Rat;
        use scx_testkit::data::CurveData;
        use scx_testkit::nurbs::Side;

        let sum = |a: &[Rat; 3], b: &[Rat; 3]| {
            let [x, y, z] = [0, 1, 2].map(|i| &a[i] * &b[i]);
            &(&x + &y) + &z
        };
        let ones = vec![1.0; c.points().len()];
        let stored = c.weighted_points().unwrap_or_else(|| c.points()).iter();
        let exact = CurveData {
            degree: c.degree(),
            knots: c.knots().to_vec(),
            points: stored
                .zip(c.weights().unwrap_or(&ones))
                .map(|(&[x, y, z], &w)| [x, y, z, w])
                .collect(),
            weights: None,
        }
        .exact()
        .unwrap();
        let r = c.knots().iter().position(|&u| u == k).unwrap();
        let got = joint_tangents(&c, k, r, c.degree()).unwrap();
        let [db, da] = [(Side::Below, got[0]), (Side::Above, got[1])].map(|(side, got)| {
            let d = exact.derivs(k, side, 1).unwrap();
            let (a, da) = (&d[0].exact, &d[1].exact);
            // C' = (A' w - A w') / w^2
            let want = [0, 1, 2].map(|i| {
                let top = &(&da[i] * &a[3]) - &(&a[i] * &da[3]);
                top.checked_div(&(&a[3] * &a[3])).unwrap()
            });
            for (e, x) in [got.x, got.y, got.z].iter().zip(&want) {
                let holds = Rat::from_f64(e.lo).is_none_or(|lo| lo <= *x)
                    && Rat::from_f64(e.hi).is_none_or(|hi| *x <= hi);
                assert!(holds, "{c:?} {side:?}: {e:?}");
            }
            want
        });
        let dot = sum(&da, &db);
        let tol = Rat::from_f64(COSINE_TOL).unwrap();
        let limit = &(&tol * &tol) * &(&sum(&da, &da) * &sum(&db, &db));
        let smooth = dot > Rat::zero() && &dot * &dot >= limit;
        let curve = Curve::Nurbs(Arc::new(c));
        let verdict = (inner_knots(&curve).find(|&(at, _)| at == k))
            .and_then(|(_, corner)| corner)
            .unwrap();
        match verdict {
            Corner::Smooth => assert!(smooth, "a kink passes: {curve:?}"),
            Corner::Fails(_) => assert!(!smooth, "a smooth joint fails: {curve:?}"),
            Corner::Undecided(_) => panic!("open: {curve:?}"),
        }
        smooth
    }

    /// Joints far from the origin, plain and with unlike weights, uneven knots, degrees 1 to 5,
    /// written by their points or by their numerators: each reads as the exact curve does.
    #[test]
    fn a_far_joint_reads_as_its_exact_curve_does() {
        let (k, unlike) = (1.3, [0.7, 41.0, 1e-3, 1.3, 0.3]);
        let mut seen = [0; 2];
        for degree in 1..=5 {
            let mut knots = vec![0.0; degree + 1];
            knots.push(0.3);
            knots.extend(vec![k; degree]);
            knots.push(1.301);
            knots.extend(vec![9.0; degree + 1]);
            let count = 2 * degree + 3;
            let weights: Vec<f64> = (0..count).map(|j| unlike[j % 5]).collect();
            for (h, far) in [
                (5e-6, 0.0),
                (1e-9, 630_000.0),
                (5e-6, 630_000.0),
                (1.0, 1e7),
            ] {
                for degrees in [0.0_f64, 0.9, 1.1, 90.0] {
                    let (sin, cos) = scx_num::fmath::sin_cos(degrees.to_radians());
                    let points: Vec<[f64; 3]> = (0..count)
                        .map(|j| {
                            let s = h * (j as f64 - (degree + 1) as f64);
                            let (c, n) = if s > 0.0 { (cos, sin) } else { (1.0, 0.0) };
                            [
                                far + s * (2.0 * c + 3.0 * n) / 7.0,
                                -0.7 * far + s * (3.0 * c - 6.0 * n) / 7.0,
                                0.1 * far + s * (6.0 * c + 2.0 * n) / 7.0,
                            ]
                        })
                        .collect();
                    let kv = || KnotVector::new(degree, knots.clone()).unwrap();
                    let plain = NurbsCurve::new(kv(), points.clone(), None).unwrap();
                    let by_points = NurbsCurve::new(kv(), points, Some(weights.clone())).unwrap();
                    // the numerators a hair off the products, as an operation leaves them
                    let stored = by_points.weighted_points().unwrap().iter();
                    let numerators = stored.map(|q| q.map(f64::next_up)).collect();
                    let by_numerators =
                        NurbsCurve::from_homogeneous(kv(), numerators, weights.clone()).unwrap();
                    for c in [plain, by_points, by_numerators] {
                        seen[usize::from(exact_joint(c, k))] += 1;
                    }
                }
            }
        }
        assert!(seen.iter().all(|&n| n > 60), "{seen:?}");
    }

    /// Ordinary weights 1, 3, 1 and handles of 1e-5: the joint's numerator `3 y` rounds, so the
    /// joint lies a third of `u` above its rounded point. With the leg after it 1499 `u` down
    /// the rounded points turn by less than a degree and the curve by more; 1500 `u` up, the
    /// other way round. Either way along, the check and the corner list answer for the curve.
    #[test]
    fn a_joint_near_the_limit_turns_as_its_numerators_do_not_as_its_points() {
        let u = 1.0_f64 / 8_589_934_592.0; // 2^-33, a unit in the last place of y
        let (y, h) = (524_288.0 + u, 1e-5_f64);
        for (leg, smooth) in [(-1499.0, false), (1500.0, true)] {
            let up = y + leg * u;
            let mut points = [
                [-0.01, y],
                [-0.005, y],
                [-h, y],
                [0.0, y],
                [h, up],
                [0.005, y + 500.0 * leg * u],
                [0.01, y + 1000.0 * leg * u],
            ]
            .map(|[x, y]| [x, y, 0.0]);
            // the rounded points alone say the opposite
            let turn = (up - y) / h;
            let limit = (1.0 - COSINE_TOL * COSINE_TOL).sqrt() / COSINE_TOL;
            assert_eq!(turn.abs() < limit, !smooth);
            for _ in 0..2 {
                points.reverse();
                let knots =
                    KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.]).unwrap();
                let weights = vec![1., 1., 1., 3., 1., 1., 1.];
                let c = NurbsCurve::new(knots, points.to_vec(), Some(weights)).unwrap();
                assert_eq!(exact_joint(c.clone(), 1.0), smooth, "{leg}");
                let check = ShapeCheck {
                    curve: Arc::new(c),
                    ends: [EndSupport::Free; 2],
                    res: Resolution::DEFAULT,
                };
                let got = check.run(&mut Budget::new(100_000), &Stop::new()).unwrap();
                let kink = ShapeVerdict::Fails {
                    test: ShapeTest::Kink,
                    at: 1.0,
                };
                assert_eq!(got == kink, !smooth, "{leg}: {got:?}");
                let list = unsmooth_corners(&Curve::Nurbs(check.curve));
                assert_eq!(list.is_empty(), smooth, "{leg}");
            }
        }
    }

    /// PF3663: at an inner knot held the degree times, [`joint_tangents`] (read from the
    /// control points) encloses each one-sided first derivative the basis gives, and the
    /// kink test reads the same verdict from it as from [`corner`]'s jets: a smooth joint, a
    /// kinked one, and a rational one with uneven weights, at degrees 2 and 3.
    #[test]
    fn a_joint_s_tangents_read_from_its_points_hold_the_basis_derivatives() {
        let mut n = 0;
        for p in [2_usize, 3] {
            // three spans either side of the joint at 1.0 (held p times), so the points on
            // each side are p apart from the joint's
            let mut knots = vec![0.0; p + 1];
            knots.extend(vec![0.4; 1]);
            knots.extend(vec![1.0; p]);
            knots.extend(vec![1.7; 1]);
            knots.extend(vec![2.0; p + 1]);
            let count = knots.len() - p - 1;
            let r = knots.iter().position(|&u| u == 1.0).unwrap();
            for (turn, weighted) in [(0.0, false), (0.6, false), (0.0, true), (0.6, true)] {
                let pts: Vec<[f64; 3]> = (0..count)
                    .map(|j| {
                        let x = j as f64 - (r - 1) as f64;
                        // straight through the joint's point, then turned by `turn` after it
                        if x > 0.0 {
                            [x, turn * x, 0.3 * x * x]
                        } else {
                            [x * 0.7, 0.0, x * 0.21]
                        }
                    })
                    .collect();
                let w = weighted.then(|| (0..count).map(|j| 1.0 + 0.25 * j as f64).collect());
                // a smooth joint needs the legs either side parallel: the polynomial curve's
                // spans meet at the joint with tangents along (P[r-1]-P[r-2]) and
                // (P[r]-P[r-1]), here (0.7, 0, 0.21) and (1, turn, 0.3): parallel at `turn` 0
                let c =
                    NurbsCurve::new(KnotVector::new(p, knots.clone()).unwrap(), pts, w).unwrap();
                let [below, above] = joint_tangents(&c, 1.0, r, p).unwrap();
                for (side, t) in [(Approach::Below, below), (Approach::Above, above)] {
                    let (_, [d]) = c.jet::<1>(1.0, side).unwrap();
                    for (x, e) in d.iter().zip([t.x, t.y, t.z]) {
                        assert!(e.lo <= *x && *x <= e.hi, "{p} {turn} {weighted} {x} {e:?}");
                    }
                }
                let curve = Curve::Nurbs(Arc::new(c));
                let fast = std::mem::discriminant(&tangents_corner(below, above));
                assert_eq!(
                    matches!(tangents_corner(below, above), Corner::Smooth),
                    turn == 0.0
                );
                assert_eq!(fast, std::mem::discriminant(&corner(&curve, 1.0)));
                n += 1;
            }
        }
        assert_eq!(n, 8);
        // the smooth joint reads no corner, the turned one does
        let c = |turn: f64| {
            let knots = vec![0., 0., 0., 1., 1., 2., 2., 2.];
            let pts = vec![
                [-2., 0., 0.],
                [-1., 0., 0.],
                [0., 0., 0.],
                [1., turn, 0.],
                [2., turn, 0.],
            ];
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, None).unwrap(),
            ))
        };
        assert!(unsmooth_corners(&c(0.0)).is_empty());
        assert_eq!(unsmooth_corners(&c(1.0)), vec![1.0]);
    }
}
