// Written for solidcorex. Apache-2.0.
//! The gaps against closed forms: across tangency and near-zero gaps, every bracket holds
//! the truth, and an aimed width is met.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};

use super::*;
use crate::{Cone, Cylinder, Plane, Sphere, Torus, pcurve_of};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn frame_at(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// A tilted frame away from the origin, so no case leans on a world axis.
fn tilted() -> Frame {
    frame_at(
        Point3::new(1.0, 2.0, -3.0),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
}

/// The point at local `(x, y, z)` of `f`.
fn at(f: &Frame, x: f64, y: f64, z: f64) -> Point3 {
    f.origin() + *f.x() * x + *f.y() * y + *f.z() * z
}

fn circle(f: &Frame, centre: (f64, f64, f64), r: f64) -> Curve {
    let fr = frame_at(at(f, centre.0, centre.1, centre.2), *f.z(), *f.x());
    Curve::Circle(Circle::new(fr, mm(r), Sense::Forward).unwrap())
}

fn line(p: Point3, d: Vec3) -> Curve {
    Curve::Line(Line::new(p, d).unwrap())
}

fn plane(f: Frame) -> Surface {
    Surface::Plane(Plane::new(f))
}

fn cylinder(f: Frame, r: f64) -> Surface {
    Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap())
}

fn sphere(f: Frame, r: f64) -> Surface {
    Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap())
}

const W: f64 = 1e-9;

/// The bracket holds `truth` (with the rounding of computing `truth` itself) and is at most
/// `W` wide.
fn holds(b: Bracket, truth: f64) {
    let slack = 1e-12 * (1.0 + truth.abs());
    assert!(
        b.lower() <= truth + slack && truth <= b.upper() + slack,
        "{b:?} does not hold {truth}"
    );
    assert!(b.width() <= W, "{b:?} wider than {W}");
}

fn gap(c: &Curve, o: Extent1d, s: &Surface) -> Bracket {
    let mut budget = Budget::new(1_000_000);
    curve_surface_gap(c, &o, s, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
}

#[test]
fn a_line_above_a_plane_is_its_height() {
    let f = tilted();
    let s = plane(f);
    let c = line(at(&f, 0.0, 0.0, 2.5), *f.x() + *f.y() * 0.5);
    holds(gap(&c, over(-3.0, 4.0), &s), 2.5);
    // A slant line from the plane: the far end.
    let d = line(at(&f, 0.0, 0.0, 0.0), *f.x() + *f.z() * 0.25);
    holds(gap(&d, over(0.0, 2.0), &s), 0.5);
}

#[test]
fn a_circle_in_its_plane_has_no_gap() {
    let f = tilted();
    let b = gap(
        &circle(&f, (0.3, -0.2, 0.0), 2.0),
        over(0.0, TAU),
        &plane(f),
    );
    holds(b, 0.0);
    assert!(b.upper() < 1e-12, "{b:?}");
}

#[test]
fn a_tilted_circle_strays_by_its_tilt() {
    let f = tilted();
    let (r, a) = (3.0, 0.4_f64);
    let z = *f.z() * fmath::cos(a) + *f.y() * fmath::sin(a);
    let c = Curve::Circle(
        Circle::new(
            frame_at(at(&f, 1.0, 1.0, 0.0), z, *f.x()),
            mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    holds(gap(&c, over(0.0, TAU), &plane(f)), r * fmath::sin(a));
    // Over a part away from the extremes: its far end.
    holds(
        gap(&c, over(0.0, 1.0), &plane(f)),
        r * fmath::sin(a) * fmath::sin(1.0),
    );
}

#[test]
fn a_coaxial_circle_on_a_cylinder_closes_at_once() {
    let f = tilted();
    let s = cylinder(f, 2.0);
    let b = gap(&circle(&f, (0.0, 0.0, 1.5), 2.0), over(0.0, TAU), &s);
    holds(b, 0.0);
    assert!(b.upper() < 1e-12, "{b:?}");
    holds(
        gap(&circle(&f, (0.0, 0.0, -4.0), 2.75), over(0.0, TAU), &s),
        0.75,
    );
    let mut budget = Budget::new(1_000_000);
    let one = curve_surface_gap(
        &circle(&f, (0.0, 0.0, 1.5), 2.0),
        &over(0.0, TAU),
        &s,
        Aim::Width(W),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(budget.used() < 64, "{} units for {one:?}", budget.used());
}

#[test]
fn an_off_axis_circle_touches_a_cylinder_inside() {
    // Radius r, centre e off the axis: rho runs over [r - e, r + e], so the gap e is reached
    // at two interior points and the circle crosses the cylinder between them.
    let f = tilted();
    let (r, e) = (2.0, 1e-3);
    holds(
        gap(
            &circle(&f, (e, 0.0, 0.5), r),
            over(0.0, TAU),
            &cylinder(f, r),
        ),
        e,
    );
    // Near zero.
    let e = 1e-7;
    holds(
        gap(
            &circle(&f, (0.0, e, 0.5), r),
            over(0.0, TAU),
            &cylinder(f, r),
        ),
        e,
    );
}

#[test]
fn a_tangent_line_leaves_a_cylinder_at_its_ends() {
    let f = tilted();
    let (r, l) = (1.5, 2.0);
    let c = line(at(&f, r, 0.0, 0.7), *f.y());
    holds(
        gap(&c, over(-l, l), &cylinder(f, r)),
        (r * r + l * l).sqrt() - r,
    );
    // Along the axis: constant.
    let d = line(at(&f, r + 0.25, 0.0, 0.0), *f.z());
    holds(gap(&d, over(-5.0, 5.0), &cylinder(f, r)), 0.25);
}

/// Row PF2235 (`pt-e3856ff3`): a seam line one zone off a 31 mm cylinder, parallel to its
/// axis. The search's bracket stopped 8.8e-13 wide, straddling an allowance 1.5e-14 past the
/// gap; the closed form holds it to its own last digits, so both allowances 16 units
/// either side decide, with no search: two reads' charge at most (the interval read, then the
/// exact one).
#[test]
fn a_seam_line_a_hair_off_a_cylinder_decides_at_its_last_digits() {
    let f = frame_at(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let r = 31.0 - 1e-5;
    // exact: 31 and r are within a factor of two (Sterbenz)
    let truth = 31.0 - r;
    let c = line(Point3::new(31.0, 0.0, -2.0), Vec3::new(0.0, 0.0, 4.0));
    let s = cylinder(f, r);
    let ask = |aim: Aim| {
        let mut budget = Budget::new(1_000_000);
        let b = curve_surface_gap(&c, &over(0.0, 1.0), &s, aim, &mut budget, &Stop::new()).unwrap();
        assert!(budget.used() <= 6, "{b:?}: {} units", budget.used());
        b
    };
    // A width the intervals meet: their bracket.
    let b = ask(Aim::Width(W));
    assert!(b.lower() <= truth && truth <= b.upper(), "{b:?} {truth}");
    assert!(b.width() <= W, "{b:?}");
    // Allowances the intervals cannot decide: the exact sums'.
    let past = truth * (1.0 + 16.0 * f64::EPSILON);
    let b = ask(Aim::Against(past));
    assert!(b.lower() <= truth && truth <= b.upper(), "{b:?} {truth}");
    assert!(b.width() <= 16.0 * f64::EPSILON * truth, "{b:?}");
    assert_eq!(b.exceeds(past), Some(false));
    let short = truth * (1.0 - 16.0 * f64::EPSILON);
    assert_eq!(ask(Aim::Against(short)).exceeds(short), Some(true));
    // The same line through a tilted frame: still the gap, to well under the search's floor.
    let t = tilted();
    let d = line(at(&t, 31.0, 0.0, -2.0), *t.z() * 4.0);
    let mut budget = Budget::new(1_000_000);
    let aim = Aim::Against(truth);
    let b = curve_surface_gap(
        &d,
        &over(0.0, 1.0),
        &cylinder(t, r),
        aim,
        &mut budget,
        &Stop::new(),
    );
    // decided, or straddling only at its own last digits
    let b = match b {
        Ok(b) => b,
        Err(GapError::Undecided { reached, .. }) => reached,
        Err(e) => panic!("{e:?}"),
    };
    assert!(
        b.lower() <= truth + 1e-13 && truth - 1e-13 <= b.upper(),
        "{b:?} {truth}"
    );
    assert!(b.width() <= 1e-18, "{b:?}");
}

/// Row PF5872: a block's edge line at x = 0 under a face plane at x = 1e-5 (the case lab's
/// slab blocks, intersected `b` first): the gap is the resolution to the last bit. The
/// intervals' bracket, a few units of its last place wide, met the check's aim by its width
/// while straddling the allowance (`AtAllowance`, undecided under Prove); read in exact sums
/// it is the double 1e-5 itself, within an allowance of 1e-5 and past one a unit below.
#[test]
fn an_edge_exactly_the_resolution_off_a_plane_decides_at_the_allowance() {
    let f = frame_at(
        Point3::new(1e-5, 2.0, -1.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    );
    let c = line(Point3::new(0.0, 1.0, 1.0), Vec3::new(0.0, -1.0, 0.0));
    let s = plane(f);
    let ask = |aim: Aim| {
        let mut budget = Budget::new(1_000_000);
        let b = curve_surface_gap(&c, &over(0.0, 1.0), &s, aim, &mut budget, &Stop::new()).unwrap();
        assert!(budget.used() <= 6, "{b:?}: {} units", budget.used());
        b
    };
    let re = 1e-5;
    let b = ask(Aim::Decide {
        allowance: re,
        width: NEAR * re,
    });
    assert_eq!((b.lower(), b.upper()), (re, re), "{b:?}");
    assert_eq!(b.exceeds(re), Some(false));
    let below = re - re * f64::EPSILON;
    assert_eq!(ask(Aim::Against(below)).exceeds(below), Some(true));
    // A width the intervals meet and no allowance: their bracket, not read again.
    let b = ask(Aim::Width(W));
    assert!(b.lower() <= re && re <= b.upper(), "{b:?}");
}

/// A line across a cylinder or a sphere: `rho` is least inside the range, so the gap is
/// there (`r - h`) when the line runs deep, and at an end when it runs shallow and long.
#[test]
fn a_line_through_a_cylinder_or_sphere_is_farthest_at_its_middle_or_its_ends() {
    let f = tilted();
    let r = 1.5;
    for (h, l) in [(0.2, 2.0), (1.2, 2.0), (1.2, 0.5)] {
        let c = line(at(&f, -l, h, 0.3), *f.x());
        let far = (l * l + h * h).sqrt();
        let truth = (far - r).max(r - h);
        holds(gap(&c, over(0.0, 2.0 * l), &cylinder(f, r)), truth);
        let d = line(at(&f, -l, h, 0.0), *f.x());
        holds(gap(&d, over(0.0, 2.0 * l), &sphere(f, r)), truth);
        // One side of the middle only: the least is at the inner end.
        let near = (0.25 * l * l + h * h).sqrt();
        let half = (far - r).max(r - near);
        holds(gap(&c, over(0.0, 0.5 * l), &cylinder(f, r)), half);
    }
}

#[test]
fn circles_against_a_sphere() {
    let f = tilted();
    let r = 2.0;
    let s = sphere(f, r);
    // A latitude: on it.
    let h = 0.8_f64;
    let lat = circle(&f, (0.0, 0.0, h), (r * r - h * h).sqrt());
    holds(gap(&lat, over(0.0, TAU), &s), 0.0);
    // A great circle's radius off by 0.1.
    holds(
        gap(&circle(&f, (0.0, 0.0, 0.0), r + 0.1), over(0.0, TAU), &s),
        0.1,
    );
    // A tangent line through the pole: the ends.
    let l = 0.5;
    let t = line(at(&f, 0.0, 0.0, r), *f.x());
    holds(gap(&t, over(-l, l), &s), (r * r + l * l).sqrt() - r);
}

#[test]
fn a_cone_by_its_generator_and_by_its_apex() {
    let f = tilted();
    let (r, half) = (1.0, PI / 4.0);
    let s = Surface::Cone(Cone::new(f, mm(r), half, Sense::Forward).unwrap());
    let k = fmath::tan(half);
    // A coaxial circle: the generator's distance.
    let (z, rho) = (2.0, 2.5);
    let truth = (rho - r - k * z).abs() / (1.0 + k * k).sqrt();
    holds(
        gap(&circle(&f, (0.0, 0.0, z), rho), over(0.0, TAU), &s),
        truth,
    );
    // Behind the apex (at z = -1): the apex's distance.
    let (z, rho) = (-3.0, 0.5);
    let truth = (rho * rho + (z + 1.0) * (z + 1.0)).sqrt();
    holds(
        gap(&circle(&f, (0.0, 0.0, z), rho), over(0.0, TAU), &s),
        truth,
    );
}

/// A ruling of a wide cone (radius 1000, half-angle 60 degrees, the frame 575 from the apex)
/// over its last 1.7 mm to the apex, and to 1 um short of it: on the cone, so the gap is zero
/// to rounding. Where the ruling meets the axis `rho = sqrt(x^2 + y^2)` has no bounded
/// derivatives, so the bound through `perp` and `apex` stalled on floating point
/// (`Short::Precision`, 1.6e-3 wide, 165k units); through the curve's plane `g` is affine
/// and five points decide it (row PF2033).
#[test]
fn a_ruling_to_the_apex_of_a_wide_cone_is_on_it() {
    let f = frame_at(
        Point3::new(-570.0, 3.0, -2.0),
        Vec3::new(-1.0, 0.02, 0.01),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let (r, half) = (1000.0, PI / 3.0);
    let s = Surface::Cone(Cone::new(f, mm(r), half, Sense::Forward).unwrap());
    let apex = at(&f, 0.0, 0.0, -r / fmath::tan(half));
    let p0 = at(&f, r, 0.0, 0.0);
    let d = apex - p0;
    let len = d.length();
    let c = line(p0, d * (1.0 / len));
    for end in [len, len - 1e-3] {
        let mut budget = Budget::new(1_000);
        let b = curve_surface_gap(
            &c,
            &over(len - 1.7, end),
            &s,
            Aim::Width(0.5e-5),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(b.upper() <= 1e-8, "{b:?}");
        assert!(budget.used() <= 20, "{} units", budget.used());
    }
}

/// A short arc (0.44 mrad, 3 mm) of a 7000 mm circle in a plane through a 0.2 mm cylinder's
/// axis, touching the cylinder at one end and bowing out from it by its sagitta: the gap is
/// `R (1 - cos a)` at the far end. The circle's series sums terms of `R^2` to `rho^2`, so its
/// brackets stopped about 8e-6 wide (`Short::Precision` at a 5e-6 aim); the curve's jet
/// keeps `rho` to `eps R` and meets the aim (row PF2034).
#[test]
fn a_short_arc_of_a_huge_circle_along_a_thin_cylinder_is_its_sagitta() {
    let f = tilted();
    let r = 0.2;
    let s = cylinder(f, r);
    let big = 7000.0;
    let fr = frame_at(at(&f, r + big, 0.0, 0.0), -*f.y(), -*f.x());
    let c = Curve::Circle(Circle::new(fr, mm(big), Sense::Forward).unwrap());
    let a = 4.4e-4;
    let truth = big * 2.0 * fmath::sin(0.5 * a) * fmath::sin(0.5 * a);
    for aim in [Aim::Width(0.5e-5), Aim::Width(W)] {
        let mut budget = Budget::new(100_000);
        let b =
            curve_surface_gap(&c, &over(TAU - a, TAU), &s, aim, &mut budget, &Stop::new()).unwrap();
        let slack = 1e-9;
        assert!(
            b.lower() <= truth + slack && truth <= b.upper() + slack,
            "{b:?} does not hold {truth}"
        );
        assert!(b.width() <= 0.5e-5, "{b:?}");
    }
}

/// The series of a conic, in space and in a plane's parameters, hold the points its own formula
/// gives all round, either way round, for semi-axes from a micrometre to 1e10 mm and centres far
/// off; and the constant term is the stored centre, however long the axes (row PF10536).
#[test]
fn a_conics_series_holds_the_conic_and_its_centre_exactly() {
    use scx_curve::{Circle2, Curve2, Ellipse2};
    use scx_num::frame::Frame2;
    use scx_num::vector2d::{Point2, Vec2};

    let far = Frame::new(
        Point3::new(1e6, -1e6, 0.3),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
    .unwrap();
    let flat = Frame2::new(Point2::new(-7.0, 1e6), Vec2::new(0.6, 0.7)).unwrap();
    let meets = |a: Ivl, b: Ivl| a.lo <= b.hi && b.lo <= a.hi;
    for i in -3..=10 {
        let (a, b) = (fmath::powi(10.0, i), 0.37 * fmath::powi(10.0, 7 - i));
        for sense in [Sense::Forward, Sense::Reversed] {
            let space = [
                Curve::Circle(Circle::new(far, mm(a), sense).unwrap()),
                Curve::Ellipse(Ellipse::new(far, mm(a), mm(b), sense).unwrap()),
            ];
            let plane = [
                Curve2::Circle(Circle2::new(flat, mm(a), sense).unwrap()),
                Curve2::Ellipse(Ellipse2::new(flat, mm(a), mm(b), sense).unwrap()),
            ];
            for (c, p) in space.iter().zip(&plane) {
                let [k, x, y] = conic_parts(c).unwrap();
                let o = far.origin();
                assert_eq!(k, [o.x, o.y, o.z].map(Ivl::from));
                let uv = planar_conic(p).unwrap();
                for j in 0..24 {
                    let t = Ivl::from(TAU * f64::from(j) / 24.0);
                    let at = ivl3(c.point_over(t));
                    for n in 0..3 {
                        let on = Series::trig(k[n], x[n], y[n]).jet(t).f;
                        assert!(meets(on, at[n]), "{c:?} at {t:?}: {on:?}, {at:?}");
                    }
                    let q = p.point_over(t);
                    let on = [uv[0].jet(t).f, uv[1].jet(t).f];
                    assert!(meets(on[0], q.x) && meets(on[1], q.y), "{p:?} at {t:?}");
                }
            }
        }
    }
}

/// A short arc of a circle from 10 m to 10 km, along a cylinder, a sphere and a torus of 1000 mm,
/// touching at its middle and bowing out by a third of the allowance: within it, and moved off by
/// twice the allowance past it, at every end of the circle's axes and either way round. Its series
/// keeps more than half its digits up to some 1e6 mm and still reads 1000 mm no finer than 7e-6, so
/// the jet must be asked by what the aim needs (row PF10536).
#[test]
fn a_short_arc_of_a_large_circle_along_a_wide_wall_is_decided() {
    let f = tilted();
    let r = 1000.0;
    let walls = [
        cylinder(f, r),
        Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap()),
        Surface::Torus(Torus::new(f, mm(0.8 * r), mm(0.2 * r), Sense::Forward).unwrap()),
    ];
    let allowance = 1e-6;
    let (n, t) = (f.x().as_vec(), f.z().as_vec());
    for i in 0..=12 {
        let big = 1e4 * fmath::powf(10.0, 0.25 * f64::from(i));
        for off in [0.0, 2.0 * allowance, -2.0 * allowance] {
            for quarter in 0..4 {
                // The point of the circle at `quarter` of a turn is the touch, its tangent `t`.
                let (x, y) = match quarter {
                    0 => (-n, t),
                    1 => (-t, -n),
                    2 => (n, -t),
                    _ => (t, n),
                };
                for sense in [Sense::Forward, Sense::Reversed] {
                    let o = at(&f, r + big + off, 0.0, 0.0);
                    let c = Circle::new(frame_at(o, x.cross(y) * sense.sign(), x), mm(big), sense);
                    let c = Curve::Circle(c.unwrap());
                    // The gap to the wall grows as `s^2 (1/big + 1/tight) / 2`, `tight` the
                    // smallest radius of the walls along `t`.
                    let arc = (0.6 * allowance / (1.0 / big + 1.0 / (0.2 * r))).sqrt() / big;
                    let mid = FRAC_PI_2 * f64::from(quarter);
                    for wall in &walls {
                        let mut budget = Budget::new(2000);
                        let b = curve_surface_gap(
                            &c,
                            &over(mid - arc, mid + arc),
                            wall,
                            Aim::near(allowance),
                            &mut budget,
                            &Stop::new(),
                        );
                        let past = b.map(|b| b.exceeds(allowance));
                        assert_eq!(past, Ok(Some(off != 0.0)), "{wall:?}, {c:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn a_torus_from_its_equators() {
    let f = tilted();
    let (big, small) = (3.0, 1.0);
    let s = Surface::Torus(Torus::new(f, mm(big), mm(small), Sense::Forward).unwrap());
    holds(
        gap(
            &circle(&f, (0.0, 0.0, 0.0), big + small),
            over(0.0, TAU),
            &s,
        ),
        0.0,
    );
    holds(
        gap(&circle(&f, (0.0, 0.0, 0.0), big + 0.25), over(0.0, TAU), &s),
        0.75,
    );
    holds(
        gap(&circle(&f, (0.0, 0.0, 0.5), big), over(0.0, TAU), &s),
        0.5,
    );
}

#[test]
fn an_ellipse_against_a_plane() {
    let f = tilted();
    let (a, b, tilt) = (3.0, 1.0, 0.3_f64);
    let z = *f.z() * fmath::cos(tilt) + *f.x() * fmath::sin(tilt);
    let e = Curve::Ellipse(
        Ellipse::new(
            frame_at(f.origin(), z, *f.y()),
            mm(a),
            mm(b),
            Sense::Forward,
        )
        .unwrap(),
    );
    // `|a cos t (X . n) + b sin t (Y . n)|` at its largest.
    let ef = frame_at(f.origin(), z, *f.y());
    let lean = fmath::hypot(a * ef.x().dot(*f.z()), b * ef.y().dot(*f.z()));
    holds(gap(&e, over(0.0, TAU), &plane(f)), lean);
}

/// A quadratic and a two-piece cubic NURBS curve, each in a plane `lift` above a plane
/// surface: the gap is `lift` everywhere, by the jets the curve carries (no series form).
#[test]
fn a_nurbs_curve_bowing_over_a_plane_is_its_height() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let lift = 6.8e-5;
    let pts = |xy: &[(f64, f64)]| -> Vec<[f64; 3]> {
        xy.iter()
            .map(|&(x, y)| {
                let p = at(&f, x, y, lift);
                [p.x, p.y, p.z]
            })
            .collect()
    };
    let bow = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        pts(&[(0.2, 0.3), (0.9, 0.5), (0.3, 1.7)]),
        None,
    )
    .unwrap();
    holds(
        gap(&Curve::Nurbs(Arc::new(bow)), over(0.0, 1.0), &plane(f)),
        lift,
    );
    let wave = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        pts(&[(0.0, 0.0), (0.4, 1.0), (0.8, -1.0), (1.2, 1.0), (1.6, 0.0)]),
        Some(vec![1.0, 0.7, 1.3, 0.9, 1.0]),
    )
    .unwrap();
    holds(
        gap(&Curve::Nurbs(Arc::new(wave)), over(0.0, 1.0), &plane(f)),
        lift,
    );
}

/// Two fits of one shared edge (PF1773): NURBS curves of one net shape, the same way round
/// or backwards, answer from their control points with no search (no budget). The copy is
/// lifted off the curve's plane, so the gap is exactly the lift.
#[test]
fn nurbs_curves_of_one_net_are_bounded_by_their_points() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let xy = [(0.0, 0.0), (0.4, 1.0), (0.8, -1.0), (1.2, 1.0), (1.6, 0.0)];
    let weights = vec![1.0, 0.7, 1.3, 0.9, 1.0];
    let curve = |lift: f64, backwards: bool, weights: &[f64]| {
        let mut pts: Vec<[f64; 3]> = xy
            .iter()
            .map(|&(x, y)| {
                let p = at(&f, x, y, lift);
                [p.x, p.y, p.z]
            })
            .collect();
        let mut w = weights.to_vec();
        if backwards {
            pts.reverse();
            w.reverse();
        }
        let n = NurbsCurve::new(KnotVector::new(3, knots.clone()).unwrap(), pts, Some(w));
        Curve::Nurbs(Arc::new(n.unwrap()))
    };
    let free = |a: &Curve, b: &Curve, aim: Aim| {
        curve_curve_gap(
            a,
            &over(0.0, 1.0),
            b,
            &over(0.0, 1.0),
            aim,
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    let a = curve(0.0, false, &weights);
    for backwards in [false, true] {
        // within the width: the bracket [0, lift] is the answer
        let lift = 4e-10;
        let b = curve(lift, backwards, &weights);
        holds(free(&a, &b, Aim::Width(W)).unwrap(), lift);
        holds(free(&b, &a, Aim::Width(W)).unwrap(), lift);
        // decided against an allowance it is within
        let b = curve(3e-6, backwards, &weights);
        let r = free(&a, &b, Aim::Against(1e-5)).unwrap();
        assert_eq!(r.exceeds(1e-5), Some(false), "{r:?}");
        assert!((r.upper() - 3e-6).abs() <= 1e-12, "{r:?}");
        // wider than the width: the search answers, to the width
        holds(ccgap(&a, over(0.0, 1.0), &b, over(0.0, 1.0)), 3e-6);
    }
    // Other weights: not one net shape, so a search (which has no budget here).
    let b = curve(4e-10, false, &[1.0, 0.8, 1.3, 0.9, 1.0]);
    assert!(free(&a, &b, Aim::Width(W)).is_err());
}

/// One curve over two ranges a rounding apart at their ends (two pieces of one cut curve,
/// SD300: PF2558's lamina edge and its imprint): the gap is bounded by the overhangs'
/// enclosures with no search (no budget), a NURBS curve and a circle alike, both ways round.
/// The bound holds the true gap (each overhang's far end from the other range's end) and is
/// no wider than the width. Ranges that do not overlap search.
#[test]
fn one_curve_over_two_close_ranges_is_bounded_by_its_overhangs() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let pts: Vec<[f64; 3]> = [(0.0, 0.0), (0.4, 1.0), (0.8, -1.0), (1.6, 0.0)]
        .iter()
        .map(|&(x, y)| {
            let p = at(&f, x, y, 0.0);
            [p.x, p.y, p.z]
        })
        .collect();
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let nurbs = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    let round = circle(&f, (0.5, 0.0, 0.0), 2.0);
    let free = |c: &Curve, a: Extent1d, b: Extent1d| {
        curve_curve_gap(
            c,
            &a,
            c,
            &b,
            Aim::Width(W),
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    let d = 1e-10;
    for (c, lo, hi) in [(&nurbs, 0.0, 1.0), (&round, 0.3, 2.0)] {
        // `a` runs past `b` at both ends by `d`, `b` lies within `a`
        let (a, b) = (over(lo, hi), over(lo + d, hi - d));
        let truth = (c.point(lo) - c.point(lo + d))
            .length()
            .max((c.point(hi) - c.point(hi - d)).length());
        let r = free(c, a, b).unwrap();
        holds(r, truth);
        assert!(r.upper() > 0.0, "{r:?}");
        assert_eq!(free(c, b, a).unwrap().upper(), 0.0);
        // overlapping, each past the other at one end
        let (a, b) = (over(lo, hi - d), over(lo + d, hi));
        holds(
            free(c, a, b).unwrap(),
            (c.point(lo) - c.point(lo + d)).length(),
        );
        holds(
            free(c, b, a).unwrap(),
            (c.point(hi) - c.point(hi - d)).length(),
        );
    }
    // apart: not one stretch, so a search (which has no budget here)
    assert!(free(&nurbs, over(0.0, 0.4), over(0.6, 1.0)).is_err());
}

/// Two fits of one edge where one is the other with knots inserted (PF2391: a refined sheet
/// stitched beside an unrefined one): the coarser net refined to the finer's knots bounds
/// the gap with no search (no budget), forwards and backwards, polynomial or stored with one
/// weight throughout. Knot vectors that are not refinements of each other search.
#[test]
fn a_refined_fit_of_one_edge_is_bounded_by_its_points() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let xy = [(0.0, 0.0), (0.4, 1.0), (0.8, -1.0), (1.6, 0.0)];
    let net = |lift: f64| -> Vec<[f64; 3]> {
        xy.iter()
            .map(|&(x, y)| {
                let p = at(&f, x, y, lift);
                [p.x, p.y, p.z]
            })
            .collect()
    };
    let bezier = |lift: f64, w: Option<Vec<f64>>| {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(k, net(lift), w).unwrap()
    };
    let free = |a: &Curve, b: &Curve, aim: Aim| {
        curve_curve_gap(
            a,
            &over(0.0, 1.0),
            b,
            &over(0.0, 1.0),
            aim,
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    let lift = 4e-10;
    for w in [None, Some(vec![2.0; 4])] {
        let a = Curve::Nurbs(Arc::new(bezier(0.0, w.clone())));
        // the lifted copy with 0.25 and 0.5 inserted, or split at 0.5 (0.5 three times): the
        // same curve on a finer net
        let refine = |c: NurbsCurve<3>, split: bool| {
            if split {
                c.insert_knot(0.5, 3)
            } else {
                c.insert_knot(0.5, 1).and_then(|c| c.insert_knot(0.25, 1))
            }
        };
        for split in [false, true] {
            let fine = refine(bezier(lift, w.clone()), split).unwrap();
            // and run backwards: reversed points on the reflected knots
            let mut pts = fine.points().to_vec();
            pts.reverse();
            let knots: Vec<f64> = fine.knots().iter().rev().map(|u| 1.0 - u).collect();
            let back = NurbsCurve::new(
                KnotVector::new(3, knots).unwrap(),
                pts,
                fine.weights().map(<[f64]>::to_vec),
            )
            .unwrap();
            for b in [fine, back] {
                let b = Curve::Nurbs(Arc::new(b));
                holds(free(&a, &b, Aim::Width(W)).unwrap(), lift);
                holds(free(&b, &a, Aim::Width(W)).unwrap(), lift);
            }
        }
    }
    // an edge split in two beside its whole fit: each half of the split curve against the
    // half's own Bezier, lifted, either way round
    let split = bezier(0.0, None).insert_knot(0.5, 3).unwrap();
    for (range, run) in [((0.0, 0.5), 0..4), ((0.5, 1.0), 3..7)] {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let normal = *f.z();
        let pts = split.points()[run]
            .iter()
            .map(|q| {
                [
                    q[0] + normal.x * lift,
                    q[1] + normal.y * lift,
                    q[2] + normal.z * lift,
                ]
            })
            .collect();
        let half = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
        let whole = Curve::Nurbs(Arc::new(split.clone()));
        let one = |a: &Curve, ao: (f64, f64), b: &Curve, bo: (f64, f64)| {
            curve_curve_gap(
                a,
                &over(ao.0, ao.1),
                b,
                &over(bo.0, bo.1),
                Aim::Width(W),
                &mut Budget::new(0),
                &Stop::new(),
            )
        };
        holds(one(&half, (0.0, 1.0), &whole, range).unwrap(), lift);
        holds(one(&whole, range, &half, (0.0, 1.0)).unwrap(), lift);
    }
    // knots that are not a refinement of one another: a search (no budget here)
    let a = Curve::Nurbs(Arc::new(bezier(0.0, None).insert_knot(0.5, 1).unwrap()));
    let b = Curve::Nurbs(Arc::new(bezier(lift, None).insert_knot(0.25, 1).unwrap()));
    assert!(free(&a, &b, Aim::Width(W)).is_err());
}

/// One edge fitted at two degrees (PF2623: a Forms cap's degree-6 trim edge beside the
/// neighbour's cubic, one Bezier span each): the cubic raised to degree 6 bounds the gap from
/// the Bezier points with no search (no budget), either way round. A cubic of two spans
/// against the one-span sextic does not pair span for span, so it searches.
#[test]
fn a_fit_of_one_edge_at_a_higher_degree_is_bounded_by_its_points() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let xy = [(0.0, 0.0), (0.4, 1.0), (0.8, -1.0), (1.6, 0.0)];
    let bezier = |lift: f64| {
        let pts = xy
            .iter()
            .map(|&(x, y)| {
                let p = at(&f, x, y, lift);
                [p.x, p.y, p.z]
            })
            .collect();
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(k, pts, None).unwrap()
    };
    let free = |a: &Curve, b: &Curve| {
        curve_curve_gap(
            a,
            &over(0.0, 1.0),
            b,
            &over(0.0, 1.0),
            Aim::Width(W),
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    let lift = 4e-10;
    let low = Curve::Nurbs(Arc::new(bezier(0.0)));
    let high = bezier(lift).elevate(3).unwrap();
    assert_eq!((high.degree(), high.points().len()), (6, 7));
    let mut pts = high.points().to_vec();
    pts.reverse();
    let k = KnotVector::new(6, high.knots().iter().rev().map(|u| 1.0 - u).collect()).unwrap();
    let back = NurbsCurve::new(k, pts, None).unwrap();
    for b in [high, back] {
        let b = Curve::Nurbs(Arc::new(b));
        holds(free(&low, &b).unwrap(), lift);
        holds(free(&b, &low).unwrap(), lift);
    }
    // two spans against one: no pairing, so a search (no budget here)
    let split = Curve::Nurbs(Arc::new(bezier(0.0).insert_knot(0.5, 1).unwrap()));
    let high = Curve::Nurbs(Arc::new(bezier(lift).elevate(3).unwrap()));
    assert!(free(&split, &high).is_err());
}

/// A straight rim fitted as a quadratic of two spans beside the line it runs along (PF5265: a
/// form patch's rim against its box's wall edge): the line cut where the fit's spans end and
/// raised to degree 2 bounds the gap from the Bezier points with no search (no budget), with
/// the line either way round, over a piece of each. A fit of the same line at another pace
/// does not pair point for point, so it searches.
#[test]
fn a_straight_fit_beside_its_line_is_bounded_by_its_points() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let fit = |xs: [f64; 4]| {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let pts = xs.iter().map(|&x| [x, -3.0, 0.0]).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    };
    let (p, q) = (Point3::new(-2.0, -3.0, 0.0), Point3::new(2.0, -3.0, 0.0));
    let ahead = Curve::Line(Line::through(p, q).unwrap());
    let back = Curve::Line(Line::through(q, p).unwrap());
    let free = |a: &Curve, ra: (f64, f64), b: &Curve, rb: (f64, f64)| {
        curve_curve_gap(
            a,
            &over(ra.0, ra.1),
            b,
            &over(rb.0, rb.1),
            Aim::Width(W),
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    // the quadratic's Greville points are evenly spaced: it runs at the line's pace
    let even = fit([-2.0, -1.0, 1.0, 2.0]);
    // the middle third of the fit; the backward line's middle third is the same stretch
    let piece = (1.0 / 3.0, 2.0 / 3.0);
    for line in [&ahead, &back] {
        holds(free(&even, piece, line, piece).unwrap(), 0.0);
        holds(free(line, piece, &even, piece).unwrap(), 0.0);
    }
    // on the line but at another pace: no pairing, so a search (no budget here)
    let uneven = fit([-2.0, -1.9, 1.9, 2.0]);
    assert!(free(&uneven, (0.0, 1.0), &ahead, (0.0, 1.0)).is_err());
}

/// A cubic (3t, 3t², t³) on both sides of a double knot, cut inside both
/// spans. Its blossom is the three elementary symmetric polynomials.
/// All the arguments and expected coordinates here are exact binary fractions.
#[test]
fn the_cut_segments_hold_each_blossom_in_order() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [3.0, 3.0, 1.0],
    ];
    for weights in [None, Some(vec![1.5; 4])] {
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(kv, pts.clone(), weights)
            .unwrap()
            .insert_knot(0.5, 2)
            .unwrap();
        let nets = segments(&c, (0.25, 0.875), 3).unwrap();
        assert_eq!(nets.len(), 2);
        for (net, (a, b)) in nets.iter().zip([(0.25, 0.5), (0.5, 0.875)]) {
            assert_eq!(net.len(), 4);
            for (p, [x, y, z]) in net.iter().zip([[a, a, a], [a, a, b], [a, b, b], [b, b, b]]) {
                for (i, v) in p.iter().zip([x + y + z, x * y + x * z + y * z, x * y * z]) {
                    assert!(
                        i.lo <= v && v <= i.hi && i.hi - i.lo < 1e-12,
                        "{v} in {i:?}"
                    );
                }
            }
        }
    }
}

/// Two fits of one edge whose knots agree only to rounding (PF2623: a Forms sheet's edge
/// run backwards beside its neighbour's, the reflected knots `1 - u` one step off the stored
/// ones): span for span, the Bezier segments bound the gap with no search (no budget), at
/// least the true gap (the lift: the copy lies in a parallel plane) and within the width.
#[test]
fn fits_of_one_edge_with_knots_off_by_rounding_are_bounded_span_for_span() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let knots = vec![
        0.0,
        0.0,
        0.0,
        0.0,
        0.145_833_333_333_333_34,
        0.25,
        0.375,
        0.5,
        0.625,
        0.75,
        0.854_166_666_666_666_6,
        1.0,
        1.0,
        1.0,
        1.0,
    ];
    let xy = [
        (0.0, 0.0),
        (0.2, 0.6),
        (0.5, 1.0),
        (0.8, 0.4),
        (1.1, -0.6),
        (1.4, -1.0),
        (1.7, 0.2),
        (2.0, 0.9),
        (2.3, 0.5),
        (2.6, 0.1),
        (2.9, 0.0),
    ];
    let a = NurbsCurve::new(
        KnotVector::new(3, knots.clone()).unwrap(),
        xy.iter()
            .map(|&(x, y)| {
                let p = at(&f, x, y, 0.0);
                [p.x, p.y, p.z]
            })
            .collect(),
        None,
    )
    .unwrap();
    // the same curve run backwards, lifted: reversed points on the knots reflected in
    // floating point, which is not exact
    let lift = 4e-10;
    let reflected: Vec<f64> = knots.iter().rev().map(|u| 1.0 - u).collect();
    assert!(
        reflected
            .iter()
            .rev()
            .zip(&knots)
            .any(|(r, k)| 1.0 - r != *k)
    );
    let mut back: Vec<[f64; 3]> = xy
        .iter()
        .map(|&(x, y)| {
            let p = at(&f, x, y, lift);
            [p.x, p.y, p.z]
        })
        .collect();
    back.reverse();
    let b = NurbsCurve::new(KnotVector::new(3, reflected).unwrap(), back, None).unwrap();
    let (a, b) = (Curve::Nurbs(Arc::new(a)), Curve::Nurbs(Arc::new(b)));
    let free = |x: &Curve, y: &Curve| {
        curve_curve_gap(
            x,
            &over(0.0, 1.0),
            y,
            &over(0.0, 1.0),
            Aim::Width(W),
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    // the reflected knots move each span by an ulp; the curves differ from the lift by
    // about the points' size times that, far under the width
    let r = free(&a, &b).unwrap();
    assert!(
        r.lower() == 0.0 && r.upper() >= lift && r.upper() <= W,
        "{r:?}"
    );
    let r = free(&b, &a).unwrap();
    assert!(
        r.lower() == 0.0 && r.upper() >= lift && r.upper() <= W,
        "{r:?}"
    );
}

/// An edge cut at a vertex's foot a rounding step short of its knot, beside the neighbour's
/// halves of the same edge (PF2623): each piece's Bezier segments (the cut made a span end)
/// pair with the half's, and the sliver span the cut leaves beside the knot is bounded by
/// its points' distance from the half's end, with no search (no budget), either way round.
#[test]
fn an_edge_cut_short_of_its_knot_is_bounded_against_its_halves() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let xy = [(0.0, 0.0), (0.4, 1.0), (0.8, -1.0), (1.2, 1.0), (1.6, 0.0)];
    let pts = |lift: f64| -> Vec<[f64; 3]> {
        xy.iter()
            .map(|&(x, y)| {
                let p = at(&f, x, y, lift);
                [p.x, p.y, p.z]
            })
            .collect()
    };
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let whole =
        NurbsCurve::new(KnotVector::new(3, knots.clone()).unwrap(), pts(0.0), None).unwrap();
    let lift = 4e-10;
    let lifted = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts(lift), None).unwrap();
    let split = lifted.insert_knot(0.5, 2).unwrap();
    let half = |run: core::ops::Range<usize>, k: [f64; 2]| {
        let kv = KnotVector::new(3, vec![k[0], k[0], k[0], k[0], k[1], k[1], k[1], k[1]]).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(kv, split.points()[run].to_vec(), None).unwrap(),
        ))
    };
    let (first, second) = (half(0..4, [0.0, 0.5]), half(3..7, [0.5, 1.0]));
    let whole = Curve::Nurbs(Arc::new(whole));
    let cut = 0.499_999_999_999_999;
    let one = |a: &Curve, ao: (f64, f64), b: &Curve, bo: (f64, f64)| {
        curve_curve_gap(
            a,
            &over(ao.0, ao.1),
            b,
            &over(bo.0, bo.1),
            Aim::Width(W),
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    for (range, piece, other) in [
        ((0.0, cut), &first, (0.0, 0.5)),
        ((cut, 1.0), &second, (0.5, 1.0)),
    ] {
        let r = one(&whole, range, piece, other).unwrap();
        assert!(
            r.lower() == 0.0 && r.upper() >= lift && r.upper() <= W,
            "{r:?}"
        );
        let r = one(piece, other, &whole, range).unwrap();
        assert!(
            r.lower() == 0.0 && r.upper() >= lift && r.upper() <= W,
            "{r:?}"
        );
    }
}

/// The control-point bound against sampled distance (PF1773): a curve and a copy whose
/// points are moved by different amounts below the width, the same way round and backwards.
/// The bound, answered with no search, is at least every sampled distance between
/// corresponding points (each at least the gap there) and at most the largest move.
#[test]
fn the_net_bound_holds_every_sampled_distance() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    // uneven spans whose reflection is exact in floating point (1 - 0.25 = 0.75)
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.75, 1.0, 1.0, 1.0, 1.0];
    let pts = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.5],
        [2.0, -1.0, 1.0],
        [3.0, 1.5, -0.5],
        [4.0, 0.5, 0.2],
        [5.0, 0.0, 0.0],
    ];
    let weights = vec![1.0, 0.8, 1.2, 0.9, 1.1, 1.0];
    let moves = [
        [1e-10, 0.0, 0.0],
        [0.0, -3e-10, 0.0],
        [2e-10, 2e-10, -1e-10],
        [0.0, 0.0, 4e-10],
        [-2e-10, 1e-10, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let make = |p: Vec<[f64; 3]>, w: Vec<f64>| {
        let n = NurbsCurve::new(KnotVector::new(3, knots.clone()).unwrap(), p, Some(w));
        Curve::Nurbs(Arc::new(n.unwrap()))
    };
    let a = make(pts.to_vec(), weights.clone());
    let largest = moves
        .iter()
        .map(|m| (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt())
        .fold(0.0, f64::max);
    for backwards in [false, true] {
        let mut q: Vec<[f64; 3]> = pts
            .iter()
            .zip(&moves)
            .map(|(p, m)| [p[0] + m[0], p[1] + m[1], p[2] + m[2]])
            .collect();
        let mut w = weights.clone();
        if backwards {
            q.reverse();
            w.reverse();
        }
        let b = make(q, w);
        let r = curve_curve_gap(
            &a,
            &over(0.0, 1.0),
            &b,
            &over(0.0, 1.0),
            Aim::Width(W),
            &mut Budget::new(0),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            r.upper() <= largest * (1.0 + 1e-9) + 1e-15,
            "{r:?} {largest:e}"
        );
        for i in 0..=1000 {
            let t = f64::from(i) / 1000.0;
            let s = if backwards { 1.0 - t } else { t };
            let d = a.point(t).distance(b.point(s));
            // the evaluations themselves round, about 1e-15 at this size
            assert!(d <= r.upper() + 1e-14, "t {t}: {d:e} above {r:?}");
        }
    }
}

// NURBS surfaces (77 FT4).

fn nurbs_of(s: &Surface, uv: (f64, f64, f64, f64)) -> Surface {
    let e = Extent2d::from_bounds(uv.0, uv.1, uv.2, uv.3).unwrap();
    Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap()))
}

/// The gap aimed at width `w`, with a budget a nearest point search per point fits.
fn ngap(c: &Curve, o: Extent1d, s: &Surface, w: f64) -> Bracket {
    let mut budget = Budget::new(50_000_000);
    curve_surface_gap(c, &o, s, Aim::Width(w), &mut budget, &Stop::new()).unwrap()
}

/// As [`holds`], at most `w` wide.
fn holds_within(b: Bracket, truth: f64, w: f64) {
    let slack = 1e-12 * (1.0 + truth.abs());
    assert!(
        b.lower() <= truth + slack && truth <= b.upper() + slack,
        "{b:?} does not hold {truth}"
    );
    assert!(b.width() <= w, "{b:?} wider than {w}");
}

#[test]
fn a_line_over_a_bilinear_plane_patch_is_its_height() {
    let f = tilted();
    let s = nurbs_of(&plane(f), (-1.0, -1.0, 1.0, 1.0));
    let Surface::Nurbs(n) = &s else {
        unreachable!()
    };
    assert!(!n.is_rational());
    for h in [2.5, 1e-6, 0.0] {
        let c = line(at(&f, -0.8, -0.5, h), *f.x() + *f.y() * 0.5);
        holds(ngap(&c, over(0.0, 1.5), &s, W), h);
    }
    // A slant line from the patch: the far end.
    let d = line(at(&f, -0.5, 0.0, 0.0), *f.x() + *f.z() * 0.25);
    holds(ngap(&d, over(0.0, 1.2), &s, W), 0.3);
}

#[test]
fn circles_on_and_off_a_rational_sphere() {
    let f = tilted();
    let r = 2.0;
    let s = nurbs_of(&sphere(f, r), (0.0, 0.0, 1.0, 1.0));
    let Surface::Nurbs(n) = &s else {
        unreachable!()
    };
    assert!(n.is_rational());
    let (z, rho) = (1.0, 3.0_f64.sqrt());
    // A short arc to the test's width, and the whole circle across every knot line and the
    // seam to a coarser one: the points a width needs grow as its inverse square root (the
    // linear correspondence's error is quadratic), each a nearest point search.
    for (o, w) in [(over(0.2, 0.5), W), (over(0.0, TAU), 1e-6)] {
        let on = ngap(&circle(&f, (0.0, 0.0, z), rho), o, &s, w);
        holds_within(on, 0.0, w);
        // Out radially by `h`: every point `h` farther from the centre.
        for h in [1e-3, 0.25] {
            let k = (r + h) / r;
            let out = ngap(&circle(&f, (0.0, 0.0, z * k), rho * k), o, &s, w);
            holds_within(out, h, w);
        }
    }
}

#[test]
fn a_nurbs_cylinders_pcurve_gap_is_the_analytic_cylinders() {
    let f = tilted();
    let a = cylinder(f, 2.0);
    let Surface::Cylinder(k) = &a else {
        unreachable!()
    };
    let period = k.arcs().length();
    let s = nurbs_of(&a, (0.0, -1.0, period, 2.0));
    let o = over(0.0, TAU);
    let c = circle(&f, (0.0, 0.0, 0.5), 2.0);
    let p = pcurve_of(&c, &a, o, res()).unwrap();
    for (edge, truth) in [
        (c.clone(), 0.0),
        (circle(&f, (0.0, 0.0, 0.5), 2.001), 0.001),
        (circle(&f, (0.0, 0.0, 0.5 + 1e-4), 2.0), 1e-4),
    ] {
        let (x, y) = (pgap(&a, &p, &edge, o), pgap(&s, &p, &edge, o));
        holds(x, truth);
        holds(y, truth);
        assert!((x.lower() - y.lower()).abs() <= W && (x.upper() - y.upper()).abs() <= W);
    }
    // A ruling, on the boundary of the patch's `u` (a pcurve enclosed a few ulps outside).
    let g = line(at(&f, 2.0, 0.0, -1.0), *f.z());
    let o = over(0.0, 3.0);
    let p = pcurve_of(&g, &a, o, res()).unwrap();
    holds(pgap(&s, &p, &g, o), 0.0);
    let off = line(at(&f, 2.0 + 1e-5, 0.0, -1.0), *f.z());
    holds(pgap(&s, &p, &off, o), 1e-5);
}

#[test]
fn a_nurbs_gap_is_the_same_each_call() {
    let f = tilted();
    let s = nurbs_of(&sphere(f, 2.0), (0.0, 0.0, 1.0, 1.0));
    let c = circle(&f, (0.0, 0.0, 1.1), 1.8);
    let o = over(0.0, PI);
    let run = || {
        let mut budget = Budget::new(50_000_000);
        let b = curve_surface_gap(&c, &o, &s, Aim::Width(1e-6), &mut budget, &Stop::new());
        (b, budget.used())
    };
    assert_eq!(run(), run());
}

/// A pcurve along a clamped end of a net, its edge's curve that end's row (a blend's rail):
/// the control points bound the gap with no search. A row moved off by `h` is bounded by
/// `h` the same way, which decides an allowance above it at once; a width below it is the
/// search's, and holds `h`.
#[test]
fn a_row_of_its_net_is_bounded_by_its_control_points() {
    use NurbsCurve;
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    use scx_nurbs_surface::ParamAxis;
    let f = tilted();
    let s = nurbs_of(&sphere(f, 2.0), (0.0, 0.0, 1.0, 1.0));
    let Surface::Nurbs(n) = &s else {
        unreachable!()
    };
    assert!(n.is_rational());
    let (u, v) = (n.domain().x_interval(), n.domain().y_interval());
    assert_eq!(u.min(), 0.0);
    let o = over(0.0, u.max());
    let row = n.iso(ParamAxis::V, v.min()).unwrap();
    let p = Curve2::Line(Line2::new(Point2::new(0.0, v.min()), Vec2::new(1.0, 0.0)).unwrap());
    let run = |c: &Curve, aim: Aim| {
        let mut budget = Budget::new(1_000_000);
        let b = pcurve_edge_gap(&s, &p, c, &o, aim, &mut budget, &Stop::new()).unwrap();
        (b, budget.used())
    };
    let (b, used) = run(&Curve::Nurbs(Arc::new(row.clone())), Aim::Width(W));
    // Zero up to the outward rounding of the norm.
    assert_eq!((b.lower(), used), (0.0, 0));
    assert!(b.upper() < 1e-100);
    let h = 1e-4;
    let e = *f.z() * h;
    let (Some(wp), Some(w)) = (row.weighted_points(), row.weights()) else {
        unreachable!()
    };
    let moved: Vec<[f64; 3]> = wp
        .iter()
        .zip(w)
        .map(|(q, &w)| [q[0] + w * e.x, q[1] + w * e.y, q[2] + w * e.z])
        .collect();
    let off = Curve::Nurbs(Arc::new(
        NurbsCurve::from_homogeneous(row.knot_vector().clone(), moved, w.to_vec()).unwrap(),
    ));
    let (b, used) = run(&off, Aim::Against(2.0 * h));
    // The bound is not a bracket of width `W`, only an upper end that meets the aim:
    // `h` up to the rounding of the moved points.
    assert_eq!((b.lower(), used), (0.0, 0));
    assert!((b.upper() - h).abs() <= h * 1e-9);
    let (b, used) = run(&off, Aim::Width(W));
    assert!(used > 0);
    holds(b, h);
}

#[test]
fn the_four_clamped_boundaries_match_their_extracted_isos() {
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    use scx_nurbs_surface::ParamAxis;
    let wall = nurbs_of(&sphere(tilted(), 2.0), (0.0, 0.0, 1.0, 1.0));
    let Surface::Nurbs(n) = &wall else {
        unreachable!()
    };
    for held in [ParamAxis::U, ParamAxis::V] {
        let (lo, hi) = n.knot_vector(held).ends();
        for at in [lo, hi] {
            let iso = n.iso(held, at).unwrap();
            let span = iso.knot_vector().ends();
            let p = match held {
                ParamAxis::U => Line2::new(Point2::new(at, 0.0), Vec2::new(0.0, 1.0)),
                ParamAxis::V => Line2::new(Point2::new(0.0, at), Vec2::new(1.0, 0.0)),
            }
            .unwrap();
            let edge = Curve::Nurbs(Arc::new(iso));
            let gap = nurbs::row_gap(n, &Curve2::Line(p), &edge, span).unwrap();
            assert!(gap < 1e-100, "{held:?} {at}: {gap}");
        }
    }
}

/// `PF34`: an interior row of a net (not a clamped end), the pcurve a line at a parameter
/// off the knots, is bounded by the net's row there with no search; with a pad its bound
/// is added inside the box and the row is refused outside it.
#[test]
fn an_interior_row_of_its_net_is_bounded_by_the_row_there() {
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    use scx_nurbs_surface::ParamAxis;
    let f = tilted();
    let s = nurbs_of(&sphere(f, 2.0), (0.0, 0.0, 1.0, 1.0));
    let Surface::Nurbs(n) = &s else {
        unreachable!()
    };
    let (u, v) = (n.domain().x_interval(), n.domain().y_interval());
    let at = v.min() + 0.37 * v.length();
    let o = over(u.min(), u.max());
    let row = Curve::Nurbs(Arc::new(n.iso(ParamAxis::V, at).unwrap()));
    let p = Curve2::Line(Line2::new(Point2::new(0.0, at), Vec2::new(1.0, 0.0)).unwrap());
    let span = (u.min(), u.max());
    // Not a clamped end: the end-row pass refuses it.
    assert!(nurbs::row_gap(n, &p, &row, span).is_none());
    let g = nurbs::iso_row_gap(n, &p, &row, span, None).unwrap();
    assert!(g <= 1e-12, "{g}");
    let mut budget = Budget::new(1_000_000);
    let b = pcurve_edge_gap(
        &s,
        &p,
        &row,
        &o,
        Aim::Against(1e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!((b.exceeds(1e-6), budget.used()), (Some(false), 0));
    let pad = |box_| nurbs::NetPad {
        bound: 1e-7,
        box_,
        periods: [None; 2],
    };
    let inside = pad(n.domain());
    let g = nurbs::iso_row_gap(n, &p, &row, span, Some(inside)).unwrap();
    assert!((1e-7..=1e-7 + 1e-12).contains(&g), "{g}");
    let short = Extent2d::from_bounds(u.min(), v.min(), u.max(), at - 0.01).unwrap();
    assert!(nurbs::iso_row_gap(n, &p, &row, span, Some(pad(short))).is_none());
    // The row run backwards (the other screw wall's): `p(t) = (-t, at)` over the negated
    // domain, the curve the row reversed.
    let Curve::Nurbs(r) = &row else {
        unreachable!()
    };
    let back = Curve::Nurbs(Arc::new(r.reversed()));
    let p_back = Curve2::Line(Line2::new(Point2::new(0.0, at), Vec2::new(-1.0, 0.0)).unwrap());
    let g = nurbs::iso_row_gap(n, &p_back, &back, (-u.max(), -u.min()), None).unwrap();
    assert!(g <= 1e-12, "{g}");
    assert!(nurbs::iso_row_gap(n, &p_back, &row, span, None).is_none());
    // The other direction, or a curve on other knots, is not the row.
    let across = Curve2::Line(Line2::new(Point2::new(at, 0.0), Vec2::new(0.0, 1.0)).unwrap());
    assert!(nurbs::iso_row_gap(n, &across, &row, span, None).is_none());
    let finer = Curve::Nurbs(Arc::new(
        r.insert_knot(u.min() + 0.3 * u.length(), 1).unwrap(),
    ));
    assert!(nurbs::iso_row_gap(n, &p, &finer, span, None).is_none());
}

/// A rim edge whose trim is a straight NURBS pcurve along the net's row, its far end a few
/// ulps short of the row's end (`u` 0.9999999999999993, as a twisted sweep's rims are read
/// back, booleans case 2005), is bounded from the control points with no search (PF4299):
/// the pcurve's ends are its end points, not an enclosure an ulp past the row's start, which
/// read as off the row and sent the gap to a search of every span of a 540-span rim (0.04 s
/// each, to 1.5e-7, where the row bounds it at rounding).
#[test]
fn a_straight_nurbs_trim_along_a_row_ending_short_of_it_is_bounded_by_the_row() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let cubic = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [34.0, 0.0, 4.0],
        [34.0, 8.0, 3.0],
        [30.0, 16.0, 5.0],
        [24.0, 22.0, 4.0],
        [16.0, 26.0, 3.5],
    ];
    let edge = NurbsCurve::new(cubic.clone(), pts.clone(), None).unwrap();
    let net: Vec<[f64; 3]> = pts
        .iter()
        .flat_map(|q| [*q, [q[0] - 8.0, q[1], q[2] + 0.5]])
        .collect();
    let linear = KnotVector::new(1, vec![3.0, 3.0, 4.0, 4.0]).unwrap();
    let n = NurbsSurface::new(cubic, linear, Net::new(5, 2, net).unwrap(), None).unwrap();
    let trim = |end: f64| {
        Curve2::Nurbs(Arc::new(
            NurbsCurve::<2>::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 3.0], [end, 3.0]],
                None,
            )
            .unwrap(),
        ))
    };
    let edge = Curve::Nurbs(Arc::new(edge));
    let s = Surface::Nurbs(Arc::new(n.clone()));
    for end in [1.0, 0.999_999_999_999_999_3] {
        let p = trim(end);
        let g = nurbs::iso_row_gap(&n, &p, &edge, (0.0, 1.0), None).unwrap();
        assert!(g <= 1e-12, "{end}: {g}");
        let mut budget = Budget::new(1_000_000);
        let b = pcurve_edge_gap(
            &s,
            &p,
            &edge,
            &over(0.0, 1.0),
            Aim::Against(1e-9),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert_eq!((b.exceeds(1e-9), budget.used()), (Some(false), 0), "{end}");
    }
}

/// Row SD7: a polynomial Bézier edge along a clamped row written on other knots (a crease
/// region's rail: the law's cubic on the round net's row of higher degree and more knots).
/// The net's row at `v = 0` is the cubic `C` raised to degree 5 with knots inserted at 0.3
/// and 0.55; `C` itself, on its own Bézier knots, is bounded by the row with no search, to
/// rounding, and `C` moved by `h` is bounded by `h`. A rational curve, or a row of lower
/// degree, is not taken.
#[test]
fn a_bezier_along_a_row_on_other_knots_is_bounded_by_its_points_on_the_rows_knots() {
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let cubic = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.7, 0.4, 0.1],
        [1.3, -0.2, 0.5],
        [2.0, 0.3, 0.2],
    ];
    let c = NurbsCurve::new(cubic, pts.clone(), None).unwrap();
    let row = c
        .elevate(2)
        .unwrap()
        .insert_knot(0.3, 1)
        .unwrap()
        .insert_knot(0.55, 2)
        .unwrap();
    assert_eq!(row.degree(), 5);
    // the net: the row at v = 0, then two rows above it
    let count = row.points().len();
    let mut net = Vec::with_capacity(3 * count);
    for p in row.points() {
        net.extend([
            *p,
            [p[0], p[1] + 0.5, p[2] + 0.1],
            [p[0], p[1] + 1.0, p[2] + 0.4],
        ]);
    }
    let quad = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(
        row.knot_vector().clone(),
        quad,
        Net::new(count, 3, net).unwrap(),
        None,
    )
    .unwrap();
    let p = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let span = (0.2, 1.7);
    let edge = Curve::Nurbs(Arc::new(c.clone()));
    // The row was raised and refined in f64, and the points here are enclosed: a hundred or
    // so ulps of coordinates of size 2 (3.9e-14 seen).
    let rounding = 1e-12;
    let g = nurbs::iso_row_gap(&n, &p, &edge, span, None).unwrap();
    assert!(g <= rounding, "{g}");
    // Reached from the gap itself: no search.
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let mut budget = Budget::new(1_000_000);
    let b = pcurve_edge_gap(
        &s,
        &p,
        &edge,
        &over(0.2, 1.7),
        Aim::Against(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!((b.exceeds(1e-9), budget.used()), (Some(false), 0));
    // moved by h along z: bounded by h, to rounding
    let h = 1e-6;
    let moved: Vec<[f64; 3]> = pts.iter().map(|q| [q[0], q[1], q[2] + h]).collect();
    let off = Curve::Nurbs(Arc::new(
        NurbsCurve::new(c.knot_vector().clone(), moved, None).unwrap(),
    ));
    let g = nurbs::iso_row_gap(&n, &p, &off, span, None).unwrap();
    assert!((g - h).abs() <= rounding, "{g}");
    // a rational curve is not taken
    let rational = Curve::Nurbs(Arc::new(
        NurbsCurve::new(c.knot_vector().clone(), pts, Some(vec![1.0, 2.0, 1.0, 1.0])).unwrap(),
    ));
    assert!(nurbs::iso_row_gap(&n, &p, &rational, span, None).is_none());
    // nor a row of lower degree than the curve
    let quartic = Curve::Nurbs(Arc::new(c.elevate(1).unwrap()));
    let low = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(
            4,
            2,
            c.points()
                .iter()
                .flat_map(|q| [*q, [q[0], q[1] + 1.0, q[2]]])
                .collect(),
        )
        .unwrap(),
        None,
    )
    .unwrap();
    assert!(nurbs::iso_row_gap(&low, &p, &quartic, span, None).is_none());
}

/// The pin's `row_parameter_shift` and `spline_speed` (#26763): a straight pcurve that
/// stands `δ` off its row's own parameter (a loft's rail under a boolean's trim) is bounded
/// from the row with its speed times `δ`, no search. On the net `P_ij = (i, j, i j / 10)`,
/// cubic both ways, the row at `v` is `R(u) = (3u, 3v, 0.9 u v)` and its control polygon's
/// speed bound `sqrt(9 + 0.81 v²)` is its true speed, so the bound is the true gap
/// `δ sqrt(9 + 0.81 v²)` to rounding. A shift that takes the pcurve off the row, or a
/// rational net, is not taken.
#[test]
fn a_trim_a_little_off_its_rows_own_parameter_is_bounded_by_the_rows_speed() {
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let cubic = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = (0..4)
        .flat_map(|i| (0..4).map(move |j| [f64::from(i), f64::from(j), f64::from(i * j) / 10.0]))
        .collect();
    let n = NurbsSurface::new(cubic(), cubic(), Net::new(4, 4, pts).unwrap(), None).unwrap();
    let at = 0.37;
    let row = Curve::Nurbs(Arc::new(n.iso(ParamAxis::V, at).unwrap()));
    let span = (0.1, 0.9);
    let truth = |d: f64| d * (9.0 + 0.81 * at * at).sqrt();
    // The row's points by the basis against the iso-line's, and the shift's ends, enclosed:
    // a few ulps of coordinates of size 3, summed outward.
    let rounding = 1e-13;
    for d in [1e-10, -3e-9, 1e-6] {
        let p = Curve2::Line(Line2::new(Point2::new(d, at), Vec2::new(1.0, 0.0)).unwrap());
        let g = nurbs::iso_row_gap(&n, &p, &row, span, None).unwrap();
        let t = truth(d.abs());
        assert!(t <= g && g <= t + rounding, "{d}: {g} against {t}");
    }
    // Reached from the gap itself: no search.
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let p = Curve2::Line(Line2::new(Point2::new(1e-10, at), Vec2::new(1.0, 0.0)).unwrap());
    let mut budget = Budget::new(1_000_000);
    let b = pcurve_edge_gap(
        &s,
        &p,
        &row,
        &over(0.1, 0.9),
        Aim::Against(1e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!((b.exceeds(1e-6), budget.used()), (Some(false), 0));
    // Past the row's end, the surface there is not the row: not taken.
    let past = Curve2::Line(Line2::new(Point2::new(0.2, at), Vec2::new(1.0, 0.0)).unwrap());
    assert!(nurbs::iso_row_gap(&n, &past, &row, span, None).is_none());
    // A rational net only on its own parameter.
    let f = tilted();
    let sphere_net = nurbs_of(&sphere(f, 2.0), (0.0, 0.0, 1.0, 1.0));
    let Surface::Nurbs(rn) = &sphere_net else {
        unreachable!()
    };
    let (u, v) = (rn.domain().x_interval(), rn.domain().y_interval());
    let rat = v.min() + 0.37 * v.length();
    let rrow = Curve::Nurbs(Arc::new(rn.iso(ParamAxis::V, rat).unwrap()));
    let off = Curve2::Line(Line2::new(Point2::new(1e-10, rat), Vec2::new(1.0, 0.0)).unwrap());
    let inner = (u.min() + 0.1 * u.length(), u.max() - 0.1 * u.length());
    assert!(nurbs::iso_row_gap(rn, &off, &rrow, inner, None).is_none());
}

/// The pin's two-row drift (#26763): a trim whose `v` drifts by `ε` per unit along a net of
/// degree one and two lines across, `S(u, v) = (3u, v, 1.5 u v)`, against the row at its
/// start. The gap at `t` is `ε t sqrt(1 + 2.25 t²)`; the bound is the lines' spread
/// `sqrt(3.25)` times the largest `Δv`, `ε hi`, which holds it.
#[test]
fn a_trim_drifting_across_a_two_line_net_is_bounded_by_the_lines_spread() {
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let cubic = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let linear = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = (0..4)
        .flat_map(|i| {
            let x = f64::from(i);
            [[x, 0.0, 0.0], [x, 1.0, 0.5 * x]]
        })
        .collect();
    let n = NurbsSurface::new(cubic, linear, Net::new(4, 2, pts).unwrap(), None).unwrap();
    let (at, eps, hi) = (0.25, 1e-9, 0.75);
    let row = Curve::Nurbs(Arc::new(n.iso(ParamAxis::V, at).unwrap()));
    let p = Curve2::Line(Line2::new(Point2::new(0.0, at), Vec2::new(1.0, eps)).unwrap());
    let g = nurbs::iso_row_gap(&n, &p, &row, (0.0, hi), None).unwrap();
    let truth = eps * hi * (1.0 + 2.25 * hi * hi).sqrt();
    let bound = 3.25_f64.sqrt() * eps * hi;
    // As the test above: the row's points and the drift's ends enclosed.
    let rounding = 1e-13;
    assert!(
        truth <= g && g <= bound + rounding,
        "{g}: truth {truth}, bound {bound}"
    );
}

/// A procedural revolution's curve gap reads its net, built by rule and certified over its
/// whole turn, widened by the bound: the generator is on it (the bracket within the bound),
/// and the generator moved 1e-3 off along the radius is off it (the bracket excludes 0 and
/// holds 1e-3). A pcurve's gap reads the net too.
#[test]
fn a_procedural_revolution_gap_reads_its_certified_net() {
    use crate::{Procedural, Revolution};
    let g =
        Curve::Line(Line::through(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.5, 1.0)).unwrap());
    let r = Revolution::new(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let Surface::Procedural(q) = &s else {
        unreachable!()
    };
    assert!(matches!(q.proof(), NetProof::Certified { .. }));
    let o = over(0.0, 1.0);
    let mut budget = Budget::new(100_000);
    let on = curve_surface_gap(&g, &o, &s, Aim::Width(1e-9), &mut budget, &Stop::new()).unwrap();
    assert!(on.upper <= 1e-9 + 2.0 * q.bound(), "{on:?}");
    // The point at height z of the hyperboloid is at radius |(1 + z, z / 2)|: moving the
    // line's points 1e-3 out along their radius puts it 1e-3 off along the normal's radial
    // part, so between 1e-3 times the cosine of the generator's tilt and 1e-3.
    let off = |p: Point3| {
        let rho = fmath::hypot(p.x, p.y);
        Point3::new(p.x * (rho + 1e-3) / rho, p.y * (rho + 1e-3) / rho, p.z)
    };
    let (a, b) = (
        off(Point3::new(1.0, 0.0, 0.0)),
        off(Point3::new(2.0, 0.5, 1.0)),
    );
    let h = Curve::Line(Line::through(a, b).unwrap());
    let gap = curve_surface_gap(&h, &o, &s, Aim::Width(1e-7), &mut budget, &Stop::new()).unwrap();
    assert!(gap.lower > 0.0 && gap.lower <= 1.1e-3, "{gap:?}");
    assert!(gap.upper >= 5e-4, "{gap:?}");
    // The generator itself, `u = 0` and `v` its own parameter.
    let p = Curve2::Line(
        scx_curve::Line2::new(
            Point2::new(0.0, 0.0),
            scx_num::vector2d::Vec2::new(0.0, 1.0),
        )
        .unwrap(),
    );
    // A pcurve's gap reads the net, widened by its bound: the generator lies on it.
    // The width of a widened bracket is at least the bound, so the aim is the check's.
    let tol = 1e-6 + 4.0 * q.bound();
    let b = pcurve_edge_gap(&s, &p, &g, &o, Aim::Against(tol), &mut budget, &Stop::new());
    let b = b.unwrap();
    assert!(b.upper <= tol, "{b:?}");
}

/// Row PF1620: a revolution's rims are certified on its definition, not its net. The circle
/// of radius 3 about `(12, 0, 0)` in the `xz` plane, turned about `z`: its parallel at `v = 0`
/// (an angle line in `u`) is the circle of radius 15 about `z`, and its rim at `u = 0` (an
/// angle line in `v`) the generator itself, the parallel to rounding and the rim within the
/// aim (it is searched); the parallel against a circle 1e-3 wider is 1e-3 off. The same
/// generator as its exact NURBS form (a spindle wall's) has its rim certified through the
/// definition's own formula per arc.
#[test]
fn a_revolutions_rims_are_certified_on_its_definition() {
    use crate::{Procedural, Revolution};
    use scx_curve::arcs::Arcs;
    use scx_curve::{AngleAxis, AngleLine2};
    let turn = Arcs::turn(1.0);
    let g_frame = Frame::new(Point3::new(12.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(g_frame, Length::from_mm(3.0), Sense::Forward).unwrap());
    let quarter = over(0.0, FRAC_PI_2);
    let revolve = |g: &Curve, range: Extent1d| {
        let r = Revolution::new(g, range, Point3::ORIGIN, Vec3::Z).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
    };
    let s = revolve(&circle, quarter);
    let parallel = |radius: f64| {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(radius), Sense::Forward).unwrap())
    };
    let line = |arcs: Arcs, axis: AngleAxis| {
        Curve2::AngleLine(AngleLine2::new(arcs, axis, 0.0, Sense::Forward, 0.0, 0.0).unwrap())
    };
    let gap = |s: &Surface, p: &Curve2, c: &Curve, aim: Aim| {
        let mut budget = Budget::new(10_000);
        pcurve_edge_gap(s, p, c, &quarter, aim, &mut budget, &Stop::new()).unwrap()
    };
    let rail = line(turn, AngleAxis::U);
    let on = gap(&s, &rail, &parallel(15.0), Aim::Width(1e-9));
    assert!(on.upper <= 1e-12, "{on:?}");
    let off = gap(&s, &rail, &parallel(15.001), Aim::Width(1e-9));
    assert!(off.lower >= 0.999e-3 && off.upper <= 1.001e-3, "{off:?}");
    let rim = line(turn, AngleAxis::V);
    let on = gap(&s, &rim, &circle, Aim::Width(1e-9));
    assert!(on.upper <= 1e-9, "{on:?}");
    // The generator as its exact form, the form's parameter its arcs' of the angle.
    let form = circle.nurbs_form(quarter).unwrap();
    let scx_curve::nurbs_form::FormMap::Arcs(arcs) = form.map else {
        panic!("{:?}", form.map)
    };
    let g = Curve::Nurbs(form.curve.clone());
    let s = revolve(&g, form.curve.domain());
    let on = gap(&s, &line(arcs, AngleAxis::V), &circle, Aim::Width(1e-9));
    assert!(on.upper <= 1e-9, "{on:?}");
}

/// A pcurve that leaves the procedural surface's net box has no bound there: undecided,
/// never a pass.
#[test]
fn a_pcurve_past_a_procedural_net_is_undecided() {
    use crate::{Procedural, Revolution};
    let g =
        Curve::Line(Line::through(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.5, 1.0)).unwrap());
    let r = Revolution::new(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    // `v` runs from 0 to 2, past the generator's range: the net's box ends at 1.
    let p = Curve2::Line(
        scx_curve::Line2::new(
            Point2::new(0.0, 0.0),
            scx_num::vector2d::Vec2::new(0.0, 2.0),
        )
        .unwrap(),
    );
    let mut budget = Budget::new(10_000);
    let e = pcurve_edge_gap(
        &s,
        &p,
        &g,
        &over(0.0, 1.0),
        Aim::Width(1e-6),
        &mut budget,
        &Stop::new(),
    );
    assert!(matches!(e, Err(GapError::Undecided { .. })), "{e:?}");
}

/// Row PF1756: a plain screw smooth across its stations (a straight twisted sweep's wall) is
/// read by its own formula, not its net, so a bracket asked narrower than twice the net's
/// bound refines on and decides: the screwed line's wall against a pcurve slanting across it,
/// asked a quarter of the bound wide about the middle of a first bracket, ends within that
/// width.
#[test]
fn a_smooth_screw_wall_decides_past_its_net_bound() {
    use crate::{Procedural, Screw, Sweep};
    let line =
        Curve::Line(Line::through(Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0)).unwrap());
    let screw = Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        2.0,
        over(0.0, 0.5),
        None,
        Resolution::DEFAULT,
    )
    .unwrap();
    let sweep = Sweep::new(&line, over(0.0, 1.0), screw).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let Surface::Procedural(q) = &s else {
        unreachable!()
    };
    assert!(q.gap_by_definition());
    let bound = q.bound();
    assert!(bound > 1e-9, "{bound}");
    let form = line.nurbs_form(over(0.0, 1.0)).unwrap();
    let g = Curve::Nurbs(form.curve.clone());
    let o = form.curve.domain();
    let b = q.net().domain();
    let (lo, hi) = (b.min(), b.max());
    let at = |s: f64| lo + (hi - lo) * s;
    let (a, z) = (at(0.1), at(0.9));
    let p = Curve2::Line(
        scx_curve::Line2::new(
            Point2::new(a.x, a.y),
            scx_num::vector2d::Vec2::new((z.x - a.x) / o.length(), (z.y - a.y) / o.length()),
        )
        .unwrap(),
    );
    let gap =
        |aim: Aim, budget: &mut Budget| pcurve_edge_gap(&s, &p, &g, &o, aim, budget, &Stop::new());
    let first = gap(Aim::Width(4.0 * bound), &mut Budget::new(1_000_000)).unwrap();
    let allowance = 0.5 * (first.lower + first.upper);
    let width = bound / 4.0;
    let b = gap(
        Aim::Decide { allowance, width },
        &mut Budget::new(50_000_000),
    )
    .unwrap();
    assert!(
        b.exceeds(allowance).is_some() || b.width() <= width,
        "{b:?} vs {allowance}"
    );
}

/// Row PF4074: a gap read by the definition's own formula at both aims is searched once by
/// [`pcurve_edge_gap_then`], the first search carried on to the second aim: each bracket is
/// the one [`pcurve_edge_gap`] gives to that aim alone, and the budget charged for both is what
/// the search to the second aim alone charges. A first bracket the caller does not carry on
/// leaves the second unasked; a route through a net carries nothing.
#[test]
fn a_formula_gap_is_carried_on_to_a_second_aim_as_a_fresh_search_ends() {
    use crate::{Procedural, Screw, Sweep};
    let line =
        Curve::Line(Line::through(Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0)).unwrap());
    let screw = Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        2.0,
        over(0.0, 0.5),
        None,
        Resolution::DEFAULT,
    )
    .unwrap();
    let sweep = Sweep::new(&line, over(0.0, 1.0), screw).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let Surface::Procedural(q) = &s else {
        unreachable!()
    };
    let bound = q.bound();
    let form = line.nurbs_form(over(0.0, 1.0)).unwrap();
    let g = Curve::Nurbs(form.curve.clone());
    let o = form.curve.domain();
    let b = q.net().domain();
    let (lo, hi) = (b.min(), b.max());
    let at = |s: f64| lo + (hi - lo) * s;
    let (a, z) = (at(0.1), at(0.9));
    let p = Curve2::Line(
        scx_curve::Line2::new(
            Point2::new(a.x, a.y),
            scx_num::vector2d::Vec2::new((z.x - a.x) / o.length(), (z.y - a.y) / o.length()),
        )
        .unwrap(),
    );
    // Both narrower than twice the net's bound: the screw's formula at either.
    let (first, then) = (Aim::Width(bound), Aim::Width(bound / 4.0));
    let alone = |aim: Aim| {
        let mut budget = Budget::new(50_000_000);
        let got = pcurve_edge_gap(&s, &p, &g, &o, aim, &mut budget, &Stop::new()).unwrap();
        (got, budget.used())
    };
    let (want_first, _) = alone(first);
    let (want_then, used_then) = alone(then);
    let mut budget = Budget::new(50_000_000);
    let both = pcurve_edge_gap_then(
        &s,
        &p,
        &g,
        &o,
        (first, then),
        |_| true,
        &mut budget,
        &Stop::new(),
    );
    let Some((Ok(got_first), Some(Ok(got_then)))) = both else {
        panic!("{both:?}")
    };
    assert_eq!(got_first, want_first);
    assert_eq!(got_then, want_then);
    assert_eq!(budget.used(), used_then);
    assert!(got_then.width() <= bound / 4.0, "{got_then:?}");
    // Not carried on: the second is not asked.
    let mut budget = Budget::new(50_000_000);
    let one = pcurve_edge_gap_then(
        &s,
        &p,
        &g,
        &o,
        (first, then),
        |_| false,
        &mut budget,
        &Stop::new(),
    );
    assert!(
        matches!(one, Some((Ok(b), None)) if b == want_first),
        "{one:?}"
    );
    // A first aim past twice the bound reads the net: nothing carried.
    let wide = Aim::Width(4.0 * bound);
    let mut budget = Budget::new(50_000_000);
    let none = pcurve_edge_gap_then(
        &s,
        &p,
        &g,
        &o,
        (wide, then),
        |_| true,
        &mut budget,
        &Stop::new(),
    );
    assert!(none.is_none(), "{none:?}");
}

/// Row PF1648: through a procedural surface's net a bracket is never narrower than twice
/// the net's bound, so a straddling bracket asked narrower than that ends at the net's own
/// gap's width, never refining on. A screwed line's wall (a thread's flank, its net within a
/// bound of it) against a pcurve slanting across its net, the edge the line's NURBS form: the
/// middle of a bracket four bounds wide is within a bound of the net's gap, so it straddles at
/// every width. Asked a quarter of the bound wide, the search ends at most the width plus
/// twice the bound wide. The screw carries a held zero radial law: the same wall, but one a
/// gap reads through its net (a plain screw smooth across its stations is read by its own
/// formula, row PF1756).
#[test]
fn a_straddle_through_a_net_ends_at_its_bound() {
    let w = ScrewWall::new();
    let (bound, allowance) = (w.bound, w.allowance());
    let width = bound / 4.0;
    let mut budget = Budget::new(50_000_000);
    let b = w
        .gap(Aim::Decide { allowance, width }, &mut budget)
        .unwrap();
    assert_eq!(b.exceeds(allowance), None, "{b:?} vs {allowance}");
    assert!(b.width() <= width + 2.0 * bound + 1e-15, "{b:?}");
    assert!(budget.used() < 100_000, "{}", budget.used());
}

/// A screwed line's wall read through its net, the edge the line's NURBS form and a pcurve
/// slanting across the net ([`a_straddle_through_a_net_ends_at_its_bound`]).
struct ScrewWall {
    s: Surface,
    p: Curve2,
    g: Curve,
    o: Extent1d,
    bound: f64,
}

impl ScrewWall {
    fn new() -> Self {
        use crate::{Procedural, RadialLaw, Screw, Sweep};
        let line = Curve::Line(
            Line::through(Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0)).unwrap(),
        );
        let screw = Screw::new(
            Point3::ORIGIN,
            Vec3::Z,
            2.0,
            over(0.0, 0.5),
            Some(RadialLaw::new(Vec3::X, vec![0.0], vec![0.0]).unwrap()),
            Resolution::DEFAULT,
        )
        .unwrap();
        let sweep = Sweep::new(&line, over(0.0, 1.0), screw).unwrap();
        let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
        let Surface::Procedural(q) = &s else {
            unreachable!()
        };
        assert!(!q.gap_by_definition());
        let bound = q.bound();
        assert!(bound > 1e-9, "{bound}");
        let form = line.nurbs_form(over(0.0, 1.0)).unwrap();
        let g = Curve::Nurbs(form.curve.clone());
        let o = form.curve.domain();
        assert_eq!(o.min(), 0.0);
        let b = q.net().domain();
        let (lo, hi) = (b.min(), b.max());
        let at = |s: f64| lo + (hi - lo) * s;
        let (a, z) = (at(0.1), at(0.9));
        let p = Curve2::Line(
            scx_curve::Line2::new(
                Point2::new(a.x, a.y),
                scx_num::vector2d::Vec2::new((z.x - a.x) / o.length(), (z.y - a.y) / o.length()),
            )
            .unwrap(),
        );
        Self { s, p, g, o, bound }
    }

    fn gap(&self, aim: Aim, budget: &mut Budget) -> Result<Bracket, GapError> {
        pcurve_edge_gap(
            &self.s,
            &self.p,
            &self.g,
            &self.o,
            aim,
            budget,
            &Stop::new(),
        )
    }

    /// The middle of a bracket four bounds wide: within a bound of the net's gap, so every
    /// bracket through the net straddles it.
    fn allowance(&self) -> f64 {
        let first = self
            .gap(Aim::Width(4.0 * self.bound), &mut Budget::new(1_000_000))
            .unwrap();
        0.5 * (first.lower + first.upper)
    }
}

/// Row PF1895: a gap within twice a net's bound of the allowance is never decided through the
/// net, so [`Aim::Against`] ends only undecided: here on [`Short::Precision`], on the wrapped
/// pocket's chamfer (row PF1878) on the budget, which scx-blend's callers may leave unlimited.
/// [`Aim::near`] asks the same allowance at the width [`NEAR`] times it, and the search ends
/// with a straddling bracket under an unlimited budget, at most that width plus twice the
/// bound wide.
#[test]
fn a_near_aim_ends_a_straddle_through_a_net_under_an_unlimited_budget() {
    let w = ScrewWall::new();
    let allowance = w.allowance();
    let against = w.gap(Aim::Against(allowance), &mut Budget::new(200_000));
    assert!(
        matches!(against, Err(GapError::Undecided { .. })),
        "{against:?}"
    );
    let aim = Aim::near(allowance);
    assert_eq!(
        aim,
        Aim::Decide {
            allowance,
            width: NEAR * allowance
        }
    );
    let mut budget = Budget::unlimited();
    let b = w.gap(aim, &mut budget).unwrap();
    assert_eq!(b.exceeds(allowance), None, "{b:?} vs {allowance}");
    assert!(
        b.width() <= NEAR * allowance + 2.0 * w.bound + 1e-15,
        "{b:?}"
    );
    assert!(budget.used() < 100_000, "{}", budget.used());
}

/// [`Aim::near`] of an allowance with no width (zero) asks [`Aim::Against`], up front.
#[test]
fn a_near_aim_at_zero_is_against() {
    assert_eq!(Aim::near(0.0), Aim::Against(0.0));
    assert_eq!(
        Aim::near(1.0),
        Aim::Decide {
            allowance: 1.0,
            width: NEAR
        }
    );
}

/// Row PF6232: a circle square to a cylinder's axis, off it, is read in closed form: over a
/// whole turn its gap is the larger of `|D + rho - r|` and `|D - rho - r|`, `D` its centre's
/// distance from the axis, to a few units of the last place; over an arc holding neither
/// extreme, the larger of its ends' (each `|rho(t) - r|`, `rho(t)` the end's distance from
/// the axis). The two cylinders of acid-4 stage 4 (radius 3, axes `6 - 1e-5` apart): the
/// first's rim, over the arc inside the second, stands at most `1e-5` from the second's wall.
#[test]
fn a_circle_square_to_a_cylinder_is_read_in_closed_form() {
    let f = tilted();
    let (r, e) = (2.0, 0.3);
    let c = circle(&f, (e, 0.1, 0.0), r);
    let s = cylinder(f, r + 0.05);
    let d = fmath::hypot(e, 0.1);
    let truth = (r + d - (r + 0.05)).abs().max((r - d - (r + 0.05)).abs());
    holds_within(gap(&c, over(0.0, TAU), &s), truth, 1e-13);
    // An arc of a quarter turn holding neither extreme (at the centre's angle and half a
    // turn on): its ends' larger gap.
    let at = fmath::atan2(0.1, e);
    let (t0, t1) = (at + 0.3, at + 0.3 + FRAC_PI_2);
    let end = |t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        (fmath::hypot(e + r * cs, 0.1 + r * sn) - (r + 0.05)).abs()
    };
    holds_within(gap(&c, over(t0, t1), &s), end(t0).max(end(t1)), 1e-13);
    // Acid-4 stage 4: the rim of a cylinder of radius 3 about the origin, its arc inside the
    // second's wall, whose axis stands `6 - 1e-5` off along x.
    let w = Frame::WORLD;
    let rim = circle(&w, (0.0, 0.0, 0.0), 3.0);
    let other = cylinder(
        frame_at(Point3::new(6.0 - 1e-5, 0.0, 0.0), *w.z(), *w.x()),
        3.0,
    );
    let half = fmath::acos((6.0 - 1e-5) / 6.0);
    let b = gap(&rim, over(-half, half), &other);
    assert!(b.upper() < 1e-5 + 1e-13 && b.width() < 1e-13, "{b:?}");
}

/// t2 1221zzPK: the closed form's work is bounded on any finite range. A range of many
/// turns, and one far from zero where a turn's number is past the floats' whole numbers,
/// each hold both extremes and read the whole turn's gap at one charge; a short range far
/// out, whose copies of the extremes cannot be placed, is still answered within the whole
/// turn's gap.
#[test]
fn a_square_circle_over_many_turns_or_far_out_is_read_at_one_charge() {
    let f = tilted();
    let (r, e) = (2.0, 0.3);
    let c = circle(&f, (e, 0.1, 0.0), r);
    let s = cylinder(f, r + 0.05);
    let d = fmath::hypot(e, 0.1);
    let truth = (r + d - (r + 0.05)).abs().max((r - d - (r + 0.05)).abs());
    for (lo, hi) in [(0.0, 1e12), (1e17, 1e17 + 32.0)] {
        let mut budget = Budget::new(3);
        let b = curve_surface_gap(
            &c,
            &over(lo, hi),
            &s,
            Aim::Width(W),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        holds_within(b, truth, 1e-9);
    }
    let mut budget = Budget::new(3);
    let b = curve_surface_gap(
        &c,
        &over(1e17, 1e17 + 1.0),
        &s,
        Aim::Width(1.0),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(b.upper() <= truth + 1e-9, "{b:?}");
}

#[test]
fn a_budget_run_out_is_undecided_with_the_bracket_reached() {
    let f = tilted();
    let (r, e) = (2.0, 0.3);
    let c = circle(&f, (e, 0.1, 0.0), r);
    // A ball, not a cylinder: a circle square to a cylinder's axis is read in closed form
    // (row PF6232), not searched. In the plane through its centre the ball's distance is the
    // cylinder's.
    let s = sphere(f, r + 0.05);
    // rho runs to r + |(e, 0.1)| at its largest.
    let truth = (r + fmath::hypot(e, 0.1) - (r + 0.05))
        .abs()
        .max((r - fmath::hypot(e, 0.1) - (r + 0.05)).abs());
    let mut budget = Budget::new(12);
    let e = curve_surface_gap(
        &c,
        &over(0.0, TAU),
        &s,
        Aim::Width(1e-12),
        &mut budget,
        &Stop::new(),
    );
    let Err(GapError::Undecided {
        reached,
        why: Short::Exhausted(_),
    }) = e
    else {
        panic!("{e:?}");
    };
    assert!(
        reached.lower() <= truth && truth <= reached.upper(),
        "{reached:?}"
    );
    holds(gap(&c, over(0.0, TAU), &s), truth);
    // Stopped.
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(1000);
    let e = curve_surface_gap(
        &c,
        &over(0.0, TAU),
        &s,
        Aim::Width(1e-12),
        &mut budget,
        &stop,
    );
    assert!(
        matches!(
            e,
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            })
        ),
        "{e:?}"
    );
}

#[test]
fn an_allowance_is_decided_or_undecided() {
    let f = tilted();
    let c = line(at(&f, 0.0, 0.0, 0.01), *f.x());
    let s = plane(f);
    let run = |a: f64| {
        let mut budget = Budget::new(1000);
        curve_surface_gap(
            &c,
            &over(0.0, 1.0),
            &s,
            Aim::Against(a),
            &mut budget,
            &Stop::new(),
        )
    };
    assert_eq!(run(0.001).unwrap().exceeds(0.001), Some(true));
    assert_eq!(run(0.1).unwrap().exceeds(0.1), Some(false));
    // At the allowance itself the bracket cannot leave it: undecided, never a guess.
    assert!(matches!(run(0.01), Ok(b) if b.exceeds(0.01) == Some(false)) || run(0.01).is_err());
    assert!(matches!(
        curve_surface_gap(
            &c,
            &over(0.0, 1.0),
            &s,
            Aim::Width(0.0),
            &mut Budget::new(9),
            &Stop::new()
        ),
        Err(GapError::BadAim { .. })
    ));
}

/// Row PF7383: an allowance under what a point's distance rounds to, with no budget limit. A
/// circle on a ball to rounding ends undecided after little work; one standing off the ball by
/// more than rounding at one side alone is still found past it.
#[test]
fn an_allowance_under_rounding_ends_undecided_and_a_real_gap_is_found_past_it() {
    let f = tilted();
    let s = sphere(f, 20.0);
    let run = |off: f64| {
        let mut budget = Budget::unlimited();
        let b = curve_surface_gap(
            &circle(&f, (off, 0.0, 0.0), 20.0),
            &over(0.0, TAU),
            &s,
            Aim::Against(1e-17),
            &mut budget,
            &Stop::new(),
        );
        assert!(budget.used() < 1 << 14, "{off}: {} units", budget.used());
        b
    };
    assert!(
        matches!(
            run(0.0),
            Err(GapError::Undecided { reached, why: Short::Precision }) if reached.upper() < 1e-11
        ),
        "{:?}",
        run(0.0)
    );
    assert_eq!(run(1e-10).unwrap().exceeds(1e-17), Some(true));
}

/// Row PF8341: a line inside a net cylinder's wall by the allowance, asked to a width finer than
/// the net's points are read to, with no budget limit: `Decide` ends after little work with the
/// bracket it has, the true gap in it. A line that leans past the allowance at one end, or stays
/// under it, is decided.
#[test]
fn a_line_the_allowance_off_a_net_ends_at_the_nets_own_resolution() {
    let f = tilted();
    let wall = cylinder(f, 5.0);
    let Surface::Cylinder(k) = &wall else {
        unreachable!()
    };
    let s = nurbs_of(&wall, (0.0, 0.0, k.arcs().length(), 60.0));
    let a = 5e-6;
    let run = |gap: f64, lean: f64| {
        let mut budget = Budget::unlimited();
        let from = at(&f, gap - 5.0, 0.0, 0.0);
        let to = at(&f, gap + lean - 5.0, 0.0, 60.0);
        let b = curve_surface_gap(
            &line(from, to - from),
            &over(0.0, 1.0),
            &s,
            Aim::Decide {
                allowance: a,
                width: 1e-6 * a,
            },
            &mut budget,
            &Stop::new(),
        );
        assert!(budget.used() < 1 << 15, "{gap:e}: {} units", budget.used());
        b
    };
    match run(a, 0.0) {
        Err(GapError::Undecided {
            reached,
            why: Short::Precision,
        }) => {
            assert_eq!(reached.exceeds(a), None, "{reached:?}");
            holds_within(reached, a, 1e-9);
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(run(a, 1e-3 * a).unwrap().exceeds(a), Some(true));
    assert_eq!(run(0.999 * a, 0.0).unwrap().exceeds(a), Some(false));
}

/// A gap equal to its allowance, with no budget limit: `Decide` ends once the bracket is
/// within its width, still straddling, so the caller reads it as undecided; off the
/// allowance it decides as `Against` does.
#[test]
fn deciding_at_the_allowance_ends_within_the_width() {
    let f = tilted();
    let c = line(at(&f, 0.0, 0.0, 0.01), *f.x());
    let s = plane(f);
    let run = |allowance: f64| {
        let mut budget = Budget::unlimited();
        let b = curve_surface_gap(
            &c,
            &over(0.0, 1.0),
            &s,
            Aim::Decide {
                allowance,
                width: 1e-5 * allowance,
            },
            &mut budget,
            &Stop::new(),
        );
        (b, budget.used())
    };
    for a in [0.001, 0.01, 0.1] {
        let (b, used) = run(a);
        let b = b.unwrap();
        holds(b, 0.01);
        assert!(used < 100, "{a}: {used} units");
        // At the allowance itself the bracket may land either side by rounding, or
        // straddle; off it, it decides.
        if a != 0.01 {
            assert_eq!(b.exceeds(a), Some(a < 0.01), "{a}: {b:?}");
        }
    }
    for (allowance, width) in [
        (f64::NAN, 1.0),
        (-1.0, 1.0),
        (1.0, 0.0),
        (1.0, f64::INFINITY),
    ] {
        assert!(matches!(
            curve_surface_gap(
                &c,
                &over(0.0, 1.0),
                &s,
                Aim::Decide { allowance, width },
                &mut Budget::new(9),
                &Stop::new()
            ),
            Err(GapError::BadAim { .. })
        ));
    }
}

#[test]
fn a_bracket_is_built_only_in_order() {
    let b = Bracket::new(1.0, 2.0).unwrap();
    assert_eq!((b.lower(), b.upper()), (1.0, 2.0));
    assert!(Bracket::new(0.0, f64::INFINITY).is_some());
    for (l, u) in [
        (2.0, 1.0),
        (-1.0, 1.0),
        (f64::NAN, 1.0),
        (0.0, f64::NAN),
        (f64::INFINITY, f64::INFINITY),
    ] {
        assert_eq!(Bracket::new(l, u), None, "{l} {u}");
    }
}

#[test]
fn the_same_call_gives_the_same_bracket() {
    let f = tilted();
    let c = circle(&f, (0.4, 0.1, 0.3), 2.0);
    let s = cylinder(f, 2.1);
    assert_eq!(gap(&c, over(0.0, TAU), &s), gap(&c, over(0.0, TAU), &s));
}

// Pcurves.

fn pgap(s: &Surface, p: &Curve2, c: &Curve, o: Extent1d) -> Bracket {
    let mut budget = Budget::new(1_000_000);
    pcurve_edge_gap(s, p, c, &o, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

#[test]
fn a_pcurve_on_a_plane_and_a_lifted_edge() {
    let f = tilted();
    let s = plane(f);
    let o = over(-1.0, 2.0);
    let c = line(at(&f, 0.2, 0.3, 0.0), *f.x() + *f.y() * 0.5);
    let p = pcurve_of(&c, &s, o, res()).unwrap();
    holds(pgap(&s, &p, &c, o), 0.0);
    let lifted = line(at(&f, 0.2, 0.3, 1e-6), *f.x() + *f.y() * 0.5);
    holds(pgap(&s, &p, &lifted, o), 1e-6);
}

#[test]
fn a_circles_pcurve_on_a_cylinder_across_its_arc_breaks() {
    let f = tilted();
    let s = cylinder(f, 2.0);
    let o = over(0.0, TAU);
    let c = circle(&f, (0.0, 0.0, 0.5), 2.0);
    let p = pcurve_of(&c, &s, o, res()).unwrap();
    holds(pgap(&s, &p, &c, o), 0.0);
    // The edge a little outside its pcurve's circle, same parameter.
    holds(pgap(&s, &p, &circle(&f, (0.0, 0.0, 0.5), 2.001), o), 0.001);
}

#[test]
fn a_seams_pcurve_is_decided_at_once() {
    // A generator on an arc break: its `u` is enclosed a few ulps either side of the break,
    // so each piece meets two arcs. Their jets hulled keep the chord bound; the natural
    // bound alone shrinks only linearly (a testkit cylinder's seam ran out of 200,000).
    let world = Frame::WORLD;
    for f in [world, tilted()] {
        let s = cylinder(f, 2.0);
        let o = over(-1.0, 3.0);
        for (x, y) in [(2.0, 0.0), (0.0, 2.0), (-2.0, 0.0)] {
            let c = line(at(&f, x, y, -1.0), *f.z());
            let p = pcurve_of(&c, &s, o, res()).unwrap();
            let mut budget = Budget::new(1_000);
            let aim = Aim::Decide {
                allowance: 1e-5,
                width: 1e-8,
            };
            let b = pcurve_edge_gap(&s, &p, &c, &o, aim, &mut budget, &Stop::new()).unwrap();
            holds(b, 0.0);
            assert!(b.upper() <= 1e-5, "{b:?}");
            assert!(budget.used() < 64, "{} units at ({x}, {y})", budget.used());
        }
    }
}

#[test]
fn a_latitudes_pcurve_on_a_sphere() {
    let f = tilted();
    let s = sphere(f, 2.0);
    let o = over(0.3, 5.0);
    let c = circle(&f, (0.0, 0.0, 1.0), 3.0_f64.sqrt());
    let p = pcurve_of(&c, &s, o, res()).unwrap();
    holds(pgap(&s, &p, &c, o), 0.0);
}

// Points and curves.

#[test]
fn a_vertex_against_its_edges_end() {
    let f = tilted();
    let c = line(at(&f, 0.0, 0.0, 0.0), *f.x());
    let b = vertex_curve_gap(at(&f, 2.0, 3e-7, 0.0), &c, 2.0).unwrap();
    assert!(
        b.lower() <= 3e-7 + 1e-12 && 3e-7 <= b.upper() + 1e-12 && b.width() < 1e-12,
        "{b:?}"
    );
    assert_eq!(
        vertex_curve_gap(f.origin(), &c, f64::NAN),
        Err(GapError::NotFinite)
    );
}

fn ppgap(p: Point3, c: &Curve, o: Extent1d) -> Bracket {
    let mut budget = Budget::new(1_000_000);
    point_curve_gap(p, c, &o, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
}

/// PF2788: a point 1.00001e-5 off a line, at 30 mm from the origin, is decided past a 1e-5
/// allowance and past one 1e-13 short of the gap: the closed form is held to its
/// rounding, where the search's bracket closes only to its width (`NEAR` of the
/// allowance, about 2e-9) and left a sliver 1e-10 past the resolution undecided. A point
/// whose foot lies past the segment's end is read at that end, in closed form too (PF4150).
#[test]
fn a_point_off_a_line_by_a_hair_past_the_allowance_is_decided() {
    let f = tilted();
    let c = line(at(&f, 30.0, 0.0, 0.0), *f.x());
    let p = at(&f, 30.5, 1.00001e-5, 0.0);
    let decide = |allowance: f64| {
        let mut budget = Budget::new(100);
        let aim = Aim::Decide {
            allowance,
            width: allowance / 4096.0,
        };
        let b = point_curve_gap(p, &c, &over(0.0, 1.0), aim, &mut budget, &Stop::new());
        (b.unwrap(), budget.used())
    };
    let (b, used) = decide(1e-5);
    assert_eq!(b.exceeds(1e-5), Some(true), "{b:?}");
    assert_eq!(used, 1);
    let (b, _) = decide(1.00001e-5 - 1e-13);
    assert_eq!(b.exceeds(1.00001e-5 - 1e-13), Some(true), "{b:?}");
    assert!(b.width() < 1e-13, "{b:?}");
    holds(
        ppgap(at(&f, 32.0, 1e-5, 0.0), &c, over(0.0, 1.0)),
        (1.0 + 1e-10_f64).sqrt(),
    );
}

/// PF4150: two lines a zone apart, splaying from 1e-5 to 1.2e-5 along 5 mm at 125 mm from the
/// origin (a sliver's rims beside a dipping corner), are decided in closed form at one
/// unit: the one-sided gap is the larger of the ends' (convexity), past a 1.1e-5 allowance
/// and within a 1.3e-5 one. Where `a` runs on past `b`'s end, its end reads `b`'s end.
#[test]
fn two_lines_a_zone_apart_are_decided_in_closed_form() {
    let f = tilted();
    let b = line(at(&f, 125.0, 0.0, 0.0), *f.x());
    let a = line(at(&f, 125.0, 1e-5, 0.0), *f.x() + *f.y() * 4e-7);
    let decide = |allowance: f64, a_over: Extent1d| {
        let mut budget = Budget::new(100);
        let aim = Aim::Decide {
            allowance,
            width: allowance / 4096.0,
        };
        let g = curve_curve_gap(
            &a,
            &a_over,
            &b,
            &over(0.0, 5.0),
            aim,
            &mut budget,
            &Stop::new(),
        );
        (g.unwrap(), budget.used())
    };
    let (g, used) = decide(1.1e-5, over(0.0, 5.0));
    assert_eq!(g.exceeds(1.1e-5), Some(true), "{g:?}");
    assert_eq!(used, 1);
    let (g, used) = decide(1.3e-5, over(0.0, 5.0));
    assert_eq!(g.exceeds(1.3e-5), Some(false), "{g:?}");
    assert_eq!(used, 1);
    holds(g, 1.2e-5);
    // Past `b`'s end by 3e-5: the far end is nearest `b`'s end.
    let (g, _) = decide(1.0, over(0.0, 5.00003));
    let far = a.point(5.00003) - b.point(5.0);
    holds(g, far.length());
}

/// PF10289: two circles on one axis, 2e-5 apart, about an axis 2.3e5 mm from the origin and at it,
/// are read in closed form at one unit, a part of one against the whole other too; a centre off the
/// axis and a height over the plane count.
#[test]
fn two_circles_on_one_axis_are_read_in_closed_form() {
    let near = tilted();
    let far = frame_at(Point3::new(1e5, -2e5, 5e4), *near.z(), *near.x());
    for f in [near, far] {
        for r in [0.3, 30.0, 30_000.0] {
            let whole = circle(&f, (0.0, 0.0, 0.0), r);
            for (centre, inner, truth) in [
                ((0.0, 0.0, 0.0), r - 2e-5, 2e-5),
                ((0.0, 0.0, 3e-5), r - 4e-5, 5e-5),
                ((1e-5, 0.0, 0.0), r - 2e-5, 3e-5),
            ] {
                let mut budget = Budget::new(1);
                let g = curve_curve_gap(
                    &circle(&f, centre, inner),
                    &over(0.0, 4.0),
                    &whole,
                    &over(0.5, 0.5 + TAU),
                    Aim::Decide {
                        allowance: 1.0,
                        width: 1e-8,
                    },
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(budget.used(), 1, "{f:?} {r}");
                let off = 1e-10;
                assert!(
                    g.lower() <= truth + off && g.upper() >= truth - off,
                    "{g:?} {truth}"
                );
                if centre.0 == 0.0 {
                    assert!(g.width() < 1e-9, "{g:?}");
                }
            }
        }
    }
}

/// PF10289, review 1357P: circles of 10 and `10 - d`, the centres `d` apart, are nowhere more than
/// `2 d` from each other and touch: no distance is proved, either way round. On one axis they are
/// `d` apart all round, and `sqrt 2 d` with one `d` higher.
#[test]
fn circles_that_touch_are_proved_no_distance_apart() {
    let d = f64::from(1u32 << 17).recip();
    for f in [tilted(), frame_at(Point3::ORIGIN, Vec3::Z, Vec3::X)] {
        let whole = circle(&f, (0.0, 0.0, 0.0), 10.0);
        for (centre, clear) in [
            ((d, 0.0, 0.0), 0.0),
            ((0.0, 0.0, 0.0), d),
            ((0.0, 0.0, d), d * 2.0_f64.sqrt()),
        ] {
            let other = circle(&f, centre, 10.0 - d);
            for (a, b) in [(&whole, &other), (&other, &whole)] {
                let got = circles_clear(a, b).unwrap();
                assert!(
                    got <= clear + 1e-14 && got >= clear - 1e-12,
                    "{centre:?}: {got}"
                );
            }
        }
    }
}

/// Row PF11386: how far a circle reaches past another in its plane, against 720 of its points: one
/// inside the other, crossing it in a lens, round it, and beside it.
#[test]
fn a_circle_s_reach_past_another_is_bounded_and_met() {
    for f in [tilted(), frame_at(Point3::ORIGIN, Vec3::Z, Vec3::X)] {
        let b = circle(&f, (0.0, 0.0, 0.0), 10.0);
        for (off, r) in [
            (0.0, 9.0),
            (0.3, 9.70003),
            (0.0, 10.5),
            (2.0, 13.0),
            (25.0, 4.0),
        ] {
            let a = circle(&f, (off, 0.0, 0.0), r);
            let (lo, hi) = circle_beyond(&a, &b).unwrap();
            let centre = at(&f, 0.0, 0.0, 0.0);
            let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
            for k in 0..720 {
                let past = (a.point(f64::from(k) * TAU / 720.0) - centre).length() - 10.0;
                (least, most) = (least.min(past), most.max(past));
            }
            assert!(
                lo <= least + 1e-13 && lo > least - 1e-11,
                "{off} {r}: {lo} {least}"
            );
            assert!(
                hi >= most - 1e-13 && hi < most + 1e-11,
                "{off} {r}: {hi} {most}"
            );
        }
    }
}

#[test]
fn a_point_against_a_curve() {
    let f = tilted();
    // The centre of a circle: every point nearest.
    holds(
        ppgap(
            at(&f, 0.0, 0.0, 0.0),
            &circle(&f, (0.0, 0.0, 0.0), 2.0),
            over(0.0, TAU),
        ),
        2.0,
    );
    // Off a segment's middle, and past its end (the end nearest).
    let c = line(at(&f, 0.0, 0.0, 0.0), *f.x());
    holds(ppgap(at(&f, 0.5, 0.25, 0.0), &c, over(0.0, 1.0)), 0.25);
    holds(ppgap(at(&f, 2.0, 0.0, 0.0), &c, over(0.0, 1.0)), 1.0);
    // Nearly on it.
    holds(ppgap(at(&f, 0.5, 1e-8, 0.0), &c, over(0.0, 1.0)), 1e-8);
}

fn ccgap(a: &Curve, ao: Extent1d, b: &Curve, bo: Extent1d) -> Bracket {
    let mut budget = Budget::new(1_000_000);
    curve_curve_gap(a, &ao, b, &bo, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
}

#[test]
fn curves_against_curves() {
    let f = tilted();
    let full = over(0.0, TAU);
    // Concentric circles: every point equally far, so every piece must be bounded below the
    // largest point's lower bound; the cost grows as the width to the -1/3 (74 §17), so
    // this plateau is asked to 1e-6 only.
    let (a, b) = (
        circle(&f, (0.0, 0.0, 0.0), 2.0),
        circle(&f, (0.0, 0.0, 0.0), 2.5),
    );
    let mut budget = Budget::new(100_000);
    let e = curve_curve_gap(
        &a,
        &full,
        &b,
        &full,
        Aim::Width(1e-6),
        &mut budget,
        &Stop::new(),
    );
    let e = e.unwrap();
    assert!(
        e.lower() <= 0.5 && 0.5 <= e.upper() && e.width() <= 1e-6,
        "{e:?}"
    );
    // Coincident curves: the plateau at zero is cheap.
    holds(ccgap(&a, full, &a, full), 0.0);
    // The same curve over a part of the other's range is exactly zero with no search (no
    // budget); past that range it is searched, and the overhang's end is off the arc.
    let none = |ao: Extent1d, bo: Extent1d| {
        curve_curve_gap(
            &a,
            &ao,
            &a,
            &bo,
            Aim::Width(1e-12),
            &mut Budget::new(0),
            &Stop::new(),
        )
    };
    let zero = Bracket::new(0.0, 0.0);
    assert_eq!(none(full, full).ok(), zero);
    assert_eq!(none(over(1.0, 2.0), over(0.5, 2.0)).ok(), zero);
    assert!(none(over(0.0, 2.0), over(1.0, 2.0)).is_err());
    let chord = 2.0 * 2.0 * fmath::sin(0.5);
    holds(ccgap(&a, over(0.0, 2.0), &a, over(1.0, 2.0)), chord);
    // A segment against a longer parallel one, then a shorter one (its ends overhang).
    let s = line(at(&f, 0.0, 0.0, 0.0), *f.x());
    let t = line(at(&f, 0.0, 0.1, 0.0), *f.x());
    holds(ccgap(&s, over(0.0, 1.0), &t, over(-1.0, 2.0)), 0.1);
    holds(
        ccgap(&s, over(0.0, 1.0), &t, over(0.25, 0.75)),
        (0.1 * 0.1 + 0.25 * 0.25).sqrt(),
    );
    // An arc against its chord: the sagitta.
    let (r, half) = (2.0, 0.6_f64);
    let arc = circle(&f, (0.0, 0.0, 0.0), r);
    let chord = Curve::Line(
        Line::through(arc.point(FRAC_PI_2 - half), arc.point(FRAC_PI_2 + half)).unwrap(),
    );
    holds(
        ccgap(
            &arc,
            over(FRAC_PI_2 - half, FRAC_PI_2 + half),
            &chord,
            over(0.0, 1.0),
        ),
        r * (1.0 - fmath::cos(half)),
    );
}

// Pcurves lifted as series (74 §35).

/// A circle about `axis` (a unit of `f`'s local frame) through local `centre`, `x` its
/// local zero direction.
fn circle_about(f: &Frame, centre: (f64, f64, f64), axis: Vec3, x: Vec3, r: f64) -> Curve {
    let to = |v: Vec3| *f.x() * v.x + *f.y() * v.y + *f.z() * v.z;
    let fr = frame_at(at(f, centre.0, centre.1, centre.2), to(axis), to(x));
    Curve::Circle(Circle::new(fr, mm(r), Sense::Forward).unwrap())
}

fn torus(f: Frame, big: f64, small: f64) -> Surface {
    Surface::Torus(Torus::new(f, mm(big), mm(small), Sense::Forward).unwrap())
}

/// The pcurve of `c` on `s` decided against `1e-5` within a few units, holding `truth`, and
/// the pcurve against `moved` (the edge shifted by `by`, same parameter) holding `by`.
fn lifted_at_once(s: &Surface, c: &Curve, moved: &Curve, by: f64, o: Extent1d) {
    let p = pcurve_of(c, s, o, res()).unwrap();
    assert!(
        Lift::new(s, &p, c, (o.min(), o.max())).is_some(),
        "{p:?} not lifted"
    );
    let aim = Aim::Decide {
        allowance: 1e-5,
        width: 1e-8,
    };
    let mut budget = Budget::new(1_000);
    let b = pcurve_edge_gap(s, &p, c, &o, aim, &mut budget, &Stop::new()).unwrap();
    holds(b, 0.0);
    assert!(b.upper() <= 1e-10, "{b:?}");
    assert!(budget.used() <= 8, "{} units for {p:?}", budget.used());
    holds(pgap(s, &p, moved, o), by);
}

#[test]
fn a_coaxial_full_circles_pcurve_on_a_cylinder_closes_at_once() {
    let f = tilted();
    let s = cylinder(f, 2.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let c = circle_about(&f, (0.0, 0.0, 0.5), z, x, 2.0);
    let moved = circle_about(&f, (0.0, 0.0, 0.5 + 1e-3), z, x, 2.0);
    lifted_at_once(&s, &c, &moved, 1e-3, over(0.0, TAU));
    // A part circle, starting off a break.
    lifted_at_once(&s, &c, &moved, 1e-3, over(0.3, 4.0));
}

#[test]
fn a_cones_circle_and_a_spheres_latitude_and_meridian_close_at_once() {
    let f = tilted();
    let (z, x, y) = (
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let half = PI / 6.0;
    let cone = Surface::Cone(Cone::new(f, mm(1.0), half, Sense::Forward).unwrap());
    let rho = 1.0 + fmath::tan(half) * 2.0;
    let c = circle_about(&f, (0.0, 0.0, 2.0), z, x, rho);
    let moved = circle_about(&f, (0.0, 0.0, 2.0), z, x, rho + 1e-3);
    // The radial shift, seen from the cone, is `1e-3 cos(half)` off its surface; the gap to
    // the pcurve's point is the shift itself.
    lifted_at_once(&cone, &c, &moved, 1e-3, over(0.0, TAU));

    let s = sphere(f, 2.0);
    let lat = circle_about(&f, (0.0, 0.0, 1.0), z, x, 3.0_f64.sqrt());
    let moved = circle_about(&f, (0.0, 0.0, 1.0 + 1e-3), z, x, 3.0_f64.sqrt());
    lifted_at_once(&s, &lat, &moved, 1e-3, over(0.0, TAU));
    // A meridian half: the circle through the poles in the `xz` plane, `t` from the south.
    let mer = circle_about(&f, (0.0, 0.0, 0.0), -y, x, 2.0);
    let moved = circle_about(&f, (0.0, 1e-3, 0.0), -y, x, 2.0);
    lifted_at_once(
        &s,
        &mer,
        &moved,
        1e-3,
        over(-FRAC_PI_2 + 0.1, FRAC_PI_2 - 0.1),
    );
}

#[test]
fn a_toruss_circles_close_at_once() {
    let f = tilted();
    let (big, small) = (3.0, 1.0);
    let s = torus(f, big, small);
    let (z, x, y) = (
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    // An equator and a parallel above it.
    let eq = circle_about(&f, (0.0, 0.0, 0.0), z, x, big + small);
    let moved = circle_about(&f, (0.0, 0.0, 1e-3), z, x, big + small);
    lifted_at_once(&s, &eq, &moved, 1e-3, over(0.0, TAU));
    let top = circle_about(&f, (0.0, 0.0, 0.6), z, x, big + 0.8);
    let moved = circle_about(&f, (0.0, 0.0, 0.6 + 1e-3), z, x, big + 0.8);
    lifted_at_once(&s, &top, &moved, 1e-3, over(0.0, TAU));
    // The tube circle at `u = 0`.
    let tube = circle_about(&f, (big, 0.0, 0.0), -y, x, small);
    let moved = circle_about(&f, (big, 1e-3, 0.0), -y, x, small);
    lifted_at_once(&s, &tube, &moved, 1e-3, over(0.0, TAU));
}

#[test]
fn a_circles_pcurve_in_its_plane_closes_at_once() {
    let f = tilted();
    let s = plane(f);
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.6, 0.8, 0.0));
    let c = circle_about(&f, (0.4, -0.3, 0.0), z, x, 1.5);
    let moved = circle_about(&f, (0.4, -0.3, 1e-6), z, x, 1.5);
    lifted_at_once(&s, &c, &moved, 1e-6, over(0.0, TAU));
}

#[test]
fn a_pcurve_not_of_its_kinds_arcs_takes_the_general_path() {
    // The same circle's pcurve built on a cylinder of another radius: its angle parameter is
    // not the surface's, so no lift; the general path still holds the true gap.
    let f = tilted();
    let (a, b) = (cylinder(f, 2.0), cylinder(f, 2.5));
    let c = circle(&f, (0.0, 0.0, 0.5), 2.0);
    let o = over(0.0, TAU);
    let p = pcurve_of(&c, &a, o, res()).unwrap();
    assert!(Lift::new(&b, &p, &c, (0.0, TAU)).is_none());
    assert!(Lift::new(&a, &p, &line(at(&f, 2.0, 0.0, 0.0), *f.z()), (0.0, TAU)).is_none());
}

#[test]
fn a_cones_generator_closes_in_few_pieces() {
    // A generator, and the line parallel to it `1e-3` off the cone along its normal: the
    // signed distance is convex along a line, so its ends and tangents bound it.
    let f = tilted();
    let (r, half) = (1.0, PI / 6.0);
    let s = Surface::Cone(Cone::new(f, mm(r), half, Sense::Forward).unwrap());
    let k = fmath::tan(half);
    let dir = *f.x() * k + *f.z();
    let n = (*f.x() - *f.z() * k) * (1.0 / (1.0 + k * k).sqrt());
    let o = over(0.0, 2.0);
    for (by, start) in [
        (0.0, at(&f, r, 0.0, 0.0)),
        (1e-3, at(&f, r, 0.0, 0.0) + n * 1e-3),
    ] {
        let c = line(start, dir);
        let aim = Aim::Decide {
            allowance: 1e-5,
            width: 1e-8,
        };
        let mut budget = Budget::new(400_000);
        let b = curve_surface_gap(&c, &o, &s, aim, &mut budget, &Stop::new()).unwrap();
        assert!(
            b.lower() <= by + 1e-12 && by <= b.upper() + 1e-12,
            "{b:?} for {by}"
        );
        assert!(budget.used() <= 64, "{} units off by {by}", budget.used());
        holds(gap(&c, o, &s), by);
    }
}

// ---------------------------------------------------------------------------------------
// The first pass for a pcurve that is its edge's curve through the surface's own chart.

mod self_chart {
    use scx_curve::OnChart;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A cubic B-spline through local points of `f`, every inner knot doubled (the field
    /// path's C1 Hermite shape).
    fn cubic(f: &Frame, local: &[(f64, f64, f64)]) -> Curve {
        let n = local.len();
        let spans = (n - 2) / 2;
        let mut knots = vec![0.0; 4];
        for i in 1..spans {
            knots.extend([i as f64; 2]);
        }
        knots.extend([spans as f64; 4]);
        let pts = local
            .iter()
            .map(|&(x, y, z)| {
                let p = at(f, x, y, z);
                [p.x, p.y, p.z]
            })
            .collect();
        let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    fn ruling(f: &Frame, r: f64) -> Curve {
        cubic(
            f,
            &(0..6)
                .map(|i| (r, 0.0, 0.3 * f64::from(i)))
                .collect::<Vec<_>>(),
        )
    }

    /// The first pass alone.
    fn self_gap(
        s: &Surface,
        p: &Curve2,
        c: &Curve,
        range: (f64, f64),
        target: f64,
    ) -> Option<chart::SelfGap> {
        let stop = Stop::new();
        let own = chart::OnOwnChart::of(s, p, c, range, || stop.check()).unwrap()?;
        own.bound(range, target, &stop)
    }

    /// Review 1384P: the splines are read whole however short the range is, so the stop flag is
    /// asked all along that reading, a comparison that fails only at its end included; what
    /// takes no walk is settled before it.
    #[test]
    fn a_stop_ends_the_reading_of_a_long_spline() {
        use scx_num::budget::Stopped;
        use scx_nurbs::{KnotVector, NurbsCurve};
        const SPANS: usize = 100_000;
        let s = Surface::Plane(Plane::new(tilted()));
        let line = |last: f64| {
            let mut knots = vec![0.0];
            knots.extend((0..=SPANS).map(|i| i as f64));
            knots.push(SPANS as f64);
            let mut pts: Vec<[f64; 3]> = (0..=SPANS)
                .map(|i| at(&tilted(), 1e-3 * i as f64, 0.0, 0.0).to_array())
                .collect();
            pts[SPANS][0] += last;
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap(),
            ))
        };
        let (c, copy, late) = (line(0.0), line(0.0), line(1.0));
        let ends = [Point2::new(0.0, 0.0), Point2::new(1e-3, 0.0)];
        let on = OnChart::new(c.clone(), s.chart().unwrap(), over(0.0, 1.0), ends).unwrap();
        let p = Curve2::OnChart(Arc::new(on));
        // whether a reading stopped at its `last`th look is stopped, matches, and its looks
        let read = |edge: &Curve, s: &Surface, last: usize| {
            let mut looks = 0;
            let own = chart::OnOwnChart::of(s, &p, edge, (0.0, 1.0), || {
                looks += 1;
                if looks == last { Err(Stopped) } else { Ok(()) }
            });
            (own.map(|own| own.is_some()), looks)
        };
        // the points gathered, and before them the knots and the points compared
        let walk = SPANS / 1024 + 1;
        assert_eq!(read(&c, &s, usize::MAX), (Ok(true), walk));
        assert_eq!(read(&copy, &s, usize::MAX), (Ok(true), 3 * walk));
        assert_eq!(read(&late, &s, usize::MAX), (Ok(false), 2 * walk));
        // stopped while the points are gathered, after a comparison and without one
        assert_eq!(read(&copy, &s, 2 * walk + 1), (Err(Stopped), 2 * walk + 1));
        assert_eq!(read(&c, &s, walk), (Err(Stopped), walk));
        for last in [1, walk, walk + 7, 2 * walk] {
            assert_eq!(read(&copy, &s, last), (Err(Stopped), last));
            assert_eq!(read(&late, &s, last), (Err(Stopped), last));
        }
        let other = cylinder(tilted(), 2.0);
        assert_eq!(read(&copy, &other, 1), (Ok(false), 0));

        // One span is searched, and it alone is charged: a budget it does not fit bounds nothing.
        let gap = |edge: &Curve, work: u64, stop: &Stop| {
            let mut budget = Budget::new(work);
            let aim = Aim::Width(1e-9);
            let gap = pcurve_edge_gap(&s, &p, edge, &over(0.0, 1.0), aim, &mut budget, stop);
            (gap, budget.used())
        };
        let (found, used) = gap(&copy, 1, &Stop::new());
        assert!(found.unwrap().upper() <= 1e-9);
        assert_eq!(used, 1);
        let undecided = |gap| match gap {
            Err(GapError::Undecided { why, .. }) => why,
            other => panic!("{other:?}"),
        };
        assert!(matches!(
            undecided(gap(&copy, 0, &Stop::new()).0),
            Short::Exhausted(_)
        ));
        let stop = Stop::new();
        stop.set();
        for edge in [&copy, &late] {
            let (found, used) = gap(edge, 1000, &stop);
            assert_eq!((undecided(found), used), (Short::Stopped, 0));
        }
    }

    /// Review 1386Q: over all of a long spline the search goes through its pieces twice, to form
    /// and to bound them, and asks the stop flag for each both times, so a stop that comes late
    /// ends the second time through as well, whether or not the budget had run out.
    #[test]
    fn a_late_stop_ends_a_search_over_a_long_spline() {
        use scx_num::budget::Stopped;
        use scx_nurbs::{KnotVector, NurbsCurve};
        const SPANS: usize = 100_000;
        let s = Surface::Plane(Plane::new(tilted()));
        // a straight line that climbs from the plane to 1 mm above it
        let mut knots = vec![0.0];
        knots.extend((0..=SPANS).map(|i| i as f64));
        knots.push(SPANS as f64);
        let pts = (0..=SPANS)
            .map(|i| at(&tilted(), 1e-3 * i as f64, 0.0, 1e-5 * i as f64).to_array())
            .collect();
        let c = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap(),
        ));
        let range = (0.0, SPANS as f64);
        let ends = [Point2::new(0.0, 0.0), Point2::new(100.0, 0.0)];
        let whole = over(range.0, range.1);
        let on = OnChart::new(c.clone(), s.chart().unwrap(), whole, ends).unwrap();
        let p = Curve2::OnChart(Arc::new(on));
        // the search of `range` on `work` pieces, stopped at its `last`th look: what it found, the
        // pieces charged and its looks
        let find = |range: (f64, f64), width: f64, work: u64, last: usize| {
            let own = chart::OnOwnChart::of(&s, &p, &c, range, || Ok(())).unwrap();
            let (mut budget, mut looks) = (Budget::new(work), 0);
            let found = own
                .unwrap()
                .search(range, Aim::Width(width), &mut budget, || {
                    looks += 1;
                    if looks == last { Err(Stopped) } else { Ok(()) }
                });
            (found, budget.used(), looks)
        };
        let n = SPANS as u64;
        let never = usize::MAX;

        let (found, used, looks) = find(range, 1e-9, n, never);
        let found = found.unwrap();
        assert!(found.lower() <= 1.0 + 1e-9 && found.upper() >= 1.0 - 1e-9);
        assert_eq!((used, looks), (n, 2 * SPANS));
        // one piece short: the pieces paid for are still bounded from below, and none is charged
        // twice
        let (found, used, looks) = find(range, 1e-9, n - 1, never);
        let (reached, why) = found.unwrap_err();
        assert!(matches!(why, Short::Exhausted(_)));
        assert!(reached.lower() > 0.99 && reached.lower() <= 1.0 + 1e-9);
        assert_eq!(reached.upper(), f64::INFINITY);
        assert_eq!((used, looks), (n, 2 * SPANS - 1));

        // stopped while the pieces are formed, at the first bounded, among them and at the last
        for work in [n, n - 1] {
            for last in [1, SPANS, SPANS + 1, SPANS + 5000, 2 * SPANS - 1] {
                let (found, used, looks) = find(range, 1e-9, work, last);
                let (reached, why) = found.unwrap_err();
                assert_eq!((why, looks), (Short::Stopped, last));
                assert_eq!(used, if last > SPANS { n } else { last as u64 - 1 });
                // the ends of the pieces bounded so far, and no claim of the rest
                let read = last.saturating_sub(SPANS + 1) as f64;
                assert!((reached.lower() - 1e-5 * read).abs() <= 1e-9, "{reached:?}");
                assert_eq!(reached.upper(), f64::INFINITY);
            }
        }

        // a piece between two neighbouring parameters can't be halved: a stop is seen there too
        let thin = (1.0, 1.0_f64.next_up());
        let (found, _, looks) = find(thin, 1e-20, 10, never);
        assert_eq!((found.unwrap_err().1, looks), (Short::Precision, 3));
        let (found, _, looks) = find(thin, 1e-20, 10, 3);
        assert_eq!((found.unwrap_err().1, looks), (Short::Stopped, 3));

        // and the count of the spans before all this
        let count = |last: usize| {
            let mut looks = 0;
            let spans = chart::spans_in(&c, range, || {
                looks += 1;
                if looks == last { Err(Stopped) } else { Ok(()) }
            });
            (spans, looks)
        };
        let walk = SPANS / 1024 + 1;
        assert_eq!(count(never), (Ok(n), walk));
        for last in [1, 50, walk] {
            assert_eq!(count(last), (Err(Stopped), last));
        }
    }

    fn coarse() -> Resolution {
        Resolution::new(mm(0.1)).unwrap()
    }

    fn decide(s: &Surface, p: &Curve2, c: &Curve, o: Extent1d, a: f64) -> Bracket {
        let mut budget = Budget::new(1_000_000);
        let aim = Aim::Decide {
            allowance: a,
            width: 0.5 * a,
        };
        pcurve_edge_gap(s, p, c, &o, aim, &mut budget, &Stop::new()).unwrap()
    }

    /// `|rho - r|` sampled densely: a lower bound on the true supremum.
    fn sampled(f: &Frame, c: &Curve, r: f64, o: Extent1d) -> f64 {
        (0..=4000)
            .map(|i| {
                let t = o.min() + o.length() * f64::from(i) / 4000.0;
                let q = c.point(t) - f.origin();
                let h = q.dot(*f.z());
                ((q.dot(q) - h * h).sqrt() - r).abs()
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn a_ruling_on_its_cylinder_is_decided_by_the_first_pass() {
        let f = tilted();
        let s = cylinder(f, 2.0);
        let o = over(0.0, 2.0);
        let c = ruling(&f, 2.0);
        let p = pcurve_of(&c, &s, o, res()).unwrap();
        let g = self_gap(&s, &p, &c, (0.0, 2.0), 1e-5).unwrap();
        assert!(g.upper <= 1e-12, "{}", g.upper);
        assert_eq!(g.spans, 2);
        let b = decide(&s, &p, &c, o, 1e-5);
        assert_eq!(b.exceeds(1e-5), Some(false));
    }

    #[test]
    fn an_offset_ruling_bounds_its_offset_and_the_search_still_decides() {
        let f = tilted();
        let s = cylinder(f, 2.0);
        let o = over(0.0, 2.0);
        let c = ruling(&f, 2.0 + 2e-5);
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        let g = self_gap(&s, &p, &c, (0.0, 2.0), 1e-5).unwrap();
        assert!(g.upper >= 2e-5 && g.upper <= 2e-5 + 1e-12, "{}", g.upper);
        // The pass does not meet the aim, so the search decides: the gap exceeds.
        let b = decide(&s, &p, &c, o, 1e-5);
        assert_eq!(b.exceeds(1e-5), Some(true));
    }

    #[test]
    fn a_bowed_cubic_is_bounded_from_above_and_closely() {
        let f = tilted();
        let r = 2.0;
        let s = cylinder(f, r);
        let o = over(0.0, 2.0);
        // Points on the circle with legs along it: the cubic bows inside between them.
        let ang = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64];
        let c = cubic(
            &f,
            &ang.map(|a| (r * fmath::cos(a), r * fmath::sin(a), 0.1 * a)),
        );
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        let truth = sampled(&f, &c, r, o);
        let g = self_gap(&s, &p, &c, (0.0, 2.0), 0.0).unwrap();
        assert!(truth > 1e-6, "{truth}");
        assert!(
            g.upper >= truth && g.upper <= 1.5 * truth,
            "{} vs {truth}",
            g.upper
        );
    }

    /// The pass halves a span while its bound is above the target, so a larger target halves
    /// a subset of the same pieces: where the pass for the smaller target ends within a larger
    /// one, the pass for that larger one does too, over the same spans, and never tighter
    /// (row PF2299, `scx_brep::within_reach`).
    #[test]
    fn a_larger_target_halves_a_subset_and_decides_what_a_smaller_one_does() {
        let f = tilted();
        let r = 2.0;
        let s = cylinder(f, r);
        let o = over(0.0, 2.0);
        let ang = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64];
        let c = cubic(
            &f,
            &ang.map(|a| (r * fmath::cos(a), r * fmath::sin(a), 0.1 * a)),
        );
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        let truth = sampled(&f, &c, r, o);
        let pass = |target: f64| self_gap(&s, &p, &c, (0.0, 2.0), target).unwrap();
        let mut decided = 0;
        for k in [0.5, 0.99, 1.01, 1.05, 1.2, 1.5, 2.0, 10.0] {
            let reach = k * truth;
            let (small, large) = (pass(reach / 1024.0), pass(reach));
            assert_eq!(small.spans, large.spans);
            assert!(
                small.upper <= large.upper,
                "{} {}",
                small.upper,
                large.upper
            );
            assert!(large.upper >= truth, "{} vs {truth}", large.upper);
            if small.upper <= reach {
                assert!(
                    large.upper <= reach,
                    "k {k}: {} {}",
                    small.upper,
                    large.upper
                );
                decided += 1;
            }
        }
        assert!(decided >= 3, "{decided}");
    }

    /// A width the first pass cannot meet is searched on the same Bézier pieces (row
    /// PF3790): the bracket is as narrow as asked, holds the sampled supremum, and costs a
    /// few dozen pieces where the field's interval jets took thousands of points.
    #[test]
    fn a_narrow_width_is_met_on_the_spans_bezier_pieces() {
        let f = tilted();
        let r = 2.0;
        let s = cylinder(f, r);
        let o = over(0.0, 2.0);
        let ang = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64];
        let c = cubic(
            &f,
            &ang.map(|a| (r * fmath::cos(a), r * fmath::sin(a), 0.1 * a)),
        );
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        assert!(matches!(p, Curve2::OnChart(_)), "{p:?}");
        let truth = sampled(&f, &c, r, o);
        let width = truth / 1000.0;
        let mut budget = Budget::new(1_000_000);
        let b =
            pcurve_edge_gap(&s, &p, &c, &o, Aim::Width(width), &mut budget, &Stop::new()).unwrap();
        assert!(b.width() <= width, "{b:?}");
        assert!(
            b.upper() >= truth && b.lower() <= truth + width,
            "{b:?} vs {truth}"
        );
        assert!(budget.used() <= 200, "{}", budget.used());
        // The same pieces under a budget that runs out: the bracket reached, never a pass.
        let mut short = Budget::new(3);
        match pcurve_edge_gap(&s, &p, &c, &o, Aim::Width(width), &mut short, &Stop::new()) {
            Err(GapError::Undecided { reached, .. }) => {
                assert!(
                    reached.upper() >= truth && reached.lower() <= truth,
                    "{reached:?}"
                );
            }
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn a_moved_chart_can_bound_a_radial_peak_inside_one_span() {
        let start = Frame::WORLD;
        let original = cylinder(start, 2.);
        let span = over(0., 1.);
        // At t=1/2 the cubic's radial error is exactly 3d/4. The
        // unsplit Bernstein envelope of rho^2 overestimates this.
        let d = 0.0002;
        let line = [
            (2., 0., 0.),
            (2. + d, 0., 0.3),
            (2. + d, 0., 0.7),
            (2., 0., 1.),
        ];
        let curve = cubic(&start, &line);
        let pc = Curve2::OnChart(Arc::new(
            OnChart::new(
                curve.clone(),
                original.chart().unwrap(),
                span,
                [Point2::new(0., 0.), Point2::new(0., 1.)],
            )
            .unwrap(),
        ));
        let coarse = self_gap(&original, &pc, &curve, (0., 1.), f64::INFINITY).unwrap();
        assert!(coarse.upper > d * 0.76);
        for end in [
            tilted(),
            frame_at(Point3::new(5e5, -8e5, 1e6), Vec3::Z, Vec3::X),
        ] {
            let surface = cylinder(end, 2.);
            let moved = cubic(&end, &line);
            let mut last = None;
            for k in [0.76, 1., 2.] {
                let mut work = Budget::new(5);
                let b = pcurve_edge_gap(
                    &surface,
                    &pc,
                    &moved,
                    &span,
                    Aim::Width(k * d),
                    &mut work,
                    &Stop::new(),
                )
                .unwrap();
                assert!(
                    b.upper() >= 0.75 * d - 1e-9 && b.upper() < 0.76 * d,
                    "{b:?}"
                );
                assert_eq!(work.used(), 5);
                if let Some(prev) = last {
                    assert_eq!(b.upper().to_bits(), prev);
                }
                last = Some(b.upper().to_bits());
            }
            let mut short = Budget::new(5);
            let found = pcurve_edge_gap(
                &surface,
                &pc,
                &moved,
                &span,
                Aim::Width(0.7 * d),
                &mut short,
                &Stop::new(),
            );
            assert!(found.is_err(), "{found:?}");
            let mut bad = line;
            bad[1].1 = 0.01;
            let loose = cubic(&end, &bad);
            let check = pcurve_edge_gap(
                &surface,
                &pc,
                &loose,
                &span,
                Aim::near(0.001),
                &mut Budget::new(20000),
                &Stop::new(),
            )
            .unwrap();
            assert!(check.lower() > 0.001, "{check:?}");
        }
    }

    #[test]
    fn on_chart_moves_in_all_analytic_frames_but_rejects_an_interior_shift() {
        let frame = Frame::WORLD;
        let dest = tilted();
        let span = over(0., 1.);
        // A rational quarter circle at z=0 sits on every source carrier.
        let quarter = |f: &Frame, extra: f64| {
            let pts = [(2., 0., 0.), (2., 2., extra), (0., 2., 0.)]
                .map(|(x, y, z)| at(f, x, y, z).to_array());
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(
                    KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                    pts.to_vec(),
                    Some(vec![1., 0.5_f64.sqrt(), 1.]),
                )
                .unwrap(),
            ))
        };
        let shapes = |f| {
            [
                plane(f),
                cylinder(f, 2.),
                sphere(f, 2.),
                Surface::Cone(Cone::new(f, mm(2.), 0.1, Sense::Forward).unwrap()),
                Surface::Torus(Torus::new(f, mm(1.5), mm(0.5), Sense::Forward).unwrap()),
            ]
        };
        for (src, dst) in shapes(frame).into_iter().zip(shapes(dest)) {
            let chart = src.chart().unwrap();
            let refs = [Point3::new(2., 0., 0.), Point3::new(0., 2., 0.)].map(|p| chart.inverse(p));
            let pc = Curve2::OnChart(Arc::new(
                OnChart::new(quarter(&frame, 0.), chart, span, refs).unwrap(),
            ));
            let mut budget = Budget::new(4);
            let result = pcurve_edge_gap(
                &dst,
                &pc,
                &quarter(&dest, 0.),
                &span,
                Aim::Width(1e-8),
                &mut budget,
                &Stop::new(),
            );
            assert!(
                matches!(result,Ok(b)if b.upper() < 1e-8),
                "{dst:?} {result:?}"
            );
            assert_eq!(budget.used(), 4);
            let mut work = Budget::new(20000);
            let bad = pcurve_edge_gap(
                &dst,
                &pc,
                &quarter(&dest, 0.01),
                &span,
                Aim::near(1e-4),
                &mut work,
                &Stop::new(),
            )
            .unwrap();
            assert!(bad.lower() > 1e-4, "{dst:?} {bad:?}");
            if matches!(dst, Surface::Sphere(_) | Surface::Cone(_)) {
                // In the old frame the original curve and the edge are
                // different. Neither the own-chart nor the cubic pass
                // applies. Compare with the ordinary field search directly.
                let edge = quarter(&dest, 0.01);
                let field = PcurveField {
                    surface: &dst,
                    pcurve: &pc,
                    curve: &edge,
                    arcs: arcs_of(&dst),
                    lift: Lift::new(&dst, &pc, &edge, (0., 1.)),
                };
                let aim = Aim::near(1e-4);
                let mut breaks = knots3(&edge);
                breaks.extend(knots2(&pc));
                let cuts = cuts_of(0., 1., &breaks);
                let plain = |b: &mut Budget| distance(search(&field, &cuts, aim, b, &Stop::new()));
                let mut reference = Budget::new(20000);
                let direct = plain(&mut reference).unwrap();
                assert!(direct.lower() > 1e-4);
                let n = reference.used();
                assert!(plain(&mut Budget::new(n)).is_ok());
                assert!(plain(&mut Budget::new(n - 1)).is_err());
                // Never hide the cost of the unsuccessful placement proof.
                // With its four units available the same search must finish.
                let mut exact = Budget::new(n + 4);
                let rerun = pcurve_edge_gap(&dst, &pc, &edge, &span, aim, &mut exact, &Stop::new())
                    .unwrap();
                assert_eq!(rerun, direct);
                assert_eq!(exact.used(), n + 4);
                let short = pcurve_edge_gap(
                    &dst,
                    &pc,
                    &edge,
                    &span,
                    aim,
                    &mut Budget::new(n),
                    &Stop::new(),
                );
                if let Ok(b) = short {
                    assert!(b.lower() > 1e-4);
                } else {
                    assert!(matches!(
                        short,
                        Err(GapError::Undecided {
                            why: Short::Exhausted(_),
                            ..
                        })
                    ));
                }
            }
        }
    }

    #[test]
    fn a_chart_can_stay_behind_when_its_cylinder_and_space_curve_move() {
        let start = Frame::WORLD;
        let end = tilted();
        let original = cylinder(start, 2.);
        let span = over(0., 1.);
        let line = [(2., 0., 0.), (2., 0., 0.3), (2., 0., 0.7), (2., 0., 1.)];
        let curve = cubic(&start, &line);
        let pc = Curve2::OnChart(Arc::new(
            OnChart::new(
                curve,
                original.chart().unwrap(),
                span,
                [Point2::new(0., 0.), Point2::new(0., 1.)],
            )
            .unwrap(),
        ));
        for sense in [Sense::Forward, Sense::Reversed] {
            let surface = Surface::Cylinder(Cylinder::new(end, mm(2.), sense).unwrap());
            let moved = line.map(|(x, y, z)| (x, y, z * sense.sign()));
            let edge = cubic(&end, &moved);
            let mut work = Budget::new(5);
            let gap = pcurve_edge_gap(
                &surface,
                &pc,
                &edge,
                &span,
                Aim::Width(1e-8),
                &mut work,
                &Stop::new(),
            )
            .unwrap();
            assert!(gap.upper() < 1e-8);
            assert_eq!(work.used(), 5);
            let mut short = Budget::new(1);
            assert!(
                pcurve_edge_gap(
                    &surface,
                    &pc,
                    &edge,
                    &span,
                    Aim::Width(1e-8),
                    &mut short,
                    &Stop::new()
                )
                .is_err()
            );
            // Same ends, but the interior control moved off the wall.
            let mut wrong = moved;
            wrong[1].0 += 0.1;
            let bowed = cubic(&end, &wrong);
            let mut search = Budget::new(10000);
            let b = pcurve_edge_gap(
                &surface,
                &pc,
                &bowed,
                &span,
                Aim::near(1e-6),
                &mut search,
                &Stop::new(),
            )
            .unwrap();
            assert!(search.used() > 5);
            assert!(b.lower() > 1e-6 && b.upper() >= 0.04, "{b:?}");
            let stop = Stop::new();
            stop.set();
            assert!(
                pcurve_edge_gap(
                    &surface,
                    &pc,
                    &edge,
                    &span,
                    Aim::Width(1e-8),
                    &mut Budget::new(8),
                    &stop
                )
                .is_err()
            );
        }
    }

    #[test]
    fn a_moved_chart_preserves_the_rational_basis_and_charges_the_scan() {
        let start = Frame::WORLD;
        let end = tilted();
        let original = Surface::Cylinder(Cylinder::new(start, mm(2.), Sense::Reversed).unwrap());
        let target = cylinder(end, 2.);
        let span = over(0., 1.);
        let curve = |f: &Frame, sign: f64, k: f64, weight: f64, dz: f64| {
            let knots = KnotVector::new(2, vec![0., 0., 0., k, 1., 1., 1.]).unwrap();
            let pts = [0., 0.25, 0.75, 1.].map(|z| {
                let p = at(f, 2., 0., z * sign + dz);
                [p.x, p.y, p.z]
            });
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots, pts.to_vec(), Some(vec![1., weight, 1., 2.])).unwrap(),
            ))
        };
        let pc = Curve2::OnChart(Arc::new(
            OnChart::new(
                curve(&start, -1., 0.5, 0.25, 0.),
                original.chart().unwrap(),
                span,
                [Point2::new(0., 0.), Point2::new(0., 1.)],
            )
            .unwrap(),
        ));
        // Constant axial displacement: the exact gap is dz up to the
        // rounding of the controls in the tilted frame.
        let dz = 1e-6;
        let moved = curve(&end, 1., 0.5, 0.25, dz);
        let mut budget = Budget::new(6);
        let b = pcurve_edge_gap(
            &target,
            &pc,
            &moved,
            &span,
            Aim::Width(2. * dz),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(b.upper() >= dz - 1e-14 && b.upper() < dz + 1e-12, "{b:?}");
        assert_eq!(budget.used(), 6);
        // A changed knot, weight or parameter can leave both ends
        // unchanged or nearly so while moving the interior.
        for (p, c) in [
            (pc.clone(), curve(&end, 1., 0.6, 0.25, 0.)),
            (pc.clone(), curve(&end, 1., 0.5, 0.5, 0.)),
            (
                pc.reparametrized(scx_curve::ParamShift::try_affine(0.1, 1.).unwrap())
                    .unwrap(),
                moved.clone(),
            ),
        ] {
            let b = pcurve_edge_gap(
                &target,
                &p,
                &c,
                &over(0.2, 0.8),
                Aim::near(1e-5),
                &mut Budget::new(10000),
                &Stop::new(),
            )
            .unwrap();
            assert!(b.lower() > 1e-5, "{b:?}");
        }
    }

    /// A one-span cubic whose control points run most of a turn round the axis: the span's
    /// Bernstein form of `rho²` has negative coefficients, so neither the first pass nor the
    /// whole span is bounded, and the search halves it until its pieces are.
    #[test]
    fn a_span_its_bernstein_form_cannot_bound_is_halved_until_it_can() {
        let f = tilted();
        let r = 2.0;
        let s = cylinder(f, r);
        let o = over(0.0, 1.0);
        let ang = [0.0, 2.0, 4.0, 6.0_f64];
        let c = cubic(
            &f,
            &core::array::from_fn::<_, 4, _>(|i| {
                let a = ang[i];
                (r * fmath::cos(a), r * fmath::sin(a), 0.1 * a)
            }),
        );
        let ends = [Point2::new(0.0, 0.0), Point2::new(6.0, 0.6)];
        let on = OnChart::new(c.clone(), s.chart().unwrap(), o, ends).unwrap();
        let p = Curve2::OnChart(Arc::new(on));
        assert!(self_gap(&s, &p, &c, (0.0, 1.0), 1e-5).is_none());
        let truth = sampled(&f, &c, r, o);
        let width = truth / 100.0;
        let mut budget = Budget::new(1_000_000);
        let b =
            pcurve_edge_gap(&s, &p, &c, &o, Aim::Width(width), &mut budget, &Stop::new()).unwrap();
        assert!(b.width() <= width, "{b:?}");
        assert!(
            b.upper() >= truth && b.lower() <= truth + width,
            "{b:?} vs {truth}"
        );
    }

    /// A torus bound composes forms of degree `4p`, which the composed forms' size caps: a
    /// curve of degree 11 is never bounded however it is halved, so the Bezier search is not
    /// chosen for it (the field search decides it), while degree 10 is.
    #[test]
    fn a_torus_edge_too_high_a_degree_to_bound_is_left_to_the_field_search() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let f = tilted();
        let (big, small) = (1.5, 0.5);
        let s = torus(f, big, small);
        let o = over(0.0, 1.0);
        let rr = big + small;
        let on_degree = |p: usize| {
            let pts = (0..=p)
                .map(|i| {
                    let a = 0.05 * i as f64;
                    let q = at(&f, rr * fmath::cos(a), rr * fmath::sin(a), 0.0);
                    [q.x, q.y, q.z]
                })
                .collect();
            let mut knots = vec![0.0; p + 1];
            knots.extend(vec![1.0; p + 1]);
            let c = Curve::Nurbs(Arc::new(
                NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts, None).unwrap(),
            ));
            let ends = [Point2::new(0.0, 0.0), Point2::new(0.05 * p as f64, 0.0)];
            let on = OnChart::new(c.clone(), s.chart().unwrap(), o, ends).unwrap();
            let pc = Curve2::OnChart(Arc::new(on));
            let mut budget = Budget::new(1_000_000);
            let stop = Stop::new();
            let own = chart::OnOwnChart::of(&s, &pc, &c, (0.0, 1.0), || stop.check()).unwrap();
            own.map(|own| own.search((0.0, 1.0), Aim::Width(1e-3), &mut budget, || stop.check()))
        };
        assert!(on_degree(11).is_none());
        assert!(on_degree(10).is_some());
    }

    /// Row PF7877 (review 1243G): at one parameter there is no piece, and at a knot no span
    /// either: the gap is the point's own, not nothing.
    #[test]
    fn one_parameter_of_the_curve_is_bracketed_at_its_point() {
        let f = tilted();
        let r = 2.0;
        let s = cylinder(f, r);
        let whole = over(0.0, 2.0);
        let ang = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64];
        // a tenth of a millimetre outside the cylinder throughout
        let c = cubic(
            &f,
            &ang.map(|a| {
                (
                    (r + 0.1) * fmath::cos(a),
                    (r + 0.1) * fmath::sin(a),
                    0.1 * a,
                )
            }),
        );
        let ends = [Point2::new(0.0, 0.0), Point2::new(1.0, 0.1)];
        let on = OnChart::new(c.clone(), s.chart().unwrap(), whole, ends).unwrap();
        let p = Curve2::OnChart(Arc::new(on));
        let Curve::Nurbs(n) = &c else { unreachable!() };
        let mut ts = n.knots().to_vec();
        ts.push(0.35);
        for t in ts {
            let here = over(t, t);
            let truth = sampled(&f, &c, r, here);
            assert!(truth > 0.05, "{t}: {truth}");
            let mut budget = Budget::new(1_000);
            let got = pcurve_edge_gap(
                &s,
                &p,
                &c,
                &here,
                Aim::Width(1e-9),
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert!(
                got.lower() <= truth + 1e-12 && truth <= got.upper() + 1e-12,
                "{t}: {truth} {got:?}"
            );
        }
    }

    /// Over part of the curve, the pieces are clipped to it: the values at their ends are
    /// the part's, so the bracket is the part's own gap, not the whole curve's.
    #[test]
    fn a_part_of_the_curve_is_bracketed_on_that_part_alone() {
        let f = tilted();
        let r = 2.0;
        let s = cylinder(f, r);
        let whole = over(0.0, 2.0);
        let ang = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64];
        let c = cubic(
            &f,
            &ang.map(|a| (r * fmath::cos(a), r * fmath::sin(a), 0.1 * a)),
        );
        let p = pcurve_of(&c, &s, whole, coarse()).unwrap();
        for (a, b) in [(0.0, 0.3), (0.35, 1.7), (1.9, 2.0)] {
            let part = over(a, b);
            let truth = sampled(&f, &c, r, part);
            let width = truth.max(1e-9) / 1000.0;
            let mut budget = Budget::new(1_000_000);
            let got = pcurve_edge_gap(
                &s,
                &p,
                &c,
                &part,
                Aim::Width(width),
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert!(got.width() <= width, "{a} {b}: {got:?}");
            assert!(
                got.upper() >= truth && got.lower() <= truth + width,
                "{a} {b}: {got:?} vs {truth}"
            );
        }
    }

    /// On a torus the pieces bound `|d - r|` and the ends read it: a cubic bowing off a
    /// parallel of the tube is bracketed to the width asked.
    #[test]
    fn a_cubic_beside_a_torus_parallel_is_bracketed_to_the_width() {
        let f = tilted();
        let (big, small) = (1.5, 0.5);
        let s = torus(f, big, small);
        let o = over(0.0, 2.0);
        let rr = big + small;
        let ang = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64];
        let c = cubic(
            &f,
            &ang.map(|a| (rr * fmath::cos(a), rr * fmath::sin(a), 0.0)),
        );
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        assert!(matches!(p, Curve2::OnChart(_)), "{p:?}");
        // On the outer equator the tube's distance is `rho - big - small`.
        let truth = sampled(&f, &c, rr, o);
        let width = truth / 1000.0;
        let mut budget = Budget::new(1_000_000);
        let b =
            pcurve_edge_gap(&s, &p, &c, &o, Aim::Width(width), &mut budget, &Stop::new()).unwrap();
        assert!(b.width() <= width, "{b:?}");
        assert!(
            b.upper() >= truth && b.lower() <= truth + width,
            "{b:?} vs {truth}"
        );
    }

    #[test]
    fn a_plane_bounds_the_height() {
        let f = tilted();
        let s = plane(f);
        let o = over(0.0, 2.0);
        let c = cubic(
            &f,
            &[
                (0.0, 0.0, 3e-6),
                (0.5, 0.2, 3e-6),
                (1.0, 0.1, -3e-6),
                (1.5, 0.4, 3e-6),
                (2.0, 0.0, 1e-6),
                (2.4, 0.3, 3e-6),
            ],
        );
        // A NURBS edge on a plane gets a projected pcurve; the chart's is made directly.
        let ends = [Point2::new(0.0, 0.0), Point2::new(2.4, 0.3)];
        let on = OnChart::new(c.clone(), s.chart().unwrap(), o, ends).unwrap();
        let p = Curve2::OnChart(Arc::new(on));
        let g = self_gap(&s, &p, &c, (0.0, 2.0), 1e-5).unwrap();
        assert!(g.upper >= 3e-6 && g.upper <= 3e-6 + 1e-12, "{}", g.upper);
    }

    /// The cubic of [`a_plane_bounds_the_height`], heights `h` off the plane at its points.
    fn off_plane(f: &Frame, h: [f64; 6]) -> Curve {
        let xy = [
            (0.0, 0.0),
            (0.5, 0.2),
            (1.0, 0.1),
            (1.5, 0.4),
            (2.0, 0.0),
            (2.4, 0.3),
        ];
        cubic(
            f,
            &core::array::from_fn::<_, 6, _>(|i| (xy[i].0, xy[i].1, h[i])),
        )
    }

    #[test]
    fn a_projected_spline_on_a_plane_bounds_the_height_in_closed_form() {
        // A NURBS edge's pcurve on a plane is its projection, with the curve's knots
        // (`on_plane`): S(p(t)) - C(t) is then the B-spline of the points' heights, so the
        // largest height bounds it with no search (PF1512, 16806's plane edge).
        let f = tilted();
        let s = plane(f);
        let o = over(0.0, 2.0);
        let c = off_plane(&f, [3e-6, 3e-6, -3e-6, 3e-6, 1e-6, 3e-6]);
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        assert!(matches!(p, Curve2::Nurbs(_)), "{p:?}");
        let g = chart::plane_spline_gap(&s, &p, &c, (0.0, 2.0)).unwrap();
        assert!(g.upper >= 3e-6 && g.upper <= 3e-6 + 1e-12, "{}", g.upper);
        assert_eq!(g.spans, 2);
        // The search is not needed: the whole answer costs the two spans.
        let mut budget = Budget::new(2);
        let aim = Aim::Decide {
            allowance: 1e-5,
            width: 0.5e-5,
        };
        let b = pcurve_edge_gap(&s, &p, &c, &o, aim, &mut budget, &Stop::new()).unwrap();
        assert_eq!(b.exceeds(1e-5), Some(false));
        // Over part of the curve, only the spans it meets are read.
        let g = chart::plane_spline_gap(&s, &p, &c, (0.0, 0.5)).unwrap();
        assert_eq!(g.spans, 1);
    }

    #[test]
    fn a_plane_pcurve_with_other_knots_is_left_to_the_search() {
        let f = tilted();
        let s = plane(f);
        let o = over(0.0, 2.0);
        let c = off_plane(&f, [0.0; 6]);
        // The same curve with a knot inserted: same points in space, other control points.
        let Curve::Nurbs(n) = &c else { unreachable!() };
        let more = n.insert_knot(0.5, 1).unwrap();
        let p = pcurve_of(&Curve::Nurbs(Arc::new(more)), &s, o, coarse()).unwrap();
        assert!(chart::plane_spline_gap(&s, &p, &c, (0.0, 2.0)).is_none());
        // Off the curve's domain, it is not answered either.
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        assert!(chart::plane_spline_gap(&s, &p, &c, (-1.0, 2.0)).is_none());
    }

    /// A rational quadratic quarter arc of radius `r` about `f`'s axis at height `h`, its
    /// middle point moved out by `bow` (exact for `bow = 0`).
    fn quarter(f: &Frame, r: f64, h: f64, bow: f64) -> Curve {
        let m = r + bow;
        let pts = [(r, 0.0, h), (m, m, h), (0.0, r, h)]
            .map(|(x, y, z)| {
                let p = at(f, x, y, z);
                [p.x, p.y, p.z]
            })
            .to_vec();
        let w = vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0];
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, Some(w)).unwrap()))
    }

    /// `PF34`: an exact arc (a screw wall's row) bounds to rounding through the
    /// homogeneous points, where the hull of `rho^2` alone would not cancel.
    #[test]
    fn a_rational_arc_on_its_cylinder_is_decided_by_the_first_pass() {
        let f = tilted();
        let s = cylinder(f, 2.0);
        let o = over(0.0, 1.0);
        let c = quarter(&f, 2.0, 0.5, 0.0);
        let p = pcurve_of(&c, &s, o, res()).unwrap();
        let g = self_gap(&s, &p, &c, (0.0, 1.0), 1e-5).unwrap();
        assert!(g.upper <= 1e-12, "{}", g.upper);
        let mut budget = Budget::new(1_000_000);
        let aim = Aim::Decide {
            allowance: 1e-5,
            width: 1e-8,
        };
        let b = pcurve_edge_gap(&s, &p, &c, &o, aim, &mut budget, &Stop::new()).unwrap();
        // The pass's span is charged; no search unit is spent.
        assert_eq!(b.exceeds(1e-5), Some(false));
        assert!(budget.used() <= g.spans, "{}", budget.used());
    }

    #[test]
    fn a_bowed_rational_arc_is_bounded_from_above_and_closely() {
        let f = tilted();
        let r = 2.0;
        let s = cylinder(f, r);
        let o = over(0.0, 1.0);
        let c = quarter(&f, r, 0.5, 1e-4);
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        let truth = sampled(&f, &c, r, o);
        let g = self_gap(&s, &p, &c, (0.0, 1.0), 0.0).unwrap();
        assert!(truth > 1e-6, "{truth}");
        assert!(
            g.upper >= truth && g.upper <= 1.5 * truth,
            "{} vs {truth}",
            g.upper
        );
    }

    #[test]
    fn a_rational_arc_on_a_plane_bounds_the_height() {
        let f = tilted();
        let s = plane(f);
        let o = over(0.0, 1.0);
        let c = quarter(&f, 2.0, 3e-6, 0.0);
        let ends = [Point2::new(2.0, 0.0), Point2::new(0.0, 2.0)];
        let on = OnChart::new(c.clone(), s.chart().unwrap(), o, ends).unwrap();
        let p = Curve2::OnChart(Arc::new(on));
        let g = self_gap(&s, &p, &c, (0.0, 1.0), 1e-9).unwrap();
        assert!(g.upper >= 3e-6 && g.upper <= 3e-6 + 1e-12, "{}", g.upper);
    }

    /// The sampled gap of a curve's own chart pcurve: a lower bound on the true supremum.
    fn own_gap(s: &Surface, p: &Curve2, c: &Curve, o: Extent1d) -> f64 {
        (0..=4000)
            .map(|i| {
                let t = o.min() + o.length() * f64::from(i) / 4000.0;
                (s.point(p.point(t)) - c.point(t)).length()
            })
            .fold(0.0, f64::max)
    }

    /// PF800: a traced cubic on a cone (a tapered thread's crest) is bounded by its own chart
    /// in a few units, where the search took thousands. Both senses of the surface, and both
    /// signs of the half-angle: the cone's height runs along the sense's axis.
    #[test]
    fn a_cubic_on_a_cone_is_bounded_from_above_and_closely() {
        let f = tilted();
        let o = over(0.0, 2.0);
        for sense in [Sense::Forward, Sense::Reversed] {
            for half in [0.3, -0.3_f64] {
                let s = Surface::Cone(Cone::new(f, mm(2.0), half, sense).unwrap());
                let k = fmath::tan(half) * sense.sign();
                let c = cubic(
                    &f,
                    &[0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64].map(|a| {
                        let (z, r) = (0.5 * a, 2.0 + k * 0.5 * a);
                        (r * fmath::cos(a), r * fmath::sin(a), z)
                    }),
                );
                let p = pcurve_of(&c, &s, o, coarse()).unwrap();
                let truth = own_gap(&s, &p, &c, o);
                let g = self_gap(&s, &p, &c, (0.0, 2.0), 0.0).unwrap();
                assert!(truth > 1e-6, "{truth}");
                assert!(
                    g.upper >= truth && g.upper <= 1.5 * truth,
                    "{} vs {truth}",
                    g.upper
                );
            }
        }
    }

    /// The same on a sphere, with a polynomial cubic and with an exact rational parallel.
    #[test]
    fn a_curve_on_a_sphere_is_bounded_from_above_and_closely() {
        let f = tilted();
        let s = sphere(f, 2.0);
        let (h, r) = (0.5_f64, 3.75_f64.sqrt());
        let o = over(0.0, 2.0);
        let c = cubic(
            &f,
            &[0.0, 0.2, 0.4, 0.6, 0.8, 1.0_f64].map(|a| (r * fmath::cos(a), r * fmath::sin(a), h)),
        );
        let p = pcurve_of(&c, &s, o, coarse()).unwrap();
        let truth = own_gap(&s, &p, &c, o);
        let g = self_gap(&s, &p, &c, (0.0, 2.0), 0.0).unwrap();
        assert!(truth > 1e-6, "{truth}");
        assert!(
            g.upper >= truth && g.upper <= 1.5 * truth,
            "{} vs {truth}",
            g.upper
        );
        let (c, o) = (quarter(&f, r, h, 0.0), over(0.0, 1.0));
        let p = pcurve_of(&c, &s, o, res()).unwrap();
        let g = self_gap(&s, &p, &c, (0.0, 1.0), 1e-5).unwrap();
        assert!(g.upper <= 1e-12, "{}", g.upper);
    }

    /// The same on a torus (a fillet's tube), outside, on top and inside of it.
    #[test]
    fn a_cubic_on_a_torus_is_bounded_from_above_and_closely() {
        let f = tilted();
        let (major, minor) = (5.0, 1.5);
        let s = Surface::Torus(Torus::new(f, mm(major), mm(minor), Sense::Forward).unwrap());
        let o = over(0.0, 2.0);
        for tube in [0.0, 1.2, PI - 0.3] {
            let c = cubic(
                &f,
                &[0.0, 0.05, 0.1, 0.15, 0.2, 0.25_f64].map(|a| {
                    let v = tube + 2.0 * a;
                    let r = major + minor * fmath::cos(v);
                    (r * fmath::cos(a), r * fmath::sin(a), minor * fmath::sin(v))
                }),
            );
            let p = pcurve_of(&c, &s, o, coarse()).unwrap();
            let truth = own_gap(&s, &p, &c, o);
            let g = self_gap(&s, &p, &c, (0.0, 2.0), 0.0).unwrap();
            assert!(truth > 1e-6, "{truth}");
            assert!(
                g.upper >= truth && g.upper <= 1.5 * truth,
                "{} vs {truth}",
                g.upper
            );
        }
        // An exact parallel: the rounding alone.
        let (c, o) = (quarter(&f, major, minor, 0.0), over(0.0, 1.0));
        let p = pcurve_of(&c, &s, o, res()).unwrap();
        let g = self_gap(&s, &p, &c, (0.0, 1.0), 1e-5).unwrap();
        assert!(g.upper <= 1e-11, "{}", g.upper);
    }

    /// A cone's bound needs the span off the apex; one through it is left to the search.
    #[test]
    fn a_spline_through_the_apex_is_left_to_the_search() {
        let f = tilted();
        let s = Surface::Cone(Cone::new(f, mm(1.0), 0.25 * PI, Sense::Forward).unwrap());
        let c = cubic(
            &f,
            &[-1.5, -1.2, -0.9, -0.6, -0.3, 0.0].map(|z: f64| (1.0 + z, 0.0, z)),
        );
        let o = over(0.0, 2.0);
        let ends = [Point2::new(0.0, -1.5), Point2::new(0.0, 0.0)];
        let on = OnChart::new(c.clone(), s.chart().unwrap(), o, ends).unwrap();
        let p = Curve2::OnChart(Arc::new(on));
        assert!(self_gap(&s, &p, &c, (0.0, 2.0), 1e-5).is_none());
    }

    #[test]
    fn another_curve_or_surface_is_left_to_the_search() {
        let f = tilted();
        let s = cylinder(f, 2.0);
        let c = ruling(&f, 2.0);
        let p = pcurve_of(&c, &s, over(0.0, 2.0), res()).unwrap();
        let other = ruling(&f, 2.0 + 1e-12);
        assert!(self_gap(&s, &p, &other, (0.0, 2.0), 1e-5).is_none());
        let wider = cylinder(f, 2.0 + 1e-12);
        assert!(self_gap(&wider, &p, &c, (0.0, 2.0), 1e-5).is_none());
    }
}

/// SD242: the one-read jet the NURBS gap fields take ([`nurbs::jet2_centred`]) is the
/// second-order jet with its `C''` centred ([`nurbs::second_about_middle`]), to the bit: on a
/// polynomial and a rational curve, over pieces inside a span, across a knot and at a point.
#[test]
fn the_one_read_centred_jet_is_the_two_read_one_bit_for_bit() {
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.55, 1.0, 1.0, 1.0, 1.0];
    let pts = vec![
        [100.0, 0.0, 0.0],
        [101.0, 2.0, 0.5],
        [103.0, 2.5, -0.25],
        [104.0, 1.0, 1.0],
        [106.0, -1.0, 0.0],
        [107.0, 0.5, 0.75],
    ];
    let weights = vec![1.0, 0.8, 1.3, 0.9, 1.1, 1.0];
    let poly = NurbsCurve::new(
        KnotVector::new(3, knots.clone()).unwrap(),
        pts.clone(),
        None,
    );
    let rat = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, Some(weights));
    let bits = |v: Vec3<Ivl>| [v.x, v.y, v.z].map(|x| (x.lo.to_bits(), x.hi.to_bits()));
    for c in [poly, rat] {
        let c = Curve::Nurbs(Arc::new(c.unwrap()));
        for (lo, hi) in [
            (0.01, 0.02),
            (0.3, 0.3001),
            (0.41, 0.54),
            (0.5, 0.6),
            (0.25, 0.25),
            (0.9, 1.0),
        ] {
            let i = Ivl::new(lo, hi);
            let mut two = c.jet_over::<Ivl, 2>(i, Approach::Above);
            two.d[1] = nurbs::second_about_middle(&c, i, two.d[1]);
            let one = nurbs::jet2_centred(&c, i);
            let p = |q: Point3<Ivl>| bits(Vec3::new(q.x, q.y, q.z));
            assert_eq!(p(one.point), p(two.point), "point over [{lo}, {hi}]");
            assert_eq!(bits(one.d[0]), bits(two.d[0]), "C' over [{lo}, {hi}]");
            assert_eq!(bits(one.d[1]), bits(two.d[1]), "C'' over [{lo}, {hi}]");
        }
    }
}

/// Research 80 (`EC2d`): on a piece a tenth of a span of a many-knot cubic row far from the origin, the
/// centred `C''` lies inside the basis form's, is much narrower, and still holds `C''`
/// sampled across the piece.
#[test]
fn a_rows_second_derivative_about_its_middle_is_narrower_and_still_encloses_it() {
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    let spans = 200_u32;
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0; 4]);
    let pts = (0..spans + 3)
        .map(|i| {
            let a = f64::from(i) / f64::from(spans + 2);
            [100.0 + fmath::cos(a), fmath::sin(a), 0.01 * f64::from(i)]
        })
        .collect();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap(),
    ));
    let (lo, hi) = (0.4021, 0.4021 + 0.1 / f64::from(spans));
    let i = Ivl::new(lo, hi);
    let basis = c.jet_over::<Ivl, 2>(i, Approach::Above).d[1];
    let centred = nurbs::second_about_middle(&c, i, basis);
    for (b, m) in [
        (basis.x, centred.x),
        (basis.y, centred.y),
        (basis.z, centred.z),
    ] {
        assert!(b.lo <= m.lo && m.hi <= b.hi, "{m:?} outside {b:?}");
    }
    let width = |v: Vec3<Ivl>| (v.x.hi - v.x.lo).max(v.y.hi - v.y.lo).max(v.z.hi - v.z.lo);
    assert!(
        width(centred) * 10.0 < width(basis),
        "{centred:?} against {basis:?}"
    );
    for k in 0..=10 {
        let t = lo + (hi - lo) * f64::from(k) / 10.0;
        let s = c.jet_over::<Ivl, 2>(Ivl::from(t), Approach::Above).d[1];
        for (m, v) in [(centred.x, s.x), (centred.y, s.y), (centred.z, s.z)] {
            assert!(
                m.lo <= v.hi && v.lo <= m.hi,
                "C''({t}) = {v:?} outside {m:?}"
            );
        }
    }
}

/// A many-knot cubic, polynomial, on `[0, 1]`: `spans` simple knots, with a triple knot (a
/// kink, C0) at the middle when `kink`; control points `(x, y)` from `at`.
fn many_knots<const D: usize>(
    spans: u32,
    kink: bool,
    at: impl Fn(f64) -> [f64; D],
) -> NurbsCurve<D> {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let mut knots = vec![0.0; 4];
    for i in 1..spans {
        let k = f64::from(i) / f64::from(spans);
        knots.push(k);
        if kink && i == spans / 2 {
            knots.extend([k, k]);
        }
    }
    knots.extend([1.0; 4]);
    let n = knots.len() - 4;
    let pts = (0..n).map(|i| at(i as f64 / (n - 1) as f64)).collect();
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap()
}

/// Research 80 (`BL45l`): over a range across many simple knots, the second hodograph's
/// hull holds `C''` sampled on both sides of every knot inside, and is far narrower than the
/// basis form over the same range; a range with no knot inside, and a rational curve, take
/// no hull. A polynomial cubic breaks for the gap only at its C0 knots.
#[test]
fn a_many_knot_cubics_second_hodograph_holds_its_second_derivative() {
    use scx_nurbs::Approach;
    let spans = 300_u32;
    let c = Curve::Nurbs(Arc::new(many_knots(spans, false, |s| {
        [
            35.0 * fmath::cos(TAU * s),
            35.0 * fmath::sin(TAU * s),
            9.0 + s,
        ]
    })));
    let (lo, hi) = (0.2013, 0.2013 + 20.0 / f64::from(spans));
    let hull = nurbs::second_over_run(&c, lo, hi).unwrap();
    let basis = c.jet_over::<Ivl, 2>(Ivl::new(lo, hi), Approach::Above).d[1];
    let width = |v: Vec3<Ivl>| (v.x.hi - v.x.lo).max(v.y.hi - v.y.lo).max(v.z.hi - v.z.lo);
    assert!(
        width(hull) * 10.0 < width(basis),
        "{hull:?} against {basis:?}"
    );
    let ks: Vec<f64> = (1..spans)
        .map(|i| f64::from(i) / f64::from(spans))
        .filter(|&k| lo < k && k < hi)
        .collect();
    assert!(ks.len() >= 19);
    let mut ts: Vec<f64> = (0..=200)
        .map(|k| lo + (hi - lo) * f64::from(k) / 200.0)
        .collect();
    ts.extend(ks.iter().flat_map(|&k| [k - 1e-12, k + 1e-12]));
    for t in ts {
        for side in [Approach::Above, Approach::Below] {
            let s = c.jet_over::<Ivl, 2>(Ivl::from(t), side).d[1];
            for (m, v) in [(hull.x, s.x), (hull.y, s.y), (hull.z, s.z)] {
                assert!(
                    m.lo <= v.hi && v.lo <= m.hi,
                    "C''({t}) = {v:?} outside {m:?}"
                );
            }
        }
    }
    let inside = 0.2013 + 0.1 / f64::from(spans);
    assert!(nurbs::second_over_run(&c, 0.2013, inside).is_none());
    assert_eq!(nurbs::breaks_c1(&c).unwrap(), vec![0.0, 1.0]);
    let kinked = Curve::Nurbs(Arc::new(many_knots(spans, true, |s| [s, s * s, 0.0])));
    assert_eq!(nurbs::breaks_c1(&kinked).unwrap(), vec![0.0, 0.5, 1.0]);
    let quarter = NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
        ],
        Some(vec![
            1.0,
            std::f64::consts::FRAC_1_SQRT_2,
            1.0,
            std::f64::consts::FRAC_1_SQRT_2,
            1.0,
        ]),
    )
    .unwrap();
    let rational = Curve::Nurbs(Arc::new(quarter));
    assert!(nurbs::breaks_c1(&rational).is_none());
    assert!(nurbs::second_over_run(&rational, 0.1, 3.0).is_none());
}

/// Research 80 (`BL45l`): a many-knot cubic edge lying a height `h` off a NURBS plane
/// patch, its pcurve the same spline's `(x, y)` (so `S(p(t)) = C(t) - h z` exactly, by
/// affine invariance): the gap is `h`, with pieces across its simple knots bounded by the
/// hodograph hull, and with a kink (a C0 knot) still cut there.
#[test]
fn a_many_knot_edge_off_a_nurbs_plane_is_its_height() {
    let f = tilted();
    let s = nurbs_of(&plane(f), (-2.0, -2.0, 2.0, 2.0));
    for kink in [false, true] {
        let xy = |t: f64| [1.5 * t - 0.7, 0.3 * fmath::sin(7.0 * t)];
        let p = Curve2::Nurbs(Arc::new(many_knots(300, kink, xy)));
        for h in [0.0, 1e-6] {
            let c = Curve::Nurbs(Arc::new(many_knots(300, kink, |t| {
                let [x, y] = xy(t);
                at(&f, x, y, h).to_array()
            })));
            holds(pgap(&s, &p, &c, over(0.0, 1.0)), h);
        }
    }
}

/// A pcurve along the kink of a degree-one surface (`BL16p`, the lofted walls of the 1080
/// basins): `S` bilinear on two spans in `u`, `o + (u, v, u v)` left of `u = 1` and
/// `o + (u, v, v (2 - u) + (u - 1)(1 - v))` right of it, only C0 across the line. The
/// pcurve runs along `u = 1` within a few ulps either side, as a fitted one does, so every
/// piece's box holds the line. The edge is the line's image, `o + (1, t, t)`, written as a
/// cubic on 128 spans (its control points at the Greville abscissae): the gap is zero up to
/// the rounding. On the Lipschitz bound alone, `|D'|` enclosed in the curve's basis form
/// (wide with the control points' size over the span's length) shrank each piece's bound
/// only as fast as its length squared times that width: tens of thousands of points.
/// Piece by piece, each side's polynomial continued over the box, the chord bound takes the
/// curve's second hodograph instead, and the allowance is proved at once.
#[test]
fn a_pcurve_along_a_degree_one_kink_is_bounded_piece_by_piece() {
    use Curve2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    let o = [50.0, -30.0, 40.0];
    let at = |p: [f64; 3]| [o[0] + p[0], o[1] + p[1], o[2] + p[2]];
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = [
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
        [2.0, 0.0, 1.0],
        [2.0, 1.0, 0.0],
    ]
    .map(at)
    .to_vec();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap(),
    ));
    let e = 4.0 * f64::EPSILON;
    let p = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [1.0, 0.0],
                [1.0 + e, 1.0 / 3.0],
                [1.0 - e, 2.0 / 3.0],
                [1.0, 1.0],
            ],
            None,
        )
        .unwrap(),
    ));
    let n: u32 = 128;
    let mut knots = vec![0.0; 4];
    knots.extend((1..n).map(|i| f64::from(i) / f64::from(n)));
    knots.extend([1.0; 4]);
    let greville: Vec<[f64; 3]> = (0..knots.len() - 4)
        .map(|i| {
            let x = (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
            at([1.0, x, x])
        })
        .collect();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), greville, None).unwrap(),
    ));
    let allowance = 5e-6;
    let mut budget = Budget::new(10_000_000);
    let b = pcurve_edge_gap(
        &s,
        &p,
        &c,
        &over(0.0, 1.0),
        Aim::Against(allowance),
        &mut budget,
        &Stop::new(),
    );
    assert_eq!(b.map(|b| b.exceeds(allowance)), Ok(Some(false)));
    assert!(budget.used() < 5_000, "{} points", budget.used());
}

/// The probe's sheet (PF109): degree two by one, `x = 2u`, `y = 2v`, `z` quadratic in `u`.
fn sheet(weights: Option<Vec<f64>>, u_knots: Vec<f64>) -> Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let rows = u_knots.len() - 3;
    let pts: Vec<[f64; 3]> = (0..rows)
        .flat_map(|i| {
            let x = 2.0 * i as f64 / (rows - 1) as f64;
            let z = [0.0, 0.5, -0.2, 0.3, 0.1][i % 5];
            [[x, 0.0, z], [x, 2.0, 0.4 - z]]
        })
        .collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(2, u_knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(rows, 2, pts).unwrap(),
            weights.map(|w| Net::new(rows, 2, w).unwrap()),
        )
        .unwrap(),
    ))
}

/// A cubic pcurve through `ends`, its inner points moved off the line by `bend`.
fn cubic2(ends: [[f64; 2]; 2], bend: f64) -> Curve2 {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let [a, b] = ends;
    let at = |s: f64, k: f64| [a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1]) + k];
    Curve2::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                at(0.0, 0.0),
                at(1.0 / 3.0, bend),
                at(2.0 / 3.0, -bend),
                at(1.0, 0.0),
            ],
            None,
        )
        .unwrap(),
    ))
}

/// The cubic `S(p(t))` where `p` is a line in uv and `S` the polynomial sheet: degree two
/// plus one, so it is a cubic exactly, here by its values interpolated at four parameters.
fn made_on(s: &Surface, p: &Curve2) -> Curve {
    use scx_nurbs::{KnotVector, NurbsCurve};
    // Bezier points from the values at 0, 1/3, 2/3, 1 (the inverse of the sampling matrix).
    let f: Vec<Point3> = (0..4)
        .map(|i| s.point(p.point(f64::from(i) / 3.0)))
        .collect();
    let m = [
        [1.0, 0.0, 0.0, 0.0],
        [-5.0 / 6.0, 3.0, -1.5, 1.0 / 3.0],
        [1.0 / 3.0, -1.5, 3.0, -5.0 / 6.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let pts: Vec<[f64; 3]> = m
        .iter()
        .map(|r| {
            let mut q = [0.0; 3];
            for (k, w) in r.iter().enumerate() {
                q[0] += w * f[k].x;
                q[1] += w * f[k].y;
                q[2] += w * f[k].z;
            }
            q
        })
        .collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            pts,
            None,
        )
        .unwrap(),
    ))
}

/// The largest `|S(p(t)) - C(t)|` at 4001 parameters over `[0, 1]`: a lower bound of the
/// gap, within about `1e-7` of it on these curves.
fn sampled_gap(s: &Surface, p: &Curve2, c: &Curve) -> f64 {
    (0..=4000)
        .map(|i| {
            let t = f64::from(i) / 4000.0;
            (s.point(p.point(t)) - c.point(t)).length()
        })
        .fold(0.0, f64::max)
}

#[test]
fn a_curve_made_on_a_nurbs_sheet_is_bounded_in_closed_form_at_once() {
    let s = sheet(None, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let p = cubic2([[0.0, 0.2], [1.0, 0.7]], 0.0);
    let c = made_on(&s, &p);
    let mut budget = Budget::new(1_000_000);
    let b = pcurve_edge_gap(
        &s,
        &p,
        &c,
        &over(0.0, 1.0),
        Aim::Against(1e-12),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    // The interpolation's own rounding, and no subdivision: one piece.
    assert!(b.upper() < 1e-12, "{b:?}");
    assert_eq!(budget.used(), 1);
}

/// PF800: a pcurve fitted along a creased knot line lies a rounding on both sides of it, so
/// no piece of it is inside one cell and the search took thousands of points. It is bounded
/// on the cells of both sides at once.
#[test]
fn a_pcurve_along_a_creased_knot_line_is_bounded_in_closed_form() {
    let creased = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    for w in [
        None,
        Some(vec![1.0, 1.3, 0.7, 1.1, 1.2, 0.9, 1.0, 1.4, 0.8, 1.1]),
    ] {
        let s = sheet(w, creased.clone());
        for off in [0.0, 1e-13, 1e-12] {
            let p = cubic2([[0.5 - off, 0.1], [0.5 + off, 0.9]], 0.0);
            let c = made_on(&s, &cubic2([[0.5, 0.1], [0.5, 0.9]], 0.0));
            // A rational sheet's line is not the interpolated cubic: its gap is real.
            let truth = sampled_gap(&s, &p, &c);
            let mut budget = Budget::new(1_000_000);
            let b = pcurve_edge_gap(
                &s,
                &p,
                &c,
                &over(0.0, 1.0),
                Aim::Against(1e-2_f64.min(1e-10 + 100.0 * truth)),
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert!(truth <= b.upper(), "{off}: {truth} above {b:?}");
            assert!(b.upper() <= 1e-10 + 100.0 * truth, "{off}: {b:?}");
            assert_eq!(budget.used(), 1, "{off}");
        }
    }
}

/// The sides of a crease the pcurve crosses are both read: the far side's gap is found, and
/// the piece across it needs no search of its own.
#[test]
fn a_pcurve_across_a_crease_is_cut_there() {
    let s = sheet(None, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
    let p = cubic2([[0.05, 0.1], [0.95, 0.8]], 0.0);
    // A cubic through the crease misses both sides; the bracket holds the samples.
    let c = made_on(&s, &p);
    let truth = sampled_gap(&s, &p, &c);
    let mut budget = Budget::new(100_000);
    let b = pcurve_edge_gap(
        &s,
        &p,
        &c,
        &over(0.0, 1.0),
        Aim::Width(1e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(
        truth <= b.upper() && b.upper() <= truth + 1e-6,
        "{truth} {b:?}"
    );
    assert!(budget.used() < 64, "{} points", budget.used());
}

/// A smooth sheet of many knots costs no more units than it has cells, at a loose aim and at a
/// tight one: a piece is cut until it meets few cells, and then bounded on each of them.
#[test]
fn a_smooth_sheet_of_many_knots_costs_a_unit_a_cell_at_most() {
    let Surface::Nurbs(mut n) = sheet(None, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]) else {
        panic!("a NURBS sheet");
    };
    let p = cubic2([[0.0, 0.2], [1.0, 0.7]], 0.0);
    let c = made_on(&Surface::Nurbs(n.clone()), &p);
    for i in 1..64 {
        let t = f64::from(i) / 64.0;
        n = Arc::new(
            n.insert_knot(scx_nurbs_surface::ParamAxis::U, t, 1)
                .unwrap(),
        );
    }
    let s = Surface::Nurbs(n);
    for aim in [1e-3, 1e-7] {
        let mut budget = Budget::new(100_000);
        let b = pcurve_edge_gap(
            &s,
            &p,
            &c,
            &over(0.0, 1.0),
            Aim::Against(aim),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(b.upper() <= aim, "{aim}: {b:?}");
        assert!(budget.used() <= 64, "{aim}: {} points", budget.used());
    }
}

#[test]
fn the_closed_form_gap_holds_the_sampled_gap_on_rational_pieces() {
    // Rational, with a knot at u = 0.5 the pcurve crosses: the pieces across
    // it are bounded on both cells.
    let w = vec![1.0, 1.3, 0.7, 1.1, 1.2, 0.9, 1.0, 1.4];
    let s = sheet(Some(w), vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]);
    let line = cubic2([[0.05, 0.1], [0.95, 0.8]], 0.0);
    let c = made_on(&s, &line);
    for bend in [0.0, 1e-4, 3e-3] {
        let p = cubic2([[0.05, 0.1], [0.95, 0.8]], bend);
        let truth = sampled_gap(&s, &p, &c);
        let mut budget = Budget::new(10_000_000);
        let b = pcurve_edge_gap(
            &s,
            &p,
            &c,
            &over(0.0, 1.0),
            Aim::Width(1e-9),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        // The samples are a lower bound: the bracket holds them, as tight as asked.
        assert!(truth <= b.upper(), "{bend}: {truth} above {b:?}");
        assert!(
            b.upper() - b.lower() <= 1e-9,
            "{bend}: {b:?} wider than asked"
        );
        assert!(b.upper() - truth < 1e-7, "{bend}: {truth} far below {b:?}");
    }
}

/// The circle of radius 3 in `f` as a rational quadratic, cut to `4 n` spans.
fn rational_circle(f: &Frame, n: usize) -> NurbsCurve<3> {
    let half = 0.5_f64.sqrt();
    let corner = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let points = corner
        .iter()
        .map(|&(x, y)| at(f, 3.0 * x, 3.0 * y, 0.0).to_array())
        .collect();
    let weights = (0..9)
        .map(|i| if i % 2 == 0 { 1.0 } else { half })
        .collect();
    let knots = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
    let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
    let mut c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
    for i in (1..4 * n).filter(|i| i % n != 0) {
        c = c.insert_knot(i as f64 / n as f64, 1).unwrap();
    }
    c
}

/// A closed cubic of `n` spans whose control points run twice round an oval with ripples,
/// the same under a half turn about z (so a point on the z axis has tied nearest points).
fn rippled_loop(n: usize) -> NurbsCurve<3> {
    let count = n + 3;
    let mut knots = vec![0.0; 4];
    knots.extend((1..n).map(|i| i as f64));
    knots.extend([n as f64; 4]);
    let points = (0..count)
        .map(|i| {
            let t = TAU * i as f64 / (count - 1) as f64;
            let r = 1.0 + 0.1 * fmath::cos(6.0 * t);
            [5.0 * r * fmath::cos(t), 3.0 * r * fmath::sin(t), 0.2 * r]
        })
        .collect();
    let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
    NurbsCurve::new(knots, points, None).unwrap()
}

/// The nearest of `p` by the search over every span, and by [`nearest`], which drops the
/// far spans; each with its work.
fn both_ways(p: Point3, c: &Curve, o: (f64, f64), w: f64) -> [(Bracket, u64); 2] {
    let q = [Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)];
    let stop = Stop::new();
    let (mut all, mut few) = (Budget::unlimited(), Budget::unlimited());
    let field = Nearest {
        p: q,
        curve: c,
        fine_point: false,
    };
    let cuts = cuts_of(o.0, o.1, &knots3(c));
    let a = nearest_from(
        &field,
        &[cuts],
        None,
        o.0,
        Ask::enough(w, None),
        &mut all,
        &stop,
    )
    .unwrap();
    let b = nearest(q, c, o, Ask::enough(w, None), None, &mut few, &stop).unwrap();
    assert!(b.1 >= o.0 && b.1 <= o.1);
    [(a.0, all.used()), (b.0, few.used())]
}

#[test]
fn dropping_far_spans_keeps_the_nearest_of_a_rational_circle() {
    let f = tilted();
    let n = rational_circle(&f, 64);
    assert_eq!(n.span_tree().spans().len(), 256);
    let c = Curve::Nurbs(n.into());
    let w = 1e-9;
    // Off it, on it, at a knot, at its closing point, at its centre and on its axis (every
    // point tied), and near the centre.
    for (x, y, z) in [
        (5.0, 1.0, 0.5),
        (0.2, -0.7, 2.0),
        (3.0 * fmath::cos(1.0), 3.0 * fmath::sin(1.0), 0.0),
        (0.0, 3.0, 0.0),
        (3.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 4.0),
        (1e-7, 0.0, 0.0),
        (400.0, -300.0, 20.0),
    ] {
        let truth = fmath::hypot(fmath::hypot(x, y) - 3.0, z);
        for (b, _) in both_ways(at(&f, x, y, z), &c, (0.0, 4.0), w) {
            holds_within(b, truth, w.max(4e-12));
        }
    }
    // Over a quarter and a bit, the ends inside spans: the nearest of the far side's points
    // is the range's nearer end.
    let end = c.point(1.003);
    let p = at(&f, -2.0, 3.5, 0.0);
    let truth = p.distance(end);
    for (b, _) in both_ways(p, &c, (0.001, 1.003), w) {
        holds_within(b, truth, w);
    }
}

#[test]
fn dropping_far_spans_keeps_the_nearest_of_a_closed_spline() {
    let c = Curve::Nurbs(rippled_loop(400).into());
    let w = 1e-9;
    for p in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 7.0),
        Point3::new(1e-9, 0.0, 0.0),
        Point3::new(6.0, 2.0, 1.0),
        Point3::new(-2.5, -2.5, 0.3),
        Point3::new(0.0, 60.0, -10.0),
        c.point(0.0),
        c.point(200.0),
        c.point(133.37),
    ] {
        for o in [(0.0, 400.0), (17.3, 18.9), (90.5, 310.25)] {
            let [(a, _), (b, _)] = both_ways(p, &c, o, w);
            assert!(a.width() <= w && b.width() <= w, "{p:?} {o:?}: {a:?} {b:?}");
            assert!(
                a.lower() <= b.upper() && b.lower() <= a.upper(),
                "{p:?} {o:?}: {a:?} {b:?}"
            );
            // No point of the curve is nearer than the lower end.
            for i in 0..=4000 {
                let t = o.0 + (o.1 - o.0) * f64::from(i) / 4000.0;
                assert!(c.point(t).distance(p) >= b.lower() - 1e-14, "{p:?} {t}");
            }
        }
    }
}

/// The span-tree walk of a many-span curve charges a unit a node visited and polls the stop
/// (PF1434): the walk alone costs at least one unit per level of the tree on top of the
/// foot's and the search's, and a set stop ends it `Stopped`.
#[test]
fn walking_the_span_tree_charges_and_stops() {
    let n = rippled_loop(4000);
    let levels = u64::from(n.span_tree().nodes().len().ilog2());
    let c = Curve::Nurbs(n.into());
    let p = Point3::new(6.0, 2.0, 1.0);
    let q = [Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)];
    let stop = Stop::new();
    let mut foot = Budget::unlimited();
    let o = over(0.0, 4000.0);
    let _ = c.invert_within(p, Some(&o), &mut foot, &stop).unwrap();
    let mut all = Budget::unlimited();
    let got = nearest(
        q,
        &c,
        (0.0, 4000.0),
        Ask::enough(1e-9, None),
        None,
        &mut all,
        &stop,
    );
    assert!(got.is_ok(), "{got:?}");
    assert!(
        all.used() > foot.used() + levels,
        "{} {} {levels}",
        all.used(),
        foot.used()
    );
    stop.set();
    let mut b = Budget::unlimited();
    let got = nearest(
        q,
        &c,
        (0.0, 4000.0),
        Ask::enough(1e-9, None),
        None,
        &mut b,
        &stop,
    );
    assert!(matches!(got, Err(Short::Stopped)), "{got:?}");
}

/// PF4804: a point decided against a tolerance (`Aim::Decide`, a rim point against a
/// stretch) ends once its bracket is on one side, with the decision the bracket narrowed to
/// the width gives, for a circle of few spans and of many, at points on it, either side of
/// the tolerance and far off. Narrowed to the width as well, the off points cost more.
#[test]
fn a_point_decided_against_a_tolerance_stops_once_decided() {
    let f = tilted();
    let tol = 1e-5;
    let aim = Aim::Decide {
        allowance: tol,
        width: 1e-3 * tol,
    };
    // What the search narrowed a decided point to before: the same inner width.
    let narrowed = Aim::Width(1e-3 * tol);
    for spans in [1, 64] {
        let c = Curve::Nurbs(rational_circle(&f, spans).into());
        let o = over(0.0, 4.0);
        let mut saved = 0;
        for off in [0.0, 0.5 * tol, 0.9 * tol, 1.1 * tol, 2.0 * tol, 1e-2, 1.0] {
            let p = at(
                &f,
                (3.0 + off) * fmath::cos(0.3),
                (3.0 + off) * fmath::sin(0.3),
                0.0,
            );
            let run = |aim: Aim| {
                let mut budget = Budget::unlimited();
                let b = point_curve_gap(p, &c, &o, aim, &mut budget, &Stop::new()).unwrap();
                (b, budget.used())
            };
            let ((decided, cheap), (full, dear)) = (run(aim), run(narrowed));
            holds_within(decided, off, decided.width());
            assert_eq!(
                decided.exceeds(tol),
                Some(off > tol),
                "{spans} {off}: {decided:?}"
            );
            assert_eq!(
                decided.exceeds(tol),
                full.exceeds(tol),
                "{spans} {off}: {full:?}"
            );
            assert!(cheap <= dear, "{spans} {off}: {cheap} > {dear}");
            saved += dear - cheap;
        }
        assert!(saved > 0, "{spans}: nothing saved");
    }
}

#[test]
fn a_nearest_is_the_same_before_and_after_the_span_tree_is_built() {
    let built = rippled_loop(400);
    let fresh = rippled_loop(400);
    assert_eq!(built.span_tree().spans().len(), 400);
    let p = Point3::new(6.0, 2.0, 1.0);
    let run = |n: NurbsCurve<3>| {
        let mut budget = Budget::unlimited();
        let c = Curve::Nurbs(n.into());
        let o = over(0.0, 400.0);
        let b = point_curve_gap(p, &c, &o, Aim::Width(1e-9), &mut budget, &Stop::new());
        (b.unwrap(), budget.used())
    };
    assert_eq!(run(built), run(fresh));
}

/// PF756: an arc against an edge of many spans paid for every span at each of its points
/// (the shelled frustum's gate: minutes). The work now hardly grows with the spans.
#[test]
fn the_work_of_an_arc_against_a_many_span_edge_does_not_grow_with_the_spans() {
    let arc = circle(&tilted(), (0.0, 0.0, 0.5), 3.0);
    let work = |n: usize| {
        let edge = Curve::Nurbs(rational_circle(&tilted(), n).into());
        let mut budget = Budget::unlimited();
        let (a, b) = (over(0.3, 0.5), over(0.0, 4.0));
        let aim = Aim::Decide {
            allowance: 1e-5,
            width: 1e-6,
        };
        let r = curve_curve_gap(&arc, &a, &edge, &b, aim, &mut budget, &Stop::new());
        assert!(r.unwrap().exceeds(1e-5).unwrap());
        budget.used()
    };
    let (few, many) = (work(16), work(512));
    println!("work {few} on 64 spans, {many} on 2048");
    assert!(many < 2000 && many < 3 * few, "{few} {many}");
}

/// A ruled triangle with one side collapsed to one point (the pin's `collapsed_triangle`,
/// #24097): between the cubics `a` and `b`, cubic along them and linear across, both starting
/// at that point (the patch a loft between two curves that meet at one end gives, at the size
/// of the pin's report: a quarter circle of radius 6 m in `z = 0` and a line to a corner 5 m
/// up). The curves run along `u`, at `v = 0` and `v = 1`, and the side `u = 0` is collapsed;
/// `transposed`, they run along `v` and the side `v = 0` is. Every control point has
/// `z >= 0`, so the surface (in their hull) has too.
fn collapsed_triangle(transposed: bool) -> (Surface, [[f64; 3]; 4], [[f64; 3]; 4]) {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let r = 6000.0;
    // a cubic Bezier quarter circle (its own curve: the test needs no circle)
    let k4 = 0.552_284_749_830_793_4 * r;
    let a = [[0.0, -r, 0.0], [k4, -r, 0.0], [r, -k4, 0.0], [r, 0.0, 0.0]];
    let (s, e) = (a[0], [3000.0, -1500.0, 5000.0]);
    let b: [[f64; 3]; 4] = std::array::from_fn(|i| {
        let t = i as f64 / 3.0;
        std::array::from_fn(|c| s[c] + t * (e[c] - s[c]))
    });
    let cubic = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let linear = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = if transposed {
        let pts = a.iter().chain(b.iter()).copied().collect();
        NurbsSurface::new(linear(), cubic(), Net::new(2, 4, pts).unwrap(), None)
    } else {
        let pts = (0..4).flat_map(|i| [a[i], b[i]]).collect();
        NurbsSurface::new(cubic(), linear(), Net::new(4, 2, pts).unwrap(), None)
    }
    .unwrap();
    (Surface::Nurbs(Arc::new(n)), a, b)
}

/// The cubic Bezier curve through the control points `p` on `[0, 1]`.
fn bezier3(p: &[[f64; 3]; 4]) -> Curve {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(kv, p.to_vec(), None).unwrap()))
}

/// The pin's `a_side_from_a_collapsed_corner_is_bounded_by_its_distance` (#24097): each side
/// of a triangle with a side collapsed to a point is bounded by its distance from the
/// surface, whichever parameter the collapsed side is across and whichever way the side runs.
/// The pin's sampled correspondence could take another parameter of the collapsed side at
/// the corner and swing across the net (a bound of 11.6 on a line lying on its face); scx
/// bounds each piece through the certified feet of its ends or either foot held, so the
/// corner's free parameter only costs a piece's held bound. Both sides lie on the surface
/// (rows of its net at clamped ends): gap 0, bounded within the pin's `2 floor`. The quarter
/// circle moved `d` down has gap `d` (the surface is in `z >= 0` and the circle's own points
/// are on it): the bracket holds `d` within the width asked.
#[test]
fn a_side_from_a_collapsed_corner_is_bounded_by_its_distance() {
    let floor = 1e-6;
    let rev = |p: &[[f64; 3]; 4]| [p[3], p[2], p[1], p[0]];
    for transposed in [false, true] {
        let (s, a, b) = collapsed_triangle(transposed);
        let bound = |side: &[[f64; 3]; 4]| ngap(&bezier3(side), over(0.0, 1.0), &s, floor);
        for (name, side) in [
            ("a", a),
            ("b", b),
            ("a reversed", rev(&a)),
            ("b reversed", rev(&b)),
        ] {
            let g = bound(&side);
            assert!(
                g.upper() <= 2.0 * floor,
                "{name} (transposed {transposed}): {g:?}"
            );
        }
        let d = 0.5;
        for (name, side) in [("a moved", a), ("a moved, reversed", rev(&a))] {
            let g = bound(&side.map(|[x, y, z]| [x, y, z - d]));
            assert!(
                g.lower() <= d * (1.0 + 1e-12) && d <= g.upper() && g.width() <= floor,
                "{name} (transposed {transposed}): {g:?} against {d:e}"
            );
        }
    }
}

/// A circle of radius `r` about local `(c, 0, 0)` of `f` in its `xz` plane, the plane
/// through the axis.
fn meridian(f: &Frame, c: f64, r: f64) -> Curve {
    let fr = frame_at(at(f, c, 0.0, 0.0), *f.y(), *f.x());
    Curve::Circle(Circle::new(fr, mm(r), Sense::Forward).unwrap())
}

/// PF1152: a horn torus's meridian runs through the pinch pole, where `sqrt(x^2 + y^2)` has
/// no bounded derivatives; in the meridian's plane the distance is smooth there, and the
/// whole meridian closes in a few hundred points (before, the pieces beside the pole were
/// cut to picometres and the search ran on to any budget).
#[test]
fn a_horn_torus_meridian_through_its_pinch_closes_in_its_plane() {
    let f = tilted();
    let r = 5.0;
    let s = Surface::Torus(Torus::horn(f, mm(r), Sense::Forward).unwrap());
    for (lo, hi) in [(0.0, TAU), (PI - 0.14, PI), (PI, PI + 1e-3)] {
        let mut budget = Budget::new(100_000);
        let b = curve_surface_gap(
            &meridian(&f, r, r),
            &over(lo, hi),
            &s,
            Aim::Against(1e-5),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(b.upper() <= 1e-5, "{lo} {hi}: {b:?}");
        assert!(budget.used() < 5_000, "{lo} {hi}: {} units", budget.used());
    }
}

/// The plane's bound is sound where the curve crosses the axis: a circle in the meridian
/// plane about `(2, 0, 0)` of radius 5 crosses it twice, and its gap from the horn torus is
/// the largest over it of the distance from the nearer of the two tube circles.
#[test]
fn a_circle_crossing_a_horn_torus_axis_in_its_plane_is_bracketed() {
    let f = tilted();
    let r = 5.0;
    let s = Surface::Torus(Torus::horn(f, mm(r), Sense::Forward).unwrap());
    let truth = (0..=20_000)
        .map(|i| {
            let (sn, cs) = fmath::sin_cos(TAU * f64::from(i) / 20_000.0);
            let (x, z) = (2.0 + 5.0 * cs, 5.0 * sn);
            let tube = |c: f64| ((x - c) * (x - c) + z * z).sqrt();
            (tube(r).min(tube(-r)) - r).abs()
        })
        .fold(0.0, f64::max);
    let mut budget = Budget::new(1_000_000);
    let b = curve_surface_gap(
        &meridian(&f, 2.0, 5.0),
        &over(0.0, TAU),
        &s,
        Aim::Width(1e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(b.upper() >= truth - 1e-12, "{b:?} below {truth}");
    assert!(b.lower() <= truth + 1e-9, "{b:?} above {truth}");
}

/// A middle point whose Newton-only foot is within the search's largest lower end is
/// settled without the global search (row SD157), with a bracket that holds the truth.
#[test]
fn a_middle_under_the_largest_lower_end_is_settled_by_newton_alone() {
    let f = tilted();
    let s = nurbs_of(&plane(f), (-1.0, -1.0, 1.0, 1.0));
    let Surface::Nurbs(n) = &s else {
        unreachable!()
    };
    let h = 0.25;
    let c = line(at(&f, -0.8, -0.5, h), *f.x() + *f.y() * 0.5);
    let field = nurbs::CurveToNurbs::new(&c, n, 0.0);
    let stop = Stop::new();
    let mut budget = Budget::new(50_000_000);
    let (_, ma) = field.at(0.0, &mut budget, &stop).unwrap();
    let (_, mb) = field.at(1.5, &mut budget, &stop).unwrap();
    let (a, b) = ((0.0, ma), (1.5, mb));
    // A floor at the height or above: the point's distance, `h`, is shown under it by the
    // surface's point Newton reached, with a bracket that still holds `h`.
    for floor in [h + 1e-9, 1.0] {
        let (got, _) = field
            .under(0.75, a, b, floor, &mut budget, &stop)
            .unwrap()
            .expect("settled by the local foot");
        assert!(got.upper() <= floor, "{got:?} over {floor}");
        assert!(
            got.lower() <= h && h <= got.upper(),
            "{got:?} does not hold {h}"
        );
    }
}

/// A middle point whose Newton-only foot is not within the floor falls through to the full
/// search (row SD157).
#[test]
fn a_middle_over_the_largest_lower_end_falls_through_to_the_full_search() {
    let f = tilted();
    let s = nurbs_of(&plane(f), (-1.0, -1.0, 1.0, 1.0));
    let Surface::Nurbs(n) = &s else {
        unreachable!()
    };
    let h = 0.25;
    let c = line(at(&f, -0.8, -0.5, h), *f.x() + *f.y() * 0.5);
    let field = nurbs::CurveToNurbs::new(&c, n, 0.0);
    let stop = Stop::new();
    let mut budget = Budget::new(50_000_000);
    let (_, ma) = field.at(0.0, &mut budget, &stop).unwrap();
    let (_, mb) = field.at(1.5, &mut budget, &stop).unwrap();
    let (a, b) = ((0.0, ma), (1.5, mb));
    // Under the height: no point of the surface is that near, so none is shown under it.
    let got = field
        .under(0.75, a, b, h - 1e-6, &mut budget, &stop)
        .unwrap();
    assert!(got.is_none());
    // A floor below zero (the lower end of a point on the surface, padded) is never met: no
    // Newton run, no work charged.
    let used = budget.used();
    let got = field.under(0.75, a, b, -1e-6, &mut budget, &stop).unwrap();
    assert!(got.is_none());
    assert_eq!(budget.used(), used);
    // The full search there holds the height.
    let (full, _) = field.between(0.75, a, b, &mut budget, &stop).unwrap();
    holds(full, h);
}

/// A line rising off a plane patch: the middles below the far end's lower end are settled
/// by Newton alone (`Field::under`), and the bracket still holds the far end's height to
/// the width, the same as each call.
#[test]
fn a_rising_line_over_a_patch_is_bracketed_with_its_middles_settled() {
    let f = tilted();
    let s = nurbs_of(&plane(f), (-1.0, -1.0, 1.0, 1.0));
    let d = line(
        at(&f, -0.8, -0.5, 0.0),
        *f.x() + *f.y() * 0.5 + *f.z() * 0.2,
    );
    let b = ngap(&d, over(0.0, 1.5), &s, W);
    holds_within(b, 0.3, W);
    assert_eq!(b, ngap(&d, over(0.0, 1.5), &s, W));
}

/// A point's mark is what the piece bounds on either side of it read there: the curve's
/// location for an analytic surface, the lower end of `q` for the nearest search. So a piece
/// bounded from its points' marks is bounded bit for bit as from values computed afresh
/// (row SD157).
#[test]
fn a_pieces_bound_from_its_points_marks_is_its_bound_from_fresh_values() {
    let f = tilted();
    let curves = [
        circle(&f, (0.2, -0.1, 0.3), 2.5),
        line(at(&f, -1.0, 0.5, 0.2), *f.x() + *f.z() * 0.3),
    ];
    let surfaces = [
        cylinder(f, 2.0),
        sphere(f, 2.0),
        Surface::Torus(Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap()),
    ];
    let pieces = [(0.0, 0.5), (0.3, 0.31), (1.0, 2.0)];
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    for c in &curves {
        for s in &surfaces {
            let (kind, axes) = kind_of(s).unwrap();
            let about = About::new(kind, &axes);
            // With and without the curve's jet as a second source.
            for alt in [None, Some(Source::Jet { curve: c, about })] {
                let field = ToSurface {
                    src: Source::new(c, kind, about),
                    alt,
                    kind,
                };
                let fresh = |t: f64| Locs {
                    src: field.src.loc(Ivl::from(t)),
                    alt: field.alt.as_ref().map(|alt| alt.loc(Ivl::from(t))),
                };
                for (a, b) in pieces {
                    let (_, ma) = field.at(a, &mut budget, &stop).unwrap();
                    let (_, mb) = field.at(b, &mut budget, &stop).unwrap();
                    let marked = field.piece((a, ma), (b, mb));
                    let afresh = field.piece((a, fresh(a)), (b, fresh(b)));
                    assert_eq!(marked.to_bits(), afresh.to_bits(), "{a} {b}");
                }
            }
        }
        let p = at(&f, 0.5, -0.2, 1.0);
        let field = Nearest {
            fine_point: false,
            p: [Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)],
            curve: c,
        };
        for (a, b) in pieces {
            let (_, ma) = field.at(a, &mut budget, &stop).unwrap();
            let (_, mb) = field.at(b, &mut budget, &stop).unwrap();
            let fresh = |t: f64| field.q(Ivl::from(t)).0.f.lo;
            let marked = field.piece((a, ma), (b, mb));
            let afresh = field.piece((a, fresh(a)), (b, fresh(b)));
            assert_eq!(marked.to_bits(), afresh.to_bits(), "{a} {b}");
        }
    }
}

/// A line falling onto a plane patch: the search's first cut is its largest gap, and the
/// cuts after it, each under that cut's lower end, are settled by Newton alone from the cut
/// before (`Field::under` at the start); the bracket still holds the first cut's height to
/// the width, the same as each call (row SD157).
#[test]
fn a_falling_line_over_a_patch_is_bracketed_with_its_later_cuts_settled() {
    let f = tilted();
    let s = nurbs_of(&plane(f), (-1.0, -1.0, 1.0, 1.0));
    let d = line(
        at(&f, -0.8, -0.5, 0.3),
        *f.x() + *f.y() * 0.5 - *f.z() * 0.2,
    );
    let b = ngap(&d, over(0.0, 1.5), &s, W);
    holds_within(b, 0.3, W);
    assert_eq!(b, ngap(&d, over(0.0, 1.5), &s, W));
}

/// `PF2338`: a curve of many knots at a height `h` over a plane's NURBS patch, curved in the
/// plane, is bracketed to the width holding `h`; its pieces take `C''` about their middles
/// ([`nurbs::second_about_middle`]), so the search settles them in few cuts. The basis form of
/// `C''` grows with the control points over the span's length squared: on fillets 25210's band
/// gap it held the search at 15,721 pieces where the centred form takes 3,581; here it took
/// four and a half times the budget.
#[test]
fn a_many_knot_curve_over_a_nurbs_patch_is_bracketed_in_few_cuts() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    let s = nurbs_of(&plane(f), (-1.0, -1.0, 1.0, 1.0));
    let h = 1e-3;
    let spans = 400_u32;
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0; 4]);
    let pts = (0..spans + 3)
        .map(|i| {
            let a = f64::from(i) / f64::from(spans + 2);
            let p = at(&f, -0.8 + 1.6 * a, 0.4 * fmath::sin(TAU * a), h);
            [p.x, p.y, p.z]
        })
        .collect();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap(),
    ));
    let mut budget = Budget::new(100_000_000);
    let b = curve_surface_gap(
        &c,
        &over(0.0, 1.0),
        &s,
        Aim::Width(1e-7),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(
        b.lower() <= h + 1e-12 && h <= b.upper() + 1e-12,
        "{b:?} does not hold {h}"
    );
    assert!(b.width() <= 1e-7, "{b:?}");
    // 360,600 units with the centred form; the basis form alone took 1,609,660.
    assert!(budget.used() < 800_000, "{} units", budget.used());
}

// ---------------------------------------------------------------------------------------
// Knots at a piece's end (the pin's #27186, #27274, #27340; repin group trim-gap-proofs).

/// A degree-one 3D curve through `points` on `knots`.
fn poly3(points: &[Point3], knots: Vec<f64>) -> Curve {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let pts = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap(),
    ))
}

/// A degree-one pcurve through `points` on `knots`.
fn poly2(points: &[[f64; 2]], knots: Vec<f64>) -> Curve2 {
    use scx_nurbs::{KnotVector, NurbsCurve};
    Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap(),
    ))
}

/// The pin's `a_corner_of_the_curve_at_a_pieces_end_costs_no_piece_at_equal_parameters`
/// (#27186, tangency-labs/solidcraft#25065): a corner of the curve at `0.5`, a piece's end.
/// With the pcurve's own corner there the gap is `lift` everywhere; under a straight pcurve
/// with the curve's corner alone lifted it rises straight to `lift` at the corner and falls
/// after. Either way the gap is linear on each side of the corner, so the pieces the search
/// starts from close as they stand: the search is cut at the corner, and a piece that ends
/// on it takes the jets of the span it lies in. On a plane and on a bilinear NURBS sheet of
/// that plane (the closed form per piece), no point past the first cuts.
#[test]
fn a_corner_of_the_curve_at_a_pieces_end_costs_no_piece() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let f = tilted();
    let lift = 2.0e-4;
    let (a, m, b) = ([0.2, 0.3], [0.5, 0.325], [0.8, 0.35]);
    let cornered = [a, [0.5, 0.7], b];
    let knots = vec![0.0, 0.0, 0.5, 1.0, 1.0];
    let line = vec![0.0, 0.0, 1.0, 1.0];
    let pt = |q: [f64; 2], h: f64| at(&f, q[0], q[1], h);
    let corner = |x: f64, y: f64| {
        let p = at(&f, x, y, 0.0);
        [p.x, p.y, p.z]
    };
    let unit = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        corner(0.0, 0.0),
        corner(0.0, 1.0),
        corner(1.0, 0.0),
        corner(1.0, 1.0),
    ];
    let sheet = Surface::Nurbs(Arc::new(
        NurbsSurface::new(unit(), unit(), Net::new(2, 2, net).unwrap(), None).unwrap(),
    ));
    let pairs = [
        (
            poly3(&cornered.map(|q| pt(q, lift)), knots.clone()),
            poly2(&cornered, knots.clone()),
        ),
        (
            poly3(&[pt(a, 0.0), pt(m, lift), pt(b, 0.0)], knots),
            poly2(&[a, b], line),
        ),
    ];
    // (the first cuts: `FIRST` pieces on each side of the corner)
    let first = 2 * FIRST as u64 + 1;
    for (i, (c, p)) in pairs.iter().enumerate() {
        for (name, s) in [("plane", plane(f)), ("sheet", sheet.clone())] {
            for aim in [Aim::Width(1e-12), Aim::Against(lift * 0.999)] {
                let mut budget = Budget::new(1_000_000);
                let got =
                    pcurve_edge_gap(&s, p, c, &over(0.0, 1.0), aim, &mut budget, &Stop::new())
                        .unwrap();
                let slack = 1e-9 * lift;
                assert!(
                    got.lower() <= lift + slack && lift <= got.upper() + slack,
                    "pair {i} on the {name}, {aim:?}: {got:?} does not hold {lift}"
                );
                assert!(got.width() <= 1e-12, "pair {i} on the {name}: {got:?}");
                assert!(
                    budget.used() <= first,
                    "pair {i} on the {name}, {aim:?}: {} points",
                    budget.used()
                );
            }
        }
    }
}

/// The pin's `quarter_circle_on_a_cone`: a rational cone, one quadratic span around (`u` in
/// `[0, 1]`) and straight along (`v` in `[0, 1]`, radius `10 + 2.5 v` at height `10 v`); its
/// circle at `v = 0.5`, as one span or (`cut`) with a knot of full multiplicity at `0.5`,
/// the same curve to rounding (de Casteljau's halves of its homogeneous points); and the
/// cubic pcurve `u = t` whose `v` control values are `0.5 -+ 1e-11` in turn.
fn quarter_circle_on_a_cone(cut: bool) -> (Surface, Curve2, Curve) {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let around = [[1.0, 0.0, 1.0], [1.0, 1.0, w], [0.0, 1.0, 1.0]];
    let at = |[x, y, w]: [f64; 3], v: f64| {
        let r = 10.0 + 2.5 * v;
        [w * r * x, w * r * y, w * 10.0 * v, w]
    };
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for c in around {
        for v in [0.0, 1.0] {
            let [x, y, z, ww] = at(c, v);
            pts.push([x / ww, y / ww, z / ww]);
            ws.push(ww);
        }
    }
    let cone = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            Some(Net::new(3, 2, ws).unwrap()),
        )
        .unwrap(),
    ));
    let [p0, p1, p2] = around.map(|c| at(c, 0.5));
    let mean = |a: [f64; 4], b: [f64; 4]| [0, 1, 2, 3].map(|i| 0.5 * (a[i] + b[i]));
    let (points, knots) = if cut {
        let (before, after) = (mean(p0, p1), mean(p1, p2));
        (
            vec![p0, before, mean(before, after), after, p2],
            vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        )
    } else {
        (vec![p0, p1, p2], vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
    };
    let weighted = points.iter().map(|q| [q[0], q[1], q[2]]).collect();
    let weights = points.iter().map(|q| q[3]).collect();
    let circle = Curve::Nurbs(Arc::new(
        NurbsCurve::from_homogeneous(KnotVector::new(2, knots).unwrap(), weighted, weights)
            .unwrap(),
    ));
    let mut knots = vec![0.0; 4];
    knots.extend((1..8).map(|i| 0.125 * f64::from(i)));
    knots.extend([1.0; 4]);
    // (`u` at the knots' averages: the cubic is `u = t`)
    let tp: Vec<[f64; 2]> = (0..11)
        .map(|i| {
            let u = (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
            let side = if i % 2 == 0 { -1.0e-11 } else { 1.0e-11 };
            [u, 0.5 + side]
        })
        .collect();
    let trim = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), tp, None).unwrap(),
    ));
    (cone, trim, circle)
}

/// The pin's `a_piece_that_ends_on_a_knot_of_its_curve_is_bounded_as_one_with_no_knot_there`
/// (#27186): the circle cut at `0.5` (a piece's end, the search being cut at the knot)
/// is bounded as the uncut one, in as many points, and both brackets hold the sampled gap
/// (the pcurve's wobble times the cone's slope).
#[test]
fn a_knot_of_the_curve_at_a_pieces_end_costs_no_more_than_none() {
    let o = over(0.25, 0.75);
    let mut runs = Vec::new();
    for cut in [false, true] {
        let (s, p, c) = quarter_circle_on_a_cone(cut);
        let mut sampled = 0.0_f64;
        for j in 0..=512 {
            let t = 0.25 + 0.5 * f64::from(j) / 512.0;
            sampled = sampled.max(s.point(p.point(t)).distance(c.point(t)));
        }
        let mut used = Vec::new();
        for aim in [Aim::Against(1e-10), Aim::Width(TRIM_WIDTH)] {
            let mut budget = Budget::new(1_000_000);
            let got = pcurve_edge_gap(&s, &p, &c, &o, aim, &mut budget, &Stop::new()).unwrap();
            assert!(
                sampled <= got.upper() * (1.0 + 1e-9),
                "cut {cut}, {aim:?}: {got:?} under the sampled {sampled:e}"
            );
            used.push(budget.used());
        }
        runs.push(used);
    }
    let (plain, cut) = (&runs[0], &runs[1]);
    for (p, c) in plain.iter().zip(cut) {
        assert!(
            *c <= p + p / 32,
            "{c} points with the knot against {p} without"
        );
    }
}

/// The width the cone's pcurve gap is asked to: reached in a few thousand points.
const TRIM_WIDTH: f64 = 2e-12;

/// The pin's jump tests (#27274 `a_jump_on_a_pieces_end_is_bounded_from_the_pieces_other_end`,
/// #27340 `a_stretch_between_two_jumps_in_one_piece_is_bounded_from_the_jump_it_starts_on`
/// and `a_jump_of_the_curve_crossed_twice_in_one_piece_is_bounded_by_its_size`) bound a
/// curve or trim that jumps at a knot of multiplicity above its degree. scx builds no such
/// curve, edge or pcurve: each of their knot vectors is refused at construction, so a gap
/// never meets a jump.
#[test]
fn the_pins_jumping_trims_are_refused_at_construction() {
    use scx_nurbs::{KnotVector, NurbsCurve, NurbsError};
    let y = 0.515;
    let jumping: [(&[f64], &[f64]); 4] = [
        (&[0.0, 0.0, 0.46875, 0.5, 0.5, 1.0, 1.0], &[0.5]),
        (&[0.0, 0.0, 0.5, 0.5, 1.0, 1.0], &[0.5]),
        (&[0.0, 0.0, 0.51, 0.51, 0.52, 0.52, 1.0, 1.0], &[0.51]),
        (&[0.0, 0.0, y, y, 1.0, 1.0], &[y]),
    ];
    for (knots, at) in jumping {
        let kv = KnotVector::new(1, knots.to_vec()).unwrap();
        let want = NurbsError::Multiplicity {
            knot: at[0],
            multiplicity: 2,
            max: 1,
        };
        let n = kv.point_count();
        assert_eq!(
            NurbsCurve::<2>::new(kv.clone(), vec![[0.0; 2]; n], None).err(),
            Some(want)
        );
        assert_eq!(
            NurbsCurve::<3>::new(kv, vec![[0.0; 3]; n], None).err(),
            Some(want)
        );
    }
}

/// SD242: a NURBS arc lying on a cylinder (a rational quadratic quarter circle, coaxial, away
/// from the origin) is decided within a STEP zone, the bracket holding its zero gap, in fewer
/// points than with the basis form of `C''`: the piece bounds read the curve's `C''` in its
/// centred form, as the NURBS gap fields do (research 80, `EC2d`). Radii 40, 400 and 4000 took
/// 501, 1025 and 2049 points with the basis form, 447, 942 and 1978 with the centred one.
#[test]
fn a_nurbs_arc_on_a_cylinder_is_decided_within_a_zone_in_few_points() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let f = tilted();
    for (r, basis) in [(40.0, 501), (400.0, 1025), (4000.0, 2049)] {
        let p = |x: f64, y: f64| {
            let q = at(&f, x, y, 7.0);
            [q.x, q.y, q.z]
        };
        let arc = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![p(r, 0.0), p(r, r), p(0.0, r)],
            Some(vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0]),
        )
        .unwrap();
        let c = Curve::Nurbs(Arc::new(arc));
        let mut budget = Budget::new(1_000_000);
        let aim = Aim::Decide {
            allowance: 1e-5,
            width: 5e-6,
        };
        let b = curve_surface_gap(
            &c,
            &over(0.0, 1.0),
            &cylinder(f, r),
            aim,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(b.exceeds(1e-5), Some(false), "{b:?}");
        assert!(b.lower() <= 1e-12, "{b:?}");
        assert!(
            budget.used() < basis,
            "{} points at radius {r}",
            budget.used()
        );
    }
}

/// Row PF3075: a coil's wall (a circle screwed about an axis, closed in `v`) read through its
/// net. The net and the definition share the period in `v`, so a pcurve a whole period below
/// the net's box (a section round the wire, unwrapped across its seam) is bounded as the same
/// pcurve inside it is; before, it was off the box and unbounded.
#[test]
fn a_pcurve_a_period_past_a_closed_wall_net_is_bounded_as_inside() {
    use crate::{Procedural, RadialLaw, Screw, Sweep};
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    let frame = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let wire = Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
    // a held zero law: the wall is read through its net (row PF1756)
    let screw = Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        4.0,
        over(0.0, TAU),
        Some(RadialLaw::new(Vec3::X, vec![0.0], vec![0.0]).unwrap()),
        Resolution::DEFAULT,
    )
    .unwrap();
    let sweep = Sweep::new(&wire, over(0.0, TAU), screw).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let Surface::Procedural(q) = &s else {
        unreachable!()
    };
    assert!(!q.gap_by_definition());
    assert_eq!(nurbs::NetPad::of(q).periods, [None, Some(1.0)]);
    let o = over(0.0, 1.0);
    let line =
        |v0: f64| Curve2::Line(Line2::new(Point2::new(2.0, v0), Vec2::new(0.5, 0.1)).unwrap());
    let inside = line(0.3);
    let below = line(0.3 - 1.0);
    let edge =
        Curve::Line(Line::through(s.point(inside.point(0.0)), s.point(inside.point(1.0))).unwrap());
    let gap = |p: &Curve2| {
        pcurve_edge_gap(
            &s,
            p,
            &edge,
            &o,
            Aim::Width(1e-4),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    let (a, b) = (gap(&inside), gap(&below));
    assert!(a.upper.is_finite() && a.upper > 0.0, "{a:?}");
    assert!(b.upper.is_finite(), "{b:?}");
    assert!(
        (a.upper - b.upper).abs() <= 1e-4 && (a.lower - b.lower).abs() <= 1e-4,
        "{a:?} {b:?}"
    );
}

/// Row PF4228: a pcurve on an in-volume surface's box edge, a rounding past it farther than
/// a parameter's rounding there (a chamfer's rail on a wrapped wall's rim), is bounded from
/// the definition where it leaves the net's box, not left unbounded: the bracket is finite
/// and holds the gap at every sample. Each copy of the pcurve, on the edge and past it, gives
/// a bracket that holds the samples.
#[test]
fn a_pcurve_a_rounding_past_an_in_volume_box_is_bounded_by_its_definition() {
    use crate::{Bend, InVolume, Procedural, VolumeMap};
    use scx_curve::Line2;
    let base = plane(frame_at(
        Point3::new(10.0, 0.5, 1.0),
        Vec3::new(1.0, 1.0, 1.0),
        Vec3::new(1.0, -1.0, 0.0),
    ));
    let world = frame_at(Point3::ORIGIN, Vec3::Z, Vec3::X);
    let map = VolumeMap::Bend(Bend::new(world, mm(10.0)).unwrap());
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.2).unwrap();
    let mut budget = Budget::new(50_000_000);
    let v = InVolume::new(base, map, bx, 1e-6, &mut budget, &Stop::new()).unwrap();
    let p = Arc::new(Procedural::new(v).unwrap());
    let top = p.net().domain().max().y;
    let s = Surface::Procedural(Arc::clone(&p));
    for v1 in [top, top + 4e-15, top + 1e-9] {
        let (a, z) = (p.point(Point2::new(0.0, v1)), p.point(Point2::new(1.0, v1)));
        let g = Curve::Line(Line::through(a, z).unwrap());
        let pc = Curve2::Line(Line2::through(Point2::new(0.0, v1), Point2::new(1.0, v1)).unwrap());
        let mut budget = Budget::new(1_000_000);
        let b = pcurve_edge_gap(
            &s,
            &pc,
            &g,
            &over(0.0, 1.0),
            Aim::Width(1e-5),
            &mut budget,
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{v1}: {e:?}"));
        assert!(b.upper.is_finite(), "{v1}: {b:?}");
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            let d = p.point(Point2::new(t, v1)).distance(g.point(t));
            assert!(d <= b.upper, "{v1} at {t}: {d} past {b:?}");
        }
    }
}

/// Row PF5625: a pcurve on a twisted path sweep's end, a rounding past the net's box farther
/// than a parameter's rounding there (a round's rail on a screw blade's flank, whose end
/// enclosure reached 3.7e-14 past `u = 10`), is bounded from the definition where it leaves
/// the box: the first and last legs of the motion run on past the path's ends. A straight
/// generator 10 long in two pieces (a knot inside, so the sweep is read through its net, as
/// the blade's two-piece ellipse is) swept 10 up a line turning 270 degrees; its section at
/// the path's end and a little past it, each a straight segment (the generator carried
/// rigidly): the bracket is decided within an allowance of ten times the net's bound and
/// holds the distance at every sample. Before, the copies past the box were undecided with no upper end.
#[test]
fn a_pcurve_a_rounding_past_a_path_sweeps_box_is_bounded_by_its_definition() {
    use crate::frames::{Path, Piece};
    use crate::{PathMotion, Procedural, Sweep};
    use scx_curve::Line2;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let res = Resolution::new(mm(2e-2)).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 10.0),
        }],
        res,
    )
    .unwrap();
    let m = PathMotion::new(path, 270.0_f64.to_radians(), 1.0, res).unwrap();
    let g = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![[2.0, -5.0, 0.0], [2.0, 0.0, 0.0], [2.0, 5.0, 0.0]],
        None,
    )
    .unwrap();
    let g = Curve::Nurbs(Arc::new(g));
    let p = Arc::new(Procedural::new(Sweep::new(&g, over(0.0, 2.0), m).unwrap()).unwrap());
    assert!(!p.gap_by_definition() && p.exact_net().is_none());
    let end = p.net().domain().max().x;
    assert_eq!(end, 10.0);
    let s = Surface::Procedural(Arc::clone(&p));
    // Read through the net, the section is within the net's bound of its edge inside the box.
    let allowance = 10.0 * p.bound();
    for u1 in [end, end + 4e-14, end + 1e-9] {
        let (a, z) = (p.point(Point2::new(u1, 0.0)), p.point(Point2::new(u1, 2.0)));
        let c = Curve::Line(Line::through(a, z).unwrap());
        let pc = Curve2::Line(Line2::through(Point2::new(u1, 0.0), Point2::new(u1, 2.0)).unwrap());
        let mut budget = Budget::new(1_000_000);
        let b = pcurve_edge_gap(
            &s,
            &pc,
            &c,
            &over(0.0, 1.0),
            Aim::Decide {
                allowance,
                width: NEAR * allowance * 0.25,
            },
            &mut budget,
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{u1}: {e:?}"));
        assert_eq!(b.exceeds(allowance), Some(false), "{u1}: {b:?}");
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            let d = p.point(Point2::new(u1, 2.0 * t)).distance(c.point(t));
            assert!(d <= b.upper, "{u1} at {t}: {d} past {b:?}");
        }
    }
}

/// A circle of radius 0.75 carried along a line and then half a turn of a helix (rise 0.4,
/// radius 3): the path has a joint inside, so the sweep is read through its net, and the
/// circle's `v` is read on its quarter arcs (`TURN`, breaks at quarters of `1`).
fn ring_along_a_coil() -> Arc<Procedural> {
    use crate::frames::{Path, Piece, Stop as At, frames};
    use crate::{PathMotion, Procedural, Sweep};
    use scx_num::vector3d::UnitVec3;
    let res = Resolution::new(mm(2e-2)).unwrap();
    let (a, b) = (3.0, 0.4);
    let start = Point3::new(a, 0.0, 0.0);
    let t = Vec3::new(0.0, a, b) / fmath::hypot(a, b);
    let pieces = [
        Piece::Line {
            from: start - t * 5.0,
            to: start,
        },
        Piece::Helix {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start,
            angle: PI,
            rise: b,
        },
    ];
    let path = Path::new(&pieces, res).unwrap();
    let s0 = frames(&path, &[At::At(0.0)]).unwrap()[0];
    let f = Frame::new(s0.at, s0.tangent.as_vec(), Vec3::X).unwrap();
    let ring = Curve::Circle(Circle::new(f, mm(0.75), Sense::Forward).unwrap());
    let m = PathMotion::new(path, 0.0, 1.0, res).unwrap();
    Arc::new(Procedural::new(Sweep::new(&ring, over(0.0, TAU), m).unwrap()).unwrap())
}

/// Row PF5625 (t2 1218zzA9): a pcurve past a path sweep's net box on a conic profile, its
/// `v` crossing a quarter break of the circle (`0.18..0.30` across `0.25`) at `u` a little
/// past the path's end, is bounded from the definition read on each quarter it crosses: the
/// enclosure is cut at the break and each part read on its own arc's formula (one formula
/// carried across the break is not the circle there, `PF1147`). The edge is the section
/// itself, a polyline through 65 of its points, so the gap is the polyline's sagitta and
/// spacing (under `1e-4` here); the bracket is decided within `1e-3` and holds the distance
/// at every sample.
#[test]
fn a_pcurve_past_a_path_sweeps_box_across_a_quarter_break_is_read_on_each_arc() {
    use scx_curve::Line2;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let p = ring_along_a_coil();
    assert!(!p.gap_by_definition() && p.one_piece_sweep_arcs().is_none());
    let arcs = p.near_arcs()[1].expect("a circle's v is read on its quarters");
    let (v0, v1) = (0.18, 0.30);
    assert_eq!(arcs.breaks(v0, v1), Some(vec![0.25]));
    let end = p.net().domain().max().x;
    let s = Surface::Procedural(Arc::clone(&p));
    let allowance = 1e-3;
    let n = 64_u32;
    for u1 in [end + 4e-14, end + 1e-9] {
        let points: Vec<[f64; 3]> = (0..=n)
            .map(|i| {
                let q = p.point(Point2::new(
                    u1,
                    v0 + (v1 - v0) * f64::from(i) / f64::from(n),
                ));
                [q.x, q.y, q.z]
            })
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(|i| f64::from(i) / f64::from(n)));
        knots.push(1.0);
        let c = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap(),
        ));
        let pc = Curve2::Line(Line2::through(Point2::new(u1, v0), Point2::new(u1, v1)).unwrap());
        let mut budget = Budget::new(1_000_000);
        let b = pcurve_edge_gap(
            &s,
            &pc,
            &c,
            &over(0.0, 1.0),
            Aim::Decide {
                allowance,
                width: NEAR * allowance * 0.25,
            },
            &mut budget,
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{u1}: {e:?}"));
        assert_eq!(b.exceeds(allowance), Some(false), "{u1}: {b:?}");
        for i in 0..=256 {
            let t = f64::from(i) / 256.0;
            let d = p
                .point(Point2::new(u1, v0 + (v1 - v0) * t))
                .distance(c.point(t));
            assert!(d <= b.upper, "{u1} at {t}: {d} past {b:?}");
        }
    }
}

/// Row PF5625 (t2 1218zzA9): the definition's enclosure past the box over a uv box whose `v`
/// straddles a quarter break by a few roundings (a point's enclosure on the break), and over
/// one across it, holds the surface on both sides of the break: each part is read on its own
/// quarter's formula. Past more breaks than a box is cut at, there is no enclosure.
#[test]
fn a_sweeps_definition_past_its_box_holds_both_quarters_of_a_break() {
    use scx_num::interval::Ivl;
    use scx_num::vector2d::Point2;
    let p = ring_along_a_coil();
    let u1 = p.net().domain().max().x + 1e-9;
    let u = Ivl::from(u1);
    let b = 0.25;
    let ulps = 4.0 * f64::EPSILON * b;
    for (lo, hi) in [(b - ulps, b + ulps), (0.18, 0.30)] {
        let e = nurbs::definition_over(&p, Point2::new(u, Ivl::new(lo, hi)))
            .unwrap_or_else(|| panic!("[{lo}, {hi}]: no enclosure"));
        for i in 0..=64 {
            let v = lo + (hi - lo) * f64::from(i) / 64.0;
            let q = p.point(Point2::new(u1, v));
            for (k, x) in [q.x, q.y, q.z].into_iter().enumerate() {
                assert!(
                    e[k].lo <= x && x <= e[k].hi,
                    "[{lo}, {hi}] at {v}: {k} {x} not in {:?}",
                    e[k]
                );
            }
        }
        // Tight: each coordinate's spread is the section's over the box, plus rounding.
        let chord = p
            .point(Point2::new(u1, lo))
            .distance(p.point(Point2::new(u1, hi)));
        for c in e {
            assert!(
                c.hi - c.lo <= 2.0 * chord + 1e-12,
                "[{lo}, {hi}]: {c:?} vs {chord}"
            );
        }
    }
    // A box over a whole turn and more meets more breaks than it is cut at.
    assert!(nurbs::definition_over(&p, Point2::new(u, Ivl::new(0.1, 1.6))).is_none());
}

/// Row PF5215: a traced curve of many simple knots beside the edge it follows, its gap a
/// small share of the allowance, is decided from pieces across its C1 knots (the second
/// hodograph's hull), not from four nearest points in every span first: a cubic on 20000
/// spans whose control points lie on a circle of radius 35, about 6e-7 inside it, against
/// that circle, asked as the check asks a piece beside its edge.
#[test]
fn a_traced_curve_of_many_knots_is_decided_beside_its_edge_in_few_points() {
    let f = tilted();
    let spans = 20_000_u32;
    let r = 35.0;
    let traced = Curve::Nurbs(Arc::new(many_knots(spans, false, |s| {
        let p = at(&f, r * fmath::cos(TAU * s), r * fmath::sin(TAU * s), 0.0);
        [p.x, p.y, p.z]
    })));
    let edge = circle(&f, (0.0, 0.0, 0.0), r);
    let allowance = 1e-5;
    let mut budget = Budget::unlimited();
    let got = curve_curve_gap(
        &traced,
        &over(0.0, 1.0),
        &edge,
        &over(0.0, TAU),
        Aim::Decide {
            allowance,
            width: NEAR * allowance * 0.25,
        },
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    // The distance from the circle at samples, in the circle's own frame: a lower bound.
    let o = f.origin();
    let seen = (0..=4000)
        .map(|i| {
            let d = traced.point(f64::from(i) / 4000.0) - o;
            let (x, y, z) = (d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z()));
            fmath::hypot((x * x + y * y).sqrt() - r, z)
        })
        .fold(0.0, f64::max);
    assert!(seen > 1e-7, "{seen}");
    assert!(seen <= got.upper, "{got:?} against {seen}");
    assert_eq!(got.exceeds(allowance), Some(false), "{got:?}");
    // 12840284 units before (four nearest points in every span first, then pieces cut to
    // tame the jets' second derivative), 20916 now.
    assert!(budget.used() < 100_000, "{} units", budget.used());
}

/// Row PF5215: a traced curve beside an edge that is itself a traced curve of many knots
/// (the check's branch beside the boolean's edge), every point of it well within the
/// allowance. The outer search reads no point's lower end that low, so each point's nearest
/// on the edge ends at its first foot (the neighbours' guess, polished) rather than being
/// narrowed to a thousandth of the allowance: the cubic on 20000 spans of
/// `a_traced_curve_of_many_knots_is_decided_beside_its_edge_in_few_points` against a cubic
/// on 30000 spans whose control points lie on the same circle: both lie inside the circle
/// by under 1e-6 (the earlier test's sampled 6e-7 for the coarser), far within the
/// allowance.
#[test]
fn a_traced_curve_beside_a_traced_edge_is_decided_from_its_feet() {
    let f = tilted();
    let r = 35.0;
    let on_circle = |spans: u32| {
        Curve::Nurbs(Arc::new(many_knots(spans, false, |s| {
            let p = at(&f, r * fmath::cos(TAU * s), r * fmath::sin(TAU * s), 0.0);
            [p.x, p.y, p.z]
        })))
    };
    let (traced, edge) = (on_circle(20_000), on_circle(30_000));
    let allowance = 1e-5;
    let mut budget = Budget::unlimited();
    let got = curve_curve_gap(
        &traced,
        &over(0.0, 1.0),
        &edge,
        &over(0.0, 1.0),
        Aim::Decide {
            allowance,
            width: NEAR * allowance * 0.25,
        },
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(got.exceeds(allowance), Some(false), "{got:?}");
    // 72821 units before (each point's nearest narrowed to 6.25e-10), 629 now.
    assert!(budget.used() < 5_000, "{} units", budget.used());
}

/// `d(t) = 0.1 t` on `[0, 1]`, exact at every point but one, `open`, where the point's
/// bracket has the lower end `open_lower` and no upper end (a pcurve enclosed past a net's
/// box, row PF5558); each piece is bounded by its larger end plus its length.
struct OpenAt {
    open: f64,
    open_lower: f64,
}

impl Field for OpenAt {
    type Mark = ();
    fn at(&self, t: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, ()), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        let d = 0.1 * t;
        let b = if t == self.open {
            Bracket {
                lower: self.open_lower,
                upper: f64::INFINITY,
            }
        } else {
            Bracket { lower: d, upper: d }
        };
        Ok((b, ()))
    }
    fn over(&self, a: (f64, ()), b: (f64, ()), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(0.1 * b.0 + (b.0 - a.0))
    }
}

/// A point with no upper end holds the bracket open for good: where no piece is bounded
/// past the allowance (so no lower end could pass it), or the aim is a width, the search
/// ends at once rather than on the budget (row PF5558: 9.7M units, ~235 s, on one use of
/// a screw blade's round), undecided with the bracket it has.
#[test]
fn a_point_with_no_upper_end_ends_a_search_that_could_not_meet_its_aim() {
    let stop = Stop::new();
    let field = OpenAt {
        open: 1.0,
        open_lower: 0.1,
    };
    let cuts = [0.0, 0.25, 0.5, 0.75, 1.0];
    for aim in [
        Aim::Decide {
            allowance: 1.0,
            width: 1e-3,
        },
        Aim::Against(1.0),
        Aim::Bound {
            allowance: 1.0,
            width: 1e-9,
        },
        Aim::Width(1e-6),
    ] {
        let mut budget = Budget::new(10_000_000);
        let got = search(&field, &cuts, aim, &mut budget, &stop);
        let Err(GapError::Undecided { reached, why }) = got else {
            panic!("{aim:?}: {got:?}");
        };
        assert_eq!(why, Short::Precision, "{aim:?}");
        assert_eq!(reached.upper, f64::INFINITY, "{aim:?}");
        assert!((reached.lower - 0.1).abs() < 1e-15, "{aim:?}: {reached:?}");
        // the five cuts alone: no piece is cut
        assert_eq!(budget.used(), 5, "{aim:?}");
    }
}

/// The same open point, where a lower end can still pass the allowance: the search goes on
/// and decides the gap past it (a proved finding), as before row PF5558.
#[test]
fn a_point_with_no_upper_end_still_lets_a_lower_end_pass_the_allowance() {
    let stop = Stop::new();
    // every point below 0.05 at the cuts, the open one at 1 with no lower end to speak of
    let field = OpenAt {
        open: 1.0,
        open_lower: 0.0,
    };
    let mut budget = Budget::new(10_000_000);
    let (b, _) = search(
        &field,
        &[0.0, 0.5, 1.0],
        Aim::Against(0.05),
        &mut budget,
        &stop,
    )
    .expect("a lower end past 0.05 is found between 0.5 and 1");
    assert_eq!(b.exceeds(0.05), Some(true), "{b:?}");
    assert!(budget.used() < 10, "{}", budget.used());
}

/// Two runs: on `[0, 1]`, `d(t) = peak (1 - |2t - 1|)`, a triangle with `peak` at the
/// middle, each piece bounded by the largest value on it (exact); on `[2, next_up(2)]`, a
/// piece too narrow to cut, `d = 0` at both ends and bounded by `narrow` (t2 1218zz97, row
/// PF5628).
struct TriangleAndNarrow {
    peak: f64,
    narrow: f64,
}

impl Field for TriangleAndNarrow {
    type Mark = ();
    fn at(&self, t: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, ()), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        let d = if t <= 1.0 {
            self.peak * (1.0 - (2.0 * t - 1.0).abs())
        } else {
            0.0
        };
        Ok((Bracket { lower: d, upper: d }, ()))
    }
    fn over(&self, a: (f64, ()), b: (f64, ()), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        let (a, b) = (a.0, b.0);
        if a >= 2.0 {
            return Ok(self.narrow);
        }
        let d = |t: f64| self.peak * (1.0 - (2.0 * t - 1.0).abs());
        Ok(if a <= 0.5 && b >= 0.5 {
            self.peak
        } else {
            d(a).max(d(b))
        })
    }
}

/// A piece too narrow to cut holds the bracket's upper end at its bound, but a piece under
/// that bound can still hold a lower end past the allowance: the search cuts it rather than
/// ending undecided (row PF5628, t2 1218zz97: before, the narrow piece's infinite bound
/// ended the search at `[0, +inf]` before reading the triangle's middle, though the first
/// run alone decides the gap past 0.5).
#[test]
fn a_piece_too_narrow_to_cut_leaves_the_pieces_under_it_to_meet_the_aim() {
    let stop = Stop::new();
    let narrow = [2.0, 2.0f64.next_up()];
    // an infinite narrow bound: only a lower end past the allowance decides, at t = 0.5
    let field = TriangleAndNarrow {
        peak: 1.0,
        narrow: f64::INFINITY,
    };
    for aim in [
        Aim::Against(0.5),
        Aim::Decide {
            allowance: 0.5,
            width: 1e-3,
        },
        Aim::Bound {
            allowance: 0.5,
            width: 1e-9,
        },
    ] {
        let mut budget = Budget::new(10_000_000);
        let (b, t) = search_from(
            &field,
            &[&[0.0, 1.0][..], &narrow[..]],
            None,
            aim,
            &mut budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{aim:?}: {e:?}"));
        assert_eq!(b.exceeds(0.5), Some(true), "{aim:?}: {b:?}");
        assert_eq!((b.lower, t), (1.0, 0.5), "{aim:?}");
        // the four ends and the middle
        assert_eq!(budget.used(), 5, "{aim:?}");
    }
    // a finite narrow bound of 1 over a triangle peaking at 0.75: Against(0.5) is decided
    // past it at the middle, as above
    let field = TriangleAndNarrow {
        peak: 0.75,
        narrow: 1.0,
    };
    let mut budget = Budget::new(10_000_000);
    let (b, t) = search_from(
        &field,
        &[&[0.0, 1.0][..], &narrow[..]],
        None,
        Aim::Against(0.5),
        &mut budget,
        &stop,
    )
    .expect("the triangle's middle passes 0.5");
    assert_eq!((b.lower, b.upper, t), (0.75, 1.0, 0.5));
    // a width is not met by a lower end past an allowance: under the held upper end the
    // search ends at once, as before (the points' own brackets may never close it)
    for aim in [Aim::Width(0.5), Aim::Against(0.75)] {
        let mut budget = Budget::new(10_000_000);
        let got = search_from(
            &field,
            &[&[0.0, 1.0][..], &narrow[..]],
            None,
            aim,
            &mut budget,
            &stop,
        );
        let Err(GapError::Undecided { reached, why }) = got else {
            panic!("{aim:?}: {got:?}");
        };
        assert_eq!(why, Short::Precision, "{aim:?}");
        assert_eq!((reached.lower, reached.upper), (0.0, 1.0), "{aim:?}");
        assert_eq!(budget.used(), 4, "{aim:?}: the four ends alone");
    }
}

/// `d = 0` on `[0, 1]`, every piece there bounded by `0.75` however it is cut (a bound
/// at rounding that never falls), beside `[2, next_up(2)]` bounded by 1 (row PF5628).
struct Stalled;

impl Field for Stalled {
    type Mark = ();
    fn at(&self, _: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, ()), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        Ok((
            Bracket {
                lower: 0.0,
                upper: 0.0,
            },
            (),
        ))
    }
    fn over(&self, a: (f64, ()), _: (f64, ()), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(if a.0 >= 2.0 { 1.0 } else { 0.75 })
    }
}

/// Held under a narrow piece's bound, a search whose pieces keep their bound over the
/// allowance however they are cut ends undecided once its work has doubled without closing
/// on the allowance ([`Held`]), not on the budget (row PF5628: a join's column on a curved
/// wall ran ten million units so).
#[test]
fn a_held_search_that_stops_getting_on_ends_undecided() {
    let stop = Stop::new();
    let mut budget = Budget::new(10_000_000);
    let got = search_from(
        &Stalled,
        &[&[0.0, 1.0][..], &[2.0, 2.0f64.next_up()][..]],
        None,
        Aim::Against(0.5),
        &mut budget,
        &stop,
    );
    let Err(GapError::Undecided { reached, why }) = got else {
        panic!("{got:?}");
    };
    assert_eq!(why, Short::Precision);
    assert_eq!((reached.lower, reached.upper), (0.0, 1.0));
    // the four ends, then cuts until the work has doubled: 4 more
    assert_eq!(budget.used(), 8, "{} units", budget.used());
}

/// `d(t) = max(0, 0.25 - |t - 0.3|)` on `[0, 1]`, exact but at 0, whose bracket has no
/// upper end; a piece a quarter wide or more is bounded by `.0` (infinity, or t2 1218zzDD's
/// finite 1.0), a narrower one by its larger end plus its length (`d` is 1-Lipschitz) (row
/// PF5628).
struct OpenTillCut(f64);

fn open_till_cut_d(t: f64) -> f64 {
    (0.25 - (t - 0.3).abs()).max(0.0)
}

impl Field for OpenTillCut {
    type Mark = ();
    fn at(&self, t: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, ()), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        let d = open_till_cut_d(t);
        let upper = if t == 0.0 { f64::INFINITY } else { d };
        Ok((Bracket { lower: d, upper }, ()))
    }
    fn over(&self, a: (f64, ()), b: (f64, ()), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        let w = b.0 - a.0;
        Ok(if w >= 0.25 {
            self.0
        } else {
            open_till_cut_d(a.0).max(open_till_cut_d(b.0)) + w
        })
    }
}

/// Held open by a point, a search whose pieces are bounded by infinity until cut is not
/// ended by [`Held`] while the largest bound is infinite: it cuts on and finds the lower end
/// past 0.22 near 0.3 (row PF5558's rule; a first [`Held`] ended it after four units).
#[test]
fn a_held_search_cuts_pieces_bounded_by_infinity_until_their_bound_is_finite() {
    let stop = Stop::new();
    let mut budget = Budget::new(10_000_000);
    let (b, t) = search(
        &OpenTillCut(f64::INFINITY),
        &[0.0, 1.0],
        Aim::Against(0.22),
        &mut budget,
        &stop,
    )
    .expect("a lower end past 0.22 lies near 0.3");
    assert_eq!(b.exceeds(0.22), Some(true), "{b:?}");
    assert_eq!(t, 0.3125);
    assert_eq!(budget.used(), 11);
}

/// As above with the wide pieces bounded by 1.0, a valid finite plateau over the field's
/// peak of 0.25: the search is as before, the held guard ([`Held`]) only on work past where
/// the search used to end, and it finds the same lower end past 0.22 in the same 11 units
/// (t2 1218zzDD: a halving rule on all the work ended it undecided, [0.2, inf], at 4).
#[test]
fn a_held_search_cuts_pieces_bounded_by_a_finite_plateau_as_before() {
    let stop = Stop::new();
    let mut budget = Budget::new(10_000_000);
    let (b, t) = search(
        &OpenTillCut(1.0),
        &[0.0, 1.0],
        Aim::Against(0.22),
        &mut budget,
        &stop,
    )
    .expect("a lower end past 0.22 lies near 0.3");
    assert_eq!(b.exceeds(0.22), Some(true), "{b:?}");
    assert_eq!(t, 0.3125);
    assert!((b.lower - 0.2375).abs() < 1e-15, "{b:?}");
    assert_eq!(budget.used(), 11);
}

/// `d = 0` on `[1, 2]`, whose points' brackets have no upper end and whose pieces, however
/// narrow, are bounded by infinity: cutting never bounds them (row PF5628, the bar end
/// turned's pcurve check).
struct NeverBounded;

impl Field for NeverBounded {
    type Mark = ();
    fn at(&self, _: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, ()), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        Ok((
            Bracket {
                lower: 0.0,
                upper: f64::INFINITY,
            },
            (),
        ))
    }
    fn over(&self, _: (f64, ()), _: (f64, ()), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(f64::INFINITY)
    }
}

/// Once a piece too narrow to cut is still bounded by infinity, the search used to end; it
/// now cuts on toward a witness, but an excess still infinite at the next doubling of its
/// work has not halved, and it ends undecided there ([`Held`]: a bound on the extra work,
/// not a proof that no piece could be cut to a witness), where gap-over-1's rule cut on to
/// the budget.
#[test]
fn a_held_search_whose_pieces_stay_unbounded_when_too_narrow_to_cut_ends_undecided() {
    let stop = Stop::new();
    let mut budget = Budget::new(10_000_000);
    let Err(GapError::Undecided { reached, why }) = search(
        &NeverBounded,
        &[1.0, 2.0],
        Aim::Against(0.5),
        &mut budget,
        &stop,
    ) else {
        panic!("no piece is ever bounded");
    };
    assert_eq!(why, Short::Precision);
    assert_eq!((reached.lower, reached.upper), (0.0, f64::INFINITY));
    // the two ends and 52 halvings of [1, 2] to a piece too narrow to cut (54 units, where
    // the search used to end), then cuts until the work has doubled
    assert_eq!(budget.used(), 108, "{} units", budget.used());
}

/// Row `PF7584`: a part takes the span that runs up from its low end. A middle span one ulp wide
/// has no middle: `a + (b - a) / 2` rounds to `b`, whose span above is the one after. Past the
/// domain the end spans are continued.
#[test]
fn a_part_an_ulp_wide_takes_its_own_span() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let a = 0.5_f64.next_up();
    let b = a.next_up();
    assert_eq!(a + (b - a) / 2.0, b);
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, a, a, b, b, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = (0..14).map(|k| [f64::from(k / 2), f64::from(k % 2), 0.0]);
    let net = Net::new(7, 2, points.collect()).unwrap();
    let n = NurbsSurface::new(u, v, net, None).unwrap();
    let spans = |lo: f64, hi: f64| {
        let (parts, _) = nurbs::homed(&n, ParamAxis::U, Ivl::new(lo, hi)).unwrap();
        let of = |(_, t, s): nurbs::Part| (t.lo, t.hi, s);
        parts.into_iter().map(of).collect::<Vec<_>>()
    };
    assert_eq!(spans(a, b), [(a, b, 4)]);
    assert_eq!(spans(0.0, 1.0), [(0.0, a, 2), (a, b, 4), (b, 1.0, 6)]);
    assert_eq!(spans(-0.5, a), [(-0.5, a, 2)]);
    assert_eq!(spans(b, 1.5), [(b, 1.5, 6)]);
    assert_eq!(spans(-0.5, -0.25), [(-0.5, -0.25, 2)]);
    assert_eq!(spans(1.25, 1.5), [(1.25, 1.5, 6)]);
}

/// Row PF7877 (review 1243G): a net repeating every 1 from `2^30`, and a pcurve along its cut a
/// little below zero. Its copy in the net ends just below the net's end, though every rounded
/// product puts it at the start: the first and the last stretch both hold it. A pcurve clear of
/// the cut is read where it runs alone, one a turn wide everywhere, and a direction that does not
/// repeat is cut to the net.
#[test]
fn a_pcurve_on_a_nets_cut_is_read_on_both_sides_of_it() {
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    let a = f64::from(1_u32 << 30);
    let b = a + 1.0;
    let pad = nurbs::NetPad {
        bound: 0.0,
        box_: Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap(),
        periods: [Some(1.0), None],
    };
    let up = |u: f64| Curve2::Line(Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).unwrap());
    // which of the net's four stretches the boxes meet
    let met =
        |pc: &Curve2, over: (f64, f64)| {
            let boxes = pad.read_by(pc, over);
            assert!(boxes.iter().all(|q| {
                a <= q.x_min() && q.x_max() <= b && 0.0 <= q.y_min() && q.y_max() <= 1.0
            }));
            [0.0, 0.25, 0.5, 0.75].map(|k| {
                boxes
                    .iter()
                    .any(|q| a + k <= q.x_max() && q.x_min() <= a + k + 0.25)
            })
        };
    let (first, last, second) = (
        [true, false, false, true],
        [false, false, false, true],
        [false, true, false, false],
    );
    let below = -1.0 / f64::from(1_u32 << 24);
    for over in [(0.0, 1.0), (0.4, 0.4)] {
        for turns in [0.0, -1.0, -5.0, 1.0] {
            assert_eq!(met(&up(turns), over), first, "{turns}");
        }
        assert_eq!(met(&up(below), over), first);
        assert_eq!(met(&up(b), over), first);
        assert_eq!(met(&up(-0.125), over), last);
        assert_eq!(met(&up(a + 7.375), over), second);
        // no double tells one turn from the next out there
        assert_eq!(met(&up(1e300), over), [true; 4]);
    }
    let round = Curve2::Line(Line2::new(Point2::new(0.0, -3.0), Vec2::new(1.0, 1.0)).unwrap());
    assert_eq!(met(&round, (0.0, 4.0)), [true; 4]);
    assert_eq!(met(&round, (0.3, 0.3)), second);
}

/// A half circle of two rational quarters trimmed a rounding or a few past the knot between them,
/// at either end, asked for its distance from points 1 mm off it: decided, where the span the
/// trim leaves beside the knot has no float to cut it at (row PF8409: a rod whose foot stands
/// 2.7e-14 mm past a thread's end was refused).
#[test]
fn a_curve_trimmed_a_rounding_from_a_knot_has_a_decided_distance() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let c = 0.4 * PI;
    let w = 0.5_f64.sqrt();
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, c, c, 2.0 * c, 2.0 * c, 2.0 * c]).unwrap();
    let points = vec![
        [3.0, 0.0, 0.0],
        [3.0, 3.0, 0.0],
        [0.0, 3.0, 0.0],
        [-3.0, 3.0, 0.0],
        [-3.0, 0.0, 0.0],
    ];
    let arc = NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0, w, 1.0])).unwrap();
    let mut wrong = Vec::new();
    for steps in 1..=4 {
        let (mut up, mut down) = (c, c);
        for _ in 0..steps {
            (up, down) = (up.next_up(), down.next_down());
        }
        for (lo, hi) in [(0.0, up), (down, 2.0 * c)] {
            let o = over(lo, hi);
            let curve = Curve::Nurbs(Arc::new(arc.trimmed(o).unwrap()));
            let x = if lo == 0.0 { 1.0 } else { -1.0 };
            for r in [2.0, 4.0] {
                let p = Point3::new(x * r * 0.6, r * 0.8, 0.0);
                let aim = Aim::Decide {
                    allowance: 1e-5,
                    width: 1e-8,
                };
                let mut budget = Budget::new(1 << 20);
                let b = point_curve_gap(p, &curve, &o, aim, &mut budget, &Stop::new());
                if b.as_ref().ok().and_then(|b| b.exceeds(1e-5)) != Some(true) {
                    wrong.push((steps, lo, r, b));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of 16: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// The bound of a span no float lies inside holds the curve as stored, whatever its weights: at the
/// smallest weight there is both stored `x` are zero, the curve passes through the point, and
/// the divided control points alone say 0.25. At a plain weight they are 0.25 off (row PF8409).
#[test]
fn a_spans_hull_holds_a_curve_whose_numerators_underflow() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let (a, b) = (1.0, 1.0_f64.next_up());
    let below = |w: f64| {
        let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = vec![[0.25, 0.0, 0.0], [0.25, 1.0, 0.0]];
        let curve = NurbsCurve::new(knots, points, Some(vec![w; 2])).unwrap();
        let curve = Curve::Nurbs(Arc::new(curve));
        let field = Nearest {
            fine_point: false,
            p: [0.0, 0.5, 0.0].map(Ivl::from),
            curve: &curve,
        };
        field.span_below(a, b)
    };
    assert_eq!(below(f64::from_bits(1)), 0.0);
    let plain = below(0.7);
    assert!(plain > 0.249_999 && plain <= 0.25, "{plain}");
}

#[test]
fn matching_cubics_on_a_cylinder_enclose_the_gap_across_a_chart_break() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let tol = 1e-5;
    for frame in [
        tilted(),
        frame_at(Point3::new(630000., -220500., 693000.), Vec3::Z, Vec3::X),
    ] {
        let s = cylinder(frame, 4.);
        for mid in [-TAU * 4., 0., 0.5, FRAC_PI_2 * 4.] {
            let k = KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.]).unwrap();
            let uv: Vec<_> = [-2., -1., 0., 1., 2.]
                .map(|u| [mid + u * 0.0005, u * 0.3])
                .into();
            let mut xyz: Vec<_> = uv
                .iter()
                .map(|&[u, v]| s.point(Point2::new(u, v)).to_array())
                .collect();
            let pc = Curve2::Nurbs(Arc::new(NurbsCurve::new(k.clone(), uv, None).unwrap()));
            let edge =
                |points| Curve::Nurbs(Arc::new(NurbsCurve::new(k.clone(), points, None).unwrap()));
            let c = edge(xyz.clone());
            for (lo, hi, work) in [(0., 1., 2), (0.1, 0.4, 1), (0.35, 0.75, 2)] {
                let mut budget = Budget::new(work);
                let b = pcurve_edge_gap(
                    &s,
                    &pc,
                    &c,
                    &over(lo, hi),
                    Aim::near(tol),
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(budget.used(), work);
                assert_eq!(b.exceeds(tol), Some(false));
                for i in 0..=128 {
                    let t = lo + (hi - lo) * f64::from(i) / 128.;
                    assert!((s.point(pc.point(t)) - c.point(t)).length() <= b.upper());
                }
            }
            // Matching ends do not imply a matching interior.
            xyz[2][0] += 0.001;
            let bad = edge(xyz);
            assert!(cubic::gap(&s, &pc, &bad, (0., 1.), tol, &Stop::new()).is_none());
            let b = pcurve_edge_gap(
                &s,
                &pc,
                &bad,
                &over(0., 1.),
                Aim::near(tol),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(b.exceeds(tol), Some(true));
            let stop = Stop::new();
            stop.set();
            assert!(cubic::gap(&s, &pc, &c, (0., 1.), tol, &stop).is_none());
        }
    }
}

#[test]
fn a_long_cubic_starting_at_a_cylinder_break_keeps_its_span_budget() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let s = cylinder(tilted(), 10.);
    let uv = [0., 0.12, 0.24, 0.36].map(|u| [u, u]);
    // Interpolate at thirds. The first point lies at a chart break,
    // so evaluating both continuations over the full span is loose.
    let [a, b, c, d] = uv.map(|[u, v]| s.point(Point2::new(u, v)));
    let p = a + ((b - a) * 18. - (c - a) * 9. + (d - a) * 2.) / 6.;
    let q = d + ((c - d) * 18. - (b - d) * 9. + (a - d) * 2.) / 6.;
    let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    let pc = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(k.clone(), uv.into(), None).unwrap(),
    ));
    let xyz = [a, p, q, d].map(Point3::to_array);
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(k, xyz.into(), None).unwrap()));
    let tol = 1e-5;
    let b = pcurve_edge_gap(
        &s,
        &pc,
        &curve,
        &over(0., 1.),
        Aim::near(tol),
        &mut Budget::new(1),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(b.exceeds(tol), Some(false));
    // A set stop ends the call: the pass gives nothing, and the search says it was stopped.
    let stop = Stop::new();
    stop.set();
    let stopped = pcurve_edge_gap(
        &s,
        &pc,
        &curve,
        &over(0., 1.),
        Aim::near(tol),
        &mut Budget::unlimited(),
        &stop,
    );
    assert!(
        matches!(
            stopped,
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            })
        ),
        "{stopped:?}"
    );
}

/// Row PF8448: a circle about the axis of a ring, a ball or a cone is read in closed form as one
/// about a cylinder's is. A rim the resolution off each is told from the coincidence of two copies at
/// its size, `gamma(32)` of it past the zone, which the search's enclosure on the ring, `1.6e-13`
/// wide, did not tell.
#[test]
fn a_rim_the_resolution_off_a_surface_about_its_axis_is_told_from_the_coincidence() {
    let f = Frame::WORLD;
    let g = 1e-5;
    let slope = 0.8;
    let lean = fmath::hypot(1.0, slope);
    let cone = Cone::new(f, mm(10.0 - g * lean), fmath::atan(slope), Sense::Forward).unwrap();
    for (what, z, r, s) in [
        ("ring", 0.0, 10.0, torus(f, 8.0, 2.0 - g)),
        ("ring, inside", 0.0, 6.0, torus(f, 8.0, 2.0 - g)),
        ("ball", 0.0, 10.0, sphere(f, 10.0 - g)),
        ("ball, up", 6.0, 8.0, sphere(f, 10.0 - g)),
        ("cone", 0.0, 10.0, Surface::Cone(cone)),
    ] {
        let rim = circle(&f, (0.0, 0.0, z), r);
        let allowance = g + scx_num::tol::rounding_of_copies(20.0).mm();
        let aim = Aim::Against(allowance);
        let b = curve_surface_gap(
            &rim,
            &over(0.0, TAU),
            &s,
            aim,
            &mut Budget::new(1000),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!(
            b.upper() <= allowance && b.lower() > g - 1e-13,
            "{what}: {b:?}"
        );
    }
}

/// The same off the axis by up to an eighth of the radius, in a tilted frame: the gap is the larger
/// of those at the circle's nearest and farthest from the axis, and off a ring's side that at the
/// ring's own radius where the circle passes it. Over an arc its ends count.
#[test]
fn a_circle_about_an_axis_off_centre_is_read_in_closed_form() {
    let f = tilted();
    let (r, e, slope) = (8.0, 0.5, 0.25);
    let ball = |rho: f64| fmath::hypot(rho, 1.9) - 8.2;
    let ring = |rho: f64| fmath::hypot(rho - 8.0, 1.9) - 2.0;
    let wall = |rho: f64| (rho - 8.1 - slope * 1.9) / fmath::hypot(1.0, slope);
    let cone = Cone::new(f, mm(8.1), fmath::atan(slope), Sense::Forward).unwrap();
    let c = circle(&f, (e, 0.0, 1.9), r);
    let (near, far) = (r - e, r + e);
    let most = |at: &dyn Fn(f64) -> f64, rhos: &[f64]| {
        rhos.iter().map(|&x| at(x).abs()).fold(0.0, f64::max)
    };
    // four times the width asked of a circle of 2: the rounding grows with the size
    let w = 4e-13;
    let whole = over(0.0, TAU);
    let (s_ball, s_ring) = (sphere(f, 8.2), torus(f, 8.0, 2.0));
    let s_cone = Surface::Cone(cone);
    holds_within(gap(&c, whole, &s_ball), most(&ball, &[near, far]), w);
    holds_within(gap(&c, whole, &s_ring), most(&ring, &[near, far, 8.0]), w);
    holds_within(gap(&c, whole, &s_cone), most(&wall, &[near, far]), w);
    // from a quarter to a third of the way round, past neither extreme nor the ring's radius
    let (t0, t1) = (FRAC_PI_2 + 0.2, FRAC_PI_2 + 0.7);
    let rho = |t: f64| fmath::hypot(e + r * fmath::cos(t), r * fmath::sin(t));
    let arc = over(t0, t1);
    let ends = [rho(t0), rho(t1)];
    holds_within(gap(&c, arc, &s_ball), most(&ball, &ends), w);
    holds_within(gap(&c, arc, &s_ring), most(&ring, &ends), w);
    holds_within(gap(&c, arc, &s_cone), most(&wall, &ends), w);
}

/// On the tangent line (7,y,1/8) the distance from the torus increases
/// with y. All poles, and their offsets by the frame origin, are dyadic.
#[test]
fn a_polynomial_trim_keeps_its_torus_gap_far_from_the_origin() {
    use scx_nurbs::KnotVector;
    let y = 1. / 32.;
    let radial = (49_f64 + y * y).sqrt() - 7.;
    let expected = (radial * radial + 0.125 * 0.125).sqrt() - 0.125;
    let width = 1e-8;
    for off in [0., 1_048_576., -1_048_576.] {
        let origin = Point3::new(off, -off, off);
        let torus = Surface::Torus(
            Torus::new(
                frame_at(origin, Vec3::Z, Vec3::X),
                mm(7.),
                mm(0.125),
                Sense::Forward,
            )
            .unwrap(),
        );
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let poles = [0., y / 4., y / 2., y].map(|t| [off + 7., t - off, off + 0.125]);
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(k, poles.to_vec(), None).unwrap()));
        let gap = curve_surface_gap(
            &c,
            &over(0., 1.),
            &torus,
            Aim::Width(width),
            &mut Budget::new(4096),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            gap.lower() <= expected && gap.upper() >= expected && gap.width() <= width,
            "{gap:?}"
        );
    }
}

/// The gap of `poles` (degree 3, `knots`) over `range` from a torus of radii 7 and 1/8 about `z`
/// at `origin`, within 1e-8 and `units` of budget.
fn trim_gap_from_ring(
    origin: Point3,
    (knots, poles): (Vec<f64>, Vec<[f64; 3]>),
    range: Extent1d,
    units: u64,
) -> Result<Bracket, GapError> {
    let frame = frame_at(origin, Vec3::Z, Vec3::X);
    let torus = Torus::new(frame, mm(7.), mm(0.125), Sense::Forward).unwrap();
    let k = scx_nurbs::KnotVector::new(3, knots).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(k, poles, None).unwrap()));
    curve_surface_gap(
        &c,
        &range,
        &Surface::Torus(torus),
        Aim::Width(1e-8),
        &mut Budget::new(units),
        &Stop::new(),
    )
}

/// The gap at the far end of the tangent line `(7, y, 1/8)`, which grows with `y`.
fn tangent_line_gap(y: f64) -> f64 {
    let radial = (49_f64 + y * y).sqrt() - 7.;
    (radial * radial + 0.125 * 0.125).sqrt() - 0.125
}

/// Far along `x` and `y` alone, `z` at 0.001, from which 0.001 + 1/8 is no exact difference: each
/// axis is moved by itself. The knots are not clamped.
#[test]
fn a_polynomial_trim_far_along_two_axes_keeps_its_torus_gap() {
    let y = 1. / 32.;
    let (off, z) = (1_048_576., 0.001);
    let up: f64 = z + 0.125;
    assert!(exact_sub(up, z).is_none());
    let poles = [-1., 0., 1., 2.].map(|i| [off + 7., off + i * y, up]);
    let knots = (-3..=4).map(f64::from).collect();
    let origin = Point3::new(off, off, z);
    let gap = trim_gap_from_ring(origin, (knots, poles.to_vec()), over(0., 1.), 4096).unwrap();
    let expected = tangent_line_gap(y);
    let slack = 1e-15;
    assert!(
        gap.lower() <= expected + slack && gap.upper() >= expected - slack && gap.width() <= 1e-8,
        "{gap:?}"
    );
}

/// The first span of a line of 6,000 poles: the search needs a few points of its budget, and the
/// move home none, however long the spline.
#[test]
fn a_short_range_of_a_long_spline_keeps_its_budget() {
    let n = 6000_u32;
    let step = 1. / 32.;
    let knots = (-3..=i32::try_from(n).unwrap()).map(f64::from).collect();
    let origin = Point3::new(16., -8., 4.);
    let at = |i: u32| [23., -8. + (f64::from(i) - 1.) * step, 4.125];
    let poles = (0..n).map(at).collect();
    let gap = trim_gap_from_ring(origin, (knots, poles), over(0., 1.), 4096).unwrap();
    let expected = tangent_line_gap(step);
    assert!(
        gap.lower() <= expected && gap.upper() >= expected,
        "{gap:?}"
    );
}

/// An axis moves only where each difference is exact: a subnormal origin, one whose difference
/// overflows, and a zero of either sign.
#[test]
fn an_axis_of_a_trim_moves_home_only_where_it_is_exact() {
    let tiny = 5e-324;
    let k = scx_nurbs::KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let moved = |p: [f64; 3], q: [f64; 3], o: Point3| {
        let c = NurbsCurve::new(k.clone(), vec![p, q], None).unwrap();
        let home = relative_trim(&Curve::Nurbs(Arc::new(c)), o, &Stop::new());
        home.unwrap().map(|(c, o)| {
            let Curve::Nurbs(c) = c else { panic!("{c:?}") };
            (c.points().to_vec(), o)
        })
    };
    let origin = Point3::new(tiny, -f64::MAX, 3.);
    let (poles, o) = moved([3. * tiny, f64::MAX, 4.], [0., 0., 5.], origin).unwrap();
    assert_eq!(poles, [[2. * tiny, f64::MAX, 1.], [-tiny, 0., 2.]]);
    assert_eq!(o, Point3::new(0., -f64::MAX, 0.));
    let none = moved([1.; 3], [2.; 3], Point3::new(tiny, f64::MAX, -0.));
    assert!(none.is_none(), "{none:?}");
    // a stop is passed on before the poles are copied, and not asked where nothing moves
    let line = NurbsCurve::new(k, vec![[1.; 3], [2.; 3]], None).unwrap();
    let line = Curve::Nurbs(Arc::new(line));
    let stop = Stop::new();
    stop.set();
    assert!(relative_trim(&line, Point3::new(1., 0., 0.), &stop).is_err());
    assert!(
        relative_trim(&line, Point3::ORIGIN, &stop)
            .unwrap()
            .is_none()
    );
}

/// What [`Rereads`] answers for a point read finer.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Finer {
    Narrow,
    Rounding,
    TooDear,
}

/// Every point straddles an allowance of 1, 0.3 wide, until it is read finer (0.02 wide, one
/// unit); every piece is bounded by `bound` however it is cut, so nothing closes. A cut costs
/// `cut` units, charged one by one as a search inside it does (row PF10652).
struct Rereads<'a> {
    bound: f64,
    cut: u64,
    finer: Finer,
    /// The stop, set by the caller while a point is read finer, or in a cut.
    stop: &'a Stop,
    set_in: Option<&'static str>,
}

impl Rereads<'_> {
    fn turn(&self, at: &'static str) {
        if self.set_in == Some(at) {
            self.stop.set();
        }
    }
}

const COARSE: Bracket = Bracket {
    lower: 0.9,
    upper: 1.2,
};

impl Field for Rereads<'_> {
    type Mark = ();
    fn at(&self, _: f64, budget: &mut Budget, _: &Stop) -> Result<(Bracket, ()), Short> {
        budget.charge(1).map_err(Short::Exhausted)?;
        Ok((COARSE, ()))
    }
    fn between(
        &self,
        _: f64,
        _: (f64, ()),
        _: (f64, ()),
        budget: &mut Budget,
        _: &Stop,
    ) -> Result<(Bracket, ()), Short> {
        self.turn("cut");
        for _ in 0..self.cut {
            budget.charge(1).map_err(Short::Exhausted)?;
        }
        Ok((COARSE, ()))
    }
    fn over(&self, _: (f64, ()), _: (f64, ()), _: &mut Budget, _: &Stop) -> Result<f64, Short> {
        Ok(self.bound)
    }
    fn open(&self, b: Bracket) -> bool {
        b.width() > 0.025 && b.exceeds(1.0).is_none()
    }
    fn refined(
        &self,
        _: f64,
        (): (),
        budget: &mut Budget,
        _: &Stop,
    ) -> Result<Option<Bracket>, Short> {
        self.turn("reread");
        budget.charge(1).map_err(Short::Exhausted)?;
        match self.finer {
            Finer::Narrow => Ok(Some(Bracket {
                lower: 0.99,
                upper: 1.01,
            })),
            Finer::Rounding => Ok(None),
            Finer::TooDear => loop {
                budget.charge(1).map_err(Short::Exhausted)?;
            },
        }
    }
}

const REREAD_AIM: Aim = Aim::Decide {
    allowance: 1.0,
    width: 0.1,
};

/// A cut that does not fit what is left of the search's own limit ends it there, though the
/// caller has more: 8,192 units, where the third cut would have ended at 9,000 and more.
#[test]
fn a_dear_cut_before_the_cutoff_does_not_pass_it() {
    let stop = Stop::new();
    let field = Rereads {
        bound: 1.15,
        cut: 3_000,
        finer: Finer::Narrow,
        stop: &stop,
        set_in: None,
    };
    for (grant, used, private) in [
        (1_000_000, 8_192, true),
        (8_193, 8_192, true),
        (8_191, 8_192, false),
        (5_000, 5_001, false),
    ] {
        let mut budget = Budget::new(grant);
        let got = search(&field, &[0.0, 1.0], REREAD_AIM, &mut budget, &stop);
        let Err(GapError::Undecided { reached, why }) = got else {
            panic!("{grant}: {got:?}");
        };
        // the caller is told its own limit ran out only where it did
        let ran_out = Short::Exhausted(Budget::new(grant).charge(grant + 1).unwrap_err());
        assert_eq!(why, if private { Short::Precision } else { ran_out });
        assert_eq!((reached.lower, reached.upper), (0.99, 1.15), "{grant}");
        assert_eq!(budget.used(), used, "{grant}");
    }
}

/// A bracket that meets the aim is the answer when the look for a better one runs out, and
/// the unit that did not fit is not charged, at every grant from the least that reaches it.
#[test]
fn an_answer_kept_while_more_is_looked_for_uses_no_more_than_was_granted() {
    let stop = Stop::new();
    let field = Rereads {
        bound: 1.05,
        cut: 9_000,
        finer: Finer::Narrow,
        stop: &stop,
        set_in: None,
    };
    // two points, and each read finer
    for grant in [4, 5, 4_000, 8_191, 8_192, 8_193, 1_000_000] {
        let mut budget = Budget::new(grant);
        let got = search(&field, &[0.0, 1.0], REREAD_AIM, &mut budget, &stop);
        let b = got.unwrap_or_else(|e| panic!("{grant}: {e:?}")).0;
        assert_eq!((b.lower, b.upper), (0.99, 1.05), "{grant}");
        assert_eq!(budget.used(), grant.min(8_192));
    }
    let mut budget = Budget::new(3);
    let got = search(&field, &[0.0, 1.0], REREAD_AIM, &mut budget, &stop);
    let Err(GapError::Undecided { why, .. }) = got else {
        panic!("{got:?}");
    };
    assert!(
        matches!(why, Short::Exhausted(e) if e.limit == 3),
        "{why:?}"
    );
    assert_eq!(budget.used(), 4);
}

/// A stop set while a point is read finer, whatever that reading answers, or in the cut that
/// then runs out with an answer kept, is a stop.
#[test]
fn a_stop_during_a_finer_reading_is_never_an_answer() {
    for (finer, set_in) in [
        (Finer::Narrow, "reread"),
        (Finer::Rounding, "reread"),
        (Finer::TooDear, "reread"),
        (Finer::Narrow, "cut"),
    ] {
        for grant in [5, 100, 1_000_000] {
            let stop = Stop::new();
            let field = Rereads {
                bound: 1.05,
                cut: 9_000,
                finer,
                stop: &stop,
                set_in: Some(set_in),
            };
            let mut budget = Budget::new(grant);
            let got = search(&field, &[0.0, 1.0], REREAD_AIM, &mut budget, &stop);
            assert!(
                matches!(
                    got,
                    Err(GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    })
                ),
                "{finer:?} {set_in} {grant}: {got:?}"
            );
        }
    }
}
