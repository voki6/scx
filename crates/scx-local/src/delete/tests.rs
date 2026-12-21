// Written for solidcorex. Apache-2.0.
//! A ring's reach in pieces ([`super::surface_pieces`], test-gaps BRM19a): the grouping past
//! [`super::RING_PIECES`] patches and the one-box fallback. A plane face held in its own plane
//! ([`super::flat::Flat`], PF808). A coaxial ring's band ([`super::Band`]) and a box outside
//! a cylinder ([`super::outside_cylinder`]), PF1841. A ring's box past a cylinder's seam on its face's
//! period (PF2370).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, Face, Finished};
use scx_curve::Circle;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use super::Held;
use super::flat::Flat;
use super::{Band, RING_PIECES, outside_cylinder, surface_pieces};
use crate::replace::Work;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn upright() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The pieces of `s` over `over` against the circle of radius 10 about the z axis.
fn pieces(s: &Surface, over: Extent2d) -> Option<Vec<Extent3d>> {
    let doc = Document::default();
    let body = scx_make::block(
        &upright(),
        [mm(1.0), mm(1.0), mm(1.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = Work {
        body: &body,
        new: BTreeMap::new(),
        res,
        tol: res.xsect().mm(),
        budget: &mut budget,
        stop: &stop,
        calls: 0,
        carry: None,
        given: BTreeMap::new(),
        images: BTreeMap::new(),
        wide: BTreeMap::new(),
        no_wide: false,
        owed: Vec::new(),
        feet: crate::feet::Feet::default(),
        sampled: None,
        fits: BTreeMap::new(),
        definitions: Vec::new(),
        reaches: BTreeMap::new(),
        proposed: None,
        noded: Vec::new(),
        node_runs: Vec::new(),
        held: Held::WORLD,
        open: BTreeSet::new(),
        inverts: false,
        cut: BTreeSet::new(),
        distances: crate::delete::Distances::Automatic,
    };
    let curve = Curve::Circle(Circle::new(upright(), mm(10.0), Sense::Forward).unwrap());
    let period = curve.domain().period().unwrap();
    let ivl = Extent1d::new(0.0, period).unwrap();
    surface_pieces(&mut work, s, over, 0.0, (&curve, ivl)).unwrap()
}

/// The torus of the ring: tube radius 1 about the circle of radius 10, its inner quarter
/// (`v` from a quarter to a half turn), as an exact NURBS net with `extra` knots inserted
/// along the tube.
fn ring_net(extra: usize) -> (Surface, Extent2d) {
    let torus = Torus::new(upright(), mm(10.0), mm(1.0), Sense::Forward).unwrap();
    let over = Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.25, 0.5).unwrap(),
    );
    let mut net = Surface::Torus(torus).to_nurbs(&over).unwrap();
    for k in 1..=extra {
        let d = net.domain().y_interval();
        let t = d.min() + d.length() * k as f64 / (extra + 1) as f64;
        net = net.insert_knot(ParamAxis::V, t, 1).unwrap();
    }
    let dom = net.domain();
    (Surface::Nurbs(Arc::new(net)), dom)
}

/// Every piece holds the points of the surface it stands for: the corners and middle of
/// each knot span.
fn holds_surface(s: &Surface, over: Extent2d, pieces: &[Extent3d]) {
    for i in 0..=40 {
        for j in 0..=8 {
            let u = over.x_interval().min() + over.x_interval().length() * f64::from(i) / 40.0;
            let v = over.y_interval().min() + over.y_interval().length() * f64::from(j) / 8.0;
            let p = s.point(Point2::new(u, v));
            assert!(
                pieces.iter().any(|b| b.contains_point(p, 1e-9)),
                "{p:?} in no piece"
            );
        }
    }
}

#[test]
fn a_ring_face_with_few_patches_gives_one_piece_each() {
    let (s, over) = ring_net(0);
    let got = pieces(&s, over).unwrap();
    // Four quarter arcs round the axis, one span along the tube.
    assert_eq!(got.len(), 4);
    holds_surface(&s, over, &got);
}

#[test]
fn past_the_cap_consecutive_patches_share_a_piece() {
    // Four quarters times 20 spans along the tube: 80 patches, over the cap.
    let (s, over) = ring_net(19);
    let got = pieces(&s, over).unwrap();
    assert!(got.len() <= RING_PIECES, "{} pieces", got.len());
    assert_eq!(got.len(), 80usize.div_ceil(80usize.div_ceil(RING_PIECES)));
    holds_surface(&s, over, &got);
    // Grouped, each piece is still a part of the ring: consecutive patches along the tube
    // within one quarter turn, so no piece is wider than a quarter's box (the tube's outer
    // radius, 11).
    for b in &got {
        let (lo, hi) = (b.min(), b.max());
        assert!(
            hi.x - lo.x <= 11.0 + 1e-9 && hi.y - lo.y <= 11.0 + 1e-9,
            "{b:?}"
        );
    }
}

#[test]
fn a_piece_whose_feet_span_half_the_edge_falls_back_to_one_box() {
    // A square across the axis: its corners' feet lie a quarter turn apart round the
    // circle, its one patch spans three quarters of it.
    let plane = Surface::Plane(Plane::new(upright()));
    let over = Extent2d::from_intervals(
        Extent1d::new(-1.0, 1.0).unwrap(),
        Extent1d::new(-1.0, 1.0).unwrap(),
    );
    assert!(pieces(&plane, over).is_none());
}

/// A block 10 on a side from the origin, turned `angle` about the z axis through the origin.
fn turned_block(angle: f64) -> Brep {
    let doc = Document::default();
    let b = scx_make::block(
        &upright(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    if angle == 0.0 {
        return b;
    }
    let map = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), angle).unwrap();
    let mut d = b.into_draft();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The face of `b` whose stored box starts at height `z`.
fn bottom_at(b: &Brep, z: f64) -> Face<'_, Finished> {
    b.faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|x| (x.z_min() - z).abs() < 1e-6 && x.z_max() - x.z_min() < 1.0)
        })
        .unwrap()
}

fn cube(lo: [f64; 3], side: f64) -> Extent3d {
    Extent3d::from_corners(
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(lo[0] + side, lo[1] + side, lo[2] + side),
    )
    .unwrap()
}

#[test]
fn an_axis_following_plane_face_misses_what_its_box_misses() {
    let b = turned_block(0.0);
    let zone = Document::default().resolution().zone().mm();
    let top = bottom_at(&b, 10.0 - zone);
    let held = Flat::of(top, zone).unwrap();
    let stored = top.bounding_box().unwrap();
    // Above the top, beside it, on it, across its corner, and just past its edge, at three
    // touch allowances.
    let probes = [
        cube([2.0, 2.0, 10.5], 1.0),
        cube([10.5, 2.0, 9.0], 1.0),
        cube([2.0, 2.0, 9.5], 1.0),
        cube([9.5, 9.5, 9.5], 1.0),
        cube([10.0 + 2.0 * zone, 2.0, 9.5], 1.0),
    ];
    for p in &probes {
        for by in [0.0, -4.0 * zone, 1.0] {
            assert_eq!(
                held.misses(p, by),
                stored.are_disjoint(p, by),
                "{p:?} by {by}"
            );
        }
    }
}

#[test]
fn a_turned_plane_face_misses_a_box_beside_it_its_box_meets() {
    // An eighth of a turn about z: the top is a square standing on a corner, its box the
    // square round it, about 14.1 a side.
    let b = turned_block(core::f64::consts::FRAC_PI_4);
    let zone = Document::default().resolution().zone().mm();
    let top = bottom_at(&b, 10.0 - zone);
    let held = Flat::of(top, zone).unwrap();
    let stored = top.bounding_box().unwrap();
    let (lo, hi) = (stored.min(), stored.max());
    let mid_y = 0.5 * (lo.y + hi.y);
    // In the box's corner beyond the square's edge: the box meets it, the face does not.
    let corner = cube([hi.x - 1.0, hi.y - 1.0, 9.5], 1.0);
    assert!(!stored.are_disjoint(&corner, 0.0));
    assert!(held.misses(&corner, 0.0));
    // A box over the square's middle, and one over its corner on the x side, meet it.
    let middle = cube([0.5 * (lo.x + hi.x) - 0.5, mid_y - 0.5, 9.5], 1.0);
    assert!(!held.misses(&middle, 0.0));
    assert!(!held.misses(&cube([hi.x - 0.5, mid_y - 0.5, 9.5], 1.0), 0.0));
}

/// The block's faces, each the first deleted face of a piece: along the axes (unturned, or a
/// quarter turn about z, its frames carrying the turn's rounding) the reach stays in world
/// coordinates (PF808).
#[test]
fn a_body_along_the_axes_is_held_in_world_coordinates() {
    for angle in [0.0, core::f64::consts::FRAC_PI_2, core::f64::consts::PI] {
        let b = turned_block(angle);
        for f in b.faces() {
            assert!(Held::of(&b, &[f.id()]).is_world(), "{angle}: {:?}", f.id());
        }
    }
}

/// Turned an eighth about z, the block's top is held in its plane's frame: its box there is
/// the 10 square grown by its growth, and each vertex lies in it; its stored box is the
/// square round the turned one, about 14.1 a side. Each edge's box in the frame is a segment
/// one axis long, and points go into the frame and back (PF808).
#[test]
fn a_turned_face_and_its_edges_are_held_tight_in_its_frame() {
    let b = turned_block(core::f64::consts::FRAC_PI_4);
    let zone = Document::default().resolution().zone().mm();
    let top = bottom_at(&b, 10.0 - zone);
    let held = Held::of(&b, &[top.id()]);
    assert!(!held.is_world());
    let stored = top.bounding_box().unwrap();
    assert!(stored.x_max() - stored.x_min() > 14.0);
    let tight = held.face(top, zone).unwrap();
    let size = tight.size();
    let mut sides = [size.x, size.y, size.z];
    sides.sort_by(f64::total_cmp);
    assert!(sides[0] < 1e-3, "{sides:?}");
    for s in &sides[1..] {
        assert!((s - 10.0).abs() < 1e-3, "{sides:?}");
    }
    for u in top.uses() {
        let e = u.edge();
        for p in [e.start().point(), e.end().point()] {
            assert!(held.contains(&tight, p, 0.0), "{p:?}");
            assert!(held.world(held.point(p)).distance(p) < 1e-12);
        }
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("an edge with no curve")
        };
        let c = held.curve(curve, interval.min(), interval.max()).unwrap();
        let s = c.size();
        let mut s = [s.x, s.y, s.z];
        s.sort_by(f64::total_cmp);
        assert!(s[1] < 1e-9 && (s[2] - 10.0).abs() < 1e-9, "{s:?}");
    }
    // The world corners of the frame box hold the face's vertices' hull.
    let corners = held.corners(&tight);
    assert_eq!(corners.len(), 8);
    let back = Extent3d::hull(corners).unwrap();
    assert!(back.contains_point(top.uses().next().unwrap().edge().start().point(), 0.0));
}

/// A cylinder's side, its axis `axis` and its seam `seam` (square to the axis).
fn cylinder_side(axis: Vec3, seam: Vec3) -> Brep {
    let doc = Document::default();
    let f = Frame::new(Point3::new(1.0, 2.0, 3.0), axis, seam).unwrap();
    scx_make::cylinder(&f, mm(1.65), mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A hole whose axis lies along a world axis is held in world coordinates whatever its seam:
/// a surface of revolution's frame is fixed only up to a turn about its axis (PF1485). One
/// whose axis is turned keeps a frame of its own.
#[test]
fn a_cylinder_along_an_axis_is_held_in_world_coordinates_whatever_its_seam() {
    for deg in [0.0_f64, 35.0, 90.0, 200.0] {
        let t = deg.to_radians();
        let b = cylinder_side(
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(t), fmath::sin(t), 0.0),
        );
        let side = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        assert!(Held::of(&b, &[side]).is_world(), "{deg}");
        let all: Vec<_> = b.faces().map(Face::id).collect();
        assert!(Held::of(&b, &all).is_world(), "{deg}");
    }
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let b = cylinder_side(Vec3::new(s, s, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let side = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    assert!(!Held::of(&b, &[side]).is_world());
}

fn about(o: [f64; 3], z: Vec3) -> Frame {
    let x = if z.x == 0.0 && z.y == 0.0 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn bore(x: f64, r: f64, z: Vec3) -> Surface {
    Surface::Cylinder(Cylinder::new(about([x, 0.0, 2.0], z), mm(r), Sense::Forward).unwrap())
}

#[test]
fn a_band_clears_a_parallel_bore_or_ball_wholly_inside_or_outside_it() {
    // The rim round of PF1841: what the heal adds lies 0.9 to 1.1 from the z axis.
    let band = Band {
        axis: about([0.0, 0.0, 3.0], Vec3::new(0.0, 0.0, -1.0)),
        lo: 0.9,
        hi: 1.1,
    };
    let tol = 1e-7;
    let up = Vec3::new(0.0, 0.0, 1.0);
    // Inside: 0.5 + 0.12 < 0.9; outside: 1.5 - 0.12 > 1.1; either way along the axis.
    assert!(band.misses(&bore(0.5, 0.12, up), tol));
    assert!(band.misses(&bore(0.5, 0.12, -up), tol));
    assert!(band.misses(&bore(1.5, 0.12, up), tol));
    // Crossing the band, or touching it within `tol`, is not cleared.
    assert!(!band.misses(&bore(0.85, 0.12, up), tol));
    assert!(!band.misses(&bore(0.78, 0.12, up), tol));
    assert!(!band.misses(&bore(1.22, 0.12, up), tol));
    // Holding the axis and the band: not cleared.
    assert!(!band.misses(&bore(0.0, 2.0, up), tol));
    // Tilted: its distances from the axis are not `d - r ..= d + r`, so not cleared.
    let tilted = Vec3::new(0.0, 0.6, 0.8);
    assert!(!band.misses(&bore(0.5, 0.12, tilted), tol));
    // A ball, any way round.
    let ball = |x: f64, r: f64| {
        Surface::Sphere(Sphere::new(about([x, 0.0, 7.0], up), mm(r), Sense::Forward).unwrap())
    };
    assert!(band.misses(&ball(0.3, 0.5), tol));
    assert!(band.misses(&ball(2.0, 0.5), tol));
    assert!(!band.misses(&ball(1.0, 0.05), tol));
    // A plane is never cleared.
    assert!(!band.misses(&Surface::Plane(Plane::new(about([0.0; 3], up))), tol));
}

/// A bore whose wall is a NURBS cylinder (the exact image of the analytic one, as a hole
/// drilled with a NURBS side has) is cleared by its control points where it lies inside the
/// band's `lo` (PF1841's c = 0.50 bore: rho 0.38 to 0.62 against lo 0.9), and not where it
/// crosses the band or lies outside it (only the inside is read on the net). A surface not
/// NURBS or procedural is never read on its net.
#[test]
fn a_band_clears_a_nurbs_bore_wholly_inside_it_by_its_control_points() {
    let band = Band {
        axis: about([0.0, 0.0, 3.0], Vec3::new(0.0, 0.0, -1.0)),
        lo: 0.9,
        hi: 1.1,
    };
    let tol = 1e-7;
    let up = Vec3::new(0.0, 0.0, 1.0);
    // One turn of each bore (`u` its arc length, 2 pi r), 1 high.
    let over = |r: f64| {
        Extent2d::from_intervals(
            Extent1d::new(0.0, std::f64::consts::TAU * r).unwrap(),
            Extent1d::new(0.0, 1.0).unwrap(),
        )
    };
    let net = |x: f64, r: f64| {
        let s = bore(x, r, up);
        Surface::Nurbs(Arc::new(s.to_nurbs(&over(r)).unwrap()))
    };
    // Inside: the control polygon of a circle r reaches r / cos(pi / n) from its centre, still
    // under lo here; the analytic bore is cleared by `misses`, its image only by its net.
    let inside = net(0.5, 0.12);
    assert!(!band.misses(&inside, tol));
    assert!(band.net_inside(&inside, over(0.12), tol));
    // Crossing the band, or touching lo: not cleared.
    assert!(!band.net_inside(&net(0.85, 0.12), over(0.12), tol));
    assert!(!band.net_inside(&net(0.78, 0.12), over(0.12), tol));
    // Outside the band: not read on the net (the analytic `misses` clears it).
    assert!(!band.net_inside(&net(1.5, 0.12), over(0.12), tol));
    // Close under lo, but its control polygon past it: not cleared (sound, not tight).
    assert!(!band.net_inside(&net(0.7, 0.19), over(0.19), tol));
    // An analytic surface is not read on its net.
    assert!(!band.net_inside(&bore(0.5, 0.12, up), over(0.12), tol));
}

#[test]
fn a_box_is_outside_a_cylinder_only_when_its_shadow_keeps_past_the_radius() {
    let c = Cylinder::new(
        about([0.0; 3], Vec3::new(0.0, 0.0, 1.0)),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let corners = |lo: [f64; 3], hi: [f64; 3]| -> Vec<Point3> {
        let mut out = Vec::new();
        for &x in &[lo[0], hi[0]] {
            for &y in &[lo[1], hi[1]] {
                for &z in &[lo[2], hi[2]] {
                    out.push(Point3::new(x, y, z));
                }
            }
        }
        out
    };
    let tol = 1e-7;
    // Beside it: x from 1.5.
    assert!(outside_cylinder(
        &c,
        &corners([1.5, -2.0, -5.0], [3.0, 2.0, 5.0]),
        tol
    ));
    // Its corner shadow (0.8, 0.8) is past the radius (1.13), but its near edge (x = 0.8,
    // y from -2 to 2) passes within 0.8 of the axis: not outside.
    assert!(!outside_cylinder(
        &c,
        &corners([0.8, -2.0, 0.0], [3.0, 2.0, 1.0]),
        tol
    ));
    // A corner box past the radius on the diagonal: its nearest point (0.75, 0.75) is 1.06
    // from the axis.
    assert!(outside_cylinder(
        &c,
        &corners([0.75, 0.75, 0.0], [2.0, 2.0, 1.0]),
        tol
    ));
    // Holding the axis: not outside.
    assert!(!outside_cylinder(
        &c,
        &corners([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0]),
        tol
    ));
    // Touching within `tol`: not outside.
    assert!(!outside_cylinder(
        &c,
        &corners([1.0, -1.0, 0.0], [2.0, 1.0, 1.0]),
        tol
    ));
    // A box flat along the axis (all corners on one shadow segment) beside it.
    assert!(outside_cylinder(
        &c,
        &corners([1.5, 0.0, 0.0], [3.0, 0.0, 1.0]),
        tol
    ));
}

/// The angle about the z axis between two points, from their parts square to it.
fn turn_between(a: Point3, b: Point3) -> f64 {
    let (x, y) = (Vec3::new(a.x, a.y, 0.0), Vec3::new(b.x, b.y, 0.0));
    fmath::atan2(x.cross(y).length(), x.dot(y))
}

fn close_to(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A cone face's ring (the pin's `analytic_extended_sides`): along each ruling by `ext` of
/// ruling, and round the axis by `ext` of the parallel at the middle of the face's `v`, both
/// measured on the cone; a cone's `u` is a turn over `[0, 1]`, so `ext` is not added to it.
#[test]
fn a_cone_face_grows_by_the_distance_along_its_rulings_and_round_its_middle_parallel() {
    // Radius 5 at v = 0 narrowing to 3 at v = 20: k = -0.1, the apex at v = 50.
    let cone =
        Surface::Cone(Cone::new(upright(), mm(5.0), fmath::atan(-0.1), Sense::Forward).unwrap());
    let uv = Extent2d::from_bounds(0.1, 8.0, 0.4, 20.0).unwrap();
    // Short of the cap round the axis (a quarter of about 0.7 of a turn, 1.1 radians).
    let ext = 2.0;
    let g = super::extended::grown(&cone, uv, ext, false).unwrap();
    let p = |u: f64, v: f64| cone.point(Point2::new(u, v));
    // Along a ruling at each end of v.
    close_to(p(0.1, g.y_min()).distance(p(0.1, 8.0)), ext);
    close_to(p(0.1, g.y_max()).distance(p(0.1, 20.0)), ext);
    // Round the parallel at the middle of v (radius 5 - 0.1 * 14 = 3.6).
    let rho = 3.6;
    close_to(rho * turn_between(p(g.x_min(), 14.0), p(0.1, 14.0)), ext);
    close_to(rho * turn_between(p(0.4, 14.0), p(g.x_max(), 14.0)), ext);
    // A whole-turn face keeps its u as it is.
    let r = super::extended::grown(&cone, uv, ext, true).unwrap();
    assert_eq!((r.x_min(), r.x_max()), (0.1, 0.4));
    assert_eq!((r.y_min(), r.y_max()), (g.y_min(), g.y_max()));
}

/// Never past the apex along a ruling, and round the axis no more than a quarter of the turn
/// the face leaves open.
#[test]
fn a_cone_face_grows_no_further_than_its_apex_or_a_quarter_of_its_open_turn() {
    // Radius 1 at v = 0, k = 0.5: the apex at v = -2.
    let c = Cone::new(upright(), mm(1.0), fmath::atan(0.5), Sense::Forward).unwrap();
    let cone = Surface::Cone(c);
    // u three quarter arcs, from 0 to 0.75: a quarter of the turn left open, a quarter of
    // that each side.
    let uv = Extent2d::from_bounds(0.0, 0.0, 0.75, 2.0).unwrap();
    let g = super::extended::grown(&cone, uv, 100.0, false).unwrap();
    assert_eq!(g.y_min(), c.pole().v);
    close_to(g.y_min(), -2.0);
    close_to(
        g.y_max(),
        2.0 + 100.0 / (1.0 + c.slope() * c.slope()).sqrt(),
    );
    let p = |u: f64| cone.point(Point2::new(u, 1.0));
    let quarter = 0.25 * 0.25 * core::f64::consts::TAU;
    close_to(turn_between(p(g.x_min()), p(0.0)), quarter);
    close_to(turn_between(p(0.75), p(g.x_max())), quarter);
}

/// A sphere's face grows along its meridians by the distance, never past a pole, and round
/// the axis along the parallel at its middle latitude.
#[test]
fn a_sphere_face_grows_along_its_meridians_to_the_pole_and_round_its_middle_parallel() {
    let ball = Surface::Sphere(Sphere::new(upright(), mm(10.0), Sense::Forward).unwrap());
    // Latitudes of v = 0.5 (the equator) to 0.75, u a tenth of the turn.
    let uv = Extent2d::from_bounds(0.0, 0.5, 0.1, 0.75).unwrap();
    let g = super::extended::grown(&ball, uv, 2.0, false).unwrap();
    let p = |u: f64, v: f64| ball.point(Point2::new(u, v));
    // The meridian's arc below the equator: 2 of length on radius 10.
    let lat = |v: f64| {
        let q = p(0.0, v);
        fmath::atan2(q.z, fmath::hypot(q.x, q.y))
    };
    close_to(10.0 * (lat(0.5) - lat(g.y_min())), 2.0);
    close_to(10.0 * (lat(g.y_max()) - lat(0.75)), 2.0);
    // Round the parallel at the middle of v.
    let mid = 0.5 * (0.5 + 0.75);
    let rho = 10.0 * fmath::cos(lat(mid));
    close_to(rho * turn_between(p(g.x_min(), mid), p(0.0, mid)), 2.0);
    // Far enough, the meridian stops at the pole.
    let far = super::extended::grown(&ball, uv, 50.0, false).unwrap();
    assert_eq!((far.y_min(), far.y_max()), (0.0, 1.0));
}

/// A torus's face grows round its tube by the distance on the minor circle, no more than half
/// the tube's turn it leaves open on each side, and round the axis along the parallel at its
/// middle.
#[test]
fn a_torus_face_grows_round_its_tube_and_round_its_middle_parallel() {
    let ring = Surface::Torus(Torus::new(upright(), mm(10.0), mm(2.0), Sense::Forward).unwrap());
    // The tube from its outer equator (v = 0) a quarter round (v = 0.25), u an eighth.
    let uv = Extent2d::from_bounds(0.0, 0.0, 0.125, 0.25).unwrap();
    let g = super::extended::grown(&ring, uv, 1.0, false).unwrap();
    let p = |u: f64, v: f64| ring.point(Point2::new(u, v));
    // The tube's angle about its centre circle, in the meridian plane of u = 0.
    let w = |v: f64| {
        let q = p(0.0, v);
        fmath::atan2(q.z, q.x - 10.0)
    };
    close_to(2.0 * (w(0.0) - w(g.y_min())), 1.0);
    close_to(2.0 * (w(g.y_max()) - w(0.25)), 1.0);
    let mid = 0.125;
    let rho = 10.0 + 2.0 * fmath::cos(w(mid));
    close_to(rho * turn_between(p(g.x_min(), mid), p(0.0, mid)), 1.0);
    // Far enough, each side stops at half the three quarters of the tube left open.
    let far = super::extended::grown(&ring, uv, 100.0, false).unwrap();
    let w_far = |v: f64| ring_angle(&ring, v);
    close_to(
        w_far(0.0) - w_far(far.y_min()),
        0.375 * core::f64::consts::TAU,
    );
    close_to(
        w_far(far.y_max()) - w_far(0.25),
        0.375 * core::f64::consts::TAU,
    );
}

/// The tube angle at `v` of a torus, continuous past its turn (its STEP `v`).
fn ring_angle(s: &Surface, v: f64) -> f64 {
    let Surface::Torus(t) = s else { panic!() };
    t.to_step(Point2::new(0.0, v)).y
}

/// A cylinder face with a side on the seam (`u = 0`, as fillet1019's round): its ring's box
/// runs past the seam, and the face maker writes it a period away from the face's loop. The
/// box is moved back over the face, so the hole it takes lies inside it in uv (PF2370).
#[test]
fn a_ring_box_past_the_seam_stands_over_its_face() {
    let doc = Document::default();
    let cyl = Surface::Cylinder(Cylinder::new(upright(), mm(5.08), Sense::Forward).unwrap());
    let period = cyl.domain().u.period().unwrap();
    // The face: from the seam a quarter of the way round, 10 high.
    let face = Extent2d::from_bounds(0.0, 0.0, 0.25 * period, 10.0).unwrap();
    let grown = super::extended::grown(&cyl, face, 4.0, false).unwrap();
    assert!(grown.x_min() < 0.0 && grown.x_max() > 0.0);
    let mut plain = PlainCx::new();
    let made = super::extended::boxed_face(&cyl, grown, &mut plain.cx(&doc)).unwrap();
    let extent = |b: &Brep| b.face(made.faces).unwrap().record().uv_extent().unwrap();
    // As made, a period away (the fault this guards).
    let at = extent(&made.body);
    close_to((grown.mid().x - at.mid().x).abs(), period);
    let mut draft = made.body.edit();
    super::extended::on_period(&mut draft, &made, &cyl, grown).unwrap();
    let (moved, _) = draft.finish(&doc).unwrap();
    let at = extent(&moved);
    close_to(at.x_min(), grown.x_min());
    close_to(at.x_max(), grown.x_max());
    // The face's own region is inside the box's, and the box's point there is the face's.
    let inside = moved.face(made.faces).unwrap().contains_uv(face.mid());
    assert_eq!(inside, Some(scx_brep::UvSide::Inside));
}

/// Three bores, radius 3, through an 80 x 50 x 10 block, their axes (q, q, 1) for q 0, 8e-7
/// and 1.6e-6: the outer two fail the parallel test against each other and each passes it
/// against the middle one, so the middle bore's frame reuses the x the first bore's walk
/// made square to its own axis. The block is turned 0.3 about world z. Held on the top and
/// the three walls, points go into the frame and back, a box in the frame holds the points it
/// was made of, and the block's base plane is not cleared from a wall's box that reaches it
/// (t2 1218zzBJ: the cached x, square to another axis, left the frame skew; the round trip
/// missed by 4.08e-5 and the base plane was cleared).
#[test]
fn near_parallel_bores_hold_a_square_frame() {
    let doc = Document::default();
    let mut body = scx_make::block(
        &Frame::WORLD,
        [mm(80.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for i in 0..3 {
        let k = f64::from(i);
        let q = 8e-7 * k;
        let f = Frame::new(
            Point3::new(15.0 + 25.0 * k, 25.0, -5.0),
            Vec3::new(q, q, 1.0),
            Vec3::X,
        )
        .unwrap();
        let bore = scx_make::cylinder(&f, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        body = scx_boolean::boolean(
            &body,
            &bore,
            scx_boolean::BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
    }
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.3).unwrap();
    let mut d = body.into_draft();
    d.transform(&turn, &doc).unwrap();
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let walls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .collect();
    assert_eq!(walls.len(), 3);
    let top = bottom_at(&body, 10.0 - doc.resolution().zone().mm());
    let mut faces: Vec<_> = walls.iter().map(|f| f.id()).chain([top.id()]).collect();
    faces.sort();
    let held = Held::of(&body, &faces);
    assert!(!held.is_world());
    let corner = turn.apply(Point3::new(80.0, 50.0, 10.0));
    let miss = held.world(held.point(corner)).distance(corner);
    assert!(miss < 1e-12, "{miss}");
    let wall = walls.iter().min_by_key(|f| f.id()).unwrap();
    let feet: Vec<Point3> = wall.uses().map(|u| u.start().point()).collect();
    let low = feet.iter().map(|p| p.z).fold(f64::INFINITY, f64::min);
    assert!(low.abs() < 1e-9, "{low}");
    let hull = held.hull(feet.iter().copied()).unwrap();
    for p in &feet {
        assert!(held.contains(&hull, *p, 1e-12), "{p:?}");
    }
    let lowest = held
        .corners(&hull)
        .iter()
        .map(|p| p.z)
        .fold(f64::INFINITY, f64::min);
    assert!(lowest <= low + 1e-12, "{lowest} over {low}");
    let base = Surface::Plane(Plane::new(Frame::WORLD));
    assert!(!super::misses_boxes(&base, held, &[hull], 1e-5));
}

/// A diagnosis can spend only the part of the heal budget still
/// available, even when a second disconnected round remains to read.
#[test]
fn an_incomplete_chain_diagnosis_shares_the_heal_budget() {
    use scx_planar::{Region, Segment};
    let p = Point2::new;
    let doc = Document::default();
    let profile = Region::new(
        vec![
            Segment::line(p(0., 0.), p(10., 0.)),
            Segment::line(p(10., 0.), p(10., 9.)),
            Segment::arc(p(9., 9.), p(10., 9.), p(9., 10.), Sense::Forward),
            Segment::line(p(9., 10.), p(1., 10.)),
            Segment::arc(p(1., 9.), p(1., 10.), p(0., 9.), Sense::Forward),
            Segment::line(p(0., 9.), p(0., 0.)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let body = scx_make::extrude(
        &profile,
        &upright(),
        scx_make::Span::new(mm(0.), mm(5.)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let gone: BTreeSet<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect();
    assert_eq!(gone.len(), 2);
    let mut first = PlainCx::new();
    let id = *gone.first().unwrap();
    assert!(matches!(
        crate::blend::identify(&body, id, &mut first.cx(&doc)).unwrap(),
        crate::blend::Recognised::Found(_)
    ));
    let cost = first.charged();
    assert!(cost > 0);
    for left in [0, cost] {
        let mut budget = Budget::new(2 * cost);
        budget.charge(2 * cost - left).unwrap();
        let mut plain = PlainCx::new();
        let result =
            super::incomplete_chain(&body, &gone, &mut budget, &mut plain.cx(&doc)).unwrap();
        assert_eq!(result, None);
        assert_eq!(plain.charged(), left);
        assert_eq!(budget.remaining(), 0);
    }
}
