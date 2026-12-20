// Written for solidcorex. Apache-2.0.
//! `delete_faces` where the neighbours on both sides of the gap lie on one surface (research 74
//! CO28): ring, V and round grooves on a shaft, a bore and a frustum, a countersink, a side
//! notch, an open slot, one and two flats and a half ring's rim rounds, each healed and held to the closed-form volume of the
//! solid without the feature, to the check and to a second run's bytes. Also a lens cut off a
//! shaft's rim, whose two neighbours meet along the rim's own circle.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Done;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{Deleted, LocalError, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Done<Deleted>, LocalError> {
    with_cx(|cx| delete_faces(b, faces, cx))
}

/// Deletes, then holds the result to the check, its volume and a second run's bytes.
fn healed(b: &Brep, faces: &[FaceId], want: f64) -> Done<Deleted> {
    let done = match delete(b, faces) {
        Ok(d) => d,
        Err(e) => panic!("{e:?}"),
    };
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = delete(b, faces).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn faces_in(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Vec<FaceId> {
    let within = Extent3d::hull([
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(hi[0], hi[1], hi[2]),
    ])
    .unwrap();
    b.faces()
        .filter(|f| f.bounding_box().unwrap().is_contained_by(&within, 1e-3))
        .map(scx_brep::Face::id)
        .collect()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The closed (rho, z) profile turned a full turn about the z axis.
fn turned(segs: Vec<Segment>) -> Brep {
    turned_by(segs, scx_make::Turn::Full)
}

fn turned_by(segs: Vec<Segment>, turn: scx_make::Turn) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve(&region, &up, turn, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn frame_at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block_at(lo: [f64; 3], size: [f64; 3]) -> Brep {
    scx_make::block(&frame_at(lo), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cylinder_at(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(&frame_at(o), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[test]
fn a_shaft_ring_groove_deleted_gives_the_shaft() {
    let b = turned(polygon(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [5.0, 8.0],
        [4.0, 8.0],
        [4.0, 12.0],
        [5.0, 12.0],
        [5.0, 20.0],
        [0.0, 20.0],
    ]));
    let g = faces_in(&b, [-5.0, -5.0, 8.0], [5.0, 5.0, 12.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, PI * 25.0 * 20.0);
}

#[test]
fn a_shaft_v_groove_deleted_gives_the_shaft() {
    let b = turned(polygon(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [5.0, 8.0],
        [3.0, 10.0],
        [5.0, 12.0],
        [5.0, 20.0],
        [0.0, 20.0],
    ]));
    let g = faces_in(&b, [-5.0, -5.0, 8.0], [5.0, 5.0, 12.0]);
    assert_eq!(g.len(), 2);
    healed(&b, &g, PI * 25.0 * 20.0);
}

/// #35127: the same V groove cut by a boolean, a turned triangle taken from a plain shaft. The
/// pin's rims came out of its boolean as fitted splines and its ring closure refused them; scx's
/// boolean meets the coaxial cylinder and cones on exact circles. The groove's two cones deleted
/// close with the shaft's cylinder run on across them.
#[test]
fn a_shaft_v_groove_cut_by_a_boolean_deleted_gives_the_shaft() {
    let shaft = turned(polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, 20.0], [0.0, 20.0]]));
    let cutter = turned(polygon(&[[3.0, 10.0], [7.0, 6.0], [7.0, 14.0]]));
    let b = minus(&shaft, &cutter);
    let g = faces_in(&b, [-5.0, -5.0, 8.0], [5.0, 5.0, 12.0]);
    assert_eq!(g.len(), 2);
    healed(&b, &g, PI * 25.0 * 20.0);
}

#[test]
fn a_shaft_round_groove_deleted_gives_the_shaft() {
    let b = turned(vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::line(p(5.0, 0.0), p(5.0, 8.5)),
        Segment::arc(p(5.0, 10.0), p(5.0, 8.5), p(5.0, 11.5), Sense::Reversed),
        Segment::line(p(5.0, 11.5), p(5.0, 20.0)),
        Segment::line(p(5.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ]);
    let g = faces_in(&b, [-5.0, -5.0, 8.5], [5.0, 5.0, 11.5]);
    assert_eq!(g.len(), 1);
    healed(&b, &g, PI * 25.0 * 20.0);
}

#[test]
fn a_bore_ring_groove_deleted_gives_the_tube() {
    let b = turned(polygon(&[
        [4.0, 0.0],
        [10.0, 0.0],
        [10.0, 20.0],
        [4.0, 20.0],
        [4.0, 12.0],
        [6.0, 12.0],
        [6.0, 8.0],
        [4.0, 8.0],
    ]));
    let g = faces_in(&b, [-6.0, -6.0, 8.0], [6.0, 6.0, 12.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, PI * (100.0 - 16.0) * 20.0);
}

#[test]
fn a_frustum_ring_groove_deleted_gives_the_frustum() {
    let b = turned(polygon(&[
        [0.0, 0.0],
        [6.0, 0.0],
        [4.8, 8.0],
        [4.0, 8.0],
        [4.0, 12.0],
        [4.2, 12.0],
        [3.0, 20.0],
        [0.0, 20.0],
    ]));
    let g = faces_in(&b, [-4.8, -4.8, 8.0], [4.8, 4.8, 12.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, PI * 20.0 / 3.0 * (36.0 + 18.0 + 9.0));
}

#[test]
fn a_countersink_deleted_gives_the_plain_hole() {
    let hole = turned(polygon(&[
        [0.0, -1.0],
        [2.0, -1.0],
        [2.0, 8.0],
        [5.0, 11.0],
        [0.0, 11.0],
    ]));
    let b = minus(&block_at([-10.0, -5.0, 0.0], [20.0, 10.0, 10.0]), &hole);
    let g = faces_in(&b, [-5.0, -5.0, 8.0], [5.0, 5.0, 10.0]);
    assert_eq!(g.len(), 1);
    healed(&b, &g, 2000.0 - PI * 4.0 * 10.0);
}

#[test]
fn a_side_notch_deleted_gives_the_block() {
    let b = minus(
        &block_at([0.0; 3], [20.0, 10.0, 10.0]),
        &cylinder_at([10.0, 0.0, -1.0], 3.0, 12.0),
    );
    let g = faces_in(&b, [7.0, 0.0, 0.0], [13.0, 3.0, 10.0]);
    assert!(!g.is_empty());
    healed(&b, &g, 2000.0);
}

#[test]
fn an_open_slot_deleted_gives_the_block() {
    let outline = vec![
        Segment::line(p(8.0, -1.0), p(12.0, -1.0)),
        Segment::line(p(12.0, -1.0), p(12.0, 5.0)),
        Segment::arc(p(10.0, 5.0), p(12.0, 5.0), p(8.0, 5.0), Sense::Forward),
        Segment::line(p(8.0, 5.0), p(8.0, -1.0)),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let tool = scx_make::extrude(
        &region,
        &frame_at([0.0; 3]),
        scx_make::Span::new(mm(-1.0), mm(11.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = minus(&block_at([0.0; 3], [20.0, 10.0, 10.0]), &tool);
    let g = faces_in(&b, [8.0, 0.0, 0.0], [12.0, 7.0, 10.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, 2000.0);
}

#[test]
fn two_flats_deleted_give_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let a = minus(&shaft, &block_at([4.0, -6.0, -1.0], [2.0, 12.0, 22.0]));
    let b = minus(&a, &block_at([-6.0, -6.0, -1.0], [2.0, 12.0, 22.0]));
    let mut g = faces_in(&b, [4.0, -5.0, 0.0], [4.0, 5.0, 20.0]);
    g.extend(faces_in(&b, [-4.0, -5.0, 0.0], [-4.0, 5.0, 20.0]));
    assert_eq!(g.len(), 2);
    healed(&b, &g, PI * 25.0 * 20.0);
}

/// The faces on a torus: the rounds of a turned profile.
fn tori(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// Half a ring of tube radius 2 about a centre circle of radius 6, cut flat at `z = 0`, its
/// outer rim (or both rims) rounded at 0.5: deleting the rounds gives the half ring,
/// `pi^2 R r^2`.
fn half_ring(both: bool) -> Brep {
    let s2 = 2.0_f64.sqrt();
    let o = p(6.0 + s2, 0.5);
    let i = p(6.0 - s2, 0.5);
    let to = p(6.0 + s2 * 4.0 / 3.0, 2.0 / 3.0);
    let ti = p(6.0 - s2 * 4.0 / 3.0, 2.0 / 3.0);
    let segs = if both {
        vec![
            Segment::line(p(6.0 - s2, 0.0), p(6.0 + s2, 0.0)),
            Segment::arc(o, p(6.0 + s2, 0.0), to, Sense::Forward),
            Segment::arc(p(6.0, 0.0), to, ti, Sense::Forward),
            Segment::arc(i, ti, p(6.0 - s2, 0.0), Sense::Forward),
        ]
    } else {
        vec![
            Segment::line(p(4.0, 0.0), p(6.0 + s2, 0.0)),
            Segment::arc(o, p(6.0 + s2, 0.0), to, Sense::Forward),
            Segment::arc(p(6.0, 0.0), to, p(4.0, 0.0), Sense::Forward),
        ]
    };
    turned(segs)
}

#[test]
fn a_half_rings_outer_rim_round_deleted_gives_the_half_ring() {
    let b = half_ring(false);
    let big = 2.0 * 2.0;
    let mut g: Vec<FaceId> = tori(&b);
    // The round: the torus face below the tube's top.
    g.retain(|&f| b.face(f).unwrap().bounding_box().unwrap().max().z < 1.0);
    assert_eq!(g.len(), 1);
    healed(&b, &g, PI * PI * 6.0 * big);
}

#[test]
fn a_half_rings_rim_rounds_deleted_give_the_half_ring() {
    let b = half_ring(true);
    let mut g: Vec<FaceId> = tori(&b);
    g.retain(|&f| b.face(f).unwrap().bounding_box().unwrap().max().z < 1.0);
    assert_eq!(g.len(), 2);
    healed(&b, &g, PI * PI * 6.0 * 4.0);
}

#[test]
fn a_shaft_flat_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([4.0, -6.0, -1.0], [2.0, 12.0, 22.0]));
    let g = faces_in(&b, [4.0, -5.0, 0.0], [4.0, 5.0, 20.0]);
    assert_eq!(g.len(), 1);
    healed(&b, &g, PI * 25.0 * 20.0);
}

/// A slot across a screw head's top, its floor over the head's seam (the upstream
/// `extended_surface_5_flathead_screw_top`): the top's two halves fuse over the slot, the side
/// fuses with itself round both slot ends and its seam runs up from the floor to the top, the
/// head again, `pi 3^2 4`, three faces.
#[test]
fn a_slot_across_a_head_over_its_seam_deleted_gives_the_head() {
    let head = cylinder_at([0.0; 3], 3.0, 4.0);
    let b = minus(&head, &block_at([-4.0, -0.5, 2.0], [8.0, 1.0, 3.0]));
    let g = faces_in(&b, [-3.0, -0.5, 2.0], [3.0, 0.5, 4.0]);
    assert_eq!(g.len(), 3);
    let done = healed(&b, &g, PI * 9.0 * 4.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// The same slot turned a quarter, off the seam, closes the same way.
#[test]
fn a_slot_across_a_head_off_its_seam_deleted_gives_the_head() {
    let head = cylinder_at([0.0; 3], 3.0, 4.0);
    let b = minus(&head, &block_at([-0.5, -4.0, 2.0], [1.0, 8.0, 3.0]));
    let g = faces_in(&b, [-0.5, -3.0, 2.0], [0.5, 3.0, 4.0]);
    assert_eq!(g.len(), 3);
    let done = healed(&b, &g, PI * 9.0 * 4.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// The bore on both sides of the keyway is one face, and the boolean leaves the gap's uses
/// meeting at a vertex; read the way out of the material they chain, and the gap closes on
/// the bore: the block less the bore, `20 * 20 * 10 - pi 4^2 10`.
#[test]
fn a_hub_keyway_deleted_gives_the_hub() {
    let hub = minus(
        &block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
        &cylinder_at([0.0, 0.0, -1.0], 4.0, 12.0),
    );
    let b = minus(&hub, &block_at([-1.0, 0.0, -1.0], [2.0, 5.5, 12.0]));
    let g = faces_in(&b, [-1.0, 3.0, 0.0], [1.0, 5.5, 10.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, 4000.0 - PI * 160.0);
}

/// A shaft of radius 10 and height 20 whose top rim is cut by a plane at 45°, `±x + z = 29`
/// (`side` the sign): a lens of a line on the top and an ellipse arc on the side.
fn rim_cut(side: f64) -> (Brep, Vec<FaceId>) {
    let shaft = cylinder_at([0.0; 3], 10.0, 20.0);
    let n = Vec3::new(side, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, -side) * core::f64::consts::FRAC_1_SQRT_2;
    let corner = Point3::new(14.5 * side, 0.0, 14.5) - u * 50.0 - Vec3::Y * 50.0;
    let cutter = scx_make::block(
        &Frame::new(corner, n, u).unwrap(),
        [mm(100.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = minus(&shaft, &cutter);
    let g = lens_at(&b, side);
    (b, g)
}

/// The rim cut's lens face at `side` of `b`.
fn lens_at(b: &Brep, side: f64) -> Vec<FaceId> {
    let (lo, hi) = if side > 0.0 {
        (9.0, 10.0)
    } else {
        (-10.0, -9.0)
    };
    let g = faces_in(b, [lo, -5.0, 19.0], [hi, 5.0, 20.0]);
    assert_eq!(g.len(), 1);
    g
}

/// A lens away from the shaft's seam: its two neighbours' spokes are the two arcs of the
/// rim, split at the seam's vertex; one runs on to the other's junction and the shaft's
/// sharp rim is back, `pi 10^2 20`, three faces.
#[test]
fn a_rim_cut_lens_deleted_gives_the_shaft() {
    let (b, g) = rim_cut(-1.0);
    let done = healed(&b, &g, PI * 100.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// A lens across the shaft's seam holds the seam's top vertex inside its side run, and both
/// junctions take the one rim arc left: the seam runs up to the top and the arc on round the
/// whole turn from there, the shaft again, three faces.
#[test]
fn a_rim_cut_lens_across_the_seam_deleted_gives_the_shaft() {
    let (b, g) = rim_cut(1.0);
    let done = healed(&b, &g, PI * 100.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// The shaft with its rim cut at both `-x` and `+x`: each lens deleted in turn, in either
/// order, gives the shaft back, `pi 10^2 20`, three faces.
#[test]
fn two_rim_cut_lenses_deleted_in_turn_give_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 10.0, 20.0);
    let (minus_x, _) = rim_cut(-1.0);
    let (plus_x, _) = rim_cut(1.0);
    let b = minus(&minus_x, &minus(&shaft, &plus_x));
    assert_eq!(b.faces().count(), 5);
    for first in [-1.0, 1.0] {
        let once = delete(&b, &lens_at(&b, first)).unwrap_or_else(|e| panic!("{first}: {e:?}"));
        assert_eq!(once.body.faces().count(), 4);
        let done = healed(&once.body, &lens_at(&once.body, -first), PI * 100.0 * 20.0);
        assert_eq!(done.body.faces().count(), 3);
    }
}

/// brep-bench `edit/shaft-open-keyway-deleted`: a shaft (radius 5, height 20) less the box
/// `-1 <= x <= 1, y <= -3, z >= 8`, a keyway open through the top. Its four faces deleted,
/// the cylinder closes over it round its whole turn and the top grows back to a disc: the
/// shaft, `pi 5^2 20`, with three faces. The pin takes it by its extended-surface rebuild;
/// here the two neighbours, one run each, meet along the top's rim circle and the lens closes
/// it (`collapse` with two runs), before the extended closure is asked.
#[test]
fn an_open_keyway_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([-1.0, -10.0, 8.0], [2.0, 7.0, 20.0]));
    let g = faces_in(&b, [-1.0, -5.0, 8.0], [1.0, -3.0, 20.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, PI * 25.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// The same keyway open through the bottom (`z <= 12`): the band grows down, past the
/// face's lower side.
#[test]
fn a_keyway_open_below_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([-1.0, -10.0, -1.0], [2.0, 7.0, 13.0]));
    let g = faces_in(&b, [-1.0, -5.0, 0.0], [1.0, -3.0, 12.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, PI * 25.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

fn frustum_at(r: [f64; 2], h: f64) -> Brep {
    scx_make::cone(
        &frame_at([0.0; 3]),
        r.map(mm),
        mm(h),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A frustum (radius 5 at `z = 0`, 3 at `z = 20`) less the box `-1 <= x <= 1, y <= -2,
/// z >= 8`, a keyway open through the top. Its four faces deleted, the cone closes over it
/// round its whole turn and the top grows back to a disc: the frustum,
/// `pi h / 3 (R^2 + R r + r^2)`, with three faces. The pin takes it by its extended-surface
/// rebuild (`analytic_extended_sides` on a cone); here the lens closes it, as the shaft's.
#[test]
fn an_open_keyway_in_a_frustum_deleted_gives_the_frustum() {
    let cone = frustum_at([5.0, 3.0], 20.0);
    let b = minus(&cone, &block_at([-1.0, -10.0, 8.0], [2.0, 8.0, 20.0]));
    let g = faces_in(&b, [-1.0, -5.0, 8.0], [1.0, -2.0, 20.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, PI * 20.0 / 3.0 * (25.0 + 15.0 + 9.0));
    assert_eq!(done.body.faces().count(), 3);
}

/// The same keyway open through the bottom of a frustum widening upward (radius 3 at
/// `z = 0`, 5 at `z = 20`, `z <= 12`): the band runs down past the face's lower side,
/// toward the apex below.
#[test]
fn an_open_keyway_below_in_a_frustum_deleted_gives_the_frustum() {
    let cone = frustum_at([3.0, 5.0], 20.0);
    let b = minus(&cone, &block_at([-1.0, -10.0, -1.0], [2.0, 8.0, 13.0]));
    let g = faces_in(&b, [-1.0, -5.0, 0.0], [1.0, -2.0, 12.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, PI * 20.0 / 3.0 * (25.0 + 15.0 + 9.0));
    assert_eq!(done.body.faces().count(), 3);
}

/// The frustum of radius `5 - z / 10` over `0 <= z <= 10` (its apex at `z = 50`) with a flat
/// through the apex, `x + 0.06 z >= 3` cut away: the flat meets the cone along two rulings,
/// and every section is the circle of radius `rho` less its segment past a chord at
/// `0.6 rho`, so the volume is the frustum's `pi h / 3 (R^2 + R r + r^2)` times the part of
/// the circle left, `(pi - acos 0.6 + 0.6 * 0.8) / pi`. Also its volume.
fn flatted_frustum() -> (Brep, f64) {
    let cone = frustum_at([5.0, 4.0], 10.0);
    let n = Vec3::new(1.0, 0.0, 0.06) * (1.0 / 1.0036f64.sqrt());
    let u = Vec3::new(0.06, 0.0, -1.0) * (1.0 / 1.0036f64.sqrt());
    let corner = Point3::new(3.0, 0.0, 0.0) - u * 50.0 - Vec3::Y * 50.0;
    let cutter = scx_make::block(
        &Frame::new(corner, n, u).unwrap(),
        [mm(100.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let left = PI - fmath::acos(0.6) + 0.48;
    (
        minus(&cone, &cutter),
        left * 10.0 / 3.0 * (25.0 + 20.0 + 16.0),
    )
}

/// A frustum (radius 5 at `z = 0`, 4 at `z = 10`) with a flat through its apex (two
/// rulings), and a notch `x >= 2, y >= 2, 3 <= z <= 6` cut across the flat's edge with the
/// cone. Its four faces deleted, the gap's two neighbours, the flat and the cone short of
/// its turn, meet along a ruling, a curve with no period, which no lens closes: the pin's
/// extended-surface rebuild, the cone's ring grown along its rulings and round its middle
/// parallel (`analytic_extended_sides`, `extended::grown`), cut by the flat's, closes it.
/// The flatted frustum again, with its faces.
#[test]
fn a_notch_across_a_flatted_frustum_s_edge_deleted_gives_the_flatted_frustum() {
    let (flatted, want) = flatted_frustum();
    close(vol(&flatted), want);
    let b = minus(&flatted, &block_at([2.0, 2.0, 3.0], [10.0, 10.0, 3.0]));
    let g = faces_in(&b, [2.0, 2.0, 3.0], [5.0, 5.0, 6.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, want);
    assert_eq!(done.body.faces().count(), flatted.faces().count());
}

/// The frustum of radius `rho = 5 - z / 10` over `0 <= z <= 10` with a flat parallel to its
/// axis, `x >= 3` cut away: the flat meets the cone in a hyperbola. Each section is the
/// circle less its segment past `x = 3`, `rho^2 acos(3 / rho) - 3 sqrt(rho^2 - 9)`, so the
/// volume is `10 (F(5) - F(4))` (by `z = 50 - 10 rho`), with
/// `F(r) = pi r^3 / 3 - r^3 / 3 acos(3 / r) + 2 r sqrt(r^2 - 9) - 9 ln(r + sqrt(r^2 - 9))`.
/// Also its volume.
fn hyperbola_flatted_frustum() -> (Brep, f64) {
    let cone = frustum_at([5.0, 4.0], 10.0);
    let cutter = block_at([3.0, -10.0, -1.0], [10.0, 20.0, 12.0]);
    let f = |r: f64| {
        let w = (r * r - 9.0).sqrt();
        PI * r * r * r / 3.0 - r * r * r / 3.0 * fmath::acos(3.0 / r) + 2.0 * r * w
            - 9.0 * fmath::ln(r + w)
    };
    (minus(&cone, &cutter), 10.0 * (f(5.0) - f(4.0)))
}

/// PF1918: as the flatted frustum's notch, with the flat parallel to the axis, so the flat
/// and the cone meet along a hyperbola. The rebuilt flat is checked to still bound a region
/// with its hyperbola edge read as the plane's exact conic segment (it was refused
/// `MixedLoops` once the plan built). The flatted frustum again, with its faces.
#[test]
fn a_notch_across_a_frustum_s_hyperbola_edge_deleted_gives_the_flatted_frustum() {
    let (flatted, want) = hyperbola_flatted_frustum();
    close(vol(&flatted), want);
    let b = minus(&flatted, &block_at([2.0, 2.5, 3.0], [10.0, 10.0, 3.0]));
    let g = faces_in(&b, [2.0, 2.5, 3.0], [5.0, 5.0, 6.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, want);
    assert_eq!(done.body.faces().count(), flatted.faces().count());
}

/// brep-bench `edit/ball-flat-deleted`: a ball of radius 5 with everything above `z = 3` cut
/// away. The flat deleted, its one neighbour, the ball's face round the whole turn, closes
/// over it with the rest of the sphere (the pin's extended-surface rebuild): the ball,
/// `4/3 pi 5^3`, one face.
#[test]
fn a_ball_s_flat_deleted_gives_the_ball() {
    let ball = scx_make::sphere(&frame_at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let b = minus(&ball, &block_at([-6.0, -6.0, 3.0], [12.0, 12.0, 6.0]));
    let g = faces_in(&b, [-4.0, -4.0, 3.0], [4.0, 4.0, 3.0]);
    assert_eq!(g.len(), 1);
    let done = healed(&b, &g, 4.0 / 3.0 * PI * 125.0);
    assert_eq!(done.body.faces().count(), 1);
}

/// The same ball cut below `z = -3`: the flat under it, the ball runs on down to its south
/// pole.
#[test]
fn a_ball_s_flat_below_deleted_gives_the_ball() {
    let ball = scx_make::sphere(&frame_at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let b = minus(&ball, &block_at([-6.0, -6.0, -9.0], [12.0, 12.0, 6.0]));
    let g = faces_in(&b, [-4.0, -4.0, -3.0], [4.0, 4.0, -3.0]);
    assert_eq!(g.len(), 1);
    let done = healed(&b, &g, 4.0 / 3.0 * PI * 125.0);
    assert_eq!(done.body.faces().count(), 1);
}

/// A small cap of the ball, below `z = -4.5`: the pin's band runs twice the flat's width
/// (`4 sqrt(4.75)`) up the meridian, short of the north pole (`5 acos(-0.9)` away), so it
/// keeps no piece that closes the gap; scx runs the sphere on to the pole all the same (the
/// one closure the surface has): the ball.
#[test]
fn a_small_cap_s_flat_deleted_gives_the_ball() {
    let ball = scx_make::sphere(&frame_at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let b = minus(&ball, &block_at([-6.0, -6.0, -4.5], [12.0, 12.0, 10.0]));
    let g = faces_in(&b, [-3.0, -3.0, -4.5], [3.0, 3.0, -4.5]);
    assert_eq!(g.len(), 1);
    let done = healed(&b, &g, 4.0 / 3.0 * PI * 125.0);
    assert_eq!(done.body.faces().count(), 1);
}

/// The plate `0..160 x 0..100 x 0..10` whose corner at `(160, 100)` is cut by the circle of
/// radius 32.5 about `(130, 67.5)`, a sketched bevel from `(160, bevel)` on the side to the
/// circle at 40 degrees standing for the corner between them (SolidCraft's
/// `deleting_a_sketched_chamfer_beside_a_round_corner_gives_the_sharp_corner`). Returns the
/// body and the bevel face.
fn bevelled_arc_corner_plate(bevel: f64) -> (Brep, FaceId) {
    let (c, r) = (p(130.0, 67.5), 32.5);
    let a = 40f64.to_radians();
    let (sin, cos) = fmath::sin_cos(a);
    let on = p(c.x + r * cos, c.y + r * sin);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(160.0, 0.0)),
        Segment::line(p(160.0, 0.0), p(160.0, bevel)),
        Segment::line(p(160.0, bevel), on),
        Segment::arc(c, on, p(130.0, 100.0), Sense::Forward),
        Segment::line(p(130.0, 100.0), p(0.0, 100.0)),
        Segment::line(p(0.0, 100.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &common::plain(),
        scx_make::Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let bevel = m.faces.walls[0][2];
    (m.body, bevel)
}

/// The plate with its sharp corner: the side `x = 160` meets the circle at `y = 80`, the
/// crossing on the circle's arc toward the corner (the other, at `y = 55`, is past the side's
/// far end of the arc). Area: the polygon to the chord plus the circular segment over it.
fn sharp_arc_corner_plate_volume() -> f64 {
    let (r, from) = (32.5_f64, fmath::atan(12.5 / 30.0));
    let turn = PI / 2.0 - from;
    let polygon = 160.0 * 100.0 - 0.5 * 30.0 * 20.0;
    10.0 * (polygon + 0.5 * r * r * (turn - fmath::sin(turn)))
}

/// PF1795: the bevel deleted gives the sharp corner. At `bevel = 65` the side's own line meets
/// the circle nearer its old end at `y = 55` (on the side's far, wrong arc), the circle's arc
/// at `y = 80`; the two must close on one section line.
#[test]
fn a_sketched_bevel_beside_a_round_corner_deleted_gives_the_sharp_corner() {
    for bevel in [70.0, 65.0] {
        let (b, f) = bevelled_arc_corner_plate(bevel);
        let done = healed(&b, &[f], sharp_arc_corner_plate_volume());
        assert_eq!(done.body.faces().count(), 7, "bevel {bevel}");
    }
}

/// PF1796: a shaft of radius `r` (`z = 0..40`) with a flat at `x = 8` whose top edge is
/// chamfered 1 mm (the plane `x + z = 47`): the chamfer borders the shaft's wall at both ends
/// of the flat, the wall's top rim running the long way round between them. Deleted, the flat
/// and the top meet again along their line and the flatted shaft is back (SolidCraft's
/// `deleting_a_chamfer_on_a_shaft_flat_gives_the_flatted_shaft`, radii 10 and 9.8).
#[test]
fn a_chamfer_on_a_shaft_flat_deleted_gives_the_flatted_shaft() {
    for r in [10.0, 9.8] {
        let shaft = cylinder_at([0.0; 3], r, 40.0);
        let flat = minus(&shaft, &block_at([8.0, -12.0, -1.0], [4.0, 24.0, 42.0]));
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let cut = Frame::new(
            Point3::new(8.0 - 10.0 * s, -12.0, 39.0 + 10.0 * s),
            Vec3::new(s, 0.0, s),
            Vec3::new(s, 0.0, -s),
        )
        .unwrap();
        let wedge = scx_make::block(
            &cut,
            [20.0, 24.0, 20.0].map(mm),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let b = minus(&flat, &wedge);
        let g: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                matches!(f.surface(), scx_surface::Surface::Plane(p)
                    if (p.frame().z().dot(Vec3::new(s, 0.0, s)).abs() - 1.0).abs() < 1e-9)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(g.len(), 1, "r {r}");
        let half = (r * r - 64.0_f64).sqrt();
        let segment = r * r * fmath::acos(8.0 / r) - 8.0 * half;
        let done = healed(&b, &g, 40.0 * (PI * r * r - segment));
        assert_eq!(done.body.faces().count(), 4, "r {r}");
    }
}

/// `b` with its face on the cylinder of radius `r` round the whole turn given as the
/// cylinder's exact NURBS form over the turn and `0 <= v <= h`, closed in `u` (its ends one
/// circle), its pcurves fitted. With `turn_in_v`, the form's parameters exchanged and its
/// height reversed (the same normal): closed in `v`, its seam along `u`.
fn with_nurbs_side(b: &Brep, h: f64, turn_in_v: bool) -> Brep {
    with_nurbs_side_from(b, h, turn_in_v, 0.0)
}

/// [`with_nurbs_side`] with the form's turn from `u0` (its seam at arc length `u0` round
/// from the cylinder's own).
fn with_nurbs_side_from(b: &Brep, h: f64, turn_in_v: bool, u0: f64) -> Brep {
    use scx_num::extent2d::Extent2d;
    use scx_surface::Surface;
    let f = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let Surface::Cylinder(c) = f.surface() else {
        unreachable!()
    };
    let period = 2.0 * PI * c.radius().mm();
    let over = Extent2d::from_bounds(u0, 0.0, u0 + period, h).unwrap();
    let mut form = c.to_nurbs(&over).unwrap();
    if turn_in_v {
        form = form.swapped().reversed(scx_nurbs_surface::ParamAxis::U);
    }
    let n = std::sync::Arc::new(form).with_smooth_periods();
    let id = f.id();
    let doc = doc();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut d = b.edit();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(n);
    d.write_pcurves_fitting(id, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// PF1239: the shaft's open keyway (`an_open_keyway_deleted_gives_the_shaft`) with the shaft's
/// side the cylinder's exact NURBS form, closed round the turn. Its four faces deleted, the
/// two neighbours are no lens's (the side is NURBS) and the pin's extended-surface rebuild
/// takes them: the side extended past its open sides, its closed turn left, the band beyond
/// the top's chain kept. The shaft, `pi 5^2 20`, three faces, as the pin builds it (pin
/// probe: volume 1570.796326795, three faces, valid).
#[test]
fn an_open_keyway_in_a_nurbs_shaft_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([-1.0, -10.0, 8.0], [2.0, 7.0, 20.0]));
    let b = with_nurbs_side(&b, 20.0, false);
    assert_eq!(class(&b), Class::Solid);
    let g = faces_in(&b, [-1.0, -5.0, 8.0], [1.0, -3.0, 20.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, PI * 25.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
    assert!(
        done.body
            .faces()
            .any(|f| matches!(f.surface(), scx_surface::Surface::Nurbs(_)))
    );
}

/// The same NURBS shaft's keyway open through the bottom (`z <= 12`): the band grows down,
/// past the side's lower end. The shaft again, as the pin builds it.
#[test]
fn a_keyway_open_below_in_a_nurbs_shaft_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([-1.0, -10.0, -1.0], [2.0, 7.0, 13.0]));
    let b = with_nurbs_side(&b, 20.0, false);
    let g = faces_in(&b, [-1.0, -5.0, 0.0], [1.0, -3.0, 12.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, PI * 25.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// The NURBS shaft's keyway open through the top with the side's form closed in `v` (its
/// parameters exchanged, the seam along `u`): the band runs along `u`, beyond the top's
/// chain, as the pin's `extended_sides` leaves the closed `v`. The shaft again.
#[test]
fn an_open_keyway_in_a_nurbs_shaft_turning_in_v_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([-1.0, -10.0, 8.0], [2.0, 7.0, 20.0]));
    let b = with_nurbs_side(&b, 20.0, true);
    assert_eq!(class(&b), Class::Solid);
    let g = faces_in(&b, [-1.0, -5.0, 8.0], [1.0, -3.0, 20.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, PI * 25.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// A barrel: the region under the ellipse arc `x = 5 cos phi`, `z = 10 + 50/3 sin phi` from
/// `(4, 0)` to `(4, 20)`, turned about `z`. Its side is the revolution of the ellipse arc (a
/// procedural surface), round the whole turn; its volume `pi int x^2 dz = 440 pi`.
fn barrel() -> Brep {
    turned(barrel_profile())
}

fn barrel_profile() -> Vec<Segment> {
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::Ellipse {
            centre: p(0.0, 10.0),
            major: scx_num::vector2d::Vec2::new(5.0, 0.0),
            ratio: 10.0 / 3.0,
            start: p(4.0, 0.0),
            end: p(4.0, 20.0),
            sense: Sense::Forward,
        },
        Segment::line(p(4.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    segs
}

/// A shaft with an open keyway. Its lid is a procedural offset of a
/// plane one unit lower. Refitting the offset over the extension needs
/// more than one evaluation, even before the rings can be cut.
#[test]
fn metered_extension_of_an_offset_lid() {
    use scx_surface::{Offset, Procedural, Surface};
    use std::sync::Arc;
    let shaft = cylinder_at([0.; 3], 5., 20.);
    let b = minus(&shaft, &block_at([-1., -10., 8.], [2., 7., 20.]));
    let g = faces_in(&b, [-1., -5., 8.], [1., -3., 20.]);
    assert_eq!(g.len(), 4);
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 20.).abs() < 1e-8))
        .unwrap();
    let uv = lid.record().uv_extent().unwrap();
    let shifted = lid
        .surface()
        .transformed(&scx_num::math::Affine::translation(-Vec3::Z))
        .unwrap()
        .0;
    let base = Surface::Nurbs(Arc::new(shifted.to_nurbs(&uv).unwrap()));
    let stop = Stop::new();
    let off = Offset::new(base, mm(1.), uv, 1e-5, &mut Budget::unlimited(), &stop).unwrap();
    let surface = Surface::Procedural(Arc::new(Procedural::new(off).unwrap()));
    let mut draft = b.edit();
    draft.face_mut(lid.id()).unwrap().surface = surface;
    let b = draft.finish(&doc()).map_err(|e| e.cause).unwrap().0;
    let mut short = Budget::new(1);
    let out = with_cx(|cx| cx.metered(&mut short, |cx| delete_faces(&b, &g, cx)));
    assert!(out.is_err());
    assert!(short.used() > short.limit(), "charged {}", short.used());
}

/// PF1239: a keyway open through the barrel's top (`-1 <= x <= 1, y <= -3, z >= 8`). Its four
/// faces deleted, the two neighbours (the procedural side round its whole turn and the top
/// disc) are no lens's: the pin's extended-surface rebuild extends the side (its generator
/// continued, its turn left) and keeps the band beyond the top's chain. The barrel, `440 pi`,
/// three faces (the pin's four: it keeps the side's seam split).
#[test]
fn an_open_keyway_in_a_barrel_deleted_gives_the_barrel() {
    let whole = barrel();
    close(vol(&whole), 440.0 * PI);
    assert!(
        whole
            .faces()
            .any(|f| matches!(f.surface(), scx_surface::Surface::Procedural(_)))
    );
    let b = minus(&whole, &block_at([-1.0, -10.0, 8.0], [2.0, 7.0, 20.0]));
    let g = faces_in(&b, [-1.0, -5.0, 8.0], [1.0, -3.0, 20.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, 440.0 * PI);
    assert_eq!(done.body.faces().count(), 3);
}

/// PF1239: the keyway open through the top of a barrel turned only over `-2.5 <= phi <= 2.5`
/// (its side a procedural face short of the whole turn, `5/(2 pi)` of the barrel's volume,
/// `1100`). The side's ring is its surface extended past every side by its own extension
/// (the generator continued, the turn widened), less the face: the pin's
/// `ext_surface_rebuild` on a procedural neighbour. The part barrel, five faces.
#[test]
fn an_open_keyway_in_a_part_barrel_deleted_gives_the_part_barrel() {
    let whole = turned_by(
        barrel_profile(),
        scx_make::Turn::Partial {
            from: -2.5,
            to: 2.5,
        },
    );
    close(vol(&whole), 1100.0);
    let b = minus(&whole, &block_at([-1.0, -10.0, 8.0], [2.0, 7.0, 20.0]));
    let g = faces_in(&b, [-1.0, -5.0, 8.0], [1.0, -3.0, 20.0]);
    assert_eq!(g.len(), 4);
    let done = healed(&b, &g, 1100.0);
    assert_eq!(done.body.faces().count(), 5);
}

/// PF1239: a keyway through the whole length of the NURBS shaft (`-1 <= x <= 1, y <= -3`), the
/// side's form seamed in the keyway (its turn from the keyway's middle, a quarter turn back).
/// Its three faces deleted, the side meets the gap on both its runs and fuses with nothing
/// (collapse refuses `NoMeet`); the pin's extended-surface rebuild extends it once round its
/// closed turn and the band across the keyway closes the gap. The shaft, `pi 5^2 20`, three
/// faces, as the pin builds it (pin probe: volume 1570.796326795, valid).
#[test]
fn a_keyway_through_a_nurbs_shaft_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([-1.0, -10.0, -1.0], [2.0, 7.0, 22.0]));
    let b = with_nurbs_side_from(&b, 20.0, false, -2.5 * PI);
    assert_eq!(class(&b), Class::Solid);
    let g = faces_in(&b, [-1.0, -5.0, 0.0], [1.0, -3.0, 20.0]);
    assert_eq!(g.len(), 3);
    let done = healed(&b, &g, PI * 25.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// PF1239: the keyway through the whole NURBS shaft with the side's form seamed inside the
/// side (its turn from `u0`, arc length round from `+x`), so the face crosses its surface's
/// seam with no seam edge. The ring (the side extended along `z`, less the face) has its seam
/// moved to the keyway's middle (with `u0` a quarter turn round or `-4 pi`, a knot of the form
/// whose move by the period rounds: PF1974, PF1975, PF1976).
/// The pin builds the shaft (its cylinder's NURBS form seamed at `+x`, pin probe: volume
/// 1570.796326795, three faces, valid). Main refused each `Unsupported Nurbs Imprint`.
#[test]
fn a_keyway_through_a_nurbs_shaft_seamed_in_the_side_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let cut = minus(&shaft, &block_at([-1.0, -10.0, -1.0], [2.0, 7.0, 22.0]));
    for u0 in [1.0, 3.0, 2.5 * PI, 4.0 * PI, -2.0 * PI, -4.0 * PI] {
        let b = with_nurbs_side_from(&cut, 20.0, false, u0);
        assert_eq!(class(&b), Class::Solid, "u0 {u0}");
        let g = faces_in(&b, [-1.0, -5.0, 0.0], [1.0, -3.0, 20.0]);
        assert_eq!(g.len(), 3, "u0 {u0}");
        let done = healed(&b, &g, PI * 25.0 * 20.0);
        assert_eq!(done.body.faces().count(), 3, "u0 {u0}");
    }
}

/// PF1977: the keyway through the whole NURBS shaft with the side's form seamed on the
/// cylinder's own seam (`u0 = 0`, a period either way), which the bottom and top arcs cross
/// inside: the form's pcurves are fitted within the aim (before, refused `Fit Missed`: a
/// warm foot held at the form's seam was taken for samples beside it). The shaft is a solid,
/// and its keyway deleted gives the shaft, as the pin builds it (the pin's form is seamed at
/// `+x` too: volume 1570.796326795, three faces).
#[test]
fn a_keyway_through_a_nurbs_shaft_seamed_on_its_own_seam_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let cut = minus(&shaft, &block_at([-1.0, -10.0, -1.0], [2.0, 7.0, 22.0]));
    for u0 in [0.0, -10.0 * PI, 10.0 * PI] {
        let b = with_nurbs_side_from(&cut, 20.0, false, u0);
        assert_eq!(class(&b), Class::Solid, "u0 {u0}");
        close(vol(&b), vol(&cut));
        let g = faces_in(&b, [-1.0, -5.0, 0.0], [1.0, -3.0, 20.0]);
        assert_eq!(g.len(), 3, "u0 {u0}");
        let done = healed(&b, &g, PI * 25.0 * 20.0);
        assert_eq!(done.body.faces().count(), 3, "u0 {u0}");
    }
}

/// The shaft of radius `r` (40 long) less the block past `x = d`: a flat along its length.
fn flatted_shaft(r: f64, d: f64) -> Brep {
    minus(
        &cylinder_at([0.0; 3], r, 40.0),
        &block_at([d, -r - 1.0, -1.0], [r + 3.0 - d, 2.0 * r + 2.0, 42.0]),
    )
}

/// SolidCraft's `deleting_a_chamfer_on_a_shaft_flat_gives_the_flatted_shaft` (`crates/
/// kernel-solidcore/src/delete_face.rs`, PF3018 batch B1), its bevel sketched (a block cut
/// off along the plane `x + z = d + 39` where SolidCraft chamfers the flat's top edge by 1):
/// deleting the bevel gives the flatted shaft back, its volume and faces, its top rim closing
/// the long way round past the flat's corners (its middle on the material's side of the
/// flat). At radius 9.8 the pin's rim form ran on another parameter than its circle.
#[test]
fn deleting_a_bevel_on_a_shaft_flat_gives_the_flatted_shaft() {
    for r in [10.0, 9.8] {
        let d = 0.8 * r;
        let flatted = flatted_shaft(r, d);
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let (n, along) = (Vec3::new(s, 0.0, s), Vec3::new(s, 0.0, -s));
        let mid = Point3::new(d - 0.5, -r - 1.0, 39.5);
        let at = mid - along * 10.0;
        let f = Frame::new(at, Vec3::new(0.0, 1.0, 0.0), n).unwrap();
        let wedge = scx_make::block(
            &f,
            [10.0, 20.0, 2.0 * r + 2.0].map(mm),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let bevelled = minus(&flatted, &wedge);
        assert_eq!(bevelled.faces().count(), flatted.faces().count() + 1, "{r}");
        let bevel = faces_in(&bevelled, [d - 1.0, -r, 39.0], [d, r, 40.0]);
        assert_eq!(bevel.len(), 1, "{r}: {bevel:?}");
        let back = healed(&bevelled, &bevel, vol(&flatted));
        assert_eq!(back.body.faces().count(), flatted.faces().count(), "{r}");
        let mut rims = 0;
        for e in back.body.edges() {
            if let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() {
                let m = curve.point(interval.mid());
                if (fmath::hypot(m.x, m.y) - r).abs() < 1e-6 && (m.z - 40.0).abs() < 1e-6 {
                    rims += 1;
                    assert!(m.x < d - 1e-6, "{r}: {m:?}");
                }
            }
        }
        assert!(rims > 0, "{r}: no top rim");
    }
}

/// SolidCraft's `two_flats_at_different_angles_on_one_cylinder_are_refused` (`crates/
/// kernel-solidcore/src/delete_face.rs`, PF3018 batch B1): the r 10 shaft flatted at `x = 8`
/// along its length, its side split at `z = 20`, and the upper half flatted deeper, at
/// `x = 6`: two cylinder faces, two flats whose rulings stand at different angles. The pin
/// refuses deleting both (the upper half cannot keep the lower half's seam ruling); scx
/// refuses it too, at the junction of the two halves' closings.
#[test]
fn two_flats_at_different_angles_on_one_cylinder_are_refused() {
    let flatted = flatted_shaft(10.0, 8.0);
    let side: Vec<FaceId> = flatted
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(side.len(), 1, "{side:?}");
    let plane = scx_surface::Surface::Plane(scx_surface::Plane::new(frame_at([0.0, 0.0, 20.0])));
    let split = with_cx(|cx| {
        scx_boolean::split_faces(&flatted, &side, &[scx_boolean::Tool::Surface(&plane)], cx)
    })
    .unwrap()
    .body;
    let both = minus(&split, &block_at([6.0, -11.0, 20.0], [7.0, 22.0, 21.0]));
    let halves = both
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .count();
    assert_eq!(halves, 2, "one face for each half of the shaft");
    let flats: Vec<FaceId> = both
        .faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Plane(p) => p.frame().z().x.abs() > 0.5,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(flats.len(), 2, "{flats:?}");
    // scx names the vertex where the two halves' closings meet (a junction it does not build).
    let err = delete(&both, &flats).expect_err("refused");
    assert!(
        matches!(err, LocalError::Unsupported(_)) && format!("{err:?}").contains("Junction"),
        "{err:?}"
    );
}
