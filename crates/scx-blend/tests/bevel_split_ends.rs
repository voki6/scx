// Written for solidcorex. Apache-2.0.
//! The pin's `calc_rail_limited_fillet_pair` and `split_end_rail` (`fillet_geom/p5.rs`, #19144):
//! two rounds that share no support at a bevel, each support bending a little there, so each
//! pair of side rails reaches the bend apart and both ends of the two rounds' seam split.
//!
//! The pin's `rounds_follow_a_three_degree_crease_in_both_supports` (`wr697_ball_corner.rs`):
//! a 20 x 20 x 20 box at `x` 0..20, `y` -10..10, `z` 0..20, cut to
//! `x <= 20 - m max(|y| - 1/2, 0)` and `z >= m max(|y| - 1/2, 0)`, `m = tan a`; the three
//! edges on `x + z = 20` rounded together.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn polygon(frame: &Frame, pts: &[Point2], lo: f64, hi: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

/// The pin's part at bend `deg` degrees.
fn part(deg: f64) -> Brep {
    let m = scx_num::fmath::tan(deg.to_radians());
    let p = Point2::new;
    let k = 9.5 * m;
    // in plan (x, y), z from 0 to 20: the side wall bent at y = +-1/2
    let plan = polygon(
        &Frame::WORLD,
        &[
            p(0.0, -10.0),
            p(20.0 - k, -10.0),
            p(20.0, -0.5),
            p(20.0, 0.5),
            p(20.0 - k, 10.0),
            p(0.0, 10.0),
        ],
        0.0,
        20.0,
    );
    // across (z, y), x from -5 to 25: the bottom bent at y = +-1/2
    let side = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let across = polygon(
        &side,
        &[
            p(k, -10.0),
            p(0.0, -0.5),
            p(0.0, 0.5),
            p(k, 10.0),
            p(20.0, 10.0),
            p(20.0, -10.0),
        ],
        -25.0,
        5.0,
    );
    with_cx(|cx| {
        boolean_with(
            &plan,
            &across,
            BooleanOp::Intersect,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
        .unwrap()
        .body
    })
}

/// The edge whose middle is nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let off = |e: &Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap()
        .id()
}

fn rounded(body: &Brep, deg: f64, r: f64, reverse: bool) -> Result<Blended, InsertError> {
    let z = scx_num::fmath::tan(deg.to_radians()) * 4.5;
    let mut at = [[20.0 - z, -5.0, z], [20.0, 0.0, 0.0], [20.0 - z, 5.0, z]];
    if reverse {
        at.reverse();
    }
    let asks = [BlendAsk {
        edges: at.iter().map(|p| edge_at(body, *p)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| blend(body, &asks, cx))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Whether `body` has a vertex within `tol` of `p`.
fn has_vertex(body: &Brep, p: Point3, tol: f64) -> bool {
    body.vertices().any(|v| (v.point() - p).length() <= tol)
}

/// The pin's `rounds_follow_a_three_degree_crease_in_both_supports`, in both selection orders:
/// a sound solid of the pin's 13 faces, 33 edges and 22 vertices, with the four rail/round
/// crossings at the pin's closed form. Put `d = 1 - cos a` and `u = m (y - 1/2)` at the
/// positive bend: the inclined wall's rail is `(20 - u, 1/2 + u/m, r cos a + u)`, which meets
/// the flat round's cylinder `(x - (20 - r))^2 + (z - r)^2 = r^2` where
/// `2 u^2 - 2 r (1 + d) u + r^2 d^2 = 0`, its near root `u = r d^2 / (1 + d + sqrt(1 + 2d - d^2))`;
/// the bottom's rail ends at `(20 - r cos a - u, 1/2 + u/m, u)`; the other bend mirrors it in
/// `y`. The flat round is the deeper on both sides: its rails run on to the creases, at
/// `(20, +-1/2, r)` and `(20 - r, +-1/2, 0)`, and it is cut by the inclined faces from there.
/// The volume is the pin's, probed on the same part at 303f928276, to 1e-11.
#[test]
fn rounds_follow_a_three_degree_crease_in_both_supports() {
    let r = 2.0;
    let body = part(3.0);
    let m = scx_num::fmath::tan(3.0_f64.to_radians());
    let cos = scx_num::fmath::cos(3.0_f64.to_radians());
    let d = 1.0 - cos;
    let u = r * d * d / (1.0 + d + (1.0 + 2.0 * d - d * d).sqrt());
    for reverse in [false, true] {
        let out = rounded(&body, 3.0, r, reverse).unwrap().done.body;
        let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "reverse {reverse}");
        assert_eq!(
            (
                out.faces().len(),
                out.edges().count(),
                out.vertices().count()
            ),
            (13, 33, 22),
            "reverse {reverse}"
        );
        for side in [-1.0, 1.0] {
            let y = side * (0.5 + u / m);
            for want in [
                Point3::new(20.0 - u, y, r * cos + u),
                Point3::new(20.0 - r * cos - u, y, u),
                Point3::new(20.0, side * 0.5, r),
                Point3::new(20.0 - r, side * 0.5, 0.0),
            ] {
                assert!(
                    has_vertex(&out, want, 1e-9),
                    "reverse {reverse}: no vertex at {want:?}"
                );
            }
        }
        let (v, pin) = (vol(&out), 7_795.268_961_387_674);
        assert!(
            (v - pin).abs() <= 1e-11 * pin,
            "reverse {reverse}: {v} against the pin's {pin}"
        );
    }
}

/// The crossed cliff under an explicit setback corner (row `PF5890`, Brett D85; t2 1218zzIO):
/// the bottom chain of [`rounds_follow_a_three_degree_crease_in_both_supports`] joins at each
/// crease where both supports bend, so its rounds share no support and Auto cuts them on a
/// mitre (the pin's bevel N x 2 corner, #19144). No mitre was asked and the setback corner
/// does not lay one out, so the explicit style refuses by name (`setback_unsupported`,
/// `crossed_cliff`), blend-wide at either crease and picked at the crease it names; Auto
/// keeps its truth, 13 faces at the pin's volume.
#[test]
fn an_explicit_setback_refuses_the_crossed_cliff() {
    use scx_blend::{BlendOptions, CornerAt, CornerChoice, FillError, SetbackStyleWhy, blend_with};
    let (r, deg) = (2.0, 3.0);
    let body = part(deg);
    let auto = rounded(&body, deg, r, false).unwrap().done.body;
    assert_eq!(auto.faces().len(), 13);
    let pin = 7_795.268_961_387_674;
    assert!((vol(&auto) - pin).abs() <= 1e-11 * pin);
    let z = scx_num::fmath::tan(deg.to_radians()) * 4.5;
    let asks = [BlendAsk {
        edges: [[20.0 - z, -5.0, z], [20.0, 0.0, 0.0], [20.0 - z, 5.0, z]]
            .iter()
            .map(|p| edge_at(&body, *p))
            .collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let creases = [Point3::new(20.0, -0.5, 0.0), Point3::new(20.0, 0.5, 0.0)];
    let refused = |opts: &BlendOptions| match with_cx(|cx| blend_with(&body, &asks, opts, cx)) {
        Err(
            e @ InsertError::Fill {
                vertex,
                cause: FillError::Setback { why, .. },
            },
        ) => {
            assert_eq!(why, SetbackStyleWhy::CrossedCliff, "{e}");
            assert!(e.to_string().contains("try Auto"), "{e}");
            body.vertex(vertex).unwrap().point()
        }
        other => panic!("{opts:?}: {other:?}"),
    };
    let at = refused(&BlendOptions {
        corner: CornerChoice::Setback,
        ..BlendOptions::default()
    });
    assert!(creases.iter().any(|c| (at - *c).length() < 1e-9), "{at:?}");
    for c in creases {
        let v = body
            .vertices()
            .find(|v| (v.point() - c).length() < 1e-9)
            .unwrap()
            .id();
        let at = refused(&BlendOptions {
            corner_at: vec![CornerAt {
                vertex: v,
                corner: CornerChoice::Setback,
            }],
            ..BlendOptions::default()
        });
        assert!((at - c).length() < 1e-9, "{at:?} against {c:?}");
    }
}

/// Other bends and radii: each a sound solid at the pin's volume (probed on the same part at
/// 303f928276, 13 faces each) to 1e-11.
#[test]
fn bevels_of_other_bends_and_radii_are_the_pins() {
    for (deg, r, pin) in [
        (3.0, 0.5, 7_811.308_512_784_956),
        (3.0, 1.0, 7_808.100_607_302_572),
        (3.0, 3.0, 7_773.882_834_607_685),
        (1.0, 2.0, 7_919.999_822_052_021),
        (5.0, 2.0, 7_671.536_870_093_989),
    ] {
        let out = rounded(&part(deg), deg, r, false).unwrap().done.body;
        let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{deg} {r}");
        assert_eq!(out.faces().len(), 13, "{deg} {r}");
        let v = vol(&out);
        assert!(
            (v - pin).abs() <= 1e-11 * pin,
            "{deg} {r}: {v} against the pin's {pin}"
        );
    }
}
