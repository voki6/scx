// Written for solidcorex. Apache-2.0.
//! Truth tests for [`scx_surfacing::law::law_extend`] (KC-23): the law extension of a sheet's
//! boundary edges, ported from the pin's SolidCraft kernel `surface_extend.rs` tests
//! (`a_law_extension_at_zero_is_the_natural_one`, `a_law_extension_on_a_plane_at_30_degrees`,
//! `a_law_extension_off_a_cylinder`, `law_extensions_refused`), and of
//! [`scx_surfacing::law::law_up_to`] (`a_law_extension_up_to_a_face`,
//! `a_law_extension_up_to_sketch_curves`, `a_law_extension_up_to_a_target_short_of_a_fold_or_far_out`,
//! `a_law_extension_up_to_a_target_short_of_its_corners_meeting`). Every expected
//! value is a closed form (a rectangle's area, a cylinder's or a cone frustum's lateral area).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_boolean::Tool;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::Plane;
use scx_surface::Surface;
use scx_surfacing::law::{LawError, LawRefusal, law_extend, law_up_to, law_up_to_body};
use scx_surfacing::ruled::{StripError, StripRefusal};
use scx_testkit::bodies::made::block;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose curve's middle is nearest `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let m = curve.point(0.5 * (interval.min() + interval.max()));
            Some((m.distance(q), e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The box of a body's vertices.
fn vertex_box(b: &Brep) -> (Point3, Point3) {
    let mut lo = p(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = p(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for vx in b.vertices() {
        let q = vx.point();
        lo = p(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = p(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    }
    (lo, hi)
}

fn polygon(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::Line {
                start: Point2::new(a.0, a.1),
                end: Point2::new(b.0, b.1),
            }
        })
        .collect()
}

/// The pin's `square()`: the sheet 0..10 x 0..10 in z = 0, its normal +z.
fn square() -> Brep {
    let d = Document::default();
    let r = Region::new(
        polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body
}

/// The pin's `cylinder_strip(pi/2)`: the quarter cylinder of radius 10 about z, from the x
/// axis to the y axis, heights 0..20 (area 100 pi).
fn quarter_cylinder() -> Brep {
    let d = Document::default();
    let arc = Segment::Arc {
        centre: Point2::new(0.0, 0.0),
        start: Point2::new(10.0, 0.0),
        end: Point2::new(0.0, 10.0),
        sense: Sense::Forward,
    };
    let profile = Polycurve::new(vec![arc], d.resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude_sheet(
            &profile,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(20.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

fn law(b: &Brep, edges: &[EdgeId], deg: f64, d: f64) -> Result<Brep, LawError> {
    with_cx(|cx| law_extend(b, edges, deg.to_radians(), d, cx)).map(|done| done.body)
}

/// Law at 0 degrees off the square's edge x = 10, 5 long: the natural extension's 15 x 10
/// (area 150, box 0..15 x 0..10 in z = 0), as the square and a 10 x 5 strip sewn along the
/// edge (two faces, 4 + 4 - 1 edges). At 30 degrees the strip leaves tilted 30 degrees toward
/// the square's normal (+z), its far edge at x = 10 + 5 cos 30, z = 5 sin 30 = 2.5, its area
/// still 10 x 5; at -30 degrees it tilts down to z = -2.5 (the pin's
/// `a_law_extension_at_zero_is_the_natural_one` and `a_law_extension_on_a_plane_at_30_degrees`).
#[test]
fn a_law_extension_off_a_plane() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let flat = law(&s, &e, 0.0, 5.0).unwrap();
    assert!(rel(area_of(&flat), 150.0) < 1e-9, "{}", area_of(&flat));
    assert_eq!((flat.faces().len(), flat.edges().len()), (2, 7));
    let (lo, hi) = vertex_box(&flat);
    assert!((lo - p(0.0, 0.0, 0.0)).length() < 1e-9 && (hi - p(15.0, 10.0, 0.0)).length() < 1e-9);
    assert_eq!(flat.edges().filter(|e| e.fins().len() == 2).count(), 1);
    for (deg, z) in [(30.0, 2.5), (-30.0, -2.5)] {
        let out = law(&s, &e, deg, 5.0).unwrap();
        assert!(rel(area_of(&out), 150.0) < 1e-9, "{deg}: {}", area_of(&out));
        let (lo, hi) = vertex_box(&out);
        let x = 10.0 + 5.0 * fmath::cos(30f64.to_radians());
        assert!(
            (hi.x - x).abs() < 1e-9 && (hi.y - 10.0).abs() < 1e-9,
            "{deg}: {hi:?}"
        );
        let far = if z > 0.0 { hi.z } else { lo.z };
        assert!((far - z).abs() < 1e-9, "{deg}: {lo:?} {hi:?}");
        assert_eq!(out.faces().len(), 2);
    }
}

/// The quarter cylinder (radius 10, heights 0..20, 100 pi), its top arc extended 5: at 0
/// degrees the cylinder continued, 10 pi/2 25 = 125 pi, up to z = 25 (the strip a piece of the same
/// cylinder, `Surface::Cylinder` about z, where the pin builds its ruled NURBS form);
/// at 30 degrees (toward the outward normal) a quarter of the cone frustum from radius 10 to
/// 12.5 with slant 5, pi/4 (10 + 12.5) 5 more, up to z = 20 + 5 cos 30. The straight side
/// x = 10 extended 5 at 0 degrees: a 20 x 5 plane, 100 pi + 100, down to y = -5 (the pin's
/// `a_law_extension_off_a_cylinder`; scx measures the exact areas, the pin meshes to 1e-3).
#[test]
fn a_law_extension_off_a_cylinder() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let up = law(&c, &top, 0.0, 5.0).unwrap();
    assert!(rel(area_of(&up), 125.0 * PI) < 1e-9, "{}", area_of(&up));
    assert!((vertex_box(&up).1.z - 25.0).abs() < 1e-9);
    assert_eq!(up.faces().len(), 2);
    for f in up.faces() {
        let Surface::Cylinder(cyl) = &f.record().surface else {
            panic!("a cylinder: {:?}", f.record().surface)
        };
        let (o, z) = (cyl.frame().origin(), Vec3::from(cyl.frame().z()));
        assert!((cyl.radius().mm() - 10.0).abs() < 1e-9);
        assert!(
            o.x.abs() < 1e-9
                && o.y.abs() < 1e-9
                && z.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12
        );
    }
    let cone = law(&c, &top, 30.0, 5.0).unwrap();
    let want = 100.0 * PI + FRAC_PI_4 * 22.5 * 5.0;
    assert!(
        rel(area_of(&cone), want) < 1e-9,
        "{} vs {want}",
        area_of(&cone)
    );
    let (_, hi) = vertex_box(&cone);
    assert!(
        (hi.z - (20.0 + 5.0 * fmath::cos(30f64.to_radians()))).abs() < 1e-9,
        "{hi:?}"
    );
    assert!(
        (hi.x - 12.5).abs() < 1e-9 && (hi.y - 12.5).abs() < 1e-9,
        "{hi:?}"
    );
    assert!(
        cone.faces()
            .any(|f| matches!(f.record().surface, Surface::Cone(_))),
        "the strip a cone"
    );
    let side = [edge_at(&c, p(10.0, 0.0, 10.0))];
    let flat = law(&c, &side, 0.0, 5.0).unwrap();
    assert!(
        rel(area_of(&flat), 100.0 * PI + 100.0) < 1e-9,
        "{}",
        area_of(&flat)
    );
    assert!((vertex_box(&flat).0.y + 5.0).abs() < 1e-9);
}

/// The pin's `law_extensions_refused` by a distance: angles at or past a right angle, or not
/// finite, are refused (89 degrees is taken); the cylinder's top leaning in 60 degrees folds
/// 15 long but not 5; a solid's edge lies between two faces; a hole's edge is not extended.
#[test]
fn law_extensions_refused() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    for deg in [90.01, -90.01, 120.0, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(
                law(&s, &e, deg, 5.0),
                Err(LawError::Refused(LawRefusal::Angle(_)))
            ),
            "{deg}"
        );
    }
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e9] {
        assert!(
            matches!(
                law(&s, &e, 0.0, d),
                Err(LawError::Refused(LawRefusal::Distance(_)))
            ),
            "{d}"
        );
    }
    assert!(law(&s, &e, 89.0, 5.0).is_ok());
    assert_eq!(
        law(&s, &[], 0.0, 5.0).unwrap_err(),
        LawError::Refused(LawRefusal::NoEdges)
    );
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    assert_eq!(
        law(&c, &top, -60.0, 15.0).unwrap_err(),
        LawError::Strip(StripError::Refused(StripRefusal::Folds { strip: 0 }))
    );
    assert!(law(&c, &top, -60.0, 5.0).is_ok());
    let solid = block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body;
    let edge = edge_at(&solid, p(10.0, 5.0, 10.0));
    assert_eq!(
        law(&solid, &[edge], 0.0, 1.0).unwrap_err(),
        LawError::Refused(LawRefusal::NotBoundary(edge))
    );
    let d = Document::default();
    let holed = Region::new(
        polygon(&[(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)]),
        vec![polygon(&[
            (7.0, 7.0),
            (7.0, 13.0),
            (13.0, 13.0),
            (13.0, 7.0),
        ])],
        d.resolution(),
    )
    .unwrap();
    let holed = with_cx(|cx| scx_make::sheet(&[holed], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let hole = edge_at(&holed, p(13.0, 10.0, 0.0));
    assert_eq!(
        law(&holed, &[hole], 0.0, 1.0).unwrap_err(),
        LawError::Refused(LawRefusal::HoleEdge(hole))
    );
}

/// The plane through `o` with normal `n`.
fn plane(o: Point3, n: Vec3) -> Surface {
    let hint = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Surface::Plane(Plane::new(Frame::new(o, n, hint).unwrap()))
}

fn up_to(b: &Brep, edges: &[EdgeId], deg: f64, tool: Tool<'_>) -> Result<Brep, LawError> {
    with_cx(|cx| law_up_to(b, edges, deg.to_radians(), tool, cx)).map(|done| done.body)
}

fn up_to_plane(b: &Brep, edges: &[EdgeId], deg: f64, o: Point3, n: Vec3) -> Result<Brep, LawError> {
    let s = plane(o, n);
    up_to(b, edges, deg, Tool::Surface(&s))
}

/// The pin's `a_law_extension_up_to_a_face`: the square's edge x = 10 up to the plane x = 17
/// at 0 degrees, 100 + 10 x 7 = 170; up to z = 2 at 30 degrees, rulings 4 long, 140, reaching
/// x = 10 + 4 cos 30; up to the face x = 13 of a box (its surface, the plane x = 13), 130;
/// the slanted plane x - 3z = 5 crosses the square too (along x = 5) but only the strip is
/// cut: at 30 degrees it meets it t = 5 / (1.5 - cos 30) out, 100 + 10 t, the square whole.
#[test]
fn a_law_extension_up_to_a_face() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let x = Vec3::new(1.0, 0.0, 0.0);
    let out = up_to_plane(&s, &e, 0.0, p(17.0, 0.0, 0.0), x).unwrap();
    assert!(rel(area_of(&out), 170.0) < 1e-9, "{}", area_of(&out));
    assert!((vertex_box(&out).1.x - 17.0).abs() < 1e-9);
    assert_eq!((out.faces().len(), out.edges().len()), (2, 7));
    let out = up_to_plane(&s, &e, 30.0, p(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    assert!(rel(area_of(&out), 140.0) < 1e-9, "{}", area_of(&out));
    let (_, hi) = vertex_box(&out);
    let reach = 10.0 + 4.0 * fmath::cos(30f64.to_radians());
    assert!(
        (hi.z - 2.0).abs() < 1e-9 && (hi.x - reach).abs() < 1e-9,
        "{hi:?}"
    );
    let wall = block(
        &Frame::new(p(13.0, -5.0, -5.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap(),
        [mm(7.0), mm(20.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let face = wall
        .faces()
        .find(|f| matches!(&f.record().surface, Surface::Plane(pl) if (pl.frame().origin().x - 13.0).abs() < 1e-12 && pl.frame().z().x.abs() > 0.5))
        .unwrap();
    let out = up_to(&s, &e, 0.0, Tool::Surface(&face.record().surface)).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    let out = up_to_plane(&s, &e, 30.0, p(5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, -3.0)).unwrap();
    let t = 5.0 / (1.5 - fmath::cos(30f64.to_radians()));
    assert!(
        rel(area_of(&out), 100.0 + 10.0 * t) < 1e-9,
        "{} vs {}",
        area_of(&out),
        100.0 + 10.0 * t
    );
    assert!(vertex_box(&out).0.x.abs() < 1e-9);
}

/// The pin's `a_law_extension_up_to_sketch_curves`: a sketch line at x = 17 on the square's
/// plane, cutting along the sketch's normal, is the sheet x = 17 it sweeps (built here, y -5..15,
/// z -20..20). At 0 degrees the strip runs to x = 17, 170; at 30 degrees it meets the sheet
/// 7 / cos 30 out along its rulings, 100 + 10 x 7 / cos 30, the square whole.
#[test]
fn a_law_extension_up_to_sketch_curves() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let d = Document::default();
    let r = Region::new(
        polygon(&[(-5.0, -20.0), (15.0, -20.0), (15.0, 20.0), (-5.0, 20.0)]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    // The frame's x is world y and its y world z: the sheet lies in x = 17.
    let at = Frame::new(
        p(17.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let swept = with_cx(|cx| scx_make::sheet(&[r], &at, cx)).unwrap().body;
    let facing = swept.faces().next().unwrap().id();
    let tool = Tool::Sheet {
        sheet: &swept,
        facing,
    };
    let out = up_to(&s, &e, 0.0, tool).unwrap();
    assert!(rel(area_of(&out), 170.0) < 1e-9, "{}", area_of(&out));
    let out = up_to(&s, &e, 30.0, tool).unwrap();
    let want = 100.0 + 10.0 * 7.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert_eq!(out.faces().len(), 2);
    assert!(vertex_box(&out).0.x.abs() < 1e-9);
    // Sketch curves over only half the edge (y -5..5) leave part of the strip they never
    // meet: refused as a miss.
    let r = Region::new(
        polygon(&[(-5.0, -20.0), (5.0, -20.0), (5.0, 20.0), (-5.0, 20.0)]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    let half = with_cx(|cx| scx_make::sheet(&[r], &at, cx)).unwrap().body;
    let facing = half.faces().next().unwrap().id();
    assert_eq!(
        up_to(
            &s,
            &e,
            0.0,
            Tool::Sheet {
                sheet: &half,
                facing
            }
        )
        .unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
}

/// The pin's `a_law_extension_up_to_a_target_short_of_a_fold_or_far_out`: the quarter
/// cylinder's top arc leaning 60 degrees in folds 10 / sin 60 = 11.547 out (its rulings meet on
/// the axis); up to z = 22 the rulings are 2 / cos 60 = 4 long, a quarter of the cone frustum
/// from radius 10 to 10 - 4 sin 60 with slant 4, pi/4 (20 - 2 sqrt 3) 4 more: pi (120 - 2 sqrt 3)
/// (scx's exact area; the pin meshes to 1e-3). Up to z = 26 (rulings 12 long, past the fold)
/// it is refused as a fold. Up to a whole slab z 22 to 22.2 over the whole arc (x, y -1 to 12,
/// SolidCraft's case at 22d4cd3e4c): its underside stops it, the same area. The square at 0
/// degrees up to x = 500 (far out, short of the long strip's 50 sizes): 10 x 500 = 5000. (The
/// slabs over only part of the arc, #31077: [`a_law_extension_up_to_part_of_a_slab_short_of_a_fold`].)
#[test]
fn a_law_extension_up_to_a_target_short_of_a_fold_or_far_out() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let z = Vec3::new(0.0, 0.0, 1.0);
    let out = up_to_plane(&c, &top, -60.0, p(0.0, 0.0, 22.0), z).unwrap();
    let want = PI * (120.0 - 2.0 * 3f64.sqrt());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!(
        (vertex_box(&out).1.z - 22.0).abs() < 1e-9,
        "{:?}",
        vertex_box(&out)
    );
    assert_eq!(
        up_to_plane(&c, &top, -60.0, p(0.0, 0.0, 26.0), z).unwrap_err(),
        LawError::Refused(LawRefusal::FoldsBefore)
    );
    let whole = cuboid(p(-1.0, -1.0, 22.0), [13.0, 13.0, 0.2]);
    let out = up_to_body(&c, &top, -60.0, &whole).unwrap();
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "whole slab: {} vs {want}",
        area_of(&out)
    );
    assert!(
        (vertex_box(&out).1.z - 22.0).abs() < 1e-9,
        "whole slab: {:?}",
        vertex_box(&out)
    );
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let out = up_to_plane(&s, &e, 0.0, p(500.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    assert!(rel(area_of(&out), 5000.0) < 1e-9, "{}", area_of(&out));
    assert!((vertex_box(&out).1.x - 500.0).abs() < 1e-9);
}

/// SolidCraft's `a_law_extension_up_to_a_target_short_of_a_fold_or_far_out` at 22d4cd3e4c
/// (`surface_extend.rs`, #31077), its slabs over part of the arc: the quarter cylinder's top
/// arc leaning 60 degrees in, up to a slab z 22 to 22.2 over x -1 to 3 only. The long strip
/// folds and each shorter one misses the slab in part; the underside's plane, extended, stops
/// the rest at a strip built short of the fold: the same area as up to the plane z = 22,
/// pi (120 - 2 sqrt 3). A slab z 26 to 26.2 over x -1 to 3 lies past the fold: refused as one.
///
/// The strip cut is the longest one the slab missed in part (the pin's choice), built so near
/// the fold that its far arc (radius 10 - L sin 60) is under the resolution and collapses: its
/// cone may move by up to the resolution's zone there. The area is held to that: the zone times
/// the kept strip's boundary, its two arcs (pi/2) (10 + 10 - 2 sqrt 3) and two rulings 4 long
/// (probed 12-19: 1.4e-6 off; the same strip trimmed at lengths short of the collapse is exact
/// to 1e-15). The pin gives 366.108322245, max z 22 (probed 12-19, pin #31350).
#[test]
fn a_law_extension_up_to_part_of_a_slab_short_of_a_fold() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let want = PI * (120.0 - 2.0 * 3f64.sqrt());
    let part = cuboid(p(-1.0, -1.0, 22.0), [4.0, 13.0, 0.2]);
    let out = up_to_body(&c, &top, -60.0, &part).unwrap();
    let zone = out.resolution().zone().mm();
    let rim = FRAC_PI_2 * (20.0 - 2.0 * 3f64.sqrt()) + 8.0;
    assert!(
        (area_of(&out) - want).abs() <= zone * rim,
        "{} vs {want}, within {}",
        area_of(&out),
        zone * rim
    );
    assert_eq!(out.faces().len(), 2);
    assert!(
        (vertex_box(&out).1.z - 22.0).abs() < 1e-9,
        "{:?}",
        vertex_box(&out)
    );
    let past = cuboid(p(-1.0, -1.0, 26.0), [4.0, 13.0, 0.2]);
    assert_eq!(
        up_to_body(&c, &top, -60.0, &past).unwrap_err(),
        LawError::Refused(LawRefusal::FoldsBefore)
    );
}

/// The pin's `a_law_extension_up_to_a_target_short_of_its_corners_meeting`: the square with
/// the notch [2, 10] x (4, 6) cut out, its three notch edges extended at 30 degrees into the
/// notch. A strip 1.5 long has its corners cut the short strip (on x = 2) away. Up to the
/// plane z = 0.5 the rulings are 1 long, short of that, so the long strip is shortened as a
/// folding one is and the target is reached: each strip loses c = cos 30 / 2 per mitred
/// corner, 84 + (8 + 2 + 8) - 4c = 102 - 2 cos 30. Up to z = 0.7 (rulings 1.4 long, past the
/// corners meeting) it is refused as a fold.
#[test]
fn a_law_extension_up_to_a_target_short_of_its_corners_meeting() {
    let d = Document::default();
    let r = Region::new(
        polygon(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (2.0, 4.0),
            (2.0, 6.0),
            (10.0, 6.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    let notched = with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let e = [p(6.0, 4.0, 0.0), p(2.0, 5.0, 0.0), p(6.0, 6.0, 0.0)].map(|q| edge_at(&notched, q));
    assert!(matches!(
        law(&notched, &e, 30.0, 1.5),
        Err(LawError::Strip(StripError::Refused(
            StripRefusal::CutAway { .. }
        )))
    ));
    let z = Vec3::new(0.0, 0.0, 1.0);
    let out = up_to_plane(&notched, &e, 30.0, p(0.0, 0.0, 0.5), z).unwrap();
    let want = 102.0 - 2.0 * fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!((vertex_box(&out).1.z - 0.5).abs() < 1e-9);
    assert_eq!(
        up_to_plane(&notched, &e, 30.0, p(0.0, 0.0, 0.7), z).unwrap_err(),
        LawError::Refused(LawRefusal::FoldsBefore)
    );
}

/// The pin's `law_extensions_refused` up to a target: a plane behind the edge, and one level
/// with the strip (never crossing it), are missed; a bad angle and no edges are refused before
/// any strip is built.
#[test]
fn law_extensions_up_to_refused() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let x = Vec3::new(1.0, 0.0, 0.0);
    assert_eq!(
        up_to_plane(&s, &e, 0.0, p(-5.0, 0.0, 0.0), x).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
    assert_eq!(
        up_to_plane(&s, &e, 0.0, p(0.0, 0.0, 3.0), Vec3::new(0.0, 0.0, 1.0)).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
    assert!(matches!(
        up_to_plane(&s, &e, 120.0, p(17.0, 0.0, 0.0), x),
        Err(LawError::Refused(LawRefusal::Angle(_)))
    ));
    assert_eq!(
        up_to_plane(&s, &[], 0.0, p(17.0, 0.0, 0.0), x).unwrap_err(),
        LawError::Refused(LawRefusal::NoEdges)
    );
}

/// Whether `b` records the pin's retry (`Owed::PinRetry`) on some entity.
fn retried(b: &Brep) -> bool {
    let kind = scx_brep::op::WarningKind::Sampled {
        owed: scx_num::cert::Owed::PinRetry,
    };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// The pin's length search (RD62) is recorded on the result only where it ran more than one
/// strip: the plane x = 17 cuts the first, 500 mm strip (no retry); up to z = 0.5 the notch's
/// long strip has its corners cut a strip away and shorter ones are built (the retry).
#[test]
fn a_law_extension_up_to_records_the_pins_length_search() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let out = up_to_plane(&s, &e, 0.0, p(17.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    assert!(!retried(&out));
    let d = Document::default();
    let r = Region::new(
        polygon(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (2.0, 4.0),
            (2.0, 6.0),
            (10.0, 6.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    let notched = with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let e = [p(6.0, 4.0, 0.0), p(2.0, 5.0, 0.0), p(6.0, 6.0, 0.0)].map(|q| edge_at(&notched, q));
    let out = up_to_plane(
        &notched,
        &e,
        30.0,
        p(0.0, 0.0, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    assert!(retried(&out));
}

fn up_to_body(b: &Brep, edges: &[EdgeId], deg: f64, target: &Brep) -> Result<Brep, LawError> {
    with_cx(|cx| law_up_to_body(b, edges, deg.to_radians(), target, cx)).map(|done| done.body)
}

/// A box from `lo` of sizes `size`.
fn cuboid(lo: Point3, size: [f64; 3]) -> Brep {
    let f = Frame::new(lo, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    block(&f, size.map(mm), &Document::default()).unwrap().body
}

/// Whether `b` records `owed` on some entity.
fn owes(b: &Brep, owed: scx_num::cert::Owed) -> bool {
    let kind = scx_brep::op::WarningKind::Sampled { owed };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// The pin's `a_law_extension_up_to_a_whole_body`: a box from x = 13 to 20 over the edge's
/// whole length, z -5 to 5. At 0 degrees the strip stops on the face x = 13, 130; at 30
/// degrees it rises 3 tan 30 by then, still on that face, 100 + 30 / cos 30. The square stays
/// whole. A box beside the strip (y 15 to 25) is met nowhere: missed (SolidCraft's case at
/// 22d4cd3e4c; a box over only half the edge is [`a_law_extension_up_to_half_a_body`]).
/// From the pin's `law_extensions_refused`: a box from x = 20, 100 + 10 x 10. The strip off
/// one straight edge of a plane runs one way, so the stop proves its sides and owes nothing.
#[test]
fn a_law_extension_up_to_a_whole_body() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let wall = cuboid(p(13.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &wall).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert!(!owes(&out, scx_num::cert::Owed::ExtensionSide));
    let out = up_to_body(&s, &e, 30.0, &wall).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert_eq!(out.faces().len(), 2);
    assert!(vertex_box(&out).0.x.abs() < 1e-9);
    let aside = cuboid(p(13.0, 15.0, -5.0), [7.0, 10.0, 10.0]);
    assert_eq!(
        up_to_body(&s, &e, 0.0, &aside).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
    let far = cuboid(p(20.0, -5.0, -5.0), [10.0, 20.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &far).unwrap();
    assert!(rel(area_of(&out), 200.0) < 1e-9, "{}", area_of(&out));
}

/// SolidCraft's `a_law_extension_up_to_a_whole_body` at 22d4cd3e4c (`surface_extend.rs`,
/// #31077): a box from x = 13 to 20 over only half the edge (y -5 to 5). The plane of the face
/// it meets first, x = 13, extended, stops the rest of the strip too: 100 + 10 x 3 = 130, two
/// faces.
#[test]
fn a_law_extension_up_to_half_a_body() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let half = cuboid(p(13.0, -5.0, -5.0), [7.0, 10.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &half).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert_eq!(out.faces().len(), 2);
    assert!((vertex_box(&out).1.x - 13.0).abs() < 1e-9);
    // At 30 degrees the strip rises 3 tan 30 by x = 13: 100 + 30 / cos 30 (pin 134.641016151).
    let out = up_to_body(&s, &e, 30.0, &half).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!((vertex_box(&out).1.x - 13.0).abs() < 1e-9);
    assert!((vertex_box(&out).1.z - 3.0 * fmath::tan(30f64.to_radians())).abs() < 1e-9);
    // A cube far smaller than the edge (y 2 to 3, z -1 to 1): its face x = 13, extended, stops
    // the whole strip, 130 (pin 130, two faces).
    let small = cuboid(p(13.0, 2.0, -1.0), [1.0, 1.0, 2.0]);
    let out = up_to_body(&s, &e, 0.0, &small).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "small: {}", area_of(&out));
    assert_eq!(out.faces().len(), 2);
}

/// A turning strip up to a body: the quarter cylinder's top arc continued at 0 degrees (the
/// cylinder up) stops under a slab from z = 23 covering the whole arc: 100 pi + 5 pi x 3 =
/// 115 pi. The strip runs off a curved edge, so the stop takes the pin's sampled side test
/// and the result owes it (`ExtensionSide`). A slab from z = 23 reaching only x <= 5 leaves
/// part of the strip that never meets it: its underside's plane z = 23, extended, stops the
/// rest (pin #31350, probed 12-19: 361.283155163 = 115 pi, max z 23), the same.
#[test]
fn a_turning_law_extension_up_to_a_whole_body() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let slab = cuboid(p(-1.0, -1.0, 23.0), [15.0, 15.0, 7.0]);
    let out = up_to_body(&c, &top, 0.0, &slab).unwrap();
    assert!(rel(area_of(&out), 115.0 * PI) < 1e-9, "{}", area_of(&out));
    assert!((vertex_box(&out).1.z - 23.0).abs() < 1e-9);
    assert!(owes(&out, scx_num::cert::Owed::ExtensionSide));
    let part = cuboid(p(-1.0, -1.0, 23.0), [6.0, 15.0, 7.0]);
    let out = up_to_body(&c, &top, 0.0, &part).unwrap();
    assert!(
        rel(area_of(&out), 115.0 * PI) < 1e-9,
        "part: {}",
        area_of(&out)
    );
    assert!(
        (vertex_box(&out).1.z - 23.0).abs() < 1e-9,
        "part: {:?}",
        vertex_box(&out)
    );
    assert_eq!(out.faces().len(), 2);
}

/// `b` with edge `e`'s line written as its degree-1 NURBS form over the same interval, as
/// recorded and imported bodies carry straight edges.
fn with_nurbs_line(b: &Brep, e: EdgeId) -> Brep {
    let mut d = b.edit();
    let edge = d.edge_mut(e).unwrap();
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        panic!("edge {e:?} has no curve");
    };
    let form = curve.nurbs_form(*interval).unwrap();
    edge.shape = EdgeShape::Curve {
        curve: scx_curve::Curve::Nurbs(form.curve),
        interval: *interval,
    };
    d.finish(&Document::default()).unwrap().0
}

/// The square's edge x = 10 as a degree-1 NURBS curve continues as the line edge does: the
/// strip stops on the box face x = 13 (130 at 0 degrees, 100 + 30 / cos 30 at 30 degrees). The
/// edge is proved straight from its control points, so the strip runs one way and the stop
/// proves its sides: nothing owes `ExtensionSide`.
#[test]
fn a_law_extension_off_a_straight_nurbs_edge_up_to_a_body_is_proved() {
    let s = square();
    let e = edge_at(&s, p(10.0, 5.0, 0.0));
    let s = with_nurbs_line(&s, e);
    let e = edge_at(&s, p(10.0, 5.0, 0.0));
    assert!(matches!(
        s.edge(e).unwrap().shape(),
        EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(_),
            ..
        }
    ));
    let wall = cuboid(p(13.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    let out = up_to_body(&s, &[e], 0.0, &wall).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert!(!owes(&out, scx_num::cert::Owed::ExtensionSide));
    let out = up_to_body(&s, &[e], 30.0, &wall).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!(!owes(&out, scx_num::cert::Owed::ExtensionSide));
}

/// A body `a` united with `b`.
fn united(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// A turning strip that runs on past a body's side: the quarter cylinder's top arc continued
/// up meets a slab from z = 30 over the whole arc, but also a bar through the strip at
/// z 22..24 (y 6..8, hung from the slab by a post outside the cylinder). The strip around the
/// bar's hole is kept, so above the hole it leads away from the cylinder across the cut: the
/// pin's sampled side test refuses it (`PartialShadow`), and the law extension says so.
#[test]
fn a_turning_law_extension_past_a_bodys_side_is_refused() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let slab = cuboid(p(-1.0, -1.0, 30.0), [15.0, 15.0, 5.0]);
    let post = cuboid(p(11.0, 6.0, 22.0), [1.0, 2.0, 9.0]);
    let bar = cuboid(p(0.0, 6.0, 22.0), [12.0, 2.0, 2.0]);
    let hook = united(&united(&slab, &post), &bar);
    let err = up_to_body(&c, &top, 0.0, &hook).unwrap_err();
    assert!(
        matches!(
            &err,
            LawError::Stop(scx_boolean::stop::StopError {
                cause: scx_boolean::stop::StopCause::PartialShadow(_),
                ..
            })
        ),
        "{err:?}"
    );
}

/// The law strip off the quarter cylinder's top arc at -60 degrees, `length` long, stopped by
/// `body` ([`scx_boolean::stop::stop_extension`]): seeded on the cylinder's face, its far edges
/// the strip's edges of one face use with neither end on the cylinder (z above 20).
fn stopped_strip(length: f64, body: &Brep) -> (Brep, scx_boolean::stop::Stop) {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let long = law(&c, &top, -60.0, length).unwrap();
    let seeds: Vec<_> = long
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(seeds.len(), 1);
    let far: Vec<EdgeId> = long
        .edges()
        .filter(|e| {
            e.fins().len() == 1
                && e.ends()
                    .iter()
                    .all(|&v| long.vertex(v).unwrap().point().z > 20.0 + 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(far.len(), 1);
    let stop =
        with_cx(|cx| scx_boolean::stop::stop_extension(&long, &c, &seeds, &far, None, body, cx))
            .unwrap();
    (long, stop)
}

/// SolidCraft's `a_law_extension_up_to_a_slab_over_part_of_the_arc` (PF5180): the length
/// search of a law extension up to a slab z 22 to 22.2 over x -1 to 3 bisects toward the fold
/// at 10 / sin 60 = 11.547 and builds its last strip 11.5469974 long, whose far arc has shrunk
/// to a radius of 10 - 11.5469974 sin 60 = 6.9e-6, under the resolution. The pin's stop reads
/// every strip of the search as never meeting the slab (the strip runs on past it at x > 3 to
/// its far end), so the search ends missed and the slab's underside, extended, stops the
/// strip. scx's stop says the same ([`Stop::Clear`](scx_boolean::stop::Stop::Clear)) at
/// that length and at a strip well short of the fold (6 long, far radius 4.8), never a partial
/// shadow. A slab over the whole arc stops both at its underside, z = 22.
#[test]
fn a_law_strip_just_short_of_its_fold_never_meets_a_slab_over_part_of_the_arc() {
    use scx_boolean::stop::Stop;
    let part = cuboid(p(-1.0, -1.0, 22.0), [4.0, 13.0, 0.2]);
    let whole = cuboid(p(-1.0, -1.0, 22.0), [13.0, 13.0, 0.2]);
    for length in [6.0, 11.546_997_399_455_748] {
        let (long, stop) = stopped_strip(length, &part);
        assert!(matches!(stop, Stop::Clear { .. }), "{length}: {stop:?}");
        let top = vertex_box(&long).1.z;
        assert!(
            (top - (20.0 + length / 2.0)).abs() < 1e-9,
            "{length}: {top}"
        );
        let (_, stop) = stopped_strip(length, &whole);
        let Stop::Stopped(cut) = stop else {
            panic!("{length}: {stop:?}")
        };
        let top = vertex_box(&cut.body).1.z;
        assert!((top - 22.0).abs() < 1e-9, "{length}: {top}");
    }
}

/// The comb of the two-stopping-face cases: the boxes x 13..20, y 0..3 and
/// `second`, bridged above the strip (z 4..7, x from `bridge_x` to 20, y 0..9), all z -5..5.
fn comb(second: Point3, bridge_x: f64) -> Brep {
    let a = cuboid(p(13.0, 0.0, -5.0), [7.0, 3.0, 10.0]);
    let b = cuboid(second, [20.0 - second.x, 3.0, 10.0]);
    let bridge = cuboid(p(bridge_x, 0.0, 4.0), [20.0 - bridge_x, 9.0, 3.0]);
    united(&united(&a, &b), &bridge)
}

/// Two faces of a body met first, a law extension past it: the square's edge x = 10 at 0
/// degrees meets the face x = 13 over y 0..3 and a second face over y 6..9; between them and
/// past y 9 it runs on under the bridge. With the second face in the same plane x = 13, the
/// first face's surface, extended, cuts the strip at x = 13 and the second's no longer
/// crosses it (a tool that cuts nothing is passed over where there are several): 100 + 10 x 3
/// = 130, two faces (pin 130, probed 12-19). With the second face set back at x = 16, the
/// plane x = 13 stops the strip short of it: the cut does not end where the strip meets that
/// face, refused [`LawRefusal::StopsOff`] at 0 and 30 degrees (the pin refuses both, its
/// `ends_on`, probed 12-19).
#[test]
fn a_law_extension_up_to_two_faces_of_a_body_met_first() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let level = comb(p(13.0, 6.0, -5.0), 13.0);
    let out = up_to_body(&s, &e, 0.0, &level).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert_eq!(out.faces().len(), 2);
    assert!((vertex_box(&out).1.x - 13.0).abs() < 1e-9);
    let set_back = comb(p(16.0, 6.0, -5.0), 16.0);
    for deg in [0.0, 30.0] {
        assert_eq!(
            up_to_body(&s, &e, deg, &set_back).unwrap_err(),
            LawError::Refused(LawRefusal::StopsOff),
            "{deg}"
        );
    }
}

/// A trace that sets the stop flag when it sees the phase `name` the `at`-th time.
struct StopAt<'a> {
    stop: &'a Stop,
    name: &'static str,
    at: usize,
    seen: std::sync::atomic::AtomicUsize,
}

impl scx_brep::op::Trace for StopAt<'_> {
    fn event(&self, event: scx_brep::op::Event) {
        if let scx_brep::op::Event::Phase(n) = event
            && n == self.name
            && self.seen.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1 == self.at
        {
            self.stop.set();
        }
    }
}

/// [`up_to_body`] with the caller stopping it at the `at`-th phase `name`.
fn up_to_body_stopped(
    b: &Brep,
    edges: &[EdgeId],
    deg: f64,
    target: &Brep,
    name: &'static str,
    at: usize,
) -> Result<Brep, LawError> {
    let d = Document::default();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let trace = StopAt {
        stop: &stop,
        name,
        at,
        seen: std::sync::atomic::AtomicUsize::new(0),
    };
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &trace);
    law_up_to_body(b, edges, deg.to_radians(), target, &mut cx).map(|done| done.body)
}

/// A law extension up to a body the caller stops is told as stopped, never as a fold or a
/// miss: the box over half the square's edge (the strip the box misses in part, then rebuilt
/// to be cut by its face's plane), stopped as the rebuild starts and right after the strip the
/// box missed; the quarter cylinder's arc at -60 degrees up to the slab over part of it (a
/// long strip that folds, shorter ones the slab misses, lengthened again between them),
/// stopped right after the first strip the slab missed, so the next length is never built.
/// Unstopped, both build ([`a_law_extension_up_to_half_a_body`],
/// [`a_law_extension_up_to_part_of_a_slab_short_of_a_fold`]).
#[test]
fn a_law_extension_up_to_a_body_stopped_is_told_as_stopped() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let half = cuboid(p(13.0, -5.0, -5.0), [7.0, 10.0, 10.0]);
    for (name, at) in [("law.past_the_body", 1), ("law.missed", 1)] {
        let err = up_to_body_stopped(&s, &e, 0.0, &half, name, at).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Cancelled, "{name}: {err:?}");
    }
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let part = cuboid(p(-1.0, -1.0, 22.0), [4.0, 13.0, 0.2]);
    let err = up_to_body_stopped(&c, &top, -60.0, &part, "law.missed", 1).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Cancelled, "{err:?}");
}

/// #31971: a law extension at a right angle stands square to the surface, along its normal:
/// off the square's edge x = 10, 5 long at 90 degrees, the strip is the plane x = 10 from
/// z = 0 to 5 (at -90 degrees, to -5), area 100 + 50 (the pin's app test
/// `extend_perpendicular_stands_square_to_the_surface`).
#[test]
fn a_law_extension_at_a_right_angle_stands_along_the_normal() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    for (deg, z) in [(90.0, 5.0), (-90.0, -5.0)] {
        let out = law(&s, &e, deg, 5.0).unwrap();
        assert!(rel(area_of(&out), 150.0) < 1e-9, "{deg}: {}", area_of(&out));
        assert_eq!(out.faces().len(), 2, "{deg}");
        let (lo, hi) = vertex_box(&out);
        assert!(
            (hi.x - 10.0).abs() < 1e-9 && lo.x.abs() < 1e-9,
            "{deg}: {lo:?} {hi:?}"
        );
        let far = if z > 0.0 { hi.z } else { lo.z };
        assert!((far - z).abs() < 1e-9, "{deg}: {lo:?} {hi:?}");
    }
}
