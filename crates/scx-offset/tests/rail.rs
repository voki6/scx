// Written for solidcorex. Apache-2.0.
//! Replace a plane and its fillet together while translating the line of contact.
#![allow(clippy::unwrap_used, clippy::panic)]
use core::f64::consts::FRAC_PI_2;
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Document, EdgeId, EdgeShape, FaceId,
    op::{Cx, PlainCx},
};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    fmath,
    frame::{Frame, Sense},
    math::Affine,
    units::Length,
    vector2d::Point2,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::{Surface, blend::Section};

fn extrude(section: Vec<Segment>, cx: &mut Cx<'_>) -> Brep {
    let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
    let frame = Frame::new(P::new(-10., 0., 0.), V::X, V::Y).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(20.));
    scx_make::extrude(&region, &frame, span, cx).unwrap().body
}

// The re-entrant corner of an L has the same contact lines as the block, with
// the material on the other side. Mirror either specimen in Y with sign = -1.
fn rounded(sign: f64, inside: bool, cx: &mut Cx<'_>) -> Brep {
    let blank = if inside {
        let mut points = [
            (-20., -10.),
            (-10., -10.),
            (-10., 10.),
            (10., 10.),
            (10., 32.),
            (-20., 32.),
        ]
        .map(|(y, z)| Point2::new(sign * y, z));
        if sign < 0. {
            points.reverse();
        }
        let profile = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        extrude(profile, cx)
    } else {
        let fr = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
        scx_make::block(&fr, [Length::from_mm(20.); 3], cx)
            .unwrap()
            .body
    };
    let sharp = blank
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().y == -10. * sign && v.point().z == 10.)
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![sharp],
        size: Size::Radius(Length::from_mm(4.)),
        section: Section::Circle,
    };
    scx_blend::blend(&blank, &[ask], cx)
        .unwrap()
        .done
        .body
        .compact()
        .0
}

fn check_arcs(body: &Brep, radius: f64, angle: f64, cx: &mut Cx<'_>) {
    let check = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
    assert!(
        check.is_clean() && check.class == scx_check::Class::Solid,
        "{check:?}"
    );
    let mut count = 0;
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        {
            assert!((c.radius().mm() - radius).abs() < 1e-8);
            assert!(
                (interval.length() - angle).abs() < 1e-8,
                "{interval:?}, expected {angle}"
            );
            count += 1;
        }
    }
    assert_eq!(count, 2);
}

fn rail(body: &Brep, y: f64, z: f64) -> EdgeId {
    let edge = body
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.y - y).abs() < 1e-8 && (p.z - z).abs() < 1e-8
            })
        })
        .unwrap();
    assert!(((edge.start().point().x - edge.end().point().x).abs() - 20.).abs() < 1e-8);
    assert!(matches!(
        scx_bodyq::tangent_all_along(
            body,
            edge.id(),
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .unwrap(),
        scx_bodyq::Tangency::Tangent { .. }
    ));
    edge.id()
}

fn cylinder(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id()
}

fn sequence(initial: &Brep, sign: f64, steps: &[f64], cx: &mut Cx<'_>) {
    let plane = initial
        .faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            p.frame().z().as_vec().z.abs() > 0.99 && (p.frame().origin().z - 10.).abs() < 1e-6
        })
        .unwrap();
    let cyl = initial.face(cylinder(initial)).unwrap();
    let mut faces = [plane.id(), cyl.id()];
    let mut rails = [
        rail(initial, -6. * sign, 10.),
        rail(initial, -10. * sign, 6.),
    ];
    let mut body = initial.clone();
    for (i, &dz) in steps.iter().enumerate() {
        // Absolute targets from the starting geometry. The hinge stays at (10,10)
        // in section and the moving rail stays at y = -6 before reflection.
        let angle = fmath::atan(dz / 16.);
        let a = Affine::rotation(P::new(0., 10. * sign, 10.), V::X, -sign * angle).unwrap();
        let h = fmath::hypot(16., dz);
        let r = 4. / (1. + dz / h);
        let z = 10. + dz - r * 16. / h;
        let k = r / 4.;
        let m = Affine::from_axes(
            V::X * k,
            V::Y * k,
            V::Z * k,
            P::new(0., sign * (-10. + r + 6. * k), z - 6. * k),
        );
        let [lid, round] = faces;
        let mut wall = cyl.surface().transformed(&m).unwrap().0;
        if i > 0 {
            // The same support can also be supplied with its parameters reversed.
            wall = wall.reversed(ParamAxis::U).0;
        }
        let with = [
            (lid, plane.surface().transformed(&a).unwrap().0),
            (round, wall),
        ];
        let local = scx_local::replace_faces(&body, &with, cx)
            .unwrap_or_else(|e| panic!("sign={sign} dz={dz} step={i}: {e:?}"));
        let done = scx_offset::direct::replace_faces(&body, &with, cx)
            .unwrap_or_else(|e| panic!("sign={sign} dz={dz} step={i}: {e:?}"));
        assert!(local.body.same_content(&done.body));
        check_arcs(&done.body, r, FRAC_PI_2 + angle, cx);
        let contacts = [
            rail(&done.body, -6. * sign, 10. + dz),
            rail(&done.body, -10. * sign, z),
        ];
        for (old, new) in rails.into_iter().zip(contacts) {
            assert_eq!(local.changes.edges.kept(old), vec![new]);
            assert_eq!(done.changes.edges.kept(old), vec![new]);
        }
        let (next, map) = done.body.compact();
        rails = contacts.map(|id| map.edge(id).unwrap());
        faces = faces.map(|id| {
            let kept = done.changes.faces.kept(id);
            let [one] = kept.as_slice() else {
                panic!("expected one face for {id:?}")
            };
            map.face(*one).unwrap()
        });
        body = next;
    }
}

#[test]
fn translating_a_tangent_rail_preserves_the_short_arc() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for inside in [false, true] {
        for sign in [1., -1.] {
            let b = rounded(sign, inside, cx);
            for dz in [0.1, 1., 3., 5., 8., 10., 12., -3.] {
                sequence(&b, sign, &[dz], cx);
            }
            sequence(&b, sign, &[5., 12., -3., 0.], cx);
        }
    }
}

#[test]
fn replacing_a_sector_wall_keeps_its_major_arc() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let o = Point2::new(0., 0.);
    let a = Point2::new(5., 0.);
    let b = Point2::new(0., -5.);
    let body = extrude(
        vec![
            Segment::arc(o, a, b, Sense::Forward),
            Segment::line(b, o),
            Segment::line(o, a),
        ],
        cx,
    );
    let id = cylinder(&body);
    let scale = Affine::from_axes(V::X * 1.2, V::Y * 1.2, V::Z * 1.2, P::new(0., 0., 0.));
    let wall = body
        .face(id)
        .unwrap()
        .surface()
        .transformed(&scale)
        .unwrap()
        .0;
    let with = [(id, wall)];
    let local = scx_local::replace_faces(&body, &with, cx).unwrap();
    let done = scx_offset::direct::replace_faces(&body, &with, cx).unwrap();
    assert!(local.body.same_content(&done.body));
    check_arcs(&done.body, 6., 3. * FRAC_PI_2, cx);
}

#[test]
fn an_open_round_must_touch_both_walls_even_in_a_group() {
    use scx_offset::{BlendWhy, OffsetError, OffsetUnsupported, direct::replace_faces};

    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let body = rounded(1., false, cx);
    let round = body.face(cylinder(&body)).unwrap();
    let plane = |axis: V| {
        body.faces().find(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(axis) > 0.99)
    }).unwrap()
    };
    let top = plane(V::Z);
    let end = plane(V::X);
    let translate = |v| Affine::from_axes(V::X, V::Y, V::Z, P::ORIGIN + v);
    let turn = Affine::rotation(P::new(0., -6., 10.), V::Y, 0.05).unwrap();
    let request = |c: &Affine, lid: &Affine| {
        [
            (round.id(), round.surface().transformed(c).unwrap().0),
            (top.id(), top.surface().transformed(lid).unwrap().0),
            (
                end.id(),
                end.surface().transformed(&translate(V::X * 0.2)).unwrap().0,
            ),
        ]
    };
    for reverse in [false, true] {
        let mut good = request(&turn, &turn);
        if reverse {
            good.reverse();
        }
        let local = scx_local::replace_faces(&body, &good, cx).unwrap();
        let done = replace_faces(&body, &good, cx).unwrap();
        assert!(local.body.same_content(&done.body));
        let checked = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
        assert!(checked.is_clean() && checked.class == scx_check::Class::Solid);
        let f = done.body.face(cylinder(&done.body)).unwrap();
        let mut count = 0;
        for u in f.uses() {
            if matches!(
                scx_bodyq::tangent_all_along(
                    &done.body,
                    u.edge().id(),
                    scx_local::TANGENT_ANGLE,
                    &mut Budget::unlimited(),
                    &Stop::new()
                )
                .unwrap(),
                scx_bodyq::Tangency::Tangent { .. }
            ) {
                count += 1;
            }
        }
        assert_eq!(count, 2);

        // Both motions preserve the top contact. One changes the distance
        // to the fixed wall, the other tilts the axis into that wall.
        for motion in [
            translate(-V::Y * 0.03),
            Affine::rotation(P::new(-10., -6., 10.), V::Z, 0.001).unwrap(),
        ] {
            let mut bad = request(&motion, &translate(V::X * 0.));
            if reverse {
                bad.reverse();
            }
            assert!(matches!(replace_faces(&body, &bad, cx),
                Err(OffsetError::Unsupported(OffsetUnsupported::Blend{face,why:BlendWhy::Supports})) if face==round.id()));
        }
    }
}
