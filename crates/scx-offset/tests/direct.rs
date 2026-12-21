// Written for solidcorex. Apache-2.0.
//! Direct edits through topology events. All samples start on the same input.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Changes, Document, EdgeId, FaceId, Origin,
    op::{Cx, PlainCx, Scratch},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_offset::direct;
use scx_surface::{Surface, blend::Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}
fn cube(cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&frame(-10., -10., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body
}
fn bore(b: &Brep, x: f64, cx: &mut Cx<'_>) -> Brep {
    let cyl = scx_make::cylinder(&frame(x, 0., -20.), mm(3.), mm(40.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(b, &cyl, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}
fn wall(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id()
}
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            p.frame().z().as_vec().z.abs() > 0.99999 && (p.frame().origin().z - 10.).abs() < 1e-8
        })
        .unwrap()
        .id()
}
fn valid(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
/// A direct edit has one input. No temporary tool is visible to the caller.
fn no_tool(changes: &Changes) {
    for os in changes
        .faces
        .created
        .iter()
        .map(|(_, os)| os)
        .chain(changes.edges.created.iter().map(|(_, os)| os))
        .chain(changes.vertices.created.iter().map(|(_, os)| os))
    {
        assert!(
            !os.iter().any(|o| matches!(o, Origin::Operand(..))),
            "{os:?}"
        );
    }
    assert!(changes.faces.coincident.is_empty());
    assert!(changes.edges.coincident.is_empty());
    assert!(changes.vertices.coincident.is_empty());
}
fn check_hole(replace: bool) {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let block = cube(cx);
    let b = bore(&block, 0., cx);
    let c = wall(&b);
    let before = scx_record::encode(&b).unwrap();
    for x in [4., 6.99, 7., 7.01, 8., 11., 13., 14.] {
        let v = Vec3::X * x;
        let s = b
            .face(c)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(v))
            .unwrap()
            .0;
        let moved = if replace {
            direct::replace_faces(&b, &[(c, s)], cx).map(|d| (d.body, d.changes))
        } else {
            direct::move_faces(&b, &[c], Motion::Translate(v), cx).map(|d| (d.body, d.changes))
        };
        if x == 7. {
            assert!(moved.is_err(), "a line of zero wall thickness");
            continue;
        }
        let (out, changes) = moved.unwrap_or_else(|e| panic!("x={x}: {e:?}"));
        no_tool(&changes);
        let want = bore(&block, x, cx);
        assert_eq!(out.faces().len(), want.faces().len());
        assert!((valid(&out, cx) - valid(&want, cx)).abs() < 1e-7);
        if x < 7. {
            assert_eq!(wall(&out), c);
        }
        if x >= 13. {
            assert!(changes.faces.kept(c).is_empty());
        } else {
            let id = wall(&out);
            assert!(changes.faces.kept(c).contains(&id));
            let Surface::Cylinder(q) = out.face(id).unwrap().surface() else {
                panic!()
            };
            assert!((q.radius().mm() - 3.).abs() < 1e-8 && (q.frame().origin().x - x).abs() < 1e-8);
        }
        assert_eq!(scx_record::encode(&b).unwrap(), before);
    }
}
#[test]
fn the_wall_of_a_subtracted_bore_can_leave_the_stock() {
    check_hole(false);
}
#[test]
fn a_replacement_keeps_the_cylinder_seam_and_follows_the_wall() {
    check_hole(true);
}

#[test]
fn a_plane_pivoted_at_the_far_edge_leaves_a_wedge() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    for dy in [-1., 1.] {
        for dz in [19.99_f64, 20., 20.01, 25.] {
            let pivot = Point3::new(0., dy * 10., 10.);
            let m = Affine::rotation(pivot, Vec3::X, dy * scx_num::fmath::atan2(dz, 20.)).unwrap();
            let s = b.face(lid).unwrap().surface().transformed(&m).unwrap().0;
            let out = direct::replace_faces(&b, &[(lid, s.clone())], cx).unwrap();
            no_tool(&out.changes);
            let want = if dz < 20. {
                400. * (20. - dz * 0.5)
            } else {
                80000. / dz
            };
            assert_eq!(out.body.faces().len(), if dz < 20. { 6 } else { 5 });
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
            assert!(
                out.changes
                    .faces
                    .kept(lid)
                    .iter()
                    .any(
                        |&id| out.body.face(id).is_some_and(|f| scx_surface::same_surface(
                            f.surface(),
                            &s,
                            &out.body.bounding_box().unwrap(),
                            d.resolution()
                        ))
                    )
            );
        }
    }
}
fn check_tilt(count: usize) {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let blank = cube(cx);
    let lid = top(&blank);
    let b = if count == 0 {
        blank
    } else {
        let edges: Vec<EdgeId> = blank
            .face(lid)
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                count == 4
                    || [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point().y + 10.).abs() < 1e-8)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), count);
        scx_blend::blend(
            &blank,
            &[BlendAsk {
                edges,
                size: Size::Radius(mm(2.)),
                section: Section::Circle,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let point = Point3::new(0., if count == 1 { 1. } else { 0. }, 10.);
    for dir in [Vec3::X, Vec3::Y, Vec3::X + Vec3::Y] {
        let axis = dir.normalized().unwrap();
        for deg in [1_f64, 10., -10., 25., 52., 55., 57., 70., -70.] {
            if count != 0 && deg.abs() > 25. {
                continue;
            }
            let angle = deg.to_radians();
            let turn = Affine::rotation(point, dir, angle).unwrap();
            let shift = turn.apply(Point3::ORIGIN) - Point3::ORIGIN;
            let expected = b.face(lid).unwrap().surface().transformed(&turn).unwrap().0;
            for motion in [
                Motion::Rotate { point, axis, angle },
                Motion::TurnThenShift {
                    point: Point3::ORIGIN,
                    axis,
                    angle,
                    shift,
                },
            ] {
                let a = direct::move_faces(&b, &[lid], motion, cx)
                    .unwrap_or_else(|e| panic!("{dir:?} {deg} {e:?}"));
                let v = valid(&a.body, cx);
                let ids = a.changes.faces.kept(lid);
                assert!(ids.iter().any(|&id| a.body.face(id).is_some_and(|f| {
                    scx_surface::same_surface(
                        f.surface(),
                        &expected,
                        &a.body.bounding_box().unwrap(),
                        d.resolution(),
                    )
                })));
                if count == 0 {
                    let k = scx_num::fmath::tan(angle).abs();
                    let h = 20.;
                    let u = 10. * k * axis.as_vec().x.abs();
                    let w = 10. * k * axis.as_vec().y.abs();
                    let over = (u + w - h).max(0.);
                    let added = if u * w == 0. {
                        100. * over * over / (u + w)
                    } else {
                        400. * over * over * over / (24. * u * w)
                    };
                    assert!((v - 8000. - added).abs() < 1e-6, "{v} {added}");
                    if over > 0. {
                        assert!(a.body.vertices().any(|x| x.point().z > 10.));
                    }
                }
                let mut rounds = 0;
                for f in a.body.faces() {
                    if let Surface::Cylinder(c) = f.surface() {
                        rounds += 1;
                        assert!((c.radius().mm() - 2.).abs() < 1e-8);
                        let mut contacts = 0;
                        for u in f.uses() {
                            let e = u.edge();
                            if e.fins().any(|fin| {
                                matches!(
                                    a.body.face(fin.face).map(scx_brep::Face::surface),
                                    Some(Surface::Plane(_))
                                )
                            }) && matches!(
                                scx_bodyq::tangent_all_along(
                                    &a.body,
                                    e.id(),
                                    1e-7,
                                    &mut Budget::unlimited(),
                                    &Stop::new()
                                ),
                                Ok(scx_bodyq::Tangency::Tangent { .. })
                            ) {
                                contacts += 1;
                            }
                        }
                        assert_eq!(contacts, 2, "{dir:?} {deg}");
                    }
                }
                assert_eq!(rounds, count);
            }
        }
    }
}
#[test]
fn a_tilt_grows_one_side_and_slices_the_other() {
    check_tilt(0);
}
#[test]
fn a_tilt_preserves_both_tangencies() {
    check_tilt(1);
}
#[test]
fn a_common_moving_support_carries_its_entire_rim() {
    check_tilt(4);
}

/// The axis of a later drag is in space, not in the first lid's frame.
#[test]
fn an_already_tilted_end_crosses_the_floor() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let id = top(&b);
    let turn = |deg: f64| Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: deg.to_radians(),
    };
    let tilted = direct::move_faces(&b, &[id], turn(23.), cx).unwrap();
    let again = direct::move_faces(&tilted.body, &[id], turn(47.), cx).unwrap();
    assert_eq!(again.body.faces().len(), 5);
    assert!((valid(&again.body, cx) - 8203.358356519).abs() < 1e-6);
}

#[test]
fn a_prepared_rim_keeps_each_round_or_refuses_the_sample() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let id = top(&b);
    let edges = b.face(id).unwrap().uses().map(|u| u.edge().id()).collect();
    let blank = scx_blend::blend(
        &b,
        &[BlendAsk {
            edges,
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let saved = scx_record::encode(&blank).unwrap();
    let prep = direct::prepare(&blank, &[id], cx).unwrap();
    for (axis, deg) in [
        (Vec3::X, 10_f64),
        (Vec3::X, 70.),
        (Vec3::X * 2. + Vec3::Y, 75.),
        (Vec3::Y, -10.),
    ] {
        let motion = Motion::Rotate {
            point: Point3::new(0., 0., 10.),
            axis: axis.normalized().unwrap(),
            angle: deg.to_radians(),
        };
        let result = prep.apply(motion, cx);
        if deg > 60. {
            assert!(matches!(
                result,
                Err(scx_offset::OffsetError::Unsupported(_))
            ));
            continue;
        }
        let a = result.unwrap();
        // Independent order: tilt the sharp body first and round the
        // four actual new edges in a single request.
        let sharp = scx_local::move_faces(&b, &[id], motion, cx).unwrap().body;
        let edges = sharp
            .face(id)
            .unwrap()
            .uses()
            .map(|u| u.edge().id())
            .collect();
        let control = scx_blend::blend(
            &sharp,
            &[BlendAsk {
                edges,
                size: Size::Radius(mm(2.)),
                section: Section::Circle,
            }],
            cx,
        )
        .unwrap()
        .done
        .body;
        assert!((valid(&a.body, cx) - valid(&control, cx)).abs() < 1e-7);
        let neutral = scx_surface::Plane::new(
            Frame::new(Point3::new(0., 0., 10.), axis.cross(Vec3::Z), Vec3::Z).unwrap(),
        );
        let draft = scx_offset::draft_faces(
            &blank,
            &[id],
            &neutral,
            neutral.frame().z(),
            deg.to_radians(),
            cx,
        )
        .unwrap();
        assert!((valid(&draft.body, cx) - valid(&control, cx)).abs() < 1e-7);
        for f in blank
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        {
            let ids = a.changes.faces.kept(f.id());
            assert_eq!(ids.len(), 1);
            let new = ids.into_iter().next().unwrap();
            let supports: Vec<_> = f
                .uses()
                .flat_map(|u| u.edge().fins())
                .filter(|n| {
                    matches!(
                        blank.face(n.face).map(scx_brep::Face::surface),
                        Some(Surface::Plane(_))
                    )
                })
                .map(|n| n.face)
                .collect();
            for support in supports {
                assert!(
                    a.body
                        .face(new)
                        .unwrap()
                        .uses()
                        .any(|u| u.edge().fins().any(|n| n.face == support))
                );
            }
        }
    }
    assert_eq!(saved, scx_record::encode(&blank).unwrap());
}

#[test]
fn refused_picks_and_cancellation_leave_a_drag_usable() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let id = top(&b);
    let m = Motion::Translate(Vec3::Z);
    let plan = direct::prepare(&b, &[id], cx).unwrap();
    assert!(direct::move_faces(&b, &[], m, cx).is_err());
    let mut limited = PlainCx::with_budget(0);
    let pivot = Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: 70_f64.to_radians(),
    };
    assert!(plan.apply(pivot, &mut limited.cx(&d)).is_err());
    assert!(direct::prepare(&b, &[id, id], cx).is_err());
    assert!(direct::move_faces(&b, &[id], Motion::Translate(Vec3::X * f64::NAN), cx).is_err());
    let mut cancelled = PlainCx::new();
    let ctx = &mut cancelled.cx(&d);
    ctx.stop.set();
    assert!(matches!(
        plan.apply(m, ctx),
        Err(scx_offset::OffsetError::Stopped)
    ));
    let out = plan.apply(m, cx).unwrap();
    assert!((valid(&out.body, cx) - 8400.).abs() < 1e-7);
}

#[test]
fn an_explicit_planar_chamfer_keeps_its_setback() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    let bevel = |b: &Brep, cx: &mut Cx<'_>| {
        let edge = b
            .face(lid)
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().y + 10.).abs() < 1e-8)
            })
            .unwrap()
            .id();
        scx_blend::blend(
            b,
            &[BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(2.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let chamfered = bevel(&b, cx);
    let face = chamfered
        .faces()
        .find(|f| b.face(f.id()).is_none())
        .unwrap()
        .id();
    let plan = direct::prepare_with_chamfers(&chamfered, &[lid], &[face], cx).unwrap();
    let motion = Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: 25_f64.to_radians(),
    };
    let got = plan.apply(motion, cx).unwrap();
    let want = bevel(
        &scx_local::move_faces(&b, &[lid], motion, cx).unwrap().body,
        cx,
    );
    assert!((valid(&got.body, cx) - valid(&want, cx)).abs() < 1e-7);
    assert_eq!(got.changes.faces.kept(face).len(), 1);
    assert!(direct::prepare_with_chamfers(&chamfered, &[lid], &[lid], cx).is_err());
}
fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_blind_bore_moves_its_floor_and_can_leave_by_a_corner() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let pocket = |x: f64, cx: &mut Cx<'_>| {
        let cut = scx_make::cylinder(&frame(x, x, -1.), mm(2.5), mm(18.), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&b, &cut, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let blank = pocket(0., cx);
    let c = wall(&blank);
    for x in [6., 8.5, 11., 15.] {
        let got = direct::move_faces(&blank, &[c], Motion::Translate((Vec3::X + Vec3::Y) * x), cx)
            .unwrap();
        no_tool(&got.changes);
        let want = pocket(x, cx);
        assert!((valid(&got.body, cx) - valid(&want, cx)).abs() < 1e-7);
        assert!((area(&got.body) - area(&want)).abs() < 1e-7);
        assert_eq!(got.changes.faces.kept(c).is_empty(), x == 15.);
    }
}

#[test]
fn a_translated_group_of_walls_opens_a_rectangular_slot() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let drill = scx_make::block(&frame(-2., -3., -15.), [mm(4.), mm(6.), mm(30.)], cx)
        .unwrap()
        .body;
    let a = scx_boolean::boolean(&b, &drill, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let ids: Vec<_> = a
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let v = u.edge().start().point();
                v.x.abs() < 3. && v.y.abs() < 4.
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(ids.len(), 4);
    for (x, w) in [(7.99, 4.), (8., 4.), (8.01, 3.99), (11., 1.), (15., 0.)] {
        let got = direct::move_faces(&a, &ids, Motion::Translate(Vec3::X * x), cx).unwrap();
        no_tool(&got.changes);
        assert!((valid(&got.body, cx) - (8000. - w * 6. * 20.)).abs() < 1e-7);
    }
}

#[test]
fn cross_drilled_curved_supports_are_trimmed_at_the_new_wall() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let axis = Frame::new(Point3::new(0., -10., 0.), Vec3::Y, Vec3::X).unwrap();
    let stock = [
        scx_make::sphere(&frame(0., 0., 0.), mm(10.), cx)
            .unwrap()
            .body,
        scx_make::cylinder(&axis, mm(10.), mm(20.), cx)
            .unwrap()
            .body,
        scx_make::cone(&axis, [mm(12.), mm(8.)], mm(20.), cx)
            .unwrap()
            .body,
    ];
    for base in &stock {
        let b = bore(base, 0., cx);
        let id = b
            .faces()
            .find(|f| matches!(f.surface(),Surface::Cylinder(c) if c.radius().mm()==3.))
            .unwrap()
            .id();
        let got = direct::move_faces(&b, &[id], Motion::Translate(Vec3::X * 8.), cx).unwrap();
        let control = bore(base, 8., cx);
        assert!((valid(&got.body, cx) - valid(&control, cx)).abs() < 1e-6);
        assert_eq!(got.body.faces().len(), control.faces().len());
        no_tool(&got.changes);
        assert!(!got.changes.faces.kept(id).is_empty());
    }
}

#[test]
fn a_hinge_in_a_rotated_frame_works_at_different_scales() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let origin = Point3::new(12.25, -28.5, 37.);
    let axes = Frame::new(origin, Vec3::new(1., 2., 3.), Vec3::new(2., -1., 0.)).unwrap();
    let (x, z) = (axes.x().as_vec(), axes.z().as_vec());
    for k in [0.1, 1., 10.] {
        let b = scx_make::block(&axes, [mm(17. * k), mm(20. * k), mm(20. * k)], cx)
            .unwrap()
            .body;
        let face = b
            .faces()
            .find(|f| {
                f.uses()
                    .all(|u| ((u.start().point() - origin).dot(z) - 20. * k).abs() < 1e-8)
            })
            .unwrap();
        let pivot = origin + z * (20. * k);
        let angle = -scx_num::fmath::atan2(25., 20.);
        let rot = Affine::rotation(pivot, x, angle).unwrap();
        let s = face.surface().transformed(&rot).unwrap().0;
        let got = direct::replace_faces(&b, &[(face.id(), s)], cx).unwrap();
        assert_eq!(got.body.faces().len(), 5);
        let want = 17. * 16. * 10. * k * k * k;
        assert!((valid(&got.body, cx) - want).abs() < 1e-8 * want);
    }
}

#[test]
fn a_bore_detaching_a_corner_retains_both_solids() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let blank = bore(&b, 0., cx);
    let id = wall(&blank);
    let moved = direct::move_faces(
        &blank,
        &[id],
        Motion::Translate((Vec3::X + Vec3::Y) * 7.5),
        cx,
    )
    .unwrap();
    let cutter = scx_make::cylinder(&frame(7.5, 7.5, -20.), mm(3.), mm(40.), cx)
        .unwrap()
        .body;
    let reference = scx_boolean::boolean(&b, &cutter, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    no_tool(&moved.changes);
    assert_eq!(moved.body.lumps().count(), 2);
    assert!((valid(&moved.body, cx) - valid(&reference, cx)).abs() < 1e-7);
    assert!((area(&moved.body) - area(&reference)).abs() < 1e-7);
    assert_eq!(moved.changes.faces.kept(id).len(), 2);
}

#[test]
fn a_boss_carries_only_the_material_above_its_support() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let stem = scx_make::cylinder(&frame(0., 0., 8.), mm(3.), mm(8.), cx)
        .unwrap()
        .body;
    let blank = scx_boolean::boolean(&b, &stem, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let id = wall(&blank);
    for x in [8., 11., 15.] {
        let moved = direct::move_faces(&blank, &[id], Motion::Translate(Vec3::X * x), cx).unwrap();
        no_tool(&moved.changes);
        let top = scx_make::cylinder(&frame(x, 0., 10.), mm(3.), mm(6.), cx)
            .unwrap()
            .body;
        let reference = scx_boolean::boolean(&b, &top, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        assert_eq!(moved.body.lumps().count(), reference.lumps().count());
        assert!((valid(&moved.body, cx) - valid(&reference, cx)).abs() < 1e-7);
        assert!((area(&moved.body) - area(&reference)).abs() < 1e-7);
    }
}

#[test]
fn a_new_drag_on_a_compacted_notch_can_close_it_or_move_it_clear() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let blank = bore(&b, 0., cx).compact().0;
    let opened =
        direct::move_faces(&blank, &[wall(&blank)], Motion::Translate(Vec3::X * 8.), cx).unwrap();
    let (notch, map) = opened.body.compact();
    let from = opened
        .changes
        .faces
        .kept(wall(&blank))
        .into_iter()
        .next()
        .unwrap();
    let picked = map.face(from).unwrap();
    assert_eq!(picked, wall(&notch));
    for dx in [-4., -1., 1., 3., 6.] {
        let got = direct::move_faces(&notch, &[picked], Motion::Translate(Vec3::X * dx), cx);
        if dx == -1. {
            assert!(got.is_err());
            continue;
        }
        let result = got.unwrap();
        no_tool(&result.changes);
        let control = bore(&b, 8. + dx, cx);
        assert_eq!(result.body.faces().len(), control.faces().len());
        assert!((valid(&result.body, cx) - valid(&control, cx)).abs() < 1e-7);
        assert!((area(&result.body) - area(&control)).abs() < 1e-7);
    }
}

/// Draft the single plane common to the entire mitred chain, with
/// the four side planes fixed. The chain follows that plane as a unit.
#[test]
fn drafting_the_top_carries_its_four_mitred_rounds() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let sharp = cube(cx);
    let lid = top(&sharp);
    let round = |b: &Brep, cx: &mut Cx<'_>| {
        let edges = b.face(lid).unwrap().uses().map(|u| u.edge().id()).collect();
        scx_blend::blend(
            b,
            &[BlendAsk {
                edges,
                size: Size::Radius(mm(2.)),
                section: Section::Circle,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let rounded = round(&sharp, cx);
    let pull = Vec3::Y.normalized().unwrap();
    let neutral = scx_surface::Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap());
    for angle in [3_f64.to_radians(), -3_f64.to_radians()] {
        let first = scx_local::draft_faces(&sharp, &[lid], &neutral, pull, angle, cx).unwrap();
        let want = round(&first.body, cx);
        let got = scx_offset::draft_faces(&rounded, &[lid], &neutral, pull, angle, cx).unwrap();
        assert!((valid(&got.body, cx) - valid(&want, cx)).abs() < 1e-7);
        assert!((area(&got.body) - area(&want)).abs() < 1e-7);
        let mut kept = std::collections::BTreeSet::new();
        for f in rounded
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        {
            let ids = got.changes.faces.kept(f.id());
            let [id] = ids.as_slice() else {
                panic!("{ids:?}")
            };
            assert!(kept.insert(*id));
            let new = got.body.face(*id).unwrap();
            assert!(
                matches!(new.surface(), Surface::Cylinder(c) if (c.radius().mm() - 2.).abs() < 1e-8)
            );
            for support in f
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|n| n.face)
                .filter(|&g| matches!(rounded.face(g).unwrap().surface(), Surface::Plane(_)))
            {
                assert!(
                    new.uses()
                        .any(|u| u.edge().fins().any(|n| n.face == support))
                );
            }
        }
        assert_eq!(kept.len(), 4);
    }
}

/// The final crossing check sees only what the lift and split left.
#[test]
fn the_turned_end_shares_one_budget_with_its_crossing_check() {
    let d = Document::default();
    let b = cube(&mut PlainCx::new().cx(&d));
    let lid = top(&b);
    let motion = Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: 70_f64.to_radians(),
    };
    let run = |pc: &mut PlainCx| direct::move_faces(&b, &[lid], motion, &mut pc.cx(&d));
    let mut counter = PlainCx::new();
    let done = run(&mut counter).unwrap();
    let used = counter.charged();
    assert!(used > done.report.work);
    let exact = run(&mut PlainCx::with_budget(used)).unwrap();
    assert_eq!(
        scx_record::encode(&exact.body).unwrap(),
        scx_record::encode(&done.body).unwrap()
    );
    assert!(run(&mut PlainCx::with_budget(used - 1)).is_err());
}

fn recess_block(cx: &mut Cx<'_>) -> Brep {
    scx_make::block(
        &frame(-10.5, -11.75, -10.),
        [mm(21.), mm(23.5), mm(20.)],
        cx,
    )
    .unwrap()
    .body
}

fn round_recess(cx: &mut Cx<'_>) -> Brep {
    let stock = recess_block(cx);
    let ball = scx_make::sphere(&frame(6., 5., 8.), mm(7.), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&stock, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let side = side_at(&cut, Vec3::X);
    let edge = cut
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            ) && e.fins().any(|u| u.face == side)
        })
        .unwrap()
        .id();
    scx_blend::blend(
        &cut,
        &[BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0
}

fn side_at(b: &Brep, n: Vec3) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n)>0.99999))
        .unwrap()
        .id()
}

#[test]
fn closing_and_reopening_the_window_of_a_recess() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = round_recess(cx);
    let id = side_at(&stock, Vec3::Y);
    let v = valid(&stock, cx);
    let mut low = PlainCx::with_budget(1);
    assert!(direct::move_faces(&stock, &[id], Motion::Offset(mm(0.5)), &mut low.cx(&doc)).is_err());
    // Only the cap of height 0.25 is missing from the added slab.
    let cap = std::f64::consts::PI * 0.25 * 0.25 * (7. - 0.25 / 3.);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
    for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
        let mut draft = stock.edit();
        draft.transform(&map, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        for replace in [false, true] {
            let mut input = body.clone();
            let mut pick = id;
            for step in [0.5, -0.5, 0.5, -0.5] {
                let f = input.face(pick).unwrap();
                let Surface::Plane(plane) = f.surface() else {
                    panic!()
                };
                let flip = if f.shell(scx_brep::FaceSide::Front).region().is_solid() {
                    -1.
                } else {
                    1.
                };
                let shift = plane.frame().z().as_vec() * (step * flip);
                let target = f
                    .surface()
                    .transformed(&Affine::translation(shift))
                    .unwrap()
                    .0;
                let out = if replace {
                    direct::replace_faces(&input, &[(pick, target)], cx)
                } else {
                    direct::move_faces(&input, &[pick], Motion::Offset(mm(step)), cx)
                }
                .unwrap();
                no_tool(&out.changes);
                // Adding or retiring an isolated rim leaves the face
                // identities intact, including the opposite wall.
                for original in input.faces() {
                    assert_eq!(out.changes.faces.kept(original.id()), vec![original.id()]);
                }
                let kept = out.changes.faces.kept(pick);
                assert_eq!(kept.len(), 1);
                pick = kept[0];
                assert_eq!(
                    out.body.face(pick).unwrap().loops().len(),
                    if step > 0. { 1 } else { 2 }
                );
                let delta = if step > 0. {
                    21. * 20. * step - cap
                } else {
                    0.
                };
                assert!((valid(&out.body, cx) - v - delta).abs() < 1e-6);
                input = out.body;
            }
        }
    }
}

#[test]
fn cutting_through_the_conical_lip_of_a_recess() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = round_recess(cx);
    for n in [Vec3::X, Vec3::Y, Vec3::Z] {
        let id = side_at(&b, n);
        let plane = b
            .face(id)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(n * (-0.5)))
            .unwrap()
            .0;
        let split = scx_boolean::split(&b, &scx_boolean::Tool::Surface(&plane), cx).unwrap();
        let (reference, _) = split.done.body.part(&split.back, &doc).unwrap();
        let v = valid(&reference, cx);
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
        let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
        for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
            let mut draft = b.edit();
            draft.transform(&map, &doc).unwrap();
            let body = draft.finish(&doc).unwrap().0;
            let made = direct::move_faces(&body, &[id], Motion::Offset(mm(-0.5)), cx).unwrap();
            no_tool(&made.changes);
            // The top cut reaches both sides and leaves two planar islands.
            assert_eq!(
                made.changes.faces.kept(id).len(),
                if n == Vec3::Z { 2 } else { 1 }
            );
            assert!((valid(&made.body, cx) - v).abs() < 1e-6);
        }
    }
}

#[test]
fn several_windows_of_the_same_face_keep_their_winding_on_return() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for gap in [0.02, 0.07, 0.12] {
        let mut b = scx_make::block(&frame(-20., -10., -10.), [mm(40.), mm(20.), mm(20.)], cx)
            .unwrap()
            .body;
        for x in [-8., 8.] {
            let ball = scx_make::sphere(&frame(x, 5. + gap, 8.), mm(5.), cx)
                .unwrap()
                .body;
            b = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let v = valid(&b, cx);
        let pick = side_at(&b, Vec3::Y);
        let back = side_at(&b, -Vec3::Y);
        for distance in [0.25, -0.25, 0.5, -0.5, 1., -1.] {
            let made =
                direct::move_faces(&b, &[pick], Motion::Translate(Vec3::Y * distance), cx).unwrap();
            assert_eq!(made.changes.faces.touch(back), None);
            for original in b.faces() {
                assert_eq!(made.changes.faces.kept(original.id()), vec![original.id()]);
            }
            for sphere in made
                .body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            {
                for lp in sphere.loops().skip(1) {
                    assert_eq!(lp.record().is_outer(sphere.surface()), Some(false));
                }
            }
            b = made.body;
            let want = if distance > 0. {
                800. * distance - 2. * std::f64::consts::PI * gap * gap * (5. - gap / 3.)
            } else {
                0.
            };
            let delta = valid(&b, cx) - v;
            assert!((delta - want).abs() < 1e-6);
            assert_eq!(
                b.face(pick).unwrap().loops().len(),
                if distance > 0. { 1 } else { 3 }
            );
        }
    }
}

#[test]
fn the_same_window_crosses_a_seam_or_a_pole_and_returns() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(&frame(-20., -10., -10.), [mm(40.), mm(20.), mm(20.)], cx)
        .unwrap()
        .body;
    let gap = 0.12;
    let cap = std::f64::consts::PI * gap * gap * (5. - gap / 3.);
    // The point set is identical. The window crosses a meridian,
    // contains a pole, or sits beside an oblique rim.
    for (z, x) in [
        (Vec3::Z, Vec3::Y),
        (Vec3::Y, Vec3::Z),
        (Vec3::new(0.2, 0.75, 0.45), Vec3::X),
    ] {
        let tf = Frame::new(Point3::new(-8., 5. + gap, 8.), z, x).unwrap();
        let ball = scx_make::sphere(&tf, mm(5.), cx).unwrap().body;
        let stock = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let v = valid(&stock, cx);
        let id = side_at(&stock, Vec3::Y);
        let back = side_at(&stock, -Vec3::Y);
        for both in [false, true] {
            let mut input = stock.clone();
            for (step, at) in [(gap, gap), (0.13, 0.25), (-0.13, gap), (-gap, 0.)] {
                let out = if both {
                    direct::move_faces(&input, &[id, back], Motion::Translate(Vec3::Y * step), cx)
                } else {
                    direct::move_faces(&input, &[id], Motion::Offset(mm(step)), cx)
                }
                .unwrap();
                no_tool(&out.changes);
                for f in stock.faces() {
                    assert_eq!(out.changes.faces.kept(f.id()), vec![f.id()]);
                }
                if step == gap {
                    // The split arcs now name one selectable ring.
                    for u in input.face(id).unwrap().loops().nth(1).unwrap().uses() {
                        assert_eq!(out.changes.edges.kept(u.edge().id()).len(), 1);
                        assert_eq!(out.changes.vertices.kept(u.edge().start().id()).len(), 1);
                    }
                }
                input = out.body;
                let added = if both { 0. } else { 800. * at };
                let missing = if at > 0. { cap } else { 0. };
                assert!((valid(&input, cx) - v - added + missing).abs() < 1e-6);
                assert_eq!(
                    input.face(id).unwrap().loops().len(),
                    if at > gap { 1 } else { 2 }
                );
            }
        }
        let mut input = stock;
        let sphere = input
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        for step in [0.25, -0.25] {
            let out = direct::move_faces(&input, &[sphere], Motion::Offset(mm(step)), cx).unwrap();
            assert_eq!(out.changes.faces.kept(sphere), vec![sphere]);
            input = out.body;
            let cavity = |r: f64| std::f64::consts::PI * (r + 2.) * (r + 2.) * (r - (r + 2.) / 3.);
            let gain = if step > 0. {
                cavity(5.) - cavity(4.75) - cap
            } else {
                0.
            };
            assert!((valid(&input, cx) - v - gain).abs() < 1e-6);
        }
    }
}

fn window_stock(cx: &mut Cx<'_>, y: f64) -> Brep {
    let stock = recess_block(cx);
    let ball = scx_make::sphere(&frame(6., y, 8.), mm(7.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&stock, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
        .compact()
        .0
}

#[test]
fn the_two_sides_of_a_block_can_move_past_a_window_and_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = window_stock(cx, 5.);
    let side = side_at(&stock, Vec3::Y);
    let back = side_at(&stock, -Vec3::Y);
    let cap = std::f64::consts::PI * 0.25 * 0.25 * (7. - 0.25 / 3.);
    let v = valid(&stock, cx);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
    for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
        let mut draft = stock.edit();
        draft.transform(&map, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        for rev in [false, true] {
            let mut input = body.clone();
            let ids = if rev { [back, side] } else { [side, back] };
            let mut prev = 0.;
            for target in [0.5, 0., 0.25, 0.5, 0.25, 0.] {
                let shift = map.apply_vec(Vec3::Y) * (target - prev);
                let out = direct::move_faces(&input, &ids, Motion::Translate(shift), cx).unwrap();
                no_tool(&out.changes);
                for id in ids {
                    assert_eq!(out.changes.faces.kept(id), vec![id]);
                }
                assert_eq!(
                    out.body.face(side).unwrap().loops().len(),
                    if target > 0.25 { 1 } else { 2 }
                );
                let delta = if target == 0. { 0. } else { cap };
                assert!((valid(&out.body, cx) - v + delta).abs() < 1e-6);
                input = out.body;
                prev = target;
            }
        }
    }
}

#[test]
fn a_moved_spherical_cut_matches_subtracting_it_last() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut b = window_stock(cx, 5.);
    let mut y = 5.;
    for next in [4.5, 5., 4.75, 4.5, 4.75, 5.] {
        let sphere = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        let want = window_stock(cx, next);
        let out =
            direct::move_faces(&b, &[sphere], Motion::Translate(Vec3::Y * (next - y)), cx).unwrap();
        assert_eq!(out.changes.faces.kept(sphere), vec![sphere]);
        assert_eq!(out.body.edges().len(), want.edges().len());
        assert!((valid(&out.body, cx) - valid(&want, cx)).abs() < 1e-6);
        no_tool(&out.changes);
        b = out.body;
        y = next;
    }
}

#[test]
fn an_existing_tangent_window_keeps_its_edge_and_vertex_lineage() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = window_stock(cx, 4.75);
    let id = side_at(&b, Vec3::Y);
    let rim = b
        .face(id)
        .unwrap()
        .loops()
        .find(|lp| lp.len() == 1)
        .unwrap()
        .uses()
        .next()
        .unwrap()
        .edge();
    let v = valid(&b, cx);
    for scale in [0.99, 1.02] {
        let a = Affine::from_axes(
            Vec3::X * scale,
            Vec3::Y * scale,
            Vec3::Z * scale,
            Point3::ORIGIN,
        );
        let mut supports = b
            .faces()
            .map(|f| (f.id(), f.surface().transformed(&a).unwrap().0))
            .collect::<Vec<_>>();
        for _ in 0..2 {
            let out = direct::replace_faces(&b, &supports, cx).unwrap();
            assert_eq!(out.changes.edges.kept(rim.id()).len(), 1);
            assert_eq!(out.changes.vertices.kept(rim.start().id()).len(), 1);
            assert!((valid(&out.body, cx) - v * scale * scale * scale).abs() < 1e-6);
            no_tool(&out.changes);
            supports.reverse();
        }
    }
}

fn bevel_id(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = p.frame().z().as_vec();
            n.x.abs() > 0.1 && n.y.abs() > 0.1
        })
        .unwrap()
        .id()
}

fn bevel(stock: &Brep, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x - 10.5).abs() < 1e-8 && (p.y - 11.75).abs() < 1e-8
            })
        })
        .unwrap();
    let body = scx_blend::blend(
        stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = bevel_id(&body);
    (body, id)
}

/// The arc of a cut-out can cross the advancing rail between its endpoints.
/// Compare against cutting the recess after advancing the bevel instead.
#[test]
fn an_inward_bevel_opens_round_recesses_on_its_neighbours() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = recess_block(cx);
    let (plain, lid) = bevel(&b, cx);
    for (tool, delta, pieces) in [
        (
            scx_make::sphere(&frame(6., 5., 8.), mm(7.), cx)
                .unwrap()
                .body,
            -0.5,
            1,
        ),
        (
            scx_make::cylinder(&frame(7.5, 8.75, -15.), mm(2.8), mm(30.), cx)
                .unwrap()
                .body,
            -1.,
            2,
        ),
    ] {
        let subtract = |body: &Brep, cx: &mut Cx<'_>| {
            scx_boolean::boolean(body, &tool, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let (stock, id) = bevel(&subtract(&b, cx), cx);
        let motion = Motion::Offset(mm(delta));
        let advanced = direct::move_faces(&plain, &[lid], motion, cx).unwrap().body;
        let expected = valid(&subtract(&advanced, cx), cx);
        // Offset again after accepting the cut. The spherical rim
        // changes ends, leaves the bevel, then meets it again.
        if pieces == 1 {
            let into = direct::move_faces(&stock, &[id], motion, cx).unwrap();
            let next = into.changes.faces.kept(id)[0];
            let Surface::Plane(old) = stock.face(id).unwrap().surface() else {
                panic!()
            };
            let f = old.frame();
            for sign in [1., -1.] {
                let turned = Frame::new(
                    f.origin() + f.x().as_vec() * 2.,
                    f.z().as_vec() * sign,
                    f.y().as_vec(),
                )
                .unwrap();
                let target = Surface::Plane(scx_surface::Plane::new(turned));
                let before = cx.scratch.charged();
                let out = direct::replace_faces(&into.body, &[(next, target.clone())], cx).unwrap();
                let spent = cx.scratch.charged() - before;
                assert!(out.report.work > 0 && out.report.work <= spent);
                no_tool(&out.changes);
                let kept = out.changes.faces.kept(next);
                assert_eq!(kept.len(), 1);
                assert_eq!(out.body.face(kept[0]).unwrap().surface(), &target);
                assert!((valid(&out.body, cx) - valid(&stock, cx)).abs() < 1e-6);
                let mut low = PlainCx::with_budget(1);
                assert!(
                    direct::replace_faces(&into.body, &[(next, target)], &mut low.cx(&d)).is_err()
                );
            }
            let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
            let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
            for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
                let mut draft = stock.edit();
                draft.transform(&map, &d).unwrap();
                let mut body = draft.finish(&d).unwrap().0;
                let mut pick = id;
                let mut prev = 0.;
                for x in [-0.5, -0.65, -0.5, 0., -0.95, 0.9] {
                    let out = direct::move_faces(&body, &[pick], Motion::Offset(mm(x - prev)), cx)
                        .unwrap();
                    let reference = if x > 0. {
                        subtract(&b, cx)
                    } else if x == 0. {
                        stock.clone()
                    } else {
                        let advanced =
                            direct::move_faces(&plain, &[lid], Motion::Offset(mm(x)), cx).unwrap();
                        subtract(&advanced.body, cx)
                    };
                    assert!((valid(&out.body, cx) - valid(&reference, cx)).abs() < 1e-6);
                    no_tool(&out.changes);
                    let kept = out.changes.faces.kept(pick);
                    if x > 0. {
                        assert!(kept.is_empty());
                    } else {
                        assert_eq!(kept.len(), 1);
                        pick = kept[0];
                        let normal = map.apply_vec(Vec3::new(1., 1., 0.));
                        for u in out.body.face(pick).unwrap().uses() {
                            assert!(
                                ((u.start().point() - Point3::ORIGIN).dot(normal)
                                    - 21.25
                                    - x * 2f64.sqrt())
                                .abs()
                                    < 1e-7
                            );
                        }
                    }
                    body = out.body;
                    prev = x;
                }
            }
        }
        let v = Vec3::new(1., 1., 0.) * (delta / 2f64.sqrt());
        let target = stock
            .face(id)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(v))
            .unwrap()
            .0;
        // A reversed replacement frame changes which side of the
        // section is stock. The sectioner may recenter its chart.
        let Surface::Plane(t) = &target else { panic!() };
        let frame = t.frame();
        let flipped = Surface::Plane(scx_surface::Plane::new(
            Frame::new(frame.origin(), -frame.z().as_vec(), frame.x().as_vec()).unwrap(),
        ));
        let result = direct::replace_faces(&stock, &[(id, flipped.clone())], cx).unwrap();
        assert!((valid(&result.body, cx) - expected).abs() < 1e-6);
        let kept = result.changes.faces.kept(id);
        assert_eq!(kept.len(), pieces);
        for k in kept {
            let Surface::Plane(actual) = result.body.face(k).unwrap().surface() else {
                panic!()
            };
            assert!(actual.frame().z().as_vec().dot(frame.z().as_vec()) < -0.999999);
            assert!(actual.frame().x().as_vec().dot(frame.x().as_vec()) > 0.999999);
            assert!(
                (actual.frame().origin() - frame.origin())
                    .dot(frame.z().as_vec())
                    .abs()
                    < 1e-7
            );
        }
        // The same plane across a model split is a separate pick.
        let divider = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let split =
            scx_boolean::split_faces(&stock, &[id], &[scx_boolean::Tool::Surface(&divider)], cx)
                .unwrap();
        let parts = split.changes.faces.kept(id);
        assert_eq!(parts.len(), 2);
        for &patch in &parts {
            if let Ok(changed) = direct::move_faces(&split.body, &[patch], motion, cx) {
                let other = parts.iter().copied().find(|&f| f != patch).unwrap();
                assert!(!changed.changes.faces.kept(other).is_empty());
                assert!(valid(&changed.body, cx) > expected + 1e-5);
            }
        }
        for got in [
            direct::move_faces(&stock, &[id], motion, cx),
            direct::move_faces(&stock, &[id], Motion::Translate(v), cx),
            direct::replace_faces(&stock, &[(id, target)], cx),
        ] {
            let got = got.unwrap();
            no_tool(&got.changes);
            let kept = got.changes.faces.kept(id);
            assert_eq!(kept.len(), pieces);
            for k in kept {
                let face = got.body.face(k).unwrap();
                for u in face.uses() {
                    let p = u.start().point();
                    assert!((p.x + p.y - 21.25 - delta * 2f64.sqrt()).abs() < 1e-7);
                }
            }
            assert!((valid(&got.body, cx) - expected).abs() < 1e-6);
        }
    }
}

/// A return can remove the seam of the spherical wall. Its two
/// poles then survive as separate point loops on the same face.
#[test]
fn the_return_preserves_the_volume_of_the_spherical_recess() {
    use scx_brep::op::{NoTrace, Settings};
    use scx_num::cert::Proofs;
    use std::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

    let doc = Document::default();
    let stop = Stop::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = recess_block(cx);
        let (plain, lid) = bevel(&b, cx);
        let ball = scx_make::sphere(&frame(4., 9.5, -2.), mm(5.), cx)
            .unwrap()
            .body;
        let cut = |a: &Brep, cx: &mut Cx<'_>| {
            scx_boolean::boolean(a, &ball, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let stock = cut(&plain, cx);
        let id = bevel_id(&stock);
        let into = direct::move_faces(&stock, &[id], Motion::Offset(mm(-2.)), cx).unwrap();
        let next = into.changes.faces.kept(id)[0];
        let contact = 2. + FRAC_1_SQRT_2;
        for by in [0.05, 1.2, 1.6, 1.8, 2.2, 2.7, contact, 2.9] {
            let reference = if by >= contact {
                cut(&b, cx)
            } else {
                let plain_step =
                    direct::move_faces(&plain, &[lid], Motion::Offset(mm(by - 2.)), cx).unwrap();
                cut(&plain_step.body, cx)
            };
            let back = direct::move_faces(&into.body, &[next], Motion::Offset(mm(by)), cx).unwrap();
            let got = valid(&back.body, cx);
            let want = valid(&reference, cx);
            assert!((got - want).abs() < 1e-6, "{by}: {got} vs {want}");
            for y in [9.5, 13.] {
                let point = Point3::new(4., y, -2.);
                let class =
                    scx_bodyq::classify_point(&back.body, point, &mut Budget::unlimited(), &stop)
                        .unwrap();
                assert_eq!(
                    class,
                    scx_bodyq::PointClass::In(scx_brep::RegionId::OUTSIDE)
                );
            }
            if by == 1.8 {
                // Only the y side clips the ball, leaving an exterior cap of height 2.75.
                let exact =
                    9870. - 10. * scx_num::fmath::powi(1. + 0.2 * SQRT_2, 2) - 4. * PI * 125. / 3.
                        + PI * 2.75 * 2.75 * (5. - 2.75 / 3.);
                assert!((got - exact).abs() < 1e-6);
                let bound =
                    scx_mass::enclose_volume(&back.body, 1e-3, &mut Budget::unlimited(), &stop)
                        .unwrap();
                assert!(bound.holds(exact) && bound.width() <= 1e-3, "{bound:?}");
            }
        }
    }
}
