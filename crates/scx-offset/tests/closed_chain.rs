// Written for solidcorex. Apache-2.0.
//! Regression for scx-offset. The four upper fillets form a single closed chain.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, PlainCx},
};
use scx_num::{
    budget::{Budget, Stop},
    fmath,
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_surface::{Surface, blend::Section};

fn smooth(body: &Brep) -> bool {
    let rails = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(|f| {
            f.uses()
                .filter(|u| {
                    matches!(
                        scx_bodyq::tangent_all_along(
                            body,
                            u.edge().id(),
                            1e-6,
                            &mut Budget::unlimited(),
                            &Stop::new()
                        ),
                        Ok(scx_bodyq::Tangency::Tangent { .. })
                    )
                })
                .count()
        })
        .collect::<Vec<_>>();
    rails == [2, 2, 2, 2]
}
fn check(b: &Brep, cx: &mut Cx<'_>) {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    assert!(smooth(b));
}

fn one<T: Copy>(ids: Vec<T>) -> T {
    let [id]: [T; 1] = ids
        .try_into()
        .unwrap_or_else(|_| panic!("expected a single descendant"));
    id
}

fn radii(b: &Brep, selected: FaceId, r: f64) {
    for f in b.faces() {
        if let Surface::Cylinder(c) = f.surface() {
            let expected = if f.id() == selected { r } else { 4. };
            assert!((c.radius().mm() - expected).abs() < 1e-8);
        }
    }
}

#[test]
fn edit_one_contact_of_a_closed_fillet_chain() {
    let doc = Document::default();
    let stop = Stop::new();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx_stopping(&doc, &stop);
    let fr = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
    let cube = scx_make::block(&fr, [Length::from_mm(20.); 3], cx)
        .unwrap()
        .body;
    let edges = cube
        .edges()
        .filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().to_array()[2] == 10.)
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), 4);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(4.)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&cube, &[ask], cx)
        .unwrap()
        .done
        .body
        .compact()
        .0;
    assert!(smooth(&b));
    let plane = b
        .faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            p.frame().z().as_vec().z > 0.99 && (p.frame().origin().z - 10.).abs() < 1e-6
        })
        .unwrap();
    for sign in [1., -1.] {
        let y = -6. * sign;
        let rail = b
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().y - y).abs() < 1e-6 && (v.point().z - 10.).abs() < 1e-6)
            })
            .unwrap();
        let cyl = rail
            .fins()
            .filter_map(|s| b.face(s.face))
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let other: Vec<_> = b
            .faces()
            .filter(|f| f.id() != cyl.id() && matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(other.len(), 3);
        assert!(scx_local::delete_faces(&b, &other, cx).is_err());
        let replace = |a: &Affine, m: &Affine| {
            [
                (plane.id(), plane.surface().transformed(a).unwrap().0),
                (cyl.id(), cyl.surface().transformed(m).unwrap().0),
            ]
        };
        for dz in [0.1, 1., -1., 3., -3.] {
            // The opposite rail of this top face is 12 mm from the moving rail.
            let a =
                Affine::rotation(P::new(0., -y, 10.), V::X, -sign * fmath::atan(dz / 12.)).unwrap();
            let h = fmath::hypot(12., dz);
            let r = 4. / (1. + dz / h);
            let z = 10. + dz - r * 12. / h;
            let k = r / 4.;
            let m = Affine::from_axes(
                V::X * k,
                V::Y * k,
                V::Z * k,
                P::new(0., sign * (-10. + r + 6. * k), z - 6. * k),
            );
            let with = replace(&a, &m);
            let done = scx_offset::direct::replace_faces(&b, &with, cx).unwrap();
            check(&done.body, cx);
            let kept = one(done.changes.edges.kept(rail.id()));
            let target = done.body.edge(kept).unwrap();
            for v in [target.start(), target.end()] {
                let p = v.point();
                assert!((p.y - y).abs() < 1e-6 && (p.z - 10. - dz).abs() < 1e-6);
            }
            let wall = one(done.changes.faces.kept(cyl.id()));
            radii(&done.body, wall, r);
            if dz == 1. {
                // A different radius breaks equal-size recognition at both mitres.
                let lid = one(done.changes.faces.kept(plane.id()));
                let (next, map) = done.body.compact();
                let back = [
                    (map.face(wall).unwrap(), cyl.surface().clone()),
                    (map.face(lid).unwrap(), plane.surface().clone()),
                ];
                let restored = scx_offset::direct::replace_faces(&next, &back, cx).unwrap();
                check(&restored.body, cx);
                radii(
                    &restored.body,
                    one(restored.changes.faces.kept(map.face(wall).unwrap())),
                    4.,
                );
                let contact = restored
                    .body
                    .edge(one(restored.changes.edges.kept(map.edge(kept).unwrap())))
                    .unwrap();
                for v in [contact.start(), contact.end()] {
                    assert!((v.point().y - y).abs() < 1e-6 && (v.point().z - 10.).abs() < 1e-6);
                }
                // A cylinder of the right radius translated off the side is incompatible.
                let off =
                    Affine::from_axes(V::X * k, V::Y * k, V::Z * k, m.apply(P::ORIGIN) + V::Y);
                assert!(scx_offset::direct::replace_faces(&b, &replace(&a, &off), cx).is_err());
            }
        }
        // A rigid turn about the rail midpoint leaves the side plane invariant.
        for degrees in [-10_f64, 10.] {
            let pivot = P::new(0., y, 10.);
            let a = Affine::rotation(pivot, V::Y, degrees.to_radians()).unwrap();
            let done = scx_offset::direct::replace_faces(&b, &replace(&a, &a), cx).unwrap();
            check(&done.body, cx);
            radii(&done.body, one(done.changes.faces.kept(cyl.id())), 4.);
            let target = done
                .body
                .edge(one(done.changes.edges.kept(rail.id())))
                .unwrap();
            for v in [target.start(), target.end()] {
                assert!((v.point() - pivot).cross(a.apply_vec(V::X)).length() < 1e-6);
            }
        }
    }
}
