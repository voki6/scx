// Written for solidcorex. Apache-2.0.
//! Same shape, different face split (row PF5926): a sphere, a cylinder and a torus cut on
//! one side only compare as the same shape, though their face lists differ; a dent, a
//! resized sphere and a moved block still differ.

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_lab::pin::{Allowance, Verdict, compare};
use scx_lab::split::{Layout, Shape, compare_shape};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(at: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    let Some(f) = Frame::new(Point3::new(at[0], at[1], at[2]), z, x) else {
        panic!("a frame at {at:?}");
    };
    f
}

fn made<T, E: core::fmt::Debug>(r: Result<T, E>) -> T {
    match r {
        Ok(t) => t,
        Err(e) => panic!("{e:?}"),
    }
}

/// Every face of `body` cut by the plane through `at` with normal `n`.
fn cut(body: &Brep, at: [f64; 3], n: Vec3) -> Brep {
    let tool = Surface::Plane(Plane::new(frame(
        at,
        n,
        if n.x.abs() < 0.5 { Vec3::X } else { Vec3::Y },
    )));
    let faces: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let doc = Document::default();
    made(split_faces(
        body,
        &faces,
        &[Tool::Surface(&tool)],
        &mut PlainCx::new().cx(&doc),
    ))
    .body
}

fn sphere(r: f64) -> Brep {
    let doc = Document::default();
    made(scx_make::sphere(
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        mm(r),
        &mut PlainCx::new().cx(&doc),
    ))
    .body
}

fn cylinder() -> Brep {
    let doc = Document::default();
    made(scx_make::cylinder(
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        mm(2.0),
        mm(5.0),
        &mut PlainCx::new().cx(&doc),
    ))
    .body
}

fn torus() -> Brep {
    let doc = Document::default();
    made(scx_make::torus(
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        mm(5.0),
        mm(1.5),
        &mut PlainCx::new().cx(&doc),
    ))
    .body
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made(scx_make::block(
        &frame(at, Vec3::Z, Vec3::X),
        size.map(mm),
        &mut PlainCx::new().cx(&doc),
    ))
    .body
}

fn shape(a: &Brep, b: &Brep) -> Shape {
    made(compare_shape(a, b, Allowance::NONE))
}

/// `whole` and `split` (the same solid with more faces): the face lists differ, the shape
/// is the same: the patches agree, and the crease pieces (a crease cut where the other's
/// corners lie on it) pair one to one, proved.
fn same_but_split(whole: &Brep, split: &Brep) {
    let lists = made(compare(whole, split, Allowance::NONE));
    assert_eq!(lists.verdict, Verdict::Fails, "{}", lists.json().line());
    for (a, b) in [(whole, split), (split, whole)] {
        let s = shape(a, b);
        assert_eq!(s.verdict, Verdict::Holds, "{}", s.json().line());
        assert!(s.same() && s.split_differs(), "{}", s.json().line());
        let [x, y]: [Layout; 2] = s.layouts;
        assert_eq!(x.patches, y.patches, "{}", s.json().line());
        assert!(x.faces != y.faces, "{}", s.json().line());
        assert_eq!(s.pieces[0], s.pieces[1]);
        assert_eq!(s.proved, s.pieces[0]);
    }
}

#[test]
fn a_sphere_cut_at_its_equator_is_the_same_shape() {
    let whole = sphere(10.0);
    let split = cut(&whole, [0.0; 3], Vec3::Z);
    assert_eq!(split.faces().len(), 2);
    same_but_split(&whole, &split);
    // a sphere has no crease: its one patch is held by its surface
    let s = shape(&whole, &split);
    assert_eq!(s.layouts[0].creases, 0, "{}", s.json().line());
    assert_eq!(s.layouts.map(|l| l.patches), [1, 1]);
}

#[test]
fn a_cylinder_cut_through_its_axis_is_the_same_shape() {
    let whole = cylinder();
    let split = cut(&whole, [0.0; 3], Vec3::Y);
    assert!(split.faces().len() > whole.faces().len());
    same_but_split(&whole, &split);
    // the two rims are cut where the plane crosses them: each rim of the whole is cut at
    // the other's two corners on it, two pieces against the cut one's two edges
    let s = shape(&whole, &split);
    assert_eq!(s.layouts.map(|l| l.patches), [3, 3], "{}", s.json().line());
    assert_eq!(s.layouts.map(|l| l.creases), [2, 4], "{}", s.json().line());
    assert_eq!(s.pieces, [4, 4], "{}", s.json().line());
}

#[test]
fn a_torus_cut_through_its_middle_is_the_same_shape() {
    let whole = torus();
    let split = cut(&whole, [0.0; 3], Vec3::Z);
    assert!(split.faces().len() > whole.faces().len());
    same_but_split(&whole, &split);
}

#[test]
fn a_dent_still_differs() {
    // a block and the same block with a notch cut from one top edge: more creases
    let whole = block([0.0; 3], [10.0, 10.0, 10.0]);
    let tool = block([4.0, -1.0, 8.0], [2.0, 2.0, 4.0]);
    let doc = Document::default();
    let dented = made(boolean(
        &whole,
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    ))
    .body;
    let s = shape(&whole, &dented);
    assert_eq!(s.verdict, Verdict::Fails, "{}", s.json().line());
    assert!(!s.same());
}

#[test]
fn a_resized_sphere_still_differs() {
    // no crease on either side: the sphere's patch is the surface that tells them apart
    let s = shape(&sphere(10.0), &cut(&sphere(10.1), [0.0; 3], Vec3::Z));
    assert_eq!(s.verdict, Verdict::Fails, "{}", s.json().line());
    assert_eq!(s.lone_patches, [1, 1]);
}

#[test]
fn a_moved_block_still_differs_and_a_block_matches_itself() {
    let a = block([0.0; 3], [2.0, 3.0, 4.0]);
    let s = shape(&a, &block([1.0, 0.0, 0.0], [2.0, 3.0, 4.0]));
    assert_eq!(s.verdict, Verdict::Fails, "{}", s.json().line());
    let s = shape(&a, &a);
    assert_eq!(s.verdict, Verdict::Holds, "{}", s.json().line());
    assert!(!s.split_differs());
    assert_eq!(s.layouts[0].splits, 0);
    assert_eq!(s.layouts[0].creases, 12);
}
