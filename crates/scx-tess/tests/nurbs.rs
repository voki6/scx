// Written for solidcorex. Apache-2.0.
//! NURBS faces (research 72 §6.2 item 2): a block whose top face is a degree-2 NURBS surface
//! with a bump, C0 at a double v knot and C1 at a simple u knot (the body of scx-mass's
//! `knot_spans`), meshes at every chord into a mesh the T13 oracle passes (closed, manifold,
//! outward, unfolded); every vertex of the NURBS face lies on its surface at the vertex's own
//! `uv`; its stated bound is within the chord; the enclosed volume is within chord times area
//! of the exact volume; the same body twice is the same mesh; and under an angle bound the
//! surface's normal turns at most the angle along every side of the face's triangles (of a
//! C1 top, and of a top creased along a C0 knot line on each side of it, the line kept as
//! triangle sides).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_tess::{
    EdgeIndex, EdgeSampler, Mesh, TessError, TessRefusal, TessSpec, edge_id, sample_edge,
    sample_edge_curve, tessellate,
};
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::mesh as oracle;

const H: f64 = 0.4;
const U: [f64; 7] = [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0];
const CU: [f64; 4] = [0.0, 1.0, 0.6, 0.0];
const V: [f64; 8] = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
const CV: [f64; 5] = [0.0, 1.0, 0.3, 0.8, 0.0];

fn greville(knots: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let s = |t: f64| lo + t * (hi - lo);
    (0..knots.len() - 3)
        .map(|i| s(0.5 * (knots[i + 1] + knots[i + 2])))
        .collect()
}

/// The seed-0 block with its top face bumped, and the top face's id.
fn bumped() -> (Brep, FaceId) {
    bumped_with(&V, &CV)
}

/// [`bumped`] over the `v` knots `v` with the bump's `v` profile `cv`.
fn bumped_with(v_knots: &[f64], cv: &[f64]) -> (Brep, FaceId) {
    bumped_by((&U, &CU), (v_knots, cv))
}

/// [`bumped`] over the knots and the bump's profile in `u` and in `v`.
fn bumped_by((u_knots, cu): (&[f64], &[f64]), (v_knots, cv): (&[f64], &[f64])) -> (Brep, FaceId) {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let Surface::Plane(plane) = rec.surface.clone() else {
        panic!("the block's top is a plane");
    };
    let flat = Surface::Plane(plane);
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let n: Vec3 = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap()
        .into();
    let xu = greville(u_knots, uv.x_min(), uv.x_max());
    let xv = greville(v_knots, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + n * (H * cu[i] * cv[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(u_knots, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(v_knots, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(Length::from_mm(chord), Resolution::default()).unwrap()
}

fn mesh_of(body: &Brep, spec: &TessSpec) -> Result<Mesh, TessError> {
    tessellate(body, spec, &mut Budget::unlimited(), &Stop::new())
}

#[test]
fn unchanged_net_replays_only_equivalent_divisions() {
    use scx_tess::{DisplayCache, display_mesh, display_mesh_cached};
    let (b, _) = bumped();
    let mut cache = DisplayCache::default();
    let stop = Stop::new();
    for (chord, kept) in [(0.01, 0), (0.01000001, 1), (0.001, 0), (0.01, 0), (0.01, 1)] {
        let s = spec(chord);
        let mut fresh = Budget::unlimited();
        let full = display_mesh(&b, &s, &mut fresh, &stop).unwrap();
        let mut budget = Budget::new(fresh.used());
        let got = display_mesh_cached(&b, &s, &mut cache, &mut budget, &stop).unwrap();
        assert_eq!(got, full);
        assert_eq!(budget.used(), fresh.used());
        assert_eq!(cache.reused_grids(), kept);
    }
    // Same ids, trimming rectangle and chord, but a different control net.
    let (other, _) = bumped_with(&V, &[0., 0.9, 0.3, 0.6, 0.]);
    let s = spec(0.01);
    let full = display_mesh(&other, &s, &mut Budget::unlimited(), &stop).unwrap();
    let got = display_mesh_cached(&other, &s, &mut cache, &mut Budget::unlimited(), &stop).unwrap();
    assert_eq!(got, full);
    assert_eq!(cache.reused_grids(), 0);
}

#[test]
fn a_moving_trim_reuses_only_common_triangles_of_the_same_net() {
    use scx_num::frame::Frame;
    use scx_tess::{DisplayCache, display_mesh, display_mesh_cached};
    use scx_testkit::bodies::made::cut_sphere;
    let doc = Document::default();
    let mm = Length::from_mm;
    let make = |radius, offset| {
        let made = cut_sphere(&Frame::WORLD, mm(radius), mm(offset), &doc).unwrap();
        let id = made.faces.sphere;
        let f = made.body.face(id).unwrap();
        let surface = Surface::Nurbs(Arc::new(
            f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap(),
        ));
        let mut d = made.body.into_draft();
        d.face_mut(id).unwrap().surface = surface;
        d.finish(&doc).map_err(|e| e.cause).unwrap().0
    };
    let a = make(10., 6.);
    let b = make(10., 5.9);
    let other = make(10.2, 5.9);
    let mut cache = DisplayCache::default();
    let stop = Stop::new();
    let fine = spec(0.01);
    let coarse = spec(0.03);
    let edge = spec(0.01).with_edge_length(mm(0.8)).unwrap();
    let floor = spec(0.01).with_angle_floor(mm(0.003)).unwrap();
    for (body, ask, common, samples) in [
        (&a, &fine, false, Some(false)),
        (&b, &fine, true, Some(true)),
        (&a, &fine, true, Some(true)),
        (&b, &floor, false, Some(true)),
        (&a, &edge, false, None),
        (&b, &coarse, false, None),
        (&other, &coarse, false, Some(false)),
    ] {
        let mut fresh = Budget::unlimited();
        let full = display_mesh(body, ask, &mut fresh, &stop).unwrap();
        let mut budget = Budget::new(fresh.used());
        let got = display_mesh_cached(body, ask, &mut cache, &mut budget, &stop).unwrap();
        assert_eq!(got, full);
        assert_eq!(budget.used(), fresh.used());
        // The floor invalidates triangle bounds, but the definition at
        // identical grid points is independent of that threshold.
        if let Some(reuse) = samples {
            assert_eq!(cache.reused_lattice_points() != 0, reuse);
        }
        if common {
            assert_eq!(cache.reused_grids(), 1);
            assert!(cache.reused_lattice_points() > 100);
            assert!(cache.reused_triangle_checks() > 100);
            assert!(cache.reused_triangle_checks() < got.0.triangles().len());
        } else {
            assert_eq!(cache.reused_triangle_checks(), 0);
        }
    }
}

#[test]
fn a_nurbs_top_meshes_closed_within_the_chord() {
    let (body, top) = bumped();
    let acc = RelAccuracy::new(1e-10).unwrap();
    let stop = Stop::new();
    let vol = volume(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    let ar = area(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    for chord in [0.05, 0.005, 0.0005] {
        let mesh = mesh_of(&body, &spec(chord)).unwrap();
        let m = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "chord {chord}: {v:?}");
        let gap = oracle::volume_gap(&m, vol, oracle::chord_bound(chord, ar));
        assert!(gap.holds(), "chord {chord}: {gap:?}");
        for (f, b) in &mesh.chord_bound {
            assert!(
                b.mm() <= chord * (1.0 + 1e-9),
                "chord {chord}: {f:?} bound {b:?}"
            );
        }
        assert!(
            mesh.face_of.contains(&scx_tess::face_index(top)),
            "chord {chord}: the NURBS face has triangles"
        );
        let on_top = mesh
            .face_of
            .iter()
            .filter(|f| **f == scx_tess::face_index(top))
            .count();
        assert!(on_top >= 2, "chord {chord}: {on_top} triangles");
    }
}

#[test]
fn the_same_nurbs_body_gives_the_same_mesh() {
    let (body, _) = bumped();
    let a = mesh_of(&body, &spec(0.01)).unwrap();
    let b = mesh_of(&body, &spec(0.01)).unwrap();
    assert_eq!(a, b);
}

/// The distance between two normals once unit: `2 sin(θ/2)` for the angle `θ` between them.
fn gap(a: Vec3, b: Vec3) -> f64 {
    let c = a.normalized().unwrap().as_vec();
    let d = b.normalized().unwrap().as_vec();
    (c - d).length()
}

/// [`bumped`] with a simple `v` knot: C1 everywhere.
const V1: [f64; 7] = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
const CV1: [f64; 4] = [0.0, 1.0, 0.8, 0.0];

/// The `uv` of a point of the bumped top: its offset along the block top's plane axes.
fn top_uv(top: FaceId) -> impl Fn(Point3) -> Point2 {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let flat = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let plane = flat.face(top).unwrap().surface().clone();
    let at = |u: f64, v: f64| plane.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let (ex, ey) = (at(1.0, 0.0) - p0, at(0.0, 1.0) - p0);
    move |p| {
        let d = p - p0;
        Point2::new(d.dot(ex) / ex.dot(ex), d.dot(ey) / ey.dot(ey))
    }
}

/// `mesh` passes the oracle and states its chord; returns the most the bumped `top`'s
/// normal turns along a side of its triangles: the corners' normals, and the surface's at
/// points along each side against both ends, each from the triangle's own side (a corner on
/// a crease takes that side's limit). Checks each corner's normal is the surface's there.
fn turn_on(body: &Brep, top: FaceId, mesh: &Mesh, chord: f64) -> f64 {
    use scx_nurbs::Approach;
    let m = oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    };
    let v = oracle::violations(&m, oracle::Limits::default());
    assert!(v.is_empty(), "{v:?}");
    for (f, b) in &mesh.chord_bound {
        assert!(b.mm() <= chord * (1.0 + 1e-9), "{f:?} bound {b:?}");
    }
    let surface = body.face(top).unwrap().surface();
    let uv_of = top_uv(top);
    let Surface::Nurbs(net) = surface else {
        panic!("the top is NURBS");
    };
    let knots = |axis| -> Vec<f64> {
        net.knot_vector(axis)
            .breakpoints()
            .map(|(k, _)| k)
            .collect()
    };
    let mut worst = 0.0_f64;
    let mut seen = std::collections::BTreeSet::new();
    for (k, t) in mesh.triangles.iter().enumerate() {
        if mesh.face_of[k] != scx_tess::face_index(top) {
            continue;
        }
        // A corner within rounding of a knot line is on it (the mesher puts it there).
        let snap = |x: f64, axis| {
            knots(axis)
                .into_iter()
                .find(|k| (x - k).abs() <= 1e-12)
                .unwrap_or(x)
        };
        let uv = t.map(|c| {
            let p = uv_of(mesh.positions[c as usize]);
            Point2::new(snap(p.x, ParamAxis::U), snap(p.y, ParamAxis::V))
        });
        let g = Point2::new(
            (uv[0].x + uv[1].x + uv[2].x) / 3.0,
            (uv[0].y + uv[1].y + uv[2].y) / 3.0,
        );
        let side = |p: Point2| {
            let a = |x: f64, y: f64| {
                if y < x {
                    Approach::Below
                } else {
                    Approach::Above
                }
            };
            [a(p.x, g.x), a(p.y, g.y)]
        };
        let normal = |p: Point2, near: Vec3| {
            let n: Vec3 = surface.normal(p, side(p)).unwrap().as_vec();
            if n.dot(near) < 0.0 { -n } else { n }
        };
        for i in 0..3 {
            let n = mesh.normals[k][i];
            assert!(
                gap(normal(uv[i], n), n) < 1e-9,
                "corner normal {n:?} at {:?}",
                uv[i]
            );
        }
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let below = |p: Point2| side(p).map(|a| matches!(a, Approach::Below));
            let key = (t[i].min(t[j]), t[i].max(t[j]), below(uv[i]), below(uv[j]));
            if !seen.insert(key) {
                continue;
            }
            let (np, nq) = (mesh.normals[k][i], mesh.normals[k][j]);
            worst = worst.max(gap(np, nq));
            let (up, uq) = (uv[i], uv[j]);
            for s in 1..4 {
                let f = f64::from(s) / 4.0;
                let p = Point2::new(up.x + (uq.x - up.x) * f, up.y + (uq.y - up.y) * f);
                let n = normal(p, np);
                worst = worst.max(gap(n, np)).max(gap(n, nq));
            }
        }
    }
    worst
}

#[test]
fn an_angle_bound_holds_on_a_nurbs_face() {
    let (body, top) = bumped_with(&V1, &CV1);
    let unbounded = mesh_of(&body, &spec(0.01)).unwrap();
    let on = |m: &Mesh| {
        m.face_of
            .iter()
            .filter(|f| **f == scx_tess::face_index(top))
            .count()
    };
    for a in [0.3, 0.1] {
        let mesh = mesh_of(&body, &spec(0.01).with_angle(a).unwrap()).unwrap();
        let worst = turn_on(&body, top, &mesh, 0.01);
        let most = 2.0 * scx_num::fmath::sin(0.5 * a);
        assert!(
            worst <= most * (1.0 + 1e-9),
            "angle {a}: normals {worst} apart, past {most}"
        );
        // The bound binds: at the smaller angles the face needs more triangles than the
        // chord alone asks for.
        if a <= 0.1 {
            assert!(on(&mesh) > on(&unbounded), "angle {a}");
        }
    }
}

/// A top creased along its C0 knot line meshes under an angle bound: the line is kept as
/// triangle sides, no triangle crosses it, each side's normals turn within the bound, and a
/// corner on the line takes its own triangle's side's normal (the crease shows).
#[test]
fn an_angle_bound_holds_on_both_sides_of_a_crease() {
    let (body, top) = bumped();
    let uv_box = body.face(top).unwrap().uv_box().unwrap();
    let k = uv_box.y_min() + 0.5 * (uv_box.y_max() - uv_box.y_min());
    let uv_of = top_uv(top);
    for a in [0.3, 0.1] {
        let mesh = mesh_of(&body, &spec(0.01).with_angle(a).unwrap()).unwrap();
        let worst = turn_on(&body, top, &mesh, 0.01);
        let most = 2.0 * scx_num::fmath::sin(0.5 * a);
        assert!(
            worst <= most * (1.0 + 1e-9),
            "angle {a}: normals {worst} apart, past {most}"
        );
        let mut on_line = 0;
        for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
            if *f != scx_tess::face_index(top) {
                continue;
            }
            let v = t.map(|c| uv_of(mesh.positions[c as usize]).y - k);
            let eps = 1e-9;
            assert!(
                v.iter().all(|y| *y <= eps) || v.iter().all(|y| *y >= -eps),
                "angle {a}: a triangle crosses the crease: {v:?}"
            );
            on_line += v.iter().filter(|y| y.abs() <= eps).count();
        }
        assert!(on_line > 0, "angle {a}: no corner on the crease");
    }
}

/// The seed-0 sphere of two lunes, each face its sphere's exact NURBS form in the same `uv`
/// (rational, its two poles a row of one control point each); and its centre.
/// With `spread` above 0 each pole's row is spread by it ([`spread_poles`]), as a fillet's
/// collapsed end comes from its maker (the corpus's are 4e-15 to 7e-15 across).
fn nurbs_sphere(spread: f64) -> (Brep, Point3) {
    let doc = Document::default();
    let found = generate(Kind::Sphere, 0, 2).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut d = generate(Kind::Sphere, 0, 2).unwrap().draft;
    let mut centre = None;
    for f in found.faces() {
        let uv = f.uv_box().unwrap();
        let rec = d.face_mut(f.id()).unwrap();
        let Surface::Sphere(sphere) = rec.surface.clone() else {
            panic!("the sphere's faces are spherical");
        };
        centre = Some(sphere.frame().origin());
        let net = sphere.to_nurbs(&uv).unwrap();
        let net = if spread > 0.0 {
            spread_poles(&net, spread)
        } else {
            net
        };
        rec.surface = Surface::Nurbs(Arc::new(net));
    }
    (
        d.finish(&doc).map_err(|u| u.cause).unwrap().0,
        centre.unwrap(),
    )
}

/// `net` with each row or column of one point spread: its `k`th point moved `spread` along
/// an axis that turns with `k`.
fn spread_poles(net: &NurbsSurface<3>, spread: f64) -> NurbsSurface<3> {
    let old = net.points();
    let (rows, cols) = (old.nrows(), old.ncols());
    let mut pts = old.points().to_vec();
    let sides: [Vec<usize>; 4] = [
        (0..cols).collect(),
        (0..cols).map(|j| (rows - 1) * cols + j).collect(),
        (0..rows).map(|i| i * cols).collect(),
        (0..rows).map(|i| i * cols + cols - 1).collect(),
    ];
    let mut spread_any = false;
    for side in sides {
        if side
            .iter()
            .all(|&i| old.points()[i] == old.points()[side[0]])
        {
            spread_any = true;
            for (k, &i) in side.iter().enumerate().skip(1) {
                pts[i][k % 3] += spread;
            }
        }
    }
    assert!(spread_any, "the sphere's net has a pole");
    net.with_points(Net::new(rows, cols, pts).unwrap()).unwrap()
}

#[test]
fn an_angle_bound_holds_at_the_poles_of_a_nurbs_sphere() {
    // Exact poles, and poles spread within the zone as the corpus's fillets have them:
    // those are made poles, their bound held for the surface within the zone of the face.
    for spread in [0.0, 5e-15] {
        angle_bound_at_sphere_poles(spread);
    }
}

fn angle_bound_at_sphere_poles(spread: f64) {
    let (body, o) = nurbs_sphere(spread);
    let true_normal = |p: Point3| (p - o).normalized().unwrap().as_vec();
    // One angle: the poles' rate is the same proof at any angle, and a finer one only costs.
    for a in [0.3] {
        let mesh = mesh_of(&body, &spec(0.01).with_angle(a).unwrap()).unwrap();
        let m = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "angle {a}: {v:?}");
        for (f, b) in &mesh.chord_bound {
            assert!(
                b.mm() <= 0.01 * (1.0 + 1e-9),
                "angle {a}: {f:?} bound {b:?}"
            );
        }
        // On a sphere the normal along a side turns at least the angle between its ends'
        // true normals; every mesh normal is the true one, the poles' too (their limit).
        let most = 2.0 * scx_num::fmath::sin(0.5 * a);
        let mut worst = 0.0_f64;
        for (k, t) in mesh.triangles.iter().enumerate() {
            for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                let (p, q) = (mesh.positions[t[i] as usize], mesh.positions[t[j] as usize]);
                worst = worst.max(gap(true_normal(p), true_normal(q)));
            }
            for (i, &c) in t.iter().enumerate() {
                let n = mesh.normals[k][i];
                let truth = true_normal(mesh.positions[c as usize]);
                assert!(
                    gap(n, truth) < 1e-9,
                    "angle {a}: corner normal {n:?}, true {truth:?}"
                );
            }
        }
        assert!(
            worst <= most * (1.0 + 1e-9),
            "angle {a}: normals {worst} apart, past {most}"
        );
    }
}

/// PF1782: SolidCraft's lofted tube (a ruled loft through six rounded-rectangle sections,
/// `perf_loft_tube_union_cylinder`) at its display chord (size × 1e-3) and the display angle.
/// Its rounded corners bend one way only, and the crude turn rate (the largest curvature
/// charged to every direction) drew 191 540 triangles; each axis apart 34 288, and with its
/// lattice stretched along the straight run (PF1805) 12 062, and with the turn read off the
/// normal's part of the second partials and each cell's bounds the largest of its quarters'
/// (PF1808, PF1812) 7 296 (the pin 2 420 on its own build). Every face meshes, no side's
/// corner normals turn past the angle, and the count stays under four times the pin's.
#[test]
fn a_lofted_tubes_rounded_corners_are_not_over_meshed() {
    let body = scx_record::read_text(
        include_str!("data/lofted_tube_rounded_corners.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let chord = scx_tess::extent(&body) * 1e-3;
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution())
        .unwrap()
        .with_angle(scx_tess::DISPLAY_ANGLE)
        .unwrap();
    let (plan, _) = scx_tess::display_plan(
        &body,
        &spec,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(plan.unmeshed.is_empty(), "{:?}", plan.unmeshed);
    let mesh = plan.mesh();
    let most = 2.0 * scx_num::fmath::sin(0.5 * scx_tess::DISPLAY_ANGLE);
    for (k, n) in mesh.normals.iter().enumerate() {
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let g = gap(n[i], n[j]);
            assert!(g <= most * (1.0 + 1e-9), "triangle {k}: normals {g} apart");
        }
    }
    assert!(
        mesh.triangles.len() < 4 * 2_420,
        "{} triangles",
        mesh.triangles.len()
    );
}

/// The sampled display mesh (row PF2598) of the bumped block: closed and outward as the
/// oracle checks, its volume within chord times area of the exact volume, every point of the
/// NURBS top on its surface, each triangle of the top within the chord of the surface at a
/// lattice of points over it (the less of the offset across the top's plane and the length to
/// the surface point Newton finds as the foot: each at least the distance), its stated sags
/// within the chord, and the same body twice the same mesh.
#[test]
fn a_sampled_display_mesh_of_a_nurbs_top_is_closed_and_near_its_surface() {
    use scx_tess::{DisplayMesh, display_mesh};
    let (body, top) = bumped();
    let acc = RelAccuracy::new(1e-10).unwrap();
    let stop = Stop::new();
    let vol = volume(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    let ar = area(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    let surface = body.face(top).unwrap().surface().clone();
    let uv_of = top_uv(top);
    let doc = Document::default();
    let flat = generate(Kind::Block, 0, 1).unwrap().draft;
    let flat = flat.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let plane = flat.face(top).unwrap().surface().clone();
    let p0 = plane.point(Point2::new(0.0, 0.0));
    let n: Vec3 = (plane.point(Point2::new(1.0, 0.0)) - p0)
        .cross(plane.point(Point2::new(0.0, 1.0)) - p0)
        .normalized()
        .unwrap()
        .into();
    // How far `p` lies from the top along the plane's normal: at least its distance.
    let off = |p: Point3| (p - surface.point(uv_of(p))).dot(n).abs();
    // The length from `p` to a point of the top, the foot Newton finds from across the plane:
    // at least the distance too, and near it where the top slopes (PF2912: the offset across
    // the plane reads up to a fifth more there).
    let near = |p: Point3| {
        let foot = surface
            .foot_near(p, uv_of(p), &mut Budget::unlimited(), &stop)
            .unwrap();
        off(p).min((surface.point(foot) - p).length())
    };
    let make = |chord: f64| -> DisplayMesh {
        display_mesh(&body, &spec(chord), &mut Budget::unlimited(), &stop)
            .unwrap()
            .0
    };
    for chord in [0.05, 0.005, 0.0005] {
        let mesh = make(chord);
        let m = oracle::Mesh {
            vertices: mesh.positions().iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles().to_vec(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "chord {chord}: {v:?}");
        let gap = oracle::volume_gap(&m, vol, oracle::chord_bound(chord, ar));
        assert!(gap.holds(), "chord {chord}: {gap:?}");
        for (f, s) in mesh.sag() {
            assert!(
                s.mm() <= chord * (1.0 + 1e-9),
                "chord {chord}: {f:?} sag {s:?}"
            );
        }
        let mut on_top = 0;
        let mut worst = 0.0_f64;
        for (k, t) in mesh.triangles().iter().enumerate() {
            if mesh.face_of()[k] != scx_tess::face_index(top) {
                continue;
            }
            on_top += 1;
            let [a, b, c] = t.map(|i| mesh.positions()[i as usize]);
            for p in [a, b, c] {
                assert!(off(p) <= 1e-12, "chord {chord}: corner {p:?} off the top");
            }
            for i in 0..=8 {
                for j in 0..=8 - i {
                    let (s, t) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                    worst = worst.max(near(a + (b - a) * s + (c - a) * t));
                }
            }
        }
        assert!(on_top >= 2, "chord {chord}: {on_top} triangles");
        assert!(
            worst <= chord,
            "chord {chord}: a triangle {worst} off the top"
        );
    }
    assert_eq!(make(0.005), make(0.005));
}

/// The seed-0 `kind` body of one wall face (a cylinder's or a sphere's, which crosses its
/// seam: its loop runs along the seam twice) with every curved face its exact NURBS form in
/// the same `uv`.
fn nurbs_one_wall(kind: Kind) -> Brep {
    let doc = Document::default();
    let found = generate(kind, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut d = generate(kind, 0, 1).unwrap().draft;
    for f in found.faces() {
        let uv = f.uv_box().unwrap();
        let rec = d.face_mut(f.id()).unwrap();
        if matches!(rec.surface, Surface::Plane(_)) {
            continue;
        }
        rec.surface = Surface::Nurbs(Arc::new(rec.surface.to_nurbs(&uv).unwrap()));
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The pin's sampled refinement splits the chart sides that would weld onto an inner side
/// across the seam (`mesher::sag::overlapping_seam_edges`), which its seam copies otherwise
/// make an edge of three triangles. The scx mesher keeps a seam's two copies one point each
/// ([`scx_tess`]'s loop weld), so no side is laid twice: a sampled display mesh of a NURBS
/// face that crosses its seam, a cylinder's and a sphere's with its poles, is closed and
/// manifold as the oracle checks, at chords from coarse to fine, its stated sags within each.
#[test]
fn a_sampled_display_mesh_across_a_nurbs_seam_is_closed() {
    use scx_tess::display_mesh;
    for kind in [Kind::Cylinder, Kind::Sphere] {
        let body = nurbs_one_wall(kind);
        let size = scx_tess::extent(&body);
        for share in [1e-2, 1e-3] {
            let chord = share * size;
            let (mesh, stats) =
                display_mesh(&body, &spec(chord), &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(stats.unmeshed.is_empty(), "{kind:?} {share}: {stats:?}");
            assert!(stats.lenient.is_empty(), "{kind:?} {share}: {stats:?}");
            let m = oracle::Mesh {
                vertices: mesh.positions().iter().map(|q| [q.x, q.y, q.z]).collect(),
                triangles: mesh.triangles().to_vec(),
            };
            let v = oracle::violations(&m, oracle::Limits::default());
            assert!(v.is_empty(), "{kind:?} {share}: {v:?}");
            for (f, s) in mesh.sag() {
                assert!(
                    s.mm() <= chord * (1.0 + 1e-9),
                    "{kind:?} {share}: {f:?} {s:?}"
                );
            }
        }
    }
}

#[test]
fn a_sampler_shares_a_nurbs_face_grid_and_gives_each_edge_its_own_samples() {
    // Every edge of the bumped block's NURBS top reads the top's grid: the sampler builds it
    // once and gives each edge what `sample_edge` gives it alone, charged the same (PF2649).
    let (body, top) = bumped();
    let mut asked = spec(0.01);
    asked = asked.with_angle(0.3).unwrap();
    let sampler = EdgeSampler::new(&body, &asked).unwrap();
    let stop = Stop::new();
    let mut on_top = 0;
    for e in body.edges() {
        on_top += usize::from(e.uses().any(|u| u.face().id() == top));
        let (mut alone, mut shared) = (Budget::unlimited(), Budget::unlimited());
        let a = sample_edge(e, &asked, &mut alone, &stop).unwrap();
        let b = sampler.sample(e.id(), &mut shared, &stop).unwrap();
        assert_eq!(a.params(), b.params());
        assert_eq!(a.points(), b.points());
        assert_eq!(a.chord(), b.chord());
        assert_eq!(alone.used(), shared.used());
    }
    assert_eq!(on_top, 4);
    // an id past the body's edges is refused by name
    let past = edge_id(EdgeIndex::new(u32::try_from(body.edge_slots()).unwrap()));
    let e = sampler
        .sample(past, &mut Budget::unlimited(), &stop)
        .unwrap_err();
    assert_eq!(e.name(), "no_edge");
    assert_eq!(
        e,
        TessError::Refused(TessRefusal::NoEdge {
            edge: scx_tess::edge_index(past)
        })
    );
    // a spec of another resolution is refused before any edge is read
    let coarse = Resolution::new(Length::from_mm(1e-3)).unwrap();
    let other = TessSpec::new(Length::from_mm(0.01), coarse).unwrap();
    assert!(matches!(
        EdgeSampler::new(&body, &other),
        Err(TessError::Refused(TessRefusal::Resolution { .. }))
    ));
}

/// PF2886: an edge's curve alone ([`sample_edge_curve`]) reads no face's grid: on the bumped
/// block, whose NURBS top asks its edges for shorter steps, each edge's curve samples are no
/// more than `sample_edge`'s, within the chord, on the curve, and charged no more; the top's
/// edges are charged less (no grid built).
#[test]
fn curve_samples_read_no_nurbs_face_grid() {
    let (body, top) = bumped();
    let asked = spec(0.01).with_angle(0.3).unwrap();
    let stop = Stop::new();
    let mut cheaper = 0;
    for e in body.edges() {
        let (mut alone, mut faced) = (Budget::unlimited(), Budget::unlimited());
        let c = sample_edge_curve(e, &asked, Proofs::Prove, &mut alone, &stop).unwrap();
        let w = sample_edge(e, &asked, &mut faced, &stop).unwrap();
        assert!(c.segments() <= w.segments(), "{}", e.id());
        assert!(c.chord() <= asked.chord());
        assert!(alone.used() <= faced.used());
        if e.uses().any(|u| u.face().id() == top) {
            cheaper += usize::from(alone.used() < faced.used());
        }
        let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        for (&t, &p) in c.params().iter().zip(c.points()) {
            assert_eq!(curve.point(t), p);
        }
    }
    assert_eq!(cheaper, 4);
}

/// The Sample arm of an edge's curve samples (`solidcore_tess::curve::curve_points`, the
/// pin's `mesher::edges::bisect`): on the lofted fuselage, whose rim and seam edges are closed
/// NURBS curves, and on the bumped block, under [`Proofs::Sample`] a NURBS edge is bisected
/// until the sag measured at each segment's quarter points holds the chord, and says so
/// ([`Owed::SampledEdgeChord`]); its points are the curve's at their parameters, inside the
/// interval in order, a closed edge gets at least four segments, and the curve read densely
/// between them stays within the chord (a check of the sampling on these smooth curves, not a
/// proof). Lines and conics take the site too (PF4335); Defer samples as Sample does, bit for bit
/// (a drawn curve's chord only sets how finely it is drawn).
#[test]
fn curve_samples_under_sample_bisect_a_nurbs_edge_and_say_so() {
    let fuselage = scx_record::read_text(
        include_str!("data/lofted_fuselage.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let (block, _) = bumped();
    let stop = Stop::new();
    let mut nurbs = 0;
    for (body, asked) in [
        (
            &fuselage,
            spec(0.5).with_angle(scx_tess::DISPLAY_ANGLE).unwrap(),
        ),
        (&fuselage, spec(0.05)),
        (&block, spec(0.01).with_angle(0.3).unwrap()),
    ] {
        for e in body.edges() {
            let run = |proofs: Proofs| {
                sample_edge_curve(e, &asked, proofs, &mut Budget::unlimited(), &stop).unwrap()
            };
            let (proved, deferred, sampled) =
                (run(Proofs::Prove), run(Proofs::Defer), run(Proofs::Sample));
            assert_eq!(proved.owed(), None);
            assert_eq!(deferred, sampled, "{}", e.id());
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                assert_eq!(sampled, proved);
                continue;
            };
            // Every curve kind takes the site since PF4335: a line is one segment as proved (no
            // face sets it a size here), a conic is bisected.
            if let scx_curve::Curve::Line(_) = curve {
                assert_eq!(sampled.points(), proved.points(), "{}", e.id());
                assert_eq!(sampled.owed(), Some(Owed::SampledEdgeChord), "{}", e.id());
                continue;
            }
            if !matches!(curve, scx_curve::Curve::Nurbs(_)) {
                assert_eq!(sampled.owed(), Some(Owed::SampledEdgeChord), "{}", e.id());
                assert!(sampled.chord() <= asked.chord(), "{}", e.id());
                continue;
            }
            nurbs += 1;
            assert_eq!(sampled.owed(), Some(Owed::SampledEdgeChord), "{}", e.id());
            assert!(sampled.chord() <= asked.chord(), "{}", e.id());
            let (lo, hi) = (interval.min(), interval.max());
            let [start, end] = e.ends();
            if start == end {
                assert!(sampled.segments() >= 4, "{}", e.id());
            }
            let mut params = vec![lo];
            params.extend_from_slice(sampled.params());
            params.push(hi);
            assert!(params.windows(2).all(|w| w[0] < w[1]), "{}", e.id());
            for (&t, &p) in sampled.params().iter().zip(sampled.points()) {
                assert_eq!(curve.point(t), p);
            }
            for w in params.windows(2) {
                let (a, b) = (curve.point(w[0]), curve.point(w[1]));
                for k in 1..32 {
                    let q = curve.point(w[0] + (w[1] - w[0]) * f64::from(k) / 32.0);
                    let d = to_segment(q, a, b);
                    assert!(
                        d <= asked.chord().mm() * (1.0 + 1e-9),
                        "{}: {d} past the chord",
                        e.id()
                    );
                }
            }
        }
    }
    assert!(nurbs >= 6, "{nurbs}");
}

/// The distance from `q` to the segment `a b`.
fn to_segment(q: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let t = if len2 > 0.0 {
        ((q - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    q.distance(a + ab * t)
}

/// PF2823: a lofted fuselage (scx-make's loft through fourteen circles, nose to tail over
/// 2 m, the centres climbing toward the tail: one NURBS wall of fourteen `v` spans between two
/// planar caps). Refined incrementally, each round inserting its points into the face's
/// triangulation and reading only the triangles it made, the mesh is closed, manifold and
/// outward with no fold, every face's stated bound is within the chord, the volume is within
/// chord times area of the body's, under the display angle no side's corner normals turn past
/// it, and the same body twice is the same mesh.
#[test]
fn a_lofted_fuselage_meshes_closed_within_the_chord() {
    let body = scx_record::read_text(
        include_str!("data/lofted_fuselage.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let acc = RelAccuracy::new(1e-9).unwrap();
    let stop = Stop::new();
    let vol = volume(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    let ar = area(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    for chord in [2.0, 0.5] {
        let mesh = mesh_of(&body, &spec(chord)).unwrap();
        let m = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "chord {chord}: {v:?}");
        let gap = oracle::volume_gap(&m, vol, oracle::chord_bound(chord, ar));
        assert!(gap.holds(), "chord {chord}: {gap:?}");
        for (f, b) in &mesh.chord_bound {
            assert!(
                b.mm() <= chord * (1.0 + 1e-9),
                "chord {chord}: {f:?} bound {b:?}"
            );
        }
    }
    let angled = spec(0.5).with_angle(scx_tess::DISPLAY_ANGLE).unwrap();
    let mesh = mesh_of(&body, &angled).unwrap();
    let most = 2.0 * scx_num::fmath::sin(0.5 * scx_tess::DISPLAY_ANGLE);
    for (k, n) in mesh.normals.iter().enumerate() {
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let g = gap(n[i], n[j]);
            assert!(g <= most * (1.0 + 1e-9), "triangle {k}: normals {g} apart");
        }
    }
    assert_eq!(mesh, mesh_of(&body, &angled).unwrap());
}
/// PF2851: the lofted fuselage (fourteen sections, and sixty-one in
/// `data/lofted_fuselage_61.txt`) shaped to [`scx_tess::MESH_MIN_ANGLE`]. Flipped to the
/// surface's Delaunay rule, the lattice's triangles span several cells round the body and fail
/// the chord, and refining them runs a front across the wall a column or two a round, past the
/// rounds a face has: that was a defect at chords 0.5 and 0.1. The face now holds the chord in
/// `uv` before any flip (the pin's order) and ends there when the rounds run out: every face is
/// meshed, closed and within the chord, and any triangle sharper than the angle is on a face
/// named unshaped with why. Shaped as the pin does it (PF1101: each point added is the
/// circumcentre's closest point on the surface, the pin's `project`; a point carried to `uv` by
/// the thin triangle's affine map alone landed beside the triangle's corners, was crowded, and
/// left 3,314 of the 61-section wall's 3,418 triangles at 0.003 rad at chord 2), no face is left
/// unshaped at any of the three chords, as the pin leaves none.
#[test]
fn a_lofted_fuselage_under_the_min_angle_meshes_or_names_its_unshaped_face() {
    let angle = scx_tess::MESH_MIN_ANGLE;
    let corner = |o: Vec3, a: Vec3, b: Vec3| {
        let (u, v) = (a - o, b - o);
        scx_num::fmath::atan2(u.cross(v).length(), u.dot(v))
    };
    for text in [
        include_str!("data/lofted_fuselage.txt"),
        include_str!("data/lofted_fuselage_61.txt"),
    ] {
        let body = scx_record::read_text(text, &Document::default(), scx_record::Limits::default())
            .unwrap();
        for chord in [2.0, 0.5, 0.1] {
            let shaped = spec(chord).with_min_angle(angle).unwrap();
            let (mesh, stats) =
                scx_tess::plan(&body, &shaped, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(
                stats.unmeshed.is_empty(),
                "chord {chord}: {:?}",
                stats.unmeshed
            );
            assert!(
                stats.unshaped.is_empty(),
                "chord {chord}: {:?}",
                stats.unshaped
            );
            let m = oracle::Mesh {
                vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
                triangles: mesh.triangles.clone(),
            };
            let v = oracle::violations(&m, oracle::Limits::default());
            assert!(v.is_empty(), "chord {chord}: {v:?}");
            for (f, b) in &mesh.chord_bound {
                assert!(
                    b.mm() <= chord * (1.0 + 1e-9),
                    "chord {chord}: {f:?} bound {b:?}"
                );
            }
            for (k, t) in mesh.triangles.iter().enumerate() {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize] - Point3::ORIGIN);
                let sharpest = corner(a, b, c).min(corner(b, c, a)).min(corner(c, a, b));
                let face = mesh.face_of[k];
                assert!(
                    sharpest >= angle
                        || stats
                            .unshaped
                            .iter()
                            .any(|u| u.face == face && !u.limits.is_empty()),
                    "chord {chord}: triangle {k} of {face:?} at {sharpest} not named"
                );
            }
        }
    }
}

/// The seed-0 block with its top a degree-2 net creased along two `u` knot lines `apart`
/// (each a double knot), a ridge raised between them, whose lines bow sideways in the face by
/// a tenth of its width (its middle `v` row moved along `u`), and the top face's id.
fn creased_pair(apart: f64) -> (Brep, FaceId) {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let Surface::Plane(plane) = rec.surface.clone() else {
        panic!("the block's top is a plane");
    };
    let flat = Surface::Plane(plane);
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let n: Vec3 = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap()
        .into();
    let a = 0.5 + apart;
    let ku = [0.0, 0.0, 0.0, 0.5, 0.5, a, a, 1.0, 1.0, 1.0];
    // The ridge's height at each `u` row: its slope turns at each crease.
    let ridge = [0.0, 0.5, 1.0, 1.0, 1.0, 0.5, 0.0];
    let kv = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let xu = greville(&ku, uv.x_min(), uv.x_max());
    let xv = greville(&kv, uv.y_min(), uv.y_max());
    let side = 0.1 * (uv.x_max() - uv.x_min());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        let inner = i > 0 && i + 1 < xu.len();
        for (j, &v) in xv.iter().enumerate() {
            let bow = if inner && j == 1 { side } else { 0.0 };
            let up = if j == 1 { H * ridge[i] } else { 0.0 };
            let p = at(u + bow, v) + n * up;
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(&ku, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(&kv, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
}

/// PF2880 (the fuselage skin of SolidCraft's aircraft, its C0 knot pairs 2.4e-6 of `u`
/// apart): two creases far closer than a lattice step, bowed sideways in the face. A lattice
/// point between them lies nearer each crease than the crease's chords sag, so a triangle
/// standing on such a chord with its corner there faces away from the surface, and its
/// centroid, and the next, only close in on the chord until one repeats (a defect, `Folded`).
/// The crease's side is halved instead: the top meshes closed and unfolded, within the chord.
#[test]
fn a_fold_on_a_creases_chord_halves_the_crease() {
    for apart in [1e-6, 1e-4] {
        let (body, top) = creased_pair(apart);
        for chord in [0.05, 0.005] {
            let mesh = mesh_of(&body, &spec(chord)).unwrap();
            let m = oracle::Mesh {
                vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
                triangles: mesh.triangles.clone(),
            };
            let v = oracle::violations(&m, oracle::Limits::default());
            assert!(v.is_empty(), "apart {apart} chord {chord}: {v:?}");
            for (f, b) in &mesh.chord_bound {
                assert!(
                    b.mm() <= chord * (1.0 + 1e-9),
                    "apart {apart} chord {chord}: {f:?} bound {b:?}"
                );
            }
            assert!(mesh.face_of.contains(&scx_tess::face_index(top)));
        }
    }
}

/// The seed-0 block with its top a degree-2 net creased along two `u` knot lines a hundredth of
/// its width apart (each a double knot), the strip between them pulled at its middle `v` row
/// back across the first line by `back` and up by `up`, in parts of the face's width (PF2901).
fn pulled_strip(back: f64, up: f64) -> Brep {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let Surface::Plane(plane) = rec.surface.clone() else {
        panic!("the block's top is a plane");
    };
    let flat = Surface::Plane(plane);
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let n: Vec3 = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap()
        .into();
    let a = 0.51;
    let ku = [0.0, 0.0, 0.0, 0.5, 0.5, a, a, 1.0, 1.0, 1.0];
    let kv = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let xu = greville(&ku, uv.x_min(), uv.x_max());
    let xv = greville(&kv, uv.y_min(), uv.y_max());
    let w = uv.x_max() - uv.x_min();
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            // The strip's own control row, the one between the two double knots.
            let (du, dz) = if i == 3 && j == 1 {
                (-back * w, up * w)
            } else {
                (0.0, 0.0)
            };
            let p = at(u + du, v) + n * dz;
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(&ku, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(&kv, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// PF2901 (the aircraft piece's skins, #813, under the deferred display plan): a triangle
/// folded over a crease's side whose third corner lies farther from the side's chord than the
/// chord sags is too big for its bend; it does not stand on a sagging chord (PF2880). Halving
/// that side only fanned it into folded halves, twice as many each round: here the budget of a
/// million units ran out after 35 s (a capture face reached 143k halved sides by round 18). It
/// takes its centroid instead, and the strip pulled back over its crease meshes closed within
/// the chord in a few hundred triangles.
#[test]
fn a_fold_far_from_a_creases_chord_takes_its_centroid() {
    let body = pulled_strip(0.05, 0.02);
    let chord = 0.2;
    let (plan, _) = scx_tess::display_plan(
        &body,
        &spec(chord),
        Proofs::Defer,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    )
    .unwrap();
    assert!(plan.unmeshed.is_empty(), "{:?}", plan.unmeshed);
    let mesh = plan.mesh();
    let m = oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    };
    let v = oracle::violations(&m, oracle::Limits::default());
    assert!(v.is_empty(), "{v:?}");
    assert!(mesh.triangles.len() < 2_000, "{}", mesh.triangles.len());
}

/// PF3401: a deferred display plan steps a NURBS face's edges at its sampled lattice's own
/// spacing where they run, not at the face's sharpest bend all along. The block's top bends
/// sharply over a narrow ridge near one side and gently elsewhere; under `Proofs::Defer` its
/// edges took the ridge's step everywhere (the sampled grid's one cell holds the face's
/// sharpest bend) and had more points than the proved plan's (552 against 407). Now no more
/// than the proved plan's, and fewer triangles.
#[test]
fn a_deferred_plans_nurbs_edges_are_spaced_as_its_lattice_where_they_run() {
    let (body, top) = bumped_by(
        (
            &[0.0, 0.0, 0.0, 0.05, 0.06, 1.0, 1.0, 1.0],
            &[0.0, 0.0, 1.0, 0.0, 0.0],
        ),
        (&[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], &[0.0, 1.0, 1.0, 0.0]),
    );
    let size = scx_tess::extent(&body);
    let s = spec(size * 1e-3)
        .with_angle(scx_tess::DISPLAY_ANGLE)
        .unwrap();
    let face = body.face(top).unwrap();
    let edges: Vec<EdgeIndex> = face
        .uses()
        .map(|u| scx_tess::edge_index(u.edge().id()))
        .collect();
    let points = |proofs| {
        let (p, _) =
            scx_tess::display_plan(&body, &s, proofs, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
        let mesh = p.mesh();
        let n: usize = mesh
            .edges
            .iter()
            .filter(|l| edges.contains(&l.edge))
            .map(|l| l.points.len())
            .sum();
        (n, mesh.triangles.len())
    };
    let (deferred, deferred_triangles) = points(Proofs::Defer);
    let (proved, proved_triangles) = points(Proofs::Prove);
    assert!(
        deferred <= proved,
        "deferred {deferred} points, proved {proved}"
    );
    assert!(
        deferred_triangles < proved_triangles,
        "deferred {deferred_triangles} triangles, proved {proved_triangles}"
    );
}

/// [`bumped`] with its top's net lowered `gap` along the plane's normal (raised where `gap` is
/// negative): the block's top edges stand `|gap|` off the top surface (the bump is nil at the edges), each of them, their
/// vertices and the top's uses of them recorded a quarter past that gap, as an import states
/// its tolerance with room.
fn bumped_below(gap: f64) -> (Brep, FaceId) {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    let (body, id) = bumped();
    let Surface::Nurbs(net) = body.face(id).unwrap().surface().clone() else {
        panic!("the top is a NURBS face");
    };
    let n: Vec3 = {
        let flat = generate(Kind::Block, 0, 1).unwrap().draft;
        let flat = flat
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let plane = flat.face(id).unwrap().surface().clone();
        let p0 = plane.point(Point2::new(0.0, 0.0));
        (plane.point(Point2::new(1.0, 0.0)) - p0)
            .cross(plane.point(Point2::new(0.0, 1.0)) - p0)
            .normalized()
            .unwrap()
            .into()
    };
    let points = net
        .points()
        .points()
        .iter()
        .map(|&[x, y, z]| [x - n.x * gap, y - n.y * gap, z - n.z * gap])
        .collect();
    let lowered = net
        .with_points(Net::new(net.points().nrows(), net.points().ncols(), points).unwrap())
        .unwrap();
    let stated = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1.25 * gap.abs())).unwrap(),
        basis: Basis::Stated,
    }));
    let mut d = body.into_draft();
    let rec = d.face_mut(id).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(lowered));
    let mut edges = Vec::new();
    for lp in &mut rec.loops {
        for u in &mut lp.uses {
            u.bound.clone_from(&stated);
            edges.push(u.edge);
        }
    }
    for e in edges {
        let g = d.edge_mut(e).unwrap();
        g.accuracy.clone_from(&stated);
        for v in g.ends {
            d.vertex_mut(v).unwrap().accuracy.clone_from(&stated);
        }
    }
    (
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0,
        id,
    )
}

/// PF3956: a NURBS face whose edges stand off its surface by more than the chord (an import's
/// stated gap; Z Chain Lower Mount's face 100 has an edge 2.85e-3 off it) is meshed by the
/// display plan under every mode. Under `Defer` and `Sample` its triangles at the edges are held
/// by the surface's bend, read from the surface's own point at each boundary corner's `uv` (the
/// pin's #18432). Read from the edge points, as before, they failed however small they were cut,
/// and the face was refused `Refinement`. The sag it shows carries the gap.
#[test]
fn a_sampled_plan_meshes_a_nurbs_face_whose_edges_stand_off_it() {
    let gap = 0.01;
    let chord = 0.4 * gap;
    let (body, top) = bumped_below(gap);
    let t = scx_tess::face_index(top);
    for proofs in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
        let (plan, _) = scx_tess::display_plan(
            &body,
            &spec(chord),
            proofs,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(plan.unmeshed.is_empty(), "{proofs:?}: {:?}", plan.unmeshed);
        let mesh = plan.mesh();
        assert!(mesh.face_of.contains(&t), "{proofs:?}");
        if proofs != Proofs::Prove {
            let (_, shown) = mesh.chord_bound.iter().find(|(f, _)| *f == t).unwrap();
            assert!(
                shown.mm() > chord && shown.mm() < 2.0 * gap,
                "{proofs:?}: {shown:?}"
            );
        }
    }
}

/// PF4015 / PF4016: the bound a plan shows for a face (`chord_bound`) is the most its mesh lies
/// off the face's surface, under every mode, on a face whose edges stand off it. Measured
/// densely: the distance to the nearest surface point from each of 45 points of every triangle
/// (its corners, points along its sides and inside), found by [`nearest`] from the point's `uv`
/// and checked against [`Surface::invert`]'s global nearest on every sixteenth triangle. The edges stand `gap` off (above
/// or below the surface), the chord from twice the gap to a tenth of it. Before, Defer and
/// Sample showed 0.81 to 0.99 of the gap (their readings missed the boundary corners and the
/// boundary sides, which carry the whole gap), and Prove showed its bend alone (about the
/// chord) with the mesh the whole gap off. The bound is also no more than the measured
/// distance and the chord, so it says how far off the mesh is.
#[test]
fn a_planned_faces_shown_bound_holds_its_mesh_off_its_surface_in_every_mode() {
    const N: u32 = 8;
    for (gap, chord) in [(0.01, 0.004), (-0.01, 0.004), (0.002, 0.004), (0.01, 0.001)] {
        let (body, top) = bumped_below(gap);
        let surface = body.face(top).unwrap().surface().clone();
        let t = scx_tess::face_index(top);
        for proofs in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
            let (plan, _) = scx_tess::display_plan(
                &body,
                &spec(chord),
                proofs,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(plan.unmeshed.is_empty(), "{proofs:?}: {:?}", plan.unmeshed);
            let mesh = plan.mesh();
            let shown = mesh
                .chord_bound
                .iter()
                .find(|(f, _)| *f == t)
                .unwrap()
                .1
                .mm();
            let face = plan.faces.iter().find(|f| f.face == t).unwrap();
            let lo = face
                .uv
                .iter()
                .fold(Point2::new(f64::MAX, f64::MAX), |m, q| {
                    Point2::new(m.x.min(q.x), m.y.min(q.y))
                });
            let hi = face
                .uv
                .iter()
                .fold(Point2::new(f64::MIN, f64::MIN), |m, q| {
                    Point2::new(m.x.max(q.x), m.y.max(q.y))
                });
            let mut most = 0.0_f64;
            for (k, tri) in face.triangles.iter().enumerate() {
                let [a, b, c] = tri.map(|i| mesh.positions[face.index[i as usize] as usize]);
                let [qa, qb, qc] = tri.map(|i| face.uv[i as usize]);
                for i in 0..=N {
                    for j in 0..=N - i {
                        let (wb, wc) = (f64::from(i) / f64::from(N), f64::from(j) / f64::from(N));
                        let x = a + (b - a) * wb + (c - a) * wc;
                        let near = qa + (qb - qa) * wb + (qc - qa) * wc;
                        let d = nearest(&surface, x, near, lo, hi);
                        if k % 16 == 0 && i == 1 && j == 1 {
                            // The local search checked against the surface's global nearest
                            // point: never nearer (it is a surface point), and here no farther.
                            let foot = surface
                                .invert(x, Some(near), None, &mut Budget::unlimited(), &Stop::new())
                                .unwrap()
                                .into_foot();
                            assert!(
                                d >= foot.distance - 1e-12 && d <= foot.distance + 1e-9,
                                "{d} {foot:?}"
                            );
                        }
                        most = most.max(d);
                    }
                }
            }
            let at =
                format!("gap {gap} chord {chord} {proofs:?}: shown {shown:e}, measured {most:e}");
            assert!(most >= gap.abs() * (1.0 - 1e-9), "{at}");
            // The corners' gap is read alike by both, to its rounding.
            assert!(shown >= most * (1.0 - 1e-12), "{at}");
            assert!(shown <= most + chord, "{at}");
        }
    }
}

/// The distance from `x` to the surface's point nearest it near `uv`: Gauss-Newton on
/// `(S(uv) - x) · S_u = (S(uv) - x) · S_v = 0` from `uv`, kept in `[lo, hi]`. A surface point, so
/// never nearer than the surface's nearest.
fn nearest(surface: &Surface, x: Point3, uv: Point2, lo: Point2, hi: Point2) -> f64 {
    use scx_nurbs::Approach;
    let mut q = uv;
    for _ in 0..8 {
        let jet = surface.jet::<1>(q, [Approach::Above; 2]);
        let (su, sv) = (jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
        let d = jet.point() - x.to_vec();
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (r, s) = (d.dot(su), d.dot(sv));
        let det = a * c - b * b;
        q = Point2::new(
            (q.x - (c * r - b * s) / det).clamp(lo.x, hi.x),
            (q.y - (a * s - b * r) / det).clamp(lo.y, hi.y),
        );
    }
    surface.point(q).distance(x)
}
