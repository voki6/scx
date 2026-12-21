// Written for solidcorex. Apache-2.0.
//! Row `PF2160`: valence-3 corners of three plane rounds with one odd round (the pin's
//! `mixed_saddle_passes`, #26824 with 88f26488b8 and 7b734a1394) build in two passes, the odd
//! round first; the corner is then a torus of the pair's radius about the odd round's axis.
//! The pin's tests `mixed_valence3_saddle_torus_exact_volume` and
//! `same_convexity_valence3_unequal_radii_exact_corners`, against Pappus closed forms.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{ExactRound, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn boxed(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    prism(
        &[
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ],
        lo[2],
        hi[2],
    )
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(e: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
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

/// The body passes scx's own Full check with no finding (undecided pairs pass with a
/// warning, as SolidCraft reads them).
fn assert_clean(b: &Brep, name: &str) {
    with_cx(|cx| {
        let r = scx_check::check(b, cx, Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid, "{name}");
        assert!(r.list.is_empty(), "{name}: {:?}", r.list);
    });
}

/// Faces, edges with a curve (a collapsed pole edge is not one of the pin's), vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [
        b.faces().count(),
        b.edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .count(),
        b.vertices().count(),
    ]
}

fn surfaces(b: &Brep, f: impl Fn(&Surface) -> bool) -> usize {
    b.faces().filter(|x| f(x.surface())).count()
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

fn built(body: &Brep, asks: &[BlendAsk], name: &str) -> Brep {
    with_cx(|cx| blend(body, asks, cx))
        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
        .done
        .body
}

/// `asks` blended on `body`, with its records: every made face is a face of the result, rounds
/// an edge of its own ask, and names the chain of `body`'s own plan that holds that edge as a
/// link of that ask; a made cylinder stands along the edge it names (row `PF5591` review: the
/// second pass carries the first pass's faces it keeps and both passes name their faces by the
/// asked edges' own plan links, the pin's `take_first_pass_faces` and `origin_pick`). Returns
/// the result and the asked edges some made face names.
fn blended_named(body: &Brep, asks: &[BlendAsk], name: &str) -> (Brep, Vec<EdgeId>) {
    let out = with_cx(|cx| blend(body, asks, cx)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let plan = scx_blend::plan(
        body,
        asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{name}: plan {e:?}"));
    let result = &out.done.body;
    let mut named = Vec::new();
    for m in &out.made {
        let face = result
            .face(m.face())
            .unwrap_or_else(|| panic!("{name}: made face {:?} is not in the body", m.face()));
        assert!(
            asks[m.ask()].edges.contains(&m.edge()),
            "{name}: face {:?} names edge {:?} outside its ask {}",
            m.face(),
            m.edge(),
            m.ask()
        );
        let chain = plan
            .chains()
            .get(m.chain())
            .unwrap_or_else(|| panic!("{name}: face {:?} names no plan chain", m.face()));
        // the plan joins tangent edges of different asks into one chain led by its first pick's
        // ask (row PF5591 review 1218zzB3): the chain's ask is the record's only where every
        // link is of that one ask
        let one_ask = chain
            .chain()
            .links()
            .iter()
            .all(|l| asks[m.ask()].edges.contains(&l.edge()));
        if one_ask {
            assert_eq!(
                chain.ask(),
                m.ask(),
                "{name}: face {:?} chain's ask",
                m.face()
            );
        }
        assert!(
            chain.chain().links().iter().any(|l| l.edge() == m.edge()),
            "{name}: face {:?} names chain {} without its edge {:?}",
            m.face(),
            m.chain(),
            m.edge()
        );
        named.push(m.edge());
        if let Surface::Cylinder(cy) = face.surface() {
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(m.edge()).map(scx_brep::Edge::shape)
            else {
                panic!("{name}: edge {:?} not in the operand", m.edge());
            };
            let along = curve.point(interval.max()) - curve.point(interval.min());
            let axis: Vec3 = cy.frame().z().into();
            assert!(
                axis.cross(along).length() <= 1e-9 * along.length(),
                "{name}: cylinder {:?} does not stand along its edge {:?}",
                m.face(),
                m.edge()
            );
        }
    }
    (out.done.body, named)
}

/// Every made face of `asks` on `body` that is a sphere is the sphere its record defines (row
/// `PF5630` review 1218zzBG: the fixed ball's face and its definition one analytic class, the
/// same centre and radius); returns how many there are.
fn spheres_as_defined(body: &Brep, asks: &[BlendAsk], name: &str) -> usize {
    let out = with_cx(|cx| blend(body, asks, cx)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    made_spheres_as_defined(&out, name)
}

/// [`spheres_as_defined`] on a result: a made sphere face's record is that sphere (centre and
/// radius to 1e-9), and a record that is a sphere makes a sphere face (review 1218zzBV).
fn made_spheres_as_defined(out: &Blended, name: &str) -> usize {
    let mut n = 0;
    for m in &out.made {
        let face = out.done.body.face(m.face()).map(|f| f.surface().clone());
        let Some(Surface::Sphere(face)) = face else {
            assert!(
                !matches!(m.blend().exact(), Some(ExactRound::Sphere(_))),
                "{name}: face {:?} is {face:?}, defined as a sphere",
                m.face()
            );
            continue;
        };
        let Some(ExactRound::Sphere(def)) = m.blend().exact() else {
            panic!(
                "{name}: sphere face {:?} defined as {:?}",
                m.face(),
                m.blend().exact()
            );
        };
        let gap = (def.frame().origin() - face.frame().origin()).length();
        let dr = (def.radius().mm() - face.radius().mm()).abs();
        assert!(
            gap <= 1e-9 && dr <= 1e-9,
            "{name}: face {:?} {gap} {dr}",
            m.face()
        );
        n += 1;
    }
    n
}

fn blended(body: &Brep, asks: &[BlendAsk], name: &str) -> Brep {
    blended_named(body, asks, name).0
}

const L: f64 = 30.0;
const W: f64 = 12.0;
const BACK_X: f64 = 25.0;
const H: f64 = 10.0;
const R: f64 = 2.0;

fn v_notch(deg: f64) -> Brep {
    let t = (0.5 * deg).to_radians();
    let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let p1 = [-L * ct, L * st];
    let p2 = [-L * ct, -L * st];
    let q1 = [p1[0] + W * st, p1[1] + W * ct];
    let q2 = [p2[0] + W * st, p2[1] - W * ct];
    prism(
        &[p1, [0.0, 0.0], p2, q2, [BACK_X, q2[1]], [BACK_X, q1[1]], q1],
        0.0,
        H,
    )
}

fn deltas(deg: f64, big_r: f64) -> (f64, f64, f64) {
    let t = (0.5 * deg).to_radians();
    let alpha = PI - 2.0 * t;
    let cot = scx_num::fmath::cos(t) / scx_num::fmath::sin(t);
    let dv_vert = H * big_r * big_r * (cot - 0.5 * alpha);
    let dv_legs = 2.0 * (L - big_r * cot) * R * R * (1.0 - 0.25 * PI);
    let dv_saddle =
        alpha * (big_r * R * R * (1.0 - 0.25 * PI) + R * R * R * (5.0 / 6.0 - 0.25 * PI));
    (dv_vert, dv_legs, dv_saddle)
}

/// Concave V-notches across acute, right and obtuse wedges, either side of the fold
/// (`R_fold = r sin(theta) / (1 - sin(theta))`, 1.24 at 45 degrees): an exact torus, the
/// pin's counts and the Pappus volume.
#[test]
fn notch_corners_are_exact_tori() {
    for (deg, radii) in [
        (30.0, &[1.0, 2.0, 3.0][..]),
        (45.0, &[1.0, 1.5, 2.0, 3.0]),
        (60.0, &[1.0, 2.0, 3.0]),
        (90.0, &[1.0, 2.0, 5.0]),
        (120.0, &[2.0, 3.0]),
    ] {
        let t = (0.5_f64 * deg).to_radians();
        let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        for &big_r in radii {
            let name = format!("notch {deg} R={big_r}");
            let b = v_notch(deg);
            let base = vol(&b);
            let e = [
                edge_at(&b, p(-0.5 * L * ct, 0.5 * L * st, H)),
                edge_at(&b, p(-0.5 * L * ct, -0.5 * L * st, H)),
                edge_at(&b, p(0.0, 0.0, 0.5 * H)),
            ];
            let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
            assert_clean(&out, &name);
            assert_eq!(counts(&out), [13, 31, 20], "{name}");
            assert_eq!(
                surfaces(&out, |s| matches!(s, Surface::Torus(_))),
                1,
                "{name}"
            );
            let (a, l, s) = deltas(deg, big_r);
            let want = base + a - l - s;
            assert!(
                rel(vol(&out), want) < 1e-9,
                "{name}: {} vs {want}",
                vol(&out)
            );
        }
    }
}

fn boss(deg: f64) -> (Brep, [EdgeId; 3]) {
    let t = (0.5 * deg).to_radians();
    let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let plate = boxed([-20.0, -35.0, -5.0], [60.0, 35.0, 0.0]);
    let kite = prism(
        &[
            [0.0, 0.0],
            [L * ct, -L * st],
            [L / ct, 0.0],
            [L * ct, L * st],
        ],
        0.0,
        H,
    );
    let b = with_cx(|cx| boolean(&plate, &kite, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let e = [
        edge_at(&b, p(0.5 * L * ct, -0.5 * L * st, 0.0)),
        edge_at(&b, p(0.5 * L * ct, 0.5 * L * st, 0.0)),
        edge_at(&b, p(0.0, 0.0, 0.5 * H)),
    ];
    (b, e)
}

/// A kite boss on a plate (two concave floor rounds `r`, one convex upright `R`) past the
/// fold: the saddle passes give the exact torus where the one-pass corner patch was 2.6e-4
/// (45 degrees, R = 2), 4.4e-4 (R = 3) and 2.0e-6 (60 degrees, R = 2) off the Pappus volume.
#[test]
fn boss_corners_past_the_fold_are_exact_tori() {
    for (deg, big_r) in [(45.0_f64, 2.0_f64), (45.0, 3.0), (60.0, 2.0)] {
        let name = format!("boss {deg} R={big_r}");
        let (b, e) = boss(deg);
        let base = vol(&b);
        let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
        assert_clean(&out, &name);
        assert_eq!(counts(&out), [15, 34, 22], "{name}");
        assert_eq!(
            surfaces(&out, |s| matches!(s, Surface::Torus(_))),
            1,
            "{name}"
        );
        let (a, l, s) = deltas(deg, big_r);
        let want = base - a + l + s;
        assert!(
            rel(vol(&out), want) < 1e-9,
            "{name}: {} vs {want}",
            vol(&out)
        );
    }
}

/// The boss below the fold (45 degrees, R = 1): both kernels keep the one pass, whose corner
/// face is the exact ring torus about the upright's axis (major `R + r`, minor `r`, row
/// `PF2253`) and meets the Pappus volume, as the pin's; the Coons fill of the same sides was
/// 4.1e-7 off it.
#[test]
fn boss_corner_below_the_fold_meets_pappus() {
    let (deg, big_r) = (45.0, 1.0);
    let (b, e) = boss(deg);
    let base = vol(&b);
    let out = built(
        &b,
        &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)],
        "boss below",
    );
    assert_clean(&out, "boss below");
    assert_eq!(counts(&out), [15, 34, 22]);
    assert_eq!(surfaces(&out, |s| matches!(s, Surface::Torus(_))), 1);
    let (a, l, s) = deltas(deg, big_r);
    let want = base - a + l + s;
    assert!(rel(vol(&out), want) < 1e-9, "{} vs {want}", vol(&out));
}

/// Same-convexity convex kites (top pair `r`, upright `R`) over the pin's wedges: `R > r` an
/// exact torus of major radius `R - r` (`[10, 22, 14]`, Pappus volume, no fitted face),
/// `R = r` the ball, `R < r` the tight corner bridged across the upright's arc (`[10, 21,
/// 13]`); the volume falls strictly as `R` grows.
#[test]
fn same_convexity_kite_corners() {
    let l = 40.0;
    for deg in [30.0_f64, 45.0, 60.0, 75.0, 90.0, 120.0, 150.0] {
        let t = (0.5 * deg).to_radians();
        let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        let mut last = f64::INFINITY;
        for big_r in [0.5_f64, 1.0, 2.0, 3.0, 4.0] {
            let name = format!("kite {deg} R={big_r}");
            let b = prism(
                &[
                    [0.0, 0.0],
                    [l * ct, -l * st],
                    [l / ct, 0.0],
                    [l * ct, l * st],
                ],
                0.0,
                H,
            );
            let e = [
                edge_at(&b, p(0.5 * l * ct, -0.5 * l * st, H)),
                edge_at(&b, p(0.5 * l * ct, 0.5 * l * st, H)),
                edge_at(&b, p(0.0, 0.0, 0.5 * H)),
            ];
            let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
            assert_clean(&out, &name);
            let v = vol(&out);
            assert!(v < last, "{name}: {v} not below {last}");
            last = v;
            if big_r > R {
                assert_eq!(counts(&out), [10, 22, 14], "{name}");
                assert_eq!(
                    surfaces(&out, |s| matches!(s, Surface::Nurbs(_))),
                    0,
                    "{name}"
                );
                let alpha = PI - 2.0 * t;
                let cot = ct / st;
                let want = H * l * l * scx_num::fmath::tan(t)
                    - H * big_r * big_r * (cot - 0.5 * alpha)
                    - 2.0 * (l - big_r * cot) * R * R * (1.0 - 0.25 * PI)
                    - alpha
                        * (big_r * R * R * (1.0 - 0.25 * PI)
                            - (R * R * R) * (5.0 / 6.0 - 0.25 * PI));
                assert!(rel(v, want) < 1e-9, "{name}: {v} vs {want}");
            } else {
                assert_eq!(counts(&out), [10, 21, 13], "{name}");
            }
        }
    }
}

/// The pin's kernel case: a cube corner rounded (2, 2, 3) is a 10-face body with an exact
/// torus corner (it was the 15-face setback fill, 1.3e-4 off).
#[test]
fn cube_corner_with_an_equal_pair_is_an_exact_torus() {
    let b = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let e = [
        edge_at(&b, p(10.0, 20.0, 20.0)),
        edge_at(&b, p(20.0, 10.0, 20.0)),
        edge_at(&b, p(20.0, 20.0, 10.0)),
    ];
    let (r, big_r) = (2.0_f64, 3.0_f64);
    let out = built(&b, &[ask(e[0], r), ask(e[1], r), ask(e[2], big_r)], "cube");
    assert_clean(&out, "cube");
    assert_eq!(counts(&out), [10, 22, 14]);
    let sp = 1.0 - 0.25 * PI;
    let want = 8000.0
        - 20.0 * big_r * big_r * sp
        - 2.0 * (20.0 - big_r) * r * r * sp
        - 0.5 * PI * (big_r * r * r * sp - (r * r * r) * (5.0 / 6.0 - 0.25 * PI));
    assert!(rel(vol(&out), want) < 1e-9, "{} vs {want}", vol(&out));
}

/// All-concave pocket corners (floor pair `r`, upright `R` either side of it) build valid
/// solids with the pin's counts; the larger upright round adds more material.
#[test]
fn pocket_corners_build() {
    let mut vols = Vec::new();
    for (big_r, want) in [(1.0_f64, [15, 33, 21]), (3.0, [15, 34, 22])] {
        let name = format!("pocket R={big_r}");
        let outer = boxed([0.0, 0.0, 0.0], [50.0, 50.0, 20.0]);
        let cavity = boxed([10.0, 10.0, 8.0], [40.0, 40.0, 20.0]);
        let b = with_cx(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let e = [
            edge_at(&b, p(25.0, 10.0, 8.0)),
            edge_at(&b, p(10.0, 25.0, 8.0)),
            edge_at(&b, p(10.0, 10.0, 14.0)),
        ];
        let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
        assert_clean(&out, &name);
        assert_eq!(counts(&out), want, "{name}");
        vols.push(vol(&b) - vol(&out));
    }
    assert!(vols[1] < vols[0], "{vols:?}");
}

/// Row `PF2308`: a D-shaped upright (the cylinder of radius 8 about `z` cut by the plane
/// `x = 4`) on a plate as a boss (`pocket` false: the upright's top at `z = 10`), or cut
/// into a block as a pocket open at its top (`pocket` true). The edges: the two upright
/// edges where the flat wall meets the round one (`y > 0`, then `y < 0`), each a corner's
/// `K`; the arc where the round wall meets the top `T` (`A`, rounded as a torus about the
/// upright's axis); the flat wall's line on `T` (`B`).
fn d_shape(pocket: bool) -> (Brep, [EdgeId; 4]) {
    const RC: f64 = 8.0;
    const D: f64 = 4.0;
    let (z0, z1) = if pocket { (-5.0, 5.0) } else { (-1.0, 10.0) };
    let c = with_cx(|cx| {
        scx_make::cylinder(
            &Frame::new(p(0.0, 0.0, z0), Vec3::Z, Vec3::X).unwrap(),
            mm(RC),
            mm(z1 - z0),
            cx,
        )
    })
    .unwrap()
    .body;
    let half = boxed([-30.0, -30.0, z0 - 1.0], [D, 30.0, z1 + 1.0]);
    let d = with_cx(|cx| boolean(&c, &half, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let b = if pocket {
        let blk = boxed([-20.0, -20.0, -10.0], [20.0, 20.0, 0.0]);
        with_cx(|cx| boolean(&blk, &d, BooleanOp::Subtract, cx))
    } else {
        let plate = boxed([-20.0, -20.0, -5.0], [20.0, 20.0, 0.0]);
        with_cx(|cx| boolean(&plate, &d, BooleanOp::Union, cx))
    }
    .unwrap()
    .body;
    let yk = (RC * RC - D * D).sqrt();
    let kz = if pocket { -2.5 } else { 5.0 };
    let e = [
        edge_at(&b, p(D, yk, kz)),
        edge_at(&b, p(D, -yk, kz)),
        edge_at(&b, p(-RC, 0.0, 0.0)),
        edge_at(&b, p(D, 0.0, 0.0)),
    ];
    (b, e)
}

/// Row `PF2308`: the D-shaped boss (`R` 1 and 0.5) and pocket (`R` 1) of `d_shape` with both
/// upright edges rounded `R` and the floor (or rim) arc and line rounded 2: each upright's
/// corner is a concave N x N corner whose `A` is a torus round (about the upright's axis, major 10) and
/// whose `B` is a cylinder. The ball rolling on `T` round `K` sweeps the ring torus about
/// `K`'s axis (major `R + 2`, minor 2), and the corner face is that torus, as the pin's: its
/// one-pass patch lies on it within 1e-12 (the pin's probe at ba1011fe0d). The pin's counts
/// and volumes (15 faces, 32 edges); the boss's corner was a Coons fill before this row.
#[test]
fn d_shape_corners_are_exact_tori() {
    for (pocket, big_r, pin) in [
        (false, 1.0, 9_659.140_579_378_962),
        (false, 0.5, 9_660.222_316_503_661),
        (true, 1.0, 15_148.999_088_720_999),
    ] {
        let name = format!("d-shape pocket {pocket} R={big_r}");
        let (b, e) = d_shape(pocket);
        let asks = [
            ask(e[0], big_r),
            ask(e[1], big_r),
            ask(e[2], R),
            ask(e[3], R),
        ];
        let out = built(&b, &asks, &name);
        assert_clean(&out, &name);
        assert_eq!(counts(&out)[..2], [15, 32], "{name}");
        // the floor arc's round and the two ring corners, each about its upright's axis
        let corners: Vec<_> = out
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Torus(t) if (t.major().mm() - (big_r + R)).abs() < 1e-12 => Some(*t),
                _ => None,
            })
            .collect();
        assert_eq!(corners.len(), 2, "{name}");
        let yk = ((8.0 - big_r) * (8.0 - big_r) - (4.0 - big_r) * (4.0 - big_r)).sqrt();
        for t in &corners {
            let o = t.frame().origin();
            let want = p(4.0 - big_r, yk.copysign(o.y), if pocket { -R } else { R });
            assert!((o - want).length() < 1e-9, "{name}: {o:?}");
            assert!((t.minor().mm() - R).abs() < 1e-12, "{name}");
            assert!(t.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12);
        }
        assert!(rel(vol(&out), pin) < 1e-9, "{name}: {} vs {pin}", vol(&out));
    }
}

/// The volume of an `lx x ly x h` plate whose corner at the origin's top has its two top edges
/// and its upright rounded `r` (the pin's #34256 closed form, generalised to a rectangle): the
/// rounds' rails clipped at the floor `z = 0` where `r > h`. Above `z = h - r` (or the floor)
/// each level is the rectangle less the ball's offsets; below it, the rectangle less the
/// upright's quarter-circle notch.
fn plate_corner(lx: f64, ly: f64, h: f64, r: f64) -> f64 {
    let a = (r - h).max(0.0);
    let h_top = r - a;
    let h_bot = (h - r).max(0.0);
    let bot = h_bot * (lx * ly - (1.0 - PI / 4.0) * r * r);
    let int_r =
        0.5 * (r * r * (PI / 2.0 - scx_num::fmath::asin(a / r)) - a * (r * r - a * a).sqrt());
    let int_r2 = r * r * h_top - (r * r * r - a * a * a) / 3.0;
    bot + h_top * (lx - r) * (ly - r) + (lx - r + ly - r) * int_r + (PI / 4.0) * int_r2
}

/// Row `PF5591` (the pin's #34256, `issue_34105_three_edges_at_thin_block_corner_round_past_
/// thickness`): the three edges at a top corner of a `10 x 10 x 3` block rounded `r` build
/// below the thickness (one pass, the ball) and at it (two passes: the upright first, then the
/// top pair and the arc it left, an eighth of a sphere), each Full clean to the closed form
/// [`plate_corner`]; so do all four top and four upright edges at `r = 3`. Just under the
/// thickness (`2.999955`, within the odd edge's ten tolerances) the saddle passes are taken and
/// a sliver of the upright's cylinder survives. Each made face is in the body and named by its
/// own edge, ask and chain ([`blended`]). The pin's `r = 3.5, 4, 5` (past the thickness, the
/// sphere clipped at the floor) are refused by scx's second pass: row `PF5630`.
#[test]
fn thin_block_corner_rounded_up_to_its_thickness() {
    for r in [2.0_f64, 2.9, 2.999_955, 3.0] {
        let b = boxed([0.0, 0.0, 0.0], [10.0, 10.0, 3.0]);
        let e = [
            edge_at(&b, p(5.0, 0.0, 3.0)),
            edge_at(&b, p(0.0, 5.0, 3.0)),
            edge_at(&b, p(0.0, 0.0, 1.5)),
        ];
        let name = format!("r {r}");
        let out = blended(&b, &[ask(e[0], r), ask(e[1], r), ask(e[2], r)], &name);
        assert_clean(&out, &name);
        let want = plate_corner(10.0, 10.0, 3.0, r);
        assert!(
            rel(vol(&out), want) < 1e-9,
            "{name}: {} vs {want}",
            vol(&out)
        );
    }
    let r = 3.0_f64;
    let b = boxed([0.0, 0.0, 0.0], [10.0, 10.0, 3.0]);
    let all: Vec<BlendAsk> = [
        p(5.0, 0.0, 3.0),
        p(10.0, 5.0, 3.0),
        p(5.0, 10.0, 3.0),
        p(0.0, 5.0, 3.0),
        p(0.0, 0.0, 1.5),
        p(10.0, 0.0, 1.5),
        p(10.0, 10.0, 1.5),
        p(0.0, 10.0, 1.5),
    ]
    .into_iter()
    .map(|q| ask(edge_at(&b, q), r))
    .collect();
    let out = blended(&b, &all, "all four corners");
    assert_clean(&out, "all four corners");
    // the pin's closed form at a = r - h = 0
    let int_r = 0.5 * r * r * (PI / 2.0);
    let int_r2 = r * r * 3.0 - r * r * r / 3.0;
    let side = 10.0 - 2.0 * r;
    let want = 3.0 * side * side + 4.0 * side * int_r + PI * int_r2;
    assert!(
        rel(vol(&out), want) < 1e-9,
        "all four: {} vs {want}",
        vol(&out)
    );
}

/// Row `PF5591`, SolidCraft #20516's plate (`10 x 24 x 1.5`) in its simplest form: the upright
/// at `(0, 24)` and the two top edges meeting it rounded `1.5`, the thickness, in one call. The
/// top rounds take the sides down to the bottom edges and the corner is an eighth of a sphere:
/// `343.423667765` ([`plate_corner`]; the pin's figure and the case's own derivation).
#[test]
fn plate_corner_rounded_at_its_thickness() {
    let b = boxed([0.0, 0.0, 0.0], [10.0, 24.0, 1.5]);
    let r = 1.5;
    let asks = [
        ask(edge_at(&b, p(0.0, 24.0, 0.75)), r),
        ask(edge_at(&b, p(5.0, 24.0, 1.5)), r),
        ask(edge_at(&b, p(0.0, 12.0, 1.5)), r),
    ];
    let out = blended(&b, &asks, "20516 plate");
    assert_clean(&out, "20516 plate");
    let want = plate_corner(10.0, 24.0, 1.5, r);
    assert!(rel(want, 343.423_667_764_616_25) < 1e-14);
    assert!(rel(vol(&out), want) < 1e-9, "{} vs {want}", vol(&out));
}

/// Row `PF5591` review: a saddle corner does not carry a crowded corner in the same selection.
/// A `20 x 20 x 5` plate's corner at the origin rounded `5` at its three edges is a saddle
/// corner (two passes); its far top corner, with its top edges rounded `3` and `4` and its
/// upright `6`, past the `5` upright (three radii: no saddle), takes that upright whole. The
/// pin refuses the selection (`NoRoom`; with the far corner alone too); so does scx, the
/// saddle corner beside it exempting nothing.
#[test]
fn a_saddle_corner_does_not_carry_a_crowded_corner_beside_it() {
    let b = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 5.0]);
    let saddle = [p(10.0, 0.0, 5.0), p(0.0, 10.0, 5.0), p(0.0, 0.0, 2.5)].map(|q| edge_at(&b, q));
    let far = [p(10.0, 20.0, 5.0), p(20.0, 10.0, 5.0), p(20.0, 20.0, 2.5)].map(|q| edge_at(&b, q));
    let far_asks = [ask(far[0], 3.0), ask(far[1], 4.0), ask(far[2], 6.0)];
    let mut asks: Vec<BlendAsk> = saddle.iter().map(|&e| ask(e, 5.0)).collect();
    asks.extend(far_asks.iter().cloned());
    for (name, asks) in [("both", &asks[..]), ("far alone", &far_asks[..])] {
        let e = with_cx(|cx| blend(&b, asks, cx)).err();
        assert!(
            e.as_ref().is_some_and(|e| e.kind() == ErrorKind::Refused),
            "{name}: {e:?}"
        );
    }
}

/// Row `PF5591` review (t2 1218zzAD): the three edges at the `10 x 10 x 3` block's corner in ONE
/// ask, in every order, name their faces by their own plan chains ([`blended_named`]) as they do
/// in three asks; just below the thickness (`2.999955`) the upright keeps a sliver of its
/// cylinder, named by the upright's chain, and at the thickness (`3`) it keeps none.
#[test]
fn a_corner_asked_as_one_names_each_face_by_its_own_chain() {
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    // whether the upright keeps a face: no matter below, a sliver just under, none at it
    for (r, keeps) in [
        (2.0_f64, None),
        (2.9, None),
        (2.999_955, Some(true)),
        (3.0, Some(false)),
    ] {
        let b = boxed([0.0, 0.0, 0.0], [10.0, 10.0, 3.0]);
        let e = [
            edge_at(&b, p(5.0, 0.0, 3.0)),
            edge_at(&b, p(0.0, 5.0, 3.0)),
            edge_at(&b, p(0.0, 0.0, 1.5)),
        ];
        let upright = e[2];
        let want = plate_corner(10.0, 10.0, 3.0, r);
        for order in orders {
            let name = format!("r {r} order {order:?}");
            let one = BlendAsk {
                edges: order.iter().map(|&k| e[k]).collect(),
                ..ask(e[0], r)
            };
            let (out, named) = blended_named(&b, &[one], &name);
            assert_clean(&out, &name);
            assert!(
                rel(vol(&out), want) < 1e-9,
                "{name}: {} vs {want}",
                vol(&out)
            );
            if let Some(keeps) = keeps {
                assert_eq!(
                    named.contains(&upright),
                    keeps,
                    "{name}: the upright's record (a sliver below the thickness, none at it)"
                );
            }
        }
    }
}

/// Row `PF5591` review (1218zzB3): the same corner with its top edge along x split at its
/// middle, the two halves picked in different asks. The plan joins the tangent halves into one
/// chain led by the first half's ask, so each face is named by the plan chain that holds its own
/// edge (link membership alone, the pin's `origin_pick`), with its ask from its own pick; just
/// under the thickness, where the upright keeps a sliver, in each grouping the review found
/// misnamed, with the one-ask and one-edge-each controls.
#[test]
fn a_split_corner_edge_names_each_half_by_the_chain_holding_it() {
    let r = 2.999_955;
    let mut b = boxed([0.0, 0.0, 0.0], [10.0, 10.0, 3.0]);
    let top = edge_at(&b, p(5.0, 0.0, 3.0));
    let Some(EdgeShape::Curve { interval, .. }) = b.edge(top).map(scx_brep::Edge::shape) else {
        panic!("the top edge along x is not a curve");
    };
    let mut draft = b.edit();
    draft.split_edge(top, interval.mid()).unwrap();
    b = draft.finish(&Document::default()).unwrap().0;
    // E1, E12, E10 and E2 of the review: the near half, the far half, the top along y, the upright
    let e = [
        edge_at(&b, p(2.5, 0.0, 3.0)),
        edge_at(&b, p(7.5, 0.0, 3.0)),
        edge_at(&b, p(0.0, 5.0, 3.0)),
        edge_at(&b, p(0.0, 0.0, 1.5)),
    ];
    let want = plate_corner(10.0, 10.0, 3.0, r);
    let groupings: [&[&[usize]]; 5] = [
        &[&[0], &[1, 2], &[3]],
        &[&[0, 2], &[1, 3]],
        &[&[1], &[0, 2], &[3]],
        &[&[0, 1, 2, 3]],
        &[&[0], &[1], &[2], &[3]],
    ];
    for grouping in groupings {
        let name = format!("split, r {r}, asks {grouping:?}");
        let asks: Vec<BlendAsk> = grouping
            .iter()
            .map(|g| BlendAsk {
                edges: g.iter().map(|&k| e[k]).collect(),
                ..ask(e[0], r)
            })
            .collect();
        let (out, named) = blended_named(&b, &asks, &name);
        assert_clean(&out, &name);
        assert!(
            rel(vol(&out), want) < 1e-9,
            "{name}: {} vs {want}",
            vol(&out)
        );
        assert!(
            e.iter().all(|x| named.contains(x)),
            "{name}: every picked edge names a face"
        );
    }
}

/// Row `PF5630` (the pin's `issue_34105_three_edges_at_thin_block_corner_round_past_thickness`,
/// past the thickness): the three edges at a top corner of a `10 x 10 x 3` block rounded
/// `r > 3` build in two passes. The second pass's arc (the foot the upright's round leaves on
/// the top) is a turned round as wide as the upright's cylinder, its ball's centre on the
/// axis: an eighth of a sphere, run on past the floor and cut there with the top rounds, as
/// the pin's sheet is trimmed at its crease. Each is Full clean, named by its own asks
/// ([`blended`]), `[7, 14, 9]` faces, edges and vertices as the pin's, and its volume the
/// closed form [`plate_corner`] (the pin's figures at 3.5, 4 and 5, probe at pin `ca90a33b45`);
/// so is `3.000001`, a millionth past. All four top and four upright edges at `3.5` build to
/// the pin test's closed form.
#[test]
fn thin_block_corner_rounded_past_its_thickness() {
    for (r, pin) in [
        (3.000_001_f64, None),
        (3.5, Some(246.823_735_774_199)),
        (4.0, Some(232.506_993_213_157)),
        (5.0, Some(202.358_512_023_676)),
    ] {
        let b = boxed([0.0, 0.0, 0.0], [10.0, 10.0, 3.0]);
        let e = [
            edge_at(&b, p(5.0, 0.0, 3.0)),
            edge_at(&b, p(0.0, 5.0, 3.0)),
            edge_at(&b, p(0.0, 0.0, 1.5)),
        ];
        let name = format!("r {r}");
        let asks = [ask(e[0], r), ask(e[1], r), ask(e[2], r)];
        let out = blended(&b, &asks, &name);
        assert_clean(&out, &name);
        assert_eq!(counts(&out), [7, 14, 9], "{name}");
        assert_eq!(spheres_as_defined(&b, &asks, &name), 1, "{name}");
        let want = plate_corner(10.0, 10.0, 3.0, r);
        if let Some(pin) = pin {
            assert!(
                rel(want, pin) < 1e-12,
                "{name}: closed form {want} vs pin {pin}"
            );
        }
        assert!(
            rel(vol(&out), want) < 1e-9,
            "{name}: {} vs {want}",
            vol(&out)
        );
    }
    let r = 3.5_f64;
    let b = boxed([0.0, 0.0, 0.0], [10.0, 10.0, 3.0]);
    let all: Vec<BlendAsk> = [
        p(5.0, 0.0, 3.0),
        p(10.0, 5.0, 3.0),
        p(5.0, 10.0, 3.0),
        p(0.0, 5.0, 3.0),
        p(0.0, 0.0, 1.5),
        p(10.0, 0.0, 1.5),
        p(10.0, 10.0, 1.5),
        p(0.0, 10.0, 1.5),
    ]
    .into_iter()
    .map(|q| ask(edge_at(&b, q), r))
    .collect();
    let out = blended(&b, &all, "all four corners at 3.5");
    assert_clean(&out, "all four corners at 3.5");
    assert_eq!(spheres_as_defined(&b, &all, "all four corners at 3.5"), 4);
    // the pin test's closed form, `a = r - h` past the thickness
    let a = r - 3.0;
    let int_r =
        0.5 * (r * r * (PI / 2.0 - scx_num::fmath::asin(a / r)) - a * (r * r - a * a).sqrt());
    let int_r2 = r * r * 3.0 - (r * r * r - a * a * a) / 3.0;
    let side = 10.0 - 2.0 * r;
    let want = 3.0 * side * side + 4.0 * side * int_r + PI * int_r2;
    assert!(
        rel(vol(&out), want) < 1e-9,
        "all four at 3.5: {} vs {want}",
        vol(&out)
    );
}

/// Row `PF5630` reviews 1218zzBG and 1218zzBV (t2): a solid frustum's top rim (radius 5 at the
/// floor, 3.5 at the top, 3 high) rounded `r = (3.5 + d)(0.5 + sqrt 1.25)`, whose plane setback is
/// `3.5 + d`: the round's foot on the top crosses the axis by `d`. Its feet are on a plane and a
/// cone, no ball fixed on the axis (the fixed ball is only the coaxial cylinder's as wide as the
/// ball, [`thin_block_corner_rounded_past_its_thickness`]), so its face is never a sphere its
/// definition is not. Short of the axis (`d = +4.99e-6`, `+5.01e-6`) the pin (`ca90a33b45`)
/// refuses (`Fillet Surface Computation Failure`), and so does scx. Past it the pin builds
/// (`-4.99e-6`: the top's sub-resolution disc gone, 2 faces, `131.846689078139`; `-5.01e-6`:
/// `131.846689505604`; `-7e-6`); scx refuses these today (row PF5694 builds them), and whatever
/// it builds there must have each made face agree with its definition (a sphere face only for a
/// sphere record of that centre and radius).
#[test]
fn a_frustum_rim_rounded_to_its_axis_names_no_sphere_it_does_not_define() {
    let doc = Document::default();
    for d in [4.99e-6, 5.01e-6, -4.99e-6, -5.01e-6, -7e-6] {
        let r = (3.5 + d) * (0.5 + 1.25_f64.sqrt());
        let b = made::cone(&Frame::WORLD, [mm(5.0), mm(3.5)], mm(3.0), &doc)
            .unwrap()
            .body;
        let rim = b
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let q = curve.point(interval.mid());
                    (q.z - 3.0).abs() < 1e-9 && (scx_num::fmath::hypot(q.x, q.y) - 3.5).abs() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .expect("the top rim");
        // short of the axis refused as the pin; past it a refusal is today's gap (PF5694)
        if let Ok(out) = with_cx(|cx| blend(&b, &[ask(rim, r)], cx)) {
            assert!(d < 0.0, "d {d:e}: built, the pin refuses");
            made_spheres_as_defined(&out, &format!("frustum d {d:e}"));
        }
    }
}

/// Two rounds end at a spline corner with a collapsed side. The
/// adjacent cylinder meets it along a planar trim. Disturb only the
/// interior controls, keeping the shared trim and its tangents.
#[test]
fn a_mixed_corner_meets_the_wall_only_at_its_boundary() {
    use scx_blend::{BlendOptions, TurnChoice, blend_with};
    use scx_brep::op::PlainCx;
    use scx_check::{Finding, Undecided};
    use scx_num::math::Affine;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = scx_record::read_text(
        include_str!("data/mixed_landing.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(25), EdgeId::from_raw(12)],
        size: Size::Radius(mm(0.25)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let body = blend_with(&b, &[ask], &options, cx).unwrap().done.body;
    let (corner, net) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), n)),
            _ => None,
        })
        .unwrap();
    let adjacent = body
        .face(corner)
        .unwrap()
        .uses()
        .filter(|u| {
            u.edge()
                .fins()
                .any(|g| matches!(body.face(g.face).unwrap().surface(), Surface::Cylinder(_)))
        })
        .count();
    assert_eq!(adjacent, 2);
    let mut points = net.points().clone();
    for row in 3..9 {
        for p in &mut points.row_mut(row).unwrap()[35..45] {
            p[2] += 0.005;
        }
    }
    let mut draft = body.edit();
    draft.face_mut(corner).unwrap().surface =
        Surface::Nurbs(std::sync::Arc::new(net.with_points(points).unwrap()));
    let pushed = draft.finish(&doc).unwrap().0;
    for map in [
        Affine::translation(Vec3::ZERO),
        Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap(),
        Affine::reflection(Point3::ORIGIN, Vec3::Y).unwrap(),
    ] {
        for (stock, clean) in [(&body, true), (&pushed, false)] {
            let mut draft = stock.edit();
            draft.transform(&map, &doc).unwrap();
            let moved = draft.finish(&doc).unwrap().0;
            let report = scx_check::faces_cross(&moved, cx).unwrap();
            // The plane at the pole is a separate pair. Check the
            // spline against each of its adjacent cylinders here.
            let pair = |a, b| {
                let wall = if a == corner {
                    b
                } else if b == corner {
                    a
                } else {
                    return false;
                };
                matches!(moved.face(wall).unwrap().surface(), Surface::Cylinder(_))
            };
            let crossing = report
                .list
                .iter()
                .any(|f| matches!(f, Finding::FacesCross { a, b, .. } if pair(*a,*b)));
            let undecided = report.undecided.iter().any(|f| matches!(f, Undecided::SsiRefused {a,b,..} | Undecided::FacesCross {a,b,..} | Undecided::FacesTangent {a,b,..} if pair(*a,*b)));
            assert_eq!(clean, !crossing && !undecided, "{report:?}");
        }
    }
}

/// The two rounds meet at a collapsed corner. A small unsigned
/// tangent angle can hide a reversal near the end of their common rib.
#[test]
fn the_transverse_tangent_keeps_its_side_up_to_a_collapsed_end() {
    use scx_blend::{BlendOptions, TurnChoice, blend_with};
    use scx_brep::UseGeom;
    use scx_nurbs::Approach;
    let doc = Document::default();
    let stock = scx_record::read_text(
        include_str!("data/turned_rib.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..Default::default()
    };
    for radius in [0.3, 0.35, 0.4] {
        let ask = BlendAsk {
            edges: vec![EdgeId::from_raw(18), EdgeId::from_raw(22)],
            size: Size::Radius(mm(radius)),
            section: Section::Circle,
        };
        let b = with_cx(|cx| blend_with(&stock, &[ask], &options, cx))
            .unwrap()
            .done
            .body;
        let mut ribs = 0;
        for face in b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        {
            for u in face.uses() {
                let edge = u.edge();
                let Some(other) = edge
                    .fins()
                    .filter_map(|fin| b.face(fin.face))
                    .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
                else {
                    continue;
                };
                let v = other.uses().find(|r| r.edge().id() == edge.id()).unwrap();
                let UseGeom::Pcurve {
                    curve: pc,
                    interval,
                } = u.geom()
                else {
                    panic!()
                };
                let UseGeom::Pcurve { curve: qc, .. } = v.geom() else {
                    panic!()
                };
                let mut sense = None;
                let mut gap = 0f64;
                for k in 1..256 {
                    let t = interval.min() + interval.length() * f64::from(k) / 256.;
                    let x = pc.point(t);
                    let y = qc.point(t);
                    let a = face.surface();
                    let b = other.surface();
                    let normal =
                        |s: &Surface, at| s.normal(at, [Approach::Above; 2]).unwrap().as_vec();
                    let dot = normal(a, x).dot(normal(b, y));
                    assert_eq!(
                        *sense.get_or_insert(dot > 0.),
                        dot > 0.,
                        "radius {radius}, t {t}"
                    );
                    gap = gap.max(a.point(x).distance(b.point(y)));
                }
                assert!(gap < doc.resolution().zone().mm() / 16.);
                ribs += 1;
            }
        }
        assert_eq!(ribs, 1);
    }
}

/// Check the new trim against the exact placed surface, including a
/// deformation in the interior that leaves the trim itself unchanged.
#[test]
fn the_placed_blend_stops_at_its_shared_trim() {
    use scx_blend::{BlendOptions, TurnChoice, blend_with};
    use scx_num::math::Affine;
    let doc = Document::default();
    let stock = scx_record::read_text(
        include_str!("data/turned_rib.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(18), EdgeId::from_raw(22)],
        size: Size::Radius(mm(0.35)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..Default::default()
    };
    let body = with_cx(|cx| blend_with(&stock, &[ask], &options, cx))
        .unwrap()
        .done
        .body;
    let (corner, net) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f, n)),
            _ => None,
        })
        .unwrap();
    let (edge, wall) = corner
        .uses()
        .find_map(|u| {
            let e = u.edge();
            let other = e
                .fins()
                .filter_map(|fin| body.face(fin.face))
                .find(|f| matches!(f.surface(), Surface::Procedural(_)))?;
            Some((e, other))
        })
        .unwrap();
    let pair = [(wall.id(), corner.id())];
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!()
    };
    let plane = scx_curve::plane_of::plane_of(&[(curve, *interval)], doc.resolution().zone().mm())
        .unwrap()
        .unwrap();
    let mut pts = net.points().clone();
    let [x, y, z] = *pts.get(pts.nrows() - 1, 0).unwrap();
    let n = plane.normal.as_vec();
    let shift = n * (-0.06 * (Point3::new(x, y, z) - plane.origin).dot(n).signum());
    let cols = pts.ncols();
    for i in 2..6 {
        for p in &mut pts.row_mut(i).unwrap()[cols / 3..cols * 2 / 3] {
            p[0] += shift.x;
            p[1] += shift.y;
            p[2] += shift.z;
        }
    }
    let mut edit = body.edit();
    edit.face_mut(corner.id()).unwrap().surface =
        Surface::Nurbs(std::sync::Arc::new(net.with_points(pts).unwrap()));
    let changed = edit.finish(&doc).unwrap().0;
    for map in [
        Affine::translation(Vec3::ZERO),
        Affine::translation(Vec3::new(1_000., -10., 485.4)),
        Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap(),
        Affine::reflection(Point3::ORIGIN, Vec3::Y).unwrap(),
    ] {
        for (original, valid) in [(&body, true), (&changed, false)] {
            let mut draft = original.edit();
            draft.transform(&map, &doc).unwrap();
            let out = draft.finish(&doc).unwrap().0;
            let mut work = Budget::new(8_000_000);
            let (bad, owed) =
                scx_check::faces_cross_pairs(&out, &pair, &mut work, &Stop::new()).unwrap();
            assert_eq!(bad.is_empty() && owed.is_empty(), valid);
            if valid {
                // The two rails and the traced ends fit in one
                // shared allowance, without a separate pair search.
                let mut shared = Budget::new(8192);
                let reversed = [(corner.id(), wall.id())];
                let (bad, owed) =
                    scx_check::faces_cross_pairs(&out, &reversed, &mut shared, &Stop::new())
                        .unwrap();
                assert!(bad.is_empty() && owed.is_empty());
                assert_eq!(shared.used(), work.used());
                let mut limited = Budget::new(1);
                let (bad, owed) =
                    scx_check::faces_cross_pairs(&out, &pair, &mut limited, &Stop::new()).unwrap();
                assert!(!bad.is_empty() || !owed.is_empty());
                let halt = Stop::new();
                halt.set();
                assert!(
                    scx_check::faces_cross_pairs(&out, &pair, &mut Budget::unlimited(), &halt)
                        .is_err()
                );
            }
        }
    }
}
