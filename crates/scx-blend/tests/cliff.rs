// Written for solidcorex. Apache-2.0.
//! A cliff join against closed forms (row `BL12`'s truth). A stepped block: a plate 10 x 10 x
//! 5 with a riser 10 x 6 x 5 on its back, a V-notch cut through the plate from `(3, 0)` and
//! `(7, 0)` to an apex at `(5, 4)` on the riser's foot. The concave step edge `y = 4, z = 5`
//! is split at the apex into two edges whose ledges are pinched apart by the notch walls;
//! rounding both at `r` is a cliff join. Each round runs on onto its notch wall and is cut
//! by it, the two cuts meeting on the riser at `(5, 4, 5 + r)`, where the notch's apex edge,
//! run on up the riser, ends. The body gains the round's spandrel `10 r² (1 - π/4)` less
//! the part of it over the notch, `∫₀ʳ (r - u)(r - sqrt(r² - u²)) du = r³ (5/6 - π/4)` (the
//! notch is `r - u` wide at `u` from the ledge rail): `V = 800 - 40 + 10 r² (1 - π/4) -
//! r³ (5/6 - π/4)`. A half-notch with one wall at `x = 5` loses half that overlap. A cliff
//! whose wall is curved stays refused, naming row `BL12`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerAt, CornerChoice, CornerKind, CornerRoute, InsertError,
    JoinKind, Size, blend, blend_with, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn prism(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// The plate with `segs` as its outline, united with the riser on its back.
fn stepped(segs: Vec<Segment>) -> Brep {
    let base = prism(segs, 0.0, 5.0);
    let riser = prism(
        polygon(&[[0.0, 4.0], [10.0, 4.0], [10.0, 10.0], [0.0, 10.0]]),
        5.0,
        10.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&base, &riser, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The V-notch: walls from `(3, 0)` and `(7, 0)` to the apex `(5, 4)`.
fn notched() -> Brep {
    stepped(polygon(&[
        [0.0, 0.0],
        [3.0, 0.0],
        [5.0, 4.0],
        [7.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]))
}

/// The half-notch: a wall from `(3, 0)` to the apex and one along `x = 5`.
fn half_notched() -> Brep {
    stepped(polygon(&[
        [0.0, 0.0],
        [3.0, 0.0],
        [5.0, 4.0],
        [5.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]))
}

/// The left wall an arc about `(8, 0)` of radius 5 from `(3, 0)` to the apex.
fn arc_notched() -> Brep {
    let mut segs = vec![
        Segment::line(p2(0.0, 0.0), p2(3.0, 0.0)),
        Segment::arc(p2(8.0, 0.0), p2(3.0, 0.0), p2(5.0, 4.0), Sense::Reversed),
    ];
    segs.extend(polygon(&[
        [5.0, 4.0],
        [7.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]));
    segs.pop();
    segs.push(Segment::line(p2(0.0, 10.0), p2(0.0, 0.0)));
    stepped(segs)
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

/// The step's two edges, either side of the apex.
fn step(body: &Brep) -> [EdgeId; 2] {
    [
        edge_at(body, Point3::new(2.5, 4.0, 5.0)),
        edge_at(body, Point3::new(7.5, 4.0, 5.0)),
    ]
}

fn asks(body: &Brep, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: step(body).to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn run(body: &Brep, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &asks(body, r), &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The spandrel over a notch `r - u` wide at `u` from the ledge rail.
fn overlap(r: f64) -> f64 {
    r * r * r * (5.0 / 6.0 - PI / 4.0)
}

/// The vertex at `q`, and how many edges meet there.
fn degree_at(b: &Brep, q: Point3) -> usize {
    let v = b
        .vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .unwrap_or_else(|| panic!("no vertex at {q:?}"));
    v.edges().count()
}

#[test]
fn the_step_is_a_cliff_join_this_row_builds() {
    let body = notched();
    let asks = asks(&body, 1.0);
    let p = plan(
        &body,
        &asks,
        mm(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let cliffs: Vec<_> = p
        .corners()
        .iter()
        .filter(|c| c.kind() == CornerKind::Join(JoinKind::Cliff))
        .collect();
    assert_eq!(cliffs.len(), 1);
    assert_eq!(cliffs[0].others().len(), 3);
    assert!(matches!(
        classify(&body, &p, &asks, cliffs[0], &BlendOptions::default()),
        CornerRoute::Built(_)
    ));
    // the step's join runs its rounds on: an explicit setback corner, blend-wide or picked at
    // the join, is not refused there (row `PF5890`; the crossed cliff Auto mitres is,
    // `bevel_split_ends`) and builds Auto's body
    let auto = run(&body, 1.0).unwrap().done.body;
    let whole = BlendOptions {
        corner: CornerChoice::Setback,
        ..BlendOptions::default()
    };
    let picked = BlendOptions {
        corner_at: vec![CornerAt {
            vertex: cliffs[0].vertex(),
            corner: CornerChoice::Setback,
        }],
        ..BlendOptions::default()
    };
    for opts in [whole, picked] {
        assert_eq!(
            classify(&body, &p, &asks, cliffs[0], &opts),
            CornerRoute::Built(scx_blend::CornerEvent::Join(JoinKind::Cliff)),
            "{opts:?}"
        );
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let set = blend_with(&body, &asks, &opts, &mut cx).unwrap().done.body;
        assert_eq!(set.faces().count(), auto.faces().count(), "{opts:?}");
        assert_eq!(vol(&set).to_bits(), vol(&auto).to_bits(), "{opts:?}");
    }
}

#[test]
fn a_cliff_join_cuts_both_rounds_on_the_notch_walls() {
    let body = notched();
    let (v0, f0, e0) = (
        body.vertices().count(),
        body.faces().count(),
        body.edges().count(),
    );
    for r in [0.5, 1.0, 2.0] {
        let out = run(&body, r).unwrap();
        let b = &out.done.body;
        sound(b);
        close(vol(b), 760.0 + 10.0 * r * r * (1.0 - PI / 4.0) - overlap(r));
        // two round faces; the step's two edges out, four rails and four ribs in; the apex
        // and the step's two ends out, the rails' seven ends in
        assert_eq!(b.faces().count(), f0 + 2);
        assert_eq!(b.edges().count(), e0 - 2 + 8);
        assert_eq!(b.vertices().count(), v0 - 3 + 7);
        // the cuts meet on the riser, where the apex edge ends: rails, ribs and apex
        assert_eq!(degree_at(b, Point3::new(5.0, 4.0, 5.0 + r)), 5);
        assert_eq!(degree_at(b, Point3::new(5.0 - r / 2.0, 4.0 - r, 5.0)), 3);
        assert_eq!(degree_at(b, Point3::new(5.0 + r / 2.0, 4.0 - r, 5.0)), 3);
    }
}

#[test]
fn a_half_notch_cuts_one_round_square() {
    let body = half_notched();
    for r in [0.5, 1.0, 2.0] {
        let out = run(&body, r).unwrap();
        let b = &out.done.body;
        sound(b);
        close(
            vol(b),
            780.0 + 10.0 * r * r * (1.0 - PI / 4.0) - overlap(r) / 2.0,
        );
        assert_eq!(degree_at(b, Point3::new(5.0, 4.0, 5.0 + r)), 5);
    }
}

#[test]
fn a_cliff_join_is_the_same_bytes_twice() {
    let body = notched();
    let (a, b) = (run(&body, 1.0).unwrap(), run(&body, 1.0).unwrap());
    assert_eq!(
        scx_record::encode(&a.done.body).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
}

#[test]
fn a_curved_cliff_stays_refused() {
    let body = arc_notched();
    let asks = asks(&body, 1.0);
    let p = plan(
        &body,
        &asks,
        mm(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let cliff = p
        .corners()
        .iter()
        .find(|c| c.kind() == CornerKind::Join(JoinKind::Cliff))
        .unwrap();
    assert!(matches!(
        classify(&body, &p, &asks, cliff, &BlendOptions::default()),
        CornerRoute::Unsupported { row: "BL12", .. }
    ));
    let err = run(&body, 1.0).unwrap_err();
    assert!(matches!(err, InsertError::Corner { .. }), "{err:?}");
    assert_eq!(err.row(), Some("BL12"));
}
