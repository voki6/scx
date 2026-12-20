// Written for solidcorex. Apache-2.0.
//! Ends that run out on a smooth face at an end face (row `BL35`) against closed forms.
//!
//! A box 40 × 40 × 20 joined with a cylinder `R = 12` stood on its side face about
//! `(40, 20)`: the round on the cylinder's exposed bottom half circle runs out at both ends,
//! where the bottom (one face across box and boss) runs on past the vertex and the round
//! ends on the box's side plane `x = 40` through the axis. The round removes its corner
//! section over exactly half a revolution, by Pappus `A π (R − x̄)` with
//! `A = (1 − π/4) r²` and the section's centroid `x̄ = r (5/6 − π/4) / (1 − π/4)` in from
//! the wall. (The half circle is two edges, split at the cylinder's seam; the round takes
//! both, a tangent chain.)
//!
//! Each body passes the check as a solid, a repeat run gives the same record bytes, and the
//! run-out corners route to the end face's cut.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, Blended, CornerEvent, CornerKind, CornerRoute, EndKind, GeomError, InsertError, Size,
    blend, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn unite(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn rect(x: f64, y: f64) -> Vec<Segment> {
    let c = [q(0.0, 0.0), q(x, 0.0), q(x, y), q(0.0, y)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// The box with the cylinder `R = 12`, 40 high, on its side face about `(40, 20)`.
fn boss() -> Brep {
    let block = extrude(rect(40.0, 40.0), 0.0, 20.0);
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 20.0), 12.0, Sense::Forward)],
        0.0,
        40.0,
    );
    unite(&block, &cyl)
}

/// The edge whose curve passes nearest `at` at its middle.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - at).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {at:?}");
    best.1.unwrap()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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

/// Blends `asks` twice: both runs pass the check as solids and give the same record bytes.
fn twice(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let a = run(body, asks).unwrap().done.body;
    let b = run(body, asks).unwrap().done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

/// Every run-out corner of `asks` on `body` routes to the end face's cut, and there is one.
fn routes_built(body: &Brep, asks: &[BlendAsk]) {
    let pl = plan(
        body,
        asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut seen = 0;
    for c in pl.corners() {
        if matches!(c.kind(), CornerKind::End(EndKind::RunsOut)) {
            seen += 1;
            let route = classify(body, &pl, asks, c, &scx_blend::BlendOptions::default());
            assert!(
                matches!(
                    route,
                    CornerRoute::Built(CornerEvent::End(EndKind::RunsOut))
                ),
                "{route:?}"
            );
        }
    }
    assert!(seen > 0, "no run-out corner");
}

#[test]
fn a_round_on_a_boss_s_bottom_half_circle_runs_out_onto_the_box_side() {
    let body = boss();
    let before = vol(&body);
    let s = core::f64::consts::FRAC_1_SQRT_2 * 12.0;
    let halves = vec![
        edge_at(&body, p(40.0 + s, 20.0 - s, 0.0)),
        edge_at(&body, p(40.0 + s, 20.0 + s, 0.0)),
    ];
    for r in [0.5, 0.8, 2.0] {
        let asks = [BlendAsk {
            edges: halves.clone(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        routes_built(&body, &asks);
        let out = twice(&body, &asks);
        // each half of the rail has one place on the end face, proved
        assert!(out.vertices().all(|v| v.accuracy().is_none()), "r {r}");
        let area = (1.0 - FRAC_PI_4) * r * r;
        let inset = r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
        let removed = area * PI * (12.0 - inset);
        let got = before - vol(&out);
        assert!(
            (got - removed).abs() <= 1e-7 * before,
            "r {r}: {got} != {removed}"
        );
    }
}

fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(q(a.0, a.1), q(b.0, b.1))
        })
        .collect()
}

/// The pin's `round_end_past_side_edge.rs` blocks: a step (the profile below, 20 deep) whose
/// raised top-front edge is rounded `r`, and the same with its lower part sheared (its left
/// end then the plane `x + y = 12` and its riser `x + y = 32`). At the step the end face is
/// the riser, whose side edge on the front face is 2 long: a round of `r <= 2` crosses it
/// (the cliff's cut), and a larger one's front rail crosses only that edge's line, below its
/// end, where the cut beyond the lower top is a face of its own on the riser's plane (row
/// `BL35s`, the spoke end). Either way the round removes its section `A = (1 - pi/4) r^2`
/// between two parallel end planes 20 apart: `20 A`.
#[test]
fn a_run_out_rail_crossing_its_side_edge_s_line_past_its_end_grows_the_end_face() {
    let step = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 10.0),
        (20.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    let sheared = [
        (12.0, 0.0),
        (52.0, 0.0),
        (42.0, 10.0),
        (22.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    for profile in [step, sheared] {
        for r in [1.5, 2.5, 3.0, 4.0, 6.0] {
            let b = extrude(poly(&profile), 0.0, 20.0);
            let e = edge_at(&b, p(10.0, 12.0, 0.0));
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let before = vol(&b);
            let want = 20.0 * r * r * (1.0 - FRAC_PI_4);
            let got = before - vol(&twice(&b, &[ask]));
            assert!(
                (got - want).abs() <= 1e-9 * before,
                "r {r}: {got} vs {want}"
            );
        }
    }
}

/// A wall 200 x 20 x 8 with a bar on its side, the bar's end face slanted: it meets the wall
/// along the line from `(40 - 10 k, 0)` to `(40, 10)`. The round of radius 2 in the edge the
/// bar's top makes with the wall has its wall rail 2 above the bar, so it passes the vertex
/// `(40, 10)` and ends on that line run on, at `x = 40 + 2 k`.
fn slant(k: f64) -> (Brep, Result<Blended, InsertError>) {
    let wall = [(-100.0, 0.0), (100.0, 0.0), (100.0, 20.0), (-100.0, 20.0)];
    let wall = extrude(poly(&wall), 8.0, 16.0);
    let bar = [
        (-60.0, 0.0),
        (40.0 - 10.0 * k, 0.0),
        (40.0, 10.0),
        (-60.0, 10.0),
    ];
    let body = unite(&wall, &extrude(poly(&bar), 0.0, 8.0));
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(-10.0, 10.0, 8.0))],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let got = run(&body, &[ask]);
    (body, got)
}

/// Row `PF853`: a rail that ends on its side edge's line run on past the vertex is proved to
/// meet it once, as far as the rail was traced (12.2 mm past the vertex at `k = 6`). A rail that
/// would end further on is traced on to it within the edge's range past the vertex, where the
/// secant through its sides owes the crossing (to `k = 9`, 18 mm on; the pin builds to `k = 7`
/// and fails `k = 8`, "Vertex Computation Failure", where the volume is the same closed form).
/// One the slant takes back further inside the vertex than the trace ran past it is found going
/// back from there (`k = -3.1`, as the pin, to `k = -5`, 10 mm inside; at `k = -6` the slant
/// meets the wall's end).
#[test]
fn a_rail_s_end_past_its_side_edge_s_vertex_is_proved_as_far_as_it_was_traced() {
    let area = 4.0 * (1.0 - FRAC_PI_4);
    for k in [
        -5.0, -4.0, -3.1, -2.0, -1.0, 0.0, 1.0, 3.5, 5.0, 6.0, 7.0, 8.0, 9.0,
    ] {
        let (body, got) = slant(k);
        let out = got.unwrap().done.body;
        let owed = scx_brep::op::sampled_warnings(&out);
        assert!(owed.is_empty(), "k {k}: {owed:?}");
        let want = 100.0 * area + k * 8.0 * (5.0 / 6.0 - FRAC_PI_4);
        let got = vol(&out) - vol(&body);
        assert!((got - want).abs() <= 1e-9 * want, "k {k}: {got} vs {want}");
    }
}

/// The slant's wall with the bar's end a convex cylinder of radius 10.5 about `(40, 0)`
/// instead: the round of radius 2 has its wall rail at `y = 12`, above the cylinder's highest
/// line `y = 10.5`, so that rail never meets the end face's surface and the round would run
/// on past it. It is refused `PassesOverEndFace` (the pin's
/// `largest_ball_ending_on_end_face`). The radius whose wall rail still meets the cylinder,
/// `0.5` less the fit margin, is not named: the round at it is refused (passing over the end
/// face again, its own fit a rounding above it), so no size is (row `PF3343`).
#[test]
fn a_rail_passing_over_its_end_face_is_refused_naming_no_size() {
    let wall = [(-100.0, 0.0), (100.0, 0.0), (100.0, 20.0), (-100.0, 20.0)];
    let wall = extrude(poly(&wall), 8.0, 16.0);
    let (c, rad) = (q(40.0, 0.0), 10.5);
    let top = q(40.0 + (rad * rad - 100.0_f64).sqrt(), 10.0);
    let bar = vec![
        Segment::line(q(-60.0, 0.0), q(40.0 + rad, 0.0)),
        Segment::arc(c, q(40.0 + rad, 0.0), top, Sense::Forward),
        Segment::line(top, q(-60.0, 10.0)),
        Segment::line(q(-60.0, 10.0), q(-60.0, 0.0)),
    ];
    let body = unite(&wall, &extrude(bar, 0.0, 8.0));
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(0.5 * (top.x - 60.0), 10.0, 8.0))],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let got = run(&body, core::slice::from_ref(&ask));
    let Err(InsertError::Geom {
        cause: GeomError::PassesOverEndFace { fits, .. },
        ..
    }) = got
    else {
        panic!("{:?}", got.err());
    };
    assert_eq!(fits, 0.0, "names no size");
    // the wall rail at the cylinder's top line, less a thousand of the zone: refused
    let at_fit = BlendAsk {
        size: Size::Radius(mm(0.490_000_000_000_622_94)),
        ..ask
    };
    let fit = run(&body, &[at_fit]);
    assert!(
        matches!(
            fit,
            Err(InsertError::Geom {
                cause: GeomError::PassesOverEndFace { .. },
                ..
            })
        ),
        "{:?}",
        fit.err()
    );
}

/// The same past the vertex of a circle (the pin's `556` fillet): the round of radius 0.5 in
/// the box's edge `x = 40, z = 0` ends on the boss. Its rail on the bottom, `x = 39.5`, passes
/// the vertex `(40, 8)` and ends on the boss's circle run on, half a millimetre past it.
#[test]
fn a_rail_s_end_past_its_side_circle_s_vertex_is_proved() {
    let body = boss();
    let r = 0.5;
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(40.0, 4.0, 0.0))],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let out = run(&body, &[ask]).unwrap().done.body;
    // the cut on the boss is a fitted curve, which owes its own proof; the rail's end owes none
    let owed = scx_brep::op::sampled_warnings(&out);
    assert!(
        owed.iter().all(|w| !matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::RailEnd | Owed::RailMeetings
            }
        )),
        "{owed:?}"
    );
    let end = p(39.5, 20.0 - (144.0_f64 - 0.25).sqrt(), 0.0);
    let v = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .min_by(|a, b| (*a - end).length().total_cmp(&(*b - end).length()))
        .unwrap();
    assert!((v - end).length() <= 1e-9);
    // the section's height at `r (1 - sin a)` from the edge is `r (1 - cos a)`, and the length
    // there ends on the circle of radius 12
    let g = |a: f64| {
        let u = r * (1.0 - fmath::sin(a));
        (20.0 - (144.0 - u * u).sqrt()) * r * (1.0 - fmath::cos(a)) * r * fmath::cos(a)
    };
    let n = 400;
    let h = 0.5 * PI / f64::from(n);
    let want: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i % 2))
            };
            w * g(h * f64::from(i)) * h / 3.0
        })
        .sum();
    let got = vol(&body) - vol(&out);
    assert!((got - want).abs() <= 1e-9 * vol(&body), "{got} vs {want}");
}

/// A block 40 x 20 x 10 with a step notched out of its front top edge past `x = 20`, `a`
/// deep and `b` high: the round in the front top edge ends on the step's wall `x = 20`,
/// where its top rail's side edge is `a` long and its front rail's is `b` long. Past both
/// (radius 2.5 and 3 against `a`, `b` of 1 and 2) both rails run out past their side
/// edges' far ends, and the refusal names the least radius at which a rail reaches one,
/// `min(a, b)`, whichever rail is traced first (the pin's `fit_of_end_past_side_edges`).
#[test]
fn both_rails_past_their_side_edges_name_the_least_fit() {
    for (a, b) in [(1.0, 2.0), (2.0, 1.0)] {
        let block = extrude(rect(40.0, 20.0), 0.0, 10.0);
        let cut = extrude(
            poly(&[(20.0, -1.0), (41.0, -1.0), (41.0, a), (20.0, a)]),
            10.0 - b,
            11.0,
        );
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&block, &cut, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let e = edge_at(&body, p(10.0, 0.0, 10.0));
        for r in [2.5, 3.0] {
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let got = run(&body, core::slice::from_ref(&ask));
            let Err(InsertError::Geom {
                cause: GeomError::PastSideEdge { fits, .. },
                ..
            }) = got
            else {
                panic!("a {a} b {b} r {r}: {:?}", got.err());
            };
            assert!(
                (fits - a.min(b)).abs() <= 1e-6,
                "a {a} b {b} r {r}: fits {fits}"
            );
            // named because it builds, Full clean (row PF3343)
            let at_fit = BlendAsk {
                size: Size::Radius(mm(fits)),
                ..ask
            };
            let built = run(&body, &[at_fit]).unwrap_or_else(|e| panic!("a {a} b {b}: {e}"));
            crate::sc::b3::full_clean(&built.done.body, &format!("a {a} b {b} r {fits}"));
        }
        // at 1.5 one rail ends on its side edge and the round is the straight one, its
        // section swept 20 along the edge (the pin builds more than the block:
        // `bug:round-end-past-step-gains-volume`)
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(1.5)),
            section: Section::Circle,
        };
        let out = twice(&body, &[ask]);
        let want = 20.0 * (1.0 - FRAC_PI_4) * 1.5 * 1.5;
        let got = vol(&body) - vol(&out);
        assert!(
            (got - want).abs() <= 1e-9 * vol(&body),
            "a {a} b {b}: {got} vs {want}"
        );
    }
}

/// A block whose right wall is an arc of radius 10 about `(10, -c)`, its top edge rounded
/// 3 (a torus, the front plane off its axis for `c > 0`), then the round's front edge rounded
/// 1 alone: at the top it ends at a smooth vertex where the cap's plane cuts the torus in a
/// spiric section, the spoke the general intersector's branch (the pin's
/// `calc_end_cap_edges`), and the End routes to its cap. At the wall it ends where the
/// torus's edge on the wall lies in the cap's plane, and the spoke is that edge's piece (the
/// pin's `side_edge_in_cap`). At `c = 0` the top End's next edge, the torus's circle on the
/// top, leaves along the cap's plane and bends off it (`lean` zero, its second derivative
/// leaning): the spoke is the plane's spiric section as for a lean (row `PF1131`). The
/// rounds build to the pin's volumes at every `c` (row `PF1136`): the cap plane's cut of
/// the net bulges past where the rails leave, so the net runs on over the run's traced spans
/// (row `PF1087`). The volumes are read to 1e-12: the trimmed torus face's exact pcurves
/// over fitted edge curves carry their curves' polygon rounding through the chart, which the
/// step control reads (row `PF1140`).
#[test]
fn a_smooth_end_beside_a_torus_routes_to_its_cap() {
    for c in [0.0, 1.0, 3.0] {
        let x0 = 10.0 + (100.0_f64 - c * c).sqrt();
        let segs = vec![
            Segment::line(q(0.0, 0.0), q(x0, 0.0)),
            Segment::arc(q(10.0, -c), q(x0, 0.0), q(10.0, 10.0 - c), Sense::Forward),
            Segment::line(q(10.0, 10.0 - c), q(0.0, 10.0 - c)),
            Segment::line(q(0.0, 10.0 - c), q(0.0, 0.0)),
        ];
        let body = extrude(segs, 0.0, 10.0);
        let mid = 0.5 * (fmath::atan2(c, x0 - 10.0) + FRAC_PI_2);
        let top = p(
            10.0 + 10.0 * fmath::cos(mid),
            -c + 10.0 * fmath::sin(mid),
            10.0,
        );
        let ask = BlendAsk {
            edges: vec![edge_at(&body, top)],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        };
        let rounded = run(&body, &[ask]).unwrap().done.body;
        let front = rounded.edges().find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                m.y.abs() < 1e-9 && m.z > 7.0 && m.z < 9.99 && m.x > 15.0
            }
            EdgeShape::Collapsed => false,
        });
        let asks = [BlendAsk {
            edges: vec![front.unwrap().id()],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }];
        let pl = plan(
            &rounded,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let mut seen = 0;
        for k in pl.corners() {
            let z = rounded.vertex(k.vertex()).unwrap().point().z;
            let route = classify(&rounded, &pl, &asks, k, &scx_blend::BlendOptions::default());
            let capped = matches!(
                route,
                CornerRoute::Built(CornerEvent::End(EndKind::AtSmooth { .. }))
            );
            assert!(capped, "c {c} z {z}: {route:?}");
            seen += 1;
        }
        assert_eq!(seen, 2, "c {c}");
        // the pin's volumes
        let pin = match c {
            0.0 => [1756.046429831446, 1756.835573258348],
            1.0 => [1557.958155047649, 1558.891705886627],
            _ => [1165.748785233005, 1167.119156179866],
        };
        for (r, want) in [1.0, 0.5].into_iter().zip(pin) {
            let asks = [BlendAsk {
                edges: vec![front.unwrap().id()],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let out = run(&rounded, &asks).unwrap().done.body;
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "c {c} r {r}: {report:?}");
            let got = volume(
                &out,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "c {c} r {r}: {got} vs {want}"
            );
        }
    }
}

/// A round's tangent edge across a smooth End that lies in the cap's plane (the pin's
/// `side_edge_in_cap`, the cap edge `SM_FE_ON_EDGE`): the arc-walled block's top edge rounded
/// 3, its top cut off at `z = 9`, then the front plane's edge on the torus rounded. At the
/// bottom End the cap's plane `z = 7` holds the torus's circle edge on the wall, which the rail
/// ends on, and the spoke there is that circle's piece. The section of the round varies along
/// the edge (the torus bends across it by its parallel's radius), so there is no closed form;
/// the pin builds the same bodies (1598.922930563809 at r 1, 1599.356519460739 at r 0.5,
/// valid), and each run passes the check twice over with the same bytes.
#[test]
fn a_tangent_edge_in_the_cap_plane_is_the_end_s_spoke() {
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
        Segment::arc(q(10.0, 0.0), q(20.0, 0.0), q(10.0, 10.0), Sense::Forward),
        Segment::line(q(10.0, 10.0), q(0.0, 10.0)),
        Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
    ];
    let body = extrude(segs, 0.0, 10.0);
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(10.0 + 10.0 * s, 10.0 * s, 10.0))],
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    let rounded = run(&body, &[ask]).unwrap().done.body;
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = extrude(rect(30.0, 20.0), 9.0, 11.0);
    let body = boolean(&rounded, &cut, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    // the front edge from the wall (angle 0) to the cut, at its middle angle
    let mid = 0.5 * fmath::asin(2.0 / 3.0);
    let front = edge_at(
        &body,
        p(
            17.0 + 3.0 * fmath::cos(mid),
            0.0,
            7.0 + 3.0 * fmath::sin(mid),
        ),
    );
    for (r, pin) in [(1.0, 1598.922930563809), (0.5, 1599.356519460739)] {
        let asks = [BlendAsk {
            edges: vec![front],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let v = vol(&twice(&body, &asks));
        assert!((v - pin).abs() <= 1e-9 * pin, "r {r}: {v} against {pin}");
    }
}

/// A round wider than its face that runs on tangentially into an edge not asked: the
/// plate 1 thick, its top edge `y = 0` rounded r 1.5 (the wall 1 high: a round off its face),
/// running on into an arc that bulges out of the part. The End at the smooth vertex has no
/// plane cap (the wall's spoke is off the wall), but the crease trim takes the round, and cuts
/// it by its section through the vertex: the end is routed as built, handed to the trim.
#[test]
fn a_smooth_end_of_a_round_wider_than_its_face_goes_to_the_crease_trim() {
    let body = extrude(
        vec![
            Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
            Segment::arc(q(20.0, -5.0), q(20.0, 0.0), q(25.0, -5.0), Sense::Reversed),
            Segment::line(q(25.0, -5.0), q(25.0, 10.0)),
            Segment::line(q(25.0, 10.0), q(0.0, 10.0)),
            Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
        ],
        0.0,
        1.0,
    );
    let asks = [BlendAsk {
        edges: vec![edge_at(&body, p(10.0, 0.0, 1.0))],
        size: Size::Radius(mm(1.5)),
        section: Section::Circle,
    }];
    let pl = plan(
        &body,
        &asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut seen = 0;
    for c in pl.corners() {
        if let CornerKind::End(kind @ EndKind::AtSmooth { .. }) = c.kind() {
            seen += 1;
            let route = classify(&body, &pl, &asks, c, &scx_blend::BlendOptions::default());
            assert_eq!(route, CornerRoute::Built(CornerEvent::End(kind)));
        }
    }
    assert_eq!(seen, 1, "one end at the smooth vertex");
}

/// A plate 10 high whose top edge `y = 0`, `0 <= x <= 10`, runs on collinearly past
/// `x = 10` into an edge not asked (over a wall leaning in below it), then the top's side
/// bends into the top along an R3 arc to a concave corner at `(23, 4)`, where a taller block
/// stands over the top. The top edge's round ends at the smooth vertex `x = 10` with its cap:
/// the run-on edge keeps the part, so the blend never runs on past the vertex, and nothing
/// runs into the part behind the corner (the pin's `blend_runs_out_past_vertex` gate on its
/// run on into the part). Rounds deeper than the corner (r >= 4) were refused as run on into
/// the part. Every size takes off `(1 - pi/4) r^2` over the edge's 10; the pin builds each,
/// its volumes to 1e-9 relative.
#[test]
fn a_round_capped_at_a_smooth_vertex_does_not_run_on_into_the_part() {
    let plate = extrude(
        vec![
            Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
            Segment::arc(q(20.0, 3.0), q(20.0, 0.0), q(23.0, 3.0), Sense::Forward),
            Segment::line(q(23.0, 3.0), q(23.0, 30.0)),
            Segment::line(q(23.0, 30.0), q(0.0, 30.0)),
            Segment::line(q(0.0, 30.0), q(0.0, 0.0)),
        ],
        0.0,
        10.0,
    );
    let tall = extrude(
        poly(&[(23.0, 4.0), (23.0, 30.0), (0.0, 30.0), (0.0, 10.9)]),
        0.0,
        20.0,
    );
    // the wall under the run-on edge leans in, so the edge is no part of the round's
    let doc = Document::default();
    let along_x = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let region = Region::new(
        poly(&[(0.0, 10.0), (-1.0, -1.0), (2.0, -1.0)]),
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let wedge = made::extrude(&region, &along_x, Span::new(mm(10.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&unite(&plate, &tall), &wedge, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let before = vol(&body);
    assert!(
        (before - 11_976.276_743_797).abs() <= 1e-9 * before,
        "{before}"
    );
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    for (r, pin) in [
        (2.0, 11_967.692_670_333),
        (3.0, 11_956.962_578_502),
        (4.5, 11_932.819_871_885),
        (5.0, 11_922.626_284_646),
        (6.0, 11_899.020_082_620),
    ] {
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let got = vol(&twice(&body, &asks));
        let removed = (1.0 - FRAC_PI_4) * r * r * 10.0;
        assert!(
            (before - got - removed).abs() <= 1e-9 * before,
            "r {r}: {} != {removed}",
            before - got
        );
        assert!(
            (got - pin).abs() <= 1e-9 * pin,
            "r {r}: {got} vs the pin's {pin}"
        );
    }
}

/// The edge of `body` passing nearest `at` (sampled along each edge).
fn edge_through(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (0..=200)
                .map(|k| interval.min() + interval.length() * f64::from(k) / 200.0)
                .map(|t| (curve.point(t) - at).length())
                .fold(f64::INFINITY, f64::min);
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge through {at:?}");
    best.1.unwrap()
}

/// The pin's #2364 plate (`issue_2364_round_ending_in_an_earlier_round`): a plate 10 high
/// whose far end is a quarter arc wall of radius 21, with an upright edge at its tip. One top
/// edge (the arc's or the back's) is rounded 2, then the tip's upright edge is rounded 2. The
/// upright round's top End runs onto the earlier round, which runs on tangentially into the
/// top past the side edge: the pin's `end_face_runs_on_past_side_edge`. Here the End is cut
/// by the earlier round's face (`OnEndFace`), and the volumes are the pin's. Rounding the arc
/// edge and the tip together gives the pin's volume too. Rounding the back edge and the tip
/// together builds the pin's volume too: a side-face turn whose deeper round, the tip's, is
/// cut by the top in a circle (row `PF1141`).
#[test]
fn a_round_ending_in_an_earlier_round_matches_the_pin() {
    let w = 41.0 + 1.0 / 6.0;
    let body = extrude(
        vec![
            Segment::line(q(0.0, -21.0), q(w, -21.0)),
            Segment::arc(
                q(w + 21.0, -21.0),
                q(w, -21.0),
                q(w + 21.0, 0.0),
                Sense::Reversed,
            ),
            Segment::line(q(w + 21.0, 0.0), q(0.0, 0.0)),
            Segment::line(q(0.0, 0.0), q(0.0, -21.0)),
        ],
        0.0,
        10.0,
    );
    let a = 0.75 * PI;
    let arc_top = p(
        w + 21.0 + 21.0 * fmath::cos(a),
        -21.0 + 21.0 * fmath::sin(a),
        10.0,
    );
    let tip = p(w + 21.0, 0.0, 5.0);
    let ask = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let close = |got: f64, want: f64, what: &str| {
        assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
    };
    for (name, first, in_turn) in [
        ("arc", arc_top, 9452.927854311902),
        ("back", p(0.5 * (w + 21.0), 0.0, 10.0), 9428.557343079310),
    ] {
        let one = run(&body, &[ask(vec![edge_through(&body, first)])])
            .unwrap()
            .done
            .body;
        let asks = [ask(vec![edge_through(&one, tip)])];
        let pl = plan(
            &one,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        for k in pl.corners() {
            let route = classify(&one, &pl, &asks, k, &scx_blend::BlendOptions::default());
            assert!(
                matches!(
                    route,
                    CornerRoute::Built(CornerEvent::End(EndKind::OnEndFace))
                ),
                "{name}: {route:?}"
            );
        }
        let out = run(&one, &asks).unwrap().done.body;
        close(vol(&out), in_turn, name);
    }
    let both = ask(vec![edge_through(&body, arc_top), edge_through(&body, tip)]);
    let out = run(&body, &[both]).unwrap().done.body;
    close(vol(&out), 9452.927854285643, "arc together");
    // the tip round runs on past the mitre and is cut by the top, square to its axis: a
    // circle (row PF1141)
    let both = ask(vec![
        edge_through(&body, p(0.5 * (w + 21.0), 0.0, 10.0)),
        edge_through(&body, tip),
    ]);
    let out = twice(&body, &[both]);
    assert_eq!(out.faces().count(), 8);
    close(vol(&out), 9428.557343079308, "back together");
}

/// A round whose rail rolls past its side edge's far end onto the face beyond (the pin's
/// `rail_rolls_on_past_side_edge` and `side_edgeuse_across_rolled_edge`, #15767): a cube 10
/// whose front right upright is rounded 8 or 9, leaving the front face 2 or 1 wide, then
/// the front left upright rounded `r`. Past the front's width the ball rolls over the
/// front's smooth edge onto the earlier round along the whole edge (the tangent
/// roll-over, row `PF80`), and each End is cut by the top or bottom (`OnEndFace`), its side
/// edge the earlier round's. The volumes are the pin's.
#[test]
fn a_rail_rolled_past_its_side_edge_ends_on_the_face_beyond() {
    let pins = [
        (
            8.0,
            [
                857.826283250809,
                848.693493067066,
                840.441718201955,
                806.5778730285,
            ],
        ),
        (
            9.0,
            [
                821.115922261198,
                808.905134046209,
                797.654144644067,
                752.698358137708,
            ],
        ),
    ];
    let cube = extrude(
        vec![
            Segment::line(q(0.0, 0.0), q(10.0, 0.0)),
            Segment::line(q(10.0, 0.0), q(10.0, 10.0)),
            Segment::line(q(10.0, 10.0), q(0.0, 10.0)),
            Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
        ],
        0.0,
        10.0,
    );
    let ask = |b: &Brep, at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(b, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    for (big, want) in pins {
        let b = run(&cube, &[ask(&cube, p(10.0, 0.0, 5.0), big)])
            .unwrap()
            .done
            .body;
        for (r, want) in [1.5, 2.5, 3.0, 4.0].into_iter().zip(want) {
            let asks = [ask(&b, p(0.0, 0.0, 5.0), r)];
            let pl = plan(
                &b,
                &asks,
                Document::default().resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            for k in pl.corners() {
                let route = classify(&b, &pl, &asks, k, &scx_blend::BlendOptions::default());
                assert!(
                    matches!(
                        route,
                        CornerRoute::Built(CornerEvent::End(EndKind::OnEndFace))
                    ),
                    "big {big} r {r}: {route:?}"
                );
            }
            let out = run(&b, &asks).unwrap().done.body;
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "big {big} r {r}: {report:?}");
            let got = vol(&out);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "big {big} r {r}: {got} vs {want}"
            );
        }
    }
}

/// A rail that leaves its face partway along, across a smooth seam onto an earlier round
/// (row `PF1143`): a prism on the quadrilateral (0, 0), (8, 0), (4, 10), (0, 10), its slanted
/// bottom edge rounded 2, then its left bottom edge rounded `r`. The bottom rail at `x = r`
/// meets the slanted round's seam on the bottom face before the back face once `r` passes
/// where that seam reaches the back (`4 - 2·√116/10`). Past it the pin's rollover fails and the
/// round is refused as too large, naming that bound less the fit margin (the pin's
/// `refuse_rollover_past_its_fit`, `RailLeavesFace`); scx refuses it alike. Before the fix
/// scx built `r = 3` as a plain round on the bottom's extension (571.458…), not the
/// material's. The volumes and the named size are the pin's.
#[test]
fn a_rail_leaving_partway_onto_a_round_is_too_large() {
    let prism = extrude(
        vec![
            Segment::line(q(0.0, 0.0), q(8.0, 0.0)),
            Segment::line(q(8.0, 0.0), q(4.0, 10.0)),
            Segment::line(q(4.0, 10.0), q(0.0, 10.0)),
            Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
        ],
        0.0,
        10.0,
    );
    let ask = |b: &Brep, at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(b, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let b = run(&prism, &[ask(&prism, p(6.0, 5.0, 0.0), 2.0)])
        .unwrap()
        .done
        .body;
    let named = 1.835_934_081_546_210_8;
    for (r, want) in [
        (1.5, 585.926128612294),
        (1.8, 583.801570429929),
        (named, 583.521184649809),
    ] {
        let out = run(&b, &[ask(&b, p(0.0, 5.0, 0.0), r)]).unwrap().done.body;
        let got = vol(&out);
        assert!((got - want).abs() <= 1e-9 * want, "r {r}: {got} vs {want}");
    }
    for r in [3.0, 4.0] {
        let refused = run(&b, &[ask(&b, p(0.0, 5.0, 0.0), r)]).unwrap_err();
        let InsertError::TooLarge { fits, .. } = refused else {
            panic!("r {r}: {refused:?}");
        };
        assert!((fits - named).abs() <= 1e-8, "r {r}: {fits}");
    }
}

/// [`a_rail_leaving_partway_onto_a_round_is_too_large`]'s prism, its left bottom edge (whose
/// rail rolls over onto the slanted round) asked at 3 with the left top and back top edges,
/// whose rails do not roll: the refusal names the rolled edge's fit alone, as the pin's
/// `refuse_rollover_past_its_fit` does; the edges that do not roll are not sized (PF3037
/// review: sized only where no asked edge rolls).
#[test]
fn a_rolled_rail_among_plain_rounds_names_its_own_fit() {
    let prism = extrude(
        vec![
            Segment::line(q(0.0, 0.0), q(8.0, 0.0)),
            Segment::line(q(8.0, 0.0), q(4.0, 10.0)),
            Segment::line(q(4.0, 10.0), q(0.0, 10.0)),
            Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
        ],
        0.0,
        10.0,
    );
    let ask = |b: &Brep, at: &[Point3], r: f64| BlendAsk {
        edges: at.iter().map(|&a| edge_at(b, a)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let b = run(&prism, &[ask(&prism, &[p(6.0, 5.0, 0.0)], 2.0)])
        .unwrap()
        .done
        .body;
    let rolled = edge_at(&b, p(0.0, 5.0, 0.0));
    let at = [p(0.0, 5.0, 0.0), p(0.0, 5.0, 10.0), p(2.0, 10.0, 10.0)];
    let refused = run(&b, &[ask(&b, &at, 3.0)]).unwrap_err();
    let InsertError::TooLarge { edge, fits, .. } = refused else {
        panic!("{refused:?}");
    };
    assert_eq!(edge, rolled);
    assert!((fits - 1.835_934_081_546_210_8).abs() <= 1e-8, "{fits}");
}

/// The bar `x` from -60 to a cubic end in `y` 0..10, `z` 0..8, under a wall `z` 8..16: the
/// cubic from `(40 - dx, 0)` to `(40, 10)`, its inner control points a third and two thirds
/// along the chord and `bow` off it to the chord's right.
fn cubic_end_bar(dx: f64, bow: f64) -> Brep {
    let wall = [
        q(-100.0, 0.0),
        q(100.0, 0.0),
        q(100.0, 20.0),
        q(-100.0, 20.0),
    ];
    let wall = extrude(
        (0..4)
            .map(|i| Segment::line(wall[i], wall[(i + 1) % 4]))
            .collect(),
        8.0,
        16.0,
    );
    let [a, b, c, d] = cubic_end(dx, bow);
    let segs = vec![
        Segment::line(q(-60.0, 0.0), q(a.0, a.1)),
        Segment::cubic(q(a.0, a.1), q(b.0, b.1), q(c.0, c.1), q(d.0, d.1)),
        Segment::line(q(d.0, d.1), q(-60.0, 10.0)),
        Segment::line(q(-60.0, 10.0), q(-60.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(8.0));
    let bar = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    unite(&wall, &bar)
}

/// [`cubic_end_bar`]'s cubic's control points.
fn cubic_end(dx: f64, bow: f64) -> [(f64, f64); 4] {
    let (a, d) = ((40.0 - dx, 0.0), (40.0, 10.0));
    let (tx, ty) = (d.0 - a.0, d.1 - a.1);
    let len = fmath::hypot(tx, ty);
    let (nx, ny) = (ty / len * bow, -tx / len * bow);
    let b = (a.0 + tx / 3.0 + nx, a.1 + ty / 3.0 + ny);
    let c = (a.0 + 2.0 * tx / 3.0 + nx, a.1 + 2.0 * ty / 3.0 + ny);
    [a, b, c, d]
}

/// The volume the round of radius 2 on the bar's back top edge adds where its end runs past
/// the cubic end face's edge at `(40, 10)` onto the face's continuation, the cubic carried
/// on as its own polynomial: the section `h(y) = 2 - sqrt(4 - (y - 12)^2)` over `y` 10..12
/// times the length to the continued cubic's `x` at `y`, by Simpson's rule in the section's
/// angle (`y = 12 - 2 cos φ`), each `x` by bisection of the cubic's `y` past its end.
fn cubic_end_truth(dx: f64, bow: f64) -> f64 {
    let pts = cubic_end(dx, bow);
    let at = |t: f64, k: usize| {
        let s = 1.0 - t;
        let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        let c = |i: usize| if k == 0 { pts[i].0 } else { pts[i].1 };
        w[0] * c(0) + w[1] * c(1) + w[2] * c(2) + w[3] * c(3)
    };
    let x_at = |y: f64| {
        let (mut lo, mut hi) = (1.0, 2.5);
        for _ in 0..100 {
            let m = 0.5 * (lo + hi);
            if (at(m, 1) - y > 0.0) == (at(hi, 1) - y > 0.0) {
                hi = m;
            } else {
                lo = m;
            }
        }
        at(0.5 * (lo + hi), 0)
    };
    let f = |phi: f64| {
        let u = 2.0 - 2.0 * fmath::cos(phi);
        let h = 2.0 - 2.0 * fmath::sin(phi);
        (x_at(10.0 + u) + 60.0) * h * 2.0 * fmath::sin(phi)
    };
    let n = 2000;
    let step = 0.5 * PI / f64::from(n);
    let mut sum = f(0.0) + f(0.5 * PI);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(step * f64::from(i));
    }
    sum * step / 3.0
}

/// A round whose rail runs past a NURBS end face's edge onto the face's continuation (the
/// pin's `calc_end_cap_edges` and `calc_end_edge_geom` past a cubic end): the rail's end, the
/// rib and the end face's edge run on are all on the one continuation, the cubic carried on
/// as its own polynomial (`scx_surface::extend`), and the volume added meets
/// [`cubic_end_truth`]. The pin builds these three too, 2.1e-3, 2.1e-3 and 5.6e-4 off this
/// truth (85.590985289, 86.090483994, 85.917265051): its rail ends lie further round
/// (`x` 38.4898 at `bow` 2 where the cubic carried on reaches `y` 12 at 38.56), on no
/// continuation of the cubic as written. Where the cubic bows the other way to the chord's
/// slant, the rail does not reach the continuation, refused as the pin refuses
/// (`TooLarge`, `EndPassesOverEndFace` and a corner vertex failure).
#[test]
fn a_rail_past_a_cubic_end_face_s_edge_ends_on_its_continuation() {
    for (dx, bow) in [(0.0, 2.0), (0.0, -2.0), (10.0, 3.0)] {
        let body = cubic_end_bar(dx, bow);
        let ask = BlendAsk {
            edges: vec![edge_at(&body, p(-10.0, 10.0, 8.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let done = twice(&body, &[ask]);
        let added = vol(&done) - vol(&body);
        let truth = cubic_end_truth(dx, bow);
        assert!(
            (added - truth).abs() <= 1e-7 * truth,
            "dx {dx} bow {bow}: {added} vs {truth}"
        );
    }
    for (dx, bow) in [(-10.0, 3.0), (10.0, -3.0)] {
        let body = cubic_end_bar(dx, bow);
        let ask = BlendAsk {
            edges: vec![edge_at(&body, p(-10.0, 10.0, 8.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let got = run(&body, &[ask]);
        assert!(
            matches!(
                got,
                Err(InsertError::Geom {
                    cause: GeomError::RunOut { .. },
                    ..
                })
            ),
            "dx {dx} bow {bow}: {:?}",
            got.err()
        );
    }
}

/// The pin's `wall_on_rounded_tiles` (#19454): `tiles` tiles 20 x 20 x 10 side by side along
/// `x`, each with its four top edges rounded 5, under a wall 3..`20 tiles - 3` x 3..17 x
/// 5..15 whose four upright edges are rounded 1.
fn wall_on_rounded_tiles(tiles: usize) -> Brep {
    let mut plate: Option<Brep> = None;
    for i in 0..tiles {
        let x = 20.0 * i as f64;
        let tile = extrude(
            poly(&[(x, 0.0), (x + 20.0, 0.0), (x + 20.0, 20.0), (x, 20.0)]),
            0.0,
            10.0,
        );
        let rim = [
            [x + 10.0, 0.0],
            [x + 10.0, 20.0],
            [x, 10.0],
            [x + 20.0, 10.0],
        ]
        .map(|c| edge_at(&tile, p(c[0], c[1], 10.0)));
        let tile = run(
            &tile,
            &[BlendAsk {
                edges: rim.to_vec(),
                size: Size::Radius(mm(5.0)),
                section: Section::Circle,
            }],
        )
        .unwrap()
        .done
        .body;
        plate = Some(match plate {
            None => tile,
            Some(joined) => unite(&joined, &tile),
        });
    }
    let far = 20.0 * tiles as f64 - 3.0;
    let wall = extrude(
        poly(&[(3.0, 3.0), (far, 3.0), (far, 17.0), (3.0, 17.0)]),
        5.0,
        15.0,
    );
    let uprights = [[3.0, 3.0], [far, 3.0], [far, 17.0], [3.0, 17.0]]
        .map(|c| edge_at(&wall, p(c[0], c[1], 10.0)));
    let wall = run(
        &wall,
        &[BlendAsk {
            edges: uprights.to_vec(),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }],
    )
    .unwrap()
    .done
    .body;
    unite(&plate.unwrap(), &wall)
}

/// The edge of `body` nearest `at`, by its points at 64 steps.
fn nearest_edge(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=64 {
                let t = interval.min() + interval.length() * (f64::from(i) / 64.0);
                let d = (curve.point(t) - at).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    best.1.unwrap()
}

fn rounded(body: &Brep, edges: &[EdgeId], r: f64) -> Result<Blended, InsertError> {
    run(
        body,
        &[BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }],
    )
}

/// A bottom edge and one of its uprights are rounded together. After a
/// smaller round on the top rim, round the other upright. Its rail meets
/// the bottom round in the last half of the boundary bracket on one side.
/// Reflecting the picks in the midplane must give the same volume.
#[test]
fn the_rail_reaches_the_lower_round_inside_its_exit_bracket() {
    let doc = Document::default();
    let cube = scx_make::block(&Frame::WORLD, [mm(20.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let r = 8.01;
    let build = |x: f64| {
        let edges = [
            edge_at(&cube, p(x, 0.0, 10.0)),
            edge_at(&cube, p(10.0, 0.0, 0.0)),
        ];
        let base = rounded(&cube, &edges, r).unwrap().done.body;
        let rim: Vec<_> = base
            .edges()
            .filter(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().z - 20.0).abs() < 1e-6)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(rim.len(), 5);
        let top = rounded(&base, &rim, 4.7).unwrap().done.body;
        let upright = edge_at(&top, p(20.0 - x, 0.0, (r + 15.3) * 0.5));
        let body = rounded(&top, &[upright], r).unwrap().done.body;
        crate::sc::b3::full_clean(&body, "upright at the lower round");
        vol(&body)
    };
    let (a, b) = (build(20.0), build(0.0));
    assert!((a - b).abs() < 1e-7, "{a} {b}");
}

/// The fit a round passing over the face it ends on is refused with (the pin's
/// `passes_over_its_end_face`): `limit` less the fit margin, a thousand of the zone, to 1e-9
/// (the pin asks 1e-6): where the largest ball is at the end face's rim, the rim is the rim
/// edge's exact crossing with the end face (PF1210), not a point within the zone of the edge,
/// whose ball was up to a third of the zone larger (3.3e-6 on the tiles' corner arcs).
fn passes_over_its_end_face(got: Result<Blended, InsertError>, limit: f64) -> f64 {
    match got {
        Err(InsertError::Geom {
            cause: GeomError::PassesOverEndFace { fits, .. },
            ..
        }) => {
            let margin = 1000.0 * Document::default().resolution().zone().mm();
            assert!(
                (fits - (limit - margin)).abs() <= 1e-9,
                "{fits} under {limit} by {margin}"
            );
            fits
        }
        other => panic!("not the passes-over refusal: {:?}", other.err()),
    }
}

/// The pin's `a_round_passing_over_the_face_it_ends_on_is_refused_naming_the_radius_that_fits`
/// (#19454): the foot of the wall's front, rounded as a tangent chain (the front's line and the
/// two corner arcs' halves it runs on into, each up to the ridge of the plate's corner), ends
/// on the next plate round, which falls away under it. Its rail ends on that round only where
/// a ball touching the wall's corner cylinder on their crossing also touches the front round:
/// at most 1/2 (`(2 + rho)^2 + 24 = (5 + rho)^2`). A round of 1 fails at its rib, one of 1/2
/// takes its whole corner arc and its ends fail: both are refused naming the radius under 1/2
/// (asked after the chain failed, whichever step failed first), which builds a solid.
#[test]
fn a_round_passing_over_the_face_it_ends_on_is_refused_naming_the_radius_that_fits() {
    let b = wall_on_rounded_tiles(1);
    let before = vol(&b);
    let foot = 5.0 + 21.0_f64.sqrt();
    // a corner arc's half, an eighth of a turn from the front's line about the corner's axis
    let (s, c) = (fmath::sin(PI / 8.0), fmath::cos(PI / 8.0));
    let on_arc = 5.0 + (25.0 - (1.0 + c) * (1.0 + c)).sqrt();
    let chain = [
        nearest_edge(&b, p(10.0, 3.0, foot)),
        nearest_edge(&b, p(4.0 - s, 4.0 - c, on_arc)),
        nearest_edge(&b, p(16.0 + s, 4.0 - c, on_arc)),
    ];
    let mut fits = 0.0;
    for r in [1.0, 0.5] {
        fits = passes_over_its_end_face(rounded(&b, &chain, r), 0.5);
    }
    let ask = BlendAsk {
        edges: chain.to_vec(),
        size: Size::Radius(mm(fits)),
        section: Section::Circle,
    };
    assert!(vol(&twice(&b, &[ask])) > before);
}

/// The pin's `a_round_ending_on_a_ridge_names_the_largest_ball_along_its_end_faces_crossing`
/// (#19454): on two tiles the line of the wall's foot on the second tile ends on that tile's
/// ridge at x = 23, on the valley round about x = 25, which crosses the wall's front along
/// z = 5 + sqrt(25 - (x - 25)^2). The largest ball along that crossing touches the front at
/// (25, 3 - rho, 10) and the front round where (2 + rho)^2 + 25 = (5 + rho)^2: rho = 2/3.
/// Rounded alone the line is refused naming a radius under 2/3, which builds. Rounded with
/// the corner arc at its other end, the limit is that end's 1/2 (the least over the chain's
/// Ends), and at 1/2 the arc's round has no extent: refused the same way.
#[test]
fn a_round_ending_on_a_ridge_names_the_largest_ball_along_its_end_faces_crossing() {
    let b = wall_on_rounded_tiles(2);
    let before = vol(&b);
    let foot = 5.0 + 21.0_f64.sqrt();
    let line = nearest_edge(&b, p(29.5, 3.0, foot));
    let fits = passes_over_its_end_face(rounded(&b, &[line], 1.0), 2.0 / 3.0);
    let (s, c) = (fmath::sin(PI / 8.0), fmath::cos(PI / 8.0));
    let on_arc = 5.0 + (25.0 - (1.0 + c) * (1.0 + c)).sqrt();
    let chain = [line, nearest_edge(&b, p(36.0 + s, 4.0 - c, on_arc))];
    passes_over_its_end_face(rounded(&b, &chain, 0.5), 0.5);
    let ask = BlendAsk {
        edges: vec![line],
        size: Size::Radius(mm(fits)),
        section: Section::Circle,
    };
    assert!(vol(&twice(&b, &[ask])) > before);
}

/// The pin's `end_passing_over_end_face` names the least fit over every End of the session,
/// not only of the chain that failed (#19454): on two tiles the front line of the wall's foot
/// alone is refused naming a radius under 2/3 (the test above); asked in one blend with the
/// back corner arc at the far end, a chain of its own (it does not touch the front line),
/// whose End limits it to 1/2, the refusal names the radius under 1/2, whichever chain fails.
#[test]
fn a_refusal_passing_over_an_end_face_names_the_least_fit_over_every_chain() {
    let b = wall_on_rounded_tiles(2);
    let foot = 5.0 + 21.0_f64.sqrt();
    let line = nearest_edge(&b, p(29.5, 3.0, foot));
    let (s, c) = (fmath::sin(PI / 8.0), fmath::cos(PI / 8.0));
    let on_arc = 5.0 + (25.0 - (1.0 + c) * (1.0 + c)).sqrt();
    let back = nearest_edge(&b, p(36.0 + s, 16.0 + c, on_arc));
    passes_over_its_end_face(rounded(&b, &[line, back], 1.0), 0.5);
}

/// The block of [`a_smooth_end_beside_a_cubic_wall_matches_the_pin`]: the cubic wall from
/// `(20, 0)` to `(10, 10)` extruded 10 high, and the ask rounding its top edge 3.
fn cubic_wall_block() -> (Brep, [BlendAsk; 1]) {
    let k = 0.552_284_749_830_793_6 * 10.0;
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
        Segment::cubic(q(20.0, 0.0), q(20.0, k), q(10.0 + k, 10.0), q(10.0, 10.0)),
        Segment::line(q(10.0, 10.0), q(0.0, 10.0)),
        Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(10.0));
    let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let top = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.z - 10.0).abs() < 1e-9 && m.x > 12.0 && m.y > 1.0
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let asks = [BlendAsk {
        edges: vec![top],
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }];
    (body, asks)
}

/// A smooth End beside a NURBS wall (the pin's `calc_end_cap_edges` on a NURBS side face):
/// the block's right wall is the cubic from `(20, 0)` to `(10, 10)` that leaves square to the
/// front and runs into the back line tangentially, extruded 10 high. Its top edge rounded 3
/// ends on the front face at `(20, 0, 10)` and at the smooth vertex `(10, 10, 10)`, where it
/// runs on into the back top line. There the cap's plane `x = 10` holds the wall's own
/// upright edge, so the spoke on the NURBS wall is that edge's piece (the pin's
/// `side_edge_in_cap`). The pin builds the same body (1757.308209476742, from 1785.618083164127).
#[test]
fn a_smooth_end_beside_a_cubic_wall_matches_the_pin() {
    let (body, asks) = cubic_wall_block();
    let doc = Document::default();
    let pl = plan(
        &body,
        &asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let smooth = pl
        .corners()
        .iter()
        .filter(|k| {
            matches!(
                classify(&body, &pl, &asks, k, &scx_blend::BlendOptions::default()),
                CornerRoute::Built(CornerEvent::End(EndKind::AtSmooth { .. }))
            )
        })
        .count();
    assert_eq!(smooth, 1);
    let out = run(&body, &asks).unwrap().done.body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let pin = 1757.308209476742;
    let got = vol(&out);
    assert!((got - pin).abs() <= 1e-9 * pin, "{got} vs {pin}");
}

/// The front edge of [`a_smooth_end_beside_a_cubic_wall_matches_the_pin`]'s round, the arc
/// where the round meets the front face (its middle at `(17 + 3 / sqrt 2, 0, 7 + 3 / sqrt 2)`),
/// rounded 1 and 1/2 (row `PF1230`): the pin builds 1756.263867473248 and 1757.051483515603.
/// The round's face is a procedural blend whose points are its net's, so its stations and
/// leaves are read on the net, and its rail's crossing of the round's G1 seam onto the cubic
/// wall (the round's rail edge, an iso line of the net) is read as that iso line where the
/// seams are read. The End at `(17, 0, 10)`, where the arc runs on into the top front line,
/// is capped: its spoke on the round is the plane `x = 17`'s section of the net, traced in
/// the round's bounded domain and kept with the branch's certificate and pcurves (row
/// `PF1250`). The pin's counts are `[11, 24, 15]`.
#[test]
fn the_front_edge_of_a_round_beside_a_cubic_wall_rounds_as_the_pin() {
    let (body, asks) = cubic_wall_block();
    let once = run(&body, &asks).unwrap().done.body;
    let h = 3.0 / 2.0_f64.sqrt();
    let front = nearest_edge(&once, p(17.0 + h, 0.0, 7.0 + h));
    let doc = Document::default();
    for (r, pin) in [(1.0, 1756.263867473248), (0.5, 1757.051483515603)] {
        let ask = [BlendAsk {
            edges: vec![front],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let (tol, stop) = (doc.resolution().approx(), Stop::new());
        plan(&once, &ask, tol, &mut Budget::unlimited(), &stop)
            .unwrap_or_else(|e| panic!("{r}: {e:?}"));
        // across the seams the crossing is certified on the net's iso line, on the End's
        // plane: the cap cuts the rail there and nothing rolls on (row PF2414)
        let across =
            scx_blend::plan_across_seams(&once, &ask, tol, &mut Budget::unlimited(), &stop);
        assert!(across.is_ok(), "{r}: {across:?}");
        let got = rounded(&once, &[front], r)
            .unwrap_or_else(|e| panic!("{r}: {e:?}"))
            .done
            .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&got, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{r}: {report:?}");
        let counts = [
            got.faces().count(),
            got.edges().count(),
            got.vertices().count(),
        ];
        assert_eq!(counts, [11, 24, 15], "{r}");
        // each round's face stands within the approximation tolerance of the rolling ball's
        // surface, about (pi / 2) r by the arc's 3 pi / 2 in area: the two volumes agree to
        // twice that (scx 1756.26385 / 1757.05150; a spoke traced 100 times finer moves
        // scx's by 1.5e-7, so the rest is the rounds' fits, the pin's and scx's)
        let v = vol(&got);
        let area = FRAC_PI_2 * r * 1.5 * PI;
        let near = 2.0 * doc.resolution().approx().mm() * area;
        assert!((v - pin).abs() <= near, "{r}: {v} vs {pin}");
    }
}

/// Two such bars under the one wall, asked together: the bar of
/// [`a_rail_passing_over_its_end_face_is_refused_with_the_radius_that_ends_on_it`] (fit 0.49)
/// and a mirrored one whose end cylinder is radius 10.3 about `(-75, 0)` (fit 0.29). Whichever
/// chain fails first, the refusal names the least fit over every End of the blend (the pin's
/// `end_passing_over_end_face`, its least over every End of the session): a size under one
/// End's limit and over another's builds neither.
#[test]
fn passing_over_end_faces_names_the_least_fit_over_every_chain() {
    let wall = [(-100.0, 0.0), (100.0, 0.0), (100.0, 20.0), (-100.0, 20.0)];
    let wall = extrude(poly(&wall), 8.0, 16.0);
    let (c1, r1) = (q(40.0, 0.0), 10.5);
    let top1 = q(40.0 + (r1 * r1 - 100.0_f64).sqrt(), 10.0);
    let one = extrude(
        vec![
            Segment::line(q(-60.0, 0.0), q(40.0 + r1, 0.0)),
            Segment::arc(c1, q(40.0 + r1, 0.0), top1, Sense::Forward),
            Segment::line(top1, q(-60.0, 10.0)),
            Segment::line(q(-60.0, 10.0), q(-60.0, 0.0)),
        ],
        0.0,
        8.0,
    );
    let (c2, r2) = (q(-75.0, 0.0), 10.3);
    let top2 = q(-75.0 - (r2 * r2 - 100.0_f64).sqrt(), 10.0);
    let two = extrude(
        vec![
            Segment::line(q(-62.0, 0.0), q(-62.0, 10.0)),
            Segment::line(q(-62.0, 10.0), top2),
            Segment::arc(c2, top2, q(-75.0 - r2, 0.0), Sense::Forward),
            Segment::line(q(-75.0 - r2, 0.0), q(-62.0, 0.0)),
        ],
        0.0,
        8.0,
    );
    let body = unite(&unite(&wall, &one), &two);
    let e1 = edge_at(&body, p(0.5 * (top1.x - 60.0), 10.0, 8.0));
    let e2 = edge_at(&body, p(0.5 * (top2.x - 62.0), 10.0, 8.0));
    for edges in [vec![e2], vec![e1, e2], vec![e2, e1]] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let got = run(&body, &[ask]);
        let Err(InsertError::Geom {
            cause: GeomError::PassesOverEndFace { fits, edge, .. },
            ..
        }) = got
        else {
            panic!("{edges:?}: {:?}", got.err());
        };
        assert!((fits - 0.29).abs() <= 1e-6, "{edges:?}: fits {fits}");
        assert_eq!(edge, e2, "{edges:?}");
    }
}

/// Row `BCE6-2` (test): a top edge rounded alone where the outline turns outward at its end
/// (a reflex corner of the top face, the turn `deg`), so the top rail runs past the next top
/// edge without meeting it. Under the pin's fillet tangency of 10 degrees the next edge runs
/// on from the round's (the End at a smooth vertex): the round ends square at the vertex,
/// taking `30 (4 - pi) r^2 / 4`, here with `r = 2`, `30 (4 - pi)`, as its closed form. At or
/// over 10 degrees it is the corner End. Both volumes are the pin's (`solidcore_ops::blend`
/// on the same prism, probe of 12-06): at 5 degrees 18367.946765474349 from
/// 18393.698985866657, at 20 degrees 19613.167440181584 from 19637.866054197915. At exactly 10
/// degrees the two sides of the threshold are split by rounding: the pin takes the corner
/// End, scx the smooth one (not tested).
#[test]
fn a_round_ending_at_an_outward_turn_of_its_outline_matches_the_pin() {
    for (deg, given, want) in [
        (5.0_f64, 18393.698985866657, 18367.946765474349),
        (20.0, 19637.866054197915, 19613.167440181584),
    ] {
        let drop = 30.0 * fmath::tan(deg.to_radians());
        let body = extrude(
            vec![
                Segment::line(q(0.0, 0.0), q(30.0, 0.0)),
                Segment::line(q(30.0, 0.0), q(60.0, -drop)),
                Segment::line(q(60.0, -drop), q(60.0, 30.0)),
                Segment::line(q(60.0, 30.0), q(0.0, 30.0)),
                Segment::line(q(0.0, 30.0), q(0.0, 0.0)),
            ],
            0.0,
            10.0,
        );
        let before = vol(&body);
        assert!((before - given).abs() < 1e-9 * given, "{deg}: {before}");
        let e = edge_through(&body, p(15.0, 0.0, 10.0));
        let b = rounded(&body, &[e], 2.0).unwrap_or_else(|e| panic!("{deg}: {e:?}"));
        let got = vol(&b.done.body);
        assert!((got - want).abs() < 1e-9 * want, "{deg}: {got} want {want}");
        if deg < 10.0 {
            let square = 30.0 * (4.0 - PI);
            assert!(
                (before - got - square).abs() < 1e-9,
                "{deg}: {}",
                before - got
            );
        }
    }
}

/// The roof's cubic in `(y, z)` for [`roofed_bulge_block`], from `y = 21` to `y = -11`.
const ROOF: [(f64, f64); 4] = [(21.0, 14.0), (10.0, 14.0), (0.0, 6.0), (-11.0, 10.0)];

/// The floor plan's front line `y = 0` from `x` 0 to 10 running on into the quarter circle
/// about `(10, -10)` that bulges out to `(20, -10)`, then up and back to `(0, 20)`, its walls
/// cut by the roof `z = g(y)`, the [`ROOF`] cubic carried along `x` (a NURBS face).
fn roofed_bulge_block() -> Brep {
    let walls = extrude(
        vec![
            Segment::line(q(0.0, 0.0), q(10.0, 0.0)),
            Segment::arc(
                q(10.0, -10.0),
                q(10.0, 0.0),
                q(20.0, -10.0),
                Sense::Reversed,
            ),
            Segment::line(q(20.0, -10.0), q(20.0, 20.0)),
            Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
            Segment::line(q(0.0, 20.0), q(0.0, 0.0)),
        ],
        0.0,
        30.0,
    );
    let doc = Document::default();
    let r = ROOF;
    let segs = vec![
        Segment::line(q(-11.0, 0.0), q(21.0, 0.0)),
        Segment::line(q(21.0, 0.0), q(r[0].0, r[0].1)),
        Segment::cubic(
            q(r[0].0, r[0].1),
            q(r[1].0, r[1].1),
            q(r[2].0, r[2].1),
            q(r[3].0, r[3].1),
        ),
        Segment::line(q(r[3].0, r[3].1), q(-11.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        p(-1.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(22.0));
    let roof = scx_make::extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&walls, &roof, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body
}

/// A smooth End whose cap plane cuts a plain NURBS side face in a curve (the pin's
/// `calc_end_cap_edges` on a NURBS face, test gap BCE3-4): [`roofed_bulge_block`]'s front top
/// edge, the line `y = 0` under the roof, rounded alone. At `x = 0` it ends square on the
/// left wall; at `x = 10` it runs on tangentially into the bulging arc's top edge, the End at
/// a smooth vertex, capped on the plane `x = 10`. That plane holds the front wall's upright
/// edge (the spoke on the front is that edge's piece) and cuts the roof, the cubic carried
/// along `x`, in the cubic itself: the spoke on the roof is the plane's section of the NURBS
/// face, a curve. Both ends square, the round takes `10 A(r)`, `A` the section between the
/// front, the roof's cubic and the ball: by an independent quadrature (2e4 steps) of that
/// area, 4943.5176442547 at `r = 1` and 4939.6415751890 at `r = 2`, from 4944.871830949728.
/// The pin builds both, counts `[9, 20, 13]`, 4943.517644260078 and 4939.641575209888 (probe
/// of 12-07; at `r = 3` it stops on an unported step).
#[test]
fn a_smooth_end_capped_across_a_nurbs_roof_matches_the_pin() {
    let body = roofed_bulge_block();
    let before = vol(&body);
    assert!(
        (before - 4944.871830949728).abs() <= 1e-9 * before,
        "{before}"
    );
    let h = 9.303997115127942; // the roof's height at y = 0 (the pin's probe)
    let e = nearest_edge(&body, p(5.0, 0.0, h));
    let doc = Document::default();
    for (r, pin) in [(1.0, 4943.517644260078), (2.0, 4939.641575209888)] {
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let pl = plan(
            &body,
            &asks,
            doc.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let smooth = pl
            .corners()
            .iter()
            .filter(|k| {
                matches!(
                    classify(&body, &pl, &asks, k, &scx_blend::BlendOptions::default()),
                    CornerRoute::Built(CornerEvent::End(EndKind::AtSmooth { .. }))
                )
            })
            .count();
        assert_eq!(smooth, 1, "{r}");
        let out = twice(&body, &asks);
        let counts = [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ];
        assert_eq!(counts, [9, 20, 13], "{r}");
        // the cap's spoke on the roof: an edge in the plane x = 10 that bows off its chord
        let bowed = out.edges().any(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |s: f64| curve.point(interval.min() + interval.length() * s);
                let (a, m, b) = (at(0.0), at(0.5), at(1.0));
                let in_cap = [a, m, b].iter().all(|q| (q.x - 10.0).abs() < 1e-9);
                let off = (m - (a + (b - a) * 0.5)).length();
                in_cap && a.z > h - 1e-9 - r && off > 1e-3
            }
            EdgeShape::Collapsed => false,
        });
        assert!(bowed, "{r}: no curved spoke on the roof");
        let got = vol(&out);
        assert!((got - pin).abs() <= 1e-9 * pin, "{r}: {got} vs {pin}");
    }
}
