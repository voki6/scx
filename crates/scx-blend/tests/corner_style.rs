// Written for solidcorex. Apache-2.0.
//! The corner style of a blend (row `PF5508`, [`CornerChoice`]): read by `classify` before
//! anything is built, per vertex where [`BlendOptions::corner_at`] names it.
//!
//! - `Auto`, the default, is the fixed table of the corner kinds as before the style existed:
//!   each kind's face count and volume replayed to the digits recorded on main (the PF5500
//!   survey, `coord/pictures/PF5500`).
//! - `Setback` sets every corner of two or more rounds back and fills it with one patch: the
//!   ball, the suitcase, the turn of two rounds about a sharp edge (either convexity), the
//!   ridge apex. Each builds a solid Full finds nothing in (the ball, the suitcase, the
//!   swept turn and the apex Full clean; the cube's turn leaves one surface intersection
//!   undecided, `SsiRefused`, at the sharp edge's cusp), and is
//!   tangent (G1) across every edge between a round and the patch; the rounds outside the
//!   corner's setback cube are the straight rounds' closed form, so the corner alone holds
//!   the difference. A turn under `TurnChoice::MitreFirst` (SolidCraft's default) is set
//!   back as under Auto (row `PF5594`). Rounds of both convexities and an explicitly asked
//!   mitre or swept turn are refused by name (`setback_unsupported`; row `PF5890`, Brett
//!   D85), under the blend's style and a pick alike; Auto builds them as before.
//! - `RollingBall` builds the ball's own corners as Auto does and refuses the rest by name,
//!   decided on the corner as planned before any pass takes it apart, under the blend's
//!   style and under a pick at the vertex alike: a sharp edge entering (D65), unequal radii
//!   other than the suitcase (D66), whatever Auto's route there.
//! - Picks are resolved on the body as given: a vertex picked twice, one where no blended
//!   edge ends, and the rolling ball's corner with a setback asked there are refused by name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::rolling_corner::RollingBallWhy;
use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerAt, CornerChoice, CornerPickWhy, FillError, InsertError,
    PlanError, SetBack, SetbackStyleWhy, Size, TraceError, TurnChoice, blend_with,
};
use scx_bodyq::{ContinuityTolerances, Limit, Order, continuity, seam_stations};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn solid(c: &[Point3], rings: &[Vec<usize>]) -> Brep {
    with_cx(|cx| scx_make::polyhedron(c, rings, cx))
        .unwrap()
        .body
}

/// The axis-aligned block from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let c: Vec<Point3> = (0..8)
        .map(|i| {
            p(
                if i & 1 == 0 { lo[0] } else { hi[0] },
                if i & 2 == 0 { lo[1] } else { hi[1] },
                if i & 4 == 0 { lo[2] } else { hi[2] },
            )
        })
        .collect();
    let rings = vec![
        vec![0, 2, 3, 1],
        vec![4, 5, 7, 6],
        vec![0, 1, 5, 4],
        vec![2, 6, 7, 3],
        vec![0, 4, 6, 2],
        vec![1, 3, 7, 5],
    ];
    solid(&c, &rings)
}

/// A prism over the polygon `q` (counter-clockwise in xy), z from 0 to `h`.
fn prism(q: &[[f64; 2]], h: f64) -> Brep {
    let n = q.len();
    let mut c: Vec<Point3> = q.iter().map(|a| p(a[0], a[1], 0.0)).collect();
    c.extend(q.iter().map(|a| p(a[0], a[1], h)));
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    for i in 0..n {
        let j = (i + 1) % n;
        rings.push(vec![i, j, n + j, n + i]);
    }
    solid(&c, &rings)
}

fn edge(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |x: Point3, y: Point3| (x - y).length() < 1e-7;
    body.edges()
        .find(|e| {
            let [s, t] = [e.start().point(), e.end().point()];
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map_or_else(|| panic!("no edge {a:?} {b:?}"), scx_brep::Edge::id)
}

fn vertex(body: &Brep, a: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - a).length() < 1e-7)
        .unwrap()
        .id()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// One round per `(from, to, r)`.
fn asks(body: &Brep, edges: &[(Point3, Point3, f64)]) -> Vec<BlendAsk> {
    edges
        .iter()
        .map(|&(a, b, r)| BlendAsk {
            edges: vec![edge(body, a, b)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect()
}

fn blended(
    body: &Brep,
    edges: &[(Point3, Point3, f64)],
    opts: &BlendOptions,
) -> Result<Blended, InsertError> {
    let asks = asks(body, edges);
    with_cx(|cx| blend_with(body, &asks, opts, cx))
}

fn style(corner: CornerChoice) -> BlendOptions {
    BlendOptions {
        corner,
        ..BlendOptions::default()
    }
}

fn full_clean(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// Full finds a solid with no defects and exactly the given number of unresolved
/// surface intersections (`SsiRefused`).
fn full_no_findings(b: &Brep, undecided: usize, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.class == scx_check::Class::Solid && found.list.is_empty(),
        "{what}: {found:?}"
    );
    assert_eq!(found.undecided.len(), undecided, "{what}: {found:?}");
    for u in &found.undecided {
        assert!(format!("{u:?}").starts_with("SsiRefused"), "{what}: {u:?}");
    }
}

/// Every edge of a made face or fill that is not a crease of the input (its two faces'
/// normals certified apart by more than a degree somewhere, as where a round ends on an end
/// face) is proved G1: no crease between a round and the patch, or between patch faces.
/// At least `least` edges are proved, and at most two for each of the `sharp` edges set back
/// end in its cusp.
fn g1_across(made: &Blended, least: usize, sharp: usize, what: &str) {
    let b = &made.done.body;
    let mut ours: Vec<_> = made.made.iter().map(scx_blend::MadeFace::face).collect();
    ours.extend(made.fills.iter().flat_map(|f| f.faces().iter().copied()));
    let tol = ContinuityTolerances {
        gap: b.resolution().approx(),
        angle: scx_make::G1_ANGLE,
        curvature: 1.0,
        curvature_rate: 1.0,
        curvature_accel: 1.0,
    };
    let (mut proved, mut cusps) = (0, 0);
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        // an edge between two of ours (round-patch, patch-patch) or ours and a face beside
        if !faces.iter().any(|f| ours.contains(f)) {
            continue;
        }
        let c = continuity(b, e.id(), &tol, &mut Budget::new(50_000_000), &Stop::new()).unwrap();
        // a sharp edge set back ends at the patch in a cusp, where neither face has a normal
        // to compare: G1 undecided at that end alone, and the normals within G1 at 32 even
        // stations before it (a measure there, not a proof)
        if let (Some(Limit::Undecided { at, .. }), EdgeShape::Curve { interval, .. }) =
            (c.limit, e.shape())
            && ((at - interval.min()).abs() < 1e-6 || (at - interval.max()).abs() < 1e-6)
            && c.proved >= Some(Order::G0)
            && seam_stations(b, e.id(), 33, &mut Budget::new(50_000_000), &Stop::new())
                .unwrap()
                .iter()
                .filter(|s| (s.at - at).abs() >= 1e-6)
                .all(|s| s.drops[1].hi < scx_make::G1_ANGLE)
        {
            cusps += 1;
            continue;
        }
        // where a round ends flush on an end face the edge is the input's sharp edge
        if c.measured[1].bracket.lo > 1f64.to_radians() {
            assert!(
                !faces.iter().all(|f| ours.contains(f)),
                "{what}: a crease between two made faces at {}: {c:?}",
                e.id()
            );
            continue;
        }
        assert!(c.proved >= Some(Order::G1), "{what}: {}: {c:?}", e.id());
        proved += 1;
    }
    assert!(
        proved >= least,
        "{what}: {proved} edges proved G1, fewer than {least}"
    );
    // the patch's two edges with the faces either side of each sharp edge end at its cusp
    assert!(
        cusps <= 2 * sharp,
        "{what}: {cusps} edges end in a cusp, for {sharp} sharp edges"
    );
}

/// The block [0, 20]^3's corner at (20, 20, 20) and its three edges.
const C: Point3 = Point3::new(20.0, 20.0, 20.0);

fn three(r: [f64; 3]) -> Vec<(Point3, Point3, f64)> {
    vec![
        (C, p(0.0, 20.0, 20.0), r[0]),
        (C, p(20.0, 0.0, 20.0), r[1]),
        (C, p(20.0, 20.0, 0.0), r[2]),
    ]
}

fn cube() -> Brep {
    block([0.0; 3], [20.0; 3])
}

/// The volume of `b` outside the cube of side `d` at the corner `C`.
fn outside_corner(b: &Brep, d: f64) -> f64 {
    let s = 20.0 - d;
    let cut = block([s; 3], [21.0; 3]);
    let rest = with_cx(|cx| boolean(b, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    vol(&rest)
}

/// The block's volume outside that cube, less straight rounds of `r` (each `(1 - pi/4) r^2`
/// a unit of length) along the `rounds` edges from the far corners to the cube.
fn outside_closed(r: &[f64], d: f64) -> f64 {
    let s = 20.0 - d;
    let removed: f64 = r.iter().map(|r| (1.0 - PI / 4.0) * r * r * s).sum();
    20.0 * 20.0 * 20.0 - d * d * d - removed
}

// ---- Auto: the fixed table, replayed ----

/// A case replayed: its name, body, rounds, options, and main's face count and volume.
/// A rounded edge: its two ends and the radius.
type Rounded = (Point3, Point3, f64);

type Replay = (
    &'static str,
    Brep,
    Vec<(Point3, Point3, f64)>,
    BlendOptions,
    usize,
    f64,
);

/// Auto is the default and builds each corner kind as main built it (the PF5500 survey's
/// face counts and volumes): sphere octant, suitcase torus, mitre, swept horn torus, fills
/// of unequal and asked setbacks, the pentagonal apex's fill and the rectangular apex's two
/// spheres and ridge.
#[test]
fn auto_replays_every_corner_kind() {
    assert_eq!(BlendOptions::default().corner, CornerChoice::Auto);
    let l = prism(
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ],
        20.0,
    );
    let lc = p(10.0, 10.0, 20.0);
    let pc = [
        p(10.0, 0.0, 0.0),
        p(3.0, 9.0, 0.0),
        p(-8.0, 6.0, 0.0),
        p(-8.0, -6.0, 0.0),
        p(3.0, -9.0, 0.0),
        p(0.0, 0.0, 12.0),
    ];
    let pent = solid(
        &pc,
        &[
            vec![4, 3, 2, 1, 0],
            vec![0, 1, 5],
            vec![1, 2, 5],
            vec![2, 3, 5],
            vec![3, 4, 5],
            vec![4, 0, 5],
        ],
    );
    let rc = [
        p(10.0, 6.0, 0.0),
        p(-10.0, 6.0, 0.0),
        p(-10.0, -6.0, 0.0),
        p(10.0, -6.0, 0.0),
        p(0.0, 0.0, 8.0),
    ];
    let rect = solid(
        &rc,
        &[
            vec![3, 2, 1, 0],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    );
    let asked = |d: f64| BlendOptions {
        setbacks: asks(&cube(), &three([3.0; 3]))
            .iter()
            .map(|a| SetBack {
                edge: a.edges[0],
                vertex: None,
                distance: mm(d),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let cases: Vec<Replay> = vec![
        (
            "ball",
            cube(),
            three([4.0; 3]),
            style(CornerChoice::Auto),
            10,
            7804.696111,
        ),
        (
            "suitcase",
            cube(),
            three([2.0, 2.0, 5.0]),
            BlendOptions::default(),
            10,
            7860.807317,
        ),
        (
            "turn-mitre",
            cube(),
            three([4.0; 3])[..2].to_vec(),
            BlendOptions::default(),
            8,
            7868.790526,
        ),
        (
            "turn-swept",
            l,
            vec![
                (lc, p(20.0, 10.0, 20.0), 3.0),
                (lc, p(10.0, 20.0, 20.0), 3.0),
            ],
            BlendOptions::default(),
            11,
            5959.338667,
        ),
        (
            "setback-unequal",
            cube(),
            three([2.0, 3.0, 4.0]),
            BlendOptions::default(),
            15,
            7878.156607,
        ),
        (
            "setback-asked",
            cube(),
            three([3.0; 3]),
            asked(6.0),
            15,
            7883.222709,
        ),
        (
            "pent-apex",
            pent,
            (0..5).map(|i| (pc[5], pc[i], 1.0)).collect(),
            BlendOptions::default(),
            21,
            907.732622,
        ),
        (
            "rect-apex",
            rect,
            (0..4).map(|i| (rc[4], rc[i], 1.5)).collect(),
            BlendOptions::default(),
            12,
            631.765288,
        ),
    ];
    for (name, body, edges, opts, faces, v) in cases {
        let got = blended(&body, &edges, &opts).unwrap_or_else(|e| panic!("{name}: {e}"));
        let b = &got.done.body;
        assert_eq!(b.faces().count(), faces, "{name}");
        assert!((vol(b) - v).abs() < 2e-6, "{name}: {}", vol(b));
    }
}

// ---- Setback: every corner of two or more rounds ----

/// The ball corner (three equal rounds r = 3 at a block corner) set back: a patch in place of
/// the sphere octant, tangent to all three rounds, Full clean; outside the corner's cube the
/// three straight rounds' closed form, so only the corner differs from Auto's.
#[test]
fn a_ball_corner_set_back_is_one_tangent_patch() {
    let r = 3.0;
    let got = blended(&cube(), &three([r; 3]), &style(CornerChoice::Setback)).unwrap();
    let b = &got.done.body;
    assert!(!got.fills.is_empty(), "no fill");
    full_clean(b, "ball");
    g1_across(&got, 6, 0, "ball");
    // the default setback is at least 1.5 r: the cube of side 1.5 r holds the whole corner
    let d = 1.5 * r;
    let outside = outside_corner(b, d);
    assert!(
        (outside - outside_closed(&[r; 3], d)).abs() < 1e-6,
        "{outside}"
    );
    let auto = blended(&cube(), &three([r; 3]), &BlendOptions::default()).unwrap();
    assert_ne!(auto.done.body.faces().count(), b.faces().count());
}

/// A setback asked under the setback style is the asked setback's fill under Auto, to the
/// bit: the style changes which corners are set back, not how.
#[test]
fn an_asked_setback_builds_alike_under_both_styles() {
    let body = cube();
    let edges = three([3.0; 3]);
    let setbacks: Vec<SetBack> = asks(&body, &edges)
        .iter()
        .map(|a| SetBack {
            edge: a.edges[0],
            vertex: None,
            distance: mm(6.0),
        })
        .collect();
    let opts = |corner| BlendOptions {
        setbacks: setbacks.clone(),
        corner,
        ..BlendOptions::default()
    };
    let auto = blended(&body, &edges, &opts(CornerChoice::Auto)).unwrap();
    let set = blended(&body, &edges, &opts(CornerChoice::Setback)).unwrap();
    assert_eq!(
        auto.done.body.faces().count(),
        set.done.body.faces().count()
    );
    assert_eq!(
        vol(&auto.done.body).to_bits(),
        vol(&set.done.body).to_bits()
    );
}

/// The suitcase (r 2, 2 and R 5) set back: the patch in place of the torus.
#[test]
fn a_suitcase_corner_set_back_is_one_tangent_patch() {
    let r = [2.0, 2.0, 5.0];
    let got = blended(&cube(), &three(r), &style(CornerChoice::Setback)).unwrap();
    let b = &got.done.body;
    assert!(!got.fills.is_empty(), "no fill");
    full_clean(b, "suitcase");
    g1_across(&got, 6, 0, "suitcase");
    // the large round's default setback passes 1.5 R: half the block holds the corner
    let d = 10.0;
    let outside = outside_corner(b, d);
    assert!((outside - outside_closed(&r, d)).abs() < 1e-6, "{outside}");
}

/// Two top rounds turning about the upright left sharp, set back: no mitre crease, the sharp
/// edge ending at the patch in a cusp, Full clean (row `PF5876`: the patch, tangent to the
/// top along its rim, meets it only there, its rim and tangent rows on the top's plane and
/// the rest clear of it). Its default setback is 1.5 r on all three edges, the upright
/// included: the same body, to the bit, as those setbacks asked under Auto.
#[test]
fn a_turn_set_back_has_no_mitre_crease() {
    let r = 3.0;
    let body = cube();
    let edges = three([r; 3])[..2].to_vec();
    let got = blended(&body, &edges, &style(CornerChoice::Setback)).unwrap();
    let b = &got.done.body;
    assert!(!got.fills.is_empty(), "no fill");
    full_no_findings(b, 0, "turn");
    g1_across(&got, 4, 1, "turn");
    let v = vertex(&body, C);
    let asked = BlendOptions {
        setbacks: three([r; 3])
            .iter()
            .map(|&(a, z, _)| SetBack {
                edge: edge(&body, a, z),
                vertex: Some(v),
                distance: mm(1.5 * r),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let auto = blended(&body, &edges, &asked).unwrap();
    assert_eq!(auto.done.body.faces().count(), b.faces().count());
    assert_eq!(vol(&auto.done.body).to_bits(), vol(b).to_bits());
    let outside = outside_corner(b, 1.5 * r);
    assert!(
        (outside - outside_closed(&[r; 2], 1.5 * r)).abs() < 1e-6,
        "{outside}"
    );
}

/// The vertex and why of a setback corner refused by name under `opts` (row `PF5890`).
fn setback_refused_by(
    body: &Brep,
    edges: &[(Point3, Point3, f64)],
    opts: &BlendOptions,
) -> (Point3, SetbackStyleWhy) {
    match blended(body, edges, opts) {
        Err(
            e @ InsertError::Fill {
                vertex,
                cause: FillError::Setback { why, .. },
            },
        ) => {
            assert_eq!(e.name(), "blend_setback_fill");
            assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported);
            assert!(e.to_string().contains("try Auto"), "{e}");
            (body.vertex(vertex).unwrap().point(), why)
        }
        other => panic!("{other:?}"),
    }
}

/// The setback corner at the corner `at` of `body` asked both ways, as the blend's style and
/// as a pick at the vertex under Auto: each refused `why` there (row `PF5890`, Brett D85).
fn setback_refused_both(
    body: &Brep,
    edges: &[(Point3, Point3, f64)],
    base: &BlendOptions,
    at: Point3,
    why: SetbackStyleWhy,
    what: &str,
) {
    let whole = BlendOptions {
        corner: CornerChoice::Setback,
        ..base.clone()
    };
    assert_eq!(
        setback_refused_by(body, edges, &whole),
        (at, why),
        "{what}: blend-wide"
    );
    let picked = BlendOptions {
        corner_at: vec![CornerAt {
            vertex: vertex(body, at),
            corner: CornerChoice::Setback,
        }],
        ..base.clone()
    };
    assert_eq!(
        setback_refused_by(body, edges, &picked),
        (at, why),
        "{what}: picked"
    );
}

/// The stepped block: a step's concave tread edge and its two convex edges meeting at `mc`.
fn stepped() -> (Brep, Point3) {
    let st = block([0.0, -20.0, 0.0], [30.0, 0.0, 10.0]);
    let top = block([0.0, -20.0, 10.0], [15.0, 0.0, 20.0]);
    let st = with_cx(|cx| boolean(&st, &top, BooleanOp::Union, cx))
        .unwrap()
        .body;
    (st, p(15.0, 0.0, 10.0))
}

/// Rounds of both convexities (the stepped block's concave tread edge and its two convex
/// edges, r 2, and r 2, 3, 4) under the setback style: the setback fill of circle rounds bends
/// one way only, so the explicit style refuses by name at the vertex (`setback_unsupported`,
/// mixed; row `PF5890`, Brett D85), under the blend's style and a pick alike, decided before
/// the two passes take the corner apart. Auto keeps its two passes, unchanged: 12 faces, no
/// fill, the volumes recorded on main (V 8995.842455 at r 2; V 8951.069 at r 2, 3, 4).
#[test]
fn a_mixed_corner_refuses_the_setback_by_name() {
    let (st, mc) = stepped();
    for (r, v, tol) in [
        ([2.0; 3], 8995.842455, 2e-6),
        ([2.0, 3.0, 4.0], 8951.069, 5e-4),
    ] {
        let edges = [
            (mc, p(15.0, -20.0, 10.0), r[0]),
            (mc, p(30.0, 0.0, 10.0), r[1]),
            (mc, p(15.0, 0.0, 20.0), r[2]),
        ];
        let what = format!("{r:?}");
        setback_refused_both(
            &st,
            &edges,
            &BlendOptions::default(),
            mc,
            SetbackStyleWhy::Mixed,
            &what,
        );
        let auto = blended(&st, &edges, &BlendOptions::default()).unwrap();
        assert!(auto.fills.is_empty(), "{what}");
        assert_eq!(auto.done.body.faces().count(), 12, "{what}");
        assert!((vol(&auto.done.body) - v).abs() < tol, "{what}");
    }
}

/// An explicitly asked turn, the mitre or the swept turn (the cube's two top rounds, r 4,
/// turning about the upright), under the setback style: the setback corner would replace the
/// turn asked, so it is refused by name at the vertex (`setback_unsupported`, explicit turn;
/// row `PF5890`, Brett D85), under the blend's style and a pick alike. Under Auto the mitre
/// asked builds as before: 8 faces and the closed form.
#[test]
fn an_asked_turn_refuses_the_setback_by_name() {
    for turn in [TurnChoice::Mitre, TurnChoice::Swept] {
        let base = BlendOptions {
            turn,
            ..BlendOptions::default()
        };
        setback_refused_both(
            &cube(),
            &three([4.0; 3])[..2],
            &base,
            C,
            SetbackStyleWhy::ExplicitTurn,
            &format!("{turn:?}"),
        );
    }
    let mitre = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let got = blended(&cube(), &three([4.0; 3])[..2], &mitre).unwrap();
    assert!(got.fills.is_empty());
    assert_eq!(got.done.body.faces().count(), 8);
    assert!((vol(&got.done.body) - 7868.790526).abs() < 2e-6);
}

/// SolidCraft's default turn, `MitreFirst`, takes the setback style at a two-edge turn as Auto
/// does (row `PF5594`): the cube's two top rounds (r 3) turning about the upright left sharp,
/// set back under `MitreFirst`, are the body Auto's turn sets back, to the bit, and the body
/// `MitreFirst` builds with the style's setbacks (1.5 r on the three edges) asked, the mitre
/// pass taking an asked setback as the pin's does. Without the style `MitreFirst` keeps its
/// mitre: 8 faces and the closed form, the two rounds' `(1 - pi/4) r^2` each along the 20
/// edge less the two spandrel pieces past the bisector, `r^3 (10 - 3 pi) / 12` each.
#[test]
fn a_mitre_first_turn_is_set_back_as_auto() {
    let r = 3.0;
    let body = cube();
    let edges = three([r; 3])[..2].to_vec();
    let first = |corner| BlendOptions {
        turn: TurnChoice::MitreFirst,
        corner,
        ..BlendOptions::default()
    };
    let mitred = blended(&body, &edges, &first(CornerChoice::Auto)).unwrap();
    assert!(mitred.fills.is_empty());
    assert_eq!(mitred.done.body.faces().count(), 8);
    let closed = 8000.0 - 40.0 * (1.0 - PI / 4.0) * r * r + r * r * r * (10.0 - 3.0 * PI) / 6.0;
    assert!((vol(&mitred.done.body) - closed).abs() < 2e-6, "{closed}");

    let got = blended(&body, &edges, &first(CornerChoice::Setback)).unwrap();
    let b = &got.done.body;
    assert!(!got.fills.is_empty(), "no fill");
    assert_ne!(b.faces().count(), 8);
    let auto = blended(&body, &edges, &style(CornerChoice::Setback)).unwrap();
    assert_eq!(auto.done.body.faces().count(), b.faces().count());
    assert_eq!(vol(&auto.done.body).to_bits(), vol(b).to_bits());
    let v = vertex(&body, C);
    let asked = BlendOptions {
        setbacks: three([r; 3])
            .iter()
            .map(|&(a, z, _)| SetBack {
                edge: edge(&body, a, z),
                vertex: Some(v),
                distance: mm(1.5 * r),
            })
            .collect(),
        ..first(CornerChoice::Auto)
    };
    let set = blended(&body, &edges, &asked).unwrap();
    assert_eq!(set.done.body.faces().count(), b.faces().count());
    assert_eq!(vol(&set.done.body).to_bits(), vol(b).to_bits());
    let outside = outside_corner(b, 1.5 * r);
    assert!(
        (outside - outside_closed(&[r; 2], 1.5 * r)).abs() < 1e-6,
        "{outside}"
    );
}

/// The L prism's top rounds turning about its concave upright (Auto's swept horn torus), set
/// back. Full decides the cylinder and the patch beside the upright's cusp.
#[test]
fn a_swept_turn_set_back_is_one_tangent_patch() {
    let l = prism(
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ],
        20.0,
    );
    let lc = p(10.0, 10.0, 20.0);
    let edges = [
        (lc, p(20.0, 10.0, 20.0), 3.0),
        (lc, p(10.0, 20.0, 20.0), 3.0),
    ];
    let got = blended(&l, &edges, &style(CornerChoice::Setback)).unwrap();
    let b = &got.done.body;
    assert!(!got.fills.is_empty(), "no fill");
    full_no_findings(b, 0, "swept turn");
    g1_across(&got, 4, 1, "swept turn");
}

/// The rectangular pyramid's apex (Auto: two spheres and a ridge round), set back.
#[test]
fn a_ridge_apex_set_back_is_one_tangent_patch() {
    let rc = [
        p(10.0, 6.0, 0.0),
        p(-10.0, 6.0, 0.0),
        p(-10.0, -6.0, 0.0),
        p(10.0, -6.0, 0.0),
        p(0.0, 0.0, 8.0),
    ];
    let rect = solid(
        &rc,
        &[
            vec![3, 2, 1, 0],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    );
    let edges: Vec<_> = (0..4).map(|i| (rc[4], rc[i], 1.5)).collect();
    let got = blended(&rect, &edges, &style(CornerChoice::Setback)).unwrap();
    let b = &got.done.body;
    assert!(!got.fills.is_empty(), "no fill");
    full_clean(b, "ridge apex");
    g1_across(&got, 8, 0, "ridge apex");
}

// ---- per-vertex picks ----

/// A pick at the vertex overrides the blend's style there: Setback asked at the corner alone
/// builds what Setback asked of the whole blend builds; Auto picked there under a Setback
/// blend builds Auto's sphere.
#[test]
fn a_pick_at_the_vertex_overrides_the_blend() {
    let body = cube();
    let v = vertex(&body, C);
    let edges = three([3.0; 3]);
    let picked = BlendOptions {
        corner_at: vec![CornerAt {
            vertex: v,
            corner: CornerChoice::Setback,
        }],
        ..BlendOptions::default()
    };
    let whole = blended(&body, &edges, &style(CornerChoice::Setback)).unwrap();
    let here = blended(&body, &edges, &picked).unwrap();
    assert_eq!(
        vol(&whole.done.body).to_bits(),
        vol(&here.done.body).to_bits()
    );
    let back = BlendOptions {
        corner: CornerChoice::Setback,
        corner_at: vec![CornerAt {
            vertex: v,
            corner: CornerChoice::Auto,
        }],
        ..BlendOptions::default()
    };
    let auto = blended(&body, &edges, &back).unwrap();
    assert!(auto.fills.is_empty());
    assert_eq!(auto.done.body.faces().count(), 10);
}

/// Picks that do not resolve on the body as given are refused by name before anything is
/// built: a vertex picked twice, a vertex where no blended edge ends, and the rolling ball's
/// corner with a setback asked there.
#[test]
fn unresolved_picks_are_refused_by_name() {
    let body = cube();
    let v = vertex(&body, C);
    let edges = three([3.0; 3]);
    let at = |vertex, corner| CornerAt { vertex, corner };
    let refused = |opts: BlendOptions| match blended(&body, &edges, &opts) {
        Err(InsertError::CornerPick { vertex, why }) => (vertex, why),
        other => panic!("{other:?}"),
    };
    let twice = BlendOptions {
        corner_at: vec![at(v, CornerChoice::Setback), at(v, CornerChoice::Auto)],
        ..BlendOptions::default()
    };
    assert_eq!(refused(twice), (v, CornerPickWhy::Twice));
    let far = vertex(&body, p(0.0, 0.0, 0.0));
    let nowhere = BlendOptions {
        corner_at: vec![at(far, CornerChoice::Setback)],
        ..BlendOptions::default()
    };
    assert_eq!(refused(nowhere), (far, CornerPickWhy::NotACorner));
    let e = edge(&body, C, p(0.0, 20.0, 20.0));
    let rolling = BlendOptions {
        setbacks: vec![SetBack {
            edge: e,
            vertex: Some(v),
            distance: mm(6.0),
        }],
        corner_at: vec![at(v, CornerChoice::RollingBall)],
        ..BlendOptions::default()
    };
    assert_eq!(refused(rolling), (v, CornerPickWhy::RollingBallSetback));
}

/// A style picked at a vertex whose corner has nothing to style (row `PF5890`, Brett D90): the
/// cube's corner of three chords (r 3) and the end of one round (r 3) at `C`. A pick of the
/// setback's or the rolling ball's corner there is refused by name at the vertex
/// (`blend_corner_pick_inapplicable`, saying there is nothing to set back or roll); Auto and
/// either style asked for the whole blend build the same body, the blend's own style leaving
/// such a vertex alone.
#[test]
fn a_pick_with_nothing_to_style_is_refused_by_name() {
    let body = cube();
    let v = vertex(&body, C);
    let chords: Vec<BlendAsk> = three([3.0; 3])
        .iter()
        .map(|&(a, b, r)| BlendAsk {
            edges: vec![edge(&body, a, b)],
            size: Size::Radius(mm(r)),
            section: Section::Chord,
        })
        .collect();
    let end = asks(&body, &three([3.0; 3])[..1]);
    for (what, asks) in [("chords", chords), ("end", end)] {
        let run = |opts: &BlendOptions| with_cx(|cx| blend_with(&body, &asks, opts, cx));
        let auto = run(&BlendOptions::default()).unwrap().done.body;
        for corner in [CornerChoice::Setback, CornerChoice::RollingBall] {
            let whole = run(&style(corner)).unwrap_or_else(|e| panic!("{what} {corner:?}: {e}"));
            assert_eq!(
                vol(&whole.done.body).to_bits(),
                vol(&auto).to_bits(),
                "{what} {corner:?}"
            );
            let picked = BlendOptions {
                corner_at: vec![CornerAt { vertex: v, corner }],
                ..BlendOptions::default()
            };
            match run(&picked) {
                Err(e @ InsertError::CornerPick { vertex, why }) => {
                    assert_eq!(
                        (vertex, why),
                        (v, CornerPickWhy::Inapplicable(corner)),
                        "{what}"
                    );
                    assert_eq!(why.code(), "blend_corner_pick_inapplicable");
                    let nothing = match corner {
                        CornerChoice::RollingBall => "nothing to roll",
                        _ => "nothing to set back",
                    };
                    assert!(e.to_string().contains(nothing), "{what}: {e}");
                }
                other => panic!("{what} {corner:?}: {other:?}"),
            }
        }
    }
}

// ---- RollingBall: the ball's corners, refused by name where there is none (D65, D66) ----

/// The rolling ball asked where Auto's corner is the ball's builds Auto's corner to the bit:
/// the sphere octant, the suitcase's torus, the swept turn's horn torus about a concave
/// upright, the rectangular apex's two spheres and ridge, and mixed rounds' two passes.
#[test]
fn the_rolling_ball_builds_the_balls_corners_as_auto() {
    let l = prism(
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ],
        20.0,
    );
    let lc = p(10.0, 10.0, 20.0);
    let rc = [
        p(10.0, 6.0, 0.0),
        p(-10.0, 6.0, 0.0),
        p(-10.0, -6.0, 0.0),
        p(10.0, -6.0, 0.0),
        p(0.0, 0.0, 8.0),
    ];
    let rect = solid(
        &rc,
        &[
            vec![3, 2, 1, 0],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    );
    let st = block([0.0, -20.0, 0.0], [30.0, 0.0, 10.0]);
    let top = block([0.0, -20.0, 10.0], [15.0, 0.0, 20.0]);
    let st = with_cx(|cx| boolean(&st, &top, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let mc = p(15.0, 0.0, 10.0);
    let cases: Vec<(&str, Brep, Vec<Rounded>)> = vec![
        ("ball", cube(), three([4.0; 3])),
        ("suitcase", cube(), three([2.0, 2.0, 5.0])),
        (
            "swept turn",
            l,
            vec![
                (lc, p(20.0, 10.0, 20.0), 3.0),
                (lc, p(10.0, 20.0, 20.0), 3.0),
            ],
        ),
        (
            "ridge apex",
            rect,
            (0..4).map(|i| (rc[4], rc[i], 1.5)).collect(),
        ),
        (
            "mixed",
            st,
            vec![
                (mc, p(15.0, -20.0, 10.0), 2.0),
                (mc, p(30.0, 0.0, 10.0), 2.0),
                (mc, p(15.0, 0.0, 20.0), 2.0),
            ],
        ),
    ];
    for (name, body, edges) in cases {
        let auto = blended(&body, &edges, &BlendOptions::default()).unwrap();
        let ball = blended(&body, &edges, &style(CornerChoice::RollingBall))
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(ball.fills.is_empty(), "{name}");
        let (a, b) = (&auto.done.body, &ball.done.body);
        assert_eq!(a.faces().count(), b.faces().count(), "{name}");
        assert_eq!(vol(a).to_bits(), vol(b).to_bits(), "{name}");
    }
}

/// The vertex and why of a rolling ball's corner refused by name.
fn rolling_refused(body: &Brep, edges: &[(Point3, Point3, f64)]) -> (Point3, RollingBallWhy) {
    rolling_refused_by(body, edges, &style(CornerChoice::RollingBall))
}

/// [`rolling_refused`] under `opts`.
fn rolling_refused_by(
    body: &Brep,
    edges: &[(Point3, Point3, f64)],
    opts: &BlendOptions,
) -> (Point3, RollingBallWhy) {
    match blended(body, edges, opts) {
        Err(InsertError::Fill {
            vertex,
            cause: FillError::RollingBall { why, .. },
        }) => (body.vertex(vertex).unwrap().point(), why),
        other => panic!("{other:?}"),
    }
}

/// Two top rounds turning about the upright left sharp (D65): the ball cannot round the
/// upright, so its corner would carry the upright on as the mitre's crease (75.5 degrees
/// halfway down, 90 at the upright): refused by name at the vertex, naming the setback
/// corner. Auto keeps the mitre.
#[test]
fn the_rolling_ball_refuses_a_turn_about_a_sharp_edge() {
    assert_eq!(
        rolling_refused(&cube(), &three([4.0; 3])[..2]),
        (C, RollingBallWhy::SharpEdge)
    );
    let auto = blended(&cube(), &three([4.0; 3])[..2], &BlendOptions::default()).unwrap();
    assert_eq!(auto.done.body.faces().count(), 8);
    assert!(RollingBallWhy::SharpEdge.to_string().contains("setback"));
}

/// Rounds of unequal radii with no single ball (D66): r 2, 3, 4 at a block corner, and the
/// pair r 2 beside R 3 < 2 r (the spindle torus), refused by name; the suitcase (R 5 >= 2 r)
/// builds (above). Auto builds both.
#[test]
fn the_rolling_ball_refuses_unequal_radii_but_the_suitcase() {
    for r in [[2.0, 3.0, 4.0], [2.0, 2.0, 3.0]] {
        assert_eq!(
            rolling_refused(&cube(), &three(r)),
            (C, RollingBallWhy::UnequalRadii),
            "{r:?}"
        );
        blended(&cube(), &three(r), &BlendOptions::default()).unwrap();
    }
}

/// The rolling ball at the corner `at` of `body` asked both ways: as the blend's style, and
/// as a pick at the vertex under Auto (row `PF5553`); each refused `why` there.
fn rolling_refused_both(
    body: &Brep,
    edges: &[(Point3, Point3, f64)],
    at: Point3,
    why: RollingBallWhy,
    what: &str,
) {
    assert_eq!(
        rolling_refused(body, edges),
        (at, why),
        "{what}: blend-wide"
    );
    let picked = BlendOptions {
        corner_at: vec![CornerAt {
            vertex: vertex(body, at),
            corner: CornerChoice::RollingBall,
        }],
        ..BlendOptions::default()
    };
    assert_eq!(
        rolling_refused_by(body, edges, &picked),
        (at, why),
        "{what}: picked"
    );
}

/// t2 1218zq (row `PF5553`), the rectangular pyramid's apex with its four edges rounded at
/// 1.5, 1.5, 1.5 and 1.6: no single ball meets the four, so the rolling ball refuses unequal
/// radii at the apex (D66), not the square saddle's shape, though Auto's table sets the
/// corner back as crowded, not for its radii. All four at 1.5 build Auto's two spheres and
/// ridge (`the_rolling_ball_builds_the_balls_corners_as_auto`); Auto and Setback build this.
#[test]
fn the_rolling_ball_refuses_an_apex_of_unequal_radii() {
    let rc = [
        p(10.0, 6.0, 0.0),
        p(-10.0, 6.0, 0.0),
        p(-10.0, -6.0, 0.0),
        p(10.0, -6.0, 0.0),
        p(0.0, 0.0, 8.0),
    ];
    let rect = solid(
        &rc,
        &[
            vec![3, 2, 1, 0],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    );
    let edges: Vec<Rounded> = [1.5, 1.5, 1.5, 1.6]
        .iter()
        .zip(&rc)
        .map(|(&r, &q)| (rc[4], q, r))
        .collect();
    rolling_refused_both(&rect, &edges, rc[4], RollingBallWhy::UnequalRadii, "apex");
    assert!(
        !RollingBallWhy::UnequalRadii
            .to_string()
            .contains("square saddle")
    );
    for corner in [CornerChoice::Auto, CornerChoice::Setback] {
        blended(&rect, &edges, &style(corner)).unwrap_or_else(|e| panic!("{corner:?}: {e}"));
    }
}

/// t2 1218zq (row `PF5553`), the stepped block's corner of the concave tread edge and its two
/// convex edges at radii 2, 3 and 4: three distinct radii, no equal pair, so not the
/// suitcase and no single ball. Auto builds it in its two passes (12 faces, no fill); the
/// rolling ball refuses it by name at the vertex, decided on the corner as planned, before
/// the passes take it apart. Equal radii there keep the two passes under the rolling ball
/// (`the_rolling_ball_builds_the_balls_corners_as_auto`).
#[test]
fn the_rolling_ball_refuses_mixed_rounds_of_three_radii() {
    let st = block([0.0, -20.0, 0.0], [30.0, 0.0, 10.0]);
    let top = block([0.0, -20.0, 10.0], [15.0, 0.0, 20.0]);
    let st = with_cx(|cx| boolean(&st, &top, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let mc = p(15.0, 0.0, 10.0);
    let edges = [
        (mc, p(15.0, -20.0, 10.0), 2.0),
        (mc, p(30.0, 0.0, 10.0), 3.0),
        (mc, p(15.0, 0.0, 20.0), 4.0),
    ];
    rolling_refused_both(&st, &edges, mc, RollingBallWhy::UnequalRadii, "mixed");
    let auto = blended(&st, &edges, &BlendOptions::default()).unwrap();
    assert!(auto.fills.is_empty());
    assert_eq!(auto.done.body.faces().count(), 12);
}

/// The two unequal-radius cases of D66 at a block corner refused under a pick at the vertex
/// too, as under the blend's style (`the_rolling_ball_refuses_unequal_radii_but_the_suitcase`),
/// and the suitcase built under the pick as under Auto.
#[test]
fn a_rolling_ball_pick_refuses_unequal_radii_but_the_suitcase() {
    let body = cube();
    for r in [[2.0, 3.0, 4.0], [2.0, 2.0, 3.0]] {
        rolling_refused_both(
            &body,
            &three(r),
            C,
            RollingBallWhy::UnequalRadii,
            &format!("{r:?}"),
        );
    }
    let picked = BlendOptions {
        corner_at: vec![CornerAt {
            vertex: vertex(&body, C),
            corner: CornerChoice::RollingBall,
        }],
        ..BlendOptions::default()
    };
    let auto = blended(&body, &three([2.0, 2.0, 5.0]), &BlendOptions::default()).unwrap();
    let ball = blended(&body, &three([2.0, 2.0, 5.0]), &picked).unwrap();
    assert_eq!(
        vol(&auto.done.body).to_bits(),
        vol(&ball.done.body).to_bits()
    );
}

/// Rows `PF5626` and `PF5638`: a later round on the sharp edge a turn's setback ends in a cusp
/// at the patch. The cube's two top rounds (r 4) set back under `MitreFirst` leave the
/// upright sharp from the floor to the cusp `V` at height `20 - 1.5 r` (the style's setback);
/// the patch meets each wall along a join leaving `V` in the upright's direction. Those joins
/// are smooth seams (the knife-edge rule reads them [`TraceError::Smooth`]; G1 to 1e-11 along
/// them, no normal at the cusp), so neither is a member of the upright's chain nor a crease
/// its ball runs on along, and a join asked with it is refused as smooth.
///
/// The upright alone ends on the end faces past `V` (row `PF5638`, the pin's End on the end
/// face, ruling D72 (a)): its rails cross the patch's next joins (wall | patch faces either
/// side of the cusp face) past the End's plane at `V`, onto faces that continue the cusp face
/// smoothly, so the round runs on straight, its rails on the walls continued, and the patch
/// cuts it. The cut is one crease across the three patch faces, tangent where it starts at
/// each rail's crossing (the cylinder and the patch both touch the wall there) and sharp
/// between. The volume is the input's less what lies inside the part of `[16, 20]^2` outside
/// the round's disc: below `V` exactly `(20 - 1.5 r) (r^2 - pi r^2 / 4)`, above it no more
/// than that footprint times the crease's rise, and equal to the Boolean of the input with
/// that prism (exact primitives, not the blend) to the approximation of the spline cuts.
#[test]
fn a_later_round_into_a_setback_cusp_is_cut_by_the_patch() {
    let r = 4.0;
    let body = cube();
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        corner_at: vec![CornerAt {
            vertex: vertex(&body, C),
            corner: CornerChoice::Setback,
        }],
        ..BlendOptions::default()
    };
    let got = blended(&body, &three([r; 3])[..2], &opts).unwrap();
    let b = &got.done.body;
    assert_eq!(b.faces().count(), 13);
    let outside = outside_corner(b, 1.5 * r);
    assert!(
        (outside - outside_closed(&[r; 2], 1.5 * r)).abs() < 1e-6,
        "{outside}"
    );
    let low = 20.0 - 1.5 * r;
    let cusp = p(20.0, 20.0, low);
    let up = edge(b, p(20.0, 20.0, 0.0), cusp);
    let joins: Vec<EdgeId> = b
        .vertex(vertex(b, cusp))
        .unwrap()
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| e != up)
        .collect();
    assert_eq!(joins.len(), 2);
    for &j in &joins {
        let read = scx_blend::sides(b, j, r, &mut Budget::new(50_000_000), &Stop::new());
        assert!(
            matches!(read, Err(TraceError::Smooth { .. })),
            "{j}: {read:?}"
        );
    }
    let ask = |edges: Vec<EdgeId>| {
        vec![BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }]
    };
    let later = |edges| with_cx(|cx| blend_with(b, &ask(edges), &BlendOptions::default(), cx));
    for &j in &joins {
        let refused = later(vec![up, j]);
        assert!(
            matches!(
                refused,
                Err(InsertError::Plan(PlanError::Read {
                    cause: TraceError::Smooth { .. },
                    ..
                }))
            ),
            "{j}: {:?}",
            refused.map(|m| m.done.body.faces().count())
        );
    }
    let made = later(vec![up]).unwrap_or_else(|e| panic!("{e:?}"));
    let m = &made.done.body;
    // replayed bit-equal
    let again = later(vec![up]).unwrap();
    assert_eq!(vol(m).to_bits(), vol(&again.done.body).to_bits());
    assert_eq!(again.done.body.faces().count(), m.faces().count());
    // one face more, the round; Full finds nothing on the input or the result, a solid with
    // no undecided crossing (row `PF5876` decides the setback's at the top rounds): the cusp
    // face's flat corner, cut off, is off its surface (`cut_off_flat_corners`)
    assert_eq!(m.faces().count(), 14);
    full_no_findings(b, 0, "before");
    full_no_findings(m, 0, "after");
    // the volume: the reference cut (the prism over [16, 20]^2 outside the round's disc,
    // through the whole height) from exact primitives, and its closed-form bounds
    let v0 = vol(b);
    let disc_out = r * r - PI * r * r / 4.0;
    let frame = scx_num::frame::Frame::new(
        p(20.0 - r, 20.0 - r, -1.0),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let rod = scx_testkit::bodies::made::cylinder(&frame, mm(r), mm(22.0), &doc)
        .unwrap()
        .body;
    let square = block([20.0 - r, 20.0 - r, -1.0], [21.0, 21.0, 21.0]);
    let prism = with_cx(|cx| boolean(&square, &rod, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let reference = with_cx(|cx| boolean(b, &prism, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (got_v, want) = (vol(m), vol(&reference));
    // both cut the same spline faces, each within the approximation: the footprint times it,
    // with the two volumes' relative accuracy
    let allow = disc_out * b.resolution().approx().mm() + 2e-11 * v0;
    assert!(
        (got_v - want).abs() <= allow,
        "{got_v} vs {want} ({allow:e})"
    );
    // the crease: from each rail's crossing (16, 20, z0) and (20, 16, z0) over the patch
    let crease: Vec<_> = m
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.fins().map(|f| f.face).collect();
            let (a, z) = (e.start().point(), e.end().point());
            fs.len() == 2
                && a.z.min(z.z) > low + 1.0
                && a.x.min(z.x) > 15.0
                && a.y.min(z.y) > 15.0
                && e.fins().any(|f| !b.faces().any(|g| g.id() == f.face))
        })
        .collect();
    assert_eq!(
        crease.len(),
        3,
        "{:?}",
        crease.iter().map(|e| e.id()).collect::<Vec<_>>()
    );
    let top = crease
        .iter()
        .flat_map(|e| [e.start().point().z, e.end().point().z])
        .fold(0.0, f64::max);
    let z0 = crease
        .iter()
        .flat_map(|e| [e.start().point(), e.end().point()])
        .filter(|q| (q.x - 20.0).abs() < 1e-9 || (q.y - 20.0).abs() < 1e-9)
        .map(|q| q.z)
        .fold(f64::INFINITY, f64::min);
    assert!(z0 > low + 1.0 && top > z0, "{z0} {top}");
    let below = low * disc_out;
    assert!(
        v0 - got_v > below && v0 - got_v < below + (top - low) * disc_out,
        "{} {below}",
        v0 - got_v
    );
    // tangent at the two rail ends, sharp between; the joins the rails cross G1 there
    let mut tangent_ends = 0;
    let mut sharp = 0;
    for e in &crease {
        let st = seam_stations(m, e.id(), 17, &mut Budget::new(50_000_000), &Stop::new()).unwrap();
        let on_wall = |q: Point3| (q.x - 20.0).abs() < 1e-9 || (q.y - 20.0).abs() < 1e-9;
        for s in [st.first().unwrap(), st.last().unwrap()] {
            if on_wall(s.point) {
                assert!(s.drops[1].hi < scx_make::G1_ANGLE, "{}: {s:?}", e.id());
                tangent_ends += 1;
            }
        }
        if st.iter().any(|s| s.drops[1].lo > 1f64.to_radians()) {
            sharp += 1;
        }
    }
    assert_eq!(tangent_ends, 2);
    assert!(sharp >= 1);
    let mut joins_at_rails = 0;
    for e in m.edges() {
        let fs: Vec<_> = e.fins().map(|f| f.face).collect();
        let patch_join = fs
            .iter()
            .any(|f| got.fills.iter().any(|x| x.faces().contains(f)))
            && fs.iter().all(|f| b.faces().any(|g| g.id() == *f));
        let (a, z) = (e.start().point(), e.end().point());
        let at_rail = |q: Point3| {
            (q.z - z0).abs() < 1e-6 && (q.x - 20.0).abs().min((q.y - 20.0).abs()) < 1e-9
        };
        if patch_join && (at_rail(a) || at_rail(z)) {
            let st =
                seam_stations(m, e.id(), 17, &mut Budget::new(50_000_000), &Stop::new()).unwrap();
            assert!(
                st.iter().all(|s| s.drops[1].hi < scx_make::G1_ANGLE),
                "{}: {st:?}",
                e.id()
            );
            joins_at_rails += 1;
        }
    }
    assert_eq!(joins_at_rails, 2);
}
