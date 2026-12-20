// Written for solidcorex. Apache-2.0.
//! A helix as an exact path segment (PF5848, `PathSeg::Helix`).
//!
//! Before PF5848 `scx_paths` dropped a `scx_make::Piece::Helix` held in a
//! `PathPiece::Exact`: `exact_seg` returned `None` for it and `PointPath::points`, `segs`,
//! `PathPiece::reversed` and `spans` filtered it out. On main (affb1f1b81) a helix-only path
//! was refused `PathSweepCause::Segments(0)` (`path_sweep.rs` `swept`); a helix first or last
//! lost the helix from the segments (placement, skin and points) while `pieces()` kept it for
//! the exact walls; a reversed exact helix vanished (`Segs([])`).
//!
//! The truths are closed forms. A helix of radius `r` rising `c` per radian through the turn
//! `phi` is `phi sqrt(r^2 + c^2)` long; a circle of area `A` centred on the path and carried
//! square to it by the rotation-minimising frame sweeps `A L` (Pappus: the centroid runs the
//! path's length, the section square to it). A helix keeps its hand run either way round: the
//! sign of `(t0 x t1) . t2` for three nearby unit tangents is the torsion's, `c / (r^2 + c^2)`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::expect_used)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Piece, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_paths::{
    Caused, PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, SpaceBezier, sweep_point_path,
};
use scx_planar::{Region, Segment};

/// The helix of the design note (gap 2 (c)): radius 5, pitch 4, two turns about z from
/// (5, 0, 0), right-handed.
const R: f64 = 5.0;
const PITCH: f64 = 4.0;
const TURNS: f64 = 2.0;

fn rise() -> f64 {
    PITCH / TAU
}

/// Its length, `2 * 2 pi * sqrt(25 + (4 / 2 pi)^2)`.
fn helix_length() -> f64 {
    TURNS * TAU * (R * R + rise() * rise()).sqrt()
}

fn helix() -> Piece {
    Piece::Helix {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Z,
        start: Point3::new(R, 0.0, 0.0),
        angle: TURNS * TAU,
        rise: rise(),
    }
}

/// The helix's point and unit tangent at the turn `phi` from its start.
fn on_helix(phi: f64) -> (Point3, Vec3) {
    let (s, c) = scx_num::fmath::sin_cos(phi);
    let p = Point3::new(R * c, R * s, rise() * phi);
    let t = Vec3::new(-R * s, R * c, rise())
        .normalized()
        .unwrap()
        .as_vec();
    (p, t)
}

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn close(got: Point3, want: Point3, tol: f64, what: &str) {
    assert!(
        got.distance(want) <= tol,
        "{what}: got {got:?}, want {want:?}"
    );
}

fn circle(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// The plane at `at` with unit normal `n`.
fn plane(at: Point3, n: Vec3) -> Frame {
    let hint = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at, n, hint).unwrap()
}

fn sweep(path: &PointPath, plane: &Frame) -> Result<PathSwept, PathSweepCause> {
    run(|cx| {
        sweep_point_path(
            &circle(1.0),
            plane,
            path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| m.faces)
    })
}

/// The sweep's body and what it says of itself.
fn swept(path: &PointPath, plane: &Frame) -> (Brep, PathSwept) {
    run(|cx| {
        sweep_point_path(
            &circle(1.0),
            plane,
            path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces))
    })
    .unwrap()
}

/// The body is one solid with nothing found by the Full check.
fn full(body: &Brep) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{:?} {:?}",
        report.list,
        report.undecided
    );
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The sign of the torsion of `seg` near its start: `(t0 x t1) . t2` for the unit tangents
/// a hundredth and two hundredths of the way along.
fn hand(seg: &PathSeg) -> f64 {
    let t = |f: f64| seg.along(f).unwrap().1;
    t(0.0).cross(t(0.01)).dot(t(0.02)).signum()
}

/// One helix as an exact piece: its segment is the helix, its points run from its start to
/// its end, its length is the closed form.
#[test]
fn an_exact_helix_is_a_helix_segment() {
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![helix()])],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 1, "main: 0, the helix dropped");
    let seg = segs[0];
    assert!(matches!(seg, PathSeg::Helix { .. }), "{seg:?}");
    close(seg.start(), on_helix(0.0).0, 1e-12, "start");
    close(seg.end(), on_helix(TURNS * TAU).0, 1e-12, "end");
    near(seg.length().unwrap(), helix_length(), 1e-14, "length");
    let (t0, t1) = seg.tangents().unwrap();
    assert!((t0 - on_helix(0.0).1).length() < 1e-12, "{t0:?}");
    assert!((t1 - on_helix(TURNS * TAU).1).length() < 1e-12, "{t1:?}");
    // a fifth of the way by length is a fifth of the turn
    let (p, t) = seg.along(0.2).unwrap();
    let (q, u) = on_helix(0.2 * TURNS * TAU);
    close(p, q, 1e-12, "a fifth along");
    assert!((t - u).length() < 1e-12, "{t:?}");
    // the curvature r / (r^2 + c^2), toward the axis
    let (k0, _) = seg.curvatures().unwrap();
    let want = R / (R * R + rise() * rise());
    assert!((k0 - Vec3::new(-want, 0.0, 0.0)).length() < 1e-14, "{k0:?}");
    // right-handed (the rise is along the axis it turns about)
    assert_eq!(hand(&seg), 1.0);
    // the points start and end where the helix does, every one on it
    let pts = path.points();
    close(pts[0], on_helix(0.0).0, 1e-12, "first point");
    close(*pts.last().unwrap(), seg.end(), 1e-12, "last point");
    for q in &pts {
        let radius = (q.x * q.x + q.y * q.y).sqrt();
        assert!((radius - R).abs() < 1e-9, "{q:?}");
    }
    assert!(pts.len() > 100, "{} points", pts.len());
    // and back to the pieces it came from
    assert_eq!(path.pieces().unwrap(), vec![helix()]);
}

/// A circle r = 1 along the helix, handed to `scx_make::sweep` as `Piece::Helix`: the tube,
/// its volume `pi L` (Pappus on the rotation-minimising frame). Main refused it
/// `Segments(0)`.
#[test]
fn a_circle_along_a_helix_sweeps_pi_l() {
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![helix()])],
    };
    let (start, t0) = on_helix(0.0);
    let (body, faces) = swept(&path, &plane(start, t0));
    full(&body);
    // the exact route: `scx_make::sweep` along `Piece::Helix`, whose helix walls are its own
    // skin (`sweep_controlled`, Sampled `PathSkin`), not `scx_paths`' skin of segments
    assert_eq!(
        faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    assert_eq!(
        faces.stations, 0,
        "scx_make's route, not the segments' skin"
    );
    near(volume(&body), PI * helix_length(), 1e-8, "pi L");
    // the stations: the start's section at the start, the middle's and the end's on the
    // helix where their fractions say, each square to the helix there
    let fraction = [0.0, faces.middle, 1.0];
    for (k, placed) in faces.placed.iter().enumerate() {
        let (p, t) = on_helix(fraction[k] * TURNS * TAU);
        close(placed.place(start), p, 1e-9, "station");
        assert!((placed.apply(t0) - t).length() < 1e-9, "station {k} square");
    }
}

/// The helix first, then a line on along its end tangent: both segments, in order, and the
/// tube's volume `pi (L + 10)`.
#[test]
fn a_helix_first() {
    let (end, t1) = on_helix(TURNS * TAU);
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![
            helix(),
            Piece::Line {
                from: end,
                to: end + t1 * 10.0,
            },
        ])],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 2, "main: 1, the helix dropped");
    assert!(matches!(segs[0], PathSeg::Helix { .. }));
    close(segs[0].end(), segs[1].start(), 1e-12, "joint");
    close(
        *path.points().first().unwrap(),
        on_helix(0.0).0,
        1e-12,
        "first point",
    );
    let total: f64 = segs.iter().map(|s| s.length().unwrap()).sum();
    near(total, helix_length() + 10.0, 1e-14, "length");
    let (start, t0) = on_helix(0.0);
    let (body, faces) = swept(&path, &plane(start, t0));
    full(&body);
    near(
        volume(&body),
        PI * (helix_length() + 10.0),
        1e-8,
        "pi (L + 10)",
    );
    close(faces.placed[2].place(start), end + t1 * 10.0, 1e-9, "end");
}

/// A line, then the helix on from its end, last: the tube's volume `pi (10 + L)`.
#[test]
fn a_helix_last() {
    let (start, t0) = on_helix(0.0);
    let from = start - t0 * 10.0;
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![
            Piece::Line { from, to: start },
            helix(),
        ])],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 2, "main: 1, the helix dropped");
    assert!(matches!(segs[1], PathSeg::Helix { .. }));
    let end = on_helix(TURNS * TAU).0;
    close(*path.points().last().unwrap(), end, 1e-12, "last point");
    let (body, faces) = swept(&path, &plane(from, t0));
    full(&body);
    near(
        volume(&body),
        PI * (helix_length() + 10.0),
        1e-8,
        "pi (10 + L)",
    );
    close(faces.placed[2].place(from), end, 1e-9, "end");
}

/// The helix reversed runs from its end to its start, keeps its hand and its length, and
/// reversed again is the helix as given (main: `Segs([])`, the helix gone).
#[test]
fn a_helix_reversed_twice() {
    let piece = PathPiece::Exact(vec![helix()]);
    let back = piece.clone().reversed();
    let back_segs = PointPath {
        pieces: vec![back.clone()],
    }
    .segs()
    .unwrap();
    assert_eq!(back_segs.len(), 1, "main: 0, the helix dropped");
    let b = back_segs[0];
    let (end, t1) = on_helix(TURNS * TAU);
    close(b.start(), end, 1e-12, "back start");
    close(b.end(), on_helix(0.0).0, 1e-9, "back end");
    assert!(
        (b.tangents().unwrap().0 + t1).length() < 1e-12,
        "back faces back"
    );
    near(b.length().unwrap(), helix_length(), 1e-14, "back length");
    assert_eq!(hand(&b), 1.0, "a helix keeps its hand run back");
    // the same screw: about -z, rising along it
    let PathPiece::Segs(_) = &back else {
        panic!("{back:?}")
    };
    let pieces = PointPath {
        pieces: vec![back.clone()],
    }
    .pieces()
    .unwrap();
    let [
        Piece::Helix {
            axis, angle, rise, ..
        },
    ] = pieces[..]
    else {
        panic!("{pieces:?}")
    };
    assert_eq!(axis, -UnitVec3::Z);
    assert_eq!((angle, rise), (TURNS * TAU, PITCH / TAU));
    // round again
    let again = PointPath {
        pieces: vec![back.clone().reversed()],
    }
    .segs()
    .unwrap();
    let PathSeg::Helix { .. } = again[0] else {
        panic!("{again:?}")
    };
    let seg = PointPath {
        pieces: vec![piece],
    }
    .segs()
    .unwrap()[0];
    for f in [0.0, 0.3, 0.75, 1.0] {
        let (p, t) = seg.along(f).unwrap();
        let (q, u) = again[0].along(f).unwrap();
        close(q, p, 1e-9, "twice reversed");
        assert!((t - u).length() < 1e-9, "twice reversed tangent at {f}");
    }
    // swept back from its end, the same tube
    let path = PointPath { pieces: vec![back] };
    let (body, _) = swept(&path, &plane(end, t1 * -1.0));
    near(volume(&body), PI * helix_length(), 1e-8, "pi L back");
}

/// The helix, then a cubic span on from its end: free-form, so the skin (Sampled
/// `PathSkin`) carries the circle along both, by the turn rule's stations (the pin has no
/// helix span to place by). The tube's volume is `pi` times the path's length; it starts at
/// the helix's start and ends at the span's end.
#[test]
fn a_helix_and_a_span_take_the_skin() {
    let (end, t1) = on_helix(TURNS * TAU);
    let span = SpaceBezier::cubic([
        end,
        end + t1 * 3.0,
        end + t1 * 6.0 + Vec3::new(2.0, 0.0, 0.0),
        end + t1 * 9.0 + Vec3::new(3.0, 0.0, 1.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Exact(vec![helix()]),
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
        ],
    };
    let segs = path.segs().unwrap();
    assert_eq!(segs.len(), 2, "main: 1, the helix dropped");
    let length = helix_length() + span.length().unwrap();
    let (start, t0) = on_helix(0.0);
    let (body, faces) = swept(&path, &plane(start, t0));
    full(&body);
    assert_eq!(
        faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    assert!(faces.stations > 2 * 360, "{} stations", faces.stations);
    near(volume(&body), PI * length, 1e-3, "pi (L + span)");
    close(faces.placed[0].place(start), start, 1e-9, "start");
    close(faces.placed[2].place(start), span.end(), 1e-6, "end");
    // the middle station on the helix, where its fraction of the length says
    let phi = faces.middle * length / helix_length() * TURNS * TAU;
    assert!(phi < TURNS * TAU, "{phi}");
    close(
        faces.placed[1].place(start),
        on_helix(phi).0,
        1e-6,
        "middle",
    );
}

/// A profile leaning on the helix on the skin is refused by name: the guard holding its
/// sections apart has no helix stretch (as the exact sweep's has none).
#[test]
fn a_leaning_profile_on_a_helix_skin_is_refused_by_name() {
    let (end, t1) = on_helix(TURNS * TAU);
    let span = SpaceBezier::cubic([end, end + t1 * 3.0, end + t1 * 6.0, end + t1 * 9.0]).unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Exact(vec![helix()]),
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
        ],
    };
    let (start, t0) = on_helix(0.0);
    let lean = (t0 + Vec3::new(0.0, 0.0, -0.5))
        .normalized()
        .unwrap()
        .as_vec();
    let e = sweep(&path, &plane(start, lean)).unwrap_err();
    assert_eq!(e, PathSweepCause::HelixOblique { piece: 0 });
    assert_eq!(e.name(), "helix_oblique");
}

/// A helix of radius `r` about z through the origin rising `c` per radian, `turns` turns
/// from `(r, 0, 0)`, its end and its unit tangent there, and its start's unit tangent.
fn coil(r: f64, c: f64, turns: f64) -> (Piece, (Point3, Vec3), Vec3) {
    let angle = turns * TAU;
    let (s, co) = scx_num::fmath::sin_cos(angle);
    let end = Point3::new(r * co, r * s, c * angle);
    let t1 = Vec3::new(-r * s, r * co, c).normalized().unwrap().as_vec();
    let t0 = Vec3::new(0.0, r, c).normalized().unwrap().as_vec();
    (
        Piece::Helix {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::new(r, 0.0, 0.0),
            angle,
            rise: c,
        },
        (end, t1),
        t0,
    )
}

/// A disk of radius `b` swept along `path` from `(r, 0, 0)`, square to `t0` there: the body.
fn disk_along(path: &PointPath, r: f64, t0: Vec3, b: f64) -> Brep {
    let start = Point3::new(r, 0.0, 0.0);
    run(|cx| {
        sweep_point_path(
            &circle(b),
            &plane(start, t0),
            path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| m.body)
    })
    .unwrap()
}

/// The body's tight box across the helix's axis: its least and most x and y.
fn across(body: &Brep) -> [f64; 4] {
    let e = run(|cx| scx_bodyq::tight_body_box(body, cx)).unwrap();
    [e.min().x, e.max().x, e.min().y, e.max().y]
}

/// The tube of radius `b` round a helix of radius `r` and whole turns reaches `r + b` from
/// the axis at every quarter turn: its box across the axis is `[-(r + b), r + b]` both ways
/// (the section square to the helix holds the radial direction, square to its tangent),
/// within `tol`.
fn reaches_every_quarter(body: &Brep, r: f64, b: f64, tol: f64, what: &str) {
    let got = across(body);
    let want = [-(r + b), r + b, -(r + b), r + b];
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() <= tol, "{what}: box {got:?}, want {want:?}");
    }
}

/// The swept wall (the body's face that is no plane) over the first `part` of its run along
/// the path, and the last where `last`, stays in the tube of radius `b` round the helix of
/// radius `r` about z: each of 33 x 65 points between `r - b` and `r + b` from the axis,
/// within `tol`. A turn lost between stations cuts across inside the tube, and a box over the
/// whole body cannot show each turn is there (t2 zzHJ).
fn wall_keeps_its_ends(
    body: &Brep,
    (r, b): (f64, f64),
    part: f64,
    last: bool,
    tol: f64,
    what: &str,
) {
    use scx_num::domain::Clamp;
    let wall = body
        .faces()
        .find(|f| !matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .unwrap();
    let s = wall.surface();
    let d = s.domain();
    let (u, v) = (d.u.working(Clamp::Sample), d.v.working(Clamp::Sample));
    let at = |fu: f64, fv: f64| {
        s.point(Point2::new(
            u.min() + (u.max() - u.min()) * fu,
            v.min() + (v.max() - v.min()) * fv,
        ))
    };
    // the direction along the path is the one the wall rises along
    let along_v = (at(0.5, 1.0).z - at(0.5, 0.0).z).abs() > (at(1.0, 0.5).z - at(0.0, 0.5).z).abs();
    let mut runs = vec![(0.0, part)];
    if last {
        runs.push((1.0 - part, 1.0));
    }
    for (lo, hi) in runs {
        for j in 0..=64 {
            let f = lo + (hi - lo) * f64::from(j) / 64.0;
            for i in 0..=32 {
                let g = f64::from(i) / 32.0;
                let p = if along_v { at(g, f) } else { at(f, g) };
                let rho = scx_num::fmath::hypot(p.x, p.y);
                assert!(
                    rho <= r + b + tol && rho >= r - b - tol,
                    "{what}: wall at {f} of its run is {rho} from the axis, want [{}, {}]",
                    r - b,
                    r + b
                );
            }
        }
    }
}

/// Repro 1 (t2 zzGU): one turn of radius 0.1 rising 1.6 per radian, then a tangent cubic 240
/// long, a disk of radius 0.02: the segments' skin. The turn rule's stations (23 over the
/// whole length) left none on the helix: Full clean, but the body's x ran only over
/// [0.08, 0.12], and the volume still within 1e-3. The helix covered by its own turns
/// (`scx_make::cover_helices`) reaches -0.12 at the half turn and +-0.12 in y at the quarters.
#[test]
fn a_tight_turn_before_a_long_span_keeps_its_turn() {
    let (r, c, b) = (0.1, 1.6, 0.02);
    let (h, (e, t1), t0) = coil(r, c, 1.0);
    let span = SpaceBezier::cubic([e, e + t1 * 80.0, e + t1 * 160.0, e + t1 * 240.0]).unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Exact(vec![h]),
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
        ],
    };
    let body = disk_along(&path, r, t0, b);
    full(&body);
    // across the axis, the box is the helix's tube's but along the span, which runs on
    // along t1 = (0, r, c) / |.| from (r, 0, 2 pi c): y grows, x stays r
    let got = across(&body);
    for (g, w) in [got[0], got[2]].iter().zip([-(r + b), -(r + b)]) {
        assert!((g - w).abs() <= 1e-4, "box {got:?}: a turn lost");
    }
    // the turn is the first tenth of a per cent of the path (its length 2 pi hypot(r, c)
    // of 250): the wall there stays in the turn's tube
    let part = TAU * scx_num::fmath::hypot(r, c) / (TAU * scx_num::fmath::hypot(r, c) + 240.0);
    wall_keeps_its_ends(&body, (r, b), 0.9 * part, false, 1e-4, "the turn");
}

/// Repro 2 (t2 zzGU): sixteen turns of radius 0.01 rising 4 per radian, a disk of radius
/// 0.002, alone (`scx_make::sweep`'s helix skin) and with a tangent cubic 0.1 long after it
/// (the segments' skin). `scx_make::fractions` took 16 intervals, a whole turn each, and the
/// coils vanished into a straight rod (x in [0.008, 0.012]); both routes now reach
/// `r + b = 0.012` every quarter turn.
#[test]
fn a_thin_steep_coil_keeps_its_coils_on_both_routes() {
    let (r, c, b) = (0.01, 4.0, 0.002);
    let (h, (e, t1), t0) = coil(r, c, 16.0);
    let alone = PointPath {
        pieces: vec![PathPiece::Exact(vec![h])],
    };
    let body = disk_along(&alone, r, t0, b);
    full(&body);
    reaches_every_quarter(&body, r, b, 1e-4, "alone");
    // the first and last quarter turns are on the wall
    wall_keeps_its_ends(&body, (r, b), 1.0 / 64.0, true, 1e-4, "alone");
    let span =
        SpaceBezier::cubic([e, e + t1 * (0.1 / 3.0), e + t1 * (0.2 / 3.0), e + t1 * 0.1]).unwrap();
    let mixed = PointPath {
        pieces: vec![
            PathPiece::Exact(vec![h]),
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
        ],
    };
    let body = disk_along(&mixed, r, t0, b);
    full(&body);
    reaches_every_quarter(&body, r, b, 1e-4, "with a span");
    wall_keeps_its_ends(&body, (r, b), 1.0 / 128.0, false, 1e-4, "with a span");
}

/// A skin whose helices need more stations than `MAX_HELIX_SKIN_STATIONS`, one each
/// `helix_step` of their turn, is refused by name, the whole skin counted (t2 zzHJ): 300
/// turns of radius 5 alone, and two tangent pieces of forty turns each, which alone take
/// their steps (`needed` is the two's sum, the joint one more station). Forty turns of
/// radius 10 (brep-bench) take their 2685 steps; seventy are refused.
#[test]
fn a_skin_past_its_station_budget_is_refused_by_name() {
    let res = doc().resolution();
    let zone = res.zone().mm();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let stations = |pieces: &[Piece]| {
        let path = scx_make::Path::new(pieces, res).unwrap();
        scx_make::fractions(&path, &plain, &doc())
    };
    let refused = |piece: usize, needed: usize| {
        scx_make::MakeError::Refused(scx_make::Refusal::HelixStations { piece, needed })
    };
    let (h, _, _) = coil(5.0, 0.5, 300.0);
    let e = stations(&[h]).unwrap_err();
    assert_eq!(e, refused(0, scx_make::helix_steps(5.0, 300.0 * TAU, zone)));
    assert_eq!(e.name(), "helix_stations");
    // forty turns of radius 5 take their steps; the same again after them, tangent, do not
    let (a, _, _) = coil(5.0, 0.5, 40.0);
    let half = scx_make::helix_steps(5.0, 40.0 * TAU, zone);
    assert_eq!(stations(&[a]).unwrap().len(), half + 1);
    let (s, c) = scx_num::fmath::sin_cos(40.0 * TAU);
    let b = Piece::Helix {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Z,
        start: Point3::new(5.0 * c, 5.0 * s, 0.5 * 40.0 * TAU),
        angle: 40.0 * TAU,
        rise: 0.5,
    };
    assert!(2 * half > scx_make::MAX_HELIX_SKIN_STATIONS);
    assert_eq!(stations(&[a, b]).unwrap_err(), refused(0, 2 * half));
    let forty = scx_make::helix_steps(10.0, 40.0 * TAU, zone);
    assert_eq!(forty, 2685);
    let (h, _, _) = coil(10.0, 5.0 / TAU, 40.0);
    let f = stations(&[h]).unwrap();
    assert_eq!(f.len(), forty + 1);
    let step = scx_make::helix_step(10.0, zone);
    for w in f.windows(2) {
        assert!(w[1] > w[0] && (w[1] - w[0]) * 40.0 * TAU <= step * (1.0 + 1e-9));
    }
    let (h, _, _) = coil(10.0, 5.0 / TAU, 70.0);
    let seventy = scx_make::helix_steps(10.0, 70.0 * TAU, zone);
    assert!(seventy > scx_make::MAX_HELIX_SKIN_STATIONS);
    assert_eq!(stations(&[h]).unwrap_err(), refused(0, seventy));
}

/// A helix too small a part of its path for its stations to be told apart in the path's
/// fractions is refused by name, on both routes (t2 zzHJ: 256 turns left 2028 duplicate
/// intervals of 2048): a tangent line 1e16 long, then 64 turns of radius 0.01 rising 0.01
/// per radian, whose 764 steps (with the line's 2048, within the budget) fall in some ten
/// representable fractions below 1.
#[test]
fn a_helix_its_fractions_cannot_tell_apart_is_refused_by_name() {
    let res = doc().resolution();
    let (h, _, t0) = coil(0.01, 0.01, 64.0);
    let start = Point3::new(0.01, 0.0, 0.0);
    let from = start - t0 * 1e16;
    let line = Piece::Line { from, to: start };
    let path = scx_make::Path::new(&[line, h], res).unwrap();
    let e = scx_make::fractions(&path, &PathFrame::Shaped(Shape::PLAIN), &doc()).unwrap_err();
    assert_eq!(
        e,
        scx_make::MakeError::Refused(scx_make::Refusal::HelixPrecision { piece: 1 })
    );
    assert_eq!(e.name(), "helix_precision");
    // the segments' skin: the same line as a span
    let span = SpaceBezier::cubic([
        from,
        from + t0 * (1e16 / 3.0),
        from + t0 * (2e16 / 3.0),
        start,
    ])
    .unwrap();
    let mixed = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Exact(vec![h]),
        ],
    };
    let e = run(|cx| {
        sweep_point_path(
            &circle(0.002),
            &plane(from, t0),
            &mixed,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| m.faces)
    })
    .unwrap_err();
    assert_eq!(
        e,
        PathSweepCause::Make(scx_make::MakeError::Refused(
            scx_make::Refusal::HelixPrecision { piece: 1 }
        ))
    );
}

/// A helix whose axis point lies far along its axis, a coordinate axis, is the same helix: its points come from
/// the start's own foot on the axis (t2 zzGU: centre (0, 0, 1e12) put the start at
/// z = 0.0999755859375).
#[test]
fn a_far_point_on_a_coordinate_axis_costs_no_digits() {
    let seg = PathSeg::Helix {
        a: Point3::new(5.0, 0.0, 0.1),
        centre: Point3::new(0.0, 0.0, 1e12),
        axis: Vec3::Z,
        angle: TAU,
        rise: 1.0,
    };
    for f in [0.0, 0.25, 0.5, 1.0] {
        let phi = f * TAU;
        let (s, c) = scx_num::fmath::sin_cos(phi);
        let want = Point3::new(5.0 * c, 5.0 * s, 0.1 + phi);
        let (p, t) = seg.along(f).unwrap();
        close(p, want, 1e-12, "far axis point");
        let u = Vec3::new(-5.0 * s, 5.0 * c, 1.0)
            .normalized()
            .unwrap()
            .as_vec();
        assert!((t - u).length() < 1e-12, "{t:?}");
    }
}

/// The chord limit is explicit: 100 turns of radius 5 at 0.01 ask 4967 chords, past
/// `MAX_TURN_CHORDS`, which `chords_within` reports; two turns keep the tolerance.
#[test]
fn a_long_coil_past_the_chord_limit_says_so() {
    let (long, _, _) = coil(5.0, 1.0, 100.0);
    let seg = PointPath {
        pieces: vec![PathPiece::Exact(vec![long])],
    }
    .segs()
    .unwrap()[0];
    assert!(!seg.chords_within(0.01));
    assert_eq!(
        seg.points_after_start(0.01).len(),
        scx_paths::MAX_TURN_CHORDS
    );
    let short = PointPath {
        pieces: vec![PathPiece::Exact(vec![helix()])],
    }
    .segs()
    .unwrap()[0];
    assert!(short.chords_within(0.01));
}

/// A leaning profile along a helix alone takes `scx_make`'s route, refused there by name
/// with the helix's index, the same as its segment's: `Unsupported::HelixPiece`.
#[test]
fn a_leaning_profile_on_an_exact_helix_names_its_segment() {
    let (start, t0) = on_helix(0.0);
    let from = start - t0 * 10.0;
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![
            Piece::Line { from, to: start },
            helix(),
        ])],
    };
    let lean = (t0 + Vec3::new(0.0, 0.0, -0.5))
        .normalized()
        .unwrap()
        .as_vec();
    let e = sweep(&path, &plane(from, lean)).unwrap_err();
    assert_eq!(
        e,
        PathSweepCause::Make(scx_make::MakeError::Unsupported(
            scx_make::Unsupported::HelixPiece { piece: 1 }
        ))
    );
}

/// `chords_within` measures the chords `points_after_start` gives (t2 zzHJ): a helix or an
/// arc of radius 1000 turning 1 radian at 1e-5 has its chords at the least turn, 1e-3, which
/// sag 1000 (1 - cos 5e-4) = 1.25e-4; at 1e-3 they keep it. A span is unresolved, its count
/// a heuristic (t2 zzIN): the cubic (0,0), (10,10), (20,10), (30,0) at 1e-5 has its 512
/// chords, a middle one 2.861e-5 off. Two turns of radius 5 at 0.01 keep it, each chord's
/// middle within 0.01 of the helix's.
#[test]
fn chords_within_measures_the_chords_given() {
    let wide = PathSeg::Helix {
        a: Point3::new(1000.0, 0.0, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::Z,
        angle: 1.0,
        rise: 2.0,
    };
    let arc = PathSeg::Arc {
        a: Point3::new(1000.0, 0.0, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::Z,
        angle: 1.0,
    };
    for seg in [&wide, &arc] {
        assert_eq!(seg.points_after_start(1e-5).len(), 1000);
        assert!(!seg.chords_within(1e-5), "{seg:?}");
        assert!(seg.chords_within(1e-3), "{seg:?}");
    }
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let cubic = PathSeg::Bezier(
        SpaceBezier::cubic([p(0.0, 0.0), p(10.0, 10.0), p(20.0, 10.0), p(30.0, 0.0)]).unwrap(),
    );
    assert_eq!(
        cubic.points_after_start(1e-5).len(),
        scx_paths::MAX_SPAN_CHORDS
    );
    assert!(!cubic.chords_within(1e-5));
    assert!(!cubic.chords_within(1e-3));
    let two = PointPath {
        pieces: vec![PathPiece::Exact(vec![helix()])],
    }
    .segs()
    .unwrap()[0];
    assert!(two.chords_within(0.01));
    let pts = two.points_after_start(0.01);
    let n = pts.len();
    let mut last = on_helix(0.0).0;
    for (i, q) in pts.iter().enumerate() {
        let mid = on_helix(TURNS * TAU * (i as f64 + 0.5) / n as f64).0;
        let gap = (mid - last.midpoint(*q)).length();
        assert!(gap <= 0.01, "chord {i}: {gap}");
        last = *q;
    }
}

/// The count charged is the count made (t2 zzHZ): a helix refilled takes its steps but never
/// fewer intervals than it had, and that count is the one the budget sees. A uniform grid
/// `i / 2048` with joints at 0.6 / 2048 and 1024.35 / 2048, both helices of radius 10 turning
/// 1023.9 and 3070.5 steps: the first keeps its 1025 intervals (1024 points inside), the
/// second takes 3071 (3070 inside); with the 4 points kept outside them (0, both joints and 1)
/// that is 4 + 1024 + 3070 points, 4097 intervals, one past `MAX_HELIX_SKIN_STATIONS` (once
/// charged 4096 and made 4097). Then `i / 20000` for i to 2000 with 0.5 and 1, a fifth of a radian
/// over the first half (2001 intervals kept) and forty turns over the second (2685): 4686.
#[test]
fn the_count_charged_is_the_count_made() {
    let zone = doc().resolution().zone().mm();
    let step = scx_make::helix_step(10.0, zone);
    let span = |piece: usize, at: [f64; 2], angle: f64| scx_make::HelixSpan {
        piece,
        at,
        radius: 10.0,
        angle,
    };
    let refused =
        |piece: usize, needed: usize| Err(scx_make::Refusal::HelixStations { piece, needed });
    let (a, b) = (0.6 / 2048.0, 1024.35 / 2048.0);
    let mut at: Vec<f64> = (0..=2048).map(|i| f64::from(i) / 2048.0).collect();
    at.extend([a, b]);
    at.sort_by(f64::total_cmp);
    let helices = [
        span(0, [a, b], 1023.9 * step),
        span(1, [b, 1.0], 3070.5 * step),
    ];
    assert_eq!(
        scx_make::cover_helices(at, &helices, zone),
        refused(1, 4097)
    );
    let mut at: Vec<f64> = (0..=2000).map(|i| f64::from(i) / 20000.0).collect();
    at.extend([0.5, 1.0]);
    let helices = [span(0, [0.0, 0.5], 0.2), span(1, [0.5, 1.0], 40.0 * TAU)];
    assert_eq!(
        scx_make::cover_helices(at, &helices, zone),
        refused(1, 4686)
    );
}

/// A chord over a whole turn or more is bounded by the diameter (t2 zzHZ): 8192 turns of
/// radius 1 rising 1 per radian take 4096 chords of two turns each, whose middles meet the
/// helix but which pass 2 from it at half a turn; at 0.01 `chords_within` says no. A rational
/// span is unresolved: homogeneous controls (1,0,0,1), (1,1,0,0.5), (1,2,0,1) reach x = 4/3
/// halfway, off the one chord at x = 1, and `chords_within` says no at any tolerance.
#[test]
fn chords_over_a_turn_or_of_a_rational_span_are_not_taken_within() {
    let long = PathSeg::Helix {
        a: Point3::new(1.0, 0.0, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::Z,
        angle: 8192.0 * TAU,
        rise: 1.0,
    };
    assert_eq!(
        long.points_after_start(0.01).len(),
        scx_paths::MAX_TURN_CHORDS
    );
    assert!(!long.chords_within(0.01));
    let arc = PathSeg::Arc {
        a: Point3::new(1.0, 0.0, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::Z,
        angle: TAU,
    };
    // at 2.5 a whole circle is one chord, start to start, the circle within its diameter
    assert_eq!(arc.points_after_start(2.5).len(), 1);
    assert!(arc.chords_within(2.5));
    let rational = SpaceBezier::new(&[
        [1.0, 0.0, 0.0, 1.0],
        [1.0, 1.0, 0.0, 0.5],
        [1.0, 2.0, 0.0, 1.0],
    ])
    .unwrap();
    let mid = rational.point(0.5).unwrap();
    assert!((mid.x - 4.0 / 3.0).abs() < 1e-12, "{mid:?}");
    let seg = PathSeg::Bezier(rational);
    assert!(!seg.chords_within(0.01));
    assert!(!seg.chords_within(1.0));
}

/// A polynomial span's chord count is a heuristic, so `chords_within` does not take it as
/// within `tol` (t2 zzIN). A quadratic with homogeneous controls (0,0,0,w), (w,2w,0,w),
/// (2w,0,0,w) at w = 2^-50 is the same curve as at w = 1, through (1,1,0) halfway, but its
/// weight floor gave one chord, (0,0,0) to (2,0,0), 1 off. Controls (A,0), (A,1), (A+d,2) with
/// A = 2^40 and d = 2^-12 at 1e-5: the second difference rounds 2A + d to 2A, one chord,
/// whose middle the exact curve misses by d / (2 sqrt(4 + d^2)) = 6.1e-5.
#[test]
fn a_span_whose_count_misses_tol_is_not_taken_within() {
    let w = 1.0 / 1_125_899_906_842_624.0; // 2^-50
    let tiny = SpaceBezier::new(&[
        [0.0, 0.0, 0.0, w],
        [w, 2.0 * w, 0.0, w],
        [2.0 * w, 0.0, 0.0, w],
    ])
    .unwrap();
    let mid = tiny.point(0.5).unwrap();
    assert!(
        (mid - Point3::new(1.0, 1.0, 0.0)).length() < 1e-12,
        "{mid:?}"
    );
    assert!(!PathSeg::Bezier(tiny).chords_within(0.01));
    let (a, d) = (1_099_511_627_776.0, 1.0 / 4096.0); // 2^40, 2^-12
    let far = SpaceBezier::new(&[
        [a, 0.0, 0.0, 1.0],
        [a, 1.0, 0.0, 1.0],
        [a + d, 2.0, 0.0, 1.0],
    ])
    .unwrap();
    assert!(!PathSeg::Bezier(far).chords_within(1e-5));
}
