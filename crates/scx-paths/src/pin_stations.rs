// Written for solidcorex. Apache-2.0.
//! The pin's stations along a free-form path (PF3626): where the curve sweep places its
//! sections, the Sample arm of the path skin's station rule ([`Owed::PathSkin`]).
//!
//! The pin joins the path into one B-spline (`solidcore_ops::sweep::one_bspline`, every piece
//! raised to the highest degree, `elevate_to_common_degree`) and hands it to SMLib's curve
//! sweep, whose stations (`srf_adv::p6::sweep_scale`) are, for each of the path's linear and
//! curved runs (`Curve::linear_segs` at `MODEL_TOL`):
//!
//! - the vertices of the run's polyline at `0.5 e` (`Curve::approx_with_polyline`): a vertex at
//!   every knot, each Bezier span halved until its control points lie within the tolerance of
//!   its chord, a vertex within a hundredth of the tolerance of the one before dropped (the
//!   last one replacing its predecessor); `e` is the sweep's tolerance, `ZONE_TOL_3D`
//!   (`solidcore_sweep::api_brep::create_curve_sweep_with_placements`), here the resolution's
//!   zone;
//! - a polyline of more than `MAXPTS + 1` points is made again at ten times the tolerance,
//!   until it is not ([`Owed::PinRetry`]: the pin's own loop, recorded on the result's
//!   report by [`PinStations::coarsened`]);
//! - a run of fewer chords than the sweep's degree (`min(3, path degree)`) has each chord cut
//!   evenly into `(deg - k) / k + 2` pieces, evenly in the joined curve's parameter.
//!
//! Each arc is the pin's quadratic NURBS arc (`crv_common::quadratic_arc_tol`: equal spans of
//! at most a quarter turn, middle weight `cos` of half the span's turn), each line a span of
//! degree one, each free-form span itself. The vertices come back as fractions of the path's
//! arc length (the walk's own measure, [`crate::space_path::SpaceBezier::length_to`]).
//!
//! [`Owed::PathSkin`]: scx_num::cert::Owed::PathSkin
//! [`Owed::PinRetry`]: scx_num::cert::Owed::PinRetry

use core::f64::consts::FRAC_PI_2;

use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::lines::MODEL_TOL;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::space_path::{ArcTable, PathSeg};

/// The pin's `MAXPTS` (`srf_adv::p6`): the most chords a run's polyline keeps before the
/// tolerance is raised tenfold.
const MAX_POLYLINE_POINTS: usize = 1000;
/// The pin's `POLYLINE_MAX_SPLITS` (`crv_geom`): the most halvings of one polyline.
const MAX_SPLITS: usize = 1 << 22;
/// The pin's sweep degree cap (`b_spline_surface_n_lib::p1`: cubic, or the path's own lower
/// degree).
const SWEEP_DEGREE: usize = 3;

/// A homogeneous control point `(x w, y w, z w, w)`.
type H = [f64; 4];

/// The stations the pin's rule places, and whether a run's polyline was made again coarser.
pub(crate) struct PinStations {
    /// Fractions of the path's arc length, from 0 to 1, increasing; every joint included,
    /// as the walk computes it.
    pub at: Vec<f64>,
    /// Whether a run's polyline passed `MAXPTS` at `0.5 e` and was made again at a tolerance
    /// ten times as large ([`Owed::PinRetry`](scx_num::cert::Owed::PinRetry): the pin's own
    /// loop in `sweep_scale`).
    pub coarsened: bool,
    /// Where one of the pin's runs (`linear_segs`: straight and curved) ends and the next
    /// begins, as fractions of the path's arc length: the pin skins each run on its own, so
    /// its walls are cut there (PF3665).
    pub cuts: Vec<f64>,
}

/// One Bezier span of the joined path: its control points (raised to the path's degree), the
/// segment it lies on, and its place on the segment (`k` of `of` equal pieces).
struct Piece {
    ctrl: Vec<H>,
    seg: usize,
    k: usize,
    of: usize,
}

fn euclid(h: H) -> Option<Point3> {
    (h[3] > 0.0).then(|| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
}

fn lerp(a: H, b: H, t: f64) -> H {
    [
        a[0] + (b[0] - a[0]) * t,
        a[1] + (b[1] - a[1]) * t,
        a[2] + (b[2] - a[2]) * t,
        a[3] + (b[3] - a[3]) * t,
    ]
}

/// The point at `x` (homogeneous de Casteljau).
fn point(c: &[H], x: f64) -> Option<Point3> {
    let mut w = c.to_vec();
    while w.len() > 1 {
        w = w
            .iter()
            .zip(w.iter().skip(1))
            .map(|(&p, &q)| lerp(p, q, x))
            .collect();
    }
    euclid(*w.first()?)
}

/// The pieces of `seg` (index `i`): a line one span of degree one, an arc the pin's
/// quadratic spans of at most a quarter turn, a free-form span itself; `None` for a helix
/// (no rational span is one: the pin has none, and its stations are not read for one).
fn pieces_of(i: usize, seg: &PathSeg) -> Option<Vec<Piece>> {
    let h = |p: Point3, w: f64| [p.x * w, p.y * w, p.z * w, w];
    Some(match *seg {
        PathSeg::Line { a, b } => vec![Piece {
            ctrl: vec![h(a, 1.0), h(b, 1.0)],
            seg: i,
            k: 0,
            of: 1,
        }],
        PathSeg::Arc {
            a,
            centre,
            axis,
            angle,
        } => {
            let turns = (angle.abs() / FRAC_PI_2).ceil();
            let of = if turns.is_finite() && turns >= 1.0 {
                turns as usize
            } else {
                1
            };
            let phi = angle / of as f64;
            let w = fmath::cos(0.5 * phi);
            let at = |t: f64| {
                PathSeg::Arc {
                    a,
                    centre,
                    axis,
                    angle: t,
                }
                .end()
            };
            (0..of)
                .map(|k| {
                    let (p0, p2) = (at(phi * k as f64), at(phi * (k + 1) as f64));
                    let mid = at(phi * (k as f64 + 0.5));
                    let p1 = centre + (mid - centre) * (1.0 / w);
                    Piece {
                        ctrl: vec![h(p0, 1.0), h(p1, w), h(p2, 1.0)],
                        seg: i,
                        k,
                        of,
                    }
                })
                .collect()
        }
        PathSeg::Bezier(b) => vec![Piece {
            ctrl: b.ctrl().to_vec(),
            seg: i,
            k: 0,
            of: 1,
        }],
        PathSeg::Helix { .. } => return None,
    })
}

/// The pieces joined into one B-spline of degree `degree` (each piece one unit of its
/// parameter, a knot of multiplicity `degree` between them): each piece's homogeneous points
/// scaled so its first weight is the last weight of the piece before (the same curve), the
/// joint the earlier piece's end.
fn joined(pieces: &[Piece], degree: usize) -> Option<NurbsCurve<3>> {
    let mut knots = vec![0.0; degree + 1];
    let mut weighted: Vec<[f64; 3]> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();
    for (i, p) in pieces.iter().enumerate() {
        let first = *p.ctrl.first()?;
        let scale = weights.last().map_or(1.0, |&w| w / first[3]);
        let skip = usize::from(i > 0);
        for q in p.ctrl.iter().skip(skip) {
            weighted.push([q[0] * scale, q[1] * scale, q[2] * scale]);
            weights.push(q[3] * scale);
        }
        let end = (i + 1) as f64;
        let times = if i + 1 == pieces.len() {
            degree + 1
        } else {
            degree
        };
        knots.extend(core::iter::repeat_n(end, times));
    }
    NurbsCurve::from_homogeneous(KnotVector::new(degree, knots).ok()?, weighted, weights).ok()
}

/// Whether the span `c` lies within `tol` of its chord (the polyline's test: every inner
/// control point within `tol` of the chord's line; a closed or degenerate span's middle
/// control point within `tol` of its start).
fn converged(c: &[H], tol: f64) -> Option<bool> {
    let p: Vec<Point3> = c.iter().map(|&q| euclid(q)).collect::<Option<_>>()?;
    let (&a, &b) = (p.first()?, p.last()?);
    Some(match (b - a).normalized() {
        Some(u) => {
            let u = u.as_vec();
            p.iter()
                .skip(1)
                .take(p.len().saturating_sub(2))
                .all(|&q| (q - (a + u * (q - a).dot(u))).length() <= tol)
        }
        None => p.get(p.len() / 2).is_some_and(|&m| m.distance(a) < tol),
    })
}

/// `c` split at its middle: the half before and the half after (homogeneous de Casteljau).
fn halves(c: &[H]) -> (Vec<H>, Vec<H>) {
    let mut w = c.to_vec();
    let (mut before, mut after) = (Vec::with_capacity(c.len()), Vec::with_capacity(c.len()));
    while let (Some(&f), Some(&l)) = (w.first(), w.last()) {
        before.push(f);
        after.push(l);
        w = w
            .iter()
            .zip(w.iter().skip(1))
            .map(|(&p, &q)| lerp(p, q, 0.5))
            .collect();
    }
    after.reverse();
    (before, after)
}

/// The polyline of a run of pieces at `tol`, as `approx_with_polyline` makes it: its vertices
/// as `(piece, x)`, the run's start first. `None` past `MAX_SPLITS` halvings or for a span
/// that does not evaluate.
fn polyline(run: &[Piece], tol: f64) -> Option<Vec<(usize, f64)>> {
    let first = euclid(*run.first()?.ctrl.first()?)?;
    let mut points = vec![first];
    let mut params = vec![(0usize, 0.0)];
    let mut last = first;
    let mut splits = 0usize;
    for (i, piece) in run.iter().enumerate() {
        // the stack of halves (the top last), each with its range on the piece
        let mut stack = vec![(piece.ctrl.clone(), 0.0, 1.0)];
        while let Some((c, lo, hi)) = stack.pop() {
            if converged(&c, tol)? {
                let end = euclid(*c.last()?)?;
                let mut d = end.distance(last);
                // the run's last span: a vertex too near the one before replaces it
                if i + 1 == run.len() && stack.is_empty() {
                    if points.len() == 1 {
                        d = tol;
                    } else if d <= 0.01 * tol {
                        points.pop();
                        params.pop();
                        d = tol;
                    }
                }
                if d > 0.01 * tol {
                    points.push(end);
                    params.push((i, hi));
                    last = end;
                }
            } else {
                splits += 1;
                if splits > MAX_SPLITS {
                    return None;
                }
                let (left, right) = halves(&c);
                let mid = 0.5 * (lo + hi);
                stack.push((right, mid, hi));
                stack.push((left, lo, mid));
            }
        }
    }
    Some(params)
}

/// The fraction of segment `seg`'s length at `x` on its piece.
fn along_seg(seg: &PathSeg, table: Option<&ArcTable>, piece: &Piece, x: f64) -> Option<f64> {
    let f = match *seg {
        PathSeg::Line { .. } => x,
        PathSeg::Arc { centre, angle, .. } => {
            // the turn from the piece's start to the point at `x`, read about the centre
            let phi = angle / piece.of as f64;
            let p0 = euclid(*piece.ctrl.first()?)?;
            let p = point(&piece.ctrl, x)?;
            let (u, v) = (p0 - centre, p - centre);
            let turned = fmath::atan2(u.cross(v).length(), u.dot(v));
            (piece.k as f64 + turned / phi.abs()) / piece.of as f64
        }
        PathSeg::Bezier(b) => {
            let table = table?;
            let whole = table.whole();
            if whole > 0.0 {
                b.length_to_in(table, x)? / whole
            } else {
                x
            }
        }
        PathSeg::Helix { .. } => return None,
    };
    f.is_finite().then(|| f.clamp(0.0, 1.0))
}

/// The pin's stations along `segs` (module docs), at the zone `zone`, as fractions of the
/// path's arc length (`lengths` each segment's, as the walk measures them, `total` their
/// sum). A segment's end is its joint's fraction exactly as the walk computes it. `None`
/// for a span that does not evaluate, a polyline past `MAX_SPLITS` halvings, or a helix
/// (never asked: [`crate::path_sweep`] places a path holding one by its turn rule).
pub(crate) fn pin_stations(
    segs: &[PathSeg],
    lengths: &[f64],
    total: f64,
    zone: f64,
) -> Option<PinStations> {
    let mut pieces = Vec::new();
    for (i, s) in segs.iter().enumerate() {
        pieces.extend(pieces_of(i, s)?);
    }
    // the joined B-spline's degree: every piece raised to the highest
    // (`scx_nurbs::bezier::elevate`, the pin's `elevate_to_common_degree`)
    let degree = pieces.iter().map(|p| p.ctrl.len() - 1).max()?;
    for p in &mut pieces {
        let times = degree - (p.ctrl.len() - 1);
        if times > 0 {
            p.ctrl = scx_nurbs::bezier::elevate(&p.ctrl, times).ok()?;
        }
    }
    let deg = degree.min(SWEEP_DEGREE);
    // the runs: the joined curve's straight and curved runs (`NurbsCurve::linear_runs`, the
    // pin's `linear_segs`), piece `i` its parameters `i` to `i + 1`
    let runs: Vec<(usize, usize)> = joined(&pieces, degree)?
        .linear_runs(MODEL_TOL)
        .ok()?
        .iter()
        .map(|r| (r.range[0].round() as usize, r.range[1].round() as usize))
        .collect();
    // where each segment starts, as the walk sums the lengths (its joints)
    let starts: Vec<f64> = core::iter::once(0.0)
        .chain(lengths.iter().scan(0.0, |run, l| {
            *run += l;
            Some(*run)
        }))
        .collect();
    let last_seg = segs.len().checked_sub(1)?;
    // each span's arc-length table, made once (PF4917)
    let tables: Vec<Option<ArcTable>> = segs.iter().map(PathSeg::arc_table).collect();
    let fraction = |piece: &Piece, x: f64| -> Option<f64> {
        let seg = segs.get(piece.seg)?;
        if x >= 1.0 && piece.k + 1 == piece.of {
            // a segment's end: its joint, as `Walk::joints` computes it, or the path's end
            return Some(if piece.seg == last_seg {
                1.0
            } else {
                starts.get(piece.seg + 1)? / total
            });
        }
        let f = along_seg(seg, tables.get(piece.seg)?.as_ref(), piece, x)?;
        Some((starts.get(piece.seg)? + f * lengths.get(piece.seg)?) / total)
    };
    let mut at = vec![0.0];
    let mut coarsened = false;
    let mut cuts = Vec::new();
    for &(start, end) in &runs {
        if start > 0 {
            // the run before ended on its last vertex: the cut, as that run placed it
            cuts.push(*at.last()?);
        }
        let run = pieces.get(start..end)?;
        let mut tol = 0.5 * zone;
        let mut verts = polyline(run, tol)?;
        // the pin's own retry (RD90, `Owed::PinRetry` on `PathSwept::retried`; `sweep_scale`):
        // a polyline past MAXPTS is made again at ten times the tolerance
        while verts.len() > MAX_POLYLINE_POINTS + 1 {
            tol *= 10.0;
            verts = polyline(run, tol)?;
            coarsened = true;
        }
        // a run of fewer chords than the degree: each chord cut evenly, in the run's
        // parameter (each piece one unit of it)
        let chords = verts.len().saturating_sub(1);
        let params: Vec<f64> = verts.iter().map(|&(i, x)| i as f64 + x).collect();
        let mut run_at: Vec<f64> = Vec::new();
        if chords >= 1 && chords < deg {
            let nn = (deg - chords) / chords + 1;
            for w in params.windows(2) {
                let [t0, t1] = *w else { continue };
                run_at.extend((1..=nn).map(|k| t0 + (t1 - t0) * k as f64 / (nn as f64 + 1.0)));
                run_at.push(t1);
            }
        } else {
            run_at.extend(params.iter().skip(1));
        }
        for t in run_at {
            let i = (t.floor() as usize).min(run.len() - 1);
            let x = t - i as f64;
            at.push(fraction(run.get(i)?, x)?);
        }
    }
    at.sort_by(f64::total_cmp);
    at.dedup();
    Some(PinStations {
        at,
        coarsened,
        cuts,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::space_path::SpaceBezier;
    use scx_num::vector3d::{Point3, Vec3};

    fn cubic(p: [[f64; 3]; 4]) -> PathSeg {
        PathSeg::Bezier(
            SpaceBezier::cubic(p.map(|q| Point3::new(q[0], q[1], q[2]))).expect("a cubic"),
        )
    }

    fn lengths(segs: &[PathSeg]) -> (Vec<f64>, f64) {
        let l: Vec<f64> = segs.iter().map(|s| s.length().expect("a length")).collect();
        let t = l.iter().sum();
        (l, t)
    }

    /// Every joint is a station, exactly as the walk sums it; the ends are 0 and 1.
    #[test]
    fn joints_are_stations() {
        let segs = [
            cubic([[0.0; 3], [1.0, 0.5, 0.0], [2.0, 0.5, 0.0], [3.0, 0.0, 0.0]]),
            cubic([
                [3.0, 0.0, 0.0],
                [4.0, -0.5, 0.0],
                [5.0, -0.5, 0.2],
                [6.0, 0.0, 0.4],
            ]),
        ];
        let (l, t) = lengths(&segs);
        let s = pin_stations(&segs, &l, t, 1e-5).expect("stations");
        assert_eq!(s.at.first(), Some(&0.0));
        assert_eq!(s.at.last(), Some(&1.0));
        assert!(s.at.contains(&(l[0] / t)));
        assert!(s.at.windows(2).all(|w| w[0] < w[1]));
    }

    /// A span halved to the chord tolerance: the polyline's chords each lie within it of the
    /// span (checked at many points against the nearest chord's line).
    #[test]
    fn chords_within_the_tolerance() {
        let seg = cubic([[0.0; 3], [1.0, 2.0, 0.0], [3.0, -2.0, 1.0], [4.0, 0.0, 0.0]]);
        let segs = [seg];
        let (l, t) = lengths(&segs);
        let zone = 1e-3;
        let s = pin_stations(&segs, &l, t, zone).expect("stations");
        assert!(!s.coarsened);
        let pts: Vec<Point3> = s.at.iter().map(|&f| seg.along(f).expect("on").0).collect();
        for w in s.at.windows(2) {
            for k in 1..8 {
                let f = w[0] + (w[1] - w[0]) * f64::from(k) / 8.0;
                let p = seg.along(f).expect("on").0;
                let i = s.at.partition_point(|&g| g <= f) - 1;
                let (a, b) = (pts[i], pts[i + 1]);
                let u = (b - a).normalized().expect("a chord").as_vec();
                let d = (p - (a + u * (p - a).dot(u))).length();
                // the control polygon bounds the span, so the span is within `0.5 zone`
                // of its chord, but the stations' fractions are by arc length (the walk's
                // quadrature), a little off the polyline's own points
                assert!(d <= 0.5 * zone * 1.01, "{d}");
            }
        }
    }

    /// The pin's MAXPTS loop: a run whose polyline at `0.5 e` passes 1001 points is made
    /// again at ten times the tolerance.
    #[test]
    fn too_many_points_coarsens() {
        let seg = cubic([
            [0.0; 3],
            [10.0, 20.0, 0.0],
            [30.0, -20.0, 10.0],
            [40.0, 0.0, 0.0],
        ]);
        let segs = [seg];
        let (l, t) = lengths(&segs);
        let fine = pin_stations(&segs, &l, t, 1e-9).expect("stations");
        assert!(fine.coarsened);
        assert!(fine.at.len() <= MAX_POLYLINE_POINTS + 1);
        let coarse = pin_stations(&segs, &l, t, 1e-3).expect("stations");
        assert!(!coarse.coarsened);
    }

    /// A straight run of one chord is cut into the sweep's degree's pieces: a line between
    /// two spans gets `(3 - 1) / 1 + 1 = 3` stations inside, evenly.
    #[test]
    fn a_short_straight_run_is_cut_evenly() {
        let segs = [
            cubic([
                [-3.0, 1.0, 0.0],
                [-2.0, 0.0, 0.0],
                [-1.0, 0.0, 0.0],
                [0.0; 3],
            ]),
            PathSeg::Line {
                a: Point3::new(0.0, 0.0, 0.0),
                b: Point3::new(4.0, 0.0, 0.0),
            },
            cubic([
                [4.0, 0.0, 0.0],
                [5.0, 0.0, 0.0],
                [6.0, 0.0, 0.0],
                [7.0, 1.0, 0.0],
            ]),
        ];
        let (l, t) = lengths(&segs);
        let s = pin_stations(&segs, &l, t, 1e-5).expect("stations");
        let (a, b) = (l[0] / t, (l[0] + l[1]) / t);
        let inside: Vec<f64> = s.at.iter().copied().filter(|&f| f > a && f < b).collect();
        assert_eq!(inside.len(), 3, "{inside:?}");
        for (k, f) in inside.iter().enumerate() {
            let want = a + (b - a) * (k as f64 + 1.0) / 4.0;
            assert!((f - want).abs() < 1e-12, "{f} {want}");
        }
    }

    /// An arc's stations: its quarter-turn knots and halvings, every point's fraction its
    /// turn's.
    #[test]
    fn an_arc_by_its_turn() {
        let arc = PathSeg::Arc {
            a: Point3::new(1.0, 0.0, 0.0),
            centre: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            angle: 3.0,
        };
        let segs = [arc];
        let (l, t) = lengths(&segs);
        let s = pin_stations(&segs, &l, t, 1e-5).expect("stations");
        // two spans of 1.5 rad; the knot between them at the half
        assert!(s.at.iter().any(|&f| (f - 0.5).abs() < 1e-12));
        for &f in &s.at {
            let p = arc.along(f).expect("on").0;
            assert!((p.distance(Point3::new(0.0, 0.0, 0.0)) - 1.0).abs() < 1e-12);
        }
    }
}
