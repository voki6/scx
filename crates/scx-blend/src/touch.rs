// Written for solidcorex. Apache-2.0.
//! Rails of two blends that meet at a point on a support they share (row `LP1-NG7`; the
//! pin's `split_touching_rails`, tangency-labs/solidcraft#23835).
//!
//! Two rounds whose bands only touch leave the support between their rails pinched to a
//! point: the support's boundary there is one loop that passes through the touch twice, so
//! the point is a vertex of both rails. Each rail is split where another blend's rail on the
//! same support meets it ([`meetings`]), and the support's two loops through the vertex
//! become one ([`crate::insert`]). A meeting within one vertex's reach of a rail's end is at
//! that end: that rail is not split, and the other is split at that end. A meeting at an end
//! of both rails (a corner's, a join's) splits neither.
//!
//! **Rails that run together** (row `PF833`; tangency-labs/solidcraft#19502): two straight
//! rails of one line, or two arcs of one circle, may lie on each other over a stretch, as a full
//! round's do. An end of one inside the other, further than the reach from both its ends, splits
//! the other there ([`runs_along`]): from there one edge can be both rails. Closed form. Rails
//! along one B-spline or another conic are not split (row `PF959`, the pin's
//! `fillet_brep_pieces_along`).
//!
//! | pin (`session/touching_rails.rs`) | here |
//! |---|---|
//! | `split_touching_rails`: each rail split at `curve_contacts` with another blend's rail on its face | [`meetings`], the splits written with the rails ([`crate::insert`]) |
//! | `foot`: an end of one rail dropped on the other | the meeting's own parameter on the other rail: one search answers both |
//! | `rail_side`, `insert_rail_pieces_after`: the pseudo-B-rep's rail lists | none: a rail's pieces are its slot's, in spine order |
//!
//! Two rails that **cross** are not a touch: between their crossings each blend's band covers
//! the support the other keeps, and a body split there has faces that run through each other
//! (row `PF711`). [`Cross`] refuses them, before anything is written.
//!
//! **Proof.** Two straight rails one of which stays clear of the other's line, or on it, are
//! dropped, and two arcs of one circle. So is each other pair of rails on one support, of
//! different faces, proved apart, or to meet only at ends they share
//! ([`Curve::proved_places`]). What is searched below is a pair not so proved. A meeting found
//! is certified the only one where the proof gives one place inside, or, for a touch, where the
//! rails come within the reach on one stretch about it only, and have no other point in common
//! past the reach of it ([`Curve::meets_only_at`]). Else the result owes
//! [`RailMeetings`](scx_num::cert::Owed::RailMeetings) (row `PF853`), as it does where none is
//! found.
//!
//! **Search.** Such a pair is sampled at [`SAMPLES`] points each; a pair whose nearest samples
//! lie further apart than the two
//! sample spacings cannot meet, and one whose nearest samples are an end of both within the
//! reach (neighbours on a chain, a corner's rails) meets there and is not searched for a
//! touch. Otherwise the nearest pair is refined by golden-section
//! search, the distance to the other rail itself a golden-section minimum around its sample:
//! a meeting is a point where the two lie within the reach, placed at the middle of the short
//! run over which they do ([`run_middle`], row `PF575`): rails whose bands overlap by less than the
//! reach cross twice in it and meet between. Rails that overlap by more, up to the pin's
//! tolerance (the join), meet at both crossings and run together between ([`lens`], row
//! `PF4355`). One meeting per pair is taken otherwise. Where the
//! nearest samples are an end both share and the rails come near again past it, the search
//! refines each other local nearest sample too (row `PF785`), so a touch inside two rails that
//! share an end is found and splits them, as the pin's every `curve_contacts` point does.
//!
//! **Crossing.** A pair that comes within the reach is judged over its whole overlap, not at
//! the one meeting ([`crosses`]): the signed offset of one rail across the other, in the
//! support, at each sample near it, and at the least offset between samples. Rails that touch
//! keep one sign, to the reach that makes two points one vertex; rails that cross lie further
//! than it on both sides. Each is judged across the other: a rail that ends just past the
//! other shows it at its own end, where the other's nearest samples may lie either side of the
//! place and have no foot between. The sign is only compared with itself, so neither rail's kept side
//! is asked. Rails that never come within the reach share no vertex, and the room check
//! ([`crate::room`]) judges their blends. Rails that share an end do share a vertex: they are
//! judged too where they close up again past that end, or leave it nearly along each other.

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use crate::{BlendFace, FaceRail};
use scx_brep::FaceId;
use scx_curve::circle_gap::same_circle;
use scx_curve::proximity::{Overlap, Run};
use scx_curve::{Circle, Curve, CurveError, Foot, Inversion, Line};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// Points each rail is sampled at before the nearest pair is refined.
const SAMPLES: usize = 32;

/// The pin's band samples of a rail (`geometry_bands_clear_other_rails`): its sixteenths.
const BAND_SAMPLES: u32 = 16;

/// The pieces of a band rail, and the steps along its run, that bound the band's width
/// ([`band_width_bound`]; the pin's `RAIL_SUBDIV` and `EDGE_SAMPLES`).
const BAND_PIECES: u32 = 32;

/// The halvings of a rail's range [`straight_band_clear`] reads its boxes to: 1024 boxes at
/// the deepest, each a thousandth of the rail.
const CLEAR_DEPTH: u32 = 10;

/// The points of each rail [`reach_band_clear`] reads before the boxes: a rail nearer the
/// run at one of them than the band's rail stands off it at one of its own is refused there.
const PROBE_POINTS: u32 = 16;

/// The boxes of a band's rail its widest chord is read over ([`reach_band_clear`]): an arc
/// piece of a 1024th of a turn stands off its chord by under `2e-5` of its radius.
const REACH_PIECES: u32 = 1024;

/// Golden-section steps for each refinement: the bracket shrinks to 0.618^60 of a sample
/// spacing, below rounding.
const STEPS: usize = 60;

/// Bisection steps for the point crossed at, for the last point with a foot, and for each end
/// of a run within the reach: the bracket halves to 2^-40 of a sample, below rounding.
const HALVE: usize = 40;

/// One rail of a meeting: its chain, face and rail (0 or 1), the parameter on its curve,
/// and the end (0 or 1) the meeting is at, if it is at one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RailAt {
    pub(crate) chain: usize,
    pub(crate) face: usize,
    pub(crate) rail: usize,
    pub(crate) t: f64,
    pub(crate) end: Option<usize>,
}

/// Two rails of different faces on one support meeting at `point`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Meeting {
    pub(crate) a: RailAt,
    pub(crate) b: RailAt,
    pub(crate) point: Point3,
    /// How far each rail is from `point`.
    pub(crate) gap: f64,
    /// Whether it is proved the pair's only meeting.
    pub(crate) proved: bool,
    /// Whether the two run together from here ([`runs_along`]).
    pub(crate) along: bool,
}

/// What [`meetings`] found.
#[derive(Debug, Default)]
pub(crate) struct Met {
    pub(crate) at: Vec<Meeting>,
    /// The pairs of rails (chain, face, rail) found to meet nowhere inside, at samples only.
    pub(crate) open: Vec<[[usize; 3]; 2]>,
}

/// Two rails of different faces on one support that cross: their chains and faces, and where.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Cross {
    pub(crate) faces: [(usize, usize); 2],
    pub(crate) support: FaceId,
    pub(crate) point: Point3,
}

/// Why the rails' meetings are not answered.
#[derive(Debug)]
pub(crate) enum TouchError {
    Cross(Cross),
    /// Every pair that crosses does so past free ends of both blends' edges (the pin's
    /// `bands_crossing_past_ends`, #22798), in the order judged: none crosses elsewhere.
    PastEnds(Vec<Cross>),
    /// The band test's crossings of a rail and a band's rail ([`rail_in_band`]) are not read:
    /// the curves' meeting search refused for a cause other than the budget or a stop (only a
    /// range that is not finite or a NURBS weight that is not positive), as the pin propagates
    /// `curve_crossings`' error.
    Crossings {
        /// The support the two rails lie on.
        face: FaceId,
        /// The search's cause.
        cause: CurveError,
    },
    Exhausted(Exhausted),
    Stopped,
}

struct Sampled<'a> {
    chain: usize,
    face: usize,
    rail: usize,
    on: &'a FaceRail,
    curve: &'a Curve,
    over: Extent1d,
    points: Vec<Point3>,
    /// The largest distance between two consecutive samples.
    spacing: f64,
}

fn param(over: Extent1d, k: usize) -> f64 {
    over.min() + over.length() * (k as f64) / ((SAMPLES - 1) as f64)
}

/// The minimum of `g` over `[lo, hi]` by golden-section search of `steps` steps: its argument
/// and value.
fn golden(lo: f64, hi: f64, steps: usize, g: impl Fn(f64) -> f64) -> (f64, f64) {
    const R: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - R * (b - a);
    let mut d = a + R * (b - a);
    let (mut gc, mut gd) = (g(c), g(d));
    for _ in 0..steps {
        if gc <= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - R * (b - a);
            gc = g(c);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + R * (b - a);
            gd = g(d);
        }
    }
    if gc <= gd { (c, gc) } else { (d, gd) }
}

impl<'a> Sampled<'a> {
    fn of([chain, face, rail]: [usize; 3], on: &'a FaceRail) -> Self {
        let over = on.over();
        let points: Vec<Point3> = (0..SAMPLES)
            .map(|k| on.curve().point(param(over, k)))
            .collect();
        let spacing = points
            .windows(2)
            .map(|w| match w {
                [p, q] => (*q - *p).length(),
                _ => 0.0,
            })
            .fold(0.0, f64::max);
        Self {
            chain,
            face,
            rail,
            on,
            curve: on.curve(),
            over,
            points,
            spacing,
        }
    }
}

/// The meetings of every pair of rails of different faces on one support, `reach` the
/// distance within which two points are one vertex and `surface` a support's surface.
/// `join` (at least `reach`) is the distance within which two rails touch rather than cross
/// ([`judge`]): the pin's (`split_touching_rails` takes `curve_contacts` within the solvers'
/// largest tolerance, row `PF4327`), so rails whose bands overlap by less than it are no
/// crossing. Where they overlap by less than `reach` they meet once, between their two
/// crossings; by more, they meet at both, and run together between ([`lens`], row `PF4355`).
/// `past_ends` says whether a crossing lies past free ends of both blends' edges (the pin's
/// band check, `FilletSession::bands_crossing_past_ends`, #22798): such a crossing is noted
/// and the other pairs are judged on, as the pin judges them; any other crossing refuses at
/// once.
///
/// # Errors
///
/// Two rails that cross ([`TouchError::Cross`]), or, where every crossing found lies past
/// free ends, those crossings ([`TouchError::PastEnds`]); a spent budget and a set `stop`.
pub(crate) fn meetings<'s>(
    all: &[Vec<BlendFace>],
    surface: impl Fn(FaceId) -> Option<&'s Surface>,
    past_ends: impl Fn(&Cross) -> bool,
    reach: f64,
    join: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Met, TouchError> {
    let join = join.max(reach);
    // the rails, unsampled: a blend with no two faces' rails on one support, or only straight
    // ones that lie apart, pays nothing past this list
    let mut found = Vec::new();
    for (chain, got) in all.iter().enumerate() {
        for (face, f) in got.iter().enumerate() {
            for (rail, r) in f.rails().iter().enumerate() {
                if !r.is_pole() {
                    found.push((r.face(), chain, face, rail, r));
                }
            }
        }
    }
    let mut out = Met::default();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (i, a) in found.iter().enumerate() {
        for (j, b) in found.iter().enumerate().skip(i + 1) {
            if a.0 != b.0 || (a.1, a.2) == (b.1, b.2) {
                continue;
            }
            let [x, y] = [a, b].map(|r| ([r.1, r.2, r.3], r.4));
            if lines_miss((a.4.curve(), a.4.over()), (b.4.curve(), b.4.over()), reach)
                || one_circle(a.4.curve(), b.4.curve(), reach)
            {
                runs_along(x, y, reach, &mut out.at);
                runs_along(y, x, reach, &mut out.at);
            } else if let Some(run) = run_together(a.4, b.4, reach, budget, stop)? {
                run_ends(x, y, &run, reach, &mut out.at);
            } else {
                pairs.push((i, j));
            }
        }
    }
    if pairs.is_empty() {
        return Ok(out);
    }
    // the pairs not proved to meet nowhere but at ends they share, each with whether it is
    // proved to meet once inside
    let mut near = Vec::new();
    for (i, j) in pairs {
        budget.charge(1).map_err(TouchError::Exhausted)?;
        let (Some(a), Some(b)) = (found.get(i), found.get(j)) else {
            continue;
        };
        let places =
            a.4.curve()
                .proved_places(a.4.over(), b.4.curve(), b.4.over(), reach, stop)
                .map_err(|_| TouchError::Stopped)?;
        let inside = places.map(|p| p.iter().filter(|x| !x.ends).count());
        if inside != Some(0) {
            near.push((i, j, inside == Some(1)));
        }
    }
    let mut sampled: Vec<Option<Sampled<'_>>> = Vec::new();
    sampled.resize_with(found.len(), || None);
    for &(i, j, _) in &near {
        for k in [i, j] {
            let (Some(slot), Some(&(_, chain, face, rail, r))) = (sampled.get_mut(k), found.get(k))
            else {
                continue;
            };
            if slot.is_some() {
                continue;
            }
            *slot = Some(Sampled::of([chain, face, rail], r));
        }
    }
    let mut crossing: Vec<Cross> = Vec::new();
    for (i, j, once) in near {
        let (Some(Some(a)), Some(Some(b))) = (sampled.get(i), sampled.get(j)) else {
            continue;
        };
        match judge(a, b, || surface(a.on.face()), join) {
            Ok(Some(met)) => {
                match surface(a.on.face()).and_then(|on| lens(a, b, &met, on, reach)) {
                    Some(pair) => out.at.extend(pair),
                    None => out.at.push(Meeting {
                        proved: once || only_touch(a, b, met.point, join, stop)?,
                        ..met
                    }),
                }
            }
            Ok(None) => out.open.push([a, b].map(|s| [s.chain, s.face, s.rail])),
            Err(point) => {
                let cross = Cross {
                    faces: [(a.chain, a.face), (b.chain, b.face)],
                    support: a.on.face(),
                    point,
                };
                if !past_ends(&cross) {
                    return Err(TouchError::Cross(cross));
                }
                crossing.push(cross);
            }
        }
    }
    if !crossing.is_empty() {
        return Err(TouchError::PastEnds(crossing));
    }
    Ok(out)
}

/// One edge of a band's run (the pin's band check, `geometry_bands_clear_other_rails`,
/// #18823): the blended edge and the edges of its tangent chain that meet it, each with which
/// of its ends are ends of the run (no other edge of the run shares them).
pub(crate) struct RunEdge<'a> {
    pub(crate) curve: &'a Curve,
    pub(crate) over: Extent1d,
    pub(crate) ends: [Point3; 2],
    pub(crate) free: [bool; 2],
}

/// A sample of a rail found inside another blend's band by [`rail_in_band`].
pub(crate) struct InBand {
    /// The sample.
    pub(crate) point: Point3,
    /// Its foot on the band's run.
    pub(crate) foot: Point3,
    /// The band's width at the sample (its chord from rail to run).
    pub(crate) width: f64,
    /// The free ends of the run edge the foot lies on, each with that edge's other end
    /// (the pin's `run_free_ends`), for the caller's #19967 test.
    pub(crate) free_ends: Vec<(Point3, Point3)>,
    /// Where the sample lies past an end of the band's own edge, in the band's run-on
    /// (#18563, [`past_end_inside`]): that end. The caller judges it further: on the face,
    /// at a corner (#21749, [`in_corner_wedge`]) or past a free end of the sample's own edge
    /// too (#22798).
    pub(crate) past_end: Option<Point3>,
}

/// The curve's certified boxes over `over` on [`BAND_PIECES`] pieces; `None` where one cannot be enclosed.
fn piece_boxes(curve: &Curve, over: Extent1d) -> Option<Vec<Extent3d>> {
    let mut out = Vec::with_capacity(BAND_PIECES as usize);
    for i in 0..BAND_PIECES {
        let at = |k: u32| over.min() + over.length() * (f64::from(k) / f64::from(BAND_PIECES));
        let (lo, hi) = (at(i), at(i + 1));
        if hi <= lo {
            continue;
        }
        let p = curve.enclose_over(lo, hi);
        out.push(Extent3d::from_corners(
            Point3::new(p.x.lo, p.y.lo, p.z.lo),
            Point3::new(p.x.hi, p.y.hi, p.z.hi),
        )?);
    }
    Some(out)
}

/// Certified enclosures of one kept curve.
struct Boxes {
    whole: Option<Extent3d>,
    pieces: Vec<Extent3d>,
}

impl Boxes {
    fn new(curve: &Curve, over: Extent1d) -> Option<Self> {
        let pieces = piece_boxes(curve, over)?;
        Some(Self {
            whole: pieces.iter().copied().reduce(Extent3d::union),
            pieces,
        })
    }

    fn apart(&self, other: &Self, gap: f64) -> bool {
        // Each piece is inside the union. Fall back to the same piece
        // comparisons when the two unions do not prove separation.
        self.whole
            .zip(other.whole)
            .is_some_and(|(x, y)| x.min_distance(&y) > gap)
            || self
                .pieces
                .iter()
                .all(|x| other.pieces.iter().all(|y| x.min_distance(y) > gap))
    }
}

/// One rail's bounds for a single call to the band check. Keep failed
/// enclosures as well, so every pair still falls through to the same tests.
#[derive(Default)]
pub(crate) struct BandBounds {
    rail: core::cell::OnceCell<Option<Boxes>>,
    width: core::cell::OnceCell<Option<f64>>,
    run: core::cell::OnceCell<Option<Vec<Boxes>>>,
}

impl BandBounds {
    fn boxes(&self, rail: &FaceRail) -> Option<&Boxes> {
        self.rail
            .get_or_init(|| Boxes::new(rail.curve(), rail.over()))
            .as_ref()
    }
}

/// Whether `rail` can hold no sample inside the band of `band` beside `run` (the pin's prune,
/// `band_reach_bound`, #16645), proved on certified piece boxes ([`BAND_PIECES`] a curve):
/// with `wide` a bound on the band's width ([`band_width_bound`]), a sample inside short of
/// the run by `apart` lies within `sqrt 2 wide` of the band's rail (its chord coordinate in
/// `(0, width)` and its distance to the run's point under `width`), and one within `apart` of
/// the run lies there. So a rail farther than `sqrt 2 wide + margin` from the band's rail and
/// farther than `apart + margin` from the run has none. False where a piece cannot be
/// enclosed.
pub(crate) fn band_clear(
    (a, rail): (&BandBounds, &FaceRail),
    (b, band): (&BandBounds, &FaceRail),
    run: &[RunEdge<'_>],
    apart: f64,
    margin: f64,
) -> bool {
    let Some(wide) = *b.width.get_or_init(|| band_width_bound(band, run)) else {
        return false;
    };
    let (Some(xs), Some(ys)) = (a.boxes(rail), b.boxes(band)) else {
        return false;
    };
    if !xs.apart(ys, core::f64::consts::SQRT_2 * wide + margin) {
        return false;
    }
    b.run
        .get_or_init(|| run.iter().map(|x| Boxes::new(x.curve, x.over)).collect())
        .as_ref()
        .is_some_and(|edges| edges.iter().all(|ys| xs.apart(ys, apart + margin)))
}

/// Whether no point of `rail` can lie inside the band of a straight `band` rail beside `run`
/// as [`rail_in_band`] judges a point (rows `PF2286`, the bands' strips): the closed form of
/// the band test where the band's rail is a line, proved on certified boxes, so a pass needs
/// no samples and owes no [`Owed::RailBand`](scx_num::cert::Owed::RailBand).
///
/// With `a + s u` the band's line over its kept part `s0 < s < s1`, `m` the unit normal of
/// `u` toward the run's first point and `n` the unit normal of both, a point `p` the test
/// finds inside has its nearest point `r` of the kept part strictly inside it, so
/// `p - r = d m + h n` square to `u`, `d = (p - a)·m`, `h = (p - a)·n`, and `p`'s own
/// parameter `(p - a)·u / u·u` lies in `(s0, s1)`: the band is the strip of its stations, as
/// the strip a blend of a straight edge takes off a plane is.
/// Beside the edge `|p - e| < |e - r|` for `e` the run's point
/// nearest `r`, so `|d| <= |p - r| < 2 |e - r| <= 2 W`, `W` the run's reach from the kept
/// part (each line of the run bounds it from the kept ends: the distance to a segment is
/// convex); past an end of the band's own edge (`own`, [`past_end_inside`]) `|p - r|` is
/// under the end's distance to the line. So no point is inside farther than `reach`, the
/// larger of those, toward the run. Every chord the test measures runs from `r` to a point
/// `q` of the run (its foot on the run, or past an end the end itself) and `p` is inside
/// only where `(p - r)·(q - r) > 0`. Where every point of the run has `(q - a)·m >= m0 > 0`
/// and `|(q - a)·n| <= n1`, that asks `d m0 > -|h| n1`: a point with `d <= -|h| n1 / m0` is
/// not inside. Where only `(q - a)·m >= 0` holds, the chord's reading is at most
/// `max(d, 0) + |h|`, and a point where that is at most `tol` is not inside.
///
/// Each of the four is linear in the point, so a certified box of the rail
/// ([`Curve::enclose_over`]) is judged by interval arithmetic: a box whose parameters miss
/// `(s0, s1)`, or that stands `reach` off toward the run, or behind the band's rail by either
/// bound, holds no point inside. The rail's range is halved, box by box, to [`CLEAR_DEPTH`]
/// halvings. False where the band's rail is not a line, a box cannot be enclosed or stays
/// undecided at that depth: the samples then judge the pair.
///
/// perf: 32 enclosures of each run edge; per box of the rail, one enclosure and a handful of
/// interval products; at most `2^(CLEAR_DEPTH + 1)` boxes.
pub(crate) fn straight_band_clear(
    rail: &FaceRail,
    band: &FaceRail,
    run: &[RunEdge<'_>],
    own: Option<[Point3; 2]>,
    tol: f64,
) -> bool {
    let Curve::Line(line) = band.curve() else {
        return false;
    };
    let Some(first) = run.first() else {
        return false;
    };
    let kept = band.over();
    let iv = |p: Point3| p.map(Ivl::from);
    let a = iv(line.origin());
    let d = line.direction();
    let u = Vec3::new(Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z));
    let uu = u.dot(u);
    // `m` along the part of `w` normal to `u`, `n` normal to both: exact up to the
    // intervals' rounding
    let w = iv(first.ends[0]) - a;
    let m = w * uu - u * u.dot(w);
    let n = u.cross(m);
    let (nm, nn) = (m.dot(m).sqrt(), n.dot(n).sqrt());
    if !(uu.lo > 0.0 && nm.lo > 0.0 && nn.lo > 0.0) {
        return false;
    }
    // a point's distances along `m` and `n` from the band's line
    let across = |q: Point3<Ivl>| {
        let from = q - a;
        (from.dot(m) / nm, from.dot(n) / nn)
    };
    let corners = |x: &Extent3d| {
        let (lo, hi) = (x.min(), x.max());
        Point3::new(
            Ivl::new(lo.x, hi.x),
            Ivl::new(lo.y, hi.y),
            Ivl::new(lo.z, hi.z),
        )
    };
    // the run's least distance toward `m` and largest off the plane
    let (mut toward, mut off_plane) = (f64::INFINITY, 0.0_f64);
    for x in run {
        let Some(ys) = piece_boxes(x.curve, x.over) else {
            return false;
        };
        for y in &ys {
            let (dm, dn) = across(corners(y));
            toward = toward.min(dm.lo);
            off_plane = off_plane.max(dn.mag());
        }
    }
    // the run's reach from the kept part: the least over the run's lines of the farther
    // kept end's distance to that line's segment
    let kept_ends = [kept.min(), kept.max()].map(|s| a + u * Ivl::from(s));
    let mut beside = f64::INFINITY;
    for x in run.iter().filter(|x| matches!(x.curve, Curve::Line(_))) {
        let [p0, p1] = x.ends.map(iv);
        let reach = kept_ends
            .iter()
            .map(|&r| segment_distance(r, p0, p1))
            .fold(0.0_f64, f64::max);
        beside = beside.min(reach);
    }
    let past = own.map_or(0.0_f64, |ends| {
        ends.iter()
            .map(|&q| {
                let (dm, dn) = across(iv(q));
                (dm * dm + dn * dn).sqrt().hi
            })
            .fold(0.0, f64::max)
    });
    let reach = (Ivl::from(2.0) * Ivl::from(beside)).hi.max(past);
    let behind = (toward > 0.0).then(|| Ivl::from(off_plane) / Ivl::from(toward));
    let clear = |x: Point3<Ivl>| {
        let from = x - a;
        let s = from.dot(u) / uu;
        if s.hi <= kept.min() || s.lo >= kept.max() {
            return true;
        }
        let (dm, dn) = across(x);
        if dm.lo >= reach {
            return true;
        }
        let h = Ivl::from(dn.mag());
        if behind.is_some_and(|k| (dm + h * k).hi <= 0.0) {
            return true;
        }
        toward >= 0.0 && (Ivl::from(dm.hi.max(0.0)) + h).hi <= tol
    };
    halves_clear(rail, clear)
}

/// Whether no point of `rail` can lie inside the band of `band` beside `run` as
/// [`rail_in_band`] judges a point, by the band's reach (the band's rail a line or a circle,
/// its run of lines and circles): the closed form of the band test that needs no strip, so a
/// round band's pair owes no [`Owed::RailBand`](scx_num::cert::Owed::RailBand) where it
/// holds.
///
/// Beside the run, a point `p` the test finds inside has `|p - e| < |e - r|`, `r` the band
/// rail's point nearest `p` and `e` the run's point nearest `r`: so `p` is nearer the run
/// than `W`, the band's widest chord (the largest distance from a point of the band's rail
/// to the run). Past an end of the band's own edge (`own`, [`past_end_inside`]) it is
/// nearer the band's rail than that end's distance to the rail's curve. So a rail all of
/// whose points stand at least `W` from the run, and, where the edge has ends, at least the
/// ends' distance from the band's rail, holds no point inside: two bands on a wall whose
/// widths do not fill it (a tube's two rims, a boss's foot and a floor's edge).
///
/// The distances are closed forms over certified boxes: to a circle `sqrt((rho - R)^2 +
/// z^2)` in its frame (an arc is no nearer than its circle), to a line across it, to a
/// segment ([`segment_distance`]). `W` is read over [`REACH_PIECES`] boxes of the band's
/// rail, each against the run's lines and closed circles; the rail's boxes are halved to
/// [`CLEAR_DEPTH`] halvings. False where a curve is of another kind, a box cannot be
/// enclosed or stays undecided.
///
/// perf: [`REACH_PIECES`] enclosures of the band's rail and a handful of interval products
/// each; at most `2^(CLEAR_DEPTH + 1)` boxes of the rail, each against every run edge.
pub(crate) fn reach_band_clear(
    rail: &FaceRail,
    band: &FaceRail,
    run: &[RunEdge<'_>],
    own: Option<[Point3; 2]>,
    tol: f64,
) -> bool {
    let closed = |x: &RunEdge<'_>| {
        (x.ends[0] - x.ends[1]).length() <= tol && x.over.length() > core::f64::consts::PI
    };
    // the run's least distance from a box, and an upper bound from one
    let from_run = |b: Point3<Ivl>| {
        run.iter().try_fold(f64::INFINITY, |least, x| {
            let d = match x.curve {
                Curve::Circle(c) => circle_distance(b, c).lo,
                Curve::Line(l) => line_distance(b, l).lo,
                _ => return None,
            };
            Some(least.min(d))
        })
    };
    let to_run = |b: Point3<Ivl>| {
        run.iter()
            .filter_map(|x| match x.curve {
                Curve::Circle(c) if closed(x) => Some(circle_distance(b, c).hi),
                Curve::Line(_) => {
                    let [p0, p1] = x.ends.map(|q| q.map(Ivl::from));
                    Some(segment_distance(b, p0, p1))
                }
                _ => None,
            })
            .reduce(f64::min)
    };
    let to_band = |b: Point3<Ivl>| match band.curve() {
        Curve::Circle(c) => Some(circle_distance(b, c)),
        Curve::Line(l) => Some(line_distance(b, l)),
        _ => None,
    };
    if !matches!(band.curve(), Curve::Circle(_) | Curve::Line(_)) {
        return false;
    }
    let kept = band.over();
    // a cheap refusal before the widest chord (perf): that chord is no shorter than any point
    // of the band's rail stands off the run, so a point of the rail nearer the run than one
    // of them leaves the reach unproved, as the boxes would find
    let point = |c: &Curve, over: Extent1d, k: u32| {
        let t = over.min() + over.length() * (f64::from(k) / f64::from(PROBE_POINTS));
        c.enclose_over(t, t)
    };
    let mut least_widest = 0.0_f64;
    for k in 0..=PROBE_POINTS {
        match from_run(point(band.curve(), kept, k)) {
            Some(d) if d.is_finite() => least_widest = least_widest.max(d),
            _ => return false,
        }
    }
    if (0..=PROBE_POINTS)
        .any(|k| from_run(point(rail.curve(), rail.over(), k)).is_none_or(|d| d < least_widest))
    {
        return false;
    }
    let mut widest = 0.0_f64;
    for i in 0..REACH_PIECES {
        let at = |k: u32| kept.min() + kept.length() * (f64::from(k) / f64::from(REACH_PIECES));
        let x = band.curve().enclose_over(at(i), at(i + 1));
        match to_run(x) {
            Some(w) if w.is_finite() => widest = widest.max(w),
            _ => return false,
        }
    }
    let past = match own {
        None => None,
        Some(ends) => {
            let mut most = 0.0_f64;
            for q in ends {
                match to_band(q.map(Ivl::from)) {
                    Some(d) if d.hi.is_finite() => most = most.max(d.hi),
                    _ => return false,
                }
            }
            Some(most)
        }
    };
    let clear = |x: Point3<Ivl>| {
        from_run(x).is_some_and(|d| d >= widest)
            && past.is_none_or(|w| to_band(x).is_some_and(|d| d.lo >= w))
    };
    halves_clear(rail, clear)
}

/// Whether `clear` holds on every box of `rail`, its range halved box by box to
/// [`CLEAR_DEPTH`] halvings ([`straight_band_clear`], [`reach_band_clear`]). A box that is not
/// clear is read first at its middle point: where `clear` fails there it fails on every box
/// that holds that point (each form is a bound on the box's enclosure, no looser on a smaller
/// box), so the rail is left to the samples at once rather than after halving down to the
/// depth. False where a box cannot be enclosed.
///
/// perf: per box one enclosure and one `clear`; a box that is not clear one more of each, at
/// its middle.
fn halves_clear(rail: &FaceRail, clear: impl Fn(Point3<Ivl>) -> bool) -> bool {
    let finite = |x: &Point3<Ivl>| x.x.is_finite() && x.y.is_finite() && x.z.is_finite();
    let over = rail.over();
    let mut boxes = vec![(over.min(), over.max(), 0_u32)];
    while let Some((lo, hi, depth)) = boxes.pop() {
        let x = rail.curve().enclose_over(lo, hi);
        if !finite(&x) {
            return false;
        }
        if clear(x) {
            continue;
        }
        let mid = 0.5 * (lo + hi);
        if depth >= CLEAR_DEPTH || !(lo < mid && mid < hi) {
            return false;
        }
        let at = rail.curve().enclose_over(mid, mid);
        if !finite(&at) || !clear(at) {
            return false;
        }
        boxes.push((mid, hi, depth + 1));
        boxes.push((lo, mid, depth + 1));
    }
    true
}

/// The distances from the points of `b` to the circle `c`: `sqrt((rho - R)^2 + z^2)` in its
/// frame, `rho` the distance from its axis and `z` along it.
fn circle_distance(b: Point3<Ivl>, c: &Circle) -> Ivl {
    let f = c.frame();
    let axis = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let d = b - f.origin().map(Ivl::from);
    let (x, y, z) = (
        d.dot(axis(*f.x())),
        d.dot(axis(*f.y())),
        d.dot(axis(*f.z())),
    );
    let rho = (x * x + y * y).sqrt();
    let off = rho - Ivl::from(c.radius().mm());
    (off * off + z * z).sqrt()
}

/// The distances from the points of `b` to the line `l`, across it.
fn line_distance(b: Point3<Ivl>, l: &Line) -> Ivl {
    let d = l.direction();
    let u = Vec3::new(Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z));
    let from = b - l.origin().map(Ivl::from);
    let across = from.cross(u);
    (across.dot(across) / u.dot(u)).sqrt()
}

/// An upper bound of the distance from `r` to the segment `[p0, p1]`: its distance across
/// the segment's line, and past the nearer end along it where its foot is beyond one.
fn segment_distance(r: Point3<Ivl>, p0: Point3<Ivl>, p1: Point3<Ivl>) -> f64 {
    let along = p1 - p0;
    let from = r - p0;
    let ll = along.dot(along);
    if !matches!(ll.lo.partial_cmp(&0.0), Some(core::cmp::Ordering::Greater)) {
        return from.dot(from).sqrt().hi;
    }
    let len = ll.sqrt();
    let s = from.dot(along) / len;
    let across = (from.dot(from) - s * s).hi.max(0.0);
    let beyond = 0.0_f64.max(-s.lo).max(s.hi - len.lo);
    (Ivl::from(across) + Ivl::from(beyond) * Ivl::from(beyond))
        .sqrt()
        .hi
}

/// A sound bound on the band's width over `band`: no point of the band rail lies farther
/// than it from the run (the pin's `band_reach_bound`, its first part, #16645). The rail is
/// enclosed on [`BAND_PIECES`] pieces and each piece is bounded by its farthest distance to
/// the nearest of the run's witnesses: a straight edge whole (a point's distance to a segment
/// is convex, so a box's farthest is at a corner; the pin's straight-edge case), else the
/// edge's points at [`BAND_PIECES`] steps, each enclosed; any point of the run is a witness
/// for the nearest. `None` where a piece or a point cannot be enclosed.
pub(crate) fn band_width_bound(band: &FaceRail, run: &[RunEdge<'_>]) -> Option<f64> {
    let boxed = |p: Point3<Ivl>| {
        Extent3d::from_corners(
            Point3::new(p.x.lo, p.y.lo, p.z.lo),
            Point3::new(p.x.hi, p.y.hi, p.z.hi),
        )
    };
    let steps = |over: Extent1d| {
        (0..=BAND_PIECES)
            .map(move |i| over.min() + over.length() * (f64::from(i) / f64::from(BAND_PIECES)))
    };
    let mut witnesses = Vec::new();
    let mut segments = Vec::new();
    for x in run {
        if matches!(x.curve, Curve::Line(_)) {
            segments.push(x.ends);
            continue;
        }
        for t in steps(x.over) {
            witnesses.push(boxed(x.curve.point_over(Ivl::new(t, t)))?);
        }
    }
    // a point's distance to a segment is convex, so over a box it is greatest at a corner
    let to_segment = |q: Point3, [a, b]: [Point3; 2]| {
        let ab = b - a;
        let len2 = ab.dot(ab);
        let s = if len2 > 0.0 {
            ((q - a).dot(ab) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (q - (a + ab * s)).length()
    };
    let over = band.over();
    let cuts: Vec<f64> = steps(over).collect();
    let mut wide = 0.0_f64;
    for w in cuts.windows(2) {
        let &[lo, hi] = w else { continue };
        if hi <= lo {
            continue;
        }
        let piece = boxed(band.curve().enclose_over(lo, hi))?;
        let (n, x) = (piece.min(), piece.max());
        let corners = (0..8).map(|i| {
            Point3::new(
                if i & 1 == 0 { n.x } else { x.x },
                if i & 2 == 0 { n.y } else { x.y },
                if i & 4 == 0 { n.z } else { x.z },
            )
        });
        let near_segment = segments
            .iter()
            .map(|&s| {
                corners
                    .clone()
                    .map(|c| to_segment(c, s))
                    .fold(0.0, f64::max)
            })
            .fold(f64::INFINITY, f64::min);
        let near = witnesses
            .iter()
            .map(|q| piece.max_distance(q))
            .fold(near_segment, f64::min);
        wide = wide.max(near);
    }
    wide.is_finite().then_some(wide)
}

/// The samples of `rail` the pin's band test (`geometry_bands_clear_other_rails`, #18823,
/// #20532, #16654, #24996) finds inside the band of the other blend on the same support,
/// between that blend's rail `band` and its run `run` (its edge and the edges of its tangent
/// chain that meet it).
///
/// The pin's samples: `rail` at fifteen points, its sixteenths, and (#18178, rows `PF1970`,
/// `PF2278`) the middle of each piece of the rail between consecutive places where it meets
/// `band`'s rail within `tol`, as the pin cuts at the rails' `curve_crossings`: every point
/// of [`Curve::meetings`] (the pin's `global_curve_intersect`), and the start of each stretch
/// they share. So a piece that dips into the band between two samples is read at its middle,
/// past the rail. The meetings are the curves' own, not [`meetings`]': that search keeps one
/// meeting per pair, and refuses rails it finds crossing before this test runs, so a dip it
/// steps over is found here or nowhere. For each sample `p`:
/// - `e` is `p`'s foot on the run. Where it is at an end of the run that is not an end of the
///   band's own edge (`own`: its two ends, `None` for a closed edge), `p` is beside the band,
///   not across it (#18563). Where it is at an end of the band's own edge and the band's
///   rail has ends, `p` is judged in the band's run-on past that end ([`past_end_inside`]),
///   after the run-on test below, and found inside with [`InBand::past_end`] set.
/// - `r` is the band rail's point nearest `p`. Where it is an end of the rail's kept part,
///   `p` lies past the section that ends the band, on its run-on (#24996): not inside.
/// - `p` is inside where it lies past the rail into the band by more than `tol` along the
///   chord from `r` to `r`'s own foot on the run, short of the run by more than `apart` or
///   within `apart` of it (#20532: a rail running along the band's edge covers it), and nearer
///   that foot than the band is wide. A chord longer than twice the band's width at the foot,
///   plus `apart`, is to the rail's far side, not across this band (#16654); one of `2 apart`
///   or less is no band. `tol` is the pin's solver tolerance and `apart` its ten of them.
///
/// Sampled: a rail can dip into the band between samples, so a pass owes
/// [`Owed::RailBand`](scx_num::cert::Owed::RailBand), which the caller records; a refusal
/// from a sample stands as the pin's. The cuts are found, not always proved
/// ([`Meetings::proved`](scx_curve::Meetings)): a meeting they miss leaves its piece read at
/// the samples only, which the same `RailBand` owes.
///
/// # Errors
///
/// A stop or a spent budget; [`TouchError::Crossings`] where the meeting search refuses
/// otherwise. A drop that fails otherwise (only a NURBS weight that is not positive, which no
/// rail has) leaves that sample unread, as the pin's failed drop does.
///
/// perf: one [`Curve::meetings`] of the two rails over their kept parts, within `tol` (the
/// pin's `curve_crossings`; it skips it where the rails' boxes lie further apart than
/// `tol + margin`, which the meeting search's own hull halving answers at its first step).
pub(crate) fn rail_in_band(
    rail: &FaceRail,
    band: &FaceRail,
    run: &[RunEdge<'_>],
    own: Option<[Point3; 2]>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<InBand>, TouchError> {
    let apart = 10.0 * tol;
    let nearest = |c: &Curve, over: Extent1d, q: Point3, budget: &mut Budget| {
        budget.charge(1).map_err(TouchError::Exhausted)?;
        match c.invert_within(q, Some(&over), budget, stop) {
            Ok(found) => Ok(Some(c.foot_within(&over, q, found))),
            Err(CurveError::Exhausted(x)) => Err(TouchError::Exhausted(x)),
            Err(CurveError::Stopped) => Err(TouchError::Stopped),
            Err(_) => Ok(None),
        }
    };
    // the foot on the run: the nearest of its edges' feet, with the edge's index
    let on_run = |q: Point3, budget: &mut Budget| {
        let mut best: Option<(usize, Foot)> = None;
        for (j, x) in run.iter().enumerate() {
            let Some(f) = nearest(x.curve, x.over, q, budget)? else {
                return Ok(None);
            };
            if best.as_ref().is_none_or(|(_, b)| f.distance < b.distance) {
                best = Some((j, f));
            }
        }
        Ok::<_, TouchError>(best)
    };
    let kept = band.over();
    let band_ends = [kept.min(), kept.max()].map(|t| band.curve().point(t));
    let band_has_ends = (band_ends[0] - band_ends[1]).length() > tol;
    // a rail whose kept part is one point takes no band off this face
    if !band_has_ends && (band.curve().point(kept.mid()) - band_ends[0]).length() <= tol {
        return Ok(Vec::new());
    }
    let over = rail.over();
    // the pin's samples, and (#18178) the middle of each piece of the rail between the
    // places where it meets the band's rail (the pin's `curve_crossings`: each point, and
    // each shared stretch by its start)
    let mut at: Vec<f64> = (1..BAND_SAMPLES)
        .map(|s| over.min() + over.length() * (f64::from(s) / f64::from(BAND_SAMPLES)))
        .collect();
    let cuts: Vec<f64> = match rail
        .curve()
        .meetings(over, band.curve(), kept, tol, budget, stop)
    {
        Ok(met) => met
            .meets
            .iter()
            .map(|m| match m {
                scx_curve::Meeting::Point { t, .. } => t[0],
                scx_curve::Meeting::Overlap { over, .. } => over[0].min(),
            })
            .collect(),
        Err(CurveError::Exhausted(x)) => return Err(TouchError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TouchError::Stopped),
        Err(cause) => {
            return Err(TouchError::Crossings {
                face: rail.face(),
                cause,
            });
        }
    };
    if !cuts.is_empty() {
        let mut ends = vec![over.min()];
        ends.extend(
            cuts.iter()
                .copied()
                .filter(|&t| t > over.min() && t < over.max()),
        );
        ends.push(over.max());
        ends.sort_by(f64::total_cmp);
        at.extend(ends.windows(2).filter_map(|w| match *w {
            [lo, hi] if lo < hi => Some(0.5 * (lo + hi)),
            _ => None,
        }));
    }
    let mut inside = Vec::new();
    for t in at {
        let p = rail.curve().point(t);
        let Some((j, foot_p)) = on_run(p, budget)? else {
            continue;
        };
        let Some(edge) = run.get(j) else { continue };
        let e = foot_p.point;
        let at_run_end = (edge.free[0]
            && (foot_p.at <= edge.over.min() || (e - edge.ends[0]).length() <= tol))
            || (edge.free[1]
                && (foot_p.at >= edge.over.max() || (e - edge.ends[1]).length() <= tol));
        // (#18563) past an end of the band's own edge the band runs on with its rail's kept
        // part; past another end of the run (a tangent chain's), beside the band
        let past_end = own
            .filter(|_| at_run_end && band_has_ends)
            .filter(|ends| ends.iter().any(|&q| (e - q).length() <= tol));
        if at_run_end && past_end.is_none() {
            continue;
        }
        let Some(on_rail) = nearest(band.curve(), kept, p, budget)? else {
            continue;
        };
        let r = on_rail.point;
        if band_has_ends
            && (on_rail.at <= kept.min()
                || on_rail.at >= kept.max()
                || band_ends.iter().any(|&q| (r - q).length() <= tol))
        {
            continue; // past the section that ends the band (#24996)
        }
        if let Some([q0, q1]) = past_end {
            let other = if (e - q0).length() <= (e - q1).length() {
                q1
            } else {
                q0
            };
            let at = PastEnd {
                end: e,
                other,
                sample: p,
                on_rail: (on_rail.at, r),
            };
            if let Some(width) = past_end_inside(band, at, tol, apart, budget, stop)? {
                inside.push(InBand {
                    point: p,
                    foot: e,
                    width,
                    free_ends: Vec::new(),
                    past_end: Some(e),
                });
            }
            continue;
        }
        // `|p - e| >= |e - r| + apart` leaves `p` farther than the band's width from its run
        if (p - e).length() >= (e - r).length() + apart {
            continue;
        }
        let Some((_, foot_r)) = on_run(r, budget)? else {
            continue;
        };
        let e = foot_r.point;
        let chord = e - r;
        let width = chord.length();
        // (#16654) the rail's point nearest `p` spans this band only near the rail's point
        // across from `e`
        if let Some(across) = nearest(band.curve(), kept, e, budget)?
            && width > 2.0 * (across.point - e).length() + apart
        {
            continue;
        }
        if width <= 2.0 * apart {
            continue;
        }
        let from_rail = (p - r).dot(chord) / width;
        let at_edge = (p - foot_p.point).length() <= apart;
        if from_rail > tol && (at_edge || from_rail < width - apart) && (p - e).length() < width {
            let free_ends = [
                edge.free[0].then_some((edge.ends[0], edge.ends[1])),
                edge.free[1].then_some((edge.ends[1], edge.ends[0])),
            ]
            .into_iter()
            .flatten()
            .collect();
            inside.push(InBand {
                point: p,
                foot: foot_p.point,
                width,
                free_ends,
                past_end: None,
            });
        }
    }
    Ok(inside)
}

/// A sample of the band test whose foot on the band's run is an end of the band's own edge
/// ([`past_end_inside`]; the pin's `PastRunEnd`).
#[derive(Clone, Copy)]
struct PastEnd {
    /// The edge's end: the sample's foot on the run.
    end: Point3,
    /// The edge's other end.
    other: Point3,
    /// The sample.
    sample: Point3,
    /// The point of the band's rail nearest the sample, by its parameter, inside the rail's
    /// kept part.
    on_rail: (f64, Point3),
}

/// The foot of `q` on `curve` over its whole domain (the pin's drop over the rail's natural
/// interval), its parameter taken into the period from `from` on a periodic curve. `None`
/// where the drop fails other than by a stop or a spent budget (only a NURBS weight that is
/// not positive, which no rail has), as the band test's own drops.
fn foot_on_whole(
    curve: &Curve,
    q: Point3,
    from: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, TouchError> {
    budget.charge(1).map_err(TouchError::Exhausted)?;
    let domain = curve.domain();
    let whole = match domain {
        scx_num::domain::ParamDomain::Bounded(x) => Some(x),
        _ => None,
    };
    let found = match curve.invert_within(q, whole.as_ref(), budget, stop) {
        Ok(found) => found,
        Err(CurveError::Exhausted(x)) => return Err(TouchError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TouchError::Stopped),
        Err(_) => return Ok(None),
    };
    let mut foot = match &whole {
        Some(x) => curve.foot_within(x, q, found),
        None => found.into_foot(),
    };
    if let Some(period) = domain.period() {
        foot.at = from + (foot.at - from).rem_euclid(period);
    }
    Ok(Some(foot))
}

/// The pin's band test past an end of the band's own edge (#18563,
/// `inside_band_past_run_end`): whether the sample lies in the band's run-on, the part of the
/// band beside the rail's kept part past the edge's end, and the band's width there. The
/// band's section at that end goes from the rail's point across from the end to the end. The
/// run-on is the rail's part from that point to the end of its kept part on the side away from
/// the edge (the side the point across from the edge's other end does not lie on). The sample
/// is in the run-on's band where its nearest point of the rail lies strictly within the
/// run-on, and it lies on the end's side of the rail in the end section's direction, further
/// than `tol` from the rail and short of that section's width by more than `apart`, and nearer
/// the rail than that width, as the test beside the edge judges a sample. The section's
/// direction is the end's, not the rail's at the sample's nearest point: the two agree where
/// the run-on is straight and stays on a plane. A rail without a point across from either
/// end, or a section no wider than `2 apart`, takes no band there.
fn past_end_inside(
    band: &FaceRail,
    at: PastEnd,
    tol: f64,
    apart: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TouchError> {
    let PastEnd {
        end,
        other,
        sample,
        on_rail: (t, r),
    } = at;
    let kept = band.over();
    let curve = band.curve();
    let (Some(across), Some(across_other)) = (
        foot_on_whole(curve, end, kept.min(), budget, stop)?,
        foot_on_whole(curve, other, kept.min(), budget, stop)?,
    ) else {
        return Ok(None);
    };
    // the run-on: from the point across from the end to the kept end on the side away from
    // the point across from the edge's other end
    let (lo, hi) = if across_other.at <= across.at {
        (across.at, kept.max())
    } else {
        (kept.min(), across.at)
    };
    if !(t > lo && t < hi) {
        return Ok(None);
    }
    let section = end - across.point;
    let width = section.length();
    if !matches!(
        width.partial_cmp(&(2.0 * apart)),
        Some(core::cmp::Ordering::Greater)
    ) {
        return Ok(None);
    }
    let from_rail = (sample - r).dot(section) / width;
    Ok(
        (from_rail > tol && from_rail < width - apart && (sample - r).length() < width)
            .then_some(width),
    )
}

/// The pin's corner wedge (#21749, `inside_corner_wedge`): whether a sample past a band's
/// edge's end at a corner, already inside that band's run-on ([`past_end_inside`]), lies in
/// the material the corner takes off. Past a corner where two edges meet on the face, each of
/// the face's two sides keeps what lies beyond its blend's rail; the blends run on past the
/// corner to their mitre and take off what neither side keeps. So the sample is inside where
/// it also lies on the edge's side of one of `rails` (the rails on the sample's face of the
/// blends of the other open edges at the corner, run on past it): further than `tol` from it
/// in the direction of that band's section at `end` (from the rail's point across from `end`
/// to `end`), however far. A rail whose section there is no wider than `2 apart` (a rail on
/// the corner itself) takes no band; where no rail does, the end is judged as a free one:
/// inside. A drop that fails other than by a stop or a spent budget leaves that rail unread
/// (the pin calls it a defect; no rail has a weight that is not positive).
pub(crate) fn in_corner_wedge(
    rails: &[&FaceRail],
    end: Point3,
    sample: Point3,
    tol: f64,
    apart: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TouchError> {
    let mut on_face = false;
    for rail in rails {
        let from = rail.over().min();
        let (Some(across), Some(on_rail)) = (
            foot_on_whole(rail.curve(), end, from, budget, stop)?,
            foot_on_whole(rail.curve(), sample, from, budget, stop)?,
        ) else {
            continue;
        };
        let section = end - across.point;
        let width = section.length();
        // a rail on the corner itself takes no band there
        if width <= 2.0 * apart {
            continue;
        }
        on_face = true;
        if (sample - on_rail.point).dot(section) / width > tol {
            return Ok(true);
        }
    }
    Ok(!on_face)
}

/// Whether rails `a` and `b`, which touch at `point`, are proved to touch nowhere else: they
/// come within `reach` of each other only on one stretch about it, and have a point in common
/// only within `reach` of it, where it is the same vertex. Two rails of length `l` that part
/// as circles no flatter than `8 l` leave each other's reach within `4 sqrt(reach l)` of the
/// touch; the proof gives up on flatter ones, and on a rail with no bound.
fn only_touch(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    point: Point3,
    reach: f64,
    stop: &Stop,
) -> Result<bool, TouchError> {
    let (Some(x), Some(y)) = (a.on.bound(), b.on.bound()) else {
        return Ok(false);
    };
    let alone = |reach: f64, within: f64| {
        a.curve
            .meets_only_at(a.over, b.curve, b.over, reach, point, within, stop)
            .map_err(|_| TouchError::Stopped)
    };
    let long = a.spacing.max(b.spacing) * (SAMPLES - 1) as f64;
    Ok(alone(reach + x + y, 4.0 * (reach * long).sqrt())? && alone(x + y, reach)?)
}

/// Whether `a` and `b` are both round and lie on one circle, to `reach`: they run together or
/// on from each other, and either way meet at no one point. Closed form, as [`lines_miss`]:
/// the kernel's one test ([`same_circle`], a certified bound on the distance from any point of
/// either circle to the other).
fn one_circle(a: &Curve, b: &Curve, reach: f64) -> bool {
    matches!((a, b), (Curve::Circle(a), Curve::Circle(b)) if same_circle(a, b, reach))
}

/// Where `a` and `b`, neither pair of lines nor of arcs [`lines_miss`] and [`one_circle`]
/// decide, run together over a stretch, proved within `reach` over the whole of it
/// ([`Curve::proved_overlap`]; the pin's `proved_together` over the pieces, B-splines and
/// conics, row `PF959`): one ends inside the other or they run on from each other, and meet
/// at no one point. A pair whose ends lie off each other costs the four drops only. A run
/// not proved, or one the curves cannot try, is left to the search below.
fn run_together(
    a: &FaceRail,
    b: &FaceRail,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TouchError> {
    match a
        .curve()
        .proved_overlap(&a.over(), b.curve(), &b.over(), reach, budget, stop)
    {
        Ok(Overlap::Proved(run)) => Ok((run.intervals[0].length() > 0.0).then_some(run)),
        Err(CurveError::Exhausted(e)) => Err(TouchError::Exhausted(e)),
        Err(CurveError::Stopped) => Err(TouchError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// The ends of the run of `a` and `b` ([`run_together`]) where one rail ends inside the other,
/// by more than `reach` from either of its ends: each splits the other there, as
/// [`runs_along`] for one line or circle, the split's parameter the run's own.
fn run_ends(
    (on, a): ([usize; 3], &FaceRail),
    (of, b): ([usize; 3], &FaceRail),
    run: &Run,
    reach: f64,
    out: &mut Vec<Meeting>,
) {
    let [mine, theirs] = run.intervals;
    let (s0, s1) = if run.same_sense {
        (theirs.min(), theirs.max())
    } else {
        (theirs.max(), theirs.min())
    };
    let rail = |[chain, face, rail]: [usize; 3], t, end| RailAt {
        chain,
        face,
        rail,
        t,
        end,
    };
    // the end of `r` within `reach` of `p`, if any, and its parameter
    let end_at = |r: &FaceRail, p: Point3| {
        [r.over().min(), r.over().max()]
            .into_iter()
            .enumerate()
            .find(|&(_, t)| (r.curve().point(t) - p).length() <= reach)
    };
    for (t, s) in [(mine.min(), s0), (mine.max(), s1)] {
        let (p, q) = (a.curve().point(t), b.curve().point(s));
        let gap = (p - q).length();
        match (end_at(a, p), end_at(b, q)) {
            (None, Some((k, end))) => out.push(Meeting {
                a: rail(on, t, None),
                b: rail(of, end, Some(k)),
                point: q,
                gap,
                proved: true,
                along: true,
            }),
            (Some((k, end)), None) => out.push(Meeting {
                a: rail(of, s, None),
                b: rail(on, end, Some(k)),
                point: p,
                gap,
                proved: true,
                along: true,
            }),
            _ => {}
        }
    }
}

/// The ends of `b` inside `a`, two rails of one line or one circle: each splits `a`. An end
/// within `reach` of one of `a`'s is at that end and splits nothing. From an end inside by more,
/// `b` runs on along `a` whichever way it goes, so the two lie on each other there. Rails of
/// parallel lines or clear segments have no end within the reach, and two whole circles are a
/// ring's ([`crate::insert`]).
fn runs_along(
    (on, a): ([usize; 3], &FaceRail),
    (of, b): ([usize; 3], &FaceRail),
    reach: f64,
    out: &mut Vec<Meeting>,
) {
    let ends = |r: &FaceRail| [r.over().min(), r.over().max()].map(|t| r.curve().point(t));
    let (tips, caps) = (ends(a), ends(b));
    if [tips, caps]
        .iter()
        .all(|[p, q]| (*p - *q).length() <= reach)
    {
        return;
    }
    for (k, p) in caps.into_iter().enumerate() {
        if tips.iter().any(|q| (*q - p).length() <= reach) {
            continue;
        }
        let foot = match a.curve().invert(p, Some(&a.over())) {
            Ok(Inversion::Inside(foot)) if foot.distance <= reach => foot,
            _ => continue,
        };
        let rail = |[chain, face, rail]: [usize; 3], t, end| RailAt {
            chain,
            face,
            rail,
            t,
            end,
        };
        let t = if k == 0 {
            b.over().min()
        } else {
            b.over().max()
        };
        out.push(Meeting {
            a: rail(on, foot.at, None),
            b: rail(of, t, Some(k)),
            point: p,
            gap: foot.distance,
            proved: true,
            along: true,
        });
    }
}

/// Whether `a` and `b` are both straight and one lies wholly further than `reach` from the
/// other's line, or wholly within it: they are apart, or run together or on from each other,
/// and either way meet at no one point. Closed form, no sample (the pin's test that the
/// rails' control hulls are disjoint, for lines, however they are turned).
fn lines_miss(a: (&Curve, Extent1d), b: (&Curve, Extent1d), reach: f64) -> bool {
    let (Curve::Line(_), Curve::Line(_)) = (a.0, b.0) else {
        return false;
    };
    let ends = |(c, over): (&Curve, Extent1d)| [c.point(over.min()), c.point(over.max())];
    let (a, b) = (ends(a), ends(b));
    misses_line(a, b, reach) || misses_line(b, a, reach)
}

/// Whether the segment `s` lies wholly further than `reach` from the line through `l`'s
/// points, or wholly within `reach` of it.
fn misses_line(l: [Point3; 2], s: [Point3; 2], reach: f64) -> bool {
    let d = l[1] - l[0];
    let dd = d.dot(d);
    if dd <= reach * reach {
        return false;
    }
    // the segment seen along the line: the line is the origin
    let [p, q] = s.map(|p| {
        let w = p - l[0];
        w - d * (w.dot(d) / dd)
    });
    if p.length() <= reach && q.length() <= reach {
        return true;
    }
    let e = q - p;
    let ee = e.dot(e);
    let t = if ee > 0.0 {
        (-p.dot(e) / ee).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p + e * t).length() > reach
}

/// Where rails `a` and `b` touch, if they do, or the point they cross at. `on` is their
/// support, asked only for a pair that may cross.
fn judge<'s>(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    on: impl FnOnce() -> Option<&'s Surface>,
    reach: f64,
) -> Result<Option<Meeting>, Point3> {
    let near = Near::of(a, b);
    let (met, judged) = meet(a, b, &near, reach);
    if judged
        && let Some(on) = on()
        && let Some(p) =
            crosses(a, b, &near, on, reach).or_else(|| crosses(b, a, &Near::of(b, a), on, reach))
    {
        return Err(p);
    }
    Ok(met)
}

/// Each sample of one rail's nearest sample of another.
struct Near {
    /// Its distance and index, by the first rail's samples.
    to: Vec<(f64, usize)>,
    /// The first rail's nearest sample.
    at: usize,
}

impl Near {
    fn of(a: &Sampled<'_>, b: &Sampled<'_>) -> Self {
        let mut at = (f64::INFINITY, 0);
        let mut to = Vec::with_capacity(a.points.len());
        for (k, p) in a.points.iter().enumerate() {
            let mut best = (f64::INFINITY, 0);
            for (l, q) in b.points.iter().enumerate() {
                let d = (*q - *p).length();
                if d < best.0 {
                    best = (d, l);
                }
            }
            if best.0 < at.0 {
                at = (best.0, k);
            }
            to.push(best);
        }
        Self { to, at: at.1 }
    }
}

/// Whether two rails that share the end at `a`'s sample `k` may meet again inside: `a`'s
/// samples come nearer `b` again past that end, or the two leave it nearly along each other,
/// where they may cross before the next sample.
fn returns(a: &Sampled<'_>, b: &Sampled<'_>, near: &Near, k: usize, reach: f64) -> bool {
    /// The cosine within which two rails leave an end nearly along each other.
    const ALONG: f64 = 0.9;
    let mut d: Vec<f64> = near.to.iter().map(|x| x.0).collect();
    if k != 0 {
        d.reverse();
    }
    let window = a.spacing + b.spacing + reach;
    if d.windows(2)
        .any(|w| matches!(w, [p, q] if q < p && *q <= window))
    {
        return true;
    }
    let leaves = |s: &Sampled<'_>, k: usize| {
        let on = if k == 0 { 1 } else { SAMPLES - 2 };
        match (s.points.get(k), s.points.get(on)) {
            (Some(p), Some(q)) => *q - *p,
            _ => Vec3::ZERO,
        }
    };
    let l = near.to.get(k).map_or(0, |x| x.1);
    let (u, v) = (leaves(a, k), leaves(b, l));
    u.dot(v) > ALONG * u.length() * v.length()
}

/// `b`'s foot under `p`, from `b`'s parameter `from`, as the signed offset of `p` across `b`
/// in the support `on`. `None` where the foot is past `b`'s end, or nothing points across.
fn offset(b: &Sampled<'_>, on: &Surface, closed: bool, from: f64, p: Point3) -> Option<f64> {
    /// Newton steps for a foot: it starts within a sample of it.
    const NEWTON: usize = 12;
    let (lo, hi) = (b.over.min(), b.over.max());
    let mut u = from;
    let mut last = f64::INFINITY;
    for _ in 0..NEWTON {
        let jet = b.curve.jet::<2>(u, Approach::Above);
        let w = jet.point - p;
        let speed = jet.d[0].dot(jet.d[0]);
        let bend = speed + w.dot(jet.d[1]);
        let step = -w.dot(jet.d[0]) / if bend > 0.25 * speed { bend } else { speed };
        let mut next = u + step;
        if closed {
            if next < lo {
                next += hi - lo;
            } else if next > hi {
                next -= hi - lo;
            }
        }
        let next = next.clamp(lo, hi);
        // held at an end the foot lies past
        if next == u && step.abs() > 1e-9 * (hi - lo) {
            return None;
        }
        u = next;
        // done at rounding, where the steps stop closing
        if step.abs() <= 1e-14 * (hi - lo) || step.abs() >= last {
            break;
        }
        last = step.abs();
    }
    let jet = b.curve.jet::<1>(u, Approach::Above);
    let (uv, _) = crate::unroll::home(on, b.on.on_support().point(u));
    let n = on.normal(uv, [Approach::Above; 2])?;
    let across = jet.d[0].cross(Vec3::from(n));
    let long = across.length();
    (long > 0.0).then(|| (p - jet.point).dot(across) / long)
}

/// Where rails `a` and `b` cross on their support `on`: `a` lies further than `reach` from
/// `b` on both its sides, and passes over it between. Every stretch of `a` near `b` is
/// judged, at its samples and at its least offset between them.
fn crosses(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    near: &Near,
    on: &Surface,
    reach: f64,
) -> Option<Point3> {
    /// Golden-section steps for a least offset: the bracket closes to 1e-5 of a sample, and
    /// the offset, level there, to 1e-10 of its change over one.
    const LEAST: usize = 24;
    let window = a.spacing + b.spacing + reach;
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    let at = |t: f64, l: usize| offset(b, on, closed, param(b.over, l), a.curve.point(t));
    // each sample of `a` near `b`: its parameter, `b`'s nearest sample and the offset
    let sample = |k: usize| {
        let &(_, l) = near.to.get(k).filter(|x| x.0 <= window)?;
        let t = param(a.over, k);
        Some(at(t, l).map(|s| (t, l, s)))
    };
    // between a sample with a foot on `b` and one past its end, the last point with one:
    // where both rails end just past each other, only it shows the near side
    let last = |from: (f64, usize, f64), past: f64| {
        let (mut on, mut off) = (from, past);
        for _ in 0..HALVE {
            let t = 0.5 * (on.0 + off);
            match at(t, from.1) {
                Some(s) => on = (t, from.1, s),
                None => off = t,
            }
        }
        on
    };
    let mut samples: Vec<Option<(f64, usize, f64)>> = Vec::with_capacity(near.to.len());
    let mut before = None;
    for k in 0..near.to.len() {
        let here = sample(k);
        match (before, here) {
            (Some(Some(x)), Some(None)) => {
                samples.push(Some(last(x, param(a.over, k))));
            }
            (Some(None), Some(Some(x))) => {
                samples.push(Some(last(x, param(a.over, k - 1))));
            }
            _ => {}
        }
        samples.push(here.flatten());
        before = here;
    }
    // `a` passes over `b` between `t0` and `t1`, on either side of it
    let passes = |t0: (f64, f64), t1: (f64, f64), l: usize| {
        let (mut lo, mut hi) = (t0, t1);
        for _ in 0..HALVE {
            let mid = 0.5 * (lo.0 + hi.0);
            let s = at(mid, l)?;
            if (s > 0.0) == (lo.1 > 0.0) {
                lo = (mid, s);
            } else {
                hi = (mid, s);
            }
        }
        // a foot that jumps from one stretch of `b` to another is no crossing
        (lo.1.abs().min(hi.1.abs()) <= reach).then(|| a.curve.point(lo.0))
    };
    for stretch in samples.split(Option::is_none) {
        let s: Vec<(f64, usize, f64)> = stretch.iter().flatten().copied().collect();
        // further than the reach on both sides, at two samples
        let mut far: Option<(f64, usize, f64)> = None;
        for &x in s.iter().filter(|x| x.2.abs() > reach) {
            if let Some(f) = far
                && (f.2 > 0.0) != (x.2 > 0.0)
                && let Some(p) = passes((f.0, f.2), (x.0, x.2), x.1)
            {
                return Some(p);
            }
            far = Some(x);
        }
        let Some(side) = far.map(|f| f.2.signum()) else {
            continue;
        };
        // or at a sample and between two
        for (i, x) in s.iter().enumerate() {
            let before = i.checked_sub(1).and_then(|j| s.get(j));
            let after = s.get(i + 1);
            let here = side * x.2;
            let drop = |y: &&(f64, usize, f64)| side * y.2 < here;
            if before.as_ref().is_some_and(drop) || after.as_ref().is_some_and(drop) {
                continue;
            }
            // the least a parabola through the three has, less its own drop again
            if let (Some(p), Some(q)) = (before, after) {
                let (p, q) = (side * p.2, side * q.2);
                let bend = p - 2.0 * here + q;
                if here - 0.5 * bend > reach {
                    continue;
                }
            }
            let (lo, hi) = (before.map_or(x.0, |p| p.0), after.map_or(x.0, |q| q.0));
            let (t, least) = golden(lo, hi, LEAST, |t| {
                at(t, x.1).map_or(f64::INFINITY, |s| side * s)
            });
            if least < -reach
                && let Some(f) = [before, after]
                    .into_iter()
                    .flatten()
                    .find(|y| side * y.2 > reach)
                && let Some(p) = passes((f.0, f.2), (t, side * least), x.1)
            {
                return Some(p);
            }
        }
    }
    None
}

/// Where rails `a` and `b` meet, if they do at a point inside one of them, and whether they
/// come within the reach at all, to be judged for a crossing ([`crosses`]).
fn meet(a: &Sampled<'_>, b: &Sampled<'_>, near: &Near, reach: f64) -> (Option<Meeting>, bool) {
    let k = near.at;
    let Some(&(d0, l)) = near.to.get(k) else {
        return (None, false);
    };
    if d0 > a.spacing + b.spacing + reach {
        return (None, false);
    }
    // an end of both: a meeting there splits neither. Where they come near again past it
    // ([`returns`]), each other local nearest sample is refined too (row `PF785`; the pin's
    // `split_touching_rails` takes every `curve_contacts` point), so a touch inside two rails
    // that share an end splits them there
    let at_end = |k: usize| k == 0 || k == SAMPLES - 1;
    if d0 <= reach && at_end(k) && at_end(l) {
        if !returns(a, b, near, k, reach) {
            return (None, false);
        }
        // perf: one refinement per other nearest sample of a pair that shares an end and
        // comes near again past it (row PF785); such pairs are judged by `crosses` anyway
        let window = a.spacing + b.spacing + reach;
        let mut lows: Vec<(f64, usize, usize)> = near
            .to
            .iter()
            .enumerate()
            .filter(|&(i, &(d, _))| {
                let at = |j: Option<usize>| {
                    j.and_then(|j| near.to.get(j))
                        .map_or(f64::INFINITY, |x| x.0)
                };
                i != k && d <= window && d <= at(i.checked_sub(1)) && d <= at(i.checked_add(1))
            })
            .map(|(i, &(d, l))| (d, i, l))
            .collect();
        lows.sort_by(|x, y| x.0.total_cmp(&y.0));
        let found = lows
            .into_iter()
            .find_map(|(_, i, l)| refine(a, b, i, l, reach).0);
        return (found, true);
    }
    refine(a, b, k, l, reach)
}

/// The meeting of `a` and `b` refined from `a`'s sample `k` and `b`'s nearest sample `l`
/// ([`meet`]), and whether the pair is to be judged across.
fn refine(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    k: usize,
    l: usize,
    reach: f64,
) -> (Option<Meeting>, bool) {
    let bracket = |s: &Sampled<'_>, k: usize| {
        let lo = param(s.over, k.saturating_sub(1));
        let hi = param(s.over, (k + 1).min(SAMPLES - 1));
        (lo, hi)
    };
    // a closed rail's nearest sample at or next to its seam: the other side of the seam is
    // near too (next to it, for the run about the touch, [`run_middle`])
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    let across = match l {
        0 | 1 if closed => Some(bracket(b, SAMPLES - 1)),
        _ if closed && l >= SAMPLES - 2 => Some(bracket(b, 0)),
        _ => None,
    };
    // the nearest point on `b` to `p`, searched over `near` (and across a closed rail's seam)
    let nearest = |near: (f64, f64), p: Point3| {
        let dist = |u: f64| (b.curve.point(u) - p).length();
        let one = golden(near.0, near.1, STEPS, dist);
        match across {
            Some((lo, hi)) => {
                let two = golden(lo, hi, STEPS, dist);
                if two.1 < one.1 { two } else { one }
            }
            None => one,
        }
    };
    let (mut near, mut ta, mut d) = {
        let near = bracket(b, l);
        let (alo, ahi) = bracket(a, k);
        let (ta, d) = golden(alo, ahi, STEPS, |t| nearest(near, a.curve.point(t)).1);
        (near, ta, d)
    };
    // row PF2742: where the nearest samples' neighbours hold no meeting, each rail's samples
    // about its nearest one within half the other's sample step of the other's nearest
    // sample are read: a rail shorter than that step is read whole, as its nearest sample may
    // be its far end from the meeting (20176's corner link, 0.013 long beside a rail sampled
    // every 0.2). Where the two are sampled alike that is the neighbours again, and no second
    // read is made; a meeting the first read finds is kept as before.
    // perf: one more golden search per pair of nearest samples with no meeting next to them
    // whose windows widen (rails sampled unlike), row PF2742
    if d > reach {
        let window = |s: &Sampled<'_>, at: usize, to: Option<&Point3>, half: f64| {
            let to = to?;
            let within = |m: usize| s.points.get(m).is_some_and(|q| (*q - *to).length() <= half);
            let (mut lo, mut hi) = (at.saturating_sub(1), (at + 1).min(SAMPLES - 1));
            let wide = (lo > 0 && within(lo - 1)) || (hi + 1 < SAMPLES && within(hi + 1));
            while lo > 0 && within(lo - 1) {
                lo -= 1;
            }
            while hi + 1 < SAMPLES && within(hi + 1) {
                hi += 1;
            }
            wide.then(|| (param(s.over, lo), param(s.over, hi)))
        };
        let wa = window(a, k, b.points.get(l), 0.5 * b.spacing + reach);
        let wb = window(b, l, a.points.get(k), 0.5 * a.spacing + reach);
        if wa.is_none() && wb.is_none() {
            return (None, false);
        }
        near = wb.unwrap_or(near);
        let (alo, ahi) = wa.unwrap_or_else(|| bracket(a, k));
        (ta, d) = golden(alo, ahi, STEPS, |t| nearest(near, a.curve.point(t)).1);
        if d > reach {
            return (None, false);
        }
    }
    let on_b = |p: Point3| nearest(near, p);
    let gap = |t: f64| on_b(a.curve.point(t)).1;
    // a stretch where the rails run together is not a point: they lie within the reach a
    // quarter sample on from the middle of the run about the nearest point
    let step = a.over.length() / ((SAMPLES - 1) as f64) / 4.0;
    let Some(ta) = run_middle(a, ta, step, reach, gap) else {
        return (None, true);
    };
    let pa = a.curve.point(ta);
    let (tb, _) = on_b(pa);
    let pb = b.curve.point(tb);
    let end = |s: &Sampled<'_>, p: Point3| {
        [s.over.min(), s.over.max()]
            .iter()
            .position(|&t| (s.curve.point(t) - p).length() <= reach)
    };
    let (ea, eb) = (end(a, pa), end(b, pb));
    if ea.is_some() && eb.is_some() {
        return (None, true);
    }
    let at = |s: &Sampled<'_>, t: f64, end: Option<usize>| RailAt {
        chain: s.chain,
        face: s.face,
        rail: s.rail,
        t,
        end,
    };
    let met = Meeting {
        a: at(a, ta, ea),
        b: at(b, tb, eb),
        point: pa + (pb - pa) * 0.5,
        gap: 0.5 * (pb - pa).length(),
        proved: false,
        along: false,
    };
    (Some(met), true)
}

/// Row `PF4355`: the two crossings of rails `a` and `b` that meet at `met` across a lens, each
/// a meeting inside both rails from which the two run together (the pin's `curve_contacts`
/// stretch, which its stitch and `fillet_brep_pieces_along` make one edge). Rails whose
/// bands overlap by less than the join ([`meetings`]) but by more than `reach` lie further
/// apart than one vertex between their crossings; one meeting between them (row `PF575`)
/// left each round's face running through the other's there. Split at both crossings, the
/// two pieces between are one edge ([`crate::insert`]'s parting, row `PF972`). `None` where
/// the rails lie within `reach` at the meeting (one meeting is one vertex there), where a
/// crossing is not found within two quarter samples of it on each side, or lies within
/// `reach` of an end of either rail.
// perf: up to 2 x (16 + HALVE) offsets and two inversions per meeting whose rails lie
// further apart than the reach (row PF4355)
fn lens(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    met: &Meeting,
    on: &Surface,
    reach: f64,
) -> Option<[Meeting; 2]> {
    /// Eighth steps out from the meeting, two quarter samples each way.
    const OUT: usize = 16;
    if met.a.end.is_some() || met.b.end.is_some() || 2.0 * met.gap <= reach {
        return None;
    }
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    let off = |t: f64| offset(b, on, closed, met.b.t, a.curve.point(t));
    let mid = off(met.a.t)?;
    let side = mid > 0.0;
    let step = a.over.length() / ((SAMPLES - 1) as f64) / 4.0;
    let crossing = |sign: f64| -> Option<f64> {
        let mut inner = met.a.t;
        for i in 1..=OUT {
            let t = met.a.t + sign * step * (i as f64) / 8.0;
            if !(a.over.min()..=a.over.max()).contains(&t) {
                return None;
            }
            if (off(t)? > 0.0) != side {
                let (mut lo, mut hi) = (inner, t);
                for _ in 0..HALVE {
                    let m = 0.5 * (lo + hi);
                    if (off(m)? > 0.0) == side {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                return Some(0.5 * (lo + hi));
            }
            inner = t;
        }
        None
    };
    let (t0, t1) = (crossing(-1.0)?, crossing(1.0)?);
    let inside = |s: &Sampled<'_>, p: Point3| {
        [s.over.min(), s.over.max()]
            .iter()
            .all(|&t| (s.curve.point(t) - p).length() > reach)
    };
    let at = |t: f64| -> Option<Meeting> {
        let p = a.curve.point(t);
        let Ok(Inversion::Inside(foot)) = b.curve.invert(p, Some(&b.over)) else {
            return None;
        };
        let q = b.curve.point(foot.at);
        if foot.distance > reach || !inside(a, p) || !inside(b, q) {
            return None;
        }
        let rail = |s: &Sampled<'_>, t: f64| RailAt {
            chain: s.chain,
            face: s.face,
            rail: s.rail,
            t,
            end: None,
        };
        Some(Meeting {
            a: rail(a, t),
            b: rail(b, foot.at),
            point: p + (q - p) * 0.5,
            gap: 0.5 * foot.distance,
            proved: false,
            along: true,
        })
    };
    Some([at(t0)?, at(t1)?])
}

/// One side of the run about a nearest point ([`run_middle`]).
enum Side {
    /// The run's end, by the rail's parameter (a closed rail's carried over its seam).
    End(f64),
    /// The run reaches the end of an open rail.
    Open,
    /// Still within the reach two quarter samples on: the rails run together.
    Along,
}

/// The middle of the run about `ta` over which rail `a` lies within `reach` of the other rail
/// (`gap`): the pin's meeting where the two come within the reach on one short run (its
/// `curve_contacts` places one solution inside the run; row `PF575`). Rails that touch, or
/// miss by less than the reach, are nearest at its middle where the run is even about the
/// touch; rails whose bands overlap by less than the reach cross twice inside it, and its
/// middle is the touch between, not either crossing. A closed rail's run is followed over its
/// seam, and a middle within the reach of the seam is the seam's end on `ta`'s side, so a
/// touch at the seam stays at it. Where the run reaches an end of an open rail (a meeting at
/// that end), `ta` is kept and the other side alone is judged.
///
/// `None` where the rails run together: the run is longer than half a sample (`step` a
/// quarter of one), each end found by bisection within two quarter samples of `ta`.
// perf: up to 2 x HALVE + 2 more distances to the other rail per meeting found (PF575)
fn run_middle(
    a: &Sampled<'_>,
    ta: f64,
    step: f64,
    reach: f64,
    gap: impl Fn(f64) -> f64,
) -> Option<f64> {
    let (lo, hi) = (a.over.min(), a.over.max());
    let closed = (a.curve.point(lo) - a.curve.point(hi)).length() <= reach;
    // the parameter on the rail, a closed one's carried over its seam
    let on = |t: f64| {
        if !closed {
            Some(t).filter(|t| (lo..=hi).contains(t))
        } else if t < lo {
            Some(t + (hi - lo))
        } else if t > hi {
            Some(t - (hi - lo))
        } else {
            Some(t)
        }
    };
    let within = |t: f64| on(t).is_some_and(|u| gap(u) <= reach);
    let side = |sign: f64| {
        let far = ta + sign * 2.0 * step;
        let outer = match on(far) {
            Some(_) if within(far) => return Side::Along,
            Some(_) => far,
            None => {
                let end = if sign < 0.0 { lo } else { hi };
                if gap(end) <= reach {
                    return Side::Open;
                }
                end
            }
        };
        let (mut inner, mut outer) = (ta, outer);
        for _ in 0..HALVE {
            let mid = 0.5 * (inner + outer);
            if within(mid) {
                inner = mid;
            } else {
                outer = mid;
            }
        }
        Side::End(0.5 * (inner + outer))
    };
    match (side(-1.0), side(1.0)) {
        (Side::Along, _) | (_, Side::Along) => None,
        (Side::End(first), Side::End(last)) => {
            if last - first >= 2.0 * step {
                return None;
            }
            let mid = on(0.5 * (first + last))?;
            let seam = a.curve.point(lo);
            if closed && (a.curve.point(mid) - seam).length() <= reach {
                return Some(if ta - lo <= hi - ta { lo } else { hi });
            }
            Some(mid)
        }
        (Side::End(end), Side::Open) | (Side::Open, Side::End(end)) => {
            ((end - ta).abs() < step).then_some(ta)
        }
        (Side::Open, Side::Open) => Some(ta),
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Extent1d, FaceId, FaceRail, Meeting, Point3, RunEdge, Sampled, Stop, Surface, Vec3,
        band_width_bound, in_corner_wedge, judge, misses_line, one_circle, only_touch,
        rail_in_band, reach_band_clear, runs_along, straight_band_clear,
    };
    use scx_curve::{Circle, Curve, Curve2, Ellipse, Line, Line2};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::Plane;

    const REACH: f64 = 4e-5;

    fn p(x: f64, y: f64) -> Point3 {
        Point3::new(x, y, 0.0)
    }

    /// `curve` over `[lo, hi]`, a rail on the plane `z = 0`.
    fn rail(curve: Curve, lo: f64, hi: f64) -> FaceRail {
        // a plane's normal is the same at every parameter, so any pcurve answers it
        let flat = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        FaceRail {
            face: FaceId::from_raw(0),
            curve,
            over: Extent1d::new(lo, hi).unwrap(),
            on_blend: flat.clone(),
            on_support: flat,
            closed_form: true,
            bound: None,
            pole: false,
        }
    }

    fn line(a: Point3, b: Point3) -> FaceRail {
        let along = Line::new(a, b - a).unwrap();
        rail(Curve::Line(along), 0.0, 1.0)
    }

    /// The circle of radius 10 about `(x, 0)`, from angle `lo` to `hi`.
    fn arc(x: f64, lo: f64, hi: f64) -> FaceRail {
        let frame = Frame::new(
            p(x, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        rail(
            Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap()),
            lo,
            hi,
        )
    }

    /// The judgement of the two, the same in either order.
    fn both(a: &FaceRail, b: &FaceRail) -> Result<Option<Meeting>, Point3> {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (s, t) = (Sampled::of([0; 3], a), Sampled::of([1, 0, 0], b));
        let one = judge(&s, &t, || Some(&plane), REACH);
        let two = judge(&t, &s, || Some(&plane), REACH);
        assert_eq!(one.is_err(), two.is_err(), "{one:?} {two:?}");
        one
    }

    /// Two circles meet at `(0, 8)` and `(0, -8)`; their arcs leave the first together.
    #[test]
    fn rails_that_share_an_end_cross_where_they_meet_again_inside() {
        let up = scx_num::fmath::asin(0.8);
        let left = |past: f64| arc(-6.0, -up - past, up);
        let right = |past: f64| {
            let pi = core::f64::consts::PI;
            arc(6.0, pi - up, pi + up + past)
        };
        // on past the second by 0.5, by five reaches, and by less than the reach
        for past in [0.05, 5.0 * REACH / 10.0] {
            let at = both(&left(past), &right(past)).unwrap_err();
            assert!((at - p(0.0, -8.0)).length() < REACH, "{past}: {at:?}");
        }
        for past in [0.5 * REACH / 10.0, 0.0, -0.001, -0.05] {
            assert!(both(&left(past), &right(past)).is_ok(), "{past}");
        }
    }

    /// A rail at a slant that ends past another: the other's points beyond the place have no
    /// foot on it, so only its own end shows the crossing.
    #[test]
    fn a_rail_that_ends_past_another_crosses_it() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let to = |y: f64| line(p(0.1, 5.0), p(5.1 - y, y));
        for k in [1000.0, 20.0, 5.0, 1.5] {
            let at = both(&a, &to(-k * REACH)).unwrap_err();
            assert!((at - p(5.1, 0.0)).length() < 2.0 * REACH, "{k}: {at:?}");
        }
        // ending on it, or short of it by less than the reach, is a touch
        for k in [0.5, 0.0, -0.5] {
            assert!(both(&a, &to(k * REACH)).unwrap().is_some(), "{k}");
        }
        assert!(both(&a, &to(20.0 * REACH)).unwrap().is_none());
    }

    /// Row `PF2742`: a rail far shorter than the other's sample step, crossing it between two
    /// of its samples near its own far end. Its nearest sample to the long rail's is its near
    /// end, so the crossing is searched over all of it within half a step, not next to that
    /// end alone (20176's corner link beside a rail run on across its support's seam).
    #[test]
    fn a_short_rail_crossing_between_the_samples_of_a_long_one_is_found() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let x0 = 10.0 * 10.0 / 31.0;
        let b = line(p(x0 + 0.10, 0.002), p(x0 + 0.12, -0.001));
        let at = both(&a, &b).unwrap_err();
        let cross = p(x0 + 0.10 + 0.02 * 2.0 / 3.0, 0.0);
        assert!((at - cross).length() < 2.0 * REACH, "{at:?}");
    }

    /// The pin's third gap (row `PF575`): an arc of radius 10 and a straight rail `d` inside
    /// its crest overlap by less than the reach and cross twice, `2 sqrt(20 d)` apart. They
    /// meet at the middle of the run within the reach, between the crossings, where rails that
    /// touch or miss by as little meet too. A whole circle's seam at that place stays the
    /// meeting, at its end.
    #[test]
    fn rails_that_overlap_by_less_than_the_reach_meet_between_their_crossings() {
        let pi = core::f64::consts::PI;
        for d in [1e-5, 3e-5, 0.0, -1e-5, -3e-5] {
            // each with a sample at the touch, where the search brackets it
            let straight = |x: f64| line(p(x, -3.0), p(x, 3.2));
            for (case, a, b) in [
                ("crest", arc(0.0, -0.3, 0.32), straight(10.0 - d)),
                ("seam", arc(0.0, -pi, pi), straight(-10.0 + d)),
            ] {
                let met = both(&a, &b).unwrap().unwrap();
                let x: f64 = if case == "crest" { 10.0 } else { -10.0 };
                let want = p(x - x.signum() * 0.5 * d, 0.0);
                assert!((met.point - want).length() < 1e-9, "{case} {d}: {met:?}");
                let ends = [met.a.end, met.b.end];
                let seam = ends.iter().filter(|e| e.is_some()).count();
                assert_eq!(seam, usize::from(case == "seam"), "{case} {d}: {met:?}");
            }
        }
    }

    #[test]
    fn a_segment_misses_a_line_it_is_clear_of_or_runs_along() {
        let line = [p(0.0, 0.0), p(3.0, 4.0)];
        // parallel, 1 apart: clear of it, and running along it once the reach covers the gap
        let beside = [p(-0.8, 0.6), p(2.2, 4.6)];
        assert!(misses_line(line, beside, 0.999));
        assert!(misses_line(line, beside, 1.001));
        // at a slant, one end within the reach and the other not
        assert!(!misses_line(line, [p(-0.8, 0.6), p(0.0, 4.0)], 1.001));
        // crossing, and ending on the line
        assert!(!misses_line(line, [p(0.0, 4.0), p(3.0, 0.0)], 1e-6));
        assert!(!misses_line(line, [p(3.0, 4.0), p(9.0, 0.0)], 1e-6));
        // a line with no length says nothing
        assert!(!misses_line([p(0.0, 0.0); 2], beside, 1e-6));
    }

    /// Where `b`'s ends split `a`: each end's number and its parameter on `a`.
    fn splits(a: &FaceRail, b: &FaceRail) -> Vec<(usize, f64)> {
        let mut out = Vec::new();
        runs_along(([0; 3], a), ([1, 0, 0], b), REACH, &mut out);
        assert!(out.iter().all(|m| m.proved && m.along && m.a.end.is_none()));
        out.iter().map(|m| (m.b.end.unwrap(), m.a.t)).collect()
    }

    #[test]
    fn an_end_inside_a_rail_it_runs_along_splits_it() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let ends = |x: f64, y: f64| splits(&a, &line(p(x, 0.0), p(y, 0.0)));
        assert_eq!(ends(4.0, 10.0), vec![(0, 0.4)]);
        assert_eq!(ends(4.0, 8.0), vec![(0, 0.4), (1, 0.8)]);
        // running on past `a`'s end, where `a`'s own end splits `b`
        assert_eq!(ends(4.0, 12.0), vec![(0, 0.4)]);
        assert_eq!(
            splits(&line(p(4.0, 0.0), p(12.0, 0.0)), &a),
            vec![(1, 0.75)]
        );
        // an end within the reach of `a`'s is that end, past it or short of it
        for k in [-0.9, 0.0, 0.9] {
            assert!(ends(k * REACH, 10.0).is_empty(), "{k}");
        }
        assert_eq!(ends(1.1 * REACH, 10.0).len(), 1);
        assert!(ends(-1.1 * REACH, 10.0).is_empty());
        // running on from `a`, clear of it, or beside it
        assert!(ends(10.0, 15.0).is_empty() && ends(11.0, 15.0).is_empty());
        let beside = |d: f64| splits(&a, &line(p(4.0, d), p(10.0, d)));
        assert_eq!(
            (beside(0.9 * REACH).len(), beside(1.1 * REACH).len()),
            (1, 0)
        );
    }

    #[test]
    fn an_end_inside_an_arc_it_runs_along_splits_it() {
        let a = arc(0.0, 0.5, 2.0);
        let ends = |x: f64, y: f64| splits(&a, &arc(0.0, x, y));
        let near = |got: Vec<(usize, f64)>, want: &[(usize, f64)]| {
            assert_eq!(got.len(), want.len(), "{got:?}");
            for (g, w) in got.iter().zip(want) {
                assert!(g.0 == w.0 && (g.1 - w.1).abs() < 1e-12, "{got:?}");
            }
        };
        near(ends(1.0, 2.0), &[(0, 1.0)]);
        near(ends(1.0, 1.5), &[(0, 1.0), (1, 1.5)]);
        // named a turn away
        let tau = core::f64::consts::TAU;
        near(ends(1.0 + tau, 2.0 + tau), &[(0, 1.0)]);
        // the reach as an angle
        let reach = REACH / 10.0;
        for k in [-0.9, 0.0, 0.9] {
            near(ends(0.5 + k * reach, 2.0), &[]);
        }
        near(ends(0.5 + 1.1 * reach, 2.0), &[(0, 0.5 + 1.1 * reach)]);
        near(ends(0.5 - 1.1 * reach, 2.0), &[]);
        // a whole circle takes both ends of an arc, and two whole circles are a ring's
        near(splits(&arc(0.0, 0.0, tau), &a), &[(0, 0.5), (1, 2.0)]);
        near(splits(&arc(0.0, 0.0, tau), &arc(0.0, 1.0, 1.0 + tau)), &[]);
    }

    /// Whether `a` and `b` are proved to touch at `at` only, the same in either order.
    fn alone(a: &FaceRail, b: &FaceRail, at: Point3) -> bool {
        let proved = |mut r: FaceRail| {
            r.bound = Some(0.0);
            r
        };
        let (a, b) = (proved(a.clone()), proved(b.clone()));
        let (s, t) = (Sampled::of([0; 3], &a), Sampled::of([1, 0, 0], &b));
        let one = only_touch(&s, &t, at, REACH, &Stop::new()).unwrap();
        let two = only_touch(&t, &s, at, REACH, &Stop::new()).unwrap();
        assert_eq!(one, two);
        one
    }

    /// The whole of both rails outside the touch is looked at, not only the stretch by it.
    #[test]
    fn a_second_touch_elsewhere_is_not_proved_away() {
        let frame = Frame::WORLD;
        let tau = core::f64::consts::TAU;
        // an ellipse round the circle of radius 10, touching it at (0, 10) and (0, -10)
        let round = |lo: f64, hi: f64| {
            let e = Ellipse::new(
                frame,
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Sense::Forward,
            );
            rail(Curve::Ellipse(e.unwrap()), lo, hi)
        };
        let (up, down) = (p(0.0, 10.0), p(0.0, -10.0));
        let inner = arc(0.0, -0.1, tau - 0.2);
        let outer = round(-0.1, tau - 0.2);
        // the search finds one of the two
        let met = both(&inner, &outer).unwrap().unwrap().point;
        assert!((met - up).length().min((met - down).length()) < REACH);
        for at in [up, down] {
            assert!(!alone(&inner, &outer, at), "{at:?}");
        }
        // with either stretch gone from one rail, the other touch is the only one
        let pi = core::f64::consts::PI;
        assert!(alone(&inner, &round(-0.1, pi + 0.1), up));
        assert!(alone(&inner, &round(pi - 0.1, tau - 0.2), down));
        assert!(!alone(&inner, &round(-0.1, pi + 0.1), down));
    }

    /// Row `PF785`: an arc of the circle of radius 10 and an arc of the ellipse round it share
    /// their end at `(0, -10)`, where they touch, and touch again at `(0, 10)`. The touch
    /// inside is found and splits both; rails that only draw apart past a shared end meet
    /// nowhere inside.
    #[test]
    fn a_touch_inside_rails_that_share_an_end_is_found() {
        let half = core::f64::consts::FRAC_PI_2;
        let round = |lo: f64, hi: f64| {
            let e = Ellipse::new(
                Frame::WORLD,
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Sense::Forward,
            );
            rail(Curve::Ellipse(e.unwrap()), lo, hi)
        };
        for past in [0.5, 1.0, 2.0] {
            let inner = arc(0.0, -half, half + past);
            let outer = round(-half, half + past);
            let met = both(&inner, &outer).unwrap().unwrap();
            assert!(
                (met.point - p(0.0, 10.0)).length() < REACH,
                "{past}: {met:?}"
            );
            assert!(
                met.a.end.is_none() && met.b.end.is_none(),
                "{past}: {met:?}"
            );
            // past the shared end the samples come near again only at the touch
            let short = round(-half, half - 0.5);
            assert!(
                both(&arc(0.0, -half, half - 0.5), &short)
                    .unwrap()
                    .is_none()
            );
        }
        // a line from the circle's point (10, 0) out along its radius, and the arc from there:
        // they share the end and draw apart
        let spoke = line(p(10.0, 0.0), p(20.0, 0.0));
        assert!(both(&arc(0.0, 0.0, 2.0), &spoke).unwrap().is_none());
    }

    /// Two rails that dip through each other: one vertex while both crossings are in its reach.
    #[test]
    fn crossings_just_outside_the_vertex_are_not_proved_away() {
        let circle = arc(0.0, 0.3, 2.8);
        // the line that crosses the circle at x = -half and half
        let at = |half: f64| {
            let y = 10.0 - half * half / 20.0;
            line(p(-9.0, y), p(9.0, y))
        };
        let top = p(0.0, 10.0);
        assert!(alone(&circle, &at(0.0), top));
        assert!(alone(&circle, &at(0.9 * REACH), top));
        for k in [1.1, 2.0, 10.0, 1000.0] {
            assert!(!alone(&circle, &at(k * REACH), top), "{k}");
        }
    }

    /// The bound is a distance between the whole circles: just inside the reach passes, just
    /// outside does not, however they are apart (each `other` lies `k` reaches from `base` at
    /// its farthest).
    #[test]
    fn two_circles_are_one_only_within_the_reach() {
        let on = |o: Point3, z: Vec3, r: f64| {
            let f = Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let (o, z) = (p(30.0, -40.0), Vec3::new(0.0, 0.0, 1.0));
        let base = on(o, z, 10.0);
        // the reach as a tilt: a turn by `theta` about a diameter moves the rim `2 r sin(theta / 2)`
        let tilt = |k: f64| 2.0 * scx_num::fmath::asin(k * REACH / 20.0);
        for (k, one) in [(0.0, true), (0.999, true), (1.001, false), (2.0, false)] {
            let d = k * REACH;
            let others = [
                on(o + Vec3::new(d, 0.0, 0.0), z, 10.0),
                on(o + z * d, z, 10.0),
                on(o, z, 10.0 + d),
                on(o + z * (0.6 * d), z, 10.0 - 0.8 * d),
                on(o, Vec3::new(0.0, scx_num::fmath::tan(tilt(k)), 1.0), 10.0),
                // its axis the other way
                on(o + z * d, z * -1.0, 10.0),
            ];
            for (i, c) in others.iter().enumerate() {
                assert_eq!(one_circle(&base, c, REACH), one, "{k} {i}");
                assert_eq!(one_circle(c, &base, REACH), one, "{k} {i}");
            }
        }
        let l = Curve::Line(Line::new(o, z).unwrap());
        assert!(!one_circle(&base, &l, REACH));
    }

    /// The edge from (0, 0) to (100, 0), its run alone, both ends free.
    fn edge_run(edge: &Curve) -> [RunEdge<'_>; 1] {
        [RunEdge {
            curve: edge,
            over: Extent1d::new(0.0, 1.0).unwrap(),
            ends: [p(0.0, 0.0), p(100.0, 0.0)],
            free: [true, true],
        }]
    }

    /// The pin's `band_reach_bound_includes_outward_rounding_and_tightens_straight_rail`,
    /// a band 2 wide beside a 100 long straight edge is bounded by 2, outward: no less, and
    /// not by the edge's length.
    #[test]
    fn the_band_width_bound_holds_the_width() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let wide = band_width_bound(&band, &edge_run(&edge)).unwrap();
        assert!(wide >= 2.0, "{wide}");
        // a straight edge is read whole: the bound is the width itself, to rounding
        assert!(wide < 2.0 + 1e-12, "{wide}");
    }

    /// Reuse a band's proof against far and near rails, in both orders.
    /// Two sloping rails can have overlapping boxes but disjoint pieces.
    #[test]
    fn reusing_a_bands_bounds_keeps_each_rail_test_separate() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 100.0, 0.0)).unwrap());
        let mut run = edge_run(&edge);
        run[0].ends[1] = p(100.0, 100.0);
        let band = line(p(0.0, 2.0), p(100.0, 102.0));
        let rails = [150.0, 1.0, 30.0, 2.0].map(|y| line(p(0.0, y), p(100.0, 100.0 + y)));
        let wide = band_width_bound(&band, &run).unwrap();
        let apart = 1e-5;
        let margin = 1e-4;
        let clear = |rail: &FaceRail| {
            let pieces = super::piece_boxes(rail.curve(), rail.over()).unwrap();
            let far = |curve, over, gap| {
                let other = super::piece_boxes(curve, over).unwrap();
                pieces
                    .iter()
                    .all(|x| other.iter().all(|y| x.min_distance(y) > gap))
            };
            far(
                band.curve(),
                band.over(),
                core::f64::consts::SQRT_2 * wide + margin,
            ) && run.iter().all(|e| far(e.curve, e.over, apart + margin))
        };
        let expected = rails.each_ref().map(clear);
        assert_eq!(expected, [true, false, true, false]);
        let a: [super::BandBounds; 4] = Default::default();
        let b = super::BandBounds::default();
        for i in (0..rails.len()).chain((0..rails.len()).rev()) {
            assert_eq!(
                super::band_clear((&a[i], &rails[i]), (&b, &band), &run, apart, margin),
                expected[i]
            );
        }
    }

    /// The closed form of the band test on a straight band (row `PF2286`), the band between
    /// the rail at y = 2 and its edge at y = 0: a rail wholly at or past the band's rail (y = 3,
    /// a rail leaning out from y = 2, an arc above it) is proved clear and the samples agree;
    /// one that dips into the band by more than `tol` anywhere (y = 1, a slanted rail ending
    /// at y = 1.5, an arc about `(50, 11.98)` dipping 0.02 between samples) is not, nor a band
    /// whose rail is not a line. A rail on the band's rail within `tol` is clear.
    #[test]
    fn a_straight_band_is_read_in_closed_form() {
        use core::f64::consts::PI;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let tol = 1e-6;
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let samples = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, tol, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let arc_about = |cy: f64| {
            let frame = Frame::new(
                p(50.0, cy),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let c =
                Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
            rail(c, 1.5 * PI - 1.1, 1.5 * PI + 2.1)
        };
        for clear in [
            line(p(20.0, 3.0), p(80.0, 3.0)),
            line(p(20.0, 2.0), p(80.0, 9.0)),
            line(p(20.0, 2.0 - 0.5 * tol), p(80.0, 2.0)),
            arc_about(12.5),
        ] {
            assert!(straight_band_clear(&clear, &band, &run, own, tol));
            assert!(samples(&clear).is_empty());
        }
        for dips in [
            line(p(20.0, 1.0), p(80.0, 1.0)),
            line(p(20.0, 3.0), p(80.0, 1.5)),
            arc_about(11.98),
        ] {
            assert!(!straight_band_clear(&dips, &band, &run, own, tol));
        }
        let curved = arc(50.0, 0.25 * PI, 0.75 * PI);
        assert!(!straight_band_clear(
            &line(p(20.0, 30.0), p(80.0, 30.0)),
            &curved,
            &run,
            own,
            tol
        ));
    }

    /// The band's strip of stations (the band between the rail at y = 2 over x in
    /// `[0, 100]` and its edge at y = 0): a rail that crosses the band's line past the end of
    /// its stations, on the run's side (square to the edge at x = 101 from y = -5 to 9, a
    /// slant from (100.5, -3) to (130, 1.5), an arc about (112, 2) reaching x = 102) is clear,
    /// and the samples agree; one that enters the strip near its end (square at x = 99.5 from
    /// y = 1, a slant from (101, 1) to (98, 1.5)) is not. Only the strip clears the first
    /// three: each reads past the band's rail toward the run, where the run's side alone
    /// proves nothing.
    #[test]
    fn a_rail_past_a_straight_bands_stations_is_clear() {
        use core::f64::consts::PI;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let tol = 1e-6;
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let samples = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, tol, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let frame = Frame::new(
            p(112.0, 2.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let round =
            Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
        for clear in [
            line(p(101.0, -5.0), p(101.0, 9.0)),
            line(p(100.5, -3.0), p(130.0, 1.5)),
            rail(round, 0.5 * PI, 1.5 * PI),
        ] {
            assert!(straight_band_clear(&clear, &band, &run, own, tol));
            assert!(samples(&clear).is_empty());
        }
        for dips in [
            line(p(99.5, 1.0), p(99.5, 9.0)),
            line(p(101.0, 1.0), p(98.0, 1.5)),
        ] {
            assert!(!straight_band_clear(&dips, &band, &run, own, tol));
        }
    }

    /// The reach of a round band (a tube's top, rim edge the circle of radius 10, the band's
    /// rail of radius 8): a rail that stands the band's width off the rim (the inner rim's
    /// rail at 7.5, a chord at y = 7.5 from x = -1 to 1, in the tube's hole) is clear and the
    /// samples agree; one that enters the band (a circle of radius 8.5, a chord at y = 8.2)
    /// is not. Only the reach clears them: the band's rail is no line.
    #[test]
    fn a_rail_off_a_round_bands_reach_is_clear() {
        use core::f64::consts::TAU;
        let circle = |r: f64| {
            let frame = Frame::new(
                p(0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let rim = circle(10.0);
        let run = [RunEdge {
            curve: &rim,
            over: Extent1d::new(0.0, TAU).unwrap(),
            ends: [p(10.0, 0.0), p(10.0, 0.0)],
            free: [false, false],
        }];
        let band = rail(circle(8.0), 0.0, TAU);
        let tol = 1e-6;
        let samples = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, None, tol, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        for clear in [rail(circle(7.5), 0.0, TAU), line(p(-1.0, 7.5), p(1.0, 7.5))] {
            assert!(!straight_band_clear(&clear, &band, &run, None, tol));
            assert!(reach_band_clear(&clear, &band, &run, None, tol));
            assert!(samples(&clear).is_empty());
        }
        for dips in [rail(circle(8.5), 0.0, TAU), line(p(-3.0, 8.2), p(3.0, 8.2))] {
            assert!(!reach_band_clear(&dips, &band, &run, None, tol));
        }
    }

    /// A band, its run, its own edge's ends, and the box `[x0, x1] x [y0, y1]` the rails
    /// are drawn in.
    type Probe<'a> = (FaceRail, &'a [RunEdge<'a>], Option<[Point3; 2]>, [f64; 4]);

    /// The two closed forms against the band test read densely (landing PR #15): rails of
    /// lines and arcs drawn at random about three bands (the band beside a straight edge at
    /// y = 2, a slanted one from y = 2 to y = 6, and a tube's top, rim of radius 10 and band
    /// rail of radius 8), in the band's plane and off it. Wherever either form proves a rail
    /// clear, the rail cut in 64 pieces, each read at the band test's own samples, has no
    /// point inside. The forms must also prove some rails and leave others, so the check is
    /// not empty either way.
    #[test]
    fn the_band_closed_forms_clear_no_rail_the_dense_samples_find_inside() {
        use core::f64::consts::{PI, TAU};
        let tol = 1e-6;
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut rnd = move |lo: f64, hi: f64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let unit = f64::from(u32::try_from(seed >> 40).unwrap()) / f64::from(1_u32 << 24);
            lo + (hi - lo) * unit
        };
        let circle = |o: Point3, axis: Vec3, x: Vec3, r: f64| {
            let frame = Frame::new(o, axis, x).unwrap();
            Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x_axis = Vec3::new(1.0, 0.0, 0.0);
        // each piece of `r` (a curve over `[lo, hi]`) read at the samples
        let inside_anywhere =
            |c: &Curve, lo: f64, hi: f64, band: &FaceRail, run: &[RunEdge<'_>], own| {
                (0..64).any(|k| {
                    let at = |i: u32| lo + (hi - lo) * f64::from(i) / 64.0;
                    let piece = rail(c.clone(), at(k), at(k + 1));
                    let mut budget = scx_num::budget::Budget::unlimited();
                    !rail_in_band(&piece, band, run, own, tol, &mut budget, &Stop::new())
                        .ok()
                        .unwrap()
                        .is_empty()
                })
            };
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let straight = edge_run(&edge);
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let rim = circle(p(0.0, 0.0), z, x_axis, 10.0);
        let tube = [RunEdge {
            curve: &rim,
            over: Extent1d::new(0.0, TAU).unwrap(),
            ends: [p(10.0, 0.0), p(10.0, 0.0)],
            free: [false, false],
        }];
        let bands: [Probe<'_>; 3] = [
            (
                line(p(0.0, 2.0), p(100.0, 2.0)),
                &straight,
                own,
                [-20.0, 120.0, -8.0, 12.0],
            ),
            (
                line(p(0.0, 2.0), p(100.0, 6.0)),
                &straight,
                own,
                [-20.0, 120.0, -8.0, 14.0],
            ),
            (
                rail(circle(p(0.0, 0.0), z, x_axis, 8.0), 0.0, TAU),
                &tube,
                None,
                [-14.0, 14.0, -14.0, 14.0],
            ),
        ];
        let mut tally = [[0_u32; 2]; 2];
        for (band, run, own, [x0, x1, y0, y1]) in &bands {
            for k in 0..120 {
                let off = if k % 3 == 0 { rnd(-2.0, 2.0) } else { 0.0 };
                let (c, lo, hi) = if k % 2 == 0 {
                    let a = Point3::new(rnd(*x0, *x1), rnd(*y0, *y1), off);
                    let b = Point3::new(rnd(*x0, *x1), rnd(*y0, *y1), off + rnd(-1.0, 1.0));
                    (Curve::Line(Line::new(a, b - a).unwrap()), 0.0, 1.0)
                } else {
                    let o = Point3::new(rnd(*x0, *x1), rnd(*y0, *y1), off);
                    let (axis, x) = if k % 5 == 0 {
                        (Vec3::new(0.0, 1.0, 0.0), x_axis)
                    } else {
                        (z, x_axis)
                    };
                    let from = rnd(0.0, TAU);
                    (
                        circle(o, axis, x, rnd(0.5, 20.0)),
                        from,
                        from + rnd(0.1, PI),
                    )
                };
                let r = rail(c.clone(), lo, hi);
                for (form, cleared) in [
                    straight_band_clear(&r, band, run, *own, tol),
                    reach_band_clear(&r, band, run, *own, tol),
                ]
                .into_iter()
                .enumerate()
                {
                    tally[form][usize::from(cleared)] += 1;
                    if cleared {
                        assert!(
                            !inside_anywhere(&c, lo, hi, band, run, *own),
                            "form {form} cleared a rail found inside: {c:?} over [{lo}, {hi}]"
                        );
                    }
                }
            }
        }
        for (form, [left, cleared]) in tally.into_iter().enumerate() {
            assert!(
                left >= 20 && cleared >= 20,
                "form {form}: {left} left, {cleared} cleared"
            );
        }
    }

    /// The band between the rail at y = 2 and its edge at y = 0: a rail at y = 1 beside the
    /// edge is inside at every sample; one at y = 3, outside the band, and one past the
    /// edge's end, beside the band (the pin's #18563), at none.
    #[test]
    fn a_rail_inside_the_band_is_found_at_its_samples() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let read = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
            rail_in_band(a, &band, &run, own, 1e-6, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let inside = read(&line(p(20.0, 1.0), p(80.0, 1.0)));
        assert_eq!(inside.len(), 15);
        assert!(inside.iter().all(|x| (x.width - 2.0).abs() < 1e-12));
        assert!(inside.iter().all(|x| x.past_end.is_none()));
        assert!(read(&line(p(20.0, 3.0), p(80.0, 3.0))).is_empty());
        assert!(read(&line(p(110.0, 1.0), p(150.0, 1.0))).is_empty());
    }

    /// The pin's crossing pieces (#18178, rows PF1970, PF2278): an arc of radius 10 about
    /// `(50, 11.98)` dips 0.02 into the band between the rail at y = 2 and its edge at y = 0,
    /// over a stretch shorter than the samples' spacing, so the fifteen samples (which
    /// straddle the dip, 0.1 either side of its middle) miss it. The band test cuts the arc
    /// where it meets the band's rail (its crossings, `acos 0.998` either side of its lowest
    /// point, found by the curves' own meeting search), so the middle of the piece between
    /// them is inside, 0.02 past the rail. An arc about `(50, 12)` touching the rail at its
    /// lowest point, cut there, is inside nowhere: each piece's middle lies outside the band,
    /// so a tangent touch is on the band's edge, not across it. An arc about `(50, 12.02)`,
    /// clear of the rail, has no cuts and is inside nowhere.
    #[test]
    fn a_dip_between_the_samples_is_found_at_the_middle_of_its_piece() {
        use core::f64::consts::PI;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let arc_about = |cy: f64| {
            let frame = Frame::new(
                p(50.0, cy),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let c =
                Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
            // sixteenths 0.2 apart, the lowest point (3 pi / 2) halfway between two
            rail(c, 1.5 * PI - 1.1, 1.5 * PI + 2.1)
        };
        let read = |a: &FaceRail| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, 1e-6, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let inside = read(&arc_about(11.98));
        let [x] = &inside[..] else {
            panic!("{}", inside.len());
        };
        assert!((x.point - p(50.0, 1.98)).length() < 1e-9, "{:?}", x.point);
        assert!((x.width - 2.0).abs() < 1e-12, "{}", x.width);
        assert!(read(&arc_about(12.0)).is_empty());
        assert!(read(&arc_about(12.02)).is_empty());
    }

    /// Row PF2278 (the pin cuts at every `curve_crossings` point, #18178): a rail that
    /// touches the band's rail once and, further on, dips into the band over a notch shorter
    /// than any sample spacing. The rail is a polyline from `(10, 4)` down to the touch at
    /// `(30, 2)`, then up the slope `y = 2 + 0.002 (x - 30)` with a notch to `(55, 1.98)`, 0.02
    /// past the band's rail at y = 2 over 0.2 either side. The meetings' search
    /// ([`judge`]) steps over both: its nearest samples lie on the slope, away from the
    /// touch, and no point there comes within the reach, so the pair is left open (it owes
    /// `RailMeetings`), neither met nor crossing, and row PF1970's cuts (at the meetings'
    /// one meeting) are none: the samples alone miss the notch and the blend built. Cut at
    /// every place the rails meet within `tol`, as the pin cuts, the piece between the
    /// notch's two crossings has its middle at the notch's tip, inside the band by 0.02, and
    /// the blend is refused there, as the pin refuses it.
    #[test]
    fn a_dip_the_meetings_step_over_is_found_between_its_crossings() {
        use std::sync::Arc;
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(100.0, 2.0));
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let slope = |x: f64| [x, 2.0 + 0.002 * (x - 30.0), 0.0];
        let points = vec![
            [10.0, 4.0, 0.0],
            [30.0, 2.0, 0.0],
            slope(54.9),
            [55.0, 1.98, 0.0],
            slope(55.1),
            slope(90.0),
        ];
        // the notch over [0.53, 0.535]: clear of every sample of both searches (sixteenths,
        // and the meetings' 32 points, k / 31)
        let knots =
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.26, 0.53, 0.5325, 0.535, 1.0, 1.0])
                .unwrap();
        let notched = rail(
            Curve::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
            )),
            0.0,
            1.0,
        );
        // the meetings' search refines its nearest samples, on the slope, finds nothing
        // within the reach there and judges nothing across: the pair is left open
        assert!(matches!(both(&notched, &band), Ok(None)));
        let mut budget = scx_num::budget::Budget::unlimited();
        let inside = rail_in_band(&notched, &band, &run, own, 1e-6, &mut budget, &Stop::new())
            .ok()
            .unwrap();
        let [x] = &inside[..] else {
            panic!("{}", inside.len());
        };
        // the crossings lie a little unevenly about the tip (the slope), so the middle is
        // beside it, still 0.0199 past the rail
        assert!((x.point - p(55.0, 1.98)).length() < 1e-3, "{:?}", x.point);
        assert!(x.point.y < 2.0 - 0.0199, "{:?}", x.point);
        assert!((x.width - 2.0).abs() < 1e-12, "{}", x.width);
    }

    /// The pin's past-end band (#18563, `inside_band_past_run_end`): where the band's rail
    /// runs on past its edge's end (kept to x = 120 beside an edge ending at x = 100), a rail
    /// at y = 1 beside that run-on is inside it at every sample, past the edge's end, the
    /// band's section at the end 2 wide; one at y = 3, outside, at none, nor one past the
    /// rail's kept end. Past an end of the run that is not an end of the band's own edge (a
    /// chain's), the sample is beside the band.
    #[test]
    fn a_rail_inside_the_bands_run_on_past_its_edges_end_is_found() {
        let edge = Curve::Line(Line::new(p(0.0, 0.0), Vec3::new(100.0, 0.0, 0.0)).unwrap());
        let run = edge_run(&edge);
        let band = line(p(0.0, 2.0), p(120.0, 2.0));
        let read = |a: &FaceRail, own: Option<[Point3; 2]>| {
            let mut budget = scx_num::budget::Budget::unlimited();
            rail_in_band(a, &band, &run, own, 1e-6, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        let own = Some([p(0.0, 0.0), p(100.0, 0.0)]);
        let inside = read(&line(p(105.0, 1.0), p(115.0, 1.0)), own);
        assert_eq!(inside.len(), 15);
        for x in &inside {
            assert!((x.width - 2.0).abs() < 1e-12, "{}", x.width);
            assert_eq!(x.past_end, Some(p(100.0, 0.0)));
        }
        assert!(read(&line(p(105.0, 3.0), p(115.0, 3.0)), own).is_empty());
        assert!(read(&line(p(125.0, 1.0), p(150.0, 1.0)), own).is_empty());
        // the run's end at x = 100 is not the band's own edge's
        assert!(read(&line(p(105.0, 1.0), p(115.0, 1.0)), None).is_empty());
    }

    /// The pin's corner wedge (#21749, `inside_corner_wedge`): past a corner at the origin,
    /// the other edge's rail at x = 2 (its edge on x = 0) keeps what lies beyond it, so a
    /// sample on the corner's side of that rail (x below 2) is in the wedge and one beyond it
    /// is not; no rail on the face, or one on the corner itself, judges the end as free.
    #[test]
    fn the_corner_wedge_holds_the_samples_on_the_edges_side_of_the_other_rail() {
        let other = line(p(2.0, -50.0), p(2.0, 50.0));
        let corner = line(p(0.0, -50.0), p(0.0, 50.0));
        let wedge = |rails: &[&FaceRail], q: Point3| {
            let mut budget = scx_num::budget::Budget::unlimited();
            in_corner_wedge(rails, p(0.0, 0.0), q, 1e-6, 1e-5, &mut budget, &Stop::new())
                .ok()
                .unwrap()
        };
        assert!(wedge(&[&other], p(1.0, 3.0)));
        assert!(wedge(&[&other], p(-1.0, 3.0)));
        assert!(!wedge(&[&other], p(3.0, 3.0)));
        assert!(wedge(&[], p(3.0, 3.0)));
        assert!(wedge(&[&corner], p(3.0, 3.0)));
    }
}
