// Written for solidcorex. Apache-2.0.
//! The pin's test 34 cases (#18212): a line and a cubic that leave one vertex, the cubic with
//! a hook of 1e-5 there. **Truth.** Past the hook they part at about 38 degrees.

#![allow(
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::unreadable_literal
)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{Draft, VertexRecord};
use scx_curve::{Line, Line2};
use scx_num::fmath;
use scx_num::frame::Frame as Placed;
use scx_num::vector2d::Vec2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Plane;

use super::*;

const CUBIC: [[f64; 3]; 49] = [
    [-23.583494549520516, -18.522825108202344, 20.76275230723294],
    [-23.58349459143391, -18.52282395378618, 20.762751828162166],
    [-23.583494595634157, -18.5228233855534, 20.762751780152975],
    [-23.583494490683165, -18.52282618259411, 20.762752979743382],
    [-23.583494480323253, -18.522826458695306, 20.76275309815723],
    [-23.583494475854078, -18.522826775110488, 20.76275314923958],
    [-23.583494459603386, -18.52282701089772, 20.762753334984925],
    [-23.57975849664189, -18.577033463388723, 20.80545537693825],
    [-23.576299150809056, -18.59481795336009, 20.840961491732475],
    [-23.570566298018644, -18.641506058425936, 20.891588722963668],
    [-23.54654350148155, -18.837146673962945, 21.103735749857037],
    [-23.50653855063268, -19.044679767419034, 21.327508136798212],
    [-23.455165778582174, -19.239079127244253, 21.53590303455785],
    [-23.40349431437229, -19.434608766052875, 21.745509584317777],
    [-23.335658662649085, -19.63623910179359, 21.96038290867134],
    [-23.256275701436827, -19.828640610325692, 22.164139357777195],
    [-23.074565734169486, -20.269053405258784, 22.630543950552934],
    [-22.819172928322157, -20.701735998971227, 23.082036679774845],
    [-22.487751803872957, -21.10604782090713, 23.495808567678164],
    [-22.340142761229725, -21.286121076842413, 23.6800951678386],
    [-22.184240193141484, -21.453672645044414, 23.849943504779972],
    [-22.005844048743693, -21.621357645936385, 24.017970032779992],
    [-21.887249900768204, -21.7328312423876, 24.1296706695438],
    [-21.767080516242284, -21.836521080702738, 24.232709389564906],
    [-21.63461668383053, -21.940843293861924, 24.335365007227068],
    [-21.50189328039518, -22.04536993281161, 24.438221784883392],
    [-21.3695751656428, -22.14064516919224, 24.53098268154603],
    [-21.22296483491195, -22.236366133425825, 24.62298129408234],
    [-21.07615235958569, -22.3322190765963, 24.715106753220912],
    [-20.932020914683036, -22.41755908610193, 24.795953912783766],
    [-20.771654379641078, -22.502666145431935, 24.875125579042553],
    [-20.61121003287725, -22.58781449970435, 24.95433566032149],
    [-20.455930010450004, -22.661498076158615, 25.021442324367364],
    [-20.282825292484432, -22.733707553710197, 25.085375223486487],
    [-20.168212803509658, -22.78151738839882, 25.127705142517772],
    [-20.056935280731047, -22.823934953036566, 25.164421683625797],
    [-19.937305755801546, -22.86516127680678, 25.19910297484565],
    [-19.81778136440151, -22.906351369814335, 25.233753787247217],
    [-19.702341267930038, -22.942088438398383, 25.262790246539474],
    [-19.57848521208208, -22.976010541556747, 25.28910281100417],
    [-19.454798265032633, -23.009886328642242, 25.315379449198392],
    [-19.33589327912489, -23.038354204575455, 25.336152176336377],
    [-19.208765003590884, -23.06433026986784, 25.353476642490936],
    [-19.081869599573096, -23.090258752624514, 25.37076937396897],
    [-18.960376411451612, -23.11093009443519, 25.382777570192548],
    [-18.83112589494237, -23.128431954946468, 25.390636145229386],
    [-18.72734100533557, -23.142485505447727, 25.3969463818512],
    [-18.627420157321055, -23.1532564794986, 25.399999883347043],
    [-18.522831575897523, -23.161612169449725, 25.399999999996652],
];
const BREAKS: [f64; 17] = [
    1.3321546162e-5,
    2.2457257262e-5,
    2.335906065e-5,
    0.207344008492958,
    1.076095040715497,
    1.949897175135157,
    3.950056337993551,
    4.840891464011217,
    5.433100634861487,
    6.026470275991541,
    6.620658048186671,
    7.215134127251169,
    7.608736241961278,
    8.001992448923703,
    8.394711717387553,
    8.78671160905571,
    9.101477588963798,
];
const LINE: [[f64; 3]; 2] = [
    [-23.583494648739176, -18.522825582433015, 20.762751173157692],
    [-23.58349464873918, -23.58349464873912, 20.76275117315766],
];

fn line() -> Curve {
    let [p, q] = LINE.map(|[x, y, z]| Point3::new(x, y, z));
    Curve::Line(Line::new(p, q - p).unwrap())
}

fn cubic() -> Curve {
    let last = BREAKS.len() - 1;
    let knots = BREAKS
        .iter()
        .enumerate()
        .flat_map(|(i, &u)| std::iter::repeat_n(u, if i == 0 || i == last { 4 } else { 3 }))
        .collect();
    let knots = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(knots, CUBIC.to_vec(), None).unwrap(),
    ))
}

/// A curve's spans, unpaid.
fn all(curve: &Curve, lo: f64, hi: f64) -> Spans<'_> {
    Spans::new(curve, lo, hi, &mut unpaid).unwrap()
}

type Part<'a> = (&'a Curve, f64, f64);

/// Whether a run of one edge along the other is proved, their ends joined as `joint` says and
/// each reaching `same`.
fn overlaps(a: Part<'_>, b: Part<'_>, joint: [[bool; 2]; 2], same: f64) -> bool {
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let bound = |(curve, lo, hi)| Bound {
        id: e,
        curve,
        spans: Rc::new(all(curve, lo, hi)),
        uv: Vec::new(),
        lo,
        hi,
        ends: [v, v],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, lo, hi),
        reach: same,
        stated: same,
        smooth: false,
        stops: [false; 2],
    };
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let (a, b) = (bound(a), bound(b));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint,
        allowed: 2.0 * same,
        same,
        end: 2.0 * same,
        slack: None,
    };
    let lies = pair
        .overlap(&mut Budget::new(1 << 24), &Stop::new())
        .unwrap();
    matches!(lies, Lies::Along(_))
}

const FREE: [[bool; 2]; 2] = [[false; 2]; 2];

/// Row `PF11409`: an arc on a whole circle from the circle's own vertex lies along it on either side of
/// the vertex, however short: the arc's other end is nearest one end of the circle's range or the
/// other, which are one place.
#[test]
fn an_arc_from_a_whole_circles_vertex_lies_along_it_on_either_side() {
    let f = Placed::new(Point3::new(10.0, 10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let r = Length::from_mm(1.0);
    let sense = Sense::Forward;
    let ring = Curve::Circle(Circle::new(f, r, sense).unwrap());
    let whole = (&ring, 0.0, TAU);
    for long in [0.01, 0.1, 0.19, 0.3, 1.0] {
        let first = [[true, false], [true, false]];
        assert!(overlaps(whole, (&ring, 0.0, long), first, 1e-5), "{long}");
        let last = [[false, true], [false, true]];
        let arc = (&ring, TAU - long, TAU);
        assert!(overlaps(whole, arc, last, 1e-5), "{long} before the end");
    }
}

/// Row `PF11409`: which end of a whole circle a run along it goes to, the circle's vertex the run's one
/// end. The run is an arc by that vertex on either side of it, short or nearly all round, gone either
/// way: a place half way along it, a guess from samples, may be told as the vertex itself.
#[test]
fn a_run_goes_to_the_end_of_a_whole_circle_that_it_leaves_for() {
    let circle = |up: f64| {
        let c = Point3::new(10.0, 10.0, 0.0);
        let f = Placed::new(c, Vec3::new(0.0, 0.0, up), Vec3::X).unwrap();
        let r = Length::from_mm(1.0);
        Curve::Circle(Circle::new(f, r, Sense::Forward).unwrap())
    };
    let (ring, back) = (circle(1.0), circle(-1.0));
    let mut d = Draft::new();
    let mut vertex = || d.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
    let (v, w) = (vertex(), vertex());
    let e = d.add_edge_pending([v, w]).unwrap();
    let bound = |curve, lo, hi, ends| Bound {
        id: e,
        curve,
        spans: Rc::new(all(curve, lo, hi)),
        uv: Vec::new(),
        lo,
        hi,
        ends,
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, lo, hi),
        reach: 1e-5,
        stated: 1e-5,
        smooth: true,
        stops: [false; 2],
    };
    let whole = bound(&ring, 0.0, TAU, [v, v]);
    for long in [0.01, 0.19, 0.3, 3.0, TAU - 0.3, TAU - 0.01] {
        // the arc's curve and range, whether the vertex is its first end, and the end of the circle
        for (curve, lo, first, end) in [
            (&ring, 0.0, true, 0.0),
            (&ring, TAU - long, false, TAU),
            (&back, 0.0, true, TAU),
            (&back, TAU - long, false, 0.0),
        ] {
            let hi = if lo == 0.0 { long } else { TAU };
            let arc = bound(curve, lo, hi, if first { [v, w] } else { [w, v] });
            let far = whole.foot(curve.point(if first { hi } else { lo }));
            // whichever of the two is given
            for given in [0.0, TAU] {
                let (given, want, shared) = if first {
                    ([given, far], [end, far], [true, false])
                } else {
                    ([far, given], [far, end], [false, true])
                };
                let got = abreast(&arc, &whole, [lo, hi], given, shared);
                assert_eq!(got, want, "{long} long, first {first}, given {given:?}");
            }
        }
    }
    // a line square to the circle where it leaves it goes to neither: as given
    let out = Curve::Line(Line::new(Point3::new(10.0, 11.0, 0.0), Vec3::Y).unwrap());
    let arc = bound(&out, 0.0, 1.0, [w, v]);
    for given in [0.0, TAU] {
        let given = [0.25 * TAU, given];
        assert_eq!(
            abreast(&arc, &whole, [0.0, 1.0], given, [false, true]),
            given
        );
    }
}
/// The first ends are one vertex.
const START: [[bool; 2]; 2] = [[true, false], [false, false]];

#[test]
fn edges_that_only_share_a_vertex_do_not_overlap() {
    let (l, c) = (line(), cubic());
    let (l, c) = ((&l, 0.0, 1.0), (&c, BREAKS[0], BREAKS[16]));
    let named = [
        1e-4, 5e-4, 1e-3, 1.3e-3, 1.4e-3, 1.4897e-3, 2e-3, 2.5e-3, 2.889e-3, 4e-3, 1e-2,
    ];
    let sweep = (0..200).map(|i| 1e-5 * fmath::powf(2000.0, f64::from(i) / 199.0));
    for t in named.into_iter().chain(sweep) {
        assert!(!overlaps(l, c, START, t), "{t:e}");
        assert!(!overlaps(c, l, START, t), "{t:e}, the cubic first");
    }
}

#[test]
fn edges_that_share_a_stretch_overlap() {
    let (l, c) = (line(), cubic());
    let whole = (&c, BREAKS[0], BREAKS[16]);
    for t in [1e-5, 1.4e-3, 2.889e-3, 4e-3, 1e-2] {
        assert!(overlaps((&l, 0.0, 0.5), (&l, 0.0, 1.0), START, t), "{t:e}");
        assert!(overlaps((&c, 1.0, 3.0), whole, FREE, t), "{t:e}, [1, 3]");
        assert!(overlaps(whole, whole, FREE, t), "{t:e}, all of it");
    }
}

/// A range's enclosure from the tree holds the curve there and is no wider than the hull of
/// the spans it meets, for every range between spans and inside them.
#[test]
fn a_range_of_spans_is_enclosed_as_its_spans_are() {
    let n = CUBIC.len();
    let knots: Vec<f64> = (0..n + 4)
        .map(|i| f64::from(u32::try_from(i.clamp(3, n) - 3).unwrap()))
        .collect();
    let curve = Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), CUBIC.to_vec(), None).unwrap(),
    ));
    let end = f64::from(u32::try_from(n - 3).unwrap());
    let spans = all(&curve, 0.5, end);
    assert_eq!(spans.count(), n - 3);
    for i in 0..n - 3 {
        for j in i + 1..=n - 3 {
            for (a, b) in [(0.0, 0.0), (0.25, 0.0), (0.0, -0.25), (0.75, -0.75)] {
                let (lo, hi) = (i as f64 + a, j as f64 + b);
                if lo < 0.5 || lo >= hi {
                    continue;
                }
                let (one, two) = (spans.jet(lo, hi), spans.jet2(lo, hi));
                let direct = curve.enclose_jet_over(lo, hi);
                let mut k = 0;
                while k <= 8 {
                    let t = lo + (hi - lo) * f64::from(k) / 8.0;
                    let j = curve.jet::<2>(t, Approach::Below);
                    let holds = |b: Ivl, x: f64| b.lo - 1e-12 <= x && x <= b.hi + 1e-12;
                    assert!(holds(one.point.x, j.point.x) && holds(two.point.y, j.point.y));
                    if t > lo {
                        assert!(holds(one.d[0].x, j.d[0].x) && holds(two.d[1].z, j.d[1].z));
                    }
                    k += 1;
                }
                // Span by span is no wider than the control points of the whole run.
                assert!(side(&one.point) <= side(&direct.point) + 1e-12, "{lo} {hi}");
            }
        }
    }
}

/// Where the tangent departure is read: a line along `x` from the origin, and a polyline of
/// degree 1 leaving the origin tangent to it, through `y = k x^2 (x - X0)`, a bump of `depth`
/// to the wrong side over `(0, X0)` and the crossing at `X0` (row `PF3041`: a round's sampled
/// end edge beside the certified edge it leaves tangent, 4.96e-6 and 2.9e-7). Each edge
/// reaches the zone 1e-5; the accuracies sum to 5.25e-6.
fn departure(depth: f64, slack: Option<f64>) -> Told {
    departing(|x| bump(depth, x), slack)
}

/// The height of the bump: `k x^2 (x - X0)`, `depth` below zero at its deepest.
fn bump(depth: f64, x: f64) -> f64 {
    27.0 * depth / (4.0 * X0 * X0 * X0) * x * x * (x - X0)
}

const X0: f64 = 2.5e-3;

/// [`departure`] for any height `y(x)` of the polyline over the line.
fn departing(y: impl Fn(f64) -> f64, slack: Option<f64>) -> Told {
    departing_over(y, slack, (2e-2, 200), &mut Budget::new(1 << 24))
}

/// [`departing`] over a polyline `long` from the vertex in `spans` equal spans, searched
/// under `budget`.
fn departing_over(
    y: impl Fn(f64) -> f64,
    slack: Option<f64>,
    (long, spans): (f64, u32),
    budget: &mut Budget,
) -> Told {
    let along = |i: u32| long * f64::from(i) / f64::from(spans);
    let xy: Vec<[f64; 2]> = (0..=spans)
        .map(|i| {
            let x = along(i);
            [x, y(x)]
        })
        .collect();
    let knots: Vec<f64> = core::iter::once(0.0)
        .chain((0..=spans).map(along))
        .chain(core::iter::once(long))
        .collect();
    let poly = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(1, knots.clone()).unwrap(),
            xy.iter().map(|[x, y]| [*x, *y, 0.0]).collect(),
            None,
        )
        .unwrap(),
    ));
    let poly2 = Curve2::Nurbs(Arc::new(
        NurbsCurve::<2>::new(KnotVector::new(1, knots).unwrap(), xy, None).unwrap(),
    ));
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let line2 = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let bound = |curve: &'static Curve, uv: &'static Curve2, stated: f64| Bound {
        id: e,
        curve,
        spans: Rc::new(all(curve, 0.0, long)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: long,
        ends: [v, v],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, long),
        reach: 1e-5,
        stated,
        smooth: all(curve, 0.0, long).corners().is_empty(),
        stops: [false; 2],
    };
    let (a, b) = (
        bound(
            Box::leak(Box::new(line)),
            Box::leak(Box::new(line2)),
            2.9e-7,
        ),
        bound(
            Box::leak(Box::new(poly)),
            Box::leak(Box::new(poly2)),
            4.96e-6,
        ),
    );
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: START,
        allowed: 2e-5,
        same: 1e-5,
        end: 4e-5,
        slack,
    };
    pair.search(&(a.whole(), b.whole()), budget)
}

/// The accuracies' sum.
const SLACK: Option<f64> = Some(5.25e-6);

/// A bump of 7e-7 to the wrong side, inside the accuracies: a tangent departure, no crossing
/// and nothing undecided. Without the rule it was halved to [`Why::Precision`].
#[test]
fn a_bump_within_the_accuracies_from_a_shared_vertex_is_a_tangent_departure() {
    let (found, open) = departure(7e-7, SLACK);
    assert!(
        found.is_empty() && open.is_none(),
        "{found:?} {:?}",
        open.map(|o| o.1)
    );
    let (found, open) = departure(7e-7, None);
    assert!(found.is_empty(), "{found:?}");
    assert!(
        matches!(open, Some((_, Why::Precision))),
        "{:?}",
        open.map(|o| o.1)
    );
}

/// Past the accuracies the bump is not excused: under the allowance it stays undecided, and
/// past the allowance it is the crossing, whichever side the edge leaves on (upside down,
/// `D` is within the accuracies of zero only just past the crossing, on the side it goes on).
#[test]
fn a_bump_past_the_accuracies_from_a_shared_vertex_is_not() {
    let (found, open) = departure(1e-5, SLACK);
    assert!(
        found.is_empty() && open.is_some(),
        "{found:?} {:?}",
        open.map(|o| o.1)
    );
    for depth in [6e-5, -6e-5] {
        let (found, _) = departure(depth, SLACK);
        assert_eq!(found.len(), 1, "{depth:e}: {found:?}");
    }
}

/// A shallow bump inside the accuracies, then clear, then a deep crossing past the departure's
/// window (a dip to -6e-5 over 4e-3..1.2e-2): the window is read only to the far end of its
/// arms, so the crossing past it is still found with the rule on, as without it (review
/// `loops-review-1`, probe `past_window`).
#[test]
fn a_deep_crossing_past_the_departure_window_is_still_found() {
    let past_window = |x: f64| {
        const FROM: f64 = 4e-3;
        if x < FROM {
            return bump(7e-7, x);
        }
        let base = bump(7e-7, FROM);
        let s = (x - FROM) / 8e-3;
        if s <= 1.0 {
            base - (base + 6e-5) * fmath::sin(core::f64::consts::PI * s)
        } else {
            base + 5e-4 * (s - 1.0)
        }
    };
    for slack in [None, SLACK] {
        let (found, _) = departing(past_window, slack);
        assert_eq!(found.len(), 1, "{slack:?}: {found:?}");
    }
}

/// Row `PF4073`: along a run where the edges lie within the accuracies of each other, the
/// arms of one tangent departure hold the later finer pairs, which are not read again. A
/// polyline wiggling 4.2e-6 about the line (inside the accuracies' sum) over 2 cm from their
/// shared vertex, then leaving it: no crossing and nothing open, under a budget of 10,000.
/// Each departure read from the vertex out cost the search 55,772 (4 times as much for each
/// doubling of the run); with the arms kept it costs 4,808 (twice).
#[test]
fn a_run_within_the_accuracies_reads_each_departure_once() {
    const L: f64 = 2e-2;
    const WAVE: f64 = 5e-4;
    let rise = 2e-4 / (L * L);
    let y = move |x: f64| {
        if x < L {
            0.8 * 5.25e-6 * fmath::sin(TAU * x / WAVE)
        } else {
            rise * (x - L) * (x - L)
        }
    };
    let (found, open) = departing_over(y, SLACK, (2.0 * L, 1600), &mut Budget::new(10_000));
    assert!(found.is_empty(), "{found:?}");
    assert!(open.is_none(), "{open:?}");
}

/// Two edges of a plane face `z = 0` from a vertex at the origin, each over `[0, long]`, the
/// first ends shared, searched as a pair reaching the zone 1e-5 each (allowance 2e-5): the
/// crossings found and what is left open.
fn in_the_normal_plane(a: Curve, b: Curve, long: f64) -> Told {
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let bound = |curve: &'static Curve| Bound {
        id: e,
        curve,
        spans: Rc::new(all(curve, 0.0, long)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: long,
        ends: [v, v],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, long),
        reach: 1e-5,
        stated: 1e-5,
        smooth: all(curve, 0.0, long).corners().is_empty(),
        stops: [false; 2],
    };
    let (a, b) = (bound(Box::leak(Box::new(a))), bound(Box::leak(Box::new(b))));
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: START,
        allowed: 2e-5,
        same: 1e-5,
        end: 4e-5,
        slack: Some(2e-5),
    };
    pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24))
}

/// A line from the origin along `dir`.
fn ray(dir: Vec3) -> Curve {
    Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), dir).unwrap())
}

/// The circle of radius 5 through the origin, along `x` there, its centre `(0, 0, 5 up)`.
fn bending(up: f64) -> Curve {
    let frame = Placed::new(
        Point3::new(0.0, 0.0, 5.0 * up),
        Vec3::new(0.0, -up, 0.0),
        Vec3::new(0.0, 0.0, -up),
    )
    .unwrap();
    Curve::Circle(Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap())
}

/// Row `PF3541`: two edges of a face that lie in one plane through the surface's normal and
/// leave a shared vertex apart along that normal by less than the allowance, so that read
/// across the surface (the frame's `y`) `D` is zero to rounding: a spindle wall's two
/// meridians leaving its pole `1e-5` apart in angle (two lines `x +- 5e-6 z`, within the
/// allowance of each other for their whole length 1), and a horn torus wall's start and end
/// rims leaving the axis tangent (two circles of radius 5 bending apart, within it over 0.01).
/// They were halved to [`Why::Precision`]; read along the normal they are clear. Each the other
/// way round too.
#[test]
fn edges_apart_along_the_normal_under_the_allowance_are_read_along_it() {
    let pairs = [
        (
            ray(Vec3::new(1.0, 0.0, 5e-6)),
            ray(Vec3::new(1.0, 0.0, -5e-6)),
            1.0,
        ),
        (bending(1.0), bending(-1.0), 0.1),
    ];
    for (k, (a, b, long)) in pairs.into_iter().enumerate() {
        for (a, b) in [(a.clone(), b.clone()), (b, a)] {
            let (found, open) = in_the_normal_plane(a, b, long);
            assert!(
                found.is_empty() && open.is_none(),
                "{k}: {found:?} {:?}",
                open.map(|o| o.1)
            );
        }
    }
}

/// The reading along the normal clears only what is clear: a line crossing another in the
/// plane through the normal, 1e-3 up at its start and down past it, is not cleared (it is
/// found or left open), however it is read.
#[test]
fn edges_crossing_along_the_normal_are_not_cleared() {
    let a = ray(Vec3::new(1.0, 0.0, 0.0));
    let b =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 1e-3), Vec3::new(1.0, 0.0, -2e-3)).unwrap());
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let w = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 1e-3)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let f = d.add_edge_pending([w, w]).unwrap();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let bound = |id, end, curve: &'static Curve| Bound {
        id,
        curve,
        spans: Rc::new(all(curve, 0.0, 1.0)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: 1.0,
        ends: [end, end],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, 1.0),
        reach: 1e-5,
        stated: 1e-5,
        smooth: true,
        stops: [false; 2],
    };
    let (a, b) = (
        bound(e, v, Box::leak(Box::new(a))),
        bound(f, w, Box::leak(Box::new(b))),
    );
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: FREE,
        allowed: 2e-5,
        same: 1e-5,
        end: 2e-5,
        slack: Some(2e-5),
    };
    let (found, open) = pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24));
    assert!(!found.is_empty() || open.is_some());
}

/// The degree-4 Bezier curve `x -> (x, y(x), z(x))` over `[lo, hi]`, each coordinate given by
/// its power coefficients in `x`.
fn quartic(c: [[f64; 5]; 3], lo: f64, hi: f64) -> Curve {
    let w = hi - lo;
    let binom =
        |n: i32, k: i32| (0..k).fold(1.0, |acc, i| acc * f64::from(n - i) / f64::from(i + 1));
    // The coefficients in `t`, `x = lo + w t`.
    let in_t = |a: [f64; 5]| {
        let mut out = [0.0; 5];
        for (j, aj) in (0..5).zip(a) {
            for k in 0..=j {
                out[k as usize] += aj * binom(j, k) * fmath::powi(lo, j - k) * fmath::powi(w, k);
            }
        }
        out
    };
    let ts = c.map(in_t);
    let pts: Vec<[f64; 3]> = (0..5)
        .map(|i| {
            ts.map(|t| {
                (0..=i)
                    .map(|j| binom(i, j) / binom(4, j) * t[j as usize])
                    .sum()
            })
        })
        .collect();
    let knots = KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::<3>::new(knots, pts, None).unwrap()))
}

/// Row `PF3541`, the reading along the normal (review): on the face `z = q x^2 + c (x + l) y`,
/// sloped across the edges, the line `y = 0` over `[-0.1, 0.1]` and the parabola
/// `y = k x^2 - dip` over `[-8, 0.1]` cross twice, at `+-sqrt(dip / k)`, the parabola dipping
/// `dip` (more than the allowance 2e-5) across the line between. Along the normal that dip
/// reads only about `c (x + l) dip`, within the allowance, so a dip or an edge's end read
/// there would clear the pair. Searched in a frame whose normal is the face's at the
/// parabola's middle, held for every piece: the crossings are found or left open, never
/// cleared.
#[test]
fn a_double_crossing_on_a_sloped_face_is_not_cleared_along_the_normal() {
    let (k, q, c, l, xa) = (0.3, 0.1, 0.05, 1.0, 8.0);
    for dip in [3e-5, 5e-5] {
        let ya = [-dip, 0.0, k, 0.0, 0.0];
        let za = [-c * l * dip, -c * dip, q + c * l * k, c * k, 0.0];
        let a = quartic([[0.0, 1.0, 0.0, 0.0, 0.0], ya, za], -xa, 0.1);
        let b = quartic(
            [[0.0, 1.0, 0.0, 0.0, 0.0], [0.0; 5], [0.0, 0.0, q, 0.0, 0.0]],
            -0.1,
            0.1,
        );
        // Both on the face.
        let h = |p: Point3| q * p.x * p.x + c * (p.x + l) * p.y;
        for t in [0.0, 0.3, 0.77, 1.0] {
            let (p, r) = (a.point(t), b.point(t));
            assert!((p.z - h(p)).abs() < 1e-12 && (r.z - h(r)).abs() < 1e-12);
        }
        let x = (0.1 - xa) / 2.0;
        let up = Vec3::new(-(2.0 * q * x + c * (k * x * x - dip)), -(c * (x + l)), 1.0);
        let (found, open) = on_a_plane(a, b, up);
        assert!(
            !found.is_empty() || open.is_some(),
            "a dip of {dip} was cleared"
        );
    }
}

/// Two edges `a`, `b` over `[0, 1]` of the plane face through the origin with normal `up`,
/// ending at vertices of their own, searched as a pair reaching the zone 1e-5 each (allowance
/// 2e-5): the crossings found and what is left open.
fn on_a_plane(a: Curve, b: Curve, up: Vec3) -> Told {
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(9.0, 0.0, 0.0)))
        .unwrap();
    let w = d
        .add_vertex(VertexRecord::new(Point3::new(-9.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let f = d.add_edge_pending([w, w]).unwrap();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let bound = |id, end, curve: &'static Curve| Bound {
        id,
        curve,
        spans: Rc::new(all(curve, 0.0, 1.0)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: 1.0,
        ends: [end, end],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, 1.0),
        reach: 1e-5,
        stated: 1e-5,
        smooth: all(curve, 0.0, 1.0).corners().is_empty(),
        stops: [false; 2],
    };
    let (a, b) = (
        bound(e, v, Box::leak(Box::new(a))),
        bound(f, w, Box::leak(Box::new(b))),
    );
    let surface = Surface::Plane(Plane::new(
        Placed::new(Point3::new(0.0, 0.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: FREE,
        allowed: 2e-5,
        same: 1e-5,
        end: 2e-5,
        slack: Some(2e-5),
    };
    pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24))
}

/// Row `PF3541`, the reading along the normal (review 3): on the plane `z = 0`, `a` =
/// `(x, s x + c x^3 / 6, h)` and `b` = `(x, 0, -h)` cross once in the face, at `x = 0`, and
/// part monotonically past the allowance across it at both arms' ends, while in space they
/// keep `2h` (under the allowance) apart along the normal. Read along the normal they never
/// meet, so that reading alone would drop the windows round the crossing, and the windows
/// beside them read clear across: the crossing must be found or left open, never cleared
/// (the reviewed tip cleared 125 of these 480).
#[test]
fn an_offset_crossing_in_the_face_is_not_cleared_along_the_normal() {
    let mut cleared = Vec::new();
    for s in [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3] {
        for c in [0.1, 0.3, 1.0, 3.0, 10.0] {
            for h in [1e-6, 3e-6, 6e-6, 9e-6] {
                for (fa, fb) in [(0.37, 0.61), (0.5, 0.5), (0.41, 0.29), (0.3, 0.7)] {
                    let x = [0.0, 1.0, 0.0, 0.0, 0.0];
                    let a = quartic(
                        [x, [0.0, s, 0.0, c / 6.0, 0.0], [h, 0.0, 0.0, 0.0, 0.0]],
                        -fa,
                        1.0 - fa,
                    );
                    let b = quartic([x, [0.0; 5], [-h, 0.0, 0.0, 0.0, 0.0]], -fb, 1.0 - fb);
                    let (found, open) = on_a_plane(a, b, Vec3::new(0.0, 0.0, 1.0));
                    if found.is_empty() && open.is_none() {
                        cleared.push((s, c, h, fa, fb));
                    }
                }
            }
        }
    }
    assert!(cleared.is_empty(), "{} cleared: {cleared:?}", cleared.len());
}

/// A circle of the plane `z = 0` over a whole turn from its seam: its centre, its radius and
/// the direction of its seam (a unit vector) from the centre.
type Round = ([f64; 2], f64, [f64; 2]);

/// Two circles as two loops of one face, each reaching the zone 1e-5 (allowance 2e-5), searched
/// both ways round: the crossings found and what is left open.
fn two_circles(circles: [Round; 2]) -> Told {
    let mut d = Draft::new();
    let mut bounds = Vec::new();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let turn = TAU;
    for ([x, y], r, [dx, dy]) in circles {
        let seam = Point3::new(x + r * dx, y + r * dy, 0.0);
        let v = d.add_vertex(VertexRecord::new(seam)).unwrap();
        let e = d.add_edge_pending([v, v]).unwrap();
        let frame = Placed::new(
            Point3::new(x, y, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(dx, dy, 0.0),
        )
        .unwrap();
        let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        let curve: &'static Curve = Box::leak(Box::new(Curve::Circle(c)));
        bounds.push(Bound {
            id: e,
            curve,
            spans: Rc::new(all(curve, 0.0, turn)),
            uv: vec![(0, uv)],
            lo: 0.0,
            hi: turn,
            ends: [v, v],
            next: [Vec::new(), Vec::new()],
            bx: Curve::enclose_over(curve, 0.0, turn),
            reach: 1e-5,
            stated: 1e-5,
            smooth: all(curve, 0.0, turn).corners().is_empty(),
            stops: [false; 2],
        });
    }
    let [a, b] = <[Bound<'_>; 2]>::try_from(bounds).ok().unwrap();
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let mut told = Vec::new();
    for (a, b) in [(&a, &b), (&b, &a)] {
        let pair = Pair {
            surface: &surface,
            edges: &[],
            a,
            b,
            joint: FREE,
            allowed: 2e-5,
            same: 1e-5,
            end: 2e-5,
            slack: Some(2e-5),
        };
        told.push(pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24)));
    }
    let [ab, ba] = <[Told; 2]>::try_from(told).unwrap();
    assert_eq!(ab.0.len(), ba.0.len());
    assert_eq!(ab.1.is_some(), ba.1.is_some());
    ab
}

/// Two circles of the plane `z = 0` touching from outside at the origin, radius 4 about
/// `(-4, 0)` and 24 about `(24, 0)`, each over a whole turn from its seam on its `x` axis
/// (`x` along `+x` for `seam_on_small`, else along `-x`) ([`two_circles`]).
fn circles_touching(seam_on_small: bool) -> Told {
    let dir = if seam_on_small { 1.0 } else { -1.0 };
    two_circles([
        ([-4.0, 0.0], 4.0, [dir, 0.0]),
        ([24.0, 0.0], 24.0, [dir, 0.0]),
    ])
}

/// Two loops touching where one edge has its seam vertex and the other runs on (a round's rail
/// just reaching a hole's rim): no crossing and nothing undecided (the pieces beside the vertex
/// once met it at one `x` only, read as [`Why::Precision`]).
#[test]
fn circles_touching_at_one_seam_vertex_do_not_cross() {
    for seam_on_small in [true, false] {
        let (found, open) = circles_touching(seam_on_small);
        assert!(
            found.is_empty() && open.is_none(),
            "seam on the small circle {seam_on_small}: {found:?} {open:?}"
        );
    }
}

/// The touch above pushed into a crossing: the large circle moved `1e-3` towards the small one,
/// fifty allowances, so the seam vertex at the touch lies that far inside the other loop and the
/// circles cross at `y = +-0.083`. The pieces dropped beside the vertex hold neither crossing:
/// both are found, with the seam of either circle there.
#[test]
fn circles_overlapping_past_the_allowance_at_a_seam_vertex_cross() {
    for dir in [1.0, -1.0] {
        let (found, _) = two_circles([
            ([-4.0, 0.0], 4.0, [dir, 0.0]),
            ([24.0 - 1e-3, 0.0], 24.0, [dir, 0.0]),
        ]);
        assert_eq!(found.len(), 2, "seam along {dir} x: {found:?}");
    }
}

/// Circles of radius 5 about the origin and `(6, 0)` cross at `(3, +-4)`. Each one's seam is
/// `1e-3` round from a crossing (fifty allowances): one at `(3, 4)` on the first, one at
/// `(3, -4)` on the second. Both crossings are found beside the seam vertices.
#[test]
fn circles_crossing_beside_their_seam_vertices_cross() {
    let turned = |[x, y]: [f64; 2], a: f64| {
        let (s, c) = fmath::sin_cos(a / 5.0);
        [(x * c - y * s) / 5.0, (x * s + y * c) / 5.0]
    };
    let (found, _) = two_circles([
        ([0.0, 0.0], 5.0, turned([3.0, 4.0], 1e-3)),
        ([6.0, 0.0], 5.0, turned([-3.0, -4.0], 1e-3)),
    ]);
    assert_eq!(found.len(), 2, "{found:?}");
}

/// The polyline of [`departing_over`] that crosses the line once in each of its spans, 1e-4 deep.
fn crossed_in_each_span(spans: u32, budget: &mut Budget) -> Told {
    let long = 10.0 * f64::from(spans);
    let y = |x: f64| match (x / 10.0).round() {
        0.0 => 0.0,
        k if k % 2.0 == 0.0 => 1e-4,
        _ => -1e-4,
    };
    departing_over(y, SLACK, (long, spans), budget)
}

/// More crossings than a pair is cut into pieces for: the search stops at its own limit, with
/// budget left, and more budget does not move it. A share spent exactly is not one run out, and
/// one unit less is.
#[test]
fn the_most_pieces_of_a_pair_are_no_spent_budget() {
    let mut spare = Budget::new(1 << 40);
    let (found, open) = crossed_in_each_span(6000, &mut spare);
    assert!(!found.is_empty() && found.len() < 6000, "{}", found.len());
    assert!(matches!(open, Some((_, Why::Ceiling))), "{open:?}");
    assert!(spare.used() < spare.limit());

    let mut free = Budget::new(1 << 40);
    let (all, open) = crossed_in_each_span(16, &mut free);
    assert!(open.is_none() && !all.is_empty(), "{open:?}");
    let mut exact = Budget::new(free.used());
    let (same, open) = crossed_in_each_span(16, &mut exact);
    assert!(open.is_none() && same.len() == all.len(), "{open:?}");
    assert_eq!(exact.used(), exact.limit());
    let mut short = Budget::new(free.used() - 1);
    crossed_in_each_span(16, &mut short);
    assert!(short.used() > short.limit());
}

/// The radii alone cannot part these. Tilting one through the other must put
/// the pair back through the crossing search.
#[test]
fn the_planes_part_two_turned_rims_only_while_they_are_clear() {
    let n = Vec3::new(0.768, -0.576, 0.28);
    let x = Vec3::new(0.6, 0.8, 0.0);
    let o = Point3::new(1e5, -2e5, 5e4);
    let ring = |h: f64, tilt: f64| {
        let f = Placed::new(o + n * h, n + x * tilt, x).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(3e4), Sense::Forward).unwrap())
    };
    let a = ring(0.0, 0.0);
    assert!(planes_part(&a, &ring(2e-5, 0.0)));
    assert!(!planes_part(&a, &ring(2e-5, 1e-9)));
    assert!(!planes_part(&a, &a));
    // two last places of the centre's coordinates: as far as these are written, one circle
    assert!(!planes_part(&a, &ring(6e-11, 0.0)));
}
#[test]
fn shared_ends_do_not_excuse_crossings_or_an_overlap() {
    fn certify(a: Part<'_>, b: Part<'_>, joint: [[bool; 2]; 2], limit: u64) -> bool {
        let same = 1e-5;
        let mut d = Draft::new();
        let v = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
            .unwrap();
        let e = d.add_edge_pending([v, v]).unwrap();
        let bound = |(curve, lo, hi)| Bound {
            id: e,
            curve,
            spans: Rc::new(Spans::new(curve, lo, hi, &mut unpaid).unwrap()),
            uv: Vec::new(),
            lo,
            hi,
            ends: [v, v],
            next: [Vec::new(), Vec::new()],
            bx: Curve::enclose_over(curve, lo, hi),
            reach: same,
            stated: same,
            smooth: false,
            stops: [false; 2],
        };
        let surface = Surface::Plane(Plane::new(Placed::WORLD));
        let (a, b) = (bound(a), bound(b));
        let pair = Pair {
            surface: &surface,
            edges: &[],
            a: &a,
            b: &b,
            joint,
            allowed: 2.0 * same,
            same,
            end: 4.0 * same,
            slack: None,
        };
        halves::lens(&pair, &mut Budget::new(limit)).is_some()
    }
    let n = 16u32;
    let spline = |mut points: Vec<[f64; 3]>, reverse: bool, rational: bool| {
        if reverse {
            points.reverse();
        }
        let knots = std::iter::once(0.)
            .chain((0..=n).map(|i| f64::from(i * i)))
            .chain(std::iter::once(f64::from(n * n)))
            .collect();
        let weights = rational.then(|| {
            (0..=n)
                .map(|i| if i % 2 == 0 { 1. } else { 1.01 })
                .collect()
        });
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, weights).unwrap(),
        ))
    };
    let points = |y| {
        (0..=n)
            .map(|i| [f64::from(i), if i == 0 || i == n { 0. } else { y }, 0.])
            .collect::<Vec<_>>()
    };
    for same_direction in [true, false] {
        for rational in [false, true] {
            let joint = if same_direction {
                [[true, false], [false, true]]
            } else {
                [[false, true], [true, false]]
            };
            let top = spline(points(4.), false, rational);
            let check = |p: Vec<[f64; 3]>, budget: u64| {
                let bot = spline(p, !same_direction, rational);
                certify((&top, 0., 256.), (&bot, 0., 256.), joint, budget)
            };
            assert!(!check(points(-4.), 0));
            if !rational {
                assert!(check(points(-4.), 1 << 16));
            }
            assert!(!check(points(4.), 1 << 16));
            let mut opposite = points(-4.);
            opposite[0][0] = 1.;
            assert!(!check(opposite, 1 << 16));
            for i in 1..n as usize {
                for h in [4.0 - 1e-6, 4.0, 4.0 + 1e-4, 9.0] {
                    let mut cut = points(-4.);
                    cut[i][1] = h;
                    assert!(!check(cut, 1 << 16), "{i} {h}");
                }
            }
        }
    }
}

#[test]
fn short_rational_departure_does_not_hide_an_interior_return() {
    let mut draft = Draft::new();
    let v = draft
        .add_vertex(VertexRecord::new(Point3::new(0., 0., 0.)))
        .unwrap();
    let e = draft.add_edge_pending([v, v]).unwrap();
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let uv = Curve2::Line(Line2::new(Point2::new(0., 0.), Vec2::new(1., 0.)).unwrap());
    for x0 in [0., 630000., -630000.] {
        for reverse in [false, true] {
            let at = usize::from(reverse);
            let mut joint = [[false; 2]; 2];
            joint[at][at] = true;
            for (middle, end, separate) in [
                (0., 1e-3, true),
                (0., -1e-3, true),
                (1e-5, -1e-3, false),
                (-1e-5, 1e-3, false),
                (1e-3, -1e-3, false),
                (-1e-3, 1e-3, false),
                (0., 0., false),
            ] {
                let arc = |mid: f64, high: f64| {
                    let mut controls = vec![
                        [x0, -x0, 0.],
                        [x0 + 0.03, -x0 + mid, 0.],
                        [x0 + 0.07, -x0 + high, 0.],
                    ];
                    if reverse {
                        controls.reverse();
                    }
                    Curve::Nurbs(Arc::new(
                        NurbsCurve::new(
                            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                            controls,
                            Some(vec![1., 0.75, 1.]),
                        )
                        .unwrap(),
                    ))
                };
                let (p, q) = (arc(0., 0.), arc(middle, end));
                let bound = |curve| Bound {
                    id: e,
                    curve,
                    spans: Rc::new(Spans::new(curve, 0., 1., &mut unpaid).unwrap()),
                    uv: vec![(0, &uv)],
                    lo: 0.,
                    hi: 1.,
                    ends: [v, v],
                    next: [Vec::new(), Vec::new()],
                    bx: Curve::enclose_over(curve, 0., 1.),
                    reach: 1e-5,
                    stated: 1e-5,
                    smooth: true,
                    stops: [false; 2],
                };
                let (a, b) = (bound(&p), bound(&q));
                for (u, w) in [(&a, &b), (&b, &a)] {
                    let pair = Pair {
                        surface: &surface,
                        edges: &[],
                        a: u,
                        b: w,
                        joint,
                        allowed: 2e-5,
                        same: 1e-5,
                        end: 4e-5,
                        slack: None,
                    };
                    assert_eq!(
                        departure::clear(&pair, &mut Budget::unlimited()).is_some(),
                        separate,
                        "{x0} {reverse} {middle} {end}"
                    );
                    assert!(departure::clear(&pair, &mut Budget::new(0)).is_none());
                    if !separate {
                        // Exercise the short-arm proof with a recorded
                        // accuracy below the actual return depth.
                        let restricted = Pair {
                            slack: Some(1e-9),
                            ..pair
                        };
                        assert!(departure::clear(&restricted, &mut Budget::unlimited()).is_none());
                    }
                }
            }
        }
    }
}

/// A slope across the search box is not a slope across a guaranteed
/// common interval. In the first two cases that interval has no length.
#[test]
fn gap_drift_needs_a_common_interval_and_a_direction() {
    let a = Ivl::new(-1., 1.);
    let b = Ivl::new(0., 2.);
    let c = Ivl::new(1.5, 5.);
    let d = Ivl::new(2., 6.);
    let e = Ivl::new(4., 7.);
    let slope = Ivl::new(0.25, 0.5);
    for s in [slope, -slope] {
        assert_eq!(drift([a, b], [c, e], s), 0.);
        assert_eq!(drift([a, b], [d, e], s), 0.);
        let lower = drift([a, b], [e, e], s);
        assert!(lower > 0.49 && lower <= 0.5);
    }
    assert_eq!(drift([a, b], [e, e], Ivl::new(-0.2, 0.3)), 0.);
    assert_eq!(drift([a, b], [e, e], Ivl::from(0.)), 0.);
}

#[test]
fn a_distant_opening_must_exceed_recorded_roundoff() {
    let mut draft = Draft::new();
    let v = draft
        .add_vertex(VertexRecord::new(Point3::new(0., 0., 0.)))
        .unwrap();
    let e = draft.add_edge_pending([v, v]).unwrap();
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let uv = Curve2::Line(Line2::new(Point2::new(0., 0.), Vec2::new(1., 0.)).unwrap());
    let origin = Point3::new(700000., 700000., 0.);
    let line = |s| Curve::Line(Line::new(origin, Vec3::new(1., s, 0.)).unwrap());
    let width = 1. / 4096.;
    let p = line(0.);
    for s in [0., 1e-7, -1e-7, 1.5e-6, -1.5e-6] {
        let q = line(s);
        let bound = |curve| Bound {
            id: e,
            curve,
            spans: Rc::new(Spans::new(curve, 0., width, &mut unpaid).unwrap()),
            uv: vec![(0, &uv)],
            lo: 0.,
            hi: width,
            ends: [v, v],
            next: [Vec::new(), Vec::new()],
            bx: Curve::enclose_over(curve, 0., width),
            reach: 1e-5,
            stated: 1e-5,
            smooth: true,
            stops: [false; 2],
        };
        let (one, two) = (bound(&p), bound(&q));
        for (a, b) in [(&one, &two), (&two, &one)] {
            let pair = Pair {
                surface: &surface,
                edges: &[],
                a,
                b,
                joint: START,
                allowed: 2e-5,
                same: 1e-5,
                end: 4e-5,
                slack: None,
            };
            let range = [0., width];
            assert_eq!(
                matches!(
                    pair.changes(a, b, range, range, true, &mut Budget::unlimited()),
                    Change::Opens
                ),
                s.abs() > 1e-6,
                "{s}"
            );
            assert!(!matches!(
                pair.changes(a, b, range, range, false, &mut Budget::unlimited()),
                Change::Opens
            ));
        }
    }
}

/// A regular bilinear strip S(u,h)=(u, h(1-u+u cos theta), hu sin theta), h=2v-1.
/// Two trims have h=0 and h linear from start to width. With start = -0.98 width
/// they cross exactly once at u=49/99. Near a half turn an endpoint gap nearly
/// disappears in the search plane, or that plane shows a spurious second crossing.
fn twisted_strip(theta: f64, start: f64, width: f64, mask: u8, split: bool) -> Brep {
    use scx_brep::{EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = |n: usize| KnotVector::new(n, [vec![0.; n + 1], vec![1.; n + 1]].concat()).unwrap();
    let (s, c) = fmath::sin_cos(theta);
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let net = Net::new(
        2,
        2,
        vec![[0., -1., 0.], [0., 1., 0.], [1., -c, -s], [1., c, s]],
    )
    .unwrap();
    let surface = Surface::Nurbs(NurbsSurface::new(k(1), k(1), net, None).unwrap().into());
    let uv = [(0., 0.), (1., 0.), (1., width), (0., start)];
    let at = |(u, h): (f64, f64)| Point3::new(u, h * (1. - u + u * c), h * u * s);
    let v = uv.map(|q| d.add_vertex(VertexRecord::new(at(q))).unwrap());
    let unit = Extent1d::new(0., 1.).unwrap();
    let mut uses = vec![];
    let mut long_edges = vec![];
    for i in 0..4 {
        let j = (i + 1) % 4;
        let long = i == 0 || i == 2;
        let reverse = i == 0 && mask & 1 != 0 || i == 2 && mask & 2 != 0;
        let (i, j) = if reverse { (j, i) } else { (i, j) };
        let a = at(uv[i]);
        let b = at(uv[j]);
        let h = at(((uv[i].0 + uv[j].0) * 0.5, (uv[i].1 + uv[j].1) * 0.5));
        let pole = h + (h - a.midpoint(b));
        let curve = if i.min(j) == 2 {
            // The lift is quadratic. Recover its middle pole from the midpoint.
            Curve::Nurbs(
                NurbsCurve::new(
                    k(2),
                    vec![a.to_array(), pole.to_array(), b.to_array()],
                    None,
                )
                .unwrap()
                .into(),
            )
        } else {
            Curve::Line(Line::new(a, b - a).unwrap())
        };
        let e = d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: unit,
                },
                [v[i], v[j]],
            ))
            .unwrap();
        let p = |(u, h): (f64, f64)| Point2::new(u, 0.5 + 0.5 * h);
        let pc = Curve2::Line(Line2::new(p(uv[i]), p(uv[j]) - p(uv[i])).unwrap());
        if long {
            long_edges.push(e);
        }
        uses.push(EdgeUse::new(
            e,
            if reverse {
                Sense::Reversed
            } else {
                Sense::Forward
            },
            UseGeom::Pcurve {
                curve: pc,
                interval: unit,
            },
        ));
    }
    d.add_face(FaceRecord::new(
        surface,
        [shell; 2],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    if split {
        for id in long_edges {
            d.split_edge(id, 0.25).unwrap();
        }
    }

    d.finish(&scx_brep::Document::default())
        .map_err(|e| e.cause)
        .unwrap()
        .0
}

#[test]
fn a_twisted_strip_cannot_hide_a_crossing_in_projection() {
    let doc = scx_brep::Document::default();
    let mut cx = scx_brep::op::PlainCx::new();
    for theta in [0., 1.56, 2.1, 2.6, 3., 3.05, -2.6, -3.] {
        for width in [1e-4, 2e-4, 1e-3, 2e-3] {
            for mask in 0..4 {
                for split in [false, true] {
                    let check = |start, cx: &mut scx_brep::op::PlainCx| {
                        let b = twisted_strip(theta, start, width, mask, split);
                        crate::check(&b, &mut cx.cx(&doc), crate::Scope::Full).unwrap()
                    };
                    let r = check(-0.98 * width, &mut cx);
                    assert!(
                        r.list
                            .iter()
                            .any(|f| matches!(f, Finding::LoopsCross { .. }))
                            || r.undecided
                                .iter()
                                .any(|f| matches!(f, Undecided::LoopsCross { .. })),
                        "missed crossing at {theta} {width} {mask} {split}"
                    );
                    if width >= 1e-3 {
                        let good = check(0.98 * width, &mut cx);
                        assert!(
                            good.is_proved(),
                            "valid strip at {theta} {width} {mask} {split}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn circles_cross_even_with_both_seams_just_beside_the_crossing() {
    let dir = |[x, y]: [f64; 2], d: f64| {
        let (s, c) = fmath::sin_cos(d / 5.0);
        [(x * c - y * s) / 5.0, (x * s + y * c) / 5.0]
    };
    for da in [-1e-2, -1e-3, -1e-4, 1e-4, 1e-3, 1e-2] {
        for db in [-1e-2, -1e-3, -1e-4, 1e-4, 1e-3, 1e-2] {
            let (found, open) = two_circles([
                ([0.0, 0.0], 5.0, dir([3.0, 4.0], da)),
                ([6.0, 0.0], 5.0, dir([-3.0, -4.0], db)),
            ]);
            assert!(found.len() == 2 && open.is_none(), "{da} {db} {found:?}");
        }
    }
}

#[test]
fn a_twisted_run_requires_measurable_departure_in_either_direction() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let mut draft = Draft::new();
    let v = draft.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
    let e = draft.add_edge_pending([v, v]).unwrap();
    let k = |n: usize| KnotVector::new(n, [vec![0.; n + 1], vec![1.; n + 1]].concat()).unwrap();
    for far in [0., 700000.] {
        for theta in [
            0f64,
            0.2,
            0.8,
            1.3,
            core::f64::consts::FRAC_PI_2,
            1.72,
            2.1,
            2.6,
            3.0,
        ] {
            let (s, c) = fmath::sin_cos(theta);
            let p = |x: f64, y: f64, z: f64| [x + far, y - far, z + far];
            let poles = vec![p(0., -1., 0.), p(0., 1., 0.), p(1., -c, -s), p(1., c, s)];
            let surface = Surface::Nurbs(
                NurbsSurface::new(k(1), k(1), Net::new(2, 2, poles).unwrap(), None)
                    .unwrap()
                    .into(),
            );

            // h in Bernstein form on this strip. A degree n-1 parameter
            // curve lifts exactly to degree n by multiplying h by u and 1-u.
            for value in [
                &[0., 0.][..],
                &[0., 1e-6],
                &[0., 1e-11],
                &[0.001, -0.003, 0.001],
            ] {
                for ra in [false, true] {
                    for rb in [false, true] {
                        let curve = |h: &[f64], rev: bool| {
                            let n = h.len();
                            let mut poles = Vec::new();
                            for i in 0..=n {
                                let a = i as f64 / n as f64;
                                let left = (1. - a) * h[i.min(n - 1)];
                                let right = a * h[i.saturating_sub(1)];
                                poles.push(p(a, left + c * right, s * right));
                            }
                            let mut params: Vec<_> = h
                                .iter()
                                .enumerate()
                                .map(|(i, &v)| [i as f64 / (n - 1) as f64, 0.5 + 0.5 * v])
                                .collect();
                            if rev {
                                poles.reverse();
                                params.reverse();
                            }
                            (
                                Curve::Nurbs(NurbsCurve::new(k(n), poles, None).unwrap().into()),
                                Curve2::Nurbs(
                                    NurbsCurve::new(k(n - 1), params, None).unwrap().into(),
                                ),
                            )
                        };
                        let (qa, ua) = curve(&[0., 0.], ra);
                        let (qb, ub) = curve(value, rb);
                        let bound = |curve, uv| Bound {
                            id: e,
                            curve,
                            spans: Rc::new(Spans::new(curve, 0., 1., &mut unpaid).unwrap()),
                            uv: vec![(0, uv)],
                            lo: 0.,
                            hi: 1.,
                            ends: [v, v],
                            next: [Vec::new(), Vec::new()],
                            bx: Curve::enclose_over(curve, 0., 1.),
                            reach: 1e-5,
                            stated: 1e-5,
                            smooth: true,
                            stops: [false; 2],
                        };
                        let (a, b) = (bound(&qa, &ua), bound(&qb, &ub));
                        for (aa, bb) in [(&a, &b), (&b, &a)] {
                            let pair = Pair {
                                surface: &surface,
                                edges: &[],
                                a: aa,
                                b: bb,
                                joint: FREE,
                                allowed: 2e-5,
                                same: 1e-5,
                                end: 2e-5,
                                slack: Some(2e-5),
                            };
                            let range = [0., 1.];
                            let paired = if ra == rb { range } else { [1., 0.] };

                            if value.len() == 3 {
                                // h changes sign twice. Neither crossing may be
                                // dropped just because of a spurious shallow dip.
                                let (hits, open) = pair
                                    .search(&(aa.whole(), bb.whole()), &mut Budget::new(1 << 24));
                                assert!(
                                    !hits.is_empty() || open.is_some(),
                                    "double crossing {theta} {far}"
                                );
                            } else {
                                let opens = matches!(
                                    pair.changes(
                                        aa,
                                        bb,
                                        range,
                                        paired,
                                        true,
                                        &mut Budget::unlimited()
                                    ),
                                    Change::Opens
                                );
                                if value[1] == 1e-6 {
                                    assert!(opens, "missed opening {theta} {far}");
                                } else if value[1] == 0. || far > 0. {
                                    // A displacement of 1e-11 at this translation does
                                    // not survive storage in the 3D control points.
                                    assert!(!opens, "spurious opening {theta} {far}");
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn slope_proves_drift_only_on_the_inner_common_run() {
    let a = [Ivl::new(-1., 1.), Ivl::new(0., 2.)];
    let b = [Ivl::new(3., 5.), Ivl::new(4., 6.)];
    // Both graphs cover [2,3]. Using the outer overlap [0,5] instead
    // would claim five times the guaranteed change.
    let by = drift(a, b, Ivl::new(-3., -2.));
    assert!(by > 1.99 && by <= 2.);
    assert_eq!(drift(a, b, Ivl::new(-1., 2.)), 0.);
    assert_eq!(drift(a, [Ivl::new(1.5, 3.); 2], Ivl::from(2.)), 0.);
}
/// Both arms have z = x² over [-0.01, 0.01]. One has y = 0, the
/// other y = x² - 1e-5. A height range for each separately exceeds
/// the allowance. The height difference at a common x vanishes.
#[test]
fn the_dip_follows_both_arms_on_a_curved_sheet() {
    let frame = Frame {
        o: Point3::ORIGIN,
        t: Vec3::X,
        n: Vec3::Y,
        up: Vec3::Z,
    };
    let curve = |m: f64, offset: f64| {
        let p = |x, z| [x, m * (z - 1e-5), z + offset];
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                vec![p(-0.01, 1e-4), p(0., -1e-4), p(0.01, 1e-4)],
                None,
            )
            .unwrap(),
        ))
    };
    let mut draft = Draft::new();
    let v = draft.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
    let e = draft.add_edge_pending([v, v]).unwrap();
    let bound = |curve| Bound {
        id: e,
        curve,
        spans: Rc::new(Spans::new(curve, 0., 1., &mut unpaid).unwrap()),
        uv: Vec::new(),
        lo: 0.,
        hi: 1.,
        ends: [v, v],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0., 1.),
        reach: 1e-5,
        stated: 1e-5,
        smooth: true,
        stops: [false; 2],
    };
    let first = curve(0., 0.);
    let second = curve(1., 0.);
    let raised = curve(1., 3e-5);
    for (other, sheet, clear) in [
        (&second, true, true),
        (&second, false, false),
        (&raised, true, false),
    ] {
        let a = bound(&first);
        let b = bound(other);
        for (u, v) in [(&a, &b), (&b, &a)] {
            let x = Graph::new(u, 0., 1., [false; 2], frame).unwrap();
            let y = Graph::new(v, 0., 1., [false; 2], frame).unwrap();
            let window = Window::new(&x, &y).unwrap();
            assert!((x.z - y.z).mag() > 2e-5);
            assert_eq!(
                matches!(
                    look(&window, &x, &y, 2e-5, 2e-5, [u, v], || sheet),
                    Look::Clear
                ),
                clear
            );
        }
    }
}

#[test]
fn the_sheet_proof_pays_for_the_knot_cells_it_reads() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let axis = |n: u32| {
        let knots = [0.]
            .into_iter()
            .chain((0..=n).map(f64::from))
            .chain([f64::from(n)]);
        KnotVector::new(1, knots.collect()).unwrap()
    };
    let poles = (0..=16)
        .flat_map(|x| (0..=8).map(move |y| [f64::from(x), f64::from(y), 0.]))
        .collect();
    let net = Net::new(17, 9, poles).unwrap();
    let surface = Surface::Nurbs(
        NurbsSurface::new(axis(16), axis(8), net, None)
            .unwrap()
            .into(),
    );
    let f = Frame {
        o: Point3::ORIGIN,
        t: Vec3::X,
        n: Vec3::Y,
        up: Vec3::Z,
    };
    // Read part of one cell, part of six, and the whole wall.
    for (x, y, work) in [(0.75, 0.5, 1), (2.5, 1.5, 6), (16., 8., 128)] {
        let uv = Extent2d::from_bounds(0.25, 0.25, x, y).unwrap();
        let mut short = Budget::new(work - 1);
        assert!(!one_sheet(&surface, uv, &f, &mut short));
        assert!(short.used() > short.limit());
        let mut exact = Budget::new(work);
        assert!(one_sheet(&surface, uv, &f, &mut exact));
        assert_eq!(exact.used(), work);
    }
}

/// The straight edge from (4, 5, 0) to (6, 5, 0) over [0, 1], of degree one in `n` spans, its poles
/// evenly spaced and its weights 1 and 1.1 in turn.
fn dense(n: usize) -> Curve {
    let at = |k: usize| k as f64 / n as f64;
    let knots = std::iter::once(0.0)
        .chain((0..=n).map(at))
        .chain([1.0])
        .collect();
    let points = (0..=n).map(|k| [4.0 + 2.0 * at(k), 5.0, 0.0]).collect();
    let weights = (0..=n)
        .map(|k| if k % 2 == 0 { 1.0 } else { 1.1 })
        .collect();
    let knots = KnotVector::new(1, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ))
}

/// A strip below y = 0 and a lid above it, 10 by 10, with a hole in the middle, one side of it `side` over
/// `[lo, hi]`.
fn strip_and_lid(side: &Curve, lo: f64, hi: f64) -> Brep {
    let (a, b) = (side.point(lo), side.point(hi));
    let mut d = Draft::new();
    let at = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [0.0, -1.0],
        [10.0, -1.0],
        [a.x, a.y],
        [b.x, b.y],
        [b.x, 7.0],
        [a.x, 7.0],
    ]
    .map(|[x, y]| Point3::new(x, y, 0.0));
    let v = at.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let mut edge = |i: usize, j: usize, of: Option<&Curve>| {
        let (curve, [lo, hi]) = match of {
            Some(c) => (c.clone(), [lo, hi]),
            None => (
                Curve::Line(Line::new(at[i], at[j] - at[i]).unwrap()),
                [0.0, 1.0],
            ),
        };
        let interval = Extent1d::new(lo, hi).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        let e = scx_brep::EdgeGeom::new(shape, [v[i], v[j]]);
        (d.add_edge(e).unwrap(), Sense::Forward)
    };
    let shared = edge(0, 1, None);
    let outline = vec![shared, edge(1, 2, None), edge(2, 3, None), edge(3, 0, None)];
    let hole = vec![
        edge(6, 7, Some(side)),
        edge(7, 8, None),
        edge(8, 9, None),
        edge(9, 6, None),
    ];
    // Round the hole the other way.
    let hole = hole.into_iter().rev();
    let hole = hole.map(|(e, _)| (e, Sense::Reversed)).collect();
    let strip = vec![
        edge(0, 4, None),
        edge(4, 5, None),
        edge(5, 1, None),
        (shared.0, Sense::Reversed),
    ];
    let doc = scx_brep::Document::default();
    let outside = scx_brep::ShellRecord::new(scx_brep::RegionId::OUTSIDE);
    let shell = d.add_shell(outside).unwrap();
    let plane = Surface::Plane(Plane::new(Placed::WORLD));
    for loops in [vec![strip], vec![outline, hole]] {
        let loops = d.exact_loops(&plane, &loops, &doc).unwrap();
        d.add_face(scx_brep::FaceRecord::new(
            plane.clone(),
            [shell, shell],
            loops,
        ))
        .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The side of a hole far from the strip is paid for a block at a time: a grant that ends with the uses before
/// it, or with any block, ends the check there. A trim of one span costs what a line does.
#[test]
fn a_dense_edge_of_a_face_beside_is_paid_for_by_the_block() {
    let ask = |b: &Brep, grant: u64, stop: &Stop| {
        let strip = b.faces().find(|f| f.uses().count() == 4).unwrap();
        let mut budget = Budget::new(grant);
        let told = loops_cross_beside(b, strip, &mut budget, stop);
        (told, budget.used())
    };
    let go = Stop::new();
    let work = |n: usize, [lo, hi]: [f64; 2]| {
        let b = strip_and_lid(&dense(n), lo, hi);
        let (told, used) = ask(&b, u64::MAX, &go);
        assert_eq!(told.unwrap(), (Vec::new(), Vec::new()));
        (b, used)
    };
    let (_, few) = work(1, [0.0, 1.0]);
    for n in [128, 10_000] {
        let (b, all) = work(n, [0.0, 1.0]);
        // Its knots, its spans and the nodes over them.
        let blocks = 2 * (n - 1).div_ceil(BLOCK) + n.div_ceil(BLOCK);
        assert_eq!(all, few + blocks as u64);
        for grant in (0..all).step_by(if n > 1000 { 7 } else { 1 }) {
            let (told, used) = ask(&b, grant, &go);
            assert!(matches!(told, Err(CheckError::Exhausted { .. })), "{grant}");
            // No block past the one refused. A pair's search keeps to its share, so to the grant.
            assert!(used == grant || used == grant + 1, "{grant}: {used}");
        }
        assert!(ask(&b, all, &go).0.is_ok());
        let stopped = Stop::new();
        stopped.set();
        let told = ask(&b, u64::MAX, &stopped);
        assert_eq!(told, (Err(CheckError::Cancelled), 0));
        // From knot to knot and inside a span.
        let at = |k: f64| (n as f64 / 2.0 + k) / n as f64;
        for trim in [[at(0.0), at(1.0)], [at(0.25), at(0.75)]] {
            assert_eq!(work(n, trim).1, few);
        }
    }
}

/// What is read of a curve of 10,000 spans is no more than was paid for before a grant ran out or a stop was
/// set, of its knots and of its spans, and nothing where the trim holds no knot.
#[test]
fn a_dense_edge_is_read_no_further_than_it_is_paid_for() {
    let curve = dense(10_000);
    // The knots and spans told of, the spans enclosed, and the blocks, up to the last block let through.
    let read = |blocks: usize, trim: [f64; 2]| {
        let (stop, mut told, mut paid) = (Stop::new(), 0, 0);
        let (mut knots, mut seen) = (0, 0);
        let mut pay = |n: usize| {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            assert!(0 < n && n <= BLOCK);
            told += n;
            paid += 1;
            if paid == blocks {
                stop.set();
            }
            Ok(())
        };
        let all = Spans::new(&curve, trim[0], trim[1], &mut pay).and_then(|s| {
            knots = s.count() - 1;
            if s.count() > 1 {
                let enclose = |a, b| {
                    seen += 1;
                    curve.enclose_jet_over(a, b)
                };
                s.tree(enclose, &mut pay)?;
            }
            Ok(())
        });
        (all, told, paid, knots + seen)
    };
    let (n, whole) = (10_000, [0.0, 1.0]);
    let (all, told, blocks, seen) = read(usize::MAX, whole);
    assert_eq!((all, told, seen), (Ok(()), 3 * n - 2, 2 * n - 1));
    for last in (1..blocks).step_by(5) {
        let (all, told, paid, seen) = read(last, whole);
        assert_eq!((all, paid), (Err(CheckError::Cancelled), last));
        assert!(seen <= told && told <= BLOCK * last);
    }
    let one = [0.5, 0.5001];
    assert_eq!(read(usize::MAX, one), (Ok(()), 0, 0, 0));
}

/// PF12533: how deep an arc crosses another circle of its plane is told at its ends and where the
/// centres' line meets it. Against 4000 points of the arc.
#[test]
fn an_arc_and_a_circle_a_hair_apart_cross_no_deeper_than_they_do() {
    let circle = |x: f64, r: f64, turn: f64, sense: Sense| {
        let x_axis = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let f = Placed::new(Point3::new(x, 0.0, 0.0), Vec3::Z, x_axis).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(r), sense).unwrap())
    };
    let allowed = 2e-5;
    let (mut told, mut left) = (0, 0);
    for r in [12.0, 1500.0, 5000.0] {
        for (d, dr) in [
            (1e-5, 0.0),
            (3e-5, 0.0),
            (1e-4, 0.0),
            (3e-5, 2.5e-5),
            (3e-5, -2.5e-5),
        ] {
            for (turn, sense) in [
                (0.0, Sense::Forward),
                (2.2, Sense::Forward),
                (0.7, Sense::Reversed),
            ] {
                let (a, b) = (
                    circle(d, r, turn, sense),
                    circle(0.0, r + dr, 0.0, Sense::Forward),
                );
                for i in 0..24 {
                    let lo = 0.37 * f64::from(i);
                    for sweep in [0.3, 1.9, 3.1, 4.4, TAU] {
                        let past = (0..=4000).map(|k| {
                            let p = a.point(lo + sweep * f64::from(k) / 4000.0);
                            fmath::hypot(p.x, p.y) - r - dr
                        });
                        let (least, most) = past
                            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, m), x| {
                                (l.min(x), m.max(x))
                            });
                        let depth = most.min(-least);
                        let got = crosses_no_deeper((&a, [lo, lo + sweep]), &b, allowed);
                        if got {
                            assert!(
                                depth <= allowed,
                                "r {r} d {d} dr {dr} from {lo} over {sweep}"
                            );
                            told += 1;
                        } else {
                            assert!(
                                depth > allowed - 1e-9,
                                "r {r} d {d} dr {dr} from {lo} over {sweep}"
                            );
                            left += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(told > 1000 && left > 1000, "{told} {left}");
}

/// PF12533's review: an arc 1e12 turns out. Taking the turns off lost the place where it stands farthest
/// out, 1e-4 past the circle it crosses.
#[test]
fn an_arc_far_out_along_its_parameter_is_left_to_the_search() {
    let circle = |x: f64, y: f64, r: f64| {
        let f = Placed::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let (sin, cos) = fmath::sin_cos(0.1);
    let (a, b) = (
        circle(5e4 * cos, 5e4 * sin, 1e5),
        circle(0.0, 0.0, 149_999.999_9),
    );
    let near = 0.099_853_933_811_428_46;
    for lo in [near, near + 3.0 * TAU, 6_283_185_307_456.146] {
        assert!(!crosses_no_deeper((&a, [lo, lo + 0.1]), &b, 2e-5), "{lo}");
    }
    // Clear of the farthest place it stays inside the circle: told near by, not asked far out.
    let told = [
        near + 0.1,
        near + 0.1 + 100.0 * TAU,
        near + 0.1 + 1e12 * TAU,
    ]
    .map(|lo| crosses_no_deeper((&a, [lo, lo + 0.1]), &b, 2e-5));
    assert_eq!(told, [true, true, false]);
}

#[test]
fn an_unanswered_optional_loop_proof_keeps_the_search_reserve() {
    for limit in [0, 1, 63, 64, 256, 1_000_000] {
        let mut budget = Budget::new(limit);
        let mut calls = 0;
        assert!(!attempt(&mut budget, |probe| {
            calls += 1;
            let todo = probe.remaining() + 1;
            probe.charge(todo).ok()
        }));
        assert_eq!(calls, usize::from(limit >= 64));
        assert_eq!(budget.used(), (limit / 64).min(1024));
        let rest = budget.remaining();
        assert!(budget.charge(rest).is_ok());
    }
}
