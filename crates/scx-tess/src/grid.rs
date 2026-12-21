// Written for solidcorex. Apache-2.0.
//! NURBS faces (research 72 §6.2 item 2, A9): a NURBS face, or a procedural face read through
//! its NURBS net, triangulated in its own `uv`, every triangle checked against a proved chord
//! bound, as the analytic faces' are ([`crate::curved`]).
//!
//! **The bound.** A triangle's corners lie on the surface, and its points are the affine
//! interpolation `L` of `S` at its `uv` corners. At weights `w` of the corners `p_i`, about
//! `p = sum w_i p_i`, Taylor's theorem with the remainder at points `xi_i` of the segments
//! `p p_i` gives `L(p) - S(p) = 1/2 sum w_i D²S(xi_i)[p_i - p, p_i - p]`, so with
//! `|D²S[d, d]| <= M |d|²` over the triangle's box,
//!
//! `|L(p) - S(p)| <= M/2 sum w_i |p_i - p|² <= M/2 R²`,
//!
//! `R` the radius of the triangle's smallest enclosing circle (`sum w_i |p_i - c|² - |p - c|²`
//! for its centre `c`, at most `R²`). Every point of the triangle is that close to a point of
//! the surface, and every point of the surface over it to a point of the triangle. `M` is
//! the largest eigenvalue of `[[|S_uu|, |S_uv|], [|S_uv|, |S_vv|]]` in the scaled `uv` the face
//! is triangulated in, each bounded over the triangle's `uv` box from the control points
//! ([`NurbsSurface::second_partials_most`]). A procedural face's net is within its bound
//! `delta` of the surface at the same `uv`, which adds `2 delta`: once for the corners, once
//! for the point.
//!
//! **Merged spans.** A net fitted or marched to a tolerance has many short spans joined at knots
//! where it is only C0 by its multiplicity and smooth but for the fit's own small jumps. Its
//! spans are merged first where that moves it by at most [`MERGE`] of the chord ([`coarse`]), and
//! every bound reads the merged net, `delta` holding its gap: the jumps of the partials at the
//! knots dropped, at the crossings of two such lines too, are in that gap, at each parameter.
//! A knot line where the surface bends by more stays, and is a crease.
//!
//! **Points.** Each knot span of the face's box gets a staggered lattice whose side is
//! [`SIDE`] of the equilateral side the span's `M` allows (`R = side / sqrt 3`), kept clear of
//! the boundary. A pole's line is cut at the same side. The edges' samples are short enough
//! in `uv` for a triangle on them to pass ([`step`]), so refinement, which adds the centroid of
//! each failing triangle, ends.
//!
//! A face whose second partials cannot be enclosed (weights not proved positive on a box a
//! sixteenth of its span) has no bound: [`crate::TessUnsupported::FaceKind`], as before.
//!
//! **Angle.** Under an angle bound `a` each box also encloses the normal's turning rate: with
//! `s_u`, `s_v` the scaled first partials, `G` their first fundamental form and `II` the
//! second, Weingarten's equations give `|dN|² = (II d)ᵀ G⁻¹ (II d)`, so `|dN| / |d| <= τ_W =
//! M / sqrt(lambda_min(G))`, `lambda_min` taken as a lower bound from the partials'
//! enclosures ([`least_stretch`]); or, each axis apart, `τ_A = hypot(r_u, r_v)` with
//! `r_u = (|L| |s_v| + |s_u| |M|) / |n|` (`v` alike), `n = s_u × s_v`, `L = N . s_uu`,
//! `M = N . s_uv`. `M` here reads `II`'s entries `|N . s_ij|` (PF1808), no more than the
//! `|s_ij|` the chord reads: a loft's uneven speed along a section adds to `s_uu` along the
//! face, which does not turn the normal. Both are proved
//! and neither is always the less, so `τ` is the smaller ([`bend_over`]). A triangle passes
//! when `τ` times its longest scaled side is at most `a`: along each side the normal turns at
//! most `a`. The lattice side is cut to `SIDE·a/τ`. On a procedural face with `delta > 0`
//! the turn is the net's, not the exact surface's. A merged net's first partials are within
//! known slopes of the face's, so its normals lean by a bounded `tilt`, charged at both ends of
//! a side. So are those of a periodic net's copies past its cut, whose end rows may be apart by
//! what its period was proved to.
//!
//! **Poles.** Where `det` vanishes along a side of the domain whose row of control points is
//! one point, the box's rate is the pole's own ([`pole_turn`]): the first partial along the
//! pole is `(v - v0)` times a mean of `s_uv`, so the normal is that mean crossed with `s_v`,
//! whose divisor stays away from zero. A box where neither rate is proved is quartered, and
//! a face with one left is refused (`FaceKind`). The corners on a pole take the surface's
//! limit normal along the triangle's way in ([`crate::curved`]).
//!
//! **Creases.** A knot line of multiplicity at least the degree is only C0: the normal may
//! jump across it, and neither bound reaches across. Each such line inside the box is kept
//! as triangle sides ([`Grid::constrain`]): the edges are sampled where their pcurves cross
//! it, and its stretches inside the face go in as constraint segments, so every triangle lies
//! on one side and its box holds that side's partials. A corner on a crease takes the normal
//! of its triangle's side. A crease the boundary crosses between samples (away from a pole)
//! is refused under an angle bound, and read as before under the chord alone.

use core::cell::OnceCell;
use core::convert::Infallible;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};
use std::sync::{Arc, Mutex, PoisonError};

use scx_brep::{Brep, Face, UseGeom};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, BoundSite, DecisionSite, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet2;
use scx_num::math::HALF_PI;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, sqrt};
use scx_nurbs_surface::{About, Boundary, Net, NurbsSurface, ParamAxis};
use scx_surface::{Procedural, Surface};

use crate::chart::{Chart, Warp};
use crate::curved::{
    CLEAR, Corners, Held, Points, ROW, SIDE, SLACK, clear_of, enclosing_squared, inside, leans,
    middle,
};
use crate::error::{TessError, TessRefusal};
use crate::sampled::Quality;
use crate::spec::{Ask, SpecAsk as _, TessSpec};
use reach::Memo;
use scx_nurbs::{Approach, Coarse, Moved};
use scx_tess_model::{FaceIndex, RefineCap};

/// How many times a span's box is quartered to prove its weights positive.
const DEPTH: u32 = 4;

/// A cell's width in lattice sides at its span's bound.
const CELL: f64 = 8.0;

/// The most cells one span is cut into each way.
const MAX_PARTS: usize = 64;

/// How near its largest value at a point a span's bound is brought ([`Grid::tight`]), as a
/// ratio of the lattice sides the two allow.
const TIGHT: f64 = 0.85;

/// The most boxes cut in two for that.
const SPLITS: usize = 48;

/// How many half octaves either way of an even lattice [`Grid::aspect_of`] tries: an
/// aspect of 64 at most.
const ASPECTS: i32 = 12;

/// The most cells one face's grid may hold.
const MAX_CELLS: usize = 1 << 20;

/// How many rows of spans, spread evenly, a face that could be cut past [`MAX_CELLS`] has
/// bounded first, to refuse it before the rest ([`Grid::cells_at_least`]).
const SAMPLED_ROWS: usize = 64;

/// How many times a pcurve's interval is halved while isolating its crossings of a crease:
/// a piece narrower than a millionth of it that still cannot be proved monotone is refused.
const ISOLATE_DEPTH: u32 = 20;

/// How near a crease, in parts of the box's span across it, a boundary point is moved onto
/// it: a pcurve's crossing bisected to its last bit lands within rounding of the line.
const SNAP: f64 = 1e-9;

/// The share of the chord bound a face's net may move, along each parameter, as its knot spans
/// are merged ([`coarse`]): it costs a cubic's spans little (they go as its fourth root) and
/// the chord's room little.
pub(crate) const MERGE: f64 = 1.0 / 128.0;

/// The most a merged net's normals may lean from the face's under an angle bound, radians.
const MAX_TILT: f64 = 0.05;

/// The most lattice points one face may be given: what a mesh's `u32` indices leave room for,
/// with the rest of the body beside it (as an edge's segments, [`crate::edge`]). The face's
/// own work is the budget's: a lattice past what the budget has left would run it out in the
/// triangulation, one unit a point, so it is not laid ([`Grid::lattice`]).
const MAX_POINTS: f64 = (u32::MAX / 4) as f64;

/// The fewest steps of the chord [`scale`] measures along each axis (its count since the
/// NURBS faces were first meshed).
const SCALE_STEPS: usize = 8;

/// A NURBS face's rules: the spec's bounds, the face's scale, its net's gap and the bounds
/// `M` over a grid of cells: each knot span of its box cut evenly to a few lattice sides.
#[derive(Clone, Debug)]
pub(crate) struct Grid {
    chord: f64,
    /// The resolution's zone.
    pub(crate) zone: f64,
    edge: Option<f64>,
    /// The spec's size field ([`TessSpec::size_field`]).
    ask: Ask,
    /// The turning bound, radians.
    angle: Option<f64>,
    /// The sag below which the turning bound does not bind ([`TessSpec::angle_floor`], the
    /// pin's `size::Turn::floor`), mm; 0 for none, and on a sampled grid, whose lattice lines
    /// read the floor themselves ([`crate::sampled::Lines`]).
    floor: f64,
    /// The bend under which a folded triangle is held ([`TessSpec::angle_floor`], mm; 0 for
    /// none): [`Grid::floor`] on a proved grid, the angle floor itself on a sampled one
    /// (PF4069).
    fold_floor: f64,
    /// The face's poles, read under an angle bound on a face that is its net ([`is_own_net`]).
    poles: Vec<Pole>,
    /// The net's C0 knot lines inside the box, which the triangulation keeps as edges.
    pub(crate) creases: Vec<Crease>,
    /// The per-axis scale of `uv` that makes it about isometric at the box's centre: every
    /// bound is read in it.
    pub(crate) scale: (f64, f64),
    /// The lattice's aspect in the scaled `uv` (PF1805): its side along `u` over its side
    /// along `v`, 1 for an even lattice ([`Grid::aspect_of`]).
    aspect: f64,
    /// The frame the face is triangulated in: the scale with `u` over `sqrt(aspect)` and `v`
    /// times it, so the lattice is even there. Lattice sides ([`Grid::side`]) are in it.
    pub(crate) mesh: (f64, f64),
    /// The face's `uv` box.
    lo: Point2,
    hi: Point2,
    /// The net's gap from the surface.
    delta: f64,
    /// The net every bound reads in place of the face's own, where its spans were merged
    /// ([`coarse`]), its near poles made poles ([`snap_poles`]) or it is read past its cut
    /// ([`unrolled`]); `delta` holds its move.
    read: Option<Box<NurbsSurface<3>>>,
    /// How far the net read's partials lie from the face's net's, in the scaled `uv`.
    apart: Apart,
    /// Where the net read is a merged one ([`coarse`]): its stretches merged, so a box reads
    /// only the moves of the stretches it meets ([`Grid::apart_over`]), not the largest.
    merged: Option<Box<Merged>>,
    /// The cells' cuts in `u` and `v`, ascending, from the box's edge to its edge.
    us: Vec<f64>,
    vs: Vec<f64>,
    /// Each cell's bounds in the scaled `uv`, `u` fastest: set when the grid is built, or,
    /// for a grid whose cells are bounded when asked ([`Cells::OnAsk`]), when first read
    /// ([`Grid::cell`]); `None` for a cell read with no bound (only on such a grid).
    m: Vec<OnceCell<Option<Bend>>>,
    /// Each cell's bounds met with its quarters' ([`Grid::fine`]), read when first asked, `u`
    /// fastest.
    fine: Vec<OnceCell<Bend>>,
    /// The net the quarters are read on where `read` is not set: the face's own.
    own: Option<Box<NurbsSurface<3>>>,
    /// The bounds are sampled, not proved ([`Grid::sampled`], a display mesh only): one cell
    /// of the bends read at sample points, and each triangle held by its sag measured at its
    /// middle and its sides' middles ([`crate::sampled::sag`]).
    sampled: bool,
    /// The longest a sampled grid's lattice side may be, in mm ([`crate::sampled::side_cap`],
    /// the pin's one size per face); `None` for a proved grid and a flat net. A cap on the
    /// lattice and the edges' steps only: no triangle is held to it.
    cap: Option<f64>,
    /// Where a sampled grid's lines were thinned to the lattice cap ([`crate::sampled::thin`]),
    /// that bound, named beside the refinement's own cap ([`Grid::refine_cap`]).
    thinned: Option<RefineCap>,
    /// The mode a sampled grid's sites are under (the plan's); `Prove` for a proved grid.
    mode: Proofs,
    /// A sampled grid's lattice lines along `u` and along `v`, each direction divided on its
    /// own by the sag in space ([`crate::sampled::Reads::divide`], the pin's `mesher::uv::divide`):
    /// its lattice is their crossings ([`Grid::lattice`]). `None` for a proved grid.
    lines: Option<Arc<Laid>>,
    /// While the grid is built ([`Grid::on`]), the reads of a pole's grown boxes, each span
    /// once a row ([`reach`], PF2626); `None` after, but kept by a grid whose cells are
    /// bounded when asked.
    reach: Memo,
    /// What a cell not yet bounded is bounded from ([`Cells::OnAsk`]); `None` once every cell
    /// is.
    asked: Option<Box<Asked>>,
}

/// Geometry-only reads and the last division of one sampled net.
/// Creases, edge bounds and final triangle tests are always re-evaluated.
#[derive(Clone, Debug)]
pub(crate) struct SampleGrid {
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    flat: bool,
    bends: crate::sampled::Bends,
    cuts: Option<crate::sampled::Spacing>,
    unbounded: bool,
    lines: Option<Arc<Laid>>,
    thinned: Option<RefineCap>,
}

/// A sampled lattice's lines ([`crate::sampled::Reads::divide`]) and the plane it is triangulated
/// in, each axis warped through its lines by their lengths ([`crate::chart::Warp`]).
#[derive(Clone, Debug)]
struct Laid {
    /// The lines along `u` and along `v`, each from the box's edge to its edge.
    lines: [Vec<f64>; 2],
    chart: Chart,
}

impl Laid {
    /// `lines` read by `reads` (each direction's), the chart warped through them, an
    /// interval of no length taking the even `scale` there. `None` where a direction's lines
    /// do not rise (a box of no area).
    fn of(
        reads: [&mut crate::sampled::Reads<'_>; 2],
        lines: [Vec<f64>; 2],
        scale: (f64, f64),
    ) -> Option<Self> {
        let [ru, rv] = reads;
        let [us, vs] = &lines;
        let wu = Warp::of(us.clone(), &ru.lengths(us), scale.0)?;
        let wv = Warp::of(vs.clone(), &rv.lengths(vs), scale.1)?;
        Some(Self {
            chart: Chart::Warped(Box::new([wu, wv])),
            lines,
        })
    }
}

/// When a proved grid's cells are bounded ([`Grid::of`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Cells {
    /// Every cell as the grid is built: a cell with no bound leaves the face with no grid.
    /// A face's mesh reads every cell.
    Eager,
    /// A cell when it is first read (PF2886): an edge's steps read only the cells along it,
    /// so sampling an edge of a large NURBS face bounds a strip of its cells, not all of
    /// them. The same bounds, bit for bit, as [`Cells::Eager`] for every cell read. Where an
    /// edge reads a cell with no bound ([`steps`] is `None`) it takes the grid bounded whole,
    /// as before; a cell never read is never bounded, so a face whose unread cells have no
    /// bound still gives its other edges their samples, where [`Cells::Eager`] gives it no
    /// grid. For edges only.
    OnAsk,
}

/// What [`Grid::cell`] bounds a cell from, as [`Grid::on`] would have.
#[derive(Clone, Debug)]
struct Asked {
    /// The knot spans' bounds, `v` fastest, `nv` to a column.
    spans: Vec<Bend>,
    nv: usize,
    /// How many cells each span is cut into, along `u` and along `v`.
    parts_u: Vec<usize>,
    parts_v: Vec<usize>,
    /// The span each column and each row of cells lies in.
    of_u: Vec<usize>,
    of_v: Vec<usize>,
}

/// The NURBS net of `surface` over the box, and its gap from the surface: a NURBS surface is
/// its own; a procedural one's where its net covers the box.
fn net_of(surface: &Surface, lo: Point2, hi: Point2) -> Option<(&NurbsSurface<3>, f64)> {
    match surface {
        Surface::Nurbs(n) => Some((n, 0.0)),
        Surface::Procedural(p) => {
            let b = Extent2d::from_corners(lo, hi)?;
            p.net_over(&b)
                .filter(|(_, d)| d.is_finite())
                .map(|(n, d)| (&**n, d))
        }
        _ => None,
    }
}

/// Whether `surface`'s points are exactly its net's: a NURBS surface, or a procedural one
/// whose definition evaluates as its net (a blend's placed net,
/// [`scx_surface::Procedural::exact_net`]). A pole of such a net is a pole of the face, so
/// its poles are read under an angle bound; a fitted net's are not the surface's.
fn is_own_net(surface: &Surface) -> bool {
    match surface {
        Surface::Nurbs(_) => true,
        Surface::Procedural(p) => p.exact_net().is_some(),
        _ => false,
    }
}

/// How far past a net's domain, in parts of its length, a face's box is past it only by the
/// rounding of its pcurves' enclosures.
const ROUNDING: f64 = 1e-9;

/// The most copies of a periodic net's domain a face's box may meet: a face runs at most once
/// round, from anywhere in one copy.
const MAX_COPIES: i32 = 3;

/// `net` over the copies of its domain the box `[lo, hi]` meets along each period, and how far
/// that is from it; `None` where the box is inside the domain, where the net is what it reads.
fn unrolled(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<Near> {
    let mut out: Option<Near> = None;
    for (axis, lo, hi) in [(ParamAxis::U, lo.x, hi.x), (ParamAxis::V, lo.y, hi.y)] {
        let Some(period) = net.period(axis) else {
            continue;
        };
        let start = net.knot_vector(axis).domain().min();
        let first = ((lo - start) / period + ROUNDING).floor();
        let last = ((hi - start) / period - ROUNDING).ceil() - 1.0;
        if !(first.abs() < 1e6 && last.abs() < 1e6) {
            continue;
        }
        let (first, last) = (first as i32, (last as i32).max(first as i32));
        if (first, last) == (0, 0) || last - first >= MAX_COPIES {
            continue;
        }
        let (from, gap, apart) = out
            .as_ref()
            .map_or((net, 0.0, Apart::ZERO), |n| (&n.net, n.gap, n.apart));
        if let Some(r) = from.repeated(axis, first..=last) {
            out = Some(Near {
                net: r.surface,
                gap: gap + r.gap,
                apart: apart.plus(Apart {
                    slopes: r.slopes,
                    twist: r.twist,
                }),
                runs: None,
            });
        }
    }
    out
}

/// A procedural surface's net over the copies of its domain the box meets, as [`unrolled`]
/// reads a NURBS face's (PF827), and its gap from the definition: the copies' gap from the
/// net plus the net's bound of its gap from the definition. Only where the definition has
/// the net's period along each direction the net has one: then the net and the definition
/// both repeat, and the bound at `uv` holds a period on. `None` otherwise, where the box is
/// inside the net's domain, and where the net's bound is not finite: the face is then
/// meshed as before.
fn unrolled_procedural(p: &Procedural, lo: Point2, hi: Point2) -> Option<Near> {
    let net = p.net();
    let d = p.domain();
    for (axis, own) in [(ParamAxis::U, d.u), (ParamAxis::V, d.v)] {
        if let Some(period) = net.period(axis)
            && own.period() != Some(period)
        {
            return None;
        }
    }
    let (_, bound) = p.net_over(&net.domain())?;
    if !bound.is_finite() {
        return None;
    }
    let r = unrolled(net, lo, hi)?;
    Some(Near {
        gap: r.gap + bound,
        ..r
    })
}

/// The face's `uv` box: the hull of its pcurves' enclosures.
fn face_box(face: Face<'_>) -> Option<(Point2, Point2)> {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for u in face.uses() {
        match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let (a, b) = (interval.min(), interval.max());
                let e = if a < b {
                    curve.enclose_over(a, b)
                } else {
                    let p = curve.point(a);
                    Point2::new(Ivl::new(p.x, p.x), Ivl::new(p.y, p.y))
                };
                lo = Point2::new(lo.x.min(e.x.lo), lo.y.min(e.y.lo));
                hi = Point2::new(hi.x.max(e.x.hi), hi.y.max(e.y.hi));
            }
            UseGeom::Point(p) => {
                lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
        }
    }
    (lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite())
        .then_some((lo, hi))
}

/// The box `[lo, hi]` inside the domain of `net`.
fn within(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<(Point2, Point2)> {
    let d = net.domain();
    let (dl, dh) = (d.min(), d.max());
    let lo = Point2::new(lo.x.max(dl.x), lo.y.max(dl.y));
    let hi = Point2::new(hi.x.min(dh.x), hi.y.min(dh.y));
    (lo.x <= hi.x && lo.y <= hi.y).then_some((lo, hi))
}

/// The upper bound of an interval vector's length.
fn norm(v: [Ivl; 3]) -> f64 {
    let s: f64 = v.iter().map(|c| c.mag() * c.mag()).sum();
    sqrt(s) * (1.0 + 4.0 * f64::EPSILON)
}

/// A box's bounds in the scaled `uv`: `m` on `|D²S[d, d]| / |d|²`, and `turn` on the rate
/// the unit normal turns, `|dN| / |d|` (infinite where no angle bound is asked), and `tilt` on
/// the angle between the normals of the net read and of the face's (0 where none is asked).
#[derive(Clone, Copy, Debug)]
struct Bend {
    m: f64,
    turn: f64,
    tilt: f64,
    /// Each axis apart: `|S_uu|`, `|S_uv|`, `|S_vv|` in the scaled `uv`, so `|D²S[d, d]| <=
    /// q_0 d_u² + 2 q_1 |d_u d_v| + q_2 d_v²` ([`Grid::sag`]).
    q: [f64; 3],
    /// Each axis apart: bounds on `|∂N/∂u|` and `|∂N/∂v|` in the scaled `uv`, so along a side
    /// `d` the normal turns at most `r_0 |d_u| + r_1 |d_v|` (infinite where no angle bound
    /// is asked).
    r: [f64; 2],
    /// About what `m` is somewhere in the box, so no smaller box's bound makes up for it: 0
    /// where that is not known.
    reached: f64,
}

impl Bend {
    const NONE: Self = Self {
        reached: 0.0,
        m: f64::INFINITY,
        turn: f64::INFINITY,
        tilt: f64::INFINITY,
        q: [f64::INFINITY; 3],
        r: [f64::INFINITY; 2],
    };
    const ZERO: Self = Self {
        reached: 0.0,
        m: 0.0,
        turn: 0.0,
        tilt: 0.0,
        q: [0.0; 3],
        r: [0.0; 2],
    };

    fn max(self, o: Self) -> Self {
        Self {
            m: self.m.max(o.m),
            turn: self.turn.max(o.turn),
            tilt: self.tilt.max(o.tilt),
            reached: self.reached.max(o.reached),
            q: pair(self.q, o.q, f64::max),
            r: pair(self.r, o.r, f64::max),
        }
    }

    /// The smaller of each, both bounding one box.
    fn min(self, o: Self) -> Self {
        Self {
            m: self.m.min(o.m),
            turn: self.turn.min(o.turn),
            tilt: self.tilt.min(o.tilt),
            reached: self.reached.min(o.reached),
            q: pair(self.q, o.q, f64::min),
            r: pair(self.r, o.r, f64::min),
        }
    }
}

/// A side of a NURBS face's box along which its net is one point, so the surface is (a
/// pole): `axis` the parameter constant along it, at `at`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Pole {
    axis: ParamAxis,
    at: f64,
}

impl Pole {
    /// The box `[lo, hi]` grown to reach the pole's line.
    fn reach(self, lo: Point2, hi: Point2) -> (Point2, Point2) {
        match self.axis {
            ParamAxis::U => (
                Point2::new(lo.x.min(self.at), lo.y),
                Point2::new(hi.x.max(self.at), hi.y),
            ),
            ParamAxis::V => (
                Point2::new(lo.x, lo.y.min(self.at)),
                Point2::new(hi.x, hi.y.max(self.at)),
            ),
        }
    }
}

/// The sides of the box `[lo, hi]` that lie on the domain's edge with the net's knots
/// clamped there, so the surface along each is its row of control points: the side, and
/// the [`Pole`] it would be.
fn sides(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Vec<(Boundary, Pole)> {
    let d = net.domain();
    let (dl, dh) = (d.min(), d.max());
    let clamped = |axis: ParamAxis| {
        let deg = net.degree(axis);
        let kv = net.knot_vector(axis);
        let mut b = kv.breakpoints();
        let first = b.next();
        let last = b.last();
        first.is_some_and(|(_, m)| m > deg) && last.is_some_and(|(_, m)| m > deg)
    };
    let mut out = Vec::new();
    for (axis, on) in [
        (
            ParamAxis::U,
            [
                (Boundary::UMin, lo.x, lo.x <= dl.x),
                (Boundary::UMax, hi.x, hi.x >= dh.x),
            ],
        ),
        (
            ParamAxis::V,
            [
                (Boundary::VMin, lo.y, lo.y <= dl.y),
                (Boundary::VMax, hi.y, hi.y >= dh.y),
            ],
        ),
    ] {
        if clamped(axis) {
            out.extend(
                on.into_iter()
                    .filter(|&(_, _, on)| on)
                    .map(|(side, at, _)| (side, Pole { axis, at })),
            );
        }
    }
    out
}

/// The control points of `side` (clamped, [`sides`]) as indices into the row-major net: row
/// `i` is the points at the `i`th `u`, so `UMin` is row 0 and `VMin` column 0.
fn side_indices(net: &NurbsSurface<3>, side: Boundary) -> impl Iterator<Item = usize> {
    let pts = net.points();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    let (start, step, count) = match side {
        Boundary::UMin => (0, 1, cols),
        Boundary::UMax => ((rows - 1) * cols, 1, cols),
        Boundary::VMin => (0, cols, rows),
        Boundary::VMax => (cols - 1, cols, rows),
    };
    (0..count).map(move |k| start + k * step)
}

/// The poles of `net` on the sides of the box `[lo, hi]`: a clamped side on the domain's
/// edge ([`sides`]) whose row of control points is one point, so the surface is that point
/// along the whole side and the first partial along it is zero.
fn poles_of(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Vec<Pole> {
    let pts = net.points().points();
    sides(net, lo, hi)
        .into_iter()
        .filter(|&(side, _)| {
            let mut it = side_indices(net, side).filter_map(|i| pts.get(i));
            let first = it.next();
            first.is_some_and(|f| it.all(|p| p == f))
        })
        .map(|(_, pole)| pole)
        .collect()
}

/// `net` with each side of the box `[lo, hi]` that is a pole to within `reach` but not
/// exactly ([`NurbsSurface::boundary_collapsed`]) made one: its control points moved onto
/// its first, and the bound `reach` on how far the surface moved; `None` when no side is
/// near a pole.
///
/// **Why.** Such a side is a pole the net's maker left spread by rounding (a fillet's
/// collapsed end at 1e-15 is the corpus's), and its first partial along it is not zero, so
/// neither [`pole_turn`] nor the crude rate bounds the normal's turn beside it. Each moved
/// point moves at most the side's certified diameter, at most `reach` (a corner on two such
/// sides goes to the later side's first point, still within that side's diameter); every
/// weight is positive, so each point of the surface is a convex combination of its control
/// points with the same coefficients before and after, and moves at most `reach` too. The
/// moved net's bounds are bounds on a surface within `reach` of the face's.
fn snap_poles(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    reach: f64,
) -> Option<NurbsSurface<3>> {
    let exact = poles_of(net, lo, hi);
    let near: Vec<Boundary> = sides(net, lo, hi)
        .into_iter()
        .filter(|(side, pole)| {
            !exact.contains(pole) && net.boundary_collapsed(*side, reach).unwrap_or(false)
        })
        .map(|(side, _)| side)
        .collect();
    if near.is_empty() {
        return None;
    }
    let old = net.points();
    let mut pts = old.points().to_vec();
    for side in near {
        let mut it = side_indices(net, side);
        let to = it.next().and_then(|i| old.points().get(i).copied())?;
        for i in it {
            if let Some(p) = pts.get_mut(i) {
                *p = to;
            }
        }
    }
    net.with_points(Net::new(old.nrows(), old.ncols(), pts).ok()?)
        .ok()
}

/// A bound on the rate the unit normal of `net` turns over the box `[lo, hi]` in the `uv`
/// scaled by `scale`, near the pole `pole`, whose box partials are `j`, and one on the angle
/// to the normal of a net whose partials are within `apart` and whose pole is the same; `None`
/// when the enclosures fail or the bounds' divisor is not proved positive.
///
/// **Why.** Say the pole is at `v = v0` (`u` alike, the roles swapped). The net is one point
/// along it, so `s_u(u, v0) = 0` and `s_u = (v - v0) h`, `h(u, v) = ∫₀¹ s_uv(u, v0 + t (v -
/// v0)) dt`: `n = s_u × s_v = (v - v0) n'` with `n' = h × s_v`, and `v - v0` has one sign over
/// the box, so the unit normal is `n' / |n'|`, one sign. `h` lies in the enclosure `H` of
/// `s_uv` over the box grown to the pole (a mean of it), `∂_u h` in that of `s_uuv` and `∂_v h`
/// in half that of `s_uvv` (`∫ t dt = 1/2`); so `|∂_u n'| <= |s_uuv| |s_v| + |H| |s_uv|`,
/// `|∂_v n'| <= |s_uvv| |s_v| / 2 + |H| |s_vv|`, and `|dN| / |d| <= |D n'| / |n'|`, `|n'|`
/// from below by `H × s_v`'s enclosure. The crude bound's `det` vanishes at the pole like
/// `(v - v0)²`; this one's divisor does not. The other net's normal is `n'` of its own `h`,
/// a mean of its `s_uv`, so within `apart.twist` of this one's, and its `s_v` ([`lean`]).
///
/// `own` is the box's own third-order partials where the caller has them: a box that already
/// reaches the pole is its own grown box, and they are read instead of enclosed again.
#[allow(
    clippy::too_many_arguments,
    reason = "one box's bound: its net, box, pole, scale, partials, turn and the reach memo"
)]
fn pole_turn(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    pole: Pole,
    scale: (f64, f64),
    j: &scx_num::jet::SurfaceJet<[Ivl; 3], 2>,
    own: Option<&Jet3>,
    apart: Apart,
    reach: &Memo,
) -> Option<(f64, [f64; 2], f64)> {
    let (glo, ghi) = pole.reach(lo, hi);
    let grown;
    let g = match own {
        Some(g) if (glo, ghi) == (lo, hi) => g,
        _ => {
            // While a grid is built its rows' spans are read once each (PF2626, [`reach`]).
            grown = reach.partials(net, glo, ghi, pole)?;
            &grown
        }
    };
    let (a, b) = scale;
    let times = |v: [Ivl; 3], k: f64| v.map(|c| c.times_point(k));
    let h = times(g.get(1, 1)?, 1.0 / (a * b));
    let (suuv, suvv) = (
        norm(g.get(2, 1)?) / (a * a * b),
        norm(g.get(1, 2)?) / (a * b * b),
    );
    let (su, sv) = (times(j.get(1, 0)?, 1.0 / a), times(j.get(0, 1)?, 1.0 / b));
    let (suu, suv, svv) = (
        norm(j.get(2, 0)?) / (a * a),
        norm(j.get(1, 1)?) / (a * b),
        norm(j.get(0, 2)?) / (b * b),
    );
    let nh = norm(h);
    let (n, dx, dy) = match pole.axis {
        // `s_u = (v - v0) h`.
        ParamAxis::V => (
            cross(h, sv),
            suuv * norm(sv) + nh * suv,
            0.5 * suvv * norm(sv) + nh * svv,
        ),
        // `s_v = (u - u0) h`: `n' = s_u × h`, `∂_u h` in half `s_uuv`'s, `∂_v h` in `s_uvv`'s.
        ParamAxis::U => (
            cross(su, h),
            suu * nh + norm(su) * 0.5 * suuv,
            suv * nh + norm(su) * suvv,
        ),
    };
    let det: f64 = n.iter().map(|c| c.mig() * c.mig()).sum();
    let t = hypot(dx, dy) / sqrt(det) * (1.0 + 16.0 * f64::EPSILON);
    let axes = [dx, dy].map(|d| d / sqrt(det) * (1.0 + 16.0 * f64::EPSILON));
    let [eu, ev] = apart.slopes;
    let tilt = if eu > 0.0 || ev > 0.0 {
        match pole.axis {
            ParamAxis::V => lean([nh, norm(sv)], [apart.twist, ev], det),
            ParamAxis::U => lean([norm(su), nh], [eu, apart.twist], det),
        }
    } else {
        0.0
    };
    (det > 0.0 && t.is_finite()).then_some((t, axes, tilt))
}

/// How far the direction of a cross product turns when its factors, at most `a` and `b` long,
/// move by at most `by`, its own length squared at least `det`. The product moves at most `c`, so its direction turns by
/// at most `asin(c / |a x b|)`, itself at most `pi/2` times its sine.
fn lean([a, b]: [f64; 2], by: [f64; 2], det: f64) -> f64 {
    let [ea, eb] = by;
    let c = ea * b + eb * a + ea * eb;
    HALF_PI * c / sqrt(det) * (1.0 + 16.0 * f64::EPSILON)
}

/// Interval third-order partials of a net over a box.
type Jet3 = scx_num::jet::SurfaceJet<[Ivl; 3], 3>;

/// The partials of `g` to the second order.
fn second_of(g: &Jet3) -> scx_num::jet::SurfaceJet<[Ivl; 3], 2> {
    scx_num::jet::SurfaceJet::from_fn(|i, j| g.get(i, j).unwrap_or_else(|| [Ivl::whole(); 3]))
}

/// The interval cross product.
fn cross(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// A lower bound on the least eigenvalue of the first fundamental form `G = [[E, F], [F, H]]`
/// of the first partials `su`, `sv` enclosed over a box, `det` a lower bound on `det G =
/// |su x sv|²`; 0 where none is proved. The larger of two: `det` over the largest eigenvalue's
/// upper bound (`lambda_min lambda_max = det G`), and the least eigenvalue's closed form
/// `(E + H)/2 - sqrt(((E - H)/2)² + F²)` read at the ends that make it least.
fn least_stretch(su: [Ivl; 3], sv: [Ivl; 3], det: f64) -> f64 {
    let lo2 = |v: [Ivl; 3]| v.iter().map(|c| c.mig() * c.mig()).sum::<f64>();
    let hi2 = |v: [Ivl; 3]| v.iter().map(|c| c.mag() * c.mag()).sum::<f64>();
    let (e, h) = ((lo2(su), hi2(su)), (lo2(sv), hi2(sv)));
    let f = (su[0] * sv[0] + su[1] * sv[1] + su[2] * sv[2]).mag();
    // The most `|E - H| / 2` and the root's radicand may be.
    let half = 0.5 * (e.1 - h.0).abs().max((h.1 - e.0).abs());
    let r = sqrt(half * half + f * f) * (1.0 + 8.0 * f64::EPSILON);
    let most = (0.5 * (e.1 + h.1) + r) * (1.0 + 8.0 * f64::EPSILON);
    let by_det = if most > 0.0 { det / most } else { 0.0 };
    // Each term rounded the safe way before the difference, which may cancel.
    let closed = 0.5 * (e.0 + h.0) * (1.0 - 8.0 * f64::EPSILON) - r;
    by_det.max(closed).max(0.0) * (1.0 - 8.0 * f64::EPSILON)
}

/// The bounds over the box `[lo, hi]` in the scaled `uv` (see [`Bend`]), or `None` where the
/// enclosure fails, or, with `turn` asked (given the net's [`Grid::apart`]), where the normal's
/// rate has no bound (the first partials may be parallel over the box).
///
/// **The turn.** In the scaled `uv` with first fundamental form `G = Jᵀ J`, `J = [s_u s_v]`,
/// and second `II`, `|II(d, d)| = |N . D²S[d, d]|`, so `II`, symmetric, has norm at most
/// `m` and at most the largest eigenvalue of `[[|L|, |M|], [|M|, |N|]]`, its entries' bounds
/// (PF1808). Weingarten's equations give `DN = -J G⁻¹ II`, so `|DN d|² = (II d)ᵀ G⁻¹ J ᵀ J
/// G⁻¹ (II d) = (II d)ᵀ G⁻¹ (II d) <= |II d|² / lambda_min(G)`: `|dN| / |d| <= m /
/// sqrt(lambda_min)`, `lambda_min` from below by [`least_stretch`]. (PF1784: the bound read
/// before, `m tr^(3/2) / det`, is never under this one: twice it at least on exact partials,
/// since `tr >= 2 sqrt(det)`, about 2.8 times on a nearly isometric `uv`, and over 1.9 times
/// on enclosures, where [`least_stretch`]'s `det / lambda_max` term is at least `det / (1.07
/// tr)`. Under the angle bound it set screw flanks' triangle counts, so it is dropped.)
///
/// **Each axis apart** (PF1782) the turn has a second proved bound, taken where it is less:
/// see the body.
fn bend_over(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    turn: Option<Apart>,
    poles: &[Pole],
    reach: &Memo,
) -> Option<Bend> {
    bend_of(
        net,
        &seconds_over(net, lo, hi, scale)?,
        scale,
        turn,
        poles,
        reach,
    )
}

/// The part of [`bend_over`] read from the second partials alone: the box clamped to the
/// domain, `m`, what `m` reaches and the axes' bounds. [`Grid::tight`] ranks its halvings by
/// `m`, so it reads this first and the turn only of the halves it keeps (SD12).
#[derive(Clone, Copy, Debug)]
struct Seconds {
    lo: Point2,
    hi: Point2,
    m: f64,
    reached: f64,
    q: [f64; 3],
}

/// The [`Seconds`] of `net` over the box `[lo, hi]` in the scaled `uv`, or `None` where they
/// cannot be enclosed or `m` is not finite (where [`bend_over`] is `None` too).
fn seconds_over(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
) -> Option<Seconds> {
    // A box past the domain by a pcurve's rounding is read at the domain's edge: the
    // partials there are the edge span's, continued.
    let d = net.domain();
    let (dl, dh) = (d.min(), d.max());
    let lo = Point2::new(lo.x.clamp(dl.x, dh.x), lo.y.clamp(dl.y, dh.y));
    let hi = Point2::new(hi.x.clamp(dl.x, dh.x), hi.y.clamp(dl.y, dh.y));
    let uv = [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)];
    let (a, b) = scale;
    // The largest eigenvalue of the form `[[uu, uv], [uv, vv]]` on `(|d_u|, |d_v|)`.
    let m_of = |[uu, uv, vv]: [f64; 3]| {
        let (uu, uv, vv) = (uu / (a * a), uv / (a * b), vv / (b * b));
        (0.5 * (uu + vv) + hypot(0.5 * (uu - vv), uv)) * (1.0 + 16.0 * f64::EPSILON)
    };
    let (m, reached, most) = if let Some([most, some]) = net.second_partials_most(uv) {
        (m_of(most), m_of(some), most)
    } else {
        let j = net.partials_over::<2>(uv, 0, About::Middle).ok()?;
        let most = [norm(j.get(2, 0)?), norm(j.get(1, 1)?), norm(j.get(0, 2)?)];
        (m_of(most), 0.0, most)
    };
    if !m.is_finite() {
        return None;
    }
    let up = 1.0 + 16.0 * f64::EPSILON;
    let q = [
        most[0] / (a * a) * up,
        most[1] / (a * b) * up,
        most[2] / (b * b) * up,
    ];
    Some(Seconds {
        lo,
        hi,
        m,
        reached,
        q,
    })
}

/// [`bend_over`] from the box's [`Seconds`].
fn bend_of(
    net: &NurbsSurface<3>,
    s: &Seconds,
    scale: (f64, f64),
    turn: Option<Apart>,
    poles: &[Pole],
    reach: &Memo,
) -> Option<Bend> {
    let Seconds {
        lo,
        hi,
        m,
        reached,
        q,
    } = *s;
    let uv = [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)];
    let (a, b) = scale;
    let up = 1.0 + 16.0 * f64::EPSILON;
    let [suu, suv, svv] = q;
    let Some(apart) = turn else {
        return Some(Bend {
            m,
            turn: f64::INFINITY,
            tilt: 0.0,
            reached,
            q,
            r: [f64::INFINITY; 2],
        });
    };
    // A box on a pole's line is its own grown box ([`pole_turn`]): its third-order partials
    // are enclosed once and its second-order ones read off them. They are the same bits as
    // its own second-order enclosure: an enclosure's partials of an order never read a higher
    // order's (`NurbsSurface::partials_over`, whose sums are chosen by the box, not the order).
    // Where the third order has no enclosure the pole's bound is left out, as it was, and the
    // second order is enclosed on its own (the same choice as before, not a retry).
    // perf: one enclosure a box on a pole's line, not two (SD146).
    let own = poles
        .iter()
        .any(|p| p.reach(lo, hi) == (lo, hi))
        .then(|| net.partials_over::<3>(uv, 0, About::Middle).ok())
        .flatten();
    let j = match &own {
        Some(g) => second_of(g),
        None => net.partials_over::<2>(uv, 0, About::Middle).ok()?,
    };
    let su = j.get(1, 0)?.map(|c| c.times_point(1.0 / a));
    let sv = j.get(0, 1)?.map(|c| c.times_point(1.0 / b));
    let n = cross(su, sv);
    let det: f64 = n.iter().map(|c| c.mig() * c.mig()).sum();
    let (nu, nv) = (norm(su), norm(sv));
    let least = least_stretch(su, sv, det);
    // The second fundamental form's entries `N . s_ij` (PF1808): only the second partials'
    // part along the normal turns it; the part along the face (a parameter's uneven speed,
    // a loft's) does not. `|N . s_ij| <= |n . s_ij| / |n|`, and at most `|s_ij|`.
    let [luu, luv, lvv] = if det > 0.0 {
        let root = sqrt(det);
        let along_n = |(p, q): (usize, usize), w: f64, most: f64| {
            j.get(p, q).map_or(most, |s| {
                let s = s.map(|c| c.times_point(w));
                let d = n[0] * s[0] + n[1] * s[1] + n[2] * s[2];
                (d.mag() / root * up).min(most)
            })
        };
        [
            along_n((2, 0), 1.0 / (a * a), suu),
            along_n((1, 1), 1.0 / (a * b), suv),
            along_n((0, 2), 1.0 / (b * b), svv),
        ]
    } else {
        [suu, suv, svv]
    };
    // The largest eigenvalue of `[[luu, luv], [luv, lvv]]`, at most `m`.
    let m2 = ((0.5 * (luu + lvv) + hypot(0.5 * (luu - lvv), luv)) * up).min(m);
    let t = m2 / sqrt(least) * (1.0 + 16.0 * f64::EPSILON);
    // Along each axis alone (PF1782): `∂N/∂u` is `∂n/∂u` less its part along `N`, over `|n|`,
    // and `∂n/∂u = s_uu × s_v + s_u × s_uv` (`v` alike). Of `s_uu × s_v` only `L N × s_v`
    // (`L = N . s_uu`) is off `N`, and of `s_u × s_uv` only `M s_u × N` (`M = N . s_uv`), so
    // `|∂N/∂u| <= r_u = (|L| |s_v| + |s_u| |M|) / |n|` (PF1808; `|s_ij|` before). Along a side
    // `d` the normal turns at most `r_u |d_u| + r_v |d_v| <= hypot(r_u, r_v) |d|`. On a face bent one way (a lofted tube's rounded corner) that is
    // under Weingarten's rate, which charges the largest second partial to every direction;
    // on a face bent both ways about evenly (a screw flank) Weingarten's is the less. Both
    // bound the turn, so the smaller is taken. (PF1784: `m tr^(3/2) / det`, read before, is
    // dropped: it is never under `m / sqrt(lambda_min)`, see above.)
    // Each axis: the same, and Weingarten's along it, `|DN e_u| <= |II e_u| / sqrt(lambda_min)
    // <= hypot(|L|, |M|) / sqrt(lambda_min)` (`v` alike); the less of the two.
    let mut r = [f64::INFINITY; 2];
    if det > 0.0 {
        let root = sqrt(det);
        r = [
            (luu * nv + nu * luv) / root * up,
            (luv * nv + nu * lvv) / root * up,
        ];
    }
    if least > 0.0 {
        let root = sqrt(least);
        r = [
            r[0].min(hypot(luu, luv) / root * up),
            r[1].min(hypot(luv, lvv) / root * up),
        ];
    }
    let along = if det > 0.0 {
        let root = sqrt(det);
        hypot(luu * nv + nu * luv, luv * nv + nu * lvv) / root * up
    } else {
        f64::INFINITY
    };
    let mut turn = if least > 0.0 && t.is_finite() {
        t.min(along)
    } else {
        f64::INFINITY
    };
    // Near a pole the crude rate grows without bound: the pole's own, where it is less.
    let [eu, ev] = apart.slopes;
    let mut tilt = if eu > 0.0 || ev > 0.0 {
        lean([nu, nv], [eu, ev], det)
    } else {
        0.0
    };
    for &p in poles {
        if let Some((t, axes, l)) = pole_turn(net, lo, hi, p, scale, &j, own.as_ref(), apart, reach)
        {
            turn = turn.min(t);
            r = [r[0].min(axes[0]), r[1].min(axes[1])];
            tilt = tilt.min(l);
        }
    }
    (turn.is_finite() && tilt < MAX_TILT).then_some(Bend {
        m,
        turn,
        tilt,
        q,
        r,
        reached,
    })
}

/// `f` of `a` and `b` element by element.
fn pair<const N: usize>(a: [f64; N], b: [f64; N], f: fn(f64, f64) -> f64) -> [f64; N] {
    let mut out = a;
    for (o, &y) in out.iter_mut().zip(&b) {
        *o = f(*o, y);
    }
    out
}

/// The four quarters of the box `[u0, u1] x [v0, v1]`.
fn quarters(u0: f64, u1: f64, v0: f64, v1: f64) -> impl Iterator<Item = (Point2, Point2)> {
    let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    [(u0, um), (um, u1)].into_iter().flat_map(move |(a, b)| {
        [(v0, vm), (vm, v1)]
            .into_iter()
            .map(move |(c, d)| (Point2::new(a, c), Point2::new(b, d)))
    })
}

/// A grid's triangle bounds on its face's surface ([`Grid::on_face`]), with the bounds of the
/// triangles' own boxes read so far.
///
/// The refinement asks a box's bound again and again (a cell's two triangles share one, and a
/// triangle is asked again after its neighbour is split): 163 asks of 69 boxes on a round
/// closed at both ends (PF2587). On one face the bound is a function of the box alone: its
/// net is the grid's `read` or the surface's own over the box ([`net_of`]), and the scale,
/// angle bound and poles are the grid's. So it is kept by the box's bits. The surface and
/// grid are borrowed for the memo's whole life, so it never outlives them or sees another
/// face's; it is never keyed by a net's address (a net read anew can reuse a freed one's).
pub(crate) struct OnFace<'g> {
    grid: &'g Grid,
    surface: &'g Surface,
    boxes: Mutex<HashMap<[u64; 4], Option<Bend>, crate::memo::WordState>>,
    /// A sampled grid's inner sides' readings ([`crate::sampled::sag_read`]).
    sides: crate::sampled::Sides,
    /// A sampled grid's jets, each direction's basis read once per parameter.
    jets: Option<crate::sampled::Jets<'g>>,
    /// Where along each inner side a sampled grid's triangles are read, by the side middle's
    /// bound site ([`Grid::side_reads`]).
    side_at: &'static [f64],
}

impl OnFace<'_> {
    /// The bound on triangle `t`'s distance from the surface, or `None` when it fails a test
    /// and needs a point inside.
    pub(crate) fn bound(&self, t: &Corners) -> Option<Held> {
        self.grid
            .bound_in(
                self.surface,
                t,
                &self.boxes,
                &self.sides,
                self.jets.as_ref(),
                self.side_at,
            )
            .ok()
    }

    /// The sag a sampled grid shows on triangle `t`, measured as its bound measures it
    /// ([`crate::sampled::sag_read`], over [`crate::sampled::SEEN`]), whether it holds the
    /// chord or not: a capped face's triangles left failing ([`crate::curved::Capping`]).
    /// `None` where the surface does not evaluate there.
    pub(crate) fn measured(&self, t: &Corners) -> Option<f64> {
        let sag = crate::sampled::sag_read(
            self.surface,
            t,
            None,
            Some(&self.sides),
            self.jets.as_ref(),
            self.side_at,
        )?;
        Some((sag.shown / crate::sampled::SEEN).max(sag.edge))
    }
}

/// A box `[lo, hi]` and its bounds.
type Part = (Point2, Point2, Bend);

/// A box's two halves, each with its [`Seconds`].
type Halves = [(Point2, Point2, Seconds); 2];

/// A triangle in the scaled `uv`: its smallest enclosing circle's squared radius, its sides'
/// absolute `(du, dv)`, and its box's widths, each bounded above, rounding included
/// ([`Grid::shape`]; PF2917).
struct Shape {
    r2: f64,
    sides: [(f64, f64); 3],
    widths: (f64, f64),
}

/// The largest bounds over `parts`.
fn largest(parts: &[Part]) -> Bend {
    parts.iter().fold(Bend::ZERO, |m, p| m.max(p.2))
}

/// How many cells a span `w` wide (in the mesh frame) is cut into at the lattice side
/// `side`: about [`CELL`] sides a cell, one at least, [`MAX_PARTS`] at most. No fewer at a
/// smaller side.
fn parts_of(w: f64, side: f64) -> usize {
    let n = (w / (CELL * side)).ceil();
    if n.is_finite() && n >= 1.0 {
        (n as usize).min(MAX_PARTS)
    } else {
        1
    }
}

/// A knot line of the net strictly inside the face's box where the surface is only C0 (its
/// multiplicity at least the degree): the line `axis = at`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Crease {
    axis: ParamAxis,
    at: f64,
}

impl Crease {
    /// A point's coordinate across the line (along its axis).
    fn across(self, p: Point2) -> f64 {
        match self.axis {
            ParamAxis::U => p.x,
            ParamAxis::V => p.y,
        }
    }

    /// A point's coordinate along the line.
    fn along(self, p: Point2) -> f64 {
        match self.axis {
            ParamAxis::U => p.y,
            ParamAxis::V => p.x,
        }
    }

    /// The point on the line at `along`.
    fn point(self, along: f64) -> Point2 {
        match self.axis {
            ParamAxis::U => Point2::new(self.at, along),
            ParamAxis::V => Point2::new(along, self.at),
        }
    }
}

/// The creases' places across their lines, by axis, sorted (PF914): [`Grid::past`]'s question,
/// whether one lies between a point and a crease, asked by a search, not a scan of every crease
/// for every point of the face and every crease.
struct CreaseIndex {
    u: Vec<f64>,
    v: Vec<f64>,
}

impl CreaseIndex {
    fn of(creases: &[Crease]) -> Self {
        let sorted = |axis: ParamAxis| {
            // A NaN place is between no two points (the test's product is NaN): left out.
            let mut at: Vec<f64> = creases
                .iter()
                .filter(|d| d.axis == axis && !d.at.is_nan())
                .map(|d| d.at)
                .collect();
            at.sort_unstable_by(f64::total_cmp);
            at
        };
        Self {
            u: sorted(ParamAxis::U),
            v: sorted(ParamAxis::V),
        }
    }

    /// Whether `between` holds for a place of `c`'s axis: the answer asking each gives, where
    /// `between(d)` is `d != c.at && (d - x) * (d - c.at) <= 0.0`. Inside
    /// `[min(x, c.at), max(x, c.at)]` it holds for every place but `c.at` itself. Outside, only
    /// where the product underflows to zero; it grows away from the interval on each side, so
    /// the nearest place outside on each side is the only one to ask.
    fn any(&self, c: Crease, x: f64, between: impl Fn(f64) -> bool) -> bool {
        let at = match c.axis {
            ParamAxis::U => &self.u,
            ParamAxis::V => &self.v,
        };
        if x.is_nan() || c.at.is_nan() {
            return at.iter().any(|&d| between(d));
        }
        let (lo, hi) = (x.min(c.at), x.max(c.at));
        let i0 = at.partition_point(|&d| d < lo);
        let i1 = at.partition_point(|&d| d <= hi);
        let inside = at.get(i0..i1).unwrap_or(&[]);
        let held = |d: Option<&f64>| d.is_some_and(|&d| between(d));
        inside.first().is_some_and(|&d| d != c.at)
            || inside.last().is_some_and(|&d| d != c.at)
            || i0.checked_sub(1).is_some_and(|i| held(at.get(i)))
            || held(at.get(i1))
    }
}

/// The C0 knot lines of `net` strictly inside the box `(lo, hi)` that stay creases, `u` lines
/// first, and what the others charge (row PF1817).
///
/// A knot line of multiplicity at least the degree is C0 by its knots, but the surface itself
/// may still be C1 across it: a net of rational arcs joined at double knots (a screw flank's
/// sections) is C0 only as a homogeneous net. Where the jump `J` of the partial across the line
/// is proved small ([`kink`]), the line is no crease: a triangle across it sees the surface as a
/// C1 one plus a hinge of slope jump `J`, whose affine interpolation errs by at most `J w / 4`
/// over a width `w` across the line (the hinge is convex along each segment, and `t (w - t) / w`
/// is at most `w / 4`). The lines' charges, summed at the box's width, go to the gap, and their
/// jumps to the partials' slopes (`apart`), whose tilt the angle bound charges. Where one line
/// cannot be bounded, or the sum would pass `budget` ([`MERGE`] of the chord, the share a merged
/// net may move, [`coarse`]; `None` waives none), every line stays a crease, as before.
fn creases_of(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    budget: Option<f64>,
) -> (Vec<Crease>, f64, Apart) {
    let mut lines = Vec::new();
    for (axis, a, b) in [(ParamAxis::U, lo.x, hi.x), (ParamAxis::V, lo.y, hi.y)] {
        let degree = net.degree(axis);
        lines.extend(
            net.knot_vector(axis)
                .breakpoints()
                .filter(|&(k, mult)| k > a && k < b && mult >= degree)
                .map(|(at, mult)| {
                    let jump = (budget.is_some() && mult == degree)
                        .then(|| kink(net, axis, at))
                        .flatten();
                    (Crease { axis, at }, jump)
                }),
        );
    }
    // A triangle may cross every line in the box: the hinges' errors and jumps add.
    let mut gap = Ivl::from(0.0);
    let (mut su, mut sv) = (Ivl::from(0.0), Ivl::from(0.0));
    for (crease, jump) in &lines {
        let Some(j) = jump else {
            return (
                lines.into_iter().map(|(c, _)| c).collect(),
                0.0,
                Apart::ZERO,
            );
        };
        let (slope, width) = match crease.axis {
            ParamAxis::U => (&mut su, hi.x - lo.x),
            ParamAxis::V => (&mut sv, hi.y - lo.y),
        };
        gap = gap + Ivl::from(*j) * Ivl::from(width) / Ivl::from(4.0);
        *slope = *slope + Ivl::from(*j);
    }
    if lines.is_empty() || !budget.is_some_and(|b| gap.hi <= b) {
        return (
            lines.into_iter().map(|(c, _)| c).collect(),
            0.0,
            Apart::ZERO,
        );
    }
    let apart = Apart {
        slopes: [su.hi, sv.hi],
        // The mixed partial jumps across the lines too, unbounded here, as a merged net's.
        twist: f64::INFINITY,
    };
    (Vec::new(), gap.hi, apart)
}

/// Of `creases`, the C0 knot lines of `net` in the box `(lo, hi)` ([`creases_of`]), those a
/// sampled grid keeps (row PF4450, the pin's route): the lines where the surface folds, its
/// normal turning by more than `angle` (the display's turning bound) across the line at a
/// sample point, and the lines where it is not even continuous (multiplicity above the
/// degree). A line the surface is smooth across, a C0 knot line only by its knots, is no
/// crease: its hinge is in the sag measured, as every other triangle's. The pin's display
/// mesher (`solidcore-tess` `mesher/`) has no crease pass at all. With no turning bound (the
/// chord alone) there is no display angle to tell a fold by, and every line stays as before:
/// a fold the sag measured at triangle middles misses (a bumped top's valley 0.0005447 off at
/// chord 0.0005 with its line dropped) keeps its crease.
///
/// The sample points along a line are the other direction's knots in the box and the middles
/// of its spans there; at each the normals from either side of the line are the one-sided
/// partials' (`Approach::Below`, `Approach::Above` across it). A sample point where either
/// normal is degenerate (a pole) is passed over; a line with no readable sample point stays.
///
/// perf: one pair of first-order jets per sample point and line, stopping at the first fold
/// (flange face 11: 1,391 lines of which none folds).
fn folds(
    net: &NurbsSurface<3>,
    creases: Vec<Crease>,
    lo: Point2,
    hi: Point2,
    angle: Option<f64>,
) -> Vec<Crease> {
    let Some(angle) = angle else {
        return creases;
    };
    creases
        .into_iter()
        .filter(|c| {
            let (across, (a, b)) = match c.axis {
                ParamAxis::U => (ParamAxis::U, (lo.y, hi.y)),
                ParamAxis::V => (ParamAxis::V, (lo.x, hi.x)),
            };
            let along = match across {
                ParamAxis::U => ParamAxis::V,
                ParamAxis::V => ParamAxis::U,
            };
            let mult = net
                .knot_vector(across)
                .breakpoints_from(c.at)
                .next()
                .filter(|&(k, _)| k == c.at)
                .map_or(0, |(_, m)| m);
            if mult > net.degree(across) {
                return true;
            }
            let mut knots: Vec<f64> = core::iter::once(a)
                .chain(
                    net.knot_vector(along)
                        .breakpoints_from(a)
                        .map(|(k, _)| k)
                        .take_while(|&k| k < b)
                        .filter(|&k| k > a),
                )
                .chain(core::iter::once(b))
                .collect();
            knots.dedup();
            let middles = knots.windows(2).filter_map(|w| match *w {
                [x, y] => Some(0.5 * (x + y)),
                _ => None,
            });
            let points: Vec<f64> = knots.iter().copied().chain(middles).collect();
            let mut read = false;
            for t in points {
                let side_along = if t >= b {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let normal = |side: Approach| -> Option<[f64; 3]> {
                    let (uv, sides) = match across {
                        ParamAxis::U => ([c.at, t], [side, side_along]),
                        ParamAxis::V => ([t, c.at], [side_along, side]),
                    };
                    let jet = net.jet::<1>(uv, sides).ok()?;
                    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
                    let n = [
                        su[1] * sv[2] - su[2] * sv[1],
                        su[2] * sv[0] - su[0] * sv[2],
                        su[0] * sv[1] - su[1] * sv[0],
                    ];
                    (hypot(hypot(n[0], n[1]), n[2]) > 0.0).then_some(n)
                };
                let (Some(l), Some(r)) = (normal(Approach::Below), normal(Approach::Above)) else {
                    continue;
                };
                read = true;
                let cross = [
                    l[1] * r[2] - l[2] * r[1],
                    l[2] * r[0] - l[0] * r[2],
                    l[0] * r[1] - l[1] * r[0],
                ];
                let dot = l[0] * r[0] + l[1] * r[1] + l[2] * r[2];
                if scx_num::fmath::atan2(hypot(hypot(cross[0], cross[1]), cross[2]), dot) > angle {
                    return true;
                }
            }
            !read
        })
        .collect()
}

/// An upper bound on the jump of `net`'s partial along `axis` across its knot line `axis = at`
/// (multiplicity the degree `p`, so its middle row `i` of control points is on the surface),
/// or `None` where it cannot be bounded (a weight not positive).
///
/// The homogeneous partial from each side has the rows `p (Pw[i] - Pw[i-1]) / dl` and
/// `p (Pw[i+1] - Pw[i]) / dr` (`dl`, `dr` the spans either side), so its jump along the line
/// is `D = sum N_j d_j`, `d_j` their difference in row `j`. The rational partial's jump is
/// `(D_xyz - S D_w) / W`. With `e_j = d_j,xyz - d_j,w P[i][j]` and `mu_j = d_j,w / w[i][j]`,
/// `D_xyz - S D_w = sum N_j e_j + sum N_j w[i][j] (mu_j - mu) (P[i][j] - S)` for any constant
/// `mu` (the `mu` terms sum to `mu (A - S W) = 0`), and `S` lies in the hull of row `i`:
/// `|jump| <= max_j |e_j| / w[i][j] + max_j |mu_j - mu| diam(row i)`, in outward-rounded
/// interval arithmetic. A polynomial net has `w = 1`, `d_j,w = 0`.
fn kink(net: &NurbsSurface<3>, axis: ParamAxis, at: f64) -> Option<f64> {
    let p = net.degree(axis);
    let knots = net.knot_vector(axis).knots();
    // The first knot equal to `at`: the vector is sorted, so found by halving (PF2627: a coil's
    // 32,700 knots were scanned once per C0 line).
    let first = knots.partition_point(|&k| k < at);
    if knots.get(first) != Some(&at) {
        return None;
    }
    let i = first.checked_sub(1)?;
    let dl = at - *knots.get(i)?;
    let dr = *knots.get(i + p + 1)? - at;
    if dl.is_nan() || dr.is_nan() || dl <= 0.0 || dr <= 0.0 {
        return None;
    }
    let points = net.points();
    let weights = net.weights();
    let along = match axis {
        ParamAxis::U => points.ncols(),
        ParamAxis::V => points.nrows(),
    };
    let at_ij = |across: usize, j: usize| match axis {
        ParamAxis::U => (across, j),
        ParamAxis::V => (j, across),
    };
    // (homogeneous point, weight, point) of control `across` in row `j`
    let control = |across: usize, j: usize| -> Option<([Ivl; 3], Ivl, [f64; 3])> {
        let (r, c) = at_ij(across, j);
        let pt = *points.get(r, c)?;
        let w = match weights {
            Some(w) => *w.get(r, c)?,
            None => 1.0,
        };
        if w.is_nan() || w <= 0.0 {
            return None;
        }
        let wi = Ivl::from(w);
        Some((pt.map(|x| Ivl::from(x) * wi), wi, pt))
    };
    let (cl, cr) = (
        Ivl::from(p as f64) / Ivl::from(dl),
        Ivl::from(p as f64) / Ivl::from(dr),
    );
    let mut e_most = 0.0_f64;
    let mut mus = Vec::with_capacity(along);
    let (mut lo_pt, mut hi_pt) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for j in 0..along {
        let (a, wa, _) = control(i.checked_sub(1)?, j)?;
        let (m, wm, pm) = control(i, j)?;
        let (b, wb, _) = control(i + 1, j)?;
        let d_w = cr * (wb - wm) - cl * (wm - wa);
        let mut e2 = 0.0_f64;
        for (((((a, m), b), p), low), high) in a
            .iter()
            .zip(&m)
            .zip(&b)
            .zip(&pm)
            .zip(&mut lo_pt)
            .zip(&mut hi_pt)
        {
            let d = cr * (*b - *m) - cl * (*m - *a);
            let e = d - d_w * Ivl::from(*p);
            let mag = e.lo.abs().max(e.hi.abs());
            e2 += mag * mag;
            *low = low.min(*p);
            *high = high.max(*p);
        }
        let e = (Ivl::from(sqrt(e2)) * Ivl::from(1.0 + 4.0 * f64::EPSILON) / wm).hi;
        e_most = e_most.max(e);
        mus.push(d_w / wm);
    }
    let mu_lo = mus.iter().map(|m| m.lo).fold(f64::INFINITY, f64::min);
    let mu_hi = mus.iter().map(|m| m.hi).fold(f64::NEG_INFINITY, f64::max);
    let spread = (Ivl::from(mu_hi) - Ivl::from(mu_lo)).hi;
    let squares: f64 = hi_pt
        .iter()
        .zip(&lo_pt)
        .map(|(h, l)| (h - l) * (h - l))
        .sum();
    let diam = sqrt(squares) * (1.0 + 8.0 * f64::EPSILON);
    let j = (Ivl::from(e_most) + Ivl::from(spread) * Ivl::from(diam)).hi;
    j.is_finite().then_some(j)
}

/// The breaks of `knots` strictly inside `(lo, hi)`, with `lo` and `hi`.
fn cuts(net: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<f64> {
    let mut out = vec![lo];
    out.extend(
        net.knot_vector(axis)
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|&k| k > lo && k < hi),
    );
    out.push(hi);
    out
}

/// Bounds on how far one net's partials lie from another's at each parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Apart {
    /// The first partials by `u` and `v`.
    slopes: [f64; 2],
    /// The mixed partial; infinite where it is not known.
    twist: f64,
}

impl Apart {
    const ZERO: Self = Self {
        slopes: [0.0; 2],
        twist: 0.0,
    };

    /// The bounds of two such moves, one after the other.
    fn plus(self, o: Self) -> Self {
        let ([a, b], [c, d]) = (self.slopes, o.slopes);
        Self {
            slopes: [a + c, b + d],
            twist: self.twist + o.twist,
        }
    }

    /// The bounds in the `uv` scaled by `scale`.
    fn scaled(self, (a, b): (f64, f64)) -> Self {
        let [u, v] = self.slopes;
        Self {
            slopes: [u / a, v / b],
            twist: self.twist / (a * b),
        }
    }
}

/// A net read for another, its spans merged ([`coarse`]) or its copies past its cut
/// ([`unrolled`]): how far it is from that one, and how far its partials are.
struct Near {
    net: NurbsSurface<3>,
    gap: f64,
    apart: Apart,
    /// A merged net's stretches, each with its own move ([`coarse`]).
    runs: Option<Runs>,
}

/// The stretches of a merged net ([`coarse`]) along `u` and along `v`, each with its own
/// bounds; off them the net's partials are its source's.
#[derive(Clone, Debug, Default)]
struct Runs {
    u: Vec<Moved>,
    v: Vec<Moved>,
}

impl Runs {
    /// How far the merged net's partials are from its source's over the box `[lo, hi]`: the
    /// moves of the stretches inside it, as [`coarse`] adds them; none where it meets none.
    fn over(&self, lo: Point2, hi: Point2) -> Apart {
        let most = |runs: &[Moved], a: f64, b: f64| {
            runs.iter()
                .filter(|r| r.from < b && r.to > a)
                .fold(None, |m: Option<(f64, f64)>, r| {
                    let (s, x) = m.unwrap_or((0.0, 0.0));
                    Some((s.max(r.slope), x.max(r.across)))
                })
        };
        let (u, v) = (most(&self.u, lo.x, hi.x), most(&self.v, lo.y, hi.y));
        let ((uu, uv), (vv, vu)) = (u.unwrap_or((0.0, 0.0)), v.unwrap_or((0.0, 0.0)));
        Apart {
            slopes: [uu + vu, uv + vv],
            twist: if u.is_some() || v.is_some() {
                f64::INFINITY
            } else {
                0.0
            },
        }
    }
}

/// A merged net's stretches ([`Runs`]) and what a box of it reads beside them, in the scaled
/// `uv`.
#[derive(Clone, Debug)]
struct Merged {
    runs: Runs,
    /// The moves from the other nets read (the copies past a cut, the knot lines waived).
    rest: Apart,
}

/// `net` with its knot spans merged along `u` and then `v`, each within `tolerance`
/// ([`NurbsSurface::coarsened`]), the gaps added; `None` where none merge.
fn coarse(net: &NurbsSurface<3>, tolerance: f64) -> Option<Near> {
    let u = net.coarsened(ParamAxis::U, tolerance);
    let v = u
        .as_ref()
        .map_or(net, |u| &u.shape)
        .coarsened(ParamAxis::V, tolerance);
    let moved = |c: &Option<Coarse<NurbsSurface<3>>>| {
        c.as_ref().map_or([0.0; 3], |c| [c.gap, c.slope, c.across])
    };
    let ([a, uu, uv], [b, vv, vu]) = (moved(&u), moved(&v));
    let runs =
        |c: &Option<Coarse<NurbsSurface<3>>>| c.as_ref().map_or(Vec::new(), |c| c.moved.clone());
    let runs = Runs {
        u: runs(&u),
        v: runs(&v),
    };
    Some(Near {
        gap: a + b,
        apart: Apart {
            slopes: [uu + vu, uv + vv],
            twist: f64::INFINITY,
        },
        runs: Some(runs),
        net: v.or(u)?.shape,
    })
}

/// The grids of a body's faces under one [`TessSpec`], each built when first asked for: a face
/// and each of its edges read the same one.
#[derive(Debug)]
pub(crate) struct Grids {
    faces: Vec<OnceCell<Option<Box<Grid>>>>,
    quality: Quality,
    /// The mode the body's NURBS edges are held to the chord under ([`crate::edge`]): sampled
    /// where it takes their bound site (`BoundSite::SampledEdgeChord`).
    edges: Proofs,
    /// When a proved grid's cells are bounded.
    cells: Cells,
    /// The longest side of a sampled grid's lattice in this body
    /// ([`crate::sampled::longest`]); unread for proved grids.
    most: f64,
}

impl Grids {
    /// Proved grids ([`Grid::of`]) for the faces of `body`, every cell bounded as a grid is
    /// built ([`Cells::Eager`]).
    pub(crate) fn new(body: &Brep) -> Self {
        Self::proved(body, Cells::Eager)
    }

    /// Proved grids for the faces of `body`, each cell bounded as `cells` says: for edges
    /// alone, [`Cells::OnAsk`].
    pub(crate) fn proved(body: &Brep, cells: Cells) -> Self {
        Self {
            faces: vec![OnceCell::new(); body.face_slots()],
            quality: Quality::Proved,
            edges: Proofs::Prove,
            cells,
            most: f64::INFINITY,
        }
    }

    /// Grids for the faces of `body`: proved ([`Grid::of`]) or, for a display mesh only,
    /// sampled ([`Grid::sampled`]); its NURBS edges held to the chord under the mode `edges`.
    pub(crate) fn of_quality(
        body: &Brep,
        spec: &TessSpec,
        quality: Quality,
        edges: Proofs,
    ) -> Self {
        let most = match quality {
            Quality::Proved => f64::INFINITY,
            Quality::Sampled => crate::sampled::longest(crate::extent(body), spec.chord().mm()),
        };
        Self {
            faces: vec![OnceCell::new(); body.face_slots()],
            quality,
            edges,
            cells: Cells::Eager,
            most,
        }
    }

    /// How a planar face is filled ([`crate::face::PlaneFill`]): a sampled display plan's
    /// way, the pin's flat fill, else its boundary alone.
    pub(crate) fn plane_fill(&self) -> crate::face::PlaneFill {
        match self.quality {
            Quality::Sampled => crate::face::PlaneFill::Flat,
            Quality::Proved => crate::face::PlaneFill::Boundary,
        }
    }

    /// The mode the body's NURBS edges are held to the chord under.
    pub(crate) const fn edges(&self) -> Proofs {
        self.edges
    }

    /// The display fold's decision site (row PF4501,
    /// [`Owed::SampledDisplayFold`](scx_num::cert::Owed::SampledDisplayFold)), asked of a
    /// sampled display plan's analytic curved faces: under [`Proofs::Sample`] its sampled arm
    /// ([`crate::sampled::holds_folds`], the pin's `mesher::sag::refine`, which reads no fold)
    /// holds a triangle facing away from the surface by its sag alone, and this is the site's
    /// mark ([`crate::curved::Rules::folds`]); otherwise (`None`) such a triangle fails, as
    /// every proved one and every one under [`Proofs::Defer`], which decides as Prove does.
    pub(crate) fn folds(&self) -> Option<Basis> {
        fold_site(matches!(self.quality, Quality::Sampled), self.edges)
    }

    /// The body's longest lattice side for a display mesh ([`crate::sampled::longest`]),
    /// infinite for the proved mesh.
    pub(crate) const fn most(&self) -> f64 {
        self.most
    }

    /// The refinement cap of an analytic curved face in this body's mesh
    /// ([`refine_cap`]): its sampled bound's faces are capped as a sampled
    /// grid's are (PF4476).
    pub(crate) fn refine_cap(&self) -> (Option<usize>, Option<Basis>) {
        refine_cap(self.edges, self.quality == Quality::Sampled)
    }

    pub(crate) fn prepare(
        &self,
        face: Face<'_>,
        spec: &TessSpec,
        previous: Option<&SampleGrid>,
    ) -> Option<(SampleGrid, bool)> {
        if self.quality != Quality::Sampled {
            return None;
        }
        let mut next = None;
        self.faces.get(face.id().index())?.get_or_init(|| {
            let (grid, data, reused) = Grid::sampled(face, spec, self.most, self.edges, previous)?;
            next = Some((data, reused));
            Some(Box::new(grid))
        });
        next
    }

    /// [`Grid::of`] `face`, of the body, under the one spec these are asked with ([`Grid::sampled`]
    /// for sampled grids).
    pub(crate) fn of(&self, face: Face<'_>, spec: &TessSpec) -> Option<&Grid> {
        self.faces
            .get(face.id().index())?
            .get_or_init(|| {
                match self.quality {
                    Quality::Proved => Grid::of(face, spec, self.cells),
                    Quality::Sampled => {
                        Grid::sampled(face, spec, self.most, self.edges, None).map(|(g, _, _)| g)
                    }
                }
                .map(Box::new)
            })
            .as_deref()
    }
}

/// The display fold's decision site ([`Grids::folds`], row PF4501) for a mesh `sampled` or not,
/// under the mode `mode`: its mark where its Sample arm holds folds, else `None`.
fn fold_site(sampled: bool, mode: Proofs) -> Option<Basis> {
    let held = mode.fork_decision_when(
        DecisionSite::SampledDisplayFold,
        &mut (),
        (),
        |(), ()| Ok::<_, Infallible>(sampled),
        |(), ()| Ok(false),
        |(), lic, ()| crate::sampled::holds_folds(lic),
    );
    let held = match held {
        Ok(held) => held,
        Err(never) => match never {},
    };
    let mut basis = None;
    let held = held.settle_with(|m| basis = Some(m.site().basis()));
    basis.filter(|_| held)
}

impl Grid {
    /// A sampled grid's one size of its face (the pin's `mesher::size::face_size`, the
    /// lattice side cap [`crate::sampled::side_cap`]): infinite for a flat net, `None` for a
    /// proved grid. The longest segment the Sample arm of the face's edges takes
    /// ([`crate::edge`], the pin's `edge_h`).
    pub(crate) fn display_size(&self) -> Option<f64> {
        self.sampled.then(|| self.cap.unwrap_or(f64::INFINITY))
    }

    /// The rules of the NURBS (or procedural) `face` under `spec`, or `None` when it has no
    /// bound: not a NURBS kind, no net over its box, second partials that cannot be
    /// enclosed, or, under an angle bound, first partials that may be parallel (a pole).
    /// Its cells are bounded as `cells` says.
    pub(crate) fn of(face: Face<'_>, spec: &TessSpec, cells: Cells) -> Option<Self> {
        let surface = face.surface();
        let (lo, hi) = face_box(face)?;
        // The bounds read the same net with its weights near one: the same to the bit but
        // where huge weights overflow its partials' sums (PF1833).
        if let Surface::Nurbs(n) = surface
            && let Some(Cow::Owned(near)) = n.weights_near_one()
        {
            return Self::over_box_as(&Surface::Nurbs(Arc::new(near)), (lo, hi), spec, cells);
        }
        Self::over_box_as(surface, (lo, hi), spec, cells)
    }

    /// The sampled rules of the NURBS (or procedural) `face` under `spec`, for a display mesh
    /// only (row PF2598, [`Owed::SampledDisplayMesh`](scx_num::cert::Owed)): no enclosure is
    /// read. One cell over the face's box, its bends the largest read at the pin's sample
    /// points ([`crate::sampled::bends`]), so the lattice is even at one side per face, as the
    /// pin's (`solidcore-tess` `mesher::size::face_size`); of the creases [`Grid::of`] finds on
    /// the net, only those the surface folds across ([`folds`], row PF4450). Its lattice side is capped by the pin's size for its bends
    /// ([`crate::sampled::side_cap`], `most` the body's longest side), but for a flat net. `None`
    /// for a kind with no net or a box of no area.
    fn sampled(
        face: Face<'_>,
        spec: &TessSpec,
        most: f64,
        mode: Proofs,
        previous: Option<&SampleGrid>,
    ) -> Option<(Self, SampleGrid, bool)> {
        let surface = face.surface();
        let net = match surface {
            Surface::Nurbs(n) => &**n,
            Surface::Procedural(p) => p.net(),
            _ => return None,
        };
        let (lo, hi) = face_box(face)?;
        let (lo, hi) = within(net, lo, hi)?;
        let chord = spec.chord().mm();
        let previous = previous.filter(|old| old.lo == lo && old.hi == hi);
        let (scale, flat, b) = if let Some(old) = previous {
            (old.scale, old.flat, old.bends)
        } else {
            let us = cuts(net, ParamAxis::U, lo.x, hi.x);
            let vs = cuts(net, ParamAxis::V, lo.y, hi.y);
            let scale = scale(surface, lo, hi, (us.len() - 1, vs.len() - 1))?;
            let flat = crate::sampled::flat(surface);
            let b = if flat {
                crate::sampled::Bends::ZERO
            } else {
                crate::sampled::bends(surface, lo, hi, scale)
            };
            (scale, flat, b)
        };
        // A C0 knot line whose hinge is small is no crease, as for a proved grid; its hinge
        // is in the sag measured. Of the rest, only the folds stay (PF4450, the pin's route).
        let (creases, _, _) = creases_of(net, lo, hi, Some(MERGE * chord));
        let creases = folds(net, creases, lo, hi, spec.angle());
        let bend = Bend {
            m: b.m,
            turn: b.turn,
            tilt: 0.0,
            q: b.q,
            r: b.r,
            reached: b.m,
        };
        let cap = (!flat).then(|| crate::sampled::side_cap(&b, spec, most));
        // Each direction's lines on its own (the pin's `mesher::uv::divide`), no longer than the
        // face's side (none on a flat net, as the pin's) or the spec's edge length.
        let limits = crate::sampled::Lines {
            chord,
            longest: cap.unwrap_or(f64::INFINITY).min(
                spec.edge_length()
                    .map_or(f64::INFINITY, scx_num::units::Length::mm),
            ),
            angle: spec.angle(),
            floor: spec.angle_floor().map_or(0.0, scx_num::units::Length::mm),
        };
        // perf: the lines are read on every sampled face, flat or not, and cost reads even
        // where the mesh is the old even lattice's: 4542's fluted wall +0.06G, 4431's
        // tapered text +0.08G, 003's thread +0.04G under Sample (71 bodies: 2.81G -> 2.24G).
        let keep = previous.filter(|old| {
            limits.angle.is_none()
                && old.cuts.is_some_and(|cuts| {
                    (limits.longest.is_infinite() || cuts.accepts(limits.longest))
                        && cuts.accepts_chord(chord)
                })
                && old.unbounded == limits.longest.is_infinite()
        });
        let data = if let Some(old) = keep {
            old.clone()
        } else {
            let mut ru = crate::sampled::Reads::new(surface, ParamAxis::U, (lo.y, hi.y));
            let mut rv = crate::sampled::Reads::new(surface, ParamAxis::V, (lo.x, hi.x));
            let mut lines = [
                ru.divide((lo.x, hi.x), &limits),
                rv.divide((lo.y, hi.y), &limits),
            ];
            let [us_, vs_] = &mut lines;
            let thinned = crate::sampled::thin(us_, vs_);
            let mut cuts = ru.spacing;
            cuts.combine(rv.spacing);
            SampleGrid {
                lo,
                hi,
                scale,
                flat,
                bends: b,
                thinned,
                cuts: limits.angle.is_none().then_some(cuts),
                unbounded: limits.longest.is_infinite(),
                lines: Laid::of([&mut ru, &mut rv], lines, scale).map(Arc::new),
            }
        };
        let mut grid = Self {
            chord,
            zone: spec.resolution().zone().mm(),
            edge: spec.edge_length().map(scx_num::units::Length::mm),
            ask: spec.ask(),
            angle: spec.angle(),
            floor: 0.0,
            fold_floor: spec.angle_floor().map_or(0.0, scx_num::units::Length::mm),
            poles: Vec::new(),
            creases,
            scale,
            aspect: 1.0,
            mesh: scale,
            lo,
            hi,
            delta: 0.0,
            read: None,
            apart: Apart::ZERO,
            merged: None,
            us: vec![lo.x, hi.x],
            vs: vec![lo.y, hi.y],
            m: vec![OnceCell::from(Some(bend))],
            fine: vec![OnceCell::from(bend)],
            own: None,
            sampled: true,
            cap,
            thinned: data.thinned,
            mode,
            reach: Memo::none(),
            asked: None,
            lines: data.lines.clone(),
        };
        let widths = [((hi.x - lo.x) * scale.0, (hi.y - lo.y) * scale.1)];
        let aspect = grid.aspect_of(&[bend], &[f64::INFINITY], &widths, 1);
        grid.set_aspect(aspect);
        Some((grid, data, keep.is_some()))
    }

    // A plain sampled grid tests only the surface at the triangle's
    // corners, sides and middle. The proof mode selects the side samples.
    // Creases and guides may turn lattice points into constrained nodes.
    pub(crate) fn remember_lattice(&self, surface: &Surface, s: &mut Points, first: usize) {
        if self.sampled && self.lines.is_some() && self.creases.is_empty() && !self.ask.is_set() {
            crate::curved::Checks::prepare(
                s,
                surface,
                first,
                crate::curved::TriangleBounds::Sampled {
                    zone: self.zone,
                    chord: self.chord,
                    edge: self.edge,
                    floor: self.fold_floor,
                    mode: self.mode,
                },
            );
        }
    }

    /// The display fold's decision site ([`Grids::folds`], row PF4501) for this grid's face:
    /// its mark where a sampled grid's folds are kept under the site's Sample arm (the pin's
    /// display plan mends no fold), else `None`.
    pub(crate) fn folds(&self) -> Option<Basis> {
        fold_site(self.sampled, self.mode)
    }

    /// [`Grid::of`] a face on `surface` whose `uv` box is `[lo, hi]`, every cell bounded.
    #[cfg(test)]
    fn over_box(surface: &Surface, box_: (Point2, Point2), spec: &TessSpec) -> Option<Self> {
        Self::over_box_as(surface, box_, spec, Cells::Eager)
    }

    /// [`Grid::of`] a face on `surface` whose `uv` box is `[lo, hi]`, its cells bounded as
    /// `cells` says.
    fn over_box_as(
        surface: &Surface,
        (lo, hi): (Point2, Point2),
        spec: &TessSpec,
        cells: Cells,
    ) -> Option<Self> {
        // A net is read past its cut as the copies of it there.
        let round = match surface {
            Surface::Nurbs(n) => unrolled(n, lo, hi),
            Surface::Procedural(p) => unrolled_procedural(p, lo, hi),
            _ => None,
        };
        let domain = match (&round, surface) {
            (Some(r), _) => &r.net,
            (None, Surface::Nurbs(n)) => n,
            (None, Surface::Procedural(p)) => p.net(),
            _ => return None,
        };
        let (lo, hi) = within(domain, lo, hi)?;
        let (net, delta) = match &round {
            Some(r) => (&r.net, r.gap),
            None => net_of(surface, lo, hi)?,
        };
        let chord = spec.chord().mm();
        if 2.0 * delta >= 0.5 * chord {
            return None;
        }
        let past = round.as_ref().map(|r| r.apart);
        // Under an angle bound a merged net can fail where the net does not, beside a pole.
        coarse(net, MERGE * chord)
            .and_then(|c| {
                let past = past.unwrap_or(Apart::ZERO);
                Self::on(
                    surface,
                    spec,
                    (lo, hi),
                    &c.net,
                    delta + c.gap,
                    Some(c.apart.plus(past)),
                    c.runs.map(|r| (r, past)),
                    cells,
                )
            })
            .or_else(|| Self::on(surface, spec, (lo, hi), net, delta, past, None, cells))
    }

    /// [`Grid::of`] on `net`, within `delta` of the surface: the face's own, or one with its
    /// spans merged or its copies past its cut, whose partials are within `apart` of it. A
    /// merged net comes with its stretches and the other moves read beside them (`merged`), so
    /// each box is charged only the stretches it meets. Its cells are bounded as `cells` says.
    #[allow(
        clippy::too_many_arguments,
        reason = "one face's grid: its surface, spec, box, net read, its gap and moves, and how its cells are bounded"
    )]
    fn on(
        surface: &Surface,
        spec: &TessSpec,
        (lo, hi): (Point2, Point2),
        net: &NurbsSurface<3>,
        mut delta: f64,
        apart: Option<Apart>,
        merged: Option<(Runs, Apart)>,
        cells: Cells,
    ) -> Option<Self> {
        let zone = spec.resolution().zone().mm();
        // Under an angle bound, a side of a net that is the face's own points (a NURBS face's,
        // a blend's placed net) that is a pole to within the zone is made one.
        // perf: a blend face closed to a point is meshed under the angle where it was left out
        // (PF1806): 29M to 250M instructions and 152 to 880 triangles a body at the display
        // angle with the lattice spaced per direction (PF1805), rational spans bounded by
        // their hulls (PF1809) and one enclosure a box on the pole's line, against the pin's
        // 0.7M to 1.4M and 308 to 624 (SD146): about 40x, the enclosures' own cost per box.
        let own = spec.angle().is_some() && is_own_net(surface);
        let snapped = if own {
            snap_poles(net, lo, hi, zone)
        } else {
            None
        };
        if snapped.is_some() {
            delta += zone;
        }
        let read = match snapped {
            Some(n) => Some(Box::new(n)),
            None => apart.map(|_| Box::new(net.clone())),
        };
        let net = read.as_deref().unwrap_or(net);
        let chord = spec.chord().mm();
        // A C0 knot line the surface is proved C1 across is no crease: its hinge is charged
        // to the gap and its jump to the partials (row PF1817). Not beside a pole, whose
        // turn bound ([`pole_turn`]) reads the net's own mixed partial, not one within a jump.
        let poles = poles_of(net, lo, hi);
        let budget = poles.is_empty().then_some(MERGE * chord);
        let (creases, hinge, kinks) = creases_of(net, lo, hi, budget);
        delta += hinge;
        if 2.0 * delta >= 0.5 * chord {
            return None;
        }
        // The knot spans' breaks in `u` and `v`: the cells are cut from them, and the scale
        // reads the surface at least once per span.
        let us = cuts(net, ParamAxis::U, lo.x, hi.x);
        let vs = cuts(net, ParamAxis::V, lo.y, hi.y);
        let scale = scale(surface, lo, hi, (us.len() - 1, vs.len() - 1))?;
        let mut grid = Self {
            chord,
            zone,
            edge: spec.edge_length().map(scx_num::units::Length::mm),
            ask: spec.ask(),
            angle: spec.angle(),
            floor: spec.angle_floor().map_or(0.0, scx_num::units::Length::mm),
            fold_floor: spec.angle_floor().map_or(0.0, scx_num::units::Length::mm),
            poles: if own { poles } else { Vec::new() },
            creases,
            scale,
            aspect: 1.0,
            mesh: scale,
            lo,
            hi,
            delta,
            read: None,
            apart: apart.unwrap_or(Apart::ZERO).plus(kinks).scaled(scale),
            merged: merged.map(|(runs, past)| {
                Box::new(Merged {
                    runs,
                    rest: past.plus(kinks).scaled(scale),
                })
            }),
            us: Vec::new(),
            vs: Vec::new(),
            m: Vec::new(),
            fine: Vec::new(),
            own: None,
            sampled: false,
            cap: None,
            thinned: None,
            mode: Proofs::Prove,
            reach: if own { Memo::of(net) } else { Memo::none() },
            asked: None,
            lines: None,
        };
        // The spans' own bounds, then each span cut so a cell is about `CELL` lattice sides
        // across at that bound, and each cell bounded on its own.
        let (nu, nv) = (us.len() - 1, vs.len() - 1);
        let mut parts_u = vec![1usize; nu];
        let mut parts_v = vec![1usize; nv];
        let mut boxes = Vec::new();
        // A span's bounds: its boxes', brought near their largest ([`Grid::tight`]).
        let bound = |grid: &Self, boxes: &mut Vec<Part>, a: Point2, b: Point2| {
            boxes.clear();
            grid.boxes(net, a, b, DEPTH, boxes)?;
            Some(grid.tight(net, a, b, boxes))
        };
        let span_box = |i: usize, j: usize| {
            let (u0, u1, v0, v1) = (us.get(i)?, us.get(i + 1)?, vs.get(j)?, vs.get(j + 1)?);
            Some((Point2::new(*u0, *v0), Point2::new(*u1, *v1)))
        };
        // A face that could be cut past `MAX_CELLS` has some of its rows of spans bounded
        // first: where the cells those rows alone ask for are past it at every aspect
        // [`Grid::aspect_of`] tries, the face is refused before the rest are bounded (row
        // PF2729: a 1500-turn coil bounded 121393 rows, 30 s, to be refused). The same
        // answer, sooner; the rows' bounds are kept for the pass below, so a face that
        // is not refused bounds no span twice.
        let mut known: Vec<Option<Bend>> = vec![None; nu * nv];
        if nu.saturating_mul(nv).saturating_mul(MAX_PARTS * MAX_PARTS) > MAX_CELLS {
            let rows = SAMPLED_ROWS.min(nu);
            for r in 0..rows {
                let i = if rows < 2 {
                    0
                } else {
                    r * (nu - 1) / (rows - 1)
                };
                for j in 0..nv {
                    let (Some((a, b)), Some(slot)) = (span_box(i, j), known.get_mut(i * nv + j))
                    else {
                        continue;
                    };
                    if slot.is_none() {
                        *slot = Some(bound(&grid, &mut boxes, a, b)?);
                    }
                }
            }
            if grid.cells_at_least(&us, &vs, &known) > MAX_CELLS {
                return None;
            }
        }
        // Each span's bounds, `v` fastest.
        let mut spans = Vec::with_capacity(nu * nv);
        let mut asked = Vec::with_capacity(nu * nv);
        for (i, wu) in us.windows(2).enumerate() {
            for (j, wv) in vs.windows(2).enumerate() {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let (a, b) = (Point2::new(*u0, *v0), Point2::new(*u1, *v1));
                let m = match known.get(i * nv + j).copied().flatten() {
                    Some(m) => m,
                    None => bound(&grid, &mut boxes, a, b)?,
                };
                spans.push(m);
                // The size field at the cell's middle: a cell it asks less of is cut finer.
                let mut cap = f64::INFINITY;
                if grid.ask.is_set() {
                    let mid = Point2::new(0.5 * (u0 + u1), 0.5 * (v0 + v1));
                    if let Some(a) = grid.ask.at(surface.point(mid)) {
                        cap = SIDE * a;
                    }
                }
                asked.push(cap);
            }
        }
        // The lattice's aspect, from the spans' bounds (PF1805), then the frame it is even in.
        let widths: Vec<(f64, f64)> = us
            .windows(2)
            .flat_map(|wu| {
                vs.windows(2).map(move |wv| match (wu, wv) {
                    ([u0, u1], [v0, v1]) => ((u1 - u0) * scale.0, (v1 - v0) * scale.1),
                    _ => (0.0, 0.0),
                })
            })
            .collect();
        let aspect = grid.aspect_of(&spans, &asked, &widths, nv);
        grid.set_aspect(aspect);
        let mesh = grid.mesh;
        for (i, wu) in us.windows(2).enumerate() {
            for (j, wv) in vs.windows(2).enumerate() {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let k = i * nv + j;
                let (Some(&m), Some(&cap)) = (spans.get(k), asked.get(k)) else {
                    continue;
                };
                let side = grid.side(m).min(cap);
                if let Some(p) = parts_u.get_mut(i) {
                    *p = (*p).max(parts_of((u1 - u0) * mesh.0, side));
                }
                if let Some(p) = parts_v.get_mut(j) {
                    *p = (*p).max(parts_of((v1 - v0) * mesh.1, side));
                }
            }
        }
        let split = |cuts: &[f64], parts: &[usize]| {
            let mut out = Vec::new();
            for (w, &n) in cuts.windows(2).zip(parts) {
                if let [a, b] = w {
                    for k in 0..n {
                        out.push(a + (b - a) * (k as f64) / (n as f64));
                    }
                }
            }
            out.extend(cuts.last().copied());
            out
        };
        grid.us = split(&us, &parts_u);
        grid.vs = split(&vs, &parts_v);
        if (grid.us.len() - 1) * (grid.vs.len() - 1) > MAX_CELLS {
            return None;
        }
        let owners = |parts: &[usize]| -> Vec<usize> {
            let of = |(i, &n): (usize, &usize)| core::iter::repeat_n(i, n);
            parts.iter().enumerate().flat_map(of).collect()
        };
        let (of_u, of_v) = (owners(&parts_u), owners(&parts_v));
        let count = of_u.len() * of_v.len();
        // The cells read the net the spans were bounded on: `read`, or the face's own.
        let own_net = read.is_none().then(|| Box::new(net.clone()));
        grid.read = read;
        grid.own = own_net;
        grid.m = (0..count).map(|_| OnceCell::new()).collect();
        grid.fine = (0..count).map(|_| OnceCell::new()).collect();
        grid.asked = Some(Box::new(Asked {
            spans,
            nv,
            parts_u,
            parts_v,
            of_u,
            of_v,
        }));
        if cells == Cells::OnAsk {
            // The memo stays: a cell beside a pole bounded later reads it as the build would.
            return Some(grid);
        }
        grid.bounded_whole()
    }

    /// The grid with every cell bounded, `u` fastest, as [`Cells::Eager`] gives it; `None`
    /// where a cell has no bound.
    fn bounded_whole(mut self) -> Option<Self> {
        let mut boxes = Vec::new();
        for k in 0..self.m.len() {
            let m = match self.m.get(k).and_then(OnceCell::get) {
                Some(&m) => m,
                None => self.bound_cell(k, &mut boxes),
            };
            self.m.get_mut(k)?.set(m).ok();
            m?;
        }
        // The memo is held only while the grid is built: later reads are enclosed whole.
        self.reach = Memo::none();
        self.asked = None;
        if self.read.is_some() || self.fine.iter().all(|f| f.get().is_some()) {
            self.own = None;
        }
        Some(self)
    }

    /// Cell `k`'s bounds (`u` fastest), bounded when first read for a grid built with
    /// [`Cells::OnAsk`]; `None` for no such cell or one with no bound.
    fn cell(&self, k: usize) -> Option<Bend> {
        *self
            .m
            .get(k)?
            .get_or_init(|| self.bound_cell(k, &mut Vec::new()))
    }

    /// Cell `k`'s bounds, as [`Grid::on`] reads them: its span's where the span is one cell,
    /// else its own boxes' met with the span's; then, where the lattice puts more than one
    /// point in it at that bound, met with its quarters' ([`Grid::quartered`]). `None` where
    /// a box has no bound.
    fn bound_cell(&self, k: usize, boxes: &mut Vec<Part>) -> Option<Bend> {
        let a = self.asked.as_deref()?;
        let nu = self.us.len().checked_sub(1)?;
        let (ci, cj) = (k % nu, k / nu);
        let (i, j) = (*a.of_u.get(ci)?, *a.of_v.get(cj)?);
        let (u0, u1) = (*self.us.get(ci)?, *self.us.get(ci + 1)?);
        let (v0, v1) = (*self.vs.get(cj)?, *self.vs.get(cj + 1)?);
        let span = *a.spans.get(i * a.nv + j)?;
        let net = self.read.as_deref().or(self.own.as_deref())?;
        // A span that is one cell has its bound.
        let m = if a.parts_u.get(i) == Some(&1) && a.parts_v.get(j) == Some(&1) {
            span
        } else {
            let (lo, hi) = (Point2::new(u0, v0), Point2::new(u1, v1));
            boxes.clear();
            self.boxes(net, lo, hi, DEPTH, boxes)?;
            largest(boxes).min(span)
        };
        // A cell the lattice gives one point or none at its own bound keeps it: its
        // quarters' bound, less, cannot give fewer. The steps along edges, creases
        // and poles, and a triangle the cell's own bound fails, read its quarters
        // when they first ask ([`Grid::fine`]), so they see what they saw before.
        let side = self.side(m);
        let (su, sv) = self.mesh;
        let points = ((u1 - u0) * su / side).ceil() * ((v1 - v0) * sv / (ROW * side)).ceil();
        if points <= 1.0 {
            Some(m)
        } else {
            let m = self.quartered(net, (u0, u1, v0, v1), m);
            self.fine.get(k)?.set(m).ok();
            Some(m)
        }
    }

    /// No more than the cells [`Grid::on`] cuts the spans `us` by `vs` into, at whatever
    /// aspect it takes, from the bounds `known` of some of the spans (`v` fastest; `None`
    /// for one not read): a span read is cut as [`Grid::on`] cuts it, less its size field
    /// (which only cuts finer), and one not read into one cell each way at least; the
    /// fewest over the aspects [`Grid::aspect_of`] tries. The grid is left at aspect 1, as
    /// it was given.
    fn cells_at_least(&mut self, us: &[f64], vs: &[f64], known: &[Option<Bend>]) -> usize {
        let (nu, nv) = (us.len().saturating_sub(1), vs.len().saturating_sub(1));
        let mut aspects = vec![1.0];
        let mut up = 1.0;
        for _ in 0..ASPECTS {
            up *= core::f64::consts::SQRT_2;
            aspects.extend([up, 1.0 / up]);
        }
        let mut fewest = usize::MAX;
        for k in aspects {
            self.set_aspect(k);
            let mesh = self.mesh;
            let mut parts_u = vec![1usize; nu];
            let mut parts_v = vec![1usize; nv];
            for (i, wu) in us.windows(2).enumerate() {
                for (j, wv) in vs.windows(2).enumerate() {
                    let ([u0, u1], [v0, v1], Some(Some(m))) = (wu, wv, known.get(i * nv + j))
                    else {
                        continue;
                    };
                    let side = self.side(*m);
                    if let Some(p) = parts_u.get_mut(i) {
                        *p = (*p).max(parts_of((u1 - u0) * mesh.0, side));
                    }
                    if let Some(p) = parts_v.get_mut(j) {
                        *p = (*p).max(parts_of((v1 - v0) * mesh.1, side));
                    }
                }
            }
            let cells = parts_u
                .iter()
                .sum::<usize>()
                .saturating_mul(parts_v.iter().sum());
            fewest = fewest.min(cells);
        }
        self.set_aspect(1.0);
        fewest
    }

    /// `m`, a bound over the box `(u0, u1, v0, v1)`, met with the largest of its quarters'
    /// bounds: a box's enclosures part the second partials from the speeds they are read
    /// over, and over a quarter that parting is about half as wide.
    /// perf: four more enclosures a cell (PF1812), now only for a cell the lattice puts more
    /// than one point in, or one a step or a triangle reads ([`Grid::fine`], SD145): the G2
    /// corner box 13.8G to 5.1G instructions (3.7G with no quarters), the twisted sweep 10.2G
    /// to 8.5G (6.6G), the same triangles.
    fn quartered(
        &self,
        net: &NurbsSurface<3>,
        (u0, u1, v0, v1): (f64, f64, f64, f64),
        m: Bend,
    ) -> Bend {
        quarters(u0, u1, v0, v1)
            .try_fold(Bend::ZERO, |acc, (a, b)| {
                Some(acc.max(self.over(net, a, b)?))
            })
            .map_or(m, |q| q.min(m))
    }

    /// Cell `(i, j)`'s bounds met with its quarters', read on first ask.
    fn fine(&self, i: usize, j: usize) -> Bend {
        self.fine_cell(i, j).unwrap_or(Bend::NONE)
    }

    /// [`Grid::fine`], `None` for a cell with no bound ([`Cells::OnAsk`]).
    fn fine_cell(&self, i: usize, j: usize) -> Option<Bend> {
        let nu = self.us.len().saturating_sub(1);
        let k = j * nu + i;
        let m = self.cell(k)?;
        let (Some(cell), Some(&u0), Some(&u1), Some(&v0), Some(&v1)) = (
            self.fine.get(k),
            self.us.get(i),
            self.us.get(i + 1),
            self.vs.get(j),
            self.vs.get(j + 1),
        ) else {
            return Some(m);
        };
        Some(*cell.get_or_init(|| {
            self.read
                .as_deref()
                .or(self.own.as_deref())
                .map_or(m, |net| self.quartered(net, (u0, u1, v0, v1), m))
        }))
    }

    /// [`bend_over`] the box `[lo, hi]` under these rules.
    fn over(&self, net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<Bend> {
        let turn = self.angle.map(|_| self.apart_over(lo, hi));
        bend_over(net, lo, hi, self.scale, turn, &self.poles, &self.reach)
    }

    /// How far the net read's partials lie from the face's net's over the box `[lo, hi]`, in
    /// the scaled `uv`: on a merged net only the moves of the stretches the box meets
    /// ([`Runs::over`]), never more than [`Grid::apart`], the largest.
    fn apart_over(&self, lo: Point2, hi: Point2) -> Apart {
        self.merged.as_deref().map_or(self.apart, |m| {
            m.runs.over(lo, hi).scaled(self.scale).plus(m.rest)
        })
    }

    /// The bounds over the box with no rate on the normal's turn, where [`Grid::over`] proves
    /// none (the first partials may be parallel: a point the normal has no limit at, as a
    /// blend's corner patch closed to a point where two faces meet at an angle), so its
    /// triangles are held to the angle only by the floor ([`Grid::turns`], [`Grid::side`]):
    /// the pin's `size::Turn::exceeds`, which divides a facet for its turn only where it sags
    /// more than the floor. `None` with no angle floor (the face is refused, as before), or
    /// where the second partials have no bound. A choice by the box's geometry, made once
    /// where the turn has no bound, not a retry: nothing proved is loosened, and the chord
    /// bound holds every triangle as before.
    fn floored(&self, net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<Bend> {
        if self.angle.is_none() || self.floor <= 0.0 {
            return None;
        }
        bend_over(net, lo, hi, self.scale, None, &self.poles, &self.reach)
    }

    /// [`Grid::over`] from the box's [`Seconds`].
    fn of_seconds(&self, net: &NurbsSurface<3>, s: &Seconds) -> Option<Bend> {
        let turn = self.angle.map(|_| self.apart_over(s.lo, s.hi));
        bend_of(net, s, self.scale, turn, &self.poles, &self.reach)
    }

    /// The bounds of `net` over the box `[lo, hi]`, quartered up to `depth` times where they
    /// fail, each part onto `parts`.
    fn boxes(
        &self,
        net: &NurbsSurface<3>,
        lo: Point2,
        hi: Point2,
        depth: u32,
        parts: &mut Vec<Part>,
    ) -> Option<()> {
        if let Some(b) = self.over(net, lo, hi) {
            parts.push((lo, hi, b));
            return Some(());
        }
        let Some(depth) = depth.checked_sub(1) else {
            parts.push((lo, hi, self.floored(net, lo, hi)?));
            return Some(());
        };
        let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        for (a, b) in [
            (lo, mid),
            (Point2::new(mid.x, lo.y), Point2::new(hi.x, mid.y)),
            (Point2::new(lo.x, mid.y), Point2::new(mid.x, hi.y)),
            (mid, hi),
        ] {
            self.boxes(net, a, b, depth, parts)?;
        }
        Some(())
    }

    /// The bounds of `net` over the box `[lo, hi]`, cut into `parts`, with `m` brought near its
    /// largest value there where it asks for a lattice finer than the box: the part of the
    /// largest is halved until a value reached allows a lattice side within [`TIGHT`] of its
    /// own.
    fn tight(&self, net: &NurbsSurface<3>, lo: Point2, hi: Point2, parts: &mut Vec<Part>) -> Bend {
        let whole = largest(parts);
        let (su, sv) = self.scale;
        if self.side(whole) >= ((hi.x - lo.x) * su).max((hi.y - lo.y) * sv) {
            return whole;
        }
        for _ in 0..SPLITS {
            let at = largest(parts).reached;
            let Some((worst, &(a, b, bend))) = parts
                .iter()
                .enumerate()
                .max_by(|(_, x), (_, y)| x.2.m.total_cmp(&y.2.m))
            else {
                break;
            };
            if at >= TIGHT * TIGHT * bend.m {
                break;
            }
            let (u, v) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
            // The halves across `u` or across `v`, whichever brings the bound down more, of
            // those whose bounds both hold. They are ranked by `m`, read from the second
            // partials alone; the turn (the first partials' enclosure, most of the cost) is
            // read only for the halves taken, and for the others only where those fail.
            // The same halves as reading every bound whole: `min_by` keeps the first least.
            let mut halves: Vec<(f64, Halves)> = [
                (Point2::new(u, b.y), Point2::new(u, a.y)),
                (Point2::new(b.x, v), Point2::new(a.x, v)),
            ]
            .into_iter()
            .filter_map(|(to, from)| {
                let pair = [
                    (a, to, seconds_over(net, a, to, self.scale)?),
                    (from, b, seconds_over(net, from, b, self.scale)?),
                ];
                let m = pair.iter().fold(Bend::ZERO.m, |m, h| m.max(h.2.m));
                Some((m, pair))
            })
            .collect();
            // A stable sort: of equal `m`, the halves across `u` first, as `min_by` took.
            halves.sort_by(|x, y| x.0.total_cmp(&y.0));
            let Some(halves) = halves.iter().find_map(|(_, [(a0, b0, s0), (a1, b1, s1)])| {
                Some([
                    (*a0, *b0, self.of_seconds(net, s0)?),
                    (*a1, *b1, self.of_seconds(net, s1)?),
                ])
            }) else {
                break;
            };
            parts.swap_remove(worst);
            parts.extend(halves);
        }
        if self.angle.is_some() {
            self.tight_turn(net, lo, hi, parts);
        }
        largest(parts)
    }

    /// [`Grid::tight`] for the normal's turning rate, where it is what binds the lattice side
    /// and would cut the span past [`MAX_PARTS`] cells (PF631): the part of the largest rate is halved until that rate is within [`TIGHT`] of
    /// the rate the same enclosure gives at its middle, which no box holding the middle goes
    /// below. A box's rate encloses its first partials' cross product, whose lower bound falls
    /// to near zero over a box much taller than the lattice side (a procedural round's net
    /// read over its whole section in one span: a rate 200 times the middle's), so the span's
    /// cells would be cut to [`MAX_PARTS`] each way. Adaptive refinement to a stated bound
    /// (the middle's rate), not a retry: a box whose rate has no bound ends the halving and the
    /// parts already bounded stand, as in [`Grid::tight`].
    // perf: one point bound per span where the turn binds, plus up to `SPLITS` halvings
    // (four box bounds each) on a span whose rate is loose; PF631's round face is meshed in
    // about 19 s of grid bounds where main refused it (docs/88 PF fixes 14 slice 2). Since
    // the sharper rates (PF1784, PF1808) that face's spans make no halving here (SD12, 12-09).
    fn tight_turn(&self, net: &NurbsSurface<3>, lo: Point2, hi: Point2, parts: &mut Vec<Part>) {
        let (su, sv) = self.scale;
        let span = ((hi.x - lo.x) * su).max((hi.y - lo.y) * sv);
        for _ in 0..SPLITS {
            let whole = largest(parts);
            let side = self.side(whole);
            // Done where the span's cells stay under `MAX_PARTS` each way at this bound (the
            // cut it asks for is made, so it costs nothing to keep), or the chord binds.
            if CELL * side * MAX_PARTS as f64 >= span
                || side >= self.side(Bend { turn: 0.0, ..whole })
            {
                break;
            }
            let Some((worst, &(a, b, bend))) = parts
                .iter()
                .enumerate()
                .max_by(|(_, x), (_, y)| x.2.turn.total_cmp(&y.2.turn))
            else {
                break;
            };
            let (u, v) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
            let mid = Point2::new(u, v);
            let Some(least) = self.over(net, mid, mid) else {
                break;
            };
            if TIGHT * bend.turn <= least.turn {
                break;
            }
            let halves = [
                (Point2::new(u, b.y), Point2::new(u, a.y)),
                (Point2::new(b.x, v), Point2::new(a.x, v)),
            ]
            .into_iter()
            .filter_map(|(to, from)| {
                Some([
                    (a, to, self.over(net, a, to)?),
                    (from, b, self.over(net, from, b)?),
                ])
            })
            .min_by(|x, y| largest(x).turn.total_cmp(&largest(y).turn));
            let Some(halves) = halves else { break };
            parts.swap_remove(worst);
            parts.extend(halves);
        }
    }

    /// The cells' indices `[lo, hi)` along one axis that meet `[a, b]`.
    fn range(cuts: &[f64], a: f64, b: f64) -> (usize, usize) {
        let n = cuts.len().saturating_sub(1);
        let lo = cuts
            .partition_point(|&c| c <= a)
            .saturating_sub(1)
            .min(n.saturating_sub(1));
        let hi = cuts
            .partition_point(|&c| c < b)
            .clamp(lo + 1, n.max(lo + 1));
        (lo, hi)
    }

    /// [`Grid::bend_at`], `None` where a cell read has no bound ([`Cells::OnAsk`]): an edge's
    /// steps ([`piece_step`]).
    fn bend_read(&self, lo: Point2, hi: Point2, grow: usize, fine: bool) -> Option<Bend> {
        let (i0, i1) = Self::range(&self.us, lo.x, hi.x);
        let (j0, j1) = Self::range(&self.vs, lo.y, hi.y);
        let nu = self.us.len().saturating_sub(1);
        let nv = self.vs.len().saturating_sub(1);
        let (i0, i1) = (i0.saturating_sub(grow), (i1 + grow).min(nu));
        let (j0, j1) = (j0.saturating_sub(grow), (j1 + grow).min(nv));
        let mut out = Bend::ZERO;
        for j in j0..j1 {
            for i in i0..i1 {
                let m = if fine {
                    self.fine_cell(i, j)?
                } else {
                    self.cell(j * nu + i)?
                };
                out = out.max(m);
            }
        }
        Some(out)
    }

    /// The largest bounds over the cells meeting the box `[lo, hi]`, `grow` more cells each
    /// way: their own, or met with their quarters' where `fine` ([`Grid::fine`]).
    fn bend_at(&self, lo: Point2, hi: Point2, grow: usize, fine: bool) -> Bend {
        let (i0, i1) = Self::range(&self.us, lo.x, hi.x);
        let (j0, j1) = Self::range(&self.vs, lo.y, hi.y);
        let nu = self.us.len().saturating_sub(1);
        let nv = self.vs.len().saturating_sub(1);
        let (i0, i1) = (i0.saturating_sub(grow), (i1 + grow).min(nu));
        let (j0, j1) = (j0.saturating_sub(grow), (j1 + grow).min(nv));
        let mut out = Bend::ZERO;
        for j in j0..j1 {
            for i in i0..i1 {
                let m = if fine {
                    self.fine(i, j)
                } else {
                    self.cell(j * nu + i).unwrap_or(Bend::NONE)
                };
                out = out.max(m);
            }
        }
        out
    }

    /// The lattice side `bend` allows, in the mesh frame ([`Grid::mesh`]): [`SIDE`] of the
    /// side of the lattice's triangle that holds the chord, of the side over which the normal
    /// turns the angle bound along each of its sides, and of the edge-length bound.
    ///
    /// The lattice's triangle, its side 1 in the mesh frame, is in the scaled `uv` the one
    /// with sides `(sqrt k, 0)` and `(sqrt k / 2, ROW / sqrt k)`, `k` the [`Grid::aspect`]; its
    /// box is `sqrt k` by `ROW / sqrt k`. Each bound is the less of the two it has, the even
    /// one (`m`, `turn`) and the axes' (`q`, `r`), as [`Grid::bound`] reads them; with `k = 1`
    /// and the axes' bounds no less, the even triangle's side as before.
    fn side(&self, bend: Bend) -> f64 {
        let room = self.chord - 2.0 * self.delta;
        let k = self.aspect;
        let rk = sqrt(k);
        let (dx, dy) = (0.5 * rk, ROW / rk);
        let long = rk.max(hypot(dx, dy));
        let [q0, q1, q2] = bend.q;
        let even =
            0.5 * bend.m * enclosing_squared([k, dx * dx + dy * dy, dx * dx + dy * dy], ROW * ROW);
        let axes = (q0 * k + 2.0 * q1 * ROW + q2 * dy * dy) / 8.0;
        let sag = even.min(axes);
        let mut s = if sag > 0.0 {
            SIDE * sqrt(room / sag)
        } else {
            f64::INFINITY
        };
        if let Some(a) = self.angle {
            let [r0, r1] = bend.r;
            let turn = (bend.turn * rk)
                .min(r0 * rk)
                .max((bend.turn * hypot(dx, dy)).min(r0 * dx + r1 * dy));
            if turn > 0.0 {
                let by_angle = SIDE * (a - 2.0 * bend.tilt).max(0.5 * a) / turn;
                // The angle binds only where a facet sags more than the floor (the pin's
                // `size::Rules::for_curvature`): the side whose bending sag is the floor is
                // kept where it is the longer, and a box whose turn has no proved rate (a
                // point where the normal has no limit, [`Grid::floored`]) is held by it alone.
                let by_floor = if self.floor <= 0.0 {
                    0.0
                } else if sag > 0.0 {
                    SIDE * sqrt(self.floor / sag)
                } else {
                    f64::INFINITY
                };
                s = s.min(by_angle.max(by_floor));
            }
        }
        // A sampled grid's lattice is the pin's: [`crate::sampled::ASPECT`] times the side its
        // bend asks, the measured sag refining it (PF2912).
        if self.sampled {
            s *= crate::sampled::ASPECT;
        }
        if let Some(e) = self.edge {
            s = s.min(SIDE * e / long);
        }
        if let Some(h) = self.cap {
            s = s.min(h / long);
        }
        s
    }

    /// Sets the lattice's aspect `k` and the mesh frame it makes ([`Grid::mesh`]).
    fn set_aspect(&mut self, k: f64) {
        let rk = sqrt(k);
        self.aspect = k;
        self.mesh = (self.scale.0 / rk, self.scale.1 * rk);
    }

    /// The lattice's aspect (PF1805): of the aspects `2^(i/2)`, `|i| <= ASPECTS`, the one
    /// whose lattice and rim have the fewest points over the spans (each span's scaled area
    /// over its triangle's, and its share of the box's rim over its side, at its bounds
    /// `spans`, its size-field side `asked` and its scaled widths `widths`; `nv` spans each
    /// column, `v` fastest), the nearest 1 within a point of the fewest. The pin divides each
    /// direction apart (`solidcore-tess` `mesher::uv::divide`); here one aspect per face keeps
    /// one even frame to triangulate in, and every triangle is still held to the proved
    /// bounds.
    fn aspect_of(
        &mut self,
        spans: &[Bend],
        asked: &[f64],
        widths: &[(f64, f64)],
        nv: usize,
    ) -> f64 {
        let n = spans.len();
        let mut count = |k: f64| {
            self.set_aspect(k);
            let rk = sqrt(k);
            let mut points = 0.0;
            for (at, ((&b, &cap), &(wx, wy))) in spans.iter().zip(asked).zip(widths).enumerate() {
                let side = self.side(b).min(cap);
                if !(side.is_finite() && side > 0.0) {
                    continue;
                }
                points += wx * wy / (ROW * side * side);
                // The box's rim through this span, `v` fastest: its edges are stepped in the
                // mesh frame too, and the faces beside share them.
                let (i, j) = (at / nv.max(1), at % nv.max(1));
                let rim_u = usize::from(j == 0) + usize::from(j + 1 == nv);
                let rim_v = usize::from(i == 0) + usize::from(at + nv >= n);
                points += (rim_u as f64 * wx / rk + rim_v as f64 * wy * rk) / side;
            }
            points
        };
        // Each aspect's count, nearest 1 first; the first within one point of the fewest is
        // taken, so a face with no inner points at any aspect (a flat one) keeps its even
        // frame, whose edge steps its neighbours share.
        let mut tried = vec![(1.0, count(1.0))];
        let mut up = 1.0;
        for _ in 0..ASPECTS {
            up *= core::f64::consts::SQRT_2;
            for k in [up, 1.0 / up] {
                tried.push((k, count(k)));
            }
        }
        let fewest = tried.iter().map(|t| t.1).fold(f64::INFINITY, f64::min);
        tried
            .iter()
            .find(|t| t.1 <= fewest + 1.0)
            .map_or(1.0, |t| t.0)
    }

    /// The plane the face is triangulated in: its mesh frame ([`Grid::mesh`]), or a sampled
    /// lattice's, warped through its lines.
    pub(crate) fn chart(&self) -> Chart {
        self.lines
            .as_deref()
            .map_or(Chart::Scaled(self.mesh.0, self.mesh.1), |l| l.chart.clone())
    }

    /// Whether the grid's bounds are sampled ([`Grid::sampled`], a display mesh only): its
    /// triangles' boundary sides are marked for [`crate::sampled::sag`] ([`Corners::rim`]).
    pub(crate) const fn is_sampled(&self) -> bool {
        self.sampled
    }

    /// Where the grid's lines were thinned to the lattice cap, that bound
    /// ([`crate::sampled::thin`]).
    pub(crate) const fn thinned(&self) -> Option<RefineCap> {
        self.thinned
    }

    /// The most points the face's refinement may add, by the refinement cap's bound site
    /// ([`refine_cap`], rows PF4324, PF4476): none where the mode proves or the
    /// grid is proved; the pin's `MAX_REFINE` where its sampled arm takes a sampled grid, with
    /// the site's mark.
    pub(crate) fn refine_cap(&self) -> (Option<usize>, Option<Basis>) {
        refine_cap(self.mode, self.sampled)
    }

    /// [`Grid::side`] at `bend`, or the box's span where that is not finite.
    fn side_or_span(&self, bend: Bend) -> f64 {
        let s = self.side(bend);
        // a face with no bend (a flat net) still needs a finite span
        if s.is_finite() {
            s
        } else {
            let (a, b) = self.mesh;
            ((self.hi.x - self.lo.x) * a).max((self.hi.y - self.lo.y) * b)
        }
    }

    /// How many steps a pole's line from `a` to `b` is cut into.
    pub(crate) fn pole_steps(&self, a: Point2, b: Point2) -> f64 {
        let (su, sv) = self.mesh;
        let d = hypot((b.x - a.x) * su, (b.y - a.y) * sv);
        let lo = Point2::new(a.x.min(b.x), a.y.min(b.y));
        let hi = Point2::new(a.x.max(b.x), a.y.max(b.y));
        (d / self.side_or_span(self.bend_at(lo, hi, 1, true))).max(2.0)
    }

    /// The spec's size field.
    pub(crate) const fn ask(&self) -> &Ask {
        &self.ask
    }

    /// The bounds of triangles on `surface`, the surface of the face this grid is for
    /// ([`OnFace::bound`]).
    pub(crate) fn on_face<'g>(&'g self, surface: &'g Surface) -> OnFace<'g> {
        OnFace {
            grid: self,
            surface,
            boxes: Mutex::default(),
            sides: Mutex::default(),
            jets: (self.sampled && is_own_net(surface)).then(|| Mutex::new(surface.jets::<1>())),
            side_at: self.side_reads().0,
        }
    }

    /// Where along each inner side a sampled grid's triangles are read, by the side middle's
    /// bound site (row PF4310 (b)): at the quarters and the middle
    /// ([`crate::sampled::SIDE_AT`]) where the mode proves; at the middle alone, the pin's way,
    /// where its sampled arm runs ([`crate::sampled::side_middle`]), with the site's mark.
    pub(crate) fn side_reads(&self) -> (&'static [f64], Option<Basis>) {
        let est = self.mode.fork_bound(
            BoundSite::SampledSideMiddle,
            &mut (),
            (),
            |(), ()| Ok::<&'static [f64], Infallible>(&crate::sampled::SIDE_AT),
            |(), lic, ()| crate::sampled::side_middle(lic),
        );
        let est = match est {
            Ok(est) => est,
            Err(never) => match never {},
        };
        let (at, stamp) = est.into_parts();
        (at, stamp.into_basis())
    }

    fn bound_in(
        &self,
        surface: &Surface,
        t: &Corners,
        boxes: &Mutex<HashMap<[u64; 4], Option<Bend>, crate::memo::WordState>>,
        sides: &crate::sampled::Sides,
        jets: Option<&crate::sampled::Jets<'_>>,
        side_at: &[f64],
    ) -> Result<Held, &'static str> {
        let [a, b, c] = t.at;
        let n = (b - a).cross(c - a);
        let g = middle(t.uv, t.pole);
        // A sampled NURBS or procedural face's sag reads the surface's jet at the middle too:
        // read once, the normal from it as [`Surface::normal`] makes it (PF4133; a procedural's
        // normal is its jet's partials crossed, the same bits, PF4310).
        let jet = (self.sampled && matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_)))
            .then(|| crate::sampled::jet_at(surface, jets, g));
        let ns = match &jet {
            Some(j) => j
                .get(1, 0)
                .zip(j.get(0, 1))
                .and_then(|(su, sv)| su.cross(sv).normalized()),
            None => surface.normal(g, [Approach::Above; 2]),
        }
        .ok_or("normal")?
        .as_vec();
        let up = n.dot(ns);
        // A triangle that folds over or leans off its surface is held only where it bends
        // less than the angle floor (PF3866): a fold is the normal turned past a right angle,
        // which, as any turn, the angle bound charges only where a facet sags more than the
        // floor (the pin's `size::Turn::exceeds`). Where a face closes on a point at an
        // angle (a blend's corner patch, its pole of second order where the two faces it
        // closes between meet) its triangles near the point are strips far thinner than
        // their bend between their corners however fine they are cut, so stand across the
        // surface: thinner than the floor there, and so held. So is one with a corner on the
        // pole (PF5168): where the face closes at a cone point (the pin's 3x2 fill, its sides
        // 8 degrees apart at the point and its limit normal turning a right angle along the
        // pole line) the strips beside the point have a corner on it, and refused there they
        // took a centroid each round, ever nearer the side, and never passed. A fold that is
        // two triangles on one place is still caught by the floor where it bends more.
        // A sampled grid holds the same folds by the bend it measures (PF4069): refused there,
        // the strips at a corner patch's point took a centroid each round and never passed.
        let folded = up <= 0.0;
        if folded && self.fold_floor <= 0.0 {
            return Err("fold");
        }
        let held = |sag| Held {
            sag,
            leans: leans(up, n),
        };
        if let Some(e) = self.edge {
            let longest = [(b - a), (c - b), (a - c)]
                .iter()
                .map(|v| v.length_squared())
                .fold(0.0, f64::max);
            if longest > e * e * (1.0 + SLACK) {
                return Err("edge");
            }
        }
        if self.sampled {
            // The sag measured, not bounded (a display mesh only, [`Grid::sampled`]): the
            // points read see [`crate::sampled::SEEN`] of the most at least, so that much of
            // the chord is what they may read, and the sag held is the reading over it. The
            // bend decides; the sag shown carries a boundary corner's edge gap, which no point
            // inside mends (PF3956, the pin's #18432), and the corners' own gaps, read whole
            // (PF4015).
            let sag =
                crate::sampled::sag_read(surface, t, jet.as_ref(), Some(sides), jets, side_at)
                    .ok_or("sag")?;
            let seen = |x: f64| x / crate::sampled::SEEN;
            // A fold held under the floor stands as it is, not leaning: it has nothing to
            // mend, and mended ([`crate::curved::refine`]'s unfold) the strips at a corner
            // patch's point only repeat (`Defect(Folded)`).
            if folded {
                return (seen(sag.bend) <= self.fold_floor)
                    .then(|| Held {
                        sag: seen(sag.shown).max(sag.edge),
                        leans: false,
                    })
                    .ok_or("fold");
            }
            return (seen(sag.bend) <= self.chord * (1.0 + SLACK))
                .then(|| held(seen(sag.shown).max(sag.edge)))
                .ok_or("sag");
        }
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for p in t.uv {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        let shape = self.shape(t.uv);
        // The cells' own bounds, then met with their quarters' ([`Grid::fine`]).
        for fine in [false, true] {
            let cells = self.bend_at(lo, hi, 0, fine);
            if let Some(sag) = self.sag(cells, self.delta, &shape)
                && self.turns(cells, &shape)
                && let Some(h) = self.unfolded(held(sag), folded, cells, &shape)
            {
                return Ok(h);
            }
        }
        // The cells' bounds are too loose for this triangle: its own box's.
        let (net, delta) = match self.read.as_deref() {
            Some(n) => (n, self.delta),
            None => net_of(surface, lo, hi).ok_or("net")?,
        };
        let key = [lo.x, lo.y, hi.x, hi.y].map(f64::to_bits);
        let mut boxes = boxes.lock().unwrap_or_else(PoisonError::into_inner);
        let bend = (*boxes
            .entry(key)
            .or_insert_with(|| match self.over(net, lo, hi) {
                Some(b) => Some(b),
                None => self.floored(net, lo, hi),
            }))
        .ok_or("bend")?;
        let sag = self.sag(bend, delta, &shape).ok_or("sag")?;
        if self.turns(bend, &shape) {
            return self.unfolded(held(sag), folded, bend, &shape).ok_or("fold");
        }
        Err("turn")
    }

    /// The sag of a triangle of shape `t` under `bend`, when it holds the chord: the less of
    /// `m R² / 2` and, each axis apart, `(q_0 w_u² + 2 q_1 w_u w_v + q_2 w_v²) / 8`, `w` its
    /// box's widths (PF1805).
    ///
    /// **Why the second.** The sag at weights `w_i` about `p` is at most `1/2 sum w_i |D²S[e_i,
    /// e_i]|`, `e_i = p_i - p` ([module docs](self)), and `|D²S[e, e]| <= q_0 e_u² + 2 q_1 |e_u
    /// e_v| + q_2 e_v²`. `sum w_i e_iu²` is the variance of the corners' `u` under the weights,
    /// at most `w_u² / 4` (Popoviciu), and `sum w_i |e_iu e_iv| <= w_u w_v / 4` by Cauchy and
    /// Schwarz. On a triangle long along a direction the surface hardly bends that far
    /// under the first, which charges the largest bend to every direction.
    ///
    /// The sag is bounded above, rounding included: `t`'s parts are ([`Grid::shape`]), and
    /// each product and sum here of positive parts adds `ε/2` at most. It holds the chord
    /// with no slack (PF2917).
    fn sag(&self, bend: Bend, delta: f64, t: &Shape) -> Option<f64> {
        const E: f64 = f64::EPSILON;
        let sag = (Self::bending(bend, t) + 2.0 * delta) * (1.0 + E);
        (sag.is_finite() && sag <= self.chord).then_some(sag)
    }

    /// `h`, for a triangle of shape `t` under `bend`, that folds over its surface where
    /// `folded`: where it bends no more than the angle floor ([`Grid::bound_in`]) it is held
    /// and not leaning (no neighbour is mended for it), and a folded one is `None` where it
    /// bends more.
    fn unfolded(&self, h: Held, folded: bool, bend: Bend, t: &Shape) -> Option<Held> {
        let under = self.floor > 0.0 && Self::bending(bend, t) <= self.floor;
        if under {
            Some(Held { leans: false, ..h })
        } else {
            (!folded).then_some(h)
        }
    }

    /// The part of [`Grid::sag`] the surface's bending makes: the triangle's sag from the
    /// net read, without the net's gap from the face. What the angle floor is held against
    /// ([`Grid::turns`]): the gap moves the net, it does not turn it.
    fn bending(bend: Bend, t: &Shape) -> f64 {
        const E: f64 = f64::EPSILON;
        let [q0, q1, q2] = bend.q;
        let (wu, wv) = t.widths;
        let axes = (q0 * wu * wu + 2.0 * q1 * wu * wv + q2 * wv * wv) / 8.0 * (1.0 + 8.0 * E);
        (0.5 * bend.m * t.r2 * (1.0 + 2.0 * E)).min(axes)
    }

    /// Whether the normal turns at most the angle bound along each side of a triangle of
    /// shape `t` under `bend`; true with no angle bound, and true where the triangle's
    /// bending sag ([`Grid::bending`]) is at most the angle floor: the pin's
    /// `size::Turn::exceeds`, a facet is divided for its turn only where it sags more than
    /// the floor. Along a side `d` it turns at most the less of `turn |d|` and `r_0 |d_u| +
    /// r_1 |d_v|`.
    fn turns(&self, bend: Bend, t: &Shape) -> bool {
        if self.floor > 0.0 && Self::bending(bend, t) <= self.floor {
            return true;
        }
        self.angle.is_none_or(|a| {
            let [r0, r1] = bend.r;
            let most = t
                .sides
                .iter()
                .map(|&(du, dv)| {
                    let even = bend.turn * hypot(du, dv);
                    let axes = (r0 * du + r1 * dv) * (1.0 + 4.0 * f64::EPSILON);
                    even.min(axes)
                })
                .fold(0.0, f64::max);
            most + 2.0 * bend.tilt <= a * (1.0 + SLACK)
        })
    }

    /// The `uv` triangle's shape in the scaled `uv`, each part bounded above, rounding
    /// included (PF2917).
    ///
    /// A difference of `uv` is rounded to within `ε/2` of itself and scaled, within `ε/2` again,
    /// so a scaled difference `d` is within `2ε` of the exact one, relatively; sums of squares
    /// of such, all positive, within `8ε`. The doubled area `u × v` cancels, so its error is
    /// charged against the products' sizes, `8ε (|u_x v_y| + |u_y v_x|)`, and its least
    /// square taken. The enclosing circle is half the longest side where the triangle is obtuse
    /// past any doubt, else its circumcircle, never the smaller ([`enclosing_squared`]).
    fn shape(&self, uv: [Point2; 3]) -> Shape {
        const E: f64 = f64::EPSILON;
        let (su, sv) = self.scale;
        let d = |p: Point2, q: Point2| ((q.x - p.x) * su, (q.y - p.y) * sv);
        let ds = [d(uv[0], uv[1]), d(uv[1], uv[2]), d(uv[2], uv[0])];
        let sides = ds.map(|(a, b)| (a.abs() * (1.0 + 2.0 * E), b.abs() * (1.0 + 2.0 * E)));
        let squared = ds.map(|(a, b)| a * a + b * b);
        let [a, b, c] = squared.map(|q| q * (1.0 + 8.0 * E));
        let [la, lb, lc] = squared.map(|q| q * (1.0 - 8.0 * E));
        let longest = a.max(b).max(c);
        let r2 = if 2.0 * la.max(lb).max(lc) >= (a + b + c) * (1.0 + 2.0 * E) {
            longest / 4.0 * (1.0 + E)
        } else {
            let ((ux, uy), (vx, vy)) = (ds[0], (-ds[2].0, -ds[2].1));
            let cr = (ux * vy - uy * vx).abs() - 8.0 * E * ((ux * vy).abs() + (uy * vx).abs());
            if cr > 0.0 {
                a * b * c * (1.0 + 4.0 * E) / (4.0 * cr * cr * (1.0 - 4.0 * E))
            } else {
                f64::INFINITY
            }
        };
        let width = |f: fn(&Point2) -> f64, s: f64| {
            let lo = uv.iter().map(f).fold(f64::INFINITY, f64::min);
            let hi = uv.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
            (hi - lo) * s * (1.0 + 2.0 * E)
        };
        let widths = (width(|p| p.x, su), width(|p| p.y, sv));
        Shape { r2, sides, widths }
    }

    /// The parameters in `(lo, hi)` where the pcurve `curve` crosses a crease, ascending, or
    /// `None` where a crossing could not be proved found. Each crease's coordinate across it
    /// is enclosed over halves of the interval ([`ISOLATE_DEPTH`] deep): a piece whose
    /// enclosure clears the line, or stays within [`SNAP`] of it (its points are moved onto
    /// it), has no crossing; a piece whose derivative across clears zero is monotone, so has
    /// one crossing at most, found by its ends' signs and bisected to the last bit (an end
    /// whose own enclosure holds the line is the crossing). The edge is sampled there, so the
    /// crease's ends are boundary points ([`Grid::constrain`]).
    pub(crate) fn crease_params(
        &self,
        curve: &scx_curve::Curve2,
        lo: f64,
        hi: f64,
    ) -> Option<Vec<f64>> {
        let mut out = Vec::new();
        if self.creases.is_empty() || lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
            return Some(out);
        }
        for &c in &self.creases {
            let span = match c.axis {
                ParamAxis::U => self.hi.x - self.lo.x,
                ParamAxis::V => self.hi.y - self.lo.y,
            };
            crossings(curve, c, SNAP * span, lo, hi, &mut out)?;
        }
        out.sort_unstable_by(f64::total_cmp);
        out.dedup();
        Some(out)
    }

    /// Keeps each crease as edges of the triangulation, so no triangle crosses one and each
    /// triangle's box holds one side's partials: the boundary points within [`SNAP`] of the
    /// box's span across a crease, or whose foot on it is their place in space to the
    /// resolution zone, moved onto it (the edges are sampled at the crossings), a
    /// pole's line cut where a crease meets it, then each stretch of the crease inside the
    /// face cut at the cells' lines and the lattice side, its pieces given as segments twice
    /// (a slit: the region's parity does not see it). Marks the face's normals sided.
    ///
    /// Errors when a crease crosses a boundary segment between its points away from a pole,
    /// and neither of the two is the crossing to the resolution ([`Grid::onto`]): the edge was
    /// not sampled there.
    pub(crate) fn constrain(&self, surface: &Surface, s: &mut Points) -> Result<(), ()> {
        if self.creases.is_empty() {
            return Ok(());
        }
        let uv_at = |s: &Points, i: u32| s.uv.get(i as usize).copied().ok_or(());
        // The points a boundary segment joins to a pole's point.
        let mut by_pole = vec![false; s.uv.len()];
        for &[a, b] in &s.segments {
            let on = |i: u32| s.pole.get(i as usize).copied().unwrap_or(false);
            for (i, j) in [(a, b), (b, a)] {
                if on(j)
                    && let Some(x) = by_pole.get_mut(i as usize)
                {
                    *x = true;
                }
            }
        }
        let index = CreaseIndex::of(&self.creases);
        for &c in &self.creases {
            let span = match c.axis {
                ParamAxis::U => self.hi.x - self.lo.x,
                ParamAxis::V => self.hi.y - self.lo.y,
            };
            let tol = SNAP * span;
            // The places of the points on the crease: an edge's samples at its crossings,
            // and each moved onto it below.
            let mut on: Vec<Point3> =
                s.uv.iter()
                    .zip(&s.at)
                    .filter(|(p, _)| c.across(**p) == c.at)
                    .map(|(_, at)| *at)
                    .collect();
            for ((((p, at), mesh), pole), by_pole) in
                s.uv.iter_mut()
                    .zip(&s.at)
                    .zip(&s.mesh)
                    .zip(&s.pole)
                    .zip(&by_pole)
            {
                if c.across(*p) == c.at {
                    continue;
                }
                let foot = c.point(c.along(*p));
                if (c.across(*p) - c.at).abs() <= tol {
                    *p = foot;
                    continue;
                }
                // A boundary point whose foot on the crease is its own place to the zone is
                // that foot, one point to the body (PF3190): an edge fitted along a crease
                // wanders across it within the zone, and left off it the slivers between
                // the crease's stretches and the edge's samples fold whatever is added. Not
                // a point on a pole's line, which is one place all along it, nor one whose
                // foot is a point on the crease already to the zone: an edge that crosses
                // the crease is sampled at the crossing, and its next sample moved there too
                // would be that point twice (PF3378).
                //
                // Nor across another crease of the same axis, nor off one (PF3866): where the
                // face narrows to a point (a blend's corner patch closing on a pole) the foot
                // on every crease near the point is its place to the zone, and the point
                // hopped crease to crease, its segments then crossing the creases it hopped.
                // The point goes to the nearest crease only, and on a face with poles a point
                // on a side of the box stays there: near a pole the side and the crease are
                // one place too, and moved, the side's samples zigzag between them. Nor a point a boundary segment
                // joins to a pole's: the pole collapses the creases' whole neighbourhood near
                // it to one place, so there every foot is the point's place to the zone and
                // says nothing of an edge along the crease; moved, its segment to the pole
                // runs off its edge across the face (PF3866).
                if mesh.is_none() || *pole || *by_pole || self.past(&index, c, *p) {
                    continue;
                }
                let place = surface.point(foot);
                if (place - *at).length() <= self.zone
                    && on.iter().all(|q| (place - *q).length() > self.zone)
                {
                    *p = foot;
                    on.push(*at);
                }
            }
        }
        // A pole's line crossed: one more point on it, the pole's.
        for &c in &self.creases {
            let mut k = 0;
            while let Some(&[a, b]) = s.segments.get(k) {
                let (p, q) = (uv_at(s, a)?, uv_at(s, b)?);
                let (x, y) = (c.across(p) - c.at, c.across(q) - c.at);
                if (x < 0.0 && y > 0.0) || (x > 0.0 && y < 0.0) {
                    let pole = |i: u32| s.pole.get(i as usize).copied().unwrap_or(false);
                    let f = x / (x - y);
                    let along = c.along(p) + (c.along(q) - c.along(p)) * f;
                    if !(pole(a) && pole(b)) {
                        self.onto(surface, c.point(along), [a, b], s)?;
                        k += 1;
                        continue;
                    }
                    let n = s.uv.len() as u32;
                    let at = *s.at.get(a as usize).ok_or(())?;
                    let mesh = *s.mesh.get(a as usize).ok_or(())?;
                    s.push(c.point(along), at, mesh, true);
                    if let Some(seg) = s.segments.get_mut(k) {
                        *seg = [a, n];
                    }
                    s.segments.push([n, b]);
                }
                k += 1;
            }
        }
        let boundary = s.segments.len();
        // Points already on a crease (lattice points, edge samples) are reused, never doubled.
        let mut placed: BTreeMap<(u64, u64), u32> = (0..)
            .zip(&s.uv)
            .filter(|&(_, p)| self.creases.iter().any(|c| c.across(*p) == c.at))
            .map(|(i, p)| (key_of(*p), i))
            .collect();
        let mut slits = Vec::new();
        for &c in &self.creases {
            // The boundary's points on the crease, along it.
            let mut ends: Vec<(f64, u32)> = Vec::new();
            for &[a, b] in s.segments.get(..boundary).unwrap_or(&[]) {
                for i in [a, b] {
                    let p = uv_at(s, i)?;
                    if c.across(p) == c.at {
                        ends.push((c.along(p), i));
                    }
                }
            }
            ends.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            ends.dedup_by_key(|e| e.1);
            for w in ends.windows(2) {
                let [(y0, i0), (y1, i1)] = *w else { continue };
                if y0.partial_cmp(&y1) != Some(core::cmp::Ordering::Less) {
                    continue;
                }
                let along_boundary = s
                    .segments
                    .get(..boundary)
                    .unwrap_or(&[])
                    .iter()
                    .any(|&[a, b]| (a, b) == (i0, i1) || (a, b) == (i1, i0));
                if along_boundary || !Self::inside_at(s, boundary, c, 0.5 * (y0 + y1)) {
                    continue;
                }
                // The stretch cut at the cells' lines across it, then at the lattice side.
                let (cuts, sc, length) = match c.axis {
                    ParamAxis::U => (&self.vs, self.mesh.1, self.hi.y - self.lo.y),
                    ParamAxis::V => (&self.us, self.mesh.0, self.hi.x - self.lo.x),
                };
                // A cut within the snap of an end is that end: a second point a rounding
                // from it makes triangles whose centroids are one point.
                let near = SNAP * length;
                // Points already on the stretch (the lattice's) are stops too, so no slit
                // passes through a point.
                let mut stops = vec![y0];
                stops.extend(
                    cuts.iter()
                        .copied()
                        .filter(|&v| v - y0 > near && y1 - v > near),
                );
                stops.extend(
                    s.uv.iter()
                        .filter(|p| c.across(**p) == c.at)
                        .map(|p| c.along(*p))
                        .filter(|&v| v > y0 && v < y1),
                );
                // And where a crease of the other axis crosses it, so the two meet at a point
                // of both, not across each other's slit (PF3866): the cells' lines hold every
                // crease on a proved grid, but a sampled grid's cells are thinned.
                stops.extend(
                    self.creases
                        .iter()
                        .filter(|d| d.axis != c.axis)
                        .map(|d| d.at)
                        .filter(|&v| v - y0 > near && y1 - v > near),
                );
                stops.sort_by(f64::total_cmp);
                stops.dedup();
                stops.push(y1);
                let mut chain = vec![i0];
                for (k, w) in stops.windows(2).enumerate() {
                    let [a, b] = *w else { continue };
                    let (p, q) = (c.point(a), c.point(b));
                    let lo = Point2::new(p.x.min(q.x), p.y.min(q.y));
                    let hi = Point2::new(p.x.max(q.x), p.y.max(q.y));
                    let side = self.side_or_span(self.bend_at(lo, hi, 1, true));
                    let n = ((b - a) * sc / side).ceil();
                    let n = if n.is_finite() && n >= 1.0 {
                        (n as u32).min(MAX_PARTS as u32 * CELL as u32)
                    } else {
                        1
                    };
                    // The stretch's first point is its end; each later stop is a point.
                    let first = u32::from(k == 0);
                    for j in first..n {
                        let along = a + (b - a) * f64::from(j) / f64::from(n);
                        let uv = c.point(along);
                        let key = key_of(uv);
                        let i = *placed.entry(key).or_insert_with(|| {
                            let i = s.uv.len() as u32;
                            s.push(uv, surface.point(uv), None, false);
                            i
                        });
                        if chain.last() != Some(&i) {
                            chain.push(i);
                        }
                    }
                }
                chain.push(i1);
                for w in chain.windows(2) {
                    if let [a, b] = *w {
                        slits.push([a, b]);
                        slits.push([a, b]);
                    }
                }
            }
        }
        s.segments.extend_from_slice(&slits);
        slits.dedup();
        s.creases.extend(slits);
        s.sided = true;
        Ok(())
    }

    /// Whether a crease of `c`'s axis other than `c` lies between `p` and `c`, ends included:
    /// one `p` is on, or one a move of `p` onto `c` would cross. On a face with poles (one
    /// that is its net, [`Grid::poles`]) the box's sides across the axis count too: they are
    /// the net's ends, where its knot lines end as at a crease.
    fn past(&self, index: &CreaseIndex, c: Crease, p: Point2) -> bool {
        let x = c.across(p);
        let (lo, hi) = match c.axis {
            ParamAxis::U => (self.lo.x, self.hi.x),
            ParamAxis::V => (self.lo.y, self.hi.y),
        };
        let between = |d: f64| d != c.at && (d - x) * (d - c.at) <= 0.0;
        (!self.poles.is_empty() && (between(lo) || between(hi))) || index.any(c, x, between)
    }

    /// Moves the end of a boundary segment that crosses a crease at `uv` onto it: the end
    /// that is there to the resolution (an edge's end vertex, whose sample on the crease the
    /// sampler dropped as the vertex itself). Within two zones: the sample was within one of
    /// the vertex, the segment's own crossing within another of the sample.
    ///
    /// # Errors
    ///
    /// When neither end is: the crease is crossed away from any sample.
    #[cold]
    fn onto(
        &self,
        surface: &Surface,
        uv: Point2,
        ends: [u32; 2],
        s: &mut Points,
    ) -> Result<(), ()> {
        let at = surface.point(uv);
        for i in ends.map(|i| i as usize) {
            let p = s.at.get(i).ok_or(())?;
            if (*p - at).length() <= 2.0 * self.zone {
                *s.uv.get_mut(i).ok_or(())? = uv;
                return Ok(());
            }
        }
        Err(())
    }

    /// Whether the point of crease `c` at `along` lies inside the face: an odd count of the
    /// first `boundary` segments crossing the ray from it across the crease, upward.
    fn inside_at(s: &Points, boundary: usize, c: Crease, along: f64) -> bool {
        let uv_at = |s: &Points, i: u32| s.uv.get(i as usize).copied();
        let mut odd = false;
        for &[a, b] in s.segments.get(..boundary).unwrap_or(&[]) {
            let (Some(p), Some(q)) = (uv_at(s, a), uv_at(s, b)) else {
                continue;
            };
            let (pa, qa) = (c.along(p), c.along(q));
            if (pa > along) != (qa > along) {
                let x = c.across(p) + (along - pa) * (c.across(q) - c.across(p)) / (qa - pa);
                if x > c.at {
                    odd = !odd;
                }
            }
        }
        odd
    }

    /// The face's inner points: a staggered lattice in each block of its box's cells, at the
    /// side the block's bend allows ([`Grid::side`]), each point clear of the boundary.
    ///
    /// A block is a run of whole cells ([`Grid::blocks`]): one cell where the cells are at
    /// least a lattice step wide, more where they are narrower. A lattice laid cell by cell
    /// gives each cell a point at least, each way, so a band of knot spans far narrower than
    /// the chord needs (a skin's close knot pairs) would be filled to its own spacing.
    /// A block's bend is the most of its cells', what [`Grid::bound`] charges a triangle across
    /// them.
    ///
    /// # Errors
    ///
    /// The count the lattice needs, at least, when it is more than a mesh indexes or more than
    /// `budget` has left (the triangulation charges a unit a point): [`too_many`] names which.
    pub(crate) fn lattice(
        &self,
        surface: &Surface,
        s: &mut Points,
        budget: &Budget,
    ) -> Result<(), f64> {
        if let Some(laid) = self.lines.as_deref() {
            return Self::crossings(&laid.lines, surface, s, budget);
        }
        let most = (budget.remaining() as f64).min(MAX_POINTS);
        let (su, sv) = self.mesh;
        let mut count = 0.0;
        let mut near: Vec<[u32; 2]> = Vec::new();
        let mut index = Rows::default();
        for (rows, columns) in self.blocks() {
            let (Some(&v0), Some(&v1)) = (self.vs.get(rows.0), self.vs.get(rows.1)) else {
                continue;
            };
            // The boundary segments that reach this band of rows, for its rows' crossings.
            near.clear();
            for &[a, b] in &s.segments {
                let (Some(p), Some(q)) = (s.uv.get(a as usize), s.uv.get(b as usize)) else {
                    continue;
                };
                if p.y.max(q.y) >= v0 && p.y.min(q.y) <= v1 {
                    near.push([a, b]);
                }
            }
            index.build(&s.uv, &near, v0, v1);
            // A band of several rows lays one row spacing across all its runs, the least any
            // of them asks for, so neighbouring runs meet on the same rows (PF2907). Laid at
            // their own spacings, runs of one deep band meet with rows apart, and the
            // triangles joining them reach across most of a row each way: where the surface's
            // `u` speed is far below the frame's they stand on edge (folded), and a centroid
            // put in one only moves the fold to its neighbour, a column a round, past the
            // rounds a face has. A band of one row keeps each run's own (its runs are cells).
            let band = if rows.1 - rows.0 > 1 {
                columns
                    .iter()
                    .map(|&(_, _, bend)| self.side(bend))
                    .fold(f64::INFINITY, f64::min)
            } else {
                f64::INFINITY
            };
            for (i0, i1, bend) in columns {
                let (Some(&u0), Some(&u1)) = (self.us.get(i0), self.us.get(i1)) else {
                    continue;
                };
                let side = self.side(bend);
                if !side.is_finite() {
                    continue;
                }
                let (du, dv) = (side / su, ROW * side.min(band) / sv);
                let (nu, nv) = (((u1 - u0) / du).ceil(), ((v1 - v0) / dv).ceil());
                count += nu * nv;
                if count.is_nan() || count > most {
                    return Err(count);
                }
                let (du, dv) = ((u1 - u0) / nu, (v1 - v0) / nv);
                let (cu, cv) = (CLEAR * du, CLEAR * dv);
                let mut row = 0.0;
                while row < nv {
                    let y = v0 + (row + 0.5) * dv;
                    for (c, yy) in [y - cv, y, y + cv].into_iter().enumerate() {
                        if let Some(buf) = s.cross.get_mut(c) {
                            buf.clear();
                        }
                        crossings_of(s, index.at(yy), yy, c);
                    }
                    let shift = if (row as u64).is_multiple_of(2) {
                        0.25
                    } else {
                        0.75
                    };
                    let near_row = index.over(y - cv, y + cv);
                    let mut k = 0.0;
                    while k < nu {
                        let x = u0 + (k + shift) * du;
                        if s.cross.iter().all(|xs| inside(xs, x, cu))
                            && clear_of(&s.uv, near_row, Point2::new(x, y), (cu, cv))
                        {
                            let uv = Point2::new(x, y);
                            s.push(uv, surface.point(uv), None, false);
                        }
                        k += 1.0;
                    }
                    row += 1.0;
                }
            }
        }
        Ok(())
    }

    /// A sampled grid's lattice ([`Grid::lattice`]): the inner crossings of its lines
    /// inside the face, each clear of the boundary by [`CLEAR`] of the
    /// lines' least gap beside it each way (the pin's grid of `mesher::uv::divide`'s lines).
    /// A direction with no inner line (a strip narrower than a side across) lays none: the
    /// face is its boundary's points, refined where the surface leaves them (the pin's strip).
    ///
    /// # Errors
    ///
    /// As [`Grid::lattice`].
    fn crossings(
        [us, vs]: &[Vec<f64>; 2],
        surface: &Surface,
        s: &mut Points,
        budget: &Budget,
    ) -> Result<(), f64> {
        let most = (budget.remaining() as f64).min(MAX_POINTS);
        let inner = |xs: &[f64]| xs.len().saturating_sub(2) as f64;
        let count = inner(us) * inner(vs);
        if count.is_nan() || count > most {
            return Err(count);
        }
        let (Some(&v0), Some(&v1)) = (vs.first(), vs.last()) else {
            return Ok(());
        };
        if count == 0.0 {
            return Ok(());
        }
        // The least gap beside each line, for its clearance.
        let gaps = |xs: &[f64]| -> Vec<f64> {
            (1..xs.len().saturating_sub(1))
                .map(|i| match (xs.get(i - 1), xs.get(i), xs.get(i + 1)) {
                    (Some(a), Some(b), Some(c)) => (b - a).min(c - b),
                    _ => 0.0,
                })
                .collect()
        };
        let (gu, gv) = (gaps(us), gaps(vs));
        let mut known = crate::curved::Samples::new(s, surface);
        let mut near: Vec<[u32; 2]> = Vec::new();
        for &[a, b] in &s.segments {
            let (Some(p), Some(q)) = (s.uv.get(a as usize), s.uv.get(b as usize)) else {
                continue;
            };
            if p.y.max(q.y) >= v0 && p.y.min(q.y) <= v1 {
                near.push([a, b]);
            }
        }
        let mut index = Rows::default();
        index.build(&s.uv, &near, v0, v1);
        for (&y, &dv) in vs.iter().skip(1).zip(&gv) {
            let cv = CLEAR * dv;
            for (c, yy) in [y - cv, y, y + cv].into_iter().enumerate() {
                if let Some(buf) = s.cross.get_mut(c) {
                    buf.clear();
                }
                crossings_of(s, index.at(yy), yy, c);
            }
            let near_row = index.over(y - cv, y + cv);
            for (&x, &du) in us.iter().skip(1).zip(&gu) {
                if s.cross.iter().all(|xs| inside(xs, x, CLEAR * du))
                    && clear_of(&s.uv, near_row, Point2::new(x, y), (CLEAR * du, cv))
                {
                    let uv = Point2::new(x, y);
                    known.push(s, uv);
                }
            }
        }
        Ok(())
    }

    /// The lattice's blocks ([`Grid::lattice`]): bands of whole rows of cells, each cut into
    /// runs of whole columns, with each run's bend, the most of its cells'. A row of cells at
    /// least a lattice step deep at its own bend is a band of its own, as before, and so is a
    /// flat one (no lattice); narrower rows are taken together until the band is [`CELL`]
    /// steps deep at its bend, or a row of its own comes. A band's columns are run the same
    /// way. A block [`CELL`] steps across rounds its count of steps up by an eighth at most,
    /// where one a step across could double it.
    fn blocks(&self) -> Vec<Band> {
        let (su, sv) = self.mesh;
        let nu = self.us.len().saturating_sub(1);
        let nv = self.vs.len().saturating_sub(1);
        let cell = |i: usize, j: usize| self.cell(j * nu + i).unwrap_or(Bend::ZERO);
        let gap = |xs: &[f64], a: usize, b: usize| match (xs.get(a), xs.get(b)) {
            (Some(&x), Some(&y)) => y - x,
            _ => 0.0,
        };
        let mut out = Vec::new();
        let mut j0 = 0;
        while j0 < nv {
            // The band: rows from `j0`, the bend over all their cells.
            let mut band = Bend::ZERO;
            let mut j1 = j0;
            while j1 < nv {
                let row = (0..nu).fold(Bend::ZERO, |b, i| b.max(cell(i, j1)));
                let step = ROW * self.side(row);
                // A flat row (no lattice of its own) or one a step deep is a band of its own.
                let alone = !step.is_finite() || gap(&self.vs, j1, j1 + 1) * sv >= step;
                if j1 > j0 && alone {
                    break;
                }
                band = band.max(row);
                j1 += 1;
                if alone || gap(&self.vs, j0, j1) * sv >= CELL * ROW * self.side(band) {
                    break;
                }
            }
            let mut columns = Vec::new();
            let mut i0 = 0;
            while i0 < nu {
                let mut run = Bend::ZERO;
                let mut i1 = i0;
                while i1 < nu {
                    let column = (j0..j1).fold(Bend::ZERO, |b, j| b.max(cell(i1, j)));
                    let step = self.side(column);
                    let alone = !step.is_finite() || gap(&self.us, i1, i1 + 1) * su >= step;
                    if i1 > i0 && alone {
                        break;
                    }
                    run = run.max(column);
                    i1 += 1;
                    if alone || gap(&self.us, i0, i1) * su >= CELL * self.side(run) {
                        break;
                    }
                }
                columns.push((i0, i1, run));
                i0 = i1;
            }
            out.push(((j0, j1), columns));
            j0 = j1;
        }
        out
    }
}

/// A band of rows of a grid's cells, `(first, past the last)`, and its runs of columns, each
/// `(first, past the last, bend)` ([`Grid::blocks`]).
type Band = ((usize, usize), Vec<(usize, usize, Bend)>);

/// The refusal for a lattice that needs `needed` points at least ([`Grid::lattice`]): the
/// budget's where it has fewer left, else the face's too fine for a mesh's index.
pub(crate) fn too_many(face: FaceIndex, needed: f64, budget: &Budget) -> TessError {
    if needed > budget.remaining() as f64 {
        TessError::Exhausted {
            limit: budget.limit(),
        }
    } else {
        TessError::Refused(TessRefusal::FaceTooFine { face, needed })
    }
}

/// The per-axis scale of `uv` that makes it about isometric at the box's centre: each axis's
/// chord across the box through the centre over its parameter span, 1 where that is 0.
///
/// The chord is a polyline of [`SCALE_STEPS`] even steps, or one per knot span the box
/// crosses along that axis (`spans`) where it crosses more. A step longer than a span can
/// skip a turn: across a screw wall of many turns, eight steps a turn or more apart each
/// land near where they began, the chord is a fraction of the wall's length, and the
/// lattice, cut in the shrunken `uv`, is far finer than the bounds need (SolidCraft's thread
/// run-out band, one face per wall since `PF1713`). The scale is the triangulation's frame,
/// never a bound: every bound is read in whatever scaled `uv` it is.
// perf: one surface point per knot span crossed past eight, per axis, per face.
fn scale(
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    (spans_u, spans_v): (usize, usize),
) -> Option<(f64, f64)> {
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let along = |a: Point2, b: Point2, span: f64, spans: usize| {
        let n = u32::try_from(spans.max(SCALE_STEPS)).unwrap_or(u32::MAX);
        let mut len = 0.0;
        let mut prev = surface.point(a);
        for k in 1..=n {
            let f = f64::from(k) / f64::from(n);
            let p = surface.point(Point2::new(a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f));
            len += (p - prev).length();
            prev = p;
        }
        let s = len / span;
        if s.is_finite() && s > 0.0 { s } else { 1.0 }
    };
    let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
    if !(du > 0.0 && dv > 0.0) {
        return None;
    }
    let su = along(
        Point2::new(lo.x, mid.y),
        Point2::new(hi.x, mid.y),
        du,
        spans_u,
    );
    let sv = along(
        Point2::new(mid.x, lo.y),
        Point2::new(mid.x, hi.y),
        dv,
        spans_v,
    );
    Some((su, sv))
}

/// The largest edge-parameter step over `[lo, hi]` that keeps the pcurve `curve`'s segments
/// within `side` in the face's scaled `uv`, from enclosures of its first derivative over
/// [`PIECES`] pieces: the least step over them.
pub(crate) fn step(grid: &Grid, curve: &scx_curve::Curve2, lo: f64, hi: f64) -> f64 {
    cut(lo, hi)
        .map(|(a, b)| piece_step(grid, curve, a, b))
        .fold(f64::INFINITY, f64::min)
}

/// An edge-parameter step that holds over `[lo, hi]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Step {
    pub(crate) lo: f64,
    pub(crate) hi: f64,
    /// The largest step there, infinite for none.
    pub(crate) most: f64,
}

/// The pieces [`step`] reads a pcurve over.
const PIECES: u32 = 16;

/// `[lo, hi]` cut into [`PIECES`] even pieces, from `lo` to `hi` exactly, leaving out any that
/// rounding makes empty.
fn cut(lo: f64, hi: f64) -> impl Iterator<Item = (f64, f64)> {
    let at = move |k: u32| {
        if k == PIECES {
            hi
        } else {
            lo + (hi - lo) * f64::from(k) / f64::from(PIECES)
        }
    };
    (0..PIECES)
        .map(move |k| (at(k), at(k + 1)))
        .filter(|(a, b)| a.partial_cmp(b) == Some(core::cmp::Ordering::Less))
}

/// The largest edge-parameter step on `[a, b]` that keeps the pcurve `curve`'s segments inside
/// it within `side` in the face's scaled `uv` there, from enclosures of its point and first
/// derivative over it; infinite where the derivative is zero.
fn piece_step(grid: &Grid, curve: &scx_curve::Curve2, a: f64, b: f64) -> f64 {
    let at = |lo, hi| Some(grid.bend_at(lo, hi, 1, true));
    piece_step_by(grid, &curve.enclose_jet_over(a, b), at).unwrap_or(f64::INFINITY)
}

/// [`piece_step`], `None` where a cell it reads has no bound ([`Cells::OnAsk`]).
fn piece_step_read(grid: &Grid, curve: &scx_curve::Curve2, a: f64, b: f64) -> Option<f64> {
    let j = curve.enclose_jet_over(a, b);
    let step = piece_step_by(grid, &j, |lo, hi| grid.bend_read(lo, hi, 1, true))?;
    // A sampled grid's one bend is its sharpest anywhere: where its lattice's lines run
    // wider than that, so may the edge (PF3401).
    Some(
        grid.lines
            .as_deref()
            .map_or(step, |laid| step.max(lined_step(laid, &j))),
    )
}

/// A sampled lattice's step for a pcurve piece enclosed by `j` (PF3401): its segments no
/// wider in `u` than the narrowest interval between the lattice's `u` lines over the piece's
/// box (one more each way), nor in `v` than its `v` lines', so the lattice meets its edges at
/// its own spacing there. Each direction's lines are divided where the face needs them
/// ([`crate::sampled::Reads::divide`]); the face's one bend ([`Grid::sampled`]) would hold the
/// whole edge to the face's sharpest bend, its flat stretches included. Infinite where the
/// pcurve does not move.
fn lined_step(laid: &Laid, j: &CurveJet2<1, Ivl>) -> f64 {
    let [d] = j.d;
    let p = j.point;
    let narrowest = |lines: &[f64], lo: f64, hi: f64| {
        let (i0, i1) = Grid::range(lines, lo, hi);
        let n = lines.len().saturating_sub(1);
        let (i0, i1) = (i0.saturating_sub(1), (i1 + 1).min(n));
        lines
            .get(i0..=i1)
            .unwrap_or_default()
            .windows(2)
            .filter_map(|w| match *w {
                [x, y] if y > x => Some(y - x),
                _ => None,
            })
            .fold(f64::INFINITY, f64::min)
    };
    let [us, vs] = &laid.lines;
    let per = |w: f64, m: f64| {
        if m > 0.0 {
            w / (m * (1.0 + 4.0 * f64::EPSILON))
        } else {
            f64::INFINITY
        }
    };
    per(narrowest(us, p.x.lo, p.x.hi), d.x.mag()).min(per(narrowest(vs, p.y.lo, p.y.hi), d.y.mag()))
}

/// [`piece_step`] with the cells' bounds over a box read by `bend`.
fn piece_step_by(
    grid: &Grid,
    j: &CurveJet2<1, Ivl>,
    bend: impl Fn(Point2, Point2) -> Option<Bend>,
) -> Option<f64> {
    let (su, sv) = grid.mesh;
    let [d] = j.d;
    let p = j.point;
    let side = grid.side_or_span(bend(
        Point2::new(p.x.lo, p.y.lo),
        Point2::new(p.x.hi, p.y.hi),
    )?);
    let q = hypot(d.x.mag() * su, d.y.mag() * sv) * (1.0 + 4.0 * f64::EPSILON);
    Some(if q > 0.0 { side / q } else { f64::INFINITY })
}

/// The segments a step of `most` asks for over `[a, b]`, unrounded.
fn asked(a: f64, b: f64, most: f64) -> f64 {
    ((b - a) / most).ceil()
}

/// The largest edge-parameter steps that keep the pcurve `curve`'s segments inside each
/// interval within `side` in the face's scaled `uv` there (PF2649): [`step`]'s pieces, each
/// cut again into [`PIECES`] while it asks for more segments than that and its parts' own
/// steps ask for fewer in all. A face whose grid is fine only near one end of the edge asks
/// for short segments only there. A part's step is the larger of its own and its piece's,
/// both holding over it.
pub(crate) fn steps(grid: &Grid, curve: &scx_curve::Curve2, lo: f64, hi: f64) -> Option<Vec<Step>> {
    let mut out = Vec::with_capacity(PIECES as usize);
    for (a, b) in cut(lo, hi) {
        finer(
            grid,
            curve,
            a,
            b,
            piece_step_read(grid, curve, a, b)?,
            &mut out,
        )?;
    }
    Some(out)
}

/// `[a, b]` with step `most` to `out`, or its parts as [`steps`] cuts them; `None` where a
/// cell read has no bound.
fn finer(
    grid: &Grid,
    curve: &scx_curve::Curve2,
    a: f64,
    b: f64,
    most: f64,
    out: &mut Vec<Step>,
) -> Option<()> {
    let whole = asked(a, b, most);
    if whole > f64::from(PIECES) {
        let parts = cut(a, b)
            .map(|(c, d)| Some((c, d, piece_step_read(grid, curve, c, d)?.max(most))))
            .collect::<Option<Vec<(f64, f64, f64)>>>()?;
        if parts.iter().map(|&(c, d, m)| asked(c, d, m)).sum::<f64>() < whole {
            for (c, d, m) in parts {
                finer(grid, curve, c, d, m, out)?;
            }
            return Some(());
        }
    }
    out.push(Step { lo: a, hi: b, most });
    Some(())
}

/// A cell row's boundary segments by height (PF2627): the row `[v0, v1]` cut into even bands,
/// each band holding every segment whose `y` extent meets it, so the segments that cross a
/// line at `y` are among its band's. A lattice row asks for its band's alone, where it read
/// every segment that reaches the cell row: a coil's face (16,348 cells along four rows, 21,830
/// boundary segments) scanned 1.8 billion segments for its 327,000 lattice rows.
///
/// The bands are as many as the segments, halved while a segment held in many bands (one that
/// runs across the row) would take more than [`BAND_SHARE`] entries a segment.
#[derive(Default)]
struct Rows {
    lo: f64,
    /// Bands per unit of `y`.
    per: f64,
    /// Where each band's segments start in `held`, and one past the last band's end.
    starts: Vec<usize>,
    held: Vec<[u32; 2]>,
}

/// The most entries a segment, on average, a [`Rows`] index keeps before it halves its bands.
// perf: a memory bound on the index, not a tolerance: its answers are the same at any count.
const BAND_SHARE: usize = 4;

impl Rows {
    /// The index of the segments `near` over the row `[v0, v1]`, points from `uv`.
    fn build(&mut self, uv: &[Point2], near: &[[u32; 2]], v0: f64, v1: f64) {
        let span = |seg: &[u32; 2]| {
            let (p, q) = (uv.get(seg[0] as usize)?, uv.get(seg[1] as usize)?);
            Some((p.y.min(q.y), p.y.max(q.y)))
        };
        let mut bands = near.len().max(1);
        loop {
            self.lo = v0;
            self.per = if v1 > v0 {
                bands as f64 / (v1 - v0)
            } else {
                0.0
            };
            let total: usize = near
                .iter()
                .filter_map(span)
                .map(|(a, b)| self.band(b, bands) + 1 - self.band(a, bands))
                .sum();
            if total <= BAND_SHARE * near.len().max(1) || bands == 1 {
                break;
            }
            bands /= 2;
        }
        self.starts.clear();
        self.starts.resize(bands + 1, 0);
        for (a, b) in near.iter().filter_map(span) {
            for k in self.band(a, bands)..=self.band(b, bands) {
                if let Some(n) = self.starts.get_mut(k + 1) {
                    *n += 1;
                }
            }
        }
        for k in 0..bands {
            let before = self.starts.get(k).copied().unwrap_or(0);
            if let Some(n) = self.starts.get_mut(k + 1) {
                *n += before;
            }
        }
        self.held.clear();
        self.held
            .resize(self.starts.last().copied().unwrap_or(0), [0, 0]);
        let mut fill = self.starts.clone();
        for seg in near {
            let Some((a, b)) = span(seg) else { continue };
            for k in self.band(a, bands)..=self.band(b, bands) {
                if let Some(at) = fill.get_mut(k)
                    && let Some(slot) = self.held.get_mut(*at)
                {
                    *slot = *seg;
                    *at += 1;
                }
            }
        }
    }

    /// The band of height `y`, clamped to the row's: monotone in `y`, so a segment whose `y`
    /// extent holds `y` is held in `y`'s band.
    fn band(&self, y: f64, bands: usize) -> usize {
        let k = ((y - self.lo) * self.per).floor();
        if k >= 1.0 {
            (k as usize).min(bands - 1)
        } else {
            0
        }
    }

    /// The segments of the bands from `y0`'s to `y1`'s (a segment held in several once for
    /// each): every segment whose `y` extent meets `[y0, y1]` among them ([`clear_of`]).
    fn over(&self, y0: f64, y1: f64) -> &[[u32; 2]] {
        let bands = self.starts.len().saturating_sub(1).max(1);
        let (k0, k1) = (self.band(y0, bands), self.band(y1, bands));
        match (self.starts.get(k0), self.starts.get(k1 + 1)) {
            (Some(&a), Some(&b)) if a <= b => self.held.get(a..b).unwrap_or_default(),
            _ => &[],
        }
    }

    /// The segments of `y`'s band: every segment that crosses the line at `y` among them.
    fn at(&self, y: f64) -> &[[u32; 2]] {
        let bands = self.starts.len().saturating_sub(1).max(1);
        let k = self.band(y, bands);
        match (self.starts.get(k), self.starts.get(k + 1)) {
            (Some(&a), Some(&b)) => self.held.get(a..b).unwrap_or_default(),
            _ => &[],
        }
    }
}

/// The `x` where the segments `near` cross the line at `y`, ascending, into `s.cross[c]`.
fn crossings_of(s: &mut Points, near: &[[u32; 2]], y: f64, c: usize) {
    let Points { uv, cross, .. } = s;
    let Some(buf) = cross.get_mut(c) else {
        return;
    };
    for &[a, b] in near {
        let (Some(p), Some(q)) = (uv.get(a as usize), uv.get(b as usize)) else {
            continue;
        };
        if (p.y > y) != (q.y > y) {
            buf.push(p.x + (y - p.y) * (q.x - p.x) / (q.y - p.y));
        }
    }
    buf.sort_unstable_by(f64::total_cmp);
}

/// A point's exact place as a map key; `+ 0.0` makes `-0.0` and `0.0` one key, as they
/// are one point.
fn key_of(p: Point2) -> (u64, u64) {
    ((p.x + 0.0).to_bits(), (p.y + 0.0).to_bits())
}

/// The crossings of the line `c` by `curve` in `(lo, hi)`, pushed onto `out` (see
/// [`Grid::crease_params`]); `None` where one could not be proved found. Neighbouring pieces
/// within `tol` of the line are one stretch, whose points are moved onto it: it has one
/// crossing where the curve leaves it on the other side (an inflection on the line), and none
/// where it touches an end of `[lo, hi]`, which is a point already.
fn crossings(
    curve: &scx_curve::Curve2,
    c: Crease,
    tol: f64,
    lo: f64,
    hi: f64,
    out: &mut Vec<f64>,
) -> Option<()> {
    let across = |p: Point2<Ivl>| {
        let x = match c.axis {
            ParamAxis::U => p.x,
            ParamAxis::V => p.y,
        };
        x - Ivl::new(c.at, c.at)
    };
    let holds_zero = |x: Ivl| !(x.lo > 0.0 || x.hi < 0.0);
    let f = |t: f64| c.across(curve.point(t)) - c.at;
    let pass = |(a, b): (f64, f64), out: &mut Vec<f64>| {
        let (fa, fb) = (f(a), f(b));
        if a > lo && b < hi && ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0)) {
            out.push(bisect(f, a, b));
        }
    };
    // The stretch within `tol` so far: the pieces come in ascending order.
    let mut stretch: Option<(f64, f64)> = None;
    let mut stack = vec![(lo, hi, 0u32)];
    while let Some((a, b, depth)) = stack.pop() {
        let g = across(curve.enclose_over(a, b));
        if g.lo >= -tol && g.hi <= tol {
            stretch = Some((stretch.map_or(a, |s| s.0), b));
            continue;
        }
        if !holds_zero(g) {
            if let Some(s) = stretch.take() {
                pass(s, out);
            }
            continue;
        }
        let d = curve.enclose_jet_over(a, b).d[0];
        let dg = match c.axis {
            ParamAxis::U => d.x,
            ParamAxis::V => d.y,
        };
        if !holds_zero(dg) {
            if let Some(s) = stretch.take() {
                pass(s, out);
            }
            let end = |t: f64| across(curve.point_over(Ivl::new(t, t)));
            let (ga, gb) = (end(a), end(b));
            if holds_zero(ga) || holds_zero(gb) {
                out.extend(
                    [a, b]
                        .into_iter()
                        .zip([ga, gb])
                        .filter_map(|(t, g)| (holds_zero(g) && t > lo && t < hi).then_some(t)),
                );
            } else if (ga.hi < 0.0) != (gb.hi < 0.0) {
                let t = bisect(f, a, b);
                if t > lo && t < hi {
                    out.push(t);
                }
            }
            continue;
        }
        let mid = 0.5 * (a + b);
        if depth == ISOLATE_DEPTH || !(a < mid && mid < b) {
            return None;
        }
        stack.push((mid, b, depth + 1));
        stack.push((a, mid, depth + 1));
    }
    // A stretch still open reaches `hi`, a point already.
    Some(())
}

/// The root of `f` between `a` and `b`, whose values there have opposite signs: bisected to
/// the last bit, the end of the last bracket with the smaller `|f|`.
fn bisect(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (mut x, mut y, mut fx, mut fy) = (a, b, f(a), f(b));
    loop {
        let m = 0.5 * (x + y);
        if m <= x || m >= y {
            break;
        }
        let fm = f(m);
        if fm == 0.0 {
            return m;
        }
        if (fm < 0.0) == (fx < 0.0) {
            (x, fx) = (m, fm);
        } else {
            (y, fy) = (m, fm);
        }
    }
    if fx.abs() <= fy.abs() { x } else { y }
}

mod reach;

/// The refinement cap of a face in a plan under `mode`, by the bound site of
/// [`Owed::ThinnedGrid`](scx_num::cert::Owed::ThinnedGrid) (rows PF4324, PF4476): none (the
/// chord is held, as many points as it asks, a face that cannot hold it refused) where the mode
/// proves or the face is not `sampled`; the pin's [`crate::sampled::MAX_REFINE`] where the Sample arm takes a
/// sampled face ([`crate::sampled::capped`]), with the site's mark. A sampled face is a NURBS or procedural
/// face's sampled grid or an analytic face's sampled bound (`curved::sampled_bound`, PF4407):
/// the pin's `mesher::sag::refine` refines every face so and never refuses one.
pub(crate) fn refine_cap(mode: Proofs, sampled: bool) -> (Option<usize>, Option<Basis>) {
    let est = mode.fork_bound_when(
        BoundSite::ThinnedGrid,
        &mut (),
        (),
        |(), ()| Ok::<_, Infallible>(sampled),
        |(), ()| Ok(None),
        |(), lic, ()| crate::sampled::capped(lic),
    );
    let est = match est {
        Ok(est) => est,
        Err(never) => match never {},
    };
    let (most, stamp) = est.into_parts();
    (most, stamp.into_basis())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// PF1784: [`least_stretch`] stays under the least eigenvalue of the first fundamental
    /// form of every pair of partials its enclosures hold, and on point enclosures it is that
    /// eigenvalue to rounding: the turn's divisor `det / tr` it replaced was as low as half.
    #[test]
    fn the_least_stretch_holds_the_forms_least_eigenvalue() {
        let point = |v: [f64; 3]| v.map(|c| Ivl::new(c, c));
        let least = |a: [f64; 3], b: [f64; 3]| {
            let dot = |x: [f64; 3], y: [f64; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
            let (e, f, h) = (dot(a, a), dot(a, b), dot(b, b));
            0.5 * (e + h) - hypot(0.5 * (e - h), f)
        };
        let det = |a: [f64; 3], b: [f64; 3]| {
            let n = [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ];
            n[0] * n[0] + n[1] * n[1] + n[2] * n[2]
        };
        for (a, b) in [
            ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            ([1.0, 0.0, 0.2], [0.3, 1.0, -0.1]),
            ([4.0, 0.5, 0.0], [0.2, 0.25, 1.0]),
        ] {
            let exact = least(a, b);
            let got = least_stretch(point(a), point(b), det(a, b) * (1.0 - 1e-12));
            assert!(
                got <= exact && got >= exact * (1.0 - 1e-9),
                "{a:?} {b:?}: {got} vs {exact}"
            );
            // Wider enclosures: still under each pair at their corners.
            let wide = |v: [f64; 3]| v.map(|c| Ivl::new(c - 0.05, c + 0.05));
            let corners = [-0.05, 0.05];
            let mut lowest = f64::INFINITY;
            for i in 0..64 {
                let pick = |v: [f64; 3], k: usize| {
                    [0, 1, 2].map(|j| v[j] + corners[(i >> (j + 3 * k)) & 1])
                };
                lowest = lowest.min(least(pick(a, 0), pick(b, 1)));
            }
            let w = least_stretch(wide(a), wide(b), 0.0);
            assert!(w <= lowest, "{a:?} {b:?}: {w} over {lowest}");
        }
    }

    const LINE: Crease = Crease {
        axis: ParamAxis::V,
        at: 0.5,
    };

    /// `(t, 0.5 + (t - a)(t - b))` over `[0, 1]`, a quadratic Bézier.
    fn dip(a: f64, b: f64) -> Curve2 {
        let y0 = 0.5 + a * b;
        let pts = vec![
            [0.0, y0],
            [0.5, y0 - 0.5 * (a + b)],
            [1.0, 0.5 + (1.0 - a) * (1.0 - b)],
        ];
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    }

    fn found(curve: &Curve2) -> Option<Vec<f64>> {
        let mut out = Vec::new();
        crossings(curve, LINE, 1e-9, 0.0, 1.0, &mut out)?;
        out.sort_unstable_by(f64::total_cmp);
        Some(out)
    }

    #[test]
    fn two_crossings_inside_one_even_step_are_both_found() {
        // Both inside `[25/64, 26/64]`: even steps see no sign change.
        let t = found(&dip(0.4, 0.403)).unwrap();
        assert_eq!(t.len(), 2, "{t:?}");
        assert!(
            (t[0] - 0.4).abs() < 1e-12 && (t[1] - 0.403).abs() < 1e-12,
            "{t:?}"
        );
        let c = dip(0.4, 0.403);
        for x in t {
            assert!((c.point(x).y - 0.5).abs() < 1e-15);
        }
    }

    #[test]
    fn a_line_crosses_once_and_one_along_the_crease_never() {
        let across = Curve2::Line(Line2::new(Point2::new(0.2, 0.0), Vec2::new(0.1, 1.0)).unwrap());
        assert_eq!(found(&across).unwrap(), vec![0.5]);
        let along = Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap());
        assert_eq!(found(&along).unwrap(), Vec::<f64>::new());
    }

    /// A round's band: the curvature-continuous section of the fillets' hole-rim round (its
    /// net's degree 7 rational column, radius 1 between the plane `z = 1` and the cylinder of
    /// radius 5, weights down to 0.15), turned about `z` in `spans` exact arcs: the many short
    /// spans of the procedural round's net read around the rim (PF631,
    /// `every-hole-top-rim-r1-curvature#3` face 7).
    fn round_band(spans: usize) -> NurbsSurface<3> {
        let half = core::f64::consts::PI / spans as f64;
        let w = scx_num::fmath::cos(half);
        let mut ku = vec![0.0; 3];
        let mut dirs = Vec::new();
        let mut wu = Vec::new();
        for i in 0..spans {
            let a = 2.0 * half * i as f64;
            dirs.push([scx_num::fmath::cos(a), scx_num::fmath::sin(a)]);
            wu.push(1.0);
            let m = a + half;
            dirs.push([scx_num::fmath::cos(m) / w, scx_num::fmath::sin(m) / w]);
            wu.push(w);
            let t = (i + 1) as f64 / spans as f64;
            ku.extend([t, t]);
        }
        dirs.push([1.0, 0.0]);
        wu.push(1.0);
        ku.pop();
        ku.extend([1.0, 1.0]);
        // (radius, height, weight) of the section's control points.
        let section = [
            (6.0, 1.0, 1.0),
            (5.849_681_605_156_154, 1.0, 0.623_102_511_418_414_6),
            (5.640_346_357_213_478, 1.0, 0.321_721_193_417_390_9),
            (5.284_463_398_500_668, 1.0, 0.153_191_930_855_111_5),
            (5.0, 0.715_536_601_499_330_5, 0.153_191_930_855_111_5),
            (5.0, 0.359_653_642_786_522_4, 0.321_721_193_417_390_9),
            (5.0, 0.150_318_394_843_843_4, 0.623_102_511_418_414_6),
            (5.0, 0.0, 1.0),
        ];
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (d, &a) in dirs.iter().zip(&wu) {
            for &(r, z, b) in &section {
                points.push([r * d[0], r * d[1], z]);
                weights.push(a * b);
            }
        }
        let rows = dirs.len();
        let mut kv = vec![0.0; 8];
        kv.extend([1.0; 8]);
        NurbsSurface::new(
            KnotVector::new(2, ku).unwrap(),
            KnotVector::new(7, kv).unwrap(),
            Net::new(rows, 8, points).unwrap(),
            Some(Net::new(rows, 8, weights).unwrap()),
        )
        .unwrap()
    }

    /// A wall over a fitted arc of many short spans, its derivative turned by `turn` where
    /// a few spans a ten-thousandth long crowd near its end (as a marched blend's net has
    /// there): `(9 cos 1.3t, 9 sin 1.3t)` at `t` in `[0, 2]`, `z` from 0 to 5.
    fn turned_wall(turn: f64) -> Surface {
        let mut breaks: Vec<f64> = (0..=40).map(|i| f64::from(i) / 20.0).collect();
        breaks.splice(37..37, [1.8001, 1.8002, 1.8003]);
        let at = |t: f64| {
            let (s, c) = scx_num::fmath::sin_cos(1.3 * t);
            ([9.0 * c, 9.0 * s], [-11.7 * s, 11.7 * c])
        };
        let mut xy = vec![at(breaks[0]).0];
        let mut knots = vec![breaks[0]];
        for (i, w) in breaks.windows(2).enumerate() {
            let h = (w[1] - w[0]) / 3.0;
            let ((p, mut d), (q, e)) = (at(w[0]), at(w[1]));
            if i == 38 {
                d = [d[0] - turn * d[1] / 11.7, d[1] + turn * d[0] / 11.7];
            }
            xy.push([p[0] + h * d[0], p[1] + h * d[1]]);
            xy.push([q[0] - h * e[0], q[1] - h * e[1]]);
            xy.push(q);
            knots.extend([w[0]; 3]);
        }
        knots.extend([2.0; 4]);
        let n = xy.len();
        let pts = xy
            .iter()
            .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 5.0]])
            .collect();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                KnotVector::new(3, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(n, 2, pts).unwrap(),
                None,
            )
            .unwrap(),
        ))
    }

    /// PF4336: a merged net's boxes are charged only the moves of the stretches they meet. A
    /// derivative turned at one place moves the stretch merged across it far more than any
    /// other; charged to every box (the largest move, as before), it left no box's normal a
    /// proved turn, and every box was held to the angle by the floor alone: `hell_with_a_chamfer`'s
    /// display plan after its Fillet5, 393k triangles and 24 s under Prove for the pin's 0.3 s.
    #[test]
    fn a_merged_nets_boxes_read_the_moves_of_their_own_stretches() {
        let spec = crate::MeshTolerance::display(0.0586)
            .spec(58.6, Resolution::default())
            .unwrap();
        let box_ = (Point2::new(0.0, 0.0), Point2::new(2.0, 1.0));
        let grid = Grid::over_box(&turned_wall(2.0), box_, &spec).expect("a bound");
        assert!(grid.merged.is_some(), "the net is merged");
        // The turn's stretch is charged more than the tilt a box may read, so with the largest
        // move charged everywhere no box would have a proved turn.
        let whole = grid.apart.slopes[0] * grid.scale.0;
        let far = grid.apart_over(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        assert!(
            far.slopes[0] * grid.scale.0 < 0.1 * whole,
            "{far:?} {whole}"
        );
        // Every box off the turn's stretch has a proved turn; on it, the floor holds them.
        let runs = &grid.merged.as_ref().unwrap().runs;
        let turned = runs
            .u
            .iter()
            .find(|r| r.from < 1.8001 && r.to > 1.8003)
            .unwrap();
        let nu = grid.us.len() - 1;
        for (k, b) in grid.m.iter().enumerate() {
            let (u0, u1) = (grid.us[k % nu], grid.us[k % nu + 1]);
            let off = u1 <= turned.from || u0 >= turned.to;
            assert!(
                !off || b.get().unwrap().unwrap().turn.is_finite(),
                "{u0} {u1}"
            );
        }
        assert!(turned.to - turned.from <= 0.25, "{turned:?}");
        let cells = (grid.us.len() - 1) * (grid.vs.len() - 1);
        assert!(cells <= 400, "{cells} cells");
    }

    #[test]
    fn a_rounds_many_spans_are_cut_by_the_turn_their_section_needs() {
        // PF631: each span's box runs across the whole section, where the enclosure of the
        // normal's turning rate is far above the rate at any point; the spans were cut by it
        // to `MAX_PARTS` each way, past `MAX_CELLS`, and the face was refused.
        let surface = Surface::Nurbs(Arc::new(round_band(640)));
        let spec = crate::MeshTolerance::display(0.0586)
            .spec(58.6, Resolution::default())
            .unwrap();
        let box_ = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let grid = Grid::over_box(&surface, box_, &spec).expect("a bound");
        let cells = (grid.us.len() - 1) * (grid.vs.len() - 1);
        // 1600 x 64 cells: the section still asks for many rows, the spans for few columns.
        assert!(cells <= MAX_CELLS / 8, "{cells} cells");
    }

    /// SD12: [`Grid::tight`] ranks its halvings by `m` from the second partials alone and reads
    /// the turn only of the halves it keeps. Its parts are, to the bit, those of reading every
    /// half's bounds whole (the rule before), on a span of the round's section, where it halves.
    #[test]
    fn tight_keeps_the_halves_whole_bounds_would() {
        let net = round_band(640);
        let surface = Surface::Nurbs(Arc::new(net.clone()));
        let spec = crate::MeshTolerance::display(0.0586)
            .spec(58.6, Resolution::default())
            .unwrap();
        let box_ = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let grid = Grid::over_box(&surface, box_, &spec).expect("a bound");
        let us = cuts(&net, ParamAxis::U, 0.0, 1.0);
        let (lo, hi) = (Point2::new(us[0], 0.0), Point2::new(us[1], 1.0));
        let mut parts = Vec::new();
        grid.boxes(&net, lo, hi, DEPTH, &mut parts).unwrap();
        let first = parts.len();
        let mut whole = parts.clone();
        let m = grid.tight(&net, lo, hi, &mut parts);
        // The rule before, every half's bounds read whole.
        let (su, sv) = grid.scale;
        if grid.side(largest(&whole)) < ((hi.x - lo.x) * su).max((hi.y - lo.y) * sv) {
            for _ in 0..SPLITS {
                let at = largest(&whole).reached;
                let (worst, &(a, b, bend)) = whole
                    .iter()
                    .enumerate()
                    .max_by(|(_, x), (_, y)| x.2.m.total_cmp(&y.2.m))
                    .unwrap();
                if at >= TIGHT * TIGHT * bend.m {
                    break;
                }
                let (u, v) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
                let halves = [
                    (Point2::new(u, b.y), Point2::new(u, a.y)),
                    (Point2::new(b.x, v), Point2::new(a.x, v)),
                ]
                .into_iter()
                .filter_map(|(to, from)| {
                    Some([
                        (a, to, grid.over(&net, a, to)?),
                        (from, b, grid.over(&net, from, b)?),
                    ])
                })
                .min_by(|x, y| largest(x).m.total_cmp(&largest(y).m));
                let Some(halves) = halves else { break };
                whole.swap_remove(worst);
                whole.extend(halves);
            }
            if grid.angle.is_some() {
                grid.tight_turn(&net, lo, hi, &mut whole);
            }
        }
        assert!(parts.len() > first, "{} parts, {first} before", parts.len());
        assert_eq!(format!("{parts:?}"), format!("{whole:?}"));
        assert_eq!(m.m.to_bits(), largest(&whole).m.to_bits());
    }

    /// A coil of `turns` turns about `z`, `u` its turn (four quarter arcs a turn), `v` from
    /// radius 4 to 5, rising `pitch` a turn: a screw wall of many turns read as one face.
    fn coil(turns: usize, pitch: f64) -> Surface {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let mut ku = vec![0.0; 3];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        let quarters = 4 * turns;
        for q in 0..=2 * quarters {
            let a = core::f64::consts::FRAC_PI_4 * q as f64;
            // A quarter arc's middle point is `1 / w` out, weighted `w`.
            let (out, wt) = if q % 2 == 0 { (1.0, 1.0) } else { (1.0 / w, w) };
            let z = pitch * a / core::f64::consts::TAU;
            for r in [4.0, 5.0] {
                points.push([
                    r * out * scx_num::fmath::cos(a),
                    r * out * scx_num::fmath::sin(a),
                    z,
                ]);
                weights.push(wt);
            }
        }
        for k in 1..quarters {
            let t = k as f64 / 4.0;
            ku.extend([t, t]);
        }
        ku.extend([turns as f64; 3]);
        let rows = 2 * quarters + 1;
        let net = NurbsSurface::new(
            KnotVector::new(2, ku).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(rows, 2, points).unwrap(),
            Some(Net::new(rows, 2, weights).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// The cells read from some rows of spans before the rest are bounded (row PF2729) are
    /// no more than the grid's own, from every row or every eighth, on the round of many
    /// spans and on coils of many turns, at two chords.
    #[test]
    fn the_cells_read_from_some_rows_are_no_more_than_the_grids() {
        let round = Surface::Nurbs(Arc::new(round_band(640)));
        let one = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let mut faces = vec![(round, one, 58.6)];
        for turns in [40, 120] {
            let hi = Point2::new(turns as f64, 1.0);
            faces.push((coil(turns, 1.5), (Point2::new(0.0, 0.0), hi), 200.0));
        }
        let mut n = 0;
        for (surface, (lo, hi), size) in &faces {
            for chord in [1e-3, 2e-4] {
                let spec = crate::MeshTolerance::display(chord * size)
                    .spec(*size, Resolution::default())
                    .unwrap();
                let Some(mut grid) = Grid::over_box(surface, (*lo, *hi), &spec) else {
                    continue;
                };
                let cells = (grid.us.len() - 1) * (grid.vs.len() - 1);
                let (net, _) = net_of(surface, *lo, *hi).unwrap();
                let us = cuts(net, ParamAxis::U, lo.x, hi.x);
                let vs = cuts(net, ParamAxis::V, lo.y, hi.y);
                // The spans are bounded at aspect 1, as `Grid::on` bounds them.
                grid.set_aspect(1.0);
                for every in [1, 8] {
                    let mut known = Vec::new();
                    let mut boxes = Vec::new();
                    for (i, wu) in us.windows(2).enumerate() {
                        for wv in vs.windows(2) {
                            let (a, b) = (Point2::new(wu[0], wv[0]), Point2::new(wu[1], wv[1]));
                            known.push((i % every == 0).then(|| {
                                boxes.clear();
                                grid.boxes(net, a, b, DEPTH, &mut boxes).unwrap();
                                grid.tight(net, a, b, &mut boxes)
                            }));
                        }
                    }
                    let least = grid.cells_at_least(&us, &vs, &known);
                    assert!(least <= cells, "{chord} {every}: {least} over {cells}");
                    assert!(least >= us.len() - 1, "{chord} {every}: {least}");
                    n += 1;
                }
            }
        }
        assert!(n >= 8, "{n} grids");
    }

    /// A face of many turns is scaled for its length round, not for where eight even steps
    /// across it happen to land: at a whole number of turns a step each, they land a pitch
    /// apart, and the scale (and so the lattice's spacing along the turn) was the pitch's
    /// (SolidCraft's thread run-out band, 5.7 million triangles at chord 0.1 for 136 thousand).
    #[test]
    fn a_coil_of_many_turns_is_scaled_for_its_length_round() {
        for turns in [1, 2, 8, 16] {
            let surface = coil(turns, 1.5);
            let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(turns as f64, 1.0));
            let (net, _) = net_of(&surface, lo, hi).unwrap();
            let spans = (cuts(net, ParamAxis::U, lo.x, hi.x).len() - 1, 1);
            let (su, sv) = scale(&surface, lo, hi, spans).unwrap();
            // Round the middle radius 4.5 a turn: 2 pi 4.5 = 28.3 mm, a little less as chords.
            let round = core::f64::consts::TAU * 4.5;
            assert!(
                su > 0.9 * round && su <= 1.01 * hypot(round, 1.5),
                "{turns}: {su}"
            );
            assert!((sv - 1.0).abs() < 1e-9, "{turns}: {sv}");
        }
    }

    /// SD146: a box on a pole's line reads its second-order partials off its third-order
    /// enclosure ([`bend_over`]), which holds only if they are the bits of its own
    /// second-order enclosure. Checked on a round's net closed to a point at `u = 0` (the
    /// `rounds_close_to_a_corner` blend), and on one cut by a knot at `u = 0.5`, over boxes
    /// on and off the pole's line, across the knot, a point and a line wide.
    #[test]
    fn second_partials_read_off_the_third_are_their_own_enclosures() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let row = |x: f64, y: f64, z: f64| [[x, y, 10.0], [x, 0.0, 10.0], [x, 0.0, z]];
        let rows = [
            [[0.0, 0.0, 10.0]; 3],
            row(10.0 / 3.0, 2.0 / 3.0, 28.0 / 3.0),
            row(20.0 / 3.0, 4.0 / 3.0, 26.0 / 3.0),
            row(10.0, 2.0, 8.0),
        ];
        let one = NurbsSurface::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 3, rows.concat()).unwrap(),
            Some(Net::new(4, 3, [1.0, w, 1.0].repeat(4)).unwrap()),
        )
        .unwrap();
        let mut cut = rows.to_vec();
        cut.insert(2, row(5.0, 1.0, 9.0));
        let two = NurbsSurface::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 3, cut.concat()).unwrap(),
            Some(Net::new(5, 3, [1.0, w, 1.0].repeat(5)).unwrap()),
        )
        .unwrap();
        let boxes = [
            ((0.0, 1.0), (0.0, 1.0)),
            ((0.0, 0.25), (0.0, 0.2)),
            ((0.0, 0.5), (0.4, 0.6)),
            ((0.0, 0.7), (0.8, 1.0)),
            ((0.25, 0.75), (0.1, 0.3)),
            ((0.3, 0.3), (0.5, 0.5)),
            ((0.0, 0.0), (0.2, 0.6)),
            ((0.5, 1.0), (0.6, 0.6)),
        ];
        for net in [&one, &two] {
            for ((u0, u1), (v0, v1)) in boxes {
                let uv = [Ivl::new(u0, u1), Ivl::new(v0, v1)];
                let third = net.partials_over::<3>(uv, 0, About::Middle).unwrap();
                let own = net.partials_over::<2>(uv, 0, About::Middle).unwrap();
                let read = second_of(&third);
                for (i, j) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                    let bits = |v: [Ivl; 3]| v.map(|x| (x.lo.to_bits(), x.hi.to_bits()));
                    assert_eq!(
                        bits(read.get(i, j).unwrap()),
                        bits(own.get(i, j).unwrap()),
                        "{uv:?} ({i}, {j})"
                    );
                }
            }
        }
    }

    /// A quarter cylinder of radius 10 about `z`, `u` round it and `v` along it, one Bezier
    /// span each way: its control heights `zs` (the degree in `v` one less).
    fn quarter_cylinder(zs: &[f64]) -> Surface {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (x, y, wt) in [(10.0, 0.0, 1.0), (10.0, 10.0, w), (0.0, 10.0, 1.0)] {
            for &z in zs {
                points.push([x, y, z]);
                weights.push(wt);
            }
        }
        let n = zs.len();
        let mut kv = vec![0.0; n];
        kv.extend(vec![1.0; n]);
        let net = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(n - 1, kv).unwrap(),
            Net::new(3, n, points).unwrap(),
            Some(Net::new(3, n, weights).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// PF1808: a cylinder's length parameter run unevenly (control heights 0, 5, 90, 100)
    /// has large second partials along it, all along the face: the normal does not turn
    /// along `v`, and each cell's rate along it is nil, though its `|s_vv|` is not.
    #[test]
    fn an_uneven_parameter_along_a_cylinder_does_not_turn_its_normal() {
        let surface = quarter_cylinder(&[0.0, 5.0, 90.0, 100.0]);
        let spec = TessSpec::new(Length::from_mm(0.01), Resolution::default())
            .unwrap()
            .with_angle(20f64.to_radians())
            .unwrap();
        let box_ = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let grid = Grid::over_box(&surface, box_, &spec).expect("a bound");
        let along = grid
            .m
            .iter()
            .map(|b| b.get().unwrap().unwrap().r[1])
            .fold(0.0, f64::max);
        let svv = grid
            .m
            .iter()
            .map(|b| b.get().unwrap().unwrap().q[2])
            .fold(0.0, f64::max);
        assert!(along < 1e-9, "turn rate along v {along}");
        assert!(svv > 1e-3, "|s_vv| {svv}");
    }

    /// SD145: a cell the lattice puts one point in keeps its own bound and reads its quarters
    /// only when a step or a triangle first asks; what it reads then is the bound every cell
    /// held before, its own met with its quarters'.
    #[test]
    fn a_cells_quarters_are_read_when_first_asked_as_they_were_read_before() {
        let surface = Surface::Nurbs(Arc::new(round_band(64)));
        let spec = crate::MeshTolerance::display(0.0586)
            .spec(58.6, Resolution::default())
            .unwrap();
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let grid = Grid::over_box(&surface, (lo, hi), &spec).expect("a bound");
        let net = grid.read.as_deref().or(grid.own.as_deref()).expect("a net");
        let (nu, nv) = (grid.us.len() - 1, grid.vs.len() - 1);
        let unread = grid.fine.iter().filter(|f| f.get().is_none()).count();
        assert!(
            unread > 0 && unread < nu * nv,
            "{unread} of {} unread",
            nu * nv
        );
        // Every 16th cell, so the check stays quick.
        for k in (0..nu * nv).step_by(16) {
            let (i, j) = (k % nu, k / nu);
            let own = grid.m[k].get().unwrap().unwrap();
            let cell = (grid.us[i], grid.us[i + 1], grid.vs[j], grid.vs[j + 1]);
            let before = grid.quartered(net, cell, own);
            let read = grid.fine(i, j);
            assert_eq!(format!("{read:?}"), format!("{before:?}"), "cell {i}, {j}");
            assert!(read.m <= own.m && read.turn <= own.turn, "cell {i}, {j}");
        }
    }

    /// PF2587: on one face a triangle's own box is bounded once ([`OnFace`]). Asked again, by
    /// the same triangle or by the other triangle of its box, the bound is the one a fresh
    /// read gives, to the bit, on a round's band at the display angle; boxes small and large,
    /// so some hold on the cells' bounds, some on their own box's and some on neither.
    #[test]
    fn a_boxs_bound_asked_again_is_the_bound_read_anew() {
        let surface = Surface::Nurbs(Arc::new(round_band(64)));
        let spec = crate::MeshTolerance::display(0.0586)
            .spec(58.6, Resolution::default())
            .unwrap();
        let whole = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let grid = Grid::over_box(&surface, whole, &spec).expect("a bound");
        let on = grid.on_face(&surface);
        let tri = |uv: [Point2; 3]| Corners {
            uv,
            at: uv.map(|q| surface.point(q)),
            pole: [false; 3],
            rim: [false; 3],
            on: None,
        };
        let (mut asks, mut held) = (0, 0);
        for (k, w) in [1e-4, 1e-3, 4e-3, 2e-2, 0.1, 0.4].into_iter().enumerate() {
            for (u, v) in [(0.013, 0.2), (0.5, 0.41), (0.9 - w, 1.0 - w)] {
                let (u, v) = (u + 0.001 * k as f64, v);
                let p = |du: f64, dv: f64| Point2::new(u + du * w, v + dv * w);
                let quad = [
                    tri([p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0)]),
                    tri([p(0.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)]),
                ];
                for t in quad.iter().chain(&quad) {
                    let fresh = grid.on_face(&surface).bound(t);
                    let kept = on.bound(t);
                    assert_eq!(format!("{kept:?}"), format!("{fresh:?}"), "{:?}", t.uv);
                    asks += 1;
                    held += usize::from(kept.is_some());
                }
            }
        }
        let boxes = on.boxes.lock().map_or(0, |b| b.len());
        assert!(boxes > 0 && boxes < asks, "{boxes} boxes of {asks} asks");
        assert!(held > 0 && held < asks, "{held} held of {asks}");
    }

    /// PF1805: a quarter cylinder of radius 10 and length 100 bends round `u` only. Its
    /// lattice is drawn at an aspect that stretches it along the straight `v`, and holds
    /// under a quarter of the points of the even (aspect 1) lattice over the same cells.
    #[test]
    fn a_cylinders_lattice_is_stretched_along_its_straight_direction() {
        let surface = quarter_cylinder(&[0.0, 100.0]);
        let spec = TessSpec::new(Length::from_mm(0.01), Resolution::default())
            .unwrap()
            .with_angle(20f64.to_radians())
            .unwrap();
        let box_ = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let mut grid = Grid::over_box(&surface, box_, &spec).expect("a bound");
        // `v` reads short in the mesh frame: its lattice sides are long in space.
        assert!(grid.aspect <= 1.0 / 16.0, "aspect {}", grid.aspect);
        let ring = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let mut stretched = polygon(&surface, &ring);
        grid.lattice(&surface, &mut stretched, &Budget::unlimited())
            .unwrap();
        grid.set_aspect(1.0);
        let mut even = polygon(&surface, &ring);
        grid.lattice(&surface, &mut even, &Budget::unlimited())
            .unwrap();
        let (a, b) = (stretched.uv.len(), even.uv.len());
        assert!(4 * a < b, "{a} points stretched, {b} even");
    }

    /// PF3956: on a sampled grid a triangle with a boundary corner off the surface (an edge's
    /// point, within the edge's gap of it) is held by the surface's bend alone, read from the
    /// surface's own point at the corner's `uv` (the pin's #18432); the sag it holds with
    /// carries the gap. Read from the edge point, as before, a gap past the chord failed the
    /// triangle however small it was cut, and Z Chain Lower Mount's face 100 was refused
    /// `Refinement`. An inner corner so far off still fails: only a boundary point is read so.
    #[test]
    fn a_boundary_corner_off_the_surface_holds_by_the_bend_alone() {
        let surface = quarter_cylinder(&[0.0, 100.0]);
        let chord = 1e-3;
        let spec = TessSpec::new(Length::from_mm(chord), Resolution::default()).unwrap();
        let box_ = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let mut grid = Grid::over_box(&surface, box_, &spec).expect("a bound");
        grid.sampled = true;
        let uv = [
            Point2::new(0.4, 0.2),
            Point2::new(0.4, 0.1),
            Point2::new(0.403, 0.15),
        ];
        let mut at = uv.map(|q| surface.point(q));
        let gap = 3.0 * chord;
        let n = surface
            .normal(uv[0], [Approach::Above; 2])
            .unwrap()
            .as_vec();
        at[0] += n * gap;
        let t = |on: Option<[Point3; 3]>| Corners {
            uv,
            at,
            pole: [false; 3],
            rim: [true, false, false],
            on,
        };
        let held = Some([surface.point(uv[0]), at[1], at[2]]);
        let on = grid.on_face(&surface);
        let h = on.bound(&t(held)).expect("held by its bend");
        // What the points read see off the edge point, over what they see, is about 3/4 of the
        // gap (the side from the lifted corner is read at its quarter), less the side's own
        // chord sag across the cylinder (about 1%); the sag held is the corner's whole gap,
        // read at the corner (PF4015).
        let read = crate::sampled::sag(&surface, &t(held)).unwrap();
        let quarter = 0.75 * gap / crate::sampled::SEEN;
        let shown = read.shown / crate::sampled::SEEN;
        assert!(
            (shown - quarter).abs() <= 0.02 * quarter,
            "{shown} {quarter}"
        );
        assert!((read.edge - gap).abs() <= 1e-15, "{read:?}");
        assert_eq!(h.sag, read.edge);
        assert!(h.sag > chord);
        assert!(on.bound(&t(None)).is_none());
    }

    /// The grid of the cylinder of `a_cylinders_lattice_is_stretched_along_its_straight_direction`,
    /// `length` long, under `chord`, and its ring of `uv` corners.
    fn finer_cylinder(chord: f64, length: f64) -> (Surface, Grid) {
        let surface = quarter_cylinder(&[0.0, length]);
        let spec = TessSpec::new(Length::from_mm(chord), Resolution::default())
            .unwrap()
            .with_angle(20f64.to_radians())
            .unwrap();
        let box_ = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let grid = Grid::over_box(&surface, box_, &spec).expect("a bound");
        (surface, grid)
    }

    const RING: [(f64, f64); 4] = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];

    /// PF2432: a face is laid with every point its chord asks, past the 4e6 it was once
    /// refused at (a cap of the lattice, not of the mesh's index): the budget alone bounds it.
    #[test]
    fn a_lattice_of_more_than_four_million_points_is_laid() {
        let (surface, grid) = finer_cylinder(1e-4, 1e5);
        let mut s = polygon(&surface, &RING);
        grid.lattice(&surface, &mut s, &Budget::unlimited())
            .unwrap();
        assert!(s.uv.len() > 4_000_000, "{} points", s.uv.len());
    }

    /// PF2432: a lattice the budget cannot pay for (a unit a point, in the triangulation) is
    /// refused as the budget running out, with no more laid than the budget holds.
    #[test]
    fn a_lattice_past_the_budget_is_refused_without_laying_past_it() {
        let (surface, grid) = finer_cylinder(1e-4, 100.0);
        let mut s = polygon(&surface, &RING);
        let before = s.uv.len();
        let budget = Budget::new(1000);
        let needed = grid.lattice(&surface, &mut s, &budget).unwrap_err();
        assert!(needed > 1000.0, "{needed}");
        // Nothing past the budget is laid.
        assert!(s.uv.len() - before <= 1000, "{} laid", s.uv.len() - before);
        assert!(matches!(
            too_many(FaceIndex::new(0), needed, &budget),
            TessError::Exhausted { limit: 1000 }
        ));
        // With the budget for it the same lattice is laid.
        let mut s = polygon(&surface, &RING);
        grid.lattice(&surface, &mut s, &Budget::new(u64::MAX))
            .unwrap();
        assert!(s.uv.len() as f64 >= needed);
    }

    /// PF2872: cells far narrower than a lattice step (a skin's knot spans, a few hundred
    /// thousandths of its width each) take no more points than the same bends over wide
    /// cells: the lattice is laid over blocks of them, not one point at least each.
    #[test]
    fn narrow_cells_are_laid_as_wide_ones() {
        let (surface, wide) = finer_cylinder(0.01, 100.0);
        let mut narrow = finer_cylinder(0.01, 100.0).1;
        // Each column of cells cut into 400, each with its column's bend.
        let (nu, nv) = (wide.us.len() - 1, wide.vs.len() - 1);
        let parts = 400;
        narrow.us = (0..nu)
            .flat_map(|i| {
                let (a, b) = (wide.us[i], wide.us[i + 1]);
                (0..parts).map(move |k| a + (b - a) * k as f64 / parts as f64)
            })
            .chain([wide.us[nu]])
            .collect();
        narrow.m = (0..nv)
            .flat_map(|j| (0..nu * parts).map(move |i| (i / parts, j)))
            .map(|(i, j)| wide.m[j * nu + i].clone())
            .collect();
        let laid = |grid: &Grid| {
            let mut s = polygon(&surface, &RING);
            let before = s.uv.len();
            grid.lattice(&surface, &mut s, &Budget::unlimited())
                .unwrap();
            s.uv.len() - before
        };
        let (a, b) = (laid(&wide), laid(&narrow));
        assert!(a > 0, "no lattice");
        assert!(
            b <= a + a / 4,
            "{b} points over narrow cells, {a} over wide"
        );
        assert!(b * 2 >= a, "{b} points over narrow cells, {a} over wide");
        assert!(b < nu * parts * nv, "{b} points, one a cell at least");
    }

    /// PF2907: a band of narrow rows whose runs of columns bend apart lays one row spacing
    /// across all of them, so neighbouring runs meet on the same rows. Each run laid at its own
    /// spacing left rows apart where runs met, and the triangles joining them reached across
    /// most of a row: on SolidCraft's fuselage loft, where the skin's `u` speed is far below the
    /// frame's, they stood on edge, and refining them walked a column a round until the face was
    /// refused (`Defect(Refinement)`).
    #[test]
    fn a_bands_runs_share_its_rows() {
        let (surface, mut grid) = finer_cylinder(0.01, 100.0);
        // Each row of cells cut into 50, and every other column bent four times as much.
        let (nu, nv) = (grid.us.len() - 1, grid.vs.len() - 1);
        let parts = 50;
        let vs = grid.vs.clone();
        grid.vs = (0..nv)
            .flat_map(|j| {
                let (a, b) = (vs[j], vs[j + 1]);
                (0..parts).map(move |k| a + (b - a) * k as f64 / parts as f64)
            })
            .chain([vs[nv]])
            .collect();
        let more = |b: Bend| Bend {
            m: 4.0 * b.m,
            turn: 4.0 * b.turn,
            q: b.q.map(|x| 4.0 * x),
            r: b.r.map(|x| 4.0 * x),
            ..b
        };
        let m: Vec<Bend> = grid.m.iter().map(|b| b.get().unwrap().unwrap()).collect();
        grid.m = (0..nv * parts)
            .flat_map(|j| (0..nu).map(move |i| (i, j / parts)))
            .map(|(i, j)| {
                let b = m[j * nu + i];
                OnceCell::from(Some(if i % 2 == 1 { more(b) } else { b }))
            })
            .collect();
        let mut s = polygon(&surface, &RING);
        let before = s.uv.len();
        grid.lattice(&surface, &mut s, &Budget::unlimited())
            .unwrap();
        let laid = &s.uv[before..];
        let mut deep = 0;
        for ((j0, j1), columns) in grid.blocks() {
            if j1 - j0 < 2 {
                continue;
            }
            let (v0, v1) = (grid.vs[j0], grid.vs[j1]);
            let sides: Vec<f64> = columns.iter().map(|c| grid.side(c.2)).collect();
            if sides.iter().all(|x| *x == sides[0]) {
                continue;
            }
            deep += 1;
            let rows = |(i0, i1): (usize, usize)| {
                let (u0, u1) = (grid.us[i0], grid.us[i1]);
                let mut ys: Vec<u64> = laid
                    .iter()
                    .filter(|p| p.x >= u0 && p.x < u1 && p.y >= v0 && p.y < v1)
                    .map(|p| p.y.to_bits())
                    .collect();
                ys.sort_unstable();
                ys.dedup();
                ys
            };
            let first = rows((columns[0].0, columns[0].1));
            assert!(!first.is_empty(), "rows {j0}..{j1}: no points");
            for c in &columns[1..] {
                assert_eq!(
                    rows((c.0, c.1)),
                    first,
                    "rows {j0}..{j1}, columns {}..{}",
                    c.0,
                    c.1
                );
            }
        }
        assert!(deep > 0, "no band of several rows whose runs bend apart");
    }

    /// The unit square in space and `uv`, and its grid with the one crease `u = 0.5`.
    fn creased() -> (Surface, Grid) {
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ],
        )
        .unwrap();
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
        let spec = TessSpec::new(Length::from_mm(0.1), Resolution::default()).unwrap();
        let grid = Grid {
            chord: 0.1,
            zone: 1e-6,
            edge: None,
            ask: spec.ask(),
            angle: None,
            floor: 0.0,
            fold_floor: 0.0,
            poles: Vec::new(),
            creases: vec![Crease {
                axis: ParamAxis::U,
                at: 0.5,
            }],
            scale: (1.0, 1.0),
            aspect: 1.0,
            mesh: (1.0, 1.0),
            lo: Point2::new(0.0, 0.0),
            hi: Point2::new(1.0, 1.0),
            delta: 0.0,
            read: None,
            apart: Apart::ZERO,
            merged: None,
            us: vec![0.0, 1.0],
            vs: vec![0.0, 0.5, 1.0],
            m: vec![
                OnceCell::from(Some(Bend::ZERO)),
                OnceCell::from(Some(Bend::ZERO)),
            ],
            fine: vec![OnceCell::new(), OnceCell::new()],
            own: None,
            sampled: false,
            cap: None,
            thinned: None,
            mode: Proofs::Prove,
            reach: Memo::none(),
            asked: None,
            lines: None,
        };
        (surface, grid)
    }

    /// PF2649: a grid fine only in its first cell asks a pcurve along it for short steps only
    /// there. The steps run from end to end, each within the side over its own interval and
    /// never below the least step all along, and they ask for far fewer segments.
    #[test]
    fn a_pcurve_is_asked_for_short_steps_only_where_its_grid_is_fine() {
        let (_, mut grid) = creased();
        let cells = 64;
        grid.creases.clear();
        grid.us = (0..=cells)
            .map(|i| f64::from(i) / f64::from(cells))
            .collect();
        grid.vs = vec![0.0, 1.0];
        let tight = Bend {
            m: 1e6,
            q: [1e6; 3],
            ..Bend::ZERO
        };
        grid.m = (0..cells)
            .map(|i| OnceCell::from(Some(if i == 0 { tight } else { Bend::ZERO })))
            .collect();
        grid.fine = (0..cells).map(|_| OnceCell::new()).collect();
        let along = Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap());
        let least = step(&grid, &along, 0.0, 1.0);
        let got = steps(&grid, &along, 0.0, 1.0).unwrap();
        assert_eq!(got.first().unwrap().lo, 0.0);
        assert_eq!(got.last().unwrap().hi, 1.0);
        for w in got.windows(2) {
            assert_eq!(w[0].hi, w[1].lo);
        }
        for s in &got {
            let bend = grid.bend_at(Point2::new(s.lo, 0.5), Point2::new(s.hi, 0.5), 1, true);
            assert!(
                s.most >= least && s.most <= grid.side_or_span(bend),
                "{s:?}"
            );
        }
        let total: f64 = got.iter().map(|s| asked(s.lo, s.hi, s.most)).sum();
        let all = asked(0.0, 1.0, least);
        assert!(total * 8.0 < all, "{total} against {all}");
    }

    /// The polygon `ring` in `surface`'s `uv`, its points and its segments in turn.
    fn polygon(surface: &Surface, ring: &[(f64, f64)]) -> Points {
        let mut s = Points::default();
        let n = ring.len() as u32;
        for (i, &(x, y)) in (0u32..).zip(ring) {
            let uv = Point2::new(x, y);
            s.push(uv, surface.point(uv), Some(i), false);
            s.segments.push([i, (i + 1) % n]);
        }
        s
    }

    #[test]
    fn a_vertex_beside_a_crease_is_moved_onto_it_only_within_two_zones() {
        // The bottom edge's vertex is `off` past the crease and its sample on the crease is
        // gone, so the edge crosses it between two points.
        let (surface, grid) = creased();
        for (off, meets) in [(1.5e-6, true), (2.5e-6, false)] {
            let ring = [
                (0.0, 0.0),
                (0.5 + off, 0.0),
                (1.0, 0.0),
                (1.0, 1.0),
                (0.5, 1.0),
                (0.0, 1.0),
            ];
            let mut s = polygon(&surface, &ring);
            let at = s.at[1];
            assert_eq!(grid.constrain(&surface, &mut s).is_ok(), meets, "{off}");
            if meets {
                // Moved in `uv` alone: its point is the body's vertex.
                assert_eq!((s.uv[1].x, s.at[1]), (0.5, at));
                assert_eq!(s.uv.get(6..), Some(&[Point2::new(0.5, 0.5)][..]));
            }
        }
    }

    #[test]
    fn a_cut_a_rounding_from_a_creases_end_is_that_end() {
        // The square's top vertex is on the crease one rounding above the cells' last cut
        // `v = 1`: a point there would be a twin of the vertex, and the triangles on the two
        // would have one centroid.
        let top = 1.0 + f64::EPSILON;
        let (surface, grid) = creased();
        let ring = [
            (0.0, 0.0),
            (0.5, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.5, top),
            (0.0, 1.0),
        ];
        let mut s = polygon(&surface, &ring);
        grid.constrain(&surface, &mut s).unwrap();
        // The crease's one inner point is the cut at `v = 0.5`.
        assert_eq!(s.uv.get(6..), Some(&[Point2::new(0.5, 0.5)][..]));
    }

    #[test]
    fn an_inflection_on_the_crease_is_one_crossing() {
        // `0.5 + (t - 0.4)³`: no piece holding the root is monotone by its derivative's
        // enclosure, yet the curve changes side there.
        let y = |a: f64, b: f64, c: f64| 0.5 + (a - 0.4) * (b - 0.4) * (c - 0.4);
        let pts = vec![
            [0.0, y(0.0, 0.0, 0.0)],
            [1.0 / 3.0, y(0.0, 0.0, 1.0)],
            [2.0 / 3.0, y(0.0, 1.0, 1.0)],
            [1.0, y(1.0, 1.0, 1.0)],
        ];
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
        let t = found(&c).unwrap();
        assert_eq!(t.len(), 1, "{t:?}");
        assert!((c.point(t[0]).y - 0.5).abs() <= 1e-9);
    }

    #[test]
    fn a_crossing_within_the_snap_of_an_end_is_the_end() {
        // The line crossed `1e-10` from the start, which is moved onto it.
        let c =
            Curve2::Line(Line2::new(Point2::new(0.0, 0.5 - 1e-10), Vec2::new(1.0, 1e-10)).unwrap());
        assert_eq!(found(&c).unwrap(), Vec::<f64>::new());
    }

    #[test]
    fn a_touch_within_the_snap_is_no_crossing() {
        // `0.5 + (t - 0.4)²`: a double root; its pieces near it fall within the snap.
        assert_eq!(found(&dip(0.4, 0.4)).unwrap(), Vec::<f64>::new());
    }

    /// A net about the z axis, 32 cubic arcs round, its last row across `off` from its first
    /// but where that is a pole (`top` 0), with its period read back.
    fn round(off: f64, top: f64) -> Surface {
        let step = HALF_PI / 8.0;
        let (q, p) = scx_num::fmath::sin_cos(0.25 * step);
        let handle = 4.0 / 3.0 * q / p;
        let mut pts = Vec::new();
        for i in 0..=96 {
            // The arc's end nearest the point, and the way its handle points.
            let (end, way) = ((i + 1) / 3 % 32, [0.0, handle, -handle][i % 3]);
            let (s, c) = scx_num::fmath::sin_cos(step * end as f64);
            let (x, y) = (10.0 * (c - way * s), 10.0 * (s + way * c));
            let d = if i == 96 { off } else { 0.0 };
            for (w, z) in [(1.0, 0.0), (1.0, 5.0), (top, 10.0)] {
                pts.push([w * (x + d), w * y, z]);
            }
        }
        let knots = [0.0]
            .into_iter()
            .chain((0..=32).flat_map(|k| [f64::from(k); 3]))
            .chain([32.0]);
        let net = NurbsSurface::new(
            KnotVector::new(3, knots.collect()).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(97, 3, pts).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net.with_stated_period(ParamAxis::U).unwrap()))
    }

    #[test]
    fn a_net_past_its_cut_is_charged_what_its_end_rows_are_apart() {
        let spec = |chord| {
            TessSpec::new(Length::from_mm(chord), Resolution::default())
                .unwrap()
                .with_angle(0.2)
                .unwrap()
        };
        let uv = (Point2::new(28.0, 0.0), Point2::new(36.0, 1.0));
        // The rows apart by the stated closure: arcs merged, the net's own arcs
        // (a chord too small to merge at), and beside a pole, where the merged net has no tilt.
        // The mixed partial is unbounded where arcs are merged, and where the net's own arcs'
        // knot lines are no creases (PF1817: the arcs are C1 across them, the cut's copies
        // within `off`); beside the pole no line is waived.
        for (top, chord, unbounded) in [(1.0, 1.0, true), (1.0, 1e-3, true), (0.0, 1.0, false)] {
            let off = 5e-8;
            let g = Grid::over_box(&round(off, top), uv, &spec(chord)).unwrap();
            let least = [3.0 * off / g.scale.0, off / g.scale.1];
            for (s, l) in g.apart.slopes.iter().zip(least) {
                assert!(*s >= l, "{top} {chord}: {s} under {l}");
            }
            assert_eq!(g.apart.twist.is_infinite(), unbounded, "{top} {chord}");
            assert!(
                g.m.iter().all(|b| b.get().unwrap().unwrap().tilt > 0.0),
                "{top} {chord}"
            );
        }
        // Equal rows are charged nothing.
        let g = Grid::over_box(&round(0.0, 0.0), uv, &spec(0.1)).unwrap();
        assert_eq!(g.apart, Apart::ZERO);
    }

    /// A procedural face across its net's cut is meshed over the whole box, on the net's
    /// copies there (PF827): a revolution turned from 0.6 to 1.4 of its turn, its net closed
    /// with the turn's period. Before, the box was cut at the net's end, 1.0.
    #[test]
    fn a_procedural_face_past_its_nets_cut_is_meshed_over_the_whole_box() {
        use scx_curve::{Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_surface::Revolution;
        let g = Curve::Line(
            Line::through(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 1.0)).unwrap(),
        );
        let r = Revolution::new(
            &g,
            Extent1d::new(0.0, 1.0).unwrap(),
            Point3::ORIGIN,
            Vec3::Z,
        )
        .unwrap();
        let p = Procedural::new(r).unwrap();
        assert_eq!(p.net().period(ParamAxis::U), Some(1.0));
        let s = Surface::Procedural(Arc::new(p));
        let spec = TessSpec::new(Length::from_mm(0.01), Resolution::default()).unwrap();
        let uv = (Point2::new(0.6, 0.0), Point2::new(1.4, 1.0));
        let g = Grid::over_box(&s, uv, &spec).unwrap();
        assert_eq!(g.us.first().copied(), Some(0.6), "{:?}", g.us);
        assert_eq!(g.us.last().copied(), Some(1.4), "{:?}", g.us);
    }

    /// A cylinder of radius 10 and height 5 whose sections are four rational quarter arcs on
    /// double knots, with `bend` applied to each arc's middle control point and weight.
    fn quarter_arcs(bend: impl Fn(usize, [f64; 2], f64) -> ([f64; 2], f64)) -> NurbsSurface<3> {
        let (mut pts, mut ws) = (Vec::new(), Vec::new());
        for k in 0..9 {
            let a = core::f64::consts::FRAC_PI_4 * k as f64;
            let (r, w) = if k % 2 == 1 {
                (
                    10.0 * core::f64::consts::SQRT_2,
                    core::f64::consts::FRAC_1_SQRT_2,
                )
            } else {
                (10.0, 1.0)
            };
            let (s, c) = scx_num::fmath::sin_cos(a);
            let (xy, w) = if k % 2 == 1 {
                bend(k / 2, [r * c, r * s], w)
            } else {
                ([r * c, r * s], w)
            };
            for z in [0.0, 5.0] {
                pts.push([xy[0], xy[1], z]);
                ws.push(w);
            }
        }
        NurbsSurface::new(
            KnotVector::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
            )
            .unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 2, pts).unwrap(),
            Some(Net::new(9, 2, ws).unwrap()),
        )
        .unwrap()
    }

    /// The largest jump of `net`'s `u` partial across `u = at` over a few `v`.
    fn sampled_jump(net: &NurbsSurface<3>, at: f64) -> f64 {
        let mut most = 0.0_f64;
        for i in 0..=8 {
            let uv = [at, f64::from(i) / 8.0];
            let below = net
                .jet::<1>(uv, [Approach::Below, Approach::Above])
                .unwrap();
            let above = net
                .jet::<1>(uv, [Approach::Above, Approach::Above])
                .unwrap();
            let (l, r) = (below.get(1, 0).unwrap(), above.get(1, 0).unwrap());
            most = most.max(hypot(hypot(l[0] - r[0], l[1] - r[1]), l[2] - r[2]));
        }
        most
    }

    /// PF1817: a C0 knot line the surface is C1 across is no crease. The rational quarter
    /// arcs of a circle on double knots (a sweep's sections) are C1 in their parameter: their
    /// lines' jump bound is rounding, so none is a crease, and what they charge is a rounding
    /// share of the chord. Arcs of another speed (a middle weight changed: G1 only) or bent
    /// to a corner keep their lines as creases, and the bound holds the jump sampled from the
    /// two one-sided partials either way.
    #[test]
    fn a_knot_line_the_surface_is_smooth_across_is_no_crease() {
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(4.0, 1.0));
        let round = quarter_arcs(|_, xy, w| (xy, w));
        for at in [1.0, 2.0, 3.0] {
            let j = kink(&round, ParamAxis::U, at).unwrap();
            assert!(j < 1e-12, "{at}: {j}");
        }
        let (creases, gap, apart) = creases_of(&round, lo, hi, Some(MERGE * 0.01));
        assert!(creases.is_empty(), "{creases:?}");
        assert!(gap > 0.0 && gap < 1e-12, "{gap}");
        assert!(
            apart.slopes[0] < 1e-11 && apart.slopes[1] == 0.0,
            "{apart:?}"
        );
        // No budget (a pole in the box): every line stays.
        assert_eq!(creases_of(&round, lo, hi, None).0.len(), 3);
        // A height that is no knot has no line to bound (the knots are found by halving).
        assert_eq!(kink(&round, ParamAxis::U, 1.5), None);
        let slower = quarter_arcs(|k, xy, w| (xy, if k == 1 { 0.5 } else { w }));
        let cornered = quarter_arcs(|k, xy, w| (if k == 2 { [xy[0] * 1.5, xy[1]] } else { xy }, w));
        for (name, net) in [("slower", slower), ("cornered", cornered)] {
            let (creases, gap, _) = creases_of(&net, lo, hi, Some(MERGE * 0.01));
            assert_eq!(creases.len(), 3, "{name}");
            assert_eq!(gap, 0.0, "{name}");
            for at in [1.0, 2.0, 3.0] {
                let (j, seen) = (
                    kink(&net, ParamAxis::U, at).unwrap(),
                    sampled_jump(&net, at),
                );
                assert!(j >= seen, "{name} {at}: bound {j} under {seen}");
            }
            let worst = [1.0, 2.0, 3.0].map(|at| sampled_jump(&net, at));
            assert!(worst.iter().any(|&w| w > 1.0), "{name}: {worst:?}");
        }
    }

    /// PF4450: a sampled grid keeps only the C0 knot lines the surface folds across by more
    /// than the turning bound, as the pin's display mesher, which has no crease pass. The
    /// slower arcs are G1 at every line (only their speed jumps): none stays. The cornered
    /// arc turns its start tangent by atan(1/2), about 26.6 degrees, past the display's 20
    /// at `u = 2`; at `u = 3` its end tangent is still along the next arc's, so only `u = 2`
    /// stays. With no turning bound every line stays, as before.
    #[test]
    fn a_sampled_grid_keeps_only_the_knot_lines_the_surface_folds_across() {
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(4.0, 1.0));
        let angle = Some(crate::DISPLAY_ANGLE);
        let slower = quarter_arcs(|k, xy, w| (xy, if k == 1 { 0.5 } else { w }));
        let cornered = quarter_arcs(|k, xy, w| (if k == 2 { [xy[0] * 1.5, xy[1]] } else { xy }, w));
        let lines = |net: &NurbsSurface<3>| creases_of(net, lo, hi, Some(MERGE * 0.01)).0;
        assert!(folds(&slower, lines(&slower), lo, hi, angle).is_empty());
        let kept = folds(&cornered, lines(&cornered), lo, hi, angle);
        assert_eq!(
            kept.iter().map(|c| c.at).collect::<Vec<_>>(),
            [2.0],
            "{kept:?}"
        );
        // Under a bound past the corner's turn, it is no fold either.
        assert!(folds(&cornered, lines(&cornered), lo, hi, Some(0.5)).is_empty());
        assert_eq!(folds(&cornered, lines(&cornered), lo, hi, None).len(), 3);
    }

    /// PF2627: a row's band index holds, at every height, every segment that crosses it, so a
    /// lattice row reads the same crossings from its band as from the whole row's segments.
    /// Long segments (across the row) and short ones (a coil's boundary) both, to the row's
    /// ends and past them.
    #[test]
    fn a_rows_band_holds_every_segment_that_crosses_its_height() {
        let (v0, v1) = (2.0, 3.0);
        let mut uv = Vec::new();
        let mut near = Vec::new();
        let mut seed = 0x2627_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 11) as f64 / (1_u64 << 53) as f64
        };
        for k in 0..600_u32 {
            let y = v0 - 0.1 + 1.2 * next();
            let dy = if k % 10 == 0 { next() } else { 0.004 * next() };
            uv.push(Point2::new(next(), y));
            uv.push(Point2::new(next(), y + if k % 2 == 0 { dy } else { -dy }));
            near.push([2 * k, 2 * k + 1]);
        }
        let mut rows = Rows::default();
        rows.build(&uv, &near, v0, v1);
        let bands = rows.starts.len() - 1;
        assert!(bands > 16, "{bands}");
        assert!(
            rows.held.len() <= BAND_SHARE * near.len(),
            "{}",
            rows.held.len()
        );
        for i in 0..=4000 {
            let y = v0 + (v1 - v0) * f64::from(i) / 4000.0;
            let band = rows.at(y);
            for seg in &near {
                let (p, q) = (uv[seg[0] as usize], uv[seg[1] as usize]);
                if p.y.min(q.y) <= y && y <= p.y.max(q.y) {
                    assert!(band.contains(seg), "{y}: {seg:?} missing");
                }
            }
            assert!(band.len() < near.len() / 4, "{y}: {}", band.len());
        }
    }

    /// The lines across `[lo, hi]` a pcurve might run along: each side, the two middles and
    /// the two diagonals.
    fn lines_across(lo: Point2, hi: Point2) -> Vec<Curve2> {
        let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        let line = |a: Point2, b: Point2| Curve2::Line(Line2::new(a, b - a).unwrap());
        vec![
            line(lo, Point2::new(hi.x, lo.y)),
            line(Point2::new(hi.x, lo.y), hi),
            line(hi, Point2::new(lo.x, hi.y)),
            line(Point2::new(lo.x, hi.y), lo),
            line(Point2::new(lo.x, mid.y), Point2::new(hi.x, mid.y)),
            line(Point2::new(mid.x, lo.y), Point2::new(mid.x, hi.y)),
            line(lo, hi),
            line(Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y)),
        ]
    }

    /// PF2886: a grid whose cells are bounded when read gives every pcurve the steps of the
    /// grid bounded whole, bit for bit, reading only the cells along it; read whole, its cells
    /// and their quarters are the eager grid's. On the round band (rational, many spans, under
    /// the display angle) and a quarter cylinder run unevenly.
    #[test]
    fn cells_bounded_when_read_give_the_eager_grids_steps_and_bounds() {
        let display = crate::MeshTolerance::display(0.0586)
            .spec(58.6, Resolution::default())
            .unwrap();
        let chord = TessSpec::new(Length::from_mm(0.01), Resolution::default()).unwrap();
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        for (name, surface, spec) in [
            ("band", Surface::Nurbs(Arc::new(round_band(64))), &display),
            (
                "cylinder",
                quarter_cylinder(&[0.0, 5.0, 90.0, 100.0]),
                &chord,
            ),
        ] {
            let eager = Grid::over_box_as(&surface, (lo, hi), spec, Cells::Eager).unwrap();
            let asked = Grid::over_box_as(&surface, (lo, hi), spec, Cells::OnAsk).unwrap();
            assert!(eager.asked.is_none() && asked.asked.is_some(), "{name}");
            assert_eq!(asked.us, eager.us, "{name}");
            assert_eq!(asked.vs, eager.vs, "{name}");
            let unread = asked.m.iter().filter(|c| c.get().is_none()).count();
            assert_eq!(unread, asked.m.len(), "{name}: none bounded before a read");
            for c in lines_across(lo, hi) {
                let (a, b) = (
                    steps(&eager, &c, 0.0, 1.0).unwrap(),
                    steps(&asked, &c, 0.0, 1.0).unwrap(),
                );
                assert_eq!(format!("{a:?}"), format!("{b:?}"), "{name}");
            }
            // One side alone reads only the cells along it.
            let side = Grid::over_box_as(&surface, (lo, hi), spec, Cells::OnAsk).unwrap();
            let low = Curve2::Line(Line2::new(lo, Vec2::new(1.0, 0.0)).unwrap());
            assert_eq!(
                format!("{:?}", steps(&side, &low, 0.0, 1.0)),
                format!("{:?}", steps(&eager, &low, 0.0, 1.0)),
                "{name}"
            );
            let read = side.m.iter().filter(|c| c.get().is_some()).count();
            assert!(
                read < side.m.len(),
                "{name}: {read} of {} read",
                side.m.len()
            );
            let nu = asked.us.len() - 1;
            for k in 0..asked.m.len() {
                assert_eq!(
                    format!("{:?}", asked.cell(k)),
                    format!("{:?}", eager.cell(k)),
                    "{name} cell {k}"
                );
                let (i, j) = (k % nu, k / nu);
                assert_eq!(
                    format!("{:?}", asked.fine(i, j)),
                    format!("{:?}", eager.fine(i, j)),
                    "{name} cell {k}"
                );
            }
        }
    }

    /// PF2886: a cell with no bound refuses only the pcurves whose steps read it, and the whole
    /// grid a mesh reads. One cell of the band's grid is given no bound (as a cell whose
    /// enclosures all fail reads): a pcurve across it has no steps, one along the far side has
    /// the eager grid's, and the grid bounded whole ([`Cells::Eager`], the mesh's) is none.
    #[test]
    fn a_cell_with_no_bound_refuses_only_the_pcurves_that_read_it() {
        let spec = crate::MeshTolerance::display(0.0586)
            .spec(58.6, Resolution::default())
            .unwrap();
        let surface = Surface::Nurbs(Arc::new(round_band(64)));
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        let eager = Grid::over_box_as(&surface, (lo, hi), &spec, Cells::Eager).unwrap();
        let mut asked = Grid::over_box_as(&surface, (lo, hi), &spec, Cells::OnAsk).unwrap();
        // The cell at the box's low corner.
        asked.m[0] = OnceCell::from(None);
        let near = Curve2::Line(Line2::new(lo, Vec2::new(1.0, 0.0)).unwrap());
        assert_eq!(steps(&asked, &near, 0.0, 1.0), None);
        let far = Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
        assert_eq!(
            format!("{:?}", steps(&asked, &far, 0.0, 1.0)),
            format!("{:?}", steps(&eager, &far, 0.0, 1.0))
        );
        assert!(asked.bounded_whole().is_none());
        let whole = Grid::over_box_as(&surface, (lo, hi), &spec, Cells::OnAsk).unwrap();
        assert!(whole.bounded_whole().is_some());
    }

    /// PF914: the sorted crease index answers `past`'s question as the scan of every crease
    /// did, ties, signed zeros, places a product underflows across, and NaN included.
    #[test]
    fn the_crease_index_answers_as_the_scan() {
        let places = [
            -1.0,
            -0.0,
            0.0,
            1e-170,
            2e-170,
            3e-170,
            0.25,
            0.5,
            0.5,
            0.75,
            1.0,
            f64::NAN,
        ];
        let mut creases = Vec::new();
        for (k, &at) in places.iter().enumerate() {
            let axis = if k % 3 == 0 {
                ParamAxis::V
            } else {
                ParamAxis::U
            };
            creases.push(Crease { axis, at });
            creases.push(Crease {
                axis: ParamAxis::U,
                at,
            });
        }
        let index = CreaseIndex::of(&creases);
        let xs = [
            -2.0,
            -1.0,
            -0.5,
            -0.0,
            0.0,
            5e-171,
            1e-170,
            1.5e-170,
            4e-170,
            0.25,
            0.3,
            0.5,
            0.9,
            1.0,
            2.0,
            f64::NAN,
        ];
        for &c in &creases {
            for &x in &xs {
                let between = |d: f64| d != c.at && (d - x) * (d - c.at) <= 0.0;
                let scan = creases.iter().any(|d| d.axis == c.axis && between(d.at));
                assert_eq!(index.any(c, x, between), scan, "{c:?} x {x}");
            }
        }
    }
}
