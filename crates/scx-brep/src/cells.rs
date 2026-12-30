// Written for solidcorex. Apache-2.0.
//! Cells: data derived from records and cached beside them (01 §3.2, research 63 §6.9).
//!
//! A face's cells live in its record, an edge's in its geometry part, and data that crosses
//! records (vertex stars, a shell's faces, the face box tree) in the body's
//! [`BodyCells`](crate::body::BodyCells). Each cell is a `OnceLock` filled on first read by
//! a pure function of what it is derived from, so a read takes `&Brep`, two threads that
//! race to fill one store the same bits, and a cell never changes a result, only its speed.
//!
//! **A record's cells read that record alone** (63 §6.9). A face's boundary tree, uv box,
//! surface box and uv extent come from its surface and pcurves; an edge's curve box from its shape. So:
//!
//! - [`Draft::face_mut`](crate::Draft::face_mut) and
//!   [`Draft::edge_mut`](crate::Draft::edge_mut) reset the cells of the record they hand
//!   out, and a record added to a draft is reset as it goes in.
//! - [`Draft::edit_face`](crate::Draft::edit_face) knows the record before and after, so
//!   where the face's boundary was filled (or seeded) it leaves the edited record a seed
//!   ([`FaceCells::seeded`]): a copy of what the old cells hold of each loop the edit
//!   kept, its pieces, its part of the area and its part of the surface box. Nothing is
//!   evaluated then; the first read fills the cells from the seed, enclosing only the new
//!   loops, and the bits are those a read from nothing would fill. A boolean that adds one
//!   hole to a face of many so pays for the one, and a face no read reaches pays nothing.
//!   The seed is a copy in the record, so the cells still read that record alone.
//! - A write to an edge, a vertex or the adjacency resets no face's cells: nothing in them
//!   came from there. (Resetting them could not be made sound without copying: a face
//!   record shared by `Arc` with the body a draft came from can be filled by that body
//!   after the draft's reset, and the draft would see it.)
//! - A record enters a table only through an `add_*`, which resets its cells, or as a copy
//!   of a record already there (a copy-on-write, `compact`), whose fields the copy keeps. So
//!   a clone keeps the cells filled: a user's clone whose fields are written goes back in
//!   through an `add_*`, and a table copied for a write keeps every cell it can.
//!
//! The cells hold boxes, so a record grows by a pointer and a once-flag per cell, not by
//! what the cell holds; an empty cell allocates nothing.
//!
//! A cell never takes part in a comparison: two records with the same fields are equal
//! whatever their cells hold.

use std::sync::OnceLock;

use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::boundary::{Boundary, Seed};
use crate::record::{EdgeGeom, EdgeShape, FaceRecord};

/// A cell of one face: a value derived from its record alone, kept in
/// [`FaceRecord`]'s cells and filled on first read.
pub(crate) trait FaceCell: Send + Sync + Sized + 'static {
    /// The slot that holds it.
    fn slot(cells: &FaceCells) -> &OnceLock<Box<Self>>;

    /// The value for `rec`: deterministic, a function of `rec`'s fields.
    fn fill(rec: &FaceRecord) -> Self;

    /// The value for `rec`, filled now if no read has filled it.
    fn of(rec: &FaceRecord) -> &Self {
        Self::slot(&rec.cells).get_or_init(|| Box::new(Self::fill(rec)))
    }
}

/// The cells of one face.
#[derive(Debug, Clone, Default)]
pub(crate) struct FaceCells {
    boundary: OnceLock<Box<Boundary>>,
    surface_box: OnceLock<Box<SurfaceBox>>,
    uv_extent: OnceLock<Box<UvExtent>>,
    /// The content hash (`content`, research 84 RB5).
    content: OnceLock<u64>,
    /// What an edit kept of the face before it, for the first reads to fill from.
    seed: Option<Box<Seed>>,
}

impl FaceCells {
    /// Whether the boundary's cell is filled.
    pub(crate) fn has_boundary(&self) -> bool {
        self.boundary.get().is_some()
    }

    /// Whether no cell is filled or seeded: a reset would change nothing.
    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.boundary.get().is_none()
            && self.surface_box.get().is_none()
            && self.uv_extent.get().is_none()
            && self.content.get().is_none()
            && self.seed.is_none()
    }

    /// The content hash's cell.
    pub(crate) const fn content(&self) -> &OnceLock<u64> {
        &self.content
    }

    /// Empties every cell.
    pub(crate) fn reset(&mut self) {
        *self = Self::default();
    }

    /// Whether the boundary cell is filled or seeded: [`FaceCells::seeded`] has something
    /// to carry.
    pub(crate) fn can_seed(&self) -> bool {
        self.boundary.get().is_some() || self.seed.is_some()
    }

    /// What an edit left for the first reads.
    pub(crate) fn seed(&self) -> Option<&Seed> {
        self.seed.as_deref()
    }

    /// A box holding every pcurve of loop `lp`, where a read or an edit has left one
    /// ([`Boundary::loop_box`]): nothing is evaluated for it.
    pub(crate) fn loop_box(&self, lp: usize) -> Option<Extent2d> {
        match self.boundary.get() {
            Some(b) => b.loop_box(lp),
            None => self.seed()?.loop_box(lp),
        }
    }

    /// Whether an edit left a seed.
    #[cfg(test)]
    pub(crate) const fn is_seeded(&self) -> bool {
        self.seed.is_some()
    }

    /// Before cutting an edge: the same surface and the same loop indices.
    /// Keep a seed for these loops, forgetting each one the cut changes.
    /// Repeated cuts move the seed instead of cloning every other loop.
    pub(crate) fn before_split(self, rec: &FaceRecord) -> Self {
        if rec.loops.len() <= 1 {
            return Self::default();
        }
        let seed = if let Some(b) = self.boundary.get() {
            self.for_edit(rec, b, true, rec).map(Box::new)
        } else {
            self.seed
        };
        Self {
            seed,
            ..Self::default()
        }
    }

    /// The loop at this index has changed in place.
    pub(crate) fn forget_loop(&mut self, index: usize) {
        if let Some(seed) = &mut self.seed
            && !seed.forget(index)
        {
            self.seed = None;
        }
    }

    /// Carry an untrimmed surface enclosure only on the same surface.
    /// A box narrowed by a ruled face's boundary is specific to its
    /// runs and cannot stand in for the whole rectangle.
    fn for_edit(
        &self,
        old: &FaceRecord,
        b: &Boundary,
        same: bool,
        rec: &FaceRecord,
    ) -> Option<Seed> {
        let sb = self.surface_box.get().filter(|_| same);
        let mut seed = Seed::of_boundary(old, b, sb.map(|s| &*s.runs), rec)?;
        if let Some(sb) = sb
            && sb.runs.is_empty()
            && let Some(pair) = b.uv_box().zip(sb.get())
        {
            seed.whole = Some(Box::new(pair));
        }
        Some(seed)
    }

    /// The cells of `rec`, a write of `old`'s record: empty, but seeded with what `old`'s
    /// hold of each loop equal to one of `old`'s, so the first reads of `rec` fill the
    /// same bits as from nothing while enclosing only the new loops. Nothing is evaluated
    /// now: a face the edit leaves may never be read. The surface box's parts carry only
    /// on the same surface.
    pub(crate) fn seeded(old: &FaceRecord, rec: &FaceRecord) -> Self {
        let same = old.surface == rec.surface;
        let seed = if let Some(b) = old.cells.boundary.get() {
            old.cells.for_edit(old, b, same, rec)
        } else {
            old.cells.seed.as_deref().and_then(|s| {
                let mut seed = Seed::of_seed(old, s, same, rec)?;
                if same {
                    seed.whole.clone_from(&s.whole);
                }
                Some(seed)
            })
        };
        Self {
            seed: seed.map(Box::new),
            ..Self::default()
        }
    }
}

/// The extent the face's region reaches in uv ([`FaceRecord::uv_extent`]): the box of its
/// loops' points and pcurves, `None` where there is none. Not carried by a seed: it is read
/// from the loops, so an edit that changes any loop refills it, and the cell reads the record
/// alone like the others.
#[derive(Debug, Clone, Copy)]
pub(crate) struct UvExtent(pub(crate) Option<Extent2d>, pub(crate) u64);

impl FaceCell for UvExtent {
    fn slot(cells: &FaceCells) -> &OnceLock<Box<Self>> {
        &cells.uv_extent
    }

    fn fill(rec: &FaceRecord) -> Self {
        let mut budget = scx_num::budget::Budget::unlimited();
        let extent = rec
            .find_uv_extent(&mut budget, &scx_num::budget::Stop::new())
            .ok()
            .flatten();
        Self(extent, budget.used())
    }
}

impl PartialEq for FaceCells {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl FaceCell for Boundary {
    fn slot(cells: &FaceCells) -> &OnceLock<Box<Self>> {
        &cells.boundary
    }

    fn fill(rec: &FaceRecord) -> Self {
        Self::made(rec, rec.cells.seed())
    }
}

/// A box that holds the face's surface over its uv region: its pcurves' image, not grown
/// by any accuracy. `None` for a face that reaches infinity or a box that cannot be
/// enclosed.
#[derive(Debug, Clone)]
pub(crate) struct SurfaceBox {
    bx: Option<Extent3d>,
    /// Where the box is the hull of the boundary's image (a ruled surface), each run's
    /// part of it, `None` where a piece's box cannot be enclosed; else empty.
    runs: Box<[Option<Extent3d>]>,
}

impl SurfaceBox {
    /// The box.
    pub(crate) const fn get(&self) -> Option<Extent3d> {
        self.bx
    }

    /// The box of `rec`, whose boundary is `b`, taking each loop's part that `seed` kept.
    fn fill_from(rec: &FaceRecord, b: &Boundary, seed: Option<&Seed>) -> Self {
        // perf: a changed inner loop often leaves the same UV box.
        // Match all four endpoints exactly, including signed zeros.
        let mapped = |uv: Extent2d| {
            let bits = |q: Extent2d| [q.min().x, q.min().y, q.max().x, q.max().y].map(f64::to_bits);
            if let Some(&(was, bx)) = seed.and_then(|s| s.whole.as_deref())
                && bits(was) == bits(uv)
            {
                return Some(bx);
            }
            rec.surface.box_over(uv)
        };
        let Some(whole) = b.uv_box().and_then(mapped) else {
            return Self {
                bx: None,
                runs: Box::default(),
            };
        };
        // A ruled surface is straight along `v`, so each point of a bounded region lies on
        // a segment between two points of its boundary, and the face lies in the hull of
        // its boundary's image. The pieces' own boxes, mapped, are usually much tighter
        // than the uv box mapped (a triangle on a tilted plane, a band on a cone).
        //
        // Round a whole period of a cylinder or cone the hull is no tighter than the uv box
        // mapped (every angle is on the boundary), and costs a box per piece: skipped.
        let ruled = match &rec.surface {
            Surface::Plane(_) => true,
            Surface::Cylinder(_) | Surface::Cone(_) => !spans_a_period(&rec.surface, b),
            _ => false,
        };
        if ruled && b.is_bounded_region() {
            let runs: Box<[Option<Extent3d>]> = b
                .run_boxes()
                .map(|(lp, boxes)| {
                    seed.and_then(|s| s.bx(lp)).map_or_else(
                        || {
                            boxes
                                .map(|uv| rec.surface.box_over(uv))
                                .try_fold(None, |acc: Option<Extent3d>, bx| {
                                    let bx = bx?;
                                    Some(Some(acc.map_or(bx, |a| a.union(bx))))
                                })
                                .flatten()
                        },
                        |k| k.0,
                    )
                })
                .collect();
            let hull = runs
                .iter()
                .try_fold(None, |acc: Option<Extent3d>, bx| {
                    let bx = (*bx)?;
                    Some(Some(acc.map_or(bx, |a| a.union(bx))))
                })
                .flatten();
            let bx = hull.and_then(|h| h.intersect(whole)).unwrap_or(whole);
            return Self { bx: Some(bx), runs };
        }
        Self {
            bx: Some(whole),
            runs: Box::default(),
        }
    }
}

impl FaceCell for SurfaceBox {
    fn slot(cells: &FaceCells) -> &OnceLock<Box<Self>> {
        &cells.surface_box
    }

    fn fill(rec: &FaceRecord) -> Self {
        Self::fill_from(rec, Boundary::of(rec), rec.cells.seed.as_deref())
    }
}

/// Whether the face's uv box runs round a whole period in `u`.
fn spans_a_period(s: &Surface, b: &Boundary) -> bool {
    match (s.domain().u, b.uv_box()) {
        (ParamDomain::Periodic { period, .. }, Some(uv)) => uv.max().x - uv.min().x >= period,
        _ => false,
    }
}

/// The cells of one edge's geometry part.
#[derive(Debug, Clone, Default)]
pub(crate) struct EdgeCells {
    curve_box: OnceLock<Option<Box<Extent3d>>>,
    /// The content hash (`content`, research 84 RB5).
    content: OnceLock<u64>,
}

impl EdgeCells {
    /// Whether no cell is filled.
    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.curve_box.get().is_none() && self.content.get().is_none()
    }

    /// The content hash's cell.
    pub(crate) const fn content(&self) -> &OnceLock<u64> {
        &self.content
    }

    /// Empties every cell.
    pub(crate) fn reset(&mut self) {
        *self = Self::default();
    }
}

impl PartialEq for EdgeCells {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// How many parts an edge's curve is enclosed in, each by one interval evaluation: the
/// box's overshoot is first order in a part's length (research 63 §6.9's table).
const EDGE_PARTS: usize = 8;

/// A box holding the edge's curve over its interval, not grown by any accuracy; `None` for
/// a collapsed edge or a curve that cannot be enclosed. Filled on first read.
pub(crate) fn curve_box(geom: &EdgeGeom) -> Option<Extent3d> {
    geom.cells
        .curve_box
        .get_or_init(|| match &geom.shape {
            EdgeShape::Curve { curve, interval } => enclose_curve(curve, *interval).map(Box::new),
            EdgeShape::Collapsed => None,
        })
        .as_deref()
        .copied()
}

/// A certified polynomial curve value at an interpolating or C1 knot.
/// The span is read on the right, except at the upper domain bound.
/// Full multiplicity gives a single control, one missing copy gives one
/// knot insertion. Other cases retain the general evaluator.
#[must_use]
pub fn knot_point<const D: usize>(n: &scx_nurbs::NurbsCurve<D>, t: f64) -> Option<[Ivl; D]> {
    if n.is_rational() || !(n.domain().min() <= t && t <= n.domain().max()) {
        return None;
    }
    let s = n.knot_vector().span(t, scx_nurbs::Approach::Above).ok()?;
    let p = n.degree();
    let k = n.knots();
    let v = n.points();
    let i = s.checked_sub(p)?;
    let (a, b, j) = if *k.get(s)? == t && *k.get(s + 1)? > t {
        let l = *k.get(i + 1)?;
        if l == t {
            return Some(v.get(i)?.map(Ivl::from));
        }
        if p < 2 || *k.get(i + 2)? != t {
            return None;
        }
        (l, *k.get(s + 1)?, i)
    } else if *k.get(s + 1)? == t && *k.get(s)? < t {
        let r = *k.get(s + p)?;
        if r == t {
            return Some(v.get(s)?.map(Ivl::from));
        }
        if p < 2 || *k.get(s + p - 1)? != t {
            return None;
        }
        (*k.get(s)?, r, s.checked_sub(1)?)
    } else {
        return None;
    };
    if !(a < t && t < b) {
        return None;
    }
    let h = Ivl::from(b) - Ivl::from(a);
    if !h.is_finite() || h.lo <= 0. {
        return None;
    }
    let f = (Ivl::from(t) - Ivl::from(a)) / h;
    let x = v.get(j)?.map(Ivl::from);
    let y = v.get(j + 1)?.map(Ivl::from);
    let mut value = x;
    for (a, b) in value.iter_mut().zip(y) {
        *a = *a + (b - *a) * f;
    }
    value.iter().all(|z| z.is_finite()).then_some(value)
}

/// On one polynomial knot span every derivative coordinate is a sum
/// of consecutive control differences with nonnegative coefficients.
/// Hence each coordinate with ordered controls takes both extrema at
/// endpoints. Check each direction independently, including constants.
/// At an interior end knot require continuity for above-side evaluation.
pub(crate) fn ordered_span<const D: usize>(n: &scx_nurbs::NurbsCurve<D>, iv: Extent1d) -> bool {
    use scx_nurbs::Approach;
    let (a, b) = (iv.min(), iv.max());
    if n.is_rational() || !(n.domain().min() <= a && a < b && b <= n.domain().max()) {
        return false;
    }
    let Ok(s) = n.knot_vector().span(a, Approach::Above) else {
        return false;
    };
    let Some(&end) = n.knots().get(s + 1) else {
        return false;
    };
    if b > end
        || (end == b && b < n.domain().max() && n.knots().get(s + 1 + n.degree()) == Some(&b))
    {
        return false;
    }
    let Some(ctrl) = s
        .checked_sub(n.degree())
        .and_then(|i| n.points().get(i..=s))
    else {
        return false;
    };
    (0..D).all(|d| {
        let pairs = || {
            ctrl.array_windows::<2>()
                .filter_map(|[x, y]| x.get(d).zip(y.get(d)))
        };
        pairs().all(|(a, b)| a <= b) || pairs().all(|(a, b)| a >= b)
    })
}

/// The hull of the interval enclosures of `curve` over `EDGE_PARTS` parts of `interval`.
fn enclose_curve(curve: &Curve, interval: Extent1d) -> Option<Extent3d> {
    if let Curve::Nurbs(n) = curve
        && ordered_span(n, interval)
        && let Some(a) = point_box(knot_point(n, interval.min()).map_or_else(
            || curve.point_over(Ivl::from(interval.min())),
            |[x, y, z]| Point3::new(x, y, z),
        ))
        && let Some(b) = point_box(knot_point(n, interval.max()).map_or_else(
            || curve.point_over(Ivl::from(interval.max())),
            |[x, y, z]| Point3::new(x, y, z),
        ))
    {
        return Some(a.union(b));
    }
    let n = if matches!(curve, Curve::Line(_)) {
        1
    } else {
        EDGE_PARTS
    };
    parts(interval.min(), interval.max(), n)
        .map(|(a, b)| point_box(curve.enclose_over(a, b)))
        .try_fold(None, |acc: Option<Extent3d>, bx| {
            let bx = bx?;
            Some(Some(acc.map_or(bx, |a| a.union(bx))))
        })
        .flatten()
}

/// `[lo, hi]` cut into `n` parts, in order, the cuts monotone and the last end `hi`.
pub(crate) fn parts(lo: f64, hi: f64, n: usize) -> impl Iterator<Item = (f64, f64)> {
    let n = if hi > lo { n.max(1) } else { 1 };
    let at = move |i: usize| {
        if i == n {
            hi
        } else {
            (lo + (hi - lo) * (i as f64 / n as f64)).clamp(lo, hi)
        }
    };
    (0..n).map(move |i| (at(i), at(i + 1)))
}

/// The box of an enclosure, `None` unless finite.
pub(crate) fn point_box(p: Point3<Ivl>) -> Option<Extent3d> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return None;
    }
    Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
}

/// `bx` with every side moved out by `d` (at least 0), rounded outward so the grown box
/// still holds every point within `d` of `bx`.
pub(crate) fn grown(bx: Extent3d, d: f64) -> Option<Extent3d> {
    let (lo, hi) = (bx.min(), bx.max());
    let down = |x: f64| round_down(x - d);
    let up = |x: f64| round_up(x + d);
    Extent3d::from_bounds(
        down(lo.x),
        down(lo.y),
        down(lo.z),
        up(hi.x),
        up(hi.y),
        up(hi.z),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parts_cover_the_interval() {
        let p: Vec<_> = parts(0.0, 1.0, 4).collect();
        assert_eq!(p.len(), 4);
        assert_eq!(p.first().map(|x| x.0), Some(0.0));
        assert_eq!(p.last().map(|x| x.1), Some(1.0));
        assert!(p.iter().zip(p.iter().skip(1)).all(|(a, b)| a.1 == b.0));
        assert_eq!(parts(2.0, 2.0, 8).collect::<Vec<_>>(), [(2.0, 2.0)]);
    }

    #[test]
    fn growing_rounds_outward() {
        let b = Extent3d::from_bounds(0.1, 0.2, 0.3, 0.4, 0.5, 0.6);
        let g = b.and_then(|b| grown(b, 0.1));
        assert!(g.is_some_and(|g| g.min().x <= 0.1 - 0.1 && g.max().z >= 0.6 + 0.1));
    }
}

/// The box of a face that runs over the cut of a closed net (#1460).
#[cfg(test)]
mod over_the_cut {
    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

    use super::*;
    use crate::id::{EdgeId, ShellId};
    use crate::record::{EdgeUse, LoopRecord, UseGeom};

    /// The corners of the tube's outline from above and of its cross outline, no two sides alike.
    /// Each outline runs from the middle of one side to the middle of the next as the parabola
    /// that has the corner between them.
    const ROUND: [[f64; 2]; 6] = [
        [10.0, -2.0],
        [14.0, 9.0],
        [1.0, 12.0],
        [-9.0, 7.0],
        [-6.0, -8.0],
        [4.0, -11.0],
    ];
    const CROSS: [[f64; 2]; 6] = [
        [3.9, 0.8],
        [3.5, 6.4],
        [2.6, 8.8],
        [2.2, 1.6],
        [2.4, -7.2],
        [3.3, -5.6],
    ];

    /// The tube's corner by the corners `i` and `j`.
    fn corner(i: usize, j: usize) -> [f64; 3] {
        let (r, c) = (ROUND[i % 6], CROSS[j % 6]);
        [r[0] * c[0], r[1] * c[0], c[1]]
    }

    /// The tube, closed in `u` and in `v` with the period 6, its cuts where the arcs `first` start.
    fn tube(first: [usize; 2]) -> NurbsSurface<3> {
        // A control point is a corner, or the middle of the two of a side.
        let pairs = |first: usize| {
            (0..13).map(move |m| {
                let k = first + m / 2;
                [k + m % 2, k + 1]
            })
        };
        let mut points = Vec::new();
        for i in pairs(first[0]) {
            for j in pairs(first[1]) {
                let four = [(0, 0), (0, 1), (1, 0), (1, 1)].map(|(a, b)| corner(i[a], j[b]));
                points.push([0, 1, 2].map(|c| four.iter().map(|p| 0.25 * p[c]).sum()));
            }
        }
        let inner = (1..6).flat_map(|k| [f64::from(k); 2]);
        let knots: Vec<f64> = [0.0; 3].into_iter().chain(inner).chain([6.0; 3]).collect();
        let round = || KnotVector::new(2, knots.clone()).unwrap();
        let net = Net::new(13, 13, points).unwrap();
        let net = NurbsSurface::new(round(), round(), net, None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        net.with_period(ParamAxis::V).unwrap()
    }

    /// The box of the face over `u` and `v` of the tube with its cuts at `first`.
    fn boxed(first: [usize; 2], u: [f64; 2], v: [f64; 2]) -> Extent3d {
        let c = [(u[0], v[0]), (u[1], v[0]), (u[1], v[1]), (u[0], v[1])];
        let uses = (0..4).map(|i| {
            let (p, q) = (c[i], c[(i + 1) % 4]);
            let line = Line2::new(Point2::new(p.0, p.1), Vec2::new(q.0 - p.0, q.1 - p.1)).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, geom)
        });
        let (s, sh) = (Surface::Nurbs(Arc::new(tube(first))), ShellId::from_raw(0));
        let rec = FaceRecord::new(s, [sh, sh], vec![LoopRecord::new(uses.collect())]);
        SurfaceBox::of(&rec).get().unwrap()
    }

    /// How far the tube over `u` and `v`, counted in arcs from the first corners, stands out of
    /// `bx`: the most of 1024 points, the sides' among them, by the parabolas' own formula.
    fn outside(bx: Extent3d, u: [f64; 2], v: [f64; 2]) -> f64 {
        // the three corners a point is made of, and its share of each
        let shares = |[a, b]: [f64; 2], i: u32| {
            let x = (a + (b - a) * f64::from(i) / 31.0).rem_euclid(6.0);
            let (k, t) = (x.floor() as usize, x - x.floor());
            let (p, q) = (0.5 * (1.0 - t) * (1.0 - t), 0.5 * t * t);
            [(k, p), (k + 1, 1.0 - p - q), (k + 2, q)]
        };
        let (lo, hi) = (bx.min().to_array(), bx.max().to_array());
        let mut far = f64::NEG_INFINITY;
        for m in 0..1024 {
            let (us, vs) = (shares(u, m / 32), shares(v, m % 32));
            for c in 0..3 {
                let x: f64 = (us.iter())
                    .flat_map(|&(i, p)| vs.iter().map(move |&(j, q)| p * q * corner(i, j)[c]))
                    .sum();
                far = far.max(lo[c] - x).max(x - hi[c]);
            }
        }
        far
    }

    /// The box holds a face over one cut, over both, and one that runs a billionth of an arc past
    /// one, at each place of the cuts; a box that stops at the cut doesn't hold the face over it.
    #[test]
    fn the_box_of_a_face_over_the_cut_holds_it() {
        for k in 0..6 {
            let at = k as f64;
            let over = [at - 0.4, at + 1.3];
            for (what, u, v) in [
                ("one cut", over, [at + 0.2, at + 1.9]),
                ("both cuts", over, [at - 1.7, at + 0.6]),
                (
                    "a narrow strip",
                    [at - 0.7, at + 1e-9],
                    [at + 0.2, at + 1.9],
                ),
            ] {
                let own = |w: [f64; 2]| w.map(|x| x - at + 6.0);
                let far = outside(boxed([k, k], own(u), own(v)), u, v);
                assert!(far <= 1e-12, "{what} at {k}: {far:e}");
            }
            let v = [at + 0.2, at + 1.9];
            let short = boxed([k, k], [5.6, 6.0], [0.2, 1.9]);
            assert!(outside(short, over, v) > 1.0, "{k}");
        }
    }
}

#[cfg(test)]
mod knot_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};
    #[test]
    fn one_missing_copy_at_a_nonuniform_join() {
        for p in 2..=10 {
            for shift in [-693000., 0., 630000.] {
                let mut knots = vec![0.; p + 1];
                knots.extend(std::iter::repeat_n(0.25, p - 1));
                knots.extend(std::iter::repeat_n(1., p + 1));
                let pts = (0..2 * p)
                    .map(|i| [shift + i as f64, shift - 2. * i as f64])
                    .collect::<Vec<_>>();
                let c =
                    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts.clone(), None).unwrap();
                for (u, r) in [(0., 0.), (0.25, p as f64 - 0.75), (1., (2 * p - 1) as f64)] {
                    let [x, y] = knot_point(&c, u).unwrap();
                    assert!(
                        x.lo <= shift + r
                            && x.hi >= shift + r
                            && y.lo <= shift - 2. * r
                            && y.hi >= shift - 2. * r
                    );
                }
                for u in [-0.125, 0.125, 0.75, 1.125] {
                    assert!(knot_point(&c, u).is_none());
                }
            }
        }
    }
    #[test]
    fn nonclamped_endpoints_and_smooth_knots() {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![-1., -1., 0., 1., 2., 3., 3.]).unwrap(),
            vec![[0., 0.], [2., -2.], [4., -4.], [6., -6.]],
            None,
        )
        .unwrap();
        for (u, t) in [(0., 1.), (1., 3.), (2., 5.)] {
            let [x, y] = knot_point(&c, u).unwrap();
            assert!(x.lo <= t && t <= x.hi && y.lo <= -t && -t <= y.hi);
        }
        let c = NurbsCurve::new(
            KnotVector::new(3, vec![0., 0., 0., 0., 1., 2., 2., 2., 2.]).unwrap(),
            vec![[0., 0.], [2., -2.], [4., -4.], [6., -6.], [8., -8.]],
            None,
        )
        .unwrap();
        assert!(knot_point(&c, 1.).is_none());
    }
    fn quadratic(points: Vec<[f64; 2]>, weights: Option<Vec<f64>>) -> NurbsCurve<2> {
        NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            points,
            weights,
        )
        .unwrap()
    }
    #[test]
    fn the_edge_box_holds_the_span_and_its_middle_with_or_without_a_turn() {
        for arch in [false, true] {
            let (middle, end) = if arch { (2., 0.) } else { (-1., -2.) };
            let spline = NurbsCurve::new(
                KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                vec![[0., 0., 3.], [1., middle, 3.], [2., end, 3.]],
                None,
            )
            .unwrap();
            let curve = Curve::Nurbs(std::sync::Arc::new(spline));
            for (a, b) in [(0., 1.), (0.25, 0.75)] {
                let bounds = enclose_curve(&curve, Extent1d::new(a, b).unwrap()).unwrap();
                let lo = bounds.min().to_array();
                let hi = bounds.max().to_array();
                // Dyadic arguments keep the independent quadratic formula exact.
                for i in 0..=128 {
                    let t = a + (b - a) * f64::from(i) / 128.;
                    let y = if arch { 4. * t * (1. - t) } else { -2. * t };
                    for ((lower, upper), value) in lo.into_iter().zip(hi).zip([2. * t, y, 3.]) {
                        assert!(
                            lower <= value && value <= upper,
                            "{arch} {a} {b} {t} {value}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn only_a_proved_polynomial_span_uses_the_endpoint_box() {
        let full = Extent1d::new(0., 1.).unwrap();
        let arch = quadratic(vec![[0., 0.], [1., 2.], [2., 0.]], None);
        assert!(!ordered_span(&arch, full));
        let rational = quadratic(vec![[0., 0.], [1., 1.], [2., 1.]], Some(vec![1., 2., 1.]));
        assert!(!ordered_span(&rational, full));
        let ordered = quadratic(vec![[0., 2.], [1., 1.], [2., 1.]], None);
        assert!(!ordered_span(&ordered, Extent1d::new(-1., 1.).unwrap()));
        assert!(!ordered_span(&ordered, Extent1d::new(0., 2.).unwrap()));
        let poly = NurbsCurve::new(
            KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap(),
            vec![[0., 0.], [1., 2.], [2., 0.]],
            None,
        )
        .unwrap();
        assert!(!ordered_span(&poly, full));
        assert!(ordered_span(&poly, Extent1d::new(0., 0.5).unwrap()));
        assert!(ordered_span(&poly, Extent1d::new(0.5, 1.).unwrap()));
    }
}
