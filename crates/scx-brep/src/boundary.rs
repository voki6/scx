// Written for solidcorex. Apache-2.0.
//! A face's boundary tree (research 63 §6.9): its loops in uv as pieces with certified
//! boxes, a box tree over them, the uv box of its region, and a point-in-face test that
//! answers only what the enclosures prove.
//!
//! **The pieces.** Each use's pcurve is cut into parts (one for a line, [`PARTS`] for any
//! other kind; a part whose enclosure is not finite halved up to [`SPLITS`] times), each
//! boxed by one interval evaluation over its parameter range, in the
//! loop's direction: a pcurve runs over the edge's interval min to max, so a reversed use
//! walks its parts backwards. Where a use ends and the next starts, a straight gap piece
//! joins the two endpoints unless both are the same exact point. A point use (a pole, a
//! lone vertex) is a point the gaps pass through. So each loop is a closed chain, every
//! piece ending where the next starts. A piece keeps its start's enclosure; its end is the
//! next piece's start.
//!
//! **The region** (01 §2.1's orientation). The outer loop runs counter-clockwise about the
//! natural normal and the inner loops clockwise, so the region is where the winding number
//! of the chains is `w_in`: 1 when the signed area is above zero (an outer loop), 0 when it
//! is below or there is no loop (holes in the whole domain). The area is enclosed in
//! intervals, the parts refined until its sign shows; a face whose sign never shows (a
//! sliver, a loop that does not close in uv) has a uv box but no point test.
//!
//! **Point in face.** The winding number about the query point, read from a ray: a piece
//! whose box is wholly above, below or behind the point adds nothing; a run of consecutive
//! pieces wholly ahead adds the change in "at or above" between its first start and its
//! last end, which telescopes, so a whole subtree costs two endpoint tests; a piece whose
//! box meets the point is bisected. An endpoint level with the point leaves the ray
//! undecided, and the next ray is tried: `+u`, `-u`, `+v`, `-v`, then four oblique ones
//! (`rot`), so a point level with vertices on both its `u` and `v` lines is still told. A
//! piece still meeting the point at [`DEPTH`] halvings answers [`UvSide::Near`]. The query
//! point is an interval, so a lift by a period is certified too.

use core::cmp::Ordering;
use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_curve::{Circle2, Curve, Curve2};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::Approach;

use crate::cells::parts;
use crate::paying::{Counted, Free, Parts, Payer, READ_PER_UNIT, paid, paid_whole};
use crate::record::{EdgeUse, FaceRecord, LoopRecord, UseGeom};

/// Where a uv point lies against a face's region, as far as the enclosures prove.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum UvSide {
    /// Inside the region, away from its boundary.
    Inside,
    /// Outside the region, away from its boundary.
    Outside,
    /// So close to the boundary that the enclosures cannot tell: on it, or within a few
    /// rounding errors of it.
    Near,
}

/// The parts a curved pcurve is cut into for its boxes.
const PARTS: usize = 4;
/// The deepest halving of a part whose box is not finite, and the most halvings of one part
/// ([`SPLIT_BUDGET`], as many as the 1024 pieces ten levels of a whole tree make). A pcurve
/// through a closed-form chart inverse is enclosed only in pieces of less than a turn, so a
/// helix of 150 turns (PF1132) needs about 128 per part; a circle passing a hair from a
/// sphere's pole (brep-bench's unequal lens aslant, `2.4e-4` rad) is not finite only in the
/// chain of pieces next to the pass, two a level, which ten levels do not reach. Only a part
/// whose box is not finite is halved, so a pcurve enclosed at once does no more work.
const SPLITS: u32 = 40;
/// The most halvings of one part ([`SPLITS`]).
const SPLIT_BUDGET: u32 = 1023;
/// The further cuts of each part, in turn, until the signed area's sign shows (up to 256
/// parts per use), and whether a smooth part takes the second-order form too
/// ([`part_area`]): a loop whose sign shows at once does no more work than the mean value
/// form's, and a thin one between curved edges gains the form whose width falls as the
/// part's length cubed. The last two cuts are for a small loop of fitted NURBS pcurves,
/// whose knots keep the first-order form (a sliver on a torus that the 64th parts leave
/// at `[-1.8e-4, 1.7e-3]`). Research 80, EC2.
const AREA_REFINE: [(usize, bool); 8] = [
    (1, false),
    (1, true),
    (2, true),
    (4, true),
    (8, true),
    (16, true),
    (32, true),
    (64, true),
];
/// The rounds of halving past the last cut ([`Tree::adapt_sign`]), and the most curved
/// parts they may add to it: a part beside a pole of the surface (a curve passing `1e-5`
/// from a sphere's pole) has a `v'` enclosure of its length over that distance, which only
/// parts of about that length tame, and those are few. Counted as added, not with the last
/// cut's own: a loop of many pieces (a ball less a cylinder passing `2e-5` from both its
/// poles, 67 curved pieces cut 64 times each, PF5274) is halved where it is wide, not
/// refused before its first round.
const ADAPT_ROUNDS: u32 = 24;
const ADAPT_PARTS: usize = 4096;
/// Poles read between two payments.
const BLOCK: usize = 4096;
/// The most whole turns a query's point is lifted by in one direction, and how far out a whole
/// number of turns is told: past them it has no answer.
const MOST_LIFTS: i64 = 1 << 16;
const FAR_TURNS: f64 = 2_251_799_813_685_248.0;
/// Pieces per leaf of the box tree.
const LEAF: usize = 4;
/// Halvings of one piece before a point meeting its box is [`UvSide::Near`].
const DEPTH: u32 = 48;
/// Halvings of one piece before a box of an [`OnChart`] pcurve meeting the ray is met with
/// the mean value form ([`Seg::centred`]). Above it the plain box decides most queries
/// alone (PF4239: from the top, the extra form cost 4% on the pin's heaviest Boolean check;
/// from 8 down, within run-to-run noise, and the corner join's queries still decide).
///
/// [`OnChart`]: scx_curve::OnChart
const CENTRED_FROM: u32 = 8;
/// Box evaluations one query may spend on halvings before it answers `None`.
const BUDGET: u32 = 4096;
/// Where a piece is halved, as a share of it: the first whose point tells ([`split`]).
const SPLIT_AT: [f64; 5] = [0.5, 0.375, 0.625, 0.4375, 0.5625];
/// Rays tried from a point: the four axis directions, then four oblique ones ([`rot`]).
const RAYS: u8 = 8;
/// The slope of the oblique rays against the axis ones: the golden ratio's inverse, far
/// from any dyadic angle or small rational slope a model's vertices could share.
const OBLIQUE: f64 = 0.618_033_988_749_894_9;

/// The region one record bounds, read for a caller with a budget: each step is paid for before it is
/// done, where [`FaceRecord::is_bounded_region`] and [`FaceRecord::contains_uv`] read a boundary
/// whole and look at no budget. The answers are theirs, but `None` where one step alone would take
/// more than some milliseconds.
#[derive(Debug, Clone)]
pub struct PaidRegion {
    rec: FaceRecord,
    boundary: Boundary,
    ends: Vec<(P, P)>,
}

impl PaidRegion {
    /// Reads the boundary of `rec`; `pay` is asked before each step for what it takes, a unit being
    /// an enclosure of one span of a curve or a pass over 16 stored poles or uses.
    ///
    /// # Errors
    ///
    /// The first error of `pay`, which is not asked again.
    pub fn read<E>(rec: FaceRecord, pay: &mut impl FnMut(u64) -> Result<(), E>) -> Result<Self, E> {
        let mut ends = Vec::new();
        let boundary = paid(pay, |pay| {
            Boundary::made_paid(&rec, None, Some(&mut ends), pay)
        })?;
        Ok(Self {
            rec,
            boundary,
            ends,
        })
    }

    /// The record.
    #[must_use]
    pub const fn record(&self) -> &FaceRecord {
        &self.rec
    }

    /// The record, the boundary dropped.
    #[must_use]
    pub fn into_record(self) -> FaceRecord {
        self.rec
    }

    /// [`FaceRecord::is_bounded_region`].
    #[must_use]
    pub fn is_bounded(&self) -> Option<bool> {
        (self.boundary.is_decided()).then(|| self.boundary.is_bounded_region())
    }

    /// [`FaceRecord::contains_uv`].
    ///
    /// # Errors
    ///
    /// The first error of `pay`, which is not asked again.
    pub fn side<E>(
        &self,
        p: Point2,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        paid(pay, |pay| self.boundary.side_paid(&self.rec, p, None, pay))
    }

    /// The uv box of every loop as it is drawn, no whole turn taken off: past it, and past its copies
    /// whole turns away, the loops wind round nothing. `None` where one has no enclosure, and of a
    /// record with no loop.
    #[must_use]
    pub fn drawn_box(&self) -> Option<Extent2d> {
        self.boundary.tree.as_ref()?.hull
    }

    /// Enclosures of where each use starts and ends, the uses in the loops' order and each in its
    /// loop's direction: what the boundary itself joins. Empty where a use has none, and none for
    /// those of a loop of points alone.
    #[must_use]
    pub fn use_ends(&self) -> &[(Point2<Ivl>, Point2<Ivl>)] {
        &self.ends
    }

    /// Where the whole of `cell` lies: [`UvSide::Inside`] or [`UvSide::Outside`] where the boundary
    /// is proved off it, [`UvSide::Near`] where it may meet it, `None` where that is not told.
    ///
    /// # Errors
    ///
    /// The first error of `pay`, which is not asked again.
    pub fn side_cell<E>(
        &self,
        cell: Extent2d,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        paid(pay, |pay| {
            self.boundary.side_cell_paid(&self.rec, cell, None, pay)
        })
    }
}

/// An enclosure of a uv point.
type P = Point2<Ivl>;

/// A face's boundary tree and the uv box of its region.
#[derive(Debug, Clone)]
pub(crate) struct Boundary {
    uv_box: Option<Extent2d>,
    tree: Option<Tree>,
    /// Every piece is enclosed and the area's sign showed: the tree answers queries.
    decided: bool,
    /// What the enclosures made for it come to, as `each` of [`Boundary::made_by`] was told: a
    /// function of the record alone, so a loop taken from a seed counts what it took to find.
    work: usize,
}

#[derive(Debug, Clone)]
struct Tree {
    pieces: Vec<Piece>,
    nodes: Vec<Node>,
    runs: Vec<Run>,
    /// Each run's part of the signed area, about its own middle ([`Tree::middle`]), refinement
    /// by refinement as they were tried (in order): part `at * runs.len() + r` is run `r`'s at
    /// refinement `at`, with what its enclosures came to.
    areas: Vec<(Ivl, usize)>,
    /// The hull of every piece; `None` with no piece.
    hull: Option<Extent2d>,
    w_in: i32,
}

/// One loop's pieces, `first..end`, its tree's root, and the loop's index.
#[derive(Debug, Clone, Copy)]
struct Run {
    first: u32,
    end: u32,
    root: u32,
    lp: u32,
    /// What the enclosures of its pieces came to.
    work: usize,
}

#[derive(Debug, Clone, Copy)]
struct Piece {
    start: P,
    bx: Extent2d,
    src: Src,
}

#[derive(Debug, Clone, Copy)]
enum Src {
    /// Part `lo..hi` of the pcurve of use `us` of loop `lp`, walked down when `rev`.
    Part {
        lp: u32,
        us: u32,
        lo: f64,
        hi: f64,
        rev: bool,
    },
    /// The straight join from this piece's start to the next piece's.
    Gap,
}

/// A tree node over pieces `first..end`; its left child follows it, its right child is at
/// `right` (0 for a leaf: no node points back to the root).
#[derive(Debug, Clone, Copy)]
struct Node {
    bx: Extent2d,
    first: u32,
    end: u32,
    right: u32,
}

/// What an edit kept of a face's boundary, for the edited face's first read: for each loop
/// equal to one of the face before the edit, that loop's pieces, its part of the signed
/// area, and its part of the surface box where the surface is the same. Making one copies
/// and evaluates nothing it would not have kept; a read fills the face's cells from it and
/// finds only the new loops.
#[derive(Debug, Clone)]
pub(crate) struct Seed {
    /// By loop of the edited face. Trailing forgotten loops can be omitted.
    loops: Vec<Option<Kept>>,
    /// The whole UV rectangle mapped on the same surface. A read
    /// after a trim edit must match all four endpoints before reuse.
    pub(crate) whole: Option<Box<(Extent2d, Extent3d)>>,
}

/// One loop's part of a [`Seed`].
#[derive(Debug, Clone)]
struct Kept {
    pieces: Box<[Piece]>,
    /// What the pieces' enclosures came to.
    work: usize,
    /// Its part of the area by refinement, with what that came to.
    area: Vec<(Ivl, usize)>,
    /// The loop's part of a ruled face's surface box, where it was found on this surface.
    bx: Option<RunBox>,
}

/// One run's part of a ruled face's surface box as it was found: `None` where a piece's box
/// cannot be enclosed.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RunBox(pub(crate) Option<Extent3d>);

impl Seed {
    /// [`Boundary::loop_box`] of a loop the edit kept.
    pub(crate) fn loop_box(&self, lp: usize) -> Option<Extent2d> {
        let kept = self.loops.get(lp)?.as_ref()?;
        kept.pieces.iter().map(|p| p.bx).reduce(Extent2d::union)
    }

    /// The seed of `rec`, a write of `was` whose boundary is `b`; `bx` the run parts of
    /// `was`'s surface box, where `rec` has the same surface. `None` when no loop is kept.
    pub(crate) fn of_boundary(
        was: &FaceRecord,
        b: &Boundary,
        bx: Option<&[Option<Extent3d>]>,
        rec: &FaceRecord,
    ) -> Option<Self> {
        let t = b.tree.as_ref()?;
        Self::matched(was, rec, |j| {
            let i = t.runs.binary_search_by_key(&j, |r| r.lp as usize).ok()?;
            let run = t.runs.get(i)?;
            Some(Kept {
                pieces: t.pieces.get(run.first as usize..run.end as usize)?.into(),
                work: run.work,
                area: t
                    .areas
                    .iter()
                    .skip(i)
                    .step_by(t.runs.len())
                    .copied()
                    .collect(),
                bx: bx.and_then(|b| b.get(i).copied()).map(RunBox),
            })
        })
    }

    /// The seed of `rec`, a write of `was` whose cells are empty but seeded by `s`;
    /// `same_surface` when the two have the same surface. `None` when no loop is kept.
    pub(crate) fn of_seed(
        was: &FaceRecord,
        s: &Self,
        same_surface: bool,
        rec: &FaceRecord,
    ) -> Option<Self> {
        Self::matched(was, rec, |j| {
            let k = s.loops.get(j)?.as_ref()?;
            Some(Kept {
                bx: k.bx.filter(|_| same_surface),
                ..k.clone()
            })
        })
    }

    /// For each loop of `rec`, `take` of the index of the equal loop of `was`.
    fn matched(
        was: &FaceRecord,
        rec: &FaceRecord,
        take: impl Fn(usize) -> Option<Kept>,
    ) -> Option<Self> {
        // perf: a cut takes the seed before editing the face. Every
        // loop is then at its own index, without searching for a match.
        // The caller must preserve those indices and forget each edited loop.
        let loops: Vec<_> = if core::ptr::eq(was, rec) {
            (0..rec.loops.len()).map(take).collect()
        } else if was.loops.len() >= 32 && rec.loops.len() >= 32 {
            // perf: avoid the quadratic scan on faces with many holes.
            // Index the first use only as a filter. A cut can keep
            // that edge while changing the rest of the loop. Retain
            // the first full match, including repeated or empty loops.
            let key = |lp: &LoopRecord| lp.uses.first().map(|u| u.edge);
            let mut spans = HashMap::with_capacity_and_hasher(was.loops.len(), FixedState);
            for (i, lp) in was.loops.iter().enumerate() {
                let span = spans.entry(key(lp)).or_insert((i, i));
                span.1 = i;
            }
            rec.loops
                .iter()
                .map(|lp| {
                    let &(i, last) = spans.get(&key(lp))?;
                    let j = was.loops.get(i..=last)?.iter().position(|l| l == lp)?;
                    take(i + j)
                })
                .collect()
        } else {
            rec.loops
                .iter()
                .map(|lp| take(was.loops.iter().position(|l| l == lp)?))
                .collect()
        };
        loops
            .iter()
            .any(Option::is_some)
            .then_some(Self { loops, whole: None })
    }

    /// Invalidate a loop without disturbing the indices of its neighbours.
    /// Whether any loop remains to seed a later edit.
    pub(crate) fn forget(&mut self, index: usize) -> bool {
        if let Some(entry) = self.loops.get_mut(index) {
            *entry = None;
        }
        // perf: trim the empty tail instead of scanning all loops after
        // every cut. Each slot is popped at most once across the cuts.
        while self.loops.last().is_some_and(Option::is_none) {
            self.loops.pop();
        }
        !self.loops.is_empty()
    }

    /// Loop `lp`'s part of the surface box, where it was kept.
    pub(crate) fn bx(&self, lp: usize) -> Option<RunBox> {
        self.loops.get(lp)?.as_ref()?.bx
    }
}

/// The sign of the signed area in `rec`'s uv of each of `loops` alone (on `rec`'s surface),
/// the enclosures refined until it shows, as [`Boundary`] decides a face's region: `Greater`
/// for a loop counter-clockwise about the natural normal (an outer loop), `Less` for a
/// clockwise one (a hole); `None` where it does not show (no area, a piece not enclosed).
pub(crate) fn loop_signs(rec: &FaceRecord, loops: &[&[EdgeUse]]) -> Vec<Option<Ordering>> {
    loops
        .iter()
        .map(|uses| {
            let one = FaceRecord::new(
                rec.surface.clone(),
                rec.sides,
                vec![LoopRecord::new(uses.to_vec())],
            );
            let mut tree = Tree::build(&one, None, None, &mut Free)?;
            if tree.runs.is_empty() {
                return None;
            }
            tree.area_sign(&one, None, &mut Free)
        })
        .collect()
}

/// [`FaceRecord::is_bounded_region`] of `rec`, read afresh with `each` asked before every enclosure
/// of a part of a curved pcurve, told its [`part_work`]: `None`, too, as soon as it answers `false`.
pub(crate) fn is_bounded(rec: &FaceRecord, each: &mut impl FnMut(usize) -> bool) -> Option<bool> {
    let mut pay = Parts::new(each);
    let mut tree = Tree::build(rec, None, None, &mut pay)?;
    if tree.runs.is_empty() {
        return Some(false);
    }
    let sign = tree.area_sign(rec, None, &mut pay)?;
    Some(sign == Ordering::Greater)
}

/// What one enclosure of `curve` over `[a, b]` comes to, one on a single knot span being 1: the hull
/// reads every span the range meets, a polynomial's whole ones by their stored points alone, some 16 of
/// them in the time of one enclosure, any other's by Bezier points of their own. A curve seen through a
/// chart is read over the range its shift takes `[a, b]` back to, rounded outward: far out that can meet
/// many spans which the shift's plain numbers leave out ([`OnChart::spans_over`]).
///
/// [`OnChart::spans_over`]: scx_curve::OnChart::spans_over
pub(crate) fn part_work(curve: &Curve2, a: f64, b: f64) -> usize {
    match curve {
        Curve2::Nurbs(n) => {
            let more = knots_within(n.knots(), a, b);
            1 + if n.is_rational() { more } else { more / 16 }
        }
        Curve2::OnChart(on) => on.spans_over(a, b),
        _ => 1,
    }
}

/// What the point of `curve` at `t` ([`at`]) comes to past one span, which goes with its part: a shifted
/// chart curve's is read over a range as well. 0 for any other curve.
pub(crate) fn point_work(curve: &Curve2, t: f64) -> usize {
    match curve {
        Curve2::OnChart(on) => on.spans_over(t, t).saturating_sub(1),
        _ => 0,
    }
}

/// What [`part_area`] comes to: the part's enclosure and, where `taylor`, the points at its ends and its
/// middle ([`split_at_middle`]).
fn area_work(curve: &Curve2, a: f64, b: f64, taylor: bool) -> usize {
    let points = if taylor {
        [a, 0.5 * (a + b), b].map(|t| point_work(curve, t))
    } else {
        [0; 3]
    };
    part_work(curve, a, b) + points.iter().sum::<usize>()
}

/// How many of `knots`, in order, lie strictly between `a` and `b`.
pub(crate) fn knots_within(knots: &[f64], a: f64, b: f64) -> usize {
    let (past, before) = (
        knots.partition_point(|&t| t <= a),
        knots.partition_point(|&t| t < b),
    );
    before.saturating_sub(past)
}

impl Boundary {
    /// The boundary of `rec`, from nothing.
    #[cfg(test)]
    pub(crate) fn build(rec: &FaceRecord) -> Self {
        Self::made(rec, None)
    }

    /// The boundary of `rec`, the same bits as [`Boundary::build`], each loop `seed` kept
    /// taking its pieces and its part of the area from it.
    pub(crate) fn made(rec: &FaceRecord, seed: Option<&Seed>) -> Self {
        Self::made_paid(rec, seed, None, &mut Free)
    }

    /// [`Boundary::made`], each step paid for first, and the ends of each use of its loops kept in
    /// `ends`. Where `pay` ends it, it is no answer. What a loop `seed` kept took to enclose is asked
    /// for at once.
    fn made_paid(
        rec: &FaceRecord,
        seed: Option<&Seed>,
        ends: Option<&mut Vec<(P, P)>>,
        pay: &mut impl Payer,
    ) -> Self {
        let mut pay = Counted::new(pay);
        let window = window(&rec.surface);
        let Some(mut tree) = Tree::build(rec, seed, ends, &mut pay) else {
            return Self {
                uv_box: None,
                tree: None,
                decided: false,
                work: pay.work,
            };
        };
        let sign = if tree.runs.is_empty() {
            Some(Ordering::Less)
        } else {
            tree.area_sign(rec, seed, &mut pay)
        };
        if sign == Some(Ordering::Greater) {
            tree.w_in = 1;
        }
        let decided = sign.is_some();
        let uv_box = uncut(&tree, decided, window).map(|b| within_domain(&rec.surface, b));
        Self {
            uv_box,
            tree: Some(tree),
            decided,
            work: pay.work,
        }
    }

    /// [`Boundary::made`] with `each` asked before every enclosure of a part of a curved pcurve, told
    /// what it comes to ([`part_work`], [`area_work`]): the boxes' halvings, every refinement of the
    /// area and the rounds past the last. A loop `seed` kept is asked for at once, for what it took to
    /// find, so the sum is that of a read from nothing ([`Boundary::work`]).
    ///
    /// # Errors
    ///
    /// `each`'s, at once: nothing of the boundary is given then.
    pub(crate) fn made_by<E>(
        rec: &FaceRecord,
        seed: Option<&Seed>,
        mut each: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut ended = None;
        let made = Self::made_paid(
            rec,
            seed,
            None,
            &mut Parts::new(|w| each(w).map_err(|e| ended = Some(e)).is_ok()),
        );
        ended.map_or(Ok(made), Err)
    }

    /// What the enclosures made for it come to ([`Boundary::made_by`]).
    pub(crate) const fn work(&self) -> usize {
        self.work
    }

    /// [`Boundary::uv_box`] before it is cut to the surface's domain ([`within_domain`]).
    pub(crate) fn uncut_box(&self, rec: &FaceRecord) -> Option<Extent2d> {
        uncut(self.tree.as_ref()?, self.decided, window(&rec.surface))
    }

    /// A box holding every pcurve of loop `lp`, as drawn; `None` for one of points alone.
    pub(crate) fn loop_box(&self, lp: usize) -> Option<Extent2d> {
        let t = self.tree.as_ref()?;
        let i = t.runs.binary_search_by_key(&lp, |r| r.lp as usize).ok()?;
        Some(t.nodes.get(t.runs.get(i)?.root as usize)?.bx)
    }

    /// Each run's loop index and its pieces' boxes, the runs in loop order.
    pub(crate) fn run_boxes(
        &self,
    ) -> impl ExactSizeIterator<Item = (usize, impl Iterator<Item = Extent2d> + '_)> + '_ {
        let (pieces, runs) = self
            .tree
            .as_ref()
            .map_or((&[][..], &[][..]), |t| (&t.pieces[..], &t.runs[..]));
        runs.iter().map(move |r| {
            let boxes = pieces
                .get(r.first as usize..r.end as usize)
                .unwrap_or_default()
                .iter()
                .map(|p| p.bx);
            (r.lp as usize, boxes)
        })
    }

    /// A box holding the face's region in uv: the hull of its loops when it has an outer
    /// loop, the domain's window (one period of a closed direction) when it has none, and
    /// `None` when that is unbounded.
    pub(crate) const fn uv_box(&self) -> Option<Extent2d> {
        self.uv_box
    }

    /// Whether the loops' signed area showed its sign, so the region is proved.
    pub(crate) const fn is_decided(&self) -> bool {
        self.decided
    }

    /// Whether the region is bounded by an outer loop, proved.
    pub(crate) fn is_bounded_region(&self) -> bool {
        self.decided && self.tree.as_ref().is_some_and(|t| t.w_in == 1)
    }

    /// The hull of all pieces used by `winding_of_lifts`, before domain clipping.
    pub(crate) fn winding_hull(&self) -> Option<Extent2d> {
        self.tree.as_ref().filter(|_| self.decided)?.hull
    }

    /// How many pieces the uses are cut into.
    pub(crate) fn pieces(&self) -> usize {
        self.tree.as_ref().map_or(0, |t| t.pieces.len())
    }

    /// How many pieces, and how many bytes the cell holds on the heap.
    #[cfg(test)]
    pub(crate) fn footprint(&self) -> (usize, usize) {
        self.tree.as_ref().map_or((0, 0), |t| {
            (
                t.pieces.len(),
                t.pieces.capacity() * size_of::<Piece>()
                    + t.nodes.capacity() * size_of::<Node>()
                    + t.runs.capacity() * size_of::<Run>()
                    + t.areas.capacity() * size_of::<(Ivl, usize)>(),
            )
        })
    }

    /// Where `p` lies against the region; `None` when the enclosures cannot tell (the
    /// area's sign never showed, every ray met an endpoint level with `p`, or the halving
    /// budget ran out).
    pub(crate) fn side(&self, rec: &FaceRecord, p: Point2) -> Option<UvSide> {
        self.side_kept(rec, p, None)
    }

    /// [`Boundary::side`], the pcurves' enclosures read from and kept in `kept`
    /// ([`Enclosed`]): the same answer, bit for bit, as a query that keeps none.
    pub(crate) fn side_kept(
        &self,
        rec: &FaceRecord,
        p: Point2,
        kept: Option<&mut Enclosed>,
    ) -> Option<UvSide> {
        self.side_paid(rec, p, kept, &mut Free)
    }

    /// [`Boundary::side`] with `pay` asked before each step, however large.
    pub(crate) fn side_by<E>(
        &self,
        rec: &FaceRecord,
        p: Point2,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        paid_whole(pay, |pay| self.side_paid(rec, p, None, pay))
    }

    /// [`Boundary::side_kept`], each step paid for first; `None` too where `pay` ends it.
    fn side_paid(
        &self,
        rec: &FaceRecord,
        p: Point2,
        kept: Option<&mut Enclosed>,
        pay: &mut impl Payer,
    ) -> Option<UvSide> {
        let tree = self.tree.as_ref().filter(|_| self.decided)?;
        if !(p.x.is_finite() && p.y.is_finite()) {
            return None;
        }
        let dom = rec.surface.domain();
        let mut edge = false;
        if tree.w_in == 0 {
            for (d, x) in [(dom.u, p.x), (dom.v, p.y)] {
                match axis_side(d, x) {
                    UvSide::Outside => return Some(UvSide::Outside),
                    UvSide::Near => edge = true,
                    UvSide::Inside => {}
                }
            }
        }
        let Some(hull) = tree.hull else {
            // No loop: the whole domain.
            return Some(if edge { UvSide::Near } else { UvSide::Inside });
        };
        let us = Lifts::over(dom.u, [p.x, p.x], [hull.min().x, hull.max().x])?;
        let vs = Lifts::over(dom.v, [p.y, p.y], [hull.min().y, hull.max().y])?;
        if !pay.stores(|| 1 + (us.len() + vs.len()) / READ_PER_UNIT) {
            return None;
        }
        let (us, vs) = (us.list(), vs.list());
        match tree.winding_of_lifts(rec, &us, &vs, kept, pay) {
            Step::Near => Some(UvSide::Near),
            Step::Undecided | Step::Unpaid => None,
            Step::Count(w) if w != tree.w_in => Some(UvSide::Outside),
            Step::Count(_) if edge => Some(UvSide::Near),
            Step::Count(_) => Some(UvSide::Inside),
        }
    }
}

impl Boundary {
    /// Where the whole of `cell` lies against the region: [`UvSide::Inside`] or
    /// [`UvSide::Outside`] when no boundary piece reaches it and the winding number shows it,
    /// [`UvSide::Near`] when a piece may meet it (or it may cross a domain end of a face of
    /// holes alone); `None` when the enclosures cannot tell.
    pub(crate) fn side_cell(&self, rec: &FaceRecord, cell: Extent2d) -> Option<UvSide> {
        self.side_cell_kept(rec, cell, None)
    }

    /// [`Boundary::side_cell`], the pcurves' enclosures read from and kept in `kept`
    /// ([`Enclosed`]): the same answer, bit for bit, as a query that keeps none.
    pub(crate) fn side_cell_kept(
        &self,
        rec: &FaceRecord,
        cell: Extent2d,
        kept: Option<&mut Enclosed>,
    ) -> Option<UvSide> {
        self.side_cell_paid(rec, cell, kept, &mut Free)
    }

    /// [`Boundary::side_cell`] with `pay` asked before each step, however large.
    pub(crate) fn side_cell_by<E>(
        &self,
        rec: &FaceRecord,
        cell: Extent2d,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<UvSide>, E> {
        paid_whole(pay, |pay| self.side_cell_paid(rec, cell, None, pay))
    }

    /// [`Boundary::side_cell_kept`], each step paid for first; `None` too where `pay` ends it.
    fn side_cell_paid(
        &self,
        rec: &FaceRecord,
        cell: Extent2d,
        kept: Option<&mut Enclosed>,
        pay: &mut impl Payer,
    ) -> Option<UvSide> {
        let tree = self.tree.as_ref().filter(|_| self.decided)?;
        let (lo, hi) = (cell.min(), cell.max());
        if !(lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite()) {
            return None;
        }
        let dom = rec.surface.domain();
        let mut edge = false;
        if tree.w_in == 0 {
            for (d, a, b) in [(dom.u, lo.x, hi.x), (dom.v, lo.y, hi.y)] {
                if axis_side(d, a) != UvSide::Inside || axis_side(d, b) != UvSide::Inside {
                    edge = true;
                }
            }
        }
        let Some(hull) = tree.hull else {
            return Some(if edge { UvSide::Near } else { UvSide::Inside });
        };
        // the very lists collected, no longer than MOST_LIFTS each
        let us = Lifts::over(dom.u, [lo.x, hi.x], [hull.min().x, hull.max().x])?;
        let vs = Lifts::over(dom.v, [lo.y, hi.y], [hull.min().y, hull.max().y])?;
        if !pay.stores(|| 1 + (us.len() + vs.len()) / READ_PER_UNIT) {
            return None;
        }
        let (us, vs) = (us.list(), vs.list());
        match tree.winding_of_lifts(rec, &us, &vs, kept, pay) {
            Step::Unpaid => None,
            Step::Count(w) if w != tree.w_in => Some(UvSide::Outside),
            Step::Undecided if !edge => None,
            Step::Count(_) if !edge => Some(UvSide::Inside),
            _ => Some(UvSide::Near),
        }
    }
}

impl Tree {
    /// The pieces and tree of `rec`'s loops; `None` when a piece cannot be enclosed. A
    /// loop `seed` kept takes its pieces (their boxes and starts are a function of the loop
    /// alone). `pay` is asked before each step, and ends it with `None`.
    fn build(
        rec: &FaceRecord,
        seed: Option<&Seed>,
        mut kept_ends: Option<&mut Vec<(P, P)>>,
        pay: &mut impl Payer,
    ) -> Option<Self> {
        let mut pieces = Vec::new();
        let mut runs = Vec::new();
        for (li, lp) in rec.loops.iter().enumerate() {
            if !pay.stores(|| 1 + lp.uses.len() / READ_PER_UNIT) {
                return None;
            }
            if lp.uses.iter().all(|u| matches!(u.geom, UseGeom::Point(_))) {
                // A loop of points (or none) bounds no area.
                continue;
            }
            let first = pieces.len();
            let mut pay = Counted::new(&mut *pay);
            if let Some(kept) = seed.and_then(|s| s.loops.get(li)?.as_ref()) {
                let li = li as u32;
                if kept.work > 0 && !pay.takes(|| kept.work) {
                    return None;
                }
                pieces.extend(kept.pieces.iter().map(|p| Piece {
                    src: match p.src {
                        Src::Part {
                            us, lo, hi, rev, ..
                        } => Src::Part {
                            lp: li,
                            us,
                            lo,
                            hi,
                            rev,
                        },
                        Src::Gap => Src::Gap,
                    },
                    ..*p
                }));
                runs.push(Run {
                    first: first as u32,
                    end: pieces.len() as u32,
                    root: 0,
                    lp: li,
                    work: pay.work,
                });
                continue;
            }
            let ended: Vec<Ended> =
                (lp.uses.iter().map(|u| use_ends(u, &mut pay))).collect::<Option<_>>()?;
            if let Some(kept) = &mut kept_ends {
                kept.extend(ended.iter().map(|e| e.ends));
            }
            for (ui, u) in lp.uses.iter().enumerate() {
                if let UseGeom::Pcurve { curve, interval } = &u.geom {
                    let rev = u.sense == Sense::Reversed;
                    let n = if matches!(curve, Curve2::Line(_)) {
                        1
                    } else {
                        PARTS
                    };
                    let mut cut = Vec::new();
                    let hold = ended.get(ui)?.hold;
                    for (a, b) in parts(interval.min(), interval.max(), n) {
                        let mut left = SPLIT_BUDGET;
                        enclosed(curve, a, b, SPLITS, &mut left, &mut cut, &mut pay)?;
                    }
                    if rev {
                        cut.reverse();
                    }
                    for (a, b, bx) in cut {
                        let from = if rev { b } else { a };
                        let more = point_work(curve, from);
                        if more > 0 && !pay.takes(|| more) {
                            return None;
                        }
                        pieces.push(Piece {
                            start: at(curve, from)?,
                            bx: hold.and_then(|h| bx.intersect(h)).unwrap_or(bx),
                            src: Src::Part {
                                lp: li as u32,
                                us: ui as u32,
                                lo: a,
                                hi: b,
                                rev,
                            },
                        });
                    }
                }
                let end = ended.get(ui)?.ends.1;
                let next = ended.get((ui + 1) % ended.len())?.ends.0;
                if !same_point(end, next) {
                    pieces.push(Piece {
                        start: end,
                        bx: uv_box(hull(end, next))?,
                        src: Src::Gap,
                    });
                }
            }
            if pieces.len() > first {
                runs.push(Run {
                    first: first as u32,
                    end: pieces.len() as u32,
                    root: 0,
                    lp: li as u32,
                    work: pay.work,
                });
            }
        }
        let mut nodes = Vec::new();
        // each level of the tree reads every box once
        let levels = || (pieces.len().max(1).ilog2() + 2) as usize;
        if !pay.stores(|| 1 + pieces.len() * levels() / READ_PER_UNIT) {
            return None;
        }
        for run in &mut runs {
            run.root = node(&pieces, run.first, run.end, &mut nodes)?;
        }
        let hull = pieces.iter().map(|p| p.bx).reduce(Extent2d::union);
        pieces.shrink_to_fit();
        nodes.shrink_to_fit();
        runs.shrink_to_fit();
        Some(Self {
            pieces,
            nodes,
            runs,
            areas: Vec::new(),
            hull,
            w_in: 0,
        })
    }

    /// The sign of the chains' signed area, refined until it shows; each loop `seed` kept
    /// taking its parts from it.
    ///
    /// Two uses of a loop that undo each other ([`LoopRecord::undone`]: a slit's) hold no area
    /// together and are left out of it, the steps over the gaps at their ends kept.
    /// perf: a slit alone holds exactly none, whose sign no refinement of its two runs shows (the
    /// helix two walls touch along, row PF7888).
    ///
    /// `pay` is asked before each step, and ends it with `None`.
    fn area_sign(
        &mut self,
        rec: &FaceRecord,
        seed: Option<&Seed>,
        pay: &mut impl Payer,
    ) -> Option<Ordering> {
        if !pay.stores(|| undone_work(rec)) {
            return None;
        }
        let undone: Vec<(u32, u32)> = self
            .runs
            .iter()
            .filter_map(|run| Some((run.lp, rec.loops.get(run.lp as usize)?.undone())))
            .flat_map(|(lp, uses)| uses.into_iter().map(move |us| (lp, us as u32)))
            .collect();
        for (at, (k, taylor)) in AREA_REFINE.into_iter().enumerate() {
            let a = self.area(rec, &undone, at, (k, taylor), seed, pay);
            let Some(a) = a else {
                // Only whole refinements are kept. A part this cut leaves without an enclosure (its
                // end beside a pole) is halved alone below.
                self.areas.truncate(at * self.runs.len());
                break;
            };
            if a.lo > 0.0 {
                return Some(Ordering::Greater);
            }
            if a.hi < 0.0 {
                return Some(Ordering::Less);
            }
        }
        self.adapt_sign(rec, &undone, pay)
    }

    /// The sign of the last cut's area with its widest curved parts halved in rounds:
    /// each round halves every curved part at least half as wide as the widest, until the
    /// sign shows, [`ADAPT_ROUNDS`] pass or the parts added would pass [`ADAPT_PARTS`]. Where the
    /// uniform cuts leave a few parts wide (beside a pole), this reaches them alone.
    fn adapt_sign(
        &self,
        rec: &FaceRecord,
        undone: &[(u32, u32)],
        pay: &mut impl Payer,
    ) -> Option<Ordering> {
        let (k, taylor) = *AREA_REFINE.last()?;

        let mut fixed = Ivl::from(0.0);
        // Each part of a curve, whether it is walked down, its run's middle and its area.
        let mut curved: Vec<(&Curve2, [f64; 2], bool, Ivl, Ivl)> = Vec::new();
        for run in &self.runs {
            let c = self.middle(run)?;
            for i in run.first..run.end {
                match self.piece_area(rec, undone, run, i, c, pay)? {
                    Contrib::Fixed(a) => fixed = fixed + a,
                    Contrib::Curved(curve, lo, hi, rev) => {
                        for (a, b) in parts(lo, hi, k) {
                            let area = paid_area(curve, [a, b], c, taylor, pay)?;
                            curved.push((curve, [a, b], rev, c, area));
                        }
                    }
                }
            }
        }
        let signed = |rev: bool, a: Ivl| if rev { neg(a) } else { a };
        // The parts the rounds add, against [`ADAPT_PARTS`].
        let mut added = 0_usize;
        for _ in 0..ADAPT_ROUNDS {
            // each round goes over all of them a few times
            if !pay.stores(|| 1 + curved.len() / 4) {
                return None;
            }
            let total = curved
                .iter()
                .fold(fixed, |t, &(_, _, rev, _, a)| t + signed(rev, a));
            // A part not enclosed (beside a pole) is the widest and is halved below, as the
            // boxes' parts are ([`SPLITS`]); the sign shows only once it is enclosed.
            if total.lo > 0.0 {
                return Some(Ordering::Greater);
            }
            if total.hi < 0.0 {
                return Some(Ordering::Less);
            }
            let widest = curved.iter().map(|p| p.4.hi - p.4.lo).fold(0.0, f64::max);
            let wide = |a: Ivl| a.hi - a.lo >= 0.5 * widest;
            let more = curved.iter().filter(|p| wide(p.4)).count();
            added += more;
            if more == 0 || added > ADAPT_PARTS {
                return None;
            }
            let mut next = Vec::with_capacity(curved.len() + more);
            for &(curve, [a, b], rev, c, area) in &curved {
                if !wide(area) {
                    next.push((curve, [a, b], rev, c, area));
                    continue;
                }
                let m = 0.5 * (a + b);
                if !(a < m && m < b) {
                    return None;
                }
                for half in [[a, m], [m, b]] {
                    let area = paid_area(curve, half, c, taylor, pay)?;
                    next.push((curve, half, rev, c, area));
                }
            }
            curved = next;
        }
        None
    }

    /// The `u` that `run`'s part of the area is about: the middle of its own box. A run is a
    /// closed chain, so its area is the same about any `u`.
    /// perf: a function of the loop alone, so an edit that moves the face's hull (a cut
    /// through its outline) keeps the parts of the loops it leaves alone.
    fn middle(&self, run: &Run) -> Option<Ivl> {
        Some(Ivl::from(self.nodes.get(run.root as usize)?.bx.mid().x))
    }

    /// An enclosure of `sum ∮ (u - c) dv` over every chain, `c` its own middle, each curved
    /// part cut `k` more times, a smooth one's second-order form met where `taylor`
    /// (refinement `at`, the next not tried): the sum of the runs' parts in loop order, each
    /// kept in `areas`.
    fn area(
        &mut self,
        rec: &FaceRecord,
        undone: &[(u32, u32)],
        at: usize,
        (k, taylor): (usize, bool),
        seed: Option<&Seed>,
        pay: &mut impl Payer,
    ) -> Option<Ivl> {
        self.areas.reserve_exact(self.runs.len());
        let mut total = Ivl::from(0.0);
        for run in &self.runs {
            let kept = seed.and_then(|s| {
                s.loops
                    .get(run.lp as usize)?
                    .as_ref()?
                    .area
                    .get(at)
                    .copied()
            });
            let part = match kept {
                Some((_, work)) if work > 0 && !pay.takes(|| work) => return None,
                Some(kept) => kept,
                None => {
                    let mut pay = Counted::new(&mut *pay);
                    let a = self.run_area(rec, undone, run, (k, taylor), &mut pay)?;
                    (a, pay.work)
                }
            };
            self.areas.push(part);
            total = total + part.0;
        }
        total.is_finite().then_some(total)
    }

    /// Run `run`'s part of [`Tree::area`]: a straight piece's integral exactly, a circular
    /// part's in closed form, any other curved part's by [`part_area`].
    fn run_area(
        &self,
        rec: &FaceRecord,
        undone: &[(u32, u32)],
        run: &Run,
        (k, taylor): (usize, bool),
        pay: &mut impl Payer,
    ) -> Option<Ivl> {
        let c = self.middle(run)?;
        if !pay.stores(|| 1 + (run.end - run.first) as usize / READ_PER_UNIT) {
            return None;
        }
        let mut total = Ivl::from(0.0);
        for i in run.first..run.end {
            total = total
                + match self.piece_area(rec, undone, run, i, c, pay)? {
                    Contrib::Fixed(a) => a,
                    Contrib::Curved(curve, lo, hi, rev) => {
                        let mut sum = Ivl::from(0.0);
                        for (a, b) in parts(lo, hi, k) {
                            sum = sum + paid_area(curve, [a, b], c, taylor, pay)?;
                        }
                        if rev { neg(sum) } else { sum }
                    }
                };
        }
        total.is_finite().then_some(total)
    }

    /// Piece `i` of `run`'s part of the area: a straight piece's integral exactly and a
    /// circular part's in closed form, or the curved part to cut; none for a part of a use
    /// in `undone` (loop, use; in order).
    fn piece_area<'r>(
        &self,
        rec: &'r FaceRecord,
        undone: &[(u32, u32)],
        run: &Run,
        i: u32,
        c: Ivl,
        pay: &mut impl Payer,
    ) -> Option<Contrib<'r>> {
        let piece = self.pieces.get(i as usize)?;
        let end = self.end_of(run, i)?;
        let straight = |a: P, b: P| ((a.x + b.x) * Ivl::from(0.5) - c) * (b.y - a.y);
        Some(match piece.src {
            Src::Gap => Contrib::Fixed(straight(piece.start, end)),
            Src::Part { lp, us, .. } if undone.binary_search(&(lp, us)).is_ok() => {
                Contrib::Fixed(Ivl::from(0.0))
            }
            Src::Part {
                lp,
                us,
                lo,
                hi,
                rev,
            } => {
                let curve = pcurve(rec, lp, us)?;
                if matches!(curve, Curve2::Line(_)) {
                    Contrib::Fixed(straight(piece.start, end))
                } else if let Curve2::Circle(circle) = curve {
                    if !pay.takes(|| 1) {
                        return None;
                    }
                    let sum = arc_area(circle, curve, lo, hi, c)?;
                    Contrib::Fixed(if rev { neg(sum) } else { sum })
                } else {
                    Contrib::Curved(curve, lo, hi, rev)
                }
            }
        })
    }

    /// The end of piece `i` of `run`: the next piece's start, round the loop.
    fn end_of(&self, run: &Run, i: u32) -> Option<P> {
        let next = if i + 1 >= run.end { run.first } else { i + 1 };
        Some(self.pieces.get(next as usize)?.start)
    }

    /// The winding number of the chains about the lifted point `q`, trying the rays in turn
    /// ([`rot`]): [`Step::Count`] once a ray decides it, [`Step::Near`] when a piece meets
    /// `q` at the finest halving, [`Step::Undecided`] when no ray decides it.
    fn winding_at(
        &self,
        rec: &FaceRecord,
        q: (Ivl, Ivl),
        budget: &mut u32,
        mut kept: Option<&mut Enclosed>,
        pay: &mut impl Payer,
    ) -> Step {
        'rays: for r in 0..RAYS {
            let q = rot(r, q);
            let mut w = 0;
            for run in &self.runs {
                match self.walk(rec, run, run.root, r, q, budget, kept.as_deref_mut(), pay) {
                    Step::Count(c) => w += c,
                    Step::Near => return Step::Near,
                    Step::Undecided => continue 'rays,
                    Step::Unpaid => return Step::Unpaid,
                }
            }
            return Step::Count(w);
        }
        Step::Undecided
    }

    /// The winding number of the chains about the point whose lifts are `us` x `vs`: the
    /// sum of the winding numbers about every lift ([`Step::Count`]), [`Step::Near`] where a
    /// piece meets a lift, [`Step::Undecided`] where no ray decides a lift.
    ///
    /// The loops are drawn once each in uv, a hole wherever its pcurves were charted: a hole
    /// across a cylinder's seam may lie a period away from the outer loop, partly or wholly
    /// (row `PF6009`: bore B's rounded hole in bore A's wall, drawn past the outer loop's
    /// window). On the closed surface a loop's region is the union of its lifts, so the
    /// winding number about a point of the surface is the sum over the point's lifts of the
    /// winding numbers in the plane; one lift alone counts the outer loop and misses the hole
    /// drawn a period over.
    fn winding_of_lifts(
        &self,
        rec: &FaceRecord,
        us: &[Ivl],
        vs: &[Ivl],
        mut kept: Option<&mut Enclosed>,
        pay: &mut impl Payer,
    ) -> Step {
        let mut budget = BUDGET;
        let (mut w, mut near, mut unknown) = (0, false, false);
        // perf: a lift wholly off the hull of every piece's box is outside every loop, its
        // winding number 0 (the same answer the rays give, without walking them).
        let off = |x: Ivl, lo: f64, hi: f64| x.hi < lo || x.lo > hi;
        let hull = self.hull;
        for &u in us {
            for &v in vs {
                if !pay.stores(|| 1) {
                    return Step::Unpaid;
                }
                if hull
                    .is_some_and(|h| off(u, h.min().x, h.max().x) || off(v, h.min().y, h.max().y))
                {
                    continue;
                }
                match self.winding_at(rec, (u, v), &mut budget, kept.as_deref_mut(), pay) {
                    Step::Count(c) => w += c,
                    Step::Near => near = true,
                    Step::Undecided => unknown = true,
                    Step::Unpaid => return Step::Unpaid,
                }
            }
        }
        if near {
            Step::Near
        } else if unknown {
            Step::Undecided
        } else {
            Step::Count(w)
        }
    }

    /// The crossings of ray `r` from `q` by the pieces under `node`.
    #[allow(clippy::too_many_arguments)]
    fn walk(
        &self,
        rec: &FaceRecord,
        run: &Run,
        node: u32,
        r: u8,
        q: (Ivl, Ivl),
        budget: &mut u32,
        mut kept: Option<&mut Enclosed>,
        pay: &mut impl Payer,
    ) -> Step {
        if !pay.stores(|| 1) {
            return Step::Unpaid;
        }
        let Some(n) = self.nodes.get(node as usize) else {
            return Step::Undecided;
        };
        match classify(rot(r, box_ivl(n.bx)), q) {
            Class::Zero => Step::Count(0),
            Class::Ahead => {
                let start = self.pieces.get(n.first as usize).map(|p| p.start);
                let end = self.end_of(run, n.end - 1);
                match (start, end) {
                    (Some(s), Some(e)) => crossing(rot_p(r, s), rot_p(r, e), q),
                    _ => Step::Undecided,
                }
            }
            Class::Meets if n.right == 0 => {
                let mut sum = Step::Count(0);
                for i in n.first..n.end {
                    sum = sum.then(|| {
                        self.piece_step(rec, run, i, r, q, budget, kept.as_deref_mut(), pay)
                    });
                }
                sum
            }
            Class::Meets => self
                .walk(rec, run, node + 1, r, q, budget, kept.as_deref_mut(), pay)
                .then(|| self.walk(rec, run, n.right, r, q, budget, kept, pay)),
        }
    }

    /// The crossings of ray `r` from `q` by piece `i`.
    #[allow(clippy::too_many_arguments)]
    fn piece_step(
        &self,
        rec: &FaceRecord,
        run: &Run,
        i: u32,
        r: u8,
        q: (Ivl, Ivl),
        budget: &mut u32,
        kept: Option<&mut Enclosed>,
        pay: &mut impl Payer,
    ) -> Step {
        let (Some(piece), Some(end)) = (self.pieces.get(i as usize), self.end_of(run, i)) else {
            return Step::Undecided;
        };
        match classify(rot(r, box_ivl(piece.bx)), q) {
            Class::Zero => Step::Count(0),
            Class::Ahead => crossing(rot_p(r, piece.start), rot_p(r, end), q),
            Class::Meets => {
                let seg = match piece.src {
                    Src::Gap => Seg::Gap(piece.start, end),
                    Src::Part { lp, us, rev, .. } => match pcurve(rec, lp, us) {
                        Some(curve) => Seg::Part(curve, rev, (lp, us)),
                        None => return Step::Undecided,
                    },
                };
                let (a, b) = match piece.src {
                    Src::Gap => (0.0, 1.0),
                    Src::Part { lo, hi, .. } => (lo, hi),
                };
                let mut kept = kept;
                halve(&seg, a, b, r, q, DEPTH, budget, &mut kept, pay)
            }
        }
    }
}

/// A piece being halved: a pcurve (walked down when `true`; its loop and use) or a
/// straight gap.
enum Seg<'a> {
    Part(&'a Curve2, bool, (u32, u32)),
    Gap(P, P),
}

/// The enclosures of a face's pcurves that [`halve`] works out, kept across the queries of
/// one caller ([`crate::CellSides`]): over a range `a..b` and at a point `t` of the pcurve
/// of use `us` of loop `lp`. Each is a function of the pcurve and the parameters' bits
/// alone, so a kept one is the same bits as one worked out afresh, and a query reading them
/// answers as one that keeps none. A quadtree's cells near one vertex halve the same pieces
/// down the same dyadic ranges again and again (row `PF3710`: two thirds of a thread's
/// corner cells' halvings).
#[derive(Debug, Default)]
pub(crate) struct Enclosed {
    ranges: HashMap<(u32, u32, u64, u64), P, FixedState>,
    points: HashMap<(u32, u32, u64), P, FixedState>,
}

impl Seg<'_> {
    /// What the enclosure over `a..b` comes to ([`part_work`]).
    fn part_work(&self, a: f64, b: f64) -> usize {
        match self {
            Self::Part(c, ..) => part_work(c, a, b),
            Self::Gap(..) => 1,
        }
    }

    /// What the points at `ts` come to ([`point_work`]).
    fn points_work<const N: usize>(&self, ts: [f64; N]) -> usize {
        match self {
            Self::Part(c, ..) => ts.iter().map(|&t| 1 + point_work(c, t)).sum(),
            Self::Gap(..) => 1,
        }
    }

    fn enclose(&self, t: Ivl) -> P {
        match self {
            Self::Part(c, ..) => c.point_over(t),
            Self::Gap(a, b) => Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)),
        }
    }

    /// An enclosure of the point at `t`, read from `kept` where a query worked it out.
    fn enclose_at(&self, t: f64, kept: &mut Option<&mut Enclosed>) -> P {
        match (self, kept) {
            (Self::Part(c, _, (lp, us)), Some(k)) => *k
                .points
                .entry((*lp, *us, t.to_bits()))
                .or_insert_with(|| c.point_over(Ivl::from(t))),
            _ => self.enclose(Ivl::from(t)),
        }
    }

    /// An enclosure over `a..b`, `a < b`, read from `kept` where a query worked it out.
    fn enclose_range(&self, a: f64, b: f64, kept: &mut Option<&mut Enclosed>) -> P {
        match (self, kept) {
            (Self::Part(c, _, (lp, us)), Some(k)) => *k
                .ranges
                .entry((*lp, *us, a.to_bits(), b.to_bits()))
                .or_insert_with(|| c.enclose_over(a, b)),
            (Self::Part(c, ..), None) => c.enclose_over(a, b),
            (Self::Gap(..), _) => self.enclose(Ivl::new(a, b)),
        }
    }

    /// `range`, an enclosure over `a..b`, met with the mean value form about the middle
    /// `m`: the point at `m` plus the derivative's enclosure over `a..b` times `[a - m, b -
    /// m]`, every step rounded outward. Both hold the pcurve over `a..b` (it is continuous in
    /// uv, as a loop's pcurve is), so their meet does. Its width falls as the range's
    /// length squared times the derivative's width, where an [`OnChart`]'s plain enclosure
    /// charts the 3-D curve's box and keeps that box's wrapping (PF4239: a nearly flat
    /// cone's mitre hyperbola, its `v` range 250 times its own over a piece 0.05 long, so
    /// a query beside it spent its whole budget halving). `range` where the meet is empty
    /// (only rounding apart) or the seg is a gap, which is straight.
    ///
    /// [`OnChart`]: scx_curve::OnChart
    fn centred(&self, a: f64, b: f64, range: P) -> P {
        let Self::Part(c, ..) = self else {
            return range;
        };
        let mid = a + 0.5 * (b - a);
        let m = c.point_over(Ivl::from(mid));
        let [d] = c.enclose_jet_over(a, b).d;
        let span = (Ivl::from(a) - Ivl::from(mid)).hull(Ivl::from(b) - Ivl::from(mid));
        let meet = |x: Ivl, y: Ivl| {
            let i = Ivl::new(x.lo.max(y.lo), x.hi.min(y.hi));
            (i.lo <= i.hi).then_some(i)
        };
        match (
            meet(range.x, m.x + d.x * span),
            meet(range.y, m.y + d.y * span),
        ) {
            (Some(x), Some(y)) => Point2::new(x, y),
            _ => range,
        }
    }

    /// The start and end parameters of `a..b` in the walking direction.
    const fn ends(&self, a: f64, b: f64) -> (f64, f64) {
        match self {
            Self::Part(_, true, _) => (b, a),
            _ => (a, b),
        }
    }
}

/// The crossings of ray `r` from `q` by `seg` over `a..b`, halving where its box meets `q`;
/// the enclosures read from and kept in `kept` where the caller keeps them ([`Enclosed`]).
#[allow(clippy::too_many_arguments)]
fn halve(
    seg: &Seg<'_>,
    a: f64,
    b: f64,
    r: u8,
    q: (Ivl, Ivl),
    depth: u32,
    budget: &mut u32,
    kept: &mut Option<&mut Enclosed>,
    pay: &mut impl Payer,
) -> Step {
    if *budget == 0 {
        return Step::Undecided;
    }
    *budget -= 1;
    if !pay.takes(|| seg.part_work(a, b)) {
        return Step::Unpaid;
    }
    let range = seg.enclose_range(a, b, kept);
    let Some(bx) = uv_box(range) else {
        return Step::Undecided;
    };
    let mut class = classify(rot(r, box_ivl(bx)), q);
    // An `OnChart` pcurve's box still meeting the ray after `CENTRED_FROM` halvings is tried
    // again met with the mean value form before it is halved further ([`Seg::centred`]).
    // perf: one point and one derivative enclosure per such box; none above that depth.
    if matches!(class, Class::Meets)
        && DEPTH - depth >= CENTRED_FROM
        && matches!(seg, Seg::Part(Curve2::OnChart(_), ..))
        && (pay.takes(|| seg.part_work(a, b) + seg.points_work([0.5 * (a + b)])))
        && let Some(bx) = uv_box(seg.centred(a, b, range))
    {
        class = classify(rot(r, box_ivl(bx)), q);
    }
    if pay.ended() {
        return Step::Unpaid;
    }
    match class {
        Class::Zero => Step::Count(0),
        Class::Ahead => {
            if !pay.takes(|| seg.points_work([a, b])) {
                return Step::Unpaid;
            }
            let (s, e) = seg.ends(a, b);
            crossing(
                rot_p(r, seg.enclose_at(s, kept)),
                rot_p(r, seg.enclose_at(e, kept)),
                q,
            )
        }
        Class::Meets => {
            if !pay.takes(|| seg.points_work(SPLIT_AT.map(|f| a + f * (b - a)))) {
                return Step::Unpaid;
            }
            let (m, inside) = split(seg, a, b, r, q, kept);
            if inside || depth == 0 || !(a < m && m < b) {
                return Step::Near;
            }
            halve(seg, a, m, r, q, depth - 1, budget, kept, pay)
                .then(|| halve(seg, m, b, r, q, depth - 1, budget, kept, pay))
        }
    }
}

/// Where to halve `a..b`: the middle, or the first of a few points beside it whose
/// position is not level with `q`. The halves share that point as an end, and a shared end
/// level with `q` leaves both undecided on this ray however far they are halved; the
/// middle of an arc lands there whenever `q` sits on a dyadic angle, such as a cell edge
/// at `u = o.x + R cos(pi/4)`. Any split is exact, so this only picks a decidable one.
///
/// Also whether the middle's enclosure lies wholly inside `q`: then the boundary has a
/// point in the queried box, so the box meets it and is [`UvSide::Near`] at once, where
/// halving on would only reach the same answer at [`DEPTH`] (PF2449: a cell straddling a
/// face's rim, each query 48 halvings deep). Only on the axis rays, whose turns are exact,
/// so the turned box is the queried one; an oblique ray's turned box is an enclosure, larger
/// than the true image, and a point in it need not be in `q`.
fn split(
    seg: &Seg<'_>,
    a: f64,
    b: f64,
    r: u8,
    q: (Ivl, Ivl),
    kept: &mut Option<&mut Enclosed>,
) -> (f64, bool) {
    let within = |p: P| {
        r < 4 && q.0.lo <= p.x.lo && p.x.hi <= q.0.hi && q.1.lo <= p.y.lo && p.y.hi <= q.1.hi
    };
    for f in SPLIT_AT {
        let m = a + f * (b - a);
        let p = rot_p(r, seg.enclose_at(m, kept));
        if p.y.lo >= q.1.hi || p.y.hi < q.1.lo {
            return (m, false);
        }
        if within(p) {
            return (m, true);
        }
    }
    (0.5 * (a + b), false)
}

/// `∫ (u - c) v' dt` over `[a, b]` of `curve`, enclosed: the mean value form
/// `(b - a) (u(I) - c) v'(I)`. Where `taylor` (the first form left the sign open), it is met
/// with the split at the middle `m`, `(u(m) - c) (v(b) - v(a)) + (b - a) (u(I) - u(m)) v'(I)`,
/// exact because `∫ (u - c) v' = (u(m) - c) ∫ v' + ∫ (u - u(m)) v'`. Its first term's width is
/// the point values' rounding, not `(b - a) |u - c|` times the width of `v'`, and its second
/// term's width falls as the part's length squared times the width of `v'` alone: a part whose
/// `v'` is wide (a pcurve through a moved chart) gains most. `u(m)`, `v(a)` and `v(b)` are
/// interval point values of the same pcurve, lifted as its enclosures are, so the difference
/// is the curve's own; where one is not finite (at a pole or a chart's singular spot) the part
/// keeps its other forms (PF940). And where the curve is smooth over the part (an ellipse,
/// parabola or hyperbola, or a NURBS curve with no knot inside it), met with the second-order
/// Taylor form about `m`,
/// `(b - a) g(m) + g'(m) ∫ (t - m) + g''(I) ∫ (t - m)^2 / 2` with `g = (u - c) v'` and
/// `g'' = u'' v' + 2 u' v'' + (u - c) v'''`, whose remainder is enclosed so because
/// `(t - m)^2 >= 0` (Moore, Kearfott and Cloud, *Introduction to Interval Analysis*,
/// ch. 9). The mean value form's width falls as the part's length squared, this one's as
/// its cube. Research 80, EC2.
fn part_area(curve: &Curve2, a: f64, b: f64, c: Ivl, taylor: bool) -> Ivl {
    let j = curve.enclose_jet_over(a, b);
    let [d] = j.d;
    let w = Ivl::from(b) - Ivl::from(a);
    let first = w * (j.point.x - c) * d.y;
    let smooth = match curve {
        Curve2::Ellipse(_) | Curve2::Parabola(_) | Curve2::Hyperbola(_) => true,
        Curve2::Nurbs(n) => knots_within(n.knots(), a, b) == 0,
        _ => false,
    };
    if !taylor {
        return first;
    }
    let m = 0.5 * (a + b);
    let first = meet(first, split_at_middle(curve, [a, m, b], c, w, j.point.x, d));
    if !smooth {
        return first;
    }
    let p = curve.jet_over::<Ivl, 2>(Ivl::from(m), Approach::Above);
    let [p1, p2] = p.d;
    let um = p.point.x - c;
    let g = um * p1.y;
    let g1 = p1.x * p1.y + um * p2.y;
    let q = curve.enclose_derivs_over::<3>(Ivl::new(a, b));
    let [q1, q2, q3] = q.d;
    let g2 = q2.x * q1.y + Ivl::from(2.0) * q1.x * q2.y + (q.point.x - c) * q3.y;
    let (ra, rb) = (Ivl::from(a) - Ivl::from(m), Ivl::from(b) - Ivl::from(m));
    let m1 = (rb * rb - ra * ra) * Ivl::from(0.5);
    let m2 = (rb * rb * rb - ra * ra * ra) / Ivl::from(6.0);
    let second = w * g + g1 * m1 + g2 * m2;
    meet(first, Some(second))
}

/// [`part_area`] once `pay` allows it.
fn paid_area(
    curve: &Curve2,
    [a, b]: [f64; 2],
    c: Ivl,
    taylor: bool,
    pay: &mut impl Payer,
) -> Option<Ivl> {
    pay.takes(|| area_work(curve, a, b, taylor))
        .then(|| part_area(curve, a, b, c, taylor))
}

/// The split form of [`part_area`] over `[a, b]`, `m` its middle and `w` its width:
/// `(u(m) - c) (v(b) - v(a)) + w (u_box - u(m)) v'(I)`, `u_box` and `d` the part's
/// enclosures of `u` and of the derivative `(u', v')`. `None` where a point value is not finite.
///
/// The second term is met with its mean value form: `u(t) - u(m)` is `t - m` times the mean of
/// `u'` between them, so the integrand is `(t - m) W(t)` with `W` in `u'(I) v'(I)`, and `t - m` keeps one sign on each side of `m`: the term is in
/// `W (b - m)^2 / 2 - W (a - m)^2 / 2`. Its width is a quarter of the part's length squared
/// times the width of `W` alone, where the box's is the length times the whole rise of `u`: along
/// a slanted side `u'` and `v'` hardly change, so the two halves cancel, and a strip thin
/// against its slant (a coil's narrow wall on its cylinder) shows its sign (PF5100).
fn split_at_middle(
    curve: &Curve2,
    [a, m, b]: [f64; 3],
    c: Ivl,
    w: Ivl,
    u_box: Ivl,
    d: Vec2<Ivl>,
) -> Option<Ivl> {
    let (pa, pm, pb) = (at(curve, a)?, at(curve, m)?, at(curve, b)?);
    let whole = (pm.x - c) * (pb.y - pa.y);
    let boxed = w * (u_box - pm.x) * d.y;
    let (ra, rb) = (Ivl::from(a) - Ivl::from(m), Ivl::from(b) - Ivl::from(m));
    let slopes = d.x * d.y * Ivl::from(0.5);
    let paired = slopes * (rb * rb) - slopes * (ra * ra);
    Some(whole + meet(boxed, Some(paired)))
}

/// `known` narrowed by `other`, both enclosures of one value: `known` alone where `other` is
/// missing or not finite, or where rounding has put them apart.
fn meet(known: Ivl, other: Option<Ivl>) -> Ivl {
    let Some(o) = other.filter(|o| o.is_finite()) else {
        return known;
    };
    let (lo, hi) = (known.lo.max(o.lo), known.hi.min(o.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { known }
}

/// What a piece adds to the signed area: its enclosure, or the curved part `[lo, hi]` of
/// a pcurve (run backwards where the flag is set) to cut.
enum Contrib<'r> {
    Fixed(Ivl),
    Curved(&'r Curve2, f64, f64, bool),
}

/// What a piece or subtree adds to a winding number.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Step {
    Count(i32),
    /// It meets the point at the finest halving.
    Near,
    /// An endpoint is level with the point, or the budget ran out: try another ray.
    Undecided,
    /// A step was not paid for: nothing more is read.
    Unpaid,
}

impl Step {
    /// The sum with `next`, which is not evaluated once this one cannot be summed.
    fn then(self, next: impl FnOnce() -> Self) -> Self {
        match self {
            Self::Count(a) => match next() {
                Self::Count(b) => Self::Count(a + b),
                other => other,
            },
            other => other,
        }
    }
}

enum Class {
    /// Wholly above, below or behind the ray's start: no crossing.
    Zero,
    /// Wholly ahead: the change in "at or above" between its ends.
    Ahead,
    /// Its box meets the point.
    Meets,
}

/// Where box `b` lies against the ray along `+x` from `q`.
fn classify(b: (Ivl, Ivl), q: (Ivl, Ivl)) -> Class {
    if b.1.lo > q.1.hi || b.1.hi < q.1.lo || b.0.hi < q.0.lo {
        Class::Zero
    } else if b.0.lo > q.0.hi {
        Class::Ahead
    } else {
        Class::Meets
    }
}

/// The signed crossings of the ray from `q` by a path wholly ahead of it from `s` to `e`.
fn crossing(s: P, e: P, q: (Ivl, Ivl)) -> Step {
    let above = |p: P| {
        if p.y.lo >= q.1.hi {
            Some(1)
        } else if p.y.hi < q.1.lo {
            Some(0)
        } else {
            None
        }
    };
    match (above(s), above(e)) {
        (Some(s), Some(e)) => Step::Count(e - s),
        _ => Step::Undecided,
    }
}

/// `∫ (u - c) dv` along the arc of `circle` from `t = a` to `b`, closed-form: about the
/// centre `o`, with `u - o.x = R cos φ` and `φ = φ0 ± t`,
/// `(o.x - c) (v_b - v_a) ± R² (b - a) / 2 + [(u - o.x)(v - o.y)]_a^b / 2`. Only the ends
/// are evaluated, so a thin face's arcs (radius 1e4, loops 1e-3 apart) keep their
/// cancelling areas to rounding, where the mean value form's overestimate grows as
/// `R² (b - a)` over a part and no refinement here could show the sign. The sign `±` is
/// that of `(p - o) × p'`, which is `±R²`; `None` when it does not show.
fn arc_area(circle: &Circle2, curve: &Curve2, a: f64, b: f64, c: Ivl) -> Option<Ivl> {
    let o = circle.frame().origin();
    let (ox, oy) = (Ivl::from(o.x), Ivl::from(o.y));
    let r = Ivl::from(circle.radius().mm());
    let at = |t: f64| curve.jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
    let (ja, jb) = (at(a), at(b));
    let [d] = ja.d;
    let turn = (ja.point.x - ox) * d.y - (ja.point.y - oy) * d.x;
    let half = Ivl::from(0.5);
    let sweep = r * r * (Ivl::from(b) - Ivl::from(a)) * half;
    let sweep = if turn.lo > 0.0 {
        sweep
    } else if turn.hi < 0.0 {
        neg(sweep)
    } else {
        return None;
    };
    let corner = |p: P| (p.x - ox) * (p.y - oy);
    let total =
        (ox - c) * (jb.point.y - ja.point.y) + sweep + (corner(jb.point) - corner(ja.point)) * half;
    total.is_finite().then_some(total)
}

const fn neg(x: Ivl) -> Ivl {
    Ivl::new(-x.hi, -x.lo)
}

/// Turn `r` of [`RAYS`]: the ray along `+x` in the turned plane is, in the face's, `+u`,
/// `-u`, `+v`, `-v` for the first four (exact quarter turns), and for the next four the same
/// turned further by the oblique map `(x, y) -> (x + k y, y - k x)`, `k` = [`OBLIQUE`]. Each
/// map is linear with a positive determinant (1, or `1 + k²`), so it keeps winding numbers,
/// and the oblique one is taken in interval arithmetic, so the turned boxes and points
/// enclose the true ones. An oblique ray is tried only where all four axis rays met an
/// endpoint level with the point: a vertex or piece end on the same `u` or `v` line (a sphere's
/// equator holding a cut circle's vertex, with the cut's centre on it). The oblique slope
/// puts such a point level with the ray only by coincidence.
fn rot(r: u8, (x, y): (Ivl, Ivl)) -> (Ivl, Ivl) {
    let (x, y) = match r % 4 {
        0 => (x, y),
        1 => (neg(x), neg(y)),
        2 => (y, neg(x)),
        _ => (neg(y), x),
    };
    if r < 4 {
        (x, y)
    } else {
        let k = Ivl::from(OBLIQUE);
        (x + k * y, y - k * x)
    }
}

fn rot_p(r: u8, p: P) -> P {
    let (x, y) = rot(r, (p.x, p.y));
    Point2::new(x, y)
}

const fn box_ivl(b: Extent2d) -> (Ivl, Ivl) {
    let (lo, hi) = (b.min(), b.max());
    (Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y))
}

/// The tree over pieces `first..end`; `None` past `u32` nodes.
fn node(pieces: &[Piece], first: u32, end: u32, nodes: &mut Vec<Node>) -> Option<u32> {
    let idx = u32::try_from(nodes.len()).ok()?;
    let bx = pieces
        .get(first as usize..end as usize)?
        .iter()
        .map(|p| p.bx)
        .reduce(Extent2d::union)?;
    nodes.push(Node {
        bx,
        first,
        end,
        right: 0,
    });
    if (end - first) as usize > LEAF {
        let mid = first + (end - first) / 2;
        node(pieces, first, mid, nodes)?;
        let right = node(pieces, mid, end, nodes)?;
        nodes.get_mut(idx as usize)?.right = right;
    }
    Some(idx)
}

/// The pcurve of use `us` of loop `lp`.
fn pcurve(rec: &FaceRecord, lp: u32, us: u32) -> Option<&Curve2> {
    match &rec.loops.get(lp as usize)?.uses.get(us as usize)?.geom {
        UseGeom::Pcurve { curve, .. } => Some(curve),
        UseGeom::Point(_) => None,
    }
}

/// Where a use starts and ends, in its sense, enclosed, and the box of its control points
/// ([`control_box`]).
struct Ended {
    ends: (P, P),
    hold: Option<Extent2d>,
}

/// The ends of a use; `None` where one has no finite enclosure, or `pay` ends it.
fn use_ends(u: &EdgeUse, pay: &mut impl Payer) -> Option<Ended> {
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            // the ends are the curve's, so in its control points' box, which has none of the
            // rounding of an evaluation in intervals: a rail that ends on its surface's side
            // ends there and not a rounding past it (PF5098)
            let hold = control_box(curve, interval, pay);
            let (a, b) = (interval.min(), interval.max());
            if pay.ended() || !pay.stores(|| 1 + point_work(curve, a) + point_work(curve, b)) {
                return None;
            }
            let end = |t: f64| at(curve, t).map(|p| hold.map_or(p, |h| met(p, h)));
            let (lo, hi) = (end(a)?, end(b)?);
            let ends = if u.sense == Sense::Reversed {
                (hi, lo)
            } else {
                (lo, hi)
            };
            Some(Ended { ends, hold })
        }
        UseGeom::Point(p) => {
            let p = Point2::new(Ivl::from(p.x), Ivl::from(p.y));
            Some(Ended {
                ends: (p, p),
                hold: None,
            })
        }
    }
}

/// What the passes over a use's own stored points take at most: its two ends and its control box
/// ([`use_ends`]), a chart curve's points too. No enclosure of its parts is in it.
pub(crate) fn outline_work(geom: &UseGeom) -> usize {
    match geom {
        UseGeom::Pcurve { curve, .. } => 3 + 2 * poles(curve) / READ_PER_UNIT,
        UseGeom::Point(_) => 1,
    }
}

/// What finding the uses that undo each other takes at most ([`LoopRecord::undone`]): the uses
/// sorted, and the uses of each edge compared, pole by pole, with each other.
pub(crate) fn undone_work(rec: &FaceRecord) -> usize {
    let mut of: HashMap<u32, (usize, usize), FixedState> = HashMap::default();
    for u in rec.loops.iter().flat_map(|l| &l.uses) {
        let poles = match &u.geom {
            UseGeom::Pcurve { curve, .. } => poles(curve),
            UseGeom::Point(_) => 0,
        };
        let e = of.entry(u.edge.raw()).or_default();
        *e = (e.0 + 1, e.1.max(poles));
    }
    of.values()
        .map(|&(n, poles)| {
            let pairs = n.saturating_mul(n - 1) / 2;
            1 + pairs.saturating_mul(1 + poles / READ_PER_UNIT)
        })
        .fold(1, usize::saturating_add)
}

/// The poles and knots `curve` stores.
pub(crate) fn poles(curve: &Curve2) -> usize {
    match curve {
        Curve2::Nurbs(n) => n.points().len() + n.knots().len(),
        Curve2::OnChart(on) => match on.curve() {
            Curve::Nurbs(n) => n.points().len() + n.knots().len(),
            _ => 0,
        },
        _ => 0,
    }
}

/// The enclosure of `curve` at `t`, `None` unless finite.
/// `[a, b]` of `curve` as parts with finite boxes, in order, into `out`: a part whose
/// enclosure is not finite is halved, at most `depth` more times and `left` halvings in all;
/// `None` past that. An
/// enclosure through a chart's inverse is infinite over a part whose 3-D box meets the
/// surface's axis (a quarter of a curve round a cone or cylinder can), and a half of it
/// seldom does.
fn enclosed(
    curve: &Curve2,
    a: f64,
    b: f64,
    depth: u32,
    left: &mut u32,
    out: &mut Vec<(f64, f64, Extent2d)>,
    pay: &mut impl Payer,
) -> Option<()> {
    if !matches!(curve, Curve2::Line(_)) && !pay.takes(|| part_work(curve, a, b)) {
        return None;
    }
    // A NURBS curve's chart-frame hull (`enclose_over`) is not taken here yet: the face's uv box is
    // the union of these boxes, and two readers of it fail where it is tight (the boolean's
    // face pair windows, PF6692; the offset's net extents, PF6693). The box of the 3-D curve
    // holds the pcurve as the hull does, so every answer the tree proves from it is proved: a
    // looser box only leaves more to halve, or a query undecided, as it did before.
    // perf: queries near such an edge halve further than the hull would need (PF6692, PF6693).
    if let Some(bx) = uv_box(curve.enclose_boxed_over(a, b)) {
        out.push((a, b, bx));
        return Some(());
    }
    let m = 0.5 * (a + b);
    if depth == 0 || *left == 0 || !(a < m && m < b) {
        return None;
    }
    *left -= 1;
    enclosed(curve, a, m, depth - 1, left, out, pay)?;
    enclosed(curve, m, b, depth - 1, left, out, pay)
}

/// The box of a NURBS pcurve's control points, exact: with every weight 1 the whole curve is
/// in it over its domain. `None` for any other curve; for one with another weight, whose
/// stored points are its numerators over its weights only to rounding, so that their box can
/// miss a point of the curve (1/3 rounds down); and where `over`, the use's parameters, runs
/// past the domain: there the end piece is continued, out of the box.
/// `None` too where `pay` ends it, asked before each [`BLOCK`] of them.
// perf: one pass over the control points per NURBS use of a face's boundary.
fn control_box(curve: &Curve2, over: &Extent1d, pay: &mut impl Payer) -> Option<Extent2d> {
    let Curve2::Nurbs(n) = curve else {
        return None;
    };
    let on = n.domain();
    if !(on.min() <= over.min() && over.max() <= on.max()) {
        return None;
    }
    for some in n.weights().unwrap_or_default().chunks(BLOCK) {
        if !pay.stores(|| 1 + some.len() / READ_PER_UNIT) || some.iter().any(|&w| w != 1.0) {
            return None;
        }
    }
    let mut hull: Option<Extent2d> = None;
    for some in n.points().chunks(BLOCK) {
        if !pay.stores(|| 1 + some.len() / READ_PER_UNIT) {
            return None;
        }
        for &[u, v] in some {
            let p = Extent2d::from_bounds(u, v, u, v)?;
            hull = Some(hull.map_or(p, |h| h.union(p)));
        }
    }
    hull
}

/// `p` met with the box `h`, both holding one exact point.
fn met(p: P, h: Extent2d) -> P {
    let meet = |p: Ivl, lo: f64, hi: f64| {
        let (a, b) = (p.lo.max(lo), p.hi.min(hi));
        if a <= b { Ivl::new(a, b) } else { p }
    };
    Point2::new(
        meet(p.x, h.min().x, h.max().x),
        meet(p.y, h.min().y, h.max().y),
    )
}

fn at(curve: &Curve2, t: f64) -> Option<P> {
    if let Curve2::Nurbs(n) = curve
        && let Some([x, y]) = crate::cells::knot_point(n, t)
    {
        return Some(Point2::new(x, y));
    }
    let p = curve.point_over(Ivl::from(t));
    (p.x.is_finite() && p.y.is_finite()).then_some(p)
}

/// Two enclosures of one exact point.
fn same_point(a: P, b: P) -> bool {
    a.x.lo == a.x.hi && a.y.lo == a.y.hi && a == b
}

fn hull(a: P, b: P) -> P {
    Point2::new(a.x.hull(b.x), a.y.hull(b.y))
}

/// The box of an enclosure, `None` unless finite.
fn uv_box(p: P) -> Option<Extent2d> {
    if !(p.x.is_finite() && p.y.is_finite()) {
        return None;
    }
    Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
}

/// One period of each closed direction, the range of each bounded one; `None` when a
/// direction is open.
fn window(s: &scx_surface::Surface) -> Option<Extent2d> {
    let d = s.domain();
    let w = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => Some((base, base + period)),
        ParamDomain::Bounded(e) => Some((e.min(), e.max())),
        _ => None,
    };
    let (u, v) = (w(d.u)?, w(d.v)?);
    Extent2d::from_bounds(u.0, v.0, u.1, v.1)
}

/// A box holding the region the loops of `tree` bound: their hull where they are proved to
/// bound it from outside, the domain's `window` where they are proved not to, both where
/// neither is `decided`.
fn uncut(tree: &Tree, decided: bool, window: Option<Extent2d>) -> Option<Extent2d> {
    match (decided, tree.w_in) {
        (true, 1) => tree.hull,
        (true, _) => window,
        (false, _) => tree.hull.zip(window).map(|(h, w)| h.union(w)),
    }
}

/// `bx` cut to the ends of each bounded direction of the surface's domain: a face lies on its
/// surface's domain, so the loops' enclosures, rounded outward past an end the loops run
/// along (a blend's net ends at exactly `0` and `1`), keep only the part the face can
/// reach. The same rounding past the cut of a closed net is taken off; a face that runs on
/// past it keeps its box, unless it runs less past it than that rounding's bar, which grows
/// with the parameters ([`crate::Face::uv_cover`] keeps that too). A box that does not meet the domain, and an open direction or an
/// analytic kind's turn, are left as they are.
fn within_domain(s: &scx_surface::Surface, bx: Extent2d) -> Extent2d {
    let d = s.domain();
    let net = matches!(s, scx_surface::Surface::Nurbs(_));
    let cut = |d: ParamDomain, lo: f64, hi: f64| match d {
        ParamDomain::Bounded(e) if e.min() <= hi && lo <= e.max() => {
            (lo.max(e.min()), hi.min(e.max()))
        }
        ParamDomain::Periodic { .. } if net => d.up_to_cut(lo, hi),
        _ => (lo, hi),
    };
    let (u0, u1) = cut(d.u, bx.min().x, bx.max().x);
    let (v0, v1) = cut(d.v, bx.min().y, bx.max().y);
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(bx)
}

/// Whether `x` is within a direction's ends: outside one, on one, or within.
fn axis_side(d: ParamDomain, x: f64) -> UvSide {
    let (lo, hi) = match d {
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY),
        ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to),
        _ => return UvSide::Inside,
    };
    if x < lo || x > hi {
        UvSide::Outside
    } else if x == lo || x == hi {
        UvSide::Near
    } else {
        UvSide::Inside
    }
}

/// The whole numbers from the last not past `lo` to the first not before `hi`, both rounded numbers
/// of turns: that near nought ([`FAR_TURNS`]) the rounding is less than the turn each end goes on by.
/// `None` farther out, and for more than [`MOST_LIFTS`].
fn turns_between(lo: f64, hi: f64) -> Option<core::ops::RangeInclusive<i64>> {
    let (lo, hi) = (lo.floor(), hi.ceil());
    if !(lo.abs() < FAR_TURNS && hi.abs() < FAR_TURNS) {
        return None;
    }
    let (lo, hi) = (lo as i64, hi as i64);
    (hi - lo < MOST_LIFTS).then_some(lo..=hi)
}

/// The lifts of a range by whole periods that may meet another, told before they are listed: their
/// number follows the widths of both.
///
/// Every lift the face's hull reaches is tried, however many turns the hull spans: a thread's
/// face on a cylinder winds 7.7 turns (row `PF970`), and the point may lie on any of them.
/// The count is the hull's own width in periods, so the work follows the face's loops, which
/// are at least that long.
struct Lifts {
    of: Ivl,
    /// The period and the whole turns; `None` on an open direction, where the range is its only lift.
    turned: Option<(f64, core::ops::RangeInclusive<i64>)>,
}

impl Lifts {
    /// Those of `a..=b` that may meet `lo..=hi`; `None` where that is not finite or too far out
    /// ([`turns_between`]).
    fn over(d: ParamDomain, [a, b]: [f64; 2], [lo, hi]: [f64; 2]) -> Option<Self> {
        let turned = match d {
            ParamDomain::Periodic { period, .. } => {
                let turns = turns_between((lo - b) / period, (hi - a) / period)?;
                Some((period, turns))
            }
            _ => None,
        };
        let of = Ivl::new(a, b);
        Some(Self { of, turned })
    }

    /// How many there are.
    fn len(&self) -> usize {
        self.turned.as_ref().map_or(1, |(_, turns)| {
            usize::try_from(turns.end() - turns.start() + 1).unwrap_or(0)
        })
    }

    /// Each of them, enclosed.
    fn list(self) -> Vec<Ivl> {
        let Some((period, turns)) = self.turned else {
            return vec![self.of];
        };
        turns
            .map(|k| self.of + Ivl::from(k as f64) * Ivl::from(period))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::TAU;

    use scx_curve::{Circle2, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Frame2};
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Plane, Surface};

    use super::*;
    use crate::cells::FaceCell;
    use crate::id::{EdgeId, ShellId};
    use crate::record::{EdgeUse, LoopRecord};

    fn plane() -> Surface {
        Surface::Plane(Plane::new(Frame::WORLD))
    }

    /// A use of the segment from `a` to `b`, forward.
    fn seg(a: (f64, f64), b: (f64, f64)) -> EdgeUse {
        let line = Line2::new(Point2::new(a.0, a.1), Vec2::new(b.0 - a.0, b.1 - a.1)).unwrap();
        EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
        )
    }

    /// The polygon through `pts`, in order.
    fn polygon(pts: &[(f64, f64)]) -> LoopRecord {
        let next = pts.iter().cycle().skip(1);
        LoopRecord::new(pts.iter().zip(next).map(|(&a, &b)| seg(a, b)).collect())
    }

    /// The circle of radius `r` about the origin, run in `sense`.
    fn circle(r: f64, sense: Sense) -> LoopRecord {
        let c = Circle2::new(Frame2::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
        LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Circle(c),
                interval: Extent1d::new(0.0, TAU).unwrap(),
            },
        )])
    }

    fn face(surface: Surface, loops: Vec<LoopRecord>) -> FaceRecord {
        let s = ShellId::from_raw(0);
        FaceRecord::new(surface, [s, s], loops)
    }

    fn side(f: &FaceRecord, u: f64, v: f64) -> Option<UvSide> {
        Boundary::build(f).side(f, Point2::new(u, v))
    }

    const SQUARE: [(f64, f64); 4] = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];

    /// A closed degree-1 NURBS loop of `n` points about the origin, at radius 1 and 0.9 in
    /// turn: a pcurve of many short spans that turns all the way round.
    fn zigzag(n: usize) -> LoopRecord {
        let pts: Vec<[f64; 2]> = (0..=n)
            .map(|i| {
                let a = TAU * (i % n) as f64 / n as f64;
                let r = if i % 2 == 0 { 1.0 } else { 0.9 };
                [r * fmath::cos(a), r * fmath::sin(a)]
            })
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(|i| i as f64));
        knots.push(n as f64);
        let curve = scx_nurbs::NurbsCurve::<2>::new(
            scx_nurbs::KnotVector::new(1, knots).unwrap(),
            pts,
            None,
        )
        .unwrap();
        LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(std::sync::Arc::new(curve)),
                interval: Extent1d::new(0.0, n as f64).unwrap(),
            },
        )])
    }

    /// Row PF11295: a dense region is paid for before it is read, its stored outline and then each
    /// enclosure, the same sum whether it was read before or not. A grant or a stop that ends it at any
    /// step keeps nothing, and the next read is whole.
    #[test]
    fn a_dense_region_is_paid_and_a_late_stop_keeps_nothing() {
        let dense = || face(plane(), vec![zigzag(400)]);
        // level with none of the loop's points
        let within = Point2::new(0.0123, 0.0171);
        let kept = |f: &FaceRecord| Boundary::slot(&f.cells).get().is_some();
        let whole = |f: &FaceRecord| {
            let (mut asked, mut sum) = (0_u64, 0_u64);
            let Ok(()) = f.region_by(|w| {
                (asked, sum) = (asked + 1, sum + w);
                Ok::<_, core::convert::Infallible>(())
            });
            (asked, sum)
        };
        let f = dense();
        let (asked, cold) = whole(&f);
        assert!(asked > 50 && kept(&f), "{asked}");
        assert_eq!(f.contains_uv(within), Some(UvSide::Inside));
        let (again, warm) = whole(&f);
        assert!(again < asked, "{again}");
        assert_eq!(warm, cold);
        let outline = outline_work(&f.loops[0].uses[0].geom) + undone_work(&f);
        assert!(outline > 400 / READ_PER_UNIT, "{outline}");
        assert_eq!(cold, (outline + Boundary::of(&f).work()) as u64);
        for k in [0, 1, asked / 2, asked - 1] {
            let (f, stop, mut seen) = (dense(), Stop::new(), 0);
            let got = f.region_by(|_| {
                if seen == k {
                    stop.set();
                }
                seen += 1;
                stop.check()
            });
            assert!(got.is_err() && !kept(&f), "{k}");
            assert_eq!(seen, k + 1, "asked again after its stop");
            assert_eq!(f.contains_uv(within), Some(UvSide::Inside));
        }
        for grant in [0, 1, cold / 2, cold - 1, cold] {
            let new = dense();
            for f in [&new, &f] {
                let mut budget = Budget::new(grant);
                let got = f.region_within(&mut budget, &Stop::new());
                assert_eq!(got.is_ok(), grant == cold, "{grant}");
            }
            assert_eq!(kept(&new), grant == cold, "{grant}");
        }
    }

    /// The circle of radius 3 about (1000, 1000) as one rational quadratic NURBS of four
    /// quarter arcs (double interior knots), run in `sense`.
    fn conic_circle(sense: Sense) -> LoopRecord {
        let (cx, cy, r) = (1000.0, 1000.0, 3.0);
        let unit = [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [-1.0, -1.0],
            [0.0, -1.0],
            [1.0, -1.0],
            [1.0, 0.0],
        ];
        let pts: Vec<[f64; 2]> = unit
            .iter()
            .map(|p| [cx + r * p[0], cy + r * p[1]])
            .collect();
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let weights = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let curve = scx_nurbs::NurbsCurve::<2>::new(
            scx_nurbs::KnotVector::new(2, knots).unwrap(),
            pts,
            Some(weights),
        )
        .unwrap();
        LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(std::sync::Arc::new(curve)),
                interval: Extent1d::new(0.0, 4.0).unwrap(),
            },
        )])
    }

    /// PF5098: a loop of cubics whose control points end on `u = 0` and `v = 0.2`: the curves
    /// end there, so the face's box does, and not a rounding past it as an evaluation of the
    /// ends in intervals gives.
    #[test]
    fn a_box_of_nurbs_uses_ends_where_their_control_points_do() {
        let cubic = |a: [f64; 2], b: [f64; 2]| {
            let at = |k: f64| [a[0] + k * (b[0] - a[0]), a[1] + k * (b[1] - a[1])];
            let points = vec![a, at(1.0 / 3.0), at(2.0 / 3.0), b];
            let over = [0.3, 1.7];
            let [lo, hi] = over;
            let knots = vec![lo, lo, lo, lo, hi, hi, hi, hi];
            let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
            let curve = scx_nurbs::NurbsCurve::<2>::new(knots, points, None).unwrap();
            EdgeUse::new(
                EdgeId::from_raw(0),
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(std::sync::Arc::new(curve)),
                    interval: Extent1d::new(lo, hi).unwrap(),
                },
            )
        };
        let corners = [[0.0, 0.199], [1.13, 0.17], [1.13, 0.2], [0.0, 0.2]];
        let uses = (0..4)
            .map(|i| cubic(corners[i], corners[(i + 1) % 4]))
            .collect();
        let b = Boundary::build(&face(plane(), vec![LoopRecord::new(uses)]))
            .uv_box()
            .unwrap();
        assert_eq!(b, Extent2d::from_bounds(0.0, 0.17, 1.13, 0.2).unwrap());
    }

    /// PF5098: a degree one pcurve from 0 to 1 used up to 1.25 goes on past its last control
    /// point, and so does the face's box: the control points' box holds the curve over its own
    /// domain alone.
    #[test]
    fn a_use_past_its_curves_domain_is_not_held_to_the_control_points() {
        let straight = |a: [f64; 2], b: [f64; 2], to: f64| {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let curve = scx_nurbs::NurbsCurve::<2>::new(knots, vec![a, b], None).unwrap();
            EdgeUse::new(
                EdgeId::from_raw(0),
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(std::sync::Arc::new(curve)),
                    interval: Extent1d::new(0.0, to).unwrap(),
                },
            )
        };
        let uses = vec![
            straight([0.0, 0.0], [1.0, 0.0], 1.25),
            straight([1.25, 0.0], [1.25, 1.0], 1.0),
            straight([1.25, 1.0], [0.0, 1.0], 1.0),
            straight([0.0, 1.0], [0.0, 0.0], 1.0),
        ];
        let rec = face(plane(), vec![LoopRecord::new(uses)]);
        let b = Boundary::build(&rec).uv_box().unwrap();
        assert!(b.max().x >= 1.25, "{b:?}");
        assert_eq!(side(&rec, 1.1, 0.5), Some(UvSide::Inside));
        assert_eq!(side(&rec, 1.3, 0.5), Some(UvSide::Outside));
    }

    /// PF5098: a rational pcurve that ends at numerator 1 over weight 3, or 1 over 49 as
    /// [`scx_nurbs::NurbsCurve::new`] stores it (its numerator then 1 less a rounding), is not
    /// held to its stored points: a third is above the stored one. With every weight 1 it is.
    #[test]
    fn a_rational_pcurve_is_not_held_to_its_rounded_control_points() {
        let knots = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let of = |c| Curve2::Nurbs(std::sync::Arc::new(c));
        let homogeneous = |w: f64| {
            let ends = vec![[0.0, 0.0], [1.0, 1.0]];
            scx_nurbs::NurbsCurve::<2>::from_homogeneous(knots(), ends, vec![w, w]).unwrap()
        };
        let third = homogeneous(3.0);
        // the stored point is short of a third
        let stored = third.points()[1][0];
        let mantissa = (stored.to_bits() & ((1 << 52) - 1)) | (1 << 52);
        // `mantissa / 2^54`, in [1/4, 1/2)
        assert!((0.25..0.5).contains(&stored) && 3 * mantissa < 1 << 54);
        let third = of(third);
        assert_eq!(control_box(&third, &over, &mut Free), None);
        let third = EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: third,
                interval: over,
            },
        );
        let end = use_ends(&third, &mut Free).unwrap().ends.1;
        assert!(end.x.lo <= stored && stored < end.x.hi, "{end:?}");

        let points = vec![[0.0, 0.0], [1.0 / 49.0, 1.0 / 49.0]];
        let new = scx_nurbs::NurbsCurve::<2>::new(knots(), points, Some(vec![49.0, 49.0]));
        assert_eq!(control_box(&of(new.unwrap()), &over, &mut Free), None);
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0);
        assert_eq!(control_box(&of(homogeneous(1.0)), &over, &mut Free), whole);
    }

    /// The pin's `a_circle_of_conic_arcs_decides_with_no_cell` (#34993, repin-c22), as a
    /// geometry check: a circle of radius 3 far from the origin written as conic arcs (the
    /// pin decides its area, 9 pi, from its chords and the arcs' control triangles) bounds
    /// its disc, either way round; a square far from the origin as lines too.
    #[test]
    fn a_circle_of_conic_arcs_far_off_bounds_its_disc() {
        let inside = |f: &FaceRecord, u: f64, v: f64| side(f, u, v);
        let fwd = face(plane(), vec![conic_circle(Sense::Forward)]);
        assert_eq!(inside(&fwd, 1000.0, 1000.0), Some(UvSide::Inside));
        assert_eq!(inside(&fwd, 1002.9, 1000.0), Some(UvSide::Inside));
        assert_eq!(inside(&fwd, 1003.1, 1000.0), Some(UvSide::Outside));
        assert_eq!(inside(&fwd, 1002.2, 1002.2), Some(UvSide::Outside));
        let back = face(plane(), vec![conic_circle(Sense::Reversed)]);
        assert_eq!(inside(&back, 1000.0, 1000.0), Some(UvSide::Outside));
        assert_eq!(inside(&back, 1003.1, 1000.0), Some(UvSide::Inside));
        let square = face(
            plane(),
            vec![polygon(&[
                (997.0, 997.0),
                (1003.0, 997.0),
                (1003.0, 1003.0),
                (997.0, 1003.0),
            ])],
        );
        assert_eq!(inside(&square, 1000.0, 1000.0), Some(UvSide::Inside));
        assert_eq!(inside(&square, 1003.1, 1000.0), Some(UvSide::Outside));
    }

    #[test]
    fn a_nurbs_loop_of_many_spans_has_its_area_decided() {
        // Over a run of many spans the mean value form sums their turns and cannot tell
        // the area's sign (sweeps/793's coil cut by a box had no box); span by span it can.
        let f = face(plane(), vec![zigzag(400)]);
        let b = Boundary::build(&f).uv_box().expect("a decided box");
        assert!(b.min().x <= -0.99 && b.max().x >= 0.99, "{b:?}");
        assert!(b.min().y <= -0.99 && b.max().y >= 0.99, "{b:?}");
    }

    #[test]
    fn a_boundary_tree_stays_small() {
        // Research 63 §6.9 measured about 0.6 to 0.9 KB a face; a bound catches a regression
        // in the pieces per use or a capacity left over.
        let square = Boundary::build(&face(plane(), vec![polygon(&SQUARE)]));
        let (pieces, heap) = square.footprint();
        // Each side, and a gap after it: a line's ends are enclosed by intervals, not exact
        // points, so the chain closes through gaps (an open item of 63 §6.9).
        assert_eq!(pieces, 8);
        assert!(heap <= 1024, "{heap} bytes");
        let disc = Boundary::build(&face(plane(), vec![circle(1.0, Sense::Forward)]));
        let (pieces, heap) = disc.footprint();
        assert!(pieces <= 5, "{pieces} pieces");
        assert!(heap <= 1024, "{heap} bytes");
    }

    /// A clockwise square hole of side 0.1 at `(x, y)`.
    fn hole(x: f64, y: f64) -> LoopRecord {
        polygon(&[(x, y), (x, y + 0.1), (x + 0.1, y + 0.1), (x + 0.1, y)])
    }

    #[test]
    fn a_carried_boundary_is_the_one_built() {
        let outer = polygon(&[(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]);
        let disc = circle(0.5, Sense::Reversed);
        let old = face(
            plane(),
            vec![outer.clone(), hole(1.0, 1.0), disc.clone(), hole(-2.0, 1.0)],
        );
        let was = Boundary::build(&old);
        let kept = |s: &Seed| s.loops.iter().map(Option::is_some).collect::<Vec<_>>();
        // Loops kept in another order, one dropped, one new.
        let new = face(
            plane(),
            vec![outer, hole(-2.0, 1.0), hole(2.0, -2.0), disc.clone()],
        );
        let seed = Seed::of_boundary(&old, &was, None, &new).unwrap();
        assert_eq!(kept(&seed), [true, true, false, true]);
        let got = Boundary::made(&new, Some(&seed));
        assert_eq!(format!("{got:?}"), format!("{:?}", Boundary::build(&new)));
        // A new outer loop, its middle elsewhere: the kept hole's pieces and area carry, and
        // the bits are still the built ones; a seed seeds the same.
        let wider = polygon(&[(-3.0, -3.0), (4.0, -3.0), (4.0, 3.0), (-3.0, 3.0)]);
        let moved = face(plane(), vec![wider.clone(), disc]);
        let seed = Seed::of_boundary(&new, &got, None, &moved).unwrap();
        assert_eq!(kept(&seed), [false, true]);
        let again = Seed::of_seed(&moved, &seed, true, &moved).unwrap();
        for s in [&seed, &again] {
            let got = Boundary::made(&moved, Some(s));
            assert_eq!(format!("{got:?}"), format!("{:?}", Boundary::build(&moved)));
        }
        // No loop kept: no seed.
        let other = face(plane(), vec![wider, hole(0.0, 0.0)]);
        assert!(Seed::of_boundary(&new, &got, None, &other).is_none());
    }

    /// A cut through a face's outline moves the outline's middle, and each loop it leaves alone
    /// keeps its part of the area: the parts are read from the seed, told here by a mark in each,
    /// whatever the new outline is (#2478).
    #[test]
    fn a_kept_loops_area_is_not_found_again_under_another_outline() {
        let outer = polygon(&[(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]);
        let holes = [
            hole(1.0, 1.0),
            conic_circle(Sense::Reversed),
            hole(-2.0, 1.0),
        ];
        let with = |outer: LoopRecord| {
            face(
                plane(),
                core::iter::once(outer).chain(holes.clone()).collect(),
            )
        };
        let old = with(outer);
        let was = Boundary::build(&old);
        let shapes: [&[(f64, f64)]; 3] = [
            &[(-3.0, -3.0), (4.0, -3.0), (4.0, 3.0), (-3.0, 3.0)],
            &[(-9.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)],
            &[
                (-3.0, -3.0),
                (3.0, -3.0),
                (3.0, 2.0),
                (2.5, 3.0),
                (-3.0, 3.0),
            ],
        ];
        for shape in shapes {
            let new = with(polygon(shape));
            let mut seed = Seed::of_boundary(&old, &was, None, &new).unwrap();
            let built = Boundary::build(&new);
            assert_eq!(
                format!("{:?}", Boundary::made(&new, Some(&seed))),
                format!("{built:?}")
            );
            let mark = |lp: usize| Ivl::from(-1e-3 * lp as f64);
            for (lp, kept) in seed.loops.iter_mut().enumerate().skip(1) {
                for part in &mut kept.as_mut().unwrap().area {
                    part.0 = mark(lp);
                }
            }
            let got = Boundary::made(&new, Some(&seed)).tree.unwrap();
            let parts: Vec<Ivl> = got.areas.iter().map(|a| a.0).collect();
            assert_eq!(parts.len(), got.runs.len(), "one refinement tells the sign");
            assert_eq!(parts[1..], [1, 2, 3].map(mark), "{shape:?}");
            assert_eq!(parts[0], built.tree.unwrap().areas[0].0, "{shape:?}");
        }
    }

    /// What a boundary comes to is the record's own, whether its loops were enclosed or taken from
    /// what an edit kept: every grant short of it ends the read, from a seed too, and the whole of
    /// it gives the boundary.
    #[test]
    fn a_carried_loop_counts_what_it_took_to_find() {
        let outer = polygon(&[(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]);
        let round = conic_circle(Sense::Reversed);
        let old = face(plane(), vec![outer.clone(), round.clone(), hole(2.0, 2.0)]);
        let new = face(plane(), vec![outer, round, hole(-2.0, 2.0)]);
        let seed = Seed::of_boundary(&old, &Boundary::build(&old), None, &new).unwrap();
        let built = Boundary::build(&new);
        assert!(built.work() > PARTS, "{}", built.work());
        for s in [None, Some(&seed)] {
            for grant in 0..=built.work() {
                let (mut left, mut refused) = (grant, 0);
                let got = Boundary::made_by(&new, s, |w| {
                    left = left.checked_sub(w).ok_or_else(|| refused += 1)?;
                    Ok::<_, ()>(())
                });
                assert!(refused <= 1, "{grant}: asked again after its error");
                assert_eq!(got.is_ok(), grant == built.work(), "{grant}");
                if let Ok(got) = got {
                    assert_eq!(format!("{got:?}"), format!("{built:?}"));
                }
            }
        }
    }

    #[test]
    fn cutting_the_last_kept_loop_drops_the_seed() {
        use crate::cells::FaceCell;
        let outer = polygon(&[(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]);
        let old = face(plane(), vec![outer, hole(1.0, 1.0), hole(-1.0, -1.0)]);
        let _ = Boundary::of(&old);
        for [first, second, last] in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
            let mut cells = old.cells.clone().before_split(&old);
            cells.forget_loop(first);
            cells.forget_loop(first);
            cells.forget_loop(second);
            assert!(cells.can_seed());
            cells.forget_loop(last);
            assert!(!cells.can_seed());
            assert!(cells.is_empty());
        }
    }

    #[test]
    fn many_edited_loops_keep_only_equal_records_in_the_new_order() {
        let outer = polygon(&[(-2., -2.), (104., -2.), (104., 2.), (-2., 2.)]);
        let mut loops = vec![outer];
        for i in 1u32..=100 {
            let mut lp = hole(f64::from(i), 0.);
            for u in &mut lp.uses {
                u.edge = EdgeId::from_raw(i);
            }
            loops.push(lp);
        }
        let old = face(plane(), loops);
        let boundary = Boundary::build(&old);
        let mut edited = old.loops.clone();
        edited.remove(1);
        edited.get_mut(1..).unwrap().reverse();
        let mut shifted = hole(101., 0.);
        // The new loop and an unchanged loop have the same key.
        shifted.uses.first_mut().unwrap().edge = EdgeId::from_raw(100);
        edited.insert(4, shifted);
        let new = face(plane(), edited);
        let seed = Seed::of_boundary(&old, &boundary, None, &new).unwrap();
        assert_eq!(seed.loops.len(), new.loops.len());
        for (i, k) in seed.loops.iter().enumerate() {
            assert_eq!(k.is_some(), i != 4);
        }
        let check = |r: &FaceRecord, s: &Seed| {
            assert_eq!(
                format!("{:?}", Boundary::made(r, Some(s))),
                format!("{:?}", Boundary::build(r))
            );
        };
        check(&new, &seed);
        let back = Seed::of_seed(&new, &seed, true, &old).unwrap();
        check(&old, &back);
        for (i, k) in back.loops.iter().enumerate() {
            assert_eq!(k.is_some(), i != 1);
        }
    }

    #[test]
    fn curved_boxes_follow_both_the_domain_and_the_surface_across_edits() {
        use crate::cells::{FaceCell, FaceCells, SurfaceBox};
        use scx_surface::{Sphere, Torus};
        let sphere = |r| {
            Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let torus = Surface::Torus(
            Torus::new(
                Frame::WORLD,
                Length::from_mm(6.),
                Length::from_mm(2.),
                Sense::Forward,
            )
            .unwrap(),
        );
        let border = |u| polygon(&[(0.1, 0.1), (u, 0.1), (u, 0.8), (0.1, 0.8)]);
        let mapped = |f: &FaceRecord| SurfaceBox::of(f).get().unwrap();
        let check = |f: &FaceRecord| {
            let cold = face(f.surface.clone(), f.loops.clone());
            assert_eq!(format!("{:?}", mapped(f)), format!("{:?}", mapped(&cold)));
        };
        for s in [sphere(4.), torus] {
            let old = face(s.clone(), vec![border(0.45), hole(0.2, 0.2)]);
            let before = mapped(&old);
            let mut first = face(s.clone(), vec![border(0.45), hole(0.25, 0.3)]);
            first.cells = FaceCells::seeded(&old, &first);
            assert!(first.cells.is_seeded());
            // A second edit before the first box is read.
            let mut back = face(s.clone(), vec![border(0.45)]);
            back.cells = FaceCells::seeded(&first, &back);
            check(&back);
            check(&first);
            assert_eq!(mapped(&back), before);
            // Same hole, larger trim. The old domain cannot bound it.
            let mut wider = face(s, vec![border(0.85), hole(0.2, 0.2)]);
            wider.cells = FaceCells::seeded(&old, &wider);
            check(&wider);
            assert_ne!(mapped(&wider), before);
            let mut other = face(sphere(13.), old.loops.clone());
            other.cells = FaceCells::seeded(&old, &other);
            check(&other);
            assert_ne!(mapped(&other), before);
        }
    }

    #[test]
    fn seeded_cells_fill_as_from_nothing() {
        use crate::cells::{FaceCell, FaceCells, SurfaceBox};
        let outer = polygon(&[(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]);
        let tilted = Surface::Plane(Plane::new(
            Frame::new(
                scx_num::vector3d::Point3::new(1.0, 2.0, 3.0),
                scx_num::vector3d::Vec3::new(0.3, 0.4, 1.0),
                scx_num::vector3d::Vec3::new(1.0, 0.0, -0.3),
            )
            .unwrap(),
        ));
        let read = |f: &FaceRecord| format!("{:?} {:?}", SurfaceBox::of(f), Boundary::of(f));
        let cold = |f: &FaceRecord| {
            let mut f = f.clone();
            f.cells.reset();
            read(&f)
        };
        let old = face(tilted.clone(), vec![outer.clone(), hole(1.0, 1.0)]);
        let _ = SurfaceBox::of(&old);
        let mut new = face(tilted, vec![outer, hole(1.0, 1.0), hole(-2.0, -2.0)]);
        new.cells = FaceCells::seeded(&old, &new);
        assert!(new.cells.is_seeded());
        assert_eq!(read(&new), cold(&new));
        // Another surface: the boundary's parts carry, the surface box's do not.
        let mut flat = face(plane(), new.loops.clone());
        flat.cells = FaceCells::seeded(&old, &flat);
        assert_eq!(read(&flat), cold(&flat));
        // Nothing filled, nothing seeded.
        let unread = face(plane(), flat.loops.clone());
        assert!(FaceCells::seeded(&unread, &new).is_empty());
    }

    /// A tilted ellipse's loop on a plane: the extent is the closed-form span, the
    /// enclosure larger (research 81 §45).
    #[test]
    fn an_ellipse_loop_extends_to_its_closed_form_span() {
        let (s, c) = (0.5, 0.75_f64.sqrt());
        let frame = Frame2::new(Point2::new(2.0, -1.0), Vec2::new(c, s)).unwrap();
        let el = scx_curve::Ellipse2::new(
            frame,
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let lp = LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Ellipse(el),
                interval: Extent1d::new(0.0, TAU).unwrap(),
            },
        )]);
        let f = face(plane(), vec![lp]);
        let (hx, hy) = ((9.0 * c * c + s * s).sqrt(), (9.0 * s * s + c * c).sqrt());
        let e = f.uv_extent().unwrap();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-12;
        assert!(
            near(e.min().x, 2.0 - hx) && near(e.max().x, 2.0 + hx),
            "{e:?}"
        );
        assert!(
            near(e.min().y, -1.0 - hy) && near(e.max().y, -1.0 + hy),
            "{e:?}"
        );
        let loose = Boundary::build(&f).uv_box().unwrap();
        assert!(loose.max().x > e.max().x + 1e-3 && loose.min().y < e.min().y - 1e-3);
    }

    /// A quadratic NURBS arch over two segments: through (0,0), (1,2), (2,1) it is
    /// `(2 t, 4 t - 3 t^2)`, peaking at `y = 4/3` at `t = 2/3`, inside a part of the pcurve
    /// the enclosure cuts it into, so the extent reaches the apex and the enclosure passes it.
    #[test]
    fn a_nurbs_arch_extends_to_its_apex() {
        let kv = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let arch =
            scx_nurbs::NurbsCurve::<2>::new(kv, vec![[0.0, 0.0], [1.0, 2.0], [2.0, 1.0]], None)
                .unwrap();
        let lp = LoopRecord::new(vec![
            seg((0.0, 0.0), (2.0, 0.0)),
            seg((2.0, 0.0), (2.0, 1.0)),
            EdgeUse::new(
                EdgeId::from_raw(1),
                Sense::Reversed,
                UseGeom::Pcurve {
                    curve: Curve2::from(arch),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                },
            ),
        ]);
        let f = face(plane(), vec![lp]);
        assert_eq!(f.is_bounded_region(), Some(true));
        let e = f.uv_extent().unwrap();
        assert_eq!((e.min().x, e.max().x, e.min().y), (0.0, 2.0, 0.0));
        assert!((e.max().y - 4.0 / 3.0).abs() < 1e-12, "{e:?}");
        let loose = Boundary::build(&f).uv_box().unwrap();
        assert!(loose.max().y > 4.0 / 3.0 + 1e-3, "{loose:?}");
    }

    #[test]
    fn a_square_holds_its_inside() {
        let f = face(plane(), vec![polygon(&SQUARE)]);
        let b = Boundary::build(&f);
        assert!(b.is_bounded_region());
        let uv = b.uv_box().unwrap();
        assert!(uv.min().x <= 0.0 && uv.max().y >= 1.0 && uv.max().x < 1.0 + 1e-12);
        assert_eq!(side(&f, 0.5, 0.5), Some(UvSide::Inside));
        assert_eq!(side(&f, 0.999, 0.001), Some(UvSide::Inside));
        assert_eq!(side(&f, 2.0, 0.5), Some(UvSide::Outside));
        assert_eq!(side(&f, 0.5, -1e-9), Some(UvSide::Outside));
        // On an edge or a corner.
        assert_eq!(side(&f, 1.0, 0.5), Some(UvSide::Near));
        assert_eq!(side(&f, 0.0, 0.0), Some(UvSide::Near));
        // Level with the bottom edge: the `+u` ray runs along it, and another decides.
        assert_eq!(side(&f, -1.0, 0.0), Some(UvSide::Outside));
        assert_eq!(side(&f, 0.5, 1.0), Some(UvSide::Near));
        // Clockwise, the same loop is a hole in the whole plane.
        let mut cw = SQUARE;
        cw.reverse();
        let hole = face(plane(), vec![polygon(&cw)]);
        let hb = Boundary::build(&hole);
        assert!(!hb.is_bounded_region());
        assert_eq!(hb.uv_box(), None);
        assert_eq!(side(&hole, 0.5, 0.5), Some(UvSide::Outside));
        assert_eq!(side(&hole, 5.0, -3.0), Some(UvSide::Inside));
        assert_eq!(side(&hole, 1.0, 0.25), Some(UvSide::Near));
    }

    #[test]
    fn a_point_level_with_vertices_on_every_axis_ray_is_told() {
        // A diamond about (0.3, 0.7): a vertex lies on each of the four axis rays from the
        // centre. A side's end is `a + (b - a)` in intervals, which holds `b` but is wider
        // than a point here, so each axis ray meets an end level with the centre and is
        // undecided; an oblique ray tells.
        let pts = [(0.5, 0.7), (0.3, 0.9), (0.1, 0.7), (0.3, 0.5)];
        let f = face(plane(), vec![polygon(&pts)]);
        let ends: Vec<P> = f.loops[0].uses.iter().map(|u| pcurve_end(u, 1.0)).collect();
        let level = |p: P| {
            (p.y.lo <= 0.7 && 0.7 <= p.y.hi && p.y.lo < p.y.hi)
                || (p.x.lo <= 0.3 && 0.3 <= p.x.hi && p.x.lo < p.x.hi)
        };
        assert!(ends.iter().all(|&p| level(p)), "{ends:?}");
        assert_eq!(side(&f, 0.3, 0.7), Some(UvSide::Inside));
        // The same diamond as a hole in the plane: the centre is outside.
        let mut cw = pts;
        cw.reverse();
        let hole = face(plane(), vec![polygon(&cw)]);
        assert_eq!(side(&hole, 0.3, 0.7), Some(UvSide::Outside));
    }

    /// The enclosure of use `u`'s pcurve at `t`.
    fn pcurve_end(u: &EdgeUse, t: f64) -> P {
        let UseGeom::Pcurve { curve, .. } = &u.geom else {
            panic!("a point use");
        };
        curve.point_over(Ivl::from(t))
    }

    #[test]
    fn an_annulus_holds_its_ring() {
        let f = face(
            plane(),
            vec![circle(2.0, Sense::Forward), circle(1.0, Sense::Reversed)],
        );
        let b = Boundary::build(&f);
        assert!(b.is_bounded_region());
        let uv = b.uv_box().unwrap();
        assert!(uv.min().x <= -2.0 && uv.max().x >= 2.0 && uv.max().x < 2.5);
        for (u, v, want) in [
            (0.0, 0.0, UvSide::Outside),
            (1.5, 0.0, UvSide::Inside),
            (0.0, -1.5, UvSide::Inside),
            (1.0, 1.0, UvSide::Inside),
            (3.0, 0.0, UvSide::Outside),
            (1.5, 1.5, UvSide::Outside),
            (1.0, 0.0, UvSide::Near),
            (0.0, 2.0, UvSide::Near),
        ] {
            assert_eq!(side(&f, u, v), Some(want), "at ({u}, {v})");
        }
        // Each point agrees with the exact answer by its distance from the centre.
        for i in 0..200 {
            let t = f64::from(i) * 0.137;
            let (u, v) = (
                2.6 * fmath::cos(t) * fmath::sin(t * 0.31),
                2.6 * fmath::sin(t) * fmath::cos(t * 0.17),
            );
            let r = fmath::hypot(u, v);
            let got = side(&f, u, v);
            let want = if (r - 1.0).abs() < 1e-9 || (r - 2.0).abs() < 1e-9 {
                None
            } else if r > 1.0 && r < 2.0 {
                Some(UvSide::Inside)
            } else {
                Some(UvSide::Outside)
            };
            if let Some(want) = want {
                assert_eq!(got, Some(want), "at ({u}, {v}), radius {r}");
            }
        }
    }

    #[test]
    fn a_band_round_a_cylinder_holds_every_lift() {
        let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let s = Surface::Cylinder(cyl);
        let ParamDomain::Periodic { period, .. } = s.domain().u else {
            panic!("a cylinder is closed round");
        };
        let f = face(
            s,
            vec![polygon(&[
                (0.0, 0.0),
                (period, 0.0),
                (period, 2.0),
                (0.0, 2.0),
            ])],
        );
        assert_eq!(side(&f, 1.0, 1.0), Some(UvSide::Inside));
        assert_eq!(side(&f, 1.0 + period, 1.0), Some(UvSide::Inside));
        assert_eq!(side(&f, 1.0 - 3.0 * period, 1.0), Some(UvSide::Inside));
        assert_eq!(side(&f, 1.0, 3.0), Some(UvSide::Outside));
        assert_eq!(side(&f, 1.0, 2.0), Some(UvSide::Near));
        // The seam is inside the band: one lift is on the boundary, another within.
        assert_eq!(side(&f, 0.0, 1.0), Some(UvSide::Near));
    }

    /// The circle of radius `r` about `(cu, cv)`, run clockwise: a hole.
    fn circle_hole(cu: f64, cv: f64, r: f64) -> LoopRecord {
        let frame = Frame2::new(Point2::new(cu, cv), Vec2::new(1.0, 0.0)).unwrap();
        let c = Circle2::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Reversed,
            UseGeom::Pcurve {
                curve: Curve2::Circle(c),
                interval: Extent1d::new(0.0, TAU).unwrap(),
            },
        )])
    }

    /// A band once round the unit cylinder, `0 <= v <= 4`, its seam at `u = 0`, with a hole
    /// of radius `R` about `(cu, 2)` drawn where its centre is: the truth for a point of the
    /// cylinder is the closed form, in the hole when its nearest lift lies within `R` of the
    /// centre.
    fn holed_band(cu: f64) -> FaceRecord {
        let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let outer = polygon(&[(0.0, 0.0), (TAU, 0.0), (TAU, 4.0), (0.0, 4.0)]);
        face(
            Surface::Cylinder(cyl),
            vec![outer, circle_hole(cu, 2.0, HOLE_R)],
        )
    }

    const HOLE_R: f64 = 0.5;

    /// The closed-form side of `(u, v)` against [`holed_band`]`(cu)`: in the hole when a lift
    /// of `u` lies within [`HOLE_R`] of the centre.
    fn band_truth(cu: f64, u: f64, v: f64) -> UvSide {
        let du = (u - cu).rem_euclid(TAU);
        let du = du.min(TAU - du);
        if fmath::hypot(du, v - 2.0) < HOLE_R {
            UvSide::Outside
        } else {
            UvSide::Inside
        }
    }

    /// Row `PF6009`: a hole across the seam of a cylinder's band, its circle drawn about the
    /// seam's `u = 0` side, half of it outside the band's window `0..2 pi` (as bore B's
    /// rounded hole in bore A's wall in `crossed_bores` rb 4). A point just inside the hole
    /// on the far side of the seam (`u` near `2 pi`) is out of the face: its lift a period
    /// down is in the hole; main answered `Inside` from the lift in the band alone. Each
    /// point, just inside and just outside the hole's rim on both sides of the seam and at
    /// every lift, is checked against the closed form; the same for the hole drawn a whole
    /// period over (wholly outside the band's window) and for one away from the seam.
    #[test]
    fn a_hole_across_the_seam_is_out_of_the_face_on_both_sides() {
        let eps = 1e-6;
        for cu in [0.0, TAU + 1.5, -1.0, 3.0] {
            let f = holed_band(cu);
            assert_eq!(f.is_bounded_region(), Some(true), "cu {cu}");
            for a in [0.0, 0.7, 1.6, 2.5, 3.1, 4.0, 5.5] {
                for r in [HOLE_R - eps, HOLE_R + eps, 0.2, 0.9] {
                    let (u, v) = (cu + r * fmath::cos(a), 2.0 + r * fmath::sin(a));
                    for k in [-1.0, 0.0, 1.0] {
                        let u = u + k * TAU;
                        let want = band_truth(cu, u, v);
                        assert_eq!(side(&f, u, v), Some(want), "cu {cu} at ({u}, {v})");
                    }
                }
            }
        }
        // The crossed_bores sample's place on the band: just past the seam, in the hole.
        let f = holed_band(0.0);
        assert_eq!(side(&f, TAU - 0.2, 2.1), Some(UvSide::Outside));
        assert_eq!(side(&f, 0.2, 2.1), Some(UvSide::Outside));
        assert_eq!(side(&f, TAU - 0.7, 2.0), Some(UvSide::Inside));
    }

    /// Row `PF6009`, for cells: a cell in the seam-crossing hole's far half is proved out of
    /// the face, one clear of it in, and one across its rim near.
    #[test]
    fn a_cell_in_a_hole_across_the_seam_is_outside() {
        let f = holed_band(0.0);
        let b = Boundary::build(&f);
        let cell = |u0: f64, v0: f64, u1: f64, v1: f64| {
            b.side_cell(&f, Extent2d::from_bounds(u0, v0, u1, v1).unwrap())
        };
        assert_eq!(cell(TAU - 0.2, 1.9, TAU - 0.1, 2.1), Some(UvSide::Outside));
        assert_eq!(cell(0.1, 1.9, 0.2, 2.1), Some(UvSide::Outside));
        assert_eq!(cell(TAU - 1.0, 1.9, TAU - 0.8, 2.1), Some(UvSide::Inside));
        assert_eq!(cell(TAU - 0.6, 1.9, TAU - 0.4, 2.1), Some(UvSide::Near));
    }

    /// Row `PF970`: a band winding ten turns round a cylinder, as a thread's face on its
    /// crest does. A point on the band's ninth turn is found there, past the hull's first
    /// eight lifts (main answered `None` for any point once the hull spanned more than eight
    /// periods, so the Boolean refused at the face's first NURBS edge).
    #[test]
    fn a_band_winding_ten_turns_holds_its_ninth() {
        let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let s = Surface::Cylinder(cyl);
        let ParamDomain::Periodic { period, .. } = s.domain().u else {
            panic!("a cylinder is closed round");
        };
        let turns = 10.0;
        let f = face(
            s,
            vec![polygon(&[
                (0.0, 0.0),
                (turns * period, turns),
                (turns * period, turns + 1.0),
                (0.0, 1.0),
            ])],
        );
        let u = 0.5 * period;
        // At `u` the band's turn `k` holds `v` in `[k + 0.5, k + 1.5]`.
        assert_eq!(side(&f, u, 1.0), Some(UvSide::Inside));
        assert_eq!(side(&f, u, 9.0), Some(UvSide::Inside));
        assert_eq!(side(&f, u + 3.0 * period, 9.0), Some(UvSide::Inside));
        assert_eq!(side(&f, u, 0.25), Some(UvSide::Outside));
        assert_eq!(side(&f, u, 12.0), Some(UvSide::Outside));
        assert_eq!(side(&f, u, 10.5), Some(UvSide::Near));
    }

    #[test]
    fn a_pcurve_that_encloses_only_in_pieces_is_boxed() {
        // A band round a cylinder between two rings, each ring's pcurve through the chart's
        // inverse: half a ring has a 3-D box holding the axis, so its uv enclosure is
        // not finite, and the tree halves it until it is.
        use std::sync::Arc;

        use scx_curve::{Chart, ChartKind, Circle, Curve, OnChart};
        use scx_num::vector3d::{Point3, Vec3};
        let r = Length::from_mm(1.0);
        let cyl = Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap();
        let s = Surface::Cylinder(cyl);
        let ParamDomain::Periodic { period, .. } = s.domain().u else {
            panic!("a cylinder is closed round");
        };
        let chart = Chart::new(
            Frame::WORLD,
            Sense::Forward,
            ChartKind::Cylinder { radius: r },
        )
        .unwrap();
        let over = Extent1d::new(0.0, TAU).unwrap();
        let ring = |z: f64| {
            let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let c = Curve::Circle(Circle::new(at, r, Sense::Forward).unwrap());
            Curve2::OnChart(Arc::new(
                OnChart::new(
                    c,
                    chart,
                    over,
                    [Point2::new(0.0, z), Point2::new(period, z)],
                )
                .unwrap(),
            ))
        };
        let half = ring(0.0).point_over(Ivl::new(0.0, core::f64::consts::PI));
        assert!(
            uv_box(half).is_none(),
            "the case needs a half that does not enclose"
        );
        let pc = |curve: Curve2, sense: Sense| {
            EdgeUse::new(
                EdgeId::from_raw(0),
                sense,
                UseGeom::Pcurve {
                    curve,
                    interval: over,
                },
            )
        };
        let lp = LoopRecord::new(vec![
            pc(ring(0.0), Sense::Forward),
            seg((period, 0.0), (period, 2.0)),
            pc(ring(2.0), Sense::Reversed),
            seg((0.0, 2.0), (0.0, 0.0)),
        ]);
        let f = face(s, vec![lp]);
        let b = Boundary::build(&f);
        let uv = b.uv_box().expect("the band is boxed");
        assert!(uv.min().y > -0.1 && uv.max().y < 2.1, "{uv:?}");
        assert_eq!(side(&f, 1.0, 1.0), Some(UvSide::Inside));
        assert_eq!(side(&f, 1.0, 3.0), Some(UvSide::Outside));
    }

    #[test]
    fn a_face_of_points_is_its_whole_domain() {
        let lone = EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Point(Point2::new(0.0, 0.0)),
        );
        let f = face(plane(), vec![LoopRecord::new(vec![lone])]);
        let b = Boundary::build(&f);
        assert_eq!((b.uv_box(), b.is_bounded_region()), (None, false));
        assert_eq!(side(&f, 3.0, 4.0), Some(UvSide::Inside));
    }

    #[test]
    fn a_loop_of_no_area_answers_nothing() {
        let f = face(plane(), vec![polygon(&[(0.0, 0.0), (1.0, 0.0)])]);
        let b = Boundary::build(&f);
        assert!(!b.is_bounded_region());
        assert_eq!(side(&f, 0.5, 0.5), None);
        // On a cylinder the uv box is still the hull with a window.
        let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let g = face(
            Surface::Cylinder(cyl),
            vec![polygon(&[(0.0, 0.0), (1.0, 0.0)])],
        );
        assert_eq!(Boundary::build(&g).uv_box(), None);
    }

    #[test]
    fn a_lone_gap_closes_a_loop_that_does_not() {
        // Three sides of the square: the gap from (0, 1) back to (0, 0) closes it.
        let lp = polygon(&SQUARE);
        let open = LoopRecord::new(lp.uses.into_iter().take(3).collect());
        let f = face(plane(), vec![open]);
        assert_eq!(side(&f, 0.5, 0.5), Some(UvSide::Inside));
        assert_eq!(side(&f, -0.5, 0.5), Some(UvSide::Outside));
        assert_eq!(side(&f, 0.0, 0.5), Some(UvSide::Near));
    }
    /// The band on a cylinder of radius 4, its frame moved `far` from the origin and turned,
    /// between two sections of it by planes tilted by `tilt` about its x axis, `h` apart along
    /// it, run in `sense`: each section's pcurve goes through the chart, its `v'` enclosed
    /// from the 3-D curve's box. The band's area is `h` times the period.
    fn band(far: f64, h: f64, tilt: f64, sense: Sense) -> FaceRecord {
        use std::sync::Arc;

        use scx_curve::{Chart, ChartKind, Curve, Ellipse, OnChart};
        use scx_num::vector3d::{Point3, Vec3};
        let r = Length::from_mm(4.0);
        let fr = Frame::new(
            Point3::new(far, -0.7 * far, 0.3 * far),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::X,
        )
        .unwrap();
        let s = Surface::Cylinder(Cylinder::new(fr, r, Sense::Forward).unwrap());
        let period = TAU * r.mm();
        let chart = Chart::new(fr, Sense::Forward, ChartKind::Cylinder { radius: r }).unwrap();
        let over = Extent1d::new(0.0, TAU).unwrap();
        let ring = |z: f64| {
            let n = fr.z().as_vec() + fr.x().as_vec() * tilt;
            let at = Frame::new(
                fr.origin() + fr.z().as_vec() * z,
                n,
                fr.y().as_vec().cross(n),
            );
            let semi = Length::from_mm(r.mm() * fmath::hypot(1.0, tilt));
            let c = Ellipse::new(at.unwrap(), semi, r, Sense::Forward).unwrap();
            let reference = [Point2::new(0.0, z), Point2::new(period, z)];
            Curve2::OnChart(Arc::new(
                OnChart::new(Curve::Ellipse(c), chart, over, reference).unwrap(),
            ))
        };
        let (lo, hi) = (ring(0.0), ring(h));
        let (a, b) = (
            [lo.point(0.0), lo.point(TAU)],
            [hi.point(0.0), hi.point(TAU)],
        );
        let pc = |curve: Curve2, sense: Sense| {
            EdgeUse::new(
                EdgeId::from_raw(0),
                sense,
                UseGeom::Pcurve {
                    curve,
                    interval: over,
                },
            )
        };
        let line = |p: Point2, q: Point2| seg((p.x, p.y), (q.x, q.y));
        let mut uses = vec![
            pc(lo, Sense::Forward),
            line(a[1], b[1]),
            pc(hi, Sense::Reversed),
            line(b[0], a[0]),
        ];
        if sense == Sense::Reversed {
            uses = vec![
                pc(ring(h), Sense::Forward),
                line(b[1], a[1]),
                pc(ring(0.0), Sense::Reversed),
                line(a[0], b[0]),
            ];
        }
        face(s, vec![LoopRecord::new(uses)])
    }

    fn sign(f: &FaceRecord) -> Option<Ordering> {
        is_bounded(f, &mut |_| true).map(|outer| {
            if outer {
                Ordering::Greater
            } else {
                Ordering::Less
            }
        })
    }

    /// A square with `n + 1` knots of its slanted bottom, straight, within `[from, to]`.
    fn dense_square(n: usize, from: f64, to: f64) -> FaceRecord {
        let inner = (0..=n).map(|k| from + (to - from) * k as f64 / n as f64);
        let at: Vec<f64> = [0.0].into_iter().chain(inner).chain([1.0]).collect();
        let points = at.iter().map(|&t| [t, 0.1 * t]).collect();
        let knots = [&[0.0], &at[..], &[1.0]].concat();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let spline = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let bottom = EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(std::sync::Arc::new(spline)),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
        );
        let sides = [(1.0, 0.1), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)];
        let lines = sides.windows(2).map(|w| seg(w[0], w[1]));
        let uses = core::iter::once(bottom).chain(lines).collect();
        face(plane(), vec![LoopRecord::new(uses)])
    }

    /// A region read by a payer answers as the record does; at any payment refused it ends, and asks for
    /// no more.
    #[test]
    fn a_paid_region_is_the_records_own() {
        let faces = [
            face(plane(), vec![polygon(&SQUARE)]),
            face(plane(), vec![circle(2.0, Sense::Forward)]),
            face(plane(), vec![conic_circle(Sense::Forward)]),
            face(plane(), vec![zigzag(300)]),
            holed_band(0.1),
            dense_square(500, 0.2, 0.7),
        ];
        for f in faces {
            let mut calls = 0;
            let mut pay = |_| {
                calls += 1;
                Ok::<_, core::convert::Infallible>(())
            };
            let Ok(region) = PaidRegion::read(f.clone(), &mut pay);
            assert_eq!(region.is_bounded(), f.is_bounded_region());
            for k in 0..60 {
                let p = Point2::new(-2.5 + 0.17 * f64::from(k), 0.013 + 0.031 * f64::from(k));
                let cell = Extent2d::from_bounds(p.x, p.y, p.x, p.y).unwrap();
                let Ok(side) = region.side_cell(cell, &mut pay);
                assert_eq!(side, Boundary::build(&f).side_cell(&f, cell), "{p:?}");
            }
            for last in (0..calls.min(400)).step_by(7) {
                let mut asked = 0;
                let mut pay = |_| {
                    asked += 1;
                    if asked > last { Err(()) } else { Ok(()) }
                };
                if PaidRegion::read(f.clone(), &mut pay).is_err() {
                    assert_eq!(asked, last + 1);
                }
            }
        }
    }

    /// What a spline stores is paid for before it is gone over, block by block, however short the use.
    #[test]
    fn a_short_trim_of_a_dense_spline_pays_for_its_poles() {
        let mut f = dense_square(200_000, 0.5, 0.9);
        let UseGeom::Pcurve { interval, .. } = &mut f.loops[0].uses[0].geom else {
            panic!("a pcurve");
        };
        *interval = Extent1d::new(0.0, 0.25).unwrap();
        // a grant that the poles alone pass
        let (mut left, mut asked) = (10_000_u64, Vec::new());
        let got = PaidRegion::read(f, &mut |n| {
            asked.push(n);
            left = left.checked_sub(n).ok_or(())?;
            Ok(())
        });
        assert_eq!(got.err(), Some(()));
        assert!(
            asked
                .iter()
                .all(|&n| n <= 1 + (BLOCK / READ_PER_UNIT) as u64),
            "{asked:?}"
        );
    }

    /// The side of a point read by a payer is the one nobody pays for; a payment refused ends it, and is the
    /// last asked. Each loop is paid for, and a step of any size is asked for.
    #[test]
    fn a_paid_side_is_the_side() {
        let faces = [
            face(plane(), vec![polygon(&SQUARE)]),
            face(plane(), vec![circle(2.0, Sense::Forward)]),
            face(plane(), vec![zigzag(300)]),
            holed_band(0.1),
            dense_square(500, 0.2, 0.7),
        ];
        for f in faces {
            let b = Boundary::build(&f);
            for k in 0..60 {
                let p = Point2::new(-2.5 + 0.17 * f64::from(k), 0.013 + 0.031 * f64::from(k));
                let mut calls = 0;
                let Ok(side) = b.side_by(&f, p, &mut |_| {
                    calls += 1;
                    Ok::<_, core::convert::Infallible>(())
                });
                assert_eq!(side, b.side(&f, p), "{p:?}");
                for last in (0..calls).step_by(5) {
                    let mut asked = 0;
                    let got = b.side_by(&f, p, &mut |_| {
                        asked += 1;
                        if asked > last { Err(()) } else { Ok(()) }
                    });
                    assert_eq!((got, asked), (Err(()), last + 1));
                }
            }
        }
        let mut asked = 0;
        let got = paid_whole(
            &mut |n| {
                asked = n;
                Ok::<_, ()>(())
            },
            |pay| pay.takes(|| 1 << 20),
        );
        assert_eq!((got, asked), (Ok(true), 1 << 20));
    }

    /// Halving toward a point beside a cluster of knots reads all of them each time, and pays for them
    /// each time; a payment refused on the way ends the query there.
    #[test]
    fn a_query_beside_clustered_knots_pays_at_each_halving() {
        let f = dense_square(5_000, 0.3, 0.3 + 1e-9);
        let free = |_| Ok::<_, core::convert::Infallible>(());
        let Ok(region) = PaidRegion::read(f, &mut { free });
        let cell = Extent2d::from_bounds(0.3, 0.03 + 1e-9, 0.3, 0.03 + 1e-9).unwrap();
        let mut asked = Vec::new();
        let Ok(side) = region.side_cell(cell, &mut |n| {
            asked.push(n);
            Ok::<_, core::convert::Infallible>(())
        });
        assert_eq!(side, Some(UvSide::Inside));
        let whole = |n: &&u64| **n >= 5_000 / READ_PER_UNIT as u64;
        assert!(asked.iter().filter(whole).count() >= 15, "{asked:?}");
        // stopped at the tenth of them
        let (mut seen, mut calls) = (0, 0);
        let got = region.side_cell(cell, &mut |n| {
            calls += 1;
            seen += usize::from(whole(&&n));
            if seen == 10 { Err(()) } else { Ok(()) }
        });
        assert_eq!((got, seen), (Err(()), 10));
        assert!(calls < asked.len());
    }

    /// A cell of 60,000 turns is lifted as many times: they are paid for before they are listed, and a
    /// cell of none beside it is one unit.
    #[test]
    fn the_lifts_of_a_wide_cell_are_paid_for_first() {
        let rod = Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
        let p = 5.0 * TAU;
        let at = [(0.0, 0.0), (0.25 * p, 0.0), (0.25 * p, 1.0), (0.0, 1.0)];
        let Ok(region) = PaidRegion::read(face(rod.into(), vec![polygon(&at)]), &mut |_| {
            Ok::<_, core::convert::Infallible>(())
        });
        let first = |u: f64| {
            let cell = Extent2d::from_bounds(0.0, 0.5, u, 0.5).unwrap();
            let mut asked = Vec::new();
            let got = region.side_cell(cell, &mut |n| {
                asked.push(n);
                if n > 100 { Err(()) } else { Ok(()) }
            });
            (got, asked)
        };
        let (got, asked) = first(60_000.0 * p);
        assert_eq!(
            (got, asked),
            (Err(()), vec![1 + 60_003 / READ_PER_UNIT as u64])
        );
        let (got, asked) = first(0.0);
        assert_eq!((got, asked[0]), (Ok(Some(UvSide::Near)), 1));
        // as many as are listed, whichever of the two is wide
        for (of, to, n) in [
            ([0.0, 60_000.0 * p], [0.0, 0.25 * p], 60_002),
            ([0.0; 2], [0.0, 3.5 * p], 5),
        ] {
            let d = Surface::from(rod).domain().u;
            let lifts = Lifts::over(d, of, to).unwrap();
            assert_eq!(lifts.len(), n);
            assert_eq!(lifts.list().len(), n);
        }
    }

    /// Lifts too many or too far out to be told apart are none, not a long list of them.
    #[test]
    fn turns_past_counting_are_not_listed() {
        assert_eq!(turns_between(-1.5, 2.5), Some(-2..=3));
        assert_eq!(turns_between(0.0, 1e9), None);
        assert_eq!(turns_between(1e18, 1e18), None);
        assert_eq!(turns_between(f64::NEG_INFINITY, 0.0), None);
        assert_eq!(turns_between(f64::NAN, 0.0), None);
    }

    /// A spline seen through a plane's chart far out, `s = (t + 1.25 A) / 1.25` at `A = 2^52`: its use over
    /// `[A, A + 1]` is `[0, 1]` of the spline by the shift's plain numbers, whose product loses its last
    /// quarter, and `[0, 1.25]` exactly. The 1000 knots between are read with each part, and are counted
    /// before it.
    #[test]
    fn a_part_far_out_is_counted_by_the_range_it_is_read_over() {
        use scx_curve::{Chart, ChartKind, Curve, OnChart, ParamShift};
        let far = 4_503_599_627_370_496.0;
        let shift = ParamShift::try_affine(1.25 * far, 1.25).unwrap();
        assert!(shift.unapply(far) == 0.0 && shift.unapply(far + 1.0) == 1.0);
        let inner = (0..1000).map(|i| 1.01 + 0.23 * (f64::from(i) + 0.5) / 1000.0);
        let knots: Vec<f64> = [0.0, 0.0]
            .into_iter()
            .chain(inner)
            .chain([2.0, 2.0])
            .collect();
        let poles = knots[1..knots.len() - 1].iter().map(|&t| [t, 0.0, 0.0]);
        let kv = scx_nurbs::KnotVector::new(1, knots.clone()).unwrap();
        let spline = scx_nurbs::NurbsCurve::new(kv, poles.collect(), None).unwrap();
        let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
        let ends = [Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)];
        let over = Extent1d::new(0.0, 2.0).unwrap();
        let on = OnChart::new(Curve::Nurbs(std::sync::Arc::new(spline)), chart, over, ends);
        let on = on.unwrap().reparametrized(shift).unwrap();
        let curve = Curve2::OnChart(std::sync::Arc::new(on));
        let (a, b) = (far, far + 1.0);
        let part = part_work(&curve, a, b);
        // the end knots may be within the rounding too
        assert!((1001..=1005).contains(&part), "{part}");
        // its points are read over a range too, and are counted where they are read again
        let points: usize = [a, 0.5 * (a + b), b]
            .map(|t| point_work(&curve, t))
            .iter()
            .sum();
        assert!(point_work(&curve, b) >= 1000, "{points}");
        assert_eq!(area_work(&curve, a, b, false), part);
        assert_eq!(area_work(&curve, a, b, true), part + points);
        // the quarters of so short a range end at one of its ends each: those of no length at `a` come
        // first, then the whole of it, which a refusal leaves unread
        let interval = Extent1d::new(a, b).unwrap();
        let geom = UseGeom::Pcurve { curve, interval };
        let one = EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, geom);
        let f = face(plane(), vec![LoopRecord::new(vec![one])]);
        let mut asked = Vec::new();
        let told = is_bounded(&f, &mut |work| {
            asked.push(work);
            work <= 1000
        });
        let (last, short) = asked.split_last().unwrap();
        assert_eq!((told, *last), (None, part));
        assert!(short.iter().all(|w| *w <= 5), "{asked:?}");
    }

    #[test]
    fn a_thin_band_on_a_moved_cylinder_has_its_sign_decided() {
        // The mean value form's `(u - c) v'` over a part takes `v'`'s width times the part's
        // distance from the centre, which a band a hundredth high leaves undecided after every
        // cut; the split at the part's middle takes only the point values' rounding there
        // (PF940). Run the other way the band is a hole: its sign is negative.
        for far in [0.0, 1e2, 1e3, 1e4] {
            assert_eq!(
                sign(&band(far, 0.01, 0.3, Sense::Forward)),
                Some(Ordering::Greater),
                "{far}"
            );
            assert_eq!(
                sign(&band(far, 0.01, 0.3, Sense::Reversed)),
                Some(Ordering::Less),
                "{far}"
            );
        }
    }

    #[test]
    fn a_band_thinner_than_its_rounding_is_never_given_the_wrong_sign() {
        // A band whose area is near the enclosures' rounding has its own sign or none, either
        // way round: the split form narrows a part, it never decides from rounding. The band
        // is `h` times the period, counter-clockwise when run forward.
        for far in [0.0, 1e3] {
            for tilt in [0.3, 1.0] {
                for h in [1e-6, 1e-4] {
                    for (sense, own) in [
                        (Sense::Forward, Ordering::Greater),
                        (Sense::Reversed, Ordering::Less),
                    ] {
                        let s = sign(&band(far, h, tilt, sense));
                        assert!(
                            s.is_none_or(|s| s == own),
                            "{far} {tilt} {h} {sense:?}: {s:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn the_split_form_holds_the_integral_and_narrows_it() {
        // Each part of a section's pcurve, against the integral by Simpson's rule on 2^12
        // steps (an ellipse's pcurve is smooth, so its error is far below the enclosures').
        let f = band(1e3, 1.0, 0.3, Sense::Forward);
        let UseGeom::Pcurve { curve, .. } = &f.loops[0].uses[0].geom else {
            panic!("a pcurve");
        };
        let c = Ivl::from(1.5);
        let g = |t: f64| {
            let j = curve.jet::<1>(t, Approach::Above);
            (j.point.x - 1.5) * j.d[0].y
        };
        let mut narrower = 0;
        for (a, b) in parts(0.0, TAU, 16) {
            let n = 4096;
            let h = (b - a) / f64::from(n);
            let inner: f64 = (1..n)
                .map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * g(a + h * f64::from(k)))
                .sum();
            let want = (g(a) + g(b) + inner) * h / 3.0;
            let first = part_area(curve, a, b, c, false);
            let both = part_area(curve, a, b, c, true);
            let slack = 1e-12 * want.abs().max(1.0);
            assert!(
                both.lo - slack <= want && want <= both.hi + slack,
                "{a}: {want} {both:?}"
            );
            assert!(both.lo >= first.lo && both.hi <= first.hi);
            if both.hi - both.lo < 0.5 * (first.hi - first.lo) {
                narrower += 1;
            }
        }
        // The split form narrows most parts by at least half.
        assert!(2 * narrower > 16, "{narrower}");
    }

    #[test]
    fn a_cell_holding_a_boundary_point_is_near_at_once() {
        // PF2449: a box the boundary passes through is Near. Halving used to reach that
        // only at DEPTH, 48 levels down; a halving point inside the box decides it at the
        // level where the pieces are about the box's size.
        let c = Circle2::new(Frame2::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let curve = Curve2::Circle(c);
        let seg = Seg::Part(&curve, false, (0, 0));
        let (x, y) = (fmath::cos(0.3), fmath::sin(0.3));
        let q = (Ivl::new(x - 1e-3, x + 1e-3), Ivl::new(y - 1e-3, y + 1e-3));
        // Twenty box evaluations, far fewer than DEPTH: the box is about 2^-12 of the turn.
        let mut budget = 20;
        assert_eq!(
            halve(
                &seg,
                0.0,
                TAU,
                0,
                q,
                DEPTH,
                &mut budget,
                &mut None,
                &mut Free
            ),
            Step::Near
        );
        // An oblique ray's turned box is only an enclosure, so it still halves to DEPTH.
        let mut budget = 20;
        let turned = rot(4, q);
        assert_eq!(
            halve(
                &seg,
                0.0,
                TAU,
                4,
                turned,
                DEPTH,
                &mut budget,
                &mut None,
                &mut Free
            ),
            Step::Undecided
        );
        // Through a face: a cell across the unit circle is Near, one inside it Inside and
        // one beside it Outside, as before.
        let f = face(plane(), vec![circle(1.0, Sense::Forward)]);
        let b = Boundary::build(&f);
        let cell = |x0: f64, y0: f64, x1: f64, y1: f64| {
            b.side_cell(&f, Extent2d::from_bounds(x0, y0, x1, y1).unwrap())
        };
        assert_eq!(
            cell(x - 1e-3, y - 1e-3, x + 1e-3, y + 1e-3),
            Some(UvSide::Near)
        );
        assert_eq!(cell(0.199, 0.099, 0.201, 0.101), Some(UvSide::Inside));
        assert_eq!(cell(1.5, 1.5, 2.0, 2.0), Some(UvSide::Outside));
    }

    #[test]
    fn kept_enclosures_give_the_answers_of_none_kept() {
        // PF3710: a quadtree's cells about a boundary point, asked with the pcurves'
        // enclosures kept from query to query, answer as each asked afresh, and the kept
        // ones are read (the cells halve the same pieces down the same ranges).
        for f in [
            face(plane(), vec![circle(1.0, Sense::Forward)]),
            face(plane(), vec![zigzag(40)]),
        ] {
            let b = Boundary::build(&f);
            let (x, y) = (fmath::cos(0.3), fmath::sin(0.3));
            let mut kept = Enclosed::default();
            let mut cells = vec![(
                Extent2d::from_bounds(x - 0.5, y - 0.5, x + 0.5, y + 0.5).unwrap(),
                0,
            )];
            let mut asked = 0;
            while let Some((c, depth)) = cells.pop() {
                let fresh = b.side_cell(&f, c);
                assert_eq!(b.side_cell_kept(&f, c, Some(&mut kept)), fresh, "{c:?}");
                asked += 1;
                if fresh == Some(UvSide::Near) && depth < 6 {
                    let (lo, hi) = (c.min(), c.max());
                    let (mx, my) = (0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
                    for (x0, y0, x1, y1) in [
                        (lo.x, lo.y, mx, my),
                        (mx, lo.y, hi.x, my),
                        (lo.x, my, mx, hi.y),
                        (mx, my, hi.x, hi.y),
                    ] {
                        cells.push((Extent2d::from_bounds(x0, y0, x1, y1).unwrap(), depth + 1));
                    }
                }
            }
            assert!(asked > 20, "{asked}");
            assert!(!kept.ranges.is_empty());
            // PF4483: points along the boundary and either side of it, asked with the same
            // kept enclosures (a march's feet near the boundary), answer as afresh
            for i in 0..64 {
                let a = 0.3 + f64::from(i) * 1e-3;
                for r in [1.0 - 1e-3, 1.0 - 1e-9, 1.0, 1.0 + 1e-9, 1.0 + 1e-3] {
                    let p = Point2::new(r * fmath::cos(a), r * fmath::sin(a));
                    assert_eq!(b.side_kept(&f, p, Some(&mut kept)), b.side(&f, p), "{p:?}");
                }
            }
        }
    }
}
