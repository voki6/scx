// Written for solidcorex. Apache-2.0.
//! The saddle passes (row `PF2160`; the pin's #26824 and its two follow-ups,
//! `blend::blend_corner::mixed_saddle::mixed_saddle_plan`): which corners of three plane
//! rounds are built in two passes, the corner's odd round first and the other two, with the
//! tangent arc the first pass leaves between them, second.
//!
//! **The corners.** A vertex of exactly three edges, all asked, each a circle round of one
//! radius along a line between two planes. Two of them (the pair) share the plane `A` and
//! one radius `r`; the third (`odd`, radius `R`) lies between the pair's other faces and stands
//! square to `A`. `2 theta` is the angle between the pair's edges at the vertex.
//!
//! - **Both convexities**: the odd round bends the other way from the pair. Rounding `odd`
//!   first leaves on `A` an arc of radius `R` tangent to both pair edges; rounding the pair
//!   and that arc at `r` rolls the ball around `odd`'s cylinder: the ring saddle torus of major
//!   radius `R + r` and minor `r`. Taken only at or past the fold, `R >= R_fold = r sin(theta)
//!   / (1 - sin(theta))` (less a part in 10^6, the pin's margin): below it the one pass already
//!   builds that torus inside `A` (BL11 and BL32's passes, or the concave N x N corner, row
//!   `PF1712`).
//! - **One convexity, unequal radii** (`R != r`): rounding `odd` first leaves the arc of
//!   radius `R` on `A`; rounding the pair and the arc at `r` builds the torus of major radius
//!   `R - r` and minor `r` where `R > r`, or the tight corner (row `PF102`, [`crate::tight`])
//!   where `R < r`. Three distinct radii stay the setback; three equal ones the ball, except
//!   (row `PF5591`, the pin's #34256 `overflowing_equal_odd_slot`) a convex corner whose one
//!   edge square to the other two is no longer than the radius and ends on a cliff (its far
//!   vertex meets other edges, none concave): that edge goes first and the second pass rolls
//!   the ball of the same radius round its arc, so the sphere is clipped at the cliff (a
//!   plate's corner rounded at or past its thickness).
//!
//! **Room** (the pin's): each pair edge must run on past the odd round's setback `R cot(theta)`
//! by ten of the body's approximation tolerances, summed over every saddle corner on it; each
//! odd edge past the pair radii of its saddle corners, so the second pass does not take the
//! first pass's round whole (a plate rounded all round, `r_top + r_bot >= H`), except an odd
//! edge of one overflowing corner (above), whose round the second pass takes whole. An odd edge's
//! other end must be a saddle corner of the same edge or carry no other asked edge, and no odd
//! edge may be a pair edge elsewhere. A corner that fails any of these is not a saddle corner
//! and keeps its route.
//!
//! Decided from the plan and the body before anything is built. Work: one pass over the plan's
//! corners, three directions and two lengths each.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use super::{away, ball_round, plane_round, size_of};
use crate::plan::{Bend, Plan};
use crate::{BlendAsk, CornerKind, InsertError};

/// How near square (a cosine) the odd edge must stand to both pair edges (the pin's `1e-6`):
/// the first pass's cylinder then meets `A` on an exact circle square to the odd edge.
const SQUARE: f64 = 1e-6;

/// The least sine and cosine of the half wedge taken (the pin's `1e-4`).
const HALF_WEDGE: f64 = 1e-4;

/// Equal radii: to a part in 10^12 of the larger, at least of 1 mm (the pin's `eq_r`).
const SAME_R: f64 = 1e-12;

/// The pin's margin below the fold radius (`1 - 1e-6`).
const FOLD_MARGIN: f64 = 1e-6;

/// The room each pass leaves, in approximation tolerances (the pin's `10 * tol`).
const ROOM: f64 = 10.0;

/// One saddle corner (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SaddleCorner {
    /// The corner's vertex.
    pub(crate) vertex: VertexId,
    /// The odd round's edge, built in the first pass.
    pub(crate) odd: EdgeId,
    /// The pair's edges, built with the first pass's arc in the second.
    pub(crate) pair: [EdgeId; 2],
    /// The pair's radius `r`.
    pub(crate) radius: f64,
}

/// The saddle passes of a blend (module docs): the odd edges, first, and their corners.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Saddle {
    /// The odd edges, built in the first pass, in the order the corners were found.
    pub(crate) first: Vec<EdgeId>,
    /// Every saddle corner.
    pub(crate) corners: Vec<SaddleCorner>,
}

/// A corner read as a saddle before the room checks across corners.
struct Candidate {
    corner: SaddleCorner,
    setback: f64,
    /// An equal-radius convex corner whose ball reaches the odd edge's far cliff end (the
    /// pin's `overflows_odd`): the second pass takes the odd round whole on purpose.
    overflows: bool,
}

/// The saddle passes of `asks` planned as `plan` on `body` (module docs); `None` where no
/// corner is one. A corner whose style is the setback's ([`crate::CornerChoice::Setback`],
/// row `PF5508`) is none: it is set back and filled in the one pass. One whose style is the
/// rolling ball's reaches here only where the ball rolls there, the suitcase
/// (`crate::insert`'s `corner_styles_checked` refuses the others first).
///
/// # Errors
///
/// A spent budget or a stop, or an edge at an overflowing corner's cliff whose convexity
/// cannot be read ([`crate::rollover::cusp::is_concave`]; the pin's `is_concave_edge`).
pub(crate) fn saddle(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Saddle>, InsertError> {
    let tol = body.resolution().approx().mm();
    let asked = |e: EdgeId| {
        plan.chains()
            .iter()
            .any(|c| c.chain().links().iter().any(|l| l.edge() == e))
    };
    let mut candidates: Vec<Candidate> = Vec::new();
    for c in plan.corners() {
        if !matches!(c.kind(), CornerKind::Meet { .. } | CornerKind::Mixed)
            || !c.others().is_empty()
            || opts.corner_style(c.vertex()) == crate::CornerChoice::Setback
        {
            continue;
        }
        let overflow =
            overflowing_odd(body, plan, asks, c.vertex(), c.blended(), tol, budget, stop)?;
        if let Some(found) = candidate(body, plan, asks, c.vertex(), c.blended(), tol, overflow) {
            candidates.push(found);
        }
    }
    if candidates.is_empty() {
        return Ok(None);
    }
    // an odd edge's other end is a saddle corner of the same edge or has no other asked edge
    let mut odd: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        if !odd.contains(&c.corner.odd) {
            odd.push(c.corner.odd);
        }
    }
    odd.retain(|&e| {
        body.edge(e).is_some_and(|edge| {
            edge.ends().into_iter().all(|v| {
                candidates
                    .iter()
                    .any(|c| c.corner.odd == e && c.corner.vertex == v)
                    || body
                        .vertex(v)
                        .is_some_and(|x| x.edges().all(|o| o.id() == e || !asked(o.id())))
            })
        })
    });
    // nor a pair edge of another corner, whose pair is not itself first
    candidates
        .retain(|c| odd.contains(&c.corner.odd) && !c.corner.pair.iter().any(|p| odd.contains(p)));
    // room along each edge for every corner on it, summed
    let length = |e: EdgeId| {
        body.edge(e).and_then(|edge| {
            let [a, b] = edge.ends();
            Some((body.vertex(a)?.point() - body.vertex(b)?.point()).length())
        })
    };
    let fits = |e: EdgeId, need: f64| length(e).is_some_and(|len| need + ROOM * tol < len);
    let mut dropped: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        let o = c.corner.odd;
        let reach: f64 = candidates
            .iter()
            .filter(|x| x.corner.odd == o)
            .map(|x| x.corner.radius)
            .sum();
        let crowded = c.corner.pair.iter().any(|&p| {
            let back: f64 = candidates
                .iter()
                .filter(|x| x.corner.pair.contains(&p))
                .map(|x| x.setback)
                .sum();
            !fits(p, back)
        });
        // one overflowing corner on the odd edge: the second pass takes its round whole
        let single_overflow =
            c.overflows && candidates.iter().filter(|x| x.corner.odd == o).count() == 1;
        if (crowded || !(single_overflow || fits(o, reach))) && !dropped.contains(&o) {
            dropped.push(o);
        }
    }
    candidates.retain(|c| !dropped.contains(&c.corner.odd));
    if candidates.is_empty() {
        return Ok(None);
    }
    let mut first: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        if !first.contains(&c.corner.odd) {
            first.push(c.corner.odd);
        }
    }
    // every other asked edge goes second: none left means one pass
    if !plan
        .chains()
        .iter()
        .any(|c| c.chain().links().iter().any(|l| !first.contains(&l.edge())))
    {
        return Ok(None);
    }
    Ok(Some(Saddle {
        first,
        corners: candidates.into_iter().map(|c| c.corner).collect(),
    }))
}

/// Of a convex corner at `v` of three asked plane rounds of one radius `r`, the slot in
/// `blended` of its one edge that is no longer than `r` (ten tolerances over, the pin's), square
/// to the other two (the pin's `1e-6`), and whose far vertex meets other edges, none of them
/// concave (a cliff): the pin's `overflowing_equal_odd_slot` (#34256). `None` where the corner
/// is not such, or two edges are.
///
/// # Errors
///
/// As [`saddle`].
#[allow(clippy::too_many_arguments)]
fn overflowing_odd(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let &[e0, e1, e2] = blended else {
        return Ok(None);
    };
    let edges = [e0, e1, e2];
    let mut radius: Option<f64> = None;
    let mut dirs = [Vec3::new(0.0, 0.0, 0.0); 3];
    for (slot, &e) in edges.iter().enumerate() {
        if !ball_round(plan, asks, e) || !plane_round(body, e) {
            return Ok(None);
        }
        if super::bend_of(plan, e) != Some(Bend::Convex) {
            return Ok(None);
        }
        let Some(r) = size_of(plan, asks, e).map(Length::mm) else {
            return Ok(None);
        };
        let one = radius.is_none_or(|r0| (r - r0).abs() <= SAME_R * r.max(r0).max(1.0));
        if !(r.is_finite() && r > 0.0 && one) {
            return Ok(None);
        }
        radius.get_or_insert(r);
        let Ok((dir, _)) = away(body, e, v) else {
            return Ok(None);
        };
        if let Some(d) = dirs.get_mut(slot) {
            *d = dir;
        }
    }
    let Some(radius) = radius else {
        return Ok(None);
    };
    let mut found = None;
    for (slot, &e) in edges.iter().enumerate() {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let [s, t] = edge.ends();
        let (Some(ps), Some(pt)) = (body.vertex(s), body.vertex(t)) else {
            continue;
        };
        let len = (ps.point() - pt.point()).length();
        if !(s != t && len.is_finite() && len <= radius + ROOM * tol) {
            continue;
        }
        let d = dirs.get(slot).copied().unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        let square = dirs
            .iter()
            .enumerate()
            .all(|(i, other)| i == slot || d.dot(*other).abs() <= SQUARE);
        if !square {
            continue;
        }
        let far = if s == v { t } else { s };
        let Some(far) = body.vertex(far) else {
            continue;
        };
        let mut other = false;
        let mut concave = false;
        for o in far.edges().map(scx_brep::Edge::id).filter(|&o| o != e) {
            if crate::rollover::cusp::is_concave(body, o, radius, budget, stop)? {
                concave = true;
                break;
            }
            other = true;
        }
        if !other || concave {
            continue;
        }
        if found.is_some() {
            return Ok(None);
        }
        found = Some(slot);
    }
    Ok(found)
}

/// The corner at `v` of the three asked edges `blended` read as a saddle corner, with its odd
/// round's setback `R cot(theta)` along the pair; `None` where it is not one (module docs).
/// `overflow` is the corner's [`overflowing_odd`] slot.
fn candidate(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    overflow: Option<usize>,
) -> Option<Candidate> {
    let &[e0, e1, e2] = blended else {
        return None;
    };
    if e0 == e1 || e1 == e2 || e0 == e2 {
        return None;
    }
    let edges = [e0, e1, e2];
    let mut read: Vec<(f64, Vec3, [FaceId; 2], bool)> = Vec::with_capacity(3);
    for &e in &edges {
        if !ball_round(plan, asks, e) || !plane_round(body, e) {
            return None;
        }
        let r = size_of(plan, asks, e).map(Length::mm)?;
        if !(r.is_finite() && r > 0.0) {
            return None;
        }
        let (dir, fs) = away(body, e, v).ok()?;
        if fs[0] == fs[1] {
            return None;
        }
        read.push((r, dir, fs, super::bend_of(plan, e)? == Bend::Concave));
    }
    let [(r0, _, _, c0), (r1, _, _, c1), (r2, _, _, c2)] = *read.as_slice() else {
        return None;
    };
    let radii = [r0, r1, r2];
    let concave = [c0, c1, c2];
    let concaves = concave.iter().filter(|&&c| c).count();
    let mixed = concaves == 1 || concaves == 2;
    let same = |a: f64, b: f64| (a - b).abs() <= SAME_R * a.max(b).max(1.0);
    let (odd, overflows) = if mixed {
        let odd_concave = concaves == 1;
        (concave.iter().position(|&c| c == odd_concave)?, false)
    } else {
        // one convexity: a unique radius beside an equal pair, or an equal convex corner whose
        // one short square edge ends on a cliff (row PF5591)
        if same(r0, r1) && !same(r2, r0) {
            (2, false)
        } else if same(r0, r2) && !same(r1, r0) {
            (1, false)
        } else if same(r1, r2) && !same(r0, r1) {
            (0, false)
        } else if concaves == 0 && same(r0, r1) && same(r0, r2) {
            (overflow?, true)
        } else {
            return None;
        }
    };
    let (a, b) = match odd {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let (big_r, r, r_b) = (*radii.get(odd)?, *radii.get(a)?, *radii.get(b)?);
    // one radius along the pair, so the second pass rolls one ball along the arc
    if !same(r, r_b) {
        return None;
    }
    let (fa, fb, fo) = (read.get(a)?.2, read.get(b)?.2, read.get(odd)?.2);
    let (_, wall_a, wall_b) = shared_face(fa, fb)?;
    if !(fo == [wall_a, wall_b] || fo == [wall_b, wall_a]) {
        return None;
    }
    let (d_odd, d_a, d_b) = (read.get(odd)?.1, read.get(a)?.1, read.get(b)?.1);
    if !(d_odd.dot(d_a).abs() <= SQUARE && d_odd.dot(d_b).abs() <= SQUARE) {
        return None;
    }
    // the half wedge from the pair's angle: cos 2θ = d_a · d_b
    let cos_2t = d_a.dot(d_b).clamp(-1.0, 1.0);
    let sin_t = ((1.0 - cos_2t) / 2.0).sqrt();
    let cos_t = ((1.0 + cos_2t) / 2.0).sqrt();
    if !(sin_t > HALF_WEDGE && cos_t > HALF_WEDGE) {
        return None;
    }
    // both convexities: only at or past the fold
    if mixed {
        let fold = r * sin_t / (1.0 - sin_t);
        if !(big_r >= fold * (1.0 - FOLD_MARGIN)) {
            return None;
        }
    }
    let setback = big_r * cos_t / sin_t;
    let length = |e: EdgeId| {
        body.edge(e).and_then(|edge| {
            let [s, t] = edge.ends();
            (s != t).then_some(())?;
            Some((body.vertex(s)?.point() - body.vertex(t)?.point()).length())
        })
    };
    let (ea, eb) = (*edges.get(a)?, *edges.get(b)?);
    if !(setback + ROOM * tol < length(ea)? && setback + ROOM * tol < length(eb)?) {
        return None;
    }
    Some(Candidate {
        corner: SaddleCorner {
            vertex: v,
            odd: *edges.get(odd)?,
            pair: [ea, eb],
            radius: r,
        },
        setback,
        overflows,
    })
}

/// The face two edges' face pairs share, and each one's other face; `None` where they share
/// none or both.
fn shared_face(f1: [FaceId; 2], f2: [FaceId; 2]) -> Option<(FaceId, FaceId, FaceId)> {
    let [a0, a1] = f1;
    let [b0, b1] = f2;
    if a0 == b0 && a1 != b1 {
        Some((a0, a1, b1))
    } else if a0 == b1 && a1 != b0 {
        Some((a0, a1, b0))
    } else if a1 == b0 && a0 != b1 {
        Some((a1, a0, b1))
    } else if a1 == b1 && a0 != b0 {
        Some((a1, a0, b0))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    //! The pin's unit tests of `mixed_saddle_plan` (#26824 and its follow-ups), on a block.
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use scx_brep::{Brep, Document, EdgeShape};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::*;
    use crate::Size;

    fn block(x: f64, y: f64, z: f64) -> Brep {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        made::block(&frame, [x, y, z].map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    fn asks(edges: &[EdgeId], radii: &[f64]) -> Vec<BlendAsk> {
        edges
            .iter()
            .zip(radii)
            .map(|(&e, &r)| BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            })
            .collect()
    }

    fn planned(body: &Brep, asks: &[BlendAsk]) -> Option<Saddle> {
        let plan = crate::plan::plan(
            body,
            asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        saddle(
            body,
            &plan,
            asks,
            &crate::BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The three edges at the block's corner at the origin.
    fn corner(body: &Brep) -> [EdgeId; 3] {
        let v = body
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 0.0)).length() < 1e-9)
            .unwrap();
        let edges: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
        [edges[0], edges[1], edges[2]]
    }

    #[test]
    fn three_equal_radii_at_a_block_corner_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 2.0])), None);
    }

    #[test]
    fn three_distinct_radii_are_not_a_saddle() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 3.0, 4.0])), None);
    }

    #[test]
    fn an_equal_pair_with_a_distinct_third_puts_the_third_first() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        for radii in [[2.0, 2.0, 3.0], [2.0, 2.0, 1.0]] {
            let s = planned(&b, &asks(&e, &radii)).unwrap_or_else(|| panic!("{radii:?}"));
            assert_eq!(s.first, vec![e[2]], "{radii:?}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, 2.0);
        }
    }

    #[test]
    fn a_plate_rounded_all_round_that_takes_its_uprights_whole_is_not_a_saddle() {
        let b = block(40.0, 30.0, 6.0);
        let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(edges.len(), 12);
        let radii: Vec<f64> = b
            .edges()
            .map(|e| {
                let [s, t] = e.ends();
                let (ps, pt) = (b.vertex(s).unwrap().point(), b.vertex(t).unwrap().point());
                if (ps.z - pt.z).abs() > 1.0 { 2.0 } else { 3.0 }
            })
            .collect();
        assert!(
            b.edges()
                .all(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        );
        assert_eq!(planned(&b, &asks(&edges, &radii)), None);
    }

    /// The pin's `equal_radius_convex_corner_overflowing_short_upright_plans_two_passes`
    /// (#34256, row PF5591): a `10 x 10 x 3` block's corner rounded `r` at all three edges keeps
    /// the ball below the thickness; at and past it the upright goes first. With both ends of
    /// the upright asked the second pass would take it from both corners: no saddle.
    #[test]
    fn an_equal_corner_past_a_short_upright_puts_the_upright_first() {
        let b = block(10.0, 10.0, 3.0);
        let at = |q: Point3| {
            b.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
        };
        let top = at(Point3::new(0.0, 0.0, 3.0));
        let e: Vec<EdgeId> = top.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(e.len(), 3);
        let upright = *e
            .iter()
            .find(|&&x| {
                let [s, t] = b.edge(x).unwrap().ends();
                (b.vertex(s).unwrap().point().z - b.vertex(t).unwrap().point().z).abs() > 1.0
            })
            .unwrap();
        assert_eq!(planned(&b, &asks(&e, &[2.9; 3])), None);
        for r in [3.0, 3.5, 5.0] {
            let s = planned(&b, &asks(&e, &[r; 3])).unwrap_or_else(|| panic!("r {r}"));
            assert_eq!(s.first, vec![upright], "r {r}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, r);
        }
        let mut both = e.clone();
        for x in at(Point3::new(0.0, 0.0, 0.0))
            .edges()
            .map(scx_brep::Edge::id)
        {
            if !both.contains(&x) {
                both.push(x);
            }
        }
        assert_eq!(planned(&b, &asks(&both, &vec![3.5; both.len()])), None);
    }

    #[test]
    fn fewer_than_three_asked_edges_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e[..2], &[1.0, 1.0])), None);
    }

    /// A V-notch block of the pin's test: a 45-degree notch of legs 30 cut into a block 10 high.
    fn notch_45() -> Brep {
        use scx_num::vector2d::Point2;
        use scx_testkit::bodies::made::{Region, Segment, Span};
        let doc = Document::default();
        let t = 22.5_f64.to_radians();
        let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        let (l, w) = (30.0, 12.0);
        let p1 = [-l * ct, l * st];
        let p2 = [-l * ct, -l * st];
        let q1 = [p1[0] + w * st, p1[1] + w * ct];
        let q2 = [p2[0] + w * st, p2[1] - w * ct];
        let pts = [p1, [0.0, 0.0], p2, q2, [25.0, q2[1]], [25.0, q1[1]], q1];
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The pin's fold test: at 45 degrees with r = 2 the fold is at R = 1.2398; below it
    /// (R = 1) the mixed corner keeps one pass, past it (R = 1.5) it takes the two.
    #[test]
    fn a_mixed_corner_takes_the_passes_only_past_the_fold() {
        let b = notch_45();
        let t = 22.5_f64.to_radians();
        let near = |q: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - q).length() < 1e-6
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let e = [
            near(Point3::new(
                -15.0 * scx_num::fmath::cos(t),
                15.0 * scx_num::fmath::sin(t),
                10.0,
            )),
            near(Point3::new(
                -15.0 * scx_num::fmath::cos(t),
                -15.0 * scx_num::fmath::sin(t),
                10.0,
            )),
            near(Point3::new(0.0, 0.0, 5.0)),
        ];
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 1.0])), None);
        let s = planned(&b, &asks(&e, &[2.0, 2.0, 1.5])).unwrap();
        assert_eq!(s.first, vec![e[2]]);
    }
}
