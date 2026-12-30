// Written for solidcorex. Apache-2.0.
//! Fast certificates on long spline contours. Reuse whole-span bounds from
//! the check rather than generating trimmed Bernstein nets at every split.
use super::{Bound, Budget, Ivl, Pair, Piece, gap, side};

/// If both ends are paired one-to-one the only possible overlap run is a
/// whole edge. One point provably further than "same" from the other edge
/// rules this out. Use an entire interior span to avoid pointwise decisions.
fn leaves(a: &Bound<'_>, b: &Bound<'_>, same: f64, work: &mut u64) -> Option<()> {
    let (lo, hi) = a.spans.split(a.lo, a.hi)?;
    if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    let sample = a.spans.jet(lo, hi).point;
    *work += 1;
    let mut stack = vec![(b.lo, b.hi)];
    while let Some((l, h)) = stack.pop() {
        *work += 1;
        if *work > 32 {
            return None;
        }
        if gap(&sample, &b.spans.jet(l, h).point) > same {
            continue;
        }
        let (m, _) = b.spans.split(l, h)?;
        stack.extend([(l, m), (m, h)]);
    }
    Some(())
}
pub(super) fn lens(pair: &Pair<'_, '_>, budget: &mut Budget) -> Option<()> {
    let pair_ends = matches!(
        pair.joint,
        [[false, true], [true, false]] | [[true, false], [false, true]]
    );
    if !pair_ends || pair.a.spans.count().min(pair.b.spans.count()) < 4 || budget.remaining() < 100
    {
        return None;
    }
    let mut work = 0;
    let left = leaves(pair.a, pair.b, pair.same, &mut work)
        .and_then(|()| leaves(pair.b, pair.a, pair.same, &mut work));
    budget.charge(work).ok()?;
    left?;
    clear(pair, pair.a.whole(), pair.b.whole(), budget)
}
/// Opposing chords have |A - B| >= max(|A|, |B|). Thus if two points
/// are at most "allowed" apart, both arms end inside the joint limit,
/// including any discrepancy between the stored vertex estimates.
fn endpoints_close(pair: &Pair<'_, '_>, i: usize, j: usize) -> bool {
    let (a, b) = (pair.a, pair.b);
    let (s, t) = (a.end(i), b.end(j));
    if std::ptr::eq(a.curve, b.curve) && s == t {
        return true;
    }
    let delta = (a.curve.point_over(Ivl::from(s)) - b.curve.point_over(Ivl::from(t))).norm();
    delta.is_finite() && (delta + Ivl::from(pair.allowed)).hi <= pair.end
}
/// Partition the whole parameter rectangle on knots. Each leaf must satisfy
/// exactly the same strict box or shared-chord proof as `Pair::search`. If
/// either enclosure is too wide, defer the whole pair to the regular search.
pub(super) fn clear(pair: &Pair<'_, '_>, a: Piece, b: Piece, budget: &mut Budget) -> Option<()> {
    if pair.a.spans.count().max(pair.b.spans.count()) < 4 || budget.remaining() < 64 {
        return None;
    }
    let mut stack = vec![(a, b)];
    let mut work = 0;
    while let Some((p, q)) = stack.pop() {
        work += 1;
        if work > 64 {
            return None;
        }
        budget.charge(1).ok()?;
        if gap(&p.p, &q.p) > pair.allowed {
            continue;
        }
        let mut joint = None;
        let mut count = 0;
        for (i, &e) in p.ends.iter().enumerate() {
            for (j, &f) in q.ends.iter().enumerate() {
                if e && f && *pair.joint.get(i)?.get(j)? {
                    joint = Some((i, j));
                    count += 1;
                }
            }
        }
        if let (Some((i, j)), 1) = (joint, count) {
            let dot = p.chord.dot(q.chord);
            let against = if i == j { dot.hi < 0. } else { dot.lo > 0. };
            if against && endpoints_close(pair, i, j) {
                continue;
            }
        }
        let split = |e: &Bound<'_>, v: &Piece| {
            let (m, _) = e.spans.split(v.lo, v.hi)?;
            Some([
                e.piece(v.lo, m, [v.ends[0], false], v.cuts + 1),
                e.piece(m, v.hi, [false, v.ends[1]], v.cuts + 1),
            ])
        };
        let left = || split(pair.a, &p).map(|[a, b]| [(a, q), (b, q)]);
        let right = || split(pair.b, &q).map(|[a, b]| [(p, a), (p, b)]);
        let next = if side(&p.p) > side(&q.p) {
            left().or_else(right)
        } else {
            right().or_else(left)
        }?;
        stack.extend(next);
    }
    Some(())
}
