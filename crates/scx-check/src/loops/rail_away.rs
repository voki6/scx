// Written for solidcorex. Apache-2.0.
//! Separation of a short Bezier edge and an incident piecewise Bezier rail.
//! Keep the independent overlap test. A complete strict plane separation
//! above the sum of reaches is required outside the two endpoint balls.
use super::{Budget, Curve, Ivl, Pair, Vec3, along};
type X = Vec3<Ivl>;
type Row = (X, Ivl);
fn iv(x: f64) -> Ivl {
    Ivl::from(x)
}
fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
// Keep [s,1] in original order, require all controls of the omitted
// interval [0,s] in the endpoint ball if that interval is part of the edge.
pub(super) fn cut(row: &mut [Row], s: Ivl, ball: Option<(X, f64)>) -> Option<Vec<Row>> {
    if !(s.lo >= 0. && s.hi <= 1.) {
        return None;
    }
    let mut out = Vec::with_capacity(row.len());
    let mut end = row.len();
    while end > 0 {
        if let Some((q, limit)) = ball {
            let (p, w) = *row.first()?;
            if !(w.lo > 0. && (p / w - q).norm().hi <= limit) {
                return None;
            }
        }
        out.push(*row.get(end - 1)?);
        for j in 0..end - 1 {
            let ((p, w), (q, v)) = (*row.get(j)?, *row.get(j + 1)?);
            *row.get_mut(j)? = (p * (iv(1.) - s) + q * s, w * (iv(1.) - s) + v * s);
        }
        end -= 1;
    }
    out.reverse();
    Some(out)
}
fn dir(q: &[Row]) -> Option<Vec3> {
    let (p, w) = *q.first()?;
    let (r, s) = *q.get(1)?;
    let d = (r / s - p / w).map(Ivl::mid) * (q.len() - 1) as f64 * (s.mid() / w.mid());
    d.normalized().map(|_| d)
}
fn trim(q: &mut [Row], d: Vec3, center: X, limit: f64) -> Option<Vec<Row>> {
    let t = (0.8 * limit / d.length()).min(0.25);
    cut(q, iv(t), Some((center, limit)))
}
pub(super) fn clear(pair: &Pair<'_, '_>, budget: &mut Budget) -> Option<()> {
    let joint = pair.joint;
    let mut hits = joint.into_iter().enumerate().flat_map(|(j, row)| {
        row.into_iter()
            .enumerate()
            .filter_map(move |(k, hit)| hit.then_some((j, k)))
    });
    let (mut u, mut v) = hits.next()?;
    if hits.next().is_some() {
        return None;
    }
    let (mut rail, mut other) = (pair.a, pair.b);
    if rail.spans.count() == 1 {
        std::mem::swap(&mut rail, &mut other);
        std::mem::swap(&mut u, &mut v);
    }
    if rail.spans.count() < 2 || other.spans.count() != 1 {
        return None;
    }
    let (Curve::Nurbs(p), Curve::Nurbs(q)) = (rail.curve, other.curve) else {
        return None;
    };
    let (k, d, m) = (p.knots(), p.degree(), p.points().len());
    let h = q.degree();
    let (low, high) = (*k.get(d)?, *k.get(m)?);
    if d == 0
        || d > 16
        || h == 0
        || h > 8
        || q.points().len() != h + 1
        || p.weights().is_some()
        || p.knot_vector().is_periodic()
        || q.knot_vector().is_periodic()
        || !q.knots().get(..=h)?.iter().all(|&x| x == other.lo)
        || !q.knots().get(h + 1..)?.iter().all(|&x| x == other.hi)
        || rail.lo < low
        || rail.hi > high
        || rail.lo.partial_cmp(&rail.hi) != Some(core::cmp::Ordering::Less)
        || m > 4096
        || !(m - 1).is_multiple_of(d)
        || !k.get(..=d)?.iter().all(|&t| t == low)
        || !k.get(m..)?.iter().all(|&t| t == high)
    {
        return None;
    }
    budget.charge(2 + (m / 64) as u64).ok()?;
    let origin = rail.curve.point(rail.end(u)).to_vec().map(iv);
    let other_end = other.curve.point(other.end(v)).to_vec().map(iv) - origin;
    let at = rail.end(u);
    let index = if u == 0 {
        k.partition_point(|&x| x <= at).checked_sub(1)?
    } else {
        k.partition_point(|&x| x < at).checked_sub(1)?
    };
    let first = index.checked_sub(d)?;
    let (lo, hi) = (*k.get(index)?, *k.get(index + 1)?);
    if !(lo < hi && first.is_multiple_of(d)) {
        return None;
    }
    let mut part = p
        .points()
        .get(first..=index)?
        .iter()
        .map(|&x| (vec(x) - origin, iv(1.)))
        .collect::<Vec<_>>();
    if u == 1 {
        part.reverse();
    }
    let t = if u == 0 {
        iv(at) - iv(lo)
    } else {
        iv(hi) - iv(at)
    };
    let mut head = if at == if u == 0 { lo } else { hi } {
        part
    } else {
        cut(&mut part, t / (iv(hi) - iv(lo)), None)?
    };
    let mut face = q
        .points()
        .iter()
        .enumerate()
        .map(|(j, &pt)| {
            let x = vec(pt) - origin;
            if let Some(weights) = q.weights() {
                let w = iv(*weights.get(j)?);
                if !(w.lo > 0. && w.is_finite()) {
                    return None;
                }
                let stored = vec(*q.weighted_points()?.get(j)?) - origin * w;
                let raw = x * w;
                Some((
                    X::new(
                        raw.x.hull(stored.x),
                        raw.y.hull(stored.y),
                        raw.z.hull(stored.z),
                    ),
                    w,
                ))
            } else {
                Some((x, iv(1.)))
            }
        })
        .collect::<Option<Vec<Row>>>()?;
    if v == 1 {
        face.reverse();
    }
    let (a, b) = (dir(&head)?, dir(&face)?);
    let normal = (a.normalized()?.as_vec() - b.normalized()?.as_vec())
        .normalized()?
        .as_vec();
    let first_part = trim(&mut head, a, vec([0.; 3]), pair.end)?;
    let second = trim(&mut face, b, other_end, pair.end)?;
    let dot = |&(x, w): &Row| along(normal, x) / w;
    let r = second.iter().map(dot).reduce(Ivl::hull)?;
    let s = first_part.iter().map(dot).reduce(Ivl::hull)?;
    let tol = (normal.map(iv).norm() * iv(pair.allowed)).hi;
    if !(tol.is_finite() && s.is_finite() && r.is_finite() && (s - r).lo > tol) {
        return None;
    }
    let qo = second
        .iter()
        .map(|&(x, w)| x / w)
        .reduce(|x, y| X::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z)))?;
    for start in (0..m - 1).step_by(d) {
        let end = start + d;
        let (lower, upper) = (*k.get(end)?, *k.get(end + 1)?);
        if !(lower < upper && k.get(end + 1..=end + d)?.iter().all(|&x| x == upper)) {
            return None;
        }
        if start == first || lower >= rail.hi || upper <= rail.lo {
            continue;
        }
        let mut bound = None;
        for &pt in p.points().get(start..=end)? {
            let x = vec(pt) - origin;
            bound = Some(bound.map_or(x, |y: X| {
                X::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z))
            }));
        }
        let dist = bound? - qo;
        if dist.x.mig() > pair.allowed || dist.y.mig() > pair.allowed || dist.z.mig() > pair.allowed
        {
            continue;
        }
        for &pt in p.points().get(start..=end)? {
            let val = along(normal, vec(pt) - origin) - r;
            if !(val.is_finite() && val.lo > tol) {
                return None;
            }
        }
    }
    Some(())
}
