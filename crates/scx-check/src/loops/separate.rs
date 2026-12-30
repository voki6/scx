// Written for solidcorex. Apache-2.0.
//! Each polynomial B-spline span lies in the convex hull of its
//! active controls, including when a trim clips the span. Try the
//! segment-to-segment direction as a separating plane. Its construction
//! is only a guess; the proof uses outward-rounded interval projections.
use super::{Bound, Budget, Curve, Ivl, Vec3, along};

struct Hull<'a> {
    p: &'a [[f64; 3]],
    knots: &'a [f64],
    start: f64,
    end: f64,
    lo: [f64; 3],
    hi: [f64; 3],
}
impl Hull<'_> {
    fn separated(&self, other: &Self, allow: f64) -> bool {
        for ((lo, hi), (other_lo, other_hi)) in self
            .lo
            .into_iter()
            .zip(self.hi)
            .zip(other.lo.into_iter().zip(other.hi))
        {
            if super::round_down(lo - other_hi) > allow || super::round_down(other_lo - hi) > allow
            {
                return true;
            }
        }
        let ends = |s: &Self| {
            let a = Vec3::from_array(*s.p.first()?);
            Some((a, Vec3::from_array(*s.p.last()?) - a))
        };
        let (Some((a, t)), Some((b, u))) = (ends(self), ends(other)) else {
            return false;
        };
        let gap = |v: Vec3, w: Vec3| {
            let h = w.dot(w);
            if h > 0. {
                v - w * (v.dot(w) / h).clamp(0., 1.)
            } else {
                v
            }
        };
        let v = a - b;
        let mut dir = gap(v, u);
        for d in [gap(v + t, u), gap(-v, t), gap(u - v, t)] {
            if d.dot(d) < dir.dot(dir) {
                dir = d;
            }
        }
        let proof = |axis: Vec3| {
            let bound = axis.map(Ivl::from).norm() * Ivl::from(allow);
            if !bound.is_finite() {
                return false;
            }
            let project = |h: &Self| {
                h.p.iter()
                    .map(|&q| along(axis, Vec3::from_array(q).map(Ivl::from) - a.map(Ivl::from)))
                    .reduce(Ivl::hull)
            };
            let (Some(x), Some(y)) = (project(self), project(other)) else {
                return false;
            };
            x.is_finite() && y.is_finite() && ((x - y).lo > bound.hi || (y - x).lo > bound.hi)
        };
        proof(dir) || proof(t.cross(u))
    }
}
fn hulls<'a>(e: &Bound<'a>) -> Option<Vec<Hull<'a>>> {
    let Curve::Nurbs(n) = e.curve else {
        return None;
    };
    if n.is_rational()
        || n.knot_vector().is_periodic()
        || e.lo < n.domain().min()
        || e.hi > n.domain().max()
        || e.lo >= e.hi
        || n.degree() > 16
    {
        return None;
    }
    let mut out = Vec::new();
    let k = n.knots();
    let start = k.partition_point(|x| *x <= e.lo).checked_sub(1)?;
    for (i, &[from, to]) in k.array_windows::<2>().enumerate().skip(start) {
        if from >= e.hi {
            break;
        }
        if from == to {
            continue;
        }
        let p = n.points().get(i.checked_sub(n.degree())?..=i)?;
        let mut lo = *p.first()?;
        let mut hi = lo;
        for q in p {
            for ((l, h), &v) in lo.iter_mut().zip(&mut hi).zip(q) {
                if !v.is_finite() {
                    return None;
                }
                *l = l.min(v);
                *h = h.max(v);
            }
        }
        out.push(Hull {
            p,
            lo,
            hi,
            knots: k.get(i - n.degree()..)?,
            start: from.max(e.lo),
            end: to.min(e.hi),
        });
    }
    (out.len() == e.spans.count()).then_some(out)
}
pub(super) fn disjoint(
    a: &Bound<'_>,
    b: &Bound<'_>,
    allowed: f64,
    budget: &mut Budget,
) -> Option<()> {
    if a.ends.iter().any(|e| b.ends.contains(e)) {
        return None;
    }
    if a.spans.separated(&b.spans, allowed, budget).is_some() {
        return Some(());
    }
    let (n, m) = (a.spans.count(), b.spans.count());
    if n.max(m) < 3 || n.checked_mul(m)? > 16384 {
        return None;
    }
    // The full-span tree is built by bounds(). Try at most a
    // fixed number of restricted nodes before the ordinary solver.
    let cost = (2 + (n + m) / super::BLOCK + n * m / 64) as u64;
    budget.charge(cost).ok()?;
    let mut room = budget.remaining().min(192);
    let initial = room;
    let (left, right) = (hulls(a)?, hulls(b)?);
    let answer = (|| {
        for l in &left {
            for r in &right {
                if l.separated(r, allowed) {
                    continue;
                }
                room = room.checked_sub(2)?;
                sided(&polar(l)?, &polar(r)?, allowed, &mut room, 10)?;
            }
        }
        Some(())
    })();
    budget.charge(initial - room).ok()?;
    answer
}
type V = Vec3<Ivl>;

/// Polar form on one nonempty span. The j-th Bezier control uses p-j
/// copies of the lower limit and j of the upper limit. Each denominator
/// straddles the span. Clamping the coefficient to [0,1] follows from
/// the knot ordering, even at a maximally repeated knot.
fn polar(h: &Hull<'_>) -> Option<Vec<V>> {
    let p = h.p.len() - 1;
    let mut out = Vec::with_capacity(p + 1);
    for j in 0..=p {
        let mut row: Vec<_> =
            h.p.iter()
                .map(|&v| Vec3::from_array(v).map(Ivl::from))
                .collect();
        for r in 1..=p {
            let t = if r <= p - j { h.start } else { h.end };
            for i in (r..=p).rev() {
                let a = *h.knots.get(i)?;
                let b = *h.knots.get(i + p - r + 1)?;
                if !(a <= t && t <= b && a < b) {
                    return None;
                }
                let [prev, next] = row.get_mut(i - 1..=i)? else {
                    return None;
                };
                if t == a {
                    *next = *prev;
                    continue;
                }
                if t == b {
                    continue;
                }
                let f = (Ivl::from(t) - Ivl::from(a)) / (Ivl::from(b) - Ivl::from(a));
                if !f.is_finite() {
                    return None;
                }
                *next = *prev + (*next - *prev) * f;
            }
        }
        out.push(*row.get(p)?);
    }
    Some(out)
}
fn sided(a: &[V], b: &[V], allowed: f64, left: &mut u64, depth: u8) -> Option<()> {
    *left = left.checked_sub(1)?;
    let v = a.first()?.map(Ivl::mid);
    let u = b.first()?.map(Ivl::mid);
    let d = a.last()?.map(Ivl::mid) - v;
    let e = b.last()?.map(Ivl::mid) - u;
    let f = u - v;
    let proved = |axis: Vec3| {
        let limit = axis.map(Ivl::from).norm() * Ivl::from(allowed);
        if !limit.is_finite() {
            return false;
        }
        let project = |h: &[V]| {
            h.iter()
                .map(|&q| along(axis, q - v.map(Ivl::from)))
                .reduce(Ivl::hull)
        };
        let (Some(x), Some(y)) = (project(a), project(b)) else {
            return false;
        };
        x.is_finite() && y.is_finite() && ((x - y).lo > limit.hi || (y - x).lo > limit.hi)
    };
    if proved(d.cross(f).cross(d)) || proved(e.cross(f).cross(e)) || proved(f) || proved(d.cross(e))
    {
        return Some(());
    }
    if depth == 0 {
        return None;
    }
    let (a, b) = if d.dot(d) >= e.dot(e) { (a, b) } else { (b, a) };
    let mut q = a.to_vec();
    let mut r = vec![*q.first()?];
    for n in (1..q.len()).rev() {
        for j in 0..n {
            let [a, b] = q.get_mut(j..=j + 1)? else {
                return None;
            };
            *a = (*a + *b) * Ivl::from(0.5);
        }
        r.push(*q.first()?);
    }
    sided(&r, b, allowed, left, depth - 1)?;
    sided(&q, b, allowed, left, depth - 1)
}
