// Written for solidcorex. Apache-2.0.
//! Strict separation of the two opposite boundary curves of a NURBS surface.
//! No sampling. Positive-weight B-spline spans stay inside the convex hull of
//! their active controls. The direction is heuristic; the inequality is not.
use scx_num::{consts::EPS_LEN, interval::Ivl, vector3d::Vec3};
use scx_nurbs::NurbsCurve;
type P = Vec3<Ivl>;
fn i(x: f64) -> Ivl {
    Ivl::from(x)
}
fn hull(a: P, b: P) -> P {
    P::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn controls(n: &NurbsCurve<3>) -> Option<Vec<P>> {
    if n.degree() == 0
        || n.degree() > 32
        || n.points().len() > 8192
        || n.weights().is_some() != n.weighted_points().is_some()
    {
        return None;
    }
    n.points()
        .iter()
        .enumerate()
        .map(|(j, &p)| {
            let raw = Vec3::from_array(p).map(i);
            if !p.iter().all(|x| x.is_finite()) {
                return None;
            }
            let Some(h) = n.weighted_points() else {
                return Some(raw);
            };
            let w = *n.weights()?.get(j)?;
            if !(w.is_finite() && w > 0.) {
                return None;
            }
            let q = hull(raw, Vec3::from_array(*h.get(j)?).map(i) / i(w));
            (q.x.is_finite() && q.y.is_finite() && q.z.is_finite()).then_some(q)
        })
        .collect()
}
fn box_gap(a: P, b: P, tol: f64) -> bool {
    let away = |x: Ivl, y: Ivl| (x.hi + tol).next_up() < y.lo || (y.hi + tol).next_up() < x.lo;
    away(a.x, b.x) || away(a.y, b.y) || away(a.z, b.z)
}
fn mid(p: P) -> Vec3 {
    p.map(Ivl::mid)
}
fn separate(a: &[P], b: &[P], tol: f64) -> bool {
    let (Some(&l), Some(&r), Some(&u), Some(&v)) = (a.first(), b.first(), a.last(), b.last())
    else {
        return false;
    };
    let left = mid(l);
    let right = mid(r);
    let d = mid(u) - left;
    let e = mid(v) - right;
    let f = right - left;
    let side = |n: Vec3| {
        let x = n.map(i);
        let size = x.dot(x);
        if !(size.is_finite() && size.lo > 0.) {
            return false;
        }
        let mut hi = f64::NEG_INFINITY;
        for &p in a {
            let d = p.dot(x);
            if !d.is_finite() {
                return false;
            }
            hi = hi.max(d.hi);
        }
        let mut lo = f64::INFINITY;
        for &p in b {
            let d = p.dot(x);
            if !d.is_finite() {
                return false;
            }
            lo = lo.min(d.lo);
        }
        let gap = i(lo) - i(hi);
        gap.is_finite() && gap.lo > 0. && gap.square().lo > (size * i(tol).square()).hi
    };
    let cross = d.cross(e);
    side(d.cross(f).cross(d))
        || side(f)
        || side(e.cross(f).cross(e))
        || side(if cross.dot(f) > 0. { cross } else { -cross })
}
struct Span<'a> {
    bound: P,
    p: &'a [P],
}
fn spans<'a>(n: &NurbsCurve<3>, q: &'a [P]) -> Option<Vec<Span<'a>>> {
    let d = n.degree();
    let k = n.knots();
    let mut out = Vec::new();
    for j in d..q.len() {
        if k.get(j)? < k.get(j + 1)? {
            let p = q.get(j - d..=j)?;
            out.push(Span {
                bound: p.iter().copied().reduce(hull)?,
                p,
            });
        }
    }
    (!out.is_empty()).then_some(out)
}
pub(super) fn proved(a: &NurbsCurve<3>, b: &NurbsCurve<3>, section: f64) -> Option<()> {
    let x = controls(a)?;
    let y = controls(b)?;
    let p = x.iter().copied().reduce(hull)?;
    let q = y.iter().copied().reduce(hull)?;
    let bb = hull(p, q);
    // The span-by-span comparison uses EPS_LEN times one plus the
    // largest extent of either side. The entire control hull encloses
    // every span, including all convex knot insertions.
    let width = |x: Ivl| (i(x.hi) - i(x.lo)).hi;
    let extent = width(bb.x).max(width(bb.y)).max(width(bb.z));
    let tol = section.max((i(EPS_LEN) * (i(1.) + i(extent))).hi);
    if !(extent.is_finite() && tol.is_finite() && tol > 0.) {
        return None;
    }
    if box_gap(p, q, tol) || separate(&x, &y, tol) {
        return Some(());
    }
    let u = spans(a, &x)?;
    let v = spans(b, &y)?;
    // Visit pairs of parameter blocks before individual spans. Each
    // parent is a union of certified boxes, never a fitted approximation.
    // Charge even empty block pairs to the original comparison limit.
    let mut left = 65536usize;
    if u.len().saturating_mul(v.len()) <= 1024 {
        for s in &u {
            for t in &v {
                if !box_gap(s.bound, t.bound, tol) && !separate(s.p, t.p, tol) {
                    return None;
                }
            }
        }
        return Some(());
    }
    let a = Hierarchy::new(&u)?;
    let b = Hierarchy::new(&v)?;
    a.away(1, &b, 1, tol, &mut left)
}

struct Hierarchy<'a> {
    spans: &'a [Span<'a>],
    boxes: Vec<P>,
}

impl<'a> Hierarchy<'a> {
    // All leaves appear once. The implicit heap also works for spans
    // whose count is not a power of two.
    fn new(spans: &'a [Span<'a>]) -> Option<Self> {
        let n = spans.len();
        let mut boxes = vec![spans.first()?.bound; n];
        boxes.extend(spans.iter().map(|s| s.bound));
        for j in (1..n).rev() {
            let parent = hull(*boxes.get(2 * j)?, *boxes.get(2 * j + 1)?);
            *boxes.get_mut(j)? = parent;
        }
        Some(Self { spans, boxes })
    }

    fn away(&self, a: usize, other: &Self, b: usize, tol: f64, left: &mut usize) -> Option<()> {
        *left = left.checked_sub(1)?;
        let x = *self.boxes.get(a)?;
        let y = *other.boxes.get(b)?;
        if box_gap(x, y, tol) {
            return Some(());
        }
        let na = self.spans.len();
        let nb = other.spans.len();
        if a >= na && b >= nb {
            return separate(self.spans.get(a - na)?.p, other.spans.get(b - nb)?.p, tol)
                .then_some(());
        }
        let width = |p: P| (p.x.hi - p.x.lo).max(p.y.hi - p.y.lo).max(p.z.hi - p.z.lo);
        if a < na && (b >= nb || width(x) >= width(y)) {
            self.away(2 * a, other, b, tol, left)?;
            self.away(2 * a + 1, other, b, tol, left)
        } else {
            self.away(a, other, 2 * b, tol, left)?;
            self.away(a, other, 2 * b + 1, tol, left)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    fn line(n: usize, dy: f64, corner: Option<usize>) -> NurbsCurve<3> {
        let knots = std::iter::once(0.)
            .chain((0..=n).map(|j| j as f64))
            .chain(std::iter::once(n as f64))
            .collect();
        let points = (0..=n)
            .map(|j| {
                let x = j as f64;
                let y = if Some(j) == corner { 0. } else { dy };
                [x, if j % 2 == 0 { y } else { y + 1. }, 0.]
            })
            .collect();
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
    }
    #[test]
    fn large_non_power_of_two_boundaries_need_all_leaf_pairs() {
        let a = line(317, 0., None);
        let b = line(317, 0.5, None);
        assert!(proved(&a, &b, 0.01).is_some());
        assert!(proved(&b, &a, 0.01).is_some());
        for j in [0, 1, 7, 128, 255, 316, 317] {
            let crossing = line(317, 0.5, Some(j));
            assert!(proved(&a, &crossing, 0.01).is_none());
            assert!(proved(&crossing, &a, 0.01).is_none());
        }
        assert!(proved(&a, &line(317, 0.001, None), 0.01).is_none());
        let x = controls(&a).unwrap();
        let y = controls(&b).unwrap();
        let u = spans(&a, &x).unwrap();
        let v = spans(&b, &y).unwrap();
        let h = Hierarchy::new(&u).unwrap();
        let k = Hierarchy::new(&v).unwrap();
        let mut left = 1;
        assert!(h.away(1, &k, 1, 0.01, &mut left).is_none());
        assert_eq!(left, 0);
    }
}
