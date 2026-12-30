// Written for solidcorex. Apache-2.0.
//! Strict lift bound for an affine pcurve. Intersect each edge span with
//! every knot cell the trace can visit. Express both homogeneous images
//! there in a common variable. Endpoint rounding can add tiny overlapping
//! spans but cannot open a hole. All unsuccessful proofs remain unknown.
use super::{Budget, I, NurbsSurface, Stop, ii};
use scx_brep::UseGeom;
use scx_curve::Curve2;
use scx_num::vector3d::Vec3;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::ParamAxis::{U, V};

type H = [I; 4];
fn choose(n: usize, k: usize) -> I {
    // The total surface degree and the edge degree are each at most
    // 16. Every factor and binomial coefficient is exactly representable.
    let mut b = 1u64;
    for i in 1..=k.min(n - k) {
        b = b * (n + 1 - i) as u64 / i as u64;
    }
    ii(b as f64)
}
fn local(p: [f64; 3], hp: [f64; 3], w: f64, o: [f64; 3]) -> H {
    let w = ii(w);
    let mut out = [w; 4];
    for (((x, h), v), at) in out.iter_mut().zip(hp).zip(p).zip(o) {
        *x = (ii(h) - ii(at) * w).hull((ii(v) - ii(at)) * w);
    }
    out
}
#[derive(Clone, Copy)]
struct Span<'a> {
    k: &'a [f64],
    i: usize,
    p: usize,
}
fn blend(row: &mut [H], i: usize, t: I) -> Option<()> {
    let h = ii(1.) - t;
    let x = *row.get(i - 1)?;
    for (a, b) in row.get_mut(i)?.iter_mut().zip(x) {
        *a = h * b + t * *a;
    }
    Some(())
}
impl Span<'_> {
    // Retain the last de Boor point at each level r of insertion at
    // a. It is the blossom at r copies of a and the first p-r knots
    // to the right of this span. The second triangle replaces those
    // remaining knots by b one at a time. Both triangles take O(p²).
    fn triangles(self, a: I, b: I, base: &[H]) -> Option<Vec<H>> {
        let p = self.p;
        let mut q = base.to_vec();
        let mut side = vec![[ii(0.); 4]; p + 1];
        *side.last_mut()? = *q.last()?;
        for r in 1..=p {
            for j in (r..=p).rev() {
                let x = ii(*self.k.get(self.i - p + j)?);
                let d = ii(*self.k.get(self.i + j + 1 - r)?) - x;
                if !d.is_finite() || d.lo <= 0. {
                    return None;
                }
                blend(&mut q, j, (a - x) / d)?;
            }
            *side.get_mut(p - r)? = *q.last()?;
        }
        for r in 1..=p {
            for j in (r..=p).rev() {
                let d = ii(*self.k.get(self.i + j + 1 - r)?) - a;
                if !d.is_finite() || d.lo <= 0. {
                    return None;
                }
                blend(&mut side, j, (b - a) / d)?;
            }
        }
        Some(side)
    }

    // Boehm/de Boor blossom over a single span. The Bernstein
    // coefficient with index j uses p-j left and j right arguments.
    fn apply(self, a: I, b: I, j: usize, base: &[H]) -> Option<H> {
        let mut q = [[ii(0.); 4]; 17];
        let p = self.p;
        if p >= q.len() || j > p || base.len() != p + 1 {
            return None;
        }
        q.get_mut(..=p)?.copy_from_slice(base);
        for r in 1..=p {
            let x = if r <= p - j { a } else { b };
            for l in (r..=p).rev() {
                let u = ii(*self.k.get(self.i - p + l)?);
                let d = ii(*self.k.get(self.i + 1 + l - r)?) - u;
                if !d.is_finite() || d.lo <= 0. {
                    return None;
                }
                let t = (x - u) / d;
                blend(&mut q, l, t)?;
            }
        }
        q.get(p).copied()
    }
    fn cut(self, a: I, b: I, base: &[H]) -> Option<Vec<H>> {
        if a == ii(*self.k.get(self.i)?)
            && b == ii(*self.k.get(self.i + 1)?)
            && *self.k.get(self.i + 1 - self.p)? == *self.k.get(self.i)?
            && *self.k.get(self.i + self.p)? == *self.k.get(self.i + 1)?
        {
            return Some(base.to_vec());
        }
        // Start from the end further from the right knot. If its
        // interval touches the knot, use the direct polar form.
        if self.p > 2 {
            let reverse = a.lo > b.lo;
            let (x, y) = if reverse { (b, a) } else { (a, b) };
            if let Some(mut out) = self.triangles(x, y, base) {
                if reverse {
                    out.reverse();
                }
                return Some(out);
            }
        }
        (0..=self.p).map(|j| self.apply(a, b, j, base)).collect()
    }
}
// Coefficients of P(u(t),v(t)) are obtained by symmetrizing
// the independent blossoms over all p+q endpoint assignments.
fn surface(n: &NurbsSurface<3>, z: [Span; 2], l: [I; 2], h: [I; 2], o: [f64; 3]) -> Option<Vec<H>> {
    let [u, v] = z;
    let d = u.p + v.p;
    let mut cols = Vec::new();
    for j in v.i - v.p..=v.i {
        let mut base = Vec::new();
        for i in u.i - u.p..=u.i {
            let w = match n.weights() {
                Some(g) => *g.get(i, j)?,
                None => 1.,
            };
            let pp = *n.points().get(i, j)?;
            let hp = *n
                .weighted_points()
                .unwrap_or_else(|| n.points())
                .get(i, j)?;
            base.push(local(pp, hp, w, o));
        }
        cols.push(u.cut(l[0], h[0], &base)?);
    }
    let mut out = vec![[ii(0.); 4]; d + 1];
    for i in 0..=u.p {
        let row = cols
            .iter()
            .map(|c| c.get(i).copied())
            .collect::<Option<Vec<_>>>()?;
        for (j, a) in v.cut(l[1], h[1], &row)?.into_iter().enumerate() {
            let scale = choose(u.p, i) * choose(v.p, j) / choose(d, i + j);
            for (v, z) in out.get_mut(i + j)?.iter_mut().zip(a) {
                *v = *v + z * scale;
            }
        }
    }
    Some(out)
}
// Both weights must be positive. Taking the maximum over
// homogeneous residual coefficients is valid at every parameter.
fn error(a: &[H], b: &[H]) -> Option<f64> {
    let (p, q) = (a.len() - 1, b.len() - 1);
    let mut worst = 0f64;
    for k in 0..=p + q {
        let mut z = [ii(0.); 3];
        let mut w = ii(0.);
        for i in k.saturating_sub(q)..=k.min(p) {
            let j = k - i;
            let x = *a.get(i)?;
            let y = *b.get(j)?;
            let scale = choose(p, i) * choose(q, j);
            if !(x[3].lo > 0. && y[3].lo > 0.) {
                return None;
            }
            for ((r, a), b) in z.iter_mut().zip(x).zip(y) {
                *r = *r + (a * y[3] - b * x[3]) * scale;
            }
            w = w + x[3] * y[3] * scale;
        }
        if !(w.is_finite() && w.lo > 0.) {
            return None;
        }
        let e = Vec3::from_array(z).norm() / w;
        if !e.is_finite() {
            return None;
        }
        worst = worst.max(e.hi);
    }
    Some(worst)
}
fn cells(k: &[f64], p: usize, a: I, b: I) -> Option<Vec<(Span<'_>, I)>> {
    let mut jobs = vec![];
    let d = b - a;
    if !(a.is_finite() && b.is_finite() && d.is_finite()) {
        return None;
    }
    let last = k.len() - p - 2;
    let first = k
        .partition_point(|&x| x < a.lo.min(b.lo))
        .saturating_sub(1)
        .clamp(p, last);
    let end = k
        .partition_point(|&x| x <= a.hi.max(b.hi))
        .saturating_sub(1)
        .clamp(p, last);
    for i in first..=end {
        if *k.get(i)? >= *k.get(i + 1)? {
            continue;
        }
        let mut lo = 0f64;
        let mut hi = 1f64;
        if d.mig() > 0. {
            let x = (ii(*k.get(i)?) - a) / d;
            let y = (ii(*k.get(i + 1)?) - a) / d;
            if !x.is_finite() || !y.is_finite() {
                return None;
            }
            if d.lo > 0. {
                if i != p {
                    lo = lo.max(x.lo);
                }
                if i != last {
                    hi = hi.min(y.hi);
                }
            } else {
                if i != last {
                    lo = lo.max(y.lo);
                }
                if i != p {
                    hi = hi.min(x.hi);
                }
            }
        }
        if lo <= hi {
            jobs.push((Span { k, i, p }, I::new(lo, hi)));
        }
    }
    (!jobs.is_empty()).then_some(jobs)
}
pub(super) fn upper(
    n: &NurbsSurface<3>,
    c: &NurbsCurve<3>,
    geom: &UseGeom,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let UseGeom::Pcurve {
        curve: pc,
        interval: t,
    } = geom
    else {
        return None;
    };
    match pc {
        Curve2::Line(_) => (),
        Curve2::Nurbs(l)
            if l.degree() == 1
                && l.weights().is_none()
                && l.points().len() == 2
                && l.knot_vector().is_clamped()
                && l.domain().min() <= t.min()
                && t.max() <= l.domain().max() => {}
        _ => return None,
    }
    let p = c.degree();
    if !(limit > 0.
        && limit.is_finite()
        && t.min() < t.max()
        && t.min() >= c.domain().min()
        && t.max() <= c.domain().max()
        && std::ptr::eq(n, n.formula())
        && c.knot_vector().is_clamped()
        && (1..=16).contains(&p)
        && n.degree(U) + n.degree(V) <= 16)
    {
        return None;
    }
    // The homogeneous surface along a straight trim has degree at
    // most du+dv. Leave edges above that degree to the usual direct
    // composition, which avoids extracting elevated controls.
    if p > n.degree(U) + n.degree(V) {
        return None;
    }
    if [U, V].iter().any(|&axis| {
        n.period(axis).is_some() || n.degree(axis) == 0 || !n.knot_vector(axis).is_clamped()
    }) {
        return None;
    }
    if ![U, V].iter().all(|&a| {
        let (lo, hi) = n.knot_vector(a).ends();
        geom.stays(a, lo, true) && geom.stays(a, hi, false)
    }) {
        return None;
    }
    for kv in [c.knot_vector(), n.knot_vector(U), n.knot_vector(V)] {
        stop.check().ok()?;
        let count = kv.knots().len();
        if count > 4096 {
            return None;
        }
        budget.charge(count as u64).ok()?;
        kv.check_continuous().ok()?;
    }
    let k = c.knots();
    let mut max = 0f64;
    let mut left = 128;
    for i in p..c.points().len() {
        let a = k.get(i)?.max(t.min());
        let b = k.get(i + 1)?.min(t.max());
        if a >= b {
            continue;
        }
        stop.check().ok()?;
        let at = |x: f64| {
            let v = pc.enclose_over(x, x);
            [v.x, v.y]
        };
        let l = at(a);
        let h = at(b);
        let jobs = cells(n.knots(U), n.degree(U), l[0], h[0])?;
        let rows = cells(n.knots(V), n.degree(V), l[1], h[1])?;
        if jobs.len().checked_mul(rows.len())? > left {
            return None;
        }
        let o = *c.points().get(i - p)?;
        let mut base = Vec::new();
        for j in i - p..=i {
            let w = match c.weights() {
                Some(w) => *w.get(j)?,
                None => 1.,
            };
            let hp = *c.weighted_points().unwrap_or_else(|| c.points()).get(j)?;
            base.push(local(*c.points().get(j)?, hp, w, o));
        }
        let mut seen = false;
        for &(x, f) in &jobs {
            for &(y, g) in &rows {
                let s0 = f.lo.max(g.lo);
                let s1 = f.hi.min(g.hi);
                if s0 > s1 {
                    continue;
                }
                left -= 1;
                stop.check().ok()?;
                budget.charge(((x.p + 1) * (y.p + 1) + p + 1) as u64).ok()?;
                let ta = if s0 == 0. {
                    a
                } else {
                    (ii(a) + (ii(b) - ii(a)) * ii(s0)).lo.max(a)
                };
                let tb = if s1 == 1. {
                    b
                } else {
                    (ii(a) + (ii(b) - ii(a)) * ii(s1)).hi.min(b)
                };
                if !(ta.is_finite() && tb.is_finite() && ta <= tb) {
                    return None;
                }
                let surf = surface(n, [x, y], at(ta), at(tb), o)?;
                let edge = Span { k, i, p }.cut(ii(ta), ii(tb), &base)?;
                let e = error(&edge, &surf)?;
                if e > limit {
                    return None;
                }
                max = max.max(e);
                seen = true;
            }
        }
        if !seen {
            return None;
        }
    }
    Some(max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::{extent1d::Extent1d, vector2d::Point2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    // At u=v=t the patch lifts to (2t,t+t²,2t²)/(1+t).
    // Independent knots split both chart axes and the spatial curve.
    fn diagonal(
        reverse: bool,
        as_line: bool,
        lift: f64,
        weight: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<f64> {
        let k = |t| KnotVector::new(1, vec![0., 0., t, 1., 1.]).unwrap();
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for u in [0., 0.25, 1.] {
            for v in [0., 0.75, 1.] {
                let x = 2. * u / (1. + u);
                poles.push([x, v, x * v]);
                weights.push(1. + u);
            }
        }
        let w = NurbsSurface::new(
            k(0.25),
            k(0.75),
            Net::new(3, 3, poles).unwrap(),
            Some(Net::new(3, 3, weights).unwrap()),
        )
        .unwrap();
        let mut p = vec![[0., 0., 0.], [2. / 3., 1. / 3., lift], [1., 1., 1.]];
        let mut wt = vec![1., weight, 2.];
        let mut uv = vec![[0., 0.], [1., 1.]];
        if reverse {
            p.reverse();
            wt.reverse();
            uv.reverse();
        }
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            p,
            Some(wt),
        )
        .unwrap()
        .insert_knot(0.5, 1)
        .unwrap();
        let curve = if as_line {
            Curve2::Line(
                scx_curve::Line2::through(Point2::from_array(uv[0]), Point2::from_array(uv[1]))
                    .unwrap(),
            )
        } else {
            Curve2::Nurbs(
                NurbsCurve::new(KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(), uv, None)
                    .unwrap()
                    .into(),
            )
        };
        let geom = UseGeom::Pcurve {
            curve,
            interval: Extent1d::new(0., 1.).unwrap(),
        };
        upper(&w, &c, &geom, 1e-8, budget, stop)
    }
    #[test]
    fn diagonal_across_independent_partitions() {
        for reverse in [false, true] {
            for as_line in [false, true] {
                let stop = Stop::new();
                let check =
                    |lift, wt, b: &mut Budget| diagonal(reverse, as_line, lift, wt, b, &stop);
                let mut b = Budget::unlimited();
                assert!(check(0., 1.5, &mut b).is_some());
                assert!(check(0., 1.5, &mut Budget::new(b.used() - 1)).is_none());
                assert!(check(1e-6, 1.5, &mut Budget::unlimited()).is_none());
                assert!(check(0., 1.51, &mut Budget::unlimited()).is_none());
                stop.set();
                assert!(check(0., 1.5, &mut Budget::unlimited()).is_none());
            }
        }
    }
    #[test]
    fn inserted_controls_match_independent_polar_forms() {
        for p in 3..=16 {
            let k = (0..=2 * p + 1).map(|i| i as f64).collect::<Vec<_>>();
            let span = Span { k: &k, i: p, p };
            let poles = (0..=p)
                .map(|i| [ii((i * i + i % 3) as f64); 4])
                .collect::<Vec<_>>();
            let a = ii(p as f64 + 0.125);
            let b = ii(p as f64 + 0.75);
            for (x, y) in [(a, b), (b, a), (a, a)] {
                let piece = span.cut(x, y, &poles).unwrap();
                for (j, h) in piece.into_iter().enumerate() {
                    let direct = span.apply(x, y, j, &poles).unwrap();
                    for (left, right) in h.into_iter().zip(direct) {
                        assert!(left.is_finite() && left.meet(right).is_some());
                    }
                }
            }
        }
    }
}
