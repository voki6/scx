// Written for solidcorex. Apache-2.0.
//! A polynomial chart trace may cross several knot cells in a span.
//! Keep the spatial and chart images on the same variable in [-1,1].
//! An inconclusive comparison must leave the ordinary search available.
use super::{Budget, D, Encl as E, I, N, NurbsSurface, Stop, U, V, basis, ii};
use scx_num::{extent1d::Extent1d, vector3d::Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::ParamAxis;
pub(super) type Hom = [E; 4];

impl E {
    fn scaled(self, k: I) -> Self {
        Self::coeff(self.0.map(|x| x * k))
    }
    fn at(self, z: I) -> I {
        self.0.iter().rev().fold(ii(0.), |a, x| a * z + *x)
    }
}

// A point at m+h*z with |z|<=1. Both ends are covered even when
// the midpoint rounds away from the centre.
#[derive(Clone, Copy)]
pub(super) struct Piece {
    pub(super) m: f64,
    pub(super) h: I,
}
impl Piece {
    pub(super) fn expand<const L: usize>(
        self,
        k: &[f64],
        i: usize,
        d: usize,
        mut pole: impl FnMut(usize) -> Option<[I; L]>,
    ) -> Option<[E; L]> {
        let mut p = [[ii(0.); N]; L];
        let f = basis(k, i, self.m, d)?;
        for (j, b) in f.iter().take(d + 1).enumerate() {
            let v = pole(i - d + j)?;
            for (row, w) in p.iter_mut().zip(v) {
                for (a, q) in row.iter_mut().zip(b).take(d + 1) {
                    *a = *a + w * *q;
                }
            }
        }
        let mut power = self.h;
        for l in 1..=d {
            for row in &mut p {
                let x = row.get_mut(l)?;
                *x = *x * power;
            }
            power = power * self.h;
        }
        Some(p.map(E::coeff))
    }
}
const WIDE: usize = 16;
// Evaluate each active basis polynomial at the chart polynomial x.
fn weights(k: &[f64], i: usize, p: usize, x: E) -> Option<[E; WIDE]> {
    let zero = E::const_i(ii(0.));
    let mut v = [zero; WIDE];
    *v.get_mut(p)? = E::const_i(ii(1.));
    for r in 1..=p {
        let mut w = [zero; WIDE];
        for j in p + 1 - r..=p {
            let a = i + j - p;
            let lo = ii(*k.get(a)?);
            let d = ii(*k.get(a + r)?) - lo;
            if !d.is_finite() || d.lo <= 0. {
                return None;
            }
            let step = (x - E::const_i(lo)).scaled(ii(1.) / d);
            let old = *v.get(j)?;
            let t = old * step;
            let high = w.get_mut(j)?;
            *high = *high + t;
            let low = w.get_mut(j - 1)?;
            *low = *low + (old - t);
        }
        v = w;
    }
    Some(v)
}
pub(super) fn cells(
    w: &NurbsSurface<3>,
    axis: ParamAxis,
    t: I,
    extend: bool,
) -> Option<Vec<(usize, I)>> {
    let k = w.knot_vector(axis);
    let (a, b) = k.ends();
    if !t.is_finite()
        || ((!extend || w.period(axis).is_some()) && (t.lo < a || t.hi > b))
        || (w.period(axis).is_some()
            && (!w.period_meets_knots(axis) || (w.steps_at_cut(axis) && (t.lo <= a || t.hi >= b))))
    {
        return None;
    }
    let p = k.degree();
    let knots = k.knots();
    let last = knots.len() - p - 2;
    let select = |idx: usize| idx.saturating_sub(1).clamp(p, last);
    // Continuity was checked at every knot. If a nonempty interval
    // only touches a neighbouring cell at an end, the limit from
    // inside already covers the knot. Keep both at a singleton.
    let point = t.lo == t.hi;
    let first = select(knots.partition_point(|&x| x < t.lo || (!point && x == t.lo)));
    let end = select(knots.partition_point(|&x| x < t.hi || (point && x == t.hi)));
    let mut jobs = Vec::new();
    for i in first..=end {
        let x = *knots.get(i)?;
        let y = *knots.get(i + 1)?;
        if x < y {
            if jobs.len() >= WIDE {
                return None;
            }
            // Outside an open domain KnotVector::span continues
            // the first and last polynomials. Never extend across a wrap.
            let lo = if i == p { x.min(t.lo) } else { x };
            let hi = if i == last { y.max(t.hi) } else { y };
            jobs.push((i, t.meet(I::new(lo, hi))?));
        }
    }
    (!jobs.is_empty()).then_some(jobs)
}
fn surface(w: &NurbsSurface<3>, o: [f64; 3], i: usize, j: usize, [u, v]: [E; 2]) -> Option<Hom> {
    let (p, q) = (w.degree(U), w.degree(V));
    let x = weights(w.knots(U), i, p, u)?;
    let y = weights(w.knots(V), j, q, v)?;
    let mut h = [E::const_i(ii(0.)); 4];
    for (r, xx) in x.into_iter().take(p + 1).enumerate() {
        for (s, yy) in y.iter().take(q + 1).enumerate() {
            let (a, b) = (i + r - p, j + s - q);
            let z = xx * *yy;
            let wt = ii(match w.weights() {
                Some(g) => *g.get(a, b)?,
                None => 1.,
            });
            let pt = w.points().get(a, b)?;
            let st = w
                .weighted_points()
                .unwrap_or_else(|| w.points())
                .get(a, b)?;
            for (((dst, t), x), origin) in h.iter_mut().zip(st).zip(pt).zip(o) {
                let c = (ii(*t) - wt * ii(origin)).hull(wt * (ii(*x) - ii(origin)));
                *dst = *dst + z.scaled(c);
            }
            h[3] = h[3] + z.scaled(wt);
        }
    }
    Some(h)
}
// On this cell bound the rational difference at all common parameter
// values. A subinterval may be dismissed only if its chart image
// misses the closed cell, including the end knots.
pub(super) struct Difference {
    pub(super) d: [E; 3],
    pub(super) wt: E,
    pub(super) path: [E; 2],
    pub(super) cell: [I; 2],
    pub(super) limit: f64,
}
impl Difference {
    pub(super) fn bound(
        &self,
        z: I,
        depth: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<f64> {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        if self.path.iter().zip(self.cell).any(|(x, r)| {
            let q = x.at(z);
            q.is_finite() && (q.lo > r.hi || q.hi < r.lo)
        }) {
            return Some(0.);
        }
        let den = self.wt.at(z);
        if den.is_finite() && den.lo > 0. {
            let h = Vec3::from_array(self.d.map(|v| v.at(z))).norm() / den;
            if h.is_finite() && h.hi <= self.limit {
                return Some(h.hi);
            }
        }
        if depth == 0 {
            return None;
        }
        let m = z.mid();
        let a = self.bound(I::new(z.lo, m), depth - 1, budget, stop)?;
        let b = self.bound(I::new(m, z.hi), depth - 1, budget, stop)?;
        Some(a.max(b))
    }
}
#[derive(Clone, Copy)]
pub(super) enum Wall<'a> {
    Spline(&'a NurbsSurface<3>),
    Round(&'a super::Surface),
}
pub(super) struct Trace<'a> {
    pub(super) w: Wall<'a>,
    pub(super) pc: &'a NurbsCurve<2>,
    pub(super) o: [f64; 3],
    pub(super) limit: f64,
}
impl Trace<'_> {
    fn verify(
        &self,
        i: usize,
        lo: f64,
        hi: f64,
        budget: &mut Budget,
        stop: &Stop,
        rail: &impl Fn(Piece) -> Option<Hom>,
    ) -> Option<f64> {
        let pc = self.pc;
        let m = lo.midpoint(hi);
        if !(lo < m && m < hi) {
            return None;
        }
        let piece = Piece {
            m,
            h: ii((I::new(lo, hi) - ii(m)).mag()),
        };
        let path = piece.expand(pc.knots(), i, pc.degree(), |j| {
            Some(pc.points().get(j)?.map(ii))
        })?;
        let controls = pc.points().get(i - pc.degree()..=i)?;
        let extent = |q: E, k: usize| {
            let hull = controls
                .iter()
                .map(|p| ii(if k == 0 { p[0] } else { p[1] }))
                .reduce(I::hull)?;
            q.range().meet(hull)
        };
        let edge = rail(piece)?;
        let region = [extent(path[0], 0)?, extent(path[1], 1)?];
        let w = match self.w {
            Wall::Round(surface) => {
                return super::round::bound(
                    surface, path, region, self.o, &edge, self.limit, budget, stop,
                );
            }
            Wall::Spline(w) => w,
        };
        let xs = cells(w, U, region[0], false)?;
        let ys = cells(w, V, region[1], false)?;
        let mut max = 0f64;
        for (r, u) in xs {
            for &(s, v) in &ys {
                stop.check().ok()?;
                budget
                    .charge(((w.degree(U) + 1) * (w.degree(V) + 1)) as u64)
                    .ok()?;
                let h = surface(w, self.o, r, s, path)?;
                let mut d = [E::const_i(ii(0.)); 3];
                for ((x, a), b) in d.iter_mut().zip(h).zip(edge) {
                    *x = a * edge[3] - b * h[3];
                }
                let delta = Difference {
                    d,
                    wt: h[3] * edge[3],
                    path,
                    cell: [u, v],
                    limit: self.limit,
                };
                max = max.max(delta.bound(I::new(-1., 1.), 5, budget, stop)?);
            }
        }
        Some(max)
    }
    // A wide Taylor box may overreach its knot cell. Narrow both
    // descriptions together. The same grant covers every retry.
    pub(super) fn check(
        &self,
        i: usize,
        (lo, hi): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
        depth: usize,
        rail: &impl Fn(Piece) -> Option<Hom>,
    ) -> Option<f64> {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        if let Some(x) = self.verify(i, lo, hi, budget, stop, rail) {
            return Some(x);
        }
        if depth == 0 || budget.remaining() == 0 {
            return None;
        }
        let m = lo.midpoint(hi);
        if !(lo < m && m < hi) {
            return None;
        }
        let a = self.check(i, (lo, m), budget, stop, depth - 1, rail)?;
        let b = self.check(i, (m, hi), budget, stop, depth - 1, rail)?;
        Some(a.max(b))
    }
    pub(super) fn prepare(&self, t: Extent1d, budget: &mut Budget, stop: &Stop) -> Option<()> {
        let pc = self.pc;

        if !(self.limit > 0.
            && self.limit.is_finite()
            && t.min() < t.max()
            && t.min() >= pc.domain().min()
            && t.max() <= pc.domain().max()
            && pc.weights().is_none()
            && (1..=D).contains(&pc.degree()))
        {
            return None;
        }
        let mut check = |k: &scx_nurbs::KnotVector| {
            stop.check().ok()?;
            if !k.is_clamped() || k.knots().len() > 4096 {
                return None;
            }
            budget.charge(k.knots().len() as u64).ok()?;
            k.check_continuous().ok()
        };
        check(pc.knot_vector())?;
        if let Wall::Spline(w) = self.w {
            if !std::ptr::eq(w, w.formula()) {
                return None;
            }
            for axis in [U, V] {
                if !(1..WIDE).contains(&w.degree(axis)) {
                    return None;
                }
                check(w.knot_vector(axis))?;
            }
        }
        Some(())
    }
}
