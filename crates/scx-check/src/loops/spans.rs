// Written for solidcorex. Apache-2.0.
//! An edge's enclosures over parameter ranges. A NURBS edge can have thousands of spans, and
//! a search that halves it would read all of them again at every level: here each span is
//! enclosed once, and a range is the hull of a few nodes of a binary tree over the spans
//! and of the two spans it meets in part.
//!
//! Knots, spans and nodes are read in blocks of [`BLOCK`], each paid for before it is read
//! ([`Pay`]).

use std::cell::OnceCell;

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::CheckError;

/// The point and its first `K` derivatives over a range.
type Over<const K: usize> = CurveJet<K, Ivl>;

/// The most knots, spans or nodes read for one unit.
pub(super) const BLOCK: usize = 64;

/// Told how many knots, spans or nodes are read next, no more than [`BLOCK`], takes a unit for them or says
/// why they are not to be read.
pub(super) type Pay<'p> = &'p mut dyn FnMut(usize) -> Result<(), CheckError>;

/// For a caller that counts the spans afterwards.
#[expect(clippy::unnecessary_wraps, reason = "a Pay that never refuses")]
pub(super) const fn unpaid(_: usize) -> Result<(), CheckError> {
    Ok(())
}

/// A curve over an edge's interval.
pub(super) struct Spans<'a> {
    curve: &'a Curve,
    /// The interval's ends and the distinct knots inside it.
    breaks: Vec<f64>,
    /// The knots inside the interval where the derivative may break: those of a run as long as the degree.
    corners: Vec<f64>,
    first: OnceCell<Vec<Over<1>>>,
    second: OnceCell<Vec<Over<2>>>,
    same: OnceCell<bool>,
}

fn join3(a: Point3<Ivl>, b: Point3<Ivl>) -> Point3<Ivl> {
    Point3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

fn join<const K: usize>(a: Over<K>, b: &Over<K>) -> Over<K> {
    let mut d = a.d;
    for (x, y) in d.iter_mut().zip(&b.d) {
        *x = Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
    }
    CurveJet {
        point: join3(a.point, b.point),
        d,
    }
}

impl<'a> Spans<'a> {
    /// Over `[lo, hi]`, whose knots are found by bisection: the others are not read.
    pub(super) fn new(
        curve: &'a Curve,
        lo: f64,
        hi: f64,
        pay: Pay<'_>,
    ) -> Result<Self, CheckError> {
        let (mut breaks, mut corners) = (vec![lo], Vec::new());
        if let Curve::Nurbs(n) = curve {
            let knots = n.knots();
            let inside = knots.partition_point(|t| *t <= lo)..knots.partition_point(|t| *t < hi);
            let mut run = 0;
            for block in knots.get(inside).unwrap_or_default().chunks(BLOCK) {
                pay(block.len())?;
                for &t in block {
                    if breaks.last() == Some(&t) {
                        run += 1;
                    } else {
                        breaks.push(t);
                        run = 1;
                    }
                    if run == n.degree().max(1) {
                        corners.push(t);
                    }
                }
            }
        }
        breaks.push(hi);
        Ok(Self {
            curve,
            breaks,
            corners,
            first: OnceCell::new(),
            second: OnceCell::new(),
            same: OnceCell::new(),
        })
    }

    /// The knots inside the interval where the curve's derivative may break, in order.
    pub(super) fn corners(&self) -> &[f64] {
        &self.corners
    }

    /// Reads every span for [`Self::jet`], and with `second` for [`Self::jet2`] too, which else read them
    /// unpaid when first asked over more than one.
    pub(super) fn index(&self, second: bool, pay: Pay<'_>) -> Result<(), CheckError> {
        if self.count() > 1 && self.first.get().is_none() {
            let tree = self.tree(|a, b| self.curve.enclose_jet_over(a, b), pay)?;
            self.first.get_or_init(|| tree);
        }
        if second && self.count() > 1 && self.second.get().is_none() {
            let read = |a, b| self.curve.enclose_derivs_over::<2>(Ivl::new(a, b));
            let tree = self.tree(read, pay)?;
            self.second.get_or_init(|| tree);
        }
        Ok(())
    }

    /// On full polynomial spans both orders use the same clipping
    /// code through the first derivative. Require it to succeed at
    /// both orders for every leaf contributing to the query.
    pub(super) fn same_first(&self, lo: f64, hi: f64) -> bool {
        self.same.get() == Some(&true)
            && lo < hi
            && self.breaks.binary_search_by(|x| x.total_cmp(&lo)).is_ok()
            && self.breaks.binary_search_by(|x| x.total_cmp(&hi)).is_ok()
    }
    /// How many spans there are.
    pub(super) const fn count(&self) -> usize {
        self.breaks.len() - 1
    }

    /// [`Curve::enclose_jet_over`]'s enclosure over `[lo, hi]`.
    pub(super) fn jet(&self, lo: f64, hi: f64) -> Over<1> {
        self.over(
            &self.first,
            |a, b| rational(self.curve, a, b).unwrap_or_else(|| self.curve.enclose_jet_over(a, b)),
            lo,
            hi,
        )
    }

    /// [`Curve::enclose_derivs_over`]'s to the second order over `[lo, hi]`.
    pub(super) fn jet2(&self, lo: f64, hi: f64) -> Over<2> {
        let read = |a, b| self.curve.enclose_derivs_over::<2>(Ivl::new(a, b));
        self.over(&self.second, read, lo, hi)
    }

    /// `tree[n + i]` is span `i`, `tree[k]` the hull of `tree[2 k]` and `tree[2 k + 1]`.
    pub(super) fn tree<const K: usize>(
        &self,
        mut read: impl FnMut(f64, f64) -> Over<K>,
        pay: Pay<'_>,
    ) -> Result<Vec<Over<K>>, CheckError> {
        let n = self.count();
        // From the last leaf down, the nodes in reverse: the hull of each pair below.
        let mut up: Vec<Over<K>> = Vec::new();
        let mut same = K == 1 && matches!(self.curve, Curve::Nurbs(c) if !c.is_rational());
        for (k, w) in self.breaks.windows(2).rev().enumerate() {
            if k % BLOCK == 0 {
                pay(BLOCK.min(n - k))?;
            }
            if let [a, b] = *w {
                if let Some(span) = clipped::<K>(self.curve, a, b) {
                    if same {
                        // The second order adds one forward difference
                        // scaled by at most 32 / span. Leave ample room
                        // for the subtraction and interval rounding.
                        let h = (Ivl::from(b) - Ivl::from(a)).lo;
                        let limit = (f64::MAX / 512.) * h.min(1.);
                        same = h >= 64. * f64::MIN_POSITIVE
                            && span.d.first().is_some_and(|d| {
                                d.x.mag() < limit && d.y.mag() < limit && d.z.mag() < limit
                            });
                    }
                    up.push(span);
                } else {
                    same = false;
                    up.push(read(a, b));
                }
            }
        }
        for k in 0..n - 1 {
            if k % BLOCK == 0 {
                pay(BLOCK.min(n - 1 - k))?;
            }
            if let (Some(r), Some(l)) = (up.get(2 * k).copied(), up.get(2 * k + 1)) {
                up.push(join(r, l));
            }
        }
        // Node 0 is none; it repeats the root.
        up.extend(up.last().copied());
        up.reverse();
        if K == 1 {
            self.same.get_or_init(|| same);
        }
        Ok(up)
    }

    /// The hull of `tree`'s nodes that make up `[lo, hi]`.
    fn over<const K: usize>(
        &self,
        tree: &OnceCell<Vec<Over<K>>>,
        read: impl Fn(f64, f64) -> Over<K>,
        lo: f64,
        hi: f64,
    ) -> Over<K> {
        let n = self.count();
        // The whole spans inside: from break `i` to break `j`.
        let i = self.breaks.partition_point(|t| *t < lo);
        let j = self.breaks.partition_point(|t| *t <= hi);
        let (Some(from), Some(to)) = (
            self.breaks.get(i).copied(),
            j.checked_sub(1).and_then(|j| self.breaks.get(j)).copied(),
        ) else {
            return read(lo, hi);
        };
        if n == 1 && lo == from && hi == to && from < to && matches!(self.curve, Curve::Nurbs(_)) {
            return tree
                .get_or_init(|| vec![clipped(self.curve, lo, hi).unwrap_or_else(|| read(lo, hi))])
                .first()
                .copied()
                .unwrap_or_else(|| read(lo, hi));
        }
        if n == 1 || from >= to {
            return read(lo, hi);
        }
        // An empty tree, which no unpaid reading gives, would leave the whole range to `read`.
        let tree = tree.get_or_init(|| self.tree(&read, &mut unpaid).unwrap_or_default());
        let (mut l, mut r) = (n + i, n + j - 1);
        let mut all: Option<Over<K>> = None;
        let mut add = |x: &Over<K>| all = Some(all.map_or(*x, |a| join(a, x)));
        while l < r {
            if l % 2 == 1 {
                tree.get(l).into_iter().for_each(&mut add);
                l += 1;
            }
            if r % 2 == 1 {
                r -= 1;
                tree.get(r).into_iter().for_each(&mut add);
            }
            l /= 2;
            r /= 2;
        }
        if lo < from {
            add(&read(lo, from));
        }
        if to < hi {
            add(&read(to, hi));
        }
        all.unwrap_or_else(|| read(lo, hi))
    }
}

/// For a whole span only the end controls may require insertion.
/// Interior controls are points. Enclose all adjacent differences
/// before applying the common positive derivative scale p / h.
/// Each rounded lower (upper) endpoint is monotone in the exact
/// subtraction, so one outward rounding of the extrema still bounds
/// every difference. The spline stays inside its Bernstein hull.
fn first(points: &[[f64; 3]], left: Option<Ivl>, right: Option<Ivl>, h: Ivl) -> Option<Over<1>> {
    use scx_num::interval::{cmax, cmin};
    let p = points.len().checked_sub(1)?;
    let control = |i: usize| Some(Vec3::from_array(*points.get(i)?).map(Ivl::from));
    let mut a: Vec3<Ivl> = control(0)?;
    let mut z: Vec3<Ivl> = control(p)?;
    let b: Vec3<Ivl> = control(1)?;
    let y: Vec3<Ivl> = control(p - 1)?;
    if let Some(t) = left {
        a = a + (b - a) * t;
    }
    if let Some(t) = right {
        z = y + (z - y) * t;
    }
    if !(h.lo > 0.
        && h.is_finite()
        && [a.x, a.y, a.z, z.x, z.y, z.z]
            .into_iter()
            .all(Ivl::is_finite))
    {
        return None;
    }
    let mut q = a;
    let mut lower = [b.x.lo - a.x.hi, b.y.lo - a.y.hi, b.z.lo - a.z.hi];
    let mut upper = [b.x.hi - a.x.lo, b.y.hi - a.y.lo, b.z.hi - a.z.lo];
    let tail = [z.x, z.y, z.z];
    let prev = [y.x, y.y, y.z];
    let mut lo = [q.x.lo, q.y.lo, q.z.lo];
    let mut hi = [q.x.hi, q.y.hi, q.z.hi];
    for ((l, r), &x) in lo.iter_mut().zip(&mut hi).zip(points.get(1)?) {
        *l = cmin(*l, x);
        *r = cmax(*r, x);
    }
    for [before, after] in points.get(1..p)?.array_windows::<2>() {
        for (((l, r), (dl, dh)), (&x, &y)) in lo
            .iter_mut()
            .zip(&mut hi)
            .zip(lower.iter_mut().zip(&mut upper))
            .zip(before.iter().zip(after))
        {
            let diff = y - x;
            *dl = cmin(*dl, diff);
            *dh = cmax(*dh, diff);
            *l = cmin(*l, y);
            *r = cmax(*r, y);
        }
    }
    let factor = Ivl::from(p as f64) / h;
    let mut derivative = q;
    let bounds = lo
        .into_iter()
        .zip(hi)
        .zip(lower.into_iter().zip(upper))
        .zip(tail.into_iter().zip(prev));
    let out = [&mut q.x, &mut q.y, &mut q.z].into_iter().zip([
        &mut derivative.x,
        &mut derivative.y,
        &mut derivative.z,
    ]);
    for ((dst, e), (((l, r), (dl, dh)), (end, before))) in out.zip(bounds) {
        let dl = cmin(dl, end.lo - before.hi);
        let dh = cmax(dh, end.hi - before.lo);
        *dst = Ivl::new(l, r).hull(end);
        *e = Ivl::checked(dl, dh) * factor;
        if !dst.is_finite() || !e.is_finite() {
            return None;
        }
    }
    Some(CurveJet {
        point: Point3::new(q.x, q.y, q.z),
        d: [derivative],
    })
}

/// A fixed positive denominator commutes with the Bernstein
/// restriction and all derivatives. Divide the hulls only once.
fn divide<const K: usize>(mut x: Over<K>, weight: f64) -> Option<Over<K>> {
    if weight == 1. {
        return Some(x);
    }
    let one = |v: Ivl| {
        let q = v / Ivl::from(weight);
        q.is_finite().then_some(q)
    };
    x.point = Point3::new(one(x.point.x)?, one(x.point.y)?, one(x.point.z)?);
    for v in &mut x.d {
        *v = Vec3::new(one(v.x)?, one(v.y)?, one(v.z)?);
    }
    Some(x)
}

/// A full polynomial span bounded by joins of at most C1 has at most
/// one missing knot on each end. Insert it with interval arithmetic.
/// This leaves all interior controls intact, including a quadratic's
/// middle control. For smoother joins keep the general blossom.
/// Restrict the Bernstein net to the requested piece. Both de
/// Casteljau subdivisions operate on intervals, including the
/// rounding of the cut fractions and of the knot insertions.
fn clipped<const K: usize>(curve: &Curve, a: f64, b: f64) -> Option<Over<K>> {
    let Curve::Nurbs(c) = curve else { return None };
    let p = c.degree();
    if !(2..=32).contains(&p)
        || (K != 1 && c.is_rational())
        || !(1..=2).contains(&K)
        || b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater)
    {
        return None;
    }
    let k = c.knots();
    let i = k.partition_point(|&x| x <= a).checked_sub(1)?;
    let (lo, hi) = (a, b);
    let (a, b) = (*k.get(i)?, *k.get(i + 1)?);
    if b < hi
        || b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater)
        || !(lo >= c.domain().min() && hi <= c.domain().max())
    {
        return None;
    }
    let base = i.checked_sub(p)?;
    if *k.get(base + 2)? != a || *k.get(i + p - 1)? != b {
        return None;
    }
    // On the native interval the active basis is a partition of
    // unity. Equal weights on just this span therefore give exactly
    // that constant denominator throughout, including clipped trims.
    // Read stored homogeneous controls, never rounded Cartesian ones.
    let (points, weight) = if let Some(weights) = c.weights() {
        let w = *weights.get(base)?;
        if !(w.is_finite() && w > 0.) || weights.get(base..=i)?.iter().any(|&v| v != w) {
            return None;
        }
        (c.weighted_points()?.get(base..=i)?, w)
    } else {
        (c.points().get(base..=i)?, 1.)
    };
    let h = Ivl::from(b) - Ivl::from(a);
    if h.lo <= 0. {
        return None;
    }
    let l = *k.get(base + 1)?;
    let r = *k.get(i + p)?;

    let left = (l < a).then(|| (Ivl::from(a) - Ivl::from(l)) / (Ivl::from(b) - Ivl::from(l)));
    let right = (r > b).then(|| h / (Ivl::from(r) - Ivl::from(a)));
    let span = if lo == a && hi == b {
        let span = first(points, left, right, h)?;
        if K == 1 {
            return divide(
                CurveJet {
                    point: span.point,
                    d: [span.d[0]; K],
                },
                weight,
            );
        }
        Some(span)
    } else {
        None
    };
    // Subdivision is affine. Subtract a common numerator before
    // splitting to keep rounding of a large translation out of the
    // differences that enclose the first and second derivatives.
    let anchor = *points.first()?;
    let origin = (a < lo || hi < b).then(|| Vec3::from_array(anchor).map(Ivl::from));
    let mut row = [Vec3::from_array([Ivl::from(0.); 3]); 33];
    for (out, &v) in row.iter_mut().zip(points) {
        let q = Vec3::from_array(v).map(Ivl::from);
        *out = origin.map_or(q, |o| q - o);
    }

    if let Some(w) = left {
        row[0] = row[0] + (row[1] - row[0]) * w;
    }
    if let Some(w) = right {
        let [start, end] = row.get_mut(p - 1..=p)? else {
            return None;
        };
        *end = *start + (*end - *start) * w;
    }
    if a < lo {
        let v = (Ivl::from(lo) - Ivl::from(a)) / h;
        for end in (1..=p).rev() {
            for j in 0..end {
                let [x, y] = row.get_mut(j..=j + 1)? else {
                    return None;
                };
                *x = *x + (*y - *x) * v;
            }
        }
    }
    if hi < b {
        let v = (Ivl::from(b) - Ivl::from(hi)) / (Ivl::from(b) - Ivl::from(lo));
        for start in 1..=p {
            for j in (start..=p).rev() {
                let [x, y] = row.get_mut(j - 1..=j)? else {
                    return None;
                };
                *y = *y + (*x - *y) * v;
            }
        }
    }
    let h = Ivl::from(hi) - Ivl::from(lo);
    if h.lo <= 0. {
        return None;
    }
    let hull = |s: &[Vec3<Ivl>]| {
        s.iter()
            .copied()
            .reduce(|x, y| Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z)))
    };
    let q = hull(row.get(..=p)?)?;
    let mut d = [q; K];
    for (j, v) in d.iter_mut().enumerate() {
        let n = p - j;
        let f = Ivl::from(n as f64) / h;
        for i in 0..n {
            let [x, y] = row.get_mut(i..=i + 1)? else {
                return None;
            };
            *x = (*y - *x) * f;
        }
        *v = hull(row.get(..n)?)?;
        if ![v.x, v.y, v.z]
            .into_iter()
            .all(|i| i.lo.is_finite() && i.hi.is_finite())
        {
            return None;
        }
    }
    if let Some(span) = span {
        d[0] = span.d[0];
    }
    let q = origin.map_or(q, |o| q + o);
    divide(
        CurveJet {
            point: Point3::new(q.x, q.y, q.z),
            d,
        },
        weight,
    )
}

/// A single rational Bernstein span, with at most one knot insertion
/// at either end. Work with the stored homogeneous numerators. A
/// Cartesian control multiplied back by its weight can differ from
/// that numerator. Subtract the origin * weight with the product
/// remainder to keep each derivative local, even on a translated curve.
/// Quotient rule applied to the hulls: C' = (X' - W' C) / W.
fn rational(curve: &Curve, lo: f64, hi: f64) -> Option<Over<1>> {
    let Curve::Nurbs(c) = curve else { return None };
    let weights = c.weights()?;
    let p = c.degree();
    if !((2..=scx_nurbs::MAX_DEGREE).contains(&p)
        && lo < hi
        && lo >= c.domain().min()
        && hi <= c.domain().max())
    {
        return None;
    }
    let knots = c.knots();
    let i = knots.partition_point(|&x| x <= lo).checked_sub(1)?;
    let base = i.checked_sub(p)?;
    if *knots.get(base + 2)? != lo
        || *knots.get(i + p - 1)? != hi
        || *knots.get(i)? != lo
        || *knots.get(i + 1)? != hi
    {
        return None;
    }
    let l = *knots.get(base + 1)?;
    let r = *knots.get(i + p)?;
    let width = Ivl::from(hi) - Ivl::from(lo);
    if !(width.lo > 0. && width.is_finite()) {
        return None;
    }
    let zero = Ivl::from(0.);
    let origin = *c.points().get(base)?;
    let xyz = c.weighted_points()?.get(base..=i)?;
    let mut row = [[zero; 4]; scx_nurbs::MAX_DEGREE + 1];
    let row = row.get_mut(..=p)?;
    for ((a, h), &w) in row.iter_mut().zip(xyz).zip(weights.get(base..=i)?) {
        if !(w > 0. && w.is_finite()) {
            return None;
        }
        for ((dst, &v), o) in a.iter_mut().zip(h).zip(origin) {
            *dst = scx_nurbs::numerator_off(v, w, o).unwrap_or(zero);
        }
        a[3] = Ivl::from(w);
    }
    if l < lo {
        let t = (Ivl::from(lo) - Ivl::from(l)) / (Ivl::from(hi) - Ivl::from(l));
        let [first, next, ..] = row else {
            return None;
        };
        for (x, y) in first.iter_mut().zip(next) {
            *x = *x + (*y - *x) * t;
        }
    }
    if r > hi {
        let t = width / (Ivl::from(r) - Ivl::from(lo));
        let [.., prev, last] = row else {
            return None;
        };
        for (x, y) in prev.iter().zip(last) {
            *y = *x + (*y - *x) * t;
        }
    }
    let mut w = row.first()?[3];
    let mut point = [zero; 3];
    let mut delta = [zero; 4];
    for (i, pole) in row.iter().enumerate() {
        if !(pole[3].lo > 0. && pole.iter().copied().all(Ivl::is_finite)) {
            return None;
        }
        w = w.hull(pole[3]);
        for (dst, &x) in point.iter_mut().zip(pole) {
            let v = x / pole[3];
            if !v.is_finite() {
                return None;
            }
            *dst = if i == 0 { v } else { dst.hull(v) };
        }
        if i > 0 {
            for ((dst, &x), &y) in delta.iter_mut().zip(pole).zip(row.get(i - 1)?) {
                let d = x - y;
                if !d.is_finite() {
                    return None;
                }
                *dst = if i == 1 { d } else { dst.hull(d) };
            }
        }
    }
    let scale = Ivl::from(p as f64) / width;
    let dw = delta[3] * scale;
    let mut d = [zero; 3];
    for (((dst, v), s), o) in d.iter_mut().zip(&mut point).zip(delta).zip(origin) {
        *dst = (s * scale - dw * *v) / w;
        *v = *v + Ivl::from(o);
        if !dst.is_finite() || !v.is_finite() {
            return None;
        }
    }
    Some(CurveJet {
        point: Point3::new(point[0], point[1], point[2]),
        d: [Vec3::from_array(d)],
    })
}

#[cfg(test)]
mod local_spline_tests {
    use super::*;
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use std::sync::Arc;
    #[test]
    fn identical_first_derivative_requires_whole_spans_and_finite_differences() {
        for d in 2..=13 {
            for j in 0..4 {
                let mut k = vec![0.; d + 1];
                for (i, u) in [0.127, 0.5, 0.83].into_iter().enumerate() {
                    k.extend(std::iter::repeat_n(u, d - (i + j) % 2));
                }
                k.extend(std::iter::repeat_n(1., d + 1));
                let points = (0..k.len() - d - 1)
                    .map(|i| {
                        let u = (i + 1) as f64;
                        [
                            scx_num::fmath::sin(u),
                            scx_num::fmath::cos(u * 0.732),
                            u / (u + 1.),
                        ]
                    })
                    .collect();
                let c = Curve::Nurbs(Arc::new(
                    NurbsCurve::new(KnotVector::new(d, k).unwrap(), points, None).unwrap(),
                ));
                let spans = Spans::new(&c, 0.015, 0.97, &mut unpaid).unwrap();
                let _ = spans.jet(0.015, 0.97);
                assert!(!spans.same_first(0.015, 0.3));
                assert!(!spans.same_first(0.2, 0.97));
                for (i, &lo) in spans.breaks.iter().enumerate() {
                    for &hi in spans.breaks.iter().skip(i + 1) {
                        assert!(spans.same_first(lo, hi));
                        let (one, two) = (spans.jet(lo, hi), spans.jet2(lo, hi));
                        assert_eq!(one.point, two.point);
                        assert_eq!(one.d[0], two.d[0]);
                    }
                }
            }
        }
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 0.4, 1., 1., 1., 1.]).unwrap();
        let c = Curve::Nurbs(Arc::new(
            NurbsCurve::new(k, vec![[1.; 3]; 5], None).unwrap(),
        ));
        let spans = Spans::new(&c, 0., 1., &mut unpaid).unwrap();
        let _ = spans.jet(0., 1.);
        assert!(!spans.same_first(0., 1.));
    }
    #[test]
    fn tree_cannot_skip_a_close_or_crossing_pair() {
        let n = 19u32;
        // An odd number of leaves also exercises the unbalanced last layer.
        let rail = |rise: f64, pin: Option<(u32, f64)>, reverse: bool| {
            let knots = std::iter::once(0.)
                .chain((0..=n).map(|i| f64::from(i * i)))
                .chain(std::iter::once(f64::from(n * n)))
                .collect();
            let points = (0..=n)
                .map(|i| {
                    let j = if reverse { n - i } else { i };
                    let y = pin.filter(|p| p.0 == j).map_or(rise, |p| p.1);
                    [f64::from(j), y, 0.]
                })
                .collect();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap(),
            ))
        };
        let curve = rail(0., None, false);
        let hi = f64::from(n * n);
        let root = Spans::new(&curve, 0., hi, &mut unpaid).unwrap();
        let _ = root.jet(0., hi);
        let allow = 1e-5;
        let check = |other: &Curve, limit| {
            let second = Spans::new(other, 0., hi, &mut unpaid).unwrap();
            let _ = second.jet(0., hi);
            root.separated(&second, allow, &mut scx_num::budget::Budget::new(limit))
                .is_some()
        };
        for reverse in [true, false] {
            assert!(check(&rail(1., None, reverse), 512));
            assert!(!check(&rail(1., None, reverse), 0));
            for i in 0..=n {
                for gap in [allow, 0., -1., allow / 2.] {
                    assert!(!check(&rail(1., Some((i, gap)), reverse), 512));
                }
            }
        }
    }
    #[test]
    fn smooth_intervals_use_the_general_bound() {
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 0.4, 1., 1., 1., 1.]).unwrap();
        let c = Curve::Nurbs(Arc::new(
            NurbsCurve::new(k, vec![[1.; 3]; 5], None).unwrap(),
        ));
        assert!(clipped::<1>(&c, 0., 0.4).is_none());
        assert!(clipped::<2>(&c, 0.2, 0.4).is_none());
        assert!(clipped::<2>(&c, 0.4, 1.).is_none());
    }
    #[test]
    fn spans_bound_positions_and_both_derivatives_at_one_sided_joins() {
        for d in 2..=13 {
            for j in 0..4 {
                let mut k = vec![0.; d + 1];
                for (i, u) in [0.127, 0.5, 0.83].into_iter().enumerate() {
                    k.extend(std::iter::repeat_n(u, d - (i + j) % 2));
                }
                k.extend(std::iter::repeat_n(1., d + 1));
                let points = (0..k.len() - d - 1)
                    .map(|i| {
                        let u = (i + 1) as f64;
                        [
                            scx_num::fmath::sin(u),
                            scx_num::fmath::cos(u * 0.732),
                            u / (u + 1.),
                        ]
                    })
                    .collect();
                let c = Curve::Nurbs(Arc::new(
                    NurbsCurve::new(KnotVector::new(d, k).unwrap(), points, None).unwrap(),
                ));
                for x in [0., 0.127, 0.5, 0.83, 1.].windows(2) {
                    for (a, b) in [
                        (x[0], x[1]),
                        (x[0], x[0] + (x[1] - x[0]) * 0.81),
                        (x[0] + (x[1] - x[0]) * 0.19, x[1]),
                        (x[0] + (x[1] - x[0]) * 0.12, x[0] + (x[1] - x[0]) * 0.76),
                    ] {
                        let v = clipped::<2>(&c, a, b).unwrap();
                        let stored = Spans::new(&c, a, b, &mut unpaid).unwrap();
                        assert_eq!(stored.count(), 1);
                        for _ in 0..2 {
                            let j = stored.jet2(a, b);
                            assert_eq!(j.point, v.point);
                            assert_eq!(j.d, v.d);
                        }
                        for i in 0..=50 {
                            let t = if i == 50 {
                                b
                            } else {
                                a + (b - a) * f64::from(i) / 50.
                            };
                            let j = c.jet::<2>(
                                t,
                                if i == 50 {
                                    Approach::Below
                                } else {
                                    Approach::Above
                                },
                            );
                            for (x, y) in [
                                (v.point.to_vec(), j.point.to_vec()),
                                (v.d[0], j.d[0]),
                                (v.d[1], j.d[1]),
                            ] {
                                for (q, z) in [(x.x, y.x), (x.y, y.y), (x.z, y.z)] {
                                    // Account for evaluating the reference in floating point.
                                    let err = 128. * f64::EPSILON * q.mag().max(z.abs()).max(1.);
                                    assert!(
                                        q.lo - err <= z && z <= q.hi + err,
                                        "{d} {t} {q:?} {z}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

impl Spans<'_> {
    /// An interior knot fragment in [lo, hi], or a balanced interior cut.
    pub(super) fn split(&self, lo: f64, hi: f64) -> Option<(f64, f64)> {
        let i = self.breaks.partition_point(|&x| x <= lo);
        let j = self.breaks.partition_point(|&x| x < hi);
        if i >= j {
            return None;
        }
        let m = i + (j - i - 1) / 2;
        Some((*self.breaks.get(m)?, self.breaks.get(m + 1)?.min(hi)))
    }
}

impl Spans<'_> {
    /// Nodes of the existing enclosure tree can discharge many span
    /// pairs at once. If any leaf pair remains unresolved, defer the
    /// complete pair to the finer separation and intersection proofs.
    pub(super) fn separated(
        &self,
        other: &Self,
        allow: f64,
        budget: &mut scx_num::budget::Budget,
    ) -> Option<()> {
        use scx_num::interval::round_down;
        let a = self.first.get()?;
        let b = other.first.get()?;
        if a.len() < 2 || b.len() < 2 || a.len().max(b.len()) < 16 {
            return None;
        }
        let room = budget.remaining().min(512);
        let mut work = 0;
        let mut stack = vec![(1usize, 1usize)];
        while let Some((i, j)) = stack.pop() {
            work += 1;
            if work > room {
                return None;
            }
            budget.charge(1).ok()?;
            let p = a.get(i)?.point;
            let q = b.get(j)?.point;
            let gap =
                |u: Ivl, v: Ivl| round_down(u.lo - v.hi) > allow || round_down(v.lo - u.hi) > allow;
            if gap(p.x, q.x) || gap(p.y, q.y) || gap(p.z, q.z) {
                continue;
            }
            if i < self.count() && (j >= other.count() || super::side(&p) > super::side(&q)) {
                stack.extend([(2 * i, j), (2 * i + 1, j)]);
            } else if j < other.count() {
                stack.extend([(i, 2 * j), (i, 2 * j + 1)]);
            } else {
                return None;
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod derivative_extrema {
    use super::*;
    #[test]
    fn exact_first_differences_include_every_control_and_critical_sign() {
        let covers = |v: Ivl, x: f64| v.lo <= x && x <= v.hi;
        for p in 2..=31 {
            for factor in [1., -1., 0.125, 1024.] {
                let net = (0..=p)
                    .map(|i| {
                        let x = f64::from(i) * factor;
                        [
                            x * x,
                            if i % 3 == 0 { 3. * x } else { -2. * x },
                            if i % 2 == 0 { 0. } else { -0. },
                        ]
                    })
                    .collect::<Vec<_>>();
                let span = first(&net, None, None, Ivl::from(2.) - Ivl::from(1.)).unwrap();
                for q in &net {
                    assert!(covers(span.point.x, q[0]));
                    assert!(covers(span.point.y, q[1]));
                    assert!(covers(span.point.z, q[2]));
                }
                let d = span.d[0];
                for pair in net.windows(2) {
                    for (j, range) in [d.x, d.y, d.z].into_iter().enumerate() {
                        assert!(covers(range, f64::from(p) * (pair[1][j] - pair[0][j])));
                    }
                }
            }
        }
        let huge = [[-f64::MAX; 3], [f64::MAX; 3], [1.; 3]];
        assert!(first(&huge, None, None, Ivl::from(1.)).is_none());
    }
}

#[cfg(test)]
mod weighted_spans {
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    #[test]
    fn only_a_provably_constant_weight_can_use_a_polynomial_interval() {
        for p in 2..=16 {
            let k = KnotVector::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap();
            let ctrl = (0..=p)
                .map(|i| {
                    let x = i as f64;
                    [x, x * (x - 1.), -x]
                })
                .collect::<Vec<_>>();
            for factor in [0.125_f64, 1., 3., 1e150, 1e-150] {
                for j in 0..=p + 1 {
                    let mut w = vec![factor; p + 1];
                    if let Some(q) = w.get_mut(j) {
                        *q = q.next_up();
                    }
                    let c = Curve::Nurbs(Arc::new(
                        NurbsCurve::new(k.clone(), ctrl.clone(), Some(w)).unwrap(),
                    ));
                    for (lo, hi) in [(0., 1.), (0.25, 1.), (0., 0.75), (0.25, 0.75)] {
                        let found = clipped::<1>(&c, lo, hi);
                        if j <= p {
                            assert!(found.is_none());
                            continue;
                        }
                        let over = found.unwrap();
                        assert!(clipped::<2>(&c, lo, hi).is_none());
                        let p = p as f64;
                        for t in [lo, (lo + hi) / 2., hi] {
                            for (a, value) in [
                                (over.point.x, p * t),
                                (over.point.y, p * (p - 1.) * t * t),
                                (over.point.z, -p * t),
                                (over.d[0].x, p),
                                (over.d[0].y, 2. * p * (p - 1.) * t),
                                (over.d[0].z, -p),
                            ] {
                                assert!(
                                    a.lo <= value && value <= a.hi,
                                    "{p} {factor} {lo} {hi} {value} {a:?}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn rational_arc_uses_the_denominator_derivative_and_rejects_partial_intervals() {
        let k = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        for sign in [1., -1.] {
            for factor in [0.125, 1., 3., 1e150, 1e-150] {
                let c = Curve::Nurbs(Arc::new(
                    NurbsCurve::new(
                        k.clone(),
                        vec![[sign, 0., 0.], [sign, 1., 0.], [0., 1., 0.]],
                        Some(vec![factor, factor * 0.5, factor]),
                    )
                    .unwrap(),
                ));
                let arc = rational(&c, 0., 1.).unwrap();
                for i in 0..=64 {
                    let t = f64::from(i) / 64.;
                    let w = 1. - t + t * t;
                    // Numerators sign*(1-t), t. Denominator 1-t+t*t.
                    for (r, x) in [
                        (arc.point.x, sign * (1. - t) / w),
                        (arc.point.y, t / w),
                        (arc.d[0].x, sign * (t * t - 2. * t) / (w * w)),
                        (arc.d[0].y, (1. - t * t) / (w * w)),
                    ] {
                        assert!(r.lo <= x && x <= r.hi);
                    }
                }
                assert!(rational(&c, 0.25, 1.).is_none());
                assert!(rational(&c, 0., 0.5).is_none());
                assert!(rational(&c, -1., 1.).is_none());
                let spans = Spans::new(&c, 0., 1., &mut unpaid).unwrap();
                let _ = spans.jet(0., 1.);
                assert!(!spans.same_first(0., 1.));
            }
        }
    }
}

#[test]
fn partial_polynomial_intervals_keep_both_derivatives_after_translation() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    for d in [2usize, 3, 7, 11, 16] {
        let k = KnotVector::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap();
        for shift in [0., 1048576., -1048576.] {
            let controls = (0..=d)
                .map(|i| {
                    let j = i as f64;
                    [shift + j, shift + j * (j - 1.), -shift - j]
                })
                .collect::<Vec<_>>();
            for factor in [None, Some(0.125), Some(8.)] {
                let w = factor.map(|x| vec![x; d + 1]);
                let c = Curve::Nurbs(Arc::new(
                    NurbsCurve::new(k.clone(), controls.clone(), w).unwrap(),
                ));
                for (lo, hi) in [(0., 0.125), (0.5, 0.5009765625), (0.875, 1.)] {
                    let p = d as f64;
                    let first = clipped::<1>(&c, lo, hi).unwrap();
                    for t in [lo, (lo + hi) * 0.5, hi] {
                        for (v, w) in [
                            (first.point.x, shift + p * t),
                            (first.point.y, shift + p * (p - 1.) * t * t),
                            (first.point.z, -shift - p * t),
                            (first.d[0].x, p),
                            (first.d[0].y, 2. * p * (p - 1.) * t),
                            (first.d[0].z, -p),
                        ] {
                            assert!(v.lo <= w && w <= v.hi, "{d} {lo} {hi} {shift} {v:?} {w}");
                        }
                    }
                    if factor.is_none() {
                        let second = clipped::<2>(&c, lo, hi).unwrap().d[1];
                        for (v, w) in [
                            (second.x, 0.),
                            (second.y, 2. * p * (p - 1.)),
                            (second.z, 0.),
                        ] {
                            assert!(v.lo <= w && w <= v.hi);
                        }
                    }
                }
            }
        }
    }
}
