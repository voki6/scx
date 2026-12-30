// Written for solidcorex. Apache-2.0.
//! Test adjacent spline spans directly on the stored control net.
//! With weights constant in the second direction, each partial is
//! a positive combination of adjacent differences. For a rational
//! curve subdivision and knot insertion replace controls by points
//! on their joining segments and preserve this convex cone. The
//! rational Bezier derivative is a positive combination of control
//! differences (the ratios of successive Bernstein basis functions
//! are increasing). The other parameter's basis combines those
//! derivatives with nonnegative factors independent of this one.
//!
//! Use local control blocks for the two spans meeting each knot in
//! each parameter, including a periodic cut. The cross product of
//! the partials is in the convex cone of the crossed arrows. This
//! only proves the normal criterion of the local fold search.
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_nurbs_surface::{
    NurbsSurface,
    ParamAxis::{U, V},
};
type X = Vec3<I>;
fn union(a: X, b: X) -> X {
    X::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn unit(a: X) -> Option<X> {
    let l = a.map(I::mid).length();
    if !l.is_normal() {
        return None;
    }
    let b = a / I::from(l);
    (b.x.is_finite() && b.y.is_finite() && b.z.is_finite()).then_some(b)
}
fn corners(a: X) -> [X; 8] {
    let read = |b: I, j| I::from(if j == 0 { b.lo } else { b.hi });
    std::array::from_fn(|i| X::new(read(a.x, i & 1), read(a.y, i & 2), read(a.z, i & 4)))
}
fn holds(x: X, y: X) -> Option<()> {
    let z = x
        .map(I::mid)
        .cross(y.map(I::mid))
        .normalized()?
        .as_vec()
        .map(I::from);
    let limit = I::from(0.54) * z.norm();
    let inside = |d: X| z.dot(d).lo > (limit * d.norm()).hi;
    let normal = x.cross(y);
    if inside(normal) || corners(normal).into_iter().all(inside) {
        return Some(());
    }
    // Coordinate boxes lose correlations. A bilinear map of two
    // boxes lies in the convex hull of all mapped corner pairs.
    let ys = corners(y);
    for a in corners(x) {
        for b in ys {
            if !inside(a.cross(b)) {
                return None;
            }
        }
    }
    Some(())
}
#[derive(Copy, Clone)]
struct Cone {
    u: X,
    v: X,
}
impl Cone {
    fn join(self, other: Self) -> Self {
        Self {
            u: union(self.u, other.u),
            v: union(self.v, other.v),
        }
    }
    fn prove(self) -> Option<()> {
        holds(self.u, self.v)
    }
}
pub(super) fn prove(n: &NurbsSurface<3>, budget: &mut Budget, stop: &Stop) -> Option<()> {
    if !std::ptr::eq(n, n.formula()) {
        return None;
    }
    let (du, dv) = (n.degree(U), n.degree(V));
    let (m, k) = (n.points().nrows(), n.points().ncols());
    if du == 0 || dv == 0 || du > 16 || dv > 16 || k <= dv + 1 || m <= du + 1 {
        return None;
    }
    for axis in [U, V] {
        let d = n.degree(axis);
        let spans = n.knots(axis);
        if !n.knot_vector(axis).is_clamped()
            || spans
                .get(1..spans.len() - 1)?
                .windows(d + 1)
                .any(|p| p.first() >= p.last())
        {
            return None;
        }
    }
    let h = n.weighted_points()?;
    let weights = n.weights()?;
    // Separability requires equal weights along V. In particular
    // either boundary row must satisfy it before building the net.
    for i in [0, m - 1] {
        let w = weights.row(i)?;
        let first = w.first()?;
        if first != w.get(1)? || first != w.get(k - 2)? || first != w.last()? {
            return None;
        }
    }
    let mut points = Vec::with_capacity(n.points().points().len());
    for i in 0..m {
        stop.check().ok()?;
        budget.charge(k as u64).ok()?;
        let row = weights.row(i)?;
        let w = *row.first()?;
        if !(w > 0. && w.is_finite()) || row.iter().any(|&v| v != w) {
            return None;
        }
        for (p, q) in n.points().row(i)?.iter().zip(h.row(i)?) {
            let xyz = Vec3::from_array(*p).map(I::from);
            let hw = Vec3::from_array(*q).map(I::from) / I::from(w);
            points.push(union(xyz, hw));
        }
    }
    let mut us = Vec::new();
    let mut vs = Vec::new();
    for i in 0..m {
        for j in 0..k {
            let at = i * k + j;
            if i + 1 < m {
                us.push(unit(*points.get(at + k)? - *points.get(at)?)?);
            }
            if j + 1 < k {
                vs.push(unit(*points.get(at + 1)? - *points.get(at)?)?);
            }
        }
    }
    let a = n.knots(U);
    let b = n.knots(V);
    let spans = (dv..k)
        .filter(|&j| b.get(j) < b.get(j + 1))
        .collect::<Vec<_>>();
    let mut count = 0;
    let mut prev = Vec::new();
    let mut next = Vec::new();
    let mut first = Vec::new();
    for i in du..m {
        if a.get(i)? >= a.get(i + 1)? {
            continue;
        }
        count += 1;
        stop.check().ok()?;
        budget.charge((du * dv * spans.len()) as u64).ok()?;
        next.clear();
        for &j in &spans {
            let mut u = *us.get((i - du) * k + j - dv)?;
            let mut v = *vs.get((i - du) * (k - 1) + j - dv)?;
            for l in i - du..=i {
                if l < i {
                    for &t in us.get(l * k + j - dv..=l * k + j)? {
                        u = union(u, t);
                    }
                }
                for &t in vs.get(l * (k - 1) + j - dv..l * (k - 1) + j)? {
                    v = union(v, t);
                }
            }
            next.push(Cone { u, v });
        }
        if prev.is_empty() {
            first.clone_from(&next);
        } else {
            row(&prev, &next, n.period(V).is_some())?;
        }
        std::mem::swap(&mut prev, &mut next);
    }
    if n.period(U).is_some() || count <= 1 {
        row(&prev, &first, n.period(V).is_some())?;
    }
    Some(())
}
fn row(a: &[Cone], b: &[Cone], periodic: bool) -> Option<()> {
    let first = a.first()?.join(*b.first()?);
    let mut last = first;
    for (&x, &y) in a.iter().zip(b).skip(1) {
        let next = x.join(y);
        last.join(next).prove()?;
        last = next;
    }
    if periodic || a.len() == 1 {
        last.join(first).prove()?;
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    #[test]
    fn control_directions_must_agree_across_knots() {
        for k in [4usize, 8, 26] {
            let mut knots = vec![0.; 3];
            knots.extend((1..k - 2).map(|i| i as f64 / (k - 2) as f64));
            knots.extend([1.; 3]);
            for mode in 0..5 {
                let mut xyz = Vec::new();
                let mut weights = Vec::new();
                for a in 0..k {
                    for b in 0..k {
                        let u = if mode == 1 && a == k / 2 {
                            a as f64 - 2.
                        } else {
                            a as f64
                        };
                        let v = if mode == 2 && b == k / 2 {
                            b as f64 - 2.
                        } else {
                            b as f64
                        };
                        let z = if mode == 4 && a == k - 1 {
                            1e8
                        } else {
                            0.02 * u - 0.01 * v
                        };
                        xyz.push([630000. + u, v - 220500., z + 693000.]);
                        weights.push(if mode == 3 && b == k - 1 {
                            1.25
                        } else {
                            1. + (a % 4) as f64 / 8.
                        });
                    }
                }
                let knot = KnotVector::new(2, knots.clone()).unwrap();
                let n = NurbsSurface::new(
                    knot.clone(),
                    knot,
                    Net::new(k, k, xyz).unwrap(),
                    Some(Net::new(k, k, weights).unwrap()),
                )
                .unwrap();
                let stop = Stop::new();
                if mode < 4 {
                    assert_eq!(
                        prove(&n, &mut Budget::unlimited(), &stop).is_some(),
                        mode == 0
                    );
                }
                assert!(prove(&n, &mut Budget::new(1), &stop).is_none());
                stop.set();
                assert!(prove(&n, &mut Budget::unlimited(), &stop).is_none());
            }
        }
    }
}

#[derive(Copy, Clone)]
struct H {
    p: X,
    w: I,
}
impl H {
    fn midpoint(self, q: Self) -> Self {
        Self {
            p: (self.p + q.p) * I::from(0.5),
            w: (self.w + q.w) * I::from(0.5),
        }
    }
    fn point(self) -> X {
        self.p / self.w
    }
}
fn split(rows: &[H], width: usize) -> Option<(Vec<H>, Vec<H>)> {
    let count = rows.len() / width;
    let mut tmp = rows.to_vec();
    let mut a = tmp.clone();
    let mut b = tmp.clone();
    for level in 1..count {
        for i in 0..(count - level) * width {
            let next = *tmp.get(i + width)?;
            let pt = tmp.get_mut(i)?;
            *pt = pt.midpoint(next);
        }
        a.get_mut(level * width..(level + 1) * width)?
            .copy_from_slice(tmp.get(..width)?);
        let j = (count - level - 1) * width;
        b.get_mut(j..j + width)?
            .copy_from_slice(tmp.get(j..j + width)?);
    }
    Some((a, b))
}
fn control(rows: &[H], width: usize) -> Option<Slice> {
    let mut u = None;
    let mut v = None;
    let pts = rows.iter().map(|r| r.point()).collect::<Vec<_>>();
    for (i, &p) in pts.iter().enumerate() {
        if let Some(b) = pts.get(i + width) {
            let x = unit(*b - p)?;
            u = Some(u.map_or(x, |y| union(y, x)));
        }
        if (i + 1) % width != 0 {
            let x = unit(*pts.get(i + 1)? - p)?;
            v = Some(v.map_or(x, |y| union(y, x)));
        }
    }
    let cols = (0..width)
        .map(|j| pts.get(j..)?.iter().step_by(width).copied().reduce(union))
        .collect::<Option<Vec<_>>>()?;
    Some(Slice {
        dirs: Cone { u: u?, v: v? },
        cols,
    })
}
fn descend(rows: &[H], w: usize, left: usize, out: &mut Vec<Slice>) -> Option<()> {
    if left == 0 {
        out.push(control(rows, w)?);
    } else {
        let (a, b) = split(rows, w)?;
        descend(&a, w, left - 1, out)?;
        descend(&b, w, left - 1, out)?;
    }
    Some(())
}
// A few long rational spans can cover a half turn each. Subdivide
// them exactly in homogeneous coordinates. For every pair, require
// either a common narrow cone or certified spatial separation wider
// than the zone. No trim information is required.
pub(super) fn refine(
    n: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
    zone: f64,
) -> Option<()> {
    if !(zone.is_finite() && zone > 0.) {
        return None;
    }
    // The test proves the absence of folds on the entire support.
    // Exchanging parameters transposes the exact net, including stored
    // homogeneous poles, and reverses every normal together. No trim
    // query or orientation-dependent witness is reused.
    if !std::ptr::eq(n, n.formula()) {
        return None;
    }
    let h = n.weights()?;
    let (a, b) = (h.nrows(), h.ncols());
    let p = n.degree(V);
    let row0 = h.row(0)?;
    let transpose = (2..=8).contains(&p)
        && (2 * p + 1..=4 * p + 1).contains(&b)
        && (b - 1).is_multiple_of(p)
        && a <= 64
        && row0.iter().any(|w| Some(w) != row0.first());
    let other;
    let n = if transpose {
        stop.check().ok()?;
        // A varying row prevents the original proof. A varying column
        // prevents the transposed proof too. Bound the scratch first.
        if h.points().chunks_exact(b).any(|row| row != row0) {
            return None;
        }
        budget.charge((a * b) as u64).ok()?;
        other = n.swapped();
        &other
    } else {
        n
    };
    attempt(n, budget, stop, zone, 3).or_else(|| attempt(n, budget, stop, zone, 4))
}
fn attempt(
    n: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
    zone: f64,
    level: usize,
) -> Option<()> {
    if !std::ptr::eq(n, n.formula()) {
        return None;
    }
    let d = n.degree(U);
    let m = n.points().nrows();
    let w = n.points().ncols();
    let e = n.degree(V);
    let v = n.knots(V);
    // Bound the transverse and longitudinal all-pairs proofs separately.
    if !(2..=8).contains(&d)
        || e == 0
        || w > 64
        || ((w > e + 2 || w > 12) && level != 3)
        || m < 2 * d + 1
        || m > 4 * d + 1
        || v.get(1..v.len() - 1)?
            .windows(e + 1)
            .any(|p| p.first() >= p.last())
        || !(m - 1).is_multiple_of(d)
        || !n.knot_vector(U).is_clamped()
        || !n.knot_vector(V).is_clamped()
    {
        return None;
    }
    stop.check().ok()?;
    let weights = n.weights()?;
    let stored = n.weighted_points()?;
    let mut h = Vec::new();
    for i in 0..m {
        let v = *weights.get(i, 0)?;
        if !(v > 0. && v.is_finite() && weights.row(i)?.iter().all(|&x| x == v)) {
            return None;
        }
        let c = I::from(v);
        for (p, q) in n.points().row(i)?.iter().zip(stored.row(i)?) {
            h.push(H {
                p: union(
                    Vec3::from_array(*p).map(I::from) * c,
                    Vec3::from_array(*q).map(I::from),
                ),
                w: c,
            });
        }
    }

    if w > e + 2 || w > 12 {
        return cover(n, &h, zone, stop, budget);
    }
    certify(n, &h, w, zone, stop, budget, level)
}
fn certify(
    n: &NurbsSurface<3>,
    h: &[H],
    w: usize,
    zone: f64,
    stop: &Stop,
    budget: &mut Budget,
    level: usize,
) -> Option<()> {
    let m = n.points().nrows();
    let k = n.knots(U);
    let d = n.degree(U);
    let mut out = Vec::new();
    for start in (0..m - 1).step_by(d) {
        let end = start + d;
        let at = k.get(end + 1)?;
        if !(k.get(end)? < at && k.get(end + 1..=end + d)?.iter().all(|x| x == at)) {
            return None;
        }
        stop.check().ok()?;
        budget.charge(((d + 1) * w * (1 << level)) as u64).ok()?;
        descend(h.get(start * w..(end + 1) * w)?, w, level, &mut out)?;
    }
    for (i, a) in out.iter().enumerate() {
        stop.check().ok()?;
        budget.charge(i as u64).ok()?;
        for (j, b) in out.get(..i)?.iter().enumerate() {
            if i == j + 1 || (j == 0 && i + 1 == out.len() && n.period(U).is_some()) {
                a.dirs.join(b.dirs).prove()?;
            } else if apart(a, b, zone)
                .or_else(|| apart(b, a, zone))
                .or_else(|| a.dirs.join(b.dirs).prove())
                .is_none()
            {
                return None;
            }
        }
    }
    Some(())
}
// Complete each V control polygon by one exact knot insertion at its
// interior joins (multiplicity degree - 1). The two interpolated poles
// have identical weight because every fixed-U row does. Bisecting the
// resulting Beziers gives smaller windows for the separation test.
fn windows(
    h: &[H],
    w: usize,
    e: usize,
    v: &[f64],
    stop: &Stop,
    budget: &mut Budget,
) -> Option<(Vec<H>, usize)> {
    if !(2..=8).contains(&e) || w <= e + 2 || !(w - 2).is_multiple_of(e - 1) {
        return None;
    }
    let count = (w - 2) / (e - 1);
    if count > 16 {
        return None;
    }
    let width = 2 * count * e + 1;
    let mut out = Vec::with_capacity(width * (h.len() / w));
    for row in h.chunks_exact(w) {
        stop.check().ok()?;
        budget.charge((width * e) as u64).ok()?;
        let mut start = *row.first()?;
        out.push(start);
        for end in (e..w).step_by(e - 1) {
            let (lo, hi) = (*v.get(end)?, *v.get(end + 1)?);
            if lo >= hi || !v.get(end + 1..end + e)?.iter().all(|&x| x == hi) {
                return None;
            }
            let last = if end + 1 == w {
                *row.get(end)?
            } else {
                let t = (I::from(hi) - I::from(lo)) / (I::from(*v.get(end + e)?) - I::from(lo));
                let a = *row.get(end - 1)?;
                H {
                    p: a.p + (row.get(end)?.p - a.p) * t,
                    w: a.w,
                }
            };
            let mut bez = Vec::with_capacity(e + 1);
            bez.push(start);
            bez.extend_from_slice(row.get(end - e + 1..end)?);
            bez.push(last);
            let (left, right) = split(&bez, 1)?;
            out.extend_from_slice(left.get(1..)?);
            out.extend_from_slice(right.get(1..)?);
            start = last;
        }
    }
    Some((out, width))
}
// Every V half-span lies in the interval hull of its positive-weight
// control points. If two hulls cannot be strictly separated, require a
// common proof containing both. Never cut the proof at a seam or a
// window boundary without establishing this condition.
fn cover(n: &NurbsSurface<3>, h: &[H], zone: f64, stop: &Stop, budget: &mut Budget) -> Option<()> {
    let e = n.degree(V);
    let original = h;
    let (h, width) = windows(h, n.points().ncols(), e, n.knots(V), stop, budget)?;
    let len = (width - 1) / e;
    let mut boxes = Vec::with_capacity(len);
    for j in 0..len {
        let mut bounds = None;
        for row in h.chunks_exact(width) {
            let q = row
                .get(j * e..=j * e + e)?
                .iter()
                .map(|p| p.point())
                .reduce(union)?;
            bounds = Some(bounds.map_or(q, |r| union(r, q)));
        }
        boxes.push(bounds?);
    }
    let mut first = 0;
    while first < len {
        stop.check().ok()?;
        // A change of tangent only suggests a useful block size.
        // Acceptance below always uses outward bounds.
        let tangent = |j: usize| {
            (h.get((j + 1) * e)?.point() - h.get(j * e)?.point())
                .map(I::mid)
                .normalized()
                .map(scx_num::math::UnitVec3::as_vec)
        };
        let mut last = len;
        if let Some(t) = tangent(first) {
            for j in first + 2..len {
                if tangent(j).is_some_and(|x| x.dot(t) < core::f64::consts::FRAC_1_SQRT_2) {
                    last = j;
                    break;
                }
            }
        }
        if first > 0 && len - first > len.div_ceil(2) + 1 {
            last = last.min(first + (len - first).div_ceil(2));
        }
        let mut slab = Vec::new();
        loop {
            let count = last - first;
            if count < 2 {
                return None;
            }
            slab.clear();
            // Keep the original interior multiplicities. Only the two
            // boundaries need inserted V knots. Every complete span
            // contributes its original inner controls, with a clamped
            // join at either outer end of this run of complete spans.
            let lo = first.div_ceil(2);
            let hi = last / 2;
            for (row, source) in h
                .chunks_exact(width)
                .zip(original.chunks_exact(n.points().ncols()))
            {
                slab.extend_from_slice(row.get(first * e..=2 * lo * e)?);
                if lo < hi {
                    slab.extend_from_slice(source.get((e - 1) * lo + 1..=(e - 1) * hi)?);
                    slab.push(*row.get(2 * hi * e)?);
                }
                if !last.is_multiple_of(2) {
                    slab.extend_from_slice(row.get(2 * hi * e + 1..=last * e)?);
                }
            }
            let columns = slab.len() / n.points().nrows();
            if certify(n, &slab, columns, zone, stop, budget, 3).is_some() {
                break;
            }
            last = first + count.div_ceil(2);
        }
        if last == len {
            return Some(());
        }
        // This block covers [first,last). Retire only a prefix for
        // which every pair reaching past 'last' is strictly separated.
        let mut next = first;
        while next < last {
            budget.charge((len - last) as u64).ok()?;
            let from = *boxes.get(next)?;
            if !boxes.get(last..)?.iter().all(|&q| {
                let r = q - from;
                [r.x, r.y, r.z]
                    .into_iter()
                    .any(|d| d.lo > zone || d.hi < -zone)
            }) {
                break;
            }
            next += 1;
        }
        if next == first {
            return None;
        }
        first = next;
    }
    None
}
struct Slice {
    dirs: Cone,
    cols: Vec<X>,
}
fn apart(a: &Slice, b: &Slice, zone: f64) -> Option<()> {
    // For equal v the difference is a convex combination of the
    // differences between corresponding columns of the two sections.
    let r = a
        .cols
        .iter()
        .zip(&b.cols)
        .map(|(&x, &y)| y - x)
        .reduce(union)?;
    let z = r.map(I::mid).normalized()?.as_vec().map(I::from);
    let passes = |x: X| {
        let bound = (I::from(zone) * x.norm()).hi;
        x.dot(r).lo > bound
            || a.cols
                .iter()
                .zip(&b.cols)
                .all(|(&u, &v)| x.dot(v - u).lo > bound)
    };
    if !passes(z) {
        return None;
    }
    let v = b.dirs.v;
    let mean = v.map(I::mid).normalized()?.as_vec().map(I::from);
    if mean.dot(v).lo <= 0. {
        return None;
    }
    for sign in [1., -1.] {
        let t = v * I::from(sign);
        if z.dot(t).lo >= 0. {
            continue;
        }
        let dir = mean * I::from(sign);
        // Choose a separating plane that cannot lose its gap under
        // positive (respectively negative) motion along the second V.
        let mut gain = (-z.dot(t).lo / dir.dot(t).lo).max(0.);
        let mut ok = false;
        for _ in 0..5 {
            gain = (gain * 1.125).next_up();
            let x = z + dir * I::from(gain);
            if x.dot(t).lo >= 0. && passes(x) {
                ok = true;
                break;
            }
        }
        if !ok {
            return None;
        }
    }
    Some(())
}
#[cfg(test)]
mod transverse {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    fn tube(r: f64, mismatch: bool) -> NurbsSurface<3> {
        let u = KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 0.5, 0.5, 1., 1., 1., 1.]).unwrap();
        let v = KnotVector::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
        let mut p = Vec::new();
        let mut w = Vec::new();
        for (i, (x, y)) in [
            (1., 0.),
            (1., 2.),
            (-1., 2.),
            (-1., 0.),
            (-1., -2.),
            (1., -2.),
            (1., 0.),
        ]
        .into_iter()
        .enumerate()
        {
            for j in 0..4 {
                let a = if i % 3 == 0 { 1. } else { 1. / 3. };
                w.push(if mismatch && i == 1 && j == 2 { 1. } else { a });
                p.push([x * r, y * r, f64::from(j)]);
            }
        }
        NurbsSurface::new(
            u,
            v,
            Net::new(7, 4, p).unwrap(),
            Some(Net::new(7, 4, w).unwrap()),
        )
        .unwrap()
    }
    #[test]
    fn normal_turns_need_clearance_between_remote_sections() {
        let s = Stop::new();
        let z = 1e-5;
        let mut b = Budget::unlimited();
        assert!(refine(&tube(1., false), &mut b, &s, z).is_some());
        assert!(refine(&tube(z / 8., false), &mut b, &s, z).is_none());
        assert!(refine(&tube(1., true), &mut b, &s, z).is_none());
        assert!(refine(&tube(1., false), &mut Budget::new(0), &s, z).is_none());
        s.set();
        assert!(refine(&tube(1., false), &mut b, &s, z).is_none());
    }
}
#[cfg(test)]
mod coverage {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    fn column(
        e: usize,
        r: f64,
        angle: f64,
        backtrack: bool,
        change_weight: bool,
    ) -> NurbsSurface<3> {
        let u = KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 0.5, 0.5, 1., 1., 1., 1.]).unwrap();
        let mut knots = vec![0.; e + 1];
        for t in [0.09, 0.22, 0.35, 0.42, 0.51, 0.72, 0.85] {
            knots.extend(vec![t; e - 1]);
        }
        knots.extend(vec![1.; e + 1]);
        let v = KnotVector::new(e, knots).unwrap();
        let count = 8 * (e - 1) + 2;
        let mut xyz = Vec::new();
        let mut weights = Vec::new();
        let (s, c) = scx_num::fmath::sin_cos(angle);
        for (i, (x, y)) in [
            (1., 0.),
            (1., 2.),
            (-1., 2.),
            (-1., 0.),
            (-1., -2.),
            (1., -2.),
            (1., 0.),
        ]
        .into_iter()
        .enumerate()
        {
            for j in 0..count {
                let t = if backtrack && j >= count / 2 {
                    count - j - 1
                } else {
                    j
                } as f64;
                let x = x * r + 0.12 * scx_num::fmath::sin(t * 0.5);
                let y = y * r;
                let z = -2. * t;
                xyz.push([1000. + c * x + s * z, -500. + y, 40. - s * x + c * z]);
                weights.push(
                    if i % 3 == 0 || (change_weight && i == 4 && j == count / 2) {
                        1.
                    } else {
                        1. / 3.
                    },
                );
            }
        }
        NurbsSurface::new(
            u,
            v,
            Net::new(7, count, xyz).unwrap(),
            Some(Net::new(7, count, weights).unwrap()),
        )
        .unwrap()
    }
    fn rail(r: f64, angle: f64, backtrack: bool, change_weight: bool) -> NurbsSurface<3> {
        column(3, r, angle, backtrack, change_weight)
    }
    #[test]
    fn inserted_joins_cover_various_positive_degrees() {
        let mut b = Budget::unlimited();
        let s = Stop::new();
        for e in [2, 3, 4, 5, 7, 8] {
            let clear = column(e, 0.5, 0.7, false, false);
            let back = column(e, 0.5, 0.7, true, false);
            assert!(refine(&clear, &mut b, &s, 1e-5).is_some(), "{e}");
            assert!(refine(&back, &mut b, &s, 1e-5).is_none());
        }
    }
    #[test]
    fn certify_all_longitudinal_windows_or_decline() {
        let mut work = Budget::unlimited();
        let s = Stop::new();
        let z = 1e-5;
        for angle in [0., 0.19, 1.2, 2.4] {
            for r in [0.25, 1., 3.5] {
                let good = rail(r, angle, false, false);
                assert!(refine(&good, &mut work, &s, z).is_some(), "{angle} {r}");
                let folded = rail(r, angle, true, false);
                let transposed = good.swapped();
                for net in [
                    transposed.clone(),
                    transposed.reversed(U),
                    transposed.reversed(V),
                ] {
                    assert!(refine(&net, &mut work, &s, z).is_some());
                }
                assert!(refine(&folded.swapped(), &mut work, &s, z).is_none());
                assert!(refine(&folded, &mut work, &s, z).is_none());
            }
            assert!(refine(&rail(z / 8., angle, false, false), &mut work, &s, z).is_none());
            assert!(refine(&rail(1., angle, false, true), &mut work, &s, z).is_none());
        }
        let good = rail(1., 0., false, false);
        assert!(refine(&good, &mut Budget::new(0), &s, z).is_none());
        s.set();
        assert!(refine(&good, &mut work, &s, z).is_none());
    }
}
