// Written for solidcorex. Apache-2.0.
//! Two fins along a rational quadratic with one or more exact isoparametric uses.
//! All derivative hulls below are homogeneous, in local coordinates.
use super::{Budget, Curve, Curve2, Edgewise, Extent2d, Ivl, Leg, Surface, Vec3};
use scx_nurbs_surface::ParamAxis::{U, V};
type X = Vec3<Ivl>;
type H = (X, Ivl);
pub(super) mod rim;
fn i(t: f64) -> Ivl {
    Ivl::from(t)
}
fn v(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(i)
}
fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
#[derive(Clone, Copy)]
enum Form {
    Both,
    Raw,
    Weighted,
}
fn control(form: Form, p: [f64; 3], w: f64, h: [f64; 3], o: [f64; 3]) -> Option<H> {
    if !(w.is_finite() && w > 0.) {
        return None;
    }
    let exact = (v(p) - v(o)) * i(w);
    let rounded = X::from_array([(o[0], h[0]), (o[1], h[1]), (o[2], h[2])].map(
        |(origin, control)| {
            let d = scx_num::eft::fma(-w, origin, control);
            Ivl::new(d.next_down(), d.next_up())
        },
    ));
    Some((
        match form {
            Form::Both => hull(exact, rounded),
            Form::Raw => exact,
            Form::Weighted => rounded,
        },
        i(w),
    ))
}
fn tangent(a: [H; 3]) -> [X; 3] {
    let [a, b, c] = a;
    [(a, b, 1.), (a, c, 0.5), (b, c, 1.)].map(|(lo, hi, s)| (hi.0 * lo.1 - lo.0 * hi.1) * i(s))
}
// T = A(V) wedge A'(V) is quadratic in homogeneous coordinates. The
// three-vector representing the normal up to a positive factor is the
// spatial dual of A_u(V) wedge T, degree 4 after Bernstein convolution.
fn normal(a: [H; 3], u: [H; 3]) -> [X; 5] {
    let b = [1., 2., 1.];
    let c = [1., 4., 6., 4., 1.];
    let mut n = [v([0.; 3]); 5];
    let t = tangent(a);
    let [p, q, r] = a.map(|pole| pole.0);
    let moments = [p.cross(q) * i(1.), p.cross(r) * i(0.5), q.cross(r) * i(1.)];
    for (j, ((g, t), bj)) in moments.into_iter().zip(t).zip(b).enumerate() {
        for ((out, weight), ((x, w), bk)) in n.iter_mut().zip(c).skip(j).zip(u.into_iter().zip(b)) {
            let q = x.cross(t) - g * w;
            *out = *out + q * i(bj * bk) / i(weight);
        }
    }
    n
}
fn half<const D: usize>(mut p: [X; D]) -> [[X; D]; 2] {
    let mut q = p;
    for (j, out) in q.iter_mut().rev().skip(1).enumerate() {
        let mut row = p.iter_mut().skip(j).rev();
        if let Some(mut right) = row.next() {
            for left in row {
                *right = (*left + *right) * i(0.5);
                right = left;
            }
        }
        if let Some(&last) = p.last() {
            *out = last;
        }
    }
    [p, q]
}
#[derive(Clone, Copy)]
struct Cone {
    n: [X; 5],
    pole: bool,
}
impl Cone {
    fn halves(self) -> [Self; 2] {
        let [a, b] = half(self.n);
        [
            Self { n: a, pole: false },
            Self {
                n: b,
                pole: self.pole,
            },
        ]
    }
    fn bound(self) -> Option<X> {
        let mut out = None;
        for c in self.n.iter().take(if self.pole { 4 } else { 5 }) {
            let r = c.map(Ivl::mid).length();
            if !(r > 0. && r.is_finite()) {
                return None;
            }
            let x = *c / i(r);
            out = Some(out.map_or(x, |y| hull(x, y)));
        }
        out
    }
}
// The derivative at either end of a knot span depends on just
// two controls. The middle Bernstein control is the middle active
// control. Insert both simple knots in homogeneous coordinates to
// recover the two endpoint controls.
fn piece(k: &[f64], j: usize, get: impl Fn(usize) -> Option<H>) -> Option<[H; 3]> {
    let (a, b, c) = (get(j - 2)?, get(j - 1)?, get(j)?);
    let mix = |a: H, b: H, at: usize| {
        let &[lo, mid, hi] = k.get(at..)?.first_chunk::<3>()?;
        if mid == lo {
            return Some(a);
        }
        if mid == hi {
            return Some(b);
        }
        let u = (i(mid) - i(lo)) / (i(hi) - i(lo));
        Some((a.0 + (b.0 - a.0) * u, a.1 + (b.1 - a.1) * u))
    };
    Some([mix(a, b, j - 1)?, b, mix(b, c, j)?])
}
fn section(l: &Leg<'_>, k: &[f64], span: usize, form: Form, side: Option<bool>) -> Option<Cone> {
    let Surface::Nurbs(n) = l.surface else {
        return None;
    };
    if !std::ptr::eq(n.as_ref(), n.formula())
        || n.degree(V) != 2
        || n.knots(V) != k
        || n.period(V).is_some()
        || n.period(U).is_some()
    {
        return None;
    }
    let d = n.degree(U);
    let h = n.domain();
    let s = n.knots(U);
    let rows = n.points().nrows();
    if d == 0 || d > 17 || !n.knot_vector(U).is_clamped() || !n.knot_vector(V).is_clamped() {
        return None;
    }
    let at = match l.pc {
        Curve2::Nurbs(p)
            if p.degree() == 1
                && p.weights().is_none()
                && p.knots() == [h.y_min(), h.y_min(), h.y_max(), h.y_max()] =>
        {
            let x = p.points().first()?[0];
            if p.points() != [[x, h.y_min()], [x, h.y_max()]] {
                return None;
            }
            x
        }
        Curve2::Line(p) if p.origin().y == 0. && p.direction().x == 0. && p.direction().y == 1. => {
            p.origin().x
        }
        _ => return None,
    };
    if at < h.x_min() || at > h.x_max() {
        return None;
    }
    let origin = *n.points().get(0, 0)?;
    let pick = |x: usize, j: usize| {
        control(
            form,
            *n.points().get(x, j)?,
            *n.weights()?.get(x, j)?,
            *n.weighted_points()?.get(x, j)?,
            origin,
        )
    };
    let row = |x: usize| piece(k, span, |j| pick(x, j));
    let mut result: Option<Cone> = None;
    // A clamped endpoint or knot repeated exactly d times.
    // Consider both incident derivatives at an internal join.
    let first = s.partition_point(|&x| x < at);
    let last = s.partition_point(|&x| x <= at);
    if at > h.x_min() && at < h.x_max() && last - first != d {
        return None;
    }
    for end in [first.checked_sub(1), last.checked_sub(1)]
        .into_iter()
        .flatten()
    {
        if end < d || end >= rows {
            continue;
        }
        let start = end - d;
        let lo = *s.get(end)?;
        if at > h.x_min() && at < h.x_max() && side.is_some_and(|desired| (at == lo) != desired) {
            continue;
        }
        let (left, right) = if at == lo {
            (start, start + 1)
        } else {
            (end - 1, end)
        };
        let (a, b) = (row(left)?, row(right)?);
        let sub = |x: H, y: H| (x.0 - y.0, x.1 - y.1);
        let u = [sub(b[0], a[0]), sub(b[1], a[1]), sub(b[2], a[2])];
        let mut raw = normal(if at == lo { a } else { b }, u);
        for x in &mut raw {
            *x = *x * l.sense;
        }
        let pole = span + 1 == n.points().ncols()
            && n.points().get(left, span)? == n.points().get(right, span)?
            && n.weights()?.get(left, span)? == n.weights()?.get(right, span)?
            && n.weighted_points()?.get(left, span)? == n.weighted_points()?.get(right, span)?;
        // A coincident row at v_max makes the last Bernstein coefficient
        // exactly zero. The other four still determine the sign on [0,1).
        if pole {
            raw[4] = v([0.; 3]);
        }
        if let Some(q) = result {
            if q.pole != pole {
                return None;
            }
            for (old, new) in q.n.into_iter().zip(&mut raw) {
                *new = hull(old, *new);
            }
        }
        result = Some(Cone { n: raw, pole });
    }
    result
}
// Exclude the whole coincident-direction cone with one linear
// separator C - lambda D < -|lambda|m. Here C is the cosine numerator,
// D = (N x M).T, and m >= spread |N| |M| |T|. For C >= 0 this gives
// either D > m or -D > m. Apply the same lambda to every normal
// control and use subadditivity of the norm under convex combination.
fn separate(a: Cone, right: X, tt: X, spread: f64) -> bool {
    let factor = i(spread) * i(super::length_hi(tt)) * i(super::length_hi(right));
    let count = if a.pole { 4 } else { 5 };
    for sign in [1., -1.] {
        let mut lower = 0f64;
        let mut upper = f64::INFINITY;
        for m in a.n.iter().take(count) {
            let d = m.cross(right).dot(tt) * i(sign) - factor * i(super::length_hi(*m));
            let c = m.cross(tt).dot(right.cross(tt));
            if !d.is_finite() || !c.is_finite() {
                return false;
            }
            if d.lo > 0. {
                lower = lower.max((i(c.hi) / i(d.lo)).hi);
            } else if d.lo < 0. {
                upper = upper.min((i(c.hi) / i(d.lo)).lo);
            } else if c.hi >= 0. {
                upper = 0.;
                break;
            }
        }
        if lower < upper {
            return true;
        }
    }
    false
}
fn check(
    a: Cone,
    b: Option<Cone>,
    t: [X; 3],
    l: &Leg<'_>,
    lo: f64,
    hi: f64,
    budget: &mut Budget,
    depth: usize,
    spread: f64,
) -> Option<()> {
    budget.charge(2).ok()?;
    let tt = t.into_iter().reduce(hull)?;
    let left = a.bound()?;
    let right = if let Some(c) = b {
        c.bound()?
    } else {
        let uv = l.pc.enclose_over(lo, hi);
        let bx = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
        l.surface.normal_over(bx)? * l.sense
    };
    let dot = left.cross(tt).dot(right.cross(tt));
    if dot.is_finite() && dot.hi < 0. {
        return Some(());
    }
    if depth < 5 && separate(a, right, tt, spread) {
        return Some(());
    }
    if depth == 0 {
        return None;
    }
    let [a0, a1] = a.halves();
    let [t0, t1] = half(t);
    let [b0, b1] = b.map_or([None, None], |x| x.halves().map(Some));
    let mid = (lo + hi) * 0.5;
    check(a0, b0, t0, l, lo, mid, budget, depth - 1, spread)?;
    check(a1, b1, t1, l, mid, hi, budget, depth - 1, spread)
}
fn covers(pc: &Curve2, lo: f64, hi: f64) -> bool {
    match pc {
        Curve2::Nurbs(p) => {
            p.domain().min() <= lo
                && p.domain().max() >= hi
                && !p.knot_vector().is_periodic()
                && p.knot_vector().check_continuous().is_ok()
        }
        Curve2::Line(_) => true,
        _ => false,
    }
}

pub(super) fn kept(w: &Edgewise<'_>, budget: &mut Budget) -> Option<()> {
    let Curve::Nurbs(c) = w.curve else {
        return None;
    };
    if w.legs.len() != 2
        || w.legs.iter().any(|l| l.stalled)
        || w.pairs.len() != 1
        || c.degree() != 2
        || w.lo < c.domain().min()
        || w.hi > c.domain().max()
        || !c
            .knots()
            .array_windows::<2>()
            .skip(2)
            .take(c.points().len() - 2)
            .all(|p| p[0] < p[1])
    {
        return None;
    }
    let k = c.knots();
    let [left, right] = w.legs.as_slice() else {
        return None;
    };
    let pair = w.pairs.first()?;
    if k.first()? != k.get(2)? || k.get(c.points().len())? != k.last()? {
        return None;
    }
    let get = |j: usize| {
        control(
            Form::Both,
            *c.points().get(j)?,
            *c.weights()?.get(j)?,
            *c.weighted_points()?.get(j)?,
            *c.points().first()?,
        )
    };
    for span in 2..c.points().len() {
        let (lo, hi) = (*k.get(span)?, *k.get(span + 1)?);
        if hi < w.lo || lo > w.hi {
            continue;
        }
        let prove = |forms: [Form; 2], sides: [Option<bool>; 2], budget: &mut Budget| {
            let mut a = section(left, k, span, forms[0], sides[0]);
            let mut b = section(right, k, span, forms[1], sides[1]);
            let mut l = right;
            if a.is_none() {
                std::mem::swap(&mut a, &mut b);
                l = left;
            }
            let a = a?;
            let t = tangent(piece(k, span, get)?);
            // If the second use needs a general UV enclosure, the
            // physical interval must match each dyadic subdivision exactly.
            if b.is_none() {
                if k != [0., 0., 0., 1., 1., 1.] {
                    return None;
                }
                if lo < w.lo || hi > w.hi {
                    // A subedge of this same quadratic may still use the
                    // complete chart curve. Prove the stronger statement
                    // on its whole unit interval. The dyadic bisections
                    // of each control polygon and the UV bounds then
                    // refer to exactly the same parameters.
                    if !covers(l.pc, lo, hi) {
                        return None;
                    }
                }
            }
            check(a, b, t, l, lo, hi, budget, 9, pair.spread)
        };
        // A hull of the two ways of storing a homogeneous point and
        // both sides of a repeated knot can mix coordinates from
        // mutually exclusive combinations. At a small join these
        // extra directions may rotate across the tangent. In that case
        // require the same order result for every admissible pairing.
        if prove([Form::Both; 2], [None; 2], budget).is_none() {
            let variants = |leg: &Leg| -> Vec<_> {
                if section(leg, k, span, Form::Both, None).is_none() {
                    return vec![(Form::Both, None)];
                }
                let split = match (leg.surface, leg.pc) {
                    (Surface::Nurbs(n), Curve2::Nurbs(pc)) => pc
                        .points()
                        .first()
                        .is_some_and(|&[x, _]| x > n.domain().x_min() && x < n.domain().x_max()),
                    (Surface::Nurbs(n), Curve2::Line(pc)) => {
                        pc.origin().x > n.domain().x_min() && pc.origin().x < n.domain().x_max()
                    }
                    _ => false,
                };
                let mut list = Vec::new();
                for f in [Form::Raw, Form::Weighted] {
                    if split {
                        list.push((f, Some(false)));
                        list.push((f, Some(true)));
                    } else {
                        list.push((f, None));
                    }
                }
                list
            };
            let l = variants(left);
            let r = variants(right);
            for &(a, x) in &l {
                for &(b, y) in &r {
                    prove([a, b], [x, y], budget)?;
                }
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_sector_must_hold_for_all_directions_and_the_entire_spread() {
        let t = v([1., 0., 0.]);
        let right = v([0., 1., 0.]);
        let opposite = v([0., -1., 0.01]);
        let mut a = Cone {
            n: [opposite; 5],
            pole: false,
        };
        a.n[1] = v([0., 0.01, -1.]);
        assert!(separate(a, right, t, 0.001));
        a.n[4] = right;
        assert!(!separate(a, right, t, 0.001));
        a.n[4] = v([0., 1., -0.0001]);
        assert!(!separate(a, right, t, 0.001));
        a.n[4] = v([0., 0., 0.]);
        assert!(!separate(a, right, t, 0.001));
        a.pole = true;
        assert!(separate(a, right, t, 0.001));
        assert!(!separate(a, right, v([0.; 3]), 0.001));
    }
    #[test]
    fn nonuniform_quadratic_spans_share_the_exact_homogeneous_endpoint() {
        let k = [0., 0., 0., 0.125, 0.625, 1., 1., 1.];
        let f = |j: usize| Some((v([j as f64, 1., 0.]), i((j + 2) as f64)));
        let a = piece(&k, 2, f).unwrap();
        let b = piece(&k, 3, f).unwrap();
        let c = piece(&k, 4, f).unwrap();
        assert_eq!(a[2], b[0]);
        assert_eq!(b[2], c[0]);
        for (h, y) in [
            (a[0], 0.),
            (a[2], 1.2),
            (b[1], 2.),
            (b[2], 2. + 4. / 7.),
            (c[2], 4.),
        ] {
            assert!(h.0.x.lo <= y && y <= h.0.x.hi);
            assert!(h.1.lo <= y + 2. && y + 2. <= h.1.hi);
        }
    }

    #[test]
    fn a_restricted_use_cannot_supply_a_full_span_enclosure() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let uv = |lo: f64, hi: f64| {
            let k = KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
            let c = NurbsCurve::new(k, vec![[1., 0.], [1., 1.]], None).unwrap();
            Curve2::Nurbs(c.into())
        };
        assert!(covers(&uv(0., 1.), 0., 1.));
        assert!(covers(&uv(-1., 1.5), 0., 1.));
        assert!(!covers(&uv(0.19, 1.), 0., 1.));
        assert!(!covers(&uv(0., 1_f64.next_down()), 0., 1.));
        assert!(!covers(&uv(0_f64.next_up(), 1.), 0., 1.));
    }
}
