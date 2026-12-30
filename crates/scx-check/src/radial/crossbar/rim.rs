// Written for solidcorex. Apache-2.0.
//! A rational tensor sheet is often very close to singularity along
//! its boundary. Compute the normal before forming interval hulls.
use super::{
    Budget, Curve, Curve2, Edgewise, Extent2d, Form, H, Ivl, Surface, U, V, X, control, hull, i, v,
};

fn enclose(p: impl IntoIterator<Item = X>) -> Option<X> {
    let mut out = None;
    for c in p {
        let size = c.map(Ivl::mid).length();
        if !(size.is_finite() && size > 0.) {
            return None;
        }
        let q = c / i(size);
        out = Some(out.map_or(q, |a| hull(a, q)));
    }
    out
}

// Coefficients in t^j (1-t)^(d-j), without a binomial divisor.
// With d <= 24 the binomial coefficients are all exact.
fn scaled(mut x: Vec<H>) -> Vec<H> {
    let d = x.len() - 1;
    let mut c = 1u64;
    for (j, h) in x.iter_mut().enumerate() {
        let t = i(c as f64);
        *h = (h.0 * t, h.1 * t);
        c = c * (d - j) as u64 / (j + 1) as u64;
    }
    x
}

// A=(x,w) is the rim, B=(y,v) its neighbouring row, V increasing
// toward A. At the rim the two derivatives are positive multiples
// of T = w x' - x w' and v x - w y. Divide their cross product by
// w > 0 to obtain v(x' x x) - T x y. Compute the two products in
// Bernstein form. The other V end reverses this sign.
fn normals(a: Vec<H>, b: Vec<H>) -> Vec<X> {
    let d = a.len() - 1;
    let deriv = scaled(
        a.array_windows::<2>()
            .map(|p| (p[1].0 - p[0].0, p[1].1 - p[0].1))
            .collect(),
    );
    let a = scaled(a);
    let b = scaled(b);
    let zero = v([0.; 3]);
    let mut c = vec![(zero, zero); 2 * d];
    for (j, (dx, dw)) in deriv.into_iter().enumerate() {
        for (sum, &(x, w)) in c.iter_mut().skip(j).zip(&a) {
            sum.0 = sum.0 + dx.cross(x);
            sum.1 = sum.1 + (dx * w - x * dw);
        }
    }
    let mut out = vec![zero; 3 * d];
    for (j, (curl, t)) in c.into_iter().enumerate() {
        for (sum, &(y, w)) in out.iter_mut().skip(j).zip(&b) {
            *sum = *sum + (curl * w - t.cross(y));
        }
    }
    out
}

// For positive weights, the derivative of a rational Bezier is
// a positive multiple of a convex combination of consecutive
// control polygon directions. Pair i<j contributes a non-negative
// multiple of the chord (Pj-Pi), itself a sum of these directions.
fn axis(p: &[H]) -> Option<X> {
    enclose(
        p.array_windows::<2>()
            .map(|g| g[1].0 * g[0].1 - g[0].0 * g[1].1),
    )
}

pub(in crate::radial) fn kept(e: &Edgewise<'_>, budget: &mut Budget) -> Option<()> {
    if e.legs.len() != 2 || e.legs.iter().any(|a| a.stalled) {
        return None;
    }
    let tangent = |origin| -> Option<_> {
        let Curve::Nurbs(c) = e.curve else {
            return None;
        };
        let degree = c.degree();
        if degree == 0
            || degree > 24
            || c.weights().is_none()
            || c.points().len() != degree + 1
            || !c.knot_vector().is_clamped()
            || c.knot_vector().is_periodic()
            || e.lo < c.domain().min()
            || e.hi > c.domain().max()
        {
            return None;
        }
        let path = (0..=degree)
            .map(|j| {
                control(
                    Form::Both,
                    *c.points().get(j)?,
                    *c.weights()?.get(j)?,
                    *c.weighted_points()?.get(j)?,
                    origin,
                )
            })
            .collect::<Option<Vec<_>>>()?;
        axis(&path)
    };
    let idx = e
        .legs
        .iter()
        .position(|a| matches!(a.surface, Surface::Nurbs(_)))?;
    let (a, b) = (e.legs.get(idx)?, e.legs.get(1 - idx)?);
    let (Surface::Nurbs(n), Curve2::Nurbs(pc)) = (a.surface, a.pc) else {
        return None;
    };
    let d = n.degree(U);
    if d == 0
        || d > 24
        || n.degree(V) == 0
        || n.period(U).is_some()
        || n.period(V).is_some()
        || !std::ptr::eq(n.as_ref(), n.formula())
        || !n.knot_vector(V).is_clamped()
        || !n.knot_vector(U).is_clamped()
        || pc.weights().is_some()
        || pc.knot_vector().check_continuous().is_err()
        || !pc.knot_vector().is_clamped()
        || pc.knot_vector().is_periodic()
        || pc.domain().min() > e.lo
        || pc.domain().max() < e.hi
        || n.knot_vector(U).check_continuous().is_err()
    {
        return None;
    }
    let y = pc.points().first()?[1];
    // Bound a non-affine trim by its convex hull. Keep the
    // exact active range for the common parameter identity.
    let (a0, a1) =
        if pc.degree() == 1 && pc.points() == [[pc.domain().min(), y], [pc.domain().max(), y]] {
            (e.lo, e.hi)
        } else {
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for q in pc.points() {
                if q[1] != y {
                    return None;
                }
                lo = lo.min(q[0]);
                hi = hi.max(q[0]);
            }
            (lo, hi)
        };
    let h = n.domain();
    if !(h.x_min() <= a0 && a0 < a1 && a1 <= h.x_max()) {
        return None;
    }
    let col = n.points().ncols() - 1;
    let (p, q, sgn) = if y == h.y_max() {
        (col, col - 1, 1.)
    } else if y == h.y_min() {
        (0, 1, -1.)
    } else {
        return None;
    };
    let origin = if let Curve::Nurbs(c) = e.curve {
        *c.points().first()?
    } else {
        *n.points().get(0, p)?
    };
    let t = match e.curve {
        Curve::Circle(_) | Curve::Ellipse(_) => e.curve.enclose_jet_over(e.lo, e.hi).d[0],
        _ => tangent(origin)?,
    };
    let uv = b.pc.enclose_over(e.lo, e.hi);
    let bb = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
    let r = b.surface.normal_over(bb)? * b.sense;
    let k = n.knots(U);
    let mut seen = false;
    for j in d..n.points().nrows() {
        let (lo, hi) = (*k.get(j)?, *k.get(j + 1)?);
        if hi <= lo || hi < a0 || lo > a1 {
            continue;
        }
        if *k.get(j + 1 - d)? != lo || *k.get(j + d)? != hi {
            return None;
        }
        budget.charge(2 + d as u64).ok()?;
        let row = |l| {
            (j - d..=j)
                .map(|z| {
                    control(
                        Form::Both,
                        *n.points().get(z, l)?,
                        *n.weights()?.get(z, l)?,
                        *n.weighted_points()?.get(z, l)?,
                        origin,
                    )
                })
                .collect::<Option<Vec<_>>>()
        };
        let normal = normals(row(p)?, row(q)?);
        let slice = if hi == a0 {
            normal.last().map(std::slice::from_ref)?
        } else if lo == a1 {
            normal.first().map(std::slice::from_ref)?
        } else {
            &normal
        };
        let m = enclose(slice.iter().copied())? * a.sense * i(sgn);
        let dot = m.cross(t).dot(r.cross(t));
        if !dot.is_finite() || dot.hi >= 0. {
            return None;
        }
        seen = true;
    }
    seen.then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::Vec3;
    fn hp(q: [f64; 3], w: f64) -> H {
        (v(q) * i(w), i(w))
    }

    #[test]
    fn endpoints_do_not_prove_the_order_between_them() {
        let q = |j: f64, k: f64| hp([j, k, 0.], 1. + j * 0.125);
        let rim = vec![q(0., 0.), q(1., 0.), q(2., 0.)];
        let t = axis(&rim).unwrap();
        let other = v([0., 0., -1.]);
        let ordered = |mid: f64| {
            let adjacent = vec![q(0., -1.), q(1., mid), q(2., -1.)];
            let h = normals(rim.clone(), adjacent);
            assert!(h[0].z.lo > 0. && h.last().unwrap().z.lo > 0.);
            enclose(h).is_some_and(|m| m.cross(t).dot(other.cross(t)).hi < 0.)
        };
        assert!(ordered(-1.));
        assert!(!ordered(3.));
        assert!(!ordered(19.));
        assert!(axis(&[q(0., 0.), q(0., 0.), q(1., 0.)]).is_none());
    }

    #[test]
    fn coefficients_enclose_an_independent_cross_of_the_projected_derivatives() {
        // All arithmetic in the reference below is exactly representable.
        type P = (Vec3<f64>, f64);
        fn eval(mut p: Vec<P>, t: f64) -> P {
            for m in (1..p.len()).rev() {
                for j in 0..m {
                    p[j] = (
                        p[j].0 * (1. - t) + p[j + 1].0 * t,
                        p[j].1 * (1. - t) + p[j + 1].1 * t,
                    );
                }
            }
            p[0]
        }
        let x = |q: [f64; 3], w: f64| (Vec3::from_array(q) * w, w);
        let lift = |p: &[P]| p.iter().map(|(q, w)| (q.map(i), i(*w))).collect();
        let a = vec![
            x([1., 0., 1.], 1.),
            x([0., 1., 0.], 3.),
            x([1., -1., 2.], 2.),
            x([2., -1., 1.], 1.),
        ];
        let b = vec![
            x([1., 2., 0.], 2.),
            x([1., -1., 0.], 1.),
            x([2., 0., 2.], 3.),
            x([1., 1., 3.], 1.),
        ];
        let n = normals(lift(&a), lift(&b));
        for j in 0..=8 {
            let t = f64::from(j) / 8.;
            let (r, w) = eval(a.clone(), t);
            let (s, k) = eval(b.clone(), t);
            let (dr, dw) = eval(
                a.array_windows::<2>()
                    .map(|p| (p[1].0 - p[0].0, p[1].1 - p[0].1))
                    .collect(),
                t,
            );
            let want = (dr * w - r * dw).cross(r * k - s * w);
            let mut got = v([0.; 3]);
            for (p, h) in n.iter().enumerate() {
                let f = scx_num::fmath::powi(t, p as i32)
                    * scx_num::fmath::powi(1. - t, (n.len() - 1 - p) as i32);
                got = got + *h * i(f);
            }
            for (r, expected) in (got * i(w)).to_array().into_iter().zip(want.to_array()) {
                assert!(r.lo <= expected && expected <= r.hi);
            }
        }
    }
}
