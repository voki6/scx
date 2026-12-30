// Written for solidcorex. Apache-2.0.
//! An order-seven polynomial plus a uniform absolute error for |z| <= 1.
//! Only the cached Taylor evaluation uses this representation. The
//! original coefficients and the final bound stay interval-valued.
use super::{Cached, Encl, I, N, ii};
use std::ops::{Add, Mul, Sub};

#[derive(Clone, Copy)]
struct Ball {
    c: [f64; N],
    e: f64,
}

// Each radius below is a nonnegative sum of products with fewer than
// 64 roundings along any dependency path (including both 8-term norms
// and the triangular sum of discarded terms). 128 eps covers the
// relative error of that calculation. The additive term dominates
// underflow in a product or sum, including all 64 convolution products.
// Nonfinite centres or radii cannot produce a certificate.
fn up(x: f64) -> f64 {
    x * (1. + 128. * f64::EPSILON) + f64::MIN_POSITIVE
}
impl Ball {
    fn from_interval(x: Encl) -> Self {
        let mut c = [0.; N];
        let mut e = 0.;
        for (d, v) in c.iter_mut().zip(x.0) {
            *d = v.mid();
            e += (v - ii(*d)).mag();
        }
        Self { c, e: up(e) }
    }
    fn constant(x: I) -> Self {
        let mut c = [0.; N];
        c[0] = x.mid();
        Self {
            c,
            e: (x - ii(c[0])).mag(),
        }
    }
    fn enclose(self) -> Option<Encl> {
        if !self.e.is_finite() || !self.c.iter().all(|v| v.is_finite()) {
            return None;
        }
        let mut a = self.c.map(ii);
        a[0] = a[0] + I::new(-self.e, self.e);
        Some(Encl::coeff(a))
    }
    fn norm(self) -> f64 {
        self.c.into_iter().map(f64::abs).sum()
    }
    fn combine(self, b: Self, op: impl Fn(f64, f64) -> f64) -> Self {
        let mut c = self.c;
        for (z, y) in c.iter_mut().zip(b.c) {
            *z = op(*z, y);
        }
        let error = self.e + b.e + f64::EPSILON * (self.norm() + b.norm());
        Self { c, e: up(error) }
    }
}
impl Add for Ball {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        self.combine(b, |x, y| x + y)
    }
}
impl Sub for Ball {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self.combine(b, |x, y| x - y)
    }
}
impl Mul for Ball {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let mut c = [0.; N];
        let mut tail = 0.;
        let mut sum = 0.;
        for (i, (x, y)) in self.c.iter().zip(b.c.iter().rev()).enumerate() {
            tail += x.abs() * sum;
            sum += y.abs();
            for (p, q) in c.iter_mut().skip(i).zip(b.c) {
                *p += *x * q;
            }
        }
        let a = self.norm();
        // Each retained coefficient is a dot product of at most
        // eight terms. Sum their absolute errors using l1 submultiplicativity.
        let error = (sum + b.e) * self.e + a * b.e + tail + (a * sum) * (16. * f64::EPSILON);
        Self { c, e: up(error) }
    }
}

impl Cached {
    pub(super) fn conic_delta(
        &self,
        path: [Encl; 2],
        rail: &[Encl; 3],
    ) -> Option<([Encl; 3], Encl)> {
        let x = Ball::from_interval(path[0] - Encl::const_i(ii(self.x)));
        let y = Ball::from_interval(path[1] - Encl::const_i(ii(self.y)));
        let zero = [Ball { c: [0.; N], e: 0. }; 4];
        let mut h = zero;
        for (i, row) in self.c.iter().take(self.du + 1).rev().enumerate() {
            let mut v = zero;
            for (j, pole) in row.iter().take(self.dv + 1).rev().enumerate() {
                for (v, p) in v.iter_mut().zip(pole) {
                    let a = Ball::constant(*p);
                    *v = if j == 0 { a } else { *v * y + a };
                }
            }
            for (q, z) in h.iter_mut().zip(v) {
                *q = if i == 0 { z } else { *q * x + z };
            }
        }
        let mut d = *rail;
        for (e, v) in d.iter_mut().zip(h) {
            *e = (v - Ball::from_interval(*e) * h[3]).enclose()?;
        }
        Some((d, h[3].enclose()?))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn product_covers_the_tail_and_input_uncertainty() {
        let eval = |v: [f64; N], x: f64| v.into_iter().rev().fold(0., |a, b| a * x + b);
        for exponent in [123_u64, 723, 1023, 1323, 1923] {
            let scale = f64::from_bits(exponent << 52);
            let x = [1., -2., 1., 0., 0., 1., 1., -1.].map(|v| v * scale);
            let y = [1., 2., 1., 0., 1., 0., -2., 1.].map(|v| v / scale);
            let a = Ball::from_interval(Encl::coeff(x.map(|v| I::new(v.next_down(), v.next_up()))));
            let b = Ball::from_interval(Encl::coeff(y.map(ii)));
            let p = (a * b).enclose().unwrap();
            for t in [-1., -0.5, 0., 0.25, 0.5, 1.] {
                let z = eval(x, t) * eval(y, t);
                let r = p.0.into_iter().rev().fold(ii(0.), |a, b| a * ii(t) + b);
                assert!(r.is_finite() && r.lo <= z && r.hi >= z);
            }
        }
        let huge = Ball::constant(ii(f64::MAX));
        assert!((huge * huge).enclose().is_none());
    }
}
