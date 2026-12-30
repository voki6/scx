// Written for solidcorex. Apache-2.0.
//! Bound the pullback error in a common polynomial basis over each simple span.
//! Refuse partition crossings, rational trim curves, and unresolved intervals.
#[path = "compose/conic.rs"]
pub(crate) mod conic;
use scx_curve::{Curve, Curve2};
use scx_num::interval::Ivl as I;
use scx_nurbs_surface::{
    NurbsSurface,
    ParamAxis::{U, V},
};
use scx_surface::Surface;
use std::ops::{Add, Mul, Sub};
const N: usize = 8;
const D: usize = N - 1;
fn ii(x: f64) -> I {
    I::from(x)
}
// For each |z| <= 1, every represented value is given by some choice
// of coefficients inside these intervals. The choice need not be the
// same for another z. This lets the constant interval absorb all terms
// of order N or more, while retaining correlation at lower orders.
#[derive(Clone, Copy)]
struct Encl([I; N]);
impl Encl {
    fn coeff(t: [I; N]) -> Self {
        Self(t)
    }
    fn const_i(v: I) -> Self {
        let mut a = [ii(0.); N];
        a[0] = v;
        Self(a)
    }

    fn range(self) -> I {
        let z = I::new(-1., 1.);
        self.0.into_iter().rev().fold(ii(0.), |a, x| a * z + x)
    }
    fn product(self, b: Self) -> Self {
        let mut a = [ii(0.); N];
        let z = I::new(-1., 1.);
        for (i, x) in self.0.into_iter().enumerate() {
            if x == ii(0.) {
                continue;
            }
            for (j, y) in b.0.into_iter().enumerate() {
                if y == ii(0.) {
                    continue;
                }
                if let Some(v) = a.get_mut(i + j) {
                    *v = *v + x * y;
                } else {
                    a[0] = a[0] + z * (x * y);
                }
            }
        }
        Self(a)
    }
}
impl Add for Encl {
    type Output = Self;
    fn add(mut self, b: Self) -> Self {
        for (x, y) in self.0.iter_mut().zip(b.0) {
            if y != ii(0.) {
                *x = *x + y;
            }
        }
        self
    }
}
impl Sub for Encl {
    type Output = Self;
    fn sub(mut self, b: Self) -> Self {
        for (x, y) in self.0.iter_mut().zip(b.0) {
            *x = *x - y;
        }
        self
    }
}
impl Mul for Encl {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        self.product(b)
    }
}

// Power coefficients of each active basis function about origin.
// Each row holds degrees zero to N-1 of one Cox-de Boor polynomial.
fn basis(knots: &[f64], i: usize, origin: f64, degree: usize) -> Option<[[I; N]; N]> {
    if degree >= N || i < degree {
        return None;
    }
    let mut v = [[ii(0.); N]; N];
    v.get_mut(degree)?[0] = ii(1.);
    for p in 1..=degree {
        let mut w = [[ii(0.); N]; N];
        for j in (degree + 1 - p)..=degree {
            let r = i + j - degree;
            let (lo, hi) = (ii(*knots.get(r)?), ii(*knots.get(r + p)?));
            let den = hi - lo;
            if !den.is_finite() || den.lo <= 0. {
                return None;
            }
            let (a, b, c) = (
                (ii(origin) - lo) / den,
                (hi - ii(origin)) / den,
                ii(1.) / den,
            );
            for (m, t) in v.get(j)?.iter().take(p).enumerate() {
                for (l, x, y) in [(j, a, c), (j - 1, b, -c)] {
                    let row = w.get_mut(l)?;
                    let head = row.get_mut(m)?;
                    *head = *head + x * *t;
                    let next = row.get_mut(m + 1)?;
                    *next = *next + y * *t;
                }
            }
        }
        v = w;
    }
    Some(v)
}
/// A single expanded tensor span. Keep the two degrees independent.
/// Degrees beyond the bound still take the general enclosure path.
struct Cached {
    c: [[[I; 4]; N]; N],
    x: f64,
    y: f64,
    i: usize,
    j: usize,
    du: usize,
    dv: usize,
}
fn eligible(w: &NurbsSurface<3>) -> bool {
    std::ptr::eq(w, w.formula())
        && [U, V]
            .into_iter()
            .all(|axis| (1..=D).contains(&w.degree(axis)))
}
fn patch(w: &NurbsSurface<3>, o: [f64; 3], a: usize, b: usize) -> Option<Cached> {
    let (du, dv) = (w.degree(U), w.degree(V));
    if a < du || b < dv || a >= w.points().nrows() || b >= w.points().ncols() {
        return None;
    }
    let (u, v) = (w.knots(U), w.knots(V));
    let (x, y) = (*u.get(a)?, *v.get(b)?);
    let qx = basis(u, a, x, du)?;
    let qy = basis(v, b, y, dv)?;
    let mut c = [[[ii(0.); 4]; N]; N];
    for (i, xrow) in qx.iter().take(du + 1).enumerate() {
        for (j, yrow) in qy.iter().take(dv + 1).enumerate() {
            let (r, s) = (a + i - du, b + j - dv);
            let wt = ii(match w.weights() {
                Some(t) => *t.get(r, s)?,
                None => 1.,
            });
            let p = w.points().get(r, s)?;
            let h = w
                .weighted_points()
                .unwrap_or_else(|| w.points())
                .get(r, s)?;
            let mut hv = [ii(0.); 3];
            for (((v, t), n), origin) in hv.iter_mut().zip(h).zip(p).zip(o) {
                *v = (ii(*t) - wt * ii(origin)).hull(wt * (ii(*n) - ii(origin)));
            }
            for (row, tx) in c.iter_mut().zip(xrow).take(du + 1) {
                for (entry, ty) in row.iter_mut().zip(yrow).take(dv + 1) {
                    let z = *tx * *ty;
                    for (e, v) in entry.iter_mut().zip([hv[0], hv[1], hv[2], wt]) {
                        *e = *e + z * v;
                    }
                }
            }
        }
    }
    Some(Cached {
        c,
        x,
        y,
        i: a,
        j: b,
        du,
        dv,
    })
}
impl Cached {
    fn homogeneous(&self, x: Encl, y: Encl) -> [Encl; 4] {
        let zero = [Encl::const_i(ii(0.)); 4];
        let mut result = zero;
        let mut first = true;
        for row in self.c.iter().take(self.du + 1).rev() {
            let mut value = zero;
            let mut last = true;
            for cell in row.iter().take(self.dv + 1).rev() {
                for (v, t) in value.iter_mut().zip(cell) {
                    *v = if last {
                        Encl::const_i(*t)
                    } else {
                        *v * y + Encl::const_i(*t)
                    };
                }
                last = false;
            }
            for (r, v) in result.iter_mut().zip(value) {
                *r = if first { v } else { *r * x + v };
            }
            first = false;
        }
        result
    }
}
pub(super) mod iso;

mod arc;
mod ball;
mod join;
mod round;
mod straight;
mod trace;

use scx_brep::{EdgeShape, Use};
use scx_num::budget::{Budget, Stop};

// Leave the ordinary piece count and at least fifteen sixteenths of
// the caller's remaining work for the search if this scan misses.
pub(super) fn upper(u: Use<'_>, limit: f64, budget: &mut Budget, stop: &Stop) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
        return None;
    };
    let scx_brep::UseGeom::Pcurve {
        curve: pc,
        interval: over,
    } = u.geom()
    else {
        return None;
    };
    if interval != over || !limit.is_finite() || limit <= 0. {
        return None;
    }
    if let Curve2::Line(l) = pc {
        let d = l.direction();
        let p = l.origin();
        if (d.x == 1. && d.y == 0. && p.x == 0.) || (d.y == 1. && d.x == 0. && p.y == 0.) {
            return iso::upper(u, limit, budget, stop);
        }
    }
    let left = budget.remaining();
    let grant = (left / 16)
        .min(left.saturating_sub(1 << 15))
        .min(super::LIFT_WORK);
    if grant == 0 {
        return None;
    }
    stop.check().ok()?;
    let mut trial = Budget::new(grant);
    let answer = match (curve, u.face().surface()) {
        (Curve::Nurbs(c), Surface::Nurbs(w)) => match pc {
            Curve2::Nurbs(p) if p.degree() > 1 || p.points().len() > 2 => {
                join::upper(trace::Wall::Spline(w), c, p, *over, limit, &mut trial, stop)
            }
            _ => straight::upper(w, c, u.geom(), limit, &mut trial, stop),
        },
        (
            Curve::Nurbs(c),
            wall @ (Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Torus(_)
            | Surface::Sphere(_)),
        ) => match pc {
            Curve2::Nurbs(p) => join::upper(
                trace::Wall::Round(wall),
                c,
                p,
                *over,
                limit,
                &mut trial,
                stop,
            ),
            _ => None,
        },
        (Curve::Circle(_) | Curve::Ellipse(_), Surface::Nurbs(w)) => match pc {
            // The record is a cost hint only. For a request tighter
            // than both the zone and the fit, use the ordinary search.
            Curve2::Nurbs(_)
                if u.face().resolution().is_some_and(|r| limit < r.zone().mm())
                    && u.bound().is_some_and(|r| limit < r.acc.length().mm()) =>
            {
                None
            }
            Curve2::Nurbs(p) => arc::upper(w, curve, p, *over, limit, &mut trial, stop),
            _ => None,
        },
        _ => None,
    };
    budget.record(trial.used().min(grant));
    stop.check().ok()?;
    answer.filter(|_| trial.used() <= grant)
}

mod chart;
pub(crate) use chart::Chart;
