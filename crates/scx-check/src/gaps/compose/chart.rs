// Written for solidcorex. Apache-2.0.
//! Cached first partials on a single tensor patch.
use super::{Cached, I, NurbsSurface, Surface, U, V, eligible, ii, patch};
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;

fn cell(w: &NurbsSurface<3>, axis: ParamAxis, range: I) -> Option<usize> {
    let k = w.knots(axis);
    let (a, b) = w.knot_vector(axis).ends();
    if !range.is_finite() || range.lo < a || range.hi > b {
        return None;
    }
    for t in [range.lo, range.hi] {
        if t == a || t == b {
            if w.period(axis).is_some() {
                return None;
            }
        } else if k.partition_point(|&x| x <= t) - k.partition_point(|&x| x < t) >= w.degree(axis) {
            return None;
        }
    }
    let i = k.partition_point(|&x| x <= range.lo).checked_sub(1)?;
    (range.hi <= *k.get(i + 1)?).then_some(i)
}

/// The scaled normal on a single smooth span. Cache only the polynomial
/// expansion, never the enclosure evaluated over a particular box.
#[derive(Default)]
pub(crate) struct Chart<'a>(Option<(&'a NurbsSurface<3>, Cached)>);
impl<'a> Chart<'a> {
    pub(crate) fn normal(&mut self, s: &'a Surface, u: I, v: I) -> Option<Vec3<I>> {
        let Surface::Nurbs(n) = s else { return None };
        if !eligible(n) {
            return None;
        }
        let a = cell(n, U, u)?;
        let b = cell(n, V, v)?;
        if self
            .0
            .as_ref()
            .is_none_or(|(prior, x)| !std::ptr::eq(*prior, n.as_ref()) || x.i != a || x.j != b)
        {
            self.0 = Some((n, patch(n, *n.points().get(a, b)?, a, b)?));
        }
        let (_, p) = self.0.as_ref()?;
        let x = u - ii(p.x);
        let y = v - ii(p.y);
        let mut h = [ii(0.); 4];
        let mut du = h;
        let mut dv = h;
        for (k, ((h, du), dv)) in h.iter_mut().zip(&mut du).zip(&mut dv).enumerate() {
            for coefficients in p.c.iter().take(p.du + 1).rev() {
                let mut row = ii(0.);
                let mut d = ii(0.);
                for term in coefficients.iter().take(p.dv + 1).rev() {
                    d = d * y + row;
                    row = row * y + *term.get(k)?;
                }
                *du = *du * x + *h;
                *dv = *dv * x + d;
                *h = *h * x + row;
            }
        }
        if !h[3].is_finite() || h[3].lo <= 0. {
            return None;
        }
        let diff = |[a, b, c, w]: [I; 4]| {
            Vec3::new(
                h[3] * a - h[0] * w,
                h[3] * b - h[1] * w,
                h[3] * c - h[2] * w,
            )
        };
        Some(diff(du).cross(diff(dv)))
    }
}
#[cfg(test)]
mod degrees {
    use super::super::{D, Encl};
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use std::sync::Arc;
    fn plane(a: usize, b: usize, sign: f64) -> Surface {
        let basis = |p| KnotVector::new(p, [vec![0.; p + 1], vec![1.; p + 1]].concat()).unwrap();
        let mut xyz = Vec::new();
        let mut weights = Vec::new();
        for i in 0..=a {
            for j in 0..=b {
                let (x, y) = (i as f64, sign * j as f64);
                xyz.push([630000. + x, -220500. + y, 693000. + x - y]);
                weights.push(1. + ((i % 3) + (j % 2)) as f64 / 8.);
            }
        }
        let points = Net::new(a + 1, b + 1, xyz).unwrap();
        let weights = Net::new(a + 1, b + 1, weights).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(basis(a), basis(b), points, Some(weights)).unwrap(),
        ))
    }
    fn binomial(n: usize, i: usize) -> f64 {
        (0..i).fold(1, |b, j| b * (n - j) / (j + 1)) as f64
    }

    #[test]
    fn a_single_chart_cannot_hide_a_c0_knot_at_either_limit() {
        let u = KnotVector::new(1, vec![0., 0., 1., 2., 2.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let poles = [0., 1., 0.]
            .into_iter()
            .flat_map(|x| [[x, 0., 0.], [x, 1., 0.]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(3, 2, poles).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let mut chart = Chart::default();
        for x in [ii(1.), I::new(0.5, 1.), I::new(1., 1.5), I::new(0.9, 1.1)] {
            assert!(chart.normal(&s, x, ii(0.5)).is_none());
        }
        assert!(chart.normal(&s, ii(0.5), ii(0.5)).unwrap().z.lo > 0.);
        assert!(chart.normal(&s, ii(1.5), ii(0.5)).unwrap().z.hi < 0.);
    }

    #[test]
    fn rational_span_contains_exact_midpoint_and_preserves_normal_orientation() {
        for a in 1..=D {
            for b in 1..=D {
                let pair = [plane(a, b, 1.), plane(a, b, -1.)];
                let mut chart = Chart::default();
                for (i, s) in pair.iter().enumerate() {
                    let Surface::Nurbs(n) = s else { unreachable!() };
                    let origin = [630000., -220500., 693000.];
                    let field = patch(n, origin, a, b).unwrap();
                    let half = Encl::const_i(ii(0.5));
                    let h = field.homogeneous(half, half).map(Encl::range);
                    // Every operation in this independent Bernstein sum is
                    // exact: dyadic data, small integers, and t = 1/2.
                    let mut expected = [0.; 4];
                    for i in 0..=a {
                        for j in 0..=b {
                            let p = n.points().get(i, j).unwrap();
                            let w = *n.weights().unwrap().get(i, j).unwrap();
                            let f =
                                binomial(a, i) * binomial(b, j) * w / (1usize << (a + b)) as f64;
                            for k in 0..3 {
                                expected[k] += f * (p[k] - origin[k]);
                            }
                            expected[3] += f;
                        }
                    }
                    for (q, v) in h.into_iter().zip(expected) {
                        assert!(q.lo <= v && q.hi >= v);
                    }
                    let normal = chart.normal(s, ii(0.5), ii(0.5)).unwrap();
                    if i == 0 {
                        assert!(normal.z.lo > 0.);
                    } else {
                        assert!(normal.z.hi < 0.);
                    }
                    for q in [normal.x + normal.z, normal.y - normal.z] {
                        assert!(q.lo <= 0. && q.hi >= 0.);
                    }
                }
            }
        }
    }
}
