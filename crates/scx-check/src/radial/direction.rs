// Written for solidcorex. Apache-2.0.
//! Cones of first differences on polynomial boundary rows. Only the
//! sign of the outgoing dot product is tested here. A positive scale
//! per control step preserves the generated cone.
use super::{Ivl, Vec3};
type X = Vec3<Ivl>;

/// Convex hull of a nonempty slice of active trim controls.
pub(super) fn uv_box(controls: &[[f64; 2]]) -> Option<[Ivl; 2]> {
    controls
        .iter()
        .map(|p| p.map(Ivl::from))
        .reduce(|[a, b], [x, y]| [a.hull(x), b.hull(y)])
}

pub(super) fn tangents(points: &[[f64; 3]]) -> Option<X> {
    let mut steps = points.array_windows::<2>().map(|&[a, b]| tangent(a, b));
    let first = steps.next()??;
    steps.try_fold(first, |h, v| {
        let v = v?;
        Some(X::new(h.x.hull(v.x), h.y.hull(v.y), h.z.hull(v.z)))
    })
}

#[inline]
pub(super) fn tangent(a: [f64; 3], b: [f64; 3]) -> Option<X> {
    let v = Vec3::from_array(b) - Vec3::from_array(a);
    // Any finite positive number works. This approximates a unit
    // step to reduce variation of interval magnitudes on the span.
    // The chosen floating point number is used *exactly*, not as an
    // enclosure of the reciprocal of the length.
    let scale = v.length().recip();
    if !(scale.is_finite() && scale > 0.) {
        return None;
    }
    Some(v.map(|x| Ivl::checked(x, x).times_point(scale)))
}

#[inline]
pub(super) fn control(a: [f64; 3], h: [f64; 3], w: f64) -> Option<X> {
    if !w.is_normal() || w <= 0. {
        return None;
    }
    // Include both the nominal Cartesian pole and the actual quotient
    // of stored homogeneous controls. Round outwards immediately after
    // the division of two points, before combining different poles.
    let value = |j: usize| {
        let q = *h.get(j)? / w;
        let x = Ivl::checked(q, q).hull(Ivl::from(*a.get(j)?));
        x.is_finite().then_some(x)
    };
    Some(X::new(value(0)?, value(1)?, value(2)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nominal_and_homogeneous_coordinates_are_both_included() {
        for w in [f64::MIN_POSITIVE, 1e-180, 0.125, 0.9, 1., 1.4, 1e120, 1e260] {
            for h in [
                -1e288,
                -1e-180,
                0.,
                f64::from_bits(1),
                0.17,
                0.5,
                1.25,
                1e132,
            ] {
                let p = [-20., 1e6, -1e-24];
                let Some(x) = control(p, [h; 3], w) else {
                    assert!(!(h / w).is_finite());
                    continue;
                };
                for (j, a) in x.to_array().into_iter().enumerate() {
                    assert!(a.lo <= p[j] && p[j] <= a.hi);
                    let y = a.times_point(w);
                    assert!(y.lo <= h && h <= y.hi);
                }
            }
        }
        for w in [0., -0., f64::INFINITY, f64::NAN, -1., f64::from_bits(1)] {
            assert!(control([0.; 3], [0.; 3], w).is_none());
        }
        assert!(control([0.; 3], [f64::NAN; 3], 1.).is_none());
    }
    #[test]
    fn a_tangent_must_have_a_finite_positive_scale() {
        for edge in [[0.; 3], [f64::MAX; 3], [f64::NAN; 3]] {
            assert!(tangent([0.; 3], edge).is_none());
        }
        for shift in [[0.; 3], [630000., -220500., 693000.]] {
            let end = [shift[0] + 3., shift[1] - 4., shift[2]];
            let t = tangent(shift, end).unwrap();
            let dot = t.x * Ivl::from(3.) - t.y * Ivl::from(4.);
            let cross = t.x * Ivl::from(4.) + t.y * Ivl::from(3.);
            assert!(
                dot.lo > 0. && cross.lo <= 0. && cross.hi >= 0. && t.z.lo <= 0. && t.z.hi >= 0.
            );
        }
    }
}
