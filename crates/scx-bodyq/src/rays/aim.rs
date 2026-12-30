// Written for solidcorex. Apache-2.0.
//! A one-sided test for a ray segment against a NURBS surface.

use super::{Extent2d, Point3, Stop, Vec3};

/// A control certificate for the whole ray up to the nearest
/// candidate. Each finite support is separated by a plane through
/// the guarded endpoint with positive projection on the ray. Each
/// positive span is halved by knot insertion. In the other
/// direction the B-spline basis is merely a convex combination.
pub(super) fn hidden(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    uv: Extent2d,
    p: Point3,
    d: Vec3,
    line_direction: Vec3,
    h: f64,
    gap: f64,
    stop: &Stop,
) -> Option<()> {
    use scx_num::interval::Ivl as I;
    use scx_nurbs_surface::ParamAxis::{U, V};
    let domain = n.domain();
    if !std::ptr::eq(n, n.formula())
        || uv.x_min() < domain.x_min()
        || uv.x_max() > domain.x_max()
        || uv.y_min() < domain.y_min()
        || uv.y_max() > domain.y_max()
    {
        return None;
    }
    if !h.is_finite()
        || h <= 0.
        || !gap.is_finite()
        || gap <= 0.
        || n.points().points().len() > super::PROBE_LIMIT
    {
        return None;
    }
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let separate = |a| {
        let (nu, nv) = if a == U { (rows, cols) } else { (cols, rows) };
        let deg = n.degree(a);
        let k = n.knots(a);
        if deg == 0 || deg > 8 || !n.knot_vector(a).is_clamped() {
            return None;
        }
        let dir = d.map(I::from);
        let other = line_direction.map(I::from);
        let end = (p - Point3::ORIGIN).map(I::from)
            + Vec3::new(
                dir.x.hull(other.x),
                dir.y.hull(other.y),
                dir.z.hull(other.z),
            ) * I::from(h);
        let tip = p + d * h;
        let index = |i, j| if a == U { (i, j) } else { (j, i) };
        for start in 0..nu - deg {
            let endk = start + deg;
            let (&left, &right) = (k.get(endk)?, k.get(endk + 1)?);
            if left == right {
                continue;
            }
            let mid = (I::from(left) + I::from(right)) * I::from(0.5);
            for back in [false, true] {
                // Pick a candidate separating direction near this half-span.
                // Neither the samples nor the direction serve as evidence.

                let side = |j| -> Option<Vec3> {
                    let v = |i| {
                        let (a, b) = index(start + i, j);
                        Some(Vec3::from_array(*n.points().get(a, b)?) - (tip - Point3::ORIGIN))
                    };
                    let t = if back {
                        0.25 * left + 0.75 * right
                    } else {
                        0.75 * left + 0.25 * right
                    };
                    let mut r = [Vec3::ZERO; 9];
                    for (i, dst) in r.iter_mut().take(deg + 1).enumerate() {
                        *dst = v(i)?;
                    }
                    for z in 0..deg {
                        for j in 0..deg - z {
                            let lo = *k.get(start + 1 + z + j)?;
                            let hi = *k.get(endk + 1 + j)?;
                            let next = *r.get(j + 1)?;
                            let x = r.get_mut(j)?;
                            *x = *x + (next - *x) * ((t - lo) / (hi - lo));
                        }
                    }
                    r.first().copied()
                };
                let x = [side(0)?, side(nv - 1)?]
                    .into_iter()
                    .min_by(|x, y| d.dot(*x).total_cmp(&d.dot(*y)))?;
                let bias = x - d * d.dot(x);
                let axis = (d + bias.normalized()?.as_vec() * 0.5).map(I::from);
                if !(axis.dot(dir).lo > 0. && axis.dot(other).lo > 0.) {
                    return None;
                }
                // Positive projection in both versions of the ray direction
                // makes the endpoint the furthest point on the segment.
                // Project wP - w*end, keeping the guard in world units.
                let offset = axis.dot(end) + axis.norm() * I::from(gap);
                for col in 0..nv {
                    stop.check().ok()?;
                    let mut q = [I::from(0.); 9];
                    for (i, s) in q.iter_mut().enumerate().take(deg + 1) {
                        let (a, b) = index(start + i, col);
                        let wt = if let Some(ws) = n.weights() {
                            *ws.get(a, b)?
                        } else {
                            1.
                        };
                        if !(wt > 0. && wt.is_finite()) {
                            return None;
                        }
                        let xyz = Vec3::from_array(*n.points().get(a, b)?).map(I::from);
                        let mut r = axis.dot(xyz) * I::from(wt);
                        if let Some(ps) = n.weighted_points() {
                            r = r.hull(axis.dot(Vec3::from_array(*ps.get(a, b)?).map(I::from)));
                        }
                        *s = r - offset * I::from(wt);
                        if !s.is_finite() {
                            return None;
                        }
                    }
                    if q.iter().take(deg + 1).all(|v| v.lo > 0.) {
                        continue;
                    }
                    // The Bernstein coefficients on this half-span are the
                    // blossoms at j copies of the midpoint and deg-j copies of
                    // the endpoint. Use the same scalar projection throughout.
                    let at = I::from(if back { right } else { left });
                    for count in 0..=deg {
                        let mut r = q;
                        for j in 0..deg {
                            let t = if j < count { mid } else { at };
                            for i in 0..deg - j {
                                let lo = I::from(*k.get(start + 1 + j + i)?);
                                let hi = I::from(*k.get(endk + 1 + i)?);
                                let u = (t - lo) / (hi - lo);
                                let next = *r.get(i + 1)?;
                                let x = r.get_mut(i)?;
                                *x = *x + (next - *x) * u;
                            }
                        }
                        let v = r.first()?;
                        if !v.is_finite() || v.lo <= 0. {
                            return None;
                        }
                    }
                }
            }
        }
        Some(())
    };
    if rows < cols {
        separate(U).or_else(|| separate(V))
    } else {
        separate(V).or_else(|| separate(U))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BodyqError, beyond_shell,
        rays::{Cast, cast_aim},
    };
    use scx_brep::{Document, RegionId};
    use scx_num::budget::Budget;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    use scx_testkit::bodies::spline_block;

    // A ribbon transverse to the ray through its middle. The middle
    // pole of the quadratic can be behind the ray's tip even when the
    // ribbon itself stays strictly ahead of it. Varying its weight can
    // put the ribbon back in the path with the same Euclidean poles.
    fn ribbon(z: &[f64], weight: f64, shift: f64, swap: bool) -> NurbsSurface<3> {
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let k = if z.len() == 3 {
            vec![0., 0., 0., 1., 1., 1.]
        } else {
            vec![0., 0., 0., 0.25, 0.25, 1., 1., 1.]
        };
        let u = KnotVector::new(2, k).unwrap();
        let (u, v, rows, cols) = if swap {
            (v, u, 2, z.len())
        } else {
            (u, v, z.len(), 2)
        };
        let mut points = vec![];
        let mut weights = vec![];
        for i in 0..rows {
            for j in 0..cols {
                let (i, j) = if swap { (j, i) } else { (i, j) };
                let x = 0.002 * (i as f64 / (z.len() - 1) as f64 - 0.5);
                points.push([shift + x, shift + 0.002 * (j as f64 - 0.5), shift + z[i]]);
                weights.push(if i % 2 == 1 { weight } else { 1. });
            }
        }
        let weights = (weight != 1.).then(|| Net::new(rows, cols, weights).unwrap());
        NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), weights).unwrap()
    }

    #[test]
    fn a_guarded_ray_must_miss_the_whole_net() {
        for shift in [0., 700000.] {
            for swap in [false, true] {
                let p = Point3::new(shift, shift, shift - 1.);
                let n = |z: &[f64], w| ribbon(z, w, shift, swap);
                let misses = |s: &NurbsSurface<3>| {
                    hidden(s, s.domain(), p, Vec3::Z, Vec3::Z, 1., 0.01, &Stop::new()).is_some()
                };
                // z(1/2) is 0.05, clear of the 0.01 guard. The net
                // itself straddles the endpoint, requiring subdivision.
                assert!(misses(&n(&[0.5, -0.4, 0.5], 1.)));
                assert!(misses(&n(&[1., -0.6, 1., -0.6, 1.], 1.5)));
                // A rational interior hit, an exact hit at the tip, one
                // within the guard, and a hit at a repeated knot.
                assert!(!misses(&n(&[0.5, -0.4, 0.5], 2.)));
                assert!(!misses(&n(&[0.5, -0.5, 0.5], 1.)));
                assert!(!misses(&n(&[0.5, -0.49, 0.5], 1.)));
                assert!(!misses(&n(&[1., 1., -0.1, 1., 1.], 1.)));
                let good = n(&[1., 1., 1.], 1.);
                // The two directions must both be covered.
                assert!(
                    hidden(
                        &good,
                        good.domain(),
                        p,
                        Vec3::Z,
                        -Vec3::Z,
                        1.,
                        0.01,
                        &Stop::new()
                    )
                    .is_none()
                );
                let stop = Stop::new();
                stop.set();
                assert!(
                    hidden(&good, good.domain(), p, Vec3::Z, Vec3::Z, 1., 0.01, &stop).is_none()
                );
                let extended = Extent2d::from_bounds(0., 0., 1., 1.1).unwrap();
                assert!(
                    hidden(&good, extended, p, Vec3::Z, Vec3::Z, 1., 0.01, &Stop::new()).is_none()
                );
                let copy = good.clone().as_piece_of(good.into());
                assert!(!misses(&copy));
            }
        }
    }

    #[test]
    fn the_preferred_plane_does_not_hide_the_front_wall() {
        let doc = Document::default();
        let block = spline_block(
            (2, &[0., 0., 0., 1., 1., 1.]),
            &[[0., 0.], [0.5, 0.1], [1., 0.]],
            1.,
            [0., 1.],
            &doc,
        )
        .unwrap();
        let (body, _) = block.draft.finish(&doc).unwrap();
        let back = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.bounding_box().is_some_and(|b| b.min().y > 0.9)
            })
            .unwrap()
            .id();
        for shell in body.shells() {
            let stop = Stop::new();
            let from = |y, d| {
                cast_aim(
                    &body,
                    shell.id(),
                    back,
                    Point3::new(0.5, y, 0.5),
                    d,
                    5.,
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap()
            };
            assert!(matches!(from(-2., Vec3::Y), Cast::Unclean));
            assert!(matches!(from(2.,-Vec3::Y),Cast::Clean(Some(r)) if r==RegionId::OUTSIDE));
            for mut budget in [Budget::new(1 << 19), Budget::unlimited()] {
                assert_eq!(
                    beyond_shell(&body, shell.id(), &mut budget, &stop),
                    Ok(Some(RegionId::OUTSIDE))
                );
            }
            stop.set();
            assert_eq!(
                beyond_shell(&body, shell.id(), &mut Budget::unlimited(), &stop),
                Err(BodyqError::Cancelled)
            );
        }
    }
}
