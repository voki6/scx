// Written for solidcorex. Apache-2.0.
//! An integral exclusion for normal controls at the boundary of a band.
//!
//! The two branches of a fold witness are graphs over a disc of area
//! A > pi * zone² / 4. Their oriented area vectors have norm at least A.
//! As in `curved_fold`, their mean gradients require directions too far
//! apart to fit in one cone of cosine 0.54. It suffices to bound the
//! integrated normals of both branches, even if a pointwise proof near
//! a stationary corner fails.
//!
//! Let z be a proposed axis and D(N) = 5/8 |z| |N| - z.N. For any
//! subregion, D(integral N) <= integral max(0,D(N)) over the whole band
//! by subadditivity. A bound below |z| zone² / 16 gives cosine greater
//! than 5/8 - 1/(4 pi) > 0.54. No exceptional area is discarded.
use super::{Budget, I, Stop, X, iv, mid};
use scx_num::vector3d::Vec3;

// Upper bound on the integral of the positive part of a degree-five
// Bernstein row. The only possible positive coefficient is at t=0.
// Drop the nonpositive tail, then the common factor (1-t)^4. Integrate
// the triangle under a(1-t)+5bt up to its zero for a>0, b<=0.
fn tip(row: [f64; 6]) -> Option<I> {
    if !row.iter().all(|v| v.is_finite()) || row[1..].iter().any(|&v| v > 0.) {
        return None;
    }
    if row[0] <= 0. {
        return Some(iv(0.));
    }
    let a = iv(row[0]);
    let den = iv(2.) * (a - iv(5.) * iv(row[1]));
    if den.lo <= 0. || !den.is_finite() {
        return None;
    }
    Some(a * a / den)
}

// The input is a full 5/8-width subpatch in v, with all U binomial
// multipliers still present. Each row has ordinary Bernstein controls
// in the local v direction starting at the outer edge.
pub(super) fn clear(
    rows: &[X],
    min_weight: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if rows.is_empty()
        || !rows.len().is_multiple_of(18)
        || rows.len() > 18 * 16
        || !min_weight.is_finite()
        || min_weight <= 0.
        || !zone.is_finite()
        || zone <= 0.
    {
        return None;
    }
    stop.check().ok()?;
    budget.charge(rows.len() as u64).ok()?;
    let axis = rows
        .iter()
        .fold(Vec3::new(0., 0., 0.), |s, &p| {
            let v = mid(p);
            s + v / v.length()
        })
        .normalized()?
        .as_vec()
        .map(iv);
    let len = axis.norm();
    if !(len.is_finite() && len.lo > 0.) {
        return None;
    }
    let c = iv(0.625) * len;
    let count = rows.len() / 6;
    let mut total = iv(0.);
    let mut factor = 1u64;
    for (i, row) in rows.as_chunks::<6>().0.iter().enumerate() {
        // Up to degree 47 the recurrence fits u64 and the binomials
        // are exactly representable in binary64, including on wasm32.
        if i != 0 {
            factor = factor * (count - i) as u64 / (i as u64);
        }
        let coeff = row.map(|v| (c * v.norm() - axis.dot(v)).hi);
        total = total + tip(coeff)? / iv(factor as f64);
    }
    // tensor omits 2*d, the V span contributes 5/8 and each Bernstein
    // polynomial in U integrates to 1/(3*d). W is at least min_weight.
    let w = iv(min_weight);
    let lhs = iv(5.) * total;
    let rhs = iv(0.75) * len * iv(zone) * iv(zone) * w * w * w;
    (lhs.is_finite() && rhs.is_finite() && lhs.hi < rhs.lo).then_some(())
}

#[cfg(test)]
mod tests {
    use super::super::{Form, bands, net, vec};
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    #[test]
    fn tip_encloses_the_positive_integral_and_rejects_an_interior_reversal() {
        for a in [0., 1e-14, 0.125, 1., 2., 8.] {
            for b in [0., -0.125, -1., -17.] {
                let v = tip([a, b, 0., 0., 0., 0.]).unwrap();
                // Exact integral up to the zero of the linear factor,
                // using (1-t)^4 and the substitution s=1-t.
                let s = if a == 0. { 1. } else { -5. * b / (a - 5. * b) };
                let exact = (a - 5. * b) * (1. - scx_num::fmath::powi(s, 6)) / 6.
                    + b * (1. - scx_num::fmath::powi(s, 5));
                assert!(v.hi >= 0. && v.hi >= exact - 1e-13);
            }
        }
        for j in 1..6 {
            let mut r = [-1.; 6];
            r[j] = 1e-12;
            assert!(tip(r).is_none());
        }
        assert!(tip([f64::NAN; 6]).is_none());
    }

    #[test]
    fn physical_area_not_parameter_width_controls_the_bound() {
        for count in [3usize, 6, 9, 33, 48] {
            for weight in [0.125, 1., 4.] {
                let w = weight * weight * weight;
                for scale in [0.001, 1., 1e3] {
                    let upward = vec([0., 0., w * scale * scale]);
                    let mut data = vec![upward; count * 6];
                    let run = |p: &[X], zone| {
                        clear(p, weight, zone, &mut Budget::unlimited(), &Stop::new())
                    };
                    data[0] = -upward * iv(1e-7);
                    assert!(run(&data, 1e-5 * scale).is_some());
                    assert!(run(&data, 1e-10 * scale).is_none());
                    data[0] = -upward;
                    assert!(run(&data, 1e-5 * scale).is_none());
                    data[0] = upward;
                    data[(count / 2) * 6 + 2] = -upward;
                    assert!(run(&data, 1e-5 * scale).is_none());
                }
            }
        }
    }

    #[test]
    fn actual_reversed_sheet_never_gets_a_clearance() {
        let knots = || KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        // x=(1-2u)^2, y=v, z=t*u. Oppositely oriented graphs over
        // every interior disc of the unit square, in a thin slab.
        for off in [0., 750000.] {
            for t in [0., 1e-7, -1e-7] {
                for weight in [0.25, 1., 2.] {
                    let mut pts = vec![];
                    for (i, x) in [1., -1., 1.].into_iter().enumerate() {
                        for y in [0., 0.5, 1.] {
                            pts.push([off + x, off + y, off + t * (i as f64) * 0.5]);
                        }
                    }
                    let patch = NurbsSurface::new(
                        knots(),
                        knots(),
                        Net::new(3, 3, pts).unwrap(),
                        Some(Net::new(3, 3, vec![weight; 9]).unwrap()),
                    )
                    .unwrap();
                    for form in [Form::Stored, Form::Euclidean, Form::Both] {
                        let c = net(&patch, 2, &mut Budget::unlimited(), form, true).unwrap();
                        assert!(
                            bands(&patch, 2, &c, 1e-5, &mut Budget::unlimited(), &Stop::new())
                                .is_none()
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn incomplete_net_cancellation_bad_weights_and_zero_budget_fall_back() {
        let data = [vec([0., 0., 1.]); 18];
        let stop = Stop::new();
        assert!(clear(&data, 1., 1e-5, &mut Budget::new(0), &stop).is_none());
        for v in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(clear(&data, v, 1e-5, &mut Budget::unlimited(), &stop).is_none());
            assert!(clear(&data, 1., v, &mut Budget::unlimited(), &stop).is_none());
        }
        assert!(clear(&data[..17], 1., 1e-5, &mut Budget::unlimited(), &stop).is_none());
        stop.set();
        assert!(clear(&data, 1., 1e-5, &mut Budget::unlimited(), &stop).is_none());
    }
}
