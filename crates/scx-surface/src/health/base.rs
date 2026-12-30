// Written for solidcorex. Apache-2.0.
//! The base tests 1, 4, 5 and 6 of the pin's `SmSurface::AssertValid` on a NURBS surface
//! (row `PT44b`): a flat corner, a crease across a knot, a nearly singular side, and an
//! open surface whose opposite sides partly coincide.

use std::sync::Arc;

use scx_curve::Curve;
use scx_curve::proximity::Overlap;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::{EPS_LEN, ZONE_DEFAULT};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Flaw, NET_TOL};
use crate::Surface;
use scx_nurbs_surface::closure::{Tol, closes, join_lines};

/// `SM_ANG_TOL_DEG`: the angle under which `Su` and `Sv` at a corner are parallel (test 1).
const FLAT_CORNER_DEG: f64 = 0.5;

/// The cosine of the curve continuity angle, half a degree: one-sided tangents of an iso line
/// closer than this are one direction (test 4).
const COS_HALF_DEG: f64 = 0.999_961_923_064_171_3;

/// The cosine of one degree: one-sided normals closer than this make a smooth join (test 4,
/// "our standard angle limit").
const COS_ONE_DEG: f64 = 0.999_847_695_156_391_3;

/// The section tolerance of the default zone, `2 SM_ZONE_TOL_3D`: below it a vector is zero
/// (test 1's degenerate partials).
const XSECT: f64 = super::SECTION_TOL;

/// The approximation tolerance of the default zone, `SM_ZONE_TOL_3D / 2` (tests 5 and 6).
const APPROX: f64 = 0.5 * ZONE_DEFAULT;

/// Samples along a side (test 5) and along a boundary (test 6).
const SIDE_SAMPLES: usize = 5;

fn ends(s: &NurbsSurface<3>, axis: ParamAxis) -> (f64, f64) {
    s.knot_vector(axis).ends()
}

fn uv_of(axis: ParamAxis, along: f64, across: f64) -> [f64; 2] {
    match axis {
        ParamAxis::U => [along, across],
        ParamAxis::V => [across, along],
    }
}

fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

fn index(axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => 0,
        ParamAxis::V => 1,
    }
}

fn partials_from(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> Option<[Vec3; 2]> {
    let jet = s.jet::<1>(uv, side).ok()?;
    Some([
        Vec3::from_array(jet.get(1, 0)?),
        Vec3::from_array(jet.get(0, 1)?),
    ])
}

fn point_at(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> Option<Point3> {
    s.point(uv, side).ok().map(Point3::from_array)
}

/// The approach from inside the domain at `t` of `[t0, t1]`.
fn inward(t: f64, t1: f64) -> Approach {
    if t >= t1 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// Whether the partials `su` and `sv` at a corner make it flat (test 1's corner test): both
/// longer than the section tolerance and parallel within half a degree, so the surface has no
/// normal there. A maker that knows a corner's partials before it builds (a Coons or Gordon
/// patch's are its sides' tangents there) reads the same test.
#[must_use]
pub fn partials_flat(su: Vec3, sv: Vec3) -> bool {
    su.length() > XSECT
        && sv.length() > XSECT
        && su.is_parallel_to(sv, FLAT_CORNER_DEG.to_radians())
}

/// Test 1, `GetFlatCorners`: the first natural corner whose partials are both non-zero and
/// parallel within half a degree, corners in the pin's order `(u0, v0)`, `(u0, v1)`,
/// `(u1, v0)`, `(u1, v1)`.
pub(super) fn flat_corner(s: &NurbsSurface<3>) -> Option<Flaw> {
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    [(false, false), (false, true), (true, false), (true, true)]
        .into_iter()
        .find(|&(at_u1, at_v1)| {
            let (u, v) = (if at_u1 { u1 } else { u0 }, if at_v1 { v1 } else { v0 });
            let Some([su, sv]) = partials_from(s, [u, v], [inward(u, u1), inward(v, v1)]) else {
                return false;
            };
            partials_flat(su, sv)
        })
        .map(|(u_max, v_max)| Flaw::FlatCorner { u_max, v_max })
}

/// The ends of a direction of a surface's natural domain: a range's, or one period's from its
/// base; `None` for a direction without both.
fn natural_ends(d: ParamDomain) -> Option<(f64, f64)> {
    match d {
        ParamDomain::Bounded(e) => Some((e.min(), e.max())),
        ParamDomain::Periodic { period, base, .. } => Some((base, base + period)),
        _ => None,
    }
}

/// The flat corners of surface `s` (the pin's `Surface::flat_corners` with its points, which
/// test 1 reads): the corners of its natural domain where `Su` and `Sv`, read from inside the
/// domain, are both longer than the section tolerance and parallel within half a degree, so
/// the surface has no normal there. Their points, in the pin's corner order `(u0, v0)`,
/// `(u0, v1)`, `(u1, v0)`, `(u1, v1)`, each tested (the pin's WR-384 reads every corner). A
/// domain with a direction that has no two ends has no corners, and a corner where a partial
/// vanishes (a pole) is not flat.
#[must_use]
pub fn flat_corners(s: &Surface) -> Vec<Point3> {
    flat_corner_params(s)
        .into_iter()
        .map(|uv| s.point(uv))
        .collect()
}

/// The parameters of [`flat_corners`], in the same order: the corners of the natural domain
/// where the surface has no normal.
#[must_use]
pub fn flat_corner_params(s: &Surface) -> Vec<Point2> {
    let dom = s.domain();
    let (Some((u0, u1)), Some((v0, v1))) = (natural_ends(dom.u), natural_ends(dom.v)) else {
        return Vec::new();
    };
    [(u0, v0), (u0, v1), (u1, v0), (u1, v1)]
        .into_iter()
        .filter_map(|(u, v)| {
            let uv = Point2::new(u, v);
            let jet = s.jet::<1>(uv, [inward(u, u1), inward(v, v1)]);
            let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
            partials_flat(su, sv).then_some(uv)
        })
        .collect()
}

/// Test 4, `CalculateContinuities` of both directions at least G1: at each interior knot
/// of `axis` repeated at least the degree (a lower multiplicity keeps the iso lines C1, so
/// their tangents turn only where they vanish, which tests 3 and the B-spline tests read),
/// at the lines [`join_lines`] reads (the pin's samples of the other direction, an iso line
/// that is a point skipped, PF1069), the iso line's one-sided tangents turn by
/// more than half a degree and the one-sided normals by more than one degree. U knots
/// first; the first crease found ([`Flaw::Crease`]). Sampled as [`creased_at`] is (owed
/// [`Owed::SurfaceHealth`](scx_num::cert::Owed::SurfaceHealth)).
#[must_use]
pub fn crease(s: &NurbsSurface<3>) -> Option<Flaw> {
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        let knots = full_knots(s, axis);
        if knots.is_empty() {
            return None;
        }
        // the lines are the same at every knot: read once per axis, not once per knot (each
        // takes iso lines of the whole net; row PF1615)
        let lines = join_lines(s, axis);
        knots
            .into_iter()
            .find(|&knot| creased_on(s, axis, knot, &lines))
            .map(|knot| Flaw::Crease { axis, knot })
    })
}

/// The interior knots of `axis` repeated at least the degree, increasing: where test 4 reads
/// `s` ([`crease`]).
fn full_knots(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
    let p = s.degree(axis);
    let (t0, t1) = ends(s, axis);
    s.knot_vector(axis)
        .breakpoints()
        .filter(|&(t, m)| t0 < t && t < t1 && m >= p)
        .map(|(t, _)| t)
        .collect()
}

/// Whether `s` creases across the iso line at `knot` of `axis` as test 4 reads it ([`crease`]):
/// at one of the lines [`join_lines`] reads, the one-sided tangents along `axis` turn by more
/// than half a degree and the one-sided normals by more than one degree. Sampled as the pin's
/// `CalculateContinuities` is (owed [`Owed::SurfaceHealth`](scx_num::cert::Owed::SurfaceHealth)):
/// a crease between the lines read is not seen. A knot that is not a full one is never creased
/// (its iso lines are C1).
#[must_use]
pub fn creased_at(s: &NurbsSurface<3>, axis: ParamAxis, knot: f64) -> bool {
    if !full_knots(s, axis).contains(&knot) {
        return false;
    }
    creased_on(s, axis, knot, &join_lines(s, axis))
}

/// [`creased_at`] at a full knot `knot` of `axis`, read on the lines `lines` ([`join_lines`]
/// of `s` along `axis`).
fn creased_on(s: &NurbsSurface<3>, axis: ParamAxis, knot: f64, lines: &[f64]) -> bool {
    let (_, w1) = ends(s, other(axis));
    lines.iter().any(|&w| {
        let side = |a| {
            let mut sides = [a, a];
            if let Some(x) = sides.get_mut(index(other(axis))) {
                *x = inward(w, w1);
            }
            sides
        };
        let uv = uv_of(axis, knot, w);
        let (Some(below), Some(above)) = (
            partials_from(s, uv, side(Approach::Below)),
            partials_from(s, uv, side(Approach::Above)),
        ) else {
            return false;
        };
        let k = index(axis);
        let (Some(&tb), Some(&ta)) = (below.get(k), above.get(k)) else {
            return false;
        };
        let (lb, la) = (tb.length(), ta.length());
        if lb <= EFF_ZERO || la <= EFF_ZERO || tb.dot(ta) > COS_HALF_DEG * lb * la {
            return false;
        }
        let [bu, bv] = below;
        let [au, av] = above;
        let (nb, na) = (bu.cross(bv), au.cross(av));
        let (mb, ma) = (nb.length(), na.length());
        mb > EFF_ZERO && ma > EFF_ZERO && nb.dot(na) <= COS_ONE_DEG * mb * ma
    }) && !exact_join(s, axis, knot)
}

/// At multiplicity p the adjacent spans meet at control row i.
/// Equal homogeneous control differences give the same one-sided
/// derivatives up to the (positive) ratio of the two knot widths.
/// The shared row has the same transverse derivative. This survives
/// perspective division wherever the weight is positive, so evaluating
/// derivatives in world coordinates cannot establish a crease here.
/// Singularities are still subject to the separate regularity tests.
fn exact_join(s: &NurbsSurface<3>, axis: ParamAxis, knot: f64) -> bool {
    fn midpoint(a: f64, b: f64, c: f64) -> bool {
        // FastTwoSum, larger magnitude first. Require zero residual.
        let (x, y) = if a.abs() >= c.abs() { (a, c) } else { (c, a) };
        let sum = x + y;
        sum.is_finite() && sum == b + b && y == sum - x
    }
    let knots = s.knots(axis);
    let at = knots.partition_point(|&x| x < knot);
    let Some(i) = at.checked_sub(1) else {
        return false;
    };
    if i == 0 || s.degree(axis) == 0 || knots.partition_point(|&x| x <= knot) - at != s.degree(axis)
    {
        return false;
    }
    let net = s.weighted_points().unwrap_or_else(|| s.points());
    let u = axis == ParamAxis::U;
    let n = if u { net.ncols() } else { net.nrows() };
    let get = |a, b| {
        let (r, c) = if u { (a, b) } else { (b, a) };
        let [x, y, z] = *net.get(r, c)?;
        let w = match s.weights() {
            Some(ws) => *ws.get(r, c)?,
            None => 1.0,
        };
        (w > 0.0).then_some([x, y, z, w])
    };
    (0..n).all(|j| {
        let (Some(a), Some(b), Some(c)) = (get(i - 1, j), get(i, j), get(i + 1, j)) else {
            return false;
        };
        a.into_iter()
            .zip(b)
            .zip(c)
            .all(|((x, y), z)| midpoint(x, y, z))
    })
}

/// The mean partial lengths over the pin's 4 x 4 grid (`ApproxDerivativeLengths`).
fn mean_partials(s: &NurbsSurface<3>) -> [f64; 2] {
    const AT: [f64; 4] = [0.15, 0.35, 0.65, 0.85];
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    let (mut sum, mut n) = ([0.0, 0.0], 0.0);
    for a in AT {
        for b in AT {
            let uv = [u0 + a * (u1 - u0), v0 + b * (v1 - v0)];
            if let Some([su, sv]) = partials_from(s, uv, [Approach::Below; 2]) {
                sum = [sum[0] + su.length(), sum[1] + sv.length()];
                n += 1.0;
            }
        }
    }
    if n == 0.0 {
        [0.0, 0.0]
    } else {
        [sum[0] / n, sum[1] / n]
    }
}

/// Test 5, `GetSingularities`: the first natural side (`u0`, `v0`, `u1`, `v1`, the pin's
/// order) that is approximately singular (its 5 samples' speed along it times its length
/// and its box within the approximation tolerance) but not singular (speeds within
/// `10 sqrt(EFF_ZERO)` of the surface's size and box within the scaled zero).
pub(super) fn nearly_singular(s: &NurbsSurface<3>) -> Option<Flaw> {
    let mean = mean_partials(s);
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    let size = [mean[0] * (u1 - u0), mean[1] * (v1 - v0)];
    let deriv_tol = (size[0] * size[0] + size[1] * size[1]).sqrt().max(1.0) * EFF_ZERO_SQRT * 10.0;
    // (constant axis, at its max end): u0, v0, u1, v1
    [
        (ParamAxis::U, false),
        (ParamAxis::V, false),
        (ParamAxis::U, true),
        (ParamAxis::V, true),
    ]
    .into_iter()
    .find(|&(axis, at_max)| {
        let along = other(axis);
        let (c0, c1) = ends(s, axis);
        let c = if at_max { c1 } else { c0 };
        let (a0, a1) = ends(s, along);
        let len = a1 - a0;
        let mut singular = true;
        let mut pts = Vec::with_capacity(SIDE_SAMPLES);
        for j in 0..SIDE_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let f = j as f64 / (SIDE_SAMPLES - 1) as f64;
            let t = a0 + f * len;
            let uv = uv_of(along, t, c);
            let Some(d) = partials_from(s, uv, [Approach::Below; 2]) else {
                return false;
            };
            let Some(p) = point_at(s, uv, [Approach::Below; 2]) else {
                return false;
            };
            let speed = d.get(index(along)).map_or(0.0, |v| v.length());
            if len * speed > APPROX {
                return false;
            }
            singular &= len * speed <= deriv_tol;
            pts.push(p);
        }
        let Some(b) = Extent3d::hull(pts) else {
            return false;
        };
        if b.max_length() > APPROX {
            return false;
        }
        let size_along = size.get(index(along)).copied().unwrap_or(0.0);
        !(singular && b.max_length() <= EFF_ZERO * (1.0 + size_along))
    })
    .map(|(axis, at_max)| Flaw::NearlySingular { axis, at_max })
}

/// The pieces of `c` over its domain that each have one hull (a NURBS curve's knot spans,
/// [`Curve::hull_breaks`]), each with its interval and the box of its hull grown by the
/// hull's rounding. `None` where the curve has no hull.
fn hulled_pieces(c: &Curve) -> Option<Vec<(Extent1d, Extent3d)>> {
    let Curve::Nurbs(n) = c else {
        return None;
    };
    let d = n.domain();
    let breaks = c.hull_breaks(d.min(), d.max())?;
    breaks
        .windows(2)
        .filter_map(|w| match w {
            [a, b] if a < b => Some((*a, *b)),
            _ => None,
        })
        .map(|(a, b)| {
            let (points, slack) = c.hull_points(a, b)?;
            let hull = Extent3d::hull(points)?.expanded(slack)?;
            Some((Extent1d::new(a, b)?, hull))
        })
        .collect()
}

/// Test 6, the opposite natural sides of an open direction do not partly coincide: for
/// each direction (U then V) not closed, with neither side point sized, the two sides (the
/// iso curves at the direction's ends, exactly) run together over a stretch within the
/// section tolerance, proved ([`Curve::proved_overlap`]), while the sides are not one (that
/// is a closed direction). The pin's coincidence checker's `RangeOfValues`
/// (`global_coincidence_checker` on `create_iso_boundaries`): each side is cut in three
/// while a piece turns a half turn or more ([`Curve::coincidence_pieces`]), and two pieces
/// overlap where the drops of their own ends on each other bound a run along which they
/// are proved together
/// ([`Curve::proved_overlap`]). Two sides that only meet (at a corner, or at both ends,
/// parting between) have no such run, as the pin finds none. Beyond the pin (the
/// coordinator's PF2121 ruling, truth over the pin), sides that coincide over a stretch
/// whose ends are no such drops, as sides that coincide from a shared corner, are found
/// span by span ([`hulled_pieces`]: a run of two NURBS curves that agree ends at an end of
/// a knot span of each) at the length resolution ([`EPS_LEN`]). Not at the section
/// tolerance: sides that part from where they meet lie within it over a stretch that
/// shrinks to the meeting point with the radius, which a span next to it may hold whole
/// (row PF5853: a blend's rails at its two vanishing ends, flagged or not by where the
/// march put its knots). A side that cannot be read as a curve (an unclamped end) is not
/// tested, as before.
pub(super) fn sides_overlap(s: &NurbsSurface<3>) -> Option<Flaw> {
    // the pin's section tolerance of two boundaries of the default zone: their zones summed
    let x_tol = XSECT;
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        if closes(s, axis, Tol::Within(NET_TOL)) {
            return None;
        }
        let (c0, c1) = ends(s, axis);
        let side = |c: f64| s.iso(axis, c).ok().map(|n| Curve::Nurbs(Arc::new(n)));
        let (first, second) = (side(c0)?, side(c1)?);
        if let (Curve::Nurbs(a), Curve::Nurbs(b)) = (&first, &second)
            && separated::proved(a, b, x_tol).is_some()
            && first.coincidence_pieces(a.domain(), x_tol).is_some()
            && second.coincidence_pieces(b.domain(), x_tol).is_some()
        {
            return None;
        }
        let (p1, p2) = (hulled_pieces(&first)?, hulled_pieces(&second)?);
        let size = |p: &[(Extent1d, Extent3d)]| {
            p.iter()
                .map(|(_, h)| *h)
                .reduce(Extent3d::union)
                .map_or(0.0, |h| h.max_length())
        };
        // the pin's degenerate side (a point) is not compared
        if size(&p1) <= APPROX || size(&p2) <= APPROX {
            return None;
        }
        // the search is bounded by the pieces of each pair (`proved_overlap`'s own cap);
        // the health check takes no budget from its caller
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        // the pin's range (rows PF2121, PF5853): each side cut in three while a piece turns
        // a half turn or more, and two pieces overlap where the drops of their own ends
        // bound a run along which they lie together at the section tolerance
        let bounded = |c: &Curve| match c.domain() {
            ParamDomain::Bounded(d) => Some(d),
            _ => None,
        };
        let (d1, d2) = (bounded(&first)?, bounded(&second)?);
        let (Some(u1), Some(u2)) = (
            first.coincidence_pieces(d1, x_tol),
            second.coincidence_pieces(d2, x_tol),
        ) else {
            // as the pin's, a comparison that fails fails the test
            return Some(Flaw::SidesOverlap { axis });
        };
        let ranged = u1.iter().any(|i1| {
            u2.iter().any(|i2| {
                matches!(
                    first.proved_overlap(i1, &second, i2, x_tol, &mut budget, &stop),
                    Ok(Overlap::Proved(_)) | Err(_)
                )
            })
        });
        if ranged {
            return Some(Flaw::SidesOverlap { axis });
        }
        // beyond the pin (the coordinator's PF2121 ruling, truth over the pin): sides that
        // coincide over a stretch whose ends are no drops of the pieces' ends, as sides that
        // coincide from a shared corner, compared span by span at the length resolution.
        // Not at the section tolerance: sides that only meet (at a corner, or at both ends
        // as a blend's rails at its vanishing ends) part from the meeting point within the
        // tolerance over a stretch that shrinks to it with the radius, and a span next to
        // it may lie wholly in that stretch
        let radius = EPS_LEN * (1.0 + size(&p1).max(size(&p2)));
        let overlaps = p1.iter().any(|(i1, h1)| {
            p2.iter().any(|(i2, h2)| {
                h1.expanded(radius)
                    .and_then(|h| h.intersect(*h2))
                    .is_some()
                    // as the pin's, a comparison that fails fails the test
                    && matches!(
                        first.proved_overlap(i1, &second, i2, radius, &mut budget, &stop),
                        Ok(Overlap::Proved(_)) | Err(_)
                    )
            })
        });
        overlaps.then_some(Flaw::SidesOverlap { axis })
    })
}

#[path = "base/separated.rs"]
mod separated;

#[cfg(test)]
mod join_tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    fn patch(
        axis: ParamAxis,
        origin: f64,
        width: f64,
        bent: f64,
        rational: bool,
    ) -> NurbsSurface<3> {
        let k = KnotVector::new(
            2,
            vec![0., 0., 0., 1., 1., 1. + width, 1. + width, 1. + width],
        )
        .unwrap();
        let l = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let mut pts = vec![];
        let mut w = vec![];
        let u = axis == ParamAxis::U;
        let (nr, nc, rows, cols) = if u { (5, 2, k, l) } else { (2, 5, l, k) };
        for i in 0..nr {
            for j in 0..nc {
                let (a, b) = if u { (i, j) } else { (j, i) };
                let z = if a > 2 { bent * (a - 2) as f64 } else { 0.0 };
                let r = if b == 0 { 1.0 } else { 0.5 };
                pts.push([origin + a as f64, origin + b as f64, origin + z]);
                w.push(r);
            }
        }
        NurbsSurface::new(
            rows,
            cols,
            Net::new(nr, nc, pts).unwrap(),
            rational.then(|| Net::new(nr, nc, w).unwrap()),
        )
        .unwrap()
    }
    #[test]
    fn exact_homogeneous_join_does_not_hide_a_genuine_turn() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            for origin in [0., 1_000_000., -1_000_000.] {
                for width in [0.5, 1.0, 2.0] {
                    for rational in [false, true] {
                        for bend in [0., -0.125, 0.125, 0.000000001] {
                            let s = patch(axis, origin, width, bend, rational);
                            assert_eq!(exact_join(&s, axis, 1.), bend == 0.);
                            assert_eq!(creased_at(&s, axis, 1.), bend.abs() > 0.1);
                        }
                    }
                }
            }
        }
    }
}
