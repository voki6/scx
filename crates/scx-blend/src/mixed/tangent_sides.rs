// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/nurbs/b_spline_surface_n_lib/p2.rs`
// (pin 08ddd4cd09, PF1119), upstream `SmBSplineSurfaceNLib.cpp`.
// Changes: only WR-547's `make_coons_patch_tangent_to_sides` and its pieces are taken (a partial
// move). `tangent_to_sides` keeps its refinements (8, 16, 32, 64 spans), its 0.5 degree
// resolution and `coons_takes`'s no-worse rule, on the exact rational patch, refined as
// `refine_to_spans` (`refined`, `new_knots`: each new knot inserted once, PF3868). `project_rows`
// is `project_coons_side_rows` with no face sides. `angles` reads each side's largest angle at
// common stations (`coons_common_stations`, `coons_side_angle`) where the pin encloses them
// (`station_enclosure`, `SideAngle`), so the patch stays Sampled; `support_normal`, `side_uv`,
// `approach` and `largest` are written here.
//! The pin's WR-547 (`make_coons_patch_tangent_to_sides`, `PF1119`): a corner patch tangent
//! to the surfaces along its sides to within the seam check's angle. A bicubically blended
//! Coons patch ([`super::concave_nxn`]'s `pin_fill`) meets its cross-boundary fields only
//! where their twists agree at the corners; where two rounds of different curvature meet it
//! takes the mean twist and leaves both rounds at an angle. A copy of the patch is refined
//! to 8, 16, 32 and 64 spans each way and the control points next to each side moved into
//! the side's tangent planes ([`project_rows`]), until every side reads within the target.
//!
//! As the pin: a copy is taken only where it is no worse, side by side, than the bare patch
//! and every copy taken before it, to the resolution ([`RESOLUTION`]): its largest angle on
//! each side at most the held copy's plus the resolution, so a tie goes to the finer copy
//! and a chain of ties cannot drift. Not the pin: the pin bounds each station's rounding
//! and compares enclosures; here the angles are read at common stations (the finest copy's
//! knots and the middles between them), so the patch stays Sampled
//! ([`Owed::MixedCorner`](scx_num::cert::Owed::MixedCorner), as the bare patch); and the
//! patch is the exact rational one, refined as the pin refines its own ([`refined`]), the
//! points moved with their weights kept. Each new knot is inserted once (exact to
//! rounding), not raised to a Bezier break, so the net grows by one row per knot, not by
//! the degree (row `PF3868`: a 10 x 5 Mixed corner of four pieces each way at 64 spans is a
//! 101 x 81 net, not 641 x 321). Next to a side the patch's cross derivative is `w1 (P1 - S) - w0 (P0 - S)` over the weights' sum, whose
//! second term lies along the side to the span's length: refined, a moved row is tangent to
//! within that.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::algebra::{self, MixedStep, Srf};

/// The pin's refinements (`COONS_REFINEMENTS`): spans each way.
const REFINEMENTS: [usize; 4] = [8, 16, 32, 64];

/// The seam check's tangent angle (`ANG_TOL_DEG`, 0.5 degrees), in radians: the target, and
/// the resolution a copy is compared to (`COONS_RESOLUTION`).
const RESOLUTION: f64 = 0.5 * (core::f64::consts::PI / 180.0);

/// Stations per span of the finest copy: its knots and the middles between them.
const STATIONS: usize = 2 * 64;

/// A side's support and the side's uv on it over `[0, 1]`, in `pin_fill`'s order: `v = 0`,
/// `v = 1`, `u = 0`, `u = 1`; `None` for a point side.
pub(crate) type On = [Option<(Arc<Surface>, Curve2)>; 4];

/// The patch `srf` (`pin_fill`'s, on `[0, 1]` each way) made tangent to its sides' supports
/// `on` (module docs), as a NURBS surface: the last copy taken, else the bare patch.
pub(crate) fn tangent_to_sides(srf: &Srf, on: &On) -> Result<NurbsSurface<3>, MixedStep> {
    let bare = algebra::srf_to_bspline(srf)?;
    let first = angles(&bare, on);
    let mut held = vec![first];
    let mut best = None;
    for spans in REFINEMENTS {
        if held.last().is_some_and(|h| largest(h) <= RESOLUTION) {
            break;
        }
        let Some(copy) = project_rows(&refined(&bare, spans)?, on) else {
            continue;
        };
        let read = angles(&copy, on);
        let no_worse = held.iter().all(|h| {
            h.iter().zip(&read).all(|(was, now)| match (was, now) {
                (Some(a), Some(b)) => *b <= a + RESOLUTION,
                (None, None) => true,
                _ => false,
            })
        });
        if no_worse {
            held.push(read);
            best = Some(copy);
        }
    }
    Ok(best.unwrap_or(bare))
}

/// The knots the pin's `refine_to_spans` inserts into `knots` (ascending;
/// `refinement_new_knots`): each span longer than `1 / spans` of the whole cut into equal
/// pieces no longer than that. The `1e-9` is the pin's: a span within rounding of a whole
/// number of pieces takes no extra piece.
fn new_knots(knots: &[f64], spans: usize) -> Vec<f64> {
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Vec::new();
    };
    let max_span = (last - first) / spans as f64;
    let mut out = Vec::new();
    for pair in knots.windows(2) {
        let &[lo, hi] = pair else {
            continue;
        };
        let length = hi - lo;
        let pieces = (length / max_span - 1.0e-9).ceil() as usize;
        for k in 1..pieces {
            out.push(lo + length * k as f64 / pieces as f64);
        }
    }
    out
}

/// `patch` refined as the pin's `refine_to_spans` in u, then v: each of [`new_knots`]
/// inserted once (Boehm's insertion, exact to rounding; the surface is unchanged).
/// [`MixedStep::Table`] where an insertion is refused, which a knot strictly inside a span
/// never is.
fn refined(patch: &NurbsSurface<3>, spans: usize) -> Result<NurbsSurface<3>, MixedStep> {
    let mut out = patch.clone();
    for axis in [ParamAxis::U, ParamAxis::V] {
        for t in new_knots(out.knots(axis), spans) {
            out = out.insert_knot(axis, t, 1).map_err(|_| MixedStep::Table)?;
        }
    }
    Ok(out)
}

/// The largest of the sides' angles.
fn largest(sides: &[Option<f64>; 4]) -> f64 {
    sides.iter().flatten().fold(0.0, |a, &b| a.max(b))
}

/// The point of side `side` at `s`, in the patch's parameters.
fn side_uv(side: usize, s: f64) -> Point2 {
    match side {
        0 => Point2::new(s, 0.0),
        1 => Point2::new(s, 1.0),
        2 => Point2::new(0.0, s),
        _ => Point2::new(1.0, s),
    }
}

/// The side from which a parameter on the patch's closed domain is read: inward at its ends.
fn approach(x: f64) -> Approach {
    if x >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The unit normal of side `side`'s support at `s` along the side.
fn support_normal(on: &On, side: usize, s: f64) -> Option<Vec3> {
    let (surface, uv) = on.get(side)?.as_ref()?;
    let n = surface.normal(uv.point(s), [Approach::Above; 2])?;
    Some(n.as_vec())
}

/// Each side's largest angle between the patch's normal and its support's, at the common
/// stations where both have one (`None` for a point side, or a side with no such station).
fn angles(patch: &NurbsSurface<3>, on: &On) -> [Option<f64>; 4] {
    let s = Surface::Nurbs(Arc::new(patch.clone()));
    core::array::from_fn(|side| {
        let mut worst = None;
        for k in 0..=STATIONS {
            let t = k as f64 / STATIONS as f64;
            let uv = side_uv(side, t);
            let (Some(n), Some(m)) = (
                s.normal(uv, [approach(uv.x), approach(uv.y)]),
                support_normal(on, side, t),
            ) else {
                continue;
            };
            let n = n.as_vec();
            let a = scx_num::fmath::atan2(n.cross(m).length(), n.dot(m).abs());
            worst = Some(worst.map_or(a, |w: f64| w.max(a)));
        }
        worst
    })
}

/// The pin's `sm_ProjectCoonsSideRows` (with no face sides): each control point next to a
/// side moved, by the least distance, into the tangent plane of that side's support at the
/// point's Greville station along the side; a point next to two sides onto the mean of
/// their planes. Every plane is read from the unmoved net. `None` for a net with fewer than
/// 5 points either way (a point next to two opposite sides).
fn project_rows(patch: &NurbsSurface<3>, on: &On) -> Option<NurbsSurface<3>> {
    let net = patch.points();
    let (nu, nv) = (net.nrows(), net.ncols());
    if nu < 5 || nv < 5 {
        return None;
    }
    let ku = patch.knots(ParamAxis::U);
    let kv = patch.knots(ParamAxis::V);
    let (pu, pv) = (ku.len() - nu - 1, kv.len() - nv - 1);
    let greville = |knots: &[f64], degree: usize, i: usize| -> Option<f64> {
        let sum: f64 = knots.get(i + 1..=i + degree)?.iter().sum();
        Some(sum / degree as f64)
    };
    let at = |i: usize, j: usize| net.get(i, j).map(|p| Point3::new(p[0], p[1], p[2]));
    let mut points = net.clone();
    for i in 1..nu - 1 {
        for j in 1..nv - 1 {
            // the sides this point is next to: (side, the side's point it stands off)
            let mut sides: Vec<(usize, usize, usize)> = Vec::with_capacity(2);
            if i == 1 {
                sides.push((2, 0, j));
            }
            if i == nu - 2 {
                sides.push((3, nu - 1, j));
            }
            if j == 1 {
                sides.push((0, i, 0));
            }
            if j == nv - 2 && sides.len() < 2 {
                sides.push((1, i, nv - 1));
            }
            if sides.is_empty() {
                continue;
            }
            let mut p = at(i, j)?;
            let mut planes: Vec<(Vec3, f64)> = Vec::with_capacity(2);
            let single = sides.len() == 1;
            for (side, ai, aj) in sides {
                let s = if side < 2 {
                    greville(ku, pu, i)?
                } else {
                    greville(kv, pv, j)?
                };
                let Some(n) = support_normal(on, side, s) else {
                    continue;
                };
                let edge = at(ai, aj)?;
                // At a collapsed end the first row can run back over
                // the rib. Projection alone keeps that reversed tangent.
                // Compare the inward components in the support plane,
                // ignoring shear along the rib. Use the second row's
                // secant at the first row's Greville distance only when
                // the two rows disagree. Keep joint constraints intact.
                if single && on.get(1)?.is_none() && side >= 2 {
                    let along = at(ai, j + 1)? - at(ai, j - 1)?;
                    let across = along.cross(n);
                    let next = 2 * i - ai;
                    let secant = at(next, j)? - edge;
                    if (p - edge).dot(across) * secant.dot(across) < 0. {
                        let start = greville(ku, pu, ai)?;
                        let first = greville(ku, pu, i)? - start;
                        let second = greville(ku, pu, next)? - start;
                        if first.abs() < second.abs() {
                            p = edge + secant * (first / second);
                        }
                    }
                }
                planes.push((n, n.dot(p - edge)));
            }
            match planes[..] {
                [] => continue,
                [(n, d)] => p -= n * d,
                [(n0, d0), (n1, d1), ..] => {
                    // both planes are near the corner's tangent plane, their line far off:
                    // onto their mean plane, which leaves each a second-order miss
                    let mean = if n0.dot(n1) < 0.0 { n0 - n1 } else { n0 + n1 };
                    let Some(mean) = mean.normalized() else {
                        continue;
                    };
                    let mean = *mean;
                    let (a0, a1) = (p - n0 * d0, p - n1 * d1);
                    let d = 0.5 * (mean.dot(p - a0) + mean.dot(p - a1));
                    p -= mean * d;
                }
            }
            *points.row_mut(i)?.get_mut(j)? = [p.x, p.y, p.z];
        }
    }
    patch.with_points(points).ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    #[test]
    fn new_knots_cut_each_long_span_into_equal_pieces() {
        // one span over [0, 1] at 4 spans: three knots at the quarters
        assert_eq!(new_knots(&[0.0, 0.0, 1.0, 1.0], 4), vec![0.25, 0.5, 0.75]);
        // a span of exactly 1 / spans takes no knot; one of 3 / 4 takes two at its thirds
        let k = new_knots(&[0.0, 0.25, 1.0], 4);
        assert_eq!(k.len(), 2);
        assert!((k[0] - 0.5).abs() < 1e-15 && (k[1] - 0.75).abs() < 1e-15);
        // repeated knots (a Bezier break) add nothing
        assert!(new_knots(&[0.0, 0.5, 0.5, 1.0], 2).is_empty());
        assert!(new_knots(&[], 8).is_empty());
    }

    /// The refined patch is the same surface, each new knot inserted once: the net grows
    /// by one row per knot, not by the degree (row `PF3868`).
    #[test]
    fn refined_inserts_each_knot_once_and_keeps_the_surface() {
        let (du, dv) = (5, 3);
        let ku = KnotVector::new(du, [vec![0.0; du + 1], vec![1.0; du + 1]].concat()).unwrap();
        let kv = KnotVector::new(dv, [vec![0.0; dv + 1], vec![1.0; dv + 1]].concat()).unwrap();
        let mut pts = Vec::new();
        let mut w = Vec::new();
        for i in 0..=du {
            for j in 0..=dv {
                let (x, y) = (i as f64, j as f64);
                pts.push([x, y, scx_num::fmath::sin(x * 0.7 + y * 1.3)]);
                w.push(1.0 + 0.1 * ((i + 2 * j) % 3) as f64);
            }
        }
        let bare = NurbsSurface::new(
            ku,
            kv,
            Net::new(du + 1, dv + 1, pts).unwrap(),
            Some(Net::new(du + 1, dv + 1, w).unwrap()),
        )
        .unwrap();
        let fine = refined(&bare, 64).unwrap();
        assert_eq!(fine.points().nrows(), du + 1 + 63);
        assert_eq!(fine.points().ncols(), dv + 1 + 63);
        for a in 0..=10_u8 {
            for b in 0..=10_u8 {
                let uv = [f64::from(a) / 10.0, f64::from(b) / 10.0];
                let side = [approach(uv[0]), approach(uv[1])];
                let (p, q) = (bare.point(uv, side).unwrap(), fine.point(uv, side).unwrap());
                let d = Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2]));
                assert!(d < 1e-12, "moved {d} at {uv:?}");
            }
        }
    }
}
