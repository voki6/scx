// Written for solidcorex. Apache-2.0.
//! Whether a free-form path bends tighter than a profile square to it reaches (PF1091): the
//! skinned route's rule ([`crate::sweep_point_path`]), decided up front before any station is
//! placed.
//!
//! A section square to the path turns, as it moves along, about the path's centre of
//! curvature: a profile point `d` off the path in the section moves at `1 - κ (d · N)` times
//! the path's speed (the rotation-minimising frame, `N` the principal normal). Where `d · N`
//! reaches the radius of curvature `1 / κ`, the walls stop and fold back. The exact sweep
//! refuses an arc whose radius is not more than the zone beyond the profile's reach
//! (`scx_make`'s `clear_of_axes`, [`Refusal::TightArc`]); here each piece of the path is held
//! to the same rule:
//!
//! - **a line** never bends;
//! - **an arc** by its radius, exactly as the exact sweep reads it;
//! - **a free-form span** by its greatest curvature, a certified branch and bound
//!   ([`scx_curve::Curve::greatest`] with [`Measure::Curvature`]): the search gives a value met
//!   on the span and proves no curvature above it by more than its gap. The span is clear
//!   only when that proof puts every radius of curvature more than the zone beyond the reach;
//!   otherwise it is [`Refusal::TightArc`], its `radius` the least radius of curvature met.
//!   The gap is a quarter of the zone, read as a radius at the limit, so a span refused
//!   without being proved tight reaches within a quarter of the zone of the limit, a tie at
//!   the resolution. No sample decides: the answer is certified, and owes nothing.
//!   The search runs first to a coarse gap, [`COARSE_GAP`] of the limit: its value plus that
//!   gap is as much a proved bound as the fine one's, and clears the span when it is under the
//!   limit (PF4863: a cubic quarter turn bending at 0.998 of the limit took 1,859 enclosures
//!   to the fine gap, on a curvature that barely changes along it). Only a span the coarse
//!   bound does not clear is searched again to the fine gap, which decides it as before.
//!
//! The reach is the profile's farthest point from the path at its largest scale, the same
//! isotropic reach the exact sweep reads (a twist or a turning frame may point it any way).
//! The pin has no such check: its curve sweep skins the stations whatever the bend (beyond
//! the pin, 04 12-06).

use scx_curve::{Curve, Measure};
use scx_make::{MakeError, Refusal};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use std::sync::Arc;

use crate::fold::{Fold, SweepFold};
use crate::path_sweep::PathSweepCause;
use crate::point_path::PathCause;
use crate::space_path::{PathSeg, SpaceBezier};

/// The first search's gap, as a part of the curvature limit (module docs): `2^-13`, so a span
/// bending at 0.999 of the limit is cleared without the fine search.
const COARSE_GAP: f64 = 1.0 / 8192.0;

/// What [`clear_of_bends`] found: the folds let through, and each piece's curvature bound.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bends {
    /// The pieces that bend too tightly, under [`SweepFold::Allow`], in path order.
    pub(crate) folds: Vec<Fold>,
    /// Each piece's greatest curvature, proved (1/mm): a line's 0, an arc's its radius's
    /// inverse, a free-form span's the search's value plus its gap.
    pub(crate) most: Vec<f64>,
}

/// Every piece of `segs` bends about a radius more than `zone` beyond `reach` (module docs);
/// under [`SweepFold::Allow`] each piece that does not is returned as a [`Fold`] instead of
/// refused, in path order (empty when the path is clear), with each piece's proved greatest
/// curvature ([`Bends`]).
///
/// # Errors
///
/// [`Refusal::TightArc`] (`piece` the segment) under [`SweepFold::Refuse`], or
/// [`PathSweepCause::Bend`] when the search for a span's greatest curvature gives no answer
/// (its budget, a stop, a span that stops).
pub(crate) fn clear_of_bends(
    segs: &[PathSeg],
    reach: f64,
    zone: f64,
    fold: SweepFold,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bends, PathSweepCause> {
    // a curvature at or above this reaches within the zone of the centre of curvature
    let limit = 1.0 / (reach + zone);
    let mut folds = Vec::new();
    let mut most = Vec::with_capacity(segs.len());
    let mut tight = |f: Fold| match fold {
        SweepFold::Refuse => Err(PathSweepCause::Make(MakeError::Refused(
            Refusal::TightArc {
                piece: f.piece,
                radius: f.radius,
                reach,
            },
        ))),
        SweepFold::Allow => {
            folds.push(f);
            Ok(())
        }
    };
    for (i, seg) in segs.iter().enumerate() {
        match *seg {
            PathSeg::Line { .. } => most.push(0.0),
            PathSeg::Arc {
                a, centre, axis, ..
            } => {
                let d = a - centre;
                let off = axis
                    .normalized()
                    .map(|k| d - k.as_vec() * k.as_vec().dot(d));
                let radius = off.map_or(f64::NAN, Vec3::length);
                most.push(1.0 / radius * (1.0 + gamma(8)));
                if radius.is_nan() || radius - reach <= zone {
                    tight(Fold {
                        piece: i,
                        radius,
                        reach,
                        at: a,
                        toward: off.and_then(|o| (-o).normalized()).map(UnitVec3::as_vec),
                    })?;
                }
            }
            // a helix bends everywhere alike, about the radius (r^2 + c^2) / r, toward its axis
            PathSeg::Helix { a, .. } => {
                let (radius, toward) = helix_bend(seg);
                most.push(1.0 / radius * (1.0 + gamma(8)));
                if radius.is_nan() || radius - reach <= zone {
                    tight(Fold {
                        piece: i,
                        radius,
                        reach,
                        at: a,
                        toward,
                    })?;
                }
            }
            PathSeg::Bezier(b) => {
                let curve = curve_of(&b).ok_or(PathCause::Interval)?;
                // a quarter of the zone, as a radius at the limit
                let fine = 0.25 * zone * limit * limit;
                let over = Extent1d::new(0.0, 1.0).ok_or(PathSweepCause::Station)?;
                let mut greatest = |gap: f64| {
                    curve
                        .greatest(over, Measure::Curvature, gap, budget, stop)
                        .map_err(PathSweepCause::Bend)
                        .map(|found| (found, gap))
                };
                let (found, gap) = match greatest((COARSE_GAP * limit).max(fine))? {
                    (found, gap) if found.value + gap < limit => (found, gap),
                    _ => greatest(fine)?,
                };
                most.push(found.value + gap);
                if found.value.is_nan() || found.value + gap >= limit {
                    let jet = curve.jet::<2>(found.at, Approach::Above);
                    let [d1, d2] = jet.d;
                    let along = d1.length_squared();
                    let toward = (along > 0.0)
                        .then(|| d2 - d1 * (d1.dot(d2) / along))
                        .and_then(Vec3::normalized)
                        .map(UnitVec3::as_vec);
                    tight(Fold {
                        piece: i,
                        radius: 1.0 / found.value,
                        reach,
                        at: jet.point,
                        toward,
                    })?;
                }
            }
        }
    }
    Ok(Bends { folds, most })
}

/// The first piece of `segs` whose curvature met at its start is already at or past the limit
/// for `reach` (the limit [`clear_of_bends`] holds every piece to): a tight bend found without
/// the certified search. Read first for an oblique profile (PF2693), whose reach through its
/// lean may be so large that the search would spend its gap, a quarter of the zone as a
/// radius at a limit near zero, proving what one point shows.
pub(crate) fn tight_at_a_start(segs: &[PathSeg], reach: f64, zone: f64) -> Option<usize> {
    let limit = 1.0 / (reach + zone);
    segs.iter().position(|seg| match *seg {
        PathSeg::Line { .. } => false,
        PathSeg::Arc {
            a, centre, axis, ..
        } => {
            let d = a - centre;
            axis.normalized()
                .map(|k| (d - k.as_vec() * k.as_vec().dot(d)).length())
                .is_some_and(|radius| radius - reach <= zone)
        }
        PathSeg::Helix { .. } => {
            let radius = helix_bend(seg).0;
            radius.is_nan() || radius - reach <= zone
        }
        PathSeg::Bezier(b) => curve_of(&b).is_some_and(|curve| {
            let [d1, d2] = curve.jet::<2>(0.0, Approach::Above).d;
            {
                let speed = d1.length();
                d1.cross(d2).length() >= limit * speed * speed * speed
            }
        }),
    })
}

/// A helix's radius of curvature, `(r^2 + c^2) / r` for radius r and rise c per radian (the
/// same all along it), and the unit direction it bends toward at its start (square to the
/// axis, toward it); NaN for a segment that is not a helix or has no axis or radius.
fn helix_bend(seg: &PathSeg) -> (f64, Option<Vec3>) {
    let PathSeg::Helix {
        a,
        centre,
        axis,
        rise,
        ..
    } = *seg
    else {
        return (f64::NAN, None);
    };
    let Some(k) = axis.normalized().map(UnitVec3::as_vec) else {
        return (f64::NAN, None);
    };
    let d = a - centre;
    let off = d - k * k.dot(d);
    let r = off.length();
    let radius = if r > 0.0 {
        (r * r + rise * rise) / r
    } else {
        f64::NAN
    };
    (radius, (-off).normalized().map(UnitVec3::as_vec))
}

/// The span as a curve on `[0, 1]`: one Bezier piece of its degree, rational with its weights.
fn curve_of(b: &SpaceBezier) -> Option<Curve> {
    let n = b.degree();
    let knots: Vec<f64> = core::iter::repeat_n(0.0, n + 1)
        .chain(core::iter::repeat_n(1.0, n + 1))
        .collect();
    let knots = KnotVector::new(n, knots).ok()?;
    let weighted = b.ctrl().iter().map(|&[x, y, z, _]| [x, y, z]).collect();
    let weights = b.ctrl().iter().map(|&[.., w]| w).collect();
    let c = NurbsCurve::from_homogeneous(knots, weighted, weights).ok()?;
    Some(Curve::Nurbs(Arc::new(c)))
}

/// The unit normal of the plane every piece of `segs` lies in (within rounding, its control
/// points' and an arc's centre, its axis along the normal), where they bend somewhere; `None`
/// otherwise (PF4865). On such a path the rotation-minimising frame turns about the normal
/// with the tangent, so an oblique profile's walls fold only where the curvature times the
/// profile's reach across the normal's cross its plane's normal reaches the lean ([`crate::sweep_point_path`]).
pub(crate) fn one_plane(segs: &[PathSeg]) -> Option<UnitVec3> {
    let mut pts: Vec<Point3> = Vec::new();
    let mut axes: Vec<Vec3> = Vec::new();
    for seg in segs {
        match *seg {
            PathSeg::Line { a, b } => pts.extend([a, b]),
            PathSeg::Arc {
                a, centre, axis, ..
            } => {
                pts.extend([a, centre, seg.end()]);
                axes.push(axis);
            }
            // a helix that rises leaves every plane; one that does not is an arc
            PathSeg::Helix {
                a,
                centre,
                axis,
                rise,
                ..
            } => {
                if rise != 0.0 {
                    return None;
                }
                pts.extend([a, centre, seg.end()]);
                axes.push(axis);
            }
            PathSeg::Bezier(b) => {
                for &[x, y, z, w] in b.ctrl() {
                    if w.is_nan() || w <= 0.0 {
                        return None;
                    }
                    pts.push(Point3::new(x / w, y / w, z / w));
                }
            }
        }
    }
    let base = *pts.first()?;
    let normal = if let Some(&k) = axes.first() {
        k.normalized()?
    } else {
        // the widest cross of two chords from the first point
        let mut best = Vec3::ZERO;
        for (i, &p) in pts.iter().enumerate() {
            for &q in pts.iter().skip(i + 1) {
                let c = (p - base).cross(q - base);
                if c.length_squared() > best.length_squared() {
                    best = c;
                }
            }
        }
        best.normalized()?
    };
    let k = normal.as_vec();
    let scale = pts
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0_f64, f64::max);
    let flat = gamma(64) * scale;
    let on = pts.iter().all(|&p| k.dot(p - base).abs() <= flat);
    let square = axes.iter().all(|a| {
        a.normalized()
            .is_some_and(|u| u.as_vec().cross(k).length() <= gamma(64))
    });
    (on && square).then_some(normal)
}
