// Written for solidcorex. Apache-2.0.
//! The numbers a ruled strip along a chain of edges is checked and refined by, for the law
//! extension (a strip leaving the edges at a constant angle to their surface) and the ruled
//! surface it is built as (the pin's `surface/ruled_strip`, #22629). Each strip has an edge (its
//! base curve) and a far edge, with one parameter between them, joined by straight rulings.
//!
//! - The angle: the law extension's angle to the surface, at most [`ANGLE_LIMIT`] either way,
//!   as the angle from the surface's normal a ruled surface takes ([`ruling_angle`]).
//! - Folding: where the far edge runs against the edge (or stands still), the rulings between
//!   have crossed and the strip overlaps itself ([`folds`], [`strip_folds`] at
//!   [`FOLD_SAMPLES`] parameters).
//! - Closeness: a free far edge is fitted to its rulings' ends; it strays when it passes more
//!   than a tolerance ([`far_tolerance`]) from them at any of [`STRAY_SAMPLES`] parameters
//!   ([`strays`]; sampled only, no whole-span bound). The edge's spans are then halved
//!   (`scx_nurbs::KnotVector::span_midpoints`), at most [`MAX_HALVINGS`] times.
//! - A straight strip whose corners leave no length along its edge ([`cut_away`]).
//! - The strip up to a target: halved while it folds, then lengthened by bisection toward the
//!   fold until the target cuts it ([`up_to_target`], the pin's ops search).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `ruling_angle -> Option<f64>` | [`ruling_angle`]: `Result`, [`StripError::AngleOutOfRange`] |
//! | `strip_folds`, `strays -> Option<bool>` (`None` for a point not evaluated, a distance or a tolerance that is not a number) | `Result<bool, `[`StripError`]`>`: [`StripError::NotEvaluated`], [`StripError::NotANumber`] |
//! | `sqrt`-free plain `f64` vectors | [`Vec3`] |
//! | `FAR_TOLERANCE`, `STRAY_SAMPLES` and the others | the same numbers |
//!
//! No recursion. What [`strays`] guarantees is the samples only: a far edge that leaves the
//! tolerance and comes back between two of them is not caught (the pin's known limit, kept:
//! the rulings' ends move at a rate that needs the face's curvature, which this is not given).

use scx_num::vector3d::Vec3;

/// The largest law-extension angle (radians, either way): a right angle, where the strip stands
/// along the surface's normal (a perpendicular extension; pin #31971). An angle past it within
/// [`ANGLE_ROUNDING`] (a right angle typed in degrees and converted) is taken as the right angle.
pub const ANGLE_LIMIT: f64 = core::f64::consts::FRAC_PI_2;

/// How far past [`ANGLE_LIMIT`] (radians) an angle is still taken as the right angle: the
/// rounding of a right angle converted from degrees, with room to spare.
pub const ANGLE_ROUNDING: f64 = 1e-12;

/// How near its rulings' ends a law strip's far edge passes, in parts of the body's size and the
/// strip's length together ([`far_tolerance`]).
pub const FAR_TOLERANCE: f64 = 1e-5;

/// Parameters along a strip, ends included, where [`strip_folds`] compares its far edge with its
/// edge.
pub const FOLD_SAMPLES: usize = 64;

/// Parameters along a free strip, ends included, where [`strays`] measures its far edge against
/// its rulings' ends.
pub const STRAY_SAMPLES: usize = 64;

/// Most rounds of halving a free strip's spans while its far edge strays.
pub const MAX_HALVINGS: usize = 6;

/// Why a strip check has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StripError {
    /// The angle is not finite or lies past [`ANGLE_LIMIT`] either way.
    AngleOutOfRange,
    /// The strip could not be evaluated at a sample.
    NotEvaluated,
    /// A distance or the tolerance is not a number (the tolerance must be finite and not
    /// negative): nothing is accepted that was not measured.
    NotANumber,
}

/// The angle from the surface's normal, turned away from the face, that a ruled surface takes
/// for a law extension at `angle` to the surface (0: tangent to it, positive toward the side the
/// face's normal points to): `pi/2 - angle`.
///
/// # Errors
///
/// [`StripError::AngleOutOfRange`] for an angle that is not finite or lies past `+-`[`ANGLE_LIMIT`]
/// by more than [`ANGLE_ROUNDING`]; within it, the right angle itself (0 or `pi`).
pub fn ruling_angle(angle: f64) -> Result<f64, StripError> {
    if angle.is_finite() && angle.abs() <= ANGLE_LIMIT + ANGLE_ROUNDING {
        Ok(core::f64::consts::FRAC_PI_2 - angle.clamp(-ANGLE_LIMIT, ANGLE_LIMIT))
    } else {
        Err(StripError::AngleOutOfRange)
    }
}

/// How near its rulings' ends the far edge of a law strip `length` long, on a body of `size`,
/// must pass: [`FAR_TOLERANCE`] of the two together.
#[must_use]
pub fn far_tolerance(size: f64, length: f64) -> f64 {
    FAR_TOLERANCE * (size + length)
}

/// Whether a strip folds where its edge runs along `along` and its far edge, at the same
/// parameter, along `far`: the far edge does not run forward with the edge (its tangent's
/// component along the edge's is not positive, past rounding), so the rulings there have
/// crossed. A tangent that is not a number folds.
#[must_use]
pub fn folds(along: Vec3, far: Vec3) -> bool {
    let ahead = far.dot(along).partial_cmp(&(1e-9 * along.dot(along)));
    ahead != Some(core::cmp::Ordering::Greater)
}

/// Whether a strip folds anywhere at [`FOLD_SAMPLES`] + 1 parameters `f` from 0 to 1, `at(f)`
/// giving its edge's and its far edge's tangents there ([`folds`]).
///
/// # Errors
///
/// [`StripError::NotEvaluated`] where `at` cannot evaluate one.
pub fn strip_folds(mut at: impl FnMut(f64) -> Option<(Vec3, Vec3)>) -> Result<bool, StripError> {
    for i in 0..=FOLD_SAMPLES {
        let (along, far) = at(i as f64 / FOLD_SAMPLES as f64).ok_or(StripError::NotEvaluated)?;
        if folds(along, far) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a far edge strays more than `tol` from its rulings' ends at any of
/// [`STRAY_SAMPLES`] + 1 parameters `f` from 0 to 1, `at(f)` giving the far edge's point and the
/// ruling's end there. `Ok(false)` guarantees the far edge lies within `tol` of the ruling's end
/// at each sample, every distance measured finite; between two samples nothing is measured.
///
/// # Errors
///
/// [`StripError::NotEvaluated`] where `at` cannot evaluate one; [`StripError::NotANumber`] for a
/// distance that is not finite, or a tolerance that is not finite and not negative.
pub fn strays(
    tol: f64,
    mut at: impl FnMut(f64) -> Option<(Vec3, Vec3)>,
) -> Result<bool, StripError> {
    if !(tol.is_finite() && tol >= 0.0) {
        return Err(StripError::NotANumber);
    }
    for i in 0..=STRAY_SAMPLES {
        let (far, end) = at(i as f64 / STRAY_SAMPLES as f64).ok_or(StripError::NotEvaluated)?;
        let off = (far - end).length();
        if !off.is_finite() {
            return Err(StripError::NotANumber);
        }
        if off > tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The next, shorter length tried for a strip up to a target while it folds: half of `length`.
#[must_use]
pub fn halved_length(length: f64) -> f64 {
    0.5 * length
}

/// The length halfway between a strip `lo` long that the target missed and one `hi` long that
/// folded, tried next; halved first, so lengths near the largest finite number do not overflow.
#[must_use]
pub fn length_between(lo: f64, hi: f64) -> f64 {
    0.5 * lo + 0.5 * hi
}

/// Whether a straight strip's far edge, from corner to corner (`step`), leaves no more than
/// `eps` along its edge's direction `direction`: the corners have cut the strip away.
#[must_use]
pub fn cut_away(step: Vec3, direction: Vec3, eps: f64) -> bool {
    step.dot(direction) <= eps
}

/// Most halvings of a strip up to a target while it folds ([`up_to_target`]; the pin's ops
/// `FOLD_HALVINGS`).
pub const FOLD_HALVINGS: usize = 60;

/// Most bisections between a strip the target missed and one that folded ([`up_to_target`];
/// the pin's ops `FOLD_BISECTIONS`).
pub const FOLD_BISECTIONS: usize = 24;

/// What [`up_to_target`] found.
#[derive(Debug, Clone, PartialEq)]
pub enum Reach<T> {
    /// The strip cut at the target.
    Cut(T),
    /// No strip that does not fold reaches the target, and none folds: the target is missed.
    Missed,
    /// The strip folds before it reaches the target (or so near the fold it can't be built).
    Folded,
}

/// The strip up to a target, found by building strips of several lengths (the pin's ops
/// `ruled_strip::up_to_target`): `attempt(length)` builds the strip `length` long and cuts it
/// at the target, `Ok(Some(cut))` where the target cuts it, `Ok(None)` where the target misses
/// it (wholly or in part), `Err(e)` where it fails, `folds(&e)` telling a strip that folds
/// over itself.
///
/// The first strip is `reach` long. While it folds it is halved ([`halved_length`], at most
/// [`FOLD_HALVINGS`] times); the first that does not fold is taken if the target cuts it. One
/// that the target misses short of a strip that folded is lengthened again by bisection
/// between the two ([`length_between`], at most [`FOLD_BISECTIONS`] times). So only a target
/// the strip reaches before it folds is accepted.
///
/// Unlike the pin, a strip that fails in the bisection for a reason `folds` does not name is
/// not taken as folding: its error is passed on. A caller whose strips fail to build when
/// nearly folded (the far edge shrinking to a point) names that failure in `folds`.
///
/// # Errors
///
/// The first error of `attempt` that is not a fold.
pub fn up_to_target<T, E>(
    reach: f64,
    mut attempt: impl FnMut(f64) -> Result<Option<T>, E>,
    folds: impl Fn(&E) -> bool,
) -> Result<Reach<T>, E> {
    let mut length = reach;
    let mut fold_at = None;
    let mut found = None;
    for _ in 0..FOLD_HALVINGS {
        match attempt(length) {
            Ok(cut) => {
                found = Some(cut);
                break;
            }
            Err(e) if folds(&e) => {
                fold_at = Some(length);
                length = halved_length(length);
            }
            Err(e) => return Err(e),
        }
    }
    let Some(cut) = found else {
        return Ok(Reach::Folded);
    };
    Ok(match (cut, fold_at) {
        (Some(cut), _) => Reach::Cut(cut),
        (None, None) => Reach::Missed,
        (None, Some(mut hi)) => {
            let mut lo = length;
            for _ in 0..FOLD_BISECTIONS {
                let mid = length_between(lo, hi);
                match attempt(mid) {
                    Ok(Some(cut)) => return Ok(Reach::Cut(cut)),
                    Ok(None) => lo = mid,
                    Err(e) if folds(&e) => hi = mid,
                    Err(e) => return Err(e),
                }
            }
            Reach::Folded
        }
    })
}
