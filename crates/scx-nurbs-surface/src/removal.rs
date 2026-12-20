// Written for solidcorex. Apache-2.0.
//! Knot removal of a surface within a certified bound, a bound on how far apart two surfaces
//! with paired lines are, and two surfaces joined along a side.
//!
//! A knot is removed from every line of the net along its direction by the equations of
//! insertion read backwards ([`CompatibleCurves::without_knot`](scx_nurbs::CompatibleCurves::without_knot), A5.8 as the curve's removal),
//! and the removal is kept only while a certified bound on how far the surface moved stays
//! within the tolerance. The pin estimates each removal's error from the dropped equation (an
//! exact-arithmetic estimate, a basis maximum found numerically, the tolerance scaled by
//! `wmin / (1 + pmax)` for a rational surface); here the bound is a certificate:
//!
//! * **Paired lines.** Two surfaces on one knot vector across `axis` are
//!   `S(u, v) = sum_j N_j(v) A_j(u)` and `S'(u, v) = sum_j N_j(v) B_j(u)` (lines along u), so
//!   `S - S' = sum_j N_j (A_j - B_j)`, a convex combination: no farther apart than the
//!   farthest pair of lines, which `scx_nurbs::deviation` bounds with every rounding counted.
//! * **Rational surfaces**, through the homogeneous surfaces `(A_P, A_w)` and `(B_P, B_w)`:
//!   `S - S' = ((A_P - B_P) - S' (A_w - B_w)) / A_w`. The numerators are polynomial with paired
//!   lines, so `|A_P - B_P| <= dP` and `|A_w - B_w| <= dw` as above; `A_w` is at least the least
//!   weight of `S`, and `|S'|` at most the largest control point of `S'` (positive weights make
//!   `S'` a convex combination of its points). The bound `(dP + R dw) / wmin` is the pin's
//!   tolerance scaling made a certificate, measured from the origin.
//! * **Many removals.** The surface's parameter box is cut into cells at its knots. A removal
//!   changes the surface only over the knot spans whose basis functions it touches, from
//!   `U[r - p]` to `U[r + p]` about the knot's last copy `r` (outside them the spans have the
//!   same knots and points, bit for bit), so its bound is taken there and added to those cells.
//!   A cell's sum bounds how far the surface moved over it, by the triangle inequality; a
//!   removal is kept only while every cell it touches stays within the tolerance. This is the
//!   pin's per span pair accumulation of error bounds.
//!
//! | solidcore at the pin (`nurbs::srf_tool`, `nurbs::srf_deviation`) | here |
//! |---|---|
//! | `p2::remove_knot_conditional`, `remove_knot_conditional_with_status`, `KnotRemoval` | [`NurbsSurface::remove_knot`], [`SurfaceRemoval`] |
//! | `p2::remove_one_knot`, `remove_conditional_rows`, `cut`, `cut1` (the removal equations and their one-step error) | [`CompatibleCurves::without_knot`](scx_nurbs::CompatibleCurves::without_knot) on the lines, and the certified bound above |
//! | `p3::remove_all_knots`, `remove_knots_kept`, `RemoveAll::step`, `span_maxima`; `p4::remove_knots_constrained` | [`NurbsSurface::remove_knots`] (the kept knots a list per direction; the smallest bound first, as the pin) |
//! | `p3::join` | [`NurbsSurface::joined`]: one knot vector across asked for (the pin asks for equal sizes and degrees there and reads the first surface's knots); a mixed pair made rational through [`CompatibleSurfaces`] |
//! | `srf_deviation::certified_distance` | [`NurbsSurface::distance_along`] for surfaces whose lines pair up (one knot vector across); [`NurbsSurface::distance`] for any two (the `deviation` module) |
//! | `REMOVAL_PARAM_TOL`, `WEIGHT_MIN`/`WEIGHT_MAX` limits | none: a knot is a knot exactly, and a removal whose weights are not positive is not made |

use scx_num::certified::gamma;
use scx_nurbs::deviation::{self, DeviationError};
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::edit::PIECES;
use crate::{CompatibleSurfaces, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// A surface with knots removed, and a certified bound on how far it is from the surface it
/// came from ([`NurbsSurface::remove_knot`], [`NurbsSurface::remove_knots`],
/// [`NurbsSurface::joined`]).
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceRemoval<const D: usize> {
    /// The surface after the removals.
    pub surface: NurbsSurface<D>,
    /// How many knot copies were removed along u and along v.
    pub removed: [usize; 2],
    /// A bound `d >= |S(u, v) - surface(u, v)|` at every parameter of the domain, every
    /// rounding counted; `0` when nothing moved.
    pub bound: f64,
}

/// A distance bound that came back infinite or NaN.
const fn overflow(axis: ParamAxis) -> NurbsSurfaceError {
    NurbsSurfaceError::Deviation {
        axis,
        cause: DeviationError::BoundOverflows,
    }
}

/// The lines of `s` along `axis` as polynomial curves: their points, or with `homogeneous`
/// their homogeneous points `w P` and their weights (`1` for a polynomial surface).
fn line_curves<const D: usize>(
    s: &NurbsSurface<D>,
    axis: ParamAxis,
    homogeneous: bool,
) -> Result<Vec<(NurbsCurve<D>, Option<NurbsCurve<1>>)>> {
    let lines = s.lines(axis)?;
    let knots = lines.knot_vector();
    let n = knots.point_count();
    let curve = |points: Vec<[f64; D]>| {
        NurbsCurve::new(knots.clone(), points, None)
            .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })
    };
    let weight = |w: Vec<[f64; 1]>| {
        NurbsCurve::new(knots.clone(), w, None)
            .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })
    };
    let mut out = Vec::with_capacity(lines.count());
    match (homogeneous, lines.weighted_points(), lines.weights()) {
        (true, Some(wp), Some(w)) => {
            for (p, w) in wp.chunks_exact(n).zip(w.chunks_exact(n)) {
                out.push((
                    curve(p.to_vec())?,
                    Some(weight(w.iter().map(|&x| [x]).collect())?),
                ));
            }
        }
        _ => {
            for p in lines.points().chunks_exact(n) {
                let w = homogeneous.then(|| weight(vec![[1.0]; n])).transpose()?;
                out.push((curve(p.to_vec())?, w));
            }
        }
    }
    Ok(out)
}

impl<const D: usize> NurbsSurface<D> {
    /// A bound `d >= |self(u, v) - other(u, v)|` over the parameters `range` of `axis` and
    /// the whole domain across, for surfaces whose lines along `axis` pair up (one knot vector
    /// across; module docs). Errs with the deviation's cause.
    fn lines_bound(&self, other: &Self, axis: ParamAxis, range: [f64; 2]) -> Result<f64> {
        let across = axis.opposite();
        if self.knot_vector(across) != other.knot_vector(across) {
            return Err(NurbsSurfaceError::LinesUnpaired { axis });
        }
        let dev = |cause| NurbsSurfaceError::Deviation { axis, cause };
        let rational = self.is_rational() || other.is_rational();
        let (a, b) = (
            line_curves(self, axis, rational)?,
            line_curves(other, axis, rational)?,
        );
        let (mut dp, mut dw) = (0.0_f64, 0.0_f64);
        for ((xp, xw), (yp, yw)) in a.iter().zip(&b) {
            dp = dp.max(deviation::distance_within(xp, yp, range).map_err(dev)?);
            if let (Some(xw), Some(yw)) = (xw, yw) {
                dw = dw.max(deviation::distance_within(xw, yw, range).map_err(dev)?);
            }
        }
        if !rational {
            return Ok(dp);
        }
        self.rational_bound(other, dp, dw)
            .ok_or_else(|| overflow(axis))
    }

    /// The bound `(dP + R dw) / wmin` of two rational surfaces (module docs) from a bound
    /// `dp` on their homogeneous numerators' distance and `dw` on their weights'; `None` where
    /// it is not finite.
    pub(crate) fn rational_bound(&self, other: &Self, dp: f64, dw: f64) -> Option<f64> {
        let wmin = self.weights().map_or(1.0, |w| {
            w.points().iter().fold(f64::INFINITY, |m, &x| m.min(x))
        });
        // |S'| through the 1-norm of each control point, which is not below its length.
        let reach = other.points().points().iter().fold(0.0_f64, |m, p| {
            m.max(p.iter().fold(0.0, |s, x| s + x.abs()))
        });
        // the sum of `D` terms, a product, a sum, a quotient and this product round
        #[allow(clippy::arithmetic_side_effects)] // D is a small dimension
        let bound = (dp + reach * dw) / wmin * (1.0 + gamma(D + 4));
        bound.is_finite().then_some(bound)
    }

    /// A bound `d >= |self(u, v) - other(u, v)|` at every parameter of the common domain,
    /// every rounding counted, for two surfaces whose lines along `axis` pair up: one knot
    /// vector across `axis`, the knots along it free (the pin's
    /// `srf_deviation::certified_distance`, module docs). Rational surfaces are bounded too,
    /// through their homogeneous forms.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::LinesUnpaired`] for knot vectors across `axis` that differ;
    /// [`NurbsSurfaceError::Deviation`] over the cause the lines' distance gives (domains that
    /// differ along `axis`, a bound that overflows, a weight lost to rounding).
    pub fn distance_along(&self, other: &Self, axis: ParamAxis) -> Result<f64> {
        let ends = self.knot_vector(axis).ends();
        self.lines_bound(other, axis, [ends.0, ends.1])
    }

    /// The surface with up to `times` copies of the interior knot `u` of `axis` removed, as
    /// many as keep it within `tolerance` of this surface at every parameter, certified
    /// (module docs; the pin's `srf_tool::remove_knot_conditional`). Removals stop at the
    /// first whose bound passes `tolerance` or that cannot be made (a weight that is not
    /// positive, a point that is not finite) or bounded; `removed` may then be `0` (the
    /// surface, cloned).
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Tolerance`] for a `tolerance` that is negative or not finite;
    /// [`NurbsSurfaceError::Edit`] over the knot vector's refusal for a `u` not strictly
    /// inside the domain, or more copies than `u` has.
    pub fn remove_knot(
        &self,
        axis: ParamAxis,
        u: f64,
        times: usize,
        tolerance: f64,
    ) -> Result<SurfaceRemoval<D>> {
        check_tolerance(tolerance)?;
        self.knot_vector(axis)
            .removed(u, times)
            .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
        let mut cells = Cells::new(self, tolerance);
        for _ in 0..times {
            let Some(step) = cells.step(axis, u) else {
                break;
            };
            if !cells.accept(step) {
                break;
            }
        }
        Ok(cells.finish())
    }

    /// The surface with every interior knot along `axes` removed that keeps it within
    /// `tolerance` of this surface, certified (module docs), but the knots listed in `keep`
    /// (`keep[0]` along u, `keep[1]` along v, by value): the pin's
    /// `srf_tool::remove_all_knots` and `remove_knots_constrained`. Copies are removed one at a
    /// time, always the one whose removal moves the surface least, while every cell it
    /// touches stays within the tolerance; the order is the pin's (smallest bound first),
    /// the bound a certificate.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Tolerance`] for a `tolerance` that is negative or not finite.
    pub fn remove_knots(
        &self,
        axes: &[ParamAxis],
        keep: [&[f64]; 2],
        tolerance: f64,
    ) -> Result<SurfaceRemoval<D>> {
        check_tolerance(tolerance)?;
        let mut cells = Cells::new(self, tolerance);
        loop {
            let mut steps: Vec<Step<D>> = Vec::new();
            for axis in [ParamAxis::U, ParamAxis::V] {
                if !axes.contains(&axis) {
                    continue;
                }
                let kept = match axis {
                    ParamAxis::U => keep[0],
                    ParamAxis::V => keep[1],
                };
                for k in interior_knots(cells.current.knot_vector(axis)) {
                    if kept.contains(&k) {
                        continue;
                    }
                    if let Some(step) = cells.step(axis, k) {
                        steps.push(step);
                    }
                }
            }
            steps.sort_by(|a, b| a.bound.total_cmp(&b.bound));
            let mut taken = false;
            for step in steps {
                if cells.accept(step) {
                    taken = true;
                    break;
                }
            }
            if !taken {
                return Ok(cells.finish());
            }
        }
    }

    /// Whether `next` continues this surface past its end along `axis` exactly, as the pieces
    /// a split leaves do (the pin's `topology::brep::sheet::continues`): the same degrees and
    /// rationality, the same knots across bit for bit, `next`'s knots along starting where
    /// this surface's end, and this surface's last line across `next`'s first, points and
    /// weights bit for bit. Such a pair [`joined`](Self::joined) at tolerance `0` moves
    /// nothing.
    #[must_use]
    pub fn continues(&self, next: &Self, axis: ParamAxis) -> bool {
        // The last line across of this net and the first of `next`'s, bit for bit.
        fn line<P: Copy>(net: &Net<P>, axis: ParamAxis, last: bool) -> Option<Vec<P>> {
            let (rows, cols) = (net.nrows(), net.ncols());
            match axis {
                ParamAxis::U => {
                    let i = if last { rows.checked_sub(1)? } else { 0 };
                    net.row(i).map(<[P]>::to_vec)
                }
                ParamAxis::V => {
                    let j = if last { cols.checked_sub(1)? } else { 0 };
                    net.column(j).map(|c| c.copied().collect())
                }
            }
        }
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let bits = |x: &[f64], y: &[f64]| {
            x.len() == y.len() && x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits())
        };
        if self.degree(ParamAxis::U) != next.degree(ParamAxis::U)
            || self.degree(ParamAxis::V) != next.degree(ParamAxis::V)
            || self.is_rational() != next.is_rational()
            || !bits(self.knots(other), next.knots(other))
        {
            return false;
        }
        let meet = matches!(
            (self.knots(axis).last(), next.knots(axis).first()),
            (Some(x), Some(y)) if x.to_bits() == y.to_bits()
        );
        if !meet {
            return false;
        }
        let same_points = match (
            line(self.points(), axis, true),
            line(next.points(), axis, false),
        ) {
            (Some(a), Some(b)) => bits(&a.concat(), &b.concat()),
            _ => false,
        };
        let same_weights = match (self.weights(), next.weights()) {
            (Some(a), Some(b)) => matches!(
                (line(a, axis, true), line(b, axis, false)),
                (Some(x), Some(y)) if bits(&x, &y)
            ),
            (None, None) => true,
            _ => false,
        };
        same_points && same_weights
    }

    /// This surface and `other` joined along `axis`: `other`'s start along `axis` placed at
    /// this surface's end, the two boundary lines across averaged into one, and the joint
    /// knot then removed as often as `tolerance` allows (the pin's `srf_tool::join`). The two
    /// must run over one interval across `axis`; knots there that differ between them are
    /// merged first, by insertion, which moves neither (the pin's #33811; before it the pin
    /// put the second piece's rows on the first's knots); a rational and a polynomial surface
    /// join as rational, and the lower degree along `axis` is raised. The result's
    /// `bound` is how far it is from the two pieces: the move the averaging makes to each
    /// boundary line, certified, plus what the removal moved; the removal takes only what
    /// `tolerance` leaves past the averaging (the pin gives the removal the whole tolerance
    /// and reports no bound).
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Tolerance`] for a `tolerance` that is negative or not finite;
    /// [`NurbsSurfaceError::LinesUnpaired`] for knot vectors across `axis` over other
    /// intervals; those of the knot merge across and of [`NurbsSurface::elevate`];
    /// [`NurbsSurfaceError::Edit`] where the shifted knots
    /// of `other` do not continue this surface's; [`NurbsSurfaceError::Deviation`] where the
    /// averaging cannot be bounded.
    pub fn joined(
        &self,
        other: &Self,
        axis: ParamAxis,
        tolerance: f64,
    ) -> Result<SurfaceRemoval<D>> {
        check_tolerance(tolerance)?;
        if axis == ParamAxis::V {
            let joined = self
                .swapped()
                .joined(&other.swapped(), ParamAxis::U, tolerance)
                .map_err(|e| swap_axis(e, ParamAxis::V))?;
            return Ok(SurfaceRemoval {
                surface: joined.surface.swapped(),
                removed: [joined.removed[1], joined.removed[0]],
                bound: joined.bound,
            });
        }
        let u = ParamAxis::U;
        if self.knot_vector(ParamAxis::V).ends() != other.knot_vector(ParamAxis::V).ends() {
            return Err(NurbsSurfaceError::LinesUnpaired { axis: u });
        }
        // Over one interval across, this merges the knots there (and the degrees), and makes
        // both rational when either is: neither surface moves (#33811).
        let pair = CompatibleSurfaces::from_surfaces(ParamAxis::V, &[self.clone(), other.clone()])?;
        let mut pair = pair.into_surfaces().into_iter();
        let (Some(a), Some(b)) = (pair.next(), pair.next()) else {
            return Err(PIECES);
        };
        let p = a.degree(u).max(b.degree(u));
        let a = a.elevate(u, p - a.degree(u))?;
        let b = b.elevate(u, p - b.degree(u))?;
        let (a_end, b_start) = (a.knot_vector(u).ends().1, b.knot_vector(u).ends().0);
        let shift = a_end - b_start;
        let mut knots = a.knots(u).to_vec();
        knots.pop();
        knots.extend(b.knots(u).iter().skip(p + 1).map(|&k| k + shift));
        let kv = KnotVector::new(p, knots)
            .map_err(|cause| NurbsSurfaceError::Edit { axis: u, cause })?;
        let v = a.knot_vector(ParamAxis::V).clone();
        // The joint line, the average of the two boundary lines (homogeneous when rational).
        let last = a.points().nrows().saturating_sub(1);
        let (joined, a_moved, b_moved) = if let (Some(ap), Some(aw), Some(bp), Some(bw)) = (
            a.weighted_points(),
            a.weights(),
            b.weighted_points(),
            b.weights(),
        ) {
            let jp = joint(ap, bp, mean_point);
            let jw = joint(aw, bw, |x, y| 0.5 * x + 0.5 * y);
            let a_moved = Self::from_homogeneous(
                a.knot_vector(u).clone(),
                v.clone(),
                row_replaced(ap, last, &jp)?,
                row_replaced(aw, last, &jw)?,
            )?;
            let b_moved = Self::from_homogeneous(
                b.knot_vector(u).clone(),
                v.clone(),
                row_replaced(bp, 0, &jp)?,
                row_replaced(bw, 0, &jw)?,
            )?;
            let joined = Self::from_homogeneous(
                kv,
                v,
                rows_joined(ap, bp, &jp)?,
                rows_joined(aw, bw, &jw)?,
            )?;
            (joined, a_moved, b_moved)
        } else {
            let (ap, bp) = (a.points(), b.points());
            let jp = joint(ap, bp, mean_point);
            let a_moved = Self::new(
                a.knot_vector(u).clone(),
                v.clone(),
                row_replaced(ap, last, &jp)?,
                None,
            )?;
            let b_moved = Self::new(
                b.knot_vector(u).clone(),
                v.clone(),
                row_replaced(bp, 0, &jp)?,
                None,
            )?;
            (
                Self::new(kv, v, rows_joined(ap, bp, &jp)?, None)?,
                a_moved,
                b_moved,
            )
        };
        // Over each piece's part the joined surface is that piece with its boundary line
        // moved to the joint (the joint knot has multiplicity `p`): the averaging's bound.
        let averaged = a
            .distance_along(&a_moved, u)?
            .max(b.distance_along(&b_moved, u)?);
        let removal = joined.remove_knot(u, a_end, p, (tolerance - averaged).max(0.0))?;
        let removal = if averaged <= tolerance {
            removal
        } else {
            SurfaceRemoval {
                surface: joined,
                removed: [0, 0],
                bound: 0.0,
            }
        };
        let bound = (averaged + removal.bound) * (1.0 + gamma(2));
        Ok(SurfaceRemoval {
            surface: removal.surface,
            removed: removal.removed,
            bound,
        })
    }
}

/// The midpoint of `x` and `y`.
fn mean_point<const D: usize>(x: &[f64; D], y: &[f64; D]) -> [f64; D] {
    let mut m = [0.0; D];
    for ((m, &x), &y) in m.iter_mut().zip(x).zip(y) {
        *m = 0.5 * x + 0.5 * y;
    }
    m
}

/// The joint row: `mean` of the last row of `a` and the first row of `b`, entry by entry.
fn joint<P: Copy>(a: &Net<P>, b: &Net<P>, mean: impl Fn(&P, &P) -> P) -> Vec<P> {
    let last = a.rows().rev().take(1).flatten();
    let first = b.rows().take(1).flatten();
    last.zip(first).map(|(x, y)| mean(x, y)).collect()
}

/// `net` with row `i` replaced by `row`.
fn row_replaced<P: Copy>(net: &Net<P>, i: usize, row: &[P]) -> Result<Net<P>> {
    let mut values = Vec::with_capacity(net.points().len());
    for (k, r) in net.rows().enumerate() {
        values.extend_from_slice(if k == i { row } else { r });
    }
    Net::new(net.nrows(), net.ncols(), values)
}

/// The rows of `a` but its last, then `joint`, then the rows of `b` but its first.
fn rows_joined<P: Copy>(a: &Net<P>, b: &Net<P>, joint: &[P]) -> Result<Net<P>> {
    let (ra, rb) = (a.nrows(), b.nrows());
    let mut values = Vec::with_capacity((ra + rb).saturating_sub(1) * a.ncols());
    for row in a.rows().take(ra.saturating_sub(1)) {
        values.extend_from_slice(row);
    }
    values.extend_from_slice(joint);
    for row in b.rows().skip(1) {
        values.extend_from_slice(row);
    }
    Net::new((ra + rb).saturating_sub(1), a.ncols(), values)
}

/// An error of the swapped surfaces, its axis put back for the caller's.
fn swap_axis(e: NurbsSurfaceError, axis: ParamAxis) -> NurbsSurfaceError {
    match e {
        NurbsSurfaceError::Edit { axis: a, cause } => NurbsSurfaceError::Edit {
            axis: if a == ParamAxis::U {
                axis
            } else {
                axis.opposite()
            },
            cause,
        },
        NurbsSurfaceError::Deviation { axis: a, cause } => NurbsSurfaceError::Deviation {
            axis: if a == ParamAxis::U {
                axis
            } else {
                axis.opposite()
            },
            cause,
        },
        NurbsSurfaceError::LinesUnpaired { axis: a } => NurbsSurfaceError::LinesUnpaired {
            axis: if a == ParamAxis::U {
                axis
            } else {
                axis.opposite()
            },
        },
        e => e,
    }
}

/// Refuses a tolerance that is negative or not finite.
fn check_tolerance(tolerance: f64) -> Result<()> {
    if tolerance.is_finite() && tolerance >= 0.0 {
        Ok(())
    } else {
        Err(NurbsSurfaceError::Tolerance { value: tolerance })
    }
}

/// The distinct interior knots of `kv`, in order.
fn interior_knots(kv: &KnotVector) -> Vec<f64> {
    let (lo, hi) = kv.ends();
    let mut out: Vec<f64> = Vec::new();
    for &k in kv.knots() {
        if k > lo && k < hi && out.last() != Some(&k) {
            out.push(k);
        }
    }
    out
}

/// One removal tried: the surface after it, the knot's direction, the range of that
/// direction it changes, and its certified bound there.
struct Step<const D: usize> {
    surface: NurbsSurface<D>,
    axis: ParamAxis,
    range: [f64; 2],
    bound: f64,
}

/// The removals made so far, and what each cell of the original surface's parameter box
/// has moved (module docs).
struct Cells<const D: usize> {
    tolerance: f64,
    /// The distinct knots of the original surface along u and v: the cells' edges.
    edges: [Vec<f64>; 2],
    /// The bounds added over each cell, `[iu * (edges v - 1) + iv]`.
    moved: Vec<f64>,
    current: NurbsSurface<D>,
    removed: [usize; 2],
}

impl<const D: usize> Cells<D> {
    fn new(s: &NurbsSurface<D>, tolerance: f64) -> Self {
        let edges = [ParamAxis::U, ParamAxis::V].map(|axis| {
            let mut e: Vec<f64> = s.knots(axis).to_vec();
            e.dedup();
            e
        });
        let cells = edges[0].len().saturating_sub(1) * edges[1].len().saturating_sub(1);
        Self {
            tolerance,
            edges,
            moved: vec![0.0; cells],
            current: s.clone(),
            removed: [0, 0],
        }
    }

    /// One copy of `u` removed along `axis` from the current surface, and its bound over the
    /// spans it changes; `None` when it cannot be made or bounded.
    fn step(&self, axis: ParamAxis, u: f64) -> Option<Step<D>> {
        let kv = self.current.knot_vector(axis);
        let knots = kv.knots();
        let p = kv.degree();
        let r = knots.partition_point(|&k| k <= u).checked_sub(1)?;
        let lo = *knots.get(r.saturating_sub(p))?;
        let hi = *knots.get((r + p).min(knots.len() - 1))?;
        let [surface] = self
            .current
            .edit_lines(axis, |c| Ok([c.without_knot(u)?]))
            .ok()?;
        let bound = self.current.lines_bound(&surface, axis, [lo, hi]).ok()?;
        Some(Step {
            surface,
            axis,
            range: [lo, hi],
            bound,
        })
    }

    /// The cells `step` touches.
    fn touched(&self, step: &Step<D>) -> Vec<usize> {
        let [eu, ev] = &self.edges;
        let nv = ev.len().saturating_sub(1);
        let within = |edges: &[f64], k: usize, axis: ParamAxis| -> bool {
            axis != step.axis
                || edges
                    .get(k)
                    .zip(edges.get(k + 1))
                    .is_some_and(|(&a, &b)| step.range[0] <= a && b <= step.range[1])
        };
        let mut out = Vec::new();
        for iu in 0..eu.len().saturating_sub(1) {
            if !within(eu, iu, ParamAxis::U) {
                continue;
            }
            for iv in 0..nv {
                if within(ev, iv, ParamAxis::V) {
                    out.push(iu * nv + iv);
                }
            }
        }
        out
    }

    /// The sum `a + b` rounded up (the sums of bounds are bounds).
    fn up(a: f64, b: f64) -> f64 {
        (a + b) * (1.0 + gamma(1))
    }

    /// Keeps `step` when every cell it touches stays within the tolerance; whether it did.
    fn accept(&mut self, step: Step<D>) -> bool {
        let touched = self.touched(&step);
        let fits = touched.iter().all(|&c| {
            self.moved
                .get(c)
                .is_some_and(|&m| Self::up(m, step.bound) <= self.tolerance)
        });
        if !fits {
            return false;
        }
        for c in touched {
            if let Some(m) = self.moved.get_mut(c) {
                *m = Self::up(*m, step.bound);
            }
        }
        match step.axis {
            ParamAxis::U => self.removed[0] += 1,
            ParamAxis::V => self.removed[1] += 1,
        }
        self.current = step.surface;
        true
    }

    fn finish(self) -> SurfaceRemoval<D> {
        SurfaceRemoval {
            bound: self.moved.iter().fold(0.0_f64, |m, &x| m.max(x)),
            surface: self.current,
            removed: self.removed,
        }
    }
}
