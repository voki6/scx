// Written for solidcorex. Apache-2.0.
//! A plane against a NURBS face whose net lies on one side of it, up to rows next to a side
//! of its domain (row `PF1502`, rig 2903's rim round: the corner patches against the floor
//! they leave tangentially, whose stored tangent row sits a unit of rounding below it).
//!
//! **Heights.** With positive weights a NURBS surface's height over a plane is
//! `h(u, v) = sum N_i(u) M_j(v) H_ij / sum N_i M_j w_ij`, `H_ij = w_ij h_ij` the height of
//! the homogeneous control point (each found exactly, in expansions, on the surface's own
//! stored points, then bounded by doubles checked against the exact value). Take the rows
//! of controls across one parameter `t` (`k` the row's index from the domain's low end,
//! `p >= 1` the degree, clamped knots `T`, no interior knot past multiplicity `p`), and a
//! sign `s`. Where every control of every row `k >= p` has `s H > 0`, at least `H_min`,
//! and the rows `k < p` have `s H >= -H_neg` (`H_neg >= 0`), a common point (`h = 0`) has
//! `0 >= H_min F(t) - H_neg (1 - F(t))`, `F(t) = sum_{k >= p} N_k(t)` (the other
//! parameter's functions sum to one), so `F(t) <= R = H_neg / (H_min + H_neg)`.
//!
//! **Reach.** `F` does not decrease (`F' = p N_{p, p-1} / (T_{2p} - T_p) >= 0`), and on the
//! first span `[a, b] = [T_p, T_{p+1}]` it is `N_p(t) = (t - a)^p / prod_{j=1..p}(T_{p+j} - a)`
//! (Cox-de Boor: on its first span a basis function is that product). So for any
//! `a < t_1 <= b` with `N_p(t_1) > R`, a common point has `t < t_1`: it lies within `t_1 - a`
//! in parameter of the domain's low side (likewise the high side, on the mirrored knots).
//! `t_1` is `a` plus twice `(R prod)^(1/p)`, and `N_p(t_1) > R` is checked in outward
//! interval arithmetic; `R = 0` (no row below the plane, the exact case) gives the side.
//!
//! **Fewer near rows** (row `PF5876`: a setback corner's patch tangent to the top of a block
//! along its rim row, its tangent row on the plane to rounding). The split need not be at
//! row `p`: for any `q <= p` whose rows `k >= q` all clear the plane (at least `H_min`) and
//! whose rows `k < q` dip at most `H_neg`, the same sum gives `F_q(t) <= R` with
//! `F_q = sum_{k >= q} N_k`, which does not decrease either
//! (`F_q' = p N_{q, p-1} / (T_{q+p} - T_q) >= 0`). Where only the rim row and the tangent row
//! lie on the plane (`q = 2`) and they dip by rounding alone, `F_q` grows as `(t - a)^q`, not
//! `(t - a)^p`: on the quartic patch the reach goes from about `R^(1/4)`, past the allowance
//! (the pair was asked and refused `Unresolved` along the tangent joint), to about `R^(1/2)`,
//! far under it. Every `q` from the least that clears up to `p` is read, each `t_1` checked
//! by evaluating the basis at it in outward interval arithmetic (Cox-de Boor,
//! [`first_span_basis`]), and the narrowest strip is kept; `q = p` is read as before, so no
//! pair it decided changes.
//!
//! **Two meeting strips.** A tangent rim can end at another rim. In
//! each non-end column `j` let `m_j > 0` bound the signed homogeneous
//! heights from below starting at row two. Let `-d_j <= 0` bound the two
//! near rows from below. Reserve half of each `m_j` for the end column.
//! Outside the first strip, `F_2(u) / (1 - F_2(u)) > max_j 2 d_j / m_j`,
//! so the unreserved half clears the near rows. If the two near entries
//! of the end column are nonnegative and its far entries dip by at most
//! `d_end`, the reserve clears that dip outside the second strip, where
//! `F_1(v) / (1 - F_1(v)) > 2 d_end / min_j m_j`. Thus the numerator
//! is strictly positive off the union. Both boundary checks must pass.
//! Where the corner itself dips, [`joint_reach`] instead bounds the
//! product of both tails.
//!
//! The rough-height filter therefore allows one common end column
//! to fail in rows two and beyond. It only admits candidates for the
//! exact proof. A periodic seam need not be a boundary, and a linear
//! direction or a net without far rows cannot use this split.
//!
//! **Within the allowance.** A point of the face at parameter `t < t_1` reaches the face's
//! boundary along the iso-line to the domain's side within `t_1 - a` in parameter (the
//! face lies in the domain, so the side's point, if in the face, is on its boundary), so
//! within `(t_1 - a) |S_t|` in space, `|S_t|` certified over the strip `[a, t_1]`
//! ([`super::band::speeds`]); its boundary edges lie within the face's accuracy of that,
//! or within their measured gap where the recorded accuracy leaves no room
//! ([`boundary_within`]: 2903's patches record the allowance itself).
//! Where that is within the pair's allowance no common point scores past it, and the pair
//! holds no crossing. No tolerance is chosen: the reach comes from the net's own heights
//! (on 2903 the tangent row's `H_neg` is one unit of rounding, so the reach is ~1e-8 of
//! the allowance), and it is decided before anything is asked.
//!
//! **Beyond a rim's plane** (row `PF3699`, SolidCraft's #737 and #756 fin joins: two lofted
//! bands stacked on one oblique section, joined along it by a union). Two faces neither of
//! which is a plane can stand the same way: a NURBS face whose rim row lies in a plane (a
//! loft's end section), its far rows clear of it on one side, and the other face beyond that
//! plane over its whole box, but for a reach `past` read from its piece boxes and its patches'
//! hulls (the readings scx-boolean's `stands_clear` proves the same union with, kept in
//! `scx_surface::rim_plane`). The plane is the rim row's own, its unit normal as doubles; the
//! heights are exact over it as above. A common point then has `s h <= past`, not `h = 0`, so
//! `sum N_k M_j s H_kj <= past |z| w_max` (the weights sum against the basis to at most their
//! largest), and the bound above reads with `H_min - E` and `H_neg + E` for `E` that right
//! side: `F(t) <= (H_neg + E) / (H_min + H_neg)`. The reach, the strip and the boundary's room
//! follow as above. Each face is read as the net in turn, the other not a plane (that pair is
//! the plane's, above); decided before anything is asked. On the fin joins the two walls part
//! by a straight angle along the rim, where no band is proved and the intersector refused
//! beside a seam vertex (`Unresolved`, 8.7e-6); the wall's rim row is on the plane to
//! rounding and the other wall's hull reaches past it by rounding, so the reach is far under
//! the allowance.
//!
//! **A procedural face's net** (row `PF4833`: the pin's one seamed dimple face over a through
//! hole's rim grown past its radius, the revolution of the tube's arc from the top down to the
//! apex, tangent to the grown top along the rim circle). A procedural face against a plane is
//! read as its net, within its certified bound `pad` of the face at the same parameters
//! (`cross` module doc, "Procedural faces as their nets"). A common point of the plane and the
//! face is then a point of the net within `pad` of the plane, read as the other face beyond a
//! rim's plane is (`E` for `pad`), and the face's point at a parameter lies within `pad` of
//! the net's, so the reach along the face is the net's plus `2 pad`. Asked whole, the pair's
//! pieces held both the tangent rim and the apex row, whose critical set is not isolated, and
//! the intersector refused at a piece the size of the hole's radius.

use core::cell::OnceCell;
use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::rim_plane::{hulls_in_domain, past_boxes, past_hulls, rim_plane};

/// Whether the plane of one of `a`, `b` meets the other, a NURBS surface, only within the
/// allowance of that face's boundary, from the net (module doc); false for any other pair
/// of kinds. `fits(k, strip, room)` says whether face `k`'s boundary edges lie within
/// `room` of its boundary's images in uv over `strip`; `allowed` is the pair's allowance.
pub(super) fn meets_near_sides_only(
    a: &Surface,
    b: &Surface,
    boxes: [Extent2d; 2],
    pads: [f64; 2],
    allowed: f64,
    mut fits: impl FnMut(usize, Extent2d, f64) -> bool,
) -> bool {
    let (plane, s, n, k) = match (a, b) {
        (Surface::Plane(p), Surface::Nurbs(n)) => (p, b, n, 1),
        (Surface::Nurbs(n), Surface::Plane(p)) => (p, a, n, 0),
        _ if pads == [0.0; 2] => return beyond_rims(a, b, boxes, allowed, fits),
        _ => return false,
    };
    let f = plane.frame();
    let at = (f.origin(), f.z().as_vec());
    // A procedural face's net within `pad` of it (module doc, "A procedural face's net").
    let pad = pads.get(k).copied().unwrap_or(f64::INFINITY);
    let extra = if pad > 0.0 {
        match homogeneous(pad, at.1, n) {
            Some(e) => e,
            None => return false,
        }
    } else {
        0.0
    };
    // perf: ask for exact heights only when a single side or an
    // eligible pair of sides survives the interval test (row PF3162).
    // For a pair the end column may dip through the plane.
    let rough = rough_heights(at, n);
    if !SIDES.into_iter().any(|side| {
        far_rows_may_clear(n, rough.as_deref(), side)
            || (pad == 0.0 && rows_may_clear(n, rough.as_deref(), side, 2, true))
    }) {
        return false;
    }
    let Some(heights) = heights(at, n) else {
        return false;
    };
    [1.0, -1.0].into_iter().any(|way| {
        [ParamAxis::U, ParamAxis::V].into_iter().any(|axis| {
            [false, true].into_iter().any(|high| {
                let side = Side { way, axis, high };
                let Some((reach, strip)) = within(s, n, &heights, side, extra) else {
                    return false;
                };
                // What the reach, and twice the pad, leave of the allowance, rounded down.
                let reach = Ivl::from(reach).add_ulp(Ivl::from(2.0).mul_ulp(Ivl::from(pad)));
                let room = Ivl::from(allowed).sub_ulp(reach).lo;
                room >= 0.0 && fits(k, strip, room)
            })
        })
    }) || (pad == 0.0
        && SIDES.into_iter().any(|side| {
            [false, true].into_iter().any(|end| {
                let Some(both) = corner_strips(s, n, &heights, side, end, allowed) else {
                    return false;
                };
                both.into_iter().flatten().all(|(distance, strip)| {
                    let room = Ivl::from(allowed).sub_ulp(Ivl::from(distance)).lo;
                    room >= 0.0 && fits(k, strip, room)
                })
            })
        }))
        || (pad == 0.0
            && SIDES.into_iter().any(|side| {
                if !rows_may_clear(n, rough.as_deref(), side, 2, true) {
                    return false;
                }
                let Some(distance) = tangent_reach(n, &heights, side, allowed) else {
                    return false;
                };
                let room = Ivl::from(allowed).sub_ulp(Ivl::from(distance)).lo;
                room >= 0.0 && fits(k, n.domain(), room)
            }))
}

// A tangent rim can run into a pole. Its last column and both tangent
// rows may all dip below the plane by rounding. Instead of dividing by
// that column's height, bound travel to the rim in space.
//
// Read from the rim. N_i are the bases in this direction, F_i their
// tails. F_i is nondecreasing away from the rim. On the first span of length
// b, F_1 <= p t/b and F_2 >= t^2/(b c), where c reaches the second knot.
// Indeed de Boor on 0,0,1,... gives 0,t/c,1,... after one step,
// then all entries at least (t/b)(t/c). By monotonicity beyond b,
// F_1^2 <= (p^2 c/b) F_2 everywhere.
//
// Shift every control height up by D so all are positive. At a common
// point the basis-weighted mean of those shifted heights equals D. In each
// column bound the first control displacement from the rim by A, and
// each far displacement by the running maximum B_i over far rows.
// Choose K,L so every far height covers A^2/K and B_i^2/L.
// For the entire path back to the rim, the A contribution is at most
// sqrt((p^2 c/b) K D) by Cauchy-Schwarz, the B contribution at most
// sqrt(L D) since B_i is nondecreasing in i. A trim can interrupt the path.
// For the far rows allow twice their bound, once at each endpoint. The first
// row moves along a fixed vector at fixed transverse parameter. Both its
// coefficients N_1 lie in [0, F_1(t)] for t at the common point, so their
// difference costs just one copy of the first bound.
fn tangent_reach(n: &NurbsSurface<3>, heights: &[Ivl], side: Side, allowed: f64) -> Option<f64> {
    let Side { way, axis, high } = side;
    if n.period(ParamAxis::U).is_some()
        || n.period(ParamAxis::V).is_some()
        || n.weights()
            .is_some_and(|w| w.points().iter().any(|&v| v != 1.))
    {
        return None;
    }
    let kv = n.knot_vector(axis);
    let p = kv.degree();
    if p < 2 || !kv.is_clamped() || kv.check_continuous().is_err() {
        return None;
    }
    let mirrored;
    let t = if high {
        mirrored = kv.negated();
        mirrored.knots()
    } else {
        kv.knots()
    };
    let a = Ivl::from(*t.get(p)?);
    let b = Ivl::from(*t.get(p + 1)?) - a;
    let c = Ivl::from(*t.get(p + 2)?) - a;
    if b.lo <= 0. {
        return None;
    }
    let p = Ivl::from(f64::from(u32::try_from(p).ok()?));
    let factor = p * p * c / b;
    if !factor.is_finite() {
        return None;
    }
    let net = n.weighted_points().unwrap_or_else(|| n.points());
    let (rows, cols) = match axis {
        ParamAxis::U => (net.nrows(), net.ncols()),
        ParamAxis::V => (net.ncols(), net.nrows()),
    };
    let lower = |x: &Ivl| if way > 0. { x.lo } else { -x.hi };
    let least = heights.iter().map(lower).fold(f64::INFINITY, f64::min);
    if least >= 0. || !least.is_finite() {
        return None;
    }
    let lift = Ivl::from(-2. * least);
    if !lift.is_finite() {
        return None;
    }
    // A conservative early exit when even one term would exceed the room.
    let cap = Ivl::from(allowed);
    let limit = (cap * cap / lift).hi;
    let (mut k, mut l) = (0f64, 0f64);
    for j in 0..cols {
        let index = |i: usize| {
            let i = if high { rows - 1 - i } else { i };
            match axis {
                ParamAxis::U => i * cols + j,
                ParamAxis::V => j * rows + i,
            }
        };
        let point = |i| {
            net.points()
                .get(index(i))
                .map(|&[x, y, z]| Point3::new(x, y, z).map(Ivl::from))
        };
        let base = point(0)?;
        let first = (point(1)? - base).norm();
        if !first.is_finite() {
            return None;
        }
        let mut far = 0f64;
        for i in 2..rows {
            let h = Ivl::from(lower(heights.get(index(i))?)) + lift;
            if h.lo <= 0. {
                return None;
            }
            let delta = (point(i)? - base).norm().hi;
            if !delta.is_finite() {
                return None;
            }
            far = far.max(delta);
            let d = Ivl::from(far);
            k = k.max((first * first / h).hi);
            l = l.max((d * d / h).hi);
            if k > limit || l > limit || !k.is_finite() || !l.is_finite() {
                return None;
            }
        }
    }
    let first = (factor * Ivl::from(k) * lift).sqrt();
    let far = (Ivl::from(l) * lift).sqrt();
    let out = (first + Ivl::from(2.) * far).hi;
    out.is_finite().then_some(out)
}

// Keep the cheap dimensions and seam checks common to the rough
// filter and the exact two-strip proof.
fn corner_axes(n: &NurbsSurface<3>, axis: ParamAxis) -> Option<(usize, usize, ParamAxis)> {
    let (a, b, other) = match axis {
        ParamAxis::U => (n.points().nrows(), n.points().ncols(), ParamAxis::V),
        ParamAxis::V => (n.points().ncols(), n.points().nrows(), ParamAxis::U),
    };
    (a >= 3
        && b >= 2
        && n.knot_vector(axis).degree() >= 2
        && n.period(axis).is_none()
        && n.period(other).is_none())
    .then_some((a, b, other))
}

// The two-strip bound from the module documentation, in either orientation.
fn corner_strips(
    s: &Surface,
    n: &NurbsSurface<3>,
    heights: &[Ivl],
    side: Side,
    end_high: bool,
    allowed: f64,
) -> Option<[Option<(f64, Extent2d)>; 2]> {
    let (a, b, other) = corner_axes(n, side.axis)?;
    let end = if end_high { b - 1 } else { 0 };
    let height = |i: usize, j: usize| {
        let i = if side.high { a - 1 - i } else { i };
        let ix = match side.axis {
            ParamAxis::U => i * b + j,
            ParamAxis::V => j * a + i,
        };
        let x = heights.get(ix)?;
        let h = if side.way > 0.0 { x.lo } else { -x.hi };
        h.is_finite().then_some(h)
    };
    let shared = height(0, end)?.min(height(1, end)?);
    let mut deepest = (-shared).max(0.);
    let mut least = f64::INFINITY;
    let mut ratio = 0.0f64;
    let mut dip = 0.0f64;
    for j in 0..b {
        let mut low = f64::INFINITY;
        for i in 2..a {
            low = low.min(height(i, j)?);
            if j != end && low <= 0.0 {
                return None;
            }
        }
        if j == end {
            dip = 0.0f64.max(-low);
            continue;
        }
        let half = Ivl::from(low).mul_ulp(Ivl::from(0.5)).lo;
        if half <= 0.0 {
            return None;
        }
        least = least.min(half);
        let d = 0.0f64.max(-height(0, j)?).max(-height(1, j)?);
        deepest = deepest.max(d);
        if d > 0.0 {
            ratio = ratio.max(Ivl::from(d).div_ulp(Ivl::from(half)).hi);
        }
    }
    if shared < 0. {
        let reach = joint_reach(s, n, side, end_high, least, deepest.max(dip), allowed)?;
        return Some([Some((reach, n.domain())), None]);
    }
    let strip = |axis, high, q, far, near| {
        let kv = n.knot_vector(axis);
        let p = kv.degree();
        if p < q || !kv.is_clamped() || kv.check_continuous().is_err() {
            return None;
        }
        let mirrored;
        let knots = if high {
            mirrored = kv.negated();
            &mirrored
        } else {
            kv
        };
        let bounds = if p == q {
            reach(knots.knots(), p, far, near)
        } else {
            reach_fewer(knots.knots(), p, q, far, near)
        }?;
        strip_reach(s, n, axis, high, bounds)
    };
    Some([
        Some(strip(side.axis, side.high, 2, 1.0, ratio)?),
        Some(strip(other, end_high, 1, least, dip)?),
    ])
}

// Where even the shared corner dips, neither strip alone need clear
// the plane. With every far control at least m above, and all others
// at worst d below (homogeneous heights), the signed numerator is
// at least m F_2(u) F_1(v) - d. Each tail F_q is nondecreasing.
//
// On a first span, integrate a speed bound from its rim. Outside
// that reach F_q is at least its value at the resulting cut. In the
// first u span use the v speed there (it can vanish at the pole).
// Beyond that span use the global v bound and F_2 at the span end.
// Thus any zero can reach a rim or an intervening trim within reach.
fn joint_reach(
    s: &Surface,
    n: &NurbsSurface<3>,
    side: Side,
    end: bool,
    m: f64,
    d: f64,
    allowed: f64,
) -> Option<f64> {
    let axis = side.axis;
    let other = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    // A choice of method. Leave over half the allowance for trim error.
    let reach = (Ivl::from(allowed) * Ivl::from(0.375)).lo;
    let tail = |dir, reverse, q, domain: Extent2d| {
        let kv = n.knot_vector(dir);
        let p = kv.degree();
        if p < q || !kv.is_clamped() || kv.check_continuous().is_err() {
            return None;
        }
        let mirrored;
        let t = if reverse {
            mirrored = kv.negated();
            mirrored.knots()
        } else {
            kv.knots()
        };
        let start = Ivl::from(*t.get(p)?);
        let last = *t.get(p + 1)?;
        let span = if reverse {
            Extent1d::new(-last, -start.lo)?
        } else {
            Extent1d::new(start.lo, last)?
        };
        let (strip, axis) = match dir {
            ParamAxis::U => (Extent2d::from_intervals(span, domain.y_interval()), 0),
            ParamAxis::V => (Extent2d::from_intervals(domain.x_interval(), span), 1),
        };
        let speed = *super::band::speeds(s, strip)?.get(axis)?;
        if speed <= 0. {
            return None;
        }
        let x = (start + Ivl::from(reach) / Ivl::from(speed)).lo.min(last);
        if x <= start.lo {
            return None;
        }
        let basis = first_span_basis(t, p, x)?;
        let at_end = first_span_basis(t, p, last)?;
        let mass = |b: &[Ivl]| Some(b.get(q..)?.iter().fold(Ivl::from(0.), |sum, &v| sum + v));
        Some((mass(&basis)?, mass(&at_end)?, strip))
    };
    let (f, whole, strip) = tail(axis, side.high, 2, n.domain())?;
    let (near, _, _) = tail(other, end, 1, strip)?;
    let (far, _, _) = tail(other, end, 1, n.domain())?;
    let good = |x: Ivl| x.lo > 0. && (Ivl::from(m) * x).lo > d;
    (good(f * near) && good(whole * far)).then_some(reach)
}

/// A NURBS face standing on the plane of one of its own rim rows, the other face beyond that
/// plane (module doc, "Beyond a rim's plane"; row PF3699): whether the two meet only within the
/// allowance of the NURBS face's boundary. Each face in turn is read as the net, unless the
/// other is a plane ([`meets_near_sides_only`] reads that pair on the plane itself); `boxes`
/// are the faces' uv boxes as asked.
// perf: per NURBS face of a pair with no plane, four rim planes and one interval height a
// control each; the exact heights and the other face's piece boxes and hulls only on a side
// whose far rows clear the plane (row PF3699).
fn beyond_rims(
    a: &Surface,
    b: &Surface,
    boxes: [Extent2d; 2],
    allowed: f64,
    mut fits: impl FnMut(usize, Extent2d, f64) -> bool,
) -> bool {
    let surfaces = [a, b];
    for k in 0..2 {
        let (Some(&s), Some(&other), Some(&other_uv)) =
            (surfaces.get(k), surfaces.get(1 - k), boxes.get(1 - k))
        else {
            continue;
        };
        let (Surface::Nurbs(n), false) = (s, matches!(other, Surface::Plane(_))) else {
            continue;
        };
        // The other face's reach past a plane, the tighter of its piece boxes and (for a net
        // inside its domain) its patches' hulls, each read once.
        let piece_boxes = OnceCell::new();
        let hulls = OnceCell::new();
        let past = |o: Point3, z: Vec3, way: f64| -> Option<f64> {
            let by_boxes = past_boxes(
                piece_boxes
                    .get_or_init(|| other.piece_boxes(other_uv))
                    .as_deref()?,
                o,
                z,
                way,
            )?;
            let by_hulls = hulls
                .get_or_init(|| match other {
                    Surface::Nurbs(m) => hulls_in_domain(m, &other_uv),
                    _ => None,
                })
                .as_ref()
                .and_then(|h| past_hulls(h, o, z, way));
            Some(by_hulls.map_or(by_boxes, |h| h.min(by_boxes)))
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            for high in [false, true] {
                let Some((o, normal)) = rim_plane(n, axis, high) else {
                    continue;
                };
                // The plane's normal as a unit in doubles: any plane serves, the heights are
                // exact over it, and `len` encloses the normal's length the reach is read at.
                let len = normal.length();
                let z = normal / len;
                let at = (o, z);
                let rough = rough_heights(at, n);
                for way in [1.0, -1.0] {
                    let side = Side { way, axis, high };
                    if !far_rows_may_clear(n, rough.as_deref(), side) {
                        continue;
                    }
                    // The far rows lie on the side `way`; the other face lies on the other
                    // side but for `past`, its most `way h` (unit heights): a common point
                    // has `way h <= past`, `way H <= past |z| w` homogeneous.
                    let Some(beyond) = past(o, z, way) else {
                        continue;
                    };
                    let Some(extra) = homogeneous(beyond, z, n) else {
                        continue;
                    };
                    let Some(heights) = heights(at, n) else {
                        continue;
                    };
                    let Some((reach, strip)) = within(s, n, &heights, side, extra) else {
                        continue;
                    };
                    let room = Ivl::from(allowed).sub_ulp(Ivl::from(reach)).lo;
                    if room >= 0.0 && fits(k, strip, room) {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// `past` (a height along the unit normal) as a bound on the homogeneous height over the
/// plane with normal `z` (doubles, of a length about 1): `past |z| w_max`, rounded up; `None`
/// where not finite.
fn homogeneous(past: f64, z: Vec3, n: &NurbsSurface<3>) -> Option<f64> {
    let len = (Ivl::from(z.x) * Ivl::from(z.x)
        + Ivl::from(z.y) * Ivl::from(z.y)
        + Ivl::from(z.z) * Ivl::from(z.z))
    .sqrt();
    let w = n
        .weights()
        .map_or(1.0, |w| w.rows().flatten().copied().fold(0.0, f64::max));
    let out = Ivl::from(past).mul_ulp(len).mul_ulp(Ivl::from(w)).hi;
    (out.is_finite() && w > 0.0).then_some(out)
}

/// Whether `face`'s boundary edges lie within `room` (mm) of the images of its boundary in
/// uv over `strip`: over each use whose pcurve's enclosure meets the strip, the face's
/// accuracy `acc` (or the use's recorded bound, if larger) where that is within `room`;
/// else, past the `zone`, the pcurve's image measured against the edge
/// ([`super::band::image_gap`], row `PF1483`'s measured edges, capped at `room` so that it
/// stops once it cannot fit). A collapsed edge's use meeting the strip takes its accuracy
/// as recorded. False where an enclosure is not finite.
pub(super) fn boundary_within(
    face: Face<'_>,
    strip: Extent2d,
    acc: f64,
    zone: f64,
    room: f64,
    budget: &mut Budget,
) -> bool {
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let acc = u.bound().map_or(acc, |r| acc.max(r.acc.length().mm()));
        let (pcurve, on) = match u.geom() {
            UseGeom::Point(at) => {
                if strip.contains_point(*at, 0.0) && acc > room {
                    return false;
                }
                continue;
            }
            UseGeom::Pcurve {
                curve: pcurve,
                interval: on,
            } => (pcurve, on),
        };
        let p = pcurve.enclose_over(on.min(), on.max());
        if ![p.x.lo, p.x.hi, p.y.lo, p.y.hi]
            .iter()
            .all(|x| x.is_finite())
        {
            return false;
        }
        let meets = p.x.lo <= strip.x_max()
            && p.x.hi >= strip.x_min()
            && p.y.lo <= strip.y_max()
            && p.y.hi >= strip.y_min();
        if !meets || acc <= room {
            continue;
        }
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return false;
        };
        if acc <= zone || *interval != *on {
            return false;
        }
        // Only the stretch of the pcurve inside the strip can hold the point a common point
        // reaches, so only that stretch is measured.
        let Some((t0, t1)) = stretch_in(pcurve, (on.min(), on.max()), strip) else {
            continue;
        };
        // perf: one measured gap per edge use beside a side whose reach is proved and whose
        // recorded accuracy leaves no room, over its stretch in the strip, as the bands
        // measure theirs (row PF1483).
        let measured =
            super::band::image_gap(face.surface(), pcurve, curve, (t0, t1), zone, room, budget);
        if !measured.is_some_and(|g| g <= room) {
            return false;
        }
    }
    true
}

/// How many equal pieces [`stretch_in`] reads a pcurve in: a choice of method, as the bands'
/// first pieces are (each piece one enclosure in uv).
const PIECES: usize = 64;

/// The hull of the pieces of `pcurve` over `[t0, t1]` (cut in [`PIECES`]) whose enclosures
/// meet `strip`: every parameter where the pcurve lies in the strip is inside it. `None`
/// where no piece meets it.
fn stretch_in(pcurve: &Curve2, (t0, t1): (f64, f64), strip: Extent2d) -> Option<(f64, f64)> {
    let at = |k: usize| {
        if k >= PIECES {
            t1
        } else {
            t0 + (t1 - t0) * (k as f64 / PIECES as f64)
        }
    };
    let mut out: Option<(f64, f64)> = None;
    for k in 0..PIECES {
        let (a, b) = (at(k), at(k + 1));
        let p = pcurve.enclose_over(a, b);
        let meets = p.x.lo <= strip.x_max()
            && p.x.hi >= strip.x_min()
            && p.y.lo <= strip.y_max()
            && p.y.hi >= strip.y_min();
        if meets {
            out = Some(out.map_or((a, b), |(lo, _)| (lo, b)));
        }
    }
    out
}

/// One side of a net: the sign `way` its rows from the side are read with, the parameter
/// `axis` they lie across, and whether it is the domain's `high` end.
#[derive(Clone, Copy)]
struct Side {
    way: f64,
    axis: ParamAxis,
    high: bool,
}

/// The eight sides [`meets_near_sides_only`] tries, in its order.
const SIDES: [Side; 8] = {
    const fn side(way: f64, axis: ParamAxis, high: bool) -> Side {
        Side { way, axis, high }
    }
    [
        side(1.0, ParamAxis::U, false),
        side(1.0, ParamAxis::U, true),
        side(1.0, ParamAxis::V, false),
        side(1.0, ParamAxis::V, true),
        side(-1.0, ParamAxis::U, false),
        side(-1.0, ParamAxis::U, true),
        side(-1.0, ParamAxis::V, false),
        side(-1.0, ParamAxis::V, true),
    ]
};

/// Each control's height over the plane in interval arithmetic, in [`heights`]' order: an
/// enclosure of the exact height, wider than [`heights`]' bound. `None` where a control or
/// weight is not finite or a weight is not positive, as there.
fn rough_heights((o, z): (Point3, Vec3), n: &NurbsSurface<3>) -> Option<Vec<Ivl>> {
    let (o, z) = ([o.x, o.y, o.z], [z.x, z.y, z.z]);
    let height = |q: &[f64], w: f64| {
        if !q.iter().all(|x| x.is_finite()) || !w.is_finite() || w <= 0.0 {
            return None;
        }
        let mut h = Ivl::from(0.0);
        for ((&qk, &ok), &zk) in q.iter().zip(&o).zip(&z) {
            let d = Ivl::from(qk) - Ivl::from(w) * Ivl::from(ok);
            h = h + d * Ivl::from(zk);
        }
        Some(h)
    };
    let out: Option<Vec<Ivl>> = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => wp
            .rows()
            .flatten()
            .zip(w.rows().flatten())
            .map(|(q, &w)| height(q, w))
            .collect(),
        _ => n
            .points()
            .rows()
            .flatten()
            .map(|q| height(q, 1.0))
            .collect(),
    };
    let out = out?;
    (out.len() == n.points().nrows() * n.points().ncols()).then_some(out)
}

/// Whether `side`'s far rows (`k >= p`, [`within`]) may all lie strictly on its way's side of
/// the plane, read from the rough heights: false only where a control's enclosure proves its
/// exact height on the plane or past it, where [`within`] on the exact heights finds the same
/// control's bound not above 0 and gives no reach. True where the rough heights are missing,
/// so the exact ones decide.
fn far_rows_may_clear(n: &NurbsSurface<3>, rough: Option<&[Ivl]>, side: Side) -> bool {
    rows_may_clear(n, rough, side, n.knot_vector(side.axis).degree(), false)
}

// A corner may exempt one common end column across all far rows.
// This only admits candidates. Exact heights and both trim tests
// still have to prove them.
fn rows_may_clear(
    n: &NurbsSurface<3>,
    rough: Option<&[Ivl]>,
    side: Side,
    first: usize,
    corner: bool,
) -> bool {
    if corner && corner_axes(n, side.axis).is_none() {
        return false;
    }
    let Some(rough) = rough else {
        return true;
    };
    let Side { way, axis, high } = side;
    let mut exempt = None;
    let cols = n.points().ncols();
    let (count, across) = match axis {
        ParamAxis::U => (n.points().nrows(), cols),
        ParamAxis::V => (cols, n.points().nrows()),
    };
    for k in first..count {
        let k = if high { count - 1 - k } else { k };
        for j in 0..across {
            let column = j;
            let (i, j) = match axis {
                ParamAxis::U => (k, j),
                ParamAxis::V => (j, k),
            };
            let Some(x) = rough.get(i * cols + j) else {
                return true;
            };
            let top = if way > 0.0 { x.hi } else { -x.lo };
            if top <= 0.0 {
                if !corner
                    || (column != 0 && column + 1 != across)
                    || exempt.is_some_and(|c| c != column)
                {
                    return false;
                }
                exempt = Some(column);
            }
        }
    }
    true
}

/// How far in space a common point of the plane and `n` may lie from `side` of its domain
/// (module doc), an upper bound, and the strip of parameters every such point lies in;
/// `None` where the rows do not give one.
fn within(
    s: &Surface,
    n: &NurbsSurface<3>,
    heights: &[Ivl],
    side: Side,
    extra: f64,
) -> Option<(f64, Extent2d)> {
    let Side { way, axis, high } = side;
    let kv = n.knot_vector(axis);
    let p = kv.degree();
    let cols = n.points().ncols();
    let (count, across) = match axis {
        ParamAxis::U => (n.points().nrows(), cols),
        ParamAxis::V => (cols, n.points().nrows()),
    };
    if p == 0 || !kv.is_clamped() || kv.check_continuous().is_err() || count <= p {
        return None;
    }
    // The height bounds of control `j` of row `k`, `k` counted from the side, times `way`.
    let height = |k: usize, j: usize| {
        let k = if high { count - 1 - k } else { k };
        let (i, j) = match axis {
            ParamAxis::U => (k, j),
            ParamAxis::V => (j, k),
        };
        let x = heights.get(i * cols + j).copied()?;
        Some(if way > 0.0 { x } else { Ivl::new(-x.hi, -x.lo) })
    };
    // Each row's least height bound, rows counted from the side.
    let mut lows = Vec::with_capacity(count);
    for k in 0..count {
        let mut low = f64::INFINITY;
        for j in 0..across {
            let lo = height(k, j)?.lo;
            if lo.is_nan() {
                return None;
            }
            low = low.min(lo);
        }
        lows.push(low);
    }
    // The least split `q` whose far rows all clear the plane (module doc, "Fewer near
    // rows"): none past `p`, as before.
    let q_least = lows.iter().rposition(|&lo| lo <= 0.0).map_or(0, |k| k + 1);
    if q_least > p {
        return None;
    }
    // The knots read from the side: mirrored for the high end (exact).
    let mirrored;
    let knots: &KnotVector = if high {
        mirrored = kv.negated();
        &mirrored
    } else {
        kv
    };
    // Each split from the least up to `p`, the narrowest strip kept (module doc, "Fewer
    // near rows"); `q = p` is read as before.
    let mut best: Option<(f64, f64, f64)> = None;
    for q in q_least..=p {
        let (far, near) = (lows.get(q..)?, lows.get(..q)?);
        let h_min = far.iter().copied().fold(f64::INFINITY, f64::min);
        let h_neg = near.iter().fold(0.0f64, |m, &lo| m.max(-lo));
        // The other face beyond the plane but for `extra` (module doc, "Beyond a rim's
        // plane"): read as rows that much nearer and deeper. 0 against a plane face, which
        // leaves both as they are.
        let (h_min, h_neg) = if extra > 0.0 {
            (
                Ivl::from(h_min).sub_ulp(Ivl::from(extra)).lo,
                Ivl::from(h_neg).add_ulp(Ivl::from(extra)).hi,
            )
        } else {
            (h_min, h_neg)
        };
        if h_min.is_nan() || h_min <= 0.0 {
            continue;
        }
        let got = if q == p {
            reach(knots.knots(), p, h_min, h_neg)
        } else {
            reach_fewer(knots.knots(), p, q, h_min, h_neg)
        };
        if let Some(got) = got
            && best.is_none_or(|b| got.2 < b.2)
        {
            best = Some(got);
        }
    }
    strip_reach(s, n, axis, high, best?)
}

fn strip_reach(
    s: &Surface,
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    high: bool,
    (a, t1, width): (f64, f64, f64),
) -> Option<(f64, Extent2d)> {
    // The strip `[a, t1]` from the side, in the surface's own parameters.
    let along = if high {
        Extent1d::new(-t1, -a)?
    } else {
        Extent1d::new(a, t1)?
    };
    let d = n.domain();
    let strip = match axis {
        ParamAxis::U => Extent2d::from_intervals(along, d.y_interval()),
        ParamAxis::V => Extent2d::from_intervals(d.x_interval(), along),
    };
    if width == 0.0 {
        return Some((0.0, strip));
    }
    let speeds = super::band::speeds(s, strip)?;
    let speed = match axis {
        ParamAxis::U => speeds[0],
        ParamAxis::V => speeds[1],
    };
    let out = Ivl::from(width).mul_ulp(Ivl::from(speed)).hi;
    out.is_finite().then_some((out, strip))
}

/// For knots `t` read from the low side, degree `p`, the far rows' least height `h_min > 0`
/// and the near rows' deepest `h_neg >= 0`: the side `a`, a parameter `t1` no common point
/// reaches, and an upper bound on `t1 - a` (module doc, "Reach"); `t1 = a` and width zero
/// where no row lies below the plane. `None` where `t1` would leave the first span.
fn reach(t: &[f64], p: usize, h_min: f64, h_neg: f64) -> Option<(f64, f64, f64)> {
    let (a, b) = (*t.get(p)?, *t.get(p + 1)?);
    if b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater)
        || !h_min.is_finite()
        || !h_neg.is_finite()
    {
        return None;
    }
    if h_neg == 0.0 {
        return Some((a, a, 0.0));
    }
    let r = Ivl::from(h_neg)
        .div_ulp(Ivl::from(h_min).add_ulp(Ivl::from(h_neg)))
        .hi;
    // `prod_{j=1..p} (t_{p+j} - a)`, outward.
    let mut prod = Ivl::from(1.0);
    for j in 1..=p {
        prod = prod.mul_ulp(Ivl::from(*t.get(p + j)?).sub_ulp(Ivl::from(a)));
    }
    let root = fmath::powf(r * prod.hi, 1.0 / p as f64);
    let t1 = a + 2.0 * root;
    if !(t1 > a && t1 <= b) {
        return None;
    }
    // `N_p(t1) > r`, outward: then every common point lies short of `t1`.
    let x = Ivl::from(t1).sub_ulp(Ivl::from(a));
    let mut g = Ivl::from(1.0);
    for _ in 0..p {
        g = g.mul_ulp(x);
    }
    (g.div_ulp(prod).lo > r).then_some((a, t1, x.hi))
}

/// [`reach`] with the split at row `q < p` (module doc, "Fewer near rows"): `t1` from the
/// first span's Bernstein form, then `F_q(t1) = sum_{k >= q} N_k(t1) > R` checked on the
/// basis itself, evaluated at `t1` in outward interval arithmetic. `None` where `q` is 0 or
/// not under `p`, or `t1` would leave the first span or fails the check.
fn reach_fewer(t: &[f64], p: usize, q: usize, h_min: f64, h_neg: f64) -> Option<(f64, f64, f64)> {
    let (a, b) = (*t.get(p)?, *t.get(p + 1)?);
    if q == 0
        || q >= p
        || b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater)
        || !h_min.is_finite()
        || !h_neg.is_finite()
    {
        return None;
    }
    if h_neg == 0.0 {
        return Some((a, a, 0.0));
    }
    let r = Ivl::from(h_neg)
        .div_ulp(Ivl::from(h_min).add_ulp(Ivl::from(h_neg)))
        .hi;
    // On a Bezier span `N_q` is `C(p, q) x^q (1 - x)^(p - q)`, `x = (t - a) / (b - a)`: twice
    // the `q`-th root of `R / C(p, q)` is the choice of `t1`, which the check below proves or
    // not (any `t1` it proves serves).
    let binom = (1..=q).fold(1.0, |c, j| c * (p + 1 - j) as f64 / j as f64);
    let t1 = a + (b - a) * 2.0 * fmath::powf(r / binom, 1.0 / q as f64);
    if !(t1 > a && t1 <= b) {
        return None;
    }
    let basis = first_span_basis(t, p, t1)?;
    let far = basis
        .get(q..)?
        .iter()
        .fold(Ivl::from(0.0), |sum, &n| sum.add_ulp(n));
    (far.lo > r).then(|| (a, t1, Ivl::from(t1).sub_ulp(Ivl::from(a)).hi))
}

/// The `p + 1` basis functions of degree `p` that are not zero on the first span
/// `[t_p, t_{p+1}]` of knots `t`, at `x` in that span, in outward interval arithmetic
/// (Cox-de Boor's triangle, The NURBS Book A2.2); `None` where a knot is missing or a
/// denominator is not positive.
fn first_span_basis(t: &[f64], p: usize, x: f64) -> Option<Vec<Ivl>> {
    let x = Ivl::from(x);
    let mut n = vec![Ivl::from(1.0)];
    for j in 1..=p {
        let mut next = vec![Ivl::from(0.0); j + 1];
        for (r, &nr) in n.iter().enumerate() {
            // Degree `j - 1`'s function `r` on the span is shared out over the knots
            // `t[p + 1 + r - j]` and `t[p + 1 + r]`.
            let left = *t.get(p + 1 + r - j)?;
            let right = *t.get(p + 1 + r)?;
            let den = Ivl::from(right).sub_ulp(Ivl::from(left));
            if den.lo <= 0.0 {
                return None;
            }
            let w = nr.div_ulp(den);
            let (to_r, to_next) = (
                Ivl::from(right).sub_ulp(x).mul_ulp(w),
                x.sub_ulp(Ivl::from(left)).mul_ulp(w),
            );
            *next.get_mut(r)? = next.get(r)?.add_ulp(to_r);
            *next.get_mut(r + 1)? = next.get(r + 1)?.add_ulp(to_next);
        }
        n = next;
    }
    Some(n)
}

/// Each control's homogeneous height over the plane, `(w P - w O) . z` (`(P - O) . z` where
/// the net is not rational), as doubles bounding the exact value, in the net's row-major
/// order; `None` where a coordinate is not finite, a weight not positive, or a bound does
/// not check.
fn heights((o, z): (Point3, Vec3), n: &NurbsSurface<3>) -> Option<Vec<Ivl>> {
    let (o, z) = ([o.x, o.y, o.z], [z.x, z.y, z.z]);
    let finite = |q: &[f64]| q.iter().all(|x| x.is_finite());
    let height = |q: &[f64], w: f64| {
        if !finite(q) || !w.is_finite() || w <= 0.0 {
            return None;
        }
        let mut h = Expansion::default();
        for ((&qk, &ok), &zk) in q.iter().zip(&o).zip(&z) {
            let d = if w == 1.0 {
                Expansion::difference(qk, ok)
            } else {
                Expansion::of(qk).sub(&Expansion::of(w).mul(&Expansion::of(ok)))
            };
            h = h.add(&d.mul(&Expansion::of(zk)));
        }
        bound(&h)
    };
    let out: Option<Vec<Ivl>> = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => wp
            .rows()
            .flatten()
            .zip(w.rows().flatten())
            .map(|(q, &w)| height(q, w))
            .collect(),
        _ => n
            .points()
            .rows()
            .flatten()
            .map(|q| height(q, 1.0))
            .collect(),
    };
    let out = out?;
    (out.len() == n.points().nrows() * n.points().ncols()).then_some(out)
}

/// Doubles below and above the exact `h`: its nearest double moved two units each way,
/// each end checked against `h` exactly; zero exactly where `h` is.
fn bound(h: &Expansion) -> Option<Ivl> {
    if h.sign() == 0 {
        return Some(Ivl::from(0.0));
    }
    let x = h.quotient(&Expansion::of(1.0));
    if !x.is_finite() {
        return None;
    }
    let (lo, hi) = (x.next_down().next_down(), x.next_up().next_up());
    let held = h.sub(&Expansion::of(lo)).sign() >= 0 && Expansion::of(hi).sub(h).sign() >= 0;
    held.then_some(Ivl::new(lo, hi))
}

#[cfg(test)]
mod tests {
    //! Closed forms: a rational biquadratic round leaving the floor `z = 3` tangentially
    //! (rig 2903's corner patch) meets it only on its low `v` side, and still within the
    //! allowance of it when its tangent row is stored a unit of rounding below the floor
    //! (as 2903's is); the same patch pressed through the floor by 0.1 does not; a trough
    //! touching the floor along its middle (`z = 3 + (2u - 1)^2`, whose middle controls lie
    //! below it) is not decided. A plain patch whose two side rows sit `e` below the floor
    //! meets it at `v = sqrt(e)` (its height is `v^2 - e`), inside the reach found.
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs_surface::Net;
    use scx_surface::Plane;

    fn floor() -> Surface {
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 3.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    }

    /// 2903's corner round F0 (rows along u, columns along v), lowered by `dz`.
    fn corner(dz: f64) -> Surface {
        let r = core::f64::consts::FRAC_1_SQRT_2;
        let pts = vec![
            [54.0, 36.0, 3.0],
            [54.0, 37.0, 3.0],
            [54.0, 37.0, 4.0],
            [56.0, 36.0, 3.0],
            [57.0, 37.0, 3.0],
            [57.0, 37.0, 4.0],
            [56.0, 34.0, 3.0],
            [57.0, 34.0, 3.0],
            [57.0, 34.0, 4.0],
        ]
        .into_iter()
        .map(|[x, y, z]| [x, y, z - dz])
        .collect();
        let w = vec![1.0, r, 1.0, r, 0.5, r, 1.0, r, 1.0];
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                k(),
                k(),
                Net::new(3, 3, pts).unwrap(),
                Some(Net::new(3, 3, w).unwrap()),
            )
            .unwrap(),
        ))
    }

    /// 2903's allowance.
    const ALLOWED: f64 = 3.2e-4;

    /// Neither face read as a procedural face's net.
    const NO_PADS: [f64; 2] = [0.0; 2];

    fn meets(a: &Surface, b: &Surface) -> bool {
        meets_near_sides_only(a, b, [unit(), unit()], NO_PADS, ALLOWED, |_, _, _| true)
    }

    /// The unit square, every test net's domain.
    fn unit() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    /// The plane's point and unit normal, as the heights read them.
    fn at(p: &Plane) -> (Point3, Vec3) {
        (p.frame().origin(), p.frame().z().as_vec())
    }

    #[test]
    fn a_bilinear_saddle_has_no_far_rows_for_a_corner() {
        let k = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let pts = vec![[0., 0., -1.], [0., 1., 1.], [1., 0., 1.], [1., 1., -1.]];
        let net = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
        let rough = rough_heights((Point3::ORIGIN, Vec3::Z), &net).unwrap();
        for side in SIDES {
            assert!(!far_rows_may_clear(&net, Some(&rough), side));
            assert!(!rows_may_clear(&net, Some(&rough), side, 2, true));
            assert!(!rows_may_clear(&net, None, side, 2, true));
        }
    }

    #[test]
    fn a_clamped_periodic_seam_is_not_a_trim_boundary() {
        let k = || KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let mut pts = Vec::new();
        for i in [0, 1, 2, 0] {
            for j in 0..4 {
                let z = match (i, j) {
                    (0 | 1, 0) => 3.,
                    (1, _) | (_, 0) => 3. - 2. * f64::EPSILON,
                    _ => 4.,
                };
                pts.push([f64::from(i), f64::from(j), z]);
            }
        }
        let net = NurbsSurface::new(k(), k(), Net::new(4, 4, pts).unwrap(), None).unwrap();
        assert!(meets(&Surface::Nurbs(Arc::new(net.clone())), &floor()));
        let repeated = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()));
        assert!(!meets(&repeated, &floor()));
        assert!(!meets(&floor(), &repeated));
    }

    #[test]
    fn tangent_patch_with_a_second_rim_needs_both_boundary_strips() {
        let patch = |dip: f64, reverse: bool, mixed: bool| {
            let k = || KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
            let mut pts = Vec::new();
            for i in 0..4 {
                for j in 0..4 {
                    let u = if reverse { 3 - i } else { i };
                    let v = if reverse { 3 - j } else { j };
                    let z = match (u, v) {
                        (0 | 1, 0) => 3.,
                        (0, 1) | (2, 0) if mixed => 3. + dip,
                        (0 | 1, _) | (_, 0) => 3. - dip,
                        _ => 4.,
                    };
                    pts.push([f64::from(i), f64::from(j), z]);
                }
            }
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(k(), k(), Net::new(4, 4, pts).unwrap(), None).unwrap(),
            ))
        };
        for reverse in [false, true] {
            // The dip is large enough for interval arithmetic alone
            // to rule out every single side, yet small enough for
            // the two reach bounds together.
            let deep = patch(1e-10, reverse, true);
            let Surface::Nurbs(net) = &deep else {
                unreachable!()
            };
            let Surface::Plane(plane) = floor() else {
                unreachable!()
            };
            let rough = rough_heights(at(&plane), net);
            assert!(
                !SIDES
                    .into_iter()
                    .any(|side| far_rows_may_clear(net, rough.as_deref(), side))
            );
            assert!(meets(&deep, &floor()));
            assert!(meets(&floor(), &deep));
            assert!(!meets_near_sides_only(
                &deep,
                &floor(),
                [unit(), unit()],
                [1e-12, 0.0],
                ALLOWED,
                |_, _, _| true
            ));
            let s = patch(f64::EPSILON * 2., reverse, false);
            assert!(meets(&s, &floor()));
            assert!(meets(&floor(), &s));
            for axis in [ParamAxis::U, ParamAxis::V] {
                assert!(!meets_near_sides_only(
                    &s,
                    &floor(),
                    [unit(), unit()],
                    NO_PADS,
                    ALLOWED,
                    |_, strip, _| {
                        match axis {
                            ParamAxis::U => strip.x_interval().length() > 0.5,
                            ParamAxis::V => strip.y_interval().length() > 0.5,
                        }
                    }
                ));
            }
            assert!(!meets(&patch(0.1, reverse, false), &floor()));
        }
    }

    #[test]
    fn both_rims_can_dip_when_the_end_narrows_into_a_pole() {
        let k = || KnotVector::new(3, vec![0., 0., 0., 0., 0.125, 0.5, 1., 1., 1., 1.]).unwrap();
        for reverse in [false, true] {
            for transpose in [false, true] {
                let patch = |depth: f64| {
                    let mut pts = Vec::new();
                    for i in 0..6 {
                        for j in 0..6 {
                            let (u, v) = if transpose { (j, i) } else { (i, j) };
                            let (u, v) = if reverse { (5 - u, 5 - v) } else { (u, v) };
                            let z = if u <= 1 || v == 0 {
                                3. - depth
                            } else {
                                3. + 0.01 * f64::from(u * v)
                            };
                            pts.push([0.1 * f64::from(u), 0.01 * f64::from(u * v), z]);
                        }
                    }
                    Surface::Nurbs(Arc::new(
                        NurbsSurface::new(k(), k(), Net::new(6, 6, pts).unwrap(), None).unwrap(),
                    ))
                };
                let net = patch(4e-15);
                for (a, b) in [(&net, &floor()), (&floor(), &net)] {
                    assert!(meets(a, b));
                    assert!(!meets_near_sides_only(
                        a,
                        b,
                        [unit(), unit()],
                        NO_PADS,
                        ALLOWED,
                        |_, _, _| false
                    ));
                    assert!(!meets_near_sides_only(
                        a,
                        b,
                        [unit(), unit()],
                        [1e-12; 2],
                        ALLOWED,
                        |_, _, _| true
                    ));
                }
                assert!(!meets(&patch(0.01), &floor()));
            }
        }
    }
    #[test]
    fn a_tangent_rim_ending_at_a_pole_can_dip_at_the_corner() {
        let k = || KnotVector::new(3, vec![0., 0., 0., 0., 0.125, 0.5, 1., 1., 1., 1.]).unwrap();
        for reverse in [false, true] {
            for transpose in [false, true] {
                let patch = |depth: f64| {
                    let mut pts = Vec::new();
                    for i in 0..6 {
                        for j in 0..6 {
                            let (u, v) = if transpose { (j, i) } else { (i, j) };
                            let (u, v) = if reverse { (5 - u, 5 - v) } else { (u, v) };
                            let x = f64::from(u * v);
                            let z = if u <= 1 || v == 0 {
                                3. - depth
                            } else {
                                3. + x * 0.1
                            };
                            pts.push([x, f64::from(v), z]);
                        }
                    }
                    Surface::Nurbs(Arc::new(
                        NurbsSurface::new(k(), k(), Net::new(6, 6, pts).unwrap(), None).unwrap(),
                    ))
                };
                let net = patch(4e-15);
                for (a, b) in [(&net, &floor()), (&floor(), &net)] {
                    // An intervening trim leaves only this much room to reach it.
                    let room = if reverse { 5.2e-6 } else { 6e-6 };
                    assert!(meets_near_sides_only(
                        a,
                        b,
                        [unit(), unit()],
                        NO_PADS,
                        ALLOWED,
                        |_, _, left| left >= ALLOWED - room
                    ));
                    assert!(meets(a, b));
                    assert!(!meets_near_sides_only(
                        a,
                        b,
                        [unit(), unit()],
                        NO_PADS,
                        ALLOWED,
                        |_, _, _| false
                    ));
                    assert!(!meets_near_sides_only(
                        a,
                        b,
                        [unit(), unit()],
                        [1e-12; 2],
                        ALLOWED,
                        |_, _, _| true
                    ));
                }
                assert!(!meets(&patch(0.01), &floor()));
            }
        }
    }

    #[test]
    fn a_round_leaving_a_floor_tangentially_meets_it_only_on_its_side() {
        assert!(meets(&floor(), &corner(0.0)));
        assert!(meets(&corner(0.0), &floor()));
        assert!(!meets(&floor(), &corner(0.1)));
        // Exactly on the side: decided with no allowance at all.
        assert!(meets_near_sides_only(
            &floor(),
            &corner(0.0),
            [unit(), unit()],
            NO_PADS,
            0.0,
            |_, _, _| true
        ));
    }

    #[test]
    fn a_tangent_row_a_unit_below_the_floor_meets_it_within_the_allowance() {
        let ulp = 3.0 - 3.0f64.next_down();
        assert!(meets(&floor(), &corner(ulp)));
        assert!(meets(&corner(ulp), &floor()));
        // The reach is not zero: with no allowance it does not decide.
        assert!(!meets_near_sides_only(
            &floor(),
            &corner(ulp),
            [unit(), unit()],
            NO_PADS,
            0.0,
            |_, _, _| true
        ));
        // The face's accuracy takes the allowance.
        let acc = |k: usize, _, room: f64| (if k == 1 { ALLOWED } else { 0.0 }) <= room;
        assert!(!meets_near_sides_only(
            &floor(),
            &corner(ulp),
            [unit(), unit()],
            NO_PADS,
            ALLOWED,
            acc
        ));
        // The NURBS face is asked about its own boundary only.
        let other = |k: usize, _, room: f64| (if k == 0 { ALLOWED } else { 0.0 }) <= room;
        assert!(meets_near_sides_only(
            &floor(),
            &corner(ulp),
            [unit(), unit()],
            NO_PADS,
            ALLOWED,
            other
        ));
    }

    #[test]
    fn a_patch_dipping_below_the_floor_meets_it_inside_the_reach() {
        let e = 1e-10;
        let mut pts = Vec::new();
        for x in [0.0, 1.0, 2.0] {
            for (y, z) in [(0.0, 3.0 - e), (1.0, 3.0 - e), (2.0, 4.0 - e)] {
                pts.push([x, y, z]);
            }
        }
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
        let Surface::Plane(p) = floor() else {
            unreachable!()
        };
        let h = heights(at(&p), &n).unwrap();
        let side = Side {
            way: 1.0,
            axis: ParamAxis::V,
            high: false,
        };
        let s = Surface::Nurbs(Arc::new(n.clone()));
        let (reach, strip) = within(&s, &n, &h, side, 0.0).unwrap();
        assert!(strip.y_min() == 0.0 && strip.y_max() > 0.0 && strip.x_max() == 1.0);
        // The common points lie at `v = sqrt(e)`, the speed `|S_v|` there is about 2.
        let truth = 2.0 * e.sqrt();
        assert!(reach >= truth, "{reach} < {truth}");
        assert!(reach < 4.0 * truth, "{reach}");
        assert!(meets(&floor(), &s));
        // The bound on the first span itself: `N_2(t) = t^2` on `[0, 1]`.
        let (a, t1, width) = reach_of(e);
        assert_eq!(a, 0.0);
        assert!(t1 > e.sqrt() && t1 * t1 > e && width >= t1, "{t1} {width}");
    }

    /// A quartic patch (rows along `v` at `y = 0..4`) whose rim row and tangent row sit `e`
    /// below the floor and whose other rows clear it (row PF5876's setback patch beside the
    /// top of a block): its height is `-e (B0 + B1) + 0.5 B2 + B3 + 2 B4`, zero at `v` about
    /// `sqrt(e / 3)`, where `|S_v| >= 4`. Split at row 2 the reach is about `sqrt(e)`, inside
    /// the allowance; split at row 4 alone, as before, about `e^(1/4)`, past it.
    #[test]
    fn a_quartic_patch_with_two_rows_on_the_floor_meets_it_beside_its_side() {
        let e = 1e-12;
        let mut pts = Vec::new();
        for x in [0.0, 1.0] {
            for (y, z) in [
                (0.0, 3.0 - e),
                (1.0, 3.0 - e),
                (2.0, 3.5),
                (3.0, 4.0),
                (4.0, 5.0),
            ] {
                pts.push([x, y, z]);
            }
        }
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let quartic = [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let kv = KnotVector::new(4, quartic.to_vec()).unwrap();
        let n = NurbsSurface::new(ku, kv, Net::new(2, 5, pts).unwrap(), None).unwrap();
        let Surface::Plane(p) = floor() else {
            unreachable!()
        };
        let h = heights(at(&p), &n).unwrap();
        let side = Side {
            way: 1.0,
            axis: ParamAxis::V,
            high: false,
        };
        let s = Surface::Nurbs(Arc::new(n.clone()));
        let (reach_got, strip) = within(&s, &n, &h, side, 0.0).unwrap();
        assert!(strip.y_min() == 0.0 && strip.y_max() > 0.0, "{strip:?}");
        let truth = 4.0 * (e / 3.0).sqrt();
        assert!(reach_got >= truth, "{reach_got} < {truth}");
        assert!(reach_got < 1e-5, "{reach_got}");
        assert!(meets(&floor(), &s));
        assert!(meets(&s, &floor()));
        // Split at row 4 alone (the one row past the degree's): the strip in parameter is
        // past the allowance at the patch's least speed.
        let (_, _, width) = reach(&quartic, 4, 2.0, e).unwrap();
        assert!(4.0 * width > ALLOWED, "{width}");
    }

    /// The basis on the first span sums to one, and on a Bezier span is Bernstein's.
    #[test]
    fn the_first_span_basis_is_bernstein_on_a_bezier_span() {
        let quartic = [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let x = 0.3f64;
        let n = first_span_basis(&quartic, 4, x).unwrap();
        let sum = n.iter().fold(Ivl::from(0.0), |s, &v| s.add_ulp(v));
        assert!(sum.lo <= 1.0 && sum.hi >= 1.0, "{sum:?}");
        let binom = [1.0, 4.0, 6.0, 4.0, 1.0];
        for (k, (v, c)) in n.iter().zip(binom).enumerate() {
            let want = c * fmath::powi(x, k as i32) * fmath::powi(1.0 - x, 4 - k as i32);
            assert!(
                (v.lo - want).abs() < 1e-15 && v.lo <= v.hi,
                "{k} {v:?} {want}"
            );
        }
        // Two spans: the first span's functions still sum to one.
        let two = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
        let m = first_span_basis(&two, 2, 0.2).unwrap();
        let sum = m.iter().fold(Ivl::from(0.0), |s, &v| s.add_ulp(v));
        assert!(
            sum.lo <= 1.0 && sum.hi >= 1.0 && sum.hi - sum.lo < 1e-14,
            "{sum:?}"
        );
    }

    fn reach_of(e: f64) -> (f64, f64, f64) {
        reach(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, 1.0, e).unwrap()
    }

    #[test]
    fn rows_too_deep_leave_the_first_span_undecided() {
        assert!(reach(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, 1.0, 1.0).is_none());
        assert_eq!(
            reach(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, 1.0, 0.0),
            Some((0.0, 0.0, 0.0))
        );
    }

    #[test]
    fn a_trough_touching_a_floor_inside_its_domain_is_not_decided() {
        let mut pts = Vec::new();
        for (x, z) in [(0.0, 4.0), (1.0, 2.0), (2.0, 4.0)] {
            for y in [0.0, 1.0, 2.0] {
                pts.push([x, y, z]);
            }
        }
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let trough = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        assert!(!meets(&floor(), &trough));
    }

    /// The rough heights pass every side the exact heights decide (row PF3162: they only
    /// skip the exact ones where no side can be decided): the round on the floor, its tangent
    /// row on it, a unit below it and pressed through, the trough; and on a net whose every row
    /// and column crosses the floor no side passes, so its exact heights are not read.
    #[test]
    fn rough_heights_keep_every_side_the_exact_ones_decide() {
        let Surface::Plane(p) = floor() else {
            unreachable!()
        };
        let ulp = 3.0 - 3.0f64.next_down();
        let mut pts = Vec::new();
        for (x, z) in [(0.0, 4.0), (1.0, 2.0), (2.0, 4.0)] {
            for y in [0.0, 1.0, 2.0] {
                pts.push([x, y, z]);
            }
        }
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let trough = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        let mut decided = 0;
        for s in [corner(0.0), corner(ulp), corner(0.1), trough.clone()] {
            let Surface::Nurbs(n) = &s else {
                unreachable!()
            };
            let exact = heights(at(&p), n).unwrap();
            let rough = rough_heights(at(&p), n);
            for side in SIDES {
                let rough_passes = far_rows_may_clear(n, rough.as_deref(), side);
                if within(&s, n, &exact, side, 0.0).is_some() {
                    decided += 1;
                    assert!(rough_passes, "{:?} {:?}", side.axis, side.high);
                }
            }
        }
        assert!(decided >= 2, "{decided}");
        let mut pts = Vec::new();
        for i in 0..3u32 {
            for j in 0..3u32 {
                let z = if (i + j) % 2 == 0 { 4.0 } else { 2.0 };
                pts.push([f64::from(i), f64::from(j), z]);
            }
        }
        let crossing = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
        let n = &crossing;
        let rough = rough_heights(at(&p), n);
        assert!(
            !SIDES
                .into_iter()
                .any(|side| far_rows_may_clear(n, rough.as_deref(), side))
        );
    }

    /// A wall of degree 1 across standing on the oblique plane through the origin with
    /// normal `(0, 0.6, 0.8)`: its rim row the bowed curve in the plane, its far row `h`
    /// along the normal and slid `slide` across the plane, so the wall leans (scx-boolean's
    /// `tangent_along` test net).
    fn oblique(h: f64, slide: f64) -> Surface {
        let (e1, e2, n) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.8, -0.6),
            Vec3::new(0.0, 0.6, 0.8),
        );
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points: Vec<[f64; 3]> = [(0.0, 0.0), (5.0, -2.0), (10.0, 0.0)]
            .iter()
            .flat_map(|&(x, bow)| {
                [0.0, 1.0].map(move |j| e1 * x + e2 * (bow + j * slide) + n * (j * h))
            })
            .map(|p| [p.x, p.y, p.z])
            .collect();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(along, across, Net::new(3, 2, points).unwrap(), None).unwrap(),
        ))
    }

    /// Row PF3699 (SolidCraft's #737 and #756 fin joins): a wall rising from an oblique plane
    /// and one falling from it along the same rim, neither a plane, meet only beside the rim,
    /// either way round: the rising wall's far row clears its rim row's plane and the falling
    /// wall's hulls reach past it by rounding, so the reach is far under the allowance and the
    /// rim's side is the strip. A falling wall that dips back above the plane is not decided,
    /// nor a pair whose boundary leaves no room.
    #[test]
    fn walls_either_side_of_one_rim_plane_meet_only_beside_the_rim() {
        let (up, down) = (oblique(1.0, 0.5), oblique(-0.6, 0.3));
        let mut strips = Vec::new();
        assert!(meets_near_sides_only(
            &up,
            &down,
            [unit(), unit()],
            NO_PADS,
            1e-5,
            |k, strip, room| {
                strips.push((k, strip, room));
                true
            }
        ));
        let (k, strip, room) = strips.pop().unwrap();
        assert_eq!(k, 0);
        assert!(strip.y_min() == 0.0 && strip.y_max() < 1e-9, "{strip:?}");
        assert!(room > 0.99e-5, "{room}");
        assert!(meets(&down, &up));
        // The falling wall poking back above the plane: no side clears.
        let poking = oblique(0.6, 0.3);
        assert!(!meets(&up, &poking));
        // The rising wall's own boundary takes the allowance.
        assert!(!meets_near_sides_only(
            &up,
            &down,
            [unit(), unit()],
            NO_PADS,
            1e-5,
            |_, _, _| false
        ));
    }

    /// Row PF4833 (the pin's one seamed dimple face over a through hole's rim grown past its
    /// radius, rho 3 by d 4): the plane of the grown top against the revolution of the tube's
    /// arc from the top down to the apex, tangent to it along the rim circle. The procedural
    /// face is read as its net, a pad from it: the net's rim row and its tangent row lie on the
    /// plane, its apex row below, so every common point lies beside the rim's side, within the
    /// allowance once the pad's twice is taken from it. A pad that takes the allowance, the
    /// procedural surface not read as its net, or the plane lowered through the dimple is not
    /// decided.
    #[test]
    fn a_dimple_leaving_its_top_tangentially_meets_it_only_beside_the_rim() {
        use scx_curve::{Circle, Curve};
        use scx_num::frame::Sense;
        use scx_num::units::Length;
        use scx_surface::{Procedural, Revolution};
        let (rho, d, top) = (3.0f64, 4.0f64, 8.0f64);
        let skin = |reach: f64| {
            let (a, e_r) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let centre = Point3::new(0.0, 0.0, top - d);
            let frame = Frame::new(centre + e_r * rho, e_r.cross(a), a).unwrap();
            let circle = Circle::new(frame, Length::from_mm(d), Sense::Forward).unwrap();
            let range = Extent1d::new(0.0, reach).unwrap();
            let rev = Revolution::new(&Curve::Circle(circle), range, centre, a).unwrap();
            Procedural::new(rev).unwrap()
        };
        let plane = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, top),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let dimple = skin(fmath::asin(rho / d));
        let net = Surface::Nurbs(Arc::clone(dimple.shared_net()));
        let pad = dimple.bound();
        assert!((0.0..1e-12).contains(&pad), "{pad}");
        let allowed = 1e-5;
        let boxes = [unit(), dimple.shared_net().domain()];
        let mut strips = Vec::new();
        assert!(meets_near_sides_only(
            &plane,
            &net,
            boxes,
            [0.0, pad],
            allowed,
            |k, strip, room| {
                strips.push((k, strip, room));
                true
            }
        ));
        let (k, strip, room) = strips.pop().unwrap();
        assert_eq!(k, 1);
        // the reach (the nets beside the rim and the pads twice) fits in the allowance
        assert!(room > 0.0 && room < allowed - 2.0 * pad, "{room} {pad}");
        // the strip is a sliver beside one side of the net's domain
        let whole = dimple.shared_net().domain();
        let (w, h) = (strip.x_max() - strip.x_min(), strip.y_max() - strip.y_min());
        let (ww, wh) = (whole.x_max() - whole.x_min(), whole.y_max() - whole.y_min());
        assert!(
            (w == ww && h < 1e-6 * wh) || (h == wh && w < 1e-6 * ww),
            "{strip:?}"
        );
        assert!(meets_near_sides_only(
            &net,
            &plane,
            [boxes[1], boxes[0]],
            [pad, 0.0],
            allowed,
            |_, _, _| true
        ));
        // the pad's twice takes the allowance
        assert!(!meets_near_sides_only(
            &plane,
            &net,
            boxes,
            [0.0, allowed],
            allowed,
            |_, _, _| true
        ));
        // the procedural surface itself is not read
        let procedural = Surface::Procedural(Arc::new(dimple));
        assert!(!meets_near_sides_only(
            &plane,
            &procedural,
            boxes,
            [0.0, pad],
            allowed,
            |_, _, _| true
        ));
        assert!(!meets_near_sides_only(
            &plane,
            &procedural,
            boxes,
            NO_PADS,
            allowed,
            |_, _, _| true
        ));
        // the plane lowered by 0.1 cuts through the dimple: not decided
        let lowered = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, top - 0.1),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        assert!(!meets_near_sides_only(
            &lowered,
            &net,
            boxes,
            [0.0, pad],
            allowed,
            |_, _, _| true
        ));
    }
}
