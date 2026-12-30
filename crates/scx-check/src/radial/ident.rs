// Written for solidcorex. Apache-2.0.
//! An ordinary internal cut of a smooth tensor patch. If both fins
//! follow the same parameter line with opposite senses, the leavings
//! are negatives at each parameter. They must still be nonzero.
//! Enclose Su, Sv and the *stored* edge tangent independently.
use super::{Budget, Curve, Curve2, Edgewise, Ivl as I, Surface, Vec3};
use scx_nurbs_surface::ParamAxis::{U, V};
type X = Vec3<I>;
fn pt(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(I::from)
}
fn union(p: X, q: X) -> X {
    X::new(p.x.hull(q.x), p.y.hull(q.y), p.z.hull(q.z))
}
fn control(p: [f64; 3], hw: [f64; 3], w: f64) -> X {
    union(pt(p) * I::from(w), pt(hw))
}
fn nonzero(p: X) -> bool {
    p.x.lo > 0. || p.x.hi < 0. || p.y.lo > 0. || p.y.hi < 0. || p.z.lo > 0. || p.z.hi < 0.
}
pub(super) fn kept(edge: &Edgewise<'_>, budget: &mut Budget) -> Option<()> {
    let [a, b] = edge.legs.as_slice() else {
        return None;
    };
    if a.stalled || b.stalled || a.sense.mid() != -b.sense.mid() {
        return None;
    }
    let (Surface::Nurbs(n), Surface::Nurbs(other), Curve::Nurbs(c)) =
        (a.surface, b.surface, edge.curve)
    else {
        return None;
    };
    if !(std::sync::Arc::ptr_eq(n, other) || n == other)
        || !std::ptr::eq(n.as_ref(), n.formula())
        || !std::ptr::eq(other.as_ref(), other.formula())
    {
        return None;
    }
    let (Curve2::Line(x), Curve2::Line(y)) = (a.pc, b.pc) else {
        return None;
    };
    if x != y {
        return None;
    }
    let path = Iso::line(x.origin().to_array(), x.direction().to_array())?;
    section(n, c, path, edge.lo, edge.hi, budget)
}

// Read the original homogeneous controls in edge order without
// materializing a swapped or reversed sheet. Only a signed permutation
// is used. It may flip the normal, but does so on both uses, keeping
// their opposite leavings. All actual non-vanishing tests remain below.
#[derive(Clone, Copy)]
pub(super) struct Iso {
    pub(super) fixed: f64,
    pub(super) along: scx_nurbs_surface::ParamAxis,
    backwards: bool,
}
impl Iso {
    pub(super) fn orientation(self) -> f64 {
        if (self.along == U) ^ self.backwards {
            -1.
        } else {
            1.
        }
    }
    pub(super) fn line([x, y]: [f64; 2], [du, dv]: [f64; 2]) -> Option<Self> {
        let (fixed, along, rate) = if du == 0. && y == 0. {
            (x, V, dv)
        } else if dv == 0. && x == 0. {
            (y, U, du)
        } else {
            return None;
        };
        (rate.abs() == 1.).then_some(Self {
            fixed,
            along,
            backwards: rate < 0.,
        })
    }
    pub(super) fn matches(self, curve: &[f64], sheet: &[f64]) -> bool {
        if self.backwards {
            curve.iter().copied().eq(sheet.iter().rev().map(|&v| -v))
        } else {
            curve == sheet
        }
    }
    pub(super) fn index(self, i: usize, j: usize, len: usize) -> (usize, usize) {
        let s = if self.backwards { len - 1 - j } else { j };
        match self.along {
            V => (i, s),
            U => (s, i),
        }
    }
}
fn section(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    c: &scx_nurbs::NurbsCurve<3>,
    path: Iso,
    lo: f64,
    hi: f64,
    budget: &mut Budget,
) -> Option<()> {
    // Logical V follows the common trim, logical U is transverse.
    // The edge knot sequence is already in increasing edge parameter.
    let u = path.fixed;
    let along = path.along;
    let cross = along.opposite();
    let (k, h) = (n.knots(cross), c.knots());
    let (du, dv) = (n.degree(cross), n.degree(along));
    let rows = n.points().nrows();
    let cols = n.points().ncols();
    let (m, r) = match along {
        V => (rows, cols),
        U => (cols, rows),
    };
    if du == 0
        || du > 16
        || dv == 0
        || dv > 16
        || n.period(along).is_some()
        || !n.knot_vector(V).is_clamped()
        || !n.knot_vector(U).is_clamped()
        || c.degree() != dv
        || !path.matches(h, n.knots(along))
        || c.points().len() != r
        || !(lo >= *h.get(dv)? && hi <= *h.get(r)? && u > *k.get(du)? && u < *k.get(m)?)
        || !h
            .get(dv..=r)?
            .windows(dv)
            .all(|s| dv == 1 || s.first() < s.last())
        || (dv == 1 && r != 2)
    {
        return None;
    }
    let span = k.partition_point(|&v| v < u).checked_sub(1)?;
    if !(*k.get(span)? < u && u < *k.get(span + 1)?) {
        return None;
    }
    let weight = match c.weights() {
        Some(w) => *w.first()?,
        None => 1.,
    };
    if !(weight.is_finite() && weight > 0.)
        || c.weights().is_some_and(|w| w.iter().any(|&v| v != weight))
    {
        return None;
    }
    let tangent = |j| {
        Some(match c.weighted_points() {
            Some(h) => control(*c.points().get(j)?, *h.get(j)?, weight),
            None => pt(*c.points().get(j)?),
        })
    };
    let weights = n.weights()?;
    let hw = n.weighted_points()?;
    if !(lo < hi && *h.get(dv)? < *h.get(r)?) || r > 4096 {
        return None;
    }
    let mut setup = Vec::with_capacity(du + 1);
    for i in span - du..=span {
        let at = |j| {
            let (a, b) = path.index(i, j, r);
            weights.get(a, b).copied()
        };
        let w = at(0)?;
        if !(w > 0. && w.is_finite()) || (1..r).any(|j| at(j) != Some(w)) {
            return None;
        }
        setup.push((i, w));
    }
    // de Boor at a fixed U down to the last linear interpolation.
    // The U derivative of this Bezier germ is positively proportional
    // to the difference of the two remaining dehomogenized points.
    // Since each control row has constant weight along V, this scale
    // and both last weights are independent of V.
    let mut coeff = Vec::with_capacity(du * (du + 1) / 2);
    for level in 1..=du {
        for j in (level..=du).rev() {
            let i = span - du + j;
            let alpha = (I::from(u) - I::from(*k.get(i)?))
                / (I::from(*k.get(i + du + 1 - level)?) - I::from(*k.get(i)?));
            coeff.push((j, I::from(1.) - alpha, alpha));
        }
    }
    // The penultimate pair in de Boor is a linear function of the
    // homogeneous column. Propagate its two coefficient vectors back
    // through the recurrence once. Every V column uses the same rows,
    // the same constants and the same weights.
    let z = I::from(0.);
    let one = I::from(1.);
    let mut basis = [(z, z); 17];
    basis.get_mut(du - 1)?.0 = one;
    basis.get_mut(du)?.1 = one;
    for &(p, l, t) in coeff.split_last()?.1.iter().rev() {
        let [left, right] = basis.get_mut(p.checked_sub(1)?..=p)? else {
            return None;
        };
        let (a, b) = *right;
        let (x, y) = *left;
        *left = (x + a * l, y + b * l);
        *right = (a * t, b * t);
    }
    let mut wa = z;
    let mut wb = z;
    for (&(a, b), &(_, w)) in basis.iter().zip(&setup) {
        wa = wa + a.times_point(w);
        wb = wb + b.times_point(w);
    }
    if !(wa.lo > 0. && wb.lo > 0. && wa.is_finite() && wb.is_finite()) {
        return None;
    }
    let (_, l, t) = *coeff.last()?;
    // The two combinations are (1-t)A+tB and Wa*B-Wb*A.
    // Wa*Wb is strictly positive and constant along V, hence the
    // latter is a valid direction for the transverse derivative.
    // When the stored homogeneous coordinate is the correctly rounded
    // normal product of the nominal control and its weight, one relative
    // spacing suffices to include the exact product. Enclose both
    // representations by widening the two row coefficients just once.
    let spacing = I::new(1. - f64::EPSILON, 1. + f64::EPSILON);
    for q in basis.get_mut(..=du)? {
        let (a, b) = *q;
        *q = ((a * l + b * t) * spacing, (b * wa - a * wb) * spacing);
    }
    let mut along = Vec::with_capacity(r);
    let mut across = Vec::with_capacity(r);
    let mut trace = Vec::with_capacity(r);
    for j in 0..r {
        budget.charge(1).ok()?;
        let mut v = pt([0.; 3]);
        let mut u = pt([0.; 3]);
        for (&(a, b), &(i, w)) in basis.iter().zip(&setup) {
            let (row, col) = path.index(i, j, r);
            let q = *n.points().get(row, col)?;
            let h = *hw.get(row, col)?;
            if h.into_iter()
                .zip(q)
                .all(|(hw, q)| hw == q * w && (hw.is_normal() || q == 0.))
            {
                let p = Vec3::from_array(h);
                v = v + p.map(|x| a.times_point(x));
                u = u + p.map(|x| b.times_point(x));
            } else {
                let p = control(q, h, w);
                v = v + p * a;
                u = u + p * b;
            }
        }
        along.push(v);
        across.push(u);
        trace.push(tangent(j)?);
    }
    // V and edge tangents lie in the positive cone of consecutive
    // control steps. Strict positivity of their dot product rules
    // out a normal parallel to the tangent once Su x Sv is nonzero.
    for i in dv..r {
        let (a, b) = (*h.get(i)?, *h.get(i + 1)?);
        if a >= b || a > hi || b < lo {
            continue;
        }
        let active = i - dv..=i;
        let differences = |p: &[X]| {
            p.get(active.clone())?
                .array_windows::<2>()
                .map(|&[a, b]| b - a)
                .reduce(union)
        };
        let v = differences(&along)?;
        let t = differences(&trace)?;
        let x = across.get(active)?.iter().copied().reduce(union)?;
        let dot = v.dot(t);
        let normal = x.cross(v);
        if !dot.is_finite()
            || dot.lo <= 0.
            || !normal.to_array().iter().all(|q| q.is_finite())
            || !nonzero(normal)
        {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    #[test]
    fn only_a_regular_common_section_has_opposed_leavings() {
        for degree in 2..=6 {
            for mode in 0..=6 {
                let k = degree + 1;
                let knots = KnotVector::new(degree, [vec![0.; k], vec![1.; k]].concat()).unwrap();
                let mut p = Vec::new();
                let mut weights = Vec::new();
                for i in 0..k {
                    for j in 0..k {
                        let x = if mode == 1 { 0. } else { i as f64 };
                        let y = if mode == 2 && j == k - 1 {
                            0.
                        } else {
                            j as f64
                        };
                        p.push([630000. + x, y - 220500., 693000. + x * 0.02]);
                        weights.push(if mode == 3 && j == 1 {
                            1.5
                        } else {
                            1. + i as f64 / 8.
                        });
                    }
                }
                let n = NurbsSurface::new(
                    knots.clone(),
                    knots.clone(),
                    Net::new(k, k, p).unwrap(),
                    Some(Net::new(k, k, weights).unwrap()),
                )
                .unwrap();
                let mut edge = Vec::new();
                for j in 0..k {
                    let t = j as f64;
                    edge.push(if mode == 4 { [0., 0., t] } else { [0., t, 0.] });
                }
                let c = NurbsCurve::new(knots, edge, Some(vec![0.9; k])).unwrap();
                let u = if mode == 5 { 0. } else { 0.25 };
                for (shape, at, dir) in [
                    (n.clone(), [u, 0.], [0., 1.]),
                    (n.reversed(V), [u, 0.], [0., -1.]),
                    (n.swapped(), [0., u], [1., 0.]),
                    (n.swapped().reversed(U), [0., u], [-1., 0.]),
                ] {
                    let mut grant = if mode == 6 {
                        Budget::new(1)
                    } else {
                        Budget::unlimited()
                    };
                    let path = Iso::line(at, dir).unwrap();
                    assert_eq!(
                        section(&shape, &c, path, 0., 1., &mut grant).is_some(),
                        mode == 0,
                        "{degree} {mode} {dir:?}"
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod section_tests {
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    #[test]
    fn affine_row_directions_on_non_uniform_spans_and_reversed_sections() {
        for du in [1, 2, 3, 7, 9, 16] {
            for dv in [2, 3, 6] {
                let u = KnotVector::new(
                    du,
                    [vec![0.; du + 1], vec![0.13, 0.27, 0.94], vec![1.; du + 1]].concat(),
                )
                .unwrap();
                let v = KnotVector::new(
                    dv,
                    [vec![0.; dv + 1], vec![0.37], vec![1.; dv + 1]].concat(),
                )
                .unwrap();
                let m = du + 4;
                let r = dv + 2;
                for reflected in [false, true] {
                    for case in 0..4 {
                        let mut p = Vec::new();
                        let mut weights = Vec::new();
                        for i in 0..m {
                            let a = if case == 1 {
                                0.
                            } else if reflected {
                                -(i as f64)
                            } else {
                                i as f64
                            };
                            let w = [1.0, 0.7, 1.3, 1.6, 0.5][i % 5];
                            for j in 0..r {
                                let b = if case == 2 { 0. } else { j as f64 };
                                p.push([
                                    630000. + a * 4. + b,
                                    -220500. + 2. * b - a,
                                    693000. + a * 0.25 + b * 0.5,
                                ]);
                                weights.push(w);
                            }
                        }
                        let n = NurbsSurface::new(
                            u.clone(),
                            v.clone(),
                            Net::new(m, r, p).unwrap(),
                            Some(Net::new(m, r, weights).unwrap()),
                        )
                        .unwrap();
                        let sense = if case == 3 { -1. } else { 1. };
                        let curve = NurbsCurve::new(
                            v.clone(),
                            (0..r).map(|j| [0., sense * j as f64, 0.]).collect(),
                            None,
                        )
                        .unwrap();
                        for x in [0.07, 0.19, 0.43, 0.952] {
                            for (s, at, dir) in [
                                (n.clone(), [x, 0.], [0., 1.]),
                                (n.reversed(V), [x, 0.], [0., -1.]),
                                (n.swapped(), [0., x], [1., 0.]),
                                (n.swapped().reversed(U), [0., x], [-1., 0.]),
                            ] {
                                let mut work = Budget::unlimited();
                                let path = Iso::line(at, dir).unwrap();
                                let d = section(&s, &curve, path, 0., 1., &mut work);
                                assert_eq!(
                                    d.is_some(),
                                    case == 0,
                                    "{du} {dv} {reflected} {case} {x} {dir:?}"
                                );
                                assert_eq!(work.used(), r as u64);
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn only_exact_axis_maps_and_knots_are_eligible() {
        assert!(Iso::line([0.3, 0.1], [0., 1.]).is_none());
        assert!(Iso::line([0., 0.3], [1., f64::EPSILON]).is_none());
        assert!(Iso::line([0., 0.3], [1. + f64::EPSILON, 0.]).is_none());
        let path = Iso::line([0., 0.3], [-1., 0.]).unwrap();
        assert!(path.matches(&[0., 0.3, 1.], &[-1., -0.3, 0.]));
        assert!(!path.matches(&[0., 0.3, 1.], &[-1., (-0.3_f64).next_up(), 0.]));
        assert!(!path.matches(&[0., 0.3, 1.], &[0., 0.3, 1.]));
    }
}
