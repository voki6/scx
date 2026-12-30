// Written for solidcorex. Apache-2.0.
//! Enclose the departure of two surface patches once per matching U knot span.
//! Every common-edge tangent is a positive combination of first differences.
use super::direction::control;
use super::{Budget, Curve, Curve2, Edgewise, Extent2d, Ivl, Leg, Surface, Vec3};
use scx_nurbs_surface::ParamAxis::{U, V};
type X = Vec3<Ivl>;
fn iv(t: f64) -> Ivl {
    Ivl::from(t)
}
fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
pub(super) fn kept(w: &Edgewise<'_>, budget: &mut Budget) -> Option<()> {
    if seam(w, budget).is_some() {
        return Some(());
    }
    let Curve::Nurbs(c) = w.curve else {
        return None;
    };
    if w.legs.len() != 2
        || w.legs.iter().any(|l| l.stalled)
        || !w.kinks.is_empty()
        || c.weights().is_some()
        || c.degree() > 32
        || c.degree() == 0
    {
        return None;
    }
    let choose =
        |l: &Leg<'_>| matches!(l.pc, Curve2::Line(_)) && matches!(l.surface, Surface::Nurbs(_));
    let g = w.legs.iter().position(choose)?;
    let (a, b) = (w.legs.get(g)?, w.legs.get(1 - g)?);
    let (Surface::Nurbs(n), Curve2::Line(l)) = (a.surface, a.pc) else {
        return None;
    };
    let k = c.knots();
    let d = c.degree();
    let p = c.points();
    let h = n.domain();
    let (along, across, at, low, high, orient) =
        if l.origin().x == 0. && l.direction().x == 1. && l.direction().y == 0. {
            (U, V, l.origin().y, h.y_min(), h.y_max(), 1.)
        } else if l.origin().y == 0. && l.direction().y == 1. && l.direction().x == 0. {
            (V, U, l.origin().x, h.x_min(), h.x_max(), -1.)
        } else {
            return None;
        };
    let (first_u, last_u) = (c.domain().min(), c.domain().max());
    if !std::ptr::eq(n.as_ref(), n.formula())
        || n.degree(across) == 0
        || n.period(across).is_some()
        || !n.knot_vector(V).is_clamped()
        || !n.knot_vector(U).is_clamped()
        || w.lo < first_u
        || w.hi > last_u
        || n.degree(along) != d
        || n.knots(along) != k
        || !k.windows(d).all(|s| {
            s.first() != s.last() || s.first() == Some(&first_u) || s.first() == Some(&last_u)
        })
    {
        return None;
    }
    // The transverse derivative at a clamped boundary depends on
    // the boundary row and just its adjacent row. Its positive scale
    // (degree / first nonzero knot span) is irrelevant to its direction.
    let last = if along == U {
        n.points().ncols()
    } else {
        n.points().nrows()
    } - 1;
    let (col, next, sign) = if at == low {
        (0, 1, orient)
    } else if at == high {
        (last, last - 1, -orient)
    } else {
        return None;
    };
    let idx = |j, col| if along == U { (j, col) } else { (col, j) };
    let hp = n.weighted_points()?;
    let weights = n.weights()?;
    // The active B-spline basis on a knot span i sees only
    // controls i-degree through i. This also covers both limits at
    // each interior join. At a trim endpoint, the degree-multiplicity
    // guard above excludes a C0 join. Include both end pairs for
    // an alternate lift on a periodic chart.
    let (active, stop) = influence(k, d, w.lo, w.hi)?;
    let matches = |j: usize| -> Option<()> {
        let (a, b) = idx(j, col);
        let point = p.get(j)?;
        (n.points().get(a, b)? == point && hp.get(a, b)? == point && *weights.get(a, b)? == 1.)
            .then_some(())
    };
    for j in active.checked_sub(d)?..stop {
        matches(j)?;
    }
    if n.period(along).is_some() {
        if w.lo == first_u {
            matches(p.len().checked_sub(2)?)?;
            matches(p.len().checked_sub(1)?)?;
        }
        if w.hi == last_u {
            matches(0)?;
            matches(1)?;
        }
    }
    let transverse = |j: usize| -> Option<(X, Ivl)> {
        let (a, b) = idx(j, next);
        let wt = *weights.get(a, b)?;
        if !(wt > 0. && wt.is_finite()) {
            return None;
        }
        let x = control(*n.points().get(a, b)?, *hp.get(a, b)?, wt)? - vec(*p.get(j)?);
        Some((x, iv(wt)))
    };
    let other = match (b.surface, b.pc) {
        (Surface::Plane(_), _) => None,
        (Surface::Nurbs(_), Curve2::Nurbs(q))
            if q.weights().is_none()
                && q.degree() > 0
                && q.degree() <= 32
                && q.domain().min() <= w.lo
                && q.domain().max() >= w.hi =>
        {
            Some(q)
        }
        _ => return None,
    };
    // A plane has a constant normal; no pcurve restriction is needed.
    let plane = if other.is_none() {
        Some(
            b.surface
                .normal_over(Extent2d::from_bounds(0., 0., 1., 1.)?)?,
        )
    } else {
        None
    };
    let mut chart = crate::gaps::compose::Chart::default();
    for i in active..stop {
        let (lo, hi) = (*k.get(i)?, *k.get(i + 1)?);
        if hi <= lo || lo >= w.hi || hi <= w.lo {
            continue;
        }
        budget.charge(2).ok()?;
        let section = p.get(i - d..=i)?;
        let t = super::direction::tangents(section)?;
        let rail = section.iter().map(|&x| vec(x)).reduce(hull)?;
        let mut middle = None;
        let mut w_range: Option<Ivl> = None;
        for j in i - d..=i {
            let (x, wt) = transverse(j)?;
            w_range = Some(w_range.map_or(wt, |w| w.hull(wt)));
            middle = Some(middle.map_or(x, |v| hull(v, x)));
        }
        let r = w_range?;
        let mean = r; // The sample and its mean independently lie in this range.
        let change = (rail - rail.map(|x| iv(x.mid()))) * ((r - mean) / mean);
        let normal = t.cross((middle? + change) * iv(sign));
        let left = normal.cross(t) * a.sense;
        let right = if let Some(q) = other {
            // Independently enclose all active controls of the second pcurve.
            // Its knots need not match the edge. Include both one-sided
            // limits on every knot at the ends of the requested interval.
            let knots = q.knots();
            let first = knots
                .partition_point(|&x| x < lo.max(w.lo))
                .saturating_sub(q.degree() + 1);
            let last = knots
                .partition_point(|&x| x <= hi.min(w.hi))
                .min(q.points().len());
            let span = q.points().get(first..last)?;
            let [x, y] = super::direction::uv_box(span)?;
            chart
                .normal(b.surface, x, y)
                .filter(|v| left.dot(v.cross(t) * b.sense).hi < 0.)
                .or_else(|| {
                    b.surface
                        .normal_over(Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?)
                })?
        } else {
            plane?
        }
        .cross(t)
            * b.sense;
        let opposed = |a: X| {
            let s = a.dot(right);
            s.is_finite() && s.hi < 0.
        };
        if !opposed(left) {
            return None;
        }
        // At either end a periodic surface can select the opposite lift.
        // Enclose its one-sided derivative against the same physical edge
        // tangent and the same opposing normal (the other pcurve is fixed).
        if n.period(along).is_some() {
            let wrapped = |j: usize, k: usize| -> Option<()> {
                let tangent = vec(*p.get(k + 1)?) - vec(*p.get(k)?);
                let normal = tangent.cross(transverse(j)?.0 * iv(sign));
                opposed(normal.cross(t) * a.sense).then_some(())
            };
            if w.lo == first_u && lo == first_u {
                wrapped(p.len() - 1, p.len() - 2)?;
            }
            if w.hi == last_u && hi == last_u {
                wrapped(0, 0)?;
            }
        }
    }
    Some(())
}
// A straight iso-pcurve at a clamped end or a full-multiplicity knot.
// A rail with unit weights and constant-weight neighbors gives exact
// derivative controls for the transverse direction. Test every available
// one-sided derivative, including the opposite end of a periodic chart.
fn seam(w: &Edgewise<'_>, budget: &mut Budget) -> Option<()> {
    let Curve::Nurbs(c) = w.curve else {
        return None;
    };
    let deg = c.degree();
    let p = c.points();
    if w.legs.len() != 2
        || w.legs.iter().any(|l| l.stalled)
        || !w.kinks.is_empty()
        || c.weights().is_some()
        || deg == 0
        || deg > 32
        || w.lo < c.domain().min()
        || w.hi > c.domain().max()
    {
        return None;
    }
    let mut directions = Vec::new();
    for l in &w.legs {
        let (Surface::Nurbs(n), Curve2::Line(pc)) = (l.surface, l.pc) else {
            return None;
        };
        let iso = super::ident::Iso::line(pc.origin().to_array(), pc.direction().to_array())?;
        directions.push(seam_rows(n, c, iso)?);
    }
    for i in deg..p.len() {
        let (lo, hi) = (*c.knots().get(i)?, *c.knots().get(i + 1)?);
        if hi <= lo || lo >= w.hi || hi <= w.lo {
            continue;
        }
        budget.charge(2).ok()?;
        let t = super::direction::tangents(p.get(i - deg..=i)?)?;
        let left = |j: usize| {
            let mut range = None;
            for row in directions.get(j)? {
                for &x in row.get(i - deg..=i)? {
                    range = Some(range.map_or(x, |v| hull(v, x)));
                }
            }
            Some(range?.cross(t).cross(t) * w.legs.get(j)?.sense)
        };
        let dot = left(0)?.dot(left(1)?);
        if !dot.is_finite() || dot.hi >= 0. {
            return None;
        }
    }
    Some(())
}

fn seam_rows(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    c: &scx_nurbs::NurbsCurve<3>,
    path: super::ident::Iso,
) -> Option<Vec<Vec<X>>> {
    let at = path.fixed;
    let along = path.along;
    let across = along.opposite();
    let k = n.knots(across);
    let bounds = n.knot_vector(across).domain();
    let (low, high) = (bounds.min(), bounds.max());
    let d = n.degree(across);
    let p = c.points();
    let (nr, len) = match along {
        V => (n.points().nrows(), n.points().ncols()),
        U => (n.points().ncols(), n.points().nrows()),
    };
    if !std::ptr::eq(n, n.formula())
        || !(1..=32).contains(&d)
        || n.degree(along) != c.degree()
        || len != p.len()
        || !path.matches(c.knots(), n.knots(along))
        || n.period(along).is_some()
        || at < low
        || at > high
        || !k.get(..=d)?.iter().all(|&x| x == low)
        || !k.get(nr..)?.iter().all(|&x| x == high)
    {
        return None;
    }
    let mut adjacent = Vec::new();
    if at == low || at == high {
        if n.period(across).is_some() || at == low {
            adjacent.push((0, 1, 1.));
        }
        if n.period(across).is_some() || at == high {
            adjacent.push((nr - 1, nr - 2, -1.));
        }
    } else {
        let i = k.partition_point(|&u| u < at);
        let j = k.partition_point(|&u| u <= at);
        if j - i != d {
            return None;
        }
        let row = i.checked_sub(1)?;
        adjacent.push((row, row.checked_sub(1)?, -1.));
        adjacent.push((row, row + 1, 1.));
    }
    // The logical partials here are the transverse derivative and
    // the derivative in edge order. Each axis exchange and each
    // reversal flips their cross product. Undo this sign per use
    // before comparing the two leavings, even with mixed charts.
    let orient = path.orientation();
    let hw = n.weighted_points()?;
    let weights = n.weights()?;
    let mut dirs = Vec::new();
    for (i, j, sign) in adjacent {
        let (a, b) = path.index(j, 0, len);
        let t = *weights.get(a, b)?;
        if !(t > 0. && t.is_finite()) {
            return None;
        }
        let mut col = Vec::with_capacity(len);
        for (s, &r) in p.iter().enumerate() {
            let (a, b) = path.index(i, s, len);
            if *n.points().get(a, b)? != r || *hw.get(a, b)? != r || *weights.get(a, b)? != 1. {
                return None;
            }
            let (a, b) = path.index(j, s, len);
            if *weights.get(a, b)? != t {
                return None;
            }
            let x = control(*n.points().get(a, b)?, *hw.get(a, b)?, t)?;
            col.push((x - vec(r)) * iv(sign * orient));
        }
        dirs.push(col);
    }
    Some(dirs)
}
#[cfg(test)]
mod axes {
    use super::super::ident::Iso;
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    #[test]
    fn both_sides_of_a_seam_keep_the_physical_orientation() {
        let u = KnotVector::new(2, vec![0., 0., 0., 0.4, 0.4, 1., 1., 1.]).unwrap();
        let v = KnotVector::new(2, vec![0., 0., 0., 0.38, 1., 1., 1.]).unwrap();
        for bad in 0..3 {
            let mut xyz = Vec::new();
            let mut weights = Vec::new();
            for i in 0..5 {
                for j in 0..4 {
                    let z = if bad == 1 && i == 2 && j == 2 { 1. } else { 0. };
                    xyz.push([i as f64 - 2., f64::from(j), z]);
                    weights.push(if bad == 2 && i == 3 && j == 1 {
                        1.25
                    } else {
                        [1., 0.75, 1., 0.5, 1.][i]
                    });
                }
            }
            let n = NurbsSurface::new(
                u.clone(),
                v.clone(),
                Net::new(5, 4, xyz).unwrap(),
                Some(Net::new(5, 4, weights).unwrap()),
            )
            .unwrap();
            let c = NurbsCurve::new(
                v.clone(),
                (0..4).map(|j| [0., f64::from(j), 0.]).collect(),
                None,
            )
            .unwrap();
            for (s, at, dir, sign) in [
                (n.clone(), [0.4, 0.], [0., 1.], 1.),
                (n.reversed(V), [0.4, 0.], [0., -1.], -1.),
                (n.swapped(), [0., 0.4], [1., 0.], -1.),
                (n.swapped().reversed(U), [0., 0.4], [-1., 0.], 1.),
                (n.reversed(U).reversed(V), [-0.4, 0.], [0., -1.], 1.),
                (n.reversed(U).swapped(), [0., -0.4], [1., 0.], 1.),
            ] {
                let got = seam_rows(&s, &c, Iso::line(at, dir).unwrap());
                if bad != 0 {
                    assert!(got.is_none());
                    continue;
                }
                let rows = got.unwrap();
                assert_eq!(rows.len(), 2);
                for q in rows.iter().flatten() {
                    assert!((q.x * iv(sign)).lo > 0.);
                }
            }
        }
    }
}

fn influence(knots: &[f64], degree: usize, lo: f64, hi: f64) -> Option<(usize, usize)> {
    if !(lo < hi
        && lo >= *knots.get(degree)?
        && hi <= *knots.get(knots.len().checked_sub(degree + 1)?)?)
    {
        return None;
    }
    let first = knots.partition_point(|&x| x <= lo).checked_sub(1)?;
    let end = knots.partition_point(|&x| x < hi);
    (first < end && first >= degree).then_some((first, end))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn trims_cover_exactly_the_spans_with_a_nonempty_open_intersection() {
        for p in 1..=16 {
            for m in 1..=p {
                let mut knots = vec![0.; p + 1];
                for u in [0.12, 0.17, 0.54, 0.73] {
                    knots.extend(std::iter::repeat_n(u, m));
                }
                knots.extend(std::iter::repeat_n(1., p + 1));
                let at = [
                    0.,
                    0.12f64.next_down(),
                    0.12,
                    0.12f64.next_up(),
                    0.14,
                    0.17,
                    0.54,
                    0.65,
                    0.73,
                    1.,
                ];
                for (i, &lo) in at.iter().enumerate() {
                    for &hi in &at[i + 1..] {
                        let (a, b) = influence(&knots, p, lo, hi).unwrap();
                        let all = (p..knots.len() - p - 1)
                            .filter(|&j| {
                                knots[j] < knots[j + 1] && knots[j] < hi && knots[j + 1] > lo
                            })
                            .collect::<Vec<_>>();
                        assert_eq!(all.first(), Some(&a));
                        assert_eq!(all.last(), Some(&(b - 1)));
                        for j in all {
                            assert!(j - p >= a - p && j < b);
                        }
                    }
                }
                assert!(influence(&knots, p, -0.1, 0.9).is_none());
                assert!(influence(&knots, p, 0.1, 1.1).is_none());
                assert!(influence(&knots, p, 0.5, 0.5).is_none());
            }
        }
    }
}
