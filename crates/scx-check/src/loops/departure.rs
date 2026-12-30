// Written for solidcorex. Apache-2.0.
//! Strict separation in the same tangent frame used by the crossing search.
//! This pass runs only after the independent overlap test returns `Lies::Off`.
use super::{Bound, Budget, Curve, Frame, Ivl, Pair, Vec3, along};
type X = Vec3<Ivl>;
type Point = [Ivl; 2];
fn iv(x: f64) -> Ivl {
    Ivl::from(x)
}
struct Polygon {
    points: Vec<X>,
    weights: Vec<Ivl>,
}
// The original control polygon (including its weights) is valid after
// a trim only as an envelope. To cut off a short piece at the new
// endpoint, first reparameterize the active subarc in homogeneous space.
fn restrict(mut controls: Polygon, domain: (f64, f64), active: (f64, f64)) -> Option<Polygon> {
    let (a, b) = domain;
    let (lo, hi) = active;
    if !(a <= lo && lo < hi && hi <= b) {
        return None;
    }
    if a == lo && b == hi {
        return Some(controls);
    }
    let o = *controls.points.first()?;
    let mut row = controls
        .points
        .iter()
        .zip(&controls.weights)
        .map(|(&p, &w)| ((p - o) * w, w))
        .collect::<Vec<_>>();
    if lo > a {
        row = super::rail_away::cut(&mut row, (iv(lo) - iv(a)) / (iv(b) - iv(a)), None)?;
    }
    if hi < b {
        row.reverse();
        row = super::rail_away::cut(&mut row, (iv(b) - iv(hi)) / (iv(b) - iv(lo)), None)?;
        row.reverse();
    }
    for (j, (p, w)) in row.into_iter().enumerate() {
        if !(w.is_finite() && w.lo > 0.) {
            return None;
        }
        *controls.points.get_mut(j)? = p / w + o;
        *controls.weights.get_mut(j)? = w;
    }
    Some(controls)
}
fn controls(b: &Bound<'_>, origin: [f64; 3]) -> Option<Polygon> {
    let Curve::Nurbs(c) = b.curve else {
        return None;
    };
    let d = c.degree();

    if !(2..=4).contains(&d)
        || c.points().len() != d + 1
        || c.knot_vector().is_periodic()
        || !c.knot_vector().is_clamped()
    {
        return None;
    }
    let wt = c.weights()?;
    let stored = c.weighted_points()?;
    let points = c
        .points()
        .iter()
        .enumerate()
        .map(|(j, &p)| {
            let w = *wt.get(j)?;
            let homogeneous = stored.get(j)?;
            if !(w.is_finite() && w > 0. && p.iter().chain(homogeneous).all(|x| x.is_finite())) {
                return None;
            }
            // Work in one translated chart for both curves. Subtract
            // origin * weight before the division to enclose even a very
            // short departure far from the world origin.
            let mut xyz = [iv(0.); 3];
            for (((dst, raw), &h), o) in xyz.iter_mut().zip(p).zip(homogeneous).zip(origin) {
                let x = iv(raw) - iv(o);
                let y = scx_nurbs::numerator_off(h, w, o).unwrap_or_else(|| iv(0.));
                *dst = x.hull(y / iv(w));
            }
            let point = X::from_array(xyz);
            (point.x.is_finite() && point.y.is_finite() && point.z.is_finite()).then_some(point)
        })
        .collect::<Option<Vec<_>>>()?;
    let weights = wt.iter().copied().map(iv).collect();
    restrict(
        Polygon { points, weights },
        (c.domain().min(), c.domain().max()),
        (b.lo, b.hi),
    )
}
fn project(q: &[X], f: &Frame) -> Option<Vec<Point>> {
    let p = q
        .iter()
        .map(|&d| [along(f.t, d), along(f.n, d)])
        .collect::<Vec<_>>();
    // A rational Bezier coordinate is strictly monotone if the projected
    // control coordinates are strictly monotone (all weights are positive).
    if !(p.array_windows::<2>().all(|[a, b]| b[0].lo > a[0].hi)
        || p.array_windows::<2>().all(|[a, b]| b[0].hi < a[0].lo))
    {
        return None;
    }
    Some(p)
}
// Seek a separating linear form y + m x. A guess for m uses midpoints.
// The final strict sign check alone carries the proof.
fn side(a: &[Point], b: &[Point]) -> bool {
    let (mut lo, mut hi) = (-f64::INFINITY, f64::INFINITY);
    for p in a {
        for q in b {
            let x = p[0].mid() - q[0].mid();
            let y = p[1].mid() - q[1].mid();
            if x > 0. {
                lo = lo.max(-y / x);
            } else if x < 0. {
                hi = hi.min(-y / x);
            } else if y.partial_cmp(&0.) != Some(core::cmp::Ordering::Greater) {
                return false;
            }
            if lo >= hi {
                return false;
            }
        }
    }
    let m = if lo < 0. && hi > 0. {
        0.
    } else if !lo.is_finite() {
        hi - hi.abs().max(1.)
    } else if !hi.is_finite() {
        lo + lo.abs().max(1.)
    } else {
        0.5 * (lo + hi)
    };
    if !m.is_finite() {
        return false;
    }
    let value = |p: &Point| p[1] + p[0].times_point(m);
    let x = a.iter().map(value).reduce(Ivl::hull);
    let y = b.iter().map(value).reduce(Ivl::hull);
    matches!((x,y),(Some(x),Some(y)) if x.is_finite()&&y.is_finite()&&x.lo>y.hi)
}
// Subdivide near an actual endpoint. Every omitted point must lie in
// the endpoint allowance used by Pair::at_own_end. Prove this from
// all controls of the removed piece, not from its parameter length.
fn trim(q: Polygon, b: &Bound<'_>, at: usize, limit: f64, origin: [f64; 3]) -> Option<Vec<X>> {
    let mut row = q.points.into_iter().zip(q.weights).collect::<Vec<_>>();
    if at == 1 {
        row.reverse();
    }
    let pivot = b.curve.point(b.end(at)).to_vec().map(iv) - Vec3::from_array(origin).map(iv);
    let length = row
        .iter()
        .map(|(p, _)| (*p - pivot).norm().hi)
        .fold(0., f64::max);
    if !(length.is_finite() && length > 0. && limit.is_finite() && limit > 0.) {
        return None;
    }
    // Predict an informative cut from the endpoint velocity. At a
    // tangent departure an excessively short cut can leave the two
    // remaining polygons indistinguishable within storage roundoff.
    // The prediction carries no proof: cut checks all omitted controls.
    let [a, b, ..] = row.as_slice() else {
        return None;
    };
    let first = (b.0 - a.0).norm().hi * (row.len() - 1) as f64 * b.1.hi / a.1.lo;
    let share = (0.875 * limit / first).min(0.25);
    let small = (0.125 * limit / length).min(0.125);
    for (p, w) in &mut row {
        *p = (*p - pivot) * *w;
    }
    let zero = Vec3::from_array([iv(0.); 3]);
    let keep = |q: &mut [_], t: f64| {
        if t > 0. {
            super::rail_away::cut(q, iv(t), Some((zero, limit)))
        } else {
            None
        }
    };
    let tail = if share > small {
        keep(&mut row.clone(), share).or_else(|| keep(&mut row, small))?
    } else {
        keep(&mut row, small)?
    };
    tail.into_iter()
        .map(|(r, s)| (s.lo > 0.).then(|| pivot + r / s))
        .collect()
}
pub(super) fn clear(pair: &Pair<'_, '_>, budget: &mut Budget) -> Option<()> {
    let (a, b) = (pair.a, pair.b);
    let Curve::Nurbs(n) = a.curve else {
        return None;
    };
    let origin = *n.points().first()?;
    let (p, q) = (controls(a, origin)?, controls(b, origin)?);
    budget.charge(2).ok()?;
    let f = Frame::new(
        pair.surface,
        a,
        a.lo + 0.5 * (a.hi - a.lo),
        b,
        b.lo + 0.5 * (b.hi - b.lo),
    )?;
    let (x, y) = (project(&p.points, &f)?, project(&q.points, &f)?);
    if side(&x, &y) || side(&y, &x) {
        return Some(());
    }
    let mut count = 0;
    let mut joint = None;
    for (i, u) in pair.joint.iter().enumerate() {
        for (j, &v) in u.iter().enumerate() {
            if v {
                joint = Some((i, j));
                count += 1;
            }
        }
    }
    let (i, j) = joint?;
    if count != 1 {
        return None;
    }
    budget.charge(2).ok()?;
    let (x, y) = (
        project(&trim(p, a, i, pair.end, origin)?, &f)?,
        project(&trim(q, b, j, pair.end, origin)?, &f)?,
    );
    if side(&x, &y) || side(&y, &x) {
        return Some(());
    }
    arms(pair, f, [i, j], origin, budget)
}
// The terminal departure proof is local. Enclose two short arms
// with that same proof and separate each remaining arc strictly
// from the *whole* opposite curve. This covers the parameter
// rectangle even when the arm lengths are very different.
fn arms(
    pair: &Pair<'_, '_>,
    frame: Frame,
    ends: [usize; 2],
    origin: [f64; 3],
    budget: &mut Budget,
) -> Option<()> {
    pair.slack?;
    let split = |e: &Bound<'_>, i: usize| {
        let p = controls(e, origin)?;
        let all = project(&p.points, &frame)?;
        // A tangent separation grows quadratically with parameter.
        // Estimate a useful parameter scale. Both the complementary
        // pieces and the chosen arms require independent proofs.
        let chord = (*p.points.last()? - *p.points.first()?).norm().hi;
        if !(chord > 0. && chord.is_finite() && pair.end > 0. && pair.end.is_finite()) {
            return None;
        }
        let width = (e.hi - e.lo) * (pair.end / chord).sqrt().min(0.25);
        let t = if i == 0 { e.lo + width } else { e.hi - width };
        if !(e.lo < t && t < e.hi) {
            return None;
        }
        let (arm, tail) = if i == 0 {
            (e.piece(e.lo, t, [true, false], 1), (t, e.hi))
        } else {
            (e.piece(t, e.hi, [false, true], 1), (e.lo, t))
        };
        let far = restrict(p, (e.lo, e.hi), tail)?;
        Some((arm, all, project(&far.points, &frame)?))
    };
    budget.charge(4).ok()?;
    let (a, x, xt) = split(pair.a, ends[0])?;
    let (b, y, yt) = split(pair.b, ends[1])?;
    if !(side(&xt, &y) && side(&x, &yt) || side(&yt, &x) && side(&y, &xt)) {
        return None;
    }
    pair.departs(frame, (&a, &b), &mut Vec::new(), budget)
        .then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn parabola() -> Polygon {
        Polygon {
            points: [[0., 0., 0.], [1., 2., 0.], [3., -1., 0.]]
                .map(|x| Vec3::from_array(x).map(iv))
                .to_vec(),
            weights: [1., 3., 2.].map(iv).to_vec(),
        }
    }
    #[test]
    fn exact_subarc_keeps_corresponding_weights() {
        let q = restrict(parabola(), (2., 6.), (3., 5.)).unwrap();
        for j in 0..=8 {
            let at = f64::from(j) / 8.;
            let s = 0.25 + 0.5 * at;
            let x = 6. * s;
            let y = 12. * s * (1. - s) - 2. * s * s;
            let w = (1. - s) * (1. - s) + 6. * s * (1. - s) + 2. * s * s;
            let low = iv(1. - at);
            let high = iv(at);
            let mut r = Vec3::from_array([iv(0.); 3]);
            let mut v = iv(0.);
            for (index, t) in [low * low, iv(2.) * low * high, high * high]
                .into_iter()
                .enumerate()
            {
                let scale = t * q.weights[index];
                r = r + q.points[index] * scale;
                v = v + scale;
            }
            for (k, a) in [(r.x, x), (r.y, y), (r.z, 0.), (v, w)] {
                assert!(k.is_finite() && k.lo <= a && k.hi >= a);
            }
        }
        assert!(restrict(parabola(), (2., 6.), (2_f64.next_down(), 4.)).is_none());
        assert!(restrict(parabola(), (2., 6.), (4., 6_f64.next_up())).is_none());
        assert!(restrict(parabola(), (2., 6.), (3., 3.)).is_none());
    }
    #[test]
    fn separated_endpoints_do_not_hide_an_interior_crossing() {
        let a = restrict(parabola(), (0., 1.), (0.25, 1.)).unwrap();
        let xy = a.points.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>();
        let line = [[iv(0.), iv(0.)], [iv(3.), iv(0.)]];
        assert!(!side(&xy, &line) && !side(&line, &xy));
    }
}
