// Written for solidcorex. Apache-2.0.
//! Walk a polynomial trim and a rational edge on the union of their knots.
use super::{
    Budget, D, Stop, ii,
    trace::{Trace, Wall},
};
use scx_num::extent1d::Extent1d;
use scx_nurbs::NurbsCurve;

pub(super) fn upper(
    w: Wall<'_>,
    c: &NurbsCurve<3>,
    pc: &NurbsCurve<2>,
    t: Extent1d,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let p = c.degree();
    if !(1..=D).contains(&p)
        || !c.knot_vector().is_clamped()
        || c.knots().len() > 4096
        || t.min() < c.domain().min()
        || t.max() > c.domain().max()
    {
        return None;
    }
    // Reserve the angular expansion for corresponding Bezier pieces.
    // In particular a polyline fitted to a single arc is cheaper to
    // check directly. Reject mismatched counts before spending work.
    let q = pc.degree();
    if matches!(w, Wall::Round(_))
        && (q == 0
            || !(c.points().len() - 1).is_multiple_of(p)
            || !(pc.points().len() - 1).is_multiple_of(q)
            || (c.points().len() - 1) / p != (pc.points().len() - 1) / q)
    {
        return None;
    }
    let o = *c.points().first()?;
    let span = Trace { w, pc, o, limit };
    span.prepare(t, budget, stop)?;
    stop.check().ok()?;
    budget.charge(c.knots().len() as u64).ok()?;
    c.knot_vector().check_continuous().ok()?;
    let k = c.knots();
    let l = pc.knots();
    if matches!(w, Wall::Round(_)) {
        let blocks = k
            .get(1..k.len() - 1)?
            .chunks_exact(p)
            .zip(l.get(1..l.len() - 1)?.chunks_exact(q));
        for (x, y) in blocks {
            stop.check().ok()?;
            let a = *x.first()?;
            if !x.iter().chain(y).all(|&b| a == b) {
                return None;
            }
        }
    }
    let mut at = t.min();
    let mut max = 0f64;
    while at < t.max() {
        let i = l.partition_point(|&x| x <= at).checked_sub(1)?;
        let j = k.partition_point(|&x| x <= at).checked_sub(1)?;
        let hi = t.max().min(*l.get(i + 1)?).min(*k.get(j + 1)?);
        if hi <= at {
            return None;
        }
        let error = span.check(i, (at, hi), budget, stop, 10, &|piece| {
            piece.expand(k, j, p, |r| {
                let wt = ii(match c.weights() {
                    Some(w) => *w.get(r)?,
                    None => 1.,
                });
                let pt = c.points().get(r)?;
                let stored = c.weighted_points().unwrap_or_else(|| c.points()).get(r)?;
                let mut h = [wt; 4];
                for (((dst, a), b), origin) in h.iter_mut().zip(stored).zip(pt).zip(o) {
                    *dst = (ii(*a) - wt * ii(origin)).hull(wt * (ii(*b) - ii(origin)));
                }
                Some(h)
            })
        })?;
        max = max.max(error);
        at = hi;
    }
    Some(max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    #[test]
    fn trace_touches_or_passes_a_crease() {
        let u = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let grid = Net::new(
            3,
            2,
            vec![
                [0., 0., 0.],
                [0., 1., 0.],
                [0.5, 0., 0.],
                [0.5, 1., 0.],
                [1., 0., 0.5],
                [1., 1., 0.5],
            ],
        )
        .unwrap();
        let w = NurbsSurface::new(u, v, grid, None).unwrap();
        let k = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let t = Extent1d::new(0., 1.).unwrap();
        for (end, dz, expected) in [(0.5, 0., true), (0.5, 1e-4, false), (0.55, 0., false)] {
            let uv = NurbsCurve::new(k.clone(), vec![[0., 0.], [0.25, 1.], [end, 0.]], None)
                .unwrap()
                .insert_knot(0.25, 1)
                .unwrap();
            let c = NurbsCurve::new(
                k.clone(),
                vec![[0., 0., 0.], [0.25, 1., dz], [end, 0., 0.]],
                Some(vec![2.; 3]),
            )
            .unwrap()
            .insert_knot(0.75, 1)
            .unwrap();
            let stop = Stop::new();
            let check = |b: &mut Budget| upper(Wall::Spline(&w), &c, &uv, t, 1e-8, b, &stop);
            let mut work = Budget::new(4096);
            assert_eq!(check(&mut work).is_some(), expected);
            if expected {
                assert!(check(&mut Budget::new(work.used() - 1)).is_none());
                stop.set();
                assert!(check(&mut Budget::unlimited()).is_none());
            }
        }
    }
}
