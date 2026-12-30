// Written for solidcorex. Apache-2.0.
//! Walk a circular or elliptic arc through a spline chart. Several
//! trim spans often share the same polynomial wall cells.
use super::{
    Budget, Cached, Curve, Encl, I, NurbsSurface, Stop, U, V, conic, eligible, ii, patch,
    trace::{Difference, Piece, Trace, Wall, cells},
};
use scx_num::extent1d::Extent1d;
use scx_nurbs::NurbsCurve;
use std::collections::VecDeque;
pub(super) fn upper(
    w: &NurbsSurface<3>,
    edge: &Curve,
    pc: &NurbsCurve<2>,
    t: Extent1d,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let o = match edge {
        Curve::Circle(c) => c.frame().origin(),
        Curve::Ellipse(e) => e.frame().origin(),
        _ => return None,
    }
    .to_array();
    if !eligible(w) || pc.degree() > 3 {
        return None;
    }
    let span = Trace {
        w: Wall::Spline(w),
        pc,
        o,
        limit,
    };
    span.prepare(t, budget, stop)?;
    let knots = pc.knots();
    let mut at = t.min();
    let mut max = 0f64;
    let mut cache: VecDeque<Cached> = VecDeque::new();
    while at < t.max() {
        let i = knots.partition_point(|&x| x <= at).checked_sub(1)?;
        let hi = t.max().min(*knots.get(i + 1)?);
        let m = at.midpoint(hi);
        if !(at < m && m < hi) {
            return None;
        }
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let piece = Piece {
            m,
            h: ii((I::new(at, hi) - ii(m)).mag()),
        };
        let path = piece.expand(knots, i, pc.degree(), |j| Some(pc.points().get(j)?.map(ii)))?;
        let row = pc.points().get(i - pc.degree()..=i)?;
        let extent = |q: Encl, k: usize| {
            let hull = row
                .iter()
                .map(|p| ii(if k == 0 { p[0] } else { p[1] }))
                .reduce(I::hull)?;
            q.range().meet(hull)
        };
        let xs = cells(w, U, extent(path[0], 0)?, true)?;
        let ys = cells(w, V, extent(path[1], 1)?, true)?;
        if xs.len() * ys.len() > 32 {
            return None;
        }
        let rail = conic::expansion(edge, o, m, piece.h)?;
        for (r, u) in xs {
            for &(s, v) in &ys {
                stop.check().ok()?;
                let cell = if let Some(c) = cache.iter().find(|c| c.i == r && c.j == s) {
                    c
                } else {
                    budget
                        .charge(((w.degree(U) + 1) * (w.degree(V) + 1)) as u64)
                        .ok()?;
                    if cache.len() == 4 {
                        cache.pop_front();
                    }
                    cache.push_back(patch(w, o, r, s)?);
                    cache.back()?
                };
                let (d, wt) = cell.conic_delta(path, &rail)?;
                let delta = Difference {
                    d,
                    wt,
                    path,
                    cell: [u, v],
                    limit,
                };
                max = max.max(delta.bound(I::new(-1., 1.), 5, budget, stop)?);
            }
        }
        at = hi;
    }
    Some(max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    #[test]
    fn conic_crosses_a_wall_knot_inside_a_trim_span() {
        let end = 0.01;
        let t = Extent1d::new(0., end).unwrap();
        let frame =
            Frame::new(Point3::new(630_000., -220_500., 693_000.), Vec3::Z, Vec3::X).unwrap();
        let r = Length::from_mm(1.);
        let circle = Curve::Circle(scx_curve::Circle::new(frame, r, Sense::Forward).unwrap());
        let ellipse = Curve::Ellipse(
            scx_curve::Ellipse::new(frame, Length::from_mm(2.), r, Sense::Reversed).unwrap(),
        );
        for (edge, a) in [(circle, 1.), (ellipse, 2.)] {
            let row = |s: f64| {
                let p = edge.point(0.) + (edge.point(end) - edge.point(0.)) * s;
                [p.to_array(), (p + Vec3::Z).to_array()]
            };
            let u = KnotVector::new(1, vec![0., 0., 0.625, 1., 1.]).unwrap();
            let k = |b| KnotVector::new(1, vec![0., 0., b, b]).unwrap();
            let net = Net::new(3, 2, [row(0.), row(0.625), row(1.)].concat()).unwrap();
            let w = NurbsSurface::new(u, k(1.), net, None).unwrap();
            let uv = NurbsCurve::new(k(end), vec![[0., 0.], [1., 0.]], None)
                .unwrap()
                .insert_knot(0.25 * end, 1)
                .unwrap();
            let sag = a * (1. - scx_num::fmath::cos(end * 0.5)) * scx_num::fmath::cos(end * 0.5);
            let stop = Stop::new();
            let run = |factor, b: &mut Budget| upper(&w, &edge, &uv, t, factor * sag, b, &stop);
            let mut b = Budget::new(4096);
            assert!(run(1.05, &mut b).unwrap() >= 0.999 * sag);
            assert!(run(1.05, &mut Budget::new(b.used() - 1)).is_none());
            assert!(run(0.98, &mut Budget::unlimited()).is_none());
            stop.set();
            assert!(run(1.05, &mut Budget::unlimited()).is_none());
        }
    }

    #[test]
    fn an_open_end_continues_its_polynomial_and_uses_the_same_patch() {
        let frame = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let circle = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(1.), Sense::Forward).unwrap(),
        );
        let t = Extent1d::new(0., 0.001).unwrap();
        let row = |x| {
            let p = circle.point(x) + Vec3::Z * 0.5;
            [p.to_array(), (p + Vec3::Z).to_array()]
        };
        let k = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let net = Net::new(2, 2, [row(t.min()), row(t.max())].concat()).unwrap();
        let w = NurbsSurface::new(k.clone(), k, net, None).unwrap();
        let knots = KnotVector::new(1, vec![0., 0., 0.00025, 0.00075, t.max(), t.max()]).unwrap();
        for shift in [0., 1e-4] {
            let uv = NurbsCurve::new(
                knots.clone(),
                vec![[0., -0.5], [0.25, -0.5 + shift], [0.75, -0.5], [1., -0.5]],
                None,
            )
            .unwrap();
            let bound = upper(
                &w,
                &circle,
                &uv,
                t,
                1e-6,
                &mut Budget::new(1024),
                &Stop::new(),
            );
            assert_eq!(bound.is_some(), shift == 0.);
        }
    }
}
