// Written for solidcorex. Apache-2.0.
//! A polynomial chart curve and a circular or elliptic edge share the
//! same parameter t. Keep that correlation until the final subtraction.
use super::{
    Cached, Curve, Curve2, D, Encl, I, N, NurbsSurface, Surface, U, V, basis, eligible, ii, patch,
};
use scx_num::{budget::Budget, vector3d::Vec3};
use scx_nurbs_surface::ParamAxis;

// Leave extensions beyond the knots to the general measurement.
// At an internal knot either incident formula is valid by continuity.
// Across an open periodic cut no such conclusion is valid.
pub(super) fn cell(w: &NurbsSurface<3>, axis: ParamAxis, r: I) -> Option<usize> {
    let k = w.knot_vector(axis);
    let (a, b) = k.ends();
    if !r.is_finite()
        || r.lo < a
        || r.hi > b
        || (w.period(axis).is_some()
            && (!w.period_meets_knots(axis) || (w.steps_at_cut(axis) && (r.lo <= a || r.hi >= b))))
    {
        return None;
    }
    let i = k
        .knots()
        .partition_point(|&x| x <= r.lo)
        .saturating_sub(1)
        .clamp(k.degree(), k.knots().len() - k.degree() - 2);
    let end = *k.knots().get(i + 1)?;
    (r.hi <= end || end == b).then_some(i)
}
pub(super) fn expansion(edge: &Curve, origin: [f64; 3], m: f64, h: I) -> Option<[Encl; 3]> {
    let mut inv = [ii(1.); N];
    let mut term = ii(1.);
    for (j, v) in inv.iter_mut().enumerate().skip(1) {
        term = term * h / ii(j as f64);
        *v = term;
    }
    // For X(t) = C(t)-O on an ellipse, X''=-X. Bound the Taylor
    // remainder by (|X(m)|+|X'(m)|) h^N / N! on both half intervals.
    let j = edge.enclose_derivs_over::<1>(ii(m));
    let p = j.point.to_array();
    let t = j.d[0].to_array();
    let mut image = [Encl::const_i(ii(0.)); 3];
    for (((d, position), origin), y) in image.iter_mut().zip(p).zip(origin).zip(t) {
        let x = position - ii(origin);
        let mut cycle = [x, y, -x, -y, x, y, -x, -y];
        for (c, i) in cycle.iter_mut().zip(inv) {
            *c = *c * i;
        }
        let mut z = Encl::coeff(cycle);
        let rem = (ii(x.mag()) + ii(y.mag())) * inv[D] * h / ii(N as f64);
        if !rem.is_finite() {
            return None;
        }
        z.0[0] = z.0[0] + I::new(-rem.hi, rem.hi);
        *d = z;
    }
    Some(image)
}
fn verify(
    wall: &NurbsSurface<3>,
    pc: &Curve2,
    edge: &Curve,
    origin: [f64; 3],
    i: usize,
    span: (f64, f64),
    limit: f64,
    budget: &mut Budget,
    last: &mut Option<Cached>,
    depth: usize,
) -> Option<f64> {
    let (a, b) = span;
    let m = a.midpoint(b);
    if !(a < m && m < b) {
        return None;
    }
    budget.charge(1).ok()?;
    let Curve2::Nurbs(p) = pc else { return None };
    let row = p.points().get(i - p.degree()..=i)?;
    let span_hull = |j: usize| {
        row.iter()
            .copied()
            .map(|t| ii(if j == 0 { t[0] } else { t[1] }))
            .reduce(I::hull)
    };
    let u = cell(wall, U, span_hull(0)?)?;
    let v = cell(wall, V, span_hull(1)?)?;
    if last.as_ref().is_none_or(|c| c.i != u || c.j != v) {
        *last = Some(patch(wall, origin, u, v)?);
    }
    let c = last.as_ref()?;
    let d = p.degree();
    let f = basis(p.knots(), i, m, d)?;
    let h = ii((I::new(a, b) - ii(m)).mag());
    let mut pow = [ii(1.); N];
    let mut hpow = ii(1.);
    for u in &mut pow {
        *u = hpow;
        hpow = hpow * h;
    }
    let coordinate = |k: usize, x: f64| {
        let mut t = [ii(0.); N];
        for (basis, point) in f.iter().zip(row) {
            let q = ii(if k == 0 { point[0] } else { point[1] }) - ii(x);
            for (z, l) in t.iter_mut().zip(basis).take(d + 1) {
                *z = *z + *l * q;
            }
        }
        for (z, power) in t.iter_mut().zip(pow).take(d + 1) {
            *z = *z * power;
        }
        Encl::coeff(t)
    };
    let w = c.homogeneous(coordinate(0, c.x), coordinate(1, c.y));
    let den = w[3].range();
    if den.lo > 0. && den.is_finite() {
        let image = expansion(edge, origin, m, h)?;
        let mut delta = [ii(0.); 3];
        for ((d, coord), z) in delta.iter_mut().zip(w).zip(image) {
            *d = (coord - w[3] * z).range();
        }
        let bound = (Vec3::from_array(delta).norm() / den).hi;
        if bound.is_finite() && bound < limit {
            return Some(bound);
        }
    }
    if depth == 0 {
        return None;
    }
    let left = verify(
        wall,
        pc,
        edge,
        origin,
        i,
        (a, m),
        limit,
        budget,
        last,
        depth - 1,
    )?;
    let right = verify(
        wall,
        pc,
        edge,
        origin,
        i,
        (m, b),
        limit,
        budget,
        last,
        depth - 1,
    )?;
    Some(left.max(right))
}
/// Prove an upper bound strictly below `limit` at the same parameter
/// throughout `(a, b)`, endpoints included. Restrict work to short
/// traces and bounded subdivision, charging even unsuccessful pieces.
pub(crate) fn upper(
    surface: &Surface,
    pc: &Curve2,
    edge: &Curve,
    (a, b): (f64, f64),
    limit: f64,
    budget: &mut Budget,
) -> Option<f64> {
    let o = match edge {
        Curve::Circle(c) => c.frame().origin(),
        Curve::Ellipse(e) => e.frame().origin(),
        _ => return None,
    };
    let (Surface::Nurbs(w), Curve2::Nurbs(p)) = (surface, pc) else {
        return None;
    };
    if !(a < b
        && a >= p.domain().min()
        && b <= p.domain().max()
        && limit.is_finite()
        && limit > 0.
        && eligible(w)
        && p.weights().is_none()
        && p.knot_vector().is_clamped())
        || !(1..=D).contains(&p.degree())
        || p.points().len() > 256
    {
        return None;
    }
    p.knot_vector().check_continuous().ok()?;
    // NurbsSurface construction has already checked interior continuity.
    // Leave unclamped boundary conventions to the general measurement.
    if !w.knot_vector(U).is_clamped() || !w.knot_vector(V).is_clamped() {
        return None;
    }
    let mut last = None;
    let mut max: f64 = 0.;
    let mut at = a;
    for i in p.degree()..p.points().len() {
        let lo = a.max(*p.knots().get(i)?);
        let hi = b.min(*p.knots().get(i + 1)?);
        if lo >= hi {
            continue;
        }
        if lo != at {
            return None;
        }
        let z = verify(
            w,
            pc,
            edge,
            o.to_array(),
            i,
            (lo, hi),
            limit,
            budget,
            &mut last,
            4,
        )?;
        max = max.max(z);
        at = hi;
    }
    (at == b).then_some(max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
        vector3d::Point3,
    };
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;
    use std::sync::Arc;
    #[test]
    fn circle_chord_sagitta_and_nonuniform_middle() {
        let knots = |b| KnotVector::new(1, vec![0., 0., b, b]).unwrap();
        let end = 0.01_f64;
        let frame = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let circle = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(1.), Sense::Forward).unwrap(),
        );
        let xyz = |v: f64| {
            let p = circle.point(v);
            [p.to_array(), (p + frame.z().as_vec()).to_array()]
        };
        let net = Net::new(2, 2, [xyz(0.), xyz(end)].concat()).unwrap();
        let n = NurbsSurface::new(knots(1.), knots(1.), net, None).unwrap();
        let c = NurbsCurve::new(knots(end), vec![[0., 0.], [1., 0.]], None).unwrap();
        let wall = Surface::Nurbs(Arc::new(n));
        let p = Curve2::Nurbs(Arc::new(c));
        let test = |eps, b: &mut Budget| upper(&wall, &p, &circle, (0., end), eps, b);
        let sag = 1. - scx_num::fmath::cos(0.5 * end);
        let high = test(1.02 * sag, &mut Budget::unlimited()).unwrap();
        assert!(high >= sag);
        assert!(test(0.99 * sag, &mut Budget::unlimited()).is_none());
        assert!(test(1., &mut Budget::new(0)).is_none());
        let c = NurbsCurve::new(
            KnotVector::new(1, vec![0., 0., 0.31 * end, end, end]).unwrap(),
            vec![[0., 0.], [0.31, 0.001], [1., 0.]],
            None,
        )
        .unwrap();
        assert!(
            upper(
                &wall,
                &Curve2::Nurbs(Arc::new(c)),
                &circle,
                (0., end),
                1e-4,
                &mut Budget::unlimited()
            )
            .is_none()
        );
    }
    #[test]
    fn ellipse_chord_on_a_rational_wall_keeps_the_middle_and_both_endpoints() {
        let end = 0.01_f64;
        let knots = |b| KnotVector::new(1, vec![0., 0., b, b]).unwrap();
        for o in [
            Point3::new(0., 0., 0.),
            Point3::new(-900_000., 100_000., 327_000.),
        ] {
            let frame = Frame::new(o, Vec3::new(3., 1., -2.), Vec3::new(0., 1., 1.)).unwrap();
            for sense in [Sense::Forward, Sense::Reversed] {
                let edge = Curve::Ellipse(
                    scx_curve::Ellipse::new(frame, Length::from_mm(4.), Length::from_mm(1.), sense)
                        .unwrap(),
                );
                let pair = |t| {
                    let p = edge.point(t);
                    [p.to_array(), (p + frame.z().as_vec()).to_array()]
                };
                for scale in [0.25, 1., 4.] {
                    let net = Net::new(2, 2, [pair(0.), pair(end)].concat()).unwrap();
                    let weights =
                        Net::new(2, 2, vec![scale, 2. * scale, scale, 3. * scale]).unwrap();
                    let wall = Surface::Nurbs(Arc::new(
                        NurbsSurface::new(knots(1.), knots(1.), net, Some(weights)).unwrap(),
                    ));
                    let pcurve = |weights| {
                        Curve2::Nurbs(Arc::new(
                            NurbsCurve::new(knots(end), vec![[0., 0.], [1., 0.]], weights).unwrap(),
                        ))
                    };
                    let run = |p: &Curve2, span, limit| {
                        upper(&wall, p, &edge, span, limit, &mut Budget::unlimited())
                    };
                    let p = pcurve(None);
                    let sag =
                        4. * (1. - scx_num::fmath::cos(end / 2.)) * scx_num::fmath::cos(end / 2.);
                    let got = run(&p, (0., end), 1.02 * sag).unwrap();
                    assert!(got >= sag - 1e-9);
                    assert!(run(&p, (0., end), 0.99 * sag).is_none());
                    assert!(run(&p, (0., end * 0.1), 0.5 * sag).is_some());
                    assert!(run(&p, (0., end * 1.1), 1.).is_none());
                    assert!(run(&pcurve(Some(vec![2., 1.])), (0., end), 1.).is_none());
                }
            }
        }
    }
    #[test]
    fn a_trace_at_the_periodic_cut_needs_an_exact_closure() {
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let u = KnotVector::new(1, vec![0., 0., 1., 2., 3., 4., 4.]).unwrap();
        let end = 0.01;
        let k = KnotVector::new(1, vec![0., 0., end, end]).unwrap();
        for gap in [0., 1e-10] {
            let poles = [[0., 0.], [1., 0.], [1., 1.], [0., 1.], [0., gap]]
                .into_iter()
                .flat_map(|[x, y]| [[x, y, 0.], [x, y, 1.]])
                .collect();
            let net = Net::new(5, 2, poles).unwrap();
            let n = NurbsSurface::new(u.clone(), v.clone(), net, None)
                .unwrap()
                .with_period(U)
                .unwrap();
            assert_eq!(n.steps_at_cut(U), gap != 0.);
            let wall = Surface::Nurbs(Arc::new(n));
            for (origin, x, from, to) in [
                (Point3::new(0., 1., 0.), -Vec3::Y, 0., end),
                (Point3::new(1., end, 0.), -Vec3::X, 4. - end, 4.),
            ] {
                let frame = Frame::new(origin, Vec3::Z, x).unwrap();
                let edge = Curve::Circle(
                    scx_curve::Circle::new(frame, Length::from_mm(1.), Sense::Forward).unwrap(),
                );
                let pc = Curve2::Nurbs(Arc::new(
                    NurbsCurve::new(k.clone(), vec![[from, 0.], [to, 0.]], None).unwrap(),
                ));
                let got = upper(&wall, &pc, &edge, (0., end), 1e-4, &mut Budget::unlimited());
                assert_eq!(got.is_some(), gap == 0.);
            }
        }
    }

    #[test]
    fn overflowing_polynomial_degree_keeps_every_product() {
        let mut a = [ii(0.); N];
        a[D] = ii(2.);
        let p = Encl::coeff(a);
        let r = (p * p * p - p).range();
        assert!(r.lo <= -6. && r.hi >= 6.);
    }
}
