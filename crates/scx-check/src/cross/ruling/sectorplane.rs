// Written for solidcorex. Apache-2.0.
//! A trimmed cylinder and a patch on the far side of the axis.
//! Any direction is a candidate. Only strict separation of interval
//! projections is used as evidence.
use super::controls::{X, iv, relative, vec};
use scx_brep::Face;
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    interval::Ivl as I,
};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::{Cylinder, Surface};
fn support(c: &Cylinder, b: Extent2d) -> Option<(X, f64)> {
    let (lo, hi) = (b.x_min(), b.x_max());
    let arcs = c.arcs();
    if !(lo < hi && hi - lo < 3. * arcs.span()) {
        return None;
    }
    // Only propose a separating direction. The cap, actual frame
    // coordinates and nonorthogonality of its stored axes are all
    // included below, including the axial term for a mirrored frame.
    let frame = c.frame();
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|p| p.as_vec().map(iv));
    let mid = lo.midpoint(hi);
    let (a, t) = arcs.cos_sin(mid, arcs.piece(mid, Approach::Above));
    let n = (x * iv(a) + y * iv(t)).map(|q| iv(q.mid()));
    let (nx, ny, nz) = (x.dot(n), y.dot(n), z.dot(n));
    let h = I::new(b.y_min(), b.y_max()) * nz * iv(c.sense().sign());
    let f = |v, p| {
        let (a, t) = arcs.cos_sin(v, p);
        (a * nx + t * ny) * iv(c.radius().mm()) + h
    };
    let mut q =
        f(iv(lo), arcs.piece(lo, Approach::Below)).hull(f(iv(hi), arcs.piece(hi, Approach::Above)));
    let mut a = lo;
    for t in arcs.breaks(lo, hi)?.into_iter().chain([hi]) {
        let piece = arcs.piece(a, Approach::Above);
        if !a.is_finite() || a >= t || !t.is_finite() || piece != arcs.piece(t, Approach::Below) {
            return None;
        }
        q = q.hull(f(I::new(a, t), piece));
        a = t;
    }
    q.is_finite().then_some((n, q.lo))
}
pub(super) fn prove(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (Surface::Cylinder(c), Surface::Nurbs(g)) = (w.surface(), f.surface()) else {
        return None;
    };
    if !std::ptr::eq(g.as_ref(), g.formula()) || [U, V].iter().any(|&a| g.period(a).is_some()) {
        return None;
    }
    for face in [w, f] {
        super::trims_read(
            face.uses().map(scx_brep::Use::geom),
            &mut super::paid(budget, stop),
        )?;
        if face.record().is_bounded_region() != Some(true) {
            return None;
        }
    }
    let b = f.uv_whole()?;
    if g.domain().intersect(b)? != b {
        return None;
    }
    // All nonzero basis terms are nonnegative on the domain.
    // Positive weights preserve the hull of the dehomogenized
    // controls, independently of degree and knot spacing.
    let rational = match (g.weights(), g.weighted_points()) {
        (None, None) => None,
        (Some(w), Some(p)) => Some((w.points(), p.points())),
        _ => return None,
    };
    separate(
        c,
        w.uv_whole()?,
        g.points().points(),
        rational,
        allowed,
        budget,
        stop,
    )
}
fn separate(
    c: &Cylinder,
    b: Extent2d,
    poles: &[[f64; 3]],
    rational: Option<(&[f64], &[[f64; 3]])>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if poles.is_empty() || !allowed.is_finite() || allowed < 0. {
        return None;
    }
    let (n, lo) = support(c, b)?;
    let bound = iv(lo) - iv(allowed) * n.norm();
    if !bound.is_finite() {
        return None;
    }
    let origin = c.frame().origin().to_vec().map(iv);
    if let Some((weights, weighted)) = rational {
        if weights.len() != poles.len() || weighted.len() != poles.len() {
            return None;
        }
        // Verify both stored representations. Scaling the comparison
        // by a strictly positive weight avoids division. Evaluate
        // H - w*origin before rounding the product, since a translation
        // may otherwise swamp the useful separating clearance.
        for (i, p) in poles.chunks(32).enumerate() {
            budget.charge(p.len() as u64).ok()?;
            stop.check().ok()?;
            for (j, &q) in p.iter().enumerate() {
                let k = i * 32 + j;
                let v = *weights.get(k)?;
                if !(v.is_finite() && v > 0.) {
                    return None;
                }
                let a = relative(*weighted.get(k)?, origin, iv(v)).dot(n);
                let b = bound * iv(v);
                let d = (vec(q) - origin).dot(n);
                if !(a.is_finite()
                    && b.is_finite()
                    && d.is_finite()
                    && a.hi < b.lo
                    && d.hi < bound.lo)
                {
                    return None;
                }
            }
        }
        return Some(());
    }
    for p in poles.chunks(32) {
        budget.charge(p.len() as u64).ok()?;
        stop.check().ok()?;
        for &q in p {
            let d = (vec(q) - origin).dot(n);
            if !d.is_finite() || !d.hi.is_finite() || d.hi >= bound.lo || !bound.lo.is_finite() {
                return None;
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::{
        frame::{Frame, Sense},
        units::Length,
        vector2d::Point2,
        vector3d::{Point3, Vec3},
    };
    #[test]
    fn projections_include_both_sides_of_every_break() {
        for origin in [Point3::ORIGIN, Point3::new(630000., -220500., 693000.)] {
            let frame = Frame::new(origin, Vec3::new(1., -3., 5.), Vec3::new(4., 1., 0.)).unwrap();
            for sense in [Sense::Forward, Sense::Reversed] {
                let c = Cylinder::new(frame, Length::from_mm(5.), sense).unwrap();
                let span = c.arcs().span();
                for a in [-2., -1.25, 0., 0.9, 1., 2., 3.45] {
                    let (lo, hi) = (span * a, span * (a + 2.));
                    let b = Extent2d::from_bounds(lo, -23., hi, 42.).unwrap();
                    let stop = Stop::new();
                    for i in 0..=32 {
                        let p = c.point(Point2::new(
                            lo + (hi - lo) * (f64::from(i) / 32.),
                            -23. + 65. * (f64::from(i) / 32.),
                        ));
                        assert!(
                            separate(
                                &c,
                                b,
                                &[p.to_array()],
                                None,
                                1e-5,
                                &mut Budget::unlimited(),
                                &stop
                            )
                            .is_none()
                        );
                    }
                    if a != 0. {
                        continue;
                    }
                    let points = |t: f64| [(origin - frame.y().as_vec() * t).to_array()];
                    for (t, ok) in [(-0.2, false), (0., false), (5e-6, false), (2e-5, true)] {
                        assert_eq!(
                            separate(
                                &c,
                                b,
                                &points(t),
                                None,
                                1e-5,
                                &mut Budget::unlimited(),
                                &stop
                            )
                            .is_some(),
                            ok
                        );
                    }
                    assert!(
                        separate(&c, b, &points(1.), None, 1e-5, &mut Budget::new(0), &stop)
                            .is_none()
                    );
                    stop.set();
                    assert!(
                        separate(
                            &c,
                            b,
                            &points(1.),
                            None,
                            1e-5,
                            &mut Budget::unlimited(),
                            &stop
                        )
                        .is_none()
                    );
                }
            }
        }
    }

    #[test]
    fn rational_hull_must_clear_the_actual_trim_in_both_representations() {
        for origin in [Point3::ORIGIN, Point3::new(630000., -220500., 693000.)] {
            let frame = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
            let c = Cylinder::new(frame, Length::from_mm(5.), Sense::Forward).unwrap();
            let bounds = Extent2d::from_bounds(0., -23., 2. * c.arcs().span(), 42.).unwrap();
            let stop = Stop::new();
            let at = |t: f64| (origin - frame.y().as_vec() * t).to_array();
            let test = |control: f64, weighted: f64, w: f64, work: &mut Budget| {
                let points = [at(1.), at(control), at(0.1)];
                let lifted = [
                    at(1.).map(|x| x * 0.5),
                    at(weighted).map(|x| x * w),
                    at(0.1).map(|x| x * 1.25),
                ];
                separate(
                    &c,
                    bounds,
                    &points,
                    Some((&[0.5, w, 1.25], &lifted)),
                    1e-5,
                    work,
                    &stop,
                )
                .is_some()
            };
            let mut work = Budget::unlimited();
            for w in [0.0625, 0.7, 1., 2., 32.] {
                assert!(test(2e-5, 2e-5, w, &mut work));
                for t in [-2., 0., 5e-6] {
                    assert!(!test(t, 2e-5, w, &mut work));
                    assert!(!test(2e-5, t, w, &mut work));
                }
            }
            for w in [-1., 0., f64::INFINITY, f64::NAN] {
                assert!(!test(1., 1., w, &mut work));
            }
            assert!(!test(1., 1., 0.7, &mut Budget::new(0)));
            stop.set();
            assert!(!test(1., 1., 0.7, &mut work));
        }
    }
}
