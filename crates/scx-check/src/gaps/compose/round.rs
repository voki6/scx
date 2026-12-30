// Written for solidcorex. Apache-2.0.
//! Evaluate the native rational angular charts in the trim's local
//! variable, including every arc formula met by its range.
use super::{Budget, Encl as E, I, N, Stop, Surface, ii, trace::Hom};
use scx_curve::arcs::Arcs;
use scx_num::{ring::Ring, vector2d::Point2, vector3d::Vec3};
use scx_nurbs::Approach;
impl Ring for E {
    fn lift(d: f64) -> Self {
        Self::const_i(ii(d))
    }
}
impl std::ops::Div for E {
    type Output = Self;
    fn div(self, r: Self) -> Self {
        quotient(self, r).unwrap_or_else(|| Self::const_i(I::whole()))
    }
}

fn quotient(a: E, b: E) -> Option<E> {
    let d = b.range();
    if !d.is_finite() || d.lo <= 0. {
        return None;
    }
    // The series is only a prediction. Bound the exact correction
    // (a-b*q)/b for every parameter, including all discarded terms.
    let mut q = E::lift(0.);
    for i in 0..N {
        let mut x = a.0.get(i)?.mid();
        for j in 0..i {
            x -= q.0.get(j)?.mid() * b.0.get(i - j)?.mid();
        }
        let v = x / b.0[0].mid();
        if !v.is_finite() {
            return None;
        }
        *q.0.get_mut(i)? = ii(v);
    }
    let correction = (a - b * q).range() / d;
    if !correction.is_finite() {
        return None;
    }
    Some(q + E::const_i(correction))
}

// The short range meets at most two adjacent pieces. Restrict its
// absolute scale so rounding the breaks cannot remove that separation.
fn directions(t: I, arcs: Arcs) -> Option<([f64; 2], usize)> {
    let span = arcs.span();
    if !(t.is_finite()
        && span.is_normal()
        && t.mag() / span < 1e12
        && (ii(t.hi) - ii(t.lo)).hi < span * 0.5)
    {
        return None;
    }
    let n = if arcs.piece(t.lo, Approach::Above) == arcs.piece(t.hi, Approach::Above) {
        1
    } else {
        2
    };
    Some(([t.lo, t.hi], n))
}

pub(super) fn bound(
    s: &Surface,
    [u, v]: [E; 2],
    region: [I; 2],
    o: [f64; 3],
    edge: &Hom,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let turn = Arcs::turn(1.);
    let (a, na) = directions(
        region[0],
        if let Surface::Cylinder(c) = s {
            c.arcs()
        } else {
            turn
        },
    )?;
    let (b, nb) = match s {
        Surface::Torus(_) => directions(region[1], turn)?,
        Surface::Sphere(_) => directions(region[1], Arcs::half())?,
        _ => ([region[1].mid(); 2], 1),
    };
    let den = edge[3].range();
    if !den.is_finite() || den.lo <= 0. {
        return None;
    }
    let mut max = 0f64;
    for x in a.into_iter().take(na) {
        for y in b.into_iter().take(nb) {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            let near = Point2::new(x, y);
            let pt = match s {
                Surface::Cylinder(c) => c.eval(u, v, near),
                Surface::Cone(c) => c.eval(u, v, near),
                Surface::Torus(c) => c.eval(u, v, near),
                Surface::Sphere(c) => c.eval(u, v, near),
                _ => return None,
            };
            let mut delta = [ii(0.); 3];
            for (((dst, a), origin), e) in delta.iter_mut().zip([pt.x, pt.y, pt.z]).zip(o).zip(edge)
            {
                *dst = ((a - E::lift(origin)) * edge[3] - *e).range();
                if !dst.is_finite() {
                    return None;
                }
            }
            let h = Vec3::from_array(delta).norm() / den;
            if !h.is_finite() || h.hi > limit {
                return None;
            }
            max = max.max(h.hi);
        }
    }
    Some(max)
}

#[cfg(test)]
mod tests {
    use super::super::{join, trace::Wall};
    use super::*;
    use scx_num::{
        extent1d::Extent1d,
        frame::{Frame, Sense},
        units::Length,
        vector3d::Point3,
    };
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cone, Cylinder, Sphere, Torus};
    #[test]
    fn crossing_angular_knots_preserves_the_middle() {
        let frame = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let r = Length::from_mm(1.);
        let sense = Sense::Reversed;
        let c = Cylinder::new(frame, r, sense).unwrap();
        let cases = [
            (Surface::Cylinder(c), c.arcs().span()),
            (
                Surface::Cone(Cone::new(frame, r, 0.2, sense).unwrap()),
                0.25,
            ),
            (Surface::Sphere(Sphere::new(frame, r, sense).unwrap()), 0.25),
            (
                Surface::Torus(Torus::new(frame, Length::from_mm(3.), r, sense).unwrap()),
                0.25,
            ),
        ];
        let interval = Extent1d::new(0., 1.).unwrap();
        for (surface, u) in cases {
            let a = Point2::new(u - 1e-5, 0.5 - 1e-5);
            let b = Point2::new(u + 1e-5, 0.5 + 1e-5);
            let uv = NurbsCurve::new(
                KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
                vec![a.to_array(), b.to_array()],
                None,
            )
            .unwrap();
            let p = surface.point(a);
            let q = surface.point(b);
            for (dz, expected) in [(0., true), (1e-4, false)] {
                let m = p + (q - p) * 0.5 + Vec3::Z * dz;
                let xyz = NurbsCurve::new(
                    KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                    vec![p.to_array(), m.to_array(), q.to_array()],
                    None,
                )
                .unwrap();
                let stop = Stop::new();
                let check = |b: &mut Budget| {
                    join::upper(Wall::Round(&surface), &xyz, &uv, interval, 1e-7, b, &stop)
                };
                let mut work = Budget::new(4096);
                assert_eq!(check(&mut work).is_some(), expected);
                if expected {
                    assert!(check(&mut Budget::new(work.used() - 1)).is_none());
                    let split = uv.insert_knot(0.25, 1).unwrap();
                    let mut spare = Budget::new(4096);
                    assert!(
                        join::upper(
                            Wall::Round(&surface),
                            &xyz,
                            &split,
                            interval,
                            1e-7,
                            &mut spare,
                            &stop
                        )
                        .is_none()
                    );
                    assert_eq!(spare.used(), 0);
                    stop.set();
                    assert!(check(&mut Budget::unlimited()).is_none());
                }
            }
        }
    }
}
