// Written for solidcorex. Apache-2.0.
//! Partial normal of a polynomial tensor surface on a clamped boundary.
//! The varying coordinate must be the parameter of the spatial edge
//! itself, with the same control row and knots. The other derivative,
//! up to a known positive scale, is the adjacent row minus the boundary.
//! C1 along the row includes both one-sided limits at interior trim ends.
//! Used for an angular sign certificate, never for a length comparison.
use super::{Curve, Curve2, Edgewise, Ivl, Leaves, Leg, Pair, Surface, Vec3, leg_normal};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{
    NurbsSurface,
    ParamAxis::{self, U, V},
};
type X = Vec3<Ivl>;

struct Along<'a> {
    net: &'a NurbsSurface<3>,
    edge: &'a NurbsCurve<3>,
    axis: ParamAxis,
    adjacent: usize,
    sign: f64,
}

impl<'a> Along<'a> {
    fn new(surface: &'a Surface, pc: &Curve2, edge: &'a NurbsCurve<3>) -> Option<Self> {
        let (Surface::Nurbs(n), Curve2::Line(line)) = (surface, pc) else {
            return None;
        };
        let d = edge.degree();
        if edge.is_rational()
            || n.weights().is_some()
            || !std::ptr::eq(n.as_ref(), n.formula())
            || d < 2
            || n.period(U).is_some()
            || n.period(V).is_some()
            || !n.knot_vector(U).is_clamped()
            || !n.knot_vector(V).is_clamped()
        {
            return None;
        }
        let h = n.domain();
        let p = n.points();
        let dir = line.direction();
        let o = line.origin();
        let (axis, transverse, at, lo, hi, nrow, sign) = if dir.x == 0. && dir.y == 1. && o.y == 0.
        {
            (V, U, o.x, h.x_min(), h.x_max(), p.nrows(), 1.)
        } else if dir.x == 1. && dir.y == 0. && o.x == 0. {
            (U, V, o.y, h.y_min(), h.y_max(), p.ncols(), -1.)
        } else {
            return None;
        };
        if n.degree(transverse) == 0 || n.degree(axis) != d || n.knots(axis) != edge.knots() {
            return None;
        }
        let (selected, adjacent, sign) = if at == lo {
            (0, 1, sign)
        } else if at == hi {
            (nrow.checked_sub(1)?, nrow.checked_sub(2)?, -sign)
        } else {
            return None;
        };
        let matching = if axis == V {
            p.row(selected)? == edge.points()
        } else {
            p.column(selected)?.eq(edge.points())
        };
        let k = edge.knots();
        if !matching
            || !k
                .get(d..=edge.points().len())?
                .windows(d)
                .all(|s| s.first() < s.last())
        {
            return None;
        }
        Some(Self {
            net: n,
            edge,
            axis,
            adjacent,
            sign,
        })
    }
    fn normal(&self, a: f64, b: f64, t: X) -> Option<X> {
        let k = self.edge.knots();
        let i = k.partition_point(|&x| x <= a).checked_sub(1)?;
        if !(a < b && b <= *k.get(i + 1)?) {
            return None;
        }
        let mut delta: Option<X> = None;
        for j in i.checked_sub(self.edge.degree())?..=i {
            let at = if self.axis == V {
                (self.adjacent, j)
            } else {
                (j, self.adjacent)
            };
            let point = *self.net.points().get(at.0, at.1)?;
            let side = Vec3::from_array(point).map(Ivl::from)
                - Vec3::from_array(*self.edge.points().get(j)?).map(Ivl::from);
            if !side.to_array().into_iter().all(Ivl::is_finite) {
                return None;
            }
            delta = Some(delta.map_or(side, |w| {
                X::new(w.x.hull(side.x), w.y.hull(side.y), w.z.hull(side.z))
            }));
        }
        let across = delta?;
        Some(if self.sign > 0. {
            across.cross(t)
        } else {
            t.cross(across)
        })
    }
}
pub(super) struct Sides<'a>([Option<Along<'a>>; 2]);
impl<'a> Sides<'a> {
    pub(super) fn select(w: &Edgewise<'a>, pair: Pair) -> Option<Self> {
        let Curve::Nurbs(n) = w.curve else {
            return None;
        };
        if w.lo < n.domain().min() || w.hi > n.domain().max() {
            return None;
        }
        let sides = [pair.a, pair.b].map(|i| {
            let leg = w.legs.get(i)?;
            if leg.stalled {
                return None;
            }
            Along::new(leg.surface, leg.pc, n)
        });
        sides.iter().any(Option::is_some).then_some(Self(sides))
    }
    pub(super) fn parts(
        &self,
        w: &Edgewise<'a>,
        pair: Pair,
        a: f64,
        b: f64,
    ) -> Option<(Ivl, Ivl, f64)> {
        let t = w.curve.enclose_jet_over(a, b).d[0];
        let read = |leg: &Leg<'_>, along: &Option<Along<'_>>| -> Option<X> {
            let n = match along {
                Some(v) => v.normal(a, b, t)?,
                None if !leg.stalled
                    && matches!(
                        (leg.pc, leg.surface),
                        (Curve2::OnChart(_), Surface::Cylinder(_))
                    ) =>
                {
                    let p = leg.pc.enclose_boxed_over(a, b);
                    let extent = super::Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
                    leg.surface
                        .normal_over(super::one_period(leg.surface, extent))?
                }
                None => leg_normal(leg, a, b)?.vec(),
            };
            Some(n)
        };
        let la = w.legs.get(pair.a)?;
        let lb = w.legs.get(pair.b)?;
        let pa = read(la, &self.0[0])?;
        let pb = read(lb, &self.0[1])?;
        oriented_parts(t, pa, pb, [la.sense, lb.sense], pair.spread)
    }
}

/// For a true tangent T and the two oriented normals A and B the
/// signed product is also det(A,B,T) * |T|^2. The ordinary interval
/// expression treats the three copies of T as independent. Intersect
/// the two enclosures before giving up on a whole knot span. Keep
/// exactly the same margin, signs and cosine test as the main proof.
pub(super) fn oriented_parts(
    t: X,
    a: X,
    b: X,
    signs: [Ivl; 2],
    spread: f64,
) -> Option<(Ivl, Ivl, f64)> {
    let (s, c, m) = Leaves::parts_with(t, a.cross(t) * signs[0], b.cross(t) * signs[1], spread);
    if !(s.is_finite() && c.is_finite() && m.is_finite()) {
        return None;
    }
    if s.lo > m || s.hi < -m {
        return Some((s, c, m));
    }
    let det = a.cross(b).dot(t) * signs[0] * signs[1];
    let len2 = t.x.square() + t.y.square() + t.z.square();
    let same = det * len2;
    if !same.is_finite() {
        return Some((s, c, m));
    }
    Some((s.meet(same)?, c, m))
}

#[cfg(test)]
mod direction_tests {
    use super::*;
    fn exact(v: [f64; 3]) -> X {
        X::from_array(v.map(Ivl::from))
    }

    #[test]
    fn avoid_dependency_without_shrinking_the_required_margin() {
        // With T=(1,u,0), the exact signed product is ±(1+u²).
        // Treating u as independent in its two factors admits zero.
        let t = X::new(Ivl::from(1.), Ivl::new(-1., 1.), Ivl::from(0.));
        let a = exact([0., 0., 1.]);
        let b = exact([0., -1., 0.]);
        for sa in [-1., 1.] {
            for sb in [-1., 1.] {
                let signs = [sa, sb].map(Ivl::from);
                let (s, c, m) = oriented_parts(t, a, b, signs, 0.1).unwrap();
                let (old, cos, margin) =
                    Leaves::parts_with(t, a.cross(t) * signs[0], b.cross(t) * signs[1], 0.1);
                assert!(old.lo <= 0. && old.hi >= 0.);
                assert_eq!(cos, c);
                assert_eq!(margin, m);
                if sa * sb > 0. {
                    assert!(s.lo > m);
                } else {
                    assert!(s.hi < -m);
                }
                for i in -32..=32 {
                    let u = f64::from(i) / 32.;
                    let exact = sa * sb * (1. + u * u);
                    assert!(s.lo <= exact && s.hi >= exact);
                }
            }
        }
    }

    #[test]
    fn a_tie_a_stall_and_a_change_of_side_are_not_ordered() {
        let one = Ivl::from(1.);
        let zero = Ivl::from(0.);
        let both = Ivl::new(-1., 1.);
        let t = X::new(one, both, zero);
        let a = exact([0., 0., 1.]);
        for (t, b) in [
            (t, a),
            (X::new(both, both, both), exact([0., -1., 0.])),
            (t, exact([1., 0., 0.])),
            (t, exact([0., -1e-12, 1.])),
        ] {
            let (s, c, m) = oriented_parts(t, a, b, [one, one], 1e-6).unwrap();
            assert!(s.lo <= m && s.hi >= -m && c.hi >= 0., "{s:?} {c:?} {m}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use std::sync::Arc;
    #[test]
    fn both_axes_and_both_limits_keep_orientation_and_refuse_a_different_rail() {
        let line =
            |u, v, x, y| Curve2::Line(Line2::new(Point2::new(u, v), Vec2::new(x, y)).unwrap());
        for d in 2..=7 {
            for c0 in [false, true] {
                let mut knots = vec![0.; d + 1];
                knots.extend(std::iter::repeat_n(0.5, d - usize::from(!c0)));
                knots.extend(std::iter::repeat_n(1., d + 1));
                let count = knots.len() - d - 1;
                let k = KnotVector::new(d, knots).unwrap();
                for reflect in [-1., 1.] {
                    let point = |i: usize, j: usize| {
                        [
                            630000. + reflect * i as f64,
                            -220500. + j as f64,
                            693000. + j as f64 * 0.25,
                        ]
                    };
                    let net = (0..count)
                        .flat_map(|i| (0..count).map(move |j| point(i, j)))
                        .collect();
                    let surface = Surface::Nurbs(Arc::new(
                        NurbsSurface::new(
                            k.clone(),
                            k.clone(),
                            Net::new(count, count, net).unwrap(),
                            None,
                        )
                        .unwrap(),
                    ));
                    for (edge_index, u) in [(0, 0.), (count - 1, 1.)] {
                        for along_v in [false, true] {
                            let (p, t) = if along_v {
                                (line(u, 0., 0., 1.), [0., 1., 0.25])
                            } else {
                                (line(0., u, 1., 0.), [reflect, 0., 0.])
                            };
                            let mut points = (0..count)
                                .map(|j| {
                                    if along_v {
                                        point(edge_index, j)
                                    } else {
                                        point(j, edge_index)
                                    }
                                })
                                .collect::<Vec<_>>();
                            let c = NurbsCurve::new(k.clone(), points.clone(), None).unwrap();
                            let rail = Along::new(&surface, &p, &c);
                            if c0 {
                                assert!(rail.is_none());
                                continue;
                            }
                            let rail = rail.unwrap();
                            let t = X::from_array(t.map(Ivl::from));
                            for (a, b) in [(0., 0.5), (0.5, 1.), (0.125, 0.25)] {
                                let n = rail.normal(a, b, t).unwrap();
                                assert!((n.z * Ivl::from(reflect)).lo > 0.);
                            }
                            assert!(rail.normal(0.25, 0.75, t).is_none());
                            points[count / 2][1] = points[count / 2][1].next_up();
                            let different = NurbsCurve::new(k.clone(), points, None).unwrap();
                            assert!(Along::new(&surface, &p, &different).is_none());
                            assert!(Along::new(&surface, &line(0., 0., 1., 1.), &c).is_none());
                        }
                    }
                }
            }
        }
    }
}
