// Written for solidcorex. Apache-2.0.
//! A bounded planar trim outside an infinite cylinder.
//!
//! The plane projected transverse to the cylinder axis is either
//! nonsingular or this proof declines. The only possible interior
//! minimum of squared radial distance is then the projected origin.
//! Exclude it using the whole planar domain and prove a strict radial
//! separation along every loop, including each closing segment.
use super::controls::{X, iv};
use scx_brep::{Face, UseGeom};
use scx_curve::Curve2;
use scx_num::{
    budget::{Budget, Stop},
    frame::Sense,
    interval::Ivl as I,
    vector2d::Point2,
};
use scx_surface::Surface;

struct Projection {
    o: X,
    x: X,
    y: X,
    limit: f64,
}

impl Projection {
    fn at(&self, p: Point2<I>) -> X {
        self.o + self.x * p.x + self.y * p.y
    }
    fn separated(&self, p: Point2<I>, min: f64) -> bool {
        let q = self.at(p);
        let width = (q.x.square() + q.y.square() + q.z.square()).sqrt();
        if width.is_finite() && width.lo > min {
            return true;
        }
        // A separating direction need not be a basis vector. For
        // example a radial trim starts at a corner of its parameter
        // box. On a rotated cylinder all three world-coordinate
        // ranges, and both chart-axis tests, can then overlap.
        let supports = |a: X| {
            let h = a.dot(self.o) + a.dot(self.x) * p.x + a.dot(self.y) * p.y;
            let bound = iv(min) * a.norm();
            h.is_finite() && bound.is_finite() && h.mig() > bound.hi
        };
        if supports(self.x) || supports(self.y) {
            return true;
        }
        // The nearest point of an affine rectangle lying off the
        // axis lies on one of its four sides. Use the closest point
        // of each segment only to propose a direction. The interval
        // test above certifies the entire box, including its interior.
        let (o, x, y) = (self.o.map(I::mid), self.x.map(I::mid), self.y.map(I::mid));
        let side = |base: scx_num::vector3d::Vec3, d: scx_num::vector3d::Vec3, t: I| {
            let h = d.dot(d);
            if !(h > 0. && h.is_finite() && t.is_finite() && t.lo <= t.hi) {
                return false;
            }
            let step = (-base.dot(d) / h).clamp(t.lo, t.hi);
            let dir = base + d * step;
            dir.x.is_finite() && dir.y.is_finite() && dir.z.is_finite() && supports(dir.map(iv))
        };
        [p.x.lo, p.x.hi]
            .into_iter()
            .any(|u| side(o + x * u, y, p.y))
            || [p.y.lo, p.y.hi]
                .into_iter()
                .any(|v| side(o + y * v, x, p.x))
    }

    fn outside(&self, p: Point2<I>) -> Option<()> {
        self.separated(p, self.limit).then_some(())
    }
    fn arc(&self, c: &scx_curve::Circle2) -> Option<()> {
        // The small eigenvalue of [x y]^T [x y] is no less than
        // min(x.x,y.y) - |x.y|. The exact sine and cosine form a unit
        // vector even if the stored affine frame is not orthonormal.
        let f = c.frame();
        let [x, y] = [f.x(), f.y()].map(|d| {
            let v = d.as_vec().map(iv);
            self.x * v.x + self.y * v.y
        });
        let (xx, yy, xy) = (x.dot(x), y.dot(y), x.dot(y));
        if ![xx, yy, xy].iter().all(|a| a.is_finite()) {
            return None;
        }
        let m = iv(xx.lo.min(yy.lo)) - iv(xy.mag());
        if m.lo <= 0. {
            return None;
        }
        let center = self.at(f.origin().map(iv)).norm();
        let r = iv(c.radius().mm());
        let near = m.sqrt() * r - center;
        let upper = iv(xx.hi.max(yy.hi)) + iv(xy.mag());
        let far = center - upper.sqrt() * r;
        (near.is_finite() && far.is_finite() && near.lo.max(far.lo) > self.limit).then_some(())
    }
}

pub(super) fn prove(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (Surface::Cylinder(c), Surface::Plane(p)) = (w.surface(), f.surface()) else {
        return None;
    };
    let (a, b) = (c.frame(), p.frame());
    let z = a.z().as_vec().map(iv);
    let extent = super::radial_width(c)? + iv(allowed) * z.norm();
    if !extent.is_finite() || !allowed.is_finite() || allowed < 0. {
        return None;
    }
    let offset = (b.origin().map(iv) - a.origin().map(iv)).cross(z);
    let [x, y] = [b.x(), b.y()].map(|v| v.as_vec().map(iv).cross(z));
    let det = x.cross(y).dot(z);
    if !det.is_finite() || det.mig() <= 0. {
        return None;
    }
    let q = Projection {
        o: offset,
        x,
        y,
        limit: extent.hi,
    };
    {
        let face = f;
        super::trims_read(
            face.uses().map(scx_brep::Use::geom),
            &mut super::paid(budget, stop),
        )?;
        if face.record().is_bounded_region() != Some(true) {
            return None;
        }
    }
    let b = f.uv_whole()?;
    let domain = Point2::new(I::new(b.x_min(), b.x_max()), I::new(b.y_min(), b.y_max()));
    if !q.separated(domain, 0.) {
        return None;
    }
    let link = |u: Point2<I>, v: Point2<I>| q.outside(Point2::new(u.x.hull(v.x), u.y.hull(v.y)));
    let mut seen = false;
    for ring in f.loops() {
        let mut start = None;
        let mut tail = None;
        for u in ring.uses() {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let (lo, hi) = (interval.min(), interval.max());
            if !lo.is_finite() || lo >= hi || !hi.is_finite() {
                return None;
            }
            match curve {
                Curve2::Circle(c) => q.arc(c)?,
                Curve2::Line(_) => q.outside(curve.enclose_over(lo, hi))?,
                Curve2::Nurbs(n) if n.points().len() <= 32 => {
                    budget.charge(n.points().len() as u64).ok()?;
                    q.outside(curve.enclose_over(lo, hi))?;
                }
                _ => return None,
            }
            let (mut h, mut t) = (curve.enclose_over(lo, lo), curve.enclose_over(hi, hi));
            if u.sense() == Sense::Reversed {
                std::mem::swap(&mut h, &mut t);
            }
            if let Some(prev) = tail {
                link(prev, h)?;
            } else {
                start = Some(h);
            }
            tail = Some(t);
        }
        link(tail?, start?)?;
        seen = true;
    }
    seen.then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_testkit::bodies::made::{block, cylinder};

    #[test]
    fn interior_minimum_tangency_and_plane_crossing_are_not_separations() {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        for offset in [0., 100000.] {
            for axis in [Vec3::new(0., 0., 1.), Vec3::new(3., -4., -5.)] {
                let origin = Point3::new(offset, -offset, offset);
                let frame = Frame::new(origin, axis, Vec3::new(1., 0., 0.)).unwrap();
                let c = cylinder(&frame, mm(2.), mm(5.), &doc).unwrap();
                let w = c.body.face(c.faces.wall).unwrap();
                let allowed = 1e-5;
                for (d, clear) in [
                    (-3., false),
                    (1.5, false),
                    (2. - allowed, false),
                    (2., false),
                    (2. + 0.5 * allowed, false),
                    (2.01, true),
                ] {
                    let p = origin + *frame.x() * d - *frame.y() * 3.;
                    let place = Frame::new(p, axis, *frame.x()).unwrap();
                    let b = block(&place, [6., 6., 1.].map(mm), &doc).unwrap();
                    let f = b.body.face(b.faces.top).unwrap();
                    let stop = Stop::new();
                    let accepted = prove(w, f, allowed, &mut Budget::unlimited(), &stop).is_some();
                    assert_eq!(accepted, clear, "d={d} offset={offset} axis={axis:?}");
                    assert!(prove(w, f, allowed, &mut Budget::new(0), &stop).is_none());
                    stop.set();
                    assert!(prove(w, f, allowed, &mut Budget::unlimited(), &stop).is_none());
                }
            }
        }
    }

    #[test]
    fn distant_disk_and_disk_containing_the_axis() {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let c = cylinder(&Frame::WORLD, mm(1.), mm(4.), &doc).unwrap();
        let w = c.body.face(c.faces.wall).unwrap();
        for (x, r) in [(0., 2.), (1., 2.), (3., 2.), (3.2, 2.)] {
            let frame = Frame::new(
                Point3::new(x, 0., 0.),
                Vec3::new(0., 0., 1.),
                Vec3::new(1., 0., 0.),
            )
            .unwrap();
            let b = cylinder(&frame, mm(r), mm(2.), &doc).unwrap();
            let f = b.body.face(b.faces.top).unwrap();
            assert_eq!(
                prove(w, f, 1e-6, &mut Budget::unlimited(), &Stop::new()).is_some(),
                x > 1. + r
            );
        }
    }

    #[test]
    fn closest_corner_requires_an_oblique_support() {
        let q = Projection {
            o: X::from_array([iv(0.); 3]),
            x: X::from_array([iv(0.8), iv(0.6), iv(0.)]),
            y: X::from_array([iv(-0.6), iv(0.8), iv(0.)]),
            limit: 2.,
        };
        for u in [1.59, 1.6, 1.61] {
            let p = Point2::new(I::new(u, u + 3.), I::new(1.2, 3.2));
            assert_eq!(q.outside(p).is_some(), u > 1.6);
            let flipped = Point2::new(-p.x, -p.y);
            assert_eq!(q.outside(flipped).is_some(), u > 1.6);
        }
        // Every corner is outside the disk, but its interior is not.
        let p = Point2::new(I::new(-3., 4.), I::new(-4., 5.));
        assert!(q.outside(p).is_none());
    }
    #[test]
    fn rotated_and_shifted_planes_keep_the_same_radial_limit() {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let allowed = 1e-5;
        let tilted = Vec3::new(1., -2., 3.);
        for origin in [
            Point3::new(0., 0., 0.),
            Point3::new(630000., -220500., 693000.),
        ] {
            for axis in [tilted, -tilted, Vec3::new(0., 0., 1.)] {
                let base = Frame::new(origin, axis, Vec3::new(2., 1., 0.)).unwrap();
                let c = cylinder(&base, mm(2.), mm(5.), &doc).unwrap();
                let wall = c.body.face(c.faces.wall).unwrap();
                for angle in [0.19_f64, 0.63, 1.26] {
                    let radial = *base.x() * scx_num::fmath::cos(angle)
                        + *base.y() * scx_num::fmath::sin(angle);
                    for (delta, separate) in [
                        (-0.5, false),
                        (0., false),
                        (0.5 * allowed, false),
                        (2. * allowed, true),
                        (0.01, true),
                    ] {
                        let corner = origin + radial * (2. + delta);
                        let placement = Frame::new(corner, axis, *base.x()).unwrap();
                        let b = block(&placement, [2., 3., 1.].map(mm), &doc).unwrap();
                        let face = b.body.face(b.faces.top).unwrap();
                        let stop = Stop::new();
                        assert_eq!(
                            prove(wall, face, allowed, &mut Budget::unlimited(), &stop).is_some(),
                            separate,
                            "{origin:?} {axis:?} {angle} {delta}"
                        );
                        assert!(prove(wall, face, allowed, &mut Budget::new(0), &stop).is_none());
                        stop.set();
                        assert!(
                            prove(wall, face, allowed, &mut Budget::unlimited(), &stop).is_none()
                        );
                    }
                }
            }
        }
    }
}
