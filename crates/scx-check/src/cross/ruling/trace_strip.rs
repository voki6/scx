// Written for solidcorex. Apache-2.0.
//! A cylinder against a ruled B-spline with a separately parameterized
//! boundary. The pcurve only proposes a correspondence. All controls
//! are extracted and bounded from the 3D geometry itself.
use super::controls::{X, centered_piece, hull, iv, reduce, stencil, vec};
use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
pub(super) fn piece<const N: usize>(k: &[f64], p: &[[f64; 3]], a: f64, b: f64) -> Option<[X; N]> {
    centered_piece(k, p, a, b, None)
}
// Only internal joins matter. A clamped cubic always has
// four copies at either end of its full knot vector.
fn continuous(k: &[f64]) -> bool {
    k.get(1..k.len().saturating_sub(1))
        .is_some_and(|s| s.windows(4).all(|t| t.first() != t.last()))
}
struct Trace<'a> {
    z: X,
    r2: I,
    limit: f64,
    range: I,
    center: f64,
    scale: I,
    pc: &'a Curve2,
}
/// Subdivide an extracted cubic segment without repeating knot searches.
/// The interval ratio need not be represented exactly.
fn split(mut p: [X; 4], s: I) -> Option<([X; 4], [X; 4])> {
    let mut a = p;
    let mut b = p;
    for i in 1..4 {
        for j in 0..4 - i {
            *p.get_mut(j)? = (*p.get(j)?) + ((*p.get(j + 1)?) - (*p.get(j)?)) * s;
        }
        *a.get_mut(i)? = p[0];
        *b.get_mut(3 - i)? = *p.get(3 - i)?;
    }
    Some((a, b))
}
fn radius2(g: [X; 4]) -> Option<I> {
    // The six-degree Bernstein net of |g|² is symmetric.
    // Combine the equal dot products and cancel integer factors.
    let r = [
        g[0].dot(g[0]),
        g[0].dot(g[1]),
        (g[0].dot(g[2]).times_point(2.) + g[1].dot(g[1]).times_point(3.)) / iv(5.),
        (g[0].dot(g[3]) + g[1].dot(g[2]).times_point(9.)) / iv(10.),
        (g[1].dot(g[3]).times_point(2.) + g[2].dot(g[2]).times_point(3.)) / iv(5.),
        g[2].dot(g[3]),
        g[3].dot(g[3]),
    ];
    if !r.iter().all(|v| v.is_finite()) {
        return None;
    }
    r.into_iter().reduce(I::hull)
}
impl Trace<'_> {
    /// A degree-six reparameterization of a span. The middle controls
    /// merely propose a map. Its endpoints and convex hull ensure it
    /// covers the span and does not leave it. The derivative enclosure
    /// below accounts for its exact effect on the entire ruling.
    fn reparam(&self, [a, b, e]: [[X; 4]; 3]) -> Option<f64> {
        let d: [X; 4] = stencil(|i| Some((*b.get(i)?) - (*a.get(i)?)))?;
        let z = d.into_iter().reduce(hull)?;
        let diff: [X; 4] = stencil(|i| Some((*a.get(i)?) - (*e.get(i)?)))?;
        let da = reduce(0..3, |i| Some((*a.get(i + 1)?) - (*a.get(i)?)), hull)?;
        let dd = reduce(0..3, |i| Some((*d.get(i + 1)?) - (*d.get(i)?)), hull)?;
        let delta = a.into_iter().reduce(hull)? - e.into_iter().reduce(hull)?;
        // For each edge fraction t, R(v,t)=(A(v)-E(t)) x D(v).
        // Bound dR/dv on the entire square so each component obeys
        // R(v(t),t) in R(t,t)+(v(t)-t)*speed. Both R(t,t) and v(t)-t
        // are degree six, so their controls can be combined directly.
        let speed = (da.cross(z) + delta.cross(dd)) * iv(3.);
        let omega = speed.map(|x| iv(x.mid()));
        let norm = omega.dot(omega).mid();
        if !norm.is_finite() || norm <= 0. {
            return None;
        }
        let mut h = None;
        let bin = [1., 3., 3., 1.];
        for (i, c) in [1., 6., 15., 20., 15., 6., 1.].into_iter().enumerate() {
            let mut r = vec([0.; 3]);
            for j in i.saturating_sub(3)..=i.min(3) {
                let k = i - j;
                r = r + (*diff.get(j)?).cross(*d.get(k)?) * iv((*bin.get(j)?) * (*bin.get(k)?));
            }
            r = r / iv(c);
            if i > 0 && i < 6 {
                let guess = (i as f64 / 6. - r.dot(omega).mid() / norm).clamp(0., 1.);
                if !guess.is_finite() {
                    return None;
                }
                r = r + speed * (iv(guess) - iv(i as f64) / iv(6.));
            }
            if !(r.x.is_finite() && r.y.is_finite() && r.z.is_finite()) {
                return None;
            }
            h = Some(h.map_or(r, |prev| hull(prev, r)));
        }
        // At any root P of the cylinder equation, with H = P-E and
        // G = Z x ((P+E-2O) x Z), G.H = r² - |(E-O) x Z|².
        // Take z=D(v(t)) so H x z=R(v(t),t). The identity
        // (G.z)H = G x (H x z) + z (G.H) encloses H at all roots,
        // without assuming that a root exists or is unique.
        let p = reduce(
            0..4,
            |i| Some((*a.get(i)?) + (*d.get(i)?) * self.range),
            hull,
        )?;
        let g = self
            .z
            .cross((p + e.into_iter().reduce(hull)?).cross(self.z));
        let den = g.dot(z);
        if !den.is_finite() || den.mig() <= 0. {
            return None;
        }
        let v = e.map(|p| p.cross(self.z));
        let defect = self.r2 - radius2(v)?;
        let miss = ((g.cross(h?) + z * defect) / den).norm().hi;
        (miss <= self.limit).then_some(miss)
    }
    fn trace(
        &self,
        (s, x): (f64, f64),
        (t, y): (f64, f64),
        [a, b, e]: [[X; 4]; 3],
        depth: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<f64> {
        if x == y {
            return Some(0.);
        }
        budget.charge(1).ok()?;
        stop.check().ok()?;
        if depth >= 12
            && let Some(bound) = self.reparam([a, b, e])
        {
            return Some(bound);
        }
        let m = s.midpoint(t);
        let uv = self.pc.point(m);
        let u = (iv(uv.x) - iv(self.center)) / self.scale;
        let d: [X; 4] = stencil(|i| Some((*b.get(i)?) - (*a.get(i)?)))?;
        let q: [X; 4] = stencil(|i| Some((*a.get(i)?) + (*d.get(i)?) * u))?;
        let g = q.map(|p| p.cross(self.z));
        let tangent = d.into_iter().reduce(hull)?;
        let grad = iv(2.)
            * (g.into_iter().reduce(hull)? + tangent.cross(self.z) * (self.range.hull(u) - u))
                .dot(tangent.cross(self.z));
        if grad.mig() > 0. && grad.is_finite() {
            let defect = self.r2 - radius2(g)?;
            let off = defect / grad;
            // A second application needs the derivative only between the
            // reference and the first enclosure of every possible root.
            let g0 = g.into_iter().reduce(hull)?;
            let h = tangent.cross(self.z);
            let tighter = iv(2.) * (g0 + h * off.hull(iv(0.))).dot(h);
            let off = if tighter.is_finite() && tighter.mig() > 0. {
                defect / tighter
            } else {
                off
            };
            let active = u + off;
            if active.hi < self.range.lo || active.lo > self.range.hi {
                return Some(0.);
            }
            let miss = reduce(
                0..4,
                |i| Some((*q.get(i)?) - (*e.get(i)?) + (*d.get(i)?) * off),
                hull,
            )?
            .norm()
            .hi;
            if miss <= self.limit {
                return Some(miss);
            }
        }
        if depth == 0 || m == s || m == t {
            return None;
        }
        let v = uv.y.clamp(x, y);
        let v = if v == x || v == y { x.midpoint(y) } else { v };
        if v <= x || v >= y {
            return None;
        }
        let at = (iv(v) - iv(x)) / (iv(y) - iv(x));
        let (a0, a1) = split(a, at)?;
        let (b0, b1) = split(b, at)?;
        let (e0, e1) = split(e, (iv(m) - iv(s)) / (iv(t) - iv(s)))?;
        let l = self.trace((s, x), (m, v), [a0, b0, e0], depth - 1, budget, stop)?;
        let r = self.trace((m, v), (t, y), [a1, b1, e1], depth - 1, budget, stop)?;
        Some(l.max(r))
    }
}
pub(super) fn prove(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<f64> {
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    if !std::ptr::eq(n, n.formula())
        || n.period(U).is_some()
        || n.period(V).is_some()
        || n.degree(U) != 1
        || n.degree(V) != 3
        || n.points().nrows() != 2
        || n.weights().is_some()
    {
        return None;
    }
    let uv = f.uv_whole()?;
    let dom = n.domain();
    if n.knots(U) != [dom.x_min(), dom.x_min(), dom.x_max(), dom.x_max()] {
        return None;
    }
    let edge = f.uses().find(|t| t.edge().id() == id)?;
    if edge.edge().fins().len() != 2 {
        return None;
    }
    let EdgeShape::Curve {
        curve: Curve::Nurbs(q),
        interval,
    } = edge.edge().shape()
    else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: pc,
        interval: trim,
    } = edge.geom()
    else {
        return None;
    };
    if interval != trim {
        return None;
    }

    budget.charge(q.knots().len() as u64).ok()?;
    if !q.knot_vector().is_clamped()
        || !n.knot_vector(V).is_clamped()
        || !continuous(n.knots(V))
        || !continuous(q.knots())
        || q.degree() != 3
        || q.weights().is_some()
        || interval.min() < q.domain().min()
        || interval.max() > q.domain().max()
    {
        return None;
    }
    let mut s = interval.min();
    let mut t = interval.max();
    let x = uv.y_min();
    let y = uv.y_max();
    if !(x < y && s < t) {
        return None;
    }
    if pc.point(s).y > pc.point(t).y {
        std::mem::swap(&mut s, &mut t);
    }
    let sign = (t - s).signum();
    let scale = iv(dom.x_max()) - iv(dom.x_min());
    let range = (I::new(uv.x_min(), uv.x_max()) - iv(dom.x_min())) / scale;
    // Translate the three curves by exactly the same stored origin
    // before knot insertion. All subsequent subdivisions, projections
    // and differences are in this common local coordinate system.
    let origin = Some(c.frame().origin().to_vec().map(iv));
    let trace = Trace {
        z: c.frame().z().as_vec().map(iv),
        r2: super::radial_width(c)?.square(),
        limit: allowed,
        range,
        center: dom.x_min(),
        scale,
        pc,
    };
    let mut links = vec![(s, x), (t, y)];
    for &k in q.knots() {
        if interval.min() < k && k < interval.max() {
            links.push((k, pc.point(k).y.clamp(x, y)));
        }
    }
    links.sort_by(|a, b| a.0.total_cmp(&b.0));
    if sign < 0. {
        links.reverse();
    }
    links.dedup();
    if links.array_windows::<2>().any(|p| p[0].1 > p[1].1) {
        return None;
    }
    let mut anchors = links.clone();
    let mut last = x;
    for &v in n.knots(V) {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        if v <= last || v >= y {
            continue;
        }
        last = v;
        let i = links.partition_point(|&(_, a)| a < v);
        let mut a = links.get(i - 1)?.0;
        let mut b = links.get(i)?.0;
        if links.get(i)?.1 == v {
            continue;
        }
        budget.charge(21).ok()?;
        for _ in 0..21 {
            let m = a.midpoint(b);
            if pc.point(m).y < v { a = m } else { b = m }
        }
        anchors.push((a.midpoint(b), v));
    }
    anchors.sort_by(|a, b| {
        a.1.total_cmp(&b.1)
            .then((a.0 * sign).total_cmp(&(b.0 * sign)))
    });
    if anchors
        .array_windows::<2>()
        .any(|p| p[0].0 * sign >= p[1].0 * sign)
    {
        return None;
    }
    let mut max: f64 = 0.;
    for ab in anchors.windows(2) {
        let [(s, x), (t, y)] = [(*ab.first()?), (*ab.get(1)?)];
        if x == y {
            continue;
        }
        let a = centered_piece::<4>(n.knots(V), n.points().row(0)?, x, y, origin)?;
        let b = centered_piece::<4>(n.knots(V), n.points().row(1)?, x, y, origin)?;
        let e = centered_piece::<4>(q.knots(), q.points(), s, t, origin)?;
        max = max.max(trace.trace(*ab.first()?, *ab.get(1)?, [a, b, e], 14, budget, stop)?);
    }
    Some(max)
}
/// A cylinder can miss a cubic ruled extrusion after the rim is cut.
/// Project the actual finite ruling onto the cylinder's radial plane.
/// In each span one supporting line or the convex disk may suffice.
pub(super) fn clear(w: Face<'_>, f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Option<()> {
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let m = f.surface().exact_net()?;
    let dom = m.domain();
    let b = f.uv_whole()?;
    if !std::ptr::eq(m, m.formula())
        || m.degree(U) != 1
        || m.degree(V) != 3
        || m.period(U).is_some()
        || m.period(V).is_some()
        || m.points().nrows() != 2
        || m.weights().is_some()
        || !m.knot_vector(V).is_clamped()
        || !m.knot_vector(U).is_clamped()
        || b.y_min() >= b.y_max()
    {
        return None;
    }
    if !continuous(m.knots(V)) {
        return None;
    }
    let h = (I::new(b.x_min(), b.x_max()) - iv(dom.x_min())) / (iv(dom.x_max()) - iv(dom.x_min()));
    let r = super::radial_width(c)?;
    let r2 = r.square();
    let center = c.frame().origin().to_vec().map(iv);
    let z = c.frame().z().as_vec().map(iv);
    let controls = |p: X, q: X| {
        let a = (p - center).cross(z);
        let d = (q - p).cross(z);
        [a + d * iv(h.lo), a + d * iv(h.hi)]
    };
    let test = |p: [[X; 2]; 4]| {
        let axis = p[1][0] + p[2][0];
        let lim = axis.norm() * r;
        p.iter().flatten().all(|q| q.norm_squared().hi < r2.lo)
            || p.iter().flatten().all(|q| q.dot(axis).lo > lim.hi)
    };
    let k = m.knots(V);
    let mut work = Vec::new();
    budget.charge(m.points().ncols() as u64).ok()?;
    stop.check().ok()?;
    for (&p, &q) in m.points().row(0)?.iter().zip(m.points().row(1)?) {
        work.push(controls(vec(p), vec(q)));
    }
    for i in 3..work.len() {
        if (*k.get(i)?) < (*k.get(i + 1)?)
            && (*k.get(i + 1)?) >= b.y_min()
            && (*k.get(i)?) <= b.y_max()
            && !test(work.get(i - 3..=i)?.try_into().ok()?)
        {
            return None;
        }
    }
    for (a, b) in [(b.y_min(), dom.y_min()), (dom.y_max(), b.y_max())] {
        if a >= b {
            continue;
        }
        let row = |i| piece::<4>(m.knots(V), m.points().row(i)?, a, b);
        let p = row(0)?;
        let q = row(1)?;
        if !test(stencil(|i| Some(controls(*p.get(i)?, *q.get(i)?)))?) {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector2d::{Point2, Vec2};
    #[test]
    fn clamped_ends_are_supported_but_internal_jumps_are_not() {
        for n in 1..=4 {
            let k = [vec![0.; 4], vec![0.5; n], vec![1.; 4]].concat();
            assert_eq!(continuous(&k), n < 4);
        }
    }
    #[test]
    fn ruled_radius_root_must_be_on_the_edge_along_the_whole_span() {
        let pc =
            Curve2::Line(scx_curve::Line2::new(Point2::new(0.5, 0.), Vec2::new(0., 1.)).unwrap());
        let t = Trace {
            center: 0.,
            scale: iv(1.),
            z: vec([0., 0., 1.]),
            r2: iv(1.),
            limit: 1e-5,
            range: I::new(0., 1.),
            pc: &pc,
        };
        let row = |x| std::array::from_fn(|j| vec([x, 0., j as f64 / 3.]));
        let check = |a, b, e, budget: &mut Budget, stop: &Stop| {
            t.trace((0., 0.), (1., 1.), [a, b, e], 14, budget, stop)
        };
        let s = Stop::new();
        let mut budget = Budget::unlimited();
        let (a, b, c) = (row(0.5), row(1.5), row(1.));
        assert!(check(a, b, c, &mut budget, &s).is_some());
        assert!(check(b, a, c, &mut budget, &s).is_some());
        assert!(check(a, b, row(1. + 3e-5), &mut budget, &s).is_none());
        let mut dent = c;
        dent[1].y = iv(4e-5);
        assert!(check(a, b, dent, &mut budget, &s).is_none());
        assert!(check(a, a, c, &mut budget, &s).is_none());
        assert!(check(a, b, c, &mut Budget::new(0), &s).is_none());
        s.set();
        assert!(check(a, b, c, &mut Budget::unlimited(), &s).is_none());
    }
}

#[cfg(test)]
mod origin_tests {
    use super::*;
    #[test]
    fn short_extrapolation_is_enclosed_in_the_local_frame() {
        let knots = [0., 0., 0., 0., 1., 1., 1., 1.];
        // x=1+3t, y=t³, z=-2 in local coordinates.
        for origin in [0., 1_048_576., -1_048_576.] {
            let q: [[f64; 3]; 4] = std::array::from_fn(|i| {
                [
                    origin + 1. + i as f64,
                    origin + if i == 3 { 1. } else { 0. },
                    origin - 2.,
                ]
            });
            for (a, b) in [(-0.125, 0.), (0., 0.5), (1., 1.125)] {
                let piece = centered_piece::<4>(&knots, &q, a, b, Some(vec([origin; 3]))).unwrap();
                for (i, p) in piece.iter().enumerate() {
                    let x = 1. + (3 - i) as f64 * a + i as f64 * b;
                    let y =
                        scx_num::fmath::powi(a, 3 - i as i32) * scx_num::fmath::powi(b, i as i32);
                    for (value, bound) in [(x, p.x), (y, p.y), (-2., p.z)] {
                        assert!(bound.lo <= value && value <= bound.hi);
                        assert!(bound.hi - bound.lo < 1e-11);
                    }
                }
            }
        }
    }
}
