// Written for solidcorex. Apache-2.0.
//! A polynomial ruled strip meeting a cone at a transverse, non-isoparametric rim.

use super::controls::{X, centered_piece, choose, hull, iv, reduce, stencil, vec};
use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::{Cone, Surface};
// Face pcurves only propose a correspondence. Bound the intersection
// against the full three-dimensional edge. A short grant must pay
// for the same scan as an unlimited one.
const WORK: u64 = 1 << 14;
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if !allowed.is_finite() || allowed <= 0. {
        return None;
    }
    let mut share = Budget::new(budget.remaining().min(WORK));
    let ok = separate(a, b, id, allowed, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|()| share.used() <= share.limit())
}
fn separate(
    a: Face<'_>,
    b: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (w, f) = match (a.surface(), b.surface()) {
        (Surface::Cone(_), Surface::Nurbs(_)) => (a, b),
        (Surface::Nurbs(_), Surface::Cone(_)) => (b, a),
        _ => return None,
    };
    for face in [a, b] {
        super::trims_read(
            face.uses().map(scx_brep::Use::geom),
            &mut super::paid(budget, stop),
        )?;
        if face.record().is_bounded_region() != Some(true) {
            return None;
        }
    }

    let edge = f.uses().find(|u| u.edge().id() == id)?.edge();
    if super::super::seam(edge, f) || super::super::seam(edge, w) {
        return None;
    }
    trial(w, f, id, allowed, budget, stop).map(|_| ())
}
struct Quad {
    base: X,
    x: X,
    y: X,
    z: X,
    r: I,
    rho: I,
}
impl Quad {
    fn new(c: &Cone) -> Option<Self> {
        let f = c.frame();
        let [x, y, z] = [f.x(), f.y(), f.z()].map(|v| v.as_vec().map(iv));
        let det = x.dot(y.cross(z));
        if !det.is_finite() || det.mig() <= 0. {
            return None;
        }
        let mut rho = None;
        let a = Cone::arcs();
        for i in 0..4 {
            let t = (f64::from(i) + 0.5) * a.span();
            let (x, y) = a.cos_sin(iv(t), a.piece(t, scx_nurbs::Approach::Above));
            let p = x.square() + y.square();
            rho = Some(rho.map_or(p, |q: I| q.hull(p)));
        }
        Some(Self {
            base: f.origin().to_vec().map(iv),
            x: y.cross(z) / det,
            y: z.cross(x) / det,
            z: x.cross(y) * (iv(c.slope_along_z()) / det),
            r: iv(c.radius().mm()),
            rho: rho?,
        })
    }
    fn delta(&self, p: X) -> X {
        Vec3::new(p.dot(self.x), p.dot(self.y), p.dot(self.z))
    }
    // Points entering this calculation are offsets from the cone's
    // stored origin. Translate on control points, before any blossom
    // or degree elevation. Direction vectors already cancel it.
    fn at(&self, p: X) -> X {
        let mut x = self.delta(p);
        x.z = x.z + self.r;
        x
    }
    fn bilinear(&self, p: X, q: X) -> I {
        p.x * q.x + p.y * q.y - p.z * q.z * self.rho
    }
    fn eval(&self, p: X) -> I {
        let q = self.at(p);
        q.x.square() + q.y.square() - q.z.square() * self.rho
    }
}
struct Span<const N: usize> {
    lo: f64,
    hi: f64,
    a: [X; N],
    d: [X; N],
}
impl<const N: usize> Span<N> {
    fn between(lo: f64, hi: f64, base: X, start: [X; N], end: [X; N]) -> Option<Self> {
        let d = stencil(|i| Some((*end.get(i)?) - (*start.get(i)?)))?;
        let a = start.map(|p| p - base);
        Some(Self { lo, hi, a, d })
    }
    fn restrict(&self, x: f64, y: f64) -> Option<([X; N], [X; N])> {
        let ratio = |v| (iv(v) - iv(self.lo)) / (iv(self.hi) - iv(self.lo));
        let (r, s) = (ratio(x), ratio(y));
        let eval = |mut p: [X; N]| {
            let mut out;
            // de Casteljau twice, from the opposite end for the shorter span.
            let (a, b, rev) = if x <= y { (r, s, false) } else { (s, r, true) };
            let run = |p: &mut [X; N], u: I| {
                let mut l = *p;
                let mut r = *p;
                for j in 1..N {
                    for i in 0..N - j {
                        *p.get_mut(i)? = (*p.get(i)?) + ((*p.get(i + 1)?) - (*p.get(i)?)) * u;
                    }
                    *l.get_mut(j)? = p[0];
                    *r.get_mut(N - 1 - j)? = *p.get(N - 1 - j)?;
                }
                Some((l, r))
            };
            if a.hi < 0.5 {
                let (_, mut h) = run(&mut p, a)?;
                out = run(&mut h, (b - a) / (iv(1.) - a))?.0;
            } else {
                let (mut h, _) = run(&mut p, b)?;
                out = run(&mut h, a / b)?.1;
            }
            if rev {
                out.reverse();
            }
            Some(out)
        };
        Some((eval(self.a)?, eval(self.d)?))
    }
    fn grad(&self, c: &Quad, v: I) -> Option<(I, X)> {
        let q: [X; N] = stencil(|i| Some((*self.a.get(i)?) + (*self.d.get(i)?) * v))?;
        let a = q.map(|p| c.at(p));
        let d = self
            .a
            .array_windows::<2>()
            .zip(self.d.array_windows::<2>())
            .map(|([x, y], [p, q])| {
                (*y - *x + (*q - *p) * v) * (iv((N - 1) as f64) / (iv(self.hi) - iv(self.lo)))
            });
        let mut grad = None;
        for v in d.clone() {
            let z = c.delta(v);
            for p in a {
                let g = c.bilinear(p, z);
                grad = Some(grad.map_or(g, |q: I| q.hull(g)));
            }
        }
        Some((iv(2.) * grad?, d.into_iter().reduce(hull)?))
    }
    fn maybe(&self, c: &Quad, range: I) -> Option<bool> {
        let a: [X; N] = stencil(|i| Some((*self.a.get(i)?) + (*self.d.get(i)?) * iv(range.lo)))?;
        let b: [X; N] = stencil(|i| Some((*self.a.get(i)?) + (*self.d.get(i)?) * iv(range.hi)))?;
        let p = a.into_iter().chain(b).reduce(hull)?;
        let bound = c.eval(p);
        if bound.is_finite() && bound.mig() > 0. {
            return Some(false);
        }
        let a = a.map(|v| c.at(v));
        let b = b.map(|v| c.at(v));
        // The three rows of coefficients in the linear section parameter,
        // bounding each U product by its convex factors.
        let mut sign = 0;
        for (l, r) in [(&a, &a), (&a, &b), (&b, &b)] {
            for &x in l {
                for &y in r {
                    let t = c.bilinear(x, y);
                    if !t.is_finite() {
                        return Some(true);
                    }
                    let s = if t.lo > 0. {
                        1
                    } else if t.hi < 0. {
                        -1
                    } else {
                        return Some(true);
                    };
                    if sign != 0 && sign != s {
                        return Some(true);
                    }
                    sign = s;
                }
            }
        }
        Some(false)
    }
}
struct Row<'a, const N: usize> {
    spans: &'a [Span<N>],
    pc: &'a Curve2,
    c: Quad,
    k: &'a [f64],
    p: &'a [[f64; 3]],
    base: f64,
    scale: I,
    limit: f64,
}
impl<const N: usize> Row<'_, N> {
    fn test(
        &self,
        (s, x): (f64, f64),
        (t, y): (f64, f64),
        depth: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<f64> {
        stop.check().ok()?;
        budget.charge(self.spans.len() as u64).ok()?;
        let m = s.midpoint(t);
        let uv = self.pc.point(m);
        if !uv.x.is_finite() || !uv.y.is_finite() || !x.is_finite() || !y.is_finite() {
            return None;
        }
        let u = uv.x.clamp(self.spans.first()?.lo, self.spans.last()?.hi);
        let v = |p| (iv(p) - iv(self.base)) / self.scale;
        let section = v(x).hull(v(y));
        let mut gradient = None;
        let mut speed = None;
        for q in self.spans {
            let (g, d) = q.grad(&self.c, section)?;
            gradient = Some(gradient.map_or(g, |z: I| z.hull(g)));
            speed = Some(speed.map_or(d, |z| hull(z, d)));
        }
        let g = gradient?;
        let d = speed?;
        // Each candidate span has one derivative sign for this
        // entire ruling interval. At any actual zero, the mean value
        // theorem bounds displacement from the proposed section by
        // -d * F / g. Enclose that displacement together with its
        // offset from the 3D edge, coefficient by coefficient.
        if g.mig() > 0. && g.is_finite() {
            let span = self.spans.iter().find(|q| q.lo <= u && q.hi >= u)?;
            let e = centered_piece::<N>(self.k, self.p, s, t, Some(self.c.base))?;
            let u1 = self.pc.point(s).x.clamp(span.lo, span.hi);
            let u2 = self.pc.point(t).x.clamp(span.lo, span.hi);
            let (a, b) = span.restrict(u1, u2)?;
            let (x, y) = (v(x), v(y));
            let mut p = [a[0]; 9];
            let mut edge = [a[0]; 9];
            for i in 0..=N {
                let l = i.saturating_sub(1);
                let r = i.min(N - 1);
                let u = iv(i as f64) / iv(N as f64);
                *p.get_mut(i)? = ((*a.get(l)?) + (*b.get(l)?) * y) * u
                    + ((*a.get(r)?) + (*b.get(r)?) * x) * (iv(1.) - u);
                *edge.get_mut(i)? = (*e.get(l)?) * u + (*e.get(r)?) * (iv(1.) - u);
            }
            let control = p.map(|q| self.c.at(q));
            let diff = reduce(
                0..=2 * N,
                |i| {
                    let mut f = iv(0.);
                    let mut h = vec([0.; 3]);
                    for j in i.saturating_sub(N)..=i.min(N) {
                        let k = i - j;
                        let w = iv(choose(N, j) * choose(N, k));
                        f = f + w * self.c.bilinear(*control.get(j)?, *control.get(k)?);
                        h = h + ((*p.get(j)?) - (*edge.get(j)?)) * w;
                    }
                    Some((h - d * (f / g)) / iv(choose(2 * N, i)))
                },
                hull,
            )?;
            let err = diff.norm().hi;
            if err <= self.limit {
                return Some(err);
            }
        }
        if depth == 0 || m == s || m == t {
            return None;
        }
        let z = if x < y {
            uv.y.clamp(x, y)
        } else {
            uv.y.clamp(y, x)
        };
        let lo = self.test((s, x), (m, z), depth - 1, budget, stop)?;
        let hi = self.test((m, z), (t, y), depth - 1, budget, stop)?;
        Some(lo.max(hi))
    }
}
fn trial(
    w: Face<'_>,
    f: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    match f.surface().exact_net()?.degree(U) {
        3 => inner::<4>(w, f, id, allowed, budget, stop),
        7 => inner::<8>(w, f, id, allowed, budget, stop),
        _ => None,
    }
}
fn inner<const N: usize>(
    w: Face<'_>,
    f: Face<'_>,
    id: scx_brep::EdgeId,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let t = N - 1;
    let Surface::Cone(c) = w.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    budget.charge(n.points().points().len() as u64).ok()?;
    if !std::ptr::eq(n, n.formula())
        || n.period(U).is_some()
        || n.period(V).is_some()
        || n.degree(U) != t
        || n.degree(V) != 1
        || n.points().ncols() != 2
        || n.weights()
            .is_some_and(|p| p.points().iter().any(|&v| v != 1.))
        || n.weighted_points().is_some_and(|p| p != n.points())
    {
        return None;
    }
    let uv = f.uv_whole()?;
    let dom = n.domain();
    if uv.x_min() < dom.x_min() || uv.x_max() > dom.x_max() {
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
    budget.charge(q.knots().len() as u64).ok()?;
    if interval != trim
        || !q.knot_vector().is_clamped()
        || q.weighted_points().is_some()
        || q.knots().windows(t + 2).any(|s| s.first() == s.last())
        || q.degree() != t
        || q.weights().is_some()
        || interval.min() < q.domain().min()
        || interval.max() > q.domain().max()
    {
        return None;
    }
    let k = n.knots(U);
    let len = n.points().nrows();
    if (len - 1) % t != 0
        || !k.get(..N)?.iter().all(|&x| x == dom.x_min())
        || !k.get(len..)?.iter().all(|&x| x == dom.x_max())
        || n.knots(V) != [dom.y_min(), dom.y_min(), dom.y_max(), dom.y_max()]
    {
        return None;
    }
    let range =
        (I::new(uv.y_min(), uv.y_max()) - iv(dom.y_min())) / (iv(dom.y_max()) - iv(dom.y_min()));
    let c = Quad::new(c)?;
    let mut spans = Vec::new();
    let mut first = None;
    let mut last = 0;
    for i in (0..len - 1).step_by(t) {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let (lo, hi) = ((*k.get(i + t)?), (*k.get(i + N)?));
        if !(lo < hi && hi == (*k.get(i + 2 * t)?)) {
            return None;
        }
        if hi < uv.x_min() || lo > uv.x_max() {
            continue;
        }
        let a: [X; N] = stencil(|j| Some(vec(*n.points().get(i + j, 0)?)))?;
        let b = stencil(|j| Some(vec(*n.points().get(i + j, 1)?)))?;
        let cell = Span::between(lo, hi, c.base, a, b)?;
        if cell.maybe(&c, range)? {
            first.get_or_insert(spans.len());
            last = spans.len();
        }
        spans.push(cell);
    }
    let Some(start) = first else { return Some(0.) };
    // Retain every span between the first and the last possible
    // intersection so the derivative enclosure spans a connected set.
    let spans = spans.get(start..=last)?;
    let row = Row {
        spans,
        pc,
        c,
        k: q.knots(),
        p: q.points(),
        base: dom.y_min(),
        scale: iv(dom.y_max()) - iv(dom.y_min()),
        limit: allowed,
    };
    let mut t = interval.min();
    let rev = pc.point(t).y > pc.point(interval.max()).y;
    let (mut x, end) = if rev {
        (uv.y_max(), uv.y_min())
    } else {
        (uv.y_min(), uv.y_max())
    };
    let mut max: f64 = 0.;
    for &r in q.knots() {
        let next = r.min(interval.max());
        if next <= t {
            continue;
        }
        let y = if next == interval.max() {
            end
        } else {
            pc.point(next).y.clamp(uv.y_min(), uv.y_max())
        };
        max = max.max(row.test((t, x), (next, y), 10, budget, stop)?);
        x = y;
        t = next;
    }
    (t == interval.max()).then_some(max)
}

#[cfg(test)]
mod local_tests {
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};

    fn quad(shift: [f64; 3]) -> Quad {
        Quad {
            base: vec(shift),
            x: vec([1., 0., 0.]),
            y: vec([0., 1., 0.]),
            z: vec([0., 0., 1.]),
            r: iv(8.),
            rho: iv(1.),
        }
    }
    // A plane with x∈[7,9], y=0, z∈[0,1] meets the cone along
    // x=8+z. The 3D edge must match the entire intersection. Its
    // endpoints alone do not constrain the middle control points.
    #[test]
    fn translation_preserves_a_ruling_and_cannot_hide_a_bowed_edge() {
        for shift in [
            [0.; 3],
            [630000., -220500., 693000.],
            [-693000., 220500., -630000.],
        ] {
            let [x, y, z] = shift;
            let controls =
                |at: f64| std::array::from_fn(|i| vec([x + 7. + (2. * i as f64) / 3., y, z + at]));
            let cell: Span<4> =
                Span::between(0., 1., vec(shift), controls(0.), controls(1.)).unwrap();
            assert!(cell.maybe(&quad(shift), I::new(0., 1.)).unwrap());
            let spans = [cell];
            let pc = Curve2::Nurbs(
                NurbsCurve::new(
                    KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
                    vec![[0.5, 0.], [1., 1.]],
                    None,
                )
                .unwrap()
                .into(),
            );
            for bow in [0., 1e-3, -1e-3] {
                let p: [[f64; 3]; 4] = std::array::from_fn(|i| {
                    let u = i as f64 / 3.;
                    [
                        x + 8. + u,
                        y + if i == 1 || i == 2 { bow } else { 0. },
                        z + u,
                    ]
                });
                let row = Row {
                    spans: &spans,
                    pc: &pc,
                    c: quad(shift),
                    k: &[0., 0., 0., 0., 1., 1., 1., 1.],
                    p: &p,
                    base: 0.,
                    scale: iv(1.),
                    limit: 1e-5,
                };
                let stop = Stop::new();
                let test = |b: &mut Budget| row.test((0., 0.), (1., 1.), 8, b, &stop);
                assert_eq!(test(&mut Budget::unlimited()).is_some(), bow == 0.);
                assert!(test(&mut Budget::new(0)).is_none());
                stop.set();
                assert!(test(&mut Budget::unlimited()).is_none());
            }
        }
    }
    #[test]
    fn tangent_and_intersecting_sections_cannot_be_culled() {
        for shift in [[0.; 3], [630000., -220500., 693000.]] {
            let [x, y, z] = shift;
            for dx in [-0.001, 0., 0.001] {
                let row =
                    |h: f64| std::array::from_fn(|i| vec([x + 9. + dx, y - 1.5 + i as f64, z + h]));
                let cell: Span<4> = Span::between(0., 1., vec(shift), row(0.), row(1.)).unwrap();
                assert_eq!(cell.maybe(&quad(shift), I::new(0., 1.)).unwrap(), dx <= 0.);
            }
        }
    }
}
