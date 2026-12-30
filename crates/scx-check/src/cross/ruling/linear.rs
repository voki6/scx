// Written for solidcorex. Apache-2.0.
//! Certify an exact polynomial ruled surface against a cylinder. Test the
//! radial defect on its trim with Bernstein coefficients.
use super::controls::{X, choose, hull, iv, stencil, vec};
use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
// Use the same capped scan for every grant. The calculation
// uses the whole cylinder. Only the spline trim needs to be read.
const WORK: u64 = 1 << 14;
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    ids: &[scx_brep::EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if !allowed.is_finite() || allowed <= 0. {
        return None;
    }
    let mut share = Budget::new(budget.remaining().min(WORK));
    let ok = separate(a, b, ids, allowed, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|()| share.used() <= share.limit())
}
fn separate(
    a: Face<'_>,
    b: Face<'_>,
    ids: &[scx_brep::EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (w, f, n) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(_), Surface::Nurbs(n)) => (a, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(_)) => (b, a, n),
        _ => return None,
    };
    if !(n.degree(V) == 1 || (n.degree(U) == 1 && n.degree(V) == 3)) {
        return None;
    }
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

    budget.charge(n.points().points().len() as u64).ok()?;
    match ids {
        [] => disjoint(w, f, budget, stop),
        &[id] => {
            let edge = f.uses().find(|u| u.edge().id() == id)?.edge();
            if super::super::seam(edge, f) || super::super::seam(edge, w) {
                return None;
            }
            if n.degree(V) == 1 {
                shared(w, f, allowed, budget, stop, id).map(|_| ())
            } else {
                super::trace_strip::prove(w, f, allowed, budget, stop, id).map(|_| ())
            }
        }
        _ => None,
    }
}
fn mid(a: X, b: X) -> X {
    (a + b) * iv(0.5)
}
pub(super) fn split<const N: usize>(mut q: [X; N]) -> Option<[[X; N]; 2]> {
    let mut l = q;
    let mut r = q;
    for i in 1..N {
        for t in 0..N - i {
            *q.get_mut(t)? = mid(*q.get(t)?, *q.get(t + 1)?);
        }
        *l.get_mut(i)? = q[0];
        *r.get_mut(N - 1 - i)? = *q.get(N - 1 - i)?;
    }
    Some([l, r])
}
struct Ruler {
    z: X,
    o: X,
    r2: I,
    limit: f64,
    range: I,
}
impl Ruler {
    fn test<const N: usize>(
        &self,
        a: [X; N],
        d: [X; N],
        depth: usize,
        budget: &mut Budget,
    ) -> Option<f64> {
        budget.charge(1).ok()?;
        let b = a.map(|p| (p - self.o).cross(self.z));
        let y = d.into_iter().reduce(hull)?;
        let grad = iv(2.)
            * (b.into_iter().reduce(hull)? + y.cross(self.z) * self.range).dot(y.cross(self.z));
        if grad.mig() > 0. && grad.is_finite() {
            let t = N - 1;
            let mut max: f64 = 0.;
            for i in 0..=2 * t {
                let c = choose(2 * t, i);
                let mut sum = iv(0.);
                for j in i.saturating_sub(t)..=i.min(t) {
                    sum = sum
                        + iv(choose(t, j) * choose(t, i - j)) * (*b.get(j)?).dot(*b.get(i - j)?);
                }
                let m = (sum / iv(c) - self.r2).mag();
                if !m.is_finite() {
                    return None;
                }
                max = max.max(m);
            }
            let err = (iv(max) * y.norm() / iv(grad.mig())).hi;
            if err < self.limit {
                return Some(err);
            }
        }
        if depth == 0 {
            return None;
        }
        let [l, r] = split(a)?;
        let [u, v] = split(d)?;
        Some(
            self.test(l, u, depth - 1, budget)?
                .max(self.test(r, v, depth - 1, budget)?),
        )
    }
}
fn shared(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<f64> {
    match f.surface().exact_net()?.degree(U) {
        3 => inner::<4>(w, f, allowed, budget, stop, id),
        7 => inner::<8>(w, f, allowed, budget, stop, id),
        _ => None,
    }
}
fn inner<const N: usize>(
    w: Face<'_>,
    f: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    id: scx_brep::EdgeId,
) -> Option<f64> {
    let t = N - 1;
    let Surface::Cylinder(c) = w.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    if !std::ptr::eq(n, n.formula())
        || !n.knot_vector(U).is_clamped()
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
    let col = (0..=1).find(|&col| n.points().column(col).is_some_and(|p| p.eq(q.points())))?;
    if q.weighted_points().is_some_and(|p| p != q.points())
        || q.knots() != n.knots(U)
        || q.degree() != t
        || !n.points().column(col)?.eq(q.points())
        || q.weights().is_some_and(|w| w.iter().any(|&v| v != 1.))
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
    let mut range =
        (I::new(uv.y_min(), uv.y_max()) - iv(dom.y_min())) / (iv(dom.y_max()) - iv(dom.y_min()));
    if col == 1 {
        range = iv(1.) - range;
    }
    let mut ruler = Ruler {
        range: range.hull(iv(0.)),
        z: c.frame().z().as_vec().map(iv),
        o: c.frame().origin().to_vec().map(iv),
        r2: super::radial_width(c)?.square(),
        limit: allowed,
    };
    let past = (iv(interval.min()) - iv(uv.x_min()))
        .hi
        .max((iv(uv.x_max()) - iv(interval.max())).hi)
        .max(0.);
    let mut speed: f64 = 0.;
    let mut max: f64 = 0.;
    for i in (0..len - 1).step_by(t) {
        stop.check().ok()?;
        if !((*k.get(i + t)?) < (*k.get(i + N)?) && (*k.get(i + N)?) == (*k.get(i + 2 * t)?)) {
            return None;
        }
        if (*k.get(i + N)?) < uv.x_min().min(interval.min())
            || (*k.get(i + t)?) > uv.x_max().max(interval.max())
        {
            continue;
        }
        let a: [X; N] = stencil(|j| Some(vec(*q.points().get(i + j)?)))?;
        let d = stencil(|j| Some(vec(*n.points().get(i + j, 1 - col)?) - (*a.get(j)?)))?;
        for j in 0..t {
            speed = speed.max(
                (((*a.get(j + 1)?) - (*a.get(j)?)).norm() * iv(t as f64)
                    / (iv(*k.get(i + N)?) - iv(*k.get(i + t)?)))
                .hi,
            );
        }
        ruler.limit = (iv(allowed) - iv(speed) * iv(past)).lo;
        if ruler.limit <= 0. {
            return None;
        }
        max = max.max(ruler.test(a, d, 5, budget)?);
    }
    let error = (iv(max) + iv(speed) * iv(past)).hi;
    (error <= allowed).then_some(error)
}
/// The squared radius is convex. A supporting line of the radial disk
/// also separates every convex combination of poles lying beyond it.
fn disjoint(c: Face<'_>, f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Option<()> {
    if f.surface().exact_net().is_some_and(|g| g.degree(V) == 3) {
        return super::trace_strip::clear(c, f, budget, stop);
    }
    let Surface::Cylinder(c) = c.surface() else {
        return None;
    };
    let n = f.surface().exact_net()?;
    let uv = f.uv_whole()?;
    let dom = n.domain();
    let d = n.degree(U);
    if !std::ptr::eq(n, n.formula())
        || !n.knot_vector(U).is_clamped()
        || n.period(U).is_some()
        || n.period(V).is_some()
        || d == 0
        || n.degree(V) != 1
        || n.points().ncols() != 2
        || n.weights()
            .is_some_and(|p| p.points().iter().any(|&v| v != 1.))
        || n.weighted_points().is_some_and(|p| p != n.points())
        || uv.x_min() < dom.x_min()
        || uv.x_max() > dom.x_max()
        || n.knots(V) != [dom.y_min(), dom.y_min(), dom.y_max(), dom.y_max()]
    {
        return None;
    }
    let k = n.knots(U);
    let range =
        (I::new(uv.y_min(), uv.y_max()) - iv(dom.y_min())) / (iv(dom.y_max()) - iv(dom.y_min()));
    let radius = super::radial_width(c)?;
    let r = radius.square();
    let origin = c.frame().origin().to_vec().map(iv);
    let z = c.frame().z().as_vec().map(iv);
    let pole = |i| {
        let a = vec(*n.points().get(i, 0)?);
        let b = vec(*n.points().get(i, 1)?);
        let x = (a - origin).cross(z);
        let d = (b - a).cross(z);
        Some([x + d * iv(range.lo), x + d * iv(range.hi)])
    };
    for i in d..n.points().nrows() {
        if (*k.get(i)?) >= (*k.get(i + 1)?)
            || uv.x_min() > (*k.get(i + 1)?)
            || uv.x_max() < (*k.get(i)?)
        {
            continue;
        }
        budget.charge((d + 1) as u64).ok()?;
        stop.check().ok()?;
        let axis = pole(i - d / 2)?[0];
        let lim = axis.norm() * radius;
        let (mut inside, mut outside) = (true, true);
        for j in i - d..=i {
            for p in pole(j)? {
                inside &= p.norm_squared().hi < r.lo;
                outside &= p.dot(axis).lo > lim.hi;
            }
        }
        if !inside && !outside {
            return None;
        }
    }
    Some(())
}

#[cfg(test)]
mod relative_tests {
    use super::super::controls::relative;
    use super::*;
    #[test]
    fn unit_weight_does_not_inflate_near_a_large_origin() {
        let o = 1_048_576.;
        let q = relative([o + 0.125, o, o - 0.125], vec([o; 3]), iv(1.));
        for (i, x) in [(q.x, 0.125), (q.y, 0.), (q.z, -0.125)] {
            assert!(i.lo <= x && x <= i.hi);
            assert!(i.hi - i.lo < 1e-14);
        }
        let v = relative([o; 3], vec([o; 3]), I::new(0.75, 1.25));
        assert!(v.x.lo <= -o / 4. && v.x.hi >= o / 4.);
    }
}
