// Written for solidcorex. Apache-2.0.
//! A common rational quadratic lies in a plane. Bound the extension of a
//! trimmed patch across that plane and the other patch's distance to the
//! edge from the same signed linear form. The plane only proposes a
//! separating functional, never equality or an implicit tolerance.
use scx_brep::{EdgeShape, Face, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::vector3d::Vec3;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs_surface::ParamAxis::{U, V};
type X = Vec3<I>;
fn iv(t: f64) -> I {
    I::from(t)
}
fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
/// Enclose the homogeneous control relative to an origin. Subtract
/// before rounding the product, or the enclosure of a tiny displacement
/// would scale with its distance to the world origin.
fn relative(p: [f64; 3], o: X, w: I) -> X {
    if w.lo != w.hi || !w.is_finite() {
        return vec(p) - o * w;
    }
    let one = |v: f64, a: I| {
        if a.lo == a.hi && a.is_finite() && v.is_finite() {
            let t = scx_num::eft::fma(-a.lo, w.lo, v);
            if t.is_finite() {
                return I::new(t.next_down(), t.next_up());
            }
        }
        iv(v) - a * w
    };
    Vec3::new(one(p[0], o.x), one(p[1], o.y), one(p[2], o.z))
}
fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn choose(n: usize, k: usize) -> f64 {
    // All binomial coefficients through degree 16 are exact in binary64.
    let mut a = 1;
    for i in 0..k.min(n - k) {
        a = a * (n - i) / (i + 1);
    }
    a as f64
}

// Fill a fixed Bernstein stencil, abandoning the proof on the first
// unavailable control. All callers request a nonempty array.
fn stencil<T: Copy, const N: usize>(mut get: impl FnMut(usize) -> Option<T>) -> Option<[T; N]> {
    let mut row = [get(0)?; N];
    for (i, p) in row.iter_mut().enumerate().skip(1) {
        *p = get(i)?;
    }
    Some(row)
}

#[derive(Copy, Clone)]
struct H {
    pub p: X,
    pub w: I,
}
impl H {
    fn zero() -> Self {
        Self {
            p: vec([0.; 3]),
            w: iv(0.),
        }
    }
    fn mul(self, q: I) -> Self {
        Self {
            p: self.p * q,
            w: self.w * q,
        }
    }
    fn add(self, q: Self) -> Self {
        Self {
            p: self.p + q.p,
            w: self.w + q.w,
        }
    }
    fn q(self) -> X {
        self.p / self.w
    }
    fn at(self, d: Self, t: I) -> Self {
        self.mul(iv(1.) - t).add(d.mul(t))
    }
}
fn iso(u: Use<'_>) -> Option<[[f64; 2]; 2]> {
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(p),
        interval,
    } = u.geom()
    else {
        return None;
    };
    if p.weights().is_some()
        || p.domain() != *interval
        || !p.knot_vector().is_clamped()
        || p.degree() != 1
    {
        return None;
    }
    p.points().try_into().ok()
}
fn lifted(w: Face<'_>, o: X) -> Option<(Vec<[H; 3]>, [f64; 3])> {
    let m = w.surface().exact_net()?;
    let dom = m.domain();
    let b = w.uv_whole()?;
    if !std::ptr::eq(m, m.formula())
        || !(1..=16).contains(&m.degree(U))
        || m.degree(V) != 2
        || m.period(U).is_some()
        || m.period(V).is_some()
        || m.points().ncols() != 3
        || m.points().nrows() <= m.degree(U)
        || dom.intersect(b)? != b
        || !m.knot_vector(V).is_clamped()
        || !m.knot_vector(U).is_clamped()
        || dom.x_min() != 0.
        || dom.y_min() != 0.
        || (*m.knots(U).get(m.degree(U) + 1)?) != 1.
        || (*m.knots(U).get(m.degree(U) * 2)?) != 1.
        || (dom.x_max() > 1. && (*m.knots(U).get(2 * m.degree(U) + 1)?) <= 1.)
        || b.x_max() > 1.
        || dom.y_max() != 1.
    {
        return None;
    }
    let wt = m.weights()?;
    let hp = m.weighted_points()?;
    if !wt.points().iter().all(|&x| x > 0. && x.is_finite()) {
        return None;
    }
    let h: Vec<[H; 3]> = (0..=m.degree(U))
        .map(|i| {
            stencil(|j| {
                Some({
                    let a = iv(*wt.get(i, j)?);
                    H {
                        p: relative(*hp.get(i, j)?, o, a),
                        w: a,
                    }
                })
            })
        })
        .collect::<Option<_>>()?;
    if b.y_max() == 1. {
        return Some((h, [1.; 3]));
    }
    if m.degree(U) != 7
        || w.loops().len() != 1
        || !w.loops().next()?.record().is_outer(w.surface())?
    {
        return None;
    }
    let mut ends = [None; 2];
    let mut top = None;
    let mut foot = false;
    let mut groups = 0;
    for u in w.uses() {
        groups += 1;
        if let Some([mut a, mut b]) = iso(u) {
            if a[1] > b[1] {
                std::mem::swap(&mut a, &mut b);
            }
            if a[1] == 0. && b[1] == 0. && a[0].min(b[0]) == 0. && a[0].max(b[0]) == 1. {
                foot = true;
                continue;
            }
            if a[0] != b[0] || a[1] != 0. || b[1] <= 0. || !(a[0] == 0. || a[0] == 1.) {
                return None;
            }
            *ends.get_mut(usize::from(a[0] == 1.))? = Some(b[1]);
        } else {
            let UseGeom::Pcurve {
                curve: Curve2::Nurbs(p),
                interval,
            } = u.geom()
            else {
                return None;
            };
            if p.weights().is_some()
                || p.domain() != *interval
                || !p.knot_vector().is_clamped()
                || p.degree() != 2
            {
                return None;
            }
            let mut c: [[f64; 2]; 3] = p.points().try_into().ok()?;
            if c[0][0] > c[2][0] {
                c.reverse();
            }
            if c.map(|p| p[0]) != [0., 0.5, 1.] {
                return None;
            }
            top = Some(c.map(|p| p[1]));
        }
    }
    if groups != 4 {
        return None;
    }
    let t = top?;
    if !foot || !t.iter().all(|p| *p > 0. && *p <= 1.) || t[0] != ends[0]? || t[2] != ends[1]? {
        return None;
    }
    let q = t.map(iv);
    let mut out = vec![[H::zero(); 3]; 12];
    for (i, p) in h.into_iter().enumerate() {
        for j in 0..3 {
            for k in 0..3 {
                let r = iv(choose(7, i) * choose(2, j) * choose(2, k)) / iv(choose(11, i + j + k));
                let z = &mut *out.get_mut(i + j + k)?;
                let a = p[0].at(p[1], *q.get(j)?);
                let b = p[1].at(p[2], *q.get(j)?);
                z[0] = z[0].add(p[0].mul(r));
                z[1] = z[1].add(a.mul(r));
                z[2] = z[2].add(a.at(b, *q.get(k)?).mul(r));
            }
        }
    }
    Some((out, t))
}
fn mid(v: X) -> Option<X> {
    Some(
        v.map(scx_num::interval::Ivl::mid)
            .normalized()?
            .as_vec()
            .map(iv),
    )
}
fn clip(p: [H; 3], s: I) -> [H; 3] {
    let a = p[0].at(p[1], s);
    let b = p[1].at(p[2], s);
    [p[0], a, a.at(b, s)]
}
fn gap(p: [H; 3], q: [H; 3]) -> Option<f64> {
    let mut worst = 0f64;
    for k in 0usize..=4 {
        let mut h = vec([0.; 3]);
        let mut z = iv(0.);
        for i in k.saturating_sub(2)..=k.min(2) {
            let j = k - i;
            let w = iv(choose(2, i) * choose(2, j));
            h = h + (p.get(i)?.p * q.get(j)?.w - q.get(j)?.p * p.get(i)?.w) * w;
            z = z + p.get(i)?.w * q.get(j)?.w * w;
        }
        if z.lo <= 0. {
            return None;
        }
        let upper = (h.norm() / z).hi;
        if !upper.is_finite() {
            return None;
        }
        worst = worst.max(upper);
    }
    Some(worst)
}

/// Leave every caller-limited grant to the ordinary walk. With a full
/// grant both orders together may use at most 1/256 of what is left
/// (at most 65,536 units). A failed charge ends only this proof.
pub(super) fn separate(
    a: Face<'_>,
    b: Face<'_>,
    edge: scx_brep::EdgeId,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if budget.limit() < super::PAIR_WORK {
        return None;
    }
    let mut trial = Budget::new(budget.remaining() / 256);
    let result = prove(a, b, edge, limit, &mut trial, stop).or_else(|| {
        if trial.remaining() == 0 {
            return None;
        }
        prove(b, a, edge, limit, &mut trial, stop)
    });
    budget.record(trial.used().min(trial.limit()));
    result.map(|_| ())
}

fn prove(
    w: Face<'_>,
    f: Face<'_>,
    shared: scx_brep::EdgeId,
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let m = w.surface().exact_net()?;
    let g = f.surface().exact_net()?;
    let dom = g.domain();
    if m.degree(V) != 2
        || m.points().ncols() != 3
        || m.points().nrows() <= m.degree(U)
        || g.points().nrows() < 8
        || !std::ptr::eq(g, g.formula())
        || g.degree(U) != 7
        || g.degree(V) != 2
        || g.period(U).is_some()
        || g.period(V).is_some()
        || g.points().ncols() != 3
        || !g.knot_vector(V).is_clamped()
        || !g.knot_vector(U).is_clamped()
        || dom.y_min() != 0.
        || dom.y_max() != 1.
    {
        return None;
    }
    stop.check().ok()?;
    budget.charge(m.points().points().len() as u64).ok()?;
    budget.charge(g.points().points().len() as u64).ok()?;
    let uv = f.uv_whole()?;
    if dom.intersect(uv)? != uv {
        return None;
    }
    let edge = f.uses().find(|t| t.edge().id() == shared)?;
    if edge.edge().fins().len() != 2 || super::seam(edge.edge(), w) || super::seam(edge.edge(), f) {
        return None;
    }
    let EdgeShape::Curve {
        curve: Curve::Nurbs(p),
        interval,
    } = edge.edge().shape()
    else {
        return None;
    };
    if p.degree() != 2
        || p.points().len() != 3
        || !p.knot_vector().is_clamped()
        || p.domain() != *interval
    {
        return None;
    }
    let [a, b, c]: [X; 3] = <[[_; 3]; 3]>::try_from(p.points()).ok()?.map(vec);
    let mut n = mid((b - a).cross(c - b))?;
    let y = mid(c - a)?;
    let (row, _) = lifted(w, a)?;
    // Pick the sign from the whole patch. The first pole can itself
    // be on the joint. The following interval checks prove the choice.
    let heights = row.iter().flatten().map(|z| z.q().dot(n)).reduce(I::hull)?;
    if !heights.is_finite() {
        return None;
    }
    if heights.hi > -heights.lo {
        n = -n;
    }
    let mut bound = 0f64;
    let mut advance = 0f64;
    for z in row.iter().flatten() {
        let x = z.q();
        let d = x.dot(n);
        let v = (x - (c - a)).dot(y);
        if !d.is_finite() || !v.is_finite() {
            return None;
        }
        bound = bound.max(d.hi);
        advance = advance.max(v.hi);
    }
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(trace),
        interval: piece,
    } = edge.geom()
    else {
        return None;
    };
    if piece != interval || trace.domain() != *piece {
        return None;
    }
    let [[u, lo], [u1, hi]] = iso(edge)?;
    if u != u1 || lo != 0. || hi <= 0. || hi > 1. || u < dom.x_min() || u > dom.x_max() {
        return None;
    }
    let gt = g.weights()?;
    let gp = g.weighted_points()?;
    let len = gt.nrows();
    let knots = g.knots(U);
    if (len - 1) % 7 != 0 || !gt.points().iter().all(|&x| x > 0. && x.is_finite()) {
        return None;
    }
    let mut first = None;
    let mut cosine = 1f64;
    let rows = |i: usize| {
        stencil(|j| {
            Some({
                let w = iv(*gt.get(i, j)?);
                H {
                    p: relative(*gp.get(i, j)?, a, w),
                    w,
                }
            })
        })
    };
    for i in (0..len - 1).step_by(7) {
        budget.charge(1).ok()?;
        stop.check().ok()?;
        let l = *knots.get(i + 7)?;
        let r = *knots.get(i + 8)?;
        if !(l < r && r == (*knots.get(i + 14)?)) {
            return None;
        }
        if r < uv.x_min() || l > uv.x_max() {
            continue;
        }
        let mut part: [[H; 3]; 8] = stencil(|k| rows(i + k))?;
        if l > u || r < u {
            if !part.iter().flatten().all(|z| z.q().dot(n).lo > bound) {
                return None;
            }
            continue;
        }
        if first.is_some() {
            return None;
        }
        let rev = u > uv.mid().x;
        if rev {
            part.reverse();
        }
        let t = if rev {
            (iv(r) - iv(u)) / (iv(r) - iv(l))
        } else {
            (iv(u) - iv(l)) / (iv(r) - iv(l))
        };

        let leak = if rev {
            iv(uv.x_max()) - iv(u)
        } else {
            iv(u) - iv(uv.x_min())
        };
        if leak.hi > 0. {
            let j = f
                .surface()
                .jet1_over(scx_num::extent2d::Extent2d::from_bounds(
                    if rev { u } else { uv.x_min() },
                    0.,
                    if rev { uv.x_max() } else { u },
                    1.,
                )?)?;
            let ex = (iv(leak.hi) * j.su.norm()).hi;
            if !ex.is_finite() {
                return None;
            }
            bound = (iv(bound) + iv(ex)).hi;
        }
        for k in 1..8 {
            for h in 0..8 - k {
                for j in 0..3 {
                    *part.get_mut(h)?.get_mut(j)? =
                        (*part.get(h)?.get(j)?).at(*part.get(h + 1)?.get(j)?, t);
                }
            }
        }
        let start = part[0];
        first = Some(start);
        let extent = start.map(H::q).into_iter().reduce(hull)?;
        for item in part.iter().skip(1) {
            for j in 0..3 {
                let d = *item.get(j)?;
                let s = *start.get(j)?;
                let dw = d.w - s.w;
                let v = d.p - s.p - extent * dw;
                let rate = v.dot(n) / v.norm();
                if !rate.is_finite() {
                    return None;
                }
                cosine = cosine.min(rate.lo);
            }
        }
    }
    let start = first?;
    if cosine <= 0. {
        return None;
    }
    let crossing =
        (iv(bound) - iv(start.iter().map(|z| z.q().dot(n).lo).fold(0., f64::min))) / iv(cosine);
    let pw = p.weights()?;
    if !pw.iter().all(|w| *w > 0. && w.is_finite()) {
        return None;
    }
    let pp = p.weighted_points()?;
    let q = stencil(|i| {
        Some({
            let w = iv(*pw.get(i)?);
            H {
                p: relative(*pp.get(i)?, a, w),
                w,
            }
        })
    })?;
    let err = gap(clip(start, iv(hi)), q)?;
    let mut result = crossing + iv(err);
    if hi < 1. {
        let d = start[1].at(start[2], iv(hi));
        let edge = clip(start, iv(hi))[2].q();
        let mut decay = iv(1.);
        for z in [d, start[2]] {
            let v = z.q() - edge;
            let r = v.dot(y) / v.norm();
            if r.lo <= 0. || !r.is_finite() {
                return None;
            }
            decay = iv(decay.lo.min(r.lo));
        }
        result = result
            + iv(
                (iv(advance) + crossing * y.norm() - (edge - (c - a)).dot(y))
                    .hi
                    .max(0.),
            ) / decay;
    }
    (result.is_finite() && result.hi <= limit).then_some(result.hi)
}
#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeId, EdgeUse, FaceRecord, LoopRecord, RegionId,
        ShellRecord, VertexId, VertexRecord,
    };
    use scx_num::{extent1d::Extent1d, frame::Sense, vector3d::Point3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;

    fn knots(degree: usize) -> KnotVector {
        KnotVector::new(
            degree,
            [0., 1.]
                .into_iter()
                .flat_map(|x| core::iter::repeat_n(x, degree + 1))
                .collect(),
        )
        .unwrap()
    }
    fn curve(points: Vec<[f64; 3]>) -> Curve {
        let n = points.len();
        Curve::Nurbs(
            NurbsCurve::new(knots(n - 1), points, Some(vec![1.; n]))
                .unwrap()
                .into(),
        )
    }
    // Both patches start at (0,v,v(1-v)). The first continues along x.
    // The second has x=-u or x=u(2u-1), with extra height u(3/4-u).
    // Only the latter crosses, at u=3/4 and x=3/8.
    fn sheets(turn: bool) -> (Brep, EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertex = |d: &mut Draft, p: [f64; 3]| {
            d.add_vertex(VertexRecord::new(Point3::from_array(p)))
                .unwrap()
        };
        let range = Extent1d::new(0., 1.).unwrap();
        let edge = |d: &mut Draft, points, ends: [VertexId; 2]| {
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve(points),
                    interval: range,
                },
                ends,
            ))
            .unwrap()
        };
        let profile = |x, z| [[x, 0., z], [x, 0.5, z + 0.5], [x, 1., z]];
        let [a, _, b] = profile(0., 0.);
        let ends = [a, b].map(|p| vertex(&mut d, p));
        let shared = edge(&mut d, profile(0., 0.).to_vec(), ends);
        for degree in [1, 7] {
            let at = |i: usize| {
                if degree == 1 {
                    let mut r = profile(i as f64, 0.);
                    r.reverse();
                    return r;
                }
                let u = i as f64 / 7.;
                let square = u * (i as f64 - 1.) / 6.;
                profile(if turn { 2. * square - u } else { -u }, 0.75 * u - square)
            };
            let rows = (0..=degree).flat_map(at).collect();
            let net = Net::new(degree + 1, 3, rows).unwrap();
            let weights = Net::new(degree + 1, 3, vec![1.; 3 * (degree + 1)]).unwrap();
            let surface = Surface::Nurbs(
                NurbsSurface::new(knots(degree), knots(2), net, Some(weights))
                    .unwrap()
                    .into(),
            );
            let [p, _, q] = at(degree);
            let [r, s] = [p, q].map(|p| vertex(&mut d, p));
            let mut ends = ends;
            if degree == 1 {
                ends.reverse();
            }
            let bottom = edge(
                &mut d,
                (0..=degree).map(|i| at(i)[0]).collect(),
                [ends[0], r],
            );
            let top = edge(
                &mut d,
                (0..=degree).map(|i| at(i)[2]).collect(),
                [ends[1], s],
            );
            let end = edge(&mut d, at(degree).to_vec(), [r, s]);
            let mut uses = Vec::new();
            for (id, reverse, start, finish) in [
                (bottom, false, [0., 0.], [1., 0.]),
                (end, false, [1., 0.], [1., 1.]),
                (top, true, [0., 1.], [1., 1.]),
                (shared, true, [0., 0.], [0., 1.]),
            ] {
                let flip = id == shared && degree == 1;
                let sense = if reverse == flip {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let line = NurbsCurve::new(
                    knots(1),
                    if flip {
                        vec![finish, start]
                    } else {
                        vec![start, finish]
                    },
                    None,
                )
                .unwrap();
                uses.push(EdgeUse::new(
                    id,
                    sense,
                    UseGeom::Pcurve {
                        curve: Curve2::Nurbs(line.into()),
                        interval: range,
                    },
                ));
            }

            d.add_face(FaceRecord::new(
                surface,
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        }
        (d.finish(&doc).map_err(|e| e.cause).unwrap().0, shared)
    }
    #[test]
    fn a_quadratic_joint_cannot_hide_a_return_through_the_first_patch() {
        for fold in [false, true] {
            let (body, edge) = sheets(fold);
            let mut faces = body.faces();
            let a = faces.next().unwrap();
            let b = faces.next().unwrap();
            let stop = Stop::new();
            let r = prove(a, b, edge, 1e-5, &mut Budget::unlimited(), &stop);
            assert_eq!(r.is_some(), !fold);
            assert!(prove(a, b, edge, 1e-5, &mut Budget::new(0), &stop).is_none());
            let doc = Document::with_resolution(body.resolution());
            let found = crate::faces_cross(
                &body,
                &mut Cx::new(
                    &doc,
                    &Settings::new(),
                    &mut Scratch::default(),
                    &stop,
                    &NoTrace,
                ),
            )
            .unwrap();
            if fold {
                assert!(
                    found
                        .list
                        .iter()
                        .any(|e| matches!(e, crate::Finding::FacesCross { .. })),
                    "{found:?}"
                );
            } else {
                assert!(
                    found.list.is_empty() && found.undecided.is_empty(),
                    "{found:?}"
                );
            }
        }
    }
    // The first patch has x=u, y=1/2+a*u-v, z=y(1-y). Keep
    // 0 <= v <= q(u) = 1/2-u(1-u)/4, so it only shares 0 <= y <= 1/2
    // with the second. Its other side is the graph y=a*u+u(1-u)/4.
    // The second has y=v and extra height u*(5/8-v). In the turning
    // case it crosses at y=5/8 for x>1/4, beyond the shared endpoint.
    fn trimmed_sheets(turn: bool) -> (Brep, EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertex = |d: &mut Draft, p| {
            d.add_vertex(VertexRecord::new(Point3::from_array(p)))
                .unwrap()
        };
        let range = Extent1d::new(0., 1.).unwrap();
        let edge = |d: &mut Draft, points, ends| {
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve(points),
                    interval: range,
                },
                ends,
            ))
            .unwrap()
        };
        let arc = |lo: f64, hi: f64| {
            vec![
                [0., lo, lo * (1. - lo)],
                [0., (lo + hi) / 2., (lo + hi) / 2. - lo * hi],
                [0., hi, hi * (1. - hi)],
            ]
        };
        let start = vertex(&mut d, [0., 0., 0.]);
        let middle = vertex(&mut d, [0., 0.5, 0.25]);
        let shared = edge(&mut d, arc(0., 0.5), [start, middle]);
        let a = if turn { 0.5 } else { 0. };
        for first in [true, false] {
            let at = |i: usize| {
                let u = i as f64 / 7.;
                let square = u * (i as f64 - 1.) / 6.;
                if first {
                    let y = 0.5 + a * u;
                    let z = 0.25 - a * a * square;
                    [
                        [u, y, z],
                        [u, y - 0.5, z + y - 0.5],
                        [u, y - 1., z + 2. * y - 2.],
                    ]
                } else {
                    let x = if turn { 2. * square - u } else { -u };
                    [
                        [x, 0., 0.625 * u],
                        [x, 0.5, 0.5 + 0.125 * u],
                        [x, 1., -0.375 * u],
                    ]
                }
            };
            let surface = Surface::Nurbs(
                NurbsSurface::new(
                    knots(7),
                    knots(2),
                    Net::new(8, 3, (0..8).flat_map(at).collect()).unwrap(),
                    Some(Net::new(8, 3, vec![1.; 24]).unwrap()),
                )
                .unwrap()
                .into(),
            );
            let (left, right) = if first {
                (middle, start)
            } else {
                (start, vertex(&mut d, [0., 1., 0.]))
            };
            let [p, m, q] = at(7);
            let end_curve = if first {
                let mid = std::array::from_fn(|i| (p[i] + m[i]) * 0.5);
                let last = std::array::from_fn(|i| (p[i] + 2. * m[i] + q[i]) * 0.25);
                [p, mid, last]
            } else {
                [p, m, q]
            };
            let bottom_right = vertex(&mut d, p);
            let top_right = vertex(&mut d, end_curve[2]);
            let bottom = edge(
                &mut d,
                (0..8).map(|i| at(i)[0]).collect(),
                [left, bottom_right],
            );
            let end = edge(&mut d, end_curve.to_vec(), [bottom_right, top_right]);
            // Degree-four Bernstein coefficients of the graph along q.
            let (top_curve, trim) = if first {
                let c = a + 0.25;
                let path = (0..=4)
                    .map(|k| {
                        let i = f64::from(k);
                        let u = i / 4.;
                        let u2 = u * (i - 1.) / 3.;
                        let u3 = u2 * (i - 2.) / 2.;
                        let u4 = u3 * (i - 3.);
                        let y = c * u - 0.25 * u2;
                        [u, y, y - c * c * u2 + 0.5 * c * u3 - u4 / 16.]
                    })
                    .collect();
                (path, vec![[0., 0.5], [0.5, 0.375], [1., 0.5]])
            } else {
                ((0..8).map(|i| at(i)[2]).collect(), vec![[0., 1.], [1., 1.]])
            };
            let top = edge(&mut d, top_curve, [right, top_right]);
            let mut uses = vec![];
            let mut add = |id, sense, path: Vec<[f64; 2]>| {
                let p = NurbsCurve::new(knots(path.len() - 1), path, None).unwrap();
                uses.push(EdgeUse::new(
                    id,
                    sense,
                    UseGeom::Pcurve {
                        curve: Curve2::Nurbs(p.into()),
                        interval: range,
                    },
                ));
            };
            add(bottom, Sense::Forward, vec![[0., 0.], [1., 0.]]);
            add(
                end,
                Sense::Forward,
                vec![[1., 0.], [1., if first { 0.5 } else { 1. }]],
            );
            add(top, Sense::Reversed, trim);
            if first {
                add(shared, Sense::Forward, vec![[0., 0.5], [0., 0.]]);
            } else {
                let rest = edge(&mut d, arc(0.5, 1.), [middle, right]);
                add(rest, Sense::Reversed, vec![[0., 0.5], [0., 1.]]);
                add(shared, Sense::Reversed, vec![[0., 0.], [0., 0.5]]);
            }
            d.add_face(FaceRecord::new(
                surface,
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        }
        (d.finish(&doc).map_err(|e| e.cause).unwrap().0, shared)
    }

    #[test]
    fn a_quadratic_trim_and_a_crossing_beyond_the_short_edge() {
        for turn in [false, true] {
            let (body, edge) = trimmed_sheets(turn);
            let mut faces = body.faces();
            let w = faces.next().unwrap();
            let f = faces.next().unwrap();
            let (rows, trim) = lifted(w, vec([0.; 3])).unwrap();
            assert_eq!(rows.len(), 12);
            assert_eq!(trim, [0.5, 0.375, 0.5]);
            for u in [0., 0.25, 0.5, 0.75, 1.] {
                for s in [0., 0.25, 0.5, 1.] {
                    let mut p: Vec<_> = rows.iter().map(|&r| clip(r, iv(s))[2]).collect();
                    while p.len() > 1 {
                        p = p.windows(2).map(|r| r[0].at(r[1], iv(u))).collect();
                    }
                    let v = s * (0.5 - 0.25 * u * (1. - u));
                    let y = 0.5 + if turn { 0.5 * u } else { 0. } - v;
                    let point = p[0].q();
                    for (actual, expected) in
                        [point.x, point.y, point.z]
                            .into_iter()
                            .zip([u, y, y * (1. - y)])
                    {
                        assert!(
                            actual.lo <= expected && expected <= actual.hi,
                            "{u} {s} {actual:?} {expected}"
                        );
                    }
                }
            }
            let stop = Stop::new();
            assert_eq!(
                prove(w, f, edge, 1e-5, &mut Budget::unlimited(), &stop).is_some(),
                !turn
            );
            let doc = Document::with_resolution(body.resolution());
            let found = crate::faces_cross(
                &body,
                &mut Cx::new(
                    &doc,
                    &Settings::new(),
                    &mut Scratch::default(),
                    &stop,
                    &NoTrace,
                ),
            )
            .unwrap();
            if turn {
                assert!(
                    found.list.iter().any(
                        |e| matches!(e,crate::Finding::FacesCross{witness,..} if witness.y>0.5)
                    ),
                    "{found:?}"
                );
            } else {
                assert!(
                    found.list.is_empty() && found.undecided.is_empty(),
                    "{found:?}"
                );
            }
        }
    }

    #[test]
    fn both_orders_share_one_grant_and_leave_tight_walks_alone() {
        let stop = Stop::new();
        let cap = super::super::PAIR_WORK;
        for turn in [false, true] {
            let (body, edge) = trimmed_sheets(turn);
            let mut faces = body.faces();
            let a = faces.next().unwrap();
            let b = faces.next().unwrap();
            for (x, y) in [(a, b), (b, a)] {
                let attempt = |budget: &mut Budget| separate(x, y, edge, 1e-5, budget, &stop);
                let mut short = Budget::new(cap - 1);
                assert!(attempt(&mut short).is_none());
                assert_eq!(short.used(), 0);

                // Both nets have 24 controls. Even a single order
                // cannot finish with a joint share of 40 units.
                let mut busy = Budget::new(cap);
                busy.record(cap - 40 * 256);
                assert!(attempt(&mut busy).is_none());
                assert_eq!(busy.remaining(), 40 * 255);

                let mut full = Budget::new(cap);
                assert_eq!(attempt(&mut full).is_some(), !turn);
                assert!((1..=cap / 256).contains(&full.used()));
            }
        }
    }
}
