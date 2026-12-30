// Written for solidcorex. Apache-2.0.
//! Convex bounds for rational tensor patches with a quadratic section.
//! Each U span yields a cone of normals. Adjacent spans must jointly meet
//! the narrowness criterion of `curved_fold`. No claims about global injectivity.
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
    vector3d::Vec3,
};
use scx_nurbs_surface::{
    NurbsSurface,
    ParamAxis::{U, V},
};
type X = Vec3<I>;
fn iv(t: f64) -> I {
    I::from(t)
}
fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
fn mid(v: X) -> Vec3 {
    v.map(I::mid)
}
#[derive(Copy, Clone)]
struct Control {
    p: X,
    w: I,
}
fn inside(p: &[X], q: &[X]) -> Option<()> {
    let mut axis = Vec3::new(0., 0., 0.);
    for &v in p.iter().chain(q) {
        axis += mid(v) / mid(v).length();
    }
    if fit(p, q, axis).is_some() {
        return Some(());
    }
    // Seek a small convex combination of the unit directions.
    // This merely proposes a cone axis. Each candidate must pass
    // the same interval tests over every full control box.
    let mut arm = axis / ((p.len() + q.len()) as f64);
    for _ in 0..12 {
        let mut low = f64::INFINITY;
        let mut candidate = None;
        for &x in p.iter().chain(q) {
            let d = mid(x) / mid(x).length();
            let dot = arm.dot(d);
            if dot < low {
                low = dot;
                candidate = Some(d);
            }
        }
        let diff = candidate? - arm;
        let alpha = (-arm.dot(diff) / diff.dot(diff)).clamp(0., 1.);
        if alpha <= 0. || !alpha.is_finite() {
            return None;
        }
        arm += diff * alpha;
        if fit(p, q, arm).is_some() {
            return Some(());
        }
    }
    None
}
fn fit(p: &[X], q: &[X], axis: Vec3) -> Option<()> {
    let z = axis.normalized()?.as_vec().map(iv);
    let allowance = iv(0.54) * z.norm();
    // The dot-minus-scaled-length test is concave as a function
    // of the normal. Its minimum over a box is attained at a vertex.
    let pass = |v: X| z.dot(v).lo > (allowance * v.norm()).hi;
    p.iter()
        .chain(q)
        .all(|&d| {
            pass(d)
                || (0..8).all(|k| {
                    let get = |v: I, b| iv(if k & b == 0 { v.lo } else { v.hi });
                    pass(X::new(get(d.x, 1), get(d.y, 2), get(d.z, 4)))
                })
        })
        .then_some(())
}
fn span(
    active: &[Control],
    col: &mut [Control],
    normals: &mut Vec<X>,
    corrections: &mut Vec<X>,
) -> Option<()> {
    let width = col.len();
    let rows = active.chunks_exact(width);
    col.copy_from_slice(rows.clone().next()?);
    for row in rows.clone().skip(1) {
        for (r, v) in col.iter_mut().zip(row) {
            r.p = hull(r.p, v.p);
            r.w = r.w.hull(v.w);
        }
    }
    let image = col.iter().map(|v| v.p).reduce(hull)?;
    // Derivative of H/W, with W>0 and H=sum w_i P_i N_i. The U
    // derivative is a positive combination of corrected control steps.
    let mut steps = None;
    for (a, b) in active.iter().zip(active.iter().skip(width)) {
        let d = b.p - a.p + (a.p - image) * ((b.w - a.w) / b.w);
        let norm = mid(d).length();
        if !(norm > 0. && norm.is_finite()) {
            return None;
        }
        let d = d / iv(norm);
        steps = Some(steps.map_or(d, |v| hull(v, d)));
    }
    let x = steps?;
    // At fixed U, Sv lies in the cone of the two consecutive differences
    // of the rational U columns. Compare each to unweighted evaluation at
    // the same u by bounding the change of barycentric coefficients.
    // The control weight and the mean weight vary independently
    // inside the same enclosure.
    corrections.clear();
    corrections.extend(col.iter().map(|s| {
        let mean = s.w;
        (s.p - mid(s.p).map(iv)) * ((s.w - mean) / mean)
    }));
    let arrow = |i: usize| {
        let mut segment = rows.clone();
        let step = |r: &[Control]| Some(r.get(i + 1)?.p - r.get(i)?.p);
        let start = step(segment.next()?)?;
        let delta = segment.try_fold(start, |bounds, r| Some(hull(bounds, step(r)?)))?;
        Some(delta + *corrections.get(i + 1)? - *corrections.get(i)?)
    };
    // At fixed u, each nonempty quadratic v interval is a
    // rational Bezier arc. Its middle control is unchanged under
    // knot insertion. Either end is that side's neighbour or a
    // positive homogeneous blend of that neighbour and the middle
    // control. Thus the two Euclidean differences are nonnegative
    // multiples of adjacent column differences. The derivative
    // lies in their cone, even at a one-sided knot limit.
    normals.clear();
    for i in 0..width - 1 {
        normals.push(x.cross(arrow(i)?));
    }
    Some(())
}
// Split a quadratic section by its exact Bernstein derivative numerator.
// The two half-intervals share the same scaled normal at their junction.
fn halves([a, b, c]: [X; 3]) -> [[X; 3]; 2] {
    let x = (a + b) * iv(0.5);
    let y = (b + c) * iv(0.5);
    let m = (x + y) * iv(0.5);
    [[a, x, m], [m, y, c]]
}
struct Band<'a> {
    active: &'a [Control],
    normal: &'a [X],
}
impl Band<'_> {
    fn wedges(&self, cut: I) -> Option<[[X; 3]; 4]> {
        let width = self.normal.len() + 1;
        let w = |k: usize| {
            let mut rows = self.active.chunks_exact(width);
            let first = rows.next()?.get(k)?.w;
            rows.try_fold(first, |bounds, r| Some(bounds.hull(r.get(k)?.w)))
        };
        let (a, b, c) = (w(0)?, w(1)?, w(2)?);
        let (x, y) = (*self.normal.first()?, *self.normal.get(1)?);
        // For each fixed U, with positive column weights a,b,c the
        // derivative numerator /2 has Bernstein controls ab*x,
        // ac*(x+y)/2, bc*y, where x,y are successive column steps.
        // Cross each with the enclosed U derivative before combining.
        let [l, r] = if width == 3 {
            halves([x * (a * b), (x + y) * (iv(0.5) * a * c), y * (b * c)])
        } else {
            let d = w(3)?;
            let z = *self.normal.get(2)?;
            let v = iv(1.) - cut;
            // In homogeneous coordinates, insert the simple knot:
            // M=(1-cut)*B+cut*C. The two pieces are ABM and MCD.
            [
                [
                    x * (a * b),
                    (x * (b * v) + (x + y) * (c * cut)) * (a * iv(0.5)),
                    y * (b * c * cut),
                ],
                [
                    y * (b * c * v),
                    ((y + z) * (b * v) + z * (c * cut)) * (d * iv(0.5)),
                    z * (c * d),
                ],
            ]
        };
        let [x, y] = halves(l);
        let [z, t] = halves(r);
        Some([x, y, z, t])
    }
}
// With a positive basis in U the whole section at any V projects
// between its extreme projected rows. Require monotonicity on each
// row and a gap wider than the zone between non-neighbouring bands.
fn separated(a: &Band<'_>, b: &Band<'_>, width: usize, cut: I, zone: f64) -> Option<()> {
    let o = a.active.first()?.p;
    let axis = mid(a.active.get(width - 1)?.p - o)
        .normalized()?
        .as_vec()
        .map(iv);
    let mut bounds: Option<[I; 3]> = None;
    for row in a
        .active
        .chunks_exact(width)
        .chain(b.active.chunks_exact(width))
    {
        let mut y = [(iv(0.), iv(0.)); 4];
        let mut prev = None;
        for (c, v) in row.iter().zip(&mut y) {
            let z = axis.dot(c.p - o);
            if prev.is_some_and(|p: I| p.hi >= z.lo) {
                return None;
            }
            prev = Some(z);
            *v = (z * c.w, c.w);
        }
        let mix = |a: (I, I), b: (I, I), t: I| {
            (a.0 * (iv(1.) - t) + b.0 * t, a.1 * (iv(1.) - t) + b.1 * t)
        };
        let h = iv(0.5);
        let (x, m, z) = if width == 3 {
            let x = mix(y[0], y[1], h);
            let z = mix(y[1], y[2], h);
            (x, mix(x, z, h), z)
        } else {
            (y[1], mix(y[1], y[2], cut), y[2])
        };
        let side = |v: (I, I), t: (I, I)| mix(mix(v, t, h), mix(t, m, h), h);
        let f = [side(y[0], x), m, side(*y.get(width - 1)?, z)].map(|(v, w)| v / w);
        bounds = Some(bounds.map_or(f, |old| {
            [old[0].hull(f[0]), old[1].hull(f[1]), old[2].hull(f[2])]
        }));
    }
    let [x, m, z] = bounds?;
    let gap = (axis.norm() * iv(zone)).hi;
    ((m - x).lo > gap && (z - m).lo > gap).then_some(())
}
fn adjacent(
    a: &Band<'_>,
    b: &Band<'_>,
    cut: Option<I>,
    zone: f64,
    budget: &mut Budget,
) -> Option<()> {
    if inside(a.normal, b.normal).is_some() {
        return Some(());
    }
    let cut = cut?;
    let width = a.normal.len() + 1;
    budget
        .charge((a.active.len() + b.active.len()) as u64)
        .ok()?;
    let p = a.wedges(cut)?;
    let q = b.wedges(cut)?;
    for (a, b) in p.windows(2).zip(q.windows(2)) {
        inside(a.as_flattened(), b.as_flattened())?;
    }
    separated(a, b, width, cut, zone)
}

pub(super) fn narrow(
    n: &NurbsSurface<3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if n.degree(V) != 2 && n.degree(U) == 2 && std::ptr::eq(n, n.formula()) && n.weights().is_some()
    {
        stop.check().ok()?;
        budget.charge(n.points().points().len() as u64).ok()?;
        return narrow(&n.swapped(), zone, budget, stop);
    }
    if !std::ptr::eq(n, n.formula()) || n.degree(V) != 2 || n.period(V).is_some() {
        return None;
    }
    let width = n.points().ncols();
    let d = n.degree(U);

    let k = n.knots(U);
    let len = n.points().nrows();
    if !(d > 0
        && zone.is_finite()
        && zone > 0.
        && d <= 32
        && n.knot_vector(V).is_clamped()
        && n.knots(V)
            .get(1..width + 2)?
            .windows(3)
            .all(|p| p.first() < p.last())
        && k.get(1..k.len() - 1)?
            .windows(d + 1)
            .all(|p| p.first() < p.last())
        && n.knot_vector(U).is_clamped())
    {
        return None;
    }
    let weights = n.weights()?;
    let h = n.weighted_points()?;
    if !weights.points().iter().all(|&w| w.is_finite() && w > 0.) {
        return None;
    }
    let mut p = Vec::with_capacity(n.points().points().len());
    for r in 0..len {
        stop.check().ok()?;
        for c in 0..width {
            let w = iv(*weights.get(r, c)?);
            let point = vec(*n.points().get(r, c)?);
            let actual = vec(*h.get(r, c)?) / w;
            p.push(Control {
                w,
                p: hull(point, actual),
            });
        }
    }
    let mut col = p.get(..width)?.to_vec();
    let mut corrections = Vec::with_capacity(width);
    let mut first = Vec::new();
    let mut prev = Vec::new();
    let mut v = Vec::new();
    let cut = match width {
        3 => Some(iv(0.5)),
        4 => {
            let k = n.knots(V);
            Some((iv(*k.get(3)?) - iv(*k.get(2)?)) / (iv(*k.get(4)?) - iv(*k.get(2)?)))
        }
        _ => None,
    };
    let mut leading = None;
    let mut last = None;
    let block = |i: usize| p.get((i - d) * width..(i + 1) * width);
    let pair = |a: usize, b: usize, x: &[X], y: &[X], budget: &mut Budget| {
        if !x.is_empty()
            && !y.is_empty()
            && adjacent(
                &Band {
                    active: block(a)?,
                    normal: x,
                },
                &Band {
                    active: block(b)?,
                    normal: y,
                },
                cut,
                zone,
                budget,
            )
            .is_some()
        {
            return Some(());
        }
        certify(n, a, b, zone, budget, stop)
    };
    for i in d..len {
        if k.get(i)? == k.get(i + 1)? {
            continue;
        }
        stop.check().ok()?;
        budget
            .charge((d as u64).saturating_mul(width.div_ceil(3) as u64))
            .ok()?;
        if span(block(i)?, &mut col, &mut v, &mut corrections).is_none() {
            v.clear();
        }
        if let Some(j) = last {
            pair(j, i, &prev, &v, budget)?;
        } else {
            first.clone_from(&v);
            leading = Some(i);
        }
        last = Some(i);
        std::mem::swap(&mut v, &mut prev);
    }
    let a = leading?;
    let b = last?;
    if n.period(U).is_some() || a == b {
        pair(b, a, &prev, &first, budget)?;
    }
    Some(())
}
// A non-periodic face can occupy a single complete Bezier cell of a
// larger net. Every use, including hole loops, must lie between the
// four exact knot lines. A proposed cell from uv_whole is only a guess.
// The convex box then encloses the bounded face, including any straight
// closing links. The proof does not apply to a different trim.
pub(super) struct Candidate<'a> {
    face: scx_brep::Face<'a>,
    axis: scx_nurbs_surface::ParamAxis,
    span: usize,
}
pub(super) fn candidate(face: scx_brep::Face<'_>) -> Option<Candidate<'_>> {
    let scx_surface::Surface::Nurbs(n) = face.surface() else {
        return None;
    };
    let n = n.as_ref();
    if !std::ptr::eq(n, n.formula())
        || n.weights().is_none()
        || n.period(U).is_some()
        || n.period(V).is_some()
    {
        return None;
    }
    let (a, len) = if n.degree(V) == 2 && n.points().ncols() == 3 {
        (U, n.points().nrows())
    } else if n.degree(U) == 2 && n.points().nrows() == 3 {
        (V, n.points().ncols())
    } else {
        return None;
    };
    let d = n.degree(a);
    if !(1..=16).contains(&d) || len <= d + 1 {
        return None;
    }
    let k = n.knots(a);
    let bounds = face.uv_whole()?;
    let (lo, hi) = match a {
        U => (bounds.x_min(), bounds.x_max()),
        V => (bounds.y_min(), bounds.y_max()),
    };
    if lo <= *k.get(d)? && hi >= *k.get(len)? {
        return None;
    }
    let mid = (lo + hi) * 0.5;
    let i = k.partition_point(|&x| x <= mid).checked_sub(1)?;
    let (lower, upper) = (*k.get(i)?, *k.get(i + 1)?);
    if i < d || i >= len || lower >= upper || hi - lo > 2. * (upper - lower) {
        return None;
    }
    Some(Candidate {
        face,
        axis: a,
        span: i,
    })
}
impl Candidate<'_> {
    pub(super) fn certified(&self, zone: f64, budget: &mut Budget, stop: &Stop) -> Option<()> {
        let (face, i, a) = (self.face, self.span, self.axis);
        let scx_surface::Surface::Nurbs(n) = face.surface() else {
            return None;
        };
        let n = n.as_ref();
        let b = if a == U { V } else { U };
        let d = n.degree(a);
        let k = n.knots(a);
        let (lower, upper) = (*k.get(i)?, *k.get(i + 1)?);
        let s = n.knots(b);
        if !n.knot_vector(a).is_clamped()
            || !n.knot_vector(b).is_clamped()
            || !k
                .get(1..k.len() - 1)?
                .windows(d + 1)
                .all(|p| p.first() < p.last())
        {
            return None;
        }
        if !face.record().is_bounded_region()? {
            return None;
        }
        stop.check().ok()?;
        let mut seen = false;
        for u in face.uses() {
            stop.check().ok()?;
            let geom = u.geom();
            let size = match geom {
                scx_brep::UseGeom::Pcurve {
                    curve: scx_curve::Curve2::Nurbs(p),
                    ..
                } => p.points().len(),
                _ => 1,
            };
            budget.charge((size as u64).saturating_mul(4)).ok()?;
            if !geom.stays(a, lower, true)
                || !geom.stays(a, upper, false)
                || !geom.stays(b, *s.get(2)?, true)
                || !geom.stays(b, *s.get(3)?, false)
            {
                return None;
            }
            seen = true;
        }
        if !seen {
            return None;
        }
        if a == U {
            certify(n, i, i, zone, budget, stop)
        } else {
            budget.charge(n.points().points().len() as u64).ok()?;
            certify(&n.swapped(), i, i, zone, budget, stop)
        }
    }
}

#[cfg(test)]
mod trim_tests {
    fn trimmed(face: scx_brep::Face<'_>, budget: &mut Budget, stop: &Stop) -> Option<()> {
        candidate(face)?.certified(1e-5, budget, stop)
    }
    use super::*;
    use scx_brep::{Brep, Document, FaceId};
    use scx_num::{frame::Frame, units::Length};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Surface;
    use std::sync::Arc;

    // The boundary stays on the block. Displace a single interior
    // pole to make one half turn back while the other remains straight.
    fn trimmed_block(width: f64, flipped: bool, back: bool) -> (Brep, FaceId) {
        let doc = Document::default();
        let size = if flipped {
            [1., width, 1.]
        } else {
            [width, 1., 1.]
        };
        let m = scx_testkit::bodies::made::block(&Frame::WORLD, size.map(Length::from_mm), &doc)
            .unwrap();
        let f = m.faces.top;
        let mut draft = m.body.into_draft();
        let mut p = Vec::new();
        for i in 0..5 {
            for j in 0..3 {
                let moved = i == if back { 1 } else { 3 } && j == 1;
                let x = 0.5 * f64::from(i) + if moved { 2. } else { 0. };
                let y = 0.5 * f64::from(j);
                let z = if moved { 1.01 } else { 1. };
                p.push(if flipped { [y, x, z] } else { [x, y, z] });
            }
        }
        let n = NurbsSurface::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 2., 2., 2.]).unwrap(),
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            Net::new(5, 3, p).unwrap(),
            Some(Net::new(5, 3, vec![1.; 15]).unwrap()),
        )
        .unwrap();
        let n = if flipped { n.swapped() } else { n };
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(n));
        let b = draft.finish(&doc).map_err(|x| x.cause).unwrap().0;
        (b, f)
    }
    #[test]
    fn exact_cell_includes_the_knot_but_not_one_more_ulp() {
        for flipped in [false, true] {
            for width in [1., 1f64.next_up(), 2.] {
                for back in [false, true] {
                    let (b, f) = trimmed_block(width, flipped, back);
                    let face = b.face(f).unwrap();
                    let stop = Stop::new();
                    assert_eq!(
                        trimmed(face, &mut Budget::unlimited(), &stop).is_some(),
                        !back && width <= 1.,
                        "{flipped} {width} {back} {:?}",
                        face.uv_whole()
                    );
                    assert!(trimmed(face, &mut Budget::new(1), &stop).is_none());
                    stop.set();
                    assert!(trimmed(face, &mut Budget::unlimited(), &stop).is_none());
                }
            }
        }
    }
    #[test]
    fn the_optional_scan_has_an_allowance_and_obeys_cancellation() {
        let (body, top) = trimmed_block(1., false, false);
        let face = body.face(top).unwrap();
        let Surface::Nurbs(net) = face.surface() else {
            unreachable!()
        };
        let stop = Stop::new();
        let try_it = |b: &mut Budget| super::super::separated(face, net, 1e-5, b, &stop);
        let mut tight = Budget::new(1);
        assert!(!try_it(&mut tight).unwrap());
        assert_eq!(tight.used(), 0);
        let mut enough = Budget::new(1 << 17);
        assert!(try_it(&mut enough).unwrap());
        assert!(enough.used() > 0 && enough.remaining() >= 1 << 16);
        stop.set();
        assert!(matches!(
            try_it(&mut Budget::unlimited()),
            Err(crate::CheckError::Cancelled)
        ));
    }
    #[test]
    fn a_restricted_proof_does_not_hide_the_return_after_a_trim_edit() {
        for flipped in [false, true] {
            for w in [1., 2., 1., 2.] {
                let (body, top) = trimmed_block(w, flipped, false);
                let mut b = Budget::unlimited();
                let found = super::super::run(&body, Some(&[top]), &mut b, &Stop::new()).unwrap();
                assert_eq!(found.list.is_empty() && found.undecided.is_empty(), w <= 1.);
            }
        }
    }
}

// Tighten the cone over one complete span without sampling its
// normals. tensor() retains the positive binomial factors of the
// inputs. Multiplication by ((1-u)+u) therefore sums adjacent
// coefficients, preserving the exact same vector polynomial.
// An omitted coefficient is exactly zero in both representations.
// Restore its position (tensor used swap_remove) before elevation.
fn elevate(normals: &[X], d: usize, budget: &mut Budget, stop: &Stop) -> Option<()> {
    let stationary = normals.len() + 1 == 18 * d;
    if d == 0 || d > 16 || (!stationary && normals.len() != 18 * d) {
        return None;
    }
    let mut row = normals.to_vec();
    if stationary {
        row.push(*row.get(5)?);
        *row.get_mut(5)? = vec([0.; 3]);
    }
    for _ in 0..4 {
        stop.check().ok()?;
        budget.charge(row.len() as u64).ok()?;
        let n = row.len();
        row.extend_from_within(n - 6..);
        // Keep the first and last rows. The loop is reversed so
        // both summands are from the preceding degree.
        for k in (6..n).rev() {
            let prev = *row.get(k - 6)?;
            let v = row.get_mut(k)?;
            *v = *v + prev;
        }
        let proved = if stationary {
            inside(row.get(..5)?, row.get(6..)?)
        } else {
            inside(&row, &[])
        };
        if proved.is_some() {
            return Some(());
        }
    }
    None
}

// A fold witness covers a disc of radius strictly greater than zone/2,
// in a slab of thickness less than zone. Restrict its two sheets to a
// concentric disc with radius between zone/2 and 3*zone/4. The union now
// has diameter < 2*zone. If the V tails are farther apart, the whole
// restricted witness would lie in one of the two overlapping bands.
// Prove one narrow normal cone on each band, including the overlap.
fn bands(
    n: &NurbsSurface<3>,
    end: usize,
    data: &[X],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let d = n.degree(U);
    let singular = data.len() + 1 == 18 * d;
    if !(1..=16).contains(&d)
        || (!singular && data.len() != 18 * d)
        || zone <= 0.
        || !zone.is_finite()
    {
        return None;
    }
    stop.check().ok()?;
    budget.charge((data.len() * 6) as u64).ok()?;
    let off = end.checked_sub(d)?;
    let w = n.weights()?;
    let stored = n.weighted_points()?;
    let origin = vec(*n.points().get(off, 0)?);
    let dir = mid(vec(*n.points().get(off, 2)?) - origin)
        .normalized()?
        .as_vec()
        .map(iv);
    let (a, b) = (iv(0.375), iv(0.625));
    let mut left = f64::NEG_INFINITY;
    let mut right = f64::INFINITY;
    for i in off..=end {
        let project = |j| {
            let wt = iv(*w.get(i, j)?);
            if wt.lo <= 0. || !wt.lo.is_finite() {
                return None;
            }
            let point = hull(vec(*n.points().get(i, j)?), vec(*stored.get(i, j)?) / wt);
            Some((dir.dot(point - origin), wt))
        };
        let row = [project(0)?, project(1)?, project(2)?];
        // Positive weights and ordered scalar controls give monotone
        // rational rows. At fixed V, the surface is a convex blend of
        // the rows, even when their weights differ.
        if !(row[0].0.hi < row[1].0.lo && row[1].0.hi < row[2].0.lo) {
            return None;
        }
        let value = |basis: [I; 3]| {
            let mass = [
                row[0].1 * basis[0],
                row[1].1 * basis[1],
                row[2].1 * basis[2],
            ];
            (mass[0] * row[0].0 + mass[1] * row[1].0 + mass[2] * row[2].0)
                / (mass[0] + mass[1] + mass[2])
        };
        let l = value([b * b, iv(2.) * a * b, a * a]);
        let r = value([a * a, iv(2.) * a * b, b * b]);
        if !(l.hi.is_finite() && r.lo.is_finite()) {
            return None;
        }
        left = left.max(l.hi);
        right = right.min(r.lo);
    }
    if (iv(right) - iv(left))
        .lo
        .partial_cmp(&(dir.norm() * iv(2.) * iv(zone)).hi)
        != Some(core::cmp::Ordering::Greater)
    {
        return None;
    }
    let floor = w
        .points()
        .get((off * 3)..((end + 1) * 3))?
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    split_cones(data, singular, floor, zone, budget, stop)
}

// Each row contains the degree-five Bernstein coefficients in V
// multiplied by their binomial factors. The positive factor in U
// is common to the row and can be left in place.
// Restrict the longitudinal Bernstein polynomial without changing
// the cone criterion: every child of this band must share ONE axis.
// Positive binomial factors are still present in the U direction.
fn refine_band(data: &[X], singular: bool, budget: &mut Budget, stop: &Stop) -> Option<()> {
    let count = (data.len() + usize::from(singular)) / 6;
    if !(2..=48).contains(&count) || count * 6 != data.len() + usize::from(singular) {
        return None;
    }
    let mut row = Vec::with_capacity(count * 6);
    if singular {
        row.push(vec([0.; 3]));
    }
    row.extend_from_slice(data);
    // For degree <=47 every binomial and intermediate integer fits
    // u64, and each binomial is exactly representable in binary64.
    let mut factor = 1u64;
    for i in 1..count {
        factor = factor * (count - i) as u64 / i as u64;
        for c in row.get_mut(6 * i..6 * (i + 1))? {
            *c = *c / iv(factor as f64);
        }
    }
    for _ in 0..2 {
        let n = row.len();
        stop.check().ok()?;
        budget.charge((n * count) as u64).ok()?;
        let mut next = vec![vec([0.; 3]); 2 * n];
        for (src, dst) in row
            .chunks_exact_mut(count * 6)
            .zip(next.chunks_exact_mut(count * 12))
        {
            stop.check().ok()?;
            for k in 0..count {
                let active = 6 * (count - k);
                dst.get_mut(k * 6..k * 6 + 6)?
                    .copy_from_slice(src.get(..6)?);
                let end = dst.len() - k * 6;
                dst.get_mut(end - 6..end)?
                    .copy_from_slice(src.get(active - 6..active)?);
                for i in 0..active - 6 {
                    let next = *src.get(i + 6)?;
                    let at = src.get_mut(i)?;
                    *at = (*at + next) * iv(0.5);
                }
            }
        }
        // Only the original stationary endpoint is a proved zero.
        if inside(next.get(usize::from(singular)..)?, &[]).is_some() {
            return Some(());
        }
        row = next;
    }
    None
}

mod integral;
fn split_cones(
    data: &[X],
    singular: bool,
    floor: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let mut controls = data.to_vec();
    if singular {
        controls.push(*data.get(5)?);
        *controls.get_mut(5)? = vec([0.; 3]);
    }
    if controls.is_empty() || !controls.len().is_multiple_of(6) {
        return None;
    }
    let mut side = Vec::with_capacity(controls.len());
    for reverse in [false, true] {
        side.clear();
        for (i, row) in controls.as_chunks::<6>().0.iter().enumerate() {
            let mut work = *row;
            if reverse {
                work.reverse();
            }
            for (j, item) in work.iter_mut().enumerate() {
                *item = *item / iv(binomial(5, j));
            }
            for level in 0..6 {
                if !(singular && reverse && i == 0 && level == 0) {
                    side.push(work[0]);
                }
                for j in 0..5 - level {
                    let next = *work.get(j + 1)?;
                    let q = work.get_mut(j)?;
                    *q = *q * iv(0.375) + next * iv(0.625);
                }
            }
        }
        inside(&side, &[])
            .or_else(|| {
                if singular {
                    None
                } else {
                    integral::clear(&side, floor, zone, budget, stop)
                }
            })
            .or_else(|| refine_band(&side, singular && reverse, budget, stop))?;
    }
    Some(())
}

fn certify(
    n: &NurbsSurface<3>,
    a: usize,
    b: usize,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let mut check = |form, fast| {
        stop.check().ok()?;
        let u = net(n, a, budget, form, fast)?;
        if a == b {
            return inside(&u, &u).or_else(|| {
                if fast {
                    bands(n, a, &u, zone, budget, stop)
                        .or_else(|| elevate(&u, n.degree(U), budget, stop))
                } else {
                    None
                }
            });
        }
        let v = net(n, b, budget, form, fast)?;
        inside(&u, &v)
    };
    // A single interval hull proves both representations at once.
    // Close to a stationary corner, combining their roundoff across
    // different rows may include impossible directions. In that case
    // certify each complete representation independently.
    // The majorant proof covers ordinary exponents cheaply. Retain
    // direct interval evaluation for extreme scales or cancellation.
    for fast in [true, false] {
        if check(Form::Both, fast).is_some()
            || (check(Form::Stored, fast).is_some() && check(Form::Euclidean, fast).is_some())
        {
            return Some(());
        }
    }
    None
}

#[derive(Copy, Clone)]
struct H {
    p: X,
    w: I,
}
impl H {
    fn delta(self, b: H) -> H {
        H {
            p: self.p - b.p,
            w: self.w - b.w,
        }
    }
    fn scale(self, d: f64) -> H {
        H {
            p: self.p * iv(d),
            w: self.w.times_point(d),
        }
    }
}
fn binomial(n: usize, i: usize) -> f64 {
    let mut b = 1usize;
    for h in 1..=i {
        b = b * (n + 1 - h) / h;
    }
    b as f64
}
#[derive(Copy, Clone)]
enum Form {
    Both,
    Stored,
    Euclidean,
}
// Centred coefficients with positive majorants. m bounds the absolute
// polynomial (sum of absolute monomials), r its uncertainty on the
// input box. For a product, m1*r2 + r1*m2 covers all perturbation
// terms, including the product of the two input errors.
#[derive(Clone, Copy, Default)]
struct Major {
    c: f64,
    m: f64,
    r: f64,
}
impl Major {
    fn read(x: I) -> Option<Self> {
        // Positive inputs of both majorants use at most 300 bits
        // of exponent. A product contains at most three such factors.
        const FLOOR: f64 = f64::from_bits((1023 - 300) << 52);
        const LIMIT: f64 = f64::from_bits((1023 + 300) << 52);
        let c = x.mid();
        let r = (x.hi - c).max(c - x.lo).next_up().max(FLOOR);
        let m = (c.abs() + r).next_up();
        if !(x.lo.is_finite() && x.hi.is_finite() && m <= LIMIT) {
            return None;
        }
        Some(Self { c, m, r })
    }
    fn write(self) -> I {
        // d<=16. In either convolution, each destination accumulates at
        // most 2d or 3(d+1) summands, with at most two sum operations
        // per summand. A monomial path in c, r or m thus passes through
        // fewer than 192 floating operations, including each product.
        // With positive factors in [2^-300, 2^300] and degree at most 3,
        // all nonzero majorants stay normal. A subnormal error on c is
        // also below EPSILON times its absolute majorant. Inflate by
        // more than twice the resulting gamma bound for both passes.
        let e = 1024. * f64::EPSILON;
        let delta = ((1. + e) * self.r + e * self.m).next_up();
        let lo = (self.c - delta).next_down();
        let hi = (self.c + delta).next_up();
        I::new(lo, hi)
    }
}
impl core::ops::Add for Major {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        Self {
            c: self.c + b.c,
            m: self.m + b.m,
            r: self.r + b.r,
        }
    }
}
impl core::ops::Sub for Major {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        Self {
            c: self.c - b.c,
            m: self.m + b.m,
            r: self.r + b.r,
        }
    }
}
impl core::ops::Mul for Major {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        Self {
            c: self.c * b.c,
            m: self.m * b.m,
            r: self.m * b.r + self.r * b.m,
        }
    }
}

// Exact tensor determinants for cells that fill whole Bezier patches.
// Let P=X/W be the rational surface in translated coordinates.
// W^3(P_u x P_v)= W(X_u x X_v)+X x (W_v X_u-W_u X_v).
// Form Bernstein coefficients with the positive binomial factors of
// each input; the omitted output scale and degrees are also positive.
fn net(
    n: &NurbsSurface<3>,
    end: usize,
    budget: &mut Budget,
    form: Form,
    fast: bool,
) -> Option<Vec<X>> {
    let d = n.degree(U);
    let k = n.knots(U);
    let start = end - d;
    if d > 16
        || n.points().ncols() != 3
        || k.get(start + 1..=end)?
            .iter()
            .any(|x| Some(x) != k.get(end))
        || k.get(end + 1..=end + d)?
            .iter()
            .any(|x| Some(x) != k.get(end + 1))
    {
        return None;
    }
    budget.charge(((d + 1) * (d + 1) * 4) as u64).ok()?;
    let w = n.weights()?;
    let stored = n.weighted_points()?;
    let pivot = *n.points().get(start, 2)?;
    let same = *n.points().get(start + 1, 2)? == pivot
        && w.get(start, 2) == w.get(start + 1, 2)
        && stored.get(start, 2) == stored.get(start + 1, 2);
    let row = |i: usize, j: usize| {
        let p = *n.points().get(start + i, j)?;
        let t = *stored.get(start + i, j)?;
        let w = *w.get(start + i, j)?;
        if !(w.is_finite() && w > 0.) {
            return None;
        }
        let component = |k: usize| -> Option<I> {
            let c = *pivot.get(k)?;
            let z = scx_num::eft::fma(-w, c, *t.get(k)?);
            let raw = I::new(z.next_down(), z.next_up());
            let xyz = (iv(*p.get(k)?) - iv(c)).times_point(w);
            Some(match form {
                Form::Stored => raw,
                Form::Euclidean => xyz,
                Form::Both => raw.hull(xyz),
            })
        };
        let local = [component(0)?, component(1)?, component(2)?];
        Some(H {
            p: X::from(local),
            w: iv(w),
        })
    };
    let mut h = Vec::new();
    for i in 0..=d {
        h.push([row(i, 0)?, row(i, 1)?, row(i, 2)?]);
    }
    if fast {
        tensor(&h, same, Major::read, Major::write)
    } else {
        tensor(&h, same, Some, core::convert::identity)
    }
}
fn tensor<T>(
    h: &[[H; 3]],
    same: bool,
    load: impl Fn(I) -> Option<T>,
    store: impl Fn(T) -> I,
) -> Option<Vec<X>>
where
    T: Copy
        + Default
        + core::ops::Add<Output = T>
        + core::ops::Sub<Output = T>
        + core::ops::Mul<Output = T>,
{
    let d = h.len().checked_sub(1)?;
    if d == 0 || d > 16 {
        return None;
    }
    let read = |q: H| {
        Some((
            Vec3::new(load(q.p.x)?, load(q.p.y)?, load(q.p.z)?),
            load(q.w)?,
        ))
    };
    let zero = Vec3::from([T::default(); 3]);
    let mut st = vec![[(zero, zero); 4]; 2 * d];
    let mut dv = Vec::new();
    for (i, row) in h.iter().enumerate() {
        let w = binomial(d, i);
        dv.push([
            read(row[1].delta(row[0]).scale(w))?,
            read(row[2].delta(row[1]).scale(w))?,
        ]);
    }
    for (i, rows) in h.windows(2).enumerate() {
        for (j, (&a, &b)) in rows.first()?.iter().zip(rows.last()?).enumerate() {
            // Coincident controls give an exact zero step in both
            // representations, including their common weight.
            if same && i == 0 && j == 2 {
                continue;
            }
            let a = read(b.delta(a).scale(binomial(d - 1, i) * binomial(2, j)))?;
            for (l, v) in dv.iter().enumerate() {
                for (k, &b) in v.iter().enumerate() {
                    let (s, t) = st.get_mut(i + l)?.get_mut(j + k)?;
                    *s = *s + a.0.cross(b.0);
                    *t = *t + a.0 * b.1 - b.0 * a.1;
                }
            }
        }
    }
    let mut dst = vec![[zero; 6]; 3 * d];
    for (i, row) in h.iter().enumerate() {
        for (j, point) in row.iter().enumerate() {
            let q = read(point.scale(binomial(d, i) * binomial(2, j)))?;
            for (l, t) in st.iter().enumerate() {
                for (k, &(x, y)) in t.iter().enumerate() {
                    let a = dst.get_mut(i + l)?.get_mut(j + k)?;
                    *a = *a + x * q.1 + q.0.cross(y);
                }
            }
        }
    }
    // Exactly coincident first two controls at v=max make just
    // the (0,5) coefficient zero. All the remaining coefficients must
    // still lie in one certified cone, including all one-sided limits.
    let mut out = dst.into_flattened();
    if same {
        out.swap_remove(5);
    }
    Some(out.into_iter().map(|q| q.map(&store)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    #[test]
    fn rational_sections_accept_ordered_rows_but_reject_a_return() {
        for n in [3usize, 4, 5, 8, 17, 64] {
            for back in [false, true] {
                let mut knots = vec![0.; 3];
                knots.extend((1..n - 2).map(|i| (i * i) as f64 / ((n - 2) * (n - 2)) as f64));
                knots.extend([1.; 3]);
                let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
                let v = KnotVector::new(2, knots).unwrap();
                let mut points = Vec::new();
                let mut weights = Vec::new();
                for i in [0., 1.] {
                    for j in 0..n {
                        let y = if back && j + 1 == n { -1. } else { j as f64 };
                        points.push([630000. + i, y - 220500., 693000. + y / 32.]);
                        weights.push(if j % 2 == 0 { 1. } else { 0.95 });
                    }
                }
                let s = NurbsSurface::new(
                    u,
                    v,
                    Net::new(2, n, points).unwrap(),
                    Some(Net::new(2, n, weights).unwrap()),
                )
                .unwrap();
                let stop = Stop::new();
                assert_eq!(
                    narrow(&s, 1e-5, &mut Budget::unlimited(), &stop).is_some(),
                    !back
                );
                assert!(narrow(&s, 1e-5, &mut Budget::new(0), &stop).is_none());
                stop.set();
                assert!(narrow(&s, 1e-5, &mut Budget::unlimited(), &stop).is_none());
            }
        }
    }
}
#[cfg(test)]
mod narrow_regression {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{CurvedFold, Net, PlanarFold, TrimSide};
    fn strip(h: f64, w: f64) -> NurbsSurface<3> {
        let mut pts = vec![];
        for i in [0., 1., 2., 3.] {
            for j in [0., 1., 2.] {
                pts.push([
                    i * 0.1,
                    j * w * 0.5 + if i == 2. { 1e-4 } else { 0. },
                    if j == 1. { h } else { 0. },
                ]);
            }
        }
        NurbsSurface::new(
            KnotVector::new(1, vec![0., 0., 1., 2., 3., 3.]).unwrap(),
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            Net::new(4, 3, pts).unwrap(),
            Some(Net::new(4, 3, vec![1.; 12]).unwrap()),
        )
        .unwrap()
    }
    #[test]
    fn a_graph_can_still_fold_inside_the_zone() {
        let zone = 1e-5;
        let stop = Stop::new();
        for h in [2., 0.1, 0.001] {
            for w in [0.1, 0.8, 2.] {
                let n = strip(h, w * zone);
                let mut b = Budget::unlimited();
                assert!(matches!(
                    n.planar_fold(zone, &mut |_| TrimSide::Inside, &stop, &mut b),
                    Ok(PlanarFold::NotPlanar)
                ));
                assert!(matches!(
                    n.curved_fold(zone, &mut |_| TrimSide::Inside, &stop, &mut b),
                    Ok(CurvedFold::Folds(_))
                ));
                for s in [&n, &n.swapped(), &n.reversed(V), &n.reversed(U)] {
                    assert!(narrow(s, zone, &mut b, &stop).is_none());
                }
            }
        }
    }
    #[test]
    fn a_roomy_bend_in_either_chart_is_clear() {
        let n = strip(0.7, 1.);
        let zone = 1e-5;
        let stop = Stop::new();
        for s in [&n, &n.swapped(), &n.reversed(V), &n.reversed(U)] {
            assert!(narrow(s, zone, &mut Budget::unlimited(), &stop).is_some());
            assert!(narrow(s, zone, &mut Budget::new(0), &stop).is_none());
        }
        stop.set();
        assert!(narrow(&n, zone, &mut Budget::unlimited(), &stop).is_none());
    }
}

#[cfg(test)]
mod major_tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    #[test]
    fn coefficient_enclosures_cover_direct_interval_convolution() {
        let mut seed = 187983776u32;
        for d in [1, 2, 3, 7, 11, 15, 16] {
            for exponent in [-310, -248, -50, 0, 50, 248] {
                let mut value = || {
                    seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    let x = (f64::from(seed) / 4_294_967_296. - 0.5)
                        * scx_num::fmath::powi(2., exponent);
                    let delta = if seed.is_multiple_of(3) {
                        x.abs() * 0.03
                    } else {
                        0.0
                    };
                    I::new((x - delta).next_down(), (x + delta).next_up())
                };
                let h: Vec<_> = (0..=d)
                    .map(|_| {
                        std::array::from_fn(|_| H {
                            p: X::new(value(), value(), value()),
                            w: value(),
                        })
                    })
                    .collect();
                let direct = tensor(&h, false, Some, core::convert::identity).unwrap();
                let fast = tensor(&h, false, Major::read, Major::write).unwrap();
                assert_eq!(fast.len(), direct.len());
                for (p, q) in fast.iter().zip(&direct) {
                    for (a, b) in [(p.x, q.x), (p.y, q.y), (p.z, q.z)] {
                        assert!(a.lo <= b.lo && a.hi >= b.hi, "{d} {exponent} {a:?} {b:?}");
                    }
                }
            }
        }
        assert!(Major::read(iv(f64::MAX)).is_none());
        assert!(Major::read(iv(f64::INFINITY)).is_none());
    }
    #[test]
    fn stationary_corner_does_not_hide_a_return_on_the_other_side() {
        for d in [3usize, 7, 11, 16] {
            for turn in [false, true] {
                let mut points = Vec::new();
                let mut weights = Vec::new();
                for i in 0..=d {
                    for j in 0..=2 {
                        let x = if i == 1 && j == 2 {
                            0
                        } else if turn && i == d && j == 0 {
                            d - 2
                        } else {
                            i
                        };
                        points.push([
                            630000. + x as f64,
                            -220500. + f64::from(j),
                            693000. + f64::from(j) * 0.1,
                        ]);
                        weights.push(if j == 1 { 0.85 } else { 1. });
                    }
                }
                let s = NurbsSurface::new(
                    KnotVector::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap(),
                    KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                    Net::new(d + 1, 3, points).unwrap(),
                    Some(Net::new(d + 1, 3, weights).unwrap()),
                )
                .unwrap();
                for fast in [true, false] {
                    let mut b = Budget::unlimited();
                    let p = net(&s, d, &mut b, Form::Both, fast).unwrap();
                    assert_eq!(inside(&p, &p).is_some(), !turn);
                }
                let stop = Stop::new();
                assert_eq!(
                    narrow(&s, 1e-5, &mut Budget::unlimited(), &stop).is_some(),
                    !turn
                );
                assert!(narrow(&s, 1e-5, &mut Budget::new(1), &stop).is_none());
                stop.set();
                assert!(narrow(&s, 1e-5, &mut Budget::unlimited(), &stop).is_none());
            }
        }
    }
}
// On an isoparametric end of a rational quadratic strip the normal
// numerator restricts to the corresponding final Bernstein column.
// Each coefficient has a strictly positive scale. Certify the same
// open half-space for all of them, including both one-sided limits at
// a knot. At a stationary corner a missing coefficient requires
// proof from the trim that only an edge endpoint can reach it.
pub(crate) fn boundary(
    first_only_at_end: bool,
    n: &NurbsSurface<3>,
    side: scx_nurbs_surface::Boundary,
    low: f64,
    high: f64,
    meets: impl Fn(X) -> bool,
    budget: &mut Budget,
) -> Option<()> {
    use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
    if !std::ptr::eq(n, n.formula()) {
        return None;
    }
    // The exact chart operations transpose or reverse both stored
    // representations. The varying parameter and its range do not
    // change. Each axis exchange or reversal flips the normal sign.
    let other;
    let (n, sign) = match side {
        VMax => (n, 1.),
        VMin | UMax | UMin => {
            let size = n.points().points().len() as u64;
            budget
                .charge(if matches!(side, UMin) {
                    size.saturating_mul(2)
                } else {
                    size
                })
                .ok()?;
            let (value, sgn) = match side {
                UMin => (n.swapped().reversed(V), 1.),
                UMax => (n.swapped(), -1.),
                VMin => (n.reversed(V), -1.),
                VMax => return None,
            };
            other = value;
            (&other, sgn)
        }
    };
    let d = n.degree(U);
    let len = n.points().nrows();
    let k = n.knots(U);
    if !std::ptr::eq(n, n.formula())
        || n.weights().is_none()
        || n.period(U).is_some()
        || n.period(V).is_some()
        || !n.knot_vector(U).is_clamped()
        || !n.knot_vector(V).is_clamped()
        || n.degree(V) != 2
        || n.points().ncols() != 3
        || !(1..=16).contains(&d)
        || !(*k.get(d)? <= low && low <= high && high <= *k.get(len)?)
        || !k
            .get(1..k.len() - 1)?
            .windows(d + 1)
            .all(|p| p.first() < p.last())
    {
        return None;
    }
    budget.charge(len as u64).ok()?;
    let mut seen = false;
    for i in d..len {
        let (start, end) = (*k.get(i)?, *k.get(i + 1)?);
        if start == end || end < low || start > high {
            continue;
        }
        let mut check = |form| {
            let rows = net(n, i, budget, form, true)?;
            // tensor() omits exactly the (0,5) coefficient when
            // the first two poles agree in both representations
            // and weights. swap_remove moves the *last* coefficient
            // to (0,5), so the same stride visits all other terms.
            // Away from u=0, the remaining Bernstein factors have
            // positive sum. At u=0 the one-sided direction is that
            // of the first remaining term, checked strictly below.
            let regular = rows.len() == 18 * d;
            let limit = first_only_at_end && i == d && low == start && rows.len() + 1 == 18 * d;
            ((regular || limit)
                && rows
                    .into_iter()
                    .skip(5)
                    .step_by(6)
                    .all(|p| meets(if sign > 0. { p } else { -p })))
            .then_some(())
        };
        check(Form::Both).or_else(|| {
            check(Form::Stored)?;
            check(Form::Euclidean)
        })?;
        seen = true;
    }
    seen.then_some(())
}
#[cfg(test)]
mod boundary_tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
    use scx_nurbs_surface::Net;

    fn patch(reverse: bool, stall: bool, offset: f64) -> NurbsSurface<3> {
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..5 {
            for j in 0..3 {
                let x = if stall && i == 1 && j == 2 {
                    0
                } else if reverse && i > 2 {
                    4 - i
                } else {
                    i
                };
                points.push([
                    offset + f64::from(x),
                    3. * offset + f64::from(j),
                    -2. * offset,
                ]);
                weights.push(1. + f64::from(i) * 0.03125 + f64::from(j) * 0.05);
            }
        }
        NurbsSurface::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 2., 2., 2.]).unwrap(),
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            Net::new(5, 3, points).unwrap(),
            Some(Net::new(5, 3, weights).unwrap()),
        )
        .unwrap()
    }
    #[test]
    fn both_limits_must_part_on_the_same_side_even_at_one_trim_endpoint() {
        for shift in [0., 693000., -220500.] {
            for reverse in [false, true] {
                let n = patch(reverse, false, shift);
                let test = |a, b| {
                    boundary(
                        false,
                        &n,
                        VMax,
                        a,
                        b,
                        |p| p.z.lo > 0.,
                        &mut Budget::unlimited(),
                    )
                    .is_some()
                };
                assert!(test(0., 1f64.next_down()));
                assert_eq!(test(0., 1.), !reverse);
                assert_eq!(test(0., 2.), !reverse);
                assert!(!test(0., 2f64.next_up()));
                assert!(
                    boundary(
                        false,
                        &n,
                        VMax,
                        0.,
                        0.9,
                        |p| p.z.lo > 0.,
                        &mut Budget::new(2)
                    )
                    .is_none()
                );
            }
        }
    }
    #[test]
    fn the_boundary_normal_requires_a_nonzero_first_coefficient() {
        for shift in [0., 1e5] {
            let n = patch(false, true, shift);
            assert!(
                boundary(
                    false,
                    &n,
                    VMax,
                    0.,
                    0.9,
                    |p| p.z.lo > 0.,
                    &mut Budget::unlimited()
                )
                .is_none()
            );
        }
    }

    #[test]
    fn only_a_proved_terminal_stall_can_use_the_limit() {
        for shift in [0., 693000., -220500.] {
            for reverse in [false, true] {
                let b = patch(reverse, true, shift);
                let mut w = b.weights().unwrap().points().to_vec();
                w[5] = w[2];
                let n = NurbsSurface::new(
                    b.knot_vector(U).clone(),
                    b.knot_vector(V).clone(),
                    b.points().clone(),
                    Some(Net::new(5, 3, w).unwrap()),
                )
                .unwrap();
                let test = |open, hi| {
                    boundary(
                        open,
                        &n,
                        VMax,
                        0.,
                        hi,
                        |p| p.z.lo > 0.,
                        &mut Budget::unlimited(),
                    )
                };
                assert!(test(false, 0.9).is_none());
                assert!(test(true, 0.9).is_some());
                assert_eq!(test(true, 1.).is_some(), !reverse);
                assert!(
                    boundary(
                        true,
                        &n,
                        VMax,
                        0.,
                        0.9,
                        |p| p.z.hi < 0.,
                        &mut Budget::unlimited()
                    )
                    .is_none()
                );
                assert!(
                    boundary(
                        true,
                        &n,
                        VMax,
                        0.,
                        0.9,
                        |p| p.z.lo > 0.,
                        &mut Budget::new(1)
                    )
                    .is_none()
                );
            }
        }
    }

    #[test]
    fn exact_axis_changes_preserve_and_reverse_the_normal_as_expected() {
        let n = patch(false, false, 630000.);
        for (m, side, pos) in [
            (n.clone(), VMax, true),
            (n.swapped(), UMax, false),
            (n.reversed(V), VMin, false),
            (n.swapped().reversed(U), UMin, true),
        ] {
            for positive in [false, true] {
                let predicate = |p: X| if positive { p.z.lo > 0. } else { p.z.hi < 0. };
                assert_eq!(
                    boundary(false, &m, side, 0., 2., predicate, &mut Budget::unlimited())
                        .is_some(),
                    positive == pos
                );
            }
        }
    }
}
#[cfg(test)]
mod elevation_tests {
    use super::*;
    #[test]
    fn elevation_preserves_a_reversal_and_the_stationary_limit() {
        let run = |normals: &[X]| elevate(normals, 1, &mut Budget::unlimited(), &Stop::new());
        // Binomial-scaled coefficients over U, constant along V.
        // The middle control points backwards but the polynomial does not.
        let mut p = vec![vec([1., 0., 0.]); 18];
        p[6..12].fill(vec([-0.25, 0.125, 0.]));
        assert!(inside(&p, &[]).is_none());
        assert!(run(&p).is_some());
        assert!(elevate(&p, 1, &mut Budget::new(1), &Stop::new()).is_none());
        let stop = Stop::new();
        stop.set();
        assert!(elevate(&p, 1, &mut Budget::unlimited(), &stop).is_none());
        let mut stalled = p.clone();
        stalled.swap_remove(5);
        // Here the initial full row has become zero at its end.
        // Along that boundary the leading term now reverses the normal.
        assert!(run(&stalled).is_none());
        stalled[11] = vec([1., 0., 0.]);
        assert!(run(&stalled).is_some());
        // With a genuine zero in the middle the polynomial changes sign.
        p[6..12].fill(vec([-3., 0., 0.]));
        assert!(run(&p).is_none());
        // Keep both ends under test, including the moved last element.
        stalled[5] = vec([-1., 0., 0.]);
        assert!(run(&stalled).is_none());
    }
}

#[cfg(test)]
mod overlapping_band_tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    fn bent(origin: f64, width: f64, height: f64, stall: bool, back: bool) -> NurbsSurface<3> {
        let mut pts = vec![];
        let mut weights = vec![];
        for i in 0..4 {
            for j in 0..3 {
                let x = if i == 1 && j == 2 && stall {
                    0.
                } else if i == 3 && back {
                    1.
                } else {
                    f64::from(i)
                };
                pts.push([
                    origin + x,
                    -origin + (f64::from(j) - 1.) * width,
                    origin + if j == 1 { height } else { 0. },
                ]);
                weights.push(if j == 1 { 0.5 } else { 1. });
            }
        }
        let knots = |d| KnotVector::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap();
        NurbsSurface::new(
            knots(3),
            knots(2),
            Net::new(4, 3, pts).unwrap(),
            Some(Net::new(4, 3, weights).unwrap()),
        )
        .unwrap()
    }
    #[test]
    fn both_local_cones_and_a_physical_gap_are_required() {
        let zone = 1e-5;
        for o in [0., 700000.] {
            for stall in [false, true] {
                for (width, h, back, ok) in [
                    (1., 1.75, false, true),
                    (zone * 0.25, 1.75, false, false),
                    (1., 1.75, true, false),
                ] {
                    let surface = bent(o, width, h, stall, back);
                    let stop = Stop::new();
                    for form in [Form::Stored, Form::Euclidean, Form::Both] {
                        let controls =
                            net(&surface, 3, &mut Budget::unlimited(), form, true).unwrap();
                        assert!(inside(&controls, &controls).is_none());
                        let prove = |budget: &mut Budget| {
                            bands(&surface, 3, &controls, zone, budget, &stop)
                        };
                        assert_eq!(
                            prove(&mut Budget::unlimited()).is_some(),
                            ok,
                            "{o} {width} {stall} {back}"
                        );
                        assert!(prove(&mut Budget::new(1)).is_none());
                    }
                    stop.set();
                    let controls =
                        net(&surface, 3, &mut Budget::unlimited(), Form::Both, true).unwrap();
                    assert!(
                        bands(
                            &surface,
                            3,
                            &controls,
                            zone,
                            &mut Budget::unlimited(),
                            &stop
                        )
                        .is_none()
                    );
                }
            }
        }
    }
}
#[cfg(test)]
mod longitudinal_tests {
    use super::*;
    #[test]
    fn subdivision_keeps_one_axis_for_the_entire_band() {
        let run = |row: &[X], singular: bool| {
            refine_band(row, singular, &mut Budget::unlimited(), &Stop::new())
        };
        for width in [3usize, 21, 33, 48] {
            let mut positive = Vec::new();
            for i in 0..width {
                let w = binomial(width - 1, i);
                let u = i as f64 / (width - 1) as f64;
                let x = if i == width / 2 { -0.20 } else { 1. };
                positive.extend([vec([x * w, (2. * u - 1.) * w * 0.02, 0.]); 6]);
            }
            assert!(inside(&positive, &[]).is_none());
            assert!(run(&positive, false).is_some());
            let mut reversal = positive.clone();
            reversal[width * 6 - 1] = vec([-1., 0., 0.]);
            assert!(run(&reversal, false).is_none());
            // Each individual half is narrow after enough subdivision,
            // but no common cone contains both limiting directions.
            let mut wide = positive.clone();
            for (i, p) in wide.as_chunks_mut::<6>().0.iter_mut().enumerate() {
                let u = i as f64 / (width - 1) as f64;
                let w = binomial(width - 1, i);
                p.fill(vec([w, 5. * (u - 0.5) * w, 0.]));
            }
            assert!(run(&wide, false).is_none());
            if width > 3 {
                assert!(run(&positive[1..], true).is_some());
                assert!(run(&reversal[1..], true).is_none());
            }
            let mut budget = Budget::new(1);
            let stop = Stop::new();
            assert!(refine_band(&positive, false, &mut budget, &stop).is_none());
            stop.set();
            assert!(refine_band(&positive, false, &mut Budget::unlimited(), &stop).is_none());
        }
    }
}
