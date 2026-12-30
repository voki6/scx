// Written for solidcorex. Apache-2.0.
//! Check a purportedly tangent ruling for actual transverse penetration.
//! The contact classifier uses an angular threshold. Here a small angle
//! alone never decides the existence or absence of a crossing.
use scx_brep::{Face, UvSide};
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    interval::Ivl as I,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::{
    Surface,
    patch::{Jet1, Patch},
};
type X = Vec3<I>;
fn iv(v: f64) -> I {
    I::from(v)
}
fn axis(j: &[Jet1; 2]) -> [X; 4] {
    [j[0].su, j[0].sv, -j[1].su, -j[1].sv]
}
fn sample(f: Face<'_>, p: Point3, budget: &mut Budget, stop: &Stop) -> Option<Point2> {
    let b = f.uv_whole()?;
    let s = f.surface();
    let min = Point2::new(b.x_min(), b.y_min());
    let max = Point2::new(b.x_max(), b.y_max());
    let mut best = None;
    for c in [
        b.mid(),
        min,
        max,
        Point2::new(min.x, max.y),
        Point2::new(max.x, min.y),
    ] {
        stop.check().ok()?;
        let Some(q) = s.point_near(p, c, budget, stop).ok()? else {
            continue;
        };
        let dist = (p - s.point(q)).length();
        if !dist.is_finite() || f.contains_uv(q) != Some(UvSide::Inside) {
            continue;
        }
        if best.is_none_or(|(_, d)| dist < d) {
            best = Some((q, dist));
        }
        if dist == 0. {
            break;
        }
    }
    best.map(|(q, _)| q)
}
fn jets(f: [Face<'_>; 2], v: [I; 4], b: &mut Budget) -> Option<[Jet1; 2]> {
    let mut read = |i: usize| {
        let [u, v] = [(*v.get(2 * i)?), (*v.get(2 * i + 1)?)];
        b.charge(1).ok()?;
        let q = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        let n = (*f.get(i)?).surface().exact_net()?;
        if !std::ptr::eq(n, n.formula()) || [U, V].iter().any(|&axis| n.period(axis).is_some()) {
            return None;
        }
        let dom = n.domain();
        if q.intersect(dom)? != q || (*f.get(i)?).side_of_cell(q) != Some(UvSide::Inside) {
            return None;
        }
        // Continuous first derivatives on the whole box.
        for (d, a) in [(u, U), (v, V)] {
            let k = n.knots(a);
            let p = n.degree(a);
            if p == 0
                || k.windows(p).any(|s| {
                    s.first() == s.last() && s.first().is_some_and(|&a| a >= d.lo && a <= d.hi)
                })
            {
                return None;
            }
        }
        Patch::jet1_tight_over_pieces((*f.get(i)?).surface(), u, v, b).ok()?
    };
    Some([read(0)?, read(1)?])
}
fn inverse(columns: [X; 3]) -> Option<[X; 3]> {
    let mid = |v: X| Vec3::from_array(v.to_array().map(I::mid));
    let [a, b, c] = columns.map(mid);
    let det = a.dot(b.cross(c));
    if det == 0. || !det.is_finite() {
        return None;
    }
    let inv = [b.cross(c), c.cross(a), a.cross(b)].map(|v| (v / det).map(iv));
    Some(inv)
}
struct BoxProof<'a> {
    faces: [Face<'a>; 2],
    center: [I; 4],
    selected: [usize; 3],
    map: [X; 3],
    residual: X,
    derivative: [X; 4],
}
impl BoxProof<'_> {
    // F = S1-S2 with one parameter fixed. Return only if for every
    // ||z||<=radius the preconditioned map x-B(F(x)-z) takes the
    // whole parameter box strictly into itself. This proves an interior
    // intersection that persists on moving the surfaces in either
    // direction, and a nonsingular Jacobian on the smaller witness box.
    fn certify(
        &self,
        mut step: [f64; 3],
        radius: f64,
        second: bool,
        budget: &mut Budget,
    ) -> Option<[Jet1; 2]> {
        for _ in 0..3 {
            let mut v = self.center;
            let mut h = [iv(0.); 4];
            for (i, &j) in self.selected.iter().enumerate() {
                let r = *step.get(i)?;
                if !(r > 0. && r.is_finite()) {
                    return None;
                }
                *h.get_mut(j)? = iv(r);
                *v.get_mut(j)? = (*v.get(j)?) + I::new(-r, r);
            }
            let jet = jets(self.faces, v, budget)?;
            let mut d = axis(&jet);
            let mut remainder = [iv(0.); 3];
            if second {
                // The linear enclosure of the first derivative over the whole
                // box loses a factor of two on a quadratic. Instead enclose the
                // Taylor remainder of each preconditioned equation directly.
                d = self.derivative;
                for k in [0, 1] {
                    let [u, w] = [(*v.get(2 * k)?), (*v.get(2 * k + 1)?)];
                    budget.charge(1).ok()?;
                    let j = Patch::jet_over_pieces((*self.faces.get(k)?).surface(), u, w, budget)
                        .ok()??;
                    let (a, b) = ((*h.get(2 * k)?), (*h.get(2 * k + 1)?));
                    for (i, &row) in self.map.iter().enumerate() {
                        let mag = |e: X| iv(row.dot(e).mag());
                        *remainder.get_mut(i)? = (*remainder.get(i)?)
                            + (mag(j.suu) * a * a + mag(j.svv) * b * b) * iv(0.5)
                            + mag(j.suv) * a * b;
                    }
                }
            }
            let mut enlarge = false;
            let mut next = step;
            for (i, &row) in self.map.iter().enumerate() {
                let mut span = iv(row.dot(self.residual).mag())
                    + row.norm() * iv(radius)
                    + (*remainder.get(i)?);
                for (k, &s) in self.selected.iter().enumerate() {
                    let scale = iv(if i == k { 1. } else { 0. }) - row.dot(*d.get(s)?);
                    span = span + iv(scale.mag()) * iv(*step.get(k)?);
                }
                if !span.is_finite() {
                    return None;
                }
                if span.hi >= (*step.get(i)?) {
                    if !second {
                        return None;
                    }
                    *next.get_mut(i)? = (span.hi * 1.125).next_up();
                    enlarge = true;
                }
            }
            if !enlarge {
                return Some(jet);
            }
            step = next;
        }
        None
    }
}
/// Distance from the candidate point to a certified interior root.
/// A root in a resolved gap must survive every relative displacement
/// up to the allowance. A root proved only in the narrower box is
/// reported as undecided, never as evidence of penetration.
#[derive(Debug)]
pub(super) struct Witness {
    pub(super) radius: f64,
    pub(super) resolved: bool,
}
pub(super) fn witness(
    faces: [Face<'_>; 2],
    p: Point3,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Witness> {
    if !faces
        .iter()
        .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    {
        return None;
    }
    let a = sample(faces[0], p, budget, stop)?;
    let b = sample(faces[1], p, budget, stop)?;
    let center = [a.x, a.y, b.x, b.y].map(iv);
    let j = jets(faces, center, budget)?;
    let d = axis(&j);
    let residual = j[0].p - j[1].p;
    let mut maybe = None;
    let configs = [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]];
    for selected in configs {
        let Some(map) = inverse([
            *d.get(selected[0])?,
            *d.get(selected[1])?,
            *d.get(selected[2])?,
        ]) else {
            continue;
        };
        let trial = BoxProof {
            faces,
            center,
            selected,
            map,
            residual,
            derivative: d,
        };
        let step =
            map.map(|row| ((iv(row.dot(residual).mag()) + row.norm() * iv(allowed)) * iv(2.)).hi);
        let small = map.map(|row| {
            ((iv(row.dot(residual).mag()) + row.norm() * iv(allowed) * iv(1e-6)) * iv(2.)).hi
        });
        let Some(shell) = trial.certify(small, 0., false, budget) else {
            continue;
        };
        let radius = (shell[0].p - p.to_vec().map(iv)).norm().hi;
        if radius < allowed {
            let resolved = [false, true]
                .into_iter()
                .any(|k| trial.certify(step, allowed, k, budget).is_some());
            let value = Some(Witness { radius, resolved });
            if resolved {
                return value;
            }
            maybe = value;
        }
    }
    maybe
}
