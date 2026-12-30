// Written for solidcorex. Apache-2.0.
//! One-sided cone certificates over an entire common rim.
use scx_brep::{Brep, EdgeShape, Face, Use, UseGeom};
use scx_curve::Curve;
use scx_num::frame::Sense;
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    interval::Ivl,
    vector3d::Vec3,
};
use scx_nurbs_surface::{
    NurbsSurface,
    ParamAxis::{U, V},
};
use scx_surface::Surface;
type X = Vec3<Ivl>;
fn vector(x: [f64; 3]) -> X {
    Vec3::from_array(x).map(Ivl::from)
}
fn unit(d: Vec3) -> Option<X> {
    let a = d.normalized()?.as_vec().map(Ivl::from);
    (a.norm().hi < 1.001).then_some(a)
}
macro_rules! need {
    ($cond:expr) => {
        if let false = $cond {
            return None;
        }
    };
}
const K: f64 = 0.25;
// Two adjacent spans, in the order along the trim. For each sign a
// single bounded linear form must certify the entire combined range.
fn chain_side<'a>(
    points: &(impl Iterator<Item = &'a [f64; 3]> + Clone),
    side: Vec3,
    direction: X,
    slack: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let certify = |d: X| {
        let v = side - d.map(|x| x.lo) * 0.249;
        let mut low = f64::INFINITY;
        for &point in points.clone() {
            let proj = v.dot(Vec3::from_array(point));
            if !(proj.is_finite() && proj - low < slack) {
                return false;
            }
            low = low.min(proj);
        }
        true
    };
    if certify(direction) {
        return Some(());
    }

    // The chord can miss a steep turn on a highly eccentric rim.
    // Tilt it towards the most adverse *unit* control step. The
    // proposal has no evidentiary value. In particular, neither
    // the local step nor a subset of the range can certify a join.
    stop.check().ok()?;
    let count = points.size_hint().1?;
    let cost = u64::try_from(count).ok()?.checked_mul(2)?;
    if cost > budget.remaining() {
        return None;
    }
    budget.charge(cost).ok()?;
    let d = direction.map(|x| x.lo);
    let v = side - d * 0.249;
    let mut worst = 0.;
    let mut adverse = None;
    for (&a, &b) in points.clone().zip(points.clone().skip(1)) {
        let diff = Vec3::from_array(b) - Vec3::from_array(a);
        if let Some(step) = diff.normalized() {
            let gap = v.dot(step.as_vec());
            if gap > worst {
                worst = gap;
                adverse = Some(step.as_vec());
            }
        }
    }
    let trial = unit(d + adverse?)?;
    certify(trial).then_some(())
}

#[cfg(test)]
mod chain_side_tests {
    use super::*;
    fn attempt(points: &[[f64; 3]], budget: &mut Budget) -> bool {
        chain_side(
            &points.iter(),
            Vec3::Z,
            unit(Vec3::X).unwrap(),
            1.0e-8,
            budget,
            &Stop::new(),
        )
        .is_some()
    }

    #[test]
    fn steep_turn_has_one_global_separating_direction() {
        let mut b = Budget::unlimited();
        let p = [[0., 0., 0.], [0.6, 0.8, 0.2], [2., 0., 0.]];
        assert!(attempt(&p, &mut b));
        assert!(b.used() > 0);
    }
    #[test]
    fn a_real_violation_or_a_later_reversal_cannot_pass() {
        let mut b = Budget::unlimited();
        let p = [[0., 0., 0.], [0.6, 0.8, 0.45], [2., 0., 0.]];
        assert!(!attempt(&p, &mut b));
        let p = [
            [0., 0., 0.],
            [0.6, 0.8, 0.2],
            [1., 0., 0.],
            [1., 0., 0.1],
            [2., 0., 0.],
        ];
        assert!(!attempt(&p, &mut b));
    }
}

struct Cone {
    axis: X,
    allow: f64,
    idx: usize,
}
impl Cone {
    fn slope(&self, d: X, m: f64) -> bool {
        self.axis.dot(d).lo > (Ivl::from(m) * d.norm()).hi
    }
    // Check the control arrows of a quadratic band relative to its first row.
    // The columns' weights are bounded away from zero. Near t=0 the middle
    // arrow dominates, elsewhere the last arrow alone supplies enough height.
    fn leaves(&self, n: &NurbsSurface<3>) -> Option<f64> {
        let pts = n.points();
        if n.degree(V) == 1 {
            // A linear strip at fixed U is a segment. With unit weights the
            // endpoint displacement is a convex combination of the paired
            // control arrows. Their common cone contains the entire segment.
            need!(pts.ncols() == 2);
            if let Some(w) = n.weights() {
                need!(w.points().iter().all(|&x| x == 1.) && n.weighted_points()? == pts);
            }
            let mut gain = f64::INFINITY;
            for i in 0..pts.nrows() {
                let step = vector(*pts.get(i, 1 - self.idx)?) - vector(*pts.get(i, self.idx)?);
                let len = step.norm();
                need!(len.is_finite() && len.lo > 0.);
                let rise = self.axis.dot(step) / len - Ivl::from(K);
                need!(rise.is_finite() && rise.lo > 0.);
                gain = gain.min(rise.lo);
            }
            // The same secant inequality as for a quadratic strip applies.
            let room = ((Ivl::from(gain) - Ivl::from(1. / 64.)) * Ivl::from(self.allow)
                / (Ivl::from(K) + self.axis.norm()))
            .lo;
            need!(room.is_finite() && room > 0.);
            return Some(
                (Ivl::from(self.allow) * Ivl::from(0.4))
                    .lo
                    .min(room.next_down()),
            );
        }
        let weights = n.weights()?;
        let mut lo = f64::INFINITY;
        let mut hi: f64 = 0.;
        for &w in weights.points() {
            need!(w > 0. && w.is_finite());
            lo = lo.min(w);
            hi = hi.max(w);
        }
        let ratio = Ivl::from(lo) / Ivl::from(hi);
        // Normalize the first transverse span to [0,1]. Its first
        // basis is (1-t)^2, and the sum beyond the middle is at most
        // t^2. For t < rho/(8+rho), the second arrow receives at most
        // 1/16 of the first arrow's rational weight. Otherwise the
        // total non-rim fraction is at least rho^2/(8+rho), including
        // all later spans where the rim basis is identically zero.
        let last = (ratio / (ratio + Ivl::from(8.))) * ratio;
        // Each V column, conditional on fixed u, is a convex combination of
        // its controls with the same active U indices. Use independent hulls.
        let mut gain = f64::INFINITY;
        let mut one = f64::INFINITY;
        let mut len: f64 = 0.;
        let d = n.degree(U);
        let h = n.weighted_points()?;
        let col = |j| {
            if self.idx == 0 {
                j
            } else {
                pts.ncols() - 1 - j
            }
        };
        let hull = |r: X, q: X| Vec3::new(r.x.hull(q.x), r.y.hull(q.y), r.z.hull(q.z));
        // The rim has unit weights; verify the premise locally as well.
        need!(
            weights.column(self.idx)?.all(|&x| x == 1.)
                && h.column(self.idx)?.eq(pts.column(self.idx)?)
        );
        for i in d..pts.nrows() {
            if (*n.knots(U).get(i)?) == (*n.knots(U).get(i + 1)?) {
                continue;
            }
            let r = (i - d..=i)
                .map(|k| pts.get(k, self.idx).copied().map(vector))
                .collect::<Option<Vec<_>>>()?
                .into_iter()
                .reduce(hull)?;
            let centered = r - r.map(|p| Ivl::from(p.mid()));
            for next in 1..pts.ncols() {
                let j = col(next);
                let mut delta = None;
                let mut ws = None;
                for k in i - d..=i {
                    let start = vector(*pts.get(k, self.idx)?);
                    let xyz = Vec3::from_array(*pts.get(k, j)?);
                    let raw = Vec3::from_array(*h.get(k, j)?);
                    let w = *weights.get(k, j)?;
                    // Enclose the real dehomogenized coordinate by rounding
                    // out from the correctly rounded division. Keep the
                    // Euclidean representation inside the same interval.
                    let p = if w == 1. && raw == xyz {
                        xyz.map(Ivl::from)
                    } else {
                        let a = raw / w;
                        need!(a.x.is_finite() && a.y.is_finite() && a.z.is_finite());
                        hull(
                            a.map(|q| Ivl::new(q.next_down(), q.next_up())),
                            xyz.map(Ivl::from),
                        )
                    };
                    let step = p - start;
                    delta = Some(delta.map_or(step, |v| hull(v, step)));
                    ws = Some(ws.map_or_else(|| Ivl::from(w), |u: Ivl| u.hull(Ivl::from(w))));
                }
                // Sum N_i (w_i / sum N_j w_j - 1) (R_i - center).
                let ws = ws?;
                let step = if ws.lo == ws.hi {
                    delta?
                } else {
                    delta? + centered * ((ws + (-ws)) / ws)
                };
                let size = step.norm();
                let z = self.axis.dot(step);
                let margin = z - Ivl::from(K) * size;
                need!(
                    margin.is_finite()
                        && size.is_finite()
                        && size.hi > 0.
                        && (margin * last).lo > (Ivl::from(self.allow) * Ivl::from(0.54)).hi
                );
                gain = gain.min((margin / Ivl::from(size.hi)).lo);
                if next == 1 {
                    one = one.min((z - Ivl::from(0.80) * size).lo);
                }
                if next == 2 {
                    len = len.max(size.hi);
                }
            }
        }
        let ordinary = (Ivl::from(self.allow) * Ivl::from(0.4)).lo;
        if one > (Ivl::from(0.80 / 16.) * Ivl::from(len)).hi {
            return Some(ordinary);
        }
        // For all transverse arrows d, z.d >= (K+gain)|d|. This
        // closed cone is convex, hence contains D, the displacement
        // from the rim R to any point of the band at the same u.
        // At a meeting let P be the end of the increasing wall path
        // (also in the K cone), within g of rim Q. The rim chain gives
        // z.(Q-R) <= K|Q-R| + allowance/64. Thus
        // gain |D| <= allowance/64 + (K + |z|) g.
        // Tighten the fit proof, never the allowance, to certify |D| < a.
        let room = ((Ivl::from(gain) - Ivl::from(1. / 64.)) * Ivl::from(self.allow)
            / (Ivl::from(K) + self.axis.norm()))
        .lo;
        need!(room.is_finite() && room > 0.);
        Some(ordinary.min(room.next_down()))
    }
    fn chain(
        &self,
        p: &[[f64; 3]],
        deg: usize,
        slack: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<()> {
        // A scalar filter for both linear separations. Each unit coordinate is
        // below 1.001, a dot uses three multiplications and two additions after
        // forming z - 0.249*d. Per projection the absolute error is below 32 eps
        // times the maximum absolute coordinate plus the underflow guard. Include
        // both projections (and their final subtraction) in the strict bound.
        let size = p.iter().flatten().map(|x| x.abs()).fold(0., f64::max);
        let slack = (Ivl::from(slack)
            - Ivl::from(128. * f64::EPSILON) * Ivl::from(size)
            - Ivl::from(f64::MIN_POSITIVE))
        .lo;
        need!(
            size < 1e300
                && slack > 0.
                && self.axis.x.lo == self.axis.x.hi
                && self.axis.y.lo == self.axis.y.hi
                && self.axis.z.lo == self.axis.z.hi
        );
        let z = self.axis.map(|x| x.lo);

        // Disjoint sectors use a separating linear functional directly;
        // neighboring sectors use monotonicity of rational splines.
        let width = p.len().div_ceil(16);
        need!(width > deg && p.len() > 4 * width);
        let sectors: Vec<_> = (0..p.len() - deg)
            .step_by(width)
            .map(|i| (i, (i + width + deg).min(p.len())))
            .collect();
        for (i, &(l, r)) in sectors.iter().enumerate() {
            for (j, &(a, b)) in sectors.iter().enumerate().skip(i) {
                let near = j <= i + 1;
                let wrap = i == 0 && j + 1 == sectors.len();
                let (s, end) = if wrap { (a, r) } else { (l, b) };
                let q = Vec3::from_array(*p.get(end - 1)?) - Vec3::from_array(*p.get(s)?);
                if near || wrap {
                    let dir = unit(q)?;
                    for side in [1., -1.] {
                        let points = p.get(s..)?.iter().chain(p.get(..end)?).take(if wrap {
                            p.len() - s + end
                        } else {
                            end - s
                        });
                        chain_side(&points, z * side, dir, slack, budget, stop)?;
                    }
                } else {
                    let d = unit(
                        Vec3::from_array(*p.get((a + b) / 2)?)
                            - Vec3::from_array(*p.get((l + r) / 2)?),
                    )?;
                    for side in [1., -1.] {
                        let v = z * side - d.map(|x| x.lo) * 0.249;
                        let low = p
                            .get(l..r)?
                            .iter()
                            .map(|&x| v.dot(Vec3::from_array(x)))
                            .fold(f64::INFINITY, f64::min);
                        need!(
                            p.get(a..b)?
                                .iter()
                                .all(|&x| v.dot(Vec3::from_array(x)) - low < slack)
                        );
                    }
                }
            }
        }
        Some(())
    }
}
fn same_row(n: &NurbsSurface<3>, idx: usize, u: Use<'_>) -> bool {
    let EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        ..
    } = u.edge().shape()
    else {
        return false;
    };
    n.degree(U) == c.degree()
        && n.knots(U) == c.knots()
        && n.points().column(idx).is_some_and(|p| p.eq(c.points()))
        && match n.weights() {
            Some(m) => m.column(idx).is_some_and(|x| {
                x.enumerate().all(|(i, &w)| {
                    c.weights()
                        .map_or(w == 1., |weights| weights.get(i) == Some(&w))
                })
            }),
            None => c.weights().is_none_or(|ww| ww.iter().all(|&v| v == 1.)),
        }
}
use scx_brep::{EdgeId, FaceId};
use std::{
    collections::BTreeMap,
    sync::{Arc, Mutex},
};

// A certificate belongs to one immutable band in one body. It covers
// the entire rim of that band, not an adjacent wall. Every wall still
// has to prove its own support, actual shared edges, trim, endpoints,
// active box, orientation, and departure. This table is never shared
// between inspections or between distinct bodies.
// Derived entirely from the untrimmed wall net, the direction and
// this certificate's separating axis. Never holds a verdict on a
// particular trim, a range outside the domain or a boundary edge.
struct ArrowRows {
    source: FaceId,
    swapped: bool,
    dir: f64,
    tops: Vec<f64>,
    rise: Vec<bool>,
}

struct Certificate {
    rows: std::sync::OnceLock<ArrowRows>,
    cone: Cone,
    z: Vec3,
    room: f64,
    low: f64,
    edges: Vec<EdgeId>,
}
type Slot = Arc<Mutex<Option<(u64, Arc<Certificate>)>>>;
#[derive(Default)]
pub(super) struct Cache(Mutex<BTreeMap<(FaceId, usize, u64), Slot>>);
impl Cache {
    fn get(
        &self,
        key: (FaceId, usize, u64),
        budget: &mut Budget,
        stop: &Stop,
        build: impl FnOnce(&mut Budget) -> Option<Certificate>,
    ) -> Option<Arc<Certificate>> {
        stop.check().ok()?;
        let cell = self.0.lock().ok()?.entry(key).or_default().clone();
        let mut slot = cell.lock().ok()?;
        stop.check().ok()?;
        if let Some((cost, proof)) = &*slot {
            // Keep the original per-pair charge independent of order
            // and of which worker happened to construct the certificate.
            if *cost <= budget.remaining() {
                budget.charge(*cost).ok()?;
                return Some(proof.clone());
            }
            return build(budget).map(Arc::new);
        }
        let start = budget.used();
        let proof = Arc::new(build(budget)?);
        stop.check().ok()?;
        if budget.used() <= budget.limit() {
            *slot = Some((budget.used() - start, proof.clone()));
        }
        Some(proof)
    }
}

fn rim<'a>(
    band: Face<'a>,
    n: &NurbsSurface<3>,
    band_swap: bool,
    idx: usize,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Vec<Use<'a>>> {
    let Surface::Nurbs(real) = band.surface() else {
        return None;
    };
    let band_uv = band.uv_whole()?;
    need!(real.domain().intersect(band_uv)? == band_uv);
    let dom = n.domain();
    let end = n.points().ncols() - 1;
    // Every interval of one shared curve has the same untrimmed
    // controls. Compare those controls once per curve in this body.
    // Record every use: intervals, parameterizations and coverage
    // are still checked individually, including periodic cuts.
    let mut by_curve = BTreeMap::new();
    let mut e: Vec<_> = band
        .uses()
        .filter(|&t| {
            let EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            } = t.edge().shape()
            else {
                return false;
            };
            *by_curve
                .entry(Arc::as_ptr(c))
                .or_insert_with(|| same_row(n, idx, t))
        })
        .collect();
    e.sort_by(|x, y| {
        let v = |t: Use<'_>| {
            if let EdgeShape::Curve { interval, .. } = t.edge().shape() {
                interval.min()
            } else {
                0.
            }
        };
        v(*x).total_cmp(&v(*y))
    });
    need!(allowed.is_finite() && allowed > 0. && n.degree(U) <= 32);
    let l = n.knots(U);
    let k = n.degree(U);
    need!(
        l.get(..=k)?.iter().all(|&x| x == dom.x_min())
            && l.get(l.len() - k - 1..)?.iter().all(|&x| x == dom.x_max())
    );
    if let Some(w) = n.weights() {
        need!(
            w.column(idx)?.all(|&w| w == 1.)
                && n.weighted_points()?
                    .column(idx)?
                    .eq(n.points().column(idx)?)
        );
    }
    stop.check().ok()?;
    budget
        .charge(n.points().nrows().checked_mul((end - 1).max(1))? as u64)
        .ok()?;
    let mut at = dom.x_min();
    for u in &e {
        let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
            return None;
        };
        need!(at == interval.min());
        at = interval.max();
        let UseGeom::Pcurve {
            curve: scx_curve::Curve2::Line(line),
            interval: uv,
        } = u.geom()
        else {
            return None;
        };
        let (o, d) = (line.origin(), line.direction());
        let (x, y, dx, dy) = if band_swap {
            (o.y, o.x, d.y, d.x)
        } else {
            (o.x, o.y, d.x, d.y)
        };
        need!(
            uv == interval
                && x == 0.
                && dx == 1.
                && dy == 0.
                && y == if idx == 0 { dom.y_min() } else { dom.y_max() }
        );
    }
    need!(at == dom.x_max());
    Some(e)
}

pub(super) fn decide(
    body: &Brep,
    wall: Face<'_>,
    band: Face<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
    cache: &Cache,
) -> Option<()> {
    let Surface::Nurbs(n) = band.surface() else {
        return None;
    };
    // The band and wall may be stored in different charts. Normalize
    // each independently by an exact permutation of its stored net,
    // homogeneous weights and knot vectors. Side tests stay on the
    // original surfaces; orientation is never inferred from this copy.
    let band_swap = n.degree(V) > 2 && n.degree(U) <= 2;
    let transverse = if band_swap { U } else { V };
    need!(matches!(n.degree(transverse), 1 | 2) && n.period(transverse).is_none());
    need!(std::ptr::eq(n.as_ref(), n.formula()));
    let swapped;
    let n = if band_swap {
        swapped = n.swapped();
        &swapped
    } else {
        n.as_ref()
    };
    if n.points().ncols() < n.degree(V) + 1 || n.points().nrows() <= 4 * (n.degree(U) + 1) {
        return None;
    }
    let end = n.points().ncols() - 1;
    let v = n.knot_vector(V);
    need!(v.is_clamped() && v.check_continuous().is_ok());
    let idx = [0, end]
        .into_iter()
        .find(|&idx| wall.uses().any(|u| same_row(n, idx, u)))?;
    if matches!(wall.surface(), Surface::Plane(_)) {
        need!(n.degree(V) == 2);
        let e = rim(band, n, band_swap, idx, allowed, budget, stop)?;
        if let Surface::Plane(p) = wall.surface() {
            let boundary = wall
                .uses()
                .map(|u| u.edge().id())
                .collect::<std::collections::BTreeSet<_>>();
            need!(e.iter().all(|u| boundary.contains(&u.edge().id())));
            let h = p.frame();
            let axis = h
                .x()
                .as_vec()
                .map(Ivl::from)
                .cross(h.y().as_vec().map(Ivl::from));
            return cap(n, idx, h.origin().to_vec().map(Ivl::from), axis, allowed);
        }
    }
    let Surface::Nurbs(w) = wall.surface() else {
        return None;
    };
    let wall_swap = w.period(V).is_some() || (band_swap && w.period(U).is_none());
    let chart = |x: Extent2d| {
        if wall_swap {
            Extent2d::from_bounds(x.y_min(), x.x_min(), x.y_max(), x.x_max())
        } else {
            Some(x)
        }
    };
    let swapped_wall;
    let (w, surface) = if wall_swap {
        need!(std::ptr::eq(w.as_ref(), w.formula()));
        swapped_wall = Surface::Nurbs(Arc::new(w.swapped()));
        let Surface::Nurbs(net) = &swapped_wall else {
            return None;
        };
        (net, &swapped_wall)
    } else {
        (w, wall.surface())
    };
    let proof = cache.get(
        (band.id(), idx, allowed.to_bits()),
        budget,
        stop,
        |budget| {
            let e = rim(band, n, band_swap, idx, allowed, budget, stop)?;
            let mut z = band.uses().flat_map(|u| u.edge().fins()).find_map(|f| {
                if let Surface::Plane(p) = body.face(f.face)?.surface() {
                    Some(p.frame().z().as_vec())
                } else {
                    None
                }
            })?;
            let p = n.points().row(0)?;
            if z.dot(Vec3::from_array(*p.get(end - idx)?) - Vec3::from_array(*p.get(idx)?)) < 0. {
                z = -z;
            }
            let rail: Vec<_> = n.points().column(idx)?.copied().collect();
            let deg = n.degree(U);
            // The cap need not be normal to the rail. If it is not a
            // suitable separating direction, try the oriented projected-area
            // vector of the control polygon. This proposes a direction only:
            // all cone, secant, support and trim proofs use the actual nets.
            let candidate = |axis: Vec3, budget: &mut Budget| {
                let cone = Cone {
                    axis: axis.map(Ivl::from),
                    allow: allowed,
                    idx,
                };
                need!(cone.axis.norm().hi <= 1.001);
                let room = cone.leaves(n)?;
                cone.chain(&rail, deg, allowed / 64., budget, stop)?;
                Some((cone, axis, room))
            };
            let (cone, z, room) = candidate(z, budget).or_else(|| {
                stop.check().ok()?;
                budget
                    .charge(n.points().nrows().checked_mul((end - 1).max(1))? as u64)
                    .ok()?;
                let origin = Vec3::from_array(*rail.first()?);
                let sum = rail
                    .array_windows::<2>()
                    .fold(Vec3::new(0., 0., 0.), |a, w| {
                        a + (Vec3::from_array(w[0]) - origin).cross(Vec3::from_array(w[1]) - origin)
                    });
                let axis = sum.normalized()?.as_vec();
                candidate(if axis.dot(z) < 0. { -axis } else { axis }, budget)
            })?;
            let low = rail
                .iter()
                .map(|&x| cone.axis.dot(vector(x)).lo)
                .fold(f64::INFINITY, f64::min);
            Some(Certificate {
                rows: std::sync::OnceLock::new(),
                cone,
                z,
                room,
                low,
                edges: e.iter().map(|r| r.edge().id()).collect(),
            })
        },
    )?;
    let (cone, z, room, low) = (&proof.cone, proof.z, proof.room, proof.low);
    let rails: Vec<_> = wall
        .uses()
        .filter(|t| proof.edges.contains(&t.edge().id()))
        .collect();
    need!(!rails.is_empty());
    let UseGeom::Pcurve {
        curve: trim,
        interval: span,
    } = rails.first()?.geom()
    else {
        return None;
    };
    let xy = trim.point(0.5 * (span.min() + span.max()));
    let y = if wall_swap { xy.x } else { xy.y };
    let cover = chart(wall.uv_whole()?)?;
    let dir = if y >= cover.mid().y { 1. } else { -1. };
    let mut tops = Vec::new();
    for u in &rails {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let Curve::Nurbs(net) = curve else {
            return None;
        };
        need!(net.domain().min() <= interval.min() && net.domain().max() >= interval.max());
        for t in [interval.min(), interval.max()] {
            let p = if net.knot_vector().check_continuous().is_ok() {
                curve.point_over(Ivl::from(t))
            } else {
                curve.enclose_over(t, t)
            };
            tops.push(Vec3::new(p.x, p.y, p.z));
        }
    }
    let bound = Wall {
        cone,
        z,
        dir,
        low,
        tops,
        s: surface,
    };
    need!(w.period(V).is_none());
    for cut in w.knots(V).windows(w.degree(V) + 1) {
        need!(
            (*cut.first()?) != (*cut.get(w.degree(V))?)
                || (*cut.first()?) == w.domain().y_min()
                || (*cut.first()?) == w.domain().y_max()
        );
    }
    // With exactly one loop its boundedness is the boundedness
    // of the whole face. Ask the same certified boundary in place.
    need!(wall.loops().len() == 1 && wall.record().is_bounded_region() == Some(true));
    let uses: Vec<_> = wall.uses().collect();
    let mut check = Vec::new();
    for (i, &u) in uses.iter().enumerate() {
        let prior = *uses.get((i + uses.len() - 1) % uses.len())?;
        let end = |u: Use<'_>, last: bool| {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let val = if (u.sense() == Sense::Forward) == last {
                interval.max()
            } else {
                interval.min()
            };
            Some(match curve {
                scx_curve::Curve2::Nurbs(p) if p.knot_vector().check_continuous().is_ok() => {
                    curve.point_over(Ivl::from(val))
                }
                _ => curve.enclose_over(val, val),
            })
        };
        let p = end(prior, true)?;
        let q = end(u, false)?;
        let rect = |x: Ivl, y: Ivl| chart(Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?);
        check.push(rect(p.x.hull(q.x), p.y.hull(q.y))?);
        if !proof.edges.contains(&u.edge().id()) {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let p = curve.enclose_over(interval.min(), interval.max());
            check.push(rect(p.x, p.y)?);
        }
    }
    let active = intersection(cover, &mut check, w.period(U).is_some())?;
    bound
        .arrows_on(
            active,
            budget,
            stop,
            Some((body, wall, wall_swap, &proof.rows)),
        )
        .or_else(|| bound.rises(active, 0, budget))?;
    for bx in check {
        bound.end(bx, room, 0, budget)?;
    }
    for u in &rails {
        need!(
            crate::gaps::trim_within(*u, room, body.resolution().zone().mm(), budget, stop,)
                .ok()?
        );
    }
    let _ = stop;
    Some(())
}

struct Wall<'a> {
    cone: &'a Cone,
    z: Vec3,
    dir: f64,
    low: f64,
    tops: Vec<X>,
    s: &'a Surface,
}
impl Wall<'_> {
    /// Constant longitudinal weights let us bound a tensor-product
    /// spline's rise by its control arrows, even on a translated chart.
    /// For fixed u its denominator is a positive constant in v. On a
    /// knot span each v derivative is a positive combination of first
    /// differences in its active rows. Either all controls in that
    /// span lie strictly below the rim, or every arrow points into
    /// the same open convex cone. Endpoint extrapolations use the
    /// interval evaluator since convex-hull bounds need not hold there.
    #[cfg(test)]
    fn arrows(&self, active: Extent2d, budget: &mut Budget, stop: &Stop) -> Option<()> {
        self.arrows_on(active, budget, stop, None)
    }

    fn arrows_on(
        &self,
        active: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
        memo: Option<(&Brep, Face<'_>, bool, &std::sync::OnceLock<ArrowRows>)>,
    ) -> Option<()> {
        let Surface::Nurbs(n) = self.s else {
            return None;
        };
        let p = n.points();
        let k = n.knots(V);
        let d = n.degree(V);
        let dom = n.domain();
        if d==0 || !std::ptr::eq(n.as_ref(),n.formula()) || n.period(V).is_some()
            || !n.knot_vector(V).is_clamped()
            // The test covers every row. At an exact periodic cut this
            // also proves every translated copy across the seam.
            || match n.period(U){
                None=>active.x_min()<dom.x_min() || active.x_max()>dom.x_max(),
                Some(period)=>scx_num::eft::two_sum(dom.x_min(),period)!=(dom.x_max(),0.),
            }
            || active.y_max()<=dom.y_min() || active.y_min()>=dom.y_max()
        {
            return None;
        }
        let cached = memo.and_then(|(body, face, swapped, cell)| {
            let rows = cell.get()?;
            (rows.swapped == swapped
                && rows.dir == self.dir
                && body.face(rows.source)?.same_surface(face))
            .then_some(rows)
        });
        let own;
        let (tops, rise) = if let Some(rows) = cached {
            // Keep the same charge, cancellation and exhaustion boundary
            // as reading the entire net, even on a cache hit.
            for _ in 0..p.nrows() {
                stop.check().ok()?;
                budget.charge(p.ncols() as u64).ok()?;
            }
            (&rows.tops, &rows.rise)
        } else {
            own = self.control_rows(n, budget, stop)?;
            if let Some((_, face, swapped, cell)) = memo
                && cell.get().is_none()
            {
                drop(cell.set(ArrowRows {
                    source: face.id(),
                    swapped,
                    dir: self.dir,
                    tops: own.0.clone(),
                    rise: own.1.clone(),
                }));
            }
            (&own.0, &own.1)
        };
        for i in d..p.ncols() {
            if (*k.get(i)?) >= (*k.get(i + 1)?)
                || (*k.get(i)?) > active.y_max()
                || (*k.get(i + 1)?) < active.y_min()
            {
                continue;
            }
            if tops.get(i - d..=i)?.iter().all(|&h| h < self.low) {
                continue;
            }
            if !rise.get(i - d + 1..=i)?.iter().all(|&a| a) {
                return None;
            }
        }
        for (lo, hi) in [(active.y_min(), dom.y_min()), (dom.y_max(), active.y_max())] {
            if lo >= hi {
                continue;
            }
            stop.check().ok()?;
            budget.charge(1).ok()?;
            let more = Extent2d::from_bounds(active.x_min(), lo, active.x_max(), hi)?;
            self.rises(more, 0, budget)?;
        }
        Some(())
    }
    fn control_rows(
        &self,
        n: &NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<(Vec<f64>, Vec<bool>)> {
        let p = n.points();
        // The numerator of S_v, after multiplication by the
        // positive weight, is a positive combination of
        // w_j (P_j-P_prev) + (w_j-w_prev)(P_prev-S).
        // Enclose the correction against all dehomogenized
        // controls. Equal weights cancel identically; unequal
        // weights are never snapped or silently normalized.
        let mut hull: Option<X> = None;
        let mut weighted = Vec::new();
        let mut tops = vec![f64::NEG_INFINITY; p.ncols()];
        let mut rise = vec![true; p.ncols()];
        for row in 0..p.nrows() {
            stop.check().ok()?;
            budget.charge(p.ncols() as u64).ok()?;
            let weights = n.weights().and_then(|w| w.row(row));
            if n.weights().is_some() && (weights.is_none() || n.weighted_points().is_none()) {
                return None;
            }
            let mut last = None;
            for (j, &pt) in p.row(row)?.iter().enumerate() {
                let w = if let Some(v) = weights {
                    *v.get(j)?
                } else {
                    1.
                };
                if !(w.is_finite() && w > 0.) {
                    return None;
                }
                let a = vector(pt);
                let b = if let Some(h) = n.weighted_points() {
                    vector(*h.get(row, j)?) / Ivl::from(w)
                } else {
                    a
                };
                let q = Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z));
                let z = q.dot(self.cone.axis);
                if !z.is_finite() {
                    return None;
                }
                *tops.get_mut(j)? = (*tops.get(j)?).max(z.hi);
                hull = Some(hull.map_or(q, |h| {
                    Vec3::new(h.x.hull(q.x), h.y.hull(q.y), h.z.hull(q.z))
                }));
                if let Some((prev, old)) = last {
                    if w == old {
                        *rise.get_mut(j)? &= self.cone.slope((q - prev) * Ivl::from(self.dir), K);
                    } else {
                        weighted.push((j, q, prev, w, old));
                    }
                }
                last = Some((q, w));
            }
        }
        for (j, q, prev, w, old) in weighted {
            let arrow =
                (q - prev) * Ivl::from(w) + (prev - hull?) * (Ivl::from(w) - Ivl::from(old));
            *rise.get_mut(j)? &= self.cone.slope(arrow * Ivl::from(self.dir), K);
        }
        Some((tops, rise))
    }
    fn rises(&self, r: Extent2d, depth: usize, budget: &mut Budget) -> Option<()> {
        budget.charge(1).ok()?;
        if let Some(h) = self.s.range_along(self.z, r)
            && h.hi < self.low
        {
            return Some(());
        }
        if let Some(j) = self.s.jet1_over(r)
            && self.cone.slope(j.sv * Ivl::from(self.dir), K)
        {
            return Some(());
        }
        need!(depth < 12);
        let m = r.mid();
        let (x, y, x2, y2) = (r.x_min(), r.y_min(), r.x_max(), r.y_max());
        let (a, b) = if depth.is_multiple_of(2) {
            (
                Extent2d::from_bounds(x, y, x2, m.y)?,
                Extent2d::from_bounds(x, m.y, x2, y2)?,
            )
        } else {
            (
                Extent2d::from_bounds(x, y, m.x, y2)?,
                Extent2d::from_bounds(m.x, y, x2, y2)?,
            )
        };
        self.rises(a, depth + 1, budget)?;
        self.rises(b, depth + 1, budget)
    }
    fn end(&self, bx: Extent2d, room: f64, depth: usize, budget: &mut Budget) -> Option<()> {
        budget.charge(1).ok()?;
        let v = if self.dir > 0. {
            bx.y_max()
        } else {
            bx.y_min()
        };
        let at = Extent2d::from_bounds(bx.x_min(), v, bx.x_max(), v)?;
        // The last section is an interval of a single parameter.
        // Try a direct tensor enclosure on the native net. Evaluation
        // splits a range across knots. A wide enclosure, a periodic copy
        // or any inconclusive comparison keeps the full patch proof.
        if let Surface::Nurbs(n) = self.s
            && core::ptr::eq(n.as_ref(), n.formula())
            && n.domain().intersect(at) == Some(at)
        {
            let p = Vec3::from_array(n.point_over(
                [Ivl::new(at.x_min(), at.x_max()), Ivl::from(v)],
                [scx_nurbs::Approach::Above; 2],
            ));
            if [p.x, p.y, p.z]
                .into_iter()
                .all(|a| a.lo.is_finite() && a.hi.is_finite() && a.lo <= a.hi)
                && (self.z.map(Ivl::from).dot(p).hi < self.low
                    || self.tops.iter().any(|&q| (q - p).norm().hi < room))
            {
                return Some(());
            }
        }
        if let Some(h) = self.s.range_along(self.z, at)
            && h.hi < self.low
        {
            return Some(());
        }
        // At a narrow endpoint a point enclosure is sufficient.
        // Keep the derivative-based enclosure as a second chance.
        if let Some(b) = self.s.box_over(at) {
            let (a, c) = (b.min(), b.max());
            let p = Vec3::new(Ivl::new(a.x, c.x), Ivl::new(a.y, c.y), Ivl::new(a.z, c.z));
            if self.tops.iter().any(|&q| (q - p).norm().hi < room) {
                return Some(());
            }
        }
        let p = self.s.jet1_over(at)?.p;
        let gap = self
            .tops
            .iter()
            .map(|&q| (q - p).norm().hi)
            .fold(f64::INFINITY, f64::min);
        if gap < room {
            return Some(());
        }
        // Wide terminal trims can wrap the seam or span multiple distant
        // hulls. Split only the dimension of this bound and certify both.
        let u = at.mid().x;
        need!(depth < 6 && at.x_min() < u && u < at.x_max());
        self.end(
            Extent2d::from_bounds(at.x_min(), v, u, v)?,
            room,
            depth + 1,
            budget,
        )?;
        self.end(
            Extent2d::from_bounds(u, v, at.x_max(), v)?,
            room,
            depth + 1,
            budget,
        )
    }
}
// For fixed u let A denote the aggregate rational weight of transverse
// rows j >= 2. At a meeting A * away <= leak. Put beta = first knot
// width / second knot distance measured from this rim. Beyond the first
// span A >= beta * min_weight/max_weight by monotonicity of the tail
// sum of B-spline basis functions. In that span write t in [0,1].
// The unweighted tail sum equals beta*t^2 and the first interior basis
// is <= 2t, so its rational fraction is <= 2 * hi/lo * sqrt(A/beta).
// An upper bound on the diameter of all active columns then bounds
// the distance to the rim point at the same u. A single quadratic
// Bezier span is the particular case beta=1.
fn cap(n: &NurbsSurface<3>, idx: usize, base: X, axis: X, allowed: f64) -> Option<()> {
    let weights = n.weights()?;
    let count = n.points().ncols();
    let col = |j| if idx == 0 { j } else { count - 1 - j };
    let mut high: f64 = 0.;
    let mut low = f64::INFINITY;
    let mut q = Vec::with_capacity(n.points().nrows());
    let mut z = None;
    let mut away = f64::INFINITY;
    let mut leak: f64 = 0.;
    for i in 0..n.points().nrows() {
        let mut hull = None;
        for j in (0..count).rev() {
            let t = *weights.get(i, col(j))?;
            if !(t > 0. && t.is_finite()) {
                return None;
            }
            low = low.min(t);
            high = high.max(t);
            let p = vector(*n.points().get(i, col(j))?) - base;
            let h = vector(*n.weighted_points()?.get(i, col(j))?) / Ivl::from(t) - base;
            let x = Vec3::new(p.x.hull(h.x), p.y.hull(h.y), p.z.hull(h.z));
            let z = *z.get_or_insert_with(|| if axis.dot(x).lo > 0. { axis } else { -axis });
            let height = z.dot(x);
            need!(height.is_finite());
            if j < 2 {
                leak = leak.max(-height.lo);
            } else {
                away = away.min(height.lo);
            }
            hull = Some(hull.map_or(x, |v: X| {
                Vec3::new(v.x.hull(x.x), v.y.hull(x.y), v.z.hull(x.z))
            }));
        }
        q.push(hull?);
    }
    need!(away > 0. && leak.is_finite());
    let d = n.degree(U);
    let mut reach: f64 = 0.;
    for i in d..q.len() {
        if (*n.knots(U).get(i)?) == (*n.knots(U).get(i + 1)?) {
            continue;
        }
        let mut v = *q.get(i)?;
        for p in q.get(i - d..i)? {
            v = Vec3::new(v.x.hull(p.x), v.y.hull(p.y), v.z.hull(p.z));
        }
        reach = reach.max((v + (-v)).norm().hi);
    }
    let k = n.knots(V);
    let t = |i: usize| {
        Some({
            if idx == 0 {
                Ivl::from(*k.get(i)?)
            } else {
                Ivl::from(-(*k.get(k.len() - 1 - i)?))
            }
        })
    };
    let beta = (t(3)? - t(2)?) / (t(4)? - t(2)?);
    let a = Ivl::from(leak) / Ivl::from(away);
    let ratio = Ivl::from(high) / Ivl::from(low);
    need!(beta.lo > 0. && (a * ratio).hi < beta.lo);
    let b = Ivl::from(2.) * ratio * (a / beta).sqrt();
    need!(((a + b) * Ivl::from(reach)).hi < allowed);
    Some(())
}

#[cfg(test)]
mod arrow_tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use std::sync::Arc;
    #[test]
    fn variable_rows_require_a_common_strict_direction_with_the_weight_correction() {
        let v = KnotVector::new(2, vec![0., 0., 0., 0.4, 1., 1., 1.]).unwrap();
        let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let z = Vec3::new(0., 0., 1.);
        for w in [
            None,
            Some(vec![1., 1., 1., 1., 0.5, 0.5, 0.5, 0.5]),
            Some(vec![1., 1., 1., 1., 0.5, 0.5_f64.next_up(), 0.5, 0.5]),
            Some(vec![1., 1., 1., 1., 0.5, 0.53, 0.5, 0.5]),
            Some(vec![1., 1., 1., 1., 0.5, 2.0, 0.5, 0.5]),
        ] {
            let bounded = w.as_ref().is_none_or(|a| a[5] < 1.);
            let weights = w.map(|a| Net::new(2, 4, a).unwrap());
            for flip in [false, true] {
                let pts = Net::new(
                    2,
                    4,
                    (0..8)
                        .map(|i| {
                            let h = if flip && i == 6 {
                                0.5
                            } else {
                                f64::from(i % 4)
                            };
                            [f64::from(i / 4), 0., h]
                        })
                        .collect(),
                )
                .unwrap();
                let n = NurbsSurface::new(u.clone(), v.clone(), pts, weights.clone()).unwrap();
                let r = n.domain();
                let s = Surface::Nurbs(Arc::new(n));
                let cone = Cone {
                    axis: z.map(Ivl::from),
                    allow: 1e-5,
                    idx: 0,
                };
                for dir in [1., -1.] {
                    let wall = Wall {
                        cone: &cone,
                        z,
                        dir,
                        low: -1.,
                        tops: Vec::new(),
                        s: &s,
                    };
                    let stop = Stop::new();
                    let pass = wall.arrows(r, &mut Budget::unlimited(), &stop).is_some();
                    assert_eq!(pass, bounded && !flip && dir > 0.);
                    assert!(wall.arrows(r, &mut Budget::new(1), &stop).is_none());
                    stop.set();
                    assert!(wall.arrows(r, &mut Budget::unlimited(), &stop).is_none());
                }
            }
        }
    }
}

#[cfg(test)]
mod split_profile_tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    #[test]
    fn all_rows_are_required_in_both_orientations() {
        let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let z = Vec3::new(0., 0., 1.).map(Ivl::from);
        for knot in [0.07, 0.5, 0.96] {
            let v = KnotVector::new(2, vec![0., 0., 0., knot, 1., 1., 1.]).unwrap();
            for idx in [0, 3] {
                for bad in [None, Some(2), Some(3)] {
                    for plane in [false, true] {
                        let mut pts = vec![];
                        for i in [0., 1.] {
                            for col in 0..4 {
                                let j = if idx == 0 { col } else { 3 - col };
                                let h = if bad == Some(j) {
                                    -1.0
                                } else if plane && j <= 1 {
                                    0.0
                                } else {
                                    f64::from(j)
                                };
                                pts.push([i, 0.125 * f64::from(j), h]);
                            }
                        }
                        let weights = [1., 0.875, 0.875, 1.].repeat(2);
                        let net = NurbsSurface::new(
                            u.clone(),
                            v.clone(),
                            Net::new(2, 4, pts).unwrap(),
                            Some(Net::new(2, 4, weights).unwrap()),
                        )
                        .unwrap();
                        let proved = if plane {
                            cap(&net, idx, z * Ivl::from(0.), z, 1e-5)
                        } else {
                            Cone {
                                axis: z,
                                idx,
                                allow: 1e-5,
                            }
                            .leaves(&net)
                            .map(|_| ())
                        };
                        assert_eq!(
                            proved.is_some(),
                            bad.is_none(),
                            "{idx} {bad:?} {knot} {plane}"
                        );
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod oblique_tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    #[test]
    fn weaker_transverse_rise_requires_tighter_boundary_proof() {
        let u = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let v = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let weights = Net::new(2, 3, vec![1.; 6]).unwrap();
        let cone = Cone {
            axis: Vec3::Z.map(Ivl::from),
            allow: 1e-5,
            idx: 0,
        };
        for h in [0.2, 0.3, 0.5, 1.0] {
            let points = Net::new(
                2,
                3,
                (0..6)
                    .map(|i| {
                        let j = f64::from(i % 3);
                        [f64::from(i / 3), j, h * j]
                    })
                    .collect(),
            )
            .unwrap();
            let n = NurbsSurface::new(u.clone(), v.clone(), points, Some(weights.clone())).unwrap();
            let proved = cone.leaves(&n);
            if h <= 0.2 {
                assert!(proved.is_none());
                continue;
            }
            let room = proved.unwrap();
            let bound = h / (1.0 + h * h).sqrt() - K;
            assert!(room > 0.0 && room < 0.4 * cone.allow);
            assert!(room * (1. + K) + cone.allow / 64. <= bound * cone.allow);
        }
    }
}

#[cfg(test)]
mod certificate_tests {
    use super::*;
    #[test]
    fn only_a_complete_proof_can_be_replayed_for_the_identical_rim_and_grant() {
        let c = Cache::default();
        let k = (FaceId::from_raw(1), 0, 1e-5_f64.to_bits());
        let build = |grant: &mut Budget| {
            grant.charge(7).ok()?;
            Some(Certificate {
                rows: std::sync::OnceLock::new(),
                cone: Cone {
                    axis: vector([0., 0., 1.]),
                    allow: 1e-5,
                    idx: 0,
                },
                z: Vec3::Z,
                room: 1e-6,
                low: 0.,
                edges: vec![],
            })
        };
        let stop = Stop::new();
        assert!(c.get(k, &mut Budget::new(6), &stop, build).is_none());
        assert!(c.get(k, &mut Budget::new(8), &stop, |_| None).is_none());
        let p = c.get(k, &mut Budget::new(7), &stop, build).unwrap();
        let mut grant = Budget::new(7);
        let q = c
            .get(k, &mut grant, &stop, |_| panic!("recomputed"))
            .unwrap();
        assert!(Arc::ptr_eq(&p, &q));
        assert_eq!(grant.used(), 7);
        assert!(c.get(k, &mut Budget::new(6), &stop, build).is_none());
        for miss in [
            (k.0, 1, k.2),
            (k.0, 0, k.2 - 1),
            (FaceId::from_raw(2), 0, k.2),
        ] {
            assert!(
                c.get(miss, &mut Budget::unlimited(), &stop, |_| None)
                    .is_none()
            );
        }
        stop.set();
        assert!(c.get(k, &mut Budget::unlimited(), &stop, build).is_none());
    }
}

// Face::uv_whole certifies all uses and their joins, including
// continuation beyond open ends. Each local query encloses one
// such subset. Intersect the two independent enclosures only in
// nonperiodic directions. Where U is periodic, retain all lifts.
fn intersection(cover: Extent2d, queries: &mut [Extent2d], periodic_u: bool) -> Option<Extent2d> {
    let mut active = cover;
    for a in queries {
        let y0 = a.y_min().max(cover.y_min());
        let y1 = a.y_max().min(cover.y_max());
        let (x0, x1) = if periodic_u {
            active = Extent2d::from_bounds(
                active.x_min().min(a.x_min()),
                active.y_min(),
                active.x_max().max(a.x_max()),
                active.y_max(),
            )?;
            (a.x_min(), a.x_max())
        } else {
            (a.x_min().max(cover.x_min()), a.x_max().min(cover.x_max()))
        };
        if x0 > x1 || y0 > y1 {
            return None;
        }
        *a = Extent2d::from_bounds(x0, y0, x1, y1)?;
    }
    Some(active)
}

#[cfg(test)]
mod cover_tests {
    use super::*;

    #[test]
    fn genuine_extensions_and_lifts_are_retained() {
        let rect = |x, y, left, right| Extent2d::from_bounds(x, y, left, right).unwrap();
        // Both boxes extend below the open V limit. The complete proof
        // only excludes the extra reach of the local interval evaluation.
        let whole = rect(0., -0.125, 1., 1.);
        let mut query = [rect(-1e-300, -0.25, 0., 0.1)];
        let mut periodic = query;
        let bound = intersection(whole, &mut query, false).unwrap();
        assert_eq!(bound.x_min(), 0.);
        assert_eq!(query[0].x_min(), 0.);
        assert_eq!(query[0].y_min(), -0.125);
        let bound = intersection(whole, &mut periodic, true).unwrap();
        assert_eq!(bound.x_min(), -1e-300);
        assert_eq!(periodic[0].x_min(), -1e-300);
        assert_eq!(periodic[0].y_min(), -0.125);
        assert!(intersection(whole, &mut [rect(1.5, 0., 2., 1.)], false).is_none());
        assert!(intersection(whole, &mut [rect(1.5, 0., 2., 1.)], true).is_some());
        assert!(intersection(whole, &mut [rect(1.5, 1.1, 2., 2.)], true).is_none());
    }
}
