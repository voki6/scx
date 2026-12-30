// Written for solidcorex. Apache-2.0.
// Bidirectional samples on new supports, deliberately independent of the face numbering.
// This is a geometric diagnostic, not containment, proximity or coincidence certification.
use scx_brep::{Brep, Document, Face, UseGeom, UvSide};
use scx_num::{
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_surface::Surface;
fn read(path: &str) -> Brep {
    scx_record::decode(
        &std::fs::read(path).unwrap(),
        &Document::default(),
        Default::default(),
    )
    .unwrap()
}
fn sample(f: Face, nu: usize, nv: usize) -> Vec<(Point3, Point2)> {
    let (a, b) = if let Some(bb) = f.record().containment_box() {
        (bb.min(), bb.max())
    } else {
        let mut a = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut b = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for u in f.uses() {
            if let UseGeom::Pcurve { curve, interval } = u.geom() {
                for i in 0..=32 {
                    let t = interval.min() + (interval.max() - interval.min()) * i as f64 / 32.;
                    let uv = curve.point(t);
                    a.x = a.x.min(uv.x);
                    a.y = a.y.min(uv.y);
                    b.x = b.x.max(uv.x);
                    b.y = b.y.max(uv.y);
                }
            }
        }
        (a, b)
    };
    let mut points = vec![];
    if !(a.x < b.x && a.y < b.y) {
        return points;
    }
    for i in 0..nu {
        for j in 0..nv {
            let uv = Point2::new(
                a.x + (b.x - a.x) * (i as f64 + 0.5) / nu as f64,
                a.y + (b.y - a.y) * (j as f64 + 0.5) / nv as f64,
            );
            if f.contains_uv(uv) == Some(UvSide::Inside) {
                points.push((f.surface().point(uv), uv));
            }
        }
    }
    points
}
fn partials(s: &Surface, uv: Point2) -> Option<(Vec3, Vec3)> {
    let jet = s.jet::<1>(uv, [Approach::Above; 2]);
    Some((jet.get(1, 0)?, jet.get(0, 1)?))
}
fn normal(s: &Surface, uv: Point2) -> Option<Vec3> {
    let (u, v) = partials(s, uv)?;
    Some(*u.cross(v).normalized()?)
}
// Converge to an interior normal foot. Never count an extrapolated patch point as a hit.
// Local search can miss a nearer foot. Report samples that have no converged match.
fn foot(f: Face, p: Point3, mut uv: Point2) -> Option<(f64, Vec3)> {
    let s = f.surface();
    for _ in 0..14 {
        let q = s.point(uv);
        let (u, v) = partials(s, uv)?;
        let d = p - q;
        let (a, b, c, h, k) = (u.dot(u), u.dot(v), v.dot(v), u.dot(d), v.dot(d));
        let den = a * c - b * b;
        if !den.is_finite() || den <= 0. {
            return None;
        }
        let (x, y) = ((c * h - b * k) / den, (a * k - b * h) / den);
        let step = (u * x + v * y).length();
        if !step.is_finite() {
            return None;
        }
        if step <= 1e-10 + 16. * f64::EPSILON * (p.x.abs() + p.y.abs() + p.z.abs()) {
            return (f.contains_uv(uv) == Some(UvSide::Inside))
                .then_some((d.length(), *u.cross(v).normalized()?));
        }
        uv = Point2::new(uv.x + x, uv.y + y);
    }
    None
}
struct Patch<'a> {
    face: Face<'a>,
    seed: Vec<(Point3, Point2)>,
    grid: Vec<(Point3, Point2)>,
}
fn patches<'a>(b: &'a Brep, stock: &Brep, n: usize, m: usize) -> Vec<Patch<'a>> {
    b.faces()
        .filter(|f| !stock.faces().any(|g| f.surface() == g.surface()))
        .map(|face| {
            let grid = sample(face, n, m);
            let seed = sample(face, 32, 5);
            Patch { face, grid, seed }
        })
        .collect()
}
fn compare(left: &[Patch], right: &[Patch], tol: f64) {
    let (mut total, mut missed, mut over) = (0, 0, 0);
    let mut max_angle: f64 = 0.;
    let mut distances = vec![];
    let mut location = String::new();
    let mut worst = -1.;
    for a in left {
        for &(p, uv) in &a.grid {
            total += 1;
            let Some(n) = normal(a.face.surface(), uv) else {
                missed += 1;
                continue;
            };
            let mut candidates = vec![];
            for b in right {
                let mut d = f64::INFINITY;
                let mut best = None;
                for &(s, v) in &b.seed {
                    let d2 = p.distance_squared(s);
                    if d2 < d {
                        d = d2;
                        best = Some(v);
                    }
                }
                if let Some(v) = best {
                    candidates.push((d, v, b.face));
                }
            }
            candidates.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            let (mut dist, mut angle) = (f64::INFINITY, 0.);
            let mut other = a.face;
            for (_, v, g) in candidates {
                if let Some((dd, m)) = foot(g, p, v)
                    && dd < dist
                {
                    dist = dd;
                    other = g;
                    angle = n.cross(m).length().atan2(n.dot(m).abs()).to_degrees();
                    if dd < tol {
                        break;
                    }
                }
            }
            // The nearest seed can be on the other side of a periodic seam.
            // Re-seed with several nearby targets before flagging a gap or a miss.
            if dist > tol {
                let mut seeds = right
                    .iter()
                    .flat_map(|b| {
                        b.seed
                            .iter()
                            .map(move |&(s, v)| (p.distance_squared(s), v, b.face))
                    })
                    .collect::<Vec<_>>();
                seeds.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
                for (_, v, g) in seeds.into_iter().take(24) {
                    if let Some((dd, m)) = foot(g, p, v)
                        && dd < dist
                    {
                        dist = dd;
                        other = g;
                        angle = n.cross(m).length().atan2(n.dot(m).abs()).to_degrees();
                        if dd < tol {
                            break;
                        }
                    }
                }
            }
            if !dist.is_finite() {
                missed += 1;
                continue;
            }
            if dist > tol {
                over += 1
            }
            if dist > worst {
                worst = dist;
                location = format!(
                    "{:?}@{:.8},{:.8}->{:?}",
                    a.face.id(),
                    uv.x,
                    uv.y,
                    other.id()
                )
            }
            max_angle = max_angle.max(angle);
            distances.push(dist);
        }
    }
    distances.sort_unstable_by(f64::total_cmp);
    let p95 = distances
        .get(distances.len() * 95 / 100)
        .copied()
        .unwrap_or(f64::NAN);
    println!(
        "patches={} empty={} total={total} missed={missed} over={over} tol={tol:e} p95={p95:e} max={:e} angle={max_angle:e} at={location}",
        left.len(),
        left.iter().filter(|p| p.grid.is_empty()).count(),
        distances.last().copied().unwrap_or(f64::NAN)
    );
}
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let (stock, a, b) = (read(&args[0]), read(&args[1]), read(&args[2]));
    let (n, m) = (args[3].parse().unwrap(), args[4].parse().unwrap());
    let (left, right) = (patches(&a, &stock, n, m), patches(&b, &stock, n, m));
    let tol = a
        .resolution()
        .approx()
        .mm()
        .min(b.resolution().approx().mm());
    compare(&left, &right, tol);
    compare(&right, &left, tol);
}
