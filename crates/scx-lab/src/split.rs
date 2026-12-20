// Written for solidcorex. Apache-2.0.
//! Same shape, different face split (row PF5926): two bodies compared by the geometry their
//! faces cover, not by their face lists.
//!
//! Two kernels can bound one solid with differently cut faces: one keeps a sphere whole with
//! a seam edge, the other cuts it in two along that seam; one rounds an edge with one face,
//! the other with two that meet where a periodic surface's seam crosses it. The pin
//! comparison ([`crate::pin::compare`]) pairs edges one to one and counts faces, so every
//! such pair of bodies "fails" though the solids are the same. This comparison reads past
//! the cuts:
//!
//! - **A split edge** is one that does not crease the boundary: a collapsed edge (a pole), an
//!   edge with one face on both sides (a seam), or one between two faces on one surface
//!   ([`scx_surface::same_surface`] over the two faces' boxes, at the body's resolution plus
//!   any recognition's deviation). A NURBS or procedural face is read as the analytic surface
//!   [`scx_surface::recognize`] proves it within the face's accuracy of (the pin writes a
//!   rolling-ball round on a sphere and a plane, a torus, as NURBS); one not recognised is
//!   one surface with another only when the records are equal.
//! - **A patch** is a set of faces joined across split edges: the smooth piece of boundary a
//!   reader sees. Each body's faces, patches, split edges and creases are counted
//!   ([`Layout`]).
//! - **The creases** (every other edge) are what the two bodies must share. A crease of one
//!   body may be cut where a split edge of the other ends on it, so each crease is cut at
//!   every crease vertex of the other body that lies on it (its foot found by sampling, only
//!   to choose the cut: the pieces are then proved). The pieces are paired one to one as the
//!   pin comparison pairs edges: proved within the two resolutions summed plus the
//!   allowance ([`crate::gap`]), never sampled, plus each edge's own recorded accuracy where
//!   it has one (the pin states a tolerance on the edges where its NURBS rounds meet, 6e-5
//!   mm on the sphere-box round: the edge is known no closer than that).
//! - **The patches** must agree in number, and each analytic patch (plane, cylinder, cone,
//!   sphere, torus, or a face recognised as one) must be the same surface as one of the other
//!   body's. A patch of a NURBS or procedural face not recognised is held by its creases
//!   alone.
//!
//! The shape is the **same** when the patches agree and every piece is paired by proved
//! matches; it **differs** when the patches do not agree or no pairing covers every piece
//! even counting matches not decided; else it is **undecided**. A dent, a moved edge or a
//! resized sphere differs: each changes a crease or an analytic patch.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeShape, Face};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_surface::{Surface, recognize, same_surface};

use crate::gap::{Gap, Track, WORK, gap};
use crate::json::Json;
use crate::pin::{Allowance, PinError, Verdict, matching};
use crate::run::surface_kind;

/// One body's faces as the comparison reads them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Layout {
    /// Its faces.
    pub faces: usize,
    /// Its patches: faces joined across split edges.
    pub patches: usize,
    /// Its split edges: poles, seams and edges between faces on one surface.
    pub splits: usize,
    /// Its other edges.
    pub creases: usize,
}

/// A crease piece no pairing covers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Unpaired {
    /// The id of the edge it is cut from.
    pub edge: u32,
    /// Its span of the edge's curve.
    pub span: [f64; 2],
    /// The sampled distance to the nearest piece of the other body (mm, diagnostic).
    pub distance: f64,
}

/// Two bodies compared by the geometry their faces cover.
#[derive(Debug, Clone)]
pub struct Shape {
    /// Same, differs or undecided ([`Verdict::Holds`], [`Verdict::Fails`],
    /// [`Verdict::Inconclusive`]).
    pub verdict: Verdict,
    /// Each body's layout, the first body's first.
    pub layouts: [Layout; 2],
    /// Each body's crease pieces after the cuts.
    pub pieces: [usize; 2],
    /// The pieces paired by proved matches.
    pub proved: usize,
    /// Analytic patches of each body with no same surface among the other's patches.
    pub lone_patches: [usize; 2],
    /// The pieces no pairing covers even counting matches not decided, each side's: the
    /// edge each is cut from, its parameter span and the sampled distance to the other
    /// side's nearest piece (a diagnostic).
    pub unpaired: [Vec<Unpaired>; 2],
    /// The work the proofs took.
    pub work: u64,
}

impl Shape {
    /// Whether the two bounds cover one shape, proved.
    #[must_use]
    pub fn same(&self) -> bool {
        self.verdict == Verdict::Holds
    }

    /// Whether the two bodies cut their faces differently: the face or edge counts differ.
    #[must_use]
    pub fn split_differs(&self) -> bool {
        let [a, b] = self.layouts;
        a.faces != b.faces || a.splits != b.splits || a.creases != b.creases
    }

    /// The JSON object: `verdict`, `faces`, `patches`, `splits`, `creases`, `pieces` (each a
    /// pair, the first body's first), `proved`, `lone_patches`, `work`.
    #[must_use]
    pub fn json(&self) -> Json {
        let pair = |f: fn(&Layout) -> usize| {
            Json::Arr(self.layouts.iter().map(|l| Json::from(f(l))).collect())
        };
        Json::obj()
            .with("verdict", self.verdict.name())
            .with("faces", pair(|l| l.faces))
            .with("patches", pair(|l| l.patches))
            .with("splits", pair(|l| l.splits))
            .with("creases", pair(|l| l.creases))
            .with(
                "pieces",
                Json::Arr(self.pieces.iter().map(|&n| Json::from(n)).collect()),
            )
            .with("proved", self.proved)
            .with(
                "lone_patches",
                Json::Arr(self.lone_patches.iter().map(|&n| Json::from(n)).collect()),
            )
            .with(
                "unpaired",
                Json::Arr(
                    self.unpaired
                        .iter()
                        .map(|side| {
                            Json::Arr(
                                side.iter()
                                    .map(|u| {
                                        Json::obj()
                                            .with("edge", u64::from(u.edge))
                                            .with(
                                                "span",
                                                Json::Arr(u.span.map(Json::from).to_vec()),
                                            )
                                            .with("distance", u.distance)
                                    })
                                    .collect(),
                            )
                        })
                        .collect(),
                ),
            )
            .with("work", self.work)
    }
}

/// One body read: its creases, its crease vertices and its patches.
struct Read<'a> {
    layout: Layout,
    /// Each crease with its edge's recorded accuracy (mm, 0 where none is recorded).
    creases: Vec<(Track<'a>, f64)>,
    corners: Vec<Point3>,
    /// Each patch's analytic surface (its first face's, [`analytic`]), else `None`.
    patches: Vec<Option<Analytic>>,
    resolution: f64,
    extent: Option<Extent3d>,
}

/// A face's surface as an analytic one: its own, or the one a NURBS or procedural surface
/// is proved within `deviation` of.
#[derive(Debug, Clone)]
struct Analytic {
    surface: Surface,
    /// mm: 0 for a face's own analytic surface.
    deviation: f64,
}

/// `f`'s analytic surface: its own, else the one [`recognize`] proves its surface within
/// the face's accuracy of (the body's resolution where none is recorded) over its uv box:
/// a kernel that writes a rolling-ball round as a NURBS surface (the pin) and one that
/// writes a torus (scx) bound the same shape. `None` where none is proved.
fn analytic(body: &Brep, f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Option<Analytic> {
    let s = f.surface();
    if !matches!(surface_kind(s), "nurbs" | "procedural" | "other") {
        return Some(Analytic {
            surface: s.clone(),
            deviation: 0.0,
        });
    }
    let over = f.uv_box()?;
    let accuracy = f
        .accuracy()
        .or_else(|| Accuracy::new(body.resolution().zone()))?;
    let found = recognize(s, &over, accuracy, budget, stop).ok()??;
    Some(Analytic {
        surface: found.surface,
        deviation: found.deviation.mm(),
    })
}

/// Whether `a` and `b` are one surface over `over` within `zone` (mm) plus their
/// deviations.
fn same(a: &Analytic, b: &Analytic, over: &Extent3d, zone: f64) -> bool {
    Resolution::new(Length::from_mm(zone + a.deviation + b.deviation))
        .is_some_and(|r| same_surface(&a.surface, &b.surface, over, r))
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i) {
        if p == i {
            break;
        }
        let up = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(i) {
            *slot = up;
        }
        i = p;
    }
    i
}

fn read<'a>(body: &'a Brep, budget: &mut Budget, stop: &Stop) -> Read<'a> {
    let resolution = crate::pin::resolution(body);
    let faces: Vec<Face<'a>> = body.faces().collect();
    let index: BTreeMap<_, usize> = faces.iter().enumerate().map(|(i, f)| (f.id(), i)).collect();
    let kinds: Vec<Option<Analytic>> = faces
        .iter()
        .map(|&f| analytic(body, f, budget, stop))
        .collect();
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut creases = Vec::new();
    let mut corners: Vec<Point3> = Vec::new();
    let mut splits = 0;
    for e in body.edges() {
        let on: Vec<usize> = e
            .uses()
            .filter_map(|u| index.get(&u.face().id()).copied())
            .collect();
        let one_surface = |a: usize, b: usize| {
            let (Some(fa), Some(fb)) = (faces.get(a), faces.get(b)) else {
                return false;
            };
            if fa.surface() == fb.surface() {
                return true;
            }
            match (
                kinds.get(a).and_then(Option::as_ref),
                kinds.get(b).and_then(Option::as_ref),
                fa.bounding_box(),
                fb.bounding_box(),
            ) {
                (Some(x), Some(y), Some(p), Some(q)) => same(x, y, &p.union(q), resolution),
                _ => false,
            }
        };
        let split = matches!(e.shape(), EdgeShape::Collapsed)
            || matches!(on.as_slice(), [a, b] if a == b || one_surface(*a, *b));
        if split {
            splits += 1;
            if let [a, b] = on.as_slice() {
                let (ra, rb) = (root(&mut parent, *a), root(&mut parent, *b));
                if let Some(slot) = parent.get_mut(ra) {
                    *slot = rb;
                }
            }
        } else {
            for p in [e.start().point(), e.end().point()] {
                if !corners.contains(&p) {
                    corners.push(p);
                }
            }
            let accuracy = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            creases.push((Track::of(e), accuracy));
        }
    }
    let mut patches: BTreeMap<usize, Option<Analytic>> = BTreeMap::new();
    for i in 0..faces.len() {
        let r = root(&mut parent, i);
        patches
            .entry(r)
            .or_insert_with(|| kinds.get(i).cloned().flatten());
    }
    Read {
        layout: Layout {
            faces: faces.len(),
            patches: patches.len(),
            splits,
            creases: creases.len(),
        },
        creases,
        corners,
        patches: patches.into_values().collect(),
        resolution,
        extent: body.bounding_box(),
    }
}

/// `track` cut at each of `corners` that lies on it within `reach`, away from its ends: the
/// pieces in order along the curve (the whole track where none cuts it).
fn cut<'a>(track: &Track<'a>, corners: &[Point3], reach: f64) -> Vec<Track<'a>> {
    let Some((curve, lo, hi)) = track.span() else {
        return vec![track.clone()];
    };
    let (start, end) = (curve.point(lo), curve.point(hi));
    let mut at: Vec<f64> = corners
        .iter()
        .filter(|&&p| (p - start).length() > reach && (p - end).length() > reach)
        .filter_map(|&p| {
            let (t, d) = track.sampled_foot(p);
            (d <= reach && t > lo && t < hi).then_some(t)
        })
        .collect();
    if at.is_empty() {
        return vec![track.clone()];
    }
    at.sort_by(f64::total_cmp);
    at.dedup();
    let mut ends = vec![lo];
    ends.extend(at);
    ends.push(hi);
    ends.windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(Track::curve(track.id, curve, *a, *b)),
            _ => None,
        })
        .collect()
}

/// `r`'s creases cut at `corners` ([`cut`]), each piece with its edge's recorded accuracy:
/// an edge known only within it (the pin states its intersection edges' tolerance) is cut
/// and compared within it.
fn pieces<'a>(r: &Read<'a>, corners: &[Point3], reach: f64) -> Vec<(Track<'a>, f64)> {
    r.creases
        .iter()
        .flat_map(|(t, acc)| {
            cut(t, corners, reach + acc)
                .into_iter()
                .map(move |p| (p, *acc))
        })
        .collect()
}

/// Analytic patches of `a` with no same surface among `b`'s patches.
fn lone(a: &Read<'_>, b: &Read<'_>, over: Option<&Extent3d>) -> usize {
    let zone = a.resolution.max(b.resolution);
    a.patches
        .iter()
        .flatten()
        .filter(|s| {
            !b.patches.iter().flatten().any(|t| match over {
                Some(x) => same(s, t, x, zone),
                None => s.surface == t.surface,
            })
        })
        .count()
}

/// `b` compared with `a` by the shape their faces cover, with the default work budget
/// ([`WORK`]); module docs.
///
/// # Errors
///
/// A reach that is not finite (a body's resolution so).
pub fn compare_shape(a: &Brep, b: &Brep, allowance: Allowance) -> Result<Shape, PinError> {
    compare_shape_within(a, b, allowance, &mut Budget::new(WORK))
}

/// `b` compared with `a` by the shape their faces cover, charging `budget`; module docs.
///
/// # Errors
///
/// A reach that is not finite (a body's resolution so), or more crease pieces than
/// [`crate::pin::MAX_EDGES`] on a side.
pub fn compare_shape_within(
    a: &Brep,
    b: &Brep,
    allowance: Allowance,
    budget: &mut Budget,
) -> Result<Shape, PinError> {
    let reach = crate::pin::resolution(a) + crate::pin::resolution(b) + allowance.mm();
    if !reach.is_finite() {
        return Err(PinError(format!("split: the reach {reach} is not finite")));
    }
    let start = budget.used();
    let stop = Stop::new();
    let (ra, rb) = (read(a, budget, &stop), read(b, budget, &stop));
    let (pa, pb) = (
        pieces(&ra, &rb.corners, reach),
        pieces(&rb, &ra.corners, reach),
    );
    for (which, n) in [("first", pa.len()), ("second", pb.len())] {
        if n > crate::pin::MAX_EDGES {
            return Err(PinError(format!(
                "split: the {which} body has {n} crease pieces, more than {} compared",
                crate::pin::MAX_EDGES
            )));
        }
    }
    let gaps: Vec<Vec<Gap>> = pa
        .iter()
        .map(|(x, ax)| {
            pb.iter()
                .map(|(y, ay)| gap(x, y, reach + ax + ay, budget, &stop))
                .collect()
        })
        .collect();
    let adj = |keep: fn(Gap) -> bool| -> Vec<Vec<usize>> {
        gaps.iter()
            .map(|row| {
                row.iter()
                    .enumerate()
                    .filter(|(_, g)| keep(**g))
                    .map(|(j, _)| j)
                    .collect()
            })
            .collect()
    };
    let proved = matching(&adj(|g| g == Gap::Within), pb.len());
    let possible = matching(&adj(Gap::possible), pb.len());
    let all = |m: &[Option<usize>]| m.iter().all(Option::is_some) && pa.len() == pb.len();
    let over = match (ra.extent, rb.extent) {
        (Some(x), Some(y)) => Some(x.union(y)),
        _ => None,
    };
    let lone_patches = [lone(&ra, &rb, over.as_ref()), lone(&rb, &ra, over.as_ref())];
    let patches_agree = ra.layout.patches == rb.layout.patches && lone_patches == [0, 0];
    let unpaired_of =
        |from: &[(Track<'_>, f64)], to: &[(Track<'_>, f64)], paired: &dyn Fn(usize) -> bool| {
            from.iter()
                .enumerate()
                .filter(|(i, _)| !paired(*i))
                .map(|(_, (t, _))| Unpaired {
                    edge: t.id,
                    span: t.span().map_or([0.0; 2], |(_, lo, hi)| [lo, hi]),
                    distance: to
                        .iter()
                        .map(|(o, _)| t.sampled_gap(o))
                        .fold(f64::INFINITY, f64::min),
                })
                .collect::<Vec<_>>()
        };
    let taken: Vec<bool> = (0..pb.len()).map(|j| possible.contains(&Some(j))).collect();
    let unpaired = [
        unpaired_of(&pa, &pb, &|i| possible.get(i).copied().flatten().is_some()),
        unpaired_of(&pb, &pa, &|j| taken.get(j).copied().unwrap_or(false)),
    ];
    let verdict = if !patches_agree || !all(&possible) {
        Verdict::Fails
    } else if all(&proved) {
        Verdict::Holds
    } else {
        Verdict::Inconclusive
    };
    Ok(Shape {
        verdict,
        layouts: [ra.layout, rb.layout],
        pieces: [pa.len(), pb.len()],
        proved: proved.iter().flatten().count(),
        lone_patches,
        unpaired,
        work: budget.used() - start,
    })
}
