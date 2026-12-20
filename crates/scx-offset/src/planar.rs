// Written for solidcorex. Apache-2.0.
//! The offset of a body of planes whose topology changes (research 80 `OF3b`): the raw
//! offset's faces are resolved by winding number.
//!
//! **The raw offset.** Each face moves to its offset plane and each loop corner goes to the
//! meet of the moved face with the two planes across its edges: the neighbour's moved plane,
//! or, where the neighbour lies on the same plane (a face split in two, a step whose
//! distances differ), the *step plane* through the edge square to the face. Each such edge
//! whose two sides move apart gets a step face in its step plane, from one side's corners to
//! the other's. Every corner is the meet of three planes named by key, solved once, so two
//! faces sharing a corner share its bits. The polygons close up edge for edge (checked), but
//! they may pass through each other, turn inside out or overlap: the raw offset is a closed,
//! self-crossing surface.
//!
//! **The result** is where that surface winds at least once (the positive fill rule):
//! outside it the winding is zero, and a part turned inside out winds below one. Each face
//! of the result lies on a plane of the raw offset, so each such plane is solved in its own
//! coordinates: the winding just above it is the projected winding of the raw polygons'
//! parts above it, and just below it that plus the winding of the polygons lying in it.
//! The segments where any polygon meets the plane are cut where they cross; each piece
//! samples both sides, and a piece where "solid below and not above" (or the reverse)
//! changes is an edge of a result face. The pieces chain into loops, outer loops and holes
//! by signed area, and the faces of all planes join at shared vertices into shells, a solid
//! region for each shell of positive volume.
//!
//! **One distance joins.** Offset planes and computed corners are one within the zone, the
//! distance within which two places are one (row `PF744`). The raw offset's corners are
//! meets of three planes, good to rounding, so they need no more; two planes further apart
//! than the zone are two faces, and joining them would make the wall over one of them
//! thinner by the distance between them. Two planes joined that the inputs tell apart (their
//! gap past the rounding of the raw offset's copies) moved the body: the join is named by a
//! `FeatureRemoved` warning on the faces it joined and noted as a [`Removed`] record bounding
//! the volume moved (row `PF3513`: a step left one zone tall, `k = -1` of the step tests, was
//! joined silently, the volume off by its area times the zone). The gap is read where the
//! faces are, over the joined plane's polygons, not from the planes' constants alone: two
//! planes joined may also differ in direction, and a tilt far under the zone still moves a
//! far corner past the rounding (row `PF3478`).
//!
//! **Sources.** The fill rule for raw offsets: Chen and `McMains`, *Polygon Offsetting by
//! Computing Winding Numbers* (ASME IDETC 2005); the same reading for solids: Zhou,
//! Grinspun, Zorin and Jacobson, *Mesh Arrangements for Solid Geometry* (SIGGRAPH 2016),
//! and Campen and Kobbelt, *Exact and Robust (Self-)Intersections for Polygonal Meshes*
//! (Eurographics 2010). The point-in-polygon winding is Sunday's crossing rule
//! (*Inclusion of a Point in a Polygon*, 2001). The pin builds each face as a sheet,
//! resolves crossing loops face by face by signed area and merges the sheets; it served as
//! the record of cases, not as the method (research 80, "`OF3b` as built").
//!
//! **Bounds of this build.** Planes only; each face with solid on one side, each edge a line
//! between two faces; a vertex where a face's two neighbours are parallel has three edges.
//! Anything else is `None` (not this path's input) or a typed refusal.

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Removal, Removed, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord, FaceSide,
    LoopRecord, Origin, RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface};

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported};

/// What the winding path built.
#[derive(Debug)]
pub(crate) enum Planar {
    /// The offset body and its lineage, and a `FeatureRemoved` warning on each face (or step
    /// edge) whose plane was joined to another a told-apart distance away (each such join
    /// is noted on the body as a [`Removed`] record).
    Solid(Box<(Brep, Changes, Vec<Warning>)>),
    /// The raw offset winds nowhere: no solid is left.
    Empty,
}

/// Where a raw polygon came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Src {
    /// The moved face.
    Face(FaceId),
    /// The step face along the edge.
    Step(EdgeId),
}

/// A plane `n . x = c`, `n` unit.
#[derive(Debug, Clone, Copy)]
struct Pl {
    n: Vec3,
    c: f64,
}

/// A raw polygon: its corners (indices into the points) and source.
#[derive(Debug, Clone)]
struct Poly {
    pts: Vec<usize>,
    src: Src,
}

/// A face of the input: outward normal, plane constant, distance.
#[derive(Debug, Clone, Copy)]
struct In {
    id: FaceId,
    n: Vec3,
    h: f64,
    d: f64,
}

/// A face of the result: outward plane, loops (outer first) and sources.
#[derive(Debug, Clone)]
struct Out {
    n: Vec3,
    c: f64,
    loops: Vec<Vec<Vec3>>,
    srcs: Vec<Src>,
    /// A point inside the face.
    inside: Vec3,
}

const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);
/// Two unit normals within this of each other (componentwise) are one direction.
const SAME_DIR: f64 = 1e-12;
/// A normal this far from square to a plane is taken as square to it (its polygon adds
/// nothing to a winding seen along the plane's normal).
const SQUARE: f64 = 1e-9;

fn get<T: Copy>(v: &[T], i: usize, or: T) -> T {
    v.get(i).copied().unwrap_or(or)
}

fn topology(asks: &[(FaceId, Length)]) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: asks.iter().map(|a| a.0).collect(),
    })
}

fn exhausted<E>(_: E) -> OffsetError {
    OffsetError::Exhausted
}

/// The offset of `asks` on `body` by the winding rule, or `None` when `body` is not this
/// path's input (module docs).
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] where the raw offset cannot be built or its
/// result is not a manifold body; [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(crate) fn planar_offset(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Planar>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let Some(ins) = inputs(body, asks) else {
        return Ok(None);
    };
    let told = told(body, &ins);
    let Some(soup) = Soup::raw(body, &ins, tol, told, asks, budget)? else {
        return Ok(None);
    };
    let mut outs = Vec::new();
    let mut joins = Vec::new();
    // the points joined past `told` (PF3879), named and recorded as one join
    let mut points: Vec<Join> = soup.welded.iter().cloned().collect();
    for g in soup.groups(tol) {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let (made, moved) = soup.faces_on(&g, tol, asks, budget, cx.stop)?;
        if !made.is_empty() {
            joins.extend(soup.joined(&g, told));
            points.extend(soup.moved_on(&g, &moved, told));
        }
        outs.extend(made);
    }
    joins.extend(one_join(&points));
    if outs.is_empty() {
        return Ok(Some(Planar::Empty));
    }
    let slabs = Slabs::of(body, &ins, asks);
    let built = assemble(body, &outs, tol, asks, slabs.as_ref(), budget, cx)?;
    noted(built, &joins, cx).map(Some)
}

/// `built` with each join recorded on its body and named in its warnings.
fn noted(built: Planar, joins: &[Join], cx: &mut Cx<'_>) -> Result<Planar, OffsetError> {
    let Planar::Solid(solid) = built else {
        return Ok(built);
    };
    if joins.is_empty() {
        return Ok(Planar::Solid(solid));
    }
    // perf: only where planes the inputs tell apart were joined: one edit that touches no
    // entity (the records noted, the body finished again), PF3513.
    let (brep, changes, mut warnings) = *solid;
    let mut draft = brep.edit();
    for j in joins {
        draft.note_removed(j.removed);
        warnings.extend(j.on.iter().map(|&entity| Warning {
            entity,
            kind: WarningKind::FeatureRemoved { how: j.removed.how },
        }));
    }
    warnings.sort();
    warnings.dedup();
    // Only the records change: no entity is touched, so the changes stand as they are.
    let brep = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?
        .0;
    Ok(Planar::Solid(Box::new((brep, changes, warnings))))
}

/// How far a distance read off the raw offset's rounded copies may stand from the true one:
/// the rounding of copies of the largest coordinate the raw offset can reach (the body's,
/// moved by at most the largest distance asked). A join within it moves nothing the inputs
/// tell apart.
fn told(body: &Brep, ins: &[In]) -> f64 {
    let far = body
        .vertices()
        .map(|v| {
            let p = v.point();
            p.x.abs().max(p.y.abs()).max(p.z.abs())
        })
        .fold(0.0, f64::max);
    let d = ins.iter().map(|i| i.d.abs()).fold(0.0, f64::max);
    rounding_of_copies(far + d).mm()
}

/// A join of planes a told-apart distance apart, under the zone ([`Soup::joined`]), or of
/// points ([`Soup::weld`], [`Soup::moved_on`], PF3879): the faces and step edges whose
/// polygons lie on it, and the record bounding it.
#[derive(Debug, Clone)]
struct Join {
    on: Vec<Entity>,
    removed: Removed,
}

/// `joins` as one join, if any: their faces and step edges, and their areas and bounds
/// summed, rounded up.
fn one_join(joins: &[Join]) -> Option<Join> {
    let first = joins.first()?;
    let mut on: Vec<Entity> = joins.iter().flat_map(|j| j.on.iter().copied()).collect();
    on.sort_unstable();
    on.dedup();
    let up = 1.0 + gamma(joins.len());
    Some(Join {
        on,
        removed: Removed {
            how: first.removed.how,
            area: joins.iter().map(|j| j.removed.area).sum::<f64>() * up,
            bound: joins.iter().map(|j| j.removed.bound).sum::<f64>() * up,
        },
    })
}

/// How far a point stands from a slab's bounds, in zones, to count as inside it. It must
/// exceed how far a plane of the result may stand from the bound it is meant to lie on: one
/// zone where [`Soup::groups`] joined its plane to another's, one where [`Builder::plane`]
/// did, one where a body's neighbouring faces were read as one plane, and rounding. Ten is
/// three times that.
const SLAB_PAD: f64 = 10.0;

/// How far into a result face's material its slabs are asked, in zones. A face on a slab's
/// far bound must be told by its side of it: the point must clear [`SLAB_PAD`] and the three
/// zones that pad allows for, so more than 13. At 100 a slab is read from 110 zones deep; a
/// thinner wall has no slab that holds a point, so no shell is dropped for it.
const SLAB_PROBE: f64 = 100.0;

/// The inward faces' removal slabs, for an offset with no outward distance: the points over
/// a face, within its distance of it on the material's side. No point of the offset lies
/// in one, so a shell of the winding's result inside one is a cell turned inside out twice
/// (winding one again), not solid.
struct Slabs {
    faces: Vec<Slab>,
    tol: f64,
}

/// A face's plane (outward `n . x = h`), depth, frame and loops in its frame.
struct Slab {
    n: Vec3,
    h: f64,
    depth: f64,
    o: Vec3,
    x: Vec3,
    y: Vec3,
    loops: Vec<Vec<Point2>>,
}

impl Slabs {
    /// `None` when some distance is outward or none inward.
    fn of(body: &Brep, ins: &[In], asks: &[(FaceId, Length)]) -> Option<Self> {
        if asks.iter().any(|a| a.1.mm() > 0.0) || asks.iter().all(|a| a.1.mm() == 0.0) {
            return None;
        }
        let mut faces = Vec::new();
        for face in body.faces() {
            let Some(me) = ins.iter().find(|i| i.id == face.id()) else {
                continue;
            };
            if me.d >= 0.0 {
                continue;
            }
            let o = me.n * me.h;
            let hint = if me.n.x.abs() < 0.6 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let frame = Frame::new(o.to_point(), me.n, hint)?;
            let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
            let loops = face
                .loops()
                .map(|l| {
                    l.uses()
                        .map(|u| {
                            let p = u.start().point().to_vec() - o;
                            Point2::new(p.dot(x), p.dot(y))
                        })
                        .collect()
                })
                .collect();
            faces.push(Slab {
                n: me.n,
                h: me.h,
                depth: -me.d,
                o,
                x,
                y,
                loops,
            });
        }
        Some(Self {
            faces,
            tol: body.resolution().zone().mm(),
        })
    }

    /// Whether `q` lies inside some face's removal slab, clear of its bounds.
    fn holds(&self, q: Vec3) -> bool {
        let pad = SLAB_PAD * self.tol;
        self.faces.iter().any(|f| {
            let depth = f.h - f.n.dot(q);
            if depth <= pad || depth >= f.depth - pad {
                return false;
            }
            let p = q - f.o;
            let at = Point2::new(p.dot(f.x), p.dot(f.y));
            f.loops.iter().map(|l| wind(l, at)).sum::<i32>() != 0
        })
    }
}

/// Whether `body` and `asks` are this path's input: every face a plane with solid on one side,
/// every edge a line between two faces ([`inputs`]).
pub(crate) fn takes(body: &Brep, asks: &[(FaceId, Length)]) -> bool {
    inputs(body, asks).is_some()
}

/// Each face's outward plane and distance, or `None` when a face is not a plane with solid
/// on one side, or an edge is not a line between two faces.
fn inputs(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Vec<In>> {
    let mut ins = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let Surface::Plane(pl) = face.surface() else {
            return None;
        };
        let solid = |side| face.shell(side).region().is_solid();
        let z = pl.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => z,
            (true, false) => -z,
            _ => return None,
        };
        let d = asks
            .iter()
            .find(|(f, _)| *f == face.id())
            .map_or(0.0, |(_, d)| d.mm());
        ins.push(In {
            id: face.id(),
            n,
            h: n.dot(pl.frame().origin().to_vec()),
            d,
        });
    }
    for edge in body.edges() {
        let line = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if !line || fins.len() != 2 || fins.first() == fins.get(1) {
            return None;
        }
    }
    Some(ins)
}

/// A plane's key: a moved face's plane or an edge's step plane, deduplicated by geometry.
type Key = usize;

/// The raw offset: planes by key, corners by the keys they meet at, polygons.
struct Soup {
    planes: Vec<Pl>,
    points: Vec<Vec3>,
    polys: Vec<Poly>,
    /// The key of each polygon's plane.
    on: Vec<Key>,
    /// The keys whose plane another plane a told-apart distance away was joined to
    /// ([`Builder::plane`]), with the largest such distance over the key's polygons
    /// ([`Soup::gaps`]).
    joined: BTreeMap<Key, f64>,
    /// The corners [`Soup::weld`] moved past `told`, as one join (PF3879).
    welded: Option<Join>,
}

impl Soup {
    /// The raw offset of `ins` on `body`, `None` when a vertex is outside this build.
    fn raw(
        body: &Brep,
        ins: &[In],
        tol: f64,
        told: f64,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
    ) -> Result<Option<Self>, OffsetError> {
        let mut b = Builder {
            planes: Vec::new(),
            points: Vec::new(),
            corners: BTreeMap::new(),
            tol,
            joined: BTreeMap::new(),
        };
        let face_in = |f: FaceId| ins.iter().find(|i| i.id == f).copied();
        let coplanar =
            |a: &In, g: &In| (a.n - g.n).max_dimension() <= SAME_DIR && (a.h - g.h).abs() <= tol;
        let mut polys = Vec::new();
        let mut on = Vec::new();
        // Each use's corners at its start and end, by (edge, face).
        let mut ends: BTreeMap<(EdgeId, FaceId), (usize, usize)> = BTreeMap::new();
        // Each corner of four faces read once, so every face round it takes one split.
        let mut splits: BTreeMap<VertexId, Split> = BTreeMap::new();
        for face in body.faces() {
            let Some(me) = face_in(face.id()) else {
                return Ok(None);
            };
            let fk = b.plane(Pl {
                n: me.n,
                c: me.h + me.d,
            });
            let Surface::Plane(pl) = face.surface() else {
                return Ok(None);
            };
            // Loops run round the surface's normal: a face whose material is on the
            // normal's side runs the other way round its outward normal.
            let turned = pl.frame().z().as_vec().dot(me.n) < 0.0;
            for lp in face.loops() {
                let uses: Vec<_> = lp.uses().collect();
                let k = uses.len();
                // The plane across each use.
                let mut across = Vec::with_capacity(k);
                for u in &uses {
                    let e = u.edge();
                    let Some(other) = e
                        .fins()
                        .map(|f| f.face)
                        .find(|&f| f != face.id())
                        .and_then(face_in)
                    else {
                        return Ok(None);
                    };
                    if (me.n + other.n).max_dimension() <= SAME_DIR && (me.h + other.h).abs() <= tol
                    {
                        return Ok(None);
                    }
                    let key = if coplanar(&me, &other) {
                        let Some(s) = b.step(&e, me.n) else {
                            return Ok(None);
                        };
                        s
                    } else {
                        b.plane(Pl {
                            n: other.n,
                            c: other.h + other.d,
                        })
                    };
                    across.push(key);
                }
                // Corners at each use's start: one, or two where the neighbours are parallel.
                let mut at_start: Vec<(usize, usize)> = Vec::with_capacity(k);
                for (i, u) in uses.iter().enumerate() {
                    budget.charge(1).map_err(exhausted)?;
                    let a = get(&across, (i + k - 1) % k, 0);
                    let bk = get(&across, i, 0);
                    let pair = if b.parallel(a, bk) {
                        let prev = uses.get((i + k - 1) % k).map(|p| p.edge().id());
                        let v = u.start();
                        let third: Vec<_> = v
                            .edges()
                            .filter(|e| Some(e.id()) != prev && e.id() != u.edge().id())
                            .collect();
                        let [e3] = third.as_slice() else {
                            return Err(topology(asks));
                        };
                        let fins: Vec<In> = e3.fins().filter_map(|f| face_in(f.face)).collect();
                        let [g, h] = fins.as_slice() else {
                            return Ok(None);
                        };
                        let Some(s) = b.step(e3, g.n) else {
                            return Ok(None);
                        };
                        if !coplanar(g, h) {
                            return Err(topology(asks));
                        }
                        let first = b.corner(fk, a, s).ok_or_else(|| topology(asks))?;
                        let second = b.corner(fk, s, bk).ok_or_else(|| topology(asks))?;
                        (first, second)
                    } else if let Some(o) = match splits
                        .entry(u.start().id())
                        .or_insert_with(|| split(u.start(), ins, tol))
                    {
                        Split::Kept => None,
                        Split::Joins(x, y) => joined_to((*x, *y), face.id()),
                    } {
                        // A corner of four faces that parts into an edge, this face one of
                        // the two it joins (`split`): two corners, through the joined face.
                        let Some(g) = face_in(o) else {
                            return Ok(None);
                        };
                        let ok = b.plane(Pl {
                            n: g.n,
                            c: g.h + g.d,
                        });
                        let first = b.corner(fk, a, ok).ok_or_else(|| topology(asks))?;
                        let second = b.corner(fk, ok, bk).ok_or_else(|| topology(asks))?;
                        (first, second)
                    } else {
                        let c = b.corner(fk, a, bk).ok_or_else(|| topology(asks))?;
                        (c, c)
                    };
                    at_start.push(pair);
                }
                let mut pts = Vec::with_capacity(2 * k);
                for (i, u) in uses.iter().enumerate() {
                    let (first, second) = get(&at_start, i, (0, 0));
                    pts.push(first);
                    pts.push(second);
                    let end = get(&at_start, (i + 1) % k, (0, 0)).0;
                    let run = if turned { (end, second) } else { (second, end) };
                    ends.insert((u.edge().id(), face.id()), run);
                }
                if turned {
                    pts.reverse();
                }
                polys.push(Poly {
                    pts,
                    src: Src::Face(face.id()),
                });
                on.push(fk);
            }
        }
        // Step faces where two coplanar sides move apart.
        for edge in body.edges() {
            let mut fins = edge.fins();
            let (Some(fa), Some(fb)) = (fins.next(), fins.next()) else {
                continue;
            };
            let (Some(a), Some(g)) = (face_in(fa.face), face_in(fb.face)) else {
                continue;
            };
            if !coplanar(&a, &g) || (a.d - g.d).abs() <= tol {
                continue;
            }
            let (Some(&(a_s, a_e)), Some(&(b_s, b_e)), Some(s)) = (
                ends.get(&(edge.id(), a.id)),
                ends.get(&(edge.id(), g.id)),
                b.step(&edge, a.n),
            ) else {
                return Ok(None);
            };
            // a runs v_s to v_e, g runs v_e to v_s: g's start is at v_e, its end at v_s.
            polys.push(Poly {
                pts: vec![a_e, a_s, b_e, b_s],
                src: Src::Step(edge.id()),
            });
            on.push(s);
        }
        let mut soup = Self {
            planes: b.planes,
            points: b.points,
            polys,
            on,
            joined: BTreeMap::new(),
            welded: None,
        };
        soup.welded = soup.weld(tol, told);
        if !soup.closed() {
            return Err(topology(asks));
        }
        soup.joined = soup.gaps(&b.joined, told);
        Ok(Some(soup))
    }

    /// The largest distance, over the key's polygons, between each key's plane and the
    /// planes [`Builder::plane`] joined to it, kept where it is past `told` (PF3478). Two
    /// planes joined may differ in direction as well as in constant (by up to [`SAME_DIR`]),
    /// so their constants alone do not say how far apart they stand where the faces are.
    fn gaps(&self, joined: &BTreeMap<Key, Vec<Pl>>, told: f64) -> BTreeMap<Key, f64> {
        let mut gaps = BTreeMap::new();
        for (poly, &key) in self.polys.iter().zip(&self.on) {
            let Some(others) = joined.get(&key) else {
                continue;
            };
            let base = get(&self.planes, key, Pl { n: ZERO, c: 0.0 });
            for &other in others {
                let gap = self.apart(poly, base, other);
                if gap > told {
                    let at = gaps.entry(key).or_insert(0.0);
                    *at = f64::max(*at, gap);
                }
            }
        }
        gaps
    }

    /// How far the plane `other` stands from `base` over `poly`'s corners, the most. The
    /// two differ by an affine function, so the most over the polygon is at a corner; the
    /// corners lie on `base` (to rounding), and the difference is read as one, its own
    /// rounding far under a polygon's (the two planes agree to [`SAME_DIR`] and the zone).
    fn apart(&self, poly: &Poly, base: Pl, other: Pl) -> f64 {
        let (dn, dc) = (other.n - base.n, other.c - base.c);
        poly.pts
            .iter()
            .map(|&i| (dn.dot(self.point(i)) - dc).abs())
            .fold(0.0, f64::max)
    }

    /// Joins corners within `tol` (the first stands for the rest) and drops repeated
    /// corners and polygons left with no area. A corner joined moves to the first's place,
    /// by the distance between them; the polygons holding a corner moved past `told` are
    /// named and recorded as one join (PF3879): the record's area theirs before the weld,
    /// its bound the volume their move can sweep ([`Soup::swept`], at the farthest corner
    /// moved read up by `told`). Which corners join is unchanged.
    fn weld(&mut self, tol: f64, told: f64) -> Option<Join> {
        let mut rep: Vec<usize> = Vec::with_capacity(self.points.len());
        // how far each corner moves to its representative
        let mut moved: Vec<f64> = Vec::with_capacity(self.points.len());
        for (i, &p) in self.points.iter().enumerate() {
            let r = (0..i)
                .find(|&j| get(&rep, j, j) == j && (get(&self.points, j, ZERO) - p).length() <= tol)
                .unwrap_or(i);
            moved.push((get(&self.points, r, ZERO) - p).length());
            rep.push(r);
        }
        let mut keep_polys = Vec::new();
        let mut keep_on = Vec::new();
        let (mut on, mut far, mut held) = (Vec::new(), 0.0_f64, Vec::new());
        for (poly, &key) in self.polys.iter().zip(&self.on) {
            let by = poly
                .pts
                .iter()
                .map(|&p| get(&moved, p, 0.0))
                .fold(0.0, f64::max);
            if by > told {
                let e = match poly.src {
                    Src::Face(f) => Entity::Face(f),
                    Src::Step(e) => Entity::Edge(e),
                };
                if !on.contains(&e) {
                    on.push(e);
                }
                far = far.max(by);
                held.push(poly.clone());
            }
            let mut pts: Vec<usize> = Vec::with_capacity(poly.pts.len());
            for &p in &poly.pts {
                let r = get(&rep, p, p);
                if pts.last() != Some(&r) {
                    pts.push(r);
                }
            }
            while pts.len() > 1 && pts.first() == pts.last() {
                pts.pop();
            }
            if pts.len() >= 3 {
                keep_polys.push(Poly { pts, src: poly.src });
                keep_on.push(key);
            }
        }
        self.polys = keep_polys;
        self.on = keep_on;
        if held.is_empty() {
            return None;
        }
        on.sort_unstable();
        // the corners as they stood before the weld (it only renumbers them)
        let area: f64 = held.iter().map(|poly| self.fan_area(poly)).sum();
        // each triangle's area good to a few roundings, their sum to `gamma(k)` of itself
        let area = area * (1.0 + gamma(8 + held.len()));
        Some(Join {
            on,
            removed: Removed {
                how: Removal::Collapsed,
                area,
                bound: self.swept(&held, far + told),
            },
        })
    }

    /// An upper bound on the volume `polys` sweep while each of their corners moves by at
    /// most `r` (PF3879), rounding included. A point of a fan triangle moves by at most
    /// the most its corners move, so the volume it sweeps is at most `r` times the most
    /// area it takes on the way; with sides `u` and `w` from its first corner each changing
    /// by at most `2 r`, that area is at most its own plus `r (|u| + |w|) + 2 r^2`. The
    /// winding of the polygons changes only where they sweep.
    fn swept(&self, polys: &[Poly], r: f64) -> f64 {
        let mut grown = 0.0;
        let mut tris = 0;
        for poly in polys {
            let k = poly.pts.len();
            let o = self.point(get(&poly.pts, 0, 0));
            for j in 1..k.saturating_sub(1) {
                let (u, w) = (
                    self.point(get(&poly.pts, j, 0)) - o,
                    self.point(get(&poly.pts, j + 1, 0)) - o,
                );
                grown += 0.5 * u.cross(w).length() + r * (u.length() + w.length()) + 2.0 * r * r;
                tris += 1;
            }
        }
        // each triangle's term good to a few roundings, their sum to `gamma(k)` of itself
        grown * r * (1.0 + gamma(16 + tris))
    }

    /// The polygon's area: the sum of its fan triangles' areas.
    fn fan_area(&self, poly: &Poly) -> f64 {
        let k = poly.pts.len();
        let o = self.point(get(&poly.pts, 0, 0));
        (1..k.saturating_sub(1))
            .map(|j| {
                let (a, b) = (
                    self.point(get(&poly.pts, j, 0)),
                    self.point(get(&poly.pts, j + 1, 0)),
                );
                0.5 * (a - o).cross(b - o).length()
            })
            .sum()
    }

    /// Every edge of the polygons is matched by one running the other way.
    fn closed(&self) -> bool {
        let mut count: BTreeMap<(usize, usize), i64> = BTreeMap::new();
        for poly in &self.polys {
            let k = poly.pts.len();
            for i in 0..k {
                let (a, b) = (get(&poly.pts, i, 0), get(&poly.pts, (i + 1) % k, 0));
                if a < b {
                    *count.entry((a, b)).or_insert(0) += 1;
                } else {
                    *count.entry((b, a)).or_insert(0) -= 1;
                }
            }
        }
        count.values().all(|&c| c == 0)
    }

    fn point(&self, i: usize) -> Vec3 {
        get(&self.points, i, ZERO)
    }

    /// The polygon's area vector (twice its area along its normal).
    fn area(&self, poly: &Poly) -> Vec3 {
        let k = poly.pts.len();
        let mut s = ZERO;
        let o = self.point(get(&poly.pts, 0, 0));
        for i in 1..k.saturating_sub(1) {
            let (a, b) = (
                self.point(get(&poly.pts, i, 0)),
                self.point(get(&poly.pts, i + 1, 0)),
            );
            s += (a - o).cross(b - o);
        }
        s
    }

    /// The distinct planes the polygons lie on, each with its polygons, in key order.
    fn groups(&self, tol: f64) -> Vec<Group> {
        let mut groups: Vec<Group> = Vec::new();
        for (p, &key) in self.on.iter().enumerate() {
            let pl = get(&self.planes, key, Pl { n: ZERO, c: 0.0 });
            let (m, c) = canonical(pl);
            let joined = self.joined.get(&key).copied().unwrap_or(0.0);
            if let Some(g) = groups
                .iter_mut()
                .find(|g| (g.m - m).max_dimension() <= SAME_DIR && (g.c - c).abs() <= tol)
            {
                g.polys.push(p);
                // how far the polygon's plane stands from the group's where it lies, its
                // tilt included (PF3478)
                let poly = self.polys.get(p);
                let apart = poly.map_or(0.0, |poly| {
                    self.apart(poly, Pl { n: g.m, c: g.c }, Pl { n: m, c })
                });
                g.gap = g.gap.max(apart).max(joined);
            } else {
                groups.push(Group {
                    m,
                    c,
                    polys: vec![p],
                    gap: joined,
                });
            }
        }
        groups
    }

    /// The join `g` stands for, where it joined planes the inputs tell apart (`gap` past
    /// `told`, under the zone): the faces and step edges on it, and a record whose area
    /// bounds the result's faces on it (each lies inside the group's polygons, as the
    /// winding below the plane less that above is theirs: the sum of their fan triangles'
    /// areas, rounded up) and whose bound is that area times the gap read up by `told`.
    fn joined(&self, g: &Group, told: f64) -> Option<Join> {
        if g.gap <= told {
            return None;
        }
        let (on, area) = self.on_and_area(&g.polys);
        Some(Join {
            on,
            removed: Removed {
                how: Removal::Collapsed,
                area,
                bound: area * (g.gap + told) * (1.0 + gamma(1)),
            },
        })
    }

    /// The join [`Soup::faces_on`] made on the plane of `g` where it moved points past
    /// `told` (PF3879): the faces and step edges on the plane, the area of its polygons
    /// (as [`Soup::joined`]), and as bound the volume the polygons holding the moved points
    /// may sweep ([`Soup::swept`]). Moved along the plane, its own polygons sweep none, but
    /// a face beside it follows the outline when the body is put together, and a corner
    /// taken onto the plane moves its polygon across it.
    fn moved_on(&self, g: &Group, moved: &Moved, told: f64) -> Option<Join> {
        if moved.by <= told {
            return None;
        }
        let (on, area) = self.on_and_area(&g.polys);
        let holding: Vec<Poly> = g
            .polys
            .iter()
            .chain(&moved.beside)
            .filter_map(|&i| self.polys.get(i).cloned())
            .collect();
        Some(Join {
            on,
            removed: Removed {
                how: Removal::Collapsed,
                area,
                bound: self.swept(&holding, moved.by + told),
            },
        })
    }

    /// The faces and step edges the polygons `polys` lie on, and an upper bound on their
    /// area: the sum of their fan triangles' areas, rounded up.
    fn on_and_area(&self, polys: &[usize]) -> (Vec<Entity>, f64) {
        let mut on = Vec::new();
        let mut area = 0.0;
        for &i in polys {
            let Some(poly) = self.polys.get(i) else {
                continue;
            };
            let e = match poly.src {
                Src::Face(f) => Entity::Face(f),
                Src::Step(e) => Entity::Edge(e),
            };
            if !on.contains(&e) {
                on.push(e);
            }
            area += self.fan_area(poly);
        }
        on.sort_unstable();
        // each triangle's area good to a few roundings, their sum to `gamma(k)` of itself
        (on, area * (1.0 + gamma(8 + polys.len())))
    }

    /// The result's faces on the plane of `g`.
    fn faces_on(
        &self,
        g: &Group,
        tol: f64,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Out>, Moved), OffsetError> {
        let o = g.m * g.c;
        let hint = if g.m.x.abs() < 0.6 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let Some(frame) = Frame::new(o.to_point(), g.m, hint) else {
            return Err(topology(asks));
        };
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let flat = |p: Vec3| Point2::new((p - o).dot(x), (p - o).dot(y));
        let lift = |q: Point2| o + x * q.x + y * q.y;
        let mut cop: Vec<(Vec<Point2>, bool, Src)> = Vec::new();
        let mut above: Vec<Cover> = Vec::new();
        let mut segs: Vec<[Point2; 2]> = Vec::new();
        let mut moved = Moved {
            by: 0.0,
            beside: Vec::new(),
        };
        for (i, poly) in self.polys.iter().enumerate() {
            budget.charge(poly.pts.len() as u64).map_err(exhausted)?;
            let pts: Vec<Vec3> = poly.pts.iter().map(|&p| self.point(p)).collect();
            if g.polys.contains(&i) {
                let flat_pts: Vec<Point2> = pts.iter().map(|&p| flat(p)).collect();
                let k = flat_pts.len();
                for j in 0..k {
                    segs.push([
                        get(&flat_pts, j, Point2::new(0.0, 0.0)),
                        get(&flat_pts, (j + 1) % k, Point2::new(0.0, 0.0)),
                    ]);
                }
                let up = self.area(poly).dot(g.m) > 0.0;
                cop.push((flat_pts, up, poly.src));
                continue;
            }
            let side: Vec<f64> = pts
                .iter()
                .map(|&p| {
                    let s = g.m.dot(p) - g.c;
                    if s.abs() <= tol { 0.0 } else { s }
                })
                .collect();
            if side.iter().all(|&s| s < 0.0) {
                continue;
            }
            let square = self
                .area(poly)
                .normalized()
                .is_none_or(|n| n.as_vec().dot(g.m).abs() < SQUARE);
            // Strictly above: neither clip contributes a section edge
            // and the upper clip keeps the original vertices in order.
            if side.iter().all(|&s| s > 0.0) {
                if !square && pts.len() >= 3 {
                    above.push(Cover::new(pts.into_iter().map(flat).collect()));
                }
                continue;
            }
            for keep_above in [true, false] {
                let (clipped, on_plane) = clip(&poly.pts, &pts, &side, keep_above);
                if !on_plane.is_empty() && !moved.beside.contains(&i) {
                    moved.beside.push(i);
                }
                for [a, b] in on_plane {
                    // a corner within `tol` of the plane is taken onto it (PF3879)
                    for p in [a, b] {
                        moved.by = moved.by.max((g.m.dot(p) - g.c).abs());
                    }
                    segs.push([flat(a), flat(b)]);
                }
                if keep_above && !square && clipped.len() >= 3 {
                    above.push(Cover::new(clipped.iter().map(|&p| flat(p)).collect()));
                }
            }
        }
        let Arranged {
            pieces,
            moved: joined,
        } = arrange(&segs, tol, budget, stop)?;
        moved.by = moved.by.max(joined);
        budget
            .charge((pieces.len() * (segs.len() + 1)) as u64)
            .map_err(exhausted)?;
        // A sample bounds the solid only where the positive fill changes
        // across the plane. Read each winding once for both orientations.
        let facing = |q: Point2| {
            let on = cop.iter().map(|p| wind(&p.0, q)).sum::<i32>();
            if on == 0 {
                return None;
            }
            // The crossing rule counts a lower endpoint but not an upper
            // one. Outside that half-open span no edge can contribute.
            let over = above
                .iter()
                .filter(|p| p.lo.y <= q.y && q.y < p.hi.y)
                .map(|p| wind(&p.pts, q))
                .sum::<i32>();
            let below = over + on >= 1;
            (below != (over >= 1)).then_some(below)
        };
        let mut upward = Vec::new();
        let mut downward = Vec::new();
        for (k, &[a, b]) in pieces.iter().enumerate() {
            let (l, r) = sampled(&pieces, k, [a, b], &above);
            let (left, right) = (facing(l), facing(r));
            if left == right {
                continue;
            }
            // Direct each piece with the selected side on its left.
            if let Some(up) = left {
                (if up { &mut upward } else { &mut downward }).push((a, b, l));
            }
            if let Some(up) = right {
                (if up { &mut upward } else { &mut downward }).push((b, a, r));
            }
        }
        let mut faces = Vec::new();
        for (up, kept) in [(true, upward), (false, downward)] {
            for (outer, holes, inside) in
                chain(&kept, tol, budget, stop)?.ok_or_else(|| topology(asks))?
            {
                let mut loops = vec![outer];
                loops.extend(holes);
                let mut srcs: Vec<Src> = cop
                    .iter()
                    .filter(|p| p.1 == up && inside.iter().any(|&q| wind(&p.0, q) != 0))
                    .map(|p| p.2)
                    .collect();
                srcs.sort_unstable();
                srcs.dedup();
                let loops3: Vec<Vec<Vec3>> = loops
                    .into_iter()
                    .map(|l| {
                        let mut l: Vec<Vec3> = l.into_iter().map(lift).collect();
                        if !up {
                            l.reverse();
                        }
                        l
                    })
                    .collect();
                faces.push(Out {
                    n: if up { g.m } else { -g.m },
                    c: if up { g.c } else { -g.c },
                    loops: loops3,
                    srcs,
                    inside: lift(get(&inside, 0, Point2::new(0.0, 0.0))),
                });
            }
        }
        Ok((faces, moved))
    }
}

/// How far [`Soup::faces_on`] moved points on a plane (PF3879): the farthest it took a
/// corner of a polygon crossing the plane onto it or [`arrange`] joined two points, and the
/// polygons crossing the plane that gave it segments.
struct Moved {
    by: f64,
    beside: Vec<usize>,
}

/// A plane of the raw offset and the polygons on it.
struct Group {
    m: Vec3,
    c: f64,
    polys: Vec<usize>,
    /// The largest distance between two planes joined into this one, 0 for none.
    gap: f64,
}

/// The plane with its normal turned so its largest component is positive (ties to the
/// first axis).
fn canonical(pl: Pl) -> (Vec3, f64) {
    let a = [pl.n.x, pl.n.y, pl.n.z];
    let mut big = 0.0_f64;
    let mut sign = 1.0;
    for v in a {
        if v.abs() > big + 1e-12 {
            big = v.abs();
            sign = v.signum();
        }
    }
    (pl.n * sign, pl.c * sign)
}

/// How a corner of the body parts in the raw offset.
#[derive(Debug, Clone, Copy)]
enum Split {
    /// The default corners: three faces, faces on parallel planes, or four round a corner
    /// whose edges mix in any other way than one unlike three (whose corners close up only
    /// where the moved planes still meet in one point; else the raw offset is not closed
    /// and the change of topology is refused).
    Kept,
    /// Four faces round a convex or concave corner, or round one whose four edges are one
    /// unlike three: the two named, opposite at the corner, become neighbours along a new
    /// edge.
    Joins(FaceId, FaceId),
}

/// The face `me` joins at a split corner, if it is one of the pair.
fn joined_to(pair: (FaceId, FaceId), me: FaceId) -> Option<FaceId> {
    match pair {
        (x, y) if x == me => Some(y),
        (x, y) if y == me => Some(x),
        _ => None,
    }
}

/// How the corner `v` parts (research 80 `OF13 as built`). Four plane faces round a
/// corner move to planes that in general no longer meet in one point, and each face's
/// default corner (its plane with its two neighbours') leaves a gap: the corner becomes an
/// edge between two opposite faces (the pin's wr657 lesson, "the corner becomes the edge the
/// offset needs"). Near a convex corner the body is the intersection of the four faces'
/// half-spaces, so the moved corner is their intersection's: faces `b` and `d` join when the
/// meet of `a`, `b` and `d` lies inside `c`'s moved half-space, else `a` and `c` join. Near a
/// concave corner the body is the union, and the test turns round. Faces on one plane,
/// three faces, or moved planes that still meet in one point keep the default corners.
fn split(v: scx_brep::Vertex<'_>, ins: &[In], tol: f64) -> Split {
    let edges: Vec<_> = v.edges().collect();
    if edges.len() != 4 {
        return Split::Kept;
    }
    let face_in = |f: FaceId| ins.iter().find(|i| i.id == f).copied();
    let mut faces: Vec<FaceId> = Vec::with_capacity(4);
    let mut pairs: Vec<(FaceId, FaceId)> = Vec::with_capacity(4);
    for e in &edges {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let [x, y] = fins.as_slice() else {
            return Split::Kept;
        };
        if x == y {
            return Split::Kept;
        }
        pairs.push((*x.min(y), *x.max(y)));
        for f in [*x, *y] {
            if !faces.contains(&f) {
                faces.push(f);
            }
        }
    }
    faces.sort_unstable();
    let Ok(four) = <[FaceId; 4]>::try_from(faces) else {
        return Split::Kept;
    };
    let Some(planes) = four
        .iter()
        .map(|&f| face_in(f))
        .collect::<Option<Vec<In>>>()
    else {
        return Split::Kept;
    };
    for (i, p) in planes.iter().enumerate() {
        for q in planes.iter().skip(i + 1) {
            if p.n.cross(q.n).max_dimension() <= 1e-9 {
                return Split::Kept;
            }
        }
    }
    // Convex: every far end of the corner's edges behind every face's own plane; concave:
    // in front of every one it does not lie on.
    let ends: Vec<Vec3> = edges
        .iter()
        .map(|e| {
            let far = if e.start().id() == v.id() {
                e.end()
            } else {
                e.start()
            };
            far.point().to_vec()
        })
        .collect();
    let side = |s: f64| s.abs() <= tol;
    let convex = planes
        .iter()
        .all(|p| ends.iter().all(|q| p.n.dot(*q) - p.h <= tol));
    let concave = planes
        .iter()
        .all(|p| ends.iter().all(|q| p.n.dot(*q) - p.h >= -tol))
        && !planes
            .iter()
            .all(|p| ends.iter().all(|q| side(p.n.dot(*q) - p.h)));
    if !convex && !concave {
        return mixed(v, &edges, &pairs, &planes, tol);
    }
    // The faces opposite each other share no edge at the corner: (a, c) and (b, d).
    let meets = |x: FaceId, y: FaceId| pairs.contains(&(x.min(y), x.max(y)));
    let [f0, f1, f2, f3] = four;
    let (a, b, c, d) = if !meets(f0, f1) {
        (f0, f2, f1, f3)
    } else if !meets(f0, f2) {
        (f0, f1, f2, f3)
    } else {
        (f0, f1, f3, f2)
    };
    if meets(a, c) || meets(b, d) {
        return Split::Kept;
    }
    let moved = |f: FaceId| planes.iter().find(|p| p.id == f).map(|p| (p.n, p.h + p.d));
    let (Some(ma), Some(mb), Some(mc), Some(md)) = (moved(a), moved(b), moved(c), moved(d)) else {
        return Split::Kept;
    };
    let Some(at) = meet3(ma, mb, md) else {
        return Split::Joins(a, c);
    };
    let (nc, cc) = mc;
    // The moved planes still meet in one point: the default corners close up.
    if (nc.dot(at) - cc).abs() <= tol {
        return Split::Kept;
    }
    let inside = nc.dot(at) <= cc;
    if inside == convex {
        Split::Joins(b, d)
    } else {
        Split::Joins(a, c)
    }
}

/// How a corner of four plane faces parts when one of its edges is unlike the other three
/// (the pin's #28040, a loft continued flush by an extrusion: three edges convex and one
/// concave, or the reverse). Let `p` and `q` be the faces at the odd edge, `s` the other
/// face beside `q` and `r` the one beside `p`. Where the three are convex the body near the
/// corner is `r ∩ s ∩ (p ∪ q)`, and so is the moved body in the moved half-spaces; where they
/// are concave, its complement is. Along the odd edge's moved line the body ends at `r`'s or
/// at `s`'s moved plane, whichever it meets first: if the meet of `p`, `q` and `s` lies
/// inside `r`'s moved half-space (outside it, for concave), the line ends on `s`, a corner of
/// `p`, `q` and `s`, and `p` joins `s`; else `q` joins `r`. Each edge is read by its far
/// neighbour: the other edge of one face at the corner ends behind the other face's plane
/// (convex) or in front of it (concave); an edge where that end lies on the plane keeps the
/// default corners.
fn mixed(
    v: scx_brep::Vertex<'_>,
    edges: &[scx_brep::Edge<'_>],
    pairs: &[(FaceId, FaceId)],
    planes: &[In],
    tol: f64,
) -> Split {
    let plane = |f: FaceId| planes.iter().find(|p| p.id == f).copied();
    let far = |e: &scx_brep::Edge<'_>| {
        let end = if e.start().id() == v.id() {
            e.end()
        } else {
            e.start()
        };
        end.point().to_vec()
    };
    // Each edge's kind: `Some(true)` convex, `Some(false)` concave.
    let mut kinds = Vec::with_capacity(4);
    for (i, &(x, y)) in pairs.iter().enumerate() {
        let next = pairs
            .iter()
            .enumerate()
            .find(|&(j, &(a, b))| j != i && (a == y || b == y));
        let (Some((j, _)), Some(px)) = (next, plane(x)) else {
            return Split::Kept;
        };
        let Some(e) = edges.get(j) else {
            return Split::Kept;
        };
        let s = px.n.dot(far(e)) - px.h;
        if s.abs() <= tol {
            return Split::Kept;
        }
        kinds.push(s < 0.0);
    }
    let convex = kinds.iter().filter(|&&k| k).count();
    if convex != 1 && convex != 3 {
        return Split::Kept;
    }
    let rest_convex = convex == 3;
    let Some(odd) = kinds.iter().position(|&k| k != rest_convex) else {
        return Split::Kept;
    };
    let Some(&(p, q)) = pairs.get(odd) else {
        return Split::Kept;
    };
    let meets = |x: FaceId, y: FaceId| pairs.contains(&(x.min(y), x.max(y)));
    let others: Vec<FaceId> = planes
        .iter()
        .map(|i| i.id)
        .filter(|&f| f != p && f != q)
        .collect();
    let [o0, o1] = others.as_slice() else {
        return Split::Kept;
    };
    let (s, r) = if meets(q, *o0) {
        (*o0, *o1)
    } else {
        (*o1, *o0)
    };
    if !(meets(q, s) && meets(p, r) && meets(r, s)) {
        return Split::Kept;
    }
    let moved = |f: FaceId| plane(f).map(|i| (i.n, i.h + i.d));
    let (Some(mp), Some(mq), Some(ms), Some((nr, cr))) = (moved(p), moved(q), moved(s), moved(r))
    else {
        return Split::Kept;
    };
    let Some(at) = meet3(mp, mq, ms) else {
        return Split::Kept;
    };
    // The moved planes still meet in one point: the default corners close up.
    if (nr.dot(at) - cr).abs() <= tol {
        return Split::Kept;
    }
    if (nr.dot(at) <= cr) == rest_convex {
        Split::Joins(p, s)
    } else {
        Split::Joins(q, r)
    }
}

/// The point on three planes `n . x = c`, `None` when they do not meet in one.
fn meet3(p1: (Vec3, f64), p2: (Vec3, f64), p3: (Vec3, f64)) -> Option<Vec3> {
    let (c23, c31, c12) = (p2.0.cross(p3.0), p3.0.cross(p1.0), p1.0.cross(p2.0));
    let det = p1.0.dot(c23);
    if det.abs() < 1e-9 {
        return None;
    }
    Some((c23 * p1.1 + c31 * p2.1 + c12 * p3.1) / det)
}

/// Planes and corners by key, for the raw offset.
struct Builder {
    planes: Vec<Pl>,
    points: Vec<Vec3>,
    corners: BTreeMap<[Key; 3], Option<usize>>,
    tol: f64,
    /// Each key's joined planes that differ from its own (direction or constant), for
    /// [`Soup::gaps`] to read over the key's polygons.
    joined: BTreeMap<Key, Vec<Pl>>,
}

impl Builder {
    /// The key of `pl`, the same for one plane however it was reached (either sense).
    fn plane(&mut self, pl: Pl) -> Key {
        let (m, c) = canonical(pl);
        if let Some(k) = self.planes.iter().position(|q| {
            let (qm, qc) = canonical(*q);
            (qm - m).max_dimension() <= SAME_DIR && (qc - c).abs() <= self.tol
        }) {
            let (km, kc) = canonical(get(&self.planes, k, pl));
            if km != m || kc != c {
                let at = self.joined.entry(k).or_default();
                if !at.iter().any(|q| q.n == m && q.c == c) {
                    at.push(Pl { n: m, c });
                }
            }
            return k;
        }
        self.planes.push(Pl { n: m, c });
        self.planes.len() - 1
    }

    /// The step plane of a line edge on faces of normal `n`: through it, square to them.
    fn step(&mut self, e: &scx_brep::Edge<'_>, n: Vec3) -> Option<Key> {
        let (a, b) = (e.start().point(), e.end().point());
        let s = n.cross(b - a).normalized()?.as_vec();
        Some(self.plane(Pl {
            n: s,
            c: s.dot(a.to_vec()),
        }))
    }

    fn parallel(&self, a: Key, b: Key) -> bool {
        let (pa, pb) = (
            get(&self.planes, a, Pl { n: ZERO, c: 0.0 }),
            get(&self.planes, b, Pl { n: ZERO, c: 0.0 }),
        );
        pa.n.cross(pb.n).max_dimension() <= 1e-9
    }

    /// The meet of three planes, solved once per set of keys; `None` when they do not meet
    /// in a point.
    fn corner(&mut self, a: Key, b: Key, c: Key) -> Option<usize> {
        let mut keys = [a, b, c];
        keys.sort_unstable();
        if let Some(&p) = self.corners.get(&keys) {
            return p;
        }
        let [p1, p2, p3] = keys.map(|k| get(&self.planes, k, Pl { n: ZERO, c: 0.0 }));
        let (c23, c31, c12) = (p2.n.cross(p3.n), p3.n.cross(p1.n), p1.n.cross(p2.n));
        let det = p1.n.dot(c23);
        let at = if det.abs() < 1e-9 {
            None
        } else {
            let p = (c23 * p1.c + c31 * p2.c + c12 * p3.c) / det;
            self.points.push(p);
            Some(self.points.len() - 1)
        };
        self.corners.insert(keys, at);
        at
    }
}

/// The part of a polygon (`ids`, `pts`, `side`: signed distances, zero on the plane) on one
/// side of the plane, and its edges lying in the plane (Sutherland and Hodgman). A crossing
/// is computed from its edge's ends in id order, so two polygons sharing the edge share it.
fn clip(
    ids: &[usize],
    pts: &[Vec3],
    side: &[f64],
    keep_above: bool,
) -> (Vec<Vec3>, Vec<[Vec3; 2]>) {
    let k = pts.len();
    let keep = |s: f64| if keep_above { s >= 0.0 } else { s <= 0.0 };
    let mut out: Vec<(Vec3, bool)> = Vec::with_capacity(k + 2);
    for i in 0..k {
        let j = (i + 1) % k;
        let (a, b) = (get(pts, i, ZERO), get(pts, j, ZERO));
        let (sa, sb) = (get(side, i, 0.0), get(side, j, 0.0));
        if keep(sa) {
            out.push((a, sa == 0.0));
        }
        if (sa > 0.0 && sb < 0.0) || (sa < 0.0 && sb > 0.0) {
            let (p, q, sp, sq) = if get(ids, i, 0) < get(ids, j, 0) {
                (a, b, sa, sb)
            } else {
                (b, a, sb, sa)
            };
            out.push((p + (q - p) * (sp / (sp - sq)), true));
        }
    }
    let n = out.len();
    let mut on = Vec::new();
    for i in 0..n {
        let (a, b) = (
            out.get(i).copied().unwrap_or((ZERO, false)),
            out.get((i + 1) % n).copied().unwrap_or((ZERO, false)),
        );
        if a.1 && b.1 && n >= 2 {
            on.push([a.0, b.0]);
        }
    }
    (out.into_iter().map(|p| p.0).collect(), on)
}

fn cross2(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The first vertex within `tol`, or a new one, and how far the point moved.
/// A component alone can rule out a match. Keep the rounded length for
/// the decision at the boundary and the distance recorded by the join.
fn vertex(verts: &mut Vec<Point2>, p: Point2, tol: f64) -> (usize, f64) {
    for (i, &q) in verts.iter().enumerate() {
        let d = q - p;
        if d.x.abs() <= tol && d.y.abs() <= tol {
            let by = d.length();
            if by <= tol {
                return (i, by);
            }
        }
    }
    verts.push(p);
    (verts.len() - 1, 0.0)
}

/// The pieces of an arrangement and the farthest a point of it moved in the joining.
struct Arranged {
    pieces: Vec<[Point2; 2]>,
    /// The farthest a segment's end or cut moved to join another place within `tol`: a
    /// short segment dropped (its length), an end taken as the first within `tol` (their
    /// distance), a cut within `tol` of the last taken as it, a short piece dropped (its
    /// length). Read by the caller; which points join does not depend on it (PF3879).
    moved: f64,
}

/// The segments cut where they cross or overlap, joined at ends within `tol`, each piece
/// once. Each segment charges `budget` the segments it is cut against, before the cuts, and
/// polls `stop` (PF1443).
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
fn arrange(
    segs: &[[Point2; 2]],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Arranged, OffsetError> {
    // a short segment dropped moves its ends together by its length
    let mut moved = segs
        .iter()
        .map(|s| (s[1] - s[0]).length())
        .filter(|&len| len <= tol)
        .fold(0.0_f64, f64::max);
    let segs: Vec<[Point2; 2]> = segs
        .iter()
        .copied()
        .filter(|s| (s[1] - s[0]).length() > tol)
        .collect();
    let mut verts: Vec<Point2> = Vec::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    // each segment's direction and length, read once for all the segments it is set against
    let dirs: Vec<(Vec2, f64)> = segs
        .iter()
        .map(|&[c, d]| {
            let s = d - c;
            (s, s.length())
        })
        .collect();
    // A crossing already gives both parameters. Carry the second to
    // the later segment. Keep auxiliary storage linear even on dense
    // arrangements: a row with many cuts scans its earlier rows again.
    let mut pending = vec![Some(Vec::new()); segs.len()];
    for (i, (&[a, b], &(r, rl))) in segs.iter().zip(&dirs).enumerate() {
        spend(budget, stop, segs.len())?;
        let saved = pending.get_mut(i).and_then(Option::take);
        let first = if saved.is_some() { i + 1 } else { 0 };
        let mut ts = saved.unwrap_or_default();
        ts.extend([0.0, 1.0]);
        for (j, (&[c, d], &(s, sl))) in segs.iter().zip(&dirs).enumerate().skip(first) {
            if i == j {
                continue;
            }
            let mut save = |u: f64| {
                if let Some(slot) = pending.get_mut(j)
                    && let Some(later) = slot
                {
                    if later.len() < 16 {
                        later.push(u);
                    } else {
                        *slot = None;
                    }
                }
            };
            // Two segments lie along one line where each one's ends are within `tol` of the
            // other's line (row PF4079). Read by distances, not by the angle between them:
            // a segment a few zones long has its direction only to the rounding of its ends
            // over its length, far coarser than its neighbours', so an angle test called a
            // short riser edge and a long side edge along it crossing, and their crossing,
            // read off two nearly parallel lines, fell anywhere along the edge (only in a
            // turned frame: in the world's axes the two are exactly parallel).
            let off_i = |p: Point2| (cross2(r, p - a) / rl).abs();
            let off_j = |p: Point2| (cross2(s, p - c) / sl).abs();
            if off_i(c) <= tol && off_i(d) <= tol && off_j(a) <= tol && off_j(b) <= tol {
                for p in [c, d] {
                    let t = (p - a).dot(r) / (rl * rl);
                    if t > 0.0 && t < 1.0 {
                        ts.push(t);
                    }
                }
                for p in [a, b] {
                    let u = (p - c).dot(s) / (sl * sl);
                    if u > 0.0 && u < 1.0 {
                        save(u);
                    }
                }
                continue;
            }
            let den = cross2(r, s);
            if den != 0.0 {
                let t = cross2(c - a, s) / den;
                let u = cross2(c - a, r) / den;
                let (et, eu) = (tol / rl, tol / sl);
                if t > -et && t < 1.0 + et && u > -eu && u < 1.0 + eu {
                    ts.push(t.clamp(0.0, 1.0));
                    save(u.clamp(0.0, 1.0));
                }
            }
        }
        ts.sort_by(f64::total_cmp);
        let mut last = 0.0;
        for &t in ts.iter().skip(1) {
            if (t - last) * rl > tol || t == 1.0 {
                let (p, q) = (a + r * last, a + r * t);
                if (q - p).length() > tol {
                    let ((vp, bp), (vq, bq)) =
                        (vertex(&mut verts, p, tol), vertex(&mut verts, q, tol));
                    moved = moved.max(bp).max(bq);
                    if vp != vq {
                        pairs.push((vp.min(vq), vp.max(vq)));
                    }
                } else {
                    moved = moved.max((q - p).length());
                }
                last = t;
            } else {
                moved = moved.max((t - last) * rl);
            }
        }
    }
    pairs.sort_unstable();
    pairs.dedup();
    let pieces = pairs
        .into_iter()
        .map(|(p, q)| {
            [
                get(&verts, p, Point2::new(0.0, 0.0)),
                get(&verts, q, Point2::new(0.0, 0.0)),
            ]
        })
        .collect();
    Ok(Arranged { pieces, moved })
}

/// `work` units of `budget` charged and `stop` polled: one turn of a loop that scans `work`
/// items.
fn spend(budget: &mut Budget, stop: &Stop, work: usize) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(work as u64).map_err(exhausted)
}

/// The two points piece `k` (`a b`) of `pieces` is read at, one on each side: a step to its
/// left and right from a point along it, a quarter of the way to the nearest other piece
/// (an eighth where that is not clear), so no other piece lies between the piece and either
/// point. Taken where both points stand clear of the projected edges of the polygons
/// `above` by half the step, trying the middle first, then points a fifth and three tenths
/// to either side (row PF4079). A polygon above counts a point on its own edge by the
/// half-open crossing rule, which holds for two polygons sharing an edge only where both
/// read it with the same bits: two faces at different heights whose edges lie one over the
/// other (a tread and the top past it, joined by a riser square to the plane) project their
/// edges to the same line only to rounding in a turned frame, and a point on that line was
/// counted by both or neither. The winding just above the plane does not change across
/// such an edge (the raw offset is closed, so it changes only where the surface meets the
/// plane, along the pieces), so any point of the side near the piece reads it. Where none
/// is clear, the clearest is taken.
fn sampled(
    pieces: &[[Point2; 2]],
    k: usize,
    [a, b]: [Point2; 2],
    above: &[Cover],
) -> (Point2, Point2) {
    let len = (b - a).length();
    let left = Vec2::new(-(b.y - a.y), b.x - a.x) * (1.0 / len);
    // how far `q` stands from the nearest projected edge of a polygon above, where that is
    // within `cap`; a value over `cap` where it is not. A polygon whose box lies over `cap`
    // from `q` has every edge so far, so its edges are not read (row PF4120).
    let clear = |q: Point2, cap: f64| {
        above
            .iter()
            .filter(|c| c.gap_sq(q) <= cap * cap)
            .flat_map(|c| {
                let p = &c.pts;
                let n = p.len();
                (0..n).map(move |i| {
                    from_segment(
                        q,
                        get(p, i, Point2::new(0.0, 0.0)),
                        get(p, (i + 1) % n, Point2::new(0.0, 0.0)),
                    )
                    .length()
                })
            })
            .fold(f64::INFINITY, f64::min)
    };
    let mut best = (f64::NEG_INFINITY, (a, b));
    for t in [0.5, 0.3, 0.7, 0.2, 0.8] {
        let at = a + (b - a) * t;
        let near = pieces
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != k)
            .fold(len, |best, (_, s)| {
                let d = from_segment(at, s[0], s[1]);
                // A correctly rounded hypot is at least either component.
                if d.x.abs() >= best || d.y.abs() >= best {
                    best
                } else {
                    best.min(d.length())
                }
            });
        for part in [0.25, 0.125] {
            let delta = part * near;
            let (l, r) = (at + left * delta, at - left * delta);
            // a `c` over the cap is taken at once, so only a `c` within it is read exactly
            let cap = 0.5 * delta;
            let c = clear(l, cap).min(clear(r, cap));
            if c > cap {
                return (l, r);
            }
            if c > best.0 {
                best = (c, (l, r));
            }
        }
    }
    best.1
}

/// A polygon above the plane, projected, with its bounding box.
struct Cover {
    pts: Vec<Point2>,
    lo: Point2,
    hi: Point2,
}

impl Cover {
    fn new(pts: Vec<Point2>) -> Self {
        let fold = |f: fn(f64, f64) -> f64, init: f64, g: fn(&Point2) -> f64| {
            pts.iter().map(g).fold(init, f)
        };
        let lo = Point2::new(
            fold(f64::min, f64::INFINITY, |p| p.x),
            fold(f64::min, f64::INFINITY, |p| p.y),
        );
        let hi = Point2::new(
            fold(f64::max, f64::NEG_INFINITY, |p| p.x),
            fold(f64::max, f64::NEG_INFINITY, |p| p.y),
        );
        Self { pts, lo, hi }
    }

    /// The squared distance from `q` to the box, no more than that to any edge.
    fn gap_sq(&self, q: Point2) -> f64 {
        let dx = (self.lo.x - q.x).max(q.x - self.hi.x).max(0.0);
        let dy = (self.lo.y - q.y).max(q.y - self.hi.y).max(0.0);
        dx * dx + dy * dy
    }
}

/// The vector from the nearest point of segment `a b` to `q`.
fn from_segment(q: Point2, a: Point2, b: Point2) -> Vec2 {
    let r = b - a;
    let l2 = r.dot(r);
    let t = if l2 > 0.0 {
        ((q - a).dot(r) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    q - (a + r * t)
}

/// The winding number of the polygon about `q` (Sunday's crossing rule; edges half-open).
fn wind(poly: &[Point2], q: Point2) -> i32 {
    let k = poly.len();
    let mut w = 0;
    for i in 0..k {
        let (a, b) = (
            get(poly, i, Point2::new(0.0, 0.0)),
            get(poly, (i + 1) % k, Point2::new(0.0, 0.0)),
        );
        let side = cross2(b - a, q - a);
        if a.y <= q.y {
            if b.y > q.y && side > 0.0 {
                w += 1;
            }
        } else if b.y <= q.y && side < 0.0 {
            w -= 1;
        }
    }
    w
}

fn signed_area(l: &[Point2]) -> f64 {
    let k = l.len();
    (0..k)
        .map(|i| {
            let (a, b) = (
                get(l, i, Point2::new(0.0, 0.0)),
                get(l, (i + 1) % k, Point2::new(0.0, 0.0)),
            );
            a.x * b.y - a.y * b.x
        })
        .sum::<f64>()
        * 0.5
}

/// A face's loops in the plane: the outer, its holes, and inside samples.
type Loops2 = (Vec<Point2>, Vec<Vec<Point2>>, Vec<Point2>);

/// The directed pieces (selection on the left, with an inside sample) chained into loops,
/// turning at each vertex to the first piece clockwise from the way back; outer loops
/// (positive area) with the holes each lies in. `None` when the pieces do not close or a
/// hole lies in no outer loop. Each piece charges `budget` the pieces it is matched
/// against and each step of a walk one unit, and polls `stop` (PF1443).
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
fn chain(
    kept: &[(Point2, Point2, Point2)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Loops2>>, OffsetError> {
    spend(budget, stop, kept.len() * kept.len())?;
    let mut verts: Vec<Point2> = Vec::new();
    let mut vid = |p| vertex(&mut verts, p, tol).0;
    let edges: Vec<(usize, usize, Point2)> =
        kept.iter().map(|&(a, b, s)| (vid(a), vid(b), s)).collect();
    let v = |i: usize| get(&verts, i, Point2::new(0.0, 0.0));
    let mut from: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, e) in edges.iter().enumerate() {
        from.entry(e.0).or_default().push(i);
    }
    let mut used = vec![false; edges.len()];
    let mut loops: Vec<(Vec<Point2>, Vec<Point2>)> = Vec::new();
    for e0 in 0..edges.len() {
        if get(&used, e0, true) {
            continue;
        }
        let (start, _, s0) = get(&edges, e0, (0, 0, Point2::new(0.0, 0.0)));
        if let Some(u) = used.get_mut(e0) {
            *u = true;
        }
        let mut pts = vec![v(start)];
        let mut samples = vec![s0];
        let mut cur = e0;
        for _ in 0..=edges.len() {
            spend(budget, stop, 1)?;
            let (a, t, _) = get(&edges, cur, (0, 0, Point2::new(0.0, 0.0)));
            let r = v(a) - v(t);
            let Some(leaving) = from.get(&t) else {
                return Ok(None);
            };
            let next = leaving
                .iter()
                .copied()
                .filter(|&c| !get(&used, c, true) || (c == e0 && t == start))
                .map(|c| {
                    let e = v(get(&edges, c, (0, 0, Point2::new(0.0, 0.0))).1) - v(t);
                    let mut ccw = scx_num::fmath::atan2(cross2(r, e), r.dot(e));
                    if ccw < 0.0 {
                        ccw += std::f64::consts::TAU;
                    }
                    (ccw, c)
                })
                .max_by(|x, y| x.0.total_cmp(&y.0));
            let Some((_, next)) = next else {
                return Ok(None);
            };
            if next == e0 {
                break;
            }
            if let Some(u) = used.get_mut(next) {
                *u = true;
            }
            pts.push(v(t));
            samples.push(get(&edges, next, (0, 0, Point2::new(0.0, 0.0))).2);
            cur = next;
        }
        if signed_area(&pts).abs() > tol * tol {
            loops.push((pts, samples));
        }
    }
    let (outers, holes): (Vec<_>, Vec<_>) =
        loops.into_iter().partition(|l| signed_area(&l.0) > 0.0);
    let mut faces: Vec<Loops2> = outers
        .into_iter()
        .map(|(pts, samples)| (pts, Vec::new(), samples))
        .collect();
    for (hole, samples) in holes {
        let q = Point2::new(
            (get(&hole, 0, Point2::new(0.0, 0.0)).x + get(&hole, 1, Point2::new(0.0, 0.0)).x) * 0.5,
            (get(&hole, 0, Point2::new(0.0, 0.0)).y + get(&hole, 1, Point2::new(0.0, 0.0)).y) * 0.5,
        );
        let Some(best) = faces
            .iter_mut()
            .filter(|f| wind(&f.0, q) != 0)
            .min_by(|a, b| signed_area(&a.0).total_cmp(&signed_area(&b.0)))
        else {
            return Ok(None);
        };
        best.1.push(hole);
        best.2.extend(samples);
    }
    Ok(Some(faces))
}

/// The solid angle of triangle `a b c` seen from the origin (Van Oosterom and Strackee).
fn solid_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let (la, lb, lc) = (a.length(), b.length(), c.length());
    let num = a.dot(b.cross(c));
    let den = la * lb * lc + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
    2.0 * scx_num::fmath::atan2(num, den)
}

/// The result's faces joined at shared vertices into a body.
fn assemble(
    body: &Brep,
    outs: &[Out],
    tol: f64,
    asks: &[(FaceId, Length)],
    slabs: Option<&Slabs>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Planar, OffsetError> {
    let refuse = || topology(asks);
    let stop = cx.stop;
    // Vertices within `tol` are one.
    let mut verts: Vec<Vec3> = Vec::new();
    let mut faces: Vec<Vec<Vec<usize>>> = Vec::with_capacity(outs.len());
    for out in outs {
        let mut loops = Vec::with_capacity(out.loops.len());
        for l in &out.loops {
            let mut ids: Vec<usize> = Vec::with_capacity(l.len());
            for &p in l {
                // each point scans the vertices so far: charged with the scan (PF1443)
                spend(budget, stop, verts.len() + 1)?;
                let i = if let Some(i) = verts.iter().position(|&q| (q - p).length() <= tol) {
                    i
                } else {
                    verts.push(p);
                    verts.len() - 1
                };
                if ids.last() != Some(&i) {
                    ids.push(i);
                }
            }
            while ids.len() > 1 && ids.first() == ids.last() {
                ids.pop();
            }
            loops.push(ids);
        }
        faces.push(loops);
    }
    let vp = |i: usize| get(&verts, i, ZERO);
    // A vertex inside another face's edge splits it.
    for loops in &mut faces {
        for l in loops.iter_mut() {
            let k = l.len();
            let mut split = Vec::with_capacity(k);
            for i in 0..k {
                spend(budget, stop, verts.len())?;
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                split.push(a);
                // Project on the open edge first. A vertex at an end or
                // beyond it cannot split the edge, whatever its distance.
                let start = vp(a);
                let r = vp(b) - start;
                let len = r.length();
                let l2 = r.dot(r);
                let mut inner: Vec<(f64, usize)> = verts
                    .iter()
                    .enumerate()
                    .filter(|&(w, _)| w != a && w != b)
                    .filter_map(|(w, &p)| {
                        let t = (p - start).dot(r) / l2;
                        (t * len > tol
                            && (1.0 - t) * len > tol
                            && (p - (start + r * t)).length() <= tol)
                            .then_some((t, w))
                    })
                    .collect();
                inner.sort_by(|x, y| x.0.total_cmp(&y.0));
                split.extend(inner.into_iter().map(|x| x.1));
            }
            *l = split;
        }
    }
    // A vertex with two neighbours in line is no vertex.
    loop {
        spend(budget, stop, verts.len())?;
        let mut near: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for l in faces.iter().flatten() {
            let k = l.len();
            for i in 0..k {
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                near.entry(a).or_default().push(b);
                near.entry(b).or_default().push(a);
            }
        }
        let gone = near.iter_mut().find_map(|(&w, ns)| {
            ns.sort_unstable();
            ns.dedup();
            match ns.as_slice() {
                [p, q] => {
                    let (a, b) = (vp(*p), vp(*q));
                    let r = b - a;
                    let t = (vp(w) - a).dot(r) / r.dot(r);
                    ((vp(w) - (a + r * t)).length() <= tol).then_some(w)
                }
                _ => None,
            }
        });
        let Some(w) = gone else { break };
        for l in faces.iter_mut().flatten() {
            l.retain(|&x| x != w);
        }
    }
    // Each edge is used once each way.
    let mut uses: BTreeMap<(usize, usize), (u32, u32, Vec<usize>)> = BTreeMap::new();
    for (f, loops) in faces.iter().enumerate() {
        for l in loops {
            if l.len() < 3 {
                return Err(refuse());
            }
            let k = l.len();
            for i in 0..k {
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                let e = uses
                    .entry((a.min(b), a.max(b)))
                    .or_insert((0, 0, Vec::new()));
                if a < b {
                    e.0 += 1;
                } else {
                    e.1 += 1;
                }
                e.2.push(f);
            }
        }
    }
    if uses.values().any(|e| e.0 != 1 || e.1 != 1) {
        return Err(refuse());
    }
    // Shells: faces joined by edges.
    let mut root: Vec<usize> = (0..faces.len()).collect();
    let find = |root: &Vec<usize>, mut x: usize| {
        while get(root, x, x) != x {
            x = get(root, x, x);
        }
        x
    };
    for e in uses.values() {
        if let [a, b] = e.2.as_slice() {
            let (ra, rb) = (find(&root, *a), find(&root, *b));
            if let Some(r) = root.get_mut(ra.max(rb)) {
                *r = ra.min(rb);
            }
        }
    }
    let comp: Vec<usize> = (0..faces.len()).map(|f| find(&root, f)).collect();
    let mut shells: Vec<usize> = comp.clone();
    shells.sort_unstable();
    shells.dedup();
    let volume = |s: usize| -> f64 {
        faces
            .iter()
            .zip(&comp)
            .filter(|&(_, &c)| c == s)
            .flat_map(|(loops, _)| loops)
            .map(|l| {
                let o = vp(get(l, 0, 0));
                (1..l.len().saturating_sub(1))
                    .map(|i| o.dot(vp(get(l, i, 0)).cross(vp(get(l, i + 1, 0)))))
                    .sum::<f64>()
            })
            .sum::<f64>()
            / 6.0
    };
    // A shell whose faces' inner sides all lie in removal slabs is a cell turned inside out
    // twice: dropped. One with some faces so and some not is refused.
    if let Some(slabs) = slabs {
        let eps = SLAB_PROBE * tol;
        let mut drop = vec![false; outs.len()];
        for &s in &shells {
            let inner: Vec<bool> = outs
                .iter()
                .zip(&comp)
                .filter(|&(_, &c)| c == s)
                .map(|(o, _)| slabs.holds(o.inside - o.n * eps))
                .collect();
            if inner.iter().all(|&b| b) {
                for (d, &c) in drop.iter_mut().zip(&comp) {
                    *d |= c == s;
                }
            } else if inner.iter().any(|&b| b) {
                return Err(refuse());
            }
        }
        if drop.iter().any(|&d| d) {
            let kept: Vec<Out> = outs
                .iter()
                .zip(&drop)
                .filter(|&(_, &d)| !d)
                .map(|(o, _)| o.clone())
                .collect();
            if kept.is_empty() {
                return Ok(Planar::Empty);
            }
            return assemble(body, &kept, tol, asks, None, budget, cx);
        }
    }
    let vols: Vec<f64> = shells.iter().map(|&s| volume(s)).collect();
    let winding = |s: usize, q: Vec3| -> f64 {
        faces
            .iter()
            .zip(&comp)
            .filter(|&(_, &c)| c == s)
            .flat_map(|(loops, _)| loops)
            .map(|l| {
                let o = vp(get(l, 0, 0)) - q;
                (1..l.len().saturating_sub(1))
                    .map(|i| solid_angle(o, vp(get(l, i, 0)) - q, vp(get(l, i + 1, 0)) - q))
                    .sum::<f64>()
            })
            .sum::<f64>()
            / (4.0 * std::f64::consts::PI)
    };
    // Each void shell lies in the smallest solid shell around it.
    let mut parent: Vec<Option<usize>> = vec![None; shells.len()];
    for (i, &s) in shells.iter().enumerate() {
        if get(&vols, i, 0.0) >= 0.0 {
            continue;
        }
        let Some(q) = faces
            .iter()
            .zip(&comp)
            .find(|&(_, &c)| c == s)
            .and_then(|(l, _)| l.first())
            .and_then(|l| l.first())
            .map(|&w| vp(w))
        else {
            return Err(refuse());
        };
        let around = shells
            .iter()
            .enumerate()
            .filter(|&(j, &t)| get(&vols, j, 0.0) > 0.0 && winding(t, q).abs() > 0.5)
            .min_by(|a, b| get(&vols, a.0, 0.0).total_cmp(&get(&vols, b.0, 0.0)))
            .map(|(j, _)| j);
        if around.is_none() {
            return Err(refuse());
        }
        if let Some(p) = parent.get_mut(i) {
            *p = around;
        }
    }
    // The body: every old entity goes, the result's come in.
    let mut draft = body.edit();
    let old_faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let old_edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let old_vertices: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
    let old_shells: Vec<ShellId> = body.shells().map(scx_brep::Shell::id).collect();
    let old_regions: Vec<RegionId> = body.regions().map(scx_brep::Region::id).collect();
    for f in old_faces {
        draft.remove_face(f);
    }
    for e in old_edges {
        draft.remove_edge(e);
    }
    for v in old_vertices {
        draft.remove_vertex(v);
    }
    for s in old_shells {
        draft.remove_shell(s);
    }
    for r in old_regions {
        draft.remove_region(r);
    }
    let full = |_| refuse();
    let mut regions: Vec<RegionId> = Vec::with_capacity(shells.len());
    for &v in &vols {
        regions.push(draft.add_region(v > 0.0).map_err(full)?);
    }
    let mut sides: Vec<[ShellId; 2]> = Vec::with_capacity(shells.len());
    for (i, &v) in vols.iter().enumerate() {
        let own = get(&regions, i, RegionId::OUTSIDE);
        let around = get(&parent, i, None)
            .map_or(RegionId::OUTSIDE, |p| get(&regions, p, RegionId::OUTSIDE));
        let (front, back) = if v > 0.0 {
            (around, own)
        } else {
            (own, around)
        };
        let front = draft.add_shell(ShellRecord::new(front)).map_err(full)?;
        let back = draft.add_shell(ShellRecord::new(back)).map_err(full)?;
        sides.push([front, back]);
    }
    let mut vids: BTreeMap<usize, VertexId> = BTreeMap::new();
    let mut eids: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    let interval = Extent1d::new(0.0, 1.0).ok_or_else(refuse)?;
    for (f, (loops, out)) in faces.iter().zip(outs).enumerate() {
        let Some(frame) = Frame::new(
            (out.n * out.c).to_point(),
            out.n,
            if out.n.x.abs() < 0.6 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            },
        ) else {
            return Err(refuse());
        };
        let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
        let uv = |p: Vec3| Point2::new((p.to_point() - o).dot(x), (p.to_point() - o).dot(y));
        let mut records = Vec::with_capacity(loops.len());
        for l in loops {
            let k = l.len();
            let mut us = Vec::with_capacity(k);
            for i in 0..k {
                let (a, b) = (get(l, i, 0), get(l, (i + 1) % k, 0));
                let (lo, hi) = (a.min(b), a.max(b));
                for w in [lo, hi] {
                    if let std::collections::btree_map::Entry::Vacant(slot) = vids.entry(w) {
                        slot.insert(
                            draft
                                .add_vertex(VertexRecord::new(vp(w).to_point()))
                                .map_err(full)?,
                        );
                    }
                }
                let (vl, vh) = (
                    vids.get(&lo).copied().ok_or_else(refuse)?,
                    vids.get(&hi).copied().ok_or_else(refuse)?,
                );
                let (pl, ph) = (vp(lo).to_point(), vp(hi).to_point());
                let edge = if let Some(&e) = eids.get(&(lo, hi)) {
                    e
                } else {
                    let line = Line::new(pl, ph - pl).map_err(|_| refuse())?;
                    let geom = EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: Curve::Line(line),
                            interval,
                        },
                        [vl, vh],
                    );
                    let e = draft.add_edge(geom).map_err(full)?;
                    eids.insert((lo, hi), e);
                    e
                };
                let (ul, uh) = (uv(vp(lo)), uv(vp(hi)));
                let line = Line2::new(ul, uh - ul).map_err(|_| refuse())?;
                us.push(EdgeUse::new(
                    edge,
                    if a == lo {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    UseGeom::Pcurve {
                        curve: Curve2::Line(line),
                        interval,
                    },
                ));
            }
            records.push(LoopRecord::new(us));
        }
        let s = get(&comp, f, 0);
        let side = shells
            .iter()
            .position(|&t| t == s)
            .and_then(|i| sides.get(i).copied())
            .ok_or_else(refuse)?;
        let id = draft
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(frame)),
                side,
                records,
            ))
            .map_err(full)?;
        for &src in &out.srcs {
            let origin = match src {
                Src::Face(g) => Origin::Face(g),
                Src::Step(e) => Origin::Edge(e),
            };
            draft.derive(id, origin).map_err(|_| refuse())?;
        }
    }
    match draft.finish(cx.doc) {
        Ok((brep, changes)) => Ok(Planar::Solid(Box::new((brep, changes, Vec::new())))),
        Err(_) => Err(refuse()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A grid of `n` horizontal and `n` vertical unit-spaced segments across `[0, n]^2`.
    fn grid(n: usize) -> Vec<[Point2; 2]> {
        let m = n as f64;
        (0..n)
            .flat_map(|i| {
                let c = i as f64 + 0.5;
                [
                    [Point2::new(0.0, c), Point2::new(m, c)],
                    [Point2::new(c, 0.0), Point2::new(c, m)],
                ]
            })
            .collect()
    }

    /// A block 20 x 10 x 10 whose top is two faces meeting at `x = 0`, the right one tilted
    /// up by `t` over its 10 mm (its normal `t / 10` off the left one's, under [`SAME_DIR`]),
    /// every face offset out by 1. The two tops' moved planes have the same constant (they
    /// meet over the origin), so the constants alone read them as one; over the faces they
    /// stand up to `1.1 t` apart, far past the rounding. Joined, they are named on both faces
    /// and recorded, the record's bound holding the wedge the join took (half the far side's
    /// 12 mm by 11 mm by `1.1 t`); `t = 0` joins nothing and says nothing (PF3478).
    #[test]
    fn a_tilt_under_same_dir_joined_is_named_where_the_faces_are() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_make::{Span, extrude};
        use scx_num::vector3d::Point3;
        use scx_planar::{Region, Segment};

        for t in [5e-12, 0.0] {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let pts = [
                [-10.0, 0.0],
                [10.0, 0.0],
                [10.0, 10.0 + t],
                [0.0, 10.0],
                [-10.0, 10.0],
            ];
            let outer: Vec<Segment> = (0..pts.len())
                .map(|i| {
                    let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
                })
                .collect();
            let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
            let frame = Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let body = extrude(
                &region,
                &frame,
                Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
                &mut cx,
            )
            .unwrap()
            .body;
            let asks: Vec<(FaceId, Length)> = body
                .faces()
                .map(|f| (f.id(), Length::from_mm(1.0)))
                .collect();
            let tops: Vec<Entity> = body
                .faces()
                .filter(|f| {
                    let Surface::Plane(pl) = f.surface() else {
                        return false;
                    };
                    pl.frame().z().as_vec().y.abs() > 0.5
                        && f.uses().all(|u| u.edge().start().point().y > 5.0)
                })
                .map(|f| Entity::Face(f.id()))
                .collect();
            assert_eq!(tops.len(), 2, "t {t}");
            let made = planar_offset(&body, &asks, &mut Budget::unlimited(), &mut cx)
                .unwrap()
                .unwrap();
            let Planar::Solid(solid) = made else {
                panic!("t {t}: empty");
            };
            let (brep, _, warnings) = *solid;
            if t == 0.0 {
                assert!(warnings.is_empty(), "{warnings:?}");
                assert!(brep.removed().is_empty());
                continue;
            }
            let mut named: Vec<Entity> = warnings
                .iter()
                .filter(|w| {
                    w.kind
                        == WarningKind::FeatureRemoved {
                            how: Removal::Collapsed,
                        }
                })
                .map(|w| w.entity)
                .collect();
            named.sort();
            let mut want = tops.clone();
            want.sort();
            assert_eq!(named, want, "t {t}: {warnings:?}");
            let [r] = brep.removed() else {
                panic!("t {t}: {:?}", brep.removed());
            };
            assert_eq!(r.how, Removal::Collapsed);
            assert!(r.area >= 22.0 * 12.0, "{r:?}");
            assert!(r.bound >= 0.5 * 12.0 * 11.0 * 1.1 * t, "{r:?}");
            assert!(r.bound <= r.area * 2.0 * t, "{r:?}");
        }
    }

    /// A block 20 x 10 x 10 whose top right corner is cut by a chamfer of legs 1, its face
    /// asked out by `1 / sqrt 2 - a`, which leaves `2 a` of the chamfer's width (it narrows
    /// by two for each unit it moves out). At `a` a third of the zone the chamfer is left
    /// under the zone: the raw offset's corners at its two sides are one place within the
    /// zone, and [`Soup::weld`] joins them, moving each by the sliver's width. That is named
    /// on the faces holding the corners (the chamfer, the top, the side and both ends) and
    /// recorded, the bound holding the volume the join took (the sliver's `a^2` section over
    /// the 10 mm). At `a = 0` the chamfer reaches its apex exactly: the corners meet to
    /// rounding, under `told`, and nothing is said (PF3879).
    #[test]
    fn a_weld_moving_a_corner_past_told_is_named_and_recorded() {
        use scx_brep::Document;
        use scx_brep::op::{NoTrace, Scratch, Settings};
        use scx_make::{Span, extrude};
        use scx_num::vector3d::Point3;
        use scx_planar::{Region, Segment};

        let doc = Document::default();
        let zone = doc.resolution().zone().mm();
        let leg = 1.0_f64;
        for a in [zone / 3.0, 0.0] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let pts = [
                [0.0, 0.0],
                [20.0, 0.0],
                [20.0, 10.0 - leg],
                [20.0 - leg, 10.0],
                [0.0, 10.0],
            ];
            let outer: Vec<Segment> = (0..pts.len())
                .map(|i| {
                    let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
                    Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
                })
                .collect();
            let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
            let frame = Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let body = extrude(
                &region,
                &frame,
                Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
                &mut cx,
            )
            .unwrap()
            .body;
            let chamfer = body
                .faces()
                .find(|f| {
                    let Surface::Plane(pl) = f.surface() else {
                        return false;
                    };
                    let z = pl.frame().z().as_vec();
                    z.x.abs() > 0.5 && z.y.abs() > 0.5
                })
                .unwrap();
            let asks = [(chamfer.id(), Length::from_mm(leg / 2.0_f64.sqrt() - a))];
            let made = planar_offset(&body, &asks, &mut Budget::unlimited(), &mut cx)
                .unwrap()
                .unwrap();
            let Planar::Solid(solid) = made else {
                panic!("a {a}: empty");
            };
            let (brep, _, warnings) = *solid;
            if a == 0.0 {
                assert!(warnings.is_empty(), "{warnings:?}");
                assert!(brep.removed().is_empty());
                continue;
            }
            let named: Vec<Entity> = warnings
                .iter()
                .filter(|w| {
                    w.kind
                        == WarningKind::FeatureRemoved {
                            how: Removal::Collapsed,
                        }
                })
                .map(|w| w.entity)
                .collect();
            assert!(named.contains(&Entity::Face(chamfer.id())), "{warnings:?}");
            let [r] = brep.removed() else {
                panic!("a {a}: {:?}", brep.removed());
            };
            assert_eq!(r.how, Removal::Collapsed);
            // the sliver is `a^2` over 10 mm; the corners moved `2 a` (the sliver's width)
            assert!(r.bound >= a * a * 10.0, "{r:?}");
            assert!(r.bound <= r.area * 2.0 * 2.0 * a * 1.01, "{r:?}");
        }
    }

    /// A square of side 1 whose corners move by at most `r` sweeps at most `r` times the most
    /// area it can take on the way: its two fan triangles' halves plus `r (|u| + |w|) + 2 r^2`
    /// each. Moving one corner by `r` straight out of the square's plane sweeps a pyramid of
    /// a third of the square's half times `r`, under the bound; nothing moves, nothing sweeps
    /// (PF3879).
    #[test]
    fn a_polygons_sweep_is_bounded_by_its_grown_area() {
        let soup = Soup {
            planes: Vec::new(),
            points: vec![
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            ],
            polys: Vec::new(),
            on: Vec::new(),
            joined: BTreeMap::new(),
            welded: None,
        };
        let square = [Poly {
            pts: vec![0, 1, 2, 3],
            src: Src::Face(FaceId::from_raw(0)),
        }];
        assert_eq!(soup.swept(&square, 0.0), 0.0);
        let r = 1e-3;
        let s2 = 2.0_f64.sqrt();
        let grown = 2.0 * (0.5 + r * (1.0 + s2) + 2.0 * r * r);
        let bound = soup.swept(&square, r);
        assert!(bound >= grown * r, "{bound}");
        assert!(bound <= grown * r * (1.0 + 1e-12), "{bound}");
        // a corner lifted by `r` sweeps the tetrahedron over its triangle (corners 0, 2, 3)
        assert!(bound >= 0.5 * r / 3.0);
    }

    /// The box alone would take the first point. The next is exactly
    /// on the circle and takes precedence over a closer, later point.
    #[test]
    fn joining_takes_the_first_vertex_within_the_circle() {
        let p = Point2::new;
        let mut verts = vec![p(4.0, 4.0), p(3.0, 4.0), p(0.0, 1.0)];
        let (id, by) = vertex(&mut verts, p(0.0, 0.0), 5.0);
        assert_eq!(id, 1);
        assert_eq!(by.to_bits(), 5.0_f64.to_bits());
        let (id, by) = vertex(&mut verts, p(9.0, 4.0), 5.0);
        assert_eq!(id, 0);
        assert_eq!(by.to_bits(), 5.0_f64.to_bits());
        assert_eq!(verts.len(), 3);
    }

    /// The arrangement reports the farthest it moved a point joining ends within `tol`: ends
    /// `0.4 tol` apart move `0.4 tol`; ends that are one point move nothing (PF3879).
    #[test]
    fn the_arrangement_reads_how_far_it_joined_points() {
        let tol = 1e-3;
        let stop = Stop::new();
        for gap in [0.4 * tol, 0.0] {
            let segs = [
                [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
                [Point2::new(1.0 + gap, 0.0), Point2::new(1.0, 1.0)],
                [Point2::new(1.0, 1.0), Point2::new(0.0, 0.0)],
            ];
            let made = arrange(&segs, tol, &mut Budget::unlimited(), &stop).unwrap();
            assert_eq!(made.pieces.len(), 3, "gap {gap}");
            assert!(
                (made.moved - gap).abs() <= 1e-15,
                "gap {gap}: {}",
                made.moved
            );
        }
    }

    /// A strip 10 long and 1.5 zones wide with a long segment running on along one of its
    /// short ends (a riser's edge and the side face's edge past it, PF4079), turned about
    /// `(3, -2)`: no piece is cut short and no point moves past the rounding, at every turn.
    /// Read by the angle between them, the short end and the long segment were taken as
    /// crossing at 0.3 radians, and their crossing, read off two lines a rounding apart in
    /// direction, cut the short end 8.3e-6 from its corner.
    #[test]
    fn segments_along_one_line_are_read_by_distance_in_any_frame() {
        let tol = 1e-5;
        let h = 1.5 * tol;
        let stop = Stop::new();
        for turn in [0.0, 0.123, 0.3, 0.456, 0.7, 1.1, 2.0, 2.9] {
            let (c, s) = (scx_num::fmath::cos(turn), scx_num::fmath::sin(turn));
            let at = |x: f64, y: f64| Point2::new(3.0 + c * x - s * y, -2.0 + s * x + c * y);
            let corners = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, h), at(0.0, h)];
            let mut segs: Vec<[Point2; 2]> =
                (0..4).map(|i| [corners[i], corners[(i + 1) % 4]]).collect();
            segs.push([at(10.0, -10.0), at(10.0, h)]);
            let made = arrange(&segs, tol, &mut Budget::unlimited(), &stop).unwrap();
            assert!(made.moved <= 1e-14, "turn {turn}: {}", made.moved);
            // the strip's four sides, and the long segment cut at the strip's corner
            assert_eq!(made.pieces.len(), 5, "turn {turn}: {:?}", made.pieces);
        }
    }

    /// A piece whose middle lies under the seam where two polygons above meet (a tread and
    /// a top past it, their edges over one another to rounding, PF4079) is read at points
    /// clear of the seam; a piece with no seam over it at its middle.
    #[test]
    fn a_piece_is_read_clear_of_the_edges_above_it() {
        let square = |x0: f64, x1: f64| {
            vec![
                Point2::new(x0, 0.0),
                Point2::new(x1, 0.0),
                Point2::new(x1, 10.0),
                Point2::new(x0, 10.0),
            ]
        };
        let pieces = [
            [Point2::new(0.0, 0.0), Point2::new(20.0, 0.0)],
            [Point2::new(20.0, 0.0), Point2::new(20.0, 10.0)],
            [Point2::new(20.0, 10.0), Point2::new(0.0, 10.0)],
            [Point2::new(0.0, 10.0), Point2::new(0.0, 0.0)],
        ];
        let above = [
            Cover::new(square(0.0, 10.0)),
            Cover::new(square(10.0 + 1e-15, 20.0)),
        ];
        let (l, r) = sampled(&pieces, 0, pieces[0], &above);
        for q in [l, r] {
            assert!((q.x - 10.0).abs() > 1.0, "{q:?}");
        }
        assert!(l.y > 0.0 && r.y < 0.0, "{l:?} {r:?}");
        let (l, r) = sampled(&pieces, 1, pieces[1], &above);
        assert_eq!((l.y, r.y), (5.0, 5.0));
        assert!(l.x < 20.0 && r.x > 20.0, "{l:?} {r:?}");
    }

    /// A polygon whose box lies farther from a sample than the cap is not read (PF4120): the
    /// samples of a piece are the same with polygons far from it added, and a box is no
    /// nearer to a point than any edge of its polygon.
    #[test]
    fn polygons_far_from_a_piece_do_not_change_where_it_is_read() {
        let square = |x0: f64, x1: f64, y0: f64| {
            vec![
                Point2::new(x0, y0),
                Point2::new(x1, y0),
                Point2::new(x1, y0 + 10.0),
                Point2::new(x0, y0 + 10.0),
            ]
        };
        let pieces = [
            [Point2::new(0.0, 0.0), Point2::new(20.0, 0.0)],
            [Point2::new(20.0, 0.0), Point2::new(20.0, 10.0)],
            [Point2::new(20.0, 10.0), Point2::new(0.0, 10.0)],
            [Point2::new(0.0, 10.0), Point2::new(0.0, 0.0)],
        ];
        let near = [
            Cover::new(square(0.0, 10.0, 0.0)),
            Cover::new(square(10.0 + 1e-15, 20.0, 0.0)),
        ];
        let with_far = [
            Cover::new(square(0.0, 10.0, 0.0)),
            Cover::new(square(10.0 + 1e-15, 20.0, 0.0)),
            Cover::new(square(100.0, 110.0, 100.0)),
            Cover::new(square(-90.0, -80.0, 50.0)),
        ];
        for k in 0..pieces.len() {
            assert_eq!(
                sampled(&pieces, k, pieces[k], &near),
                sampled(&pieces, k, pieces[k], &with_far),
                "piece {k}"
            );
        }
        let c = Cover::new(square(0.0, 10.0, 0.0));
        assert_eq!(c.gap_sq(Point2::new(5.0, 5.0)), 0.0);
        assert_eq!(c.gap_sq(Point2::new(13.0, 14.0)), 25.0);
        assert_eq!(c.gap_sq(Point2::new(-3.0, 5.0)), 9.0);
    }

    /// The arrangement charges each segment the segments it is cut against, before the
    /// cuts, and polls the stop (PF1443): a grid of 2n segments costs (2n)^2 units, one unit
    /// less ends it `Exhausted`, a set stop `Stopped`.
    #[test]
    fn the_arrangement_charges_before_its_work_and_stops() {
        let segs = grid(8);
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let pieces = arrange(&segs, 1e-9, &mut all, &stop).unwrap().pieces;
        // each line is cut at the 8 crossing lines into 9 pieces
        assert_eq!(pieces.len(), 16 * 9);
        assert_eq!(all.used(), 16 * 16);
        let mut short = Budget::new(16 * 16 - 1);
        assert!(matches!(
            arrange(&segs, 1e-9, &mut short, &stop),
            Err(OffsetError::Exhausted)
        ));
        stop.set();
        assert!(matches!(
            arrange(&segs, 1e-9, &mut Budget::unlimited(), &stop),
            Err(OffsetError::Stopped)
        ));
    }

    /// Chaining the pieces of a square charges a unit a step of its walk and polls the stop
    /// (PF1443).
    #[test]
    fn the_chain_charges_and_stops() {
        let q = |x: f64, y: f64| Point2::new(x, y);
        let inside = q(0.5, 0.5);
        let kept = [
            (q(0.0, 0.0), q(1.0, 0.0), inside),
            (q(1.0, 0.0), q(1.0, 1.0), inside),
            (q(1.0, 1.0), q(0.0, 1.0), inside),
            (q(0.0, 1.0), q(0.0, 0.0), inside),
        ];
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let faces = chain(&kept, 1e-9, &mut all, &stop).unwrap().unwrap();
        assert_eq!(faces.len(), 1);
        assert!(all.used() > 16, "{}", all.used());
        let mut short = Budget::new(16);
        assert!(matches!(
            chain(&kept, 1e-9, &mut short, &stop),
            Err(OffsetError::Exhausted)
        ));
        stop.set();
        assert!(matches!(
            chain(&kept, 1e-9, &mut Budget::unlimited(), &stop),
            Err(OffsetError::Stopped)
        ));
    }
}
