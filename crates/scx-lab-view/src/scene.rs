// Written for solidcorex. Apache-2.0.
//! What the viewer draws of a body: its display mesh with each triangle's face, its edges'
//! polylines, and each face's and edge's id and kind; and picking them under the pointer.

use scx_brep::{Brep, EdgeShape, Entity};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_tess::{MeshTolerance, display_mesh, edge_id, extent, face_id};

/// A face as the viewer lists it.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceInfo {
    /// The body's id for it (`F7`).
    pub id: String,
    /// Its surface's kind ([`scx_lab::run::surface_kind`]).
    pub kind: &'static str,
    /// A colour it is drawn in instead of its kind's (sRGB), when the scene shows the inputs
    /// of an operation that failed: the tool of a failed Boolean.
    pub tint: Option<[u8; 3]>,
    /// Whether the failed operation's error names it: drawn in [`NAMED`]'s colour.
    pub named: bool,
    /// What the details say of it (PF5985: its surface and parameters, area, origin), a line
    /// each, written when the scene is made ([`crate::about`]).
    pub about: Vec<String>,
}

/// An edge as the viewer lists and draws it.
#[allow(clippy::struct_excessive_bools)] // independent marks of one edge
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeInfo {
    /// The body's id for it (`E12`).
    pub id: String,
    /// Its curve's kind, or `collapsed`.
    pub kind: &'static str,
    /// Its display polyline, start to end.
    pub points: Vec<[f64; 3]>,
    /// Whether the failed operation was applied to it (a failed blend's edges): drawn in
    /// [`TARGET`]'s colour.
    pub target: bool,
    /// Whether the side-by-side comparison proved it has no partner on the other kernel's
    /// body (scx's moved, or the pin's extra): drawn in [`DIFFERS`]'s colour.
    pub differs: bool,
    /// Whether the comparison could neither pair it nor prove it apart (scx's unresolved):
    /// drawn in [`UNRESOLVED`]'s colour. Set on the page; not sent between workers.
    pub unresolved: bool,
    /// Whether the failed operation's error names it: drawn in [`NAMED`]'s colour, over
    /// [`TARGET`]'s.
    pub named: bool,
    /// What the details say of it (PF5985: its curve and parameters, length, faces, ends), a
    /// line each ([`crate::about`]).
    pub about: Vec<String>,
}

/// A vertex of the body, for hovering and picking (PF5985).
#[derive(Debug, Clone, PartialEq)]
pub struct VertexInfo {
    /// The body's id for it (`V3`).
    pub id: String,
    /// Where it is.
    pub at: [f64; 3],
    /// What the details say of it (its position and edges), a line each.
    pub about: Vec<String>,
}

/// A vertex the failed operation's error names, drawn as a small cross in [`NAMED`]'s
/// colour.
#[derive(Debug, Clone, PartialEq)]
pub struct VertexMark {
    /// The body's id for it (`V3`).
    pub id: String,
    /// Where it is.
    pub at: [f64; 3],
}

/// The colour of a failed operation's target edges (sRGB).
pub const TARGET: [u8; 3] = [230, 0, 200];

/// The colour of the faces, edges and vertices a failed operation's error names (sRGB).
pub const NAMED: [u8; 3] = [255, 215, 0];

/// The colour of an edge the other kernel's body has no partner for (sRGB).
pub const DIFFERS: [u8; 3] = [255, 150, 0];

/// The colour of an edge the comparison could neither pair nor prove apart (sRGB).
pub const UNRESOLVED: [u8; 3] = [60, 170, 255];

/// A body made ready to draw and pick.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Scene {
    /// The mesh's points.
    pub positions: Vec<[f64; 3]>,
    /// The triangles, as point indices, each wound as the mesh winds it.
    pub triangles: Vec<[u32; 3]>,
    /// Each triangle's corner normals.
    pub normals: Vec<[[f64; 3]; 3]>,
    /// Each triangle's face, an index into [`Scene::faces`].
    pub face_of: Vec<usize>,
    /// The faces, in the body's order.
    pub faces: Vec<FaceInfo>,
    /// The edges, in the body's order.
    pub edges: Vec<EdgeInfo>,
    /// Faces the display mesh left out, with why.
    pub unmeshed: Vec<String>,
    /// The vertices a failed operation's error names ([`Scene::name`]).
    pub vertices: Vec<VertexMark>,
    /// Every vertex of the body, for hovering and picking (PF5985).
    pub verts: Vec<VertexInfo>,
    /// Each corner's parameters and curvatures from its face's exact surface, and each face's
    /// iso lines (PF5922; [`crate::display`]).
    pub bend: crate::display::Bend,
    /// The bounding box's centre.
    pub centre: [f64; 3],
    /// The bounding sphere's radius about the centre (at least a small positive size).
    pub radius: f64,
}

/// A curve's kind, as the viewer names it.
pub const fn curve_kind(c: &Curve) -> &'static str {
    match c {
        Curve::Line(_) => "line",
        Curve::Circle(_) => "circle",
        Curve::Ellipse(_) => "ellipse",
        Curve::Parabola(_) => "parabola",
        Curve::Hyperbola(_) => "hyperbola",
        Curve::Nurbs(_) => "nurbs",
        _ => "other",
    }
}

impl Scene {
    /// The display mesh of `body` at the display chord for its size (as SolidCraft's view),
    /// and its faces and edges.
    ///
    /// # Errors
    ///
    /// The mesher's refusal of the whole body, as text.
    pub fn of(body: &Brep) -> Result<Self, String> {
        let size = extent(body);
        let tol = MeshTolerance::display_of(size);
        let spec = tol
            .spec(size, body.resolution())
            .map_err(|e| format!("mesh spec: {e:?}"))?;
        let (mesh, stats) = display_mesh(body, &spec, &mut Budget::unlimited(), &Stop::new())
            .map_err(|e| format!("display mesh: {e:?}"))?;
        let mut faces: Vec<FaceInfo> = body
            .faces()
            .map(|f| FaceInfo {
                id: f.id().to_string(),
                kind: scx_lab::run::surface_kind(f.surface()),
                tint: None,
                named: false,
                about: Vec::new(),
            })
            .collect();
        let face_slot = |i: scx_tess::FaceIndex| {
            let id = face_id(i).to_string();
            faces.iter().position(|f| f.id == id)
        };
        let positions: Vec<[f64; 3]> = mesh.positions().iter().map(|p| [p.x, p.y, p.z]).collect();
        let mut edges: Vec<EdgeInfo> = body
            .edges()
            .map(|e| EdgeInfo {
                id: e.id().to_string(),
                kind: match &e.geometry().shape {
                    EdgeShape::Curve { curve, .. } => curve_kind(curve),
                    EdgeShape::Collapsed => "collapsed",
                },
                points: Vec::new(),
                target: false,
                differs: false,
                unresolved: false,
                named: false,
                about: Vec::new(),
            })
            .collect();
        for line in mesh.edges() {
            let id = edge_id(line.edge).to_string();
            if let Some(e) = edges.iter_mut().find(|e| e.id == id) {
                e.points = line
                    .points
                    .iter()
                    .filter_map(|&k| positions.get(k as usize).copied())
                    .collect();
            }
        }
        let mut triangles = Vec::new();
        let mut normals = Vec::new();
        let mut face_of = Vec::new();
        for ((t, n), f) in mesh
            .triangles()
            .iter()
            .zip(mesh.normals())
            .zip(mesh.face_of())
        {
            let Some(slot) = face_slot(*f) else { continue };
            triangles.push(*t);
            normals.push(n.map(|v| [v.x, v.y, v.z]));
            face_of.push(slot);
        }
        // the details (PF5985), each written once here: a face's area from its drawn
        // triangles, an edge's length from its curve or its drawn polyline
        let mut area = vec![0.0_f64; faces.len()];
        for (t, f) in triangles.iter().zip(&face_of) {
            let c = t.map(|k| positions.get(k as usize).copied().unwrap_or_default());
            if let Some(a) = area.get_mut(*f) {
                *a += norm(cross(sub(c[1], c[0]), sub(c[2], c[0]))) / 2.0;
            }
        }
        for ((info, f), a) in faces.iter_mut().zip(body.faces()).zip(&area) {
            info.about = crate::about::face_lines(f, *a);
        }
        for (info, e) in edges.iter_mut().zip(body.edges()) {
            let drawn = info.points.windows(2).map(|w| match w {
                [a, b] => norm(sub(*b, *a)),
                _ => 0.0,
            });
            info.about = crate::about::edge_lines(e, drawn.sum());
        }
        let verts = body
            .vertices()
            .map(|v| {
                let p = v.point();
                VertexInfo {
                    id: v.id().to_string(),
                    at: [p.x, p.y, p.z],
                    about: crate::about::vertex_lines(v),
                }
            })
            .collect();
        let unmeshed = stats
            .unmeshed
            .iter()
            .map(|r| format!("{} not meshed: {:?}", face_id(r.face), r.reason))
            .collect();
        let (centre, radius) = bounds(&positions);
        let bend = crate::display::Bend::of(body, &positions, &triangles, &normals, &face_of);
        Ok(Self {
            positions,
            triangles,
            normals,
            face_of,
            faces,
            edges,
            unmeshed,
            vertices: Vec::new(),
            verts,
            bend,
            centre,
            radius,
        })
    }

    /// Marks the faces, edges and vertices of `entities` that `body` (the body this scene
    /// was made [`of`](Self::of)) has, as an error names them; how many of them are drawn: a
    /// face the mesh left out or an edge with no segment is marked but not counted. Shells
    /// and regions are not drawn apart from their faces and are not counted.
    pub fn name(&mut self, body: &Brep, entities: &[Entity]) -> usize {
        let mut found = 0;
        for x in entities {
            let id = x.to_string();
            // drawn: a face with a triangle of the mesh, an edge with a segment, a vertex
            // the body holds (t2 1218zzHC: a mark the mesh left out is not counted)
            let drawn = match x {
                Entity::Face(_) => {
                    let slot = self.faces.iter().position(|f| f.id == id);
                    if let Some(f) = slot.and_then(|k| self.faces.get_mut(k)) {
                        f.named = true;
                    }
                    slot.is_some_and(|k| self.face_of.contains(&k))
                }
                Entity::Edge(_) => self.edges.iter_mut().find(|e| e.id == id).is_some_and(|e| {
                    e.named = true;
                    e.points.len() >= 2
                }),
                Entity::Vertex(v) => body.vertex(*v).is_some_and(|v| {
                    let p = v.point();
                    if !self.vertices.iter().any(|m| m.id == id) {
                        self.vertices.push(VertexMark {
                            id: id.clone(),
                            at: [p.x, p.y, p.z],
                        });
                    }
                    true
                }),
                _ => false,
            };
            found += usize::from(drawn);
        }
        found
    }

    /// One scene of several, each part's ids prefixed with its label (`input f3`) and its
    /// faces tinted where a tint is given.
    pub fn merge(parts: Vec<(String, Option<[u8; 3]>, Self)>) -> Self {
        let mut out = Self::default();
        for (label, tint, part) in parts {
            let base = u32::try_from(out.positions.len()).unwrap_or(u32::MAX);
            let face_base = out.faces.len();
            out.positions.extend(part.positions);
            out.triangles.extend(
                part.triangles
                    .iter()
                    .map(|t| t.map(|k| k.saturating_add(base))),
            );
            out.normals.extend(part.normals);
            out.face_of
                .extend(part.face_of.iter().map(|f| f + face_base));
            out.faces.extend(part.faces.into_iter().map(|f| FaceInfo {
                id: format!("{label} {}", f.id),
                tint: tint.or(f.tint),
                ..f
            }));
            out.edges.extend(part.edges.into_iter().map(|e| EdgeInfo {
                id: format!("{label} {}", e.id),
                ..e
            }));
            out.unmeshed
                .extend(part.unmeshed.into_iter().map(|u| format!("{label}: {u}")));
            out.vertices
                .extend(part.vertices.into_iter().map(|v| VertexMark {
                    id: format!("{label} {}", v.id),
                    ..v
                }));
            out.verts.extend(part.verts.into_iter().map(|v| VertexInfo {
                id: format!("{label} {}", v.id),
                ..v
            }));
        }
        let (centre, radius) = bounds(&out.positions);
        out.centre = centre;
        out.radius = radius;
        out
    }

    /// Adds to each face's details the case's shapes it came from, by face id (`origins`:
    /// [`crate::about::origin_lines`]).
    pub fn origins(&mut self, origins: &std::collections::BTreeMap<String, String>) {
        for f in &mut self.faces {
            if let Some(line) = origins.get(&f.id) {
                f.about.push(line.clone());
            }
        }
    }

    /// The vertex of `verts` nearest `at` on screen within `reach` pixels and not behind the
    /// body: no nearer face along the ray from `origin` along `dir` (`project` maps a point
    /// to the screen, `None` behind the eye).
    pub fn pick_vertex(
        &self,
        verts: &[VertexInfo],
        at: [f64; 2],
        reach: f64,
        ray: ([f64; 3], [f64; 3]),
        project: impl Fn([f64; 3]) -> Option<[f64; 2]>,
    ) -> Option<usize> {
        let seen = self.seen_along(ray);
        let mut best: Option<(usize, f64)> = None;
        for (i, v) in verts.iter().enumerate() {
            let Some(p) = project(v.at) else { continue };
            let (dx, dy) = (p[0] - at[0], p[1] - at[1]);
            let d = (dx * dx + dy * dy).sqrt();
            if d <= reach && seen(v.at) && best.is_none_or(|(_, b)| d < b) {
                best = Some((i, d));
            }
        }
        best.map(|(i, _)| i)
    }

    /// The triangle's corners.
    fn corners(&self, t: [u32; 3]) -> Option<[[f64; 3]; 3]> {
        Some([
            *self.positions.get(t[0] as usize)?,
            *self.positions.get(t[1] as usize)?,
            *self.positions.get(t[2] as usize)?,
        ])
    }

    /// The face the ray from `origin` along `dir` meets first, and how far along it.
    pub fn pick_face(&self, origin: [f64; 3], dir: [f64; 3]) -> Option<(usize, f64)> {
        let mut best: Option<(usize, f64)> = None;
        for (t, f) in self.triangles.iter().zip(&self.face_of) {
            let Some(c) = self.corners(*t) else { continue };
            if let Some(s) = ray_triangle(origin, dir, c)
                && best.is_none_or(|(_, b)| s < b)
            {
                best = Some((*f, s));
            }
        }
        best
    }

    /// The edge whose drawn polyline passes nearest `at` on screen, within `reach` pixels,
    /// where `project` maps a point to the screen (`None` behind the eye), and not behind
    /// the body there: no nearer face along the ray `(origin, dir)` through `at` (PF5985: an
    /// edge on the far side is not picked through the body).
    pub fn pick_edge(
        &self,
        at: [f64; 2],
        reach: f64,
        ray: ([f64; 3], [f64; 3]),
        project: impl Fn([f64; 3]) -> Option<[f64; 2]>,
    ) -> Option<usize> {
        let seen = self.seen_along(ray);
        let mut best: Option<(usize, f64)> = None;
        for (i, e) in self.edges.iter().enumerate() {
            let screen: Vec<Option<[f64; 2]>> = e.points.iter().map(|p| project(*p)).collect();
            for (w, p) in screen.windows(2).zip(e.points.windows(2)) {
                if let ([Some(a), Some(b)], [p, q]) = (w, p) {
                    let (d, t) = segment_nearest(at, *a, *b);
                    // the point of the segment under the pointer (its screen parameter, near
                    // enough over a drawn segment's few pixels)
                    let x = [
                        p[0] + t * (q[0] - p[0]),
                        p[1] + t * (q[1] - p[1]),
                        p[2] + t * (q[2] - p[2]),
                    ];
                    if d <= reach && seen(x) && best.is_none_or(|(_, b)| d < b) {
                        best = Some((i, d));
                    }
                }
            }
        }
        best.map(|(i, _)| i)
    }

    /// Whether a point lies no deeper along the ray `(origin, dir)` than the first face it
    /// meets (any point where it meets none). A point on that face, or on an edge a few
    /// pixels off it in an inside corner, lies at about its depth (the mesh's chord, the
    /// pixels' slope): a slack of 3% of the scene's size, far under the depth of what is
    /// hidden behind a face (the body's thickness there).
    fn seen_along(&self, (origin, dir): ([f64; 3], [f64; 3])) -> impl Fn([f64; 3]) -> bool {
        let hit = self.pick_face(origin, dir).map(|(_, s)| s);
        let dd = dot(dir, dir).max(1e-300);
        let slack = self.radius * 0.03 / dd.sqrt();
        move |p| hit.is_none_or(|s| dot(sub(p, origin), dir) / dd <= s + slack)
    }
}

/// The centre of the points' box and the radius of the sphere about it holding them.
pub(crate) fn bounds(points: &[[f64; 3]]) -> ([f64; 3], f64) {
    let Some(first) = points.first() else {
        return ([0.0; 3], 1.0);
    };
    let (mut lo, mut hi) = (*first, *first);
    for p in points {
        for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    let c = [
        (lo[0] + hi[0]) / 2.0,
        (lo[1] + hi[1]) / 2.0,
        (lo[2] + hi[2]) / 2.0,
    ];
    let r = points
        .iter()
        .map(|p| norm(sub(*p, c)))
        .fold(0.0_f64, f64::max);
    (c, if r > 1e-9 { r } else { 1.0 })
}

/// `a - b`.
pub const fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a · b`.
pub const fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `a × b`.
pub const fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `|a|`.
pub fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Where the ray meets the triangle, as a multiple of `dir` (Möller–Trumbore), either side.
fn ray_triangle(o: [f64; 3], d: [f64; 3], [a, b, c]: [[f64; 3]; 3]) -> Option<f64> {
    let e1 = sub(b, a);
    let e2 = sub(c, a);
    let p = cross(d, e2);
    let det = dot(e1, p);
    if det.abs() < 1e-300 {
        return None;
    }
    let inv = 1.0 / det;
    let s = sub(o, a);
    let u = dot(s, p) * inv;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let q = cross(s, e1);
    let v = dot(d, q) * inv;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    let t = dot(e2, q) * inv;
    (t > 0.0).then_some(t)
}

/// The distance from `p` to the segment `ab`, in the plane.
#[cfg(test)]
fn segment_distance(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    segment_nearest(p, a, b).0
}

/// The distance from `p` to the segment `ab`, in the plane, and the parameter along `ab`
/// (0 at `a`, 1 at `b`) of its nearest point.
fn segment_nearest(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> (f64, f64) {
    let ab = [b[0] - a[0], b[1] - a[1]];
    let ap = [p[0] - a[0], p[1] - a[1]];
    let len2 = ab[0] * ab[0] + ab[1] * ab[1];
    let t = if len2 > 0.0 {
        ((ap[0] * ab[0] + ap[1] * ab[1]) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let q = [a[0] + t * ab[0] - p[0], a[1] + t * ab[1] - p[1]];
    ((q[0] * q[0] + q[1] * q[1]).sqrt(), t)
}

#[cfg(test)]
mod tests {
    use super::{ray_triangle, segment_distance};

    #[test]
    fn a_ray_meets_a_triangle_inside_and_misses_outside() {
        let tri = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let hit = ray_triangle([0.25, 0.25, 2.0], [0.0, 0.0, -1.0], tri);
        assert_eq!(hit, Some(2.0));
        assert_eq!(ray_triangle([0.75, 0.75, 2.0], [0.0, 0.0, -1.0], tri), None);
        // behind the origin
        assert_eq!(ray_triangle([0.25, 0.25, 2.0], [0.0, 0.0, 1.0], tri), None);
    }

    #[test]
    fn a_point_is_nearest_a_segment_at_its_foot_or_an_end() {
        assert_eq!(segment_distance([0.5, 2.0], [0.0, 0.0], [1.0, 0.0]), 2.0);
        assert_eq!(segment_distance([4.0, 4.0], [0.0, 0.0], [1.0, 0.0]), 5.0);
    }
}
