// Written for solidcorex. Apache-2.0.
//! The solidcore view's sources and its face picks (rows PF5920 and PF5921, Brett 12-20).
//!
//! The comparison's JSON (scx-lab-pin's `view` module) says where each source comes from
//! (`sources`); the view draws the one chosen and labels it:
//! - [`PinSource::Full`], the default: the pin's own display mesh of its native body
//!   (`bodies.pin_mesh`), each triangle on its face of the pin's record;
//! - [`PinSource::ScxMesher`]: the pin's body read into scx, drawn by scx's mesher (the
//!   [`Side::scene`](crate::pin::Side::scene) the view always had).
//!
//! Both scenes name a face or an edge by the scx id the pin's record entity was opened as
//! (`pin.opened_ids`), so the comparison's edge marks and a pick read the same on both; the
//! record position goes with it ([`PinView::faces`]). A pick on either shows the pin's face:
//! its record position, surface kind and area (the pin's), and the findings on it: the pin's
//! check lines on its edges and, with the check toggle, scx's findings at it.
//!
//! With the toggle, scx's Full check of the pin's body is set beside the pin's own, finding by
//! finding (`scx_check_of_pin`, computed by scx-lab-pin from both checks), and what only one
//! check has is marked on the view ([`PinView::mark`]): the edges in [`ONE_SIDE`]'s colour
//! (drawn as the edges an error names are), the faces tinted.

use scx_lab::json::Json;

use crate::scene::{EdgeInfo, FaceInfo, Scene};

/// The solidcore view's sources.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PinSource {
    /// The pin's own mesher on its native body, the pin's check and numbers (the default).
    #[default]
    Full,
    /// The pin's body read into scx, drawn by scx's mesher.
    ScxMesher,
}

impl PinSource {
    /// Both, in the selector's order.
    pub const ALL: [Self; 2] = [Self::Full, Self::ScxMesher];

    /// Its label on the selector and over the pane.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Full => "Full solidcore",
            Self::ScxMesher => "solidcore geometry, scx mesher",
        }
    }

    /// Its key in the comparison's `sources`.
    #[must_use]
    pub const fn key(self) -> &'static str {
        match self {
            Self::Full => "full_solidcore",
            Self::ScxMesher => "solidcore_geometry_scx_mesher",
        }
    }
}

/// The colour of what only one of the two checks found (sRGB).
pub const ONE_SIDE: [u8; 3] = [220, 30, 30];

/// One face of the pin's body, by record position.
#[derive(Debug, Clone, PartialEq)]
pub struct PinFace {
    /// The scx id it was opened as, where it was.
    pub id: Option<String>,
    /// Its surface's kind (the pin's record's).
    pub kind: String,
    /// Its area by the pin, or the pin's error.
    pub area: Result<f64, String>,
}

/// Where a source comes from, as the comparison says.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Provenance {
    /// What made the geometry.
    pub geometry: String,
    /// What made the mesh.
    pub mesh: String,
    /// The check shown beside it.
    pub check: String,
    /// Whether this point has it.
    pub available: bool,
    /// Why not, where not.
    pub why: Option<String>,
}

/// An entity a finding is at, in the pin's record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Site {
    /// Record face.
    Face(usize),
    /// Record edge.
    Edge(usize),
    /// Record vertex.
    Vertex(usize),
    /// An scx entity of no record position.
    Scx(String),
}

/// One finding of either check with how it stands with the other.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Finding {
    /// scx's finding kind, or the pin's line.
    pub what: String,
    /// The record entities it is at.
    pub sites: Vec<Site>,
    /// `both`, `scx_only`, `pin_only` or `unlocated`.
    pub agree: String,
}

/// scx's check of the pin's body beside the pin's.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CheckView {
    /// Whether the two verdicts agree (`None`: a check did not run).
    pub verdicts_agree: Option<bool>,
    /// Why scx's check did not run.
    pub error: Option<String>,
    /// What scx's check left undecided.
    pub undecided: usize,
    /// scx's findings.
    pub scx: Vec<Finding>,
    /// The pin's lines.
    pub pin: Vec<Finding>,
}

/// What the comparison gives the solidcore view besides the numbers.
#[derive(Debug, Clone)]
pub struct PinView {
    /// The pin's own mesh, ready to draw, or why there is none.
    pub full: Result<Scene, String>,
    /// Each source's provenance, as the comparison names it, in [`PinSource::ALL`]'s order.
    pub sources: Vec<Provenance>,
    /// scx's check of the pin's body's provenance.
    pub check_source: Provenance,
    /// The pin's faces by record position.
    pub faces: Vec<PinFace>,
    /// The scx id each record edge was opened as.
    pub edge_ids: Vec<Option<String>>,
    /// Each record edge's faces (from the pin's mesh).
    pub edge_faces: Vec<Vec<usize>>,
    /// The pin's check, line by line: the line and its record edge.
    pub lines: Vec<(String, Option<usize>)>,
    /// scx's check beside the pin's, where asked and run.
    pub check: Option<CheckView>,
}

/// A surface kind the pin's record names, as the scenes keep it (the lab's names, which
/// colour the faces).
fn kind_name(kind: &str) -> &'static str {
    [
        "plane",
        "cylinder",
        "cone",
        "sphere",
        "torus",
        "nurbs",
        "procedural",
    ]
    .into_iter()
    .find(|k| *k == kind)
    .unwrap_or("other")
}

fn text(j: Option<&Json>) -> Option<String> {
    j.and_then(Json::text).map(str::to_string)
}

fn index(j: &Json) -> Option<usize> {
    j.count()
}

fn point(j: &Json) -> Option<[f64; 3]> {
    match j.items() {
        [x, y, z] => Some([x.num()?, y.num()?, z.num()?]),
        _ => None,
    }
}

fn ids(j: Option<&Json>) -> Vec<Option<String>> {
    j.map_or(&[][..], Json::items)
        .iter()
        .map(|s| s.text().map(str::to_string))
        .collect()
}

fn site(j: &Json) -> Option<Site> {
    j.get("face")
        .and_then(index)
        .map(Site::Face)
        .or_else(|| j.get("edge").and_then(index).map(Site::Edge))
        .or_else(|| j.get("vertex").and_then(index).map(Site::Vertex))
        .or_else(|| text(j.get("scx")).map(Site::Scx))
}

fn provenance(j: Option<&Json>) -> Provenance {
    Provenance {
        geometry: text(j.and_then(|j| j.get("geometry"))).unwrap_or_default(),
        mesh: text(j.and_then(|j| j.get("mesh"))).unwrap_or_default(),
        check: text(j.and_then(|j| j.get("check"))).unwrap_or_default(),
        available: j
            .and_then(|j| j.get("available"))
            .and_then(Json::boolean)
            .unwrap_or(false),
        why: text(j.and_then(|j| j.get("why"))).or_else(|| {
            j.is_none()
                .then(|| "the comparison does not say (an older one)".to_string())
        }),
    }
}

fn check_view(j: &Json) -> CheckView {
    let findings = |key: &str, what: &dyn Fn(&Json) -> String| {
        j.get(key)
            .map_or(&[][..], Json::items)
            .iter()
            .map(|f| Finding {
                what: what(f),
                sites: f
                    .get("sites")
                    .map_or(&[][..], Json::items)
                    .iter()
                    .filter_map(site)
                    .chain(f.get("edge").and_then(index).map(Site::Edge))
                    .collect(),
                agree: text(f.get("agree")).unwrap_or_default(),
            })
            .collect()
    };
    CheckView {
        verdicts_agree: j.get("verdicts_agree").and_then(Json::boolean),
        error: text(j.get("error")),
        undecided: j.get("undecided").and_then(Json::count).unwrap_or(0),
        scx: findings("scx", &|f| text(f.get("kind")).unwrap_or_default()),
        pin: findings("pin", &|f| text(f.get("text")).unwrap_or_default()),
    }
}

/// The pin's mesh (`bodies.pin_mesh`) as a scene: each triangle on its record face, the
/// faces and edges named by the scx ids they were opened as (else `pin face i`, `pin edge
/// i`), the edges drawn as the pin's mesher sampled them.
///
/// # Errors
///
/// Where the comparison carries no mesh, or a malformed one.
pub fn full_scene(
    mesh: &Json,
    faces: &[PinFace],
    edge_ids: &[Option<String>],
) -> Result<Scene, String> {
    let bad = |what: &str| format!("the pin's mesh: {what}");
    let positions: Vec<[f64; 3]> = mesh
        .get("positions")
        .map_or(&[][..], Json::items)
        .iter()
        .map(point)
        .collect::<Option<_>>()
        .ok_or_else(|| bad("a point"))?;
    let normals: Vec<[f64; 3]> = mesh
        .get("normals")
        .map_or(&[][..], Json::items)
        .iter()
        .map(point)
        .collect::<Option<_>>()
        .ok_or_else(|| bad("a normal"))?;
    let face_of: Vec<usize> = mesh
        .get("face_of")
        .map_or(&[][..], Json::items)
        .iter()
        .map(index)
        .collect::<Option<_>>()
        .ok_or_else(|| bad("a triangle's face"))?;
    let mut scene = Scene {
        faces: faces
            .iter()
            .enumerate()
            .map(|(i, f)| FaceInfo {
                id: f.id.clone().unwrap_or_else(|| format!("pin face {i}")),
                kind: kind_name(&f.kind),
                tint: None,
                named: false,
                about: Vec::new(),
            })
            .collect(),
        ..Scene::default()
    };
    let corner = |i: u32| -> Option<[f64; 3]> { normals.get(i as usize).copied() };
    for (t, f) in mesh
        .get("triangles")
        .map_or(&[][..], Json::items)
        .iter()
        .zip(&face_of)
    {
        let t: [u32; 3] = match t.items() {
            [a, b, c] => [a, b, c]
                .map(|k| k.count().and_then(|k| u32::try_from(k).ok()))
                .into_iter()
                .collect::<Option<Vec<u32>>>()
                .and_then(|v| v.try_into().ok())
                .ok_or_else(|| bad("a triangle"))?,
            _ => return Err(bad("a triangle")),
        };
        if t.iter().any(|&k| k as usize >= positions.len()) || *f >= scene.faces.len() {
            return Err(bad("a triangle past the points or faces"));
        }
        let n = [corner(t[0]), corner(t[1]), corner(t[2])];
        scene.normals.push(n.map(|n| n.unwrap_or([0.0, 0.0, 1.0])));
        scene.triangles.push(t);
        scene.face_of.push(*f);
    }
    scene.edges = mesh
        .get("edges")
        .map_or(&[][..], Json::items)
        .iter()
        .enumerate()
        .map(|(i, e)| EdgeInfo {
            id: edge_ids
                .get(i)
                .cloned()
                .flatten()
                .unwrap_or_else(|| format!("pin edge {i}")),
            kind: "pin",
            points: e.items().iter().filter_map(point).collect(),
            target: false,
            differs: false,
            unresolved: false,
            named: false,
            about: Vec::new(),
        })
        .collect();
    scene.unmeshed = mesh
        .get("refused")
        .map_or(&[][..], Json::items)
        .iter()
        .map(|r| {
            format!(
                "pin face {} not meshed: {}",
                r.get("face").and_then(index).unwrap_or(0),
                text(r.get("reason")).unwrap_or_default()
            )
        })
        .collect();
    let (centre, radius) = crate::scene::bounds(&positions);
    scene.positions = positions;
    scene.centre = centre;
    scene.radius = radius;
    Ok(scene)
}

impl PinView {
    /// The view's part of a comparison's JSON `j`, the pin's mesh's scene with the edges
    /// named in `differ` (the comparison's pin edges with no scx partner) marked.
    #[must_use]
    pub fn of(j: &Json, differ: &[String]) -> Self {
        let pin = j.get("pin");
        let opened = pin.and_then(|p| p.get("opened_ids"));
        let face_ids = ids(opened.and_then(|o| o.get("faces")));
        let edge_ids = ids(opened.and_then(|o| o.get("edges")));
        let faces: Vec<PinFace> = pin
            .and_then(|p| p.get("face_list"))
            .map_or(&[][..], Json::items)
            .iter()
            .enumerate()
            .map(|(i, f)| PinFace {
                id: face_ids.get(i).cloned().flatten(),
                kind: text(f.get("kind")).unwrap_or_default(),
                area: f
                    .get("area")
                    .and_then(Json::num)
                    .ok_or_else(|| text(f.get("area_error")).unwrap_or_default()),
            })
            .collect();
        let mesh = j.get("bodies").and_then(|b| b.get("pin_mesh"));
        let sources = j.get("sources");
        let full = match mesh {
            Some(m) if *m != Json::Null => full_scene(m, &faces, &edge_ids).map(|mut s| {
                crate::pin::mark(&mut s, differ, &[]);
                s
            }),
            _ => Err(
                provenance(sources.and_then(|s| s.get(PinSource::Full.key())))
                    .why
                    .unwrap_or_else(|| "the comparison carries no solidcore mesh".to_string()),
            ),
        };
        Self {
            full,
            sources: PinSource::ALL
                .iter()
                .map(|s| provenance(sources.and_then(|j| j.get(s.key()))))
                .collect(),
            check_source: provenance(sources.and_then(|s| s.get("scx_check_of_pin"))),
            edge_faces: mesh
                .and_then(|m| m.get("edge_faces"))
                .map_or(&[][..], Json::items)
                .iter()
                .map(|fs| fs.items().iter().filter_map(index).collect())
                .collect(),
            faces,
            edge_ids,
            lines: pin
                .and_then(|p| p.get("check_lines"))
                .map_or(&[][..], Json::items)
                .iter()
                .map(|l| {
                    (
                        text(l.get("text")).unwrap_or_default(),
                        l.get("edge").and_then(index),
                    )
                })
                .collect(),
            check: j
                .get("scx_check_of_pin")
                .filter(|c| **c != Json::Null)
                .map(check_view),
        }
    }

    /// The record position of the face a scene names `id`.
    #[must_use]
    pub fn face_at(&self, id: &str) -> Option<usize> {
        self.faces
            .iter()
            .position(|f| f.id.as_deref() == Some(id))
            .or_else(|| id.strip_prefix("pin face ").and_then(|i| i.parse().ok()))
    }

    /// The scx id of record edge `e`, as the scenes name it.
    fn edge_name(&self, e: usize) -> String {
        self.edge_ids
            .get(e)
            .cloned()
            .flatten()
            .unwrap_or_else(|| format!("pin edge {e}"))
    }

    /// The scx id of record face `f`, as the scenes name it.
    fn face_name(&self, f: usize) -> String {
        self.faces
            .get(f)
            .and_then(|x| x.id.clone())
            .unwrap_or_else(|| format!("pin face {f}"))
    }

    /// The findings on record face `f`: the pin's check lines on an edge of it, and, where
    /// scx's check was asked, scx's findings at it or at an edge of it; each with how it
    /// stands with the other check where that ran.
    #[must_use]
    pub fn findings_on(&self, f: usize) -> Vec<String> {
        let on_face = |e: usize| self.edge_faces.get(e).is_some_and(|fs| fs.contains(&f));
        let at = |s: &Site| match s {
            Site::Face(x) => *x == f,
            Site::Edge(e) => on_face(*e),
            _ => false,
        };
        let mut out = Vec::new();
        match &self.check {
            Some(c) => {
                for x in c.pin.iter().filter(|x| x.sites.iter().any(at)) {
                    out.push(format!("solidcore: {} [{}]", x.what, x.agree));
                }
                for x in c.scx.iter().filter(|x| x.sites.iter().any(at)) {
                    out.push(format!("scx: {} [{}]", x.what, x.agree));
                }
            }
            None => {
                for (l, _) in self.lines.iter().filter(|(_, e)| e.is_some_and(on_face)) {
                    out.push(format!("solidcore: {l}"));
                }
            }
        }
        out
    }

    /// The scene names of what only one check found: (faces, edges).
    #[must_use]
    pub fn one_sided(&self) -> (Vec<String>, Vec<String>) {
        let (mut faces, mut edges) = (Vec::new(), Vec::new());
        let Some(c) = &self.check else {
            return (faces, edges);
        };
        for x in c.scx.iter().chain(&c.pin) {
            if x.agree != "scx_only" && x.agree != "pin_only" {
                continue;
            }
            for s in &x.sites {
                match s {
                    Site::Face(f) => faces.push(self.face_name(*f)),
                    Site::Edge(e) => edges.push(self.edge_name(*e)),
                    _ => {}
                }
            }
        }
        (faces, edges)
    }

    /// `scene` with what only one check found marked (`on`), or every such mark cleared: the
    /// edges drawn as an error's named ones in [`ONE_SIDE`]'s colour, the faces tinted.
    pub fn mark(&self, scene: &mut Scene, on: bool) {
        let (faces, edges) = if on {
            self.one_sided()
        } else {
            Default::default()
        };
        for f in &mut scene.faces {
            let one = faces.contains(&f.id);
            f.tint = one.then_some(ONE_SIDE);
        }
        for e in &mut scene.edges {
            e.named = edges.contains(&e.id);
        }
    }
}

/// What the panel shows of the face a scene names `id` on the solidcore view (PF5921): its
/// scx id and record position, the pin's surface kind and area, and the findings on it.
#[must_use]
pub fn face_lines(v: &PinView, id: &str) -> Vec<String> {
    let Some(i) = v.face_at(id) else {
        return vec![format!("face {id} (no record position)")];
    };
    let mut out = vec![format!("face {id} - solidcore record face {i}")];
    if let Some(f) = v.faces.get(i) {
        out.push(format!("surface: {}", f.kind));
        out.push(match &f.area {
            Ok(a) => format!("area {a:.9} (solidcore)"),
            Err(e) => format!("area: {e}"),
        });
    }
    let found = v.findings_on(i);
    if found.is_empty() {
        out.push("findings: none".to_string());
    }
    out.extend(found);
    out
}

/// scx's check of the pin's body beside the pin's, line by line for the panel, each with
/// whether it is one-sided (drawn in [`ONE_SIDE`]'s colour).
#[must_use]
pub fn check_lines(c: &CheckView) -> Vec<(String, bool)> {
    let mut out = vec![(
        match c.verdicts_agree {
            Some(true) => "verdicts agree".to_string(),
            Some(false) => "verdicts DISAGREE".to_string(),
            None => format!(
                "verdicts not compared: {}",
                c.error.as_deref().unwrap_or("a check did not run")
            ),
        },
        c.verdicts_agree == Some(false),
    )];
    if c.undecided > 0 {
        out.push((format!("scx left {} undecided", c.undecided), true));
    }
    let site = |s: &Site| match s {
        Site::Face(f) => format!("face {f}"),
        Site::Edge(e) => format!("edge {e}"),
        Site::Vertex(x) => format!("vertex {x}"),
        Site::Scx(id) => format!("scx {id}"),
    };
    for (who, list) in [("scx", &c.scx), ("solidcore", &c.pin)] {
        for f in list {
            let at: Vec<String> = f.sites.iter().map(site).collect();
            let one = f.agree == "scx_only" || f.agree == "pin_only";
            out.push((
                format!("{who}: {} at [{}] - {}", f.what, at.join(", "), f.agree),
                one,
            ));
        }
    }
    if c.scx.is_empty() && c.pin.is_empty() {
        out.push(("no finding on either side".to_string(), false));
    }
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_lab::json::Json;

    use super::{PinSource, PinView};

    /// A comparison's view part: a two-triangle face 0 and a one-triangle face 1 of the
    /// pin's mesh, face 1 opened as F7, edge 0 between them opened as E3; the pin's check
    /// fails on edge 0 and scx's finds face 1 alone.
    fn line() -> Json {
        Json::parse(
            r#"{
            "pin": {
              "opened_ids": {"faces": [null, "F7"], "edges": ["E3"], "vertices": []},
              "face_list": [{"kind": "plane", "area": 2.0}, {"kind": "cylinder", "area": 0.5}],
              "check_lines": [{"test": 4, "text": "SmEdge::Test #4 Gap [edge 9]", "edge": 0}]
            },
            "sources": {
              "full_solidcore": {"geometry": "solidcore, the native body", "mesh": "pin mesher",
                                 "check": "pin check", "available": true, "why": null},
              "solidcore_geometry_scx_mesher": {"geometry": "opened", "mesh": "scx mesher",
                                 "check": "pin check", "available": true, "why": null},
              "scx_check_of_pin": {"check": "scx", "available": true}
            },
            "scx_check_of_pin": {
              "verdicts_agree": true, "undecided": 0, "error": null,
              "scx": [{"kind": "SurfaceFlaw", "sites": [{"face": 1}], "agree": "scx_only"}],
              "pin": [{"text": "SmEdge::Test #4 Gap [edge 9]", "edge": 0, "agree": "pin_only"}]
            },
            "bodies": {"pin_mesh": {
              "positions": [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1]],
              "normals": [[0,0,1],[0,0,1],[0,0,1],[0,0,1],[0,0,1]],
              "triangles": [[0,1,2],[0,2,3],[0,1,4]],
              "face_of": [0, 0, 1],
              "edges": [[[0,0,0],[1,0,0]]],
              "edge_faces": [[0, 1]],
              "refused": []
            }}
          }"#,
        )
        .unwrap()
    }

    #[test]
    fn the_pin_mesh_draws_each_triangle_on_its_record_face_named_as_opened() {
        let v = PinView::of(&line(), &["E3".to_string()]);
        let s = v.full.as_ref().unwrap();
        assert_eq!(s.triangles.len(), 3);
        assert_eq!(s.face_of, [0, 0, 1]);
        assert_eq!(s.faces[0].id, "pin face 0");
        assert_eq!(s.faces[1].id, "F7");
        assert_eq!(s.faces[1].kind, "cylinder");
        // the comparison's edge marks read the opened ids
        assert!(s.edges[0].differs);
        assert_eq!(v.face_at("F7"), Some(1));
        assert_eq!(v.face_at("pin face 0"), Some(0));
        assert_eq!(v.sources.len(), PinSource::ALL.len());
        assert!(v.sources.iter().all(|p| p.available));
    }

    #[test]
    fn a_faces_findings_come_from_both_checks_and_one_sided_ones_are_marked() {
        let v = PinView::of(&line(), &[]);
        let on0 = v.findings_on(0);
        assert_eq!(on0.len(), 1);
        assert!(on0[0].starts_with("solidcore: ") && on0[0].ends_with("[pin_only]"));
        let on1 = v.findings_on(1);
        assert_eq!(on1.len(), 2, "{on1:?}");
        assert!(on1.iter().any(|f| f == "scx: SurfaceFlaw [scx_only]"));
        let mut s = v.full.clone().unwrap();
        v.mark(&mut s, true);
        assert_eq!(s.faces[1].tint, Some(super::ONE_SIDE));
        assert!(s.edges[0].named);
        v.mark(&mut s, false);
        assert_eq!(s.faces[1].tint, None);
        assert!(!s.edges[0].named);
    }

    #[test]
    fn a_pick_names_the_pins_face_kind_area_and_findings() {
        let v = PinView::of(&line(), &[]);
        let l = super::face_lines(&v, "F7");
        assert_eq!(l[0], "face F7 - solidcore record face 1");
        assert_eq!(l[1], "surface: cylinder");
        assert_eq!(l[2], "area 0.500000000 (solidcore)");
        assert!(l.iter().any(|x| x == "scx: SurfaceFlaw [scx_only]"));
        let c = super::check_lines(v.check.as_ref().unwrap());
        assert_eq!(c[0], ("verdicts agree".to_string(), false));
        assert!(
            c.iter()
                .any(|(t, one)| *one && t.starts_with("scx: SurfaceFlaw at [face 1]"))
        );
    }

    #[test]
    fn a_pick_maps_to_the_pins_record_face_on_either_source() {
        let v = PinView::of(&line(), &[]);
        // the pin's mesh: straight down onto the square (face 0), and along +y onto the
        // triangle in y = 0 (face 1), each named as its record face
        let full = v.full.as_ref().unwrap();
        let (f, _) = full.pick_face([0.6, 0.3, 5.0], [0.0, 0.0, -1.0]).unwrap();
        assert_eq!(v.face_at(&full.faces[f].id), Some(0));
        let (f, _) = full.pick_face([0.2, -5.0, 0.2], [0.0, 1.0, 0.0]).unwrap();
        assert_eq!(v.face_at(&full.faces[f].id), Some(1));
        // scx's mesher of the opened body names its faces by the opened ids, in its own order
        // (here the reverse): the pick on its face F7 is the pin's record face 1 still, with
        // the same kind, area and findings
        let mut scx = full.clone();
        scx.faces.reverse();
        for f in &mut scx.face_of {
            *f = 1 - *f;
        }
        assert_eq!(scx.faces[0].id, "F7");
        let (f, _) = scx.pick_face([0.2, -5.0, 0.2], [0.0, 1.0, 0.0]).unwrap();
        assert_eq!(
            super::face_lines(&v, &scx.faces[f].id),
            super::face_lines(&v, "F7")
        );
        assert_eq!(v.face_at(&scx.faces[f].id), Some(1));
    }

    #[test]
    fn an_older_comparison_says_it_has_no_mesh() {
        let v = PinView::of(&Json::parse(r#"{"pin": {}}"#).unwrap(), &[]);
        assert!(v.full.unwrap_err().contains("older"));
        assert!(v.check.is_none());
    }
}
