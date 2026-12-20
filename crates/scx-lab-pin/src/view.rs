// Written for solidcorex. Apache-2.0.
//! What the case lab's solidcore view shows of the pin's body besides its numbers (rows
//! PF5920 and PF5921, Brett 12-20).
//!
//! The view has two sources, and says which it shows:
//! - **Full solidcore** (the default): the pin's own display mesh of its native body
//!   ([`pin_mesh`]: solidcore-tess's display plan at SolidCraft's display tolerance,
//!   `kernel-solidcore::display_tolerance`, of the body's record), the pin's check and the pin's
//!   numbers. Each triangle carries its face's position in the pin's record, so a pick names
//!   the pin's face.
//! - **solidcore geometry, scx mesher**: the pin's body read into scx (its `SCBREP05` record
//!   opened under `Trust::Exact`) and drawn by scx's display mesher in the viewer, beside the
//!   same check and numbers.
//!
//! Both name the pin's entities by their position in its record; [`OpenedIds`] gives the scx
//! id each was opened as, so the scx mesher's faces and the comparison's edge lists (scx ids)
//! map onto the same entities.
//!
//! Beside either, **scx's check of the solidcore body** ([`scx_check`], when asked): scx's Full
//! check of the opened body, put beside the pin's own check line by line ([`agree`]). Two
//! findings agree where both checks name the same record edge (the pin's check places a
//! failure only on an edge, `[edge N]`); a finding naming no edge both name stands on one
//! side, and a pin line that names no entity is unlocated. Nothing is inferred from counts.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Entity};
use scx_check::Scope;
use scx_lab::json::Json;
use scx_lab::run::Mode;
use scx_num::budget::Stop;
use solidcore_record::brep::Brep as Record;

/// What a comparison computes for the solidcore view beyond the numbers it always gives.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Asks {
    /// The pin's own display mesh of its native body and each face's kind and area
    /// ([`pin_mesh`], [`crate::side::PinRun::faces`]).
    pub pin_mesh: bool,
    /// scx's Full check of the pin's body as read into scx, put beside the pin's check
    /// ([`scx_check`], [`agree`]).
    pub scx_check: bool,
}

impl Asks {
    /// The numbers alone (a sweep, a gate).
    pub const NONE: Self = Self {
        pin_mesh: false,
        scx_check: false,
    };
    /// What the viewer's default source draws: the pin's mesh.
    pub const VIEW: Self = Self {
        pin_mesh: true,
        scx_check: false,
    };
}

/// The scx id each entity of the pin's record was opened as, by record position (`None`: not
/// in the opened body, as after a stitch).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct OpenedIds {
    /// Faces.
    pub faces: Vec<Option<String>>,
    /// Edges (the collapsed edges the reader adds at poles are no record's).
    pub edges: Vec<Option<String>>,
    /// Vertices.
    pub vertices: Vec<Option<String>>,
}

/// An entity of the pin's record by its position, the frame both checks are compared in; an
/// scx entity no record entity was opened as keeps its scx id.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum Site {
    /// Record face.
    Face(usize),
    /// Record edge.
    Edge(usize),
    /// Record vertex.
    Vertex(usize),
    /// An scx entity of no record position (a shell, a pole edge the reader added).
    Scx(String),
}

impl Site {
    fn json(&self) -> Json {
        match self {
            Self::Face(i) => Json::obj().with("face", *i),
            Self::Edge(i) => Json::obj().with("edge", *i),
            Self::Vertex(i) => Json::obj().with("vertex", *i),
            Self::Scx(id) => Json::obj().with("scx", id.as_str()),
        }
    }
}

fn ids_json(v: &[Option<String>]) -> Json {
    Json::Arr(v.iter().map(|s| Json::from(s.clone())).collect())
}

impl OpenedIds {
    /// The ids of `index` (the reader's, by record position) that `body` still has.
    #[must_use]
    pub fn of(index: &scx_import_sc::RecordIndex, body: &Brep) -> Self {
        let faces: BTreeSet<_> = body.faces().map(scx_brep::Face::id).collect();
        let edges: BTreeSet<_> = body.edges().map(scx_brep::Edge::id).collect();
        let vertices: BTreeSet<_> = body.vertices().map(scx_brep::Vertex::id).collect();
        Self {
            faces: index
                .faces
                .iter()
                .map(|id| faces.contains(id).then(|| id.to_string()))
                .collect(),
            edges: index
                .edges
                .iter()
                .map(|id| edges.contains(id).then(|| id.to_string()))
                .collect(),
            vertices: index
                .vertices
                .iter()
                .map(|id| vertices.contains(id).then(|| id.to_string()))
                .collect(),
        }
    }

    /// The record entity scx's `e` was opened from.
    #[must_use]
    pub fn site(&self, e: Entity) -> Site {
        let id = e.to_string();
        let at = |v: &[Option<String>]| v.iter().position(|s| s.as_deref() == Some(id.as_str()));
        match e {
            Entity::Face(_) => at(&self.faces).map(Site::Face),
            Entity::Edge(_) => at(&self.edges).map(Site::Edge),
            Entity::Vertex(_) => at(&self.vertices).map(Site::Vertex),
            _ => None,
        }
        .unwrap_or(Site::Scx(id))
    }

    /// `{faces, edges, vertices}`: the scx id at each record position, or null.
    #[must_use]
    pub fn json(&self) -> Json {
        Json::obj()
            .with("faces", ids_json(&self.faces))
            .with("edges", ids_json(&self.edges))
            .with("vertices", ids_json(&self.vertices))
    }
}

/// One failed test of the pin's check.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PinLine {
    /// The test's number (`SmBrep::Test #82` is 82), where the line has one.
    pub test: Option<u32>,
    /// The line as the pin wrote it.
    pub text: String,
    /// The record edge the line is about (its `[edge N]`, N the kernel's edge index, through
    /// the record's order), where it names one.
    pub edge: Option<usize>,
}

impl PinLine {
    fn json(&self) -> Json {
        Json::obj()
            .with("test", self.test.map(u64::from))
            .with("text", self.text.as_str())
            .with("edge", self.edge)
    }
}

/// The lines of the pin's check report (`CheckReport::text`), each edge it names taken to its
/// record position by `record_edge` (the kernel's edge index to the record's).
#[must_use]
pub fn pin_lines(text: &str, record_edge: impl Fn(usize) -> Option<usize>) -> Vec<PinLine> {
    let number = |s: &str| -> Option<usize> {
        let digits: String = s.chars().take_while(char::is_ascii_digit).collect();
        digits.parse().ok()
    };
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| PinLine {
            test: l
                .split_once("Test #")
                .and_then(|(_, rest)| number(rest))
                .and_then(|n| u32::try_from(n).ok()),
            text: l.to_string(),
            edge: l
                .rsplit_once("[edge ")
                .and_then(|(_, rest)| number(rest))
                .and_then(&record_edge),
        })
        .collect()
}

/// One face of the pin's native body, by record position, as a pick shows it.
#[derive(Debug, Clone, PartialEq)]
pub struct PinFace {
    /// Its surface's kind (the record's, named as the lab names scx's).
    pub kind: &'static str,
    /// Its area by the pin (`Body::face_area`), or the pin's error name.
    pub area: Result<f64, String>,
}

impl PinFace {
    fn json(&self) -> Json {
        Json::obj()
            .with("kind", self.kind)
            .with("area", self.area.as_ref().ok().copied())
            .with("area_error", self.area.as_ref().err().cloned())
    }
}

/// The pin's own display mesh of its body.
#[derive(Debug, Clone, PartialEq)]
pub struct PinMesh {
    /// The chord tolerance it was made to (mm).
    pub chord: f64,
    /// The facet angle it was made to (radians).
    pub angle: Option<f64>,
    /// The points.
    pub positions: Vec<[f64; 3]>,
    /// A normal per point.
    pub normals: Vec<[f64; 3]>,
    /// The triangles, as point indices, wound outward.
    pub triangles: Vec<[u32; 3]>,
    /// Each triangle's face, by record position.
    pub face_of: Vec<u32>,
    /// Each record edge's polyline, by record position.
    pub edges: Vec<Vec<[f64; 3]>>,
    /// Each record edge's faces (one or two), by record position.
    pub edge_faces: Vec<Vec<u32>>,
    /// Faces the mesher left out, by record position, with its reason.
    pub refused: Vec<(usize, String)>,
}

fn point(p: solidcore_record::Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn points_json(v: &[[f64; 3]]) -> Json {
    Json::Arr(
        v.iter()
            .map(|p| Json::Arr(p.iter().map(|&x| Json::from(x)).collect()))
            .collect(),
    )
}

/// SolidCraft's display mesh of `record` (`kernel-solidcore` `Body::mesh` at
/// `display_tolerance(size)`): solidcore-tess's display plan, evaluated. The size is the
/// diagonal of the box round the record's vertices (1 where it gives none), as `Body::size`
/// measures a body it was not told the size of; the chord is a thousandth of it, at least
/// 0.001 mm, and the facet angle solidcore-tess's `DISPLAY_ANGLE`.
///
/// # Errors
///
/// The planner's refusal of the whole body, by its error's name.
pub fn pin_mesh(record: &Record) -> Result<PinMesh, String> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in &record.vertices {
        for (k, x) in v.point.iter().enumerate() {
            if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                *l = l.min(*x);
                *h = h.max(*x);
            }
        }
    }
    let d = lo
        .iter()
        .zip(&hi)
        .map(|(l, h)| (h - l) * (h - l))
        .sum::<f64>()
        .sqrt();
    let size = if d.is_finite() && d > 0.0 { d } else { 1.0 };
    let tolerance = solidcore_tess::MeshTolerance {
        chord: (size * 1e-3).max(1e-3),
        angle: Some(solidcore_tess::DISPLAY_ANGLE),
    };
    let (plan, _) = solidcore_tess::plan(record, &tolerance, size)
        .map_err(|e| crate::side::variant_name(&format!("{e:?}")))?;
    let (mesh, refused) = plan.evaluate();
    Ok(PinMesh {
        chord: tolerance.chord,
        angle: tolerance.angle,
        positions: mesh.positions.iter().copied().map(point).collect(),
        normals: mesh.normals.iter().copied().map(point).collect(),
        triangles: mesh.triangles.clone(),
        face_of: mesh.tri_face.clone(),
        edges: mesh
            .edges
            .iter()
            .map(|e| e.iter().copied().map(point).collect())
            .collect(),
        edge_faces: mesh.edge_faces.clone(),
        refused: refused.into_iter().map(|r| (r.face, r.reason)).collect(),
    })
}

impl PinMesh {
    /// The mesh as JSON: `{mesher, chord, angle, positions, normals, triangles, face_of, edges,
    /// edge_faces, refused: [{face, reason}]}`.
    #[must_use]
    pub fn json(&self) -> Json {
        Json::obj()
            .with("mesher", MESHER_PIN)
            .with("chord", self.chord)
            .with("angle", self.angle)
            .with("positions", points_json(&self.positions))
            .with("normals", points_json(&self.normals))
            .with(
                "triangles",
                Json::Arr(
                    self.triangles
                        .iter()
                        .map(|t| Json::Arr(t.iter().map(|&i| Json::from(u64::from(i))).collect()))
                        .collect(),
                ),
            )
            .with(
                "face_of",
                Json::Arr(
                    self.face_of
                        .iter()
                        .map(|&f| Json::from(u64::from(f)))
                        .collect(),
                ),
            )
            .with(
                "edges",
                Json::Arr(self.edges.iter().map(|e| points_json(e)).collect()),
            )
            .with(
                "edge_faces",
                Json::Arr(
                    self.edge_faces
                        .iter()
                        .map(|fs| Json::Arr(fs.iter().map(|&f| Json::from(u64::from(f))).collect()))
                        .collect(),
                ),
            )
            .with(
                "refused",
                Json::Arr(
                    self.refused
                        .iter()
                        .map(|(f, why)| Json::obj().with("face", *f).with("reason", why.as_str()))
                        .collect(),
                ),
            )
    }
}

/// The pin's mesher, as the JSON names it.
pub const MESHER_PIN: &str = "solidcore-tess display plan (SolidCraft's Body::mesh)";
/// scx's mesher, as the JSON names it (the viewer runs it on the opened body).
pub const MESHER_SCX: &str = "scx-tess display_mesh";
/// The pin's check, as the JSON names it.
pub const CHECK_PIN: &str = "solidcore Body::check(All)";
/// scx's check of the pin's body, as the JSON names it.
pub const CHECK_SCX: &str = "scx_check::check(Full) of the opened body";

/// How a finding of one check stands with the other check.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Agree {
    /// The other check names the same record edge.
    Both,
    /// Only scx's check has it.
    ScxOnly,
    /// Only the pin's check has it.
    PinOnly,
    /// A pin line naming no entity: neither placed nor matched.
    Unlocated,
}

impl Agree {
    /// Its name in the JSON.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Both => "both",
            Self::ScxOnly => "scx_only",
            Self::PinOnly => "pin_only",
            Self::Unlocated => "unlocated",
        }
    }
}

/// One finding of scx's check of the pin's body.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScxFinding {
    /// The finding's kind (its variant's name).
    pub kind: String,
    /// The record entities it is at (the scx ones mapped through [`OpenedIds`]).
    pub sites: Vec<Site>,
}

/// scx's check of the pin's body beside the pin's own, finding by finding.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CheckAgreement {
    /// scx's findings, each with how it stands with the pin's lines.
    pub scx: Vec<(ScxFinding, Agree)>,
    /// What scx's check left undecided.
    pub undecided: usize,
    /// Why scx's check did not run, where it did not.
    pub error: Option<String>,
    /// The pin's lines (by position in its report), each with how it stands with scx's
    /// findings.
    pub pin: Vec<(PinLine, Agree)>,
    /// Whether the two checks give the same verdict (both pass, or both fail); `None` where
    /// either did not run.
    pub verdicts_agree: Option<bool>,
}

/// scx's findings and the pin's lines put side by side: a finding and a line agree where
/// both name the same record edge. `scx` is `Err` where scx's check did not run; `pin_valid`
/// is the pin's verdict (`None`: its check did not run).
#[must_use]
pub fn agree(
    scx: Result<(Vec<ScxFinding>, usize), String>,
    pin: &[PinLine],
    pin_valid: Option<bool>,
) -> CheckAgreement {
    let (findings, undecided, error) = match scx {
        Ok((f, u)) => (f, u, None),
        Err(e) => (Vec::new(), 0, Some(e)),
    };
    let pin_edges: BTreeSet<usize> = pin.iter().filter_map(|l| l.edge).collect();
    let scx_edges: BTreeSet<usize> = findings
        .iter()
        .flat_map(|f| &f.sites)
        .filter_map(|s| match s {
            Site::Edge(e) => Some(*e),
            _ => None,
        })
        .collect();
    let scx_valid = error
        .is_none()
        .then_some(findings.is_empty() && undecided == 0);
    CheckAgreement {
        scx: findings
            .into_iter()
            .map(|f| {
                let both = f
                    .sites
                    .iter()
                    .any(|s| matches!(s, Site::Edge(e) if pin_edges.contains(e)));
                (f, if both { Agree::Both } else { Agree::ScxOnly })
            })
            .collect(),
        undecided,
        error,
        pin: pin
            .iter()
            .map(|l| {
                let a = match l.edge {
                    None => Agree::Unlocated,
                    Some(e) if scx_edges.contains(&e) => Agree::Both,
                    Some(_) => Agree::PinOnly,
                };
                (l.clone(), a)
            })
            .collect(),
        verdicts_agree: scx_valid.zip(pin_valid).map(|(a, b)| a == b),
    }
}

/// scx's Full check of the pin's opened body under `mode`'s proofs, its findings at the record
/// entities `ids` maps them to.
///
/// # Errors
///
/// The check's error, by name, where it did not run.
pub fn scx_check(
    body: &Brep,
    ids: &OpenedIds,
    mode: Mode,
) -> Result<(Vec<ScxFinding>, usize), String> {
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(mode.proofs());
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found =
        scx_check::check(body, &mut cx, Scope::Full).map_err(|e| format!("check_{}", e.name()))?;
    let findings = found
        .list
        .iter()
        .map(|f| {
            let (a, b) = f.sites();
            ScxFinding {
                kind: crate::side::variant_name(&format!("{f:?}")),
                sites: std::iter::once(a).chain(b).map(|e| ids.site(e)).collect(),
            }
        })
        .collect();
    Ok((findings, found.undecided.len()))
}

impl CheckAgreement {
    /// `{check, error, undecided, verdicts_agree, scx: [{kind, sites, agree}], pin: [{test,
    /// text, edge, agree}], counts: {both, scx_only, pin_only, unlocated}}`.
    #[must_use]
    pub fn json(&self) -> Json {
        let mut counts = std::collections::BTreeMap::<String, Json>::new();
        for a in [
            Agree::Both,
            Agree::ScxOnly,
            Agree::PinOnly,
            Agree::Unlocated,
        ] {
            let n = self.scx.iter().filter(|(_, x)| *x == a).count()
                + self.pin.iter().filter(|(_, x)| *x == a).count();
            counts.insert(a.name().to_string(), Json::from(n));
        }
        Json::obj()
            .with("check", CHECK_SCX)
            .with("error", self.error.clone())
            .with("undecided", self.undecided)
            .with("verdicts_agree", self.verdicts_agree)
            .with(
                "scx",
                Json::Arr(
                    self.scx
                        .iter()
                        .map(|(f, a)| {
                            Json::obj()
                                .with("kind", f.kind.as_str())
                                .with("sites", Json::Arr(f.sites.iter().map(Site::json).collect()))
                                .with("agree", a.name())
                        })
                        .collect(),
                ),
            )
            .with(
                "pin",
                Json::Arr(
                    self.pin
                        .iter()
                        .map(|(l, a)| match l.json() {
                            Json::Obj(mut m) => {
                                m.insert("agree".to_string(), Json::from(a.name()));
                                Json::Obj(m)
                            }
                            j => j,
                        })
                        .collect(),
                ),
            )
            .with("counts", Json::Obj(counts))
    }
}

/// The JSON of the pin's faces, by record position.
#[must_use]
pub fn faces_json(faces: &[PinFace]) -> Json {
    Json::Arr(faces.iter().map(PinFace::json).collect())
}

/// The JSON of the pin's check lines.
#[must_use]
pub fn lines_json(lines: &[PinLine]) -> Json {
    Json::Arr(lines.iter().map(PinLine::json).collect())
}

#[cfg(test)]
mod tests {
    use super::{Agree, PinLine, ScxFinding, Site, agree, pin_lines};

    #[test]
    fn a_pin_line_names_its_test_and_its_record_edge() {
        let text = "SmBrep::Test #82 Tolerance: too wide [owner SmVertex]\n\
                    SmEdge::Test #4 Gap: off the face [owner SmEdgeuse] [edge 7]\n";
        // kernel edge 7 is record edge 2
        let lines = pin_lines(text, |k| (k == 7).then_some(2));
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0].test, Some(82));
        assert_eq!(lines[0].edge, None);
        assert_eq!(lines[1].test, Some(4));
        assert_eq!(lines[1].edge, Some(2));
    }

    fn line(edge: Option<usize>) -> PinLine {
        PinLine {
            test: Some(4),
            text: String::new(),
            edge,
        }
    }

    fn finding(sites: Vec<Site>) -> ScxFinding {
        ScxFinding {
            kind: "EdgeOffFace".to_string(),
            sites,
        }
    }

    #[test]
    fn findings_agree_only_where_both_checks_name_the_same_record_edge() {
        let scx = vec![
            finding(vec![Site::Edge(2), Site::Face(0)]),
            finding(vec![Site::Face(1), Site::Face(3)]),
            finding(vec![Site::Edge(5)]),
        ];
        let pin = [line(Some(2)), line(Some(9)), line(None)];
        let a = agree(Ok((scx, 0)), &pin, Some(false));
        let scx: Vec<Agree> = a.scx.iter().map(|(_, x)| *x).collect();
        assert_eq!(scx, [Agree::Both, Agree::ScxOnly, Agree::ScxOnly]);
        let pin: Vec<Agree> = a.pin.iter().map(|(_, x)| *x).collect();
        assert_eq!(pin, [Agree::Both, Agree::PinOnly, Agree::Unlocated]);
        // both fail: the verdicts agree, whatever the findings
        assert_eq!(a.verdicts_agree, Some(true));
        let j = a.json();
        let n = |k: &str| j.get("counts").and_then(|c| c.get(k)).cloned();
        assert_eq!(n("both"), Some(scx_lab::json::Json::from(2_usize)));
        assert_eq!(n("scx_only"), Some(scx_lab::json::Json::from(2_usize)));
    }

    #[test]
    fn verdicts_differ_where_one_check_passes_and_none_without_both() {
        let clean = agree(Ok((Vec::new(), 0)), &[line(Some(1))], Some(false));
        assert_eq!(clean.verdicts_agree, Some(false));
        assert_eq!(clean.pin[0].1, Agree::PinOnly);
        let undecided = agree(Ok((Vec::new(), 1)), &[], Some(true));
        assert_eq!(undecided.verdicts_agree, Some(false));
        let failed = agree(Err("check_Stopped".to_string()), &[], Some(true));
        assert_eq!(failed.verdicts_agree, None);
        assert_eq!(failed.error.as_deref(), Some("check_Stopped"));
        let both_clean = agree(Ok((Vec::new(), 0)), &[], Some(true));
        assert_eq!(both_clean.verdicts_agree, Some(true));
    }
}
