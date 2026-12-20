// Written for solidcorex. Apache-2.0.
//! One point of a case: the recipe built under one proof mode, the shown shape checked,
//! measured and counted, the script's expectations judged, and an outcome ranked.
//!
//! What a point *should* build is not decided here: a person looks at it in the viewer and
//! approves it, and the body is then pinned ([`crate::pin`]); later runs are compared with
//! that body. The volume, counts and findings here are information for that look.
//!
//! **Ranks**: 4 clean; 3 built with a warning (a sampled, deferred or decided bound the
//! kernel names with an `Owed` kind, its sampling debt, or any other warning, such as a
//! feature removed, a pick not honoured or an accuracy raised, kept apart by name); 2 differs
//! (built and clean, a count the script expects not met); 1 invalid (the full check finds a
//! defect or leaves something undecided); 0 not made (a refusal, a failure or a stop, by the
//! kernel's own error name; a case with no shape is `lab_no_shape`).
//!
//! **Modes agree** when their outcomes do and their bodies do. Outcomes: the same rank, where
//! a mode warned only of sampling debt (`Owed` kinds, no other warning) counts as clean; the
//! same other warnings; and a shape not made by both at the same node with the same error
//! kind and name. Bodies: the two shown bodies compared as a pin is ([`crate::pin::compare`],
//! no allowance). The volumes' difference is reported beside it, a diagnostic only: equal
//! counts and volumes can hide a moved feature.
//!
//! **Edges by origin.** Each primitive's faces carry its node number; every operation carries
//! the numbers to the faces it makes from them ([`scx_brep::carry`]: a piece keeps its
//! parent's, a merge takes all of them). A blend's `between(a, b)` takes the edges with a face
//! descended from `a` on one side and a face descended from `b` on the other. The two must
//! descend from disjoint sets of primitives: where they share one, which side a face of it
//! stands for is not defined, and the blend is not made (`lab_between_overlaps`). A selection
//! with no edge is not made either (`lab_no_edges`): a blend of nothing is a script's mistake.
//!
//! No clock: a run reports the work its context charged, the same on every machine; the
//! command line times a run around it.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean_marked};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Carry, EdgeId, Entity, FaceId, carry};
pub use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::case::{BlendKind, Case, Edges, Node, Op, Place, Value};
use crate::json::Json;
use crate::nurbs::{Conversion, Converted};
use crate::pin::{Allowance, Verdict, compare};

/// The warning a run names where the NURBS switch's conversion was not exact ([`crate::nurbs`]).
pub const NURBS_INEXACT: &str = "nurbs_inexact";

/// The relative accuracy volumes and areas are integrated to.
const VOLUME_ACCURACY: f64 = 1e-10;

/// A proof mode a point is built under.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Mode {
    /// Every bound proved.
    Prove,
    /// The pin's sampled decision at the named sites.
    Sample,
}

impl Mode {
    /// Both, Prove first.
    pub const BOTH: [Self; 2] = [Self::Prove, Self::Sample];

    /// Its name in reports and pinned cases.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Prove => "prove",
            Self::Sample => "sample",
        }
    }

    /// The mode a name gives.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        Self::BOTH.into_iter().find(|m| m.name() == name)
    }

    /// The proof mode its operations and checks run under.
    #[must_use]
    pub const fn proofs(self) -> Proofs {
        match self {
            Self::Prove => Proofs::Prove,
            Self::Sample => Proofs::Sample,
        }
    }
}

/// Why a shape was not made: the kernel's error kind and stable name, or the lab's own
/// (`lab_*`) for a placement it cannot pass on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NotMade {
    /// The node that failed.
    pub node: usize,
    /// The error's kind ("refused", "failed", ...).
    pub kind: String,
    /// The error's name.
    pub name: String,
    /// The entities of the failed node's inputs the kernel's error names (where the operation
    /// was asked to work or where it failed), each with the input node whose body holds it:
    /// a blend's input body, by [`scx_blend::InsertError::input_entities`]; a Boolean's `a`
    /// (operand 0) or `b` (operand 1), by [`scx_boolean::boolean_marked`]. Only entities live
    /// in that input: the input counterparts of what the error names, not ids of bodies built
    /// on the way. Empty for the lab's own refusals and a primitive's (row `PF5779`). Not part
    /// of the modes' agreement (t2 1218zzHC).
    pub entities: Vec<(usize, Entity)>,
}

/// An outcome's rank and name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Outcome {
    /// 0 (not made) to 4 (clean).
    pub rank: u8,
    /// "clean", "warned", "differs", "invalid" or the error's name.
    pub name: String,
}

/// One mode's result at a point.
#[derive(Debug, Clone, PartialEq)]
pub struct ModeReport {
    /// The mode.
    pub mode: Mode,
    /// The outcome.
    pub outcome: Outcome,
    /// The first shape not made, if any.
    pub not_made: Option<NotMade>,
    /// The shown shape's check findings, by kind name.
    pub findings: Vec<String>,
    /// What the check left undecided.
    pub undecided: usize,
    /// The shown shape's volume and its estimated error (information, not a verdict).
    pub volume: Option<(f64, f64)>,
    /// The shown shape's boundary area and its estimated error (information, as the volume).
    pub area: Option<(f64, f64)>,
    /// The shown shape's face, edge and vertex counts.
    pub counts: Option<[usize; 3]>,
    /// The shown shape's faces by surface kind.
    pub surfaces: BTreeMap<String, usize>,
    /// The `Owed` kinds the operations' warnings named (sampling debt), sorted, each once.
    pub owed: Vec<String>,
    /// The operations' other warnings, by kind name, sorted, each once.
    pub warnings: Vec<String>,
    /// The expectations not met, each as `node: what`.
    pub unmet: Vec<String>,
    /// The work the operations and checks charged.
    pub work: u64,
    /// What the NURBS switch converted before the final operation (PF5895): `None` with the
    /// switch off, or no final operation. A conversion that is not exact also names the
    /// warning `nurbs_inexact`.
    pub nurbs: Option<Conversion>,
}

/// How the later modes run at a point compare with the first (module docs).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Agreement {
    /// Whether every mode's outcome agrees with the first's.
    pub outcomes: bool,
    /// The least verdict of the shown bodies compared with the first mode's (`None` where
    /// a mode made none, or one mode ran).
    pub bodies: Option<Verdict>,
    /// The largest difference of a mode's volume from the first's, in mm³ (a diagnostic).
    pub volume_gap: Option<f64>,
}

/// A point's result: every mode run.
#[derive(Debug, Clone, PartialEq)]
pub struct PointReport {
    /// The case, as the script declared it at this point.
    pub case: Case,
    /// One report per mode run.
    pub modes: Vec<ModeReport>,
    /// How the modes compare.
    pub agreement: Agreement,
}

/// A mode's standing as modes are compared: its rank, its warnings and the failed node by
/// node, kind and name.
type Standing<'a> = (u8, &'a [String], Option<(usize, &'a str, &'a str)>);

/// A mode's outcome as modes are compared: sampling debt alone counts as clean.
fn standing(m: &ModeReport) -> Standing<'_> {
    let rank = if m.outcome.rank == 3 && m.warnings.is_empty() {
        4
    } else {
        m.outcome.rank
    };
    // the failure by node, kind and name: the entities it marks are for the viewer, not a
    // verdict (t2 1218zzHC)
    let failed = m
        .not_made
        .as_ref()
        .map(|n| (n.node, n.kind.as_str(), n.name.as_str()));
    (rank, &m.warnings, failed)
}

impl PointReport {
    /// Whether the modes agree (module docs): their outcomes, and their bodies compared as
    /// a pin is.
    #[must_use]
    pub fn modes_agree(&self) -> bool {
        self.agreement.outcomes && self.agreement.bodies.is_none_or(|v| v == Verdict::Holds)
    }

    /// The least rank of the modes run (0 with none).
    #[must_use]
    pub fn rank(&self) -> u8 {
        self.modes.iter().map(|m| m.outcome.rank).min().unwrap_or(0)
    }

    /// The report as one stable JSON object: keys sorted, no clock.
    #[must_use]
    pub fn json(&self) -> Json {
        let modes = self.modes.iter().map(mode_json).collect::<Vec<_>>();
        Json::obj()
            .with("case", self.case.name.as_str())
            .with("params", point_json(&self.case.point))
            .with("modes", modes)
            .with("modes_agree", self.modes_agree())
            .with("outcomes_agree", self.agreement.outcomes)
            .with("bodies_agree", self.agreement.bodies.map(Verdict::name))
            .with("volume_gap", self.agreement.volume_gap)
            .with("rank", u64::from(self.rank()))
    }
}

/// A point's values as a JSON object.
#[must_use]
pub fn point_json(point: &crate::case::Point) -> Json {
    Json::Obj(
        point
            .iter()
            .map(|(k, v)| {
                let v = match v {
                    Value::Num(x) => Json::Num(*x),
                    Value::Text(s) => Json::Str(s.clone()),
                };
                (k.clone(), v)
            })
            .collect(),
    )
}

impl ModeReport {
    /// The mode's report as one stable JSON object (as in [`PointReport::json`]'s `modes`).
    #[must_use]
    pub fn json(&self) -> Json {
        mode_json(self)
    }
}

fn mode_json(m: &ModeReport) -> Json {
    let surfaces = m
        .surfaces
        .iter()
        .map(|(k, v)| (k.clone(), Json::from(*v)))
        .collect::<BTreeMap<_, _>>();
    let mut j = Json::obj()
        .with("mode", m.mode.name())
        .with("outcome", m.outcome.name.as_str())
        .with("rank", u64::from(m.outcome.rank))
        .with("findings", m.findings.clone())
        .with("undecided", m.undecided)
        .with("owed", m.owed.clone())
        .with("warnings", m.warnings.clone())
        .with("unmet", m.unmet.clone())
        .with("surfaces", surfaces)
        .with("work", m.work)
        .with("volume", m.volume.map(|v| v.0))
        .with("volume_error", m.volume.map(|v| v.1))
        .with("area", m.area.map(|a| a.0))
        .with("area_error", m.area.map(|a| a.1));
    if let Some(c) = &m.nurbs {
        j = j.with("nurbs", c.json());
    }
    if let Some([f, e, v]) = m.counts {
        j = j.with("faces", f).with("edges", e).with("vertices", v);
    }
    if let Some(n) = &m.not_made {
        j = j.with(
            "not_made",
            Json::obj()
                .with("node", n.node)
                .with("kind", n.kind.as_str())
                .with("name", n.name.as_str()),
        );
    }
    j
}

/// The face tags' rule: a piece keeps its parent's primitives, a merge or a coincidence
/// takes all of them.
struct Origins;

type Tags = BTreeSet<usize>;

impl Carry<Tags> for Origins {
    fn split(&self, from: &Tags) -> Option<Tags> {
        Some(from.clone())
    }

    fn merge(&self, values: &[&Tags]) -> Option<Tags> {
        Some(values.iter().flat_map(|t| t.iter().copied()).collect())
    }

    fn coincident(&self, onto: Option<&Tags>, from: &Tags) -> Option<Tags> {
        Some(
            onto.into_iter()
                .chain([from])
                .flat_map(|t| t.iter().copied())
                .collect(),
        )
    }

    fn offset(&self, from: &Tags) -> Option<Tags> {
        Some(from.clone())
    }
}

/// A shape made: its body, the primitives each face descends from, and its operation's
/// warnings: the `Owed` kinds they named, and the others by kind name.
#[derive(Debug, Clone)]
struct Made {
    body: Brep,
    tags: BTreeMap<FaceId, Tags>,
    owed: BTreeSet<String>,
    warnings: BTreeSet<String>,
}

impl Made {
    fn new(body: Brep, node: usize) -> Self {
        let tags = body.faces().map(|f| (f.id(), Tags::from([node]))).collect();
        Self {
            body,
            tags,
            owed: BTreeSet::new(),
            warnings: BTreeSet::new(),
        }
    }

    fn live(mut self) -> Self {
        let body = &self.body;
        self.tags.retain(|id, _| body.face(*id).is_some());
        self
    }
}

macro_rules! not_made {
    ($node:expr, $e:expr, $entities:expr) => {{
        let e = &$e;
        NotMade {
            node: $node,
            kind: e.kind().name().to_string(),
            name: e.name().to_string(),
            entities: $entities(e),
        }
    }};
}

/// None: what a primitive's error names is in no input body.
fn no_entities<E>(_: &E) -> Vec<(usize, Entity)> {
    Vec::new()
}

/// Whether `x` is a live entity of `body`.
fn live(body: &Brep, x: Entity) -> bool {
    match x {
        Entity::Region(id) => body.region(id).is_some(),
        Entity::Shell(id) => body.shell(id).is_some(),
        Entity::Face(id) => body.face(id).is_some(),
        Entity::Edge(id) => body.edge(id).is_some(),
        Entity::Vertex(id) => body.vertex(id).is_some(),
    }
}

/// `named`, each with its input node, kept where it is a live entity of that node's body
/// (`bodies`), once each in its order: an id of a body built on the way that the input does
/// not hold is not drawn on it (t2 1218zzHC).
fn on_inputs(
    named: impl IntoIterator<Item = (usize, Entity)>,
    bodies: &[(usize, &Brep)],
) -> Vec<(usize, Entity)> {
    let mut out = Vec::new();
    for (n, x) in named {
        let held = bodies.iter().any(|&(m, b)| m == n && live(b, x));
        if held && !out.contains(&(n, x)) {
            out.push((n, x));
        }
    }
    out
}

/// The `Owed` kinds `warnings` name (sampling debt), and every other warning by its kind's
/// name.
fn debt_of(warnings: &[Warning]) -> (BTreeSet<String>, BTreeSet<String>) {
    let mut owed = BTreeSet::new();
    let mut other = BTreeSet::new();
    for w in warnings {
        match w.kind {
            WarningKind::Sampled { owed: o }
            | WarningKind::Deferred { owed: o }
            | WarningKind::Decided { owed: o } => {
                owed.insert(format!("{o:?}"));
            }
            k => {
                other.insert(variant_name(&format!("{k:?}")));
            }
        }
    }
    (owed, other)
}

/// A variant's name from its debug text.
fn variant_name(debug: &str) -> String {
    debug
        .split(|c: char| !c.is_alphanumeric() && c != '_')
        .next()
        .unwrap_or("")
        .to_string()
}

fn lab_refusal(node: usize, name: &str) -> NotMade {
    NotMade {
        node,
        kind: "refused".to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    }
}

/// The kernel's frame for a placement.
#[must_use]
pub fn frame(at: &Place) -> Option<Frame> {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(
        Point3::new(at.origin[0], at.origin[1], at.origin[2]),
        v(at.z),
        v(at.x),
    )
}

/// The edges of `made` between a face descended from a primitive of `a` and one descended
/// from a primitive of `b`, in id order.
fn joint(made: &Made, a: &Tags, b: &Tags) -> Vec<EdgeId> {
    let from = |f: FaceId, set: &Tags| made.tags.get(&f).is_some_and(|t| !t.is_disjoint(set));
    made.body
        .edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces
                .iter()
                .any(|&fa| from(fa, a) && faces.iter().any(|&fb| fb != fa && from(fb, b)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

type Built = Vec<Option<Result<Made, NotMade>>>;

/// The edges of `made` bounding a plane face descended from a primitive of `of` that lies in
/// the plane through `point` square to `normal` ([`crate::case::same_plane`]), in id order.
fn in_plane(made: &Made, of: &Tags, point: [f64; 3], normal: [f64; 3]) -> Vec<EdgeId> {
    let on = |f: FaceId| {
        made.tags.get(&f).is_some_and(|t| !t.is_disjoint(of))
            && made.body.face(f).is_some_and(|face| match face.surface() {
                Surface::Plane(p) => crate::case::same_plane(
                    p.frame().origin().to_array(),
                    p.frame().z().as_vec().to_array(),
                    point,
                    normal,
                ),
                _ => false,
            })
    };
    made.body
        .edges()
        .filter(|e| e.fins().any(|f| on(f.face)))
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edges the blend node `i` takes from its input `m`: those between faces descended from
/// the two shapes `from` names ([`joint`]), refused where the two overlap, or those of the
/// faces in a plane ([`in_plane`]); refused where none is found.
fn blend_edges(case: &Case, i: usize, m: &Made, from: Edges) -> Result<Vec<EdgeId>, NotMade> {
    let edges = match from {
        Edges::Between(a, b) => {
            let (a, b) = (case.primitives(a), case.primitives(b));
            if !a.is_disjoint(&b) {
                return Err(lab_refusal(i, "lab_between_overlaps"));
            }
            joint(m, &a, &b)
        }
        Edges::InPlane { of, point, normal } => in_plane(m, &case.primitives(of), point, normal),
    };
    if edges.is_empty() {
        return Err(lab_refusal(i, "lab_no_edges"));
    }
    Ok(edges)
}

/// The blend node `node`'s input body under `mode` and the edges of it the blend takes, by
/// the build's own selection: what the viewer highlights when the blend is not made. With the
/// NURBS switch on and `node` the final operation, the input is converted as the build
/// converts it.
///
/// # Errors
///
/// The input not made, the selection refused (`lab_between_overlaps`, `lab_no_edges`),
/// `lab_nurbs_unconverted` for a conversion that fails, or `lab_not_a_blend` for a node that
/// is not a blend.
pub fn blend_targets(case: &Case, node: usize, mode: Mode) -> Result<(Brep, Vec<EdgeId>), NotMade> {
    let Some(Node::Blend { body, from, .. }) = case.nodes.get(node) else {
        return Err(lab_refusal(node, "lab_not_a_blend"));
    };
    let mut input = case.clone();
    input.show = Some(*body);
    input.expects.clear();
    // the input as built, converted below where the build converts it
    input.point.insert(
        crate::case::NURBS.to_string(),
        Value::Text("off".to_string()),
    );
    let (mut built, _) = build_all(&input, mode, &mut Scratch::new(), &Stop::new());
    let mut m = match built.get_mut(*body).and_then(Option::take) {
        Some(Ok(m)) => m,
        Some(Err(e)) => return Err(e),
        None => return Err(lab_refusal(*body, "lab_operand_unbuilt")),
    };
    if case.nurbs() && case.final_operation().is_some_and(|(n, _)| n == node) {
        m = to_nurbs(&m, *body)
            .map_err(|_| lab_refusal(node, "lab_nurbs_unconverted"))?
            .0;
    }
    let edges = blend_edges(case, node, &m, *from)?;
    Ok((m.body, edges))
}

/// The final operation's inputs as the NURBS switch hands them to it ([`Case::final_operation`],
/// [`crate::nurbs`]): each input's node, its body converted under `mode` and the conversion's
/// report, whether the switch is on or not. Empty where the case has no final operation.
///
/// # Errors
///
/// The first input not made, or `lab_nurbs_unconverted` (at the final node) for a conversion
/// that fails.
pub fn final_inputs(case: &Case, mode: Mode) -> Result<Vec<(usize, Brep, Converted)>, NotMade> {
    let Some((node, inputs)) = case.final_operation() else {
        return Ok(Vec::new());
    };
    let mut plain = case.clone();
    plain.expects.clear();
    plain.point.insert(
        crate::case::NURBS.to_string(),
        Value::Text("off".to_string()),
    );
    // the inputs alone: the final operation itself is not built
    plain.show = None;
    plain.nodes.truncate(node);
    let mut out = Vec::new();
    for j in inputs {
        plain.show = Some(j);
        let (mut built, _) = build_all(&plain, mode, &mut Scratch::new(), &Stop::new());
        let m = match built.get_mut(j).and_then(Option::take) {
            Some(Ok(m)) => m,
            Some(Err(e)) => return Err(e),
            None => return Err(lab_refusal(j, "lab_operand_unbuilt")),
        };
        let (twin, c) = to_nurbs(&m, j).map_err(|_| lab_refusal(node, "lab_nurbs_unconverted"))?;
        out.push((j, twin.body, c));
    }
    Ok(out)
}

fn build(case: &Case, i: usize, built: &Built, cx: &mut Cx<'_>) -> Result<Made, NotMade> {
    let get = |j: usize| -> Result<&Made, NotMade> {
        match built.get(j) {
            Some(Some(Ok(m))) => Ok(m),
            Some(Some(Err(e))) => Err(e.clone()),
            _ => Err(lab_refusal(i, "lab_operand_unbuilt")),
        }
    };
    let mm = Length::from_mm;
    match case.nodes.get(i) {
        Some(Node::Cylinder { at, radius, height }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::cylinder(&f, mm(*radius), mm(*height), cx)
                .map(|m| Made::new(m.body, i))
                .map_err(|e| not_made!(i, e, no_entities))
        }
        Some(Node::Sphere { at, radius }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::sphere(&f, mm(*radius), cx)
                .map(|m| Made::new(m.body, i))
                .map_err(|e| not_made!(i, e, no_entities))
        }
        Some(Node::Block { at, size }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::block(&f, size.map(mm), cx)
                .map(|m| Made::new(m.body, i))
                .map_err(|e| not_made!(i, e, no_entities))
        }
        Some(Node::Boolean { op, a, b }) => {
            let nodes = [*a, *b];
            let (a, b) = (get(*a)?, get(*b)?);
            let op = match op {
                Op::Union => BooleanOp::Union,
                Op::Subtract => BooleanOp::Subtract,
                Op::Intersect => BooleanOp::Intersect,
            };
            // the operands' entities, each in the node of its operand (0: `a`, 1: `b`), where
            // the error is known to name them (`boolean_marked`)
            let [na, nb] = nodes;
            let bodies = [(na, &a.body), (nb, &b.body)];
            let done = boolean_marked(&a.body, &b.body, op, cx).map_err(|f| {
                let named = |_: &scx_boolean::BooleanError| {
                    let of = f
                        .entities
                        .iter()
                        .filter_map(|&(o, x)| nodes.get(o.index()).map(|&n| (n, x)));
                    on_inputs(of, &bodies)
                };
                not_made!(i, f.error, named)
            })?;
            let tags = carry(&done.changes.faces, &a.tags, &[&a.tags, &b.tags], &Origins);
            let (owed, warnings) = debt_of(&done.report.warnings);
            Ok(Made {
                owed,
                warnings,
                body: done.body,
                tags,
            }
            .live())
        }
        Some(Node::Blend {
            body,
            from,
            kind,
            size,
        }) => {
            let m = get(*body)?;
            let edges = blend_edges(case, i, m, *from)?;
            let (size, section) = match kind {
                BlendKind::Round => (Size::Radius(mm(*size)), Section::Circle),
                BlendKind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(*size))), Section::Chord),
            };
            let ask = BlendAsk {
                edges: edges.clone(),
                size,
                section,
            };
            let done = blend_with(&m.body, &[ask], &BlendOptions::default(), cx)
                .map_err(|e| {
                    let named = |e: &scx_blend::InsertError| {
                        let of = e.input_entities().into_iter().map(|x| (*body, x));
                        on_inputs(of, &[(*body, &m.body)])
                    };
                    not_made!(i, e, named)
                })?
                .done;
            let mut tags = carry(&done.changes.faces, &m.tags, &[], &Origins);
            joined_origins(&m.body, &m.tags, &edges, &done.body, &mut tags);
            let (owed, warnings) = debt_of(&done.report.warnings);
            Ok(Made {
                owed,
                warnings,
                body: done.body,
                tags,
            }
            .live())
        }
        None => Err(lab_refusal(i, "lab_no_node")),
    }
}

/// The faces of `body` next to each face, across its edges.
fn neighbours(body: &Brep) -> BTreeMap<FaceId, BTreeSet<FaceId>> {
    let mut out: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for e in body.edges() {
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        for &a in &faces {
            for &b in &faces {
                if a != b {
                    out.entry(a).or_default().insert(b);
                }
            }
        }
    }
    out
}

/// The origins of a face a blend made (PF5977): the faces it joins. A face of the result
/// that carries no origin (a round's, a chamfer's) takes, for each blended edge of `input`,
/// the origins of that edge's two faces where it lies next to a face carrying each (the two
/// faces the edge's blend joins, kept or cut back); next to no such pair, those of each pair
/// one of whose faces it lies next to (a round that took the whole of a face). A corner patch
/// between blends only, next to no face of a pair, keeps none. The pin's side applies the same rule, so both pick alike: a later
/// `between` reaches the edges a blend face carries on (a hole's rim over an earlier round).
fn joined_origins(
    input: &Brep,
    input_tags: &BTreeMap<FaceId, Tags>,
    blended: &[EdgeId],
    out: &Brep,
    tags: &mut BTreeMap<FaceId, Tags>,
) {
    let mut pairs: Vec<(&Tags, &Tags)> = Vec::new();
    for &e in blended {
        let Some(edge) = input.edge(e) else { continue };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if let [a, b] = faces.as_slice()
            && let (Some(ta), Some(tb)) = (input_tags.get(a), input_tags.get(b))
        {
            pairs.push((ta, tb));
        }
    }
    let next = neighbours(out);
    let mut made = Vec::new();
    for f in out.faces() {
        let id = f.id();
        if tags.get(&id).is_some_and(|t| !t.is_empty()) {
            continue;
        }
        let near: Vec<&Tags> = next
            .get(&id)
            .into_iter()
            .flatten()
            .filter_map(|n| tags.get(n))
            .collect();
        let both = pairs
            .iter()
            .any(|(ta, tb)| near.contains(ta) && near.contains(tb));
        let mut joined = Tags::new();
        for (ta, tb) in &pairs {
            let (na, nb) = (near.contains(ta), near.contains(tb));
            if (na && nb) || (!both && (na || nb)) {
                joined.extend(ta.iter().copied());
                joined.extend(tb.iter().copied());
            }
        }
        if !joined.is_empty() {
            made.push((id, joined));
        }
    }
    tags.extend(made);
}

/// A surface's kind, as reports and the viewer's colours name it.
#[must_use]
pub fn surface_kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        Surface::Nurbs(_) => "nurbs",
        Surface::Procedural(_) => "procedural",
        _ => "other",
    }
}

/// A body's faces by surface kind.
#[must_use]
pub fn surfaces(body: &Brep) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for f in body.faces() {
        *out.entry(surface_kind(f.surface()).to_string())
            .or_default() += 1;
    }
    out
}

/// A body's face, edge and vertex counts.
#[must_use]
pub fn counts(body: &Brep) -> [usize; 3] {
    [
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// The nodes a mode must build: the shown one and every expectation's, with their operands.
fn needed(case: &Case) -> BTreeSet<usize> {
    let mut todo: Vec<usize> = case
        .expects
        .iter()
        .map(|e| e.node)
        .chain(case.shown())
        .collect();
    let mut out = BTreeSet::new();
    while let Some(n) = todo.pop() {
        if !out.insert(n) {
            continue;
        }
        match case.nodes.get(n) {
            Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
            Some(Node::Blend { body, .. }) => todo.push(*body),
            _ => {}
        }
    }
    out
}

/// `m`'s body converted to its NURBS form by scx's own conversion ([`scx_bodyq::nurbs_twin`],
/// [`crate::nurbs`]): the twin keeps every id, so the faces' origins still hold.
///
/// # Errors
///
/// The twin's refusal, by its text.
fn to_nurbs(m: &Made, node: usize) -> Result<(Made, Converted), String> {
    let twin = scx_bodyq::nurbs_twin(&m.body, &[]).map_err(|e| e.to_string())?;
    let mut c = Converted {
        node,
        faces: twin.body.faces().len(),
        exact: twin.rewritten.len(),
        edges: twin.body.edges().len(),
        ..Converted::default()
    };
    for (f, why) in &twin.kept {
        match why {
            scx_bodyq::Kept::Nurbs => c.already += 1,
            scx_bodyq::Kept::Asked => c.inexact.push((f.to_string(), "kept".to_string())),
            scx_bodyq::Kept::Inexact => c.inexact.push((
                f.to_string(),
                "kept: a procedural surface with no exact NURBS net".to_string(),
            )),
            scx_bodyq::Kept::NoBox => c.inexact.push((
                f.to_string(),
                "kept: the face has no bounded uv box".to_string(),
            )),
            scx_bodyq::Kept::PastTurn => c.inexact.push((
                f.to_string(),
                "kept: the face's uv box runs past one turn".to_string(),
            )),
        }
    }
    // scx's twin rewrites surfaces only: the edges keep their curves
    c.curves_left = twin
        .body
        .edges()
        .filter(|e| {
            !matches!(
                &e.geometry().shape,
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Nurbs(_),
                    ..
                } | scx_brep::EdgeShape::Collapsed
            )
        })
        .count();
    let made = Made {
        body: twin.body,
        tags: m.tags.clone(),
        owed: m.owed.clone(),
        warnings: m.warnings.clone(),
    };
    Ok((made, c))
}

/// Every node `case` needs, built under `mode` in one context, the work polling `stop` (a
/// stopped node is not made). With the NURBS switch on ([`Case::nurbs`]) the final
/// operation's inputs are converted just before it ([`to_nurbs`]) and the conversion
/// reported; the inputs' own nodes keep their bodies as built (their expectations are judged
/// on them).
fn build_all(
    case: &Case,
    mode: Mode,
    scratch: &mut Scratch,
    stop: &Stop,
) -> (Built, Option<Conversion>) {
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(mode.proofs());
    let need = needed(case);
    let last = case.nurbs().then(|| case.final_operation()).flatten();
    let mut conversion = None;
    let mut built: Built = Vec::new();
    for i in 0..case.nodes.len() {
        let r = need.contains(&i).then(|| {
            let mut cx = Cx::new(&doc, &settings, scratch, stop, &NoTrace);
            match &last {
                Some((n, inputs)) if *n == i => {
                    let (r, c) = build_converted(case, i, inputs, &mut built, &mut cx);
                    conversion = Some(c);
                    r
                }
                _ => build(case, i, &built, &mut cx),
            }
        });
        built.push(r);
    }
    (built, conversion)
}

/// The final operation `i` built on its `inputs` converted to NURBS ([`to_nurbs`]), the
/// inputs' own bodies put back after; a conversion that fails leaves the operation not made
/// (`lab_nurbs_unconverted`).
fn build_converted(
    case: &Case,
    i: usize,
    inputs: &[usize],
    built: &mut Built,
    cx: &mut Cx<'_>,
) -> (Result<Made, NotMade>, Conversion) {
    let mut c = Conversion {
        node: i,
        ..Conversion::default()
    };
    let mut kept = Vec::new();
    for &j in inputs {
        let Some(Some(Ok(m))) = built.get(j) else {
            // an input not made: the operation reports it as it would without the switch
            continue;
        };
        match to_nurbs(m, j) {
            Ok((twin, report)) => {
                c.inputs.push(report);
                if let Some(slot) = built.get_mut(j) {
                    kept.push((j, slot.replace(Ok(twin))));
                }
            }
            Err(e) => {
                c.error = Some(format!("node {j}: {e}"));
                break;
            }
        }
    }
    let r = if c.error.is_some() {
        Err(lab_refusal(i, "lab_nurbs_unconverted"))
    } else {
        build(case, i, built, cx)
    };
    for (j, own) in kept {
        if let Some(slot) = built.get_mut(j) {
            *slot = own;
        }
    }
    (r, c)
}

/// The shown shape's body built under `mode`: what a pinned case records and compares.
///
/// # Errors
///
/// The first shape not made.
pub fn shown_body(case: &Case, mode: Mode) -> Result<Brep, NotMade> {
    shown_body_until(case, mode, &Stop::new())
}

/// [`shown_body`], the build polling `stop` through the kernel's own checks: once it is set
/// the build ends early, the shape not made. The viewer's builds while a parameter is dragged
/// (row PF5901): a build for a value already passed is cancelled this way.
///
/// # Errors
///
/// The first shape not made (a stopped build: the node it stopped in).
pub fn shown_body_until(case: &Case, mode: Mode, stop: &Stop) -> Result<Brep, NotMade> {
    shown_made_until(case, mode, stop).map(|(body, _)| body)
}

/// [`shown_body_until`] with each face's origins: the case's primitives (node indices) it
/// descends from, as blend selections read them (a piece keeps its parent's, a merge takes
/// all); a face made by an operation (a blend's) has none. The viewer's details name them
/// (row PF5985).
///
/// # Errors
///
/// As [`shown_body_until`].
pub fn shown_made_until(
    case: &Case,
    mode: Mode,
    stop: &Stop,
) -> Result<(Brep, BTreeMap<FaceId, BTreeSet<usize>>), NotMade> {
    let shown = case.shown().ok_or_else(|| lab_refusal(0, "lab_no_shape"))?;
    let (mut built, _) = build_all(case, mode, &mut Scratch::new(), stop);
    if let Some(Some(Err(e))) = built.iter().find(|b| matches!(b, Some(Err(_)))) {
        return Err(e.clone());
    }
    match built.get_mut(shown).and_then(Option::take) {
        Some(Ok(m)) => Ok((m.body, m.tags)),
        Some(Err(e)) => Err(e),
        None => Err(lab_refusal(shown, "lab_operand_unbuilt")),
    }
}

/// Builds `case` under `mode` and reports on it.
#[must_use]
pub fn run_mode(case: &Case, mode: Mode) -> ModeReport {
    run_mode_body(case, mode).0
}

/// [`run_mode`], with the shown body where it was made: one build for both, so a caller
/// that shows the body (the viewer) need not build it again with [`shown_body`].
///
/// The body is `None` whenever the report is not made (`report.not_made`), even where the
/// shown shape itself was built and only another needed shape (an expectation's) failed; an
/// unmet expectation still returns the body. To draw what did build, build the shown shape
/// alone ([`shown_body`] of the case with its expectations cleared).
#[must_use]
pub fn run_mode_body(case: &Case, mode: Mode) -> (ModeReport, Option<Brep>) {
    run_mode_check(case, mode, Scope::Full, &Stop::new())
}

/// [`run_mode_body`], its check asked at `scope` and the work polling `stop`. The viewer
/// checks each edit at [`Scope::Feature`] (D77: everything but the face pairs) and asks
/// [`Scope::Full`] on a button; the sweep and the pin comparison ask [`Scope::Full`]. Once
/// `stop` is set the report is incomplete (the build, the check or the volume ends
/// `stopped`): a caller that sets it drops the report.
#[must_use]
pub fn run_mode_check(
    case: &Case,
    mode: Mode,
    scope: Scope,
    stop: &Stop,
) -> (ModeReport, Option<Brep>) {
    let (report, body, _) = run_mode_timed(case, mode, scope, stop, &|| 0.0);
    (report, body)
}

/// How long each part of a mode's run took, in the seconds of the caller's clock (row
/// PF5877): for display only, never part of a report.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Timing {
    /// The nodes built.
    pub build: f64,
    /// The shown body's counts, surface kinds, volume and area.
    pub measure: f64,
    /// The shown body's check at the run's scope and the expectations' checks and counts.
    pub check: f64,
}

/// [`run_mode_check`], its parts timed by `clock` (seconds from any origin, read four times):
/// the lab's own runs pass none (time never reaches a result), a viewer or the pin comparison
/// one that reads the wall clock.
#[must_use]
pub fn run_mode_timed(
    case: &Case,
    mode: Mode,
    scope: Scope,
    stop: &Stop,
    clock: &dyn Fn() -> f64,
) -> (ModeReport, Option<Brep>, Timing) {
    let t0 = clock();
    let mut scratch = Scratch::new();
    let (built, conversion) = build_all(case, mode, &mut scratch, stop);
    let t1 = clock();
    let mut t2 = t1;
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(mode.proofs());
    let made = |j: usize| match built.get(j) {
        Some(Some(Ok(m))) => Some(m),
        _ => None,
    };
    let mut report = ModeReport {
        mode,
        outcome: Outcome {
            rank: 4,
            name: "clean".to_string(),
        },
        // The first failure among the nodes needed, by node order.
        not_made: built
            .iter()
            .find_map(|b| match b {
                Some(Err(e)) => Some(e.clone()),
                _ => None,
            })
            .or_else(|| {
                case.shown()
                    .is_none()
                    .then(|| lab_refusal(0, "lab_no_shape"))
            }),
        findings: Vec::new(),
        undecided: 0,
        volume: None,
        area: None,
        counts: None,
        surfaces: BTreeMap::new(),
        owed: built
            .iter()
            .flatten()
            .flatten()
            .flat_map(|m| m.owed.iter().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect(),
        warnings: built
            .iter()
            .flatten()
            .flatten()
            .flat_map(|m| m.warnings.iter().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect(),
        unmet: Vec::new(),
        work: 0,
        nurbs: None,
    };
    if let Some(c) = conversion {
        if !c.exact() {
            report.warnings.push(NURBS_INEXACT.to_string());
            report.warnings.sort();
            report.warnings.dedup();
        }
        report.nurbs = Some(c);
    }
    let mut checked: BTreeMap<usize, (Vec<String>, usize)> = BTreeMap::new();
    let mut check = |j: usize, scratch: &mut Scratch| -> Option<(Vec<String>, usize)> {
        if let Some(c) = checked.get(&j) {
            return Some(c.clone());
        }
        let m = made(j)?;
        let mut cx = Cx::new(&doc, &settings, scratch, stop, &NoTrace);
        let c = match scx_check::check(&m.body, &mut cx, scope) {
            Ok(f) => (f.list.iter().map(finding_name).collect(), f.undecided.len()),
            Err(e) => (vec![format!("check_{}", e.name())], 0),
        };
        checked.insert(j, c.clone());
        Some(c)
    };
    if let Some(m) = case.shown().and_then(made) {
        report.counts = Some(counts(&m.body));
        report.surfaces = surfaces(&m.body);
        report.volume = RelAccuracy::new(VOLUME_ACCURACY).ok().and_then(|acc| {
            scx_mass::volume(&m.body, acc, &mut scratch, &mut Budget::unlimited(), stop)
                .ok()
                .map(|e| (e.value, e.error))
        });
        report.area = RelAccuracy::new(VOLUME_ACCURACY).ok().and_then(|acc| {
            scx_mass::area(&m.body, acc, &mut scratch, &mut Budget::unlimited(), stop)
                .ok()
                .map(|e| (e.value, e.error))
        });
        t2 = clock();
        if let Some((f, u)) = case.shown().and_then(|s| check(s, &mut scratch)) {
            report.findings = f;
            report.undecided = u;
        }
    }
    let mut invalid = !report.findings.is_empty() || report.undecided > 0;
    for e in &case.expects {
        let n = e.node;
        let Some(m) = made(n) else { continue };
        if e.clean
            && let Some((f, u)) = check(n, &mut scratch)
            && (!f.is_empty() || u > 0)
        {
            invalid = true;
            report.unmet.push(format!(
                "{n}: check found {} and left {u} undecided",
                f.join(" ")
            ));
        }
        let c = counts(&m.body);
        for (want, got, what) in [
            (e.faces, c[0], "faces"),
            (e.edges, c[1], "edges"),
            (e.vertices, c[2], "vertices"),
        ] {
            if let Some(w) = want.filter(|w| *w != got) {
                report
                    .unmet
                    .push(format!("{n}: {got} {what}, expected {w}"));
            }
        }
    }
    let t3 = clock();
    report.work = scratch.charged();
    report.outcome = if let Some(n) = &report.not_made {
        Outcome {
            rank: 0,
            name: n.name.clone(),
        }
    } else if invalid {
        Outcome {
            rank: 1,
            name: "invalid".to_string(),
        }
    } else if !report.unmet.is_empty() {
        Outcome {
            rank: 2,
            name: "differs".to_string(),
        }
    } else if !report.owed.is_empty() || !report.warnings.is_empty() {
        Outcome {
            rank: 3,
            name: "warned".to_string(),
        }
    } else {
        Outcome {
            rank: 4,
            name: "clean".to_string(),
        }
    };
    let body = case
        .shown()
        .and_then(made)
        .map(|m| m.body.clone())
        .filter(|_| report.not_made.is_none());
    let timing = Timing {
        build: t1 - t0,
        measure: t2 - t1,
        check: t3 - t2,
    };
    (report, body, timing)
}

/// A finding's kind: its variant's name.
fn finding_name(f: &scx_check::Finding) -> String {
    variant_name(&format!("{f:?}"))
}

/// How every mode compares with the first (module docs).
fn agreement(runs: &[(ModeReport, Option<Brep>)]) -> Agreement {
    let Some((first, first_body)) = runs.first() else {
        return Agreement {
            outcomes: true,
            ..Agreement::default()
        };
    };
    let rest = runs.get(1..).unwrap_or(&[]);
    let outcomes = rest.iter().all(|(m, _)| standing(m) == standing(first));
    let mut bodies = None;
    for (_, b) in rest {
        let v = match (first_body, b) {
            (Some(x), Some(y)) => {
                compare(x, y, Allowance::NONE).map_or(Verdict::Inconclusive, |c| c.verdict)
            }
            _ => continue,
        };
        // the least: fails below inconclusive below holds
        bodies = Some(match (bodies, v) {
            (Some(Verdict::Fails), _) | (_, Verdict::Fails) => Verdict::Fails,
            (Some(Verdict::Inconclusive), _) | (_, Verdict::Inconclusive) => Verdict::Inconclusive,
            _ => Verdict::Holds,
        });
    }
    let volume_gap = rest
        .iter()
        .filter_map(|(m, _)| Some((m.volume?.0 - first.volume?.0).abs()))
        .reduce(f64::max);
    Agreement {
        outcomes,
        bodies,
        volume_gap,
    }
}

/// Builds `case` under each of `modes`.
#[must_use]
pub fn run(case: &Case, modes: &[Mode]) -> PointReport {
    let runs: Vec<(ModeReport, Option<Brep>)> =
        modes.iter().map(|&m| run_mode_body(case, m)).collect();
    let agreement = agreement(&runs);
    PointReport {
        case: case.clone(),
        modes: runs.into_iter().map(|(m, _)| m).collect(),
        agreement,
    }
}

#[cfg(test)]
mod tests {
    use super::{Agreement, ModeReport, NotMade, Outcome, agreement};
    use crate::pin::Verdict;
    use crate::run::Mode;
    use scx_brep::{EdgeId, Entity, FaceId};
    use std::collections::BTreeMap;

    fn report(mode: Mode, rank: u8, owed: &[&str], warnings: &[&str]) -> ModeReport {
        ModeReport {
            mode,
            outcome: Outcome {
                rank,
                name: String::new(),
            },
            not_made: None,
            findings: Vec::new(),
            undecided: 0,
            volume: None,
            area: None,
            counts: None,
            surfaces: BTreeMap::new(),
            owed: owed.iter().map(|s| (*s).to_string()).collect(),
            warnings: warnings.iter().map(|s| (*s).to_string()).collect(),
            unmet: Vec::new(),
            work: 0,
            nurbs: None,
        }
    }

    fn outcomes(a: ModeReport, b: ModeReport) -> bool {
        let Agreement {
            outcomes, bodies, ..
        } = agreement(&[(a, None), (b, None)]);
        assert_eq!(bodies, None::<Verdict>);
        outcomes
    }

    #[test]
    fn sampling_debt_alone_counts_as_clean() {
        let clean = || report(Mode::Prove, 4, &[], &[]);
        assert!(outcomes(
            clean(),
            report(Mode::Sample, 3, &["MarchCert"], &[])
        ));
        // any other warning is a different outcome
        assert!(!outcomes(
            clean(),
            report(Mode::Sample, 3, &[], &["FeatureRemoved"])
        ));
        assert!(!outcomes(
            clean(),
            report(Mode::Sample, 3, &["MarchCert"], &["PickNotHonoured"])
        ));
    }

    #[test]
    fn refusals_agree_only_by_kind_and_name() {
        let marked = |mode, node, kind: &str, name: &str, entities: &[(usize, Entity)]| {
            let mut r = report(mode, 0, &[], &[]);
            r.not_made = Some(NotMade {
                node,
                kind: kind.to_string(),
                name: name.to_string(),
                entities: entities.to_vec(),
            });
            r
        };
        let refused = |mode, kind: &str, name: &str| marked(mode, 3, kind, name, &[]);
        // the entities marked do not decide agreement: different, missing or reordered
        let (e, f) = (
            (2, Entity::Edge(EdgeId::from_raw(17))),
            (2, Entity::Face(FaceId::from_raw(0))),
        );
        for (x, y) in [
            (vec![e], vec![f]),
            (vec![e, f], vec![]),
            (vec![e, f], vec![f, e]),
        ] {
            assert!(outcomes(
                marked(Mode::Prove, 3, "refused", "blend_trim", &x),
                marked(Mode::Sample, 3, "refused", "blend_trim", &y)
            ));
        }
        // the node does
        assert!(!outcomes(
            marked(Mode::Prove, 3, "refused", "blend_trim", &[e]),
            marked(Mode::Sample, 2, "refused", "blend_trim", &[e])
        ));
        assert!(outcomes(
            refused(Mode::Prove, "refused", "blend_trim"),
            refused(Mode::Sample, "refused", "blend_trim")
        ));
        assert!(!outcomes(
            refused(Mode::Prove, "refused", "blend_trim"),
            refused(Mode::Sample, "refused", "NotMirror")
        ));
        assert!(!outcomes(
            refused(Mode::Prove, "refused", "blend_trim"),
            refused(Mode::Sample, "failed", "blend_trim")
        ));
    }
}
