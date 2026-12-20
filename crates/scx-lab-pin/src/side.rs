// Written for solidcorex. Apache-2.0.
//! A case's recipe built on the pinned solidcore, through its application operations
//! (`solidcore-ops`, the entries SolidCraft calls), with every upstream fix on as SolidCraft's
//! backend runs them.
//!
//! The lab's host calls map one to one:
//!
//! | lab node | pin |
//! |---|---|
//! | `cylinder(frame, r, h)` | `make_cylinder([0; 3], r, h)` then `Body::transform` by the frame |
//! | `sphere(frame, r)` | `make_sphere([0; 3], r)` then the frame |
//! | `box(frame, size)` | `make_box([0; 3], size)` then the frame |
//! | `union` / `subtract` / `intersect` | `boolean::boolean` (an empty result is not made, `Empty`) |
//! | `round` / `chamfer` of `between(a, b)` or `in_plane(a, point, normal)` | `blend_ordered`, `Blend::Round` / `Blend::Chamfer`, one size, `Corners::Filled`, default options |
//! | the NURBS switch (`nurbs` = `on`, PF5895) | `SmApiTurnToNurbs` (`solidcore::topology::api_files::turn_to_nurbs`) on each input of the final operation, just before it |
//!
//! The frame is scx's own ([`scx_lab::run::frame`]): the matrix's rows are its x, y and z axes and
//! its origin, so both kernels place a primitive alike, seam included (both put a cylinder's and
//! a sphere's seam on the frame's x axis).
//!
//! **Edges by origin**, as the lab picks them on scx: each primitive's faces carry its node
//! number through the pin's provenance hook ([`solidcore_ops::provenance`]: a split piece and a
//! merge or coincidence survivor keep every number they meet), and a blend takes the record
//! edges with a face descended from one side's primitives and another face from the other's. The
//! same refusals as on scx: overlapping sides (`lab_between_overlaps`) and no edge
//! (`lab_no_edges`).
//!
//! `in_plane` picks the record edges of the record's plane faces (`Plane`, `PlaneThrough`)
//! descended from its shape that lie in its plane ([`scx_lab::case::same_plane`], as on scx).
//!
//! **The NURBS switch** converts with the pin's own `turn_to_nurbs`, which rewrites surfaces
//! and edge curves in place (face and edge numbers, and so the origins, kept). What it does to
//! each face is read from the record before and after ([`scx_lab::nurbs`]): a plane, cylinder,
//! cone, sphere or torus becomes its exact NURBS form; a ball patch, blend, sweep or placed
//! revolution takes the NURBS net the pin holds for it, which is its fitted approximation,
//! listed as inexact; a face still not NURBS after it is listed as left. A curve that is not a
//! line, circle, ellipse or B-spline before (an intersection curve, a polyline) is approximated
//! and counted in `curves_left`.
//!
//! The shown shape is then checked by the pin's own validity check (`Body::check`, every test),
//! measured (`Body::volume`), counted, its faces counted by surface kind (the record's), and its
//! record written as an `SCBREP05` file and read into scx ([`scx_import_sc::read`], then
//! [`scx_import_sc::open`] under [`Trust::Exact`](scx_import_sc::Trust::Exact)): the body the lab
//! compares with scx's.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Once;

use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_lab::case::{BlendKind, Case, Edges, Node, Op, Place, same_plane};
use scx_lab::nurbs::{Conversion, Converted};
use scx_lab::run::{NotMade, Outcome};
use solidcore_ops as ops;
use solidcore_ops::Order;
use solidcore_ops::blend::{Blend, BlendOptions, Corners};
use solidcore_ops::boolean::BooleanOp;
use solidcore_ops::check::CheckLevel;
use solidcore_ops::provenance::{Carrier, FIRST_ID, Provenance};
use solidcore_ops::{Body, make_box, make_cylinder, make_sphere};
use solidcore_record::brep::{Brep as Record, Curve, Loop, Surface};
use solidcore_record::native::{Runtime, Saved, encode};

use crate::view::{Asks, OpenedIds, PinFace, PinLine, PinMesh, pin_lines, pin_mesh};

/// The relative accuracy the pin's volume and area are integrated to (the lab's scx ones').
const VOLUME_ACCURACY: f64 = 1e-10;

/// The pin's validity check of a body: how many tests failed and which.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Validity {
    /// Failed tests; 0 when the pin finds the body valid.
    pub failures: usize,
    /// The failed tests' numbers (`SmBrep::Test #82` is 82), in the report's order.
    pub tests: Vec<u32>,
}

/// How the pin's body read into scx.
#[derive(Debug, Clone)]
pub enum Read {
    /// Read exactly as the pin wrote it.
    Opened(Brep),
    /// Not read: the step and the error's name.
    Refused(String),
}

/// The pin's result at a point.
#[derive(Debug, Clone)]
pub struct PinRun {
    /// 4 valid, 1 invalid (the pin's check failed a test, or could not run), 0 not made.
    pub outcome: Outcome,
    /// The first shape not made, by the pin's error name.
    pub not_made: Option<NotMade>,
    /// The pin's check of the shown body.
    pub validity: Option<Validity>,
    /// The check's error name, where it did not run.
    pub check_error: Option<String>,
    /// The shown body's volume, or the pin's error name.
    pub volume: Option<Result<f64, String>>,
    /// The shown body's boundary area, or the pin's error name.
    pub area: Option<Result<f64, String>>,
    /// Faces, edges and vertices of the shown body.
    pub counts: Option<[usize; 3]>,
    /// The shown body's faces by surface kind (the record's, named as the lab names scx's).
    pub surfaces: BTreeMap<String, usize>,
    /// The shown body's tolerance, the pin's.
    pub tolerance: Option<f64>,
    /// The shown body read into scx.
    pub read: Option<Read>,
    /// The scx id each record entity was opened as, where the body read into scx.
    pub opened_ids: Option<OpenedIds>,
    /// The pin's check report, line by line, each edge it names at its record position.
    pub lines: Vec<PinLine>,
    /// The shown body's faces by record position, kind and area (asked: [`Asks::pin_mesh`]).
    pub faces: Vec<PinFace>,
    /// The pin's own display mesh of the shown body (asked: [`Asks::pin_mesh`]), or why
    /// there is none.
    pub mesh: Option<Result<PinMesh, String>>,
    /// How long each part of the pin's run took.
    pub timing: PinTiming,
    /// What the NURBS switch converted before the final operation (`None` with it off).
    pub nurbs: Option<Conversion>,
}

/// How long each part of the pin's run took, in the seconds of [`run`]'s clock (`--timing`,
/// row PF5877): building the case's nodes, checking the shown body, measuring it (volume, area, counts, tolerance) and taking
/// its record and reading that into scx.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PinTiming {
    /// The case's nodes built on the pin.
    pub build: f64,
    /// The pin's check of the shown body (`CheckLevel::All`).
    pub check: f64,
    /// Volume, area, counts and tolerance.
    pub measure: f64,
    /// The body's record taken and read into scx.
    pub record: f64,
    /// The pin's display mesh and face areas (asked: [`Asks::pin_mesh`]).
    pub mesh: f64,
}

/// Which primitives (node numbers) a face descends from: the provenance the pin carries.
#[derive(Clone, Debug, PartialEq)]
struct Origins(BTreeSet<usize>);

impl Origins {
    fn joined(&self, other: Option<&Self>) -> Self {
        Self(
            self.0
                .iter()
                .chain(other.into_iter().flat_map(|o| o.0.iter()))
                .copied()
                .collect(),
        )
    }
}

impl Provenance for Origins {
    const ID: u64 = FIRST_ID;
    fn split(&self, child: Option<&Self>) -> Option<Self> {
        Some(self.joined(child))
    }
    fn merge(&self, result: Option<&Self>) -> Option<Self> {
        Some(self.joined(result))
    }
    fn coincident(&self, onto: Option<&Self>) -> Option<Self> {
        Some(self.joined(onto))
    }
}

/// An error's name: its variant's, from its debug text.
pub(crate) fn variant_name(debug: &str) -> String {
    debug
        .split(|c: char| !c.is_alphanumeric() && c != '_')
        .next()
        .unwrap_or("")
        .to_string()
}

fn pin_error(node: usize, e: &ops::Error) -> NotMade {
    NotMade {
        node,
        kind: "pin".to_string(),
        name: variant_name(&format!("{e:?}")),
        // the pin's error names no scx entity
        entities: Vec::new(),
    }
}

fn lab_refusal(node: usize, name: &str) -> NotMade {
    NotMade {
        node,
        kind: "refused".to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    }
}

/// Every upstream fix on, once per process, as SolidCraft's backend names them.
fn fixes() {
    static ONCE: Once = Once::new();
    ONCE.call_once(|| {
        // An unknown name cannot happen (the names are the kernel's own list); a refusal leaves
        // the fixes as they were, which the report cannot see, so it is not hidden: the build
        // would fail every case alike.
        let _ = ops::session::set_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied());
    });
}

/// The pin's matrix for a placement: rows x, y, z, then the origin (`p' = p·A + t`).
fn matrix(at: &Place) -> Option<[[f64; 4]; 4]> {
    let f = scx_lab::run::frame(at)?;
    let row = |v: [f64; 3], w: f64| [v[0], v[1], v[2], w];
    Some([
        row(f.x().as_vec().to_array(), 0.0),
        row(f.y().as_vec().to_array(), 0.0),
        row(f.z().as_vec().to_array(), 0.0),
        row(f.origin().to_array(), 1.0),
    ])
}

/// A primitive placed and its faces tagged with its node.
fn primitive(
    i: usize,
    at: &Place,
    make: impl FnOnce() -> ops::Result<Body>,
) -> Result<Body, NotMade> {
    let m = matrix(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
    let body = make().map_err(|e| pin_error(i, &e))?;
    body.transform(&m).map_err(|e| pin_error(i, &e))?;
    let (_, order) = body.to_record().map_err(|e| pin_error(i, &e))?;
    let tags = (0..order.faces.len())
        .map(|f| (Carrier::Face(f), Origins(BTreeSet::from([i]))))
        .collect();
    body.attach(&order, tags).map_err(|e| pin_error(i, &e))?;
    Ok(body)
}

/// The record edges of `body` between a face descended from `a` and another from `b`.
fn joint(
    body: &Body,
    record: &Record,
    order: &Order,
    a: &BTreeSet<usize>,
    b: &BTreeSet<usize>,
) -> ops::Result<Vec<usize>> {
    let carried = body.carried::<Origins>(order)?;
    let from = |f: usize, set: &BTreeSet<usize>| {
        carried
            .faces
            .get(f)
            .and_then(Option::as_ref)
            .is_some_and(|o| !o.0.is_disjoint(set))
    };
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    Ok(faces_of
        .iter()
        .enumerate()
        .filter(|(_, faces)| {
            faces
                .iter()
                .any(|&fa| from(fa, a) && faces.iter().any(|&fb| fb != fa && from(fb, b)))
        })
        .map(|(e, _)| e)
        .collect())
}

/// The record edges of `body` bounding a plane face descended from `of` that lies in the plane
/// through `point` square to `normal` ([`same_plane`]).
fn in_plane(
    body: &Body,
    record: &Record,
    order: &Order,
    of: &BTreeSet<usize>,
    point: [f64; 3],
    normal: [f64; 3],
) -> ops::Result<Vec<usize>> {
    let carried = body.carried::<Origins>(order)?;
    let mut out = BTreeSet::new();
    for (f, face) in record.faces.iter().enumerate() {
        let from = carried
            .faces
            .get(f)
            .and_then(Option::as_ref)
            .is_some_and(|o| !o.0.is_disjoint(of));
        let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let cross = |a: [f64; 3], b: [f64; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let plane = match &face.surface {
            Surface::Plane {
                origin,
                u_axis,
                v_axis,
            } => Some((*origin, cross(*u_axis, *v_axis))),
            Surface::PlaneThrough {
                origin,
                u_point,
                v_point,
            } => Some((
                *origin,
                cross(sub(*u_point, *origin), sub(*v_point, *origin)),
            )),
            _ => None,
        };
        if !from || !plane.is_some_and(|(o, n)| same_plane(o, n, point, normal)) {
            continue;
        }
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                out.extend(edges.iter().map(|e| e.edge as usize));
            }
        }
    }
    Ok(out.into_iter().collect())
}

/// What the pin's conversion does to a record face of this surface (module docs): `None` for
/// an exact form, else why not.
fn face_form(s: &Surface) -> Option<&'static str> {
    match s {
        Surface::Plane { .. }
        | Surface::PlaneThrough { .. }
        | Surface::Cylinder { .. }
        | Surface::Cone { .. }
        | Surface::Sphere { .. }
        | Surface::Torus { .. }
        | Surface::Spline { .. }
        | Surface::RationalSpline { .. } => None,
        Surface::BallPatch { .. } => Some("approximated: the ball patch's NURBS net"),
        Surface::Blend { .. } => Some("approximated: the blend's fitted NURBS net"),
        Surface::Sweep { .. } => Some("approximated: the sweep's fitted NURBS net"),
        Surface::PlacedRevolution { .. } => Some("approximated: the revolution's NURBS net"),
    }
}

/// Whether the pin's conversion gives this curve its exact NURBS form.
const fn curve_exact(c: &Curve) -> bool {
    matches!(
        c,
        Curve::Line { .. }
            | Curve::Circle { .. }
            | Curve::Ellipse { .. }
            | Curve::Spline { .. }
            | Curve::RationalSpline { .. }
    )
}

/// `body` converted in place by the pin's `turn_to_nurbs` and what it did ([`Converted`]),
/// from its record before and after.
fn to_nurbs(body: &Body, node: usize) -> Result<Converted, String> {
    let name = |e: &ops::Error| variant_name(&format!("{e:?}"));
    let (before, _) = body.to_record().map_err(|e| name(&e))?;
    ops::session::with_body("SmApiTurnToNurbs", body, |k, b| {
        solidcore::topology::api_files::turn_to_nurbs(k, Some(b))
    })
    .map_err(|e| name(&e))?;
    let (after, _) = body.to_record().map_err(|e| name(&e))?;
    let mut c = Converted {
        node,
        faces: after.faces.len(),
        edges: after.edges.len(),
        ..Converted::default()
    };
    for (f, face) in after.faces.iter().enumerate() {
        let was = before.faces.get(f).map(|b| &b.surface);
        if surface_kind(&face.surface) != "nurbs" {
            c.inexact
                .push((f.to_string(), "left in its own form".to_string()));
        } else if let Some(why) = was.and_then(face_form) {
            c.inexact.push((f.to_string(), why.to_string()));
        } else if was.is_some_and(|s| surface_kind(s) == "nurbs") {
            c.already += 1;
        } else {
            c.exact += 1;
        }
    }
    c.curves_left = before
        .edges
        .iter()
        .filter(|e| !curve_exact(&e.curve))
        .count();
    Ok(c)
}

type Built = Vec<Option<Result<Body, NotMade>>>;

/// Node `i` built; with the NURBS switch on and `i` the final operation, its inputs (copies)
/// converted first and the conversion written to `conversion` (a failed one: the node is not
/// made, `lab_nurbs_unconverted`).
fn build(
    case: &Case,
    i: usize,
    built: &Built,
    conversion: &mut Option<Conversion>,
) -> Result<Body, NotMade> {
    let convert = case.nurbs() && case.final_operation().is_some_and(|(n, _)| n == i);
    if convert {
        *conversion = Some(Conversion {
            node: i,
            ..Conversion::default()
        });
    }
    // each use takes a copy, so a shape used twice is the same shape both times
    let mut get = |j: usize| -> Result<Body, NotMade> {
        let b = match built.get(j) {
            Some(Some(Ok(b))) => b.copy().map_err(|e| pin_error(i, &e))?,
            Some(Some(Err(e))) => return Err(e.clone()),
            _ => return Err(lab_refusal(i, "lab_operand_unbuilt")),
        };
        if convert {
            let Some(c) = conversion.as_mut() else {
                return Err(lab_refusal(i, "lab_nurbs_unconverted"));
            };
            match to_nurbs(&b, j) {
                // one report per input, however many times it is used
                Ok(r) if !c.inputs.iter().any(|x| x.node == j) => c.inputs.push(r),
                Ok(_) => {}
                Err(e) => {
                    c.error = Some(format!("node {j}: {e}"));
                    return Err(lab_refusal(i, "lab_nurbs_unconverted"));
                }
            }
        }
        Ok(b)
    };
    match case.nodes.get(i) {
        Some(Node::Cylinder { at, radius, height }) => {
            primitive(i, at, || make_cylinder([0.0; 3], *radius, *height))
        }
        Some(Node::Sphere { at, radius }) => primitive(i, at, || make_sphere([0.0; 3], *radius)),
        Some(Node::Block { at, size }) => primitive(i, at, || make_box([0.0; 3], *size)),
        Some(Node::Boolean { op, a, b }) => {
            let (a, b) = (get(*a)?, get(*b)?);
            let op = match op {
                Op::Union => BooleanOp::Union,
                Op::Subtract => BooleanOp::Subtract,
                Op::Intersect => BooleanOp::Intersect,
            };
            ops::boolean::boolean(a, b, op)
                .map_err(|e| pin_error(i, &e))?
                .ok_or_else(|| pin_error(i, &ops::Error::Empty))
        }
        Some(Node::Blend {
            body,
            from,
            kind,
            size,
        }) => {
            if let Edges::Between(a, b) = from
                && !case.primitives(*a).is_disjoint(&case.primitives(*b))
            {
                return Err(lab_refusal(i, "lab_between_overlaps"));
            }
            let m = get(*body)?;
            let (record, order) = m.to_record().map_err(|e| pin_error(i, &e))?;
            let edges = match *from {
                Edges::Between(a, b) => joint(
                    &m,
                    &record,
                    &order,
                    &case.primitives(a),
                    &case.primitives(b),
                ),
                Edges::InPlane { of, point, normal } => {
                    in_plane(&m, &record, &order, &case.primitives(of), point, normal)
                }
            }
            .map_err(|e| pin_error(i, &e))?;
            if edges.is_empty() {
                return Err(lab_refusal(i, "lab_no_edges"));
            }
            let kind = match kind {
                BlendKind::Round => Blend::Round,
                BlendKind::Chamfer => Blend::Chamfer,
            };
            let pairs = blended_pairs(&m, &record, &order, &edges).map_err(|e| pin_error(i, &e))?;
            ops::blend_ordered(
                &m,
                &order,
                kind,
                &edges,
                &[*size],
                &[],
                Corners::Filled,
                BlendOptions::default(),
            )
            .map_err(|e| pin_error(i, &e))?;
            joined_origins(&m, &pairs).map_err(|e| pin_error(i, &e))?;
            Ok(m)
        }
        None => Err(lab_refusal(i, "lab_no_node")),
    }
}

/// For each record face, the faces next to it across its edges.
fn neighbours(record: &Record) -> Vec<BTreeSet<usize>> {
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    let mut out = vec![BTreeSet::new(); record.faces.len()];
    for faces in &faces_of {
        for &a in faces {
            for &b in faces {
                if a != b
                    && let Some(n) = out.get_mut(a)
                {
                    n.insert(b);
                }
            }
        }
    }
    out
}

/// The origins of the two faces of each of the record edges `edges` of `body` (`record` and
/// `order` its record now), where both carry some: what a blend of those edges joins.
fn blended_pairs(
    body: &Body,
    record: &Record,
    order: &Order,
    edges: &[usize],
) -> ops::Result<Vec<(Origins, Origins)>> {
    let carried = body.carried::<Origins>(order)?;
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    let of = |f: usize| carried.faces.get(f).and_then(Option::as_ref).cloned();
    Ok(edges
        .iter()
        .filter_map(|&e| match faces_of.get(e).map(Vec::as_slice) {
            Some(&[a, b]) => Some((of(a)?, of(b)?)),
            _ => None,
        })
        .collect())
}

/// The origins of the faces a blend made on `body` (PF5977), by the rule scx's side applies
/// (`scx_lab::run`'s `joined_origins`): a face carrying no origin takes, for each blended edge
/// (`pairs`, from [`blended_pairs`] before the blend), the origins of that edge's two faces
/// where it lies next to a face carrying each, else those of each pair one of whose faces it
/// lies next to.
fn joined_origins(body: &Body, pairs: &[(Origins, Origins)]) -> ops::Result<()> {
    let (record, order) = body.to_record()?;
    let carried = body.carried::<Origins>(&order)?;
    let next = neighbours(&record);
    let of = |f: usize| carried.faces.get(f).and_then(Option::as_ref);
    let mut made = Vec::new();
    for f in 0..record.faces.len() {
        if of(f).is_some_and(|o| !o.0.is_empty()) {
            continue;
        }
        let near: Vec<&Origins> = next
            .get(f)
            .into_iter()
            .flatten()
            .filter_map(|&n| of(n))
            .collect();
        let both = pairs
            .iter()
            .any(|(a, b)| near.contains(&a) && near.contains(&b));
        let mut joined = BTreeSet::new();
        for (a, b) in pairs {
            let (na, nb) = (near.contains(&a), near.contains(&b));
            if (na && nb) || (!both && (na || nb)) {
                joined.extend(a.0.iter().copied());
                joined.extend(b.0.iter().copied());
            }
        }
        if !joined.is_empty() {
            made.push((Carrier::Face(f), Origins(joined)));
        }
    }
    if made.is_empty() {
        return Ok(());
    }
    body.attach(&order, made)
}

/// The nodes the pin must build: the shown one and every expectation's, with their operands.
fn needed(case: &Case) -> BTreeSet<usize> {
    let mut todo: Vec<usize> = case
        .expects
        .iter()
        .map(|e| e.node)
        .chain(case.shown())
        .collect();
    let mut need = BTreeSet::new();
    while let Some(n) = todo.pop() {
        if !need.insert(n) {
            continue;
        }
        match case.nodes.get(n) {
            Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
            Some(Node::Blend { body, .. }) => todo.push(*body),
            _ => {}
        }
    }
    need
}

/// A record face's surface kind, as the lab names scx's ([`scx_lab::run::surface_kind`]): a
/// ball patch is a sphere's piece, a spline a NURBS, a placed revolution, blend or sweep a
/// procedural surface.
#[must_use]
pub fn surface_kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane { .. } | Surface::PlaneThrough { .. } => "plane",
        Surface::Cylinder { .. } => "cylinder",
        Surface::Cone { .. } => "cone",
        Surface::Sphere { .. } | Surface::BallPatch { .. } => "sphere",
        Surface::Torus { .. } => "torus",
        Surface::Spline { .. } | Surface::RationalSpline { .. } => "nurbs",
        Surface::PlacedRevolution { .. } | Surface::Blend { .. } | Surface::Sweep { .. } => {
            "procedural"
        }
    }
}

/// The pin's body read into scx: its record as the `SCBREP05` file the pin writes, read by
/// scx's reader and opened exactly.
fn read(record: Record) -> (Read, Option<OpenedIds>) {
    let saved = Saved {
        solid: record,
        metadata: solidcore_record::brep::envelope::Metadata {
            version: solidcore_record::brep::envelope::VERSION,
            color: None,
            paint: None,
            boundaries: None,
            face_sources: None,
            history: None,
            preserve_boundaries: false,
        },
        runtime: Runtime {
            size: 0.0,
            coarse_missing: None,
        },
    };
    let bytes = match encode(&saved) {
        Ok(b) => b,
        Err(e) => {
            return (
                Read::Refused(format!("pin_encode_{}", variant_name(&format!("{e:?}")))),
                None,
            );
        }
    };
    let file = match scx_import_sc::read(&bytes, &scx_import_sc::Limits::default()) {
        Ok(f) => f,
        Err(e) => {
            return (
                Read::Refused(format!("scx_read_{}", variant_name(&format!("{e:?}")))),
                None,
            );
        }
    };
    let doc = scx_brep::Document::default();
    match scx_import_sc::open(
        &file.solid,
        scx_import_sc::Trust::Exact,
        &mut PlainCx::new().cx(&doc),
    ) {
        Ok(o) => {
            let ids = OpenedIds::of(&o.index, &o.body);
            (Read::Opened(o.body), Some(ids))
        }
        Err(e) => (
            Read::Refused(format!(
                "scx_open_{}",
                variant_name(&format!("{:?}", e.cause))
            )),
            None,
        ),
    }
}

/// Builds `case` on the pin and reports on its shown shape, its parts timed by `clock`
/// (seconds from any origin; time never reaches the report).
#[must_use]
pub fn run(case: &Case, clock: &dyn Fn() -> f64) -> PinRun {
    run_asked(case, Asks::NONE, clock)
}

/// [`run`], with what the solidcore view asks besides ([`Asks::pin_mesh`]: the pin's display
/// mesh and its faces' kinds and areas).
#[must_use]
pub fn run_asked(case: &Case, asks: Asks, clock: &dyn Fn() -> f64) -> PinRun {
    let start = clock();
    fixes();
    let need = needed(case);
    let mut built: Built = Vec::new();
    let mut nurbs = None;
    for i in 0..case.nodes.len() {
        let r = need
            .contains(&i)
            .then(|| build(case, i, &built, &mut nurbs));
        built.push(r);
    }
    let mut out = PinRun {
        outcome: Outcome {
            rank: 4,
            name: "valid".to_string(),
        },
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
        validity: None,
        check_error: None,
        volume: None,
        area: None,
        counts: None,
        surfaces: BTreeMap::new(),
        tolerance: None,
        read: None,
        opened_ids: None,
        lines: Vec::new(),
        faces: Vec::new(),
        mesh: None,
        timing: PinTiming {
            build: clock() - start,
            ..PinTiming::default()
        },
        nurbs,
    };
    if let Some(n) = &out.not_made {
        out.outcome = Outcome {
            rank: 0,
            name: n.name.clone(),
        };
        return out;
    }
    let Some(Some(Ok(body))) = case.shown().and_then(|s| built.get(s)) else {
        return out;
    };
    let at = clock();
    let mut report = String::new();
    match body.check(CheckLevel::All) {
        Ok(r) => {
            out.validity = Some(Validity {
                failures: r.failures,
                tests: r.failed_tests(),
            });
            report = r.text;
        }
        Err(e) => out.check_error = Some(variant_name(&format!("{e:?}"))),
    }
    out.timing.check = clock() - at;
    let at = clock();
    out.volume = Some(
        body.volume(VOLUME_ACCURACY)
            .map_err(|e| variant_name(&format!("{e:?}"))),
    );
    out.area = Some(
        body.area(VOLUME_ACCURACY)
            .map_err(|e| variant_name(&format!("{e:?}"))),
    );
    out.counts = body.counts().ok();
    out.tolerance = body.tolerance().ok();
    out.timing.measure = clock() - at;
    let at = clock();
    match body.to_record() {
        Ok((record, order)) => {
            for f in &record.faces {
                *out.surfaces
                    .entry(surface_kind(&f.surface).to_string())
                    .or_default() += 1;
            }
            // the check names an edge by the kernel's index; the record's order maps it
            out.lines = pin_lines(&report, |k| {
                order.edges.iter().position(|e| e.index() as usize == k)
            });
            if asks.pin_mesh {
                let at = clock();
                out.faces = record
                    .faces
                    .iter()
                    .enumerate()
                    .map(|(i, f)| PinFace {
                        kind: surface_kind(&f.surface),
                        area: body
                            .face_area(&order, i, VOLUME_ACCURACY)
                            .map_err(|e| variant_name(&format!("{e:?}"))),
                    })
                    .collect();
                out.mesh = Some(pin_mesh(&record));
                out.timing.mesh = clock() - at;
            }
            let (r, ids) = read(record);
            out.read = Some(r);
            out.opened_ids = ids;
            // the record's time is all but the pin's mesh (timed on its own)
            out.timing.record = clock() - at - out.timing.mesh;
        }
        Err(e) => {
            out.read = Some(Read::Refused(format!(
                "pin_record_{}",
                variant_name(&format!("{e:?}"))
            )));
            out.timing.record = clock() - at;
        }
    }
    if out.validity.as_ref().is_none_or(|v| v.failures > 0) {
        out.outcome = Outcome {
            rank: 1,
            name: "invalid".to_string(),
        };
    }
    out
}
