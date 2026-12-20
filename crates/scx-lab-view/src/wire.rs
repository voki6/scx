// Written for solidcorex. Apache-2.0.
//! The messages between the page and its check worker (the browser's Web Worker runs the
//! check off the page's thread, D77): a check asked, and the report it gave. Lines of
//! tab-separated fields, a tab, newline, carriage return or backslash in a field escaped;
//! numbers as their bits, so a report reads back exactly as it was written. A check that could
//! not run says so ([`failed_text`]), so the page never waits on it.

use std::fmt::Write as _;

use scx_brep::{EdgeId, Entity, FaceId, RegionId, ShellId, VertexId};
use scx_lab::nurbs::{Conversion, Converted};
use scx_lab::run::{ModeReport, NotMade, Outcome, Scope};
use scx_lab::{Mode, Point, Value};

use crate::scene::{EdgeInfo, FaceInfo, Scene, VertexInfo, VertexMark};

/// A check asked of the worker: the request's number, the scope, the case (by its index in
/// [`crate::CASES`]), the mode and the point.
#[derive(Debug, Clone, PartialEq)]
pub struct Ask {
    /// The request's number.
    pub seq: u64,
    /// The check's scope: [`Scope::Feature`] after each edit, [`Scope::Full`] on the button.
    pub scope: Scope,
    /// The case's index in [`crate::CASES`].
    pub case: usize,
    /// The proof mode.
    pub mode: Mode,
    /// The parameters' values.
    pub point: Point,
    /// The script to run in place of the bundled case's: an edited one (row PF5766).
    pub source: Option<String>,
}

/// What the worker says once it listens: a message posted to it before that is lost (its
/// program is still loading).
pub const READY: &str = "ready";

/// The scope's name on the wire and in the viewer.
pub fn scope_name(scope: Scope) -> &'static str {
    match scope {
        Scope::Full => "full",
        _ => "feature",
    }
}

fn scope_named(name: &str) -> Option<Scope> {
    match name {
        "full" => Some(Scope::Full),
        "feature" => Some(Scope::Feature),
        _ => None,
    }
}

fn esc(s: &str) -> String {
    s.replace('\\', "\\\\")
        .replace('\t', "\\t")
        .replace('\n', "\\n")
        .replace('\r', "\\r")
}

fn unesc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c == '\\' {
            match chars.next() {
                Some('t') => out.push('\t'),
                Some('n') => out.push('\n'),
                Some('r') => out.push('\r'),
                Some(o) => out.push(o),
                None => {}
            }
        } else {
            out.push(c);
        }
    }
    out
}

fn num(x: f64) -> String {
    format!("{:x}", x.to_bits())
}

fn num_of(s: &str) -> Option<f64> {
    u64::from_str_radix(s, 16).ok().map(f64::from_bits)
}

/// The ask as a message.
pub fn ask_text(a: &Ask) -> String {
    tagged("ask", a)
}

/// The ask as a build message: the shown body built and meshed ([`crate::job::show`]), its
/// scope unused.
pub fn build_text(a: &Ask) -> String {
    tagged("build", a)
}

fn tagged(tag: &str, a: &Ask) -> String {
    let mut s = format!(
        "{tag}\t{}\t{}\t{}\t{}\n",
        a.seq,
        scope_name(a.scope),
        a.case,
        a.mode.name()
    );
    for (k, v) in &a.point {
        match v {
            Value::Num(x) => _ = writeln!(s, "n\t{}\t{}", esc(k), num(*x)),
            Value::Text(t) => _ = writeln!(s, "t\t{}\t{}", esc(k), esc(t)),
        }
    }
    if let Some(src) = &a.source {
        _ = writeln!(s, "s\t{}", esc(src));
    }
    s
}

/// The ask a message carries.
pub fn ask_of(text: &str) -> Option<Ask> {
    ask_tagged("ask", text)
}

/// The build ask a message carries.
pub fn build_of(text: &str) -> Option<Ask> {
    ask_tagged("build", text)
}

fn ask_tagged(want: &str, text: &str) -> Option<Ask> {
    let mut lines = text.split_terminator('\n');
    let head: Vec<&str> = lines.next()?.split('\t').collect();
    let [tag, seq, scope, case, mode] = head.as_slice() else {
        return None;
    };
    (*tag == want).then_some(())?;
    let mut point = Point::new();
    let mut source = None;
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        match f.as_slice() {
            ["n", k, x] => _ = point.insert(unesc(k), Value::Num(num_of(x)?)),
            ["t", k, t] => _ = point.insert(unesc(k), Value::Text(unesc(t))),
            ["s", t] if source.is_none() => source = Some(unesc(t)),
            _ => return None,
        }
    }
    Some(Ask {
        seq: seq.parse().ok()?,
        scope: scope_named(scope)?,
        case: case.parse().ok()?,
        mode: Mode::named(mode)?,
        point,
        source,
    })
}

/// A report as a message, for the request `seq` checked at `scope`.
pub fn report_text(seq: u64, scope: Scope, r: &ModeReport) -> String {
    let mut s = format!("report\t{seq}\t{}\t{}\n", scope_name(scope), r.mode.name());
    _ = writeln!(s, "outcome\t{}\t{}", r.outcome.rank, esc(&r.outcome.name));
    if let Some(n) = &r.not_made {
        _ = writeln!(
            s,
            "not_made\t{}\t{}\t{}\t{}",
            n.node,
            esc(&n.kind),
            esc(&n.name),
            entities_text(&n.entities)
        );
    }
    _ = writeln!(s, "undecided\t{}\nwork\t{}", r.undecided, r.work);
    if let Some((v, e)) = r.volume {
        _ = writeln!(s, "volume\t{}\t{}", num(v), num(e));
    }
    if let Some((a, e)) = r.area {
        _ = writeln!(s, "area\t{}\t{}", num(a), num(e));
    }
    if let Some([f, e, v]) = r.counts {
        _ = writeln!(s, "counts\t{f}\t{e}\t{v}");
    }
    for (k, n) in &r.surfaces {
        _ = writeln!(s, "surface\t{}\t{n}", esc(k));
    }
    for (tag, list) in [
        ("finding", &r.findings),
        ("owed", &r.owed),
        ("warning", &r.warnings),
        ("unmet", &r.unmet),
    ] {
        for x in list {
            _ = writeln!(s, "{tag}\t{}", esc(x));
        }
    }
    // the NURBS switch's conversion (PF5895): its node and error, then each input and its
    // faces not converted exactly
    if let Some(c) = &r.nurbs {
        let error = c
            .error
            .as_deref()
            .map_or_else(|| "-".to_string(), |e| format!("+{}", esc(e)));
        _ = writeln!(s, "nurbs\t{}\t{error}", c.node);
        for i in &c.inputs {
            _ = writeln!(
                s,
                "nurbs_input\t{}\t{}\t{}\t{}\t{}\t{}",
                i.node, i.faces, i.exact, i.already, i.edges, i.curves_left
            );
            for (f, why) in &i.inexact {
                _ = writeln!(s, "nurbs_inexact\t{}\t{}", esc(f), esc(why));
            }
        }
    }
    s
}

/// The request number, scope and report a message carries.
pub fn report_of(text: &str) -> Option<(u64, Scope, ModeReport)> {
    let mut lines = text.split_terminator('\n');
    let head: Vec<&str> = lines.next()?.split('\t').collect();
    let [tag, seq, scope, mode] = head.as_slice() else {
        return None;
    };
    (*tag == "report").then_some(())?;
    let mut r = ModeReport {
        mode: Mode::named(mode)?,
        outcome: Outcome {
            rank: 0,
            name: String::new(),
        },
        not_made: None,
        findings: Vec::new(),
        undecided: 0,
        volume: None,
        area: None,
        counts: None,
        surfaces: std::collections::BTreeMap::new(),
        owed: Vec::new(),
        warnings: Vec::new(),
        unmet: Vec::new(),
        work: 0,
        nurbs: None,
    };
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        match f.as_slice() {
            ["outcome", rank, name] => {
                r.outcome = Outcome {
                    rank: rank.parse().ok()?,
                    name: unesc(name),
                };
            }
            ["not_made", node, kind, name, entities] => {
                r.not_made = Some(NotMade {
                    node: node.parse().ok()?,
                    kind: unesc(kind),
                    name: unesc(name),
                    entities: entities_of(entities)?,
                });
            }
            ["undecided", n] => r.undecided = n.parse().ok()?,
            ["work", n] => r.work = n.parse().ok()?,
            ["volume", v, e] => r.volume = Some((num_of(v)?, num_of(e)?)),
            ["area", a, e] => r.area = Some((num_of(a)?, num_of(e)?)),
            ["counts", f, e, v] => {
                r.counts = Some([f.parse().ok()?, e.parse().ok()?, v.parse().ok()?]);
            }
            ["surface", k, n] => {
                r.surfaces.insert(unesc(k), n.parse().ok()?);
            }
            ["finding", x] => r.findings.push(unesc(x)),
            ["owed", x] => r.owed.push(unesc(x)),
            ["warning", x] => r.warnings.push(unesc(x)),
            ["unmet", x] => r.unmet.push(unesc(x)),
            ["nurbs", node, error] => {
                r.nurbs = Some(Conversion {
                    node: node.parse().ok()?,
                    inputs: Vec::new(),
                    error: error.strip_prefix('+').map(unesc),
                });
            }
            [
                "nurbs_input",
                node,
                faces,
                exact,
                already,
                edges,
                curves_left,
            ] => {
                r.nurbs.as_mut()?.inputs.push(Converted {
                    node: node.parse().ok()?,
                    faces: faces.parse().ok()?,
                    exact: exact.parse().ok()?,
                    already: already.parse().ok()?,
                    inexact: Vec::new(),
                    edges: edges.parse().ok()?,
                    curves_left: curves_left.parse().ok()?,
                });
            }
            ["nurbs_inexact", face, why] => {
                r.nurbs
                    .as_mut()?
                    .inputs
                    .last_mut()?
                    .inexact
                    .push((unesc(face), unesc(why)));
            }
            _ => return None,
        }
    }
    Some((seq.parse().ok()?, scope_named(scope)?, r))
}

/// The kinds a scene names (faces' surfaces, edges' curves), so one read back is the same
/// `&'static str`; any other reads as `other`.
const SCENE_KINDS: [&str; 15] = [
    "plane",
    "cylinder",
    "cone",
    "sphere",
    "torus",
    "nurbs",
    "procedural",
    "line",
    "circle",
    "ellipse",
    "parabola",
    "hyperbola",
    "collapsed",
    "other",
    "",
];

fn kind_of(s: &str) -> &'static str {
    SCENE_KINDS
        .iter()
        .find(|k| **k == s)
        .copied()
        .unwrap_or("other")
}

/// The details' lines, written joined by newlines and escaped (none: empty).
fn lines_of(s: &str) -> Vec<String> {
    let s = unesc(s);
    if s.is_empty() {
        Vec::new()
    } else {
        s.split('\n').map(str::to_string).collect()
    }
}

fn nums(xs: impl IntoIterator<Item = f64>) -> String {
    xs.into_iter().map(num).collect::<Vec<_>>().join(" ")
}

fn nums_of(s: &str) -> Option<Vec<f64>> {
    s.split_terminator(' ').map(num_of).collect()
}

fn ints<T: ToString>(xs: impl IntoIterator<Item = T>) -> String {
    xs.into_iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(" ")
}

fn ints_of<T: std::str::FromStr>(s: &str) -> Option<Vec<T>> {
    s.split_terminator(' ').map(|x| x.parse().ok()).collect()
}

fn triples<T: Copy>(v: &[T]) -> Option<Vec<[T; 3]>> {
    v.len()
        .is_multiple_of(3)
        .then(|| v.as_chunks::<3>().0.to_vec())
}

/// An error's named entities as text: `node:id` pairs (`2:e5`) joined by spaces.
fn entities_text(v: &[(usize, Entity)]) -> String {
    v.iter()
        .map(|(n, x)| format!("{n}:{x}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// [`entities_text`] read back.
fn entities_of(s: &str) -> Option<Vec<(usize, Entity)>> {
    s.split(' ')
        .filter(|w| !w.is_empty())
        .map(|w| {
            let (n, x) = w.split_once(':')?;
            let raw: u32 = x.get(1..)?.parse().ok()?;
            let e = match x.get(..1)? {
                "r" => Entity::Region(RegionId::from_raw(raw)),
                "s" => Entity::Shell(ShellId::from_raw(raw)),
                "f" => Entity::Face(FaceId::from_raw(raw)),
                "e" => Entity::Edge(EdgeId::from_raw(raw)),
                "v" => Entity::Vertex(VertexId::from_raw(raw)),
                _ => return None,
            };
            Some((n.parse().ok()?, e))
        })
        .collect()
}

fn rgb(t: Option<[u8; 3]>) -> String {
    t.map_or_else(|| "-".to_string(), |[r, g, b]| format!("{r} {g} {b}"))
}

/// A tint read back; `-` (and anything not three bytes) is none.
fn rgb_of(s: &str) -> Option<[u8; 3]> {
    let v: Vec<u8> = ints_of(s)?;
    <[u8; 3]>::try_from(v.as_slice()).ok()
}

/// The build's result as a message (the build worker's answer): the request's number, why
/// the shown shape was not made and what is drawn instead, and the scene or why there is
/// none. The case itself is not sent: the page loaded it before asking.
pub fn shown_text(
    seq: u64,
    scene: &Result<Scene, String>,
    failed: Option<&(String, String)>,
) -> String {
    let mut s = format!("shown\t{seq}\n");
    if let Some((why, what)) = failed {
        _ = writeln!(s, "failed\t{}\t{}", esc(why), esc(what));
    }
    match scene {
        Err(e) => _ = writeln!(s, "noscene\t{}", esc(e)),
        Ok(sc) => {
            _ = writeln!(s, "scene\t{}\t{}", nums(sc.centre), num(sc.radius));
            _ = writeln!(s, "pos\t{}", nums(sc.positions.iter().flatten().copied()));
            _ = writeln!(s, "tri\t{}", ints(sc.triangles.iter().flatten()));
            _ = writeln!(
                s,
                "nrm\t{}",
                nums(sc.normals.iter().flatten().flatten().copied())
            );
            _ = writeln!(s, "fof\t{}", ints(&sc.face_of));
            // PF5922: per corner u v kmax kmin, per face the iso lines' origin and step
            _ = writeln!(
                s,
                "bend\t{}",
                nums(
                    sc.bend
                        .corners
                        .iter()
                        .flatten()
                        .flat_map(|c| [c.uv[0], c.uv[1], c.k[0], c.k[1]])
                )
            );
            _ = writeln!(
                s,
                "iso\t{}",
                nums(sc.bend.iso.iter().flatten().flatten().copied())
            );
            for f in &sc.faces {
                _ = writeln!(
                    s,
                    "face\t{}\t{}\t{}\t{}\t{}",
                    esc(&f.id),
                    f.kind,
                    rgb(f.tint),
                    u8::from(f.named),
                    esc(&f.about.join("\n"))
                );
            }
            for e in &sc.edges {
                _ = writeln!(
                    s,
                    "edge\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    esc(&e.id),
                    e.kind,
                    u8::from(e.target),
                    u8::from(e.differs),
                    u8::from(e.named),
                    nums(e.points.iter().flatten().copied()),
                    esc(&e.about.join("\n"))
                );
            }
            for u in &sc.unmeshed {
                _ = writeln!(s, "unmeshed\t{}", esc(u));
            }
            for v in &sc.vertices {
                _ = writeln!(s, "vertex\t{}\t{}", esc(&v.id), nums(v.at));
            }
            for v in &sc.verts {
                _ = writeln!(
                    s,
                    "vert\t{}\t{}\t{}",
                    esc(&v.id),
                    nums(v.at),
                    esc(&v.about.join("\n"))
                );
            }
        }
    }
    s
}

/// What a build message carries: the request's number, the scene or why there is none, and
/// the failure shown instead.
pub type ShownWire = (u64, Result<Scene, String>, Option<(String, String)>);

/// Reads [`shown_text`]'s message.
pub fn shown_of(text: &str) -> Option<ShownWire> {
    let mut lines = text.split_terminator('\n');
    let head: Vec<&str> = lines.next()?.split('\t').collect();
    let ["shown", seq] = head.as_slice() else {
        return None;
    };
    let mut failed = None;
    let mut scene: Option<Result<Scene, String>> = None;
    let mut sc = Scene::default();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        match f.as_slice() {
            ["failed", why, what] => failed = Some((unesc(why), unesc(what))),
            ["noscene", e] => scene = Some(Err(unesc(e))),
            ["scene", centre, radius] => {
                sc.centre = <[f64; 3]>::try_from(nums_of(centre)?.as_slice()).ok()?;
                sc.radius = num_of(radius)?;
                scene = Some(Ok(Scene::default()));
            }
            ["pos", v] => sc.positions = triples(&nums_of(v)?)?,
            ["tri", v] => sc.triangles = triples(&ints_of(v)?)?,
            ["nrm", v] => {
                let n = triples(&nums_of(v)?)?;
                sc.normals = triples(&n)?;
            }
            ["fof", v] => sc.face_of = ints_of(v)?,
            ["bend", v] => {
                let n = nums_of(v)?;
                if !n.len().is_multiple_of(12) {
                    return None;
                }
                sc.bend.corners = n
                    .as_chunks::<12>()
                    .0
                    .iter()
                    .map(|&[u0, v0, a0, b0, u1, v1, a1, b1, u2, v2, a2, b2]| {
                        let c = |uv, k| crate::display::Corner { uv, k };
                        [
                            c([u0, v0], [a0, b0]),
                            c([u1, v1], [a1, b1]),
                            c([u2, v2], [a2, b2]),
                        ]
                    })
                    .collect();
            }
            ["iso", v] => {
                let n = nums_of(v)?;
                if !n.len().is_multiple_of(4) {
                    return None;
                }
                sc.bend.iso = n
                    .as_chunks::<4>()
                    .0
                    .iter()
                    .map(|t| [[t[0], t[1]], [t[2], t[3]]])
                    .collect();
            }
            ["face", id, kind, tint, named, about] => sc.faces.push(FaceInfo {
                id: unesc(id),
                kind: kind_of(kind),
                tint: rgb_of(tint),
                named: *named == "1",
                about: lines_of(about),
            }),
            ["edge", id, kind, target, differs, named, points, about] => {
                sc.edges.push(EdgeInfo {
                    id: unesc(id),
                    kind: kind_of(kind),
                    points: triples(&nums_of(points)?)?,
                    target: *target == "1",
                    differs: *differs == "1",
                    unresolved: false,
                    named: *named == "1",
                    about: lines_of(about),
                });
            }
            ["vert", id, at, about] => sc.verts.push(VertexInfo {
                id: unesc(id),
                at: <[f64; 3]>::try_from(nums_of(at)?.as_slice()).ok()?,
                about: lines_of(about),
            }),
            ["unmeshed", u] => sc.unmeshed.push(unesc(u)),
            ["vertex", id, at] => sc.vertices.push(VertexMark {
                id: unesc(id),
                at: <[f64; 3]>::try_from(nums_of(at)?.as_slice()).ok()?,
            }),
            _ => return None,
        }
    }
    let scene = match scene? {
        Ok(_) => Ok(sc),
        Err(e) => Err(e),
    };
    Some((seq.parse().ok()?, scene, failed))
}

/// A check the worker could not run (its ask unreadable, or the case refused): the request's
/// number where the ask said it, and why.
pub fn failed_text(seq: Option<u64>, why: &str) -> String {
    format!(
        "failed\t{}\t{}\n",
        seq.map_or_else(String::new, |n| n.to_string()),
        esc(why)
    )
}

/// The request number (where known) and the reason a failure message carries.
pub fn failed_of(text: &str) -> Option<(Option<u64>, String)> {
    let head = text.split_terminator('\n').next()?;
    let f: Vec<&str> = head.split('\t').collect();
    match f.as_slice() {
        ["failed", seq, why] => Some((seq.parse().ok(), unesc(why))),
        _ => None,
    }
}

/// The ask as a comparison message (PF5889): the case at the point built on scx and on the
/// pinned solidcore in the worker ([`crate::pin::local_line`]), its scope unused (the
/// comparison checks scx's side at Feature, as [`crate::pin::arguments`] asks).
pub fn pin_text(a: &Ask) -> String {
    tagged("pin", a)
}

/// The comparison ask a message carries.
pub fn pin_of(text: &str) -> Option<Ask> {
    ask_tagged("pin", text)
}

/// A comparison's answer as a message: the ask's number, then scx-lab-pin's JSON line as it
/// is and its timing line (a JSON line holds no raw newline).
pub fn compared_text(seq: u64, line: &str, timing: &str) -> String {
    format!(
        "compared\t{seq}\n{}\n{}\n",
        line.trim_end(),
        timing.trim_end()
    )
}

/// The ask's number, the comparison's JSON line and its timing line a comparison message
/// carries.
pub fn compared_of(text: &str) -> Option<(u64, &str, &str)> {
    let mut lines = text.split_terminator('\n');
    let seq = lines.next()?.strip_prefix("compared\t")?.parse().ok()?;
    let line = lines.next()?;
    Some((seq, line, lines.next().unwrap_or("")))
}

/// A worker's answer with the seconds its work took, measured where it ran (the worker's
/// own clock, [`crate::clock`]): shown in the details panel, never part of the answer.
pub fn timed_text(took: f64, answer: &str) -> String {
    format!("took\t{}\n{answer}", num(took))
}

/// The seconds an answer says its work took (where it says) and the answer itself.
pub fn untimed(text: &str) -> (Option<f64>, &str) {
    text.split_once('\n')
        .and_then(|(head, rest)| Some((num_of(head.strip_prefix("took\t")?)?, rest)))
        .map_or((None, text), |(t, rest)| (Some(t), rest))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_ask_and_a_report_read_back_as_written() {
        let mut point = Point::new();
        point.insert("fillet".into(), Value::Num(0.1 + 0.2));
        point.insert("cross\tx".into(), Value::Text("corner\\n".into()));
        // a carriage return at a field's end survives (t2 1218zzFB: lines() ate it)
        point.insert("cr".into(), Value::Text("a\r".into()));
        let a = Ask {
            seq: 7,
            scope: Scope::Feature,
            case: 1,
            mode: Mode::Prove,
            point,
            source: None,
        };
        assert_eq!(ask_of(&ask_text(&a)), Some(a.clone()));
        // an edited script, its tabs, backslashes and line ends kept (row PF5766)
        let edited = Ask {
            source: Some("describe(\"x\", \"a\\tb\");\r\n\tshow(1);\n".into()),
            ..a
        };
        assert_eq!(build_of(&build_text(&edited)), Some(edited));
        let mut surfaces = std::collections::BTreeMap::new();
        surfaces.insert("sphere".to_string(), 1);
        let r = ModeReport {
            mode: Mode::Sample,
            outcome: Outcome {
                rank: 0,
                name: "blend_trim".into(),
            },
            not_made: Some(NotMade {
                node: 3,
                kind: "defect".into(),
                name: "blend_trim".into(),
                entities: vec![
                    (2, Entity::Edge(EdgeId::from_raw(5))),
                    (0, Entity::Vertex(VertexId::from_raw(11))),
                    (1, Entity::Face(FaceId::from_raw(0))),
                ],
            }),
            findings: vec!["gap".into(), "a\nb".into(), "c\r".into()],
            undecided: 2,
            volume: Some((1.0 / 3.0, 1e-12)),
            area: Some((0.1 + 0.2, 1e-13)),
            counts: Some([6, 14, 9]),
            surfaces,
            owed: vec!["cross_pairs".into()],
            warnings: Vec::new(),
            unmet: vec!["3: 5 faces, expected 6".into()],
            work: 7066,
            nurbs: Some(Conversion {
                node: 3,
                inputs: vec![Converted {
                    node: 2,
                    faces: 7,
                    exact: 5,
                    already: 1,
                    inexact: vec![("4".into(), "kept: a\tsweep".into())],
                    edges: 15,
                    curves_left: 15,
                }],
                error: Some("-node 2: x".into()),
            }),
        };
        let back = report_of(&report_text(9, Scope::Full, &r));
        assert_eq!(back, Some((9, Scope::Full, r)));
        assert_eq!(
            failed_of(&failed_text(Some(4), "case_refused\tline 2\r")),
            Some((Some(4), "case_refused\tline 2\r".to_string()))
        );
        assert_eq!(
            failed_of(&failed_text(None, "unreadable")),
            Some((None, "unreadable".to_string()))
        );
        assert_eq!(report_of(&failed_text(Some(4), "x")), None);
    }
}
