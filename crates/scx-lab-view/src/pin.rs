// Written for solidcorex. Apache-2.0.
//! The solidcore side (PF5719, Brett: the pin's result beside scx's): the case at the same
//! point and mode built on the pinned solidcore by scx-lab-pin (PF5730), read from its JSON
//! line.
//!
//! With the `pin` feature (on by default; PF5889, Brett 12-19) the viewer links scx-lab-pin's
//! library and computes the comparison itself, with no server: in the browser in a Web Worker
//! of its own (the `lab-worker` program, [`crate::wire::pin_text`]), natively on a thread
//! ([`local_line`]). Built without it (`--no-default-features`, a faster build) the browser
//! page asks the site's server (`./api/v1/pin?case=..`), which runs scx-lab-pin on the host, and
//! the native viewer ([`Source`]) asks such a server too (its versioned API,
//! [`crate::server`]: the one connected to, else the default) through the system's `curl`.
//! Natively `SCX_LAB_PIN` names a scx-lab-pin program to run instead (a private build beside a
//! pin checkout). Every route gives the same line: the comparison's JSON with both bodies'
//! records (`--bodies`); the pin's body is drawn from its record, and the two sides' numbers
//! are set out in [`rows`], a row marked where they differ.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use scx_brep::EdgeId;
use scx_lab::json::Json;
use scx_lab::{Mode, Point, Value};

use crate::scene::Scene;

/// One side's numbers as the comparison gives them.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Numbers {
    /// The outcome's name and rank (scx: clean .. not made; pin: valid, invalid, its error).
    pub outcome: (String, u8),
    /// Why the shown shape was not made: node, kind and error name.
    pub not_made: Option<String>,
    /// Whether the shown body passed its own kernel's check (`None` where not made).
    pub valid: Option<bool>,
    /// The check's failures (scx: findings; pin: failed tests), as text.
    pub failures: Vec<String>,
    /// Volume, where measured.
    pub volume: Option<f64>,
    /// Boundary area, where measured.
    pub area: Option<f64>,
    /// An error the measures or the check gave instead of a number.
    pub errors: Vec<String>,
    /// Faces, edges and vertices.
    pub counts: Option<[usize; 3]>,
    /// Faces by surface kind.
    pub surfaces: BTreeMap<String, usize>,
    /// What the NURBS switch converted (PF5895), in words ([`nurbs_text`]); `None` with the
    /// switch off.
    pub nurbs: Option<String>,
}

/// A side's NURBS conversion (`nurbs` in its JSON, [`scx_lab::nurbs`]) in words: `exact`, or
/// how many faces were not converted exactly and why, the curves left, any error.
#[must_use]
pub fn nurbs_text(j: Option<&Json>) -> Option<String> {
    let j = j.filter(|j| !matches!(j, Json::Null))?;
    if let Some(e) = text(j.get("error")) {
        return Some(format!("not converted: {e}"));
    }
    let inputs = j.get("inputs").map_or(&[][..], Json::items);
    let mut inexact: Vec<String> = Vec::new();
    let mut curves = 0;
    for i in inputs {
        curves += i.get("curves_left").and_then(Json::count).unwrap_or(0);
        for f in i.get("inexact").map_or(&[][..], Json::items) {
            inexact.push(format!(
                "node {} face {}: {}",
                i.get("node").and_then(Json::count).unwrap_or(0),
                text(f.get("face")).unwrap_or_default(),
                text(f.get("why")).unwrap_or_default()
            ));
        }
    }
    let faces = if inexact.is_empty() {
        "every face exact".to_string()
    } else {
        format!("{} faces not exact ({})", inexact.len(), inexact.join("; "))
    };
    Some(format!("{faces}; {curves} curves not NURBS"))
}

/// The comparison at one point: both sides' numbers, how they stand, the edges that differ,
/// and the pin's body ready to draw.
#[derive(Debug, Clone)]
pub struct Side {
    /// scx's numbers (scx-lab's report at the scope the comparison checked it at, [`Side::check`]).
    pub scx: Numbers,
    /// The scope the comparison checked scx's side at (its `valid.check`: `full` or
    /// `feature`), `None` for a reply that names none (a program from before scopes were
    /// named: unknown, never taken for either).
    pub check: Option<String>,
    /// The pin's numbers (its native body's).
    pub pin: Numbers,
    /// The pin's body as read into scx, where its counts differ from the native ones (a
    /// closed curve the pin keeps whole is split when opened): faces, edges, vertices.
    pub pin_opened: Option<[usize; 3]>,
    /// How the two stand (scx-lab-pin's `Standing` name: `agree`, `kinds_differ`, ...).
    pub standing: String,
    /// The bodies' comparison verdict (holds, fails, inconclusive), or why there is none.
    pub verdict: Option<String>,
    /// How the edges pair: proved, unpaired, unresolved.
    pub edges: Option<String>,
    /// |scx volume - pin volume|.
    pub volume_gap: Option<f64>,
    /// scx's edges the comparison proved have no partner on the pin's body (moved).
    pub scx_edges: Vec<String>,
    /// scx's edges the comparison could neither pair nor prove apart (unresolved): kept
    /// apart from the proved ones, drawn in [`crate::scene::UNRESOLVED`]'s colour.
    pub scx_unresolved: Vec<String>,
    /// The pin's edges with no scx partner (extra).
    pub pin_edges: Vec<String>,
    /// The pin's body read into scx, drawn by scx's mesher (the solidcore view's
    /// [`PinSource::ScxMesher`](crate::source::PinSource::ScxMesher); its differing edges
    /// marked), or why there is none.
    pub scene: Result<Scene, String>,
    /// The comparison's own timings, for one computed here: scx-lab-pin's `timing` object
    /// (row PF5877, the program's `--timing` line), timed by this viewer's clock: seconds per
    /// stage, by key, in key order.
    pub timing: Vec<(String, f64)>,
    /// The seconds the whole comparison took where it ran, measured here ([`crate::clock`]):
    /// set by the runner for one computed in-process, `None` for a server's or a program's.
    pub took: Option<f64>,
    /// The rest of the solidcore view (PF5920, PF5921): the pin's own mesh, each source's
    /// provenance, the pin's faces and scx's check of its body beside the pin's.
    pub view: crate::source::PinView,
}

fn text(j: Option<&Json>) -> Option<String> {
    j.and_then(Json::text).map(str::to_string)
}

fn num(j: Option<&Json>) -> Option<f64> {
    j.and_then(Json::num)
}

fn counts(j: &Json) -> Option<[usize; 3]> {
    Some([
        j.get("faces")?.count()?,
        j.get("edges")?.count()?,
        j.get("vertices")?.count()?,
    ])
}

fn surfaces(j: Option<&Json>) -> BTreeMap<String, usize> {
    match j {
        Some(Json::Obj(m)) => m
            .iter()
            .filter_map(|(k, v)| Some((k.clone(), v.count()?)))
            .collect(),
        _ => BTreeMap::new(),
    }
}

fn not_made(j: Option<&Json>) -> Option<String> {
    let n = j.filter(|n| **n != Json::Null)?;
    Some(format!(
        "node {} {} ({})",
        n.get("node").and_then(Json::count).unwrap_or(0),
        text(n.get("name")).unwrap_or_default(),
        text(n.get("kind")).unwrap_or_default()
    ))
}

fn rank(j: &Json) -> u8 {
    j.get("rank")
        .and_then(Json::count)
        .and_then(|r| u8::try_from(r).ok())
        .unwrap_or(0)
}

fn scx_numbers(j: &Json, valid: Option<bool>) -> Numbers {
    Numbers {
        outcome: (text(j.get("outcome")).unwrap_or_default(), rank(j)),
        not_made: not_made(j.get("not_made")),
        valid,
        failures: j
            .get("findings")
            .map_or(&[][..], Json::items)
            .iter()
            .filter_map(Json::text)
            .map(str::to_string)
            .collect(),
        volume: num(j.get("volume")),
        area: num(j.get("area")),
        errors: Vec::new(),
        counts: counts(j),
        surfaces: surfaces(j.get("surfaces")),
        nurbs: nurbs_text(j.get("nurbs")),
    }
}

fn pin_numbers(j: &Json, valid: Option<bool>) -> Numbers {
    let mut errors = Vec::new();
    for (k, what) in [
        ("check_error", "check"),
        ("volume_error", "volume"),
        ("area_error", "area"),
    ] {
        if let Some(e) = text(j.get(k)) {
            errors.push(format!("{what}: {e}"));
        }
    }
    Numbers {
        outcome: (text(j.get("outcome")).unwrap_or_default(), rank(j)),
        not_made: not_made(j.get("not_made")),
        valid,
        failures: j
            .get("failed_tests")
            .map_or(&[][..], Json::items)
            .iter()
            .filter_map(Json::count)
            .map(|t| format!("test #{t}"))
            .collect(),
        volume: num(j.get("volume")),
        area: num(j.get("area")),
        errors,
        counts: counts(j),
        surfaces: surfaces(j.get("surfaces")),
        nurbs: nurbs_text(j.get("nurbs")),
    }
}

/// The edge ids (`e12`) a diff list names, `key` the side's (`edge` or `nearest`).
fn edge_ids(diff: Option<&Json>, list: &str, key: &str) -> Vec<String> {
    diff.and_then(|d| d.get(list))
        .map_or(&[][..], Json::items)
        .iter()
        .filter_map(|e| e.get(key)?.count())
        .filter_map(|n| u32::try_from(n).ok())
        .map(|n| EdgeId::from_raw(n).to_string())
        .collect()
}

/// Reads the comparison's JSON line: both sides' numbers, how they stand and the pin's body
/// (from `bodies.pin`, scx-record's text record of the pin's body read into scx).
///
/// # Errors
///
/// Where the line is not the comparison's JSON.
pub fn side_of(line: &str) -> Result<Side, String> {
    let j = Json::parse(line.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    let scx = j.get("scx").ok_or("no scx side")?;
    let pin = j.get("pin").ok_or("no pin side")?;
    let valid = j.get("valid");
    let valid_of = |k: &str| valid.and_then(|v| v.get(k)).and_then(Json::boolean);
    let diff = j.get("diff").filter(|d| **d != Json::Null);
    let verdict = diff.map(|d| {
        text(d.get("verdict"))
            .or_else(|| text(d.get("error")).map(|e| format!("error: {e}")))
            .unwrap_or_default()
    });
    let scx_edges = edge_ids(diff, "moved", "edge");
    let scx_unresolved = edge_ids(diff, "unresolved", "edge");
    let pin_edges = edge_ids(diff, "extra", "edge");
    let pin_n = pin_numbers(pin, valid_of("pin"));
    let pin_opened = pin
        .get("opened")
        .and_then(counts)
        .filter(|o| Some(*o) != pin_n.counts);
    let scene = match j.get("bodies").and_then(|b| b.get("pin")) {
        Some(Json::Str(record)) => scene_of(record, &pin_edges),
        _ => Err(text(pin.get("read")).filter(|r| r != "opened").map_or_else(
            || "the pin made no body".to_string(),
            |r| format!("the pin's body did not read into scx: {r}"),
        )),
    };
    Ok(Side {
        scx: scx_numbers(scx, valid_of("scx")),
        check: text(valid.and_then(|v| v.get("check"))),
        pin: pin_n,
        pin_opened,
        standing: text(j.get("pin_vs_scx")).unwrap_or_default(),
        verdict,
        edges: text(j.get("edges")),
        volume_gap: num(j.get("volume_gap")),
        scx_edges,
        scx_unresolved,
        view: crate::source::PinView::of(&j, &pin_edges),
        pin_edges,
        scene,
        timing: Vec::new(),
        took: None,
    })
}

/// The seconds per stage of a comparison's timing line (`{"timing": {..}}`, row PF5877), its
/// numbers in key order; nothing where the line is not one.
#[must_use]
pub fn timing_of(line: &str) -> Vec<(String, f64)> {
    let j = Json::parse(line.trim()).ok();
    match j.as_ref().and_then(|j| j.get("timing")) {
        Some(Json::Obj(m)) => m
            .iter()
            .filter_map(|(k, v)| v.num().map(|x| (k.clone(), x)))
            .collect(),
        _ => Vec::new(),
    }
}

/// The comparison of the case `source` at `point` under `mode`, computed here (the `pin`
/// feature: scx-lab-pin's library, which links the pin): the same JSON line
/// `scx-lab-pin run CASE <`[`arguments`]`>` prints, scx's side checked at Feature with both
/// bodies' records, and its timing line (`--timing`'s, without the program's total), each
/// part timed by [`crate::clock`]. The pin's own mesh is always computed (the solidcore view's
/// Full source, PF5920); `scx_check` also asks scx's check of the pin's body (a worker over the
/// wire does not carry it: `false`). Built without the feature it says so.
///
/// # Errors
///
/// The script's refusal at that point (as the program's exit 2), or no `pin` feature.
pub fn local(
    source: &str,
    point: &Point,
    mode: Mode,
    scx_check: bool,
) -> Result<(String, String), String> {
    #[cfg(feature = "pin")]
    {
        let clock = crate::clock::now;
        let asks = scx_lab_pin::view::Asks {
            pin_mesh: true,
            scx_check,
        };
        scx_lab_pin::compare_point_asked(
            source,
            point,
            mode,
            scx_lab::run::Scope::Feature,
            asks,
            &clock,
        )
        .map(|s| {
            let timing = Json::obj().with("timing", s.timing_json()).line();
            (s.json(true).line(), timing)
        })
        .map_err(|e| e.to_string())
    }
    #[cfg(not(feature = "pin"))]
    {
        let _ = (source, point, mode, scx_check);
        Err("this viewer was built without the pin feature".to_string())
    }
}

/// [`local`]'s comparison line alone: the line `scx-lab-pin run CASE <`[`arguments`]`>`
/// prints.
///
/// # Errors
///
/// As [`local`].
pub fn local_line(
    source: &str,
    point: &Point,
    mode: Mode,
    scx_check: bool,
) -> Result<String, String> {
    local(source, point, mode, scx_check).map(|(line, _)| line)
}

impl Side {
    /// The scope scx's side was checked at, as the labels name it (row PF5778).
    #[must_use]
    pub fn scope(&self) -> &'static str {
        match self.check.as_deref() {
            Some("full") => "Full check",
            Some("feature") => "Feature check",
            _ => "check scope unknown",
        }
    }
}

/// The pin's body from its record, the edges named in `differ` marked.
fn scene_of(record: &str, differ: &[String]) -> Result<Scene, String> {
    let doc = scx_brep::Document::default();
    let body = scx_record::read_text(record, &doc, scx_record::Limits::default())
        .map_err(|e| format!("the pin's record did not read: {e:?}"))?;
    let mut s = Scene::of(&body)?;
    mark(&mut s, differ, &[]);
    Ok(s)
}

/// Marks the scene's edges named in `apart` as proved to have no partner on the other side's
/// body and those in `unresolved` as neither paired nor proved apart; every other mark is
/// cleared (no lists: no marks).
pub fn mark(s: &mut Scene, apart: &[String], unresolved: &[String]) {
    for e in &mut s.edges {
        e.differs = apart.contains(&e.id);
        e.unresolved = !e.differs && unresolved.contains(&e.id);
    }
}

/// The solidcore side's state in the viewer: which ask is awaited and the answer, kept apart
/// from the drawing so that the comparison is only ever shown with the body it was asked for
/// (t2 1218zzFP): the table, the pin's view and the marks on scx's body appear together, once
/// both the body and the comparison of the newest request are in.
#[derive(Debug, Default)]
pub struct Pairing {
    /// The last ask's number (each ask, and each hiding, takes a new one).
    asks: u64,
    /// The ask awaited and the request it was asked for.
    waiting: Option<(u64, u64)>,
    /// The newest answer, with its request's number.
    answer: Option<(u64, Result<Box<Side>, String>)>,
}

impl Pairing {
    /// Asks for the comparison of request `seq`: the ask's number, for the runner. An answer
    /// for another request is dropped.
    pub fn ask(&mut self, seq: u64) -> u64 {
        self.asks += 1;
        self.waiting = Some((self.asks, seq));
        self.answer = None;
        self.asks
    }

    /// The side is hidden: nothing awaited or kept, and any reply still coming is ignored
    /// (showing it again asks anew).
    pub fn hide(&mut self) {
        self.asks += 1;
        self.waiting = None;
        self.answer = None;
    }

    /// Whether an answer is awaited.
    pub fn waiting(&self) -> bool {
        self.waiting.is_some()
    }

    /// Takes the runner's answer to ask `ask`: kept if it is the ask awaited (an earlier
    /// ask's, a superseded one's or one from before hiding are dropped). Whether it was kept.
    pub fn take(&mut self, ask: u64, side: Result<Box<Side>, String>) -> bool {
        match self.waiting {
            Some((a, seq)) if a == ask => {
                self.waiting = None;
                self.answer = Some((seq, side));
                true
            }
            _ => false,
        }
    }

    /// The comparison to show with request `seq`, whose body on screen is `shown`'s (none
    /// until both are `seq`'s).
    pub fn side(&self, seq: u64, shown: Option<u64>) -> Option<&Side> {
        match &self.answer {
            Some((s, Ok(side))) if *s == seq && shown == Some(seq) => Some(side),
            _ => None,
        }
    }

    /// Why request `seq` has no comparison, once its answer is in.
    pub fn error(&self, seq: u64) -> Option<&str> {
        match &self.answer {
            Some((s, Err(e))) if *s == seq => Some(e),
            _ => None,
        }
    }
}

/// One row of the side-by-side table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    /// What the row shows.
    pub what: &'static str,
    /// scx's value.
    pub scx: String,
    /// The pin's value.
    pub pin: String,
    /// Whether the two differ (volumes and areas beyond [`CLOSE`] of the larger).
    pub differs: bool,
}

/// How far apart, relative to the larger, two volumes or areas may be and still show as the
/// same in the table: a display threshold (the integration's own accuracy is 1e-10), not a
/// verdict; the comparison's verdict and standing are shown beside it.
pub const CLOSE: f64 = 1e-7;

fn measure(x: Option<f64>, digits: usize) -> String {
    x.map_or_else(|| "-".to_string(), |v| format!("{v:.digits$}"))
}

/// Two measures as text: six decimals, more where they differ but would read the same, and
/// in scientific notation where even 17 decimals read the same (tiny values).
fn measures(x: Option<f64>, y: Option<f64>, differs: bool) -> (String, String) {
    for digits in 6..=17 {
        let (a, b) = (measure(x, digits), measure(y, digits));
        if !differs || a != b {
            return (a, b);
        }
    }
    let sci = |v: Option<f64>, d: usize| v.map_or_else(|| "-".to_string(), |v| format!("{v:.d$e}"));
    let mut out = (sci(x, 6), sci(y, 6));
    for digits in 6..=17 {
        out = (sci(x, digits), sci(y, digits));
        if out.0 != out.1 {
            break;
        }
    }
    out
}

fn kinds(m: &BTreeMap<String, usize>) -> String {
    if m.is_empty() {
        return "-".to_string();
    }
    m.iter()
        .map(|(k, n)| format!("{k} {n}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// The side-by-side table: outcome, validity, volume, area, counts, surface kinds and the
/// errors, each row marked where the sides differ.
#[must_use]
pub fn rows(s: &Side) -> Vec<Row> {
    let (a, b) = (&s.scx, &s.pin);
    let made = |n: &Numbers| n.not_made.clone().unwrap_or_else(|| "made".to_string());
    let valid = |n: &Numbers| match n.valid {
        Some(true) => "valid".to_string(),
        Some(false) if n.failures.is_empty() => "invalid".to_string(),
        Some(false) => format!("invalid: {}", n.failures.join(", ")),
        None => "-".to_string(),
    };
    let apart = |x: Option<f64>, y: Option<f64>| match (x, y) {
        (Some(x), Some(y)) => (x - y).abs() > CLOSE * x.abs().max(y.abs()),
        (None, None) => false,
        _ => true,
    };
    let at = |c: Option<[usize; 3]>, i: usize| c.and_then(|c| c.get(i).copied());
    let count =
        |n: &Numbers, i: usize| at(n.counts, i).map_or_else(|| "-".to_string(), |c| c.to_string());
    let mut out = vec![
        Row {
            what: "made",
            scx: made(a),
            pin: made(b),
            differs: a.not_made.is_some() != b.not_made.is_some(),
        },
        Row {
            what: "check",
            scx: valid(a),
            pin: valid(b),
            differs: a.valid != b.valid,
        },
    ];
    for (what, x, y) in [("volume", a.volume, b.volume), ("area", a.area, b.area)] {
        let differs = apart(x, y);
        let (scx, pin) = measures(x, y, differs);
        out.push(Row {
            what,
            scx,
            pin,
            differs,
        });
    }
    for (i, what) in ["faces", "edges", "vertices"].into_iter().enumerate() {
        let pin = match (at(b.counts, i), at(s.pin_opened, i)) {
            (Some(n), Some(o)) if n != o => format!("{n} (opened {o})"),
            _ => count(b, i),
        };
        out.push(Row {
            what,
            scx: count(a, i),
            pin,
            differs: at(a.counts, i) != at(b.counts, i),
        });
    }
    out.push(Row {
        what: "surfaces",
        scx: kinds(&a.surfaces),
        pin: kinds(&b.surfaces),
        differs: a.surfaces != b.surfaces,
    });
    if a.nurbs.is_some() || b.nurbs.is_some() {
        let words = |n: &Numbers| n.nurbs.clone().unwrap_or_else(|| "-".to_string());
        out.push(Row {
            what: "NURBS inputs",
            scx: words(a),
            pin: words(b),
            differs: a.nurbs != b.nurbs,
        });
    }
    if !a.errors.is_empty() || !b.errors.is_empty() {
        out.push(Row {
            what: "errors",
            scx: a.errors.join("; "),
            pin: b.errors.join("; "),
            differs: true,
        });
    }
    out
}

/// The seconds each of scx's own stages took for the request shown, where they ran (the
/// build and check threads, or the workers): the details panel's first timings.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ScxTimes {
    /// The shown body's build and mesh.
    pub build: Option<f64>,
    /// The Feature check (each edit's).
    pub feature_check: Option<f64>,
    /// The Full check (the button's).
    pub full_check: Option<f64>,
}

/// Seconds as the panel shows them: milliseconds below a second.
#[must_use]
pub fn seconds(t: f64) -> String {
    if t < 1.0 {
        format!("{:.1} ms", t * 1000.0)
    } else {
        format!("{t:.3} s")
    }
}

/// The details panel's timings, each kernel's in-process (PF5889): scx's own stages, then the
/// comparison as a whole where it ran here ([`Side::took`]), then the comparison's stages as
/// its JSON gives them ([`Side::timing`], row PF5877's keys: `pin_build_s` reads "pin build").
#[must_use]
pub fn timing_rows(scx: &ScxTimes, side: Option<&Side>) -> Vec<(String, String)> {
    let mut rows = Vec::new();
    for (what, t) in [
        ("scx build and mesh", scx.build),
        ("scx Feature check", scx.feature_check),
        ("scx Full check", scx.full_check),
    ] {
        if let Some(t) = t {
            rows.push((what.to_string(), seconds(t)));
        }
    }
    if let Some(s) = side {
        if let Some(t) = s.took {
            rows.push(("comparison, whole (here)".to_string(), seconds(t)));
        }
        for (k, t) in &s.timing {
            let what = k.strip_suffix("_s").unwrap_or(k).replace('_', " ");
            rows.push((format!("comparison: {what}"), seconds(*t)));
        }
    }
    rows
}

/// The arguments `scx-lab-pin run CASE k=v.. --mode M --check feature --bodies` takes after the
/// case. The ask comes with each edit, so scx's side is checked at Feature, as the viewer's own
/// per-edit check is (D77): the face pairs, nearly all of Full's cost, stay on the Full button
/// (row PF5778).
///
/// With `scx_check`, `--scx-check` too: scx's Full check of the pin's body beside the pin's
/// (the solidcore view's toggle, PF5920).
#[must_use]
pub fn arguments(point: &Point, mode: Mode, scx_check: bool) -> Vec<String> {
    let mut a: Vec<String> = point
        .iter()
        .map(|(k, v)| match v {
            Value::Num(x) => format!("{k}={x}"),
            Value::Text(t) => format!("{k}={t}"),
        })
        .collect();
    a.extend([
        "--mode".to_string(),
        mode.name().to_string(),
        "--check".to_string(),
        "feature".to_string(),
        "--bodies".to_string(),
    ]);
    if scx_check {
        a.push("--scx-check".to_string());
    }
    a
}

/// The mark of a case script the server checks its own copy against: FNV-1a 64 of its bytes,
/// carriage returns left out (a script saved on Windows is the same script), as 16 hex digits.
#[must_use]
pub fn script_mark(source: &str) -> String {
    let mut h: u64 = 0xCBF2_9CE4_8422_2325;
    for b in source.bytes().filter(|b| *b != b'\r') {
        h = (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01B3);
    }
    format!("{h:016x}")
}

/// The server's address, relative to its root, for the case `name` (script `source`) at
/// `point` under `mode`: its versioned comparison route (`api/v1/pin`), the one whose answers
/// are checked at Feature, as [`arguments`] asks (row PF5778; the server's unversioned `pin`,
/// which pages and programs of earlier publishes ask, stays at Full, its answers never shared
/// with this route's). The server answers only for its own copy of the script (412
/// otherwise): a page left open across a publish never gets another script's comparison.
/// The reply names the scope ([`Side::check`]).
#[must_use]
pub fn query(name: &str, source: &str, point: &Point, mode: Mode) -> String {
    let mut q = format!(
        "{}/pin?case={}&mode={}&src={}",
        crate::server::ROOT,
        enc(name),
        mode.name(),
        script_mark(source)
    );
    for (k, v) in point {
        let v = match v {
            Value::Num(x) => x.to_string(),
            Value::Text(t) => t.clone(),
        };
        let _ = write!(q, "&{}={}", enc(k), enc(&v));
    }
    q
}

fn enc(s: &str) -> String {
    let mut out = String::new();
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-') {
            out.push(char::from(b));
        } else {
            let _ = write!(out, "%{b:02X}");
        }
    }
    out
}

/// What the solidcore side gave for a request.
#[derive(Debug, Clone)]
pub struct PinDone {
    /// The ask's number ([`Pairing::ask`]'s).
    pub seq: u64,
    /// The comparison, or why there is none.
    pub side: Result<Box<Side>, String>,
}

/// Runs the comparison for the newest request off the drawing path. Natively a thread: with
/// the `pin` feature it computes the comparison itself (a newer request waits for the running
/// one, then only the newest runs), else it runs `scx-lab-pin` or asks a server (a newer
/// request kills the running child). In the browser: with the feature, a Web Worker of its own
/// (a newer request ends a running comparison's worker), else a fetch from the site's server.
pub struct PinRunner {
    #[cfg(not(target_arch = "wasm32"))]
    asks: std::sync::mpsc::Sender<Ask>,
    receive: std::sync::Arc<std::sync::Mutex<Vec<PinDone>>>,
    #[cfg(target_arch = "wasm32")]
    wake: std::sync::Arc<dyn Fn() + Send + Sync>,
    /// The comparing worker and the ask it is running (posted or held while it loads).
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    worker: std::sync::Mutex<(crate::job::web::Worker, Option<u64>)>,
}

/// A comparison asked natively: the ask's number, the case's name and script, the point, the
/// mode and whether scx's check of the pin's body is asked (PF5920).
#[cfg(not(target_arch = "wasm32"))]
type Ask = (u64, String, std::sync::Arc<str>, Point, Mode, bool);

/// Where the native viewer gets the solidcore side.
#[cfg(not(target_arch = "wasm32"))]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Source {
    /// Computed here, in this program ([`local_line`]; the `pin` feature): no server.
    #[cfg(feature = "pin")]
    Here,
    /// A lab server's root (`https://host:port`), asked `GET api/v1/pin?..` ([`query`]) through the
    /// system's `curl` (on Windows 10 and 11, `curl.exe` comes with the system).
    Server(String),
    /// `scx-lab-pin`, run here on a temporary copy of the case: for a private build beside a
    /// pin checkout, never for one that is handed out.
    Program(std::path::PathBuf),
}

/// The native viewer's solidcore side: `SCX_LAB_PIN` (a program), else with the `pin` feature
/// this program itself, else the lab server ([`crate::server::current`]: the one connected
/// to, else the default); none: no solidcore side.
#[cfg(not(target_arch = "wasm32"))]
pub fn source() -> Option<Source> {
    if let Some(p) = std::env::var_os("SCX_LAB_PIN") {
        return Some(Source::Program(p.into()));
    }
    #[cfg(feature = "pin")]
    {
        Some(Source::Here)
    }
    #[cfg(not(feature = "pin"))]
    {
        crate::server::current().map(Source::Server)
    }
}

/// The comparison computed here ([`local_line`]) as the side to show, `took` the seconds it
/// took where it ran.
#[cfg(feature = "pin")]
fn computed(
    answer: Result<(String, String), String>,
    took: Option<f64>,
) -> Result<Box<Side>, String> {
    answer.and_then(|(line, timing)| {
        let mut s = side_of(&line)?;
        s.timing = timing_of(&timing);
        s.took = took;
        Ok(Box::new(s))
    })
}

/// Whether the solidcore side is computed where this viewer runs rather than by a server:
/// natively with `SCX_LAB_PIN` ([`Source::Program`]) or the in-process pin ([`Source::Here`]),
/// in the browser with the `pin` feature (the comparing worker, row PF5972). Only then is an
/// edited script, a new one or a copy `NAME_2` (row PF5962) compared, as its own script: a
/// server compares its own copies of the published cases only and is never handed an arbitrary
/// script (row PF5766).
#[must_use]
pub fn local_only() -> bool {
    #[cfg(not(target_arch = "wasm32"))]
    {
        match source() {
            Some(Source::Program(_)) => true,
            #[cfg(feature = "pin")]
            Some(Source::Here) => true,
            _ => false,
        }
    }
    #[cfg(target_arch = "wasm32")]
    {
        cfg!(feature = "pin")
    }
}

/// Why an edited script has no solidcore side where it would come from a server.
pub const NOT_FOR_EDITED: &str =
    "not available for edited scripts (the server compares published cases only)";

#[cfg(not(target_arch = "wasm32"))]
fn run_native(
    asks: &std::sync::mpsc::Receiver<Ask>,
    req: &Ask,
) -> Result<(PinDone, Option<Ask>), String> {
    use std::process::Command;
    match source().ok_or("no solidcore side: connect to a lab server")? {
        // in-process work cannot be killed: a newer ask waits for this one (the thread then
        // takes only the newest)
        #[cfg(feature = "pin")]
        Source::Here => {
            let (answer, took) = crate::clock::timed(|| local(&req.2, &req.3, req.4, req.5));
            let side = computed(answer, Some(took));
            Ok((PinDone { seq: req.0, side }, None))
        }
        Source::Server(root) => {
            let url = format!("{root}/{}", query(&req.1, &req.2, &req.3, req.4));
            let curl = crate::server::curl(&url, 900, ANSWER_MOST);
            run_child(asks, req.0, curl, Answer::Http)
        }
        Source::Program(bin) => {
            let file = std::env::temp_dir().join(format!(
                "scx-lab-view-{}-{}.rhai",
                std::process::id(),
                req.0
            ));
            std::fs::write(&file, &*req.2).map_err(|e| format!("case file: {e}"))?;
            let mut run = Command::new(bin);
            run.arg("run")
                .arg(&file)
                .args(arguments(&req.3, req.4, req.5));
            // the script is removed however the run ends: done, superseded or not started
            let got = run_child(asks, req.0, run, Answer::Program);
            let _ = std::fs::remove_file(&file);
            got
        }
    }
}

/// The most of a comparison's answer read (both bodies' records with it).
#[cfg(not(target_arch = "wasm32"))]
const ANSWER_MOST: u64 = 256 << 20;

/// How a child's output answers.
#[cfg(not(target_arch = "wasm32"))]
#[derive(Clone, Copy)]
enum Answer {
    /// scx-lab-pin's: exit 0 or 1 with the line.
    Program,
    /// curl's: the server's answer, then a line with the HTTP status.
    Http,
}

/// The comparison from curl's output: the server's body and, on its last line, the status.
///
/// # Errors
///
/// Where the server refused (the status and its reason) or the body is not the comparison.
pub fn http_answer(out: &str) -> Result<Side, String> {
    side_of(crate::server::http_body(out)?)
}

/// Runs `cmd` for ask `seq`; a newer ask kills it. Both its output and its errors are read
/// while it runs (either filling its pipe would stall it). On Windows it gets no console
/// window of its own.
#[cfg(not(target_arch = "wasm32"))]
fn run_child(
    asks: &std::sync::mpsc::Receiver<Ask>,
    seq: u64,
    mut cmd: std::process::Command,
    answer: Answer,
) -> Result<(PinDone, Option<Ask>), String> {
    use std::io::Read;
    use std::process::Stdio;
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt as _;
        // CREATE_NO_WINDOW
        cmd.creation_flags(0x0800_0000);
    }
    let what = match answer {
        Answer::Program => "scx-lab-pin",
        Answer::Http => "curl",
    };
    let mut child = cmd
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| format!("{what} did not start: {e}"))?;
    // at most ANSWER_MOST of each kept (a longer answer is cut, and refused as no
    // comparison); the rest is read and dropped, so the child never stalls on a full pipe
    let drain = |pipe: Option<Box<dyn Read + Send>>| {
        std::thread::spawn(move || {
            let mut kept = Vec::new();
            if let Some(mut p) = pipe {
                let _ = (&mut p).take(ANSWER_MOST).read_to_end(&mut kept);
                let _ = std::io::copy(&mut p, &mut std::io::sink());
            }
            String::from_utf8_lossy(&kept).into_owned()
        })
    };
    let out = drain(
        child
            .stdout
            .take()
            .map(|p| Box::new(p) as Box<dyn Read + Send>),
    );
    let err = drain(
        child
            .stderr
            .take()
            .map(|p| Box::new(p) as Box<dyn Read + Send>),
    );
    loop {
        if let Ok(newer) = asks.try_recv() {
            let _ = child.kill();
            let _ = child.wait();
            let _ = out.join();
            let _ = err.join();
            let done = PinDone {
                seq,
                side: Err("superseded".to_string()),
            };
            return Ok((done, Some(newer)));
        }
        match child.try_wait() {
            Ok(Some(status)) => {
                let text = out.join().unwrap_or_default();
                let why = err.join().unwrap_or_default();
                let side = match (answer, status.code()) {
                    (Answer::Program, Some(0 | 1)) => side_of(&text).map(Box::new),
                    (Answer::Http, Some(0)) => http_answer(&text).map(Box::new),
                    (_, c) => Err(format!("{what} exit {c:?}: {}", why.trim())),
                };
                return Ok((PinDone { seq, side }, None));
            }
            Ok(None) => std::thread::sleep(std::time::Duration::from_millis(30)),
            Err(e) => {
                let _ = child.kill();
                let _ = child.wait();
                return Err(format!("{what}: {e}"));
            }
        }
    }
}

impl PinRunner {
    /// A runner; `wake` asks the window to redraw when a comparison is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        use std::sync::{Arc, Mutex};
        let (asks, rx) = std::sync::mpsc::channel::<Ask>();
        let receive = Arc::new(Mutex::new(Vec::new()));
        let inbox = receive.clone();
        // a large stack, as the build and check threads': with the `pin` feature both kernels
        // build the case on it
        let spawned = std::thread::Builder::new()
            .name("lab-pin".into())
            .stack_size(256 << 20)
            .spawn(move || {
                let mut next = rx.recv().ok();
                while let Some(mut req) = next.take() {
                    while let Ok(newer) = rx.try_recv() {
                        req = newer;
                    }
                    let seq = req.0;
                    let (done, newer) = run_native(&rx, &req)
                        .unwrap_or_else(|e| (PinDone { seq, side: Err(e) }, None));
                    if let Ok(mut i) = inbox.lock() {
                        i.push(done);
                    }
                    wake();
                    next = newer.or_else(|| rx.recv().ok());
                }
            });
        debug_assert!(spawned.is_ok(), "the pin thread did not start");
        Self { asks, receive }
    }

    /// A runner; the comparison is computed in its own Web Worker (the `pin` feature), else
    /// fetched from the site's server.
    #[cfg(target_arch = "wasm32")]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        let wake: std::sync::Arc<dyn Fn() + Send + Sync> = std::sync::Arc::new(wake);
        Self {
            receive: std::sync::Arc::new(std::sync::Mutex::new(Vec::new())),
            #[cfg(feature = "pin")]
            worker: std::sync::Mutex::new((crate::job::web::Worker::new(&wake), None)),
            wake,
        }
    }

    /// Asks for the comparison of the case `name` (script `source`) at `point` under `mode`,
    /// numbered `seq` (the ask's number from [`Pairing::ask`]); with `scx_check`, scx's check
    /// of the pin's body beside the pin's too (a program asked runs it; a server's route has no
    /// such ask, and its answer says scx's check was not asked).
    pub fn ask(
        &self,
        seq: u64,
        name: &str,
        source: &std::sync::Arc<str>,
        point: &Point,
        mode: Mode,
        scx_check: bool,
    ) {
        // the page's worker over the wire does not carry scx's check ask
        #[cfg(target_arch = "wasm32")]
        let _ = scx_check;
        #[cfg(not(target_arch = "wasm32"))]
        {
            let _ = self.asks.send((
                seq,
                name.to_string(),
                source.clone(),
                point.clone(),
                mode,
                scx_check,
            ));
        }
        #[cfg(all(target_arch = "wasm32", feature = "pin"))]
        {
            self.ask_worker(seq, name, source, point, mode);
        }
        #[cfg(all(target_arch = "wasm32", not(feature = "pin")))]
        {
            let _ = scx_check;
            let url = query(name, source, point, mode);
            let inbox = self.receive.clone();
            let wake = self.wake.clone();
            wasm_bindgen_futures::spawn_local(async move {
                let side = fetch(&url).await.and_then(|t| side_of(&t).map(Box::new));
                if let Ok(mut i) = inbox.lock() {
                    i.push(PinDone { seq, side });
                }
                wake();
            });
        }
    }

    /// The comparisons finished since the last poll.
    pub fn poll(&self) -> Vec<PinDone> {
        #[cfg(all(target_arch = "wasm32", feature = "pin"))]
        self.poll_worker();
        self.receive
            .lock()
            .map_or_else(|_| Vec::new(), |mut i| i.drain(..).collect())
    }

    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn give(&self, seq: u64, side: Result<Box<Side>, String>) {
        if let Ok(mut i) = self.receive.lock() {
            i.push(PinDone { seq, side });
        }
    }

    /// Posts the comparison of the script `source` to the comparing worker, which runs the script
    /// sent, edited or not (row PF5972; the case's index kept for a bundled name, unused while a
    /// script is sent); a comparison still running is ended with its worker.
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn ask_worker(
        &self,
        seq: u64,
        name: &str,
        source: &std::sync::Arc<str>,
        point: &Point,
        mode: Mode,
    ) {
        let case = crate::CASES
            .iter()
            .position(|(n, _)| *n == name)
            .unwrap_or(usize::MAX);
        let Ok(mut w) = self.worker.lock() else {
            return;
        };
        let (worker, busy) = &mut *w;
        // a held ask is simply replaced; a posted one cannot be stopped, so its worker ends
        if busy.take().is_some() && worker.outbox.take().is_none() {
            worker.end();
        }
        let ask = crate::wire::Ask {
            seq,
            scope: scx_lab::run::Scope::Feature,
            case,
            mode,
            point: point.clone(),
            source: Some(source.to_string()),
        };
        match worker.send(crate::wire::pin_text(&ask), &self.wake) {
            Ok(()) => *busy = Some(seq),
            Err(why) => {
                worker.end();
                drop(w);
                self.give(seq, Err(format!("comparison {why}")));
                (self.wake)();
            }
        }
    }

    /// Takes the comparing worker's answers: a comparison, or why there is none (a worker that
    /// failed itself is ended, and the next ask starts a new one).
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn poll_worker(&self) {
        let Ok(mut w) = self.worker.lock() else {
            return;
        };
        let (worker, busy) = &mut *w;
        let (got, posted) = worker.take();
        let mut done = Vec::new();
        if let Err(why) = posted {
            worker.end();
            if let Some(seq) = busy.take() {
                done.push((seq, Err(format!("comparison {why}"))));
            }
        }
        for t in got {
            let (took, t) = crate::wire::untimed(&t);
            if let Some((seq, line, timing)) = crate::wire::compared_of(t) {
                if *busy == Some(seq) {
                    *busy = None;
                }
                let answer = Ok((line.to_string(), timing.to_string()));
                done.push((seq, computed(answer, took)));
            } else if let Some((seq, why)) = crate::wire::failed_of(t) {
                if seq.is_none() {
                    worker.end();
                }
                if let Some(s) = seq.or(*busy) {
                    if *busy == Some(s) {
                        *busy = None;
                    }
                    done.push((s, Err(why)));
                }
            }
        }
        drop(w);
        for (seq, side) in done {
            self.give(seq, side);
        }
    }
}

/// The server's answer at `url`, as text.
#[cfg(all(target_arch = "wasm32", not(feature = "pin")))]
async fn fetch(url: &str) -> Result<String, String> {
    use wasm_bindgen::JsCast as _;
    let window = web_sys::window().ok_or("no window")?;
    let r = wasm_bindgen_futures::JsFuture::from(window.fetch_with_str(url))
        .await
        .map_err(|_| "the site's server did not answer".to_string())?;
    let r: web_sys::Response = r.dyn_into().map_err(|_| "not a response".to_string())?;
    let status = r.status();
    let t = wasm_bindgen_futures::JsFuture::from(r.text().map_err(|_| "no text".to_string())?)
        .await
        .map_err(|_| "the answer was not read".to_string())?
        .as_string()
        .unwrap_or_default();
    if status == 200 {
        Ok(t)
    } else {
        Err(format!("the site's server: {status} {t}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_comparison_line_reads_into_both_sides_and_the_rows_mark_what_differs() {
        let line = r#"{"case":"c","diff":{"verdict":"fails","moved":[{"edge":3,"nearest":5}],"extra":[{"edge":9,"nearest":2}],"unresolved":[]},"edges":"unpaired","mode":"sample","params":{},"pin":{"area":10.0,"edges":12,"faces":6,"failed_tests":[],"failures":0,"not_made":null,"opened":{"edges":13,"faces":6,"surfaces":{"plane":6},"vertices":8},"outcome":"valid","rank":4,"read":"opened","surfaces":{"plane":6},"valid":true,"vertices":8,"volume":1.0,"volume_error":null},"pin_vs_scx":"bodies_differ","scx":{"area":10.0000001,"edges":12,"faces":6,"findings":[],"outcome":"clean","rank":4,"surfaces":{"plane":6},"vertices":8,"volume":1.0},"valid":{"pin":true,"scope":"shown","scx":true},"volume_gap":0.0}"#;
        let s = side_of(line).expect("reads");
        assert_eq!(s.standing, "bodies_differ");
        assert_eq!(s.verdict.as_deref(), Some("fails"));
        assert_eq!(s.scx_edges, ["e3"]);
        assert_eq!(s.pin_edges, ["e9"]);
        assert_eq!(s.pin_opened, Some([6, 13, 8]));
        // no bodies asked: the pin's side says why it has no body to draw
        assert!(s.scene.is_err());
        let r = rows(&s);
        let differs: Vec<&str> = r.iter().filter(|r| r.differs).map(|r| r.what).collect();
        // area 1e-8 apart relative: the same at CLOSE; the counts and kinds equal
        assert_eq!(differs, Vec::<&str>::new());
        let edges = r.iter().find(|r| r.what == "edges").expect("an edges row");
        assert_eq!(edges.pin, "12 (opened 13)");
        let faces = r.iter().find(|r| r.what == "faces").expect("a faces row");
        assert_eq!(faces.pin, "6");
    }

    /// Row PF5778: the scope the comparison checked scx's side at is read from the reply and
    /// named on its labels; a reply naming none (an older program's) is unknown, not either.
    #[test]
    fn a_reply_names_the_scope_scx_was_checked_at_and_an_older_one_is_unknown() {
        let line = |valid: &str| {
            format!(
                r#"{{"pin":{{"outcome":"valid","rank":4}},"scx":{{"outcome":"clean","rank":4}},"valid":{valid},"pin_vs_scx":"agree","diff":null}}"#
            )
        };
        let scope = |valid: &str| {
            let s = side_of(&line(valid)).expect("reads");
            (s.check.clone(), s.scope())
        };
        assert_eq!(
            scope(r#"{"check":"feature","pin":true,"scx":true}"#),
            (Some("feature".to_string()), "Feature check")
        );
        assert_eq!(
            scope(r#"{"check":"full","pin":true,"scx":true}"#),
            (Some("full".to_string()), "Full check")
        );
        assert_eq!(
            scope(r#"{"pin":true,"scx":true}"#),
            (None, "check scope unknown")
        );
        assert_eq!(
            scope(r#"{"check":null,"pin":true,"scx":true}"#),
            (None, "check scope unknown")
        );
    }

    #[test]
    fn a_side_not_made_and_a_volume_apart_are_marked() {
        let line = r#"{"pin":{"outcome":"BlendFailed","rank":0,"not_made":{"node":2,"kind":"pin","name":"BlendFailed"}},"scx":{"outcome":"clean","rank":4,"volume":2.0,"faces":3,"edges":2,"vertices":0,"surfaces":{"sphere":1}},"valid":{"scx":true,"pin":null},"pin_vs_scx":"scx_only","diff":null}"#;
        let s = side_of(line).expect("reads");
        let differs: Vec<&str> = rows(&s)
            .iter()
            .filter(|r| r.differs)
            .map(|r| r.what)
            .collect();
        assert_eq!(
            differs,
            [
                "made", "check", "volume", "faces", "edges", "vertices", "surfaces"
            ]
        );
        assert_eq!(s.pin.not_made.as_deref(), Some("node 2 BlendFailed (pin)"));
        assert_eq!(
            s.scene.as_ref().err().map(String::as_str),
            Some("the pin made no body")
        );
        assert!(side_of("{").is_err());
    }

    #[test]
    fn the_request_names_the_point_and_mode() {
        let mut p = Point::new();
        p.insert("r".into(), Value::Num(0.25));
        p.insert("cross".into(), Value::Text("a b".into()));
        assert_eq!(
            arguments(&p, Mode::Sample, false),
            [
                "cross=a b",
                "r=0.25",
                "--mode",
                "sample",
                "--check",
                "feature",
                "--bodies"
            ]
        );
        assert_eq!(
            arguments(&p, Mode::Sample, true).last().map(String::as_str),
            Some("--scx-check")
        );
        assert_eq!(
            query("box_case", "x\r\n", &p, Mode::Prove),
            format!(
                "api/v1/pin?case=box_case&mode=prove&src={}&cross=a%20b&r=0.25",
                script_mark("x\n")
            )
        );
        // FNV-1a 64 of nothing and of "a" (the server's script_mark gives the same)
        assert_eq!(script_mark(""), "cbf29ce484222325");
        assert_eq!(script_mark("a"), "af63dc4c8601ec8c");
    }

    #[test]
    fn a_servers_answer_reads_its_status() {
        assert!(http_answer("{\"pin\":{},\"scx\":{}}\n200").is_ok());
        assert_eq!(
            http_answer("superseded by a newer request\n409")
                .err()
                .as_deref(),
            Some("the lab server: 409 superseded by a newer request")
        );
        assert!(http_answer("\n000").is_err_and(|e| e.contains("did not answer")));
    }

    fn a_side() -> Box<Side> {
        let line = r#"{"pin":{"outcome":"valid","rank":4},"scx":{"outcome":"clean","rank":4},"pin_vs_scx":"agree","diff":null}"#;
        Box::new(side_of(line).expect("reads"))
    }

    #[test]
    fn the_comparison_shows_only_with_the_body_of_its_request_whichever_comes_first() {
        // the comparison first: kept, shown once the body of 8 is on screen
        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.take(a, Ok(a_side())));
        assert!(
            p.side(8, Some(7)).is_none(),
            "scene 7 never shows 8's comparison"
        );
        assert!(p.side(8, Some(8)).is_some());
        // the body first: nothing until the comparison comes
        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.side(8, Some(8)).is_none());
        assert!(p.waiting());
        assert!(p.take(a, Ok(a_side())));
        assert!(p.side(8, Some(8)).is_some());
        // a newer edit: the old comparison is dropped, its late reply too
        let b = p.ask(9);
        assert!(p.side(9, Some(8)).is_none());
        assert!(!p.take(a, Ok(a_side())));
        assert!(p.take(b, Err("no pin".into())));
        assert_eq!(p.error(9), Some("no pin"));
        assert!(p.side(9, Some(9)).is_none());
    }

    #[test]
    fn hiding_the_side_drops_what_is_awaited_and_a_reply_from_before_is_ignored() {
        let mut p = Pairing::default();
        let a = p.ask(5);
        p.hide();
        assert!(!p.waiting());
        // the reply of the ask from before hiding, while hidden: ignored
        assert!(!p.take(a, Ok(a_side())));
        assert!(p.side(5, Some(5)).is_none());
        // shown again for the same edit: a new ask; the old one's superseded error is ignored
        let b = p.ask(5);
        assert!(!p.take(a, Err("superseded".into())));
        assert_eq!(p.error(5), None);
        assert!(p.waiting());
        assert!(p.take(b, Ok(a_side())));
        assert!(p.side(5, Some(5)).is_some());
        // hidden after the answer: nothing shown
        p.hide();
        assert!(p.side(5, Some(5)).is_none());
    }

    #[test]
    fn a_starred_pair_shows_enough_digits_to_differ_and_unresolved_edges_stay_apart() {
        let line = r#"{"pin":{"outcome":"valid","rank":4,"volume":1000.0000001,"area":5.0},"scx":{"outcome":"clean","rank":4,"volume":1000.0000002,"area":5.0},"pin_vs_scx":"bodies_differ","diff":{"verdict":"inconclusive","moved":[{"edge":3,"nearest":5}],"unresolved":[{"edge":4}],"extra":[]}}"#;
        let s = side_of(line).expect("reads");
        let r = rows(&s);
        let v = r.iter().find(|r| r.what == "volume").expect("a volume row");
        // 1e-10 relative: the same at CLOSE, so six decimals, equal text
        assert!(!v.differs);
        assert_eq!(v.scx, v.pin);
        // 2e-7 relative: starred, though both read 1.000000 at six decimals
        let line = line
            .replace("1000.0000001", "1.0000002")
            .replace("1000.0000002", "1.0000004");
        let s = side_of(&line).expect("reads");
        let r = rows(&s);
        let v = r.iter().find(|r| r.what == "volume").expect("a volume row");
        assert!(v.differs);
        assert_eq!((v.scx.as_str(), v.pin.as_str()), ("1.0000004", "1.0000002"));
        // apart, but the same even at 17 decimals: scientific notation
        let line = line
            .replace("1.0000002", "1e-20")
            .replace("1.0000004", "2e-20");
        let s = side_of(&line).expect("reads");
        let v = rows(&s)
            .into_iter()
            .find(|r| r.what == "volume")
            .expect("a volume row");
        assert!(v.differs);
        assert_eq!(
            (v.scx.as_str(), v.pin.as_str()),
            ("2.000000e-20", "1.000000e-20")
        );
        assert_eq!(s.scx_edges, ["e3"]);
        assert_eq!(s.scx_unresolved, ["e4"]);
    }
}
