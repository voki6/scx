// Written for solidcorex. Apache-2.0.
//! Reporting a case-lab problem from the viewer (PF5894). The Report action captures the
//! current case as it stands (its name and script mark, every parameter's value, the mode and
//! check scope, both kernels' outcomes and the build's release), adds Brett's description
//! and which parameters matter, and posts it to the lab server (`POST /api/v1/report`), which
//! keeps one file per report for the triage tool (coord/lab-reports.py) and answers its id.
//! `GET /api/v1/reports` gives each report's status (new, grouped under a row, fixed in a
//! commit, or answered), which the window lists.
//!
//! The capture is taken when the window opens and kept as it was: an edit made while the
//! description is written does not change what is reported.

use std::collections::BTreeMap;

use scx_lab::json::Json;
use scx_lab::run::{ModeReport, Scope, point_json};
use scx_lab::{Mode, Point};

use crate::pin::{Numbers, Side};

/// The longest description taken (the server's bound too).
pub const DESCRIPTION_MOST: usize = 8000;
/// The longest range note of one parameter (the server's bound too).
pub const NOTE_MOST: usize = 200;
/// The largest report sent (the server refuses a larger body).
pub const REPORT_MOST: usize = 256 << 10;

/// The current case as the Report action found it.
#[derive(Debug, Clone)]
pub struct Capture {
    /// The case's name.
    pub case: String,
    /// The mark of its script ([`crate::pin::script_mark`]).
    pub mark: String,
    /// Every parameter's value (defaults written out).
    pub point: Point,
    /// The mode it was built under.
    pub mode: Mode,
    /// The scope scx's own report was checked at, where it was checked.
    pub scope: Option<Scope>,
    /// scx's own report of this edit (`ModeReport` JSON), where there is one.
    pub scx: Option<Json>,
    /// Why scx's check did not run, or why the script refused the point.
    pub scx_failed: Option<String>,
    /// The comparison with solidcore: both kernels' numbers as it gave them, or why there is
    /// none.
    pub comparison: Json,
    /// How long each stage took to reach the screen, seconds.
    pub timings: Vec<(String, f64)>,
}

/// Which parameters matter to the report, and how far (a free note: "fails from 2.5 up").
#[derive(Debug, Clone, Default)]
pub struct Draft {
    /// What is wrong, in Brett's words.
    pub description: String,
    /// Per parameter: whether it matters, and its range note.
    pub matter: BTreeMap<String, (bool, String)>,
}

impl Draft {
    /// An empty draft for the parameters of `point`, none marked.
    #[must_use]
    pub fn for_point(point: &Point) -> Self {
        Self {
            description: String::new(),
            matter: point
                .keys()
                .map(|k| (k.clone(), (false, String::new())))
                .collect(),
        }
    }
}

/// One side's numbers as JSON.
#[must_use]
pub fn numbers_json(n: &Numbers) -> Json {
    let mut j = Json::obj()
        .with("outcome", n.outcome.0.as_str())
        .with("rank", u64::from(n.outcome.1))
        .with(
            "not_made",
            n.not_made.clone().map_or(Json::Null, Json::from),
        )
        .with("valid", n.valid.map_or(Json::Null, Json::from))
        .with("failures", n.failures.clone())
        .with("volume", n.volume.map_or(Json::Null, Json::from))
        .with("area", n.area.map_or(Json::Null, Json::from))
        .with("errors", n.errors.clone())
        .with(
            "surfaces",
            Json::Obj(
                n.surfaces
                    .iter()
                    .map(|(k, v)| (k.clone(), Json::from(*v)))
                    .collect(),
            ),
        );
    if let Some([f, e, v]) = n.counts {
        j = j.with("faces", f).with("edges", e).with("vertices", v);
    }
    j
}

/// The comparison as the report carries it: both sides' numbers and how they stand (the
/// bodies themselves left out), or why there is none.
#[must_use]
pub fn comparison_json(side: Result<Option<&Side>, &str>) -> Json {
    match side {
        Ok(Some(s)) => Json::obj()
            .with("standing", s.standing.as_str())
            .with("verdict", s.verdict.clone().map_or(Json::Null, Json::from))
            .with("edges", s.edges.clone().map_or(Json::Null, Json::from))
            .with("check", s.check.clone().map_or(Json::Null, Json::from))
            .with("volume_gap", s.volume_gap.map_or(Json::Null, Json::from))
            .with("scx", numbers_json(&s.scx))
            .with("pin", numbers_json(&s.pin))
            .with(
                "pin_body",
                match &s.scene {
                    Ok(_) => Json::from("drawn"),
                    Err(e) => Json::from(e.as_str()),
                },
            ),
        Ok(None) => Json::obj().with("error", "no comparison yet (solidcore running or off)"),
        Err(e) => Json::obj().with("error", e),
    }
}

/// The capture of the case `name` (script `source`) at `point` under `mode`, with scx's own
/// report (and its scope), why it is missing, the comparison and the stage timings.
#[must_use]
pub fn capture(
    name: &str,
    source: &str,
    point: &Point,
    mode: Mode,
    scx: Option<(Scope, &ModeReport)>,
    scx_failed: Option<String>,
    comparison: Json,
    timings: &[(String, f64)],
) -> Capture {
    Capture {
        case: name.to_string(),
        mark: crate::pin::script_mark(source),
        point: point.clone(),
        mode,
        scope: scx.map(|(s, _)| s),
        scx: scx.map(|(_, r)| r.json()),
        scx_failed,
        comparison,
        timings: timings.to_vec(),
    }
}

fn scope_name(s: Scope) -> &'static str {
    match s {
        Scope::Full => "full",
        _ => "feature",
    }
}

/// The report's body: the capture, the draft (description cut to [`DESCRIPTION_MOST`],
/// notes to [`NOTE_MOST`]), the release and where it was sent from.
#[must_use]
pub fn body(c: &Capture, d: &Draft) -> Json {
    let matter: Vec<Json> = d
        .matter
        .iter()
        .filter(|(k, (on, _))| *on && c.point.contains_key(*k))
        .map(|(k, (_, note))| {
            Json::obj()
                .with("name", k.as_str())
                .with("range", cut(note.trim(), NOTE_MOST))
        })
        .collect();
    Json::obj()
        .with("api", crate::server::API)
        .with("kind", "lab-report")
        .with("source", "viewer")
        .with("release", crate::app::RELEASE)
        .with(
            "platform",
            if cfg!(target_arch = "wasm32") {
                "page"
            } else {
                "exe"
            },
        )
        .with("case", c.case.as_str())
        .with("mark", c.mark.as_str())
        .with("params", point_json(&c.point))
        .with("mode", c.mode.name())
        .with(
            "scope",
            c.scope.map_or(Json::Null, |s| scope_name(s).into()),
        )
        .with("scx", c.scx.clone().unwrap_or(Json::Null))
        .with(
            "scx_failed",
            c.scx_failed.clone().map_or(Json::Null, Json::from),
        )
        .with("comparison", c.comparison.clone())
        .with(
            "timings",
            Json::Obj(
                c.timings
                    .iter()
                    .map(|(k, v)| (k.clone(), Json::from(*v)))
                    .collect(),
            ),
        )
        .with("description", cut(d.description.trim(), DESCRIPTION_MOST))
        .with("matter", matter)
}

/// `s` cut to at most `most` bytes, at a character's end.
fn cut(s: &str, most: usize) -> String {
    let mut end = s.len().min(most);
    while !s.is_char_boundary(end) {
        end -= 1;
    }
    s.get(..end).unwrap_or("").to_string()
}

/// A report's standing as the server gives it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Status {
    /// The report's id.
    pub id: String,
    /// Its case.
    pub case: String,
    /// When the server took it (UTC, as the server wrote it).
    pub received: String,
    /// `new`, `grouped`, `fixed` or `answered`.
    pub status: String,
    /// The row it is grouped under, where it is.
    pub row: Option<String>,
    /// The commit that fixed it, where one did.
    pub sha: Option<String>,
    /// The coordinator's answer (not a bug, and why), where there is one.
    pub answer: Option<String>,
    /// The start of its description.
    pub summary: String,
}

impl Status {
    /// The status as one line: `grouped under PF1234`, `fixed in 1a2b3c4d`, ...
    #[must_use]
    pub fn line(&self) -> String {
        match (self.status.as_str(), &self.row, &self.sha, &self.answer) {
            ("grouped", Some(r), _, _) => format!("grouped under {r}"),
            ("fixed", _, Some(s), _) => format!("fixed in {s}"),
            ("answered", _, _, Some(a)) => format!("answered: {a}"),
            (s, _, _, _) => s.to_string(),
        }
    }
}

/// The id the server gave a report (`{"api":1,"id":"..."}`).
///
/// # Errors
///
/// Where the answer is not the server's acknowledgement.
pub fn sent_of(answer: &str) -> Result<String, String> {
    let j = Json::parse(answer.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    j.get("id")
        .and_then(Json::text)
        .filter(|id| id_ok(id))
        .map(str::to_string)
        .ok_or_else(|| "the server's answer names no report id".to_string())
}

/// Whether `id` is a report id as the server makes them: `YYYYMMDDTHHMMSSZ-` and 8 hex digits.
#[must_use]
pub fn id_ok(id: &str) -> bool {
    id.len() == 25
        && id.bytes().enumerate().all(|(i, b)| match i {
            8 => b == b'T',
            15 => b == b'Z',
            16 => b == b'-',
            0..=14 => b.is_ascii_digit(),
            _ => b.is_ascii_hexdigit() && !b.is_ascii_uppercase(),
        })
}

/// The reports' statuses from `GET /api/v1/reports` (newest first, as the server lists them).
///
/// # Errors
///
/// Where the answer is not a report list of this API.
pub fn statuses_of(answer: &str) -> Result<Vec<Status>, String> {
    let j = Json::parse(answer.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    if j.get("api").and_then(Json::num) != Some(1.0) {
        return Err("not a case lab API 1 report list".to_string());
    }
    let text = |r: &Json, k: &str| r.get(k).and_then(Json::text).map(str::to_string);
    Ok(j.get("reports")
        .map_or(&[][..], Json::items)
        .iter()
        .filter_map(|r| {
            Some(Status {
                id: text(r, "id").filter(|i| id_ok(i))?,
                case: text(r, "case").unwrap_or_default(),
                received: text(r, "received").unwrap_or_default(),
                status: text(r, "status").unwrap_or_else(|| "new".to_string()),
                row: text(r, "row"),
                sha: text(r, "sha"),
                answer: text(r, "answer"),
                summary: text(r, "summary").unwrap_or_default(),
            })
        })
        .collect())
}

/// What a courier's errand brought back.
#[derive(Debug, Clone)]
pub enum Errand {
    /// A report sent: its id, or why it was not taken.
    Sent(Result<String, String>),
    /// The reports' statuses, or why there are none.
    Listed(Result<Vec<Status>, String>),
}

/// Sends reports and fetches their statuses off the drawing path: natively a thread running
/// curl against the lab server connected to, in the browser a fetch to the site's server.
pub struct Courier {
    done: std::sync::Arc<std::sync::Mutex<Vec<Errand>>>,
    wake: std::sync::Arc<dyn Fn() + Send + Sync>,
}

impl Courier {
    /// A courier; `wake` asks the window to redraw when an errand is done.
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        Self {
            done: std::sync::Arc::default(),
            wake: std::sync::Arc::new(wake),
        }
    }

    /// Hands `e` back and wakes the window.
    fn finisher(&self) -> impl Fn(Errand) + Send + 'static {
        let done = self.done.clone();
        let wake = self.wake.clone();
        move |e: Errand| {
            if let Ok(mut d) = done.lock() {
                d.push(e);
            }
            wake();
        }
    }

    /// Sends `report` (its JSON text).
    pub fn send(&self, report: String) {
        let finish = self.finisher();
        if report.len() > REPORT_MOST {
            finish(Errand::Sent(Err(format!(
                "the report is over {} KiB: describe less",
                REPORT_MOST >> 10
            ))));
            return;
        }
        #[cfg(not(target_arch = "wasm32"))]
        native(move || {
            finish(Errand::Sent(
                ask("report", Some(report)).and_then(|a| sent_of(&a)),
            ));
        });
        #[cfg(target_arch = "wasm32")]
        wasm_bindgen_futures::spawn_local(async move {
            finish(Errand::Sent(
                web("report", Some(report)).await.and_then(|a| sent_of(&a)),
            ));
        });
    }

    /// Fetches the reports' statuses.
    pub fn list(&self) {
        let finish = self.finisher();
        #[cfg(not(target_arch = "wasm32"))]
        native(move || {
            finish(Errand::Listed(
                ask("reports", None).and_then(|a| statuses_of(&a)),
            ));
        });
        #[cfg(target_arch = "wasm32")]
        wasm_bindgen_futures::spawn_local(async move {
            finish(Errand::Listed(
                web("reports", None).await.and_then(|a| statuses_of(&a)),
            ));
        });
    }

    /// The errands done since the last poll.
    pub fn poll(&self) -> Vec<Errand> {
        self.done
            .lock()
            .map_or_else(|_| Vec::new(), |mut d| d.drain(..).collect())
    }
}

/// Runs `f` on a thread of its own.
#[cfg(not(target_arch = "wasm32"))]
fn native(f: impl FnOnce() + Send + 'static) {
    let spawned = std::thread::Builder::new()
        .name("lab-report".into())
        .spawn(f);
    debug_assert!(spawned.is_ok(), "the report thread did not start");
}

/// `api/v1/path` on the lab server connected to (a POST of `body` where there is one): the
/// answer of a 200.
#[cfg(not(target_arch = "wasm32"))]
fn ask(path: &str, body: Option<String>) -> Result<String, String> {
    let root = crate::server::current().ok_or("no lab server: connect to one first")?;
    crate::server::send(&root, path, body)
}

#[cfg(target_arch = "wasm32")]
/// `api/v1/path` on the site's server (a POST of `body` where there is one): the answer of
/// a 200.
async fn web(path: &str, body: Option<String>) -> Result<String, String> {
    use wasm_bindgen::JsCast as _;
    let window = web_sys::window().ok_or("no window")?;
    let url = format!("{}/{path}", crate::server::ROOT);
    let p = match body {
        Some(b) => {
            let init = web_sys::RequestInit::new();
            init.set_method("POST");
            init.set_body(&wasm_bindgen::JsValue::from_str(&b));
            window.fetch_with_str_and_init(&url, &init)
        }
        None => window.fetch_with_str(&url),
    };
    let r = wasm_bindgen_futures::JsFuture::from(p)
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
    use scx_lab::Value;

    fn a_capture() -> Capture {
        let point: Point = [
            ("w".to_string(), Value::Num(6.0)),
            ("cross".to_string(), Value::Text("corner".to_string())),
        ]
        .into_iter()
        .collect();
        capture(
            "sphere_box_fillet",
            "let w = 1;\n",
            &point,
            Mode::Sample,
            None,
            Some("Feature check did not run: x".to_string()),
            comparison_json(Err("solidcore beside is off")),
            &[("body".to_string(), 0.25)],
        )
    }

    #[test]
    fn a_report_carries_the_case_values_outcomes_and_only_the_marked_parameters() {
        let c = a_capture();
        let mut d = Draft::for_point(&c.point);
        d.description = format!("  {}  ", "é".repeat(DESCRIPTION_MOST));
        if let Some(m) = d.matter.get_mut("w") {
            *m = (true, "from 5 up".to_string());
        }
        // a note on an unmarked parameter is not sent
        if let Some(m) = d.matter.get_mut("cross") {
            m.1 = "ignored".to_string();
        }
        let j = Json::parse(&body(&c, &d).line()).unwrap_or(Json::Null);
        let text = |k: &str| j.get(k).and_then(Json::text).map(str::to_string);
        assert_eq!(text("kind").as_deref(), Some("lab-report"));
        assert_eq!(text("case").as_deref(), Some("sphere_box_fillet"));
        assert_eq!(text("mark"), Some(crate::pin::script_mark("let w = 1;\n")));
        assert_eq!(text("mode").as_deref(), Some("sample"));
        assert_eq!(j.get("scope"), Some(&Json::Null));
        assert_eq!(text("release").as_deref(), Some(crate::app::RELEASE));
        assert_eq!(
            j.get("params").and_then(|p| p.get("w")).and_then(Json::num),
            Some(6.0)
        );
        assert_eq!(
            j.get("comparison")
                .and_then(|c| c.get("error"))
                .and_then(Json::text),
            Some("solidcore beside is off")
        );
        // the description is cut to the bound at a character's end, trimmed first
        let desc = text("description").unwrap_or_default();
        assert!(desc.len() <= DESCRIPTION_MOST && desc.len() >= DESCRIPTION_MOST - 1);
        assert!(desc.chars().all(|ch| ch == 'é'));
        let matter = j.get("matter").map_or(&[][..], Json::items);
        assert_eq!(matter.len(), 1);
        assert_eq!(
            matter
                .first()
                .and_then(|m| m.get("range"))
                .and_then(Json::text),
            Some("from 5 up")
        );
        // only the keys the server takes (lab-view-server.py REPORT_KEYS)
        let Json::Obj(m) = &j else {
            unreachable!("a report is an object")
        };
        let known = [
            "api",
            "kind",
            "source",
            "release",
            "platform",
            "case",
            "mark",
            "params",
            "mode",
            "scope",
            "scx",
            "scx_failed",
            "comparison",
            "timings",
            "description",
            "matter",
        ];
        assert!(
            m.keys().all(|k| known.contains(&k.as_str())),
            "{:?}",
            m.keys()
        );
    }

    #[test]
    fn the_servers_answers_read_into_an_id_and_statuses() {
        assert_eq!(
            sent_of(r#"{"api":1,"id":"20261219T215213Z-58b1078c"}"#).as_deref(),
            Ok("20261219T215213Z-58b1078c")
        );
        assert!(sent_of(r#"{"api":1,"id":"../x"}"#).is_err());
        assert!(sent_of("not json").is_err());
        assert!(!id_ok("20261219T215213Z-58B1078C"));
        let l = statuses_of(
            r#"{"api":1,"reports":[
            {"id":"20261219T215213Z-58b1078c","case":"c","received":"t","status":"grouped","row":"PF9999","summary":"s"},
            {"id":"20261219T215214Z-58b1078d","case":"c","status":"fixed","sha":"1a2b3c4d5e"},
            {"id":"20261219T215215Z-58b1078e","case":"c","status":"answered","answer":"not a bug"},
            {"id":"20261219T215216Z-58b1078f","case":"c"},
            {"id":"bad","case":"c"}]}"#,
        )
        .unwrap_or_default();
        let lines: Vec<String> = l.iter().map(Status::line).collect();
        assert_eq!(
            lines,
            [
                "grouped under PF9999",
                "fixed in 1a2b3c4d5e",
                "answered: not a bug",
                "new"
            ]
        );
        assert!(statuses_of(r#"{"api":2,"reports":[]}"#).is_err());
    }
}
