// Written for solidcorex. Apache-2.0.
//! The case lab's solidcore comparison (PF5730): each case's script built on the pinned
//! solidcore as well as on scx, and the two reported side by side.
//!
//! The same script, at the same point, declares one recipe ([`scx_lab::Case`]); scx builds it
//! as the lab does ([`scx_lab::run`]) and the pin builds it through its application operations
//! ([`side`], which maps each host call onto the pin's API). For the shown shape the report gives,
//! per side: the outcome (made or not, and why by the kernel's own error name), the kernel's
//! validity check of the **shown** body on both sides (scx's Full check of it, or its Feature
//! check where asked, `--check feature`: the findings and the undecided; the pin's
//! `Body::check`, every test: a failed `expect(clean)` of an intermediate shape, which lowers
//! scx's rank, is not compared, as the pin checks only the shown one), the volume, the face, edge and vertex counts and the faces by surface kind. Then
//! the two bodies are compared as the lab compares a rebuild with a pinned body
//! ([`scx_lab::pin::compare`], no allowance: edge by edge within the two bodies' resolutions
//! summed): scx's shown body as built, beside the pin's **opened** body, its `SCBREP05` record
//! read into scx and opened under `Trust::Exact`. Opening can change the counts (a sphere's
//! collapsed pole edges: native 1/1/2, opened 1/3/2; touching lines joined), so the pin's
//! native counts are kept beside the opened ones. One word sums a point up ([`Standing`]), the
//! column a sweep sorts on.
//!
//! This crate links the pin, so it is its own workspace like `scx-pin-record` (`.scx-pin`,
//! `cargo xtask link-pin`); nothing depends on it, and neither scx-lab, its CI job nor the
//! browser build ever reach the pin. A viewer shows the pin's side by reading this crate's JSON
//! (written natively), never by linking it.
//!
//! # JSON (one object per point, keys sorted, no clock)
//!
//! ```text
//! case        the case's name
//! params      the point's values
//! mode        the scx proof mode ("prove" | "sample"); the pin has one behaviour
//! scx         scx-lab's mode object (outcome, rank, findings, volume, faces/edges/vertices,
//!             surfaces, owed, warnings, not_made {node, kind, name}, ...)
//! pin         { outcome: "valid" | "invalid" | <error name>, rank: 4 | 1 | 0,
//!               not_made: {node, kind: "pin" | "refused", name} | null,
//!               valid: bool | null, failures, failed_tests: [n...], check_error,
//!               volume, volume_error, area, area_error, tolerance,
//!               faces, edges, vertices, surfaces: {kind: n}   the pin's native body,
//!               read: "opened" | <why the body did not read into scx> | null,
//!               opened: {faces, edges, vertices, surfaces} | null   the body read into scx,
//!               opened_ids: {faces, edges, vertices: [scx id | null by record position]} | null,
//!               check_lines: [{test, text, edge: record edge | null}]   the pin's check, by line,
//!               face_list: [{kind, area, area_error} by record position]   with --bodies }
//! valid       {scope: "shown", check: "full" | "feature", scx: bool | null, pin: bool | null}:
//!             each side's check of the shown body, the scopes the standing compares (null
//!             where not made); `check` is scx's scope (`--check`: Full by default, Feature
//!             for a viewer's per-edit ask, which leaves the face pairs to its Full button)
//! diff        null unless both bodies are there: scx-lab's comparison object with scx's body
//!             recorded and the pin's **opened** body current (verdict "holds" | "fails" |
//!             "inconclusive", counts [[scx f, e, v], [pin opened f, e, v]], surfaces [scx, pin
//!             opened], moved / extra / unresolved: [{edge: scx edge id, nearest: pin edge id,
//!             ...}]; extra lists pin edges with scx's nearest; proved_pairs and
//!             proved_covers_both: the pairing by proved matches alone, whatever the verdict),
//!             or {"error": ...}
//! diff_bodies "scx_shown_vs_pin_opened": what the diff compares
//! edges       "proved" (the proved pairing covers both bodies) | "unpaired" (an edge with no
//!             partner even counting undecided matches) | "unresolved" (paired only through
//!             matches not proved) | null (no comparison)
//! shape       null unless the diff fails otherwise than by kinds alone: the bodies compared by
//!             the geometry their faces cover ([`scx_lab::split`]: faces joined across split
//!             edges into patches, creases cut where the other body's corners lie on them):
//!             {verdict, faces, patches, splits, creases, pieces: [scx, pin opened], proved,
//!             lone_patches, work}, or {"error": ...}
//! volume_gap  |scx volume - pin volume| where both are measured
//! pin_vs_scx  the standing ([`Standing::name`])
//! sources     where each of the solidcore view's sources comes from (PF5920, [`view`]):
//!             {full_solidcore, solidcore_geometry_scx_mesher, scx_check_of_pin}, each {geometry,
//!             mesh, check, numbers, available, why}
//! scx_check_of_pin  null unless asked (--scx-check): scx's Full check of the pin's opened
//!             body beside the pin's ([`view::CheckAgreement::json`]: per finding and per pin
//!             line, `agree` both | scx_only | pin_only | unlocated, by the record edge both name)
//! bodies      only when asked: {scx, pin, pin_mesh}: scx-record's text records (the ids the
//!             diff names) and the pin's own display mesh ([`view::PinMesh::json`], its
//!             triangles' faces by record position)
//! ```

pub mod points;
pub mod side;
pub mod view;

use scx_brep::Brep;
use scx_lab::case::Case;
use scx_lab::json::Json;
use scx_lab::pin::{Allowance, Comparison, Verdict, compare};
use scx_lab::run::{self, Agreement, Mode, ModeReport, PointReport, Scope, point_json};
use scx_lab::split::{Shape, compare_shape};
use scx_num::budget::Stop;

use crate::side::{PinRun, Read};
use crate::view::{Asks, CheckAgreement};

/// Where scx and the pin stand at a point, the sweep column: what was made first, then the
/// shown bodies' validity checks, then the bodies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Standing {
    /// Both made, both shown bodies valid or both not (then parity only, not a good body), and
    /// the bodies compare as a pinned body does.
    Agree,
    /// Neither made it.
    Neither,
    /// scx made it, the pin did not.
    ScxOnly,
    /// The pin made it, scx did not.
    PinOnly,
    /// One kernel's check of the shown body passes and the other's fails.
    Validity,
    /// Both made, the pin's body did not read into scx: no body comparison.
    PinUnread,
    /// Proved matches alone pair every edge of each body with one of the other's, one to one,
    /// and the face, edge and vertex counts are equal, but the faces by surface kind differ:
    /// most often the pin's blend face, which its record carries with a NURBS form that scx
    /// reads as a NURBS surface.
    KindsDiffer,
    /// The face lists differ but the shapes are the same (row PF5926): faces joined across
    /// split edges (seams, poles, cuts between faces on one surface) agree, and every crease
    /// of each body, cut where the other's corners lie on it, is paired with one of the
    /// other's by proved matches ([`scx_lab::split`]). Most often the pin's sphere or blend
    /// cut where a seam crosses it.
    SameShapeSplit,
    /// The comparison fails otherwise: an edge proved apart, an edge with no partner, counts
    /// that differ, or kinds that differ with an edge paired only through a match not proved.
    BodiesDiffer,
    /// The comparison did not decide, or could not run.
    BodiesUndecided,
}

/// One kernel's side of a point, as the standing reads it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Made {
    /// The shown shape was made.
    pub made: bool,
    /// The kernel's check of the shown body passes (false where not made).
    pub valid: bool,
}

/// The two bodies' comparison, as the standing reads it.
#[derive(Debug, Clone, Copy)]
pub enum Bodies<'a> {
    /// Compared.
    Compared(&'a Comparison),
    /// The comparison could not run (its error is in the diff).
    Failed,
    /// The pin's body did not read into scx.
    PinUnread,
    /// The face lists compared and failed, and the shapes compared the same
    /// ([`scx_lab::split::Shape::same`]).
    SameShape(&'a Comparison, &'a Shape),
}

impl Standing {
    /// Every standing, in order.
    pub const ALL: [Self; 10] = [
        Self::Agree,
        Self::Neither,
        Self::ScxOnly,
        Self::PinOnly,
        Self::Validity,
        Self::PinUnread,
        Self::KindsDiffer,
        Self::SameShapeSplit,
        Self::BodiesDiffer,
        Self::BodiesUndecided,
    ];

    /// Its name in reports.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Agree => "agree",
            Self::Neither => "neither",
            Self::ScxOnly => "scx_only",
            Self::PinOnly => "pin_only",
            Self::Validity => "validity",
            Self::PinUnread => "pin_unread",
            Self::KindsDiffer => "kinds_differ",
            Self::SameShapeSplit => "same_shape_split",
            Self::BodiesDiffer => "bodies_differ",
            Self::BodiesUndecided => "bodies_undecided",
        }
    }

    /// The standing of a point: what each side made, then each shown body's check, then the
    /// bodies (read only where both were made and agree on validity).
    #[must_use]
    pub fn of(scx: Made, pin: Made, bodies: Bodies<'_>) -> Self {
        match (scx.made, pin.made) {
            (false, false) => return Self::Neither,
            (true, false) => return Self::ScxOnly,
            (false, true) => return Self::PinOnly,
            (true, true) => {}
        }
        if scx.valid != pin.valid {
            return Self::Validity;
        }
        match bodies {
            Bodies::PinUnread => Self::PinUnread,
            Bodies::Failed => Self::BodiesUndecided,
            Bodies::SameShape(c, shape) => match Self::of(scx, pin, Bodies::Compared(c)) {
                Self::BodiesDiffer if shape.same() => Self::SameShapeSplit,
                other => other,
            },
            Bodies::Compared(c) => match c.verdict {
                Verdict::Holds => Self::Agree,
                Verdict::Inconclusive => Self::BodiesUndecided,
                Verdict::Fails
                    if c.proved_covers_both()
                        && c.counts[0] == c.counts[1]
                        && c.surfaces[0] != c.surfaces[1] =>
                {
                    Self::KindsDiffer
                }
                Verdict::Fails => Self::BodiesDiffer,
            },
        }
    }
}

/// The edges' standing in a comparison, whatever its verdict: `proved` where proved matches
/// alone pair both bodies' edges, `unpaired` where an edge has no partner even counting the
/// matches not decided, else `unresolved`.
#[must_use]
pub fn edges(c: &Comparison) -> &'static str {
    if c.proved_covers_both() {
        "proved"
    } else if !c.moved.is_empty() || !c.extra.is_empty() || c.counts[0][1] != c.counts[1][1] {
        "unpaired"
    } else {
        "unresolved"
    }
}

/// A point built on both kernels.
#[derive(Debug, Clone)]
pub struct SideBySide {
    /// The scx side: the lab's report, one mode.
    pub scx: PointReport,
    /// scx's shown body, where made.
    pub scx_body: Option<Brep>,
    /// The scope scx's shown body was checked at.
    pub check: Scope,
    /// The pin's side.
    pub pin: PinRun,
    /// scx's shown body compared with the pin's opened one (scx's recorded, the pin's
    /// current), where both are there.
    pub diff: Option<Result<Comparison, String>>,
    /// The bodies compared by the shape their faces cover, where the diff failed otherwise
    /// than by kinds alone ([`Standing::SameShapeSplit`]).
    pub shape: Option<Result<Shape, String>>,
    /// Where the two stand.
    pub standing: Standing,
    /// What the solidcore view asked besides the numbers.
    pub asks: Asks,
    /// scx's Full check of the pin's opened body beside the pin's own check (asked:
    /// [`Asks::scx_check`]; `None` where not asked or the body did not read into scx).
    pub scx_check: Option<CheckAgreement>,
    /// How long each part took, in the seconds of the caller's clock.
    pub timing: Timing,
}

/// How long each part of a comparison took, in the seconds of [`compare_case`]'s clock (row
/// PF5877): for display only, never in [`SideBySide::json`] or a cache's key.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Timing {
    /// scx's build, measures and check (at [`SideBySide::check`]'s scope).
    pub scx: run::Timing,
    /// The pin's build, check, measures and record.
    pub pin: side::PinTiming,
    /// The bodies' comparison.
    pub compare: f64,
    /// scx's check of the pin's opened body (asked: [`Asks::scx_check`]).
    pub scx_check_of_pin: f64,
}

/// scx's check of the shown body: no finding and nothing undecided (the findings include a
/// check that could not run).
fn scx_shown_valid(m: &ModeReport) -> bool {
    m.not_made.is_none() && m.findings.is_empty() && m.undecided == 0
}

/// Builds `case` on scx under `mode` (once: the report and the shown body together) and on the
/// pin, and compares them. scx's shown body is checked at `check`: [`Scope::Full`] for a sweep,
/// a gate or a lone run, [`Scope::Feature`] for a viewer's per-edit ask (D77: the face pairs,
/// nearly all of [`Scope::Full`]'s cost on a result, are left to its Full button; row PF5778).
/// Each part is timed by `clock` (seconds from any origin; a test passes a counter): time
/// never reaches the comparison, only [`SideBySide::timing`].
#[must_use]
pub fn compare_case(case: &Case, mode: Mode, check: Scope, clock: &dyn Fn() -> f64) -> SideBySide {
    compare_case_asked(case, mode, check, Asks::NONE, clock)
}

/// [`compare_case`], with what the solidcore view asks besides the numbers (rows PF5920,
/// PF5921): the pin's own display mesh and faces ([`Asks::pin_mesh`]) and scx's check of the
/// pin's body beside the pin's ([`Asks::scx_check`]).
#[must_use]
pub fn compare_case_asked(
    case: &Case,
    mode: Mode,
    check: Scope,
    asks: Asks,
    clock: &dyn Fn() -> f64,
) -> SideBySide {
    let (report, scx_body, scx_time) = run::run_mode_timed(case, mode, check, &Stop::new(), clock);
    let scx_side = Made {
        made: report.outcome.rank > 0,
        valid: scx_shown_valid(&report),
    };
    let pin = side::run_asked(case, asks, clock);
    let pin_time = pin.timing;
    let pin_side = Made {
        made: pin.outcome.rank > 0,
        valid: pin.validity.as_ref().is_some_and(|v| v.failures == 0),
    };
    let at = clock();
    let diff = match (&scx_body, &pin.read) {
        (Some(s), Some(Read::Opened(p))) => Some(compare(s, p, Allowance::NONE).map_err(|e| e.0)),
        // made, yet no body: never on one build, but said as scx's, not the pin's
        (None, Some(Read::Opened(_))) if scx_side.made => Some(Err(
            "scx: the shown body was made but not returned".to_string(),
        )),
        _ => None,
    };
    // the face lists failed otherwise than by kinds: compare the shapes they cover (PF5926)
    let shape = match (&diff, &scx_body, &pin.read) {
        (Some(Ok(c)), Some(s), Some(Read::Opened(p)))
            if Standing::of(scx_side, pin_side, Bodies::Compared(c)) == Standing::BodiesDiffer =>
        {
            Some(compare_shape(s, p, Allowance::NONE).map_err(|e| e.0))
        }
        _ => None,
    };
    let compare_time = clock() - at;
    let bodies = match (&diff, &shape) {
        (Some(Ok(c)), Some(Ok(sh))) => Bodies::SameShape(c, sh),
        (Some(Ok(c)), _) => Bodies::Compared(c),
        (Some(Err(_)), _) => Bodies::Failed,
        (None, _) => Bodies::PinUnread,
    };
    let standing = Standing::of(scx_side, pin_side, bodies);
    // timed only where asked: a point not asking it has no such time
    let (scx_check, scx_check_time) = match (&pin.read, &pin.opened_ids) {
        (Some(Read::Opened(b)), Some(ids)) if asks.scx_check => {
            let at = clock();
            let agreement = view::agree(
                view::scx_check(b, ids, mode),
                &pin.lines,
                pin.validity.as_ref().map(|v| v.failures == 0),
            );
            (Some(agreement), clock() - at)
        }
        _ => (None, 0.0),
    };
    // one mode run: its outcome agrees with itself and there is no second body
    let scx = PointReport {
        case: case.clone(),
        modes: vec![report],
        agreement: Agreement {
            outcomes: true,
            ..Agreement::default()
        },
    };
    SideBySide {
        scx,
        scx_body,
        check,
        pin,
        diff,
        shape,
        standing,
        asks,
        scx_check,
        timing: Timing {
            scx: scx_time,
            pin: pin_time,
            compare: compare_time,
            scx_check_of_pin: scx_check_time,
        },
    }
}

/// [`compare_case`] of `source` at `point`.
///
/// # Errors
///
/// The script's, at that point.
pub fn compare_point(
    source: &str,
    point: &scx_lab::Point,
    mode: Mode,
    check: Scope,
    clock: &dyn Fn() -> f64,
) -> Result<SideBySide, scx_lab::ScriptError> {
    compare_point_asked(source, point, mode, check, Asks::NONE, clock)
}

/// [`compare_case_asked`] of `source` at `point`.
///
/// # Errors
///
/// The script's, at that point.
pub fn compare_point_asked(
    source: &str,
    point: &scx_lab::Point,
    mode: Mode,
    check: Scope,
    asks: Asks,
    clock: &dyn Fn() -> f64,
) -> Result<SideBySide, scx_lab::ScriptError> {
    Ok(compare_case_asked(
        &scx_lab::load(source, point)?,
        mode,
        check,
        asks,
        clock,
    ))
}

/// The name of a check scope in the JSON and on the command line (`--check`): `full` or
/// `feature`; `None` for a scope the comparison does not ask.
#[must_use]
pub const fn check_name(check: Scope) -> Option<&'static str> {
    match check {
        Scope::Full => Some("full"),
        Scope::Feature => Some("feature"),
        _ => None,
    }
}

/// The check scope named `name` ([`check_name`]).
#[must_use]
pub fn check_named(name: &str) -> Option<Scope> {
    [Scope::Full, Scope::Feature]
        .into_iter()
        .find(|&s| check_name(s) == Some(name))
}

fn kinds_json(m: &std::collections::BTreeMap<String, usize>) -> Json {
    Json::Obj(m.iter().map(|(k, v)| (k.clone(), Json::from(*v))).collect())
}

fn pin_json(p: &PinRun) -> Json {
    let read = p.read.as_ref().map(|r| match r {
        Read::Opened(_) => "opened".to_string(),
        Read::Refused(why) => why.clone(),
    });
    let opened = match &p.read {
        Some(Read::Opened(b)) => {
            let [f, e, v] = run::counts(b);
            Json::obj()
                .with("faces", f)
                .with("edges", e)
                .with("vertices", v)
                .with("surfaces", kinds_json(&run::surfaces(b)))
        }
        _ => Json::Null,
    };
    let mut j = Json::obj()
        .with("outcome", p.outcome.name.as_str())
        .with("rank", u64::from(p.outcome.rank))
        .with("valid", p.validity.as_ref().map(|v| v.failures == 0))
        .with("failures", p.validity.as_ref().map(|v| v.failures))
        .with(
            "failed_tests",
            p.validity
                .as_ref()
                .map(|v| v.tests.iter().map(|&t| u64::from(t)).collect::<Vec<_>>()),
        )
        .with("check_error", p.check_error.clone())
        .with(
            "volume",
            p.volume.as_ref().and_then(|v| v.as_ref().ok().copied()),
        )
        .with(
            "volume_error",
            p.volume.as_ref().and_then(|v| v.as_ref().err().cloned()),
        )
        .with(
            "area",
            p.area.as_ref().and_then(|a| a.as_ref().ok().copied()),
        )
        .with(
            "area_error",
            p.area.as_ref().and_then(|a| a.as_ref().err().cloned()),
        )
        .with("surfaces", kinds_json(&p.surfaces))
        .with("tolerance", p.tolerance)
        .with("read", read)
        .with("opened", opened)
        .with(
            "opened_ids",
            p.opened_ids.as_ref().map(view::OpenedIds::json),
        )
        .with("check_lines", view::lines_json(&p.lines))
        .with(
            "not_made",
            p.not_made.as_ref().map(|n| {
                Json::obj()
                    .with("node", n.node)
                    .with("kind", n.kind.as_str())
                    .with("name", n.name.as_str())
            }),
        );
    if let Some([f, e, v]) = p.counts {
        j = j.with("faces", f).with("edges", e).with("vertices", v);
    }
    if let Some(c) = &p.nurbs {
        j = j.with("nurbs", c.json());
    }
    if p.mesh.is_some() {
        j = j.with("face_list", view::faces_json(&p.faces));
    }
    j
}

/// Where each of the solidcore view's sources comes from (row PF5920): the default "Full
/// solidcore" (the pin's mesher on its native body), "solidcore geometry, scx mesher" (the
/// opened body drawn by scx's mesher in the viewer), and scx's check of the pin's body. Each
/// says what made its geometry, mesh, check and numbers, and whether this point has it
/// (`available`, `why` where not).
fn sources_json(p: &PinRun, asks: Asks, scx_check: Option<&CheckAgreement>) -> Json {
    let opened = matches!(p.read, Some(Read::Opened(_)));
    let made = p.outcome.rank > 0;
    let (pin_mesh, pin_why) = match &p.mesh {
        Some(Ok(_)) => (true, None),
        Some(Err(e)) => (false, Some(format!("the pin's mesher refused: {e}"))),
        None if !made => (false, Some("the pin made no body".to_string())),
        None if asks.pin_mesh => (false, Some("the pin's body gave no record".to_string())),
        None => (false, Some("not asked".to_string())),
    };
    let opened_why = (!opened).then(|| match &p.read {
        Some(Read::Refused(why)) => format!("the pin's body did not read into scx: {why}"),
        _ => "the pin made no body".to_string(),
    });
    let check_why = match scx_check {
        Some(_) => None,
        None if !asks.scx_check => Some("not asked".to_string()),
        None => opened_why.clone(),
    };
    let source = |geometry: &str, mesh: &str| {
        Json::obj()
            .with("geometry", geometry)
            .with("mesh", mesh)
            .with("check", view::CHECK_PIN)
            .with("numbers", "solidcore, the native body")
    };
    Json::obj()
        .with(
            "full_solidcore",
            source("solidcore, the native body", view::MESHER_PIN)
                .with("available", pin_mesh)
                .with("why", pin_why),
        )
        .with(
            "solidcore_geometry_scx_mesher",
            source(
                "solidcore, its SCBREP05 record opened in scx (Trust::Exact)",
                view::MESHER_SCX,
            )
            .with("available", opened)
            .with("why", opened_why),
        )
        .with(
            "scx_check_of_pin",
            Json::obj()
                .with(
                    "geometry",
                    "solidcore, its SCBREP05 record opened in scx (Trust::Exact)",
                )
                .with("check", view::CHECK_SCX)
                .with("beside", view::CHECK_PIN)
                .with("available", scx_check.is_some())
                .with("why", check_why),
        )
}

impl SideBySide {
    /// The scx mode's volume.
    fn scx_volume(&self) -> Option<f64> {
        self.scx.modes.first().and_then(|m| m.volume).map(|v| v.0)
    }

    /// How long the comparison's parts took (`--timing`), seconds: scx's build, measures and
    /// check (at the scope `valid.check` names), the pin's build, check, measures and record,
    /// and the bodies' comparison. Never part of [`SideBySide::json`]: a point's line stays
    /// the same from run to run, and a cache keyed on the point holds no time.
    #[must_use]
    pub fn timing_json(&self) -> Json {
        let Timing {
            scx,
            pin,
            compare,
            scx_check_of_pin,
        } = self.timing;
        Json::obj()
            .with("scx_build_s", scx.build)
            .with("scx_measure_s", scx.measure)
            .with("scx_check_s", scx.check)
            .with("pin_build_s", pin.build)
            .with("pin_check_s", pin.check)
            .with("pin_measure_s", pin.measure)
            .with("pin_record_s", pin.record)
            .with("compare_s", compare)
            .with("pin_mesh_s", pin.mesh)
            .with("scx_check_of_pin_s", scx_check_of_pin)
    }

    /// The point as one stable JSON object (module docs), the two bodies' records with it when
    /// `bodies`.
    #[must_use]
    pub fn json(&self, bodies: bool) -> Json {
        let scx = self
            .scx
            .json()
            .get("modes")
            .and_then(|m| match m {
                Json::Arr(a) => a.first().cloned(),
                _ => None,
            })
            .unwrap_or(Json::Null);
        let diff = self.diff.as_ref().map(|d| match d {
            Ok(c) => c.json(),
            Err(e) => Json::obj().with("error", e.as_str()),
        });
        let pin_volume = self
            .pin
            .volume
            .as_ref()
            .and_then(|v| v.as_ref().ok().copied());
        let gap = self
            .scx_volume()
            .zip(pin_volume)
            .map(|(a, b)| (a - b).abs());
        let first = self.scx.modes.first();
        let mode = first.map_or("", |m| m.mode.name());
        let valid = Json::obj()
            .with("scope", "shown")
            .with("check", check_name(self.check))
            .with(
                "scx",
                first.filter(|m| m.not_made.is_none()).map(scx_shown_valid),
            )
            .with(
                "pin",
                (self.pin.outcome.rank > 0)
                    .then(|| self.pin.validity.as_ref().is_some_and(|v| v.failures == 0)),
            );
        let mut j = Json::obj()
            .with("case", self.scx.case.name.as_str())
            .with("params", point_json(&self.scx.case.point))
            .with("mode", mode)
            .with("scx", scx)
            .with("pin", pin_json(&self.pin))
            .with("valid", valid)
            .with("diff", diff)
            .with("diff_bodies", "scx_shown_vs_pin_opened")
            .with(
                "shape",
                self.shape.as_ref().map(|d| match d {
                    Ok(sh) => sh.json(),
                    Err(e) => Json::obj().with("error", e.as_str()),
                }),
            )
            .with(
                "edges",
                self.diff.as_ref().and_then(|d| d.as_ref().ok()).map(edges),
            )
            .with("volume_gap", gap)
            .with("pin_vs_scx", self.standing.name())
            .with(
                "sources",
                sources_json(&self.pin, self.asks, self.scx_check.as_ref()),
            )
            .with(
                "scx_check_of_pin",
                self.scx_check.as_ref().map(CheckAgreement::json),
            );
        if bodies {
            let text = |b: Option<&Brep>| {
                b.map(|b| scx_record::write_text(b).unwrap_or_else(|e| format!("unwritten: {e:?}")))
            };
            let pin = match &self.pin.read {
                Some(Read::Opened(b)) => Some(b),
                _ => None,
            };
            let pin_mesh = match &self.pin.mesh {
                Some(Ok(m)) => m.json(),
                _ => Json::Null,
            };
            j = j.with(
                "bodies",
                Json::obj()
                    .with("scx", text(self.scx_body.as_ref()))
                    .with("pin", text(pin))
                    .with("pin_mesh", pin_mesh),
            );
        }
        j
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use scx_lab::pin::{Allowance, Comparison, EdgeDiff, Verdict};

    use scx_lab::split::{Layout, Shape};

    use super::{Bodies, Made, Standing, edges};

    const VALID: Made = Made {
        made: true,
        valid: true,
    };
    const INVALID: Made = Made {
        made: true,
        valid: false,
    };
    const NOT_MADE: Made = Made {
        made: false,
        valid: false,
    };

    fn diff(e: u32) -> EdgeDiff {
        EdgeDiff {
            edge: e,
            nearest: None,
            distance: 1.0,
            apart: None,
        }
    }

    /// A comparison of two bodies with `counts`, the second's faces of `kinds`, `moved` recorded
    /// edges unpaired and `proved` pairs proved.
    fn comparison(
        verdict: Verdict,
        counts: [[usize; 3]; 2],
        kinds: [&str; 2],
        moved: u32,
        proved: usize,
    ) -> Comparison {
        let kind = |k: &str| BTreeMap::from([(k.to_string(), counts[0][0])]);
        Comparison {
            verdict,
            resolutions: [1e-5; 2],
            allowance: Allowance::NONE,
            reach: 2e-5,
            counts,
            surfaces: [kind(kinds[0]), kind(kinds[1])],
            moved: (0..moved).map(diff).collect(),
            extra: Vec::new(),
            unresolved: Vec::new(),
            proved,
            worst: 0.0,
            work: 0,
        }
    }

    #[test]
    fn made_first_then_validity_then_bodies() {
        let same = [[1, 2, 3]; 2];
        let holds = comparison(Verdict::Holds, same, ["plane"; 2], 0, 2);
        let h = Bodies::Compared(&holds);
        assert_eq!(
            Standing::of(NOT_MADE, NOT_MADE, Bodies::PinUnread),
            Standing::Neither
        );
        assert_eq!(
            Standing::of(VALID, NOT_MADE, Bodies::PinUnread),
            Standing::ScxOnly
        );
        assert_eq!(
            Standing::of(NOT_MADE, VALID, Bodies::PinUnread),
            Standing::PinOnly
        );
        // a shown body's check failing on one side outranks the bodies
        assert_eq!(Standing::of(INVALID, VALID, h), Standing::Validity);
        assert_eq!(Standing::of(VALID, INVALID, h), Standing::Validity);
        assert_eq!(Standing::of(VALID, VALID, h), Standing::Agree);
        // both invalid: parity only
        assert_eq!(Standing::of(INVALID, INVALID, h), Standing::Agree);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::PinUnread),
            Standing::PinUnread
        );
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Failed),
            Standing::BodiesUndecided
        );
        let open = comparison(Verdict::Inconclusive, same, ["plane"; 2], 0, 1);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Compared(&open)),
            Standing::BodiesUndecided
        );
        let names: std::collections::BTreeSet<_> = Standing::ALL.iter().map(|s| s.name()).collect();
        assert_eq!(names.len(), Standing::ALL.len());
    }

    #[test]
    fn kinds_differ_only_with_every_edge_proved() {
        let same = [[1, 2, 3]; 2];
        let kinds = ["procedural", "nurbs"];
        // every edge proved one to one, counts equal, a kind differs
        let proved = comparison(Verdict::Fails, same, kinds, 0, 2);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Compared(&proved)),
            Standing::KindsDiffer
        );
        assert_eq!(edges(&proved), "proved");
        // t2 1218zzDM: the same lists, the work out before any pair was proved (budget 0): the
        // kinds fail first and leave the lists empty, but no edge was proved
        let none = comparison(Verdict::Fails, same, kinds, 0, 0);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Compared(&none)),
            Standing::BodiesDiffer
        );
        assert_eq!(edges(&none), "unresolved");
        let some = comparison(Verdict::Fails, same, kinds, 0, 1);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Compared(&some)),
            Standing::BodiesDiffer
        );
        // every edge proved, but the kinds the same: the fault is elsewhere
        let kinds_same = comparison(Verdict::Fails, same, ["nurbs"; 2], 0, 2);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Compared(&kinds_same)),
            Standing::BodiesDiffer
        );
        // an edge apart, or counts that differ, is a body that differs
        let moved = comparison(Verdict::Fails, same, kinds, 1, 1);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Compared(&moved)),
            Standing::BodiesDiffer
        );
        assert_eq!(edges(&moved), "unpaired");
        let counts = comparison(Verdict::Fails, [[1, 2, 3], [1, 2, 4]], kinds, 0, 2);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::Compared(&counts)),
            Standing::BodiesDiffer
        );
    }

    fn shape(verdict: Verdict) -> Shape {
        let layout = |faces, patches, splits, creases| Layout {
            faces,
            patches,
            splits,
            creases,
        };
        Shape {
            verdict,
            layouts: [layout(11, 11, 1, 28), layout(13, 11, 3, 28)],
            pieces: [30, 30],
            proved: if verdict == Verdict::Holds { 30 } else { 0 },
            lone_patches: [0, 0],
            unpaired: [Vec::new(), Vec::new()],
            work: 0,
        }
    }

    #[test]
    fn same_shape_split_only_where_the_lists_differ_and_the_shapes_hold() {
        // PF5926: the lists differ (counts), the shapes hold: same_shape_split
        let lists = comparison(
            Verdict::Fails,
            [[11, 29, 19], [13, 33, 21]],
            ["plane"; 2],
            2,
            0,
        );
        let same = shape(Verdict::Holds);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::SameShape(&lists, &same)),
            Standing::SameShapeSplit
        );
        // a shape that differs or is undecided leaves the lists' standing
        for v in [Verdict::Fails, Verdict::Inconclusive] {
            let other = shape(v);
            assert_eq!(
                Standing::of(VALID, VALID, Bodies::SameShape(&lists, &other)),
                Standing::BodiesDiffer
            );
        }
        // what was made and the checks still come first
        assert_eq!(
            Standing::of(INVALID, VALID, Bodies::SameShape(&lists, &same)),
            Standing::Validity
        );
        // lists that hold are agreement whatever the shape
        let holds = comparison(Verdict::Holds, [[1, 2, 3]; 2], ["plane"; 2], 0, 2);
        assert_eq!(
            Standing::of(VALID, VALID, Bodies::SameShape(&holds, &same)),
            Standing::Agree
        );
    }
}
