// Written for solidcorex. Apache-2.0.
//! Test points (PF5896): the committed list of named points of a case, `cases/<case>.points`,
//! and the check CI runs over every point of every published case.
//!
//! A point is a *whole* point of the case's parameter space (every parameter's value, defaults
//! written out), a name, a note, the row (`PFxxxx`) it stands for where it stands for a known
//! bug, a cause signature (PF5894's, kept as an opaque token) and what is expected of it:
//!
//! - the pin's recorded answer ([`Answer`]: outcome, validity, volume, area, counts as
//!   information), taken at
//!   the pin commit the file's `pin` line names and refreshed on a repin
//!   (`scx-lab-pin points refresh`);
//! - scx's expected outcome ([`Expect`]): it `match`es the pin; it is `ahead` (scx builds a
//!   valid body where the pin refuses or is invalid: a pin bug, docs/12); or a `known` failure
//!   owned by a row, with scx's recorded answer.
//!
//! [`check`] runs a point on scx and judges it ([`Status`]). A regression fails, and so does a
//! known failure that now matches the pin ([`Status::Fixed`]) until the file is updated
//! (`scx-lab points adopt`), so a fix is credited and recorded in the commit that makes it.
//!
//! The file, line by line (a `#` line is a comment, blank lines and indentation are free):
//!
//! ```text
//! points 1
//! pin 6b3886e7c2
//!
//! point seam_near_corner
//!   note The seam 90% of the way to a corner.
//!   row PF5896
//!   signature round_refused_by_pin
//!   mode sample
//!   param cross face_near_corner
//!   param w 6.0
//!   pin {"area":..,"faces":..,"outcome":"clean","rank":4,"volume":..}
//!   expect ahead
//! ```
//!
//! A `known` point adds the row (`row`, required) and scx's recorded answer:
//! `expect known` then `scx {...}`. The writer ([`PointFile::to_text`]) is canonical: parsing
//! its text gives the file back and writing that gives the text back.

use std::collections::BTreeSet;

use crate::case::{Case, Point, Value};
use crate::json::Json;
use crate::run::{Mode, ModeReport};
use crate::script::load;

/// The format's version, the file's first line.
pub const VERSION: u32 = 1;

/// The most points one file holds, and the longest note: bounds on what is read.
pub const MOST_POINTS: usize = 256;
const MOST_NOTE: usize = 400;

/// The relative gap two volumes (or two areas) may differ by and still be one answer: 1e-4.
/// The kernels integrate to 1e-10 ([`crate::run`]) and the pin keeps its bodies to a
/// tolerance of 1e-5 mm. Measured at the published cases' points (PF5896, pin 6b3886e7c2) the
/// two agree on a volume to 1.6e-7 of it at the worst and on an area to 3.5e-5 (a small
/// square box's corner round), most points to 1e-9; the allowance is three times the worst
/// and still fails a missing or wrong blend, which moves a volume by 5e-4 of it
/// (`sphere_box_fillet` with and without its round). Counts are not compared: the pin splits
/// edges and faces its own way (13 faces against scx's 11 on the same body), a difference the
/// bodies' comparison (`scx-lab-pin run`) reports; they are recorded for information.
pub const MEASURE_GAP: f64 = 1e-4;

/// One kernel's answer at a point: what a point's pin line and known-failure line record.
#[derive(Debug, Clone, PartialEq)]
pub struct Answer {
    /// 0 not made, 1 invalid, 2 differs (scx's own expectations unmet), 3 warned, 4 clean.
    /// The pin's are 0, 1 and 4.
    pub rank: u8,
    /// The outcome's name: "clean", "warned", "differs", "invalid", or the error's name.
    pub outcome: String,
    /// Where it was not made: the node, the error's kind and its name.
    pub not_made: Option<(usize, String, String)>,
    /// The shown body's volume.
    pub volume: Option<f64>,
    /// The shown body's boundary area.
    pub area: Option<f64>,
    /// The shown body's faces, edges and vertices.
    pub counts: Option<[usize; 3]>,
}

impl Answer {
    /// scx's answer from a mode's report.
    #[must_use]
    pub fn of_scx(m: &ModeReport) -> Self {
        Self {
            rank: m.outcome.rank,
            outcome: m.outcome.name.clone(),
            not_made: m
                .not_made
                .as_ref()
                .map(|n| (n.node, n.kind.clone(), n.name.clone())),
            volume: m.volume.map(|v| v.0),
            area: m.area.map(|a| a.0),
            counts: m.counts,
        }
    }

    /// Whether a valid body was made (warned or clean).
    #[must_use]
    pub const fn valid(&self) -> bool {
        self.rank >= 3
    }

    /// The answer as one JSON object.
    #[must_use]
    pub fn json(&self) -> Json {
        let mut j = Json::obj()
            .with("outcome", self.outcome.as_str())
            .with("rank", u64::from(self.rank))
            .with("volume", self.volume)
            .with("area", self.area);
        if let Some((node, kind, name)) = &self.not_made {
            j = j
                .with("node", *node)
                .with("kind", kind.as_str())
                .with("name", name.as_str());
        }
        if let Some([f, e, v]) = self.counts {
            j = j.with("faces", f).with("edges", e).with("vertices", v);
        }
        j
    }

    /// An answer from its JSON object.
    ///
    /// # Errors
    ///
    /// What is missing or not of its type.
    pub fn from_json(j: &Json) -> Result<Self, String> {
        let text = |k: &str| {
            j.get(k)
                .and_then(Json::text)
                .map(str::to_string)
                .ok_or_else(|| format!("answer: no \"{k}\" text"))
        };
        let count = |k: &str| j.get(k).and_then(Json::count);
        let rank = count("rank")
            .and_then(|r| u8::try_from(r).ok())
            .filter(|r| *r <= 4)
            .ok_or("answer: \"rank\" is 0 to 4")?;
        let not_made = match (count("node"), j.get("kind"), j.get("name")) {
            (Some(n), Some(k), Some(name)) => Some((
                n,
                k.text().ok_or("answer: \"kind\" is text")?.to_string(),
                name.text().ok_or("answer: \"name\" is text")?.to_string(),
            )),
            (None, None, None) => None,
            _ => return Err("answer: \"node\", \"kind\" and \"name\" come together".to_string()),
        };
        let counts = match (count("faces"), count("edges"), count("vertices")) {
            (Some(f), Some(e), Some(v)) => Some([f, e, v]),
            (None, None, None) => None,
            _ => return Err("answer: \"faces\", \"edges\" and \"vertices\" come together".into()),
        };
        let num = |k: &str| match j.get(k) {
            None | Some(Json::Null) => Ok(None),
            Some(v) => v
                .num()
                .filter(|x| x.is_finite())
                .map(Some)
                .ok_or_else(|| format!("answer: \"{k}\" is a number")),
        };
        Ok(Self {
            rank,
            outcome: text("outcome")?,
            not_made,
            volume: num("volume")?,
            area: num("area")?,
            counts,
        })
    }
}

/// How far two answers agree.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Agreement {
    /// The same answer: both not made, both invalid, or both made and valid with the same
    /// volume and area (to [`MEASURE_GAP`]; counts are information).
    Match,
    /// scx made a valid body and the pin did not (not made, or invalid).
    Ahead,
    /// Anything else, in words.
    Differ(String),
}

/// Whether `a` is `b` to the lab's measures: within [`MEASURE_GAP`] of `b`'s magnitude.
fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= MEASURE_GAP * b.abs()
}

/// Compares scx's answer with the pin's.
#[must_use]
pub fn agreement(scx: &Answer, pin: &Answer) -> Agreement {
    match (scx.valid(), pin.valid()) {
        (false, true) => Agreement::Differ(format!(
            "scx: {} (rank {}), the pin made a valid body",
            scx.outcome, scx.rank
        )),
        (true, false) => Agreement::Ahead,
        (false, false) => {
            // neither made a valid body: the same kind of not-valid (refused or invalid)
            if (scx.rank == 0) == (pin.rank == 0) {
                Agreement::Match
            } else {
                Agreement::Differ(format!(
                    "scx: {} (rank {}), the pin: {} (rank {})",
                    scx.outcome, scx.rank, pin.outcome, pin.rank
                ))
            }
        }
        (true, true) => {
            for (what, a, b) in [
                ("volume", scx.volume, pin.volume),
                ("area", scx.area, pin.area),
            ] {
                match (a, b) {
                    (Some(a), Some(b)) if near(a, b) => {}
                    _ => {
                        return Agreement::Differ(format!(
                            "{what}: scx {a:?}, the pin {b:?} (the allowance is {MEASURE_GAP} of the pin's)"
                        ));
                    }
                }
            }
            Agreement::Match
        }
    }
}

/// What a point expects of scx.
#[derive(Debug, Clone, PartialEq)]
pub enum Expect {
    /// scx's answer matches the pin's.
    Match,
    /// scx builds a valid body where the pin does not (a pin bug).
    Ahead,
    /// A known failure, owned by the point's row: scx's answer is this one. It is a failure
    /// against the truth, usually one the pin does not share; where the pin refuses too, it
    /// is scx's refusal of what could be built (a beyond-pin row).
    Known(Answer),
}

impl Expect {
    /// Its word in the file.
    #[must_use]
    pub const fn word(&self) -> &'static str {
        match self {
            Self::Match => "match",
            Self::Ahead => "ahead",
            Self::Known(_) => "known",
        }
    }
}

/// One named test point.
#[derive(Debug, Clone, PartialEq)]
pub struct TestPoint {
    /// Its name: letters, digits and `_`, unique in the file.
    pub name: String,
    /// What it stands for, one line.
    pub note: String,
    /// The row (`PFxxxx`) it stands for, where it stands for a known bug.
    pub row: Option<String>,
    /// Its cause signature (PF5894), an opaque token.
    pub signature: Option<String>,
    /// The proof mode it is built under.
    pub mode: Mode,
    /// Every parameter's value.
    pub values: Point,
    /// The pin's recorded answer.
    pub pin: Answer,
    /// What scx is expected to do.
    pub expect: Expect,
}

/// A case's points file.
#[derive(Debug, Clone, PartialEq)]
pub struct PointFile {
    /// The pin commit the pin answers were recorded at.
    pub pin_commit: String,
    /// The points, in file order.
    pub points: Vec<TestPoint>,
}

/// A plain name: 1 to 64 of letters, digits and `_`.
fn plain(s: &str) -> bool {
    !s.is_empty() && s.len() <= 64 && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

/// A row id: `PF` and digits.
fn row_ok(s: &str) -> bool {
    s.strip_prefix("PF")
        .is_some_and(|d| !d.is_empty() && d.len() <= 9 && d.bytes().all(|b| b.is_ascii_digit()))
}

/// A commit: 7 to 40 hex digits.
fn sha_ok(s: &str) -> bool {
    (7..=40).contains(&s.len()) && s.bytes().all(|b| b.is_ascii_hexdigit())
}

fn value_of(s: &str) -> Value {
    s.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .map_or_else(|| Value::Text(s.to_string()), Value::Num)
}

/// A point being read: its fields as the lines give them.
#[derive(Default)]
struct Draft {
    line: usize,
    name: String,
    note: Option<String>,
    row: Option<String>,
    signature: Option<String>,
    mode: Option<Mode>,
    values: Point,
    pin: Option<Answer>,
    expect: Option<String>,
    scx: Option<Answer>,
}

impl Draft {
    fn finish(self) -> Result<TestPoint, String> {
        let at = |m: &str| format!("point {} (line {}): {m}", self.name, self.line);
        let pin = self.pin.clone().ok_or_else(|| at("no pin line"))?;
        let expect = match (self.expect.as_deref(), &self.scx) {
            (Some("match"), None) => Expect::Match,
            (Some("ahead"), None) => Expect::Ahead,
            (Some("known"), Some(a)) => Expect::Known(a.clone()),
            (Some("known"), None) => return Err(at("a known failure needs its scx line")),
            (Some("match" | "ahead"), Some(_)) => {
                return Err(at("a scx line is for a known failure only"));
            }
            (Some(w), _) => return Err(at(&format!("expect {w}: match, ahead or known"))),
            (None, _) => return Err(at("no expect line")),
        };
        if matches!(expect, Expect::Known(_)) && self.row.is_none() {
            return Err(at("a known failure is owned by a row: a row line"));
        }
        if self.values.is_empty() {
            return Err(at("no param lines (a point is every parameter's value)"));
        }
        Ok(TestPoint {
            note: self.note.ok_or_else(|| at("no note line"))?,
            row: self.row,
            signature: self.signature,
            mode: self.mode.unwrap_or(Mode::Sample),
            values: self.values,
            pin,
            expect,
            name: self.name,
        })
    }
}

impl PointFile {
    /// Reads a points file.
    ///
    /// # Errors
    ///
    /// The first line that is not of the format, or a point lacking a part, in words.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut version = false;
        let mut pin_commit: Option<String> = None;
        let mut points: Vec<TestPoint> = Vec::new();
        let mut names = BTreeSet::new();
        let mut cur: Option<Draft> = None;
        let mut flush = |d: Option<Draft>, points: &mut Vec<TestPoint>| -> Result<(), String> {
            if let Some(d) = d {
                if !names.insert(d.name.clone()) {
                    return Err(format!("line {}: point {} twice", d.line, d.name));
                }
                points.push(d.finish()?);
            }
            Ok(())
        };
        for (i, raw) in text.lines().enumerate() {
            let n = i + 1;
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let (key, rest) = line
                .split_once(' ')
                .map_or((line, ""), |(k, r)| (k, r.trim()));
            let bad = |m: &str| format!("line {n}: {m}");
            match (key, cur.as_mut()) {
                ("points", None) if !version => {
                    if rest != VERSION.to_string() {
                        return Err(bad(&format!("points {rest}: this reads version {VERSION}")));
                    }
                    version = true;
                }
                _ if !version => return Err(bad("the first line is `points 1`")),
                ("pin", None) => {
                    if pin_commit.is_some() || !sha_ok(rest) {
                        return Err(bad("`pin SHA` once, a commit of 7 to 40 hex digits"));
                    }
                    pin_commit = Some(rest.to_string());
                }
                ("point", _) => {
                    flush(cur.take(), &mut points)?;
                    if !plain(rest) {
                        return Err(bad("a point's name is letters, digits and _, 1 to 64"));
                    }
                    if points.len() >= MOST_POINTS {
                        return Err(bad(&format!("more than {MOST_POINTS} points")));
                    }
                    cur = Some(Draft {
                        line: n,
                        name: rest.to_string(),
                        ..Draft::default()
                    });
                }
                (_, None) => return Err(bad(&format!("{key}: outside a point"))),
                (k, Some(d)) => {
                    let once = |slot: bool| {
                        if slot {
                            Err(bad(&format!("{k} given twice")))
                        } else {
                            Ok(())
                        }
                    };
                    match k {
                        "note" => {
                            once(d.note.is_some())?;
                            if rest.is_empty() || rest.len() > MOST_NOTE {
                                return Err(bad(&format!("a note of 1 to {MOST_NOTE} bytes")));
                            }
                            d.note = Some(rest.to_string());
                        }
                        "row" => {
                            once(d.row.is_some())?;
                            if !row_ok(rest) {
                                return Err(bad("a row is PF and digits"));
                            }
                            d.row = Some(rest.to_string());
                        }
                        "signature" => {
                            once(d.signature.is_some())?;
                            if rest.is_empty() || rest.contains(char::is_whitespace) {
                                return Err(bad("a signature is one token"));
                            }
                            d.signature = Some(rest.to_string());
                        }
                        "mode" => {
                            once(d.mode.is_some())?;
                            d.mode = Some(Mode::named(rest).ok_or_else(|| bad("prove or sample"))?);
                        }
                        "param" => {
                            let (name, value) = rest
                                .split_once(' ')
                                .map(|(a, b)| (a, b.trim()))
                                .filter(|(a, b)| plain(a) && !b.is_empty())
                                .ok_or_else(|| bad("`param NAME VALUE`"))?;
                            if d.values.insert(name.to_string(), value_of(value)).is_some() {
                                return Err(bad(&format!("param {name} given twice")));
                            }
                        }
                        "pin" | "scx" => {
                            let slot = if k == "pin" { &mut d.pin } else { &mut d.scx };
                            once(slot.is_some())?;
                            let j = Json::parse(rest)
                                .map_err(|at| bad(&format!("{k}: not JSON (byte {at})")))?;
                            *slot = Some(Answer::from_json(&j).map_err(|e| bad(&e))?);
                        }
                        "expect" => {
                            once(d.expect.is_some())?;
                            d.expect = Some(rest.to_string());
                        }
                        other => return Err(bad(&format!("no line {other}"))),
                    }
                }
            }
        }
        flush(cur.take(), &mut points)?;
        if !version {
            return Err("empty: the first line is `points 1`".to_string());
        }
        Ok(Self {
            pin_commit: pin_commit.ok_or("no `pin SHA` line")?,
            points,
        })
    }

    /// The file's canonical text.
    #[must_use]
    pub fn to_text(&self) -> String {
        use std::fmt::Write as _;
        let mut out = format!("points {VERSION}\npin {}\n", self.pin_commit);
        for p in &self.points {
            let _ = write!(out, "\npoint {}\n  note {}\n", p.name, p.note);
            if let Some(r) = &p.row {
                let _ = writeln!(out, "  row {r}");
            }
            if let Some(s) = &p.signature {
                let _ = writeln!(out, "  signature {s}");
            }
            let _ = writeln!(out, "  mode {}", p.mode.name());
            for (k, v) in &p.values {
                let _ = writeln!(out, "  param {k} {}", v.text());
            }
            let _ = writeln!(out, "  pin {}", p.pin.json().line());
            let _ = writeln!(out, "  expect {}", p.expect.word());
            if let Expect::Known(a) = &p.expect {
                let _ = writeln!(out, "  scx {}", a.json().line());
            }
        }
        out
    }

    /// The point named `name`.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&TestPoint> {
        self.points.iter().find(|p| p.name == name)
    }
}

/// How a point stands.
#[derive(Debug, Clone, PartialEq)]
pub enum Status {
    /// scx's answer is the expected one.
    Holds,
    /// scx no longer does what was expected: the expected answer is not met (a `match` or
    /// `ahead` point that does not, or a known failure that is now a different one).
    Regressed(String),
    /// A known failure now matches the pin (or is ahead of it): the expectation is out of
    /// date and fails until the file is updated (`scx-lab points adopt`).
    Fixed(Agreement),
    /// The point cannot be run (a parameter missing or outside its range, the script not
    /// loading): the file is out of date with the case.
    Stale(String),
}

impl Status {
    /// Whether the point passes.
    #[must_use]
    pub const fn passes(&self) -> bool {
        matches!(self, Self::Holds)
    }

    /// Its word in a report.
    #[must_use]
    pub const fn word(&self) -> &'static str {
        match self {
            Self::Holds => "holds",
            Self::Regressed(_) => "regressed",
            Self::Fixed(_) => "fixed",
            Self::Stale(_) => "stale",
        }
    }
}

/// Where a point's values stand against the case's parameters: every parameter given, none
/// extra, each in its range. The case is the script's at its defaults.
///
/// # Errors
///
/// The first thing wrong, in words.
pub fn fits(case: &Case, values: &Point) -> Result<(), String> {
    fits_params(&case.params, values)
}

/// [`fits`] against a list of parameters (the viewer holds only these).
///
/// # Errors
///
/// The first thing wrong, in words.
pub fn fits_params(params: &[crate::case::Param], values: &Point) -> Result<(), String> {
    for p in params {
        match values.get(&p.name) {
            None => return Err(format!("parameter {} is not given", p.name)),
            Some(v) if !p.admits(v) => {
                return Err(format!("{} = {} is outside its range", p.name, v.text()));
            }
            Some(_) => {}
        }
    }
    if let Some(k) = values
        .keys()
        .find(|k| !params.iter().any(|p| &p.name == *k))
    {
        return Err(format!("the case has no parameter {k}"));
    }
    Ok(())
}

/// scx's answer at `p` (the case script `source` run at its values under its mode), or why it
/// cannot be run.
///
/// # Errors
///
/// The script's, or a value that does not fit the case.
pub fn scx_answer(source: &str, p: &TestPoint) -> Result<Answer, String> {
    let defaults = load(source, &Point::new()).map_err(|e| e.to_string())?;
    fits(&defaults, &p.values)?;
    let case = load(source, &p.values).map_err(|e| e.to_string())?;
    let report = crate::run::run(&case, &[p.mode]);
    report
        .modes
        .first()
        .map(Answer::of_scx)
        .ok_or_else(|| "no mode ran".to_string())
}

/// Judges scx's `answer` at `p` against the point's expectation.
#[must_use]
pub fn judge(p: &TestPoint, answer: &Answer) -> Status {
    let now = agreement(answer, &p.pin);
    match &p.expect {
        Expect::Match if now == Agreement::Match => Status::Holds,
        Expect::Ahead if now == Agreement::Ahead => Status::Holds,
        Expect::Match | Expect::Ahead => Status::Regressed(format!(
            "expected {}, now {}: scx {} (rank {}){}",
            p.expect.word(),
            match &now {
                Agreement::Match => "a match".to_string(),
                Agreement::Ahead => "ahead of the pin".to_string(),
                Agreement::Differ(w) => w.clone(),
            },
            answer.outcome,
            answer.rank,
            answer
                .not_made
                .as_ref()
                .map_or_else(String::new, |(n, k, name)| format!(
                    " at node {n}: {k} {name}"
                )),
        )),
        Expect::Known(was) => {
            // the failure as recorded holds, whether or not the pin fails there too (a refusal
            // the pin makes as well is still scx's failure to build the truth)
            if same_failure(answer, was) {
                Status::Holds
            } else if answer.valid() && !matches!(now, Agreement::Differ(_)) {
                Status::Fixed(now)
            } else {
                // another failure (another refusal, another wrong body) is not a fix
                Status::Regressed(format!(
                    "the known failure changed: was {}, now {} (rank {})",
                    describe(was),
                    describe(answer),
                    answer.rank
                ))
            }
        }
    }
}

/// An answer in a few words.
fn describe(a: &Answer) -> String {
    match &a.not_made {
        Some((n, k, name)) => format!("not made at node {n}: {k} {name}"),
        None => format!("{} (rank {})", a.outcome, a.rank),
    }
}

/// Whether `now` is the failure `was` records: the same outcome, rank and place, and the same
/// volume and area where it made a body.
fn same_failure(now: &Answer, was: &Answer) -> bool {
    let measure = |a: Option<f64>, b: Option<f64>| match (a, b) {
        (Some(a), Some(b)) => near(a, b),
        (None, None) => true,
        _ => false,
    };
    now.rank == was.rank
        && now.outcome == was.outcome
        && now.not_made == was.not_made
        && measure(now.volume, was.volume)
        && measure(now.area, was.area)
}

/// One point's result.
#[derive(Debug, Clone, PartialEq)]
pub struct Checked {
    /// The point's name.
    pub name: String,
    /// How it stands.
    pub status: Status,
    /// scx's answer, where it ran.
    pub answer: Option<Answer>,
}

/// Runs every point of `file` on scx (the case script `source`) and judges each.
#[must_use]
pub fn check(source: &str, file: &PointFile) -> Vec<Checked> {
    file.points
        .iter()
        .map(|p| match scx_answer(source, p) {
            Ok(a) => Checked {
                name: p.name.clone(),
                status: judge(p, &a),
                answer: Some(a),
            },
            Err(e) => Checked {
                name: p.name.clone(),
                status: Status::Stale(e),
                answer: None,
            },
        })
        .collect()
}

/// `file` with every [`Status::Fixed`] point of `checked` adopted: its expectation becomes
/// `match` (or `ahead`), the row it stands for kept. Other points are left as they are.
#[must_use]
pub fn adopt(file: &PointFile, checked: &[Checked]) -> PointFile {
    let mut out = file.clone();
    for p in &mut out.points {
        let fixed = checked.iter().find(|c| c.name == p.name).map(|c| &c.status);
        if let Some(Status::Fixed(a)) = fixed {
            p.expect = if *a == Agreement::Ahead {
                Expect::Ahead
            } else {
                Expect::Match
            };
        }
    }
    out
}

/// One line of a report: the point, how it stands, and why where it does not hold.
#[must_use]
pub fn report_line(c: &Checked) -> String {
    let why = match &c.status {
        Status::Holds => String::new(),
        Status::Regressed(w) | Status::Stale(w) => format!(": {w}"),
        Status::Fixed(a) => format!(
            ": now {}; update the expectation (scx-lab points adopt) so the fix is recorded",
            if *a == Agreement::Ahead {
                "ahead of the pin"
            } else {
                "a match with the pin"
            }
        ),
    };
    format!("{} {}{why}", c.status.word(), c.name)
}

/// A new point from the case at `values` (every parameter given or defaulted), with the pin's
/// `pin` answer: its expectation is what scx's answer and the pin's show, a known failure
/// needing `row`. With `known`, scx's answer is recorded as a known failure even where it is
/// the pin's own (both refuse a case that can be built).
///
/// # Errors
///
/// The values not fitting the case, a name not plain, or a failing answer with no row.
pub fn new_point(
    source: &str,
    name: &str,
    note: &str,
    row: Option<&str>,
    signature: Option<&str>,
    mode: Mode,
    values: &Point,
    pin: &Answer,
    known: bool,
) -> Result<TestPoint, String> {
    if !plain(name) {
        return Err("a point's name is letters, digits and _, 1 to 64".to_string());
    }
    let case = load(source, values).map_err(|e| e.to_string())?;
    let point = TestPoint {
        name: name.to_string(),
        note: note.to_string(),
        row: row.map(str::to_string),
        signature: signature.map(str::to_string),
        mode,
        values: case.point.clone(),
        pin: pin.clone(),
        expect: Expect::Match,
    };
    let answer = scx_answer(source, &point)?;
    if known && row.is_none() {
        return Err("a known failure is owned by a row: --row PFxxxx".to_string());
    }
    let expect = match agreement(&answer, pin) {
        _ if known => Expect::Known(answer),
        Agreement::Match => Expect::Match,
        Agreement::Ahead => Expect::Ahead,
        Agreement::Differ(_) if row.is_some() => Expect::Known(answer),
        Agreement::Differ(w) => {
            return Err(format!(
                "scx differs from the pin ({w}): a known failure needs --row PFxxxx"
            ));
        }
    };
    let out = TestPoint { expect, ..point };
    // the values must read back as they are written
    PointFile::parse(
        &PointFile {
            pin_commit: "0000000".to_string(),
            points: vec![out.clone()],
        }
        .to_text(),
    )?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{Agreement, Answer, Expect, PointFile, Status, TestPoint, judge};
    use crate::case::{Point, Value};
    use crate::run::Mode;

    fn clean(volume: f64) -> Answer {
        Answer {
            rank: 4,
            outcome: "clean".to_string(),
            not_made: None,
            volume: Some(volume),
            area: Some(100.0),
            counts: Some([6, 12, 8]),
        }
    }

    fn refused(node: usize, name: &str) -> Answer {
        Answer {
            rank: 0,
            outcome: name.to_string(),
            not_made: Some((node, "refused".to_string(), name.to_string())),
            volume: None,
            area: None,
            counts: None,
        }
    }

    fn point(pin: Answer, expect: Expect) -> TestPoint {
        let values: Point = [
            ("w".to_string(), Value::Num(6.0)),
            ("cross".to_string(), Value::Text("face_mid".to_string())),
        ]
        .into();
        TestPoint {
            name: "p".to_string(),
            note: "a note".to_string(),
            row: Some("PF5896".to_string()),
            signature: Some("sig_a".to_string()),
            mode: Mode::Sample,
            values,
            pin,
            expect,
        }
    }

    #[test]
    fn a_file_reads_back_as_written() {
        let f = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![
                point(clean(312.5), Expect::Match),
                TestPoint {
                    name: "q".to_string(),
                    row: None,
                    signature: None,
                    mode: Mode::Prove,
                    ..point(refused(3, "NoRoom"), Expect::Ahead)
                },
                TestPoint {
                    name: "r".to_string(),
                    ..point(clean(1.0 / 3.0), Expect::Known(refused(3, "blend_trim")))
                },
            ],
        };
        let text = f.to_text();
        let back = PointFile::parse(&text);
        assert_eq!(back.as_ref(), Ok(&f), "{text}");
        assert_eq!(back.map(|b| b.to_text()), Ok(text));
    }

    #[test]
    fn a_file_out_of_the_format_is_refused_by_line() {
        let ok = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![point(clean(1.0), Expect::Match)],
        }
        .to_text();
        assert!(PointFile::parse(&ok).is_ok());
        let cases = [
            ("a version", ok.replace("points 1", "points 2")),
            ("no pin commit", ok.replace("pin 6b3886e7c2\n", "")),
            ("a bad row", ok.replace("row PF5896", "row 5896")),
            ("no expect", ok.replace("  expect match\n", "")),
            (
                "no params",
                ok.replace("  param w 6.0\n", "")
                    .replace("  param cross face_mid\n", ""),
            ),
            (
                "a repeated param",
                ok.replace("  param w 6.0\n", "  param w 6.0\n  param w 7.0\n"),
            ),
            (
                "known without scx",
                ok.replace("expect match", "expect known"),
            ),
            (
                "a stray scx",
                format!("{ok}  scx {{\"outcome\":\"clean\",\"rank\":4}}\n"),
            ),
            ("an unknown line", format!("{ok}  colour red\n")),
            (
                "a repeated point",
                format!(
                    "{ok}{}",
                    ok.split_once("\npoint")
                        .map_or(String::new(), |(_, r)| format!("\npoint{r}"))
                ),
            ),
        ];
        for (what, text) in cases {
            assert!(PointFile::parse(&text).is_err(), "{what} read");
        }
        // a known failure needs the row that owns it
        let known = point(clean(1.0), Expect::Known(refused(3, "x")));
        let text = PointFile {
            pin_commit: "6b3886e7c2".to_string(),
            points: vec![TestPoint { row: None, ..known }],
        }
        .to_text();
        assert!(PointFile::parse(&text).is_err_and(|e| e.contains("owned by a row")));
    }

    #[test]
    fn answers_agree_as_a_pin_does() {
        assert_eq!(
            super::agreement(&clean(312.5), &clean(312.5)),
            Agreement::Match
        );
        // within the allowance, and beyond it
        assert_eq!(
            super::agreement(&clean(312.5 * 1.00005), &clean(312.5)),
            Agreement::Match
        );
        assert!(matches!(
            super::agreement(&clean(312.5 * 1.001), &clean(312.5)),
            Agreement::Differ(_)
        ));
        // counts are information: the pin splits faces and edges its own way
        let mut other = clean(312.5);
        other.counts = Some([7, 12, 8]);
        assert_eq!(super::agreement(&other, &clean(312.5)), Agreement::Match);
        let mut more_area = clean(312.5);
        more_area.area = Some(100.5);
        assert!(matches!(
            super::agreement(&more_area, &clean(312.5)),
            Agreement::Differ(_)
        ));
        // neither made
        assert_eq!(
            super::agreement(&refused(2, "a"), &refused(3, "b")),
            Agreement::Match
        );
        // scx builds where the pin refuses; the reverse
        assert_eq!(
            super::agreement(&clean(1.0), &refused(3, "NoRoom")),
            Agreement::Ahead
        );
        assert!(matches!(
            super::agreement(&refused(3, "x"), &clean(1.0)),
            Agreement::Differ(_)
        ));
    }

    #[test]
    fn a_point_passes_regresses_or_is_fixed() {
        // match: holds while scx matches, regresses when it refuses
        let m = point(clean(10.0), Expect::Match);
        assert_eq!(judge(&m, &clean(10.0)), Status::Holds);
        assert!(matches!(judge(&m, &refused(3, "x")), Status::Regressed(_)));
        assert!(matches!(judge(&m, &clean(11.0)), Status::Regressed(_)));
        // ahead: holds while the pin is behind
        let a = point(refused(3, "NoRoom"), Expect::Ahead);
        assert_eq!(judge(&a, &clean(1.0)), Status::Holds);
        assert!(matches!(judge(&a, &refused(3, "x")), Status::Regressed(_)));
        // known: holds on the same failure, regresses on another, and a match is a fix that
        // fails until the expectation is updated
        let k = point(clean(10.0), Expect::Known(refused(3, "blend_trim")));
        assert_eq!(judge(&k, &refused(3, "blend_trim")), Status::Holds);
        assert!(matches!(
            judge(&k, &refused(2, "blend_trim")),
            Status::Regressed(_)
        ));
        assert!(matches!(
            judge(&k, &refused(3, "other")),
            Status::Regressed(_)
        ));
        assert_eq!(judge(&k, &clean(10.0)), Status::Fixed(Agreement::Match));
        assert!(!judge(&k, &clean(10.0)).passes());
        // a refusal the pin makes too is still a known failure; building it is ahead of the pin
        let both = point(
            refused(3, "TooLarge"),
            Expect::Known(refused(3, "blend_via_setback")),
        );
        assert_eq!(
            judge(&both, &refused(3, "blend_via_setback")),
            Status::Holds
        );
        assert_eq!(judge(&both, &clean(1.0)), Status::Fixed(Agreement::Ahead));
        assert!(matches!(
            judge(&both, &refused(3, "other")),
            Status::Regressed(_)
        ));
    }
}
