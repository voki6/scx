// Written for solidcorex. Apache-2.0.
//! `scx-lab`: the case lab's command line.
//!
//! ```text
//! scx-lab params CASE.rhai                         the parameters, sweeps and proposed pins
//! scx-lab run CASE.rhai [k=v ...] [--mode M]       one point, one JSON line
//! scx-lab sweep CASE.rhai [--sweep NAME] [--mode M]  every grid point, JSON Lines
//! scx-lab gate CASE.rhai [--mode M]                the points proposed for pinning, JSON Lines
//! scx-lab record CASE.rhai [k=v ...] --mode prove|sample --sha SHA --approved WHO --out FILE.pin [--tol MM]
//!                                                  (--tol: an extra allowance over the two bodies'
//!                                                  resolutions summed, 0 unless given)
//!                                                  pin a point a person approved in the viewer
//! scx-lab compare FILE.pin                         rebuild a pin and compare, one JSON line
//! scx-lab compare-all [DIR]                        every pin under DIR (baselines/)
//! scx-lab points check CASE.rhai FILE.points       every test point of a case on scx, judged (PF5896)
//! scx-lab points adopt CASE.rhai FILE.points       rewrite the points of known failures that now
//!                                                  match the pin, so the fix is recorded
//! ```
//!
//! `M` is prove, sample or both (both). No clock: a report gives the work charged, the
//! same on every machine (time a run from outside it).
//! `run`, `sweep` and `gate` exit 1 when a point is below clean; `compare` and `compare-all`
//! exit 1 when a rebuild does not hold. The case script of a pin is found from the lab
//! crate's directory (the pin's `script:` line).

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use scx_lab::case::{Range, Value};
use scx_lab::json::Json;
use scx_lab::pin::{Allowance, Pin};
use scx_lab::{Mode, Point, sweep};

#[derive(Default)]
struct Options {
    modes: Vec<Mode>,
    sweep: Option<String>,
    sha: Option<String>,
    approved: Option<String>,
    out: Option<PathBuf>,
    tol: Option<Allowance>,
    point: Point,
}

fn options(args: &[String]) -> Result<Options, String> {
    let mut o = Options {
        modes: Mode::BOTH.to_vec(),
        ..Options::default()
    };
    let mut it = args.iter();
    let next = |it: &mut std::slice::Iter<'_, String>, what: &str| {
        it.next().cloned().ok_or_else(|| format!("{what}: a value"))
    };
    while let Some(a) = it.next() {
        match a.as_str() {
            "--mode" => {
                let m = next(&mut it, "--mode")?;
                o.modes = match m.as_str() {
                    "both" => Mode::BOTH.to_vec(),
                    m => vec![Mode::named(m).ok_or_else(|| format!("--mode: {m}"))?],
                }
            }
            "--sweep" => o.sweep = Some(next(&mut it, "--sweep")?),
            "--sha" => o.sha = Some(next(&mut it, "--sha")?),
            "--approved" => o.approved = Some(next(&mut it, "--approved")?),
            "--out" => o.out = Some(PathBuf::from(next(&mut it, "--out")?)),
            "--tol" => {
                let t = next(&mut it, "--tol")?;
                o.tol = Some(Allowance::parse(&t).ok_or("--tol: a finite length, 0 or more")?);
            }
            kv => {
                let (k, v) = kv.split_once('=').ok_or_else(|| format!("not k=v: {kv}"))?;
                let v = v
                    .parse::<f64>()
                    .map_or_else(|_| Value::Text(v.to_string()), Value::Num);
                o.point.insert(k.to_string(), v);
            }
        }
    }
    Ok(o)
}

fn params(source: &str) -> Result<String, String> {
    let case = scx_lab::load(source, &Point::new()).map_err(|e| e.to_string())?;
    let params = case
        .params
        .iter()
        .map(|p| {
            let j = Json::obj()
                .with("name", p.name.as_str())
                .with("default", p.default.text());
            match &p.range {
                Range::Number { min, max, unit } => j
                    .with("min", *min)
                    .with("max", *max)
                    .with("unit", unit.as_str()),
                Range::Choice(o) => j.with("options", o.clone()),
            }
        })
        .collect::<Vec<_>>();
    let sweeps = case
        .sweeps
        .iter()
        .map(|s| {
            Json::obj()
                .with("name", s.name.as_str())
                .with("points", s.size())
        })
        .collect::<Vec<_>>();
    let gates = case.gates.iter().map(sweep::key).collect::<Vec<_>>();
    Ok(Json::obj()
        .with("case", case.name.as_str())
        .with("about", case.about.as_str())
        .with("params", params)
        .with("sweeps", sweeps)
        .with("gates", gates)
        .line())
}

/// The lab crate's directory: pins name their scripts from it.
fn lab_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// The script's path as a pin names it: from the lab crate's directory where it lies under
/// it, else as given.
fn script_name(file: &str) -> String {
    let given = Path::new(file);
    let abs = std::fs::canonicalize(given).unwrap_or_else(|_| given.to_path_buf());
    let root = std::fs::canonicalize(lab_root()).unwrap_or_else(|_| lab_root());
    abs.strip_prefix(&root)
        .map_or_else(|_| file.to_string(), |p| p.to_string_lossy().into_owned())
}

/// One pin rebuilt and compared: its JSON line and whether it holds.
fn compare_one(path: &Path) -> (String, bool) {
    let text = std::fs::read_to_string(path);
    let result = text
        .map_err(|e| e.to_string())
        .and_then(|t| Pin::parse(&t).map_err(|e| e.to_string()))
        .and_then(|pin| sweep::rebuild(&lab_root(), &pin).map(|c| (pin, c)));
    let j = Json::obj().with("pin", path.to_string_lossy().into_owned());
    match result {
        Ok((pin, c)) => {
            let holds = c.holds();
            let j = j
                .with("case", pin.case.as_str())
                .with("params", scx_lab::run::point_json(&pin.point))
                .with("mode", pin.mode.name())
                .with("recorded_sha", pin.sha.as_str())
                .with("comparison", c.json());
            (j.line(), holds)
        }
        Err(e) => (j.with("holds", false).with("error", e).line(), false),
    }
}

/// `points check|adopt CASE.rhai FILE.points`: true when every point holds (after an adopt,
/// when every point holds as it now reads).
fn points_cmd(rest: &[String]) -> Result<bool, String> {
    use scx_lab::points::{PointFile, adopt, check, report_line};
    let usage = "usage: scx-lab points check|adopt CASE.rhai FILE.points";
    let [sub, case, file] = rest else {
        return Err(usage.to_string());
    };
    let source = std::fs::read_to_string(case).map_err(|e| format!("{case}: {e}"))?;
    let text = std::fs::read_to_string(file).map_err(|e| format!("{file}: {e}"))?;
    let parsed = PointFile::parse(&text).map_err(|e| format!("{file}: {e}"))?;
    let checked = check(&source, &parsed);
    for c in &checked {
        println!("{}", report_line(c));
    }
    match sub.as_str() {
        "check" => Ok(checked.iter().all(|c| c.status.passes())),
        "adopt" => {
            let after = adopt(&parsed, &checked);
            std::fs::write(file, after.to_text()).map_err(|e| format!("{file}: {e}"))?;
            Ok(checked.iter().all(|c| {
                c.status.passes() || matches!(c.status, scx_lab::points::Status::Fixed(_))
            }))
        }
        _ => Err(usage.to_string()),
    }
}

fn main_() -> Result<bool, String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = "usage: scx-lab params|run|sweep|gate|record CASE.rhai [k=v ...] [options] | compare FILE.pin | compare-all [DIR]";
    let (cmd, rest) = args.split_first().ok_or(usage)?;
    match cmd.as_str() {
        "compare" => {
            let file = rest.first().ok_or(usage)?;
            let (line, holds) = compare_one(Path::new(file));
            println!("{line}");
            return Ok(holds);
        }
        "compare-all" => {
            let dir = rest
                .first()
                .map_or_else(|| lab_root().join("baselines"), PathBuf::from);
            let mut all = true;
            for p in sweep::pin_files(&dir)? {
                let (line, holds) = compare_one(&p);
                println!("{line}");
                all &= holds;
            }
            return Ok(all);
        }
        "points" => return points_cmd(rest),
        _ => {}
    }
    let (file, rest) = rest.split_first().ok_or(usage)?;
    let source = std::fs::read_to_string(file).map_err(|e| format!("{file}: {e}"))?;
    let o = options(rest)?;
    let grid;
    let points: Box<dyn Iterator<Item = Point>> = match cmd.as_str() {
        "params" => {
            println!("{}", params(&source)?);
            return Ok(true);
        }
        "record" => {
            let ([mode], Some(sha), Some(approved), Some(out)) =
                (o.modes.as_slice(), &o.sha, &o.approved, &o.out)
            else {
                return Err("record: --mode prove|sample, --sha, --approved and --out".to_string());
            };
            let pin = sweep::record(
                &source,
                &script_name(file),
                &o.point,
                *mode,
                sha,
                approved,
                o.tol.unwrap_or(Allowance::NONE),
            )?;
            let text = pin.to_text().map_err(|e| e.to_string())?;
            std::fs::write(out, text).map_err(|e| format!("{}: {e}", out.display()))?;
            println!(
                "{}",
                Json::obj()
                    .with("pinned", out.to_string_lossy().into_owned())
                    .line()
            );
            return Ok(true);
        }
        "run" => Box::new(std::iter::once(o.point.clone())),
        "sweep" => {
            grid = sweep::grid(&source, o.sweep.as_deref()).map_err(|e| e.to_string())?;
            Box::new(grid.points())
        }
        "gate" => Box::new(
            sweep::gate_points(&source)
                .map_err(|e| e.to_string())?
                .into_iter(),
        ),
        other => return Err(format!("no command {other}")),
    };
    let mut all_clean = true;
    // streamed: each point is run and printed before the next is made
    for p in points {
        let r = sweep::point(&source, &p, &o.modes).map_err(|e| e.to_string())?;
        println!("{}", r.json().line());
        all_clean &= r.rank() == 4;
    }
    Ok(all_clean)
}

fn main() -> ExitCode {
    match main_() {
        Ok(true) => ExitCode::SUCCESS,
        // Ran, and some point is below clean or a pin does not hold: the lines say which.
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("scx-lab: {e}");
            ExitCode::from(2)
        }
    }
}
