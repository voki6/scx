// Written for solidcorex. Apache-2.0.
//! The pin's side of test points (PF5896): the pin's recorded answer at each point of a case's
//! points file, taken and refreshed here (the lab itself never links the pin), and new points
//! made from what both kernels do.
//!
//! `scx-lab-pin points refresh CASE.rhai FILE.points --pin SHA` rebuilds each point on the
//! pinned solidcore and rewrites its pin answer and the file's pin commit (after a repin);
//! `scx-lab-pin points add CASE.rhai FILE.points NAME [k=v ...] [--note T] [--row PFxxxx]
//! [--signature S] [--mode M] --pin SHA` appends a point at the values (the rest at their
//! defaults), its expectation what scx does against the pin's answer.

use scx_lab::Point;
use scx_lab::points::{Answer, PointFile, TestPoint, new_point};
use scx_lab::run::Mode;

use crate::side::{self, PinRun};

/// The pin's answer from its run: valid is rank 4, a check that failed or could not run 1,
/// not made 0; the volume and area are the pin's own, the counts those of its own record.
#[must_use]
pub fn answer_of_pin(p: &PinRun) -> Answer {
    Answer {
        rank: p.outcome.rank,
        outcome: p.outcome.name.clone(),
        not_made: p
            .not_made
            .as_ref()
            .map(|n| (n.node, n.kind.clone(), n.name.clone())),
        volume: p.volume.as_ref().and_then(|v| v.as_ref().ok().copied()),
        area: p.area.as_ref().and_then(|a| a.as_ref().ok().copied()),
        counts: p.counts,
    }
}

/// The pin's answer for the case `source` at `values`.
///
/// # Errors
///
/// The script's, at those values.
pub fn pin_answer(source: &str, values: &Point) -> Result<Answer, String> {
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    Ok(answer_of_pin(&side::run(&case, &|| 0.0)))
}

/// `file` with every point's pin answer rebuilt on the pin, and the file's pin commit `sha`.
/// Returns the file and a line per point saying whether its answer changed.
///
/// # Errors
///
/// A point's values not fitting the case.
pub fn refresh(
    source: &str,
    file: &PointFile,
    sha: &str,
) -> Result<(PointFile, Vec<String>), String> {
    let mut out = file.clone();
    out.pin_commit = sha.to_string();
    let mut lines = Vec::new();
    for p in &mut out.points {
        let answer = pin_answer(source, &p.values).map_err(|e| format!("{}: {e}", p.name))?;
        lines.push(format!(
            "{} {}",
            p.name,
            if answer == p.pin {
                "unchanged"
            } else {
                "changed"
            }
        ));
        p.pin = answer;
    }
    Ok((out, lines))
}

/// A new point at `values`, built on both kernels.
///
/// # Errors
///
/// As [`new_point`]; a name already in the file.
#[allow(clippy::too_many_arguments)]
pub fn add(
    source: &str,
    file: &mut PointFile,
    name: &str,
    note: &str,
    row: Option<&str>,
    signature: Option<&str>,
    mode: Mode,
    values: &Point,
    known: bool,
) -> Result<TestPoint, String> {
    if file.get(name).is_some() {
        return Err(format!("point {name} is already in the file"));
    }
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    let pin = pin_answer(source, &case.point)?;
    let p = new_point(
        source, name, note, row, signature, mode, values, &pin, known,
    )?;
    file.points.push(p.clone());
    Ok(p)
}
