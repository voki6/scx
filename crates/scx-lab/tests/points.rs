// Written for solidcorex. Apache-2.0.
//! Test points (PF5896): the check CI runs over every point of every published case, and the
//! runner's pass, regress and fixed cases on a cube.

use std::path::PathBuf;

use scx_lab::Point;
use scx_lab::case::Value;
use scx_lab::points::{
    Agreement, Answer, Expect, PointFile, Status, TestPoint, adopt, check, report_line,
};
use scx_lab::run::Mode;

fn cases_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("cases")
}

/// The names `published.txt` lists.
fn published() -> Vec<String> {
    let list = std::fs::read_to_string(cases_dir().join("published.txt"))
        .unwrap_or_else(|e| unreachable!("published.txt: {e}"));
    list.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

/// The points built at once: a lab host's cores, not more than this.
const THREADS: usize = 4;

/// Every point of every published case, built on scx and judged against its recorded
/// expectation (module docs of `scx_lab::points`). A regression fails; so does a known
/// failure that now matches the pin, until the points file is updated.
#[test]
fn every_point_of_every_published_case_holds() {
    let mut bad = Vec::new();
    let mut total = 0;
    for name in published() {
        let source = std::fs::read_to_string(cases_dir().join(format!("{name}.rhai")))
            .unwrap_or_else(|e| unreachable!("{name}.rhai: {e}"));
        let path = cases_dir().join(format!("{name}.points"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| {
            unreachable!("a published case has a points file: {name}.points: {e}")
        });
        let file = PointFile::parse(&text).unwrap_or_else(|e| unreachable!("{name}.points: {e}"));
        assert!(!file.points.is_empty(), "{name}.points holds no point");
        // the file is the writer's canonical text, so a diff of it is a diff of the points
        assert_eq!(
            file.to_text(),
            text,
            "{name}.points is not canonical: scx-lab points adopt rewrites it"
        );
        // each point on a thread of its own, a few at a time: the points are independent
        // builds and the file's cost is the sum of theirs
        let results = std::thread::scope(|scope| {
            let mut out = Vec::new();
            for batch in file.points.chunks(THREADS) {
                let handles: Vec<_> = batch
                    .iter()
                    .map(|p| {
                        let one = PointFile {
                            pin_commit: file.pin_commit.clone(),
                            points: vec![p.clone()],
                        };
                        let source = &source;
                        scope.spawn(move || check(source, &one))
                    })
                    .collect();
                for h in handles {
                    out.extend(h.join().unwrap_or_default());
                }
            }
            out
        });
        assert_eq!(
            results.len(),
            file.points.len(),
            "{name}: a point's thread died"
        );
        for c in results {
            total += 1;
            if !c.status.passes() {
                bad.push(format!("{name}: {}", report_line(&c)));
            }
        }
    }
    assert!(total > 0);
    assert!(
        bad.is_empty(),
        "{} of {total} test points do not hold:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

const CUBE: &str = "describe(\"cube\", \"a cube\");\n\
    let s = param(\"s\", 2.0, #{ min: 0.5, max: 4.0, unit: \"mm\" });\n\
    let k = choice(\"k\", \"a\", [\"a\", \"b\"]);\n\
    show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), s, s, s));";

fn cube_pin(s: f64) -> Answer {
    Answer {
        rank: 4,
        outcome: "clean".to_string(),
        not_made: None,
        volume: Some(s * s * s),
        area: Some(6.0 * s * s),
        counts: Some([6, 12, 8]),
    }
}

fn cube(name: &str, s: f64, pin: Answer, expect: Expect) -> TestPoint {
    let values: Point = [
        ("s".to_string(), Value::Num(s)),
        ("k".to_string(), Value::Text("a".to_string())),
        // the standard switch (PF5895) every case has
        ("nurbs".to_string(), Value::Text("off".to_string())),
    ]
    .into();
    TestPoint {
        name: name.to_string(),
        note: "a cube".to_string(),
        row: Some("PF5896".to_string()),
        signature: None,
        mode: Mode::Sample,
        values,
        pin,
        expect,
    }
}

fn file(points: Vec<TestPoint>) -> PointFile {
    PointFile {
        pin_commit: "6b3886e7c2".to_string(),
        points,
    }
}

fn statuses(f: &PointFile) -> Vec<(String, Status)> {
    check(CUBE, f)
        .into_iter()
        .map(|c| (c.name, c.status))
        .collect()
}

#[test]
fn the_runner_passes_a_point_that_matches_and_regresses_one_that_does_not() {
    // the cube at s = 2 has volume 8: the pin's answer 8 matches; a pin answer of 9 is one
    // scx has regressed from
    let f = file(vec![
        cube("same", 2.0, cube_pin(2.0), Expect::Match),
        cube(
            "off",
            2.0,
            Answer {
                volume: Some(9.0),
                ..cube_pin(2.0)
            },
            Expect::Match,
        ),
    ]);
    let s = statuses(&f);
    assert_eq!(s.first().map(|x| &x.1), Some(&Status::Holds), "{s:?}");
    assert!(
        matches!(s.get(1).map(|x| &x.1), Some(Status::Regressed(_))),
        "{s:?}"
    );
}

#[test]
fn a_known_failure_holds_until_it_matches_the_pin_and_then_fails_until_adopted() {
    // The pin builds the cube; the point records a failure scx no longer has (scx now builds
    // it and matches): fixed, which fails until the expectation is updated.
    let failure = Answer {
        rank: 0,
        outcome: "blend_trim".to_string(),
        not_made: Some((1, "refused".to_string(), "blend_trim".to_string())),
        volume: None,
        area: None,
        counts: None,
    };
    let f = file(vec![cube(
        "was_refused",
        2.0,
        cube_pin(2.0),
        Expect::Known(failure),
    )]);
    let checked = check(CUBE, &f);
    let Some(c) = checked.first() else {
        unreachable!()
    };
    assert_eq!(c.status, Status::Fixed(Agreement::Match));
    assert!(!c.status.passes());
    assert!(
        report_line(c).starts_with("fixed was_refused"),
        "{}",
        report_line(c)
    );
    // adopting it records the fix: the point now expects a match, keeps its row, and holds
    let after = adopt(&f, &checked);
    let Some(p) = after.points.first() else {
        unreachable!()
    };
    assert_eq!(
        (&p.expect, p.row.as_deref()),
        (&Expect::Match, Some("PF5896"))
    );
    assert!(statuses(&after).iter().all(|(_, s)| s.passes()));
    // and the adopted file reads back as written
    assert_eq!(PointFile::parse(&after.to_text()).as_ref(), Ok(&after));
}

#[test]
fn a_point_ahead_of_the_pin_holds_and_a_stale_point_is_named() {
    let pin_refuses = Answer {
        rank: 0,
        outcome: "NoRoom".to_string(),
        not_made: Some((1, "pin".to_string(), "NoRoom".to_string())),
        volume: None,
        area: None,
        counts: None,
    };
    // scx is ahead of a pin that refuses: an `ahead` point holds, a `match` point regresses
    let f = file(vec![
        cube("ahead", 2.0, pin_refuses.clone(), Expect::Ahead),
        cube("not_ahead", 2.0, pin_refuses, Expect::Match),
    ]);
    let s = statuses(&f);
    assert_eq!(s.first().map(|x| &x.1), Some(&Status::Holds), "{s:?}");
    assert!(
        matches!(s.get(1).map(|x| &x.1), Some(Status::Regressed(_))),
        "{s:?}"
    );
    // a parameter outside its range, one missing, one extra: stale, by name
    let mut out = cube("out", 2.0, cube_pin(2.0), Expect::Match);
    out.values.insert("s".to_string(), Value::Num(9.0));
    let mut missing = cube("missing", 2.0, cube_pin(2.0), Expect::Match);
    missing.values.remove("k");
    let mut extra = cube("extra", 2.0, cube_pin(2.0), Expect::Match);
    extra.values.insert("z".to_string(), Value::Num(1.0));
    let s = statuses(&file(vec![out, missing, extra]));
    for (i, what) in ["outside its range", "k is not given", "no parameter z"]
        .iter()
        .enumerate()
    {
        assert!(
            matches!(s.get(i).map(|x| &x.1), Some(Status::Stale(w)) if w.contains(what)),
            "{what}: {s:?}"
        );
    }
}
