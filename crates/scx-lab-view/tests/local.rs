// Written for solidcorex. Apache-2.0.
//! The solidcore side computed in-process (PF5889, the `pin` feature): with no server and no
//! scx-lab-pin program, a published case's comparison comes from the viewer itself, natively
//! on the runner's thread and in the browser's worker (whose work, `job::serve`, is run here
//! natively), as the same JSON line scx-lab-pin prints (scx-lab-pin's tests/local.rs holds its
//! library's line to its program's).

#![cfg(feature = "pin")]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::time::Duration;

use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_view::CASES;
use scx_lab_view::job::{serve, serve_timed};
use scx_lab_view::pin::{PinRunner, Source, local_line, rows, side_of, source, timing_of};
use scx_lab_view::wire::{Ask, compared_of, pin_text, untimed};

/// Natively the viewer computes the solidcore side itself: no server is asked (none is
/// running here), and the answer is the comparison of the published case, with its time.
#[test]
fn a_published_case_is_compared_in_process_with_no_server() {
    if std::env::var_os("SCX_LAB_PIN").is_none() {
        assert_eq!(source(), Some(Source::Here));
    }
    let runner = PinRunner::new(|| {});
    for (i, (name, script)) in CASES.iter().enumerate() {
        let seq = i as u64 + 1;
        let want = local_line(script, &Point::new(), Mode::Sample, false).unwrap();
        runner.ask(
            seq,
            name,
            &(*script).into(),
            &Point::new(),
            Mode::Sample,
            false,
        );
        // at most 15 minutes, in 20 ms waits
        let mut waits = 0;
        let done = loop {
            if let Some(d) = runner.poll().pop() {
                break d;
            }
            waits += 1;
            assert!(waits < 45_000, "{name}: no answer");
            std::thread::sleep(Duration::from_millis(20));
        };
        assert_eq!(done.seq, seq);
        let got = done.side.unwrap_or_else(|e| panic!("{name}: {e}"));
        let expected = side_of(&want).unwrap();
        assert_eq!(rows(&got), rows(&expected), "{name}");
        assert_eq!(got.standing, expected.standing, "{name}");
        assert_eq!(got.check.as_deref(), Some("feature"), "{name}");
        assert!(got.scene.is_ok(), "{name}: {:?}", got.scene.err());
        // the solidcore view's Full source comes from the in-process route too (PF5920)
        assert!(
            got.view.full.is_ok(),
            "{name}: {:?}",
            got.view.full.as_ref().err()
        );
        assert!(got.took.is_some_and(|t| t > 0.0), "{name}: no time");
        assert!(
            got.timing
                .iter()
                .any(|(k, t)| k == "pin_build_s" && *t > 0.0),
            "{name}: {:?}",
            got.timing
        );
    }
}

/// The browser's comparing worker answers a comparison ask with the same line, numbered as
/// asked, and its timed answer carries the seconds apart from the line.
#[test]
fn the_workers_comparison_is_the_viewers_line() {
    let (name, script) = CASES[0];
    let ask = Ask {
        seq: 7,
        scope: Scope::Feature,
        case: 0,
        mode: Mode::Prove,
        point: Point::new(),
        source: None,
    };
    let want = local_line(script, &Point::new(), Mode::Prove, false).unwrap();
    let answer = serve(&pin_text(&ask));
    let (seq, line, timing) =
        compared_of(&answer).unwrap_or_else(|| panic!("{name}: {answer:.200}"));
    assert_eq!(seq, 7);
    // the line is the program's, to the byte; the timings come apart from it
    assert_eq!(line, want, "{name}");
    let stages: Vec<String> = timing_of(timing).into_iter().map(|(k, _)| k).collect();
    for k in [
        "scx_build_s",
        "scx_check_s",
        "pin_build_s",
        "pin_check_s",
        "pin_measure_s",
        "pin_record_s",
        "compare_s",
    ] {
        assert!(stages.iter().any(|s| s == k), "{name}: no {k} in {timing}");
    }
    let timed = serve_timed(&pin_text(&ask));
    let (took, rest) = untimed(&timed);
    assert!(took.is_some_and(|t| t > 0.0), "{name}");
    let (_, line, _) = compared_of(rest).unwrap();
    assert_eq!(line, want, "{name}");
}

/// A comparison ask for a case the worker does not have, or a script it refuses, is answered
/// as a failure with the ask's number (the page never waits on it).
#[test]
fn a_comparison_the_worker_cannot_run_fails_with_its_number() {
    let ask = Ask {
        seq: 3,
        scope: Scope::Feature,
        case: usize::MAX,
        mode: Mode::Sample,
        point: Point::new(),
        source: None,
    };
    let answer = serve(&pin_text(&ask));
    assert_eq!(
        scx_lab_view::wire::failed_of(&answer),
        Some((Some(3), "no such case".to_string()))
    );
    assert!(local_line("not a script (", &Point::new(), Mode::Sample, false).is_err());
}

/// Row PF5972: the worker compares the script the ask carries, not the bundled case of its
/// index. An edit to a bundled case (here its script replaced by another case's) is answered
/// with that script's line, which differs from the bundled case's; a script under a name the
/// worker does not bundle (no index) is compared too.
#[test]
fn the_worker_compares_the_edited_script_it_is_sent() {
    let [(bundled_name, bundled), (_, other), ..] = CASES else {
        panic!("two bundled cases needed");
    };
    let edited = format!("{other}\n// edited\n");
    let want = local_line(&edited, &Point::new(), Mode::Sample, false).unwrap();
    let bundled_line = local_line(bundled, &Point::new(), Mode::Sample, false).unwrap();
    assert_ne!(want, bundled_line, "{bundled_name}");
    for (seq, case) in [(11, 0), (12, usize::MAX)] {
        let ask = Ask {
            seq,
            scope: Scope::Feature,
            case,
            mode: Mode::Sample,
            point: Point::new(),
            source: Some(edited.clone()),
        };
        let answer = serve(&pin_text(&ask));
        let (got_seq, line, _) =
            compared_of(&answer).unwrap_or_else(|| panic!("case {case}: {answer:.200}"));
        assert_eq!(got_seq, seq);
        assert_eq!(line, want, "case {case}");
    }
}
