// Written for solidcorex. Apache-2.0.
//! The command line's exit codes: 2 for no work or a usage error, never a pass on nothing.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::process::Command;

const NO_GATE: &str = "describe(\"cube\", \"a cube, no gate\");\n\
    show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0));";

/// Each call has its own folder: the tests run in parallel threads of one process, and a folder
/// named by the process alone was removed by one test while another's command read its file
/// (row PF5958: exit 2 from the plain `run`).
fn exit(args: &[&str]) -> (Option<i32>, Vec<u8>, String) {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("scx-lab-pin-cli-{}-{n}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("no_gate.rhai");
    std::fs::write(&file, NO_GATE).unwrap();
    let (cmd, rest) = args.split_first().unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_scx-lab-pin"))
        .arg(cmd)
        .arg(&file)
        .args(rest)
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    (
        out.status.code(),
        out.stdout,
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

/// A gate with no point is no work: exit 2 and nothing printed, not a pass on nothing.
#[test]
fn an_empty_gate_exits_2() {
    let (code, stdout, _) = exit(&["gate"]);
    assert_eq!(code, Some(2));
    assert!(stdout.is_empty(), "{}", String::from_utf8_lossy(&stdout));
}

/// Arguments a command does not take, or given twice, are usage errors.
#[test]
fn stray_and_repeated_arguments_exit_2() {
    assert_eq!(exit(&["gate", "s=3"]).0, Some(2));
    assert_eq!(
        exit(&["run", "--mode", "prove", "--mode", "sample"]).0,
        Some(2)
    );
}

/// `--timing` (row PF5877): the point's line exactly as without it, then one timing line
/// naming every part in seconds; the cube agrees on both kernels (exit 0).
#[test]
fn timing_is_a_line_of_its_own_after_the_unchanged_point() {
    let (code, plain, err) = exit(&["run"]);
    assert_eq!(
        code,
        Some(0),
        "{}\nstderr: {err}",
        String::from_utf8_lossy(&plain)
    );
    let (code, timed, err) = exit(&["run", "--timing"]);
    assert_eq!(code, Some(0), "stderr: {err}");
    let timed = String::from_utf8(timed).unwrap();
    let plain = String::from_utf8(plain).unwrap();
    let lines: Vec<&str> = timed.lines().collect();
    assert_eq!(lines.len(), 2, "{timed}");
    assert_eq!(Some(lines[0]), plain.lines().next());
    assert!(!lines[0].contains("timing"), "{}", lines[0]);
    let t = scx_lab::json::Json::parse(lines[1]).unwrap();
    let t = t.get("timing").unwrap();
    for k in [
        "scx_build_s",
        "scx_measure_s",
        "scx_check_s",
        "pin_build_s",
        "pin_check_s",
        "pin_measure_s",
        "pin_record_s",
        "compare_s",
        "total_s",
    ] {
        let s = t.get(k).and_then(scx_lab::json::Json::num);
        assert!(s.is_some_and(|s| s >= 0.0 && s.is_finite()), "{k}: {t:?}");
    }
}
