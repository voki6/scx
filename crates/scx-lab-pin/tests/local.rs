// Written for solidcorex. Apache-2.0.
//! The viewer computes the comparison in-process (PF5889) through this library: for each
//! published case its line is the one `scx-lab-pin run CASE --mode M --check feature --bodies`
//! prints, the viewer's ask (its timings apart, on a line of their own).

#![allow(clippy::unwrap_used, clippy::panic)]

use std::path::PathBuf;
use std::process::Command;

use scx_lab::run::{Mode, Scope};
use scx_lab_pin::compare_point_asked;
use scx_lab_pin::view::Asks;

#[test]
fn the_librarys_comparison_is_the_programs_line() {
    let cases = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../scx-lab/cases");
    let list = std::fs::read_to_string(cases.join("published.txt")).unwrap();
    let names: Vec<&str> = list
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect();
    assert!(!names.is_empty());
    for name in names {
        let file = cases.join(format!("{name}.rhai"));
        let source = std::fs::read_to_string(&file).unwrap();
        for mode in [Mode::Prove, Mode::Sample] {
            let out = Command::new(env!("CARGO_BIN_EXE_scx-lab-pin"))
                .arg("run")
                .arg(&file)
                .args(["--mode", mode.name(), "--check", "feature", "--bodies"])
                .output()
                .unwrap();
            assert!(matches!(out.status.code(), Some(0 | 1)), "{name}: {out:?}");
            let program = String::from_utf8(out.stdout).unwrap();
            let here = compare_point_asked(
                &source,
                &scx_lab::Point::new(),
                mode,
                Scope::Feature,
                // `--bodies` asks the pin's own mesh too (PF5920)
                Asks {
                    pin_mesh: true,
                    scx_check: false,
                },
                &|| 0.0,
            )
            .unwrap()
            .json(true)
            .line();
            assert_eq!(here, program.trim_end(), "{name} {}", mode.name());
        }
    }
}
