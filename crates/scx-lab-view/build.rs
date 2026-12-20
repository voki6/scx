// Written for solidcorex. Apache-2.0.
//! Bundles the lab's published case scripts into the viewer: the cases named in
//! `crates/scx-lab/cases/published.txt` (the list the lab server publishes and compares), in
//! its order. A case file not named there is never built in. Each named file must be a
//! regular file (never a link) of at most 1 MiB, its name plain and at most 64 long, at most
//! 64 cases.

use std::fmt::Write as _;
use std::path::PathBuf;
use std::{env, fs};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let here = PathBuf::from(env::var("CARGO_MANIFEST_DIR")?);
    let dir = here.join("../scx-lab/cases");
    let list = dir.join("published.txt");
    println!("cargo::rerun-if-changed={}", list.display());
    let mut cases: Vec<(String, PathBuf)> = Vec::new();
    for line in fs::read_to_string(&list)?.lines() {
        let name = line.trim();
        if name.is_empty() || name.starts_with('#') {
            continue;
        }
        let plain =
            name.len() <= 64 && name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_');
        if !plain || cases.iter().any(|(n, _)| n == name) {
            return Err(format!("published.txt: {name:?} is not a plain name, once").into());
        }
        let path = dir.join(format!("{name}.rhai"));
        let meta = fs::symlink_metadata(&path)?;
        if !meta.file_type().is_file() || meta.len() > 1 << 20 {
            return Err(format!("{name}.rhai: not a regular file of at most 1 MiB").into());
        }
        println!("cargo::rerun-if-changed={}", path.display());
        cases.push((name.to_string(), fs::canonicalize(&path)?));
    }
    if cases.is_empty() || cases.len() > 64 {
        return Err("published.txt: from 1 to 64 cases".into());
    }
    // each case's test points (PF5896), where it has a file: NAME.points beside the script
    let mut points: Vec<(String, PathBuf)> = Vec::new();
    for (name, _) in &cases {
        let path = dir.join(format!("{name}.points"));
        println!("cargo::rerun-if-changed={}", path.display());
        if let Ok(meta) = fs::symlink_metadata(&path) {
            if !meta.file_type().is_file() || meta.len() > 1 << 18 {
                return Err(format!("{name}.points: not a regular file of at most 256 KiB").into());
            }
            points.push((name.clone(), fs::canonicalize(&path)?));
        }
    }
    let mut out =
        String::from("/// The bundled cases: name and script, as published.txt lists them.\n");
    out.push_str("pub const CASES: &[(&str, &str)] = &[\n");
    for (name, path) in &cases {
        writeln!(
            out,
            "    ({name:?}, include_str!({:?})),",
            path.display().to_string()
        )?;
    }
    out.push_str("];\n");
    out.push_str(
        "/// The bundled test points files: case name and text, for the cases that have one.\n",
    );
    out.push_str("pub const POINTS: &[(&str, &str)] = &[\n");
    for (name, path) in &points {
        writeln!(
            out,
            "    ({name:?}, include_str!({:?})),",
            path.display().to_string()
        )?;
    }
    out.push_str("];\n");
    fs::write(PathBuf::from(env::var("OUT_DIR")?).join("cases.rs"), out)?;
    Ok(())
}
