// Written for solidcorex. Apache-2.0.
//! Refuses to build the benchmarks against anything but the pin: the solidcore
//! checkout this crate links (`../../.scx-pin`, its path dependency) must be at commit
//! 64e70459923b47cfbd41c6f960c02b50163644c3 (or have the same `solidcore/` tree) with no change to a tracked or untracked file.
//! Reruns when the checkout's HEAD or index changes or a file under solidcore's crate
//! directory does (cargo scans a directory named by `rerun-if-changed` recursively).
//! Also writes the pin's `geom/krawczyk.rs` items, made public, for the Krawczyk benchmarks
//! ([`pin_krawczyk`]), and the pin's `bernstein_roots` with its helpers
//! ([`pin_bernstein_roots`]), and the pin's call-local spatial index for the box tree
//! benchmarks ([`pin_spatial`]).

use std::path::{Path, PathBuf};
use std::process::Command;

const PIN: &str = "64e70459923b47cfbd41c6f960c02b50163644c3";
/// The tree of `solidcore/` at [`PIN`]. A checkout rebuilt from the public mirror (CI) has a
/// different commit hash and this same tree, which is the same content.
const PIN_TREE: &str = "27fd2dcde439746a868877a571fcc6d3a6c1a7e5";

fn git(dir: &Path, args: &[&str]) -> Result<String, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(dir)
        .args(args)
        .output()
        .map_err(|e| format!("git {}: {e}", args.join(" ")))?;
    if !out.status.success() {
        return Err(format!(
            "git {} in {}: {}",
            args.join(" "),
            dir.display(),
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    String::from_utf8(out.stdout).map_err(|e| e.to_string())
}

fn check() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let pin = manifest.join("../../.scx-pin");
    // Rerun when the checkout moves or its index changes.
    for what in ["HEAD", "index"] {
        let path = git(&pin, &["rev-parse", "--git-path", what])?;
        let path = PathBuf::from(path.trim());
        let path = if path.is_absolute() {
            path
        } else {
            pin.join(path)
        };
        println!("cargo:rerun-if-changed={}", path.display());
    }
    println!(
        "cargo:rerun-if-changed={}",
        pin.join("solidcore/crates/solidcore").display()
    );
    let head = git(&pin, &["rev-parse", "HEAD"])?;
    if head.trim() != PIN {
        let tree = git(&pin, &["rev-parse", "HEAD:solidcore"])?;
        if tree.trim() != PIN_TREE {
            return Err(format!(
                "{} is at {}, not the pin {PIN} (nor the same solidcore/ tree {PIN_TREE})",
                pin.display(),
                head.trim()
            ));
        }
    }
    let dirty = git(&pin, &["status", "--porcelain"])?;
    if !dirty.trim().is_empty() {
        return Err(format!(
            "{} has changes; the pin must be clean:\n{dirty}",
            pin.display()
        ));
    }
    Ok(())
}

/// The pin's `geom/krawczyk.rs` with its items made public, for the benchmarks to call (they
/// are `pub(crate)` at the pin): written to `OUT_DIR/pin_krawczyk.rs` without its module
/// docs, its `use` lines (`scx_bench::pin` supplies the same names from the pin) and its tests.
/// Every other line is the pin's, unchanged.
fn pin_krawczyk() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let src =
        manifest.join("../../.scx-pin/solidcore/crates/solidcore-kernel/src/geom/krawczyk.rs");
    let text = std::fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?;
    let body = text.split("#[cfg(test)]").next().unwrap_or("");
    let out: Vec<String> = body
        .lines()
        .filter(|l| !l.starts_with("//!") && !l.starts_with("use "))
        .map(|l| l.replace("pub(crate) ", "pub "))
        .collect();
    let dir = PathBuf::from(std::env::var("OUT_DIR").map_err(|e| e.to_string())?);
    std::fs::write(dir.join("pin_krawczyk.rs"), out.join("\n")).map_err(|e| e.to_string())
}

/// The pin's `bernstein_value`, `bernstein_halves` and `bernstein_roots` (the last
/// `pub(crate)`, the helpers private, in `query/tangent_edge.rs`), made public, written to
/// `OUT_DIR/pin_bernstein_roots.rs`: the lines from the first one's doc to the item after
/// the last, unchanged but for the visibility. A marker not found once fails the build.
fn pin_bernstein_roots() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let src =
        manifest.join("../../.scx-pin/solidcore/crates/solidcore-kernel/src/query/tangent_edge.rs");
    let text = std::fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?;
    let (start, end) = (
        "/// The value at `s` of the polynomial with Bernstein coefficients",
        "/// The two uses' values at one point",
    );
    for marker in [start, end] {
        let found = text.matches(marker).count();
        if found != 1 {
            return Err(format!(
                "{}: `{marker}` occurs {found} times, not once",
                src.display()
            ));
        }
    }
    let body = text
        .split_once(start)
        .and_then(|(_, rest)| rest.split_once(end))
        .map_or("", |(body, _)| body);
    let body = format!("{start}{body}")
        .replace("pub(crate) fn ", "pub fn ")
        .replace("\nfn bernstein_", "\npub fn bernstein_");
    for name in ["bernstein_value", "bernstein_halves", "bernstein_roots"] {
        if !body.contains(&format!("pub fn {name}(")) {
            return Err(format!("{}: `{name}` not found", src.display()));
        }
    }
    let dir = PathBuf::from(std::env::var("OUT_DIR").map_err(|e| e.to_string())?);
    std::fs::write(dir.join("pin_bernstein_roots.rs"), body).map_err(|e| e.to_string())
}

/// The pin's `topology/brep/validation/spatial.rs` (`SpatialIndex`, the tree the pin's
/// validity checks and Boolean search with; `pub(crate)` there), made public, written to
/// `OUT_DIR/pin_spatial.rs` without its module docs, its `use` lines (`scx_bench::pin_spatial`
/// supplies the same names from the pin) and its tests. Every other line is the pin's,
/// unchanged.
fn pin_spatial() -> Result<(), String> {
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").map_err(|e| e.to_string())?);
    let src = manifest.join(
        "../../.scx-pin/solidcore/crates/solidcore-kernel/src/topology/brep/validation/spatial.rs",
    );
    let text = std::fs::read_to_string(&src).map_err(|e| format!("{}: {e}", src.display()))?;
    let body = text.split("#[cfg(test)]").next().unwrap_or("");
    let out: Vec<String> = body
        .lines()
        .filter(|l| !l.starts_with("//!") && !l.starts_with("use "))
        .map(|l| l.replace("pub(crate) ", "pub "))
        .collect();
    if !out.iter().any(|l| l.contains("pub struct SpatialIndex")) {
        return Err(format!("{}: `SpatialIndex` not found", src.display()));
    }
    let dir = PathBuf::from(std::env::var("OUT_DIR").map_err(|e| e.to_string())?);
    std::fs::write(dir.join("pin_spatial.rs"), out.join("\n")).map_err(|e| e.to_string())
}

fn main() -> std::process::ExitCode {
    match check()
        .and_then(|()| pin_krawczyk())
        .and_then(|()| pin_bernstein_roots())
        .and_then(|()| pin_spatial())
    {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("scx-bench build: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}
