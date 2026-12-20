// Written for solidcorex. Apache-2.0.
//! Repository checks, run as `cargo xtask <command>`:
//!
//! - `layers`: every workspace crate is listed in `layers.txt`, and a library depends
//!   (normal, build or dev) only on libraries listed above it and on the external crates
//!   `layers.txt` `[external]` names (none today). The differential-test crates may
//!   depend on any library, alone on the pinned solidcore (`solidcore`, `solidcore-record`,
//!   `solidcore-convert`, `solidcore-step`, `solidcore-ops`, `cad-values`, `solidcore-tess`) and on the `[difftest-external]` crates as
//!   dev-dependencies only; tool crates depend on no
//!   workspace crate. The test-kit crates (`[testkit]`) may depend on any library, are
//!   depended on only as a dev-dependency (by a library, difftest or bench crate), and say
//!   `publish = false` in their own manifest. The benchmark crates (`[bench]`) may depend on
//!   any library and on the pinned solidcore, on a test kit as a dev-dependency, and alone on
//!   the external crates `[bench-external]` names (criterion, gungraun), as dev-dependencies only;
//!   nothing depends on them, and they say `publish = false`.
//! - `headers`: every `.rs` file under `crates/` and `xtask/` opens with a derivation
//!   header (`Moved from solidcore ...` or `Derived from solidcore ...` `at commit <pin>`,
//!   its `Upstream record` and its `Changes:`) or says it was written for solidcorex. For
//!   a derivation header, each named pin file must exist at the pin (`git show PIN:path`
//!   in the pinned checkout `../sc-wt/scx-pin`) and its own upstream record
//!   must appear word for word in the quoted record.
//! - `pin`: the pinned checkout is at the pin commit with no change (the difftest
//!   crate's build script refuses to build otherwise).
//! - `bodydiff`: the normalised body diff (`xtask/bodydiff.py`) of every derived file
//!   against its pin files; each fn that differs, is only here, or (unless the move was
//!   partial) is only at the pin must be named in the header's `Changes:`; a file written
//!   for solidcorex may hold no fn body of the pin.
//! - `cov`: region coverage of the moved libraries (crate names, default every library) while
//!   the differential suite runs (`xtask/cov.sh`, written under `target/cov/`).
//! - `movecheck`: the standing steps of a move, in order: `pin`, `layers`, `headers`,
//!   `bodydiff`, `cov`.
//! - `conflicts`: fails when a tracked file holds a merge-conflict marker line (`<<<<<<<`,
//!   `=======` or `>>>>>>>` at the start of a line, then a space or the line's end).
//! - `fast`: the `conflicts` check, then `cargo fmt --check` of every member and `rustfmt
//!   --check` of the crates outside the workspace, clippy with warnings denied (the default
//!   members, then the difftest crate), `layers`, the lints of the crates outside the workspace,
//!   `headers`, the tier-1 tests (each crate's test targets as `cargo test -p <crate>` selects
//!   them, for each crate named, default every library and test kit) and xtask's. Nothing in
//!   it compiles or needs the pin: the recorder and the bench crate, which link it, are their
//!   own workspaces (80 QK14), built by CI's bench-compile job. The tests run under `cargo nextest run`, every test of every crate in one
//!   pool over all cores, then the doctests under `cargo test --doc`; without nextest, they fall
//!   back to `cargo test` with a warning.
//! - `tests --no-run`: build every test binary of the selection and run none (CI, when the same tree
//!   already passed; it keeps the build disks current).
//! - `lint` and `tests [crate ... | --except crate ...]`: the two halves of `fast`, which CI runs
//!   as separate jobs (`tests` shards by crate; `--except` takes the rest, with xtask's
//!   tests, so named shards and one `--except` shard together run all of `fast`).
//! - `lint-static`: `lint` without cargo: the conflicts check, rustfmt over the crates outside the
//!   workspace, layers, their lints, headers and the source lints. CI's light lanes run it (a change
//!   only to the case lab or its viewer, `.github/scripts/ci_lane.py`), where `lint` is not run.
//! - `diff [--changed-since REV]`: the differential suite (`cargo nextest run -p scx-difftest`,
//!   or `cargo test` with a warning when nextest is missing). With
//!   `--changed-since`, the three slow tests (`SLOW_DIFF`, minutes each) run only when a file
//!   changed since `REV` (the working tree against it) is one their subject can change:
//!   `scx-algo`, `scx-nurbs`, `scx-nurbs-surface`, `scx-num`, `scx-testkit` (their exact
//!   references), the difftest crate's files for them and the manifests. The skipped tests are
//!   named in the output; CI runs every test every push.
//! - `corpus fetch | verify [prefix ...]`: the STEP corpus (research 74 §7): every file of
//!   `corpus/manifest.tsv`, checked by SHA-256 and size, under the directory `SCX_CORPUS_CACHE`
//!   names. Never committed. Details in `xtask/src/corpus.rs`.
//! - `bench`: build the benchmarks in the bench profile without running them (`cargo bench
//!   --manifest-path crates/scx-bench/Cargo.toml --no-run`, with the pin checked out); docs/02-testing.md says how to run them.
//!
//! - `api [--check | --snippets]`: the public API reference, `docs/api/` and the index in
//!   `docs/11-api.md`, generated between markers from the library sources (`api.rs`).
//! - `sampled-ledger [--check]`: the Sampled tier's ledger (04 §1, 12-01), each owed proof with
//!   the pin function it follows, every site that gives it and every `built sampled` count row,
//!   generated between markers in `docs/05-status.md` (`ledger.rs`). `lint` checks that the code
//!   says all of it for every kind, not that the block is current (`--check`, outside the gate).
//! - `warm-target prepare|seal --target DIR`: let CI reuse the `target/` directory a disk carries from main,
//!   marking only the files that differ from the tree it was built from (`warm_target.rs`).
//! - `test-list [crate ...]`: rewrite `tests/all.rs`, the one test program of a big crate, from its
//!   `tests/` directory (`test_programs.rs`); `lint` fails on a test file it does not list.
//! - `located`: the `lint` rule alone that an error naming a place implements
//!   `scx_brep::Located` (PF5415, `located_lint.rs`).
//! - `solidcore-bugs`: slugs used in code or documents with no entry in the catalogue of
//!   solidcore's bugs (`docs/12-solidcore-bugs.md`), and entries nothing names (`bugs.rs`). Run
//!   by hand, outside the gate.
//! - `parity-table --sha SHA --out DIR [--counts DIR] [--outcomes DIR] [--pf-map FILE]`: every
//!   recorded pin case in one group (same, scx better, a gap, both refuse, ...) from the difftest
//!   suites' count files; `--diff OLD NEW` lists the cases that moved (`parity.rs`). By hand.
//!
//! The manifests are read line by line, which is enough for the plain manifests this
//! repository writes. The one dependency is `syn` (with `proc-macro2` and `quote`), for `api`,
//! as `layers.txt` `[tool-external]` allows.

mod api;
mod bugs;
mod corpus;
mod display_lint;
mod json;
mod ledger;
mod located_lint;
mod parity;
mod pin_cases;
mod pin_ledger;
mod sc_calls;
mod site_lint;
mod test_programs;
mod value_lint;
mod warm_target;

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};

/// The solidcore commit every moved file derives from.
const PIN: &str = "03e16c9ee766de5b9b1ced845e5149d62ff493b8";
/// The tree of `solidcore/` at [`PIN`]. A checkout rebuilt from the public mirror (CI) has a
/// different commit hash and this same tree, which is the same content.
const PIN_TREE: &str = "c5c43059c99ed6b4d36e5ddf2c76dcb1992848ab";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let root = match workspace_root() {
        Ok(r) => r,
        Err(e) => return fail(&e),
    };
    let result = match args.first().map(String::as_str) {
        Some("layers") => layers(&root),
        Some("headers") => headers(&root),
        Some("pin") => pin(&root),
        Some("link-pin") => link_pin(&root, args.get(1..).unwrap_or(&[])),
        Some("sync-pin-cases") => sync_pin_cases(&root, args.get(1..).unwrap_or(&[])),
        Some("sync-sc-calls") => sc_calls::run(&root, args.get(1..).unwrap_or(&[])),
        Some("bodydiff") => bodydiff(&root),
        Some("cov") => cov(&root, args.get(1..).unwrap_or(&[])),
        Some("movecheck") => movecheck(&root, args.get(1..).unwrap_or(&[])),
        Some("conflicts") => conflicts(&root),
        Some("fast") => fast(&root, args.get(1..).unwrap_or(&[])),
        Some("lint") => lint(&root),
        Some("lint-static") => lint_static(&root),
        Some("diff") => diff(&root, args.get(1..).unwrap_or(&[])),
        Some("tests") => tests(&root, args.get(1..).unwrap_or(&[]), false),
        Some("bench") => bench(&root),
        Some("corpus") => corpus::run(&root, args.get(1..).unwrap_or(&[])),
        Some("api") => api::run(&root, args.get(1..).unwrap_or(&[])),
        Some("sampled-ledger") => ledger::run(&root, args.get(1..).unwrap_or(&[])),
        Some("pin-ledger") => pin_ledger::run(&root, args.get(1..).unwrap_or(&[])),
        Some("solidcore-bugs") => bugs::run(&root),
        Some("located") => located_lint::check(&root),
        Some("parity-table") => parity::run(&root, args.get(1..).unwrap_or(&[])),
        Some("warm-target") => warm_target::run(&root, args.get(1..).unwrap_or(&[])),
        Some("test-list") => test_programs::run(&root, args.get(1..).unwrap_or(&[])),
        _ => Err("usage: cargo xtask <layers | headers | pin | link-pin [dir] | sync-pin-cases [--pin dir] [--check] | sync-sc-calls <dir | --check> | bodydiff | cov [crate ...] | movecheck [crate ...] | conflicts | fast [crate ...] | lint | lint-static | diff [--changed-since rev] | tests [crate ... | --except crate ...] | bench | corpus <fetch | verify> [prefix ...] | api [--check | --snippets] | sampled-ledger [--check] | pin-ledger <--check pin-dir | --list pin-dir | --list-scx> | solidcore-bugs | located | parity-table --sha SHA --out DIR [--counts DIR] [--outcomes DIR] [--pf-map FILE] | parity-table --diff OLD NEW | test-list [crate ...] | warm-target <prepare --target DIR [--writer] | seal --target DIR>>".to_string()),
    };
    match result {
        Ok(msg) => {
            println!("{msg}");
            ExitCode::SUCCESS
        }
        Err(e) => fail(&e),
    }
}

fn fail(e: &str) -> ExitCode {
    eprintln!("xtask: {e}");
    ExitCode::FAILURE
}

/// The directory above `xtask/`.
fn workspace_root() -> Result<PathBuf, String> {
    let here = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    here.parent()
        .map(Path::to_path_buf)
        .ok_or_else(|| "no workspace root above xtask".to_string())
}

fn read(path: &Path) -> Result<String, String> {
    fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))
}

// ---- layers ------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Role {
    /// A library at this position, 0 the lowest.
    Library(usize),
    Difftest,
    /// Test support: references and generators, never published, a dev-dependency only.
    Testkit,
    /// Benchmarks against the pin: criterion and gungraun as dev-dependencies, never published.
    Bench,
    /// The case lab (PF5698): scripted cases, the runner, sweeps and viewers. May depend on
    /// any library and on the `[lab-external]` crates as normal dependencies, and on a test
    /// kit for its tests; nothing depends on it; never published.
    Lab,
    /// The case lab's solidcore comparison (PF5730): what a lab crate may depend on and the
    /// pinned solidcore; nothing depends on it; never published.
    LabPin,
    Tool,
}

/// The table a dependency is listed in.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Normal,
    Dev,
    Build,
}

/// What `layers` reads from a member's manifest.
#[derive(Debug, Default)]
struct Manifest {
    name: Option<String>,
    /// Every dependency, by crate name (a rename's `package`), with its table.
    deps: Vec<(String, Kind)>,
    /// `[package] publish`, as written (`None` when absent).
    publish: Option<String>,
}

/// `layers.txt`: the crates in order and the external crates libraries may use.
struct Layers {
    roles: Vec<(String, Role)>,
    /// `[external]`: crates outside the workspace a library or tool may depend on
    /// (empty today).
    external: Vec<String>,
    /// `[bench-external]`: crates outside the workspace a bench crate alone may use, as a
    /// dev-dependency only (the timing harness).
    bench_external: Vec<String>,
    /// `[difftest-external]`: crates outside the workspace a difftest crate alone may use,
    /// as a dev-dependency only (the corpus record readers).
    difftest_external: Vec<String>,
    /// `[tool-external]`: crates outside the workspace a tool crate alone may use, as a normal
    /// dependency (the source parser of `cargo xtask api`).
    tool_external: Vec<String>,
    /// `[lab-external]`: crates outside the workspace a lab crate alone may use, as a normal
    /// dependency (the case scripts' interpreter).
    lab_external: Vec<String>,
    /// `[family]`: the feature-family libraries (07 "Feature crates", research 89). Each is
    /// also listed in the library order; none may depend on another in this list.
    family: Vec<String>,
    /// `[base]`: the libraries an application may link without scx's topology, modelling or
    /// file crates (PF1668). Each is also listed in the library order; each depends only on
    /// others in this list, and on a test kit as a dev-dependency: no other workspace crate
    /// and no crate outside the workspace.
    base: Vec<String>,
}

/// `cargo xtask bench`: every benchmark target built in the bench profile, none run.
fn bench(root: &Path) -> Result<String, String> {
    cargo(
        root,
        &[
            "bench",
            "--manifest-path",
            "crates/scx-bench/Cargo.toml",
            "--no-run",
        ],
    )?;
    Ok("bench: built".to_string())
}

/// The crates the differential and bench crates may (alone) depend on: the pinned
/// solidcore, its record crate (the Part 21 reader `scx-p21` is compared with), and its
/// conversion and STEP reader (the healer count over STEP files, `examples/heal_count`), and
/// its application operations (the step-7 difftest `t_slice7` sets them beside scx's entries),
/// and its kernel-neutral values (`cad-values`), which its record types re-export, and its
/// display mesher (`solidcore-tess`, the case lab's solidcore view draws the pin's own mesh).
const PINNED: &[&str] = &[
    "solidcore",
    "solidcore-record",
    "solidcore-convert",
    "solidcore-step",
    "solidcore-ops",
    "cad-values",
    "solidcore-tess",
];

/// The difftest crates that build without the pin (80 QK14): they read the pin's recorded
/// answers, and only the recorder (`scx-pin-record`) links the pinned crates. A library
/// never depends on a pinned crate either, so their whole build graph is pin-free.
const PIN_FREE: &[&str] = &["scx-difftest"];

fn layer_roles(root: &Path) -> Result<Layers, String> {
    parse_layers(&read(&root.join("layers.txt"))?)
}

fn parse_layers(text: &str) -> Result<Layers, String> {
    let mut section = String::new();
    let mut out: Vec<(String, Role)> = Vec::new();
    let mut external = Vec::new();
    let mut bench_external = Vec::new();
    let mut difftest_external = Vec::new();
    let mut tool_external = Vec::new();
    let mut lab_external = Vec::new();
    let mut family: Vec<String> = Vec::new();
    let mut base: Vec<String> = Vec::new();
    let mut libs = 0;
    for line in text.lines() {
        let line = strip_comment(line).trim();
        if line.is_empty() {
            continue;
        }
        if let Some(s) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            s.clone_into(&mut section);
            continue;
        }
        let role = match section.as_str() {
            "" => {
                libs += 1;
                Role::Library(libs - 1)
            }
            "difftest" => Role::Difftest,
            "testkit" => Role::Testkit,
            "bench" => Role::Bench,
            "lab" => Role::Lab,
            "lab-pin" => Role::LabPin,
            "tool" => Role::Tool,
            "external" | "bench-external" | "difftest-external" | "tool-external"
            | "lab-external" => {
                if PINNED.contains(&line) {
                    return Err(format!(
                        "layers.txt: [{section}] may not name {line} \
                         (only the difftest, bench and lab-pin crates use it)"
                    ));
                }
                match section.as_str() {
                    "external" => external.push(line.to_string()),
                    "bench-external" => bench_external.push(line.to_string()),
                    "tool-external" => tool_external.push(line.to_string()),
                    "lab-external" => lab_external.push(line.to_string()),
                    _ => difftest_external.push(line.to_string()),
                }
                continue;
            }
            "family" => {
                if family.iter().any(|f| f == line) {
                    return Err(format!("layers.txt [family] lists {line} twice"));
                }
                family.push(line.to_string());
                continue;
            }
            "base" => {
                if base.iter().any(|b| b == line) {
                    return Err(format!("layers.txt [base] lists {line} twice"));
                }
                base.push(line.to_string());
                continue;
            }
            other => return Err(format!("layers.txt: unknown section [{other}]")),
        };
        if out.iter().any(|(n, _)| n == line) {
            return Err(format!("layers.txt lists {line} twice"));
        }
        out.push((line.to_string(), role));
    }
    Ok(Layers {
        roles: out,
        external,
        bench_external,
        difftest_external,
        tool_external,
        lab_external,
        family,
        base,
    })
}

/// A line without its `#` comment; a `#` inside a quoted string is kept.
fn strip_comment(line: &str) -> &str {
    let mut quoted = false;
    let mut escaped = false;
    for (i, c) in line.char_indices() {
        match c {
            '\\' if quoted && !escaped => {
                escaped = true;
                continue;
            }
            '"' if !escaped => quoted = !quoted,
            '#' if !quoted => return line.get(..i).unwrap_or(line),
            _ => {}
        }
        escaped = false;
    }
    line
}

/// The `members = [...]` of the workspace manifest.
fn workspace_members(root: &Path) -> Result<Vec<String>, String> {
    manifest_list(&read(&root.join("Cargo.toml"))?, "members")?
        .ok_or_else(|| "Cargo.toml has no workspace members".to_string())
}

/// The `exclude = [...]` of the workspace manifest: the crates that are their own workspaces
/// because they link the pinned solidcore (80 QK14), so that no build of the workspace
/// compiles or needs the pin checkout.
fn own_workspaces(root: &Path) -> Result<Vec<String>, String> {
    // `.scx-pin`, the link to the pin checkout, is excluded too (so cargo does not take the pin's
    // crates for members of this workspace) but is not one of ours: the pin is not linted.
    let mut dirs = manifest_list(&read(&root.join("Cargo.toml"))?, "exclude")?.unwrap_or_default();
    dirs.retain(|d| !d.starts_with('.'));
    Ok(dirs)
}

/// The list a top-level `key = [...]` of a manifest holds, or `None` without one.
fn manifest_list(text: &str, key: &str) -> Result<Option<Vec<String>>, String> {
    let Some(start) = text.find(&format!("\n{key}")) else {
        return Ok(None);
    };
    let rest = text.get(start..).unwrap_or("");
    let open = rest.find('[').ok_or_else(|| format!("{key} has no list"))?;
    let close = rest
        .find(']')
        .ok_or_else(|| format!("{key} list is not closed"))?;
    let list = rest.get(open + 1..close).unwrap_or("");
    let members: Vec<String> = list
        .lines()
        .map(strip_comment)
        .collect::<Vec<_>>()
        .join(",")
        .split(',')
        .map(|s| s.trim().trim_matches('"').to_string())
        .filter(|s| !s.is_empty())
        .collect();
    if let Some(glob) = members.iter().find(|m| m.contains(['*', '?', '['])) {
        return Err(format!(
            "Cargo.toml: workspace {key} entry `{glob}` is a glob; xtask reads the list literally, so list each crate"
        ));
    }
    Ok(Some(members))
}

/// The lint tables of a manifest whose header starts with `prefix` (`workspace.lints.` in the
/// root, `lints.` in a crate), each entry as `table: line` with the prefix dropped and
/// comments and blank lines skipped.
fn lint_entries(text: &str, prefix: &str) -> Vec<String> {
    let mut table: Option<String> = None;
    let mut out = Vec::new();
    for raw in text.lines() {
        let line = strip_comment(raw).trim();
        if line.is_empty() {
            continue;
        }
        if let Some(h) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            table = h.strip_prefix(prefix).map(str::to_string);
            continue;
        }
        if let Some(tab) = &table {
            out.push(format!("{tab}: {line}"));
        }
    }
    out
}

/// Each crate outside the workspace (`exclude`) is its own workspace and lints with copies
/// of the workspace's lints, entry for entry.
fn own_workspace_lints(root: &Path) -> Result<String, String> {
    let want = lint_entries(&read(&root.join("Cargo.toml"))?, "workspace.lints.");
    let mut bad = String::new();
    let own = own_workspaces(root)?;
    for dir in &own {
        let text = read(&root.join(dir).join("Cargo.toml"))?;
        if !text.lines().any(|l| l.trim() == "[workspace]") {
            let _ = writeln!(bad, "{dir}/Cargo.toml has no `[workspace]` table");
        }
        if lint_entries(&text, "lints.") != want {
            let _ = writeln!(
                bad,
                "{dir}/Cargo.toml: its `[lints.*]` are not the workspace's `[workspace.lints.*]`"
            );
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "own workspaces: {} crates, the workspace's lints",
            own.len()
        ))
    } else {
        Err(format!("own workspaces:\n{bad}"))
    }
}

/// A member's package name, the crate names it depends on (every dependency table) and
/// its `publish` setting.
fn manifest_deps(manifest: &str) -> Manifest {
    let mut section = String::new();
    let mut out = Manifest::default();
    let kind_of = |section: &str| {
        if section.contains("dev-dependencies") {
            Kind::Dev
        } else if section.contains("build-dependencies") {
            Kind::Build
        } else {
            Kind::Normal
        }
    };
    for raw in manifest.lines() {
        let line = strip_comment(raw).trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with('[') {
            section = line.trim_matches(|c| c == '[' || c == ']').to_string();
            // `[dependencies.foo]`: the first table that matches, as `dependencies.` is
            // inside the other two.
            let table = ["dev-dependencies.", "build-dependencies.", "dependencies."]
                .into_iter()
                .find_map(|t| section.find(t).map(|pos| pos + t.len()));
            if let Some(dep) = table.and_then(|start| section.get(start..)) {
                out.deps
                    .push((dep.trim_matches('"').to_string(), kind_of(&section)));
            }
            continue;
        }
        let Some((key, value)) = line.split_once('=') else {
            continue;
        };
        let key = key.trim();
        if section == "package" && key == "name" {
            out.name = Some(value.trim().trim_matches('"').to_string());
        }
        if section == "package" && key == "publish" {
            out.publish = Some(value.trim().to_string());
        }
        if section.ends_with("dependencies") {
            let dep = key.split('.').next().unwrap_or(key).trim_matches('"');
            let renamed = value
                .split_once("package")
                .and_then(|(_, p)| p.split('"').nth(1))
                .map(str::to_string);
            out.deps.push((
                renamed.unwrap_or_else(|| dep.to_string()),
                kind_of(&section),
            ));
        }
    }
    out
}

fn layers(root: &Path) -> Result<String, String> {
    let layers = layer_roles(root)?;
    let mut crates = Vec::new();
    let mut errors = String::new();
    let members = workspace_members(root)?;
    for member in members.iter().chain(&own_workspaces(root)?) {
        let text = read(&root.join(member).join("Cargo.toml"))?;
        let manifest = manifest_deps(&text);
        let Some(name) = manifest.name.as_deref() else {
            return Err(format!("{member}/Cargo.toml has no package name"));
        };
        // A workspace member never links the pin (80 QK14): only the crates outside the
        // workspace do, so no build of the workspace needs the pin checkout.
        if members.contains(member) {
            for (dep, _) in &manifest.deps {
                if PINNED.contains(&dep.as_str()) {
                    let _ = writeln!(
                        errors,
                        "{name} may not depend on {dep} (a workspace member builds without \
                         the pin; the crates that link it are their own workspaces, `exclude`)"
                    );
                }
            }
        }
        crates.push(manifest);
    }
    errors.push_str(&check_layers(&layers, &crates));
    let mut magics: Vec<(String, String)> = Vec::new();
    for member in &members {
        let src = root.join(member).join("src");
        if !src.is_dir() {
            continue;
        }
        let mut files = Vec::new();
        rust_files(&src, &mut files)?;
        for file in files {
            for m in magics_in(&read(&file)?) {
                magics.push((m, format!("{member}/src")));
            }
        }
    }
    errors.push_str(&check_magics(&magics));
    if errors.is_empty() {
        Ok(format!(
            "layers: {} crates in order, {} record headers each owned once",
            crates.len(),
            magics.len()
        ))
    } else {
        Err(format!("layers:\n{errors}"))
    }
}

/// Every breach of the order, one per line (empty when there is none). A library depends
/// only on libraries above it in `layers.txt` and on crates `[external]` names; the
/// difftest crates also on the libraries, the pinned solidcore and (as dev-dependencies)
/// `[difftest-external]` crates; a bench crate on the
/// libraries, the pinned solidcore and (as dev-dependencies) `[bench-external]` crates; a
/// test kit on the libraries; a tool on no workspace crate and only on `[external]` and
/// (as normal dependencies) `[tool-external]` crates.
/// A test kit is a dev-dependency only (of a library, difftest or bench crate); nothing
/// depends on a bench crate. Neither is ever published. A `[family]` crate is a library and
/// depends (in any table) on no other `[family]` crate: a user takes one feature family
/// without the others (research 89, R2). A `[base]` crate is a library and depends only on
/// other `[base]` crates, and on a test kit as a dev-dependency (PF1668): an application
/// links it without scx's topology, modelling or file crates or any crate outside scx.
fn check_layers(layers: &Layers, crates: &[Manifest]) -> String {
    let role_of = |n: &str| layers.roles.iter().find(|(m, _)| m == n).map(|(_, r)| *r);
    let names: Vec<&str> = crates.iter().filter_map(|m| m.name.as_deref()).collect();
    let mut errors = String::new();
    for manifest in crates {
        let Some(name) = manifest.name.as_deref() else {
            continue;
        };
        let Some(role) = role_of(name) else {
            let _ = writeln!(errors, "{name} is not listed in layers.txt");
            continue;
        };
        if matches!(role, Role::Testkit | Role::Bench | Role::Lab | Role::LabPin)
            && manifest.publish.as_deref() != Some("false")
        {
            let what = match role {
                Role::Testkit => "a test kit",
                Role::Lab | Role::LabPin => "a lab crate",
                _ => "a bench crate",
            };
            let _ = writeln!(
                errors,
                "{name} is {what}: its manifest must say `publish = false`"
            );
        }
        let is_family = |n: &str| layers.family.iter().any(|f| f == n);
        let is_base = |n: &str| layers.base.iter().any(|b| b == n);
        for (dep, kind) in &manifest.deps {
            if is_base(name)
                && !is_base(dep)
                && !(*kind == Kind::Dev && role_of(dep) == Some(Role::Testkit))
            {
                let _ = writeln!(
                    errors,
                    "{name} may not depend on {dep} (a [base] crate depends only on other \
                     [base] crates, and on a test kit as a dev-dependency: an application \
                     links it without scx's topology, modelling or file crates)"
                );
                continue;
            }
            if is_family(name) && is_family(dep) {
                let _ = writeln!(
                    errors,
                    "{name} may not depend on {dep} (both are feature families: a family \
                     depends on core crates only)"
                );
                continue;
            }
            let ok = if names.contains(&dep.as_str()) {
                match (role, role_of(dep)) {
                    (Role::Library(me), Some(Role::Library(it))) => it < me,
                    // The lab's viewer is built on the lab's library (PF5698).
                    (
                        Role::Difftest | Role::Testkit | Role::Bench | Role::Lab | Role::LabPin,
                        Some(Role::Library(_)),
                    )
                    | (Role::Lab | Role::LabPin, Some(Role::Lab)) => true,
                    // The lab's viewer computes the comparison in-process (PF5889).
                    (Role::LabPin, Some(Role::LabPin)) => name == "scx-lab-view",
                    (
                        Role::Library(_) | Role::Difftest | Role::Bench | Role::Lab | Role::LabPin,
                        Some(Role::Testkit),
                    ) => *kind == Kind::Dev,
                    _ => false,
                }
            } else if PINNED.contains(&dep.as_str()) {
                matches!(role, Role::Difftest | Role::Bench | Role::LabPin)
                    && !PIN_FREE.contains(&name)
            } else if layers.external.iter().any(|e| e == dep) {
                true
            } else if role == Role::Tool {
                *kind == Kind::Normal && layers.tool_external.iter().any(|e| e == dep)
            } else if role == Role::Difftest {
                *kind == Kind::Dev && layers.difftest_external.iter().any(|e| e == dep)
            } else if matches!(role, Role::Lab | Role::LabPin) {
                *kind == Kind::Normal && layers.lab_external.iter().any(|e| e == dep)
            } else {
                role == Role::Bench
                    && *kind == Kind::Dev
                    && layers.bench_external.iter().any(|e| e == dep)
            };
            if !ok {
                let why = if role_of(dep) == Some(Role::Testkit) {
                    " (a test kit is a dev-dependency of a library, difftest or bench crate only)"
                } else if names.contains(&dep.as_str()) {
                    ""
                } else if PINNED.contains(&dep.as_str()) && PIN_FREE.contains(&name) {
                    " (it builds without the pin: only scx-pin-record links the pinned solidcore)"
                } else if PINNED.contains(&dep.as_str()) {
                    " (only the difftest, bench and lab-pin crates may use the pinned solidcore)"
                } else if layers.bench_external.iter().any(|e| e == dep) {
                    " (a [bench-external] crate is a dev-dependency of a bench crate only)"
                } else if layers.difftest_external.iter().any(|e| e == dep) {
                    " (a [difftest-external] crate is a dev-dependency of a difftest crate only)"
                } else if layers.tool_external.iter().any(|e| e == dep) {
                    " (a [tool-external] crate is a normal dependency of a tool crate only)"
                } else if layers.lab_external.iter().any(|e| e == dep) {
                    " (a [lab-external] crate is a normal dependency of a lab crate only)"
                } else {
                    " (an external crate not in layers.txt [external])"
                };
                let _ = writeln!(errors, "{name} may not depend on {dep}{why}");
            }
        }
    }
    for (listed, _) in &layers.roles {
        if !names.contains(&listed.as_str()) {
            let _ = writeln!(errors, "layers.txt lists {listed}, not a workspace crate");
        }
    }
    for f in &layers.family {
        if !matches!(role_of(f), Some(Role::Library(_))) {
            let _ = writeln!(errors, "layers.txt [family] lists {f}, not a library");
        }
    }
    for b in &layers.base {
        if !matches!(role_of(b), Some(Role::Library(_))) {
            let _ = writeln!(errors, "layers.txt [base] lists {b}, not a library");
        }
    }
    errors
}

/// The record headers a source file declares: each `Magic::new(*b"....")`'s four letters, on a
/// line that is not a comment.
fn magics_in(text: &str) -> Vec<String> {
    const OPEN: &str = "Magic::new(*b\"";
    text.lines()
        .filter(|line| !line.trim_start().starts_with("//"))
        .flat_map(|line| {
            line.match_indices(OPEN)
                .filter_map(|(i, _)| line.get(i + OPEN.len()..i + OPEN.len() + 4))
        })
        .map(str::to_string)
        .collect()
}

/// Each record header is declared by one crate source only, once (07 "Feature crates": every
/// crate owns its header, and no two crates share one), so a record names the crate that
/// reads it. `magics` are (header, where) pairs.
fn check_magics(magics: &[(String, String)]) -> String {
    let mut errors = String::new();
    for (i, (m, at)) in magics.iter().enumerate() {
        if let Some((_, first)) = magics.iter().take(i).find(|(n, _)| n == m) {
            let _ = writeln!(
                errors,
                "record header {m} is declared in {first} and in {at}"
            );
        }
    }
    errors
}

// ---- headers -----------------------------------------------------------------------

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    let entries = fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    for entry in entries {
        let path = entry.map_err(|e| e.to_string())?.path();
        let skip = path
            .file_name()
            .is_some_and(|n| n == "target" || n.to_string_lossy().starts_with('.'));
        if skip {
            continue;
        }
        if path.is_dir() {
            rust_files(&path, out)?;
        } else if path.extension().is_some_and(|e| e == "rs") {
            out.push(path);
        }
    }
    Ok(())
}

/// The plain `//` comment lines a file opens with (not `//!` or `///`).
fn opening_comment(text: &str) -> String {
    text.lines()
        .take_while(|l| l.starts_with("//") && !l.starts_with("//!") && !l.starts_with("///"))
        .collect::<Vec<_>>()
        .join("\n")
}

/// Whitespace runs as one space.
fn squash(s: &str) -> String {
    s.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// A derivation header names its pin files and quotes their upstream records.
fn is_derived(head: &str) -> bool {
    head.contains("Moved from solidcore") || head.contains("Derived from solidcore")
}

fn header_ok(text: &str) -> bool {
    let head = opening_comment(text);
    let written = head.to_lowercase().contains("written for solidcorex");
    let moved = is_derived(&head)
        && head.contains(PIN)
        && head.contains("Upstream record")
        && head.contains("Changes:");
    written || moved
}

/// The pin files a derivation header names: the backquoted `solidcore/...` paths before
/// its `Upstream record`.
fn pin_sources(head: &str) -> Vec<String> {
    let before = head.split("Upstream record").next().unwrap_or("");
    before
        .split('`')
        .skip(1)
        .step_by(2)
        .filter(|p| {
            p.starts_with("solidcore/") && Path::new(p).extension().is_some_and(|e| e == "rs")
        })
        .map(str::to_string)
        .collect()
}

/// The header's quoted record: from `Upstream record (...):` to `Changes:`, squashed,
/// without the `//` comment markers.
fn quoted_record(head: &str) -> String {
    let plain: String = head
        .lines()
        .map(|l| l.strip_prefix("//").unwrap_or(l))
        .collect::<Vec<_>>()
        .join(" ");
    let after = plain.split_once("Upstream record").map_or("", |(_, a)| a);
    let after = after.split_once("):").map_or(after, |(_, a)| a);
    squash(after.split("Changes:").next().unwrap_or(""))
}

/// A pin file's upstream record: the paragraph of its module doc that opens with
/// `Upstream`, `Fork` or `Not upstream`, squashed.
fn pin_record(pin_file: &str) -> Option<String> {
    let mut rec: Vec<&str> = Vec::new();
    for line in pin_file.lines() {
        let Some(doc) = line.strip_prefix("//!") else {
            if rec.is_empty() {
                continue;
            }
            break;
        };
        let doc = doc.trim();
        if rec.is_empty() {
            if doc.starts_with("Upstream")
                || doc.starts_with("Fork")
                || doc.starts_with("Not upstream")
            {
                rec.push(doc);
            }
        } else if doc.is_empty() {
            break;
        } else {
            rec.push(doc);
        }
    }
    (!rec.is_empty()).then(|| squash(&rec.join(" ")))
}

/// A pin file's first module-doc paragraph, squashed: the record of a file that has no
/// `Upstream`/`Fork` paragraph (one written for solidcore, saying so there).
fn pin_first_paragraph(pin_file: &str) -> Option<String> {
    let mut rec: Vec<&str> = Vec::new();
    for line in pin_file.lines() {
        let Some(doc) = line.strip_prefix("//!") else {
            if rec.is_empty() {
                continue;
            }
            break;
        };
        let doc = doc.trim();
        if doc.is_empty() {
            if rec.is_empty() {
                continue;
            }
            break;
        }
        rec.push(doc);
    }
    (!rec.is_empty()).then(|| squash(&rec.join(" ")))
}

/// The pinned checkout, `../sc-wt/scx-pin` beside the repository (the recorder's and the
/// bench crate's path dependency).
fn pin_dir(root: &Path) -> PathBuf {
    root.parent().unwrap_or(root).join("sc-wt").join("scx-pin")
}

fn git_in(dir: &Path, args: &[&str]) -> Result<String, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(dir)
        .args(args)
        .output()
        .map_err(|e| format!("git {}: {e}", args.join(" ")))?;
    if out.status.success() {
        String::from_utf8(out.stdout).map_err(|e| e.to_string())
    } else {
        Err(format!(
            "git {} in {}: {}",
            args.join(" "),
            dir.display(),
            String::from_utf8_lossy(&out.stderr).trim()
        ))
    }
}

/// The revision that names the pin in the pinned checkout: [`PIN`] itself, or `HEAD` when
/// the checkout is a rebuild from the public mirror whose `solidcore/` tree is [`PIN_TREE`].
fn pin_rev(dir: &Path) -> Result<&'static str, String> {
    let head = git_in(dir, &["rev-parse", "HEAD"])?;
    if head.trim() == PIN {
        return Ok(PIN);
    }
    let tree = git_in(dir, &["rev-parse", "HEAD:solidcore"])?;
    if tree.trim() == PIN_TREE {
        return Ok("HEAD");
    }
    Err(format!(
        "pin: {} is at {}, not {PIN} (nor the same solidcore/ tree {PIN_TREE})",
        dir.display(),
        head.trim()
    ))
}

/// The comparison pin the recorder and the bench crate link: the commit `scx-difftest`'s build
/// script names (`pub const PIN`), whose checkout is `sc-wt/scx-pin-<first ten digits>`.
fn recorder_pin(root: &Path) -> Result<String, String> {
    let text = read(&root.join("crates/scx-difftest/build.rs"))?;
    text.lines()
        .find_map(|l| {
            l.strip_prefix("pub const PIN: &str = \"")?
                .split('"')
                .next()
        })
        .map(str::to_string)
        .ok_or_else(|| "crates/scx-difftest/build.rs names no `pub const PIN`".to_string())
}

/// `link-pin [DIR]`: points the gitignored link `.scx-pin` at the repository root to the
/// pin checkout, which the recorder's and the bench crate's path dependencies go through, so
/// any worktree finds the pin wherever it sits. DIR, else `$SCX_PIN_DIR`, else the first
/// `sc-wt/scx-pin-<pin>` found beside this repository or beside any directory above it. Checks
/// the checkout is at the pin (or has a `solidcore/` tree) before it links.
fn link_pin(root: &Path, args: &[String]) -> Result<String, String> {
    let pin = recorder_pin(root)?;
    let name = format!("scx-pin-{}", pin.get(..10).unwrap_or(&pin));
    let dir = match args
        .first()
        .cloned()
        .or_else(|| std::env::var("SCX_PIN_DIR").ok())
    {
        Some(d) => PathBuf::from(d),
        None => root
            .ancestors()
            .skip(1)
            .map(|a| a.join("sc-wt").join(&name))
            .find(|c| c.is_dir())
            .ok_or_else(|| {
                format!(
                    "link-pin: no sc-wt/{name} above {}; pass DIR or set SCX_PIN_DIR",
                    root.display()
                )
            })?,
    };
    let dir = dir
        .canonicalize()
        .map_err(|e| format!("link-pin: {}: {e}", dir.display()))?;
    let head = git_in(&dir, &["rev-parse", "HEAD"])?;
    if head.trim() != pin && git_in(&dir, &["rev-parse", "HEAD:solidcore"]).is_err() {
        return Err(format!(
            "link-pin: {} is at {}, not the pin {pin}",
            dir.display(),
            head.trim()
        ));
    }
    let link = root.join(".scx-pin");
    if link.symlink_metadata().is_ok() {
        fs::remove_file(&link).map_err(|e| format!("{}: {e}", link.display()))?;
    }
    std::os::unix::fs::symlink(&dir, &link).map_err(|e| format!("{}: {e}", link.display()))?;
    Ok(format!("link-pin: {} -> {}", link.display(), dir.display()))
}

/// The pinned checkout is at [`PIN`] (or has its tree) and clean (the difftest's build
/// script checks the same before it links solidcore).
fn pin(root: &Path) -> Result<String, String> {
    let dir = pin_dir(root);
    pin_rev(&dir)?;
    let dirty = git_in(&dir, &["status", "--porcelain"])?;
    if !dirty.trim().is_empty() {
        return Err(format!("pin: {} has changes:\n{dirty}", dir.display()));
    }
    Ok(format!("pin: {} at {PIN}, clean", dir.display()))
}

/// Copies the pin's test inputs into the repository (`pin_cases.rs`): the one step that needs
/// the pin, run on a pin move.
fn sync_pin_cases(root: &Path, args: &[String]) -> Result<String, String> {
    // `--pin DIR` names a checkout other than `../sc-wt/scx-pin` (a pin move keeps each pin in a
    // directory of its own); it must be clean.
    let (dir, rest) = match args {
        [flag, dir, rest @ ..] if flag == "--pin" => (PathBuf::from(dir), rest),
        _ => (pin_dir(root), args),
    };
    let status = git_in(&dir, &["status", "--porcelain"])?;
    if !status.trim().is_empty() {
        return Err(format!("{} has changes", dir.display()));
    }
    let head = git_in(&dir, &["rev-parse", "HEAD"])?;
    println!("pin checkout {} at {}", dir.display(), head.trim());
    pin_cases::run(root, &dir, rest)
}

/// `git show PIN:<path>` in the pinned checkout.
fn pin_show(root: &Path, path: &str) -> Result<String, String> {
    let dir = pin_dir(root);
    let rev = pin_rev(&dir).map_err(|e| format!("{path}: {e}"))?;
    git_in(&dir, &["show", &format!("{rev}:{path}")])
        .map_err(|_| format!("{path} does not exist at the pin"))
}

/// What is wrong with a derivation header against the pin: each named file exists at
/// [`PIN`] and its upstream record (or, where it has none, its first module-doc paragraph)
/// appears word for word in the quoted record.
fn derivation_against_pin(root: &Path, head: &str) -> Vec<String> {
    let sources = pin_sources(head);
    if sources.is_empty() {
        return vec!["names no `solidcore/...` pin file".to_string()];
    }
    let quoted = quoted_record(head);
    let mut out = Vec::new();
    for src in &sources {
        match pin_show(root, src) {
            Err(e) => out.push(e),
            Ok(text) => match pin_record(&text).or_else(|| pin_first_paragraph(&text)) {
                None => out.push(format!("{src} has no upstream record at the pin")),
                Some(rec) if !quoted.contains(&rec) => out.push(format!(
                    "the quoted record lacks {src}'s, word for word: \"{rec}\""
                )),
                Some(_) => {}
            },
        }
    }
    out
}

/// Row PF3482: an offset made of steps composes their reports (`Report::then`, `Done::then`),
/// so what a step says (a feature removed under the resolution) reaches the caller. No file of
/// scx-offset's sources reads a step's work alone (`.report.work`), the shape of a report
/// rebuilt from the work with the step's warnings dropped.
fn composed_reports(root: &Path) -> Result<String, String> {
    let mut files = Vec::new();
    rust_files(&root.join("crates/scx-offset/src"), &mut files)?;
    let mut bad = String::new();
    for f in &files {
        let shown = f.strip_prefix(root).unwrap_or(f).display().to_string();
        for (i, line) in read(f)?.lines().enumerate() {
            if line.contains(".report.work") {
                let _ = writeln!(
                    bad,
                    "{shown}:{}: a step's work read alone: compose its report (Report::then)",
                    i + 1
                );
            }
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "composed reports: {} scx-offset files",
            files.len()
        ))
    } else {
        Err(bad)
    }
}

fn headers(root: &Path) -> Result<String, String> {
    let mut files = Vec::new();
    for dir in ["crates", "xtask"] {
        let d = root.join(dir);
        if d.is_dir() {
            rust_files(&d, &mut files)?;
        }
    }
    let mut bad = String::new();
    let mut derived = 0;
    // Without the pin checkout (a build that never needs it, 80 QK14), the derivation records
    // are not compared; CI's lint job checks the pin out and compares them.
    let compare = pin_dir(root).is_dir();
    for f in &files {
        let text = read(f)?;
        let shown = f.strip_prefix(root).unwrap_or(f).display().to_string();
        if !header_ok(&text) {
            let _ = writeln!(bad, "{shown} has no derivation or solidcorex header");
            continue;
        }
        let head = opening_comment(&text);
        if is_derived(&head) {
            derived += 1;
            if !compare {
                continue;
            }
            for e in derivation_against_pin(root, &head) {
                let _ = writeln!(bad, "{shown}: {e}");
            }
        }
    }
    if bad.is_empty() {
        let records = if compare {
            "records match the pin"
        } else {
            "no pin checkout: records not compared"
        };
        Ok(format!(
            "headers: {} files ({derived} derived, {records})",
            files.len()
        ))
    } else {
        Err(format!("headers:\n{bad}"))
    }
}

// ---- standing steps of a move ------------------------------------------------------

fn run(root: &Path, program: &str, args: &[&str]) -> Result<(), String> {
    println!("xtask: {program} {}", args.join(" "));
    let status = Command::new(program)
        .args(args)
        .current_dir(root)
        .status()
        .map_err(|e| format!("{program}: {e}"))?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("{program} {} failed", args.join(" ")))
    }
}

fn bodydiff(root: &Path) -> Result<String, String> {
    println!("{}", pin(root)?);
    let script = root.join("xtask").join("bodydiff.py");
    let pin = pin_dir(root);
    run(
        root,
        "python3",
        &[
            "-I",
            &script.to_string_lossy(),
            &root.to_string_lossy(),
            &pin.to_string_lossy(),
        ],
    )?;
    Ok("bodydiff: passed".to_string())
}

fn cov(root: &Path, crates: &[String]) -> Result<String, String> {
    println!("{}", pin(root)?);
    let script = root.join("xtask").join("cov.sh");
    let mut args = vec![
        script.to_string_lossy().to_string(),
        root.to_string_lossy().to_string(),
    ];
    args.extend(crates.iter().cloned());
    run(
        root,
        "bash",
        &args.iter().map(String::as_str).collect::<Vec<_>>(),
    )?;
    Ok("cov: written to target/cov/".to_string())
}

fn movecheck(root: &Path, crates: &[String]) -> Result<String, String> {
    println!("{}", pin(root)?);
    println!("{}", layers(root)?);
    println!("{}", headers(root)?);
    println!("{}", bodydiff(root)?);
    println!("{}", cov(root, crates)?);
    Ok("movecheck: passed".to_string())
}

// ---- fast --------------------------------------------------------------------------

fn cargo(root: &Path, args: &[&str]) -> Result<(), String> {
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_string());
    println!("xtask: cargo {}", args.join(" "));
    let status = Command::new(cargo)
        .args(args)
        .current_dir(root)
        .status()
        .map_err(|e| e.to_string())?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("cargo {} failed", args.join(" ")))
    }
}

/// Runs the cargo invocations `jobs` side by side (`XTASK_JOBS` at a time, default 16), each
/// with its output held until it ends, so the lines of two runs never interleave. Every job runs
/// to its end; the error names the ones that failed.
fn cargo_parallel(root: &Path, jobs: Vec<Vec<String>>) -> Result<(), String> {
    use std::sync::Mutex;
    let width = std::env::var("XTASK_JOBS")
        .ok()
        .and_then(|v| v.parse::<usize>().ok())
        .filter(|n| *n > 0)
        .unwrap_or(16);
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_string());
    let queue = Mutex::new(jobs.into_iter());
    let failed = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..width {
            scope.spawn(|| {
                loop {
                    let next = queue.lock().ok().and_then(|mut q| q.next());
                    let Some(args) = next else { return };
                    let out = Command::new(&cargo).args(&args).current_dir(root).output();
                    let line = format!("cargo {}", args.join(" "));
                    let ok = match out {
                        Ok(out) => {
                            // One print per job, so its lines stay together.
                            let text = format!(
                                "xtask: {line}\n{}{}",
                                String::from_utf8_lossy(&out.stderr),
                                String::from_utf8_lossy(&out.stdout)
                            );
                            println!("{}", text.trim_end());
                            out.status.success()
                        }
                        Err(e) => {
                            println!("xtask: {line}: {e}");
                            false
                        }
                    };
                    if !ok && let Ok(mut f) = failed.lock() {
                        f.push(line);
                    }
                }
            });
        }
    });
    let failed = failed.into_inner().map_err(|e| e.to_string())?;
    if failed.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failed", failed.join(", ")))
    }
}

/// The difftest tests that take minutes (their subject: the polynomial solvers, curve and
/// surface degree elevation) and the paths whose change can alter them.
const SLOW_DIFF: &[&str] = &[
    "t_algo::poly_from_roots",
    "t_nurbs::nurbs_elevate",
    "t_nurbs_surface_edit::nurbs_surface_elevate",
];
const SLOW_DIFF_PATHS: &[&str] = &[
    "crates/scx-algo/",
    "crates/scx-nurbs/",
    "crates/scx-nurbs-surface/",
    "crates/scx-num/",
    "crates/scx-testkit/",
    "crates/scx-difftest/tests/diff/t_algo.rs",
    "crates/scx-difftest/tests/diff/t_nurbs.rs",
    "crates/scx-difftest/tests/diff/t_nurbs_surface_edit.rs",
    "crates/scx-difftest/tests/diff/pin_defects.rs",
    "crates/scx-difftest/tests/diff/harness.rs",
    "crates/scx-difftest/tests/diff/facade.rs",
    "crates/scx-difftest/tests/diff/main.rs",
    "Cargo.toml",
    "Cargo.lock",
    "rust-toolchain.toml",
];

/// Whether any of `changed` is under a path of [`SLOW_DIFF_PATHS`].
fn slow_diff_due(changed: &[String]) -> bool {
    changed
        .iter()
        .any(|f| SLOW_DIFF_PATHS.iter().any(|p| f.starts_with(p)))
}

/// The cargo arguments of the differential suite: `cargo nextest run -p scx-difftest` (every test
/// in its own process, over all cores), or `cargo test -p scx-difftest` without nextest. With
/// `skip_slow`, the [`SLOW_DIFF`] tests are left out: a filterset of `test(~name)` (contains,
/// which is what libtest's `--skip` matches), or `--skip`. The crate has no doctests, so nextest
/// loses none.
fn diff_command(nextest: bool, skip_slow: bool) -> Vec<String> {
    let mut v: Vec<String> = if nextest {
        vec!["nextest".into(), "run".into()]
    } else {
        vec!["test".into()]
    };
    v.extend(["-p".to_string(), "scx-difftest".to_string()]);
    if skip_slow {
        if nextest {
            let any = SLOW_DIFF
                .iter()
                .map(|t| format!("test(~{t})"))
                .collect::<Vec<_>>()
                .join(" | ");
            v.extend(["-E".to_string(), format!("not ({any})")]);
        } else {
            v.push("--".to_string());
            for t in SLOW_DIFF {
                v.extend(["--skip".to_string(), (*t).to_string()]);
            }
        }
    }
    v
}

/// `cargo xtask diff [--changed-since REV]`.
fn diff(root: &Path, args: &[String]) -> Result<String, String> {
    let skipped = match args {
        [] => false,
        [flag, rev] if flag == "--changed-since" => {
            let out = Command::new("git")
                .args(["diff", "--name-only", rev])
                .current_dir(root)
                .output()
                .map_err(|e| format!("git diff: {e}"))?;
            if !out.status.success() {
                return Err(format!(
                    "git diff {rev}: {}",
                    String::from_utf8_lossy(&out.stderr).trim_end()
                ));
            }
            let changed: Vec<String> = String::from_utf8_lossy(&out.stdout)
                .lines()
                .map(str::to_string)
                .collect();
            !slow_diff_due(&changed)
        }
        _ => return Err("usage: cargo xtask diff [--changed-since <rev>]".to_string()),
    };
    if skipped {
        println!(
            "diff: skipping {} (nothing they test changed)",
            SLOW_DIFF.join(", ")
        );
    }
    let test = diff_command(nextest_available(root), skipped);
    if test.first().map(String::as_str) == Some("test") {
        println!("{NO_NEXTEST}");
    }
    cargo(root, &test.iter().map(String::as_str).collect::<Vec<_>>())?;
    Ok(if skipped {
        "diff: passed (slow tests skipped)".to_string()
    } else {
        "diff: passed".to_string()
    })
}

/// The pattern of a conflict-marker line, for `git grep -E`.
const CONFLICT_PATTERN: &str = "^(<<<<<<<|=======|>>>>>>>)( |$)";

fn conflicts(root: &Path) -> Result<String, String> {
    let out = Command::new("git")
        .args(["grep", "-nE", CONFLICT_PATTERN])
        .current_dir(root)
        .output()
        .map_err(|e| format!("git grep: {e}"))?;
    match out.status.code() {
        Some(1) => Ok("conflicts: none".to_string()),
        Some(0) => Err(format!(
            "conflict markers in tracked files:\n{}",
            String::from_utf8_lossy(&out.stdout).trim_end()
        )),
        _ => Err(format!(
            "git grep failed: {}",
            String::from_utf8_lossy(&out.stderr).trim_end()
        )),
    }
}

fn fast(root: &Path, crates: &[String]) -> Result<String, String> {
    println!("{}", lint(root)?);
    tests(root, crates, true)
}

/// `rustfmt --check` over every Rust file of the crates outside the workspace: `cargo fmt`
/// loads their dependency graph, which needs the pin checkout, and rustfmt alone does not.
fn fmt_own_workspaces(root: &Path) -> Result<String, String> {
    let mut files = Vec::new();
    for dir in own_workspaces(root)? {
        rust_files(&root.join(dir), &mut files)?;
    }
    files.sort();
    println!("xtask: rustfmt --check ({} files)", files.len());
    let status = Command::new("rustfmt")
        .args(["--check", "--edition", "2024"])
        .args(&files)
        .current_dir(root)
        .status()
        .map_err(|e| format!("rustfmt: {e}"))?;
    if status.success() {
        Ok(format!("fmt: {} files outside the workspace", files.len()))
    } else {
        Err("rustfmt --check failed on the crates outside the workspace".to_string())
    }
}

/// The static checks of `fast`: conflict markers, fmt, clippy with warnings denied, layers and
/// headers. CI runs them as a job of their own, beside the test shards.
fn lint(root: &Path) -> Result<String, String> {
    println!("{}", conflicts(root)?);
    // `--all` would take in solidcore too, a path dependency of the difftest crate.
    let mut fmt = vec!["fmt".to_string(), "--check".to_string()];
    for member in workspace_members(root)? {
        if let Some(n) = manifest_deps(&read(&root.join(&member).join("Cargo.toml"))?).name {
            fmt.push("-p".to_string());
            fmt.push(n);
        }
    }
    cargo(root, &fmt.iter().map(String::as_str).collect::<Vec<_>>())?;
    cargo(root, &["clippy", "--all-targets", "--", "-D", "warnings"])?;
    // The difftest crate is not a default member: lint it by name. The crates that link the
    // pin are their own workspaces, linted by CI's bench-compile job with the pin checked out.
    cargo(
        root,
        &[
            "clippy",
            "-p",
            "scx-difftest",
            "--all-targets",
            "--",
            "-D",
            "warnings",
        ],
    )?;
    static_checks(root)?;
    Ok("lint: passed".to_string())
}

/// `lint` without cargo, for CI's light lanes: nothing here builds anything.
fn lint_static(root: &Path) -> Result<String, String> {
    println!("{}", conflicts(root)?);
    static_checks(root)?;
    Ok("lint-static: passed".to_string())
}

/// The checks of `lint` that read files only (rustfmt reads the files outside the workspace).
fn static_checks(root: &Path) -> Result<(), String> {
    println!("{}", fmt_own_workspaces(root)?);
    println!("{}", layers(root)?);
    println!("{}", own_workspace_lints(root)?);
    println!("{}", headers(root)?);
    println!("{}", composed_reports(root)?);
    println!("{}", display_lint::check(root)?);
    println!("{}", located_lint::check(root)?);
    println!("{}", value_lint::check(root)?);
    println!("{}", ledger::check(root)?);
    println!("{}", site_lint::check(root)?);
    println!("{}", test_programs::check(root)?);
    println!("{}", sc_calls::check(root)?);
    Ok(())
}

/// The tier-1 tests of `fast`. `crates` names the crates to test (default every library and test
/// kit); `--except a b` takes every one but those named. `extras` adds xtask's tests; `tests`
/// (the CI shards) adds them only when `crates` is `--except ...`, so the shards together run
/// exactly what `fast` runs.
fn tests(root: &Path, args: &[String], extras: bool) -> Result<String, String> {
    // `--no-run` builds every test binary and runs none (CI keeps its build disks current with it).
    let no_run = args.iter().any(|a| a == "--no-run");
    let crates: Vec<String> = args.iter().filter(|a| *a != "--no-run").cloned().collect();
    let crates = crates.as_slice();
    let all = || -> Result<Vec<String>, String> {
        Ok(layer_roles(root)?
            .roles
            .into_iter()
            .filter(|(_, r)| matches!(r, Role::Library(_) | Role::Testkit))
            .map(|(n, _)| n)
            .collect())
    };
    let (libs, extras) = match crates.split_first() {
        None => (all()?, true),
        Some((flag, rest)) if flag == "--except" => {
            if let Some(bad) = rest.iter().find(|c| !all().is_ok_and(|a| a.contains(c))) {
                return Err(format!("tests: --except names no library: {bad}"));
            }
            (
                all()?.into_iter().filter(|c| !rest.contains(c)).collect(),
                true,
            )
        }
        Some(_) => (crates.to_vec(), extras),
    };
    for lib in &libs {
        if !root.join("crates").join(lib).join("Cargo.toml").exists() {
            return Err(format!("fast: no crate at crates/{lib}"));
        }
    }
    if nextest_available(root) {
        tests_nextest(root, &libs, extras, no_run)?;
    } else if no_run {
        return Err("tests --no-run needs cargo-nextest".to_string());
    } else {
        println!("{NO_NEXTEST}");
        tests_cargo(root, &libs, extras)?;
    }
    Ok(format!("fast: passed ({})", libs.join(", ")))
}

/// The warning printed when `cargo nextest` is missing and the tests fall back to `cargo test`.
const NO_NEXTEST: &str = "xtask: warning: cargo-nextest not found, falling back to cargo test (slower: one pool per binary); install it with `cargo install --locked cargo-nextest`";

/// Whether `cargo nextest` runs here.
fn nextest_available(root: &Path) -> bool {
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_string());
    Command::new(cargo)
        .args(["nextest", "--version"])
        .current_dir(root)
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .is_ok_and(|s| s.success())
}

/// The dependency lines of a manifest that choose features (`features = ...` or
/// `default-features = ...`, inline or in a `[dependencies.x]` table), as written and sorted.
/// Crates whose lines are the same build every dependency with the same features alone or in one
/// cargo invocation together, so grouping them by these lines rebuilds nothing: cargo unifies the
/// features of everything one invocation selects (`scx-testkit` is built with `bodies` for the
/// topology crates and without it for the geometry crates and for its own tests).
fn feature_lines(manifest: &str) -> Vec<String> {
    let mut section = String::new();
    let mut out = Vec::new();
    for raw in manifest.lines() {
        let line = strip_comment(raw).trim();
        if line.starts_with('[') {
            section = line.trim_matches(|c| c == '[' || c == ']').to_string();
            continue;
        }
        let Some((key, value)) = line.split_once('=') else {
            continue;
        };
        let key = key.trim();
        let in_table =
            section.contains("dependencies.") && (key == "features" || key == "default-features");
        let inline = section.ends_with("dependencies") && value.contains("features");
        if in_table || inline {
            out.push(format!("[{section}] {line}"));
        }
    }
    out.sort();
    out
}

/// The builds a crate can share, from its [`feature_lines`] (TB4, 12-04): two crates share a build
/// when they get the same *effective* features, so that no crate is built with a feature it would
/// not have alone:
/// - `scx-testkit`'s `relations` enables `bodies`, so `features = ["relations"]` and
///   `["bodies", "relations"]` are one group; `bodies` alone stays apart from it (a crate that asks
///   only for `bodies` must still compile without the relations items), as do crates without testkit
///   features;
/// - `proptest`'s lines are left out: only the crates that name it see its features, so sharing a
///   build with crates that do not changes nothing for any of them;
/// - any other line (a first-party crate's features, say) keeps its crate in a group of its own
///   kind, as written.
fn build_key(manifest: &str) -> Vec<String> {
    let mut key = Vec::new();
    for line in feature_lines(manifest) {
        if line.contains("scx-testkit") {
            let class = if line.contains("\"relations\"") {
                "scx-testkit: relations (and so bodies)"
            } else if line.contains("\"bodies\"") {
                "scx-testkit: bodies"
            } else {
                // a feature this does not know: its own group
                line.as_str()
            };
            key.push(class.to_string());
        } else if !line.contains("proptest") {
            key.push(line);
        }
    }
    key.sort();
    key
}

/// One cargo build of tests: the packages it selects and its target selection.
struct Build {
    packages: Vec<String>,
    targets: Vec<&'static str>,
}

/// The tests of `libs` (and, with `extras`, xtask's) under
/// `cargo nextest`. The crates are split into builds by [`build_key`], so each crate keeps the
/// features it would have alone (or ones that only add what it cannot see) and nothing is rebuilt; each build's test binaries
/// are listed (which builds them), the lists are merged, and one `cargo nextest run
/// --binaries-metadata` runs every test of every build in one pool of `NEXTEST_TEST_THREADS`
/// (default: the cores), so a long single-threaded test never leaves the rest of the machine idle
/// and no two pools oversubscribe it. The doctests, which nextest does not run, follow as one
/// `cargo test --doc` per build.
fn tests_nextest(root: &Path, libs: &[String], extras: bool, no_run: bool) -> Result<(), String> {
    use std::collections::BTreeMap;
    let mut by_features: BTreeMap<Vec<String>, Vec<String>> = BTreeMap::new();
    for lib in libs {
        let manifest = read(&root.join("crates").join(lib).join("Cargo.toml"))?;
        by_features
            .entry(build_key(&manifest))
            .or_default()
            .push(lib.clone());
    }
    // `--tests`: the lib, the bins and the integration tests, as `cargo test -p` runs them, without
    // building the examples (`scx-testkit` has some, which `fast` never built).
    let mut builds: Vec<Build> = by_features
        .into_values()
        .map(|packages| Build {
            packages,
            targets: vec!["--tests"],
        })
        .collect();
    if extras {
        // xtask has no dependencies, so it joins any build without changing a feature.
        match builds.first_mut() {
            Some(b) => b.packages.push("xtask".to_string()),
            None => builds.push(Build {
                packages: vec!["xtask".to_string()],
                targets: vec!["--tests"],
            }),
        }
    }
    let cargo_bin = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_string());
    let mut merged: Option<json::Value> = None;
    for b in &builds {
        let mut args = vec![
            "nextest",
            "list",
            "--list-type",
            "binaries-only",
            "--message-format",
            "json",
        ];
        args.extend(b.targets.iter().copied());
        for p in &b.packages {
            args.push("-p");
            args.push(p);
        }
        println!("xtask: cargo {}", args.join(" "));
        let out = Command::new(&cargo_bin)
            .args(&args)
            .current_dir(root)
            .stderr(std::process::Stdio::inherit())
            .output()
            .map_err(|e| format!("cargo nextest list: {e}"))?;
        if !out.status.success() {
            return Err(format!("cargo {} failed", args.join(" ")));
        }
        let list = json::parse(&String::from_utf8_lossy(&out.stdout))?;
        match merged.as_mut() {
            Some(m) => json::merge(m, list),
            None => merged = Some(list),
        }
    }
    if no_run {
        // listing built every test binary: nothing more to do
        return Ok(());
    }
    let Some(merged) = merged else {
        return Ok(());
    };
    let target = match merged
        .get("rust-build-meta")
        .and_then(|m| m.get("target-directory"))
    {
        Some(json::Value::Str(t)) => PathBuf::from(t),
        _ => return Err("nextest binary list names no target directory".to_string()),
    };
    // One file per xtask run: worktrees may share the target directory.
    let list = target.join(format!("xtask-binaries-{}.json", std::process::id()));
    fs::write(&list, merged.write()).map_err(|e| format!("{}: {e}", list.display()))?;
    let list_arg = list.to_string_lossy().to_string();
    let run = cargo(root, &["nextest", "run", "--binaries-metadata", &list_arg]);
    let _ = fs::remove_file(&list);
    let mut failed: Vec<String> = run.err().into_iter().collect();
    // The doctests: one `cargo test --doc` per build (the same features), each over all cores.
    for b in &builds {
        let docs: Vec<&String> = b
            .packages
            .iter()
            .filter(|p| libs.contains(p) && root.join("crates").join(p).join("src/lib.rs").exists())
            .collect();
        if docs.is_empty() {
            continue;
        }
        let mut args = vec!["test", "--doc"];
        for p in docs {
            args.push("-p");
            args.push(p);
        }
        if let Err(e) = cargo(root, &args) {
            failed.push(e);
        }
    }
    if failed.is_empty() {
        Ok(())
    } else {
        Err(failed.join("; "))
    }
}

/// The tests of `libs` under `cargo test`, when nextest is missing: each crate keeps its own `-p`
/// selection (its own feature set, so nothing is rebuilt), but its test targets run as separate
/// cargo invocations, side by side ([`cargo_parallel`]).
fn tests_cargo(root: &Path, libs: &[String], extras: bool) -> Result<(), String> {
    // The targets are cargo's auto-discovered ones (`src/lib.rs`, `src/main.rs`, `tests/*.rs`,
    // `tests/*/main.rs`) and the doctests, but for a crate with `tests/all.rs`: its one test.
    let mut long = Vec::new();
    let mut short = Vec::new();
    for lib in libs {
        let dir = root.join("crates").join(lib);
        if !dir.join("Cargo.toml").exists() {
            return Err(format!("fast: no crate at {}", dir.display()));
        }
        let job = |rest: &[&str]| {
            let mut v = vec!["test".to_string(), "-p".to_string(), lib.clone()];
            v.extend(rest.iter().map(|a| (*a).to_string()));
            v
        };
        let mut tests: Vec<String> = Vec::new();
        // A crate with `tests/all.rs` builds its integration tests as that one program (TB1).
        let one_program = dir.join("tests/all.rs").is_file();
        for e in fs::read_dir(dir.join("tests"))
            .into_iter()
            .flatten()
            .flatten()
        {
            let path = e.path();
            let name = e.file_name().to_string_lossy().to_string();
            if one_program {
                continue;
            }
            if path.is_dir() && path.join("main.rs").exists() {
                tests.push(name);
            } else if let Some(stem) = name.strip_suffix(".rs") {
                tests.push(stem.to_string());
            }
        }
        if one_program {
            tests.push("all".to_string());
        }
        tests.sort();
        for t in &tests {
            long.push(job(&["--test", t]));
        }
        let (has_lib, has_bin) = (
            dir.join("src/lib.rs").exists(),
            dir.join("src/main.rs").exists(),
        );
        if has_lib || has_bin {
            let mut v = job(&[]);
            if has_lib {
                v.push("--lib".to_string());
            }
            if has_bin {
                v.push("--bins".to_string());
            }
            short.push(v);
        }
        if has_lib {
            short.push(job(&["--doc"]));
        }
    }
    let mut jobs = long;
    jobs.extend(short);
    if extras {
        jobs.push(["test", "-p", "xtask"].map(String::from).to_vec());
    }
    cargo_parallel(root, jobs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn own_workspaces_and_their_lints_read_from_the_manifests() {
        let root = "[workspace]\nmembers = [\n    \"a\", # one\n    \"b\",\n]\nexclude = [\"c\"]\n\
                    [workspace.lints.rust]\nx = \"warn\" # why\n\n[workspace.lints.clippy]\ny = \"deny\"\n\
                    [profile.dev]\nopt-level = 2\n";
        assert_eq!(
            manifest_list(root, "members").unwrap(),
            Some(vec!["a".to_string(), "b".to_string()])
        );
        assert_eq!(
            manifest_list(root, "exclude").unwrap(),
            Some(vec!["c".to_string()])
        );
        assert_eq!(manifest_list("[workspace]\n", "exclude").unwrap(), None);
        let want = lint_entries(root, "workspace.lints.");
        assert_eq!(want, ["rust: x = \"warn\"", "clippy: y = \"deny\""]);
        let copy = "[package]\nname = \"c\"\n[workspace]\n# copied\n[lints.rust]\nx = \"warn\"\n\
                    [lints.clippy]\ny = \"deny\"\n";
        assert_eq!(lint_entries(copy, "lints."), want);
        let drifted = copy.replace("deny", "warn");
        assert_ne!(lint_entries(&drifted, "lints."), want);
    }

    #[test]
    fn diff_skips_the_slow_tests_by_name_under_either_runner() {
        assert_eq!(
            diff_command(true, true).join(" "),
            "nextest run -p scx-difftest -E not (test(~t_algo::poly_from_roots) | test(~t_nurbs::nurbs_elevate) | test(~t_nurbs_surface_edit::nurbs_surface_elevate))"
        );
        assert_eq!(
            diff_command(true, false).join(" "),
            "nextest run -p scx-difftest"
        );
        assert_eq!(
            diff_command(false, true).join(" "),
            "test -p scx-difftest -- --skip t_algo::poly_from_roots --skip t_nurbs::nurbs_elevate --skip t_nurbs_surface_edit::nurbs_surface_elevate"
        );
    }

    #[test]
    fn feature_lines_are_the_dependency_lines_that_choose_features() {
        let m = "[package]\nname = \"a\"\nfeatures = 1\n[dependencies]\nx = { path = \"x\" }\n\
                 [dev-dependencies]\nt = { path = \"t\", features = [\"bodies\"] } # c\n\
                 [dependencies.y]\npath = \"y\"\ndefault-features = false\n[features]\nz = []\n";
        assert_eq!(
            feature_lines(m),
            [
                "[dependencies.y] default-features = false",
                "[dev-dependencies] t = { path = \"t\", features = [\"bodies\"] }",
            ]
        );
    }

    #[test]
    fn crates_share_a_build_only_when_no_check_is_lost() {
        let t = |f: &str| {
            format!("[dev-dependencies]\nscx-testkit = {{ path = \"../t\", features = [{f}] }}\n")
        };
        let p = "[dev-dependencies]\nproptest = { version = \"1\", default-features = false, features = [\"std\"] }\n";
        let none = "[package]\nname = \"a\"\n";
        // proptest alone is the no-feature build; with bodies it is the bodies build
        assert_eq!(build_key(p), build_key(none));
        assert_eq!(
            build_key(&format!("{p}{}", t("\"bodies\""))),
            build_key(&t("\"bodies\""))
        );
        // relations enables bodies: the two spellings are one build
        assert_eq!(
            build_key(&t("\"relations\"")),
            build_key(&t("\"bodies\", \"relations\""))
        );
        // bodies alone, relations and none stay apart
        assert_ne!(build_key(&t("\"bodies\"")), build_key(&t("\"relations\"")));
        assert_ne!(build_key(&t("\"bodies\"")), build_key(none));
        assert_ne!(build_key(&t("\"relations\"")), build_key(none));
        // a first-party feature, or a feature testkit has but this does not know, is its own build
        let algo = "[dependencies]\nscx-algo = { path = \"../a\", features = [\"trace\"] }\n";
        assert_ne!(build_key(algo), build_key(none));
        assert_ne!(build_key(&t("\"newthing\"")), build_key(none));
    }

    #[test]
    fn the_slow_difftests_run_only_for_their_subjects() {
        let f = |l: &[&str]| l.iter().map(|s| (*s).to_string()).collect::<Vec<_>>();
        assert!(slow_diff_due(&f(&["crates/scx-nurbs/src/lib.rs"])));
        assert!(slow_diff_due(&f(&[
            "docs/x.md",
            "crates/scx-testkit/src/exact.rs"
        ])));
        assert!(slow_diff_due(&f(&[
            "crates/scx-difftest/tests/diff/t_algo.rs"
        ])));
        assert!(!slow_diff_due(&f(&[
            "crates/scx-boolean/src/lib.rs",
            "docs/04-decisions.md"
        ])));
        assert!(!slow_diff_due(&f(&[
            "crates/scx-difftest/tests/diff/t_slice.rs"
        ])));
        assert!(!slow_diff_due(&[]));
    }

    #[test]
    fn deps_of_every_table_are_read() {
        let m = "[package]\nname = \"a\"\n[dependencies]\nb = { path = \"../b\" }\n\
                 [dev-dependencies]\nc.workspace = true\nx = { package = \"d\", path = \"p\" }\n\
                 [dependencies.e]\npath = \"../e\"\n";
        let m = manifest_deps(m);
        assert_eq!(m.name.as_deref(), Some("a"));
        let names: Vec<&str> = m.deps.iter().map(|(d, _)| d.as_str()).collect();
        assert_eq!(names, ["b", "c", "d", "e"]);
        let kinds: Vec<Kind> = m.deps.iter().map(|(_, k)| *k).collect();
        assert_eq!(kinds, [Kind::Normal, Kind::Dev, Kind::Dev, Kind::Normal]);
        let m = manifest_deps(
            "[package]\nname = \"k\"\npublish = false\n[target.'cfg(unix)'.dev-dependencies]\n\
             a = { path = \"../a\" }\n[build-dependencies.b]\npath = \"../b\"\n",
        );
        assert_eq!(m.publish.as_deref(), Some("false"));
        assert_eq!(
            m.deps,
            [("a".to_string(), Kind::Dev), ("b".to_string(), Kind::Build)]
        );
    }

    /// Manifests: each dependency `"x"` is normal, `"dev:x"` a dev-dependency; every crate
    /// says `publish = false`.
    fn crates(list: &[(&str, &[&str])]) -> Vec<Manifest> {
        list.iter()
            .map(|(n, d)| Manifest {
                name: Some((*n).to_string()),
                deps: d
                    .iter()
                    .map(|s| match s.strip_prefix("dev:") {
                        Some(dev) => (dev.to_string(), Kind::Dev),
                        None => ((*s).to_string(), Kind::Normal),
                    })
                    .collect(),
                publish: Some("false".to_string()),
            })
            .collect()
    }

    const LAYERS: &str = "a\nb # above a\n[difftest]\nd\n[testkit]\nk\n[bench]\nm\n[tool]\nt\n\
                          [bench-external]\ncriterion\n[external]\n";

    #[test]
    fn the_order_holds() {
        let l = parse_layers(LAYERS).unwrap();
        let ok = crates(&[
            ("a", &[]),
            ("b", &["a"]),
            ("d", &["a", "b", "solidcore", "solidcore-record", "dev:k"]),
            ("k", &["a", "b"]),
            ("m", &["a", "b", "solidcore", "dev:k", "dev:criterion"]),
            ("t", &[]),
        ]);
        assert_eq!(check_layers(&l, &ok), "");
    }

    #[test]
    fn the_difftest_crate_builds_without_the_pin() {
        let l = parse_layers("[difftest]\nscx-difftest\nscx-pin-record\n[external]\n").unwrap();
        let ok = crates(&[
            ("scx-difftest", &[]),
            ("scx-pin-record", &["dev:solidcore", "dev:solidcore-ops"]),
        ]);
        assert_eq!(check_layers(&l, &ok), "");
        for dep in ["solidcore", "dev:solidcore-record", "dev:solidcore-step"] {
            let bad = crates(&[("scx-difftest", &[dep]), ("scx-pin-record", &[])]);
            assert!(
                check_layers(&l, &bad).contains("only scx-pin-record links"),
                "{dep}"
            );
        }
    }

    #[test]
    fn a_bench_crate_alone_uses_criterion_and_nothing_uses_it() {
        let l = parse_layers(LAYERS).unwrap();
        // The breaking cases: criterion as a normal dependency of the bench crate, as any
        // dependency of a library or the difftest crate; a dependency on the bench crate;
        // a bench crate its manifest would let be published.
        let mut bad = crates(&[
            ("a", &["dev:criterion"]),
            ("b", &["dev:m"]),
            ("d", &["dev:criterion", "m"]),
            ("k", &[]),
            ("m", &["criterion"]),
            ("t", &[]),
        ]);
        if let Some(m) = bad.iter_mut().find(|m| m.name.as_deref() == Some("m")) {
            m.publish = None;
        }
        let e = check_layers(&l, &bad);
        assert!(
            e.contains("a may not depend on criterion (a [bench-external]"),
            "{e}"
        );
        assert!(e.contains("b may not depend on m\n"), "{e}");
        assert!(
            e.contains("d may not depend on criterion (a [bench-external]"),
            "{e}"
        );
        assert!(e.contains("d may not depend on m\n"), "{e}");
        assert!(
            e.contains("m may not depend on criterion (a [bench-external]"),
            "{e}"
        );
        assert!(
            e.contains("m is a bench crate: its manifest must say"),
            "{e}"
        );
        assert!(parse_layers(&format!("{LAYERS}[bench-external]\nsolidcore\n")).is_err());
    }

    #[test]
    fn a_lab_crate_alone_uses_rhai_and_nothing_uses_it() {
        let l = parse_layers(&format!("{LAYERS}[lab]\nx\ny\n[lab-external]\nrhai\n")).unwrap();
        // Allowed: the lab on a library and on rhai as normal dependencies, on the test kit
        // for its tests, and one lab crate on another.
        let good = crates(&[
            ("a", &[]),
            ("b", &["a"]),
            ("d", &[]),
            ("k", &[]),
            ("m", &[]),
            ("t", &[]),
            ("x", &["b", "dev:k", "rhai"]),
            ("y", &["x"]),
        ]);
        assert_eq!(check_layers(&l, &good), "");
        // The breaking cases: a library on rhai or on the lab, the lab on the pin, and a lab
        // crate its manifest would let be published.
        let mut bad = crates(&[
            ("a", &["rhai"]),
            ("b", &["dev:x"]),
            ("k", &[]),
            ("x", &["solidcore"]),
            ("y", &["dev:rhai"]),
        ]);
        if let Some(m) = bad.iter_mut().find(|m| m.name.as_deref() == Some("y")) {
            m.publish = None;
        }
        let e = check_layers(&l, &bad);
        assert!(
            e.contains("a may not depend on rhai (a [lab-external]"),
            "{e}"
        );
        assert!(e.contains("b may not depend on x\n"), "{e}");
        assert!(e.contains("x may not depend on solidcore"), "{e}");
        assert!(e.contains("y is a lab crate: its manifest must say"), "{e}");
        // A [lab-external] crate is a normal dependency only: a dev-dependency on it is
        // refused too (layers.txt).
        assert!(
            e.contains("y may not depend on rhai (a [lab-external] crate is a normal"),
            "{e}"
        );
    }

    #[test]
    fn the_lab_pin_crate_alone_of_the_lab_links_the_pin() {
        let l = parse_layers(&format!(
            "{LAYERS}[lab]\nx\n[lab-pin]\nz\n[lab-external]\nrhai\n"
        ))
        .unwrap();
        // Allowed: the lab-pin crate on a library, a lab crate and the pin.
        let good = crates(&[
            ("a", &[]),
            ("b", &["a"]),
            ("d", &[]),
            ("k", &[]),
            ("m", &[]),
            ("t", &[]),
            ("x", &["b"]),
            ("z", &["x", "b", "solidcore", "solidcore-ops"]),
        ]);
        assert_eq!(check_layers(&l, &good), "");
        // The breaking cases: a lab crate or a library on the lab-pin crate, the lab on the pin,
        // and a lab-pin crate its manifest would let be published.
        let mut bad = crates(&[
            ("a", &["dev:z"]),
            ("k", &[]),
            ("x", &["z", "solidcore"]),
            ("z", &["x"]),
        ]);
        if let Some(m) = bad.iter_mut().find(|m| m.name.as_deref() == Some("z")) {
            m.publish = None;
        }
        let e = check_layers(&l, &bad);
        assert!(e.contains("a may not depend on z\n"), "{e}");
        assert!(e.contains("x may not depend on z\n"), "{e}");
        assert!(e.contains("x may not depend on solidcore"), "{e}");
        assert!(e.contains("z is a lab crate: its manifest must say"), "{e}");
    }

    /// The lab's viewer alone may depend on the lab-pin crate (PF5889: it computes the
    /// comparison in-process); another lab-pin crate may not.
    #[test]
    fn the_viewer_alone_depends_on_the_lab_pin_crate() {
        let l = parse_layers(&format!(
            "{LAYERS}[lab]\nx\n[lab-pin]\nz\nscx-lab-view\nw\n[lab-external]\nrhai\n"
        ))
        .unwrap();
        let base = [
            ("a", &[][..]),
            ("b", &["a"][..]),
            ("d", &[][..]),
            ("k", &[][..]),
            ("m", &[][..]),
            ("t", &[][..]),
            ("x", &["b"][..]),
            ("z", &["x", "solidcore"][..]),
        ];
        let mut good = base.to_vec();
        good.extend([("scx-lab-view", &["z", "x"][..]), ("w", &[][..])]);
        assert_eq!(check_layers(&l, &crates(&good)), "");
        let mut bad = base.to_vec();
        bad.extend([("scx-lab-view", &[][..]), ("w", &["z"][..])]);
        let e = check_layers(&l, &crates(&bad));
        assert!(e.contains("w may not depend on z\n"), "{e}");
    }

    #[test]
    fn a_test_kit_is_a_dev_dependency_never_published() {
        let l = parse_layers(LAYERS).unwrap();
        // The breaking cases: a normal dependency on the kit, a tool on it, the kit on
        // the pin, and a kit its manifest would let be published.
        let mut bad = crates(&[
            ("a", &["dev:k"]),
            ("b", &["k"]),
            ("d", &[]),
            ("m", &[]),
            ("k", &["solidcore"]),
            ("t", &["dev:k"]),
        ]);
        if let Some(k) = bad.iter_mut().find(|m| m.name.as_deref() == Some("k")) {
            k.publish = None;
        }
        let e = check_layers(&l, &bad);
        assert!(!e.contains("a may not"), "{e}");
        assert!(e.contains("b may not depend on k (a test kit"), "{e}");
        assert!(e.contains("t may not depend on k (a test kit"), "{e}");
        assert!(e.contains("k may not depend on solidcore"), "{e}");
        assert!(e.contains("k is a test kit: its manifest must say"), "{e}");
    }

    #[test]
    fn a_library_may_not_depend_outside_the_workspace() {
        let l = parse_layers(LAYERS).unwrap();
        // The breaking case: a library on the pinned solidcore, or on any crate the
        // (empty) allow-list does not name; a library below on one above.
        let bad = crates(&[
            ("a", &["solidcore", "b", "solidcore-record"]),
            ("b", &["rand"]),
            ("d", &[]),
            ("m", &[]),
            ("k", &[]),
            ("t", &["a"]),
        ]);
        let e = check_layers(&l, &bad);
        assert!(
            e.contains("a may not depend on solidcore (only the difftest"),
            "{e}"
        );
        assert!(e.contains("a may not depend on b\n"), "{e}");
        assert!(
            e.contains("a may not depend on solidcore-record (only the difftest"),
            "{e}"
        );
        assert!(
            e.contains("b may not depend on rand (an external crate"),
            "{e}"
        );
        assert!(e.contains("t may not depend on a\n"), "{e}");
        let allowed = parse_layers(&format!("{LAYERS}rand\n")).unwrap();
        let e = check_layers(
            &allowed,
            &crates(&[
                ("a", &[]),
                ("b", &["rand"]),
                ("d", &[]),
                ("m", &[]),
                ("k", &[]),
                ("t", &[]),
            ]),
        );
        assert_eq!(e, "");
        assert!(parse_layers(&format!("{LAYERS}solidcore\n")).is_err());
        assert!(parse_layers(&format!("{LAYERS}solidcore-record\n")).is_err());
    }

    #[test]
    fn a_family_may_not_depend_on_another() {
        let with_c = LAYERS.replacen("b # above a\n", "b # above a\nc\n", 1);
        let l = parse_layers(&format!("{with_c}[family]\nb\nc\n")).unwrap();
        let base = |c_deps: &'static [&'static str]| {
            crates(&[
                ("a", &[]),
                ("b", &["a"]),
                ("c", c_deps),
                ("d", &[]),
                ("m", &[]),
                ("k", &[]),
                ("t", &[]),
            ])
        };
        // c sits above b in the order, so only the family rule refuses it.
        assert_eq!(check_layers(&l, &base(&["a"])), "");
        let e = check_layers(&l, &base(&["a", "b"]));
        assert!(
            e.contains("c may not depend on b (both are feature families"),
            "{e}"
        );
        let e = check_layers(&l, &base(&["dev:b"]));
        assert!(
            e.contains("c may not depend on b (both are feature families"),
            "{e}"
        );
        let l = parse_layers(&format!("{LAYERS}[family]\nd\n")).unwrap();
        let e = check_layers(&l, &base(&[]));
        assert!(e.contains("[family] lists d, not a library"), "{e}");
        assert!(parse_layers(&format!("{LAYERS}[family]\nb\nb\n")).is_err());
    }

    #[test]
    fn a_base_crate_depends_on_base_crates_only() {
        let with_c = LAYERS.replacen("b # above a\n", "b # above a\nc\n", 1);
        let l = parse_layers(&format!("{with_c}[base]\na\nb\n")).unwrap();
        let with = |b_deps: &'static [&'static str]| {
            crates(&[
                ("a", &[]),
                ("b", b_deps),
                ("c", &["a", "b"]),
                ("d", &[]),
                ("m", &[]),
                ("k", &[]),
                ("t", &[]),
            ])
        };
        // A base crate on a base crate, and on a test kit to test with.
        assert_eq!(check_layers(&l, &with(&["a", "dev:k"])), "");
        // Not on a library outside the list, though it is below in the order.
        let l2 = parse_layers(&format!("{with_c}[base]\nc\n")).unwrap();
        let e = check_layers(&l2, &with(&[]));
        assert!(e.contains("c may not depend on a (a [base] crate"), "{e}");
        // Not on a crate outside the workspace, even one [external] allows libraries.
        let l3 = parse_layers(&format!("{with_c}proptest\n[base]\na\nb\n")).unwrap();
        let outside: [&'static [&'static str]; 2] = [&["proptest"], &["dev:proptest"]];
        for deps in outside {
            let e = check_layers(&l3, &with(deps));
            assert!(
                e.contains("b may not depend on proptest (a [base] crate"),
                "{e}"
            );
        }
        // A test kit as a normal dependency is refused by both rules.
        let e = check_layers(&l, &with(&["k"]));
        assert!(e.contains("b may not depend on k (a [base] crate"), "{e}");
        let l4 = parse_layers(&format!("{LAYERS}[base]\nd\n")).unwrap();
        let e = check_layers(&l4, &with(&[]));
        assert!(e.contains("[base] lists d, not a library"), "{e}");
        assert!(parse_layers(&format!("{LAYERS}[base]\na\na\n")).is_err());
    }

    #[test]
    fn record_headers_are_owned_once() {
        let text = "const A: Magic = Magic::new(*b\"SCXF\").unwrap();\n/// `Magic::new(*b\"NOPE\")`\nMagic::new(*b\"SCXG\")";
        assert_eq!(magics_in(text), ["SCXF", "SCXG"]);
        let pair = |m: &str, at: &str| (m.to_string(), at.to_string());
        assert_eq!(check_magics(&[pair("SCXF", "a"), pair("SCXG", "b")]), "");
        let e = check_magics(&[pair("SCXF", "a"), pair("SCXG", "b"), pair("SCXF", "c")]);
        assert_eq!(e, "record header SCXF is declared in a and in c\n");
    }

    #[test]
    fn comments_and_quotes() {
        assert_eq!(strip_comment("a = \"x#y\" # c"), "a = \"x#y\" ");
        assert_eq!(strip_comment("a = \"x\\\"#\" # c"), "a = \"x\\\"#\" ");
        let m = manifest_deps(
            "[package]\nname = \"a\"\n[dependencies]\nb = { path = \"../b#1\" } # c\n",
        );
        assert_eq!(m.deps, [("b".to_string(), Kind::Normal)]);
    }

    #[test]
    fn header_forms() {
        assert!(header_ok("// Written for solidcorex.\n//! doc\n"));
        let moved = format!(
            "// Moved from solidcore `x.rs` at commit {PIN}.\n// Upstream record: y.\n// Changes: z.\n"
        );
        assert!(header_ok(&moved));
        assert!(!header_ok("//! doc only\n"));
        assert!(!header_ok(
            "// Moved from solidcore `x.rs` at commit deadbeef.\n// Changes: z.\n"
        ));
    }

    #[test]
    fn records_are_read_from_both_sides() {
        let head = "// Moved from solidcore `solidcore/a.rs` and `solidcore/b.rs` at commit x.\n\
                    // Upstream record (verbatim from those files): Upstream: `A.cpp`,\n\
                    // `A.h`. Fork: b.\n// Changes: none.";
        assert_eq!(pin_sources(head), ["solidcore/a.rs", "solidcore/b.rs"]);
        assert_eq!(quoted_record(head), "Upstream: `A.cpp`, `A.h`. Fork: b.");
        let pin =
            "//! Title.\n//!\n//! Upstream: `A.cpp`,\n//! `A.h`.\n//!\n//! | table |\nuse x;\n";
        assert_eq!(
            pin_record(pin).as_deref(),
            Some("Upstream: `A.cpp`, `A.h`.")
        );
        assert_eq!(pin_record("//! No record.\n"), None);
    }
}
