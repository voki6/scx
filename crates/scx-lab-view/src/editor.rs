// Written for solidcorex. Apache-2.0.
//! The script editor (row PF5766): the case's Rhai script in a code pane beside the body,
//! run again when saved (Ctrl+S or the Run button) or, with "as I type" on, a moment after
//! the last keystroke. A script that does not load is marked on its line and the body shown
//! stays; one that loads gives the sliders anew from its `param` and `choice` declarations,
//! each keeping its value where the new declaration still admits it.
//!
//! A new case starts from [`NEW_CASE`]. Natively a script is saved under a name into the
//! user's cases folder ([`user_dir`], the folder the viewer reads its own cases from at
//! start), never under a published case's name; and the case shown, with its point and
//! mode, is exported as a bundle ([`export`]: the script and a README with each file's
//! SHA-256) to hand to a builder through the drop folder. In the browser the pane edits and
//! runs; nothing is saved.
//!
//! An edited script is not the server's copy, so the server is never asked to compare it:
//! the solidcore side runs only where it is computed here ([`crate::pin::local_only`]).

use std::fmt::Write as _;
use std::sync::Arc;

use egui::text::{LayoutJob, TextFormat};
use egui::{Color32, FontId, RichText};
use scx_lab::case::Param;
use scx_lab::{Mode, Point, ScriptError, Value};

/// The script a new case starts from: a block with a hole through it, two sliders.
pub const NEW_CASE: &str = r#"// A new case: a block with a round hole through it.
// param(name, default, #{min, max, unit}) gives a slider, choice(name, default, [options]) a
// list; show(shape) is what the viewer draws, expect(shape, #{check: "clean"}) what the lab
// checks.

describe("new_case", "A w x w x 2 block with a round hole through its middle");

let w    = param("w", 4.0, #{ min: 1.0, max: 10.0, unit: "mm" });
let hole = param("hole", 0.5, #{ min: 0.1, max: 0.9, unit: "of w" });

let r = hole * w / 2.0;
let block = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), w, w, 2.0);
let pin = cylinder(frame([w / 2.0, w / 2.0, -1.0], [0.0, 0.0, 1.0]), r, 4.0);
let body = subtract(block, pin);
expect(body, #{ check: "clean" });
show(body);
"#;

/// How long after the last keystroke an "as I type" run starts (seconds).
pub const DELAY: f64 = 0.8;

/// Why a script did not load, where it says (lines and columns from 1).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mark {
    /// What went wrong.
    pub message: String,
    /// The line, when known.
    pub line: Option<usize>,
    /// The column, when known.
    pub column: Option<usize>,
}

impl From<ScriptError> for Mark {
    fn from(e: ScriptError) -> Self {
        Self {
            message: e.message,
            line: e.line,
            column: e.column,
        }
    }
}

impl std::fmt::Display for Mark {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match (self.line, self.column) {
            (Some(l), Some(c)) => write!(f, "line {l}, column {c}: {}", self.message),
            (Some(l), None) => write!(f, "line {l}: {}", self.message),
            _ => f.write_str(&self.message),
        }
    }
}

/// The point for `params` after a script changed: each parameter keeps its value in `old`
/// where its new declaration admits it (same name, same kind, within the range or among
/// the options), else takes its default. Parameters no longer declared are dropped.
#[must_use]
pub fn kept_point(params: &[Param], old: &Point) -> Point {
    params
        .iter()
        .map(|p| {
            let v = old
                .get(&p.name)
                .filter(|v| p.admits(v))
                .map_or_else(|| p.default.clone(), Clone::clone);
            (p.name.clone(), v)
        })
        .collect()
}

/// Whether an "as I type" run is due at `now`: the text changed at `changed` and nothing
/// since for [`DELAY`].
#[must_use]
pub fn due(changed: Option<f64>, now: f64) -> bool {
    changed.is_some_and(|t| now - t >= DELAY)
}

/// Whether the case `name` running `source` is one of `comparable` (a server's cases as it
/// offered them, or the published ones), unedited: only such a case is compared by a server.
#[must_use]
pub fn published(comparable: &[crate::Offered], name: &str, source: &str) -> bool {
    comparable
        .iter()
        .any(|(n, s)| **n == *name && **s == *source)
}

/// Why a script may not be saved as `name`, or none: the name must be a plain case name
/// ([`crate::server::case_name_ok`]) and not one of `taken` (the published cases, and the
/// server's when connected: those are never written over).
#[must_use]
pub fn save_refusal<'a>(name: &str, mut taken: impl Iterator<Item = &'a str>) -> Option<String> {
    if !crate::server::case_name_ok(name) {
        return Some("a name is letters, digits and _, at most 64".to_string());
    }
    taken
        .any(|t| t == name)
        .then(|| format!("{name} is a published case: save under another name"))
}

/// What a bundle (and, later, a test point, row PF5896) records of the case shown: its
/// name, its script as run, the point and the mode.
#[derive(Debug, Clone, PartialEq)]
pub struct Entry {
    /// The case's name.
    pub name: String,
    /// The script as run.
    pub source: Arc<str>,
    /// The parameters' values.
    pub point: Point,
    /// The proof mode.
    pub mode: Mode,
}

/// The README of a bundle of `entry`, its files listed with their SHA-256.
#[must_use]
pub fn readme(entry: &Entry, files: &[(String, &[u8])]) -> String {
    let mut s = format!(
        "# {}: a case from the case lab editor (row PF5766)\n\nShown under {} at:\n\n",
        entry.name,
        entry.mode.name()
    );
    for (k, v) in &entry.point {
        let v = match v {
            Value::Num(x) => x.to_string(),
            Value::Text(t) => t.clone(),
        };
        let _ = writeln!(s, "- {k} = {v}");
    }
    s.push_str("\n| file | sha256 |\n|---|---|\n");
    for (name, bytes) in files {
        let _ = writeln!(s, "| {name} | {} |", hex(&sha256(bytes)));
    }
    s
}

/// `bytes` as lower-case hex digits.
#[must_use]
pub fn hex(bytes: &[u8]) -> String {
    bytes.iter().fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    })
}

/// SHA-256 of `data` (FIPS 180-4), for a bundle's README.
#[must_use]
pub fn sha256(data: &[u8]) -> [u8; 32] {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let mut msg = data.to_vec();
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&((data.len() as u64).wrapping_mul(8)).to_be_bytes());
    for block in msg.as_chunks::<64>().0 {
        let mut w = [0_u32; 64];
        for (wi, b) in w.iter_mut().zip(block.as_chunks::<4>().0) {
            *wi = u32::from_be_bytes(*b);
        }
        for i in 16..64 {
            let at = |j: usize| w.get(j).copied().unwrap_or(0);
            let (w15, w2) = (at(i - 15), at(i - 2));
            let s0 = w15.rotate_right(7) ^ w15.rotate_right(18) ^ (w15 >> 3);
            let s1 = w2.rotate_right(17) ^ w2.rotate_right(19) ^ (w2 >> 10);
            let v = at(i - 16)
                .wrapping_add(s0)
                .wrapping_add(at(i - 7))
                .wrapping_add(s1);
            if let Some(x) = w.get_mut(i) {
                *x = v;
            }
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for (k, wi) in K.iter().zip(w) {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ (!e & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(*k)
                .wrapping_add(wi);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        for (x, y) in h.iter_mut().zip([a, b, c, d, e, f, g, hh]) {
            *x = x.wrapping_add(y);
        }
    }
    let mut out = [0_u8; 32];
    for (o, x) in out.as_chunks_mut::<4>().0.iter_mut().zip(h) {
        *o = x.to_be_bytes();
    }
    out
}

/// The user's cases folder: `SCX_LAB_CASES`, else `cases` beside the program (the folder
/// [`crate::cases`] reads at start).
#[cfg(not(target_arch = "wasm32"))]
#[must_use]
pub fn user_dir() -> Option<std::path::PathBuf> {
    std::env::var_os("SCX_LAB_CASES")
        .map(std::path::PathBuf::from)
        .or_else(|| {
            std::env::current_exe()
                .ok()
                .and_then(|p| p.parent().map(|d| d.join("cases")))
        })
}

/// Saves `source` as `dir/name.rhai` (the folder made if missing): written beside, then
/// moved over, so a failed write never leaves half a script.
///
/// # Errors
///
/// Where the name is refused ([`save_refusal`] with `taken`) or the file cannot be written.
#[cfg(not(target_arch = "wasm32"))]
pub fn save<'a>(
    dir: &std::path::Path,
    name: &str,
    source: &str,
    taken: impl Iterator<Item = &'a str>,
) -> Result<std::path::PathBuf, String> {
    if let Some(why) = save_refusal(name, taken) {
        return Err(why);
    }
    write(dir, name, "rhai", source)
}

/// Writes `text` as `dir/name.ext` (the folder made if missing): written beside, then moved
/// over, so a failed write never leaves half a file.
///
/// # Errors
///
/// Where the file cannot be written.
#[cfg(not(target_arch = "wasm32"))]
pub fn write(
    dir: &std::path::Path,
    name: &str,
    ext: &str,
    text: &str,
) -> Result<std::path::PathBuf, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let path = dir.join(format!("{name}.{ext}"));
    let part = dir.join(format!(".{name}.{ext}.part"));
    std::fs::write(&part, text).map_err(|e| format!("{}: {e}", part.display()))?;
    std::fs::rename(&part, &path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(path)
}

/// Exports `entry` as a bundle folder `NAME-MARK` under `dir` (`MARK`: the first 12 hex
/// digits of the README's SHA-256, so one script at one point and mode is one folder):
/// `NAME.rhai` and a `README.md` ([`readme`]) to drop for a builder. The folder.
///
/// # Errors
///
/// Where the name is not a plain case name or the files cannot be written.
#[cfg(not(target_arch = "wasm32"))]
pub fn export(dir: &std::path::Path, entry: &Entry) -> Result<std::path::PathBuf, String> {
    if !crate::server::case_name_ok(&entry.name) {
        return Err(format!("{:?} is not a plain case name", entry.name));
    }
    let script = format!("{}.rhai", entry.name);
    let text = readme(entry, &[(script.clone(), entry.source.as_bytes())]);
    let mark = hex(&sha256(text.as_bytes()));
    let folder = dir.join(format!("{}-{}", entry.name, mark.get(..12).unwrap_or("")));
    std::fs::create_dir_all(&folder).map_err(|e| format!("{}: {e}", folder.display()))?;
    std::fs::write(folder.join(&script), &*entry.source).map_err(|e| format!("{script}: {e}"))?;
    std::fs::write(folder.join("README.md"), text).map_err(|e| format!("README.md: {e}"))?;
    Ok(folder)
}

/// What the pane asks of the viewer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Action {
    /// Run the text as the case's script.
    Run,
    /// Go back to the case's script as offered.
    Revert,
    /// Start a new case from [`NEW_CASE`].
    New,
    /// Save the text under this name.
    Save(String),
    /// Export the case shown as a bundle.
    Export,
}

/// The pane's state: the text, whether it runs as typed, when it last changed, the mark of
/// the last run's error, the save-as name and what the last save or export said.
#[derive(Debug, Default)]
pub struct Editor {
    /// Whether the pane is shown.
    pub open: bool,
    /// The script being edited.
    pub text: String,
    /// Run a moment after each change ([`DELAY`]), not only on save.
    pub as_typed: bool,
    changed: Option<f64>,
    /// Why the text last run did not load.
    pub mark: Option<Mark>,
    /// The save-as box.
    pub name: String,
    /// What the last save or export said, and whether it failed.
    pub note: Option<(String, bool)>,
}

impl Editor {
    /// Shows `source` (a case just chosen, offered as `name`): nothing marked or pending.
    pub fn show(&mut self, name: &str, source: &str) {
        source.clone_into(&mut self.text);
        name.clone_into(&mut self.name);
        self.changed = None;
        self.mark = None;
    }

    /// Whether a run is waiting for the typing to stop, and the time it is due.
    pub fn pending(&self) -> Option<f64> {
        self.changed.filter(|_| self.as_typed).map(|t| t + DELAY)
    }

    /// The pane: buttons, the text with its line numbers and the error line marked, and the
    /// error; what it asks, if anything. `edited`: the case runs a script other than the one
    /// offered.
    pub fn ui(&mut self, ui: &mut egui::Ui, now: f64, edited: bool) -> Option<Action> {
        let mut act = None;
        let saved = ui.input_mut(|i| i.consume_key(egui::Modifiers::COMMAND, egui::Key::S));
        if saved {
            act = Some(Action::Run);
        }
        ui.horizontal(|ui| {
            ui.label(RichText::new("script").strong());
            if ui
                .button("Run")
                .on_hover_text("run the script (Ctrl+S)")
                .clicked()
            {
                act = Some(Action::Run);
            }
            ui.checkbox(&mut self.as_typed, "as I type");
            if ui
                .add_enabled(
                    edited || self.changed.is_some(),
                    egui::Button::new("Revert"),
                )
                .on_hover_text("back to the case's script as offered")
                .clicked()
            {
                act = Some(Action::Revert);
            }
            if ui.button("New case").clicked() {
                act = Some(Action::New);
            }
        });
        #[cfg(not(target_arch = "wasm32"))]
        ui.horizontal(|ui| {
            ui.add(egui::TextEdit::singleline(&mut self.name).desired_width(140.0));
            if ui
                .button("Save as")
                .on_hover_text("into your cases folder, beside the published ones")
                .clicked()
            {
                act = Some(Action::Save(self.name.trim().to_string()));
            }
            if ui
                .button("Export")
                .on_hover_text("the case shown, as a bundle for the drop folder")
                .clicked()
            {
                act = Some(Action::Export);
            }
        });
        if let Some((note, bad)) = &self.note {
            let c = if *bad {
                Color32::LIGHT_RED
            } else {
                Color32::from_rgb(90, 170, 90)
            };
            ui.colored_label(c, note);
        }
        if let Some(m) = &self.mark {
            ui.colored_label(Color32::LIGHT_RED, m.to_string());
        }
        let line = self.mark.as_ref().and_then(|m| m.line);
        // never wrapped: one row per line, beside its number (the pane scrolls sideways)
        let mut layouter = |ui: &egui::Ui, buf: &dyn egui::TextBuffer, _wrap: f32| {
            let job = layout(buf.as_str(), line, ui.visuals().text_color());
            ui.fonts_mut(|f| f.layout_job(job))
        };
        egui::ScrollArea::both()
            .id_salt("script")
            .auto_shrink([false, false])
            .show(ui, |ui| {
                ui.horizontal_top(|ui| {
                    let rows = self.text.split('\n').count().max(1);
                    let numbers: String = (1..=rows).fold(String::new(), |mut s, i| {
                        let _ = writeln!(s, "{i:>3}");
                        s
                    });
                    ui.label(
                        RichText::new(numbers.trim_end())
                            .font(FontId::monospace(13.0))
                            .color(Color32::GRAY),
                    );
                    let r = ui.add(
                        egui::TextEdit::multiline(&mut self.text)
                            .id_salt("script text")
                            .code_editor()
                            .lock_focus(true)
                            .desired_width(f32::INFINITY)
                            .desired_rows(rows.max(20))
                            .layouter(&mut layouter),
                    );
                    if r.changed() {
                        self.changed = Some(now);
                    }
                });
            });
        if act.is_none() && self.as_typed && due(self.changed, now) {
            act = Some(Action::Run);
        }
        if act == Some(Action::Run) {
            self.changed = None;
        }
        act
    }
}

/// The text laid out monospaced, line `mark` (from 1) on a red ground.
#[must_use]
pub fn layout(text: &str, mark: Option<usize>, colour: Color32) -> LayoutJob {
    let mut job = LayoutJob::default();
    let plain = TextFormat::simple(FontId::monospace(13.0), colour);
    let marked = TextFormat {
        background: Color32::from_rgba_unmultiplied(220, 40, 40, 70),
        ..plain.clone()
    };
    for (i, l) in text.split_inclusive('\n').enumerate() {
        let f = if mark == Some(i + 1) { &marked } else { &plain };
        job.append(l, 0.0, f.clone());
    }
    job
}
