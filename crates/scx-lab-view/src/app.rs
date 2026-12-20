// Written for solidcorex. Apache-2.0.
//! The viewer's window: the case and its parameters on the left, the body in the middle, the
//! outcome, findings and the picked face or edge on the right.

use std::sync::Arc;

use eframe::egui_wgpu;
use egui::{Color32, RichText, Sense};
use scx_lab::case::{Param, Range};
use scx_lab::run::{ModeReport, Scope};
use scx_lab::{Mode, Point, Value, load};

use crate::camera::Camera;
use crate::display::{self, DisplayMode, View};
use crate::job::{Done, Request, Runner, Shown};
use crate::pin::{Pairing, PinDone, PinRunner, Side};
use crate::points::{self, Points};
use crate::render::{self, Geometry};
use crate::scene::Scene;
use crate::sched::{Action, Event, Sched};
use crate::source::PinSource;

/// The surface kinds in the legend's order, with their colours (sRGB).
pub const KINDS: [(&str, [u8; 3]); 8] = [
    ("plane", [158, 168, 189]),
    ("cylinder", [89, 166, 102]),
    ("cone", [230, 140, 51]),
    ("sphere", [140, 102, 199]),
    ("torus", [51, 166, 179]),
    ("nurbs", [217, 89, 115]),
    ("procedural", [230, 204, 64]),
    ("other", [128, 128, 128]),
];

/// The colour of a surface kind.
pub fn kind_colour(kind: &str) -> [u8; 3] {
    KINDS
        .iter()
        .find(|(k, _)| *k == kind)
        .map_or([128, 128, 128], |(_, c)| *c)
}

fn linear(c: [u8; 3]) -> [f32; 3] {
    c.map(|x| scx_num::fmath::powf(f64::from(x) / 255.0, 2.2) as f32)
}

/// What is picked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Pick {
    /// A face, by its index in the scene.
    Face(usize),
    /// An edge, by its index in the scene.
    Edge(usize),
    /// A vertex, by its index in the scene's [`Scene::verts`] (on the solidcore view, those
    /// of the pin's body as read into scx: `App::pin_verts`).
    Vertex(usize),
}

/// The colour of the picked edge or vertex (sRGB).
pub const PICKED: [u8; 3] = [255, 30, 30];

/// The colour the hovered edge or vertex is outlined in on the view (sRGB).
pub const HOVERED: [u8; 3] = [255, 140, 0];

/// What the pointer is over on a view (PF5985), with what it was found for: recomputed
/// only when the pointer, the camera or the drawn scenes change, so a still pointer costs
/// nothing per frame.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Hover {
    /// The pointer, the camera and the scenes' generation it was found for.
    key: (egui::Pos2, Camera, u64),
    /// Whether it is on the solidcore view.
    pin: bool,
    /// What is under it.
    pick: Option<Pick>,
}

/// A titled group of the legend's swatches, two to a row in small type, each meaning in
/// full on hover.
fn swatches(ui: &mut egui::Ui, title: &str, id: &str, items: &[([u8; 3], String, &str)]) {
    ui.label(RichText::new(title).small().strong());
    egui::Grid::new(id)
        .num_columns(2)
        .spacing(egui::vec2(10.0, 2.0))
        .show(ui, |ui| {
            for (k, (c, text, tip)) in items.iter().enumerate() {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 4.0;
                    let (rect, _) = ui.allocate_exact_size(egui::vec2(10.0, 10.0), Sense::hover());
                    ui.painter()
                        .rect_filled(rect, 2.0, Color32::from_rgb(c[0], c[1], c[2]));
                    ui.label(RichText::new(text.as_str()).small());
                })
                .response
                .on_hover_text(*tip);
                if k % 2 == 1 {
                    ui.end_row();
                }
            }
        });
}

/// The lab server as the window shows it (natively): the address box, the server connected
/// to, the connection being made and what the last attempt said.
#[cfg(not(target_arch = "wasm32"))]
struct Remote {
    text: String,
    connected: Option<String>,
    connecting: Option<std::sync::mpsc::Receiver<Connected>>,
    note: String,
    repaint: egui::Context,
}

/// A connection's end: the server, and its cases or why there are none.
#[cfg(not(target_arch = "wasm32"))]
type Connected = (
    String,
    Result<(Vec<crate::Offered>, crate::PointsText), String>,
);

/// The viewer.
#[allow(clippy::struct_excessive_bools)] // independent switches of the view
pub struct App {
    /// The cases offered, by name: the bundled ones (natively with a cases folder's), or
    /// the ones of the server connected to.
    list: Vec<crate::Offered>,
    /// The cases the solidcore side may be asked for from a server: the server's as it
    /// offered them, else the bundled (published) ones. A case shown with any other script
    /// (edited, new, or the user's own) is compared only where solidcore runs here.
    comparable: Vec<crate::Offered>,
    /// The script editor (row PF5766), and the script it last ran for the case where that is
    /// not the one offered.
    editor: crate::editor::Editor,
    running: Option<Arc<str>>,
    /// Each case's test points file text, by case name (PF5896), and the current case's
    /// points: picked to set every parameter, left by any edit.
    test_points_text: crate::PointsText,
    test_points: Points,
    #[cfg(not(target_arch = "wasm32"))]
    remote: Remote,
    case: usize,
    /// The case the address names that this viewer does not have (someone else's local copy):
    /// said so, and no case is shown or built until one is picked (PF5962).
    missing: Option<String>,
    params: Vec<Param>,
    about: String,
    point: Point,
    mode: Mode,
    runner: Runner,
    /// Which builds run while a parameter is dragged (row PF5901).
    sched: Sched,
    seq: u64,
    /// The points of the builds running, by request number (to label a shown body).
    points: Vec<(u64, Point)>,
    /// Whether the newest request's body is still to come.
    building: bool,
    built: Option<Shown>,
    /// The point of the body on screen, where it is not the newest request's (a drag's older
    /// value, shown until the newest comes).
    built_point: Option<Point>,
    /// The newest request's check result, with its scope: [`Scope::Feature`] after each
    /// edit, [`Scope::Full`] from the button (D77).
    report: Option<(Scope, Box<ModeReport>)>,
    /// The scope of the check running for the newest request.
    checking: Option<Scope>,
    /// Why the newest request's check could not run, with its scope.
    check_failed: Option<(Scope, String)>,
    geometry: Arc<Geometry>,
    /// The solidcore side: its runner, whether it is shown, and the ask awaited and answer
    /// (shown only with the body of the same request).
    pins: PinRunner,
    beside: bool,
    pairing: Pairing,
    pin_geometry: Arc<Geometry>,
    /// The solidcore view's source (PF5920: the pin's own mesh by default), whether scx's
    /// check of the pin's body is set beside the pin's, and the face or edge picked on it
    /// (PF5921).
    pin_source: PinSource,
    pin_check: bool,
    pin_pick: Option<Pick>,
    /// The last geometry generation handed out (both views draw from one count).
    generations: u64,
    /// The frame's time (egui's, seconds), when the newest request was asked, and how long
    /// each of its stages took to reach the screen: the per-edit timing, shown under the
    /// view and logged (the console in the browser, stderr natively).
    now: f64,
    asked: f64,
    timings: Vec<(String, f64)>,
    /// What scx's stages took where they ran, for the newest request (the details panel).
    scx_times: crate::pin::ScxTimes,
    camera: Camera,
    fit: bool,
    faces: bool,
    edges: bool,
    /// What the faces show (PF5922): both views, and the page's address.
    view: View,
    pick: Option<Pick>,
    /// What the pointer is over (PF5985): its details shown beside the pointer.
    hover: Option<Hover>,
    gpu: bool,
    /// The Report action (PF5894): its courier, the open report (the capture as it was when
    /// the window opened, and the draft), what the last send said, the statuses listed.
    courier: crate::report::Courier,
    reporting: Option<(crate::report::Capture, crate::report::Draft)>,
    report_note: String,
    statuses: Option<Result<Vec<crate::report::Status>, String>>,
}

/// The mode the viewer opens in when the address names none: Sample, the quicker arm
/// (Brett 12-19); Prove stays one click away, and a shared link keeps its own mode.
pub const START_MODE: Mode = Mode::Sample;

/// The values of `params` at their defaults.
/// The release number the lab was built as (`SCX_LAB_RELEASE`, set by coord/lab-view-serve.sh),
/// or "dev" for a build that was not given one.
pub const RELEASE: &str = release_or_dev(option_env!("SCX_LAB_RELEASE"));

/// `env` when the build named a release, else "dev".
pub const fn release_or_dev(env: Option<&'static str>) -> &'static str {
    match env {
        Some(r) => r,
        None => "dev",
    }
}

/// The title of the window and the page: the lab's name and its release.
pub fn title() -> String {
    format!("scx case lab {RELEASE}")
}

fn defaults(params: &[Param]) -> Point {
    params
        .iter()
        .map(|p| (p.name.clone(), p.default.clone()))
        .collect()
}

impl App {
    /// The viewer, its first case built.
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        let gpu = cc.wgpu_render_state.as_ref().is_some_and(|rs| {
            render::install(rs);
            true
        });
        let ctx = cc.egui_ctx.clone();
        let pin_ctx = cc.egui_ctx.clone();
        let mut app = Self {
            list: crate::offered(),
            comparable: crate::CASES
                .iter()
                .map(|&(n, s)| (n.into(), s.into()))
                .collect(),
            editor: crate::editor::Editor::default(),
            running: None,
            test_points_text: crate::bundled_points(),
            test_points: Points::default(),
            #[cfg(not(target_arch = "wasm32"))]
            remote: Remote {
                text: crate::server::default_server().unwrap_or_default(),
                connected: None,
                connecting: None,
                note: String::new(),
                repaint: cc.egui_ctx.clone(),
            },
            case: 0,
            missing: None,
            params: Vec::new(),
            about: String::new(),
            point: Point::new(),
            mode: START_MODE,
            runner: Runner::new(move || ctx.request_repaint()),
            sched: Sched::new(),
            seq: 0,
            points: Vec::new(),
            building: false,
            built: None,
            built_point: None,
            report: None,
            checking: None,
            check_failed: None,
            geometry: Arc::new(Geometry::default()),
            pins: PinRunner::new(move || pin_ctx.request_repaint()),
            beside: true,
            pairing: Pairing::default(),
            pin_geometry: Arc::new(Geometry::default()),
            pin_source: PinSource::default(),
            pin_check: false,
            pin_pick: None,
            generations: 0,
            now: 0.0,
            asked: 0.0,
            scx_times: crate::pin::ScxTimes::default(),
            timings: Vec::new(),
            camera: Camera::framing([0.0; 3], 10.0),
            fit: true,
            faces: true,
            edges: true,
            view: crate::link::read_view(),
            pick: None,
            hover: None,
            gpu,
            courier: {
                let ctx = cc.egui_ctx.clone();
                crate::report::Courier::new(move || ctx.request_repaint())
            },
            reporting: None,
            report_note: String::new(),
            statuses: None,
        };
        let (case, point, mode) = crate::link::read();
        let opens = crate::link::opens(&app.list, case.as_deref());
        app.choose(match opens {
            crate::link::Opens::Case(i) => i,
            _ => 0,
        });
        app.sched.on(Event::Pin(app.beside));
        if let crate::link::Opens::Missing(name) = opens {
            // never quietly the built-in case: the address stays as it is, nothing is built
            app.missing = Some(name);
        } else {
            for (k, v) in point {
                if let Some(p) = app.params.iter().find(|p| p.name == k) {
                    let v = match p.range {
                        Range::Number { .. } => v.parse().ok().map(Value::Num),
                        Range::Choice(_) => Some(Value::Text(v)),
                    };
                    if let Some(v) = v.filter(|v| p.admits(v)) {
                        app.point.insert(k, v);
                    }
                }
            }
            if let Some(m) = mode.as_deref().and_then(Mode::named) {
                app.mode = m;
            }
            app.edit(false);
        }
        // the default server (the lab's own, on the tailnet) is connected to at start: its
        // cases replace the built-in ones once they come; unreachable, the built-in ones stay
        #[cfg(not(target_arch = "wasm32"))]
        if !app.remote.text.is_empty() {
            app.connect();
        }
        app
    }

    /// Picks the case at `i`: its parameters at their defaults.
    fn choose(&mut self, i: usize) {
        self.case = i;
        self.missing = None;
        self.fit = true;
        self.running = None;
        if let Some((name, source)) = self.list.get(i) {
            self.editor.show(name, source);
        }
        let source = self.list.get(i).map(|c| c.1.clone());
        self.test_points = Points::load(
            self.list
                .get(i)
                .and_then(|c| self.test_points_text.get(&*c.0))
                .map(|t| &**t),
        );
        match load(source.as_deref().unwrap_or(""), &Point::new()) {
            Ok(c) => {
                self.point = defaults(&c.params);
                self.params = c.params;
                self.about = c.about;
            }
            Err(e) => {
                self.params.clear();
                self.point.clear();
                self.about = format!("script error: {}", e.message);
            }
        }
    }

    /// The current case, point and mode, as the newest request.
    fn request(&self) -> Request {
        Request {
            seq: self.seq,
            case: self.case,
            source: self.source(),
            point: self.point.clone(),
            mode: self.mode,
        }
    }

    /// The script the case runs: the editor's last run, else the one offered.
    fn source(&self) -> Arc<str> {
        self.running.clone().unwrap_or_else(|| {
            self.list
                .get(self.case)
                .map_or_else(|| "".into(), |c| c.1.clone())
        })
    }

    /// The name of the case shown.
    fn name(&self) -> Arc<str> {
        self.list
            .get(self.case)
            .map_or_else(|| "".into(), |c| c.0.clone())
    }

    /// Whether the case shown runs a script a server may compare: one of
    /// [`Self::comparable`], unedited.
    fn comparable(&self) -> bool {
        crate::editor::published(&self.comparable, &self.name(), &self.source())
    }

    /// What is shown, as a bundle records it; row PF5896 (test points) records its points
    /// from here too.
    pub fn entry(&self) -> crate::editor::Entry {
        crate::editor::Entry {
            name: self.name().to_string(),
            source: self.source(),
            point: self.point.clone(),
            mode: self.mode,
        }
    }

    /// Runs the editor's text as the case's script: marked on its line where it does not
    /// load (the body shown stays), else the sliders made anew from its declarations, each
    /// keeping its value where still admitted, and the case built.
    fn run_script(&mut self) {
        let text: Arc<str> = self.editor.text.as_str().into();
        let loaded = load(&text, &Point::new()).and_then(|c| {
            let point = crate::editor::kept_point(&c.params, &self.point);
            load(&text, &point).map(|c| (c, point))
        });
        match loaded {
            Err(e) => self.editor.mark = Some(e.into()),
            Ok((c, point)) => {
                self.editor.mark = None;
                self.params = c.params;
                self.about = c.about;
                self.point = point;
                self.keep_edit(&text);
                let offered = self.list.get(self.case).map(|c| c.1.clone());
                self.running = (offered.as_deref() != Some(&*text)).then_some(text);
                self.edit(false);
            }
        }
    }

    /// The edit `text` of the case shown, which loads, is kept (row PF5962): the first edit of
    /// a published case makes a copy `NAME_2` (`NAME_3`, ...) that the editor, the view and the
    /// address show from then on, never changing the case itself; the edits of a copy (or of any
    /// case of the user's) are stored under its name. A store that cannot be written is said in
    /// the pane; the case still runs.
    fn keep_edit(&mut self, text: &str) {
        let comparable = &self.comparable;
        let published = |n: &str| {
            crate::CASES.iter().any(|c| c.0 == n) || comparable.iter().any(|c| *c.0 == *n)
        };
        let made = crate::copy::first_edit(
            &mut self.list,
            &mut self.test_points_text,
            self.case,
            text,
            published,
        );
        let name = match &made {
            Some(m) => m.name.clone(),
            None => self.name(),
        };
        if made.is_none() && published(&name) {
            return;
        }
        let mut stored = crate::store::save(&name, "rhai", text);
        if let Some(m) = &made {
            self.case = m.index;
            self.editor.name = name.to_string();
            self.test_points = Points::load(m.points.as_deref());
            if let (Ok(_), Some(p)) = (&stored, &m.points) {
                stored = crate::store::save(&name, "points", p);
            }
            self.editor.note = Some(match &stored {
                Ok(at) => (
                    format!("an edit of a built-in case is a copy: {name}, in {at}"),
                    false,
                ),
                Err(e) => (format!("{name} is a copy, not stored: {e}"), true),
            });
        } else if let Err(e) = stored {
            self.editor.note = Some((format!("{name} not stored: {e}"), true));
        }
    }

    /// Does what the editor asked.
    fn edit_script(&mut self, act: &crate::editor::Action) {
        use crate::editor::Action;
        match act {
            Action::Run => self.run_script(),
            Action::Revert => {
                if let Some((name, source)) = self.list.get(self.case).cloned() {
                    self.editor.show(&name, &source);
                    self.run_script();
                }
            }
            Action::New => {
                let mut name = "new_case".to_string();
                let mut n = 1;
                while self.list.iter().any(|(c, _)| **c == *name) {
                    n += 1;
                    name = format!("new_case_{n}");
                }
                self.list
                    .push((name.into(), crate::editor::NEW_CASE.into()));
                self.choose(self.list.len() - 1);
                self.edit(false);
            }
            #[cfg(not(target_arch = "wasm32"))]
            Action::Save(name) => self.save_as(name),
            #[cfg(not(target_arch = "wasm32"))]
            Action::Export => {
                let dir = crate::editor::user_dir().map(|d| {
                    d.parent()
                        .map_or_else(|| d.clone(), |p| p.join("lab-export"))
                });
                self.editor.note = Some(
                    match dir.map(|d| crate::editor::export(&d, &self.entry())) {
                        Some(Ok(path)) => (
                            format!(
                                "exported to {} (copy it to the drop folder)",
                                path.display()
                            ),
                            false,
                        ),
                        Some(Err(e)) => (format!("not exported: {e}"), true),
                        None => (
                            "not exported: no folder beside the program".to_string(),
                            true,
                        ),
                    },
                );
            }
            #[cfg(target_arch = "wasm32")]
            Action::Save(_) | Action::Export => {}
        }
    }

    /// Saves the editor's text as `name` in the user's cases folder (never over a published
    /// case or, connected, a server's), offers it and runs it.
    #[cfg(not(target_arch = "wasm32"))]
    fn save_as(&mut self, name: &str) {
        let taken = crate::CASES
            .iter()
            .map(|c| c.0)
            .chain(self.comparable.iter().map(|c| &*c.0));
        let saved = crate::editor::user_dir()
            .ok_or_else(|| "no cases folder beside the program".to_string())
            .and_then(|d| crate::editor::save(&d, name, &self.editor.text, taken));
        match saved {
            Err(e) => self.editor.note = Some((format!("not saved: {e}"), true)),
            Ok(path) => {
                self.editor.note = Some((format!("saved to {}", path.display()), false));
                let entry: crate::Offered = (name.into(), self.editor.text.as_str().into());
                let i = if let Some(i) = self.list.iter().position(|(c, _)| **c == *name) {
                    if let Some(e) = self.list.get_mut(i) {
                        *e = entry;
                    }
                    i
                } else {
                    self.list.push(entry);
                    self.list.len() - 1
                };
                self.case = i;
                self.run_script();
            }
        }
    }

    /// Whether the Full check may be asked: the newest request is built (its Shown taken, so
    /// its automatic Feature check is already asked and the Full one cancels it, never the
    /// reverse) and its script loaded, its operation made or not; and no Full check is shown
    /// or running for it (t2 1218zzFB).
    fn full_askable(&self) -> bool {
        !self.building
            && self
                .built
                .as_ref()
                .is_some_and(|b| b.seq == self.seq && b.case.is_ok())
            && !matches!(self.report, Some((Scope::Full, _)))
            && self.checking != Some(Scope::Full)
    }

    /// Asks for the Full check of what is shown (the button): the face pairs too.
    fn ask_full(&mut self) {
        if !self.full_askable() {
            return;
        }
        self.asked = self.now;
        self.timings.clear();
        self.check_failed = None;
        self.checking = Some(Scope::Full);
        let req = self.request();
        self.runner.check(req, Scope::Full);
    }

    /// Notes that a stage of the newest request reached the screen now.
    fn timed(&mut self, stage: &str) {
        let dt = self.now - self.asked;
        log(&format!("lab-timing seq={} {stage}={dt:.3}", self.seq));
        self.timings.push((stage.to_string(), dt));
    }

    /// The current point or mode changed: a new request, built at once (row PF5901); `held`
    /// while a slider is still dragged (the user has not stopped adjusting).
    fn edit(&mut self, held: bool) {
        // a script that fails at this point is marked on its line (loading does no kernel
        // work); the build reports the same refusal
        if self.editor.open {
            self.editor.mark = load(&self.source(), &self.point).err().map(Into::into);
        }
        self.seq += 1;
        self.asked = self.now;
        self.timings.clear();
        self.scx_times = crate::pin::ScxTimes::default();
        self.building = true;
        self.report = None;
        self.checking = None;
        self.check_failed = None;
        self.runner.cancel_check();
        let actions = self.sched.on(Event::Changed {
            seq: self.seq,
            now: self.now,
            held,
        });
        self.act(actions);
        // the old body stays until a newer one comes, without the old comparison's marks
        self.mark_scx();
        self.upload();
        crate::link::write(
            self.list.get(self.case).map_or("", |c| &*c.0),
            &self.point,
            self.mode,
            self.view,
        );
    }

    /// Does what the scheduler asked (a [`Action::Show`] comes with its body, in
    /// [`Self::take`]).
    fn act(&mut self, actions: Vec<Action>) {
        for a in actions {
            match a {
                Action::Start(seq) => {
                    let req = Request {
                        seq,
                        ..self.request()
                    };
                    self.points.push((seq, req.point.clone()));
                    self.runner.start(req);
                }
                Action::Cancel(seq) => {
                    self.runner.cancel(seq);
                    self.points.retain(|(s, _)| *s != seq);
                }
                Action::AskPin(seq) if seq == self.seq => self.ask_pin(),
                Action::Show(_) | Action::AskPin(_) => {}
            }
        }
    }

    /// Asks the solidcore side for the newest request, when it is shown.
    fn ask_pin(&mut self) {
        if !self.beside {
            return;
        }
        let (name, source) = (self.name(), self.source());
        let ask = self.pairing.ask(self.seq);
        // an edited, new or user's own script is never sent to a server: compared only
        // where solidcore runs here (row PF5766)
        if !self.comparable() && !crate::pin::local_only() {
            self.pairing
                .take(ask, Err(crate::pin::NOT_FOR_EDITED.to_string()));
            return;
        }
        self.pins
            .ask(ask, &name, &source, &self.point, self.mode, self.pin_check);
    }

    /// The comparison to show: the newest request's, once its body is on screen too.
    fn side(&self) -> Option<&Side> {
        self.pairing
            .side(self.seq, self.built.as_ref().map(|b| b.seq))
    }

    /// Marks scx's edges as the comparison shown found them (no comparison shown: no marks).
    fn mark_scx(&mut self) {
        let (apart, unresolved) = self.side().map_or_else(Default::default, |s| {
            (s.scx_edges.clone(), s.scx_unresolved.clone())
        });
        if let Some(Ok(scene)) = self.built.as_mut().map(|b| b.scene.as_mut()) {
            crate::pin::mark(scene, &apart, &unresolved);
        }
    }

    fn take_pin(&mut self, done: PinDone) {
        if !self.pairing.take(done.seq, done.side) {
            return;
        }
        self.timed("solidcore");
        self.pin_pick = None;
        self.mark_scx();
        self.upload();
    }

    /// The colour map's one scale for both views (PF5922): the larger of the two bodies' own,
    /// so the same colour means the same curvature on either side.
    fn shared_scale(&self) -> f64 {
        let bends: Vec<&display::Bend> = [self.scene(), self.pin_scene()]
            .into_iter()
            .flatten()
            .map(|s| &s.bend)
            .collect();
        display::shared_scale(self.view.mode, &bends)
    }

    /// The solidcore view's drawn scene: the chosen source's (PF5920).
    fn pin_scene(&self) -> Option<&Scene> {
        let s = self.side()?;
        match self.pin_source {
            PinSource::Full => s.view.full.as_ref().ok(),
            PinSource::ScxMesher => s.scene.as_ref().ok(),
        }
    }

    /// Opens the Report window on the current case as it stands now.
    fn open_report(&mut self) {
        let (name, source) = self
            .list
            .get(self.case)
            .cloned()
            .unwrap_or_else(|| ("".into(), "".into()));
        let scx_failed = self
            .check_failed
            .as_ref()
            .map(|(s, why)| format!("{} did not run: {why}", check_name(*s)))
            .or_else(|| {
                self.built
                    .as_ref()
                    .filter(|b| b.seq == self.seq)
                    .and_then(|b| b.case.as_ref().err())
                    .map(|e| format!("the script refused the point: {e}"))
            });
        let comparison = if !self.beside {
            crate::report::comparison_json(Err("solidcore beside is off"))
        } else if let Some(e) = self.pairing.error(self.seq) {
            crate::report::comparison_json(Err(e))
        } else {
            crate::report::comparison_json(Ok(self.side()))
        };
        let capture = crate::report::capture(
            &name,
            &source,
            &self.point,
            self.mode,
            self.report.as_ref().map(|(s, r)| (*s, &**r)),
            scx_failed,
            comparison,
            &self.timings,
        );
        let draft = crate::report::Draft::for_point(&self.point);
        self.reporting = Some((capture, draft));
        self.report_note.clear();
        self.courier.list();
    }

    /// The Report window, while a report is open.
    fn report_window(&mut self, ctx: &egui::Context) {
        let Some((capture, draft)) = &mut self.reporting else {
            return;
        };
        let mut open = true;
        let mut send = false;
        let mut refresh = false;
        egui::Window::new("Report a problem")
            .open(&mut open)
            .default_width(460.0)
            .show(ctx, |ui| {
                report_form(ui, capture, draft);
                ui.horizontal(|ui| {
                    send = ui
                        .add_enabled(
                            !draft.description.trim().is_empty(),
                            egui::Button::new("Send report"),
                        )
                        .on_hover_text("to the lab server's report inbox, for triage")
                        .clicked();
                    ui.label(RichText::new(&self.report_note).small());
                });
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Reports").strong());
                    refresh = ui.small_button("Refresh").clicked();
                });
                statuses(ui, self.statuses.as_ref());
            });
        if send {
            let body = crate::report::body(capture, draft).line();
            self.report_note = "sending...".to_string();
            self.courier.send(body);
        }
        if refresh {
            self.courier.list();
        }
        if !open {
            self.reporting = None;
        }
    }

    fn take_errand(&mut self, e: crate::report::Errand) {
        match e {
            crate::report::Errand::Sent(Ok(id)) => {
                self.report_note = format!("sent: report {id}");
                if let Some((_, d)) = &mut self.reporting {
                    d.description.clear();
                }
                self.courier.list();
            }
            crate::report::Errand::Sent(Err(e)) => self.report_note = format!("not sent: {e}"),
            crate::report::Errand::Listed(l) => self.statuses = Some(l),
        }
    }

    /// The vertices a pick on the solidcore view indexes: those of the pin's body as read
    /// into scx (the pin's own mesh carries none), whichever source is drawn.
    fn pin_verts(&self) -> &[crate::scene::VertexInfo] {
        self.side()
            .and_then(|s| s.scene.as_ref().ok())
            .map_or(&[], |s| &s.verts)
    }

    /// What the details say of `pick` on the solidcore view (PF5985): a face's record
    /// position, kind, area and findings by the pin ([`crate::source::face_lines`]), then what
    /// the pin's body read into scx says of the entity of the same id (its surface's or
    /// curve's parameters); where the pin exposes less, what it has.
    fn pin_details(&self, pick: Pick) -> Vec<String> {
        let (Some(side), Some(drawn)) = (self.side(), self.pin_scene()) else {
            return Vec::new();
        };
        let read = side.scene.as_ref().ok();
        let verts = self.pin_verts();
        let same = |id: &str, face: bool| -> Vec<String> {
            let Some(r) = read else { return Vec::new() };
            let found = if face {
                r.faces.iter().position(|f| f.id == id).map(Pick::Face)
            } else {
                r.edges.iter().position(|e| e.id == id).map(Pick::Edge)
            };
            found.map_or_else(Vec::new, |p| {
                details(r, &r.verts, p).into_iter().skip(1).collect()
            })
        };
        match pick {
            Pick::Face(i) => {
                let Some(f) = drawn.faces.get(i) else {
                    return Vec::new();
                };
                let mut out = crate::source::face_lines(&side.view, &f.id);
                let read = same(&f.id, true);
                if !read.is_empty() {
                    out.push("read into scx:".to_string());
                    out.extend(read);
                }
                out
            }
            Pick::Edge(i) => {
                let Some(e) = drawn.edges.get(i) else {
                    return Vec::new();
                };
                let mut out = vec![format!("edge {}", e.id)];
                let read = same(&e.id, false);
                if read.is_empty() {
                    out.push("(no edge of this id on the body read into scx)".to_string());
                } else {
                    out.push("read into scx:".to_string());
                    out.extend(read);
                }
                out
            }
            Pick::Vertex(_) => details(drawn, verts, pick),
        }
    }

    fn scene(&self) -> Option<&Scene> {
        self.built.as_ref().and_then(|b| b.scene.as_ref().ok())
    }

    fn report(&self) -> Option<&ModeReport> {
        self.report.as_ref().map(|(_, r)| &**r)
    }

    /// The view changed: both views redrawn and the address updated.
    fn legend_changed(&mut self) {
        if self.missing.is_some() {
            return;
        }
        self.upload();
        crate::link::write(
            self.list.get(self.case).map_or("", |c| &*c.0),
            &self.point,
            self.mode,
            self.view,
        );
    }

    /// Makes the vertex data for both views, scx's picked face or edge highlighted.
    fn upload(&mut self) {
        self.generations += 2;
        let scale = self.shared_scale();
        let mut g = geometry(
            self.scene(),
            self.pick,
            self.faces,
            self.edges,
            self.view,
            scale,
        );
        g.generation = self.generations;
        self.geometry = Arc::new(g);
        // what only one check found is marked while scx's check is shown beside the pin's
        let pin = self.pin_scene().map(|scene| {
            let mut scene = scene.clone();
            if let Some(s) = self.side() {
                s.view.mark(&mut scene, self.pin_check);
            }
            // the pin's own mesh has no vertices: a vertex pick is on its body read into scx
            if scene.verts.is_empty() {
                scene.verts = self.pin_verts().to_vec();
            }
            scene
        });
        let mut g = geometry(
            pin.as_ref(),
            self.pin_pick,
            self.faces,
            self.edges,
            self.view,
            scale,
        );
        g.generation = self.generations + 1;
        self.pin_geometry = Arc::new(g);
    }

    fn take(&mut self, done: Done) {
        match done {
            Done::Shown(b) => {
                let point = self
                    .points
                    .iter()
                    .position(|(s, _)| *s == b.seq)
                    .map(|i| self.points.swap_remove(i).1);
                let show = self
                    .sched
                    .on(Event::Built { seq: b.seq })
                    .contains(&Action::Show(b.seq));
                if show {
                    self.shown(*b, point);
                }
            }
            Done::Checked {
                seq,
                scope,
                report,
                took,
            } if seq == self.seq => {
                match scope {
                    Scope::Full => self.scx_times.full_check = took,
                    _ => self.scx_times.feature_check = took,
                }
                if self.checking == Some(scope) {
                    self.checking = None;
                }
                // a Feature result never replaces the Full one of the same request
                if !matches!(
                    (&self.report, scope),
                    (Some((Scope::Full, _)), Scope::Feature)
                ) {
                    self.report = Some((scope, report));
                }
                self.timed(match scope {
                    Scope::Full => "full_check",
                    _ => "feature_check",
                });
            }
            Done::Failed { seq, scope, why } if seq == self.seq => {
                if self.checking == Some(scope) {
                    self.checking = None;
                }
                self.check_failed = Some((scope, why));
            }
            _ => {}
        }
    }

    /// Puts the finished body `b` (of the point `point`) on screen: the newest request's, its
    /// Feature check asked; or an older value's while a drag goes on, labelled with its value.
    fn shown(&mut self, b: Shown, point: Option<Point>) {
        let current = b.seq == self.seq;
        if current {
            self.building = false;
            if b.case.is_ok() {
                self.checking = Some(Scope::Feature);
                let req = self.request();
                self.runner.check(req, Scope::Feature);
            }
        }
        if let (true, Ok(s)) = (self.fit, &b.scene) {
            self.camera = Camera::framing(s.centre, s.radius);
            self.fit = false;
        }
        self.pick = None;
        if current {
            self.scx_times.build = b.took;
        }
        self.built = Some(b);
        self.built_point = point.filter(|_| !current);
        if current {
            self.timed("body");
        }
        self.mark_scx();
        self.upload();
    }

    /// Starts connecting to the server named in the address box.
    #[cfg(not(target_arch = "wasm32"))]
    fn connect(&mut self) {
        // a plain-HTTP server only where SCX_LAB_SERVER (an override, for a local server)
        // allows it; the default and server.txt are HTTPS
        let plain_http = std::env::var_os("SCX_LAB_SERVER").is_some();
        let Some(root) = crate::server::server_of(&self.remote.text, plain_http) else {
            self.remote.note = "name the server as https://host:port".to_string();
            return;
        };
        let (tx, rx) = std::sync::mpsc::channel();
        let repaint = self.remote.repaint.clone();
        std::thread::spawn(move || {
            let got = crate::server::connect(&root);
            let _ = tx.send((root, got));
            repaint.request_repaint();
        });
        self.remote.note.clear();
        self.remote.connecting = Some(rx);
    }

    /// Offers `list` as the cases (a server's, or the local ones), keeping the case shown
    /// where the new list has one of its name.
    #[cfg(not(target_arch = "wasm32"))]
    fn offer(&mut self, list: Vec<crate::Offered>, points: crate::PointsText) {
        // a case the address named and the viewer lacked may be the new list's
        let name = self
            .missing
            .as_deref()
            .map(Arc::<str>::from)
            .or_else(|| self.list.get(self.case).map(|c| c.0.clone()));
        let was_missing = self.missing.is_some();
        self.list = list;
        self.test_points_text = points;
        let found = name.and_then(|n| self.list.iter().position(|(c, _)| *c == n));
        if found.is_none() && was_missing {
            return;
        }
        self.choose(found.unwrap_or(0));
        self.edit(false);
    }

    /// Takes a connection's end, if it has come.
    #[cfg(not(target_arch = "wasm32"))]
    fn poll_connect(&mut self) {
        use std::sync::mpsc::TryRecvError;
        let Some(rx) = &self.remote.connecting else {
            return;
        };
        match rx.try_recv() {
            Err(TryRecvError::Empty) => {}
            Err(TryRecvError::Disconnected) => {
                self.remote.connecting = None;
                self.remote.note = "the connection failed".to_string();
            }
            Ok((root, got)) => {
                self.remote.connecting = None;
                match got {
                    Ok((list, points)) => {
                        crate::server::set_connected(Some(root.clone()));
                        self.remote.connected = Some(root);
                        self.comparable.clone_from(&list);
                        self.offer(list, points);
                    }
                    Err(why) => self.remote.note = why,
                }
            }
        }
    }

    /// The server box: connect to a lab server for its cases and its comparisons, or go back
    /// to the cases built in.
    #[cfg(not(target_arch = "wasm32"))]
    fn server_box(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.label("server");
            ui.add(egui::TextEdit::singleline(&mut self.remote.text).desired_width(190.0));
        });
        ui.horizontal(|ui| {
            if self.remote.connecting.is_some() {
                ui.spinner();
                ui.label("connecting");
            } else {
                if ui.button("Connect").clicked() {
                    self.connect();
                }
                if self.remote.connected.is_some() && ui.button("Built-in cases").clicked() {
                    crate::server::set_connected(None);
                    self.remote.connected = None;
                    self.comparable = crate::CASES
                        .iter()
                        .map(|&(n, s)| (n.into(), s.into()))
                        .collect();
                    self.offer(crate::offered(), crate::bundled_points());
                }
            }
        });
        if let Some(root) = &self.remote.connected {
            ui.label(RichText::new(format!("cases and comparisons from {root}")).small());
        } else {
            ui.label(RichText::new("built-in cases; comparisons from the server").small());
        }
        if !self.remote.note.is_empty() {
            ui.colored_label(Color32::LIGHT_RED, &self.remote.note);
        }
        ui.separator();
    }

    fn left(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.heading("scx case lab");
            ui.label(RichText::new(RELEASE).weak().monospace());
        });
        #[cfg(not(target_arch = "wasm32"))]
        self.server_box(ui);
        let mut choose = None;
        egui::ComboBox::from_label("case")
            .selected_text(if self.missing.is_some() {
                "(not available)"
            } else {
                self.list.get(self.case).map_or("", |c| &*c.0)
            })
            .show_ui(ui, |ui| {
                for (i, (name, _)) in self.list.iter().enumerate() {
                    if ui.selectable_label(i == self.case, &**name).clicked() {
                        choose = Some(i);
                    }
                }
            });
        if let Some(i) = choose.filter(|i| *i != self.case || self.missing.is_some()) {
            self.choose(i);
            self.edit(false);
        }
        if let Some(name) = &self.missing {
            ui.colored_label(Color32::LIGHT_RED, crate::link::missing_text(name));
            ui.label(RichText::new("pick a case above").small());
            return;
        }
        ui.label(RichText::new(&self.about).small());
        ui.checkbox(&mut self.editor.open, "script editor")
            .on_hover_text("the case's Rhai script beside the body: edit, run, save as");
        if self.running.is_some() {
            ui.label(RichText::new("running an edited script").small().italics());
        }
        ui.separator();
        ui.horizontal(|ui| {
            ui.label("mode");
            for m in Mode::BOTH {
                if ui.radio(self.mode == m, m.name()).clicked() && self.mode != m {
                    self.mode = m;
                    self.edit(false);
                }
            }
        });
        ui.separator();
        // a slider's value builds at once while dragged (row PF5901); a click, a choice or
        // the defaults are an edit the user has stopped at
        let (mut changed, mut held, mut released) = (false, false, false);
        // picking a test point sets every parameter at once: a click, an edit stopped at
        changed |= self.points_ui(ui);
        for p in &self.params {
            let Some(v) = self.point.get_mut(&p.name) else {
                continue;
            };
            match (&p.range, v) {
                (Range::Number { min, max, unit }, Value::Num(x)) => {
                    let r = ui.add(
                        egui::Slider::new(x, *min..=*max)
                            .text(format!("{} ({unit})", p.name))
                            .clamping(egui::SliderClamping::Always),
                    );
                    if r.changed() {
                        changed = true;
                        held |= r.dragged();
                    }
                    released |= r.drag_stopped();
                }
                // an off/on choice is a checkbox: the NURBS switch (`nurbs`, PF5895), a
                // case's own (`fillet_top`)
                (Range::Choice(options), Value::Text(s)) if is_switch(options) => {
                    let mut on = s == "on";
                    let label = if p.name == scx_lab::case::NURBS {
                        "nurbs: inputs of the final operation as NURBS"
                    } else {
                        p.name.as_str()
                    };
                    if ui.checkbox(&mut on, label).changed() {
                        *s = if on { "on" } else { "off" }.to_string();
                        changed = true;
                    }
                }
                (Range::Choice(options), Value::Text(s)) => {
                    egui::ComboBox::from_label(&p.name)
                        .selected_text(s.as_str())
                        .show_ui(ui, |ui| {
                            for o in options {
                                if ui.selectable_label(s == o, o).clicked() && s != o {
                                    s.clone_from(o);
                                    changed = true;
                                }
                            }
                        });
                }
                _ => {}
            }
        }
        if ui.button("defaults").clicked() {
            self.point = defaults(&self.params);
            changed = true;
        }
        if changed {
            self.edit(held);
        }
        if released {
            let actions = self.sched.on(Event::Released { now: self.now });
            self.act(actions);
        }
        ui.separator();
        let (f, e) = (self.faces, self.edges);
        ui.checkbox(&mut self.faces, "faces");
        ui.checkbox(&mut self.edges, "edges");
        if ui
            .checkbox(&mut self.beside, "solidcore beside")
            .on_hover_text("the pin's body and numbers for the same case, point and mode")
            .changed()
        {
            let actions = self.sched.on(Event::Pin(self.beside));
            self.act(actions);
            if !self.beside {
                self.pairing.hide();
                self.mark_scx();
                self.upload();
            }
        }
        if self.beside {
            self.source_choice(ui);
        }
        if ui
            .add_enabled(self.full_askable(), egui::Button::new("Full check"))
            .on_hover_text("check the face pairs too (slow); each edit checks everything else")
            .clicked()
        {
            self.ask_full();
        }
        let before = self.view;
        egui::ComboBox::from_label("faces show")
            .selected_text(self.view.mode.label())
            .show_ui(ui, |ui| {
                for m in DisplayMode::ALL {
                    ui.selectable_value(&mut self.view.mode, m, m.label());
                }
            });
        ui.checkbox(&mut self.view.normals, "normals")
            .on_hover_text("each mesh vertex's outward normal as a short stroke");
        if self.view != before {
            self.legend_changed();
        }
        if (f, e) != (self.faces, self.edges) {
            self.upload();
        }
        if ui
            .button("Report...")
            .on_hover_text("report a problem with this case as it stands: the values, both kernels' outcomes and your description")
            .clicked()
        {
            self.open_report();
        }
        if ui.button("fit view").clicked()
            && let Some(s) = self.scene()
        {
            self.camera = Camera::framing(s.centre, s.radius);
        }
        ui.separator();
        self.legend(ui);
        ui.label(
            RichText::new(
                "drag: orbit; right or shift drag: pan; wheel: zoom; click: pick; \
                 hover: details",
            )
            .small(),
        );
    }

    /// The legend (PF5985, Brett 12-20): one collapsible block, what each colour on the view
    /// means, grouped: the faces' colours (by surface kind, or the display mode's scale), the
    /// edges' and the highlights'; small swatches two to a row, each long meaning on hover.
    fn legend(&self, ui: &mut egui::Ui) {
        egui::CollapsingHeader::new(RichText::new("Legend").strong())
            .default_open(true)
            .show(ui, |ui| {
                let mode = self.view.mode;
                if matches!(mode, DisplayMode::Kind | DisplayMode::Iso) {
                    let counts = self
                        .report()
                        .map_or_else(Default::default, |r| r.surfaces.clone());
                    let items: Vec<([u8; 3], String, &str)> = KINDS
                        .iter()
                        .map(|&(kind, c)| {
                            let n = counts.get(kind).copied().unwrap_or(0);
                            let text = if n > 0 {
                                format!("{kind} {n}")
                            } else {
                                kind.to_string()
                            };
                            (c, text, "faces of this surface kind (count on scx's body)")
                        })
                        .collect();
                    swatches(ui, "faces by surface kind", "legend kinds", &items);
                }
                self.mode_legend(ui);
                let edges: Vec<([u8; 3], String, &str)> = vec![
                    ([20, 20, 26], "edge".into(), "an edge of the body"),
                    (PICKED, "picked".into(), "the picked edge (or vertex)"),
                    (
                        crate::scene::TARGET,
                        "blend's edges".into(),
                        "edges a failed blend took",
                    ),
                    (
                        crate::scene::DIFFERS,
                        "no partner".into(),
                        "edges with no partner on the other kernel's body",
                    ),
                    (
                        crate::scene::UNRESOLVED,
                        "unresolved".into(),
                        "edges neither paired nor proved apart",
                    ),
                ];
                swatches(ui, "edges", "legend edges", &edges);
                let mut marks: Vec<([u8; 3], String, &str)> = vec![
                    (
                        crate::job::TOOL_TINT,
                        "Boolean tool".into(),
                        "the tool of a failed Boolean",
                    ),
                    (
                        crate::scene::NAMED,
                        "error names".into(),
                        "the faces, edges and vertices (crosses) the failed operation's error \
                         names, on its inputs",
                    ),
                ];
                if self.beside && self.pin_check {
                    marks.push((
                        crate::source::ONE_SIDE,
                        "one check only".into(),
                        "what only one of the two checks of the solidcore body found",
                    ));
                }
                swatches(ui, "highlights", "legend marks", &marks);
            });
    }

    /// The curvature colour map's legend, or the zebra's and iso lines' note (PF5922).
    fn mode_legend(&self, ui: &mut egui::Ui) {
        let mode = self.view.mode;
        if let Some(unit) = mode.unit() {
            let scale = self.shared_scale();
            ui.label(RichText::new(format!("{} ({unit})", mode.label())).strong());
            let (rect, _) = ui.allocate_exact_size(egui::vec2(180.0, 14.0), Sense::hover());
            let n = 36;
            for i in 0..n {
                let t = (f64::from(i) + 0.5) / f64::from(n) * 2.0 - 1.0;
                let c = display::map_colour(t * scale.max(1.0), scale.max(1.0));
                let w = rect.width() / n as f32;
                let r = egui::Rect::from_min_size(
                    rect.min + egui::vec2(w * i as f32, 0.0),
                    egui::vec2(w + 0.5, rect.height()),
                );
                ui.painter()
                    .rect_filled(r, 0.0, Color32::from_rgb(c[0], c[1], c[2]));
            }
            ui.horizontal(|ui| {
                ui.label(RichText::new(display::scale_label(-scale)).small());
                ui.label(RichText::new("0").small());
                ui.label(RichText::new(display::scale_label(scale)).small());
            });
            ui.label(
                RichText::new(
                    "convex positive (red), concave negative (blue), about the face's \
                     outward normal; one scale for both views; grey: no value",
                )
                .small(),
            );
        } else if mode == DisplayMode::Zebra {
            ui.label(
                RichText::new(
                    "zebra: a stripe that runs on across an edge is tangent-continuous \
                     there; one that also bends smoothly is curvature-continuous",
                )
                .small(),
            );
        } else if mode == DisplayMode::Iso {
            ui.horizontal(|ui| {
                for (c, t) in display::ISO_COLOURS.into_iter().zip(["u lines", "v lines"]) {
                    let (rect, _) = ui.allocate_exact_size(egui::vec2(14.0, 4.0), Sense::hover());
                    ui.painter()
                        .rect_filled(rect, 0.0, Color32::from_rgb(c[0], c[1], c[2]));
                    ui.label(t);
                }
            });
        }
    }

    /// The case's test points (PF5896): name, status and row of each; picking one sets every
    /// parameter and the mode, and editing any of them leaves it ("custom"). Whether it was
    /// picked is read from the values, so no edit path need forget it. True when a point was
    /// picked (the parameters changed).
    fn points_ui(&mut self, ui: &mut egui::Ui) -> bool {
        if let Some(e) = &self.test_points.error {
            ui.colored_label(Color32::LIGHT_RED, e);
        }
        if self.test_points.list().is_empty() {
            return false;
        }
        let current = self.test_points.current(&self.point, self.mode);
        let mut pick = None;
        egui::CollapsingHeader::new(RichText::new("test points").strong())
            .default_open(true)
            .show(ui, |ui| {
                ui.label(
                    RichText::new(match current {
                        Some(i) => format!(
                            "point: {}",
                            self.test_points
                                .list()
                                .get(i)
                                .map_or("", |p| p.name.as_str())
                        ),
                        None => "custom".to_string(),
                    })
                    .small(),
                );
                for (i, p) in self.test_points.list().iter().enumerate() {
                    let row = p
                        .row
                        .as_ref()
                        .map_or_else(String::new, |r| format!(" [{r}]"));
                    let label = format!("{}{row}: {}", p.name, points::status_text(p));
                    if ui
                        .selectable_label(current == Some(i), label)
                        .on_hover_text(&p.note)
                        .clicked()
                    {
                        pick = Some(i);
                    }
                }
                if let Some(p) = current.and_then(|i| self.test_points.list().get(i)) {
                    ui.label(RichText::new(&p.note).small());
                    if let Some(sig) = &p.signature {
                        ui.label(RichText::new(format!("signature {sig}")).small());
                    }
                    // the CI's judgement is of the Full check: say so when it is that
                    match self.report.as_ref().filter(|(s, _)| *s == Scope::Full) {
                        Some((_, r)) if !self.building => {
                            ui.label(
                                RichText::new(format!("now: {}", points::live_text(p, r))).small(),
                            );
                        }
                        _ => {
                            ui.label(RichText::new("Full check for its standing").small());
                        }
                    }
                }
            });
        if let Some(i) = pick {
            match self
                .test_points
                .pick(i, &self.params, &mut self.point, &mut self.mode)
            {
                Ok(()) => return true,
                Err(e) => self.test_points.error = Some(e),
            }
        }
        false
    }

    fn right(&mut self, ui: &mut egui::Ui) {
        egui::ScrollArea::vertical().show(ui, |ui| {
            if self.building {
                ui.label(RichText::new("building...").italics());
            }
            if self.beside {
                self.beside_table(ui);
                self.pin_view_panel(ui);
                ui.separator();
            }
            self.timing_table(ui);
            let Some(b) = &self.built else { return };
            if let Err(e) = &b.case {
                ui.colored_label(Color32::LIGHT_RED, format!("case refused: {e}"));
            }
            if let Some(scope) = self.checking {
                ui.label(RichText::new(format!("{} running...", check_name(scope))).italics());
            }
            if let Some((scope, why)) = &self.check_failed {
                ui.colored_label(
                    Color32::LIGHT_RED,
                    format!("{} did not run: {why}", check_name(*scope)),
                );
            }
            if let Some((scope, r)) = &self.report {
                report(ui, *scope, r);
            }
            if let Some((why, what)) = &b.failed {
                ui.colored_label(Color32::LIGHT_RED, why);
                ui.label(what);
            }
            if let Err(e) = &b.scene {
                ui.colored_label(Color32::LIGHT_RED, format!("no body to show: {e}"));
            }
            let mut pick = None;
            if let Ok(s) = &b.scene {
                for u in &s.unmeshed {
                    ui.colored_label(Color32::YELLOW, u);
                }
                ui.separator();
                ui.label(RichText::new("picked").strong());
                match self.pick {
                    Some(p) => {
                        for l in details(s, &s.verts, p) {
                            ui.label(RichText::new(l).small());
                        }
                    }
                    None => {
                        ui.label("nothing (click the body)");
                    }
                }
                egui::CollapsingHeader::new(format!("faces ({})", s.faces.len())).show(ui, |ui| {
                    for (i, f) in s.faces.iter().enumerate() {
                        let on = self.pick == Some(Pick::Face(i));
                        if ui
                            .selectable_label(on, format!("{} {}", f.id, f.kind))
                            .clicked()
                        {
                            pick = Some(Pick::Face(i));
                        }
                    }
                });
                egui::CollapsingHeader::new(format!("edges ({})", s.edges.len())).show(ui, |ui| {
                    for (i, e) in s.edges.iter().enumerate() {
                        let on = self.pick == Some(Pick::Edge(i));
                        if ui
                            .selectable_label(on, format!("{} {}", e.id, e.kind))
                            .clicked()
                        {
                            pick = Some(Pick::Edge(i));
                        }
                    }
                });
            }
            if let Some(p) = pick {
                self.pick = Some(p);
                self.upload();
            }
        });
    }

    /// The solidcore view's source and scx's check toggle (PF5920).
    fn source_choice(&mut self, ui: &mut egui::Ui) {
        let was = self.pin_source;
        egui::ComboBox::from_label("solidcore view")
            .selected_text(self.pin_source.label())
            .show_ui(ui, |ui| {
                for s in PinSource::ALL {
                    ui.selectable_value(&mut self.pin_source, s, s.label());
                }
            });
        if self.pin_source != was {
            self.pin_pick = None;
            self.upload();
        }
        if ui
            .checkbox(&mut self.pin_check, "scx check of the solidcore body")
            .on_hover_text(
                "scx's Full check of the pin's body read into scx, beside the pin's own check; \
                 what only one check finds is marked on the solidcore view",
            )
            .changed()
        {
            if self.pin_check && self.side().is_some_and(|s| s.view.check.is_none()) {
                self.ask_pin();
            }
            self.upload();
        }
    }

    /// The solidcore view's source, the face picked on it and scx's check of the pin's body
    /// beside the pin's (PF5920, PF5921).
    fn pin_view_panel(&mut self, ui: &mut egui::Ui) {
        let Some(s) = self.side() else { return };
        let v = &s.view;
        ui.separator();
        ui.label(RichText::new(format!("solidcore view: {}", self.pin_source.label())).strong());
        if let Some(p) = v
            .sources
            .get(usize::from(self.pin_source == PinSource::ScxMesher))
        {
            ui.label(RichText::new(format!("geometry: {}", p.geometry)).small());
            ui.label(RichText::new(format!("mesh: {}", p.mesh)).small());
            ui.label(RichText::new(format!("check: {}", p.check)).small());
            if let Some(why) = p.why.as_ref().filter(|_| !p.available) {
                ui.colored_label(Color32::LIGHT_RED, format!("not shown: {why}"));
            }
        }
        let mut pick = None;
        ui.label(RichText::new("picked on solidcore").strong());
        let scene = self.pin_scene();
        match self.pin_pick {
            Some(p) => {
                for l in self.pin_details(p) {
                    ui.label(RichText::new(l).small());
                }
            }
            None => {
                ui.label("nothing (click the solidcore view)");
            }
        }
        if let Some(sc) = scene {
            egui::CollapsingHeader::new(format!("solidcore faces ({})", sc.faces.len()))
                .id_salt("pin faces")
                .show(ui, |ui| {
                    for (i, f) in sc.faces.iter().enumerate() {
                        let on = self.pin_pick == Some(Pick::Face(i));
                        if ui
                            .selectable_label(on, format!("{} {}", f.id, f.kind))
                            .clicked()
                        {
                            pick = Some(Pick::Face(i));
                        }
                    }
                });
        }
        if self.pin_check {
            ui.separator();
            ui.label(RichText::new("scx check of the solidcore body").strong());
            match &v.check {
                None => {
                    let why = v
                        .check_source
                        .why
                        .clone()
                        .unwrap_or_else(|| "not run".to_string());
                    ui.label(if self.pairing.waiting() {
                        "running...".to_string()
                    } else {
                        format!("none: {why}")
                    });
                }
                Some(c) => {
                    for l in crate::source::check_lines(c) {
                        let colour = if l.1 {
                            let [r, g, b] = crate::source::ONE_SIDE;
                            Color32::from_rgb(r, g, b)
                        } else {
                            ui.visuals().text_color()
                        };
                        ui.colored_label(colour, l.0);
                    }
                }
            }
        }
        if let Some(p) = pick {
            self.pin_pick = Some(p);
            self.upload();
        }
    }

    /// The two kernels' numbers side by side, a differing row marked.
    fn beside_table(&self, ui: &mut egui::Ui) {
        ui.label(RichText::new("scx beside solidcore (the pin)").strong());
        if self.pairing.waiting() {
            ui.label(RichText::new("solidcore running...").italics());
        }
        if let Some(e) = self.pairing.error(self.seq) {
            ui.colored_label(Color32::LIGHT_RED, format!("no solidcore side: {e}"));
        }
        let Some(s) = self.side() else { return };
        let differ = Color32::from_rgb(200, 60, 0);
        // the scope with the standing, so it stays in sight above a long table (zzHG)
        ui.label(format!(
            "standing: {}{} ({})",
            s.standing,
            s.verdict
                .as_ref()
                .map_or_else(String::new, |v| format!(", bodies {v}")),
            s.scope()
        ));
        if let Some(e) = &s.edges {
            ui.label(format!("edges paired: {e}"));
        }
        egui::Grid::new("beside")
            .striped(true)
            .num_columns(3)
            .show(ui, |ui| {
                ui.label("");
                ui.label(RichText::new("scx").strong());
                ui.label(RichText::new("solidcore").strong());
                ui.end_row();
                for r in crate::pin::rows(s) {
                    let cell = |t: &str| {
                        let t = RichText::new(t);
                        if r.differs {
                            t.color(differ).strong()
                        } else {
                            t
                        }
                    };
                    ui.label(cell(&format!(
                        "{}{}",
                        if r.differs { "* " } else { "" },
                        r.what
                    )));
                    ui.label(cell(&r.scx));
                    ui.label(cell(&r.pin));
                    ui.end_row();
                }
            });
        if let Some(g) = s.volume_gap {
            ui.label(RichText::new(format!("volume gap {g:.3e}")).small());
        }
        if !s.scx_edges.is_empty() || !s.pin_edges.is_empty() {
            ui.label(
                RichText::new(format!(
                    "no partner: scx {} / solidcore {}",
                    s.scx_edges.join(" "),
                    s.pin_edges.join(" ")
                ))
                .color(differ),
            );
        }
        if !s.scx_unresolved.is_empty() {
            let [r, g, b] = crate::scene::UNRESOLVED;
            ui.label(
                RichText::new(format!(
                    "neither paired nor proved apart: scx {}",
                    s.scx_unresolved.join(" ")
                ))
                .color(Color32::from_rgb(r, g, b)),
            );
        }
        // the scope the comparison ran at, as it says; beside a Full report of the viewer's
        // own, that the comparison is not it (row PF5778)
        let own_full = matches!(self.report, Some((Scope::Full, _)));
        let note = if own_full && s.check.as_deref() != Some("full") {
            "; the Full report beside it is the viewer's own check, not this comparison's"
        } else {
            ""
        };
        ui.label(
            RichText::new(format!(
                "scx's numbers here are the comparison's ({}){note}",
                s.scope()
            ))
            .small(),
        );
    }

    /// Each kernel's time for the request shown, measured where the work ran (PF5889).
    fn timing_table(&self, ui: &mut egui::Ui) {
        let rows = crate::pin::timing_rows(&self.scx_times, self.side());
        if rows.is_empty() {
            return;
        }
        egui::CollapsingHeader::new(RichText::new("timings (in-process)").strong())
            .default_open(true)
            .show(ui, |ui| {
                egui::Grid::new("timings")
                    .striped(true)
                    .num_columns(2)
                    .show(ui, |ui| {
                        for (what, t) in rows {
                            ui.label(what);
                            ui.label(t);
                            ui.end_row();
                        }
                    });
            });
        ui.separator();
    }

    fn view(&mut self, ui: &mut egui::Ui) {
        if let Some(name) = &self.missing {
            ui.centered_and_justified(|ui| {
                ui.label(
                    RichText::new(crate::link::missing_text(name))
                        .size(22.0)
                        .color(Color32::LIGHT_RED),
                );
            });
            return;
        }
        let (whole, response) =
            ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        // side by side: scx on the left, the pin on the right, one camera for both
        let (rect, pin_rect) = if self.beside {
            let mid = whole.center().x;
            (
                egui::Rect::from_min_max(whole.min, egui::pos2(mid - 1.0, whole.max.y)),
                Some(egui::Rect::from_min_max(
                    egui::pos2(mid + 1.0, whole.min.y),
                    whole.max,
                )),
            )
        } else {
            (whole, None)
        };
        let aspect = f64::from(rect.width() / rect.height().max(1.0));
        let shift = ui.input(|i| i.modifiers.shift);
        let d = response.drag_delta();
        let (dx, dy) = (f64::from(d.x), f64::from(d.y));
        if response.dragged_by(egui::PointerButton::Secondary)
            || response.dragged_by(egui::PointerButton::Middle)
            || (shift && response.dragged_by(egui::PointerButton::Primary))
        {
            self.camera.pan(dx, dy, f64::from(rect.height()));
        } else if response.dragged_by(egui::PointerButton::Primary) {
            self.camera.orbit(dx, dy);
        }
        if response.hovered() {
            let scroll = ui.input(|i| i.smooth_scroll_delta.y);
            if scroll != 0.0 {
                self.camera.zoom(f64::from(scroll));
            }
        }
        let eye = self.camera.eye(aspect);
        if response.clicked()
            && let Some(at) = response.interact_pointer_pos()
            && rect.contains(at)
            && let Some(s) = self.scene()
        {
            self.pick = pick_at(s, &s.verts, &eye, rect, at, self.edges);
            self.upload();
        }
        // a click on the solidcore view picks on the mesh it draws, whichever source (PF5921)
        if response.clicked()
            && let (Some(at), Some(r)) = (response.interact_pointer_pos(), pin_rect)
            && r.contains(at)
        {
            let eye = self.camera.eye(f64::from(r.width() / r.height().max(1.0)));
            self.pin_pick = self
                .pin_scene()
                .and_then(|s| pick_at(s, self.pin_verts(), &eye, r, at, self.edges));
            self.upload();
        }
        self.hover_at(&response, rect, pin_rect);
        ui.painter()
            .rect_filled(whole, 0.0, Color32::from_rgb(200, 204, 210));
        ui.painter()
            .rect_filled(rect, 0.0, Color32::from_rgb(235, 238, 242));
        if let Some(r) = pin_rect {
            ui.painter()
                .rect_filled(r, 0.0, Color32::from_rgb(238, 236, 230));
        }
        if self.gpu {
            ui.painter().add(egui_wgpu::Callback::new_paint_callback(
                rect,
                render::Frame {
                    slot: 0,
                    shade: self.view.mode.shade(),
                    view_proj: eye.matrix(),
                    eye: eye.at.map(|x| x as f32),
                    geometry: Arc::clone(&self.geometry),
                },
            ));
            if let Some(r) = pin_rect {
                let eye = self.camera.eye(f64::from(r.width() / r.height().max(1.0)));
                ui.painter().add(egui_wgpu::Callback::new_paint_callback(
                    r,
                    render::Frame {
                        slot: 1,
                        shade: self.view.mode.shade(),
                        view_proj: eye.matrix(),
                        eye: eye.at.map(|x| x as f32),
                        geometry: Arc::clone(&self.pin_geometry),
                    },
                ));
            }
        } else {
            ui.painter().text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "no wgpu device: the body cannot be drawn",
                egui::FontId::proportional(16.0),
                Color32::DARK_RED,
            );
        }
        // the outcome beside the body: what is drawn, and how it stands
        let mut lines = Vec::new();
        if self.building {
            lines.push(("building...".to_string(), Color32::from_rgb(60, 60, 70)));
        }
        if let Some(p) = &self.built_point {
            lines.push((
                format!("shown: {}", point_text(p, &self.point)),
                Color32::from_rgb(170, 110, 20),
            ));
        }
        if let Some(b) = &self.built {
            if let Err(e) = &b.scene {
                lines.push((e.clone(), Color32::from_rgb(200, 40, 40)));
            }
            if let Some((why, what)) = &b.failed {
                lines.push((why.clone(), Color32::from_rgb(200, 40, 40)));
                lines.push((what.clone(), Color32::from_rgb(60, 60, 70)));
            }
        }
        if let Some((scope, r)) = &self.report {
            lines.push((
                format!(
                    "{}: {} (rank {}), {}",
                    r.mode.name(),
                    r.outcome.name,
                    r.outcome.rank,
                    check_name(*scope)
                ),
                rank_colour(r.outcome.rank),
            ));
        }
        if let Some((scope, why)) = &self.check_failed {
            lines.push((
                format!("{} did not run: {why}", check_name(*scope)),
                Color32::from_rgb(200, 40, 40),
            ));
        }
        if let Some(scope) = self.checking {
            lines.push((
                format!("{} running...", check_name(scope)),
                Color32::from_rgb(60, 60, 70),
            ));
        }
        if pin_rect.is_some() {
            lines.insert(0, ("scx".to_string(), Color32::from_rgb(20, 20, 26)));
        }
        overlay(ui, rect, lines);
        if !self.timings.is_empty() {
            let t: Vec<String> = self
                .timings
                .iter()
                .map(|(k, v)| format!("{k} {v:.2} s"))
                .collect();
            let painter = ui.painter().with_clip_rect(whole);
            let galley = painter.layout_no_wrap(
                format!("edit to screen: {}", t.join(", ")),
                egui::FontId::proportional(12.0),
                Color32::from_rgb(60, 60, 70),
            );
            let pos = whole.left_bottom() + egui::vec2(10.0, -8.0 - galley.size().y);
            backed(&painter, vec![(pos, galley)]);
        }
        if let Some(r) = pin_rect {
            overlay(ui, r, self.pin_lines());
        }
        self.show_hover(ui, response, rect, pin_rect);
    }

    /// Finds what the pointer is over on either view (PF5985): a vertex, an edge or a face,
    /// as a click there would pick; none while dragging. Found again only when the pointer,
    /// the camera or the scenes changed since the last frame.
    fn hover_at(&mut self, response: &egui::Response, rect: egui::Rect, pin: Option<egui::Rect>) {
        let at = response.hover_pos().filter(|_| !response.dragged());
        let Some(at) = at else {
            self.hover = None;
            return;
        };
        let key = (at, self.camera, self.generations);
        if self.hover.is_some_and(|h| h.key == key) {
            return;
        }
        let on_pin = pin.filter(|r| r.contains(at));
        let pick = if let Some(r) = on_pin {
            let eye = self.camera.eye(f64::from(r.width() / r.height().max(1.0)));
            self.pin_scene()
                .and_then(|s| pick_at(s, self.pin_verts(), &eye, r, at, self.edges))
        } else if rect.contains(at) {
            let eye = self
                .camera
                .eye(f64::from(rect.width() / rect.height().max(1.0)));
            self.scene()
                .and_then(|s| pick_at(s, &s.verts, &eye, rect, at, self.edges))
        } else {
            None
        };
        self.hover = Some(Hover {
            key,
            pin: on_pin.is_some(),
            pick,
        });
    }

    /// Outlines the hovered edge or vertex on its view and shows its details beside the
    /// pointer (PF5985): the lines written when the scene was made, nothing computed here.
    fn show_hover(
        &self,
        ui: &egui::Ui,
        response: egui::Response,
        rect: egui::Rect,
        pin: Option<egui::Rect>,
    ) {
        let Some(Hover {
            pin: on_pin,
            pick: Some(pick),
            ..
        }) = self.hover
        else {
            return;
        };
        let (scene, verts, r) = match (on_pin, pin) {
            (true, Some(r)) => (self.pin_scene(), self.pin_verts(), r),
            _ => (
                self.scene(),
                self.scene().map_or(&[][..], |s| &s.verts),
                rect,
            ),
        };
        let Some(scene) = scene else { return };
        let lines = if on_pin {
            self.pin_details(pick)
        } else {
            details(scene, verts, pick)
        };
        let eye = self.camera.eye(f64::from(r.width() / r.height().max(1.0)));
        let to_screen = |p: [f64; 3]| {
            eye.project(p).map(|q| {
                egui::pos2(
                    r.left() + ((q[0] + 1.0) / 2.0) as f32 * r.width(),
                    r.top() + ((1.0 - q[1]) / 2.0) as f32 * r.height(),
                )
            })
        };
        let painter = ui.painter().with_clip_rect(r);
        let [cr, cg, cb] = HOVERED;
        let stroke = egui::Stroke::new(3.0, Color32::from_rgb(cr, cg, cb));
        match pick {
            Pick::Edge(i) => {
                if let Some(e) = scene.edges.get(i) {
                    let pts: Vec<Option<egui::Pos2>> =
                        e.points.iter().map(|p| to_screen(*p)).collect();
                    for w in pts.windows(2) {
                        if let [Some(a), Some(b)] = w {
                            painter.line_segment([*a, *b], stroke);
                        }
                    }
                }
            }
            Pick::Vertex(i) => {
                if let Some(c) = verts.get(i).and_then(|v| to_screen(v.at)) {
                    painter.circle_stroke(c, 6.0, stroke);
                }
            }
            Pick::Face(_) => {}
        }
        if !lines.is_empty() {
            response.on_hover_ui_at_pointer(|ui| {
                let mut it = lines.iter();
                if let Some(head) = it.next() {
                    ui.label(RichText::new(head).strong());
                }
                for l in it {
                    ui.label(RichText::new(l).small());
                }
            });
        }
    }

    /// The lines drawn over the pin's view: what it is, how it stands, or why it is empty.
    fn pin_lines(&self) -> Vec<(String, Color32)> {
        let grey = Color32::from_rgb(60, 60, 70);
        let red = Color32::from_rgb(200, 40, 40);
        let mut lines = vec![(
            format!("solidcore (the pin): {}", self.pin_source.label()),
            Color32::from_rgb(20, 20, 26),
        )];
        if !self.comparable() && crate::pin::local_only() {
            lines.push(("local only (edited script)".to_string(), grey));
        }
        if self.pairing.waiting() {
            lines.push(("solidcore running...".to_string(), grey));
        }
        if let Some(e) = self.pairing.error(self.seq) {
            lines.push((e.to_string(), red));
        }
        if let Some(s) = self.side() {
            let (name, rank) = &s.pin.outcome;
            let colour = match rank {
                4 => rank_colour(4),
                0 => rank_colour(0),
                _ => rank_colour(1),
            };
            lines.push((format!("pin: {name}"), colour));
            if let Some(n) = &s.pin.not_made {
                lines.push((format!("not made: {n}"), red));
            }
            let shown = match self.pin_source {
                PinSource::Full => s.view.full.as_ref().err(),
                PinSource::ScxMesher => s.scene.as_ref().err(),
            };
            if let Some(e) = shown {
                lines.push((e.clone(), grey));
            }
            if self.pin_check
                && let Some(c) = &s.view.check
            {
                let agree = match c.verdicts_agree {
                    Some(true) => "agree",
                    Some(false) => "DISAGREE",
                    None => "not both run",
                };
                lines.push((format!("scx check of this body: verdicts {agree}"), grey));
            }
            lines.push((format!("standing: {} ({})", s.standing, s.scope()), grey));
        }
        lines
    }
}

/// What a click at `at` in the view `rect` (seen by `eye`) picks on `scene`: an edge within
/// 6 pixels where edges are drawn, else the nearest face under the pointer.
fn pick_at(
    scene: &Scene,
    verts: &[crate::scene::VertexInfo],
    eye: &crate::camera::Eye,
    rect: egui::Rect,
    at: egui::Pos2,
    edges: bool,
) -> Option<Pick> {
    let v = [
        f64::from((at.x - rect.left()) / rect.width()) * 2.0 - 1.0,
        1.0 - f64::from((at.y - rect.top()) / rect.height()) * 2.0,
    ];
    let to_pixels = |q: [f64; 2]| {
        [
            (q[0] + 1.0) / 2.0 * f64::from(rect.width()),
            (1.0 - q[1]) / 2.0 * f64::from(rect.height()),
        ]
    };
    let px = to_pixels(v);
    let edge = edges
        .then(|| {
            scene.pick_edge(px, 6.0, eye.ray(v[0], v[1]), |p| {
                eye.project(p).map(to_pixels)
            })
        })
        .flatten();
    let (o, dir) = eye.ray(v[0], v[1]);
    // a vertex within 7 pixels before an edge, where edges are drawn (PF5985)
    let vertex = edges
        .then(|| scene.pick_vertex(verts, px, 7.0, (o, dir), |p| eye.project(p).map(to_pixels)))
        .flatten();
    vertex
        .map(Pick::Vertex)
        .or_else(|| edge.map(Pick::Edge))
        .or_else(|| scene.pick_face(o, dir).map(|(f, _)| Pick::Face(f)))
}

/// What the details say of `pick` on `scene` (PF5985): its kind and id as the lists name it,
/// then the lines written when the scene was made (`verts`: the vertices a vertex pick
/// indexes).
pub fn details(scene: &Scene, verts: &[crate::scene::VertexInfo], pick: Pick) -> Vec<String> {
    let (head, about) = match pick {
        Pick::Face(i) => match scene.faces.get(i) {
            Some(f) => (format!("face {}", f.id), &f.about),
            None => return Vec::new(),
        },
        Pick::Edge(i) => match scene.edges.get(i) {
            Some(e) => (format!("edge {}", e.id), &e.about),
            None => return Vec::new(),
        },
        Pick::Vertex(i) => match verts.get(i) {
            Some(v) => (format!("vertex {}", v.id), &v.about),
            None => return Vec::new(),
        },
    };
    let mut out = vec![head];
    if about.is_empty() {
        // a scene from the pin's own mesh: only its id and kind
        if let Pick::Face(i) = pick
            && let Some(f) = scene.faces.get(i)
        {
            out.push(f.kind.to_string());
        }
    }
    out.extend(about.iter().cloned());
    out
}

/// The vertex data for `scene` (none: nothing drawn), `pick` highlighted; faces and edges as
/// switched, a failed operation's target edges and the entities its error names, the edges
/// the other kernel's body has no partner for and the picked edge always drawn.
pub fn geometry(
    scene: Option<&Scene>,
    pick: Option<Pick>,
    faces: bool,
    edges: bool,
    view: View,
    scale: f64,
) -> Geometry {
    let mut g = Geometry::default();
    let Some(s) = scene else { return g };
    if faces {
        for (t, ((tri, n), f)) in s
            .triangles
            .iter()
            .zip(&s.normals)
            .zip(&s.face_of)
            .enumerate()
        {
            let mut c = s.faces.get(*f).map_or([128, 128, 128], |f| {
                if f.named {
                    crate::scene::NAMED
                } else {
                    f.tint.unwrap_or_else(|| kind_colour(f.kind))
                }
            });
            if pick == Some(Pick::Face(*f)) {
                c = c.map(|x| x / 3 + 170);
            }
            let corners = s.bend.corners.get(t);
            for (j, (k, normal)) in tri.iter().zip(n).enumerate() {
                if let Some(p) = s.positions.get(*k as usize) {
                    // a colour map is read per corner from the exact surface
                    let c = match view
                        .mode
                        .value_at(corners.and_then(|c| c.get(j)).map(|c| c.k))
                    {
                        Some(v) => display::map_colour(v, scale),
                        None if view.mode.unit().is_some() => [140, 140, 140],
                        None => c,
                    };
                    Geometry::push(&mut g.faces, *p, *normal, linear(c));
                }
            }
        }
    }
    if view.mode == DisplayMode::Iso {
        iso_lines(s, &mut g);
    }
    if view.normals {
        let c = linear(display::NORMAL_COLOUR);
        let len = s.radius * display::NORMAL_LENGTH;
        let mut seen = std::collections::HashSet::new();
        for (tri, n) in s.triangles.iter().zip(&s.normals) {
            for (k, normal) in tri.iter().zip(n) {
                let Some(p) = s.positions.get(*k as usize) else {
                    continue;
                };
                if seen.insert((*k, normal.map(f64::to_bits))) {
                    let q = display::lerp(
                        *p,
                        [p[0] + normal[0], p[1] + normal[1], p[2] + normal[2]],
                        len,
                    );
                    Geometry::push(&mut g.lines, *p, [0.0; 3], c);
                    Geometry::push(&mut g.lines, q, [0.0; 3], c);
                }
            }
        }
    }
    for (i, e) in s.edges.iter().enumerate() {
        let picked = pick == Some(Pick::Edge(i));
        if !edges && !picked && !e.target && !e.differs && !e.unresolved && !e.named {
            continue;
        }
        let c = linear(if picked {
            PICKED
        } else if e.named {
            crate::scene::NAMED
        } else if e.target {
            crate::scene::TARGET
        } else if e.differs {
            crate::scene::DIFFERS
        } else if e.unresolved {
            crate::scene::UNRESOLVED
        } else {
            [20, 20, 26]
        });
        for w in e.points.windows(2) {
            if let [a, b] = w {
                Geometry::push(&mut g.lines, *a, [0.0; 3], c);
                Geometry::push(&mut g.lines, *b, [0.0; 3], c);
            }
        }
    }
    // the vertices the error names, and the picked vertex: a cross of three short strokes,
    // 6% of the scene's size
    let r = s.radius * 0.06;
    let picked = match pick {
        Some(Pick::Vertex(i)) => s.verts.get(i).map(|v| (v.at, PICKED)),
        _ => None,
    };
    let named = s.vertices.iter().map(|v| (v.at, crate::scene::NAMED));
    for (at, c) in named.chain(picked) {
        let c = linear(c);
        for axis in 0..3 {
            let (mut a, mut b) = (at, at);
            if let (Some(x), Some(y)) = (a.get_mut(axis), b.get_mut(axis)) {
                *x -= r;
                *y += r;
            }
            Geometry::push(&mut g.lines, a, [0.0; 3], c);
            Geometry::push(&mut g.lines, b, [0.0; 3], c);
        }
    }
    g
}

/// Each face's iso-parametric lines, `u` then `v` in their colours, cut from the face's mesh
/// triangles by the parameters read from the exact surface.
fn iso_lines(s: &Scene, g: &mut Geometry) {
    let colours = display::ISO_COLOURS.map(linear);
    for (t, (tri, f)) in s.triangles.iter().zip(&s.face_of).enumerate() {
        let (Some(corners), Some(iso)) = (s.bend.corners.get(t), s.bend.iso.get(*f)) else {
            continue;
        };
        let pts: Vec<[f64; 3]> = tri
            .iter()
            .filter_map(|k| s.positions.get(*k as usize).copied())
            .collect();
        let [a, b, c] = pts.as_slice() else { continue };
        let uv = corners.map(|c| c.uv);
        for (d, [p, q]) in display::iso_segments(uv, [*a, *b, *c], *iso) {
            let Some(c) = colours.get(d) else { continue };
            Geometry::push(&mut g.lines, p, [0.0; 3], *c);
            Geometry::push(&mut g.lines, q, [0.0; 3], *c);
        }
    }
}

/// The backing under the view's text: the panel's light grey, nearly opaque, so a line stays
/// legible wherever the body lies under it (row PF5927: orange on the body's grey faces read
/// as hidden).
const BACKING: Color32 = Color32::from_rgba_premultiplied(232, 235, 240, 235);

/// The margin between the text and the edge of its backing, points.
const BACKING_MARGIN: f32 = 4.0;

/// Draws `lines` over the top left of `rect`, on one backing drawn after the 3D view's paint
/// callback (so above the body), clipped to `rect`.
fn overlay(ui: &egui::Ui, rect: egui::Rect, lines: Vec<(String, Color32)>) {
    let painter = ui.painter().with_clip_rect(rect);
    let font = egui::FontId::proportional(15.0);
    let mut at = rect.left_top() + egui::vec2(10.0, 10.0);
    let placed: Vec<_> = lines
        .into_iter()
        .map(|(text, colour)| {
            let galley = painter.layout_no_wrap(text, font.clone(), colour);
            let pos = at;
            at.y += galley.size().y + 4.0;
            (pos, galley)
        })
        .collect();
    backed(&painter, placed);
}

/// Draws each galley at its position on one backing that covers them all.
fn backed(painter: &egui::Painter, placed: Vec<(egui::Pos2, Arc<egui::Galley>)>) {
    let Some(cover) = placed
        .iter()
        .map(|(pos, g)| egui::Rect::from_min_size(*pos, g.size()))
        .reduce(egui::Rect::union)
    else {
        return;
    };
    painter.rect_filled(cover.expand(BACKING_MARGIN), 3.0, BACKING);
    for (pos, galley) in placed {
        painter.galley(pos, galley, Color32::BLACK);
    }
}

/// The colour of an outcome rank: 4 clean to 0 not made.
fn rank_colour(rank: u8) -> Color32 {
    match rank {
        4 => Color32::from_rgb(40, 150, 60),
        3 => Color32::from_rgb(200, 150, 20),
        2 => Color32::from_rgb(220, 110, 20),
        _ => Color32::from_rgb(210, 40, 40),
    }
}

fn list(ui: &mut egui::Ui, title: &str, items: &[String]) {
    ui.label(RichText::new(format!("{title} ({})", items.len())).strong());
    for i in items {
        ui.label(format!("  {i}"));
    }
}

/// What a check at `scope` is called: the per-edit one is never shown as the Full one.
fn check_name(scope: Scope) -> &'static str {
    match scope {
        Scope::Full => "Full check",
        _ => "Feature check",
    }
}

/// A mode's report checked at `scope`: outcome, why not made, counts, volume, area, debts,
/// findings.
fn report(ui: &mut egui::Ui, scope: Scope, r: &ModeReport) {
    ui.label(
        RichText::new(match scope {
            Scope::Full => "Full check: every test, the face pairs too",
            _ => "Feature check (each edit): every test but the face pairs",
        })
        .strong(),
    );
    ui.label(
        RichText::new(format!(
            "{}: {} (rank {})",
            r.mode.name(),
            r.outcome.name,
            r.outcome.rank
        ))
        .color(rank_colour(r.outcome.rank))
        .strong()
        .size(16.0),
    );
    if let Some(n) = &r.not_made {
        ui.colored_label(
            Color32::LIGHT_RED,
            format!("not made: node {} - {} ({})", n.node, n.name, n.kind),
        );
        if !n.entities.is_empty() {
            let named: Vec<String> = n
                .entities
                .iter()
                .map(|(node, x)| format!("node {node} {x}"))
                .collect();
            ui.label(format!(
                "the error names, on its inputs: {}",
                named.join(", ")
            ));
        }
    }
    if let Some([f, e, v]) = r.counts {
        ui.label(format!("faces {f}, edges {e}, vertices {v}"));
    }
    if let Some((v, err)) = r.volume {
        ui.label(format!("volume {v:.9} (+/- {err:.1e})"));
    }
    if let Some((a, err)) = r.area {
        ui.label(format!("area {a:.9} (+/- {err:.1e})"));
    }
    if let Some(c) = &r.nurbs {
        let words = crate::pin::nurbs_text(Some(&c.json())).unwrap_or_default();
        let line = format!("NURBS inputs of node {}: {words}", c.node);
        if c.exact() {
            ui.label(line);
        } else {
            ui.colored_label(Color32::LIGHT_RED, line);
        }
    }
    ui.separator();
    list(ui, &format!("{} findings", check_name(scope)), &r.findings);
    if r.undecided > 0 {
        ui.label(format!("undecided checks: {}", r.undecided));
    }
    list(ui, "Owed", &r.owed);
    list(ui, "other warnings", &r.warnings);
    list(ui, "unmet expectations", &r.unmet);
    ui.label(RichText::new(format!("work {}", r.work)).small());
}

/// Whether a choice is an off/on switch, drawn as a checkbox.
fn is_switch(options: &[String]) -> bool {
    matches!(options, [a, b] if a == "off" && b == "on")
}

/// The values of `shown` that differ from the current point `now`, as `name=value (now x)`:
/// the label of a body shown for an older value while a drag goes on.
fn point_text(shown: &Point, now: &Point) -> String {
    let text = |v: &Value| match v {
        Value::Num(x) => format!("{x:.3}"),
        Value::Text(t) => t.clone(),
    };
    shown
        .iter()
        .filter(|(k, v)| now.get(*k) != Some(*v))
        .map(|(k, v)| {
            let n = now
                .get(k)
                .map_or_else(String::new, |n| format!(" (now {})", text(n)));
            format!("{k}={}{n}", text(v))
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// A timing line: the browser's console, or stderr natively.
fn log(line: &str) {
    #[cfg(target_arch = "wasm32")]
    web_sys::console::log_1(&wasm_bindgen::JsValue::from_str(line));
    #[cfg(not(target_arch = "wasm32"))]
    eprintln!("{line}");
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        self.now = ui.input(|i| i.time);
        for done in self.runner.poll() {
            self.take(done);
        }
        // a held drag left alone counts as stopped after the settle time: a frame then
        let actions = self.sched.on(Event::Tick { now: self.now });
        self.act(actions);
        if let Some(dt) = self.sched.settle_in(self.now) {
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_secs_f64(dt));
        }
        for done in self.pins.poll() {
            self.take_pin(done);
        }
        for e in self.courier.poll() {
            self.take_errand(e);
        }
        #[cfg(not(target_arch = "wasm32"))]
        self.poll_connect();
        egui::Panel::left("case")
            .default_size(280.0)
            .min_size(260.0)
            .show(ui, |ui| self.left(ui));
        if self.editor.open && self.missing.is_none() {
            let edited = self.running.is_some();
            let mut act = None;
            egui::Panel::left("script")
                .default_size(380.0)
                .min_size(260.0)
                .show(ui, |ui| act = self.editor.ui(ui, self.now, edited));
            if let Some(a) = act {
                self.edit_script(&a);
            }
            if let Some(due) = self.editor.pending() {
                ui.ctx()
                    .request_repaint_after(std::time::Duration::from_secs_f64(
                        (due - self.now).max(0.0),
                    ));
            }
        }
        egui::Panel::right("report")
            .default_size(340.0)
            .min_size(320.0)
            .show(ui, |ui| self.right(ui));
        let ctx = ui.ctx().clone();
        self.report_window(&ctx);
        egui::CentralPanel::no_frame().show(ui, |ui| self.view(ui));
    }
}

/// The Report window's form: what was captured (read-only), the description and which
/// parameters matter.
fn report_form(ui: &mut egui::Ui, c: &crate::report::Capture, d: &mut crate::report::Draft) {
    ui.label(format!(
        "{} (script {}), {}, {}, release {}",
        c.case,
        c.mark,
        c.mode.name(),
        c.scope.map_or("not checked", check_name),
        RELEASE
    ));
    let side = |key: &str| {
        let n = c.comparison.get(key);
        let t = |k: &str| {
            n.and_then(|n| n.get(k))
                .and_then(scx_lab::json::Json::text)
                .unwrap_or("")
                .to_string()
        };
        match n {
            Some(_) => format!("{} {}", t("outcome"), t("not_made")),
            None => c
                .comparison
                .get("error")
                .and_then(scx_lab::json::Json::text)
                .unwrap_or("no comparison")
                .to_string(),
        }
    };
    ui.label(format!("scx: {}", side("scx")));
    ui.label(format!("solidcore: {}", side("pin")));
    if let Some(s) = c
        .comparison
        .get("standing")
        .and_then(scx_lab::json::Json::text)
    {
        ui.label(format!("standing: {s}"));
    }
    if let Some(f) = &c.scx_failed {
        ui.colored_label(Color32::LIGHT_RED, f);
    }
    ui.label(RichText::new("What is wrong?").strong());
    ui.add(
        egui::TextEdit::multiline(&mut d.description)
            .hint_text("what you expected and what you see")
            .char_limit(crate::report::DESCRIPTION_MOST)
            .desired_rows(4)
            .desired_width(f32::INFINITY),
    );
    ui.label(RichText::new("Parameters that matter (optional range note)").strong());
    egui::Grid::new("matter").num_columns(2).show(ui, |ui| {
        for (k, (on, note)) in &mut d.matter {
            let v = c.point.get(k).map_or_else(String::new, |v| match v {
                Value::Num(x) => x.to_string(),
                Value::Text(t) => t.clone(),
            });
            ui.checkbox(on, format!("{k} = {v}"));
            ui.add_enabled(
                *on,
                egui::TextEdit::singleline(note)
                    .hint_text("e.g. fails from 2.5 up")
                    .char_limit(crate::report::NOTE_MOST)
                    .desired_width(200.0),
            );
            ui.end_row();
        }
    });
}

/// The reports' statuses as the server listed them.
fn statuses(ui: &mut egui::Ui, l: Option<&Result<Vec<crate::report::Status>, String>>) {
    match l {
        None => {
            ui.label(RichText::new("asking...").italics());
        }
        Some(Err(e)) => {
            ui.colored_label(Color32::LIGHT_RED, e);
        }
        Some(Ok(l)) if l.is_empty() => {
            ui.label("none yet");
        }
        Some(Ok(l)) => {
            egui::ScrollArea::vertical()
                .max_height(180.0)
                .show(ui, |ui| {
                    egui::Grid::new("reports").striped(true).show(ui, |ui| {
                        for r in l {
                            ui.label(RichText::new(&r.id).monospace().small())
                                .on_hover_text(&r.summary);
                            ui.label(&r.case);
                            ui.label(r.line());
                            ui.end_row();
                        }
                    });
                });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The viewer opens in Sample mode unless the address names a mode (Brett 12-19).
    /// The release label holds the build's `SCX_LAB_RELEASE`, or "dev" when unset.
    #[test]
    fn the_release_label_is_the_env_value_or_dev() {
        assert_eq!(release_or_dev(Some("r2-1a2b3c4d")), "r2-1a2b3c4d");
        assert_eq!(release_or_dev(None), "dev");
        assert_eq!(RELEASE, option_env!("SCX_LAB_RELEASE").unwrap_or("dev"));
        assert!(title().ends_with(RELEASE));
    }

    #[test]
    fn the_viewer_opens_in_sample_mode() {
        assert_eq!(START_MODE, Mode::Sample);
    }

    /// The shapes `overlay` paints over a 400 x 300 view, one headless frame.
    fn painted(lines: &[(String, Color32)]) -> Vec<egui::Shape> {
        let ctx = egui::Context::default();
        let rect = egui::Rect::from_min_size(egui::pos2(50.0, 40.0), egui::vec2(400.0, 300.0));
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            overlay(ui, rect, lines.to_vec());
        });
        // no renderer here: the font atlas upload is dropped on purpose
        out.textures_delta.clear();
        out.shapes.into_iter().map(|c| c.shape).collect()
    }

    #[test]
    fn the_view_text_lies_on_a_backing_drawn_before_it() {
        // PF5927: the outcome line and the "shown: older value" label over the body. The
        // backing is painted first, then every line inside it, all after anything painted
        // before the call (the 3D view's callback), so the body never shows through the text.
        let shapes = painted(&[
            ("scx".to_string(), Color32::BLACK),
            (
                "shown: w=7.700 (now 9.000)".to_string(),
                Color32::from_rgb(170, 110, 20),
            ),
        ]);
        let backing = shapes
            .iter()
            .position(|s| matches!(s, egui::Shape::Rect(r) if r.fill == BACKING))
            .expect("a backing");
        let egui::Shape::Rect(cover) = &shapes[backing] else {
            unreachable!()
        };
        let texts: Vec<(usize, egui::Rect)> = shapes
            .iter()
            .enumerate()
            .filter_map(|(i, s)| match s {
                egui::Shape::Text(t) => Some((i, t.visual_bounding_rect())),
                _ => None,
            })
            .collect();
        assert_eq!(texts.len(), 2);
        for (i, r) in texts {
            assert!(i > backing, "text {i} painted before its backing {backing}");
            assert!(
                cover.rect.contains_rect(r),
                "{r:?} outside {:?}",
                cover.rect
            );
        }
        // nearly opaque: the body's colours hardly reach the text
        assert!(BACKING.a() >= 220);
    }

    #[test]
    fn no_lines_no_backing() {
        assert!(!painted(&[]).iter().any(|s| match s {
            egui::Shape::Rect(r) => r.fill == BACKING,
            egui::Shape::Text(_) => true,
            _ => false,
        }));
    }
}
