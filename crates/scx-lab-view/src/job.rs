// Written for solidcorex. Apache-2.0.
//! Building a case at a point, in two stages so the body shows before the slow part (D77):
//! [`show`] builds the shown shape and meshes it (milliseconds), and the body is drawn at
//! once; then [`check`] runs the lab's report of the mode off the drawing path, at
//! [`Scope::Feature`] after each edit (everything but the face pairs) or [`Scope::Full`] when
//! asked. A newer edit cancels a stale check.
//!
//! Which builds run while a parameter is dragged is [`crate::sched`]'s choice (row PF5901):
//! each build starts and is cancelled on its own. Natively each build runs on a thread of its
//! own, cancelled by its [`Stop`], and the check on another thread, a stale check stopped by
//! its [`Stop`]. In the browser each build runs in a Web Worker of its own and the check in
//! another (instances of the `lab-worker` program), the page's thread only loading the script
//! and drawing: the body comes back as a [`crate::wire::shown_text`] message, and a cancelled
//! build or a stale check is ended by terminating its worker.

use scx_lab::case::Node;
use scx_lab::run::{
    ModeReport, NotMade, Scope, blend_targets, run_mode_check, shown_body, shown_made_until,
};
use scx_lab::{Case, Mode, Point, load};
use scx_num::budget::Stop;

use crate::scene::Scene;

/// What to build.
#[derive(Debug, Clone, PartialEq)]
pub struct Request {
    /// Its number: a result is shown only for the newest request.
    pub seq: u64,
    /// The case's index in [`crate::CASES`].
    pub case: usize,
    /// The case's script.
    pub source: std::sync::Arc<str>,
    /// The parameters' values.
    pub point: Point,
    /// The proof mode.
    pub mode: Mode,
}

/// What the first stage gave: the case and its body ready to draw.
#[derive(Debug, Clone)]
pub struct Shown {
    /// The request's number.
    pub seq: u64,
    /// The case at the point, or why the script refused it.
    pub case: Result<Case, String>,
    /// The shown body ready to draw, or why there is none. Where the shown shape was not
    /// made, the inputs of the operation that failed, as they stood ([`failed_inputs`]).
    pub scene: Result<Scene, String>,
    /// Where the shown shape was not made: why, and what the scene shows instead.
    pub failed: Option<(String, String)>,
    /// The seconds the build and mesh took where they ran (the build thread or the build
    /// worker, [`crate::clock`]); `None` where nothing was built. Shown only.
    pub took: Option<f64>,
}

/// What a stage finished.
#[derive(Debug, Clone)]
pub enum Done {
    /// The body, drawn at once.
    Shown(Box<Shown>),
    /// The lab's report of the mode, for the request numbered `seq`.
    Checked {
        /// The request's number.
        seq: u64,
        /// The check's scope.
        scope: Scope,
        /// The report.
        report: Box<ModeReport>,
        /// The seconds the check took where it ran (thread or worker); shown only.
        took: Option<f64>,
    },
    /// The check for the request numbered `seq` could not run (the worker did not start or
    /// load, the ask was not posted, or the case was refused): nothing more will come of it.
    Failed {
        /// The request's number.
        seq: u64,
        /// The check's scope.
        scope: Scope,
        /// Why.
        why: String,
    },
}

/// The first stage: the script, the shown shape and its mesh; no check.
///
/// The shown shape is built alone (the case's expectations set aside), so it shows even
/// where a shape only an expectation needs was not made. Where the shown shape itself was
/// not made, the inputs of the node that failed are shown ([`failed_inputs`]).
pub fn show(req: &Request) -> Shown {
    show_until(req, &Stop::new())
}

/// The second stage: the lab's report of `case` under `mode` (its check at `scope`, volume
/// and expectations), ended early once `stop` is set. The body it builds again is not used
/// (`perf:` the shown shape's build is milliseconds beside the check, and the check runs
/// where the body is not: another thread, or the Web Worker).
pub fn check(case: &Case, mode: Mode, scope: Scope, stop: &Stop) -> ModeReport {
    run_mode_check(case, mode, scope, stop).0
}

/// The script an ask runs: the edited one it carries (row PF5766), else the bundled case's.
fn script(edited: Option<&str>, case: usize) -> Option<&str> {
    edited.or_else(|| crate::CASES.get(case).map(|(_, s)| *s))
}

/// A worker's answer to a message (the `lab-worker` program's whole work): for a build ask,
/// the shown body built and meshed ([`show`], as [`crate::wire::shown_text`]); for a check
/// ask, the report of the check; for a comparison ask (the `pin` feature), the comparison of
/// the script it carries (else the bundled case's, row PF5972) as its JSON line and timing
/// line ([`crate::pin::local`], as [`crate::wire::compared_text`]); or a failure message where
/// the ask cannot be read or its case is refused (the page never waits on work that will not
/// run).
pub fn serve(message: &str) -> String {
    if let Some(a) = crate::wire::pin_of(message) {
        let Some(source) = script(a.source.as_deref(), a.case) else {
            return crate::wire::failed_text(Some(a.seq), "no such case");
        };
        return match crate::pin::local(source, &a.point, a.mode, false) {
            Ok((line, timing)) => crate::wire::compared_text(a.seq, &line, &timing),
            Err(e) => crate::wire::failed_text(Some(a.seq), &e),
        };
    }
    if let Some(b) = crate::wire::build_of(message) {
        let Some(source) = script(b.source.as_deref(), b.case) else {
            return crate::wire::failed_text(Some(b.seq), "no such case");
        };
        let shown = show(&Request {
            seq: b.seq,
            case: b.case,
            source: source.into(),
            point: b.point,
            mode: b.mode,
        });
        return crate::wire::shown_text(shown.seq, &shown.scene, shown.failed.as_ref());
    }
    let Some(a) = crate::wire::ask_of(message) else {
        return crate::wire::failed_text(None, "the worker could not read the ask");
    };
    let Some(source) = script(a.source.as_deref(), a.case) else {
        return crate::wire::failed_text(Some(a.seq), "no such case");
    };
    match load(source, &a.point) {
        Ok(case) => {
            let r = check(&case, a.mode, a.scope, &Stop::new());
            crate::wire::report_text(a.seq, a.scope, &r)
        }
        Err(e) => crate::wire::failed_text(Some(a.seq), &format!("case refused: {}", e.message)),
    }
}

/// [`serve`]'s answer with the seconds it took on the worker's clock
/// ([`crate::wire::timed_text`]): what the `lab-worker` program posts back.
pub fn serve_timed(message: &str) -> String {
    let (answer, took) = crate::clock::timed(|| serve(message));
    crate::wire::timed_text(took, &answer)
}

/// The next check worth running: checks are taken one at a time, in the order asked, and a
/// stopped one (a newer edit or button set its flag) is skipped. Never the newest of a batch:
/// a late automatic Feature check queued behind the Full one asked after it carries a set flag
/// and must not displace it (t2 1218zzFB). `None` once the queue is closed.
#[cfg(not(target_arch = "wasm32"))]
pub fn next_live<T>(
    checks: &std::sync::mpsc::Receiver<(T, Scope, std::sync::Arc<Stop>)>,
) -> Option<(T, Scope, std::sync::Arc<Stop>)> {
    loop {
        let c = checks.recv().ok()?;
        if !c.2.is_set() {
            return Some(c);
        }
    }
}

/// The colour a failed Boolean's tool is drawn in (sRGB).
pub const TOOL_TINT: [u8; 3] = [235, 90, 40];

/// The entities of `failed` in the body of its input node `input`.
fn named_in(failed: &NotMade, input: usize) -> Vec<scx_brep::Entity> {
    failed
        .entities
        .iter()
        .filter(|(n, _)| *n == input)
        .map(|(_, x)| *x)
        .collect()
}

/// What the error's named entities came to: none, or how many are marked and how many the
/// drawn bodies do not have (shells, regions, or ids of a body the operation made on the way).
fn named_said(named: usize, found: usize) -> String {
    match (named, found) {
        (0, _) => String::new(),
        (1, 1) => "; the entity the error names marked".to_string(),
        (n, f) if f == n => format!("; the {n} entities the error names marked"),
        (n, f) => format!("; {f} of the {n} entities the error names marked (the rest not drawn)"),
    }
}

/// The inputs of the node of `case` that was not made (`failed.node`), built under `mode`
/// and merged into one scene: a blend's body (its whole input), a Boolean's body and its tool
/// (tinted [`TOOL_TINT`]); with a line saying what is shown. The entities the kernel's error
/// names ([`NotMade::entities`], row `PF5779`) are marked [`crate::scene::NAMED`]. `None`
/// for a primitive, or where no input could be built.
pub fn failed_inputs(case: &Case, failed: &NotMade, mode: Mode) -> Option<(Scene, String)> {
    let node = failed.node;
    let named = failed.entities.len();
    let inputs: Vec<(usize, &str, Option<[u8; 3]>)> = match case.nodes.get(node)? {
        Node::Blend { body, .. } => {
            // the input with the edges the blend took, by the build's own selection
            let (input, edges) = blend_targets(case, node, mode).ok()?;
            let mut s = Scene::of(&input).ok()?;
            let ids: Vec<String> = edges.iter().map(ToString::to_string).collect();
            for e in &mut s.edges {
                e.target = ids.contains(&e.id);
            }
            let found = s.name(&input, &named_in(failed, *body));
            let n = ids.len();
            let s = Scene::merge(vec![("input".to_string(), None, s)]);
            return Some((
                s,
                format!(
                    "showing the failed blend's input (node {body}), its {n} edges marked{}",
                    named_said(named, found)
                ),
            ));
        }
        Node::Boolean { a, b, .. } => vec![(*a, "body", None), (*b, "tool", Some(TOOL_TINT))],
        _ => return None,
    };
    let mut parts = Vec::new();
    let mut said = Vec::new();
    let mut found = 0;
    // an input node in both slots (`subtract(a, a)`) is marked on both and counted once
    let mut counted = Vec::new();
    for (n, label, tint) in inputs {
        let mut c = case.clone();
        c.show = Some(n);
        c.expects.clear();
        let Ok(body) = shown_body(&c, mode) else {
            continue;
        };
        if let Ok(mut s) = Scene::of(&body) {
            let drawn = s.name(&body, &named_in(failed, n));
            if !counted.contains(&n) {
                counted.push(n);
                found += drawn;
            }
            said.push(format!("{label} = node {n}"));
            parts.push((label.to_string(), tint, s));
        }
    }
    (!parts.is_empty()).then(|| {
        (
            Scene::merge(parts),
            format!(
                "showing the failed node {node}'s inputs: {}{}",
                said.join(", "),
                named_said(named, found)
            ),
        )
    })
}

/// Runs the builds and the checks off the window's drawing path. Which builds run is the
/// window's [`crate::sched::Sched`]'s choice (row PF5901): each build is started and may be
/// cancelled on its own; a cancelled build's result never comes.
///
/// Cancelling is real: natively each build runs on a thread of its own with its own [`Stop`],
/// which the kernel's own checks poll (the build ends early, its result dropped); in the
/// browser each build runs in a Web Worker of its own, terminated when cancelled (a fresh one
/// started at once in its place, so a warm worker waits for the next build).
pub struct Runner {
    #[cfg(not(target_arch = "wasm32"))]
    native: Native,
    #[cfg(target_arch = "wasm32")]
    web: web::Web,
}

/// The native runner: a thread per build, one check thread.
#[cfg(not(target_arch = "wasm32"))]
struct Native {
    wake: std::sync::Arc<dyn Fn() + Send + Sync>,
    /// The builds running, each with its flag.
    builds: Vec<(u64, std::sync::Arc<Stop>)>,
    checks: std::sync::mpsc::Sender<(Request, Scope, std::sync::Arc<Stop>)>,
    done: std::sync::mpsc::Sender<Done>,
    receive: std::sync::mpsc::Receiver<Done>,
    /// The running check's flag: set when a newer edit makes it stale.
    stop: std::sync::Arc<Stop>,
}

/// [`show`], the build ended early once `stop` is set (its result then not worth showing).
pub fn show_until(req: &Request, stop: &Stop) -> Shown {
    let start = crate::clock::now();
    let case = load(&req.source, &req.point).map_err(|e| match (e.line, e.column) {
        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
        _ => e.message,
    });
    let (scene, failed) = match &case {
        Ok(c) => {
            let mut alone = c.clone();
            alone.expects.clear();
            match shown_made_until(&alone, req.mode, stop) {
                Ok((b, origins)) => {
                    let mut s = Scene::of(&b);
                    if let Ok(s) = &mut s {
                        s.origins(&crate::about::origin_lines(c, &b, &origins));
                    }
                    (s, None)
                }
                Err(n) => {
                    let why = format!("not made: node {} {} ({})", n.node, n.name, n.kind);
                    // a stopped build's inputs are not built either
                    match (!stop.is_set())
                        .then(|| failed_inputs(c, &n, req.mode))
                        .flatten()
                    {
                        Some((s, what)) => (Ok(s), Some((why, what))),
                        None => (Err(why), None),
                    }
                }
            }
        }
        Err(e) => (Err(e.clone()), None),
    };
    Shown {
        seq: req.seq,
        case,
        scene,
        failed,
        took: Some(crate::clock::now() - start),
    }
}

impl Runner {
    /// A runner; `wake` asks the window to redraw when a stage is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        use std::sync::Arc;
        use std::sync::mpsc::channel;
        let wake: Arc<dyn Fn() + Send + Sync> = Arc::new(wake);
        let (checks, check_rx) = channel::<(Request, Scope, Arc<Stop>)>();
        let (done, receive) = channel();
        let check_done = done.clone();
        let w = wake.clone();
        // Large stacks, as the kernel's deep cases need (the window thread's is not used).
        let check = std::thread::Builder::new()
            .name("lab-check".into())
            .stack_size(256 << 20)
            .spawn(move || {
                while let Some((req, scope, stop)) = next_live(&check_rx) {
                    let seq = req.seq;
                    let done = match load(&req.source, &req.point) {
                        Ok(case) => {
                            let (report, took) =
                                crate::clock::timed(|| check(&case, req.mode, scope, &stop));
                            // a stale check's report is dropped: a newer edit set its flag
                            if stop.is_set() {
                                continue;
                            }
                            Done::Checked {
                                seq,
                                scope,
                                report: Box::new(report),
                                took: Some(took),
                            }
                        }
                        Err(e) => Done::Failed {
                            seq,
                            scope,
                            why: format!("case refused: {}", e.message),
                        },
                    };
                    if check_done.send(done).is_err() {
                        break;
                    }
                    w();
                }
            });
        debug_assert!(check.is_ok(), "the lab's check thread did not start");
        Self {
            native: Native {
                wake,
                builds: Vec::new(),
                checks,
                done,
                receive,
                stop: Arc::new(Stop::new()),
            },
        }
    }

    /// A runner; the builds and the check each in a Web Worker.
    #[cfg(target_arch = "wasm32")]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        Self {
            web: web::Web::new(wake),
        }
    }

    /// Starts building `req`, beside any build already running.
    pub fn start(&mut self, req: Request) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            use std::sync::Arc;
            let n = &mut self.native;
            let stop = Arc::new(Stop::new());
            let (seq, flag, done, wake) = (req.seq, stop.clone(), n.done.clone(), n.wake.clone());
            let spawned = std::thread::Builder::new()
                .name("lab-build".into())
                .stack_size(256 << 20)
                .spawn(move || {
                    let shown = show_until(&req, &flag);
                    // a cancelled build's result never comes
                    if !flag.is_set() && done.send(Done::Shown(Box::new(shown))).is_ok() {
                        wake();
                    }
                });
            match spawned {
                Ok(_) => n.builds.push((seq, stop)),
                Err(e) => {
                    let why = format!("the build thread did not start: {e}");
                    let _ = n.done.send(Done::Shown(Box::new(Shown {
                        seq,
                        case: Err(why.clone()),
                        scene: Err(why),
                        failed: None,
                        took: None,
                    })));
                    (n.wake)();
                }
            }
        }
        #[cfg(target_arch = "wasm32")]
        self.web.start(req);
    }

    /// Cancels the build of request `seq`, if it is running: its result never comes.
    pub fn cancel(&mut self, seq: u64) {
        #[cfg(not(target_arch = "wasm32"))]
        self.native.builds.retain(|(s, stop)| {
            if *s == seq {
                stop.set();
            }
            *s != seq
        });
        #[cfg(target_arch = "wasm32")]
        self.web.cancel(seq);
    }

    /// Asks for the check of `req` (built) at `scope`: [`Scope::Feature`] once its body is
    /// shown, [`Scope::Full`] from the button. A check still running is cancelled.
    pub fn check(&mut self, req: Request, scope: Scope) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let n = &mut self.native;
            n.stop.set();
            n.stop = std::sync::Arc::new(Stop::new());
            let _ = n.checks.send((req, scope, n.stop.clone()));
        }
        #[cfg(target_arch = "wasm32")]
        self.web.check(req, scope);
    }

    /// Cancels the check still running (the value changed).
    pub fn cancel_check(&mut self) {
        #[cfg(not(target_arch = "wasm32"))]
        self.native.stop.set();
        #[cfg(target_arch = "wasm32")]
        self.web.cancel_check();
    }

    /// The stages finished since the last poll.
    pub fn poll(&mut self) -> Vec<Done> {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let n = &mut self.native;
            let out: Vec<Done> = n.receive.try_iter().collect();
            for d in &out {
                if let Done::Shown(b) = d {
                    n.builds.retain(|(s, _)| *s != b.seq);
                }
            }
            out
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.web.poll()
        }
    }
}

/// The browser's half: the build between frames, the check in a Web Worker.
/// What a build worker's failure does (t2 1218zzFP), `building` the number of the build
/// awaited and `failure` the failure's number (none: the worker itself failed: it did not
/// start, a message could not be posted, its script did not load, or it reported an error of
/// its own).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BuildFailure {
    /// Whether the worker is ended, so the next build starts a new one: for its own failures,
    /// even while idle.
    pub retire: bool,
    /// The build that will not come and is answered as failed (its body saying why, its
    /// Feature check run in the check worker), if it is the one awaited. A numbered failure
    /// of an older build leaves the worker and the newer build alone.
    pub fail: Option<u64>,
}

/// See [`BuildFailure`].
#[must_use]
pub fn build_failure(building: Option<u64>, failure: Option<u64>) -> BuildFailure {
    match failure {
        None => BuildFailure {
            retire: true,
            fail: building,
        },
        Some(n) => BuildFailure {
            retire: false,
            fail: building.filter(|b| *b == n),
        },
    }
}

#[cfg(target_arch = "wasm32")]
pub(crate) mod web {
    use std::sync::{Arc, Mutex};

    use scx_lab::run::Scope;
    use scx_lab::{Case, load};
    use wasm_bindgen::JsCast as _;
    use wasm_bindgen::prelude::{Closure, JsValue};

    use super::{Done, Request, Shown};
    use crate::wire::{
        Ask, READY, ask_text, build_text, failed_of, failed_text, report_of, shown_of, untimed,
    };

    /// The page's clock, in milliseconds (0 where it cannot be read).
    fn now_ms() -> f64 {
        web_sys::window()
            .and_then(|w| w.performance())
            .map_or(0.0, |p| p.now())
    }

    /// The workers' script (trunk's loader for the `lab-worker` program): one instance builds,
    /// another checks, a third compares with the pin ([`crate::pin`], with the `pin` feature).
    const WORKER: &str = "./lab-worker_loader.js";

    /// A running worker and its message and error handlers (kept alive as long as the
    /// worker).
    type Running = (
        web_sys::Worker,
        Closure<dyn Fn(web_sys::MessageEvent)>,
        Closure<dyn Fn(web_sys::Event)>,
    );

    /// One worker: started at once (loading its program takes about a second), its asks held
    /// until it says it is ready (a message posted while it loads is lost).
    pub(crate) struct Worker {
        running: Option<Running>,
        /// When the running worker was started (the page's clock, ms).
        born: f64,
        ready: bool,
        pub(crate) outbox: Option<String>,
        inbox: Arc<Mutex<Vec<String>>>,
    }

    impl Worker {
        pub(crate) fn new(wake: &Arc<dyn Fn() + Send + Sync>) -> Self {
            let mut w = Self {
                running: None,
                born: 0.0,
                ready: false,
                outbox: None,
                inbox: Arc::new(Mutex::new(Vec::new())),
            };
            w.restart(wake);
            w
        }

        /// Starts a new instance (any running one ended first), its asks held until ready.
        fn restart(&mut self, wake: &Arc<dyn Fn() + Send + Sync>) {
            self.end();
            self.born = now_ms();
            self.running = self.start(wake);
        }

        fn start(&self, wake: &Arc<dyn Fn() + Send + Sync>) -> Option<Running> {
            let worker = web_sys::Worker::new(WORKER).ok()?;
            let (inbox, w) = (self.inbox.clone(), wake.clone());
            let on =
                Closure::<dyn Fn(web_sys::MessageEvent)>::new(move |e: web_sys::MessageEvent| {
                    if let Some(t) = e.data().as_string() {
                        if let Ok(mut i) = inbox.lock() {
                            i.push(t);
                        }
                        w();
                    }
                });
            worker.set_onmessage(Some(on.as_ref().unchecked_ref()));
            // a worker whose program fails to load or throws says so as an error event
            let (inbox, w) = (self.inbox.clone(), wake.clone());
            let on_error = Closure::<dyn Fn(web_sys::Event)>::new(move |_: web_sys::Event| {
                if let Ok(mut i) = inbox.lock() {
                    i.push(failed_text(None, "the worker failed to load or stopped"));
                }
                w();
            });
            worker.set_onerror(Some(on_error.as_ref().unchecked_ref()));
            Some((worker, on, on_error))
        }

        /// Ends the worker; the next ask starts a new one.
        pub(crate) fn end(&mut self) {
            if let Some((w, _, _)) = self.running.take() {
                w.terminate();
            }
            self.ready = false;
            self.outbox = None;
        }

        /// Holds `message` for the worker, started if need be, and posts it once it listens.
        /// `Err` where the worker cannot start or the message cannot be posted.
        pub(crate) fn send(
            &mut self,
            message: String,
            wake: &Arc<dyn Fn() + Send + Sync>,
        ) -> Result<(), &'static str> {
            if self.running.is_none() {
                self.restart(wake);
            }
            if self.running.is_none() {
                return Err("the worker did not start");
            }
            self.outbox = Some(message);
            self.flush()
        }

        fn flush(&mut self) -> Result<(), &'static str> {
            if let (true, Some((w, _, _))) = (self.ready, &self.running)
                && let Some(m) = self.outbox.take()
                && w.post_message(&JsValue::from_str(&m)).is_err()
            {
                return Err("the ask could not be posted to the worker");
            }
            Ok(())
        }

        /// The worker's messages since the last call, `ready` taken in (and a held ask posted).
        pub(crate) fn take(&mut self) -> (Vec<String>, Result<(), &'static str>) {
            let mut out = Vec::new();
            let mut posted = Ok(());
            let got: Vec<String> = self
                .inbox
                .lock()
                .map_or_else(|_| Vec::new(), |mut i| i.drain(..).collect());
            for t in got {
                if t == READY {
                    // the time a new worker takes to load (a cancelled build's replacement)
                    web_sys::console::log_1(&JsValue::from_str(&format!(
                        "lab-timing worker_ready={:.3}",
                        (now_ms() - self.born) / 1e3
                    )));
                    self.ready = true;
                    posted = self.flush();
                } else {
                    out.push(t);
                }
            }
            (out, posted)
        }
    }

    /// A build in a worker of its own: the request, its case (loaded on the page:
    /// milliseconds) and the worker.
    struct Build {
        req: Request,
        case: Case,
        worker: Worker,
    }

    /// Idle build workers kept warm (loading a worker's program takes about a second): one
    /// for the next build, one more while a drag's first and latest builds both run.
    const WARM: usize = 2;

    pub(super) struct Web {
        wake: Arc<dyn Fn() + Send + Sync>,
        /// The builds running (at most a drag's first and latest, [`crate::sched`]), each in
        /// its own worker: a cancelled one's worker is terminated (row PF5901).
        builds: Vec<Build>,
        /// Idle build workers, loading or ready.
        idle: Vec<Worker>,
        /// The check worker: a newer edit ends it while it checks (a check takes seconds).
        checker: Worker,
        /// The request and scope whose check the checker is running (posted) or will run.
        busy: Option<(u64, Scope)>,
        /// Results to hand over at the next poll.
        out: Vec<Done>,
    }

    impl Web {
        pub(super) fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
            let wake: Arc<dyn Fn() + Send + Sync> = Arc::new(wake);
            Self {
                builds: Vec::new(),
                idle: vec![Worker::new(&wake)],
                checker: Worker::new(&wake),
                busy: None,
                out: Vec::new(),
                wake,
            }
        }

        fn ask_of(req: Request, scope: Scope) -> Ask {
            Ask {
                seq: req.seq,
                scope,
                case: req.case,
                mode: req.mode,
                point: req.point,
                // the script goes with the ask only where it is not the bundled one (edited
                // or new, row PF5766)
                source: (crate::CASES.get(req.case).map(|c| c.1) != Some(&*req.source))
                    .then(|| req.source.to_string()),
            }
        }

        /// An idle worker for a build, a ready one first; a new one if none is idle.
        fn worker(&mut self) -> Worker {
            let i = self.idle.iter().position(|w| w.ready).unwrap_or(0);
            if i < self.idle.len() {
                self.idle.swap_remove(i)
            } else {
                Worker::new(&self.wake)
            }
        }

        /// Keeps a warm worker waiting for the next build.
        fn warm(&mut self) {
            if self.idle.is_empty() {
                self.idle.push(Worker::new(&self.wake));
            }
        }

        /// Hands a worker back: idle, or ended when enough are idle.
        fn rest(&mut self, mut w: Worker) {
            if self.idle.len() < WARM && w.running.is_some() {
                self.idle.push(w);
            } else {
                w.end();
            }
        }

        pub(super) fn start(&mut self, req: Request) {
            match load(&req.source, &req.point) {
                Err(e) => {
                    let why = match (e.line, e.column) {
                        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
                        _ => e.message,
                    };
                    self.out.push(Done::Shown(Box::new(Shown {
                        seq: req.seq,
                        case: Err(why.clone()),
                        scene: Err(why),
                        failed: None,
                        took: None,
                    })));
                }
                Ok(case) => {
                    let m = build_text(&Self::ask_of(req.clone(), Scope::Feature));
                    let mut worker = self.worker();
                    let sent = worker.send(m, &self.wake);
                    self.builds.push(Build { req, case, worker });
                    if let Err(why) = sent {
                        let i = self.builds.len() - 1;
                        self.build_fault(i, None, why);
                    }
                    self.warm();
                }
            }
            (self.wake)();
        }

        /// Cancels build `seq`: an ask still held while its worker loads is dropped and the
        /// worker kept; a posted one cannot be interrupted, so its worker is terminated and a
        /// fresh one started in its place.
        pub(super) fn cancel(&mut self, seq: u64) {
            let Some(i) = self.builds.iter().position(|b| b.req.seq == seq) else {
                return;
            };
            let t = now_ms();
            let mut w = self.builds.swap_remove(i).worker;
            if w.outbox.take().is_none() {
                w.restart(&self.wake);
            }
            self.rest(w);
            web_sys::console::log_1(&JsValue::from_str(&format!(
                "lab-timing build_cancel={:.3}",
                (now_ms() - t) / 1e3
            )));
        }

        /// A failure of build `i`'s worker, numbered or the worker's own
        /// ([`super::build_failure`]): the worker ended if it failed itself, and the build
        /// answered if it will not come: its body says why, and its case is loaded, so its
        /// Feature check still runs (in the check worker, which builds for itself) and Full
        /// stays available.
        fn build_fault(&mut self, i: usize, failure: Option<u64>, why: &str) {
            let Some(b) = self.builds.get_mut(i) else {
                return;
            };
            let what = super::build_failure(Some(b.req.seq), failure);
            if what.retire {
                b.worker.end();
            }
            if what.fail.is_none() {
                return;
            }
            let b = self.builds.swap_remove(i);
            self.out.push(Done::Shown(Box::new(Shown {
                seq: b.req.seq,
                case: Ok(b.case),
                scene: Err(format!("build worker: {why}")),
                failed: None,
                took: None,
            })));
            self.rest(b.worker);
        }

        /// Ends a running check: a worker cannot be interrupted, so it is terminated and the
        /// next check starts a new one. An ask still held for loading is simply dropped.
        pub(super) fn cancel_check(&mut self) {
            if self.busy.take().is_some() && self.checker.outbox.take().is_none() {
                self.checker.end();
            }
        }

        /// Ends the pending check as failed: reported at the next poll, nothing more awaited.
        fn fail(&mut self, why: &str) {
            self.checker.outbox = None;
            if let Some((seq, scope)) = self.busy.take() {
                self.out.push(Done::Failed {
                    seq,
                    scope,
                    why: why.to_string(),
                });
            }
        }

        pub(super) fn check(&mut self, req: Request, scope: Scope) {
            self.cancel_check();
            self.busy = Some((req.seq, scope));
            if let Err(why) = self
                .checker
                .send(ask_text(&Self::ask_of(req, scope)), &self.wake)
            {
                self.checker.end();
                self.fail(&format!("check {why}"));
            }
        }

        /// One build's worker's messages: its body handed over (the worker back to idle), or
        /// its failure answered. Whether the build is still running.
        fn poll_build(&mut self, i: usize) -> bool {
            let Some(b) = self.builds.get_mut(i) else {
                return false;
            };
            let seq = b.req.seq;
            let (got, posted) = b.worker.take();
            if let Err(why) = posted {
                self.build_fault(i, None, why);
                return false;
            }
            for t in got {
                let (took, t) = untimed(&t);
                if let Some((n, why)) = failed_of(t) {
                    let before = self.builds.len();
                    self.build_fault(i, n, &why);
                    if self.builds.len() < before {
                        return false;
                    }
                    continue;
                }
                if let Some((n, scene, failed)) = shown_of(t).filter(|(n, _, _)| *n == seq) {
                    let b = self.builds.swap_remove(i);
                    self.out.push(Done::Shown(Box::new(Shown {
                        seq: n,
                        case: Ok(b.case),
                        scene,
                        failed,
                        took,
                    })));
                    self.rest(b.worker);
                    return false;
                }
            }
            true
        }

        pub(super) fn poll(&mut self) -> Vec<Done> {
            // idle workers: `ready` taken in; one that failed itself is ended
            for w in &mut self.idle {
                let (got, posted) = w.take();
                if posted.is_err()
                    || got
                        .iter()
                        .any(|t| failed_of(t).is_some_and(|f| f.0.is_none()))
                {
                    w.end();
                }
            }
            self.idle.retain(|w| w.running.is_some());
            let mut i = self.builds.len();
            while i > 0 {
                i -= 1;
                self.poll_build(i);
            }
            self.warm();
            let (checked, posted) = self.checker.take();
            if let Err(why) = posted {
                self.checker.end();
                self.fail(&format!("check {why}"));
            }
            for t in checked {
                let (took, t) = untimed(&t);
                if let Some((seq, why)) = failed_of(t) {
                    // the worker's own failure (no number) ends it: the next check starts anew
                    if seq.is_none() {
                        self.checker.end();
                    }
                    if seq.is_none() || self.busy.is_some_and(|(s, _)| Some(s) == seq) {
                        self.fail(&why);
                    }
                    continue;
                }
                if let Some((seq, scope, r)) = report_of(t) {
                    // the active scope stays with the number: a stale scope's report never
                    // clears the pending one (t2 1218zzFB)
                    if self.busy == Some((seq, scope)) {
                        self.busy = None;
                    }
                    self.out.push(Done::Checked {
                        seq,
                        scope,
                        report: Box::new(r),
                        took,
                    });
                }
            }
            std::mem::take(&mut self.out)
        }
    }
}
