// Written for solidcorex. Apache-2.0.
//! The clock the details panel's timings are read from (PF5889): seconds since an arbitrary
//! start, natively `std::time::Instant`, in the browser (the page and its workers) the
//! browser's own `performance.now()` (wasm has no `Instant`). A reading is only ever shown:
//! it never goes into a result, a comparison or a cache key.

/// Seconds since this clock's start (natively the first reading; in the browser the page's or
/// worker's time origin). Differences between readings are the time between them.
#[must_use]
// the time is only shown, never part of a result (the ban's reason in clippy.toml)
#[allow(clippy::disallowed_types)]
pub fn now() -> f64 {
    #[cfg(not(target_arch = "wasm32"))]
    {
        static START: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();
        START
            .get_or_init(std::time::Instant::now)
            .elapsed()
            .as_secs_f64()
    }
    #[cfg(target_arch = "wasm32")]
    {
        use wasm_bindgen::JsCast as _;
        // the page and the workers both have `performance` on their global object
        let global = web_sys::js_sys::global();
        web_sys::js_sys::Reflect::get(&global, &"performance".into())
            .ok()
            .and_then(|p| p.dyn_into::<web_sys::Performance>().ok())
            .map_or(0.0, |p| p.now() / 1000.0)
    }
}

/// `f()` and the seconds it took.
pub fn timed<T>(f: impl FnOnce() -> T) -> (T, f64) {
    let start = now();
    let out = f();
    (out, now() - start)
}
