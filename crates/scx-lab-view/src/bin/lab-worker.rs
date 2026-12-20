// Written for solidcorex. Apache-2.0.
//! The case lab's worker (D77): in the browser, a Web Worker that runs what the page asks
//! ([`scx_lab_view::job::serve`]) off the page's thread: one instance builds and meshes the
//! shown body, another runs its check, and with the `pin` feature a third compares the case
//! with the pinned solidcore (PF5889), so the page stays live while any of them runs. The page
//! terminates the checker or the comparer to cancel stale work. Each answer carries the
//! seconds its work took on the worker's clock (`serve_timed`). Natively both run on threads instead, and
//! this program does nothing.

#[cfg(target_arch = "wasm32")]
fn main() {
    use wasm_bindgen::JsCast as _;
    use wasm_bindgen::prelude::{Closure, JsValue};
    let scope: web_sys::DedicatedWorkerGlobalScope = web_sys::js_sys::global().unchecked_into();
    let reply = scope.clone();
    let on = Closure::<dyn Fn(web_sys::MessageEvent)>::new(move |e: web_sys::MessageEvent| {
        // every message is answered, a report or why there is none
        let out = e.data().as_string().map_or_else(
            || scx_lab_view::wire::failed_text(None, "the ask was not text"),
            |m| scx_lab_view::job::serve_timed(&m),
        );
        let _ = reply.post_message(&JsValue::from_str(&out));
    });
    scope.set_onmessage(Some(on.as_ref().unchecked_ref()));
    // the page holds its first ask until this: a message sent while loading is lost
    let _ = scope.post_message(&JsValue::from_str(scx_lab_view::wire::READY));
    // the handler lives as long as the worker
    on.forget();
}

#[cfg(not(target_arch = "wasm32"))]
fn main() {}
