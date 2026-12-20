// Written for solidcorex. Apache-2.0.
//! Names the pin for the record of its answers (`$OUT_DIR/pin.rs`, included by
//! `tests/diff/pin_cache.rs`) and declares `cfg(scx_pin_recorder)`, under which the recorder
//! package (`scx-pin-record`) builds these sources with their pin drivers. The difftest links
//! no solidcore crate and reads no pin file (80 QK14): the two pin sources its tests build as
//! oracles are derived copies in `tests/diff/` (`pin_integrator.rs`,
//! `pin_bernstein_roots.rs`), so it builds without the pin checkout. The recorder's build
//! script checks the checkout and writes the pin's `geom/krawczyk.rs` items.

/// The pinned solidcore commit.
pub const PIN: &str = "64e70459923b47cfbd41c6f960c02b50163644c3";

/// Prints the cfg's declaration and writes the pin commit (also run by `scx-pin-record`).
///
/// # Errors
///
/// When `OUT_DIR` is unset or `pin.rs` cannot be written there.
pub fn main() -> Result<(), String> {
    // The recorder package (`scx-pin-record`) builds these sources with this cfg.
    println!("cargo:rustc-check-cfg=cfg(scx_pin_recorder)");
    // The pin commit, for the record of the pin's answers (`tests/diff/pin_cache.rs`), as a
    // file the tests `include!`: an included file is in the compiler's dep-info, so a build
    // cache (sccache) keys the test binary by it. A `rustc-env` value is not hashed, and a
    // cached binary of the old pin came back after a re-pin.
    let out = std::env::var_os("OUT_DIR").ok_or("OUT_DIR is not set")?;
    let doc = "/// The pin commit the records must come from (written by `build.rs`).";
    let text = format!("{doc}\npub const PIN: &str = \"{PIN}\";\n");
    std::fs::write(std::path::Path::new(&out).join("pin.rs"), text).map_err(|e| e.to_string())
}
