// Written for solidcorex. Apache-2.0.
//! Where the user's own cases are kept (row PF5962): natively the cases folder
//! ([`crate::editor::user_dir`]: `NAME.rhai` and `NAME.points`), in the browser the page's local
//! storage (the same names and texts), so a copy made by an edit is there again the next time
//! the viewer opens, and the link naming it opens it.

/// Writes `text` as the file `name.ext` of the user's store: natively written beside and then
/// moved over, so a failed write never leaves half a file; in the browser a storage entry.
/// What it says where it wrote.
///
/// # Errors
///
/// Where `name` is not a plain case name, `ext` is not one of the two kinds, or the store
/// cannot be written (no folder, a full disk, a page that may not keep storage).
pub fn save(name: &str, ext: &str, text: &str) -> Result<String, String> {
    if !crate::server::case_name_ok(name) {
        return Err(format!("{name:?} is not a plain case name"));
    }
    if !matches!(ext, "rhai" | "points") {
        return Err(format!("{ext:?} is not a kind of case file"));
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        let dir = crate::editor::user_dir()
            .ok_or_else(|| "no cases folder beside the program".to_string())?;
        crate::editor::write(&dir, name, ext, text).map(|p| p.display().to_string())
    }
    #[cfg(target_arch = "wasm32")]
    {
        browser()
            .ok_or_else(|| "this page may not keep storage".to_string())?
            .set_item(&key(ext, name), text)
            .map_err(|_| "the page's storage is full or refused it".to_string())?;
        Ok("the page's storage".to_string())
    }
}

/// What the browser's storage holds under `ext`, by case name.
#[cfg(target_arch = "wasm32")]
#[must_use]
pub fn browser_files(ext: &str) -> Vec<(String, String)> {
    let Some(s) = browser() else {
        return Vec::new();
    };
    let prefix = key(ext, "");
    let mut out = Vec::new();
    for i in 0..s.length().unwrap_or(0) {
        let Some(k) = s.key(i).ok().flatten() else {
            continue;
        };
        if let Some(name) = k.strip_prefix(&prefix)
            && crate::server::case_name_ok(name)
            && let Ok(Some(text)) = s.get_item(&k)
        {
            out.push((name.to_string(), text));
        }
    }
    out.sort();
    out
}

#[cfg(target_arch = "wasm32")]
fn key(ext: &str, name: &str) -> String {
    format!("scx-lab/{ext}/{name}")
}

#[cfg(target_arch = "wasm32")]
fn browser() -> Option<web_sys::Storage> {
    web_sys::window()?.local_storage().ok().flatten()
}
