// Written for solidcorex. Apache-2.0.
//! The deep link: the page's address carries the case, its parameters and the mode
//! (`#case=sphere_box_fillet&angle=315.0&fillet=0.5&mode=sample`), so a view can be shared.
//! Natively there is no address: nothing is read or written.

use crate::display::View;
use scx_lab::{Mode, Point};

/// The case, the parameters (as text) and the mode the address names.
pub type Link = (Option<String>, Vec<(String, String)>, Option<String>);

/// Splits an address's fragment into its case, parameters and mode.
pub fn parse(fragment: &str) -> Link {
    let mut case = None;
    let mut mode = None;
    let mut point = Vec::new();
    for pair in fragment.trim_start_matches('#').split('&') {
        let Some((k, v)) = pair.split_once('=') else {
            continue;
        };
        match k {
            "case" => case = Some(v.to_string()),
            "mode" => mode = Some(v.to_string()),
            // the display view (PF5922) is read by [`View::of_fragment`], not a parameter
            _ if View::is_key(k) => {}
            _ => point.push((k.to_string(), v.to_string())),
        }
    }
    (case, point, mode)
}

/// The fragment naming `case` at `point` under `mode`.
pub fn fragment(case: &str, point: &Point, mode: Mode, view: View) -> String {
    let mut s = format!("#case={case}");
    for (k, v) in point {
        s.push('&');
        s.push_str(k);
        s.push('=');
        s.push_str(&v.text());
    }
    s.push_str("&mode=");
    s.push_str(mode.name());
    s.push_str(&view.fragment());
    s
}

/// What a link's case name opens in the list of cases this viewer has.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Opens {
    /// The link names no case: the viewer's first.
    First,
    /// The case at this place in the list.
    Case(usize),
    /// A case this viewer does not have, such as someone else's local copy: none is opened
    /// (never the built-in case it was made from).
    Missing(String),
}

/// What the case a link names opens in `list`.
#[must_use]
pub fn opens(list: &[crate::Offered], named: Option<&str>) -> Opens {
    match named {
        None | Some("") => Opens::First,
        Some(n) => list
            .iter()
            .position(|(c, _)| **c == *n)
            .map_or_else(|| Opens::Missing(n.to_string()), Opens::Case),
    }
}

/// What the viewer says of a linked case it does not have. The name is the link's, so it is
/// cut to the longest case name and shown only in the characters a case name has.
#[must_use]
pub fn missing_text(name: &str) -> String {
    let shown: String = name
        .chars()
        .take(64)
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '?'
            }
        })
        .collect();
    format!("{shown} is a local edit, not available here")
}

/// The display view the page's address names (PF5922).
pub fn read_view() -> View {
    #[cfg(target_arch = "wasm32")]
    {
        let hash = web_sys::window()
            .and_then(|w| w.location().hash().ok())
            .unwrap_or_default();
        View::of_fragment(&hash)
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        View::default()
    }
}

/// What the page's address names.
pub fn read() -> Link {
    #[cfg(target_arch = "wasm32")]
    {
        let hash = web_sys::window()
            .and_then(|w| w.location().hash().ok())
            .unwrap_or_default();
        parse(&hash)
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        (None, Vec::new(), None)
    }
}

/// Puts the view into the page's address (replacing, not adding, a history entry).
pub fn write(case: &str, point: &Point, mode: Mode, view: View) {
    let f = fragment(case, point, mode, view);
    #[cfg(target_arch = "wasm32")]
    {
        if let Some(h) = web_sys::window().and_then(|w| w.history().ok()) {
            let _ = h.replace_state_with_url(&wasm_bindgen::JsValue::NULL, "", Some(&f));
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        let _ = f;
    }
}

#[cfg(test)]
mod tests {
    use super::{Opens, fragment, missing_text, opens, parse};
    use crate::Offered;
    use crate::display::{DisplayMode, View};
    use scx_lab::{Mode, Point, Value};

    #[test]
    fn a_fragment_reads_back_as_written() {
        let mut p = Point::new();
        p.insert("angle".into(), Value::Num(315.0));
        p.insert("fillet".into(), Value::Num(0.5));
        let f = fragment("sphere_box_fillet", &p, Mode::Sample, View::default());
        assert_eq!(
            f,
            "#case=sphere_box_fillet&angle=315.0&fillet=0.5&mode=sample"
        );
        let (case, point, mode) = parse(&f);
        assert_eq!(case.as_deref(), Some("sphere_box_fillet"));
        assert_eq!(mode.as_deref(), Some("sample"));
        assert_eq!(
            point,
            [
                ("angle".into(), "315.0".into()),
                ("fillet".into(), "0.5".into())
            ]
        );
    }

    /// The NURBS switch (PF5895) is a standard parameter, so its link key is `nurbs=on`.
    #[test]
    fn the_nurbs_switch_is_in_the_link_as_a_parameter() {
        let mut p = Point::new();
        p.insert(scx_lab::case::NURBS.into(), Value::Text("on".into()));
        let f = fragment("two_cylinders", &p, Mode::Prove, View::default());
        assert_eq!(f, "#case=two_cylinders&nurbs=on&mode=prove");
        let (_, point, _) = parse(&f);
        assert_eq!(point, [("nurbs".into(), "on".into())]);
    }

    #[test]
    fn the_display_view_is_in_the_link_and_is_not_a_parameter() {
        let mut p = Point::new();
        p.insert("fillet".into(), Value::Num(0.5));
        let v = View {
            mode: DisplayMode::Gauss,
            normals: true,
        };
        let f = fragment("c", &p, Mode::Prove, v);
        assert_eq!(f, "#case=c&fillet=0.5&mode=prove&view=gauss&normals=1");
        assert_eq!(View::of_fragment(&f), v);
        let (_, point, _) = parse(&f);
        assert_eq!(point, [("fillet".into(), "0.5".into())]);
    }

    fn cases(names: &[&str]) -> Vec<Offered> {
        names.iter().map(|n| ((*n).into(), "// s".into())).collect()
    }

    #[test]
    fn a_link_names_the_case_shown_and_a_copys_name_reads_back() {
        let f = fragment(
            "sphere_box_fillet_2",
            &Point::new(),
            Mode::Prove,
            View::default(),
        );
        assert_eq!(f, "#case=sphere_box_fillet_2&mode=prove");
        let (case, point, mode) = parse(&f);
        assert_eq!(case.as_deref(), Some("sphere_box_fillet_2"));
        assert!(point.is_empty());
        assert_eq!(mode.as_deref(), Some("prove"));
        // a fragment with no case, or an empty one, names none
        assert_eq!(parse("#mode=prove").0, None);
        assert_eq!(parse("").0, None);
    }

    #[test]
    fn a_link_opens_its_case_and_never_quietly_the_first() {
        let l = cases(&["a", "a_2", "b"]);
        assert_eq!(opens(&l, Some("a_2")), Opens::Case(1));
        assert_eq!(opens(&l, None), Opens::First);
        assert_eq!(opens(&l, Some("")), Opens::First);
        // someone else's local copy: said so, not the case it was copied from
        assert_eq!(opens(&l, Some("a_3")), Opens::Missing("a_3".into()));
        assert_eq!(opens(&[], Some("a")), Opens::Missing("a".into()));
    }

    #[test]
    fn the_message_for_a_missing_case_is_plain_and_the_name_is_made_safe() {
        assert_eq!(
            missing_text("sphere_2"),
            "sphere_2 is a local edit, not available here"
        );
        let t = missing_text("a b/<script>");
        assert!(t.starts_with("a?b??script?"), "{t}");
        assert!(missing_text(&"x".repeat(500)).len() < 120);
    }
}
