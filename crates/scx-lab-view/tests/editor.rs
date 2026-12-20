// Written for solidcorex. Apache-2.0.
//! The script editor (row PF5766): a new case builds the body its closed form gives, a
//! script that does not load is marked on its line, the sliders follow the declarations,
//! a published case is never written over, and a bundle lists its files' SHA-256.

use scx_lab::case::Param;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point, Value, load};
use scx_lab_view::CASES;
use scx_lab_view::editor::{
    Entry, Mark, NEW_CASE, hex, kept_point, layout, published, readme, save_refusal, sha256,
};
use scx_lab_view::job::{Request, check, show};
use scx_num::budget::Stop;

fn params(source: &str) -> Vec<Param> {
    load(source, &Point::new())
        .unwrap_or_else(|e| unreachable!("{e}"))
        .params
}

/// The new case's block w x w x 2 less its hole of radius hole * w / 2 right through:
/// volume 2 w^2 - 2 pi r^2, at the defaults (w 4, r 1) and at the far corner (w 10, r 4.5).
#[test]
fn a_new_case_builds_its_block_with_the_hole_its_closed_form_gives() {
    for (w, hole) in [(4.0, 0.5), (10.0, 0.9)] {
        let mut point = Point::new();
        point.insert("w".into(), Value::Num(w));
        point.insert("hole".into(), Value::Num(hole));
        let b = show(&Request {
            seq: 1,
            case: CASES.len(),
            source: NEW_CASE.into(),
            point: point.clone(),
            mode: Mode::Prove,
        });
        assert!(b.failed.is_none(), "{:?}", b.failed);
        let case = b.case.unwrap_or_else(|e| unreachable!("refused: {e}"));
        let s = b.scene.unwrap_or_else(|e| unreachable!("no scene: {e}"));
        let r = check(&case, Mode::Prove, Scope::Feature, &Stop::new());
        assert!(r.not_made.is_none(), "{:?}", r.not_made);
        let radius = hole * w / 2.0;
        let truth = 2.0 * w * w - 2.0 * std::f64::consts::PI * radius * radius;
        let (v, err) = r.volume.unwrap_or_else(|| unreachable!("no volume"));
        assert!(
            (v - truth).abs() <= err + 1e-9 * truth,
            "{v} vs {truth} +/- {err}"
        );
        // six planes (top and bottom pierced) and the hole's wall
        assert_eq!(r.surfaces.get("plane"), Some(&6));
        assert!(r.surfaces.get("cylinder").is_some_and(|n| *n >= 1));
        assert_eq!(s.faces.len(), r.counts.map_or(0, |c| c[0]));
    }
}

#[test]
fn a_script_that_does_not_load_is_marked_on_its_line() {
    // line 3 calls a function no script may call
    let bad = "describe(\"x\", \"y\");\nlet a = param(\"a\", 1.0, #{ min: 0.0, max: 2.0, unit: \"mm\" });\nlet b = no_such_function(a);\n";
    let m: Mark = load(bad, &Point::new())
        .err()
        .unwrap_or_else(|| unreachable!("loaded"))
        .into();
    assert_eq!(m.line, Some(3), "{m}");
    assert!(m.to_string().starts_with("line 3"), "{m}");
    // a syntax error: the unclosed bracket's line
    let broken = "describe(\"x\", \"y\");\n\nlet a = (1.0 + ;\n";
    let m: Mark = load(broken, &Point::new())
        .err()
        .unwrap_or_else(|| unreachable!("parsed"))
        .into();
    assert_eq!(m.line, Some(3), "{m}");
    // the pane lays the marked line on a red ground, the others on none
    let job = layout(bad, Some(3), egui::Color32::BLACK);
    let red: Vec<&str> = job
        .sections
        .iter()
        .filter(|s| s.format.background != egui::Color32::TRANSPARENT)
        .filter_map(|s| job.text.get(s.byte_range.start.0..s.byte_range.end.0))
        .collect();
    assert_eq!(red, ["let b = no_such_function(a);\n"]);
}

#[test]
fn the_sliders_follow_the_declarations_keeping_values_still_admitted() {
    let before = "describe(\"x\", \"y\");
let w = param(\"w\", 4.0, #{ min: 1.0, max: 10.0, unit: \"mm\" });
let h = param(\"h\", 3.0, #{ min: 1.0, max: 5.0, unit: \"mm\" });
let k = choice(\"k\", \"a\", [\"a\", \"b\"]);
let gone = param(\"gone\", 1.0, #{ min: 0.0, max: 2.0, unit: \"mm\" });
";
    // w's range still holds 8; h's no longer holds 4.5; k becomes a number; gone is gone;
    // fresh is new; the standard nurbs switch is every script's
    let after = "describe(\"x\", \"y\");
let w = param(\"w\", 4.0, #{ min: 2.0, max: 9.0, unit: \"mm\" });
let h = param(\"h\", 2.0, #{ min: 1.0, max: 4.0, unit: \"mm\" });
let k = param(\"k\", 1.0, #{ min: 0.0, max: 2.0, unit: \"mm\" });
let fresh = choice(\"fresh\", \"p\", [\"p\", \"q\"]);
";
    let mut old = kept_point(&params(before), &Point::new());
    old.insert("w".into(), Value::Num(8.0));
    old.insert("h".into(), Value::Num(4.5));
    old.insert("k".into(), Value::Text("b".into()));
    let p = kept_point(&params(after), &old);
    let want: Point = [
        ("h", Value::Num(2.0)),
        ("k", Value::Num(1.0)),
        ("fresh", Value::Text("p".into())),
        ("w", Value::Num(8.0)),
        ("nurbs", Value::Text("off".into())),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    assert_eq!(p, want);
    // and the script runs at the point kept
    assert!(load(after, &p).is_ok());
}

#[test]
fn a_published_case_is_never_written_over_and_only_its_own_script_is_compared() {
    let names = || CASES.iter().map(|c| c.0);
    for (name, _) in CASES {
        assert!(save_refusal(name, names()).is_some(), "{name}");
    }
    assert!(save_refusal("my_case", names()).is_none());
    for bad in ["", "a b", "../x", "x.rhai", &"n".repeat(65)] {
        assert!(save_refusal(bad, names()).is_some(), "{bad:?}");
    }
    let offered = scx_lab_view::offered();
    let (name, source) = CASES.first().copied().unwrap_or_default();
    let comparable: Vec<scx_lab_view::Offered> =
        CASES.iter().map(|&(n, s)| (n.into(), s.into())).collect();
    assert!(offered.iter().any(|(n, _)| &**n == name));
    assert!(published(&comparable, name, source));
    let edited = format!("{source}\n// edited\n");
    assert!(!published(&comparable, name, &edited));
    assert!(!published(&comparable, "new_case", NEW_CASE));
}

#[test]
fn sha256_gives_the_standards_digests() {
    // FIPS 180-4 examples, and one across a block's end (55, 56, 64 bytes)
    assert_eq!(
        hex(&sha256(b"")),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert_eq!(
        hex(&sha256(b"abc")),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    assert_eq!(
        hex(&sha256(
            b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"
        )),
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
    );
    assert_eq!(
        hex(&sha256(b"describe(1)")),
        "92fe3ba0406e463026aef3a5aa0c0345a90ba46157642204852de1a9c7db5f88"
    );
}

#[test]
fn a_bundle_readme_names_the_point_the_mode_and_each_files_digest() {
    let mut point = Point::new();
    point.insert("w".into(), Value::Num(4.0));
    let e = Entry {
        name: "my_case".into(),
        source: "describe(1)".into(),
        point,
        mode: Mode::Sample,
    };
    let text = readme(&e, &[("my_case.rhai".into(), b"describe(1)")]);
    assert!(text.starts_with("# my_case:"), "{text}");
    assert!(text.contains("- w = 4\n"), "{text}");
    assert!(text.contains(
        "| my_case.rhai | 92fe3ba0406e463026aef3a5aa0c0345a90ba46157642204852de1a9c7db5f88 |"
    ));
}

#[test]
fn a_saved_case_and_an_export_are_written_where_they_say() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("editor-save");
    let _ = std::fs::remove_dir_all(&dir);
    let names = || CASES.iter().map(|c| c.0);
    let (published_name, _) = CASES.first().copied().unwrap_or_default();
    assert!(scx_lab_view::editor::save(&dir, published_name, NEW_CASE, names()).is_err());
    assert!(!dir.join(format!("{published_name}.rhai")).exists());
    let path = scx_lab_view::editor::save(&dir, "my_case", NEW_CASE, names())
        .unwrap_or_else(|e| unreachable!("{e}"));
    assert_eq!(
        std::fs::read_to_string(&path).ok().as_deref(),
        Some(NEW_CASE)
    );
    let e = Entry {
        name: "my_case".into(),
        source: NEW_CASE.into(),
        point: Point::new(),
        mode: Mode::Prove,
    };
    let folder = scx_lab_view::editor::export(&dir.join("export"), &e)
        .unwrap_or_else(|e| unreachable!("{e}"));
    let script = std::fs::read(folder.join("my_case.rhai")).unwrap_or_default();
    let text = std::fs::read_to_string(folder.join("README.md")).unwrap_or_default();
    assert_eq!(script, NEW_CASE.as_bytes());
    assert!(text.contains(&hex(&sha256(NEW_CASE.as_bytes()))), "{text}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The page's worker runs the script an ask carries: a new case no bundle holds builds.
#[test]
fn the_worker_builds_an_edited_script_it_is_handed() {
    use scx_lab_view::job::serve;
    use scx_lab_view::wire::{Ask, build_text, shown_of};
    let ask = Ask {
        seq: 9,
        scope: Scope::Feature,
        case: CASES.len(),
        mode: Mode::Sample,
        point: Point::new(),
        source: Some(NEW_CASE.to_string()),
    };
    let answer = serve(&build_text(&ask));
    let (seq, scene, failed) = shown_of(&answer).unwrap_or_else(|| unreachable!("{answer}"));
    assert_eq!(seq, 9);
    assert!(failed.is_none(), "{failed:?}");
    assert!(scene.is_ok_and(|s| !s.faces.is_empty()));
}
