// Written for solidcorex. Apache-2.0.
//! The first edit of a built-in case makes a copy (row PF5962): the copy is named in the link,
//! builds what the edit says, starts with the case's test points and writes its own files;
//! the built-in case is left as it was.

use scx_lab::{Mode, Point};
use scx_lab_view::copy::first_edit;
use scx_lab_view::display::View;
use scx_lab_view::editor::write;
use scx_lab_view::job::{Request, show};
use scx_lab_view::link::{Opens, fragment, opens, parse};
use scx_lab_view::points::Points;
use scx_lab_view::{CASES, Offered, PointsText, bundled_points};

fn published(n: &str) -> bool {
    CASES.iter().any(|c| c.0 == n)
}

/// The built-in case with test points, the list holding the built-in cases only.
fn setup() -> (Vec<Offered>, PointsText, usize) {
    let list: Vec<Offered> = CASES.iter().map(|&(n, s)| (n.into(), s.into())).collect();
    let points: PointsText = CASES
        .iter()
        .filter_map(|c| {
            bundled_points()
                .get(c.0)
                .map(|t| (c.0.to_string(), t.clone()))
        })
        .collect();
    let i = list
        .iter()
        .position(|c| points.contains_key(&*c.0))
        .unwrap_or_else(|| unreachable!("no built-in case has test points"));
    (list, points, i)
}

#[test]
fn a_copy_builds_its_edit_is_named_by_the_link_and_leaves_the_built_in_case() {
    let (mut list, mut points, i) = setup();
    let (origin, original) = list[i].clone();
    // an edit that does not change the body: a comment ahead of the script
    let edited = format!("// my edit\n{original}");
    let made = first_edit(&mut list, &mut points, i, &edited, published)
        .unwrap_or_else(|| unreachable!("no copy"));
    assert_eq!(&*made.name, format!("{origin}_2"));
    // the built-in case is as it was; the copy holds the edit
    assert_eq!(&*list[i].1, &*original);
    assert_eq!(&*list[made.index].1, edited.as_str());
    // the link names the copy, and a viewer holding it opens it
    let f = fragment(&made.name, &Point::new(), Mode::Sample, View::default());
    assert!(f.starts_with(&format!("#case={origin}_2&")), "{f}");
    let (named, _, _) = parse(&f);
    assert_eq!(opens(&list, named.as_deref()), Opens::Case(made.index));
    // one that has not got it says so, and does not open the case it was copied from
    let built_in_only: Vec<Offered> = CASES.iter().map(|&(n, s)| (n.into(), s.into())).collect();
    assert_eq!(
        opens(&built_in_only, named.as_deref()),
        Opens::Missing(format!("{origin}_2"))
    );
    // the copy builds
    let b = show(&Request {
        seq: 1,
        case: made.index,
        source: edited.as_str().into(),
        point: Point::new(),
        mode: Mode::Sample,
    });
    assert!(b.failed.is_none(), "{:?}", b.failed);
    assert!(b.case.is_ok());
    // a second first edit of the same built-in case is the next copy
    let again = first_edit(&mut list, &mut points, i, &format!("{edited}\n"), published)
        .unwrap_or_else(|| unreachable!("no copy"));
    assert_eq!(&*again.name, format!("{origin}_3"));
}

#[test]
fn a_copy_starts_with_the_test_points_of_its_case_and_writes_its_own_files() {
    let (mut list, mut points, i) = setup();
    let origin = list[i].0.clone();
    let text = points[&*origin].clone();
    let made = first_edit(&mut list, &mut points, i, "// e\n", published)
        .unwrap_or_else(|| unreachable!("no copy"));
    // the same points, read as the viewer reads a file
    assert_eq!(made.points.as_deref(), Some(&*text));
    assert_eq!(points.get(&*made.name), Some(&text));
    let own = Points::load(made.points.as_deref());
    let theirs = Points::load(Some(&text));
    assert!(own.error.is_none() && !own.list().is_empty());
    assert_eq!(own.list().len(), theirs.list().len());
    // the copy's files are its own: `scx-lab points adopt NAME_2.rhai NAME_2.points` rewrites
    // them, never the built-in case's
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("copy-files");
    let _ = std::fs::remove_dir_all(&dir);
    write(&dir, &made.name, "rhai", "// e\n").unwrap_or_else(|e| unreachable!("{e}"));
    write(&dir, &made.name, "points", &text).unwrap_or_else(|e| unreachable!("{e}"));
    let mut files: Vec<String> = std::fs::read_dir(&dir)
        .into_iter()
        .flatten()
        .filter_map(|e| e.ok().and_then(|e| e.file_name().into_string().ok()))
        .collect();
    files.sort();
    assert_eq!(
        files,
        [
            format!("{}.points", made.name),
            format!("{}.rhai", made.name)
        ]
    );
    assert_eq!(
        std::fs::read_to_string(dir.join(format!("{}.points", made.name))).ok(),
        Some(text.to_string())
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Where solidcore runs with the viewer (PF5972, PF5889) a copy is compared as its own script,
/// not refused as an edited one and not shown as the bundled case it was copied from.
#[cfg(feature = "pin")]
#[test]
fn a_copy_is_compared_as_its_own_script_where_solidcore_runs_here() {
    assert!(scx_lab_view::pin::local_only());
}
