// Written for solidcorex. Apache-2.0.
//! The solidcore view's sources (row PF5920): the pin's own display mesh of its native body,
//! the body read into scx for scx's mesher, and scx's check of that body beside the pin's,
//! each named in the JSON, and the two checks' agreement computed from both.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_lab::case::Value;
use scx_lab::json::Json;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::side::Read;
use scx_lab_pin::view::{self, Asks};
use scx_lab_pin::{SideBySide, compare_point_asked};

fn case(name: &str, at: &[(&str, Value)], asks: Asks) -> SideBySide {
    let path = format!(
        "{}/../scx-lab/cases/{name}.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    let point: Point = at
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect();
    compare_point_asked(&source, &point, Mode::Prove, Scope::Full, asks, &|| 0.0).unwrap()
}

fn united() -> Vec<(&'static str, Value)> {
    vec![("blend", Value::Text("none".to_string()))]
}

const ALL: Asks = Asks {
    pin_mesh: true,
    scx_check: true,
};

fn at<'a>(j: &'a Json, path: &[&str]) -> &'a Json {
    path.iter().fold(j, |j, k| {
        j.get(k).unwrap_or_else(|| panic!("no {k} in {path:?}"))
    })
}

fn str_at(j: &Json, path: &[&str]) -> String {
    match at(j, path) {
        Json::Str(s) => s.clone(),
        other => panic!("{path:?}: {}", other.line()),
    }
}

/// Each source says what made its geometry, its mesh, its check and its numbers: the default
/// draws the pin's mesher's triangles of the native body; the second scx's mesher over the
/// opened body; the check toggle scx's Full check beside the pin's.
#[test]
fn each_source_names_its_provenance() {
    let s = case("two_cylinders", &united(), ALL);
    let j = s.json(true);
    let full = ["sources", "full_solidcore"];
    assert_eq!(str_at(&j, &[full[0], full[1], "mesh"]), view::MESHER_PIN);
    assert_eq!(
        str_at(&j, &[full[0], full[1], "geometry"]),
        "solidcore, the native body"
    );
    assert_eq!(str_at(&j, &[full[0], full[1], "check"]), view::CHECK_PIN);
    assert_eq!(at(&j, &[full[0], full[1], "available"]), &Json::Bool(true));
    let scx = ["sources", "solidcore_geometry_scx_mesher"];
    assert_eq!(str_at(&j, &[scx[0], scx[1], "mesh"]), view::MESHER_SCX);
    assert!(str_at(&j, &[scx[0], scx[1], "geometry"]).contains("opened in scx"));
    assert_eq!(at(&j, &[scx[0], scx[1], "available"]), &Json::Bool(true));
    let chk = ["sources", "scx_check_of_pin"];
    assert_eq!(str_at(&j, &[chk[0], chk[1], "check"]), view::CHECK_SCX);
    assert_eq!(at(&j, &[chk[0], chk[1], "available"]), &Json::Bool(true));
    // the mesh itself names its mesher too, and comes with the bodies only
    assert_eq!(
        str_at(&j, &["bodies", "pin_mesh", "mesher"]),
        view::MESHER_PIN
    );
    assert!(s.json(false).get("bodies").is_none());

    // nothing asked: the sources say so, and no mesh or check is made
    let plain = case("two_cylinders", &united(), Asks::NONE);
    let j = plain.json(true);
    assert_eq!(at(&j, &[full[0], full[1], "available"]), &Json::Bool(false));
    assert_eq!(str_at(&j, &[full[0], full[1], "why"]), "not asked");
    assert_eq!(str_at(&j, &[chk[0], chk[1], "why"]), "not asked");
    assert_eq!(at(&j, &["bodies", "pin_mesh"]), &Json::Null);
    assert_eq!(at(&j, &["scx_check_of_pin"]), &Json::Null);
    assert!(plain.pin.mesh.is_none());
}

/// The pin's mesh covers each face of its native body, every triangle naming a face of the
/// record, and the faces' areas (the pin's, each face alone) sum to the body's.
#[test]
fn the_pin_mesh_covers_every_face_and_the_face_areas_sum_to_the_body() {
    let s = case("two_cylinders", &united(), Asks::VIEW);
    let mesh = s.pin.mesh.as_ref().unwrap().as_ref().unwrap();
    let faces = s.pin.counts.unwrap()[0];
    assert_eq!(s.pin.faces.len(), faces);
    assert!(mesh.refused.is_empty(), "{:?}", mesh.refused);
    assert_eq!(mesh.face_of.len(), mesh.triangles.len());
    let mut seen = vec![false; faces];
    for &f in &mesh.face_of {
        seen[f as usize] = true;
    }
    assert!(seen.iter().all(|&x| x), "a face with no triangle: {seen:?}");
    let n = mesh.positions.len();
    assert!(
        mesh.triangles
            .iter()
            .all(|t| t.iter().all(|&i| (i as usize) < n))
    );
    let sum: f64 = s.pin.faces.iter().map(|f| f.area.clone().unwrap()).sum();
    let body = s.pin.area.clone().unwrap().unwrap();
    assert!((sum - body).abs() <= 1e-6 * body, "{sum} vs {body}");
    // every record face and edge was opened in scx under an id of its own
    let ids = s.pin.opened_ids.as_ref().unwrap();
    assert_eq!(ids.faces.len(), faces);
    assert!(ids.faces.iter().all(Option::is_some));
    assert_eq!(ids.edges.len(), mesh.edges.len());
}

/// The agreement is computed from both checks: its scx list is scx's own check of the opened
/// body run again here, its pin list the pin's report line by line, and the verdict compares
/// the two verdicts.
#[test]
fn the_checks_agreement_is_computed_from_both_checks() {
    let s = case("two_cylinders", &united(), ALL);
    let a = s.scx_check.as_ref().unwrap();
    let Some(Read::Opened(body)) = &s.pin.read else {
        panic!("the pin's body did not read")
    };
    let again = view::scx_check(body, s.pin.opened_ids.as_ref().unwrap(), Mode::Prove).unwrap();
    let listed: Vec<_> = a.scx.iter().map(|(f, _)| f.clone()).collect();
    assert_eq!(listed, again.0);
    assert_eq!(a.undecided, again.1);
    assert_eq!(a.pin.len(), s.pin.lines.len());
    let pin_valid = s.pin.validity.as_ref().unwrap().failures == 0;
    let scx_valid = again.0.is_empty() && again.1 == 0;
    assert_eq!(a.verdicts_agree, Some(pin_valid == scx_valid));
    let j = s.json(false);
    assert_eq!(
        at(&j, &["scx_check_of_pin", "verdicts_agree"]),
        &Json::Bool(pin_valid == scx_valid)
    );
}
