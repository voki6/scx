// Written for solidcorex. Apache-2.0.
//! What the viewer says about a face, an edge or a vertex when it is hovered or picked (row
//! PF5985, Brett 12-20): its surface or curve and their parameters, its size, its neighbours,
//! and the case's shapes it came from. Every line is written once, when the scene is made
//! ([`crate::scene::Scene::of`]), so a hover only looks the lines up: no kernel query per frame.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_lab::case::{Case, Node};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Definition, Surface};

/// `x` in at most 6 decimals, trailing zeros and a negative zero dropped.
#[must_use]
pub fn num(x: f64) -> String {
    if !x.is_finite() {
        return format!("{x}");
    }
    let s = format!("{x:.6}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".to_string()
    } else {
        s.to_string()
    }
}

/// A point or vector as `(x, y, z)`.
#[must_use]
pub fn triple(p: [f64; 3]) -> String {
    format!("({}, {}, {})", num(p[0]), num(p[1]), num(p[2]))
}

/// An angle in radians as degrees.
fn degrees(a: f64) -> String {
    format!("{} deg", num(a.to_degrees()))
}

/// The knot vector's distinct values, with multiplicities where above one (`0 (4), 1 (4)`);
/// a long list cut to its ends.
fn knots(k: &[f64]) -> String {
    let mut runs: Vec<(f64, usize)> = Vec::new();
    for &x in k {
        match runs.last_mut() {
            Some((v, n)) if *v == x => *n += 1,
            _ => runs.push((x, 1)),
        }
    }
    let one = |(v, n): &(f64, usize)| {
        if *n > 1 {
            format!("{} ({n})", num(*v))
        } else {
            num(*v)
        }
    };
    let all: Vec<String> = runs.iter().map(one).collect();
    if all.len() <= 8 {
        all.join(", ")
    } else {
        let head = all.get(..3).unwrap_or_default().join(", ");
        let tail = all.get(all.len() - 3..).unwrap_or_default().join(", ");
        format!("{head}, ... {} more ..., {tail}", all.len() - 6)
    }
}

/// A NURBS net's lines: its degrees, control points and knots in `u` and `v`.
fn net_lines(n: &scx_nurbs_surface::NurbsSurface<3>, out: &mut Vec<String>) {
    let p = n.points();
    out.push(format!(
        "degree {} x {}, {} x {} control points{}",
        n.degree(ParamAxis::U),
        n.degree(ParamAxis::V),
        p.nrows(),
        p.ncols(),
        if n.is_rational() { ", rational" } else { "" }
    ));
    out.push(format!("knots u: {}", knots(n.knots(ParamAxis::U))));
    out.push(format!("knots v: {}", knots(n.knots(ParamAxis::V))));
}

/// The surface's kind and parameters, a line each.
#[must_use]
pub fn surface_lines(s: &Surface) -> Vec<String> {
    let mut out = Vec::new();
    let reversed = |sense: scx_num::frame::Sense| {
        if sense == scx_num::frame::Sense::Reversed {
            " (reversed)"
        } else {
            ""
        }
    };
    match s {
        Surface::Plane(p) => {
            let f = p.frame();
            out.push("plane".to_string());
            out.push(format!("point {}", triple(f.origin().to_array())));
            out.push(format!("normal {}", triple(f.z().as_vec().to_array())));
        }
        Surface::Cylinder(c) => {
            let f = c.frame();
            out.push(format!("cylinder{}", reversed(c.sense())));
            out.push(format!("radius {}", num(c.radius().mm())));
            out.push(format!("axis point {}", triple(f.origin().to_array())));
            out.push(format!("axis {}", triple(f.z().as_vec().to_array())));
        }
        Surface::Cone(c) => {
            let f = c.frame();
            out.push(format!("cone{}", reversed(c.sense())));
            out.push(format!("apex {}", triple(c.pole().point.to_array())));
            out.push(format!("axis {}", triple(f.z().as_vec().to_array())));
            out.push(format!("half-angle {}", degrees(c.half_angle())));
            out.push(format!(
                "radius {} at {}",
                num(c.radius().mm()),
                triple(f.origin().to_array())
            ));
        }
        Surface::Sphere(sp) => {
            out.push(format!("sphere{}", reversed(sp.sense())));
            out.push(format!("centre {}", triple(sp.frame().origin().to_array())));
            out.push(format!("radius {}", num(sp.radius().mm())));
        }
        Surface::Torus(t) => {
            let f = t.frame();
            out.push(format!("torus{}", reversed(t.sense())));
            out.push(format!("centre {}", triple(f.origin().to_array())));
            out.push(format!("axis {}", triple(f.z().as_vec().to_array())));
            out.push(format!(
                "major radius {}, minor radius {}",
                num(t.major().mm()),
                num(t.minor().mm())
            ));
        }
        Surface::Nurbs(n) => {
            out.push("nurbs".to_string());
            net_lines(n, &mut out);
        }
        Surface::Procedural(p) => {
            match p.definition() {
                Definition::Revolution(r) => {
                    out.push("procedural: revolution".to_string());
                    out.push(format!("axis point {}", triple(r.origin().to_array())));
                    out.push(format!("axis {}", triple(r.axis().as_vec().to_array())));
                }
                Definition::Extrusion(e) => {
                    out.push("procedural: extrusion".to_string());
                    out.push(format!("along {}", triple(e.along().to_array())));
                }
                Definition::Sweep(_) => out.push("procedural: sweep".to_string()),
                Definition::InVolume(_) => out.push("procedural: in-volume".to_string()),
                Definition::Blend(_) => out.push("procedural: blend".to_string()),
                Definition::Offset(_) => out.push("procedural: offset".to_string()),
                Definition::DraftWall(_) => out.push("procedural: draft wall".to_string()),
                #[allow(unreachable_patterns)] // a kind added later is still named
                _ => out.push("procedural".to_string()),
            }
            out.push("its net:".to_string());
            net_lines(p.net(), &mut out);
        }
        #[allow(unreachable_patterns)] // a kind added later is still named
        _ => out.push("other".to_string()),
    }
    out
}

/// The curve's kind and parameters, a line each, and the edge's length over `interval`
/// where it is closed-form (a line's or a circle's), else `polyline`'s (the drawn one).
#[must_use]
pub fn curve_lines(c: &Curve, interval: (f64, f64), polyline: f64) -> Vec<String> {
    let mut out = Vec::new();
    let span = (interval.1 - interval.0).abs();
    let mut length = None;
    match c {
        Curve::Line(l) => {
            out.push("line".to_string());
            out.push(format!("point {}", triple(l.origin().to_array())));
            out.push(format!("direction {}", triple(l.direction().to_array())));
            length = Some(l.direction().length() * span);
        }
        Curve::Circle(k) => {
            let f = k.frame();
            out.push(if span < std::f64::consts::TAU * (1.0 - 1e-12) {
                format!("circle (arc of {})", degrees(span))
            } else {
                "circle".to_string()
            });
            out.push(format!("centre {}", triple(f.origin().to_array())));
            out.push(format!("axis {}", triple(f.z().as_vec().to_array())));
            out.push(format!("radius {}", num(k.radius().mm())));
            length = Some(k.radius().mm() * span);
        }
        Curve::Ellipse(e) => {
            let f = e.frame();
            out.push("ellipse".to_string());
            out.push(format!("centre {}", triple(f.origin().to_array())));
            out.push(format!("axis {}", triple(f.z().as_vec().to_array())));
            out.push(format!(
                "semi-axes {} along {}, {}",
                num(e.semi_x().mm()),
                triple(f.x().as_vec().to_array()),
                num(e.semi_y().mm())
            ));
        }
        Curve::Nurbs(n) => {
            out.push("nurbs".to_string());
            out.push(format!(
                "degree {}, {} control points{}",
                n.degree(),
                n.points().len(),
                if n.is_rational() { ", rational" } else { "" }
            ));
            out.push(format!("knots: {}", knots(n.knots())));
        }
        other => out.push(crate::scene::curve_kind(other).to_string()),
    }
    out.push(match length {
        Some(l) => format!("length {}", num(l)),
        None => format!("length {} (drawn polyline)", num(polyline)),
    });
    out
}

/// What a face of `body` is: its surface, the area of its drawn triangles, its edge count.
#[must_use]
pub fn face_lines(face: scx_brep::Face<'_>, mesh_area: f64) -> Vec<String> {
    let mut out = surface_lines(face.surface());
    out.push(format!("area {} (drawn mesh)", num(mesh_area)));
    let edges: BTreeSet<String> = face.uses().map(|u| u.edge().id().to_string()).collect();
    out.push(format!("{} edges", edges.len()));
    out
}

/// What an edge of `body` is: its curve and length, the faces it bounds and its end vertices.
#[must_use]
pub fn edge_lines(edge: scx_brep::Edge<'_>, polyline: f64) -> Vec<String> {
    let mut out = match edge.shape() {
        EdgeShape::Curve { curve, interval } => {
            curve_lines(curve, (interval.min(), interval.max()), polyline)
        }
        EdgeShape::Collapsed => vec!["collapsed (no curve)".to_string()],
    };
    let faces: Vec<String> = edge.fins().map(|f| f.face.to_string()).collect();
    out.push(format!("faces: {}", list(&faces)));
    out.push(format!("from {} to {}", edge.start().id(), edge.end().id()));
    out
}

/// What a vertex of `body` is: where it is and its edges.
#[must_use]
pub fn vertex_lines(v: scx_brep::Vertex<'_>) -> Vec<String> {
    let p = v.point();
    let edges: Vec<String> = v.edges().map(|e| e.id().to_string()).collect();
    vec![
        format!("at {}", triple([p.x, p.y, p.z])),
        format!("edges: {}", list(&edges)),
    ]
}

/// Ids as a comma list, or `none`.
fn list(ids: &[String]) -> String {
    if ids.is_empty() {
        "none".to_string()
    } else {
        ids.join(", ")
    }
}

/// A shape of the case's recipe as the details name it: `node 2 (cylinder r 3, h 10)`.
#[must_use]
pub fn node_label(case: &Case, i: usize) -> String {
    let what = match case.nodes.get(i) {
        Some(Node::Cylinder { radius, height, .. }) => {
            format!("cylinder r {}, h {}", num(*radius), num(*height))
        }
        Some(Node::Sphere { radius, .. }) => format!("sphere r {}", num(*radius)),
        Some(Node::Block { size, .. }) => {
            format!(
                "block {} x {} x {}",
                num(size[0]),
                num(size[1]),
                num(size[2])
            )
        }
        Some(Node::Boolean { op, .. }) => format!("{op:?}").to_lowercase(),
        Some(Node::Blend { kind, size, .. }) => {
            let kind = format!("{kind:?}").to_lowercase();
            format!("{kind} {}", num(*size))
        }
        None => "unknown".to_string(),
    };
    format!("node {i} ({what})")
}

/// The line naming the case's shapes a face came from (the lab's face origins: the primitives
/// it descends from), or that it came from none (made by an operation: a blend's face).
#[must_use]
pub fn origin_line(case: &Case, origins: Option<&BTreeSet<usize>>) -> String {
    match origins.filter(|o| !o.is_empty()) {
        Some(o) => format!(
            "from {}",
            o.iter()
                .map(|&i| node_label(case, i))
                .collect::<Vec<_>>()
                .join(", ")
        ),
        None => "from no primitive (made by an operation)".to_string(),
    }
}

/// Each face's origin line by face id, for [`crate::scene::Scene::origins`].
#[must_use]
pub fn origin_lines(
    case: &Case,
    body: &Brep,
    origins: &BTreeMap<FaceId, BTreeSet<usize>>,
) -> BTreeMap<String, String> {
    body.faces()
        .map(|f| (f.id().to_string(), origin_line(case, origins.get(&f.id()))))
        .collect()
}
