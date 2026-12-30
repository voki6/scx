// Written for solidcorex. Apache-2.0.
//! Synthetic, fully independent rational and polynomial end loops.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
#![allow(unused_imports)]
use scx_algo::executor::Serial;
use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, Origin,
    RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::units::Length;
use scx_num::{
    extent1d::Extent1d,
    frame::{
        Frame,
        Sense::{Forward as F, Reversed as R},
    },
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{
    Net, NurbsSurface,
    ParamAxis::{U, V},
};
use scx_surface::{Plane, Surface};

use std::sync::Arc;
type Net3 = NurbsSurface<3>;
fn knots(deg: usize, n: usize) -> KnotVector {
    let mut v = vec![0.];
    for i in 0..=n {
        v.extend(std::iter::repeat_n(i as f64 / n as f64, deg));
    }
    v.push(1.);
    KnotVector::new(deg, v).unwrap()
}

// The two end curves are either clamped cubic spans of a smooth section,
// or rational quadratic quadrants of a circle. In both cases each panel
// owns an interval of a common surface. Neither needs analytic promotion.
fn specimen(bore: bool, n: usize, cubic: bool, doc: Document) -> Brep {
    let mut xyz = Vec::new();
    let mut wt = Vec::new();
    let mut profile = Vec::new();
    let q = std::f64::consts::FRAC_1_SQRT_2;
    let r = 4.;
    for quarter in 0..4 {
        let local = if cubic {
            vec![(r, 0., 1.), (r, 2., 1.), (2., r, 1.)]
        } else {
            vec![(r, 0., 1.), (r, r, q)]
        };
        for (mut x, mut y, w) in local {
            for _ in 0..quarter {
                (x, y) = (-y, x);
            }
            profile.push((x, y, w));
        }
    }
    profile.push((r, 0., 1.));
    let offsets: &[f64] = if cubic { &[0., 2., -3., 0.] } else { &[0., 0.] };
    for &(x, y, w) in &profile {
        for (j, &d) in offsets.iter().enumerate() {
            xyz.push([x + d, y, 24. * j as f64 / (offsets.len() - 1) as f64]);
            wt.push(w);
        }
    }
    let net = NurbsSurface::new(
        knots(if cubic { 3 } else { 2 }, 4),
        knots(offsets.len() - 1, 1),
        Net::new(profile.len(), offsets.len(), xyz).unwrap(),
        (!cubic).then(|| Net::new(profile.len(), offsets.len(), wt).unwrap()),
    )
    .unwrap();
    solid(bore, n, &net, if cubic { 4 } else { 2 }, doc).unwrap()
}
fn line(x: f64, y: f64, dx: f64, dy: f64, span: Extent1d) -> UseGeom {
    UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::through(Point2::new(x, y), Point2::new(x + dx, y + dy)).unwrap(),
        ),
        interval: span,
    }
}
fn solid(bore: bool, n: usize, w: &Net3, count: usize, doc: Document) -> Result<Brep, String> {
    let mut d = Draft::new();
    let reg = d.add_region(true).unwrap();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let inner = d.add_shell(ShellRecord::new(reg)).unwrap();
    let sides = [outer, inner];
    let all = Extent1d::new(0., 1.).unwrap();
    let mut rim = [vec![], vec![]];
    let mut up = vec![];
    let p = |i: usize, j: usize| {
        let a = std::f64::consts::TAU * (i % n) as f64 / n as f64;
        Point3::new(
            12. * a.cos(),
            12. * a.sin(),
            24. * j as f64 - if bore { 0. } else { 24. },
        )
    };
    let mut v = [vec![], vec![]];
    for j in 0..2 {
        for i in 0..n {
            v[j].push(d.add_vertex(VertexRecord::new(p(i, j))).unwrap());
        }
    }
    let mut seg = |i, j, k, l| {
        d.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(scx_curve::Line::through(p(i, j), p(k, l)).unwrap()),
                interval: all,
            },
            [v[j][i], v[l][k]],
        ))
        .unwrap()
    };
    for i in 0..n {
        for j in 0..2 {
            rim[j].push(seg(i, j, (i + 1) % n, j));
        }
        up.push(seg(i, 0, i, 1));
    }
    let ring = |j| {
        LoopRecord::new(
            (0..n)
                .map(|i| {
                    let x = p(i, j).to_array();
                    let y = p(i + 1, j).to_array();
                    EdgeUse::new(
                        rim[j][i],
                        F,
                        line(x[0], x[1], y[0] - x[0], y[1] - x[1], all),
                    )
                })
                .collect(),
        )
    };
    if !bore && n > 0 {
        let plane = Plane::new(
            Frame::new(
                Point3::new(0., 0., -24.),
                Vec3::new(0., 0., 1.),
                Vec3::new(1., 0., 0.),
            )
            .unwrap(),
        );
        d.add_face(FaceRecord::new(
            Surface::Plane(plane),
            [inner, outer],
            vec![ring(0)],
        ))
        .unwrap();
    }
    for i in 0..n {
        let a = p(i, 0);
        let dx = p(i + 1, 0) - a;
        let dz = p(i, 1) - a;
        let len = dx.length();
        let plane = Plane::new(Frame::new(a, dx.cross(dz), dx).unwrap());
        let uses = vec![
            EdgeUse::new(rim[0][i], F, line(0., 0., len, 0., all)),
            EdgeUse::new(up[(i + 1) % n], F, line(len, 0., 0., 24., all)),
            EdgeUse::new(rim[1][i], R, line(0., 24., len, 0., all)),
            EdgeUse::new(up[i], R, line(0., 0., 0., 24., all)),
        ];
        d.add_face(FaceRecord::new(
            Surface::Plane(plane),
            sides,
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    let s = Surface::Nurbs(Arc::new(w.clone()));
    let mut vert = [vec![], vec![]];
    let mut rails = [vec![], vec![]];
    let mut cross = vec![];
    let t = |i: usize| i as f64 / count as f64;
    let span = |i| Extent1d::new(t(i), t(i + 1)).unwrap();
    for (j, vs) in vert.iter_mut().enumerate() {
        let c = w.iso(V, j as f64).unwrap();
        for i in 0..count {
            vs.push(
                d.add_vertex(VertexRecord::new(s.point(Point2::new(t(i), j as f64))))
                    .unwrap(),
            );
        }
        let plane = Plane::new(
            Frame::new(
                Point3::new(0., 0., 24. * j as f64),
                Vec3::new(0., 0., 1.),
                Vec3::new(1., 0., 0.),
            )
            .unwrap(),
        );
        let flat = NurbsCurve::new(
            c.knot_vector().clone(),
            c.points().iter().map(|q| [q[0], q[1]]).collect(),
            c.weights().map(<[_]>::to_vec),
        )
        .unwrap();
        let flat = Curve2::Nurbs(Arc::new(flat));
        let c = Curve::Nurbs(Arc::new(c));
        let mut uses = vec![];
        for i in 0..count {
            let edge = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: c.clone(),
                        interval: span(i),
                    },
                    [vs[i], vs[(i + 1) % count]],
                ))
                .unwrap();
            rails[j].push(edge);
            uses.push(EdgeUse::new(
                edge,
                if bore || j == 0 && n > 0 { R } else { F },
                UseGeom::Pcurve {
                    curve: flat.clone(),
                    interval: span(i),
                },
            ));
        }
        d.add_face(FaceRecord::new(
            Surface::Plane(plane),
            if j == 0 && (bore || n == 0) {
                [inner, outer]
            } else {
                sides
            },
            if bore || j == 0 && n > 0 {
                uses.reverse();
                vec![ring(if bore { j } else { 1 }), LoopRecord::new(uses)]
            } else {
                vec![LoopRecord::new(uses)]
            },
        ))
        .unwrap();
    }
    let all = Extent1d::new(0., 1.).unwrap();
    for i in 0..count {
        let c = Curve::Nurbs(Arc::new(w.iso(U, t(i)).unwrap()));
        cross.push(
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: c,
                    interval: all,
                },
                [vert[0][i], vert[1][i]],
            ))
            .unwrap(),
        );
    }
    for i in 0..count {
        let uses = vec![
            EdgeUse::new(rails[0][i], F, line(0., 0., 1., 0., span(i))),
            EdgeUse::new(cross[(i + 1) % count], F, line(t(i + 1), 0., 0., 1., all)),
            EdgeUse::new(rails[1][i], R, line(0., 1., 1., 0., span(i))),
            EdgeUse::new(cross[i], R, line(t(i), 0., 0., 1., all)),
        ];
        d.add_face(FaceRecord::new(
            s.clone(),
            if bore { [inner, outer] } else { sides },
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    d.finish_checking_all(&doc)
        .map(|p| p.0)
        .map_err(|e| format!("{:?}", e.cause))
}
use scx_blend::{BlendAsk, Chamfer, Size, blend};
#[cfg(feature = "prepared")]
use scx_blend::{RimPreview, RimProfile};
use scx_brep::{Changes, EntityChanges, Tracked};
use scx_check::{Scope, check};
use scx_surface::blend::Section;
use std::{collections::BTreeSet, time::Instant};

fn selected(b: &Brep) -> Vec<EdgeId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .last()
        .unwrap()
        .uses()
        .filter(|u| {
            u.edge()
                .uses()
                .any(|a| matches!(a.face().surface(), Surface::Nurbs(_)))
        })
        .map(|u| u.edge().id())
        .collect()
}
fn full(body: &Brep, cx: &mut scx_brep::op::Cx<'_>) -> Result<(), String> {
    let v = check(body, cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    if v.is_proved() && !v.ran_short() {
        Ok(())
    } else {
        Err(format!(
            "list {:?}, undecided {:?}, unchecked {}, short {}",
            v.list.first(),
            v.undecided.first(),
            v.unchecked.len(),
            v.ran_short()
        ))
    }
}
fn same_ids<T: Tracked + Copy + Ord>(
    old: impl Iterator<Item = T>,
    new: impl Iterator<Item = T>,
    change: &EntityChanges<T>,
) -> bool {
    let old = old.collect::<BTreeSet<_>>();
    let new = new.collect::<BTreeSet<_>>();
    let created = change
        .created
        .iter()
        .map(|(i, _)| *i)
        .collect::<BTreeSet<_>>();
    let removed = change
        .removed
        .iter()
        .copied()
        .chain(
            change
                .merged
                .iter()
                .flat_map(|m| m.absorbed.iter().copied()),
        )
        .collect::<BTreeSet<_>>();
    created == new.difference(&old).copied().collect()
        && removed == old.difference(&new).copied().collect()
        && change
            .replaced
            .iter()
            .all(|(i, _)| old.contains(i) && new.contains(i))
        && old
            .iter()
            .all(|&id| change.kept(id).iter().all(|x| new.contains(x)))
}
fn lineage(a: &Brep, b: &Brep, c: &Changes) -> bool {
    same_ids(
        a.faces().map(|v| v.id()),
        b.faces().map(|v| v.id()),
        &c.faces,
    ) && same_ids(
        a.edges().map(|v| v.id()),
        b.edges().map(|v| v.id()),
        &c.edges,
    ) && same_ids(
        a.vertices().map(|v| v.id()),
        b.vertices().map(|v| v.id()),
        &c.vertices,
    )
}
#[cfg(feature = "prepared")]
#[derive(Default)]
struct TimedSerial(std::sync::OnceLock<Instant>);

#[cfg(feature = "prepared")]
impl scx_algo::executor::Executor for TimedSerial {
    fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
        assert_eq!(n, 2);
        self.0.set(Instant::now()).unwrap();
        scx_algo::executor::Executor::scope(&Serial, n, f);
    }
}
fn main() {
    let d = Document::default();
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let route = args
        .first()
        .expect("choose ordinary, shared, fresh, preview or export");
    assert!(matches!(
        route.as_str(),
        "export" | "ordinary" | "shared" | "fresh" | "preview"
    ));
    assert!(cfg!(feature = "prepared") || matches!(route.as_str(), "ordinary" | "export"));
    let export = route == "export";
    if !export {
        println!(
            "case\troute\tmode\trep\tradius\tstatus\ttotal_ms\tprep_ms\tbuild_ms\tcheck_ms\tfaces\tedges\tvertices\tids_ok\tstable\tdetail"
        );
    }
    for (name, bore, n, cubic) in [
        ("b-hole-rat-4", true, 4, false),
        ("b-hole-cubic-4", true, 4, true),
        ("b-hole-rat-256", true, 256, false),
        ("b-end-rat", false, 0, false),
        ("b-end-cubic", false, 0, true),
        ("b-end-rat-256", false, 256, false),
    ] {
        if args.len() > 1 && !args[1..].iter().any(|s| s == name) {
            continue;
        }
        let b = specimen(bore, n, cubic, d);
        let sel = vec![selected(&b)];
        assert_eq!(sel[0].len(), if cubic { 4 } else { 2 });
        let source = scx_record::encode(&b).unwrap();
        let mut pc = PlainCx::new();
        full(&b, &mut pc.cx(&d)).unwrap();
        if export {
            let back = scx_record::decode(&source, &d, Default::default()).unwrap();
            let ids = selected(&back);
            assert_eq!(ids, sel[0]);
            assert_eq!(source, scx_record::encode(&back).unwrap());
            let folder = std::env::var("SAVE_OUT").unwrap_or_else(|_| ".".into());
            std::fs::write(
                std::path::Path::new(&folder).join(format!("{name}.scxb")),
                &source,
            )
            .unwrap();
            println!(
                "{name}\t{name}.scxb\t{}\t0.25,0.30",
                ids.iter()
                    .map(|e| e.index().to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            );
            continue;
        }
        for round in [true, false] {
            let mode = if round { "Round" } else { "Chamfer" };
            let mut saved = std::collections::BTreeMap::new();
            let mut proofs = Vec::new();
            for rep in 0..=3 {
                #[cfg(feature = "prepared")]
                let mut state = None;
                #[cfg(feature = "prepared")]
                let mut shared = scx_check::PreviewChecks::default();
                for (step, mm) in [0.25, 0.30].into_iter().enumerate() {
                    let mut pc = PlainCx::new();
                    let cx = &mut pc.cx(&d);
                    let mut stage = "build";
                    #[cfg(feature = "prepared")]
                    let mut prep = 0.;
                    #[cfg(not(feature = "prepared"))]
                    let prep = 0.;
                    let mut op = 0.;
                    let l = Length::from_mm(mm);
                    let tick = Instant::now();
                    let ms = || tick.elapsed().as_secs_f64() * 1000.;
                    let result = (|| -> Result<(Brep, Changes), String> {
                        #[cfg(feature = "prepared")]
                        if route == "preview" || route == "fresh" {
                            if state.is_none() || route == "fresh" {
                                stage = "prepare";
                                let prepared = RimPreview::new(
                                    &b,
                                    &sel,
                                    if round {
                                        RimProfile::Round
                                    } else {
                                        RimProfile::Chamfer
                                    },
                                    cx,
                                );
                                prep = ms();
                                state = Some(prepared.map_err(|e| format!("{e:?}"))?);
                            }
                            stage = "preview";
                            // At the last operation before the serial proof, note the end of construction.
                            let pair = TimedSerial::default();
                            let (edit, ()) = state
                                .as_mut()
                                .unwrap()
                                .preview_with(&[l], &Serial, &pair, cx, |_| ())
                                .map_err(|e| format!("{e:?}"))?;
                            op = pair.0.get().unwrap().duration_since(tick).as_secs_f64() * 1000.;
                            return Ok((edit.body, edit.changes));
                        }
                        let out = blend(
                            &b,
                            &[BlendAsk {
                                edges: sel[0].clone(),
                                size: if round {
                                    Size::Radius(l)
                                } else {
                                    Size::Chamfer(Chamfer::Equal(l))
                                },
                                section: if round {
                                    Section::Circle
                                } else {
                                    Section::Chord
                                },
                            }],
                            cx,
                        )
                        .map_err(|e| format!("{e:?}"))?;
                        op = ms();
                        stage = "check";
                        #[cfg(feature = "prepared")]
                        if route == "shared" {
                            let proof = shared
                                .inspect_with(&out.done.body, cx, &Serial, |_| ())
                                .map_err(|e| format!("{e:?}"))?;
                            if !matches!(proof, scx_check::Preview::Proved { .. }) {
                                return Err(format!("{proof:?}"));
                            }
                        } else {
                            full(&out.done.body, cx)?;
                        }
                        #[cfg(not(feature = "prepared"))]
                        full(&out.done.body, cx)?;
                        Ok((out.done.body, out.done.changes))
                    })();
                    let total = ms();
                    let prefix = format!("{name}\t{route}\t{mode}\t{rep}\t{mm:.2}");
                    match result {
                        Ok((body, hist)) => {
                            let bytes = scx_record::encode(&body).unwrap();
                            let ok = lineage(&b, &body, &hist);
                            let same = if let Some((prev, h)) = saved.get(&step) {
                                &bytes == prev && &hist == h
                            } else {
                                if let Ok(folder) = std::env::var("SAVE_OUT") {
                                    std::fs::write(
                                        std::path::Path::new(&folder)
                                            .join(format!("{name}-{mode}-{mm:.2}.scxb")),
                                        &bytes,
                                    )
                                    .unwrap();
                                }
                                proofs.push(body.clone());
                                saved.insert(step, (bytes, hist));
                                true
                            };
                            assert!(ok && same, "unstable or inconsistent IDs on {prefix}");
                            println!(
                                "{prefix}\tok\t{total:.6}\t{prep:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{ok}\t{same}\t",
                                op - prep,
                                total - op,
                                body.faces().len(),
                                body.edges().len(),
                                body.vertices().len()
                            );
                        }
                        Err(err) => println!(
                            "{prefix}\t{stage}_rejected\t{total:.6}\t{prep:.6}\t\t\t\t\t\t\t\t{}",
                            err.replace(['\n', '\t'], " ")
                                .chars()
                                .take(250)
                                .collect::<String>()
                        ),
                    }
                }
            }
            for body in proofs {
                let back =
                    scx_record::decode(&scx_record::encode(&body).unwrap(), &d, Default::default())
                        .unwrap();
                full(&back, &mut PlainCx::new().cx(&d)).unwrap();
            }
            assert_eq!(scx_record::encode(&b).unwrap(), source);
            eprintln!(
                "checked {name} {route} {mode} {} distinct successful sizes",
                saved.len()
            );
        }
    }
}
