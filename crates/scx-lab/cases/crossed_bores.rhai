// Written for solidcorex. Apache-2.0.
// A 20 mm cube centred on the origin with two bores through its centre: bore A of radius 6
// along z, bore B of radius `rb` (rb <= 6) along y, tipped towards z as `lean` falls from 90.
// The edges where the two bores meet (between faces from A and faces from B) are rounded or
// chamfered. At rb = 6 and lean 90 the bores' walls are tangent where their axes are
// closest: the meeting curves are two ellipses crossing at (+-6, 0, 0), where four blends
// meet and vanish (the crossing of equal holes).
//
// A case of its own rather than a `subtract` choice on two_cylinders: the bores pass through
// a cube (two_cylinders unites two free cylinders, B ending on A's axis), and two_cylinders'
// recorded points stay as they are.
//
// The default (rb 5.5, r 1) builds on both; the equal bores are the gates at rb 6.
// Expected: the pin as reference where it builds (rb 4 r 1: 5294.820519 mm^3; rb 5.5 r 1:
// 4833.568642). At rb = 6 there is no reference: the pin refuses r 0.5 and r 1.

describe("crossed_bores", "Two crossing bores in a cube; the edges where the bores meet blended, up to equal radii");

let rb    = param("rb", 5.5, #{ min: 2.0, max: 6.0, unit: "mm" });
let lean  = param("lean", 90.0, #{ min: 45.0, max: 90.0, unit: "deg" });
let r     = param("r", 1.0, #{ min: 0.1, max: 1.5, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let cube = box(frame([-10.0, -10.0, -10.0], [0.0, 0.0, 1.0]), 20.0, 20.0, 20.0);
let za = cylinder(frame([0.0, 0.0, -11.0], [0.0, 0.0, 1.0]), 6.0, 22.0);
// bore B through the origin along d: y at lean 90, tipped towards z as lean falls; 40 long,
// so it passes through the cube at every lean
let d = [0.0, sin_deg(lean), cos_deg(lean)];
let zb = cylinder(frame([0.0, -20.0 * d[1], -20.0 * d[2]], d), rb, 40.0);
let body = subtract(subtract(cube, za), zb);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, between(za, zb), r) } else { chamfer(body, between(za, zb), r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ rb: [4.0, 5.0, 5.5, 5.9, 6.0], r: [0.25, 0.5, 1.0], blend: ["round", "chamfer"] });
sweep("lean", #{ lean: [60.0, 75.0], rb: [5.0, 6.0], r: [0.5] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{ rb: 4.0, r: 1.0 });
gate(#{});
gate(#{ rb: 6.0, r: 0.5 });
gate(#{ rb: 6.0, r: 1.0 });
