// Written for solidcorex. Apache-2.0.
// A cube of side 2a centred on the origin intersected with a sphere of radius R (a < R < a sqrt 3):
// each corner is cut off by a spherical triangle whose three arcs meet the cube's edges. The 24 arcs
// are blended; each blend ends where its arc meets a sharp cube edge (a blend ending on a convex edge
// it crosses: a coverage guard, row PF5977, from Brett's picks of 12-19). As R falls towards a sqrt 2
// the triangles grow until neighbouring corners touch.
// Expected: the pin as reference (scx and the pin agree to 1e-9 at R 15: round 0.5/1/2
// 7899.542408 / 7895.887372 / 7880.336833, chamfer 0.5/1 7885.028941 / 7838.932004, 38 faces).
// Chamfer 2 is refused by both kernels (scx names 1.18 mm as the largest that fits): an expected
// refusal, not a kernel row.

describe("box_sphere_cap", "Cube intersected with a sphere; the 24 corner arcs rounded or chamfered");

let R     = param("R", 15.0, #{ min: 14.2, max: 17.0, unit: "mm" });
let s     = param("s", 1.0, #{ min: 0.1, max: 2.5, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);
const A = 10.0;

let cube = box(frame([-A, -A, -A], [0.0, 0.0, 1.0]), 2.0 * A, 2.0 * A, 2.0 * A);
let ball = sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), R);
let body = intersect(cube, ball);
expect(body, #{ check: "clean", faces: 14 });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, between(cube, ball), s) } else { chamfer(body, between(cube, ball), s) };
    expect(out, #{ check: "clean", faces: 38 });
    show(out);
}

sweep("grid", #{ R: [14.5, 15.0, 16.5], s: [0.5, 1.0, 1.5, 2.0], blend: ["round", "chamfer"] });

gate(#{ blend: "none" });
gate(#{ });
gate(#{ blend: "chamfer" });
gate(#{ R: 14.5 });
gate(#{ blend: "chamfer", s: 2.0 });
