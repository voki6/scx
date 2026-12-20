// Written for solidcorex. Apache-2.0.
// A 20 mm wedge (the cube [0, 20]^3 below the plane z = y) with a spherical dimple (radius R,
// centre (10, 5, 15), above the slope) and a square notch (x 5..15, y 10..20, z up to 10)
// under the high side of the slope. The dimple breaks into the notch: the sphere meets the
// notch's walls. Those curves (between faces from the ball and faces from the notch) are
// rounded or chamfered.
//
// Expected: the pin as reference (r 1: 2809.601056 mm^3, 13 faces).

describe("wedge_dimple_notch", "A wedge with a spherical dimple breaking into a notch; the dimple/notch curves blended");

let R     = param("R", 10.0, #{ min: 8.0, max: 11.0, unit: "mm" });
let r     = param("r", 1.0, #{ min: 0.25, max: 2.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let cube  = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 20.0, 20.0, 20.0);
// the half-space y - z >= 0: a box whose z axis is the plane's normal, its bottom face on
// the plane z = y (its corner (-20, 20 sqrt 2, 20 sqrt 2) lies on it)
let h     = 20.0 * sqrt(2.0);
let n     = sqrt(0.5);
let half  = box(frame([-20.0, h, h], [0.0, n, -n], [1.0, 0.0, 0.0]), 60.0, 80.0, 60.0);
let ball  = sphere(frame([10.0, 5.0, 15.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), R);
let notch = box(frame([5.0, 10.0, -1.0], [0.0, 0.0, 1.0]), 10.0, 11.0, 11.0);
let body  = subtract(subtract(intersect(cube, half), ball), notch);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, between(ball, notch), r) } else { chamfer(body, between(ball, notch), r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ R: [9.0, 10.0, 10.5], r: [0.5, 1.0, 2.0], blend: ["round", "chamfer"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ r: 0.5 });
gate(#{ blend: "chamfer" });
