// Written for solidcorex. Apache-2.0.
// A box standing out of the top of a sphere, united with it, and the whole junction loop
// (the edges between faces from the sphere and faces from the box) filleted.
//
// The point is the sphere's seam meeting a blend, which has caused bugs before. The sphere's
// poles lie on its frame's z axis and its seam is the meridian through its frame's x axis
// (+x here). Where the seam meets the junction loop is set by two parameters:
//   angle   the box's turn about the vertical axis, 0 to 359 degrees (anticlockwise seen from
//           above). At 0 the box is square to x and the seam crosses the middle of its +x face;
//           the seam runs exactly through a vertical corner edge at 360 - atan2(d, w) degrees,
//           and crosses the +x face 90% of the way from the middle to a corner at
//           360 - atan2(0.9 d, w) degrees (the test points `corner` and `face_near_corner`
//           write these out for the default sizes);
//   poles   `vertical`: the sphere's poles vertical, the top pole inside the box; `horizontal`:
//           poles on y, so the seam lies in the plane z = 0, below the junction loop at every
//           size allowed, and no pole is near the box (the test point `clear`).
// The named positions of the case are its test points (sphere_box_fillet.points, beside this file).
//
// The sphere is centred on the origin, radius 10. The box is centred on the vertical axis:
// `w` along its own x, `d` along its own y, its top `rise` above the sphere's top, its bottom
// `sink` below the lowest point of the junction (the sphere's height under the box's corners),
// so the bottom face lies wholly inside the sphere.
//
// `fillet_top` (PF5895) also rounds the box's four top edges, radius `top_fillet`, on the box
// alone before the union: the junction loop then meets the box's sides as before, and with the
// top rounds dipping below the sphere (`top_fillet` > `rise`) it crosses their cylinders too.

describe("sphere_box_fillet", "Box standing out of a sphere's top, united, junction loop filleted; the sphere's seam crossing the loop at chosen places");

let w      = param("w", 6.0, #{ min: 1.0, max: 18.0, unit: "mm" });
let d      = param("d", 4.0, #{ min: 1.0, max: 18.0, unit: "mm" });
let rise   = param("rise", 3.0, #{ min: 0.2, max: 8.0, unit: "mm" });
let sink   = param("sink", 1.0, #{ min: 0.2, max: 5.0, unit: "mm" });
let angle  = param("angle", 0.0, #{ min: 0.0, max: 359.0, unit: "deg" });
let poles  = choice("poles", "vertical", ["vertical", "horizontal"]);
let blend  = choice("blend", "round", ["none", "round"]);
let fillet = param("fillet", 1.0, #{ min: 0.1, max: 3.0, unit: "mm" });
let fillet_top = choice("fillet_top", "off", ["off", "on"]);
let top_fillet = param("top_fillet", 0.5, #{ min: 0.1, max: 3.0, unit: "mm" });

const R = 10.0;

// The box's corners must stay well inside the sphere's outline seen from above.
let hd = sqrt(w * w + d * d) / 2.0;
if hd > 0.95 * R {
    throw `the box's half-diagonal ${hd} reaches past 0.95 of the sphere's radius`;
}

// The turn of the box about the vertical axis, so that the seam (+x) meets the loop where
// `angle` says.
let turn = angle;

let s = if poles == "horizontal" {
    sphere(frame([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), R)
} else {
    sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), R)
};

let c = cos_deg(turn);
let sn = sin_deg(turn);
let bottom = sqrt(R * R - hd * hd) - sink;
let top = R + rise;
// The box's corner at its own (-w/2, -d/2), turned.
let ox = -0.5 * w * c + 0.5 * d * sn;
let oy = -0.5 * w * sn - 0.5 * d * c;
let b = box(frame([ox, oy, bottom], [0.0, 0.0, 1.0], [c, sn, 0.0]), w, d, top - bottom);
if fillet_top == "on" {
    // a round as wide as the box's narrower side would leave no flat top
    if 2.0 * top_fillet >= (if w < d { w } else { d }) {
        throw `the top fillet ${top_fillet} is half the box's narrower side or more`;
    }
    b = round(b, in_plane(b, [0.0, 0.0, top], [0.0, 0.0, 1.0]), top_fillet);
}

let body = union(s, b);
expect(body, #{ check: "clean" });
show(body);

if blend == "round" {
    let out = round(body, between(s, b), fillet);
    expect(out, #{ check: "clean" });
    show(out);
}

// Square and oblong boxes, barely out and well clear, the seam crossing the loop at several
// turns, the poles both ways.
sweep("grid", #{
    w: [2.0, 8.0, 14.0],
    d: [2.0, 8.0],
    rise: [0.5, 4.0],
    angle: [0.0, 30.0, 90.0],
    poles: ["vertical", "horizontal"],
    fillet: [0.5, 1.5],
});

// Oblong boxes nearly the sphere's width.
sweep("wide", #{
    w: [18.0],
    d: [1.0, 3.0],
    rise: [0.5, 4.0],
    angle: [0.0, 45.0, 90.0],
    poles: ["vertical", "horizontal"],
    fillet: [0.5],
});

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ angle: 329.03624346792645 });
gate(#{ angle: 326.30993247402023 });
gate(#{ poles: "horizontal" });
gate(#{ w: 4.0, d: 4.0, angle: 315.0, fillet: 0.5 });
gate(#{ fillet_top: "on" });
gate(#{ nurbs: "on" });
