// Written for solidcorex. Apache-2.0.
// A plate (40 x 30, 10 thick, its top at z = 0) with walls 10 high standing on it, and a blind
// hole of radius `a`, 5 deep, about (20, 20 - a - gap). The hole's rim (the edges between
// faces from the plate and faces from the hole) is chamfered or rounded with size `s`.
//   walls  `back`: one wall on the plate's back (y 20..30), the rim touching its foot at
//          gap 0 (the plate's top narrows to a point there) or clearing it by `gap`;
//          `back+side`: also a wall on the +x side (x from 20 + a + side_gap to 40, the
//          plate's whole depth), so at gap 0 and side_gap 0 the hole sits in the corner
//          touching both walls' feet; `back+sides`: a wall on each side, the -x one from
//          x = 0 to 20 - a - side_gap.
//
// Expected (closed form, the IW2 rule): the blend as on a plate without the walls, cut off
// by each wall's face carried down through the plate. With the hole's centre at distance
// d_i = a + gap_i from wall i's foot, the blend at radius rho in [a, a + s] from the hole's
// axis is cut off over the arc where rho cos(theta - theta_i) > d_i, of angle
// 2 acos(d_i / rho) for rho > d_i. While the cut-off arcs do not overlap, the removed volume
// is the integral over rho in [a, a + s] of h(rho) rho (2 pi - sum_i 2 acos(d_i / rho)) d rho,
// h = a + s - rho (chamfer) or s - sqrt(s^2 - (a + s - rho)^2) (round). Two square walls'
// arcs overlap where rho exceeds the distance from the axis to their corner,
// sqrt(d_back^2 + d_side^2): no overlap while a + s <= that distance (a 5, both gaps 0:
// s <= 5 (sqrt 2 - 1) = 2.071); past it the overlapping arc is counted once.
// The tests (tests/picks.rs) assert these. The default (gap 1, s 0.5: the blend stops short
// of the wall) is one both kernels build; the pin refuses every point where the blend reaches
// a wall's foot (FaceClosesToPoint, TooLarge), the case's subject.

describe("hole_tangent_wall", "A hole's rim blended where it touches (or nearly touches) the feet of one, two or three walls");

let a        = param("a", 5.0, #{ min: 2.0, max: 8.0, unit: "mm" });
let gap      = param("gap", 1.0, #{ min: 0.0, max: 3.0, unit: "mm" });
let side_gap = param("side_gap", 0.0, #{ min: 0.0, max: 3.0, unit: "mm" });
let s        = param("s", 0.5, #{ min: 0.25, max: 4.5, unit: "mm" });
let walls    = choice("walls", "back", ["back", "back+side", "back+sides"]);
let blend    = choice("blend", "chamfer", ["none", "chamfer", "round"]);

let plate = box(frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0]), 40.0, 30.0, 10.0);
let wall  = box(frame([0.0, 20.0, 0.0], [0.0, 0.0, 1.0]), 40.0, 10.0, 10.0);
let solid = union(plate, wall);
// faces: the plate's top, bottom and the hole's wall, floor and blend, plus the outside
// (front, back, two ends, each walls' top joined in one) and each wall's inner face; then per
// corner (a side wall meeting the back wall) the pieces the corner cuts off:
//   the blend's corner piece: with both gaps 0 the cut-offs start at the rim itself (rho = a),
//   so the band between them is a face of its own;
//   the top's corner piece: where the band covers both gaps (s > gap, s > side_gap) the top
//   in the corner is cut off from the rest, and it survives while the band stops short of
//   the corner (a + s < hypot(a + gap, a + side_gap)).
let faces = 11;
let corners = 0;
if walls != "back" {
    let x0 = 20.0 + a + side_gap;
    solid = union(solid, box(frame([x0, 0.0, 0.0], [0.0, 0.0, 1.0]), 40.0 - x0, 30.0, 10.0));
    faces += 1;
    corners = 1;
}
if walls == "back+sides" {
    solid = union(solid, box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 20.0 - a - side_gap, 30.0, 10.0));
    faces += 1;
    corners = 2;
}
if gap == 0.0 && side_gap == 0.0 {
    faces += corners;
}
if s > gap && s > side_gap && a + s < hypot(a + gap, a + side_gap) {
    faces += corners;
}
let hole  = cylinder(frame([20.0, 20.0 - a - gap, -5.0], [0.0, 0.0, 1.0]), a, 5.0);
let body  = subtract(solid, hole);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "chamfer" { chamfer(body, between(plate, hole), s) } else { round(body, between(plate, hole), s) };
    expect(out, #{ check: "clean", faces: faces });
    show(out);
}

sweep("grid", #{ s: [1.0, 2.0, 4.0], gap: [0.0, 0.1, 1.0, 2.5], blend: ["chamfer", "round"] });
sweep("radius", #{ a: [3.0, 8.0], s: [1.0, 2.5], gap: [0.0] });
sweep("corner", #{ walls: ["back+side", "back+sides"], gap: [0.0, 0.5], s: [1.0, 2.0, 3.0, 4.0], side_gap: [0.0, 0.5, 2.0], blend: ["chamfer", "round"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ gap: 0.0, s: 2.0, blend: "none" });
gate(#{});
gate(#{ gap: 0.0, s: 1.0 });
gate(#{ gap: 0.0, s: 2.0 });
gate(#{ gap: 0.0, s: 2.0, blend: "round" });
gate(#{ gap: 0.0, s: 4.0 });
gate(#{ gap: 1.0, s: 3.0 });
gate(#{ walls: "back+side", gap: 0.0, s: 2.0 });
gate(#{ walls: "back+side", gap: 0.0, s: 4.0 });
gate(#{ walls: "back+side", gap: 0.0, side_gap: 1.0, s: 3.0 });
gate(#{ walls: "back+side", gap: 0.5, side_gap: 0.5, s: 1.0 });
gate(#{ walls: "back+sides", gap: 1.0, side_gap: 0.5, s: 2.5, blend: "round" });
gate(#{ walls: "back+sides", gap: 0.0, s: 2.0 });
gate(#{ walls: "back+sides", gap: 0.0, s: 2.0, blend: "round" });
