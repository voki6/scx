// Written for solidcorex. Apache-2.0.
// A post (a cylinder of radius 10, height 20, on the z axis) cut across by a cylinder of
// radius `rc` along y whose axis passes through (off, *, 15); the cut's edges (between faces
// from the post and faces from the cut) are rounded or chamfered. The post's seam (the
// meridian through its frame's x axis) is turned `seam` degrees about z: at 0 it lies in the
// mirror plane y = 0 and ends on the cut's curved edge, which once split that edge's blend
// in two (PF5460).
//
// The cut reaches above the post's top, so the edges taken are the curve on the post's wall
// and the straight edge across its top, meeting at two corners.
// Expected: the volume does not depend on the seam, and scx's blend is split the same way at
// every seam (the pin as reference where it builds).

describe("post_cross_cut_seam", "A post cut across by a cylinder; the cut's edges blended, with the post's seam turned to every place along them");

let seam  = param("seam", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let rc    = param("rc", 10.0, #{ min: 6.0, max: 14.0, unit: "mm" });
let off   = param("off", 10.0, #{ min: 4.0, max: 14.0, unit: "mm" });
let r     = param("r", 2.0, #{ min: 0.25, max: 3.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let post = cylinder(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [cos_deg(seam), sin_deg(seam), 0.0]), 10.0, 20.0);
let cut  = cylinder(frame([off, -15.0, 15.0], [0.0, 1.0, 0.0]), rc, 30.0);
let body = subtract(post, cut);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, between(post, cut), r) } else { chamfer(body, between(post, cut), r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("seam", #{ seam: steps(0.0, 345.0, 24), r: [0.5, 2.0] });
sweep("shape", #{ rc: [8.0, 10.0, 12.0], off: [6.0, 10.0, 12.0], r: [1.0, 2.0], blend: ["round", "chamfer"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ seam: 90.0 });
gate(#{ seam: 180.0 });
gate(#{ blend: "chamfer", r: 1.0 });
