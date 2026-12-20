// Written for solidcorex. Apache-2.0.
// A sphere (radius 10) with a straight V-groove cut into its top: the groove is the wedge
// between two planes through the apex line (along y, at height zA), each leaning `half`
// degrees from vertical. The apex line leaves the sphere at y = +-sqrt(100 - zA^2): there the
// groove's two rims (where the walls meet the sphere) close in a tip, beside the end of the
// concave apex edge, so near the tips the groove is narrower than any chamfer: the corner a
// rim blend must close. This is PF5768's situation (a coil's groove rims chamfered) with
// planes for the coil's helicoidal walls: coverage, expected to build and to match the pin at
// every shape. Both rims (between the ball and the groove), or one (wall a's), are chamfered
// or rounded.

describe("groove_tip_in_sphere", "A V-groove in a sphere whose rims meet in tips; the rims chamfered or rounded");

let zA    = param("zA", 8.0, #{ min: 6.0, max: 9.5, unit: "mm" });
let half  = param("half", 45.0, #{ min: 5.0, max: 60.0, unit: "deg" });
let s     = param("s", 0.3, #{ min: 0.05, max: 1.5, unit: "mm" });
let rims  = choice("rims", "both", ["both", "one"]);
let blend = choice("blend", "chamfer", ["none", "chamfer", "round"]);

let ball = sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 10.0);
let c = cos_deg(half);
let sn = sin_deg(half);
// wall a: the half-space left of the plane through the apex leaning towards +x
let wa = box(frame([-40.0 * c, -15.0, zA + 40.0 * sn], [sn, 0.0, c], [c, 0.0, -sn]), 40.0, 30.0, 40.0);
// wall b: its mirror in x = 0
let wb = box(frame([0.0, -15.0, zA], [-sn, 0.0, c], [c, 0.0, sn]), 40.0, 30.0, 40.0);
let groove = intersect(wa, wb);
let body = subtract(ball, groove);
expect(body, #{ check: "clean", faces: 3 });
show(body);

if blend != "none" {
    let j = if rims == "both" { between(ball, groove) } else { between(ball, wa) };
    let out = if blend == "chamfer" { chamfer(body, j, s) } else { round(body, j, s) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ zA: [7.0, 8.0, 9.0], half: [10.0, 20.0, 30.0, 45.0], s: [0.1, 0.3, 1.0], blend: ["chamfer", "round"] });
sweep("one", #{ half: [10.0, 45.0], s: [0.3], rims: ["one"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ half: 10.0 });
gate(#{ blend: "round" });
gate(#{ rims: "one" });
