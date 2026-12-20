# Solidcore bugs

This is the only catalogue of the bugs we have found in solidcore ("the pin"), and of the places where scx answers differently on purpose.

- A test, count file or research section may name a bug, and says what its own check needs. The description lives here.
- Slower-than-solidcore finds are in [13-slower-than-solidcore.md](13-slower-than-solidcore.md). Bugs in other software are in [10-bugs-in-other-software.md](10-bugs-in-other-software.md).
- "Current pin" is solidcore at commit `08ddd4cd09`. "Earlier pin" means the fault was seen at an older commit and has not been run again at the current one. Where the current source was read and still has the faulty code, the entry says so.

## How to use it

- Each entry has a slug, which never changes. Refer to one from code or a document as `bug:` followed by the slug.
- To add an entry, give it a new slug under the area it belongs to, and add its line to the index. Fill in every field. An entry needs a truth that does not come from solidcore or scx: a closed form, an independent calculation, or exact arithmetic. Without one it goes under [Suspected](#suspected).
- If the fault is fixed at a later pin, move the entry to [Fixed in solidcore](#fixed-in-solidcore) and drop its references.
- `cargo xtask solidcore-bugs` lists slugs used without an entry, and entries nothing refers to. It is run by hand and is not part of any gate.
- A refusal by solidcore is not a bug unless the input is one it claims to take.
- The pin's answer is the pin as SolidCraft runs it: every `UpstreamFixes` flag on (`UpstreamFixes::all()`, as SolidCraft's smlib backend sets it for its own kernels and for solidcore-ops' session). solidcore's own default is every flag off, which is upstream behaviour, not what users get. A probe that calls `solidcore_ops` without `session::set_fixes`, or makes a `Kernel` without `k.fixes = UpstreamFixes::all()`, records that default; quote such an answer only on purpose and say "fixes off" beside it (PF5804).

## Index

**Wrong solids**

- [`rod-sliver-over-top-dropped`](#rod-sliver-over-top-dropped): a rod rising through a block's top at a small slope, ending a hair over it, is dropped from the union: the result is the block.
- [`ball-on-torus-sliver-subtract-empty`](#ball-on-torus-sliver-subtract-empty): a ball standing a hair out of a torus's tube, less the torus, gives no body, though the ball's protrusion is a sliver thicker than the resolution.
- [`cone-rod-touch-cut-drops-the-cone`](#cone-rod-touch-cut-drops-the-cone): a cone united with a rod lying on its ruling, cut square to the cone's axis, loses the cone's frustum and keeps only the rod's piece.
- [`hole-round-beside-sphere-or-cone-seam-invalid`](#hole-round-beside-sphere-or-cone-seam-invalid): a round on a hole's opening through a ball or a cone pin, with the seam turned near the opening, fails solidcore's own check or is refused, though the same part with the seam elsewhere rounds.
- [`drafted-cylinder-loses-radial-hole`](#drafted-cylinder-loses-radial-hole): drafting a drilled, rounded cylinder silently removes the hole.
- [`drafted-notch-split-low-volume`](#drafted-notch-split-low-volume): a drafted extrusion whose notch splits the section in two is too small.
- [`capsule-shell-bridges-split-dome`](#capsule-shell-bridges-split-dome): shelling a capsule whose dome is two faces fills the dome's wall with a flat bridge.
- [`symmetric-thicken-past-a-bend-loses-the-bend`](#symmetric-thicken-past-a-bend-loses-the-bend): a bent sheet thickened symmetrically, its axis's side past the bend's radius, loses the bend's outer round when the thickness is given along the sheet's normal; given against it, the solid is right.
- [`chord-round-low-volume`](#chord-round-low-volume): a chord-width round between two pipes is a little too small.
- [`round-fit-inside-rolling-ball`](#round-fit-inside-rolling-ball): a round between a cylinder and a sphere is fitted up to 3.7e-5 inside the rolling-ball surface, so the body is a little too small.
- [`rim-rounds-corner-joined-low`](#rim-rounds-corner-joined-low): rounds of a chamfer's inner rim that overlap past a nearly flat rib are joined in one section at each corner, so the body is 3.9e-4 too small.
- [`equal-radius-round-end-groin`](#equal-radius-round-end-groin): a round run on into a round of its own radius meets it in a sharp groin, not the corner ball.
- [`lone-bend-near-axis-refused-or-short`](#lone-bend-near-axis-refused-or-short): a section within about 1.5e-5 of a lone bend's axis is refused, and a tip past the axis wider than the zone is built up to 1.1e-4 short.
- [`sector-sweep-depends-on-start`](#sector-sweep-depends-on-start): a bar swept round a 296 to 302 degree sector, the path started in the middle of its arc, builds about 2 short; started at a corner it is refused.
- [`constant-law-corner-coons-patch`](#constant-law-corner-coons-patch): three rounds by constant radius laws at a block's corner meet in a Coons patch, not the corner ball.
- [`variable-law-corner-stretched-law`](#variable-law-corner-stretched-law): three variable radius laws at a block's corner are held at their vertex values and stretched over the trimmed rounds, so each round misses its asked law.
- [`thin-step-shell-cavity-too-big`](#thin-step-shell-cavity-too-big): a shell over a step thinner than about 2e-5 gets a cavity that is too big.
- [`shell-rib-at-its-width-relate-conflict`](#shell-rib-at-its-width-relate-conflict): a chamfered rib shelled open at a side by exactly its width fails in the Boolean, though thinner and thicker walls build.
- [`shell-of-hollow-body-fills-its-void`](#shell-of-hollow-body-fills-its-void): shelling a body that already has a void outward fills the void in (inward fixed by #32578).
- [`slot-loft-shell-tangent-corner-ends-refused`](#slot-loft-shell-tangent-corner-ends-refused): a slot lofted to a circle and shelled open at its bottom is built by solidcore with the right corners; scx refuses it by name, where it used to build the cavity's corners off the truth.
- [`distance-angle-chamfer-foot-on-tangent-plane`](#distance-angle-chamfer-foot-on-tangent-plane): a distance-and-angle chamfer beside a curved face ends on the face's tangent plane, not on the face.
- [`chamfer-section-straight-fallback`](#chamfer-section-straight-fallback): where no chamfer of the asked sizes fits the faces' curves, the pin builds one measured on the straight section instead (scx carries it, row `PF3040`).
- [`chamfer-across-g1-seam-creased`](#chamfer-across-g1-seam-creased): an equal chamfer round a hole rim that crosses G1 seams of its wall where the curvature jumps is built as pieces that crease, though the rim is smooth.
- [`chamfer-section-chord-setback`](#chamfer-section-chord-setback): an equal chamfer between faces whose sections are circles stands its feet the straight distance from the edge, not the distance along each face (differs on purpose, ruling D59).
- [`chamfer-held-at-feet-short-on-a-round`](#chamfer-held-at-feet-short-on-a-round): an equal chamfer on a closed rim that crosses onto a round is built much smaller than asked on the round.
- [`turned-over-chamfers-at-a-seam-built-together`](#turned-over-chamfers-at-a-seam-built-together): a slot's rim and a post's foot chamfered together come out too big where the post's seam meets them.
- [`chamfer-wedge-at-link-middle`](#chamfer-wedge-at-link-middle): a chamfer along a curved rim changes with where the face's seam splits the rim, and with how the rim's curve is parametrised.
- [`blend-end-wall-by-order-round-the-vertex`](#blend-end-wall-by-order-round-the-vertex): where a blend ends at two walls, the answer depends on the order of the edges round the vertex, so a body and its mirror image differ.
- [`round-end-past-step-gains-volume`](#round-end-past-step-gains-volume): a round ending on a notched step comes out bigger than the body it rounds.
- [`blend-end-through-a-hollow-crosses-itself`](#blend-end-through-a-hollow-crosses-itself): a chamfer that ends across a closed hollow leaves the hollow whole, so the body crosses itself.
- [`blend-split-spoke-caps-by-body-history`](#blend-split-spoke-caps-by-body-history): two rounds ending apart at an opening's corner get other faces, or a refusal, when the same body was read back from its record.
- [`blend-separate-ends-turned-fit-short`](#blend-separate-ends-turned-fit-short): two foot blends ending apart at an opening's corner fit a little short of the rim once the body is turned off the world axes.
- [`part-island-under-removed-lump-placed-outside`](#part-island-under-removed-lump-placed-outside): the part of a body that leaves out a lump puts a lump nested inside it in the outside.
- [`torus-block-boolean-volume`](#torus-block-boolean-volume): a box met with, or less, a large torus whose tube crosses it gives a body of the wrong volume.
- [`near-tangent-boolean-wrong-solid`](#near-tangent-boolean-wrong-solid): booleans of bodies that almost touch give a wrong volume or area.
- [`near-parallel-boxes-union-and-intersection-swapped`](#near-parallel-boxes-union-and-intersection-swapped): two boxes a few microradians apart get a union smaller than either and an intersection bigger than either.
- [`crossed-cylinders-near-miss-seam-check-fails`](#crossed-cylinders-near-miss-seam-check-fails): two equal cylinders whose axes cross 1.2e-5 apart give an intersection and differences that fail solidcore's own check.
- [`thin-lens-intersection-empty`](#thin-lens-intersection-empty): the intersection of two balls that barely overlap comes back empty.
- [`near-touch-union-two-lumps`](#near-touch-union-two-lumps): the union of two balls that barely overlap comes back as two separate balls.
- [`hair-apart-balls-whole-ball`](#hair-apart-balls-whole-ball): two balls whose centres are a hair past the resolution apart come back as one whole ball, or refused, or invalid.
- [`step-operator-axis1-without-axis2`](#step-operator-axis1-without-axis2): a STEP transformation operator with `axis1` along +Y and no `axis2` is indeterminate in the standard; scx takes the pin's `axis3` x `axis1` so the item is placed.
- [`shelf-gap-merged-past-tolerance`](#shelf-gap-merged-past-tolerance): a union closes a gap, or drops a step's riser, up to 2e-5, twice the coincidence tolerance.
- [`round-just-past-a-split-leaves-gaps`](#round-just-past-a-split-leaves-gaps): a round whose contact is just past a split of its cylinder gives a body that fails solidcore's own check.
- [`grazing-drill-first-invalid`](#grazing-drill-first-invalid): a drill that grazes a rim gives an invalid body when it is the first operand.
- [`turned-step-union-invalid`](#turned-step-union-invalid): a union with a step of 2e-5 in a turned frame gives an invalid body.
- [`wall-chamfer-hair-gap-invalid`](#wall-chamfer-hair-gap-invalid): a chamfer that leaves a 3e-5 gap to the next wall gives an invalid body.
- [`as-wide-rim-chamfer-just-past-edge-invalid`](#as-wide-rim-chamfer-just-past-edge-invalid): a chamfer on a sloped basin's rim, 5e-5 wider than the rim, gives an invalid body.
- [`round-over-a-crease-gets-a-sliver-face`](#round-over-a-crease-gets-a-sliver-face): a round that ends across the crease of two others gets an extra two-edged face, and the body is invalid.
- [`boss-on-chamfered-corner-dropped`](#boss-on-chamfered-corner-dropped): chamfering a corner that a boss stands on removes the boss without a word.
- [`pocket-corner-on-chamfer-line-non-manifold`](#pocket-corner-on-chamfer-line-non-manifold): a chamfer whose face reaches a pocket's corner gives a body that touches itself along an edge.
- [`body-minus-itself-is-invalid-empty`](#body-minus-itself-is-invalid-empty): subtracting a body from itself gives a body solidcore's own check rejects.
- [`point-in-solid-wrong-near-boundary`](#point-in-solid-wrong-near-boundary): points clearly outside a solid, but close to it, are called inside.
- [`loft-sheet-crosses-itself`](#loft-sheet-crosses-itself): a lofted sheet whose sections run against each other is built as a face that crosses itself.
- [`slid-edge-self-crossing-unchecked`](#slid-edge-self-crossing-unchecked): an edge slid along a direction it crosses itself along is built as a sheet that crosses itself.
- [`curved-face-slid-both-ways-unchecked`](#curved-face-slid-both-ways-unchecked): a curved face slid so that it crosses itself both ways is built as an invalid body, or refused where a rim's tangent runs along the slide.
- [`turned-side-wall-left-unswept`](#turned-side-wall-left-unswept): a box's side wall turned one way about an axis off its plane is built with the box's own volume and fails solidcore's own check.
- [`loft-crosses-its-own-end`](#loft-crosses-its-own-end): a loft whose second section is far to the side and close above the first comes out with its walls through its own end face (fixed in pin 22ba5d37ce for three sections, not four).
- [`loft-shape-depends-on-place`](#loft-shape-depends-on-place): a loft through a circle and squares has another shape when it is moved.
- [`crease-read-at-three-parameters`](#crease-read-at-three-parameters): a lofted sheet with a 20 degree crease is made one face, because the crease is looked for at three points.
- [`loft-connector-no-edge-on-soft-column`](#loft-connector-no-edge-on-soft-column): a loft connector between two points of smooth sections gives no edge if the loft already pairs them.
- [`loft-leave-creases-circles`](#loft-leave-creases-circles): an end angle or strength on a loft through circles creases its walls inside one face.
- [`loft-wall-of-no-area-on-a-shared-side`](#loft-wall-of-no-area-on-a-shared-side): a loft between sections that share a side, or part of one, fails outright or builds a face of no area that its own check fails.
- [`edge-sweep-overlaps-its-own-face`](#edge-sweep-overlaps-its-own-face): an edge turned in place over its own face gives a body with two faces lying on each other.
- [`ring-joined-on-its-seam-refused`](#ring-joined-on-its-seam-refused): a whole ring joined to an extrusion of its own profile circle, the extrusion's start rim on the ring's seam, is refused with an internal status.
- [`creased-bar-turned-refused`](#creased-bar-turned-refused): a drafted (creased) bar turned 280 degrees about an axis beside it is refused with an internal status, though the pin's swept volume takes any body bounded by planes turned short of a whole turn.
- [`kept-hole-in-rim-band-loses-void`](#kept-hole-in-rim-band-loses-void): a hole kept in a rim round's band is built with the volume of the round without the hole.
- [`concave-band-boss-lost`](#concave-band-boss-lost): a boss standing in a concave round's band, taller than the round's fill, is lost.
- [`foot-round-over-drilled-strip-refused`](#foot-round-over-drilled-strip-refused): a concave round rolling over a drilled strip onto the next round is refused (TrimLeaks) though the part builds to a closed form.
- [`law-corner-at-seam-zone-lost`](#law-corner-at-seam-zone-lost): a rolling-ball law round whose law corner falls on a closed edge's seam loses the corner ball's zone there (5 faces where the union of balls has 6).
- [`concave-fill-hole-filled`](#concave-fill-hole-filled): a hole under a concave round's fill is filled in.
- [`kept-boss-below-support-plane-lost`](#kept-boss-below-support-plane-lost): a boss in a round's band that reaches below the plane it stands on is lost: the round is built as if it were not there.
- [`law-round-on-closed-rim-invalid`](#law-round-on-closed-rim-invalid): a varying radius law round on a cylinder's closed rim gives a body that fails solidcore's own check and is far too small.
- [`fillet1019-feature-body-volume-low`](#fillet1019-feature-body-volume-low): the feature body of `fillet1019`'s three rounds (and of its top round alone) is 4.1e-7 (1.4e-6) too small, though the base matches.
- [`sheet-sweep-mitre-past-line-end`](#sheet-sweep-mitre-past-line-end): an open sheet sweep whose corner's mitre plane passes the far end of the next line inside the section gives an unsewn sheet, though its walls turn inside out there.
- [`pinched-profile-turned-loses-its-holes`](#pinched-profile-turned-loses-its-holes): a revolve of a profile whose loops touch at a point passes its check but leaves the holes out; its translate sweep along an arc fills them.
- [`lobe-profile-extruded-inside-out`](#lobe-profile-extruded-inside-out): a square drawn as one loop with a disc touching its corner from outside extrudes to a body that passes its check with the disc's volume taken away, negative.
- [`pin-merges-resolvable-lens`](#pin-merges-resolvable-lens): a round whose rail crosses the edge it runs beside merges the two edges from their shared vertex to the crossing, losing the thin face between them, though it is wider than the coincidence.
- [`chamfer-notch-past-narrow-end-face`](#chamfer-notch-past-narrow-end-face): a chamfer wider than the small corner cut it ends on is capped on that cut's plane carried on, which notches the boss beyond the cut.
- [`pocket-under-a-hair-of-top-torn-or-dropped`](#pocket-under-a-hair-of-top-torn-or-dropped): a pocket whose tool's top edge lies a hair under the plate's top is returned as a body that is neither a manifold nor touching solids, or the pocket is dropped whole.
- [`oblique-sweep-runs-into-its-return`](#oblique-sweep-runs-into-its-return): a disc swept leaning along a path that comes back behind its start is built and passes the check, though its start runs into the returning tube.
- [`oblique-skin-rounds-joint-crease`](#oblique-skin-rounds-joint-crease): a disc swept leaning along a free-form path whose curvature jumps at a joint comes out a little too small or too big: the skin rounds off the crease the walls have there.
- [`offset-in-past-profile-no-effect`](#offset-in-past-profile-no-effect): a revolved parabola's wall offset inward, where the offset wall must run on past the profile's ends to meet its neighbours, is answered as having no effect and the body is left as it was.
- [`coons-spline-fold-missed-by-grid`](#coons-spline-fold-missed-by-grid): a control-net edit of a shallow dart-shaped plane face builds a folded face; raising its reflex corner gives a negative volume.
- [`sheet-sweep-drops-leg-along-path`](#sheet-sweep-drops-leg-along-path): an L-shaped chain swept along a straight spline, in a plane a hair off holding the path, comes back as the band of one leg: the other leg, along the path, is dropped with no error.
- [`d-bar-on-bend-axis-short`](#d-bar-on-bend-axis-short): a bar whose inner edge lies on the axis of the D's half turn is refused, or built about 3 short of the swept set.
- [`tilted-touch-cut-fails-check`](#tilted-touch-cut-fails-check): a hole tilted a ten-millionth of a radian into a block's side, where untilted it would touch the side along a line, cuts the block into a body that fails solidcore's own check.
- [`strip-corner-intersect-wrong-volume`](#strip-corner-intersect-wrong-volume): a box intersected with a triangular prism, the box's side a strip 1.5e-5 to 1.8e-5 wide, gives a body 10% too big.
- [`pins-beside-block-union-turned-frame-wrong`](#pins-beside-block-union-turned-frame-wrong): two touching pins, a block 5e-6 beside one of them and the block they stand in, united, give a negative volume, a refusal or a volume 2.5e-3 off when the scene is turned in space, and fail solidcore's own check unturned.
- [`offset-ball-and-landing-tread-drops-bar`](#offset-ball-and-landing-tread-drops-bar): offsetting a ball and a step's tread raised to just under its top, in one body, gives the ball alone: the bar is gone.
- [`dipping-corner-wedge-intersect-empty`](#dipping-corner-wedge-intersect-empty): a cube corner dipping 1.01e-5 under a block's top by a nearly flat edge gives an empty intersection, though the wedge is 1.01e-5 deep at the corner.
- [`dipping-corner-union-status-1001`](#dipping-corner-union-status-1001): the same dipping corner, flat 1e-6, united block-first fails with Status(1001).
- [`sector-mitred-bar-round-short`](#sector-mitred-bar-round-short): a bar swept round a sector of 285 to 296 degrees, mitred at its arc's corners, comes out short with no warning; from 298 degrees the pin errors.
- [`bands-past-the-other-edge-read-clear`](#bands-past-the-other-edge-read-clear): rounds of a slot's floor or a post's uprights past the face they share are refused naming no size, or a size that is refused too.
- [`pole-touch-union-drops-a-ball`](#pole-touch-union-drops-a-ball): two equal balls overlapping by a few resolutions, one touching just off the other's pole, unite to one ball in one order, with a clean check.
- [`window-round-corners-grown-by-radius-refused`](#window-round-corners-grown-by-radius-refused): a through window's round corners grown by exactly their radius are refused (Status 1001); the grown body has a closed form.
- [`rail-passing-rail-balloons-the-loft`](#rail-passing-rail-balloons-the-loft): a closed loft on two rails, one rail's shorter way round the sections passing the other's place, balloons to 27 times the sections' size.

**Wrong intersections, projections and sections**

- [`curve-on-surface-false-overlap`](#curve-on-surface-false-overlap): a line that crosses or just misses a curved surface is reported as lying on it.
- [`spindle-torus-closest-point-local-minimum`](#spindle-torus-closest-point-local-minimum): the closest point on a self-crossing torus can be on the wrong part of it.
- [`near-tangent-line-cone-crossing-error`](#near-tangent-line-cone-crossing-error): a line that crosses a cone twice, very close together, is reported as an error.
- [`oblique-section-drops-to-constant-height`](#oblique-section-drops-to-constant-height): an oblique section of a cylinder can be projected onto it as a flat circle.
- [`plane-cone-touch-off-the-cone`](#plane-cone-touch-off-the-cone): a plane section near a cone's apex reports a touch point that is not on the cone.
- [`coaxial-surfaces-misclassified`](#coaxial-surfaces-misclassified): coaxial surfaces that touch are called crossing, or coincident where they only overlap.
- [`boundary-range-ratio-drops-shared-edge`](#boundary-range-ratio-drops-shared-edge): a side two NURBS patches share exactly is dropped from their intersection, leaving one touch point.
- [`flat-contact-misread`](#flat-contact-misread): a NURBS patch touching a plane to fourth order is answered with nothing, or a line of such contact with two touch points.
- [`odd-order-crossing-line-off-and-doubled`](#odd-order-crossing-line-off-and-doubled): a wall crossing a cylinder along a line where their normals are parallel is placed up to 7e-5 off the line, and in one operand order traced twice.
- [`rim-graze-point-dropped`](#rim-graze-point-dropped): a plane face whose side just touches a sphere's equator gets no intersection, though the faces meet at that one point.
- [`antiparallel-planes-called-coincident`](#antiparallel-planes-called-coincident): two parallel planes facing opposite ways are called the same plane, however far apart.
- [`best-fit-plane-ignores-points-below`](#best-fit-plane-ignores-points-below): a set of points bent below its plane passes as planar.
- [`profile-crossing-missed-when-nearly-parallel`](#profile-crossing-missed-when-nearly-parallel): two profile lines crossing at a very small angle are treated as parallel.
- [`self-crossing-loop-given-a-turn`](#self-crossing-loop-given-a-turn): a loop that crosses itself is read as a simple counter-clockwise one.
- [`flush-contact-without-overlap`](#flush-contact-without-overlap): two faces in one plane count as in contact even where they do not overlap.
- [`ray-along-box-never-leaves`](#ray-along-box-never-leaves): a line running along a box but outside it is said never to leave it.
- [`crossing-of-a-large-box-lost`](#crossing-of-a-large-box-lost): a line through a single point of a large box is said to miss it.
- [`plane-saddle-node-extra-curves`](#plane-saddle-node-extra-curves): a plane through a NURBS saddle's node answers six curves, one of them 0.37 off both surfaces, with or without a knot line through the node.

**Hidden lines**

- [`hidden-line-sliver-missed`](#hidden-line-sliver-missed): a short visible or hidden stretch of a curved edge is missed.
- [`edge-on-arc-line-short`](#edge-on-arc-line-short): an arc seen edge-on in a projected outline is drawn as a line that stops short of the arc's reach.

**Files in and out**

- [`step-units-guessed`](#step-units-guessed): a STEP file with missing, conflicting or odd units is read at the wrong size without a word.
- [`step-offset-past-curvature`](#step-offset-past-curvature): a STEP offset surface that passes its basis's centre of curvature, and so folds, is read as a surface.
- [`sphere-seam-loop-read-as-slit`](#sphere-seam-loop-read-as-slit): a ball less a cap, its sphere face's seam written pole to pole as a loop of its own beside the cap's hole, is read as the cap.
- [`part21-grammar-accepted-or-garbled`](#part21-grammar-accepted-or-garbled): the STEP text reader accepts text the grammar forbids, and garbles some it allows.
- [`iges-surface-altered-on-read`](#iges-surface-altered-on-read): reading an IGES spline surface can change its shape.
- [`iges-empty-header-string-0h`](#iges-empty-header-string-0h): the IGES writer writes an empty author or organization as `0H`, which is not an IGES string.
- [`faceted-import-short-vectors`](#faceted-import-short-vectors): small parts in a faceted import get wrong sweeps, arcs and half spaces.
- [`record-round-trip-drifts`](#record-round-trip-drifts): saving and reading a body again and again keeps changing the record.
- [`inside-out-void-shells-counted-as-material`](#inside-out-void-shells-counted-as-material): a record whose void shells are turned inside out has its voids counted as material.

**Meshes**

- [`display-mesh-folds`](#display-mesh-folds): the display mesh of a rounded tube under a flange folds back on itself 2835 times.
- [`mesh-fold-keeps-overlapping-faces`](#mesh-fold-keeps-overlapping-faces): a mesh folded back in one plane converts to a body with two faces lying on each other.
- [`dimple-near-pole-mesh-fold`](#dimple-near-pole-mesh-fold): a ball dimpled a hair from its cutter's pole meshes with a triangle folded over at the pole, or not at all.
- [`grid-thinned-chord-not-held`](#grid-thinned-chord-not-held): a face whose lattice passes 150 000 points is thinned to that and meshed, with the chord no longer held.
- [`loft-display-mesh-misses-chord-and-angle`](#loft-display-mesh-misses-chord-and-angle): a fuselage loft meshed at chord 0.1 has triangles up to 0.109 off the face, and the display angle of 20 deg is missed by a triangle whose corner normals turn 84 deg.
- [`ball-strip-meshed-onto-box-corner`](#ball-strip-meshed-onto-box-corner): a ball nicked by a box's corner edge meshes the ball's thin strip over the edge as the edge itself, so one segment is a side of four triangles.
- [`flat-fill-hidden-centre-near-duplicate`](#flat-fill-hidden-centre-near-duplicate): the flat fill of a planar face adds a skinny triangle's circumcentre across a segment from the triangle, and two such triangles on one circle each add it, two points 3e-13 apart.

**Curves and surfaces**

- [`blend-extended-growth-over-interior-knots`](#blend-extended-growth-over-interior-knots): a blend continued past a foot claims a bound that the continued net breaks when the net has a knot inside its section.
- [`spline-tangent-backwards-at-cusp`](#spline-tangent-backwards-at-cusp): a spline's tangent at a cusp points backwards or is zero.
- [`spline-degree-raise-unstable`](#spline-degree-raise-unstable): raising the degree of a spline with clustered knots gives a very different curve.
- [`spline-split-across-a-break`](#spline-split-across-a-break): a knot inserted into, or a split of, a spline with a break runs across the break.
- [`spline-span-off-by-a-piece`](#spline-span-off-by-a-piece): a parameter within 1e-12 of a knot can be given the wrong piece of a spline.
- [`spline-surface-accepts-nonsense`](#spline-surface-accepts-nonsense): a spline surface can be built from NaN weights, NaN knots or infinite points.
- [`curve-built-from-no-direction`](#curve-built-from-no-direction): lines, circles and ellipses are built from sizes and directions that define none.
- [`perspective-derivatives-wrong`](#perspective-derivatives-wrong): derivatives of a curve under a perspective map are wrong.
- [`surface-jet-one-sided-at-seam`](#surface-jet-one-sided-at-seam): a surface's derivatives on its seam are those of the wrong side.
- [`degenerate-row-test-depends-on-position`](#degenerate-row-test-depends-on-position): whether a spline surface has a collapsed edge depends on where it is.
- [`planar-region-accepts-crossing-loops`](#planar-region-accepts-crossing-loops): a planar region can be built from loops that bound no region.
- [`loft-pairing-band-misses-walk-end`](#loft-pairing-band-misses-walk-end): a loft finds no way to pair two outlines that can be paired.
- [`thicken-refuses-far-side-of-creased-cut`](#thicken-refuses-far-side-of-creased-cut): a sheet ending at one side of a creased seam is refused, though its mirror image is thickened.
- [`rim-refused-where-seam-is-at-its-cusp`](#rim-refused-where-seam-is-at-its-cusp): a slot's rim is refused where the post's seam is at its end, though its mirror image is blended.
- [`round-refused-just-past-a-crease`](#round-refused-just-past-a-crease): a round is refused at radii from 0.41745 to 0.4175, and built just below and just above.
- [`spine-skin-derivative-per-spine-parameter`](#spine-skin-derivative-per-spine-parameter): a skin along a spine changes shape when only the spine is reparametrised.
- [`deform-kept-tangent-turns-end-over`](#deform-kept-tangent-turns-end-over): moving a spline's end while asking for the tangent it already has turns the end over.
- [`deform-rational-end-tangent-weighted`](#deform-rational-end-tangent-weighted): moving a rational spline's end with a tangent asked gives another tangent.
- [`spline-corner-side`](#spline-corner-side): the closest point of a control spline at a corner gets its side from whichever span was searched first.
- [`check-folds-from-closed-net`](#check-folds-from-closed-net): the surface check calls a closed spline surface folded wherever its control net turns back, though the surface does not.
- [`curve-check-end-pair-reads-start-pair`](#curve-check-end-pair-reads-start-pair): the curve check's test for coincident last control points reads the first pair, so it never fails on its own.
- [`straight-seam-zero-speed-radius`](#straight-seam-zero-speed-radius): the curve check fails a straight line on its radius at a stopped tangent end, though a line has no curvature.
- [`line-bezier-box-from-its-ends`](#line-bezier-box-from-its-ends): the box of one straight Bezier span is the box of its ends, though a quartic or higher span can run past them.
- [`fill-point-foot-on-first-grid-patch`](#fill-point-foot-on-first-grid-patch): the general fill measures and holds a point at the foot on the patch nearest on a coarse grid, not at the point's nearest foot, so it reports a miss of 0.12 where its fill passes within 2.1e-6 and refines for nothing.
- [`g2-setback-fill-hooks`](#g2-setback-fill-hooks): a curvature-continuous setback fill's boundary on a face crosses its rounds' rail lines toward the rounded edge and turns back (a hook), 0.22 r at the default setback.
- [`g2-fill-bulges-past-planes`](#g2-fill-bulges-past-planes): a G2 corner patch on a convex box corner, set back 11 to 15 at r 5, reaches up to 1.3e-3 past the box's planes inside its trim.
- [`loft-share-creases-simple-knots`](#loft-share-creases-simple-knots): a loft through smooth spline sections whose knots nearly agree moves them to a shared mean, leaving triple knots where the skin creases between the sections.
- [`end-tangent-at-interior-knot`](#end-tangent-at-interior-knot): an edge that is one span of a polyline curve reads its neighbour span's tangent at one end, so a round on it is taken to run on tangentially at a sharp corner and is refused as `ContinuesInto`.

**Solver, boxes and queries**

- [`global-solver-reads-wrong-objects`](#global-solver-reads-wrong-objects): the global solver's maximum, ray and parameter answers are wrong for some set-ups.
- [`point-before-voxel-grid-goes-to-last-cell`](#point-before-voxel-grid-goes-to-last-cell): a point just before a voxel grid is put in its last cell, not its first.
- [`distance-to-skew-box-assumes-square`](#distance-to-skew-box-assumes-square): the distance from a point to a skewed box is wrong.
- [`axis-of-two-close-boxes-lost`](#axis-of-two-close-boxes-lost): the axis between two nearby boxes is always +z when they are close.
- [`perspective-box-called-disjoint`](#perspective-box-called-disjoint): a box seen in perspective is said to be off-screen when it is not.
- [`point-outside-box-called-inside`](#point-outside-box-called-inside): a 2-D box's inversion accepts a point its containment test refuses, where the tolerance is as large as the coordinates.
- [`box-sentinels-lose-far-coordinates`](#box-sentinels-lose-far-coordinates): boxes and domains beyond a built-in "large number" are wrong.
- [`fin-top-round-refused-between-sizes-it-builds`](#fin-top-round-refused-between-sizes-it-builds): a fin top's round on a tube is refused as too large at 0.93, naming 0.8577 as the largest that fits, though 0.9 and 0.95 build to the closed form.
- [`band-cut-foreign-sections`](#band-cut-foreign-sections): the check that a blend would cut the part in pieces refuses a chamfer from ball sections far off its edge, on its faces' extensions.
- [`vertex-box-band`](#vertex-box-band): a point is taken to be on a vertex when it is within the tolerance along each axis, so up to √3 times the tolerance away.

**Low-level numbers**

- [`unit-of-extreme-vector`](#unit-of-extreme-vector): the unit vector of a very long or non-finite vector is zero or NaN, with no error.
- [`utilities-overflow-silently`](#utilities-overflow-silently): distances, feet and intersections of points, lines and planes overflow silently.
- [`non-finite-input-answered`](#non-finite-input-answered): NaN and infinite inputs get an ordinary-looking answer.
- [`nan-depends-on-argument-order`](#nan-depends-on-argument-order): whether a NaN survives a maximum, a minimum or a box depends on the order of the arguments.
- [`interval-overflow-passes-exclusion`](#interval-overflow-passes-exclusion): an interval that overflows becomes NaN, so a test meant to rule something out passes wrongly.
- [`small-arcs-lose-accuracy`](#small-arcs-lose-accuracy): arcs, fillet centres and unit directions in 2-D are refused or wrong for small or thin input.
- [`conic-evaluation-through-degrees`](#conic-evaluation-through-degrees): points on circles and ellipses lose digits as the angle grows.
- [`bernstein-roots-inexact-and-repeated`](#bernstein-roots-inexact-and-repeated): roots of a Bernstein polynomial lose digits, repeat or come out of order.
- [`polynomial-roots-miscounted`](#polynomial-roots-miscounted): quadratic, cubic and quartic equations get the wrong number of roots near double roots.
- [`sin-cos-reduction-by-point-tau`](#sin-cos-reduction-by-point-tau): the certified sine and cosine reduce by the double nearest a quarter turn as if it were exact, so an enclosure can miss the truth.

**Differences by choice**

- [`no-round-join`](#no-round-join): offset walls come back sharp.
- [`mitred-round-turn`](#mitred-round-turn): a round turning a sharp corner is mitred by default.
- [`closing-round-to-tolerance`](#closing-round-to-tolerance): a round that closes to a point at its end is good to the tolerance, not to rounding.
- [`coil-overlapping-itself`](#coil-overlapping-itself): a coil whose turns overlap.
- [`bevelled-chamfer-corner`](#bevelled-chamfer-corner): a chamfer's corner is bevelled, not mitred.
- [`blend-end-on-squarer-wall`](#blend-end-on-squarer-wall): a round under an overhanging block ends on one plane at each end, but not on the same one.
- [`curved-end-cap-own-face`](#curved-end-cap-own-face): a blend's end cap on a curved end face is a face of its own on the same surface.
- [`variable-round-law`](#variable-round-law): a variable-radius round differs from the benchmark's closed form by 1.7e-5 to 9.3e-5.
- [`extrude-curved-wall-numbering-follows-rounding`](#extrude-curved-wall-numbering-follows-rounding): the pin numbers an extrusion of a profile with arcs or circles by rounding residue in its stitch, so equal holes and the two ends of one slot come out numbered differently.
- [`zero-offset-refused`](#zero-offset-refused): an offset of zero is an error in solidcore and does nothing in scx.
- [`resolution-sized-features`](#resolution-sized-features): what happens below the resolution `c`.
- [`touch-measured-by-gap-or-radius`](#touch-measured-by-gap-or-radius): when two spheres touch.
- [`section-answered-in-another-form`](#section-answered-in-another-form): sections and coaxial pairs given as general curves.
- [`spline-limits-narrower`](#spline-limits-narrower): what a spline may be.
- [`rounding-of-spline-derivatives`](#rounding-of-spline-derivatives): the last digits of spline derivatives and enclosures.
- [`reversed-surface-domain`](#reversed-surface-domain): the domain of a reversed spline surface.
- [`ellipse-parameter-at-seam`](#ellipse-parameter-at-seam): the parameter of a point on an ellipse's seam.
- [`empty-polygon-area`](#empty-polygon-area): the area of a polygon with no points.
- [`part21-hex-case`](#part21-hex-case): the case of binary values in a STEP file.
- [`unbounded-cylinder-height-precision`](#unbounded-cylinder-height-precision): heights on an unbounded cylinder or cone.
- [`polygon-cell-pitch`](#polygon-cell-pitch): the pitch of a grid of odd-sided polygon cells.
- [`edge-tolerance-depends-on-routine`](#edge-tolerance-depends-on-routine): an edge's tolerance depends on which routine made its trim.
- [`cliff-overflow-round-into-wall-refused`](#cliff-overflow-round-into-wall-refused): a convex round over a cliff whose rail runs on into a wall is refused, though its own rule builds it.
- [`step-round-past-its-face-at-a-reflex-corner-refused`](#step-round-past-its-face-at-a-reflex-corner-refused): a round wider than the face it rolls on, meeting a smaller round at a reflex corner, is refused, though the body has a closed form.
- [`fin-top-round-refused-at-seam-section`](#fin-top-round-refused-at-seam-section): a fin top's round of 0.93 on a tube whose seam lies in the fin's side is refused, though it has a closed form.
- [`pin-extension-from-stored-extent`](#pin-extension-from-stored-extent): the feature executive refuses an extension distance of 0 or 0.001, though the distance only sizes its working extension.
- [`pin-every-face-empty-base`](#pin-every-face-empty-base): taking every face of a body off gives an empty body in solidcore and a refusal in scx.
- [`tangent-strip-removal-refused`](#tangent-strip-removal-refused): removing a flat strip beside a large round is refused, though the round runs on to close it.
- [`groove-own-patch-past-seam-refused`](#groove-own-patch-past-seam-refused): a groove about a drum's rim taken off, its wall rim closed by its own patch and the top run on, is refused once the band passes the torus's outer equator before it meets the top.
- [`hemisphere-thickened-by-its-radius`](#hemisphere-thickened-by-its-radius): a half sphere sheet thickened toward its centre by exactly its radius is refused in solidcore and is the half ball in scx.
- [`saved-trimmed-patch-thicken-refused`](#saved-trimmed-patch-thicken-refused): a large trimmed patch as SolidCraft 0.64.0 saved it (one rim edge split, edge tolerance 0.014) is refused by Thicken as not closed, though it thickens to the closed form.
- [`chamfer-corner-together-fill`](#chamfer-corner-together-fill): a peg's front edge and concave arc chamfered in one call: solidcore fills the corner with one patch, scx chamfers the front edge first.
- [`check-passes-non-manifold-vertex`](#check-passes-non-manifold-vertex): solidcore's full check passes a body whose faces round a vertex fall into two pieces; scx's check names the vertex.
- [`check-passes-a-slit`](#check-passes-a-slit): a block read from STEP whose top face runs out along a line edge and straight back (a slit) is read and passes solidcore's checks; scx reads it as written and its check names the slit.
- [`delete-reach-from-old-face`](#delete-reach-from-old-face): a deleted feature's neighbour given a reach: solidcore extends the neighbour's surface by it past its sides, scx measures the growth in space from the face as it stood.
- [`strip-refused-above-resolution`](#strip-refused-above-resolution): a blend leaving a strip of the body 2e-5 to 7e-5 high, over the resolution, is refused in solidcore and built in scx.
- [`one-torus-cut-twice-kept-as-two-faces`](#one-torus-cut-twice-kept-as-two-faces): two sweep cuts whose walls are pieces of one torus, meeting along a line with no crease, leave two faces in solidcore and one in scx.
- [`loft-comb-to-circle-crosses-itself`](#loft-comb-to-circle-crosses-itself): a ruled loft from a comb outline to a circle is built, and passes the check, though its walls pass through each other.
- [`loft-land-on-conic-misses-foot`](#loft-land-on-conic-misses-foot): the loft's pairing lands a point on a high-weight conic a quarter of a unit off the conic, though the point lies on it.
- [`sub-resolution-wall-pinched-to-four-fins`](#sub-resolution-wall-pinched-to-four-fins): a cut leaving a wall thinner than the resolution between two voids along a line: solidcore closes the wall into an edge of four fins, a body touching itself; scx refuses it.
- [`wall-round-just-past-face-end-carried`](#wall-round-just-past-face-end-carried): a round whose ball would touch a face just past its end: the pin carries the face on (within its 0.5 degree angle tolerance) and cuts the round off at the end, scx rolls the ball on the end.
- [`pin-round-refuses-past-trace-domain`](#pin-round-refuses-past-trace-domain): a round wider than both its faces is refused in solidcore once the ball's contact leaves the trace's capped domain; scx builds the body it builds below that size.
- [`thread-end-beside-crease-faces-cross`](#thread-end-beside-crease-faces-cross): a shaft cut by right- and left-hand thread grooves, its end a hair (1.3e-6 to 1.4e-6) above the flanks' crease: solidcore reads the end's section along the crease and builds a body whose faces cross; scx refuses it as thinner than the resolution.

- [`mitre-rails-cross-behind-refused`](#mitre-rails-cross-behind-refused): two rounds of unequal radii mitred at an obtuse corner, whose rails cross behind the vertex along one of them, are refused, though the turn is valid.
- [`split-ruling-chamfer-one-cone-face`](#split-ruling-chamfer-one-cone-face): an equal chamfer on a cone's ruling split in two leaves two cone faces in solidcore and one in scx, at the same volume.
- [`g2-turn-refused`](#g2-turn-refused): two curvature-continuous rounds turning at a sharp edge are refused in solidcore, though their mitre is valid; scx builds the mitre.
- [`u-rim-roll-on-across-a-seam`](#u-rim-roll-on-across-a-seam): a round along the whole rim of a U slot cut through a block rounded all over, whose ball rolls from the slot's inner corner rounds onto the block's rounds, is refused (fillet corner error) though it is valid; scx builds it.
- [`near-coincident-conics-meet-not-overlap`](#near-coincident-conics-meet-not-overlap): two conics closer than the resolution give their crossings as meets in scx and one overlap in solidcore.
- [`inside-round-fill-not-counted-breaks-through`](#inside-round-fill-not-counted-breaks-through): an outer round over a thin wall, with the inside corner rounded in the same blend, is refused for breaking through where the inside round meets another round, ends on an oblique face or runs skew to it, though the inside round fills what the outer one opens.
- [`crossing-bands-refused-ridge-valid`](#crossing-bands-refused-ridge-valid): rounds or chamfers whose bands cross on a wall thinner than both (R1 both sides of a 1.26 wall, 0.8 chamfers crossing by 0.024 at a ring's corners) are refused, though the blends meeting at a ridge are a valid body.
- [`region-overlap-past-resolution-read-as-touch`](#region-overlap-past-resolution-read-as-touch): a planar cut whose edge reaches 1.4 resolutions into a panel past its edge leaves a notch that deep in scx; solidcore reads the two edges as touching and leaves the panel whole.

- [`seam-split-blend-face`](#seam-split-blend-face): a blend running on across a closed support's seam is split into two faces there, though its surface runs on smoothly.

- [`form-box-shell-loop-gap`](#form-box-shell-loop-gap): a closed form box of six bicubic patches shelled 0.125 in is refused in solidcore (a loop gap not bridged), though the wall is far under the least radius; scx builds it.
- [`wall-fold-largest-overstated`](#wall-fold-largest-overstated): the pin's `WallFolds.largest`, documented as the largest wall that works, is only the wall at which the face's offset folds; walls under it are refused too.
- [`repeated-pick-refused`](#repeated-pick-refused): a round listed twice in a fillet removal is refused in solidcore and taken as one pick in scx.
- [`equal-crossing-rounds-built-a-and-b`](#equal-crossing-rounds-built-a-and-b): two equal rounds (or equal chamfers) whose bands cross all along a face they share are refused in solidcore and built as their `A ∩ B` in scx (rule B).
- [`solidcore-curve-type-at-a-touch`](#solidcore-curve-type-at-a-touch): a rim along which two walls cross, touching at its middle, is labelled tangent by the pin; scx reads the other fractions and labels it crossing.
- [`setback-corner-sharp-edges-refused`](#setback-corner-sharp-edges-refused): three concave rounds meeting at a saddle vertex with sharp convex edges between them are refused by solidcore; scx builds a smooth setback corner in which the sharp edges fade out to points.
- [`widest-wedge-bound-out-of-pieces`](#widest-wedge-bound-out-of-pieces): an unequal chamfer on a rim whose wedge varies is measured at a wedge set by the widest wedge's bound; the pin's bound runs out of pieces on a leaning hole's rim and is looser, scx's meets its gap.
- [`union-splits-wall-on-seam-past-footprint-corner`](#union-splits-wall-on-seam-past-footprint-corner): a cylinder united with an equal one leaning out of it keeps the first's wall as two faces, split along its seam from the corner of the other's footprint; scx keeps one.
- [`union-splits-foot-arcs-mid-face`](#union-splits-foot-arcs-mid-face): a box through a ball's top united with it gets a vertex in the middle of two of its four foot arcs; scx has none there.
- [`offset-face-continued-ruled-past-unmoved-neighbour`](#offset-face-continued-ruled-past-unmoved-neighbour): a spline or revolved face moved in, short of a neighbour that stays, is continued along its end tangents to meet it; scx continues the face's own surface.

**Suspected**

- [`oblique-g2-corner-weight`](#oblique-g2-corner-weight): a curvature-continuous corner where the edges meet at different angles may be slightly off.
- [`tray-fillet-volume-low`](#tray-fillet-volume-low): a filleted tray may lose 1.4e-4 of its volume.
- [`rotating-sweep-silhouette`](#rotating-sweep-silhouette): the outline of a body sweeping along a turning path may be wrong.
- [`seam-angle-peak-missed`](#seam-angle-peak-missed): the largest angle across a seam may be too small.
- [`spline-foot-lost-on-stacked-runs`](#spline-foot-lost-on-stacked-runs): a closest point on a spline surface with stacked parallel runs may be lost.
- [`spline-fit-short-chord`](#spline-fit-short-chord): a spline fitted to points very close together may get all its inner parameters at zero.
- [`extend-sliver-names-parameter`](#extend-sliver-names-parameter): a mirror extension refused for a sliver span names an extension parameter as the distance that works.
- [`tee-union-volume-high`](#tee-union-volume-high): the union of two crossing cylinders of radius 2 and 1.5 is 3.3e-5 too big in volume.
- [`bands-meet-between-stations`](#bands-meet-between-stations): the size named for rounds whose bands meet may be too large to build.
- [`signed-pivot-mirror-pairs`](#signed-pivot-mirror-pairs): the least angle to turn one curve about a pivot until it touches another may be taken at a pair that does not touch.
- [`signed-angle-candidates-only`](#signed-angle-candidates-only): the least bearing from one curve to another is taken over the tangencies and break ends only, so it is too large where the curves cross in view.
- [`slant-run-out-far-past-vertex-fails`](#slant-run-out-far-past-vertex-fails): a round whose rail ends on its side edge's line far past the vertex fails, though nearer ends build.
- [`cone-wall-round-curves-fail-check`](#cone-wall-round-curves-fail-check): a round along a cone's ruling whose rail leaves the cone is built at the right volume but fails the pin's own check.
- [`meridian-crossing-turned-into-a-folded-surface`](#meridian-crossing-turned-into-a-folded-surface): an edge turned about an axis whose distance and height together come back to an earlier pair is swept into a surface that passes through itself.
- [`g2-block-shell-inside-its-curvature-refused`](#g2-block-shell-inside-its-curvature-refused): a convex block rounded G2 and r1 along its top, shelled inward by less than its least radius of curvature, is refused `Collapses`.
- [`self-crossing-outline-extruded`](#self-crossing-outline-extruded): an outline whose cubic crosses its closing line twice is extruded as drawn, its lobe counted negative, where scx refuses it as crossing itself.
- [`drafted-spline-wall-ruled-past-its-fold`](#drafted-spline-wall-ruled-past-its-fold): a cubic drafted inward past its least radius of curvature gets a ruled wall to its trimmed top, not the drafted wall cut at its ridge.
- [`cci-trim-wrong-interval`](#cci-trim-wrong-interval): after its coincidence check, the curve intersector trims its first curve's interval to the second curve's parameters where a coincident range ends the second curve's interval.
- [`countersink-on-tangent-plane-sub-res-wall-silent`](#countersink-on-tangent-plane-sub-res-wall-silent): a countersunk hole sketched a hair inside a large cylinder's side leaves a wall thinner than the resolution over its rim with no warning.
- [`law-round-closed-shell-invalid`](#law-round-closed-shell-invalid): a closed inward shell of a cone whose rim has a varying rolling-ball law round gives the right volume in a body that fails solidcore's own check.
- [`law-round-shell-wall-folds`](#law-round-shell-wall-folds): a closed inward shell thicker than a varying rim round's least radius is refused, where the cavity is sharp there.
- [`law-round-low-at-vertex-refused`](#law-round-low-at-vertex-refused): a varying rim round whose law dips halfway round a closed rim and rises back to its vertex is refused at the law's corner.

- [`parameter-line-knot-meeting-sliver`](#parameter-line-knot-meeting-sliver): the exact restriction of a spline surface to a straight parameter line through a meeting of a knot of each direction is cut twice, a few ulps apart, where the knots carry rounding, leaving a sliver piece whose poles are noise.
- [`open-arc-round-past-its-wall-status-1001`](#open-arc-round-past-its-wall-status-1001): a round on an open circular arc, bigger than the wall below it, is refused where the round run whole and cut by the arc's end faces is a valid solid.

## Wrong solids

### `rod-sliver-over-top-dropped`

**A rod rising through a block's top at a small slope, ending a hair over it, is dropped from the union: the result is the block.**

- Input: a block 20 x 10 x 10 under z = 0 and a rod of radius 2, length 10, along (1, 0, s), its wall's top 2e-5 over z = 0 at the far end (s = 3e-5 and 1e-4); block ∪ rod. Also the rod-block family (block 20 x 20 x 10, rod from x = 5 rising 3e-5 over 10 from 1.1e-5 under the top: 1.9e-5 over it at the far cap).
- Truth: the block plus the rod's part over the top, the circular segment's area integrated along the axis in closed form: 2000 + 6.3596487e-8 (s 3e-5), 2000 + 1.9057239e-8 (s 1e-4); the family case 4000 + 5.59e-7. The sliver is up to 2e-5 high, over the resolution (1e-5).
- solidcore (1dd23931a8, release probe of `solidcore_ops::boolean`): the union is the block, 6 faces, volume 2000 and 4000 exactly; rod ∩ the slab over the top is empty.
- scx: builds the two slivers (block ∪ rod 8 faces, Full clean) and measures their closed form within its stated error since PF3959; the family case builds on the PF3393 branch.
- Evidence: research 88, "PF3959 as built".
- Also (PF3999, pin 22ba5d37ce, same probe): on the family's sliver far caps (L10 d0 -1.1e-5 and -5e-6 rise 3e-5; L100 d0 -9.9e-6 rise 3e-5, -1e-6 and 0 rise 1.5e-5) the answer depends on the operand order. Rod ∪ block keeps the sliver and is true in four, refused `Status(1001)` at L100 d0 -1e-6; block ∪ rod is the block (L10 -1.1e-5, L100 -1e-6, L100 0) or refused `Status(1001)` (the other two); rod − block, the sliver itself, is empty (three) or refused `EmptyRefuted` (two). scx measures all fifteen to the closed form, research 88, "PF3999 as built".
- Seen: current pin.

### `ball-on-torus-sliver-subtract-empty`

**A ball standing a hair out of a torus's tube, less the torus, gives no body, though what is left is a sliver thicker than the resolution.**

- Input: a torus (R 20, r 5) and a ball of radius 5 centred at (R + d, 0, 0), d = 1.2e-5 and 2e-5 (on the tube circle, moved out along x; span-turn-1, row `PF3555`); ball less torus.
- Truth: the ball's protrusion outside the torus, V = 40.4553 d^1.5 (1.68169e-6 at d 1.2e-5, 3.61843e-6 at 2e-5), by Gauss-Legendre quadrature of the cancellation-free difference; the pin's own torus-ball union less the torus matches it to 5e-10. At its widest the sliver is d thick, more than the resolution (1e-5).
- solidcore (ba1011fe0d, probe through solidcore_ops): ball less torus returns no body at both offsets; torus less ball and the unions build.
- scx: at d 2e-5 builds the sliver, 3.59033e-6 (-0.78%, a mean offset about 7e-8 mm over its faces), Full not clean (test 14 radius at the loop's tips, which the true curve also fails); at d 1.2e-5 refused `Defect(Build)`, held open under `PF3555`.
- Evidence: research 88, "PF3111 + PF3555 as built".
- Seen: current pin.

### `cone-rod-touch-cut-drops-the-cone`

**A cone united with a rod lying on its ruling, cut square to the cone's axis, loses the cone's frustum and keeps only the rod's piece.**

- Input: the cone of radius 4 to 1 over z 0 to 6 united with a rod of radius 1 lying on its ruling at x = 0, from 1.5 along it for 3 (scx-boolean `tests::tangent`'s `cylinder_on_a_cone_ruling` and `rod_turned_on_a_cone_ruling` at w = 0, row `PF3945`); less the box z >= 3, or z >= 2.
- Truth: the cone's frustum under the cut, `(2/3) pi (64 - (4 - z/2)^3)` (32.25 pi at z 3, 24.667 pi at z 2), plus the rod's piece under it (1.354 pi, 0.259 pi), 33.604 pi and 24.926 pi (closed form; the two only touch along the ruling).
- solidcore (1dd23931a8 and ba1011fe0d, release probe through `solidcore_ops::boolean`, `check(All)`): 1.354101966 pi (4 faces) and 0.258940202 pi (5 faces), valid: the rod's piece alone. Turned by 1e-5 about the ruling the z >= 3 cut builds 33.604101966 pi.
- scx: builds both at the truth, Full clean.
- Evidence: research 88, "PF3945 + PF3976 as built".
- Seen: pin 1dd23931a8.

### `tilted-touch-cut-fails-check`

**A hole tilted a ten-millionth of a radian into a block's side, where untilted it would touch the side along a line, cuts the block into a body that fails solidcore's own check.**

- Input: a block 31 x 29 x 10 less a cylinder of radius 25, 12 long from (18.5, 4, -1), its axis (0, sin t, cos t), t = 1e-7 and 1e-6 (the hole tangent to the back side y = 29 at t = 0, tilted into it; linemeet-review-1 p10, row `PF3189`).
- Truth: the hole passes the side by t (z + 1) at height z, 1e-7 to 1.1e-6 over the block, so the exact cut is two posts apart; every point of the block's side moves less than the resolution (1e-5) from the untilted touch, which leaves the two posts meeting along the line x = 18.5, y = 29. Either answer bounds no vertex further than the tilt from the exact one; a body whose own check fails is neither.
- solidcore (ba1011fe0d, probe through solidcore_ops, `boolean` then `check(All)`): built, 10 faces, check fails `SmBrep::Test #82 Tolerance: Vertex tolerance is too wide to excuse by clearance (offset=0.0297, tolerance=0.02)` (t = 1e-6: offset 0.0283) and `AssertValid skipped: ValidatePointers failed`. Untilted, moved 1e-7 either way, or tilted 1e-5: built and valid. Tilted -1e-7 (away): built, 8 faces, valid. The tilted op costs 7.48 G instructions against 84.7 M untilted.
- scx: tilted by up to a tenth of the zone, refused `ThinnerThanResolution`, as the untilted touch is (Brett's 12-10 sub-resolution ruling (a) and (c); the touch itself stays refused until the four-fin answer, `PF3057`). Before `PF3189` it built the two posts apart through an opened mouth, Full not clean. Test: `crates/scx-boolean/tests/tilted_touch_split.rs`.
- Evidence: research 88, "PF3189 as built".
- Seen: current pin.

### `edge-sweep-overlaps-its-own-face`

**An edge turned in place over its own face gives a body with two faces lying on each other.**

- Input: a box of side 5 at the origin. The four edges of its bottom face are turned 90° about the z axis through the origin by `non_manifold_rotational_sweep`, with the region B-rep given and no merge.
- Truth: the edge along x from the origin sweeps the quarter disc of radius 5 about the origin in the plane z = 0. That disc lies inside the bottom face, the square [0, 5]², over its whole area of 25π/4. A valid body cannot hold two faces that cover the same area.
- solidcore: writes the four swept faces beside the box without cutting them. Each has the area 25π/4, and the pin's test reads them back as faces of a body. Two of them lie over the bottom face.
- scx: `sweep_selected` refuses with `Boolean(Unsupported(NonManifold))`, because the sector's fin cannot be ordered against the bottom face's at the edge (the two leave in one direction and bend alike). The edges that are not in a plane through the axis are `SweepSolidUnsupported::TurnedEdge`.
- Evidence: the pin's `solidcore/tests/precise_area_holds_its_accuracy.rs`, `quarter_annuli_hold_every_requested_accuracy`; `crates/scx-make/tests/sweep_selected.rs`, `an_edge_turned_over_its_own_face_is_refused`; research 88, "local-make port slice 22 as built".
- Seen: current pin.

### `part-island-under-removed-lump-placed-outside`

**The part of a body that leaves out a lump puts a lump nested inside it in the outside.**

- Input: four nested tetrahedra make five shells. Lump A has a cavity. Lump B sits in A's cavity and has a cavity of its own. Lump C sits in B's cavity. The part asked for is A and C, without B.
- Truth: C lies inside A's cavity by construction, because every point of C is inside A's inner shell (the tetrahedra are scaled copies about nested points). So C's outer shell belongs in A's cavity, and the outside holds A's outer shell alone.
- solidcore: `Brep::part(&[A, C])` in `solidcore-record` `brep/part.rs` gives four regions:
  - the infinite region with shells `[0, 1]`, which are A's outer shell and C's outer shell;
  - A with `[0, 2]`;
  - C with `[1]`;
  - A's cavity, a void, with `[2]` alone.
  The record passes its own `validate`. The cause: the pin looks only at the void directly around a kept lump (B's cavity, which is not in the part) and otherwise falls back to the outside.
- scx: `Brep::part` follows the containers up to the nearest kept space, so C sits in A's cavity.
- Evidence: the pin run on that record (a scratch test in a copy of the pin, not kept), research 88 "io port slice 5 as built" and "io port slice 6 as built"; `crates/scx-boolean/tests/lumps.rs`, `a_lump_under_a_removed_one_stays_in_the_cavity_around_it`.
- Seen: current pin.

### `drafted-cylinder-loses-radial-hole`

**Drafting a drilled, rounded cylinder silently removes the hole.**

- Input: a cylinder with a rounded rim and a radial hole of radius 0.5 at z 59, through the round. The side is drafted by 0.5°.
- Truth: volume 73,333.642, from drafting the plain cylinder and drilling it afterwards.
- solidcore: a closed, valid-looking solid of volume 73,340.867 with no hole in it, and no error. Drafted by 3° it gives 64,086.644 where the truth is 64,081.411.
- scx: refuses (`AtSeam`, when the round is made again).
- Evidence: `crates/scx-offset/tests/draft_rounded_rim.rs`, `a_radial_hole_in_the_round_is_never_lost`; research 88, "PF678 as built".
- Seen: current pin.

### `drafted-notch-split-low-volume`

**A drafted extrusion whose notch splits the section in two is too small.**

- Input: the 10 x 4 rectangle with a V notch from the top, (6, 4) to (5, 1) to (4, 4), extruded 1 with the walls drafted 45° inward (`DraftCorner::Curvature`). The notch's tip meets the base at height 1 / (1 + √10), and two parts go on.
- Truth: volume 22.495725, in closed form: the section's area is quadratic in the height below the split and, for each part, above it (`notched_volume` in the test).
- solidcore: a solid of volume 21.651562 with 9 faces, and no error.
- scx: 22.495725, 10 faces (seven walls, the base and an end cap per part).
- Evidence: `crates/scx-difftest/tests/diff/t_taper.rs`, case `v-notch-splits`; research 88, "make-primitives port slice 3 as built".
- Seen: current pin.

### `capsule-shell-bridges-split-dome`

**Shelling a capsule whose dome is two faces fills the dome's wall with a flat bridge.**

- Input: a cylinder of radius 5 and height 10 under a half ball, the dome split into a band and a cap at z = 12. It is shelled 1 inward and opened at both dome faces.
- Truth: 124π (the solid's 250π + 250π/3, less its cavity). It is also the answer when the dome is one face.
- solidcore: 106π, about 15% too little. Its own test `a_capsule_whose_open_dome_is_two_faces_still_shells_with_its_rim_bridged` asserts this number. #25032 fixed only the one-face dome.
- scx: 124π for one face, for two, and for a dome split down to its base or through its top.
- Evidence: `crates/scx-offset/tests/shell_open_smooth.rs`, `a_dome_in_two_faces_opens_as_one_does` and `a_dome_split_down_to_its_base_opens_as_one_does`; research 74 §90.
- Seen: current pin.

### `chord-round-low-volume`

**A chord-width round between two pipes is a little too small.**

- Input: a pipe of radius 20 and length 240 with a branch of radius 8 up from its axis to 75, and a round 3 wide between its rails where they meet (#25171).
- Truth: volume 312773.063434. The round's part, 39.642704, is integrated over the exact round and the strips of cylinder under it, from no body.
- solidcore: 312773.035762, short by 0.0277, or 7.0e-4 of what the round adds. The body passes its own check.
- scx: 312773.063434, within 2e-8 of the truth.
- Evidence: `crates/scx-offset/tests/pin_move_pm1_8c.rs`, `a_pipe_with_a_chord_rounded_branch_shells_inward`; research 88, "PF742 as built".
- Seen: current pin.

### `round-fit-inside-rolling-ball`

**A round between a cylinder and a sphere is fitted up to 3.7e-5 inside the rolling-ball surface, so the body is a little too small.**

- Input: SolidCraft's fuzz `atomic_commands` seed 2, body `b27` (the pin's `tangent_rollover` tests), edge 28 (an R3 convex cylinder round about x = 3, z = 4.5 meeting a radius-10 spherical pocket about (2.5, 50, 0)) rounded r 1.0 alone (`blend_ordered`).
- Truth: volume 5574.282840088. The balls' centres are in closed form (2 from the cylinder's axis and 11 from the sphere's centre; on the plane z = 7.5 where the ball rolls over, on z = 6.5 and 11 from the centre). The truth is solidcore's own body with each round face moved onto the true surface: the integral over the face of its distance off the true surface (Gauss-Legendre per knot span, converged to 2e-10), from no scx code.
- solidcore: 5574.282822720 (the same at 1e-9 and 1e-12), short by 1.74e-5. Its main round is a rational spline whose sections are exact arcs but whose fit along the edge lies inside the true surface by 2.3e-6 on average over 7.5125 mm², and by up to 3.70e-5, more than the body's tolerance 2e-5. Its rolled-over piece is within 3.9e-8.
- scx: 5574.282840083, within 5e-9 of the truth; every point of its round meshed at 0.01 lies on the true surface within the face's recorded accuracy.
- Evidence: `crates/scx-difftest/tests/diff/t_past_end.rs`, `the_r1_round_lies_on_the_rolling_balls_and_holds_the_true_volume`; research 88, "PF1816 as built".
- Seen: pin 303f928276.

### `rim-rounds-corner-joined-low`

**Rounds of a chamfer's inner rim that overlap past a nearly flat rib are joined in one section at each corner, so the body is 3.9e-4 too small.**

- Input: hell.sc before its feature F20 (`crates/scx-blend/tests/data/hell_before_f20.txt`), F20 (chamfer 5 on the hole's rim, three edges), then F21: a 6.1 round on the chamfer's inner rim (edges 128, 130 and 132). At the two corners the rounds of 128 and of 130/132 share the elliptic support F47 and overlap past the convex rib between F20's chamfer faces, which fold by 6.7e-3 rad.
- Truth: the union of the two rounds' removals, met in a crease. Every mesh vertex (0.05 mm chord) of the three round faces (338 mm^2) was measured against the true rolling ball between its edge's two supports, the ball's centre solved independently (Newton on the two support distances and the normal plane, generic surface inversion, no blend code). Worst |delta| 9.2e-7 mm, signed integral 8.7e-6 mm^3, |delta| integral bound 2.9e-5 mm^3: removed 54.52236 +- 3.1e-5.
- solidcore (ba1011fe0d, release probe of `blend` on the same F20 body, volume 106769.219587612): removed 54.521967830, 46 faces, its own check valid: 3.9e-4 short, 12 times the bar. Its one section joins each corner about 1e-4 mm off both balls.
- scx: removed 54.522350930, 46 faces, Full clean, both creases on both rounds' own surfaces within the zone.
- Evidence: `crates/scx-blend/tests/hell_rim_chamfer.rs`, `f21_rounds_the_chamfers_inner_rim_with_creases`; research 88, "PF3781 as built".
- Seen: pin ba1011fe0d. At 1dd23931a8 the pin's own F20 changes (106418.001814141 after F20, 46 faces), so its F21 starts from another body (removed 22.464765858, 53 faces) and was not compared.

### `equal-radius-round-end-groin`

**A round run on into a round of its own radius meets it in a sharp groin, not the corner ball.**

- Input: a block 36 by 16 by 20 with a notch along y through its bottom (x 0 to 16, 6 high, top corners rounded 2.5); the notch's outline rounded 1 on the front and back faces, then its two straight bottom edges rounded 1 (#22150's `bottom_notch_edges_fillet_at_matching_radius_between_outline_fillets`).
- Truth: over each outline round's end arc on the bottom face the ball's centre is fixed on that round's axis (its offset collapses there), so the round is that ball, tangent to the straight round and to the outline round. In each of the four unit corner cubes it leaves an eighth of the ball, `pi/6`. Taken by the second rounds: `28 (1 - pi/4) + pi/3` = 7.056048, a closed form.
- solidcore: 6.483777411997 taken, the closed form of the straight rounds' cylinders run on to the front and back faces and crossing the outline rounds' cylinders, `24 (1 - pi/4) + 4/3`: each corner keeps the two cylinders' common part, `2/3`, with a sharp groin. The body passes its own check; the pin's test asks only that material is taken.
- scx: the same as solidcore, 6.483777411795 (parity, row PF1094 for the ball).
- Evidence: `crates/scx-blend/tests/notch_equal_rounds.rs`; research 88, "blend-feet port slice 26 as built".
- Seen: current pin.

### `constant-law-corner-coons-patch`

**Three rounds by constant radius laws at a block's corner meet in a Coons patch, not the corner ball.**

- Input: the 10 mm block's three edges at one vertex, each rounded by a linear rolling-ball radius law from 1 to 1 (`FilletSession::prepare_variable_radius_edges`, `FilletLaw::linear`).
- Truth: a law that does not vary is one radius, so the three rounds are cylinders of radius 1 and the corner is the ball of radius 1 that rolls into the vertex. Taken off: `27 (1 - pi/4) + 1 - pi/6` = 6.270650813 (each round's section `1 - pi/4` along the 9 mm past the corner's unit cube, and that cube less the ball's eighth), a closed form. The same three edges asked by radius 1 give it in the pin too.
- solidcore: 6.291339894 taken, 10 faces. Its variable-radius solver does not make the analytic corner (`MakeAnalyticCornerSurface` returns false for it) and fills the corner with a Coons patch, 0.33% more taken than the ball.
- scx: the closed form, the radius corner (a constant radius law is read as its radius, `Size::law`, row PF1244).
- Evidence: `crates/scx-blend/tests/law_turn.rs` `three_constant_laws_at_a_corner_are_the_radius_corner`; research 88, "PF fixes 17 slice 1 as built".
- Seen: current pin (pf15's probe, 12-05).

### `variable-law-corner-stretched-law`

**Three variable radius laws at a block's corner are held at their vertex values and stretched over the trimmed rounds, so each round misses its asked law.**

- Input: the 10 mm block's three edges at one vertex, each rounded by a linear rolling-ball radius law from 1 at the vertex to 2 at the far end (`FilletSession::prepare_variable_radius_edges`, `FilletLaw::linear`, all fixes); also 2 to 1.
- Truth: each round's ball at distance `t` along its edge has the asked radius `1 + t/10`. At the corner the three rounds end on the ball tangent to all three faces whose radius is also each law's at its station, `r = 1 + r/10`, so `r = 10/9`, and the corner is that ball's sphere, tangent to each cone along a parallel. Taken off: 14.8312, matched to about 1e-4 by a point quadrature of the asked laws' balls that is independent of the blend (the midpoint rule on 0.02, 0.01 and 0.005 mm cells gives 14.8149, 14.8253 and 14.8291, converging on it). For 2 to 1: `r = 20/11`, 13.5806.
- solidcore: 13.973521539 taken (15.873364064 for 2 to 1), 10 faces. It finds the corner with each law held at its vertex value (`SmTemporaryRadiusChange`, a corner calculated as constant radius), so each round is trimmed 1 mm along its edge at radius 1. It then runs the law from 1 there to 2 at the far end: the rail at `x = 5.5` stands at radius 1.5 where the asked law gives 1.55. The corner is filled with a bicubic Coons patch (`create_corner_blend_on_faces`).
- scx: the asked laws up to the trim and the end ball's sphere (`scx_blend::law_ball`, row PF1244). Where the end balls differ (1 to 2, 1 to 2 and 2 to 3: solidcore takes 21.668875594, its rounds ending 2 mm and 1 mm along their edges on its held radii), scx ends each round where its rail crosses its neighbour's on the asked laws (2.1212 along x and y, 1.2121 down z, closed form `2.1/0.99` and `1.2/0.99`) and fills the corner with solidcore's four-sided Coons patch on those ends (`scx_blend::law_coons`): 23.447173 taken, 10 faces, inside the bounds of a point quadrature of the asked laws with the corner zone left free (21.152 to 26.451). The corner patch itself is not unique, so only the rounds are truth here.
- A constant radius beside variable laws is held the same way (ledger-blend-53, 12-06). `[1, 6]`, `[1, 6]` and a constant 2: the truth is the ball of radius 2 (`1 + t/2 = 2` at 2) and its sphere; solidcore takes 53.103340948 with a Coons patch on its held radii 1, 1, 2, scx 65.848506 (the sphere, matched by the point quadrature). `[1, 5]`, `[1, 5]`, constant 2.5: solidcore 44.634588580, scx 56.282814 (Coons on the asked laws, inside its quadrature bounds). Of 120 random three-law corners solidcore builds 39 and of 60 with one constant leg 27, every one with 3 or 4 sides; under the asked laws most of them end apart on two or three faces (five- or six-sided corners).
- Rails ending apart on two or three faces (ledger-blend-60, 12-06): `[1, 1.5]`, `[1, 2]`, `[1.5, 2.5]` ends each round at the farther of its crossings (1.6080, 1.6162, 1.1616 along x, y and down z), a five-sided corner; solidcore takes 15.921412613 with a four-sided patch on its held radii, scx 17.441456 (the n-sided fill tangent to the three cones and the faces, `scx_blend::law_hole`), inside the asked laws' quadrature bounds 15.657 to 18.632. `[1, 2]`, `[2, 1]`, `[1.5, 1.5]`: solidcore refuses (`ExecutiveStepFailed`, valid input), scx 15.064994, inside 12.296 to 17.359.
- Evidence: `crates/scx-blend/tests/law_turn.rs` `three_variable_laws_ending_on_one_ball_are_its_sphere`, `three_variable_laws_with_end_balls_apart_meet_a_coons_corner`, `law_corners_with_rails_apart_on_two_faces_take_the_n_sided_fill`; research 88, "blend-rounds3 slice 1 as built", "blend-rounds4 slice 1 as built", "ledger-blend-53 slice 2 as built", "ledger-blend-60 port slice 1 as built".
- Seen: pin 303f928276 (blend-rounds3's probe, 12-06).

### `thin-step-shell-cavity-too-big`

**A shell over a step thinner than about 2e-5 gets a cavity that is too big.**

- Input: the closed shell of a stepped boss (the body of #25159), with a step `s` between its two tops.
- Truth: the closed-form volume.
- solidcore: for `s` up to 2e-5 the cavity is too big by 0.5 `s` at wall 0.5 and by 0.18 `s` at wall 0.9. It is exact at walls 1.0 and 1.2, and from 2.1e-5 up.
- scx: right for every `s` over its coincidence distance of 1e-5 (PF744). Up to that it may read the two tops as one, and is then out by at most `s` times the area that moves.
- Evidence: `crates/scx-offset/tests/pin_move_pm1_8c.rs`, `a_stepped_boss_shells_to_its_step_at_every_wall`; research 88, "PF744 as built".
- Seen: current pin.

### `shell-rib-at-its-width-relate-conflict`

**A chamfered rib shelled open at a side by exactly its width fails in the Boolean, though thinner and thicker walls build.**

- Input: a 20 x 20 x 14 base with a rib 1 wide along its x = 0 side up to z = 20, chamfered from (0, 19) to (1, 20) in x, z, 20 long in y (#16395, 5710). Shelled inward by a wall `t`, open at the outer side x = 0 or at the rib's inner side x = 1.
- Truth: the closed form. The cavity is the base's with the rib's below the chamfer's inset while `t < 1`; from `t = 1` the rib holds none. At `t = 1` it is 5710 - 18 x 19 x 12 = 1606 open at x = 0, and 5710 - 18 x 18 x 12 = 1822 open at x = 1, where the rib's walls meet and shut the base's cavity off as an enclosed void.
- solidcore: builds 0.4, 0.5, 0.9 and 2 at the truth. At exactly 1, open at either side, it fails in `boolean::topology_intersector::p1::relate` with `RelateConflict` on an edge where the rib's offset walls meet in one plane. Why was not traced. No pin test shells this rib at 1.
- scx: builds every wall, 1 included, at the truth (relative 1e-9).
- Evidence: `crates/scx-offset/tests/pin_move_pm1_3b.rs`, `a_chamfered_rib_shelled_open_at_a_side_is_its_closed_form`; research 88, "offset-loops port slice 2 as built".
- Seen: pin 3c52d2d4a3 and earlier. Open at x = 0, fixed in the pin at #34351 (pin 6ead6f50ca): an open face that is the opposing wall consumes the rib where the wall's inset lands on it (its tests `shell_rib_at_width.rs`, walls 0.5, 0.9, 1, 1.1, 2, are covered by the scx test above, 1.1 added). Open at x = 1 not run at the new pin.

### `distance-angle-chamfer-foot-on-tangent-plane`

**A distance-and-angle chamfer beside a curved face ends on the face's tangent plane, not on the face.**

- Input: a 45° chamfer where a ball meets a plate, on a hemisphere's rim, or on a capped frustum.
- Truth: closed-form volumes. Ball on plate, by the second distance: 1552.99397. Hemisphere: 248.05368 by the first distance, 213.87539 by the second.
- solidcore: the second foot is off the surface. Relative volume errors run from 2e-3 to 5e-1 over the 13 benchmark cases.
- scx: right, or refuses (`AngleNotHeld`) where the angle cannot be held along the edge.
- Evidence: `crates/scx-blend/tests/chamfer_angle.rs`; research 74 §79; research 80, "BL30 as built".
- Seen: pin 303f928276 and earlier. Fixed in the pin at #25592 (pin ba1011fe0d): a distance on a face that curves in the section is measured along it, and the angle against the tangent at the foot. scx ports that (`crate::chamfer_section`, row `PF2094`); see [`chamfer-section-straight-fallback`](#chamfer-section-straight-fallback) for where the two still part.

### `chamfer-section-straight-fallback`

**Where no chamfer of the asked sizes fits the faces' curves, the pin builds one measured on the straight section instead.**

- Input: a chamfer whose faces' section is exactly a circle or a line (pin #25592's `exact_section`), at sizes for which the chamfer's line misses the curved face, or its feet fold past each other, or a setback is longer than the face's circle is across. The solver's own case: a flat face beside one curving away at curvature 10, a distance with an angle of 0.5 (`crates/scx-blend/src/chamfer_section.rs`, `sizes_with_no_chamfer_on_the_section_are_not_refused_here`).
- Truth: there is no chamfer of those sizes measured on the faces: the line from the first foot at the asked angle never meets the second face's circle.
- solidcore: `chamfer_section::offsets` gives `NoChamfer` and `prepare_chamfers_along` falls back to the straight section's offsets, so the body has a chamfer whose distances are not the ones asked (and, at a distance and angle, whose angle is not either).
- scx: carries the pin's answer since row `PF3040` (12-16; parity first, a pin bug carried by the port): the sizes are read on the straight section as the pin reads them. Where a face that bends away from the other is in the way of the line asked (the pin's `blocked_by`, #31445) scx refuses, as the pin does, only where the straight section's foot lands on that face (`SizeError::ChamferThroughFace`, the pin's `NoRoom(RailLeavesFace)`, row `PF4822`), and reads the rest on the straight section (`face_reaches`). From 12-08 to 12-16 scx refused every such size (coordinator ruling, 12-08, on `PF2094`). Unlike the pin, which says nothing, scx names each such edge on the result with the sizes asked and the sizes built, measured the same way (`NotHonoured::ChamferOnStraightSection`, row `PF4823`): the sphere-ended pin's 0.3 at 5 degrees along the sphere is built at 0.3210 at 10.37 degrees, 1 at 5 at 1.3334 at 25.15, 1 at 15 at 1.7070 at 35.59 (each distance along the sphere since row `PF5783`, ruling D59; the chords 0.3209, 1.3224 and 1.6840 before).
- Case: SolidCraft's sphere-ended pin (a cylinder of radius 2 meeting a sphere of radius 3), its rim chamfered along the sphere 0.3 at 5 degrees, 1 at 5 and 1 at 15: SolidCraft's test expects the straight section's chamfer, and scx and the pin both take off its closed form (`crates/scx-blend/tests/sc_curved_chamfers.rs`, `a_shallow_angle_on_the_sphere_that_folds_on_its_curve_keeps_the_straight_section`).
- Evidence: the unit test above; the t_fillets cases that part are listed in its DIFFERS block under `PF2094` once the re-pin to ba1011fe0d lands.
- Seen: pin ba1011fe0d, 45f4a1dfd5.

### `chamfer-section-chord-setback`

**An equal chamfer between faces whose sections are circles stands its feet the straight distance from the edge, not the distance along each face (differs on purpose, ruling D59).**

- Input: a chamfer whose faces' section square to the edge is exactly a circle or a line on each (the pin's `exact_section`, #25592; scx's `chamfer_section`, row `PF2094`). SolidCraft user case_27 (row `PF5783`): a torus 10 / 9 about z united with a ball of radius 10, the lower valley rounded 2, the upper (concave) valley chamfered 1, halved through the axis. The minimal case: a ball of radius 10 and a post of radius 6 up z to 15, the rim at `rho = 6`, `z = 8` chamfered 1 and 2.
- Truth (Brett's ruling D59, 12-17): each foot `d` along its face's section from the edge, `d / R` rad round a circle of radius `R`. Volumes by Green's theorem round the meridian section, arcs in closed form (`crates/scx-blend/tests/curved_chamfer_along.rs`, independently `expect.py` from the peer without `--chord`): case_27's half 8312.578568; the ball and post 4877.959429350 (d 1), 4920.296999340 (d 2).
- solidcore (pin a04dce878a, every upstream fix on): the chord, each foot the straight `d` from the edge (`2 asin(d / 2R)` rad round): case_27's whole body 16625.170492551 (half 8312.585246), the ball and post 4877.965284977 and 4920.379961079. Its tests (`a_sphere_s_feet_are_the_asked_distance_from_the_edge`, the knife edge's) and SolidCraft's `blend.rs` curved-chamfer tests expect the chord. The difference is about `d^3 kappa^2 / 24` per length of edge on each face.
- scx: up to row `PF5783` the pin's chord on these sections, while a chamfer held from the edge (`Size::Chords`, row `PF5145`) already measured along the face: two laws in one operation. Since `PF5783` the feet stand `d` along each face's section here too (knife edges and a distance with an angle as well; a distance runs out only past half its face's circle). SolidCraft's sphere-ended pin tests restated in `crates/scx-blend/tests/sc_curved_chamfers.rs` take the D59 volumes (0.3 by 0.3 takes 0.4314074 off, SolidCraft's chord 0.4315941).
- Other pin figures that move with the law (each scx test derives the D59 figure and checks the pin's against the same closed form with the chord, where one exists): the split disc's chamfers (`split_disc_edge.rs`, slices square to the edge: the pin's 0.7326059187, 0.6631040635, 1.1496301052, 19.4128554116, 18.5749224519 to 1e-10 with the chord; scx 0.7325980629, 0.6630969526, 1.1496108182, 19.4075477154, 18.5698405922); the bar's wall chamfers (`cylinder_cliff.rs`) and the split cylinder's (`past_split.rs`); the grooved block's upright chamfers (`carry_on.rs`: the pin 53698.0949821672 and 53702.9915152869, scx 0.0010 more, the uprights' two sections' difference over 2 x 40); the ball pocket's rim 3.8 open at a side (`rim_split_points.rs`: the pin's closed form 10386.4278707, scx 10388.1324315); a ball pocket's chamfer sector shelled 1 (scx-offset `ball_pocket_band.rs`: the pin 4600.649515328, scx 0.00097 more); the holder's lip (`sc_kernel_chamfers.rs`, the pin removes 39.640543764). Where a size reaches round a wall, D59's foot is nearer the edge than the chord's, so sizes refused by the pin build: a ring 17 / 3's foot chamfer up to its top `3 pi / 2` = 4.7124 (the chord's 4.2426; `ring_and_boss_foot.rs`, `chamfer_round_wall.rs`, where the largest that clears the wall moves from 3 to 3.1961, 2.0521 to 2.1094 and 6.8404 to 7.0313).
- Corpus cases whose own figures take the chord, retruthed to the arc with each case's own method (scx-difftest t_fillets `TRUTHS`, t_rig `RETRUTHED`): `11991-chamfer-cylinder-edge-ending-on-a-round-tangent-line` 11931.109252931 (pin 11931.110913375), `cov-fillet-section-chamfer-pipe-on-plate-2` 40264.329916673 (40264.491342786), `851-chamfer-knife-edge-tip-5` 9581.529590180 (9581.494715888), the two `851-chamfer-knife-edge-tip-2-*` 9590.759754488 (9590.759395004, within their default tolerance), the `32020-chamfer-ball-pocket-ends-meet-*` four 10388.132431497 (10386.427870671, twice), 10422.752332572 (10421.486103370) and 68733.535027141 (68720.181283406); the pin test `both_flat_face_rims_of_a_large_half_torus_blend_to_their_closed_forms` on the Ø1000 / Ø1 ring 1225.728817669 (1225.725394122). Eighteen of the pin's own blend tests' calls (`fillets_pin_tests`) differ from the pin by the same law, each `DIFFERS` with this slug; the half tori (2353399.329923568 and 2353399329.923568 besides the small ring), the end disc's two (11931.109252931) and the half capsule (641.876437819) hold arc truths there.
- Rows: `PF5783`, `PF2094`.
- Seen: pin a04dce878a.

### `chamfer-held-at-feet-short-on-a-round`

**An equal chamfer on a closed rim that crosses onto a round is built much smaller than asked on the round.**

- Input: a block `[0, 50] x [0, 50] x [0, 10]`, its top edge at `x = 0` rounded r 10, a through hole r 5 about the vertical axis at `(10, 25)`, and an equal chamfer 8 on the hole's whole top rim: a closed tangent chain of two arcs on the top plane and one on the round (SolidCraft user case `the_toilet`, row `PF4992`; `crates/scx-blend/tests/toilet_rim_chamfer.rs`).
- Truth (Brett's ruling D59, 12-17): each foot 8 along its face's section in the plane square to the edge (on a flat face the straight distance), the chamfer ruled between the feet: at `y = 25` the feet are `(5, 25, 0.660)` on the wall and `(0.304, 25, 2.447)`, 8 along the round's circle, and the body's volume is 21698.958 (the block less the round and the hole 23154.281738, less the wedge 1455.3237 by sections in the rim's normal planes, research 88 "PF5145 slice 3"). Held 8 straight from the edge (row `PF4992`, before D59) the round's foot was `(0.250, 25, 2.223)` and the volume 21689.722394.
- solidcore (pin 22d4cd3e4c): 10 faces, V 21705.5368. The chain is closed, has no link between two planes, and its links' own wedges give different offsets, so the pin holds the setback at every station (#30528, `two_offsets.rs` `stationwise`, `ChamferDefinition::at_every_station`: "the same setback in the tangent planes at every pair of support feet"). The offsets follow the angle between the normals at the feet, `r = d (1 + q) / sqrt(1 - q^2)` with `q = m_1 . m_2`. On the round, the tangent at the foot turns away from the edge, so the 8 is measured back from a point far from the edge: at `y = 25`, `q = -0.88`, `r = 2.021`, and the feet are 4.870 and 5.453 from the edge. The pin says nothing about it.
- scx: on main up to fb46ef54, the same law (9 faces, V 21705.537). From row `PF4992`, where a face bends in the plane square to the edge with setback over bend radius d/r >= 1/2 (ruling D50; the toilet's round: 8/10), a held link is held from the edge (`Size::Chords`, the feet solved alone) and builds the asked chamfer. From row `PF5145` (ruling D50 option b, 12-17) no threshold: every held chain with a face that bends in the section is held from the edge on all its links (links between planes hold the same feet either way), so the pin's miss below d/r 1/2 (-6.4%..+12% of d, e.g. a hell rim chamfer d 5 at d/r 0.24) is no longer carried; where both faces are straight the two laws are one chamfer. From slice 3 (ruling D59) each foot is measured along its face's section (`section_arc`, sampled: `Owed::ChamferAlong`), across a smooth seam onto the next face too, so the distance never runs out where the face bends away (the hell rim d 5, where no point of the run-on plane is 5 straight from the edge): toilet 21698.958, closed tangent rim r 1 0.14154981, creased island 1.0756781 (the pin 21705.537, 0.149038635, 1.0803149).
- Rows: `PF4992`, `PF5145` (scx builds the truth).
- Also two distances on a plane and a round (row `PF5596`, 12-18): the tilted-top rim of `crates/scx-blend/tests/two_distance_rim.rs` (block 20 x 20 x 10, its upright edge at (20, 20) rounded 5, the top cut by z = 10 - y tan 20 deg, the five rim edges chamfered `d1` on the top and `d2` on the sides). Its smooth run (the lines at x = 20 and y = 20 and the arc between them) alone removes, pin 6ead6f50ca: 14.960998135 (1 / 0.8), 18.695776390 (1 / 1), 11.999580650 (0.8 / 0.8); scx (from the edge, D50 b): 14.970349609, 18.714967843, 12.009607573. The rest of the rim (the lines at y = 0 and x = 0 and the sharp corners, all between planes) is the same on both, to 1e-9 of its closed form, so the whole rim differs by the run's 0.009351474, 0.019191453 and 0.010026923 (pin 30.217539025, 37.766452503, 24.328720923; scx 30.226890499, 37.785643956, 24.338747846).
- After a G2 (curvature) round instead of the circular one (row `PF5365`, 12-17): the pin builds the round (7 faces, V 23152.050927, the hole's rim on the round one edge, 16.040) but refuses this chamfer at every size (as reported on the row). scx builds it up to 8.6 (refused at 8.7, as on the circular round), Full clean to 7 (from 7.5 its face creases, a separate scx row) (`crates/scx-blend/tests/g2_round_over_hole.rs`).
- Evidence: research 88, "PF4992 as built"; coord pictures `PF4992/toilet-y25.png`.
- Seen: pin 22d4cd3e4c.

### `shell-notch-wall-ends-at-step`

**Shelling a rounded rim cut by a notch, open at the top, leaves the wall beside the notch thinner than asked under the opening.**

- Input: a cylinder of radius 1.5 and height 4, its top rim rounded 0.3, less the notch `|x| <= 0.18, 1.32 <= y <= 1.68, z >= 2.5`, shelled 0.15 inward with the top open and extended joins (#26798, solidcraft #26773).
- Truth: 6.35172185512 (closed form by z slices, the pin's own test's hand value, recomputed in scx's test). The cavity is the intersection of the faces' insets: the notch's back wall inset `y <= 1.17` runs on through the step from the round's inset (radius 1.2, z 3.85) up to the opening.
- solidcore: 6.3501179371. Its merge ends the back wall's inset at z = 3.85, so the sliver `y > 1.17, r < 1.2, 3.85 <= z <= 4` (0.00160392) stays in the cavity, and the wall there is under 0.15 thick. Its own test takes either value.
- scx: right (6.351721855122, to 1e-12), through the feature split (the rounded cup's inset less the notch grown by the wall).
- Evidence: `crates/scx-offset/tests/crossing_lenses.rs`, `a_notch_through_a_round_under_the_open_top_shells_to_its_closed_form`.
- Seen: current pin.

### `shell-of-hollow-body-fills-its-void`

**Shelling a body that already has a void outward fills the void in (inward fixed by #32578).**

- Input: a 20 x 20 x 20 box with a 6 x 6 x 6 cube void at its centre (the box less the cube 7 <= x, y, z <= 13), shelled 1 inward and opened at its top.
- Truth: 2140. The outer wall is 20^3 - 18 x 18 x 19 = 1844, and the void's wall is 8^3 - 6^3 = 296 (the void grows by 1 each way, its old faces still bound it). Shelled 2 inward: 3392 + 784 = 4176; shelled 1 outward: 2164 + 152 = 2316.
- solidcore: 2356, 4392 and 2380. Each is the truth plus the volume of the void the true result keeps (216, 216 and 4^3 = 64), and the result has 17 faces, not 23: the void's six faces are dropped and its wall is a solid block (`solidcore_ops::offset::shell`, PF1051 probe 12-06).
- Since #32578 (pin 8bab5bcad1, probe 12-17) the pin shells a body with closed cavities inward shell by shell and builds the truth, 2140 and 4176, 23 faces; outward it still gives 2380.
- scx: inward builds the truth shell by shell (row `PF4579`, the pin's `shell_by_shell`); outward refuses by name (`ShellWhy::Shells`), never a body.
- Evidence: `crates/scx-offset/tests/offset_shell.rs`, `a_hollow_body_shelled_again_keeps_its_cavity`.
- Seen: pin 8bab5bcad1 (outward).

### `turned-over-chamfers-at-a-seam-built-together`

**A slot's rim and a post's foot chamfered together come out too big where the post's seam meets them.**

- Input: the slot and post of #24691 (a bar 20 wide and 10 high with a half round end, its other end running tangentially into a post of radius 10). The rims meet the foot at two cusps, (25, ±10, 10). All four top edges are chamfered in one call. Two bodies are wrong: the post's wall in two faces, with an edge between them down each cusp, and the wall in one face with its seam down the cusp at y = -10.
- Truth: the volume with the seam elsewhere, a closed form but for one numerical integral: 16230.653924441 for equal chamfers of 1. A seam does not change the solid.
- solidcore, equal chamfers of 1 on all four: 16234.139541423 on both of those bodies, 2.1e-4 too big, and its own check passes them. On the wall in two faces by two distances: 16258.663748 for 1/0.5 and 16258.430745 for 0.5/1, where its body with the seam on the far side gives 16256.919616 and 16257.218277. With the wall in one face and the seam on the far side, or down the cusp at y = +10, it gives the truth.
- solidcore, the two rims and the end's arc alone: the truth, 16220.360346449, on the wall in two faces, but refused (`NoRoom`) on the wall in one face with its seam down y = -10. With the seam down y = +10 it builds the same blend. Where a turn is refused, its source builds the convex and the concave chamfer together instead. On the one-face wall the refusal of the first turn is measured. On the two-face wall that the second turn is refused is inferred from the result, not traced.
- scx: the truth on every one of these bodies. Where the seam is the wall's own it is turned away from the cusp. Where a notch leaves it nowhere to go, the blend is refused, and the edges are never built together.
- Evidence: `crates/scx-blend/tests/turned_over_sides.rs`, `a_wall_in_two_faces_is_chamfered_as_one`, `a_seam_down_a_cusp_is_turned_out_of_the_way` and `a_refused_turn_is_refused`; research 88, "PF915 as built".
- Seen: current pin.

### `chamfer-wedge-at-link-middle`

**A chamfer along a curved rim changes with where the face's seam splits the rim, and with how the rim's curve is parametrised.**

- Input: the cylinder of radius 5 and height 12 under the ridge roof (two planes through y = 0, z = 8, slopes 0.6 each side), its side a NURBS face with the seam at angle `s`; the whole rim chamfered 1 in one call. The ridge's two ends are sharp corners, so each plane's rim is its own tangent chain; the seam splits one of them in two.
- Truth: the same solid for every `s` (528.3185307 before the chamfer), so the same chamfer. A chamfer's sizes become fixed offsets at one wedge per chain (research 80, `BL54a`), so its truth is the unsplit rim's: the pin's own body with the seam at a ridge end (`s` = 0 or 180), 501.910445313506.
- solidcore (ba1011fe0d, probe): the wedge is read at each edge's parameter middle and the chain takes the narrowest, so the seam's vertex moves it: 508.578126 at `s` = 30 or 150, 507.374545 at 60 or 120, 506.609530 at 75 or 105, 506.019328 at 85 or 95, 505.697201 at 90, 501.910445 at 0 or 180 (1.3% apart); at 10, 170, -10 and within 2 of the ridge it refuses. The rim is one rational quadratic split at the seam, so the middles are not the angular ones: 14.468 and 104.468 degrees at `s` = 30.
- scx: the same rule, on an exact ellipse whose parameter is the angle, so the middles are 15 and 105 degrees: 508.539069 at 30 (-7.7e-5 from the pin), 507.272174 at 60 (-2.0e-4, and Full check undecided). Read at the pin's middle points instead, scx gives the pin's bodies to 9e-9 (508.578121533, 507.374543075, Full-clean): the gap is the curves' parametrisation, not the wedge code.
- scx since row PF2971 (12-16): the wedge is read once per split run (links that only a seam's vertex parts), at the run's middle, so every seam off the ridge ends gives the seam-free body: 26 seams from 30 to 150 and -60 to -95 within 4e-8 of 501.910445, Full-clean (90 and -90 within 3.4e-11). The pin's per-link answers stay as above (pin 22d4cd3e4c: 508.578126 at 30, 505.697201 at 90, 505.697234 at 90.0005). Still refused in scx: 0 and 180 (`Corner Turn`, row PF4882; the pin builds the seam-free body there), and 10, 170, -10 and within 2 of the ridge (the pin refuses too).
- Second input, the pin's own test (`open_shaft_flat_end_refusals_name_the_interior_peak_that_fits`, SolidCraft #21938): a shaft of radius 5 less the plane x = 3 + z tan 8 degrees; the flat's side edge runs up from the bottom cap to the peak at x = 5 and back, and the cylinder's seam at x = 5 splits it at the peak. The faces' normals part by 8 degrees at the peak and by 27.7 at the pieces' middles. The pin (22d4cd3e4c, probe) builds an equal chamfer up to 0.977417 there (2079.133556, valid) and names that fit, read at the pieces' middles. Turn the cylinder's seam off the edge (90 or 180 degrees about z, the same solid) and the pin refuses every chamfer from 0.28 up: fits 0.209 at 90, 0.278 or 0 at 180; 0.2776 itself is refused at 90 and built at 0. So the 0.28 to 0.977 chamfers are the seam's, not the solid's. scx since PF2971 reads the split edge as one run at its middle, the peak: fit 0.2776403 (the round's fit 3.9704 times tan 4 degrees), which rolls the same ball as the pin's 0.977 at the middles' wedge (the round's fit), so it builds the pin's body, 2079.133556, in the test's budget (2079.478140 with the seam at the peak or turned off it, alike within 1.2e-10, Full-clean, in four times that budget, where the run on past the net's open end goes further); 0.5 up refused with the seam anywhere. A closed chain that is one split run (a ring split only by seams, as a sphere's and a cylinder's intersection loop) keeps its links' own readings and the pin's closed-chain rules.
- Third input, carried (row PF2971 slice 4, 12-16): a run whose ends are tangent ends, the pin's `a_chamfer_whose_faces_turn_tangent_at_its_ends_builds` (two pipes of radius 10 crossing square, the z pipe's seam at +x splitting the half ellipse in z = x at its middle (10, 0, 10)). The wedge is 90 degrees at the middle and 120 at the pieces' middles, so the pin adds `(2/3) r (d tan 60)²` = 20 d² (5, 20, 80 at 0.5, 1, 2); with each pipe turned 90 degrees about its own axis (the same solid) it adds `(20/3) d²` (1.6667, 6.6667, 26.6667, pin probe), the run read at its middle. scx keeps the pin's per-piece reading for every run with a tangent end, and so carries this seam dependence: read at the run's middle, `14283-chamfer-tangent-bore-edges#3` (the same shape, the wedge 70.53 at the run's middle, 141.56 at the pieces') stalls at its tangent end, while the case's analytic truth (740832.7227191) is the per-piece body, which the pin and scx build. The run-middle reading of tangent-ended runs is row PF2971's follow-up.
- Fourth input (row PF5738, 12-19): the two-cylinders joint at lean 30 (`crates/scx-blend/tests/lean_cylinders_joint.rs`: cylinder a of radius 1 along x from -3 to 3, cylinder b of radius 1 from the origin along (cos 30, 0, sin 30), their union), the five joint edges chamfered 0.05 and 0.1. b's seam (its frame's x hint (1, 0, 0) or (-1, 0, 0)) splits the edge where b's wall meets a's end disc (an arc of an ellipse in x = 3) at its middle, y = 0. There the plane y = 0 holds b's axis, so both faces' sections square to the edge are lines and the truth's feet are each d along them from the edge's point (3, 0, 1/sqrt 3): (3, 0, 0.527350) on the disc at d = 0.05. The pin (bbb1e5b47b, probe) reads the wedge at each half's middle and puts both feet 0.048476 from the edge at 0.05 (disc foot (3, 0, 0.528875)) and 0.096951 at 0.1: 26.194238868 and 26.219416885 with hint (1, 0, 0), 26.195242841 and 26.223479734 with (-1, 0, 0). With the seam off the edge (hint (0, 1, 0) or (0, -1, 0)) the pin builds 26.194349677 and 26.219907078 (10 faces, not 11: a's wall is no longer split). scx reads the split run at its middle and builds the seam-free body for every hint: 26.194349677 and 26.219907080, within 2e-9 of the pin's seam-free body.
- Fifth input (row PF5799, 12-19): the same joint with b of radius 0.75 (three joint edges: a's wall, and a's end disc split in two at y = 0), chamfered 0.05 and 0.1. At a's rim corners the two chamfers share b's wall, whose corner there is concave, so both kernels take the pin's concave corner (`adjust_concave_corner_topology`, `calc_nx2_vert_fillet_x_fillet`). Every generator of b crosses the joint, so b's seam always splits a run: the disc run's half at y = 0 with b's frame x hint (1, 0, 0) or (-1, 0, 0), a's wall run with (0, 1, 0). Truth: each run read once at its middle, in the plane y = 0, where both faces' sections are lines, so the offsets are d tan 60 on the disc run and d tan 75 on a's wall run; the corners then solve from the two balls' centre curves alone (Newton): at 0.05 the disc chamfer's side rail meets the wall chamfer at x = (3, ±0.532085, 1.036585) and the rails on b's wall cross at c = (3.054622, ±0.505650, 1.123985); at 0.1 x = (3, ±0.630389, 1.053234), c = (3.119048, ±0.585259, 1.259216). solidcore (a04dce878a, probe): 22.695250 (hint (1, 0, 0)), 22.674698 ((-1, 0, 0)), 22.665947 ((0, 1, 0)) at 0.05; 22.753979, 22.706752, 22.682394 at 0.1. With the disc run read at its half's middle instead, the same solve gives the pin's corner at (1, 0, 0), x = (3, 0.53192, 1.03763) and c = (3.05385, 0.50587, 1.12377), as its body has it (3, 0.5319, 1.0376) and (3.0538, 0.5059, 1.1238). scx (row PF5799): 22.695292361 at 0.05 and 22.754195042 at 0.1 at all three seams in Prove (Sample within 4e-7 and 6e-7), its corners at the solve's within 1e-6 in Prove and 4e-6 in Sample, Full-clean (`a_leaning_joint_chamfered_into_the_end_disc_s_rim_corner_is_the_fixed_offset_body`).
- Evidence: research 88, "PF2953 (a) as found" and "PF2971 as built".
- Seen: current pin.

### `blend-end-wall-by-order-round-the-vertex`

**Where a blend ends at two walls, the wall it ends on depends on the order of the edges round the vertex, so a body and its mirror image differ.**

- Input: the body of `report-chamfer-slanted-side-front-upright-corner`, a slab whose leaning front (5 back over 20 up) and 4 x 4 top chamfer meet in an edge that ends at the corner (10, -7.9, 29) of an upright, where the upright's walls x = 10 and y = -7.9 meet. The edge is chamfered by 1 or rounded by 1, as the body is, turned by 90° about z, tilted, and mirrored in x or in y.
- Truth: mirroring a body mirrors its blend, so the volume cannot change. With the blend ended on x = 10, the wall nearer square to the edge, it is 32611.2 less the section's area times the edge's length `L = 4 √(2 + 1/16)`, and with `cos θ = (5/√425)/√2`, θ the angle between the two faces' normals, the section is `sin θ / 2` for the chamfer and `tan(θ/2) - θ/2` for the round: 32608.37027334515 and 32610.385777676845.
- solidcore, chamfer: 32608.370273345146 as it is, turned and tilted; refused (status 1001) mirrored in x or in y.
- solidcore, round: 32610.385777676842 as it is, 32610.485429176617 mirrored in y, 1.0e-1 mm³ more. It ends that one on the wall y = -7.9. With neither side edge lying along the other's wall, its rule (`finish_nx1_end`) takes the first of the two in the order round the vertex, and its test for the squarer wall (`squarest_end_face`) is not asked.
- A second body, the side leaning the other way: a slab whose back side leans in by 1 in 4 under its top edge, the same 4 x 4 top chamfer and an upright flush with the top edge, volume 35400.533333333. Its edge at the corner (10, 17.9, 29) is chamfered by `d`. Ended on x = 10, the volume is 35399.825902 at 0.5, 35397.703607 at 1 and 35389.214427 at 2. solidcore gives exactly these for the body mirrored in x or in y. As it is, and turned by 180° about z, it gives 35399.904567 at 0.5, 0.079 mm³ more (it ends on y = 17.9), and refuses 1 and 2 (status 1001).
- A third body, #25137's: `chamfered_notch(4.8)` (crates/scx-blend/tests/pin_fixes_ng11.rs), whose side chamfer's lower edge at x = ∓2.4, z = 23 is rounded alone. At the notch's inner corner the side and back chamfers, the notch side and the back wall meet, and neither side edge lies along the other's end face. Ended on the back wall y = 17.6, the squarer face, the round takes `2.4 A - W` (its section `A` over the edge and one end's give-back `W`): 0.0382528 at 0.5, 0.1513189 at 1 and 0.4815016 at 1.8. It builds valid at 2 (0.5917391) and 2.1 (0.6509000). solidcore gives exactly these on the x = 2.4 side (a run of the pin on both sides). On the x = -2.4 side it ends on the back chamfer, carried on below the edge across the wall, and takes 0.0370909, 0.1420243 and 0.4272955. There its rails cross from r = 2.4 / (√5 - 1) = 1.9416, so R2 and R2.1 are refused `TooLarge` (`CornersTakeWholeEdge`), naming 1.9016408 (pin #25137, `rail_ends_cross_fit`). scx needs neither that refusal nor its fit: on the squarer wall the rails do not cross.
- The second body's edge rounded by 1 instead, the top cut back to a 4-deep drop (row PF1984): ended on x = 10, the squarer wall, the round takes the prism between x = 10 and x = 14, 0.814222323155. solidcore ends it on y = 17.9, run on past x = 10 to x = 8.83 and cut by that plane carried down below the top: it takes 0.714570823 and keeps the round's part on the near side of y = 17.9, so a square edge stays along the chamfer from the corner to (13.416, 17.9, 25.584), 4.8 of the edge's 5.74 (probe at 303f928276). scx takes the prism (`short_end.rs`, `a_back_leaning_in_ends_its_round_on_the_squarer_wall`).
- scx: the truth for both bodies in every position. It ends on the squarer wall. That rule is scx's own, not solidcore's. Two walls equally square both cut the blend.
- Evidence: `crates/scx-blend/tests/cap_on_end_face.rs`, `crates/scx-blend/tests/short_end.rs` (`either_side_of_an_upright_side`), `crates/scx-blend/tests/pin_fixes_ng11.rs` (`a_round_on_a_notch_sides_chamfered_lower_edge_ends_on_the_squarer_wall_either_side`); research 88, "PF922 as built" and "ledger-blend-1 slice 2".
- Seen: current pin.

### `turned-back-end-by-curve-kind`

**Where a convex round's rail runs past its end face's edge into a lobe of its face under a face the end face runs on into smoothly, whether the end is cut on the end face's plane or carried across that face depends on the curve kind of the face's edge at the end, not on the geometry.**

- Input: #3462's slot beside a rounded riser (`crates/scx-blend/tests/end_short_of_face.rs`): a 16 x 5 x 8 box with a 3 x 5 x 2.5 riser whose foot is rounded 2 (concave), and a slot whose wall x = -10.4505 leaves a 0.4505 strip of top before that round. The slot wall's front edge is rounded `r` (convex). Past 0.4505 the front rail crosses the strip's front edge line past its end W = (-10, 48, 8), inside the front face's lobe under the foot round. #23834's rib (`tests/rib_top_round.rs`) is the same end.
- Truth: the strip and the foot round are one smooth surface at W, and a convex round takes material off up to the body's surface: its rail ends on the foot round's edge and its end is cut by the foot round and the strip in turn, taking the foot round's sliver above the round. 1.717029418 at r = 1 (the round's section (1 - pi/4) r^2 along the height 8, 1.716814693, and a sliver of 2.147e-4 by quadrature). A concave round adds material only up to the end face's plane (#15767's arm, `tests/arm_foot_corner.rs`).
- solidcore: tries its #15767 end (`rail_passes_side_edge_end`) first, which cuts on the end face's plane. It applies only where it proves every edge of the face clear of the segment from W to the rail's end, and it proves only lines and B-splines. Here the front face's edge at W is the foot round's arc, a circle, so it is not proved, and the pin carries the cut across the foot round (#23834): the truth. Where that edge is a B-spline (a plane-torus intersection), the same convex end would be proved clear and cut on the plane instead, leaving the sliver (read from the code; no such case is recorded).
- scx: decides by geometry (row `PF1863`, `scx_blend::turned_back::end_face_runs_on`): a convex round that is not a chamfer, whose end face runs on into the face beyond within the kernel's angle tolerance at W, carries the cut across it for every curve kind; otherwise the plane cut (`crate::turned_back`). It matches the pin on #3462 and #23834.
- Evidence: `crates/scx-blend/tests/end_short_of_face.rs`, `crates/scx-blend/tests/rib_top_round.rs`; the pin's `blend_room.rs` #3462 and `blend.rs` #23834 tests and `tangent_rollover.rs` #15767 tests; research 88, "ledger-blend-1 slice 3" and "ledger-blend-7 slice 1".
- Seen: current pin.

### `unseeded-fit-names-less-than-it-builds`

**A lone round of a plate's side top edge past the plate's thickness is built at one size and refused at a larger one, the refusal naming a size below the one it built.**

- Input: pin #10843's plate (`crates/scx-blend/tests/overflow_first.rs`, `rounded_plate(1.1)`): a 60 x 40 plate 1.1 thick with corner arcs of radius 8. The front side's top edge alone (y = -20) is rounded `r`.
- Truth: the round runs on straight past both smooth vertices into the corners' cylinders and is cut at the plate's bottom. It takes the round's section at each y times the plate's length along x there: 14.732229049 at 1.2, 17.304625293 at 1.3 (a quadrature, `front_run_on`).
- solidcore: builds 1.2 (14.732229049). Refuses 1.3 `TooLarge` 1.09 (no `why`), a size below the 1.2 it builds.
- scx: builds both to the quadrature within 1e-8, and on to 2.
- Evidence: `a_plate_s_side_or_arc_alone_at_or_past_its_thickness_builds`; research 88, "ledger-blend-1 slice 6".
- Seen: current pin.

### `bands-past-the-other-edge-read-clear`

**Rounds of the two edges of one face, asked wider than the face, are refused naming no size, or a size that is itself refused.**

- Input: a 20 x 10 x 6 block with a slot 2 wide and 2 or 4 deep along y; both floor edges rounded `r` (concave). A 5 x 5 x 10 post, its four uprights rounded 6 (convex). (`crates/scx-blend/tests/sc_round_fit.rs`.)
- Truth: the floor's bands meet when each is half the floor wide, at `r` = 1; the post's at half its side, 2.5. At those sizes both build (the slot 1164.292036732 at depth 2, 1200 - 20 d + 20 (1 - pi/4) r^2; the post 196.349540849, pi 2.5^2 10). Past them each band runs over the other edge, so the largest size that builds one round after the other is 1 or 2.5.
- solidcore: its `bands_meet_at` reads a station clear where the other round's ball through its foot would sit past the other edge (its search finds no ball there), so past the face's width the bands never meet. The slot at depth 2 is refused naming no size at 2, and naming 2 at 2.5; 2 is then refused naming nothing. At depth 4, 2 names nothing and 3 names 2. From 1 to 2 it names 1. The post at 6 fails inside SMLib (status 1001); at 5 it is refused naming nothing; at 3 it names 2.5.
- scx: reads such a station as met (its foot is past the other face by the ball's gap, `fit::ball_gap`), so the bands meet at the face's half width and every size past it names 1 or 2.5, each building (row `PF4208`).
- Also: a 3 x 3 post rounded 6 on its four uprights builds in the pin at 23.452827706, though no ball of 6 rolls on a 3-wide face (scx names 1.5). Not traced.
- Evidence: the pin through SolidCraft's kernel adapter at the current pin, one call per process; research 88, "PF4208/PF4209 as built".
- Seen: current pin.

### `blend-end-through-a-hollow-crosses-itself`

**A chamfer that ends across a closed hollow leaves the hollow whole, so the body crosses itself.**

- Input: the body of `blend-end-wall-by-order-round-the-vertex` with a closed hollow, the box from (9.9, -7.8, 28.5) to (10.1, -7.6, 28.7), inside the corner the chamfer cuts. The wall the chamfer ends on, x = 10, runs through the middle of the hollow. The edge is chamfered by 1.5.
- Truth: the chamfer opens the hollow's half beyond x = 10. It takes 6.366884973415 (a prism between two planes) less that half's 0.004 off 32611.192: 32604.829115026585.
- solidcore: 32604.825115026582. The hollow's own faces are unchanged and stand partly outside the solid. The same at 3.
- scx: refuses (`geom_end_plane`).
- Evidence: `crates/scx-blend/tests/cap_on_end_face.rs`; research 88, "PF922 as built".
- Seen: current pin.

### `blend-split-spoke-caps-by-body-history`

**Two rounds ending apart at an opening's corner get other faces, or a refusal, when the same body was read back from its record.**

- Input: the pin's post-foot plate (`post_foot_blends_stop_at_a_through_cut_corner`, `post_foot_blends_at_a_triangular_opening`): a post on a plate, a square or right-triangular opening through the plate at the post's corner, the two foot edges that end at the opening rounded or chamfered together by a size short of 5, so that each floor spoke ends inside the opening's rim edge. Each body once as the pin's Booleans leave it and once written to its record and read back.
- Truth: the two bodies are the same shape (same faces, same volume), so their blends are one shape: the plate and post less the opening, with the section along both 10-long foot edges (for the triangle at 4.2: 13126.4 chamfered, 13025.711527953381 rounded). Each cap is flush with the opening's wall across it, so the cap and the wall are one plane.
- solidcore, read back: the closed-form volume, both caps in their walls, the vertex between the walls gone: square 15/39/25 (faces/edges/vertices) at 2, 3, 4.2 and 4.99; triangle 14/36/23 at the same sizes.
- solidcore, as its Booleans leave it: square 16/41/26 at 2 and 4.2, the first cap a face of its own beside its wall, the same volume; triangle refused (`CornerUnsupported`) at 4.2.
- scx: both caps in their walls (the read-back answer) and the closed-form volume for both orders of the edges; one body, so one answer.
- Evidence: `crates/scx-blend/tests/separate_ends.rs` (`caps_on_split_spokes_are_both_built_into_their_walls`); research 88, "PF1018 as built".
- Seen: current pin.

### `blend-separate-ends-turned-fit-short`

**Two foot blends ending apart at an opening's corner fit a little short of the rim once the body is turned off the world axes.**

- Input: the pin's post-foot plate with its square opening (a 10 x 10 post on a 50 x 50 x 4 plate, a 5 x 5 opening through the plate at the post's corner), turned 30 degrees about z. The two foot edges are rounded or chamfered together.
- Truth: turning changes nothing. The largest size is the rim's length, 5. A chamfer of 5 is 13150 and a round of 2 is 12917.168146928.
- solidcore, square: round 2 at 12917.168146928205, chamfer 5 at 13150, and asked 6, `TooLarge` naming 5.
- solidcore, turned: round 2 at 12917.168146928208. Chamfer 5 is refused, and asked 6, round or chamfer, `TooLarge` names 4.99994 (`RailLeavesFace`). Its exact read of the corner's vertices (`resolved_vertex`, #21240) takes only planes square to a world axis. The turned body goes to the placed-polygon path, which loses 6e-5.
- scx: reads every face in the sweep's own frame with the body's tolerances. Turned, it builds as square: chamfer 5 and round 2 at the closed form, and asked 6, it names 5 to 1e-9.
- Evidence: `crates/scx-blend/tests/separate_ends.rs` (`a_turned_post_foot_blends_as_the_square_one`); research 88, "blend-corners3 port slice 2 as built".
- Seen: current pin.

### `near-tangent-boolean-wrong-solid`

**Booleans of bodies that almost touch give a wrong volume or area.**

- Input: 12 near-tangent families, among them small cubes, a cylinder raised or slid by about 1.5e-5, two boxes a hair apart, and grazing cylinders; also the union of two micron-sized balls.
- Truth: closed-form volumes and areas.
- solidcore: the small-cube family is off by 1e-2 to 1 in volume. The raised and slid cylinders are off by 4e-3 to 2e-2 in area, the grazing cylinders by 1e-5, and the micron balls by 5e-6.
- scx: right on these. The thin lens, the one exception, has [its own entry](#thin-lens-intersection-empty).
- Evidence: research 74 §75.2 and §75.3 (case by case).
- Seen: earlier pin.

### `near-parallel-boxes-union-and-intersection-swapped`

**Two boxes a few microradians apart get a union smaller than either and an intersection bigger than either.**

- Input: two boxes of 4.565119349038742 x 9.907169657794112 x 2.600177689307876. One stands in the world frame. The other's corner is at (3.836136085189068e-5, -2.4741115411508474e-5, 2.6918562464617324e-5), its x axis is (0.9999999999717433, 7.083279657678758e-6, 2.51805193544373e-6), its y axis (-7.083263052395317e-6, 0.9999999999531703, -6.594443218241515e-6), and its z axis their cross product.
- Truth: exact rational arithmetic on the twelve planes. Each box holds 117.599307364931, the intersection 117.598002851733 and the union 117.600611878130.
- solidcore: the union comes back as 117.598002851733 with 12 faces and the intersection as 117.600611878148 with 28, in both orders, and its own check passes both. One difference holds 0.001304513217, which is right, and the other is refused (status 1001).
- scx: refuses all of them (`LooseSection`).
- Evidence: research 88, "PF940 as built".
- Seen: current pin.

### `crossed-cylinders-near-miss-seam-check-fails`

**Two equal cylinders whose axes cross 1.2e-5 apart give an intersection and differences that fail solidcore's own check.**

- Input: two capped cylinders of radius 3.663962852026617 and length four times that, one along x centred at the origin, the other along y centred at (0, 0, 1.243810145078653e-5). This is `near-steinmetz-e1b24bcd75f17656` in the brep-conformance suite.
- Truth: the intersection's volume, 262.332388443124, by integrating its square sections, and its area, 214.793980491802, by integrating each wall's width inside the other cylinder. Both are independent of either kernel.
- solidcore: all seven results have the right volume to 2.5e-10, and the areas are within 4e-6. The union is valid both ways. The intersection both ways, the moved intersection and both differences fail its check: `SmFace::Test` #36, "Face Near missing Seam".
- scx: builds all seven with the right volume to 1.7e-10, and the areas are within 6.1e-6. Its check finds nothing wrong. Two radial-order pieces at the near-tangent places are left undecided because the piece limit runs out.
- Evidence: `crates/scx-boolean/tests/crossed_cylinders.rs`, `equal_cylinders_whose_axes_just_miss`; research 88, "PF943 as built".
- Seen: current pin.

### `thin-lens-intersection-empty`

**The intersection of two balls that barely overlap comes back empty.**

- Input: two balls of radius 5 overlapping by 1e-6.
- Truth: a lens of volume 7.853981e-12 and area 3.141593e-5 (closed form).
- solidcore: an empty result, reported as success.
- scx: empty too, but named: a `FeatureRemoved` warning and a removal record whose bound covers the lens (Brett 12-12, "sub-resolution geometry is gone", PF3173). The pin's fault left is only that it says nothing.
- Evidence: `crates/scx-boolean/tests/thin_lens.rs`; research 74 §75.3 and §77; research 88, "PF3173 thin-res-2 as built".
- Same class (PF1115, 12-05): the #25023 notch (a torus of radii 1.8 and 0.6 less an r 0.07 notch whose wall crosses the seam meridian at d = 1e-6 and 5e-6, the meridian 8.93e-6 off the wall between its crossings). solidcore builds the closed form (three faces, its check passes). Not this class after all (PF3419, 12-12): a seam bounds no material, so the strip beside it is no sliver; scx now ends the section where it leaves the seam, a point of its own (`edge_end`), and builds the closed form too. Evidence: `crates/scx-boolean/tests/seam_hair.rs`.
- Same class (PF2681, 12-06): a radius 3 pin through a radius 3 hole in a 5 deep plate, its axis 1e-7 to 1e-5 off the hole's. The truth is a crescent at most that wide, `5 (pi r^2 - lens)`, 3e-6 to 3e-4 mm³. solidcore returns an empty common part. scx returns it empty too, named and recorded over the crescent (PF3173), and still refuses at the zone itself. `scx_boolean::interference` answers Touch below the zone. Evidence: `crates/scx-boolean/tests/pin_in_hole.rs`.
- Same class (PF3269, PF3270, 12-13): a pin (radius 0.07) hanging under a block's face, its cap tilted 1e-4 or 2e-4, intersected. Where the cap's rim reaches under the resolution into the block (`d` 2.9e-6 and 3e-6 at 1e-4, `d` -8e-6 at 2e-4), the pin answers empty with the block first and refuses `Status(1001)` with the pin first; scx is gone in both orders, named and recorded. Past the resolution (`d` 3.1e-6 at 1e-4, the rim 1.01e-5 in; `d` -2e-6 at 2e-4, 1.2e-5 in) the pin still answers empty or 1001. scx builds the lump at its closed form at -2e-6 in both orders; at 3.1e-6 it builds the part past the resolution, the same in both orders, and records the rest as removed. Evidence: `crates/scx-boolean/tests/thin_intersect.rs`; research 88, "PF3269/PF3270 thin-lens-1 as built".
- Same class, widened (PF3832, 12-13): the same pin, block 4 x 4 x 1, its rim past the resolution: at tilt 1e-4 `d` 3.01e-6 to 8e-6 (the rim 1.001e-5 to 1.5e-5 in), at 1.4e-4 `d` 2.5e-7 to 7e-6, at 2e-4 `d` -3.95e-6 to 6e-6. Truth: the lump past the chord where the cap crosses the face, `sin t` times the disc segment's first moment about the chord (closed form, `cap_lump`). The pin (ba1011fe0d release probe, one call per process) answers empty with the block first and `Status(1001)` with the pin first at every probed case (t 1e-4 `d` 3.1e-6 to 6e-6, t 1.4e-4 `d` 1e-6 to 7e-6, t 2e-4 `d` 4e-6 to 5e-6), and empty in both orders at t 2e-4 `d` 6e-6. scx builds the whole lump at its closed form (relative 5e-9 to 2e-8, the closed form's upright wall) in both orders with nothing recorded; the subtractions are the operands less exactly the lump, and the union the summed volume less it, its within-side gap closed and recorded. Under the resolution (the rim no more than 1e-5 in) the lump is gone as above. Evidence: `crates/scx-boolean/tests/thin_intersect.rs` (`a_pin_cap_whose_rim_reaches_a_hair_under_the_resolution_intersects_to_nothing`), `crates/scx-boolean/tests/near_touch_tilt.rs` (`a_cap_band_intersection_builds_the_whole_lump`); research 88, "PF3832 as built".
- Seen: earlier pin; current pin for PF2681 and PF3269/PF3270.

### `hair-apart-balls-whole-ball`

**Two balls whose centres are a hair past the resolution apart come back as one whole ball, or refused, or invalid.**

- Input: two balls of radius 5, A centred at (0, 0, 5), B at (0, d, 5), both with axis z and seam towards +x, at resolution 1e-5; d from 1e-6 to 1e-3, both operand orders.
- Truth: the lens `pi (4r + d) (2r - d)^2 / 12`, with union `2V - lens` and difference `V - lens`, `V = 523.5987755983`. At d 1.2e-5 that is U 523.5997180761 and I 523.5978331205; at 2e-5, U 523.6003463946 and I 523.5972048020.
- solidcore (ba1011fe0d, release probe of `solidcore_ops::boolean`, one call per process): at d up to 1e-5, U and I are the whole ball and S is empty (under the resolution, right). At 1.1e-5, all three are the whole ball in both orders (wrong; for S plainly, 523.6 where the truth is about 8.6e-4). At 1.2e-5, with A first, U, I and S are right and valid; with B first, U is right, I is the whole ball (wrong) and S fails with `Status(1001)` (re-probed 12-13, PF3617). At 1.6e-5 and 3e-5, all three are the whole ball (wrong, S included). At 2e-5 and 1e-3, all are right and valid. At 5e-5 and 1e-4, the volumes are right but `check` finds the bodies invalid.
- scx: no wrong body over the same sweep in eight seam frames (PF3559, PF3560: a section that holds a vertex of each operand at one place makes one merged point there, `pole_join`). In the seam frames whose seams cross the circle, U, I and S are built Full-clean at the closed form at 1.2e-5, 1.6e-5 and 2e-5. Where both seams run along the circle (the frame above), the op is refused `Defect(Trace)` (PF3599). Some mixed and aslant frames are refused by name (PF3600).
- Evidence: `crates/scx-boolean/tests/close_balls.rs` `balls_a_hair_past_the_resolution_join_their_poles_on_the_circle`; research 88, "PF3559, PF3560 (pole-imprint-1) as built".
- Seen: pin ba1011fe0d.

### `near-touch-union-two-lumps`

**The union of two balls that barely overlap comes back as two separate balls.**

- Input: two balls of radius 5, their centres `10 - o` apart, `o` = 1e-6, 5e-6 and 9e-6, united; and a ball of radius 5 sunk `o` into the top of a 20 x 20 x 10 block (its pole at the touch), united. Either order.
- Truth: one solid (closed form): the balls cross in a circle of radius `sqrt(5 o - o^2/4)`, 2.236e-3 at 1e-6, through which they are joined; the volume is two balls less the lens (`2 pi h^2 (3r - h) / 3`, `h = o / 2`).
- solidcore (ba1011fe0d, probe): two regions of solid, two shells, each a whole ball, volume 1047.1975511965975 (two balls), its own check valid. At `o` = 2e-5 it builds the one solid.
- scx: one solid, welded (W2-1, `scx_boolean::weld`): the touch is replaced by the closed curve where the two surfaces, each moved half the reach out of its material, cross, and the lens and crevice inside it are classified into the other operand. The volume is the exact union's within 1e-9 relative, the body clean under the full check and its contract. The weld's edge records a bound on the distance from its curve to each surface (half the reach plus the closed form's rounding; a bound, not a measure), so the result carries a band that deep round the neck. The crevice it closes is named by a `FeatureRemoved` (closed) warning on the welded faces and recorded as a removal of area at most `pi r_weld^2` with the bound area x resolution (PF2819 plan A). Welded only strictly under the resolution: at `o` equal to it (as in #21104, a cylinder sunk by the resolution on its seam) the touch is kept as before. A gap of `o`, or an exact touch, stays two solids. Line contacts: a cylinder lying along a plane within the resolution (an overlap up to it, an exact touch or a gap strictly under it), where the pin builds two lumps too (a cylinder of radius 5 and height 10 beside a block's face at gaps -1e-5 to 1e-5: three regions, volume 6785.398163397449, the two summed, probe at ba1011fe0d), is closed along the mouth where the surfaces part by the zone (PF2957): one solid, the crevice recorded `Closed`, the volume the exact union's plus at most the bound (`crates/scx-boolean/tests/line_join.rs`). Two cylinders along a line build as before (PF2995). Test: `crates/scx-boolean/tests/thin_lens.rs`, `a_union_overlapping_under_the_resolution_at_a_point_is_welded_into_one_solid`.
- scx where the weld's band cannot be held (PF3421, 12-14): a ball's seam grazing the weld's circle (the circle's stretch past the seam within the coincidence of it, `frac` 0.999 in `thin_lens::a_weld_grazing_a_seam_is_built_or_held_at_the_touch`) keeps the touch, two solids meeting at the point as the pin builds them (probe at ba1011fe0d: two regions, volume 1047.197551196598), now with a `FeatureRemoved` (collapsed) warning and a removal record whose bound holds the lens; it was refused. Two balls whose seams are turned less than the reach apart at the weld (alpha 1e-4 to 1e-3) are welded, one solid, the circle's short piece between the seams gone into one point and recorded; the pin builds two solids there too. A weld clipped by its face's extent at a block's square edge (a right dihedral: a ball's touch a few thousandths from a block's top edge, or on a block's edge) is built across the edge, one solid, named and recorded (PF4075, `thin_lens::a_weld_clipped_by_its_face_closes_across_the_edge`); a convex edge at any other angle is still refused by name (PF4147), as are other clips (PF3939).
- Evidence: research 88, "W2-1 as built"; "PF3421 thin-res-6 slice 1 as built".
- Seen: current pin.

### `shelf-gap-merged-past-tolerance`

**A union closes a gap, or drops a step's riser, up to 2e-5, twice the coincidence tolerance.**

- Input: a shelf shifted by `d` from a pocket wall, `d` from 1.01e-5 to 2e-5.
- Truth: volume `3968 − 36d`, with the gap left open.
- solidcore: volume 3968 at every probed `d` up to 2e-5, and the right volume at 2.01e-5. At exactly 2e-5 it refuses (status 1001) with the operands swapped, and in both orders when turned in space. Pin 5f720d856c: 3968 (16 faces) at 1.5e-5 and 1.99e-5, `3968 − 36d` (15 faces) at 2.01e-5.
- scx: keeps the gap: 15 faces, 36 edges, 24 vertices.
- Second input (PF5309): a slab 20 x 20 x 10 with two bosses on it side by side, 2 x 2 x 2 and 2 x 2 x (2 + `s`), united in either order; and the two bosses alone.
- Truth: a step of `s` with its riser: volume `4016 + 4s`, area `1624 + 8s` (the bosses alone `16 + 4s`, `40 + 8s`). At or past the resolution (1e-5) nothing is removed, so the riser stays.
- solidcore (pin 5f720d856c): for `s` from 0.5 to 2.0 zones it joins the tops: 12 faces, 27 edges, 18 vertices, valid by its own check, volume `4016 + 4s` but area `1624 + 6s`: the riser (area `2s`) is left out and the tops share one edge lying `s` off the low top. From 2.01 zones it builds the step (13, 30, 20). The bosses alone: 7 faces to 2.0 zones, 8 from 2.01. Cause: `coincident_line_edges` (boolean/topology_intersector/p2.rs) pairs line edges whose ends lie within `xsect_tol_3d_from_zones(zone1 + zone2)`, the sum of the two edges' zone tolerances, so two exact edges up to two zones apart become one; the same reach closes the shelf's gap.
- scx: the step past one zone with its riser, 13 faces, 30 edges, 20 vertices, volume and area at the closed forms (the bosses alone 8 faces); coincidence is read once at the document's resolution (`scx_num::units::coincident`, the larger of the resolution and the two accuracies), not their sum.
- Evidence: research 88, "PF48/PF49 as built"; scx-boolean `tests/zone_apart.rs` (`a_step_past_the_zone_keeps_its_riser`, `a_step_by_about_the_zone_keeps_no_vertex_inside_a_straight_run`), `tests/pf48_49.rs`; a pin probe of the same inputs; picture coord PF5309 `step_1_5_zones.png`.
- Row: none (scx right); PF5309 decided it.
- Seen: pin 5f720d856c.

### `round-just-past-a-split-leaves-gaps`

**A round whose contact lies just past a straight split of its cylinder gives an invalid body.**

- Input: the plate and cylinder of #15934 (a plate 20 x 6 x 11 at y from 4 to 10, a cylinder of radius 5 about the origin), the corner at (3, 4) rounded 2.5, with the cylinder's split 2.5e-5 or 5e-5 from the ball's contact line.
- Truth: volume 2174.948769105242 (closed form), in a valid body, wherever the split is.
- solidcore: that volume, in a body with 5 and 7 failures in its own check: gaps of 2.49e-5 and 4.99e-5 between edges and vertices, where the tolerance is 2e-5. The check also finds 1 failure with the split 1.5e-5 from the contact, and 2 with it 1e-5 short of it. It passes with the split on the contact, 1e-5 past it, and from 1e-4 on.
- scx: the volume, in a valid body, for a split more than the tolerance past. A split nearer than that is refused.
- Evidence: `crates/scx-blend/tests/past_split.rs`, `a_split_at_the_contact_is_refused`; research 88, "PF899a as built".
- Seen: current pin.

### `grazing-drill-first-invalid`

**A drill that grazes a rim gives an invalid body when it is the first operand.**

- Input: a ball of radius 2 cut flat at z = 1.2, and a drill of radius 0.19 whose wall passes the seam vertex of the cut's rim by 0.5e-5 to 1.5e-5. The drill is the first operand of the union, the common part or the cut.
- Truth: the closed-form volume, in a valid body. The ball-first union and common part are the same solids.
- solidcore: the right volume, in a body with 3 failures in its own check, upright and turned. With the ball first the same solid passes.
- scx: exact and valid, but for the refusals at one resolution (PF605).
- Evidence: research 88, "PF605, the design to start from".
- Seen: current pin.

### `turned-step-union-invalid`

**A union with a step of 2e-5 in a turned frame gives an invalid body.**

- Input: a 20 x 20 x 10 block with two 2 x 2 bosses side by side, 2 and 2.00002 tall, all turned about a skew axis before the unions, the block first.
- Truth: volume 4016.00008, 13 faces, 30 edges, 20 vertices.
- solidcore: the right volume with 13 faces, 28 edges and 18 vertices, and 3 failures in its own check. Every shell of it is refused (`Argument`). Upright, or with the operands swapped, it is valid.
- scx: the exact solid in both frames and both orders.
- Evidence: research 88, "PF605, the design to start from".
- Seen: current pin.

### `wall-chamfer-hair-gap-invalid`

**A chamfer that leaves a 3e-5 gap to the next wall gives an invalid body.**

- Input: a wall chamfer ending 3e-5 short of its neighbour.
- Truth: the closed-form solid with the thin strip left.
- solidcore: a body its own check rejects.
- scx: the exact solid.
- Evidence: research 80, "BL59 as built".
- Seen: earlier pin.

### `as-wide-rim-chamfer-just-past-edge-invalid`

**A chamfer on a sloped basin's rim, 5e-5 wider than the rim, gives an invalid body.**

- Input: the case `1080-chamfer-sloped-basin-1-mm-rim-as-wide-as-the-rim` (a slab less a degree-1 loft, rim from (20, 1) to (80, 50) at z = 30), with the chamfer's leg 1 + 5e-5 in place of 1.
- Truth: the exact chamfer runs 5e-5 past the rim's front edge, so the old front edge is cut and a short notch, about 2.4e-5 long, is left at each end (x = 20 and x = 80, y = 0): 12 faces, 30 edges and 20 vertices, volume 144511.66879247606. The volume falls smoothly with the leg, about 4.324e-4 for each 1e-5 (scx's figures at 3e-5, 4e-5, 5e-5 and 1e-4), and solidcore's own volumes at 3e-5 and 4e-5 agree with scx's to 3e-8. At 1e-3 scx and solidcore give the same body to every printed digit.
- solidcore: 16 faces, 37 edges and 23 vertices, volume 144511.66879247103, and its own check fails. At legs 1 + 4.9e-5 and below it keeps the old front edge within its body tolerance of 2e-5 and gives 12, 28, 18, valid; at 1 + 1e-4 it refuses (NoRoom); at 1 + 1e-3 it gives the truth.
- Cause: not traced. At 5e-5 the front edge lies 1.97e-5 from the chamfer's plane, just inside the 2e-5 tolerance, so it is likely the switch between keeping the edge and cutting it.
- scx: the truth.
- Evidence: research 88, "PF838b as built".
- Seen: current pin.

### `round-over-a-crease-gets-a-sliver-face`

**A round that ends across the crease of two others gets an extra two-edged face, and the body is invalid.**

- Input: a box 60 x 40 x 20, its top edge at y = 40 rounded by 5, then its top edge at x = 60 by 3, then the upright edge at (60, 40) by r, with r from 0.4257 to 0.427.
- Truth: 9 faces, 21 edges and 14 vertices. The round ends across the two top rounds, and the crease between them meets it once on its way. What comes off is 0.618223212 at r = 0.426 and 0.621168661 at 0.427, by two independent integrals (one over the plan, one over the height) that agree to 1e-9.
- solidcore: 10 faces, 23 edges and 15 vertices. The tenth face has two edges, both between the point where the crease crosses the round, (59.99998, 39.57797, 17.01053) at r = 0.426, and the point where it passes y = 40 - r, 0.0098 further on. Its own check fails with one fault, `Loop Orientation: Face Loop has bad orientation`. The volume is right to 1e-9. At r = 0.4256 and below (down to 0.41752) the body is 9, 23, 16 and valid, and from 0.4271 up it is 9, 21, 14 and valid.
- Cause: not traced. Its end is cut by the global merge, which intersects the round's sheet with the whole body.
- scx: the truth.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `an_upright_round_runs_on_into_the_top_round`; research 88, "PF947 as built".
- Seen: current pin.

### `boss-on-chamfered-corner-dropped`

**Chamfering a corner that a boss stands on removes the boss without a word.**

- Input: a block 20 × 20 × 10 with a boss 1 × 1 × 5 on its top, from (0.5, 0.5) to (1.5, 1.5). The upright edge at (0, 0) is chamfered by 5.
- Truth: the chamfer takes the prism under the line x + y = 5, volume 125, and nothing above the top. The boss, volume 5, then stands on nothing: the answer is two solids of 3880 in all, or a refusal.
- solidcore: the chamfered block alone (7 faces, 15 edges, 10 vertices), with no boss and no error.
- scx: refuses (`RollWhy::Loose`).
- Evidence: `crates/scx-blend/tests/end_section.rs`, `a_boss_only_on_the_corner_is_refused`; research 88, "PF819 as built".
- Seen: current pin.

### `pocket-corner-on-chamfer-line-non-manifold`

**A chamfer whose face reaches a pocket's corner gives a body that touches itself along an edge.**

- Input: a block 20 × 20 × 10 with a pocket 4 × 4 in its top, 5 deep, from (2.5, 2.5). The upright edge at (0, 0) is chamfered by 5.
- Truth: the chamfer's plane x + y = 5 holds the pocket's upright edge at (2.5, 2.5), z from 5 to 10. The material beside that edge has no thickness there, so four faces meet along it and no manifold solid exists.
- solidcore: a body of 12 faces, 28 edges and 18 vertices, with the pocket's edge lying loose in the chamfer's face, and no error. A pocket that crosses the line is refused as too large.
- scx: refuses as `RollWhy::Blocked` at every depth (until PF902 the trim's Boolean could not place the pocket's upright edge when the pocket was half as deep as the edge is long).
- Evidence: `crates/scx-blend/tests/end_section.rs`, `a_chamfer_that_opens_a_pocket_is_refused`; research 88, "PF819 as built".
- Seen: current pin.

### `body-minus-itself-is-invalid-empty`

**Subtracting a body from itself gives a body solidcore's own check rejects.**

- Input: a block minus the same block, and a cylinder minus the same cylinder.
- Truth: the empty set.
- solidcore: an empty body for which its `is_manifold_solid` is false.
- scx: a valid empty result.
- Evidence: `pin_defects::slice`, recipes `block-minus-itself` and `cylinder-minus-itself`; research 72 §14.13.
- Seen: current pin.

### `point-in-solid-wrong-near-boundary`

**Points clearly outside a solid, but close to it, are called inside.**

- Input: 37 of the 68 T12 recipes, each asked about some 1,300 points. `c` is the resolution.
- Truth: the recipe's exact point test. Only points certain to be on one side count.
- solidcore: 4 to 52 points per recipe on the wrong side, all within 1.5·√3·`c` of the boundary. Most lie 2`c` outside a face and are called in.
- scx: right on all of them.
- Evidence: `pin_defects::slice` (its `Classification` findings); research 72 §14.13.
- Seen: current pin.

### `loft-sheet-crosses-itself`

**A lofted sheet whose sections run against each other is built as a face that crosses itself.**

- Input: `loft_sheet` at degree 1 through the line from (0, 0, 0) to (10, 0, 0) and the line from (10, 0, 5) to (0, 0, 5).
- Truth: the sheet is flat and shaped like a bow tie. Its rulings all pass through (5, 0, 2.5), so it is no face, and its signed area is 0.
- solidcore: returns a body of one face with an area of 7e-15. Its own check finds two faults in it.
- scx: refuses it (`LoftRefusal::Folded`).
- Evidence: `scx-make/tests/loft_sheet.rs::bad_sections_are_refused`; research 88, "PF123 slice 1 as built".
- Seen: current pin.

### `slid-edge-self-crossing-unchecked`

**An edge slid along a direction it crosses itself along is built as a sheet that crosses itself.**

- Input: a wire of the cubic Bezier through the control points (0, 0, 0), (3, 3, 0), (-1, 3, 0), (2, 0, 0), slid 3 along +z (`non_manifold_sweep` with the edge selected, with and without merging).
- Truth: the curve's `y = 9 t (1 - t)` and `x = 9 t - 21 t^2 + 14 t^3` take the same values at the two parameters with `t (1 - t) = 1/7`, `t = (1 -+ sqrt(3/7)) / 2`, both at (1, 9/7). Seen along z the curve crosses itself there, so its extrusion crosses itself along the whole ruling x = 1, y = 9/7, z in [0, 3]: no face.
- solidcore (303f928276, probe by ledger-sweep-10): builds one face, and its own check at `CheckLevel::Level2` reports no failure. Cause: `check_curve_sweep` (`trans_sweep_geometry.rs`) asks only whether the curve's tangent lies along the slide anywhere; nothing asks whether the curve meets itself seen along the slide.
- scx: refuses it (`SweepSolidUnsupported::SlidEdge`): a slid edge is built only where it is proved one way across its chord, a convex chain of conics, or simple span by span seen along the slide (`sweep_selected::slid_form`).
- Evidence: `crates/scx-make/tests/sweep_selected.rs::a_wire_that_crosses_itself_seen_along_the_slide_is_named`; research 88, ledger-sweep-9 slice 2 and ledger-sweep-10 slice 1.
- Seen: current pin.

### `curved-face-slid-both-ways-unchecked`

**A curved face slid so that the slide crosses it one way on one part and the other way on another is built as an invalid body, or refused where a rim's tangent runs along the slide.**

- Input: `non_manifold_sweep` of a cylinder's whole wall (radius 2, height 4, axis z, `create_cylinder`) slid by (3, 1, 2); the same wall slid by (3, 0, 0), square to its axis; a sphere of radius 2 slid 3 up.
- Truth: the swept set is the union of what the face's two parts sweep, cut where `n . v` changes sign (its characteristic: here the two rulings square to the slide's part across the axis). With the body, the aslant slide fills `24 pi + 16 sqrt(10) - (2 / sqrt(10)) int_0^sqrt(10) L(s) ds` (about 112.80; `L` the area of the lens of two discs of radius 2 at distance `s`), and the slide square to the axis by `d` fills `h (pi R^2 + 2 R d)` (every height's section is the disc's stadium).
- solidcore (303f928276, probe by ledger-sweep-10): aslant it builds 17 faces from the face, its slid copy and its edges' walls without cutting the face, volume 50.2655 (the cylinder's own), and its own `CheckLevel::Level2` check reports 18 failures. Square to the axis and the sphere slid up it refuses `CurveTangentToSweep` (a rim circle's, or the seam's, tangent lies along the slide), though the swept set is plain.
- scx: a face on a cylinder, cone or sphere not proved one way is cut on its characteristic and each way's pieces sweep their own solid, kept as overlapping cells with the body (`sweep_selected::cut_pieces`): the cylinder and the frustum slid square to their axes build at the closed forms, and so does the cylinder slid aslant (PF2021: 112.80170636, the closed form to 1e-14; its rims' oblique extrusions are met in closed form). Where a piece's wall would be another procedural or NURBS surface (a cone's rims slid aslant), and a face with a pole (the sphere), it refuses `SweepSolidUnsupported::CurvedSlide` before building anything.
- Evidence: `crates/scx-make/tests/sweep_selected.rs::a_curved_face_slid_across_its_axis_is_cut_on_its_silhouette`, `a_cylinder_wall_slid_aslant_is_its_closed_form`; research 88, ledger-sweep-11 slice 1, ledger-sweep-13 slice 1.
- Seen: current pin.

### `turned-side-wall-left-unswept`

**A box's side wall turned one way about an axis off its plane is built with the box's own volume and fails solidcore's own check.**

- Input: `non_manifold_rotational_sweep` of the 10 mm cube's (`create_box` at the origin) side face `y = 10`, turned by -1 and by -2 rad (-57.2958 and -114.5916 degrees) about the line through (0, 5, -3) along x.
- Truth: about the axis the face is the segment `dy = 5`, `dz` from 3 to 13, at radii `sqrt(34)` to `sqrt(194)`. The crossing rate `(p - o) . (n x a) = -(z + 3)` keeps one sign over the face, so every point crosses its plane one way, and a negative turn carries it away from the cube: each radius sweeps an arc of `|t| r` once, and the union fills `1000 + 10 |t| (194 - 34) / 2 = 1000 + 800 |t|`, 1800 and 2600.
- solidcore (303f928276, pin probe by ledger-sweep-12): builds 17 faces, volume 1000.0 (the cube's own) at both turns, and its own `CheckLevel::Level2` check reports 4 failures.
- scx: builds the face, its turned copy and its edges' surfaces of revolution (`sweep_selected::turn_piece`, brepmake7 slice 2) at the closed form for both turns.
- Evidence: `crates/scx-make/tests/sweep_selected.rs::a_side_wall_turned_one_way_away_from_the_cube_fills_its_annular_sector`; research 88, ledger-sweep-12 slice 2.
- Seen: current pin.

### `loft-crosses-its-own-end`

**A loft whose second section is far to the side and close above the first comes out with its walls through its own end face.**

- Input: `loft` through squares, each (x, y, side, z) by its low corner. Three: (0,0,10,0), (8,1,8,2), (8,0,10,10), degree 2. Four: the same and (20,0,10,11), degree 3.
- solidcore: volumes 754.2556 and −864.1528. Its full check reports no failure on either.
- Truth, three squares: the walls dip to z = −0.0304, below the first square's plane, and come back up through that square. Every slice of the body is one or two squares, whose corners are polynomials. In all 39 slices taken between z = −0.030 and 0 the two outlines cross. scx's full check of the same body proves three walls through the end face, at least 0.374, 0.374 and 2.396 deep.
- Truth, four squares: scx's full check of the same body proves three walls through the first end face, at least 0.924, 0.924 and 3.827 deep, and two opposite walls through each other, at least 1.478 deep; four pairs of walls next to each other it leaves undecided. The slices agree, as samples: outlines cross in 39 of 39 below the first plane (down to z = −0.4605) and in 31 of 39 above the last (up to z = 13.884, the last square being at 11).
- Cause: `SectionPlanes::reach` keeps the chord-length skin when the skin at the planes' heights has control points farther out sideways, whether or not the first crosses itself.
- Fixed in pin 22ba5d37ce for the three squares (#29644): free ends whose chord-length net has an interior control row behind an end plane leave toward their neighbouring sections instead. At degree 3 the pin now has 750.2288720960278 for the three and 750.2288720960277 for them upside down, its check clean; the four still come out crossed, 880.13808610676, and its own `CheckLevel::All` now reports four edge/surface gaps of 0.018 against 1e-5. #15863's ovals at 4 off centre are fixed with it (16086.28851043646).
- scx: takes the same chord ends (PF4095). The three and the three upside down are the pin's to 1e-15, Full-clean and proved; the four are refused (`LoftRefusal::BackThroughEnd`): their walls rise above the last plane and come back down through the last square, which scx's full check of the built body proves (`FacesCross`, walls through the last cap and through each other). Evidence: `crates/scx-make/tests/loft_slab_tp.rs`, `lofts_that_would_cross_their_own_ends_leave_toward_their_neighbours`. Seen: four squares, current pin.

**Lofts whose sections go back down** (row PF964) cross their own ends the same way, and two come out inside out.

- Input: `loft` through circles on parallel planes, at least one plane at or below the one before: the eight such cases of the conformance suite's `invalid-calls`, 17eb9ab401c50c5b, be02ce1d3175b30b, 02d7c7e79581069e, a3310817e2a505b9, 6fefa8cf170fae92, 6ef578551aac7049, d25e408b3a5dad3a and 2247d636ea61bbf3. Also five squares, each (x, y, half side, height) of its centre: (0.0628, −3.5622, 2.3156, 0), (3.3121, −0.5796, 5.6389, 4.1540), (−0.0385, 2.0569, 5.2397, 5.4236), (1.1716, 1.6496, 2.1569, 1.2687), (3.4517, 1.6753, 5.1091, −2.0174), full digits in the test.
- solidcore: builds all nine, and its own check at `CheckLevel::All` reports no failure on any. Two are inside out: 6ef578551aac7049 has the volume −16.710409351422445 and d25e408b3a5dad3a −82.77350082159795. The squares have 234.6552.
- Truth: scx's full check proves faces crossing in 17eb9ab401c50c5b, be02ce1d3175b30b, 6ef578551aac7049, d25e408b3a5dad3a and 2247d636ea61bbf3, and folds in 17eb9ab401c50c5b, 6fefa8cf170fae92 and d25e408b3a5dad3a. 02d7c7e79581069e and a3310817e2a505b9 are good solids (their last step goes back inside the wall). The squares' shell is proved inside out by the plane of its lowest cap, which has the whole shell on one side, and its volume is +234.655 to within 0.002 by the quadrature: a shell that does not cross itself cannot be both.
- Cause: the loft turns no section round. Its walls follow the sections wherever they go, and the volume's sign is not looked at.
- scx: builds the circles with the same walls, right side out (6ef578551aac7049 encloses +16.710409351422445; the crossings stay, and the full check finds them), and refuses the squares by name (`loft_inside_out`) whichever way round it makes them. Evidence: `crates/scx-make/tests/loft_back.rs`. Current pin.

### `loft-shape-depends-on-place`

**A loft through a circle and squares has another shape when it is moved.**

- Input: `loft`, degree 2, through a square of half side 2, a circle of radius 2 in four quarter arcs 10 above it and a square of half side 6 another 6 above, with the first at z = 60, 0, −8, −16 and 1000.
- Truth: moving the sections moves the body, so its volume is one number.
- solidcore: 395.4360, 395.4360, 386.6919, 394.7064 and 378.0388.
- Cause: the chord lengths between sections are measured between control points in homogeneous coordinates (`dist_cpt_cpt_homo`). Where two sections' weights differ, that length changes with the distance from the origin.
- scx: measures between the points themselves, and has 391.0115763086 at all five. Evidence: `crates/scx-make/tests/loft_slab_tp.rs`, `a_loft_is_the_same_wherever_it_stands`; `loft_runs.rs`, `runs_of_other_weights_are_the_same_wherever_they_stand`. Current pin.

### `crease-read-at-three-parameters`

**A lofted sheet with a 20 degree crease is made one face, because the crease is looked for at three points.**

- Input: `loft_sheet` at degree 1 through four cubics with control points (0, 0), (3, a), (7, -a), (10, 0), a = 1, 4, 2 and 0, at heights 0, 3, 10 and 12.
- Truth: the sections lie at y = 3at(1 - t)(1 - 2t). At t = 1/4 the sheet rises by 0.28125 for each mm of height below the second section and falls by 0.0804 above it, so it turns by 20.3 degrees there. It turns by 11.1 degrees at the third.
- solidcore: one face over all four sections. `find_knots_by_max_continuity` compares the two sides at t = 0, 1/2 and 1, where every section has y = 0. The area is right (128.7141716583673).
- scx: three faces that meet at the creases, with the same area. `NurbsSurface::cuts` proves that the directions agree for every t, or cuts.
- Evidence: `scx-make/tests/loft_sheet.rs::free_form_sections_hold_the_pin_s_areas`.
- Seen: current pin.

### `loft-connector-no-edge-on-soft-column`

**A loft connector between two points of smooth sections gives no edge if the loft already pairs them.**

- Input: `match_loft_section_runs` and `loft_runs` of the closed Catmull-Rom spline through (20, 0), (12, 14), (-6, 16), (-18, 3), (-10, -13), (9, -12) and its copy at half size 10 above, each one drawn curve. Two connectors: the start of span 0 to the start of span 0, and the start of span 2 to the start of span 2.
- Truth: a connector is a point on every section the walls must join, and a vertex of its section that ends a run (the pin's own description). Two connectors on a smooth section make two walls.
- solidcore: one wall, whose one edge is at span 0. It still shows both connectors as edges. With the second connector's upper point moved by 0.0001 of its span there are two walls, with an edge along each connector.
- Cause: `match_runs` first matches without the connectors, and keeps that match if every connector runs through a column of its vertices (`matched_columns`). That counts columns inside a run, which are no edges.
- scx: two walls either way. Only an edge the loft already has makes a connector change nothing.
- Evidence: `scx-make/tests/loft_connectors.rs::a_connector_on_a_smooth_runs_vertex_is_an_edge`; research 88, "PF123 slice 3 as built".
- Seen: current pin.

### `loft-leave-creases-circles`

**An end angle or strength on a loft through circles creases its walls inside one face.**

- Input: `loft_leaving` of two circles of radius 0.8 at z = 0 and z = 2, both ends at -20 degrees and strength 1.2 (the mild loft of the pin's `a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused`).
- Truth: the loft is turned about the axis into itself, so its wall is a surface of revolution, smooth everywhere.
- solidcore: one wall face whose normals either side of each of the circle's double knots (u = 0.25, 0.5, 0.75) differ: by 0 on the sections, 0.055 rad at a tenth of the height and 0.18 rad (about 10 degrees) half way. Its check passes; it does not look for a crease inside a face.
- Cause: `turned_field` turns each control point's homogeneous field about the section's tangent at that point's own place. A quarter's middle point, its end and the next quarter's middle lie on one line in the circle, but their turned fields do not, so the derivative across the sections jumps at the knot.
- scx: the same surface (volume 2.9306740147105375 against the pin's 2.9306740147105366), kept for parity; `scx_check` reports the crease (`Crease`, Sampled). PF980 mends the field.
- Evidence: `scx-make/src/loft/leave.rs::a_leave_creases_a_circle_at_its_knots_as_the_pin_does`; research 88, "PF123 slice 4 as built".
- Seen: current pin.

### `kept-boss-below-support-plane-lost`

**A boss in a round's band that reaches below the plane it stands on is lost: the round is built as if it were not there.**

- Input: the 40 x 30 x 20 block with a hook on its top, the union of the boxes 18..22 x 3..5 x 20..25 (a post), 18..22 x -4..3.5 x 23..25 (an arm over the front) and 18..22 x -4..-2 x 15..23.5 (a drop in front of the front face, clear of it by 2, reaching 5 below the top); the front top edge rounded 8 (`solidcore_ops::blend::blend`, `Blend::Round`). The post's footprint lies in the round's band on the top (y 0..8).
- Truth: the block less its round (`24000 - 40 * 64 (1 - pi/4)`) plus the hook (160) plus the column between the top and the round under the post's footprint (`4 (16 - [w/2 sqrt(64 - w^2) + 32 asin(w/8)]` from 3 to 5, 8.833161858), a closed form: 23619.452460156.
- solidcore: builds a solid of 7 faces that its check passes, of volume 23450.619298297, which is the rounded block alone: the hook is gone. With the drop ending at z 21, above the top, it keeps the hook (23571.452460156, the closed form).
- scx: refuses it as `Consumed` (a boss is not kept where its faces reach below the support's plane), and keeps the hook ending above the plane at the closed form (`crates/scx-blend/tests/keep_features.rs`, `a_hook_reaching_below_its_support_s_plane_is_refused_not_lost`, `an_overhanging_hook_is_kept_whole`).
- Evidence: a run of the pin and research 88, "blend-session10 port slice 2 as built".
- Seen: current pin (`303f928276`).

### `law-round-on-closed-rim-invalid`

**A varying radius law round on a cylinder's closed rim gives a body that fails solidcore's own check and is far too small.**

- Input: a cylinder of radius 20 and height 10, its top rim (one closed edge) rounded by the cross-section radius law of degree 2, knots 0 0 0 1 1 1 and radii 3 4 3 from the rim's vertex at angle 0 (`solidcore_ops::blend::fillet_variable_from`); also with a hole or a boss of radius 0.5 about (0, 18) in the round's band.
- Truth: each section square to the rim lies in a plane through the axis, the spandrel of the law's radius `3 + 2 u (1 - u)` (`u` the angle over a turn) there, so the cylinder less its round is `4000 pi` less the spandrels turned about the axis at their centroids, angle by angle (Pappus): 12277.351955881 (Simpson's rule); with the hole or boss the column between the top and the round under the disc out or in (12276.021340752, 12279.162933405).
- solidcore: builds a body of 4 faces and volume 8432.345644218 in all three cases, which its check does not pass (`check(CheckLevel::All)` not valid).
- scx: the closed form to 1e-9, the feature kept (`crates/scx-blend/tests/keep_features.rs`, `features_in_a_rim_law_round_s_band_are_kept`).
- Evidence: a run of the pin and research 88, "blend-session10 port slice 1 as built".
- Seen: current pin (`303f928276`).

### `kept-hole-in-rim-band-loses-void`

**A hole kept in a rim round's band is built with the volume of the round without the hole.**

- Input: a cylinder of radius 20 and height 10 with a hole of radius 0.5 about (18.5, 0) from z = 8 up through its top, the top rim rounded 3 (the ring 17..20 of the top is the round's band, the hole's footprint 18..19 lies inside it).
- Truth: the cylinder less its rim round (the spandrel revolved about its centroid, Pappus) less the hole's part below the round's surface z = 7 + sqrt(9 - (rho - 17)^2), integrated over the hole's disc: 12330.552071411532.
- solidcore: builds a solid of 6 faces that its check passes, of volume 12331.793665161726, which is the rounded cylinder without the hole (12331.793665161722) to 4e-12, though the hole's wall and floor are among its faces.
- scx: keeps the hole (`R0` ∩ `B`), at the closed form to 1e-9 (`crates/scx-blend/tests/keep_features.rs`, `a_hole_in_a_rim_round_s_band_is_kept`).
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built".
- Seen: current pin.

### `concave-band-boss-lost`

**A boss standing in a concave round's band, taller than the round's fill, is lost.**

- Input: the 40 x 30 x 20 block with a step 40 x 10 x 10 on its front half; a boss of radius 0.5 and height 2 about (20, 12) on the top; the step's foot (y = 10, z = 20) rounded 3. The fill's surface over the boss is z = 23 - sqrt(9 - (13 - y)^2), at most 20.17, so the boss stands 1.8 through it.
- Truth: a concave round only adds material: the step, its fill (40 x the spandrel) and the boss's part above the fill, 28078.682879143245 (closed form, the fill over the boss's disc by Simpson's rule).
- solidcore: 28077.256661176911 with 9 faces, the step and its fill alone: the boss is gone. A hole of the same footprint under the fill is filled in, with the same volume.
- scx: keeps the boss (`R0` ∪ (`B` ∩ `C`)), at the closed form to 1e-9 (`crates/scx-blend/tests/keep_features.rs`, `a_boss_in_a_concave_round_s_band_stands_through_it`). A boss the fill covers in part stands through it by the same rule (ruled 12-05; `a_boss_the_concave_fill_covers_in_part_stands_through_it`, bosses about (20, 10.8) h 2 and (20, 10.6) h 1). The hole under the fill: [`concave-fill-hole-filled`](#concave-fill-hole-filled).
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built".
- Seen: current pin.

### `concave-fill-hole-filled`

**A hole under a concave round's fill is filled in.**

- Input: the 40 x 30 x 20 block with a step 40 x 10 x 10 on its front half; a hole of radius 0.5 about (20, 12) from z = 18 up through the top; the step's foot (y = 10, z = 20) rounded 3. The fill covers the band y 10..13 of the top, so it covers the hole's mouth.
- Truth: the round re-applied with the hole kept leaves either a closed cavity (the hole 2 deep under the fill, sealed) or no hole open to the outside; neither is the hole kept. The step and fill with the sealed hole is 28077.256661176911 - pi 0.25 2 = 28075.68586985; with the hole filled, 28077.256661176911.
- solidcore: 28077.256661176911 with 9 faces: the step and its fill alone, the hole's volume under the fill lost without a word.
- scx: refuses `Kept { SealedCut { edge, cut } }`, naming the asked edge and the hole's wall and floor (ruled 12-05: a sealed void is not the kept feature, and filling it loses the feature silently). `crates/scx-blend/tests/keep_features.rs`, `a_hole_in_a_concave_round_s_band_is_refused`.
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built" and "blend-session4 port slice 1 as built".
- Seen: current pin.

### `round-end-past-step-gains-volume`

**A round whose end meets a notched step comes out bigger than the body it rounds.**

- Input: a block 40 x 20 x 10 less a step from x = 20 to 41, y = -1 to `a` and z = 10 - `b` to 11, with (`a`, `b`) = (1, 2) or (2, 1). The front top edge (y = 0, z = 10, x from 0 to 20) is rounded at radius 1.5, 2.5 or 3 and ends on the step's wall x = 20.
- Truth: a convex round only removes material, so the result is at most the block's 7960. The round's section sits inside the block over its whole 20 length, so the result is 7960 - 20 (1 - pi/4) 1.5^2 = 7950.342917 (closed form).
- solidcore: builds 7980.685835 for (1, 2) and 7970.342917 for (2, 1), 20.7 and 10.3 above the unrounded block. At radius 2.5 and 3, where both rails run past the step's side edges, it also builds, and each is above the bound 7960 - 20 (1 - pi/4) r^2 that any round of the edge must meet, since the section lies inside the block over the whole 20: 7946.349541 and 7922.743339 for (1, 2) (13.2 and 1.4 over), 7953.174770 and 7941.371669 for (2, 1) (20.0 over at both). Its own check passes all six (PF1127).
- Cause: not found.
- scx: 7950.342917352886 at radius 1.5 for both, Solid. At 2.5 and 3 it refuses `PastSideEdge` with the least fit, 1, and keeps that refusal: the pin's bodies there are wrong too.
- Evidence: `crates/scx-blend/tests/run_out.rs::both_rails_past_their_side_edges_name_the_least_fit`; research 88, "blend-corner-ends port slice 4 as built".
- Seen: current pin.

### `fillet1019-feature-body-volume-low`

**The feature body of `fillet1019`'s three rounds is 4.1e-7 too small, though the base matches.**

- Input: the feature-executive fixture `fillet_group_fillet1019_rb23`: `fillet1019` (a frustum of four walls drafted in from the 50.8 square over height 25.4, its bottom, corner and top edges rounded 5.08), with faces 3, 6 and 8 as one feature, base `ExtendSurface`, feature `FromOtherBrep`.
- Truth: the feature body is the frustum less the body. The frustum is `4 (W^3 - top^3) / (3 t)` = 59980.767954. The body is the frustum less the three rounds' gaps with their overlaps put back (the gap integrals of the pin's own model in `issue_3218_defeature_limits.rs`, midpoint rule converged to 2e-8 at 2e6 steps): 59314.638854, so the feature is 666.129100.
- solidcore: base 59980.767954 (matches), feature 666.128826, 2.7e-4 (4.1e-7 relative) under. Its body volume (59314.639148, recorded on the rb11 script) is 2.9e-4 over. The cause is not traced: either the pin's mass accuracy on the rounds' spline faces, or its feature body's geometry.
- scx: the input's certified volume is 59314.638854 and its feature body (`separate`'s `filled`) is 666.129100, both within 1e-9 of the truth. The replay judges the feature by the truth.
- The same on the top round alone (`single_face_fillet1019_8`, face 8 as the feature): truth base (the body with the top round off) 59513.607463, feature 198.968609 (the top gap less its overlap with the corner gap, `v8 - v68` of the model; 198.968583 at 2e4 steps, 198.968608 at 2e5, 198.9686087 at 2e6). solidcore: base 59513.607477 (matches to 2.4e-10), feature 198.968329, 2.8e-4 (1.4e-6 relative) under; its base less its feature is again 59314.639148, the same over-large body volume. scx: feature 198.968609, within 1e-9 of the truth.
- The same on the corner round alone (`single_face_fillet1019_6`, face 6 as the feature; built by scx since defeature4 slice 1): no closed form of the base is recorded, but the bases agree (scx 59428.7774264, solidcore 59428.7774824, 9.4e-10 relative). solidcore's feature is 114.1383557, its base less 59314.6391267, the same over-large body volume (2.7e-4 over the truth 59314.638854); scx's feature is 114.1385725, its base less the true body. The replay row stays `features_differ` (no truth for this base).
- Evidence: `crates/scx-difftest/tests/diff/t_defeature_replay.rs` (`fillet1019`, `fe_feature_truth`); research 88, "blend-misc12 slice 1 as built" and "defeature1 slice 1 as built".
- Seen: current pin (the recorded golden volume).

### `creased-bar-turned-refused`

**The swept volume of brep-bench's creased bar turned 280 degrees about `z` is refused with `Status(1001)`.** Input: the convex polyhedron with corners `a u + b v + h n` for `h` in {-4, 0, 4}, `a` from `10 + |h| tan 2` to `13 - |h| tan 2`, `|b| <= 2 - |h| tan 2`, `u = (1, 0, 0)`, `v = (0, cos 20, -sin 20)`, `n = (0, sin 20, cos 20)` (volume 88.385869), `solidcore_ops::swept_volume` with `Motion::Turn` about the `z` axis through the origin by 280 degrees. No vertex is on the axis and the turn is short of a whole one, so the pin's own refusals (`OnAxis`, `WholeTurn`) do not apply.
- The truth: the body is convex, so each section square to the axis is a convex polygon and the swept solid's section is the area that polygon sweeps; integrated over height between the corners' heights (no kernel call, `scx-make sweep_turn_planes::convex_slice_truth`) it is 1609.881864.
- The current pin refuses with `Error::Status(1001)` after 43.6G instructions (a pin probe of `swept_volume`, research 88 "boolean29 port slice 1 as built").
- scx (`scx_make::sweep_solid`, the turn route, row PF1560) builds it, `Class::Solid`, volume 1609.8818635 to 1e-7 of the truth (`scx-make sweep_turn_planes::the_creased_bar_turned_is_the_slice_truth`).

Evidence: a pin probe at the current pin `303f928276`.

### `ring-joined-on-its-seam-refused`

**A whole ring joined to a 300 extrusion of its own 30 profile circle, the extrusion's start rim on the ring's seam meridian, is refused with `Status(1001)`.** Input: SolidCraft case `booleans/3437-revolved-ring-and-extruded-profile` (tangency-labs/solidcore#3437): the circle of radius 30 about (0, 0, 200) in the plane x = 0 revolved a whole turn about y, and the same circle extruded 300 along x; their union.
- The truth: the case's closed form (the overlap integrated over the profile, subtracted from the two analytic volumes), 4127166.2170418.
- The current pin refuses the union with `Error::Status(1001)` after 2.32G instructions (pin probe, op alone); the pin lists the case as known failing ("curve end at the singular contact, part 2").
- scx builds it (PF3419): one solid, three faces, volume 4127166.2170418 to the float, Full check clean (`scx-difftest t_rig::rig_3437_ring_joined_on_its_seam_builds_the_closed_form`).

Evidence: a pin probe at the current pin `ba1011fe0d`; research 88 "PF3419 seam-sliver-1 as built".

### `sheet-sweep-mitre-past-line-end`

**SolidCraft's open sheet sweep gives an unsewn sheet of seven faces where a corner's mitre plane passes the far end of the next line inside the section, though the line's walls turn inside out there.**

- Input: `sweep_sheet` of the arched chain, (0, 0)-(0, 4) then a half circle over the top through (1.5, 5.5) to (3, 4), on the plane through the origin with x along x and y along (0, -1, 0.1) / sqrt 1.01 (tilted 0.1 from the path, facing back). The path: up to (0, 0, 5), a corner, over to (0, -5, 5), then a quarter about x through (0, -5, 0) on, tangent to the line.
- The truth: the chain is carried rigidly, turned a quarter about x at the corner. A chain point at `y` along the frame (its x part aside) lies `y / m` below the line `over` and `0.1 y / m` on along it from the line's start (`m = sqrt 1.01`). The corner's mitre plane meets that point's line `0.9 y / m` on from the carried section, and the square end plane, where the quarter starts tangent, `5 - 0.1 y / m` along. The line's wall between them is `5 - y / m` long: negative for `y > 5 m = 5.025`. The arched chain reaches `y = 5.5`, so the line's walls turn inside out for the points past `5.025`, and the walls of the runs on either side cross: no embedded sheet exists (closed form). The bent chain (0, 0)-(0, 4)-(3, 4) on the same path stays clear (`y` at most 4) and the application builds it right: 6 faces, 10 free edges, 53.931618336, the truth by closed form.
- The application gives 7 faces and 22 edges, 14 of them free, area 47.725664647 (less than the bent chain's, whose section is shorter).
- scx (`scx_make::sweep_open`) refuses it `Refusal::MitresMeet`, as it refuses the bent chain on the closed square path facing back, where the application gives no faces either (`scx-make sweep_open::a_tilted_chain_along_arcs_and_round_closed_paths_is_revolved`).

Evidence: a probe of the application's `sweep_sheet` at pin `303f928276` (research 88, "kc-make10 slice 1 as built").

### `torus-block-boolean-volume`

**A box met with, or less, a large torus whose tube crosses it gives a body of the wrong volume.**

- Input: the box `[-10, 18] x [-7.9, 17.9] x [29, 65]` and the solid torus of core radius 200 and tube 50 about the upright axis through `(-240, 17.9, 29)` (`create_torus` at the origin, moved by `Axis2Placement` to that point, `z` up), met with `boolean_intersection`.
- The truth: the box's part within 50 of the core circle, integrated over `y` and `z` with each `x` run exact (the tube's section at height `z` is the ring between `R - s` and `R + s`, `s = sqrt(50^2 - (z - 29)^2)`): 13751.7306 (midpoint rule 400, 800, 1600 per side: 13751.7403, .7331, .7312; Richardson .7306). The torus alone is right (9869604.401 = `2 pi^2 R r^2`).
- The pin (303f928276, probe, `brep_volume`): 15611.209. The box less the torus centred at `(260, 17.9, 29)` (its tube's outer side through `(10, 17.9, 29)`) is 21527.255, truth 22515.882 (26006.4 less the meeting 3490.518 by the same integral). With core 100, and with a chamfer wedge joined to the box first, the same: 22092.536 against scx 22721.991 (no independent integral for that one).
- scx (`scx_boolean::boolean`, `scx_make::torus`): 13751.730632 for the meeting, at the truth; the bodies with the wedge at scx's 22721.991 (core 100).

Evidence: pin probe at 303f928276 by ledger-blend-67 (research 88, "ledger-blend-67 port slice 2 as built"); scx-blend tests/short_end.rs `a_torus_as_the_end_face_at_the_short_end` (the bodies, rounds checked by an independent integral).

### `pin-merges-resolvable-lens`

**A round whose rail crosses the edge it runs beside merges the two edges from their shared vertex to the crossing, losing the thin face between them, though it is wider than the coincidence.**

- Input: the cubic strip of `rails_off_faces` (outer radius 10, wall `w`, height `h`, its corners cubic), its top inner edge rounded by `r` with the round rolling over the inner wall: `w 3 h 1 r 3`.
- Truth: the round's top rail crosses the strip's inner top edge at a small angle on the top plane, so from their shared vertex to the crossing the two bound a lens of the top face, at each end of the strip. A certified one-sided Hausdorff distance (`scx_surface::curve_curve_gap`) puts a point of one edge more than the two edges' reaches summed (2e-5) from the other, about 4.2e-5 at the widest: the lens is a face of the exact geometry, not one edge held twice.
- solidcore: builds the volume scx builds (to 7e-9) with 5 faces, 11 edges and 8 vertices: each lens's two edges made one, the face between them gone.
- scx: builds 13 curve edges, the two lenses kept, Class::Solid and clean under the Full check. A lens under the coincidence (`w 1.2 h 1.2 r 1.2`, under 2e-5 wide all along) is no face at the document's resolution, and the Boolean collapses it (PF2204): there scx has the pin's 5 faces and 11 edges. A count or rig row differing here is this recorded difference, not a gap.
- Evidence: pin probe of the two cases (face, edge and vertex counts; a scratch crate, not kept); `crates/scx-blend/tests/rails_off_faces.rs`, `a_cubic_strip_s_top_edge_rounded_off_the_top_rolls_over_its_inner_wall`.
- Seen: current pin.

### `chamfer-notch-past-narrow-end-face`

**A chamfer wider than the small corner cut it ends on is capped on that cut's plane carried on, so the cap notches the boss beyond the cut.**

- Input: SolidCraft's `hell_with_a_chamfer` (Chamfer5), reduced in `crates/scx-blend/tests/hell_chamfer.rs`. A bar `|y| <= 10`, `0 <= z <= 20`, from `x = -60` to a half disc of radius 10 about the origin. Its `-x` corners are cut 3 at 45 degrees, from `(-60, -10)` to `(-63, -7)` and the mirror, onto a boss `|y| <= 7` out to `x = -73`. The bottom outline past the cuts (two lines and the half disc's arc) is chamfered 8 (equal distances).
- Truth: the chamfer is its triangular section (legs 8 on the bottom and on the side) swept along the edges. At the corner cut `E` the section is wider than `E` (3 against 8), so it runs on across `E` until `E` ends, at its far bottom vertex `(-63, -7, 0)`; there the face beyond `E` is the boss's side `y = -7`, along the run-out, so the cap is the plane `x = -63` square to the edge. The cap is the flat triangle `(-63, -7, 0)`, `(-63, -7, 5)`, `(-63, -2, 0)`, which is SolidCraft's front-plane triangle `(-62.83, -6.69, 0)`, `(-62.83, -6.69, 5)`, `(-62.83, -1.69, 0)` in its design's frame. With `s = y + 10`, the material taken past `x = -60` at each end is the section within the body between `x = -60` and `x = -63`: `int_0^3 s (8 - s) ds + 3 int_3^8 (8 - s) ds = 27 + 75 / 2 = 129 / 2`. The whole removed volume is `32 * 120 + 32 (10 pi - 8 pi / 3) + 2 * 129 / 2` (Pappus round the half disc, the section's area 32).
- solidcore: caps the chamfer on `E`'s plane `x + y = -70` carried on (SMLib's Nx1 end on the extended end face). That plane runs through the boss, and the cap notches it on the bottom to `x = -68`, so each end takes `int_0^8 s (8 - s) ds = 256 / 3`: `125 / 6` more than the chamfer's own section reaches, out of the boss no edge of the chain touches.
- scx: the chamfer runs on across `E` and is capped where `E` ends (row PF2702, `crates/scx-blend/src/narrow_end.rs`, called from the crease trim's end cut). Rule: the face `F` beyond `E` at that vertex must be one plane square to the support `E`'s edge runs along, or leaning back over it (a face bevelling that support is another blend ending on `E`, which meets this one past `E`: the pin's cut stands, as for the cube's top chamfers past its upright ones); then (1) where `F` crosses the run-out, the cap lies flush on `F`, provided its plane stays past the end vertex's section plane across the section (`d |n . t| >= s_max sqrt(1 - (n . t)^2)`, `d` the run-out to the vertex, `s_max` the section's widest span); (2) otherwise the cap is the plane through that vertex square to the edge; (3) otherwise the pin's cut on `E`'s plane stands. The HC1 shape takes (2), `129 / 2` per end. A narrower boss (`|y| <= 4`) leaves the bar's front `x = -63` as `F` and takes (1), the same answer; that front turned by `theta` about `(-63, -7)` takes (1) with `129 / 2 + (125 / 6) tan(theta)` per end.
- Evidence: `hell_chamfer.rs`, `a_chamfer_wider_than_its_end_face_runs_on_across_it_to_a_flat_cap`, `..._is_capped_flush_on_the_square_front_face_past_it`, `..._is_capped_on_the_turned_front_face_past_it`, `a_straight_chamfer_wider_than_its_end_faces_runs_on_to_flat_caps_at_both_ends`; research 88, "chamfer-beyond-pin slice 1 as built". Beyond the pin by the SolidCraft owner's ruling (12-10).
- Seen: current pin.

### `pocket-under-a-hair-of-top-torn-or-dropped`

**A pocket whose tool's top edge lies within the resolution under the plate's top face: solidcore returns a body that is neither a closed manifold nor closed touching solids, or drops the pocket altogether.**

- Input: a plate `[0, 10]^2 x [0, 5]` less a prism swept along `-y` from `y = 7` to `y = 3`: (a) the block `(3, 2 - t0) (7, 2 - t1) (7, 5 - t1) (3, 5 - t0)` in `x, z`, its top `t0` under the plate's top at `x = 3` and `t1` at `x = 7`, with `t0 = 5e-6, t1 = 1.5e-5`; (b) the ridge `(3, 2) (7, 2) (5, 5 - 5e-6)`.
- Truth: each exact body is one manifold solid with a closed cavity under a wall `t0` (`5e-6`) thick at the line nearest the top, of volume `500 - 48` (a) and `500 - 8 (3 - 5e-6)` (b). By construction. Under the resolution (1e-5) that wall is thinner than the resolution between the outside and the cavity.
- solidcore: (a) builds 12 faces, 24 edges, lost volume `48.00016`, `brep_is_closed_manifold` false and `brep_is_closed_touching_solids` false, check at Level 2 clean; (b) builds the plate untouched (lost volume 0): the pocket is gone. The neighbouring inputs build the exact manifold (`t0 = 2e-6, t1 = 3e-5`; ridge `1e-7` and `2e-5`) or open the pocket (`t0 = 9e-6, t1 = 1.1e-5`, lost `48.00016`).
- scx: refuses both `ThinnerThanResolution`, under the PF506 ruling (docs/04, 12-03; `sub-resolution-wall-pinched-to-four-fins`): before PF2740 it closed the wall into an edge of four fins along the near edge (a body touching itself where the exact one is a manifold wall). A top within the resolution of the plate's top everywhere is a film, not a wall, and builds as the pocket opened (as solidcore does for `t0 = 2e-6, t1 = 8e-6`); an edge on the top builds the touching body (`BO31b`); past the resolution, the closed cavity. Test: `crates/scx-boolean/tests/tilted_film.rs`.

Evidence: a probe of the current pin on the inputs above (12-10); research 88, "PF2740 as built". Seen at pin `ba1011fe0d`.

### `oblique-sweep-runs-into-its-return`

**A disc swept leaning along a path that comes back behind its start is built and passes the check, though its start runs into the returning tube.**

- Input: cs-review-1's back-loop: up the y axis 10, a half turn of radius 5 about (5, 10, 0), down x = 10 to y = 5 - d, a quarter turn of radius 5 back to y = -d, and along y = -d to x = -10 (lines and arcs, or as four cubic spans); a disc of radius r on the plane through the origin of normal (sin 60, cos 60, 0) (60 degrees off square to the start tangent, turned about the path's binormal); r 0.5 d 0.55 and r 1 d 1.1; swept rigidly from where it lies (the rotation-minimising frame), capped.
- Truth: the start disc's point r (cos 60, -sin 60, 0) lies at y = -r sin 60 (-0.433, -0.866), within r of the returning run's axis y = -d (0.117 and 0.234 off), so the start cap lies inside the returning tube and the walls cross (scx's Full check finds `FacesCross` near (0.17, -0.30, 0) for r 0.5). Square to the path (theta 0) the start disc stays at y = 0, d - r clear of the tube, and both build clean. The carried volume pi r^2 L cos 60 counts the overlap twice.
- solidcore (ba1011fe0d, probe of `solidcore_ops::sweep::curve_sweep`, `SweepFrame::Follow`, `profile_at_path_start`): builds all four (r 0.5: 21.2497 exact path, 20.8846 spans; r 1: 85.8628, 84.2424, each pi r^2 L cos 60 within the path's length), and `CheckLevel::All` passes on each.
- scx: refuses `Refusal::MeetsItself` between the start and the return, on both routes (`scx_make::sweep::clear`, PF2805). Tests: `crates/scx-make/tests/sweep_along.rs` and `crates/scx-paths/tests/path_sweep.rs`, `an_oblique_profile_that_would_meet_itself_where_the_path_comes_back_is_refused`.
- Evidence: research 88, "PF2805 as built" and "PF2825 as built".
- Another instance (PF2848): cs-review-2's paperclip. From the origin heading +x: a left half turn of radius rho1 = 2 + g/2, 6 along, a left half turn of radius 2, and 12 along, at y = g. A disc of radius r = q 2 cos theta leans theta (50 to 85 degrees) about the binormal or about the start tangent. The 96 cases are q 0.5, 0.9, 0.99 and g = 1, 1.5, 2, 3 r, as lines and arcs or as cubic spans.
  - Truth: the return run y = g passes through the first half turn's centreline at x = sqrt(2 rho1 g - g^2) (for q 0.5, g 3r, theta 50: x = 2.68), so the tube runs into itself whatever the lean.
  - solidcore (45f4a1dfd5): builds all 192 runs (both path routes), and SMLib reports Valid, e.g. 28.0306 for q 0.5, g 3r, theta 50, leaning about z.
  - scx: refuses `MeetsItself` on all of them (`an_oblique_skin_within_thousandths_of_the_fold_limit_is_built`, `crates/scx-paths/tests/path_sweep.rs`).
  - Evidence: research 88, "PF2848 as built".
- Seen: current pin.

### `oblique-skin-rounds-joint-crease`

**A disc swept leaning along a free-form path whose curvature jumps at a joint comes out a little too small or too big: the skin rounds off the crease the walls have there.**

- Input: a disc of radius r on the plane through the path's start with normal (cos theta, sin theta, 0) (theta off square to the start tangent +x, turned about the path's binormal z), swept rigidly from where it lies (`SweepFrame::Follow`, `profile_at_path_start`) along an S-curve of two arcs of radius 5 turning 90 or 170 degrees left, then as far right, each arc as cubic spans of at most 90 degrees (the arcs' usual 4/3 tan(phi / 4) cubics); r = 0.9 x 5 cos theta, theta 50, 70, 85; also a line of 3 run on into such an arc.
- Truth: carried rigidly by the rotation-minimising frame with its centroid on the path, the disc sweeps pi r^2 L cos theta (L the path's length), since its normal keeps its part cos theta along the tangent. The same path as lines and arcs gives that to 1e-14 on both kernels. The walls are not smooth across the joint: the carrying turn kappa B jumps with the curvature there, so a point w of the disc changes its speed by kappa B x w, which has a part along the disc's normal for a disc not square to the path. The true walls crease along the joint's section, and the exact sweep's walls meet there on an edge.
- solidcore (ba1011fe0d, probe of `solidcraft_kernel_solidcore::sweep_point_path_with`, plain `SweepControl`): skins the joined path as one surface across the joint and rounds the crease. Volume off by -2.5e-6, -5.8e-6, -2.4e-5 (90 degrees, theta 50, 70, 85) and -1.9e-5, -4.3e-5, -1.8e-4 (170 degrees). A circle's two cubic spans turning one way (no jump) are right to 7e-8.
- scx: cuts the skin at each joint where the curvature jumps enough for the crease to matter (`scx_paths` path_sweep `Walk::creased`, `Loft::with_corners`), and gives pi r^2 L cos theta to 3e-11 on these. Before PF2847 it rounded the crease too (-1.9e-5, -4.4e-5, -1.8e-4 at 90 degrees). Test: `crates/scx-paths/tests/path_sweep.rs`, `an_oblique_profile_is_cut_where_the_path_s_curvature_jumps`.
- The open chain's sheet too (`sweep_sheet_point_path_with`, a line and a circle chain, theta 70, r 1.54, along the S-curve of two rho 5 quarters and along a line of 3 into one): the pin's S-curve ring is one face, +2.0e-5 in area, and its S-curve band is refused by SMLib's check (an edge 1.3e-3 off its surface); the line into the quarter is -7.4e-7 (band) and +2.7e-8 (ring). scx cuts the sheet the same way (PF2862, `scx_make::loft::loft_sheet_with_corners`): within 1e-9, a face per span (it was -4.4e-5 to +7.3e-5, one face, before). Test: `an_oblique_chain_is_cut_where_the_path_s_curvature_jumps`.
- Evidence: research 88, "PF2847 as built" and "PF2862 as built"; the probes of cs-review-2 (12-11).
- Seen: current pin.

### `offset-in-past-profile-no-effect`

**A revolved parabola's wall offset inward, where the offset wall must run on past the profile's ends to meet its neighbours, is answered as having no effect and the body is left as it was.**

- Input: the quadratic Bezier (2,0) (4,2) (2,4) (the parabola `x = 2 + y - y^2/4`) closed by lines through (1,4) and (1,0), revolved a full turn about y (77.911497809); its curved wall offset by -0.25 (`offset_faces`).
- Truth: 59.769971152334: pi times the integral of `x^2 - 1` over `y` from 0 to 4 under the parabola offset 0.25 toward the axis, `P(t) - 0.25 n(t)`, continued past its ends (it runs from `t` = -0.184 to 4.184); Gauss-Legendre over 500 and 2000 panels agree to every digit. Outward (+0.25) the same integral gives 97.737589613253, which the pin builds (97.737589012).
- solidcore (ba1011fe0d, probe): `Err(NoEffect)`.
- scx: the wall is a procedural revolution; it is continued along its generator by a quarter of its span each way, then offset as the revolution of its offset meridian, which meets both end planes: built to the truth within 1e-8 relative. Test: `crates/scx-local/tests/move_faces.rs`, `a_revolved_parabola_wall_offset_in_runs_on_past_its_ends`.
- Evidence: research 88, "PF2964 as built"; umbrella-scan-1 (PF2959).

### `slot-loft-shell-tangent-corner-ends-refused`

**A slot lofted to a circle and shelled open at its bottom: solidcore builds it with the cavity's corners on the truth; scx refuses it by name, where before row PF2409 it built the corners off the truth.**

- Input: the loft of `crates/scx-offset/tests/shell_slot_loft.rs` (`slot_to_circle`: the slot from (-20, 0) to (20, 0), 20 wide, on z = 0, to the circle of radius 8 on z = 20, each segment a section of its own), shelled inward 1 or 0.5 with the bottom open (`Join::Extend`).
- Truth: each cavity corner edge is where the two walls' inward offsets meet, continued along their end tangents (Ruled) past the corner ruling, where the offsets part. It is worked independently of both kernels from the walls alone: each wall's offset and its one-sided tangent across the ruling, met level by level by Newton's method (`ruled_meet` in that test file).
- solidcore (ba1011fe0d, probe of `solidcore_ops::shell`): builds t = 1 (volume 2229.107755) with its corner edges within 3.3e-5 of the Ruled meet. It refuses t = 0.5 and t = 2.
- scx: before PF2409 (main to 12-11), it built t = 1 and 0.5 with the walls continued Natural past the corner rulings. The volumes are within 5e-7 of the integrated ones, which cannot tell the corners apart, but the cavity's corner edges are 0.9e-3 to 3.6e-3 off the Ruled meet at t = 1, and 2.2e-4 to 8.2e-4 off at t = 0.5: a wrong solid. Since PF2409 the parted sides go on Ruled. The slot's lines meet its arcs tangentially, so at each corner ruling's bottom end the walls' offsets meet tangentially, below the open bottom and off both walls. scx-ssi does not make the section through that tangent contact (Unresolved at 0.5, Stalled at 1), so the shell refuses `OffsetError::TangentEndOutside` at the edge and its tangent end, with the section's refusal as its source. It builds once PF2941 makes that section. The joined loft (`slot_to_circle_joined`, walls tangent all along the rulings) builds, its corners within 1e-5 of the Ruled meet. Tests: `a_slot_to_circle_loft_shells_open_at_its_bottom_is_refused_at_its_tangent_corner_ends`, `the_joined_loft_s_cavity_corners_lie_on_the_ruled_meet`.
- Evidence: research 88, "offset-extend-tangent-3 slice A as built"; the probes of offset-extend-tangent-2 (12-11).
- Seen: current pin.

### `coons-spline-fold-missed-by-grid`

**A control-net edit of a shallow dart-shaped plane face builds a folded face; raising its reflex corner gives a negative volume.**

- Input: the prism on (0, 0), (4, 0), (t, t), (0, 4), 1 high, for 1.6 < t < 2 (t = 1.7, 1.8, 1.95); `move_face_cvs` on its top, one corner raised 1.
- Truth: the top's Coons spline is the bilinear patch of its corners, whose Jacobian at the reflex corner (t, t) is `8 t - 16 < 0`: the patch folds there, so the face is not a regular surface and the edited body is not a valid solid. Its signed volume is the area `4 t` plus a twelfth of the Jacobians at the raised corner and its two neighbours (closed form; 7.7333 at t = 1.7 with the reflex corner raised).
- solidcore (ba1011fe0d, probe of `solidcore_ops::surface_cvs::move_face_cvs`): its fold test (`face_spline_sheet`, the normal at a 5 by 5 grid of the box) misses the fold, so every edit builds and its check passes; raising the reflex corner gives -7.733333333 at t = 1.7 and -8.266666667 at t = 1.8 (the closed form's magnitude, the wrong sign).
- scx: the patch's normal at each corner of its net is decided from three net points (`scx_make::editable` `corner_faces_away`); a corner facing away by more than the zone refuses `EditableUnsupported::Folds` without sampling. Tests: `crates/scx-make/tests/editable_sheet.rs` `a_shallow_dart_whose_patch_folds_at_its_reflex_corner_is_refused`, `crates/scx-local/tests/net_edit_plane.rs` `a_shallow_darts_folded_spline_is_refused_and_a_convex_one_builds`.
- Evidence: research 88, "PF2987 review fixes as built".
- Seen: pin 8bab5bcad1 and earlier. Fixed in the pin at #33814 (pin 3c52d2d4a3): its fold test also reads the normal 1e-4 in from each corner of the box, which finds the dart's fold (refused "a planar face whose Coons patch folds"). scx's sampled fallback (`sampled_faces_front`) takes the same corner points; the pin's cases (t = 1.5, 1.95, 1.99 refused; 2.05, 2.5, 3 built) are in scx-local `net_edit_plane.rs` `a_shallow_darts_folded_spline_is_refused_and_a_convex_one_builds`.

### `sheet-sweep-drops-leg-along-path`

**An L-shaped chain swept along a straight spline, in a plane a hair off holding the path, comes back as the band of one leg: the other leg, along the path, is dropped with no error.**

- Input: SolidCraft's `sweep_sheet_point_path_with`, the chain (-1, 0)-(0, 0)-(0, -1) on the plane through the origin with x = X and y = (0, 1e-10, 1) (normalised), along the spline through (0, 0, 0), (0, 0, 5), (0, 0, 10) (straight, length 10); row `PF3158`.
- Truth: the first leg, square to the path, sweeps a band of area 10; the second leg runs along the path to 1e-10, so its wall is a strip 1e-10 wide from z = -1 to z = 10 (area 1.1e-9, closed form): an edge at any tolerance, not a face, and a part of the asked sheet that no valid sheet can hold (its stretch below z = 0 is a dangling edge).
- solidcore (ba1011fe0d, probe through SolidCraft's adapter): one face, area 10.000000000, its check passing: the second leg is gone, and nothing says so. Along the polyline (0, 0, 0)-(0, 0, 5) the same chain is refused (SMLib status 1001).
- scx: refused by name, as the plane holding the path exactly is: `Refusal::Placement` along the spline, `LawFault::Crossing` along the line (`scx_make::collapsed_wall`); before PF3158 it built a two-face sheet with the 1e-10 strip that failed the Full check. Tests: `crates/scx-paths/tests/path_sweep.rs` `an_l_chain_a_hair_off_holding_the_tangent_is_refused`.
- Evidence: research 88, "PF3158 as built".
- Seen: pin 5f720d856c and earlier. Fixed in the pin at #34115 (pin 8bab5bcad1): a dropped piece of the wall longer than the tolerance is refused, "a profile curve runs along the path"; its test is ported as scx-paths `path_sweep.rs` `a_sheet_sweep_with_a_leg_along_its_path_is_refused_hair_off_or_exact` (the plane exactly holding the path and 1e-10 off, and the first leg's band of area 10).

### `loft-wall-of-no-area-on-a-shared-side`

**A loft between two sections in planes through a common line that share a side, or part of a side, on that line: solidcore fails with a bare status where the sides are the same, and builds a face of no area, which its own check fails, where one is shorter.**

- Input: a 20 x 10 rectangle on XY from the origin along x, lofted (degree 1) to the same rectangle on XY turned 45 degrees about X (SolidCraft's `a_loft_between_sections_sharing_an_edge_on_their_planes_common_line_is_a_wedge`, T-156); the same to two half discs of radius 10 sharing their diameter from the origin to (20, 0); and the 20 x 10 rectangle to a 15 x 10 one on the turned plane (scx `sc_b13::loft` tests, row `PF3059`).
- Truth: the wedge, `20 * 1/2 * 10 * 10 * sin 45` = 707.10678118655 (each cross-section across x the triangle of sides 10, 45 degrees apart); the half-disc wedge, `1/2 sin 45 * 4000 / 3` = 471.40452079103; for the 15 x 10 one, 618.71843353823 by the divergence theorem over the four ruled walls (Gauss-Legendre, exact for the bilinear walls), the wall on the x axis of no area, so no face of a valid body unless the caps' sides are split where the shorter one ends.
- solidcore (ba1011fe0d, probe of `solidcore_ops::sweep::loft`): the wedge and the half-disc wedge refused `Status(1001)`; the 15 x 10 one built, volume 618.7184335382291, 6 faces, with `SmTrimmingTools` tests 3 and 4 failing ("Face Loop has bad orientation", "Face Loop has zero area") in its own check. Two triangles sharing one corner build right (166.666666666667, check clean).
- scx: the wedges built, Full clean, the shared side's wall collapsed onto the edge the caps share (polygons through `loft::flat`'s polyhedron, curved sections through the skin with the shared corners one vertex each); the 15 x 10 one refused by name (`LoftRefusal::Folded`) before any body is made. Building it split is a post-parity row.
- Evidence: research 88, "PF3059 as built".
- Seen: current pin.

### `pins-beside-block-union-turned-frame-wrong`

**Two touching pins, a small block 5e-6 beside one of them and the block they stand through, united, give a wrong body in turned frames: a negative volume, a refusal, or a volume 2.5e-3 off depending on the order. Unturned, every order fails solidcore's own check.**

- Input: the block `[-2, 2] x [-2, 2] x [0, 1]`; pins `p1`, `p2` of radius 0.07 and height 0.3 standing from z = -0.14 on axes x = 1.5, y = -0.07 and y = 0.07 (touching along a line); the block `q` of 0.1 x 0.1 x 0.3 from (1.5 + 0.07 + 5e-6, -0.12, -0.14), its face 5e-6 off `p1`'s wall. United in the orders `blk, p2, (p1 u q)`, `p2, blk, (p1 u q)`, `(p1 u q), blk, p2`, `blk, (p1 u q), p2`, `(p1 u q), p2, blk`, `p2, (p1 u q), blk`, each in four frames: the axes; turned 30 degrees about z and moved by (3, -7, 1.5); turned 0.7 about the axis (1, 2, 3) and moved by (-11, 4, 23); the same turn moved by (1e5, -1e5, 1e5) (crevice-review-2's scene, PF3437).
- Truth: a rigid motion leaves the volume alone. `p1 u q` is two solids of `0.3 (0.01 + pi 0.07^2)` = 0.0076181412; the whole union is one solid of `16 + 0.14 (0.01 + 2 pi 0.07^2)` = 16.0057102651 (closed form; the two crevices, the gap under `q` and the line between the pins, are each under the resolution and closed into it, adding at most their recorded bound).
- solidcore (ba1011fe0d, probe): unturned, every order builds 22 faces and 16.005710265120726, its level-2 check failing ("Face Loops must be disjoint"). Turned about z: `p1 u q` volume -0.0016181412 with "Bad Inner shells" (`q u p1` right); every order using it refuses or comes back empty. Turned far off: `(p1 u q), p2, blk` gives 16.0081732736 and `p2, (p1 u q), blk` 16.0035551324 (the others 16.0057102650). Turned near the origin it is right and its check passes.
- scx: every order, every frame: `p1 u q` two solids sharing the line (D5); the union one solid, Full clean, the two crevices recorded closed, the volume 16.005710267463 (2.34e-9 over the exact union, under the bound of about 4.8e-9) in every order and frame to 1.3e-11. Before PF3538 scx refused `blk, p2, (p1 u q)` unturned and `p1 u q` turned (`Defect(Build)`). Test: `crates/scx-boolean/tests/crevice_frames.rs`, `a_pin_and_its_beside_block_united_last_close_both_crevices_in_every_frame`.
- Evidence: research 88, "PF3437 as built".
- Seen: pin 8bab5bcad1 and earlier. Changed in the pin at #34139 (pin 3c52d2d4a3): a union whose face loops would touch within the tolerance is refused by name ("two loops touching", `BooleanFailure::FaceLoopsTouch`) instead of returned invalid, so the unturned `blk, p2, (p1 u q)` is now a refusal; its test (`a_union_whose_face_loops_would_touch_is_refused_not_returned_invalid`, a refusal or a valid body) is scx's `crevice_frames.rs` order `blk, p2, (p1 u q)` in the axis frame, where scx builds the one valid solid. The turned frames were not re-probed.

### `offset-ball-and-landing-tread-drops-bar`

**A pin bug: a ball and a stepped bar in one body, the ball's face and the step's tread offset together by 2.5e-5 (the riser 3e-5 tall), give a body of one face, the ball; the bar is gone.**

- Input: an L-section bar 10 deep (floor 20 wide at y = 10, the left half raised by a riser 3e-5 tall) and a ball r 3 at (40, 5, 5), united (two lumps); `offset_faces` of the tread and the ball's face by 2.5e-5 (scx-offset `warnings_carried::the_ball_moves_on_after_the_tread_lands`, row `PF3839`).
- Truth: the bar with its tread raised to half the resolution under the top, which the resolution cannot hold apart from the top: the bar with its tread raised, 10 (20 (10 + d) + 10 (3e-5 - d)) = 2000.0055 (2000.006 with the half-resolution sliver removed, as scx builds it), and the ball of r 3.000025, 4/3 pi r^3 = 113.100163; together 2113.1057 (closed forms).
- solidcore (ba1011fe0d, release probe of `solidcore_ops::offset_faces`, thread fixes on and off): Ok, one face, one edge, two vertices, volume 113.100163: the ball alone. The tread alone refuses `NoEffect`; the ball alone builds 2113.1032 (9 faces, the bar as given).
- scx: 7 faces, Full clean, volume 2113.1062 (the bar to its top: the sliver, 5e-4, removed), the riser named by `FeatureRemoved` and one `Collapsed` record bounding it.
- Also: the bar with a sloped underside running on past the tread (research 88, "PF3839 fix round 2 as built"), the ball beyond its far end: one face, the ball alone, at every gap tried.
- Evidence: research 88, "PF3839 as built".
- Seen: pin ba1011fe0d.

### `dipping-corner-wedge-intersect-empty`

**A cube corner dipping 1.01e-5 under a block's top by a nearly flat edge gives an empty intersection, though the wedge is 1.01e-5 deep at the corner.**

- Input: a block 20 x 20 x 10 and a cube of side 5 whose corner dips 1.01e-5 under the block's top, 2e-5 in from the top's edge; the cube is turned so one edge at that corner rises only 2e-6 (or 1e-6) a unit; both bodies in a turned, moved frame; block ∩ cube, both orders (row `PF4060`).
- Truth: the wedge between the top plane and the cube's corner, 1.01e-5 deep at the corner and 1e-7 at the far end over 5 mm, in closed form: 1.7887e-10 (flat 2e-6), 3.1168e-10 (flat 1e-6). It is deeper than the resolution (1e-5) at the corner.
- solidcore (release probe of `solidcore_ops::boolean`, PF4060 slice): the intersection is empty in all four cases.
- scx: builds the wedge, one solid, Full clean, to the closed form within 1e-12, with the far end's sliver recorded, since PF4060.
- Evidence: research 88, "PF4060 as built".
- Seen: earlier pin.

### `dipping-corner-union-status-1001`

**The same dipping corner, flat 1e-6, united block-first fails with Status(1001).**

- Input: as `dipping-corner-wedge-intersect-empty`, flat 1e-6; block ∪ cube (ab).
- Truth: 4125 - w, with w the wedge above (3.1168e-10); the other order and flat 2e-6 build 4125 in the pin.
- solidcore (release probe of `solidcore_ops::boolean`, PF4060 slice): `Status(1001)`.
- scx: one solid, Full clean, 4125 - w, since PF4060.
- Evidence: research 88, "PF4060 as built".
- Seen: earlier pin.

### `sector-mitred-bar-round-short`

**A pin bug (the sweep mitre): a bar swept round a sector of 285 to 296 degrees whose mitres at the arc's corners are defined builds a body short of the mitre-trimmed one, with no warning; from 298 (or 301) degrees it errors.**

- Input: the sector of `sector-295-bar-round-mitre-error` (radius 5 from the origin along `+x`, the arc about `-y`, the other radius back) under the bar `[-1, 4.5]` or `[0, 4.5]`, 1 high, its 4.5 on the loop's outside, swept with the plain frame.
- Truth: the mitre-trimmed body (PF3469: each section point runs along its piece's offset from where it first crosses its corner's mitre plane), by scanline integration to 1e-8. It gives the pin's and scx main's own figures where both build the mitre, up to 280 degrees. `[-1, 4.5]`: 252.973284 at 285, 253.808291 at 290, 254.381421 at 296, 254.311442 at 302.5. `[0, 4.5]`: 221.392582 at 285, 221.709967 at 290, 221.639672 at 296, 220.836759 at 302.5.
- solidcore (1dd23931a8, release): `[-1, 4.5]` 250.477646 at 285, 246.369370 at 290, 239.992061 at 296 (14.4 short), no warning; `[0, 4.5]` 221.392582 at 285 (the truth), 221.612666 at 290, 218.734561 at 296. 238.822163 at 297 under `[-1, 4.5]`, 216.183258 at 299 and 215.211292 at 300 under `[0, 4.5]`. It errors "SMLib sweep mitre" (`SmApiBoolean`, non-manifold merge) from 298 degrees under `[-1, 4.5]` (298, 299, 300, 302.5, 305 probed) and from 301 under `[0, 4.5]` (301, 302, 302.5, 303, 305 probed). Past about 285 degrees the arc's two leads cross in the gap, and each corner's box cuts away the other corner's outer wedge.
- scx: builds the truth, Full clean, no warning, from every start both ways at 285 to 305 degrees (each piece's start, and inside a piece, which is swept as from its first corner, PF4039): each arc lead is swept alone and cut by its own mitre, the arc's run by both mitres (PF4040). From 310 degrees under `[-1, 4.5]` (320 under `[0, 4.5]`) it refuses `TightArc`, as scx main.
- Evidence: `crates/scx-make/tests/sweep.rs::a_bar_round_a_sector_whose_arc_leads_cross_in_the_gap_is_mitred`; research 88, "PF4040 as built".
- Seen: pin 1dd23931a8.

### `pole-touch-union-drops-a-ball`

**Two balls of equal radius overlapping by a few resolutions, one's touch just off the other's pole, unite to one ball: the other is lost, with a clean check.**

- Input: resolution 1e-5. Ball a of radius R at (731.3, -412.7, 255.9) framed with z along (0.3, -0.5, 0.81); ball b of radius R framed with a's x and z swapped, its centre 2R - o from a's along a direction 1.002 weld radii (sqrt(R (1e-5 + o))) off a's pole, at azimuth 0; a ∪ b.
- Truth: two balls less their common lens, closed form: 6.702064327658e4 at R 20, o 5e-6.
- solidcore (22ba5d37ce, release probe of `solidcore_ops::boolean`): at o 3e-6 and 5e-6, R 0.5, 5 and 20, a ∪ b is one ball (3.351032163829e4 at R 20; 5.235987755983e2 at R 5), counts [2, 3, 5], its check clean; b ∪ a is right (6.702064327658e4). At azimuth 0.02 or π both orders are right; at o 9e-6 both are refused `NotSolid`.
- scx: welds them into one solid with the right volume in both orders (PF4430).
- Evidence: research 88, "PF4430 as built".
- Seen: pin 22ba5d37ce.

### `rail-passing-rail-balloons-the-loft`

**solidcore guides each rail of a closed loft round the sections the shorter way on its own; where that way passes another rail's place, the two guided points meet between the sections, the station is scaled without bound there and the loft balloons far outside its sections and rails.**

- Input: squares of half-side 1 about the z axis at z = 0 and 10 (seam at (-1, -1)); rail A the line (-1, -1, 0)-(1, 0, 10), rail B the line (1, -1, 0)-(1, -1, 10); fit Scale (the reviewer's case on row `PF5446`; also A from (-0.2, -1, 0)). Either rail order, any seam of the far square.
- Truth: on the square's loop (4 walls) A goes from u = 0 to 1.5 and B stays at 1. A's shorter way, +1.5, passes B at f = 2/3 (z = 6.67), where the two guided points of the plain row coincide while the rails are 0.94 apart: no turn-and-scale carries one point to two, so the stations near there scale without bound. Going the other way (-2.5) keeps the order, and every station is a bounded turn-and-scale of the square (the scx figures below).
- solidcore (8bab5bcad1, release probe of SolidCraft's `kernel-solidcore::loft_with_rails_joined`): builds 6 faces, volume 753.77, area 3038.1, bounding box x -41.2..12.1, y -21.1..26.2 (A from -0.2: volume 1391.4, x down to -57.0), the same for both rail orders and all four seams.
- scx: main refuses both (`Shrinks`, span 0: it guides A the shorter way too, and the guided points meet). With `PF5446`'s turns chosen together (A -2.5, B 0) the stations turned throughout give one Full clean solid in either order, volume 15.58400 (A from -1) and 9.96755 (A from -0.2); the stations kept on the side planes x = 1 and y = -1 (PF3014, the pin's #29456) switch to turned part way, so the branch's body is not yet clean (follow-up row asked for in the PF5446 hand-back).
- Row: none for the pin; scx's kept-plane switch is the PF5446 follow-up.
- Evidence: scx-make `tests/loft_rails.rs` `two_rails_on_a_square_loft_give_one_solid_in_either_order`; a pin probe through kernel-solidcore `loft_with_rails_joined` (12-18).
- Seen: pin 8bab5bcad1.

### `symmetric-thicken-past-a-bend-loses-the-bend`

**A bent sheet thickened symmetrically, by its bend's radius or more on the bend's axis's side, has a sharp corner where the far side's round should be when the thickness is given along the sheet's normal (pointing away from the axis); against it the solid is right. A symmetric thicken cannot depend on the thickness's sign.**
- Input: SolidCraft's bent sheet (row PF5727): its section in xz, the floor z = 0 for x in [-10, 0], the quarter cylinder of radius 2 about x = 0, z = 2, and the wall x = 2 for z in [2, 12], run 8 along y (`extrude_sheet` of the three curves, its normal away from the axis); `thicken(sheet, T, symmetric)` for T = +-4 and +-6.
- Truth: half each way, `s = |T| / 2`. On the axis's side the floor's and wall's offsets meet behind the bend, `20 s - (s - 2)^2 + pi`; on the other the bend is a quarter ring of radius `2 + s`, `20 s + pi ((2 + s)^2 - 4) / 4`. Times 8: 740.530964914873 at s = 2 and 1109.079632679490 at s = 3.
- solidcore (pin 6b3886e7c2, every upstream fix on, kernel-solidcore probe): by -4 and -6, these, 9 faces; by +4 and +6, 768 and 1152 (10 faces, 20 edges), the two strips with a square corner where the round of radius 4 or 5 should be. Its symmetric thicken moves the sheet back by half first (`offset_brep_simple`, `solidcore_ops::offset::thicken`); by +T that move is toward the axis, where the bend collapses and its neighbours are mated across it, so the move back loses the bend before the thicken grows the far side.
- scx (PF5777): the truth both ways up (`Thicken::Both`; scx keeps whichever layer keeps every face, its own choice), volume and area to the closed form, Full clean.
- Row: none for the pin (scx right). Evidence: scx-offset `tests/thicken_open_bend.rs` `a_bent_sheet_grown_both_ways_past_its_bends_radius_fills_behind_it_either_way_up`.
- Seen: pin 6b3886e7c2.

## Wrong intersections, projections and sections

### `curve-on-surface-false-overlap`

**A line that crosses or just misses a curved surface is reported as lying on it.**

- Input: three kinds. A line across a cylinder of radius 0.302; a line almost tangent to a sphere of radius 1.0217; a segment cutting a sphere of radius 1.65 along a chord of about 0.25.
- Truth: two crossings, no points, and two crossings (independent interval solver).
- solidcore: one overlap each time, off the surface by 2.57e-4, 6.62e-4 and 4.6e-3. The likely cause is a fixed on-surface tolerance of 0.001 (judged, not proved).
- scx: right.
- Evidence: research 64 §5.3, which has the first two inputs in full; research 63 §4.13.
- Seen: earlier pin.

### `spindle-torus-closest-point-local-minimum`

**The closest point on a self-crossing torus can be on the wrong part of it.**

- Input: a random point and a torus whose tube is wider than its ring: R 1.3558, r 2.4325, and R 1.1456, r 2.0119.
- Truth: distances 0.81314 and 0.45222 (closed form).
- solidcore: distances 1.40730 and 1.47287, each a local minimum.
- scx: right.
- Evidence: `KNOWN_TORUS` in `crates/scx-pin-record/tests/pin_project.rs` (now empty).
- Seen: pin 3c52d2d4a3 and earlier. Fixed in the pin at #33746 (pin 6ead6f50ca): the drop also tries the far circle, the tube's part past the axis (`far_side_drop`); its test `spindle_torus_nearest_point_reaches_the_tube_past_the_axis` is covered by `pin_torus_closest_point_against_t3` (the closed-form truth there, both cases now right; scx refuses a spindle torus surface, `Torus::new` SelfIntersecting).

### `near-tangent-line-cone-crossing-error`

**A line that crosses a cone twice, very close together, is reported as an error.**

- Input: a nearly tangent line and a cone whose crossings are 1.1e-8 apart.
- Truth: two crossings (independent solver).
- solidcore: the error `no intersection was found`.
- scx: both crossings.
- Evidence: `KNOWN_TANGENT_LINES` in `crates/scx-pin-record/tests/pin_geom_truths.rs`; research 64 §5.3 has the input.
- Seen: current pin.

### `oblique-section-drops-to-constant-height`

**An oblique section of a cylinder can be projected onto it as a flat circle.**

- Input: a gently tilted ellipse on a cylinder, 28 of 240 random arcs.
- Truth: the exact curve in the cylinder's parameters.
- solidcore: a straight parameter curve at the start point's height. The projection runs at a 3-D tolerance of 10, and takes a gentle tilt for none.
- scx: the exact curve.
- Evidence: `t_pcurve::oblique_cylinder_pcurve`; research 63 §4.14.
- Seen: earlier pin.

### `plane-cone-touch-off-the-cone`

**A plane section near a cone's apex reports a touch point that is not on the cone.**

- Input: a plane touching the cone at its apex, where the apex is outside the cone's extent (15 inputs).
- Truth: no intersection.
- solidcore: a tangent point off the bounded cone.
- scx: no intersection.
- Evidence: `pin_defects::ssi_section_by_plane`; research 63 §5.6.
- Seen: current pin (counts from an earlier one).

### `coaxial-surfaces-misclassified`

**Coaxial surfaces that touch are called crossing, or coincident where they only overlap.**

- Input: a sphere touching a cylinder along its equator (27 inputs); two equal cylinders on one axis (46 inputs).
- Truth: a tangent circle; a coincident region over the shared height.
- solidcore: a transversal circle; tangent arcs along the overlap, or the whole surface.
- scx: right.
- Evidence: `pin_defects::ssi_coaxial`; research 63 §5.7.
- Seen: current pin (counts from an earlier one).

### `boundary-range-ratio-drops-shared-edge`

**A side two NURBS patches share exactly is dropped from their intersection, leaving one touch point.**

- Input: the two toe faces of the PF1035 tee beads at leg 22 (`crates/scx-weld/tests/beads.rs`, `pf1035_branch_beads_leg_22_unite`). The first face's min-u side is the second's max-u side: the straight toe edge from (39.32, 10, 0) to (14.98, 13.25, 0).
- Truth: the edge lies on both patches, within 4e-11 at every station sampled (v = 0 to 1), by an independent evaluation of the two nets. It is a tangent curve of the intersection.
- solidcore: `find_boundary_start_points_under` (`surface_intersector/p3.rs`) solves the second face's max-u side against the first face and gets the whole side as one range, with deviations 1.692e-10 and 8.769e-14 at its ends. Each is clamped to at least `EFF_ZERO` (1e-12), so the ratio is 169. That is over the rule's 100 ("deviation changes too much"), and the side is skipped. Only the touch at (14.98, 13.25) is left, and the trace of a crossing curve runs along the edge within about 1e-4 from 38.84 to 35.51, where it ends at the boundary.
- scx: the edge is a `Tangent` stretch, with each pcurve's distance computed. Crossing curves that run into it end at a node there, and the stretch is split. Both end deviations are at rounding, and the rule reads them as even. The pair as a whole is still refused (row PF1053): the crossing curve's span at (38.845, 10.035), where the normals are 0.025° apart, does not certify.
- Evidence: research 88, "PF1053 step 2 as built"; the pin's solve of that side, run directly from a dump of the two faces.
- Seen: current pin.

### `flat-contact-misread`

**A NURBS patch touching a plane to fourth order is answered with nothing, or a line of such contact with two touch points.**

- Input: the plane z = 0 as a bilinear patch over [-0.5, 1.5] x [-0.5, 1.5], against (1) the biquartic Bezier patch z = (x - 1/2)^4 + (y - 1/2)^4 over the unit square, and (2) the quartic-by-linear strip z = (x - 1/2)^4, 0 <= y <= 1. Each net's control heights are +-1/16 (the Bernstein coefficients of (x - 1/2)^4).
- Truth: closed form. (1) touches the plane at (1/2, 1/2, 0) alone; (2) along the segment x = 1/2, z = 0, 0 <= y <= 1. At both the relative curvature form is zero, so neither surface's curvatures tell a touch from a curve of contact.
- solidcore: `global_surface_intersect_with_partial` at tolerance 5e-6, in either order: (1) no curve and no point; (2) two `Touching` points, at (0.49998, 0, 0) and (0.49998, 1, 0), the line's ends on the strip's sides. Where the pin's trace meets such a point, `adv_compute_singularity_point` (`intersect/adv_surface_intersector.rs`) calls it a tangent point or a coincidence, a curve of one point, whatever the contact beyond it.
- scx: (1) right: one touch at (1/2, 1/2, 0), certified, in either order (the flat valley's box holds every critical point and is shallow; row PF1072; `crates/scx-ssi/tests/survey.rs`, `an_isolated_contact_of_order_four_is_a_touch`). (2) right, sampled: `intersect_sampled` answers the segment as one tangent curve from side to side, owing `TangentTrace`, the same bits in either order; `intersect` refuses it, `ssi_singular` (`DegenerateForm`), as it has no proof of a curve of contacts (`a_contact_of_order_four_along_a_line_is_refused_certified_and_traced_sampled`). The pin's tangent pass cannot trace it for two reasons. Its probe circle (radius 2e-3 model sizes) lies inside the band where the surfaces are within the tolerance (about the fourth root of the tolerance wide), so it sees a coincident patch. And its corrector's damping floor of 1e-12 stalls each solve about 1e-3 off the line, so the march stops halfway along.
- Evidence: research 88, "ssi port slice 5 as built", "ssi port slice 7 as built" and "ssi port slice 8 as built"; the pin run directly on the two pairs.
- Seen: current pin.

### `antiparallel-planes-called-coincident`

**Two parallel planes facing opposite ways are called the same plane, however far apart.**

- Input: any two planes with opposite normals.
- Truth: no intersection unless the distance is zero.
- solidcore: coincident.
- scx: right.
- Evidence: `pin_defects::gu_intersect_two_planes`.
- Seen: current pin.

### `best-fit-plane-ignores-points-below`

**A set of points bent below its plane passes as planar.**

- Input: points whose largest distances from the best-fit plane are on the negative side.
- Truth: the largest absolute distance.
- solidcore: the gap is the largest signed distance, so points below the plane count for nothing. The same fit drives the pseudo-box built from points, whose box can then be far from tight.
- scx: right.
- Evidence: `pin_defects::gu_best_fit_plane`, `ps_set`, `ps_tight_about`, `ps_with_normal`.
- Seen: pin 3c52d2d4a3 and earlier. Fixed in the pin at #33700 (pin 6ead6f50ca): the gap is the absolute distance; its tests (issue 33608) are ported as scx-algo `geom_fit_truth::the_plane_gap_counts_a_bump_on_either_side` and `point_set_truth::a_point_set_sees_an_outlier_below_its_plane`.

### `profile-crossing-missed-when-nearly-parallel`

**Two profile lines crossing at a very small angle are treated as parallel.**

- Input: two lines whose cross product is within 1e-14 of the product of their lengths.
- Truth: one crossing.
- solidcore: none, or the ends of an overlap that is not there.
- scx: the crossing, seen on lines as little as 1e-9 apart.
- Evidence: research 74 (profile crossings); solidcore `prism/profile/crossing.rs`, `line_line`.
- Seen: current pin by reading the source.

### `self-crossing-loop-given-a-turn`

**A loop that crosses itself is read as a simple counter-clockwise one.**

- Input: A(0, 0), B(1e-3, 0), C(0.3, 0.9), D(−0.1995, −7e-7), E(0.2005, 7e-7), F(0.25, −0.8).
- Truth: edge DE crosses AB (exact signs), so the loop has no turn.
- solidcore: a counter-clockwise turn. A crossing is ignored if its signed areas are within 1e-9 of the size squared, which is large against a short edge.
- scx: none.
- Evidence: scx test `a_short_edge_crossed_nearly_along_it_is_seen`; research 88, "PF25 as built"; solidcore `geom/curve_sweep.rs`.
- Seen: current pin (the band is still in the source).

### `flush-contact-without-overlap`

**Two faces in one plane count as in contact even where they do not overlap.**

- Input: two coplanar, opposed faces side by side.
- Truth: no contact.
- solidcore: tests one face's centroid against the other's plane, and never asks whether the faces overlap.
- scx: asks.
- Evidence: `crates/scx-bodyq/tests/flush_contact.rs`.
- Seen: pin 3c52d2d4a3 and earlier. Fixed in the pin at #33702 (pin 6ead6f50ca): `flush_contact_points` asks for a positive-area overlap (a face point strictly in the other face, or an edge entering it); its test `issue_33609_flush_contact_requires_face_overlap` is ported as `faces_on_one_plane_are_flush_only_over_a_positive_area`. The pin still answers a face's centroid, scx the overlap's regions and area.

### `ray-along-box-never-leaves`

**A line running along a box but outside it is said never to leave it.**

- Input: a line parallel to both pairs of sides, starting outside the box.
- Truth: the line is never in the box.
- solidcore: the same answer as for a line inside, `None`.
- scx: tells the two apart.
- Evidence: `crates/scx-frames/tests/corners.rs`, `a_line_along_a_slab_never_leaves_it_and_along_both_never_leaves`; solidcore `query/section_corners.rs`.
- Seen: current pin by reading the source.

### `crossing-of-a-large-box-lost`

**A line through a single point of a large box is said to miss it.**

- Input: an infinite line touching a 2-D box at one point, with large coordinates.
- Truth: one point (exact arithmetic).
- solidcore: no intersection; rounding loses it.
- scx: the point.
- Evidence: `pin_truths::e2_intersect_with_infinite_line`.
- Seen: current pin.

### `odd-order-crossing-line-off-and-doubled`

**A wall crossing a cylinder along a line where their normals are parallel is placed up to 7e-5 off the line, and in one operand order traced twice.**

- Input: the cubic Bezier wall `x = 10 - y^2 / 20 + c y^3` (`y = -3 + 7.1 u`) extruded 20 along `z`, against the cylinder of radius 10 about `z` over 1 radian each side of `x`, at tolerance 1e-6, `c = +-0.01`.
- Truth: on the cylinder `x = 10 - y^2 / 20 - y^4 / 8000 - ...`, so the gap is `c y^3 + y^4 / 8000 + ...`: one crossing line `x = 10, y = 0`, where the normals are parallel (a crossing of the third order), 20 long.
- solidcore: `global_surface_intersect` gives a `Tangent` curve whose points stand up to 6.9e-5 (`c = 0.01`) and 5.7e-5 (`c = -0.01`) from `y = 0`, where the gap is below the rounding. With the cylinder first and `c = 0.01`, it gives two `Tangent` curves, the second running back over the first.
- scx: the closed extrusion route places the line at the simple zero of the gap's second derivative, `y = 0` to 1e-12, one `Tangent` line in either order (row PF2036). Before PF2036 it was a `Transversal` line 2.6e-5 off.
- Evidence: `scx-ssi` `tests/tangent.rs::a_wall_extruded_along_a_cylinder_crossing_it_to_an_odd_order_is_one_tangent_line`; a pin probe of the same pair (`Surface::global_surface_intersect`, both orders).
- Seen: pin 303f928276.

### `plane-saddle-node-extra-curves`

**A pin bug: a plane through a NURBS saddle's node answers six curves, one of them 0.37 off both surfaces, with or without a knot line through the node.**

- Input: the bicubic net `z = 0.04 (x - 2.5)^2 - 0.02 (y - 5)^2` over `[0, 10]^2` (`x = 10 u`, `y = 10 v`), cut by the plane `z = dz` (scx-ssi `general::tests::knot_saddle`, row PF3656's probe). Knots at `u = 0.25` (the node's line) simple, triple, a float apart, or none; a `v` knot at 0.5 through the node as well (a corner of four pieces).
- Truth: at `dz = 0` the two lines `y - 5 = ±sqrt(2) (x - 2.5)` crossing at the node `(2.5, 5, 0)`: four arms, length `5 sqrt(3) + 5 sqrt(3/2)` = 20.907703. At `dz = ±1e-6` two hyperbola branches of the same length to 1e-6.
- solidcore (ba1011fe0d, release probe of the plane x NURBS intersection): 90 of the 96 cases with `dz` 0, ±1e-12 and ±1e-9 over twelve knot layouts, the knotless net included, answer 6 curves of length 34.707845 (one 7), the worst traced point 3.7e-1 off the surfaces; the truth's points are all covered (to 3e-8 at `dz = 0`), so the extra curves are added, none lost. Only the layout with knots 1e-9 either side of the node answers near the truth (4 or 5 curves, 20.9077). At `dz = ±1e-6`: 2 curves, 20.9077, right.
- scx: four arms meeting at one node, length 20.907703, every point on both surfaces to 2e-9, at `dz = 0` for the knot layouts the row names and for none; at `dz = -1e-12` with the knot a float apart (the branches pass within the coincidence: one node). Layouts with three or more knots a few floats apart (`ulp1x2`, `mixed`, `spread64`, `many`, `air4`) refuse `Unresolved` at the node, as on main.
- Evidence: research 88, "PF3656 (saddle-knot-1) as built".
- Seen: pin ba1011fe0d.

## Hidden lines

### `rim-graze-point-dropped`

**A plane face whose side just touches a sphere's equator gets no intersection, though the faces meet at that one point.**

- Input: the unit sphere about the origin, whole, against the face of the plane `z = 0` over `x` in `[1, 5]`, `y` in `[-5, 5]` (the pr28313 probe's tan-out), at tolerance 1e-6.
- Truth: the plane holds the equator `x^2 + y^2 = 1`, and the face the part of it with `x >= 1`: the one point `(1, 0, 0)`, on the face's side.
- solidcore: `global_surface_intersect` (its default route) gives no curves, either order. Its `ssi` route gives two `Crossing` curves 1.5e-4 long each side of the point, their far ends 1.1e-8 outside the face.
- scx: one touch at `(1, 0, 0)` in every pairing of NURBS and analytic sides (rows PF2112, PF2111).
- Evidence: `scx-ssi` `general::tests::field::an_equator_touching_a_faces_side_is_one_touch`; a pin probe of the same pair (`solidcore_ssi::intersect`, `Engine::Port` and `Engine::Ssi`, both orders).
- Seen: pin 303f928276.

### `hidden-line-sliver-missed`

**A short visible or hidden stretch of a curved edge is missed.**

- Input: a face that turns towards the viewer within a 32nd of an edge.
- Truth: the exact turning points on the edge.
- solidcore: samples each curved edge at 32 points, and loses a sliver of 1.4% of a rim.
- scx: exact where the edge's faces have closed forms. An edge of a face with none (NURBS, procedural) takes the pin's 32 samples (`scx_hlr::outline::sampled`, `Owed::OutlineSampled`, PF4680), so this bug is carried there until the Owed proof (PF4691) lands.
- Evidence: research 74 §43; `crates/scx-hlr/src/outline.rs`; solidcore `hlr.rs`, `eval/outline.rs`.
- Seen: earlier pin. The 32 samples are still in the current source.

### `edge-on-arc-line-short`

**An arc seen edge-on in a projected outline is drawn as a line that stops short of the arc's reach.**

- Input: a conic piece of an outline (a rim of a partial cylinder, a silhouette) whose control lies on its chord's line, and which runs past an end and back; e.g. a unit circle's arc seen edge-on with its extreme between two samples.
- Truth: the line from the conic's least to its greatest reach along the chord, at the zeros of its hodograph (closed form).
- solidcore: `flat_conic` takes the reach at 65 even parameter samples, short by up to 4.3e-4 of the radius (0.043 mm on a radius of 100; 1.4e-5 on the pin's own test conic).
- scx: exact (`scx_planar::tidy::flat_conic`, PF4722).
- Evidence: solidcore `eval/outline/pieces.rs` `flat_conic`; scx test `tidy::tests::a_conic_seen_edge_on_is_the_line_it_covers`.
- Seen: pin a10f65bfd5.

## Files in and out

### `step-units-guessed`

**A STEP file with missing, conflicting or odd units is read at the wrong size without a word.**

- Input: a file with no length unit, two length units, several uncertainties, or an SI base unit that is neither metre nor radian.
- Truth: ISO 10303: the units are the file's, and a file without them has no size.
- solidcore: takes millimetres and radians, the last unit, the last uncertainty, and a factor of 1.
- scx: refuses or reports it, and takes the largest uncertainty.
- Evidence: `t_p21.rs` (`PinUnits`); research 74 §23; solidcore `solidcore-step/src/units.rs`.
- Seen: current pin.

### `step-offset-past-curvature`

**A STEP offset surface that passes its basis's centre of curvature, and so folds, is read as a surface.**

- Input: an `OFFSET_SURFACE` 2.5 in (against STEP's normal) of the ellipse 9 by 4 extruded along z, over the angles -1 to 2 (solidcore's own test `offset_of_a_spline_is_its_certified_offset`).
- Truth: the ellipse's radius of curvature at the ends of its major axis is `4^2 / 9 = 16 / 9 < 2.5` (closed form), so the offset passes the centre of curvature at angle 0 and folds there; the file's `self_intersect .F.` is wrong too.
- solidcore: `swept::offset` takes the kernel's certified offset of the sweep's spline, which bounds the distance from `S + d N` but not the fold, and reads the folded surface.
- scx: refuses it, `Offset(Definition(SelfIntersecting))` (the fold check of `scx_surface::Offset`); 2.5 out and 1.5 in build.
- Evidence: `crates/scx-step/src/geom/swept_truth.rs`, `an_offset_of_an_extruded_ellipse_is_its_certified_offset`; research 88, "io5 port slice 2 as built"; solidcore `solidcore-step/src/topology/swept.rs` (`spline_offset`).
- Seen: current pin (source read).

### `sphere-seam-loop-read-as-slit`

**A ball less a cap, its sphere face's seam written pole to pole as a loop of its own beside the cap's hole, is read as the cap.**

- Input: a ball of radius 5 at the origin less the cap past x = 3 (height 2): one sphere face bounded by the cap's circle (centre (3, 0, 0), radius 4) and by a second loop, the meridian from pole to pole through (-5, 0, 0) out and back; one plane face at x = 3 (scx-step `sc_b20_step::sphere_with_a_cap_hole_and_a_pole_to_pole_seam_loop_keeps_the_ball_side`, row PF3779).
- Truth: the ball's side, `4/3 pi 125 - pi 2^2 (15 - 2) / 3 = 448 pi / 3 = 469.1445029361` (closed form), area `2 pi 5 8 + 16 pi = 96 pi`.
- solidcore (ba1011fe0d, SolidCraft's `kernel-solidcore` `step_import` and `measure`, release): 54.4542726622 (`52 pi / 3`, the cap), area 113.0968, with the warnings "1 slits of no area left out of the faces they lie in", "1 faces turned over" and "solid turned outward". It drops the seam loop as a slit (one this face alone uses, not the outer bound), which leaves the face bounded by the circle alone, and the side is then chosen from the loop's sense, the cap's.
- scx: builds the truth, Full clean: the loop is a slit touching no other loop, so the seam pass completes the face along it. A seam loop whose two ends lie on two other loops (a cylinder's seam beside its rims) is spliced into them as the face's seam (PF3779); there scx and the pin agree (785.398).
- Evidence: research 88, "step-import-3 slice 1 as built".
- Seen: pin ba1011fe0d. Fixed in the pin by #34295 (`mark_seam_outer`, seen at bbb1e5b47b): a slit from pole to pole along a meridian clear of the other loops is made the outer bound and kept. scx ports that test (row PF5714, `seam_slit_outer`).

### `part21-grammar-accepted-or-garbled`

**The STEP text reader accepts text the grammar forbids, and garbles some it allows.**

- Input: `#n=();`, `B(1,2)` and `B()` as typed values, `.A-B.` as an enumeration, `\PA\\S\a` in a string.
- Truth: the ISO 10303-21 grammar. The first four are errors and the string is `á`.
- solidcore: accepts the first four, and leaves the string as written.
- scx: refuses them, and decodes the string.
- Evidence: `pin_defects::p21_empty_complex`, `p21_typed_many`, `p21_typed_none`, `p21_enum_dash`, `p21_page_latin`.
- Seen: current pin.

### `iges-surface-altered-on-read`

**Reading an IGES spline surface can change its shape.**

- Input: an IGES 128 surface with a break or with surplus end knots.
- Truth: the surface the file defines.
- solidcore: "repairs" it by averaging control points, and reads only a prefix of arrays that are too long.
- scx: keeps the surface, or refuses.
- Evidence: `pin_defects::iges_128_surface`; research 63 §2.7 (NS5).
- Seen: current pin.

### `iges-empty-header-string-0h`

**The IGES writer writes an empty author or organization as `0H`, which is not an IGES string.**

- Input: an IGES export whose header has no author or no organization (global fields 21 and 22).
- Truth: IGES 5.3's string form is a Hollerith count of at least one; a field with no value is left null (two delimiters together), which a reader takes as the field's default (none).
- solidcore: the export's `holl` (crates/kernel-solidcore `iges_out.rs`) writes `0H` for an empty string, though its own colour writer leaves an empty name out for this reason.
- scx: writes a null field for every empty string (`scx_iges` `text::holl`); the author and organization read back empty and the fields after them keep their places. Test: `crates/scx-iges/tests/iges.rs`, `an_empty_author_or_organization_is_a_null_global_field`.
- Evidence: research 88, "PF2975 as built".
- Seen: current pin (source read).

### `faceted-import-short-vectors`

**Small parts in a faceted import get wrong sweeps, arcs and half spaces.**

- Input: a sweep direction shorter than 1e-12; an arc through three points whose cross product is under 1e-12; a half space with a normal that is not of unit length.
- Truth: the direction, the arc and the plane do not depend on scale.
- solidcore: a sweep up to 1e12 times too long or with no volume; a chord in place of the arc; a wrong answer to whether the half space is square to its prism.
- scx: right at any scale.
- Evidence: research 88, "LP2-B1"; solidcore `faceted_exchange/decode_geometry.rs`.
- Seen: current pin by reading the source.

### `record-round-trip-drifts`

**Saving and reading a body again and again keeps changing the record.**

- Input: 474 exported bodies.
- Truth: the second trip should write what the first did.
- solidcore: 86 are equal on the second trip, 226 settle later, and 154 still change after six. Plane origins move by up to 105 mm within their plane. Mass stays within 1.1e-14, so the solid is right and the record is not stable.
- scx: the fault was measured on solidcore only.
- Evidence: [issues-as-filed/j-record-round-trip-not-stable.md](research/issues-as-filed/j-record-round-trip-not-stable.md) (#21927, open when last looked at).
- Seen: earlier pin.

### `inside-out-void-shells-counted-as-material`

**A record whose void shells are turned inside out is taken as it is, and the voids are counted as material in the volumes the pin reports.**

- Input: the feature-executive fixture `Platte` (upstream `extended_surface_9_Platte`), a plate with four cylindrical voids of radius 2.1 and length 18 (record regions 2-5, shells 1-4). Each void's faces are marked forward, but their natural normals point out of the void and into the material. The record's own convention is that closed-shell normals point out of the material.
- Truth: each void is `pi 2.1^2 18` = 249.379625, so the four take 997.518499 off the plate. scx's opened input is 1309476.821192 (certified mass, the voids subtracted). With the face-80 pocket filled by the pin's own feature volume 25909.642982 (which holds no void), the base is 1335386.464174.
- solidcore: its base volume is 1337381.501173. That is 1995.036999 over the truth, exactly `8 pi 2.1^2 18`, the four voids added instead of taken off (the pin's base less that is the truth to 1e-9).
- scx: under `Trust::Heal`, `scx_import_sc::open` reverses each closed shell found inside out in place (its faces' sides swapped, every id kept, a `ShellReversed` warning on the shell). Under `Trust::Exact` it refuses `Orientation(Inward)`. The replay judges the case by the truth (`FE_TRUTH`). scx then refuses the defeature itself (`Delete:NeighbourCount`), so the base is not compared yet.
- Evidence: `crates/scx-difftest/tests/diff/t_defeature_replay.rs` (`FE_TRUTH`), `crates/scx-import-sc/tests/open.rs`; research 88, "blend-misc12 slice 1 as built".
- Seen: current pin (the recorded golden volume).

## Meshes

### `display-mesh-folds`

**The display mesh of a rounded tube under a flange folds back on itself 2835 times.**

- Input: the body of `report-round-branch-tube-under-flange-ledge` after its four rounds of 1, with a diagonal of 163.2. It is meshed at `MeshTolerance::display`, a chord with a turning angle of 20°, for chords from 0.02 to 0.002 of the diagonal.
- Truth: no two triangles side by side are over 171.9° apart. The body's faces are smooth, and its sharpest edge is a knife edge of 16°, where the normals are 164° apart.
- solidcore: 2835 pairs over 171.9° apart, in 16,888 triangles at 0.02 to 0.005 and 16,960 at 0.002, with no error and no face named as over its tolerance. With the chord alone it has none.
- scx: none, at the display setting or with the chord alone.
- Evidence: the mesh oracle of `scx-testkit` (`mesh::violations`) on both meshes; research 88, "PF905 as built".
- Seen: current pin.

### `mesh-fold-keeps-overlapping-faces`

**A mesh folded back in one plane converts to a body with two faces lying on each other.**

- Input: the pin's #24237 test `coplanar_triangles_facing_opposite_ways_stay_separate_faces`. It is a pyramid on the concave quadrilateral (0, 0, 0), (5, 8, 0), (10, 0, 0), (5, 2, 0), apex (5, 4, 6), its base split along the outside diagonal. So the triangle (0, 0, 0), (10, 0, 0), (5, 2, 0) lies inside the base triangle and faces the other way.
- Truth: the solid is the pyramid on the quadrilateral, of area 30 (closed form), so the volume is 60. Its boundary is 5 faces, the base being the quadrilateral. No point of the base plane outside the quadrilateral is on the solid.
- solidcore: 6 faces. The base triangle (area 40) and the fold (area 10) are kept as faces that overlap over the fold's 10 mm2, facing opposite ways. The volume is right (60), but the boundary is not the solid's: the fold's area is in two faces and in neither side of the solid.
- scx: 5 faces, volume 60. The fold cancels exactly against its host. A fold not proved exact is refused `FoldedFace` (`crates/scx-mesh/tests/faceted.rs`, `coplanar_triangles_facing_opposite_ways_stay_separate_faces`, `a_fold_not_exactly_in_its_hosts_plane_is_refused`).
- Evidence: the pin's own test assertions (6 faces, volume 60) and the closed form; research 88, "PF fixes 3 slice 1 as built".
- Seen: current pin, by its test.

### `dimple-near-pole-mesh-fold`

**A ball dimpled a hair from its cutter's pole meshes with a triangle folded over at the pole, or not at all.**

- Input: brep-bench `singular/ball-dimpled-a-hair-from-its-cutters-pole`: a ball r 10 at the origin less a ball r 0.8 at distance 10.4, height 5.501, turned 120 deg about z. The small ball's pole lies 80 nm inside the large one, so the dimple's rim passes about 0.1 um from it. Meshed by chord alone at 5e-5 of the box's diagonal (the brep-bench runner's), 0.01, 0.1 and 1.
- Truth: the dimple is part of the small sphere, smooth, with its normal pointing into the small ball everywhere, so no triangle of it faces the other way.
- solidcore: at 0.01 and 0.1 one triangle of the dimple, with a corner at the pole, faces out of the small ball (1 of 200 and 1 of 23), with no error and no face named over its tolerance. At the runner's chord the dimple is left unmeshed ("its pcurve is 0.0185 mm off the edge"), and at 1 it is left unmeshed ("boundary winds around the surface").
- scx: meshed at every chord, with no violation and the volume within the chord's bound (PF1558, `scx-boolean lens_near_pole::ball_dimpled_a_hair_from_its_cutters_pole_meshes_at_every_chord`).
- Evidence: a pin probe of `solidcore_tess::plan` at each chord, each triangle on the small sphere tested against the sphere's normal at its centroid; the mesh oracle of `scx-testkit` on scx's mesh; research 88, "tess-pole1 port slice 1 as built".
- Seen: pin `303f928276`.

### `grid-thinned-chord-not-held`

**A face whose lattice would pass 150 000 points is thinned to that many and meshed, recording `Cap::GridThinned` but not holding the chord.**

- Input: brep-bench `sweep/helical-pipe-forty-turns`, a pipe swept forty turns along a helix, meshed at the runner's chord of 2.5e-4; its wall is a NURBS face of about 300 000 lattice points a turn (11.2M in all).
- Truth: the closed-form volume of the pipe, and the sag of a triangle against the face: a mesh at chord c is within c of the face everywhere.
- solidcore (`ba1011fe0d`): `grid::thin` cuts the grid to `MAX_FACE_GRID` (150 000 points) after `uv::divide` has chosen its lines (at most `MAX_LINES`, 8192), and records `Cap::GridThinned`. The mesh is built, with no error, but its triangles are far longer than the chord asked, so the sag is over it and nothing in the answer says which bound holds.
- scx: the lattice is bounded by the work budget and the `u32` index (`u32::MAX / 4` points), not by a cap; the face is meshed at its chord (57 s and 3.5 GB for the forty-turn pipe), or refused as `TessError::Exhausted` when the budget runs out, or `FaceTooFine` past the index. The slowdown against the pin is SD286.
- Evidence: scx-tess grid.rs `a_lattice_of_more_than_four_million_points_is_laid`, `a_lattice_past_the_budget_is_refused_without_laying_past_it`; scx-make tests/helix_tess.rs; research 88, "PF2432 as built". Row PF2432.
- Seen: current pin, by its source.

### `loft-display-mesh-misses-chord-and-angle`

**A fuselage loft meshed at chord 0.1 has triangles up to 0.109 off the face, and the display angle of 20 deg is missed by a triangle whose corner normals turn 84 deg.**

- Input: the aircraft fuselage of PF2872, a closed loft (degree 3 along it) through 28 sections of 120 cubic pieces each, stations 360 to 985 mm; its skin is one NURBS face. Meshed by `solidcore_tess::plan` by chord alone at 0.1 and 0.0625, and with the display angle (`MeshTolerance::display`, 20 deg).
- Truth: the distance of each triangle's points (each triangle cut 4 to 6 times each way) from the pin's own skin surface, its foot found by scx's certified inversion (`Surface::invert`); the turn of the surface normal between a triangle's corners. A mesh at chord c is within c of the face everywhere; under an angle bound the normal turns at most the angle across a triangle.
- solidcore (`ba1011fe0d`): at chord 0.1, 24 302 triangles; the worst lies 0.1094 off the face and 17 lie past 0.1. At chord 0.0625, 33 184 triangles; the worst lies 0.0879 off and 8 lie past 0.0625. With the display angle the counts are 24 800 and 33 192 and the worst deviations the same; one triangle's corner normals turn 83.9 deg (the face's facet leans 71.8 deg from the surface there, where the skin bends at under 1 mm radius). Its sizing (`mesher::size`, `mesher::uv::divide`) and its triangle check (`mesher::sag`) read the sag at a few sample points, so nothing holds it between them.
- scx: every triangle is held to the chord by its proved bound (worst bound 0.09997 at chord 0.1, 0.0625 at 0.0625); the deviation measured the same way is at most 0.084 and 0.053. scx gives more triangles for it (PF2872 compares the counts).
- Evidence: a pin probe of `solidcore_tess::plan` that writes the mesh and the skin surface, read back by an scx probe that measures each triangle as above; research 88, "PF2872 slice 1 as built". Row PF2872.
- Seen: pin `ba1011fe0d`.

### `ball-strip-meshed-onto-box-corner`

**A ball nicked by a box's corner edge meshes the ball's thin strip over the edge as the edge itself, so one segment of the display mesh is a side of four triangles.**

- Input: SolidCraft's case of row PF3640: the ball of centre (14.938670915913058, 13.171055926570212, 22.792862182703146), radius 9.104281534836868, less the box from (10.966927336824401, 5.007326404301019, 0) to (13.966927336824401, 8.007326404301019, 23.864512514165163) (6 faces). The box's vertical corner edge lies 0.03 mm inside the ball from z 22.11 to 23.48, so the ball's face runs over it as a strip that deep. Meshed by chord alone at a hundredth of the vertices' box diagonal (0.2035) and at 0.05 to 0.5.
- Truth: the ball's strip and the two box walls meet only along the edge's two ends' arcs and the edge, so in a closed mesh of the body each segment is a side of exactly two triangles. The ball's chord between the edge's two ends sags 0.026 from the ball (1.37 long, radius 9.1), so it is within every chord above, but it lies on the edge's segment: a mesh taking it has that segment on four triangles, the body touching itself there.
- solidcore (`ba1011fe0d`, `solidcore_tess::plan` then `TessPlan::evaluate`, sides welded by exact position): at every chord from 0.05 to 0.5 one side, (10.9669, 5.0073, 22.1097) to (10.9669, 5.0073, 23.4760), is on four triangles (the two walls' and two of the ball's); every other side is on two. No error, no face named.
- scx: the ball's face splits that chord at its middle on the ball, so the segment is on the two walls' triangles alone (row PF3640, `scx-boolean sphere_box_meshes`). Before, scx refused the display plan, `Crack` on the edge.
- Evidence: a pin probe counting each side's triangles in the evaluated mesh; scx-tess `cracks`' census of the same mesh; research 88, "PF3640 (crack-tess-1) as built".
- Seen: pin `ba1011fe0d`.

### `flat-fill-hidden-centre-near-duplicate`

**The flat fill of a planar face adds a skinny triangle's circumcentre across a segment from the triangle, and two such triangles on one circle each add it, two points 3e-13 apart.**

- Input: scx-algo `cdt::tests::a_centre_across_a_segment_from_its_triangle_is_not_added` (outside PR #89): a 31.7 by 65.3 outline with an eight-sided hole whose top lies 0.053 under the outline's top, filled with the boundary kept whole at 15 deg, least side 5e-5.
- Truth: the strip between the hole's top and the outline's top is two triangles whose four corners lie on one circle, so their circumcentres are one point; it lies across the hole's top from both, so inserting it removes neither (the cavity stops at the segment, Shewchuk 2002). A fill that adds it once leaves both triangles; adding it twice puts two points a rounding apart.
- solidcore (spade 2.15.1 `refine` with the pin's flat-fill parameters as `mesher::cdt::triangulate_impl` sets them: `keep_constraint_edges`, `exclude_outer_faces`, the same angle, least area and most points): 16 points added, the closest two 3.06e-13 apart; spade locates the centre from the triangle's corner without stopping at segments.
- scx: before PR #89 the same, 2.98e-13 apart, and the face refused as `TessDefect::Duplicate`; now a centre its triangle cannot see is not added: 15 points added, closest two 0.496 apart.
- Row: none (scx right).
- Evidence: a probe of spade with the pin's parameters on the test's input; the scx test above.
- Seen: spade 2.15.1 as the current pin uses it.

## Curves and surfaces

### `deform-kept-tangent-turns-end-over`

**Moving a spline's end while asking for the tangent it already has turns the end over.**

- Input: `BSplineCurve::deform_to_end_point_targets` with a specified tangent parallel to the curve's own at that end, in the same sense.
- Truth: the end region needs no turn; the least rotation taking a direction to itself is the identity, so the region is only translated.
- solidcore: builds the "from" and "to" frames with the same arbitrary second axis and negates the "to" one, a half-turn about the tangent. The end region is turned over: its curvature points the other way, though the tangent is the one asked.
- scx: the least rotation, none here (`crates/scx-curve/src/deform.rs`).
- Evidence: by reading `nurbs/b_spline_curve_n_lib.rs` (`make_unit_ortho_into`, `start_to_y = -start_to_y`); `crates/scx-curve/tests/blend_deform.rs`, `the_tangent_it_has_keeps_the_end_region`.
- Seen: current pin, by reading.

### `deform-rational-end-tangent-weighted`

**Moving a rational spline's end with a tangent asked gives another tangent.**

- Input: `BSplineCurve::deform_to_end_point_targets` on a rational curve whose first two (or last two) weights differ, with a specified tangent.
- Truth: the end tangent of a rational curve is along `P1 - P0` of the points themselves (its derivative is `w1/w0 p (P1 - P0)`).
- solidcore: reads the current tangent from the homogeneous points (`drop_w`, `w1 P1 - w0 P0`), so the rotation it makes starts from the wrong direction and the end's new tangent is not the one asked.
- scx: reads it from the points (`crates/scx-curve/src/deform.rs`).
- Evidence: by reading `nurbs/b_spline_curve_n_lib.rs`; `crates/scx-curve/tests/blend_deform.rs`, `a_rational_curve_gets_the_tangent_asked`.
- Seen: current pin, by reading.

### `spline-tangent-backwards-at-cusp`

**A spline's tangent at a cusp points backwards or is zero.**

- Input: a spline with a zero first derivative at the parameter asked (17 inputs).
- Truth: the direction from the first non-zero exact derivative.
- solidcore: a fallback whose sign depends on which half of the domain the parameter is in.
- scx: right.
- Evidence: `pin_defects::curve_nurbs_tangent`; research 63 §3.11.
- Seen: current pin.

### `spline-degree-raise-unstable`

**Raising the degree of a spline with clustered knots gives a very different curve.**

- Input: clustered knots, for curves and surfaces.
- Truth: the same curve, evaluated in exact rationals.
- solidcore: off by 2 to 1e32, with zero or negative weights.
- scx: exact to rounding.
- Evidence: `pin_defects::nurbs_elevate_exact`, `nurbs_surface_elevate`; research 87, QK12b.
- Seen: current pin.

### `spline-split-across-a-break`

**A knot inserted into, or a split of, a spline with a break runs across the break.**

- Input: a spline with an interior knot of multiplicity degree + 1.
- Truth: the two pieces either side, which do not join.
- solidcore: builds a curve across the gap.
- scx: refuses, or keeps the pieces.
- Evidence: `pin_defects::nurbs_insert_knot`, `nurbs_split`.
- Seen: current pin.

### `spline-span-off-by-a-piece`

**A parameter within 1e-12 of a knot can be given the wrong piece of a spline.**

- Input: a spline with knots closer together than 1e-12.
- Truth: the piece the parameter is in.
- solidcore: an absolute 1e-12 moves the ends past such knots.
- scx: compares the knots themselves.
- Evidence: `crates/scx-nurbs/src/knots.rs`.
- Seen: earlier pin.

### `spline-surface-accepts-nonsense`

**A spline surface can be built from NaN weights, NaN knots or infinite points.**

- Input: any of these.
- Truth: there is no such surface.
- solidcore: builds it, and later answers are NaN.
- scx: refuses.
- Evidence: `pin_defects::nurbs_surface_new`, `nurbs_surface_from_homogeneous`; research 63 §2.7.
- Seen: current pin.

### `curve-built-from-no-direction`

**Lines, circles and ellipses are built from sizes and directions that define none.**

- Input: a line with a zero or non-finite direction, a segment between two equal points, a circle of infinite radius, any ellipse or other conic radii.
- Truth: there is no such curve.
- solidcore: a NaN line; the X axis over [0, 0] for the segment; a conic of any size.
- scx: refuses.
- Evidence: `pin_defects::curve_line_new`, `curve_line2_new`, `curve_line_through`, `curve_circle_new`, `curve_circle2_new`, `curve_ellipse_new`, `curve_ellipse2_new`; the table in `crates/scx-curve/src/error.rs`.
- Seen: current pin.

### `perspective-derivatives-wrong`

**Derivatives of a curve under a perspective map are wrong.**

- Input: a curve mapped by a projective matrix, and its first and higher derivatives.
- Truth: the quotient rule.
- solidcore: projects each derivative as if it were a vector at the point already projected. A spline surface mapped by such a matrix has each point divided by its own row.
- scx: the quotient rule.
- Evidence: `crates/scx-curve/src/projected.rs`, `crates/scx-nurbs-surface/src/edit.rs`; research 86, IN3.
- Seen: earlier pin. Fixed in the pin at #34011 (pin 8bab5bcad1) for a projected curve: its derivatives are those of the projected curve, by Leibniz on the quotient; its test case (the line (t, 0, 1 + t) seen from the origin on z = 1: Q' = 4/9, Q'' = -16/27 at t = 0.5) is ported as scx-curve `projected.rs` `a_line_seen_from_the_origin_has_the_quotients_derivatives`. The spline surface mapped by a projective matrix is not touched by #34011.

### `surface-jet-one-sided-at-seam`

**A surface's derivatives on its seam are those of the wrong side.**

- Input: a periodic surface evaluated exactly on its seam.
- Truth: the closed-form derivatives.
- solidcore: its spline clamps to the last piece and gives that side's value.
- scx: right.
- Evidence: research 63 §4.6.
- Seen: earlier pin.

### `degenerate-row-test-depends-on-position`

**Whether a spline surface has a collapsed edge depends on where it is.**

- Input: a small row of control points near the origin, or a collapsed row away from it.
- Truth: the row's own extent.
- solidcore: compares the largest absolute coordinate, so it flags the first and misses the second.
- scx: uses the extent, and clears the row where the surface is proved regular (its normal vanishes nowhere), so an off-surface row pinches nothing (PF2123: the smooth loft through circles of radii 20, 10, 20 has its middle row on the axis; the pin passes it only because that point is 20 from the origin).
- Evidence: `crates/scx-surface/src/health.rs`; research 88, "PT44" and "check-loft-1 slice 1".
- Also (PF2543, 12-09; PF2551, 12-18): the rechart's Duffy pole chart at a polynomial corner whose two tangents are parallel and of equal length (every singular corner of SolidCraft's subdivision fits seen so far) has a first row of point size that is not the collapsed pole side; the pin builds that chart and passes it only by this test. scx chooses each singular cell's cut before sewing from the first control rows of both cuts, read against the check's net tolerance with rounding allowed for (`cut` in `crates/scx-make/src/rechart.rs`): the pin's cut where its rows are resolved, the cut through the singular corner where the pin's has a point-sized row and the corner cut's rows are resolved, else the pin's cut as an explicit undecided case. This is not a fix for every corner: weights or very short tangents can make the corner cut's rows point sized too (review 1218zv's rational corner keeps the pin's cut for that reason), and where both cuts collapse scx keeps the pin's chart and its finding. On the cases tested (`scx-make` `tests/rechart.rs`: the pin's own patch, the dissolved-cube fits, the rational and opposite-tangent corners) Full finds nothing; the corner cut's two charts meet at the cusp, which the check leaves as one undecided item (a check gap, not a finding).
- Seen: earlier pin.

### `planar-region-accepts-crossing-loops`

**A planar region can be built from loops that bound no region.**

- Input: loops that cross or touch, a hole outside the outer loop or inside another hole, arcs whose ends are on different circles.
- Truth: not a region.
- solidcore: builds it.
- scx: refuses.
- Evidence: `crates/scx-planar/src/error.rs`.
- Seen: earlier pin.

### `loft-pairing-band-misses-walk-end`

**A loft finds no way to pair two outlines that can be paired.**

- Input: outlines where the matching run ends away from its middle.
- Truth: a pairing that exists, by construction.
- solidcore: the search band is centred on the run's middle and leaves the end outside, so no pairing is found.
- scx: finds it.
- Evidence: `settle` in `crates/scx-make/src/loft/pair.rs`; research 75, MK9.
- Seen: earlier pin.

### `thicken-refuses-far-side-of-creased-cut`

**A sheet that ends at the far side of a creased seam is not thickened, though its mirror image is.**

- Input: half of a drop-shaped wall. The wall's section is the cubic with control points (0, 0), (20, 30), (-20, 30), (0, 0), closed with a corner at its cut, and it is 10 high. The half is u in [0.5, 1], thickened by 0.5 to either side.
- Truth: 10(L/2 ± θ/8), with L = 26.8519943 the half section's length and θ = 2.1587989 the angle it turns through: 136.9584703 on the outside of the bend and 131.5614730 on the inside. The other half, u in [0, 0.5], is its mirror image and has the same two volumes.
- solidcore: builds u in [0, 0.5] (136.9584307 and 131.5614411) and refuses u in [0.5, 1] both ways with `LoopGapUncertified`. Called on the shell executive (`shell_brep`), not through the ops `thicken`.
- scx: the same fault. It builds u in [0, 0.5] (136.9584607 and 131.5614668) and refuses u in [0.5, 1] both ways, as a `LoopOpen` defect, or as `Sheet(Wall)` where the net carries a period.
- Evidence: research 88, PF812 and PF814 under "PF717 as built", from probes that were not kept as tests.
- Seen: current pin.

### `rim-refused-where-seam-is-at-its-cusp`

**A slot's rim is refused where the post's seam is at its end, though its mirror image is blended.**

- Input: the slot and post of #24691 (a bar 20 wide and 10 high with a half round end, its other end running tangentially into a post of radius 10), the post's wall one face with its seam down the cusp (25, -10). The rim at y = -10 is blended alone by 1.
- Truth: the seam does not change the solid, and the body is its own mirror image in y = 0. What comes off is the section over 50: 25 for the chamfer and 50(1 - π/4) = 10.730091830 for the round, so 16258.185307180 and 16272.455215350 are left.
- solidcore: both are refused, `NoRoom(RailLeavesFace)`, at (25, -10, 10). With the seam down (25, 10) instead, the mirror image of this rim (the one at y = 10) is built at the truth, and so is either rim with the seam away from its cusp.
- Cause: `tangent_end_rib` reads the rib's two ends on the post's cylinder one at a time. The end on the seam is read as u = 0 and the other, just short of the seam, as u = 58.18 of 62.83. The first guesses along the rib are then spread over the whole way round, and no station solves (`RibStationNotSolved`). In the mirror image the other end is at u = 4.65, so u = 0 is the right side. The correction was tried in a copy of the code only: with the seam's end read as 62.83 there, both blends build at the truth.
- scx: the truth for both.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `a_slots_rim_runs_out_wherever_the_posts_seam_is`; research 88, "PF936 as built".
- Seen: current pin.

### `round-refused-just-past-a-crease`

**A round is refused at radii from 0.41745 to 0.4175, and built just below and just above.**

- Input: the box of `bug:round-over-a-crease-gets-a-sliver-face`, its upright edge rounded by r from 0.41745 to 0.4175. The round's edge on the wall x = 60 reaches the second top round at r = 5 - sqrt(21) = 0.4174243.
- Truth: the same solid as just above the band. 0.593474906 comes off at r = 0.4175, by the same two integrals.
- solidcore: refused at 0.41745, 0.41747 and 0.4175, "Fillet Solver Error: Unable to Process Rollover". 0.41744 (9 faces, 20 edges, 13 vertices) and 0.41751 (9, 22, 15) are built, and are valid.
- Cause: `find_rollover_side_edge` finds no side edge at the start of the interval in which the rail rolls over (`RolloverIntervalNotAtEdge`, index 0). Here the rail's end is 2.6e-5 to 7.6e-5 past the vertex. Why that is too near was not traced.
- scx: builds 0.41746 to 0.4175 at the truth, to 2.7e-7. It refuses 0.41743, which solidcore builds, to 0.41745.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `an_upright_round_runs_on_into_the_top_round`; research 88, "PF947 as built".
- Seen: current pin.

### `spline-corner-side`

**At a corner of a control spline (a polyline's vertex, or a knot held `degree` times), the side of the query the pin's `bspline_closest` reports follows whichever of the two spans meeting there it searched first.** Its signed distance takes the tangent of the span its best point came from. Where the two spans' tangents put the query on opposite sides, the answer flips with the order its boxes sort in. The query is then in the corner's normal cone, outside the bend: on the right of a left turn, so the distance is negative there.
- Example: the open uniform degree-1 spline through (-5.575, -4.112) (-1.388, -9.244) (9.693, -2.215) (-0.232, -3.410) (9.615, -6.526) (-7.991, 4.233) (5.294, 0.515) (-6.714, 7.122), queried at (7.351, 1.229). The foot is the vertex (5.294, 0.515), where the line turns left by about 150 degrees. The pin gives +2.177204; the truth is -2.177204.
- Of 3000 random splines (degrees 1 to 9, open, closed and given knots), 17 feet at corners differ in sign only; the other 2983 agree to 1e-9 with the same gradient flag.
- scx (`scx_curve::planar_closest::bspline_closest`) reads both tangents at a corner foot and takes the side outside the bend where they disagree (`a_corner_foot_is_outside_the_bend`). Where they agree, the answer is the pin's.

Evidence: a pin probe of `curve::fit_projection::bspline_closest` on those 3000 cases and research 88, "sketch2 port slice 1 as built". Current pin.

### `check-folds-from-closed-net`

**The surface check (`SmBSplineSurface` test 5) calls a spline surface folded wherever its control net turns back by more than 170 degrees and the surface closes in either direction, or an interior control line zigzags; it never asks the surface.** A net is not its surface. (1) A sleeve of the unit cylinder: a rational circle along U (closed), lifted along V by the cubic Bezier of the heights 0, 2, 1, 3. Every line along V turns back 180 degrees at its middle steps, yet `dz/dv = 3 (6 v^2 - 6 v + 2) > 0`, so the sleeve rises everywhere and does not fold. solidcore: `net_doubles_back` is true, since the net turns back and is closed (`closed_row || closed_col` skips its refinement), so test 5 fails. (2) The pipe of radius 8 along the twisted cubic of brep-bench `spline/pipe-on-twisted-cubic` (`scx_paths::sweep_point_path`, the pin's curve sweep): the rational circle's corner rows lie `8 sqrt 2 = 11.3` from the path, past its least radius of curvature 10.28, so they turn back; the wall, 8 from the path, does not. Its volume and area are the closed forms to 1e-7 (2560 pi, 768 pi). (3) The flat bicubic sheet whose every U line has the controls 0, 2, 1.5, 3 (`x' = 3 (2 - 5 t + 4.5 t^2) > 0`): the pin keeps the flag because the zigzag is on interior lines. Truth: (1) and (3) from their closed derivatives, (2) from Pappus and the path's curvature. scx (row `PF1532`): a net test 5 flags is cleared where `NurbsSurface::certify_unfolded` proves the surface turns back nowhere (its normal vanishes nowhere, Bernstein bounds per patch, and it does not reverse across a `C0` knot line or a seam). A surface that does fold keeps the flag: the sleeve over heights 0, 3, -2, 1 (`S_v = 0` at v = 1/4, 3/4) and a sheet reversing across a `C0` knot (`scx-surface health::tests`). The pin's sweep itself was not probed (it lives in the app's kernel crate); (1) and (3) are its check's own code read on surfaces it takes as they are.

Evidence: research 88, "check10 slice 1 as built" (PF1532). Current pin.

### `spine-skin-derivative-per-spine-parameter`

**A skin along a spine with the spine's derivatives held (`create_skin_spine`, `NL_ENDDER` and `NL_ALLDER`) changes shape when only the spine is reparametrised.** The held derivative is the spine's `C'(t)` scaled by the column's control distance over the spine distance: a derivative per spine parameter. The skin's own parameter across the profiles is chord length on the profiles' control net (`param_values`), so the two agree only when the spine's parameter happens to run like the skin's.
- Input: seventeen rational circles of radius 1 placed on the frames of a half circle of radius 3, skinned at degree 3 with the derivative at every profile (`NL_ALLDER`); the half circle once on `[0, 1]`, once the same curve on `[0, 0.5]`, profiles at the same points.
- Truth: the placed profiles are the torus's meridians, so the skin must lie on the torus to its own interpolation error whatever the spine's parameter (the same points and directions in space).
- solidcore: 1.9e-5 off the torus for the spine on `[0, 1]`, 2.46e-3 on `[0, 0.5]` (the held derivatives are halved).
- scx: multiplies by the station map's slope `dt/dv` (spine parameter steps over skin parameter steps, over the same neighbours as the distances), so the derivative is per skin parameter: 5.2e-6 off the torus on `[0, 1]`, `[0, 0.5]` and `[0, 4]` alike (with the derivatives at the ends only, 6.0e-5 on all three, against the pin's 1.7e-4 on `[0, 1]`) (`crates/scx-surface/src/spine_skin.rs`, `the_held_derivative_does_not_depend_on_the_spines_parameter_scale`). A spine running against the profiles' order has its derivative turned with it.
- Evidence: by reading `nurbs/srf_adv/p1.rs` (`create_skin_spine`: `tangents`, `der0`, `der_k` from `spine.derivs`, times `factor`); the scx port gave the pin's figures before the fix. Row PF1733.
- Seen: current pin, by reading.

### `blend-extended-growth-over-interior-knots`

**The pin's bound on a blend continued past a foot is not a bound when the net has a knot inside its section.** `surface::extend::blend::blend_extended` continues the net Natural across `t` and grows the blend's bound `eps` by `T_m(x)`, `m` the section's degree plus the net's degree in `t` and `x = |2 te - t0 - t1| / (t1 - t0)` over the whole source range `[t0, t1]`. Chebyshev's extremal property holds for one polynomial on `[t0, t1]`. With an interior knot `tk` the gap is a piecewise polynomial, and Natural continues only the last piece, which is bounded on `[tk, t1]` alone; past `t1` it can grow as `T_m` over that shorter range. The pin never checks the net's knots down `t`.
- The truth: the definition past the foot is the ball's circle in closed form, the rational quadratic arc (weights 1, cos 45 degrees, 1) about the leader at the definition's `t`; the pin's definition points agree with it to 1.3e-15, and the continued net's distance from it is read point by point.
- The pin (303f928276, probe on its `round_blend(1, true)` round of radius 2, the net's `v` knot `0.99` inserted exactly and its `t = 1` row moved `1e-4`, the blend's bound set to the sound `1.41e-4`; extended Ruled past `VMax`): asked `0.2`, it claims `8.17e-4`, and the continued net lies `6.14e-3` from the definition (7.5 times the claim); asked `0.05`, it claims `3.20e-4` against `7.51e-4`. With the knot at `0.9` the claim held (`7.83e-4` against `2.84e-4`). The source's sampled gap was `1.0e-4`, under the bound given.
- Reach: `ProceduralBlend::create` takes the net it is given, so a read record's net with knots down `t` reaches it. Whether the pin's own constructions make such a net was not checked.
- scx: refuses by name (`BlendSurface::across_to`, `NotExtendable`, "a net of more than one span down v"). A sound bound would use the last piece's range `[tk, t1]` (and the earlier pieces' gaps at `tk`), which is post-parity work.

Evidence: pin probe (ledger-surface-4, 303f928276); research 88 "ledger-surface-4 port slice 1 as built".

### `curve-check-end-pair-reads-start-pair`

**The curve check's test 4 (coincident last control points) reads the first pair, so it never fails on its own.**

- Input: a B-spline curve, not degenerate, whose last two control points coincide and whose first two do not (`BSplineCurve::assert_valid_with`, test 4, "coincident end control points").
- Truth: the curve's speed at its end is `p / (t_n+p - t_n) |P_n - P_n-1|` (clamped end), zero when the last pair coincides: the curve has no tangent at its end, the fault test 4 names, as test 3 names it at the start.
- solidcore: tests the end pair to enter the test, then tests and reports the start pair's distance (`ok = !is_zero_to_tol(start_cpt_dist, ...)`, with the start pair's values; the port keeps it, "upstream tests and reports the start pair's values here"). With the start pair apart, test 4 passes; the end is still caught later by test 14 (the radius below the tolerance at the end), unless that end is a tangent end.
- scx: test 4 reads the end pair, with the same tangent-end rule as test 3 (`ShapeTest::EndPoles`, `crates/scx-curve/src/shape_check.rs`); accepted 12-06 (nurbs port slice 2).
- Evidence: by reading `nurbs/b_spline_curve/p3.rs` (`assert_valid_with`, "check for end ControlPoint coincidence"); `crates/scx-curve/tests/shape_check.rs`, `coincident_end_points_fail_tests_3_and_4`.
- Seen: pin 0c0da31e54 and earlier, by reading. Fixed in the pin at #33998 (pin 5f720d856c): test 4 tests and reports the end pair, with the same zero-speed tangent end exemption as test 3; its test `coincident_end_control_points_fail_at_the_end_as_at_the_start` is ported as scx-curve `shape_check.rs` `a_reversed_wr_668_curve_fails_test_4_at_its_end`.

### `straight-seam-zero-speed-radius`

**The curve check fails test 14 (radius) at a tangent zero-speed end of a straight curve, though a line has no curvature.**

- Input: a straight B-spline curve whose first two control points coincide, used as a cylinder's seam ruling, so both uses' faces are tangent at the start and the start is a tangent zero-speed end (WR-668: test 3 is passed over).
- Truth: the curve is a line reparametrised to stop at its start; its curvature is 0 everywhere and its radius unbounded, so no radius falls below the tolerance anywhere on it.
- solidcore: `zero_speed_radius_stretch` reads the radius growth from `C'' x C'''`, which is 0 on a line, so it gives no stretch, and the sampled radius solution at the stopped end stands: test 14 fails there (a false positive).
- scx (row `PF2421`, blend-rails-9 slice 1, ruling 12-09 radius): at a tangent zero-speed end the stretch does not clear, the radius is read by its limit along the curve (`ShapeCheck::limit_start`), `3 |A'|^3 / (w^2 |A' x A'''|)`; on a line `A' x A'''` is 0, so the limit is unbounded and the curve has no findings. `scx-check curve_shape::a_seam_s_coincident_start_poles_are_a_tangent_end` holds it (it asserted the Radius finding until then).
- Evidence: scx-check's test, built on the same curve the pin's rule reads; the pin's `zero_speed_radius_stretch` read at the current pin.
- Seen: current pin, by reading.

### `line-bezier-box-from-its-ends`

**The box of one straight Bezier span is the box of its two ends, though the span can run past them.**

- Input: `BSplineCurve::calculate_bounding_box` (`CalculateBoundingBox`) on a curve of one Bezier span that `is_line` takes for a line, whose control points run past its end points along the line. `is_line` reads four samples, at thirds of the span: evenly spaced along the line, the tangents parallel to it in either sense. A quadratic or cubic that passes is `t` itself and stays between its ends; a quartic need not. Example: the quartic Bezier on `0, 7/4, -2, 9/4, 1` along x, `x(t) = t - 27 t (t - 1/3) (t - 2/3) (t - 1)`.
- Truth: the example is `0, 1/3, 2/3, 1` at the thirds, so `is_line` takes it, but it runs out to x = 1.22140 near t = 0.9024 (the root of `x'(t)` there), past its end at x = 1, so the box of its ends does not hold it.
- solidcore: returns the box of the points at the interval's ends; `assert_valid_with` sizes its tolerances (tests 11, 12, 14) from that box's diagonal.
- scx: sizes them from the control points' box (one span of degree 2 or 3: its two halves' control points, as the pin's non-line case), which holds the curve (`crates/scx-curve/src/shape_check.rs` `box_diagonal`, `crates/scx-curve/src/cubic.rs`). Equal to the pin's for every quadratic or cubic line and wherever a span's control points lie between its ends.
- Evidence: by reading `nurbs/b_spline_curve/p2.rs` (`calculate_bounding_box_onto`, "if line then recompute from start,end"); the closed form above.
- Seen: pin 3c52d2d4a3 and earlier. Fixed in the pin at #33579 (pin 6ead6f50ca): a span of degree 4 or more (rational 3 or more) is taken for a line only when its control polygon is straight; its test is ported as scx-curve `hull::tests::the_hull_of_a_quartic_through_evenly_spaced_points_covers_its_overshoot`.

### `fill-point-foot-on-first-grid-patch`

**The general fill measures and holds a point at the foot on the patch nearest on a coarse grid, not at the point's nearest foot, so it reports a miss of 0.12 where its fill passes within 2.1e-6 and refines for nothing.**

- Input: the general fill (`fill_iso::iso_fill`, G0 through points) of two loops.
  - A cylinder's end (radius 10, 20 high) through an 8 x 8 grid of 64 guides on the dome `21 - r^2 / 64`.
  - A five-sided window in a cylinder of radius 10 through `(10.5, 0, 20)`, half a millimetre out from the wall at the window's middle.
- Truth: the distance from each point to the pin's own patches. It is found from the 24 x 24 grid's nearest sample on every patch, followed by Gauss-Newton on that patch, and the least over the patches is taken.
- solidcore: `nearest` takes the patch of the nearest grid sample, then runs Gauss-Newton only on that patch, clamped to its square.
  - The dome at 8 x 8 spans: the pin reports a guide 0.119 off its fill, but the fill passes every guide within 2.14e-6 (tolerance 2e-5). The pin halves to 16 x 16 spans (1412 free points against 388) and stops there at 4.23e-6. Its volume is 6401.2360006818.
  - The window, where the point sits by the centre that all five patches share: the pin's grid sample is the centre, so it takes patch 0. Gauss-Newton there stops on the patch's edge (v = 1), 9.19e-6 from the point. The nearest foot is inside the next patch, 8.83e-6 away. Each round's point row is written at that foot, so the fill differs. Its volume is 12592.1030332365.
- scx: runs Gauss-Newton on every patch and takes the nearest foot (`scx_make::patch::iso::nearest`, ledger-fill-1).
  - The dome stops at 8 x 8 spans with every guide within 1.27e-6, volume 6402.5234 (2.0e-4 over the pin's).
  - The window stops at 2 x 2 spans as the pin does, with the point within 8.75e-6, volume 12591.5468 (4.4e-5 under the pin's).
  - Each fill passes its points and meets its tolerances. The volumes differ only because a fill through a few points is not unique.
  - With the pin's `nearest` in scx, the dome came out 6400.828 (6.4e-5 under the pin's) and the pentagon top no longer matched the pin.
- Evidence: scx-surfacing tests/fill.rs `a_cylinder_end_passes_through_4_and_64_guides`; scx-repair tests/g1_window.rs `a_five_sided_window_patched_through_a_point_at_g0_and_g1` (row PF2022, ledger-fill-2 slice 3, probe of the pin's `iso_fill` printing both feet each round).
- Seen: pin 303f928276.

### `g2-setback-fill-hooks`

**A curvature-continuous setback fill's boundary on a face crosses its rounds' rail lines toward the rounded edge and turns back (a hook), 0.22 r at the default setback.** Three G2 rounds (EqualArea) at a box's corner, set back `s` on each edge. On each face the fill runs from one round's rail end to the other's. SolidCraft showed the hook on a NodeCraft part (PF2073).
- Truth: a round's rail is a straight line on its face, and the face keeps the side of it away from the rounded edge. The fill's boundary on the face runs between two points on those lines inside the convex corner they bound, so a fair boundary stays on the kept side of both lines and turns one way.
- Cause: the pin moves each round's section into the fill at the round's own speed (`blend_setback.rs`, about line 2624, lambda = spoke / speed). The first three rows of each setback patch run that far along the rail, while the rows after them come from the interior map. Where the spoke is longer than the rail's room before the other rail's line (`s - r` on a box), the interior map's corner lies past the rails' crossing and the boundary hooks round it.
- Pin (303f928276, probe of `fill_hole_counted` on the box corner, the spring curve per half): r 2 at s 2.5, 3, 4, 6, 10 crosses by 0.552, 0.449, 0.318, 0.095, 0, with one inflection in each half below s 10. r 5 at 2.5 times those setbacks: 1.379, 1.122, 0.796, 0.237, 0. Unequal radii 1.5, 2, 2.5: 0.885 down to 0.027.
- scx: caps each round's speed at the exact room along its rails, `min(spoke, room)`, on faces whose rails bound a convex corner. Hull rows keep each setback patch's side column on the kept side of both rails (dual QP where least squares misses them). The boundary then never crosses and does not inflect, and the seams stay proved G2. Where room >= spoke the fill is unchanged, bit for bit. The cost is deeper saddles at and below the default setback (research 88, "g2-hook-1 slice 1 as built"; row PF2143). Volumes leave the pin's: the block corner r 1 993.626 against 993.918, and r 2 974.760 against 977.099.

Evidence: `crates/scx-blend/tests/g2_hook.rs`; `t_fillets` DIFFERS (`cov-fillet-g2-mixed-corner#0`, `cov-fillet-g2-oblique-three-edge-corner#3`); research 88, "g2-hook-1 slice 1 as built". Current pin (303f928276, probed).

### `g2-fill-bulges-past-planes`

**A G2 corner patch filling a convex box corner reaches past the box's planes inside its trim, up to 1.3e-3 mm.** The 60 x 40 x 20 block with the three edges at (60, 40, 20) rounded r 5, the corner set back `s` on each edge, left open and filled by the matched G2 fill (the pin's SolidCraft `fillet_g2_corners`: `fillet_setback_open`, then `corner_g2::corner_patch`, `fill_matched`; in scx `blend_open`, then `patch_loop`).
- The truth: the body is convex, so every face of it lies on the inner side of every plane of the box. The patch meets each plane tangentially along its seam there, so it reaches past none of them, up to rounding.
- The pin (303f928276; SolidCraft's own test `corner_g2_tests::a_long_setback_keeps_the_g2_patch_inside_the_box`, run unchanged): that test fails. Measured on the patch's exact Bezier pieces within its trim, the patch is past the box by 5.8754e-4 at `s` 11, 1.2838e-3 at 12, 3.3512e-6 at 13, 6.4904e-6 at 14, 2.7516e-4 at 15 and 6.861e-6 at 7.5. The worst point is beside a hole corner where a round's section lands on a plane, inside the G2 fade (`FADE_SHARE`). Likely cause: the fill is a least-squares height field read only at its stations, and inside the fade nothing holds the sign of its curvature across the plane's seam.
- scx: the same figures (SolidCraft measured 5.9e-4, 1.3e-3, 3.4e-6, 6.5e-6 and 2.8e-4 on scx's patch). The hole boundary and the fill are the pin's. Recorded and accepted for parity. The fix (row PF2211, tier L, with the fill research PF2047) needs the fill to keep that sign, for example hull rows like PF2143's.

Evidence: `crates/scx-surfacing/tests/g2_corner_stitch.rs` `a_long_setback_keeps_the_g2_patch_inside_the_box_planes` (ignored, PF2211); pin probe of the SolidCraft test at 303f928276.

### `loft-share-creases-simple-knots`

**A loft through smooth (C2) spline sections whose knots of different sections nearly agree moves them to their mean, so each becomes a triple knot and the skin is only C0 there, creased between the sections.**

- Input: SolidCraft's 28-section fuselage (sections at stations 360 to 985, each a closed cubic spline through 121 points, fitted as 120 Bezier pieces joined as one drawn curve, `loft_runs` with tangent joints). Rebuilt with `scx_planar::spline::fit_beziers` the column's knots are bit-equal to SolidCraft's capture.
- Truth: every section is a C2 cubic spline, and each keeps its own shape on its own parameter, so all its knots stay simple when the column's curves are brought to one knot vector (inserting the other sections' knots changes no curve). A skin through C2 curves on one knot vector with simple knots is C2 along the sections: there is no crease.
- solidcore (current pin, probe of `loft_runs` on the same Bezier pieces): the column has 3532 knots, 118 of them triple and 9 double. `unify_column` moves breaks of different sections within `near` (here 1e-6 in parameter) to their mean without asking whether the break is smooth in its own curve; moved, the spans either side are stretched by different factors, so the knot cannot be removed again and stays at full multiplicity. The sections stay G1 at those knots, but their speed ratios differ from section to section, so the skin creases between them (SolidCraft measured up to 0.0046 degrees; 144 joints lost parametric C2).
- scx before PF2889: the same (3523 knots, 118 triple). scx now moves only a break of full multiplicity in its own curve (to the mean, or onto held breaks beside it); a simple or partial knot is held, and moves only to meet held knots a rounding away (`REMOVAL` roundings of 1, as sections of one shape placed apart give). The fuselage column has 3313 knots, all simple: 210 fewer control points per section (3309 against 3519), no C0 knot line, and its closest control points 2.1e-3 apart (1.5e-4 before).
- scx since PF4876: a held knot still goes to the mean, as the pin moves it, where the move keeps its curve tangent by the kernel's rule: its speed ratio there stays within `SAME` (1e-6, the pin's `ONE_DERIVATIVE`) of 1, as sections at a joint between runs must agree to be left as they are. The skin then turns across the shared knot by less than the angular zero. SolidCraft's sections alike to a millionth (half circles of radius 15 and 20, seven fit points; joints 7.2e-8 apart, ratios moved 4.3e-7) share five knots as on the pin (bit-close knots, 17 control points a row, closest 2.564 mm, turn 2.3e-12 degrees); before, nine simple knots. A move that changes the ratio by more stays held (the fuselage's creases of up to 0.0046 degrees came from moves of up to 1e-6 across spans near 1/120, ratios near 2e-4); its knots a few 1e-9 apart may now share, each within the rule. The fuselage capture was not re-run for PF4876 (not kept).
- Evidence: `scx-make/src/loft/runs.rs` tests `near_simple_knots_of_other_sections_are_held_and_stay_simple`, `held_knots_a_rounding_apart_are_one_simple_knot`, `a_free_corner_moves_onto_a_held_knot_beside_it`; research 88, "PF2889 as built". PF4876: `held_knots_share_the_mean_only_where_they_stay_tangent`, `tests/loft_runs.rs` `sections_alike_within_a_millionth_share_their_knots`; research 88, "PF4876 as built".
- Seen: current pin (probed).


### `end-tangent-at-interior-knot`

**An edge whose curve is one span of a longer curve (a polyline outline written as one degree-1 B-spline, each edge an interval of it) reads, at one of its ends, the tangent of the next span: the pin takes a sharp corner for a tangent run-on, ends the round there at its section (WR-674) and refuses it.**

- Input: sc-calls case `blend_with-11f1de912e69` (SolidCraft): a solid whose bottom outline is a closed degree-1 B-spline through a zig-zag (knots 0 to 18, one span per edge), its sides ruled bilinear patches up to a straight top line. The edge from (8, -202.90117, 0) to (0, -212.90117, 0) (pin edge 30, span [14, 15]) rounded 1.281.
- Truth (exact arithmetic on the control points): the outline turns at both ends of that span. At (8, -202.90117, 0) the edge before runs (-8.0568, 10.071, 0) and the edge (-8, -10, 0); at (0, -212.90117, 0) the edge runs (-8, -10, 0) and the edge after (-8, 10, 0). The two turns are about 103 degrees, so neither end runs on tangentially: both are corners, where the round ends on the next patches.
- solidcore (22ba5d37ce, probe `nc1-pinprobe` on the case's STEP): `topology::edge::end_tangent` (`GetEndTangent`) and `fillet_corner::g1::evaluate_tangent` (`sm_TestG1Continuity`) evaluate the curve with `from_left = true` at both ends of the edge's interval. At a span end on an interior knot that is the next span's derivative: edge 29 ([13, 14]) reads (-8, -10, 0) at its end, edge 30 reads (-8, 10, 0) at its end. So `runs_on_past_fillet` and `continuing_edges` find edge 30 running on into edge 29 (and into 31), `drop_end_rib` notes section ends, `bound_open_fillet_ends` finds no single section edge on the cut sheet (`TangentContinuationEndUnsupported`) and `typed_filleting` refuses `ContinuesInto { edge: 30, continues_into: 29 }`.
- scx: reads each end from its own side (`scx_blend::runout::leaving`, `Approach::Above` at the start and `Below` at the end), so it finds no run-on there. It refuses the case on its own route (Unrolled; building it is beyond the pin). The misread is not ported (coordinator ruling 12-15, PF4490). Building the round is row PF4522 (X).
- Evidence: research 88, "PF4490 as built (area-nurbs-crease-1)".
- Seen: pin 22ba5d37ce.

## Solver, boxes and queries

### `global-solver-reads-wrong-objects`

**The global solver's maximum, ray and parameter answers are wrong for some set-ups.**

- Input: a projected maximum; a ray fired at a tree; a solution with objects of different kinds.
- Truth: direct evaluation.
- solidcore: the maximum starts from 1e20 and finds no solution. The ray takes its order from the wrong tree's children and fails. The parameter count uses the first object's kind for all of them, and answers object 0, axis 0 past the end.
- scx: right.
- Evidence: `t_gsolve::gsolve_projected_maximize` and `gsolve_rayfire` (pin defects until the pin's fix; at 8bab5bcad1 all 144 inputs of each agree exactly, so they are plain difftests); `t_gsolve::sol_object_for_parameter`.
- Seen: current pin for the first two, earlier pin for the third. Fixed in the pin at #34117 (pin 8bab5bcad1): every maximising operation starts its best answer from 0, and a ray solve splits the node by the split tree's own children; its tests are ported as scx-algo `global_solve_truth.rs` `every_maximising_operation_starts_at_zero_and_finds_its_pairs` and `a_rayfire_split_reads_the_split_trees_children`.

### `point-before-voxel-grid-goes-to-last-cell`

**A point just before a voxel grid is put in its last cell, not its first.**

- Input: `(-5, 2, 0.5)` in a unit grid with 4 cells a side.
- Truth: cell `(0, 3, 2)`, with the point clamped to the grid.
- solidcore: `(3, 3, 2)`, from a negative number cast to an unsigned one. Grids near the limit of `f64` also get infinite cell ends.
- scx: right.
- Evidence: `pin_defects::ht_voxels`; `truth_tv14.rs` in `scx-algo`, `a_point_before_the_box_is_in_the_first_voxel`; research 83 §9.
- Seen: pin 22d4cd3e4c and earlier. Fixed in the pin at #33810 (pin 0c0da31e54): a point before the grid goes to its first cell. The infinite cell ends near the limit of `f64` remain.

### `distance-to-skew-box-assumes-square`

**The distance from a point to a skewed box is wrong.**

- Input: a pseudo-box whose axes are not square.
- Truth: the distance to the parallelepiped.
- solidcore: treats its faces as square.
- scx: right.
- Evidence: `pin_defects::pb_point_queries`.
- Seen: current pin.

### `axis-of-two-close-boxes-lost`

**The axis between two nearby boxes is always +z when they are close.**

- Input: two boxes 1e-8 apart along x.
- Truth: +x.
- solidcore: +z. It compares a squared length with a length, so offsets below 1e-6·√scale count as none.
- scx: +x. Found from the EC1/EC2 research by @N3MI.
- Evidence: `pin_defects::e3_pair`; scx test `cone_axis_of_a_small_offset`; research 80, EC2b.
- Seen: current pin.

### `perspective-box-called-disjoint`

**A box seen in perspective is said to be off-screen when it is not.**

- Input: a box reaching the viewer's plane, so its image is unbounded.
- Truth: the image is unbounded and meets the view.
- solidcore: a bounded or NaN box, hence "disjoint".
- scx: unbounded.
- Evidence: `pin_defects::pb_project`, `pb_project_disjoint`.
- Seen: current pin.

### `point-outside-box-called-inside`

**A 2-D box's inversion accepts a point its containment test refuses, where the tolerance is as large as the coordinates.**

- Input: a point beyond the box in x, with y on the box's boundary; since #33809, a tolerance of 1e20 or more (a box of no width at -5e-324 or -2.5, the point at 1e20 or 1e300), or a box of no width at 1e20 with a point inside it to tolerance.
- Truth: inversion takes exactly the points the containment test takes.
- solidcore: up to pin 6b3886e7c2, any point on a side's line was on the boundary and was clamped in. #33809 (pin 64e7045992) counts a side only within the other axis's span, which fixes ordinary tolerances; at tolerances as large as the coordinates the boundary test and the containment test still part, and inversion follows the boundary test (or refuses the box of no width at 1e20).
- scx: inversion snaps only a coordinate outside by at most the tolerance and refuses what containment refuses; `Extent2d::is_point_on_boundary` follows #33809.
- Evidence: `pin_defects::e2_point_tol` (the disagreeing inputs); scx-num `extent_truth.rs` `a_point_on_a_sides_line_past_the_side_is_not_on_the_boundary`; research 83 §10.
- Seen: pin 64e7045992 and earlier (narrowed at #33809).

### `box-sentinels-lose-far-coordinates`

**Boxes and domains beyond a built-in "large number" are wrong.**

- Input: coordinates past 1e20, or domains past 1234567.
- Truth: exact arithmetic.
- solidcore: boxes started at ±1e20 lose coordinates beyond it; a domain past ±1234567 has its ends swapped. The middle of the box [1e20, 1e20] is given as 2e20.
- scx: no such numbers.
- Evidence: `pin_defects::pb_bounding`, `domain_working`, `e2_mid`; `pin_truths::e1_hull` and the other `hull` entries.
- Seen: current pin.

### `band-cut-foreign-sections`

**The check that a convex blend would cut the part in pieces (`BandCutsThePart`) refuses a chamfer from ball sections far off its edge.**

- Input: the fillets case `21937-chamfer-slot-edge-tangent-chain-into-groove-round-1-2` call 2. A 1.2 chamfer runs along the slot wall's tangent chain (edges 29, 25 and 35). Edge 25 is the wall plane meeting an R1 convex round, and the chain's ball is 0.8817.
- Truth: a section of the band is a ball touching both faces near the edge, continued along it. On edge 25 no ball of 0.8817 touches the wall plane and the round's cylinder near the edge. The ball's centre must lie 0.8817 inside the wall and within 0.1183 of the cylinder's axis, and that axis crosses the wall plane at the edge's end V. So the band has no section on edge 25 that cuts the part. Edges 29 and 35 keep material at every section.
- solidcore (current pin ba1011fe0d, instrumented probe): states on edge 25 are `--------------------------CCCCCC`. The six "cut" sections are balls centred near (1.83, -10.48, 3.18), 0.8817 off the wall and 0.1183 off the axis but 3.3 to 3.6 from the edge's point, 2.6 down the axis: balls on the faces' far extensions, wholly outside the part. Its foreign-section guard (`leave_foreign_sections_unjudged`, T-4812) compares a cut only with kept sections on the same edge, and edge 25 has none, so the run stands. With edge 29 kept beyond, it refuses too large, fitting 0.9597791, a bisection on those far balls.
- scx: the band check (`scx_blend` `band_cut`, row PF1258) judges a run with no kept section on its edge against the kept section of the chain's link across that end (reach about 1.25 on edge 29 here). These far balls are then not the band's, and nothing is judged a cut. scx's certified station solve does not find them anyway. The case goes on to the blend and is refused by name there (`blend_unrolled NotLine`, the crease roll over a curved edge). The pin's refusal kind and fit are not reproduced, on purpose (ruled 12-09).
- Evidence: scx-blend `band_cut::tests::a_run_with_no_kept_section_is_judged_against_the_kept_link_across_the_chain`; fillets_count row `21937-chamfer-slot-edge-tangent-chain-into-groove-round-1-2#2`.
- Seen: current pin.

### `vertex-box-band`

**A point is taken to be on a vertex when it is within the tolerance along each axis, so up to √3 times the tolerance away.**

- Input: `BrepQuery::point_3d_classify` on a point near a body's corner, off it by 0.7 of the tolerance along each axis.
- Truth: the point is 1.21 times the tolerance from the vertex, so it is not on it within the tolerance.
- solidcore: `TopologySolver::brep_point_solve` (Intersect) keeps a vertex whose box overlaps the point's box grown by the tolerance (`may_contain_answer`), and `solve_point_vertex` checks nothing more. The point is classified on the vertex.
- scx: the same, carried for parity (`scx_bodyq` `on_entity`, `within_box_band`). SolidCraft's `classify_points_handles_hollow_tube_boundary_grid_and_tolerance_band` depends on it. A Euclidean band is row PF4709 (X).
- Evidence: scx-bodyq `classify::a_point_within_the_zone_of_a_corner_along_each_axis_is_on_its_vertex`.
- Seen: current pin.

## Low-level numbers

### `unit-of-extreme-vector`

**The unit vector of a very long or non-finite vector is zero or NaN, with no error.**

- Input: a vector whose squared length overflows (components past about 1e154), or one that is not finite.
- Truth: the direction without overflow; none for a non-finite vector.
- solidcore: zero or NaN, answered as success. A mirror becomes the identity, a rotation becomes a scaling, and a frame keeps a non-finite origin.
- scx: scales first, and refuses non-finite input.
- Evidence: `pin_defects::v3_normalized`, `v2_normalized`, `v3_make_unit_ortho_vectors`, `tr_reflection`, `tr_rotation`, `tr_into_plane_frame`, `tr_orthonormal_frame`, `tr_axis_squared_frame`, `axis_along_own_axes`, `box_extent_along`, `plane_offset_square_to`, `offset_quad`, `tf_mirror_simple`, `frame_new`.
- Seen: current pin.

### `utilities-overflow-silently`

**Distances, feet and intersections of points, lines and planes overflow silently.**

- Input: coordinates near the ends of the `f64` range. Projecting `[2e-308, 1e300, 0]` to the plane y = 1 leaves y at 1e-5.
- Truth: exact arithmetic.
- solidcore: 0, NaN or infinity as an answer.
- scx: right, or refuses.
- Evidence: `pin_defects::gu_line_closest_point`, `gu_line_point_distance`, `gu_point_project_to_plane`, `gu_line_line_closest_point`, `gu_line_plane_intersect`, `gu_line_plane_intersect_uv`, `gu_intersect_three_planes`, `gu_segment_point`, `gu_triangle_decomposition`, `gu_parallelogram_cross_vectors`.
- Seen: current pin.

### `non-finite-input-answered`

**NaN and infinite inputs get an ordinary-looking answer.**

- Input: an infinite line against a box, an infinite or NaN period, a non-finite matrix, basis or offset, a list with a NaN in it, a scale that underflows to zero.
- Truth: there is no answer, or the one exact arithmetic gives.
- solidcore: a clipped line, an empty list or a whole interval, NaN eigenvalues, a NaN basis kept, a list left unsorted, and "undecided" for the zero scale.
- scx: refuses, or gives the exact answer.
- Evidence: `pin_defects::e3_intersect_line`, `e3_line_hit_count`, `pb_intersect_line`, `e1_intersect_periodic`, `mx_eigen`, `pb_basis`, `pb_expand_union`, `e1_point_inversion`, `tr_concat`, `gu_sort`, `tr_is_regular`.
- Seen: current pin.

### `nan-depends-on-argument-order`

**Whether a NaN survives a maximum, a minimum or a box depends on the order of the arguments.**

- Input: a NaN among the values. Related: a negative scale leaves an interval upside down.
- Truth: the same answer in either order.
- solidcore: a comparison that is false for NaN keeps whichever came first.
- scx: one rule for every order.
- Evidence: `pin_truths.rs`: `max2`, `min2`, `max3`, `min3`, `max4`, `min4`, `scaled_zero_of_each`, `scaled_zero_n`, `e1_hull`, `e1_expanded`, `e1_hull_value`, `e2_hull`, `e2_hull_point`, `e2_expand_scale`, `e2_expanded_vec`, `e3_hull`, `e3_hull_point`, `e3_expand`, `pe_values`, `pe_set_min_max`, `pe_pair`; `crates/scx-num/tests/truth_oracles.rs`.
- Seen: current pin.

### `interval-overflow-passes-exclusion`

**An interval that overflows becomes NaN, so a test meant to rule something out passes wrongly.**

- Input: wide intervals whose product or sum overflows.
- Truth: an interval that contains every result.
- solidcore: NaN ends.
- scx: infinite ends.
- Evidence: `pin_defects::r_wide`; research 79, TE0.
- Seen: current pin.

### `small-arcs-lose-accuracy`

**Arcs, fillet centres and unit directions in 2-D are refused or wrong for small or thin input.**

- Input: short chords, small triangles, nearly parallel sides. One is (1, 0), (1e-13, 1), (1e-6, 1e-6), whose arc sweeps 3.1415886535859934.
- Truth: exact integers and rationals.
- solidcore: fixed floors of 1e-9 and 1e-12 and plain `f64` conditioning. The example is off by 1.7e-10 relative, and others are wrong in the first digit. 49 arcs take the long way round for the short, or the reverse. Inputs where the exact decision is right and solidcore is wrong: 181 for `three_point_circle_2d` (105 by the area floor, 27 by the chord floor, 49 long or short), 791 for `arc_third_point_2d`, 115 for `tangent_arc_centre_2d`, 113 for `circumcentre_2d`, 103 for `unit_between_2d`, 78 for `left_normal_between_2d`, 71 for `bisector_centre_2d`, 16 for `unit_2d` and 5 for `is_square_to_radius_2d`.
- scx: right to rounding.
- Evidence: `pin_defects::three_point_circle_2d`; `pin_arc.rs` (`unit_2d`, `unit_between_2d`, `left_normal_between_2d`, `tangent_arc_centre_2d`, `bisector_centre_2d`, `is_square_to_radius_2d`, `circumcentre_2d`, `arc_third_point_2d`). Every input is listed in `docs/research/79-data/sk2-better.tsv`.
- Seen: current pin.

### `conic-evaluation-through-degrees`

**Points on circles and ellipses lose digits as the angle grows.**

- Input: a circle or ellipse at a large parameter.
- Truth: the radian angle in double-double.
- solidcore: turns the angle into degrees, folds it and turns it back. At t = 1e5 the point is off by about 1e-11 of the radius, and derivatives carry a rounded π/180 for every order.
- scx: within six roundings.
- Evidence: `conic_defects!` in `pin_defects.rs` (`curve_circle_point`, `curve_circle_jet`, `curve_ellipse_point`, `curve_ellipse_jet` and the 2-D ones).
- Seen: current pin.

### `bernstein-roots-inexact-and-repeated`

**Roots of a Bernstein polynomial lose digits, repeat or come out of order.**

- Input: coefficients `[1e-12, -0.2545316193327256]`; or a root exactly at a split point.
- Truth: `1e-12 / 0.2545316193337256` = 3.928784968318077e-12 for the first; one root, in order, for the second.
- solidcore: 3.9287849503636535e-12, wrong by 1.4e-8 relative, because 64 halvings stop too soon. The second gives `[0.5, 0.5, 1.0]`.
- scx: right.
- Evidence: `pin_defects::bern_roots`, `bern_roots_shapes`, `bern_roots_known`.
- Seen: current pin for the lost digits. The repeated root on a split point is fixed in the pin at #33577 (pin 6ead6f50ca), as scx does it; its test is ported as scx-algo `bernstein_algebra::a_bernstein_root_on_a_split_point_is_given_once`.

### `polynomial-roots-miscounted`

**Quadratic, cubic and quartic equations get the wrong number of roots near double roots.**

- Input: clustered and nearly double roots.
- Truth: exact root counts and enclosures.
- solidcore: roots missed or invented, digits lost, order not ascending. 2,750 differences were checked against exact roots.
- scx: right; all 34 recorded failures pass.
- Evidence: research 71 (summary and §5); research 87, QK11.
- Seen: earlier pin. One case, #22595, has since been fixed in solidcore.

### `sin-cos-reduction-by-point-tau`

**The certified sine and cosine reduce by the double nearest a quarter turn as if it were exact, so an enclosure can miss the truth.**

- Input: `blend::fillet_section::interval::sin_cos_certified` of the point angle `FRAC_PI_2` (the double nearest pi/2). It subtracts `quadrant * (TAU / 4)` with `TAU` the double, taken as a point interval, but the double `TAU` lies 2.449e-16 below 2 pi, so each quadrant is reduced by 6.12e-17 too little. Here the remainder is exactly 0, and the cosine comes back as the point 0.
- Truth: the closed form. `cos(fl(pi/2)) = pi/2 - fl(pi/2) = 6.123233995736766e-17` to the digits shown, which the pin's enclosure `[0, 0]` leaves out. At larger quadrants the miss grows as `quadrant * 6.12e-17`, unless the product's outward rounding happens to cover it.
- solidcore: the enclosure misses the truth by up to `quadrant * 6.12e-17`. It is used by the sheet-metal development (`develop/edge.rs` `Pose::at` and the edge spans, `develop/spiral.rs`), whose certified bounds are far wider, so no wrong result has been seen.
- scx: the interval `Trig::sin_cos` (scx-num `trig.rs`) takes each end's correctly rounded sine and cosine, widened, and widens the quadrant test, so its enclosure holds the truth; scx-sheetmetal's `Pose::at` and edge spans use it.
- Evidence: by reading at pin 303f928276 (no pin probe run); research 88 "sheetmetal slice 3".
- Seen: pin 303f928276.

## Differences by choice

Neither answer is wrong, or the two were not asked the same thing.

### `extrude-curved-wall-numbering-follows-rounding`

**The pin numbers the faces, edges and vertices of a solid extrusion of a profile with arcs or circles by rounding residue in its stitch. The order and the arc rims' direction change with where a curve lies, not with the profile's shape.** No answer here is wrong: an order is not a correctness matter. It is filed as a difference because scx cannot follow it.

- Input: profiles extruded 0 to 30 along z: an r10 disc with two r2 circle holes at (-4, 0) and (4, 0); a slot (two half turns); the D shape (a line and a half circle); the arc triangle; a rectangle with a concave half-turn notch.
- Truth: the two circle holes are mirror images, and so are the slot's two ends, so a numbering built from the profile alone treats each pair alike.
- solidcore (pin 45f4a1dfd5): `create_linear_sweep` makes each wall, cap and edge on its own and stitches them (`stitch_faces_exact_sweep`). Of two coincident edges, `select_topology_to_keep` keeps the one whose curve lies closer to the other edge's faces. It is always passed the stitch tolerance as the gap (1e-5), more than a third of the edges' tolerances, so it never reaches its fewer-knots test.
  - Two lines are both exactly 0 apart from the other's faces, and the first is kept.
  - An arc or circle is 1e-16 to 1e-14 apart, rounding residue: 7.44e-15 against 8.88e-15 on a hole's top rim, or 0 against 7.1e-15 on the D shape's straight top rim, from `cos(pi)`. Over 20 profiles, 115 of 259 choices were decided this way.
  - The kept curve gives the rim its direction. The kept edge of the glue that closes the shell picks the face the region split starts from, and so the record's face order.
  - The disc's two equal holes keep different top rims, the cap's on one and the wall's on the other. So do the slot's two half turns.
- scx: its arcs and circles are exact and leave no residue to compare. A solid extrusion keeps PF4826's order: depth first from the top cap, arc rims counter-clockwise. That is the pin's order wherever the closing glue keeps the top cap's rim, which covers every line profile and the slot, fillet, circle-hole and slot-hole profiles probed. Recorded as row PF4873 (X).
- Evidence: research 88, "PF4847 findings". An instrumented copy of the pin's stitch reproduces the pin probe's order on all 20 profiles.
- Seen: pin 45f4a1dfd5.

### `loft-land-on-conic-misses-foot`

**The loft's pairing lands a point on a high-weight conic a quarter of a unit away from the conic, though the point lies on it.** The pin uses this landing only in its pairing cost, where it asks no closer answer on purpose (its placement search, `nearest_closely`, is a separate path); filed here as a difference by choice.

- Input: a loft section segment that is the conic from (0, 0) through the apex (1, 2) to (2, 0), of middle weight 7 (length 4.0712). The point to land is the one at 0.75 of its length, (1.541737, 0.908777), at rational parameter 0.943665.
- Truth: the point is on the conic, so its foot is itself, at distance 0. This holds by construction and is confirmed by the nearest of 20001 evenly spread points of the conic.
- solidcore: `Side::land` (`sweep/loft_sections.rs`) takes `nearest`'s chord rule: the nearest point of the 8 chords through the points at parameters k / 8. On a weight-7 conic the parameter's speed varies by about w², so the last chord is far from the arc. It answers parameter 0.914429, the point (1.427470, 1.129954), 0.248951 from the point it was given. That parameter, point and tangent feed the pairing's cost. The code comment says "a cost needs it no closer". The point at 0.5 of the length lands exactly.
- scx: `Free::rational_nearest` finds the exact foot from the roots of the quartic `(N - q W) . (W² P')` (`scx_algo::bernstein_roots`) and lands at the point itself.
- Evidence: `scx-make` `loft::free::tests::a_held_conic_s_nearest_point_is_its_nearest` and `cuts_of_a_held_conic_land_at_their_shares_of_the_length`. Research 88, "loft1 port slice 2 as built". The solidcore figures come from recomputing its chord rule on this input; its binary was not run.
- Seen: pin 303f928276 source.

### `no-round-join`

**Offset walls come back sharp.** solidcore's offset has no option for a rounded join, so a rounded shell or thicken cannot be asked for, and it gives the sharp one. Against rounded truths that reads as a relative volume error of 1.0e-2 on `thicken/angle-bracket-rounded`, 4.3e-2 on `shell/box-open-top-outward` and 2.5e-3 on `shell/l-block-open-top`. scx builds round joins for shells and refuses them for thicken (`JoinWhy::Round`). Evidence: research 74 §90 and §95. Current pin.

### `mitred-round-turn`

**A round turning a sharp corner is mitred by default.** solidcore's default mitres the turn, which cuts `(1 − π/4)(5/3 − π/2)r³` deeper per corner than a rolling ball. scx's default follows the ball where it can. On the L prism the ball gives V 177.42388661871328 and A 198.60735976900786, and the mitre gives V 177.3827387166889 and A 198.66813185602746. solidcore can be asked for the ball as well. The cases `every-pocket-rim-edges-r2`, `every-pocket-rim-edges-r5-as-deep-as-pocket` and `every-pocket-floor-and-rim-edges-r2` give the mitred volume as their truth; `t_fillets` holds scx to the ball's (20911.749780915474, 20425.847214063833 and 20994.522664680597). solidcore's own `Turn::Auto` gives the ball's at r 2 and r 5 (20911.749780915474 and 20425.847214063826, PF2594). Before PF2594, scx kept the mitre at r 5 because of a leave it read past both turns' reach. Evidence: `crates/scx-blend/tests/l_prism_turn.rs`; research 88, "PF505 as built". Current pin.

### `closing-round-to-tolerance`

**A round that closes to a point at its end is good to the tolerance, not to rounding.** In the cases `report-fillet-concave-arc-and-front-top-edge-together-solver-residues`, at radius 2, 5 and 7, a concave round ends in a point where it rolls over a convex one. solidcore's volumes are 8.5e-5, 4.9e-4 and 1.3e-3 mm³ under an independent integral (9584.0539953, 9484.8707744 and 9368.9535799), which is 1.4e-7 of the body at most. scx's are within 2e-6. The step that loses it was not traced. Evidence: `fillets_count.txt`; research 88, "PF901 group 8 as built". Current pin.

### `coil-overlapping-itself`

**A coil whose turns overlap.** A rectangle from radius 5.438810721799221 to 6.438810721799221, 1.662592294022045 high, screwed two turns at pitch 0.5489166581800072 covers some places twice. The sweep covers itself, and the conformance suite it comes from expects a refusal. solidcore builds the union of the turns on purpose (#24205; 30 faces, volume 82.521678695893, which is the closed form `pi (R^2 - r^2)(height + pitch)`) and does not say that they overlap. scx builds the union of such coils too, this one included since PF969 (82.52167869589, 42 faces: the walls are split in more pieces than the pin's). Evidence: research 88, "PF656 as built", "PF940 as built" and "PF969 as built"; scx-make `screw::three_copies_over_the_height_in_two_turns_build_their_union`. Current pin.

### `bevelled-chamfer-corner`

**A chamfer's corner is bevelled, not mitred.** Eight `wr657` rows of `offset_replay_count.txt` read `differs` because solidcore's chamfer bevels the corner and the test's mitres it. The two bodies offset are different. Evidence: research 81. Current pin.

### `blend-end-on-squarer-wall`

**A round under an overhanging block ends on one plane at each end, but not on the same one.** The box `[-50, 50] x [-25, 25] x [0, 10]` stands under a block that flares out from its top outline by 52° (#23767). One edge between the two is rounded by 2. Its ends are between the box's end, square to the edge, and the block's slanted end. solidcore takes the first of the two in the order round the vertex: the box's end at one end of the edge and the slanted one, extended, at the other. scx takes the squarer, the box's end, at both, so its solid does not depend on that order. Both are one plane at each end. A long edge gives 121397.037385 in scx and 121397.023878 in solidcore, a short one 121390.247989 and 121390.234482, the two long edges 121410.616178 and 121410.589164, and a chamfer of 2 on a long edge 121541.060743 and 121540.543880 (PF1374). Each is the closed form for its own ends. Where the order makes a body and its mirror image differ, it is a bug: [`blend-end-wall-by-order-round-the-vertex`](#blend-end-wall-by-order-round-the-vertex). Evidence: `crates/scx-blend/tests/pf21_e3_overhang.rs`; research 88, "PF922 as built". Current pin.

### `curved-end-cap-own-face`

**A blend's end cap on a curved end face is a face of its own, on the end face's own surface.** The fillets case `report-chamfer-slanted-side-into-upright-corner` with its upright's side `x = 10` made the cylinder of radius `R` about the line `x = 10 - R, z = 29` along y (touching `x = 10` along the chamfer's top edge); its slanted edge chamfered 1, which ends where four edges meet at `(10, 17.9, 29)` and closes on the cylinder (`finish_nx1_end`, `squarest_end_face`).
- The truth: the cap lies on the cylinder, so the cylinder's face and the cap are one smooth surface, and the edge between them bounds nothing. Both bodies take off the same volume.
- The pin (303f928276, probe): at `R` 40, 50 and 100 it takes off 2.832529801, 2.831978171 and 2.830861594, with 13, 14 and 14 faces. The cap is a separate face on a cone of half-angle 0 with the cylinder's frame and radius, across a spline edge from the cylinder's face. On the plane upright of the case the pin merges the cap into the plane's face.
- scx: the same volumes within 4e-10, one face and one edge fewer: the cap is part of the cylinder's face, as on a plane end face. Class::Solid.

Evidence: scx-blend tests/curved_upright_end.rs `a_chamfer_into_a_curved_upright_closes_on_its_cylinder_as_the_pin` (row PF1291). Current pin.

### `variable-round-law`

**A variable-radius round differs from the benchmark's closed form by 1.7e-5 to 9.3e-5.** The closed form defines the round by its cross-section, and solidcore rolls a ball. scx builds the cross-section round and refuses the ball (docs/04, BL56). Evidence: research 80, BL56; research 74 §79. Earlier pin.

### `zero-offset-refused`

**An offset of zero is an error in solidcore and does nothing in scx.** Offsets of 2 km go past solidcore's cap and are built by scx. Evidence: `offset_replay_count.txt`. Current pin.

### `hemisphere-thickened-by-its-radius`

**A half sphere sheet thickened toward its centre by exactly its radius is refused in solidcore and is the half ball in scx.** The sheet is the upper half of the sphere of radius 5, its equator open. solidcore refuses a thicken of 5 inward (`OffsetRefused { Collapses { distance -5, radius 5 } }`, #24822), as its offset is the centre, a point. scx builds the half ball, the region the sheet's normals sweep, its volume 2 pi 125 / 3 to 1e-9 and checked solid. Both refuse past the radius, naming it. Evidence: scx-offset `pf88_named::a_hemisphere_thickened_past_its_centre_is_refused_naming_its_radius`. Current pin.

### `resolution-sized-features`

**What happens below the resolution `c`.** solidcore builds a block thinner than `c`; scx refuses it (`Size`). Faces 0.1`c` and 0.5`c` apart stay separate in solidcore (7 and 8 patches) and become one in scx (6). Evidence: `pin_defects::slice`; research 72 §14.13. Current pin.

### `touch-measured-by-gap-or-radius`

**When two spheres touch.** solidcore compares the gap `r²/2` with the tolerance and scx compares the radius of the circle, so a circle of radius 1e-3 at tolerance 1e-6 is a touch in one and a crossing in the other. Evidence: research 83 §9. Earlier pin.

### `section-answered-in-another-form`

**Sections and coaxial pairs given as general curves.** solidcore answers coincident planes, cones cut through the apex and coaxial cones with a general result. It also splits at seams and leaves out pieces outside the extent in other ways. scx names the exact case. Evidence: `pin_defects::ssi_section_by_plane`, `ssi_coaxial`; research 63 §5.6 and §5.7, with counts. Current pin (counts from an earlier one).

### `spline-limits-narrower`

**What a spline may be.** solidcore refuses unclamped ends, degrees above 17 or 18, weights outside [1e-3, 100], evaluation at a domain's ends or corners, splits outside [0, 1], and Bernstein indices or parameters out of range. scx takes them. Evidence: `pin_defects::nurbs_surface_new`, `nurbs_surface_point`, `nurbs_surface_jet`, `nurbs_surface_jet4`, `nurbs_surface_eval_many`, `nurbs_surface_eval_grid`, `nurbs_point`, `nurbs_binomial`, `nurbs_bernstein`, `nurbs_bezier_split`; research 63 §2.7. Current pin.

### `rounding-of-spline-derivatives`

**The last digits of spline derivatives and enclosures.** The two sum in different orders, and solidcore's sums about the origin carry more rounding. scx's enclosures are tighter; both contain the truth. Evidence: `pin_defects::nurbs_derivs`, `curve_nurbs_jet`, `nurbs_surface_enclose_over`, `nurbs_surface_enclose_over4`, `nurbs_surface_enclose_point`, `nurbs_surface_enclose_piece`. Current pin.

### `reversed-surface-domain`

**The domain of a reversed spline surface.** solidcore reflects about the sum of the domain's ends and scx negates the parameter. The surface is the same. Evidence: `pin_defects::nurbs_surface_reversed`; research 63 §3.9. Current pin.

### `ellipse-parameter-at-seam`

**The parameter of a point on an ellipse's seam.** It may be 0 in one and a full turn in the other, or differ in the last digit (57 inputs). Evidence: `pin_defects::curve_ellipse_invert_on`. Current pin.

### `empty-polygon-area`

**The area of a polygon with no points.** solidcore fails and scx answers 0. Evidence: `pin_defects::gu_polygon_area`. Current pin.

### `part21-hex-case`

**The case of binary values in a STEP file.** solidcore keeps lower-case digits and scx writes them in upper case. Evidence: `pin_defects::p21_lower_hex`. Current pin.

### `unbounded-cylinder-height-precision`

**Heights on an unbounded cylinder or cone.** solidcore's surface runs over [−1234567, 1234567], and loses about 1e-10 in height. That is a limit of its precision, not a wrong answer. Evidence: research 63 §4.6. Earlier pin.

### `polygon-cell-pitch`

**The pitch of a grid of odd-sided polygon cells.** solidcore spaces them by width plus web, wider than one web between neighbours needs, so fewer cells fit (22 of 240 inputs). scx uses the exact pitch. Evidence: `t_cell_grid.rs`; research 86, IN9 and IN11. Earlier pin; solidcore has since moved this code out of the kernel.

### `edge-tolerance-depends-on-routine`

**An edge's tolerance depends on which routine made its trim.** The same edge gets 3.8597e-5 or 4.1805e-5. Both cover the gap. Evidence: [issues-as-filed/g-trim-raise-depends-on-caller.md](research/issues-as-filed/g-trim-raise-depends-on-caller.md). Earlier pin.

### `cliff-overflow-round-into-wall-refused`

**A convex round over a cliff whose rail runs on into a wall is refused, though its own rule builds it.** The stepped bar of WR-631 is the profile (0,0) (10,0) (10,5) (7,5) (7,10) (0,10) swept 20. Its convex edge at (10, 5) rounded by 4 runs past the 3 wide step, and its rail there would run on under the wall at x = 7. solidcore refuses it (`RoundIntoMaterial`). Its cliff overflow builds the same kind of round where the rail stays clear (radius 6 at (10, 0), radius 2 here): the body less the corner region outside the ball's circle, clipped to the faces. scx applies that rule here too and builds the body less the region `{0 <= u <= 3, 0 <= v <= 4}` outside the circle, trimmed at the wall: volume `1700 - 20 * 3.3915630998811643 = 1632.1687380023768`, the closed form of the pin's own `removed_area`. The concave round of 8 at the step's foot (7, 5) is refused by both: the ball rolled on the step's rim has its foot above the wall's top (scx `RollWhy::OffFace`). Evidence: `crates/scx-blend/tests/rails_off_faces.rs` (`the_stepped_bar_overflows_as_the_pin_builds`, `a_concave_round_past_both_rims_is_refused`); research 88, "blend-solver port slice 1 as built" and "slice 2". The same holds where the wall stands on the face as a boss astride the round's contact line (row PF1559): the 40 x 30 x 20 block with a 4 x 4 x 5 box boss at (18, 6, 20), its front top edge rounded 8. In the edge's middle the rail on the top (y 8) lies under the boss, off the top there. solidcore refuses it (`TooLarge`, 5.99, `RunsIntoMaterial`, its `!on_face` judgement in `rails_fit_their_faces_judged`: the top's edge nearest the rail's foot is the boss's concave foot). Pin 6ead6f50ca builds it (12-18 probe): the round stopped on the boss's column carried down, 23531.292359, 12 faces, wherever the boss stands along the edge, and scx builds the same (row PF5551, `crates/scx-blend/tests/keep_features.rs`, `a_boss_astride_the_contact_line_stands_whole_on_its_column`; scx before built the round under the boss, 23530.619, 13 faces, at x = 18). A wall whose foot crosses the rail partway along the edge (`Overflow::Leaves`, a boss's foot circle) stays refused as solidcore refuses it (PF1375). Current pin.

### `step-round-past-its-face-at-a-reflex-corner-refused`

**A round wider than the face it rolls on, meeting a smaller round at a reflex corner, is refused, though the body has a closed form.** The part is the step of `mixed_setback.rs`, the profile (0,0) (30,0) (30,10) (15,10) (15,20) (0,20) swept 20. Its long convex edge at (30, 10) is rounded 12, past the 10 high face below it, and its upright edge at (15, 15) is rounded 1; the concave edge between them stays sharp. solidcore refuses it (`Vertex Computation Failure`, read for row PF933). It builds the same corner where the round fits, and it builds the sloped basin's uneven corner of two unequal rounds, one wider than its strip, by crossing the two sheets. scx crosses them here too and builds the closed form: the step less each round's strip, the long round's cut at the slab's floor, less their overlap in the reflex quadrant, `8533.937672787` (`step_past_truth`). A refusal by solidcore is not a bug where it does not claim the input. This one is listed because scx answers differently on purpose. Evidence: `crates/scx-blend/tests/unequal_turn.rs` (`a_round_past_its_face_beside_a_reflex_angle_is_creased_to_the_closed_form`); research 88, "area-blend-cases4 slice 1 as built". Current pin (not re-read at 303f928276).

### `fin-top-round-refused-at-seam-section`

**A fin top's round of 0.93 on a tube whose seam lies in the fin's side is refused, though it has a closed form.** The part is #19476's tube of radius 10 with a fin 0.62 thick at y = -0.62 to 0, rooted by rounds of 1. Its fin top's edge against the tube is rounded. solidcore builds radii 0.5, 0.85 and 1, but refuses 0.93 (`TooLarge`, `RailLeavesFace`). Its own test says why: the rail leaves the fin's top at the section through the vertex where the tube's seam splits the edge, and solidcore's closed-rail check then reads the off-face run as wrapping past both ends. The seam is a choice of representation, not of shape. scx's tube has no seam edge there, so scx builds the round. Its volume meets the test's closed form (`fin_top_round_volume`, the ball's section integrated over the fin's top between the root rounds) to 1e-6 relative. A refusal by solidcore is not a bug where it does not claim the input. This one is listed because scx answers differently on purpose. Evidence: `crates/scx-difftest/tests/diff/t_blend_replay.rs` (`tangent_rollover.rs::a_fin_top_round_whose_seam_lies_in_the_fin_s_side_stays_refused_at_0_93`, judged against the closed form); pin `solidcore-ops/tests/tangent_rollover.rs`; row PF1054, closed as not needed. Current pin.

### `pin-extension-from-stored-extent`

**The feature executive refuses a round's removal when its extension distance (`set_base_ext_dist`) is 0 or 0.001, though the distance only sizes the surfaces it extends while it builds the patch.** The body is the 10 x 10 x 10 box with one edge rounded 8 (`box_with_large_fillet`), and its round is taken off. The distance is not a limit on the result: the pin builds the cube (1000) at 1e-9, 0.5, 10 and 1e6, and at the automatic distance (negative: twice the loop's box). At 0 it refuses the distance as not positive. At 0.001 it refuses `ExtensionWithinTolerance`, naming an identity radius of 0.00238, because the planes' stored extents end at the round's old edge. The truth at every distance is the cube, 1000. No production caller sets the distance. scx has no counterpart: its neighbours run on as far as the gap needs (`Feature::within` is a limit on the result, which the pin doesn't have). It builds 1000 for all of these. The slug's name is from a first reading, which took the distance for a reach from the stored extents (ruling 12-05, revised). Evidence: the pin's golden scripts `generated.json` `ext_dist_*`, replayed in `t_defeature_replay` (0 and 0.001 `match-truth`, the rest `match-pin`); research 88, "blend-misc10 port slice 2 as built". Current pin.

### `pin-every-face-empty-base`

**Taking every face of a body off returns an empty base in solidcore and a refusal in scx.** The pin's `FeatureExecutive` makes a feature of all of a body's faces (named, or reached from a seed across an empty loop), and returns Ok with base volume 0 and the whole body as the feature. scx refuses with `LocalRefusal::EveryFace`: no neighbour is left to close the gap. Ruled 12-05 (bm10 Q2). Evidence: the pin's golden scripts `all_faces_defillet`, `all_faces_filleted_box` and `empty_edges_defillet`, replayed in `t_defeature_replay` (`refused-on-purpose`). Current pin.

### `tangent-strip-removal-refused`

**Removing the 2 mm flat beside an r = 8 round on a 10 mm box is refused, though the round's cylinder runs on and closes the gap.** The body is `box_with_large_fillet`. Its top strip (pin face 1) is refused `TangentNeighbours` ("faces along the loop meet only tangentially"). Its side strip (pin face 3) is refused `NotEnclosed` (extended by 20). In both, the round's cylinder, centred 8 in from the two strips' planes, run on past the tangent line meets the far plane (x = 0, or z = 0) 9.746 from the axis line's foot. The healed body has volume 10 (20 + F(8) - F(-2)) = 860.9721731439804, with F(u) = (u sqrt(64 - u^2) + 64 asin(u / 8)) / 2. scx builds both at that volume (`t_defeature_replay`, `match-truth`). Evidence: research 88, "blend-misc10 port slice 1 as built". Current pin.

### `groove-own-patch-past-seam-refused`

**A groove about a drum's top rim taken off, its wall rim closed by its own patch (`FromOtherBrep`) and the top run on (`ExtendSurface`), is refused `NotEnclosed` once the tube's centre sits below the top, though the band round the tube meets the top's plane.** The body is a cylinder of radius 8 and height 10 less a torus of tube 2 about the axis, its centre circle at radius 8 and height zt. The band runs from the wall rim (radius 8, height zt - 2) outward round the tube and meets the top's plane z = 10 at radius 8 + sqrt(4 - (10 - zt)^2); the top grown out to that circle closes it. The pin (ba1011fe0d) builds zt = 10.5, 10.2 and 10 (2129.398982, 2162.7106008, 2185.288129534044, matching the closed form), and refuses zt = 9.8, 9.5 and 9 (`NotEnclosed`, extended by 24.04, 24.25 and 25.07): there the band passes the torus's outer equator, its `v` seam, before it meets the plane. Truth by Pappus: the drum plus the tube's section right of the wall and below the top, 640 pi + 2 pi (8 A - M), with c = 10 - zt, A = (c / 2) sqrt(4 - c^2) + 2 asin(c / 2) + pi and M = -((4c - c^3 / 3) + 16 / 3) / 2: 2207.8656582919616, 2241.1772770675343 and 2292.97637747797. scx builds all six at the closed form (`crates/scx-local/tests/defeature.rs`, `a_groove_s_wall_rim_closed_by_its_own_patch_meets_the_top_run_on`). The same holds on a cone frustum's wall (radius 9 at the foot to 7 at the top of 10, or 7 to 9, the tube's centre on the wall's line at zt = 9.5): the pin refuses `NotEnclosed` (extended by 20.65 and 27.85) and builds zt = 10; scx builds both at the closed form (`a_cone_groove_s_wall_rim_closed_by_its_own_patch_meets_the_top_run_on`). Evidence: research 88, "ledger-local-12 slice 2 as built" and "ledger-local-13 slice 1 as built". Current pin.

### `draft-out-floating-boss-touches`

**A cylinder's side drafted out under a floating boss leaves two pieces that touch over a face, which is no solid.** The part is a cylinder r 20 x 60 with its top edge rounded r 2, and a boss r 2.4 x 4.8 standing on the top's plane at rho 21 or 22.3. The boss already floats in the input: the round lies 0.09 under its foot at rho 18.6. Drafting the side out 3 degrees makes the top's radius 23.14, and the drafted top's flat runs to rho 21.04, under the boss's foot. solidcore returns the drafted cylinder and the boss as two pieces sharing that face (87822.857883312, 7 faces). The truth is one piece, with the boss fused onto the top (same volume). Leaning in, the flat ends at rho 14.96 and two separate pieces is the truth; both kernels build that. scx refuses the out case (`DraftRefusal::BreaksThrough`). Building the fused body is PF1254 (post-parity). Evidence: `crates/scx-offset/tests/draft_standing.rs` (`a_boss_over_the_side_itself_stays_while_the_side_drafts_in`); research 88, "offset-finish6 slice 2 as built"; row PF737. Current pin.

### `chamfer-corner-together-fill`

**A peg's front edge and concave arc chamfered in one call: solidcore fills the corner with one patch, scx chamfers the front edge first.** The rig case `fillets/report-peg-front-and-concave-chamfers-together-d2` chamfers by 2, in one call, a peg's convex front edge and the concave arc it turns over into. At pin 303f928276 solidcore fills the corner with a 3 x 2 Mixed patch: 9383.373306226, its own check clean (SolidCraft's rig measured 9383.4507; the pin's own test of the case asserts no volume). The same pin chamfering the two edges in turn gives 9374.142832688 front edge first and 9393.032555629 arc first. scx builds the front edge first and the arc on what it leaves: 9374.142833, the pin's own sequential answer and the closed form of that solid (the plane bevel and the cone bevel cut by the front bevel's plane, integrated apart from both kernels: 9374.14282). solidcore's patch keeps about 9.3 mm³ of the concave bevel above the front bevel's plane (the body less the front bevel and the uncut concave bevel is 9383.455). Chamfering "together" has no unique truth, so neither answer is wrong; scx's is one the pin itself gives. The rig line lands `built allowed PF1480` (`t_rig`'s `ALLOWED`). Evidence: `crates/scx-blend/tests/rails_cross.rs`, `the_peg_s_front_edge_and_concave_arc_in_one_chamfer_are_the_edges_chamfered_one_at_a_time`; research 88, "swap-misc5 slice 1 as built"; ruled 12-06 (PF1480). Seen at pin 303f928276.

### `check-passes-non-manifold-vertex`

**solidcore's full check passes a body whose faces round a vertex fall into two pieces; scx's names the vertex.** SolidCraft builds such parts on purpose: two blocks joined only at a corner point (`fillets/cov-chamfer-concave-edge-through-up-down-joined-squares`, body `b12`, vertex at (0, 0, 0); `shell/cov-shell-up-down-joined-squares-open-at-a-side-wall`, `b15`), and a hole whose rim touches the bottom face, so the material between them has no thickness at two points (`fillets/1390-chamfer-hole-rim-touching-bottom`, `b13`, vertices at (10, 0, 0) and (10, 20, 0)). A third kind (check2, PF1488 shell/offset): two pins overlapping by 2.5e-6, under the record's 3e-5 tolerance, so their rims meet in one vertex (`shell/24992-offset-face-past-two-pins-overlapping-by-a-hair`, `b17`, vertex at (1.5, 2.5e-6, -0.14); the offset's result keeps it). Truth, from the records alone: walking the corners of the faces at each of those vertices (each loop's use ending there and the next use) gives two separate cycles, three faces in each, so the boundary there is two cones meeting at a point, not one disc. solidcore: `check(All)` is valid (it has no vertex-manifold test). scx: `scx_check` at every scope lists `Finding::VertexNotManifold { pieces: 2 }`. The contract already allows such a vertex where contacts are allowed (PINCHED POLE ruling, 12-06). Neither answer is wrong about the solid; SolidCraft's feature check must not fail on this finding alone (PF1488 mapping). A fourth body: the touching sew (`sew_touching`) of a 10 x 6 x 2 plate whose triangular cut-out (0, 3) (2, 3.5) (2, 2.5) touches the outline's side x = 0 at its corner, so the plate touches itself along the line x = 0, y = 3 (four walls on one edge). solidcore builds it with each cap one loop through the corner twice, the line two edges sharing both end vertices, and its check passes it; scx's check finds VertexNotManifold { pieces: 2 } at (0, 3, 0) and (0, 3, 2). scx's sew (since PF1548) makes the line one radial edge of four fins with one vertex at each end, which scx's check admits under `Contacts::Radial` and the default contract refuses as a non-manifold edge, naming it; it no longer gives the pin's two edges (it refused `SewFault::Pinch` before, coordinator ruling 12-06 SEW: A SOLID THAT TOUCHES ITSELF ALONG A LINE; `scx-make tests/sew.rs` `a_cut_out_touching_the_outline_at_a_corner_closes_on_a_radial_edge`, volume 118). The same holds for a ring of blocks whose ends touch along a line (`a_contact_line_whose_ends_meet_other_walls_closes_on_a_radial_edge`, volume 20), where the pin splits the line's ends into two coincident vertices each. The Boolean union of two cubes touching only at a corner (0..10 cubed and 10..20 cubed, SolidCraft's `cubes_touching_along_an_edge_or_at_a_vertex_unite_into_two_solids`, PF3050) is the same: solidcore splits the corner into one vertex per cube (24 edges) and its check passes; scx keeps one shared vertex (04 D5/BO7), and its Full check lists exactly that `VertexNotManifold { pieces: 2 }` (`crates/scx-boolean/tests/sc_b8/history.rs` `cubes_touching_at_a_vertex_unite_into_two_solids`). The pin's two coincident vertices would fail scx's Full check another way (vertex clearance; shells touching where no record holds the contact). Evidence: research 88, "check1 slice 1 as built" (PF1499), "surfacing3 slice 1 as built" (KC-24) and "surfacing5 slice 1 as built" (PF1548). Current pin.

A torus cut by a cylinder that touches its inner equator from inside is another (row PF4742): torus(20, 10) cut by the plane z = 3 or 6 and by the cylinder of radius 22 about (12, 0), whose wall x = -10 touches the torus's inner equator (radius 10) at (-10, 0, 0). The faces round that vertex are two pieces (truth: the cylinder and the torus are tangent there, so the material between them has no thickness at that point). scx's check names the vertex on the input. After the top's two arcs are rounded (the PF4741 sweep), it names the same vertex on the result, and nothing else. solidcore (pin a10f65bfd5) calls both the input and the round's result valid. Test: `crates/scx-blend/tests/curved_wall_turn.rs`. Seen: pin a10f65bfd5.

### `check-passes-a-slit`

**solidcore reads a STEP block whose top face is cut by a slit without a word, and its checks pass it; scx reads it as written and its check reports the slit.**

- Input: `scx_check::faulty::STEP_BLOCK_WITH_A_SLIT` (`crates/scx-check/src/faulty/block_with_a_slit.step`, PF4969): the block `[0, 10]^3`, its top face's one loop running out along a line edge from `(0, 0, 10)` to `(3, 3, 10)` and straight back before the four rim edges.
- Truth: the face lies on both sides of that edge, so the face is not the closure of its interior and no valid solid holds it (research 88, "PF3668 as built"). The point set is the block; the slit is an edge too many.
- solidcore (pin 22d4cd3e4c, SolidCraft's `kernel-solidcore` `step_import`, `Body::validity` and `detach_kept(..).run()`, release): one body, no import warning, `validity()` empty, kept check `Ok(())`.
- scx: `scx_step::import` builds the block as written (6 faces, 13 edges, 9 vertices, nothing raised, no findings at import); `scx_check::check` reports one `Finding::Slit` for the top face and the slit edge under `Scope::Feature` and `Scope::Full` (`scx-step tests/sc_b18_step.rs` `a_block_with_a_slit_is_read_with_the_slit_and_the_check_fails_it`). scx's own stitch takes such a slit out of its face (`stitch-own-cut-left-as-slit`); import keeps the file's topology, so the file stays a body the check fails, which is what SolidCraft's tests of the failing-check path read it for.
- Row: none (scx is right).
- Evidence: research 88, "PF4969 as built (12-16, area-sc-asks-1)".
- Seen: pin 22d4cd3e4c.

### `delete-reach-from-old-face`

**A neighbour given a reach when faces are deleted (`delete_faces_within`, the pin's extension distance): solidcore lets the neighbour's surface run on by the reach past its sides, scx asks that every point the face grows to lie within the reach of the face as it stood.** Two bodies show it. (1) A 40 x 20 x 10 block with a notch (14, 0) (30, 3) (26, 0) leaning past its far mouth, its two walls deleted, the top given a reach: the farthest point of the mouth line from the top's old edges, each over its own stretch, is where the distance to the long wall k (x - 14), with k = 3 / sqrt(265), equals the distance 26 - x to the far mouth's corner, 26 - (26 + 14k) / (1 + k) = 1.867. The short wall's line run on past (26, 0) passes nearer, 0.6 (26 - x) = 1.69. (2) A cylinder r 20 x 60 with its top rim rounded r 2, bitten by a hole r 2 at (17, 0), the round deleted: the hole cuts the old top back to r 18 at x0 = 609/34, so the new rim's point (20, 0) lies sqrt((20 - x0)^2 + 18^2 - x0^2) = 2.744 from the old top, where the round's rail circle run on through the bite gives 2.
- The truth for "grows at most d" is the distance from the face as it stood, the closed forms above (1.867 and 2.744).
- solidcore extends the neighbour's surface past its sides by the reach (`ext_surface_rebuild`), so what it takes as enough follows the surface and the edges' curves run on, not the old face. scx before PF1527 read the old edges unbounded, the same kind of measure: 1.69 for the notch (a reach of 1.77 was accepted while the top grows 1.867) and 2 for the bitten top. The pin itself was not probed on these two bodies.
- scx (row `PF1527`) measures each grown part against every edge of the face's old boundary over its own interval (`scx_local::delete::farthest`, `Curve::foot_within`): the notch refuses 1.77 naming 1.867 and builds at 1.9; the bitten top refuses 2.5 naming 2.744 and builds at 2.75 (`scx-local tests/delete.rs` `a_skewed_notch_s_cap_grows_as_far_as_its_bounded_edges_say`, `a_bitten_rim_round_s_faces_grow_within_their_reach`).

Evidence: the two closed forms; research 88, "defeature6 slice 3 as built"; ruled 12-06 (PF1527, option a). Current pin.
### `strip-refused-above-resolution`

**A blend that leaves a strip of the body over the resolution but within solidcore's sheet and body tolerances together is refused as `StripBelowResolution` in solidcore, and built in scx.** The body is the pin's bridged block (`issue_2404_build_near_size_bound.rs`): a 20 x 4 x 10 block less the slot `8 <= x <= 12, z <= 9`, its top front edge chamfered `s` just under the bound 5, which leaves a strip of the bridge's back `5 - s` high.
- The truth is the pin test's closed form of the chamfer (the plane `y + (10 - z) = s` over the 16 of full section and the 4 of bridge), one solid.
- The pin refuses `s = 5 - 7e-5`, `5 - 5e-5` and `5 - 3e-5` (its `a_chamfer_leaving_a_strip_below_resolution_is_refused_with_the_size_that_keeps_it`), and the round at 1.2e-4, 1e-4 and 7e-5 under its bound `5 + 2 sqrt 2`: its window is the sheet vertex's and body vertex's tolerances together (5e-5 for the chamfer).
- scx's resolution is 1e-5: those strips are 2.1e-5 to 7e-5 high, so scx builds each chamfer to the closed form within 1e-9 and each round as one solid that passes its check (`crates/scx-blend/tests/strip_below_resolution.rs`). Strips within the resolution (1e-5 under and less) are refused by both, by name, with the pin's fit.

Evidence: the pin's own tests at the current pin; research 88, "blend-port1 port slice 1 as built".
### `one-torus-cut-twice-kept-as-two-faces`

**Two sweep cuts whose walls are pieces of one torus, meeting along a line with no crease, leave two faces in solidcore and one in scx.** The body is the pin's `cusp_block` (#15049, #22569, solidcore-ops `tests/boolean.rs`): its cut 2 subtracts two curved triangles, each bounded by an arc of the circle of radius 30 about the origin in the plane y = 0, swept along the top arc (radius 86 about the x-parallel axis through (0, 0, -56)). The two arcs are pieces of one circle meeting at its top, the cusp (0, 0, 30), so the tools' walls are pieces of one torus (major radius 56, minor 30, that axis) meeting along its outer equator, where the block's top cylinder (radius 86 about the same axis) touches it and is cut away on both sides.
- The truth: the two pieces are one surface, so the line between them is no crease (the same normal from both sides at every point); either answer is a valid solid of the same volume.
- solidcore keeps the two pieces as two faces with an edge down the equator: 9 faces, 19 edges, 12 vertices after cut 2, and 8, 17, 11 after cut 3's two tools.
- scx's boolean leaves one face of the torus there: 8, 17, 11 after cut 2 and 7, 15, 10 after cut 3, in both orders, at the closed-form volume (cut 3 removes its tools' volumes to 1e-9 relative).

Evidence: the construction above; `crates/scx-rig/tests/ops.rs`, `a_cusp_blocks_second_cut_touches_its_back_arc_at_the_cusp` and `a_cusp_swept_onto_a_coaxial_cylinder_cuts_without_noise`; research 88, "cusp1 port slice 1 as built" (row `PF1621`). Current pin.

### `sub-resolution-wall-pinched-to-four-fins`

**A cut that leaves a wall thinner than the resolution between two voids along a line: solidcore closes the wall into an edge of four fins, so the body touches itself there; scx refuses it (`ThinnerThanResolution`).**

Since PF2786/PF2787 (Brett's sub-resolution ruling 12-10), where the pinch is a plane and a cylinder along it, a plane and a sphere, or (since PF5775) a plane square to a torus's axis at its tube's top or bottom, and each tangent line ends on the rim of the plane's face, scx opens the wall instead: a mouth where the surfaces part by the zone, its area recorded (`Removed { how: Opened }`) and named in a `FeatureRemoved` warning. The result is a manifold solid. solidcore closes the same wall into four fins, or keeps a ball's touch on a face from inside as a point contact (the T12 recipe `seam-box-minus-sphere`: two shells where truth has one, the area `6 pi (4 r z - z^2)` larger at the zone `z`; `pin_defects::slice`). Tests: `crates/scx-boolean/tests/thin_at_the_zone.rs`, `crates/scx-make/tests/pinched_prism_truth.rs`, `crates/scx-prismatic/tests/contacts.rs`, `crates/scx-step/tests/write.rs`. Since PF2887 the same holds where a tangent line ends inside a face, at the quadric's end rim (a rod lying in a block, a cavity touching a block's side, a hole whose flat end touches a bore): the mouth closes on the rim, whose arc between its lines lies within the zone of the plane (tests: `thin_at_the_zone.rs`, `drum.rs`, `ops_cases.rs`, `src/tests/tangent.rs`). Where the touch is exact and opening would leave two solids that share nothing (a trough touching a block's bottom along its whole length, `pf48_49.rs`; a disc tangent to a block's back or a hole tangent to a plate's side from inside, `tp_kernel_contact.rs`, `sc_b9_bores.rs`, `sc_b12_pinch.rs`), the line is no wall: since PF3057 (ruling B, 12-12) scx builds the two solids at an edge of four fins, as solidcore does (no difference). A split by a touch within the resolution but not exact is still refused `ThinnerThanResolution` (ruling (c)). The inputs below whose pinch is of another kind are still refused or closed as described.

- Input: the pin's #24264 sweep (its `a_cut_whose_tool_corner_lies_on_a_rim_leaves_a_valid_body`). A cone wall, the profile (4, 0) (12, 8) (12, 9) (4, 1) turned a whole turn about z, less a 3 square prism standing on z, turned 45 degrees, with a corner at radius `4 + d` on the 45 degree ray, one side along the ray and the other square to it. For `d` = 1e-10, 1e-9, 1e-7, 3e-7 and 1e-6 the side square to the ray is tangent to the circle of radius `4 + d`, so it passes `d` outside the wall's bore (the cylinder r = 4).
- Truth: between the tool's corner and the bore the wall is `d` thick at the corner line and thickens away from it, so the exact body is one manifold solid of volume `128 pi - 9` to within the lens under the rim (under 1e-7). By construction.
- solidcore: builds each one with the volume `128 pi - 9` to 1.2e-13, and its check at Level 2 passes, but the body is not a closed manifold (`brep_is_closed_manifold` false, `brep_is_closed_touching_solids` true; 9 faces, 22 edges), the same body it builds for `d` = 0, where the corner lies on the bore. The wall is closed into an edge of four fins along the corner line. At `d` = 1e-3 it builds the manifold body (8 faces, 20 edges).
- scx: refuses each one `ThinnerThanResolution`, under the PF506 ruling (docs/04, 12-03): a wall thinner than the resolution pinched to a tangent edge between two voids is refused, not returned as a body touching itself where the exact one is a manifold wall. A finer resolution builds it. `d` = 0 and every corner inside the rim build `128 pi - 9`, as in solidcore. The same ruling covers brep-bench `tangent/bore-a-micron-from-the-wall`.

Evidence: a probe of the current pin on the input above (12-06); `crates/scx-make/tests/revolve_sheet_tp.rs`, `a_cut_whose_tool_corner_lies_on_a_cone_walls_rim_leaves_its_volume`; research 88, "boolean port slice 6 as built" and "boolean52 slice 1 as built". Seen at pin `303f928276`.
- Second input (PF2232, pin test `parallel_holes_a_hair_less_than_tangent_cut_as_touching`, the pin's #15429 drill case): a 20 x 20 x 10 plate cut twice by holes of radius 2.5. Two through holes along z whose axes are 5 + 1e-9 apart leave a wall 1e-9 thick between them along the line where they nearly touch; a drill along y (wall then a 118 degree point) whose axis is 2.5 + e above the plate's bottom face (e = 1e-9, 2.3e-9, 1e-8, 1e-7) leaves a wall e thick between its bore and the outside, cut after a first drill 5 - e from it (the bores overlapping) the same wall remains; at e = -1e-9 (the drill 1e-9 through the bottom face, 5 + 1e-9 from the first) the wall lies between the two bores instead. Truth: each body is one manifold solid of the closed-form volume (plate less the holes' volumes plus the lens they share), with a wall e thick at the line, by construction. solidcore: builds each as the body touching itself along that line (counts [8, 22, 14] for the holes, [12, 27, 16] for the drills, the same as for a wall of 0), as its test asserts. scx: refuses each one `ThinnerThanResolution` (12 calls of the captured test: pt-233acf00, 31242ea6, 44f247c1, 601b3b67, 7a1b27de, 82f01eb7, 95205ef0, 9ebf1bde, ade27c58, c1224742, d3bc42d0, de706a0f), under the same ruling; holes that overlap by e (no wall) build as in solidcore. Seen at pin `ba1011fe0d` (`booleans_pin_tests`).
- Third input (PF2682, SolidCraft's `a_round_hole_touching_a_walls_end_at_a_closed_corner_stays_a_hole_of_the_wall`): a radius 4 hole through a sheet wall, meant tangent to the wall's end, stops 3.0e-10 short of it in float. solidcore builds the body touching itself, and scx refuses it, as above. A hole on the end or past it by less than the zone builds the touching body in both. Evidence: `crates/scx-boolean/tests/thin_at_the_zone.rs`.
- Fourth input (PF2858): a 2.5 thick plate with a radius 1.5 pilot hole, less a counterbore ring (radius 3, 1 deep) whose bore, radius `1.5 + w`, leans `a` radians from `(w, 0, 1)` on the hole's axis. The plate keeps a crescent between the walls, `0.5 a + w` thick at most at the floor and `1.5 a + w` at the top. At `a` = 8e-6 (`w` = 0 and 2e-6) and 1.5e-5 (`w` = 0) the crescent is thinner than the resolution at the floor and past it at the top. Truth: one manifold solid that keeps the crescent (closed form: the level cuts' crescent areas over the height, 3 a for `w` = 0). solidcore: builds each, the crescent kept (2.400e-5, 3.942e-5, 4.500e-5), its check at Level 2 passing. scx: refuses each one `ThinnerThanResolution`: the floor's rim lies within the zone of the hole's wall all round, the crescent there a wall between the hole and the counterbore pinched to the rim; opening its thin part would cut off the part past the resolution (Brett's sub-resolution ruling (b), (c)). Past the resolution everywhere (`a` = 3e-5, or 1.5e-5 with `w` = a / 4) both build, at the same volume. Evidence: `crates/scx-boolean/tests/tilted_bore.rs`; a probe of the pin at `ba1011fe0d`.
- Fifth input (PF5775, the pin's #33647 `issue383_seed4_box_difference_tangent_torus`, its test `intersection_edges_carry_trims_within_tolerance_on_a_tangent_torus`): a 7.5 x 7.5 x 27.5 box at (22.5, 25, 22.5) less the z torus at (20, 22.5, 25 + dz) of radii 10 and 2.5. At dz = 0 the tube touches the box's bottom along the arc of radius 10 inside it, at 1e-6 it stands that far above, at -1e-6 it dips that far through. Truth: the box less the torus's 165.1174189345809 inside it at 0 and 1e-6, 165.1174189028158 at -1e-6 (quadrature of the closed-form integrand between its breaks, mpmath, 30 digits); at 0 the exact body touches itself along the arc. solidcore (probe at `a04dce878a`, its test's merge options): at 0 the exact pinch, an edge of four fins along the arc, the bottom in two faces (20.934 and 35.316) and the tube in two (24.32225, its test's face from the arc to its seam, and 88.168); at 1e-6 the bottom whole, the 1e-6 wall kept; at -1e-6 the slit; volume 1381.757581065416 (0, 1e-6) and 1381.757581093209 (-1e-6), its Level 2 check passing all three. scx before PF5775: the four-fin edge at 0 and -1e-6, which the contract that refuses such edges calls broken, and `ThinnerThanResolution` at 1e-6. scx since PF5775: the plane and the torus join the mouth's pairs: each of the three is opened along the arc, the mouth two circles on the tube the zone off the bottom (half width 0.0067 to 0.0074), the bottom's strip between them recorded `Opened` and named; one torus face (112.34006 at 0, its closed form to the edges' accuracy); the volume the truth's within the records' bound; manifold and Full clean. An exact circle touch that is the sole link between two parts keeps the four-fin edge as a line does (PF3057). Evidence: `crates/scx-boolean/tests/sc_repin_c17_booleans.rs` (`a_box_less_a_tangent_torus_opens_its_bottom_along_the_arc`), `crates/scx-ssi/tests/torus_mouth.rs`; the pin probe above.
- Sixth input (PF5797): a frustum of radii 3 and 2 and length 10 lying in the block [0, 20]^2 x [0, 10], its axis leaning by its half-angle so its lowest generator runs level dz above the bottom (0, 1e-6, -1e-6). Truth: the block less the frustum, `4000 - 190 pi / 3` = 3801.0324653 (the sliver under the bottom at -1e-6 under 1e-7); the cavity's wall on the bottom is thinner than the resolution, and the block's material meets round the cavity, so the line is no sole link. solidcore (probe at `a04dce878a`, every UpstreamFixes flag on): the cavity kept whole and touching the bottom, 3801.032465273 at all three, all edges of two fins, Level 2 passing. scx before PF5797: an edge of four fins along the generator at all three (the contract that refuses such edges calls it broken). scx since PF5797: the plane and the cone join the mouth's pairs: the wall is opened along the generator, its mouth the frustum's section the zone off the bottom (a parabola, `scx_ssi` `section::mouth::cone`, each arm's distance from both surfaces certified), one `Opened` record, the volume the truth's within its bound, manifold and Full clean. An exact generator touch that is the sole link keeps the four-fin edge (`exact_generator_touch`). Evidence: `sc_repin_c17_booleans.rs` (`a_frustum_on_a_blocks_bottom_opens_along_its_lowest_generator`), `crates/scx-ssi/tests/cone_mouth.rs`.
- Seventh input (PF5797): the block [-15, 15]^2 x [0, 10] less the ring of radii 10 and 2.5 whose axis leans 5e-7 to 7.9e-7 rad, its tube's bottom at the block's bottom within 1e-6. The lean over the tube's reach, `s (R + r)`, lies between half the zone and the zone: the bottom circle is under the tolerance of the plane by the depth rule, but does not stand within half the zone of it all round, so it has no mouth. solidcore: the ring cut whole, 7766.299449864, seven faces, all three dz. scx before PF5797: the depth rule read the circle as touching (its lean under the tolerance), the mouth declined it, and the cut was refused `ThinnerThanResolution`. scx since PF5797: a tube's top or bottom is read as a circle only where its lean is under half the zone; past that it is read as the leaning plane further on (one touch on the tube's outside), as at a lean past the zone: the ring cut whole, 7766.299449864, as the pin. Evidence: `a_ring_leaning_past_half_the_zone_under_a_blocks_bottom_is_cut_whole`.
- Two tori (PF5797, no change): two rings of radii 10 and 2.5 stacked in the block [-15, 15]^2 x [-8, 8], their tubes touching along the circle of radius 10. solidcore and scx alike keep the edge of four fins along the circle, 11932.598899728; no mouth between two tori, as between two parallel bores (PF3319). Rings side by side (radii 10 and 15 + dz, both r 2.5): solidcore leaves an edge of three fins at every dz (Level 2 fails); scx keeps four fins at 0 and -1e-6 and refuses `ThinnerThanResolution` at 1e-6. Evidence: `two_stacked_rings_in_a_block_keep_their_four_fin_circle`. Stacked a hair apart (PF5817, probe at `a04dce878a`, fixes on): at dz +1e-6 (and 3e-6, 9e-6) solidcore keeps the wall, two whole tori (986.96 each), 11932.598899728; at -1e-6 it crosses the tubes in two circles 3.2e-3 apart and keeps the lens band of one tube (0.1987 mm^2) inside the joined cavity, two edges of three fins (Level 2 passing), 11932.598899860, the truth's (the lens 1.3e-7). Truth: at +dz two cavities and a wall dz thick along the circle; at -dz one cavity, each tube's band inside the other gone, two edges of two fins. scx reads both by the rule it reads two parallel bores by (solidcore keeps both bores whole at +-1e-6 too): the wall at +1e-6 is under the resolution all round the circle and is pinched to the four-fin edge with one `Opened` record (area bounded by the smaller torus face, 1977 mm^2 since PF5817, 24585 before), Full clean, 11932.598899728; the lens at -1e-6 no thicker than the tolerance is one touch, the same edge with nothing removed (the lens's 1.3e-7 left out, under the zone times its area). Past the zone (2e-5) both keep the wall.

### `wall-round-just-past-face-end-carried`

**A round on a wall's foot whose contact on the top falls less than about 0.09 mm past the top's sharp end: the pin carries the top on and cuts the round off at the end; scx rolls the ball on the end, as the pin itself does from about 0.09 mm on.**

- Input: SolidCraft's `walled_plate` (plate 30 x 10 x 20, a wall rising from (20, 10) at 90 or 120 degrees to the top), the inside edge rounded with `r = c tan(wedge / 2)`, so the contact on the top lies `c` from the edge and `e = c - 10` past the top's end at x 30. The pin's test `a_blend_in_a_wedge_up_to_square_runs_on_past_its_face` (and the 120 degree one) takes `c` 10.01, 10.02 and 12.
- Truth: a constant-radius round's ball touches both faces. With the top ending at x 30 the ball cannot touch the top past it, so it rolls on the end (30, 10): its circle is tangent to the wall and passes through the end. That body's section is the pin test's own `wall_round_on_the_tops_end`, at every `e > 0`. By construction.
- Pin: at `c` 10.01 and 10.02 SMLib refuses the plain round as too large: the ball on the end lies within its 0.5 degree angle tolerance of the top's normal. The application layer (`fillet_removing`, SolidCraft's carry-a-blend-past-a-flat-face policy, KC-13) then carries the top on and cuts the full tangent round at x 30, leaving a lip about `e² / 2r` (about 5e-6) high. Its section is short of the rolled one by about `e² / 2` (10 e² mm3 over the 20 mm wall: 1e-3 at 10.01, 0.1 at 10.1). At `c` 12 (`e` 2) the pin rolls the ball on the end, so its answer jumps at about `e` 0.09, where the ball leaves the tolerance.
- scx: rolls the ball on the end at every `e > 0` (90 degrees, `c` 10.01: 430.06151 added; 120 degrees: 323.15372), and matches the pin's `wall_round_on_the_tops_end` closed form to 1e-12 at `c` 12. The carry-on is SolidCraft policy and stays in SolidCraft (12-06 SWAP-ADAPTER ruling, PF1520); row `PF1798` closed by design (12-07).

Evidence: the pin test above and its two closed forms (current pin, `303f928276`, `crates/kernel/src/blend.rs`); scx runs on the same bodies, and both closed forms re-derived independently (12-07).

### `pin-round-refuses-past-trace-domain`

**A round wider than both its faces: solidcore builds it while the ball's contacts lie within its trace's grown domain and refuses it from there on, though the geometry does not change; scx builds every size.**

- Input: the bar 1 x 1 x 10 (`create_linear_sweep` of the unit square, 10 along z), one long edge, at (1, 1), rounded `r`. Both faces are 1 wide, so from `r` 1 on each contact lies off its face.
- Truth: the round's section is the square less what lies outside the ball's circle, centre `(1 - r, 1 - r)`, radius `r`, so the body is 10 times the area of the square inside that circle (the pin's own answer at `r` 1.5 and 1.9). Integrated in closed form along x: 5.4540604019, 3.5787480748, 3.1514674363 and 0.2889860953 at `r` 1.5, 1.9, 2 and 3.
- Pin (303f928276, probe): builds 5.454060401859 at 1.5 and 3.578748074771 at 1.9. From 2 on (2, 2.1, 2.2, 2.5, 3) it refuses `NoRoom(RailLeavesFace)` (`edge_refusals::untraced_round_leaves_its_face`), caused by `fillet_solver::p4` `NoTracePoints`. The trace runs only on the base surfaces' natural domains, grown by `surface_extension_factor` (0.5) times their size plus the fork's WR-609 reach (`setup_offset_extension`, `trace_reach::reaching_extension`). Once the contact `(1, 1 - r)` leaves that grown domain, no section is found. The cap, not the geometry, makes it refuse.
- scx: builds a valid solid at the closed form at every size (3.151467436277 at 2 and 0.288986095348 at 3). Row `PF1968` closed as scx-better (12-07).
- The same on a quarter washer (radii 9 to 10, a quarter turn, 1 thick), its outer top arc rounded `r`. The truth is the washer inside the ball's torus, by Pappus: 10.2317025728, 8.0104230780, 4.5865547223 and 0.4121825522 at `r` 1.2, 1.5, 2 and 3. The pin builds 10.231702572763442 and 8.01042307801801 at 1.2 and 1.5, and refuses at 2 and 3. scx builds all four at the truth (row `PF1967`).

Evidence: scx-blend tests/rails_off_faces.rs `a_round_wider_than_both_faces_is_the_bar_inside_its_ball_past_the_pins_trace_domain` and `a_quarter_washer_s_arc_rounded_wider_than_both_faces_keeps_it_inside_the_torus`; research 88, "ledger-blend-49 port slice 1 as built".

### `mitre-rails-cross-behind-refused`

**Two rounds of unequal radii, mitred where their edges meet at an obtuse corner, are refused when their rails cross behind the vertex along one of them, though the turn is valid.**

- Input: a block whose top T has a 135 degree corner. The vertex is (0, 0, 2). Its wall W is x = 0, its wall C runs from the vertex along (1, -1)/sqrt 2, and a face F cuts the corner below it (`end_face_mitre::obtuse_block`). The top's edge along y is rounded r, the edge along C is rounded q = 0.25, and the turn is mitred.
- Truth: on T, the first round's rail is the line x = r and the second's is (x + y)/sqrt 2 = q. They cross behind the vertex along the first rail when r > sqrt 2 q (0.354), and along the second when r < q / sqrt 2 (0.177). That crossing still lies on T, and the crease between the two rounds runs from it. Each round is a cylinder whose axis is the ball's centre line, at its radius from T and from its wall. At r = q the crease lies on the walls' bisector plane and the volume has a closed form (`taken_obtuse`).
- Pin: by its source, refuses r 0.1 and 0.5 with `EndFaceMitreRailsDoNotCrossAhead` (`fillet_geom::p2::crossings_ahead`). This is a check on where the second-order rails cross, not a limit of the geometry.
- scx: builds every r in 0.1, 0.25, 0.3, 0.33 and 0.5. Each result is a solid under the full check and the contract, and the volume taken grows with r. Each round is a cylinder of its radius with its axis on the ball's centre line, to 1e-9. Every edge lies on both its faces' surfaces at 17 points: to 1e-9, or for the marched crease within its recorded accuracy (largest miss 9.6e-8). At r = q = 0.25 and 0.5, the volume matches the closed form to 1e-9 of the body. Ruling 12-07: valid input never becomes a refusal, so the refusal is not ported.

Evidence: `crates/scx-blend/tests/end_face_mitre.rs` (`unequal_rounds_whose_rails_cross_behind_the_vertex_build_true`, `equal_rounds_at_an_obtuse_cut_corner_mitre_on_the_bisector`). The pin's refusal is read from the current pin source (`303f928276`), not run.

### `split-ruling-chamfer-one-cone-face`

**An equal chamfer on both pieces of a ruling split in two: solidcore keeps the split and leaves two cone faces; scx takes the split out first, as both do for a round, and leaves one.**

- Input: the profile (0, 0), (5, 0), (7.5, 5), (10, 10), (0, 10) revolved 0.4 about y, so the slanted side is one cone written as two faces split at (7.5, 5); both pieces of the ruling chamfered equally by 1, 1.5 and 2.
- Truth: the two cone faces are one surface and the two edges one line, so the chamfer is the chamfer of the unsplit ruling: the same body as the profile without (7.5, 5) chamfered on its one edge.
- Pin (303f928276, probe): builds all three with 8 faces, at 109.609847832632, 98.338571099303 and 79.664758226995, the one-ruling volumes; at 2 its own check fails. It takes splits out for rounds only.
- scx: takes the split out for equal chamfers too where the chain is collinear pieces on one plane face beside one cone surface, decided before the build (ruling 12-07); the chamfer then meets one cone face. Same volumes to 1e-9, full check Solid at all three. Before, 1.5 and 2 were refused (the cone wall's region takes one edge).

Evidence: `crates/scx-blend/tests/cone_wall.rs` (`chamfers_leaving_a_split_ruling_build_the_whole_ruling_s`); research 88, "ledger-blend-51 slice 2 as built". Current pin.

### `g2-turn-refused`

**Two curvature-continuous rounds turning at a sharp edge: solidcore refuses them, with the mitre asked or left to Auto; scx builds the mitre, G2 on every rail.**

- Input: the block `[-20, 20]^3` (or `[0, 40]^3`), its two top edges that meet at a corner rounded `r` 2 with the order-2 section at the equal-area fullness, the upright edge there left sharp.
- Truth: the mitre is the block less both rounds' regions, each cut on the plane bisecting the turn, so it removes `2 A (40 - s)` (`A` the section's area, `s` its centroid's distance from the wall, both read from one round alone); the rounds' rails are G2 to the faces by the section's construction.
- Pin (303f928276, probe): `Blend::Curvature` at 2 refuses `NotSolid` under `Turn::Mitre` and `Turn::Auto`, and `CornerRefused` with a setback of 3 or 5 asked at the corner. `Blend::Round` builds the mitre at the closed form, 67.905624994.
- scx: builds the mitre at the closed form under Mitre (row `PF1971`) and Auto (row `PF1969`, ruling 12-07), no fill, every rail proved G2. Before PF1969, Auto took the n-sided setback fill, which is tangent only (a curvature jump of 3.35/mm at a seam under a G2 ask); a setback asked at such a turn is refused, as the pin refuses it.

Evidence: `crates/scx-blend/tests/g2_turn_mitre.rs`; research 88, "ledger-blend-51 slice 3 as built".

### `u-rim-roll-on-across-a-seam`

**A constant round along the whole rim of a U slot in a block rounded all over, where the ball rolls on from the slot's inner corner rounds onto the block's rounds across their smooth seams: solidcore refuses it; scx builds it.**

- Input (SolidCraft, row `PF2010`): the block `[-50, 50] x [-50, 50] x [0, 20]`, every edge rounded 10 (so each side is a half cylinder and each corner a half ball); the slot `x > -40, |y| < 40` cut through it; the slot's two inner corners at `x = -40` rounded 22; then the rim loop (14 edges, one tangent chain at 0.5 degrees, picked at `(45, -40, 18.66)`) rounded 2.
- Truth: every edge of the part that is not smooth is on that loop and every face's curvature radius is at least 10 (convex) or 22 (concave), so the rounded part is the part's opening by a ball of radius 2. Its removed volume, by an independent column integral of that opening (the eroded part is the square grown by 8 less the slot grown by 2; Richardson from grid steps 0.02 and 0.01, error under 0.01): 587.958. The part's volume is closed form, `19360 + 25480 pi / 3` = 46042.5936045.
- Pin (303f928276, probe, the same part and chain): refuses, `BlendFailed` 1001 (fillet executive: "Fillet Corner Error: Unable to Compute Geometry"), as for Brett's design. With the slot 79.8 or 79 wide (the walls just inside the block's round seams, leaving a top strip 0.1 or 0.5 wide) it refuses the same way; scx refuses those too (`TooLarge` at the strip), a gap of both kernels.
- scx: builds a Solid (full check clean) taking off 587.9631, 0.005 from the truth (row `PF2010`: at each inner corner end the kept rail reaches its own smooth seam exactly at the join, and the last piece joins the straight wall's run there). Main refused it `RollOn`.

Evidence: scx-blend tests/u_rim_roll_on.rs `brett_s_u_rim_round_takes_off_the_rolling_ball_s_volume`; research 88, "ledger-blend-63 slice 2 as built". Current pin.

### `near-coincident-conics-meet-not-overlap`

**Two conics closer than the resolution give their crossings as meets in scx and one overlap in solidcore.** Two ellipses of semi-axes 20 and 12, the second moved `1e-11` or `1e-13` along its major axis or turned `1e-12` about its centre, cross exactly at the ends of the minor axis; two circles of radius 20 whose centres are `1e-11` apart cross on the line square to the centres' offset; two circles tangent to within `2e-11` touch at one point. solidcore's `curve::crossings` (tolerance `1e-6` and `1e-9`) gives each pair one crossing at parameter 0, reading the pair as the same curve within its tolerance. scx's `scx_planar::crossings` gives the meets that hold the closed-form crossing parameters (one simple meet at the minor vertex, one at 45 degrees, one meet of multiplicity 2 at the touch), in tens to a couple of hundred units (PF2411). The pairs do cross there, so scx keeps its meets (coordinator ruling, correct over pin). Evidence: scx-planar `near_conics::`. Current pin.

### `region-overlap-past-resolution-read-as-touch`

**A planar cut whose edge reaches 1.4 resolutions into a panel past its edge leaves a notch that deep in scx; solidcore reads the two edges as touching and leaves the panel whole.**

- Input: SolidCraft's `sheet.fold` trimming a panel (a trapezoid whose bottom edge runs along y = y0) with a relief cut (a rectangle 64 wide whose top edge is at y0 + 1.4e-7), Subtract, resolution 1e-7 (gist `repro-pf2615-fold-leaning`). scx's own form: scx-planar `fold_pieces::a_cut_a_little_over_the_resolution_into_a_panel_notches_it` (a 58-wide cut 1.5e-7 in).
- Truth: the cut's top edge lies 1.4e-7 inside the panel, more than the resolution, so the difference is the panel less a 64 by 1.4e-7 strip: its outline has the notch's three sides, and its area is the panel's less 64 x 1.4e-7 (closed form).
- solidcore: `planar_regions_boolean_with_history` (tolerance 1e-7) answers the panel unchanged, four sides, as if the two edges were one (how it reads them was not traced).
- scx: builds the notched panel (PF2719; before it, refused `Undecided`, the cut's sides inside the panel being only 1.4e-7 long). The notch is what the input holds at the resolution asked for; an answer without it would raise the tolerance. A caller whose edges carry more error than the resolution it passes gets the slivers that error makes.
- Seen: current pin (ba1011fe0d).

### `inside-round-fill-not-counted-breaks-through`

**An outer round over a thin wall, with the inside corner rounded in the same blend, is refused for breaking through where the inside round meets another round, ends on an oblique face or runs skew to it, though the inside round fills what the outer one opens.**

- Input: the pin's `blend_hollow.rs` #1668 box (104 x 64 x 42 hollowed 100 x 60 x 40 from below, 2 mm walls), the outer top edge (0, 32, 42) and the inside corner edge (0, 30, 40) rounded R7 together: (1) with the hollow's inside roof edge at x = 50 rounded R7 too, mitred (`an_inside_round_meeting_another_round_is_no_fill`); (2) with the hollow's +x end cut on x - 0.1 y = 46 (`an_inside_round_ending_on_an_oblique_face_is_no_fill`); (3) with the hollow turned 0.02 rad about z, the wall 1 to 3 (`an_inside_round_skew_to_the_outer_one_is_no_fill`).
- Truth: the outer round's arc (centre (25, 35) in (y, z)) runs over the hollow's corner, but the inside round's arc stays below it over the whole corner square for every wall from 1 to 3, so all the outer round would open lies in what the inside round adds, and the wall left is the crescent between the arcs, 2 thick where it meets the flat walls. Closed forms, `A = (1 - pi/4) 49`: (1) 39552 + 56 A - 343 (5/3 - pi/2) = 40107.983913061 (the two fills' union, less their common part in the corner cube); (2) 49152 - 5 A - 34.3 (5/6 - pi/4) = 49097.778373704 (the inside round runs to the oblique plane at each point of its section); (3) 39552 - 4 A = 39509.938040026, the pin's own closed form for the square hollow (`an_inside_round_holds_the_wall_an_outer_round_runs_over`).
- solidcore: refuses all three `TooLarge { BreaksThrough }`, naming the outer round's own fit 4 + 2 sqrt2 (or 5.0028 for the turned hollow): it counts the inside round as fill only where it ends alone and square on both sides and runs beside the outer round's band, as its tests assert.
- scx: builds all three, each within 1e-15 of its closed form (`crates/scx-difftest/tests/diff/t_fillets/oracles.rs`, `outer_and_inside_rounds_on_a_hollow_meet_their_closed_forms`; row PF1377, research 88 "blend-oracles-1 slice 1 as built").
- Seen: current pin (ba1011fe0d). A refusal by solidcore is not a bug where it does not claim the input; this one is listed because scx answers differently on purpose.

### `crossing-bands-refused-ridge-valid`

**Rounds or chamfers whose bands cross on a wall thinner than both are refused, though the blends meeting at a ridge are a valid body.**

- Input: the pin's `blend_crossing.rs`: (1) #871's part (a plate under a block between y = 12.744 and 22.693, a window y 14 to 19.2, z 7 to 14.1, along x from 9.5 to 23.5) rounded R1 along every edge of both end faces (`overlapping_rounds_are_refused_and_rounds_that_fit_close`); the wall between the block's side and the window is 1.256, under the two rounds' 2; (2) a disc r 14.5 less an equilateral triangle of side 21, its four top edges chamfered 0.8 (`chamfers_crossing_at_a_ring_corner_are_refused_and_apart_build`); the inner chamfers' mitred bands reach 13.724 from the axis at the triangle's corners, 0.024 past where the outer band starts.
- Truth: each blend as it is alone, the part two of them would take taken once, so they meet at a ridge (the rounds' arcs cross 0.072 into the part): (1) the part less, on each end face, `L (1 - pi/4)` along its two loops (L = 107.6, the pin's own form for the radii that fit) less the overlap counted twice, 3839.912804287; (2) the ring less the outer chamfer by Pappus and the three mitred inner ones, plus the overlap at each corner (9.3e-7 each), 18732.785533400. The overlaps are quadratures split at every kink.
- solidcore: refuses (1) `TooLarge { BandsOverlap }` and (2) `NoRoom`, as its tests assert.
- scx: builds both, within 1e-15 of the truth (`oracles.rs`, `rounds_both_sides_of_the_thin_wall_meet_at_the_ridge_s_volume`, `ring_chamfers_crossing_at_the_corners_meet_the_ridge_s_volume`), under the 12-06 ruling (kept boss in a band: a valid body at the solid's closed form is SCX-BETTER where the pin refuses).
- Seen: current pin (ba1011fe0d). A refusal by solidcore, listed because scx answers differently on purpose.
- Also (row PF3011): #18563's part (the block cut by the sphere, `crates/scx-blend/tests/bands_past_end.rs`) drilled r 0.1 at (29, 15.6), its `x = 30` top edge rounded 1 and the drill's top rim 0.05 in one ask. The round's rail `x = 29` runs through the drill past the edge's end and crosses the rim's rail. Truth: the two single rounds' intersection, 59819.533745902001 (the part and the round alone from the pin's #18563 closed form less the drill, the rim alone by Pappus, what both take off, 4.400877e-5, by quadrature). solidcore: `NoRoom` (probe at ba1011fe0d; it builds each alone at scx's volumes, 59819.534076637217 and 59826.190379379877). scx: builds it Full-clean in either order, 59819.533745902016 (`a_rim_whose_rail_crosses_a_rounds_rail_past_its_edges_end_is_crease_trimmed`). A rolling ball on the round's cylinder would take 4.103018e-4 off the round alone (59819.533666335), where the ridge takes 3.307e-4; the ridge is this entry's answer, as for the other inputs.
- Also (row PF3120): the same part with the rim and the round asked where the round's rail only crosses the rim's rail or touches the drill (r 0.9 with the drill at x = 29, r 1 at x = 28.9, r 0.85 at 29, both drill places y 15.6 and 15.3). solidcore: `NoRoom` in both orders (probe at ba1011fe0d; each round alone builds). scx: builds the two single rounds' intersection, Full clean, within 1e-11 of a quadrature truth (`a_rim_whose_rail_crosses_a_rounds_rail_builds_whether_or_not_the_rail_runs_through_the_drill`); before the row scx refused these too (`BandsCross`). The #21345 roof with a cap 4 wide at R3 and R4 likewise (the pin `BandsOverlap`): the mitred body, at its closed form (`roof_cap.rs`).

### `thread-end-beside-crease-faces-cross`

**A shaft cut by right- and left-hand thread grooves, its end plane a hair above the crease where the two hands' flanks cross: solidcore reads the end's section along the crease and builds a body whose faces cross; scx refuses it (`ThinnerThanResolution`).**

- Input: the M10 both-hands grooves of `crates/scx-make/tests/thread_both_hands.rs`. Each groove is the trapezoid from the root radius 4.1881 out to 5.075, with flanks at 30 degrees, screwed 9 turns from z = -1.5 at pitch 1.5, one hand about +z and the other about -z. The two are united, then subtracted from (or united with) a cylinder of radius 5 and height 9 whose foot is at z = 1.3e-6, 1.37e-6 or 1.4e-6 (SolidCraft's case, nudged).
- Truth: the two hands' flanks cross along a planar spiral in z = 0. The end plane at the foot crosses only one flank there, `foot / sin 30` from the crease (2.74e-6 at 1.37e-6), so the strip of flank between the crease and the end's section is thinner than the resolution (1e-5) at every point. The 12-10 sub-resolution ruling (a) calls such a region absent. The cut removes the closed form 165.382337859 (module docs of the test). By construction.
- solidcore (ba1011fe0d, probe, sweep tolerance 1.5e-4): builds every foot from 1.2e-6 to 1.5e-6 (subtract 76 faces, 541.4774; union 123 faces, 829.0621). It reads the end's section along the fitted crease. Its body cannot be saved (`Body::to_record`: an edge curve with no B-spline form has no exact record). So it was checked through scx's build with the same along reading (a probe). At 1.37e-6 and 1.4e-6 that body fails the Full check in both ops: two `FacesCross` of the end face and a flank, depth lower bounds 1.0002e-5 to 1.0111e-5 against an allowance of 1e-5.
- scx: refuses feet 1.3e-6, 1.37e-6 and 1.4e-6 `ThinnerThanResolution` in both ops (PF2954; Brett 12-11). Between PF2911 and PF2954 it built the strip at 1.37e-6 and 1.4e-6 (66 / 92 faces, the Full check undecided on it) and refused 1.3e-6 `BesideCut`. At 1.2e-6 it builds as solidcore does; at 1.5e-6 it refuses `NonManifold` (PF2929 owns building the band). Test: `crates/scx-make/tests/thread_both_hands.rs`, `both_hands_refuse_a_section_proved_off_the_crease_it_follows`.
- Evidence: research 88, "PF2895 as built", "PF2911 slice 2 as built" and "PF2954 as built".
- Seen: current pin.

### `seam-split-blend-face`

**A blend whose chain crosses a closed support's seam is split into two faces there, though its surface runs on smoothly across it.**

- Input: SolidCraft's `hell_with_a_chamfer` (Chamfer4), reduced in `crates/scx-blend/tests/hell_chamfer.rs`. A disc of radius 24.2 is joined to a bar by arcs of radius 21, and an elliptic hole is cut through along y; the hole's wall is one face whose seam lies at the ellipse's major-axis end (x = -3.2). The hole's `-y` rim is three edges: one on the arc's wall, and two on the disc's cylinder, split at the wall's seam vertex. The three are chamfered 5. Also `crates/scx-blend/tests/open_shaft_flat.rs`: a round or chamfer of a shaft's flat edge running on across the cylinder's seam vertex.
- Truth: a seam is where a closed surface's parameter wraps, not an edge of the shape: the wall is one smooth surface on both sides of it, and so is the cylinder. The two chamfer pieces on the cylinder have the same two supports and meet with the same section (the joined spine turns by 0 there), so together they are one smooth surface, and one face is the answer. The volume does not depend on the split. A blend that closes on itself still keeps a seam, so a closed ring keeps its split there; where the supports change (the arc's wall against the cylinder) the faces stay apart.
- solidcore: three faces. Its `split_fillet_geom` (`fillet_solver/p1.rs`) splits the fillet geometry wherever a rail crosses an edge of its support, a seam edge included, so the two pieces on the cylinder are two faces meeting at the seam (SolidCraft's edge 81; the pin's `#[F2:side:c1]#1` and `#2`). Volume 107842.48538220274. On `open_shaft_flat` it makes 6 faces, 11 edges and 7 vertices.
- scx: two faces, the pin's volume to 1e-9 (row PF2703, `geom/groups.rs` `paths`, `trace/joined_run.rs`): the members of a group join across a Join on a support's seam too, a NURBS support whose seam the joined run crosses is unrolled there (as for a single link, research 80 `BL45f`) and the run is then the pin's sampled one (`Owed::TraceAtSeam`), and a group that closes on itself is cut at its seam Joins. A procedural support (a revolved spindle's) has no unrolled copy to trace across, so there the pin's split stands (`slot_in_revolved_body.rs`). `open_shaft_flat` becomes 5 faces, 9 edges and 6 vertices at the pin's volumes; tracing on as one face costs more there (SD310).
- Evidence: `hell_chamfer.rs` `a_chamfer_round_a_rim_split_at_the_walls_seam_is_one_face_across_the_seam`; `open_shaft_flat.rs` (every build); research 88, "chamfer-beyond-pin slice 2 as built". Beyond the pin by the SolidCraft owner's ruling (12-10); SolidCraft's pin-encoding test becomes a Test change.
- Seen: current pin.

### `form-box-shell-loop-gap`

**A closed form box shelled a thin wall in, far under its least radius of curvature: solidcore refuses it at the gap closer (`LoopGapUncertified`); scx builds the shell (row `PF5794`).**

- Input: SolidCraft's form box (scx-offset `tests/data/form_box.scx.txt`: a 40 mm box cage evaluated to six bicubic patches, 12 creased edges, star-point corners), shelled 0.125 in with no face open; the pin reads scx's STEP of the same body.
- Truth: the least inward radius of curvature is 1.598375, at the star-point corners (the pin's own `WallFolds.largest`, and scx's fold room), so every face's offset by 0.125 is regular and the shell is a solid: the body less its inner offset, two shells.
- Pin (a04dce878a, probe of `solidcore_ops::offset::shell`): `OffsetRefused { face: Some(0), why: LoopGapUncertified }` in 0.35 s (`offset_executive/step_gaps.rs::close_loop_gap`); the same at 0.25, 0.5 and 1; `WallFolds` (largest 1.598375) from 2. SolidCraft's adapter offers 0.125 as the hint after the 0.5 refusal.
- scx (PF5743, PF5792): builds 12 faces, V 457.444980, Solid with no fault in a Full check, under `Proofs::Sample` (and Prove); 0.25 and 0.5 are refused `Join { Crease }` at the first crease met on the implicit offsets, as the pin refuses the loop's gap first.
- Evidence: scx-offset `form_box_shell::an_eighth_in_builds`, `form_box_shell::a_quarter_and_a_half_in_are_refused_at_the_crease_before_any_fit`, `form_box_shell::two_in_is_refused_at_the_pins_fold_room`.
- Seen: pin a04dce878a.

### `wall-fold-largest-overstated`

**Differs on purpose (row `PF3342`, coordinator ruling 12-12): the pin names the fold's wall as "the largest wall that works"; no wall under it builds on the pin's own run, so scx names it an upper bound.**

- Input: SolidCraft's folding form wall (scx's `folding_form_wall`, a closed body whose face 0 is a 19 x 19 bicubic wall), shelled inward with no face open, walls 12 down to 0.5.
- Truth: a wall at or past 7.1844 folds face 0's offset (the least radius of curvature on the inward side, 7.18439830925018, near each star-point corner). Under it the offset is regular and the shell's volume is Steiner's cubic `A t - M t^2 + (4 pi / 3) t^3` (A 3679.0430, M 215.0813): 7 mm is 16651.0710 (row PF5741).
- solidcore (ba1011fe0d): `WallFolds.largest` is documented as the largest wall that works, and 7.3 reports 7.18439830925018; every wall tried from 7.184 down to 0.5 was refused (not supported yet: an offset surface's normal is its base's only where it does not fold). At bbb1e5b47b it builds 0.25 to 6 on the cubic and refuses 6.825178 and 7 (`form-wall-spline-cusp`).
- scx: `OffsetError::WallTooThin.room` is "the wall at or past which the offset folds or collapses, an upper bound on any wall that builds" (a fold's is the pin's search, sampled `Owed::FoldWall`); here it equals the pin's largest. Since PF5741 every wall under it tried (0.25 to 7) builds on the cubic.
- Evidence: scx-offset `folding_form_wall.rs`.
- Seen: pin ba1011fe0d.

### `form-wall-spline-cusp`

**solidcore refuses (row `PF5741`): a wall under the fold's room of SolidCraft's refit form box is refused as an invalid result.**

- Input: SolidCraft's folding form wall (scx's `folding_form_wall`, the refit 40 mm form box: six bicubic faces, tangent across every edge to 0.11 degrees), shelled inward with no face open at 6.825178 and 7 mm.
- Truth: both walls are under the least inward radius of curvature, 7.184398, so the offset is regular; the volumes are Steiner's cubic (`wall-fold-largest-overstated`), 16422.7521 and 16651.0710. The cubic fits the pin's own builds at 0.25 to 6 within 7e-4.
- solidcore (bbb1e5b47b, the body read from scx's STEP): "the body is not a closed solid facing out: its validity check fails" (`NotSolidBecause(Invalid)`) at both, after 39 and 43 s; the peer reads it as a B-spline cusp of its own fit.
- scx: builds both, Full clean, 16422.75215 and 16651.07097 (Sample and Prove).
- Evidence: scx-offset `folding_form_wall::ninety_five_hundredths_of_the_room_builds`.
- Seen: pin bbb1e5b47b.

### `repeated-pick-refused`

**Differs on purpose (row `PF3201`, docs/07 section 12 rule 5, PF3132): a face listed twice in a fillet removal is refused by the pin's fillet removal; scx takes it as one pick.**

- Input: the pin's `fillet_removal_check.rs` `incomplete_and_repeated_selections_leave_the_rounded_block_intact`, step `repeated`: a 20 x 12 x 8 block, its uprights rounded r3 and its top rim r1, the eight rim rounds asked with the first listed again.
- Truth: the same eight rounds asked once each, the block with its four upright rounds, `8 (204 + 9 pi)`, area `728 + 66 pi` (the same replay's `removes_the_eight_top_rim_rounds_and_keeps_all_four_upright_rounds`).
- solidcore (ba1011fe0d): its fillet removal refuses the repeated selection and leaves the block intact, as its test asserts. Its delete-face route (SolidCraft's `kernel-solidcore` `delete_face.rs`, `a_pick_that_heals_on_its_own_grows_nothing`) takes `[r1, r0, r1]` as two picks.
- scx: `delete_faces` (and `remove_round_junction`, `remove_crossing_pair`) take a face listed twice as one pick and build the truth (`t_defeature_replay`, `match-truth`); `DeleteRefusal::RepeatedFace` is gone.
- Evidence: research 88, "delete-heal-1 slice 1 as built".
- Seen: pin ba1011fe0d.

### `equal-crossing-rounds-built-a-and-b`

**Two equal rounds whose bands cross on the face they share build their `A ∩ B`; the pin refuses them.** These are two equal convex rounds on the two parallel edges of one plane face, wider together than the face, their bands overlapping along both edges' whole length. No body exists with one round built after the other: the second ball is as large as the first's cylinder, so it fits neither on the strip left nor inside the cylinder. solidcore refuses the joint ask `TooLarge` (`BandsOverlap`) and names the size that fits. Rule B (row `PF3326`, approved by the owner 12-13) builds the two single rounds' `A ∩ B` instead: each edge rounded alone, the bodies intersected. That is the body less the union of the two corner sections.
- Input and truth: the 80 x 15 x 20 box, its two end verticals at 7.51 (corpus `4782-fillet-two-end-verticals-past-a-full-round#3`). The case expected a refusal naming 7.5; the closed form of `A ∩ B` is 23515.857399105. The 30 x 2 x 10 wall, both top edges at 1.5 and 1.8 (the pin's `a_round_larger_than_its_faces_is_refused_with_the_size_that_fits`, `pt-bd0da9f55677d1b6`, `pt-390d2b9d8eb655cf`): 571.876557235 and 561.216717781. The 50 x 50 x 20 block's floor and top front edges at 10.5 to 25: scx Boolean `A ∩ B` to 1e-6.
- solidcore: `TooLarge` at 7.5, 1.0 and 10 respectively (at 21 and 25 on the block, `BlendFailed` 1001).
- scx: `A ∩ B`, Full-clean; t_fillets `TRUTHS` and t_rig `RETRUTHED` hold these volumes in place of the case's expected refusal. Equal bands that cross over only part of their length (the #871 part's window edge beside the top's side) build together, as before.
- Evidence: research 88, "PF3326 as built"; scx-blend `short_edge_mitre.rs`. Current pin.
- Extended 12-14 (owner's rulings; research 88, "PF3326 / PF3953 rule B land as built"):
  - Every equal pair on the two parallel edges of one plane face, past half its width, builds `A ∩ B`: a crease along the face's middle (a pointed arch on a bar's end). This includes #199's 14 x 6 x 10 bar's four uprights past 3, #1073's post, WR-542's 10-wide end at 6, the 80 x 15 x 20 box's end at 10, the 30 x 2 x 10 wall and the 40 x 4 x 20 rib's top edges. SolidCraft's fit-report tests that expected `TooLarge` naming the half width now expect the closed form `l (w h − U)`, where `U` is the union of the two corner sections (scx-blend `tests/x`, `crossing_corners`).
  - Equal chord chamfers do the same (row `PF3953`): a sharp ridge where the two chamfer planes meet. The section loses `d² − (2d − w)² / 4`. Examples: the wall at 1.5 gives 540 (`pt-f38950df50bcefe4`, the pin's `a_chamfer_too_large_is_refused_with_the_distance_that_builds`), and the rib at 3 gives 2880. The pin refuses both, `TooLarge` naming the half width.
  - Equal G2 rounds do the same (row `PF5202`, 12-17, the coordinator's reading of rule B for every section): the free 20 x 20 x 20 block's two uprights at `(20, 0)` and `(20, 20)`, `Fullness::EqualArea`, past 10 build `A ∩ B` (10.5: 7053.607765, less than the circles' 7053.685293, the G2 lens past the middle being thinner); main refused them `TooLarge` naming 10, as the pin does (`BandsOverlap`, 10.000000000000114). Each single G2 round takes the circle's area exactly. Under Prove, between 10 and about 10.1 the intersection of the two nets is refused `ThinWall` or slow (their sliver lies below the resolution); under Sample it builds (scx-blend `tests/full_round_past.rs`).
  - Only where the two bands' other faces face apart (parallel): where they meet at an angle, one corner round tangent to both is what is meant. The 1e-4 flat across a block's corner, both its edges at 1, keeps main's `Interacts` refusal; building that corner round is row `PF3962`.
  - Unequal rounds where the smaller has no room beside the larger (the coordinator's 12-14 reading of rule B; research 88, "rule B fix round as built"): the smaller ball, resting on its own other face, must reach the larger round's cylinder from inside, which between parallel faces `H` apart means `2r < H`. Where it can, the larger goes first and the smaller rounds what it leaves (row `PF3281`, the pin's one-after-the-other body). Where it cannot, no one-after-the-other body exists and the pair builds `A ∩ B`. On the wall, 1.5 with 1.2 gives 576.565479046 and 1.5 with 1.5001 gives 571.874853866 (scx-blend `tests/x`, `crossing_corners_unequal`). Main refused both `BandsCross`. The volume jumps at `2r = H` (r = 1 on the wall: 557.39 just below, 579.20 at and past it), a known limit of rule B.

### `setback-corner-sharp-edges-refused`

**solidcore refuses three rounds meeting at a vertex with a sharp edge between each two (a saddle: three concave rounds, three convex edges left sharp); scx builds a G1 setback corner in which each sharp edge fades out to a point.**

- Input: SolidCraft's three_square (boxes [0,25]x[0,25]x[0,20], [25,50]x[0,25]x[0,40] and [25,50]x[25,50]x[0,20] united, 50000), the three concave edges at the saddle vertex (25, 25, 20) rounded at r = 1, 2 or 3, the convex edges between them not selected.
- Truth: the corner has no closed form; a user rounding three edges at a vertex expects a smooth corner with no crease (Brett D61, 12-17, option (a)). The rounds' straight part is (1 - pi/4) r^2 (70 - 4.5 r) off the 50000, and the corner term scales as r^3 (every point of the construction is the vertex plus r times a fixed vector), which the three radii confirm.
- solidcore (pin 0c0da31e54): refuses `CornerUnsupported`; its setback corner (`classify_setback`) takes only vertices whose every edge is blended.
- scx: builds 24 faces, V 50014.798043 / 50058.295834 / 50129.148860 (corner 0.741623 r^3), Full clean. Each round stops at its setback max(1.5 r, least + r/4) = 1.5 r; each sharp edge ends at its point C*, 1.5 r from the vertex, and the spring across it is two quadratic halves tangent to the edge at C*, so the fill is G1 to every face (sampled) and has a flat corner at each C*, which the check accepts there only (a sharp edge fading out into the face).
- Row: PF5177 (scx builds it; the exact rolling-ball closing is the option in PF5190).
- Also: blend-track `3295-fillet-three-concave-edges-of-a-tripod-corner-r2` and `...-three-convex-...` (the same vertex), pin refused, scx 256101.216201 / 255898.783799.
- Evidence: scx-blend `setback_saddle::three_concave_rounds_meet_in_a_smooth_setback_corner`; scx-check `surface_health::a_flat_corner_off_a_fading_sharp_edge_is_still_flagged`; research 88, "PF5177 as built (12-17)"; coord picture PF5177/setback-options.
- Seen: pin 0c0da31e54.

### `widest-wedge-bound-out-of-pieces`

**A chamfer of two distances on a rim whose wedge opens far enough to fold the smaller setback is measured past the fold by a bound on the rim's widest wedge (the pin's `unfolded_wedge`). On a leaning hole's rim the pin's bound stops at its piece cap, 6.4e-5 rad past the true widest wedge; scx's meets its gap, so the two measure the chamfer at slightly different wedges.**

- Input: SolidCraft's `chamfer_two_distance_saved` design (row `PF5512`): a 40 x 40 x 10 plate, a hole of radius 5 leaning 30 degrees, its top rim (one closed edge, the wedge from 60 to 120 degrees) chamfered 1 on the top and 0.8 on the hole's wall.
- Truth: the widest wedge is 120 degrees exactly (2.0943951 rad: the plane z = 0 against the cylinder leaning 30 degrees). With the setbacks 1 and 0.8 measured at 60 degrees the setback on the wall reaches 0 at 120 degrees, so the chamfer is measured at the least wedge whose setbacks keep 1000 edge tolerances (1e-2) there: 1.0637855 rad from the true widest wedge.
- solidcore (6ead6f50ca and 0c0da31e54, release probe of `chamfer_sides_facing`): `widest_wedge_bound` returns 2.0944586 rad after 4097 pieces (its `MAX_WEDGE_PIECES` cap; the same at gaps 5.6e-6, 1e-7 and 1e-9), so the chamfer is measured at about 1.06385 rad: volume 15087.725625480 (5.374692402 removed). Equal chamfers agree with scx to 6e-7.
- scx: `scx_blend::wedge::widest_wedge` meets its gap (2.0944015 rad, 6.4e-6 past the truth: the gap on the cosine over sin 120 degrees), measured at 1.0637920 rad: volume 15087.726497755 (5.373820128 removed), as SolidCraft 0.67.0 saved it (15087.72649724808: 5.07e-7 mm^3, 3.36e-11 relative, apart).
- Neither holds the asked setbacks along the rim: it is one closed edge, so neither kernel holds them at every station (`equal-chamfer-distance-held-at-one-station`, row `PF1992`). The SolidCraft test `a_two_distance_rim_chamfer_saved_by_0_67_0_says_it_came_out_differently` expects the fresh build to differ from 0.67.0's by more than 1e-4 because "held at every station"; on the pin it differs only by this bound (8.7e-4), on scx by 3.5e-7. A test expectation for SolidCraft, not an scx change.
- Row: `PF5512`. Evidence: scx-blend `tests/two_distance_rim.rs`.

### `union-splits-wall-on-seam-past-footprint-corner`

**A cylinder united with an equal cylinder leaning out of it: solidcore keeps the first cylinder's wall as two faces, split along its seam from the corner of the other's footprint to the end disc; scx keeps one face, at the same volume.**

- Input: row `PF5740` (case-lab `two_cylinders`, `rb` 1, lean 30, no blend): cylinder `a` of radius 1 along x from -3 to 3 (its seam the line y = 1, z = 0), united with cylinder `b` of radius 1 from the origin along (cos 30, 0, sin 30), length 4. `b`'s footprint on `a`'s wall lies between the two half ellipses the walls meet in (in the planes z = x tan 15 and z = -x tan 75), cut off by the end disc's rim at x = 3; its corners are (0, 1, 0) and (0, -1, 0), where the walls touch.
- Truth: the footprint touches `a`'s seam at the one point (0, 1, 0), so the wall left is one connected piece of one cylinder: across the seam the strip beyond that corner (y = 1, x from 0 to 3) joins the rest. The union's volume is `a`'s and `b`'s less their common part, integrated in closed form along `b`'s rulings: 26.183745714900 (`lean_cylinders_joint.rs` `lean_union_truth`).
- solidcore (bbb1e5b47b, every upstream fix on, the case lab's pin runner): 6 faces, 12 edges, 8 vertices, `check(All)` valid, volume 26.183745714900184: `a`'s wall is two faces with an edge along its seam from (0, 1, 0) to the end disc, the same cylinder on both sides.
- scx: 5 faces, 10 edges, 7 vertices (each cylinder's wall, `a`'s end discs, `b`'s end disc), the same volume to 1e-12, Full clean.
- Evidence: scx-blend `tests/lean_cylinders_joint.rs` `the_lean_union_at_equal_radii_keeps_a_s_wall_one_face`; coord sweep note `case-lab-pin-1.md` (`bodies_differ`).
- Seen: pin bbb1e5b47b.

### `union-splits-foot-arcs-mid-face`

**A box standing out of the top of a ball, united with it: solidcore puts a vertex in the middle of two of the four arcs the box's sides meet the sphere in, where nothing meets them; scx splits the foot only where the sphere's seam crosses it.**

- Input: row `PF5740` (case-lab `sphere_box_fillet`, `face_mid`, no blend): a sphere of radius 10 about the origin (poles on z, seam the meridian through +x) united with a 6 x 4 box square to x, from inside the sphere to z = 13.
- Truth: each side of the box meets the sphere in one arc of one circle, between the same two faces from corner to corner; the only other vertex on the foot is where the sphere's seam meets it, in the middle of the +x side's arc. So 6 faces, 14 edges with a curve (4 top, 4 upright, 5 on the foot, the seam down to the south pole) and 10 vertices (4 top corners, 4 foot corners, the seam's crossing, the pole). The volume is the sphere's and the box's columns above it, a single integral (`sphere_box_seam_corner.rs` `union_truth`): 4266.0756815949.
- solidcore (bbb1e5b47b, every upstream fix on): 6 faces, 16 edges, 12 vertices, `check(All)` valid, the volume to 2e-12: the arcs of the +y and -x sides are each split at their middle, (0, 2, 9.798) and (-3, 0, 9.539), each piece between the same two faces as the other.
- scx: 6 faces, 14 edges with a curve and the south pole's collapsed edge, 10 vertices, the same volume, Full clean.
- Evidence: scx-blend `tests/sphere_box_seam_corner.rs` `a_box_through_a_sphere_s_top_unites_with_its_foot_split_only_by_the_seam`; coord sweep note `case-lab-pin-1.md` (`bodies_differ`).
- Seen: pin bbb1e5b47b.

### `offset-face-continued-ruled-past-unmoved-neighbour`

**A face moved in by an offset that no longer reaches a neighbour that stays: solidcore continues the moved face Ruled, along its end tangents, to meet the neighbour (`extended_by_margin`, `Continuity::Ruled`); scx continues the face's own surface (Natural), so the offset of the same curve goes on to the neighbour. Both are tangent-continuous one-face continuations; they differ past the face's old ends only.**
- Input (row `PF5834`, the pin's #34216 test, plain values): the region `(2,0)` - parabola arc with control point `(4,2)` - `(2,4)`, lines through `(1,4)` and `(1,0)` back, revolved a whole turn about `y` (volume `24.8 pi`); the arc's wall offset by -0.25 (in), the planes `y = 0`, `y = 4` and the core cylinder staying.
- Truth (independent closed form, Simpson to 1e-8): the offset meridian `X = x + d/s`, `Y = 4t + d(2t-1)/s`, `s = sqrt(1 + (2t-1)^2)` of the arc `x = 2 + 4t(1-t)`; continued as itself (the same parabola's offset, `t` from -0.046097 to 1.046097) the solid is 59.769971152; continued along the tangents at `t = 0` and `t = 1` (two cone frusta) it is 59.780173127. Moved out by 0.25 the offset is trimmed inside the arc and both give 97.737589613.
- solidcore (pin 6b3886e7c2, every upstream fix on, probe of `solidcore_ops::offset_faces`): in 59.780173447 (4 faces, valid), the Ruled value; out 97.737589012. Before #34216 it refused the move in as moving no face (its `on_target` drops the face onto the target's natural domain only).
- scx (main 5e88e4469e): in 59.769960866, 4 faces, Full clean, the Natural value to 1.03e-5 (the fitted meridian's continuation); out to 6e-7 of the closed form. scx never refused it: the moved faces are known by construction.
- Why scx's is kept: it is the standing rule for every offset face (`scx-offset` `margin.rs`, "Where offsets part": only a neighbour offset too parts from the face, and only there is the continuation Ruled as the pin's, row PF2409, ruled 12-10/12-11); a face moved up to a neighbour that stays keeps its own shape, as if the curve had been drawn longer and trimmed. The difference is 1.7e-4 of the volume, a foot 0.0082 apart on the plane.
- Evidence: scx-offset `tests/moved_face_extend.rs` `a_revolved_arcs_wall_moved_either_way_meets_the_planes_at_its_ends`; pin probe of `solidcore_ops::offset_faces` on the same plain values.
- Seen: pin 6b3886e7c2.

## Suspected

solidcore looks wrong here, but there is no independent truth yet, or the claim comes from reading code.

### `parameter-line-knot-meeting-sliver`

**The exact restriction of a spline surface to a straight parameter line through a meeting of a knot of each direction is cut twice, a few ulps apart, where the knots carry rounding, leaving a sliver piece whose poles are noise.** `parameter_line::extract` (solidcore-nurbs) computes each crossing's parameter `(knot - a) / d` by direction and cuts at every distinct value. A line that passes through the point where a `u` knot meets a `v` knot gets two values when either knot is a few ulps off its even value, as an offset's net divides its box (scx's net of the thickened hill in `scx-offset` `thicken_off_iso`: `v` knot 0.37500000000000017, the diagonal `u = 1 - t, v = 1/4 + t/2` crossing `u = 0.75` at t = 0.25 and that knot at 0.25000000000000033).
- The truth: on a polynomial net the restriction is smooth across the meeting (one break there, of the patch's continuity); a piece 3.3e-16 long has no geometry, and its Bézier controls, formed over an interval of a few ulps, are noise.
- solidcore (45f4a1dfd5): the same code (cuts at every distinct parameter; only two crossings of one direction rounding together are refused). Not run on such a line: the pin's thicken fits the rim's image (its net along the line is an approximated curve of 80 knots, no sliver) and does not reach `extract` here. Read from the code.
- scx: crossings of the two directions within their rounding (`CROSSING_ULPS`) are one cut (PF4845). Before, the thickened diagonal hill's rim image and its ruled wall carried the sliver and failed the Full check (`CurveShape` InnerPoles, `SurfaceFlaw` Crease at knot 0.25).

Evidence: research 88, "PF4845 as built". Current pin, by reading.

### `self-crossing-outline-extruded`

**An outline whose cubic crosses its own closing line is extruded as drawn: its lobe is counted negative.** SolidCraft sc-911 [83] (`io svg::tests::imported_cubic_outlines_extrude_to_valid_solids`, path h): its second cubic `C 900 1450, 1100 1600, 1000 1499.99` leaves (1000, 1500) and crosses the closing line `L200 1500` twice, at x 999.979 and x 977.768 (SVG px), so the outline crosses itself in a lobe about 22 px (5.9 mm) wide. Moving the end to 1500.01 or 1500 still crosses at x 977.8.
- The truth: a loop crossing itself bounds no one region; a solid from it is the region it winds round once (lobe included as material, or refused as no profile), never the signed integral.
- solidcore (1d20f9686b, through SolidCraft's test): builds it with no touch check; the test's expected volume is the signed integral, the lobe negative. Read from the test and the reader (`check_regions` has no crossing check); the pin's solid was not checked for validity.
- scx: refuses it (`Region::drawn`, "segment 1 touches segment 2"). The test's outline is listed for SolidCraft as a test-expectation item.
- Row: PF4670 (tier X).

Evidence: research 88, "PF4662 slice 1 as built". Current pin, through SolidCraft's test.

### `cci-trim-wrong-interval`

**After its coincidence check, the curve intersector trims its first curve's interval to the second curve's parameters where a coincident range ends the second curve's interval.** In `global_curve_intersect_body` (curve p8.rs, the interval trim after `global_coincidence_checker`), the fourth case, a range ending at the second interval's max, sets `ivl1` to `(ivl2.min, range.min)` (the port keeps upstream's `sIvl1`) where the other three cases trim the interval of their own curve. The truth: the range removes its stretch from the second curve's interval, which is the reading of the other three cases and the case's own comment. The general solve then runs over a first interval in the wrong curve's parameters: meetings outside it are missed, or it is empty. Not run; read from the code.
- scx: the Sample arm of `Curve::meetings_under` (row PF4563 slice 2, `meetings::seeded::trimmed`) trims the second interval.

Evidence: research 88, "PF4563 slice 2 as built". Current pin, by reading.

### `drafted-spline-wall-ruled-past-its-fold`

**A cubic drafted inward past its least radius of curvature gets a ruled wall to its trimmed top, not the drafted wall cut at its ridge.** The G1 L-step profile (lines from (-10,-8) to (5,-8), a cubic (5,-8), (7,-8), (5+30/sqrt 241, 8-8/sqrt 241), (5,8) tangent to both lines, then (5,8) to (-10,12) to (-10,-8)), drafted 0.05 rad inward over 12 under the tangent corner rule (PF2046, ledger-blend-70's probe). The cubic's least radius of curvature is 0.3826 at t = 0.006 (and 0.401 at its end): its drafted wall folds from height 0.3826 / tan 0.05 = 7.65.
- The truth: the section at height h is the region eroded by h tan 0.05; past 7.65 a swallowtail of the cubic's offset is cut off, and the wall is the drafted wall trimmed at the ridge where it meets itself (then the line's plane).
- The pin (303f928276): the tangent rule with a cubic takes the offset route: `create_trimmed_offsets` trims the swallowtail from the top offset only, and each profile curve is ruled to its trimmed top piece. Away from the trim that ruled surface is the drafted wall exactly (a draft wall is ruled along `n(t) tan a + z`); near the trim it runs to the cut top, so it is off the true wall below the top. Not measured; read from the code.
- scx: refuses `Folds` (the drafted wall's fold check), ruled 12-08 (coordinator); the true trimmed solid is PF2050 (tier L).

Evidence: research 88, "ledger-taper-1 slice 2 as built". Current pin, by reading.

### `oblique-g2-corner-weight`

**A curvature-continuous corner where the edges meet at different angles may be slightly off.** In `cov-fillet-g2-oblique-three-edge-corner#3` the edges meet at 105° and 93.8°. The shared weight (every edge given the first one's) was seen only in the recorder's `blend_setback_open` op, whose engine error the case file records. The `blend_ordered` path the difftest runs builds the exact sections, as scx does: since PF911 scx's three runs take off r²(cot(φ/2) − (π−φ)/2) for their own angles (to 5e-9), and its volume, 4731.954354, agrees with solidcore's to 5e-7. That the `blend_ordered` path is sound is inference from that agreement, not a truth of the corner patch, which is open (PF1011). Evidence: `fillets_count.txt`; research 88, "PF911 as built". Current pin.

### `tray-fillet-volume-low`

**Resolved: the case's stated volume was wrong, not solidcore's.** In `1008-fillet-tray-floor-and-three-of-four-corners#3` solidcore gives 145524.7077 and the case stated 145545.2817; both are within the case's 1e-3, which scx meets. The case's derivation shrank the pulled-in outline by `2 pi t`, as for a convex outline with every corner rounded; with one corner sharp it shrinks by `(3 pi / 2 + 2) t`, and the volume is 145524.7077157, solidcore's answer. Fixed in the case at #33651 (pin 5f720d856c). scx is held to the corrected closed form at 1e-9 by scx-offset `sc_repin_c11.rs` `a_tray_rounded_on_its_floor_and_three_corners_holds_the_corrected_volume`. Seen: pin 0c0da31e54 and earlier (the case file).

### `rotating-sweep-silhouette`

**The outline of a body sweeping along a turning path may be wrong.** solidcore takes the silhouette along the path of the box's centre, which is not the direction other points move in. A cube turning about x has its true rim along y = 0 of its top face, which is not an edge. Needed: a run showing the wrong sweep. scx sweeps along translations only. Evidence: research 74 (swept solids), by reading. Earlier pin.

### `seam-angle-peak-missed`

**The largest angle across a seam may be too small.** solidcore looks at a fixed number of stations and a narrow peak can fall between them. Needed: an input where it does. Evidence: research 88, "PT67 seam bound". Earlier pin.

### `spline-foot-lost-on-stacked-runs`

**A closest point on a spline surface with stacked parallel runs may be lost.** One was, at u 0.8395. Needed: a run at the current pin. Evidence: `crates/scx-surface/tests/nurbs_feet.rs`. Earlier pin.

### `spline-fit-short-chord`

**A spline fitted to points very close together may get all its inner parameters at zero.** That happens if the whole chord is no longer than the parameter tolerance. Needed: a run showing the bad fit. Evidence: `crates/scx-nurbs/src/fit/error.rs`, by reading. Earlier pin.

### `extend-sliver-names-parameter`

**A Tangent or Curvature extension refused for a sliver span names a parameter where it should name a distance.** `surface/extend.rs` `Local::mirrored_by` refuses with `not_exact(Some(e - left + step))`, which is the extension parameter reached. The solve passes the error on unchanged, so `ExtendRefused::distance` holds a parameter, not the length across the side that a caller may ask for. Needed: a run where the sliver refusal is reached, for a surface whose parameter speed is not 1. scx's `ExtendCause::Sliver` names the parameter as a parameter. Evidence: research 88, "surface port slice 6 as built", by reading. Current pin.

### `tee-union-volume-high`

**The union of two crossing cylinders of radius 2 and 1.5 is 3.3e-5 too big in volume.** solidcore gives 308.956697417. The size is close to its own tolerances, so it may be a limit and not a fault. Evidence: `crates/scx-testkit/tests/ssi_truth.rs`; research 73. Earlier pin.

### `bands-meet-between-stations`

**The size named for rounds whose bands meet may be too large to build.** `bands_meet_at` (`fit_size.rs`) asks, at 32 stations of one round's edge, for the other round's ball through its foot, searching only up to the trial radius, and a station with no such ball reads clear. Where the bands meet only between stations, every station reads clear, the golden-section step that would find the meeting is never run, and the bisection settles above the true radius. Two hole rims of radius 3 whose axes are 9.5 apart, each rounded 2 on a block's top: the bands touch at 9.5 / 2 - 3 = 1.75 (closed form), and the same search ported to scx names 1.7730. scx reads, at each station, how far the other face lies beyond the other's ball of the trial radius (a value at every station, of the same sign as the pin's), and names the largest radius it found clear: 1.75 to 1e-12, which builds (`crates/scx-blend/tests/bands_cross.rs`, `rounds_whose_bands_meet_name_the_radius_where_they_touch`). Needed: a run of the pin on that body. Evidence: by reading, and research 88, "blend-exec port slice 2 as built". Current pin.

### `signed-pivot-mirror-pairs`

**The least angle to turn one curve about a pivot until it touches another may be taken at a pair that does not touch.** `FindCcNormalEnfo::evaluate_equations` (`curve/curve/p5.rs`) solves `SignedPivotMinimize` with two equations: the points equally far from the axis, and `r_f cos α_f − sign · r_g cos α_g = 0`, `α` each tangent's angle to its radius and `sign` chosen from the tangents' sides, so the second holds wherever `|cos α_f| = |cos α_g|`. Turning one curve onto the other keeps the angle between tangent and radius, so a touching pair (a stationary pair of the angle turned, on the pairs equally far from the axis) needs `α_f = α_g` modulo a half turn; the pin's equation also holds at mirrored angles, `α_f = −α_g`, where the curves cross when turned together. Two segments mirrored in `y = x` about a pivot at the origin (one from (1, 0) at 30° to its radius, the other from (0, 1) at −30°): the pin's equations hold all along the pairs equally far from the axis, where the angle turned, 90° − 2φ, is stationary nowhere (closed form). scx solves `σ_f κ_g − σ_g κ_f = 0` (`σ`, `κ` the sine and cosine parts of the tangent against the radius), which has no answer there (`crates/scx-curve/tests/pair_zeros_truth.rs`, `mirrored_tangents_are_not_turned_onto_each_other`). Needed: a run of the pin's `global_curve_solve` with `SignedPivotMinimize` on that pair, to see whether its minimum takes such a pair. Evidence: by reading, and research 88, "curve port slice 16 as built". Current pin.

### `signed-angle-candidates-only`

**The least bearing from one curve to another is taken over the tangencies and break ends only, so it is too large where the curves cross in view.** `solve_min_signed_angle` (`curve/curve/p9.rs`, `global_curve_solve` with `SignedAngleMinimize`) takes the least signed angle from a direction to the line from a point of one curve to a point of the other, seen along a view, over two kinds of candidate: the projected tangencies, and at each break of either curve the least directed angle to the other. Those are the stationary pairs and the edges of the pairs, so the least is among them only where the angle is smooth over all the pairs. Where the curves cross in view the line from one to the other near the crossing takes every direction, and where it passes `±π` the angle jumps; there the least is near `−π` and the pin gives a larger stationary value. Two segments crossing in view (the x axis from 0 to 4, and a segment over x = 1 from y = −1 to 1): past the crossing the line back to the other runs just under −x, so the least is within the tolerance of −π (closed form); scx finds it (`crates/scx-curve/tests/pair_least_truth.rs`, `a_crossing_in_view_turns_the_bearing_almost_half_round`), and the pin's candidates are only the break ends and the tangencies, none near −π. No caller passes `SignedAngleMinimize`. Needed: a run of the pin on that pair. Evidence: by reading, and research 88, "curve port slice 18 as built". Current pin.

### `corner-round-past-w-fails`

**The #15767 corner round fails (status 1001, "Corner Geometry Computation Failure") when its rail on the side ends between 1.5e-3 and 2e-2 past W.** This is the body of `tangent_rollover.rs` `arm_boss_foot_only`: the arm and the 20-tall boss, with the boss's foot rounded 5. The arm's inner corner is then rounded `r4 = 25 - sqrt 205 + d`, with the corpus's fixes, under `Contract::Proved` as in the pin's `a_corner_round_whose_rail_meets_the_top_next_to_w_builds_where_the_rounds_meet`.
- The pin builds at `d` = 1e-4, 3e-4 and 1e-3 (its test checks 1e-3), and again at 5e-2, 0.1 and its own 0.12.
- It fails at 1.5e-3, 2e-3, 3e-3, 1e-2 and 2e-2.
- The closed forms are smooth across that window (the rails on the planes, the volume the input's plus `5 r4^2 (1 - pi/4)`).
- scx builds every `d` from 1e-4 to 1e-2 to those closed forms (`crates/scx-blend/tests/arm_foot_corner.rs`, `a_corner_round_whose_rail_ends_just_past_w_builds`).

Evidence: a run of the pin on that body, research 88, "fillet-corner port slice 5 as built". Current pin.

### `round-refused-on-a-seam`

**A round of the #17224 loop (a sphere of radius 25 less a cylinder of radius 15 along y, its axis 10.1 above the centre) is refused at 6 and 8, naming about 3.72.** The pin refuses with `JoinRailMissesSideEdge`. The number it names is `(297.99 - y^2) / 80` at its largest, less the fit margin: the largest ball that touches the cylinder's seam. The pin treats the seam as a side edge the rails must cross, and past 3.72 they no longer cross it. The seam is not an edge of the solid. At 6 the ball's centres are the closed loop `y^2 = 22.01 - 20.2 z` on the sphere of radius 19 and the cylinder of radius 21, so the round exists. Its volume by Steiner's formula on the set of centres (the round is the body's opening) is 29812.24781. scx builds it at that volume within 1e-8 (`crates/scx-blend/tests/knife_tip_loop.rs`, `a_loop_through_two_knife_tips_rounds_past_the_cylinder_seam`). At 2 the pin builds, 36554.03, and so does scx. Evidence: the pin's #17224 replay, and research 88, "blend-pf slice 1 as built". Current pin.

### `fit-named-below-a-rollover`

**A round too wide for a strip that runs on into a rim names the strip's width as the largest size that builds, where larger rounds roll over onto the rim and build.** The pin's crease trim refuses a ball off its face across a tangent edge (`CreaseAcrossTangentEdge`) and names each blend's largest size with its rails on that face (`note_fit_on_face`), whatever a size past that bound does. A block 3 deep, its back top edge rounded 2 (a flat strip 1 wide running on into the rim), its front top edge rounded 2.4: the pin names a fit just under 1 (its own `tangent_rollover.rs` `a_convex_round_larger_than_the_round_beyond_is_not_rolled_over`), yet it builds 1.1, 1.3 and 1.4 on that block, each rolled inside the rim (its `CONVEX_ROLLOVERS`, closed-form volumes). scx names the strip's bound unless a round just past it rolls over onto the rim (if it does not, no size up to the ask's builds), and otherwise keeps the fold refusal with no size named (`crates/scx-blend/tests/tangent_rollover.rs`, `a_convex_round_larger_than_the_rim_beyond_is_refused_by_name`). Where the bound is the largest (a strip 2 wide before a rim of 1, and wr696's round 9 onto a round 3), both name it. Evidence: the pin's own tests, research 88, "fillet-corner p3 port slice 1 as built". Current pin.

### `overflowed-round-drops-an-asked-edge`

**A 10 x 10 x 3 block with its top-front edge and its front-left upright rounded at 3.5, 4 or 5 loses the upright's round.** Past 3 the top round runs off the front face across the floor, so it takes the whole front face. The pin then reports the upright as removed whole (`Blended::dropped`) and builds the top round alone: 273.770982, 266.084369 and 249.084178, exactly the block less the top round. Classifying points on its r4 body shows the top round's profile at every x. The corner keeps a sharp edge where the left face meets the top round. Below 3 the pin mitres the two rounds (289.607667 at 2, 278.875763 at 2.9), so its volume jumps at 3: the mitred round gives 277.48 there, the top round alone 280.69. The mitre runs on past 3. The two cylinders cross in the plane `x + z = 3`, which meets the floor inside the upright's section, so the upright's round is the wedge between the floor and the mitre. scx builds it at the volume that each round's depth, integrated on its side of the mitre, gives (269.975402, 261.772018, 243.881313; `crates/scx-blend/tests/short_edge_mitre.rs`). The same holds at a larger size (row `PF2689`): a 50 x 50 x 20 block with its bottom front edge and its front upright rounded in one ask, in either edge order. At R19 both mitre the two rounds, 45234.586250, valid and Full-clean. At R20 the pin fails with status 1001 ("Fillet Face Creation Error"); scx refused `CornerSolve` at the corner vertex too until row `PF2782` (the owner's pick-warnings ruling, 12-12: both picks honoured), and now builds the two single rounds' `A ∩ B`, 44758.111294 (the bottom round alone 45707.963268), Full-clean, continuous with R20 less and more 1e-9 and 1e-6; the 10 x 10 x 3 block at 3 likewise, 277.480084. The same refusal, at a 10 mm cube's top corner with one top edge rounded R10 (the face's width) and the other R5 (the pin's `Fillet Face Creation Error`), builds `A ∩ B` there, 763.434976 in either order. From R21 the bottom round takes the whole front face, and the pin drops the upright and builds the bottom round alone: 45268.426463, 44809.669625, 44333.589149, 43841.782852 and 43335.612915 at R21 to R25, the closed form `50000 - 50 (20 r - (F(r) - F(r - 20)))` with `F(u) = (u sqrt(r^2 - u^2) + r^2 asin(u / r)) / 2`. scx mitres the upright on, Full-clean, at 44263.330729, 43751.876941, 43225.339072, 42685.063598 and 42132.204137. Ruled 12-10: the mitre stays and `PF2689` is accepted as recorded. The pin drops an asked edge the same way when the overflowing round is asked on its own beside it, at another size (row `PF2798`, the owner's selection-intent ruling, docs/07 §12): a 20 mm cube with its x edge at the origin rounded R21 (wider than both its faces, so the pin's `overflow_first` builds it first and it takes the floor and the front face whole) and the y and z uprights at that corner asked R5 in the same call. The pin reports both uprights `dropped` (`[false, true, true]`, its `overflow_goes_first_on_a_cube_corner_matches_the_closed_form`) and builds the R21 alone, 6107.529370. scx carries each swallowed upright's round into the result as the intersection of the single rounds: 6053.122712 with both uprights, 6080.326041 with one, 7 and 6 faces, Full-clean, equal to a quadrature of the three regions (`crates/scx-blend/tests/consumed.rs`). With one upright the one-pass crease trim of the two rounds asked together gives the same 6080.326041. A round of the successor edge (where the R21 meets the left face) at R5 instead gives 5950.700789: it takes 156.83 from the R21's body where the two uprights' own rounds take 54.41, so it is not the carry. Since row `PF3045` (the owner's 12-12 ruling on a picked edge another round removes, its reading for review) the carry stands (each edge rounded alone, the results intersected), and a pick whose round then adds nothing (or only what is thinner than the resolution) is named by a `NotHonoured::TakenByRound` warning. On the 20 mm cube with R on a top edge and R2 beside it, R2 adds 0.442 mm3 at R25 (5350.571075, where the pin's drop gives 5351.013290) and nothing from R30.944. `BlendOptions::taken_whole` keeps the pin's drop (`TakenWhole::Drop`) for comparison (research 88, "PF3045 as built"). Evidence: a pin probe on the pin's `blend` (row `PF1151`) and research 88, "blend-pf slice 4 as built". Current pin.

### `low-corner-round-fails`

**The three edges at a top corner of a 10 x 10 x 3 block, rounded at 3.5, 4 or 5, fail with status 1001 ("Fillet Corner Error: Unable to Compute Geometry").** The same holds for 10 x 10 blocks 2, 3 and 4 wide at 10 tall once the radius passes the upright's length. The round exists by the convention the pin itself uses below that size. The corner sphere's centre is at `(r, r, 3 - r)`, below the floor, and the upright's round has no length left, so the body is the two top cylinders and the sphere patch between them, clipped at the floor. scx is no better here: it refuses with `TooLarge`, naming 2.99 (the upright's length less the fit margin), which is not a true limit. Both are row `PF1153` (post-parity). Evidence: a pin probe on the pin's `blend` and research 88, "blend-pf slice 4 as built". Current pin.

### `partial-roll-over-refused-between-built-sizes`

**A concave round that rolls over part of its length onto a rim round is refused at one size between sizes it builds, naming a fit of 0.0368.** The body is the L step (a wall at x = 0 over a strip y in [-5, 0], 10 long). It is cut by the half-space x < 2 + 0.2 z, so the strip's rim runs slanted from 2 to 4. The rim is rounded at 1, then the wall's foot is rounded at r. The pin builds r 1, 1.2, 1.8, 2 and 2.5, all valid. At r 1.5 it returns `TooLarge { RailLeavesFace }`, naming 0.0368. That cannot be the largest ball, since the pin builds the larger sizes around it. The round at 1.5 exists. Its volume by a separate integration is 1652.580390: the body in closed form plus, per z-slice, the area under the envelope of the rolling balls, whose centres are at x = r, y = r on the flat and at distance 1 + r from the rim's slanted axis past it. That integration matches the pin's built sizes to every printed digit (1.2, 1.8, 2, and 2.5->3.5 at 2). Evidence: pin probe (blend-pf2) and research 88, "blend-pf2 slice 3". scx builds r 1.5 at the truth since PF1157 (research 88, "area-blend-roll slice 1 as built"; tests/tangent_rollover.rs `a_round_past_a_slanted_strip_rolls_onto_the_rim_part_way`). An equal chamfer of 1.5 on the same foot (a chord section) is refused the same way, naming the same 0.0368, while the chamfer of 2 builds. scx builds the chamfer at 1.5 sound (research 88, "area-blend-roll4 slice 3"; `a_chamfer_past_a_slanted_strip_rolls_onto_the_rim_part_way`). Current pin.

### `slant-run-out-far-past-vertex-fails`

**A round whose rail ends on its side edge's line 16 mm past the vertex fails (status 1001, "Vertex Computation Failure").** The body is `run_out.rs`'s `slant`: a wall 200 x 20 x 8 with a bar under it whose end face meets the wall along the line from `(40 - 10 k, 0)` to `(40, 10)`; the edge the bar's top makes with the wall is rounded 2, with every upstream fix. The rail on the wall passes the vertex and ends on the end face's line run on, at `x = 40 + 2 k`.
- The pin builds k = -3.1 to 7 to the closed form `100 · 4 (1 - pi/4) + 8 k (5/6 - pi/4)` (88.525104157 at k = 7).
- It fails at k = 8.
- scx builds k = 7, 8 and 9 to that closed form with nothing owed (`crates/scx-blend/tests/run_out.rs`, `a_rail_s_end_past_its_side_edge_s_vertex_is_proved_as_far_as_it_was_traced`).

Evidence: a run of the pin on that body, research 88, "blend-corner-ends slice 17". Current pin.


### `cone-wall-round-curves-fail-check`

**A round along a ruling of a cone, wide enough for its rail to leave the cone over the far side edge, is built at the right volume but fails the pin's own check.** The body is the trapezoid (0, 0) (5, 0) (10, 10) (0, 10), turned TURN rad about y, with its ruling (5, 0, 0)-(10, 10, 0) between the cone and the start cap rounded r. The pin (its `blend`, every upstream fix) returns Ok for TURN 0.2 r 1.2, 1.5, 2; 0.3 r 1.5, 2; 0.4 r 1.8, 2, 2.5; 0.6 r 2, 3. Its `check(All)` finds four failures on each: B-spline curves with coincident inner control points (test 15) and a 2D curve with a near-cusp (test 13). The volumes match a separate integration within its 1e-4 resolution (0.2 r 1.5: 50.877664 against 50.87780; 0.4 r 2: 100.739469 against 100.74050). That integration is the body less the corner under the envelope of the balls whose centres run where the offset plane meets the offset cone, continued past both faces. Where the rail stays on the cone (0.2 r 1, 0.4 r 1.5), the pin's body is valid at the same truth. At 0.4 r 3 and 4, where the centres fold back on the edge itself, the pin collapses to 4 faces and fails the check too; scx refuses those `ConeWall` `Folds`. scx builds them by the stitched cone-wall region (`scx_blend::cone_wall`, row `PF1174`, ruling (a)), passing `scx_check` within 3e-9 of a smooth quadrature (research 88, "fillet corner p7 port slice 1"): 0.2 r 1.5, 0.4 r 1.8, and 0.1 r 1, where the pin refuses. 0.2 r 1.2 and 0.3 r 1.5 still refuse in the Boolean (`PF1217`), as do 0.2 r 2, 0.3 r 2, 0.4 r 2 and 0.6 r 2 (`PF1229`). 0.4 r 2.5 stays refused (`Folds`): its centres fold back within the end face's height, so slices there have no ball. Chamfers on the same ruling (row PF1290) do the same: the pin builds the equal chamfers 0.5 to 2 at TURN 0.2, 0.3, 0.4 and 0.6, and its check fails 0.2 d 0.5, 1.5 and 2, 0.3 d 1, 1.5 and 2, 0.4 d 0.5 and 2, and 0.6 d 1 and 2; at 0.4 d 2.5 and 3 it collapses to 4 or 5 faces and fails it too. scx builds the chamfers by the same cone-wall region, valid, within 1e-9 of the pin's volumes, and refuses 2.5 and 3 `ConeWall` `Folds` (`crates/scx-blend/tests/cone_wall.rs`, research 88 "blend-trim2 port slice 1"). Evidence: a pin probe on the pin's `blend` and research 88. Current pin.

- The same near-cusp where the rail stays on the cone (row PF2559): `cone_wall.rs`'s `arc_wedge` (the trapezoid (0, 0) (5, 0) (7.5, 5) turned 0.4 rad, its slanted side run on by a tangent arc of radius 3), the ruling alone rounded r 1.3. The pin (ba1011fe0d) builds 96.711670316587, and its `check(All)` fails once: a 2D B-spline curve, test 13, offset 1.126e-4 against 1.171e-4. At r 1.1 and 1.2 its bodies pass. scx builds all three at the pin's volumes within 1.4e-12 relative, clean under `Scope::Full` (`cone_wall::the_round_of_a_cone_wall_ruling_alone_ends_on_the_tangent_torus_at_the_pin_s_volume`; research 88, "blend-ribtrace-1 slice 1"). No independent truth of that volume yet.

### `meridian-crossing-turned-into-a-folded-surface`

**An edge turned about an axis whose meridian image crosses itself is swept into a surface that passes through itself.** The meridian image is the curve's (distance from the axis, height along it). Before revolving a curve, the pin's `RotationalSweepGeometry::edge_sweep_higher` only checks (`check_curve_sweep`) that the curve does not cross the axis inside its interval. If two points of the curve share a distance and a height, they sweep the same circle, so the swept face meets itself along that circle. If the image only turns back (its distance and height turning together), the face folds there. The pin builds `create_rot_srf`'s surface either way. scx turns such an edge only when its image is certified one-to-one and regular (`scx_make::sweep_selected`, `meridian::one_to_one`). Otherwise it refuses with `TurnedEdge`. Needed: a run of the pin on such an edge, with the result's self-intersection or validity check. Evidence: research 88, "brepmake5 port slice 1", by reading. Current pin.

### `leaning-two-end-face-round-invalid`

**A round that ends on two end faces, a plane and a cylinder, where neither holds the other's side edge, fails the pin's own check and takes off too little.** The body is `tests/curved_end_face.rs`'s leaning one: a low block whose front leans back from `y = -1` to `y = 0` over its height 4, against a tall part whose wall is a cylinder of radius `sqrt 18` (bulging out or in) with the plane `x = 10` in front of it. The front top edge is rounded 0.5, 1 and 2.
- The pin builds all six bodies, but `check(CheckLevel::All)` calls each invalid, and each takes off 3.2e-4 less than the truth (0.29697 against 0.29665 at `r = 0.5`, `c = 7`).
- The truth is the cut by both end faces: the round's sections, from `x = 0` to the plane in front of `y = 0` and to the cylinder behind, a closed inner integral and Simpson outside.
- The pin's `finish_nx1_end` picks one end face where neither holds the other side edge (`edge_leaves_in_face`, then `squarest_end_face`) and closes the round on it.
- scx cuts by both end faces and builds every body to the truth within 1e-10 of the body (`crates/scx-blend/tests/curved_end_face.rs`, `a_round_on_two_end_faces_neither_holding_the_other_side_edge_is_cut_by_both`).

Evidence: a run of the pin on that body, research 88, "fillet-corner port slice FC10-2 as built". Current pin.
### `open-end-off-its-cap-plane`

**At an open corner of a sheet whose free edges leave the section through the corner's end, the pin ends the blend on a curve interpolated in the blend surface's parameters, not on the plane the free edges lie in.** The body is `sheet_tube.rs`'s `slanted_tube`: the walls x = 0, y = 0, x = 80, y = -80 of a prism whose top `z = 10 + x / 8` and bottom were taken off; the corner edge x = y = 0 is blended at 2. The pin's `calc_fillet_end` joins the rails' ends by a UV conic or Hermite curve whose UV tangents are the free edges' tangents dropped into the surface's parameters. For the chamfer that is a circular arc on the flat bevel (the UV tangent lines meet at the middle), so the sheet's open boundary leaves its plane. The truth is the closed prism blended and then cut by its top, the free edges' plane: the round's end is that plane's cut of the quarter cylinder, the chamfer's a straight line.
- Round r 2: the sheet's area is `4800 - 40.25 + 10 pi + (pi - 2) / 4` = 4791.451325. The pin gives 4791.480456, 0.029 over.
- Chamfer 2: the truth is `4800 - 40.25 + 2 sqrt 2 * 10.125` = 4788.387806. The pin gives 4788.269974, 0.118 under (the arc's segment).
- scx ends the blend on that plane's cut (`geom` `EndAt::OpenCut`, `corner::open_cut`) at both truths to 1e-8, and the sheet checks clean (`an_open_corner_whose_free_edge_leaves_its_section_ends_on_their_plane`). Where the free edges lie on no one plane, scx refuses `OpenOffSection` and the pin builds its interpolated end.

Evidence: a run of the pin's `blend` on that sheet (every upstream fix) and research 88, "bc-ends3 slice 1 as built". Current pin.

### `corner-split-keeps-a-tangential-hit`

**At a curved corner split, the pin keeps the candidate nearest the old vertex even when it is a tangential hit, whose place along the curve is not held to the tolerance.** The pin's `triple_point` (in `curved_corner_split`, #24317) keeps the nearest of the points held on all three surfaces within the tolerance. Where one section meets a face tangentially, every point of a run about `1 / sin(2 deg)` (about 29) times the tolerance long is held on all three, so the nearest the old vertex is not the corner.
- Input: #21215's offset tube and flare, shelled 2 (`crates/scx-offset/tests/offset_tube_flare.rs`), the corner of faces 4, 5 and 15. Edge 16's section rises to face 15's plane (z = 98) tangent to it; edge 17's section crosses that plane square to it.
- Truth: edge 17's section meets the plane in closed form at the corner, held on all three faces to rounding. The tangential hit nearest the old vertex stood 3.2e-5 from it, past the tolerance.
- The pin's rule, ported as written, took the tangential hit. Not checked on a pin run: the pin solves its candidates from a fitted section of the two costliest surfaces, so its own candidate set at this corner may differ.
- scx passes over a hit it proves tangential (`replace::split` `touches`: certified `|c' . N| <= sin(MARGIN_ANGLE) |c'| |N|` over the hit's run) by one rule at every curved corner (`replace::split` `placed`, PF5163): a crossing before a tangential hit, then the nearest the old vertex, so where every held hit is tangential the nearest stands, each held on all three surfaces within the tolerance (`a_section_rising_to_a_plane_tangent_to_it_touches_and_one_crossing_it_does_not`, `a_crossing_places_a_curved_corner_before_a_nearer_tangential_hit`).

Evidence: research 88, "ssi10 port slice 1 as built"; ruling 12-06 (ssi10 PF1170 c). Current pin.

### `hole-round-beside-sphere-or-cone-seam-invalid`

**A round of 0.5 on the top opening of a vertical hole through a ball, or on a hole crossing a cone pin, fails solidcore's own check or is refused where the surface's seam is turned near the opening.** The bodies are the pin's `blend_seam_band.rs` ones: a ball r 5 at the origin less a cylinder r 1 at x 2.5 (the round on the top opening), and a 40 x 40 x 10 plate with a cone pin (r 3 to r 2, 20 long, laid along -Y) and a vertical hole r 1 through both (the round on the opening on the cone).
- The truth is that the seam is the surface's parameterisation: turning it leaves the solid as it was, so every placement has one volume. The pin's own builds at 21 placements of 24 (15° steps) agree to 1e-15: 495.471766534630 for the ball, 16381.612896558467 for the cone.
- The pin, every upstream fix on (turns measured from the primitive's own placement): ball turned 15° builds 558.303619606426 and its check calls it invalid; turned 30° and 330° refused (status 1006). Cone pin turned 75° builds 16444.444749630260, invalid; 45° and 60° refused (status 1001, corner edge computation). Its tests `round_of_a_hole_through_a_{sphere,cone}_beside_its_seam_refuses_as_on_main` keep the refusals (#3459: the seam is turned on cylinders only).
- scx builds all 11 recorded placements (the pin test cases) valid at the invariant volume (`fillets_pin_tests_count.txt`). Until row `PF2138` (12-06) each of those bodies (and the cylinder placements of the same file) left the pin's seam whole through the round's rail, a face whose edges crossed (SolidCraft's Full check, `LoopsCross`); the seam is now cut across the rail as the pin's `seams_back` cuts it (scx-blend `tests/seam_band.rs`, `a_round_across_a_cone_s_seam_cuts_the_seam_across_its_rail`; the ball's meridian from ledger-local-9 slice 1, `the_pins_ball_rounds_beside_its_seam_check_clean_at_the_twins_volume`).

Evidence: a pin probe of both families over 24 seam placements, research 88, "parity-rec2 slice 1 as built". Current pin; pin `303f928276` still refuses the 11 recorded placements (its re-recorded `fillets_pin_tests_pin.txt`).

### `fin-top-round-refused-between-sizes-it-builds`

**A fin top's round on a tube is refused as too large at 0.93, naming 0.8577 as the largest radius that fits, though the same round builds at 0.9 and 0.95.** The body is the pin's #19505 one (`tests/tangent_rollover.rs`, `tube_with_fin(-0.62)`): a tube of radius 10 about z, its seam the ruling x = 10, y = 0, with a fin 6 long standing on it between the planes y = -0.62 and y = 0, 55 high, its roots rounded 1. The edge of the fin's top against the tube is rounded.
- The truth is the pin test's own closed form, `fin_top_round_volume`: the torus the ball sweeps about the tube's axis over the fin's top, cut flush with the fin's sides and the root rounds continued upward, by Simpson's rule (valid for radii up to 2). The input is 23751.739187507 in closed form (`7500 pi` plus 55 times the fin's section outside the tube and the two root spandrels), which the pin's volume meets to 1e-9.
- The pin (every SolidCraft fix on) builds 0.85, 0.8577, 0.86, 0.9, 0.95 and 1 valid, each adding the closed form to 1e-9 (0.245506095 at 0.9, 0.269442589 at 0.95). At 0.93 it refuses `TooLarge { size: 0.8577061806602242, why: RailLeavesFace }` at the root's foot on the side y = -0.62. Its test `a_fin_top_round_whose_seam_lies_in_the_fin_s_side_stays_refused_at_0_93` keeps that refusal.
- scx (with row `PF1451`) builds 0.93 to 23751.998953, the truth 23751.998953190 to its printed 1e-6, its contract clean, owing `ScxRetry` for the mitre at the seam's vertex (RD48) (`fillets_pin_tests_count.txt`, `pt-66197eecf85b9978#0`, its truth in `t_fillets.rs` `TRUTHS`).

Evidence: a pin probe of the round at seven radii (research 88, "blend-cases3 slice 1 as built"). Current pin.

### `step-trimmed-surface-senses-ignored`

**A face on a STEP `RECTANGULAR_TRIMMED_SURFACE` whose `usense` and `vsense` differ is read with its normal the wrong way round, and only the loop check turns it back.** The file is a 2 x 3 x 5 block written by scx with one face's plane wrapped in a `RECTANGULAR_TRIMMED_SURFACE` (bounds +-1000), the `ADVANCED_FACE`'s `same_sense` written against the trimmed surface.
- The truth is ISO 10303-42: a sense that is `.F.` runs that parameter against the basis's, so with one sense false the trimmed surface's normal `S_u x S_v` is the basis's reversed; the file as written is consistent and needs no repair.
- The pin (`topology::swept::map_surface_in` reads the basis and drops the senses) builds the block in all four sense pairs, but with (`.F.`, `.T.`) and (`.T.`, `.F.`) it reports `turned [0]` and "1 faces turned over: their loops disagree with their same_sense": a repair of a correct file, which rests on the loops deciding the side (a face whose loops do not bound a region, a band round a cylinder, has nothing to turn it back by).
- scx (row `PF1476`) turns the face's sense by the senses (`geom::untrimmed`) and reads all four with no face turned and the block's volume and area exact (`scx-step write::a_face_on_a_rectangular_trimmed_surface_is_built_on_its_basis`).

Evidence: a pin probe (`topology::read_solids`) of the four files (research 88, "swap-audit2 slice 3 as built").
- Seen: pin 3c52d2d4a3 and earlier. Fixed in the pin at #33711 (pin 6ead6f50ca): `map_surface_in` and `Surface::normal` turn the normal where the senses differ; the closed-cylinder part of its test `issue_33643_rectangular_trimmed_surface_honours_senses` is ported as scx-step `tp_step::a_cylinder_side_on_a_trimmed_surface_with_unequal_senses_is_read_as_written`.

### `round-offset-corner-tube-short`

**A solid shrunk by 2 with rounded joins comes out 3.47 mm3 short of material where a blind hole sits 1.5 from two sides at once.** The body is a 40 x 30 x 20 block less a blind hole r 5 from its top down to z = 10, its axis at (6.5, 6.5); the call is the pin's `offset_solid(body, -2, round)`, whose result is the cavity of a closed shell 2 thick.
- The truth is the erosion: the block moved in by 2 (sharp at its convex edges) less the hole dilated by the ball (r 7 down to its floor, a quarter torus to the disc at z = 8), cut by the side offsets x = 2 and y = 2. Each section is the disc less two segments plus their overlap, in closed form; the torus zone by tanh-sinh quadrature split at its kink. Shell (body less cavity) 9391.829824066466.
- The pin builds the shell 9388.361595217479 (cavity 13826.240241385). The same section with the hole one side away (axis at (6.5, 15), cut by x = 2 only) agrees with the closed form to 1e-15 (9565.499294768377), and the extended join at the corner too (9409.361567747135 against 9409.361567747137): only the rounded tube cut by both sides is short.
- scx (row `PF1524`) rounds every piece of the floor circle the extended join splits and builds 9391.829824066464 (`scx-offset shell_open_features::a_block_with_a_hole_in_its_corner_shells_closed_rounded_to_its_closed_form`).

Evidence: a pin probe of both placements, rounded and extended (research 88, "offset10 slice 1 as built"). Pins before 8bab5bcad1.
- Fixed at the pin 8bab5bcad1 (#33798, solidcraft#33641; probed 12-17, row PF5321): the 3.47 was a lump the merge closed past the corner, kept as a second solid; the pin now keeps only the cavity regions and builds one solid of 13822.772012536085 at (6.5, 6.5) (body less it 9391.829824066) and 13649.102541834172 at (6.5, 15). scx's `offset_faces` builds the same by the feature split (`scx-offset sc_repin_c12_inset`).

### `sheet-arc-corner-sewn-over`

**SolidCraft's open sheet sweep through a corner next to an arc piece sews its runs over gaps that are not within any tolerance, and with the profile along the corner's axis it leaves the runs unsewn and the area 2.2 too large.** Input: `sweep_sheet` on the XY plane, the chain a line from (-1, 0) to (1, 0), the path a quarter arc of radius 5 about -x through (0, 5, 0) from the origin up to (0, 5, 5), then a corner onto a line.
- The truth: on a corner along +z (line to (0, 5, 15)) the chain lies along the corner's axis, so it lies in the mitre plane and the walls are the arc's (Pappus, 2 x 5 pi / 2) and the line's (2 x 10): 35.707963, one sheet of two faces sharing one edge. On a corner onto the skew direction (1, 0, 1) / sqrt 2, the arc's run reaches the mitre plane on the arc's walls and the line's run on its lead. A chain end 1 out from the joint meets the plane at (1, -0.674, -0.046) on the one side and (1, -0.707, 0) on the other, relative to the joint: 0.056 apart, by closed form.
- The application (each run swept with leads, cut with whole planes, sewn at ten times the record's tolerance) gives, on the +z corner, 3 faces and 11 edges, 10 of them free, area 37.909965. On the skew corner it gives 3 faces and 11 edges with 2 shared, area 35.718443: it sews edges 0.056 apart.
- scx (`scx_make::sweep_open`, KC-18 item 1, the 12-06 ruling) builds the +z corner as one sheet, area 35.707963 to 1e-9, its check clean (`scx-make sweep_open::corners_next_to_arcs_where_the_runs_meet`). Since PF1536 (kc-make4) it builds the skew corner too, never sewing over the gap: the gap between the two runs' cuts is filled with a face of the mitre plane copying both cuts' edges, as the solid sweep's union does (`sweep_open::corners_next_to_arcs_where_the_runs_part_are_filled`, areas to 1e-9 against the closed form).
- A closed chain leaves the gap open: the square [-1, 1]^2 on the XY plane up to (0, 0, 5), over to (0, 5, 5), then a quarter turn about -x through (0, 10, 5) on up. The truth (closed form, point by point of the chain) is 143.222601, the walls 143.018466 and the gap between the two runs' cuts of the bottom side 0.204135. The application gives 15 faces and 38 edges, 12 of them free (the two end squares' 8 and the gap's 4), area 143.018466: the walls with the gap left a hole. scx (kc-make5 slice 4, PF1536 remainder) builds one sheet with the gap a face, 8 free edges, area to 1e-9 (`scx-make sweep_open::a_closed_chain_at_a_corner_next_to_an_arc_is_filled`).
- An island it leaves unsewn: the arched chain (0, 0)-(0, 4) then a half circle over the top to (3, 4), in the frame tilted 0.1 facing back, up 5 then a corner onto a quarter turning back up (and its mirror). The line run's arc wall is cut by the mitre plane out to the path's start and back in. The truth (each wall's area integrated along the chain in closed form): the runs 105.2477803068, and a gap between the two runs' cuts. The application gives 5 faces and 16 edges, 13 of them free, area 105.247780361 (its mirror 105.247780372): the runs with the island loose and the gap left open. scx (kc-make9 slice 1) keeps the island, fills the gap with a face of the mitre plane closed across the rim by a straight edge (1.242699029), one sheet of 6 faces with 11 free edges (`scx-make sweep_open::a_tilted_chain_at_a_corner_next_to_an_arc_fills_the_gap_on_the_arc_side`).
- The same happens on a free-form path (`sweep_sheet_point_path_with`, a strip from (0, 0) to (0, 1) on the plane x = 0, along a cubic Bezier (0, 0, 0), (0, 0, 3), (2, 0, 6), (4, 0, 9) of length 9.989983, then a corner onto a polyline to (4, 5, 9)): the truth is 2 x (9.989983 + 5) = 29.979966, the profile lying in the corner's mitre plane; the application gives 3 faces and 11 edges, 10 of them free, area 32.181980. scx (`scx_paths::sweep_point_path_open`, kc-make5 slice 2) builds one sheet of 2 faces, area to 1e-5 against the closed form (`scx-paths path_sweep::a_chain_along_a_free_form_path_is_one_sheet`).

Evidence: a probe of the application's `sweep_sheet` on the current pin (research 88, "kc-make3 slice 1 as built"; the free-form case "kc-make5 slice 2 as built", the closed chain "kc-make5 slice 4 as built").

### `rim-round-on-foot-round-refused-on-recorded-body`

**The pin's #15767 case 2 rim round, which its own test builds, is refused as too large (naming 0.5244) when the pin is run on the recorded body.** The body is the pin's `arm_boss_and_foot_round(10)` (`solidcore-ops/tests/tangent_rollover.rs`): an arm whose corner is rounded 10, standing on a boss whose foot is rounded; the arm top's rim (on y = -65, on the corner round, on x = -36 to W and on from W) is rounded 1.4 and 2.
- The truth is the pin test's own: `a_rim_round_whose_rail_lies_wholly_on_the_foot_round_rolls_onto_it` builds (10, 1.4) and (10, 2) with and without the SolidCraft fixes, valid, and checks the rails on x = -36, on the foot round and on the corner round against their closed forms at 1e-4. On its own model the pin's blend takes off 19.212137218 (1.4) and 39.144705538 (2), from 31677.961351785.
- The pin run on the recorded body (the pin-test capture, `fillets_pin_tests_pin.txt`, re-recorded at the current pin) refuses both `too large: the largest Radius that fits is 0.5244042395995399`.
- scx (row `PF1495`) builds both on the recorded body, to 31658.749194 (1.4) and 31638.816636 (2): within 2.1e-5 and 1.0e-5 of the pin's own build (relative 6.6e-10, 3.2e-10), with the pin's 16 faces (`fillets_pin_tests_count.txt` `pt-5f9ad03b90549727#0`, `pt-5dd9286d12aa2c90#0`; `scx-blend arm_foot_corner`).

Evidence: the pin's volumes on its own model (research 88, "blend-cases8 port slice 1 as built") and its recorded answers. Current pin.

### `constant-round-second-radius-arc-patched`

**The pin's constant round with a second radius (the fork's per-edge second radii) on a circular section builds a distorted arc where the radii differ by under a tenth, and drops the sections where they differ by more.** The solver (`constant_radius_from_edgeuse`) offsets the two faces by `r0` and `r1` and takes the spine where the offsets meet, the feet as its drops: a sound station. The section is the caller's.
- The truth: the arc about the spine point through both feet exists only where the two feet are equally far from it (`r0 = r1`). Two offsets give a sound section only as a chord between the feet (the pin's Linear, exact; every pin test with a second radius is Linear) or as a conic tangent to both faces.
- The application (`fillet_standard_solver/p1.rs` 3420-3523): a circular section is the arc about the spine point of radius `|p1 - c|`; where the radii differ by more than a tenth the section is dropped (fewer sections, or `TooFewCrossSections`); under a tenth the arc's end points are moved onto the feet (`edit_end_point`), so the arc is neither tangent to the faces nor a conic. Its ball definition gives none for `r0 != r1` (`fillet_executive/p2.rs` 3420-3425) and its conic generator refuses a two-distance fillet (`fillet_solver/p1.rs` 351). No pin test covers it.
- scx (row `PF1289`, blend-port3 slice 2): `Chamfer::Offsets` holds the two offsets as the pin's station (`DefSize::Offsets`) and takes a chord only; a circle, a conic or a smooth section with two offsets is refused by name (`SizeError::OffsetsNeedChord`, `scx-blend chamfer_offsets::two_offsets_with_another_section_are_refused_by_name`).

Evidence: reading of the pin's solver and generator at the current pin (research 88, "blend-port3 port slice 2 as built"; the options in the PF1289 note).

### `chamfer-corner-type-ignored-at-skew`

**Where four or more chamfers meet at a vertex and their rails' crossings are skew, the pin builds its bilinear corner patch whatever corner type is asked, so a Mitre that was asked is ignored.** `classify_chamfer` (`blend_corner/chamfer.rs`, the four-or-more branch) calls `corner_patch` before it looks at the type asked. solidcore_ops always asks a type (the default is the Mitre, `solidcore-ops/src/blend.rs` 1422 `set_chamfer_corner`), so a SolidCraft Mitre gets the patch.
- The truth: a mitre is the corner the chamfers' own planes cut, each running on until it meets its neighbours along the mitre lines. At skew crossings that corner exists and is exact: planar faces only, with no new face. The bilinear patch is a different corner, one the caller did not ask for.
- The pin's test asserts it: `wr697_ball_corner.rs` `an_irregular_apex_of_four_chamfers_is_a_corner_patch` builds the patch (1251) for both `Facet` and `Mitre`.
- scx (row `PF1298`, blend-corner1 slice 1, ruled 12-06): builds the mitre asked (`corner::apex`, `chamfer_apex::unequal_chamfers_at_four_edges_mitre_where_the_facet_is_skew`). It builds the pin's patch where the Facet is asked, because no planar facet exists there (`corner::patch`, `scx-blend chamfer_patch`).

- The same at a crowded vertex (blend-corner1 slice 3, ruled 12-06). Take three of the four edges at the octahedron `|x| + |y| + |z| <= 10`'s top, chamfered by 1, with one sharp edge left. The pin fills the corner with a B-spline patch on the triangle of the two crossings and the point where both rails beside the sharp edge reach it. It gives 1323.742013947002 for both the Facet and the Mitre. The exact corners are:
  - the planar facet through those three points, 1323.686158497838;
  - the true mitre (the half-space polytope, its roof meeting on the vertex's axis), 1323.750308527749.

  The pin's fill lies between the two. scx builds the facet where the Facet is asked (`scx-blend pf1297_pin_built_corners::three_of_four_chamfers_at_an_octahedron_vertex_take_the_exact_facet`). Where the Mitre is asked it builds the true mitre (blend-corner2 slice 1, `three_of_four_chamfers_at_an_octahedron_vertex_mitre_exactly`), and the same with the chamfer to `+y` by 1.5 (the half-space polytope 1319.900382633761; the pin's fill 1319.915943264882, `three_of_four_unequal_chamfers_mitre_exactly`). With the chamfer to `-x` by 1.5 instead, the rails beside the sharp edge reach it apart and the pin refuses the Mitre; scx builds the half-space polytope, 1319.843249013374, the deeper chamfer crossing the sharp edge onto the far support (blend-corner2 slice 2, `three_of_four_chamfers_whose_rails_reach_the_sharp_edge_apart_mitre_exactly`). The pin is exact for one chamfer and for two of the four edges: its volumes match the half-space polytopes to 1e-12.

Evidence: reading of the pin's `classify_chamfer` and its own test, at the current pin (research 88, "blend-corner1 port slice 1 as built"; the crowded vertex: the pin's probe volumes and face kinds, slice 3).

### `roll-over-across-end-face-refused`

**A round whose roll-over crosses the end face is refused as too large, naming the radius at which it reaches its side edge, though the round exists.** The part is the pin's `narrowing_wall_between(a, b)`: a bar 32 long, its section 10 by 7 with the top outer corner rounded 3, cut below a plane rising from height a at one end face to b at the other. The edge between that plane and the outer wall is rounded r. Near the high end the round rolls onto the corner's arc, and the end face cuts it there. The pin refuses all six of its test's sizes (`TooLarge`, its own `tangent_rollover.rs` `a_round_whose_roll_over_crosses_the_end_face_stays_refused_naming_the_radius_reaching_its_side_edge`, SolidCraft #15767): (a, b, r) = (0, 3.8, 0.2), (0, 3, 1), (0, 3.95, 0.05), (1, 3.9, 0.1), (0, 2, 2), (2, 3.6, 0.4). The ball fits everywhere along the edge, and the end face only cuts the round, as an end face cuts any round. scx builds all six. Their removed volumes meet an independent integral of the rolling ball's envelope to 2.2e-11 (`crates/scx-difftest/tests/diff/t_fillets/rollover.rs`). A refusal by solidcore is not a bug where it does not claim the input. This one is listed because scx answers differently on purpose. Evidence: row PF1377, research 88, "blend-wrong2 port slice 2 as built". Current pin.

### `revolve-slid-across-its-seam-plane-not-one-foot`

**A solid of revolution slid square to its axis within the plane of its revolve seam is refused with `NotOneFoot { found: 0 }`, though the swept solid exists.** Input: brep-bench's bull-nose (the profile (0, -1.5) to (1.5, -1.5), a quarter arc of radius 0.5 about (1.5, -1.0) to (2.0, -1.0), up to (2.0, 5.0), across to the axis and down, drawn in the `xz` plane and revolved a whole turn about `z` with `solidcore_ops::sweep::revolve`, volume 81.044866), passed to `solidcore_ops::swept_volume` with `Motion::Slide` by (0, 20, 0).
- The truth: the tool is convex and the slide is square to its axis, so the swept solid is the tool's sections' offset bands, `V = 2 L A + V_tool` with `L = 20` and `A` the profile's area 12.946350, which is 598.898847.
- The pin: the same body slid by (20, 0, 0), (-20, 0, 0) or (20, 20, 0) builds 598.898847 (or the diagonal's own volume); by (0, 20, 0) or (0, -20, 0), along the revolve seam's plane, it refuses `NotOneFoot { found: 0 }`. Its `swept_volume_along` refuses the brep-bench case `swept/bull-nose-along-line-arc-line` the same way at its last piece.
- scx (row `PF1571`, ssi40 slice 1): builds every piece, and the case at its closed form (`scx-make` `sweep_general::a_bull_nose_along_a_line_an_arc_and_a_line_fills_its_offset_band`).

Evidence: a pin probe of `swept_volume` and `swept_volume_along` at the current pin (research 88, "PF1571 as built").

### `arc-near-whole-turn-refused`

**The pin's profile check refuses an arc whose sweep is short of a whole turn by more than the zone tolerance at its end but by less than 0.01 degrees, though the arc exists.** `arc_build` (`prism/profile.rs`) refuses it because SMLib's circle builder (`Ellipse::make_nurb`, `DEFAULT_ANGLE_TOL` 0.01 degrees) would close it into the whole circle. It also refuses sweeps at most `smallest_arc_sweep`'s floor of 1e-6 degrees whatever the radius (the same builder's `CONIC_ANGLE_TOL_DEG`).
- The truth: an arc of radius 1 short of a turn by 2e-5 rad has its ends 2e-5 apart, twice the zone; closed by its chord it bounds a region. Both limits are the builder's, not the geometry's.
- scx (row `PF1593`, values1 slice 3): `Segment::from_loose` makes an arc the whole circle only when its end lies within the zone of its start (`radius | |sweep| - TAU | <= zone`, the pin's own `largest_arc_sweep` rule), and builds it as an arc otherwise; a sweep whose ends lie within the zone is refused by `Region::new` (`Degenerate::Short`). `scx-planar loose_contract::arcs_build_and_refuse_by_their_sweep_as_the_pin_checks_them` holds the pin's arc table, these sweeps built on purpose.
- Also on purpose: the pin's check accepts a whole circle followed by a closing line shorter than the zone; scx refuses that loop (a segment shorter than the zone, beside a circle), and builds the circle alone.

Evidence: the pin's `arc_build` and its own sweep table (`solidcore-sweep` `prism/tests.rs`) at the current pin (research 88, "values1 port slice 3 as built").

### `arc-chord-sliver-accepted`

**The pin's profile check accepts a loop of an arc and its chord that is thinner than the zone tolerance along its whole length.** `check_regions` (`prism/profile.rs`) refuses an arc only by its radius and sweep (`smallest_arc_sweep`), and its touch test leaves out everything within the joints' reach; an arc of radius 1e8 and sweep 1.7e-8 rad (its sagitta 3.8e-9) or of radius 1 and sweep 5e-6 at the zone 1e-7 (sagitta 3e-12) is closed by its chord into a "region" of no width.
- The truth: every point of such a loop is within the zone of another part of it; at that tolerance it bounds nothing, and the solid built from it is a sheet of thickness under the zone.
- scx (row `PF1605`, values1 slice 5): `Region::new` and `Loop::new` refuse a closed loop of two lines or arcs on the same two joints whose middles lie within the resolution (`PlanarError::Touching`, the two segments): both segments are symmetric about the bisector of their chord, so the middles are where they are farthest apart. `scx-planar loose_contract::arcs_build_and_refuse_by_their_sweep_as_the_pin_checks_them`, `the_check_holds_the_resolution_it_is_given`, `a_lens_thinner_than_the_zone_is_refused` and `pin_ports::a_short_arc_against_the_resolution` hold it.
- Not covered yet: a sliver of three or more segments, or one made of conics or Beziers, still passes when it lies within the joints' reach (coord/test-gaps.md).

Evidence: the pin's sweep table and `the_profile_check_holds_the_building_kernels_zone_tolerance` (`solidcore-sweep` `prism/tests.rs`) at the current pin (research 88, "values1 port slice 5 as built").

### `wr300-cubic-degree-two`

**The pin's WR-300 replacement of a concave N x N corner's rail-rail side does not start at its vertex or pass through the rails' crossing.** `create_cubic_rail_rail_interpolant` (`fillet_geom/p1.rs`) builds a degree-2 B-spline from the five points `s`, `s + l1 t1`, `X`, `e + l2 t2`, `e` with knot multiplicities 4, 1, 4 at 0, 0.5, 1. `create_canonical` keeps the first `n + p + 2 = 8` knots, `0 0 0 0 .5 1 1 1`, so the first basis function is zero everywhere: the curve starts at `s + l1 t1`, not at the start vertex `s`, and at its knot it is the middle of `X` and `e + l2 t2`, not `X`. The arms `l t` use the uv curve's derivative as it comes, not a unit tangent, so their length scales with that curve's parametrisation. The pin's caller (`calc_rail_rail_interpolation_with_solvers`) lifts this curve and makes it the edge between the two corner vertices, so the edge misses one of its vertices.
- The truth: the edge has to reach both of its vertices. The function is named and documented as a cubic with a 0.3 bulge toward the rails' crossing. The cubic over the same five points and knots starts at `s`, ends at `e`, and is tangent to both rails there.
- scx (row `PF1288`, blend-rails1 slice 2, ruled 12-06): `mixed::concave_nxn::wr300_cubic` builds that cubic, with unit rail tangents. It is used where the pin's test (`test_rail_rail_interpolation_curve`) fires: the corner vertex lies on the convex side of the side. `scx-difftest t_blend_replay::a_concave_nxn_corner_with_a_large_k_takes_the_wr300_cubic_tangent_to_the_rails` holds it on `box_diff_cyl`'s body with its concave end arcs rounded 1.0 over the other edges' 0.1: the body is a solid with no findings, and each corner side reaches its vertices tangent to the rails.

Evidence: the pin's source at the current pin, read with `create_canonical`'s knot handling (`b_spline_curve/p1.rs`). No pin probe has been run (research 88, "blend-rails1 port slice 2 as built").

### `concave-nxn-chamfer-k-refuses`

**The pin refuses a concave N x N corner on a plane `T` whose opposite edge `K` is a chamfer.** (Narrowed 12-09, blend-rails-3: on a curved `T` the pin builds it, below.) For a `Linear` opposite edge, `calc_rail_rail_interpolation_with_solvers` (`fillet_geom/p2.rs`) makes the side on `T` the line between the two mates (`create_line_segment`). At an `NByNConcave` corner it then calls `test_rail_rail_interpolation_curve` (`fillet_corner/p1.rs`) on that line, which unitizes the curve's second derivative at the corner vertex's foot. A line has none, so the unitize refuses (`Vec3::unitize: zero-length vector`, surfacing as `corner_edges_not_computed` / `EdgeGeometryNotCalculated`), and the corner never builds. The `Linear` branch is dead at this corner.
- The truth: such a corner exists (a straight side on the plane `T`, the chamfer's cut, the rounds' sections) and could be filled; the refusal is a defect of the corner test, not of the shape.
- scx (row `PF1288`, blend-rails2 slice 1): refused the same corners by name, up front from the asks: `ConcaveNxNStep::ChamferK` (`concave_nxn_chamfer_k`, kind Unsupported). Row `PF2421` (blend-rails-9 slice 1, ruling 12-09) removed that refusal and its cause: the plane corner builds by the curved-`T` path below with no code of its own (the leaning step at 15 and 0 degrees and the notch, `K` chamfered 0.3 over 0.5 rounds: solids with no findings at `Scope::Full`, the fill G1 to every neighbour along each side; `scx-difftest t_blend_replay::a_concave_nxn_corner_with_a_chamfered_k_on_a_plane_t_builds_g1`). Beyond the pin: no pin volume to compare.

- On a curved `T` (not a plane, both ends `Mate`) the same branch makes the line in `T`'s own (u, v) between the mates, lifted onto `T`: a curve with curvature (on a cylinder a helix piece), so the corner test passes and the corner builds. Pin probe at ba1011fe0d (blend-rails-3), only the three edges at the corner blended, `A` and `B` rounded 0.5, `K` chamfered 0.3 (`curved_step`'s block, side radius 20): built, `check_brep` Level2 valid, 883.940473675201 (rounded `K` 0.3: 883.806105084618); with `A` 0.1, `B` 2, `K` 0.05: 880.759960046561; the sphere side of radius 20: 866.929949898401. The plane notch (`[-5, 5]^3` less `[0, 6]^3`) still refuses at `calc_corner_edge_geom`. scx refuses both up front (`ChamferK`); the curved-`T` build is a parity gap, row `PF2421`. With every edge rounded 0.5 but the seam (`curved_step` with `K` chamfered 0.3) the pin builds 878.373593549770 at side radius 20 and 852.830596508967 at 8.
- The pin's curved-`T` side is not tangent to the rails: `Linear` sets no derivatives, so the side leaves each mate across `A`'s or `B`'s rail. No surface is then G1 to both the round and `T` at the mate, so the pin's corner face has a crease there that WR-547 meets only at its stations. The probed side (radius 20) is a helix piece to about 6e-6: its angle is linear in `z` to 1e-6 relative. Ruled 12-09 (`PF2421`, option (b) as amended, on purpose): scx takes the tangent interpolant on `T`, `K`'s flat strip and a kinked corner fill G1 to each side along its whole length, kinked only at the two corners where `K`'s strip meets the rounds (the inputs' own kink), so its volumes differ from the pin's by the sliver between the two sides.
- scx (row `PF2421`, blend-rails-9 slice 1): built. The three edges only (`A`, `B` rounded 0.5, `K` chamfered 0.3), scx against the pin: cylinder side 20: 883.929490275120 / 883.940473675201 (-1.098e-2); 12: 872.918156724210 / 872.929400306229 (-1.124e-2); 8: 857.902026658385 / 857.912903963250 (-1.088e-2); sphere side 20: 866.918449325445 / 866.929949898401 (-1.150e-2); 12: 843.446941122462 / 843.459059512797 (-1.212e-2); 8: 809.274151835007 / 809.286117877571 (-1.197e-2). Each is a solid with no findings at `Scope::Full`; the fill is G1 to every neighbour along each side within 1.4e-11 rad. scx sits below because its side on `T` bulges toward the rails' crossing where the pin's runs straight across `T`'s parameters (the sliver between them is the gap). With every edge rounded 0.5 (`curved_step`, `K` chamfered 0.3) scx builds 878.421857662612 at 20 and 852.878966716999 at 8, +4.826e-2 and +4.837e-2 over the pin: the sum, to 1e-5, of this corner's gap and the far end of `K` (at `x = 0`, where `K` meets the two step edges, all three concave), +5.925e-2 at both radii (the pin's probe of `K` and those two edges only: 884.869157400370 and 858.829779521959; scx 884.928404913230 and 858.889027034819, 18 faces to the pin's 14). That corner is a different corner class and was not checked against truth (research 88, "blend-rails-9 port slice 1 as built"). `scx-difftest t_blend_replay::a_three_edge_concave_nxn_corner_with_a_chamfered_k_builds_g1` and `a_concave_nxn_corner_with_a_chamfered_k_on_a_curved_t_builds_g1` hold the volumes, findings and seam angles.

Evidence: pin probe (blend-rails2), `FilletSession::prepare_per_edge_constant_radius` with `Linear` on `K`: `box_diff_cyl`'s body with the groove's end arcs chamfered 0.05 to 1.5 over the other edges rounded 0.1, and an L-shaped step (`[-5, 5]^3` less `[0, 6]^3`) with its step edge chamfered 0.3 and 1.0 over 0.5 rounds: all refuse at `calc_corner_edge_geom`. The same bodies with `K` rounded build (953.650086638743 for the groove at 1.0; 868.590427536917 for the step at 0.3 over 0.5).

### `loft-circle-seam-twists`

**The pin's loft pairs a one-curve closed section by where its curve was begun, so a circle on a frame turned a quarter about the loft gives a twisted wall.** `create_skin_from_faces_traced` (`p3/construct.rs`) moves a section's start (`align_section_loop`) only where its plane turns from the one before or faces back; on parallel sections it keeps the caller's pairing "byte for byte". A section that is one closed curve (a circle) has no joint, so its start is only the circle's reference direction. The pin's `loft` with a square of half-width 20 holding a bore of radius 5, lofted straight up 20, the bottom circle on axis -z from +x and the top one on axis -z (or +z) from +y, gives 30952.802448803406 for the prism's 30429.2036732051: the bore is a ruled hyperboloid a quarter turn twisted. The same call with the top circle from +x gives 30429.203673205106.
- The truth: the two circles are the same bore's ends; a circle's start carries no pairing, and the straight bore is the solid asked for.
- scx (row `PF1705`, make-sc1 slice 1): `scx_make::loft` starts a section that is one curve at its knot nearest the section before on parallel sections too (sections with joints keep the caller's pairing, as the pin does); and the nearness is read at the same fraction of each curve's domain, as the pin's `align_section_loop` reads it (scx compared raw parameters, so a turned-round circle on its negated domain was also started a quarter turn off). `scx-make loft_capped::a_hole_on_an_opposite_frame_stays_straight` holds five frames of the top circle at the prism's volume.
- scx (row `PF1720`, make-sc1 slice 3): a full circle is begun again exactly at its point nearest the section before's start (not at a knot), so a reference turned by any angle gives the straight wall; `loft_capped::a_hole_on_a_frame_turned_any_way_stays_straight` holds five angles, both normals and both senses at the prism's volume. The pin kept the twist until #34340.
- Seen: pin 8bab5bcad1 and earlier. Fixed in the pin at #34340 (pin 3c52d2d4a3): a full circle after a full circle, with no corner pairing, is turned about its axis to start at the one before's start moved by the step between their centres (`circle_turned_to`); its test's references (+y, and (-0.6, 0.8)) join `loft_capped::a_hole_on_a_frame_turned_any_way_stays_straight`. The pin aims at the start moved with the centre and scx at the point nearest the start itself: the same for coaxial circles, not compared for circles offset sideways.
- Not covered: other one-curve sections (an ellipse, a closed spline) still start at their nearest knot.

Evidence: pin probe (make-sc1) of solidcore-ops `loft` with `Curve::Arc` sections at the current pin (research 88, "make-sc1 slice 1 as built").

### `torus-seam-corner-trace-stops`

**The pin's intersection of a torus with its bitangent plane stops where the curve reaches the torus's corner of both seams.** `Surface::global_surface_intersect` of the torus `R 3, r 1` about z over its whole domain against the plane through the origin with normal `(0, -1/3, sqrt 8 / 3)` (a degree-1 NURBS net over `[-5, 5]^2` in its frame) answers with no error and one curve, 0.329 long, from `(3.98198, 0.30955, 0.10944)` to `(4, 0, 0)`, the torus's `u = 0, v = 0` corner.
- The truth: the plane cuts the torus in its two Villarceau circles, centred `(+-1, 0, 0)`, radius 3, in the plane, total length `12 pi`; both pass through `(4, 0, 0)` and `(-2, 0, 0)` and cross at `(0, +-8/3, +-sqrt 8 / 3)`.
- scx (row `PF1165`, ssi-pf2 slice 1): traces both circles through their crossing nodes, within `1e-6` of the circles at 65 points of each branch (`scx-ssi tangent::crossing_nodes_are_traced_through`, every form). Until then scx refused the same pair `Unresolved` at a node, its march stalled at the same corner.

Evidence: pin probe (ssi-pf2), `Torus::new` over `[0, 2 pi]^2` and `BSplineSurface::from_nurb` of the bilinear net, `global_surface_intersect` with both surfaces' edges used and `approx_tol3d(1e-6)` (research 88, "ssi-pf2 port slice 1 as built").

### `rational-edge-volume-status-1001`

**The pin reads a cube with one rational edge of strong weights and then cannot take its volume.** `solidcore_cadir::read_bodies` of cadmpeg's unit cube (10 mm) with edge 0, `(0,0,0)` to `(10,0,0)`, made a NURBS over `[0, 10]` reads one solid, not opened, but `Body::from_record` then `volume(1e-9)` answers `Status(1001)` for degree 1 weights `[1e12, 1]` and for degree 2 points `(0,0,0), (5,0,0), (10,0,0)` weights `[1, 1e10, 1]`. The same shapes read slowly where they build: degree 2 `[1e10, 1, 1]` 67 s, `[1e12, 1, 1]` 48 s, degree 3 `[1e12, 1, 1, 1]` 56 s.
- The truth: each edge is the straight segment between its ends (positive weights, collinear points), so the solid is the cube, volume 1000.
- scx: reads every one of these as the cube in 2-120 ms, volume exact (the degree-1 two-point edge as its line since PF1781); a curve whose weight zero lies within a double's step of its domain is refused early by `NurbsCurve::check_weight_zeros` (PF1803).

Evidence: pin probe (cadir-weight1, 303f928276), research 88 "cadir-weight1 port slice 1 as built".

### `absolute-weight-limit-refuses-harmless-curves`

**The pin refuses rational curves by absolute weight size, not by what the weights do to the curve.** The record validation (`solidcore-record` `brep.rs`: weighted coordinates at most `1e12`, weights at least `1e-12`) refuses, in the same probe, degree 2 weights `[1, 1e-13, 1]` (the edge then opens the region as a sheet of the other faces) though the curve is harmless (zeros of its weights at `1/2 +- i/2`), and every shape from weight `1e13` up, `[1e13, 1, 1]` among them, whose weight zeros are `3e-6` from the domain (in `u`). Scaling all weights by one factor gives the same curve and changes the pin's answer.
- The truth: the curve is the segment; the cube's volume is 1000.
- scx: builds them all, volume exact; it refuses only a curve whose weight function has a zero within a double's step of its domain (PF1803), which no enclosure can settle.

Evidence: as above.

### `f32-cap-epsilon-scales-with-size-not-place`

**The pin's mesh reconstruction reads a cap's plane within `size * 1e-7`, the bounding box's diagonal, which takes no account of how far from the origin an f32 mesh lies.** `feature-mesh-fit` `mesh_reconstruction::prism` (and `parts::recover`) set `epsilon = (size.max(1) * 1e-7).min(tolerance * 0.01).max(1e-9)`, and a cap triangle has all its corners within `epsilon` of the cap's height. Binary STL rounds each coordinate to f32, and that moves a vertex by half an f32 ulp of the coordinate, which depends on where the coordinate lies, not on the part's size. The crossed bored block (60 x 40 x 30, bores R 6 along X and Y) placed at `(125, -212.5, 60)` in a tilted frame has coordinates up to about 260. The rounding there is about 7.6e-6 per coordinate and up to 1.3e-5 along a tilted cap normal, so two vertices of one cap can differ by up to 2.6e-5, against the pin's epsilon of about 8e-6. The pin tests f32 only in the plain frame, where axis-aligned planes stay exact.
- The truth: the mesh is the crossed solid within the fit (0.05); unrounded, both kernels read it as the intersection of its extrusions.
- The pin: by reading, its caps miss on the tilted f32 mesh (no pin probe run). scx at main: the same miss (its cap test is at the resolution, 1e-5), so `Form::Faceted` with `NotCrossed::TooFewAxes` (scx-mesh tests/crossed.rs `tilted_crossing_bores_stay_crossed_through_f32`, ignored as PF1831).
- scx (PF1831, built on area-mesh-bores-2-2): `stl::read` returns the facets with their accuracy (binary: half an f32 ulp of the largest coordinate, here 7.6e-6), `Facets::weld` keeps it on the `TriMesh`, and recognition joins axis votes within the turn the rounding allows, takes each joined axis as its triangles' summed area vectors with a derived turn bound, and widens the cap, wall and cap-outline tests by `2 sqrt3 acc + diagonal * tan(turn)`. The tilted f32 block is `Form::Crossed` with 3 axes, volume within the f32 bound. The same facets welded as exact (accuracy 0) still give `TooFewAxes`, as before.

Evidence: scx-mesh tests/crossed.rs; research 88 "mesh-bores1 slice 1 as built" and the PF1831 slice.

### `iges-knot-reduce-averages-unsupported-lines`

**The pin's IGES knot correction moves a spline's joint by however far its unsupported control points lie.** `nurbs::iges::correct_dir` (`N_IgesCorrectCrvKnots`, `N_IgesCorrectSrfKnots`) reduces an interior knot of multiplicity `degree + 1 + k` to `degree` by replacing the `k + 2` control points (lines, for a surface) around it with their mean. The `k` middle ones have basis functions whose knots are all the one value: they have no support and never reach the spline. Averaging them in moves the joint by up to their distance from it, with no bound and no accuracy check.
- The truth: the spline as written is the one its supported points define; dropping the `k` points and `k` knot copies leaves it unchanged, with a break of `degree + 1` whose two sides are the written ones.
- The pin: by reading (no probe run), a linear curve with knots `[0, 0, 1, 1, 1, 2, 2]` and points `(0,0,0), (1,0,0), (5,1,0), (1,0,0), (1,1,0)` becomes knots `[0, 0, 1, 2, 2]` and points `(0,0,0), (7/3,1/3,0), (1,1,0)`: its joint moves to the mean of the three middle points, 1.37 from `(1, 0, 0)`, where the written curve turns.
- scx (ruled 12-07, ledger-nurbs-surface-1 slice 3): `scx_step::geom::breaks::join` drops the unsupported lines exactly, then joins the break by PF1637's rule (the mean of the two sides within the record accuracy, its bound reported; farther apart, the typed `Multiplicity` refusal).

Evidence: scx-step `geom::breaks::tests::lines_without_support_are_dropped_exactly`, `geom::tests::rows_without_support_are_dropped_and_the_break_joins_exactly`, `a_curve_line_without_support_is_dropped`; research 88 "ledger-nurbs-surface-1 port slice 3 as built".

### `surface-weight-range-refuses-reweighted-quadric`

**The pin refuses a rational surface by its weights' range, though a reweighting changes only its pace.** A STEP solid of three faces (two planes and a side written as the exact rational B-spline of the cylinder radius 5, height 10), the side's weights at `v = 0` scaled by `sqrt(R)` and at `v = 10` by `1 / sqrt(R)`: the pin (goldens `build_rust` on `solidcore_step_export::import`) builds it at `R = 1` and `1e2` (3 faces, stitched, one solid), and from `R = 1e4` (and at `1e6`, `1e10`, `1e15`) makes only the two planes, the side failing with status 1001 (`weights_are_valid`: a weight outside `[1e-3, 100]`), so no solid.
- The truth: a weight scale along a direction of one Bezier span is a Mobius reparametrisation; the side is the cylinder for every `R > 0`, the solid's volume `250 pi`.
- scx (row `PF1835`, step-reweight1 slice 1): builds the solid as the cylinder for every `R` from `1e2` to `1e17` (the file's number limit stops `1e20`), volume `250 pi`, recognition levelling the weights exactly (powers of two) first. `scx-step analytic::a_reweighted_cylinder_is_built_as_the_cylinder`.

Evidence: pin probe (step-reweight1, 303f928276), research 88 "step-reweight1 slice 1 as built".

### `fill-crown-spoke-kink`

**The pin's crowned general fill kinks across the spokes between its patches.** `geom` `fill_iso::crowned` moves each control point clear of the held rows along its own patch's normal at its Greville abscissae, a shared point once. Across a spoke (between a ring patch and its neighbour or the inner patch, or between two patches about a centre) the rows beside the shared one move along different normals by different bumps, so the patches no longer meet tangent there. The pin measures it again (`measure`) but checks only the points, so the kink is returned at any continuity asked, only reported in `PatchReport::normal_deviation_deg`.
- The truth: a G1 fill's patches meet tangent across their own joins (the uncrowned fill holds them within the angle tolerance, 0.05 degree).
- The pin (303f928276, probe on the 20 mm cylinder's end, its rim in the ring layout, no guides): G1 crown 0.25 reports 14.55 degrees, crown -0.25 60.78 degrees; G2 crown 0.25 24.08 degrees, -0.25 94.65 (129.59 at any station). The walls are held. The one-patch box top has no spokes and no kink (0.037 degree).
- scx (PF1848, sc-fix14 slice 1): the pin's crown as written, for parity; the spoke joins' proved angles (`Hole::inner`) are the pin's within a few hundredths of a radian (0.250, 1.056, 0.421, 2.474 rad), so the kink is reported, not hidden. A crown that moves the rows beside a spoke together (one normal per spoke) is post-parity work.

Evidence: scx-surfacing tests/fill.rs `a_cylinder_end_crowned_is_the_pins_ring_crowned`; research 88 "sc-fix14 port slice 1 as built".

### `torus-slide-refused-with-closed-form`

**The pin refuses two slides of a torus whose swept volumes have closed forms.** `swept_volume` (`slide_characteristic`) on a ring R 3, r 1 slid square to its axis fails with status 1001 after 60.2G instructions; the same ring beside a 2 mm block slid (0, 7, 0) is refused `NotOneFoot` after 18.9G.
- The truth: both swept volumes are unions of the ring's two end positions with the solids its characteristic curves sweep (meridian planes and the major-radius cylinder for the square slide), so the volumes have closed forms; the ring plus block gives 232.33741975.
- scx (ledger-sweep-2 slice 3): the square slide builds on the revolved route (`square_axis`), the ring plus block on the prism route with the pin's torus characteristics, at the closed form; a lean stays refused (`TorusSlide`) as in the pin.

Evidence: scx-make tests/sweep_revolved.rs `a_ring_beside_a_block_slid_square_to_its_axis_is_cut_on_its_meridians_and_rims`; research 88 "ledger-sweep-2 slice 3".

### `edge-roll-near-wall-normal-refused`

**The pin refuses a concave round that rolls onto a sharp edge when the ball lies within its angle tolerance of the wall's normal, though the ball touches the floor and the edge.** The pin's `carried_rolled` (#24374) asks the ball's direction from the edge it rolls on to lie inside the edge's fan by a margin: the kernel's angle tolerance (0.5 degrees) for a lone round, the 10 degree tangency tolerance for a ball on two edges. An L wall (a 2 thick wall 10 high on a 2 thick floor, 20 long) with its inside edge rounded at 8.0001: the ball's direction from the wall's top edge is 0.14 degrees off the wall's normal, so the pin refuses (`TooLarge`, `RailLeavesFace`, naming 7.98..8.0), and builds 8.1.
- The truth: a ball of radius `r > 8` resting on the floor and the top edge exists for every such `r`; its section adds `20 (r c - (c (r - 8) + r^2 asin(c / r)) / 2)`, `c = sqrt(r^2 - (r - 8)^2)` (the pin's own `edge_contact_section`): 274.69721805 at 8.0001.
- The pin: refuses 8.0001 by the margin, a tolerance cap rather than a geometric limit (pin test `concave_round_edge_contact_variants_and_l_wall_margin`).
- scx: builds both at the closed form; its fan test is strict (`on_edge::in_fan`, 1e-9 rad), as for a single ball on one edge only the side of the fan matters.

Evidence: scx-blend tests/edge_contact.rs `a_round_just_past_an_l_wall_rolls_on_its_top_edge`; research 88 "ledger-blend-5 port slice 1 as built".

### `boss-rim-edge-roll-refused`

**The pin refuses a concave round at a shallow boss's foot that is wider than the boss is high, though the ball can roll on the boss's sharp top rim.** A boss of radius 4 and height 0.3 on a plate, its foot edge rounded at 0.6: the pin refuses (`TooLarge`, `RailLeavesFace`, naming 0.28..0.3) because its rolls onto an edge are looked for only on a straight edge or a closed form that rolls no side, not on a curved edge's sections (pin test `concave_round_edge_contact_variants_and_l_wall_margin`, "Shallow circular boss").
- The truth: the ball of 0.6 resting on the plate and the rim touches both (its centre 0.6 above the plate, 0.6 from the rim at `rho = 4 + sqrt(0.27)`); the round is the torus it sweeps, adding the section `P F Q` less the ball's segment turned about the axis (Pappus): 1.17420... mm^3.
- The pin: refused.
- scx: builds the torus at the closed form (row PF1865). Before this slice, scx main built the round continued past the rim and trimmed at the boss's top (1.80927), a ledge under a ball that touches no wall: wrong, now gone.

Evidence: scx-blend tests/edge_contact.rs `a_round_past_a_shallow_boss_rolls_on_its_rim`; research 88 "ledger-blend-5 port slice 1 as built".

### `horn-torus-pole-checked-manifold`

**The pin's body check passes a horn torus, whose boundary is not a manifold at its pole.** A horn torus (minor radius equal to the major) touches its axis at one point. Near that point the solid is everything but two thin cusps along the axis, one above and one below. So its boundary is two sheets that meet only at the pole. The pin's #26883 (SolidCraft #20428) moved the pole onto the tube's seam so that its check stops reporting "Bad Internal Pole", and its test `a_horn_torus_passes_the_check_with_its_pole_on_the_seam` asserts no failures at Level0 and Level2 (read from the pin source, at 2, 1e5 and 1e-3).
- The truth: the boundary is not a 2-manifold at the pole (two sheets meet at one point), so the body is a solid with one non-manifold vertex. Its volume, `2 pi^2 R r^2`, is the same either way.
- scx (ledger-misc-1 slice 1): `scx_make::torus` builds the horn torus with its pole on the face's boundary (its two collapsed edges), as the pin now does. `scx_check` reports the one true finding, `VertexNotManifold` at the pole, at every scale, and nothing else. The ring torus is clean. The test asserts exactly that.

Evidence: scx-make `round::a_horn_torus_passes_the_check_with_its_pole_on_the_seam`; research 88 "misc port slice 1 as built".

### `draft-boss-over-side-unmerged`

**The pin's draft with a boss over the drafted side returns the body and the boss as two unmerged shells sharing a face.** The cylinder r 20 x 60, its top rim rounded 2, a boss r 2.4 x 4.8 standing on the top's plane at rho 21 (or 22.3), overhanging the side; the side drafted out 3 degrees about the floor. The pin takes the boss off (#25310), drafts, remakes the round and puts the boss back, and returns the two pieces touching over the band of the top they share (87822.857883312 at rho 21), which is no solid.
- The truth: the drafted top's flat runs to rho 21.04, so the boss's underside shares the band of the flat from its foot (rho 18.6, or 19.9) to 21.04 with it, and overhangs the remade round past it (a tangent cusp at the contact arc, a boundary edge). The body is the lean-out cylinder and the boss merged: one solid, its volume the two summed (87822.857883312 at rho 21).
- The pin: by the scx test's record of it (`draft_standing.rs`, row `PF737`), two pieces.
- scx (PF1841, ledger-offset-6 slice 1, ruled 12-07): builds the merged solid, Class::Solid, at the closed form; before PF1841 it refused `BreaksThrough`.

Evidence: scx-offset tests/draft_standing.rs `a_boss_over_the_side_itself_stays_while_the_side_drafts_in`; research 88 "ledger-offset-6 port slice 1 as built".

### `fill-pole-pick-order`

**The pin's crowned general fill of a three-sided hole changes with the order the edges are picked.** `kernel` `picked_loop` starts the loop at the last edge picked, and `geom` `fill_iso` collapses the side before the loop's first corner to a pole there. A crowned pole is not symmetric about the hole, so the same hole and the same settings give a different surface by the order of the picks.
- The truth: one hole and one set of settings give one surface; the order of the picks says only which edges.
- The pin (303f928276, probe on the triangular prism `(0, 0), (10, 0), (0, 10)` 2 mm tall, its top removed, G1 crown 0.25, no guides): the open edges picked in record order make 297.5676665111 mm^3 (the pole at `(10, 0)`); the same picks rotated by two make 279.3433288116 (the pole at `(0, 0)`).
- scx (PF1848, sc-fix14 slice 3): the pole is the loop's first corner, which comes from the body, not the picks; the surface is the pin's with its pole there, 279.3433288115, for every order.

Evidence: scx-surfacing tests/fill.rs `a_triangle_top_crowned_at_g1_is_the_pins_pole_crowned`; research 88 "sc-fix14 port slice 3 as built".

### `setback-corner-depends-on-edge-order`

**The pin's set-back corner of three unequal rounds changes with which edge carries which radius, where a mirror image says it cannot.** The block 10 x 10 x 10 (`make_box` at the origin), its three edges at the corner (10, 10, 10) rounded 1, 2 and 3, one radius each, `Corners::Filled`. Swapping two axes is a mirror image of the block, so every assignment of the three radii to the three edges gives the same solid.
- The truth: one volume for all six assignments.
- The pin (303f928276, probed): 15 faces, 36 edges and 23 vertices every time, but 970.199456566 to 970.199456570 mm^3 where the 3 is on the x edge, and 970.071347238 to 970.071347475 where it is on the y or z edge, 0.128 mm^3 less.
- scx: 970.1994566 to 970.1994569 for every assignment (the fills of the different orders are not one patch, 3.7e-7 apart), the pin's x-edge answer.

Evidence: scx-blend tests/corner.rs `three_unequal_rounds_at_a_corner_set_back_alike_in_any_order`; research 88 "ledger-blend-20 slice 1 as built".

### `fit-empty-ball-where-faces-meet-again`

**The pin's ball fit (`fit_size.rs` `ball_touching`) takes the empty ball at a boundary point where the edge's two faces meet again, and whether it does is left to rounding.** The fit sizes a blend by the balls touching one face at each point of its boundary and the other face's surface; a point lying on both surfaces is touched only by the ball of radius 0. The pin keeps such a point when `h(0) = (q - f) . n' > 0` exactly, so a rounding error of either sign decides it, and a kept point bounds the blend at about 0.
- The truth: on a cylinder of radius `R` sliced by a plane `d` from its axis (the axis on the body's side, `d < R`), a ball on the flat face at its far long edge has its centre at `|c|^2 = R^2 - 2 d rho + rho^2 > (R - rho)^2` for every `rho > 0`: no ball but the empty one touches both there, so that edge bounds no setback. A two-distance fillet `[1, 2]` on the near long edge has room; the faces are not straight in section, which is why it is refused.
- The pin (303f928276, probe by ledger-blend-16): the half cylinder (`d = 0`, radius 5) is refused `NoRoom(RailLeavesFace)` at `check_conic_room`; the cylinder of radius 10 sliced 5 off its axis passes the room check and is refused at its fillet surface. Same geometry, the answer chosen by the sign of a rounding error.
- scx (PF1922, ledger-blend-21 slice 2): `fit::ball_through` reads a point within the body's zone of the other surface as on it (no bound), so all four probe bodies (half cylinders radius 5 and 10, slices at 5 and -5) are refused `ConicNotStraight`; before, scx refused all of them `ConicNoRoom` with a fit of 1e-20 to 4e-15.

Evidence: scx-blend tests/two_distance_conic.rs `two_distance_fillet_refuses_faces_not_straight_in_section`; research 88 "ledger-blend-21 slice 2 as built".

### `spline-prism-top-rim-volume`

**The pin's round of a spline-walled prism's top rim takes off about half the volume it should.** The prism 10 high on the profile `(0, 0)`, `(20, 0)`, `(20, 10)`, a cubic over `(15, 16)` and `(5, 16)` to `(0, 10)`, back to `(0, 0)` (2630 mm^3, its spline wall a NURBS face); its four top-rim edges rounded 1 in one ask, `Corners::Filled`.
- The truth: the profile is convex and the vertical edges stay sharp, so the rounds mitre and the body's section at height `9 + h` is the profile eroded by `1 - sqrt(1 - h^2)`. Integrating the eroded area (Simpson along the cubic's parallel curve, Gauss-Legendre over the height) takes off 13.0991897529, so the body is 2616.9008102471 (converged to 1e-10). A first estimate by Steiner's polynomial gives 2616.90073: it leaves out the curvature terms at the line-cubic corners.
- The pin (303f928276, probe): 10 faces, 24 edges and 16 vertices, 2622.6633666444864. That takes off 7.34 of the 13.10.
- scx: 2616.9008102518, Class::Solid, 4.7e-9 from the truth.

Evidence: scx-blend tests/spline_prism_rim.rs `a_spline_prism_s_top_rim_round_takes_off_the_eroded_profile` (row PF1934).

### `screw-bored-block-volume`

**The pin's screw sweep of a block bored beside the axis is 3.4e-6 over the swept volume.** The block 4 <= x <= 6, -1 <= y <= 1, 0 <= z <= 1 with a bore of radius 0.5 about the upright line through (5, 0), screwed 60 degrees about z rising 1 (`swept_volume`, `Motion::Screw`).
- The truth: on each cylinder of radius `rho` about the axis the body is a set of angles times the height [0, 1], and its sweep is that set moved along the helix's slope, whose area is piecewise linear in the angle, so exact between its breaks. Integrated over `rho` by tanh-sinh quadrature (breaks at 4, 4.5, sqrt 17, 5.5, 6, sqrt 37): 19.0629638783374, stable to 3e-14 between levels. The same integration gives helical milling of a rod 13 pi to 2e-15.
- The pin (303f928276, probe): 19.062967289546, valid. Its rod (13 pi) is right to 1e-14, so the gap is the bore's walls (the pin reads its screw walls through BSpline nets).
- scx: 19.06296387833843, 1e-14 from the truth.

Evidence: scx-make tests/sweep_screw.rs `a_block_bored_beside_the_axis_screwed_has_its_swept_volume` (row PF1939).

### `sphere-quarter-union-inside-out`

**The pin's union of a ball's lower quarter with the same ball's upper half, quarter first, gives a body its own mass refuses.** The ball of radius 8 about (40, 8, 10) (`make_sphere` at the origin, not turned, then moved); its lower quarter is its intersection with the box 20 x 20 x 10 turned -45 degrees about z with its corner at (40, 8, 0) (the wedge between the half-planes at -45 and 45 degrees, z below 10); the upper half is the same ball turned by pi about z intersected with the box from (20, -12, 10) of size 40 x 40 x 10. The quarter's sphere face holds its seam.
- The truth: five quarters of a half ball, 2/3 pi 8^3 x 1.25 = 1340.41286553164 mm^3, one solid.
- The pin (303f928276, probe): the union quarter first answers a body (4 faces, 8 edges, 6 vertices) whose `mass_properties` refuses it ("nonpositive mass or volume"); the other order builds 1340.4128655316454. With the quarter cut from the turned ball (its seam off the quarter) both orders build the truth.
- scx: both orders build one solid of 4 faces and the truth's volume.

Evidence: scx-boolean tests/sphere_run_on.rs `a_quarter_holding_its_own_seam_joins_the_upper_half` (row PF1942).

### `pinched-profile-turned-loses-its-holes`

**The pin's revolve of a profile whose loops touch at a point builds a body that passes its check but leaves the holes out of the volume, and its translate sweep of one along an arc fills the hole.** The WR-591 plate (the 10 x 6 outline and the triangle `(0, 3), (2, 3.5), (2, 2.5)` touching it at `(0, 3)`) and a 10 x 6 plate with two triangles touching each other at `(5, 2)`, revolved a whole turn by `ops::sweep::revolve` (cap on) about a line 5 off the plate, and swept by `sweep_placed`.
- The truth (Pappus, the holes' areas and centroids in closed form): the plate about `x = -5` along y is `2 pi (600 - 19/3)` = 3730.1176773623 mm^3, about `y = -5` along x `2 pi 472` = 2965.6634649888; the two-triangle plate about `x = -5` is 3510.2061916110 and about `y = -5` 2827.4333882308. Along the arc of radius 20 through 0.5 rad (about y), translated, the plate is `59 * 20 sin 0.5` = 565.7221355530.
- The pin (303f928276, probe): every revolve passes `check(CheckLevel::All)`, but at 3769.9111843078 (`2 pi 600`, the outline alone), 3015.9289474462 (`2 pi 480`), 3744.7784430790 and 3028.4953180606; a part turn of the same profiles is refused status 1001; the translate sweep along the arc is 584.8991570971 (`61 * 20 sin 0.5`, the hole added). A plate with the triangle clear of the outline revolves right (3723.8344920551). Along a straight line both plates sweep right (`A l`).
- scx: a pinched region is refused by name, `PlanarError::Pinched` at the pinch, by revolve and by the plain sweep off a straight line; along one straight line the sweep is the extrusion, at `A l`; translated (or by any shape laws) along a smooth open path it is built on the procedural walls with its holes (PF1946), and translated round corners run by run (PF1961: along the L up 6 then on to `(3, 0, 12)` the two-triangle plate 672 = `56 12` as the pin's; the WR-591 plate 708 = `59 12`, the pin's 731.9999999999999): the plate along the arc 565.7221355530 to `1e-6`, the two-triangle plate 536.957.

Evidence: scx-make tests/profile_pinches.rs `a_revolve_refuses_a_pinched_region`, `a_pinched_profile_followed_round_a_corner_is_refused_at_the_pinch`, `a_pinched_profile_sweeps_along_a_straight_line_as_its_extrusion`, `a_pinched_profile_by_laws_along_a_smooth_path_keeps_its_holes`; scx-rig tests/ops.rs `a_pinched_profile_translated_along_an_arc_keeps_its_holes`; research 88 "ledger-surface-9 slice 1 as built" and "slice 2".

### `ball-trimmed-block-deep-inset-refused`

**The pin's solid offset of #25013's body refuses an inward offset from about 4 on, where the inset is a solid.** The 60 x 40 x 25 block `[-30, 30] x [-20, 20] x [0, 25]` intersected with the ball of radius 35.75 about `(0, 0, 12.5)`; every face moved in by `t` with the faces extended (`offset_solid(body, -t, false)`).
- The truth: the body is convex (every edge convex), so the points at least `t` inside it are the block moved in by `t` intersected with the ball of radius `35.75 - t`: `box_ball(30 - t, 20 - t, 12.5 - t, 35.75 - t)` by z-slices, a solid until `t = 12.5` (the slab's height `25 - 2t`), nothing past it.
- The pin (303f928276, probe): builds 3.0 (34882.124100135115, the closed form), 3.2 and 3.5; refuses 4, 4.5, 5, 5.5, 6, 9, 11, 12, 12.4 with status 1001, as it refuses 12.5 and on (empty).
- scx: `offset_faces` (all faces, `Join::Extend`) builds 4, 6 and 12 at the closed form, Class::Solid; past 12.5, `OffsetError::NoSolid`.

Evidence: scx-offset tests/shell_pin_cases.rs `a_block_rounded_by_a_ball_offsets_inward_to_nothing_past_its_inradius` (row PF1947).

### `pin-mitre-drops-a-round`

**The pin's mitred turn of two rounds at a convex corner whose walls are not mirror images can return one round and silently drop the other.** The cube `[-20, 20]^3` intersected with the same cube turned by `Ry(23.72°) Rx(25.13°)` about the origin (12 planes, 30 edges); every two edges meeting at a turn rounded together with `Turn::Mitre`, `r = 2` on both or `r = 2, 1.5`.
- The truth: the body less both rounds' regions. The two regions overlap at the corner only, so the removed volume lies strictly between the larger of the two rounds alone and their sum, and the body has 14 faces (12 planes, 2 cylinders).
- The pin (303f928276, probe): 18 of the 60 equal-radius pairs and 16 of the 2/1.5 pairs build a valid body of 13 faces whose removed volume is one edge's rounded alone to the digit: the second round is dropped with no error. For example the planes (0, 2) and (0, 6) edges: the pin removes 0.481272881, the (0, 6) edge alone; the (0, 2) edge alone removes 2.175780853.
- scx: 14 faces, both rounds, inside the bracket (2.636942484 for the example). The other 42 equal-radius pairs match the pin to 1e-6 mm^3.

Evidence: scx-blend tests/convex_turn_walls.rs (row PF1959, from PR #1 by `@AlexMitchellMus`).

### `torus-end-overflow-moved-edge-refused`

**The pin refuses a cliff overflow past a toroidal end face just past the cliff, and builds it a little further on.** The 10 x 20 x 30 box less the torus of radii 25 and 20 about the upright axis through (5, 56.23), centred at z = 15; its top edge x = 10, z = 30 rounded `r`. Past r = 10 the rail on the top runs off its far edge x = 0, and the round ends on the torus continued (#26204). The end face's edges with the sides x = 0 and x = 10 are spiric sections.
- The truth: the box less the torus's cut less the round's corner section, as the cone case of `cylinder_end_overflow` (the end `y = 56.23 - sqrt(R(z)^2 - (x - 5)^2)`, `R(z) = 25 + sqrt(400 - (z - 15)^2)`), by nested Simpson: 3891.25028045 at r 6, 3681.59389756 at r 9.9, 3534.07181356 at r 12.
- The pin (303f928276, probe): builds r 6, 9.9 and 12 at the truth (3534.0718134059 at r 12); refuses r 10.01, `CreaseTrimNotBuilt(MovedEdgeLeavesGeometry)` in `trim_at_creases`.
- scx: builds all four at the truth to 1e-10 relative, Class::Solid.

Evidence: scx-blend tests/cylinder_end_overflow.rs `an_overflow_past_a_toroidal_end_is_cut_by_the_torus_continued` (ledger-blend-50 slice 2).

### `plane-parameterisation-refused`

**The pin refuses a face moved onto a valid plane when the plane is parametrised other than the face's own.** Three local operations from the pin's own tests, each refused as not sound after `split_edges_at_step_corners_in` splits an edge at a gap end: a 20 cube's top moved to z = 80 on a plane over the unit square at 20 mm a unit (`a_far_top_on_a_unit_square_plane_is_refused_as_not_sound`, whose docs call it a defect of its own); a 60 x 40 x 20 block's top split at x = 30, the piece x < 30 raised 1 on a plane in another frame (`a_coplanar_neighbour_raised_off_its_twin_is_refused_as_not_sound`); a 10 cube's top moved onto the plane through (0, 0, 11) tilted 2 degrees about x, its frame a quarter turn from the face's (`a_quarter_turned_top_is_refused_typed_not_a_port_invariant`).
- The truth: each is a valid solid. 20 * 20 * 80 = 32000; 60 * 40 * 20 + 30 * 40 = 49200 (8 faces, a step); 10 * 10 * (11 + 5 tan 2 deg) = 1117.4603847.
- The pin (303f928276, instrumented probe by ledger-offset-29): refuses all three, `Unsound`.
- scx: builds each at the truth to 1e-9, Class::Solid, with no gap-end split. An scx plane is its frame only.

Evidence: scx-local tests/replace.rs `the_pins_step_corner_split_cases_build_at_their_closed_forms` (ledger-nurbs-1 slice 2).

### `equal-chamfer-distance-held-at-one-station`

**An equal chamfer of distance d holds d only at one station of an edge whose wedge varies, in solidcore and in scx alike (row PF1992, tier X).** Both make the chamfer the chord of one constant ball, whose offset is read at the middle of the edge's parameter interval (the pin's `prepare_sized_offsets`; scx's `chain::measure_chain`). The pin's own note says so: "with fixed offsets on a curved face, the sizes hold where the wedge was measured".
- The case: pt-3f7ae0dd18cfc3ea, an r 3 boss whose top is cut 30 degrees, with a slot at x 2..2.6, chamfered on its rim. The wedge runs from 60 to 120 degrees along the rim, so the setback runs from about 1.73 to 0.59 ball radii and equals d only at the middle.
- The truth: an equal chamfer keeps the setback d on both faces at every station, with a ball radius that varies along the edge.
- The pin: constant offsets read at its edge's middle (200.07 degrees round the rim).
- scx: the same definition, read at its exact ellipse's middle (200.905 degrees). For one ball the two kernels build the same chamfer: the volumes agree to 5e-11 (`scx-difftest t_chamfer_fits`). The distance each names for a fit differs only because the stations differ: 0.8266356 in scx, 0.8324581 in the pin.
- Two distances, one open link (row PF5606): the tilted-top block (20 x 20 x 10, its upright edge at (20, 20) rounded 5, its top z = 10 - y tan 20 deg), the arc on the round alone chamfered 1 on the top and 0.8 on the round; the wedge runs from 90 to 110 degrees. Both kernels take the offsets at the edge's middle (103.995 degrees): the setbacks run from 1.230 / 1.074 at the x = 20 end to 0.918 / 0.695 at the y = 20 end. Derived (sections swept along the edge, `tests/two_distance_rim.rs`): 3.308149130 removed; scx 3.308149129; the pin (ca90a33b45) 3.308214822, its foot on the round a fit up to 3.5e-5 inside the round (1 / 1: 4.155103074, scx 4.155103072, pin 4.155178048). Held at every station (D59) the arc removes 2.985947355 (1 / 1: 3.746597366), 10.8% less. The same arc in the run x = 20, arc, y = 20 is held (its planar wedges conflict, PF5145).
- Accepted for parity (coordinator, 12-07). The keep-d chamfer is post-parity work, PF1992.

### `turned-top-over-tangent-boss-refused`

**The pin refuses to turn a block's top over a boss tangent inside the block's side, though the result is a valid solid.** A block `20 x 20 x 10` united with a boss r 5 at (15, 10), z 0..15, tangent inside the side x = 20 along x = 20, y = 10; the top replaced by the plane through (0, 0, 10) turned `t` about x (`scx_local::replace_faces`, the pin's `local_operation`).
- The truth: the block under the plane and the boss above it, `4000 + 4000 tan t + 25 pi (5 - 10 tan t)` while the plane stays under the boss top: 4673.9403 at 5 degrees, 4111.4579 at -5, 4448.8102 at 1. The vertex at the tangent line stays one vertex, where the turned top meets both walls.
- The pin (303f928276, probe): refuses all three, `SplitAtEdgeEnd` at plus and minus 5 degrees and `EdgeVanishes` at 1. Its `split_moved_face_pinches` keeps the touch but the walls through it are tangent (the same outward normal), so their offsets never part.
- scx: builds all three at the truth to 1e-9 (PF1978). Main refused 5 (`LoopsUnchecked`) and gave a defect at 1. At 20 degrees the plane passes over the boss top: `turned-top-past-boss-top-refused`.

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_top_turned_over_a_boss_tangent_inside_its_side_keeps_their_vertex` (ledger-brep-3 slice 1, landed by ledger-local-1).

### `turned-top-past-boss-top-refused`

**The pin refuses to turn a block's top past the top of a boss standing on it, though the result is a valid solid.** A block `20 x 20 x 10` united with a boss r 5, z 0..15, at (15, 10) (tangent inside the side x = 20) or at (14, 10); the top replaced by the plane through (0, 0, 10) turned 20 degrees about x (`scx_local::replace_faces`, the pin's `local_operation`). The plane rises past the boss top for y > 5 / tan t = 13.74, so the boss wall's foot crosses its top rim twice.
- The truth: the block under the plane and the boss above it up to where the plane meets its top. With `s = y - 10` and `s0 = 5 / tan t - 10`, the volume is `4000 + 4000 tan t + (5 - 10 tan t) (s0 sqrt(25 - s0^2) + 25 asin(s0 / 5) + 25 pi / 2) + (2/3) tan t (25 - s0^2)^(3/2)` = 5563.788, the same for both boss positions (the boss stays inside the block's footprint). Simpson across the disk agrees to 1e-4. The wall is cut between the two crossings, where the turned top and the boss top meet along a chord.
- The pin (303f928276): refuses it, `LoopsCross` from `resolve_crossing_loops_of_face` (its local operation does not cut a curved face's loop that crosses itself).
- scx: builds a Solid with 8 faces and 12 vertices at the truth to 1e-9 (PF1998, `scx_local::crossing::itself`). Main once built a Solid of 5562.718 (wrong), then refused it `LoopCrossesItself` (PF1981).

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_top_turned_past_a_tangent_boss_top_cuts_the_wall_where_its_loop_crosses`; scx-local tests/replace.rs `a_top_tilted_past_a_boss_top_cuts_the_wall_where_its_loop_crosses` (ledger-local-2 slice 1).

### `oblique-four-edge-round-refused`

**The pin refuses four rounds on a box cut by an oblique box from r 1.5, though they roll clear of each other (row PF1985, NodeCraft, PR #1 d576c6e8c).** The body is a box `[-20, 20]^3` intersected with the same box turned `Rz(-40.889684781257) Ry(49.3461521149458)` degrees. Its edges on planes (3, 10), (4, 9), (1, 7) and (4, 7) are rounded together with radius r.
- The truth: each round is the ball rolled between its edge's two planes. At every mesh point off the twelve planes, the point lies within 1e-6 of a round's cylinder (r from the line of the two planes shifted in by r, on the edge's side). Along every edge, 2 r clear of its ends, no point lies in another round's removed region. This holds at r 1, 1.4, 1.5, 1.81, 1.82 and 2. The result is a sound solid under the full check. At r 1 and 1.4, where the pin builds, the volume matches the pin's to 1e-8 (7.588674233 and 14.952887500 removed).
- The pin (303f928276, probe): refuses r 1.5 to 1.81 with `BlendFailed` 1001 ("a blend past its faces does not sew into the body along its creases and rails"), r 1.82 with `NoRoom`, and r 2 with `TooLarge { 1.8153684597, BandsOverlap }`.
- scx: builds every size, 16 faces (17.186465504 removed at 1.5, 25.110691532 at 1.81, 30.715117334 at 2). It refused from r 1.5 (`Unrolled { Cap }`) until PF1966's oblique tee (LB51-1).
- Under Suspected: the truth is a pointwise check of the built surface, not a closed form of the volume.

Evidence: scx-blend tests/convex_turn_walls.rs `the_oblique_four_edge_round_builds_past_the_pins_sizes` (ledger-blend-55 slice 3).

### `slanted-rim-notch-shell-refused`

**The pin refuses to shell a cylinder whose rim is notched at a slant, or whose tilted top is notched by a ball, once the offset passes (or nears) the point where the notch's lens goes.** Two families (rows PF2001 and ledger-offset-37 slice 1):
- The cylinder of radius 10 and height 20 less the cylinder of radius 4 whose axis runs through `(-12, 0, 22)` along `(0, -sin a, cos a)`, shelled closed by `d`. The pin (303f928276, probe) builds to `d = 3.5` and refuses from 4: at `a = 60°` `EdgeVanishes` at 4 and 5, `LoopGapUncertified` at 6; at `a = 70°` `LoopGapUncertified` at 4, 5 and 6. (At 80° it builds every depth.)
- The cylinder of radius 10 about `z` from `z = 0`, cut by the plane through `(0, 0, 20)` tilted 20° about `y`, less the ball of radius 4 about `(-13, 0, 24)`, shelled closed. The pin builds 1 and 2 and refuses 2.5, 3, 3.5, 4 and 5, `LoopGapUncertified`; with a cylinder or a cone notch in the same place it builds every depth.
- The frustum of radius `10 - z/20` from `z = 0`, cut by the same tilted plane, less the ball of radius 4 about `(-12, 0, 23)` (ledger-offset-37 slice 3), shelled closed. The pin builds 1, 2 and 2.5 and refuses 3, 3.5, 4 and 5 (`LoopGapUncertified`, face 1), past the event between 2.5 and 3; it builds the cylinder and cone notches there at every depth.
- The truth: shelling closed by `d` takes away the body's inward offset, which is the moved (eroded) cylinder less the notch grown by `d` (the points at least `d` from the notch); built independently with the booleans at every depth, and past the event, where the grown notch misses the moved body, the moved body alone in closed form (`pi (10 - d)^2 (20 - 2d)` for the first family). The lens goes at `d ≈ 5.0869` (60°) and `d ≈ 3.9105` (70°), and between 2 and 2.5 for the ball.
- scx: builds every refused depth to the truth to 1e-9, Class::Solid (60°: 4, 4.5, 4.9, 5 to 5.086 just short of the event, 5.5, 6; 70°: 3.85, 3.9, 4, 5, 6; ball: 2.5 to 5). Just short of the 60° event scx refused typed (`TopologyChanges`) until PF2011 (ledger-offset-37 slice 2).

Evidence: scx-offset tests/offset_topology.rs `a_rim_notched_at_60_and_70_degrees_shelled_past_its_offset_goes`, `a_rim_meeting_its_top_in_an_ellipse_notched_shelled_past_its_offset_goes`, `a_frustum_meeting_its_top_in_an_ellipse_notched_shelled_past_its_offset_goes` (the frustum's ball: scx builds 3, 3.5 and 5 to the truth, Solid).

### `turned-top-offset-past-boss-top-refused`

**The pin refuses to offset a turned top past the top of a boss standing on it, though the result is a valid solid.** The block and boss at (14, 10) of `turned-top-past-boss-top-refused`, the top first turned 10 degrees (both kernels build that), then offset `d` along its normal (`scx_offset::offset_faces`, `Join::Extend`; the pin's `local_operation` with the offset plane). At `d = 3` the plane `z = c + y tan 10 deg`, `c = 10 + 3 / cos 10 deg`, rises past the boss top for y > 11.07, so the boss wall's loop crosses itself.
- The truth: the block under the plane and the boss above it. With `t = tan 10 deg`, `A = 15 - c - 10 t`, `s0 = A / t`, `r0 = sqrt(25 - s0^2)`: `400 c + 4000 t + A (s0 r0 + 25 asin(s0 / 5) + 25 pi / 2) + (2/3) t r0^3` = 5947.0172466.
- The pin (303f928276, probe by ledger-local-3): refuses it, `LoopsCross { SharesEdge }`. At `d = 1`, where the plane stays under the boss top, both build 5285.9393429.
- scx: builds a Solid with 8 faces and 12 vertices at the truth to 1e-9 (PF1998's cut on the offset's route, ledger-local-3 slice 1). Main refused it `TopologyChanges`.

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_turned_top_offset_past_a_boss_top_cuts_the_wall_where_its_loop_crosses`.

### `side-drafted-past-boss-end-refused`

**The pin refuses to draft a side past the end of a boss standing on it, though the result is a valid solid.** A block `20 x 20 x 10` united with a boss r 4 along +x on its side x = 20 (centre (20, 10, 5), out to x = 23); the side drafted about the floor (pull +z) to lean out `a` degrees, onto the plane `x = 20 + z tan a` (`scx_local::draft_faces`; the pin's draft, its local operation with the drafted plane). At 20 and 30 degrees the plane passes the boss's end for z > 8.24 and z > 5.20, so the boss wall's loop crosses itself.
- The truth: the leant block and the boss past the plane. With `t = tan a`, `A = 3 - 5 t`, `s0 = A / t`, `r0 = sqrt(16 - s0^2)`: `4000 + 1000 t + A (s0 r0 + 16 asin(s0 / 4) + 8 pi) + (2/3) t r0^3` = 4423.5596042 at 20 degrees, 4604.9189680 at 30. At 10 degrees, where the plane stays inside the boss's end, both kernels build 4282.8076243.
- The pin (303f928276, probe by ledger-local-3): refuses 20 and 30, `LoopsCross { SharesEdge }`, wherever the boss cylinder's seam lies.
- scx: builds both as Solids with 8 faces and 12 vertices at the truth to 1e-9, through the draft and through `replace_faces` with the same plane (ledger-local-3 slice 1). Main refused the draft `LoopCrossesItself`. With the boss's seam inside the region past the end, scx builds the same (the seam turned clear of it first, PF2012, ledger-local-3 slice 2); before, it refused `GapDoesNotClose`.

Evidence: scx-offset tests/pin_move_pm1_8c.rs `a_side_drafted_past_a_boss_end_cuts_the_wall_where_its_loop_crosses`, `a_side_leant_past_a_boss_end_over_its_seam_builds_as_with_the_seam_below`.

### `g2-block-shell-inside-its-curvature-refused`

**A convex block rounded G2 and r1 along its top, shelled inward by 1.5, is refused `Collapses`, though no face's least radius of curvature is under 1.5.** The block `30 x 20 x 10`, its front top edge rounded G2 (the pin's `Blend::Curvature`, size 4), then its other top edges r1, shelled closed inward by `t` (rows PF2002, ledger-offset-39 slice 2).
- The truth: the body is convex, so shelling it by `t` takes away its inner parallel body, the points at least `t` inside, which is a solid wherever `t` is under every face's least radius of curvature; here the G2 face's, about 2.41, is the least, and the r1 rounds collapse to edges. No closed form or independent volume yet: scx's cavity at 1.5 less its cavity at 2 lies between the inner block's areas swept over 0.5 without and with the rounds (600 to 767 mm^3), which is all that is checked.
- The pin (303f928276, probe by ledger-offset-36): t 2 builds (cavity 2473.3334963843072); t 1.5 refuses `Collapses`; t 3 refuses `WallFolds` (past 2.41, as scx).
- scx: builds t 1.5 as a Solid within that bound, and t 2 at the pin's cavity to 1.4e-9.

Evidence: scx-offset tests/offset_drop.rs `a_g2_front_block_shells_inward_on_the_g2_round_s_net`.

### `valley-top-over-boss-refused`

**The pin refuses to replace a block's top by a valley cylinder under the top of a boss standing on it, though the result is a valid solid.** The block `20 x 20 x 10` with the boss r 5 at (14, 10) from z 0 to 15 of `turned-top-past-boss-top-refused`, its top (z = 10) replaced by the cylinder of radius 12 along x through (., 10, 25.5) (`scx_local::replace_faces`; the pin's `local_operation` with the cylinder). The valley's lower half `z = 25.5 - sqrt(144 - (y - 10)^2)` runs from 13.5 under the boss to 18.87 at the block's sides, and stays under the boss top across the boss, so the boss wall keeps one foot curve and nothing crosses.
- The truth: the block under the valley and the boss over it. With `s = y - 10`: `20 (20 * 25.5 - int_-10^10 sqrt(144 - s^2) ds) + int_-5^5 2 sqrt(25 - s^2) (sqrt(144 - s^2) - 10.5) ds` = 6133.1177 (the first in closed form, the second by Simpson in `s = 5 sin a`).
- The pin (303f928276, probe by ledger-local-4): refuses it, `SplitAtEdgeEnd` (offset step_gaps, at (15, 10, 10)), with the cylinder either way round. Raised to axis height 26.2 it refuses the same; at 27, where the valley passes the boss top, `LoopsCross { Unmerged }`. With the axis along y, or the boss seam turned 30 or 45 degrees, it refuses `LoopGapUncertified` or `Unsound`.
- scx: builds a Solid with 8 faces at the truth to 1e-9, with the cylinder either way round.

Evidence: scx-local tests/replace.rs `a_valley_top_over_a_boss_builds_to_its_closed_form`.

### `cone-pieces-offset-refused`

**The pin refuses to move a piece of a cone split along its rulings or by an arc about its axis, though the result is a valid solid.** A cone r5 -> r2 over height 10 (`make_cone`) imprinted with the block `x > 0` (its side split into a half and two quarters along rulings, its disks into halves), or with the block `x > 0, z > 5` (a notch cut off its side: two quarters and the rest, the top in halves); each face moved by +-1 (the pin's `offset_faces`; `scx_offset` move of one face).
- The truth: each piece's moved cone meets the step walls between it and the pieces that stay, the plane strips through the axis at the rulings and the cone of normal lines at the arc, exact. By Pappus over the meridian polygon (the side's line carried along the unit normal `(1, 0.3) / sqrt(1.09)`): split along rulings, side quarter 474.366467850 / 359.569302046, half 540.325890732 / 310.731559125, bottom halves 450.080271517 / 371.446207397, top halves 413.794876368 / 401.134257974; notched, the rest 620.548797047 / 250.929005059, quarters 434.255014692 / 389.470579079, bottom 491.753498066 / 334.485369828.
- The pin (303f928276, probe by ledger-offset-41): builds only the bottom halves moved out (450.080271517) and the notched cone's bottom (as the truth); refuses the other 22 `Unsound { NotManifoldSolid }`. It builds the same splits of a cylinder.
- scx: builds all 26 as Solids at the truth to 1e-9 (ledger-offset-41 slice 4); before that slice it refused the cone-piece moves.

Evidence: scx-offset tests/offset_step_walls.rs `steps_between_pieces_of_a_cone_split_along_rulings_are_built`, `steps_of_a_notched_cone_are_built`.

### `feature-body-skipped-after-base-extension`

**When a feature's base and its own body are both rebuilt by `ExtendSurface`, the pin never builds the feature's own body: it is left open, with no volume.** The feature executive (`blend/feature_executive.rs`) keeps one `tried_ext_surf` flag per loop. The base's extended-surface build sets it, and `build_patch` then skips the feature side's extended build as "known to fail", though that build runs on the other B-rep with other faces. The input: a disc of radius 4 or 6 from z -5 to 0, with a dome (the ball of radius sqrt 10 about (0, 0, -1), joined) or a dimple (the same ball about (0, 0, 1), subtracted) as its feature, rebuilt (ExtendSurface, ExtendSurface).
- The truth: the feature's own sphere face, run on past its rim, closes the whole ball, 4/3 pi 10^1.5 = 132.4611769. The pin gives exactly that when the base is capped instead (PlanarCap, ExtendSurface).
- The pin (303f928276, probe by ledger-local-5): the feature B-rep is the one face, volume 0, for both the dome and the dimple. With the base FromOtherBrep it is the same, though that base is built from the feature's own extended patch.
- scx: `FeatureBody::Extended` builds the ball whatever the base's rebuild (`scx_local::separate`): the dome's as material it stood out with, the dimple's as the hollow it was cut from.

Evidence: scx-local tests/defeature.rs `a_dome_s_own_body_is_the_ball_its_sphere_closes`, `a_dimple_s_own_patch_closes_the_ball_it_was_cut_from`.

### `concave-nxn-curved-fill-lopsided`

**On a curved face the pin fills two of four mirror-image concave N x N corners differently, and the difference does not vanish as the face flattens.** `box_diff_cyl` (the 10 mm cube about the origin less the 2.5 mm half-pipe along `x` in its `+y` side, `x` from -2.5 to 2.5) with that side the cylinder about `z` of radius `RR` through `y = 5` at `x = 0`, every edge rounded 1.0. Each of the pocket's four corners on the cylinder is a concave N x N corner whose rails leave past the vertex, filled by `corner_blend_4` with its side on the face from `calc_rail_rail_interpolation_with_solvers` (built in the face's `(u, v)` and lifted by a fit).
- The truth: the input is symmetric in the planes `x = 0` and `z = 0`, so the rounded body is too, and its four quarters (the body cut by those planes) have one volume. As `RR` grows the body tends to the plane-sided one.
- The pin (303f928276, probe by ledger-blend-75, with and without the SolidCraft fixes): the quarters at `x z > 0` are larger than those at `x z < 0`, by 0.1765 mm^3 each at `RR` 20 (226.856790 and 226.680256), 0.1286 at 40, 0.1028 at 200, 0.1023 at 1000; the corner faces' areas differ the same way (4.81 and 5.30 at `RR` 20, 3.84 and 4.25 at 1000). On the plane all four quarters agree (231.487288 without the fixes). The whole volumes are 907.074064158101 at `RR` 20 and 925.501623525530 at 1000 (925.386776230556 without the fixes), so as the face flattens the pin's body stays about 0.2 mm^3 (two quarters at 0.10) short of the body its larger quarters make, and jumps to the plane's at the plane. With the fixes the plane body is lopsided too (corner faces 3.33 and 3.83).
- scx (row `PF2059`, ledger-blend-75 slice 1): builds every case with four equal quarters (to 12 digits at `RR` 20 and on the plane; 6e-6 relative at 1000) that tend to the plane's as `RR` grows. Against four times the pin's larger quarter it is 1.43e-4 over at `RR` 20, shrinking to the plane's 2.2e-5 (fill interiors differ: scx builds the side in a chart of the face, the pin lifts a curve fitted in the face's parameters).

Evidence: pin probe (the body cut into quarters by booleans with boxes) and `scx-difftest t_blend_replay::a_concave_nxn_corner_with_a_rail_leaving_past_it_on_a_cylinder_takes_the_pins_fill` (research 88, "ledger-blend-75 slice 1 as built").

### `concave-nxn-fitted-t-fill-seam`

**On a twisted sweep the pin's concave N x N fill meets its neighbours with a seam of up to 0.34 degrees, where an exact G1 fill exists.** The block `[-5, 15] x [-5, 5]^2` cut by the square `x` in `[-10, 5]`, `y` in `[-8, 8]` swept up `z` by 12 with twist 0.1, less the L-step; `K` rounded 0.3 or 1.0, the rest 0.5 (row PF2526).
- The truth: the three rounds and `T` are smooth, and a corner face G1 to all four sides exists. scx's exact fill on `T`'s quintic window image (row PF2526) meets every side within 5.9e-13 rad (`K` 0.3) and 2.2e-13 rad (`K` 1.0).
- The pin's fill (`corner_blend_4` with mean twists, then WR-547's tangency at stations), as scx ports it (`pin_fill`, `tangent_to_sides`) on the same sides: the largest normal angle along the sides is 5.9e-3 rad (0.34 degrees) at `K` 0.3 and 2.2e-4 rad at `K` 1.0. The pin's own body was not measured face by face. It builds `K` 0.3 at 898.330385663955 (valid by its check), and its `K` 1.0 body (899.349563507793) fails its own check.
- scx: the exact fill, not the pin's: 898.332144504794 at `K` 0.3 (2.0e-6 relative over the pin's) and 899.330444761876 at `K` 1.0, both clean.

- `PT67h` on the same block, every edge rounded 1.0 or 1.5 (row PF2527, measured on the pin's own bodies, probe at ba1011fe0d): the pin builds 880.391891145404 and 851.851713991602 (valid by its check). Its corner face at `K` x `T` meets a neighbour at up to 4.4e-4 rad (1.0) and 2.7e-4 rad (1.5), read along the face's boundary. scx's fill there is G1 within 3.4e-11 and 9.0e-11 rad and builds 880.408893623753 and 851.633091183988. Each body was split, by its own kernel's boolean, into six boxes of side 4 about `T`'s corners plus the rest. The two bodies agree within 7e-11 in every box (the rest within 4e-10) except the `K` x `T` corner box, which holds the whole gap (r 1.0: 23.323611 against 23.306609; r 1.5: 22.753727 against 22.972350). Every round on `T` passes a rolling-ball check (its centre `r` from the true twisted wall and from the plane) within 2.2e-11 (scx) and 2.4e-11 (pin). The unblended body is 904.7703198889028 in closed form: scx 904.770319888902, the pin 904.770319887825 (its B-spline `T`). The corner's side on `T` is the rail-rail interpolant in `T`'s own parameters, and the kernels parametrise `T` differently, so the fills cover different parts of `T` (face area 7.76 in scx against 7.39 in the pin at 1.5). A corner fill has no unique truth, so the volume gap is not a pin error. The kink is.

Evidence: `scx-difftest t_blend_replay::pf2526_a_concave_nxn_corner_on_a_twisted_sweep_face_at_k_0_3_builds`, `pf2527_the_pt67h_fill_on_a_twisted_sweep_face_builds` and `corner_seam_angle` (research 88, "blend-twist-corner-1 slice 1 as built" and "blend-twist-corner-2 slice 1 as built").

### `mx-compose-unsorted-cuts`

**The pin's `sm_MxCompose` hands `refine` the parameters where a curve crosses the surface's patch breaks unsorted, so a curve crossing more than one break keeps only some of its cuts, and a piece is read in one patch past that patch's edge.** `compose` collects the crossings level by level (each `u` break in turn, then each `v` break). `refine` walks its breaks in order and skips any break at or before the last one it cut. A curve running down `u`, or crossing both a `u` and a `v` break, loses every cut that comes after a larger one.
- The truth: `S(pc(t))` is exact on every piece only when each piece lies in one patch.
- Found on the twisted-sweep L-step with `PT67h` at 1.5 (row PF2527). The corner's side on `T` runs down `u` across three knots of `T`'s window image. One cut was kept, and the side ended 7.7e-5 off its mate, so the corner refused (`SideLeavesTangentPlane`). The pin's own sides on a B-spline `T` go through the same routine, so it can reach it too. No pin case is known to.
- scx sorts the cuts before `refine` (`scx_blend::mixed::algebra::compose`). Its unit test is `compose_cuts_a_side_at_every_break_it_crosses`.
- Fixed in the pin at #33900 (pin 5f720d856c): `compose` sorts and dedups the cuts before `refine`, as scx does; its test `compose_splits_at_every_crossing_in_order` is ported beside scx's.

### `kraw-nan-row-dropped`

**The pin's Krawczyk contraction drops a row of `C` with a NaN end, so its norm `q` can read below 1 and a box be proved that nothing bounds.** `contraction` (the fork's `sm_GnEncloseOver` order) takes `q = max_i sum_j |C_ij|` with `cmax`, which like `std::max` keeps a NaN only on its left: a NaN row met after a finite one, or an entry whose high end only is NaN (through `Ivl::mag`), is lost. A latent proof hole: no geometry case is known to reach it (over `Ivl` a NaN Jacobian entry widens its entry of `C` to the whole line), but the pin's recorded difftest inputs do, 320 of `kz_operator`'s and `kz_taylor`'s (a caller-built `C`, a Taylor model's range).
- The truth: a row with a NaN end has no bound, so `q` is unknown and the contraction proves nothing.
- The pin: `q` is the largest finite row; the NaN row is dropped.
- scx: `q` is NaN once any row is (`mag_or_nan`, `worst`), and a NaN `q` fails every `q < 1` test (PF2066, research 88, "ledger-ssi-20 slice 2 as built").

Evidence: `scx_algo::krawczyk::tests::an_unbounded_entry_proves_no_contraction`; scx-difftest t_kraw `operator_better` and `taylor_better` label each recorded input where scx's norm is the NaN and the rest is the pin's to the bit.

## Fixed in solidcore

Found by us or held by our tests, and fixed at or before the current pin. Kept so that nobody files them again.

| What went wrong | Fixed by | Evidence |
|---|---|---|
| The validity check and the inner-shell test of one body gave different answers on repeated calls | #20942 | [a1-random-draws](research/issues-as-filed/a1-random-draws.md) |
| Cached edge and vertex gaps were stale after a scale or a change of interval | #20945 | [a2-gap-memos](research/issues-as-filed/a2-gap-memos-v2.md) |
| Scaling one body changed another's size estimate | #20944 | [a3-model-size](research/issues-as-filed/a3-model-size.md) |
| A validity check changed the body it checked | #21494 | [c3-check-writes](research/issues-as-filed/c3-check-writes-v2.md) |
| A cylinder sunk 1e-6 into a box's face made an invalid union | #21193 | [d-near-tangent-union](research/issues-as-filed/d-near-tangent-union.md) |
| The tight box of a body with offset faces was 10 to 13 mm too tall | #22076 | [h-tight-box-offset-face](research/issues-as-filed/h-tight-box-offset-face.md) |
| A spline exported for an offset face was up to 21 times its tolerance away | #22180 | [i-offset-export](research/issues-as-filed/i-offset-export-out-of-tolerance.md) |
| A vertex on a tangent-field edge got a tolerance of twice its distance from the origin | #22387 | [l-tangent-field-gap](research/issues-as-filed/l-tangent-field-gap.md) |
| A cubic with a discriminant near zero lost crossings | #22595 | research 71 |
| A capsule opened at its dome, when the dome is one face, shelled wrong | #25032 | research 74 §90 |
| A cone united with a rod turned -1e-5 on its ruling through both its ends, cut 1e-3 or 2e-3 off the ruling away from the touch, gave no body (truth: the cone and rod past the cut) | by 1dd23931a8, not bisected (now refused `LoopLeftOpen`) | research 88, "PF3945 + PF3976 as built" |
| Joining two surfaces whose knots across the joint differed moved the second one off itself | #33811 | scx-nurbs-surface `knot_removal.rs` `a_join_keeps_both_pieces_when_their_knots_across_differ`; research 88, "surface port slice 3 as built" |

The fixes were checked only as being in the pin's history. Our own reproductions of the `issues-as-filed` ones have not been run again.

## Looked at and not bugs

- `boxes-a-hair-apart-difference-empty` (retired 12-12): solidcore's empty difference of two boxes a hair apart (brep-conformance `near-coincident-boxes-` c9bc, dbdf, b2a6, fc7e) loses a slab thinner than the resolution, and under Brett's 12-12 ruling that slab is gone: scx answers empty too, named and recorded over the slab's closed form. solidcore only fails to say so. A slab at the resolution itself (c9bc's b - a, 1e-5) stays refused (`crates/scx-boolean/tests/boxes_a_hair_apart.rs`; research 88, "PF3173 thin-res-2 as built").
- `sub-resolution-lump-refused-where-the-pin-empties` (retired 12-12): solidcore's empty intersection of the WR-614 strip cubes, a wedge no thicker than `d` (1.2e-6 to 1e-5), is right under the 12-12 ruling wherever the wedge is under the resolution; scx answers empty, named and recorded over the wedge, where its pieces' offset is proved under the zone (a recorded accuracy does not widen the resolution; thin-review-2), and refuses `ThinnerThanResolution` where it is not (the variant with straight NURBS edges, whose pieces are read as lone pieces). Open: at `d` = 1e-5, the zone itself, scx still answers empty; a refusal is owed there, as for the boxes' slab at the zone (`crates/scx-boolean/tests/strip_cubes.rs`; research 88, "PF3173 thin-res-2 as built", "PF3319 thin-res-3 as built").
- `crossing-rounds-mitred`: solidcore mitres two neighbouring rounds whose rails cross past their edges' free ends (#23105, SolidCraft #22798: 59677.6979 on all four top edges of the sphere-trimmed block at radius 2), and that is right: it is the block less both rounds' removal regions, the closed form. scx refused them until PF1597; it now builds them in turns as solidcore does, at the closed form (`crates/scx-blend/tests/pin_move_pm1_3cbd.rs`; research 88, "blend-split-d port slice 1 as built").
- `12342-round-wall-and-ledge-edges-r5-refused`: solidcore's 9242.426134804868 is right. The case's closed form and a separate integration both agree. scx builds it since PF899b, at the same volume (research 88, "PF899b as built").
- `3850-hole-through-wall-after-cross-cut`: solidcore's 32502.304465986 is right. The truth recorded with the case, 32502.3067, was 2.2e-3 too high.
- `cone-side-broken-by-a-hole-shell-in-2-open-bottom`: the replay's truth was wrong and has been corrected (research 75).
- `23831-chamfer-chain-folds-onto-a-step-over-a-cove`: solidcore's 33218.773340 is right by its stated definition, offsets held along the edge, which gives 33218.7733397 by a separate integration. The figure recorded with the case, 33218.622695, uses another definition (research 88, "The 23831 chamfer over the cove").
- `21687-insert-intersect-chamfered-block-corner`: solidcore meets the closed form.
- `concave-nxn-ring-corner-below-torus`: the pin's plane-`T` concave N x N corners where a ball rolls round an upright round's cylinder are the exact ring torus, as scx's are since row PF2253. A face-level probe at pin ba1011fe0d (row PF2308) built the four concave N x N bodies of `t_blend_replay` (`a_concave_nxn_corner_{on_a_curved_face,on_a_sphere,on_a_nurbs_face}_takes_the_pins_route`, `K` 0.3 and 1.0, the recorded volumes to 1e-12). Each has two such corners, on the faces `y = 5` and `z = 5` (not four). Each corner face is a rational spline whose points on a 41 x 41 grid of its domain lie within 2.1e-15 of the torus (major 1, minor 0.5, about the upright's axis). scx's corners are the same two tori. So the 8.9e-3 to 1.3e-2 by which the pin's bodies sit under scx's at `K` 1.0 (the `Own` rows) comes from the curved-`T` corner (row PF1712), not from these corners (research 88, "repin-group-9 slice 1 as built").
- `pin-fixture-operands-fail-full`: some operands the pin's own tests start from fail scx's Full check as given, so a result carries the fault where the operation never touched it. This is a fixture issue, not a fault of the operation. The `fillets_pin_tests` input of `pt-a0537c98ef42b37e` records every edge at accuracy 0.01, the ratio limit (`WideEdge`). The converted `fillet1019` part has a stored `Radius` curve fault on edges 4 and 5 and a `Sharp` trim on edge 4 (faces 1 and 8). The difftest suites read such a result less what it inherits from the operand (`scx_rig::check::inherited`, PF2140, PF2144, ruled 12-06; research 88, "check-fails-1 slice 3 as built").

### `edge-roll-curved-end-refused`

**The pin refuses a concave round that rolls on a sharp top edge when its strip ends on a cone or a sphere, though it builds the same round ending on cylinders.** A ring `13 <= rho <= 14` with drafted walls (cones `rho = 14 - z/5`, `rho = 13 + z/5`) and a radial tab 1 high on its top, the tab's foot edge rounded 1.02, 1.25 or 2; and a rib 2 wide, 1 high on a plate, both cut to the ball of radius 10, its foot edge rounded 1.25 or 2. The pin refuses all five (`TooLarge`, `RailLeavesFace`, naming 0.99; probe at 303f928276).
- The truth: the ball rolls from the floor onto the tab's or rib's top edge, as with cylinder ends. The round adds the section `P F Q` less the ball's segment, and each line along the edge crosses the body between the end surfaces: drafted ring 0.2028187763, 0.2765622427, 0.4475091301; ball 6.1037269359, 9.9610568802 (quadrature over the arc, closed form along the edge).
- The pin: refused.
- scx: builds each round at the truth to 1e-9 (edge_contact tests, ledger-blend-34 slice 1). Main refused them too (`Unrolled`, `Concave`).

### `torus-rim-notch-shell-refused`

**The pin refuses to shell a torus cut flat and notched on its sharp rim once the offset nears the notch's event, though the shell is a valid solid.** The torus of major radius 20 and minor radius 5 about `z`, less the half-space above `z = 3`, notched on the rim by the ball of radius 2 about `(24, 0, 3)` (ledger-offset-42 slice 1), shelled closed by `d`. The pin (303f928276, probe) builds 0.25 to 0.9 and refuses from 1 (`EdgeVanishes` at 1, `LoopGapUncertified` from 1.5); the same rim notched by the cylinder of radius 2 along `y` refuses from 1 too (`EdgeVanishes`, then `NotManifoldSolid`).
- The truth: the shell takes away the body's inward offset, the torus of minor radius `5 - d` below `z = 3 - d` less the ball of radius `2 + d`; at `d = 1` its volume left is 3384.2519 (Gauss-Legendre over the torus's section, the ball's angular share in closed form; 80 and 320 panels agree to 4e-4).
- scx: builds the ball's `d = 1` at 3384.25186, Class::Solid (as main did); refuses 1.25 on (`EndsPassed`) and the cylinder's from 1 (`TopologyChanges`, then `SeamPassed`), where the pin refuses too.

Evidence: scx-difftest t_offset_inputs `lenses_on_a_torus_rim_shell_as_the_pin`.

### `box-edge-ball-notch-shell-refused`

**The pin refuses to shell a cube whose edge is notched by a ball, at small offsets and again past the notch's event, though each shell is a valid solid.** The 20 mm cube from the origin less the ball of radius 2 about `(21, 10, 21)` (ledger-offset-48), shelled closed by `d`. The pin (303f928276, probe) refuses `d = 0.5` (`VoidsTouch` at (21, 10, 19.5)), builds 1 and 1.4, and refuses 1.5 to 3 (`LoopGapUncertified`).
- The truth: the body less the cube `[d, 20 - d]³` less the ball of radius `2 + d`. The ball stays clear of that cube once `√2 (1 + d) >= 2 + d` (`d >= √2`), and then the cavity is `(20 - 2d)³`. At 0.5 the ball cuts 0.198676626 from the cube (quadrature of the ball past the two planes).
- scx: builds every `d` to the truth (1e-12 past the event, 1e-9 at 0.5), Class::Solid under the Full check, and matches the pin at 1 and 1.4.

Evidence: scx-difftest t_offset_inputs `a_box_edge_notched_by_a_ball_shells_to_the_truth`.

### `spline-rim-lens-shell-refused`

**The pin refuses to shell a body past a lens's event where the lens's neighbours are a plane and a spline.** A degree-2 loft of three off-centre circles, with its top rim notched by a cylinder of radius 4 along `y` or cut by the plane `z - x = 29` (ledger-offset-48), shelled closed by `d`. The pin (303f928276, probe) builds up to the event (2.8 and 1.7) and refuses from 2.9 and 1.8 (`EdgeVanishes`); its empty-lens route never runs.
- The truth: past the event the lens's offset is empty, and the shell is the body less the moved neighbours' solid without the lens, a valid solid.
- scx: matches the pin to 6e-8 short of the event and refuses past it (`TopologyChanges`: `scx_offset::lens` has no bound for a plane x spline-offset meet). PF2128 (tier L).

Evidence: scx-difftest t_offset_inputs `lenses_off_a_loft_rim_shell_as_the_pin`.

### `split-spline-face-offset-refused`

**The pin refuses to offset one piece of a spline face, or of a torus split off its crest, though the stepped result is a valid solid.** A NURBS blob extruded 10 and imprinted at `z = 5`, or the torus (20, 5) imprinted at `z = 2` (ledger-offset-48). The pin (303f928276, probe) refuses every side piece moved by ±1 (`ReachUncertified`). The unsplit blob side builds, and so do the blob's caps.
- The truth: the moved piece's offset, a step wall between the two offset rails, and the other piece unchanged.
- scx: refuses `TopologyChanges` (scx_local's step builds walls only on planes, cylinders, cones, spheres and a torus's crest circle). PF2129 (tier L).

Evidence: scx-difftest t_offset_inputs `steps_between_spline_or_torus_pieces_refuse_as_the_pin`.

### `rim-round-smooth-end-refused`

**The pin refuses a round that ends at a smooth vertex where its own end rule defines the body.** A disc of radius 10 cut by a chord, its arc `360 - gap` degrees, extruded 10, with only the arc's top edge rounded at 0.5 (PF2344). At the chord's ends the arc runs into the chord's top edge turning by `gap / 2`, within the pin's fillet tangency (10 degrees), so the pin chooses its smooth end (`end_at_smooth_vertex`: cut square to the edge and capped). The pin (ba1011fe0d, all its fixes, probe) refuses at gap 10 (`CalcFilletIntSideFace` failing) and 20 (`CornerEdgesNotComputed`).
- The truth: the part less the round over the arc's angles, `(2 pi - gap)` times the first moment of the corner's section about the axis, `a (2 R a - a^2) / 2 - (R - a) pi a^2 / 4 - a^3 / 3`: 3137.909562183944 at 10, 3134.921674346157 at 20.
- scx: builds both to the closed form to the last digit, Class::Solid under the Full check. Past the tangency (gap 30) both refuse.

Evidence: scx-blend tests/crown_rim_turn.rs `a_rim_round_alone_ends_square_where_the_chord_runs_on_nearly_tangent`.

### `tg89-sliver-at-far-vertex`

**The pin's chamfer of two edges whose Ends lie at the two vertices of one edge not asked keeps a sliver of the part round the far vertex.** scx-blend tests/stepped_chamfers.rs's part (#23831 stand-in): the cove's edge ends at the step, the edge above the slope at the slope edge's far vertex, both chamfered 1 (TG89, PF2326). The cove's chamfer, cut by the faces round its end, crosses the slope edge past that far vertex. The pin (ba1011fe0d, probe) builds 21 faces, 50 edges, 31 vertices, volume 33228.371327797: the far vertex stays, with three faces of about 0.04 mm (pieces of the slope, the upper block's front and the cove's upper face) round it that the cove's chamfer alone takes.
- The truth: the meet (Boolean intersection) of the two chamfers built alone, each the pin's: neither chamfer lies on a face the other changes. The pin's own Boolean of its two alone gives 18 faces, 44 edges, 28 vertices, 33228.371344786 (the pin's blend is 1.7e-5 mm3 under it).
- scx: builds the up edge's chamfer first, then the cove's on what it left (`scx_blend::past_ends`): 18/44/28, the meet's volume within 1e-7 (scx's Boolean) and the pin's Boolean meet within 1e-7. The round of 1 the pin refuses (`Status(1001)`); scx builds it the same way, to the meet of the two alone.

Evidence: scx-blend tests/stepped_chamfers.rs `the_up_and_cove_edges_by_one_are_the_meet_of_the_two_alone`.

### `shell-hole-base-on-inset-wall-refused`

**The pin refuses a shell whose grown hole lies on the inset outer wall, though the result is a valid solid with two cavities.** A block 30 x 20 x 10 with a through hole on the triangle (10, 6), (20, 6), (15, 14), its top rim rounded 1, shelled closed by 3 (offset-drop-6). The grown hole's base falls on the inset block's bottom wall (y = 3) and its apex passes the top wall (y = 17). The pin (ba1011fe0d, probe) refuses `WallsTouch`; at 1.5 and 2 it builds, to the same cavities as scx.
- The truth: the cavity is the inset block less the grown triangle, two pieces, `((24 x 14) - (the triangle scaled about its incentre by (r + 3) / r, less its tip above y = 17)) x 4` = 667.7727924536.
- scx: builds it to the closed form to 1e-12, Class::Solid. With the hole's corners rounded too (the grown corners tangent to that wall) both refuse `WallsTouch`.

Evidence: scx-offset tests/offset_drop.rs `a_triangle_hole_grown_onto_the_inset_wall_splits_the_cavity`.

### `chamfer-middle-by-parameterisation`

**A chamfer on a curved open edge takes its offsets from the wedge at the middle of the edge's parameter interval, and the kernels parameterise the edge differently, so their chamfers differ (on purpose, ruled 12-09 (a)).** The sloped boss of the pin's `blend.rs` `open_sloped_boss_end_refusals_name_the_interior_peak_that_fits` (cylinder R 3, top on `z = 8 + y/sqrt3`, slot x in [s0, s1]): the rim edge from the top's high point (90 degrees round the axis) to the slot wall, chamfered 1 (s0 1.5) and 0.832458 (s0 2). Both kernels turn the distances into fixed offsets `r = d tan(a/2)` at that middle's wedge `a`, and build the chord between the feet of the point `r` off both faces, ended square at the vertex and cut by the wall. scx's edge is an exact ellipse by angle, so its middle is at 195.000 degrees (200.905). The pin's rational spline puts its middle at 194.468 (200.073). The offsets are 1.138987 against 1.133799, and the volume taken off is 0.86% apart: scx 7.277431082911 / 5.828722738987, the pin 7.215678070072 / 5.751469937374.
- The truth: no geometric one (the definition depends on the parameterisation in both kernels; an arc-length middle would give 7.070773). An oracle of the definition (divergence theorem, error bound under 1e-12) meets each kernel at its own middle: the pin to 3e-13, scx to 1.6e-10 (scx's chamfer is a fitted net). Reading the wedge at a parameterisation-free point in scx is refused (ruling 12-09).
- scx: as above, held to the oracle at its middle.

Evidence: scx-difftest t_fillets/oracles.rs `sloped_boss_chamfer_takes_off_its_fixed_offsets_volume`; row PF1377, research 88 "blend-oracles-3 slice 1 as built".

### `loft-comb-to-circle-crosses-itself`

**A ruled loft from a comb outline to a circle is built, and passes the check, though its walls pass through each other.**

- Input: the rig's `sweeps/2570-loft-circle-to-a-non-star-shaped-comb`: a 20-edge comb at z = 0 (teeth 4 wide, slots from y 6 to 16) to a circle of radius 10 about (0, 8) at z = 40 in 20 arcs, edge i with arc i, degree 1, capped.
- Truth: the walls cross. The ruling through the comb's corner (14, 6) starts inside the right-hand wall (x = 18) and at 0.6 of the way up lies right of every point of that wall's section (x 11.16 against at most 11.09), its height between the wall's ends all the way: it passes through that wall, whichever way the wall pairs the points of its edge and arc. The sections are self-crossing from about 0.58 to 0.70 of the way up.
- solidcore: builds it (13440.951857702818 mm3, 22 faces) and SolidCraft's check on it passes.
- scx: builds the same solid (the rig's volume to 1e-6); the Full check finds `FacesCross` (and `RadialOrder`), so SolidCraft would refuse the feature. As with crossing circle lofts (`loft-crosses-its-own-end`), the op builds what was asked and the caller's check judges it.
- Evidence: scx-rig tests/ops.rs `a_ruled_loft_from_a_comb_to_a_circle_crosses_itself`; research 88, "check-loft-1 slice 1". Current pin.

### `setback-least-on-traced-rounds`

**The least setback the pin names at a planar G1 setback corner is read off its traced rounds, and can sit a thousandth above the one whose fill certifies on exact rounds (differs on purpose).** The 60 x 40 x 20 box, r5 rounds on the three edges at (60, 40, 20), one setback asked there of 5.000005 (just past where the rails cross, 5 along each edge). The pin (ba1011fe0d, #28330, probe) grows it on its model rounds to 5.935005935 (1.187 times), finds its fill on the real (traced) rounds not certified there, grows on those to the next thousandth and refuses naming 5.940941; asked 5.935005935 it refuses the same way.
- The truth: at 5.935005935 the graph fill on the exact circular rounds is certified to bend one way (scx's certificate), and the body passes the check as a solid with its contract. Wherever both kernels build (5.9345, 5.940941, 8) their volumes agree to 1e-9 (47374.286104309, 47372.610212906, 47369.844384060), so the fills are the same; only the pin's certificate on its traced rounds is stricter at the edge of the grid.
- scx: refuses 5.000005 naming 1.187 times it (5.935005935) and builds that setback. 5.5 names 5.9345 in both kernels.

Evidence: scx-blend tests/setback_insert.rs `a_setback_just_past_the_rails_crossing_names_one_its_real_fill_builds`; research 88, "repin-setback-1 slice 1 as built".

### `curved-least-arc-foot-missed`

**At an acute corner beside a cylinder, the pin's least setback (`fillet_least_setback`, solidcore's `RailsCross` refusal from `curved_least`) misses how far the corner ball's foot lies along the top arc once that foot nears the arc's middle.**
- Input: the disc of radius 10 about the origin less `x > -4`, 10 high; its corner (-4, sqrt 84, 10), where the top, the flat and the convex cylinder meet; rounds of r on all three edges.
- Truth: the ball touching the three faces has its centre at (-4 - r, y, 10 - r) with y^2 + (4 + r)^2 = (10 - r)^2. The plane square to the top arc through it lies 10 (atan2(y, -4 - r) - atan2(sqrt 84, -4)) along the arc; the other rounds' runs are sqrt 84 - y (the chord) and r (the upright), and the least is the largest: the arc's, 9.213624 at r = 2.9, 10.837226 at 2.99, and 11.592795 at 3 (y = 0, the arc's middle).
- solidcore (ba1011fe0d): 23.185590 at r = 2.9 (the whole arc: its Newton along the arc ran to the far end), and the chord's run at 2.99 and 3 (8.636001, and 9.165148, sqrt 84 less the y of about 3e-6 its Newton leaves at the double root): its foot along the arc came out shorter. At r = 0.5, 1, 2 and 2.5 it gives the closed form to 1e-11.
- scx: the closed form at every r to 1e-9; at r = 3, 11.592789, where the y left at the double root puts the foot 6e-6 short of the middle.
- Evidence: scx-blend tests/curved_setback.rs `least_setback_at_an_acute_cylinder_corner_reaches_along_the_arc`; research 88, "repin-setback-2 slice 1". Row PF2488. Current pin.

### `straight-corners-keep-rounded-runs`

**Mesh reconstruction keeps every corner of a straight profile run whose points are rounded off the line, so a meshed cone saved as STL revolves into hundreds of thin cones.**
- Input: a cone of radius 10 to 5 and height 12, meshed at chord 0.00614 with a 25° smallest angle, rounded to `f32` as an STL holds it, reconstructed at fit 0.01 (SolidCraft's `reconstruct_rebuilds_a_meshed_cone_on_a_cone`).
- Truth: the profile's slant side is one straight line; every ring lies within about 1e-7 of it, far inside the fit.
- solidcore: `straight_corners` drops a point only within `epsilon / n` of its neighbours' line (about 1e-8 here), so all of the thousand rings stay corners and the profile revolves into one cone face per band. The pin refuses the case.
- scx: a point goes when it and every point dropped beside it lie within `eps` of the chord left, `fit_loop`'s own contract; one cone, proven, in about 2 s.

Evidence: scx-mesh extrusion.rs `a_rounded_side_is_one_side_and_a_bow_is_not`; row PF2449, research 88 "mesh-cone-perf-1 slice 2 as built". Current pin.

### `step-shell-in-pieces-built`

**The pin's STEP read builds a closed shell written in two pieces that touch nowhere, as one shell its own check fails.**
- Input: one `MANIFOLD_SOLID_BREP` whose `CLOSED_SHELL` holds two boxes 2 mm apart ([0, 1] x [0, 10] x [0, 10] and [3, 13] x [0, 10] x [-1, 0]), each with its own vertices and edges.
- Truth: a closed shell is a connected face set (ISO 10303-42 `connected_face_set`); faces in two pieces that share no vertex are no one shell, and the body has no reading as written.
- solidcore (ba1011fe0d, probe): `read_solids` gives one record (16 vertices, 24 edges, 12 faces, one shell), `Body::from_record` builds it, trusted or not (volume 200), and its check fails `SmShell` tests #22 and #23 twice (the shell's face uses and vertices).
- scx: refused at assembly, `ShellNotConnected`. Where the two pieces touch along a line with a copy of it each (split ends), scx builds the lumps and joins the copies (one edge of four fins, check clean, volume 200), the pin's healed read makes the vertices one; see row PF2514.

Evidence: scx-step tests/analytic.rs `a_shell_in_pieces_not_touching_along_a_line_is_refused_as_not_connected`; research 88, "PF2514 as built". Current pin.

### `lobe-profile-extruded-inside-out`

**The pin's extrusion of a square drawn as one loop with a disc touching its corner from outside builds a body that passes its own check, with the disc's volume subtracted and the sign turned.**
- Input: the square (0, 0) to (10, 10) counter-clockwise, the loop running up its right side to (10, 10), round the whole circle of radius `sqrt 18` about (13, 13) counter-clockwise from there, and on along the top (an outward lobe, the loop passing the corner twice); `ops::sweep::extrude` 7 along z, cap on, no draft. The circle drawn clockwise gives the same.
- Truth: the square prism and the disc's cylinder touch along one line, so the volume is `7 (100 + 18 pi)` = 1095.8406743523 mm^3 in closed form.
- solidcore (ba1011fe0d, probe): 9 faces, 15 edges, 8 vertices, `check(CheckLevel::All)` clean, volume -304.1593256477 (`-7 (100 - 18 pi)`): the disc's cylinder faces into the solid.
- scx: `Region::drawn` takes the disc as a lobe joined at its seam, and `scx_make::extrude_drawn` builds the square prism and the cylinder as one solid sharing the upright at the corner (9 faces: four caps), full check one solid, volume 1095.8406743523 within 1e-9.

Evidence: scx-make tests/drawn_profiles.rs `an_outward_lobe_extrudes_to_a_cylinder_touching_the_prism_along_one_line`; research 88, "region-loops slice 2 as built". Current pin.

### `seam-placed-run-out-refused`

**The pin refuses a round that runs out past both ends of an arc most of the way round its circle when the arc is one edge, and builds it when a seam splits the arc.**
- Input: SolidCraft's oracle 63 hinge, a leaf 40 x 30 x 3 joined with a knuckle (cylinder r 4 along x about (y, z) = (33, 4), x 0 to 40), drilled through r 2 and cut away for x 12 to 28. A round (or chamfer) of 0.728 is put on the knuckle's cap circle at x = 40, which is open 26.9° where the leaf joins it.
- Truth: the round's geometry does not depend on where the knuckle's seam lies. The pin itself takes 2.5641312239 (round) and 5.8836770624 (chamfer) where the seam splits the circle at its top or its bottom, measured at 1e-10. The runs past the two ends (17.9° and 3.3°) fit inside the open turn together.
- solidcore (ba1011fe0d, probe): with the seam inside the leaf, so that the circle is one edge and the cylinder one face, it refuses "SmFilletEdge::CalcFilletIntSideFace(): failure to calculate intersection of fillet surface with side face". That fits its closing extension (`trace_reach.rs`), which ends the one cylinder face's continuation where its tangent lines meet, 13.4° past each end. This is read from the code, not traced.
- scx: builds both on the one-edge body (scx's own), with the pin's split-seam volumes to 1e-12. The two ends share the open turn (`runout::share_turn`).

Evidence: scx-blend tests/knuckle_cap.rs `a_round_or_chamfer_on_a_knuckle_cap_circle_runs_out_on_the_leaf`; research 88, "PF2593 as built". Current pin.

### `corner-takes-upright-internal-failure`

**The pin fails inside its build, with no fit named, when the ball of a three-round corner beside a curved face takes the whole of a straight edge.**
- Input: the #851 knife-edge plate (the pin's `issue_2403_chain_over_end_curve` part: a plate 10 high whose corner is hollowed by a cylinder of radius 21 about (62 1/6, -21)). The front top edge, the arc's top edge and the upright where the arc meets the front are rounded together at r 10.
- Truth: the corner's ball touches the top plane, which is square to the upright, so its centre lies r below the top. At r 10 the corner takes the upright's whole length, 10, and the round cannot build. This is the case the pin's own `corner_takes_per_radius` refuses as too large between three planes. The answer due is a typed too-large refusal that names the upright's length less the fit margin.
- solidcore (ba1011fe0d, probe): code 4, "Unable to map new Fillet Edge back to Edge in Target Brep". It builds r 9.999 (volume 8141.966455196316, check clean) and refuses r 12 with code 3.
- scx: refused before the build as `TooLarge`, naming 9.99 (`taken_whole::square_across`), at r 10, 10.001 and 12.

Evidence: scx-blend tests/quadric_ball.rs `the_knife_edge_plate_s_corner_is_a_ball_past_the_back_edge`; research 88, "bl16-overflow-2 port slice 1 as built". Current pin.


### `law-corner-at-seam-zone-lost`

**A rolling-ball law round whose law corner falls on a closed edge's seam loses the corner ball's zone there.**

- Input: the cone r 3 to r 0.5, 30 high (`solid.cone`), its top rim rounded by a rolling-ball law 0.07 at the rim's vertex, 0.14 halfway round and 0.07 back at the vertex (degree 1, knots 0, 0, 0.5, 1, 1; SolidCraft's `a_variable_round_peaking_halfway_round_a_cone_rim_builds_at_every_height`).
- Truth: the round is the boundary of the union of its balls. At a law minimum, on the part of the corner ball facing the edge (between its contacts with the two faces), each side's characteristic circle leans towards its own larger balls, so the circles part. The reason is that a rolling ball's centre moves with its radius: `c = e + r b`, with `b` the offset along the bisector and `|b| = 1/sin(half angle) > 1`, so `c' = e' + r' b` jumps with `r'` at the corner. With `x = (p - c).e'` and `y = (p - c).b`, a point of the corner ball is outside the balls on both sides at a minimum of slopes `±a` iff `x + a y <= -r a` and `x - a y >= r a`, which can hold only where `y <= -r`: that is the edge-facing part, and only because `|b| > 1`. At a maximum the same conditions cannot both hold there, so the two sides cross in a crease. Balls on a fixed spine (`b = 0`) do the reverse, buried at a minimum and showing at a maximum. That spine family is the basis of the argument for 5 faces (row PF2670), and a rolling ball is not one (`scx_testkit::ball_sweep` tests `a_rolling_ball_s_corner_zone_shows_at_a_law_minimum_only` and `balls_on_a_fixed_spine_show_the_corner_ball_at_a_law_maximum_only`). The zone of the corner ball's sphere between them is inside no other ball, so it bounds the union. That is checked by dense sampling with `scx_testkit::ball_sweep`, together with the two sides' circle planes in closed form. The zone is far wider than the resolution, so the round as two faces meeting on one curve leaves a gap. Expected: 6 faces (the cone's 3, the round's 2 pieces, the corner sphere). The same law turned half a turn puts its minimum at an interior corner, where both solidcore and scx build the zone.
- solidcore: 5 faces. Its law corners are found only at interior knots of the skin (`law_corners.rs`, `find_law_corner_pieces`: `.filter(|&(i, (_, &m))| i > 0 && i < last && m >= degree)`), so a corner at the closed skin's start and end is never one, and the round is closed across it without the zone.
- scx: 6 faces, the zone as the corner ball's sphere between the two circles (`law_corner`, `Dip`). Test: `crates/scx-blend/tests/law_peak_on_cone_rim.rs`, `a_law_minimum_on_a_rim_s_seam_keeps_the_corner_ball_s_zone` (both laws).
- Evidence: SolidCraft's test asserts 5 (it passes on solidcore); research 88, "wrong-answers-1 slice 2 as built".
- Seen: current pin.

### `foot-round-over-drilled-strip-refused`

**A concave round that rolls over a strip drilled through, onto the next round, is refused although the part has one correct answer.**

- Input: the L step along z (0..10): the strip `y = 0`, `0 <= x <= 3`, below the wall `x = 0`, its rim at `(3, 0)` rounded 2, drilled r 0.2 along y through the strip at `(0.5, *, 3)`. The wall's foot is rounded 1.5 (or 1.1) alone.
- Truth: the ball touches the wall and the rim round's circle (centre `(1, -2)`, radius 2). The round adds its section times 10 (the area under the ball's arc over the strip and over the rim's circle, up to the contact) less the fill over the hole's disc, with the hole run on through the fill. Fill height over the floor is `cy - sqrt(r^2 - (x - r)^2)`, and the disc is integrated in its angle. That gives 1645.118607226806489 for r 1.5 and 1643.344112223816637 for r 1.1, from a part of 1640.787608005179891.
- solidcore: refuses (`TrimLeaks`: the faces the rails enclose reach past them). The refusal comes from its trim, not from the part.
- scx: builds 1645.118607226806716 (r 1.5) and 1643.344112223816637 (r 1.1), keeping the hole as a cut through the body in a concave round's band (PF2614 case 2). Test: `crates/scx-blend/tests/bands_rolled_off.rs`, `a_round_rolling_off_a_drilled_strip_runs_the_hole_through_its_fill_and_is_refused_with_the_hole_s_round`. With the hole's rim rounded 0.05 too, both refuse.
- Evidence: research 88, "wrong-answers-1 slice 1 as built".
- Seen: current pin.

### `railed-loft-station-faced-by-residue`

**solidcore's own railed loft faces a section's normal by the sign of a rounding residue where two sections' planes are square, and refuses the loft when the residue turns the middle station the long way.**

- Input: SolidCraft's railed-loft shells (`shell_of_a_railed_loft_open_at_its_far_end`): a circle of radius 25 on the level plane at the origin, and one on the plane through (75, 0, 75) whose normal is (1, 0, -6.1e-17) (a quarter turn, rounded), held to two rails bending a quarter turn between them in the plane `y = 0`.
- Truth: the planes are square, so turning from one normal to the next has no short way; the loft runs from the first section towards the second, so the second's normal faces +x and the middle station's plane is square to (1, 0, 1) / sqrt 2. Each rail crosses that plane once, and the loft builds.
- solidcore (ba1011fe0d, read from the code, not run): `solidcore-sweep` `sweep/loft_rails.rs`, `Loft::new`, turns each normal to the side of the one before (`nn.dot(prev) < 0.0`), so the residue's sign flips the second normal to -x and the middle station's plane to (-1, 0, 1) / sqrt 2. The outer rail crosses that plane twice, and `rail_crossing` refuses it. The pin's SolidCraft adapter (`kernel-solidcore` `loft_rails.rs`, `section_normals`, #12031) faces normals along the loft past 60 degrees and builds it; the core was not changed.
- scx: faces the normals by the adapter's rule (`scx_make::loft::rails::section_normals`), and refuses (`Turning`) only a plane along the loft and square to its neighbour, where the adapter turns it by the residue's sign. Builds, certified, with the same body for every facing of the far section. Test: `crates/scx-make/tests/loft_rails.rs`, `a_quarter_bend_on_rails_builds_whichever_way_its_far_section_faces`.
- Evidence: research 88, "rail-twice-1 slice 1 as built" (PF2724).
- Seen: current pin.

### `face-section-at-pole-refused`

**A face section through a sphere's pole is refused as a direction along the face's normal.**

- Input: the sphere r 20 about the origin (`solid.sphere`), `face_section_along` on its face at the pole `(0, 0, 20)` along `+Y`.
- Truth: the sphere's normal at the pole is `+Z`, which `+Y` is square to. The plane through the pole holding `+Z` and `+Y` is `x = 0`, and it cuts the face along the great circle of radius 20, length `2 pi 20`.
- solidcore: refuses, "face section: the direction runs along the face's normal". It takes the normal as `du x dv` of the surface's parameterisation (`point_path::face_section_along`), and `du` is zero at the pole.
- scx: builds the great circle (`surface.normal` takes the pole's normal from the sphere's form). Test: `crates/scx-paths/tests/helix.rs`, `a_face_is_cut_through_a_point_on_its_boundary`.
- Evidence: a pin probe on the current pin; research 88, "PF2723 slice 1 as built".
- Seen: current pin.

### `screw-crevice-union-refused-or-invalid`

**The union of a plate and a screw seated a little more than the zone off its hole fills a crevice wider than the resolution, or fails solidcore's own check.**

- Input: the plate `[-10, 10] x [-10, 10] x [-3, 0]` less a hole of radius 1.5 about the z axis, and the screw (a head of radius 2.75 from z = 0 to 2 on a shank of radius 1.5 from z = -5 to 1) with its shank moved `d` along -y, `d` from 1.1e-5 to 1.9e-5; their union, either order.
- Truth: the hole's wall stands up to `d` off the shank's on +y, a crevice the plate deep, closed under the head. Between its ends, where the walls stand the resolution (1e-5) apart, the crevice is at or above the resolution, so it is a part of the result and nothing of it is removed (the 12-10 sub-resolution ruling, clause (e)): the union is the plate and the screw less the crescent of the shank in the plate, 12 faces, within the bands' bound of `1200 - 3 (pi 1.5^2 - lens(d)) + V(screw)`.
- solidcore (ba1011fe0d, probe): at 1.1e-5 fills the crevice (11 faces, level-2 valid, 1261.6537558267), a feature above the resolution removed; from 1.2e-5 to 1.9e-5 builds 12 faces (1261.6536478267 at 1.2e-5), which at 1.5e-5 and 1.9e-5 fail its level-2 check ("Face Near missing Seam", "UVEdge/UVEdge Gap").
- scx: keeps the crevice at every `d` from 1.1e-5 to 1.9e-5, in both orders, 12 faces, nothing collapsed, the volume within the bands' and the crevice's bounds of the closed form, clean under its contract and the full check (PF2788; at 1.9e-5 the full check leaves the walls at the crevice's ends undecided, PF2921). Before PF2788 it filled the crevice at every `d` (10 faces, PF2672). Test: `crates/scx-boolean/tests/interference.rs`, `a_screw_off_its_hole_within_its_bands_keeps_its_crevice_above_the_resolution`.
- Evidence: research 88, "lens-screw-1 slice 1 as built" and "coinc-max-2 as built".
- Seen: current pin.

### `boss-over-edge-sliver-dropped`

**A boss overhanging a block's edge by more than the resolution loses the sliver of its underside past the edge.**

- Input: a 60 x 40 x 25 block and a boss r 2.4, 4.8 high, standing on its top with its axis at x = 27.6 + `over`, so its foot circle passes the +X side's plane by `over`; their union, `over` from 1.001e-5 to 1.9e-5 (the pin's #22787).
- Truth: the boss's underside past the side is a sliver up to `over` wide, at or above the resolution (1e-5), so a face of the result (the 12-10 sub-resolution ruling, clause (e)): 9 faces.
- solidcore (ba1011fe0d, probe): drops the sliver as a lens within its edges' tolerances summed, 8 faces and 18 edges, the side's edge tolerance raised to 2.002e-5 at 1.001e-5. From 5e-5 up it keeps it (9 faces).
- scx: keeps the sliver at every `over` from 1.001e-5 up, 9 faces, clean under the full check (PF2788; before, it dropped it as the pin does, at the edges' reaches summed). Test: `crates/scx-boolean/tests/boss_over_edge.rs`, `a_boss_over_the_edge_at_or_past_the_resolution_keeps_its_sliver`.
- Evidence: research 88, "coinc-max-2 as built".
- Seen: current pin.

### `pin-coincident-no-drop-drops-touches`

**A curve the coincidence check reads as lying on a NURBS face, but which lies on it nowhere, is answered as meeting it nowhere, though it touches it.**

- Input: a fusion seam's cap along a half circle of radius 1.55 (the dome 3 wide and 0.24 high: a whole turn about each end's normal, a half turn about the path's centre), the spots and the half turn joined by union. Each spot's rim circle (radius 1.5 at z = -1) is tangent to the half turn's spindle wall at the two corners of its extent on that side (x = -0.05 and -3.05) and starts at one of them.
- Truth: the rim meets the wall at those two tangent points. The union is the half turn (by Pappus) plus one cap, 3.2047369896764115.
- solidcore (ba1011fe0d, probe): `Surface::global_curve_intersect_from` runs `simple_coincidence_checker_from` (mid and ends, all on the wall) and answers by `coincident_drop`'s ranges, none: no meeting, the two touches lost. Its union still builds the right volume here, 3.2047369896764115.
- scx: with no stretch on the surface the curve is searched as any other, and the certified search finds both touches; the union builds Full-clean at the closed form. Test: `crates/scx-make/tests/fusion_arc.rs`, `a_spots_rim_touches_the_half_turns_wall_at_two_corners`.
- Evidence: research 88, "PF2675 as built".
- Seen: current pin.

### `slanted-rods-hair-overlap-sm-err`

**Two rods crossing at a slant, a hair into each other, fail with `SM_ERR` in solidcore instead of answering.**

- Input: a rod of radius 3 along x and a rod of radius 2 at an angle to it, its axis 3 + 2 - `h` off the first's, `h` 1e-6 or 5e-6; their intersection.
- Truth: a lens a hair thick, `h` deep at most, thinner than the resolution everywhere: gone, the result empty, named and recorded over the lens (Brett 12-12, PF3173).
- solidcore (ba1011fe0d, probe): at 30 degrees, `Status(1001)` (`SM_ERR`) at 1e-6 and 5e-6; at 60 and 90 degrees, `SM_ERR` at 5e-6. At 0 and 90 degrees with 1e-6 it answers empty.
- scx: empty, named and recorded at 10, 30, 45, 60 and 90 degrees, both depths; with a second lump the lens is recorded too. Tests: `crates/scx-boolean/tests/touch_lenses.rs`, `a_lens_alone_is_gone_at_any_crossing_or_from_the_hole`, `a_lens_left_out_between_cylinders_crossed_at_a_slant_is_recorded`.
- Evidence: research 88, "PF2874, PF2875 as built".
- Seen: current pin.

### `torus-outer-equator-lens-answered-empty`

**A ball dipping past the resolution into a torus's outer equator is answered as meeting it nowhere by solidcore.**

- Input: the torus (10, 3) about z and a ball of radius 2 centred on the x axis outside it, dipping `h` = 2e-5 into the outer equator; their intersection.
- Truth: a lens 2e-5 deep, past the resolution: a body, not empty. (At the inner equator, from the hole, the pin builds the 2e-5 lens.)
- solidcore (ba1011fe0d, probe): empty (None).
- scx: at 1e-6 both equators refuse `ThinnerThanResolution`; the inner and outer lenses are recorded with a second lump. Tests: `crates/scx-boolean/tests/touch_lenses.rs`.
- Evidence: research 88, "PF2874, PF2875 as built".
- Seen: current pin.

### `conic-length-bracket-misses-short-arcs`

**solidcore's certified length bracket of an ellipse, a parabola or a hyperbola is its B-spline twin's, and misses the conic's exact length on short arcs.**

- Input: `Curve::length_bound` (scx `Curve::length_bracket`, `length_at_most`) of the ellipse 10 by 0.01 over `[0.3, 0.3000001]`, the hyperbola 3 by 2 over `[0.5, 0.5000001]`, the parabola of focal distance 2.5 over `[1.2, 1.2000001]`; a NURBS curve over part of its domain.
- Truth: 2.955217986039073456e-7, 2.744089080597234396e-7, 7.810249872522124962e-7 (50-digit mpmath quadrature of each curve's speed, `crates/scx-curve/tests/data/conic_lengths.py`).
- solidcore (ba1011fe0d): `spline_bound` on the twin, which is certified for the twin's rounded control points and weights and its mapped parameter range, not for the conic; the two differ by about `eps` times the conic's size. scx main ported it: [2.9552179675312605e-7, 2.9552179675313605e-7], [2.7440891083828675e-7, 2.7440891083829654e-7], [7.810249890515561e-7, 7.81024989051583e-7], none holding the truth; a tiny ellipse's arc (0.001 by 0.002 over `[5, 5 + 1e-10]`) was off by 0.5%. A NURBS curve's restriction rounds its points the same way. On a long arc the pin's bracket equals scx main's to 1 ulp (hyperbola 1 by 5 over `[-2, 3]`); the short arcs were not probed on the pin (its ellipse bracket takes the twin's parameter, and the short hyperbola has no twin: `NoNurbsForm`).
- scx: the conics' own chord and cone pieces (`scx_curve::conic_length`), a NURBS curve's own pieces over the range; every case holds its truth. Tests: `crates/scx-curve/tests/conic_length.rs`.
- Evidence: research 88, "PF2982 as built".
- Seen: current pin.

### `parameter-at-length-on-the-twin`

**solidcore's parameter at an arc length bisects the brackets of `conic-length-bracket-misses-short-arcs`, so its bound is the B-spline twin's, not the curve's.**

- Input: `Curve::find_parameter_at_arc_length_within` (scx `Curve::parameter_at_length`) on an ellipse, a parabola, a hyperbola or a NURBS curve over part of its domain; the cases in `crates/scx-curve/tests/data/conic_params.txt`.
- Truth: the exact parameter at each length, 50-digit mpmath (Newton on the quadrature of the curve's speed, `conic_lengths.py params`).
- solidcore (ba1011fe0d): `enclose_parameter_at_length` on `length_bound`'s brackets, the twin's for a conic. scx main ported it on the NURBS form and mapped the parameter back: the parabola 2.5 over `[1.2, 1.2000001]` landed 8.2e-9 along the curve from the exact parameter and the hyperbola 3 by 2 over `[0.5, 0.5000001]` 2.0e-8, each against a bound of 2.9e-13; the ellipse 15 by 8 over `[-1.3, 2.9]` and the hyperbola 1 by 5 over `[-2, 3]` were refused at 1e-9 (`BelowFloor`, the twin's pieces ran out). On the pin's own probes (the ellipse 15 by 8 at 1e-8 and 1e-12, the cubic at 1e-8) the answer was within its bound: the route is flawed by construction, a miss on the pin is not shown (it reads no parabola or hyperbola record).
- scx: every kind but the line and the circle bisects its own `Curve::length_bracket` in its own parameter (`scx_nurbs::arc_length::parameter_by_brackets`); every case lands within its bound less the point's rounding. Tests: `crates/scx-curve/tests/conic_length.rs` `the_parameter_at_a_length_holds_the_exact_parameter`.
- Evidence: research 88, "PF2985 as built".
- Seen: current pin.

### `length-at-most-unread-at-its-floor`

**solidcore's proof that a length is at most a limit gives up at its floor or its piece cap without reading the bracket it holds there.**

- Input: `Curve::proved_length_at_most` (scx `Curve::length_at_most`) where the halving reaches its floor or cap between the sums it takes every 64 halvings; the hyperbola 3 by 2 over `[-2, 400]` in `crates/scx-curve/tests/data/conic_lengths.txt`, limits a millionth either side of its length.
- Truth: the length, 50-digit mpmath quadrature (`conic_lengths.py`), `9.413138349862835e173`.
- solidcore (ba1011fe0d): `spline_at_most` sums at halving 0, halves, and returns `None` at the floor; its pieces then held `[9.4131383498628e173, 9.4131383498629e173]`, which settles both limits. scx before PF2991 the same (`at_most_by_halving`).
- scx: at the floor and at the cap the bracket is summed once more and read (`Some(true)` / `Some(false)` where it settles the limit). Tests: `crates/scx-curve/tests/conic_length.rs` `every_curve_s_length_is_proved_either_side_of_its_exact_length`.
- Evidence: research 88, "PF2991 as built".
- Seen: current pin.

### `pin-moved-rod-wrong-body`

**A rod moved 1e-6 to 1e-5 off a round thread's start rim gets a wrong body from solidcore with no error: the union drops the thread, or a 3.3e-2 piece; the rod less the thread comes out empty.**

- Input: PF1685's rod into a round thread's first part (`crates/scx-make/tests/rod_into_thread.rs`: thread circle 0.4 about (5.5, 0.5) swept half a turn about y at pitch 2, the rod's end circle on the thread's start rim), the rod moved `d` along one axis (across the rim's touch, or along the screw axis), `|d|` in 1e-6, 3e-6, 1e-5, both signs, the thread's seam at each of the test's `SEAMS`; union, rod less thread, thread less rod.
- Truth: the moved rod's volumes by the test's own Gauss-Kronrod quadrature (`overlap_at(d)`, the rod's centre moved; `overlap()` at d = 0 checked to 5.6e-17). Each answer is within the rod's move of the unmoved one (a few 1e-5 at most).
- solidcore (ba1011fe0d, probe through solidcore_ops, one run per case): several cases build a body far off the truth, check(All) passing it or flagging only a few failures: the union 8.2 under it, the thread left out (x -1e-6 and +-1e-5 at the first two seams, x -3e-6 and +1e-5 at the third, x -3e-6 at the fourth); the union 3.3e-2 under it (y +1e-5 at the third seam, x -1e-6 and +1e-5 at the fourth); rod less thread `empty` (x +-3e-6 and y +3e-6, +1e-5 at the first two seams; y +1e-5 at the third; x -1e-6 at the fourth). (The probe seams the rod on its own frame, so the first two seams are one pin case.) Elsewhere in the band Status(1001) refusals and `EmptyRefuted`. Below 1e-6 every pin body is within its known 9.0e-7 overlap shortfall.
- scx: no built body off the truth (every built volume within 1e-8 of the moved quadrature); the band is refused by name, or built with uv gaps and full-check findings, as recorded on PF3002 (rule 2 is the fix being designed). Tests: `crates/scx-make/tests/rod_into_thread.rs` (unmoved and 1e-14 moves).
- Evidence: research 88, "PF3002 rule 1 as built"; the sweep tables in the coordinator's PF3002 notes (rod-nudge-2).
- Seen: current pin.

### `setback-off-its-edge-refused`

**Differs on purpose (the owner's 12-12 pick-warnings ruling), not a pin bug: a setback naming a vertex its edge does not end at refuses the whole blend in the pin; scx builds the rest and names the setback.**

- Input: the 60 x 40 x 20 block's three edges at (60, 40, 20) rounded 5, each with a setback of 8 at the vertex (0, 0, 0), an end of none of them (SolidCraft's `fillet_setback_tests.rs::a_setback_off_the_rounded_corner_is_refused`; row `PF3034`).
- Truth: no corner of those edges is at (0, 0, 0), so no geometry honours the setbacks; the rounds alone are the blend asked less the setbacks.
- solidcore (ba1011fe0d, through SolidCraft's test): refused.
- scx: the rounds built as without the setbacks (same volume, Full clean), each setback named by `WarningKind::PickNotHonoured { why: NotHonoured::SetbackOffItsEdge }` on its edge (07 §12 rule 4); before row `PF3114` scx built the same body and said nothing. Tests: `crates/scx-blend/tests/sc/b5/setback.rs`.
- Evidence: research 88, "PF3114 pick warnings slice 1 as built".
- Seen: current pin.

### `step-operator-axis1-without-axis2`

**A pin-parity convention, not a pin bug: a `CARTESIAN_TRANSFORMATION_OPERATOR_3D` with `axis1` along +Y and no `axis2` has no Y in ISO 10303-42 (`second_proj_axis` takes +Y made orthogonal to `axis3` and `axis1`, which vanishes); both readers take `axis3` x `axis1`.**

- Input: a mapped item placed by `('','',#axis1,$,#origin,1.,#axis3)` with `axis1` = +Y and `axis3` = +Z (SolidCraft-derived `sc_b18_step.rs`, `a_mapped_item_placed_by_an_operator_without_axis2_with_axis1_along_y`).
- Truth: the standard derives no Y here, so any right-angled completion is a choice; `axis3` x `axis1` is the one that keeps the frame right-handed (a quarter turn about Z, as `axis1` = +Y with `axis2` = -X gives).
- solidcore (ba1011fe0d, `solidcore-step` `read.rs::operator_axes`): `Y` = `Z` x `X` where nothing is left of `axis2` (or of +Y).
- scx: the same fallback in `scx-step` `products.rs::operator` (row PF3206; before it, the item was left unplaced). Test: `sc_b18_step.rs` `a_mapped_item_placed_by_an_operator_without_axis2_with_axis1_along_y`.

### `setback-at-round-end-refused`

**Differs on purpose (the owner's 12-12 pick-warnings ruling), not a pin bug: a setback asked at a vertex where its round only ends refuses the whole blend in the pin; scx builds the blend and names the setback.**

- Input: one edge of a block rounded (or chamfered) alone, with a setback asked along it at one of its ends, where no other blended edge meets it (the pin's `arguments_are_checked_before_the_kernel` calls `pt-893970ef12d60e5d` and `pt-c3b777803ff423a7`; scx's `setback_insert::a_setback_where_its_round_only_ends_is_named_and_the_round_built` and `sc::b5::setback::a_setback_where_its_round_only_ends_builds_the_round_and_names_it`; rows `PF1372`, `PF3126`).
- Truth: a setback sets back a corner where blended edges meet; where the round only ends there is no corner, so no geometry honours it, and the blend without it is the request less that setback.
- solidcore (ba1011fe0d): refused (`CornerRefused` for a round, "a chamfer's corners are bevelled: they take no setback" for a chamfer).
- scx: from `PF1372` to `PF3126` refused as the pin (`SetbackWhy::AtEnd`); now the blend built as without the setback (same volume, Full clean), the setback named by `WarningKind::PickNotHonoured { why: NotHonoured::SetbackAtRoundEnd }` on its edge (07 §12 rule 4).
- A setback naming no vertex (scx's `SetBack { vertex: None }`, both ends of its edge; the pin's setback always names a vertex) is named at each end where its round only ends, and left out only where the round only ends at both; before pick-warn-4 it was built as the plain round and not named (`sc::b5::setback::a_setback_naming_no_vertex_is_named_at_each_end_its_round_only_ends`).
- Evidence: research 88, "PF3126 PF3127 PF3132 pick warnings slice 2 as built" and "slice 4 as built".
- Seen: current pin.

### `setback-at-closed-form-corner-refused`

**Differs on purpose (the owner's 12-12 pick-warnings ruling), not a pin bug: a setback asked at a join of its chain, at a bridged tight corner or at a turn asked swept refuses the whole blend in the pin; scx builds the blend and names the setback, and under the default turn choice sets the turn back.**

- Input: a round along a chain split at a vertex, set back at the split vertex (`sc::b5::setback::a_setback_at_a_join_of_its_chain_is_named`); the kite's tight corner bridged, set back along a top edge at the arc (`tight_on_wall_edge::a_setback_at_a_bridged_tight_corner_is_named`); the boss base's loop rounded with a turn asked swept, set back at one turn along a round or its upright edge (`swept_turn::a_setback_at_a_swept_turn_is_named_and_honoured_by_auto`); the same turn under the default turn choice with a setback under its least (`swept_turn::a_setback_a_turn_cannot_honour_is_named_by_auto_and_swept`). Row `PF3149`.
- Truth: a setback sets back a corner where blended edges meet at an angle. A join (the round running on into itself), a bridge (one closed-form patch over the arc) and a swept turn (one ball turned about the sharp edge) have no such corner, so no geometry of those forms honours it; the blend without it is the request less that setback. Under the default turn choice a turn may go to the setback fill instead of the swept torus, which honours it where the setback lies within its least and its room; outside them no fill honours it either.
- solidcore (ba1011fe0d): refused (`CornerRefused`: `blend.rs` `corners` sets a setback only on a same-convexity N x N corner or a corner whose event is the setback).
- scx: before `PF3149` built as without the setback and not named (a silent drop). Now the setback is named by `WarningKind::PickNotHonoured` with `NotHonoured::SetbackAtJoin`, `SetbackAtBridge` or `SetbackAtSweptTurn` on its edge, the blend built as without it (same volume, Full clean); a setback naming no vertex is named at each end that does not read it and left out only where neither does. Under `TurnChoice::Auto` a turn with a setback asked goes to the setback fill (row `PF933`'s route), the setback honoured, where the fill's hole is laid out with it; where it is not (too short, too long or pinched, the asked mitre's refusals) the turn is swept as without it and the setback named `SetbackAtSweptTurn`, as before built (ruled 12-13: no built->refused). `MitreFirst` gives the same through its Auto run.
- Evidence: research 88, "PF3149 setback warnings slice 1 as built".
- Seen: current pin.

### `edge-picked-twice-refused`

**Differs on purpose (07 §12 rule 5, row `PF3132`), not a pin bug: an edge picked twice in one blend refuses it in the pin; scx reads it as one pick.**

- Input: a blend whose edges name one edge twice, in one ask or in two asks of the same size and section (the pin's `a_threaded_rims_edge_picked_twice_is_refused`, scx's `threaded_rim::a_threaded_rims_edge_picked_twice_is_one_pick` and `sc::b5::setback::an_edge_picked_twice_is_one_pick`).
- Truth: the same entity picked twice is one request; the blend of the edge picked once is that request.
- solidcore (ba1011fe0d): refused (`Error::Argument`).
- scx: built as picked once, no warning (nothing is left unhonoured). An edge asked at two different sizes or sections is two requests for one edge and stays refused (`PlanError::Twice`), as in the pin. Two equal radius laws over different edge sets are two requests too (a law is read along its own ask's chain), so an edge they share stays refused. An ask left out whole as a repeat keeps the caller's indices on the made faces and refusals. `replace_faces` reads a face asked twice with one surface as one pick and refuses it with two (`ReplaceRefusal::Repeated`).
- Evidence: research 88, "PF3126 PF3127 PF3132 pick warnings slice 2 as built".
- Seen: current pin.

### `draft-face-with-no-draft-refused`

**Differs on purpose (the owner's 12-12 pick-warnings ruling, row `PF3130`), not a pin bug: a draft whose faces include one with no drafted surface of its own refuses the whole draft in the pin; scx drafts the rest and names that face.**

- Input: a 10 mm cube's four sides and its top drafted 5 degrees about the floor, pulled up (pin probe `offset::draft`; scx's `draft::a_face_with_no_draft_among_others_is_named_and_the_rest_drafted` and `sc_b24_draft::a_top_asked_with_a_side_is_named_and_the_side_drafted`).
- Truth: the top is across the pull, so no plane through its line on the neutral plane meets the pull at the draft angle: no geometry drafts it. The sides alone have their drafted body, the section at height z a square of side 10 - 2 z t (t = tan 5): volume 10 (100 - 200 t + 400 t^2 / 3) = 835.228...
- solidcore (ba1011fe0d): refused (`Unsupported("a drafted plane is not parallel to the pull")`); the four sides alone build 835.2283612755549.
- scx: the four sides drafted, the same body as the sides asked alone (to the record bytes), the top named by `WarningKind::PickNotHonoured { why: NotHonoured::NotDrafted { why: Undrafted::PlaneAcrossPull } }` (07 §12 rule 4). Decided per face from its geometry and the draft before anything is built. Still refused, as the pin: every face asked with no draft; a face with no draft that another asked face meets across an edge with no point proved a crease (one smooth wall, `draft::a_face_with_no_draft_smooth_to_a_face_asked_is_refused`); caller errors and what is not built yet (a NURBS side not read as a sweep along the pull, such as a plane side stored with a knot inserted or its degree raised, and a drafted wall whose net is not fitted: `draft::a_knotted_or_raised_nurbs_side_among_others_is_refused_as_alone`).
- Evidence: research 88, "PF3130 pick warnings for draft as built".
- Seen: current pin.

### `cross-shell-crossing-unchecked`

**A pin bug: the pin builds a blend face that crosses another shell of the same body, and its full check calls the result valid.**

- Input: SolidCraft's `square_and_circular_tubes` (an open 80 mm square tube and a separate circular tube of radius 15 about (35, 35), both 10 high, one sheet body), the square tube's corner edge at (0, 0, 5) chamfered equally (scx's `sc_sides::a_corner_chamfer_beside_a_separate_circular_tube_names_no_size_that_breaks_through`, row `PF3038`).
- Truth: the chamfer's plane `x + y = d` meets the circular tube once `d > 70 - 15√2` (48.79, the distance from (35, 35) to the plane less 15). Past that, the chamfer face crosses the tube's faces away from any edge they share, so the body crosses itself. No such body is valid.
- solidcore (ba1011fe0d, probe of `solidcore_ops::blend`): at 85 it refuses `TooLarge { size: 79.99, why: RailLeavesFace, builds: true }`. It builds 79.99, 60 and 50, and `CheckLevel::All` calls each one valid.
- scx: 79.99 is refused as `BreaksThrough` (the room check, row `BL40`), and 48 builds. At 85 scx builds the fit 79.99 once, as the pin does (#27797). That build is refused, so the refusal names no size (`fits` 0).
- Evidence: research 88, "PF3038 fit named only where it builds as built".
- Seen: current pin.

### `check-planar-zero-speed-end`

**A pin bug, fixed in solidcore after the pin: the pin's body check fails a cap whose outline has a collapsed handle (a zero-speed end) at a vertex of an edge that bounds the cap's plane.**

- Input: a loop of cubics with a handle collapsed on its end point (a font glyph's bowl, at a corner and smoothly; a cubic collapsed at its end, its start, both), extruded straight by 3 (SolidCraft's `a_glyph_whose_cubics_have_collapsed_handles_extrudes`; scx's `sc_b28_tess.rs` `the_collapsed_handle_bodies_check_clean`, row `PF3223`).
- Truth: the outline is a planar region bounded by smooth arcs; the zero-speed end has a limit tangent (the next control leg), so the cap is no kink and the solid is valid, of volume 3 x the loop's Green area.
- solidcore (ba1011fe0d): its full check fails tests 3, 13 and 14 on four of the five bodies (the straight cubic with both handles collapsed passes). Fixed later in solidcore (tangency-labs/solidcraft#26442): a zero-speed end at a vertex of an edge that bounds a plane is accepted whatever the faces' angle.
- scx: follows the later fix exactly (no threshold: the end leg zero and the next not, `scx_curve::EndSupport::BoundsPlane`), and reads the walls' stalled side by its exact limit normal (`scx_surface::Stall`) and the zero-speed edges at the tip vertex by their second derivative (`Curve::stops_at`): all five bodies check clean.
- Evidence: research 88, "PF3223 (glyph-handle-2) as built" and "PF3223 (glyph-handle-3) as built".
- Seen: pin ba1011fe0d.

### `loft-rails-crossing-fold`

**A pin bug: rails that cross between two sections fold the warped stations, and the pin builds the folded loft as a solid.**

- Input: two squares of half-side 10 at z = 0 and 40, four rails, two straight up the corners (10, -10) and (-10, 10) and two quadratics from the other two corners bowing past the axis to the opposite side at z = 20 and back to their own corners (scx's `loft_rails::rails_that_cross_between_sections_refuse_the_folded_station`, row `PF3317`).
- Truth: the two bowed rails are mirror images through the axis, so they meet on it at one height. A wall through all four rails has to pass that point twice, and the stations between the crossings run round the four rails the other way. No valid solid has these rails on its wall, so the loft should be refused.
- solidcore (ba1011fe0d, probe of `solidcore_ops::sweep::railed::loft_rails`, tolerance 1e-3): built, volume 6158.4.
- scx: refused with `LoftRefusal::StationFolds` before the warp. main built it with volume 0 and a clean Full check, the upper stations inside out. Two other cases match the pin. The front wall's two diagonals cross on the wall itself: that loft is the box (16000), built by both. Straight rails from opposite corners through the axis are refused by both, as rails in line.
- Evidence: research 88, "PF3317 (rail-cross-1) as built".
- Seen: pin ba1011fe0d.

### `solidcore-ratio-drops-proven-stretch`

**Differs on purpose (row `PF3006`, coordinator ruling 12-12), not a pin bug in its own reading: the pin drops a side range that lies within the coincidence of the other patch when its two ends' distances differ by more than 100x; scx keeps a range the search proves within the coincidence over its whole length.**

- Input: the rod run into a thread's first part, the rod moved by `|d|` = 1e-7..3e-6 along y (scx's `rod_into_thread` band). The rod's end rim and the thread's start rim lie within `|d|` of each other over their whole length, touching at one point (distance 1.2e-12) and `|d|` apart at the far end.
- Truth: the whole rim lies within the coincidence (1e-5) of the other wall, both ends included: it is one place, and the section of the walls there is the rim (Brett 12-10 (a): within the coincidence is the same place).
- solidcore (ba1011fe0d): `find_boundary_start_points_under` (`p3.rs`) skips the range, `size_ratio > 100 || < 0.01`: the distances are read at its wider approximation tolerance, where a range of uneven ends may run off the patch.
- scx: where `intersect_curve_ranged` proves the range (not from stations), the ratio is not read and the range is a stretch (`scx_ssi` `rims::Work::one_stretch`). The ratio is read nowhere, whether the search proves the range or answers it from stations: every stretch kept has a pcurve on each patch whose computed gap is within the coincidence at every parameter (one rule, PF5163).
- Evidence: research 88, "PF3006 (wedge-open-3) as built".
- Seen: current pin.

### `solidcore-curve-type-at-a-touch`

**Differs on purpose (row `PF3986`), not a wrong solid from the pin: the pin labels a boundary curve by its first fraction where both surfaces answer, the middle first, so a rim along which two walls cross would be labelled tangent if the walls touch exactly at its middle; scx labels it crossing when, read tangent first, the normals part at a later fraction. On the case below the pin's own walls read crossing, so both take the same route.**

- Input: the rod run into a thread's first part, the thread seamed at its rim's top, both bodies turned (scx's `rod_into_thread::a_turned_rod_moved_across_the_rim_top_s_seam_ends_its_section_at_the_touch`), the rod moved `1e-9` or `1e-8` across. Each half of the rod's rim lies along the thread's start rim within the coincidence, and its middle is the point where the rod's wall and the screw wall touch.
- Truth: by an independent root scan of the exact walls (the rod's cylinder against the profile circle turned about the axis and risen `t / pi`), the walls cross along the rim at an angle growing from nought at the touch; their normals are parallel at that one point only. The rim is a crossing curve with a touch on it, not a tangent curve.
- solidcore (`compute_curve_type`, `intersect/surface_intersector/p1.rs`, current pin): labels a curve by its first fraction that answers, the middle first. On this case its own walls (B-splines within `1e-5`) put the touch off the middle, and a gdb trace (turned `+1e-8`, rod less thread) shows both halves labelled `Crossing`: the pin answers by the boundary route (`find_boundary_start_points_under`), the route scx ports as `rim_curves::rim_stretch`. Its rule would label the rim tangent wherever the touch falls on the middle exactly, as it does on scx's exact wall. The pin builds all four answers at `1e-8`, `9e-7` off the moved rod's volume; at `1e-9` it builds rod ∪ thread and rod less thread, and refuses the other two (status 1001).
- scx: `scx_ssi` `rims::kind` labels a stretch read tangent crossing when its normals part at a later fraction, else as the pin does (a coincident read stands). Labelled tangent, the pair was no rim stretch with a touch (`rim_curves::rim_stretch`), and the general trace ended the rod's wall section on the rim `0.12` rad short of the touch: the rod less the thread read `RadialOrder` there, the other answers at `1e-9` `TrimShape` and `CurveShape`. All eight now build Full clean within `1.4e-10` of the moved rod's volume.
- Evidence: research 88, "PF3986 (thread-rim-1) as built".
- Seen: current pin (gdb trace of `compute_curve_type`'s results, research 88 "PF3986 as built").

### `cone-ruling-turned-rod-loses-rod`

**A pin bug: a rod lying along a cone's ruling, turned about it by 3e-5 or 1e-4, unites to the cone alone, or refuses.**

- Input: the cone r 4 to 1 over height 6 about z, and a radius-1 rod along its ruling through (0, 4, 0) from 1.5 along it, length 3 (or from -2, length 10), its axis 1 off the ruling along the cone's outward normal turned about the ruling by w (scx-boolean `tests::tangent::rod_turned_on_a_cone_ruling`).
- Truth: the rod lies outside the cone but for a lens a few 1e-9 thick at most, so the union is the cone and the rod, 42 pi + 3 pi (+ 10 pi at length 10), and each difference is the first operand within the lens's volume.
- solidcore (ba1011fe0d, release probe of `solidcore_ops::boolean`): w 3e-5 and 1e-4, length 3: union volume 42 pi (the rod lost), `check(All)` valid. Length 10: w 3e-5 union `Status(1001)`, cone less rod `EmptyRefuted`, intersection `LoopLeftOpen`, rod less cone built invalid; w 1e-4 union volume 10 pi, invalid. w 3e-6 and 1e-5 are right (union 45 pi or 52 pi, valid). Wider sweep (12-13, PF3410, positions (1.5, 3), (-2, 10), (-1, 9), (0.2, 2)): the union also loses the rod or comes out invalid at 1e-4 and 3e-4 (2 pi, 3 pi, 10 pi or 42 pi left), refuses `NotSolid` / `Status(1001)` at 1e-3 and 3e-3 with the intersection `Status(1001)`; at (-1, 9) w 1e-4 all four refuse `Status(1001)`; some rod-less-cone results at 3e-5..1e-3 are invalid.
- scx: w 3e-6 (the rest of the crossing under the resolution off the ruling) touches along the ruling, all four right and Full clean (PF3390). w 1e-5 to 1e-4: volumes right in all four; the union and the rod less the cone carry `EdgesWithinCoincidence` findings or undecided entries (PF3390 open). Since PF3410 (12-13): w 1e-5 to 3e-3 either way, all four right; Full clean but for the union's four-fin edge's radial order undecided past 1e-4 (PF3355).
- Seam ruling (12-14, PF3430): the same rods on the ruling through (4, 0, 0), the cone face's seam (u = 0), lengths 3, 2 and 1.5 (from 1.5, 0.2, 4), pin 1dd23931a8: every operation right and valid from w 0 to 1e-5 either way; the union at w 1e-4 refuses `Status(1001)` at all three lengths. scx: all four right and Full clean at every w in 0..3e-3 (scx-boolean `tests::tangent::a_rod_turned_about_the_cone_seam_ruling_builds_every_operation`).
- Evidence: research 88, "PF3390 (cone-cross-1) as built", "PF3410 as built" and "PF3430 as built".
- Seen: pin ba1011fe0d.

### `sweep-bend-at-corner-cut-short`

**A pin bug (SolidCraft's sweep in the pin): a closed sweep whose profile reaches past the centre of a bend that meets a corner loses material at the corners' mitre cuts.**

- Input: a bar 6 wide (3 each side of the path) and 1 thick swept round a closed D: a semicircle of radius 2 about (2, 0, 0) in the `xz` plane from the origin, closed by its diameter (two sharp corners, both next to the bend). Started at the arc or the line, either way round (scx-make `sweep::a_closed_path_whose_bend_run_ends_at_both_corners_of_a_short_piece_is_filled`, rows `PF3072`, `PF3357`, sweep-review-2). The same loss on the D standing on legs of length L (sweep-review-2 F3): 20.276 short at bar 3 for any L, and the D with a V base.
- Truth: the mitred sweep is the half disc of radius 5 over the diameter, the 10 x 3 band under it out to the mitred outer corners and the part of the inner band left between the line's mitres: 30 + 12.5 pi = 69.270 (the swept point set alone, no mitre fill, is already 51.270).
- solidcore (ba1011fe0d, SolidCraft's `kernel-solidcore` `sweep`, release): 32.684. `cornered` cuts the arc's run and the line's run back with mitre boxes at both corners; the boxes take what lies past each mitre plane, the line's two mitres meet inside the section, and the union does not put back what both cuts took.
- solidcore on the D on legs, bar 3: 58.994 (L 1) and 108.994 (L 6) against 79.270 and 129.270; bar 2.1, L 6: 88.449 against 92.825; the V base (legs 6, base through (2, 0, -8)): 134.321 against 136.696; bar 4.5, L 6: 143.602 against 202.866.
- scx: builds the truth (69.270 for the D; every case above exact, Full clean, one solid, every start both ways). The run through the bend is swept by sides with straight leads past its two corners and cut by the mitre where that cut is kept to its own piece and meets no other piece's sweep of the run (PF4369, as the pin's `mitre_cutter` box cuts it there), else by each lead's part past its mitre alone (`sweep::cornered`, `Section::lead_cutter`), never a box that reaches the run's own sweep by the other corner. Sections not mirrored about the path take the same route where every run is so mitred (PF4361); on the D on legs 1 under bars to one side (`[-0.6, 1.5]` 18.938583, the triangle `Tri1.5` 16.808496) scx builds the mitre where the pin is 0.02 to 0.14 short (18.871118, 16.784519). Where the cut is undefined (the D on unequal legs 1 and 5 under `[-1, 2.5]`: scx 41.211914 keeps its runs' union, the mitre 40.622447, the pin 33.344201) the row is PF4392 (tier X). Where one lead's part would cut the other lead's kept outer corner (a bar wider than the base) or the run's own other leg (the D on unequal legs), each lead is swept alone and cut by its own part alone, the run ending square at both corners (PF3414); before, refused `Refusal::TightArc` at the bend.
- solidcore (1dd23931a8, the same sweep) on the wider bars (PF3414; truth from the formula above, scx exact on each): the D bar 4.1 / 4.5 / 6 51.337 / 59.194 / 93.756 against 108.469 / 124.866 / 196.531; on legs 1 72.669 / 78.680 / 107.713 against 120.669 / 137.866 / 212.531; on legs 6 133.659 / 143.602 / 185.606 against 181.669 / 202.866 / 292.531; the V base 181.169 / 199.329 / 272.799 against 189.578 / 210.848 / 300.295; the D on unequal legs 1 and 5 (slanted base from (4, 0, -5) to (0, 0, -1)), bar 2.5 / 3 / 4, 77.344 / 89.235 / 121.745 against 90.628 / 111.696 / 160.431.
- solidcore (22ba5d37ce, the same sweep) on the D on unequal legs 1 and 5 under the triangle `[-400, 0], [400, 0], [0, 1.5]`, the path turned 0.31 rad about x (PF4239): of its 16 starts (each piece and its middle, both ways) 2 build the truth, 357347.2662; the others 214483.4 (4), 214491.8 (2), 309532.9 (2), 309381.6, 340694.7 (2), 341450.5 (2), and one is refused ("SMLib sweep bend", the result not a closed solid). scx builds every start at the truth, Full clean.
- Evidence: research 88, "PF3072 review fixes (sweep-reach-2) as built", "sweep-review-2 F3 and PF3357 (sweep-reach-3) as built", "PF3414 (sweep-lead-1) as built" and "PF4239 as built".
- Seen: pin ba1011fe0d; pin 22ba5d37ce (PF4239).

### `sweep-slice-past-bend-axis-kept`

**A pin bug (SolidCraft's sweep in the pin), carried by scx for parity (PF4393): round a closed path with corners, where a slice of the section across the path lies wholly past a bend's axis, the body keeps swept material the mitre-trimmed body leaves out.**

- Input: closed paths with sharp and rounded corners (the sr3 harness, research 88 "PF4361 + PF4369 as built"), sections reaching past a bend's axis on its inner side with some slice wholly past it: the 40 x 20 rectangle with two opposite corners rounded 1 under the bar `[1.35, 4.5]` (1 high); with one corner rounded 2 (scx-make `one_round_corner`) under the trapezoid `[-3, 0], [2.5, -1], [2.5, 2], [-3, 1]`; holed bars `w` each side holed from `-w/2` to `w/5` over heights 0.3 to 0.7 (`w` 4.5 round the rectangle with one or two adjacent corners rounded 2, `w` 2.5 round the one with two opposite corners rounded 1), each the way round where the hole's slices lie past the axis.
- Truth: the mitre-trimmed body (PF3469), each section point running along the path's offset through it, cut at the corners' mitres. Round a rectangle with `k` corners rounded `r` the offset ring at `s` (outward positive) encloses `(40 + 2s)(20 + 2s) - k (1 - pi/4) max(r + s, 0)^2`, so a bar is the difference of two such areas: 304.29 for the bar `[1.35, 4.5]`; the trapezoid `int L(x) dA`, `L(x) = 120 - 8x - (2 - pi/2)(2 - x)+`, 1293.050078; the holed bars 927.258993, 918.913986 and 513.228538.
- solidcore (1dd23931a8, SolidCraft's `kernel-solidcore` `sweep`, release probe): 308.752577, 1293.067602, 927.714358, 919.824716 and 513.739268, from 0.0175 to 4.46 over. Not traced to the line: the excess comes only where a slice lies wholly past the axis, whose points the bend's run carries round the far side of its centre, so the likely cause is that the `mitre_cutter` boxes at its corners do not reach them.
- scx: builds the pin's body on these (every start, Full clean, no warning), as its runs are cut as the pin's are (PF4361, PF4369). Before PF4361 each was refused (`TightArc`). The fix (cut the bend's run by the mitre's whole half-space past its axis, or refuse such a section) is PF4393, tier X.
- Not a bug (likely a truth-definition difference, noted here): the sector of 60 degrees (radius 5) under bars to one side whose inner offsets collapse before the bar's far side (`[-3, -0.9]` forward, the sector's inradius 1.667): scx and the pin build 2.897460, the offset-ring integration 2.873696; `[-1.6, 4]` back, 48.362013 against 48.362682. Where the offset ring collapses, the offset-ring area is not the union of the lines' bands cut by their mitre lines, which is the truth the lines' rule uses (`lines-sweep-depends-on-start`), so this is read as the harness's truth and not a pin bug.
- Evidence: research 88, "PF4361 + PF4369 as built (area-sweep-mitre-1)".
- Seen: pin 1dd23931a8.

### `arc-corner-box-cut-short`

**Not a pin bug (withdrawn 12-13, PF3469 ruled mitre, PF3722): at a corner next to an arc the pin builds the mitre-trimmed body, and that is the answer.**

- Input: a circular segment, an arc of radius 3 through 300 or 240 degrees closed by its chord, a corner at each end of the chord, the bar `[-w, w]` 1 high swept round it (scx-make `sweep::a_circular_segment_is_mitred_at_its_corners`); the quarter turn off a line (`sweep::a_corner_on_an_arc_is_mitred_by_its_runs`), the closed D, SolidCraft's `non_coplanar_arc_corner_trims_cleanly_along_corner_axis` (`sweep::a_corner_on_an_arc_bending_along_the_corner_axis_is_mitred`).
- This entry first called the pin short against the swept point set and the corners' outer wedges (PF3572, 12-12). Brett ruled PF3469 on 12-13: at a sharp sweep path corner the body is the mitre-trimmed one, each run cut by its corner's mitre plane, the arc run's sweep behind the mitre taken next to its corner. The pin's 37.412621, 74.770175, 35.487449 (and 57.110301 on SolidCraft's test) are that body in closed form; scx builds the same.
- scx reads the mitre as each piece's sweep clipped by its own corner's mitre half-plane, an arc piece's halves split at the arc's middle (the joint-half reading), plus the leads: that is scx's definition of the mitre-trimmed body, and its harness truth ("JH"). Where the arc's two ends' mitres give the same body the pin agrees with it (the cases above). Where they do not the pin's box takes more or less than the joint's half, so the pin differs from the joint-half reading, at arcs of a half turn or less as well as past it. Harness cases (scx = joint-half, pin): D legs 0 `R[-1.5, 1.5]` 29.492255, 19.797893; sector 150 `R[-3, 3]` 133.058926, 126.768658; segment 120 `R[-1, 1]` 21.085288, 20.935320; past a half turn (PF3571, the box also takes the arc's sweep by its far end, beyond the plane through its axis and its far end) sector 240 `R[-3, 1.2]` 94.511646, 87.063629; sector 300 `R[1.2, 4]` 40.787166, 39.602005; segment 240 `R[0.9, 3]` 9.417548, 6.266532; segment 240 `R[-2, 2]` 70.509576, 69.391863.
- Where a corner's mitre line misses the circle the section's nearest point sweeps about such an arc (the bar `w = 2.5` at 300 degrees, `R - w = 0.5`), the mitre does not say how far it cuts the arc run: scx builds that corner as its runs' union, decided from the geometry and named by `WarningKind::CornerNotMitred` (PF3722, coordinator's ruling 12-13): 93.450651 in closed form; the pin 92.483867. The same holds where a run's mitre cut would reach a third piece's sweep, or a mitre cut's lean leaves its own piece's half undefined.
- Past 290 degrees the same sector under the bar `[-1.8, 4.5]` (radius 5 from the origin along `+x`, the arc about `-y`, the bar 1 high, its 4.5 on the loop's outside) has both arc-end corners' mitres undefined, and the pin is short on the big side: 247.4 at 290 degrees against a swept-set truth of 274.6, falling to 242.8 against 275.5 at 294 (the small side is `sector-295-small-side-short`; from 295 the pin errors, `sector-295-bar-round-mitre-error`). scx builds each such corner as its runs' union, named by `CornerNotMitred` (PF3722, PF3954). Pin 1dd23931a8.
- Evidence: research 88, "PF3722 (sweep-corner-vol-1): PF3469 mitre at arc corners" and "PF3722 fix round (sweep-corner-vol-2) as built".
- Seen: pin ba1011fe0d.

### `stitch-own-cut-left-as-slit`

**A pin bug (the stitch): a sheet stitched to itself along a cut keeps the cut as an edge its one plane face uses twice with one pcurve: a slit, not a seam.**

- Input: rig case `surfaces/cov-ruled-cylinder-rim-tangent-to-the-top-is-a-flat-ring`, call #1 stitch (tolerance 3.12e-4): one plane sheet, the ring r 10..15 at z = 10 cut along one line, its two cut edges and their end vertices coincident.
- Truth: the case's own expected answer, one plane face, the annulus r 10..15 (area 392.699), with two free circles and no other edge.
- solidcore (ba1011fe0d, `heal/stitch/p2.rs` `do_stitching_body` and `glue_edges_at_vertex`): glues the two cut edges into one line edge the face uses twice (3 edges, 2 vertices). On a plane the two pcurves are one line, so the face lies on both sides of that edge.
- scx: the own pass (`scx_stitch::own`, PF1467, the pin's route) joins the two cut edges, then takes the join out of its face (`Draft::take_out_slits`): the face's one loop parts into the outer circle and the hole by the signs of their areas in uv (`scx-brep` `slit`, PF3689). One plane face, two circles, area 392.699, clean under the full check (scx-difftest `rig_flat_ring_sewn_along_its_cut_is_one_face_with_no_slit`). Before PF3689 scx built the pin's body and the full check reported it as `Finding::Slit` (PF3668).
- Evidence: research 88, "PF3668 as built".
- Seen: pin ba1011fe0d.

### `rail-leg-inside-a-section`

**An answer that differs on purpose: a guide rail whose first leg runs in a planar section's plane, inside the section or along its edge, is refused by the pin, or folded back over the leg, and built by scx with the leg on the section.**

- Input: squares of half-side 5 at z = 0 and 10 at z = 10, one rail (-3, -3, 0) -> (-5, -5, 0) -> (-10, -10, 10): a first leg on the bottom square's plane, inside it, to its corner, then the frustum's corner line (scx-make `loft_rails::a_rail_running_in_a_sections_plane_is_met_at_the_end_of_its_run_on_it`, PF3556).
- Second input: the same squares, one rail (-5, -5, 0) -> (0, -5, 0) -> (0, -10, 10): a first leg along the bottom square's edge from its corner to the edge's middle, then up to the middle of the top square's edge (same test).
- Truth: each rail meets the bottom section where it leaves the section's plane (the corner; the edge's middle); every station is the frustum's row, so both lofts are the frustum, 10 (100 + 400 + 200) / 3 = 2333.333, the first leg on its bottom cap (inside it, or along its edge).
- solidcore (ba1011fe0d, SolidCraft's `kernel-solidcore` `loft_with_rails`, release): the first refused, "a guide rail crosses section 1's plane 2.000 mm from its curves"; the second built at volume 1973.329 (area 1228.155), the rail met at the corner and the sheet folded back along the edge to the first station off the plane. Its `rail` takes an open rail's first point on the plane (either way round) and does not read where the rail leaves the plane; only a closed rail is opened at its departures (`opened`, `plane_departures`).
- Third input (depart-fix-1): the second rail with its departure 5e-7, 2e-6 or 5e-5 off the edge (either way), and the rail (-8, -8, -3) -> (-5, -5, 0) -> (0, -5, 0) -> (0, -10, 10) that comes up from below to the corner, runs along the edge and leaves upward. The pin folds each (1973.319..1973.338; the last 1973.329). The truth is the frustum where the departure lies on the section: within the loft's tolerance of it, which is the pin's own rule for "on the section" (`rail`, `d > tol` refused).
- scx: builds the frustum each time (2333.333, Full clean, no wall normal flipped). A rail that meets a section's plane more than once, or lies in it along a run, is met at the one place on the section within the loft's tolerance (`sweep::rail::meeting_at`, `loft::rails::met_on`); where more than one lies on it, the departure that leaves toward the loft, and a refusal (`RailCrossing Twice`) where there is no one such. A departure within the tolerance of the section counts as on it. A departure past the tolerance is not on the section: the rail is met at its own end, but its run to the departure then lies in the section's plane off the section, between its meetings with the two sections, so scx refuses it `RailCrossing InPlane` up front (the departures 2e-6 and 5e-5 off, either way, at the tolerance 1e-6; ld-review-2 G1, `loft::rails::in_slab`), as main did, where the pin folds it.
- Evidence: research 88, "PF3556 (loft-depart-1) as built".
- Seen: pin ba1011fe0d.

### `strip-corner-intersect-wrong-volume`

**A pin bug: a box intersected with a triangular prism whose upright edge stands 1.5e-5 to 1.8e-5 past the box's side builds a body 400 mm³ too big; at 2e-5 it refuses.**

- Input: A = box x [0, 20 - w], y [-1, 21], z [0, 20 - w]; B = the prism over (-1, -1), (20, 20), (-1, 20), z [-1, 22]; A ∩ B (scx-boolean `tests::merge_reach`, row `PF3679`).
- Truth: the plan (0, 0), (s, s), (s, 20), (0, 20) over height s, s = 20 - w, so s (20 s - s²/2): 3999.996999998 at w = 1.5e-5 (closed form).
- solidcore (ba1011fe0d, release probe of `solidcore_ops::boolean`): w 1.5e-5, 1.6e-5, 1.8e-5: 6 faces, volume 4399.996400 / 4399.996160 / 4399.995680 (about s² more than the truth); w 2e-5: `Status(1001)`. w 1.9e-5 and 3e-5 and up are right; w 1.4e-5 and under build the triangle (5 faces), its volume within the strip's of the truth.
- scx: past the zone (1.0001e-5 and up) the strip is a face, 6 faces at the closed form; at the zone and under it is gone with a `FeatureRemoved` warning and a removed record (5 faces).
- Evidence: research 88, "PF3679 (merge-reach-1) as built".
- Seen: pin ba1011fe0d.

### `taper-closing-hole-refused`

**An answer that differs on purpose: a tapered extrusion whose hole closes partway up is refused by the pin and built by scx as the blind cone it leaves.**

- Input: a disc r 5 with a hole r 0.3, tapered from 0 up 2 with every wall leaning 10 degrees out of the material (SolidCraft's +10; scx `Taper` -10 degrees): the hole shrinks to its centre at `0.3 / tan 10` = 1.70 (scx-taper `sc_b24_taper::a_tapered_hole_that_closes_builds_its_blind_cone`, PF3212).
- Truth: the frustum less the hole's cone, a valid solid with the hole a blind cone open at the bottom: `pi ((5 + 2t)^3 - 125) / (3t) - pi 0.3^3 / (3t)`, `t = tan 10`.
- solidcore (ba1011fe0d, SolidCraft's `kernel-solidcore` `extrude_tapered_between`, release): refused, "the taper closes the profile" (its own test `tapered_extrude_closes_a_narrow_slot_and_refuses_a_closing_hole`). The same test builds a slot closing partway up, the same kind of closing.
- scx: builds it, Full clean, four faces (the start ring, the outer cone, the hole's cone to its apex, a whole disc on top), the volume to 1e-12.
- Evidence: research 88, "PF3212 + PF3213 (area-taper-port-1) as built".
- Seen: pin ba1011fe0d.

### `delete-crossed-spoke-invalid-body`

**A pin bug: deleting a notch face where the wall runs on past the far end of a short arc builds a body the pin's own check fails; nearby, where the arc only shrinks, the pin refuses a heal that closes.**

- Input: the disc of radius 10 cut by `y <= 8`, with a notch on its right: the wall `x = g` from the rim up to `(g, 6.5)`, a face from there to the rim at 45 degrees, and the short arc from 45 degrees to `(6, 8)`; extruded 10. The notch's upper face is deleted (scx-local `delete_crossed_spoke::a_spoke_arc_whose_ends_cross_is_refused_before_it_runs_the_long_way_round`, PF3477).
- Truth: the wall runs on up to meet the rim at `(g, sqrt(100 - g^2))`. Where that is short of `(6, 8)` (`g > 6`) the body is the disc with `x <= g`, `y <= 8` (6 faces), volume 10 x its area (closed form). Where it is past `(6, 8)` (`g < 6`) the arc is consumed and the wall meets `y = 8` directly (5 faces): a change of topology.
- solidcore (ba1011fe0d, SolidCraft's `kernel-solidcore` `delete_faces`, release): g 7.5 builds the truth; g 6.5, 3 zones short of `(6, 8)` and 1.02 zones past it refuse "the neighbouring faces do not close the gap"; 10 zones past, g 5.5 and 5 build a 6-face body with no volume, failing its own check ("face 4: a NURBS form that is not its analytic surface"): the arc kept, run the long way round.
- scx: g 7.5, 6.5 and 1.02 to 3 zones short of `(6, 8)` build the truth, Full clean, the volume to 1e-12; g 5.5, 5 and 1.02 to 10 zones past refuse `EndsPassed` before anything is built (the passed-ends test, PF1747).
- Evidence: research 88, "PF3477 (delete-extend-1) as built".
- Seen: pin ba1011fe0d.

### `wall-edge-chamfer-at-shallow-cylinder-invalid`

**A pin regression: a 1 mm chamfer on a box's top edge that ends on a cylinder wall leaving the side at 6 or 9.99 degrees now builds a body the pin's own check fails; at ba1011fe0d it built the closed form.**

- Input: a 40 x 40 x 20 box with a vertical cylinder R10 joined, its wall leaving the side y = 20 at 6 degrees (or 9.99); a chamfer d 1 on the side's top edge, which runs from the box end to the cylinder (tangency-labs/solidcraft#4047's small case; blend-track cases `4047-chamfer-wall-edge-ending-on-a-cylinder-at-6-deg-d1` and `-9-99-deg-d1`).
- Truth: the case file's closed form (the joined volume less the chamfer's prism and its end on the cylinder).
- solidcore (1dd23931a8, recorded `fillets_bt`): refused, "the body is not a closed solid facing out: its validity check fails". At ba1011fe0d both built the truth; 10.01 and 12 degrees and the r1 round at 6 degrees still build it. Not bisected; #28605 (the stitch keeps an edge's tolerance for a loosely fitted trim) is the likeliest of the range's chamfer changes.
- scx: builds both, Full clean, at the truth.
- Evidence: research 80, "repin4 as built".
- Seen: pin 1dd23931a8.

### `parallel-cylinders-near-touch-union-refused-off-seam`

**A pin bug: two parallel cylinders overlapping by less than the resolution unite only where the second's seam stands on the line they touch along; with that seam turned a hair off it, the union is refused.**

- Input: A, radius 12.5 on the z axis over z 0..10, its seam on the ruling the two touch at; B, radius 12.5 over z 2..8, its axis at `(25 - 2e-6, 0)` (a lens 2e-6 deep), turned about its axis so its seam stands `f beta` off that ruling, `beta` = 4.0e-4 the half angle of the lens's chord seen from B's axis; A united with B (scx-boolean `parallel_cylinders_seam`, row `PF3885`).
- Truth: the lens is thinner than the resolution: the union is the two cylinders, volume `va + vb` (7853.981633974) within the lens's 8e-8, wherever either seam stands.
- solidcore (ba1011fe0d, release probe of `solidcore_ops::boolean`, B turned with `Body::transform`): f 0: two lumps sharing nothing, volume 7853.981633974, its own check clean (`near-touch-union-two-lumps`); f 0.5, 1, 1.5, 2: `Status(1001)`. The common part is empty at every f.
- scx: two solids at an edge of four fins (D5) at every f, volume `va + vb`; the common part empty with the lens named and recorded; the differences the operands.
- Evidence: research 88, "PF3885 (area-seam-strip-2) as built".
- Seen: pin ba1011fe0d.

### `parallel-cylinders-near-touch-union-seam-in-lens`

**A pin bug: two parallel cylinders overlapping by less than the resolution, the first's seam inside the lens, mostly refuse to unite, and some unions build a body the pin's own check fails.**

- Input: A, radius 12.5 on the z axis over z 0..10, its seam turned half the lens's half angle `alpha` off the ruling the two touch at, or onto a chord end (`+-alpha`); B, radius 12.5, 5 (or A 5, B 12.5; or A 50, B 3) over z 2..8, its axis `r1 + r2 - depth` off with `depth` 1e-7 to 9.9e-6, its seam at `f beta` (f 0, 1/4, 1/2, -1/2, 1, -1, 1.5, -1.5, 2, 3); A united with B and B with A (scx-boolean `parallel_cylinders_seam`, row `PF3978`; 1440 unions).
- Truth: the lens is thinner than the resolution: the union is the two cylinders, volume `va + vb` within the lens, wherever either seam stands.
- solidcore (22ba5d37ce, release probe of `solidcore_ops::boolean`, the bodies turned with `Body::transform`): 1009 of the 1440 refused (`Status(1001)` 937, `LoopLeftOpen` 72); 190 two lumps and 154 one solid, check clean, at the truth; 17 one solid 1e-7 to 3e-7 over `va + vb`; 70 a body its own check fails (A first, B's seam at -1 or -1.5 beta: one face, volume 0 or -1.8e-9; B first: A alone, volume 4908.7).
- scx: two solids at an edge of four fins (D5) in all 1440, volume `va + vb` within the lens, Radial clean; the differences the operands and the common part empty, named and recorded, as at every other seam placement.
- Evidence: research 88, "PF3978 (area-cyl-thin-touch-1) as built".
- Seen: pin 22ba5d37ce.

### `sector-295-bar-round-mitre-error`

**A pin bug (the sweep mitre): a bar swept round a 295 to 305 degree sector with its long side outside the loop is refused, the mitre Boolean failing non-manifold.**

- Input: a sector of 295 to 305 degrees (radius 5 from the origin along `+x`, the arc about `-y`, the other radius back), the bar `[-1.8, 4.5]` 1 high swept round it with its 4.5 on the loop's outside, and the bar `[-4.5, 1.8]` round the reversed sector (the same swept set). Probed at every whole degree from 295 to 303 and at 305 (304 not probed).
- Truth: the area of the swept set (the line bands, the annulus sector and the corners' wedges) by two harnesses, 275.6 at 295 and 276.3 at 300, 1 high.
- solidcore (1dd23931a8, release): refused at every probed angle from 295 to 305, `Wrapper { call: "SMLib sweep mitre", ... SmApiBoolean: boolean::merge::p4::manifold_bo... }`; at 290 to 294 it builds, but short (see `arc-corner-box-cut-short`).
- scx: builds both orientations, Full clean, at the truth, each arc-end corner named by `CornerNotMitred` (the arc's two leads cross in the gap, each swept alone and cut by its own cutter).
- Evidence: research 88, "PF3954 as built (area-sweep-295-1)".
- Seen: pin 1dd23931a8.

### `sector-295-small-side-short`

**A pin bug (the sweep mitre): the same sector under the bar with its long side inside the loop builds a body about 55 to 57 percent of the swept set.**

- Input: the sector of `sector-295-bar-round-mitre-error` at 290 to 300 degrees under the bar `[-4.5, 1.8]` (its 4.5 on the loop's inside), and the bar `[-1.8, 4.5]` round the reversed sector.
- Truth: the swept set's area, 137.7 at 290, 140.1 at 295 and 142.8 at 300, 1 high.
- solidcore (1dd23931a8, release): builds without a refusal, but 75.8 at 290, 78.2 at 295 and 81.0 at 300 (about 76 to 81 over 290 to 300).
- scx: builds at the truth, Full clean, the corners named by `CornerNotMitred`.
- Evidence: research 88, "PF3954 as built (area-sweep-295-1)".

### `d-bar-on-bend-axis-short`

**A pin bug (the sweep mitre): a bar whose inner edge lies on the axis of the D's half turn is refused or built well short of the swept set.**

- Input: the D (a semicircle of radius 2 about `(2, 0, 0)` from the origin to `(4, 0, 0)` about `+y`, on legs of 0, 1 or 6 down, closed by the straight base), the bar `[-w, w]` 1 high swept round it, `w` = 2 and `2 +- 1e-9`, `2 +- 1e-6`, forward and back.
- Truth: Pappus, the bar's area times the path's length, `2 w (4 + 2 legs) + 4 pi w` (41.133, 49.133, 89.133 at `w = 2`); the swept-set polygon union of the sweep-review harness agrees to 5e-6.
- solidcore (1dd23931a8, release probe of `kernel-solidcore::sweep`): most inputs refused, "SMLib's result is not a closed solid"; the rest built short: 46.004 for legs 1 (`2 +- 1e-9`, `2 + 1e-6`), 86.004 for legs 6 (`2 + 1e-6`), 19.493 for legs 0 (`2 +- 1e-9`, forward).
- scx: refused `TightArc` at the bend, up front (bars within the corner band of the axis); `w = 2 +- 1e-3` builds at the truth.
- Evidence: research 88, "PF3460 as built".
- Seen: pin 1dd23931a8.

### `bend-near-half-turn-within-zone-fails`

**A pin bug (the sweep's by-sides run): a bend near a half turn whose section reaches within the zone of its axis is refused or fails its own check.**

- Input: a stretch of 10, a bend of radius 2 or 1000 over 2.9 or 3.1 rad, a stretch of 10; the 6 x 6 square reaching `e` past the bend's axis (`e < 0`: short of it), `|e|` 1e-6 to 9e-6.
- Truth: `3 theta r1^2 + 720 - 6 e^2 tan(theta / 2)` past the axis, `3 theta (r1^2 - e^2) + 720` short of it (`r1 = 6 - e`).
- solidcore (22ba5d37ce, release probe of `kernel-solidcore::sweep`): radius 1000, 3.1 rad, `e` 9e-6: "SMLib's result is not a closed solid"; radius 2, 2.9 rad, `e` 3e-6: an imprint fails in the union (`certified_vertex_gaps`); `e` 9e-6: not a closed solid; 2.9 and 3.1 rad, `e` -7e-6 and -9e-6 (radius 2 and 1000): built with 13 faces but its check refuses it (16 failed tests). It builds the truth at 3.1 rad `e` 1e-6 and 9e-6 (radius 2), 1e-6 (radius 1000), and 2.9 rad `e` 5e-6.
- scx: each builds Full clean within its records' bound of the truth (PF4275, PF4273).
- Evidence: research 88, "PF4275, PF4273 (part) and PF4274 as built".
- Seen: pin 22ba5d37ce.

### `lone-bend-near-axis-refused-or-short`

**A pin bug (the sweep's by-sides run): a section reaching within about 1.5e-5 of a lone bend's axis is refused, and a tip past the axis wider than the zone is built short.**

- Input: a lone bend of radius 2 about `+y` (no stretches), turned a quarter, 1 rad or `3 pi / 4`. (a) The 6 x 6 square reaching `e` past the axis, `|e|` 1e-5 to 1.5e-5. (b) The tip `(2 + e - 6, -3), (2 + e, 0), (2 + e - 6, 3)` closed 4 behind (its edges `atan(1 / 2)` off the axis's normal, `e` across where it crosses the axis), `e` 1.2e-5 to 1.7e-5.
- Truth: Pappus over the two sides of the axis, each turned on its own (research 88, "PF4089 as built"); the quarter-turned tip 414.6894386 at `e` 1.2e-5, 414.6891087 at 1.7e-5, 414.6889108 at 2e-5.
- solidcore (22ba5d37ce, release probe of `kernel-solidcore::sweep`): (a) "SMLib's result is not a closed solid" for the square at 1 rad, `e` -1.1e-5, -1.01e-5 and 1.2e-5, at `3 pi / 4`, `e` 1.42e-5, and a quarter turned, `e` 1e-5 (a quarter turned, 1.5e-5, 2e-5 and -2e-5 build the truth). (b) the quarter-turned tip builds 414.6893255 at `e` 1.2e-5 (1.1e-4 short), 3.3e-5 short at 1.4e-5, 414.6890687 at 1.7e-5 (4.0e-5 short); turned 1 rad, 7.2e-5 short at 1.2e-5 and "not a closed solid" at 2e-5. A quarter and `3 pi / 4` turned at 2e-5 and 2.2e-5 build the truth.
- scx: the tips wider than the zone (`e` 1.7e-5 and up) build the truth, Full clean (PF4089); those thinner are removed with a recorded bound.
- Evidence: research 88, "PF4089 as built (area-bend-tip-2)".
- Seen: pin 22ba5d37ce.

### `sector-sweep-depends-on-start`

**A pin bug (the sweep mitre): the same closed path gives a different body depending on where it starts.**

- Input: the sector of `sector-295-bar-round-mitre-error` at 296, 298 and 302 degrees under the bar `[-1.8, 4.5]`, the closed path started inside its arc (the arc split at a half and at a third of its angle) instead of at a corner.
- Truth: the swept set's area by two harnesses (PF3954's polygon union and polar integration), 275.806533 at 296, 276.086808 at 298, 276.406819 at 302, 1 high. A closed path's swept set does not depend on where the path starts.
- solidcore (1dd23931a8, release): started at a corner it is refused (`sector-295-bar-round-mitre-error`); started inside the arc it builds 273.775 (half) and 273.769 (third) at 296, 274.055 and 274.031 at 298, 274.375 and 274.296 at 302, about 2 short, with 16 to 20 faces.
- scx: restates a closed path started inside a piece from its first corner, the piece whole, so every start builds the same body: the swept set, Full clean, both arc corners named by `CornerNotMitred` (PF4039).
- Evidence: research 88, "PF4039 and PF4042 as built (area-sweep-wrong-1)".
- Seen: pin 1dd23931a8.

### `lines-sweep-depends-on-start`

**A pin bug (the sweep mitre), as `sector-sweep-depends-on-start` but round closed paths of lines: the body depends on where the path starts.**

- Input: a bar 1 high under the sections below, round the thin triangle (0, 0), (12, 0), (6, 1.5), the L (0, 0), (10, 0), (10, 4), (4, 4), (4, 10), (0, 10), and the stars {5/2}, {7/3}, {8/3}, {9/4} of radius 10, each closed path started inside a line (its middle, a third of it, or 1e-5 past its start) instead of at a corner.
- Truth: the union of each line's band cut by its two corners' mitre lines, by exact vertical-strip integration (research 88, "PF4124 + PF4125 as built"); it does not depend on the start: the triangle under the bar 3 or 6 wide on its inner side 9.0, under `[-1.5, 3]` 82.6705; the L under the bar 6 wide on its inner side 90.0; the stars under `[-1.5, 3]` 247.659, 303.789, 318.763, 371.364.
- solidcore (1dd23931a8, release): from a corner it builds the truth; started inside a line, the triangle 11.685 to 25.270 for 9.0 and 83.011 to 86.881 for 82.6705, the L under `[-6, 0]` (`[0, 6]` the other way round) 94.0 for 90.0 started in the middle of its third line, from (10, 4) to (4, 4) (from its first corner, or the middle of its first or second line, 90.0), the stars 1e-5 past a corner 248.563, 305.640, 319.149, 373.989; and started 1e-5 past a corner it refuses many bars ("SMLib sweep mitre: nothing is left").
- scx: restates a closed path started inside a line from its first corner (PF4039), so every start of the triangle and the stars builds the same body, the truth, Full clean; the L under a one-sided bar whose mitres meet is refused `MitresMeet` from every start (PF4021); a piece no longer than the zone is refused by `Path` (`FrameError::Piece`).
- Evidence: research 88, "PF4124 + PF4125 as built (area-sweep-star-1)" and "PF4125 fix round (sweep-star-fix-1)".
- Seen: pin 1dd23931a8; pin 22ba5d37ce (sweep-star-review-1: the triangle under `[-1.5, 3]`, the path reversed, 82.670451 from its first corner, the truth, 83.580 from the middle of its first line, 83.011 from a third of its second, 86.881 from 1e-5 past a corner; sweep-star-fix-1: the L 94.0 from the middle of its third line, both ways).

### `step-bspline-pcurve-on-spline-refused`

**The pin's STEP reader refuses a valid body whose trims are B-spline curves on B-spline surfaces: it finds no exact pcurve for them.**

- Input: SolidCraft's forms-prototype form with a hole (7 faces, 15 edges, 10 vertices: six bicubic patches of a bulged box and the hole's wall), written to STEP by scx (row PF3961).
- Truth: the body is a valid closed solid (scx's Full check: nothing wrong), volume 20020.2888; a reader must open what a writer wrote from a valid body.
- solidcore (1dd23931a8, `step` import): no solid, "pcurves failed on 3 of 7 faces ... not supported yet: no exact pcurve of a B-spline on a spline surface". So the pin cannot be run on the shell of this form.
- scx: reads its own record; shell -0.1 builds 14/30/20 (research 88, "PF3961 as built").
- Evidence: research 88, "PF3961 as built".
- Seen: pin 1dd23931a8.

### `leaning-cylinders-thin-lens-order-dependent`

**The pin answers two cylinders leaning a hair, overlapping under the resolution all along, by the order and the depth: refused, empty-refused, or a lens of half its volume.**

- Input: A, radius 12.5 on the z axis over z 0..10; B, radius 12.5 (or 5), height 6, its axis leaning `t` = 1e-6 about y (`(sin t, 0, cos t)`), its middle height on `(r1 + r2 - depth, 0, 5)`, so the overlap is `depth -+ 3e-6` at its ends; either seam on the ruling the two touch at or beside it (scx-boolean `parallel_cylinders_seam`, row `PF4035`).
- Truth: the overlap stays under the resolution (1e-5) over the whole height: a touch along a line. The common part is gone (empty, named and recorded); the differences are the operands and the union the two cylinders, each within the lens (3.3e-7 at depth 5e-6, 6.0e-8 at 1e-6; closed form integrated over the height).
- solidcore (1dd23931a8, release probe of `solidcore_ops::boolean`, B placed with `Body::transform`, one call per process): depth 5e-6: common part `ResultBoundsNoMaterial` in both orders, union `Status(1001)`; depth 1e-6, seams on the ruling: common part built in both orders, volume 2.94e-8 (half the lens, under the resolution), union 6 faces volume `va + vb`; r 12.5/5, depth 5e-6, B's seam at half the lens: A ∩ B `ResultBoundsNoMaterial`, B ∩ A `NotSolid`; depth 1e-6, A's seam a quarter turn off: `NotSolid` both orders. The differences build the operands.
- scx: the common part empty, named and recorded with a bound over the lens in both orders, every seam on the grid; the differences the operands (research 88, "PF4035 as built").
- Evidence: research 88, "PF4035 as built".
- Seen: pin 1dd23931a8.

### `sweep-overlaps-itself`

**A pin bug (the plain sweep): a section square to a path that comes back through the tube it swept is built in one piece, its walls through each other, and its volume counts the shared part twice.**

- Input: a rectangle `w` by `h` square to a smooth open path of lines and arcs that turns past half a turn and runs back through what it swept: e.g. a 2 by 1 rectangle up a 10 line, three quarters of a turn of radius 5 about `+y`, then 10 back square across the first leg (and the same rectangle off its centre by `(1.5, 0.3)`); the near-U-turn family of PF4127 (an arc of 4 to 5.8 radians with a lead and/or a tail line).
- Truth: the swept set. For the hook, Pappus less the block the crossing legs share once: `w h (l + t + 3 pi (rho - ox) / 2) - w^2 h` = 83.1239 (centred) and 68.9867 (offset). For the fuzz family, the swept set's volume sampled independently (6.4M jittered points tested against every section in closed form), e.g. 2698.9 +- 3.1, 1590.7 +- 1.9, 331.0 +- 1.4.
- solidcore (22ba5d37ce, release probe of `kernel-solidcore::sweep`): builds without a refusal, record and SMLib checks pass, volume the plain Pappus sum: 87.1239 and 72.9867 for the hook, 2747.97, 1596.68 and 391.33 for the fuzz cases (the overlap counted twice).
- scx: on main built Full-unclean (`FacesCross`); now sweeps the path in halves and unites them where the self-clearance guard does not prove the sections apart, Full clean at the truth (the hook to 1e-9, the fuzz cases within the sampler's error).
- Evidence: research 88, "PF4127 as built (area-bend-axis-1)".
- Seen: pin 22ba5d37ce.

### `weld-dimple-rim-not-a-hole`

**The pin builds a weld bead over a pocket under its toe but refuses one over a dimple of the same depth in the same place: a rim with no planar face beside it is never read as a hole.**

- Input: a rod of radius 15 about (50, 50) from z = 10 to 60, standing as its own part on a plate 100 by 100 by 10. The rod's side and the plate's top are welded round the foot with legs 6. Under the rod's strip there is either:
  - a ball of radius 2 about (50, 66, 13) cut into the side (a dimple), or
  - a box x 48..52, y 63..67, z 11.27..14.73 (a pocket at the same place and depth).
- Truth:
  - Neither cut crosses the joint, and the bead lies outside the rod, so the bead over either is the plain rod's ring.
  - That ring is 1922.64, the Pappus ring of the triangle of legs 6, within the build's fit.
  - Each cut is a hole under the toe, so each should be told.
- solidcore (22ba5d37ce, release probe of `solidcore_ops::bead::weld_among` and `holes_under`, one call per process):
  - the pocket builds 1922.6414 and is told as a hole;
  - the dimple is refused with `TooLarge { size: 1.268, kind: Leg, builds: false }` and `holes_under` tells nothing.
  - Cause: `rim_falls_away` proves a rim convex only beside a planar face, so the dimple, whose rim lies between two curved faces, stays in the face.
- scx: `hole_loops` proves the rim with `scx_bodyq::convex_along` on any faces. Both cuts build the plain ring to 1e-9 and both are told (`a_dimple_in_a_curved_face_on_the_strip_is_built_over_as_a_pocket_is`).
- Evidence: research 88, "weld-hole port slice 1 as built".
- Seen: pin 22ba5d37ce.

### `chamfer-past-wall-names-round-radius`

**The pin refuses a chamfer deeper than the block's walls by naming the corner rounds' radius, a distance far below the largest that builds.**

- Input: a 60 x 30 x 10 block with its four uprights rounded R2.5; the top loop (four straight edges, four quarter circles) chamfered 12.
- Truth: 12 is too large (the chamfer runs past the 10 mm walls). Every distance up to the walls less the fit margin builds: 3 (past the rounds' radius, #12127) and 9.99 both build, Full clean, 18 faces.
- solidcore (22ba5d37ce, release probe of `kernel-solidcore::chamfer`): refused "the chamfer's offset does not fit a face it runs along; it builds at a distance of 2.5 mm" (`refuse_irregular_balls`, the arc's ball on the R2.5 round). 9.99 builds.
- scx: carries the pin's answer (PF4290): it names 2.5, which builds. Naming the largest size that builds (9.99 here) is row PF4341 (X).
- Evidence: research 88, "PF4290 as built (wave-ball-1)".
- Seen: pin 22ba5d37ce.

### `closed-chamfer-varying-wedge-undersized`

**An older pin bug (fixed by the pin's #30839): a closed equal chamfer chain with no planar link, whose links' wedges differ, set every link back at one wedge and removed about a third too little.**

- Input: SolidCraft's hell.sc F20: the equal 5 mm chamfer of the three edges round the elliptic hole through the wall (a cylinder, a concave cylinder and a plane, smooth to one another), from `hell_before_f20.step` (40 faces, 92 edges, 52 vertices, volume 107394.667560208).
- Truth: setbacks of 5 along each face, the sections in the rim's normal planes, integrated independently (research 88, "PF4306 + PF4066 as built"): 955.97 removed (the integrator is good to about 1%: on the new pin's own rails it reads 968.87 for 976.67).
- solidcore (ba1011fe0d): 106769.219587612, 43/98/55, 625.448 removed (35% short), valid. solidcore 1dd23931a8 (#30839, `offsets_vary`): 106418.001814141, 46/105/59, 976.666 removed, the wall link split where its rail rolls off the concave cylinder onto the plane and back.
- scx: as the new pin (rows PF4066, PF4306), 106418.0018140, Full clean, until ruling D59 (each foot along its face's section); since PF5212 the pin's counts, D59's 955.91 removed (`chamfer-across-g1-seam-creased`).
- Evidence: research 88, "PF4306 + PF4066 as built".
- Seen: pin ba1011fe0d; fixed at 1dd23931a8.
### `divide-cap-starves-the-range-end`

**The pin's display mesh divides a face's direction and an edge depth first up to their caps: past a cap the lines (segments) all lie at the start, and the rest of the face (edge) is one interval.**

- Input: brep-bench sweep/helical-pipe-forty-turns: a disk of radius 1 swept along a helix of radius 10 rising 5 a turn, 20 or 40 turns, display plan at a chord of 2.5e-4 (row PF4324).
- Truth: the wall is a tube of radius 1 about the helix; any mesh of it whose lines run its whole length is within a few hundredths of a millimetre of it at that lattice (scx after the fix: 0.044 at 20 turns, 0.164 at 40, the volume within that sag over the area).
- solidcore (22ba5d37ce, `solidcore_tess::plan`, release probe): `mesher::uv::split` stops halving once it holds `MAX_LINES` (8192) lines and keeps the intervals left on its stack whole, so along the helix every line lies in the first half of the wall and the second half is one interval; `mesher::edges::bisect_at` does the same at `MAX_EDGE_NODES` on the seam. Triangles cross half the pipe: `over_tolerance` sag 1.12 at 20 turns, 14.1 at 40 (2 turns: 2.25e-3, under the cap).
- scx: past a cap the direction (edge) is divided again level by level and the room left goes to failing intervals evenly along it (`scx_tess::sampled::Reads::divide`, the edge's sampled arm in `scx_tess::edge`); scx carried the pin's depth-first division until PF4324.
- Evidence: research 88, "PF4324 as built (area-ph2-tess-3-1)"; scx-make `helix_tess::a_thinned_sampled_grid_is_capped_and_named`.
- Seen: pin 22ba5d37ce.

### `torus-sphere-near-tangent-whole-sphere`

**Where a sphere lies nearly tangent inside a ring torus's tube, the pin's intersection is the whole sphere: it drops the band of the sphere outside the tube, even where that band is twice the zone thick.**

- Input: the ring torus R 0.6, r 0.03, and a sphere of radius 0.03 + 1e-5 centred 0.6 + off from the axis at angle 0.7, with off 0, 1e-5 or 2e-5 (the PF3963 grid).
- Truth (quadrature of the lens areas per height, two independent codes): the intersection is 1.13208523e-4 at off 0 and 1.13208098477e-4 at off 1e-5. The sphere stands out of the tube by up to 1e-5 + off, a band of 1.95e-9 and 2.37e-9.
- solidcore (22ba5d37ce, release probe of `and`): 1.13210470568e-4 at all three offs, which is 4/3 pi (r + d)^3 to 1e-15, the whole sphere. At off 1e-5 its traces find 6 near-tangent curves, but the result still drops the band.
- scx: at off 1e-5 it keeps the band (1.132080984858e-4, Full clean, rows PF3963 and PF4347). At off 0, where the band is at most the zone thick, it builds the whole sphere as the pin does, but without the warning that the 12-12 sub-resolution ruling asks for (row PF4382, X).
- Evidence: research 88, "ph2-ssi-march-5 slice 1 as built".
- Seen: pin 22ba5d37ce.

### `mitred-tube-corners-coincident-edges`

**Rounding a square tube's eight long corner edges 5 with mitred turns, the pin builds a body whose edges lie within the coincidence distance of one another: its own check fails it.**

- Input: SolidCraft's `a_tube_saved_with_the_old_auto_turn_keeps_its_swept_corners`: a swept square tube (volume 176147.453916660), its eight corner edges rounded 5, turn `Mitre` (sc-calls case `blend_with-6ee09f97a7e4`).
- Truth: a valid body of volume 172284.62086 (both kernels agree on the volume to 1e-9), with no two edges within the coincidence distance.
- solidcore (22ba5d37ce, release probe of `blend_with`): 30 faces, 67 edges, 32 vertices, volume 172284.6208578; its check fails the body (coincident edges, `SmFace` tests 33 and 34).
- scx: the same volume, 26 faces, 67 edges, 32 vertices; Full fails it with `EdgesWithinCoincidence`. Building it clean is row PF4418 (X).
- Evidence: research 88, "PF4403 slice 1 as built (area-sc-defects-1)".
- Seen: pin 22ba5d37ce.

### `barrel-shell-11-loop-gap-refusal`

**Shelling SolidCraft's barrel 11 inward with the bottom open, the pin refuses on its loop-gap check, although the result is a valid body: the barrel with a sealed lemon void.**

- Input: SolidCraft's barrel (an arc of radius 24 about `(-10, 13.4)` from `z = 0` to `26.8`, two flat caps, turned about `z`), shelled 11 inward, the bottom cap (centroid `(0, 0, 0)`, normal `-z`) open, Join::Extend.
- Truth (closed form): the inner meridian is the arc of radius 13 about `(-10, 13.4)`. It crosses the axis at `z = 13.4 - sqrt(69)`, and the top moves down to 15.8. The side is 7.28 from the axis at the floor, so the cavity does not reach it. The result is the barrel less that lemon, a void: two shells, volume 13479.281804002.
- solidcore (22ba5d37ce, release probe of `shell` on scx's STEP of the barrel): `OffsetRefused { face: Some(1), why: LoopGapUncertified }`. At 12 the same probe builds the same shape (volume 13610.976066038, the closed form).
- scx: builds it, Full clean, two shells, the closed-form volume within 1e-6 (`scx-offset` `sc_b12::barrel::walls_of_11_and_12_seal_the_lemon_cavity_off_the_open_floor`, row PF4466). SolidCraft's barrel test expects 11 to refuse, taking the pin's refusal as a vanished cavity.
- Evidence: research 88, "PF4466 as built (area-shell-3da9-1)".
- Seen: pin 22ba5d37ce.

### `hollow-cube-half-wall-offset-builds`

**Moving every face of a hollow cube in by half its wall, the pin builds a body where nothing is left.**

- Input: a 20 cube less a centred 10 cube (wall 5, volume 7000), every face offset by -2.5 (`offset_faces`).
- Truth (closed form): the outer cube shrinks to 15 and the cavity grows to 15: no material is left.
- solidcore (22ba5d37ce, release probe of `offset_faces`): builds, volume 6750. Its room test certifies room behind the faces; at -3 it refuses `NoRoom`.
- scx: refuses `NoSolid` (`scx-offset` `offset_by_shell::a_cube_with_a_cubic_cavity_offsets_shell_by_shell`). Its room search finds the point but cannot certify it, so the refusal is not renamed `NoRoom`.
- Evidence: research 88, "PF4533 as built (area-sc-shell-3 slice 2)".
- Seen: pin 22ba5d37ce.

### `apex-round-past-rim-refused-too-large`

**Rounding the apex edge of a triangular hole whose tip reaches into a disc's rim round, the pin refuses the round as too large and offers a fit, although the round fits: its rails stay on the hole's walls and its face lies wholly under the disc's top.**

- Input: SolidCraft user design bl16case: a disc r50 x 10 (z 0..10), its top rim rounded r10 (the torus takes the whole side, the top is the disc r < 40), a triangular hole (-10, 0) (10, 0) (0, 42) through it; the hole's apex edge (a concave vertical line, 26.78 degrees between its walls, z 0..sqrt(96), ending on the torus) rounded r2.
- Truth (closed form): the ball's axis lies 2 / sin(a) from the apex (a = atan(10 / 42)), its feet at rho 33.884 and its arc at rho 35.365 at most, so the round's face lies under the top plane, 4.6 from the torus. The body is the disc less the triangle with its apex rounded r2: the top plane and the torus close over the filled tip. It adds the tip region (area 4 (4.2 - pi / 2 + a) = 11.451787416) times its height (10 under the plane, the torus's height past rho 40), 114.485981986 in all: 7 faces.
- solidcore (pin a10f65bfd5, SolidCraft v0.64): refuses, "the fillet is larger than the faces beside its edges allow, at the edge at (0.000, 42.000, 4.899); it builds at a radius of 0.490188 mm" (`blend::fillet_executive::session::finish`). The fit is the radius at which the rails reach the plane / torus seam circle (rho 40, 0.4901976 in closed form): the pin takes the rails' end only on the end face the edge ends on.
- scx: builds it (row PF4687): the region kept in the torus's convex hull, whose disc is the top face (`scx-blend` `apex_round_past_rim`). Recorded beyond the pin as row PF4688 (X).
- Evidence: research 88, "PF4687 as built (area-bl16-user-1)".
- Seen: pin a10f65bfd5.

### `apex-round-past-round-tangent-refused-too-large`

**Rounding the apex edge of a triangular hole whose tip ends on an earlier round of the top's edge, the pin refuses the round as too large once its rails reach back past that round's tangent line onto the flat top, although the round fits: its face lies under the flat top and the earlier round.**

- Input: SolidCraft user design sharp_corner_in_fillet: a block 30 x 40 x 10, its top back edge (y 40, z 10) rounded r6 (its band on the top y 34..40), a triangular hole (9, 5) (21, 5) (15, 35) through it; the hole's apex edge (a concave vertical line, 22.62 degrees between its walls, ending on the r6 cylinder at z = 4 + sqrt(35)) rounded r 0.3, 0.5 or 1, or chamfered d 1.5.
- Truth (closed form): the round fills the hole's tip, plan area r^2 (cot h - (pi - 2h) / 2) (h = atan(0.2)), under the flat top z 10 before y 34 and the r6 cylinder past it: +3.2611537578 (r 0.3), +9.0637125305 (r 0.5), +36.2632067775 (r 1).
- solidcore (pin 0c0da31e54): refuses, `TooLarge { size: 0.20395, why: EndOverflowsSideEdge }` for every round (0.20395 = sin h / cos^2 h, where the feet reach y 34) and `TooLarge { size: 1.01975 }` for the chamfer (1 / cos h). The same block with a 90-degree pocket corner at (10, 35) builds in the pin (r3 +19.2608082919, correct).
- scx: builds the rounds (row PF5188): the region kept in the slab of the r6 cylinder and the flat top (`scx-blend` `apex_round_under_two_faces`). Builds the chamfers too (row PF5189, `acute_apex_overflow`), ended as the rounds are: d 1.2 +2.7664452174, d 1.5 +4.3241375251, d 2 +7.6895221404, each its closed form (the plan's width `2 (35 - y) tan h` times the top's height over y) to 1e-10; d 1 +1.9202914514 and the pocket corner's d 1.5 +11.2151218559 equal the pin's. Builds the G2 (curvature) rounds too (rows PF5189, PF5204, `acute_apex_overflow`): r 0.5 +9.0637125305 and r 1.5 +81.5956971919, the closed form (the G2 section's equal-area plan `r^2 (cot h - (pi - 2h) / 2)` under z 10, less the wedge's part under the r6 cylinder past y 34) to 1e-6; r 0.2 +1.4478895316, the pin's.
- solidcore, G2 (pin 5f720d856c, `Blend::Curvature` on the apex edge after `Blend::Round` r6): r 0.1 +0.3610750485, r 0.2 +1.4478895316, r 0.2036 +1.5005736617 built and valid; r 0.21, 0.5 and 1.5 refused `TooLarge { size: 0.20395078054, kind: Radius, why: EndOverflowsSideEdge }` (and the circular r 0.5 the same), valid input. The pocket corner: G2 r 0.5 +0.5329117906 (= scx), r 1.5 refused `TooLarge { size: 0.99999, why: EndOverflowsSideEdge }`.
- solidcore, R1 G2 (pin 5f720d856c, R1 `Blend::Curvature` r6, then the apex edge): round r 0.2 +1.4501393594 and chamfer d 1 +1.9225763080 built; round r 0.5 and 1.5, G2 r 0.5 and chamfer d 1.5 refused `TooLarge` (0.20395 / 1.01975), the same limit.
- scx, R1 G2 (row PF5189): builds them, the region kept under R1's G2 band and the flat top (`crease_end::Band`): round r 0.5 +9.0659974676, r 1.5 +81.5979821287, G2 r 0.5 +9.0659974676, chamfer d 1.5 +4.3264224619 (closed form: the plan area under z 10 less 5.006e-4 under the band), Sample and Prove alike (`acute_apex_overflow::the_apex_fills_under_the_top_and_an_earlier_g2_round`).
- Evidence: research 88, "PF5188 as built (area-overflow-trim-1)", "PF5204 as built (area-rim-nurbs-1)" and "PF5189 G2 R1 as built (area-apex-round-1)".
- Seen: pin 0c0da31e54; G2 pin 5f720d856c.

### `rim-edges-reads-past-four-fin-edge`

**Asked for the outline of a face set where an edge is used twice by the set and also met by faces outside it (a four-fin, non-manifold edge), the pin drops that edge from the rim and returns an outline that reads past it silently.**

- Input: four fins meeting on one edge; two of them form the face set, the other two lie outside it (`scx-make` test `outline_cuts_rims::a_rim_edge_with_two_faces_across_it_is_not_manifold`).
- Truth: the set's boundary at that edge is not a manifold rim (two outside faces meet it), so no single outline is defined there; the operation should say so.
- solidcore (pin a10f65bfd5): `measure::rim_edges` keeps only edges with `on_set == 1`; this edge has `on_set == 2`, so it is not on the rim and the outline call returns an empty cut list with no refusal.
- scx: takes the pin's `on_set == 1` rule for ordinary edges (row PF4628, so a sheet's free edge is on the rim and is refused as OneSided), but keeps an edge used more than once by the set that an outside face also meets on the rim, and refuses it as NonManifold (`scx-bodyq` `rim_edges`).
- Evidence: research 88, "PF4628 sc-911 G35 part b, slice 1 as built (12-16, area-sc911-g35b-1)".
- Seen: pin a10f65bfd5.

### `countersink-on-tangent-plane-sub-res-wall-silent`

**A countersunk hole sketched on a plane a hair inside a large cylinder's side leaves a wall thinner than the resolution over the countersink's rim, and the pin says nothing about it.**

- Input: SolidCraft's `countersunk_hole_on_plane_tangent_to_cylinder_succeeds_across_tolerance_band` and its `_with_flip_` twin: a ring sector of outer radius 1000, a countersunk hole (bore 6.6, countersink 12.4 at 90 degrees) sketched on the plane tangent to the outer side, the side standing `eps` past that plane (`eps` 1e-9 to 1e-6).
- Truth (closed form): the countersink's rim lies in the plane, so over the rim the cylinder's cap past the plane stands at most `eps - y^2 / 2000` thick, `y` the distance from the tangent line: a wall thinner than the resolution (1e-5) for every `eps` in the band, between the countersink's void and the outside. At `eps = 0` the rim only touches the side, at two points per hole: nothing is left between them.
- solidcore (pin a10f65bfd5, SolidCraft v0.64): builds every case with no warning; the test asserts that.
- scx: at `eps = 0` builds the hole with no warning (PF4072: the rim's point touches are proved exact, no lens is recorded). For `eps > 0`, where the wall over the rim is read as thinner than the resolution (the flip twin's dumps at `eps = 4e-7`), it merges the wall into the faces beside it and warns `FeatureRemoved` ("a face narrower than the model's resolution was merged ..."), as Brett's 12-12 sub-resolution rule asks; the pin removes nothing there and says nothing. The SolidCraft tests should accept that warning for `eps != 0` (swap-time item, sc-911 G25). The wall's own exact build, past the pin, is row PF4765 (X).
- Evidence: research 88, "PF4072 as built (area-sc911-g25-2)".

### `planar-boolean-refit-past-zone-wrong-region`

**Not reproduced (12-16, PF4769): cutting a planar region by another whose boundary runs 6e-6 to 1e-5 outside one of its curves, the pin's planar regions Boolean was recorded answering a wrong region at 6e-6 and 8e-6; with the test's operands it answers the true sliver at the case's call tolerance, and errs only at smaller tolerances.**

- Input: SolidCraft sc-911 G26 [45] (`an_elliptical_cut_out_crosses_a_fold_across_slanted_edges`): a = a zone piece (one cubic, SolidCraft's refit of an ellipse arc, plus two lines), b = the elliptical cut-out. a's cubic lies 3.9e-6 to 1.47e-5 outside b's cubic. The operation is a - b, with a moved a further distance d outward along the cubic's mean normal (`scx-planar` test `one_curve_overlap`, b cut down to its one cubic and lines clear of a).
- Truth: a - b is the sliver between the two curves, its area growing by the cubic's length (0.1296) per unit of d: 2.3276e-6 at 6e-6, 2.5867e-6 at 8e-6, 2.8459e-6 at 1e-5, 4.1416e-6 at 2e-5, 8.0286e-6 at 5e-5 (a numeric integral across the curves). For edges within the section tolerance (2 x zone) the sliver is empty within that tolerance (d up to 5e-6).
- solidcore (pin 45f4a1dfd5, `planar_regions_boolean`, the test's operands), by call tolerance:
  - d 0 and 5e-6: empty at every tolerance from 1e-7 to 1e-4 (correct within its section tolerance);
  - 6e-6 and 8e-6: an error ("an edge not read exactly in the plane") at 1e-5 and below; at 1.887e-5 (the case's own call tolerance) and 1e-4 the true sliver, two cubics, 2.327237e-6 and 2.586259e-6;
  - 1e-5: the error at 1.887e-5 and below, the sliver at 1e-4 (2.845263e-6);
  - 2e-5 and 5e-5: the sliver at every tolerance (4.141561e-6, 8.028595e-6).
- The first record (pin a10f65bfd5, a region of area 1.3e-4 with 2 segments at 6e-6 and 8e-6; slivers of 3.462e-6 and 7.348e-6 at 2e-5 and 5e-5) was taken with b the whole ellipse of 124 cubics from the case's dump, which is no longer kept. Its slivers are 0.68e-6 under the truth for the test's operands at both shifts, so it measured other operands; the pin's planar Boolean is unchanged between a10f65bfd5 and 45f4a1dfd5. The wrong region is not reproduced with the test's operands at any tolerance; a refusal below the call tolerance is all that stands.
- scx: empty for d up to 5e-6, as the pin (row PF4746); the sliver from 5.5e-6 out (PF4769, research 88 "PF4769 as built"), within 0.53% of the truth at 6e-6 and 3e-10 from 8e-6 out.
- Evidence: research 88, "PF4746 as built (12-16, area-sc911-planar-2)" and "PF4769 as built (12-16, area-sliver-45-1)".
- Seen: pin a10f65bfd5 (first record); 45f4a1dfd5 (not reproduced).

### `torus-edge-on-views-left-uncertain`

**Seen across its axis, a torus's drawing is left partly uncertain by the pin, and the edges of a slab under a thin, large tube are left uncertain where the tube covers them, though the closed form decides every point.**

- Input: (a) the torus R 4 r 1 seen along X and along Y; (b) the torus R 1e6 r 0.01 over a slab, seen from above (`scx-hlr` tests `pin_cases::a_torus_seen_across_its_axis_has_no_uncertain_span` and `pin_cases::a_tube_hides_exactly_the_points_within_its_radius_of_the_spine_seen_from_above`).
- Truth: a point of the slab's top edges is hidden exactly where it lies within r of the spine; the torus's own lines are decided by its closed form. Hidden, not uncertain.
- solidcore (pin a10f65bfd5, `hlr::hidden_lines`): (a) along X, 14 uncertain pieces (12 covered by other lines, 2 tiny drawn ones at t ≈ pi on the rims); along Y, 4 uncertain. (b) The tube-covered stretches of the slab's top edges are Uncertain, none hidden; the slab's edge-on side and bottom edges are uncertain (and covered) in every tube case. Its grazing flags on quadric and torus hits send these points to uncertain.
- scx: decides them all (Hidden where the tube covers them): the quadric and torus grazing flags are left out, the plane's kept (PF4721 slice 1, move-hlr-1).
- Evidence: research 88, "PF4721 slices 2-3 as built (12-16, area-move-hlr-2)" (pin probe); row PF4711.
- Seen: pin a10f65bfd5.

### `crossed-cylinders-shell-past-five-eighths-refused`

**Shelling SolidCraft's `fuzz_seed_158_shell` (a box notched by one lying cylinder, a tower, and a second lying cylinder joined across the notch's end wall through the open bottom plane) inward by 1.5, the pin refuses. Whether a valid shell exists there is not yet derived.**

- Input: the naming corpus design `fuzz_seed_158_shell`, step 8, `face.shell` of the bottom face (z = 0) by 1.5, Join::Extend; and the pin test's reduced body (`crossed_cut_and_join_cylinders`, solidcore#3454) from 0.75 up.
- Truth: not derived. Past 5/8 the join cylinder's inset (r 3.75 - t) no longer meets the notch's end wall's inset, so the pin's `past_opening` construction does not apply; the mitred cavity of the reduced body would leave the join cylinder's cavity wholly below the open plane.
- solidcore (pin a10f65bfd5, release probe): refuses the full design at 0.5 and 1.5, and the reduced body from 0.75 up (`OffsetRefused`, "a gap in its offset's loops cannot be bridged").
- scx: refuses too ("a wall of 1.5 mm does not fit") and the reduced body from 0.63 up; it builds 0.05-0.62 as the pin (row PF4621). Recorded beyond the pin as row PF4736 (X).
- Evidence: research 88, "PF4621 as built (12-16, area-sc911-g27-3)".
- Seen: pin a10f65bfd5.

### `thread-groove-arcs-not-helix-volume`

**A modelled thread's groove is swept by the pin as walls of 16 rational-quadratic arcs per turn, not as helices. Where a chamfer leaves the stock at a radius with a height that is not a whole number of pitches, the threaded body's volume is off the closed form, by an amount that depends on the groove's phase.**

- Input: SolidCraft's `revolve-360-cut.sc` (sc-911 G12 [67], `a_whole_turn_revolve_cut_from_a_whole_turn_revolve_body_builds`). Thread1 is M27 x 3, modelled, with no class and `tip: start`, on the flange (radius 13, z 0 to 12, kept as drawn under the basic major radius 13.5). Its start is chamfered at 45 degrees from r_f = 13.5 - 17H/24, and the basic groove is swept 6 turns from z = -3 (`scx-make` test `thread_chamfered_start`).
- Truth: a screw sweep of a section that lies in a plane through the axis takes the share w(r)/P of every circle it crosses. The removed volume is therefore 2 pi/P times the integral of r w(r) h(r) dr, with h(r) the stock's height at r. After Thread1 the body holds 13955.215819726393. The polynomial antiderivative and `thread_cov.py`'s helix integration agree on this to 1e-12.
- solidcore (pin 45f4a1dfd5): the groove walls are rational quadratics, 16 arcs per turn.
  - Integrated exactly by `thread_cov.py`'s method for 017, they give 13955.215802054568.
  - The pin's own body after Thread1 measures 13955.215802037379. That is 1.7e-8 from the arcs value and 1.769e-5 under the closed form.
  - The design's final volume differs by the same amount, 1.768e-5: the pin gives 8854.30886576782 and scx gives 8854.308883448. The later features add nothing to the gap.
- scx: its screw is exact, and its body after Thread1 measures 13955.215819697114, 2.9e-8 from the closed form (the same as Revolve1 measures from its own closed form, 3.1e-8).
- Row: PF4798 (X).

### `delete-corner-round-of-tangent-chain-refused`

**Deleting a pocket's upright corner round where it runs down onto a floor round, the pin refuses and asks for the whole tangent chain of rounds. The pick has a valid result: the body rounded at the floor edge alone.**

- Input: an 80 x 80 x 30 block less a triangular pocket (-20, -20) (20, -20) (-20, 25) from z 10 up. The floor edge on the first side is rounded r3, then the upright corner at (20, -20) is rounded r5 in a second ask, so the corner round ends tangent on the floor round. Delete Face on the corner round (a cylinder r5).
- Truth: the walls close to their sharp corner, and the floor round runs on to the far wall. It ends there on a quarter of the ellipse that the wall cuts from its cylinder. This is the body rounded at the floor edge alone: 174076.1062170985, 11 faces.
- solidcore (pin 45f4a1dfd5): refuses with "face 11 (a cone), borders face 10, a cone: to remove a tangent chain of rounds, select all the round faces. Include face 10 …" (`kernel-solidcore` `delete_face::heal_selection_joining`, the curved-neighbour refusal).
  - `delete_rounds` does not take a lone round of the chain.
  - `trim::remove_extending_neighbours` reports status 1001: "the faces along the loop, extended by 40, do not enclose it".
  - The retrying form gives no body; its last try is at 1.8289.
  - The refusal costs 48.4G instructions.
- scx: builds the truth with a band closure, the far wall as the cap (row PF2808; `scx-blend` `delete_corner_round`). Recorded beyond the pin as row PF4828 (X).
- Evidence: research 88, "PF2808 as built (area-delete-faces-1)".
### `screw-off-hole-past-two-zones-union-refused`

**The union of a plate and a screw whose shank stands 2.2e-5 to 1e-4 off its hole (tilted or not) is refused by the pin.**

- Input: the plate and screw of `screw-crevice-union-refused-or-invalid`, the shank moved `d` along -y, `d` 2.2e-5, 3e-5, 5e-5 or 1e-4, and optionally tilted by a slope `s` (1e-10 to 1e-6) toward +y about its head (`crates/scx-boolean/tests/interference.rs`, `a_tilted_screw_off_its_hole_past_two_zones_checks_clean`); their union, either order.
- Truth: past twice the zone the walls cross at two exact lines (curves under a tilt), and the union is the plate and the screw less the shank's crescent in the plate: `V(plate) + V(screw) - 3 (pi 1.5^2 - lens(m))`, `m` the shank's offset at the plate's mid-height (`d + 1.5 s`).
- solidcore (pin 45f4a1dfd5, release probe): refuses with status 1001 (`SM_ERR`) at every such `d`, tilted or not, both orders; it builds `d` 0, 3e-4 and 1e-3 (its full check clean).
- scx: builds each to the closed form within 1e-7, clean under its contract; its full check lists nothing since PF2766 (before it listed `FacesCross` for the tilted ones).
- Evidence: research 88, "PF2766 as built (12-16, area-faces-cross-1)". Row PF4839 (X).
- Seen: pin 45f4a1dfd5.

### `window-round-corners-grown-by-radius-refused`

**Growing a plate with a through window whose corners are rounded to `rho` by exactly `rho` (rounded offset), the pin refuses; the grown body exists and has a closed form.**

- Input: a 40 x 30 x 4 plate less a 20 x 14 window through it, corners rounded 2 (`(10, 8)` to `(30, 22)`), offset by 2, Join::Round (SolidCraft's `offset_solid`).
- Truth (closed form): the plate grown by a ball of radius 2, less the window moved in by 2 through the plate, less over each rim the space the rounded outset leaves open above the rim's plane; at `d == rho` each corner's tube pinches to a horn at the rim's plane. V 10309.328414187195, A 3950.4611554159137 (`opening_above` in `crates/scx-offset/tests/round_corner_pinch.rs`).
- solidcore (pin 45f4a1dfd5, release probe of `offset_solid`): refuses, Status 1001. The same corners in a pocket (one rim) build at the closed form (#33289's `tube_pinch`).
- scx: builds the closed form, Full-clean, 8 horn patches (row PF4824; `scx-offset` `round_corner_pinch::a_windows_round_corners_grown_by_their_radius`). Recorded beyond the pin as row PF4832 (X).
- Evidence: research 88, "PF4824 as built (12-16, area-offset-pinch-2)" and "PF4833, PF4825, PF4832 as built (12-16, area-dimple-ssi-1)".

### `law-round-closed-shell-invalid`

**A closed inward shell of a cone whose top rim has a varying rolling-ball law round gives the right volume, in a body that fails solidcore's own check.**

- Input: SolidCraft's `shell_regressions` `a_closed_shell_of_a_cone_with_a_variable_rim_round_is_never_the_solid_unchanged`. A cone runs from r 2 at z 0 to r 1 at z 3. Its top rim is rounded by a degree-1 rolling-ball radius law, 0.14 / 0.28 / 0.14 (knots 0 0 0.5 1 1) from the rim's vertex. It is then shelled 0.12 inward with no face open.
- Truth: the inward offset of a rolling-ball round is the round about the same ball centres, with radius less the wall. The rounded solid holds 21.964164063 and its cavity 16.963968498, so the hollow is 5.000195565. Each figure is a meridian-section integral (the corner triangle less the union of the ball sections), converged to 1e-9.
- solidcore (pin 45f4a1dfd5, kernel run alone, `Contract::Closed`): 5.000196 in two shells, which its check refuses (`check(CheckLevel::All)` not valid). Under `Contract::Proved` it refuses the input (`NotSolidBecause(PointersInvalid)`). SolidCraft at the pin refuses the shell, naming the lost cavity.
- scx: 5.000195565 in two shells. The Full check finds nothing, and its undecided list holds only the law pieces' crease, as for the input round. The wall is 0.12 at the law's 0.14 and 0.28 stations (`crates/scx-offset/tests/closed_shell_no_cavity.rs`).
- Row: PF4819.
- Evidence: research 88, "PF4819 as built (12-16, area-law-shell-1)".
- Seen: pin 45f4a1dfd5.

### `touch-within-zone-union-not-manifold`

**Uniting a block, a pin (cylinder or cone) and a rib whose side the pin's wall touches within the resolution along a line, the pin's union is not manifold, and an offset of the block's bottom then refuses (`Argument`).**

- Input: the PF111 rib and pin (`scx-local` tests `block_on_pins`, `block_on_a_cone_beside_a_leaning_rib`): a 4 x 4 x 1 block over z 0..1; a pin r 0.07 over z -0.14..0 with its wall `k` resolutions off the rib's side x = 1 (k 0 to 1), or a cone r 0.07 narrowing by 0.02 over 0.15 whose generator stands `k` resolutions off a rib leaning to follow it; the bottom offset by d 0.07, -0.05, -0.5 (cylinder) or 0.07, -0.05, -0.1 (cone).
- Truth (closed form, cylinder): `16 (1 + d) + (0.14 - d)(0.8 + pi r^2)`, one solid; cone: the union of the same operands with the block's bottom at the moved plane (an independent boolean of exact operands), one solid.
- solidcore (pin 45f4a1dfd5, all fixes, release probe): the union has 14 faces and 29 edges and `check_solid` reads it NotManifold; `offset_faces` refuses `Argument` under Proved and Closed at every d for k 0 to 1 (also on a10f65bfd5). At k 2 and 20 it builds the closed form. The refusals cost 13.1M (cylinder) and 12.3M (cone) instructions:u per op.
- scx: the union reads the touch as one four-fin line, a valid solid; the replace builds every case to the closed form or the union's volume (cylinder rel error under 1e-9, cone exact), class Solid (row PF3021).
- Row: PF4842 (X).
- Evidence: research 88, "PF3021 as built (12-16, area-replace-record-2)".
- Seen: pin 45f4a1dfd5.

### `offset-leaning-hole-through-both-sides-refused`

**A leaning hole near a block's side, widened by 4 so that it breaks through the side at both the top and the bottom, is refused by solidcore's face offset.**

- Input: scx-offset `crossing_lenses` `a_leaning_hole_widened_through_the_side_cuts_the_tops_ellipse` (`leaning_hole(3.0)`: a 9000 block with a leaning hole of radius 3 near its side), the hole's face offset by -4 with `Join::Extend`.
- Truth: the block less the leaning hole of radius 7, `leaning_hole_volume(7.0)` = 7560.56977396558 (closed-form sections by Gauss quadrature; a 200k-step midpoint sum agrees), one solid.
- solidcore (pin 22d4cd3e4c): refuses. At widenings 1 and 2.5, where the hole reaches only the top's side, it builds the closed form to 1e-9.
- scx: 7560.569773965774, the closed form to 1e-9, class Solid (the grown hole breaks through the side, `scx_offset::breakthrough`).
- Row: PF4854 (beyond pin on that row's case).
- Evidence: research 88, "PF4854 as built (12-16, area-offset-breakthrough-1)".

### `law-round-shell-wall-folds`

**A closed inward shell thicker than a varying rim round's least radius is refused (`WallFolds`), where the true cavity is sharp there.**

- Input: the cone of `law-round-closed-shell-invalid` (r 2 at z 0 to r 1 at z 3), its top rim rounded by the degree-1 rolling-ball law 0.08 / 0.28 / 0.08 (knots 0 0 0.5 1 1) from the rim's vertex, shelled 0.12 inward with no face open. Also the law 0.06 / 0.10 / 0.06, under the wall all round.
- Truth: the inward offset of a rolling-ball round is the round about the same ball centres at the law less the wall; where that is zero or less the ball is gone and the moved top and side meet at a sharp edge (a constant round of `r <= t` likewise). Rounded solid 21.970048126, cavity 16.965552792, hollow 5.004495334 (meridian-section integrals, balls of no radius dropped, 1e-9). Under the wall all round the cavity is the moved frustum, 16.969267602 in closed form, hollow 5.017965314.
- solidcore (pin 22d4cd3e4c, `shell_with` under `Contract::Closed`, release probe): refused `WallFolds { largest: 0.08 }` and `WallFolds { largest: 0.06 }`.
- scx: 5.0044953339 and 5.0179653140 in two shells (Prove), Full check clean; the cavity's round runs to zero where the law meets the wall and its rim is sharp beyond (`crates/scx-offset/tests/closed_shell_no_cavity.rs`).
- Row: none (scx gives the right answer, built in PF4879).
- Evidence: research 88, "PF4879 as built (12-16, area-law-collapse-1)".
- Seen: pin 22d4cd3e4c.

### `law-round-low-at-vertex-refused`

**A varying rolling-ball round on a closed rim whose law falls halfway round and rises back to the rim's vertex is refused.**

- Input: the same cone, its top rim rounded by the law 0.28 / 0.08 / 0.28 (knots 0 0 0.5 1 1) from the rim's vertex: the mirror in angle of 0.08 / 0.28 / 0.08, which the pin rounds.
- Truth: the round of 0.08 / 0.28 / 0.08 turned half a turn about the axis: 21.970048126.
- solidcore (pin 22d4cd3e4c, `fillet_variable_from`): refused `LawCornerWhereItCloses`, cause `BlendFailed` (`stage_failed: a law corner piece has no face`).
- scx: rounds it, 21.9700481 (Prove), and shells it as the case above.
- Row: none (scx gives the right answer, built in PF4879).
- Evidence: research 88, "PF4879 as built (12-16, area-law-collapse-1)".
- Seen: pin 22d4cd3e4c.

### `hair-wedge-just-over-resolution-empty`

**A cube cut by a plane a hair steep through its top's middle comes back empty when the wedge it leaves is a little thicker than the resolution at its end.**

- Input: the cube (-5,-5,-10)-(5,5,0) less the block (-20,-20,-30)+(40,40,30) turned atan(s) about x, so its top is z = s·y (the pin's #33546 test `a_wedge_a_hair_steep_is_cut_or_empty_never_refused`), for s just over 2e-6.
- Truth (closed form): the wedge under the half of the top where y < 0, volume 125 s, 5 s thick at its end. At s = 2.0000001e-6 and 2.000001e-6 it is 1.00000005e-5 and 1.000005e-5 thick there, above the 1e-5 resolution, so it stays (Brett 12-10, ruling (e): nothing at or above the resolution is removed).
- solidcore (pin 22d4cd3e4c, all fixes, release probe): empty (`None`) up to and including s = 2.000001e-6. It builds the wedge, manifold and at 125 s, from 2.00001e-6 on.
- scx: empty, with a FeatureRemoved warning and a record, up to s = 2e-6, where the wedge is no thicker than the resolution and its faces are within the coincidence reach (PF4881). From 2.0000001e-6 on it builds the exact wedge, at 125 s.
- Row: PF4898 (X).
- Evidence: research 88, "PF4881 as built (12-16, area-hair-wedge-1)".
- Seen: pin 22d4cd3e4c.

### `revolution-angle-from-u0-pole-normals-off`

**solidcore's analytic revolutions measure the GPU angle from u = 0, so a sphere's pole normals far from the origin are off by more than SolidCraft's bound in f32.**

- Input: SolidCraft G18 [189], a sphere's display plan moved by a rigid placement (37 mm from the origin), pole faces drawn on the GPU in f32.
- Truth: the sphere's normals at the pole.
- solidcore (pin 22d4cd3e4c): the revolution's angle is measured from u = 0, so the pole normals are 2.05e-3 off at 37 mm (SolidCraft's bound is 2e-3). Its torus seam is estimated at about 4e-3 off (not measured).
- scx: pole and apex faces are drawn as `PlanSurface::Revolved` with the angle measured from the face's middle: 5.83e-4 off (PF4705, dc47854d51).
- Row: none (no scx work; Brett 12-16, pin bugs with no scx work are recorded here only). PF4851 closed.
- Evidence: research 88, "PF4705 as built (12-16, area-sc948-pole-1)".

### `offset-parted-ball-face-refused`

**Moving a pin's side out until it meets a ring across a narrow face of a ball, so that the ball's face parts into two, is refused by the pin; the moved part exists and is the part made again at the new radius.**

- Input: the pin's #33543 test `a_pin_that_parts_a_ball_face_is_built_right_or_refused`: a pin r 3.94 along +x, 44 long, joined with a ball r 6.63 about (22.71, 2.26, -4.59) and a ring of radii 5.32 and 2.54 about (21.97, 0.37, -6.14); the pin's side offset by 0.15 or 0.2 (Offset Face).
- Truth: the same three joined with the pin at r 3.94 + d (the side's offset is the cylinder at the new radius): 3495.4382181391 at 0.15, 3545.5504062355 at 0.2. The ball's face between the pin and the ring comes apart into two faces.
- solidcore (pin 22d4cd3e4c, release probe): refuses, `OffsetRefused { why: LoopsCross { crossing: Unmerged } }`, at 0.15, 0.2, 0.38 and 0.42 (before #33543 it built a body 0.06 mm3 too large there). 0.1 builds.
- scx: builds 0.15 and 0.2 to the truth within 2e-15, `Solid`, the ball's face in two (`crates/scx-offset/tests/curved_corners.rs`, `a_pin_that_parts_a_ball_face_close_to_its_rim_builds_the_part_made_at_its_new_radius`). 0.38 and 0.42, where a lens runs along more than two stretches, are refused (`TopologyChanges`) as by the pin.
- Row: none (scx builds it since PF4888).
- Evidence: research 88, "PF4888 as built (12-16, area-parted-defect-1)".
- Seen: pin 22d4cd3e4c.

### `face-on-short-side-merge-bad-gap`

**solidcore's `face_on` merges a side shorter than the resolution into a vertex at one end of the run, and the result fails its own Level2 check.**

- Input: scx-make `tests/region_short_side.rs` boxes (a sphere ring near the pole, a lune with both rings short, a region thinner than the resolution across), made as faces.
- Truth: one face whose sub-resolution side is a single vertex, edges meeting within the resolution; the thin region has no valid face (thinner than the resolution).
- solidcore (pin 22d4cd3e4c): merges at one end of the short run; its own check then fails with Bad Gap 6.0e-6 > 5e-6 (ring), 2 Bad Gaps (lune); the thin region builds 2 edges with a Bad Gap and Coincident Edges.
- scx: merges at the run's uv middle, Full-check clean, Removed{Collapsed} + FeatureRemoved warning; the thin region is refused (PF4835).
- Row: none (no scx work).
- Evidence: research 88, "PF4835 as built (12-16, area-short-side-1)".

### `oblique-skin-folded-past-the-cubic-curvature-built-valid`

**A disc leaning about the binormal, skinned round a hairpin or a ring of cubic quarter arcs, folds where the cubic's curvature times the disc's radius passes the lean; the pin builds the folded, self-intersecting wall and its check calls it Valid.**

- Input: cs-review-2's skin hairpins (a U-turn of radius `rho` 4 or 1.5) and rings (180 to 350 degrees of radius 10), each as cubic quarter-arc spans, a disc of radius `r = q rho cos theta` leaning `theta` (50, 70, 85 degrees) about the binormal (`Z`), `q` 0.995 and 0.999 (`crates/scx-paths/tests/path_sweep.rs`, `an_oblique_skin_within_thousandths_of_the_fold_limit_is_built`).
- Truth: the cubic quarter arc's curvature reaches `1.0080049671807778 / rho` (at `t` 0.1875), so the sections' `kappa r / a` reaches `1.008 q` (1.003 and 1.007): the walls stop and fold back over a short stretch near the span's tightest point, and the swept wall crosses itself. No valid solid has that wall.
- solidcore (pin 22d4cd3e4c, release probe of `smlib_sweep`): builds every such case, its check `Valid`, its volume as the unfolded `pi r^2 L a` (433.9065 for `rho` 4, theta 50, `q` 0.999). It has no fold check on its curve sweep.
- scx: refuses `Crossing` by the certified fold rule (correct). The same disc leaning out of the path's plane (`Y`) does not fold there (it folds only at `kappa r = 1`) and both build it (PF4865).
- Row: none.
- Seen: pin 22d4cd3e4c.

### `coil-cut-rim-end-off-on-net-walls`

**A rod cut by a coil: the rim the coil cuts on the rod's end crosses the rod's circle 3.08e-3 mm from the exact crossing, because SolidCraft gives solidcore the coil's walls as nets within a ten-thousandth of the pitch.**

- Input: SolidCraft G35 [134] (`a_design_saved_with_two_projected_coil_rims_keeps_its_picked_profiles`): a rod r 6.5, 90 long, less two coils (a circle r 10.5 centred 12 from the axis, pitch 80, 2 turns, the second half a turn on); the rims on the rod's end z = 0.
- Truth: the rim ends on the r 6.5 circle at the angle 2 pi sqrt(10.5^2 - 5.5^2) / 80 = 0.7024815 rad, (4.9610680, 4.1997386) (closed form: at z = 0 the tube's section is the coil's circle carried back along the helix).
- solidcore (pin 22d4cd3e4c, release probe): with SolidCraft's wall tolerance pitch * 1e-4 = 8e-3 (`smlib_sweeps.rs` `screw`), (4.9630595, 4.1973850), 3.08e-3 off; 109 controls, 36 Hermite spans. The same probe with the walls within 1e-4 ends 3.6e-5 off, within 1e-6 at (4.9610679, 4.1997388), 1.1e-6 off (121 controls). So the error is the nets' tolerance, not the march. SolidCraft's saved designs hold this rim, knot for knot.
- scx: exact screw walls; the rim ends within 2e-6 of the closed form under every proofs mode (PF4809, 136 controls under Sample).
- Row: PF4926 (tier L): return to the exact crossing once the swap path matches the pin here (Brett 12-16 on D7: match the pin for now, record the exactness loss for later; PF4925).
- Evidence: research 88, "PF4809 as built (12-16, area-coil-rim-fit-1)"; PF4925 hand-back (coil-rim-fit-2) for the tolerance runs.

### `profile-crossing-skips-cubics`

**solidcore's profile self-crossing check never looks at a pair that is not two lines or arcs, so two crossing cubics of one loop are not seen.**

- Input: a closed loop whose sides include two cubic segments that cross each other, for example `x = 3t, y = 6t(1-t)(1-2t)` and its mirror in the x axis, which cross at (1.5, 0) between their shared ends.
- Truth (closed form): the two cubics cross once at t = 1/2 on both (transversally: slopes -3 and 3), besides meeting at their shared ends.
- solidcore (pin 22d4cd3e4c): `prism::profile::crossing::meets` returns no candidates for any pair that is not line/line, line/arc or arc/arc (`_ => Vec::new()`), so `loop_crosses` reports no crossing for the loop; only an end of one side within the tolerance of the other is seen.
- scx: `scx_planar::crossings` isolates two Beziers (and a Bezier and a flat conic) certified: the crossing at t = 1/2 is one simple meet, the shared ends exact corners (PF4894).
- Row: none (no scx work).
- Evidence: research 88, "PF4894 as built (12-16, area-cubic-cross-1)".
- Seen: pin 22d4cd3e4c.

### `chord-line-slivers-subtract-status-1001`

**solidcore's planar Boolean refuses `a - b` of two drawings of one elliptical hole whose chord lines lie deeper than its section tolerance, where it builds the same pair at other cell counts.**

- Input: the PF4874 sweep (coord sweep planar-common-1): a trapezoid with the ellipse centred at (80, 0), 20 by 10, drawn as `n` cells of a 4/3-tan cubic and a chord line 2.2e-5 deep; `a` 100 cells against `b` 90 from 0.013, and `a` 128 against `b` 120 from 0.003; `a - b` at 1.887e-5.
- Truth: `a`'s slivers between each line and the ellipse less `b`'s deeper ones, by quadrature: 100 pieces (7.963e-5) and 120 pieces thicker than the zone; 90 of the first are thicker than the section tolerance 2e-5, the other ten 1e-5 to 2e-5 thick.
- solidcore (pin 22d4cd3e4c): `Status(1001)` on both; `a AND b` and `a OR b` build one region, and `a - b` builds at 64/72, 48/80 and 32/40 cells.
- scx: 100 against 90 builds 90 slivers, 7.644e-5 (PF4874; the ten within the section tolerance are one edge with `b`'s, as the pin's whole-edge rule reads them); 128 against 120 is still undecided (PF4874 slice 2).
- Row: none for the pin's refusal (no scx work beyond PF4874).
- Evidence: research 88, "PF4874 as built (12-16, area-chorded-bool-1)".
- Seen: pin 22d4cd3e4c.

### `closed-polyline-turned-frame-refused`

**A square swept by the plain (Follow) frame round a closed polyline that does not lie in a plane, whose frame comes back turned, is refused by the pin; the tube exists.**

- Input: scx-make's `refuses_a_closed_path_that_turns_the_profile` path through scx-paths: the closed polyline (0,0,0), (0,0,10), (10,0,10), (0,10,0), back to the start (corners throughout, closing on one), a 1 mm square about the path's start square to it.
- Truth: a valid solid whose every section square to a run is the square, mitred at the corners: volume = area x length = 30 + 10 sqrt 3 = 47.3205 (a mitre loses on one side what it gains on the other, the centroid on the path).
- solidcore (pin 22d4cd3e4c, release probe, `sweep_placed`, Follow, capped): refuses, `Status(1001)`. Its exact closed segments sweep takes only smooth loops; its curve sweep refuses the cornered loop.
- scx: builds on the skin (each run mitred, the closing turn of 60 degrees spread along the loop), `Solid`, Sampled `Owed::PathSkin`, volume within 1e-3 of the truth (scx-paths `a_closed_polyline_that_turns_the_profile_is_skinned`).
- Row: none (no scx work; PF4922 built it).
- Evidence: research 88, "PF4922 as built (12-16, area-closed-sweep-1)".
- Seen: pin 22d4cd3e4c.

### `open-arc-round-past-its-wall-status-1001`

**solidcore refuses a round on an open top arc whose ball is taller than the wall below the arc, where the round run whole about the arc's axis and cut by the faces that end the arc is a valid solid.**

- Input: SolidCraft's `circle_bite` (row PF4981): a disc r 50, z 0..20, less an r 10 cylinder centred at (49.47097334849989, -7.254157149663473); a round of 22 on the top rim's arc between the bite's corners.
- Truth: the wall too short for the ball, the ball tangent to the top and through the bottom rim (the pin's outline rule for closed rims) has its centre at rho 50 - sqrt(480), z -2, so the round leaves the top at rho 28.09 and meets the bottom plane at its rim (rho 50), the wall gone. Run whole about the axis and cut by the bite's wall, the solid is the disc of revolution less the bite's part of it: 126673.163685949 by a closed form for the disc and tanh-sinh quadrature over the bite (checked against the lens's closed form to 3e-13).
- solidcore (pin v0.64): `Status(1001)`; its outline route (`fillet_outline`) takes only closed circle rims.
- scx: builds 4 faces (top, torus major 28.09 minor 22, the bite's wall, bottom), Full-check clean, the volume to 1e-9 (PF4981, `outline.rs`, open arcs turned whole); radii 20.5 to 25 build at their derived volumes.
- Row: none for the pin's refusal (PF4981 is the scx work).
- Evidence: research 88, "PF4981 and PF4988 as built (12-16, area-circle-bite-1)".
- Seen: pin v0.64.

### `planar-boolean-keeps-a-vertex-between-arcs-of-one-circle`

**solidcore's planar boolean keeps a vertex where its answer runs from one operand's arc onto another arc of the same circle, though no other edge of the answer meets that point: the outline has two arcs where a user sees one.**

- Input: the union of two panels side by side along x = 50, each with a quarter of a round notch (centre (50, -20), r 5) cut from its far corner; also the same with a bump, a disc with the half disc on its circle, a plate less a circle drawn as two arcs (scx-planar `tests/arc_joins.rs`, `region_boolean.rs`), and SolidCraft sc-911 [131]'s flat union of two flange panels.
- Truth: the outline is the plate less a half disc; at (50, -15) only the two arcs meet, which lie on one circle and continue each other, so the boundary there is one arc (45, -20) to (55, -20); same area either way (400 - 12.5 pi).
- solidcore (pin 22d4cd3e4c, probe of `prism::planar_regions_boolean`): `laallll`, two quarter arcs meeting at (50, -15); the disc with a half disc gives two half arcs; the plate less the two-arc circle three arcs. Its brep join (`vertex::is_topological_vertex`) joins edges other than lines only at one parameter of one curve, and each operand arc holds its own curve.
- scx: one arc in each case (pieces of one curve join by shape where nothing else of the answer meets them; Brett 12-16 on decision D2, PF4958).
- Row: none (no scx work).
- Evidence: research 88, "PF4958 as built (12-16, area-arc-join-1)".
- Seen: pin 22d4cd3e4c.

### `step-edge-shorter-than-its-gap-kept`

**solidcore's STEP read keeps an edge shorter than the tolerance its own gap gives it, so the part it reads fails its own check and every boolean on it is refused.**

- Input: SolidCraft's `lifted_bezier_block(2e-3)` (`tests/step-regressions/block_edge_off_its_face.step`, scx `crates/scx-step/tests/data/block_edge_off_its_face.step`): a 20 x 30 x 10 mm block of straight Bezier edges whose edge (0,0,0)-(20,0,0) is split 1e-3 mm from its start, both pieces on one curve, that curve lifted 2e-3 mm off the bottom face; the file states 1e-6 mm.
- Truth: the block, 6000 mm^3. The 1e-3 mm piece lies on a curve 2e-3 mm off one of its faces, so at the accuracy that gap needs it is no edge (shorter than its own tolerance tube).
- solidcore (pin 22d4cd3e4c, SolidCraft `a_part_smlibs_check_fails_is_reported_at_import_by_name`): reads (6, 13, 9), both pieces at tolerance 2e-3; SMLib's check fails the part (an edge shorter than its tolerance), the import says it needs repair, and its heal does not keep a fix (#17689: joins on it refused).
- scx: collapses the piece within its accuracy (`Note::CollapsedWithinAccuracy`, PF2030), (6, 12, 8), Full check clean, 6000 mm^3, under every SolidCraft read option, Sample and Prove (PF5011, `sc_b18_step.rs`).
- Row: none (no scx work).
- Evidence: research 88, "PF5011 as built (12-16, area-step-acc-1)".
- Seen: pin 22d4cd3e4c.

### `trimmed-conic-piece-finds-no-source`

**solidcore's segment containment (`Seg2::cubic_contains`) takes cubics only, so a trimmed conic arc (an ellipse cut by a crossing curve) is not found to be a piece of its sketch ellipse, and SolidCraft extrudes one wall per piece.**

- Input: a user design (stacked_ovals): an ellipse crossed by another curve at a point off its axes, extruded. The profile holds the ellipse as rational quadratic spans, one of them trimmed at the crossing.
- Truth: the trimmed span lies on the sketch ellipse (it is the span's restriction to a parameter interval), so the side along the ellipse is one wall.
- solidcore (pin 22d4cd3e4c): `cubic_contains` returns false for any non-cubic pair; the trimmed piece has no source and the wall splits at each piece joint.
- scx: `Segment::contains_piece` accepts two `Segment::Conic`s by the homogeneous blossom (PF5122); SolidCraft's `find_free_form` calls it through `affine::conic_contains`.
- Row: PF5122 (the scx work that builds it).
- Evidence: research 88, "PF5122 as built (12-17)"; scx-planar `tests/segment_piece.rs`.
- Seen: pin 22d4cd3e4c.

### `square-loft-end-creases-at-section-knots`

**solidcore's square loft end (`skin_with_end_tangents`) gives each control point its own boundary derivative length, `weight |Q - P| / dt`, so the derivative row is not one length for the section and the wall creases across the section's interior knots; its drafted end takes one length but counts a closed section's seam point twice, so the drafted wall moves with the seam.**

- Input: a loft between two coaxial circles of radii 5 and 3 (7 apart), or of radii 17 and 11 with the second on a plane tilted 20 degrees, square start (weight 1, order 1). Drafted: circles of radius 10 and 5 (2 aside, 20 up), drafted -5 and 8 degrees, the seams turned 0, 1, 2 and 3 quarter turns.
- Truth: a square end leaves its section along the plane's normal; nothing in the condition calls for a kink inside the wall, and a circle's knot points and its corner points (radius `r` and `r sqrt 2` from the axis) lie at different distances from the next section, so per-point lengths turn the normal across the knot lines between the rims. The loft of the same circles must not depend on where their seams are.
- solidcore (pin 0c0da31e54): the normal turns by up to 6.4e-3 rad across the knot lines mid-wall (zero at the rims). Drafted cone volumes 3785.146 / 3785.406 / 3785.660 / 3785.406 (orders 1,1) with the seams a quarter turn apart; 3698.262 / 3698.217 / 3698.171 / 3698.217 (2,3); 3970.820 / 3971.485 / 3972.134 / 3971.485 (3,2).
- scx: one length per section, the mean of `|Q - P|` over the row's distinct control points, for square and drafted ends (`scx_make::loft` `section_chord`); the wall is smooth across the knots and the drafted volumes are 3785.562477311293, 3698.188909638528 and 3971.884307749394 at every seam. Square sections whose corners all lie one chord apart are unchanged (the pin's volumes).
- Row: none (scx already right; landed from outside PR #81 by jyviko).
- Evidence: scx-make `tests/loft_ends.rs` (`a_square_start_s_wall_is_smooth_across_its_knots`, `a_square_start_s_length_does_not_depend_on_the_seam`), `tests/loft.rs` (`drafted_ends_have_the_pin_s_volumes`).
- Seen: pin 0c0da31e54.

### `ball-near-round-radius-refused-continuing-into-the-upright`

**solidcore refuses a ball of 1.999 rolled between an r 2 round and a wall square to it as running on into the wall's upright edge, though it builds the same round at every radius up to 1.99.**

- Input: SolidCraft's issue_851 knife part (a 41⅙ × 21 plate plus the corner a circle of radius 21 leaves, 10 tall), its front top edge rounded r 2, then the edge between that round and the arc wall rounded at 1.999.
- Truth: the ball's centre lies within 0.001 of the round's axis; its round runs from the End on the front (z = 8) to the seam where its rail reaches the top face, and rolls on over the top face to the End there, as at 1.95 to 1.99. The volume taken grows smoothly with the radius: solidcore's own 1.892797608, 1.909532543 (scx), 1.926314569 (scx), 1.943143357, 1.960018580 at 1.95 to 1.99 (1.674 to 1.687 per mm, growing).
- solidcore (pin 0c0da31e54): refuses `ContinuesInto`, the round continuing tangentially into the front's upright at the arc (41.167, -21, 4).
- scx: builds it clean under `Proofs::Sample` (SolidCraft's; Full check; under Prove it refuses as on main), 11 faces, taking off 1.975246649, on that trend (1.960018580 + 0.009 × 1.692).
- Row: none (scx already right; built with PF5143).
- Evidence: scx-blend `sc::b5::knife::a_ball_nearly_as_wide_as_the_round_it_rolls_on_builds_and_at_the_round_is_refused`; research 88, "PF5143 as built (12-17)".
- Seen: pin 0c0da31e54.

### `chamfers-meeting-at-a-saddle-vertex-not-mitred`

**solidcore refuses three equal concave chamfers that meet at a saddle vertex of three concave and three convex line edges, and builds two of them unmitred, their flat ends pinching to the vertex; scx mitres both on purpose (rulings D58, D60), at three_square and at the pin's own `post_foot` tests.**

- Input: the union of the boxes `[0,25]x[0,25]x[0,20]`, `[25,50]x[0,25]x[0,40]` and `[25,50]x[25,50]x[0,20]`; at `P = (25, 25, 20)` the concave edges V (`x = y = 25`), Y (`x = 25, z = 20`) and X (`y = 25, z = 20`); any two of them, or all three, chamfered at an equal distance `d` (1, 2, 3).
- Truth (ruling D58, 12-17): the chamfers mitre. Each chamfer's face runs on past the plane through `P` square to its edge over the part of the empty corner where its own edge's distance back to `P` is the least, up to `M = (25 - d/2, 25 + d/2, 20 + d/2)`, where the three chamfer planes meet. All three: 15 planar faces, `V = 50000 + 35 d^2 + d^3/4` (50035.25, 50142, 50321.75). A pair: the singles' volume plus `d^3/6` (V+Y and V+X `50000 + 22.5 d^2 + d^3/6`, Y+X `50000 + 25 d^2 + d^3/6`), 16 faces, the third edge sharp up to `P`.
- solidcore (pin 0c0da31e54, bare kernel, every upstream fix on): builds each pair as the two flush-ended prisms, the sum of the singles (V+Y 50022.5 / 50090 / 50202.5, Y+X 50025 / 50100 / 50225, V+X as V+Y at d = 1 / 2 / 3), the corner at `P` left open; refuses all three (`CornerUnsupported`). (The rows' "the pin refuses" pairs was SolidCraft's adapter, as for the round pairs of D56.)
- The same saddle in the pin's own tests (D60, 12-17: every equal pair mitres, though the pin builds pairs flush): `post_foot`, the plate `[0,50]x[0,50]x[0,4]` and post `[0,10]x[0,10]x[4,34]` with the opening `[10,15]x[10,15]` through the plate, its vertex `P = (10, 10, 4)` (concave: both foot edges and the opening's upright; convex: the post's upright and the opening's two rims; in `a = x - 10`, `b = y - 10`, `c = z - 4` the three_square corner). Both foot edges chamfered at `d`: the pin builds `12900 + 10 d^2` (flush ends, 15 faces); truth and scx `12900 + 10 d^2 + d^3/6` (17 faces, `M = (10 + d/2, 10 + d/2, 4 + d/2)`, the opening's upright sharp up to `P`). Pin tests whose recorded calls now differ (blessed in `fillets_pin_tests_count.txt`): `post_foot_blends_report_the_shortest_support_across_independent_pairs` (pt-15a8aa1e97e57943, d 3), `post_foot_blends_check_clearance_when_the_rail_coordinate_rounds` (pt-4fa1cddab12f78d7, d 4.2), `post_foot_blends_end_separately_with_auto_turns` (pt-57dded4cb4c24d7f, d 2), `post_foot_blends_do_not_report_a_limit_with_an_obstructed_sweep` (pt-7407d83beabd8334 and pt-d5d9932650037cde, d 0.25; pt-bd505c9071b39809, d 4.75); scx-blend `tests/separate_ends.rs` likewise (+`d^3/6`: 4.2 -> 12.348, 2 -> 1.333, 3 -> 4.5, 4.75 -> 17.862, 0.25 -> 0.0026). Also (row PF5214, 12-17; before it scx ended these flush, its mitre gate testing the other faces against the piece's box): where the size equals the opening's rim (5, or 3 at `two_posts`' second corner; the foot on the rim's corner, the far wall touching the piece there), at the triangular opening (`post_foot_blends_at_a_triangular_opening`, d 4.2: the slanted wall `x + y = 25` clear of the piece, `x + y <= 24.2`) and on the post foot turned 30 degrees about z, the pin again builds flush and truth and scx add `d^3/6` per corner (5 -> 20.833, two corners 41.667; 4.99994 at the pin's turned fit). Further pin calls now differing: `post_foot_blends_stop_at_a_through_cut_corner` (pt-3bcdafb31ec710fa, d 5), `post_foot_blends_leave_the_body_intact_when_the_opening_is_too_short` (pt-69b99134eb233220, d 5), `post_foot_blends_certify_the_limit_with_a_rounded_vertex` (pt-d13c7b5f65269629, d 5), `post_foot_blends_do_not_report_a_limit_with_an_obstructed_sweep` (pt-b2a5b4d0b87ca970, d 5), `post_foot_blends_stop_at_two_independent_cutout_corners_in_one_call` (pt-1f070b4fd92de762, pt-a25fc4fa034683b2, d 5, two corners), `post_foot_blends_at_a_triangular_opening` (pt-c8cc2c6dcd552538, d 4.2), and the turned ones: `post_foot_blends_report_a_usable_limit_after_rotation` (pt-30cfa249b56129e0, d 4.99994), `post_foot_blends_keep_their_clearance_after_rotation` (pt-2b5fbe06e6f8da78, d 2), `post_foot_blends_clear_distant_pockets_at_the_same_level_after_rotation` (pt-0056cfff6f7efc83), `post_foot_blends_clear_a_distant_ramped_pocket_after_rotation` (pt-2937e2112221a5f7), `post_foot_blends_clear_a_distant_cylindrical_bore_after_rotation` (pt-5c4e6634c0067ac6, pt-6248965c2ff5a7c4), each d 4.2; scx-difftest `t_blend_replay` post_foot truths at 5 likewise.
- scx: builds each, Full clean, at those volumes and counts (before this, the pairs as the pin).
- Row: PF5183 (pairs), PF5184 (all three), PF5214 (the pairs at the rim's length, the triangular and the turned openings).
- Evidence: research 88, "PF5183 / PF5184 as built (12-17)"; scx-blend `tests/saddle_flush_end.rs` (`chamfer_pairs_mitre`, `chamfer_three_mitre_at_one_point`).

### `round-ending-on-g2-round-refused-one-way`

**solidcore builds an r3 round ending against a G2 round in one direction and refuses its mirror image, and refuses both at the larger sizes scx builds.**

- Input: a 40 × 20 × 20 block with a 20 × 20 × 20 pillar on one end; the pillar's inner vertical edges rounded G2 (curvature, equal-area) of setback r; then the bridge's front top edge (y 0, z 20) rounded r3. A: pillar on the edge's low-x end; M: on its high-x end (A mirrored). U (user case `two_pillars`): an 80 bridge with a pillar on each end.
- Truth: M is A's mirror image, so V(M) = V(A); U is A and M joined at their open ends, so V(U) = 2 V(A). Each lies in the closed-form bracket [V0 - a (20 + r), V0 - 20 a], a = (1 - pi/4) r3² (V0 the rounded block).
- solidcore (pin 0c0da31e54): r 9, r3 2: M builds 23282.182309, A refuses `NoRoom`, U refuses `NoRoom`; r3 3 at r 5, 8, 9, 9.99: A refuses `NotSolidBecause(Invalid)`, M and U `NoRoom`; r 9.99 r3 2: refuses all three.
- scx: builds A, M and U alike at every r 5 to 9.99 and r3 0.5 to 3, V(A) = V(M) to 1e-9 and V(U) = 2 V(A), the pin's volume wherever the pin builds (r 9 r3 2: 23282.182309 both ways, U 46564.364618; r 9 r3 3: 23254.926258).
- Row: PF5203 (the scx work that builds it).
- Evidence: scx-blend `tests/two_pillars.rs`; research 88, "PF5203 as built (12-17)".
- Seen: pin 0c0da31e54.

### `notched-drafted-strip-floor-refused`

**solidcore refuses a drafted block less a notched box when the notch's floor stands 0.45 of the strip's height above the crossing at `g` 5e-6. scx builds it at the closed form.**

- Input: the pin's `a_drafted_block_less_a_notched_box_whose_strip_is_u_shaped` (solidcore-ops `tests/boolean.rs`, #32349 / #32502). A `60k x 40k x 25k` block drafted in by `s = (3k + g) / 25k`, less, joined with or intersected with the box `[3k, 57k] x [3k, 37k] x [3k, 28k]` notched over `y` in `[13k, 18k]` down to `zp = z* + f h`. The case: `g` 5e-6, `f` 0.45, k 0.01 / 1 / 1000, at the origin and far.
- Truth: the test's closed forms (cut `F(0, 25k) - I + Q`, two solids; union `F(0, 25k) + T - I + Q`; intersection `I - Q`).
- solidcore (pin 5f720d856c): refuses (the test skips it: "a floor at 0.45 h for g 5e-6, 2.25e-6 off the wall, is refused").
- scx: builds all three operations at every k and pose, Full clean, within 1e-9 (origin) / 1e-8 (far) relative of the closed form, with no warning.
- Row: none (scx right). PF5237 made the notched cases build.
- Evidence: scx-taper `tests/sc_d8_drafted.rs` (`a_drafted_block_less_a_notched_box_whose_strip_is_u_shaped`).
- Seen: pin 5f720d856c.
### `chamfer-across-g1-seam-creased`

**An equal chamfer round a hole rim that crosses G1 seams of its wall where the curvature jumps is built as pieces whose rails turn and whose faces crease at those seams, though the rim is G1 and a chamfer measured from it is smooth there (to 0.03 degrees).**

- Input: SolidCraft's hell.sc Chamfer4 as plain values (`repro-chamfered-slot.json` up to the chamfer; scx-blend `tests/chamfer_g1_seam.rs`): a disc of radius 24.207 joined to a bar `|y| <= 9.69` by concave arcs of radius 21, `0 <= z <= 44`, cut through along y by an ellipse (centre (-16, 18.8), semi-axes 12.8 and 5.2167); its `-y` rim chamfered 5. The rim crosses the disc/arc seams (B+, B-); on the arc the chamfer's outer foot runs over the arc/flat seam onto the flat and back (C+, C-).
- Truth: each foot 5 along its face's section in the rim's normal plane (ruling D59), integrated independently (`coord/notes/pf5145-truth/hell_truth.py`): 955.9125 removed, 107512.0209 chamfered. At B the slot wall's rail turns 0.030 degrees and the face creases 0.020 degrees (the section planes turn with the rim's curvature, which jumps there; `seam_turn.py`); at C both rails and the face are smooth. A geodesic offset on each face would be exactly G1.
- solidcore (22ba5d37ce, SolidCraft v0.64, and 22d4cd3e4c): five faces, the slot wall's rail turning 1.07 degrees at B and 13.66 degrees at C and the faces creasing 1.41 and 9.75 degrees (the peer's measurement); 5f720d856c: 107491.2676 chamfered (its #30528 setbacks, scx-blend `tests/hell_chamfer.rs`).
- scx: before ruling D59, creased as the pin (the peer's g1007 build); at 316ce6f1c8 refuses `NoSection` (the roll-on onto the flat marched past its exit). Since PF5212: five faces, Full clean, 107512.0216 (7e-4 off the truth, within its own spread), the faces meeting within 0.0002 degrees and the rails within 0.0005 degrees at every seam and joint.
- Row: none since PF5212 (S).
- Evidence: scx-blend `tests/chamfer_g1_seam.rs`, `tests/hell_rim_chamfer.rs` (F20), `coord/notes/pf5145-truth/seam_turn.py`.
- Seen: pin 22ba5d37ce, 22d4cd3e4c, 5f720d856c.


### `g2-band-over-hole-refused-near-the-wall`

**solidcore refuses a block's top back edge rounded G2 when the band only just reaches a through hole: r 5.2 over a triangular hole, r 5.05 to 5.2 over a pocket. scx builds them at the closed form.**

- Input: user case `sharp_corner_in_fillet` (row PF5187): a 30 x 40 x 10 block from the origin with a through hole, the triangle (9, 5) (21, 5) (15, 35) or the pocket x 10..20, y 10..35; its top back edge (y 40, z 10) rounded G2 (curvature, equal-area) of setback r, the band on the top from y = 40 - r, just over the hole's apex (5) or the pocket's back wall (5).
- Truth: V = V0 - 30 (1 - pi/4) r² + the term over the hole, between 0 and the hole's area over the band times (r - 5) (the test's bracket); one face more; Full clean.
- solidcore (pin 5f720d856c, `blend` with `Blend::Curvature`): triangle r 5.2 refuses `NotSolidBecause(PointersInvalid)`; pocket r 5.05 and 5.1 refuse `BlendFailed` ("a body edge moved onto a blend's crease leaves geometry the trim does not take off"), r 5.2 `NotSolidBecause(PointersInvalid)`. It builds every other radius 5.05 to 7 tried.
- scx: builds both bodies at every radius tried, 5.05 to 7 under Sample and 5.1 to 7 under Prove, Full clean, in the bracket (triangle r 5.2: 10025.914990; pocket r 5.1: 9332.546188), the pin's volume within 1e-9 wherever the pin builds.
- Row: none (scx right). PF5187 made the Sample radii build.
- Evidence: scx-blend `tests/g2_band_over_hole.rs` (the `_sampled` tests).


### `ellipse-lobe-bottom-rim-under-truth-or-refused`

**solidcore rounds the bottom rim of an elliptic lobe joined to a taller ellipse up to 0.042 mm³ under the closed form, and refuses it where the taller wall is one closed wall. scx builds it at the closed form.**

- Input: dual_ellipses M5. Ellipse A (centre 0, semi-axes 20 along x, 40 along y) extruded 0..40; ellipse B (semi-axes 40 along x, 20 along y) extruded 0..20 and joined. Round r 1/2/5 on B's left lobe's bottom rim, the edge through (-40, 0, 0). (a) A's wall in four conic pieces cut at the crossings (±c, ±c), c = sqrt(320); (b) as SolidCraft extrudes it, A's wall one closed wall seamed at (-c, c).
- Truth: the mirror image of the lobe's top rim (end_seam's `rim_truth`): 121110.136815, 121072.254546, 120819.015384.
- solidcore (pin 5f720d856c, kernel-solidcore): (a) 121110.136802, 121072.254140, 120818.973589 (r 5: 0.042 under); (b) refuses r 1/2/5 ("SMLib's result is not a closed solid"). On the top rim it builds at the truth both ways.
- scx: (a) and (b) build at the truth within the recorded reach (+3.9e-5, +7.3e-5, +1.3e-4). r 1/2 are Full clean; r 5 has one sampled TrimShape Sharp finding (5.8e-5 under the tolerance 9.0e-5, owed TrimShape: the finding PF5229 named).
- Row: none (scx right). The finding at r 5 is PF5229's, folded into PF5293.
- Evidence: rim-setback-1's probes (research 88, "PF5293 as built").
- Seen: pin 5f720d856c.


### `geodesic-offset-quarters-unread`

**A pin bug (the trim grown within its surface): the geodesic offset stops refining when its fit is within the tolerance at the span middles, then the trim extension refuses it because it is past that tolerance at the span quarter points. A valid extension is refused with no remedy.**

- Input: PF5242 (b)'s three-face corner (scx-local `tests/extend.rs`, `both_trimmed_tops_of_a_three_face_corner_meet`). The spline wall B's top, a trim within its NURBS surface, is grown alone by 5.2185, the secant rule's step that makes it meet the plane wall's corner.
- Truth: the offset exists. Doubling the stations brings it within the tolerance at the quarter points too: the worst gap drops from 2.0013e-6 to 1.2e-7, against a bound of 2e-6.
- solidcore (pin 5f720d856c, by reading): `curve::geodesic_offset::fitted` measures only the span middles. `trim_extend::curved::offset_by_pieces` then reads the quarter points (`geodesic_offset_between`) against the same `0.1 * tol` and returns `NotConverged`. The pin was not run on the case.
- scx: before the fix, the trim extension refused with `ExtendUnsupported::Offset` (middles 1.99e-6, quarters 2.0013e-6). `fitted` now measures the quarter points as well as the middles while it doubles, so it stops only when the check it feeds will pass. It shoots three geodesics a span where the pin shoots one.
- Row: PF5302.
- Evidence: scx-surface `src/geodesic_offset.rs` (`fitted`); scx-local `tests/extend.rs` (`both_trimmed_tops_of_a_three_face_corner_meet`).
- Seen: pin 5f720d856c (source, `fitted` and `gap_at_quarters`).

### `cone-union-taller-apex-status`

**solidcore refuses the union of a cone with a coaxial cone on the same base a hair taller once their radii part past the resolution, and below that its answer depends on the operand order. scx builds the taller cone both ways.**

- Input: two cones on one base circle radius 5 at the origin, axis z, apexes at heights `H` and `H + dl` (`H` 10, `tan a = 1/2`); union, low first and high first.
- Truth: the low cone lies inside the taller one, so the union is the taller cone, `pi (H + dl) 25 / 3`, either order. Their radii gap is `5 dl / H` at the taller apex, past the resolution (1e-5) from `dl` 2e-5.
- solidcore (pin 5f720d856c): `dl` 2.1e-5: `Status(1001)` in both orders. `dl` 5e-6 to 2e-5 (one surface by `coaxial_cones_agree`): low first returns the low cone's copy (261.799387799, its tip dropped unnamed), high first the taller cone: two answers for one operation.
- scx: `dl` 2.1e-5: the taller cone both orders, to 1e-9 of the closed form, nothing recorded. Under the gap scx reads the two as one surface as the pin does and keeps the copy that bounds the exact result, whichever operand comes first: the union is the taller cone and the intersection the low one, both orders, nothing recorded (12-17 ruling; before, scx kept the first operand's copy and recorded the dropped tip).
- Row: PF5236.
- Evidence: scx-boolean `tests/thin_wall.rs` (`a_cone_unioned_with_one_a_radii_gap_past_the_resolution_taller_is_the_taller`); a pin probe of the same inputs.

### `mitre-at-a-turned-reflex-corner`

**solidcore rounds a turned elliptic lobe's bottom loop (mitres at two reflex corners) 0.04 to 0.74 mm³ over the closed form, growing with the radius. scx builds it at the closed form.**

- Input: SolidCraft user design dual_ellipses M2, turned lobe (rows PF5199, PF5260): ellipse e1 (semi-axes 20 along x, 40 along y) extruded 0..40; e2 (40 x 20, its 20 mm axis toward (0.465, 19.995), turned 1.33 deg), only its -x lobe outside e1, extruded 0..20 and joined. The bottom loop (three edges) rounded r, mitred at the two reflex corners near (-17.80, 18.22) and (-17.97, -17.56).
- Truth: each wall's round is the ball rolled along that wall alone, the two meeting where they cross, so the section at height z = r (1 - cos phi) is e1's inner parallel region at d = r (1 - sin phi) together with the part of e2's outside it on the lobe's side; integrated (Gauss-Legendre, crossings by Newton; the same to 1e-6 at 60 to 240 nodes, and the body's volume at r = 0): r 5 109689.220919, 8 107972.835499, 9 107238.525416, 9.6 106760.273462, 9.9 106510.699556, 9.99 106434.479001.
- solidcore (pin 5f720d856c, kernel-solidcore `fillet_removing` Mitre on the same body, its base volume equal to the closed form): 109689.264, 107973.129, 107239.003, 106760.899, 106511.410, 106435.217: over by 0.043, 0.293, 0.478, 0.625, 0.711, 0.738. On the crossed ellipses (the same walls untwisted, every reflex corner symmetric) it builds at the closed form to 1e-3; the cause is not traced (likely its mitre at a corner whose two walls are not mirror images).
- scx: Sample r 9.99 106434.479548 (5.5e-4 from the truth, inside the zone's reach over the boundary); r 10 refuses naming 9.99 (PF5199). Prove r 9.99 refuses (`BL16`).
- Row: none (scx right).
- Evidence: scx-blend `tests/dual_ellipse_mitre.rs` (`the_turned_lobe_round_closed_form_holds`, `turned_lobe_round_at_9_99_follows_its_tip_radius`); picture coord PF5260 turned-lobe-volume.
- Seen: pin 5f720d856c.

### `emboss-slab-beside-a-dome-tip-thicken-refused`

**solidcore refuses the slab under an emboss mark beside a pointed revolved dome's tip when the mark comes within a few mm of the tip, though the slab exists and the mark's box stays clear of the tip. scx builds it at the volume integral.**

- Input: the dome of scx-offset `tests/slab_under_pole.rs`: a cubic from (20, 0) through (20, 20) and (10, 25) to the tip (0, 30), revolved about z. A 2 x 2 mark at (4, 0) on the plane z = 40, the emboss's slab from -0.2 to 1.0 (`emboss_slab_under`; the box widened by the reach 1.2 spans x 1.8 to 6.2, clear of the tip).
- Truth: the slab is the piece under the box moved along its normals from -0.2 to 1.0; its volume is the integral over the piece of `(hi - lo) + (k1 + k2)(hi^2 - lo^2)/2 + k1 k2 (hi^3 - lo^3)/3`, 27.922684747 by Gauss-Legendre over the box (40 and 80 points agree to 1e-13).
- solidcore (pin 5f720d856c, `emboss_slab_under` on the same inputs): refused in its thicken, "relating the operands' entities failed" (an edge of the offset sheet related to two). The same mark at x = 8 and x = 6 builds (29.138140859, truth 29.138174205; 28.210277115, truth 28.210298755). The whole emboss then falls back to the whole face's offset, which refuses as a fold.
- scx: 27.922683888 (8.6e-7 from the truth), no Full check finding.
- Row: PF5319 (its own case, built at its tier).
- Evidence: scx-offset `tests/slab_under_pole.rs` (`a_mark_beside_a_domes_tip_has_its_slab`); a pin probe of the same inputs; picture coord PF5319 mark-at-x4.

### `saved-trimmed-patch-thicken-refused`

**solidcore refuses to thicken a trimmed sheet as SolidCraft 0.64.0 saved it ("not a closed solid"); scx thickens the same sheet to the closed form.**

- Input: SolidCraft's fixture `large-patch-trimmed-0.64.0.sc` (#32867): the 20000 square patch on z = 0, trimmed by a cylinder of radius r = 10000.00002 about (10000, 10000) keeping the middle (a disc with four flats 1.26 long), saved with the sheet's tolerance 0.014 and one rim edge split (9 edges; made again today it has 8). Thicken by 2000.
- Truth: the disc with its four flats times 2000, `2000 (pi r^2 - 4 (r^2 acos(h / r) - h sqrt(r^2 - h^2)))`, h = 10000: 628318533231.172. The split rim edge and the stored tolerance change no point of the sheet.
- solidcore (pin 5f720d856c): refuses the thicken of the sheet as saved; SolidCraft's test `a_large_patch_saved_by_0_64_0_is_made_again_and_thickens` asserts the refusal ("as saved it still does not thicken") and passes at the pin. The rebuilt sheet thickens.
- scx (SolidCraft on scx, gate 1027): the sheet as saved thickens to one valid solid, 10 faces, 26 edges, volume 628318533231.098 (1.2e-13 from the truth, no validity finding); the rebuilt sheet gives 10 faces, 24 edges, 628318533231.098.
- Row: none (scx right; SolidCraft's test expectation changes, PF5298).
- Evidence: SolidCraft-on-scx probe of the fixture (PF5298 hand-back); the closed form above.
- Seen: pin 5f720d856c.

### `boss-foot-past-a-leaning-rim-refused`

**solidcore refuses some chamfers and rounds of a boss's foot that pass the rim of a cone wall leaning in over the top, or of a tapered hole, by little or by more than the boss leaves; scx builds every one at the integral.**

- Input: the pin's `solidcore-ops/tests/blend_room.rs` `a_boss_foot_blend_past_a_leaning_walls_rim_is_trimmed_by_that_wall` (#32764): a truncated cone from radius 30 at z = 0 to 25 at z = 15 (leaning in), and a disc of radius 40 with a hole from radius 7 to 10 (widening); a boss of radius 17.5 at 6.5 from the cone's axis (8 at 19 from the hole's), 25 high, its foot 1 from the rim; the foot chamfered or rounded wider than 1, the boss along x and along y.
- Truth: the pin test's integral over the height `u` of the circle about the boss's axis the blend's section reaches to, as far as it lies inside the cone continued (radius `rim + lean u`), less the boss's own; midpoints over `s`, `u = size s^2` (1e5 points).
- solidcore (pin 8bab5bcad1, the same inputs): refuses "too large" (it builds at 0.99 / 0.999) the narrowing cone's chamfer of 1.2, round of 1.2 and 1.5, round of 2 along x, and every chamfer and round of 3.5, 4 and 5; the widening hole's round of 1.2 and 1.5, and of 2 along x. Every other case of 1.2 to 3 builds at the integral to 7e-13. The pin test skips the refused sizes (its `least` column).
- scx: every case of 1.2 to 3 on all five parts, and 4 and 5 on the narrowing cone (where the cone continued reaches the boss under the blend's foot on it), builds Full clean within 1.9e-12 of the integral.
- Row: none for the pin's refusals (scx right); PF4580 built the cone wall.
- Evidence: scx-blend `tests/boss_past_leaning_rim.rs`; a pin probe of the same inputs.

### `capped-bend-near-axis-small-turn-refused`

**solidcore refuses the sweep of a square whose side runs within about 2.5 zones of a bend's axis when the bend turns little and is capped at one end; scx builds it, the vertex turned in place, recorded and warned.**

- Input: a 6 x 6 square reaching `e` past the axis (or short of it, `e < 0`) of a bend of radius 2 turning 0.2 rad about +y, capped at one end, a stretch of 10 at the other, either order (scx's `capped_square`, `a_bend_capped_at_one_end_turns_in_place_wherever_the_step_is_under_the_zone`, row `PF5163`).
- Truth: `3 theta ((6 - e)^2 - max(-e, 0)^2) + 360`. Turning the vertex in place collapses a step at most `|e| 2 sin(theta / 2)` thin, under the zone for `|e|` up to 5.0e-5; the true route's own geometry there (the side past the axis turning, or the inner wall's edge) is under the resolution too.
- solidcore (pin 8bab5bcad1): refuses `e` 1.2e-5 to 6e-5 past ("SMLib's result is not a closed solid") and -1.2e-5 to -4.5e-5 short (status 1006); builds -6e-5 at 381.600432, the truth.
- scx: from `e` 2e-5 to 4.5e-5 either side the vertex turns in place, the step recorded (`Removal::Collapsed`) and warned, Full and testkit clean, the volume within the record's bound of the truth (before PF5163 scx refused them too: the pin's corner band for the radius capped the reach). From 6e-5 on, either side, the true route builds the truth with nothing removed.
- Row: none (scx right).
- Evidence: pin probe (split-check-1, PF5163 hand-back); the closed form above.
- Seen: pin 8bab5bcad1.

### `rim-blend-touching-a-walls-foot-refused`

**solidcore refuses every chamfer and round of a hole's rim on a floor where a wall standing on the floor touches the rim (the floor narrows to a point there); scx builds them by the into-wall rule, the blend cut off by the wall carried on down.**

- Input: SolidCraft's `box_tangent_circle` (row `PF5378`): a hole r5, 5 deep, whose rim on the floor z = 0 touches a wall's straight foot: a step (plate (0,0,-10)-(40,30,0), wall (0,20,0)-(40,30,10), hole at (20,15)), a pocket's side (block (0,0,-10)-(40,40,10) less (5,5,0)-(35,35,10), hole at (20,30)) or a boss's side (plate (0,0,-10)-(40,40,0), boss (10,20,0)-(30,30,10), hole at (20,15)); the rim chamfered or rounded 1, 2 or 4. The user's design: the pocket at 100 x 100 (walls 5, 15 high), hole r10 at (50,85), chamfer 4.
- Truth: the blend on the part without the wall, cut off by the wall's plane carried on down: removed `int_a^(a+s) h(rho) rho (pi + 2 asin(a / rho)) drho`, `h` the section's depth (chamfer `a + s - rho`, round `s - sqrt(s^2 - (a + s - rho)^2)`); the wall's face grows a lens down to the blend's depth at the touch, one new face (step 11, pocket and boss 14 faces). Matched to 1e-9 by building that construction by hand on both kernels.
- solidcore (pin 8bab5bcad1): refuses every size and kind, "narrows to a point" at the touch (`FaceClosesToPoint`); its `blend_into_walls` takes closed wall loops only, each read as the wall standing within it (the step's foot is an open chain; a pocket's sides stand outside theirs), and gives nothing for the boss either.
- scx: builds every case Full clean at the truth within 1e-9 relative (`round_into_wall::plan` reads open runs and a pocket's sides by the face's loops' sense).
- Row: `PF5378` (beyond the pin, the row's own cases).
- Evidence: scx-blend `tests/rim_blend_tangent_wall.rs`; the peer's pin probe (SolidCraft peer, 12-17).

### `rim-blend-under-a-wall-off-the-rim-refused`

**solidcore refuses a chamfer or round of a hole's rim whose band runs under the foot of a wall standing just off the rim (a step's side, a pocket's side, a boss); scx builds the round cut off by the wall carried on down into the plate, and the chamfer as if the wall went on below the plate's top (ruling d7, D69 A).**

- Input: SolidCraft's `box_tangent_circle` shape (row `PF5377`): the plate (0, 0, -10)-(40, 30, 0), a wall whose foot is the line y = 20 (a step (0, 20, 0)-(40, 30, 10), the side of a pocket (2, 2, 0)-(38, 20, 10) cut in a block (0, 0, 0)-(40, 30, 10), or a boss (10, 20, 0)-(30, 26, 10)), a hole of radius 5 about (20, 14), 5 deep; an equal chamfer of 3 or a round of 3 on the hole's top rim (1 mm off the foot).
- Truth, chamfer (the owner's ruling d7, kept by D69 A, row PF5564): built as if the wall went on below the top, what it takes cut from the plate: the whole ring by Pappus, `2 pi int_5^8 (8 - rho) rho drho = 54 pi` = 169.646003, the wall's foot standing over the chamfer (step 12 faces, pocket and boss 15). PF5377 had taken the into-wall rule for the chamfer too (`54 pi - 2 I`, 158.361129034, step 11, pocket and boss 14; picture coord `PF5564/rim-chamfer-step-d3.png`); D69 is open, and option C would bring that figure back.
- Truth, round: the blend's section about the hole's axis outside the wall's plane y = 20 carried down (the rule of PF5313, the pin's own `blend_into_walls` for a boss's foot): PF5377's chamfer form for reference `54 pi - 2 I`, `I = F(8) acos(3/4) - 6 [4 s - (r s / 2 + 18 ln(r + s)) / 3]_6^8`, `F = 4 r^2 - r^3 / 3`, `s = sqrt(r^2 - 36)`: 158.361129034; round 66.5631964 (the section integral). Step 11 faces, pocket and boss 14.
- solidcore: refuses the chamfer as too large (largest 1.004, the peer's report on the row); its `blend_into_walls` plans only loops of feet alone (the step's foot is open; the pocket's sides hold the face).
- scx: before PF5377 built the chamfer as d7 does (169.646003) and refused the round of 3 at the step and the pocket (fits 0.99); PF5377 built both by the into-wall rule; since PF5564 the chamfer is d7's again and the round the into-wall rule's, every case Full clean at its truth to 1e-7.
- Row: none for the pin's refusal (scx right); scx's own wrong body was PF5377.
- Evidence: scx-blend `tests/rim_blend_by_a_wall.rs`; the closed form above.

### `offset-trim-along-a-side-kept-half`

**solidcore refuses an offset of an offset B-spline sheet: the second offset's trim along one side of its face, extended past the face, strays outside the domain by fitting noise and keeps half its length, leaving a 15 mm gap; scx builds it exactly.**

- Input: SolidCraft #33275 (row `PF5426`): the dome, one bicubic B-spline sheet over [0, 30]^2 (4 x 4 net, control point (i, j) at (10 i, 10 j, z), z 6 for i, j in {1, 2}, else 0, weights 1), offset by 2 (tolerance 0.01), then that sheet offset by 3.
- Truth: the dome is z = 54 u (1 - u) v (1 - v); the offset by 5 has area the integral of (1 - 2 d H + d^2 K) dA = 1105.901455669 (Simpson, 300^2 and 600^2 steps agree within 2e-11 relative), every point 5 from the dome.
- solidcore (pin 8bab5bcad1): refuses the second offset under Certify, "a gap in its offset's loops cannot be bridged", gap 15.15 mm (the peer's report). `find_uv_curve_ivl_in_domain` (surface/surface/p1.rs) joins a neighbouring piece of the extended trim only within the domain's `scaled_zero` (2e-12 on [0, 1]^2); the fitted trim along v = 1 strays about 1.5e-10 outside, so it keeps [0.5, 1] of [0, 1]. Fixed upstream after the pin (#33293: the kernel's UV point tolerance, `EFF_ZERO_SQRT * (1 + |uv|)`).
- scx: builds both offsets under Prove and Sample, no warning: the offsets are exact (base and distance; the nested offset folds into one distance 5), one face and four edges, area 1105.901455667 (2e-12 from the truth), 5 from the dome within 1e-14. scx re-meets the moved edges by section and has no extended-trim interval step, so the mechanism case (#33293's UV curve test) has no scx counterpart.
- Row: none for the pin's refusal (scx right); `PF5426` adds the test.
- Evidence: scx-offset `tests/sc_b12/surface_offset.rs` `an_offset_of_an_offset_is_its_first_base_offset_by_the_total`; pin source at 8bab5bcad1 (`scaled_zero` in `find_uv_curve_ivl_in_domain`).

### `wedge-against-its-wall-past-the-front-refused`

**solidcore refuses a constant round of a wedge's top front edge against its wall once the radius passes the front's height, though it builds every smaller radius there and the same radius on the free wedge; scx builds it by the into-wall rule.**

- Input: SolidCraft's `tapering_plate(0, true)` (`fillet_fit_taper_closes_to_a_point`, row `PF5420`): the wedge (0, 0) (40, 0) (0, 20) from z 0 to 15, joined to its wall (40, 0) (0, 20) (0, 30) (40, 30) from z -15 to 30; its top front edge (the line y 0, z 15) rounded r 16.
- Truth: the round on the part without the wall above the top, cut off by the wall carried down through it: at `x` the section less the corner region outside the ball's circle out to `s = min(c, 20 (1 - x / 40))` and above the bottom. Past the front's height the circle follows the fillet's edge overflow, as on a plain 15 high slab in both kernels: keeping the front's bottom edge (`KeepEdges`, a new SolidCraft fillet's default) the circle passes through the front's foot, `c = sqrt(r^2 - (r - 15)^2)`, 40210.9255073 at r 16; rolling past (`RollPast`, SolidCraft's taper fit) the round's own circle `c = r` cut by the bottom, 40195.5788209 (the free wedge's r 16, 4195.578820867683 on the pin, plus the 36000 wall).
- solidcore (8bab5bcad1): r 3 to 15 build at the truth (r 15 40392.1458676443, the free wedge's round plus the wall); r 15.1 and 16 refused in both overflow modes, `unsupported: a blend past its faces lies on the body's boundary away from its creases` (not too large, so SolidCraft's taper fit never runs and the app test fails on the pin too).
- scx (before PF5420): refused r 12 to 16 (`the overflow is not built: the vertex is not a corner of three edges`). Now r 12, 15 and 16 build Full clean at the truth to 1e-6 (r 16 by scx's slab law).
- Row: none for the pin's refusal (scx builds). The slab past its front's height is not a difference: the pin builds the slab (0,0,0)-(40,30,15) r 16 at 15821.662450735623 keeping the edge and 15802.894104338413 rolling past, scx the same in each mode (row `PF5425`, closed without a code change).
- Evidence: scx-blend `tests/law.rs` `a_wedge_against_its_wall_is_rounded_into_the_wall`; a pin probe of `kernel-solidcore` `fillet` on the same bodies under each `fillet_overflow_scope`.

### `pin-normalize-jacobian`

**solidcore's surface-surface normalize equations (`SsNormalizeEnfo::evaluate`, `surface/surface/p4.rs`, the undirected case) put `S_Bv`'s unit dotted with `S_Bv` where the derivative of the fourth equation along `u_B` needs `S_Bu`: a wrong Jacobian entry, so Newton converges more slowly or not at all from farther guesses (the solution itself is unchanged).**

- Input: any call of `Surface::local_surface_solve` with `SolverOperation::Normalize` (e.g. `compute_point_values` step 7 beside a near-tangent crossing).
- Truth: `d/du_B (gap . unit(S_Bv)) = gap . d unit(S_Bv)/du_B + unit(S_Bv) . S_Bu`.
- solidcore: `jac(3, 2) = s2v_unit_u . gap + s2v_unit . s2v`.
- scx: `scx_ssi::two_point::normalize` (PF5402) uses the derivative above.
- Row: none (scx right). Evidence: the derivation above; the pin source line (p4.rs, the `else` branch's `jac.set_at(3, 2, ...)`).

### `chamfer-line-through-bending-face-solver-fails`

**solidcore refuses an equal chamfer at the foot of a ring standing on a plate for every distance between the one whose line touches the ring and the ring's top, as its surface solver fails, though it builds the same shape (a chamfer whose line passes through a face bending away, that face's sliver taken off) on SolidCraft's boss; scx builds it to the feet asked.**

- Input: SolidCraft's `issue_1080_tests` ring (row `PF5476`, test change `PF5488`): the plate (-35, -35, -10)-(35, 35, 0) united with a torus about z through the origin, major 17, minor 3; an equal chamfer d of the ring's foot edge (the circle rho 20, z 0, picked at (20, 0, 0)).
- Truth: in the section (rho, z) the tube is the circle about (17, 0) of radius 3, the plate's foot P = (20 + d, 0), the tube's foot Q at chord d from E = (20, 0): cos t = 1 - d^2/18, Q = (17 + 3 cos t, 3 sin t). For d <= 3 the line PQ clears the tube (tangent at Q at d = 3); for 3 < d < 3 sqrt 2 = 4.24264 (the tube's top) it enters the tube before Q, and the chamfer with both feet at d adds 2 pi (triangle(E, P, Q) times its centroid's rho, less the circular segment E..Q times its centroid's rho), less the tube's sliver above PQ revolved: d 3.5 478.867737978, d 4 517.168111233, on the body's 50510.049473367. Past the top there is no chamfer on the tube's curve (too large).
- solidcore (pin 3c52d2d4a3): builds d 2.9 and 3 at the truth (384.781660800, 402.642957979); refuses 3.01 to 4.24 with `BlendFailed` 1001 "Fillet Surface Computation Failure" (the SMLib-derived solver failing, not a size rule), so SolidCraft's `chamfer_max` named 3; refuses 4.243 and up as `NoRoom`. On SolidCraft's 5.5 and 12 mm boss chamfer its solver succeeds and it builds the same kind of shape.
- scx: builds 2.9 to 4.242 Full clean at the truth within 1e-8 of the added volume (4.242: 513.680168716 against 513.680164947, 7e-9), 9 faces, the sliver past the line taken off (rule of `PF4599`/`PF4822`); refuses 4.243 and up (`ChamferThroughFace`). A deliberate difference from the pin: its refusal of 3.01 to 4.24 is a solver failure, not a size rule, so scx builds those sizes as asked rather than refusing them; review t2 confirmed +517.168111233 at d 4 and +513.680164947 at 4.242 independently.
- Row: none for the pin's refusal (scx right); `PF5476` added the test, `PF5488` the SolidCraft test change.
- Evidence: scx-blend `tests/ring_and_boss_foot.rs` `a_chamfer_short_of_a_ring_s_top_builds_to_its_feet_and_past_it_is_refused` (4.243 and up asserted `ChamferThroughFace`); the pin probe of PF5476 (notes/area-outcome-check-1-handoff.md).

### `screw-blade-inner-helix-round-refused`

**solidcore refuses a round of a screw blade's inner helix edge from r 0.5 ("SMLib Fillet Surface Computation Failure") where a round of up to r 2.443232 fits.**

- Input: an ellipse (semi-axes 5 and 10) swept 10 mm up Z with a 270 degree twist, bored by an r 6 cylinder about Z (two congruent blades); one inner edge (the bore against the helicoid flank, a helix of radius 6 rising 19.47 degrees) rounded alone, r 0.5 to 2 (SolidCraft user case; the blade at -y, both its inner edges).
- Truth: the blade is screw-invariant, so the round takes 10 times the area of its z slice: the slice of the pipe of radius r about the centres' helix between the bore and the ellipse. r 1: 256.1687436, r 1.15: 251.3366256 (blade 272.6228735). A single edge's round fits until its bore rail reaches the other inner edge, at r 2.443232 (re-derived by row `PF5521`, which found 2.412371 here before: the bore rail lies 1.72 and 0.93 degrees short of that edge at r 2.4 and 2.42, which build at 185.603769 and 184.026716); the rounds of both inner edges together overlap past r* = 1.144767.
- solidcore: refused from r 0.5 (the user case's survey on the pin).
- scx: builds r 0.1 to 1.15 on the blade at -y at the truth (`screw_blade_one_edge::one_inner_edge_rounds_past_where_both_meet`, r 1.15 to 1e-9); r 1.5 and 2 are refused `geom_run_out` (the run-out's support is not carried past its domain, PF5464).
- Row: none for the pin; scx's r 1.5 and 2 are PF5464's (C1). Evidence: the derivation above and the scx test.
### `drop-verdict-takes-a-saddle`

**solidcore's verdict on a local point drop (`drop_result_verdict`, `surface/surface/p7.rs:3376`) takes a point the local solve stopped at as the foot wherever the distance's gradient is within its tight tolerance, so a saddle or a farthest point of the distance is the drop's answer, with no global solve.**

- Input: the NURBS patch S(u, v) = (u, u^2, v) over [-1, 1]^2 (quadratic in u, linear in v); p = (0, 1, 0) dropped from the guess (0, 0) (t2, review 1218zz30).
- Truth: the nearest points are (+-sqrt(1/2), 0) at distance sqrt(3/4) = 0.866; at (0, 0) the distance is 1, and it falls along u either way (d^2 = 1 - u^2 + u^4).
- solidcore: by its code, Newton from (0, 0) stays at the stationary point; the gradient there is 0, so the verdict is `Foot` and the drop answers (0, 0) at distance 1. Not run on the pin.
- scx: `scx_blend::fit::verdict` takes a square point (or a point moved to a domain end) only where the distance's second derivatives are not negative along every parameter its first derivative vanishes along, at a domain end too (S_i . S_j - (p - S) . S_ij); the point is refused and the search answers. Test `fit::tests::a_square_point_is_a_foot_only_where_nearest`.
- The same at a domain end (t2, review 1218zz55): the patch with u over [0, 1] only, p = (0, 1, 0) from (0, 0): moving inward is feasible and the distance falls (1 - u^2 + u^4), so (0, 0) is no foot; and on the full patch p = (0, 1, 1.5) from (0, 1), held at v = 1 to first order but free along u (second derivative 1 - 2 = -1). By its code the pin's verdict takes both (its end test reads only the first derivative). Test `fit::tests::a_square_point_at_a_domain_end_is_a_foot_only_where_nearest`.
- The same at an internal C1 knot (t2, review 1218zz69): S(u, v) = (u, y(u), v) with y = u^2 for u < 0 and 0 above, written with a double knot at u = 0 (degree two). p = (0, 1, 0) at (0, 0): the distance is least to the right and falls to the left (1 - u^2 + u^4). The pin's verdict reads one jet (scx read only the piece above too, so it took the knot with the bend below and refused it mirrored). scx now reads each feasible direction on its own piece in both parameters. Tests `fit::tests::a_square_point_on_a_c1_knot_is_a_foot_only_where_nearest_on_both_sides` and, in a ball's search (true radius 0.4 + sqrt(0.11) = 0.7316624790), `fit::tests::a_ball_whose_centre_leaves_a_c1_knot_touches_where_nearest`.
- The same where C0 knot lines cross (t2, review 1218zz86): S(u, v) = (u, y, v), bilinear on knots [-1, -1, 0, 1, 1] both ways, its 3 x 3 controls at y = 0 but (-1, 1) at y = 4 (y = -4uv on u < 0 < v). p = (0, 1, 0) at (0, 0): square to every piece, least on three; along (-t, t) the squared distance is 1 - 6t^2 + 16t^4, the nearest drop (-sqrt3/4, sqrt3/4). The pin's verdict reads one jet; scx read the two diagonal jets and, finding them equal, one piece, so took the origin as the foot. scx now reads every feasible quadrant. Tests `fit::tests::a_square_point_where_c0_knot_lines_cross_is_read_on_every_quadrant` and, in a ball's search, `a_ball_whose_centre_leaves_where_c0_knot_lines_cross_touches_where_nearest` (rho = 1/4 + sqrt(1/10) = 0.566227766016838, both drop routes, both mirrors).
- Inside a tiny domain, and flat along an axis (t2, review 1218zz94). The smooth bilinear patch S = (x, -4xz, z), x = 2u/d - 1, z = 2v/d - 1 on knots [0, 0, d, d], p = (0, 1, 0) at its centre (d/2, d/2): along x = -z = t the squared distance is 1 - 6t^2 + 16t^4, the nearest sqrt(7)/4. At d = 2^-39 scx's absolute 1e-12 end strip made the centre an end in both parameters, read on one quadrant, and took it as a foot; ends are now read by membership. And the cubic patch S = (u, u^2/2 + u^3 - 2uv, v) on the unit square, p = (0, 1, 0) at the corner (0, 0): its Hessian [[0, 2], [2, 1]] is not negative over the corner's quadrant, but zero along v = 0, where the squared distance 1 - 2u^3 + (u^2/2 + u^3)^2 falls at third order (the nearest at u = 0.74494106359, distance 0.80653716406); scx now lets the mixed term settle a quadrant only where both axes rise strictly. The pin's verdict, reading the gradient only, takes both. Tests `fit::tests::a_saddle_inside_a_tiny_domain_is_read_both_ways`, `a_ball_whose_centre_leaves_a_saddle_in_a_tiny_domain_touches_where_nearest` (rho = 1/4 + sqrt(1/32) = 0.426776695296637) and `a_corner_flat_along_an_axis_is_no_foot`.
- Row: none (scx right). Evidence: the closed form above and the scx tests.

### `fit-unrolled-ball-not-confirmed`

**solidcore's fit of a round on its faces (`largest_size_on_its_faces`) confirms the ball through a boundary point on the round's own section only where a rail rolled over (`rolls_through`, solidcore-native); an unrolled round's fit takes any ball that touches both faces' surfaces, including one the round never rolls, and can name a size below one that builds.**

- Input: the screw blade of `screw-blade-inner-helix-round-refused`, edge A (no seam) rounded r 2.5, past its bound.
- Truth: the round's bore rail reaches the far inner edge B at r 2.443232 (that entry's z-slice derivation); r 2.4 and 2.42 build at the closed form.
- solidcore: no figure on this input (it refuses the edge from r 0.5). By its code, the unrolled fit sizes the ball through the flank's major tip that touches the bore beneath it, r 1.99, which is not the round's ball (scx with the pin's rule named exactly that, refusing r 2.5 as "builds up to 1.99" while 2.42 builds).
- scx (row `PF5557`): an unrolled ball's fit on a NURBS or procedural face is confirmed on the round's own section (`fit::rolls_through`), so the tip's ball bounds nothing. The ball through B at 2.443230 is shown; balls through other points of B whose drops lose the flank's sheet are not shown to touch and lie below it, so no size is named and the station's refusal stands (scx-blend `tests/screw_blade_runout.rs` `past_edge_a_no_size_is_named_while_the_bound_is_unresolved`; the size waits on row `PF5599`).
- Row: `PF5557`. Evidence: the test above; the derivation in `screw-blade-inner-helix-round-refused`.

### `side-cut-end-off-its-side-surface-refused`

**solidcore refuses a round of a dimple's rim across a crease because its side-face cut asks for a curve on the side surface between two ends that are not both on it: the start is taken at the other corner and the end lies off that surface. The cut it needs exists; scx builds both corners.**

- Input: blend-track stand-in 20980 r4 call #8 (credit @dudedagger42): a disc R92 x 60 whose bottom edge is chamfered into the cone `54 (rho - 33) = 59 z`, less the sphere of radius 20 about (38, 0, -6); the dimple's four rim edges (two on the flat bottom, two on the cone) rounded r 4. At each crease point the plane/sphere round A and the cone/sphere round B meet at a side turn.
- Truth (review 1218n, derived from the inputs; +y, -y by reflection): B's ball centre at height `h` is `(u, v, h)`, `L = hypot(54, 59)`, `r = 33 + (59 h - 4 L) / 54`, `u = (r^2 + 38^2 + (h + 6)^2 - 24^2) / 76`, `v = sqrt(r^2 - u^2)`. Its section on the flat `z = 0`, from the cone's foot (`h = 4 * 59 / L`, the crease point (26.74343486, 19.33361560, 0)) to A's rail (`hypot(x - 38, y) = sqrt(476)`, x = (27.02195267, 18.85424294, 0)), is the side cut, 0.55535426 long. A and B meet from x up to X = (27.78991715, 15.04359544, 2.33333333), where both are tangent to the flat. Volume 866563.29869 +- 5e-5, derived without a kernel: the unrounded body 866695.809350464 (exact but for one quadrature) less the two rounds' union, each extended past the crease (132.5106593 by quadrature in sweep coordinates at three resolutions; a Monte Carlo check agrees).
- solidcore (12-18 probe of `calc_fillet_int_side_face`, `fillet_geom/p5.rs`): the +y mitre builds (X to x, within 6.1e-8 of the derived x). The side cut on face 0 (the cone, edge 12) is asked from start (27.065789, -18.879699, 0), at the -y corner, to end x at the +y corner, 37.7 apart. x is off the cone: its signed distance `(54 (rho - 33) - 59 z) / L` is -0.03410721, so no curve on the cone reaches it, whichever corner the start is taken at. `srf_srf_intersection` (`fillet_geom/p2.rs`) returns two candidates, neither through both ends: one degenerate at the start, the other on the cone and A (the opposite choice of round and side face from the cut needed), from (27.065789, +18.879699, 0); its 0.0507 to x is a separate `Minimize` query's miss, not a pass through x. Result `SrfSrfNoCurveThroughEnds`, the operation fails (`SmFilletEdge::CalcFilletIntSideFace(): fail`). Upstream cause (which side surface and which corner's vertex the cut is handed) left open.
- scx: builds both corners in Prove and Sample, 9 faces, Full `solid` with no finding and nothing undecided, 866563.2987866 in both modes (9.6e-5 from the derived volume); each corner's side cut is one edge from x to the crease point owned by the flat and B, its mitre one edge from X to x owned by A and B, the two corners mirror images. Before row PF5486 scx refused it under Prove only (PF2367's close-turn bound, `Marched::kinked`, which stood in for the pin's refusal at the mitre march and also refused the flat-nut groove rounds the pin builds); Sample built the same body.
- Row: PF5486 (the bound removed). Evidence: scx-difftest `t_fillets.rs` `a_dimple_rim_round_across_a_crease_builds_both_side_turns`; reviews 1218n / 1218p (the derivation and the pin log's distances).

### `screw-blade-helical-edge-round-refused`

**solidcore refuses a round on a screw blade's helical inner edge at most radii (the round runs out obliquely through both flat caps), and which radii it builds depends on where the bore's seam cuts the edge; scx builds edge A at the closed form up to r 2.42 (its bound is 2.443232; past it scx refuses, naming no size yet) and edge B (seam 1.86 below the cap) up to r 1 (row `PF5521`).**

- Input: SolidCraft user case (row `PF5464`): an ellipse (semi-axes 10 along y, 5 along x) swept 10 mm up Z with a 270 degree twist, cut by an r 6 cylinder about Z (two congruent blades, each 272.6228735); one helical inner edge (r 6, pitch 40/3, 29.99 mm) between the bore and the twisted flank, rounded r.
- Truth: the bore leaves the blade screw-invariant, so the round is a helical sweep of one section cut square by the caps and takes the same area from every z-slice: V = 272.6228735 - 10 A(r): r 0.25 271.382950, r 0.5 268.050466, r 1 256.168741 (the user case's derivation; every congruent edge scx builds agrees within 4e-5).
- solidcore (pin 3c52d2d4a3 lineage, the peer's v0.64 runs): edge A (no seam on it) refused at r 0.1 to 1, `SMLib fillet ... Fillet Surface Computation Failure`; edge B (seam 0.56 below the top cap) builds r 0.1 and 0.25 (271.382987), refuses r 0.5 "larger than the faces allow" and r 1 to 2 by SMLib; the other blade's edges build r 0.1 and 0.25 only.
- scx (after `PF5464` slice 1): edge A and edge B with the seam 1.86 below the cap build r 0.1 to 1 at the truth (Sample); edge B with SolidCraft's seam builds r 0.1 and 0.25, and r 0.5 and 1 are still refused (`blend_unrolled`, the top link wholly past the cap: row `PF5464`'s next slice).
- Row: `PF5464` (scx's own case). Evidence: scx-blend `tests/screw_blade_runout.rs`; the peer's survey in the case's drop folder.  Same blade as `screw-blade-inner-helix-round-refused` (that entry: the -y edge, its survey; this one: each edge and seam placement on the peer's runs).

### `clear-point-past-round-edge-not-nearest`

**A pin bug, carried by scx for parity (PF5520): solidcore's `face_point_clear_of_edges` says a pick past a smoothly curved edge comes back at the nearest clear point, but past a round edge it comes back off the pick's normal to the edge, a clear point some way along the edge.**

- Input: a cylinder r 5, height 10 (the pin's `make_cylinder`, scx's testkit `cylinder`); its top cap; a pick at radius 8 at angle 0.7 rad, z 12; reach 1 (margin 1: the cap's room is 5).
- Truth: the cap's points at least 1 from its rim are the disk of radius 4, so the nearest to the pick's drop (radius 5 at angle 0.7) is radius 4 at angle 0.7: (3.059369, 2.576871, 10).
- solidcore (pin 6ead6f50ca): (2.882871, 2.772914, 10), radius 4 at angle 0.766 rad, 0.26 from the truth. The way in is read at the coarse clear point on the way to the nearest interior sample (square to the rim there, not at the pick), and the stretch from the pick along it crosses radius 4 at another angle.
- scx (row `PF5520`, the same route): (2.838906, 2.817910, 10), radius 4 at angle 0.782 rad, 0.33 from the truth: scx's interior samples (`FaceRecord::line_uvs`) are not the pin's, so the coarse clear point and its way in differ. Both answers are clear by exactly the margin, which is what a pick needs; neither is the nearest.
- Row: `PF5520` (X, pin bug carried by port; fix: read the way in at the pick's own edge point). Evidence: scx-bodyq `tests/clear_point.rs` `a_pick_past_a_round_edge_comes_back_clear_by_the_margin`; the pin's answer from a probe on pin 6ead6f50ca.

### `rim-chamfer-past-the-wall-foot-refused`

**solidcore refuses an equal chamfer on a hole's rim through a round once the chamfer is wider than the hole's wall is tall under the round; the chamfer keeps its definition and the bottom face trims it. scx builds it at the truth up to the hole's break-out.**

- Input: the `chamfer-held-at-feet-short-on-a-round` block (`[0, 50] x [0, 50] x [0, 10]`, its top edge at `x = 0` rounded r 10, a through hole r 5 about the vertical axis at `(10, 25)`) with an equal chamfer d on the hole's whole top rim (SolidCraft user case `the_toilet`, row `PF5366`; `crates/scx-blend/tests/toilet_rim_chamfer.rs`). Under the round the wall is `sqrt(100 - (x - 10)^2)` tall, least at `(5, 25)`: `sqrt(75)` = 8.660; on the top plane it is 10; at `10 pi / 3` = 10.472 the foot on the round reaches the round's bottom edge and the hole breaks out.
- Truth (Brett's ruling D59 law, each foot d along its face's section in the plane square to the rim, the wall continued below the bottom): the body less the round and the hole 23154.281761, less the chamfer's wedge with each section's polygon clipped to `z >= 0`, by a section integrator at 20 and 40 Gauss intervals per quarter, 32 and 64 chords per face section, Richardson: d 8.7 21392.036492, 9 21250.603204, 9.99 20754.626525, 10 20749.4388, 10.01 20744.248944, 10.2 20645.426405 (research 88, "PF5366 as built" and "PF5366 slice 2"). Past 8.660 the chamfer meets the bottom face along a crease outside the hole, between the two points where the wall's foot leaves the wall; past 10 the crease runs all the way round and the wall is left only under the round.
- solidcore (row `PF5366`'s report, pin 3c52d2d4a3 lineage): builds the chamfer up to d 8.05 only and refuses every larger size.
- scx: from row `PF5366` (the pin's crease trim of the sheet traced past the wall, `trim_at_creases`, round the closed rim) builds 8.7, 9, 9.99, 10.01 and 10.2 within 3e-5 of the truth (8.7, 9 and 10.2 checked Full clean by its tests) (8.7: 21392.036464; 9: 21250.603176, 11 faces; 10.2: 20645.426380, 9 faces); refuses 10.6 (past the break-out, right), naming the wall. Still refused: exactly 10 (the wall's rail on the plane lies on the bottom circle and leaves it tangent under the round; the split refuses that contact as undecided) and 9.8 to 9.9 (the plan finds a second leave of the round's rail at the round's bottom edge near the rim's end, a wrong root of the foot: the truth's foot there is at about `(9.99, 39.9, 10)`), each a later scx row.
- Row: `PF5366` (scx's own case). Evidence: research 88, "PF5366 slice 2"; coord pictures `PF5366/toilet-d9.png`, `PF5366/toilet-d10.2.png`.
- Seen: pin 3c52d2d4a3.

### `plate-top-round-onto-wall-foot-refused`

**solidcore refuses the round of a plate's top front edge wherever the plate's top narrows below the radius against a wall standing behind it (`TooLarge`, `RunsIntoMaterial`, naming 2 mm; `NoRoom` keeping the edges past R 21), and at a top closing to a point (`BlendFailed`, "a blend past its faces lies on the body's boundary away from its creases"). The round of the plate, stopped on the wall carried on down, exists; scx builds it.**

- Input: SolidCraft's `tapering_plate(tip, wall)` fixture (rows `PF5527`, `PF5528`): the plate (0,0) (40,0) (40,tip) (0,20) extruded z 0 to 15, joined to the wall (40,tip) (0,20) (0,30) (40,30) from z = -15 to 30; the edge at (20, 0, 15) rounded r, `EdgeOverflow::KeepEdges` or `RollPast`.
- Truth (section integral, review 1218zb and scx-blend `tests/plate_round_into_wall.rs`): the section square to x is constant; with the ball's centre `(c, 15 - r)`, `c = r` (rolled past, or r <= 15) or `sqrt(30 r - 225)` (keeping the front's bottom edge), the plate left at height z starts at `y0 = c - sqrt(r^2 - (z - 15 + r)^2)`, its horizontal section `20 ((20 - y0)+^2 - (tip - y0)+^2) / (20 - tip)`, plus the whole wall `900 (40 - tip)`. Tip 2: r 20 38251.667464 / 37947.019734 (keep / roll), r 22 38019.341133 / 37499.198867, r 25 37731.653540 / 36862.004210; tip 0 r 16 40210.925507 / 40195.578821.
- solidcore (pin 3c52d2d4a3, `blend_with`, 12-18 probe): tip 2, r 3 to 20 (both overflows) and r 22, 25 rolling past: `TooLarge { size: 2, why: RunsIntoMaterial }`; r 22, 25 keeping the edges: `NoRoom`; tip 0 r 16: `BlendFailed` (Unsupported). Its round into the wall (`blend_into_walls`) takes closed wall loops only; this wall's foot is an open run (scx row `PF5378`).
- scx: builds every case above in Prove and Sample, Full clean, the wall whole, at the truth within 1e-7. Before `PF5527` scx built r >= 12 at tip 2 by the crease trim or the kept edge as if the wall were not there, cutting the wall (r 20 37408.437 below r 22's 37436.894).
- Row: `PF5527` (scx's own case). Evidence: scx-blend `tests/plate_round_into_wall.rs`.

### `seam-splits-a-smooth-cut-curve`

**solidcore leaves a smooth intersection curve in two edges where a cut ends a cylinder's seam on it, so a pick names half the curve and a round along it is two faces; scx moves the seam off the curve and the curve is one edge.**

- Input: Brett's `cylinder_intersect` (row `PF5460`): a post r 10, h 20 on +z, its seam at +x, cut by a cylinder r 10 along +y through (10, *, h). The seam's ruling ends at the cutter's lowest point (10, 0, h - 10).
- Truth: the two walls meet in one smooth curve from the top cap to the top cap; its vertex at the seam holds only the seam and the curve's two pieces, which run on (the surface's parameterisation, #2864).
- solidcore: the curve is two edges at (10, 0, h - 10) (26.5522 each at h 15); a fillet r 2 along it is two blend faces meeting across a 2.8067 cross edge (the peer's report).
- scx: the Boolean turns the seam onto a ruling in the middle of the widest certified free gap of the curve's angles, splitting the top rim's arc there as any cylinder's seam splits its rim (h 15, the user's cut: the ruling at 180 degrees, (-10, 0, 0) to (-10, 0, 20); t2's ruling A, 12-18). It never turns the seam through the curve's ends, though they are existing vertices: each is the End of any round along the curve, and a seam there crowds it. The pin refuses that layout too: its open shaft (`open_shaft_flat_end_refusals_name_the_interior_peak_that_fits`) made with the seam through the flat's foot, 53.13 degrees, refuses the round of 3 (`TrimLeaks`), which it builds with the seam at 0 or 180. The curve is one edge wherever the seam was made (+x, -x, 30, 85 and 90 degrees), Full clean under Prove and Sample, volumes 4379.621811887 / 5121.686078618 / 5863.750345348 at h 15 / 20 / 25 (t2's integral); the user's r 2 round is one face from a pick on either half.
- The same seam moved in the pin's own blend tests' bodies: the open shaft's flat side edge is one edge (seam at 180, the bottom rim split there); scx's round and chamfer fits there are the seam-0 ones (3.970440964, 0.277640279), and the fit named past the End's side edge reads the bottom rim across the seam's vertex. The pin's fits depend on the seam: with it made at 90 or 180 degrees (the side edge whole) the pin refuses the round of 3.9 (fit 3.980), names 0 for the round of 4 and for chamfers of 0.5 up, and names 0.209 (90) or 0.278 (180) for the chamfer of 0.27, where with the seam at 0 it builds 3.9 and names 3.970 and 0.977 (pin 3c52d2d4a3 probe). The tilted boss's root ellipse (#2358) is one edge where the pin leaves two.
- Row: `PF5460`. Evidence: scx-boolean `tests/seam_ends_on_cut.rs`, scx-blend `tests/round_on_turned_seam.rs`, `tests/open_shaft_flat.rs`, `tests/mixed_end_overflow.rs`.

### `offset-bound-at-origins`

**solidcore's analytic offset relation reads two near-aligned planes, cones, cylinders or tori at their frames' origins and bounds the departure by the patches' diameter, so a wall whose patches lie far from the origins is certified `Exact` with a thickness and a bound that both miss the gap there by orders of magnitude.**

- Input (review 1218zz10, t2's probe): the floor plane z = 0 and a roof through (0, 0, 2) with normal along (-1e-7, 0, 1), frames' x along +x, both faces over u in [100000, 100010], v in [0, 10]; the balls read 2.0100005; `offset_relation` with budget 0.04 and coincidence 1e-5. Also two cylinders, radii 10 and 12, axes 1e-7 rad apart through the origin, read over heights [100000, 100010].
- Truth (closed form): the roof lies at z = 2 + 1e-7 x, so the gap over the patch runs from 2.0100000 to 2.0100010; the cylinders' axes lie 0.01 apart at height 100005 and the wall runs from 1.99 to 2.01 round the tube.
- solidcore (pin 6ead6f50ca, `surface::offset_wall::analytic_wall` and `query::offset_wall::offset_relation`, read, not run): the plane thickness from the frames' origins, 2.0, and the bound `offset + angle * diameter` = 1.4e-6 (scx before this fix, the same formula, returned `Exact { thickness: 2.0, bound: 1.43e-6 }`); the cylinders' bound likewise 1e-7 times the patches' diameter.
- scx: the closed form and its bound are read over the two patches (`analytic_wall` anchored at their box): the planes `Exact { thickness: 2.0100005, bound: ~1.2e-6 }` with every corner of either patch within the bound; the same patches with the frames moved onto them read alike; the cylinders `Unproved` (the axes lie 0.01 apart at the patches, past the coincidence).
- Row: `PF4587` slice 2 (t2 hold 2). Evidence: scx-bodyq `tests/wall_read.rs` `an_offset_bound_is_read_over_the_patches_not_at_the_origins`, `a_leaning_tube_far_up_its_axis_claims_no_tighter_bound_than_its_lean`.
- Seen: pin 6ead6f50ca.

### `offset-bound-past-the-apex`

**solidcore's analytic offset relation reads two coaxial cones of one half-angle as an offset wall of thickness `|r_b - r_a| cos α` everywhere, with bound 0, though a patch that runs past the other cone's apex has points whose nearest point on that cone is the apex, farther than the generator distance: a false `Exact` bound.**

- Input (review 1218zz18, t2's apex control): two cones about z at half-angle π/4, radius 3 and 1 at z = 0, whole turns; the outer over heights [-2.5, 3], the inner over [-0.99, 3]; thickness √2, budget 0.04. In a solid: the polygon (0.9, -2.1), (6, 3), (5, 4), (0.01, -0.99) revolved about z, faces 0 and 2.
- Truth (closed form): the inner's apex is at z = -1; the outer's point (0.5, 0, -2.5) has its foot on the inner's generator at a negative radius, so its nearest point on the inner cone is the apex, √2.5 = 1.581 away, not √2. The wall is not √2 thick over the outer patch's lowest metre.
- solidcore (pin 6ead6f50ca, `surface::offset_wall::analytic_wall` and `offset_relation`, run in a pin probe): `Exact { thickness: 1.4142135623730951, bound: 0.0 }`. With the outer from z = -1.5 (every foot on the nappe): `Exact { thickness: 1.414..., bound: 3.9e-15 }`, which is right.
- scx: `offset_relation` takes the generator distance only where every point of both patches has its foot on the other cone's nappe past the alignment motion (`on_nappes`), else `Unproved`: the outer from z = -2.5 is `Unproved`; from z = -1.5 `Exact √2`, bound under 1e-12.
- Row: `PF4587` slice 2 (t2 1218zz18). Evidence: scx-bodyq `tests/wall_read.rs` `a_cone_read_past_the_others_apex_is_not_an_offset_wall`; scx-make `tests/wall_of_revolved_cones.rs` `a_wall_running_past_the_inner_cones_apex_is_not_an_offset_wall`.
- Seen: pin 6ead6f50ca.

### `offset-wall-definition-past-its-proofs`

**solidcore's offset relation reads a sheet's definition as the wall's thickness wherever the sheet's base is proved the other face's surface over their overlap only, whatever part of the base the sheet is over; and its map orientation multiplies the two slopes, which underflows.**

- Input (review 1218zzCJ, t2's probe): degree (1, 1) surfaces extruded along y from 0 to 1: `A` over u in [0, 1] with (x, z) columns (0, 0), (1, 0); `B` over u in [0, 2] (knots 0, 0, 1, 2, 2) with (0, 0), (1, 0), (1.15, 0.015). The sheet `B + 2 N` over u in [1.1, 1.9] (the tilted part), `A` over the x span it projects to (0.815993 to 0.935993); estimate 2, budget 0.04. Second: one bilinear unit square written over [0, 2^300]^2 and over [0, 2^-300]^2.
- Truth (closed form): the identity of `B` and `A` holds for u in [0, 1] only; the sheet's points lie 2 from the tilted part, and 1.99382 (at u 1.25) to 2.00132 (at 1.75) from `A`: no exact wall 2. The square's map is a positive scaling by 2^-600 and keeps the orientation.
- solidcore (pin bbb1e5b47b, `surface::offset_wall::one_surface_sense` and `defined_thickness`, read, not run): `certify_nurbs_full_coincidence_map(.., false)` proves the overlap's identity with the overhangs apart, and `defined_thickness` takes `|d|` = 2 with no look at the boxes the faces use. `AffineMap::keeps_orientation` reads `au * av > 0`, 0 for the square one way (both slopes 2^-600): turning.
- scx: `one_surface_sense` asks both used boxes to lie in the proved overlap (`Coincidence::covers_in_a`/`covers_in_b`, its ends rounded inward), the sheet's box carried into its base through the definition's flips: `Unproved` both ways; `B` run on flat to (2, 0) under a unit-box sheet stays Exact 2. scx's own `Offset::regular_on` may prove the fold over a part of the fitted box: `definition` also asks the face's box inside the fold-checked box and the fit's, the check not on a face's part only (a parabolic cylinder's sheet 1 into its hollow, checked over u in [0, 0.15], read over the unit square: `Unproved`, not Exact 1 where a point lies 0.866 from the base). `keeps_orientation` compares the slopes' signs.
- Row: `PF4587` slice 3a (t2 1218zzCJ). Evidence: scx-bodyq `tests/wall_read.rs` `a_sheet_over_its_bases_part_past_the_other_face_is_not_its_offset`, `a_sheet_proved_free_of_folds_over_part_of_its_box_is_no_wall_past_it`; scx-nurbs-surface coincide tests `a_maps_orientation_is_read_from_its_slopes_signs_at_any_scale`, `an_identity_covers_only_the_overlap_it_is_proved_on`.
- Seen: pin bbb1e5b47b.

### `chamfer-boss-flush-with-end-refused`

**solidcore refuses an equal chamfer of a block's top edge whose band runs under a box boss standing on the top with a side flush with the block's end face; it builds the same chamfer with the boss anywhere else along the edge. scx builds it.**

- Input: the PF1559 block `[0, 40] x [0, 30] x [0, 20]`, a box boss `[x, x + 4] x [6, 10] x [20, 25]` joined on its top, the front top edge (through (2, 0, 20)) chamfered 8 (band y 0..8, the boss astride the contact line y = 8).
- Truth (ruling d7, D69 A: the chamfer as if the boss's walls went on below the top, the boss standing whole over it): `24000 - 40 * 8^2 / 2 + 80` = 22800 at every x; 13 faces, 12 where the boss's side and the block's end are one face (x 0 and 36).
- solidcore (pin 6ead6f50ca, KeepEdges): 22800 with 13 faces at x 2 to 34; at x 0 and 36 refused, status 1001 "the end of a rail's run past a face's boundary lies on the lines of two of the face's side edges".
- scx (since PF5564): 22800 at every x, Full clean (12 faces at 0 and 36).
- Row: none (scx right). Evidence: scx-blend `tests/boss_chamfer_position.rs`; coord picture `PF5564/boss-chamfer-8.png`.

### `shell-corner-ball-hair-round-refused`

**solidcore refuses the inward shell of a block whose three corner edges are rounded a hair over the wall, open at the bottom, though the shell exists in closed form.**

- Input (review 1218zz37, t2's reproducer): the 60 x 40 x 25 block, the three edges through (30, 0, 25), (0, 20, 25) and (0, 0, 12.5) rounded together at R3.00002, R3.00005 or R3.000079 (three cylinders meeting in a ball), shelled -3 with `Join::Extend`, the bottom (z = 0) open.
- Truth (closed form): the outside less the 54 x 34 x 22 cavity, its corner sharp (the inside rounds of `r - 3` are under eight zones): `60000 - (1 - pi/4) r^2 (125 - 3r) - (1 - pi/6) r^3 - 40392`, 19371.08502789 mm^3 at R3.00005 (kept inside rounds would change it by under 1e-7).
- solidcore (pin 6ead6f50ca, run in a pin probe through `kernel-solidcore` `fillet` and `shell`): "a wall of 3 mm does not fit: the kernel refuses the offset: a face's surface cannot be extended past its edges ..." at all three radii. With the ball asked open too (or alone) it also refuses ("not proved regular"); scx refuses those as `ShellWhy::OpeningLost` (the deletion takes the ball).
- scx: Full clean, volume within 1e-7 of the closed form at all three radii.
- Row: `PF5517` / `PF5588`. Evidence: scx-offset `tests/shell_hair_round.rs` `the_bottom_opens_under_three_rounds_meeting_in_a_ball`, `an_opening_the_sharpening_deletes_is_refused_not_sealed`.
- Seen: pin 6ead6f50ca.

### `g2-round-rim-chamfer-refused`

**solidcore refuses every equal chamfer of a hole's rim where the hole cuts a G2 round (it builds the same chamfers after a circular round); scx builds them, Full clean to d 7, and from about d 7.5 its chamfer face folds at the bore, a real fold of the chamfer's sections that row `PF5490` is building the trimmed body for.**

- Input: SolidCraft user case `the_toilet` reduced (rows `PF5365`, `PF5490`): a block `[0, 50] x [0, 50] x [0, 10]`, a through hole r 5 about the vertical axis at `(10, 25)`, the top edge at `x = 0` rounded r 10 with a G2 section (`EqualArea`), then an equal chamfer d on the hole's whole top rim (three tangent edges, D59: each foot d along its face's section). scx-blend `tests/g2_round_over_hole.rs`.
- Truth: the chamfer's sections lie in the planes square to the rim; the body is the stock less the regularized union of the filled sections (t2, review 1218r). The volumes here are numerical estimates, not closed forms: the section integral (the normal-plane sweep of `coord/notes/pf5145-truth/rim_truth.py`, the round's profile read from the round the pin also builds: V 23152.050927) estimates at d 8 a removed 1450.2395 +- 0.0015 (Richardson over 40/80 panels and 64/128 section chords), body 21701.8115; at d 8.6 body about 21440.698. On the G2 rim the rim's downward curvature peaks at 0.1301 (rim angle 110.25 deg), so the sections fold at the bore's foot from d about 7.50 (t2: first zero of the foot's progress `J` at 7.50236, the foot's wall angle turning back at 7.50309); at d 8 the foot's path on the bore crosses itself at rim angles 105.44544 / 120.02483 deg (wall angle 99.315248 deg, z 1.992927), a swallowtail; at d 8.6 at 101.78189 / 124.12871 deg (98.451066 deg, z 1.395772). The fold correction is an estimate too: the union removes about 3.1e-6 mm3 more than the signed sweep at each of the two folds (grid classification of the union, three grids 3.0e-6 to 3.4e-6). On the circular round the same curvature is 0.1 and the fold would start at d 10, past the bore's limit 8.660.
- solidcore (pin 3c52d2d4a3 era, the peer's investigation 12-17, `user-cases/the_toilet/res-g2`): "SMLib Fillet Surface Computation Failure"; none of 22 distances tried builds.
- scx: builds d 2 to 7 Full clean (row `PF5365`). From d 7.5 to 8.6 it builds the signed sweep (d 8: 21701.8056, d 8.6: 21440.695), whose chamfer face folds: Full reports `Folds` (Prove) or `Crease` (Sample) on the face and `LoopsCross` on the bore's foot edge. At d 8 the sweep's 21701.8056 and the estimate 21701.8115 differ by about 0.0059 mm3, far more than the two fold corrections (2 x 3.1e-6) and the estimate's +- 0.0015: the discrepancy is open, unexplained. The union's boundary (the chamfer face trimmed at its double curve) is future work in row `PF5490`; its double curve is certified by `scx_nurbs_surface::ruled::double_curve`, not yet wired into the chamfer.
- Row: `PF5490` (scx's folded face); none for the pin's refusal.
- Evidence: coord pictures `PF5490/wall-foot-d8.png`; coord/notes/area-toilet-crease-1-handoff.md.

### `bore-ring-blend-keeps-material-under-pocket-sides`

**Since pin ca90a33b45, solidcore builds a chamfer or round of a bore's floor edge whose ring runs past the floor under a square pocket's sides, and keeps the material under the sides. For the round this is a rule difference pending D69 (question 2: do rounds get the space-clearing setting), not a bug: scx's rounds stop on a wall (PF5551) as the pin's do. For the chamfer scx takes the whole ring (ruling d7, D69 A).**

- Input: blend-track `20515-chamfer-bore-edge-under-a-square-pocket-d2` #7 (d 2) and `20515-fillet-bore-edge-under-a-square-pocket-r2` #7 (r 2): a 40 x 40 x 6 plate, an 8 x 8 x 2 pocket about (20, 20), a bore r 2.5 through its floor (z = 4); the floor is a ring 1.5 wide where the pocket's sides come closest.
- Chamfer (d7, D69 A): the whole ring about the bore's axis, the pocket's sides standing whole over it: `9472 - 25 pi - 2 pi (R^3 / 6 - 3.125 R + 2.5^3 / 3)`, R = 4.5: 9353.666676715.
- Round, the two rules: stop on the wall (the pin's `blend_into_walls`, PF5313, kept by PF5551): 9377.645482995, the whole ring plus the material under the sides, `4 int_4^4.5 int_{|y| <= sqrt(4.5^2 - x^2)} (2 - sqrt(4 - (4.5 - rho)^2)) dy dx` = 0.078614844 (Simpson, 2000 x 4000); the total agrees with the pin's figure to nine decimal places (with `rho = 4 sec theta` in extended precision 9377.64548299477538, 4.7e-12 from the pin's double `40c250d29f2fd055`). Cut under the wall (as the chamfer): the whole ring by Pappus, section `(1 - pi / 4) r^2` at 2.946735878 from the axis: 9377.566868150. (The earlier 9377.566889 subtracted 0.078594 and is 2.1e-5 off.) Section picture with row PF5590.
- solidcore (pin ca90a33b45; pin 6ead6f50ca refused both "too large"): chamfer 9354.766111138 (1.0994 more: the ring past the pocket's half width 4, kept), round 9377.645482995. The d 1.501..1.505 chamfers (#22, #25, #28, #31) differ from the whole ring by that ring part only, 1.1e-5 and less.
- scx: chamfers 9353.666676715 and the four small sizes to their truths (PF5564); the round 9377.645483 through the PF5313 into-wall route (owed PinRetry, sampled), the same rule as scx-blend `rim_blend_by_a_wall::a_rim_round_under_a_wall_is_cut_off_by_the_wall`.
- Row: PF5590, held until Brett answers D69 question 2; if rounds take the whole ring there, the round's column give-back below the face goes for every wall (one behaviour), not for this case only. Evidence: scx-difftest `fillets_bt_pin.txt` (re-recorded at ca90a33b45), t_fillets truth table (`20515` lines).
- Seen: pin ca90a33b45.

### `two-edge-round-drops-side-edge`

**solidcore, asked to round two edges that meet at a strip's corner with R4, rounds only one of them: the strip's side top edge is left sharp, the volume is the other edge's round alone, and the body checks valid. scx rounds both.**

- Input: row `PF5597` (t2's review 1218zz33 fixture): the block `[0, 40] x [0, 30] x [0, 15]` less the trench `[-1, 41] x [3, 4] x [10, 16]`, so a strip 3 wide in front of the trench; one round of R4 on the strip's side top edge (through (0, 1, 15)) and the top front edge (through (20, 0, 15)), in either order; scx with `EdgeOverflow::RollPast`.
- Truth (closed form): the union of the two single rounds, mitred at the corner (0, 0, 15). The front round, its ball tangent to the front and the top's plane, takes `3 r - (F(r) - F(r - 3))` of the strip's section along 40, `F(u) = u/2 sqrt(r^2 - u^2) + r^2/2 asin(u / r)`: 135.662524; the side round `(1 - pi/4) r^2` along 3: 10.300888; both take, at height `h` above `z = 11`, `x < w`, `y < min(w, 3)`, `w = r - sqrt(r^2 - h^2)`, integrated over `h` in [0, r]: 5.988537. Removed 139.974875. The point (0.5, 2.5, 14) is outside the side round (4.61 from its axis) and inside the front round's kept material: it must be air.
- solidcore (pin 6ead6f50ca, `blend(.., Blend::Round, .., Corners::Filled)` in a pin probe): removes 135.662523995 in both orders, area 4809.034779, `check(All)` valid; (0.5, 2.5, 14) classified Inside; the sections at z = 14 and y = 2.5 near x = 0 are square, no trace of the side round. Alone, the side edge's round removes 10.300888157 (right) and the front edge's 120.420525540 (the ball through the strip's rim, scx's `KeepEdges` figure); asked together, the front round is the rolled-past one (135.662524) and the side round is gone. With `RollPast` asked explicitly (pin 6ead6f50ca) the front alone removes 135.662523995 (120.420525540 by default) and both two-edge calls still remove 135.662523995. The pin reports the drop: `Blended::dropped` is `[true, false]` with the side edge asked first and `[false, true]` with the front edge first, so it is the overflow drop of `overflowed-round-drops-an-asked-edge`, here on an edge whose round fits on its own. The sharp edge left is the new boundary where the surviving front round meets the side plane `x = 0`.
- scx: 139.974875034 in both orders, Full clean (within 1e-9 of the closed form).
- Row: none (scx right). Evidence: scx-blend `tests/hollow_roof.rs` `two_rounds_of_one_ask_read_each_step_on_its_own_input`; coord picture `PF5597/plate-two-edge-r4.png`.
- Seen: pin 6ead6f50ca.

### `fit-corner-zero-station-bracket`

**The pin's corner fit (`fit_size.rs` `corner_leaves_face`, and `bands_meet_past_an_end` alike) brackets a change of sign between stations with `d0 == 0.0 || d0.signum() != d1.signum()`, then bisects by `signum`: where the two balls are one exactly at a station and the next station has the zero's sign bit (`-` to `+0.0` to `+`, or `+` to `-0.0` to `-`), the interval starting at the zero is bracketed too and its bisection runs to the far station, where the two balls are not one, and that station's mean radius is kept when it is the least.** The same shape as scx's own `led_arc` (PF5563) and `insert::crossing` (PF5608).
- Input: the radii's difference `d(s) = s - 1/2` along the boundary edge (`0.0` at station 16 of 32), the mean `1 - s`; a difference `0.0` at the edge's start (`d(s) = s`) the same way.
- Truth: the one meeting at `s = 1/2`, mean `0.5` (at the start: `s = 0`, mean `1`).
- Pin (ca90a33b45, by its source, lines 1163-1185: the bisection and keep are scx's pre-PF5608 `corner_leaves_face` step for step; a whole body whose difference is exactly `0.0` at a station was not built): mean `0.46875` at `s = 17/32` (at the start: `0.96875` at `1/32`, the true meeting lost).
- scx (PF5608): a station where the difference is zero is the meeting, a bracket of no width; others bracket by their signs alone. `0.5` at `1/2` (`1` at `0`).
- Evidence: scx-blend `fit::tests::two_balls_one_at_a_station_meet_there` (failed before the fix with the pin's figure, passes after).
- Seen: pin ca90a33b45.

### `fit-corner-interrupted-bisection`

**The pin's corner fit (`fit_size.rs` `corner_leaves_face`) bisects a change of sign of the two balls' radii difference between stations and keeps the last midpoint it read as the meeting; where a midpoint does not read (no ball through that boundary point), the bisection stops and the previous midpoint's mean is kept, though the two balls are not one there.** A station that does not read brackets nothing; a midpoint that does not read broke the bracket all the same, but its last reading was kept.
- Input: the radii's difference `d(s) = s - 0.51` along the boundary edge, the mean `1 - s`, reading everywhere but `s = 0.5078125` (t2's synthetic, review 1218zz83).
- Truth: the bracket `[1/2, 17/32]` is broken by a point that does not read, so it holds no decided meeting (as a station that does not read brackets nothing); no meeting on the edge.
- Pin (ca90a33b45, by its source, lines 1167-1186: `let Some(..) = gap(..)? else { break; }` after `rho = Some(mean)` was set by the previous midpoint; scx's pre-PF5614 `least_meeting` step for step): mean `0.484375` at `s = 0.515625`, where the difference is `0.005625`.
- scx (PF5614): a bisection meeting a point that does not read drops its bracket; `None`, and a clean bracket elsewhere on the edge stays the meeting.
- Evidence: scx-blend `fit::tests::a_bisection_meeting_a_point_that_does_not_read_is_no_meeting`.
- Seen: pin ca90a33b45.

### `cove-ring-shrunk-off-its-plane-refused`

**The pin refuses to move a ring (torus) face whose tube touches a flat neighbour along its crest or trough circle (`offset_executive/reach.rs` `plane_touches_torus`, #32501: "which side the faces keep is not proved"), also where the move takes the tube off the plane and the result is plain: the plane's old circle and the tube's new crest joined by a band of the cylinder through them.**
- Input: a block 35 x 38 x 14 less a hole r 4.5 from z = 2 up at (-2, 7), less a ring (R 4.5, r 1) about the hole's axis at z = 13: a cove at the hole's mouth, the tube's top circle the hole's rim on the top face. Offset Face on the ring's face by +0.3 (away from the material: the tube shrinks to r 0.7).
- Truth: the tube's crest drops to z = 13.7 and the hole's wall returns from there to the top; the body is the drilled block less the half of the tube r 0.7 outside the hole, `35·38·14 - π 4.5² 12 - (π² 4.5 · 0.7² + 4/3 π 0.7³)` = 17833.394 (Pappus).
- Pin (ca90a33b45, its test `a_ring_that_touches_a_flat_face_stays_refused_when_it_moves`): refused, `OffsetRefusal::ReachUncertified`, the body as it was.
- scx (PF4581): builds it at that volume, a solid, the band a second face on the hole's cylinder (the ring step's wall, `scx_local::replace::step`). Grown by 0.5 instead, the tube crosses the top on both sides of the circle and scx refuses (`TopologyChanges`), as the pin.
- Evidence: scx-offset `offset_ring_reach::a_ring_that_touches_a_flat_face_shrunk_off_it_opens_the_hole_wall_between`.

### `joint-lines-far-anchor-rounding`

**The pin's midsurface `joint_lines` (`surface/mid_joint.rs` `piece` and the stretch coalescing in `joint_lines`) reads every cut as a distance from the meeting's line point and decides by rounding-sensitive arithmetic on those distances: a stretch is covered when the midpoint `(lo + hi) / 2` lies strictly inside an edge, and a stretch continues the last one when `p.lo <= last.hi + zone`. Far from the line point, where one float spacing exceeds the zone, a short corner between two representable cuts is lost (the midpoint rounds onto a cut) and two corners across a real gap become one (adding the zone rounds onto the next cut).**
- Input (t2's review 1218zzBD): the x axis anchored at x = -2^36 (as `planes_meeting` returns it for the plane y = 0 given at (-2^36, 0, 0) and the floor z = 0), d = 2^-16 mm (one spacing at 2^36, past the 1e-5 zone). (a) A floor sheet x in [0, d], y in [0, 1] on z = 0 and a rib x in [0, d], z in [0, 1] on y = 0, one meeting. (b) Unit squares the same way, the line anchored at -2^52. (c) A floor x in [0, 3], y in [0, 1] and ribs on y = 0, z in [0, 1], x in [0, 1] and [1 + d, 3], all three in one meeting.
- Truth: (a) one Corner [0, 1] from (0, 0, 0) to (d, 0, 0); (b) one Corner from (0, 0, 0) to (1, 0, 0); (c) two Corners, [0, 1] from 0 to 1 and [0, 2] from 1 + d to 3 (between 1 and 1 + d only the floor is on the line). The same sheets on the line anchored at the origin give exactly these in the pin.
- Pin (ca90a33b45, `solidcore_ops::mid_joint::joint_lines` in a pin probe; the same expressions at `surface/mid_joint.rs:1165,1421` in 6ead6f50ca): (a) no joint line; (b) no joint line; (c) one Corner [0, 1, 2] from 0 to 3.
- scx (PF4932, review fixes): every distance along a line (cuts, their differences, the ends) is held exactly from the first meeting's point and the ends rounded once, so no origin loses a short joint whatever the meetings' order (t2 1218zzBL: corners 0..2^-16 and 2^40-1..2^40 on one line, both kept in either order and as one meeting); after snapping, an edge or stretch inside a sheet covers `[lo, hi]` when `min <= lo && hi <= max`; a stretch continues the last only when it starts on the cut the last ended on. (a), (b), (c) as the truth, and the same with the sheets far along a line from their middle (2^36 along).
- Row: none (scx right). Evidence: scx-bodyq `tests/mid_joint.rs` `a_short_corner_on_a_line_anchored_far_away_is_kept`, `two_ribs_a_spacing_apart_on_a_line_anchored_far_away_are_two_corners`, `far_along_a_line_from_its_sheets_middle_a_short_corner_and_a_gap_are_kept`.
- Seen: pin ca90a33b45.
- More inputs (t2's review 1218zzBZ), pin bbb1e5b47b `solidcore_ops::mid_joint::joint_lines` in a pin probe: (d) a floor (0,0,0), (1,1,0), (0,2,0), (-1,1,0) on z = 0 and a wall (0,0,0), (0,0,1), (1,1,1), (1,1,0) with normal (1,-1,0), one meeting on the line along (1,1,0) (or its rounded unit) through (a,a,0). Truth: one Corner from (0,0,0) to (1,1,0) for every a. Pin: at a = 0 the far end is (0.9999999999999998, 0.9999999999999998, 0); at a = 2^40 the ends are (0.000244140625, 0.000244140625, 0) and (1.000244140625, 1.000244140625, 0) (the end rebuilt from a far point along a rounded direction). (e) A rib on y = 0, x in [0, 2^-16], z in [0, 1], on a floor z = 0 with corners (-B,-B), (2B,2B), (3B,2B), (3B,-B), B = 2^40, either corner order, one meeting on the x axis. Truth: one Tee from (0,0,0) to (2^-16,0,0). Pin: right through (0,0,0); no joint line through (B,0,0) (the crossing at 0 rounded from a far point). scx (PF4932 third review fix): ends rebuilt on the line's own vector as given, `(o D.D + D T) / D.D`, and crossings kept as exact fractions until the end: (d) and (e) as the truth for both anchors (`moving_a_line_point_along_the_line_moves_no_end`, `a_floor_crossing_the_line_far_from_its_corners_keeps_a_short_tee_either_way_round`). Seen: pin bbb1e5b47b.
- More inputs (t2's review 1218zzCI), pin bbb1e5b47b `solidcore_ops::mid_joint::joint_lines` in a pin probe (the same doubles tests as scx had: the unit normal at `surface/mid_joint.rs:977`, the reach rebuilt from the unit direction at :1343-1351): (f) the floor of (d) and a wall (0,0,0), (0,1/2,1/2), (1,3/2,1/2), (1,1,0) in the plane through (0,1/2,1/2) with normal (1,-1,1), one meeting on the line along (h,h,0), h = 1/sqrt 2 rounded, through (a,a,0). Truth: the line lies in both planes exactly; one Corner from (0,0,0) to (1,1,0). Pin: a = 0 the Corner (far end 0.9999999999999998); a = 2^40 no joint line. (g) Walls [O, R, (B,B,B+1), (0,0,1)] normal (1,-1,0) and [O, (-4,1,0), (B-4,B+1,B), R] normal (1,4,-5), R = (B,B,B), both plane points O, the line through O along (c,c,c), c = 1/sqrt 3 rounded. Truth: both normals annihilate the direction exactly; one Corner O to R. Pin: refused, "a sheet's outline crosses the line an odd number of times". (h) A floor O, (3,4,0), (-1,7,0), (-4,3,0) on z = 0 and two wall sheets O, (0,0,s), (3,4,s), (3,4,0), s = +1 and -1, in the plane through (3B,4B,0) with normal (4,-3,0); every meeting on the line along (3,4,0), through (3B,4B,0) or O. Truth: one Tee O to (3,4,0) for [0,1,2] and for [0,1] + [0,2] either order; one Corner for [0,1] once or twice. Pin: no joint line for any of them, either anchor. scx (PF4932 fourth review fix): plane admission and the meeting-on-line test exact from the vectors as given: all as the truth (`a_line_far_from_the_origin_lies_in_a_diagonal_wall_exactly`, `a_line_square_to_both_normals_exactly_lies_in_both_planes_over_a_long_reach`, `one_meeting_split_in_two_or_repeated_reads_the_same_joint`). Seen: pin bbb1e5b47b.
- More inputs (t2's review 1218zzCS), pin bbb1e5b47b `solidcore_ops::mid_joint::joint_lines` in a pin probe (wall grouping in `piece`: the plane point's distance along the first sheet's rounded unit normal, in doubles): (i) O the origin, R = (1, 1, 0), S = (0, 1/2, 1/2), N = (1, -1, 1); floor O, R, (0, 2, 0), (-1, 1, 0) through O with normal +z, and a diagonal wall in two halves O, S, R + S, R (plane point S) and O, -S, R - S, R (plane point (a, a, 0)), both normal N; line through O along (1, 1, 0). Truth: the halves are exactly coplanar for any a ((a, a - 1/2, -1/2) . N = 0), one wall through the line: [0, 1, 2] one Tee O-R, [1, 2] no joint line. Pin: a = 0 Tee [0, 1, 2] and none (far end 0.9999999999999998); a = 2^40 Star [0, 1, 2] and Corner [1, 2] (the halves read as two walls). scx (area-mid-joints-6, `WallOn::holds` exact from the normals as given): Tee and none at both a and at reaches 20 and 2^41. Evidence: scx-bodyq `tests/mid_joint.rs` `two_exactly_coplanar_halves_of_a_wall_one_placed_far_away_are_one_wall`; picture coord/pictures/PF4932/t2-zzCS-halves.png.
- More inputs (t2's review 1218zzDG), pin bbb1e5b47b `solidcore_ops::mid_joint::joint_lines` in a pin probe (the sheet's turn and an on-line edge's length in doubles): (j) B = 2^40, h = 1.5B, u = 2^-13, O the origin, R = (h, h, 0), A = (h/2 + 2u, h/2 + 3u, 0); sheet 0 the triangle O, R, A (normal +z, through O) read in the orders O,R,A / R,A,O / A,O,R; sheet 1 O, R, R + z, z with normal (1, -1, 0); one meeting on the line through O along (1, 1, 0). Truth: twice the area is hu = 201326592, the altitude u/sqrt 2 is over eight 1e-5 zones; one Corner [0, 1] from O to R in every order. Pin: O,R,A and R,A,O no joint; A,O,R a Corner whose far end is (1649267441663.9998, ...) rather than h. (k) zone z, R = (z, zd, 0), floor O, R, R + Y, Y with Y = (-4dz, 4z, 0) (normal +z) and wall O, R, R + Z, Z with Z = (0, 0, 4z) (normal (d, -1, 0)), meeting along R. Truth: the edge's squared length z^2 (1 + d^2) is strictly above z^2 for d > 0, a Corner O-R; at d = 0 exactly the zone, none. Pin at z = 1e-5: d = 0 none, d = 2^-20 the Corner, d = 2^-28 none (the length rounds to the zone). scx (PF4932 mid-joints-7): the turn D = sum N.((Pi-P0) x (Pi+1-P0)) exactly with N as given, no sense when D^2 <= z^4 (N.N); an edge counts when its exact squared length is strictly above z^2: (j) a Corner O-R with ends exactly O and R in all three orders, A on O-R none; (k) at zone 1 none, Corner, Corner. Evidence: `a_long_thin_sheet_turns_the_same_way_from_whichever_corner_it_is_read`, `an_edge_on_the_line_strictly_longer_than_the_zone_is_a_joint`.

### `step-si-prefix-unknown-enum-is-one`

**Carried by the port (PF4945, t2 review 1218zzBT): an `SI_UNIT` whose prefix is an enumeration that names no SI prefix is read as unprefixed, factor 1, in both readers; the unit's size is then wrong by whatever the writer meant, for geometry lengths and for physical quantities (a material's density) alike.**
- Input: `#1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLY.,.METRE.) );` as a context's length unit (or as the mass or length unit of a density's `DERIVED_UNIT`).
- Truth: `.MILLY.` is not a value of ISO 10303-41 `si_prefix`; the file is invalid there and the unit's size is unknown. Only `$` (no prefix) is factor 1.
- solidcore (bbb1e5b47b, `solidcore-record` `step/units.rs::si_prefix` and `solidcore-step` `units.rs::si_prefix`): factor 1 ("`$` or an unknown prefix: 1"): the unit is read as a metre (and a density in it as if unprefixed).
- scx: the same, `scx-p21` `units.rs::si_prefix`, ported as written. Suggested follow-up (tier X unless a case needs it): an unrecognised prefix is a unit of unknown size: refused for geometry as an unknown length unit is, and a density in it not read (as `a_density_per_a_length_of_unknown_size_is_not_read`).
- Evidence: the two pin functions and scx's, side by side; no file in the corpora is known to carry such a prefix.
- Seen: pin bbb1e5b47b.

### `curve-cusp-split-at-sampled-least`

**The curve-cusp heal splits a test 14 failure at the sampled least radius, not where the failing run starts; on a sharp end that cut leaves an end piece shorter than the resolution, the split is refused and the curve stays unhealed, though a split exists that every check passes.**
- Input: a one-face sheet in `z = 0` at accuracy `1e-6`, its first edge the cubic Bezier `(0,0,0) (5,0,0) (10,0,0) (10,0.01,0)` on `[0, 1]`, closed by lines through `(0,5,0)` (scx-repair `tests/cusps.rs::sharp_end_sheet`). Its radius falls from `1e-3` (the test's tolerance) at `t = 0.99694` to `3e-5` at the end.
- Truth: cut at `t = 0.49847` and `t = 0.99694`, every piece passes every shape test, no gap opens, no accuracy grows (the pieces are the curve's own, exact): a heal exists.
- solidcore (bbb1e5b47b, `solidcore-kernel` `heal/curve_cusps.rs::try_split_3d_cusp_edge`, `solidcore-ops` `heal::heal_curve_cusps`): the check reads Test #14 at the least radius (offset `3.0e-5`, tolerance `1.0e-3`, the end), the split there is refused and the heal is not kept (`report.kept = false`): the body as it came, Tests #14 and #13 failing (probe 12-19). The foldback hook at accuracy `1e-9` (`foldback_at_import_accuracy`) is refused the same way (split at the sampled least `t = -0.0020881`, its long half then failing inside).
- scx (PF5700): the heal takes its cuts from the certified test 14 reading in both modes (`scx_check::radius_failures`, each run's first failing place, plus each inner run end the turn reaches, `scx_check::radius_run_ends`): both sheets are split, every piece certified, the same pieces under Prove and Sample.
- Evidence: scx-repair `cusps::a_sharp_end_is_split_off`, `cusps::a_foldback_hook_past_import_accuracy_splits` (both run in both modes).
- Seen: pin bbb1e5b47b.

### `regions-apart-unproved-margin`

**`regions_apart` can say two regions are apart when they overlap or come within the gap: its margin (a quarter of the gap for each polyline) leaves out how far a polyline's stored ends lie from their curves, and its segment distance rebuilds the projected point in floats, losing coordinates far smaller than the segment.**
- Input (t2 review 1218zzDF, resolution 1e-6, gap 1e-9): (1) the ellipse `x^2 + 4 y^2 = 1` as two halves joined at `(1, 0)` and `(-1 + 4e-7, 0)` against the unit square `[-2 + 1e-7, -1 + 1e-7] x [-0.5, 0.5]`. (2) Gap `2^-33`: the triangle `(-h,-h) (h,-h) (h,h)`, `h = 2^22`, against the unit square whose lower right corner is `(2^-32, 2^-32 + 2^-34)`.
- Truth: (1) `(-1 + 8e-8, 1e-4)` lies inside both, so they overlap. (2) The corner is `2^-34 / sqrt 2` from the diagonal, less than the gap.
- solidcore (22d4cd3e4c, `cad-geom` `profile.rs::regions_apart` and `segment_distance`): apart in both cases. This is known from the code: scx's 6710e930c6 port of these functions, line for line, answered `true` in both cases (t2's probes); the pin itself was not run.
- scx (PF5068 slice 2): not apart in both cases, in both orders.
  - The stray is an outward bound covering the chords' bulge, the rounding of the points, and the ends off their carriers (`Segment::traced`).
  - Segment pairs are decided by exact crossings and interval lower bounds on distance; an unresolved pair counts as meeting.
  - Every separation is rounded outward.
- Evidence: scx-planar `clearance::an_end_off_its_ellipse_counts_in_the_stray`, `clearance::a_corner_nearer_a_long_edge_than_the_gap_is_not_apart`, `clearance::an_arc_with_ends_at_unequal_radii_counts_both`.
- Seen: SolidCraft 22d4cd3e4c (vendored solidcore `cad-geom`).

### `offset-bound-rounded-patch`

**The wall proof route proves its offset against converted, restricted and knot-refined copies of the two faces, and its bound leaves out the rounding those copies carry: a wall certified within `1e-7` whose faces are `2^-16` too far apart (review 1218zzDH, its second point).**
- Input: two degree (1, 1) extrusions along `y = v`, clamped unit knots: the lower, read first, `xz` controls `(0.46875, 0)`, `(1.4687805185099023, 0)` over `u` in `[0, 1]`, outward -1; the upper `(-2^40, 2)`, `(2^40 + 67110913, 2)` over `u` in `[s, t]`, `s = 1/2 - 2^-16`, `t = s + 2^-41`, outward +1; depth 2, budgets `1e-5`, `1e-7`, `1e-4`.
- Truth: the upper patch's left edge is at `x = 0.46875 - 2^-16` exactly (`67110913 = 2^26 + 2^11 + 1`), `2^-16` = 0.0000153 left of the lower moved 2 up, which starts at 0.46875: no bound under `2^-16` is true.
- Pin (bbb1e5b47b, `solidcore-kernel` `surface/offset_wall.rs::offset_bound` through `patch`, `aligned`, `with_knots_of`): `Certified { thickness: 2, bound: 1.18e-14 }` lower first and `6.66e-15` upper first, at every budget: the restricted copy of the upper net rounds that control to 0.46875 (its coordinates are near `2^40`, ulp `2^-12`).
- scx (PF5726): the proof reads each surface over its box as it is (`coincide::within_tolerance_over`, cells cut by `patch_on` at exact ends, rounding bounded; breaks in place of inserted knots), the target's form error added rounding up and the sum checked against the budget: Unproved at `1e-5` and `1e-7`; at `1e-4` Unproved or a bound at least `2^-16`.
- Evidence: scx-bodyq `wall_read::a_target_read_over_part_of_its_net_spends_nothing_unbounded`, scx-nurbs-surface `coincide::proximity::tests::a_box_read_is_the_surfaces_own_patch_its_rounding_counted`; the pin's answers from a probe of `offset_relation` on the pair.

### `sphere-seam-near-box-corner-round-refused`

**solidcore refuses to round the junction of a box standing out of a sphere wherever the sphere's seam meets the junction at one of the box's corners (`NotSolidBecause(PointersInvalid)`) or on a face near a corner (`NoRoom`); the same solid turned so the seam meets the middle of a face, or misses the junction, it builds. The solid does not depend on where the seam lies. scx builds all of them at one volume.**
- Input: row `PF5718` (case-lab `sphere_box_fillet`): a sphere of radius 10 about the origin (poles on z, seam the meridian through +x) united with a `w` by `d` box from 1 below the junction's lowest point to 3 above the sphere's top, turned about z so the seam runs through its corner `(w/2, d/2)` (`corner`) or crosses its +x face 90% of the way to a corner (`face_near_corner`); the junction loop rounded (`blend(.., Blend::Round, .., Corners::Filled)` in a pin probe).
- Truth: the volume of the same box square to x, which the pin and scx build alike: 4268.3279692979 for 6 x 4 with a round of 1, 4242.1762111694 for 2 x 8 with 0.5 (the seam is a parametrisation only); the closed form of the rounds as tori mitred at the box's corners gives the same to 3e-10 (`sphere_box_seam_corner.rs` `mitred_truth`, row `PF5740`).
- solidcore (pin bbb1e5b47b): 6 x 4, round 1: `corner` `NotSolidBecause(PointersInvalid)`, `face_near_corner` `NoRoom`. Over the case's grid and wide sweeps (112 points): `corner` refused at 12 points (10 `PointersInvalid`, 2 x 2 boxes `NotSolidBecause(Invalid)`), `face_near_corner` at 11 (`NoRoom`), at every one of which `face_mid` builds.
- scx: every one of them built, Full clean, within 2e-12 of the `face_mid` volume at the same size, in both modes.
- Where the Turn's mitre lies on the seam (2 x 8, round 0.5, the seam on the 8-long face `a` of the way from its middle to the corner, the mitre at `a = 0.75`, either turn; t2 review 1218zzDZ): the pin `NoRoom` at every `a` from 0.74999 to 0.91 (builds 13/36/25 at the truth at 0.6); scx builds 11/29/19 at the truth for `a` within 5e-6 of 0.75 (the mitre within the zone of the seam), 11/30/20 elsewhere, both modes, and refuses (`Trim`) at 7e-6 and 1e-5 past it (built again at 1e-4), the seam crossing the next round's rail within the reach of the mitre but beyond the zone.
- Row: PF5718 (scx's own refusal there, `blend_trim`, fixed). Evidence: scx-blend `tests/sphere_box_seam_corner.rs`; coord sweeps note `seam-corner-1.md`.
- Seen: pin bbb1e5b47b.

### `sphere-seam-at-box-corner-round-volume`

**Where it builds the round of a box standing out of a sphere with the sphere's seam through one of the box's corners, solidcore's volume is off the truth by 7e-4 to 1.2e-3 (the round's own volume is about 0.5), and the body checks valid.**
- Input: as `sphere-seam-near-box-corner-round-refused`, `corner`; e.g. a 4 x 4 box, round 0.5.
- Truth: 4239.4612837793: the closed form of the rounds as tori mitred at the box's corners, which both kernels build at every corner off the seam (`sphere_box_seam_corner.rs` `mitred_truth`, row `PF5740`), and the volume of the same box square to x, pin and scx alike.
- solidcore (pin bbb1e5b47b): 4239.4624324833 (+1.149e-3), 13 faces, 29 edges, 18 vertices, `check(All)` valid; with all upstream fixes on (the case lab's pin runner) 4239.461956 (+6.7e-4), 13/29/18, valid. On the sweeps, every `corner` point it builds (8, rounds of 0.5) is off: -7.35e-4 (2 x 8, 8 x 2), -9.15e-4 (14 x 2), +8.61e-4 (8 x 8).
- scx: 4239.461283779326, 10 faces, 22 edges, 13 vertices (the box's top and sides, the sphere, four tori mitred at the corners, the seam ending at the mitre), Full clean; within 1.1e-10 of the truth at every sweep point.
- Row: none (scx right). Evidence: scx-blend `tests/sphere_box_seam_corner.rs` `a_sphere_seam_through_a_square_box_corner_meets_the_mitre`; coord picture `PF5718/corner-4x4.png`.
- Seen: pin bbb1e5b47b.

### `coil-groove-rim-chamfer-tapered-setback`

**A constant chamfer on both rims of a narrowing groove (a coil groove cut into a sphere) is built with its setback running linearly along each whole rim, from 0.05 at one groove tip to 0.32 at the other, so it removes about half the asked material; larger sizes are refused.**
- Input (row PF5768, SolidCraft user case 32): the sphere of radius 10 at the origin less a triangle-section coil (axis z, base `(0, 0, -16)`, diameter 20, pitch 8, 4 turns, triangle side 3 on the radius 10, its apex at radius `10 - 1.5 sqrt 3 = 7.401924` toward the axis); volume 3985.3595, both kernels. Both groove rims (each a flank's crossing with the sphere, 98.27 long, from one groove tip to the other) chamfered by an equal distance `d` in one blend.
- Truth: the asked chamfer takes `d` along each face from the edge everywhere (D50 b, D59), so it removes the integral of `d^2 sin(alpha) / 2` over both rims, `alpha` the material angle (78 to 160 degrees along the rims): 7.5126 at `d = 0.3` and 0.2087 at `d = 0.05` (the tips' closures are of order `d^3`, inside 0.1). Volume 3977.85 +- 0.1 at `d = 0.3`.
- solidcore (SolidCraft bbb1e5b47b): 3981.519587 at `d = 0.3`, a removal of 3.840; the sphere-side setback read from its mesh runs 0.050, 0.058, ..., 0.321 along one rim and back along the other, not 0.3. 3985.254185 at `d = 0.05` (removal 0.105, again about half). `d = 0.5` and `d = 1` are refused. One rim alone gives 3983.4399 (removal 1.92), the same taper.
- scx (PF5768): refuses `blend_corner_solve` at the groove's tip `(3.98553, -6.23731, 6.72395)`, "two rail ends are 7.0321 mm apart", after 24 to 37 s.
- Evidence: the drop's derivation (`geom32.py`, `alpha_check.py`, the mesh setback read), row PF5768.
- Seen: SolidCraft bbb1e5b47b (pin bbb1e5b47b).
- One rim alone (row PF5802, SolidCraft g1066's body `coil_groove_sphere_g1066.step`, every upstream fix on, pin a04dce878a): 3982.559323 at `d = 0.3` (removal 2.8002, either rim; truth under D59 `41.737 d^2` per rim, 3.756), and `d = 0.05` refused `NotSolidBecause(Invalid)` (truth 0.10434). scx builds both, Full clean, with its one-station law for an open chain (row PF1992, carried): 5.2395 and 0.14260, `56.817 d^2` plus `d^3` terms.

### `chamfer-cuts-under-a-wall-foot-by-default`

**Rule difference (D69 default, row PF5612), not a bug: solidcore has no wall-foot setting; its rounds stop on a wall standing on the face they roll on (its `blend_into_walls`) and its chamfers cut under the wall's foot (its cliff overflow, never judged into the material). scx has one setting for both (Brett D69, 12-18): stop at the wall (the default, new and reopened designs) or cut under it.**

- Input: the WR-631 stepped bar's chamfer at (10, 5), d 3.5 / 4 / 5; the PF1559 block's chamfer of 8 beside a 4 x 4 x 5 boss astride its contact line; the rig's `every-chamfer-pocket-rim-5-5-past-the-floor`; the `box_tangent_circle` rim chamfer of 3 by a wall (`rim-blend-under-a-wall-off-the-rim-refused`); the #4055 bar's floor chamfer of 3 running 1 past the foot of the pin joined under it.
- scx default (stop): bar 1580 / 1550 / 1490; boss 22808 (12 faces); rim takes 158.361129034; joined bar (pin #29384's tube, d 1 / 1.2) built 323.822259653 / 318.595604049, the bar kept on its column (the pin refuses). #4055 35583.962403712, the bar kept above the pin's foot (the pin cuts under, the case's 35581.857894892). The pocket rim chamfered all round stops on its floor carried on under the sides, 19278.333333333 (cut under 19265.666666667, the pin's). The key chamfer ending on a cone, stopped on the cone carried on (#10 / #13 25490.949376675 / 25512.549152695, the tips under the cone kept; cut under 25490.948928714 / 25512.548928714; the pin refuses both). A radius law round on the stepped bar's edge, 3.5 to 4.5 along it: stop 1631.9751 (the lens under the riser kept), cut under 1630.9697 (`1700 - (1 - pi/4) int r^2 dz`); the pin's `fillet_variable` refuses it (TooLarge, both overflow settings; 2.5 to 2.9, short of the riser, it builds 1668.658). Cut under (`WallFoot::CutUnder`): bar 1577.5 / 1540 / 1450, boss 22800 (13 faces), pocket 19265.666666667 (ruling d7), rim 54 pi = 169.646003; these are the pin's answers where the pin builds (it refuses the rim and stops the 20515 bore chamfer at the pocket's sides, 9354.766111138, as scx's default does).
- Rounds cut under (`WallFoot::CutUnder`, beyond the pin): the boss astride the round of 8 23530.619298297, the rim round past its annulus 2188.222927051 / 2144.021105411 (d 3.5 / 4), the rim round of 3 by a wall takes 68.809249795.
- Row: PF5612 (S). Evidence: scx-blend `tests/wall_foot_setting.rs`, `boss_chamfer_position.rs`, `rim_blend_by_a_wall.rs`, `wall_foot.rs`; scx-difftest `t_fillets` TRUTHS (20515 bore chamfers, 4055 #3) and DIFFERS (4055 #3).

### `open-shell-cavity-faces-as-splines`

**Representation difference (row PF5784, X, beyond the pin), not a wrong solid: where solidcore shells a solid open (some faces removed), it writes every offset face of the cavity as a rational spline, analytic ones included: a cone's offset about its own axis, which is a cone, comes back free-form. The same part shelled closed keeps its cones, spheres and tori. scx keeps each analytic offset its kind in both, the same solid.**
- Input (Brett's case_27 note "should be cone?", plain values): the ring torus about z (major 10, minor 9) united with the ball of radius 10 at its centre; the bottom valley rounded 2, the top valley `(5.95, 8.037257)` chamfered 1 (a cone of half-angle -1.482765 rad through `(5.117530, 8.591326)` and `(6.866649, 8.436949)` in the meridian); the half `x <= 0` shelled 2 inward, open at the section face.
- Truth: the cavity's wall under the chamfer is the chamfer's cone offset 2 into the material: the cone of the same half-angle through `(rho 4.459709, z 6.641611)` and `(7.169947, 6.402406)`. Volume: the revolved 2D erosion of the meridian section, `3037.338491` (closed shell `6074.676982`).
- solidcore (pin a04dce878a, every upstream fix on): open half 3037.338491023, Full valid; the cavity's ball (8), tube (7), round and the chamfer's wall are all `RationalSpline`, the wall a degree (2, 1) net with weights 0.99997 whose ends lie at the two points above. Closed: 6074.676982046, the wall a `Cone` (radius 7.169947 at z 6.402406, half-angle -1.482765).
- scx (main 2d64f2fcbe): open half 3037.338491023, 11 faces, closed 6074.676982046, 10 faces, both Full clean; the wall is a `Cone` in both, through the two points to 1e-9, the half-angle kept to 1e-12, no NURBS face. No scx change was needed: `scx-offset` `surface.rs::cone` offsets a cone in closed form.
- Why scx's is the one to keep: a user who chamfers a turned part and shells it expects the inner chamfer wall to be a cone (it is, exactly); an analytic face keeps exact measurement, cheaper evaluation and exact STEP export, and the spline adds nothing (the solids agree to 1e-9).
- Evidence: scx-offset `torus_shell::a_chamfered_valley_shelled_keeps_its_wall_a_cone`, `cone_offset_wall::a_frustum_shelled_keeps_its_wall_a_cone`; pin probe `solidcore_ops::shell` on the same plain values.
- Seen: pin a04dce878a.

### `local-events-closure-past-the-doubles`

**Weaker answer, not a wrong one (row PF5831): solidcore's `local_events` proves that a face's edges vanish together by exact products of their lengths' coefficients; where a product leaves the doubles' range it cannot prove it and names the face's closure `Ambiguous` (counted as an event). scx's expansions have unbounded exponents, so the same proof goes through.**
- Input: the 10 x 10 x 15 box, its top moved by (0, 0, -1e308).
- Truth: the four vertical edges reach zero length together at t = 15 / 1e308 = 1.5e-307 (each is 15 - 1e308 t), so each side closes to an edge there, exactly.
- solidcore (pin 6b3886e7c2, its own test `local_events_refuses_hostile_motion`): the four edge events `Exact`, the four sides' `FaceToEdge` events `Ambiguous`, all enclosing 1.5e-307.
- scx (PF5831): the same eight events, all `Exact`.
- Evidence: scx-local `tests/local_events.rs::local_events_refuses_hostile_motion`.
- Seen: pin 6b3886e7c2.

### `rounded-pocket-draft-refused`

**solidcore refuses to draft the eight walls of a rounded pocket (two concave cylinder walls and two straight walls, the four corners rounded) in every frame, the origin included: "the offset is refused at face 0". scx drafts it exactly, near and far, the part placed after construction or built in place.**
- Input (#97's pocket, rows PRV154 and PF5841): a 70 x 140 x 20 block cut 10 deep by the pocket between the circles r 30 about (0, 0) and r 16 about (0, -80) and the lines x = +-12, its four upright corners rounded r 2 (four fillets on the sharp pocket, or the eight-segment rounded profile cut at once); all eight walls drafted 2 degrees (also -3 and 5) about the pocket's floor (neutral plane z 10), pull +z. Placed: at the origin; turned 0.7 rad about (1, 2, 3) and moved D(1, 1, 1) for D up to 10000; moved D(1, -1, 1) and D(1, 1, 1) for D 1000 and 10000; each frame either after construction or with the block, cut and rounds built in it.
- Truth: `70 * 140 * 20 - 10 A - 50 p t - 1000 pi t^2 / 3`, with `t = tan(angle)`, `A` the pocket area by Green's theorem over its outline and `p` its perimeter (each wall advances `h t` at height `h` and the signed turns sum to one turn): 187140.6438375 at 2 degrees.
- solidcore (pin a04dce878a, every upstream fix on): refused in all 72 frames and constructions probed (fil and prof, after and in, 2 / -3 / 5 degrees, obl 0 / 100 / 1000 / 10000, diag 1000 / 10000): "SMLib draft: operation: the offset is refused at face 0: how far its neighbours extend to meet ...". The same as row PF5773's round8.
- scx: 187140.6438375 at 2 degrees, 15 faces, Full clean (Solid, 0 findings), within 2e-15 of the truth at the origin and 1.1e-14 at 10000. Since PR #154 (cylinder normal roundoff) parts placed far out after construction build; since PF5841 (edge-line direction roundoff) parts built in place in a turned frame at 3000 and 10000 build too: all 132 sweep cases.
- Row: none for the pin's refusal (scx right). Evidence: scx-offset `sc_b24_draft` `the_rounds_of_a_pocket_draft_with_the_planes_and_cylinders` (origin and placed at 1000) and `a_rounded_pocket_built_in_place_far_out_drafts_along_its_rulings` (built in a turned frame at 10000); coord notes `area-pr-land-voki-12-handoff.md`, `area-draft-far-line-1-handoff.md`; coord picture `PF5773/round8-eight-walls-2deg.png` (the same body at the origin).
- Seen: pin a04dce878a.

### `cone-cap-window-read-as-band`

**False bound (row PF5836, round 2), recognition level: solidcore's `round_cone` (#33979) keeps a cone face that is a cap only when the face has one loop winding round the axis; any face of two or more loops is taken for a band. A cap with a window in it (its rim and the window's loop) is read as the cylinder, with the cone's taper between the rim and the window as its deviation, though the cap runs on to the apex.**
- Input (t2's zzGP repro, plain values): a cone of radius 5 at z 0, tan a 1e-4, about z; a face bounded by the full circle at z 0 and a window between z -1 and -2 over angles 0..0.5 (two arcs and two rulings, run against the rim), every edge on the cone.
- Truth: the face is the cap from the rim down to the apex at z -50000 less the window; at the apex the cone is 5 mm from any cylinder of radius 5, so no cylinder is within the accuracy (1e-3 mm) of it.
- solidcore (pin 6b3886e7c2, `topology/swept.rs::round_cone`, source): the winding test runs only `if let [walk] = ext.walks`; with two walks the deviation is the boundary heights' `|h tan a|`, 2e-4 mm, and the face is read as the cylinder of radius 5. scx round 1, a literal port, gave the same (t2: cylinder, deviation 0.0002 mm). Not established as a built solid (a cap to a 1e14-scale apex is not a practical file); the reading itself is wrong.
- scx (PF5836 round 2): each loop's whole turns about the axis are resolved from its edges' Bezier pieces; the rims (winding loops) must pair into bands, opposite ways round, apart along the axis. One rim is odd, a cap: the cone is kept.
- Evidence: scx-step `geom::round_cone::tests::a_cone_face_reads_as_a_cylinder_only_where_its_rims_pair_into_bands`, `assemble::seam::about::tests::a_loops_turns_about_the_axis_are_read_from_its_pieces`.
- Seen: pin 6b3886e7c2.

### `twisted-groove-rim-round-off-its-torus`

**On a twisted part, solidcore's round of a groove's rim stands off its torus by up to 7.2e-3 mm on the faces that end at the notch walls, so the volume is 2.954e-3 high; the same part untwisted is within 4.5e-5. A round between two surfaces of revolution about one axis is a torus whatever the part's twist.**
- Input (row PF5769, SolidCraft user case 33, plain values): the disc of radius 12.5 less the hexagon of circumradius 6 centred (0, 15), swept up z by 20 and twisted 60 degrees; less the groove revolved about z from the hexagon (10, 10), (13, 10 - 3 sqrt 3), (19, 10 - 3 sqrt 3), (22, 10), (19, 10 + 3 sqrt 3), (13, 10 + 3 sqrt 3) in the xz plane; the groove's bottom circle rounded 2 (both arcs), then both rims rounded 3 (four edges, each rim cut by the notch and split at the seam); then the notch wall's rim chain (seven edges) rounded 1.
- Truth: after r 3, 8762.13964620 by an independent section integral of the ideal geometry (the notch turns rigidly with height, so twist does not change the volume; review 1218zzHS); after the chain 8760.90188246 (the chain removes 1.237763745, its envelope integrated along the wall). Each rim round is the torus about z of major radius 9.5 and minor 3, its centre at z = 10 -+ (6 - sqrt 3 / 2).
- solidcore (pin 6b3886e7c2, every upstream fix on, `blend` of the four rim edges; SolidCraft a04dce878a gives the same): 8762.142600 (+2.954e-3), 16 faces. Of the four rim faces, the two whose ends meet one notch wall's foot (lower rim at wall A, upper rim at wall B) stand off the torus by up to 7.17e-3 and 5.99e-3 within about 5 degrees of the wall (outward; integrated 1.461e-3 and 1.446e-3 mm3, the whole gap); the other two are within 3e-9. Untwisted the same calls give 8762.139691 (+4.5e-5; all four rim faces within 3e-4). Sweeping the part through 240 stations in place of 60 changes nothing. After the chain (SolidCraft): 8760.903405 (+1.523e-3), 23 faces; the chain's round removes the lower rim's bulge with the wall's edge, so the upper rim's 1.446e-3 is what is left.
- scx: 8762.139646 after r 3 (the rims are `Torus` faces), 8760.901882 after the chain, Full clean; both match the truth within 1e-8.
- Row: none (scx right). Evidence: scx-blend `tests/notch_wall_rim.rs` `the_twisted_notch_wall_rim_chain_rounds`; coord picture `PF5769/r3-rim-off-torus.png` (each pin rim face's distance from its torus along the rim); pin probe sampling each face's surface over its trims against the torus.
- Seen: pin 6b3886e7c2 and a04dce878a.
