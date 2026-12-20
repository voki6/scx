// Written for solidcorex. Apache-2.0.
//! Shared corners (row `PF1213`, ruled 12-05 (b)): inside a ball round a vertex `V` both
//! faces of a pair use, the faces are proved to meet only near `V` from their geometry
//! there, so a traced branch whose certificate claims more than the allowance is decided
//! there without being traced finer. Outside the ball the branch certificates apply as they
//! are.
//!
//! **The ball** (row `PF1257`: derived, not stated) has radius
//! `r = max(beat / sin t, 4 x)`, `beat = claim + allowed` the claim and allowance the search
//! has to beat (`claim` the pair's largest branch claim), cut to the nearest boundary edge of
//! either face that does not end at `V`; one radius, chosen once per pair:
//! - `t` is the least rim angle ([`RIM_DEGREES`]): a branch leaving `V` at more than `t` from
//!   a face's rim lies outside it by `r sin t` past the ball, more than it claims, and is
//!   settled by its own score;
//! - `x` is how far from `V` the faces may stay within `beat` of each other
//!   ([`meet_reach`]): their height difference over the plane grows at most as
//!   `g x + k x^2 / 2`, `g` the slope between them and `k` a bound on their Hessians'
//!   difference at `V`, so at a tangent contact they stay that close out to
//!   `sqrt(2 beat / k)`. The holes cut about `V` reach a quarter of the ball along their
//!   sides ([`hole`]), so with `4 x` the faces left to ask are apart by about `beat` where
//!   they begin, and the intersector does not meet the slow parting the ball decides.
//!   This term stops half way to the cut, so that every edge from `V` leaves the ball
//!   before it ends on another edge, and at `1 / (4 k_max)`, `k_max` the larger of the two
//!   heights' Hessians at `V`, so that each face stays a graph over the plane across it.
//!   Where a shared edge's tube drops an end run at `V` (row `PF1653`), the ball reaches at
//!   least the run's reach from `V` (`least`, before the cut to the nearest edge): the run is
//!   left to the asks, where the faces touch along the joint, and the hole takes it out.
//!   A ball that would reach the far end of an edge from `V` (the run's reach taking it to
//!   the cap, set by an edge that edge ends on) stops [`FAR_SHARE`] of the way there instead
//!   (row `PF2850`, the tube flare's split corner): holding the edge whole, it reads no
//!   passage and stays open.
//!
//! The ball has an inner disc of radius `inner`, the widest whose bound (below) is within
//! the allowance, `gap` the least distance from
//! `V` of an end of a boundary edge of either face that ends there: a point of both faces in
//! it scores at most its distance from that end (the module doc of `cross`, "Shared
//! corners"), within the allowance. The gap is measured, not the vertex's recorded reach,
//! which is at least the resolution's zone and so takes the whole allowance (#23017).
//!
//! **The plane** is the bisector of the two faces' normals at their feet (the second's taken
//! the way nearer the first's), frame `e1, e2, n` (row `PF1541`, 15513's thickened walls:
//! over the first face's tangent plane a face meeting it square is no graph, and every
//! ball at the box's corners was open). Each face then leans from it by at most half the
//! angle between their normals, `tilt` the lesser of the two heights' gradients at the
//! feet (enclosed there), and a common point within `x` of `V` over the plane rises by at
//! most `tilt x` more than over the tangent plane: the inner disc's bound below carries it.
//! Where the faces are tangent at `V` the bisector is their common tangent plane. Sizing and
//! frame only; [`widest`] still reads the first face's tangent plane. Over the ball each
//! face is a graph over it: [`general::height_hessian_over`] proves the
//! plane a chart of the face over a uv box holding the face's part of the ball
//! ([`general::ball_box`] cut to the face's own uv box, row `PF1502`: a face's points all
//! have parameters in its box, and a patch is not read past its domain; then cut to the
//! least box over the parts of it whose certified image is not proved past the ball, row
//! `PF2380`, [`near_part`]) and encloses the height's Hessian there. Where no chart over that box
//! is proved (row `PF2850`, the G2 corner's fill, whose net folds past the face's trim
//! inside the box), it is proved over a convex polygon of the face's own parameters instead,
//! and the face is then a graph over a convex polygon of the plane holding its part of the
//! ball and every point within twice the allowance of `V` ([`graph_domain`]): the segments
//! the inner disc, the meeting cone and a shared edge's band read between such points lie
//! over it. Directions in the plane are kept as [`BINS`] bins round a
//! turn, every set an outward cover.
//!
//! **Spheres** (row `PF2297`). A sphere's own chart is singular at its poles and stretched
//! near them, so at a vertex at or beside a pole (a round's end ball meeting a cone at the
//! ball's pole) no box about the foot is a chart over the plane, and the ball was open. A
//! sphere is read instead on its own centre and radius turned so the vertex lies on its
//! equator ([`regular_chart`]): the same points, each read at a regular point. The feet,
//! the plane, the Hessians and the tangency are read on it; the sectors and the holes on the
//! face's own edges and chart, which do not need the surface's partials at the vertex.
//!
//! **A face vanishing at the vertex** (row `PF2295`). A blend whose supports are tangent at
//! `V` (an elbow's half round at its tangent points) narrows to `V`: its loop passes `V` in
//! along one contact edge, round its zero-width section (an edge from `V` to `V` that is the
//! face's alone) and out along the other. Its chart is singular there, so the plane and the
//! Hessians cannot be read and no ball is proved; the tube on each contact edge drops a run
//! at `V`. [`widest`] then sizes the run from the blend instead ([`vanishing_reach`]): a
//! constant ball radius `rho` touches each support at its feet, and within
//! `sqrt(2 rho allowed)` of a foot an arc of radius `rho` tangent there stays within the
//! allowance of the tangent plane, so the band is graded to there and the asks left near `V`
//! meet faces that part by about the allowance. Sizing only: nothing is proved from it.
//! The faces' touch at `V` is one reading (row `PF5286`, which replaced row `PF2606`'s
//! reading of a region the intersector gave as shared within that reach): before anything
//! is asked, the vanishing face's run from `V` is read on its own net ([`vanishing_run`]):
//! the pieces whose control-point hulls are proved within the allowance of one of its
//! supports (a plane, a cylinder, a sphere or a NURBS surface, [`support_distance`]) make a
//! run from `V` that is the faces' touch, listed ([`crate::VanishingTouch`]) and cut out of
//! every ask on that face, so the intersector never meets the faces lying one within the
//! allowance there. With the blend's exact end derivative (PF5223) a round hugs its tubes
//! far past `sqrt(2 rho allowed)` (about 0.06 mm on the elbow), and a chamfer of a loft's
//! crease whose faces turn tangent at its top hugs them about 0.3 mm (`chamfer_loft_seam`);
//! the asks over the whole faces met that stretch and were refused `Unresolved`. Past the
//! run over the whole section, a strip along each contact edge, where the blend hugs that
//! support, is run on the same way, narrowing each time it stops; each stretch is a box of
//! the touch.
//!
//! **A face collapsed to the vertex** (row `PF2382`, Reader A; its adversarial review of
//! 12-09). A NURBS patch with a side collapsed to `V` (a
//! setback corner's patch, PF2377) has `S_u x S_v = 0` there, so neither its Hessian nor its
//! normal is read at its foot. Where the side is a pole ([`scx_nurbs_surface::PoleFactor`],
//! [`pole_foot`]), the face is read from its factor `M - A = λ R` instead ([`pole_read`]),
//! the face within [`PoleFactor::face_gap`] of `M` (the side's spread to its tolerance, and
//! with more than one span across the band's knot insertion, row `PF2515`), the face past the
//! band proved past the reach: the plane is the pole's own (its `n`, the limit of
//! `M`'s normals; a fan leaning off it, as a rational sweep's collapsed end can by a few
//! micro-radians, carried in `lean`, row `PF2515`), over which the face's height is within
//! `c ρ² + lean ρ` of zero about the
//! pole, `c` enclosed over cells of the band ([`PoleFactor::plane_reading_over`]); its
//! orientation and gradient come from `m~` ([`PoleFactor::reduced_over`]), which is along
//! `S_u x S_v` wherever `λ > 0` and proved of one sign along `n` over every cell. That gives
//! the face's sector orientation, its slope over the ball, `2 max |c|` for the inner disc's
//! lift (the linear part `lean r` added to the apexes' offset), and its gradient for the
//! apart cone. Any cell not read, the `λ` bound past the band, or the fan turning a whole turn
//! leaves the corner open. `M` is a graph over the plane where the ball needs it (row
//! `PF2654`): on every along line `t` the plane distance `ρ = λ |P|` grows strictly over the
//! run (`PoleFactor::radial_over`) from 0 at the side to past `reach + gap` at the run's end
//! ([`run_end_past`]), so for each `ρ0 <= reach + gap` the level set `{ρ = ρ0}` meets every
//! along line exactly once, one curve over the whole side; along it the direction from `A'`
//! turns strictly one way (the plane Jacobian `λ m~ . n` of one sign, `ρ` fixed) and less than
//! a turn (the directions miss a bin), so no two of its points share a direction. Two points
//! of `M` within `reach + gap` of `A'` in the plane therefore project apart, and every point
//! of the face in the ball lies within `gap` of such a point of `M` at its own parameters.
//! Without the run's end past in the plane an along line may leave the ball in space first,
//! the level set may be several arcs, and two arcs may overlap in direction: such a run is not
//! taken. In the tangent case both faces are expanded about the pole `A`
//! ([`pole_tangent`], review condition 7): at each point of the pole face at `ρ` from `A` in
//! a bin, its height is within `c_b ρ² ± lean ρ` of zero, `c_b` its quotient's hull over the
//! bin's cells (a pointwise bound: `c` moves with `λ` as well as the direction, so it is
//! never differentiated along a ray); the regular face is read at its foot `T` and moved to
//! `A` by its gradient and Hessian bound times `|T - A|`, `lean` added to the slope. Both faces collapsed: see below. [`widest`] does not read it (its sizing
//! stays on the faces' own charts, and a vanishing face's as it is). A pole that is one point
//! in the Cartesian net but whose stored homogeneous points round (setback3's) is read as the
//! surface `(P, w)`; the face as evaluated lies within [`PoleFactor::face_gap`] of it, added
//! to the apexes' offset and to every reach proved past.
//!
//! **Two faces collapsed to the vertex** (row `PF2624`: a loft to a point with a tangent
//! tip, four rational walls each collapsed to the apex, where every wall's tangent plane is
//! the same). Both faces have a pole at `V`. The second is factored again in the first's
//! frame ([`scx_nurbs_surface::NurbsSurface::pole_factors_about`], given the whole frame, so
//! a first frame that was turned to its surface's normal is matched too), its leaving
//! directions' part along `n` carried in its residual and so in its readings' `lean`, as a
//! leaning fan's is. Where the frames are not equal bit for bit (the second's normal turned
//! against `n`), the corner is open, as before. Where the two poles are not one point (row
//! `PF2850`: the pf87 dome's two NURBS halves, whose apexes round 6e-15 apart), the second is
//! read about the first's pole ([`PoleFactor::moved_to`]): its readings over boxes are of
//! `M - A` and do not move, and its face gap grows by the move's length, so the bounds below
//! carry it as they carry the stored points' rounding. Both
//! faces are then read as a pole face is, over the one plane: orientation, slopes, sectors
//! and the expansion about `A`, where at each point of the surface read `M_f` at `ρ` in a
//! bin the height is within `c_f ρ² ± lean_f ρ` of zero (`c_f` the bin's enclosure), a
//! pointwise bound, not a second derivative. The face as evaluated `X_f` lies within
//! [`PoleFactor::face_gap`] `γ_f` of `M_f` (at least the stored points' rounding, about
//! 1e-15 on the loft's walls), so the bound is moved to `X_f`'s own `ρ` and direction: `ρ`
//! moves by at most `γ_f`, adding `|c_f| (2 ρ γ_f + γ_f²)` and `lean_f γ_f + γ_f`, and the
//! direction by at most `asin(γ_f / (ρ - γ_f))`, which past the inner disc is less than a
//! bin, so `c_f` is taken over the bin and its two neighbours ([`pole_pair`]; review of
//! 12-10, the gap's radial term and bin straddle). With both faces read by their factors the
//! apart cone is not tried and the expansion is always used. This is a caution, not a
//! correctness need: a single pole face is no more differentiable at `A`, and its path
//! keeps the cone, whose mean value argument holds for a height continuous along each
//! segment with its gradient enclosed wherever it exists. At a common tangent tip both
//! faces' gradient enclosures hold zero at `A`, so the cone would not form there anyway;
//! skipping it keeps the two-pole route on the pair's own pointwise bound alone. Opposite walls lie in sectors that share no bin, and adjacent walls
//! along a shared edge are decided by that edge's band ("A shared edge decides its own
//! band", below), so the asks no longer reach the tip, where the intersector's edge solves
//! found the faces' common point along a whole collapsed side and swept it box by box.
//!
//! **Two halves meeting at their pole** (row `PF2850`: the pf87 dome's two NURBS halves,
//! collapsed to the dome's top and meeting along two meridians there). Three things the
//! loft's tip did not need. The out edge's pcurve can end an ulp off the collapsed side
//! (`v = 0.9999999999999999` against `1`), so the foot is put on the side the face's own
//! loop passes the vertex across, as its collapsed use's uv says ([`pole_foot`]); the factor
//! is still the surface's whole side, read exactly. The two faces share both their edges at
//! the vertex, and their sectors share bins at each, so neither edge's cone holds all they
//! share: both edges are taken together where their cones are apart, the band bound the
//! larger of the two ([`shared_edge`], [`edge_ball`]). And every point of a collapsed side is
//! the vertex, so the face about it runs along the whole side, and a square about one foot
//! leaves the asks meeting at the pole: the hole is the square about each foot and a strip
//! along the whole side, each proved in the ball ([`pole_holes`]).
//!
//! **A pole face past its band** (row `PF2643`, its adversarial review of 12-10). Where the
//! band is narrower than the reach (a loft chamfer's last knot span, 0.0045 mm against a reach
//! of 0.19 mm), the rest of the face cannot be proved past it. Where some cell's rest is not
//! proved past in space on any run (the band reading above, tried first for the whole face),
//! [`pole_read`] reads, for every cell,
//! the factor over a run `[0, λ1]` only and the face past the run, to its far end across, on
//! the surface's own chart ([`rest_read`]): cells halved up to [`REST_HALVINGS`] times, each
//! proved past `reach + gap` of `A'` in the plane, or read as a regular face is read
//! (`S_u x S_v` along `n` of the band's sign, `h / ρ²` pointwise into `kmax` and the bins,
//! the gradient, the directions). Such a face's graph property over the plane comes from a
//! radial argument, not from `1 / (4 kappa)`: `ρ` grows away from the side over the run
//! (`PoleFactor::radial_over`) and over every read cell, and every cell at the far end is
//! past, so for each `ρ_X <= reach + gap` the level set `{ρ = ρ_X}` meets every along line
//! once, a curve over the whole side, along which the direction turns monotonically
//! (`S_u x S_v` of one sign along `n`) and less than a turn (the directions miss a bin): two
//! points of the face within the reach project apart. The run is read on `M` and the rest on
//! the face as evaluated, which lies within [`PoleFactor::face_gap`] of `M`. Where that gap is
//! 0 they are one surface and the argument holds as written. Where it is not, the seam
//! between them lies within `delta` (the run's plane reach, enclosed) of `A'`. The graph is
//! then claimed only outside the seam disc about `V'`, of radius `|A - V| + delta`:
//! - every inner disc is wider than the seam disc;
//! - the apart cone's apex offset is read with the disc cut out (`seam + B / m`, `B` the two
//!   faces' heights on the disc's circle, [`seam_heights`]);
//! - a shared edge's band decides only where its mean-value segments stay outside the disc;
//! - the tangent read's bins take their neighbours within `asin(gap / (seam - off - gap))`
//!   about `A'` ([`straddle`]).
//!
//! **The apart cone over a pole face** (row `PF2704`, from the PF2643 review). The height of
//! a pole face is read only over the region of its own box about `A'`, which the along lines
//! at either end of the box bound; these are curves, not rays, and where one bends away from
//! the face a segment from a point of the face toward `A'` (or `V'`) leaves the region, so
//! the mean-value segment of the apart cone is not over the face there. The cone's segment
//! therefore runs from a zero toward `A'`, cut at the circle of radius `max(seam, |A - V|)`
//! about `V'` (with or without a seam: one route), and is used only for zeros whose
//! direction from `A'` lies in none of the directions read over the cells at either end of
//! the side ([`PoleRead`]'s `sides`): the ray from `A'` there meets neither bounding line, and
//! the region at each plane distance from `A'` is one arc between them (the graph argument
//! above), so the segment stays over the region. The side directions themselves join the
//! cone. A zero is never left out of the cone, so no verdict rests on a segment off the face.
//!
//! **A pole face beside a shared edge** (row `PF2998`, from PF2704). A shared edge's band
//! ("A shared edge decides its own band", below) reads each face's height along a segment
//! from a point `x` over the band to the face's trim point `x'`, at most `2 band` long (or
//! `2 dev` over a gap piece's chord), by the mean value theorem. Over a regular face that
//! segment lies in the face's convex graph domain. Over a pole face it must lie over the
//! region read, and where the face's bounding along line bends away from it, two points of
//! the face beside that line have their segment off the face
//! (`a_pole_face_s_side_bending_out_leaves_the_band_segment`): the shared edge is often that
//! very line. So a pole face's term is read along a path over its region between the
//! segment's ends, and its length bounds the term. By PF2704's argument, `x`'s direction from
//! `V'` lies in `E`'s cone (a point of both faces past the inner disc lies in both sectors,
//! which share no bin outside it), so every point of the segment lies, seen from `A'` (within
//! `|A - V|` of `V'`), within `asin((len + |A - V|) / (inner - len - |A - V|))` of a direction
//! of that cone, and within the reach read about `A'` when `r + len + |A - V|` is. The region
//! at each plane distance is then one arc between the bounding lines (the graph argument), so
//! its boundary there is the two lines. Where the cone so widened misses both lines' side
//! directions, the segment stays in the region: the path is the segment. Otherwise each
//! excursion of the segment out of the region starts and ends on a bounding line, and ends on
//! the line it left: where the cone meets one line's directions alone ([`PoleRead`]'s `ends`,
//! the line's own directions over its run) the other is never reached, and where it meets
//! both (a fan narrower than a bin, 4431's text-cut walls), passing round the outside from
//! one line to the other turns the direction from `A'` by a turn less the fan's width, more
//! than the segment's directions can (a connected arc within one run of the cone's bins)
//! when the cone's longest run and the fan's least arc together span less than a turn (a
//! dome half's cone holds both its meridians, apart; the segment is beside one). Each excursion past a line `L` is replaced by `L`'s arc between its ends, which lies
//! between their plane distances (`ρ` grows along `L`), so in the reach and out of the pole.
//! The arc is at most `sec θ` times its chord, `θ` bounding the angle between `L`'s tangent
//! over its run and one fixed direction ([`line_secant`]: the tangent is `λ_c (P + (λ / λ_c)
//! P_c)` read on the factor, `PoleFactor::line_tangent_over`), so the path is at most
//! `sec θ len` (the larger line's `sec θ` where both are met) and the term's `(acc + t) G`
//! grows by that factor. A straight crease (a loft's tip, its box-end line straight in the
//! plane) has `sec θ` within rounding of 1. The pole face is read past the ball by twice the
//! allowance, as a regular face's chart is, so a segment from a point at the ball's rim stays
//! within the reach read. Where the segment's directions decide nothing (the cone's run and
//! the fan span a turn, or the segment reaches near the pole: pf87's dome halves at their
//! shared pole, a band a third of the inner disc), an excursion from one line to the other is
//! replaced by the first line's arc to `A'` and the second's out: with `γ` the least angle
//! between the two lines' directions at `A'`, `a + b <= c / sin(γ / 2)` for the ends'
//! distances `a`, `b` from `A'` and their chord `c`, so the factor is the larger `sec θ` over
//! `sin(γ / 2)` ([`PoleRegion::through_pole`]). Elsewhere (lines not kept apart, no `θ` under
//! a right angle proved, or the line within the reach runs past `M`'s run: the chart route)
//! the pole face's term is not taken (the regular face's alone, or none: the band is not read
//! and the ball goes on as without it). This is
//! a first-order bound over the whole run, not the curvature bound `κ` over the arc that the
//! row proposed (`len sec(κ len)`): it needs no second partials or their slack, and on the
//! cases met it is within rounding of 1.
//!
//! `jet1_over` encloses each knot piece's one-sided partials, so cells across a knot of full
//! multiplicity are read soundly.
//!
//! **A singular foot** (row `PF2715`: SolidCraft's weld tab-slot cap round). A procedural
//! revolution whose generator meets its axis at `V` has `S_u = 0` there: no normal, so no
//! plane, and no net whose side is collapsed to `V`, so no pole factor. Where either face is
//! such a face (procedural, with no normal at its foot), the ball is proved instead by
//! opposite half-spaces about the plane of an edge the two faces share at `V` (`half_space`
//! module doc): the other face proved on one side of it, the singular face on the other or
//! within a certified run of its own boundary in uv, every claim over cells of each face's
//! uv box read as the intersector asks it (a procedural face as its net, widened by the
//! net's bound). The ball's radius is sized as above. Where the faces share no such edge or
//! the cells do not settle, the ball stays open as before.
//!
//! **Each face's sector.** The face's loop passes `V` once, in along one edge and out along
//! another, neither a seam nor collapsed (a collapsed edge at `V`, a sphere's pole, is part
//! of the vertex: the pass runs from the use before it to the use after it, row `PF2297`);
//! no other boundary edge of the face comes within `r`. A seam running into `V` (a
//! cylinder's seam line meeting its rim there, row `PF2850`) bounds no points of the face: the
//! loop passes `V` twice, out along the seam and back in along it, and the face's points about
//! `V` are the one sector from the second pass's out edge to the first pass's in edge. There
//! the face's box is read a period past each end across the seam ([`across_seam`]: the same
//! points), each hole about its foot is carried a period over to the box's other end
//! ([`seam_copies`]), and a band is cut short at either foot. A tube's dropped run there is
//! read beside the foot, a period across the seam where that is nearer ([`runs_about`], row
//! `PF2838`): read at the box's other end, its hull with the foot spanned the whole period and
//! sized the ball past the face's next edge. Each of the two edges leaves `V`'s
//! end within the ball over a parameter run whose derivative is enclosed
//! ([`Curve::enclose_derivs_over`]); by the mean value theorem every point of that run lies
//! along a direction of the enclosure's projection from the edge's end (a cone), and the
//! rest of the edge is past `r`. The derivative is enclosed piece by piece along the run, each
//! piece halved while its box is wider than the rim angle about its least speed, and the cone
//! is the hull of the pieces' projections (row `PF2939`): every point is the end plus a sum of
//! positive multiples of directions in them. One box over a run along which the edge turns
//! held the directions of its box's corners too: on SolidCraft 20176 r1.9#8 a round's end
//! section, rising 33 degrees in a ball of radius 1.05 and running along one line in the
//! plane, was read over 115 degrees, its sector overlapped the stem foot's beyond their shared
//! rail, and the corner came back tangent. The loop has the face on its left about the
//! surface's own normal `S_u x S_v` (record orientation), so in the plane the face within the
//! ball lies in the sector swept from the out edge's cone to the in edge's,
//! counter-clockwise about `n` where `S_u x S_v` points along `n` and clockwise otherwise,
//! the two cones included.
//!
//! **A face passing twice** (row `PF5356`: a rim round dying out where an elliptic boss's
//! wall touches the rim). A face may touch itself at `V`: the round's torus, cut off on
//! both sides of the touch by the wall's two halves carried on through the disc, comes to
//! `V` from both sides. Its loop passes `V` twice, plainly ([`passes`]): in along one
//! half's joint and out along one arc of the rim circle, and in along the other arc and out
//! along the other half's joint. The face within the ball lies in the two passes' sectors,
//! each read as above (each pass has the face on its left, and each of its four edges
//! leaves the ball once). The ball is proved on one pass of each face (the first two
//! sharing an edge, else each face's first) as for a face passing once, its gap piece read
//! on that pass ([`jump_of`]), and only where every other pass's sector shares no bin with
//! the other face's whole sector (all its passes): no point of both faces past the inner
//! disc then lies in another pass's sector, so the points the proof must hold are the main
//! passes' alone. Where another pass's sector meets the other face's, the corner is open as
//! before. Without it the torus against the wall's quarter left no ball, and a traced piece
//! of their joint `2e-8` from `V`, claiming `1.1e-4` where the two are tangent, held the
//! pair at the allowance.
//!
//! **One chart for both passes**. All of this holds only on one chart (row `PF5395`, review
//! of `PF5356`): the plane, the face's graph, its slope and curvature bounds and its
//! orientation `ccw` are read about one foot, so every pass must lie on that foot's sheet
//! with that orientation. A face passing twice is read only where both passes' ends at `V`
//! ([`pass_ends`]), each moved at most a period across a seam toward the foot (the torus
//! here meets `V` at `u = 0` and `u = 1`, its box then run on a period past each end as at
//! a seam vertex), lie in the box the chart is proved over: the face's points there are one
//! graph over the plane, so one sheet, one orientation, and each pass's gap piece lies
//! between its ends. A face read by a pole factor or charted afresh, or two feet that are
//! separate preimages of `V` (a sheet folded back through `V`, opposite normals there),
//! leave the corner open: reading the second pass by the first foot's chart can lose a true
//! crossing (the review's witness, a cubic ruled sheet through `V` at `(0, 0)` and `(1,
//! 0)`, falsely proved with one pass first).
//!
//! **A pass-through vertex** (row `PF2890`). A joint's curve may be split at vertices that
//! are no corner of it: a closed spring edge cut where the round's seam meets it and again
//! where the wall's does, each face passing each cut from one piece of the curve onto the
//! next (plainly, or across its own seam). A ball about one cut whose reach holds the other
//! then finds the edge from `V` ending inside it, and `leaving` refused it. Where an edge's
//! far end lies within the ball's reach and is such a vertex ([`through`]: both faces the
//! edge bounds pass it once, from the edge onto one other edge, the same for both), and that
//! edge is the same curve with its parameters running on bit for bit there, the edge is read
//! on along the curve through it ([`run`]), edge after edge; a run that comes back round to
//! `V` is cut at its middle, each of `V`'s two edges reading its half. Then `leaving` proves,
//! as for any edge, that the run leaves the ball once and stays out. An edge whose far end
//! lies past the reach is read as before.
//!
//! **A ring through the vertex** (row `PF2850`, the chord pipe's moved round). A closed
//! joint cut at one vertex only (a round's rail round a branch, cut where the round's seam
//! meets it) is one edge from `V` back to `V`, and each face passes `V` out along it and in
//! along it: the cylinder's hole loop is that one use, and the round passes it twice across
//! its seam ([`pass_uses`]). Its ends are told apart by the use's sense ([`at_start`]): a use
//! with the edge leaves `V` from the curve's start and comes in at its end, one against it
//! the other way round. Each slot reads the ring from its own end to its middle ([`run`]),
//! and the far end that a ball must stop short of ([`far_end`]) is that middle. Read from the
//! curve's start for both slots, both took the same half and the far end was `V` itself, so
//! the ball had no radius and the corner was open, and the asks met the faces' tangent
//! contact at `V`. Only an edge both of whose uses are the two faces' is read so ([`ring`]);
//! a vanishing face's section, an edge from `V` to `V` of that face alone, is not.
//!
//! **The meeting cone.** Every point of both surfaces in the ball is a zero of the height
//! difference `D = h_a - h_b` over the plane, and lies along one of a set of directions from
//! an apex near `V`. Each height's gradient over the ball is enclosed from the normals'
//! enclosure there (`grad h = -(N . e1, N . e2) / (N . n)`, `N = S_u x S_v` over the box):
//! - gradient of `D` kept from zero: `D` is monotone along every gradient of the box, so its
//!   zeros in the disc are one curve, and two of them differ by a direction square to a
//!   gradient of the box (mean value theorem). Those directions, both ways, are the cone,
//!   from the zero nearest `V`'s projection, within `|D(0)| / |grad D|` of it (`|D(0)|` at
//!   most `V`'s distances from the two surfaces, each stretched by `sqrt(1 + |grad h|^2)`);
//! - gradient not kept from zero (the faces tangent at `V`): the common tangency `T` nearest
//!   `V`'s feet ([`general::tangency`]) is the apex, and at `T`,
//!   `D(x) = D_0 + g . x + x^T M x / 2` for a matrix `M` in the difference of the two
//!   Hessians' enclosures (Taylor with the mean value form), `|D_0|` within twice the gap at
//!   `T` and `|g|` the normals' turn there. A bin where `q(t) = t^T M t` keeps a sign with
//!   `|q| inner^2 / 2 > |D_0| + |g| inner` has no zero past the inner disc and is left out of
//!   the cone; every other bin is in. A definite difference (`q` of one sign all round)
//!   leaves the cone empty: the faces meet only at `T`.
//!
//! **Smear.** The contact's apex (`T` or the curve's nearest point) lies within `e` of `V`;
//! a point at least `inner` from `V` is seen from `V` within `asin(e / inner)` of its
//! direction from its apex, so the meeting cone is widened by that angle.
//!
//! **Each edge from its own end** (row `PF2795`, rig 26766#2). The sectors are read from each
//! edge's own end, not from one offset for all: an edge ending `o` from `V` has its cone
//! widened by `asin(o / inner)`, or, where narrower, taken together with the end's own
//! direction from `V` (each of its points is the end plus a positive multiple of a direction
//! in its cone, so its direction from `V` lies between the two). A saddle end's edge (PF2256)
//! ends its vertex's whole recorded miss from `V`, and that miss is the pair's allowance, so
//! one offset for all the apexes left the inner disc no room; the edges ending at `V` itself
//! are read as before. Where the in edge's pcurve ends at another point than the out edge's
//! begins, the loop closes through the straight uv segment between them (`scx_brep`'s
//! boundary), a boundary piece too: its image is the end nearer `V` plus `s` times the
//! surface's partials enclosed over the segment's box applied to its uv step (mean value
//! theorem, each coordinate). Where it leaves the inner disc its arc, from that end, joins the
//! arc of the edge whose end it reaches (`None` where they do not meet), and where that edge
//! is the shared edge `E`, the band beside it takes the piece too: both faces' pieces lie
//! within `dev` of the chord from `V` to `E`'s end `P`, so the band's bound holds over the
//! chord with `dev` for the trims' distance, and a chord point lies within half the chord, and
//! `V`'s gap, of `V` or of `P`, both scoring at most that. A piece that leaves the inner disc
//! beside any other edge, or on one face only, leaves the band undecided.
//!
//! **A shared edge decides its own band** (#21215 shelled 2, ruled 12-06). Where the two
//! faces share an edge `E` from `V`, both are graphs over the plane in the ball, they lie on
//! opposite sides of `E` there, and their sectors share no bin outside `E`'s cone, then every
//! point of both faces in the ball lies over the band between the two faces' trims of `E`.
//! Each face's domain over the plane ends at its own trim of `E`: within the ball no other
//! edge of it comes near, so it lies on its own side of that trim, the left of its loop
//! about its surface's normal. The sides are opposite where the two loops run `E` opposite
//! ways (one face's out edge, the other's in edge) with the normals the same way along `n`,
//! or the same way (both out, or both in) with the normals opposite ways along `n`: a loop
//! runs about its surface's own normal (record orientation), so a face whose surface is
//! reversed against the body's outside runs a manifold edge the same way as its neighbour,
//! and has it on its right seen along `n` (row `PF1502`, the smooth joints at rig 17346's
//! corner patches). Two domains
//! on opposite sides of two curves meet only between the curves, and each trim lies within
//! `E`'s recorded tolerance `acc` of `E` (read as the body gives it, never widened, where it
//! is at least what the gaps prove of each trim, `gaps::allowance`; where under that, as for
//! an edge with no record, which lies within the zone and not on it, each trim's lift is
//! measured, capped at that allowance, `gaps::trim_bound`, row `PF2744`; where the
//! pair's sides along `E` were laid with both trims measured closer, the larger of those
//! certified bounds, `band` module doc, "Measured edges", row `PF2436`, whether the band
//! itself is proved or not, row `PF2541`): a point
//! of both faces off that band would have to lie over both domains, which do not meet there.
//! A point `p = x + h(x) n` of both faces over the band is within `acc` of `E`'s projection
//! in the plane: both trims' projections lie within `acc` of it, so past `acc` on either side
//! a point is on the outer side of one face's trim, off that face's domain. Take `E(s)` over
//! the projection's point `c` nearest `x` (`|x - c| <= acc`) and either face's trim point
//! `t = x' + h(x') n` at the same parameter `s`, within `acc` of `E(s)` (the measured and
//! recorded bounds both bound `|S(p(s)) - E(s)|` at each `s`): `|x' - c| <= acc`, so
//! `|x - x'| <= 2 acc` and, by the mean value theorem, `|h(x) - h(x')| <= 2 acc G`, `G` that
//! face's gradient bound `|grad h|` over the ball, while `h(x')` is within `acc` of `E(s)`'s
//! height. So `|p - E(s)| <= acc sqrt(1 + (1 + 2 G)^2)`, and since `p` lies on both faces'
//! graphs, `G` is the lesser of the two faces' bounds (row `PF2503`: rig 1207's bar top edge
//! and boss arc rounded together, F7 and F10 on their smooth joint, whose trims are measured
//! within 3.33e-6; the bound `acc (1 + 2 sqrt(1 + G^2))` with the larger face's `G` that this
//! replaces is at least `3 acc`, past the allowance at both of the joint's ends, and at the
//! pole end F10's gradient, whose normal turns 41 degrees about its pole, is read only to
//! within 288). Where each face's own trim is measured (row `PF2541`), face `f`'s within
//! `t_f <= acc` of `E`: then `|x' - c| <= t_f`, `|x - x'| <= acc + t_f`, and `h(x')` is within
//! `t_f` of `E(s)`'s height, so `|p - E(s)| <= sqrt(acc^2 + (t_f + (acc + t_f) G_f)^2)`, the
//! lesser over the two faces; with both trims at `acc` it is the bound above. `E` bounds both
//! faces, so it scores at most that, plus the vertex's edge-end gap. Then the
//! cone is read outside `E`'s cone only (widened by the smear), where the faces have no
//! common point past the inner disc, and the ball's bound is the larger of the inner disc's
//! and the band's; past the allowance, or with the sectors meeting outside `E`'s cone (the
//! faces folded onto one side, or crossing beside `E`), the verdict is as without it.
//!
//! **Verdict.** Where the cone shares no bin with both sectors, no point of both faces lies
//! in the ball past the inner disc: every true crossing point of a piece within the ball
//! scores at most the inner bound. Where it does and the normals are not proved apart, the
//! faces are tangent at `V` and are not separated there: the pair is undecided naming `V`
//! ([`Why::TangentCorner`](crate::Why::TangentCorner)). Otherwise nothing is proved and the
//! search goes on as without the ball.

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, UseGeom, UvSide, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs_surface::{ParamAxis, PoleFactor};
use scx_ssi::general;
use scx_surface::Surface;

use super::band::KeptSpeeds;
use super::{Bound, box_lower, line_apart};
use crate::gaps::{allowance, trim_bound};

mod half_space;
#[cfg(test)]
mod two_pass_tests;

/// The least angle, in degrees, at which a branch leaving the vertex is taken to part from a
/// face's rim (module doc, "The ball"): past the ball such a branch lies outside the face by
/// `r sin t`, at least the claim and allowance it has to beat.
const RIM_DEGREES: usize = 1;

/// Bins round a turn the direction sets are kept in: a quarter of [`RIM_DEGREES`] each, so
/// that two sets parted by the rim angle stay parted after each is rounded out by a bin on
/// either side (every set is an outward cover), with two bins to spare.
const BINS: usize = 4 * 360 / RIM_DEGREES;

/// What the geometry at a shared vertex proves (module doc).
#[derive(Clone, Copy, Debug)]
pub(super) enum Local {
    /// The faces meet only within the inner disc inside the ball: a true crossing point
    /// within `r` of `at` scores at most `inner`.
    Ball { at: Point3, r: f64, inner: f64 },
    /// The faces are tangent at `vertex` and the geometry there does not separate them
    /// within `r` of `at`.
    Tangent {
        vertex: VertexId,
        at: Point3,
        r: f64,
    },
    /// Nothing proved.
    Open,
}

/// A set of directions in the plane, as bins round a turn.
#[derive(Clone, Debug)]
struct Dirs(Vec<bool>);

impl Dirs {
    fn none() -> Self {
        Self(vec![false; BINS])
    }

    fn bin(angle: f64) -> usize {
        let t = angle.rem_euclid(core::f64::consts::TAU) / core::f64::consts::TAU;
        // `as` saturates; the `min` keeps a turn's rounding to its last bin.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let b = (t * BINS as f64) as usize;
        b.min(BINS - 1)
    }

    /// Adds the arc counter-clockwise from `from` through `len` radians (at most a turn),
    /// every bin it touches.
    fn arc(&mut self, from: f64, len: f64) {
        let step = core::f64::consts::TAU / BINS as f64;
        if len >= core::f64::consts::TAU - step {
            self.0.fill(true);
            return;
        }
        let (b0, b1) = (Self::bin(from), Self::bin(from + len));
        let mut b = b0;
        loop {
            if let Some(x) = self.0.get_mut(b) {
                *x = true;
            }
            if b == b1 {
                break;
            }
            b = (b + 1) % BINS;
        }
    }

    /// Each set bin widened by `by` radians both ways.
    fn widened(&self, by: f64) -> Self {
        let step = core::f64::consts::TAU / BINS as f64;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let k = ((by / step).ceil() as usize).min(BINS);
        let mut out = Self::none();
        for (i, _) in self.0.iter().enumerate().filter(|(_, x)| **x) {
            for j in 0..=2 * k {
                if let Some(x) = out.0.get_mut((i + BINS + j - k % BINS) % BINS) {
                    *x = true;
                }
            }
        }
        out
    }

    /// Sets every bin `other` holds.
    fn join(&mut self, other: &Self) {
        for (x, y) in self.0.iter_mut().zip(&other.0) {
            *x |= *y;
        }
    }

    fn meets(&self, a: &Self, b: &Self) -> bool {
        self.0
            .iter()
            .zip(&a.0)
            .zip(&b.0)
            .any(|((x, y), z)| *x && *y && *z)
    }

    /// Whether all three share a bin that `skip` does not hold.
    fn meets_outside(&self, a: &Self, b: &Self, skip: &Self) -> bool {
        self.0
            .iter()
            .zip(&a.0)
            .zip(&b.0)
            .zip(&skip.0)
            .any(|(((x, y), z), w)| *x && *y && *z && !*w)
    }

    fn is_empty(&self) -> bool {
        !self.0.iter().any(|x| *x)
    }

    /// The longest run of bins round the turn that are all set (`set`) or all unset.
    fn longest(&self, set: bool) -> usize {
        let n = self.0.len();
        let mut longest = 0_usize;
        let mut run = 0_usize;
        // twice round, so a run across the turn's start is counted whole
        for i in 0..2 * n {
            if self.0.get(i % n).copied() == Some(set) {
                run += 1;
                longest = longest.max(run);
            } else {
                run = 0;
            }
        }
        longest.min(n)
    }

    /// The least angle between a direction of `self` and one of `other` (at most a half
    /// turn): bins `d` apart round the turn hold directions at least `d - 1` bins apart.
    /// `None` where either is empty.
    fn least_angle_to(&self, other: &Self) -> Option<f64> {
        let n = self.0.len();
        let set = |d: &Self| -> Vec<usize> {
            d.0.iter()
                .enumerate()
                .filter(|(_, x)| **x)
                .map(|(i, _)| i)
                .collect()
        };
        let (a, b) = (set(self), set(other));
        let d = a
            .iter()
            .flat_map(|&i| b.iter().map(move |&j| i.abs_diff(j)))
            .map(|d| d.min(n - d.min(n)))
            .min()?;
        #[allow(clippy::cast_precision_loss)]
        let step = core::f64::consts::TAU / n as f64;
        #[allow(clippy::cast_precision_loss)]
        Some(d.saturating_sub(1) as f64 * step * (1.0 - 4.0 * f64::EPSILON))
    }

    /// How many bins the least arc holding every set bin spans: [`BINS`] less the longest
    /// run of unset bins round the turn (0 for none set).
    fn extent(&self) -> usize {
        self.0.len() - self.longest(false)
    }
}

/// The arc of directions of the box `x` by `y` seen from the origin, as `(from, len)`
/// counter-clockwise, widened by rounding; `None` when the box holds the origin.
fn cone(x: Ivl, y: Ivl) -> Option<(f64, f64)> {
    if x.lo <= 0.0 && x.hi >= 0.0 && y.lo <= 0.0 && y.hi >= 0.0 {
        return None;
    }
    if !(x.is_finite() && y.is_finite()) {
        return None;
    }
    // The box keeps to one side of a line through the origin, so it subtends less than a
    // half turn: its arc runs between two of its corners, found from the middle direction.
    let mid = fmath::atan2(y.mid(), x.mid());
    let mut lo = 0.0_f64;
    let mut hi = 0.0_f64;
    for (cx, cy) in [(x.lo, y.lo), (x.lo, y.hi), (x.hi, y.lo), (x.hi, y.hi)] {
        let mut d = fmath::atan2(cy, cx) - mid;
        d -= core::f64::consts::TAU * (d / core::f64::consts::TAU).round();
        lo = lo.min(d);
        hi = hi.max(d);
    }
    // atan2 is within an ulp or two; a millionth of a bin covers it.
    let pad = 1e-9;
    Some((mid + lo - pad, hi - lo + 2.0 * pad))
}

/// `p - 0` as an interval vector: differences of two are exact enclosures.
fn ivp(p: Point3) -> Vec3<Ivl> {
    iv(Vec3::new(p.x, p.y, p.z))
}

/// `v` as an interval vector.
fn iv(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The cosine and sine of every angle of `[t0, t1]` (less than a quarter turn), enclosed.
fn cos_sin(t0: f64, t1: f64) -> (Ivl, Ivl) {
    let hull = |f: fn(f64) -> f64, top: f64, bottom: f64| {
        let (a, b) = (f(t0), f(t1));
        let mut lo = a.min(b);
        let mut hi = a.max(b);
        // An extremum inside the bin.
        let has = |at: f64| {
            let k = ((t0 - at) / core::f64::consts::TAU).ceil();
            at + k * core::f64::consts::TAU <= t1
        };
        if has(top) {
            hi = 1.0;
        }
        if has(bottom) {
            lo = -1.0;
        }
        Ivl::new(lo - 1e-15, hi + 1e-15)
    };
    let pi = core::f64::consts::PI;
    (
        hull(fmath::cos, 0.0, pi),
        hull(fmath::sin, 0.5 * pi, -0.5 * pi),
    )
}

/// One face's passage through the vertex: its foot and the two edges' cones (out, then in
/// reversed: both as directions leaving the vertex) and their ends' distance from it.
struct Passage {
    foot: Point2,
    edges: [(Vec<Vec3<Ivl>>, f64); 2],
    /// The out edge's id, then the in edge's.
    ids: [EdgeId; 2],
    /// The two edges' ends at the vertex (out, then in): each edge's cone is read from its
    /// own end (module doc, "Each edge from its own end").
    ends: [Point3; 2],
}

/// The parameter run of `curve` over `over` from its end at the vertex (its start when
/// `at_start`) that lies within `r` of `v`, and the derivative's enclosures over pieces of
/// it as directions leaving `v` (every direction of the run lies in one of them); `None` when
/// the edge comes back within `r`, lies in it whole, or its speed is not bounded.
///
/// The edge is cut into pieces from that end: the first of parameter length `r / (2 s)`,
/// `s` a bound on the edge's speed over `over`, so that its image lies within `r / 2` of the
/// end (mean value theorem), and each next twice as long, so that the cut takes about
/// `log2(2 s L / r)` pieces for a parameter length `L` and the run found reaches past `r` by
/// at most its own length again. The run is the pieces from the end whose boxes come within
/// `r`; every later piece must lie past `r`: its box, or each of its halves' boxes, halved down to
/// the first piece's length where a box still comes within `r`. Where the run takes every piece,
/// the last of them starting inside `r` and its box reaching it though the edge leaves (corner3's
/// G2 patches, whose edge runs 2 r from the vertex, its last piece from 0.97 r out, row
/// `PF2380`), that piece is halved, its first half kept, while it is longer than the first:
/// a finer cut of the same edge, each piece still proved by its own box.
fn leaving(
    curve: &Curve,
    over: Extent1d,
    at_start: bool,
    v: Point3,
    r: f64,
) -> Option<Vec<Vec3<Ivl>>> {
    let (t0, t1) = (over.min(), over.max());
    let span = t1 - t0;
    let d = curve.enclose_derivs_over::<1>(Ivl::new(t0, t1)).d[0];
    let speed = (d.x.mag() * d.x.mag() + d.y.mag() * d.y.mag() + d.z.mag() * d.z.mag()).sqrt();
    let first = 0.5 * r / speed;
    if !(span > 0.0 && first.is_finite() && first > 0.0) {
        return None;
    }
    // The parameter, measured from the vertex's end, where each piece starts; the last piece
    // ends at the other end.
    let from_end = |x: f64| if at_start { t0 + x } else { t1 - x };
    let mut cuts = vec![0.0];
    let mut len = first;
    while let Some(&last) = cuts.last()
        && last + len < span
    {
        cuts.push(last + len);
        len *= 2.0;
    }
    cuts.push(span);
    let near = |cuts: &[f64], k: usize| {
        let (Some(&x0), Some(&x1)) = (cuts.get(k), cuts.get(k + 1)) else {
            return false;
        };
        let (a, b) = (from_end(x0), from_end(x1));
        let p = curve.enclose_over(a.min(b), a.max(b));
        box_lower(v, &[p.x, p.y, p.z]) <= r
    };
    let mut pieces = cuts.len() - 1;
    let mut run = (0..pieces).take_while(|&k| near(&cuts, k)).count();
    // perf: one curve enclosure per halving, only where every piece came within `r` (row
    // PF2380).
    // perf: down to a quarter of the first piece (`LEAVING_FINEST`), where the far end lies
    // just past the ball (row PF2850).
    let finest = first / LEAVING_FINEST;
    while run == pieces
        && let (Some(&x0), Some(&x1)) = (cuts.get(pieces - 1), cuts.last())
        && x1 - x0 > finest
    {
        cuts.insert(pieces, 0.5 * (x0 + x1));
        pieces += 1;
        run = (0..pieces).take_while(|&k| near(&cuts, k)).count();
    }
    // A later piece is past `r` where its box is; one whose box still comes within `r` is
    // halved until each half's box lies past it, down to the first piece's length (row
    // `PF2343`): a long arc's doubled piece has a box reaching back over the vertex though
    // the arc does not (a crown rim's top circle, ending a turn short of where it starts).
    // An adaptive cover refined by its own boxes, not a retry: the same proof, finer.
    let past = |k: usize| {
        let (Some(&x0), Some(&x1)) = (cuts.get(k), cuts.get(k + 1)) else {
            return false;
        };
        let mut stack = vec![(x0, x1)];
        while let Some((y0, y1)) = stack.pop() {
            let (a, b) = (from_end(y0), from_end(y1));
            let p = curve.enclose_over(a.min(b), a.max(b));
            if box_lower(v, &[p.x, p.y, p.z]) > r {
                continue;
            }
            if y1 - y0 <= finest {
                return false;
            }
            let m = 0.5 * (y0 + y1);
            stack.push((y0, m));
            stack.push((m, y1));
        }
        true
    };
    if run == 0 || run == pieces || !(run..pieces).all(past) {
        return None;
    }
    let reach = *cuts.get(run)?;
    let (a, b) = if at_start {
        (t0, t0 + reach)
    } else {
        (t1 - reach, t1)
    };
    // The run's directions, piece by piece (row `PF2939`): one box of the derivative over a
    // run along which the edge turns holds every direction between its turned ends and far
    // more, the box's corners (a round's end section rising 33 degrees in the ball, which
    // projects along one line, read over 115 degrees). A piece is halved while its box is
    // wider than the rim angle about its least speed, down to `first / CONE_FINEST`: an
    // adaptive cover, each piece proved by its own enclosure.
    // perf: one derivative enclosure per piece; a straight edge's first box is narrow.
    #[allow(clippy::cast_precision_loss)]
    let rim = fmath::sin((RIM_DEGREES as f64).to_radians());
    let finest_cone = first / CONE_FINEST;
    let mut pieces = Vec::new();
    let mut stack = vec![(a, b)];
    while let Some((x0, x1)) = stack.pop() {
        let d = curve.enclose_derivs_over::<1>(Ivl::new(x0, x1)).d[0];
        let (wx, wy, wz) = (d.x.hi - d.x.lo, d.y.hi - d.y.lo, d.z.hi - d.z.lo);
        let half = 0.5 * (wx * wx + wy * wy + wz * wz).sqrt();
        let m = 0.5 * (x0 + x1);
        if half <= rim * d.norm().mig() || x1 - x0 <= finest_cone || !(x0 < m && m < x1) {
            pieces.push(if at_start {
                d
            } else {
                Vec3::new(
                    Ivl::from(0.0) - d.x,
                    Ivl::from(0.0) - d.y,
                    Ivl::from(0.0) - d.z,
                )
            });
            continue;
        }
        stack.push((m, x1));
        stack.push((x0, m));
    }
    Some(pieces)
}

/// How much finer than [`leaving`]'s first piece the run's derivative is cut at most for its
/// directions (row `PF2939`): a choice of method, each piece read by its own enclosure.
const CONE_FINEST: f64 = 64.0;

/// How much finer than the first piece [`leaving`] cuts the pieces near the ball's rim: a
/// choice of method, each piece proved by its own box (row `PF2850`: the tube flare's short
/// edge, whose far end lies a tenth past the ball, [`FAR_SHARE`]).
const LEAVING_FINEST: f64 = 4.0;

/// Whether face `f`'s procedural surface `s` is singular at `vertex`'s foot (module doc, "A
/// singular foot"): no normal there.
fn singular_at(f: Face<'_>, s: &Surface, vertex: VertexId) -> bool {
    matches!(s, Surface::Procedural(_))
        && foot(f, vertex).is_some_and(|x| s.normal(x, [Approach::Above; 2]).is_none())
}

/// Whether face `f` (read as `s`) is a net with a side collapsed to `vertex` that is read by
/// its pole factor there ([`pole_foot`], Reader A): the corner ball at `vertex` reads that
/// face from its factor (row `PF2503`).
pub(super) fn pole_side_at(f: Face<'_>, s: &Surface, vertex: VertexId) -> bool {
    matches!(s, Surface::Nurbs(_)) && pole_foot(f, s, vertex, None).is_some()
}

/// Face `f`'s pole at `vertex` (read as `s`, the factor in the frame `about` where given) and
/// the foot on its side: [`pole_at_foot_about`] at [`foot`], or, where the foot is not on a
/// collapsed side bit for bit, the side the face's own loop passes the vertex across (row
/// `PF2850`). A loop through a collapsed use at the vertex (a pole of its uv) says the vertex
/// is a collapsed side of the surface, and a pcurve recorded at the end of an edge into it
/// may round off the side by an ulp (the pf87 dome's halves: `0.9999999999999999` against the
/// side `v = 1`); the side is then the one of the surface's collapsed sides nearest the
/// collapsed use's own uv (its ends, along the side), strictly nearer than any other, and the
/// foot is put on it. The factor is the surface's whole collapsed side, read exactly; only
/// which side is meant comes from the record. `None` where neither reads a pole.
fn pole_foot(
    f: Face<'_>,
    s: &Surface,
    vertex: VertexId,
    about: Option<[[f64; 3]; 3]>,
) -> Option<(Point2, PoleFactor)> {
    let at = foot(f, vertex)?;
    if let Some(p) = pole_at_foot_about(s, at, about) {
        return Some((at, p));
    }
    let Surface::Nurbs(net) = s else {
        return None;
    };
    // The collapsed use the loop passes the vertex across: its uv at both ends.
    let ends = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| collapsed(u.edge().shape()) && u.start().id() == vertex)
        .map(|u| match u.geom() {
            UseGeom::Point(p) => [*p, *p],
            UseGeom::Pcurve { curve, interval } => {
                [curve.point(interval.min()), curve.point(interval.max())]
            }
        })
        .next()?;
    let factors = match about {
        Some(frame) => net.pole_factors_about(frame),
        None => net.leaning_pole_factors(),
    };
    let miss = |p: &PoleFactor| {
        ends.iter()
            .map(|x| match p.across() {
                ParamAxis::U => (x.x - p.end()).abs(),
                ParamAxis::V => (x.y - p.end()).abs(),
            })
            .fold(0.0_f64, f64::max)
    };
    let mut ranked: Vec<(f64, PoleFactor)> = factors.into_iter().map(|p| (miss(&p), p)).collect();
    ranked.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut it = ranked.into_iter();
    let (best, p) = it.next()?;
    if !best.is_finite() || it.next().is_some_and(|(next, _)| next <= best) {
        return None;
    }
    let snapped = match p.across() {
        ParamAxis::U => Point2::new(p.end(), at.y),
        ParamAxis::V => Point2::new(at.x, p.end()),
    };
    Some((snapped, p))
}

/// The foot of `vertex` on face `f`: the parameters, on the out edge's pcurve, of the first
/// pass of the face's loops through it; `None` where no loop passes it or that edge has no
/// pcurve.
pub(super) fn foot(f: Face<'_>, vertex: VertexId) -> Option<Point2> {
    let w = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| !collapsed(u.edge().shape()))
        .map(|u| (u, past_collapsed(u.next())))
        .find(|(u, w)| u.end().id() == vertex && w.start().id() == vertex)?
        .1;
    use_foot(w, vertex)
}

/// The feet of `vertex` on face `f`: [`foot`] for each pass of the face's loops through it,
/// in loop order (two where the face's seam runs into it, one at each end of its box across
/// the seam).
pub(super) fn feet(f: Face<'_>, vertex: VertexId) -> Vec<Point2> {
    f.loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| !collapsed(u.edge().shape()))
        .map(|u| (u, past_collapsed(u.next())))
        .filter(|(u, w)| u.end().id() == vertex && w.start().id() == vertex)
        .filter_map(|(_, w)| use_foot(w, vertex))
        .collect()
}

/// The parameters of `vertex` on use `w`'s pcurve, at the end of its edge there; `None`
/// where the edge has no curve or the use no pcurve.
fn use_foot(w: scx_brep::Use<'_>, vertex: VertexId) -> Option<Point2> {
    use_end(w, vertex, true)
}

/// The parameters of `vertex` on use `x`'s pcurve, at the end of its edge where the use
/// leaves the vertex (`out`) or comes into it ([`at_start`]); `None` where the edge has no
/// curve or the use no pcurve.
fn use_end(x: scx_brep::Use<'_>, vertex: VertexId, out: bool) -> Option<Point2> {
    let e = x.edge();
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return None;
    };
    let tv = if at_start(x, vertex, out) {
        interval.min()
    } else {
        interval.max()
    };
    let UseGeom::Pcurve { curve: pc, .. } = x.geom() else {
        return None;
    };
    Some(pc.point(tv))
}

/// Whether use `x`'s edge is at `vertex` at its curve's start where the use leaves the vertex
/// along it (`out`) or comes into it (`!out`): the edge's own end there, and for a ring
/// edge, both of whose ends are `vertex` (a rail closed round a branch, cut once where a
/// round's seam meets it, row `PF2850`), the end the use's sense puts there: a use with the
/// edge leaves from its start and comes into its end, one against it the other way round.
fn at_start(x: scx_brep::Use<'_>, vertex: VertexId, out: bool) -> bool {
    let e = x.edge();
    if ring(e, vertex) {
        out == matches!(x.sense(), scx_num::frame::Sense::Forward)
    } else {
        e.start().id() == vertex
    }
}

/// Whether edge `e` both starts and ends at `vertex` and is used once by each of two faces:
/// a ring through the vertex between them ([`at_start`], row `PF2850`). A vanishing face's
/// section, an edge from the vertex to itself that face's alone ([`vanishes_at`]), is not.
fn ring(e: Edge<'_>, vertex: VertexId) -> bool {
    let mut faces = e.uses().map(|u| u.face().id());
    e.start().id() == vertex
        && e.end().id() == vertex
        && matches!((faces.next(), faces.next(), faces.next()), (Some(x), Some(y), None) if x != y)
}

/// The point at the middle of ring edge `e`'s parameters: as far round the ring as either use
/// reads it from the vertex ([`run`]), the far end of each half.
fn ring_middle(e: Edge<'_>) -> Option<Point3> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    Some(curve.point(0.5 * (interval.min() + interval.max())))
}

/// Whether an edge is collapsed to a point (a sphere's pole in its loop's uv): no passage of
/// its own, its vertex is passed in along the use before it and out along the use after it
/// (module doc, "Each face's sector").
const fn collapsed(shape: &EdgeShape) -> bool {
    matches!(shape, EdgeShape::Collapsed)
}

/// `w`, or the first use after it round its loop whose edge is not collapsed ([`collapsed`]);
/// `w` itself where every use is.
fn past_collapsed(w: scx_brep::Use<'_>) -> scx_brep::Use<'_> {
    let mut x = w;
    for _ in 0..w.lp().len() {
        if !collapsed(x.edge().shape()) {
            return x;
        }
        x = x.next();
    }
    w
}

/// A face read over a uv box as a graph over the plane of a frame `[e1, e2, n]`
/// ([`graph_over`]): the height's Hessian `[h_11, h_12, h_22]` in the plane's coordinates,
/// which way the face's `S_u x S_v` points along `n`, and the height's gradient, each
/// enclosed over the box. Either path of [`graph_over`] proves the face a graph over the
/// convex polygon `K` of the plane the ball needs, so its Hessian bounds the height over
/// `K`, and a Hessian read over another chart about another foot does not (review
/// chart-review-2 G2, chart-review-4 F2).
#[derive(Clone, Copy)]
struct Graph {
    h: [Ivl; 3],
    up: bool,
    grad: (Ivl, Ivl),
}

/// Surface `s` over the uv box `bx` as a graph over the plane of `frame` ([`Graph`]); `None`
/// where that is not proved.
///
/// Over the whole box first: the plane's coordinates are a chart where the enclosure of
/// their Jacobian over the box holds no singular matrix
/// ([`general::height_hessian_over`]), and `S_u x S_v` keeps one side of the plane. A
/// parametrization whose speeds change several times over across the box (the G2 corner's
/// fill, row `PF2850`: `S_u . e1` from 0.67 to 1.88 on a box 0.4 by 0.9) holds a singular
/// matrix in that enclosure, though the face is a graph there. The box is then read in
/// pieces ([`graph_pieces`]).
///
/// Either read of the box is kept only where `covers` proves the plane's convex polygon `K`
/// the ball needs lies inside the image of the box ([`covers`], row `PF2923`): the box's
/// boundary is mapped off `K`, and the box holds `foot`. Without that, a box cut to the
/// face's uv box at `V` (2903's corner patches) may map onto less than `K`, and a segment
/// between two points of the ball need not lie over the graph. Where the box is not read,
/// or does not cover `K`, the face's own parameters near the ball are read (`near`,
/// [`graph_domain`], grown once by the growth [`domain_growth`] chooses from `K`).
///
/// The box's graph does not depend on `K`: it is read once into `boxed` and kept for every
/// `K` the ball reads (row `PF2944`, review chart-review-5 N2), and only where `covers`
/// holds for the box, the cheaper test once `K`'s cells are read.
/// perf: `covers` reads the face's cells near the ball ([`near_cells`]) for every face read
/// over the box, and one enclosure per piece of the box's boundary (row `PF2923`); the
/// domain path only where the box is not read or does not cover `K`.
fn graph_over(
    s: &Surface,
    bx: Extent2d,
    foot: Point2,
    frame: [Vec3; 3],
    boxed: &std::cell::OnceCell<Option<Graph>>,
    covers: impl Fn(&[Point2]) -> bool,
    near: impl Fn() -> Option<Vec<Point2>>,
) -> Option<Graph> {
    let holds_foot =
        (bx.x_min()..=bx.x_max()).contains(&foot.x) && (bx.y_min()..=bx.y_max()).contains(&foot.y);
    (holds_foot && covers(&corners_of(bx)))
        .then(|| {
            *boxed.get_or_init(|| {
                graph_whole(s, bx, frame).or_else(|| graph_pieces(s, bx, &corners_of(bx), frame))
            })
        })
        .flatten()
        .or_else(|| {
            let domain = near()?;
            let whole = span(&domain)?;
            // Over the polygon's least box at once first: a chart there ([`graph_whole`],
            // its Jacobian's enclosure holds no singular matrix) is one to one over the
            // whole (convex) box, so over the polygon too (row `PF2923`).
            graph_whole(s, whole, frame).or_else(|| graph_pieces(s, whole, &domain, frame))
        })
}

/// [`graph_over`] over the whole box at once.
fn graph_whole(s: &Surface, bx: Extent2d, frame: [Vec3; 3]) -> Option<Graph> {
    let [e1, e2, n] = frame.map(iv);
    let h = general::height_hessian_over(s, bx, frame)?;
    let j = s.jet1_over(bx)?;
    let nn = j.su.cross(j.sv);
    let along = nn.dot(n);
    if !(along.lo > 0.0 || along.hi < 0.0) {
        return None;
    }
    // grad h = -(N . e1, N . e2) / (N . n), whichever way N points.
    let grad = (
        Ivl::from(0.0) - nn.dot(e1) / along,
        Ivl::from(0.0) - nn.dot(e2) / along,
    );
    Some(Graph {
        h,
        up: along.lo > 0.0,
        grad,
    })
}

/// How many uv pieces [`graph_pieces`] and [`one_to_one`] read at most, each: a choice of
/// method (each piece is proved by its own enclosures; more pieces only prove more boxes).
const GRAPH_PIECES: usize = 256;

/// How many sectors of directions in uv [`one_to_one`] proves the chords over: a choice of
/// method, as [`GRAPH_PIECES`].
const CHORD_SECTORS: usize = 16;

/// Halves `p` into its four quarters; `None` where one is not a box.
fn quarters(p: Extent2d) -> Option<[Extent2d; 4]> {
    let (u0, u1, v0, v1) = (p.x_min(), p.x_max(), p.y_min(), p.y_max());
    let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    Some([
        Extent2d::from_bounds(u0, v0, um, vm)?,
        Extent2d::from_bounds(um, v0, u1, vm)?,
        Extent2d::from_bounds(u0, vm, um, v1)?,
        Extent2d::from_bounds(um, vm, u1, v1)?,
    ])
}

/// [`graph_over`] over pieces of the box that meet `near`, a convex polygon in uv holding
/// every parameter of the face the ball needs (its points within the reach, [`near_cells`]):
/// [`one_to_one`] proves the plane's coordinates take no two points of `near` to one, then
/// the Hessian and gradient are the hulls of the pieces' own ([`graph_whole`]), the box
/// halved where a piece is not read, up to [`GRAPH_PIECES`] pieces. A piece that misses
/// `near` is left out: it holds no point the ball needs. `near` is a polygon, not the box,
/// because a surface's parameters past the face's trim may fold (the G2 corner's fill,
/// row `PF2850`: below its corner, outside the face and 0.3 from the vertex, `S_u x S_v`
/// turns over), and the face's corner is convex there, so the polygon passes it by.
fn graph_pieces(s: &Surface, bx: Extent2d, near: &[Point2], frame: [Vec3; 3]) -> Option<Graph> {
    if near.is_empty() || !one_to_one(s, bx, near, frame) {
        return None;
    }
    let mut todo = vec![bx];
    let mut done: Option<Graph> = None;
    let mut pieces = 1;
    while let Some(p) = todo.pop() {
        if !meets(near, p) {
            continue;
        }
        match (graph_whole(s, p, frame), &mut done) {
            (Some(g), None) => done = Some(g),
            (Some(g), Some(all)) => {
                if g.up != all.up {
                    return None;
                }
                let ([a0, a1, a2], [g0, g1, g2]) = (all.h, g.h);
                all.h = [hull(a0, g0), hull(a1, g1), hull(a2, g2)];
                all.grad = (hull(all.grad.0, g.grad.0), hull(all.grad.1, g.grad.1));
            }
            (None, _) => {
                pieces += 3;
                if pieces > GRAPH_PIECES {
                    return None;
                }
                todo.extend(quarters(p)?);
            }
        }
    }
    done
}

/// Whether the plane's coordinates `P(u) = (S(u) . e1, S(u) . e2)` of surface `s` take no
/// two points of the convex polygon `near` (within the uv box `bx`) to one (`frame` is
/// `[e1, e2, n]`).
///
/// For `p != q` of the (convex) polygon, the segment between them lies in it, and
/// `P(p) - P(q) = |p - q| integral of J(u) w`, with `J` the coordinates' Jacobian along the
/// segment and `w` the unit direction from `q` to `p`.
/// The directions are cut into [`CHORD_SECTORS`] sectors of the half turn (`w` and `-w`
/// give one chord); a direction of a sector is a positive multiple of a point of the
/// segment between its two edges. For each sector one direction `c` of the plane is taken
/// (the image `J w` at the box's middle and the sector's middle), and `c . J(u) w` is proved
/// positive over every piece of the box that meets `near`, for the whole sector. Then
/// `c . (P(p) - P(q)) > 0` for every chord in the sector, so `P(p) != P(q)`.
///
/// Unlike one matrix taken for every direction (the inverse of the middle's Jacobian, whose
/// product with `J` needs a positive definite symmetric part), a direction per sector holds
/// where the parametrization nearly folds one way at one spot (the G2 corner's fill, row
/// `PF2850`: its coordinates' Jacobian has determinant 0.09 at a point where elsewhere it
/// is 0.75).
/// perf: each piece's first-order enclosure is read once for every sector not yet proved
/// over it, up to [`CHORD_SECTORS`] times [`GRAPH_PIECES`] pieces, only for a box the
/// whole-box proof could not read.
fn one_to_one(s: &Surface, bx: Extent2d, near: &[Point2], frame: [Vec3; 3]) -> bool {
    let [e1, e2, _] = frame.map(iv);
    let image = |j: &scx_surface::patch::Jet1, w: [Ivl; 2]| {
        let (j11, j12, j21, j22) = (j.su.dot(e1), j.sv.dot(e1), j.su.dot(e2), j.sv.dot(e2));
        [j11 * w[0] + j12 * w[1], j21 * w[0] + j22 * w[1]]
    };
    let mid = bx.mid();
    let Some(j0) = Extent2d::from_bounds(mid.x, mid.y, mid.x, mid.y).and_then(|m| s.jet1_over(m))
    else {
        return false;
    };
    // The half turn's two ends exactly opposite (`-w` for each `w` at the start), so the
    // sectors with their negatives cover every direction; a sector's end edge is its next
    // one's start edge, the same bits.
    let edge = |k: usize| match k {
        0 => [1.0, 0.0],
        CHORD_SECTORS => [-1.0, 0.0],
        _ => {
            let t = std::f64::consts::PI * (k as f64) / (CHORD_SECTORS as f64);
            [fmath::cos(t), fmath::sin(t)]
        }
    };
    // Each sector's directions `w` (`a + t (b - a)` for `t` in [0, 1]) and its `c`.
    let sectors: Vec<([Ivl; 2], [Ivl; 2])> = (0..CHORD_SECTORS)
        .map(|k| {
            let ([ax, ay], [bx_, by]) = (edge(k), edge(k + 1));
            let t = Ivl::new(0.0, 1.0);
            let along = |a: f64, b: f64| Ivl::from(a) + t * (Ivl::from(b) - Ivl::from(a));
            let wm = [0.5 * (ax + bx_), 0.5 * (ay + by)].map(Ivl::from);
            let c = image(&j0, wm).map(|x| Ivl::from(x.mid()));
            ([along(ax, bx_), along(ay, by)], c)
        })
        .collect();
    // Each piece is read once for the sectors not yet proved over it.
    let all: Vec<usize> = (0..CHORD_SECTORS).collect();
    let mut todo = vec![(bx, all)];
    let mut pieces = 1;
    while let Some((p, open)) = todo.pop() {
        if !meets(near, p) {
            continue;
        }
        let Some(j) = s.jet1_over(p) else {
            return false;
        };
        let left: Vec<usize> = open
            .into_iter()
            .filter(|&k| {
                sectors.get(k).is_none_or(|&(w, [c0, c1])| {
                    let [i0, i1] = image(&j, w);
                    (c0 * i0 + c1 * i1).lo <= 0.0
                })
            })
            .collect();
        if left.is_empty() {
            continue;
        }
        pieces += 4;
        if pieces > GRAPH_PIECES * CHORD_SECTORS {
            return false;
        }
        let Some(q) = quarters(p) else {
            return false;
        };
        todo.extend(q.map(|q| (q, left.clone())));
    }
    true
}

/// The growth [`domain_growth`] adds past what `K` asks, and gives where `K` asks none, in
/// cells of [`near_cells`]'s finest size: a choice of method, as [`NEAR_CELL_HALVINGS`] (what
/// the grown polygon covers is proved of its boundary, not assumed).
const LEAST_GROWTH: f64 = 2.0;

/// How many points of each side of `U0` [`domain_growth`] reads: a choice of method, as
/// [`LEAST_GROWTH`].
const GROWTH_SAMPLES: usize = 8;

/// The most growth [`domain_growth`] gives, in cells of [`near_cells`]'s finest size (the
/// longer side of a cell, rows `PF3031`, `PF3033`): past it the ball is left open on the
/// domain path (row `PF2944`). A choice of method, as [`LEAST_GROWTH`]: eight times the chart
/// box's longer side (a cell is `2^-7` of it), twice the
/// most any ball over the scx-check and scx-offset tests asked on 12-11 (512 cells, one ball);
/// a ball past it is only left open, never decided.
const MOST_GROWTH: f64 = 1024.0;

/// How far [`graph_domain`] grows the face's cells, in cells of [`near_cells`]'s finest size
/// (each `cell` wide in `u` and `v`; counted in the longer of the two sides), chosen once from
/// the geometry before anything is proved
/// (row `PF2923`): the polygon's boundary must map off `K`, and `K`, a convex hull, reaches
/// past the image of a face whose trim or domain end bends away from it (1207's V15: the
/// strip's end `v = 1` bends off the face, and `K` holds a lens up to 0.14 wide past it).
/// For each point `q` read along the sides of the cells' hull `U0` ([`GROWTH_SAMPLES`] a
/// side) whose image `P(q)` lies in `K`, the distance from `P(q)` to `K`'s boundary over
/// `sigma` is about how far in uv `q` must move for its image to leave `K`. `sigma` is the
/// least singular value of `P`'s Jacobian at one point, the middle of `U0`'s box: an
/// estimate of how much `P` stretches near there, not a bound on its stretch over `U`
/// (review chart-review-5 N3). Being the least singular value, it bounds the stretch along
/// `u` and along `v` alike from below, so one uv distance moves `q` far enough along either
/// axis (rows `PF3031`, `PF3033`: on a face whose cells are far longer one way, a torus round
/// beside a notch at 1e-7 by 1e-4 in uv or a fill patch's corner 15 times longer in `u`, the
/// distance counted in the shorter side and grown in cells of each side grew `U` past where
/// the face's continuation is a graph, or past [`MOST_GROWTH`], and the corner's ball was
/// left open). The growth is the largest such distance, in cells of the longer side, plus
/// [`LEAST_GROWTH`] so the boundary clears `K` (the least growth alone where the Jacobian
/// is not read or is singular; a point whose `P` is not read adds nothing). A choice of
/// method, not a bound: too little leaves the boundary's image on `K` and `covers` fails;
/// too much reaches where the surface is not proved one to one (the G2 corner's fill, row
/// `PF2850`); either way nothing unproved is claimed.
///
/// `None`, so the ball is left open on this path, past [`MOST_GROWTH`] (row `PF2944`,
/// review chart-review-5 N1): a Jacobian near singular at `U0`'s middle would otherwise ask
/// for a `U` many periods or many charts wide, read piece by piece before its proof fails.
/// perf: one point enclosure per point read and one first-order enclosure.
fn domain_growth(
    s: &Surface,
    u0: &[Point2],
    k: &[Point2],
    cell: (f64, f64),
    v: Point3,
    [e1, e2]: [Vec3; 2],
) -> Option<f64> {
    let Some(j) = span(u0)
        .and_then(|b| Extent2d::from_bounds(b.mid().x, b.mid().y, b.mid().x, b.mid().y))
        .and_then(|m| s.jet1_over(m))
    else {
        return Some(LEAST_GROWTH);
    };
    let (su, sv) = (j.su.map(Ivl::mid), j.sv.map(Ivl::mid));
    let (a, b, c, d) = (su.dot(e1), sv.dot(e1), su.dot(e2), sv.dot(e2));
    // The least singular value of [[a, b], [c, d]]: |det| over the larger one.
    let frob = a * a + b * b + c * c + d * d;
    let det = (a * d - b * c).abs();
    let larger = (0.5 * (frob + ((frob * frob - 4.0 * det * det).max(0.0)).sqrt())).sqrt();
    let sigma = det / larger;
    if !(sigma.is_finite() && sigma > 0.0) {
        return Some(LEAST_GROWTH);
    }
    let mut most = 0.0_f64;
    let along = u0.iter().enumerate().flat_map(|(i, &p)| {
        let q = u0.get((i + 1) % u0.len()).copied().unwrap_or(p);
        (0..GROWTH_SAMPLES).map(move |t| {
            #[allow(clippy::cast_precision_loss)]
            let t = t as f64 / GROWTH_SAMPLES as f64;
            Point2::new(p.x + t * (q.x - p.x), p.y + t * (q.y - p.y))
        })
    });
    for q in along {
        let Some((x, y)) = plane_at(s, q, v, [e1, e2]) else {
            continue;
        };
        let pq = Point2::new(x.mid(), y.mid());
        if !inside(k, pq) {
            continue;
        }
        let n = k.len();
        let to_edge = (0..n)
            .filter_map(|i| {
                let (a, b) = (k.get(i)?, k.get((i + 1) % n)?);
                let (dx, dy) = (b.x - a.x, b.y - a.y);
                Some((dx * (pq.y - a.y) - dy * (pq.x - a.x)) / fmath::hypot(dx, dy))
            })
            .fold(f64::INFINITY, f64::min);
        most = most.max(to_edge);
    }
    let growth = most / sigma / cell.0.max(cell.1);
    if !growth.is_finite() {
        return Some(LEAST_GROWTH);
    }
    let growth = growth + LEAST_GROWTH;
    (growth <= MOST_GROWTH).then_some(growth)
}

/// The plane's coordinates `P(u) = ((S(u) - v) . e1, (S(u) - v) . e2)` of surface `s` over
/// a uv box, enclosed; `None` where `s` is not enclosed there.
fn plane_of(s: &Surface, cell: Extent2d, v: Point3, frame: [Vec3; 2]) -> Option<Extent2d> {
    plane_box(s.box_over(cell)?, v, frame)
}

/// The plane's coordinates `P` ([`plane_of`]) of every point of the box of space `b`, enclosed.
fn plane_box(b: Extent3d, v: Point3, [e1, e2]: [Vec3; 2]) -> Option<Extent2d> {
    let at = |e: Vec3| {
        (Ivl::new(b.x_min(), b.x_max()) - Ivl::from(v.x)) * Ivl::from(e.x)
            + (Ivl::new(b.y_min(), b.y_max()) - Ivl::from(v.y)) * Ivl::from(e.y)
            + (Ivl::new(b.z_min(), b.z_max()) - Ivl::from(v.z)) * Ivl::from(e.z)
    };
    let (x, y) = (at(e1), at(e2));
    Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)
}

/// Points of the plane whose convex hull holds `P` ([`plane_of`]) of the uv box `cell`
/// (row `PF2923`): `P` at the cell's four corners, each enclosed and widened each way by
/// `rho = (h_u / 4) w_u + (h_v / 4) w_v`, with `h` the cell's sides and `w` the width of the
/// coordinate's first partial over the cell, enclosed. `P` over the cell is within `rho` of
/// its bilinear interpolant through the corners, which is a convex combination of them: along
/// a segment of length `h` a function lies within `(h / 4) w` of its chord where its
/// derivative stays within an interval `[a, a + w]` of width `w` (the chord's slope is in
/// that interval too, so the difference `F` vanishes at both ends with `F'` in `[a', a' + w]`,
/// `a' <= 0 <= a' + w`, and `|F| <= (a' + w)(-a') h / w <= h w / 4`; review chart-review-4),
/// and the bilinear interpolant is the chord along `u` of the chords along `v`. The
/// mean-value form holds across a knot line where the surface is only continuous
/// ([`Surface::jet1_over`]). On a small cell this is tighter than the box of space read
/// along the plane's axes ([`plane_of`]), which reaches past a skewed cell's image by up to
/// its corners; that box's corners are taken where the partials are not enclosed. `at`
/// encloses `P` at a corner (shared by the cells meeting there).
fn plane_points(
    s: &Surface,
    cell: Extent2d,
    v: Point3,
    [e1, e2]: [Vec3; 2],
    mut at: impl FnMut(Point2) -> Option<(Ivl, Ivl)>,
) -> Option<Vec<Point2>> {
    let iv = |e: Vec3| Vec3::new(Ivl::from(e.x), Ivl::from(e.y), Ivl::from(e.z));
    let (ie1, ie2) = (iv(e1), iv(e2));
    let mut read = || -> Option<Vec<Point2>> {
        let j = s.jet1_over(cell)?;
        let (hu, hv) = (
            Ivl::from(cell.x_max()) - Ivl::from(cell.x_min()),
            Ivl::from(cell.y_max()) - Ivl::from(cell.y_min()),
        );
        let width = |x: Ivl| Ivl::from(x.hi) - Ivl::from(x.lo);
        let rho =
            |e: Vec3<Ivl>| (hu * width(j.su.dot(e)) + hv * width(j.sv.dot(e))) * Ivl::from(0.25);
        let (rx, ry) = (rho(ie1).hi, rho(ie2).hi);
        let mut out = Vec::with_capacity(16);
        for c in corners_of(cell) {
            let (x, y) = at(c)?;
            let (x, y) = (x + Ivl::new(-rx, rx), y + Ivl::new(-ry, ry));
            let b = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?;
            out.extend(corners_of(b));
        }
        out.iter()
            .all(|p| p.x.is_finite() && p.y.is_finite())
            .then_some(out)
    };
    read().or_else(|| Some(corners_of(plane_of(s, cell, v, [e1, e2])?).to_vec()))
}

/// `P` ([`plane_of`]) at the uv point `c`, enclosed: on a NURBS surface its point alone
/// ([`NurbsSurface::point_over`](scx_nurbs_surface::NurbsSurface::point_over), the piece
/// above at a knot, where the pieces meet), elsewhere its first-order enclosure's.
/// perf: a NURBS surface's point without its partials or a Bernstein form of its piece.
fn plane_at(s: &Surface, c: Point2, v: Point3, [e1, e2]: [Vec3; 2]) -> Option<(Ivl, Ivl)> {
    let iv = |e: Vec3| Vec3::new(Ivl::from(e.x), Ivl::from(e.y), Ivl::from(e.z));
    let p = match s {
        Surface::Nurbs(n) => {
            let [x, y, z] = n.point_over([Ivl::from(c.x), Ivl::from(c.y)], [Approach::Above; 2]);
            [x, y, z]
                .iter()
                .all(|t| t.lo.is_finite() && t.hi.is_finite())
                .then(|| Vec3::new(x, y, z))?
        }
        _ => s.jet1_over(Extent2d::from_bounds(c.x, c.y, c.x, c.y)?)?.p,
    };
    let d = p - iv(Vec3::new(v.x, v.y, v.z));
    Some((d.dot(iv(e1)), d.dot(iv(e2))))
}

/// How many cells' plane points [`plane_hull`] adds before it takes the hull again: a choice
/// of method (a cell is skipped only where its image lies inside a hull of points `K` holds,
/// whichever hull that is).
const HULL_BATCH: usize = 16;

/// The convex polygon `K` of the plane a ball needs a face's graph over ([`graph_domain`]):
/// a convex polygon holding the square of half-width `about` about `V`'s projection and `P`
/// of every point of the cells of `cells` (every parameter of the face's part of the ball
/// and of its points up to twice the allowance past it, [`near_cells`], each with its image's
/// box of space where enclosed) within the disc `disc` (centre and radius) where given;
/// `None` where a cell is not enclosed or the hull is not a polygon.
///
/// `K` is the convex hull of the square and of the plane points ([`plane_points`]) of the
/// cells not skipped, those of a cell reaching past the disc cut to it ([`clip_to_disc`]):
/// `P` of the face's points within the reach of the foot lies in the disc of that radius
/// about `P` of the foot, so a cell crossing the reach's sphere adds no more than that disc
/// holds. The cells are read outermost first (by their image's plane box,
/// [`plane_box`], whose corners reach furthest from `V`'s projection), and a cell whose
/// plane box lies inside the hull of the points read so far is skipped: `P` of the cell lies
/// in its plane box, so in that hull, a subset of `K` (row `PF2923`). `K` is then no wider
/// than the hull of every cell's plane points.
/// perf: one first-order enclosure per cell not skipped, and one per corner of those, shared
/// by the cells meeting there; the containment test against the last hull taken for every
/// cell.
fn plane_hull(
    s: &Surface,
    cells: &[(Extent2d, Option<Extent3d>)],
    v: Point3,
    frame: [Vec3; 2],
    about: f64,
    disc: Option<(Point2, f64)>,
) -> Option<Vec<Point2>> {
    let mut order: Vec<(f64, Extent2d, Option<Extent2d>)> = cells
        .iter()
        .map(|&(cell, img)| {
            let boxed = img.and_then(|b| plane_box(b, v, frame));
            let far = boxed.map_or(f64::INFINITY, |b| {
                corners_of(b)
                    .iter()
                    .map(|q| q.x.abs().max(q.y.abs()))
                    .fold(0.0, f64::max)
            });
            (far, cell, boxed)
        })
        .collect();
    order.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut onto = corners_of(Extent2d::from_bounds(-about, -about, about, about)?).to_vec();
    let mut hull = convex_hull(onto.iter().copied());
    // perf: one enclosure per corner, shared by the cells meeting there
    let mut seen: std::collections::HashMap<(u64, u64), Option<(Ivl, Ivl)>> =
        std::collections::HashMap::new();
    let mut fresh = 0;
    for (_, cell, boxed) in order {
        if boxed.is_some_and(|b| corners_of(b).iter().all(|&q| inside(&hull, q))) {
            continue;
        }
        let at = |q: Point2| {
            *seen
                .entry((q.x.to_bits(), q.y.to_bits()))
                .or_insert_with(|| plane_at(s, q, v, frame))
        };
        let points = plane_points(s, cell, v, frame, at)?;
        match disc {
            Some((centre, r)) if points.iter().any(|q| (*q - centre).length() > r) => {
                onto.extend(clip_to_disc(&convex_hull(points.into_iter()), centre, r));
            }
            _ => onto.extend(points),
        }
        fresh += 1;
        if fresh == HULL_BATCH {
            hull = convex_hull(onto.drain(..));
            onto.clone_from(&hull);
            fresh = 0;
        }
    }
    let k = convex_hull(onto.into_iter());
    (k.len() >= 3).then_some(k)
}

/// How many sides the polygon [`clip_to_disc`] circumscribes a disc by: a choice of method
/// (the polygon holds the disc whatever the count; more sides only fit it closer).
const DISC_SIDES: u32 = 32;

/// The convex polygon `poly` (counter-clockwise) cut to a convex polygon holding the disc
/// of radius `r` about `centre` (regular, [`DISC_SIDES`] sides, circumscribed, widened by
/// `1e-9` for the rounding of its corners): a polygon holding every point of `poly` in the
/// disc (Sutherland and Hodgman's clip, one side at a time); empty where none is. A cut
/// point is rounded by a few units in the last place of the coordinates, under the margin
/// [`meets`] reads `K` with.
fn clip_to_disc(poly: &[Point2], centre: Point2, r: f64) -> Vec<Point2> {
    let n = f64::from(DISC_SIDES);
    let reach = r / fmath::cos(core::f64::consts::PI / n) * (1.0 + 1e-9);
    let corner = |k: u32| {
        let t = core::f64::consts::TAU * f64::from(k) / n;
        Point2::new(
            centre.x + reach * fmath::cos(t),
            centre.y + reach * fmath::sin(t),
        )
    };
    let mut out: Vec<Point2> = poly.to_vec();
    for k in 0..DISC_SIDES {
        let (a, b) = (corner(k), corner(k + 1));
        // Left of the side `a -> b` is the disc's side.
        let side = |q: Point2| (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x);
        let mut next = Vec::with_capacity(out.len() + 2);
        for (i, &p) in out.iter().enumerate() {
            let Some(&q) = out.get((i + 1) % out.len()) else {
                break;
            };
            let (sp, sq) = (side(p), side(q));
            if sp >= 0.0 {
                next.push(p);
            }
            if (sp >= 0.0) != (sq >= 0.0) {
                let t = sp / (sp - sq);
                next.push(Point2::new(p.x + t * (q.x - p.x), p.y + t * (q.y - p.y)));
            }
        }
        out = next;
        if out.is_empty() {
            break;
        }
    }
    out
}

/// Whether `q` lies strictly inside the convex polygon `poly` (counter-clockwise, at least
/// three points), by more than a margin of rounding on every edge (`1e-9` of the polygon's
/// span, as [`meets`]): a point this does not prove inside is read as outside.
fn inside(poly: &[Point2], q: Point2) -> bool {
    if poly.len() < 3 || !(q.x.is_finite() && q.y.is_finite()) {
        return false;
    }
    let (mut x0, mut y0, mut x1, mut y1) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    for p in poly {
        (x0, y0, x1, y1) = (x0.min(p.x), y0.min(p.y), x1.max(p.x), y1.max(p.y));
    }
    let margin = 1e-9 * ((x1 - x0) + (y1 - y0));
    let n = poly.len();
    (0..n).all(|i| {
        let (Some(&a), Some(&b)) = (poly.get(i), poly.get((i + 1) % n)) else {
            return false;
        };
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        (dx * (q.y - a.y) - dy * (q.x - a.x)) > margin * fmath::hypot(dx, dy)
    })
}

/// Whether `P` ([`plane_of`]) of each piece of the boundary of the convex polygon `u` is
/// proved off the convex polygon `k` (pieces halved up to [`GRAPH_PIECES`] in all). With `P`
/// one to one on `u`, `P(u)` is the closed region bounded by `P(boundary of u)`; a connected
/// `k` that misses that boundary and holds `P` of a point of `u` lies inside `P(u)`
/// ([`graph_domain`], review chart-review-2 F3).
/// perf: one enclosure per boundary piece.
fn covers(s: &Surface, u: &[Point2], k: &[Point2], v: Point3, frame: [Vec3; 2]) -> bool {
    if u.len() < 3 || k.len() < 3 {
        return false;
    }
    let mut pieces = 0;
    for (i, &p) in u.iter().enumerate() {
        let Some(&q) = u.get((i + 1) % u.len()) else {
            return false;
        };
        let pad =
            8.0 * f64::EPSILON * (1.0 + p.x.abs().max(p.y.abs()).max(q.x.abs()).max(q.y.abs()));
        let at = |t: f64| Point2::new(p.x + t * (q.x - p.x), p.y + t * (q.y - p.y));
        let mut todo = vec![(0.0, 1.0)];
        while let Some((t0, t1)) = todo.pop() {
            let (a, b) = (at(t0), at(t1));
            let Some(img) = Extent2d::from_bounds(
                a.x.min(b.x) - pad,
                a.y.min(b.y) - pad,
                a.x.max(b.x) + pad,
                a.y.max(b.y) + pad,
            )
            .and_then(|piece| plane_of(s, piece, v, frame)) else {
                return false;
            };
            if meets(k, img) {
                pieces += 1;
                if pieces > GRAPH_PIECES {
                    return false;
                }
                let tm = 0.5 * (t0 + t1);
                todo.extend([(t0, tm), (tm, t1)]);
            }
        }
    }
    true
}

/// A convex polygon of parameters of the face's surface over which, once [`one_to_one`] (or
/// [`graph_whole`] over its least box) proves the plane's coordinates
/// `P(u) = ((S(u) - v) . e1, (S(u) - v) . e2)` take no two of its points to one,
/// the surface is a graph over a convex polygon `K` of the plane (row `PF2850`, review
/// chart-review-1 F3); `None` where that is not proved.
///
/// `K` is [`plane_hull`] of `cells` (every parameter of the face's part of the ball and of
/// its points up to twice the allowance past it, [`near_cells`]). The polygon `U` given is
/// the convex hull of the cells grown each way by the cells `growth` chooses once, up front,
/// from the hull `U0` of the cells and `foot` ([`domain_growth`]), and of `foot`; `covers`
/// proves `P` of each piece of its boundary off `K` ([`covers`]). The cells are grown past
/// the surface's domain where they end on it (a face whose foot is a patch's corner, 2903's
/// corner patches; row `PF2923`): each enclosure there reads one continuation of the face's
/// surface, the same in its box, first-order and second-order enclosures: an analytic kind's
/// own formulas, a NURBS surface's end span's polynomial past a bounded end, and a periodic
/// direction taken into its period ([`Surface::box_over`], [`Surface::jet1_over`]; review
/// chart-review-4 F3). A procedural surface has no first-order enclosure, so it is not
/// proved there. That continuation is a smooth surface that is the face's own surface over
/// the domain, so the face's points are points of its graph, and the segments between them
/// lie over that graph as they do over the face's own. With `P` one
/// to one on `U`, `P(U)` is the closed region bounded by `P(boundary of U)`; `K` is connected, misses that boundary and holds `P(foot)` (within
/// `about` of `V`'s projection), so `K` lies inside `P(U)`. Over `K` the face is then a graph
/// of the surface over a convex domain: every segment between two of its points (points of
/// the face in the ball, the apexes, the tangency and the inner disc within `about` of `V`)
/// lies over it, as the mean value and Taylor arguments downstream read them. Over `P(U)`
/// alone, which ends near the face's trims, two such points may have no segment between them
/// over both faces.
/// perf: only where [`near_cells`] is read; one enclosure per boundary piece.
fn graph_domain(
    bx: Extent2d,
    cells: &[(Extent2d, Option<Extent3d>)],
    foot: Point2,
    growth: impl FnOnce(&[Point2], (f64, f64)) -> Option<f64>,
    covers: impl Fn(&[Point2]) -> bool,
) -> Option<Vec<Point2>> {
    let finest = 1.0 / f64::from(1_u32 << NEAR_CELL_HALVINGS);
    let cell = (
        finest * (bx.x_max() - bx.x_min()),
        finest * (bx.y_max() - bx.y_min()),
    );
    let u0 = convex_hull(
        cells
            .iter()
            .flat_map(|&(c, _)| corners_of(c))
            .chain(std::iter::once(foot)),
    );
    let growth = growth(&u0, cell)?;
    // The distance [`domain_growth`] chose, one uv length on both axes, and the least growth
    // in each axis's own cells (rows `PF3031`, `PF3033`).
    // perf: on long cells the domain now holds where it did not, so more balls are proved
    // and their holes cut; rig booleans/4431 +1.61% (92.95e9 -> 94.45e9 instructions),
    // docs/research/88 "check-undecided-1 slice 1".
    let along = (growth - LEAST_GROWTH).max(0.0) * cell.0.max(cell.1);
    let (gu, gv) = (along + LEAST_GROWTH * cell.0, along + LEAST_GROWTH * cell.1);
    let grow = |c: Extent2d| {
        Extent2d::from_bounds(
            c.x_min() - gu,
            c.y_min() - gv,
            c.x_max() + gu,
            c.y_max() + gv,
        )
    };
    let mut grown = Vec::with_capacity(4 * cells.len() + 4);
    for c in cells
        .iter()
        .map(|&(c, _)| c)
        .chain(Extent2d::from_bounds(foot.x, foot.y, foot.x, foot.y))
    {
        grown.extend(corners_of(grow(c)?));
    }
    let u = convex_hull(grown.into_iter());
    covers(&u).then_some(u)
}

/// The least uv box holding `poly`; `None` for no points.
fn span(poly: &[Point2]) -> Option<Extent2d> {
    let (mut x0, mut y0, mut x1, mut y1) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    for p in poly {
        (x0, y0, x1, y1) = (x0.min(p.x), y0.min(p.y), x1.max(p.x), y1.max(p.y));
    }
    Extent2d::from_bounds(x0, y0, x1, y1)
}

/// How many times [`near_cells`] halves a box each way at most: a choice of method, as
/// [`NEAR_HALVINGS`] (each cell left out is proved past the ball or outside the face).
const NEAR_CELL_HALVINGS: u32 = 7;

/// How many times [`near_cells`] halves a box each way for the first `K` a ball reads
/// ([`local`]), up to [`NEAR_CELL_HALVINGS`] only where no graph is proved over that one: a
/// choice of method (each `K` holds `P` of every cell it is read from, a coarser one is only
/// wider).
const NEAR_FIRST_HALVINGS: u32 = 5;

/// How many times [`near_cells`] halves a cell the boundary proves inside the face (one
/// crossing the reach's sphere): a choice of method, as [`NEAR_CELL_HALVINGS`] (such a cell
/// is kept whole at this depth, its image cut to the reach's disc by [`plane_hull`]).
const NEAR_WHOLE_HALVINGS: u32 = 5;

/// The cells of `bx` that may hold a point of `region`'s face within `reach` of `c` on
/// `s`: `bx` cut into quarters, again and again (up to `halvings` times), a
/// cell left out where its certified image lies past `reach` of `c` or the face's boundary
/// proves it outside the face ([`Face::side_of_cell`]), kept whole where its image lies
/// within the reach ([`within`]) and the boundary proves it inside the face. As
/// [`near_part`], with the face's region too, and the cells themselves rather than their
/// bounding box. `region` is read only where `s` is the face's own surface, in its own
/// parameters: a surface charted afresh ([`regular_chart`]) has other parameters, where the
/// face's boundary says nothing (review chart-review-1 F1), and is read with `None`.
/// Each cell is given with its image's box ([`Surface::box_over`]) where enclosed.
/// perf: one image enclosure per cell, and the face's boundary read only for a cell not
/// proved past the reach and not inside a cell proved inside the face.
fn near_cells(
    s: &Surface,
    region: Option<Face<'_>>,
    bx: Extent2d,
    c: Point3,
    reach: f64,
    halvings: u32,
) -> Vec<(Extent2d, Option<Extent3d>)> {
    let mut kept = Vec::new();
    // The boundary's enclosures each cell's query works out, kept for the next cells (row
    // PF3710: cells about one point halve the same pieces down the same ranges).
    let mut sides = region.map(Face::cell_sides);
    // Each cell with its depth and whether the boundary proved a cell holding it inside.
    let mut cells = vec![(bx, 0_u32, false)];
    while let Some((cell, depth, held)) = cells.pop() {
        let img = s.box_over(cell);
        let past = img.is_some_and(|img| {
            let ivl = |lo: f64, hi: f64| Ivl::new(lo, hi);
            let b = [
                ivl(img.x_min(), img.x_max()),
                ivl(img.y_min(), img.y_max()),
                ivl(img.z_min(), img.z_max()),
            ];
            box_lower(c, &b) > reach
        });
        if past {
            continue;
        }
        let side = sides.as_mut().filter(|_| !held).map(|s| s.side_of(cell));
        if side == Some(Some(UvSide::Outside)) {
            continue;
        }
        let whole = side.is_none_or(|x| x == Some(UvSide::Inside));
        let inside = held || side == Some(Some(UvSide::Inside));
        // [`within`], on the image already read.
        let inside_reach = || {
            img.is_some_and(|b| b.max_distance_to_point(c) * (1.0 + 8.0 * f64::EPSILON) <= reach)
        };
        let last = if whole {
            NEAR_WHOLE_HALVINGS.min(halvings)
        } else {
            halvings
        };
        if depth >= last || whole && inside_reach() {
            kept.push((cell, img));
            continue;
        }
        match quarters(cell) {
            Some(q) => cells.extend(q.map(|q| (q, depth + 1, inside))),
            None => kept.push((cell, img)),
        }
    }
    kept
}

/// The face whose boundary [`near_cells`] reads, where its surface is read on its own
/// parameters (`chart` `None`); `None` on a surface charted afresh ([`regular_chart`]),
/// whose parameters are not the face's (review chart-review-1 F1).
fn own_region<'f>(face: Face<'f>, chart: Option<&Surface>) -> Option<Face<'f>> {
    chart.is_none().then_some(face)
}

/// The four corners of `cell`.
fn corners_of(cell: Extent2d) -> [Point2; 4] {
    let (lo, hi) = (cell.min(), cell.max());
    [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)]
}

/// The convex hull of `points`, counter-clockwise (Andrew's monotone chain); a point on an
/// edge's line, as the rounded cross product reads it, is left out, which [`meets`]'s
/// margin covers.
fn convex_hull(points: impl Iterator<Item = Point2>) -> Vec<Point2> {
    let mut p: Vec<Point2> = points.collect();
    p.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    p.dedup();
    if p.len() < 3 {
        return p;
    }
    let mut lower = half_hull(p.iter().copied());
    let mut upper = half_hull(p.iter().rev().copied());
    lower.pop();
    upper.pop();
    lower.append(&mut upper);
    lower
}

/// One chain of [`convex_hull`]: the points (sorted) kept where each turns left.
fn half_hull(points: impl Iterator<Item = Point2>) -> Vec<Point2> {
    let turn =
        |o: Point2, a: Point2, b: Point2| (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
    let mut h: Vec<Point2> = Vec::new();
    for q in points {
        while let [.., a, b] = h[..] {
            if turn(a, b, q) > 0.0 {
                break;
            }
            h.pop();
        }
        h.push(q);
    }
    h
}

/// Whether the uv box `cell` may meet the convex polygon `poly` (counter-clockwise): `false`
/// only where an edge of the polygon, or a side of the box, separates them by more than a
/// margin of rounding (`1e-9` of the polygon's span).
fn meets(poly: &[Point2], cell: Extent2d) -> bool {
    let (lo, hi) = (cell.min(), cell.max());
    let (mut x0, mut y0, mut x1, mut y1) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    for q in poly {
        (x0, y0, x1, y1) = (x0.min(q.x), y0.min(q.y), x1.max(q.x), y1.max(q.y));
    }
    let margin = 1e-9 * ((x1 - x0) + (y1 - y0));
    if x0 > hi.x + margin || x1 < lo.x - margin || y0 > hi.y + margin || y1 < lo.y - margin {
        return false;
    }
    let corners = corners_of(cell);
    let n = poly.len();
    (0..n).all(|i| {
        let (Some(&a), Some(&b)) = (poly.get(i), poly.get((i + 1) % n)) else {
            return true;
        };
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let len = fmath::hypot(dx, dy);
        // The box lies wholly right of the edge (outside the polygon) by more than the margin.
        !corners
            .iter()
            .all(|q| (dx * (q.y - a.y) - dy * (q.x - a.x)) < -margin * len)
    })
}

/// The least interval holding both `a` and `b`.
fn hull(a: Ivl, b: Ivl) -> Ivl {
    Ivl::new(a.lo.min(b.lo), a.hi.max(b.hi))
}

/// The uv box over which face `f`'s surface is read about `foot` for a ball of `reach`
/// (module doc, "The plane"): [`general::ball_box`] cut to the face's own uv box, where
/// every point of the face has its parameters. Chosen up front: the face's points are all
/// the ball needs, and the cut keeps the box off a patch's parameters past its domain
/// (2903's corner patches, whose vertex foot is a domain corner).
/// `own` is the face's uv box ([`Face::uv_box`]); without one the ball's box is read whole.
/// The box is then cut to [`near_part`] about `s(foot)`: the parameters whose image may
/// come within `reach` (row `PF2380`).
fn chart_box(s: &Surface, own: Option<Extent2d>, foot: Point2, reach: f64) -> Option<Extent2d> {
    let bx = general::ball_box(s, foot, reach)?;
    let bx = match own {
        Some(own) => bx.intersect(own)?,
        None => bx,
    };
    near_part(s, bx, s.point(foot), reach)
}

/// How many times [`near_part`] halves a box each way: its cells are at least `2^-4` of the
/// box's sides. A choice of method, not a tolerance: every cell it leaves out is proved
/// past the ball by its own image enclosure, so it widens no bound; it only sets how close
/// to the ball's part the box it gives is (row `PF2380`: corner3's G2 patch proves its
/// chart over each of its box's 16 x 16 cells, not over the box whole).
const NEAR_HALVINGS: u32 = 4;

/// The least uv box holding every parameter of `bx` whose point on `s` may lie within
/// `reach` of `c`: `bx` cut into quarters, again and again ([`NEAR_HALVINGS`] times), a
/// cell left out where its certified image ([`Surface::box_over`]) lies past `reach` of `c`,
/// kept whole where the image lies within it ([`within`]) or the box already holds it, and
/// kept as it is at the last halving. Every point of the surface over `bx` within `reach` of
/// `c` then has its parameters in the box given, so a chart proved over it holds for each
/// (row `PF2380`: the ball's first-order ellipse doubled spans corner3's G2 patch across,
/// where the plane's coordinates are not proved a chart over the box whole though they are
/// over each part of it). `None` where every cell lies past the ball. A cell whose image
/// cannot be enclosed is halved like one that meets the ball's sphere, and kept at the last
/// halving.
// perf: up to four image enclosures per cell the ball's sphere crosses, per halving (row
// PF2380).
fn near_part(s: &Surface, bx: Extent2d, c: Point3, reach: f64) -> Option<Extent2d> {
    let mut kept: Option<Extent2d> = None;
    let mut cells = vec![(bx, 0_u32)];
    while let Some((cell, depth)) = cells.pop() {
        if kept.is_some_and(|k| k.intersect(cell) == Some(cell)) {
            continue;
        }
        let img = s.box_over(cell);
        let past = img.is_some_and(|img| {
            let ivl = |lo: f64, hi: f64| Ivl::new(lo, hi);
            let b = [
                ivl(img.x_min(), img.x_max()),
                ivl(img.y_min(), img.y_max()),
                ivl(img.z_min(), img.z_max()),
            ];
            box_lower(c, &b) > reach
        });
        if past {
            continue;
        }
        if depth >= NEAR_HALVINGS || img.is_some() && within(s, cell, c, reach) {
            kept = Some(kept.map_or(cell, |k| k.union(cell)));
            continue;
        }
        let m = cell.mid();
        let quarters = [
            (cell.x_min(), cell.y_min(), m.x, m.y),
            (m.x, cell.y_min(), cell.x_max(), m.y),
            (cell.x_min(), m.y, m.x, cell.y_max()),
            (m.x, m.y, cell.x_max(), cell.y_max()),
        ];
        for (x0, y0, x1, y1) in quarters {
            if let Some(q) = Extent2d::from_bounds(x0, y0, x1, y1) {
                cells.push((q, depth + 1));
            }
        }
    }
    kept
}

/// A face's height Hessian over the plane `frame` ([`general::height_hessian_over`]),
/// enclosed over its [`chart_box`] about `foot` for `reach`.
fn hessian(
    s: &Surface,
    own: Option<Extent2d>,
    foot: Point2,
    reach: f64,
    frame: [Vec3; 3],
) -> Option<[Ivl; 3]> {
    general::height_hessian_over(s, chart_box(s, own, foot, reach)?, frame)
}

/// A bound on `|grad h|` at `foot` of `s`'s height over the plane `frame` (`h` read along
/// `n`, its gradient `-(N . e1, N . e2) / (N . n)` for `N = S_u x S_v`), enclosed at the
/// foot; `None` where the normal there is not kept off the plane.
fn foot_grad(s: &Surface, foot: Point2, frame: [Vec3; 3]) -> Option<f64> {
    let at = s.jet1_over(Extent2d::from_point(foot)?)?;
    let [e1, e2, n] = frame.map(iv);
    let n0 = at.su.cross(at.sv);
    let along = n0.dot(n);
    if !(along.lo > 0.0 || along.hi < 0.0) {
        return None;
    }
    let (gx, gy) = (n0.dot(e1) / along, n0.dot(e2) / along);
    let g = (gx.mag() * gx.mag() + gy.mag() * gy.mag()).sqrt() * (1.0 + 4.0 * f64::EPSILON);
    g.is_finite().then_some(g)
}

/// A bound on the slope `sqrt(1 + |grad h|^2)` of `s`'s height over the plane `frame` at
/// every point of the surface within `reach` of `s(foot)`, from a centred (mean-value) form
/// about the foot (row `PF2343`). For `u` in the [`chart_box`] about `foot` (convex, so the
/// uv segment from the foot `u0` lies in it), `grad h(u) - grad h(u0)` is the integral of
/// `H A (u - u0)` along that segment, `H` the height's Hessian over the plane and `A` the
/// plane coordinates' Jacobian, both enclosed over the box. With the parameters taken
/// through `D`, the inverse of `A` at the foot (any invertible `D` does), `|A D d| <= s_max
/// |d|` and the mean
/// value theorem row by row gives `|x(u) - x(u0)| >= s_min |d|`, `s_max` and `s_min` bounds
/// on the singular values of every matrix in the enclosure of `A D` (a 2 by 2's from its
/// Frobenius norm and determinant, or within `|A D - I|` of 1, the tighter). The plane displacement is at most `reach` (the
/// projection shortens), so `|grad h(u)| <= |grad h(u0)| + |H| (s_max / s_min) reach`,
/// `|H|` a bound on the symmetric Hessian's eigenvalues. It is read only where the natural
/// extension over the box is past what the band needs: about a tangent vertex the
/// gradient vanishes at the foot and grows with the distance from it, where the box's
/// natural extension holds the gradient's whole range at once. `None` where the box, its
/// partials or the chart cannot be read.
fn centred_slope(
    s: &Surface,
    own: Option<Extent2d>,
    foot: Point2,
    reach: f64,
    frame: [Vec3; 3],
) -> Option<f64> {
    let bx = chart_box(s, own, foot, reach)?;
    let h = general::height_hessian_over(s, bx, frame)?;
    let j = s.jet1_over(bx)?;
    let at = s.jet1_over(Extent2d::from_point(foot)?)?;
    let [e1, e2, n] = frame.map(iv);
    let n0 = at.su.cross(at.sv);
    let along = n0.dot(n);
    if !(along.lo > 0.0 || along.hi < 0.0) {
        return None;
    }
    let (gx, gy) = (n0.dot(e1) / along, n0.dot(e2) / along);
    let g0 = (gx.mag() * gx.mag() + gy.mag() * gy.mag()).sqrt();
    // `D`: the inverse of the plane Jacobian's midpoint at the foot, so that `A D` is near the
    // identity over a small box (any invertible `D` does: it only rescales the parameters).
    let mid = |x: Ivl| 0.5 * (x.lo + x.hi);
    let [p00, p01, p10, p11] = [
        mid(at.su.dot(e1)),
        mid(at.sv.dot(e1)),
        mid(at.su.dot(e2)),
        mid(at.sv.dot(e2)),
    ];
    let pd = p00 * p11 - p01 * p10;
    if !(pd.abs() > 0.0 && pd.is_finite()) {
        return None;
    }
    let [d00, d01, d10, d11] = [p11 / pd, -p01 / pd, -p10 / pd, p00 / pd].map(Ivl::from);
    let [a00, a01, a10, a11] = [j.su.dot(e1), j.sv.dot(e1), j.su.dot(e2), j.sv.dot(e2)];
    let a = [
        a00 * d00 + a01 * d10,
        a00 * d01 + a01 * d11,
        a10 * d00 + a11 * d10,
        a10 * d01 + a11 * d11,
    ];
    let f2 = a.iter().map(|x| x.mag() * x.mag()).sum::<f64>();
    let det = (a[0] * a[3] - a[1] * a[2]).mig();
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    // The 2 by 2's singular values: s^2 = (F^2 +- sqrt(F^4 - 4 det^2)) / 2; the larger grows
    // with F^2 and falls with |det|, and the smaller is |det| over the larger.
    let s_max = (0.5 * (f2 + (f2 * f2 - 4.0 * det * det).max(0.0).sqrt())).sqrt();
    let s_min = det / s_max;
    // Near the identity (`A D = I + E`), Weyl's inequality gives the singular values within
    // `|E|` of 1, `|E|` at most `E`'s Frobenius norm: far tighter where the entries' widths
    // are small, since the determinant's form loses them under a square root.
    let one = Ivl::from(1.0);
    let e = [a[0] - one, a[1], a[2], a[3] - one]
        .iter()
        .map(|x| x.mag() * x.mag())
        .sum::<f64>()
        .sqrt();
    let (s_max, s_min) = if e < 1.0 {
        (s_max.min(1.0 + e), s_min.max(1.0 - e))
    } else {
        (s_max, s_min)
    };
    // The symmetric Hessian's eigenvalues: its mean plus or minus the radius.
    let half = Ivl::from(0.5);
    let mean = ((h[0] + h[2]) * half).mag();
    let rad = ((h[0] - h[2]) * half).mag();
    let h_op = mean + (rad * rad + h[1].mag() * h[1].mag()).sqrt();
    let g = g0 + h_op * (s_max / s_min) * reach;
    let slope = (1.0 + g * g).sqrt() * (1.0 + 16.0 * f64::EPSILON);
    slope.is_finite().then_some(slope)
}

/// How far from the vertex the two faces may stay within `beat` of each other (module doc,
/// "The ball"), read from their heights over the plane `[e1, e2, n]` (the first face's
/// tangent plane at its foot) at their feet: their second-order model there grows as
/// `D(x) = g x + k x^2 / 2` at most along any direction, `g` the second face's slope (the
/// first's is zero) and `k` a bound on the two heights' Hessian difference over the boxes
/// within `beat` of the feet (the larger eigenvalue bounded by the Frobenius norm), so the
/// model parts them by `beat` no closer than `2 beat / (g + sqrt(g^2 + 2 k beat))`: `sqrt(2
/// beat / k)` at a tangent contact, `beat / g` across a plain one; and the larger of the two
/// heights' Hessian magnitudes there, `kappa`. This sizes the ball only;
/// what the ball proves is proved by [`local`] over whatever radius it gets. Infinite where
/// both vanish (the faces osculate); `None` where a height is not a graph at its foot.
fn meet_reach(
    [sa, sb]: [&Surface; 2],
    [oa, ob]: [Option<Extent2d>; 2],
    [fa, fb]: [Point2; 2],
    frame: [Vec3; 3],
    beat: f64,
    [ka, kb]: [Option<f64>; 2],
    both: bool,
) -> Option<(f64, f64)> {
    // A face read by its pole factor (module doc, "A face collapsed to the vertex") sizes
    // with `2 max |c|` in every entry: its height is `c(θ) ρ²` about the pole, sizing only.
    let pole = |k: f64| {
        let x = Ivl::new(-2.0 * k, 2.0 * k);
        [x, x, x]
    };
    let ha = match ka {
        Some(k) => pole(k),
        None => hessian(sa, oa, fa, beat, frame)?,
    };
    let hb = match kb {
        Some(k) => pole(k),
        None => hessian(sb, ob, fb, beat, frame)?,
    };
    let [m0, m1, m2] = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
    let k = (m0.mag() * m0.mag() + 2.0 * m1.mag() * m1.mag() + m2.mag() * m2.mag()).sqrt();
    let [e1, e2, n] = frame;
    let nb = match kb {
        Some(_) => n,
        None => sb.normal(fb, [Approach::Above; 2])?.as_vec(),
    };
    // The difference of the heights' gradients at the feet: the second's alone over the
    // first face's tangent plane, both over the bisector (`both`).
    let g = if both && ka.is_none() {
        let na = sa.normal(fa, [Approach::Above; 2])?.as_vec();
        let grad = |m: Vec3| {
            let c = m.dot(n);
            (m.dot(e1) / c, m.dot(e2) / c)
        };
        let ((ax, ay), (bx, by)) = (grad(na), grad(nb));
        ((bx - ax) * (bx - ax) + (by - ay) * (by - ay)).sqrt()
    } else {
        let (gx, gy) = (nb.dot(e1), nb.dot(e2));
        (gx * gx + gy * gy).sqrt() / nb.dot(n).abs()
    };
    let reach = 2.0 * beat / (g + (g * g + 2.0 * k * beat).sqrt());
    let kappa = ha
        .iter()
        .chain(&hb)
        .map(|x| x.mag())
        .fold(0.0_f64, f64::max);
    (!reach.is_nan() && !kappa.is_nan()).then_some((reach, kappa))
}

/// The least distance from `v` to the far end of an edge of either face's pass through
/// `vertex` ([`pass_uses`]), a ring's middle for a ring ([`ring`], row `PF2850`); `None`
/// where a face passes it otherwise.
// perf: one point per ring edge (its middle). A ring's corner, open before, is now proved and
// its hole taken out of the asks, which then decide the pair where they refused it at the
// vertex: the chord pipe's moves -7 op 38.78G -> 48.38G instructions, shell -2 op 33.19G ->
// 52.10G, the shell's Full check 57.95G -> 75.85G (row PF2850, docs/research/88
// "offset-strict-5 slice 1").
fn far_end(faces: [Face<'_>; 2], vertex: VertexId, v: Point3) -> Option<f64> {
    let mut far = f64::INFINITY;
    for f in faces {
        let (w, u) = pass_uses(f, vertex)?;
        for x in [w, u] {
            let e = x.edge();
            // A ring is read half from each end ([`run`]): its far end is its middle.
            let other = if ring(e, vertex) {
                ring_middle(e)?
            } else if e.start().id() == vertex {
                e.end().point()
            } else {
                e.start().point()
            };
            far = far.min((other - v).length());
        }
    }
    Some(far)
}

/// How far toward an edge's far end a ball that would hold it whole reaches instead
/// ([`local`]): its pieces past the ball are then proved by their own boxes ([`leaving`]).
/// A choice of method: the ball is any radius that leaves each edge before it ends.
const FAR_SHARE: f64 = 0.9;

/// Face `f`'s passage through `vertex` (at `v`), or `None` where it is not one plain pass
/// (module doc).
fn passage(f: Face<'_>, vertex: VertexId, v: Point3, r: f64) -> Option<Passage> {
    passage_of(pass_uses(f, vertex)?, vertex, v, r)
}

/// The passage of one pass `(w, u)` (its out use and in use, [`passes`]) through `vertex`.
fn passage_of(
    (w, u): (scx_brep::Use<'_>, scx_brep::Use<'_>),
    vertex: VertexId,
    v: Point3,
    r: f64,
) -> Option<Passage> {
    let mut edges = [(Vec::new(), 0.0), (Vec::new(), 0.0)];
    let mut ends = [v; 2];
    let ids = [w.edge().id(), u.edge().id()];
    for (k, x) in [w, u].into_iter().enumerate() {
        let e = x.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        if e.start().id() == e.end().id() && !ring(e, vertex) {
            return None;
        }
        // The edge's own parameter at the vertex: for a ring, the end the use leaves from
        // (slot 0) or comes into (slot 1).
        let at_start = at_start(x, vertex, k == 0);
        let tv = if at_start {
            interval.min()
        } else {
            interval.max()
        };
        let d = leaving(curve, run(e, vertex, at_start, v, r)?, at_start, v, r)?;
        let at = curve.point(tv);
        if let (Some(slot), Some(x)) = (edges.get_mut(k), ends.get_mut(k)) {
            *slot = (d, (at - v).length());
            *x = at;
        }
    }
    Some(Passage {
        foot: use_foot(w, vertex)?,
        edges,
        ids,
        ends,
    })
}

/// How far at most a chain of edges is followed through pass-through vertices ([`run`]): a
/// choice of method; a longer chain leaves the corner open as before.
const THROUGH: usize = 8;

/// The parameters of edge `e`'s curve, from its end at `vertex` (at `v`; its start where
/// `up`, [`at_start`]), that the ball of
/// radius `r` reads it over (module doc, "A pass-through vertex", row `PF2890`): its own
/// interval, or where its far end lies within `r` of `v` and is a pass-through vertex
/// ([`through`]), the run on along the same curve through it, edge after edge, to the first
/// far end that is not; where that run comes back to `vertex` (a closed curve split at
/// vertices of the joint), to the middle of the run, the half from this end. `None` where
/// the run cannot be read.
// perf: one distance per edge from the vertex, and where its far end lies in the ball, a walk
// of the two faces' loops per pass-through vertex, at most `THROUGH` (row PF2890).
fn run(e: Edge<'_>, vertex: VertexId, up: bool, v: Point3, r: f64) -> Option<Extent1d> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let (mut lo, mut hi) = (interval.min(), interval.max());
    let (mut cur, mut from) = (e, vertex);
    for _ in 0..THROUGH {
        let far = if cur.start().id() == from {
            cur.end()
        } else {
            cur.start()
        };
        if far.id() == vertex {
            // Round to the vertex again: each end reads its half.
            let mid = 0.5 * (lo + hi);
            return Extent1d::new(if up { lo } else { mid }, if up { mid } else { hi });
        }
        if (far.point() - v).length() > r {
            break;
        }
        let Some(next) = through(cur, far.id()) else {
            break;
        };
        let EdgeShape::Curve {
            curve: c2,
            interval: i2,
        } = next.shape()
        else {
            break;
        };
        // The same curve, its parameters running on bit for bit at the vertex.
        if c2 != curve {
            break;
        }
        if up && i2.min() == hi {
            hi = i2.max();
        } else if !up && i2.max() == lo {
            lo = i2.min();
        } else {
            break;
        }
        (cur, from) = (next, far.id());
    }
    Extent1d::new(lo, hi)
}

/// The edge that edge `e` runs on into at its end `vertex` where that is a pass-through vertex
/// of the joint (module doc, "A pass-through vertex"): each of the two faces `e` bounds passes
/// `vertex` once ([`pass_uses`]: plainly, or across its own seam), from `e` onto one other
/// edge, the same for both. `None` otherwise.
fn through<'a>(e: Edge<'a>, vertex: VertexId) -> Option<Edge<'a>> {
    let faces: Vec<Face<'a>> = e.uses().map(scx_brep::Use::face).collect();
    let [fa, fb] = faces.as_slice() else {
        return None;
    };
    if fa.id() == fb.id() {
        return None;
    }
    let next = |f: Face<'a>| {
        let (w, u) = pass_uses(f, vertex)?;
        let (iu, iw) = (u.edge().id(), w.edge().id());
        if iu == e.id() && iw != e.id() {
            Some(w.edge())
        } else if iw == e.id() && iu != e.id() {
            Some(u.edge())
        } else {
            None
        }
    };
    let (na, nb) = (next(*fa)?, next(*fb)?);
    (na.id() == nb.id()).then_some(na)
}

/// The out use and the in use of face `f`'s one pass through `vertex` (module doc, "Each
/// face's sector"): the pass's own two uses, neither a seam; or, where the face's seam runs
/// into the vertex (a cylinder's seam line meeting its rim there, row `PF2850`), the loop
/// passing it twice, in along a use and out along the seam, then back in along the seam's
/// other use and out along another, the in use of the one pass and the out use of the other:
/// the seam is no boundary of the face's points, which lie either side of it as one sector.
/// `None` where the face passes the vertex otherwise ([`passes`]: twice, plainly).
fn pass_uses(f: Face<'_>, vertex: VertexId) -> Option<(scx_brep::Use<'_>, scx_brep::Use<'_>)> {
    match passes(f, vertex)?.as_slice() {
        [p] => Some(*p),
        _ => None,
    }
}

/// Every pass of face `f` through `vertex`, each its out use and in use: [`pass_uses`]'s one
/// pass, or where the face touches itself at the vertex, its two plain passes, neither use a
/// seam (module doc, "A face passing twice", row `PF5356`). `None` where it passes otherwise.
fn passes<'a>(
    f: Face<'a>,
    vertex: VertexId,
) -> Option<Vec<(scx_brep::Use<'a>, scx_brep::Use<'a>)>> {
    let mut passes = Vec::new();
    for l in f.loops() {
        for u in l.uses().filter(|u| !collapsed(u.edge().shape())) {
            let w = past_collapsed(u.next());
            if u.end().id() == vertex && w.start().id() == vertex {
                if passes.len() == 2 {
                    return None;
                }
                passes.push((w, u));
            }
        }
    }
    let is_seam = |x: scx_brep::Use<'a>| super::seam(x.edge(), f);
    if !passes.is_empty() && passes.iter().all(|&(w, u)| !is_seam(w) && !is_seam(u)) {
        return Some(passes);
    }
    match passes.as_slice() {
        [(w1, u1), (w2, u2)] => {
            // Pass 1 leaves along the seam and pass 2 comes back along it, or the other way.
            let crossing =
                |(w1, u1): (scx_brep::Use<'a>, scx_brep::Use<'a>),
                 (w2, u2): (scx_brep::Use<'a>, scx_brep::Use<'a>)| {
                    (is_seam(w1)
                        && is_seam(u2)
                        && w1.edge().id() == u2.edge().id()
                        && !is_seam(u1)
                        && !is_seam(w2))
                    .then_some((w2, u1))
                };
            crossing((*w1, *u1), (*w2, *u2))
                .or_else(|| crossing((*w2, *u2), (*w1, *u1)))
                .map(|p| vec![p])
        }
        _ => None,
    }
}

/// The shared edges of the band (module doc): each `E` (with its slot in `a`'s passage) and
/// their cones in the plane, where the faces share an edge `E` from the vertex and lie on
/// opposite sides of it (one's out edge and the other's in edge with both turning the same
/// way about `n` (`ccw`), or the same use of it with the two turning opposite ways), and
/// their sectors share no bin outside `E`'s cone; `None` otherwise. Where neither shared edge
/// does so alone and both of the passage's edges are shared so (two faces meeting along two
/// edges at the vertex, the pf87 dome's halves at their pole, row `PF2850`), both, with their
/// cones apart: the sectors then share no bin outside the two cones, and a direction in one
/// edge's cone lies beside that edge alone.
fn shared_edge(
    [pa, pb]: [&Passage; 2],
    ccw: [bool; 2],
    [arcs_a, arcs_b]: [&[(f64, f64); 2]; 2],
    [sa, sb]: [&Dirs; 2],
) -> Option<(Vec<(EdgeId, usize)>, Dirs)> {
    // The slot of `b`'s passage that puts the faces on opposite sides of an edge in slot `k`
    // of `a`'s.
    let other = |k: usize| if ccw[0] == ccw[1] { 1 - k } else { k };
    let shared: Vec<usize> = (0..2)
        .filter(|&k| pa.ids.get(k).is_some() && pa.ids.get(k) == pb.ids.get(other(k)))
        .collect();
    let cone_of = |k: usize| -> Option<Dirs> {
        let mut own = Dirs::none();
        for (from, len) in [*arcs_a.get(k)?, *arcs_b.get(other(k))?] {
            own.arc(from, len);
        }
        Some(own)
    };
    for &k in &shared {
        let own = cone_of(k)?;
        if !sa.meets_outside(sb, sb, &own) {
            return Some((vec![(*pa.ids.get(k)?, k)], own));
        }
    }
    let [k0, k1] = shared.as_slice() else {
        return None;
    };
    let (c0, c1) = (cone_of(*k0)?, cone_of(*k1)?);
    if c0.meets(&c1, &c1) {
        return None;
    }
    let both = Dirs(c0.0.iter().zip(&c1.0).map(|(x, y)| *x || *y).collect());
    (!sa.meets_outside(sb, sb, &both)).then_some((
        vec![(*pa.ids.get(*k0)?, *k0), (*pa.ids.get(*k1)?, *k1)],
        both,
    ))
}

/// What the ball at a vertex has measured, for [`edge_ball`].
#[derive(Clone, Copy)]
struct Reach<'a> {
    /// The vertex.
    v: Point3,
    /// The ball's radius.
    r: f64,
    /// The inner disc's bound.
    in_bound: f64,
    /// How far, in radians, every direction set is widened (module doc, "Smear").
    smear: f64,
    /// Each face's slope bound `sqrt(1 + |grad h|^2)` over the ball: a point of both faces
    /// lies on both graphs, so either face's bound holds for it.
    slopes: [f64; 2],
    /// The vertex's edge-end gap.
    gap: f64,
    /// The pair's allowance.
    allowed: f64,
    /// The least radius the ball may take (module doc, "The ball": the rim angle's, or a
    /// dropped end run's reach), at which the band ball is read on the centred slope.
    least: f64,
    /// The seam disc's radius about `V'` (zero without a seam): no graph is claimed inside it.
    seam: f64,
    /// The inner disc's radius.
    inner: f64,
    /// Each face's [`PoleFactor::face_gap`] (0 for a face not read by its pole factor): the
    /// face as evaluated lies within it of the surface whose slope `slopes` bounds (row
    /// `PF2654`).
    face_gaps: [f64; 2],
    /// Each face read by its pole factor: where its height is read (row `PF2998`; module doc,
    /// "A pole face beside a shared edge"); `None` for a regular face.
    pole_regions: [Option<PoleRegion<'a>>; 2],
}

/// Where a pole face's height is read, for a shared edge's band (row `PF2998`; module doc,
/// "A pole face beside a shared edge").
#[derive(Clone, Copy)]
struct PoleRegion<'a> {
    /// [`PoleRead`]'s `sides`: the directions from `A'` of the two along lines bounding the
    /// region read.
    sides: &'a Dirs,
    /// [`PoleRead`]'s `ends`: each bounding line's own directions and arc bound.
    ends: &'a [Option<EndLine>; 2],
    /// [`PoleRead`]'s `dirs`: the fan's directions from `A'`, every point read.
    fan: &'a Dirs,
    /// `|A - V|`, rounded up: `|A' - V'|` is at most it.
    off: f64,
    /// The plane distance from `A'` within which the region at each distance is one arc
    /// between the bounding lines (the reach the face was read to, its face gap added).
    reach: f64,
}

impl PoleRegion<'_> {
    /// How much longer than `len`, at most, a path over the region read is between the ends
    /// of any segment of length at most `len` from a point of the face whose direction from
    /// `V'` is in `dirs`, at least `inner` and at most `r` from `V'`, to another point of the
    /// face, the segment's plane distances from `A'` within the reach: by the segment's
    /// directions ([`PoleRegion::beside`]), else through the pole
    /// ([`PoleRegion::through_pole`]). `None` where neither is proved (module doc, "A pole
    /// face beside a shared edge").
    fn path(&self, dirs: &Dirs, len: f64, inner: f64, r: f64) -> Option<f64> {
        let reach = len + self.off;
        if (r + reach) * (1.0 + 4.0 * f64::EPSILON) > self.reach {
            return None;
        }
        self.beside(dirs, len, inner)
            .or_else(|| self.through_pole())
    }

    /// [`PoleRegion::path`] by the segment's directions from `A'` (module doc): the segment
    /// itself, or its excursions each replaced by an arc of the line it left.
    fn beside(&self, dirs: &Dirs, len: f64, inner: f64) -> Option<f64> {
        let reach = len + self.off;
        let near = (inner - reach) * (1.0 - 4.0 * f64::EPSILON);
        if near <= 0.0 {
            return None;
        }
        // every point of the segment lies within `len` of its start, which lies at least
        // `inner` from `V'`: seen from `A'` (within `off` of `V'`), within `asin(reach / near)`
        // of the start's direction from `V'`
        let w = fmath::asin((reach / near).min(1.0)) * (1.0 + 4.0 * f64::EPSILON);
        let cone = dirs.widened(w);
        if !cone.meets(self.sides, self.sides) {
            return Some(1.0);
        }
        // Each excursion of the segment out of the region starts and ends on a bounding line,
        // and every arc of a line between two of the segment's points lies between their
        // plane distances (`ρ` grows along it), within the reach. An excursion ends on the
        // line it left: where the cone meets one line's directions alone, the other is
        // never reached; where it meets both, one from the other round the outside turns
        // its direction from `A'` by a turn less the fan's width, more than the segment's
        // directions can (a connected arc in the cone, so within one of its runs of bins)
        // when the cone's longest run and the fan's least arc together span less than a
        // turn.
        let met = self
            .ends
            .each_ref()
            .map(|e| e.as_ref().map(|e| cone.meets(&e.dirs, &e.dirs)));
        let line = |i: usize| self.ends.get(i)?.as_ref()?.sec;
        match met {
            [Some(true), Some(false)] => line(0),
            [Some(false), Some(true)] => line(1),
            [Some(true), Some(true)] if cone.longest(true) + self.fan.extent() < BINS => {
                Some(line(0)?.max(line(1)?))
            }
            _ => None,
        }
    }

    /// [`PoleRegion::path`] through the pole, whatever the segment's directions (module doc):
    /// an excursion from one line to the other is replaced by the first line's arc to `A'`
    /// and the second's from it, at most `sec_0 a + sec_1 b`, `a` and `b` the excursion's
    /// ends' distances from `A'`; with `γ` the angle between them at `A'`, at least the
    /// least angle between the two lines' directions, `c² = (a + b)² - 2ab (1 + cos γ) >=
    /// (a + b)² sin²(γ / 2)` for its chord `c`. So every excursion's path is at most
    /// `max sec / sin(γ / 2)` times its chord. `None` where a line's `sec θ` is not proved or
    /// the lines' directions are not kept apart.
    fn through_pole(&self) -> Option<f64> {
        let [Some(a), Some(b)] = self.ends else {
            return None;
        };
        let gamma = a.dirs.least_angle_to(&b.dirs)?;
        let sine = fmath::sin(0.5 * gamma) * (1.0 - 4.0 * f64::EPSILON);
        if sine.is_nan() || sine <= 0.0 {
            return None;
        }
        let k = a.sec?.max(b.sec?) / sine * (1.0 + 4.0 * f64::EPSILON);
        k.is_finite().then_some(k)
    }
}

/// Each face's [`PoleRegion`] from its pole read about `V`; a face read by its pole factor
/// with no pole given has an empty reach, so no segment over it is taken.
fn pole_regions<'a>(
    reads: &'a [Option<PoleRead>; 2],
    poles: &[Option<PoleFactor>; 2],
    reach: [f64; 2],
    v: Point3,
) -> [Option<PoleRegion<'a>>; 2] {
    [0, 1].map(|k| {
        let read = reads.get(k)?.as_ref()?;
        let (off, reach) = match poles.get(k).and_then(Option::as_ref) {
            Some(p) => {
                let [ax, ay, az] = p.apex();
                let off = (Point3::new(ax, ay, az) - v).length() * (1.0 + 4.0 * f64::EPSILON);
                (off, reach.get(k).copied().unwrap_or(0.0))
            }
            None => (0.0, 0.0),
        };
        Some(PoleRegion {
            sides: &read.sides,
            ends: &read.ends,
            fan: &read.dirs,
            off,
            reach,
        })
    })
}

/// The ball a shared edge `E` from the vertex decides (module doc, "A shared edge decides its
/// own band"): every point of both faces in the ball lies over the band between their trims
/// of `E`, so within `sqrt(acc^2 + (t_f + (acc + t_f) G_f)^2)` of `E` on either face `f`,
/// `G_f` its gradient bound `|grad h|` over the ball, `t_f` its trim's measured distance from
/// `E` (`trims`, row `PF2541`) where smaller than what the gaps prove of it (else the
/// recorded tolerance where at least that, or each trim's lift measured: `gaps::trim_bound`,
/// row `PF2744`), `acc` the larger of the two, where the faces' sectors, widened by the smear, share
/// no bin of `cone` outside `E`'s own cone. `cone` holds every direction where nothing is
/// read of the contact at the vertex, or the meeting cone where it is. `None` where no shared
/// edge passes the vertex so or the bound is past the allowance.
///
/// The ball is the largest whose slope bound fits (row `PF2343`): the whole ball on the slope
/// enclosed over it (`m.slopes`), else the least ball `m.least` on `centred`, the two faces'
/// [`centred_slope`]s there. About a vertex where a crease closes to a tangency
/// the height's gradient vanishes at the vertex and grows with the distance from it, so the
/// box's natural extension over the whole ball holds far more than the band can carry (the
/// crown rim turn at a 40 degree gap: 1.077 against the 1.00093 its mitre's accuracy
/// leaves), while the centred form over the least ball proves 1.00067. Both are bounds on the
/// same points; the larger ball is taken where it is proved, so no ball that held before is
/// made smaller.
fn edge_ball(
    body: &Brep,
    faces: [Face<'_>; 2],
    passages: [&Passage; 2],
    ccw: [bool; 2],
    [arcs_a, arcs_b]: [&[(f64, f64); 2]; 2],
    jumps: [Option<&Jump>; 2],
    [sec_a, sec_b]: [&Dirs; 2],
    cone: &Dirs,
    m: Reach<'_>,
    centred: &dyn Fn() -> Option<[f64; 2]>,
    trims: &[(EdgeId, [f64; 2])],
) -> Option<Local> {
    let (edges, own) = shared_edge(passages, ccw, [arcs_a, arcs_b], [sec_a, sec_b])?;
    // A gap piece that leaves the inner disc must reach a shared edge's end (module doc, "Each
    // edge from its own end"): one beside any other edge leaves the band undecided.
    let other = |k: usize| if ccw[0] == ccw[1] { 1 - k } else { k };
    for (i, j) in jumps.into_iter().enumerate() {
        if let Some(j) = j.filter(|j| j.reach(m.v) >= m.inner)
            && !edges
                .iter()
                .any(|&(_, k)| j.slot == if i == 0 { k } else { other(k) })
        {
            return None;
        }
    }
    // The sectors and `E`'s cone are read from each edge's own end; the contact's cone is
    // widened by the smear about its apex.
    let ca = cone.widened(m.smear);
    if ca.meets_outside(sec_a, sec_b, &own) {
        return None;
    }
    // Each edge's band bound on the slopes given; the ball's bound is the largest (with two
    // shared edges, a point of both faces past the inner disc lies beside one of them).
    let bound = |slopes: [f64; 2]| -> Option<f64> {
        edges.iter().try_fold(0.0_f64, |b, &(id, k)| {
            let x = edge_bound(
                body,
                faces,
                passages,
                jumps,
                ccw,
                &m,
                trims,
                (id, k),
                &own,
                slopes,
            )?;
            Some(b.max(x))
        })
    };
    let (r, inner) = match bound(m.slopes) {
        Some(b) => (m.r, b),
        None if m.least < m.r => (m.least, centred().and_then(bound)?),
        None => return None,
    };
    Some(Local::Ball { at: m.v, r, inner })
}

/// One shared edge's band bound for [`edge_ball`] (module doc, "A shared edge decides its own
/// band"): `E` (`id`, in slot `k` of `a`'s passage) read on each face's slope bound `slopes`;
/// `None` where it is past the allowance or not read.
#[allow(clippy::too_many_arguments)]
fn edge_bound(
    body: &Brep,
    faces: [Face<'_>; 2],
    passages: [&Passage; 2],
    jumps: [Option<&Jump>; 2],
    ccw: [bool; 2],
    m: &Reach<'_>,
    trims: &[(EdgeId, [f64; 2])],
    (id, k): (EdgeId, usize),
    own: &Dirs,
    slopes: [f64; 2],
) -> Option<f64> {
    // Gap pieces that leave the inner disc (module doc, "Each edge from its own end"): both
    // faces' must reach `E`'s end, `P`, and each lies within `dev` of the chord from `V` to `P`.
    let slots = [k, if ccw[0] == ccw[1] { 1 - k } else { k }];
    let mut devs = [None, None];
    for ((x, j), (p, slot)) in devs
        .iter_mut()
        .zip(jumps)
        .zip(passages.into_iter().zip(slots))
    {
        let Some(j) = j.filter(|j| j.reach(m.v) >= m.inner) else {
            continue;
        };
        if j.slot != slot {
            continue;
        }
        let end = *p.ends.get(slot)?;
        // `J(s) - (V + s (P - V)) = (near - V) + s (along - (P - V))`, `s` in `[0, 1]`.
        let chord = ivp(end) - ivp(m.v);
        let d = j.along - chord;
        *x = Some((
            ((j.near - m.v).length() + j.round + d.norm().hi) * (1.0 + 8.0 * f64::EPSILON),
            end,
        ));
    }
    let chord = match devs {
        [None, None] => None,
        [Some((da, pa)), Some((db, pb))] if pa == pb => Some(([da, db], pa)),
        _ => return None,
    };
    // An edge with no record lies within the zone of its curve, not on it, and a record is
    // proved only to the gaps' allowance (row `PF2744`).
    let zone = body.resolution().zone().mm();
    let edge = body.edge(id)?;
    // Each face's trim's distance from `E`: measured where the pair's sides were laid (row
    // PF2541), never past what the gaps prove of it (`gaps::allowance`); else the record, or
    // the trim's lift measured where the record is under the allowance (`gaps::trim_bound`).
    // The band is the wider.
    let measured = trims.iter().find(|(e, _)| *e == id).map(|&(_, t)| t);
    let mut sides = [0.0; 2];
    for (i, (side, f)) in sides.iter_mut().zip(faces).enumerate() {
        let u = edge.uses().find(|u| u.face().id() == f.id())?;
        *side = match measured {
            Some(t) => t.get(i)?.min(allowance(u, zone)),
            None => trim_bound(u, [edge.accuracy()], zone)?,
        };
    }
    if !sides.iter().all(|s| s.is_finite()) {
        return None;
    }
    let band = sides[0].max(sides[1]);
    // The band's bound from the faces' slope bounds `sqrt(1 + G^2)` (module doc, "A shared
    // edge decides its own band"): within `acc` of `E` in the plane and, read on face `f`
    // whose trim lies within `t_f` of `E`, `t_f + (acc + t_f) G_f` along `n`; the lesser.
    // Each face's term rests on the mean value theorem along a segment from a point over the
    // band to the face's trim point, at most `len` long: a regular face's graph domain is
    // convex, but a pole face's height is read only over the region its bounding along lines
    // hold, which a segment beside a line bending away from the face leaves (row `PF2998`;
    // module doc, "A pole face beside a shared edge"). A pole face's term is read along a
    // path over its region between the segment's ends, at most `path` times its length (1
    // over the segment itself); where none is proved its term is not taken, and with no
    // face's term, the band is not read. A face's segment that may enter the seam disc gives
    // no term either ([`clear_of_seam`], row `PF2643`).
    let path = |f: usize, len: f64| match m.pole_regions.get(f) {
        Some(Some(p)) => p.path(own, len, m.inner, m.r),
        Some(None) => Some(1.0),
        None => None,
    };
    let bound = |slopes: [f64; 2]| {
        let lift = sides
            .iter()
            .zip(slopes)
            .zip(m.face_gaps)
            .enumerate()
            .filter(|(_, x)| clear_of_seam(m.seam, m.inner, band, x.1))
            .filter_map(|(f, x)| Some((path(f, segment(band, x.1))?, x)))
            .map(|(k, ((&t, slope), fg))| face_term(t, band, k, slope, fg))
            .fold(f64::INFINITY, f64::min);
        let mut b = m
            .in_bound
            .max(((band * band + lift * lift).sqrt() + m.gap) * (1.0 + 16.0 * f64::EPSILON));
        // Over the gap pieces' band the chord takes `E`'s place, the devs the trims' (module
        // doc, "Each edge from its own end"): a point there lies within the same bound of a
        // chord point, which lies within half the chord, and `V`'s gap, of `V` or of `P`.
        if let Some((dev, end)) = chord {
            let wide = dev[0].max(dev[1]);
            let lift = dev
                .iter()
                .zip(slopes)
                .zip(m.face_gaps)
                .enumerate()
                .filter_map(|(f, x)| Some((path(f, segment(wide, x.1))?, x)))
                .map(|(k, ((&t, slope), fg))| face_term(t, wide, k, slope, fg))
                .fold(f64::INFINITY, f64::min);
            let half = 0.5 * ((end - m.v).length() + m.gap);
            b = b.max(((wide * wide + lift * lift).sqrt() + half) * (1.0 + 16.0 * f64::EPSILON));
        }
        (b <= m.allowed).then_some(b)
    };
    bound(slopes)
}

/// The longest mean-value segment [`face_term`] rests on, from a point over a band `band`
/// wide to its trim point, on a face as evaluated within `fg` of the surface it is read on
/// (row `PF2654`): `band + t + 2 fg` with the trim within `t <= band` of the edge.
fn segment(band: f64, fg: f64) -> f64 {
    2.0 * band + 2.0 * fg
}

/// Whether a face's mean-value segment ([`segment`]) stays out of the seam disc, of radius
/// `seam` about `V'` (zero without a seam), with every point over the band within the inner
/// disc of radius `inner`: only past `seam` plus the segment's length (row `PF2643`). The
/// segment of a face as evaluated within `fg` of its pole factor's surface is up to `2 fg`
/// longer than the band's (row `PF3136`).
fn clear_of_seam(seam: f64, inner: f64, band: f64, fg: f64) -> bool {
    seam <= 0.0 || (seam + segment(band, fg)) * (1.0 + 4.0 * f64::EPSILON) < inner
}

/// One face's term in [`edge_bound`]: the height along `n` of a point over a band `band` wide
/// above its trim point, the trim within `t` of the edge, on a face of slope bound `slope`
/// (`sqrt(1 + G^2)`) whose height is read along a path at most `k` times the segment's length.
/// A pole face's slope is `M`'s, the face as evaluated within `fg` of `M` at equal parameters
/// (row `PF2654`; 0 for a regular face): its band point and trim point move by `fg` each in
/// the plane and along `n`, so the mean-value segment between the `M` points is up to
/// `band + t + 2 fg` long (the caller asks the path for `2 band + 2 fg`), its height change
/// read on the path at most `k G` times that, and the two ends' moves along `n` `2 fg` more:
/// `t + (band + t) k G + 2 fg (1 + k G)`.
fn face_term(t: f64, band: f64, k: f64, slope: f64, fg: f64) -> f64 {
    let g = (slope * slope - 1.0).max(0.0).sqrt();
    (t + (band + t) * k * g + 2.0 * fg * (1.0 + k * g)) * (1.0 + 8.0 * f64::EPSILON)
}

/// The sector of face `f` in the plane (module doc): swept from the out edge's cone to the
/// in edge's, counter-clockwise when `ccw`; `None` where a cone holds no direction or the
/// two overlap.
fn sector([(o0, ol), (i0, il)]: [(f64, f64); 2], ccw: bool) -> Option<Dirs> {
    let tau = core::f64::consts::TAU;
    // The start of each cone measured counter-clockwise from the out cone's start.
    let rel = (i0 - o0).rem_euclid(tau);
    if rel < ol || rel + il > tau {
        return None;
    }
    let mut s = Dirs::none();
    if ccw {
        s.arc(o0, rel + il);
    } else {
        s.arc(i0, (o0 + ol - i0).rem_euclid(tau));
    }
    Some(s)
}

/// The straight gap piece of a face's loop at the vertex (module doc, "Each edge from its own
/// end"): where the in edge's pcurve ends at another point than the out edge's starts, the
/// loop closes through the straight uv segment between them (`scx_brep`'s boundary), whose
/// image runs from the end nearer the vertex, `near`, to the far end: every point of it is
/// `near + s along` for some `s` in `[0, 1]` (mean value theorem over the segment's box, each
/// coordinate), and the far end is the end of the passage's edge in slot `slot` (0 out, 1 in).
#[derive(Clone, Copy, Debug)]
struct Jump {
    near: Point3,
    along: Vec3<Ivl>,
    slot: usize,
    /// The ends' evaluation rounding: `near` and `far` are within it of the surface's points.
    round: f64,
}

impl Jump {
    /// The farthest a point of the piece lies from `v`.
    fn reach(&self, v: Point3) -> f64 {
        ((self.near - v).length() + self.round + self.along.norm().hi) * (1.0 + 8.0 * f64::EPSILON)
    }
}

/// A gap piece whose surface partials are not enclosed over its uv box.
struct Unenclosed;

/// Face `f`'s gap piece at `vertex` ([`Jump`]), its surface read as `s` at the face's own
/// parameters: `Ok(None)` where the loop closes there in uv (or the pass crosses a collapsed
/// edge, a pole's own side), [`Unenclosed`] where the piece's partials are not enclosed.
fn jump(f: Face<'_>, s: &Surface, vertex: VertexId, v: Point3) -> Result<Option<Jump>, Unenclosed> {
    let Some((u, _)) = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| !collapsed(u.edge().shape()))
        .map(|u| (u, u.next()))
        .find(|(u, w)| u.end().id() == vertex && past_collapsed(*w).start().id() == vertex)
    else {
        return Ok(None);
    };
    jump_of(s, u, vertex, v)
}

/// [`jump`] of the pass whose in use is `u`: the gap piece between `u`'s end and the start
/// of the use after it.
fn jump_of(
    s: &Surface,
    u: scx_brep::Use<'_>,
    vertex: VertexId,
    v: Point3,
) -> Result<Option<Jump>, Unenclosed> {
    let w = u.next();
    if collapsed(w.edge().shape()) {
        return Ok(None);
    }
    let (Some(uv0), Some(uv1)) = (use_end(u, vertex, false), use_end(w, vertex, true)) else {
        return Ok(None);
    };
    if uv0 == uv1 {
        return Ok(None);
    }
    let j = Extent2d::hull([uv0, uv1])
        .and_then(|h| s.jet1_over(h))
        .ok_or(Unenclosed)?;
    let (du, dv) = (
        Ivl::from(uv1.x) - Ivl::from(uv0.x),
        Ivl::from(uv1.y) - Ivl::from(uv0.y),
    );
    let d = j.su * du + j.sv * dv;
    let (a0, a1) = (s.point(uv0), s.point(uv1));
    let scale = [a0, a1]
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(1.0_f64, |m, x| m.max(x.abs()));
    let round = 64.0 * f64::EPSILON * scale;
    // The in edge ends at `uv0`, the out edge (slot 0) starts at `uv1`.
    Ok(Some(if (a0 - v).length() <= (a1 - v).length() {
        Jump {
            near: a0,
            along: d,
            slot: 0,
            round,
        }
    } else {
        Jump {
            near: a1,
            along: Vec3::new(
                Ivl::from(0.0) - d.x,
                Ivl::from(0.0) - d.y,
                Ivl::from(0.0) - d.z,
            ),
            slot: 1,
            round,
        }
    }))
}

/// The directions from `v`, in the plane, of every point of an edge (or gap piece) at least
/// `inner` from `v` whose points are `end + w` with `w` along `d`'s directions (module doc,
/// "Each edge from its own end"): `d`'s arc widened by `asin(off / inner)`, `off` the end's
/// distance from `v`, or the arc of `d` together with the end's own direction from `v`
/// (every such point is a positive sum of the two), whichever is narrower. `d` is the
/// derivative's enclosures over pieces of the run ([`leaving`]), its arc the hull of theirs
/// ([`arc_hull`], row `PF2939`).
fn end_arc(
    d: &[Vec3<Ivl>],
    end: Point3,
    v: Point3,
    inner: f64,
    [e1, e2]: [Vec3<Ivl>; 2],
) -> Option<(f64, f64)> {
    let off = (end - v).length() * (1.0 + 4.0 * f64::EPSILON);
    // The pieces' directions (row `PF2939`): every point of the edge is its end plus a positive
    // sum of directions from the pieces' cones, so it lies in their hull.
    let own = d.iter().try_fold(None, |h: Option<(f64, f64)>, x| {
        let c = cone(x.dot(e1), x.dot(e2))?;
        Some(Some(match h {
            None => c,
            Some(h) => arc_hull(h, c)?,
        }))
    });
    let own = own.flatten();
    let widened = (off < inner).then_some(own).flatten().map(|(from, len)| {
        let w = fmath::asin(off / inner) + 1e-9;
        (from - w, len + 2.0 * w)
    });
    let joined = (off > 0.0)
        .then(|| {
            let a = ivp(end) - ivp(v);
            arc_hull(own?, cone(a.dot(e1), a.dot(e2))?)
        })
        .flatten();
    match (widened, joined) {
        (Some(x), Some(y)) => Some(if y.1 < x.1 { y } else { x }),
        (x, y) => x.or(y),
    }
}

/// The smallest arc holding arcs `a` and `b` where they meet, `None` where they do not or the
/// union is a half turn or more.
fn arc_union((a0, al): (f64, f64), (b0, bl): (f64, f64)) -> Option<(f64, f64)> {
    let tau = core::f64::consts::TAU;
    let rel = (b0 - a0).rem_euclid(tau);
    let out = if rel <= al {
        (a0, al.max(rel + bl))
    } else {
        let back = (a0 - b0).rem_euclid(tau);
        if back > bl {
            return None;
        }
        (b0, bl.max(back + al))
    };
    (out.1 < core::f64::consts::PI).then_some(out)
}

/// The smallest arc holding arcs `a` and `b` (each less than a half turn), met or apart: the
/// directions of every positive sum of a direction in each (row `PF2939`); `None` where it is
/// a half turn or more.
fn arc_hull((a0, al): (f64, f64), (b0, bl): (f64, f64)) -> Option<(f64, f64)> {
    let tau = core::f64::consts::TAU;
    // From `a`'s start round to `b`'s end, or from `b`'s start round to `a`'s end.
    let up = (a0, al.max((b0 - a0).rem_euclid(tau) + bl));
    let down = (b0, bl.max((a0 - b0).rem_euclid(tau) + al));
    let out = if up.1 <= down.1 { up } else { down };
    (out.1 < core::f64::consts::PI).then_some(out)
}

/// Face passage `p`'s two edges' arcs from `v` (out, then in) for points at least `inner`
/// from `v` ([`end_arc`]), the gap piece `j` joined to the edge whose end it reaches where it
/// leaves the inner disc.
fn passage_arcs(
    p: &Passage,
    j: Option<&Jump>,
    v: Point3,
    inner: f64,
    axes: [Vec3<Ivl>; 2],
) -> Option<[(f64, f64); 2]> {
    let [(od, _), (id, _)] = &p.edges;
    let [oe, ie] = p.ends;
    let mut arcs = [
        end_arc(od, oe, v, inner, axes)?,
        end_arc(id, ie, v, inner, axes)?,
    ];
    if let Some(j) = j
        && j.reach(v) >= inner
    {
        let x = arcs.get_mut(j.slot)?;
        let off = ((j.near - v).length() + j.round) * (1.0 + 4.0 * f64::EPSILON);
        if off >= inner {
            return None;
        }
        let (from, len) = cone(j.along.dot(axes[0]), j.along.dot(axes[1]))?;
        let w = fmath::asin(off / inner) + 1e-9;
        *x = arc_union(*x, (from - w, len + 2.0 * w))?;
    }
    Some(arcs)
}

/// What the geometry at `vertex` (at `v`, of edge-end gap `gap`, [`super::corners`]) proves
/// for faces `a` and `b` at allowance `allowed`, against branches of largest claim `claim`
/// (module doc), reaching at least `least` (a dropped tube end run's reach from the vertex,
/// 0 where none). `bounds` are the two faces' boundary edges; `surfaces` the faces' surfaces
/// as read here: each face's own, or a surface with exactly its points at the same
/// parameters (a blend's placed net, row `PF1653`).
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn local(
    body: &Brep,
    [a, b]: [Face<'_>; 2],
    [sa, sb]: [&Surface; 2],
    bounds: [&[Bound<'_>]; 2],
    vertex: VertexId,
    gap: f64,
    allowed: f64,
    claim: f64,
    least: f64,
    trims: &[(EdgeId, [f64; 2])],
    budget: &mut Budget,
    stop: &Stop,
) -> Local {
    // The room the inner disc's bound has (module doc, "The inner disc").
    let room = allowed - gap;
    if room.is_nan() || room <= 0.0 {
        return Local::Open;
    }
    // A face singular at its foot (module doc, "A singular foot", row `PF2715`): no plane is
    // read there, so the ball is proved by opposite half-spaces instead, chosen up front.
    // perf: a normal at each face's foot per ball, and where one is singular up to
    // `half_space::CELLS` jets a face (SolidCraft's cap: 1 and about 350), only at a vertex
    // whose ball was left open before.
    if let Some(k) = [(a, sa), (b, sb)]
        .iter()
        .position(|&(f, s)| singular_at(f, s, vertex))
    {
        let Some(v) = body.vertex(vertex).map(scx_brep::Vertex::point) else {
            return Local::Open;
        };
        #[allow(clippy::cast_precision_loss)]
        let rim = fmath::sin((RIM_DEGREES as f64).to_radians());
        let r = ((claim + allowed) / rim).max(least);
        let zone = body.resolution().zone().mm();
        return half_space::local([a, b], [sa, sb], k, vertex, v, gap, allowed, r, zone);
    }
    let Some(mut at) = at_vertex(body, [a, b], [sa, sb], vertex, true, true) else {
        return Local::Open;
    };
    // Each face's passes through the vertex: one, or two where the face touches itself there
    // (module doc, "A face passing twice").
    let (Some(ways_a), Some(ways_b)) = (passes(a, vertex), passes(b, vertex)) else {
        return Local::Open;
    };
    // A face passing twice, each pass's ends at the vertex on the foot's one chart (module
    // doc, "A face passing twice", row `PF5395`): its own surface (no pole factor, no chart
    // afresh), each end moved at most a period to the foot's side of a seam, the face's box
    // then run on a period past each end as at a seam vertex ([`across_seam`]). The ends must
    // lie in the box the chart is proved over (checked there); otherwise open.
    let mut chart_ends: [Vec<Extent2d>; 2] = [Vec::new(), Vec::new()];
    for (k, (s, ways)) in [(sa, &ways_a), (sb, &ways_b)].into_iter().enumerate() {
        if ways.len() < 2 {
            continue;
        }
        if at.poles.get(k).is_none_or(Option::is_some)
            || at.charts.get(k).is_none_or(Option::is_some)
        {
            return Local::Open;
        }
        let Some((ends, moved)) = at
            .feet
            .get(k)
            .and_then(|&foot| pass_ends(s, ways, vertex, foot))
        else {
            return Local::Open;
        };
        if moved && let Some(o) = at.own.get_mut(k) {
            *o = [a, b].get(k).and_then(|f| period_past(s, f.uv_box()));
        }
        if let Some(x) = chart_ends.get_mut(k) {
            *x = ends;
        }
    }
    // The pass of each face the ball is proved on: the first two sharing an edge, else each
    // face's first. Another pass is read only to show its sector clear of the other face's.
    let ids = |(w, u): &(scx_brep::Use<'_>, scx_brep::Use<'_>)| [w.edge().id(), u.edge().id()];
    let mains = (0..ways_a.len())
        .flat_map(|i| (0..ways_b.len()).map(move |j| (i, j)))
        .find(|&(i, j)| match (ways_a.get(i), ways_b.get(j)) {
            (Some(x), Some(y)) => ids(x).iter().any(|e| ids(y).contains(e)),
            _ => false,
        });
    let (ia, ib): (usize, usize) = mains.unwrap_or_default();
    // Each pass's gap piece at the vertex, on the face's own parameters (module doc, "Each
    // edge from its own end"); a face passing once reads its loop's first, as before.
    let jumps_of = |f: Face<'_>,
                    s: &Surface,
                    ways: &[(scx_brep::Use<'_>, scx_brep::Use<'_>)]|
     -> Result<Vec<Option<Jump>>, Unenclosed> {
        if let [_] = ways {
            return Ok(vec![jump(f, s, vertex, at.v)?]);
        }
        ways.iter()
            .map(|&(_, u)| jump_of(s, u, vertex, at.v))
            .collect()
    };
    let (Ok(jas), Ok(jbs)) = (jumps_of(a, sa, &ways_a), jumps_of(b, sb, &ways_b)) else {
        return Local::Open;
    };
    let jumps = [
        jas.get(ia).copied().flatten(),
        jbs.get(ib).copied().flatten(),
    ];
    let [sa, sb] = at.surfaces([sa, sb]);
    let At {
        v,
        feet,
        own,
        frame: [e1, e2, n],
        ref poles,
        ref charts,
        tilt,
        ..
    } = at;
    // The ball (module doc, "The ball"): past the rim angle's radius and four times the
    // reach out to which the faces may stay within the claim and allowance of each other,
    // cut to the nearest boundary edge that does not end at the vertex.
    let beat = claim + allowed;
    // A face read by its pole factor sizes from its reading over the same reach (sizing only;
    // every cell read, else the corner is open).
    let mut sized = [None, None];
    for (k, (p, (s, o, foot))) in poles
        .iter()
        .zip([(sa, own[0], feet[0]), (sb, own[1], feet[1])])
        .enumerate()
    {
        if let Some(p) = p {
            let off = (s.point(foot) - v).length();
            let Some(read) = pole_read(s, p, o, beat + off, budget, stop) else {
                return Local::Open;
            };
            if let Some(x) = sized.get_mut(k) {
                *x = Some(read.kmax);
            }
        }
    }
    let Some((reach, kappa)) =
        meet_reach([sa, sb], own, feet, [e1, e2, n], beat, sized, tilt > 0.0)
    else {
        return Local::Open;
    };
    #[allow(clippy::cast_precision_loss)]
    let rim = fmath::sin((RIM_DEGREES as f64).to_radians());
    let chart = 0.25 / kappa;
    // The cap needs reading only as far as the ball would reach uncut: twice the reach's
    // term (it stops half way to the cap) and the rim's and the run's radii.
    let uncut = (beat / rim).max(2.0 * (4.0 * reach).min(chart)).max(least);
    let cap = cap(bounds, body, vertex, v, uncut);
    // The reach's term stops half way to the cap: an edge from the vertex ends on another
    // edge at least the cap away, so it leaves a ball of half that before it ends (an
    // osculating pair, whose reach has no bound, would otherwise lie whole in the ball). It
    // stops too at `1 / (4 kappa)`: `general::ball_box` takes a box reaching about twice the
    // radius, over which each face's normal then turns by about half a radian at most, so
    // each face stays a graph over the plane there.
    let r = (beat / rim)
        .max((4.0 * reach).min(0.5 * cap).min(chart))
        .max(least)
        .min(cap);
    // A ball reaching an edge's far end holds that edge whole, and no passage is read
    // (`leaving`): where the run's reach takes the ball to the cap and the cap is an edge
    // from the vertex ending on another (the tube flare's short edge, row `PF2850`), the ball
    // stops [`FAR_SHARE`] of the way to that end. Only a ball that would be open is cut. So
    // too a ball reaching past that share and no further, the cap rounding a hair under
    // the far end (row `PF2931`: a rail's 7.4e-4 end piece between a seam and a blend's cut,
    // its cap 5e-15 short of the far end, whose ball reached the end and was open).
    let r = match far_end([a, b], vertex, v) {
        Some(far) if FAR_SHARE * far < r => FAR_SHARE * far,
        _ => r,
    };
    // The inner disc is at most the room wide: a ball no wider proves nothing past it.
    if r.is_nan() || r <= room {
        return Local::Open;
    }
    let main = |ways: &[(scx_brep::Use<'_>, scx_brep::Use<'_>)], i: usize| {
        ways.get(i).and_then(|&p| passage_of(p, vertex, v, r))
    };
    let (Some(pa), Some(pb)) = (main(&ways_a, ia), main(&ways_b, ib)) else {
        return Local::Open;
    };
    // Each face's other passes, each with its gap piece (module doc, "A face passing twice").
    let others = |ways: &[(scx_brep::Use<'_>, scx_brep::Use<'_>)],
                  js: &[Option<Jump>],
                  i: usize|
     -> Option<Vec<(Passage, Option<Jump>)>> {
        ways.iter()
            .zip(js)
            .enumerate()
            .filter(|&(k, _)| k != i)
            .map(|(_, (&p, &j))| Some((passage_of(p, vertex, v, r)?, j)))
            .collect()
    };
    let (Some(xa), Some(xb)) = (others(&ways_a, &jas, ia), others(&ways_b, &jbs, ib)) else {
        return Local::Open;
    };
    let (ie1, ie2) = (iv(e1), iv(e2));
    // Each face a graph over the plane over the ball: its orientation there, the height's
    // gradient and Hessian enclosed.
    let mut hmag = 0.0_f64;
    let mut ccw = [true; 2];
    let mut grads = [(Ivl::from(0.0), Ivl::from(0.0)); 2];
    let mut lifts = [0.0_f64; 2];
    // Each face's slope bound over the ball (`edge_ball`).
    let mut slopes = [f64::INFINITY; 2];
    // The pole face's linear part, over the ball: within `lean r` of its quadratic bound, and
    // the face as evaluated within `gap` of the face read.
    let mut lean_lift = 0.0_f64;
    let mut pole_reads: [Option<PoleRead>; 2] = [None, None];
    // Each pole face's reach in the plane about `A'`, its face gap added: the level-set
    // argument (module doc, "A face collapsed to the vertex") holds within it.
    let mut pole_reach = [0.0_f64; 2];
    // Each face's Hessian from its graph ([`Graph`]), the only one read over the plane's
    // polygon `K` that [`graph_over`] proves; none for a pole face (review chart-review-4 F2).
    let mut graph_hessians: [Option<[Ivl; 3]>; 2] = [None, None];
    // A pole face whose run is read on `M` off the face (`face_gap > 0`): the disc about
    // `V'` holding the seam, inside which its graph is not claimed (module doc, "A pole face
    // past its band"); zero without one.
    let mut seam = 0.0_f64;
    for (k, ((s, o), foot)) in [((sa, own[0]), feet[0]), ((sb, own[1]), feet[1])]
        .into_iter()
        .enumerate()
    {
        let reach_k = r + (s.point(foot) - v).length();
        if let Some(p) = poles.get(k).and_then(Option::as_ref) {
            // Reader A (module doc, "A face collapsed to the vertex"): orientation and gradient
            // from `m~`, the height within `kmax ρ² + lean ρ` of the plane about the pole; a
            // fan turning a whole turn or more is not a graph over the plane. Read past the
            // reach by twice the allowance, as a regular face's chart is (review
            // chart-review-2 G1): a shared edge's band steps from a point at the ball's rim to
            // the trim point beside it, up to that far past, and its path over the pole face's
            // region must lie within the reach read (row `PF2998`).
            // perf: with the end lines' `sec θ` ([`line_secant`]) this adds 0.2-0.5% to
            // booleans/4431#6's rig run (92.58G -> 92.80-93.05G instructions:u, test profile,
            // best of 3 in two runs) and 0.3% to loft_tip's test (12.81G -> 12.85G); no pin
            // counterpart (row `PF2998`).
            let past = (reach_k + 2.0 * allowed) * (1.0 + 16.0 * f64::EPSILON);
            let Some(read) = pole_read(s, p, o, past, budget, stop) else {
                return Local::Open;
            };
            if read.dirs.0.iter().all(|&x| x) {
                return Local::Open;
            }
            hmag = hmag.max(2.0 * read.kmax);
            // the face over the run lies within `gap` of `M` at equal parameters: at plane
            // distance `ρ` it is read at `ρ + gap` at most (row `PF2643`)
            let g = read.gap;
            lean_lift = lean_lift.max(
                (read.lean * reach_k + g + read.kmax * (2.0 * reach_k * g + g * g) + read.lean * g)
                    * (1.0 + 16.0 * f64::EPSILON),
            );
            if g > 0.0 && read.delta > 0.0 {
                // the seam disc about `V'`: `|A' - V'|` (at most `|A - V|`) and the run's reach
                let [ax, ay, az] = p.apex();
                let off = (Point3::new(ax, ay, az) - v).length() * (1.0 + 4.0 * f64::EPSILON);
                seam = seam.max(off + read.delta);
            }
            let (gx, gy) = read.grad;
            let steep = (gx.mag() * gx.mag() + gy.mag() * gy.mag() + 1.0).sqrt();
            if let (Some(c), Some(g), Some(l), Some(x)) = (
                ccw.get_mut(k),
                grads.get_mut(k),
                lifts.get_mut(k),
                slopes.get_mut(k),
            ) {
                *x = steep;
                *c = read.up;
                *g = (gx, gy);
                *l = steep * (s.point(foot) - v).length();
            }
            if let Some(x) = pole_reach.get_mut(k) {
                *x = past + read.gap;
            }
            if let Some(x) = pole_reads.get_mut(k) {
                *x = Some(read);
            }
            continue;
        }
        // The face's own region only on its own chart (`near_cells`), its cells read once.
        // Read past the reach by twice the allowance (review chart-review-2 G1): a shared
        // edge's band steps from a common point at the ball's rim to the trim point beside it,
        // up to that far past, whose parameters must lie in the cells too. The box path reads
        // the same box (review chart-review-4 F1): every cell then lies in it, so a cell of
        // `K` not linked to a smaller box (a near-closed sheet's far side) is not read as a
        // point of that box's graph.
        // `K` (`plane_hull`) is read with them: within `about` of `V`, the inner disc (under
        // the allowance), the apexes and the tangency (within it too), and the foot.
        let past = (reach_k + 2.0 * allowed) * (1.0 + 16.0 * f64::EPSILON);
        let Some(wide) = chart_box(s, o, foot, past) else {
            return Local::Open;
        };
        // A face passing twice: every pass's ends within the chart's box (row `PF5395`).
        let held = |e: &Extent2d| {
            e.x_min() >= wide.x_min()
                && e.x_max() <= wide.x_max()
                && e.y_min() >= wide.y_min()
                && e.y_max() <= wide.y_max()
        };
        if !chart_ends.get(k).is_some_and(|x| x.iter().all(held)) {
            return Local::Open;
        }
        // `K` read coarse first, then fine where no graph is proved over the coarse one.
        // perf: a ball proved over the coarse `K` reads its face's trim to 5 halvings, not 7.
        let read_cells =
            [NEAR_FIRST_HALVINGS, NEAR_CELL_HALVINGS].map(|h| (h, std::cell::OnceCell::new()));
        let cells_k = |tier: usize| {
            let (halvings, read) = read_cells.get(tier)?;
            read.get_or_init(|| {
                let f = [a, b]
                    .get(k)
                    .copied()
                    .zip(charts.get(k))
                    .and_then(|(f, c)| own_region(f, c.as_ref()));
                let cells = near_cells(s, f, wide, s.point(foot), past, *halvings);
                let about =
                    (2.0 * allowed + (s.point(foot) - v).length()) * (1.0 + 16.0 * f64::EPSILON);
                // `P` of the face's points within `past` of `S(foot)` lies within `past`
                // of `P(S(foot))` (the plane's coordinates are a projection): the cells
                // crossing the ball's sphere are cut to that disc.
                let (cx, cy) = plane_at(s, foot, v, [e1, e2])?;
                let centre = Point2::new(cx.mid(), cy.mid());
                let r = (past + (cx.hi - cx.lo).max(cy.hi - cy.lo)) * (1.0 + 16.0 * f64::EPSILON);
                let hull = plane_hull(s, &cells, v, [e1, e2], about, Some((centre, r)))?;
                Some((cells, hull))
            })
            .as_ref()
        };
        // The box's graph is read once for both `K`s (review chart-review-5 N2).
        let boxed = std::cell::OnceCell::new();
        let graph = |tier: usize| {
            let covers_k = |u: &[Point2]| {
                cells_k(tier).is_some_and(|(_, hull)| covers(s, u, hull, v, [e1, e2]))
            };
            let near = || {
                let (cells, hull) = cells_k(tier)?;
                let growth = |u0: &[Point2], cell| domain_growth(s, u0, hull, cell, v, [e1, e2]);
                graph_domain(wide, cells, foot, growth, covers_k)
            };
            graph_over(s, wide, foot, [e1, e2, n], &boxed, covers_k, near)
        };
        let Some(Graph {
            h,
            up,
            grad: (gx, gy),
        }) = graph(0).or_else(|| graph(1))
        else {
            return Local::Open;
        };
        if let Some(x) = graph_hessians.get_mut(k) {
            *x = Some(h);
        }
        hmag = h.iter().map(|x| x.mag()).fold(hmag, f64::max);
        // The height over a planar point is within sqrt(1 + |grad h|^2) of the distance
        // along the normal.
        let steep = (gx.mag() * gx.mag() + gy.mag() * gy.mag() + 1.0).sqrt();
        if let (Some(c), Some(g), Some(l), Some(x)) = (
            ccw.get_mut(k),
            grads.get_mut(k),
            lifts.get_mut(k),
            slopes.get_mut(k),
        ) {
            *x = steep;
            *c = up;
            *g = (gx, gy);
            *l = steep * (s.point(foot) - v).length();
        }
    }
    // The least ball a shared edge's band may take, and each face's centred slope over it
    // (`edge_ball`), read once and only where the slopes over the whole ball do not fit.
    let least_ball = (beat / rim).max(least);
    let read_centred = std::cell::OnceCell::new();
    let centred = || {
        *read_centred.get_or_init(|| {
            let [ca, cb] = [(sa, own[0], feet[0]), (sb, own[1], feet[1])].map(|(s, o, foot)| {
                let off = (s.point(foot) - v).length();
                centred_slope(s, o, foot, least_ball + off, [e1, e2, n])
            });
            ca.zip(cb).map(|(a, b)| [a, b])
        })
    };
    // Each face's arcs from the vertex for points at least `inner` from it (each edge from
    // its own end, module doc), and its sector between them.
    // A face passing twice (module doc, "A face passing twice"): only where each other pass's
    // sector shares no bin with the other face's whole sector, the main passes' arcs.
    // perf: two more arcs and sectors a face passing twice, at its vertices only.
    let arcs = |inner: f64| -> Option<[[(f64, f64); 2]; 2]> {
        let main_arcs = [
            passage_arcs(&pa, jumps[0].as_ref(), v, inner, [ie1, ie2])?,
            passage_arcs(&pb, jumps[1].as_ref(), v, inner, [ie1, ie2])?,
        ];
        if xa.is_empty() && xb.is_empty() {
            return Some(main_arcs);
        }
        let mut whole = [sector(main_arcs[0], ccw[0])?, sector(main_arcs[1], ccw[1])?];
        let mut extra = [Vec::new(), Vec::new()];
        for (k, xs) in [&xa, &xb].into_iter().enumerate() {
            for (p, j) in xs {
                let arcs = passage_arcs(p, j.as_ref(), v, inner, [ie1, ie2])?;
                let sec = sector(arcs, *ccw.get(k)?)?;
                whole.get_mut(k)?.join(&sec);
                extra.get_mut(k)?.push(sec);
            }
        }
        for (k, xs) in extra.iter().enumerate() {
            let other = whole.get(1 - k)?;
            if xs.iter().any(|x| x.meets(other, other)) {
                return None;
            }
        }
        Some(main_arcs)
    };
    let sectors = |arcs: &[[(f64, f64); 2]; 2]| -> Option<[Dirs; 2]> {
        Some([sector(arcs[0], ccw[0])?, sector(arcs[1], ccw[1])?])
    };
    // The apexes' offset (module doc, "Smear"): the contact's apex, read below; the edges'
    // ends are read by each edge's own arc. The pole face's linear part goes with it: it lifts
    // every point of the ball by at most `lean r + gap` past the quadratic bound (zero without
    // a pole face).
    let mut e = lean_lift;
    // The inner disc (module doc, "The inner disc"): the widest radius `x` past the apexes'
    // offset `e` whose bound `(x + hmag x^2 / 2 + e + gap)(1 + 16 eps)` is within the
    // allowance, the larger root of `hmag x^2 / 2 + x = room'`, rounded down.
    // Over the bisector a common point also rises by at most `tilt x` (module doc, "The
    // plane"): the bound is `((1 + tilt) x + hmag x^2 / 2 + e + gap)`, and its root the
    // larger of `hmag x^2 / 2 + (1 + tilt) x = room'`.
    let rise = 1.0 + tilt;
    let inner_for = |e: f64| -> Option<f64> {
        let left = allowed / (1.0 + 16.0 * f64::EPSILON) - e - gap;
        let x = 2.0 * left / (rise + (rise * rise + 2.0 * hmag * left).sqrt())
            * (1.0 - 4.0 * f64::EPSILON);
        (x.is_finite() && x > e.max(seam)).then_some(x)
    };
    // A shared edge decides the band beside it from the sectors alone (module doc), before
    // the contact at the vertex is read: a smooth joint, tangent all along `E`, has no
    // isolated contact there for the cone to separate.
    if let Some(inner) = inner_for(e)
        && let in_edges =
            (rise * inner + 0.5 * hmag * inner * inner + e + gap) * (1.0 + 16.0 * f64::EPSILON)
        && in_edges <= allowed
    {
        let face_gaps = pole_reads
            .each_ref()
            .map(|x| x.as_ref().map_or(0.0, |x| x.gap));
        let pole_regions = pole_regions(&pole_reads, poles, pole_reach, v);
        let reach = Reach {
            v,
            r,
            in_bound: in_edges,
            smear: fmath::asin(e / inner) + 1e-9,
            slopes,
            gap,
            allowed,
            least: least_ball,
            seam,
            inner,
            face_gaps,
            pole_regions,
        };
        let all = Dirs(vec![true; BINS]);
        if let Some(arcs) = arcs(inner)
            && let Some([sec_a, sec_b]) = sectors(&arcs)
            && let [arcs_a, arcs_b] = &arcs
            && let Some(ball) = edge_ball(
                body,
                [a, b],
                [&pa, &pb],
                ccw,
                [arcs_a, arcs_b],
                [jumps[0].as_ref(), jumps[1].as_ref()],
                [&sec_a, &sec_b],
                &all,
                reach,
                &centred,
                trims,
            )
        {
            return ball;
        }
    }
    let mut cone_dirs = Dirs::none();
    // The height difference's gradient over the disc.
    let (dx, dy) = (grads[0].0 - grads[1].0, grads[0].1 - grads[1].1);
    // With both faces read by their factors the apart cone is not tried, a caution only
    // (module doc, "Two faces collapsed to the vertex"): the pair is always expanded.
    let both_poles = matches!(pole_reads, [Some(_), Some(_)]);
    let apart = if both_poles { None } else { cone(dx, dy) };
    let tangent = if let Some((g0, gl)) = apart {
        // Apart: D is monotone along every gradient of the box, so its zeros in the disc
        // are one curve; two of them differ by a direction square to a gradient of the box
        // (mean value theorem), both ways.
        let half = core::f64::consts::FRAC_PI_2;
        cone_dirs.arc(g0 + half, gl);
        cone_dirs.arc(g0 - half, gl);
        // The curve's point nearest the vertex's projection: within |D(0)| / |grad D|.
        let least = (dx.mig() * dx.mig() + dy.mig() * dy.mig()).sqrt();
        if least.is_nan() || least <= 0.0 {
            return Local::Open;
        }
        if let Some(k) = pole_reads.iter().position(Option::is_some) {
            // One face read by its pole factor (rows `PF2643`, `PF2704`; module doc, "A pole
            // face past its band"). Its height is read only over the region of its own box
            // about `A'`, bounded by the along lines at either end of the box, which may bend
            // out: a segment from a zero toward `V'` may leave that region (a side bending
            // away from the face, `a_pole_face_s_side_bending_out_leaves_the_segment_to_its_pole`),
            // and with a seam no graph is claimed inside the disc of radius `seam` about `V'`.
            // So the segment is taken toward `A'` and cut at the circle of radius
            // `s = max(seam, |A - V|)` about `V'`, which holds `A'`: for a zero `y` at
            // `|y - V'| >= inner > s`, the segment from `y` to `A'` meets that circle once, at
            // `c`, and `[c, y]` lies outside the disc (row `PF2643`). Where `y`'s direction
            // from `A'` is in none of the pole face's side directions (`PoleRead::sides`),
            // the ray from `A'` through `y` meets neither bounding along line, and the region
            // at each plane distance `ρ` from `A'` is one arc between them (the level set
            // `{ρ = ρ0}` one curve over the whole side, turning one way), so `[c, y]` lies
            // over the region and, in the regular face's convex graph domain, over both
            // graphs (`A'` within twice the allowance of `V'`, as the apexes are). There
            // `|D(c)| <= B`, the two faces' heights on the circle ([`seam_heights`]), and by
            // the mean value theorem `|grad D(ξ) . (y - c)| = |D(c)| <= B`, so `y - V'`
            // (`= (y - c) + (c - V')`, `|c - V'| <= s`) is within `s + B / m` of the line
            // square to `grad D(ξ)`, and `y`'s direction from `V'` within
            // `asin((s + B / m) / |y - V'|)` of it: with `e >= s + B / m` the cone's smear
            // holds every such zero. A zero in a side direction is not read so: those
            // directions join the cone, seen from `V'` within `asin(|A - V| / |y - V'|)` of
            // their direction from `A'`, which the smear holds too (`e >= |A - V|`).
            let (Some(Some(read)), Some(Some(p))) = (pole_reads.get(k), poles.get(k)) else {
                return Local::Open;
            };
            let [ax, ay, az] = p.apex();
            let off = (Point3::new(ax, ay, az) - v).length() * (1.0 + 4.0 * f64::EPSILON);
            if off > 2.0 * allowed {
                return Local::Open;
            }
            let s = seam.max(off);
            let Some(b) = seam_heights(&pole_reads, poles, lifts, grads, v, n, s) else {
                return Local::Open;
            };
            e = e.max((s + b / least) * (1.0 + 16.0 * f64::EPSILON));
            for (x, y) in cone_dirs.0.iter_mut().zip(&read.sides.0) {
                *x |= *y;
            }
        } else {
            // Both faces graphs over convex domains holding `V'` and every zero in the ball:
            // the segment from `V'` to a zero lies over both, and `|D(V')|` is within the two
            // lifts.
            e = e.max((lifts[0] + lifts[1]) / least);
        }
        false
    } else {
        // Not apart: the common tangency nearest the feet is the apex. A face read by its
        // pole factor is tangent to the plane at its pole `A`, which is then the apex, and
        // both faces are expanded about `A` (review condition 7; module doc, "A face
        // collapsed to the vertex").
        if let [Some(ra), Some(rb)] = &pole_reads {
            // Both faces read by their factors about the one pole (module doc, "Two faces
            // collapsed to the vertex").
            let Some((t, straddle)) = pole_pair([ra, rb], poles.iter().flatten().next(), v) else {
                return Local::Tangent { vertex, at: v, r };
            };
            e = e.max(t.off);
            let Some(inner) = inner_for(e) else {
                return Local::Tangent { vertex, at: v, r };
            };
            // The neighbouring bins hold a face's direction only past `straddle`: nothing is
            // proved within it, so the corner is open (review re-check of 12-10).
            if inner <= straddle {
                return Local::Open;
            }
            let need = 2.0 * (t.d0 + t.g * inner) / (inner * inner);
            for (x, q) in cone_dirs.0.iter_mut().zip(&t.q) {
                *x = q.is_some_and(|q| !(q.lo > need || q.hi < -need));
            }
            true
        } else if let Some(k) = pole_reads.iter().position(Option::is_some) {
            let (Some(Some(read)), Some(Some(p))) = (pole_reads.get(k), poles.get(k)) else {
                return Local::Tangent { vertex, at: v, r };
            };
            let regular = if k == 0 {
                (sb, own[1], feet[1])
            } else {
                (sa, own[0], feet[0])
            };
            // With a seam the run's points are `M`'s moved by up to `gap`: a point read in one
            // bin's directions from `A'` may lie in a neighbour's past the inner disc. The inner
            // disc's radius about `V'` is past `seam`, so about `A'` past `seam - off`, `off`
            // bounding `|A' - V'|`, and the direction from `A'` moves by at most
            // `asin(gap / (seam - off - gap))`: each bin takes the hull over its neighbours
            // within that angle (row `PF2643`; review of 12-10: measured from `A'`).
            let straddled;
            let read = if seam > 0.0 && read.gap > 0.0 {
                let [ax, ay, az] = p.apex();
                let off = (Point3::new(ax, ay, az) - v).length() * (1.0 + 4.0 * f64::EPSILON);
                let room = (seam - off - read.gap) * (1.0 - 4.0 * f64::EPSILON);
                let sine = if room > read.gap {
                    (read.gap / room * (1.0 + 4.0 * f64::EPSILON)).min(1.0)
                } else {
                    1.0
                };
                straddled = PoleRead {
                    bins: straddle(&read.bins, fmath::asin(sine)),
                    ..read.clone()
                };
                &straddled
            } else {
                read
            };
            let Some(mut t) = pole_tangent(read, p, regular, [e1, e2, n], v, r, k == 0) else {
                return Local::Tangent { vertex, at: v, r };
            };
            // The pole face's gap moves the point compared along the plane, anywhere in the
            // ball: the regular face's height there by its gradient bound over the ball times
            // `gap` (row `PF2654`; review of 12-10: not `T`'s gradient).
            let (gx, gy) = grads
                .get(1 - k)
                .copied()
                .unwrap_or_else(|| (Ivl::from(0.0), Ivl::from(0.0)));
            let g_ball = (gx.mag() * gx.mag() + gy.mag() * gy.mag()).sqrt();
            t.d0 = (t.d0 + g_ball * read.gap) * (1.0 + 16.0 * f64::EPSILON);
            if !t.d0.is_finite() {
                return Local::Tangent { vertex, at: v, r };
            }
            e = e.max(t.off);
            let Some(inner) = inner_for(e) else {
                return Local::Tangent { vertex, at: v, r };
            };
            // A bin keeps no zero past the inner disc where |q| inner^2 / 2 > D_0 + g inner.
            let need = 2.0 * (t.d0 + t.g * inner) / (inner * inner);
            for (x, q) in cone_dirs.0.iter_mut().zip(&t.q) {
                *x = q.is_some_and(|q| !(q.lo > need || q.hi < -need));
            }
            true
        } else {
            let Some((ta, tb)) = general::tangency([sa, sb], feet) else {
                return Local::Tangent { vertex, at: v, r };
            };
            let (pta, ptb) = (sa.point(ta), sb.point(tb));
            let (Some(nta), Some(ntb)) = (
                sa.normal(ta, [Approach::Above; 2]),
                sb.normal(tb, [Approach::Above; 2]),
            ) else {
                return Local::Tangent { vertex, at: v, r };
            };
            let scale = v.x.abs().max(v.y.abs()).max(v.z.abs()).max(1.0);
            let d0 = 2.0 * (pta - ptb).length() + 1024.0 * f64::EPSILON * scale;
            let g = nta.as_vec().cross(ntb.as_vec()).length() + 16.0 * f64::EPSILON;
            let off = (pta - v).length();
            e = e.max(off);
            let Some(inner) = inner_for(e) else {
                return Local::Tangent { vertex, at: v, r };
            };
            // Each face keeps its graph's Hessian, which bounds its height over the plane's
            // polygon `K` the segments from `T` run in (review chart-review-4 F2): a box read
            // about `T` alone is not tied to that graph. A pole face has no such graph (its
            // pole chart is singular at the pole): its contact is left `Tangent`.
            let [Some(ha), Some(hb)] = graph_hessians else {
                return Local::Tangent { vertex, at: v, r };
            };
            let m = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
            // A bin keeps no zero past the inner disc where |q| inner^2 / 2 > |D_0| + |g| inner.
            let need = 2.0 * (d0 + g * inner) / (inner * inner);
            #[allow(clippy::cast_precision_loss)]
            let step = core::f64::consts::TAU / BINS as f64;
            for (i, x) in cone_dirs.0.iter_mut().enumerate() {
                #[allow(clippy::cast_precision_loss)]
                let t0 = i as f64 * step;
                let (c, s) = cos_sin(t0, t0 + step);
                let q = m[0] * c * c + Ivl::from(2.0) * m[1] * c * s + m[2] * s * s;
                *x = !(q.lo > need || q.hi < -need);
            }
            true
        }
    };
    let Some(inner) = inner_for(e) else {
        return if tangent {
            Local::Tangent { vertex, at: v, r }
        } else {
            Local::Open
        };
    };
    // The inner disc's bound: a point of both faces whose projection lies within `inner`
    // of the vertex's lies within `inner` plus its height over the plane of the vertex.
    let lift = tilt * inner + 0.5 * hmag * inner * inner + e;
    let in_bound = (inner + lift + gap) * (1.0 + 16.0 * f64::EPSILON);
    if e >= inner || in_bound > allowed {
        return if tangent {
            Local::Tangent { vertex, at: v, r }
        } else {
            Local::Open
        };
    }
    let smear = fmath::asin(e / inner) + 1e-9;
    // The sectors from each edge's own end (module doc, "Each edge from its own end"), the
    // contact's cone widened about its apex.
    let Some(arcs) = arcs(inner) else {
        return Local::Open;
    };
    let Some([sec_a, sec_b]) = sectors(&arcs) else {
        return Local::Open;
    };
    let [arcs_a, arcs_b] = &arcs;
    let ca = cone_dirs.widened(smear);
    // A shared edge decides the band beside it (module doc), the cone read outside it.
    let face_gaps = pole_reads
        .each_ref()
        .map(|x| x.as_ref().map_or(0.0, |x| x.gap));
    let pole_regions = pole_regions(&pole_reads, poles, pole_reach, v);
    let reach = Reach {
        v,
        r,
        in_bound,
        smear,
        slopes,
        gap,
        allowed,
        least: least_ball,
        seam,
        inner,
        face_gaps,
        pole_regions,
    };
    if let Some(ball) = edge_ball(
        body,
        [a, b],
        [&pa, &pb],
        ccw,
        [arcs_a, arcs_b],
        [jumps[0].as_ref(), jumps[1].as_ref()],
        [&sec_a, &sec_b],
        &cone_dirs,
        reach,
        &centred,
        trims,
    ) {
        return ball;
    }
    if cone_dirs.is_empty() || !ca.meets(&sec_a, &sec_b) {
        Local::Ball {
            at: v,
            r,
            inner: in_bound,
        }
    } else if tangent {
        Local::Tangent { vertex, at: v, r }
    } else {
        Local::Open
    }
}

/// A bound `B` on `|D| = |h_a - h_b|` on the circle of radius `seam` about `V'`: the seam
/// disc's (row `PF2643`), or the apart cone's cut circle, at least `|A - V|` (row `PF2704`).
/// A pole face's points there lie within `2 seam` of `A'` in the plane
/// (`|A' - V'| <= seam`) and so within `|n . (A - V)| + kmax ρ² + lean ρ + gap` of `V`'s
/// plane; a regular face's within `lift + G seam`, `lift` its height bound at `V'` and `G`
/// its gradient bound. `None` where both faces are pole faces (left to the two-pole read).
fn seam_heights(
    reads: &[Option<PoleRead>; 2],
    poles: &[Option<PoleFactor>; 2],
    lifts: [f64; 2],
    grads: [(Ivl, Ivl); 2],
    v: Point3,
    n: Vec3,
    seam: f64,
) -> Option<f64> {
    let mut b = 0.0_f64;
    let mut regular = 0;
    for (k, (lift, (gx, gy))) in lifts.into_iter().zip(grads).enumerate() {
        if let (Some(Some(read)), Some(Some(p))) = (reads.get(k), poles.get(k)) {
            let [ax, ay, az] = p.apex();
            let up = (Point3::new(ax, ay, az) - v).dot(n).abs();
            let rho = 2.0 * seam;
            b += up + read.kmax * rho * rho + read.lean * rho + read.gap;
        } else {
            regular += 1;
            let g = (gx.mag() * gx.mag() + gy.mag() * gy.mag()).sqrt();
            b += lift + g * seam;
        }
    }
    let b = b * (1.0 + 16.0 * f64::EPSILON);
    (regular == 1 && b.is_finite()).then_some(b)
}

/// The vertex, the two faces' feet at it and uv boxes, and the plane a ball there is read
/// over (module doc, "The plane"): the first face's tangent plane at its foot, `e1, e2, n`.
struct At {
    v: Point3,
    feet: [Point2; 2],
    own: [Option<Extent2d>; 2],
    frame: [Vec3; 3],
    /// A face's surface charted afresh about the vertex ([`regular_chart`], a sphere's);
    /// `None` where the face's own is read.
    charts: [Option<Surface>; 2],
    /// A face read by its pole factor at the vertex ([`pole_foot`], Reader A); the plane is
    /// then that pole's.
    poles: [Option<PoleFactor>; 2],
    /// The lesser of the two heights' gradient magnitudes at their feet over the plane
    /// ([`foot_grad`]): zero where the plane is the first face's tangent plane, the faces'
    /// tilt from it where it is the bisector of their normals (module doc, "The plane").
    tilt: f64,
}

impl At {
    /// The surfaces as the ball reads them: each face's own (`given`), or its [`regular_chart`].
    fn surfaces<'s>(&'s self, given: [&'s Surface; 2]) -> [&'s Surface; 2] {
        let [a, b] = given;
        let [ca, cb] = &self.charts;
        [ca.as_ref().unwrap_or(a), cb.as_ref().unwrap_or(b)]
    }
}

/// A sphere charted about `v` afresh (module doc, "Spheres", row `PF2297`): the same sphere
/// (centre, radius and sense) on a frame whose polar axis is square to the direction from
/// the centre to `v`, which then lies on its equator at `(1/2, 1/2)`. Its own chart is
/// singular at the poles and stretched near them (a vertex at or beside a pole has no
/// first-order ellipse there, or one wider than a turn), while about the equator its first
/// form is `r^2` times a constant over every ball the corner reads. Its points are the
/// sphere's (each the same point of space), so every claim the ball proves of it holds of
/// the face, whose points it holds; it is read whole (no uv box of the face's applies to
/// it). Chosen from the surface's kind, before anything is read. `None` where `s` is not a
/// sphere, or the frame has no direction (`v` at the centre).
fn regular_chart(s: &Surface, v: Point3) -> Option<(Surface, Point2)> {
    let Surface::Sphere(sp) = s else {
        return None;
    };
    let f = sp.frame();
    let out = v - f.origin();
    // The polar axis: of the old frame's axes, the one least along `out` (any square to it
    // would do); the frame takes `x` toward `-out`, so `v` lies at `u = 1/2` (the
    // sphere's `-X`), latitude 0.
    let axes = [f.x().as_vec(), f.y().as_vec(), f.z().as_vec()];
    let pole = axes
        .into_iter()
        .min_by(|p, q| p.dot(out).abs().total_cmp(&q.dot(out).abs()))?;
    let frame = scx_num::frame::Frame::new(f.origin(), pole.cross(out), -out)?;
    let turned = scx_surface::Sphere::new(frame, sp.radius(), sp.sense()).ok()?;
    Some((Surface::Sphere(turned), Point2::new(0.5, 0.5)))
}

/// Whether faces `a` and `b`, sharing an edge at `vertex` used once by each, have their
/// surfaces' normals the same way through the body (the loops run that edge opposite ways,
/// each about its surface's own normal): `Some(true)` so, `Some(false)` where one surface is
/// reversed against the other; `None` where they share no such edge at `vertex`.
fn consistent_at(a: Face<'_>, b: Face<'_>, vertex: VertexId) -> Option<bool> {
    let uses = |f: Face<'_>| {
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .filter(|u| u.edge().ends().contains(&vertex) && u.edge().fins().len() == 2)
            .map(|u| (u.edge().id(), u.sense()))
            .collect::<Vec<_>>()
    };
    let on_b = uses(b);
    uses(a)
        .into_iter()
        .find_map(|(e, s)| on_b.iter().find(|(x, _)| *x == e).map(|(_, t)| s != *t))
}

/// [`At`] for faces `a` and `b` (read as `sa` and `sb`) at `vertex`; `None` where a face has
/// no foot there or the first has no normal at its foot.
fn at_vertex(
    body: &Brep,
    [a, b]: [Face<'_>; 2],
    [sa, sb]: [&Surface; 2],
    vertex: VertexId,
    read_poles: bool,
    bisect: bool,
) -> Option<At> {
    let v = body.vertex(vertex)?.point();
    let mut feet = [foot(a, vertex)?, foot(b, vertex)?];
    let mut poles = [None, None];
    if read_poles {
        for (k, (f, s)) in [(a, sa), (b, sb)].into_iter().enumerate() {
            if let Some((at, p)) = pole_foot(f, s, vertex, None)
                && let (Some(x), Some(y)) = (feet.get_mut(k), poles.get_mut(k))
            {
                (*x, *y) = (at, Some(p));
            }
        }
    }
    // Both faces collapsed to the vertex (module doc, "Two faces collapsed to the vertex",
    // row `PF2624`): the second is factored again in the first's frame, so both are read
    // over one plane; open unless that frame is the first's, bit for bit, and the two poles
    // are one point.
    if let [Some(first), Some(_)] = &poles {
        poles[1] = Some(second_pole(sb, feet[1], first)?);
    }
    if let Some(p) = poles.iter().flatten().next() {
        let [e1, e2, n] = p.frame().map(|[x, y, z]| Vec3::new(x, y, z));
        return Some(At {
            v,
            feet,
            own: [a.uv_box(), b.uv_box()],
            frame: [e1, e2, n],
            charts: [None, None],
            poles,
            tilt: 0.0,
        });
    }
    let mut own = [(a, sa), (b, sb)].map(|(f, s)| across_seam(f, s, vertex, f.uv_box()));
    let mut charts = [None, None];
    for (k, s) in [sa, sb].into_iter().enumerate() {
        if let (Some(f), Some(o), Some(c)) = (feet.get_mut(k), own.get_mut(k), charts.get_mut(k))
            && let Some((turned, at)) = regular_chart(s, v)
        {
            (*f, *o, *c) = (at, None, Some(turned));
        }
    }
    let first = charts[0].as_ref().unwrap_or(sa);
    let second = charts[1].as_ref().unwrap_or(sb);
    let na = first
        .normal(feet[0], [Approach::Above; 2])
        .map(scx_num::vector3d::UnitVec3::as_vec)?;
    // The plane (module doc, "The plane"): the first face's tangent plane, or where `bisect`,
    // the bisector of the two normals at the feet (the second's taken the way nearer the
    // first's), over which two faces meeting at any angle short of a fold are both graphs.
    // Sizing and frame only: every graph test and bound below is proved in whatever frame
    // this is.
    // perf: one more normal and two jets at the feet a ball (rig 15513's corners now prove,
    // whose walks they take out; docs/research/88 "check-undecided-14 slice 1").
    let n = if bisect {
        let nb = second
            .normal(feet[1], [Approach::Above; 2])
            .map(scx_num::vector3d::UnitVec3::as_vec)?;
        // Where the faces share an edge at the vertex, each used once, the second's normal is
        // taken the same way through the body as the first's (the loops run that edge opposite
        // ways), not the way nearer it: at a crease whose normals are more than a right
        // angle apart (a V groove's flanks, 120 degrees: row PF5823) the nearer way's
        // bisector lies between the faces' own directions from the edge, both faces fall on
        // one side of the edge over it, and the shared edge's band ("A shared edge decides
        // its own band") never holds. Over the body's bisector the two lie either side.
        let nb = match consistent_at(a, b, vertex) {
            Some(false) => -nb,
            None if na.dot(nb) < 0.0 => -nb,
            Some(true) | None => nb,
        };
        Vec3::from((na + nb).normalized()?)
    } else {
        na
    };
    let seed = if n.x.abs() < 0.6 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let e1 = Vec3::from((seed - n * seed.dot(n)).normalized()?);
    let frame = [e1, n.cross(e1), n];
    // The tilt: zero over the first face's own tangent plane (as before the bisector); over
    // the bisector the lesser of the two gradients at the feet, each proved, or none.
    let tilt = if bisect {
        let ga = foot_grad(first, feet[0], frame);
        let gb = foot_grad(second, feet[1], frame);
        match (ga, gb) {
            (Some(x), Some(y)) => x.min(y),
            (Some(x), None) | (None, Some(x)) => x,
            (None, None) => return None,
        }
    } else {
        0.0
    };
    Some(At {
        v,
        feet,
        own,
        frame,
        charts,
        poles,
        tilt,
    })
}

/// Face `f`'s uv box `own` (of surface `s`) as the ball reads it about `vertex`: where the
/// face's seam runs into the vertex ([`pass_uses`], row `PF2850`), its points beside the vertex
/// lie at both ends of the box across the seam's closed direction, so the box runs on a
/// period past each end there (the same points: the surface repeats over the period) and a
/// chart about the foot holds the face's points on both sides of the seam. Otherwise `own`.
fn across_seam(
    f: Face<'_>,
    s: &Surface,
    vertex: VertexId,
    own: Option<Extent2d>,
) -> Option<Extent2d> {
    let own = own?;
    if !seamed_at(f, vertex) {
        return Some(own);
    }
    period_past(s, Some(own))
}

/// `own` run on a period past each end along each closed direction of `s` ([`across_seam`]).
fn period_past(s: &Surface, own: Option<Extent2d>) -> Option<Extent2d> {
    let own = own?;
    let d = s.domain();
    let [pu, pv] = [d.u.period(), d.v.period()].map(|p| p.unwrap_or(0.0));
    Extent2d::from_bounds(
        own.x_min() - pu,
        own.y_min() - pv,
        own.x_max() + pu,
        own.y_max() + pv,
    )
}

/// The ends at `vertex` of each of face's passes `ways` ([`passes`]): each pass's out use's
/// start and in use's end, on surface `s`'s parameters, each moved by a period along a closed
/// direction where that puts it nearer `foot` ([`period_moved`], its sides rounded outward),
/// with whether any was moved (row `PF5395`). `None` where a use has no pcurve or an end lies
/// more than a period from the foot.
fn pass_ends(
    s: &Surface,
    ways: &[(scx_brep::Use<'_>, scx_brep::Use<'_>)],
    vertex: VertexId,
    foot: Point2,
) -> Option<(Vec<Extent2d>, bool)> {
    let d = s.domain();
    let periods = [d.u.period(), d.v.period()];
    let mut moved = false;
    let mut out = Vec::new();
    for &(w, u) in ways {
        for e in [use_end(w, vertex, true)?, use_end(u, vertex, false)?] {
            let mut b = Extent2d::from_point(e)?;
            for (k, (p, (x, f))) in periods
                .iter()
                .zip([(e.x, foot.x), (e.y, foot.y)])
                .enumerate()
            {
                let Some(p) = *p else { continue };
                let m = ((f - x) / p).round();
                if m.abs() > 1.0 {
                    return None;
                }
                if m != 0.0 {
                    b = period_moved(b, k, m * p)?;
                    moved = true;
                }
            }
            out.push(b);
        }
    }
    Some((out, moved))
}

/// Whether face `f`'s seam runs into `vertex` ([`across_seam`], row `PF2850`).
fn seamed_at(f: Face<'_>, vertex: VertexId) -> bool {
    f.loops().flat_map(scx_brep::Loop::uses).any(|u| {
        super::seam(u.edge(), f)
            && (u.edge().start().id() == vertex || u.edge().end().id() == vertex)
    })
}

/// The dropped end runs `toward` of face `f` (surface `s`) read about `foot` (row `PF2838`):
/// where the face's seam runs into `vertex` ([`across_seam`]), each run moved a period either
/// way along each closed direction, or not at all, whichever puts its middle nearest the
/// foot, its moved sides rounded outward (the same points: the surface repeats over the
/// period). A run beside the foot across the seam is then read there, not a period away at
/// the box's other end, where its hull with the foot would span the whole period. `toward`
/// as given otherwise.
// perf: one walk of the face's loops per call (`seamed_at`), and at a seam vertex three
// candidate boxes per run and closed direction (row PF2838).
fn runs_about(
    f: Face<'_>,
    s: &Surface,
    vertex: VertexId,
    foot: Point2,
    toward: &[Extent2d],
) -> Vec<Extent2d> {
    if !seamed_at(f, vertex) {
        return toward.to_vec();
    }
    let d = s.domain();
    let periods = [d.u.period(), d.v.period()];
    toward
        .iter()
        .filter_map(|&b| {
            let mut b = b;
            for (k, p) in periods.into_iter().enumerate() {
                let Some(p) = p else {
                    continue;
                };
                let off = |x: Extent2d| {
                    let m = x.mid();
                    if k == 0 {
                        (m.x - foot.x).abs()
                    } else {
                        (m.y - foot.y).abs()
                    }
                };
                b = [Some(b), period_moved(b, k, p), period_moved(b, k, -p)]
                    .into_iter()
                    .flatten()
                    .min_by(|x, y| off(*x).total_cmp(&off(*y)))?;
            }
            Some(b)
        })
        .collect()
}

/// `b` moved by `d` along axis `k`, its sides rounded outward by the move's rounding.
fn period_moved(b: Extent2d, k: usize, d: f64) -> Option<Extent2d> {
    let side = |lo: f64, hi: f64| {
        let r = 4.0 * f64::EPSILON * (d.abs() + lo.abs().max(hi.abs()));
        (lo + d - r, hi + d + r)
    };
    if k == 0 {
        let (lo, hi) = side(b.x_min(), b.x_max());
        Extent2d::from_bounds(lo, b.y_min(), hi, b.y_max())
    } else {
        let (lo, hi) = side(b.y_min(), b.y_max());
        Extent2d::from_bounds(b.x_min(), lo, b.x_max(), hi)
    }
}

/// Face `f`'s uv box `uv` run on a period past each end across a seam that runs into `vertex`
/// ([`across_seam`]); `uv` where none does.
pub(super) fn seam_box(f: Face<'_>, s: &Surface, vertex: VertexId, uv: Extent2d) -> Extent2d {
    across_seam(f, s, vertex, Some(uv)).unwrap_or(uv)
}

/// The copies a period away of a hole `h` of face `f` about `vertex` (row `PF2850`): where the
/// face's seam runs into the vertex, the hole ([`hole`], read on [`seam_box`]) holds the face's
/// points either side of the seam, and those past the box's end are the points at its other
/// end, a period back (the surface repeats over the period, so each copy's image is the
/// hole's, in the ball by the same proof). Empty where no seam runs into the vertex.
pub(super) fn seam_copies(
    f: Face<'_>,
    s: &Surface,
    vertex: VertexId,
    h: Extent2d,
) -> Vec<Extent2d> {
    let Some(own) = f.uv_box() else {
        return Vec::new();
    };
    if seam_box(f, s, vertex, own) == own {
        return Vec::new();
    }
    let d = s.domain();
    period_copies(h, own, [d.u.period(), d.v.period()])
}

/// The copies of `h` a period either way along each axis with one (`periods`, `u` then
/// `v`) that meet `own`, each moved by [`period_moved`], its moved sides rounded outward so
/// that it holds every point of `h` moved exactly (row `PF2913`).
fn period_copies(h: Extent2d, own: Extent2d, periods: [Option<f64>; 2]) -> Vec<Extent2d> {
    let mut out = Vec::new();
    for (k, p) in periods.into_iter().enumerate() {
        let Some(p) = p else {
            continue;
        };
        for shift in [-p, p] {
            if let Some(c) = period_moved(h, k, shift)
                && c.intersect(own).is_some()
            {
                out.push(c);
            }
        }
    }
    out
}

/// The one pole of `s` whose side holds `foot` (Reader A, row `PF2382`): `s` a NURBS
/// surface, `foot`'s parameter across that pole's side its end. The fan may lean off its
/// plane (row `PF2515`, [`scx_nurbs_surface::NurbsSurface::leaning_pole_factors`]): the
/// reading's `lean` holds it, and [`pole_read`] widens every bound by it. `None` where none
/// does, or two do (a foot at a corner of two collapsed sides).
#[cfg(test)]
fn pole_at_foot(s: &Surface, foot: Point2) -> Option<PoleFactor> {
    pole_at_foot_about(s, foot, None)
}

/// The pole factor of the collapsed side `foot` lies on, bit for bit, the
/// factor read in the frame `about` where it is given
/// ([`scx_nurbs_surface::NurbsSurface::pole_factors_about`], row `PF2624`).
fn pole_at_foot_about(
    s: &Surface,
    foot: Point2,
    about: Option<[[f64; 3]; 3]>,
) -> Option<PoleFactor> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let factors = match about {
        Some(frame) => net.pole_factors_about(frame),
        None => net.leaning_pole_factors(),
    };
    let mut on = factors.into_iter().filter(|p| {
        let c = match p.across() {
            ParamAxis::U => foot.x,
            ParamAxis::V => foot.y,
        };
        c == p.end()
    });
    let one = on.next()?;
    on.next().is_none().then_some(one)
}

/// The second face's pole at `foot` factored in the frame of `first`, the first face's pole at
/// the same vertex (module doc, "Two faces collapsed to the vertex", row `PF2624`): `None`
/// unless its frame is `first`'s bit for bit (its surface's normal there on `n`'s side); a
/// pole elsewhere is read about `first`'s, the move in its face gap (row `PF2850`).
fn second_pole(s: &Surface, foot: Point2, first: &PoleFactor) -> Option<PoleFactor> {
    let second = pole_at_foot_about(s, foot, Some(first.frame()))?;
    if second.frame() != first.frame() {
        return None;
    }
    if second.apex() == first.apex() {
        return Some(second);
    }
    // Two poles a few ulps apart (row `PF2850`, the pf87 dome's halves): the second read about
    // the first's, the move carried in its face gap.
    second.moved_to(first.apex())
}

/// How many cells along its side a pole's band is read over ([`pole_read`]). A choice of
/// method: each cell's reading is an enclosure, and a cell not read leaves the corner open.
const POLE_CELLS: u32 = 32;

/// How many times [`pole_read`] halves a cell along its side that it cannot read whole: its
/// cells are at least `2^-7` of the [`POLE_CELLS`]. A choice of method, not a tolerance:
/// every cell is read by its own enclosures, so it widens no bound; it only lets a net of
/// high degree along (rig 1207's corner patch, degree 10 over 16 spans, whose enclosures
/// over a 32nd of the side are too wide to keep `|P|` from zero) be read over narrower
/// cells (row `PF2515`).
const POLE_HALVINGS: u32 = 7;

/// The runs `[0, λ1]` from a pole's side [`pole_read`] tries, shortest first.
const POLE_RUNS: [f64; 5] = [1.0 / 256.0, 1.0 / 64.0, 1.0 / 16.0, 1.0 / 4.0, 1.0];

/// How many times [`rest_read`] halves a cell of the face past a pole's run, each time across
/// the parameter whose image is the longer: a choice of method, not a tolerance (every cell is
/// proved past or read by its own enclosures, so it widens no bound; it only lets the cells
/// near the run, where the surface's normal shrinks toward the collapsed side, be read).
const REST_HALVINGS: u32 = 40;

/// How wide, against its least plane distance from `A'`, a cell [`rest_read`] reads may be
/// before it is halved: a choice of method (the quotient `h / ρ²` read over a cell of width
/// `w` at distance `ρ` is about `|grad h| w / ρ²` wide), not a tolerance.
const REST_FINENESS: f64 = 0.25;

/// The most cells [`rest_read`] reads or proves past for one cell along the side, past which
/// the corner is open: a bound on the work, not a tolerance.
const REST_CELLS: usize = 1 << 14;

/// Whether every point of `s` over `bx` lies past `reach` of `c`, from image enclosures of
/// `bx` halved up to [`NEAR_HALVINGS`] times each way (the cells left at the last halving
/// must each be proved past). A sizing search over proved boxes: no claim but each cell's.
fn past_reach(s: &Surface, bx: [Ivl; 2], c: Point3, reach: f64) -> bool {
    let Some(bx) = Extent2d::from_bounds(bx[0].lo, bx[1].lo, bx[0].hi, bx[1].hi) else {
        return false;
    };
    let mut cells = vec![(bx, 0_u32)];
    while let Some((cell, depth)) = cells.pop() {
        let past = s.box_over(cell).is_some_and(|img| {
            let b = [
                Ivl::new(img.x_min(), img.x_max()),
                Ivl::new(img.y_min(), img.y_max()),
                Ivl::new(img.z_min(), img.z_max()),
            ];
            box_lower(c, &b) > reach
        });
        if past {
            continue;
        }
        if depth >= NEAR_HALVINGS {
            return false;
        }
        let m = cell.mid();
        for (x0, y0, x1, y1) in [
            (cell.x_min(), cell.y_min(), m.x, m.y),
            (m.x, cell.y_min(), cell.x_max(), m.y),
            (cell.x_min(), m.y, m.x, cell.y_max()),
            (m.x, m.y, cell.x_max(), cell.y_max()),
        ] {
            if let Some(q) = Extent2d::from_bounds(x0, y0, x1, y1) {
                cells.push((q, depth + 1));
            }
        }
    }
    true
}

/// Whether every point of `M = A + λ R` on the run's end line, the across parameter `end`
/// over the along parameters `along`, lies past `reach` of `A'` in the plane (row `PF2654`;
/// module doc, "A face collapsed to the vertex"): its plane offset is `λ (P + δP)`, held by
/// `λ` times [`scx_nurbs_surface::PlaneReading::along`], so its distance is at least
/// `|λ| min |along|`. The line is halved along up to [`NEAR_HALVINGS`] times where one
/// enclosure is too loose; every piece must be proved past. `high` is the side at the band's
/// high end (the line read from the run's side of it). One unit of `budget` and a poll of
/// `stop` a piece (row `PF3380`); either cut short leaves the line unproved.
fn run_end_past(
    p: &PoleFactor,
    along: Ivl,
    end: f64,
    high: bool,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    let back = if high {
        Approach::Above
    } else {
        Approach::Below
    };
    let lam = p.lambda(Ivl::from(end)).mig();
    if lam.is_nan() || lam <= 0.0 {
        return false;
    }
    let mut pieces = vec![(along, 0_u32)];
    while let Some((piece, depth)) = pieces.pop() {
        if stop.is_set() || budget.charge(1).is_err() {
            return false;
        }
        let (uv, side) = match p.across() {
            ParamAxis::U => ([Ivl::from(end), piece], [back, Approach::Above]),
            ParamAxis::V => ([piece, Ivl::from(end)], [Approach::Above, back]),
        };
        let past = p.plane_reading_over(uv, side).is_some_and(|r| {
            let [px, py] = r.along;
            let least = (px.sqr() + py.sqr()).lo.sqrt();
            lam * least * (1.0 - 8.0 * f64::EPSILON) > reach
        });
        if past {
            continue;
        }
        if depth >= NEAR_HALVINGS {
            return false;
        }
        let mid = piece.lo + 0.5 * (piece.hi - piece.lo);
        pieces.push((Ivl::new(piece.lo, mid), depth + 1));
        pieces.push((Ivl::new(mid, piece.hi), depth + 1));
    }
    true
}

/// One cell of a pole face past its run, read on the surface's own chart ([`rest_read`]).
struct RestCell {
    /// `h / ρ²` over the cell.
    ratio: Ivl,
    /// The height's gradient over the plane.
    grad: (Ivl, Ivl),
    /// `S_u x S_v` along `n`.
    up: bool,
    /// The directions of the cell's points from `A'` in the plane, `(from, len)`.
    arc: (f64, f64),
}

/// The face past a pole's run, the uv box `bx` (`across` the side's parameter, which runs away
/// from the side toward `away`'s sign), read on the surface's own chart (row `PF2643`; module
/// doc, "A face collapsed to the vertex"): cut into cells, halved up to [`REST_HALVINGS`]
/// times, each proved past `reach` of the pole's projection `A'` in the plane, or read: `q = S -
/// A` by the mean-value form about the cell's middle, `N = S_u x S_v` kept from the plane, the
/// plane distance `ρ` growing across (`q⊥ . S_c⊥` of `away`'s sign) and kept from zero, giving
/// `h / ρ²`, the gradient and the directions. The cells at the box's far end across must be
/// past (the graph argument). `None` where a cell is neither past nor read, or where `stop`
/// is set or `budget` runs out (one unit a cell, row `PF3380`).
fn rest_read(
    s: &Surface,
    bx: [Ivl; 2],
    across: ParamAxis,
    away: f64,
    [e1, e2, n]: [Vec3<Ivl>; 3],
    apex: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Vec<RestCell>> {
    let ci = match across {
        ParamAxis::U => 0,
        ParamAxis::V => 1,
    };
    let side = match across {
        ParamAxis::U => bx[0],
        ParamAxis::V => bx[1],
    };
    let far = if away > 0.0 { side.hi } else { side.lo };
    let a = iv(apex.to_vec());
    let mut out = Vec::new();
    let mut cells = vec![(bx, 0_u32)];
    let mut seen = 0_usize;
    while let Some((cell, depth)) = cells.pop() {
        seen += 1;
        if seen > REST_CELLS || stop.is_set() || budget.charge(1).is_err() {
            return None;
        }
        let ext = Extent2d::from_bounds(cell[0].lo, cell[1].lo, cell[0].hi, cell[1].hi)?;
        let j = s.jet1_over(ext)?;
        let mid = Point2::new(cell[0].mid(), cell[1].mid());
        let at = Extent2d::from_bounds(mid.x, mid.y, mid.x, mid.y)?;
        let m = s.jet1_over(at)?;
        let (du, dv) = (cell[0] - Ivl::from(mid.x), cell[1] - Ivl::from(mid.y));
        let mv = m.p + j.su * du + j.sv * dv;
        let both = |x: Ivl, y: Ivl| {
            let (lo, hi) = (x.lo.max(y.lo), x.hi.min(y.hi));
            if lo <= hi { Ivl::new(lo, hi) } else { x }
        };
        let q = Vec3::new(both(j.p.x, mv.x), both(j.p.y, mv.y), both(j.p.z, mv.z)) - a;
        let (qx, qy, qh) = (q.dot(e1), q.dot(e2), q.dot(n));
        // past in the plane
        let lower = (qx.mig() * qx.mig() + qy.mig() * qy.mig()).sqrt() * (1.0 - 4.0 * f64::EPSILON);
        if lower > reach {
            continue;
        }
        // the cell's image extent, and the length the parameter it is halved across spans
        let sq = |x: Ivl| x.mag() * x.mag();
        let lu = (sq(j.su.x) + sq(j.su.y) + sq(j.su.z)).sqrt() * (cell[0].hi - cell[0].lo);
        let lv = (sq(j.sv.x) + sq(j.sv.y) + sq(j.sv.z)).sqrt() * (cell[1].hi - cell[1].lo);
        // a cell wide against its distance from `A'` reads `h / ρ²` loosely (the mean-value
        // form's width over `ρ²`): it is halved first, down to [`REST_HALVINGS`]
        let fine = lu + lv <= REST_FINENESS * lower || depth >= REST_HALVINGS;
        let read = fine
            .then(|| {
                let nn = j.su.cross(j.sv);
                let along = nn.dot(n);
                if !(along.lo > 0.0 || along.hi < 0.0) {
                    return None;
                }
                let sc = if ci == 0 { j.su } else { j.sv };
                let radial = (qx * sc.dot(e1) + qy * sc.dot(e2)) * Ivl::from(away);
                if radial.lo.is_nan() || radial.lo <= 0.0 {
                    return None;
                }
                let r2 = qx.sqr() + qy.sqr();
                if r2.lo.is_nan() || r2.lo <= 0.0 {
                    return None;
                }
                let arc = cone(qx, qy)?;
                let grad = (
                    Ivl::from(0.0) - nn.dot(e1) / along,
                    Ivl::from(0.0) - nn.dot(e2) / along,
                );
                let ratio = qh / r2;
                (ratio.is_finite() && grad.0.is_finite() && grad.1.is_finite()).then_some(
                    RestCell {
                        ratio,
                        grad,
                        up: along.lo > 0.0,
                        arc,
                    },
                )
            })
            .flatten();
        if let Some(r) = read {
            // the graph argument needs every along line past the reach at its far end
            let c = if ci == 0 { cell[0] } else { cell[1] };
            if c.lo == far || c.hi == far {
                return None;
            }
            out.push(r);
            continue;
        }
        if depth >= REST_HALVINGS {
            return None;
        }
        // halve across the parameter whose image is the longer
        let k = usize::from(lv > lu);
        let (lo, hi) = if k == 0 {
            (cell[0].lo, cell[0].hi)
        } else {
            (cell[1].lo, cell[1].hi)
        };
        let c = lo + 0.5 * (hi - lo);
        for half in [Ivl::new(lo, c), Ivl::new(c, hi)] {
            let mut h = cell;
            if let Some(x) = h.get_mut(k) {
                *x = half;
            }
            cells.push((h, depth + 1));
        }
    }
    Some(out)
}

/// What a face read by its pole factor gives the ball (module doc, "A face collapsed to the
/// vertex"), over every point of the face within the reach of the pole `A`.
#[derive(Clone, Debug)]
struct PoleRead {
    /// `max |c|`: the height over the plane is within `kmax ρ²` (and `lean ρ`) of zero.
    kmax: f64,
    /// The height's linear part ([`scx_nurbs_surface::PlaneReading::lean`]), largest.
    lean: f64,
    /// The height's gradient over the plane, enclosed (widened by `lean`).
    grad: (Ivl, Ivl),
    /// The surface's own normal `S_u x S_v` along `n` (from `m~`, of one sign everywhere).
    up: bool,
    /// The fan's directions in the plane: the union of the cells' direction cones. Where it
    /// misses a direction the fan turns less than a turn (`P`'s direction is continuous along
    /// the side and never passes the missed one).
    dirs: Dirs,
    /// The directions from `A'` of every point read over the cells at either end of the side
    /// (their runs and rests): they hold the directions of the two along lines bounding the
    /// region read, `t` at either end of the face's own box (row `PF2704`; module doc, "A
    /// pole face past its band"). A ray from `A'` in no direction of them meets neither.
    sides: Dirs,
    /// Each bounding along line on its own, the side's low end along first (row `PF2998`;
    /// module doc, "A pole face beside a shared edge"): its part of `sides`, and how much
    /// longer than its chord, at most, an arc of the line within the reach is.
    ends: [Option<EndLine>; 2],
    /// [`PoleFactor::face_gap`]: the face as evaluated lies within it of the face read.
    gap: f64,
    /// The plane distance from `A'` within which every point of the face over the run
    /// `[0, λ1]` lies (an enclosure's upper end over every cell, `face_gap` added): the seam
    /// between `M` (the run) and the face as evaluated (past it) lies within it (row
    /// `PF2643`). Zero where no point of the face past the run is read (every rest cell
    /// proved past the reach): the face within the reach is then read on `M` alone.
    delta: f64,
    /// Per direction bin, the hull of the quotient `c = Z / |P|²` over every cell whose
    /// directions touch the bin; `None` where no point of the face within the reach lies in
    /// the bin's directions (review condition 7: the tangent case's `c_b`).
    bins: Vec<Option<Ivl>>,
}

/// One bounding along line of a pole face's region read ([`PoleRead::ends`], row `PF2998`).
#[derive(Clone, Debug)]
struct EndLine {
    /// Directions from `A'` holding the line's within the reach: the line's own over its run
    /// where [`line_secant`] reads it (the band route), else those of every point read over
    /// the cell at this end of the side (its run and rest).
    dirs: Dirs,
    /// `sec θ`, `θ` bounding the angle between the line's projection's tangent anywhere on
    /// its run and one fixed direction ([`line_secant`]): an arc of the line over the run is
    /// at most `sec θ` times its chord. `None` where the line within the reach is not all on
    /// `M`'s run (the chart route) or no such bound was proved.
    sec: Option<f64>,
}

impl EndLine {
    /// The end cell's reading joined in: its directions, and the least proved `sec θ` kept
    /// only where both are proved (each is a bound over its own run; the line within the reach
    /// lies on the run of every cell read at that end, so either bounds it, and the pieces of
    /// one end come from cells halved along, whose end line is one).
    fn join(self, other: &Self) -> Self {
        let mut dirs = self.dirs;
        for (x, y) in dirs.0.iter_mut().zip(&other.dirs.0) {
            *x |= *y;
        }
        let sec = match (self.sec, other.sec) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        };
        Self { dirs, sec }
    }
}

/// How many pieces [`line_secant`] reads a run in before halving: a choice of method (the
/// bound holds for any count; more pieces only tighten it).
const LINE_PIECES: u32 = 16;

/// `sec θ` for the along line `along` of a pole face over the run `run`, and the line's own
/// directions from `A'` there (row `PF2998`; module doc, "A pole face beside a shared edge"):
/// each piece's plane reading's direction cone ([`PoleFactor::plane_reading_over`], `P`'s
/// directions, which are `λ P`'s). The line's plane projection `λ P` has tangent
/// `λ_c Q`, `Q = P + (λ / λ_c) P_c` ([`PoleFactor::line_tangent_over`]), `λ_c` of one sign.
/// With `d` the direction of `Q` at the run's middle and `Q . d >= cos θ |Q| |d|` over every
/// piece of the run, an arc of the line from `p` to `q` of length `s` has
/// `|q - p| >= |(q - p) . d / |d|| = |λ_c| ∫ Q . d / |d| >= cos θ s`: `s <= sec θ |q - p|`.
/// The run is read in [`LINE_PIECES`] pieces, a piece whose `Q . d` is not kept above zero
/// halved up to [`NEAR_HALVINGS`] times. `None` where a piece is not read or not kept so.
fn line_secant(
    p: &PoleFactor,
    along: f64,
    run: Ivl,
    high: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(f64, Dirs)> {
    let into = if high {
        Approach::Below
    } else {
        Approach::Above
    };
    let box_of = |across: Ivl| match p.across() {
        ParamAxis::U => ([across, Ivl::from(along)], [into, Approach::Above]),
        ParamAxis::V => ([Ivl::from(along), across], [Approach::Above, into]),
    };
    let mid = Ivl::from(run.mid());
    let (uv, side) = box_of(mid);
    let [dx, dy] = p.line_tangent_over(uv, side)?.map(Ivl::mid);
    let d = Ivl::from(dx).sqr() + Ivl::from(dy).sqr();
    let dn = d.hi.sqrt() * (1.0 + 4.0 * f64::EPSILON);
    if !(dn.is_finite() && d.lo > 0.0) {
        return None;
    }
    let (dx, dy) = (Ivl::from(dx), Ivl::from(dy));
    let mut least = f64::INFINITY;
    let mut dirs = Dirs::none();
    let step = (run.hi - run.lo) / f64::from(LINE_PIECES);
    let mut pieces: Vec<(Ivl, u32)> = (0..LINE_PIECES)
        .map(|i| {
            let lo = run.lo + step * f64::from(i);
            let hi = if i + 1 == LINE_PIECES {
                run.hi
            } else {
                run.lo + step * f64::from(i + 1)
            };
            (Ivl::new(lo, hi.max(lo)), 0)
        })
        .collect();
    while let Some((piece, depth)) = pieces.pop() {
        if stop.is_set() || budget.charge(1).is_err() {
            return None;
        }
        let (uv, side) = box_of(piece);
        let arc = p
            .plane_reading_over(uv, side)
            .and_then(|r| cone(r.along[0], r.along[1]));
        let cos = p.line_tangent_over(uv, side).and_then(|[qx, qy]| {
            let dot = qx * dx + qy * dy;
            let q = (qx.sqr() + qy.sqr()).hi.sqrt() * (1.0 + 4.0 * f64::EPSILON);
            let c = dot.lo / (q * dn) * (1.0 - 8.0 * f64::EPSILON);
            (c > 0.0).then_some(c)
        });
        if let (Some(c), Some((from, len))) = (cos, arc) {
            least = least.min(c);
            dirs.arc(from, len);
            continue;
        }
        if depth >= NEAR_HALVINGS {
            return None;
        }
        let m = piece.lo + 0.5 * (piece.hi - piece.lo);
        pieces.push((Ivl::new(piece.lo, m), depth + 1));
        pieces.push((Ivl::new(m, piece.hi), depth + 1));
    }
    let sec = (least.min(1.0)).recip() * (1.0 + 4.0 * f64::EPSILON);
    sec.is_finite().then_some((sec, dirs))
}

/// Each bin of `bins` widened to the hull over every bin within `angle` of it (row `PF2643`:
/// a point moved by the seam's gap seen from `A'` past the seam disc).
fn straddle(bins: &[Option<Ivl>], angle: f64) -> Vec<Option<Ivl>> {
    #[allow(clippy::cast_precision_loss)]
    let step = core::f64::consts::TAU / BINS as f64;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k = ((angle / step).ceil() as usize).min(BINS / 2);
    (0..bins.len())
        .map(|i| {
            (0..=2 * k).fold(None, |acc: Option<Ivl>, d| {
                let j = (i + bins.len() + d - k) % bins.len();
                match (acc, bins.get(j).copied().flatten()) {
                    (Some(a), Some(b)) => Some(a.hull(b)),
                    (a, b) => a.or(b),
                }
            })
        })
        .collect()
}

/// Joins `ratio` into every bin of `bins` that `touched` holds.
fn ratio_into(bins: &mut [Option<Ivl>], touched: &Dirs, ratio: Ivl) {
    for (b, t) in bins.iter_mut().zip(&touched.0) {
        if *t {
            *b = Some(b.map_or(ratio, |x| x.hull(ratio)));
        }
    }
}

/// The pole face's reading over the parts of its band within `reach` of the pole (module doc,
/// "A face collapsed to the vertex"): the band along the side (cut to the face's own uv box
/// `own`) cut into [`POLE_CELLS`], a cell not read halved along up to [`POLE_HALVINGS`]
/// times; each cell is read first across the whole band for the
/// least `|P|`, so that its points within `reach` of `A` have `λ <= reach / min |P|`
/// (`ρ = λ |P|`, and a point within `reach` of `A` is within it in the plane), then over that
/// run of `λ`: the plane reading (`ratio`, `lean`, the direction hull) and `m~`, its sign along
/// `n` and the gradient `-(m~ . e1, m~ . e2) / (m~ . n)`. The rest of the cell, to the face's
/// far end across (past the band where it has more than one span across, row `PF2515`), is
/// proved past `reach` (and the face's gap from the surface read) of `A`. `None`, and the
/// corner open, where a cell is not read (no reading, `|P|` not kept from zero), its rest is
/// not proved past, or `m~ . n` is not of one sign over every cell (review conditions 4, 5).
fn pole_read(
    s: &Surface,
    p: &PoleFactor,
    own: Option<Extent2d>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<PoleRead> {
    // One pass for the whole face (review of 12-10): every cell by the band reading, else
    // every cell on the face's own chart, so a face never mixes `M`-only strips with a seam.
    pole_read_by(s, p, own, reach, false, budget, stop)
        .or_else(|| pole_read_by(s, p, own, reach, true, budget, stop))
}

/// [`pole_read`] by one route for every cell: the band reading (`chart` false: the face past
/// each run proved past `reach + gap` of `A` in space) or the chart route (`chart` true: the
/// face past each run read on its own chart, [`rest_read`], with the run's plane reach in
/// `delta` for every cell).
#[allow(clippy::too_many_lines)]
fn pole_read_by(
    s: &Surface,
    p: &PoleFactor,
    own: Option<Extent2d>,
    reach: f64,
    chart: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<PoleRead> {
    // perf: on setback3 (two pole corners, each read twice: sizing, then the ball) this adds
    // about 562M instructions to the Full check, against a pin build and check of 0.13 s in
    // all (SD255; 88, "split-gaps-6 slice 1"); the cells and runs are read afresh each time.
    // The pole `A`, and how far the face lies from the surface the factor reads
    // ([`PoleFactor::face_gap`]): a rest of a cell is proved past `reach` of `A` with that
    // added.
    let [ax, ay, az] = p.apex();
    let apex = Point3::new(ax, ay, az);
    let gap = p.face_gap()?;
    let frame = p.frame().map(|[x, y, z]| iv(Vec3::new(x, y, z)));
    let (b0, b1) = p.band();
    let high = p.end() == b1;
    // the face's far end across: past the band where it has more than one span across
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let whole = net.domain();
    let far = match (p.across(), high) {
        (ParamAxis::U, false) => whole.x_max(),
        (ParamAxis::U, true) => whole.x_min(),
        (ParamAxis::V, false) => whole.y_max(),
        (ParamAxis::V, true) => whole.y_min(),
    };
    let into = if high {
        Approach::Below
    } else {
        Approach::Above
    };
    let dom = p.factor().domain();
    let (along_lo, along_hi) = match (p.across(), own) {
        (ParamAxis::U, Some(o)) => (dom.y_min().max(o.y_min()), dom.y_max().min(o.y_max())),
        (ParamAxis::V, Some(o)) => (dom.x_min().max(o.x_min()), dom.x_max().min(o.x_max())),
        (ParamAxis::U, None) => (dom.y_min(), dom.y_max()),
        (ParamAxis::V, None) => (dom.x_min(), dom.x_max()),
    };
    if along_hi.is_nan() || along_hi < along_lo {
        return None;
    }
    let box_of = |along: Ivl, across: Ivl| match p.across() {
        ParamAxis::U => ([across, along], [into, Approach::Above]),
        ParamAxis::V => ([along, across], [Approach::Above, into]),
    };
    let h = b1 - b0;
    let mut out: Option<PoleRead> = None;
    let step = (along_hi - along_lo) / f64::from(POLE_CELLS);
    // the cells, last first (popped in order), each with its halvings
    let mut cells: Vec<(Ivl, u32)> = (0..POLE_CELLS)
        .rev()
        .map(|i| {
            let lo = along_lo + step * f64::from(i);
            let hi = if i + 1 == POLE_CELLS {
                along_hi
            } else {
                along_lo + step * f64::from(i + 1)
            };
            (Ivl::new(lo, hi), 0)
        })
        .collect();
    while let Some((along, depth)) = cells.pop() {
        // One unit and a poll of `stop` per cell read, as every piece the check bounds
        // (row `PF3380`); a cell not read leaves the corner open.
        if stop.is_set() || budget.charge(1).is_err() {
            return None;
        }
        // the run of `λ` from the side, in the across parameter
        let run_of = |lam: f64| {
            let run = (lam * h).min(h);
            if high {
                Ivl::new(b1 - run, b1)
            } else {
                Ivl::new(b0, b0 + run)
            }
        };
        // The least run `[0, λ1]` (of `POLE_RUNS`) read whole whose rest of the cell (`λ` past
        // `λ1`, to the face's far end) is proved past `reach` of `A` by its image
        // ([`past_reach`]): every point of the cell within `reach` is then read. A run past
        // the band is not read (`holds`).
        // The least run `[0, λ1]` (of `POLE_RUNS`) read on `M` whose plane distance grows away
        // from the side (`PoleFactor::radial_over`, the graph argument), with the face past it,
        // to its far end across, read on its own chart or proved past `reach + gap` of `A'` in
        // the plane ([`rest_read`], row `PF2643`). With no face past the run (one span across,
        // `λ1 = 1`) the far side itself is proved past so.
        // By this call's route: the band reading of rows `PF2382`/`PF2624` (the face past the
        // run proved past `reach + gap` of `A` in space, so no point past the run is in the
        // ball and none is read), or the face past the run read on its own chart
        // ([`rest_read`]).
        let mut found = None;
        {
            for lam1 in POLE_RUNS {
                let (uv, side) = box_of(along, run_of(lam1));
                let Some(read) = p.plane_reading_over(uv, side) else {
                    continue;
                };
                if !p.radial_over(uv, side).is_some_and(|x| x.lo > 0.0) {
                    continue;
                }
                let run = (lam1 * h).min(h);
                let end = if high { b1 - run } else { b0 + run };
                let region = if high {
                    Ivl::new(far, end)
                } else {
                    Ivl::new(end, far)
                };
                let flat = region.hi <= region.lo;
                let region = if flat { Ivl::from(far) } else { region };
                // `λ` grows away from the side along its own slope's sign
                let away = p.slope().signum();
                let bx = box_of(along, region).0;
                // The band route's graph argument (row `PF2654`; module doc, "A face collapsed
                // to the vertex"): `M`'s plane distance at the run's end past `reach + gap` on
                // every along line, so each level set `{ρ = ρ0}` within it is one curve over
                // the whole side.
                if !chart && !run_end_past(p, along, end, high, reach + gap, budget, stop) {
                    continue;
                }
                let rest = if !chart && !flat {
                    past_reach(s, bx, apex, reach + gap).then(Vec::new)
                } else {
                    // with no face past the run the far side itself must be proved past
                    // (`rest_read` reads the zero-width box at `far`, which may not be read)
                    rest_read(
                        s,
                        bx,
                        p.across(),
                        away,
                        frame,
                        apex,
                        reach + gap,
                        budget,
                        stop,
                    )
                    .filter(|r| chart || r.is_empty())
                };
                let Some(rest) = rest else {
                    continue;
                };
                // the run's plane distance: `λ |P|` at most, and the face within `gap` of `M`;
                // on the chart route for every cell, an empty rest included (review of
                // 12-10); 0 on the band route, whose rest is all past in space
                let delta = if chart {
                    let lam = p.lambda(run_of(lam1)).mag();
                    let [px, py] = read.along;
                    let pm = (px.mag() * px.mag() + py.mag() * py.mag()).sqrt();
                    lam * pm * (1.0 + 8.0 * f64::EPSILON) + gap * (1.0 + 16.0 * f64::EPSILON)
                } else {
                    0.0
                };
                found = Some((uv, side, read, rest, delta));
                break;
            }
        }
        // The cell's `m~` along `n`, of one sign. A cell not read (no run holds its part of the
        // ball, or `m~` is not kept from the plane) is halved along, up to [`POLE_HALVINGS`]
        // times (a high-degree net's enclosures over a wide cell, row `PF2515`); past that
        // the corner is open.
        // a cell at an end of the side is read about its corner there too
        // ([`PoleFactor::reduced_about_corner`]): where the leaving directions stop turning at
        // the end (row `PF2515`), `m~` vanishes at that corner and only that form keeps
        // `m~ . n` from zero beside it
        let corner = if along.lo == along_lo {
            Some(along_lo)
        } else if along.hi == along_hi {
            Some(along_hi)
        } else {
            None
        };
        let read_cell = found.and_then(|(uv, side, read, rest, delta)| {
            // `m~` in the pole's frame `e1, e2, n`, about the cell's middle, and about its
            // corner on the side: both enclose it, so their common part does
            let middle = p.reduced_over(uv, side);
            let about = corner.and_then(|t| p.reduced_about_corner(uv, side, t));
            let m = match (middle, about.map(|c| c.sum())) {
                (Some(mut a), Some(b)) => {
                    for (x, y) in a.iter_mut().zip(b) {
                        *x = meet(*x, y);
                    }
                    a
                }
                (Some(a), None) | (None, Some(a)) => a,
                (None, None) => return None,
            };
            let (up, gx, gy) = slope_of(m)?;
            // the gradient about the corner, where its terms are each kept from the plane
            let (gx, gy) = match about.and_then(|c| slope_about(&c)) {
                Some((u, x, y)) if u == up => (meet(gx, x), meet(gy, y)),
                _ => (gx, gy),
            };
            Some((read, up, gx, gy, rest, delta, uv))
        });
        let Some((read, up, gx, gy, rest, delta, uv)) = read_cell else {
            if depth >= POLE_HALVINGS {
                return None;
            }
            let mid = along.lo + 0.5 * (along.hi - along.lo);
            cells.push((Ivl::new(mid, along.hi), depth + 1));
            cells.push((Ivl::new(along.lo, mid), depth + 1));
            continue;
        };
        let lean = Ivl::new(-read.lean, read.lean);
        let gx = gx + lean;
        let gy = gy + lean;
        let (from, len) = cone(read.along[0], read.along[1])?;
        // the cell's quotient goes to every bin its directions touch
        let mut touched = Dirs::none();
        touched.arc(from, len);
        // The bounding along line at this end of the side, on its own (row `PF2998`): its
        // directions (this cell's and its rest's, joined below) and, on the band route, whose
        // line within the reach is all on this cell's run, its arcs' bound over their chords.
        let mut end_line = corner.map(|t| {
            let run = match p.across() {
                ParamAxis::U => uv[0],
                ParamAxis::V => uv[1],
            };
            let line = if chart {
                None
            } else {
                line_secant(p, t, run, high, budget, stop)
            };
            let line = match line {
                Some((sec, dirs)) => EndLine {
                    dirs,
                    sec: Some(sec),
                },
                None => EndLine {
                    dirs: touched.clone(),
                    sec: None,
                },
            };
            (usize::from(t != along_lo), line)
        });
        let cell = match out.take() {
            None => {
                let mut bins = vec![None; BINS];
                ratio_into(&mut bins, &touched, read.ratio);
                PoleRead {
                    kmax: read.ratio.mag(),
                    lean: read.lean,
                    grad: (gx, gy),
                    up,
                    sides: if corner.is_some() {
                        touched.clone()
                    } else {
                        Dirs::none()
                    },
                    ends: [None, None],
                    dirs: touched,
                    gap,
                    delta,
                    bins,
                }
            }
            Some(mut o) if o.up == up => {
                ratio_into(&mut o.bins, &touched, read.ratio);
                o.dirs.arc(from, len);
                if corner.is_some() {
                    o.sides.arc(from, len);
                }
                PoleRead {
                    kmax: o.kmax.max(read.ratio.mag()),
                    lean: o.lean.max(read.lean),
                    grad: (o.grad.0.join(gx), o.grad.1.join(gy)),
                    up,
                    sides: o.sides,
                    ends: o.ends,
                    dirs: o.dirs,
                    gap,
                    delta: o.delta.max(delta),
                    bins: o.bins,
                }
            }
            Some(_) => return None,
        };
        // the cells past the run join the reading: their ratio pointwise, no lean
        let mut cell = cell;
        for r in rest {
            if r.up != cell.up {
                return None;
            }
            let mut touched = Dirs::none();
            touched.arc(r.arc.0, r.arc.1);
            ratio_into(&mut cell.bins, &touched, r.ratio);
            cell.dirs.arc(r.arc.0, r.arc.1);
            if corner.is_some() {
                cell.sides.arc(r.arc.0, r.arc.1);
            }
            if let Some((_, e)) = end_line.as_mut() {
                e.dirs.arc(r.arc.0, r.arc.1);
            }
            cell.kmax = cell.kmax.max(r.ratio.mag());
            cell.grad = (cell.grad.0.join(r.grad.0), cell.grad.1.join(r.grad.1));
        }
        if let Some((i, e)) = end_line
            && let Some(x) = cell.ends.get_mut(i)
        {
            *x = Some(match x.take() {
                Some(o) => o.join(&e),
                None => e,
            });
        }
        out = Some(cell);
    }
    out.filter(|o| o.kmax.is_finite() && o.grad.0.is_finite() && o.grad.1.is_finite())
}

/// `m~ . n`'s sign and the gradient `-(m~ . e1, m~ . e2) / (m~ . n)` from `m~` enclosed in the
/// pole's frame, where `m~ . n` is kept from zero ([`pole_read`]).
fn slope_of(m: [Ivl; 3]) -> Option<(bool, Ivl, Ivl)> {
    let [mx, my, mn] = m;
    (mn.lo > 0.0 || mn.hi < 0.0).then(|| {
        (
            mn.lo > 0.0,
            Ivl::from(0.0) - mx / mn,
            Ivl::from(0.0) - my / mn,
        )
    })
}

/// The gradient read about a cell's corner ([`PoleFactor::reduced_about_corner`]), where each
/// term's `n` coordinate is kept from zero with one sign: `m~ = m_0 + α m_1 + β m_2` with
/// `α, β >= 0`, so the gradient `-(m~ . e1, m~ . e2) / (m~ . n)` is a weighted mean of the
/// terms' gradients (weights `m_0 . n`, `α m_1 . n`, `β m_2 . n`, of one sign) and lies in the
/// hull of theirs: bounded where `m~` itself vanishes at the corner.
fn slope_about(c: &scx_nurbs_surface::CornerTerms) -> Option<(bool, Ivl, Ivl)> {
    let mut out: Option<(bool, Ivl, Ivl)> = None;
    for m in c.terms {
        let (up, gx, gy) = slope_of(m)?;
        out = match out {
            None => Some((up, gx, gy)),
            Some((u, x, y)) if u == up => Some((up, x.hull(gx), y.hull(gy))),
            Some(_) => return None,
        };
    }
    out
}

/// The common part of two enclosures of one quantity (`a` where they do not meet, which only
/// a non-finite end can make).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

/// The tangent case's expansion of a pole face and the regular face beside it, both about
/// the pole `A` ([`pole_tangent`], review condition 7).
struct PoleTangent {
    /// `|A - V|`, with the stored surface's gap: the apex's offset.
    off: f64,
    /// A bound on `|D(A')|`, the faces' height difference over `A`'s projection.
    d0: f64,
    /// A bound on `|grad D(A')|`, the pole face's linear part `lean` included.
    g: f64,
    /// Per direction bin from `A`, a pointwise enclosure of `D`'s quadratic coefficient
    /// times two: at each point at `ρ` from `A` in the bin, `D` is within `q ρ² / 2 ± (g ρ +
    /// D_0)` (`t^T H t - 2 c_b`, signed as `D = h_a - h_b`; `2 (c_a - c_b)` for
    /// [`pole_pair`], over neighbouring bins where a face has a gap). Not a second derivative along a ray: `c` moves with `λ` too. `None`
    /// where a pole face has no point in the bin's directions within the reach.
    q: Vec<Option<Ivl>>,
}

/// Two faces both read by their factors about one pole `A` in one frame (module doc, "Two
/// faces collapsed to the vertex", row `PF2624`). At each point of the surface read `M_f` at
/// `ρ` from `A` in a bin, its height over the plane is within `c_f ρ² ± lean_f ρ` of zero
/// (`c_f` that bin's [`PoleRead::bins`]). The face as evaluated `X_f` is within `γ_f`
/// ([`PoleRead::gap`]) of it: with `ρ'` the point of `X_f`'s own distance,
/// `|ρ² - ρ'²| <= 2 ρ' γ_f + γ_f²`, so its height is within `c_f ρ'² ± ((lean_f + 2 k_f γ_f)
/// ρ' + γ_f (1 + lean_f) + k_f γ_f²)` (`k_f = max |c_f|`), `c_f` from the bin of `M_f`'s
/// direction, within `asin(γ_f / (ρ' - γ_f))` of `X_f`'s. `D = h_a - h_b` at a point of both
/// faces is then the [`PoleTangent`] with `D_0` and `|grad D|` the sums of those terms and
/// `q = 2 (c_a - c_b)` per bin, each `c_f` over the bin and its two neighbours where `γ_f >
/// 0` (`None` only where none of them has a point of the face). The second value is the
/// least `ρ'` past which the direction moves by less than a bin, so the neighbours hold it:
/// [`local`] uses `q` only past an inner disc wider than it. No expansion is moved: both are
/// about `A` already. `None` where a term is not finite. Every term is a sum and product of
/// non-negative `f64`s (`kmax`, `lean` and `γ` are themselves upper bounds), rounded up by
/// `1024` ulps, far more than their few roundings.
///
/// The bound is pointwise, per bin, at each point of the faces: `c_f` is never differentiated
/// along a ray nor taken as a function of `θ` alone (on the band it moves with `λ` too), so
/// `q` here is not a second derivative. [`local`] uses it only as `|D| >= |q| ρ² / 2 - g ρ -
/// D_0` at each `ρ`, which keeps a zero out of a bin past `inner` once it does at `inner`.
fn pole_pair(
    reads: [&PoleRead; 2],
    p: Option<&PoleFactor>,
    v: Point3,
) -> Option<(PoleTangent, f64)> {
    let [ax, ay, az] = p?.apex();
    let apex = Point3::new(ax, ay, az);
    let scale = v.x.abs().max(v.y.abs()).max(v.z.abs()).max(1.0);
    let eps = 1024.0 * f64::EPSILON;
    let d0 = reads
        .iter()
        .map(|r| r.gap * (1.0 + r.lean) + r.kmax * r.gap * r.gap)
        .sum::<f64>()
        * (1.0 + eps)
        + eps * scale;
    let g = reads
        .iter()
        .map(|r| r.lean + 2.0 * r.kmax * r.gap)
        .sum::<f64>()
        * (1.0 + eps)
        + 4.0 * f64::EPSILON;
    let [ra, rb] = reads;
    let off = (apex - v).length() * (1.0 + eps) + ra.gap.max(rb.gap);
    // A face's `c` at `X_f`'s bin: its own, or with a gap the hull over its neighbours too.
    let widened = |r: &PoleRead| -> Vec<Option<Ivl>> {
        if r.gap == 0.0 {
            return r.bins.clone();
        }
        (0..BINS)
            .map(|i| {
                [(i + BINS - 1) % BINS, i, (i + 1) % BINS]
                    .into_iter()
                    .filter_map(|j| r.bins.get(j).copied().flatten())
                    .reduce(Ivl::hull)
            })
            .collect()
    };
    let two = Ivl::from(2.0);
    let q = widened(ra)
        .into_iter()
        .zip(widened(rb))
        .map(|(ca, cb)| Some(two * (ca? - cb?)))
        .collect();
    // `asin(γ / (ρ' - γ)) < bin` exactly when `ρ' > γ / sin(bin) + γ`: past that the direction
    // moves by less than a bin (0 without a gap), rounded up
    #[allow(clippy::cast_precision_loss)]
    let step = core::f64::consts::TAU / BINS as f64;
    let gap = ra.gap.max(rb.gap);
    let straddle = if gap == 0.0 {
        0.0
    } else {
        // `fmath::sin` within an ulp or two; the bin's sine rounded down by `eps` first
        (gap / (fmath::sin(step) * (1.0 - eps)) + gap) * (1.0 + eps)
    };
    (d0.is_finite() && g.is_finite() && off.is_finite() && straddle.is_finite())
        .then_some((PoleTangent { off, d0, g, q }, straddle))
}

/// Both faces about the pole `A` (review condition 7). The pole face's height is
/// `c(θ) ρ² + lean ρ` about `A` (`ρ` the distance from `A` in the plane, `c` enclosed per
/// bin of directions from `A`: [`PoleRead::bins`]), a pointwise bound at each point of the
/// bin, not a second derivative along a ray (`c` moves with `λ` too). The regular face is read at its foot
/// `T` (gradient `g_T` from its normal, Hessian `H` enclosed over its chart box reaching
/// past the ball and `|T - A|`) and moved to `A`: with `δ = |T - A|`,
/// `|h_r(A') - h_r(T') - g_T . (A' - T')| <= |H| δ² / 2` and `|grad h_r(A') - g_T| <= |H| δ`,
/// so `D_0 <= |(T - A) . n| + |g_T| δ + |H| δ² / 2` (plus the stored gap, and `kmax gap² + lean gap`
/// with `2 kmax gap` in the slope, the pole face being read at `ρ ± gap`) and
/// `|grad D| <= |g_T| + |H| δ + lean`. The frame is `f64`-normalised: a few ulps of every
/// term are added. `None` where the regular face's normal, Hessian or slope is not read.
fn pole_tangent(
    read: &PoleRead,
    p: &PoleFactor,
    (sr, or, fr): (&Surface, Option<Extent2d>, Point2),
    frame: [Vec3; 3],
    v: Point3,
    r: f64,
    pole_first: bool,
) -> Option<PoleTangent> {
    let [_, _, n] = frame;
    let [ax, ay, az] = p.apex();
    let apex = Point3::new(ax, ay, az);
    let t = sr.point(fr);
    let delta = (t - apex).length();
    let nt = sr.normal(fr, [Approach::Above; 2])?.as_vec();
    let along = nt.dot(n).abs();
    if along.is_nan() || along <= 0.0 {
        return None;
    }
    let gt = nt.cross(n).length() / along + 16.0 * f64::EPSILON;
    let reach = r + (t - v).length() + delta;
    let [h0, h1, h2] = hessian(sr, or, fr, reach, frame)?;
    let hr = (h0.mag() * h0.mag() + 2.0 * h1.mag() * h1.mag() + h2.mag() * h2.mag()).sqrt();
    let scale = v.x.abs().max(v.y.abs()).max(v.z.abs()).max(1.0);
    let eps = 1024.0 * f64::EPSILON;
    // `c` holds at `ρ_M`, but the face point is read at `ρ_M ± gap`: the height bound
    // gains `kmax (2 ρ gap + gap²) + lean gap`, as `lean_lift` and `pole_pair` carry it
    // (review of 12-10)
    let d0 = ((t - apex).dot(n).abs()
        + gt * delta
        + 0.5 * hr * delta * delta
        + read.gap
        + read.kmax * read.gap * read.gap
        + read.lean * read.gap)
        * (1.0 + eps)
        + eps * scale;
    let g = (gt + hr * delta + read.lean + 2.0 * read.kmax * read.gap) * (1.0 + eps)
        + 4.0 * f64::EPSILON;
    let off = (apex - v).length() * (1.0 + eps) + read.gap;
    #[allow(clippy::cast_precision_loss)]
    let step = core::f64::consts::TAU / BINS as f64;
    let q = read
        .bins
        .iter()
        .enumerate()
        .map(|(i, cb)| {
            let cb = (*cb)?;
            #[allow(clippy::cast_precision_loss)]
            let t0 = i as f64 * step;
            let (c, s) = cos_sin(t0, t0 + step);
            let thr = h0 * c * c + Ivl::from(2.0) * h1 * c * s + h2 * s * s;
            let two_c = Ivl::from(2.0) * cb;
            Some(if pole_first { two_c - thr } else { thr - two_c })
        })
        .collect();
    (d0.is_finite() && g.is_finite() && off.is_finite()).then_some(PoleTangent { off, d0, g, q })
}

/// The farthest a ball about `vertex` can reach and still be read (module doc, "The ball"),
/// for the band module to keep a tube's dropped end run there within (row `PF1983`): the
/// [`cap`] to the nearest other edge, and `1 / (4 kappa)`, past which a face may not stay a
/// graph over the plane (`kappa` the larger of the heights' Hessians at the feet, as
/// [`local`] reads it against the allowance alone). A run reaching further leaves part of
/// itself outside every ball the geometry can prove, where the asks meet the faces along
/// their joint. Where they cannot be read and a face vanishes at the vertex (module doc, "A
/// face vanishing at the vertex"), the radius [`vanishing_reach`] sizes, cut to [`cap`],
/// marked as such ([`Widest::vanishing`]). `None` where neither can be read: sizing only.
/// `want` is the run's reach: [`cap`] halves an edge whose box lies nearer than that (row
/// `PF2931`: a rail's whole box held the seam vertex at the joint, read as 7e-9 from it).
pub(super) fn widest(
    body: &Brep,
    faces: [Face<'_>; 2],
    surfaces: [&Surface; 2],
    bounds: [&[Bound<'_>]; 2],
    vertex: VertexId,
    allowed: f64,
    want: f64,
) -> Option<Widest> {
    // Reader A is not read here: the widest ball stays on the faces' own charts, and a vanishing
    // face's sizing as it is (row PF2382, review finding 9).
    let read = at_vertex(body, faces, surfaces, vertex, false, false).and_then(|at| {
        let (_, kappa) = meet_reach(
            at.surfaces(surfaces),
            at.own,
            at.feet,
            at.frame,
            allowed,
            [None; 2],
            false,
        )?;
        Some((at.v, kappa))
    });
    if let Some((v, kappa)) = read {
        let near = cap(bounds, body, vertex, v, want);
        let r = (0.25 / kappa).min(near);
        return Some(Widest {
            r,
            vanishing: false,
            capped: near < 0.25 / kappa,
        });
    }
    let r = faces
        .iter()
        .filter_map(|&f| vanishing_reach(f, vertex, allowed))
        .reduce(f64::min)?;
    let v = body.vertex(vertex)?.point();
    let near = cap(bounds, body, vertex, v, want);
    Some(Widest {
        r: r.min(near),
        vanishing: true,
        capped: near < r,
    })
}

/// The radius [`local`] sizes its ball at `vertex` to with no branch claim and no dropped
/// run (module doc, "The ball": `max(allowed / sin t, min(4 x, cap / 2, 1 / (4 kappa)))`,
/// cut to the cap), read over the plane `local` reads (the bisector of the normals). Sizing
/// only (row `PF1541`: a floored crease's tubes are cut finer until their dropped runs lie
/// within it, `band` module doc, "Floored sides"); `None` where it cannot be read
/// (a face with no foot or normal there, or read by its pole factor), or where the faces
/// part within the rim's least ball (`allowed / sin t`: no reach of their meeting sizes it,
/// so a run's asks there find them apart).
pub(super) fn ball_size(
    body: &Brep,
    faces: [Face<'_>; 2],
    surfaces: [&Surface; 2],
    bounds: [&[Bound<'_>]; 2],
    vertex: VertexId,
    allowed: f64,
) -> Option<f64> {
    let at = at_vertex(body, faces, surfaces, vertex, true, true)?;
    if at.poles.iter().any(Option::is_some) {
        return None;
    }
    let (reach, kappa) = meet_reach(
        at.surfaces(surfaces),
        at.own,
        at.feet,
        at.frame,
        allowed,
        [None; 2],
        at.tilt > 0.0,
    )?;
    #[allow(clippy::cast_precision_loss)]
    let rim = fmath::sin((RIM_DEGREES as f64).to_radians());
    let cap = cap(bounds, body, vertex, at.v, 0.0);
    let least = allowed / rim;
    let r = (4.0 * reach).min(0.5 * cap).min(0.25 / kappa).min(cap);
    (r.is_finite() && r > least).then_some(r)
}

/// [`widest`]'s radius, and whether it was sized at a face vanishing at the vertex.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Widest {
    /// The radius.
    pub(super) r: f64,
    /// Sized by [`vanishing_reach`]: no ball is read at the vertex.
    pub(super) vanishing: bool,
    /// Cut to [`cap`]: another edge passes nearer the vertex than the faces' curvature
    /// would let the ball reach (a short edge at a blend's cut, row `PF2931`).
    pub(super) capped: bool,
}

/// Where face `f` vanishes at `vertex` (module doc, "A face vanishing at the vertex"): its
/// loop passes the vertex in along an edge, round a point edge from the vertex to itself
/// that only `f` uses, and out along another edge.
fn vanishes_at(f: Face<'_>, vertex: VertexId) -> bool {
    let point =
        |e: Edge<'_>| e.start().id() == vertex && e.end().id() == vertex && e.uses().len() == 1;
    f.loops().any(|l| {
        l.uses().any(|u| {
            let w = u.next();
            let x = w.next();
            u.end().id() == vertex
                && !point(u.edge())
                && point(w.edge())
                && x.start().id() == vertex
                && !point(x.edge())
        })
    })
}

/// The radius a band's run at `vertex` is graded to where face `f` vanishes there (module
/// doc, "A face vanishing at the vertex"): `sqrt(2 rho allowed)`, `rho` the constant radius
/// of the ball `f`'s blend rolls (any section: the feet are the ball's). `None` where `f`
/// does not vanish at the vertex or is not such a blend. Sizing only.
fn vanishing_reach(f: Face<'_>, vertex: VertexId, allowed: f64) -> Option<f64> {
    let Surface::Procedural(p) = f.surface() else {
        return None;
    };
    let scx_surface::Definition::Blend(bs) = p.definition() else {
        return None;
    };
    let scx_surface::blend::Size::Constant(rho) = bs.base().blend().size() else {
        return None;
    };
    if !vanishes_at(f, vertex) {
        return None;
    }
    let r = (2.0 * rho.mm() * allowed).sqrt();
    (r.is_finite() && r > 0.0).then_some(r)
}

/// Whether face `g` is one of the supports of face `f` at `vertex`: it uses an edge of `f`'s
/// that ends at `vertex` and is not a point (the contact edges `f`'s loop passes the vertex
/// along, [`vanishes_at`]).
fn supports_at(f: Face<'_>, g: Face<'_>, vertex: VertexId) -> bool {
    let contact = |e: Edge<'_>| {
        (e.start().id() == vertex || e.end().id() == vertex)
            && !(e.start().id() == vertex && e.end().id() == vertex)
    };
    let theirs: Vec<EdgeId> = g
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    f.loops().any(|l| {
        l.uses()
            .any(|u| contact(u.edge()) && theirs.contains(&u.edge().id()))
    })
}

/// The run of face `f` (asked as `s`, its exact net) from a vertex where it vanishes beside
/// face `g`, one of its supports there ([`vanishes_at`], [`supports_at`]), over which every
/// point of the net is proved within `allowed` of one of its blend's supports (row
/// `PF5286`): the vertex and the run as a box of `f`'s parameters (the spine along `u`, the
/// whole section along `v`), first at each such vertex (a round vanishing at both ends has
/// two), then the boxes of the contact strips run on past it. None where `f` is not a blend
/// of supports read here ([`support_distance`]), and none at a vertex where no run is
/// proved.
///
/// Read on the net itself, the face's own points: the run is cut into pieces along `u`
/// ([`RUN_START`], doubling while proved, halving at most [`RUN_HALVINGS`] times where not)
/// and each piece into [`RUN_ACROSS`] pieces along `v`, each halved where not proved (at
/// most [`RUN_ACROSS_HALVINGS`] times), and each of those is proved within the allowance of
/// one support from the certified boxes of its Bézier control points (`patch_on`,
/// `Hull::of`), whose convex hull holds the piece. A piece over the crease the blend narrows
/// into is proved against the crease itself, an edge of each support
/// ([`nurbs_support_distance`]).
pub(super) fn vanishing_run(
    body: &Brep,
    f: Face<'_>,
    g: Face<'_>,
    s: &Surface,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Vec<(VertexId, Extent2d)> {
    let mut out = Vec::new();
    let Surface::Procedural(p) = f.surface() else {
        return out;
    };
    let scx_surface::Definition::Blend(bs) = p.definition() else {
        return out;
    };
    let Surface::Nurbs(net) = s else {
        return out;
    };
    let supports = bs.base().blend().supports();
    let [s0, s1] = [supports[0].surface(), supports[1].surface()];
    let theirs: Vec<VertexId> = g
        .loops()
        .flat_map(|l| l.uses().map(|u| u.start().id()).collect::<Vec<_>>())
        .collect();
    let d = net.domain();
    let mid = 0.5 * (d.y_min() + d.y_max());
    for l in f.loops() {
        for u in l.uses() {
            let v = u.start().id();
            if out.iter().any(|&(x, _)| x == v)
                || !theirs.contains(&v)
                || !vanishes_at(f, v)
                || !supports_at(f, g, v)
            {
                continue;
            }
            let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
                continue;
            };
            let near = |x: f64| s.point(Point2::new(x, mid)).distance(at);
            let (end, dir) = if near(d.x_min()) <= near(d.x_max()) {
                (d.x_min(), 1.0)
            } else {
                (d.x_max(), -1.0)
            };
            let run = Run {
                net,
                sups: [s0, s1],
                allowed,
                dir,
                stop,
            };
            let whole = (d.y_min(), d.y_max());
            let reached = run_march(&run, end, whole, RUN_ACROSS, budget);
            if reached == end {
                continue;
            }
            let (lo, hi) = (end.min(reached), end.max(reached));
            if let Some(hole) = Extent2d::from_bounds(lo, d.y_min(), hi, d.y_max()) {
                out.push((v, hole));
            }
            // past the whole section's run, a strip along each contact edge (the band where
            // the blend hugs that support): from a share of [`RUN_ACROSS`] of the section, run
            // on as far as it is proved, then halved and run on from there, at most
            // [`RUN_ACROSS_HALVINGS`] times, a box for each stretch
            let width = d.y_max() - d.y_min();
            for at_min in [true, false] {
                let mut share = width / f64::from(RUN_ACROSS);
                let mut from = reached;
                for _ in 0..=RUN_ACROSS_HALVINGS {
                    let (y0, y1) = if at_min {
                        (d.y_min(), d.y_min() + share)
                    } else {
                        (d.y_max() - share, d.y_max())
                    };
                    let far = run_march(&run, from, (y0, y1), 1, budget);
                    if far != from
                        && let Some(hole) =
                            Extent2d::from_bounds(from.min(far), y0, from.max(far), y1)
                    {
                        out.push((v, hole));
                    }
                    from = far;
                    share *= 0.5;
                }
            }
        }
    }
    out
}

/// The first piece of a vanishing run ([`vanishing_run`]), as a share of the face's spine
/// run; each proved piece doubles the next. A choice of method: every piece is proved on its
/// own, so it changes only how far the run is read.
const RUN_START: f64 = 1.0 / 65_536.0;

/// How many times a piece of a vanishing run is halved, where not proved, before the run
/// stops. A choice of method, as [`RUN_START`].
const RUN_HALVINGS: u32 = 6;

/// How many pieces across its section a piece of a vanishing run is cut into, each proved
/// near one support. A choice of method, as [`RUN_START`].
const RUN_ACROSS: u32 = 4;

/// How many times a piece across a vanishing run's section is halved, where not proved,
/// before the run's piece is not proved. A choice of method, as [`RUN_START`].
const RUN_ACROSS_HALVINGS: u32 = 10;

/// What a vanishing run is read on ([`vanishing_run`]): the face's net, its blend's two
/// supports, the allowance, the direction along `u` from the vertex, and `stop`.
struct Run<'a> {
    net: &'a scx_nurbs_surface::NurbsSurface<3>,
    sups: [&'a Surface; 2],
    allowed: f64,
    dir: f64,
    stop: &'a Stop,
}

/// Whether the net over `[a, b]` along `u` and `[y0, y1]` across, cut into `n` pieces
/// across, each halved where not proved (at most [`RUN_ACROSS_HALVINGS`] times), is proved
/// within the allowance of one of the supports, piece by piece: a piece over the crease
/// between the supports narrows to one within the allowance of the crease, a side of each
/// ([`nurbs_support_distance`]).
fn run_piece(
    run: &Run<'_>,
    (a, b): (f64, f64),
    (y0, y1): (f64, f64),
    n: u32,
    budget: &mut Budget,
) -> bool {
    let (lo, hi) = (a.min(b), a.max(b));
    let mut todo: Vec<(f64, f64, u32)> = (0..n)
        .rev()
        .map(|j| {
            let p0 = y0 + (y1 - y0) * f64::from(j) / f64::from(n);
            let p1 = if j + 1 == n {
                y1
            } else {
                y0 + (y1 - y0) * f64::from(j + 1) / f64::from(n)
            };
            (p0, p1, 0)
        })
        .collect();
    while let Some((p0, p1, depth)) = todo.pop() {
        let near = piece_hull(run.net, (lo, hi), (p0, p1)).is_some_and(|hull| {
            run.sups.iter().any(|sup| {
                support_distance(sup, &hull, budget, run.stop).is_some_and(|x| x <= run.allowed)
            })
        });
        if near {
            continue;
        }
        let half = knot_between(run.net.knots(ParamAxis::V), p0, p1).unwrap_or(0.5 * (p0 + p1));
        if depth >= RUN_ACROSS_HALVINGS || !(p0 < half && half < p1) {
            return false;
        }
        todo.push((half, p1, depth + 1));
        todo.push((p0, half, depth + 1));
    }
    true
}

/// How far a vanishing run reaches along `u` from `from` over `part` of the section, cut into
/// `n` pieces across ([`run_piece`]): pieces of [`RUN_START`] of the net's `u` length,
/// doubling while proved, halving at most [`RUN_HALVINGS`] times where not, each stopping at
/// a knot line it would cross (its hull is one patch's).
fn run_march(run: &Run<'_>, from: f64, part: (f64, f64), n: u32, budget: &mut Budget) -> f64 {
    let d = run.net.domain();
    let mut step = (d.x_max() - d.x_min()) * RUN_START;
    let mut reached = from;
    let mut halvings = 0;
    while halvings <= RUN_HALVINGS {
        let next = knot_between(
            run.net.knots(ParamAxis::U),
            reached,
            reached + run.dir * step,
        )
        .unwrap_or(reached + run.dir * step);
        if (next - d.x_min()) * (next - d.x_max()) > 0.0 {
            break;
        }
        if run_piece(run, (reached, next), part, n, budget) {
            reached = next;
            step *= 2.0;
        } else {
            step *= 0.5;
            halvings += 1;
        }
    }
    reached
}

/// The knot line in `knots` strictly between `a` and `b` nearest `a` (either order), where
/// a piece of a vanishing run from `a` toward `b` stops ([`vanishing_run`]).
fn knot_between(knots: &[f64], a: f64, b: f64) -> Option<f64> {
    let (lo, hi) = (a.min(b), a.max(b));
    knots
        .iter()
        .copied()
        .filter(|&k| lo < k && k < hi)
        .min_by(|x, y| (x - a).abs().total_cmp(&(y - a).abs()))
}

/// The certified control-point boxes of `net` over `[u0, u1] x [v0, v1]`, the whole box
/// within one knot span each way (`patch_on`); `None` past a knot line or where the hull
/// cannot be read.
fn piece_hull(
    net: &scx_nurbs_surface::NurbsSurface<3>,
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
) -> Option<scx_nurbs_surface::hull::Hull> {
    let span = |axis: ParamAxis, a: f64, b: f64| {
        let t = net.knots(axis);
        (0..t.len().saturating_sub(1)).find(|&i| {
            matches!((t.get(i), t.get(i + 1)), (Some(&t0), Some(&t1)) if t0 <= a && a < b && b <= t1)
        })
    };
    let su = span(ParamAxis::U, u0, u1)?;
    let sv = span(ParamAxis::V, v0, v1)?;
    let patch =
        scx_nurbs_surface::bezier::patch_on(net, su, sv, Point2::new(u0, v0), Point2::new(u1, v1))?;
    scx_nurbs_surface::hull::Hull::of(&patch, 0.0)
}

/// An upper bound on the distance from every point of the convex hull of `hull`'s control
/// points to the support surface `s` (row `PF5286`): for a plane, the largest of the control
/// points' distances (linear); for a cylinder, with `r` the distance from its axis, the
/// larger of `max r - R` (`r` is convex: its largest over the hull is at a control point)
/// and `R - min (P - o) . e` (`r >= (P - o) . e` for the unit `e` square to the axis toward
/// the hull's first point, a linear bound). `None` for every other kind of support.
fn support_distance(
    s: &Surface,
    hull: &scx_nurbs_surface::hull::Hull,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let pts = hull.points();
    let first = pts.first()?;
    match s {
        Surface::Plane(pl) => {
            let o = pl.frame().origin();
            let n = pl.frame().z().as_vec();
            let mut most: f64 = 0.0;
            for q in pts {
                let x = (q[0] - Ivl::from(o.x)) * Ivl::from(n.x)
                    + (q[1] - Ivl::from(o.y)) * Ivl::from(n.y)
                    + (q[2] - Ivl::from(o.z)) * Ivl::from(n.z);
                most = most.max(x.lo.abs()).max(x.hi.abs());
            }
            most.is_finite().then_some(most)
        }
        Surface::Cylinder(c) => {
            let o = c.frame().origin();
            let a = c.frame().z().as_vec();
            let r = c.radius().mm();
            let radial = |q: &[Ivl; 3]| {
                let dx = q[0] - Ivl::from(o.x);
                let dy = q[1] - Ivl::from(o.y);
                let dz = q[2] - Ivl::from(o.z);
                let along = dx * Ivl::from(a.x) + dy * Ivl::from(a.y) + dz * Ivl::from(a.z);
                [
                    dx - along * Ivl::from(a.x),
                    dy - along * Ivl::from(a.y),
                    dz - along * Ivl::from(a.z),
                ]
            };
            let e0 = radial(first);
            let e = Vec3::new(e0[0].mid(), e0[1].mid(), e0[2].mid())
                .normalized()?
                .as_vec();
            let mut far: f64 = 0.0;
            let mut least = f64::INFINITY;
            for q in pts {
                let w = radial(q);
                let len = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
                far = far.max(len.hi);
                let x = w[0] * Ivl::from(e.x) + w[1] * Ivl::from(e.y) + w[2] * Ivl::from(e.z);
                least = least.min(x.lo);
            }
            let out = (Ivl::from(far) - Ivl::from(r))
                .hi
                .max((Ivl::from(r) - Ivl::from(least)).hi);
            out.is_finite().then_some(out)
        }
        Surface::Sphere(sp) => {
            // `|P - c|` is convex (its largest over the hull is at a control point) and at
            // least `(P - c) . e` for the unit `e` toward the hull's first point (linear)
            let c = sp.frame().origin();
            let r = sp.radius().mm();
            let from = |q: &[Ivl; 3]| {
                [
                    q[0] - Ivl::from(c.x),
                    q[1] - Ivl::from(c.y),
                    q[2] - Ivl::from(c.z),
                ]
            };
            let e0 = from(first);
            let e = Vec3::new(e0[0].mid(), e0[1].mid(), e0[2].mid())
                .normalized()?
                .as_vec();
            let mut far: f64 = 0.0;
            let mut least = f64::INFINITY;
            for q in pts {
                let w = from(q);
                far = far.max((w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt().hi);
                let x = w[0] * Ivl::from(e.x) + w[1] * Ivl::from(e.y) + w[2] * Ivl::from(e.z);
                least = least.min(x.lo);
            }
            let out = (Ivl::from(far) - Ivl::from(r))
                .hi
                .max((Ivl::from(r) - Ivl::from(least)).hi);
            out.is_finite().then_some(out)
        }
        Surface::Nurbs(n) => nurbs_support_distance(s, n, hull, budget, stop),
        _ => None,
    }
}

/// An upper bound on the distance from every point of the convex hull of `hull`'s control
/// points to the NURBS support `n` (`s`), proved over a box `B` of its parameters (row
/// `PF5286`): the least of two certified bounds, each read on every call (one reading, its
/// least taken); `None` where neither is proved.
///
/// `B` holds the feet of the hull's points (found by Newton, [`Surface::point_near`]: any
/// box will do, nothing is proved from the feet; a point with no foot is passed over),
/// widened each way by the hull's reach and kept in the support's domain; its certified
/// Bézier patches are the net's knot-span patches clipped to it ([`hulls_over`]).
///
/// The shadow bound: with `d` the axis of a cone proved to hold every normal of the support
/// over `B` ([`Surface::normal_cone_over`], below a quarter turn), the projection along `d`
/// onto a plane square to it has no fold over `B`, so the boundary of the shadow of `S(B)`
/// lies in the shadow of `S(dB)` (the open mapping theorem). Each of `B`'s four sides is a
/// curve whose Bézier control points (the side's row of each patch on it) lie past a line of
/// the plane that the hull and one certified point of the support (`S` at the centre's foot,
/// a clipped patch's corner) lie before; so the shadow of the convex hull of those, which is
/// connected and holds a point of the shadow of `S(B)`, meets no point of its boundary, and
/// lies in it. Each point `P` of the hull is then over a point `X` of `S(B)`, and `|P - X|`
/// is the difference of their heights along `d`: at most the larger of
/// `max h(P) - min h(S(B))` and `max h(S(B)) - min h(P)`, all read from control points
/// (linear, the patches' hulls). A piece over the support's edge (beside a crease the blend
/// narrows into) is not proved so.
///
/// The edge bound: each side of `B` is a curve on the support ([`side_curve_distance`]), so
/// the distance to it bounds the distance to the support; at a crease the blend narrows into,
/// the side on the domain's edge is the crease, and a piece lying over it is proved so.
fn nurbs_support_distance(
    s: &Surface,
    n: &scx_nurbs_surface::NurbsSurface<3>,
    hull: &scx_nurbs_surface::hull::Hull,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let pts = hull.points();
    let dom = n.domain();
    let mid = |q: &[Ivl; 3]| Point3::new(q[0].mid(), q[1].mid(), q[2].mid());
    // the feet, the reach of the hull and the box `B` (choices: nothing is proved from them)
    let mut start = Point2::new(
        0.5 * (dom.x_min() + dom.x_max()),
        0.5 * (dom.y_min() + dom.y_max()),
    );
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    let mut centre = Vec3::new(0.0, 0.0, 0.0);
    for q in pts {
        let m = mid(q);
        centre += m.to_vec();
        if let Some(w) = s.point_near(m, start, budget, stop).ok().flatten() {
            start = w;
            lo = [lo[0].min(w.x), lo[1].min(w.y)];
            hi = [hi[0].max(w.x), hi[1].max(w.y)];
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let centre = Point3::new(0.0, 0.0, 0.0) + centre / pts.len() as f64;
    let foot = s.point_near(centre, start, budget, stop).ok()??;
    let reach = pts
        .iter()
        .map(|q| mid(q).distance(centre))
        .fold(0.0, f64::max);
    let speed = |dir: Vec3| {
        let h = 1e-6 * (dom.x_max() - dom.x_min()).max(dom.y_max() - dom.y_min());
        let a = s.point(foot);
        let b = s.point(Point2::new(foot.x + h * dir.x, foot.y + h * dir.y));
        b.distance(a) / h
    };
    let (su, sv) = (
        speed(Vec3::new(1.0, 0.0, 0.0)),
        speed(Vec3::new(0.0, 1.0, 0.0)),
    );
    if !(su > 0.0 && sv > 0.0 && reach.is_finite()) {
        return None;
    }
    let b = Extent2d::from_bounds(
        (lo[0].min(foot.x) - reach / su).max(dom.x_min()),
        (lo[1].min(foot.y) - reach / sv).max(dom.y_min()),
        (hi[0].max(foot.x) + reach / su).min(dom.x_max()),
        (hi[1].max(foot.y) + reach / sv).min(dom.y_max()),
    )?;
    let support = hulls_over(n, b)?;
    // the four sides (u low, u high, v low, v high): the rows of the patches on each, in order
    // along it, so the row runs from the side's first end to its last
    let (p, qd) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let rows: Vec<Vec<[Ivl; 3]>> = (0..4)
        .map(|side| {
            let mut on: Vec<&scx_nurbs_surface::hull::Hull> = support
                .iter()
                .filter(|c| {
                    let r = c.uv();
                    match side {
                        0 => r.x_min() == b.x_min(),
                        1 => r.x_max() == b.x_max(),
                        2 => r.y_min() == b.y_min(),
                        _ => r.y_max() == b.y_max(),
                    }
                })
                .collect();
            if side < 2 {
                on.sort_by(|a, c| a.uv().y_min().total_cmp(&c.uv().y_min()));
            } else {
                on.sort_by(|a, c| a.uv().x_min().total_cmp(&c.uv().x_min()));
            }
            let idx: Vec<usize> = match side {
                0 => (0..=qd).collect(),
                1 => (0..=qd).map(|j| p * (qd + 1) + j).collect(),
                2 => (0..=p).map(|i| i * (qd + 1)).collect(),
                _ => (0..=p).map(|i| i * (qd + 1) + qd).collect(),
            };
            on.iter()
                .flat_map(|c| idx.iter().filter_map(|&i| c.points().get(i).copied()))
                .collect()
        })
        .collect();
    let edge = rows
        .iter()
        .filter_map(|row| side_curve_distance(pts, row))
        .fold(None, |m: Option<f64>, x| Some(m.map_or(x, |m| m.min(x))));
    let shadow = shadow_distance(s, n, b, foot, pts, &support, &rows);
    match (shadow, edge) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (x, y) => x.or(y),
    }
}

/// The shadow bound of [`nurbs_support_distance`] over `B` (`b`): its certified patches
/// `support`, the rows of its four sides `rows`, the centre's foot `foot`; `None` where the
/// normals over `B` have no cone below a quarter turn or a side does not lie past the hull.
fn shadow_distance(
    s: &Surface,
    n: &scx_nurbs_surface::NurbsSurface<3>,
    b: Extent2d,
    foot: Point2,
    pts: &[[Ivl; 3]],
    support: &[scx_nurbs_surface::hull::Hull],
    rows: &[Vec<[Ivl; 3]>],
) -> Option<f64> {
    let mid = |q: &[Ivl; 3]| Point3::new(q[0].mid(), q[1].mid(), q[2].mid());
    let (axis, _) = s.normal_cone_over(b)?;
    let d = axis.normalized()?.as_vec();
    let di = [Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z)];
    let o = s.point(foot);
    let rel = |q: &[Ivl; 3]| {
        [
            q[0] - Ivl::from(o.x),
            q[1] - Ivl::from(o.y),
            q[2] - Ivl::from(o.z),
        ]
    };
    let dot = |a: [Ivl; 3], e: [Ivl; 3]| a[0] * e[0] + a[1] * e[1] + a[2] * e[2];
    let dd = dot(di, di);
    // a coordinate of the plane along `e`: of the point's projection along `d`, exactly
    let across = |q: &[Ivl; 3], e: Vec3| {
        let ei = [Ivl::from(e.x), Ivl::from(e.y), Ivl::from(e.z)];
        let r = rel(q);
        dot(r, ei) - dot(ei, di) / dd * dot(r, di)
    };
    // one certified point of the support at the centre's foot: the corner of a patch on a
    // box of `B` a billionth of it wide from there
    let (wx, wy) = (
        1e-9 * (b.x_max() - b.x_min()),
        1e-9 * (b.y_max() - b.y_min()),
    );
    let (fx, fy) = (foot.x.min(b.x_max() - wx), foot.y.min(b.y_max() - wy));
    let at = Extent2d::from_bounds(fx, fy, fx + wx, fy + wy)?;
    let seen = *hulls_over(n, at)?.first()?.points().first()?;
    for row in rows {
        let (Some(f), Some(l)) = (row.first(), row.last()) else {
            return None;
        };
        // `e`, square to `d` and to the side's chord, toward the side
        let t = mid(l) - mid(f);
        let e = d.cross(t).normalized()?.as_vec();
        let side_mid = mid(f) + t * 0.5;
        let e = if (side_mid - o).dot(e) >= 0.0 { e } else { -e };
        let near = row
            .iter()
            .map(|q| across(q, e).lo)
            .fold(f64::INFINITY, f64::min);
        let far = pts
            .iter()
            .chain(core::iter::once(&seen))
            .map(|q| across(q, e).hi)
            .fold(f64::NEG_INFINITY, f64::max);
        // not proved where the side does not lie past the hull (NaN included)
        if far.partial_cmp(&near) != Some(core::cmp::Ordering::Less) {
            return None;
        }
    }
    // heights along `d`, divided by `|d|` (rounded down)
    let height = |q: &[Ivl; 3]| dot(rel(q), di);
    let (mut flo, mut fhi) = (f64::INFINITY, f64::NEG_INFINITY);
    for q in pts {
        let h = height(q);
        flo = flo.min(h.lo);
        fhi = fhi.max(h.hi);
    }
    let (mut slo, mut shi) = (f64::INFINITY, f64::NEG_INFINITY);
    for c in support {
        for q in c.points() {
            let h = height(q);
            slo = slo.min(h.lo);
            shi = shi.max(h.hi);
        }
    }
    let gap = (Ivl::from(fhi) - Ivl::from(slo))
        .hi
        .max((Ivl::from(shi) - Ivl::from(flo)).hi);
    let out = (Ivl::from(gap) / dd.sqrt()).hi;
    out.is_finite().then_some(out)
}

/// The certified Bézier patches of `n` over `b` as hulls: one for each knot-span rectangle
/// that meets `b` in a rectangle, clipped to `b` ([`scx_nurbs_surface::bezier::patch_on`]);
/// `None` where none does or one cannot be read.
fn hulls_over(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    b: Extent2d,
) -> Option<Vec<scx_nurbs_surface::hull::Hull>> {
    let mut out = Vec::new();
    for u in spans_in(n, ParamAxis::U, b.x_min(), b.x_max()) {
        for v in spans_in(n, ParamAxis::V, b.y_min(), b.y_max()) {
            out.push(hull_on(n, u, v)?);
        }
    }
    (!out.is_empty()).then_some(out)
}

/// Positive spans clipped to the interval, with their knot indices. Seek
/// straight to the first possible span, including after a repeated knot.
pub(super) fn spans_in(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    axis: ParamAxis,
    a: f64,
    z: f64,
) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
    let knots = n.knots(axis);
    let start = knots.partition_point(|&t| t <= a).saturating_sub(1);
    knots
        .windows(2)
        .enumerate()
        .skip(start)
        .map_while(move |(i, w)| {
            let &[t0, t1] = w.first_chunk::<2>()?;
            (t0 < z).then_some((i, a.max(t0), z.min(t1)))
        })
        .filter(|&(_, lo, hi)| lo < hi)
}

/// One clipped knot rectangle from [`spans_in`].
pub(super) fn hull_on(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    (su, u0, u1): (usize, f64, f64),
    (sv, v0, v1): (usize, f64, f64),
) -> Option<scx_nurbs_surface::hull::Hull> {
    let patch =
        scx_nurbs_surface::bezier::patch_on(n, su, sv, Point2::new(u0, v0), Point2::new(u1, v1))?;
    scx_nurbs_surface::hull::Hull::of(&patch, 0.0)
}

/// An upper bound on the distance from every point of the convex hull of `pts` to a curve on
/// the support: the Bézier pieces whose control points, in order, are `row` (a side of the
/// box [`nurbs_support_distance`] reads), the curve running from the first's box to the
/// last's (row `PF5286`). With `a`, `b` the middles of those boxes, each within `r` of its
/// end of the curve, and `delta` the farthest of `row`'s points from the line `ab` (the curve
/// lies in its pieces' hulls, so within `delta` of the line): the curve's projection onto the
/// line runs from within `r` of `a` to within `r` of `b` (continuous), so every point of the
/// chord `ab` is within `delta + 2 r` of a point of the curve, and every point `P` within
/// `|P - ab| + delta + 2 r`; `|P - ab|` is convex, so its largest over the hull is at a
/// control point, read against a certified point of the chord. A chord of no proved length
/// is read as the point `a`, `delta` not needed. `None` for an empty row or a value not
/// finite.
fn side_curve_distance(pts: &[[Ivl; 3]], row: &[[Ivl; 3]]) -> Option<f64> {
    let (f, l) = (row.first()?, row.last()?);
    let mid = |q: &[Ivl; 3]| {
        [
            Ivl::from(q[0].mid()),
            Ivl::from(q[1].mid()),
            Ivl::from(q[2].mid()),
        ]
    };
    let sub = |x: [Ivl; 3], y: [Ivl; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    let dot = |x: [Ivl; 3], y: [Ivl; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let len = |x: [Ivl; 3]| dot(x, x).sqrt();
    let (a, b) = (mid(f), mid(l));
    let r = len(sub(*f, a)).hi.max(len(sub(*l, b)).hi);
    let ab = sub(b, a);
    let ll = dot(ab, ab);
    let chord = ll.lo > 0.0;
    let delta = if chord {
        row.iter()
            .map(|q| {
                let w = sub(*q, a);
                let c = [
                    w[1] * ab[2] - w[2] * ab[1],
                    w[2] * ab[0] - w[0] * ab[2],
                    w[0] * ab[1] - w[1] * ab[0],
                ];
                (len(c) / ll.sqrt()).hi
            })
            .fold(0.0, f64::max)
    } else {
        0.0
    };
    let mut far: f64 = 0.0;
    for q in pts {
        // a point of the chord at `t` in [0, 1], certified as a box (any `t` bounds above)
        let t = if chord {
            (dot(sub(mid(q), a), ab).mid() / ll.mid()).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let ti = Ivl::from(t);
        let at = [a[0] + ti * ab[0], a[1] + ti * ab[1], a[2] + ti * ab[2]];
        far = far.max(len(sub(*q, at)).hi);
    }
    let out = (Ivl::from(far) + Ivl::from(delta) + Ivl::from(2.0) * Ivl::from(r)).hi;
    out.is_finite().then_some(out)
}

/// The farthest a ball about `vertex` (at `v`) may reach (module doc, "The ball"): a lower
/// bound on the distance from `v` to every boundary edge in `bounds` (both faces') that does
/// not end at `vertex` ([`edge_lower`]).
fn cap(bounds: [&[Bound<'_>]; 2], body: &Brep, vertex: VertexId, v: Point3, want: f64) -> f64 {
    let ends_here = |bd: &Bound<'_>| {
        body.edge(bd.edge)
            .is_some_and(|e| e.start().id() == vertex || e.end().id() == vertex)
    };
    bounds
        .iter()
        .flat_map(|x| x.iter())
        .filter(|bd| !ends_here(bd))
        .map(|bd| {
            let d = edge_lower(v, bd.curve, &bd.bx);
            if d >= want {
                return d;
            }
            d.max(split_lower(
                v,
                bd.curve,
                bd.over.min(),
                bd.over.max(),
                want,
                CAP_DEPTH,
            ))
        })
        .fold(f64::INFINITY, f64::min)
}

/// How many times [`split_lower`] halves an edge's interval at most.
const CAP_DEPTH: u32 = 12;

/// A lower bound on the distance from `v` to `curve` over `[lo, hi]`, read from the
/// certified boxes of halves of the interval while a half's box lies nearer than `want`
/// (row PF2523): a long curved edge's whole box may hold a vertex its curve passes far from
/// (26766's outer fillet, whose edge down to the floor boxes the round's corner at its far
/// end, so the corner's ball was capped at nothing). Halves at most `depth` times. A half is
/// not halved again once its box's bound is at least half the distance from `v` to the
/// curve's point at the half's middle: that distance is at least the half's true least
/// distance, so the bound is then within a factor of two of it, and halving further could at
/// most double it. An edge truly within `want` (which must cover the ball's uncut radius)
/// never proves `want`; without this stop it halved every level, about 8,000 boxes an edge.
/// perf: a few boxes per level, only for an edge whose whole box lies nearer than the
/// ball's uncut radius (row PF2523; counts in docs/research/88, ssi-contact-8).
fn split_lower(v: Point3, curve: &Curve, lo: f64, hi: f64, want: f64, depth: u32) -> f64 {
    let p = curve.enclose_over(lo, hi);
    let d = box_lower(v, &[p.x, p.y, p.z]);
    if d >= want || depth == 0 || !d.is_finite() {
        return d;
    }
    let mid = 0.5 * (lo + hi);
    if !(lo < mid && mid < hi) || d >= 0.5 * curve.point(mid).distance(v) {
        return d;
    }
    let halves = split_lower(v, curve, lo, mid, want, depth - 1).min(split_lower(
        v,
        curve,
        mid,
        hi,
        want,
        depth - 1,
    ));
    d.max(halves)
}

/// A lower bound on the distance from `v` to an edge on `curve` whose certified box is `bx`:
/// the box's, and for a line the larger of that and the line's own distance (row `PF2439`).
/// A straight edge running across the axes has a box far wider than itself, which may hold
/// a vertex well off it: a straight wall of a groove's round, patterned about an axis, held
/// its neighbour edge's far vertex in one copy's box and not in the others', so that copy's
/// ball reached nowhere and the pair spent its budget in the asks the ball would have cut.
/// perf: one interval distance to a line per straight edge read for a cap; a private
/// patterned groove body's Full check 16,899,905 units with two pairs left `Exhausted`
/// -> 3,056,328, all decided (docs/research/88 "sc-hangs-4 slice 3").
fn edge_lower(v: Point3, curve: &Curve, bx: &[Ivl; 3]) -> f64 {
    let boxed = box_lower(v, bx);
    match curve {
        Curve::Line(line) => boxed.max(line_apart(line, &[v], 0.0)),
        _ => boxed,
    }
}

/// A uv box of face `f` (of uv box `uv`) about `vertex`'s foot whose image lies within `r`
/// of `at`: half-widths `h_u`, `h_v` with `h_u |S_u| <= r / 4` and `h_v |S_v| <= r / 4` for
/// certified bounds on the speeds over the box itself ([`super::band::speeds`]), so by the
/// mean value theorem every point of it lies within `r / 2` of the foot's image, which lies
/// within `r / 2` of `at` (checked). Cut to `uv`. The first box takes the speeds over all of
/// `uv`; a side is then doubled while the doubled box's certified image
/// ([`Surface::box_over`](scx_surface::Surface::box_over)) still lies within `r` of `at`
/// (row `PF1502`: a corner patch slow near its vertex and fast across the rest of its box,
/// rig 17346, whose first hole held a tenth of the ball; and 1207 bar-top r0-5, whose hole
/// side, sized by the speeds' sum, cut the faces' near-tangent zone where they part by about
/// a quarter of the allowance and the intersector refused there). The image's own enclosure
/// is the ball's own test: a point of the face whose parameters lie in the box lies in the
/// box's image, so in the ball. Each box is proved by its own bound, so this sizes the hole
/// by a stated bound; it re-asks nothing.
/// `s` is the face's surface as [`local`] read it. Where a shared edge's tube dropped an end
/// run at the vertex, `toward` holds the run's pcurve enclosure: a box kept square about the
/// foot stops where its far corner on the other side leaves the ball, short of the run that
/// leaves the vertex along one side (row `PF2307`), so each side of the first box `toward`
/// lies beyond first grows on its own toward it while the image stays in the ball, and the
/// square doubling after keeps that growth.
/// `None` where the face does not pass the vertex plainly, a speed is not finite or the
/// foot lies too far.
pub(super) fn hole(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    vertex: VertexId,
    at: Point3,
    r: f64,
    toward: &[Extent2d],
    kept: &mut KeptSpeeds,
) -> Option<Extent2d> {
    let p = passage(f, vertex, at, r)?;
    // Where the face's seam runs into the vertex, the hole runs on past the box's end across
    // it ([`across_seam`]); [`seam_copies`] carries it to the other end.
    // The runs are read beside the foot ([`runs_about`], row `PF2838`).
    let runs = runs_about(f, s, vertex, p.foot, toward);
    hole_at(f, s, seam_box(f, s, vertex, uv), p.foot, at, r, &runs, kept)
}

/// [`hole`] about the uv point `foot` of the face's box `uv`.
#[allow(clippy::too_many_arguments)]
fn hole_at(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    foot: Point2,
    at: Point3,
    r: f64,
    toward: &[Extent2d],
    kept: &mut KeptSpeeds,
) -> Option<Extent2d> {
    let off = (s.point(foot) - at).length();
    if off.is_nan() || off > 0.5 * r {
        return None;
    }
    // Sizing only, every box below proved in the ball by its own image enclosure: a
    // procedural face's speeds read on its net, as its box is (row `PF2715`).
    let [su, sv] = kept.of(f, s, uv)?;
    let mut h = [0.25 * r / su, 0.25 * r / sv];
    let positive = |h: f64| h.is_finite() && h > 0.0;
    if !h.into_iter().all(positive) {
        return None;
    }
    let fits = |cand: Extent2d| within(s, cand, at, r);
    // Rounding of the box's sides moves its image by a few ulps of the parameters times the
    // speeds, far inside the half of `r` left over.
    let about = |[hu, hv]: [f64; 2]| {
        Extent2d::from_bounds(
            (foot.x - hu).max(uv.x_min()),
            (foot.y - hv).max(uv.y_min()),
            (foot.x + hu).min(uv.x_max()),
            (foot.y + hv).min(uv.y_max()),
        )
    };
    let mut run = about(h)?;
    if let Some(toward) = toward_hull(foot, toward, uv) {
        // Toward a dropped end run first (row `PF2307`): each side of the first box that `toward`
        // (the foot and the dropped runs, [`toward_hull`]) lies beyond grows on its own, at most to
        // `toward`'s side, doubling its step while the box's image stays in the ball and halving
        // it [`HOLE_HALVINGS`] times once a step leaves it. Every box kept is proved in the ball
        // by its own image enclosure; a step that leaves it is not taken, so this only sizes the
        // hole (no answer is re-asked).
        // perf: at most `HOLE_HALVINGS + 1` image enclosures more per side, plus one per
        // doubling, only at a vertex where a tube dropped a run (row PF2307).
        let goal = [
            toward.x_min().max(uv.x_min()),
            toward.x_max().min(uv.x_max()),
            toward.y_min().max(uv.y_min()),
            toward.y_max().min(uv.y_max()),
        ];
        let side = |b: Extent2d, k: usize| match k {
            0 => b.x_min(),
            1 => b.x_max(),
            2 => b.y_min(),
            _ => b.y_max(),
        };
        let with = |b: Extent2d, k: usize, x: f64| match k {
            0 => Extent2d::from_bounds(x, b.y_min(), b.x_max(), b.y_max()),
            1 => Extent2d::from_bounds(b.x_min(), b.y_min(), x, b.y_max()),
            2 => Extent2d::from_bounds(b.x_min(), x, b.x_max(), b.y_max()),
            _ => Extent2d::from_bounds(b.x_min(), b.y_min(), b.x_max(), x),
        };
        // The side with the farthest to grow first (row `PF2850`, sizing only): a run leaving
        // the foot along a diagonal in uv is enclosed by a box wider than itself, and grown in
        // a fixed order the side across the run took the ball's room, so the side along it
        // stopped short of the run's end (the tube flare's split corner).
        let speed = [su, su, sv, sv];
        let far = |k: usize| match (goal.get(k), speed.get(k)) {
            (Some(&g), Some(&s)) => (g - side(run, k)).abs() * s,
            _ => 0.0,
        };
        let mut order = [0, 1, 2, 3];
        order.sort_by(|&i, &j| far(j).total_cmp(&far(i)));
        for k in order {
            let Some(&g) = goal.get(k) else {
                continue;
            };
            // The way side `k` grows: down for the low sides, up for the high ones.
            let out = if k % 2 == 0 { -1.0 } else { 1.0 };
            if (g - side(run, k)) * out <= 0.0 {
                continue;
            }
            let first = h.get(k / 2).copied().unwrap_or(0.0);
            let mut step = first;
            let mut halvings = 0;
            while (g - side(run, k)) * out > 0.0 && halvings <= HOLE_HALVINGS {
                let x = side(run, k) + out * step;
                let x = if (x - g) * out > 0.0 { g } else { x };
                if let Some(cand) = with(run, k, x).filter(|&cand| fits(cand)) {
                    run = cand;
                    if halvings == 0 {
                        step *= 2.0;
                    }
                } else {
                    step *= 0.5;
                    halvings += 1;
                }
            }
        }
    }
    // The square doubling then keeps the grown run (each candidate is its box joined with
    // the run's), so a side widened about the foot cannot take the room the run needs.
    // perf: at most one image enclosure per doubling, a few per hole on the cases measured
    // (rows PF1502, PF1257).
    let mut bx = run;
    let mut grow = [true; 2];
    while grow.contains(&true) {
        for k in 0..2 {
            let mut wide = h;
            let (Some(g), Some(w)) = (grow.get_mut(k), wide.get_mut(k)) else {
                continue;
            };
            if !*g {
                continue;
            }
            *w *= 2.0;
            let Some(cand) = about(wide).map(|c| c.union(run)).filter(|&cand| fits(cand)) else {
                *g = false;
                continue;
            };
            // A side that covers the face's box across has nothing left to take.
            *g = if k == 0 {
                cand.x_min() > uv.x_min() || cand.x_max() < uv.x_max()
            } else {
                cand.y_min() > uv.y_min() || cand.y_max() < uv.y_max()
            };
            (h, bx) = (wide, cand);
        }
    }
    Some(bx)
}

/// The holes of a face collapsed to `vertex` (a pole of its uv, row `PF2850`) besides
/// [`hole`]'s square about the out edge's foot: every point of the collapsed side is the
/// vertex, so the face about it runs along the whole side, and its two edges leave the vertex
/// from the side's two ends in uv. So the square about the in edge's foot too ([`hole`]'s
/// sizing, where the band beside that edge is cut short and the strip past the cut is asked),
/// and the strip along the whole side, its far side grown as [`hole`]'s sides grow toward a
/// run (doubling, then halving [`HOLE_HALVINGS`] times). Each box is proved in the ball by its
/// own image enclosure ([`within`]); sizing only, nothing is re-asked. Empty where the face
/// passes no collapsed use at the vertex. Taken only where both faces are collapsed there
/// (`cross::pair`). The pf87 dome's halves at their pole: the square
/// about one foot held a twelfth of the side, and the asks beside it met at the pole.
// perf: up to `HOLE_HALVINGS + 1` image enclosures more per doubling for the strip and one
// square's, per face and ball, only where the face passes the vertex across a collapsed edge.
pub(super) fn pole_holes(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    vertex: VertexId,
    at: Point3,
    r: f64,
    kept: &mut KeptSpeeds,
) -> Vec<Extent2d> {
    let mut out = Vec::new();
    let Some(along) = collapsed_along(f, vertex) else {
        return out;
    };
    let Some(foot_in) = pass_uses(f, vertex).and_then(|(_, u)| use_end(u, vertex, false)) else {
        return out;
    };
    out.extend(hole_at(f, s, uv, foot_in, at, r, &[], kept));
    // The strip: the across parameter from the side (the end of `uv` nearer the foot) inward.
    let Some([su, sv]) = kept.of(f, s, uv) else {
        return out;
    };
    let (c, lo, hi, speed) = match along {
        ParamAxis::U => (foot_in.y, uv.y_min(), uv.y_max(), sv),
        ParamAxis::V => (foot_in.x, uv.x_min(), uv.x_max(), su),
    };
    let (side, inward) = if (c - lo).abs() <= (hi - c).abs() {
        (lo, 1.0)
    } else {
        (hi, -1.0)
    };
    let strip = |depth: f64| {
        let x = (side + inward * depth).clamp(lo, hi);
        let (a, b) = if inward > 0.0 { (side, x) } else { (x, side) };
        match along {
            ParamAxis::U => Extent2d::from_bounds(uv.x_min(), a, uv.x_max(), b),
            ParamAxis::V => Extent2d::from_bounds(a, uv.y_min(), b, uv.y_max()),
        }
        .filter(|&bx| within(s, bx, at, r))
    };
    let first = 0.25 * r / speed;
    if !(first.is_finite() && first > 0.0) {
        return out;
    }
    let Some(mut kept) = strip(first) else {
        return out;
    };
    let (mut depth, mut step, mut halvings) = (first, first, 0);
    while halvings <= HOLE_HALVINGS && depth < hi - lo {
        if let Some(bx) = strip(depth + step) {
            (kept, depth) = (bx, depth + step);
            if halvings == 0 {
                step *= 2.0;
            }
        } else {
            step *= 0.5;
            halvings += 1;
        }
    }
    out.push(kept);
    out
}

/// Whether face `f`'s loop passes `vertex` across a collapsed edge (a pole of its uv) along
/// a side ([`collapsed_along`]): the face's points about the vertex are the whole side's
/// neighbourhood, which no band along a shared edge holds (row `PF2850`).
pub(super) fn collapsed_at(f: Face<'_>, vertex: VertexId) -> bool {
    collapsed_along(f, vertex).is_some()
}

/// The parameter along the collapsed side face `f`'s loop passes `vertex` across (a pole of
/// its uv): the axis along which the collapsed use's pcurve runs further. `None` where the
/// loop passes no collapsed use there, or its use is a point.
pub(super) fn collapsed_along(f: Face<'_>, vertex: VertexId) -> Option<ParamAxis> {
    f.loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| collapsed(u.edge().shape()) && u.start().id() == vertex)
        .find_map(|u| match u.geom() {
            UseGeom::Point(_) => None,
            UseGeom::Pcurve { curve, interval } => {
                let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
                let (du, dv) = ((q.x - p.x).abs(), (q.y - p.y).abs());
                if du > dv {
                    Some(ParamAxis::U)
                } else if dv > du {
                    Some(ParamAxis::V)
                } else {
                    None
                }
            }
        })
}

/// The least uv box holding `foot` and every box of `toward` (a tube's dropped end runs'
/// pcurve enclosures at the vertex, row `PF2307`), cut to `uv`. A hole that holds it leaves
/// no part of a dropped run outside it. `None` where `toward` is empty.
fn toward_hull(foot: Point2, toward: &[Extent2d], uv: Extent2d) -> Option<Extent2d> {
    let first = toward.first()?;
    let all = toward.iter().fold(*first, |h, b| h.union(*b));
    Extent2d::from_bounds(
        all.x_min().min(foot.x).max(uv.x_min()),
        all.y_min().min(foot.y).max(uv.y_min()),
        all.x_max().max(foot.x).min(uv.x_max()),
        all.y_max().max(foot.y).min(uv.y_max()),
    )
}

/// Whether `hull` is degenerate within the face's box `uv`: across an axis its width is lost
/// when added to the box's own (zero at the face's scale), or it is no wider than the rounding
/// of an evaluated point of a degree-`p` pcurve at its own size ([`point_rounding`], the pin's
/// `evaluation_rounding`), so it encloses no area of the face: it is one value, the run's
/// pcurve's along an iso line and the vertex's foot found by Newton, each had only to its
/// rounding. A run along an iso line is enclosed so: a cylinder's arc at `v = 0`, its box `v`
/// in +-2e-300; a G2 band's rail-wise iso line `u = 20` along a pocket's side wall, its box `u`
/// in `[20 - ulp, 20 + ulp]` (row PF5209: as a hole it cut the band's asks into a sliver that
/// was that iso line, lying in the wall's plane, and the intersector refused it); the same
/// line `u = 10` along the other wall, the vertex's foot two units in the last place below 10
/// (row PF5365: the wall's edge ends on the rail, where the foot is had by Newton), and the
/// cubic pcurve's control points from `10 - 2 ulp` to `10 + 3 ulp`, enclosed over the run to
/// `10 + 4 ulp` (row PF5424: the knot removal that made the pcurve rounds its points so; a
/// count of units in the last place, four, took that run as a hole). Taken out of the asks it
/// is not a hole, only borders on the run itself, along the shared edge where the faces meet,
/// and the intersector refuses there (`faces_cross_shared`).
fn encloses_no_area(hull: Extent2d, uv: Extent2d, p: usize) -> bool {
    thin_axes(hull, uv, p).contains(&true)
}

/// Across which axes (`u`, `v`) the box `hull` is one value within the face's box `uv`
/// ([`encloses_no_area`]).
fn thin_axes(hull: Extent2d, uv: Extent2d, p: usize) -> [bool; 2] {
    let lost = |lo: f64, hi: f64, box_lo: f64, box_hi: f64| {
        let span = box_hi - box_lo;
        span + (hi - lo) <= span || hi - lo <= point_rounding(p, lo.abs().max(hi.abs()))
    };
    [
        lost(hull.x_min(), hull.x_max(), uv.x_min(), uv.x_max()),
        lost(hull.y_min(), hull.y_max(), uv.y_min(), uv.y_max()),
    ]
}

/// The highest degree of face `f`'s pcurves at `vertex`, whose enclosures are the runs a hole
/// there holds ([`encloses_no_area`]): a NURBS pcurve's degree, 1 for any other.
fn run_degree(f: Face<'_>, vertex: VertexId) -> usize {
    f.loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| u.start().id() == vertex || u.end().id() == vertex)
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some(match curve {
                Curve2::Nurbs(n) => n.degree(),
                _ => 1,
            }),
            UseGeom::Point(_) => None,
        })
        .max()
        .unwrap_or(1)
}

/// The least uv box holding the foot of `vertex` on face `f` and the dropped end runs
/// `toward` of the tubes there ([`toward_hull`], row `PF2458`), where its certified image lies
/// in the ball (`at`, `r`); `None` where there is no run, or the image leaves the ball.
///
/// [`hole`] grows its square toward the runs, but the square keeps its width across them:
/// where the ball is sized by the runs' reach alone ([`reach_toward`]), its corner across the
/// run's far end leaves the ball first, and the square stops short of the kept tube (the
/// shelled box's top against its corner patches: a column 0.025 wide in `u`, where the faces
/// touch along the joint and the intersector refuses). The hull is the run itself, as narrow
/// across as the run's enclosure, so its image lies within the reach the ball was sized to.
/// Taken out of the asks beside the square, by the same proof: every point of the face with
/// its parameters in it lies in the ball. Sizing only: no answer is re-asked. `None` too where
/// the hull is degenerate ([`encloses_no_area`]): it holds none of the face.
// perf: one image enclosure per face at a vertex where a tube dropped a run (row PF2458).
pub(super) fn run_hole(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    vertex: VertexId,
    at: Point3,
    r: f64,
    toward: &[Extent2d],
) -> Option<Extent2d> {
    let hull = run_box(f, s, uv, vertex, toward)?;
    if encloses_no_area(hull, uv, run_degree(f, vertex)) {
        return None;
    }
    within(s, hull, at, r).then_some(hull)
}

/// The uv box a hole about `vertex` on face `f` takes for the tubes' dropped end runs
/// `toward` there ([`run_hole`]), which the ball is sized to hold ([`reach_toward`]): the
/// hull of the foot and the runs ([`toward_hull`]), each run that is one value across an axis
/// (a run along an iso line, [`thin_axes`]) taken as its square ([`squared`]). Row `PF5823`:
/// the coil groove flank's run along its iso line `v = 1` at a foot corner held no area, so
/// the ball was sized to the run's reach alone and the square hole about the foot, whose far
/// corner across the run leaves the ball first, stopped short of the run's far end: the asks
/// kept a sliver beside the kept tube, on the crease, where the intersector refused. At the
/// other flank's corner the foot lies 1e-12 off the run's iso line `v = 0` (had by Newton),
/// so the hull of the foot and the run had a width and the run was not seen as one value:
/// each run is read on its own. The square is the run grown across by its own length both
/// ways, a box with width, so the ball sized to hold it holds the run with room across it,
/// and the hole takes the run out of the asks with the face beside it, not as a sliver along
/// the iso line (row `PF5209`). `None` where there is no run. Sizing only.
fn run_box(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    vertex: VertexId,
    toward: &[Extent2d],
) -> Option<Extent2d> {
    let ft = foot(f, vertex)?;
    let p = run_degree(f, vertex);
    let runs: Vec<Extent2d> = runs_about(f, s, vertex, ft, toward)
        .into_iter()
        .map(|r| squared(r, uv, p))
        .collect();
    toward_hull(ft, &runs, seam_box(f, s, vertex, uv))
}

/// A dropped run's box `run` on a face of box `uv` whose pcurves are of degree `p`, as a
/// hole takes it ([`run_box`]): itself where it encloses area; where it is one value across
/// one axis ([`thin_axes`], a run along an iso line), the square on it, grown across that
/// axis by its length along the other, both ways; itself where it is one value across both.
fn squared(run: Extent2d, uv: Extent2d, p: usize) -> Extent2d {
    let grown = match thin_axes(run, uv, p) {
        [true, false] => {
            let l = run.y_length();
            Extent2d::from_bounds(run.x_min() - l, run.y_min(), run.x_max() + l, run.y_max())
        }
        [false, true] => {
            let l = run.x_length();
            Extent2d::from_bounds(run.x_min(), run.y_min() - l, run.x_max(), run.y_max() + l)
        }
        _ => None,
    };
    grown.unwrap_or(run)
}

/// The cells of face `f`'s uv box `uv` (read as `s`) about `vertex` whose certified image lies
/// in the ball of radius `r` about `at` (row `PF2331`, ruled 12-09), as few boxes as
/// [`union_of`] gives; [`grown`] widens the hole inside them. A hole is a box grown about the
/// foot by its own image ([`hole`]), and its sides stop where the image's box first leaves the
/// ball: a part of the face beside it whose own image lies in the ball may still hold a point
/// the intersector does not resolve (pt-11f84741: the strip's touch at `0.76 r` from the
/// vertex). So the part of `uv` about the foot that the ball may reach
/// ([`general::ball_box`], cut to `uv`; sizing only) is cut into cells, each quartered
/// ([`BALL_CELL_HALVINGS`] times at most) while its certified image meets the ball's sphere: a
/// cell whose image lies in the ball (the [`within`] proof, per cell) is kept, and one past it
/// or left at the last halving is not. A cell inside `hole` is left out (the hole holds it).
/// Empty where the foot or the ball's box cannot be had.
// perf: up to four image enclosures per cell the ball's sphere crosses, per halving, once per
// face and ball (row PF2331).
pub(super) fn spent(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    vertex: VertexId,
    at: Point3,
    r: f64,
    hole: Extent2d,
) -> Vec<Extent2d> {
    let mut taken: Vec<Extent2d> = Vec::new();
    let region = foot(f, vertex)
        .and_then(|ft| general::ball_box(s, ft, r))
        .and_then(|b| b.intersect(uv));
    let Some(region) = region else {
        return taken;
    };
    let mut cells = vec![(region, 0_u32)];
    while let Some((cell, depth)) = cells.pop() {
        if hole.intersect(cell) == Some(cell) {
            continue;
        }
        let Some(img) = s.box_over(cell) else {
            continue;
        };
        let b = [
            Ivl::new(img.x_min(), img.x_max()),
            Ivl::new(img.y_min(), img.y_max()),
            Ivl::new(img.z_min(), img.z_max()),
        ];
        if box_lower(at, &b) > r {
            continue;
        }
        if img.max_distance_to_point(at) * (1.0 + 8.0 * f64::EPSILON) <= r {
            taken.push(cell);
            continue;
        }
        if depth >= BALL_CELL_HALVINGS {
            continue;
        }
        let m = cell.mid();
        for (x0, y0, x1, y1) in [
            (cell.x_min(), cell.y_min(), m.x, m.y),
            (m.x, cell.y_min(), cell.x_max(), m.y),
            (cell.x_min(), m.y, m.x, cell.y_max()),
            (m.x, m.y, cell.x_max(), cell.y_max()),
        ] {
            if let Some(q) = Extent2d::from_bounds(x0, y0, x1, y1)
                && q.x_min() < q.x_max()
                && q.y_min() < q.y_max()
            {
                cells.push((q, depth + 1));
            }
        }
    }
    union_of(&taken)
}

/// How many times [`spent`] quarters the ball's part of a face's box: its cells are at least
/// `2^-4` of that box's sides, about a quarter of the ball's radius on a chart of even speeds
/// (the ball's box is twice the radius each way about the foot). A method constant, not a
/// tolerance: every cell kept is proved in the ball by its own image enclosure, so it widens
/// no bound; it only sets how near the ball's sphere [`grown`] can take the hole (row
/// `PF2331`: on pt-11f84741 and pt-3b8a208c 3 halvings leave the pair undecided and 4 decide
/// it, check-undecided-16).
const BALL_CELL_HALVINGS: u32 = 4;

/// The hole `hole` grown side by side inside `hole` and the proved `cells` ([`spent`], row
/// `PF2331`, ruled 12-09 route (a)), as one box: the asks stay boxes less one hole, and no
/// staircase of cell sides is left across them (cut at the cells themselves, an ask's border
/// lay on the joint's crossing beside the ball, where the intersector refuses: scx-blend
/// `split_invariance`, check-undecided-16). Each side in turn moves out over the cells'
/// sides while the strip it adds is covered by the hole and the cells, until no side moves;
/// of four orders of the sides (either axis first, either end first), the box of the largest
/// uv area is kept (the first on a tie). Every point of it lies in a box proved in the ball,
/// so it is a hole by the same proof; this only sizes it (nothing is re-asked). Cut to `uv`.
// perf: no image enclosure; a cover test (`less_all`) per cell side tried, per side and order.
pub(super) fn grown(hole: Extent2d, cells: &[Extent2d], uv: Extent2d) -> Extent2d {
    if cells.is_empty() {
        return hole;
    }
    let mut proved: Vec<Extent2d> = cells.to_vec();
    proved.push(hole);
    let covered = |b: Extent2d| less_all(b, &proved).is_empty();
    // the cells' sides along each axis, ascending
    let mut stops = [Vec::new(), Vec::new()];
    let [xs, ys] = &mut stops;
    for c in cells {
        xs.extend([c.x_min(), c.x_max()]);
        ys.extend([c.y_min(), c.y_max()]);
    }
    for s in &mut stops {
        s.sort_by(f64::total_cmp);
        s.dedup();
    }
    // side k of `b`: 0 u low, 1 u high, 2 v low, 3 v high
    let side = |b: Extent2d, k: usize| match k {
        0 => b.x_min(),
        1 => b.x_max(),
        2 => b.y_min(),
        _ => b.y_max(),
    };
    let with = |b: Extent2d, k: usize, x: f64| match k {
        0 => Extent2d::from_bounds(x, b.y_min(), b.x_max(), b.y_max()),
        1 => Extent2d::from_bounds(b.x_min(), b.y_min(), x, b.y_max()),
        2 => Extent2d::from_bounds(b.x_min(), x, b.x_max(), b.y_max()),
        _ => Extent2d::from_bounds(b.x_min(), b.y_min(), b.x_max(), x),
    };
    // the strip side `k` adds moving from `b`'s side to `x`
    let strip = |b: Extent2d, k: usize, x: f64| match k {
        0 => Extent2d::from_bounds(x, b.y_min(), b.x_min(), b.y_max()),
        1 => Extent2d::from_bounds(b.x_max(), b.y_min(), x, b.y_max()),
        2 => Extent2d::from_bounds(b.x_min(), x, b.x_max(), b.y_min()),
        _ => Extent2d::from_bounds(b.x_min(), b.y_max(), b.x_max(), x),
    };
    let limit = [uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max()];
    let push = |b: Extent2d, k: usize| -> Extent2d {
        let out = k % 2 == 1;
        let (Some(axis), Some(&lim)) = (stops.get(k / 2), limit.get(k)) else {
            return b;
        };
        let from = side(b, k);
        let ahead: Vec<f64> = if out {
            axis.iter()
                .copied()
                .filter(|&x| x > from && x <= lim)
                .collect()
        } else {
            axis.iter()
                .rev()
                .copied()
                .filter(|&x| x < from && x >= lim)
                .collect()
        };
        let mut got = b;
        for x in ahead {
            match (strip(b, k, x).filter(|&s| covered(s)), with(b, k, x)) {
                (Some(_), Some(c)) => got = c,
                _ => break,
            }
        }
        got
    };
    let orders = [[0, 1, 2, 3], [2, 3, 0, 1], [1, 0, 3, 2], [3, 2, 1, 0]];
    let mut best = hole;
    let area = |b: Extent2d| (b.x_max() - b.x_min()) * (b.y_max() - b.y_min());
    for order in orders {
        let mut b = hole;
        loop {
            let before = b;
            for &k in &order {
                b = push(b, k);
            }
            if b == before {
                break;
            }
        }
        if area(b) > area(best) {
            best = b;
        }
    }
    best
}

/// How far from `at` the hole about `vertex` on face `f` (surface `s`, uv box `uv`) must
/// reach to hold the vertex's foot and the dropped end runs `toward` of the tubes at the
/// vertex (row `PF2307`, [`toward_hull`]): the farthest point of that box's certified image.
/// The ball is sized at least so, so that [`hole`] can grow over the runs and leave no
/// column of the face between it and the kept tube, which holds the joint and which the
/// intersector does not resolve. `None` where there is no run or its image cannot be
/// enclosed: sizing only.
pub(super) fn reach_toward(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    vertex: VertexId,
    at: Point3,
    toward: &[Extent2d],
) -> Option<f64> {
    // Across a face's seam at the vertex the runs are read beside the foot ([`runs_about`]),
    // on the box run on past its ends ([`seam_box`]).
    let hull = run_box(f, s, uv, vertex, toward)?;
    let d = s.box_over(hull)?.max_distance_to_point(at) * (1.0 + 8.0 * f64::EPSILON);
    d.is_finite().then_some(d)
}

/// How many times a hole's side halves its step once a doubling leaves the ball ([`hole`]):
/// a side then stops within `2^-3` of its first step short of the widest, a choice
/// of method (row `PF2307`). A method constant, not a tolerance: it bounds a sizing search
/// in which every box kept is proved in the ball by its own image enclosure, so it widens
/// no bound and changes no answer, only how much of the run the hole takes (ruled 12-08).
const HOLE_HALVINGS: u32 = 3;

/// Whether the image of the uv box `bx` on `s` lies within `r` of `at`: the farthest corner
/// of its certified box ([`Surface::box_over`](scx_surface::Surface::box_over)), rounded up.
/// A point of a face read as `s` whose parameters lie in `bx` then lies in the ball.
pub(super) fn within(s: &Surface, bx: Extent2d, at: Point3, r: f64) -> bool {
    s.box_over(bx)
        .is_some_and(|img| img.max_distance_to_point(at) * (1.0 + 8.0 * f64::EPSILON) <= r)
}

/// `bx` less the box `hole`, as at most four boxes (the sides left and right of the hole,
/// then below and above it between them); `bx` itself when they do not overlap.
pub(super) fn less(bx: Extent2d, hole: Extent2d) -> Vec<Extent2d> {
    let (x0, x1) = (hole.x_min().max(bx.x_min()), hole.x_max().min(bx.x_max()));
    let (y0, y1) = (hole.y_min().max(bx.y_min()), hole.y_max().min(bx.y_max()));
    if x0 >= x1 || y0 >= y1 || x0.is_nan() || y0.is_nan() {
        return vec![bx];
    }
    [
        Extent2d::from_bounds(bx.x_min(), bx.y_min(), x0, bx.y_max()),
        Extent2d::from_bounds(x1, bx.y_min(), bx.x_max(), bx.y_max()),
        Extent2d::from_bounds(x0, bx.y_min(), x1, y0),
        Extent2d::from_bounds(x0, y1, x1, bx.y_max()),
    ]
    .into_iter()
    .flatten()
    .filter(|b| b.x_min() < b.x_max() && b.y_min() < b.y_max())
    .collect()
}

/// `bx` less every box of `holes`, as few boxes as a sweep across either axis gives
/// (row `SD249`): the box is cut into slabs at the holes' sides along one axis, each slab's
/// free stretches across it are what the holes crossing it leave, and a stretch carried on
/// unchanged from one slab to the next is one box. The axis giving fewer boxes is taken
/// (`u` on a tie). A tube's pieces along a pcurve leave about two boxes a piece, where
/// cutting the box by each hole in turn ([`less`]) leaves more. The boxes are disjoint but
/// for shared sides and cover `bx` less the holes' insides exactly.
pub(super) fn less_all(bx: Extent2d, holes: &[Extent2d]) -> Vec<Extent2d> {
    let cut: Vec<Extent2d> = holes
        .iter()
        .filter_map(|h| h.intersect(bx))
        .filter(|h| h.x_min() < h.x_max() && h.y_min() < h.y_max())
        .collect();
    if cut.is_empty() {
        return vec![bx];
    }
    fewest([0, 1].map(|axis| swept(bx, &cut, axis, false)))
}

/// `bx` less every box of `holes`, as [`less_all`] but always swept along `axis` (0 for `u`):
/// cut into slabs across that axis at the holes' sides. `cross` takes the boxes past a
/// joint's end so (module doc, "Past a joint's end", row `PF3438`): the boxes stand on the
/// joint's side and narrow toward its end vertex, and slabs along the side, the fewer, would
/// leave asks no wider than the narrowest box running beside the joint, whose image lies
/// within the coincidence of the other face over the whole ask (the faces touch along the
/// joint), and the intersector reads that as the faces being one surface there. Cut across
/// the side, the stretch along the joint stays one ask as wide as the box.
pub(super) fn less_along(bx: Extent2d, holes: &[Extent2d], axis: usize) -> Vec<Extent2d> {
    let cut: Vec<Extent2d> = holes
        .iter()
        .filter_map(|h| h.intersect(bx))
        .filter(|h| h.x_min() < h.x_max() && h.y_min() < h.y_max())
        .collect();
    if cut.is_empty() {
        return vec![bx];
    }
    swept(bx, &cut, axis, false)
}

/// The union of `boxes` as disjoint boxes (but for shared sides), as few as the sweep of
/// [`less_all`] across either axis gives (row `SD249`): a stretch the boxes cover carried on
/// unchanged from one slab to the next is one box. Empty boxes are left out.
pub(super) fn union_of(boxes: &[Extent2d]) -> Vec<Extent2d> {
    let kept: Vec<Extent2d> = boxes
        .iter()
        .copied()
        .filter(|h| h.x_min() < h.x_max() && h.y_min() < h.y_max())
        .collect();
    let Some(hull) = kept.iter().copied().reduce(Extent2d::union) else {
        return Vec::new();
    };
    fewest([0, 1].map(|axis| swept(hull, &kept, axis, true)))
}

/// The shorter of the two sweeps, the first on a tie.
fn fewest([by_u, by_v]: [Vec<Extent2d>; 2]) -> Vec<Extent2d> {
    if by_v.len() < by_u.len() { by_v } else { by_u }
}

/// The sweep of [`less_all`] along `axis` (0 for `u`), with `boxes` within `bx` and not empty:
/// the stretches the boxes leave free in each slab, or those they cover when `covered`.
fn swept(bx: Extent2d, boxes: &[Extent2d], axis: usize, covered: bool) -> Vec<Extent2d> {
    // (along, across) of a box: its range along the sweep and across it
    let span = |e: &Extent2d| {
        if axis == 0 {
            ((e.x_min(), e.x_max()), (e.y_min(), e.y_max()))
        } else {
            ((e.y_min(), e.y_max()), (e.x_min(), e.x_max()))
        }
    };
    let make = |(a0, a1): (f64, f64), (c0, c1): (f64, f64)| {
        if axis == 0 {
            Extent2d::from_bounds(a0, c0, a1, c1)
        } else {
            Extent2d::from_bounds(c0, a0, c1, a1)
        }
    };
    let (along, across) = span(&bx);
    let mut cuts: Vec<f64> = boxes
        .iter()
        .flat_map(|h| {
            let (a, _) = span(h);
            [a.0, a.1]
        })
        .chain([along.0, along.1])
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut done = Vec::new();
    // the stretches open from earlier slabs: (across, where the box began along)
    let mut open: Vec<((f64, f64), f64)> = Vec::new();
    for (&s0, &s1) in cuts.iter().zip(cuts.iter().skip(1)) {
        // the boxes over this slab (every box's sides are cuts, so it covers it whole)
        let mut over: Vec<(f64, f64)> = boxes
            .iter()
            .map(&span)
            .filter(|(a, _)| a.0 < s1 && a.1 > s0)
            .map(|(_, c)| c)
            .collect();
        over.sort_by(|p, q| p.0.total_cmp(&q.0));
        // the covered stretches, overlapping ones joined
        let mut held: Vec<(f64, f64)> = Vec::new();
        for (c0, c1) in over {
            match held.last_mut() {
                Some(last) if c0 <= last.1 => last.1 = last.1.max(c1),
                _ => held.push((c0, c1)),
            }
        }
        let stretches = if covered {
            held
        } else {
            let mut free = Vec::new();
            let mut at = across.0;
            for (c0, c1) in held {
                if c0 > at {
                    free.push((at, c0));
                }
                at = at.max(c1);
            }
            if at < across.1 {
                free.push((at, across.1));
            }
            free
        };
        let next: Vec<((f64, f64), f64)> = stretches
            .into_iter()
            .map(|f| {
                (
                    f,
                    open.iter().find(|(o, _)| *o == f).map_or(s0, |&(_, b)| b),
                )
            })
            .collect();
        for &(o, b) in &open {
            if !next.iter().any(|(f, _)| *f == o) {
                done.extend(make((b, s0), o));
            }
        }
        open = next;
    }
    done.extend(open.into_iter().filter_map(|(o, b)| make((b, along.1), o)));
    done
}

#[cfg(test)]
mod tests {

    /// Row PF2838: a run moved a period across a seam keeps every point it held, its moved
    /// sides rounded outward, and moves along its own axis only.
    #[test]
    fn a_run_moved_a_period_holds_its_points_moved() {
        let p = 31.415_926_535_897_93;
        let b = Extent2d::from_bounds(31.3, 6.5, 31.415_926_535_897_935, 6.9)
            .unwrap_or_else(|| unreachable!());
        let m = period_moved(b, 0, -p).unwrap_or_else(|| unreachable!());
        assert!(
            m.x_min() <= b.x_min() - p && m.x_max() >= b.x_max() - p,
            "{m:?}"
        );
        assert!(m.x_max() < 1e-12 && m.x_min() > -0.2, "{m:?}");
        assert_eq!((m.y_min(), m.y_max()), (b.y_min(), b.y_max()));
        let v = period_moved(b, 1, p).unwrap_or_else(|| unreachable!());
        assert_eq!((v.x_min(), v.x_max()), (b.x_min(), b.x_max()));
        assert!(
            v.y_min() <= b.y_min() + p && v.y_max() >= b.y_max() + p,
            "{v:?}"
        );
    }
    use super::*;

    /// Row PF2913: a hole's copy a period across a seam holds the hole's points moved
    /// exactly. The hole's low side plus the period rounds up by an ulp (checked by the exact
    /// sum's error term), so a copy moved without rounding outward would lose the moved side.
    #[test]
    fn a_holes_copy_a_period_across_the_seam_holds_its_sides_moved_exactly() {
        let p = std::f64::consts::TAU;
        let h = Extent2d::from_bounds(-0.1, 0.2, 0.3, 0.4).unwrap_or_else(|| unreachable!());
        // The exact sum `a + p` is `s + err` (Knuth's two-sum).
        let two_sum = |a: f64, b: f64| {
            let s = a + b;
            let bb = s - a;
            (s, (a - (s - bb)) + (b - bb))
        };
        let (s, err) = two_sum(h.x_min(), p);
        assert!(err < 0.0, "the case must round up: {s} {err}");
        let own = Extent2d::from_bounds(0.0, 0.0, p, 1.0).unwrap_or_else(|| unreachable!());
        let copies = period_copies(h, own, [Some(p), None]);
        let Some(c) = copies.iter().find(|c| c.x_min() > 1.0) else {
            panic!("no copy a period up: {copies:?}");
        };
        // Below the exact moved side: under the rounded sum, or equal to it only where the
        // sum is exact.
        assert!(c.x_min() < s, "{c:?}");
        let (s_hi, err_hi) = two_sum(h.x_max(), p);
        assert!(
            c.x_max() > s_hi || (c.x_max() == s_hi && err_hi <= 0.0),
            "{c:?}"
        );
        assert_eq!((c.y_min(), c.y_max()), (h.y_min(), h.y_max()));
        // The copy a period down lies wholly past `own` and is not kept.
        assert!(copies.iter().all(|c| c.x_max() > 0.0), "{copies:?}");
    }

    /// A passage's arcs, its edges ending at the vertex.
    fn arcs_of(p: &Passage, axes: [Vec3<Ivl>; 2]) -> [(f64, f64); 2] {
        passage_arcs(p, None, Point3::new(0.0, 0.0, 0.0), 1.0, axes).expect("the arcs")
    }

    /// Row PF2795: an edge whose end is a saddle end's miss from the vertex, about as far as
    /// the inner disc reaches, is read from its own end: the arc holds every point of the edge
    /// at least `inner` from the vertex, and is narrow, where the old single offset widened it
    /// by `asin(o / inner)`, past a half turn.
    #[test]
    fn an_edge_from_a_missed_end_is_read_from_that_end() {
        let v = Point3::new(1.0, 2.0, 3.0);
        let o = 1.958e-3;
        let end = Point3::new(1.0 + o, 2.0, 3.0);
        // The edge's directions: along x, turning by at most 0.01 across.
        let d = Vec3::new(Ivl::new(0.99, 1.0), Ivl::new(-0.01, 0.01), Ivl::from(0.0));
        let axes = [iv(Vec3::new(1.0, 0.0, 0.0)), iv(Vec3::new(0.0, 1.0, 0.0))];
        let inner = 1.95e-3;
        let (from, len) = end_arc(&[d], end, v, inner, axes).expect("an arc");
        assert!(len < 0.05, "{len}");
        let tau = core::f64::consts::TAU;
        for k in 0..=200 {
            let t = f64::from(k) * 1e-4;
            for w in [-0.01, 0.0, 0.01] {
                let p = Vec3::new(o + t * 0.995, t * w, 0.0);
                if p.length() < inner {
                    continue;
                }
                let a = fmath::atan2(p.y, p.x);
                assert!((a - from).rem_euclid(tau) <= len, "{a} {from} {len}");
            }
        }
        // An end at the vertex keeps the edge's own cone.
        let (_, at_v) = end_arc(&[d], v, v, inner, axes).expect("an arc");
        assert!(at_v < 0.03, "{at_v}");
    }

    /// Row PF2795: two arcs join where they meet, and do not where they part.
    #[test]
    fn arcs_join_only_where_they_meet() {
        let tau = core::f64::consts::TAU;
        let (f, l) = arc_union((0.1, 0.2), (0.25, 0.2)).expect("they meet");
        assert!(
            (f - 0.1).abs() < 1e-15 && (l - 0.35).abs() < 1e-15,
            "{f} {l}"
        );
        let (f, l) = arc_union((tau - 0.05, 0.1), (0.0, 0.3)).expect("across zero");
        assert!(
            (f - (tau - 0.05)).abs() < 1e-12 && (l - 0.35).abs() < 1e-12,
            "{f} {l}"
        );
        assert!(arc_union((0.1, 0.1), (0.5, 0.1)).is_none());
        assert!(
            arc_union((0.0, 3.0), (2.9, 0.5)).is_none(),
            "a half turn or more"
        );
    }

    /// Row PF2939: the hull of two arcs holds both, met or apart, the shorter way round; a
    /// half turn or more is none.
    #[test]
    fn arcs_hull_the_shorter_way_round() {
        let tau = core::f64::consts::TAU;
        let (f, l) = arc_hull((0.1, 0.1), (0.5, 0.1)).expect("apart, within a half turn");
        assert!(
            (f - 0.1).abs() < 1e-15 && (l - 0.5).abs() < 1e-15,
            "{f} {l}"
        );
        let (f, l) = arc_hull((0.5, 0.1), (0.1, 0.1)).expect("either order");
        assert!(
            (f - 0.1).abs() < 1e-15 && (l - 0.5).abs() < 1e-15,
            "{f} {l}"
        );
        let (f, l) = arc_hull((tau - 0.05, 0.1), (0.2, 0.1)).expect("across zero");
        assert!(
            (f - (tau - 0.05)).abs() < 1e-12 && (l - 0.35).abs() < 1e-12,
            "{f} {l}"
        );
        let (f, l) = arc_hull((0.1, 0.4), (0.2, 0.1)).expect("one inside the other");
        assert!(
            (f - 0.1).abs() < 1e-15 && (l - 0.4).abs() < 1e-15,
            "{f} {l}"
        );
        assert!(
            arc_hull((0.0, 0.1), (3.0, 0.2)).is_none(),
            "a half turn or more"
        );
    }

    /// Row PF2939 (SolidCraft 20176 r1.9#8, a round's end section at the stem foot): an arc of
    /// radius 1.9 standing in a vertical plane, leaving the vertex along the plane z = 0 at
    /// -30 degrees and rising, projects along one line. Its run in a ball of radius 1.05 is
    /// read piece by piece, so its arc in the plane is under a degree wide (0.6) and holds
    /// every point of the run, where one box over the run holds 8 degrees (the case's NURBS
    /// section, read by its control hull, held 115).
    #[test]
    fn a_rising_section_s_arc_is_read_along_its_line() {
        use scx_curve::Circle;
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let (rad, r) = (1.9, 1.051);
        let h = -30.0 * DEG;
        let along = Vec3::new(fmath::cos(h), fmath::sin(h), 0.0);
        let v = Point3::new(-13.7, 14.0, 19.3);
        // The circle's plane holds `along` and z; it starts at `v`, below its centre.
        let normal = Vec3::new(0.0, 0.0, 1.0).cross(along);
        let f = Frame::new(
            v + Vec3::new(0.0, 0.0, rad),
            normal,
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(rad), Sense::Forward).unwrap());
        assert!((c.point(0.0) - v).length() < 1e-12);
        let over = Extent1d::new(0.0, 1.5).unwrap();
        let Some(pieces) = leaving(&c, over, true, v, r) else {
            panic!("the section leaves the ball once")
        };
        let axes = [iv(Vec3::new(1.0, 0.0, 0.0)), iv(Vec3::new(0.0, 1.0, 0.0))];
        let (from, len) = end_arc(&pieces, v, v, 1e-5, axes).expect("an arc");
        assert!(len < DEG, "{} degrees", len / DEG);
        let tau = core::f64::consts::TAU;
        let mut seen = 0;
        for k in 1..=1000 {
            let p = c.point(1.5 * f64::from(k) / 1000.0) - v;
            if p.length() > r {
                break;
            }
            let a = fmath::atan2(p.y, p.x);
            assert!((a - from).rem_euclid(tau) <= len, "{a} {from} {len}");
            seen += 1;
        }
        assert!(seen > 100, "{seen}");
        // The one box over the run, as read before.
        let reach = 2.0 * fmath::asin(r / (2.0 * rad));
        let whole = c.enclose_derivs_over::<1>(Ivl::new(0.0, reach)).d[0];
        let (_, wide) = end_arc(&[whole], v, v, 1e-5, axes).expect("an arc");
        assert!(
            wide > 8.0 * len,
            "{} against {} degrees",
            wide / DEG,
            len / DEG
        );
    }

    /// A straight edge across the axes (row `PF2439`): its box holds a point 0.7 off it,
    /// where the box's distance is nothing; the line's own distance bounds it, rounded down.
    #[test]
    fn a_straight_edge_s_distance_is_its_line_s_not_its_box_s() {
        let line = scx_curve::Line::new(Point3::ORIGIN, Vec3::new(10.0, 10.0, 0.0)).unwrap();
        let curve = Curve::Line(line);
        let p = curve.enclose_over(0.0, 1.0);
        let bx = [p.x, p.y, p.z];
        let v = Point3::new(0.0, 1.0, 0.0);
        assert_eq!(box_lower(v, &bx), 0.0);
        let d = edge_lower(v, &curve, &bx);
        let exact = core::f64::consts::FRAC_1_SQRT_2;
        assert!(d <= exact && d > exact - 1e-12, "{d}");
        let off = Point3::new(12.0, 13.0, 0.0);
        assert!(edge_lower(off, &curve, &bx) >= box_lower(off, &bx));
    }

    /// A long curved edge whose whole box holds the vertex (row PF2523, 26766's fillet edge
    /// boxing the round's corner): a quarter circle of radius 10 about the origin, whose box
    /// `[0, 10]^2` holds `(5, 5)`, `10 - 5 sqrt 2` from it. The box reads nothing; its halves
    /// read the distance to within a factor of two, never past the true distance.
    #[test]
    fn a_curved_edge_s_halves_bound_its_distance_where_its_box_holds_the_vertex() {
        let frame = scx_num::frame::Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X)
            .unwrap_or_else(|| unreachable!());
        let curve = Curve::Circle(
            scx_curve::Circle::new(
                frame,
                scx_num::units::Length::from_mm(10.0),
                scx_num::frame::Sense::Forward,
            )
            .unwrap_or_else(|_| unreachable!()),
        );
        let quarter = core::f64::consts::FRAC_PI_2;
        let p = curve.enclose_over(0.0, quarter);
        let v = Point3::new(5.0, 5.0, 0.0);
        assert_eq!(box_lower(v, &[p.x, p.y, p.z]), 0.0);
        let exact = 10.0 - 5.0 * core::f64::consts::SQRT_2;
        let near = split_lower(v, &curve, 0.0, quarter, 2.0, CAP_DEPTH);
        assert!(near >= 0.5 * exact && near <= exact, "{near}");
        let full = split_lower(v, &curve, 0.0, quarter, f64::INFINITY, CAP_DEPTH);
        assert!(full >= 0.5 * exact && full <= exact, "{full}");
        // Nothing wanted: the box alone.
        assert_eq!(split_lower(v, &curve, 0.0, quarter, 0.0, CAP_DEPTH), 0.0);
    }

    /// An edge truly nearer than `want` never proves it (row PF2523's cost: one rig cap read
    /// 326k boxes). The halving stops on each half once its box is within a factor of two of
    /// the curve's distance, so it ends after a few boxes a level even with no depth limit
    /// worth the name (`2^64` halves were it to halve every level), and the bound is still
    /// within a factor of two of the truth: the quarter circle passes 1 from `(7.78, 7.78)`.
    #[test]
    fn halving_an_edge_within_want_stops_within_a_factor_of_two() {
        let frame = scx_num::frame::Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X)
            .unwrap_or_else(|| unreachable!());
        let curve = Curve::Circle(
            scx_curve::Circle::new(
                frame,
                scx_num::units::Length::from_mm(10.0),
                scx_num::frame::Sense::Forward,
            )
            .unwrap_or_else(|_| unreachable!()),
        );
        let quarter = core::f64::consts::FRAC_PI_2;
        let s = 9.0 * core::f64::consts::FRAC_1_SQRT_2;
        let v = Point3::new(s, s, 0.0);
        let d = split_lower(v, &curve, 0.0, quarter, f64::INFINITY, 64);
        assert!((0.5..=1.0).contains(&d), "{d}");
    }

    const DEG: f64 = core::f64::consts::PI / 180.0;

    /// A ball's pole has no first-order ellipse; the ball turned about it holds the same
    /// points (radius and centre kept), has the pole at its foot `(1/2, 1/2)` on its
    /// equator, and an ellipse there.
    #[test]
    fn a_sphere_turned_about_its_pole_has_the_pole_on_its_equator_and_a_ball_there() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let f = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let s = Surface::Sphere(
            scx_surface::Sphere::new(f, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        let pole = Point3::new(1.0, -2.0, 5.0);
        assert!((s.point(Point2::new(0.25, 1.0)) - pole).length() < 1e-12);
        assert!(general::ball_box(&s, Point2::new(0.25, 1.0), 0.1).is_none());
        let Some((turned, at)) = regular_chart(&s, pole) else {
            panic!("a sphere has a chart about any point off its centre")
        };
        assert_eq!(at, Point2::new(0.5, 0.5));
        assert!(
            (turned.point(at) - pole).length() < 1e-12,
            "{:?}",
            turned.point(at)
        );
        let Surface::Sphere(t) = &turned else {
            panic!("still a sphere")
        };
        assert_eq!(t.radius(), Length::from_mm(2.0));
        assert_eq!(t.sense(), Sense::Forward);
        for uv in [(0.1, 0.3), (0.7, 0.9), (0.45, 0.55)] {
            let p = turned.point(Point2::new(uv.0, uv.1));
            assert!(((p - f.origin()).length() - 2.0).abs() < 1e-12, "{p:?}");
        }
        let Some(b) = general::ball_box(&turned, at, 0.1) else {
            panic!("the equator has a first-order ellipse")
        };
        assert!(b.contains_point(at, 0.0), "{b:?}");
        assert!(regular_chart(&Surface::Plane(scx_surface::Plane::new(f)), pole).is_none());
    }

    /// A box's directions are the arc between its outermost corners; a box over the origin
    /// has none.
    /// The slope the natural extension encloses over the ball's first-order ellipse box
    /// ([`general::ball_box`]), before [`chart_box`] cuts it to the ball's part (row
    /// `PF2380`): the box the band ball read when the centred form was chosen.
    fn natural_slope(s: &Surface, foot: Point2, reach: f64, [e1, e2, n]: [Vec3; 3]) -> f64 {
        let j = s
            .jet1_over(general::ball_box(s, foot, reach).unwrap())
            .unwrap();
        let nn = j.su.cross(j.sv);
        let along = nn.dot(iv(n));
        let (gx, gy) = (nn.dot(iv(e1)) / along, nn.dot(iv(e2)) / along);
        (gx.mag() * gx.mag() + gy.mag() * gy.mag() + 1.0).sqrt()
    }

    /// About a torus's outer equator (the crown rim's round, minor 0.5 on major 9.5), the
    /// height over the tangent plane has no gradient at the foot and curvature 2 across (row
    /// `PF2343`). Over the least ball the band takes (the rim angle's radius, 0.0121 at the
    /// crown rim turn) the centred form proves the slope under 1.001, within the 1.00093 the
    /// mitre's accuracy leaves, where the natural extension over the same box holds 1.0029;
    /// over the corner's whole ball (0.049) the natural extension holds over 1.05. Past a few
    /// hundredths the centred form is the looser (its box's Hessian grows with the box), so
    /// the band reads it only on the least ball.
    #[test]
    fn a_centred_slope_about_a_tangent_foot_is_far_tighter_than_the_box_s() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let s = Surface::Torus(
            scx_surface::Torus::new(
                Frame::WORLD,
                Length::from_mm(9.5),
                Length::from_mm(0.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let foot = Point2::new(0.0, 0.0);
        assert!((s.point(foot) - Point3::new(10.0, 0.0, 0.0)).length() < 1e-12);
        let n = s.normal(foot, [Approach::Above; 2]).unwrap().as_vec();
        let e1 = Vec3::new(0.0, 0.0, 1.0);
        let frame = [e1, n.cross(e1), n];
        let least = 0.0121;
        let centred = centred_slope(&s, None, foot, least, frame).unwrap();
        let natural = natural_slope(&s, foot, least, frame);
        assert!(centred < 1.001, "centred {centred}");
        // At least the true slope there: the tube turns by `2 reach` radians at most.
        assert!(
            centred >= (1.0_f64 + 0.0121 * 0.0121 * 4.0 * 0.9).sqrt(),
            "{centred}"
        );
        assert!(natural > 1.002, "natural {natural}");
        let whole = natural_slope(&s, foot, 0.049, frame);
        assert!(whole > 1.05, "natural over the whole ball {whole}");
        // Row `PF2380`: over the box cut to the ball's part the natural extension is tighter
        // than over the ellipse's (1.0007 here).
        let j = s
            .jet1_over(chart_box(&s, None, foot, least).unwrap())
            .unwrap();
        let nn = j.su.cross(j.sv);
        let along = nn.dot(iv(n));
        let (gx, gy) = (nn.dot(iv(e1)) / along, nn.dot(iv(frame[1])) / along);
        let cut = (gx.mag() * gx.mag() + gy.mag() * gy.mag() + 1.0).sqrt();
        assert!(cut < natural, "cut {cut} natural {natural}");
    }

    /// Row `PF2380`: the chart box is cut to the parameters whose image may come within the
    /// reach. On a plane read at unit speed, a box twenty wide about a ball of radius 1 is
    /// cut to the disc's square, give or take one cell of the last halving (`20 / 16`), and
    /// it holds every sampled parameter whose point lies in the ball, here and on a sphere
    /// read away from its poles.
    #[test]
    fn a_chart_box_is_cut_to_the_parameters_that_can_reach_the_ball() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        let bx = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
        let c = plane.point(Point2::new(0.0, 0.0));
        let Some(cut) = near_part(&plane, bx, c, 1.0) else {
            panic!("the ball's centre is on the plane")
        };
        let cell = 20.0 / 16.0;
        for (lo, hi) in [(cut.x_min(), cut.x_max()), (cut.y_min(), cut.y_max())] {
            assert!(lo <= -1.0 && lo >= -1.0 - cell, "{cut:?}");
            assert!(hi >= 1.0 && hi <= 1.0 + cell, "{cut:?}");
        }
        assert!(near_part(&plane, bx, Point3::new(0.0, 0.0, 2.0), 1.0).is_none());
        let sphere = Surface::Sphere(
            scx_surface::Sphere::new(f, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        let bx = Extent2d::from_bounds(0.0, 0.3, 0.5, 0.7).unwrap();
        let at = sphere.point(Point2::new(0.1, 0.5));
        let Some(cut) = near_part(&sphere, bx, at, 0.5) else {
            panic!("the ball's centre is on the sphere")
        };
        assert!(
            cut.x_length() < bx.x_length() && cut.y_length() < bx.y_length(),
            "{cut:?}"
        );
        for i in 0..=40 {
            for j in 0..=40 {
                let p = Point2::new(
                    bx.x_min() + bx.x_length() * f64::from(i) / 40.0,
                    bx.y_min() + bx.y_length() * f64::from(j) / 40.0,
                );
                if (sphere.point(p) - at).length() <= 0.5 {
                    assert!(p.x >= cut.x_min() && p.x <= cut.x_max(), "{p:?} {cut:?}");
                    assert!(p.y >= cut.y_min() && p.y <= cut.y_max(), "{p:?} {cut:?}");
                }
            }
        }
    }

    /// An arc that ends a short turn from where it starts leaves its start along its
    /// tangent and stays past the ball (row `PF2343`: the crown rim's top circle at the turn
    /// of `crown_rim_turn`'s 40 degree gap, as the blend leaves it): its long doubled pieces'
    /// boxes reach back over the start, and are halved until they lie past it. An arc whose
    /// end comes back within the ball has no run there.
    #[test]
    fn an_arc_ending_short_of_a_turn_leaves_its_start_along_its_tangent() {
        use scx_curve::Circle;
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let h = 20.0 * DEG;
        let f = Frame::new(
            Point3::new(0.0, 0.0, 9.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(h), fmath::sin(h), 0.0),
        )
        .unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap());
        let (t0, r) = (0.009_165_103_672_965_842, 0.049_428_304_547_603_22);
        let v = c.point(t0);
        let over = Extent1d::new(t0, 5.585_053_606_381_854).unwrap();
        let Some(pieces) = leaving(&c, over, true, v, r) else {
            panic!("the arc leaves its start once")
        };
        // The run's directions hold the tangent at the start and stay within a turn of it.
        let t = c.enclose_derivs_over::<1>(Ivl::new(t0, t0)).d[0];
        assert!(
            pieces.iter().any(|d| [(d.x, t.x), (d.y, t.y), (d.z, t.z)]
                .iter()
                .all(|(x, y)| x.lo <= y.hi && y.lo <= x.hi)),
            "{pieces:?} {t:?}"
        );
        for d in &pieces {
            assert!([d.x, d.y, d.z].iter().all(|x| x.hi - x.lo < 1.0), "{d:?}");
        }
        let back = Extent1d::new(t0, t0 + core::f64::consts::TAU - 0.001).unwrap();
        assert!(leaving(&c, back, true, v, r).is_none());
    }

    #[test]
    fn a_box_off_the_origin_subtends_the_arc_of_its_corners() {
        let Some((from, len)) = cone(Ivl::new(1.0, 2.0), Ivl::new(-1.0, 1.0)) else {
            panic!("the box keeps off the origin")
        };
        // From atan2(-1, 1) to atan2(1, 1): a quarter turn about the x axis.
        assert!((from + 45.0 * DEG).abs() < 1e-8, "{from}");
        assert!((len - 90.0 * DEG).abs() < 1e-8, "{len}");
        assert!(cone(Ivl::new(-1.0, 1.0), Ivl::new(-1.0, 1.0)).is_none());
    }

    /// The face lies on the left of its loop: a corner leaving along +x and arriving from +y
    /// spans the first quadrant counter-clockwise, the other three quarters clockwise.
    #[test]
    fn a_corners_sector_is_swept_from_its_out_edge_to_its_in_edge() {
        let x = iv(Vec3::new(1.0, 0.0, 0.0));
        let y = iv(Vec3::new(0.0, 1.0, 0.0));
        let p = Passage {
            foot: Point2::new(0.0, 0.0),
            edges: [(vec![x], 0.0), (vec![y], 0.0)],
            ids: [EdgeId::from_raw(0), EdgeId::from_raw(1)],
            ends: [Point3::new(0.0, 0.0, 0.0); 2],
        };
        let Some(ccw) = sector(arcs_of(&p, [x, y]), true) else {
            panic!("the cones are apart")
        };
        let Some(cw) = sector(arcs_of(&p, [x, y]), false) else {
            panic!("the cones are apart")
        };
        let has = |d: &Dirs, deg: f64| d.0.get(Dirs::bin(deg * DEG)).copied() == Some(true);
        assert!(has(&ccw, 45.0) && !has(&ccw, 135.0) && !has(&ccw, 270.0));
        assert!(!has(&cw, 45.0) && has(&cw, 135.0) && has(&cw, 270.0));
    }

    /// Directions meet only where all three sets share a bin, and widening reaches the
    /// neighbouring bins both ways, across a whole turn.
    #[test]
    fn widened_sets_meet_only_where_all_three_share_a_bin() {
        let mut a = Dirs::none();
        a.arc(-DEG, 2.0 * DEG);
        let mut b = Dirs::none();
        b.arc(10.0 * DEG, 5.0 * DEG);
        assert!(!a.meets(&b, &b));
        let wide = a.widened(10.0 * DEG);
        assert!(wide.meets(&b, &b));
        assert_eq!(wide.0.get(Dirs::bin(-10.5 * DEG)).copied(), Some(true));
        assert!(Dirs::none().is_empty() && !a.is_empty());
    }

    /// Row `PF2923` (review chart-review-2): a box cut to a face's uv box at `V` (2903's
    /// corner patches, a foot on the box's corner) maps onto a quarter about `V`, which does
    /// not hold the square about `V` the ball needs: [`covers`] refuses it, and a box about
    /// `V` holding the square is proved to cover it. A graph read over the cut box alone is
    /// not kept; the face's own parameters are read instead ([`graph_over`]).
    #[test]
    fn a_box_cut_at_the_vertex_does_not_cover_the_square_about_it() {
        use scx_num::frame::Frame;
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        let frame = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let v = Point3::new(0.0, 0.0, 0.0);
        let Some(cell) = Extent2d::from_bounds(0.0, 0.0, 0.5, 0.5) else {
            panic!("a cell")
        };
        let Some(k) = plane_hull(&plane, &[(cell, plane.box_over(cell))], v, frame, 0.1, None)
        else {
            panic!("the plane is enclosed")
        };
        let Some(cut) = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0) else {
            panic!("a box")
        };
        let Some(about) = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0) else {
            panic!("a box")
        };
        assert!(!covers(&plane, &corners_of(cut), &k, v, frame));
        assert!(covers(&plane, &corners_of(about), &k, v, frame));
        let full = [frame[0], frame[1], Vec3::new(0.0, 0.0, 1.0)];
        let foot = Point2::new(0.0, 0.0);
        let refused = |u: &[Point2]| covers(&plane, u, &k, v, frame);
        let boxed = std::cell::OnceCell::new();
        assert!(graph_over(&plane, cut, foot, full, &boxed, refused, || None).is_none());
        assert!(
            boxed.get().is_none(),
            "a box that does not cover K is not read"
        );
        let boxed = std::cell::OnceCell::new();
        assert!(graph_over(&plane, about, foot, full, &boxed, refused, || None).is_some());
    }

    /// Row `PF2923` (1207's V15): where `K` reaches well past `P` of the face's cells, the
    /// growth [`domain_growth`] chooses up front moves the cells' hull's boundary off `K`
    /// (here the distance 1 from the cell's corner at `V` to `K`'s side, at unit stretch,
    /// in cells of 0.01), where the least growth leaves it on `K`.
    #[test]
    fn a_domain_grown_by_its_chosen_growth_leaves_k() {
        use scx_num::frame::Frame;
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        let frame = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let v = Point3::new(0.0, 0.0, 0.0);
        let (Some(cell), Some(about), Some(bx)) = (
            Extent2d::from_bounds(0.0, 0.0, 0.5, 0.5),
            Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0),
            Extent2d::from_bounds(0.0, 0.0, 1.28, 1.28),
        ) else {
            panic!("boxes")
        };
        let k = corners_of(about).to_vec();
        let u0 = corners_of(cell).to_vec();
        let step = 1.28 / f64::from(1_u32 << NEAR_CELL_HALVINGS);
        let growth = domain_growth(&plane, &u0, &k, (step, step), v, frame);
        assert!(
            growth.is_some_and(|g| (g - 102.0).abs() < 1e-6),
            "{growth:?}"
        );
        let covers_k = |u: &[Point2]| covers(&plane, u, &k, v, frame);
        let cells = [(cell, plane.box_over(cell))];
        let foot = Point2::new(0.0, 0.0);
        assert!(graph_domain(bx, &cells, foot, |_, _| Some(LEAST_GROWTH), covers_k).is_none());
        let chosen = |u: &[Point2], c| domain_growth(&plane, u, &k, c, v, frame);
        assert!(graph_domain(bx, &cells, foot, chosen, covers_k).is_some());
    }

    /// Rows `PF3031`, `PF3033`: on cells 20 times shorter in `v` than in `u`, the growth is
    /// counted in the longer side (the same 102 cells as on square cells of that side), not
    /// in the shorter one, where it would ask past [`MOST_GROWTH`] (2002 cells) and leave the
    /// ball open; the domain grown by it leaves `K`, and grows `v` by the same uv distance.
    #[test]
    fn a_domain_growth_on_long_cells_is_counted_in_the_longer_side() {
        use scx_num::frame::Frame;
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        let frame = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let v = Point3::new(0.0, 0.0, 0.0);
        let (Some(cell), Some(about), Some(bx)) = (
            Extent2d::from_bounds(0.0, 0.0, 0.5, 0.5),
            Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0),
            Extent2d::from_bounds(0.0, 0.0, 1.28, 0.064),
        ) else {
            panic!("boxes")
        };
        let k = corners_of(about).to_vec();
        let u0 = corners_of(cell).to_vec();
        let step = 1.28 / f64::from(1_u32 << NEAR_CELL_HALVINGS);
        let growth = domain_growth(&plane, &u0, &k, (step, step / 20.0), v, frame);
        assert!(
            growth.is_some_and(|g| (g - 102.0).abs() < 1e-6),
            "{growth:?}"
        );
        let covers_k = |u: &[Point2]| covers(&plane, u, &k, v, frame);
        let cells = [(cell, plane.box_over(cell))];
        let foot = Point2::new(0.0, 0.0);
        let chosen = |u: &[Point2], c| domain_growth(&plane, u, &k, c, v, frame);
        assert!(graph_domain(bx, &cells, foot, chosen, covers_k).is_some());
    }

    /// Row `PF2944` (review chart-review-5 N1): a growth past [`MOST_GROWTH`] cells is not
    /// given, so the domain path leaves the ball open rather than read a `U` that wide. The
    /// same `K` and cell as above, read in cells 20 times finer, asks for 2002 cells.
    #[test]
    fn a_domain_growth_past_its_cap_is_not_given() {
        use scx_num::frame::Frame;
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        let frame = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let v = Point3::new(0.0, 0.0, 0.0);
        let (Some(cell), Some(about), Some(bx)) = (
            Extent2d::from_bounds(0.0, 0.0, 0.5, 0.5),
            Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0),
            Extent2d::from_bounds(0.0, 0.0, 0.064, 0.064),
        ) else {
            panic!("boxes")
        };
        let k = corners_of(about).to_vec();
        let u0 = corners_of(cell).to_vec();
        let step = 0.064 / f64::from(1_u32 << NEAR_CELL_HALVINGS);
        assert!(domain_growth(&plane, &u0, &k, (2.0 * step, 2.0 * step), v, frame).is_some());
        assert!(domain_growth(&plane, &u0, &k, (step, step), v, frame).is_none());
        let covers_k = |u: &[Point2]| covers(&plane, u, &k, v, frame);
        let cells = [(cell, plane.box_over(cell))];
        let foot = Point2::new(0.0, 0.0);
        let chosen = |u: &[Point2], c| domain_growth(&plane, u, &k, c, v, frame);
        assert!(graph_domain(bx, &cells, foot, chosen, covers_k).is_none());
    }

    /// Row `PF2923`: the hull of [`plane_points`] of a cell of a cylinder read along a
    /// skewed frame holds the cell's image (sampled here on a grid), on a wide cell and a small
    /// one, and on the small one is no wider than the plane box of the cell's box of space
    /// ([`plane_of`]).
    #[test]
    fn a_cell_s_plane_points_hold_its_image() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let cyl = Surface::Cylinder(
            scx_surface::Cylinder::new(f, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        let (c, sn) = (fmath::cos(0.5), fmath::sin(0.5));
        let frame = [Vec3::new(c, sn, 0.0), Vec3::new(-sn * 0.6, c * 0.6, 0.8)];
        let v = Point3::new(1.0, 1.0, 0.5);
        for (u0, v0, du, dv) in [(0.2, 0.1, 0.7, 1.2), (0.4, 0.3, 0.02, 0.03)] {
            let Some(cell) = Extent2d::from_bounds(u0, v0, u0 + du, v0 + dv) else {
                panic!("a cell")
            };
            let Some(points) = plane_points(&cyl, cell, v, frame, |q| plane_at(&cyl, q, v, frame))
            else {
                panic!("a cylinder's cell is enclosed")
            };
            let hull = convex_hull(points.into_iter());
            let Some(boxed) = plane_of(&cyl, cell, v, frame) else {
                panic!("a cylinder's cell is enclosed")
            };
            let Some(tight) = span(&hull) else {
                panic!("a hull")
            };
            assert!(
                du > 0.1 || tight.x_max() - tight.x_min() <= boxed.x_max() - boxed.x_min(),
                "{tight:?} {boxed:?}"
            );
            for i in 0..=8 {
                for j in 0..=8 {
                    let (a, b) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                    let uv = Point2::new(u0 + du * a, v0 + dv * b);
                    let d = cyl.point(uv) - v;
                    let q = Point2::new(d.dot(frame[0]), d.dot(frame[1]));
                    let Some(at) = Extent2d::from_bounds(q.x, q.y, q.x, q.y) else {
                        panic!("a point")
                    };
                    assert!(meets(&hull, at), "{uv:?}");
                }
            }
        }
    }

    /// Review chart-review-1 F1 (row `PF2850`): a sphere's lune charted afresh about its pole
    /// ([`regular_chart`]) has other parameters than the face's own, where the face's
    /// boundary says nothing: its cells are read with no region ([`own_region`]), and those
    /// kept about the turned foot hold it. Read against the lune's own boundary, the cells
    /// holding the foot are proved outside the face and dropped.
    #[test]
    fn a_sphere_charted_afresh_reads_its_cells_without_the_face_s_boundary() {
        use scx_brep::Document;
        use scx_testkit::bodies::{Kind, generate};
        let draft = generate(Kind::Sphere, 0, 3).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a sphere is made")
        };
        let Some(pole) = body.vertices().next().map(scx_brep::Vertex::id) else {
            panic!("a sphere's lunes meet at its poles")
        };
        let Some(lune) = body
            .faces()
            .find(|f| f.uses().any(|u| u.edge().ends().contains(&pole)))
        else {
            panic!("a lune ends at the pole")
        };
        let s = lune.surface();
        let Some(at) = at_vertex(&body, [lune, lune], [s, s], pole, false, false) else {
            panic!("a sphere is read about its pole")
        };
        let [Some(turned), _] = &at.charts else {
            panic!("a sphere is charted afresh about its pole")
        };
        assert!(own_region(lune, Some(turned)).is_none());
        assert!(own_region(lune, None).is_some());
        let foot = at.feet[0];
        let reach = 0.2;
        let Some(bx) = chart_box(turned, None, foot, reach) else {
            panic!("the equator has a box")
        };
        let holds = |cells: &[Extent2d]| cells.iter().any(|c| c.contains_point(foot, 0.0));
        let c = turned.point(foot);
        let read = |region| -> Vec<Extent2d> {
            near_cells(turned, region, bx, c, reach, NEAR_CELL_HALVINGS)
                .into_iter()
                .map(|(c, _)| c)
                .collect()
        };
        assert!(holds(&read(own_region(lune, Some(turned)))));
        assert!(!holds(&read(Some(lune))));
    }

    /// A block with its faces split in two each way, and a face's middle vertex with the four
    /// coplanar quads round it.
    fn middle_quads() -> (Brep, VertexId) {
        use scx_brep::Document;
        use scx_testkit::bodies::{Kind, generate};
        let draft = generate(Kind::Block, 0, 2).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a block is made")
        };
        let normal = |f: Face<'_>| match f.surface() {
            Surface::Plane(p) => Some(p.normal(Point2::new(0.0, 0.0)).as_vec()),
            _ => None,
        };
        // A face's middle vertex: four faces use it, all of one plane's normal.
        let found = body.vertices().find_map(|v| {
            let at: Vec<Face<'_>> = body
                .faces()
                .filter(|f| f.uses().any(|u| u.edge().ends().contains(&v.id())))
                .collect();
            let n0 = at.first().and_then(|&f| normal(f))?;
            let flat = at.len() == 4
                && at
                    .iter()
                    .all(|&f| normal(f).is_some_and(|n| n.dot(n0) > 1.0 - 1e-12));
            flat.then_some(v.id())
        });
        let Some(middle) = found else {
            panic!("a split face has a middle vertex")
        };
        (body, middle)
    }

    /// The four quads of a block's split face meet at its middle vertex: two that touch
    /// only there lie in opposite quarters, so the geometry proves a ball there (the
    /// apex case, faces meeting at a vertex alone); two that share an edge from it are
    /// coplanar, tangent all along it, so the cone holds every direction, but they lie on
    /// opposite sides of the edge and it decides its band (12-06): a ball too, its bound the
    /// exact edge's (the vertex's gap, zero here, and the inner disc's).
    #[test]
    fn quads_meeting_only_at_a_vertex_or_sharing_an_edge_get_a_ball() {
        use std::collections::BTreeSet;
        let (body, middle) = middle_quads();
        let quads: Vec<Face<'_>> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.edge().ends().contains(&middle)))
            .collect();
        let edges = |f: Face<'_>| -> BTreeSet<EdgeId> { f.uses().map(|u| u.edge().id()).collect() };
        let ask = |a: Face<'_>, b: Face<'_>| {
            let (Some(ba), Some(bb)) = (crate::cross::bounds(a), crate::cross::bounds(b)) else {
                panic!("both quads have edges")
            };
            local(
                &body,
                [a, b],
                [a.surface(), b.surface()],
                [&ba, &bb],
                middle,
                0.0,
                1e-5,
                1e-4,
                0.0,
                &[],
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        let Some(&q0) = quads.first() else {
            panic!("four quads")
        };
        let mut balls = 0;
        let mut by_edge = 0;
        for &q in quads.iter().skip(1) {
            let shares_edge = !edges(q0).is_disjoint(&edges(q));
            match ask(q0, q) {
                Local::Ball { inner, .. } => {
                    assert!(inner <= 1e-5, "{inner:e}");
                    if shares_edge {
                        by_edge += 1;
                    } else {
                        balls += 1;
                    }
                }
                Local::Tangent { .. } => panic!("quad {:?} not separated", q.id()),
                Local::Open => panic!("nothing proved for quad {:?}", q.id()),
            }
        }
        assert_eq!((balls, by_edge), (1, 2));
    }

    /// Row `PF1653`: a ball asked to reach a dropped tube end run (`least`) is at least that
    /// wide where nothing nearer cuts it, and still proved: what it proves holds at any
    /// radius, so `least` only sizes it.
    #[test]
    fn a_ball_reaches_at_least_a_dropped_end_run() {
        use std::collections::BTreeSet;
        let (body, middle) = middle_quads();
        let quads: Vec<Face<'_>> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.edge().ends().contains(&middle)))
            .collect();
        let edges = |f: Face<'_>| -> BTreeSet<EdgeId> { f.uses().map(|u| u.edge().id()).collect() };
        let Some(&q0) = quads.first() else {
            panic!("four quads")
        };
        let Some(&q) = quads
            .iter()
            .skip(1)
            .find(|q| !edges(q0).is_disjoint(&edges(**q)))
        else {
            panic!("a quad shares an edge with the first")
        };
        let (Some(ba), Some(bb)) = (crate::cross::bounds(q0), crate::cross::bounds(q)) else {
            panic!("both quads have edges")
        };
        let ask = |least: f64| {
            let l = local(
                &body,
                [q0, q],
                [q0.surface(), q.surface()],
                [&ba, &bb],
                middle,
                0.0,
                1e-5,
                1e-4,
                least,
                &[],
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let Local::Ball { r, inner, .. } = l else {
                panic!("no ball at least {least:e}: {l:?}")
            };
            assert!(inner <= 1e-5, "{inner:e}");
            r
        };
        let r0 = ask(0.0);
        let r1 = ask(1.2 * r0);
        assert!((r1 - 1.2 * r0).abs() <= 1e-12 * r1, "{r0:e} -> {r1:e}");
    }

    /// A corner hole reaches as far as its image's own enclosure keeps it inside the ball
    /// (row PF1502, 1207 bar-top r0-5: a hole sized by the speeds' sum, at most `r / 4` a
    /// side, left its sides in the faces' near-tangent zone). On a flat quad of unit speeds
    /// the doubling from `r / 4` takes each side to `r / 2`, whose far corner lies
    /// `r / sqrt 2` from the vertex: past the old `r / (2 sqrt 2)` and still in the ball.
    #[test]
    fn a_corner_hole_reaches_as_far_as_its_image_stays_in_the_ball() {
        let (body, middle) = middle_quads();
        let quads: Vec<Face<'_>> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.edge().ends().contains(&middle)))
            .collect();
        let edges = |f: Face<'_>| -> Vec<EdgeId> { f.uses().map(|u| u.edge().id()).collect() };
        let (Some(&q0), Some(&q)) = (
            quads.first(),
            quads.iter().skip(1).find(|&&q| {
                quads
                    .first()
                    .is_some_and(|&q0| edges(q0).iter().all(|e| !edges(q).contains(e)))
            }),
        ) else {
            panic!("a quad and the one across the vertex")
        };
        let (Some(ba), Some(bb)) = (crate::cross::bounds(q0), crate::cross::bounds(q)) else {
            panic!("both quads have edges")
        };
        let Local::Ball { at, r, .. } = local(
            &body,
            [q0, q],
            [q0.surface(), q.surface()],
            [&ba, &bb],
            middle,
            0.0,
            1e-5,
            0.0,
            0.0,
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the quads across the vertex get a ball")
        };
        let Some(uv) = q0.uv_box() else {
            panic!("a quad has a box")
        };
        let Some(h) = hole(
            q0,
            q0.surface(),
            uv,
            middle,
            at,
            r,
            &[],
            &mut KeptSpeeds::default(),
        ) else {
            panic!("the quad passes the vertex plainly")
        };
        let Some(img) = q0.surface().box_over(h) else {
            panic!("a plane's box is enclosed")
        };
        let far = img.max_distance_to_point(at);
        assert!(
            far <= r,
            "the hole's image reaches {far:e} past the ball's {r:e}"
        );
        assert!(
            far > 0.6 * r,
            "the hole's image reaches only {far:e} of the ball's {r:e}"
        );
    }

    /// A hole grows over the ball's cells beside it as one box (row PF2331, ruled 12-09 route
    /// (a)). On the flat quad of unit speeds the hole about the foot stops where its image's
    /// box first leaves the ball; the point `(0.6 r, 0.3 r)` from the foot into the quad,
    /// `0.67 r` from the vertex, lies past it. The hole grown over the proved cells
    /// ([`spent`], [`grown`]) holds the hole and that point, is one box, lies in the ball (its
    /// image's certified box, and the face's points on a grid over it), and is cut to the
    /// face's box; no cell holds a point `1.01 r` from the foot.
    #[test]
    fn a_hole_grows_over_the_ball_s_proved_cells_as_one_box() {
        let (body, middle) = middle_quads();
        let Some(q0) = body
            .faces()
            .find(|f| f.uses().any(|u| u.edge().ends().contains(&middle)))
        else {
            panic!("a quad at the vertex")
        };
        let others: Vec<Face<'_>> = body
            .faces()
            .filter(|f| f.id() != q0.id() && f.uses().any(|u| u.edge().ends().contains(&middle)))
            .collect();
        let edges = |f: Face<'_>| -> Vec<EdgeId> { f.uses().map(|u| u.edge().id()).collect() };
        let Some(&q) = others
            .iter()
            .find(|&&q| edges(q0).iter().all(|e| !edges(q).contains(e)))
        else {
            panic!("the quad across the vertex")
        };
        let (Some(ba), Some(bb)) = (crate::cross::bounds(q0), crate::cross::bounds(q)) else {
            panic!("both quads have edges")
        };
        let Local::Ball { at, r, .. } = local(
            &body,
            [q0, q],
            [q0.surface(), q.surface()],
            [&ba, &bb],
            middle,
            0.0,
            1e-5,
            0.0,
            0.0,
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the quads across the vertex get a ball")
        };
        let (Some(uv), Some(f)) = (q0.uv_box(), foot(q0, middle)) else {
            panic!("a quad has a box and the vertex a foot")
        };
        let into = |x: f64, lo: f64, hi: f64| {
            if (x - lo).abs() < (x - hi).abs() {
                1.0
            } else {
                -1.0
            }
        };
        let (du, dv) = (
            into(f.x, uv.x_min(), uv.x_max()),
            into(f.y, uv.y_min(), uv.y_max()),
        );
        let s = q0.surface();
        let Some(h) = hole(q0, s, uv, middle, at, r, &[], &mut KeptSpeeds::default()) else {
            panic!("the quad has a hole")
        };
        let cells = spent(q0, s, uv, middle, at, r, h);
        for c in &cells {
            assert!(within(s, *c, at, r), "{c:?} leaves the ball");
        }
        let holds = |b: &Extent2d, p: Point2| {
            b.x_min() <= p.x && p.x <= b.x_max() && b.y_min() <= p.y && p.y <= b.y_max()
        };
        let out = Point2::new(f.x + du * 1.01 * r, f.y);
        assert!(
            !cells.iter().any(|c| holds(c, out)),
            "{out:?} is past the ball"
        );
        let g = grown(h, &cells, uv);
        let past = Point2::new(f.x + du * 0.6 * r, f.y + dv * 0.3 * r);
        assert!(!holds(&h, past), "{h:?} holds {past:?}");
        assert!(holds(&g, past), "{g:?} loses {past:?}");
        assert_eq!(g.union(h), g, "the grown hole holds the hole");
        assert_eq!(
            g.intersect(uv),
            Some(g),
            "the grown hole lies in the face's box"
        );
        assert!(within(s, g, at, r), "{g:?} leaves the ball");
        for i in 0..=8 {
            for j in 0..=8 {
                let p = Point2::new(
                    g.x_min() + (g.x_max() - g.x_min()) * f64::from(i) / 8.0,
                    g.y_min() + (g.y_max() - g.y_min()) * f64::from(j) / 8.0,
                );
                assert!((s.point(p) - at).length() <= r, "{p:?} leaves the ball");
            }
        }
        // asked less the grown hole, the face keeps at most four boxes and still the part past
        // the ball
        let asks = less(uv, g);
        assert!(asks.len() <= 4, "{asks:?}");
        let beyond = Point2::new(f.x + du * 1.5 * r, f.y + dv * 0.3 * r);
        assert!(
            asks.iter().any(|a| holds(a, beyond)),
            "{asks:?} lose {beyond:?}"
        );
    }

    /// [`grown`] on boxes alone: the hole `[0, 1]^2` and the cells `[1, 2] x [0, 1]`,
    /// `[0, 1] x [1, 1.5]` and `[1, 1.5] x [1, 1.5]`. Growing `u` first takes `[0, 2] x [0, 1]`
    /// (area 2), growing `v` first `[0, 1.5]^2` (area 2.25); the larger is kept. A box no cell
    /// touches stays the hole, and the growth stops at the face's box.
    #[test]
    fn a_grown_hole_is_the_largest_box_its_cells_cover() {
        let b = |x0: f64, y0: f64, x1: f64, y1: f64| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| panic!("a box"))
        };
        let hole = b(0.0, 0.0, 1.0, 1.0);
        let cells = [
            b(1.0, 0.0, 2.0, 1.0),
            b(0.0, 1.0, 1.0, 1.5),
            b(1.0, 1.0, 1.5, 1.5),
        ];
        let uv = b(-1.0, -1.0, 3.0, 3.0);
        assert_eq!(grown(hole, &cells, uv), b(0.0, 0.0, 1.5, 1.5));
        assert_eq!(grown(hole, &[b(5.0, 5.0, 6.0, 6.0)], uv), hole);
        assert_eq!(grown(hole, &[], uv), hole);
        assert_eq!(
            grown(hole, &cells, b(-1.0, -1.0, 3.0, 1.25)),
            b(0.0, 0.0, 2.0, 1.0)
        );
    }

    /// A hole grows toward a tube's dropped end run (row PF2307, `touching_flat` r14/r15): on the
    /// flat quad of unit speeds the square hole stops at `r / 2` a side, short of a run along
    /// the quad's edge from the vertex out to `0.8 r`. Given the run's enclosure, the side the
    /// run lies beyond grows on its own past it (the image still in the ball: its far corner lies `sqrt(0.8^2 + 0.5^2) r` from the vertex) while the other
    /// side stays as it was; and the reach that holds the foot and the run
    /// ([`reach_toward`]) is the run's far end, `0.8 r` from the vertex.
    #[test]
    fn a_corner_hole_grows_toward_a_dropped_run_while_its_image_stays_in_the_ball() {
        let (body, middle) = middle_quads();
        let quads: Vec<Face<'_>> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.edge().ends().contains(&middle)))
            .collect();
        let edges = |f: Face<'_>| -> Vec<EdgeId> { f.uses().map(|u| u.edge().id()).collect() };
        let (Some(&q0), Some(&q)) = (
            quads.first(),
            quads.iter().skip(1).find(|&&q| {
                quads
                    .first()
                    .is_some_and(|&q0| edges(q0).iter().all(|e| !edges(q).contains(e)))
            }),
        ) else {
            panic!("a quad and the one across the vertex")
        };
        let (Some(ba), Some(bb)) = (crate::cross::bounds(q0), crate::cross::bounds(q)) else {
            panic!("both quads have edges")
        };
        let Local::Ball { at, r, .. } = local(
            &body,
            [q0, q],
            [q0.surface(), q.surface()],
            [&ba, &bb],
            middle,
            0.0,
            1e-5,
            0.0,
            0.0,
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the quads across the vertex get a ball")
        };
        let (Some(uv), Some(f)) = (q0.uv_box(), foot(q0, middle)) else {
            panic!("a quad has a box and the vertex a foot")
        };
        // The quad lies on one side of its corner at the vertex: the run goes along u into it.
        let du = if (f.x - uv.x_min()).abs() < (f.x - uv.x_max()).abs() {
            1.0
        } else {
            -1.0
        };
        let dv = if (f.y - uv.y_min()).abs() < (f.y - uv.y_max()).abs() {
            1.0
        } else {
            -1.0
        };
        let far = f.x + du * 0.8 * r;
        let Some(run) = Extent2d::from_bounds(
            f.x.min(far),
            f.y.min(f.y + dv * 1e-3 * r),
            f.x.max(far),
            f.y.max(f.y + dv * 1e-3 * r),
        ) else {
            panic!("a run's box")
        };
        let (Some(plain), Some(grown)) = (
            hole(
                q0,
                q0.surface(),
                uv,
                middle,
                at,
                r,
                &[],
                &mut KeptSpeeds::default(),
            ),
            hole(
                q0,
                q0.surface(),
                uv,
                middle,
                at,
                r,
                &[run],
                &mut KeptSpeeds::default(),
            ),
        ) else {
            panic!("the quad passes the vertex plainly")
        };
        let along = |b: Extent2d| (b.x_max() - b.x_min(), b.y_max() - b.y_min());
        assert!(along(plain).0 < 0.8 * r, "{plain:?} already holds the run");
        assert!(
            grown.x_min() <= run.x_min() && grown.x_max() >= run.x_max(),
            "{grown:?} does not hold {run:?}"
        );
        assert!(
            (along(grown).1 - along(plain).1).abs() <= 1e-12 * r,
            "{plain:?} -> {grown:?}"
        );
        let Some(img) = q0.surface().box_over(grown) else {
            panic!("a plane's box is enclosed")
        };
        assert!(
            img.max_distance_to_point(at) <= r,
            "{grown:?} leaves the ball"
        );
        let Some(reach) = reach_toward(q0, q0.surface(), uv, middle, at, &[run]) else {
            panic!("a run's reach")
        };
        assert!(
            (reach - 0.8 * r).abs() <= 1e-3 * r,
            "{reach:e} against {:e}",
            0.8 * r
        );
        assert!(reach_toward(q0, q0.surface(), uv, middle, at, &[]).is_none());
    }

    /// The cylinder's run along its arc at `v = 0` against a plane (`faces_cross_shared`): the
    /// run's hull is `v` in +-2e-300 in the face's box `[0, 2.77] x [-1, 2]`, zero width at
    /// the face's scale, so it encloses no area and is no hole. The arc's pcurve is a line
    /// (degree 1): a hull about `v = 0` no wider than a degree-1 point's rounding at size 0,
    /// `gamma(48)` (5.3e-15), is no hole either; wider is a hole, as the 0.045-wide one is.
    #[test]
    fn a_cylinder_s_iso_line_run_encloses_no_area() {
        let uv = Extent2d::from_bounds(-4.662936703425658e-15, -1.0, 2.7742782929936918, 2.0)
            .unwrap_or_else(|| unreachable!());
        let hull = |w: f64| {
            Extent2d::from_bounds(0.0, -w, 0.13710995181985844, w).unwrap_or_else(|| unreachable!())
        };
        assert!(encloses_no_area(hull(2.0000000000000004e-300), uv, 1));
        let bar = point_rounding(1, 0.0);
        assert!((bar - 5.33e-15).abs() < 1e-17, "{bar:e}");
        assert!(encloses_no_area(hull(0.5 * bar), uv, 1));
        // `2 w` past the rounding at size `w`
        assert!(!encloses_no_area(
            hull(0.5 * point_rounding(1, 1e-3)),
            uv,
            1
        ));
        assert!(!encloses_no_area(hull(0.0224661335810558), uv, 1));
    }

    /// Row PF5823: a dropped run along an iso line (the coil groove flank's run on `v = 1` at
    /// its foot corner, one value across `v`) is taken as its square, grown across by its own
    /// length both ways; a run with area, and one that is a point, are taken as they are.
    #[test]
    fn an_iso_line_run_is_taken_as_its_square() {
        let b = |x0: f64, y0: f64, x1: f64, y1: f64| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
        };
        let uv = b(7.084, 0.0, 17.777, 1.227);
        let run = b(7.925, 1.0, 7.944, 1.0);
        let l = run.x_length();
        let sq = squared(run, uv, 3);
        assert_eq!((sq.x_min(), sq.x_max()), (run.x_min(), run.x_max()));
        assert_eq!((sq.y_min(), sq.y_max()), (1.0 - l, 1.0 + l));
        let across = b(0.5, 0.2, 0.5, 0.3);
        let l = across.y_length();
        let sq = squared(across, b(0.0, 0.0, 1.0, 1.0), 1);
        assert_eq!((sq.x_min(), sq.x_max()), (0.5 - l, 0.5 + l));
        assert_eq!((sq.y_min(), sq.y_max()), (0.2, 0.3));
        let wide = b(7.925, 0.98, 7.944, 1.0);
        assert_eq!(squared(wide, uv, 3), wide);
        let point = b(7.925, 1.0, 7.925, 1.0);
        assert_eq!(squared(point, uv, 3), point);
    }

    /// Row `PF5823`: two walls of a prism meeting at an upright edge at a crease sharper than
    /// a right angle (the solid's angle there under 90 degrees, so the walls' outward normals
    /// more than a right angle apart). At the edge's ends the ball's plane is the bisector of
    /// the normals taken the same way through the body: over the nearer way's bisector both
    /// walls lie on one side of the edge, the shared edge's band never holds, and nothing is
    /// proved (the coil groove's flanks at their foot corners, 120 degrees apart, PF5802's
    /// one-rim chamfer). The first prisms of four sides with such an edge are read.
    #[test]
    fn walls_at_a_crease_sharper_than_a_right_angle_get_a_ball() {
        use scx_brep::Document;
        use scx_testkit::bodies::{Kind, generate};
        let mut sharp = 0;
        for seed in 0..32 {
            let draft = generate(Kind::Prism, seed, 1).map(|g| g.draft);
            let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
            let Some((body, _)) = done else {
                panic!("a prism is made")
            };
            for e in body.edges() {
                let fs: Vec<Face<'_>> = e.fins().filter_map(|x| body.face(x.face)).collect();
                let [a, b] = fs[..] else {
                    panic!("two faces an edge")
                };
                // The solid's angle at the edge: between the directions from the edge's
                // middle to each face's vertices' middle, square to the edge.
                let [p, q] = e
                    .ends()
                    .map(|v| body.vertex(v).map(scx_brep::Vertex::point));
                let (Some(p), Some(q)) = (p, q) else {
                    panic!("an edge has its ends")
                };
                let along = (q - p)
                    .normalized()
                    .unwrap_or_else(|| unreachable!())
                    .as_vec();
                let mid = (q - p) * 0.5;
                let into = |f: Face<'_>| {
                    let pts: Vec<_> = f.uses().map(|u| u.start().point() - p).collect();
                    #[allow(clippy::cast_precision_loss)]
                    let c = pts.iter().fold(mid * 0.0, |s, x| s + *x) * (1.0 / pts.len() as f64);
                    let d = c - mid;
                    (d - along * d.dot(along))
                        .normalized()
                        .unwrap_or_else(|| unreachable!())
                        .as_vec()
                };
                if into(a).dot(into(b)) <= 0.05 {
                    continue;
                }
                let (Some(ba), Some(bb)) = (crate::cross::bounds(a), crate::cross::bounds(b))
                else {
                    panic!("both walls have edges")
                };
                for v in e.ends() {
                    let l = local(
                        &body,
                        [a, b],
                        [a.surface(), b.surface()],
                        [&ba, &bb],
                        v,
                        0.0,
                        1e-5,
                        1e-4,
                        0.0,
                        &[],
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    let Local::Ball { inner, .. } = l else {
                        panic!(
                            "seed {seed}: walls {:?} {:?} at {v:?}: {l:?}",
                            a.id(),
                            b.id()
                        )
                    };
                    assert!(inner <= 1e-5, "{inner:e}");
                }
                sharp += 1;
            }
            if sharp >= 2 {
                break;
            }
        }
        assert!(sharp >= 2, "{sharp} sharp edges read");
    }

    /// Row PF5209 (user case `sharp_corner_in_fillet`, pocket variant): the G2 band's run along
    /// the pocket's side wall is its iso line `u = 20` (`x = 10`), enclosed as `u` in
    /// `[20 - ulp, 20 + ulp]` in the band's box `[0, 30] x [0, 1]`: one value rounded outward,
    /// no area, so no hole; so is `u = 10` with the vertex's foot two units in the last place
    /// below it (row PF5365), and with the cubic pcurve's run enclosed to `10 + 4 ulp` (row
    /// PF5424, the merged GSL2 and CCK5 at r 6.25 under `Proofs::Sample`). The bar is a cubic
    /// point's rounding at the hull's size, `gamma(80) (1 + size)`: 9.8e-14 at 10, 55 units in
    /// the last place there; wider is a hole.
    #[test]
    fn an_iso_line_run_away_from_zero_encloses_no_area() {
        let uv = Extent2d::from_bounds(-1.8225217517116475e-14, 0.0, 30.000000000000174, 1.0)
            .unwrap_or_else(|| unreachable!());
        let hull = |lo: f64, hi: f64| {
            Extent2d::from_bounds(lo, 0.0, hi, 0.010750461135497104)
                .unwrap_or_else(|| unreachable!())
        };
        let (lo, hi) = (20.0_f64.next_down(), 20.0_f64.next_up());
        assert_eq!((lo, hi), (19.999999999999996, 20.000000000000004));
        assert!(encloses_no_area(hull(lo, hi), uv, 3));
        assert!(encloses_no_area(hull(20.0, 20.0_f64.next_up()), uv, 3));
        // row PF5365: the other wall's line `u = 10`, the vertex's foot 2 ulp below it
        let ten = 10.0_f64.next_down().next_down();
        assert_eq!(ten, 9.999999999999996);
        assert!(encloses_no_area(hull(ten, 10.0_f64.next_up()), uv, 3));
        // row PF5424: the run enclosed to 4 ulp above 10, 6 ulp wide in all
        assert_eq!(
            (10.000000000000007 - 10.0) / (10.0_f64.next_up() - 10.0),
            4.0
        );
        assert!(encloses_no_area(hull(ten, 10.000000000000007), uv, 3));
        let bar = point_rounding(3, 10.0);
        assert!(
            (bar / (10.0_f64.next_up() - 10.0) - 55.0).abs() < 1.0,
            "{bar:e}"
        );
        assert!(encloses_no_area(hull(10.0, 10.0 + 0.9 * bar), uv, 3));
        // past a cubic point's rounding at 20 (the bar at 21 exceeds it) is a hole
        assert!(!encloses_no_area(
            hull(20.0, 20.0 + point_rounding(3, 21.0)),
            uv,
            3
        ));
        assert!(!encloses_no_area(
            hull(19.992947048791144, 20.007052951208856),
            uv,
            3
        ));
    }

    /// A dropped run out to the ball's own reach (row PF2458, the shelled box's top against its
    /// corner patches): the ball sized by the run alone ([`reach_toward`]), the square hole
    /// grown toward the run stops short of it, since its corner across the run's far end
    /// leaves the ball first; the run's hull ([`run_hole`]) holds the foot and the whole run,
    /// its image in the ball. A run past the ball gets no such hole.
    #[test]
    fn a_run_to_the_ball_s_reach_is_taken_by_its_own_hull() {
        let (body, middle) = middle_quads();
        let quads: Vec<Face<'_>> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.edge().ends().contains(&middle)))
            .collect();
        let edges = |f: Face<'_>| -> Vec<EdgeId> { f.uses().map(|u| u.edge().id()).collect() };
        let (Some(&q0), Some(&q)) = (
            quads.first(),
            quads.iter().skip(1).find(|&&q| {
                quads
                    .first()
                    .is_some_and(|&q0| edges(q0).iter().all(|e| !edges(q).contains(e)))
            }),
        ) else {
            panic!("a quad and the one across the vertex")
        };
        let (Some(ba), Some(bb)) = (crate::cross::bounds(q0), crate::cross::bounds(q)) else {
            panic!("both quads have edges")
        };
        let Local::Ball { at, r, .. } = local(
            &body,
            [q0, q],
            [q0.surface(), q.surface()],
            [&ba, &bb],
            middle,
            0.0,
            1e-5,
            0.0,
            0.0,
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the quads across the vertex get a ball")
        };
        let (Some(uv), Some(f)) = (q0.uv_box(), foot(q0, middle)) else {
            panic!("a quad has a box and the vertex a foot")
        };
        let du = if (f.x - uv.x_min()).abs() < (f.x - uv.x_max()).abs() {
            1.0
        } else {
            -1.0
        };
        let dv = if (f.y - uv.y_min()).abs() < (f.y - uv.y_max()).abs() {
            1.0
        } else {
            -1.0
        };
        let run_to = |reach: f64| {
            let far = f.x + du * reach;
            Extent2d::from_bounds(
                f.x.min(far),
                f.y.min(f.y + dv * 1e-3 * r),
                f.x.max(far),
                f.y.max(f.y + dv * 1e-3 * r),
            )
            .unwrap_or_else(|| panic!("a run's box"))
        };
        // The run's far corner at 0.999 r from the vertex.
        let run = run_to((0.999 * 0.999 - 1e-6_f64).sqrt() * r);
        let Some(square) = hole(
            q0,
            q0.surface(),
            uv,
            middle,
            at,
            r,
            &[run],
            &mut KeptSpeeds::default(),
        ) else {
            panic!("the quad passes the vertex plainly")
        };
        assert!(
            square.x_min() > run.x_min() || square.x_max() < run.x_max(),
            "{square:?} already holds {run:?}"
        );
        let Some(hull) = run_hole(q0, q0.surface(), uv, middle, at, r, &[run]) else {
            panic!("the run's hull lies in the ball")
        };
        assert!(
            hull.x_min() <= run.x_min()
                && hull.x_max() >= run.x_max()
                && hull.y_min() <= run.y_min()
                && hull.y_max() >= run.y_max()
                && hull.x_min() <= f.x
                && f.x <= hull.x_max(),
            "{hull:?} does not hold the foot and {run:?}"
        );
        // A run along an iso line, zero width at the face's scale: no hull.
        let thin = Extent2d::from_bounds(run.x_min(), f.y - 1e-300, run.x_max(), f.y + 1e-300)
            .unwrap_or_else(|| panic!("a thin run's box"));
        assert_eq!(run_hole(q0, q0.surface(), uv, middle, at, r, &[thin]), None);
        let Some(img) = q0.surface().box_over(hull) else {
            panic!("a plane's box is enclosed")
        };
        assert!(
            img.max_distance_to_point(at) <= r,
            "{hull:?} leaves the ball"
        );
        assert!(run_hole(q0, q0.surface(), uv, middle, at, r, &[run_to(1.01 * r)]).is_none());
        assert!(run_hole(q0, q0.surface(), uv, middle, at, r, &[]).is_none());
    }

    /// A shared edge decides its band only where the two faces lie on opposite sides of it:
    /// `A` from the shared edge `E` (along +x) round to +y, `B` from -y round to `E`. `B`
    /// folded onto `A`'s side (its sector reaching into the first quadrant), so that the
    /// faces may cross just beside `E`, keeps the cone's verdict; so do faces turning
    /// opposite ways about the plane's normal, or an edge used the same way by both.
    #[test]
    fn a_shared_edge_decides_only_faces_on_opposite_sides_of_it() {
        let d = |x: f64, y: f64| iv(Vec3::new(x, y, 0.0));
        let (ex, ey) = (d(1.0, 0.0), d(0.0, 1.0));
        let e = EdgeId::from_raw(7);
        let pass = |out: (Vec3<Ivl>, EdgeId), inn: (Vec3<Ivl>, EdgeId)| Passage {
            foot: Point2::new(0.0, 0.0),
            edges: [(vec![out.0], 0.0), (vec![inn.0], 0.0)],
            ids: [out.1, inn.1],
            ends: [Point3::new(0.0, 0.0, 0.0); 2],
        };
        let a = pass((ex, e), (ey, EdgeId::from_raw(1)));
        let b = pass((d(0.0, -1.0), EdgeId::from_raw(2)), (ex, e));
        let secs = |p: &Passage| sector(arcs_of(p, [ex, ey]), true);
        let (Some(sa), Some(sb)) = (secs(&a), secs(&b)) else {
            panic!("the cones are apart")
        };
        let Some((edges, own)) = shared_edge(
            [&a, &b],
            [true; 2],
            [&arcs_of(&a, [ex, ey]), &arcs_of(&b, [ex, ey])],
            [&sa, &sb],
        ) else {
            panic!("opposite sides of E")
        };
        assert_eq!(edges, vec![(e, 0)]);
        assert_eq!(own.0.get(Dirs::bin(0.0)).copied(), Some(true));
        assert_eq!(own.0.get(Dirs::bin(45.0 * DEG)).copied(), Some(false));
        // Folded: B from a direction in A's quadrant round to E, the faces overlapping
        // beside it.
        let folded = pass((d(1.0, 0.05), EdgeId::from_raw(2)), (ex, e));
        let Some(sf) = sector(arcs_of(&folded, [ex, ey]), false) else {
            panic!("the cones are apart")
        };
        assert!(
            shared_edge(
                [&a, &folded],
                [true, false],
                [&arcs_of(&a, [ex, ey]), &arcs_of(&folded, [ex, ey])],
                [&sa, &sf]
            )
            .is_none()
        );
        assert!(
            shared_edge(
                [&a, &folded],
                [true; 2],
                [&arcs_of(&a, [ex, ey]), &arcs_of(&folded, [ex, ey])],
                [&sa, &sf]
            )
            .is_none()
        );
        // Opposite turns about n, and E run the same way by both.
        assert!(
            shared_edge(
                [&a, &b],
                [true, false],
                [&arcs_of(&a, [ex, ey]), &arcs_of(&b, [ex, ey])],
                [&sa, &sb]
            )
            .is_none()
        );
        let same = pass((ex, e), (d(0.0, -1.0), EdgeId::from_raw(2)));
        let Some(ss) = sector(arcs_of(&same, [ex, ey]), false) else {
            panic!("the cones are apart")
        };
        assert!(
            shared_edge(
                [&a, &same],
                [true; 2],
                [&arcs_of(&a, [ex, ey]), &arcs_of(&same, [ex, ey])],
                [&sa, &ss]
            )
            .is_none()
        );
        // A neighbour whose surface is reversed against the body's outside (PF1502, rig
        // 17346's corner patches): its loop runs E the same way as A's but turns the other
        // way about n, so it lies on E's other side too; folded onto A's side it does not.
        let Some(sr) = sector(arcs_of(&same, [ex, ey]), false) else {
            panic!("the cones are apart")
        };
        let Some((edges, _)) = shared_edge(
            [&a, &same],
            [true, false],
            [&arcs_of(&a, [ex, ey]), &arcs_of(&same, [ex, ey])],
            [&sa, &sr],
        ) else {
            panic!("a reversed neighbour on the other side of E")
        };
        assert_eq!(edges, vec![(e, 0)]);
        let over = pass((ex, e), (d(1.0, 0.05), EdgeId::from_raw(2)));
        let Some(so) = sector(arcs_of(&over, [ex, ey]), true) else {
            panic!("the cones are apart")
        };
        assert!(
            shared_edge(
                [&a, &over],
                [true, false],
                [&arcs_of(&a, [ex, ey]), &arcs_of(&over, [ex, ey])],
                [&sa, &so]
            )
            .is_none()
        );
    }

    /// Row `PF2850`: two faces meeting along two edges at the vertex (the pf87 dome's halves
    /// at their pole) share bins in both edges' cones, so neither edge decides alone; both
    /// together do, their cones apart, and every bin the sectors share lies in one of them.
    /// Edges whose cones overlap are not taken together.
    #[test]
    fn two_shared_edges_decide_together_where_their_cones_are_apart() {
        let d = |x: f64, y: f64| iv(Vec3::new(x, y, 0.0));
        let (ex, ey) = (d(1.0, 0.0), d(0.0, 1.0));
        let (e1, e2) = (EdgeId::from_raw(7), EdgeId::from_raw(8));
        let pass = |out: (Vec3<Ivl>, EdgeId), inn: (Vec3<Ivl>, EdgeId)| Passage {
            foot: Point2::new(0.0, 0.0),
            edges: [(vec![out.0], 0.0), (vec![inn.0], 0.0)],
            ids: [out.1, inn.1],
            ends: [Point3::new(0.0, 0.0, 0.0); 2],
        };
        // A above the x axis (out along +x, in along -x), B below it (out along -x, in +x).
        let a = pass((ex, e1), (d(-1.0, 0.0), e2));
        let b = pass((d(-1.0, 0.0), e2), (ex, e1));
        let secs = |p: &Passage| sector(arcs_of(p, [ex, ey]), true);
        let (Some(sa), Some(sb)) = (secs(&a), secs(&b)) else {
            panic!("the cones are apart")
        };
        let arcs = [arcs_of(&a, [ex, ey]), arcs_of(&b, [ex, ey])];
        let Some((edges, own)) = shared_edge([&a, &b], [true; 2], [&arcs[0], &arcs[1]], [&sa, &sb])
        else {
            panic!("both edges together")
        };
        assert_eq!(edges, vec![(e1, 0), (e2, 1)]);
        for deg in [0.0, 180.0] {
            assert_eq!(own.0.get(Dirs::bin(deg * DEG)).copied(), Some(true));
        }
        assert_eq!(own.0.get(Dirs::bin(90.0 * DEG)).copied(), Some(false));
        // Every bin both sectors hold lies in one of the two cones.
        assert!(!sa.meets_outside(&sb, &sb, &own));
        // One edge only shared: as before, it does not decide (the sectors share the other
        // edge's bins too).
        let c = pass((d(-1.0, 0.0), EdgeId::from_raw(9)), (ex, e1));
        let Some(sc) = secs(&c) else {
            panic!("the cones are apart")
        };
        assert!(
            shared_edge(
                [&a, &c],
                [true; 2],
                [&arcs[0], &arcs_of(&c, [ex, ey])],
                [&sa, &sc]
            )
            .is_none()
        );
    }

    /// A cylinder of radius `R` and its tangent plane along a ruling part by `y^2 / (2 R)`
    /// to second order: the reach is `sqrt(2 beat R)`, where the true gap
    /// `R - sqrt(R^2 - y^2)` is `beat` to within its fourth-order term. A plane tilted by
    /// `a` about the ruling parts by `y tan a`: the reach is `beat / tan a`. The plane
    /// against itself osculates: no reach bound.
    #[test]
    fn a_tangent_corner_s_reach_is_where_its_second_order_gap_is_the_allowance() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::{Cylinder, Plane, Surface};
        let big_r = 3.0;
        let Ok(c) = Cylinder::new(Frame::WORLD, Length::from_mm(big_r), Sense::Forward) else {
            panic!("a cylinder")
        };
        let cyl = Surface::Cylinder(c);
        let o = Point2::new(0.0, 0.0);
        let p0 = cyl.point(o);
        let Some(n0) = cyl
            .normal(o, [Approach::Above; 2])
            .map(scx_num::vector3d::UnitVec3::as_vec)
        else {
            panic!("a normal")
        };
        let ruling = Vec3::new(0.0, 0.0, 1.0);
        let across = n0.cross(ruling);
        let plane = |n: Vec3| {
            let Some(f) = Frame::new(p0, n, ruling) else {
                panic!("a frame")
            };
            Surface::Plane(Plane::new(f))
        };
        let flat = plane(n0);
        let frame = [ruling, n0.cross(ruling), n0];
        let beat = 2e-5;
        let Some((x, _)) = meet_reach(
            [&flat, &cyl],
            [None, None],
            [o, o],
            frame,
            beat,
            [None; 2],
            false,
        ) else {
            panic!("both are graphs")
        };
        let want = (2.0 * beat * big_r).sqrt();
        assert!((x / want - 1.0).abs() < 1e-3, "{x:e} against {want:e}");
        let gap = big_r - (big_r * big_r - x * x).sqrt();
        assert!((gap / beat - 1.0).abs() < 1e-3, "{gap:e}");
        // Tilted about the ruling by a: slope tan a between the two planes.
        let a: f64 = 0.1;
        let (ca, sa) = (fmath::cos(a), fmath::sin(a));
        let tilted = plane(n0 * ca + across * sa);
        let Some((x, _)) = meet_reach(
            [&flat, &tilted],
            [None, None],
            [o, o],
            frame,
            beat,
            [None; 2],
            false,
        ) else {
            panic!("both are graphs")
        };
        let want = beat * ca / sa;
        assert!((x / want - 1.0).abs() < 1e-9, "{x:e} against {want:e}");
        // Over the bisector of the two normals (row PF1541) each leans by a / 2 the other
        // way: the gradients differ by 2 tan(a / 2), and the planes part by `beat` there.
        let half = n0 + (n0 * ca + across * sa);
        let mid = half * (1.0 / half.length());
        let r = Vec3::from(
            (ruling - mid * ruling.dot(mid))
                .normalized()
                .unwrap_or_else(|| unreachable!()),
        );
        let bisector = [r, mid.cross(r), mid];
        let Some((x, _)) = meet_reach(
            [&flat, &tilted],
            [None, None],
            [o, o],
            bisector,
            beat,
            [None; 2],
            true,
        ) else {
            panic!("both are graphs over the bisector")
        };
        let want = beat / (2.0 * fmath::tan(0.5 * a));
        assert!((x / want - 1.0).abs() < 1e-9, "{x:e} against {want:e}");
        let Some((x, _)) = meet_reach(
            [&flat, &flat],
            [None, None],
            [o, o],
            frame,
            beat,
            [None; 2],
            false,
        ) else {
            panic!("a plane is a graph")
        };
        assert!(x.is_infinite(), "{x:e}");
    }

    /// The walls of a capped cylinder meet along smooth ruling edges, tangent all along: at
    /// a rim vertex two neighbouring walls share the ruling, lie on opposite sides of it and
    /// get a ball from the edge's band alone (PF1502), as the cap gets none from the walls'
    /// joint.
    #[test]
    fn cylinder_walls_meeting_at_a_rim_vertex_get_a_ball_from_their_ruling() {
        use scx_brep::Document;
        use scx_testkit::bodies::{Kind, generate};
        let draft = generate(Kind::Cylinder, 0, 4).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let wall = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let mut balls = 0;
        for v in body.vertices() {
            let walls: Vec<Face<'_>> = body
                .faces()
                .filter(|f| wall(f) && f.uses().any(|u| u.edge().ends().contains(&v.id())))
                .collect();
            let [a, b] = walls.as_slice() else {
                continue;
            };
            let (Some(ba), Some(bb)) = (crate::cross::bounds(*a), crate::cross::bounds(*b)) else {
                panic!("walls have edges")
            };
            match local(
                &body,
                [*a, *b],
                [a.surface(), b.surface()],
                [&ba, &bb],
                v.id(),
                0.0,
                1e-5,
                1e-4,
                0.0,
                &[],
                &mut Budget::unlimited(),
                &Stop::new(),
            ) {
                Local::Ball { inner, .. } => {
                    assert!(inner <= 1e-5, "{inner:e}");
                    balls += 1;
                }
                other => panic!("walls at {:?}: {other:?}", v.id()),
            }
        }
        assert!(balls >= 4, "{balls}");
    }

    /// A cylinder of one wall has each rim a ring: one circle from the vertex where the wall's
    /// seam meets it back to that vertex, shared by the wall and the cap (row `PF2850`, the
    /// chord pipe's rails). Each face's passage reads the ring from both its ends, half each,
    /// the far end the ring's middle (a diameter away), and the cap and the wall get a ball
    /// within the allowance at both vertices. Read from the edge's start alone, both slots
    /// took one half and the far end was the vertex itself: the ball had no radius.
    #[test]
    fn a_ring_edge_is_read_half_from_each_end_and_its_corner_gets_a_ball() {
        use scx_brep::Document;
        use scx_testkit::bodies::{Kind, generate};
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let mut balls = 0;
        for v in body.vertices() {
            let at = v.point();
            let rings: Vec<Edge<'_>> = body.edges().filter(|e| ring(*e, v.id())).collect();
            let [rim] = rings.as_slice() else {
                panic!("one rim ring at {:?}", v.id())
            };
            let faces: Vec<Face<'_>> = rim.uses().map(scx_brep::Use::face).collect();
            let [a, b] = faces.as_slice() else {
                panic!("a rim between two faces")
            };
            // the far end is the ring's middle, across the circle (radius 1)
            let far = far_end([*a, *b], v.id(), at).unwrap_or(0.0);
            assert!((far - 2.0).abs() < 1e-9, "{far}");
            for f in [*a, *b] {
                let Some(p) = passage(f, v.id(), at, 0.5) else {
                    panic!("no passage of {:?} at {:?}", f.id(), v.id())
                };
                // the seam is no boundary of the wall's points: both slots are the ring
                assert_eq!(p.ids, [rim.id(), rim.id()]);
                // the two slots leave the vertex opposite ways round the circle: within the
                // ball every direction of one lies more than a quarter turn from the other's
                let [(out, _), (inn, _)] = &p.edges;
                let mid = |x: &Vec3<Ivl>| Vec3::new(x.x.mid(), x.y.mid(), x.z.mid());
                assert!(!out.is_empty() && !inn.is_empty());
                for o in out {
                    for i in inn {
                        assert!(mid(o).dot(mid(i)) < 0.0, "{o:?} {i:?}");
                    }
                }
            }
            let (Some(ba), Some(bb)) = (crate::cross::bounds(*a), crate::cross::bounds(*b)) else {
                panic!("faces have edges")
            };
            match local(
                &body,
                [*a, *b],
                [a.surface(), b.surface()],
                [&ba, &bb],
                v.id(),
                0.0,
                1e-5,
                1e-4,
                0.0,
                &[],
                &mut Budget::unlimited(),
                &Stop::new(),
            ) {
                Local::Ball { inner, r, .. } => {
                    assert!(inner <= 1e-5 && r < 2.0, "{inner:e} {r}");
                    balls += 1;
                }
                other => panic!("cap and wall at {:?}: {other:?}", v.id()),
            }
        }
        assert_eq!(balls, 2);
    }

    /// The cosine and sine over a bin hold every value inside it, an extremum included.
    /// A box less a hole is the hole's sides left and right, then below and above it: their
    /// areas add to the box's less the overlap, and no point inside the hole is kept; a hole
    /// apart from the box leaves it whole, and one over it all leaves nothing.
    #[test]
    fn a_box_less_a_hole_keeps_everything_but_the_hole() {
        let bx = |a: f64, b: f64, c: f64, d: f64| {
            Extent2d::from_bounds(a, b, c, d).unwrap_or_else(|| panic!("a box"))
        };
        let area = |v: &[Extent2d]| -> f64 {
            v.iter()
                .map(|b| (b.x_max() - b.x_min()) * (b.y_max() - b.y_min()))
                .sum()
        };
        let whole = bx(0.0, 0.0, 4.0, 2.0);
        // At a corner of the box, as a vertex's hole sits.
        let parts = less(whole, bx(-1.0, -1.0, 1.0, 0.5));
        assert_eq!(parts.len(), 2);
        assert!((area(&parts) - (8.0 - 0.5)).abs() < 1e-12);
        // Inside it.
        let parts = less(whole, bx(1.0, 0.5, 2.0, 1.5));
        assert_eq!(parts.len(), 4);
        assert!((area(&parts) - 7.0).abs() < 1e-12);
        for p in &parts {
            let inside = p.x_min() < 2.0 && p.x_max() > 1.0 && p.y_min() < 1.5 && p.y_max() > 0.5;
            assert!(!inside, "{p:?} reaches into the hole");
        }
        assert_eq!(less(whole, bx(5.0, 0.0, 6.0, 1.0)).len(), 1);
        assert!(less(whole, bx(-1.0, -1.0, 5.0, 3.0)).is_empty());
    }

    /// A tube's pieces along a pcurve (row `SD249`): the box less all of them, swept, tiles
    /// the box with the holes, with no area twice and nothing inside a hole, in about two
    /// boxes a piece where cutting by each piece in turn leaves more; their union, swept,
    /// tiles the holes in fewer boxes than the pieces; overlapping holes, holes past the box
    /// and none at all are taken too.
    #[test]
    fn a_box_less_a_tubes_pieces_and_their_union_are_tiled_in_few_boxes() {
        let bx = |a: f64, b: f64, c: f64, d: f64| {
            Extent2d::from_bounds(a, b, c, d).unwrap_or_else(|| panic!("a box"))
        };
        let area = |e: &Extent2d| (e.x_max() - e.x_min()) * (e.y_max() - e.y_min());
        let meet = |p: &Extent2d, q: &Extent2d| p.intersect(*q).map_or(0.0, |z| area(&z).max(0.0));
        let whole = bx(0.0, 0.0, 10.0, 4.0);
        // a tube along a diagonal pcurve as `tube` lays it: each run's box overlapping the
        // last, the last past the box, made disjoint by cutting each by those before
        let stairs = (0..12).fold(Vec::<Extent2d>::new(), |done, i| {
            let x = f64::from(i);
            let fresh = done
                .iter()
                .fold(vec![bx(x, 0.3 * x, x + 1.4, 0.3 * x + 0.6)], |l, &d| {
                    l.into_iter().flat_map(|y| less(y, d)).collect()
                });
            done.into_iter().chain(fresh).collect()
        });
        let overlapping = [
            bx(1.0, 1.0, 3.0, 2.0),
            bx(2.0, 1.5, 4.0, 3.0),
            bx(-1.0, 3.5, 11.0, 5.0),
        ];
        for holes in [&stairs[..], &overlapping[..], &[]] {
            let parts = less_all(whole, holes);
            let union = union_of(holes);
            // every cell middle of a fine grid lies in one part, or in a hole and no part,
            // and in one box of the holes' union where it is in a hole
            let n = 400;
            for i in 0..n {
                for j in 0..n {
                    let (x, y) = (
                        10.0 * (f64::from(i) + 0.5) / f64::from(n),
                        4.0 * (f64::from(j) + 0.5) / f64::from(n),
                    );
                    let inside = |e: &Extent2d| {
                        e.x_min() < x && x < e.x_max() && e.y_min() < y && y < e.y_max()
                    };
                    let held = parts.iter().filter(|p| inside(p)).count();
                    let holed = holes.iter().any(inside);
                    assert_eq!(held, usize::from(!holed), "({x}, {y})");
                    let unite = union.iter().filter(|p| inside(p)).count();
                    assert_eq!(unite, usize::from(holed), "({x}, {y}) in the union");
                }
            }
            for (i, p) in parts.iter().enumerate() {
                assert!(
                    p.x_min() >= 0.0 && p.x_max() <= 10.0 && p.y_min() >= 0.0 && p.y_max() <= 4.0
                );
                for q in &parts[i + 1..] {
                    assert_eq!(meet(p, q), 0.0, "{p:?} {q:?}");
                }
                for h in holes {
                    assert_eq!(meet(p, h), 0.0, "{p:?} in {h:?}");
                }
            }
        }
        let turns = stairs.iter().fold(vec![whole], |left, &h| {
            left.into_iter().flat_map(|x| less(x, h)).collect()
        });
        let swept = less_all(whole, &stairs);
        assert!(swept.len() <= 2 * 12 + 1, "{}", swept.len());
        assert!(
            swept.len() < turns.len(),
            "{} against {}",
            swept.len(),
            turns.len()
        );
        assert_eq!(less_all(whole, &[]), [whole]);
        assert!(
            union_of(&stairs).len() < stairs.len(),
            "{} {}",
            union_of(&stairs).len(),
            stairs.len()
        );
        assert!(union_of(&[]).is_empty());
    }

    /// Boxes past a joint's end (row `PF3438`): nested on the side `v = 0` and narrowing toward
    /// a vertex at `u = 10`, at both ends of the box. Cut across the side (along `u`), the
    /// rest tiles the box with them, and the part beside the side between the two staircases
    /// is one ask as tall as the box, where the fewest boxes ([`less_all`]) are slabs along
    /// the side no taller than the narrowest box.
    #[test]
    fn a_box_less_nested_boxes_on_a_side_is_cut_across_the_side() {
        let bx = |a: f64, b: f64, c: f64, d: f64| {
            Extent2d::from_bounds(a, b, c, d).unwrap_or_else(|| panic!("a box"))
        };
        let area = |e: &Extent2d| (e.x_max() - e.x_min()) * (e.y_max() - e.y_min());
        let meet = |p: &Extent2d, q: &Extent2d| p.intersect(*q).map_or(0.0, |z| area(&z).max(0.0));
        let whole = bx(0.0, 0.0, 12.0, 1.0);
        let mut nested = Vec::new();
        let mut w = 0.25;
        for i in 0..6 {
            let reach = 1.0 + f64::from(i) * 0.1;
            nested.push(bx(0.0, 0.0, reach, w));
            nested.push(bx(12.0 - reach, 0.0, 12.0, w));
            w *= 0.5;
        }
        let narrowest = w * 2.0;
        let across = less_along(whole, &nested, 0);
        let along = less_all(whole, &nested);
        // a grid of cell middles off every side the boxes have
        let n = 613;
        for parts in [&across, &along] {
            for i in 0..n {
                for j in 0..n {
                    let (x, y) = (
                        12.0 * (f64::from(i) + 0.5) / f64::from(n),
                        (f64::from(j) + 0.5) / f64::from(n),
                    );
                    let inside = |e: &Extent2d| {
                        e.x_min() < x && x < e.x_max() && e.y_min() < y && y < e.y_max()
                    };
                    let held = parts.iter().filter(|p| inside(p)).count();
                    assert_eq!(held, usize::from(!nested.iter().any(inside)), "({x}, {y})");
                }
            }
            for (i, p) in parts.iter().enumerate() {
                for q in &parts[i + 1..] {
                    assert_eq!(meet(p, q), 0.0, "{p:?} {q:?}");
                }
            }
        }
        // across: the middle stretch on the side is one box the box's height
        assert!(across.iter().any(|p| p.y_min() == 0.0
            && p.y_max() == 1.0
            && p.x_min() == 1.5
            && p.x_max() == 10.5));
        // along: a slab on the side no taller than the narrowest box, the whole middle long
        assert!(
            along.iter().any(|p| p.y_min() == 0.0
                && p.y_max() <= narrowest
                && p.x_max() - p.x_min() >= 9.0)
        );
        assert_eq!(less_along(whole, &[], 0), [whole]);
    }

    #[test]
    fn a_bins_cosine_and_sine_hold_its_extrema() {
        let (c, s) = cos_sin(-0.01, 0.01);
        assert!(c.hi >= 1.0 && c.lo <= fmath::cos(0.01));
        assert!(s.lo <= fmath::sin(-0.01) && s.hi >= fmath::sin(0.01));
    }

    /// A biquadratic Bezier net with the given control points (rows along `u`) and weights.
    fn bezier(rows: &[[([f64; 3], f64); 3]; 3]) -> (Surface, PoleFactor) {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok();
        let pts = rows.iter().flatten().map(|&(p, _)| p).collect();
        let ws = rows.iter().flatten().map(|&(_, w)| w).collect();
        let s = (|| {
            NurbsSurface::new(
                k()?,
                k()?,
                Net::new(3, 3, pts).ok()?,
                Some(Net::new(3, 3, ws).ok()?),
            )
            .ok()
        })();
        let Some(s) = s else {
            panic!("the net is made")
        };
        let mut poles = s.pole_factors();
        assert_eq!(poles.len(), 1, "one pole");
        (Surface::Nurbs(std::sync::Arc::new(s)), poles.remove(0))
    }

    /// Row `PF2382` (Reader A): the unit sphere's octant over its pole reads the height's
    /// quotient about `1/2` (its curvature's half), the normal's sign one way, the gradient
    /// small within a small reach and the fan's turn a quarter turn.
    #[test]
    fn a_sphere_octant_s_pole_is_read_over_its_band() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let (surf, p) = bezier(&[
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([1.0, 0.0, 1.0], c),
                ([1.0, 0.0, 0.0], 1.0),
            ],
            [
                ([0.0, 0.0, 1.0], c),
                ([1.0, 1.0, 1.0], c * c),
                ([1.0, 1.0, 0.0], c),
            ],
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([0.0, 1.0, 1.0], c),
                ([0.0, 1.0, 0.0], 1.0),
            ],
        ]);
        let Some(read) = pole_read(
            &surf,
            &p,
            None,
            0.05,
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the octant's pole is read")
        };
        // at least the true 1/2 about the pole; the cells' natural extension is loose
        assert!(read.kmax >= 0.5 && read.kmax < 2.0, "{read:?}");
        assert!(read.lean < 1e-12, "{read:?}");
        assert!(
            read.grad.0.mag() < 0.2 && read.grad.1.mag() < 0.2,
            "{read:?}"
        );
        // the fan's directions hold the quarter turn and miss some
        let held = read.dirs.0.iter().filter(|&&x| x).count();
        assert!((BINS / 4..BINS).contains(&held), "{held}");
        // a reach holding the whole octant (within 1.5 of its pole): the band read whole in
        // cells this wide does not keep `|P|` from zero, so it is refused (the corner open)
        assert!(pole_read(&surf, &p, None, 1.5, &mut Budget::unlimited(), &Stop::new()).is_none());
        // Row `PF3380`: the read charges one unit a cell and piece it reads, polling the
        // stop at each; a budget run out, or a stop set, leaves the corner open (an end
        // line's secant cut short is not taken, as where it is not proved).
        let mut all = Budget::unlimited();
        assert!(pole_read(&surf, &p, None, 0.05, &mut all, &Stop::new()).is_some());
        assert!(all.used() > 0);
        let mut none = Budget::new(0);
        assert!(pole_read(&surf, &p, None, 0.05, &mut none, &Stop::new()).is_none());
        let stop = Stop::new();
        stop.set();
        let mut b = Budget::unlimited();
        assert!(pole_read(&surf, &p, None, 0.05, &mut b, &stop).is_none());
        assert!(b.used() <= 1, "{}", b.used());
    }

    /// Row `PF2643`: the octant's pole read past its run on the surface's own chart, with the
    /// pole on either side across (the first row or the last) and across either parameter
    /// (the net as given or transposed): each reads, with the height's quotient about `1/2`,
    /// a small gradient and a fan of a quarter turn, at a reach of 0.3 (the run of `1 / 256`
    /// of the band holds only points within about 0.004 of the pole, so the rest is read).
    #[test]
    fn a_sphere_octant_s_pole_is_read_past_its_run_from_either_side_and_axis() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let rows = [
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([1.0, 0.0, 1.0], c),
                ([1.0, 0.0, 0.0], 1.0),
            ],
            [
                ([0.0, 0.0, 1.0], c),
                ([1.0, 1.0, 1.0], c * c),
                ([1.0, 1.0, 0.0], c),
            ],
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([0.0, 1.0, 1.0], c),
                ([0.0, 1.0, 0.0], 1.0),
            ],
        ];
        let transpose = |r: &[[([f64; 3], f64); 3]; 3]| {
            core::array::from_fn::<_, 3, _>(|i| core::array::from_fn::<_, 3, _>(|j| r[j][i]))
        };
        let flip = |r: &[[([f64; 3], f64); 3]; 3]| {
            core::array::from_fn::<_, 3, _>(|i| core::array::from_fn::<_, 3, _>(|j| r[i][2 - j]))
        };
        let shapes = [rows, flip(&rows), transpose(&rows), transpose(&flip(&rows))];
        let mut seen = std::collections::HashSet::new();
        for net in &shapes {
            let (surf, p) = bezier(net);
            seen.insert((p.across() == ParamAxis::U, p.end() == p.band().1));
            let Some(read) =
                pole_read(&surf, &p, None, 0.3, &mut Budget::unlimited(), &Stop::new())
            else {
                panic!(
                    "the octant's pole is read past its run ({:?}, {})",
                    p.across(),
                    p.end()
                )
            };
            assert!(read.kmax >= 0.5 && read.kmax < 2.0, "{read:?}");
            assert!(
                read.grad.0.mag() < 1.0 && read.grad.1.mag() < 1.0,
                "{read:?}"
            );
            let held = read.dirs.0.iter().filter(|&&x| x).count();
            assert!((BINS / 4..BINS).contains(&held), "{held}");
            // one span across: no seam
            assert!(read.delta <= 0.01, "{read:?}");
        }
        // both axes and both ends
        assert_eq!(seen.len(), 4, "{seen:?}");
    }

    /// Row `PF2704`: a pole face one of whose bounding along lines bends away from it. The
    /// flat fan in `z = 0` from the pole at the origin, between the along line
    /// `(2λ, -λ²)` (the parabola `y = -x²/4`, bending clockwise) and the ray `(0, 2λ)`, lies
    /// on and above the parabola; the segment from its point `y` on that line at `λ = 0.2` to
    /// the pole runs below the parabola at every inner point, off the face, so a mean-value
    /// segment from `y` toward the pole is not over the face's height. `y`'s direction lies
    /// in the read's side directions, which the apart cone takes whole; the fan's middle does
    /// not, so the sides take only the cells at either end.
    #[test]
    fn a_pole_face_s_side_bending_out_leaves_the_segment_to_its_pole() {
        let o = ([0.0, 0.0, 0.0], 1.0);
        let (surf, p) = bezier(&[
            [o, ([1.0, 0.0, 0.0], 1.0), ([2.0, -1.0, 0.0], 1.0)],
            [o, ([1.0, 1.0, 0.0], 1.0), ([1.5, 1.5, 0.0], 1.0)],
            [o, ([0.0, 1.0, 0.0], 1.0), ([0.0, 2.0, 0.0], 1.0)],
        ]);
        // The case: the face lies on or above the parabola (its points on a fine grid of its
        // parameters, a demonstration), and the segment from `y` to the pole lies below it.
        // (the net's knots run over `[0, 1]` both ways)
        for i in 0..=64 {
            for j in 0..=64 {
                let q = surf.point(Point2::new(f64::from(i) / 64.0, f64::from(j) / 64.0));
                assert!(q.y >= -0.25 * q.x * q.x - 1e-12, "{q:?}");
            }
        }
        let y = Point2::new(0.4, -0.04);
        for k in 1..64 {
            let t = f64::from(k) / 64.0;
            let (x, h) = (t * y.x, t * y.y);
            // below the parabola by `0.04 t (1 - t)`
            assert!(h < -0.25 * x * x - 1e-4 * t * (1.0 - t), "{t}");
        }
        let Some(read) = pole_read(&surf, &p, None, 0.5, &mut Budget::unlimited(), &Stop::new())
        else {
            panic!("the fan is read about its pole")
        };
        let [e1, e2, _] = p.frame().map(|[x, y, z]| Vec3::new(x, y, z));
        let bin = |x: f64, z: f64| {
            let w = Vec3::new(x, z, 0.0);
            let tau = core::f64::consts::TAU;
            #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
            let i =
                (fmath::atan2(w.dot(e2), w.dot(e1)).rem_euclid(tau) / (tau / BINS as f64)) as usize;
            i.min(BINS - 1)
        };
        assert!(read.sides.0.get(bin(y.x, y.y)).copied().unwrap_or(false));
        // the in side, the ray straight up, is a side direction too
        assert!(read.sides.0.get(bin(0.0, 1.0)).copied().unwrap_or(false));
        // the fan's middle is read but is no side direction
        let mid = bin(1.0, 1.0);
        assert!(read.dirs.0.get(mid).copied().unwrap_or(false));
        assert!(!read.sides.0.get(mid).copied().unwrap_or(true));
        // every side direction is a direction of the fan
        assert!(read.sides.0.iter().zip(&read.dirs.0).all(|(s, d)| !s || *d));
    }

    /// Row `PF2998`: a shared edge's band segment over the PF2704 fan. Where the shared edge
    /// is the bending along line `(2λ, -λ²)`, a point over the band and the trim point beside
    /// it may both lie on that line, `2 band` apart; the segment between them runs below the
    /// parabola, off the face, so the face's height is not read along it. The fan's term is
    /// read along a path over the region: the segment itself where its cone, widened as seen
    /// from the pole, misses the side directions (the fan's middle, factor 1); the segment
    /// with its excursion past the bending line replaced by the line's arc where it meets that
    /// line's directions alone, at most the line's `sec θ` longer, which bounds the parabola's
    /// arcs over its chords over the run; nothing where the cone meets both lines, reaches
    /// past the read reach or into the pole.
    #[test]
    fn a_pole_face_s_side_bending_out_leaves_the_band_segment() {
        let o = ([0.0, 0.0, 0.0], 1.0);
        let (surf, p) = bezier(&[
            [o, ([1.0, 0.0, 0.0], 1.0), ([2.0, -1.0, 0.0], 1.0)],
            [o, ([1.0, 1.0, 0.0], 1.0), ([1.5, 1.5, 0.0], 1.0)],
            [o, ([0.0, 1.0, 0.0], 1.0), ([0.0, 2.0, 0.0], 1.0)],
        ]);
        // The case: two points of the face on the bending line, within `2 band` of each other
        // for a band of 1e-3, whose segment lies below the parabola (off the face) at every
        // inner point.
        let on = |l: f64| Point2::new(2.0 * l, -l * l);
        let band = 1e-3;
        let (x, xt) = (on(0.2), on(0.2 + 0.9 * band));
        assert!((xt - x).length() <= 2.0 * band);
        for k in 1..64 {
            let t = f64::from(k) / 64.0;
            let q = x + (xt - x) * t;
            assert!(q.y < -0.25 * q.x * q.x, "{t}");
        }
        // and both ends are points of the face: its along line at `u = 0` is the bending line
        for l in [0.2, 0.2 + 0.9 * band] {
            let q = surf.point(Point2::new(0.0, l));
            assert!(
                (q.x - 2.0 * l).abs() < 1e-12 && (q.y + l * l).abs() < 1e-12,
                "{q:?}"
            );
        }
        let Some(read) = pole_read(&surf, &p, None, 0.5, &mut Budget::unlimited(), &Stop::new())
        else {
            panic!("the fan is read about its pole")
        };
        let [e1, e2, _] = p.frame().map(|[x, y, z]| Vec3::new(x, y, z));
        let dirs = |x: f64, y: f64| {
            let w = Vec3::new(x, y, 0.0);
            let mut d = Dirs::none();
            d.arc(fmath::atan2(w.dot(e2), w.dot(e1)), 0.0);
            d
        };
        let region = PoleRegion {
            sides: &read.sides,
            ends: &read.ends,
            fan: &read.dirs,
            off: 0.0,
            reach: 0.5 + read.gap,
        };
        let (inner, r) = (0.05, 0.3);
        // the bending side's edge: its line's arcs, at most `sec θ` over their chords
        let Some(k) = region.path(&dirs(x.x, x.y), 2.0 * band, inner, r) else {
            panic!("the bending line's arcs are bounded")
        };
        assert!(k > 1.0, "{k}");
        // the bound holds for the parabola's arcs within the reach: from the pole to where
        // its plane distance is the reach (`λ` about 0.247), arc over chord
        let (l1, steps) = (0.24, 4096);
        let arc: f64 = (0..steps)
            .map(|i| {
                let l = l1 * (f64::from(i) + 0.5) / f64::from(steps);
                2.0 * (1.0 + l * l).sqrt() * l1 / f64::from(steps)
            })
            .sum();
        assert!(arc / on(l1).to_vec().length() <= k, "{arc} {k}");
        // a cone meeting both lines' directions, the two arcs within a turn together: an
        // excursion cannot pass round the outside from one line to the other, so each ends on
        // the line it left, the larger bound of the two lines
        let mut both = dirs(x.x, x.y);
        both.arc(fmath::atan2(e2.y, e1.y), 0.0);
        let two = region.path(&both, 2.0 * band, inner, r);
        assert!(two.is_some_and(|b| b >= k), "{two:?}");
        // a cone so wide that with the fan it spans a turn, or a segment reaching `A'`: an
        // excursion from one line to the other is replaced through the pole, at most the
        // larger `sec θ` over `sin(γ / 2)`, `γ` about a right angle between the lines
        let mut wide = dirs(x.x, x.y);
        wide.arc(fmath::atan2(e2.y, e1.y), 5.5);
        let pole = region.path(&wide, 2.0 * band, inner, r);
        assert!(
            pole.is_some_and(|b| b >= k * core::f64::consts::SQRT_2),
            "{pole:?}"
        );
        assert_eq!(region.path(&dirs(1.0, 1.0), inner, inner, r), pole);
        // the fan's middle, far from both lines: the segment itself
        assert_eq!(
            region.path(&dirs(1.0, 1.0), 2.0 * band, inner, r),
            Some(1.0)
        );
        // past the reach read: refused
        assert!(
            region
                .path(&dirs(1.0, 1.0), 2.0 * band, inner, 0.5)
                .is_none()
        );
        // two lines whose directions are not kept apart: no path through the pole
        let line = EndLine {
            dirs: dirs(1.0, 0.0),
            sec: Some(1.0),
        };
        let one = [Some(line.clone()), Some(line)];
        let narrow = PoleRegion {
            ends: &one,
            ..region
        };
        assert!(narrow.through_pole().is_none());
    }

    /// Row `PF2998` (cone-review-1): a pole face's term with a face gap `fg > 0` read on a
    /// path through the pole (`k` well above 1). The band point and the trim point are face
    /// points within `fg` of `M`'s at equal parameters, so the segment between `M`'s points is
    /// up to `band + t + 2 fg` long; read on the path, `M`'s height changes by up to `k G` times
    /// that, and the two face points sit `fg` off `M` along `n` each. The worst case of that
    /// argument, `t + k G (band + t + 2 fg) + 2 fg`, is within the term; a face-gap part not
    /// scaled by the path, `2 fg (1 + G)`, is not.
    #[test]
    fn a_pole_face_s_gap_is_read_on_the_path() {
        let o = ([0.0, 0.0, 0.0], 1.0);
        let (surf, p) = bezier(&[
            [o, ([1.0, 0.0, 0.0], 1.0), ([2.0, -1.0, 0.0], 1.0)],
            [o, ([1.0, 1.0, 0.0], 1.0), ([1.5, 1.5, 0.0], 1.0)],
            [o, ([0.0, 1.0, 0.0], 1.0), ([0.0, 2.0, 0.0], 1.0)],
        ]);
        let Some(read) = pole_read(&surf, &p, None, 0.5, &mut Budget::unlimited(), &Stop::new())
        else {
            panic!("the fan is read about its pole")
        };
        let [e1, e2, _] = p.frame().map(|[x, y, z]| Vec3::new(x, y, z));
        let region = PoleRegion {
            sides: &read.sides,
            ends: &read.ends,
            fan: &read.dirs,
            off: 0.0,
            reach: 0.5 + read.gap,
        };
        let (inner, r) = (0.05, 0.3);
        let (band, t, fg, slope) = (1e-3_f64, 4e-4_f64, 2e-4_f64, 3.0_f64);
        // a cone wide enough with the fan to span a turn: the path goes through the pole
        // (from a point on the bending line, as in the test above)
        let w = Vec3::new(0.4, -0.04, 0.0);
        let mut wide = Dirs::none();
        wide.arc(fmath::atan2(w.dot(e2), w.dot(e1)), 0.0);
        wide.arc(fmath::atan2(e2.y, e1.y), 5.5);
        let Some(k) = region.path(&wide, segment(band, fg), inner, r) else {
            panic!("a path through the pole is proved")
        };
        assert!(k > core::f64::consts::SQRT_2, "{k}");
        let g = (slope * slope - 1.0).sqrt();
        let worst = t + k * g * (band + t + 2.0 * fg) + 2.0 * fg;
        let term = face_term(t, band, k, slope, fg);
        assert!(term >= worst, "{term} {worst}");
        // the face-gap part not scaled by the path falls short of the worst case
        let unscaled = t + (band + t) * k * g + 2.0 * fg * (1.0 + g);
        assert!(
            unscaled * (1.0 + 8.0 * f64::EPSILON) < worst,
            "{unscaled} {worst}"
        );
        // with no face gap the two agree: the fix moves nothing there
        assert_eq!(
            face_term(t, band, k, slope, 0.0),
            (t + (band + t) * k * g) * (1.0 + 8.0 * f64::EPSILON)
        );
    }

    /// Row `PF2654`: the octant's pole read by the band route alone (the face past the run
    /// proved past in space, no seam), its run's end proved past the reach in the plane on
    /// every along line, so the level-set argument makes `M` a graph there; the same end line
    /// is not past a reach wider than the octant's radius.
    #[test]
    fn a_band_read_pole_face_s_run_ends_past_its_reach_in_the_plane() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let (surf, p) = bezier(&[
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([1.0, 0.0, 1.0], c),
                ([1.0, 0.0, 0.0], 1.0),
            ],
            [
                ([0.0, 0.0, 1.0], c),
                ([1.0, 1.0, 1.0], c * c),
                ([1.0, 1.0, 0.0], c),
            ],
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([0.0, 1.0, 1.0], c),
                ([0.0, 1.0, 0.0], 1.0),
            ],
        ]);
        let Some(read) = pole_read_by(
            &surf,
            &p,
            None,
            0.05,
            false,
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the octant's pole is read by the band route")
        };
        assert!(read.delta == 0.0 && read.gap == 0.0, "{read:?}");
        let (b0, b1) = p.band();
        let high = p.end() == b1;
        let quarter = if high {
            b1 - 0.25 * (b1 - b0)
        } else {
            b0 + 0.25 * (b1 - b0)
        };
        let dom = p.factor().domain();
        let along = match p.across() {
            ParamAxis::U => Ivl::new(dom.y_min(), dom.y_max()),
            ParamAxis::V => Ivl::new(dom.x_min(), dom.x_max()),
        };
        // a quarter of the way across the octant is at least sin(pi / 8) > 0.38 from the pole
        assert!(run_end_past(
            &p,
            along,
            quarter,
            high,
            0.05,
            &mut Budget::unlimited(),
            &Stop::new()
        ));
        assert!(!run_end_past(
            &p,
            along,
            quarter,
            high,
            1.5,
            &mut Budget::unlimited(),
            &Stop::new()
        ));
    }

    /// Row `PF2654`: a pole face that folds over itself in the plane within the reach. The
    /// along lines in the middle are short in the plane and rise out of the ball, while the
    /// first line winds forward (its `λ²` term turned 120 degrees on the fan) across the last,
    /// a straight line at 70 degrees: two points of the face within the reach project to one
    /// point, and the face past the run `[0, 1/4]` lies past the reach in space. The run's end
    /// is not past the reach in the plane, so the band route does not read it, nor does the
    /// chart route (the middle lines never leave the reach in the plane): the corner stays
    /// open. (Main's band route refused it too, its enclosures over the wound run being too
    /// wide to keep `m~ . n` from zero; the next test is one main read.)
    #[test]
    fn a_pole_face_folded_over_itself_in_the_plane_is_not_read() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        // along `u`, seven rows of `[A, B, C]` across `v`: `M = 2 v (1 - v) B(u) + v² C(u)`
        let dir = |deg: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            [c, s]
        };
        let turned = dir(120.0);
        let wind = |a: f64| {
            let [x, y] = dir(a);
            let [tc, ts] = turned;
            [20.0 * (x * tc - y * ts), 20.0 * (x * ts + y * tc), 0.0]
        };
        let row = |a: f64, kind: u8| -> [[f64; 3]; 3] {
            let [x, y] = dir(a);
            match kind {
                // winding: the `λ²` term 20 times as long, turned 120 degrees
                0 => [[0.0; 3], [x, y, 0.0], wind(a)],
                // the middle: short in the plane, rising
                1 => [[0.0; 3], [1e-3 * x, 1e-3 * y, 0.0], [0.0, 0.0, 20.0]],
                // straight
                _ => [[0.0; 3], [x, y, 0.0], [2.0 * x, 2.0 * y, 0.0]],
            }
        };
        let rows = [
            row(0.0, 0),
            row(5.0, 0),
            row(10.0, 0),
            row(40.0, 1),
            row(50.0, 1),
            row(60.0, 2),
            row(70.0, 2),
        ];
        let pts: Vec<[f64; 3]> = rows.iter().flatten().copied().collect();
        let s = (|| {
            NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0]).ok()?,
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?,
                Net::new(7, 3, pts).ok()?,
                None,
            )
            .ok()
        })();
        let Some(s) = s else {
            panic!("the net is made")
        };
        let mut poles = s.pole_factors();
        assert_eq!(poles.len(), 1, "one pole");
        let p = poles.remove(0);
        let surf = Surface::Nurbs(std::sync::Arc::new(s));
        let at = |u: f64, v: f64| surf.point(Point2::new(u, v));
        // The fold: the first line's direction passes 70 degrees (bisected), where the last
        // line, `2 v` along 70 degrees, has a point at the same plane distance.
        let angle = |v: f64| {
            let q = at(0.0, v);
            fmath::atan2(q.y, q.x).to_degrees()
        };
        let (mut lo, mut hi) = (0.05, 0.25);
        assert!(angle(lo) < 70.0 && angle(hi) > 70.0);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if angle(mid) < 70.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let first = at(0.0, lo);
        let rho = fmath::hypot(first.x, first.y);
        let last = at(1.0, 0.5 * rho);
        let reach = 0.3;
        assert!(
            fmath::hypot(first.x - last.x, first.y - last.y) < 1e-9,
            "{first:?} {last:?}"
        );
        assert!(
            (first - Point3::ORIGIN).length() < reach && (last - Point3::ORIGIN).length() < reach
        );
        assert!(
            pole_read_by(
                &surf,
                &p,
                None,
                reach,
                false,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .is_none()
        );
        assert!(
            pole_read(
                &surf,
                &p,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .is_none()
        );
    }

    /// Row `PF2654`: a steep bowl over a quarter-turn fan whose middle along line is pinched
    /// to a hundredth in the plane, `M = 2 v B(u) + v² (2 B(u) + 200 n)`. Its middle line
    /// ends about 0.47 from the pole in the plane, inside a reach of 0.5, while every line
    /// past `v = 1/16` lies past the reach in space (it rises by `200 v²`). The band route
    /// read it before this row: the run's level sets `{ρ = ρ0}` for `ρ0` past the middle
    /// line's end are then two arcs, which nothing proved apart in direction. Now the run's
    /// end must be past the reach in the plane, no run is, and the face is not read (the
    /// chart route also refuses: the middle line's far end is within the reach).
    #[test]
    fn a_pole_face_whose_middle_line_stays_within_the_reach_in_the_plane_is_not_read() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let row = |deg: f64, s: f64| -> [[f64; 3]; 3] {
            let (y, x) = fmath::sin_cos(deg.to_radians());
            [
                [0.0; 3],
                [s * x, s * y, 0.0],
                [2.0 * s * x, 2.0 * s * y, 200.0],
            ]
        };
        let rows = [
            row(0.0, 1.0),
            row(20.0, 1.0),
            row(45.0, 0.01),
            row(70.0, 1.0),
            row(90.0, 1.0),
        ];
        let pts: Vec<[f64; 3]> = rows.iter().flatten().copied().collect();
        let third = 1.0 / 3.0;
        let s = (|| {
            NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, third, 2.0 * third, 1.0, 1.0, 1.0]).ok()?,
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?,
                Net::new(5, 3, pts).ok()?,
                None,
            )
            .ok()
        })();
        let Some(s) = s else {
            panic!("the net is made")
        };
        let mut poles = s.pole_factors();
        assert_eq!(poles.len(), 1, "one pole");
        let p = poles.remove(0);
        let surf = Surface::Nurbs(std::sync::Arc::new(s));
        // the middle line's far end is within the reach in the plane
        let mid = surf.point(Point2::new(0.5, 1.0));
        assert!(fmath::hypot(mid.x, mid.y) < 0.5, "{mid:?}");
        assert!(
            pole_read_by(
                &surf,
                &p,
                None,
                0.5,
                false,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .is_none()
        );
        assert!(pole_read(&surf, &p, None, 0.5, &mut Budget::unlimited(), &Stop::new()).is_none());
        // a reach the middle line leaves in the plane is read on the band route
        assert!(
            pole_read_by(
                &surf,
                &p,
                None,
                0.3,
                false,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .is_some()
        );
    }

    /// Row `PF2643`: a bin widened by the seam's straddle takes the hull of its neighbours
    /// within the angle, and a bin with no point takes its neighbours' (no bin is lost).
    #[test]
    fn a_straddled_bin_holds_its_neighbours_within_the_angle() {
        let mut bins = vec![None; BINS];
        if let Some(b) = bins.get_mut(5) {
            *b = Some(Ivl::new(1.0, 2.0));
        }
        if let Some(b) = bins.get_mut(6) {
            *b = Some(Ivl::new(-1.0, 0.5));
        }
        #[allow(clippy::cast_precision_loss)]
        let step = core::f64::consts::TAU / BINS as f64;
        let w = straddle(&bins, 0.5 * step);
        assert_eq!(w.get(5).copied().flatten(), Some(Ivl::new(-1.0, 2.0)));
        assert_eq!(w.get(4).copied().flatten(), Some(Ivl::new(1.0, 2.0)));
        assert_eq!(w.get(7).copied().flatten(), Some(Ivl::new(-1.0, 0.5)));
        assert_eq!(w.get(8).copied().flatten(), None);
        assert_eq!(straddle(&bins, 0.0), bins);
    }

    /// Row `PF2382` (review condition 7): the unit sphere's octant against the plane `z = 1`
    /// tangent at its pole, both expanded about the pole. The plane's height over the pole's
    /// plane is zero, the octant's `ρ² / (1 + sqrt(1 - ρ²))` (signed by `n`), so `D`'s second
    /// derivative along every ray is `1 / sqrt(1 - ρ²)` in `[1, 1.0013]` within 0.05: every bin the
    /// fan reaches holds that and is kept from zero, `D_0` and `|grad D|` are rounding only,
    /// and the bins the fan misses read nothing. With the plane's foot moved off the pole by
    /// `δ = 1e-6` along the plane, `D_0` and `|grad D|` grow by its terms, no more.
    #[test]
    fn a_pole_face_tangent_to_a_plane_is_expanded_about_its_pole() {
        use scx_num::frame::Frame;
        use scx_surface::Plane;
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let (surf, p) = bezier(&[
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([1.0, 0.0, 1.0], c),
                ([1.0, 0.0, 0.0], 1.0),
            ],
            [
                ([0.0, 0.0, 1.0], c),
                ([1.0, 1.0, 1.0], c * c),
                ([1.0, 1.0, 0.0], c),
            ],
            [
                ([0.0, 0.0, 1.0], 1.0),
                ([0.0, 1.0, 1.0], c),
                ([0.0, 1.0, 0.0], 1.0),
            ],
        ]);
        let Some(read) = pole_read(
            &surf,
            &p,
            None,
            0.05,
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the octant's pole is read")
        };
        let Some(f) = Frame::new(
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ) else {
            panic!("a frame")
        };
        let plane = Surface::Plane(Plane::new(f));
        let [e1, e2, n] = p.frame().map(|[x, y, z]| Vec3::new(x, y, z));
        let v = Point3::new(0.0, 0.0, 1.0);
        let Some(t) = pole_tangent(
            &read,
            &p,
            (&plane, None, Point2::new(0.0, 0.0)),
            [e1, e2, n],
            v,
            0.04,
            true,
        ) else {
            panic!("the plane is read about the pole")
        };
        assert!(
            t.d0 < 1e-12 && t.g < 1e-12 && t.off < 1e-15,
            "{} {} {}",
            t.d0,
            t.g,
            t.off
        );
        let mut held = 0;
        for (q, d) in t.q.iter().zip(&read.dirs.0) {
            assert_eq!(q.is_some(), *d);
            if let Some(q) = q {
                held += 1;
                // the pole face is first: D = h_pole - h_plane, the octant's height along
                // the pole's `n` (the patch's own normal side) `-n_z (1 - z)`, so its q is
                // `-n_z / sqrt(1 - ρ²)`: kept from zero, and holding the truth
                let s = -n.z;
                assert!(q.lo > 0.0 || q.hi < 0.0, "{q:?}");
                let (lo, hi) = if s > 0.0 {
                    (1.0, 1.0013)
                } else {
                    (-1.0013, -1.0)
                };
                assert!(q.lo <= hi && lo <= q.hi, "{q:?}");
            }
        }
        assert!((BINS / 4..BINS).contains(&held), "{held}");
        // the plane's foot off the pole by 1e-6 along it: D_0 and the slope take its terms
        let Some(t) = pole_tangent(
            &read,
            &p,
            (&plane, None, Point2::new(1e-6, 0.0)),
            [e1, e2, n],
            v,
            0.04,
            true,
        ) else {
            panic!("the plane is read about the pole")
        };
        assert!(t.d0 < 1e-12 && t.g < 1e-12, "{} {}", t.d0, t.g);
    }

    /// Row `PF2382` (review condition 8): a pole whose leaving directions sum to zero at one
    /// point along the side (`P(1/4) = 0`, the fan planar and turning, so the pole is
    /// factored) has no reading over the cells about that point, and the whole read is
    /// refused: [`local`] then leaves the corner open, never reads the rest alone.
    #[test]
    fn a_pole_whose_leaving_direction_vanishes_is_not_read() {
        let l0 = [1.0, 0.0, 0.0];
        let l2 = [0.0, 1.0, 0.0];
        // `P(u) = (1-u)² l0 + 2u(1-u) l1 + u² l2` is zero at `u = 1/4`
        let l1 = [-1.5, -1.0 / 6.0, 0.0];
        let row = |l: [f64; 3]| {
            [
                ([0.0, 0.0, 0.0], 1.0),
                (l, 1.0),
                ([2.0 * l[0], 2.0 * l[1], 1.0], 1.0),
            ]
        };
        let (surf, p) = bezier(&[row(l0), row(l1), row(l2)]);
        assert!(
            pole_read(
                &surf,
                &p,
                None,
                1e-3,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .is_none()
        );
        // the cells away from it are read: the refusal is the vanishing direction's
        let away = Extent2d::from_bounds(0.5, 0.0, 1.0, 1.0);
        let away = away.map(|b| match p.across() {
            ParamAxis::V => b,
            ParamAxis::U => Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap_or(b),
        });
        assert!(
            pole_read(
                &surf,
                &p,
                away,
                1e-3,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .is_some()
        );
    }

    /// A wall of the tangent-tip loft (row `PF2624`): degree 1 along `u` between the sides
    /// from `a` and `b` (corners of the square at z = 0) and degree 2 in `v`, a quarter
    /// ellipse from the corner up to `(corner, 30)` and in to the apex `(0, 0, 30)`, weights
    /// `1, sqrt(1/2), 1`; the side `v = 1` collapsed to the apex. `lift` moves the apex row's
    /// two points, from `a`'s and from `b`'s, up.
    fn wall(a: [f64; 2], b: [f64; 2], lift: [f64; 2]) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let row = |p: [f64; 2], lift: f64| {
            [
                [p[0], p[1], 0.0],
                [p[0], p[1], 30.0],
                [0.0, 0.0, 30.0 + lift],
            ]
        };
        let pts = row(a, lift[0]).into_iter().chain(row(b, lift[1])).collect();
        let s = (|| {
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?,
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?,
                Net::new(2, 3, pts).ok()?,
                Some(Net::new(2, 3, vec![1.0, c, 1.0, 1.0, c, 1.0]).ok()?),
            )
            .ok()
        })();
        let Some(s) = s else {
            panic!("the wall is made")
        };
        Surface::Nurbs(std::sync::Arc::new(s))
    }

    /// The wall from `a` to `b` of [`wall`] with its parameters swapped: degree 2 in `u` up
    /// to the apex (the side `u = 1` collapsed), degree 1 in `v` from `a` to `b`. Its
    /// `S_u x S_v` is the [`wall`]'s turned: `transposed(b, a)` has `wall(a, b)`'s normal.
    fn transposed(a: [f64; 2], b: [f64; 2]) -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let col = |p: [f64; 2]| [[p[0], p[1], 0.0], [p[0], p[1], 30.0], [0.0, 0.0, 30.0]];
        let (ca, cb) = (col(a), col(b));
        let pts = (0..3).flat_map(|i| [ca[i], cb[i]]).collect();
        let s = (|| {
            NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?,
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?,
                Net::new(3, 2, pts).ok()?,
                Some(Net::new(3, 2, vec![1.0, 1.0, c, c, 1.0, 1.0]).ok()?),
            )
            .ok()
        })();
        let Some(s) = s else {
            panic!("the wall is made")
        };
        Surface::Nurbs(std::sync::Arc::new(s))
    }

    /// The four walls of the tangent-tip loft, counter-clockwise from the side at y = -10.
    fn walls() -> [Surface; 4] {
        let k = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
        [0, 1, 2, 3].map(|i| wall(k[i], k[(i + 1) % 4], [0.0; 2]))
    }

    /// The bin of the direction `(x, y)` in the plane.
    fn bin_of(x: f64, y: f64) -> usize {
        let tau = core::f64::consts::TAU;
        #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
        let i = (fmath::atan2(y, x).rem_euclid(tau) / (tau / BINS as f64)) as usize;
        i.min(BINS - 1)
    }

    /// Row `PF2624` (two faces collapsed to the vertex): two walls of the tangent-tip loft,
    /// the second factored about the first's axis, read over one frame, against a seeded
    /// sample of the walls' own points within the reach: every point's height over the
    /// plane lies within its bin's `c ρ² ± lean ρ ± gap` on its face, and on the crease the
    /// adjacent walls share (where `D = 0`) within the expansion's `q ρ² / 2 ± (g ρ + D_0)`.
    /// Opposite walls share no bin: the expansion reads nothing for them.
    #[test]
    fn two_walls_collapsed_to_one_apex_are_expanded_about_it_together() {
        use scx_num::hash::Rng;
        let w = walls();
        let foot = Point2::new(0.5, 1.0);
        let Some(pa) = pole_at_foot(&w[0], foot) else {
            panic!("the first wall's pole")
        };
        let [e1, e2, n] = pa.frame().map(|[x, y, z]| Vec3::new(x, y, z));
        let apex = Point3::new(0.0, 0.0, 30.0);
        assert_eq!(pa.apex(), [0.0, 0.0, 30.0]);
        let reach = 0.5;
        let Some(ra) = pole_read(
            &w[0],
            &pa,
            None,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        ) else {
            panic!("the first wall is read")
        };
        for (other, shares) in [(1, true), (3, true), (2, false)] {
            let Some(pb) = second_pole(&w[other], foot, &pa) else {
                panic!("wall {other} is factored in the first's frame")
            };
            let Some(rb) = pole_read(
                &w[other],
                &pb,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            ) else {
                panic!("wall {other} is read")
            };
            let Some((t, _)) = pole_pair([&ra, &rb], Some(&pa), apex) else {
                panic!("the pair is expanded")
            };
            assert!(
                t.d0 < 1e-9 && t.g < 1e-9 && t.off < 1e-9,
                "{} {} {}",
                t.d0,
                t.g,
                t.off
            );
            let common = t.q.iter().filter(|q| q.is_some()).count();
            assert_eq!(common > 0, shares, "wall {other}: {common} common bins");
            // each face's points against its own reading
            let mut rng = Rng::new(2624);
            for (s, read) in [(&w[0], &ra), (&w[other], &rb)] {
                let mut seen = 0;
                for _ in 0..4000 {
                    let uv = Point2::new(rng.next_f64(), 1.0 - 0.02 * rng.next_f64());
                    let d = s.point(uv) - apex;
                    let (x, y, h) = (d.dot(e1), d.dot(e2), d.dot(n));
                    let rho = fmath::hypot(x, y);
                    if !(rho > 0.0 && d.length() < reach) {
                        continue;
                    }
                    seen += 1;
                    let Some(c) = read.bins[bin_of(x, y)] else {
                        panic!("a point in a bin the reading misses: {x} {y}")
                    };
                    let slack = read.lean * rho + read.gap + 1e-12 * (1.0 + 30.0);
                    assert!(
                        c.lo * rho * rho - slack <= h && h <= c.hi * rho * rho + slack,
                        "h {h} at rho {rho} against {c:?}"
                    );
                }
                assert!(seen > 1000, "{seen}");
            }
            // the shared crease: both faces there, D = 0
            if shares {
                let u = if other == 1 { 1.0 } else { 0.0 };
                for k in 1..200 {
                    let v = 1.0 - 0.0001 * f64::from(k);
                    let d = w[0].point(Point2::new(u, v)) - apex;
                    let (x, y) = (d.dot(e1), d.dot(e2));
                    let rho = fmath::hypot(x, y);
                    if d.length() >= reach {
                        break;
                    }
                    let Some(q) = t.q[bin_of(x, y)] else {
                        panic!("the crease's bin is not common")
                    };
                    let slack = t.d0 + t.g * rho + 1e-12 * 31.0;
                    assert!(
                        0.5 * q.lo * rho * rho - slack <= 0.0
                            && 0.0 <= 0.5 * q.hi * rho * rho + slack,
                        "q {q:?} at rho {rho}"
                    );
                }
            }
        }
        // The same wall 1 with its pole across `u` (normals `S_u x S_v` whichever axis is
        // across): factored in the first's frame, read and expanded as across `v`.
        let side_u = transposed([10.0, 10.0], [10.0, -10.0]);
        let foot_u = Point2::new(1.0, 0.5);
        let (Some(pv), Some(pu)) = (
            second_pole(&w[1], foot, &pa),
            second_pole(&side_u, foot_u, &pa),
        ) else {
            panic!("wall 1 across either axis is factored in the first's frame")
        };
        assert!(pv.across() == ParamAxis::V && pu.across() == ParamAxis::U);
        let (Some(rv), Some(ru)) = (
            pole_read(
                &w[1],
                &pv,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
            pole_read(
                &side_u,
                &pu,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
        ) else {
            panic!("wall 1 across either axis is read")
        };
        let (Some((tv, _)), Some((tu, _))) = (
            pole_pair([&ra, &rv], Some(&pa), apex),
            pole_pair([&ra, &ru], Some(&pa), apex),
        ) else {
            panic!("the pairs are expanded")
        };
        for (x, y) in tv.q.iter().zip(&tu.q) {
            assert_eq!(x.is_some(), y.is_some());
            if let (Some(x), Some(y)) = (x, y) {
                // one surface in two parametrisations: the enclosures overlap
                assert!(x.lo <= y.hi && y.lo <= x.hi, "{x:?} {y:?}");
            }
        }
    }

    /// Row `PF2624`: two pole faces are read together only where the second's frame is the
    /// first's bit for bit. A wall run the other way along `u` has its normal, so its frame,
    /// turned against the first's: the corner is open, as before. A wall whose apex row is
    /// lifted by 1e-9 has another pole: read about the first's, its gap carrying the move (row
    /// `PF2850`; it was open).
    #[test]
    fn pole_faces_with_turned_frames_are_not_read_together_and_other_apexes_are_moved() {
        let w = walls();
        let foot = Point2::new(0.5, 1.0);
        let Some(pa) = pole_at_foot(&w[0], foot) else {
            panic!("the first wall's pole")
        };
        assert!(second_pole(&w[1], foot, &pa).is_some());
        let lifted = wall([10.0, -10.0], [10.0, 10.0], [1e-9; 2]);
        assert!(
            pole_at_foot(&lifted, foot).is_some(),
            "the lifted wall has a pole"
        );
        // Row `PF2850`: a pole elsewhere is read about the first's, the move in its gap.
        let Some(moved) = second_pole(&lifted, foot, &pa) else {
            panic!("the lifted wall is read about the first's pole")
        };
        assert_eq!(moved.apex(), pa.apex());
        let (Some(g0), Some(g1)) = (
            pole_at_foot_about(&lifted, foot, Some(pa.frame())).and_then(|p| p.face_gap()),
            moved.face_gap(),
        ) else {
            panic!("the gaps")
        };
        assert!(g1 >= g0 + 1e-9, "{g0:e} {g1:e}");
        let turned = wall([10.0, 10.0], [10.0, -10.0], [0.0; 2]);
        assert!(
            pole_at_foot(&turned, foot).is_some(),
            "the turned wall has a pole"
        );
        assert!(second_pole(&turned, foot, &pa).is_none());
        // across `u`, with the turned normal: open too
        let turned_u = transposed([10.0, -10.0], [10.0, 10.0]);
        let foot_u = Point2::new(1.0, 0.5);
        assert!(
            pole_at_foot(&turned_u, foot_u).is_some(),
            "the wall across u has a pole"
        );
        assert!(second_pole(&turned_u, foot_u, &pa).is_none());
    }

    /// Row `PF2624`, review fix 1 (ruled 12-10: the gap carried, not refused): a face's gap
    /// widens the pair's `D_0` and `|grad D|` by its radial terms, takes each bin's `c` over
    /// its neighbours (the bin straddle), and sets the least inner disc past which that holds;
    /// a gap too big for a bin leaves the corner open. A wall whose apex row's second point is
    /// 1e-13 above the first (within the pole's tolerance, so a pole at the first wall's apex
    /// in its frame) has a gap of about 1e-13, the loft's own walls one of about 1e-15 (their
    /// stored points' rounding).
    #[test]
    fn a_pole_pair_s_gap_widens_its_expansion_and_its_least_inner_disc() {
        let w = walls();
        let foot = Point2::new(0.5, 1.0);
        let Some(pa) = pole_at_foot(&w[0], foot) else {
            panic!("the first wall's pole")
        };
        let Some(pb) = second_pole(&w[1], foot, &pa) else {
            panic!("the second wall's pole")
        };
        let nudged = wall([10.0, -10.0], [10.0, 10.0], [0.0, 1e-13]);
        let Some(pn) = second_pole(&nudged, foot, &pa) else {
            panic!("the nudged wall has a pole in the first's frame")
        };
        let (Some(ga), Some(gn)) = (pa.face_gap(), pn.face_gap()) else {
            panic!("the gaps")
        };
        assert!(ga > 0.0 && ga < 1e-14 && gn > 1e-14, "{ga:e} {gn:e}");
        let reach = 0.5;
        let (Some(ra), Some(rb), Some(rn)) = (
            pole_read(
                &w[0],
                &pa,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
            pole_read(
                &w[1],
                &pb,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
            pole_read(
                &nudged,
                &pn,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
        ) else {
            panic!("the walls are read")
        };
        let apex = Point3::new(0.0, 0.0, 30.0);
        let (Some((t, st)), Some((tn, sn))) = (
            pole_pair([&ra, &rb], Some(&pa), apex),
            pole_pair([&ra, &rn], Some(&pa), apex),
        ) else {
            panic!("both pairs are expanded")
        };
        // the radial terms: D_0 >= the gaps, |grad D| >= the leans plus 2 k gap
        assert!(
            tn.d0 >= ra.gap + rn.gap && tn.d0 > t.d0,
            "{} {}",
            tn.d0,
            t.d0
        );
        let radial = ra.lean + rn.lean + 2.0 * (ra.kmax * ra.gap + rn.kmax * rn.gap);
        assert!(tn.g >= radial && tn.g > t.g, "{} {}", tn.g, t.g);
        // the straddle: each bin's q holds its neighbours' unwidened ones, and the least
        // inner disc is past gap / sin(bin)
        #[allow(clippy::cast_precision_loss)]
        let step = core::f64::consts::TAU / BINS as f64;
        assert!(st >= ra.gap / fmath::sin(step) && sn >= rn.gap / fmath::sin(step));
        assert!(sn > st, "{sn:e} {st:e}");
        let two = Ivl::from(2.0);
        for (i, q) in tn.q.iter().enumerate() {
            let Some(q) = *q else { continue };
            for j in [(i + BINS - 1) % BINS, i, (i + 1) % BINS] {
                if let (Some(ca), Some(cn)) = (ra.bins[j], rn.bins[j]) {
                    let own = two * (ca - cn);
                    assert!(q.lo <= own.lo && own.hi <= q.hi, "bin {i} from {j}");
                }
            }
        }
        // A gap too big for a bin: past no inner disc the reach allows.
        let mut wide = rn.clone();
        wide.gap = 0.2;
        let Some((_, sw)) = pole_pair([&ra, &wide], Some(&pa), apex) else {
            panic!("the wide pair is expanded")
        };
        assert!(sw > reach, "{sw}");
    }

    /// Row `PF2624`, review fix 4: a first face whose own factor was turned to its surface's
    /// normal (frame `[e1, -e2, -n]`, `e1` built from the unturned `n`) is matched too, the
    /// second factored in that whole frame. The wall at x = 10 with its pole across `u` has
    /// its widest pair's normal against its surface's, so its own factor is turned; built
    /// from its `n` alone, `e1` would be the other way and no wall would match it.
    #[test]
    fn a_turned_first_frame_is_matched_whole() {
        let w = walls();
        let foot = Point2::new(0.5, 1.0);
        let Some(pa) = pole_at_foot(&w[0], foot) else {
            panic!("the first wall's pole")
        };
        let side_u = transposed([10.0, 10.0], [10.0, -10.0]);
        let foot_u = Point2::new(1.0, 0.5);
        let Some(pu) = pole_at_foot(&side_u, foot_u) else {
            panic!("the wall across u has a pole")
        };
        let ([e1u, _, nu], [e1a, _, na]) = (pu.frame(), pa.frame());
        let dot = nu.iter().zip(na).map(|(x, y)| x * y).sum::<f64>();
        assert!(dot > 0.999, "one normal side: {nu:?} {na:?}");
        assert!(e1u != e1a, "the first factor is turned: {e1u:?} {e1a:?}");
        for other in [0, 2] {
            let Some(pb) = second_pole(&w[other], foot, &pu) else {
                panic!("wall {other} is factored in the turned frame")
            };
            assert!(pb.frame() == pu.frame() && pb.apex() == pu.apex());
        }
        // the turned wall against the first stays open
        let turned = wall([10.0, 10.0], [10.0, -10.0], [0.0; 2]);
        assert!(second_pole(&turned, foot, &pu).is_none());
    }

    /// Row `PF2624`, review re-check: [`local`] on two opposite walls of the tangent-tip loft
    /// (the committed SolidCraft body) goes through the straddle filter. The walls' gaps
    /// (their stored points' rounding) set the least inner disc the neighbouring bins hold
    /// past; with an allowance twice that the corner is a ball, with half of it the corner is
    /// open (nothing proved within it), and with one under the apexes' offset it is tangent
    /// as before.
    #[test]
    fn a_pole_pair_s_corner_is_open_within_its_least_inner_disc() {
        use scx_brep::Document;
        let doc = Document::default();
        let Ok(body) = scx_record::read_text(
            include_str!("../../tests/data/loft_tangent_tip.scx.txt"),
            &doc,
            scx_record::Limits::default(),
        ) else {
            panic!("the loft is read")
        };
        let Some(apex) = body
            .vertices()
            .find(|v| v.point().z > 29.0)
            .map(scx_brep::Vertex::id)
        else {
            panic!("the apex")
        };
        let walls: Vec<Face<'_>> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .collect();
        let (Some(&a), Some(&b)) = (walls.first(), walls.get(2)) else {
            panic!("four walls")
        };
        // the straddle radius from the walls' own reads
        let foot = Point2::new(0.5, 1.0);
        let Some(pa) = pole_at_foot(a.surface(), foot) else {
            panic!("the first wall's pole")
        };
        let Some(pb) = second_pole(b.surface(), foot, &pa) else {
            panic!("the opposite wall's pole in the first's frame")
        };
        let (Some(ra), Some(rb)) = (
            pole_read(
                a.surface(),
                &pa,
                None,
                0.5,
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
            pole_read(
                b.surface(),
                &pb,
                None,
                0.5,
                &mut Budget::unlimited(),
                &Stop::new(),
            ),
        ) else {
            panic!("both walls are read")
        };
        let at = Point3::new(0.0, 0.0, 30.0);
        let Some((_, straddle)) = pole_pair([&ra, &rb], Some(&pa), at) else {
            panic!("the pair is expanded")
        };
        assert!(straddle > 1e-14 && straddle < 1e-11, "{straddle:e}");
        let (Some(ba), Some(bb)) = (crate::cross::bounds(a), crate::cross::bounds(b)) else {
            panic!("both walls have edges")
        };
        let ask = |allowed: f64| {
            local(
                &body,
                [a, b],
                [a.surface(), b.surface()],
                [&ba, &bb],
                apex,
                0.0,
                allowed,
                1e-4,
                0.0,
                &[],
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        assert!(
            matches!(ask(2.0 * straddle), Local::Ball { .. }),
            "{:?}",
            ask(2.0 * straddle)
        );
        assert!(
            matches!(ask(0.5 * straddle), Local::Open),
            "{:?}",
            ask(0.5 * straddle)
        );
        assert!(
            matches!(ask(1e-15), Local::Tangent { .. }),
            "{:?}",
            ask(1e-15)
        );
    }

    /// Row `PF5286`: a vanishing run's pieces are proved near a support from their control
    /// points. A flat square of side `2 h` touching a cylinder of radius 10 along its line
    /// `x = 10, y = 0` lies at most `sqrt(100 + h^2) - 10` (about `h^2 / 20`) from it: the
    /// bound holds that and is within four times it (the linear lower bound on the distance from
    /// the axis gives up about `h^2 / 10`); on a plane through it the bound is the
    /// distance (0, then the plane's offset); a cone has no bound read.
    #[test]
    fn a_pieces_distance_to_a_plane_or_a_cylinder_support_is_bounded() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let h = 0.01;
        let k = || match scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]) {
            Ok(k) => k,
            Err(e) => panic!("{e:?}"),
        };
        let pts = vec![
            [10.0, -h, 0.0],
            [10.0, -h, 2.0 * h],
            [10.0, h, 0.0],
            [10.0, h, 2.0 * h],
        ];
        let Ok(net) = Net::new(2, 2, pts) else {
            panic!("a net")
        };
        let Ok(n) = NurbsSurface::new(k(), k(), net, None) else {
            panic!("a patch")
        };
        let Some(hull) = piece_hull(&n, (0.0, 1.0), (0.0, 1.0)) else {
            panic!("the hull")
        };
        let frame = |o: Point3, z: Vec3, x: Vec3| match scx_num::frame::Frame::new(o, z, x) {
            Some(f) => f,
            None => panic!("a frame"),
        };
        let mm = scx_num::units::Length::from_mm;
        let Ok(cyl) = scx_surface::Cylinder::new(
            frame(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
            mm(10.0),
            scx_num::frame::Sense::Forward,
        ) else {
            panic!("a cylinder")
        };
        let truth = (100.0 + h * h).sqrt() - 10.0;
        let got = support_distance(
            &Surface::Cylinder(cyl),
            &hull,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            got.is_some_and(|d| d >= truth && d <= 4.0 * truth + 1e-12),
            "{got:?} {truth:e}"
        );
        for (x, want) in [(10.0, 0.0), (10.001, 0.001)] {
            let pl = scx_surface::Plane::new(frame(
                Point3::new(x, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            ));
            let got = support_distance(
                &Surface::Plane(pl),
                &hull,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert!(
                got.is_some_and(|d| d >= want && d <= want + 1e-12),
                "{got:?}"
            );
        }
        // past a knot line or reversed: no hull
        assert!(piece_hull(&n, (0.5, 0.25), (0.0, 1.0)).is_none());
    }

    /// Row `PF5286`: a piece's distance to a NURBS support is proved over a box of the
    /// support's parameters. The support is the flat square `[-1, 1]^2` at `z = 0` and the
    /// piece the square `[-h, h]^2` tilted to rise from `z = c` to `z = c + 2 h t`: every
    /// point of the piece lies over the support, at most `c + 2 h t` above it, which the
    /// bound holds to rounding; a piece standing half past the support's edge is proved
    /// against that edge, its farthest corner's distance to it, to rounding too.
    #[test]
    fn a_pieces_distance_to_a_nurbs_support_is_proved_where_it_lies_over_it() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let k = || match scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]) {
            Ok(k) => k,
            Err(e) => panic!("{e:?}"),
        };
        let patch = |pts: Vec<[f64; 3]>| {
            let Ok(net) = Net::new(2, 2, pts) else {
                panic!("a net")
            };
            match NurbsSurface::new(k(), k(), net, None) {
                Ok(n) => n,
                Err(e) => panic!("{e:?}"),
            }
        };
        let support = Surface::Nurbs(std::sync::Arc::new(patch(vec![
            [-1.0, -1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
        ])));
        let (h, c, t) = (0.1, 1e-5, 1e-4);
        let piece = |x0: f64| {
            let n = patch(vec![
                [x0 - h, -h, c],
                [x0 - h, h, c],
                [x0 + h, -h, c + 2.0 * h * t],
                [x0 + h, h, c + 2.0 * h * t],
            ]);
            match piece_hull(&n, (0.0, 1.0), (0.0, 1.0)) {
                Some(hl) => hl,
                None => panic!("the hull"),
            }
        };
        let stop = Stop::new();
        let truth = c + 2.0 * h * t;
        let got = support_distance(&support, &piece(0.0), &mut Budget::unlimited(), &stop);
        assert!(
            got.is_some_and(|d| d >= truth && d <= truth + 1e-12),
            "{got:?} {truth:e}"
        );
        // half over the support's edge at x = 1: no point of the support under its far half,
        // so the shadow proves nothing, and the edge does: the farthest point is a far corner,
        // `0.1` past the edge and `c + 2 h t` up, the near corners `0.1` from it and `c` up
        let past = support_distance(&support, &piece(1.0), &mut Budget::unlimited(), &stop);
        let truth = (truth * truth + h * h).sqrt();
        assert!(
            past.is_some_and(|d| d >= truth && d <= truth + 1e-12),
            "{past:?} {truth:e}"
        );
    }

    /// Rows `PF2606`, `PF5286`: the elbow's inner half round (`scx-blend` `elbow_halves`,
    /// tubes of radius 10 mitred at a right bend, the round's radius 1, seams together)
    /// vanishes at the tangent point `V = (0, -10, 0)`. Its run from `V` is proved within the
    /// allowance of its tube on its own net, past the strip `9.6e-5` long PF2606 read as a
    /// touch (its sizing `sqrt(2 rho allowed)`, about 0.0045, the run reaching past that), so
    /// the asks beside `V` are cut and the touch is listed; with an allowance a thousandth of
    /// that the run is shorter, and none is proved against a face that is not a support there.
    #[test]
    fn a_vanishing_round_s_run_is_proved_within_its_tube_past_the_old_reach() {
        use scx_brep::Document;
        let doc = Document::default();
        let Ok(body) = scx_record::decode(
            include_bytes!("../../tests/data/elbow_inner_round.scxr"),
            &doc,
            scx_record::Limits::default(),
        ) else {
            panic!("the elbow is read")
        };
        let v = Point3::new(0.0, -10.0, 0.0);
        let Some(vertex) = body
            .vertices()
            .find(|x| x.point().distance(v) < 1e-9)
            .map(scx_brep::Vertex::id)
        else {
            panic!("the tangent point")
        };
        let (Some(tube), Some(round)) = (
            body.face(scx_brep::FaceId::from_raw(0)),
            body.face(scx_brep::FaceId::from_raw(14)),
        ) else {
            panic!("the tube and the round")
        };
        assert!(vanishes_at(round, vertex));
        let (net, _) = super::super::as_asked(round.surface());
        let stop = Stop::new();
        let run = |allowed: f64| {
            let mut budget = Budget::unlimited();
            vanishing_run(&body, round, tube, &net, allowed, &mut budget, &stop)
        };
        let reach_of = |runs: &[(VertexId, Extent2d)]| {
            let Some((at, hole)) = runs.iter().find(|(x, _)| *x == vertex) else {
                panic!("no run at V: {runs:?}")
            };
            assert_eq!(*at, vertex);
            // the run's far end, as a distance from V on the net's middle line
            let y = 0.5 * (hole.y_min() + hole.y_max());
            [hole.x_min(), hole.x_max()]
                .map(|x| net.point(Point2::new(x, y)).distance(v))
                .into_iter()
                .fold(0.0, f64::max)
        };
        let allowed = 1e-5;
        let far = reach_of(&run(allowed));
        assert!(far > (2.0 * allowed).sqrt(), "{far}");
        let short = reach_of(&run(1e-8));
        assert!(short < far, "{short} {far}");
        // a face of the body that is not one of the round's supports at V: no run
        let other = body
            .faces()
            .find(|f| {
                f.id() != tube.id() && f.id() != round.id() && !supports_at(round, *f, vertex)
            })
            .map(|f| {
                vanishing_run(
                    &body,
                    round,
                    f,
                    &net,
                    allowed,
                    &mut Budget::unlimited(),
                    &stop,
                )
            });
        assert!(other.is_none_or(|r| r.iter().all(|(x, _)| *x != vertex)));
    }

    /// Row PF3136: a pole face read within `fg > 0` of its factor's surface has a mean-value
    /// segment up to `2 fg` longer than the band's, so the seam disc guard takes it: a band
    /// clear of the disc by its own `2 band` but not by `2 band + 2 fg` gives that face no
    /// term, while a regular face (`fg = 0`) beside it still does; with no seam every face
    /// is clear.
    #[test]
    fn a_pole_face_s_gap_keeps_its_band_segment_out_of_the_seam_disc() {
        let (seam, inner, band, fg) = (0.01_f64, 0.0125_f64, 1e-3_f64, 4e-4_f64);
        // `seam + 2 band` = 0.012 < 0.0125 <= `seam + 2 band + 2 fg` = 0.0128
        assert!(clear_of_seam(seam, inner, band, 0.0));
        assert!(!clear_of_seam(seam, inner, band, fg));
        assert_eq!(segment(band, fg), 2.0 * band + 2.0 * fg);
        // the worst segment's far end, `seam + segment`, is what the inner disc must hold
        let far = seam + segment(band, fg);
        assert!(clear_of_seam(seam, far * (1.0 + 1e-9), band, fg));
        assert!(!clear_of_seam(seam, far, band, fg));
        assert!(clear_of_seam(0.0, inner, band, 1.0));
    }
}
