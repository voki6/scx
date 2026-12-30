// Written for solidcorex. Apache-2.0.
//! Faces crossing (research 74 §3.3, tasks `CF3` and `CF4`): under
//! [`Scope::Full`](crate::Scope), two faces of one body whose intersection runs into both
//! further than coincidence.
//!
//! **Which pairs.** Each face's box ([`Face::bounding_box`], grown by its accuracy and the
//! resolution) against the box tree ([`Brep::faces_meeting`]); every pair whose boxes meet
//! is asked once, the lower id first.
//!
//! **The contact classifier first** (74 F8). Each edge the pair shares, with one fin on
//! each, is read by CK3's leaving test ([`fold`]): faces that leave it in directions apart
//! (a crease or a smooth joint) meet along it; a fold whose bends part separates at second
//! order; a fold whose bends tie is [`Undecided::FacesTangent`], and the pair is not
//! searched, unless the closed forms prove the faces one surface ("Tied folds on one
//! surface") or a net shows them parting ("A slow parting at higher order"). A tangent joint (a blend on its support) is so decided from the edge alone.
//! An edge of more fins (a sheet standing on a solid's edge) is read on the pair's own two
//! fins (row `PF1963`): how two faces leave an edge is theirs alone, so a crease or smooth
//! joint there is classified and banded as on a two-fin edge. A pair whose two fins there do
//! not part is searched as before, not taken as tangent (the half-ellipse wall and the sheet
//! slid straight up off its rim, one translational surface parted at that rim: 292 s searched
//! along the whole rim, milliseconds banded).
//!
//! **The intersection** is `scx_ssi::analytic::intersect` over the faces' uv boxes at the
//! pair's coincidence reach `allowed = coincidence_reach_3d(res, acc_a, acc_b, size)` (the
//! tolerance and the rounding of copies at the body's size, PF1179), the reach every
//! operation intersects these faces to; a procedural face is asked too, so a pair the
//! closed forms decide from the definitions (a spindle part against a cylinder, PF1563) is
//! decided as the builder decides it. Two NURBS faces that are extrusions along one line are
//! asked as the builder asks them (`scx_ssi::analytic::one_sweep`, row PF7702). Any other pair
//! with a NURBS face, or one the closed forms answer [`Closed::General`] for, goes to `scx_ssi::general::intersect` over
//! the same boxes at the same tolerance (task `CF4`), asking each branch's certificate for
//! [`WITHIN`]` allowed`. Its refusals are [`Undecided::SsiRefused`] with the cause, its
//! budget [`Why::Exhausted`]; an empty answer is its proof that the faces do not meet.
//! Tangent curves and points (the SSI's strip rule: surfaces that part by no more than the
//! tolerance between two crossings are one tangent piece), transversal points (a crossing
//! no longer than the tolerance) and the general method's touches are contacts, not
//! crossings.
//!
//! **Rim strips.** The general method resolves crossings inside its boxes, not ones along
//! their rims, and two adjacent faces meet exactly along a rim. So each face's box is first
//! cut by a strip at each side (a certified bound on the speed over the box, from
//! [`Surface::along`], turns an image width into a uv one). A point of the face in a strip
//! reaches the region's boundary within the strip's image along the iso-line to the side.
//! Where that boundary is a curve edge, it lies within the strip's width plus the face's
//! accuracy (the edge's distance from its pcurve) of an edge. So on a pair that shares an
//! edge the faces part from at second order (a smooth joint, [`Fold::Apart`], or a fold
//! whose bends part) the strip is cut **wide**,
//! `allowed - acc`: every point in it has `sd` at most `allowed`, and nothing there
//! crosses (row `PF81`: such faces are otherwise searched along their whole common rim,
//! where they part more slowly than the tolerance resolves). So too, on a pair that shares
//! vertices and no edge, each side that is a curve edge's pcurve ending at a shared vertex
//! (row `PF2470`): two drafted walls either side of a kink's corner face meet only at its
//! bottom vertex, within a wedge about `1e-5` radians wide, far inside what the corner's
//! ball can resolve ("Shared corners" below), and their nets' pads leave no narrow strip,
//! so the asks met the near-coincident walls at the vertex and refused there. Cut wide,
//! each wall's strip along its corner edge holds every point that close to its boundary
//! (the proof above), and what is left of the two is apart by about twice the strip.
//! Chosen from the topology before anything is asked. So too a side along a shared edge whose
//! recorded distance from a face is more than the narrow strip, where one of the two faces is
//! procedural (row `PF1992`): a traced
//! chamfer's rail stands up to its fit's accuracy off the wall, so there the two faces cross
//! where their common edge weaves about it, in and out of a narrow strip, and the search met
//! that crossing touching its own box and refused. Every point of such a strip is within the
//! allowance of the edge, as above; a seam running into that side ("The exception" below)
//! leaves it wide, less the narrow strip the seam may lie across of its end. Other pairs and sides cut every strip
//! narrow, since a wider cut only moves the search's cell edges there. A side
//! a collapsed edge's point or a seam comes within the wide strip of is cut **narrow**,
//! [`RIM`]` allowed / 3`, and kept whole where one comes within that. The exception is a
//! seam running into a side, no wider across than the other direction's narrow strip and
//! with an end at that side (a cylinder's or cone's, at both its sides): a point of that
//! side's narrow strip reaching it first is within
//! `2 RIM allowed / 3` along it of its end, a vertex of curve edges, so its `sd` is at most
//! `RIM allowed`, inside the band the verdict leaves to [`Why::AtAllowance`]. Only the end at
//! the strip's own side is read, so on a procedural face the side is cut the same where the
//! seam stops short of the far side (row `PF1992`: a chamfer closed round a tube, its seam cut off by the next
//! chamfer at 0.64 of its width; its side along the rail was kept whole, and the two faces'
//! crossing ran along the ask's own boundary past the corner's ball). A side is also
//! kept whole on a face with no loop and across a closed direction the box spans a whole
//! period of, where the box is cut to one period (it is an outward enclosure, longer by its
//! rounding). A face wholly in its strips has nothing deeper to cross with.
//!
//! **The band** (rows `PF945`, `PF1176`). Two faces that meet at a crease along a shared edge
//! lie within the coincidence of each other over a strip about `allowed / sin theta` wide,
//! far wider than the narrow strip, and there the general intersector's seed solve finds no
//! isolated root and sweeps the strip's side to the resolution. When the edge's pcurve on
//! each face is a side of its uv box, each face is given a band along that side, reaching
//! thousands of allowances from the other face (`band::APART`). The two bands are
//! proved first (`band`, by the mean value theorem along the edge and across the bands): every
//! point of both faces in them lies within the allowance of a face's boundary, so none
//! crosses. Then the first face less its band is asked against the second as the strips cut
//! it, and the first's band against the second less its band, and the answers are read as
//! one. A smooth joint, and a crease that closes to one at an end, is banded too, proved from
//! the bands' sides (`band`, "Flat ends"); faces sharing several edges get bands along each.
//! Pairs whose bands are not proved, and every other pair, are asked whole. A pair the
//! general intersector answers in closed form (`general::in_closed_form`: a ring torus and a
//! cylinder off its axis) is asked whole without bands, decided from the surfaces before
//! anything is asked: the form holds the whole curves, the crease's strip included, so the
//! bands would save no sweep, while each of the many boxes their tubes cut asks the pair
//! again (row `PF1826`: a disc's rim against a round running out through it, 267 asks
//! where its mirror image, whose band proof the budget's share for the pair cut short, asked
//! one).
//! A face whose trim runs on past its seam has pcurves outside the one turn its box is cut to:
//! a tube there also stands moved into the box by whole periods, the same points of the
//! surface, or its strip was searched along the whole joint (row `PF6147`).
//!
//! **Cylinder rulings.** A cylindrical wall and a spline corner may share
//! a planar curve even where the corner ends at a pole. Bound the heights
//! above that plane by the wall's boundary and the spline's Bézier hulls.
//! If height changes along the rulings, a common point reaches the wall's
//! boundary within the overlap divided by the absolute rate of change.
//! It can leave through a side edge. Include the image gap both in the
//! height range and on the way from that boundary to the edge in space.
//! Two consecutive images need not meet: the join between them in uv is
//! boundary too, and its whole image counts as such a gap. A seam is no
//! edge to end at, so the walk must run along it, not across.
//! A parallel ruling or an inconclusive bound leaves the pair undecided
//! by this test (module `ruling`).
//!
//! At the end of a cylinder beside a blend (#798), project the cylinder
//! less its rim strips and the whole blend onto the cylinder's axis.
//! A strict gap leaves every common point in a cylinder strip, even
//! where a band on the blend near a pole is too narrow to prove.
//! Only a pair sharing an edge is decided this way. Shell contacts
//! still need the full coincidence reach ("Asks apart").
//!
//! **Narrow ends** (row `PF1811`, the `narrow` module). A face with a curve edge's pcurve on
//! each of two opposite sides of its box (a chamfer between its rails) is no wider across,
//! near an end where the surface collapses, than twice the allowance: every point there lies
//! within the allowance of an edge, so nothing crosses in it. That end is found before any
//! ask (a certified bound on the speeds over it) and cut from the face's box with the rim
//! strips, and the band proof skips pieces inside it.
//!
//! **A traced branch is a fitted curve**, within its certificate's `c` of the true
//! intersection at every parameter (parametric Krawczyk, rounding included). Its points are
//! scored as the closed forms' are, and each piece's bracket is widened by its claim `3 c`
//! both ways: the true point `q` near a fitted point `p` lies within `c` of it, `p` lies
//! within `c` of each surface (`q` is on both), so `p`'s foot is within `2 c` of `q` and
//! `min(sd_a, sd_b)` differs between them by at most `3 c`. The search settles a bracket at
//! the allowance once it is within [`NEAR`]` allowed` plus the claims of the two pieces its
//! ends were read on (the top piece's, and the best lower bound's), the width their
//! certificates leave, unless its top piece reaches into a shared corner's ball ("Shared
//! corners" below), leaves a rim ([`Pair::leaves_rim`]) or can settle off a face
//! beyond a recorded node ("Node runs" below), where cutting still decides.
//! The one cut of a piece leaving a rim keeps that width for what is left of the search.
//! A piece of a tight branch is not held at
//! the width another, looser branch of the pair leaves (row `PF2379`: halfcyl3's torus and
//! cylinder, whose piece beside a vertex claims 1.9e-6 and was settled at 4.6e-4, twice
//! another branch's claim and 46 times the allowance). A crossing piece whose claim, less
//! its farthest distance from either face's boundary, is past the allowance is set aside
//! uncut (row `PF2747`, `Pair::futile`): no cut of it scores at or under the allowance (but
//! by its edge distance, which is not tried, row `PF3423`), nor
//! its lower end past it, so it holds the pair open at the allowance.
//!
//! **A witness on both faces** (row `PF6943`). A piece's middle is a finding only as a point of
//! both faces: were its bound `c` true, it would lie within `c` of each surface. One found
//! farther than `allowed + 3c` from either proves nothing, however deep it lies inside both
//! trims. Its piece is not cut on; it holds the pair open ([`Why::Enclosure`]) unless another
//! piece proves a crossing.
//!
//! **Depth.** The intersection's points are scored by `f(p) = min(sd_a(p), sd_b(p))`, `sd`
//! the signed distance in space from `p` to the face's boundary edges (positive inside the
//! face, by [`Face::contains_uv`] at `p`'s foot): a curve that runs into both faces past
//! `allowed` is a crossing; one that leaves either face is not. The depth is the largest
//! `f` over the transversal curves, bracketed by a best-first search over pieces of each
//! curve: a piece's lower bound is `f` at its middle, its upper bound that plus the
//! farthest the piece's certified box reaches from the middle (`f` is 1-Lipschitz, up to
//! the curve's distance from the surfaces at the point, added). A piece that bound would
//! cut is also bounded by its one-sided Hausdorff distance to the boundary edge found
//! nearest its middle on either face (`scx_surface::curve_curve_gap`): no point lies
//! further from a face's boundary than from one of its edges, so a crossing that runs
//! beside an edge at the allowance is decided whole, not cut to the allowance's length. On a
//! traced branch the distance is widened by the curve's own bound `c`, not its claim `3 c`
//! (row `PF3423`): a true crossing point `q` lies within `c` of a point `p` of the piece, so
//! its distance from the edge is at most `p`'s plus `c`, and its score at most that, as the
//! shared-corner bound below reads. A
//! middle farther from every edge of a face than the width left to [`Why::AtAllowance`]
//! reaches past the allowance asks none of them, where its side of that face is decided and
//! its foot lies within half the allowance: the distance would settle nothing, and cutting
//! the piece does. Where cutting would not either, the distance still orders the search.
//! Each edge distance is `scx_surface::point_curve_gap`'s bracket, edges taken nearest box
//! first and skipped once their box is past the nearest distance found. The spans of a curve that follow an edge
//! the pair shares are not scored: there the faces meet along their common boundary, and
//! whether that edge lies on both faces is the gap check's question (`CF2a`). A traced branch
//! that stops short of the edge's end is cut over the part both cover, and scored past it.
//! A closed edge and a closed branch each start where they were cut, and are followed over
//! each other's starts.
//!
//! **Followed edges** (row PF1813). A traced branch within the follow reach of a shared
//! edge is taken to be the edge's own trace only where it lies on the edge's own sheet of each
//! face: at each sample of the edge and its foot on the branch, the face's point midway in uv
//! (the short way round a closed direction) between the edge's pcurve and the branch's lies
//! within the reach of the edge's point too. Near the edge's own trace the two uv points
//! are a reach apart at most, and the midway point lies between. A branch the face reaches
//! from far off over its surface (a wall that turns back over its edge and comes down
//! through the other face a zone and a half beside it) has its uv far from the edge's, and
//! the point midway is far from both: that branch is scored, not cut, so its crossing is
//! found and never taken as the edge (it is clean otherwise, wrongly). Where a face's use
//! has no pcurve, or the samples run on past a closed branch's end, the reach alone decides,
//! as before; a closed-form curve has no pcurves and is cut by the reach alone.
//!
//! **A ball and its wall a rounding off** (row PF10201). A round and the corner ball of its own
//! radius touch along the edge they share. A turn of the body leaves the ball's centre a rounding off
//! the round's axis, and the closed form then reads two crossing circles, to either side of the
//! edge: `sqrt(2 R g)` from it for a depth `g`, 1e-4 mm for 1e-12 at a radius of 5000, past the
//! follow reach. Neither circle runs in both faces: the ball's face ends at the edge on the one side,
//! the round's on the other. That is read from the faces themselves (module `beside`): how far
//! the trims of each reach along the wall's axis, past the height the two surfaces touch near. The
//! circle on a side that one of the two faces is proved not to reach into, by more than leaves its points
//! within the allowance of its edges, is not scored. A face that comes back past that height anywhere
//! keeps the circle, scored whole as before. How near the surfaces are to touching, and how the faces
//! fold, decide nothing; a smooth joint only says where to ask.
//!
//! **Shared corners** (row PF1213). No point lies further inside a face than its distance
//! from the end of one of the face's boundary edges, so a point within `d` of a vertex both
//! faces use scores at most `d` plus the vertex's gap: the least distance from it of an end
//! of a boundary edge of either face that ends there (a seam's end is none: the scores read
//! the boundary edges alone, row `PF2744`), measured (the vertex's recorded reach, at
//! least the resolution's zone, would take the whole allowance). A true crossing point lies
//! within its curve's bound `c` of the curve's points, so a piece whose box lies within `d`
//! of the vertex scores at most `d + gap + c`, the curve's own bound and not its claim `3 c`: two faces that meet only
//! at a shared vertex with a common tangent plane (a smooth corner), whose traced contact
//! claims more than the allowance, are proved clean there once the pieces beside the vertex
//! are within the allowance of it. Where a branch's claim is itself past the allowance,
//! the geometry at the vertex decides the pieces beside it (`corner`, ruled 12-05 (b)):
//! inside a ball round the vertex the faces are proved to meet only within an inner disc of
//! it, from their tangent plane, their curvatures over the ball and their edges' directions,
//! and a piece whose true points lie in the ball scores at most the disc's bound, so a
//! piece reaching into the ball is cut on past the certificate's width.
//! Outside the ball the certificates apply as before. Faces the check could not separate at the
//! vertex leave the pair undecided naming it ([`Why::TangentCorner`]).
//!
//! **Node runs** (row PF2491). Beside a crossing node, where the faces are tangent, a traced
//! crossing's spans touching the node are bounded only by their reach from it, while the rest
//! are proved tightly; the certificate then carries that tighter bound outside balls about
//! its nodes (`general::Away`). A piece whose box is clear of the balls claims three times
//! the tighter bound, for the same reason as the whole bound's three (above). Where the
//! balls meeting the box, grown by the curve bound, lie inside shared vertices' records or runs, only
//! points outside them can score a crossing. The tighter bound then suffices for the upper
//! end even on a piece straddling a ball. A witness still needs the point's own bound.
//! A crossing piece whose box, grown by its curve's own bound, lies within a
//! shared vertex's recorded accuracy of its point is the vertex's, as a touch within a
//! vertex's reach is: scx-local's replace records the node run in the vertex's accuracy. Only
//! a recorded accuracy counts, never the zone's floor, which would take the whole allowance.
//! A Boolean of cylinder walls that cross and are tangent at a vertex notes the run apart from the
//! vertex's accuracy ([`scx_brep::CrossingRun`], #652), with the point and the two walls it is of.
//! It holds such a piece as a record does, for a pair of faces on exactly those walls at a vertex
//! still at exactly that point ([`crossing_runs`]), and where the walls stay within the resolution of
//! each other all over it ([`within_run`], proved there from the point and the walls, as a record may
//! hold walls that are not tangent): a crossing inside it is of walls no farther apart than that. No other pair at the vertex and no place past the ball reads it.
//! A record holding only part of the box can still warrant a cut at the certificate's
//! width, even where the tighter bound already applies. The two halves may settle by
//! different bounds. A record never settles the part beyond it. On a branch leaving
//! such a node, a negative signed distance can pay even a wide claim. Keep cutting
//! where the middle already clears the allowance with slack and claim included.
//!
//! **Corners decided first** (G-25 P3, ruled 12-06). Where two faces share vertices and no
//! edge (a corner patch touching a wall at one point), the general intersector asked about
//! the whole boxes meets their contact at the vertex, where the surfaces are tangent or
//! close, and refuses it. So before anything is intersected, each such vertex's ball is
//! proved as above (`corner`, with no branch claim yet: the radius derived there from the allowance,
//! cut to the nearest other edge); where it holds, every common point of the faces inside
//! the ball lies within the inner disc and scores at most the disc's bound, inside the
//! allowance. A uv box about the vertex's foot on each face whose image lies inside the
//! ball (`corner::hole`, from certified bounds on the surface's speeds and on the image of
//! its box) is then taken out of every ask: a common point with either face's parameters in
//! its hole lies in the ball, so the points left to find have both outside, and the asks
//! are the boxes less the holes (`corner::less`, at most four boxes a face). Each face's hole
//! stands on its own, so where one face's is not found (row `PF2715`: an edge of it at the
//! vertex lies in the ball whole) the other's is still taken out. A hole's sides
//! stop where its image's box first leaves the ball, and a uv box cannot cover the ball's
//! disc on a face, so a point of the ball beside it may still be asked and not resolved
//! (row `PF2331`: pt-11f84741's strip against its round, touching across at `0.76 r` from
//! the vertex). So the part of each face's box the ball may reach is cut into cells, each
//! kept when its image is proved in the ball (`corner::spent`), and the hole grows side by
//! side over them as one box (`corner::grown`), so the asks stay boxes. A vertex whose
//! ball is not proved leaves the asks whole, as before. An ask with either box's image
//! inside a proved ball is not asked either (row `PF2378`), by the same proof as a hole's:
//! the hole is one box about the foot, and the cuts by the bands and the holes leave
//! slivers beside it that lie in the ball too (dprism's torus beside its fill patch,
//! between a tube's dropped run and the hole, where the faces touch along the joint and
//! the intersector refuses).
//! So too at a vertex where a shared edge's side band is cut short of either face's box at
//! that end (row `PF2392`; `band` module doc, "Short edges"): the strip past the cut is asked
//! with the rest of the box up to the vertex, and where the faces leave the edge smoothly
//! their surfaces go on touching along the joint's line past it, beyond the face whose box
//! runs on (a loft split at its knots, the next section's face trimmed higher). The search
//! ran along that line until its budget ran out. The ball there bounds the points along the
//! edge inside it as at a tube's run (below), and its hole takes the touch out of the asks.
//! The same is done where the faces also share an edge, at a vertex where the edge's tube
//! drops an end run (row `PF1653`; `band` module doc, "Tubes": a straight edge coming in
//! beside the joint, rig 1207 r0-5). The run is left to the asks, where the faces touch
//! along the joint and the intersector refuses; the ball's shared-edge case (`corner`, "A
//! shared edge decides its own band") bounds the points along the edge inside it, and the
//! ball reaches at least as far as the run (its sizing only, `corner::local`'s `least`), so
//! its hole takes the run out of the asks and the bands' parts alike. A hole square about
//! the foot stops where its far corner on the side away from the run leaves the ball, short
//! of a run that leaves the vertex one way, leaving a thin column of the face between hole
//! and tube that the intersector cannot resolve (row `PF2307`, `touching_flat` r14/r15). So the
//! ball is sized up front to hold the certified image of the uv hull of the foot and the
//! runs' pcurve enclosures (`corner::reach_toward`), and the hole then grows each side the
//! runs lie beyond on its own (`corner::hole`). That square keeps its width across the run,
//! so where the ball is sized by the run's reach alone its corner across the run's far end
//! leaves the ball first and the square stops short of the kept tube, a column of the face
//! 0.025 wide on the shelled box's top beside its corner patches, where the faces touch along
//! the joint (row `PF2458`). So the runs' own hull with the foot, as narrow across as their
//! enclosures and within the reach the ball was sized to, is taken out of the asks beside the
//! square where its image lies in the ball (`corner::run_hole`). The search's balls
//! ("Shared corners") reach as far too (row `PF1983`): a branch the asks still traced in the
//! run, beside the hole, is decided by the ball that sized it. At other vertices of
//! a shared edge the bands decide what lies near the joint, and no ball is proved, except
//! at **a crease's unbanded end** (rows PF3031, PF3032): a crease whose bands are not
//! proved leaves the pair asked whole up to the vertex, and where the crease closes to one
//! tangent plane there (a mitre between two rounds rolling on one flat face) the faces lie
//! within the allowance of each other beside it, so the asks refuse; a ball is proved there
//! as at a dropped run. Only at a crease: at a smooth joint's end the two faces' holes leave
//! a sliver along the joint, a cell or two of the asks wide, that the intersector does not
//! resolve where, asked whole, it traced the joint. A blend face is read as its exact net
//! here too ("Blend faces"): the same points, so the ball is the face's. A pair asked as a procedural surface is refused at its first ask, so no ball
//! is proved for it.
//!
//! Where both faces are pole charts collapsed to the vertex whose iso lines all leave it along
//! one direction (a cusp: no tangent plane there, so no ball's pole route applies), their
//! cores are decided on the blown-up reading `Q = eta / X^2`, and out past the tubes' dropped
//! runs on the sign of the first partials' `J` (the `cusp` module doc, row `PF5556`): a core
//! decided alone is taken out of its face's asks, a product proved out of that product only.
//!
//! Where both faces are collapsed to the vertex and leave it to opposite sides of a plane (the
//! two lobes of a loft drawn down to a point), the product of their regions there is proved to
//! meet only at the vertex from the sign of their radial partials across that plane, and is
//! taken out (the `opposite` module doc, row `PF7206`).
//!
//! **Asks apart** (row SD47). Cutting the boxes by bands and corner holes leaves many small
//! asks (1207 after-boss round: 2,348 for the boss cylinder against the round), most of
//! them over parts of the faces far from each other, where the intersector finds nothing
//! but still pays its setup (the moved net, the survey's cells, the field side). So each ask
//! is first read from the surfaces' certified boxes over its two uv boxes
//! ([`Surface::box_over`]): where they lie apart along an axis by more than the reach (the
//! pair's allowance, or the coincidence of the accuracies as asked where that is larger),
//! no point of one lies within it of a point of the other, so there is no common point,
//! contact or touch to find, and the ask is not made. The answer is the one the intersector
//! owes them, nothing. Decided from the boxes before any ask, never after a refusal; a pair
//! asked as a procedural surface is still refused at its first ask.
//!
//! Along a shared rim a cylinder and a net can still overlap in all three
//! coordinates after the joint is taken out. Try the cylinder axis as well
//! ([`apart_along_axis`]). A gap greater than the reach times the length
//! of the axis vector proves the same separation. The projected hulls
//! of a piece of the net are read only once for this pair. Beside a cone a net is tried
//! against the planes through its axis at the ask's ends ([`apart_across_meridian`]), and at
//! its middle where it runs more than half a turn round.
//!
//! **Either side of a plane** (issue 753). Two curved analytic faces that end on one plane and
//! lie on either side of it, as the walls of a sweep's two runs do at a mitre, meet nowhere but
//! beside a rim ([`scx_bodyq::meet_at_rims_on_a_plane`]): a common point is within the allowance of
//! one face's boundary, so its depth, the lesser of the two, is no crossing. Their surfaces run on
//! past the plane and cross beside it, at a small corner in places too near each other to be told
//! apart, and the search spent minutes on them. Decided from the two faces before the strips, the
//! bands and the asks. Faces of shells apart are asked as before, since they may touch along such
//! a rim.
//! The rim need not lie on a plane: where a sweep is cut on the curve equally far from both paths, a
//! surface through the rim they share stands between the walls (row PF11512). Either way a common point
//! within the allowance of a rim is not told, only that there is none farther from both.
//!
//! Two pieces of nets are last tried against a plane between them, any way it stands: the strips
//! beside a curved shared edge have boxes many times their own size, which meet those of most
//! pieces of the other face ([`hulls`], row PF7284).
//!
//! **Outside the face** (row `PF2378`). A face's uv box is the hull of its pcurves'
//! enclosures, which may reach past its region: dprism's torus, whose box runs to the quarter
//! turn its circles' arcs are enclosed by, 0.0064 of a turn past its trim. An ask's box that
//! [`Face::side_of_cell`] proves outside its face holds no point of it, so no common point,
//! and is not asked; beside a smooth joint such a sliver against the other face touches it
//! along the joint's continuation, and the intersector refuses. Decided before any ask, as
//! "Asks apart" is.
//!
//! **Past a joint's end** (row `PF3438`). "Outside the face" reads each ask's box whole, and
//! an ask that holds some of the face is asked whole. Where a smooth joint's side band stops
//! at the edge's end vertex and the face's box runs on along that side, the box's strip past
//! the band's stretch lies outside the face over much of it, and there the face's surface goes
//! on touching the other face along the joint's line (a round's net past the vertex where its
//! rail meets the next edge, tangent to the wall cylinder it rolls on, above the trim). An ask
//! over the rest of the box takes that touch in with it, and the intersector refuses. So for
//! each side band of a slow joint, the strip past its stretch toward each end vertex of the
//! edge is halved along the side a few times (`band::PAST_HALVINGS`), and the pieces
//! [`Face::side_of_cell`] proves outside the face are taken out of every ask, from the strip's
//! far end up to the first piece not proved; then the same at half the strip's width beside
//! the side, from where the wider box stopped, and so on, since the face's other edge comes in
//! toward the side near the vertex and only a narrower piece there is outside the face. Each
//! such piece holds no point of the face, so no common point is lost; the rest of the strip is
//! asked as before. Decided from the bands and the face's trims before any ask, never after a
//! refusal. The rest of each ask is cut across the band's side (`corner::less_along`), not
//! along it: the boxes stand on the side and narrow toward the vertex, and slabs along the
//! side would leave asks no wider than the narrowest box beside the joint, whose image lies
//! within the coincidence of the other face over the whole ask. The intersector answers such
//! an ask as a shared region with width, the pair is then read as one surface ("Coincident
//! surfaces"), and the other face's boundary edge past the vertex scored against this face's
//! `sd` (the plate's edge under a root round that ends flush with a boss's cap) is a false
//! crossing. Nor does a narrower box go on from the wider by pieces shorter than half the
//! first width's finest (`band::Strip::outside_past`): where the face's edge runs straight
//! across the strip (a fillet's end at its cap) each width would creep up on the vertex by
//! ever smaller steps, and the asks between the boxes would be slivers far under the
//! resolution, where the intersector refuses.
//!
//! **Blend faces** (PF1501). The general intersector has no enclosure of a procedural
//! surface and refuses one before any work. A blend's procedural surface is exactly its
//! placed net (its points are the net's at the same parameters), so a blend face is asked
//! as that NURBS net: the same points, no tolerance added. Other procedural surfaces are asked
//! as their nets within a bound ("Procedural faces as their nets"). The rim strips and the bands read the net too (its
//! speeds and partials), so the strips, the bands and the asks are of the same points
//! (PF1579). A blend face whose pair shares an edge it parts from slowly (a smooth joint, as
//! a blend meets its supports) is asked as its net only where the bands along every such
//! edge are proved, so no ask runs along the joint; otherwise it is still refused (but for an
//! edge the faces leave as a crease at an end, row `PF6383`: not smooth all along, so the pair
//! is asked. The faces may still part slowly over any part of it, and what the asks cannot
//! settle there is undecided, within the budget): asked whole as nets, those pairs ran to the
//! budget (1207 after-boss round 1.7 s -> 154 s, two pairs Exhausted) where the refusal was
//! immediate, and the joint's proof is G-25's (PF1483, PF1487).
//!
//! **Procedural faces as their nets** (PF1620). A procedural face other than a blend's is not
//! its net, but its net is within `Procedural::bound` of it at the same parameters, a
//! certified bound: for a revolution or extrusion (a spindle's wall, a generator moved along
//! a vector) the definition's exact rational form with rounded controls, a few ulps of its
//! size; for a screw the exact net of its approximate turn, the bound adding the turn's
//! certified gap; for a path sweep, a draft wall, an offset and an in-volume surface a fit,
//! the bound the fit's certificate. Such a face is asked as that net, the same way as a
//! blend's, with its accuracy as asked grown by the bound, and each branch's distance from the
//! intersection, and from the surfaces, grown by both faces' bounds. The strips, the narrow
//! ends and the bands read the net too (its speeds, partials and images), so every distance
//! they bound runs between two points of the net, each within the bound (the pad) of the
//! face's point at the same parameters: each such reader takes the face's accuracy as its own
//! plus twice the pad, and the narrow strip as narrower by twice the pad (`net_accuracy`). A
//! face whose bound is not finite (a fit whose certificate failed) is still refused, and so is
//! a pair with a face whose accuracy on its net reaches the allowance: nothing read on that
//! net can settle anything under it (a tapered extrusion's draft walls, fitted at about half
//! the allowance, whose pairs asked so were left at the allowance, `Why::AtAllowance`, for
//! more work than the refusal); not a pair that shares no edge and no vertex, whose pads
//! together are within the ask's coincidence: it has no claim under the allowance to settle,
//! and a common point of its faces leaves its nets within the pads' sum, which the ask does
//! not answer empty (row `PF2671`). Where the two nets' pads alone leave a shared edge no band,
//! or a meridian line's screw net reaches the allowance with the rim records included (#742), the
//! bands can read the definition instead, whose points are the face's (`band`
//! module doc, "Procedural definitions", row `PF2461`); a face so read whose own accuracy is
//! under the allowance is not refused for its net's (`band` module doc, "Framed sweeps", row
//! `PF2580`), and its pair is refused as before only where a shared edge is left unbanded.
//!
//! **Coincident surfaces** (two planes, two equal spheres, one cylinder): the faces cross
//! where one face's boundary runs inside the other, so each face's edges that the pair does
//! not share are scored against the other face's `sd`. Two faces of one surface whose
//! boundaries are all shared are one region or its complement (two lunes of a sphere): the
//! complement when the classifier found them leaving a shared edge apart, and then clean;
//! else one region where the surfaces are the same as numbers, or one plane ([`one_plane`]),
//! and a point inside one face is proved inside the other past the allowance ([`Pair::laid`],
//! row PF9165): the faces lie on each other and cross there; else undecided
//! ([`Why::Enclosure`]). Only a shared piece the tracer gives with width
//! (`Overlap::has_width` at the allowance, as the boolean reads it) makes the faces one
//! surface; a piece of no width is where the patches only touch within the coincidence (a
//! small patch beside a face, PF1516), read as touch points for shells touching and not as
//! one surface: scoring a boundary against the other face's `sd` holds only on its surface.
//! A shared piece with width need not hold the whole of either face (a face that meets the
//! other at a shallow crease lies within the allowance of it over a strip, PF2399), so a
//! boundary point is scored against the other face `k` only where it lies within the
//! allowance of `k`'s surface: a point off that surface by more is no point of the shared
//! piece, whatever its `sd`, and is never a crossing. A point is proved within where its
//! foot's distance (a point of the surface, so at least the distance) is; elsewhere its
//! score has no lower bound. A piece is proved off where the surface's certified distance
//! floor from its middle over the face's uv box ([`Surface::distance_floor`], NURBS
//! included), less the box's reach from it, is past the allowance; it then scores nothing.
//! The depth of a crossing within the coincidence is its `sd`, as before, but against a
//! plane face it is also scored by its foot's depth in the face (PF2399 slice 2): the
//! least of `sd_k(p)` and `sd_k(q)`, `q` the orthogonal projection of `p` on the plane. A
//! boundary that rises off the plane straight over the plane face's own edge has its
//! height as `sd_k(p)`, which reaches the allowance where it leaves the strip, but its foot
//! lies on that edge, at depth about zero: it is no crossing (row PF2399's imported pair,
//! a rim rising over a plane's edge, was [`Why::AtAllowance`] by its height). A point
//! inside the face at a height within the allowance scores its foot's depth, at most its
//! `sd`. The projection is 1-Lipschitz, so the foot's depth is as `sd` on the plane, and a
//! piece's bound from it is its middle's plus the piece's reach, with no slack for the
//! height; every other bound on a piece (its edge distance, the cells in uv, the corners)
//! bounds `sd_k(p)` and so the least. On a curved face the point is scored by the least of
//! `sd_k(p)` and `sd_k(q)` too, `q` its foot on the surface (row PF2547), but only at the
//! point: the foot map stretches by up to `1 / (1 - kappa d)` at height `d`, so a piece's
//! upper bound still grows from `sd_k(p)`, which is at least the least. Without it a
//! boundary lying just inside the allowance off the face beside the face's own edge scored
//! its height, not a depth: pt-d759922e's slab wall, whose hole edge on the corner's top
//! leaves the section's top vertex about 1.9 degrees from face 6's top edge, lies 9.129e-3 off
//! face 6 at 0.28 along with its foot 4.5e-4 from that edge, and read as crossing at
//! [9.137e-3, 2.76e-2] against an allowance of 9.134e-3.
//!
//! **A shared piece found by an ask** (row `PF5267`). A traced shared piece lies within the
//! ask that found it, so a boundary is scored against the other face for it only over the
//! stretches whose enclosures meet **both** that ask's boxes in space ([`stretches_in`]), each
//! widened by twice the allowance and the nets' pads; a closed form's piece, which may be
//! anywhere on the faces, still has every
//! boundary scored. Any boundary point of one face lying inside the other within the
//! coincidence is a point of a shared piece, so it lies in an ask that found one, in the images
//! of both its boxes: it is in the one face's patch, or in the strip of at most the allowance cut
//! off it, and within the allowance of such a point of the other's. So nothing
//! is lost. Row `PF7236`: met by either box, and the whole edge scored, an ask a few microns
//! wide against a whole wall let in every boundary of the pair. Two thin rods' chamfer and wall
//! share the curve they cross in; an ask beside one end of it lies within the coincidence, and
//! the chamfer's rim, which leaves the curve's other end at 3e-3 rad and so runs within the
//! coincidence of the wall for some microns, was scored there as inside the wall: a crossing. Scoring a boundary far from every shared piece asked only whether it was off the
//! other surface by more than the allowance, and could not settle a point off by about the
//! allowance: `sc_repin_c12_rim_round` at r 0.5, where the concave round runs into the end
//! plane smoothly at its rim end, and an ask beside that vertex finds the round within 1e-5 of
//! the plane over a strip beyond the plane face (no place in both faces), while the end
//! plane's edge with the front face, 4.5 mm away, leaves the round's other end vertex along
//! the round's tangent and passes 1e-5 from the round 3e-5 past it (`Why::Precision`).
//!
//! **Round a net's pole** (row `PF4788`). At a pole of a net, a side of it that is one point, the
//! face's edges leave in directions the parameter along that side tells apart, and the face's uv
//! box ends at the outermost of them. An edge shared with the other face lies along the faces' own curve, so
//! that curve leaves the pole at the box's very corner, where the general method cannot tell whether it is in the box and
//! refuses the whole piece: a cylinder less a net ball centred on its wall, at any turn of the ball's seam. So
//! where no band holds the pair's shared edges, a net whose loop passes an end of one across a collapsed edge is asked over
//! its whole domain along that side, and out to the side itself where the trim's pcurve stops a rounding
//! short of it. A face whose own box runs that whole side has no direction that ends inside it: it keeps its box
//! along the side, the rim strips cut off it (a loft's wall between two circles that touch at a point: asked
//! to its rims there, along the edge it shares, it is refused). A pole whose end of the face's box was
//! cut off on purpose, as a narrow end ("Narrow ends") or a rim strip, is left cut off: the face scores within the
//! allowance there, so nothing is asked at the pole. The curve then leaves the pole inside the box. The box still holds the face's, so no common
//! point is lost, and what is found past the trim is scored as any point off a face is. Decided from the
//! loops before any ask. A pole both faces collapse to is the corner ball's (`corner` module doc).
//!
//! **Narrow asks across a crossing** (row `PF7236`). Two surfaces that cross at an angle
//! `theta` lie within a tolerance `t` of each other over a strip `2 t / sin theta` wide about
//! their curve. The general method, asked at the allowance over a box in that strip, answers one
//! shared piece and no curve, and the coincident
//! rule scores boundaries across it: the common part of two thin rods, one chamfered at
//! `atan(1/4)`, is `4e-5` high between the rim and the curve chamfer and wall share, and the rim
//! lay within the allowance of the wall and up to `4e-5` inside it. That is a wedge, not a
//! crossing. So where an ask names a shared piece of two analytic surfaces proved apart in
//! direction over it (`Surface::normal_cone_over`, each over its part beside the other's image),
//! and that part is no wider, one way across, than the strip at the angle proved, it is asked once
//! more, at `t = w sin(theta) / 8`, `w` the allowance or that part's width, the less: the same method on the same pair and boxes, with the
//! same budget, at more resolution. The sine and the width are what sets that off and no more. A
//! part narrow one way may still leave the strip the other way, and surfaces apart in direction
//! need not cross in the ask, so the finer answer is read as any is: a curve is followed along
//! the edge they share or scored, and no curve and no piece is none there. The surfaces are exact,
//! so no accuracy enters; the allowance a crossing is held to is as it was.
//!
//! Where the finer ask refuses, or names a shared piece again, the place is unsettled: the
//! surfaces may cross in it, and a piece within the tolerance says that they are near, not which
//! faces' insides a curve there runs in. The boundaries' scores prove nothing of it either way, so
//! the curves alone are scored ([`Pair::crossing`]). A crossing they prove is reported at its own point
//! and depth; else the pair is undecided. A finer ask that runs out of budget leaves the pair as
//! any ask that does.
//!
//! **Loose records** (row `PF8568`). A pair's allowance takes the widest record of an edge or a
//! vertex near where the faces meet. Two rim points `5.3e-3` apart joined into one vertex record
//! `2.7e-3`, and so do the two edges that end there, each one number for its whole length: held at
//! that, a round and the drill it parts from as `h^4` read as one surface for `0.1` along them, and
//! the round's rim as inside the drill's face. So where the allowance is over [`LOOSE`] times what
//! the surfaces alone need and an ask with a net side names a shared piece, the ask is made once more
//! without the records, every span proved. An `Ok` with no coincident piece stands in the first's
//! place, and only that: its curves are scored at the pair's allowance as any are, and what else it
//! leaves open (a displaced branch, a meeting it may have beside a tangent curve) is reported as any
//! answer's is. Where it refuses, or names a shared piece too, the first answer stands.
//!
//! **A crossing with no place** (row `PF7605`). A branch the surfaces cross along may claim its
//! distance from both surfaces alone, as the surfaces traced stood off the stored ones
//! ([`Withheld::Displaced`]): where they are nearly tangent that does not say where the stored ones
//! cross, which may be any way along either. It is no touch, and there is no curve to score, so
//! the pair is unsettled as above: the other branches' proved crossings are found, and none
//! leaves the pair undecided, never clean. A branch through a crossing strip
//! ([`Withheld::Strip`], PF3776) is not read so: the surfaces traced are the stored ones and the
//! strip is a place within the coincidence of both, read as one place, as it was before the row.
//! Such a branch that is a side of one surface lying along the other ([`Certificate::stretch`],
//! row PF7452) is scored as a crossing is, by its distance from the two surfaces. So is one over the
//! cut of a closed net whose rows are apart ([`Withheld::Cut`], row PF9189): the surfaces cross on
//! either side of the step, and only in the step is there no point of theirs across the curve.
//!
//! [`Certificate::stretch`]: scx_ssi::general::Certificate::stretch
//!
//! Every ask that names no shared piece is asked once, as before the row: asked
//! finely at once, the rounds of ordinary bodies cost ten to thirty times as much.
//!
//! **One sphere on two frames** (row `PF3090`). Two sphere faces are one surface where their
//! centres and radii are one within the pair's reach, whatever their frames; but the closed
//! forms chart such a pair only where the frames' axes agree within it (the map between two
//! latitude and longitude charts on tilted axes is a rotation, and their overlap is no
//! rectangle of either's), and else leave it to the general intersector, which cannot trace
//! two copies of one sphere (a ball read from STEP as a cap about one axis and the rest about
//! another: `Unresolved`). So where the two spheres are one within the reach on tilted axes,
//! the second face is asked as the first's frame placed at its own centre, with its own radius
//! and sense: the same points, so nothing moves and no accuracy is raised. Its box there is
//! that sphere's whole domain, which holds every point of it; the closed forms then answer the
//! pair one surface over the first face's box and the coincident rule above reads it on the
//! faces' own surfaces (boundaries scored against the other face's `sd`, a pair whose
//! boundaries are all shared clean only where the faces leave them apart). Decided from the two
//! spheres before anything is asked; a pair of one frame, or of two spheres apart by more than
//! the reach, is asked as before.
//!
//! **One NURBS surface** (row `PF3097`). Two faces whose surfaces are equal, a pair the
//! closed forms do not answer (two faces of one NURBS lid split by a spline edge), lie on one
//! surface in one parameterization: every point of one face's uv box is the same point of
//! the other surface at the same uv. The general intersector, asked such a pair, finds a
//! contact of every order along it and refuses (`DegenerateForm`). So the pair is read by the
//! coincident rule above with the faces' common uv box as the shared piece (on both faces,
//! the same polygon; across a direction with a period, at every lift of one box by whole
//! periods that meets the other, so faces over the seam meet where they overlap), and nothing
//! is traced: each face's boundary that the pair does not
//! share is scored against the other face's `sd`, so a face reaching into the other crosses
//! it, and two faces that only share an edge are clean. Decided from the surfaces before
//! anything is asked. Where the surface crosses itself between the two faces' regions, the
//! pair is as clean as one face over both regions would be: a face's self-intersection is
//! not asked here (crate doc).
//!
//! **Tied folds on one surface** (row `PF2464`). A shared edge whose fold ties says only
//! that the classifier cannot tell which face lies where near it. Where the closed forms
//! prove the two surfaces one surface with width at the pair's reach (two planes closer
//! than it: a box thinner than its reach, whose wide faces a heal brought onto one edge), or
//! the two are the very same surface as numbers (two spline sheets laid on each other, row PF9165),
//! there is no side to tell: the pair is read by the coincident rule above, as it was
//! before the faces shared the edge, and the tie is no [`Undecided::FacesTangent`]. Any
//! other tied pair stays [`Undecided::FacesTangent`], unless the two normals are proved
//! transverse along a meridian screw's edge ([`flank::transverse_screw_edge`]) or a net shows the two parting
//! (below).
//!
//! **A slow parting at higher order** (row `PF7486`). A plane and a NURBS face that leaves it
//! with its bend along it too (a cubic spline wall past the last span that lies in the plane,
//! `c s^3` from it) tie by their bends, and yet part: over the net from the shared
//! edge through its first span that goes on past a cut's rounding, the height is within the
//! rounding of the coordinates over one stretch from the edge and of one strict sign past
//! it, so the face is off the plane there
//! ([`side::leaves_slowly`]). Such an edge is read as one whose bends part: a slow joint, the
//! pair searched. As stored on the axes the bends tie at exactly 0; turned, the rounding of a
//! bend had parted them.
//!
//! **Flat faces as their planes** (row `PF2832`). Two faces that each lie in a plane and
//! continue each other across a smooth joint (a swept bar's flat side and its bend's flat
//! side: one plane, the joint a straight angle) are one surface, but where either is a NURBS
//! net the closed forms are not asked and the general intersector traced the pair along the
//! whole joint, the faces' boxes within the allowance of each other there (rig 566's offset
//! shell: 100k to 255k units a pair, most of its gate's work). So where a shared edge is a smooth
//! joint, each face that is a plane, or a NURBS face whose surface `recognize_kinds` proves
//! within the face's recorded accuracy of a plane over its uv box (at least the zone;
//! nothing owed), is asked of the closed forms as that plane, over the box
//! enclosing its points' projections on the plane (`plane_box`). Where they answer that the
//! two are one plane, the pair is read by the coincident rule above (boundaries scored
//! against the other face's `sd`, a piece of no width a touch), on the faces' own
//! surfaces: the planes decide only that the faces are one surface, as the closed forms do
//! for two planes, and every score is read on the faces themselves. The faces lie within
//! their accuracies of the planes, so reading them as the planes raises no accuracy and the
//! pair's reach is unchanged. Any other answer, or a face proved no plane, leaves the pair
//! to be asked as before. Decided from the geometry before anything is asked. A NURBS face
//! with a collapsed edge's use or a point use (a pole chart's) is not read so: the proof
//! below needs its normal over the whole face, and that vanishes at the pole.
//!
//! *A net on its partner's cylinder* (row `PF2992`). The same reading for a cylinder face and
//! a NURBS face continuing it across a smooth joint (a sheared prism's wall on a body's own
//! cylinder, joined to that body's wall along an ellipse): the net is read as the cylinder
//! `recognize_kinds` proves within its recorded accuracy over its uv box (at least the
//! zone; nothing owed), charted on that cylinder by the box holding its net's
//! control points over one period of its box (`Cylinder::box_holding`, the box the boolean
//! reads such a net on), and the cylinder face as itself over its own box. Where the closed
//! forms answer that the two cylinders are one, the pair goes to the coincident rule on the
//! faces' own surfaces, as for two planes; any other answer asks the pair as before. The
//! continuing-boundary proof below is the plane's alone, so a cylinder's reading carries no
//! normal for it. Two nets, or a plane and a net, are still read as planes only.
//!
//! *On the partner's own surface* (row `PF3001`). A net's reading is proved within its bound
//! of the surface `C'` recognition fits it, and the closed forms prove `C'` one with the
//! partner's surface `C` only within the pair's reach, so the net alone could lie about
//! twice the reach off `C`, where the coincident rule skips boundary points and traces no
//! crossing. So where the closed forms answer one surface, each NURBS face is also proved
//! within its bound of the other face's reading itself (`C` where the other face is a plane
//! or a cylinder; the other net's reading where both are nets), by the surface certificate
//! over its uv box clipped to its domain; where that is not proved the pair is asked as
//! before. Only a reading's acceptance narrows: no pair is read that was not read before.
//!
//! *Continuing boundaries.* Where one face's boundary runs on past a corner both faces use
//! along the other face's own edge (the two bottom edges of a wall split by a connector),
//! the coincident rule scores it against the other face's `sd`, which is at most its
//! distance from the corner, while the point lies about as far from the other face's
//! surface: the two bounds tie at the allowance, a point that far from the corner neither
//! scored within it nor proved off the surface, and the search cut the piece down to the
//! floats' precision ([`Why::Precision`], a hair over the allowance). For a NURBS face read
//! as its plane, a boundary piece farther from the corner than its own width is proved to
//! have no nearest point of that surface inside the face ([`Pair::beyond_flat`]: a nearest
//! point inside the uv box lies on the surface's normal line through the point, and the
//! cells of the uv box within reach of the piece are each proved off that line, across the
//! plane, or outside the face). Its `sd` is then at most its distance from the surface, so
//! a point scored at all scores within the allowance: the piece scores nothing. Only such a
//! piece's bound moves; every other piece is scored as before, and a nearer one is cut
//! finer first.
//!
//! **The short-cut in uv** (task `CF3b`) comes before the search and settles a pair only
//! when it proves every item scores within the allowance; otherwise the search runs on
//! every item as if it had not been tried, so a pair it does not settle gets the same
//! verdict and bracket. An item is scored against the faces whose `sd` bounds it (both for
//! an intersection curve, the other face for a boundary edge). Each end of the item that
//! lies within the allowance of a boundary end of such a face is cut off as far as every
//! point of the piece cut stays within the allowance of that boundary point: `sd` is no
//! more than the distance to any boundary point. The rest is cut into cells (at most
//! [`UV_CELLS`] an item) and each cell read in the face's uv by
//! [`Face::side_of_cell`]; a cell outside one such face scores at most zero there. A
//! plane's cell is the item's box projected on the plane's frame: the feet themselves,
//! so a cell outside the face is `sd` below zero by its definition. On one surface in one
//! parameterization (the two faces' surfaces equal) a boundary edge's cell is its
//! pcurve's: each pcurve point lies outside the other face, and the edge lies within its
//! use's bound of it (at most the face's accuracy, so within the allowance), which `sd`
//! being 1-Lipschitz carries. A traced branch's cell on face `k` is its own pcurve's
//! there, when the pcurve's residual `r_k` plus the branch's claim is within the
//! allowance: each pcurve point outside the face lies within `r_k` of the branch and so
//! within `r_k + 3 c` of the true crossing. An item's end cut and plane cells take its
//! claim off the allowance too. A cell inside, or one still near the boundary at the cap,
//! sends the pair to the search.
//!
//! **Verdict** (74 R2): a lower bound past `allowed` is [`Finding::FacesCross`] with its
//! witness; an upper bound within it is clean; a bracket that closes to within
//! [`NEAR`]` allowed` still holding it is [`Why::AtAllowance`]; a piece that cannot be cut
//! finer is [`Why::Precision`]; a proof lost to the pair's grant is named by what set the
//! grant, whatever the pair was then left open or refused for: [`Why::Exhausted`] for its
//! share of the caller's budget, [`Why::Ceiling`] for [`PAIR_WORK`] ([`Grant`]); [`PIECES`]
//! pieces held, or another limit of a search's own reached with budget left, is
//! [`Why::Ceiling`] too ([`name_the_limit`], row `PF6377`).
//!
//! **A ball's net on a plane** (row `PF7719`). A Boolean writes a ball's net as its sphere only
//! where the net's side is proved over the face (row `PF6664`): a face that runs to a pole which
//! is one point by rounding only stays a net. Asked as a net, its piece at the pole is refused,
//! or its circle is traced to a claim too wide to clear the allowance. Where the faces lie needs no
//! side: the net is proved within `d` of its sphere on the strip at the pole too, so every point it
//! shares with a plane is within a bound of the closed form's circle (`ball_section`), the
//! circle carries that bound, and it is judged against both faces' trims as any closed form's
//! curve is. The circle is the whole ball's, though, and the net may be a patch of it: past the
//! net's rim a point's foot stops and tells no side, so a piece proved farther from the net than
//! its true points can lie from it is none of the face's, as a flat net's line is read past its
//! rim (a housing's corner ball, an eighth of its sphere, against the plane faces
//! the sphere runs on through). The net keeps what it owes: nothing here says which side of it
//! is out. The plane face may be a net proved flat too (a body written as nets, row `PF9540`):
//! its distance joins the ball's.
//!
//! **Two nets of one ball** (row `PF8328`). Two balls of one size on one centre, their poles apart, are
//! joined with a face of each beside the other: where one is a net, or both are, the general method is
//! asked where a surface meets itself and refuses. A net proved within `d` of its sphere, up to the
//! poles, is that sphere for where it lies, so the pair is one surface as two spheres on two frames are,
//! where the centres, the radii and the nets' distances differ by no more than the allowance together
//! (`one_ball`), and no pole of one is a pole of the other (two halves of a dome are asked as
//! before, by the bands of their meridians); the coincident rule above then scores each face's boundary on the other face's own
//! surface. No side is read, as beside a plane.
//!
//! **Two balls side by side** (row `PF8798`). The corner balls of a block rounded by nearly half its
//! width have their centres a hair apart. They meet in a circle that runs a hair off both faces' rims
//! all along, and clearing it of them took steps of that size. Two ball faces that share no vertex are
//! first read along the line of their centres (module `balls`): where a plane square to it has one
//! on each side, further apart than the allowance, nothing crosses. Any other pair is asked as before.
//!
//! **A ball's net on a wall** (row `PF7719`). The same net against a cylinder's wall, itself a
//! cylinder or a net proved one, where its poles are on the wall or a hair off it: the two nets
//! meet in a corner at the pole, and the general method cannot tell there whether the curve is in
//! the box. The points are a sphere's and a cylinder's, each within a proved distance, so the pair
//! is asked as those two (`ball_on_wall`), charted afresh: the sphere's axis along the line from the
//! cylinder's to its centre, the cylinder's cut on the side away from it. Where they are proved to
//! cross at more than 30 degrees all along, and to keep clear of the new poles, their curve is
//! traced once, whole, on those regular charts, carries what the nets may be off (that distance
//! over the sine), and is judged against both faces' trims as the ball's circle on a plane is, past
//! either net's rim too. Any other such pair is asked as before; both are decided before the trace,
//! and a refusal of the trace is the pair's answer. Where all they share is in a strip along the axis
//! no wider than the allowance (one radius on one axis, touching all along a circle, or a hair past
//! that) they touch at most as far as the width tells, which is no crossing; it does not prove them tangent.
//!
//! **Shells touching** (row `PF1120`, under [`Scope::Full`](crate::Scope) from
//! [`check`](crate::check) only). Two shells of one body meet only on topology they share: a
//! point loop's vertex, a vertex of two regions (BO25). A pair of faces with no shell in common
//! (neither side of one is a shell of the other) and no shared edge, which the crossing finds
//! clean, is asked once more, in one of two ways, chosen from whether they share a vertex.
//!
//! *No shared vertex* (row `PF6524`): the faces touch exactly where the least distance between
//! them, each closed and trimmed, is within the pair's allowance: `scx_bodyq::faces_contact`,
//! certified both ways. Its lower bounds hold every point of both faces (interiors, edges,
//! hole rims, vertices, poles and apexes), its upper bound is a point of each face, so a point
//! within the allowance of both faces and on neither, which can stand between faces nearly
//! twice the allowance apart, is no touch, and a touch at a positive gap is found where the
//! surfaces do not meet. The allowance carries both faces' accuracies once. A bracket closed
//! to [`NEAR`]` allowed` still holding the allowance is undecided.
//!
//! *A shared vertex*: every item the crossing scored, its contact curves (tangent curves, and
//! a traced branch bound only to the surfaces) and its isolated points (tangent points, short
//! crossings, touches) are scored by `t(p) = min(sd_a(p), sd_b(p), |p - v| - r_v)` over the
//! vertices `v` the two faces share, `r_v` the vertex's reach (at least the zone) plus twice
//! the allowance. A lower bound past `-allowed` is [`Finding::ShellsTouch`]: a point of the
//! intersection within the allowance of both faces and held by no vertex. An upper bound
//! within it is clean, a bracket that holds it is undecided ([`Undecided::ShellsTouch`]). The
//! search is the crossing's, every score lifted by twice the allowance so that its threshold
//! is the allowance; the edge distance and the short-cut in uv bound scores from above by zero
//! at best and are not asked.
//!
//! Two faces that leave a shared vertex at a small angle stay within the allowance of each other
//! for some way past what the vertex's reach holds. That is excused only where every edge of the
//! two is proved to leave the other face (module `rims`): then no point of a crossing line is a
//! contact but the vertex's own, and what tangent contacts there are stand alone. A pair with an
//! edge not proved to leave keeps its touch, or stays undecided (row `PF6547`).
//!
//! A pair of faces of one shell is not asked, but by [`Touching::Any`]
//! ([`faces_touch_pairs`](crate::faces_touch_pairs)). Separate shells without a shared vertex retain
//! the complete rim in the general intersector, unless their cells prove the two faces apart
//! (module `parted`; not asked where both faces fill the uv boxes the intersector is asked
//! over), further than any touch. At a shared vertex the corner strips still bound the pinch
//! (row PF2470) and the remaining intersection is scored against the vertex reach, except
//! that two flat faces (planes, or nets proved flat) at an angle are asked whole, as their
//! planes ([`crossing_planes`], row `PF6386`): the strips would take a contact along a rim
//! from that vertex with them. On any other traced pair the rims are asked first, by their
//! distance from the other face (module `rims`, row `PF6988`): where they are clear a branch
//! beside one is on its way out from the vertex, and no contact (row `PF7315`).
//!
//! **Surfaces that run on past a shared vertex** (row `PF8567`). A loft's two walls beside a
//! seam line are two nets that meet smoothly all along it. A bore that takes the seam away but
//! for one end leaves the faces that vertex alone in common, yet their uv boxes both still reach
//! the whole line, and the general intersector, asked there, refuses it as a contact of every
//! order (`DegenerateForm`). The faces stand apart but at the vertex, the line itself trimmed
//! off. So where two faces share vertices and no edge, and at one of them the second surface's
//! tangent plane keeps within the allowance of the first's for the length of the smaller face
//! ([`corner::runs_on`]), each ask is first given to the two faces' cells (module `parted`), a
//! cell with no point of its face dropped: an ask is left out where every pair of cells is
//! proved further apart than the reach, or has one inside a shared vertex's ball. The ball's
//! radius is the allowance less the vertex's gap, so a common point in it is within the allowance
//! of an edge that ends there, on one face or the other: no crossing.
//!
//! **Budget** (74 R6): each pair in order gets an equal share of what is left; each piece
//! scored costs one unit and the foot and edge searches inside it charge their own.
//! No pair is granted over [`PAIR_WORK`] of its share, however large the check's budget (row
//! `PF6737`): a pair that would go on past it is [`Why::Ceiling`], its two faces named, and the
//! rest are checked. Two nets that a plane through their shared edges may part have a part of the
//! grant set aside for that proof (`band::crease::halves`), which is asked last, of a pair the
//! search leaves undecided. A pair the search decides pays at most for the reading of the poles and shared
//! edges that says whether to set it aside.
//! A check is clean only where every pair was proved, by its search or by that proof, whatever the
//! budget was: a pair whose search ran out of its grant may still be proved on the part set aside, and a
//! pair neither proves is open for the grant's limit.

use core::cell::OnceCell;
use core::cmp::Ordering;
use core::convert::Infallible;
use core::f64::consts::{FRAC_PI_2, PI};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, VecDeque};
use std::rc::Rc;
use std::sync::Arc;

use scx_bodyq::{BodyqError, ContactError, FaceUv, face_uv, faces_contact};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, UseGeom, UvSide, VertexId,
};
use scx_curve::circle_gap::{arc_apart, arc_gap, circle_on_arc};
use scx_curve::{Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::{coincidence_reach_3d, rounding_of_copies};
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis, closure};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Contact, Intersection, IntersectionCurve};
use scx_ssi::general::{
    self, Away, Branch, CurveBound, March, OnSurface, SharedRegion, Traced, Withheld,
};
use scx_surface::certificate::{Analytic, Proof, on_analytic};
use scx_surface::{
    Aim, Bracket, Closed, GapError, RecognizeKinds, Short, Surface, SurfaceError, curve_curve_gap,
    point_curve_gap, recognize_kinds,
};

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, VanishingTouch, Why};
use crate::gaps::{Found, Lifts, NEAR};
use crate::{Fold, fold};

use self::band::crease::halves::{self, HalvesEnd, halves_clean};
use self::conic_at::ConicAt;
use self::corner::Local;

mod asks;
mod balls;
mod band;
mod beside;
mod cone;
mod conic_at;
mod corner;
#[cfg(test)]
mod crease_end;
mod cusp;
mod fan;
mod fitted;
mod flank;
mod hulls;
mod narrow;
mod necked;
mod node;
mod opposite;
mod parted;
mod quadratic_joint;
mod rims;
mod ruling;
mod shallow;
mod side;
mod wedge;

pub(crate) use self::band::speeds;

/// The uv box a pair asks of face `f`: its [`Face::uv_box`], the hull of its pcurves'
/// enclosures, unless `f` is on a torus and that box spans more than a turn in either
/// direction, which no region on one chart does: a pcurve charted on a torus is enclosed
/// through its 3-D box, and the box of an arc a third of the way round holds points near the
/// axis, over which the tube's angle is every angle (row `PF4570`, a round's offset on its
/// torus beside a thread's flank: a tube angle box of 1.25 turns, which the general
/// intersector could not cover in its share). Then the region's own enclosure
/// ([`Face::uv_enclosure`], as tight as its extent), decided from the box before anything
/// is asked.
///
/// A face on a cone always asks its enclosure: a rim charted through turned frames is enclosed
/// loosely, and the box then passes the cone's end (row `PF6786`, by 0.263 of a height of 5). Past
/// it the walls may meet as they do not on the face: a rod's far crossing of a cone runs on there
/// into the crescent beside their shared ruling, and the pair had no closed form.
/// On a cylinder, pulling a space curve's box back through a rotated frame can
/// overstate the axial range by more than the gap to a cap. The extended cylinder
/// then meets the cap plane beyond the trim. Request the region enclosure for
/// these charted curves against a plane only. Changing the domain
/// against another curved surface can move a branch endpoint at a
/// contact or a pole. Preserve those domains and ordinary line trims.
/// perf: the pcurve extents are cached per face.
fn asked_box(
    f: Face<'_>,
    against_plane: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, CheckError> {
    let Some(bx) = f.uv_box() else {
        return Ok(None);
    };
    // a turn is 1 in both directions; past it by more than its rounding
    let past = |w: f64| w - 1.0 > 1e-9;
    let loose = match f.surface() {
        Surface::Cone(_) => true,
        Surface::Cylinder(_) if against_plane => charted(f),
        Surface::Torus(_) => past(bx.x_max() - bx.x_min()) || past(bx.y_max() - bx.y_min()),
        _ => false,
    };
    if loose {
        return enclosed_box(f, bx, budget, stop);
    }
    Ok(Some(bx))
}

/// The region enclosure of `f` ([`Face::uv_enclosure`]), else its box `bx`.
fn enclosed_box(
    f: Face<'_>,
    bx: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, CheckError> {
    match f.uv_enclosure_within(budget, stop) {
        Ok(tight) => Ok(tight.or(Some(bx))),
        Err(CurveError::Stopped) => Err(CheckError::Cancelled),
        // Do not retry a spent search with the loose box. The pair
        // driver names the caller or pair limit from the failed charge.
        Err(_) => Ok(None),
    }
}

/// [`asked_box`] of `f` against `other`. Two tubes alike and level ([`level_tubes`]) ask their
/// charted faces' enclosures: a round that ends on the tube's top has its rims charted there, whose
/// boxes pass the top (by a fifth of a turn, issue #636), and past it the tubes have a second
/// section, through the corners of the faces.
// perf: a few products for a pair of tori; the pcurve extents are cached per face.
fn pair_box(
    f: Face<'_>,
    other: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, CheckError> {
    if level_tubes(f.surface(), other.surface())
        && charted(f)
        && let Some(bx) = f.uv_box()
    {
        return enclosed_box(f, bx, budget, stop);
    }
    asked_box(
        f,
        matches!(other.surface(), Surface::Plane(_)),
        budget,
        stop,
    )
}

/// Whether a use of `f` has its pcurve read through the chart.
fn charted(f: Face<'_>) -> bool {
    f.uses().any(|u| {
        matches!(
            u.geom(),
            UseGeom::Pcurve {
                curve: Curve2::OnChart(_),
                ..
            }
        )
    })
}

/// Whether `a` and `b` are tori of one tube radius on parallel axes, their centres level, each to
/// the roundings of its place: the pair `scx_ssi::analytic` answers on the outside of both.
fn level_tubes(a: &Surface, b: &Surface) -> bool {
    let (Surface::Torus(a), Surface::Torus(b)) = (a, b) else {
        return false;
    };
    let (z, between) = (
        Vec3::from(a.frame().z()),
        b.frame().origin() - a.frame().origin(),
    );
    let size = a.frame().origin().to_vec().length()
        + b.frame().origin().to_vec().length()
        + a.major().mm()
        + b.major().mm();
    let near = 1e-12 * size;
    (a.minor().mm() - b.minor().mm()).abs() <= near
        && between.dot(z).abs() <= near
        && z.cross(Vec3::from(b.frame().z())).length() <= 1e-12
}

/// The most work units one pair of faces may spend, whatever the check's budget (whose default
/// is no limit): a pair that would spend more is left undecided with its faces named, so a check
/// always ends (row `PF6737`). A larger budget grants it no more, so the limit is the search's
/// own ([`Why::Ceiling`], row `PF6377`). A stop for a search that does not converge,
/// some minutes of work, not a tolerance: it only leaves a pair undecided.
pub(crate) const PAIR_WORK: u64 = 1 << 24;

/// What one pair of faces may spend, and whose limit that is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Grant {
    units: u64,
    /// The cause of a proof lost to it, or to a part of it (an edge's share, `band`):
    /// [`Why::Exhausted`] where the caller's budget set it, and a larger one grants more;
    /// [`Why::Ceiling`] where the cap did.
    limit: Why,
}

impl Grant {
    /// The pair's fair share of what is left of the caller's budget, no more than `cap`.
    const fn of(fair: u64, cap: u64) -> Self {
        if fair < cap {
            Self {
                units: fair,
                limit: Why::Exhausted,
            }
        } else {
            Self {
                units: cap,
                limit: Why::Ceiling,
            }
        }
    }
}

/// The most pieces one pair's search holds: past it the pair is undecided
/// ([`Why::Ceiling`]), whatever budget is left. A curve that runs along another
/// face's boundary without sharing its edge keeps `f` near zero over its whole length and
/// would otherwise be cut to the allowance (lengths over `2^16` allowances).
pub(crate) const PIECES: usize = 1 << 16;

/// The samples of a shared edge that must lie on an intersection curve for the curve to be
/// taken to follow the edge there.
const FOLLOW_SAMPLES: usize = 9;

/// The most uv cells one item is cut into by the short-cut in uv before the pair goes to
/// the search in space.
const UV_CELLS: usize = 64;

/// The share of the allowance a traced branch's certificate is asked for
/// (`general::intersect`'s `within`). A branch's claim is three times what its certificate
/// states, so at this share an exact certificate leaves the bracket `3/8` of the
/// allowance wide either way: a crossing at a tenth of the allowance is still proved
/// clean and one at twice it still found.
pub(crate) const WITHIN: f64 = 1.0 / 16.0;

/// How many times what the surfaces alone need a pair's allowance is where its records are loose
/// (module doc, "Loose records"): under it the second ask would be the first's over again.
const LOOSE: f64 = 4.0;

/// Whether `t` names a shared piece of two surfaces one of which is a net.
fn names_a_net_shared(t: &Traced, s: [&Surface; 2]) -> bool {
    !t.coincident.is_empty() && s.iter().any(|x| matches!(x, Surface::Nurbs(_)))
}

/// Three times the width of the narrow rim strips (beside a seam or a collapsed point) the
/// general intersector is not asked about, as a share of the allowance (module doc):
/// [`NEAR`], the width the verdict already leaves to [`Why::AtAllowance`].
pub(crate) const RIM: f64 = NEAR;

/// Which pairs of faces that share no edge are asked whether they touch, besides whether they
/// cross (module doc, "Shells touching").
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Touching {
    /// None.
    Unasked,
    /// Those with no shell in common: shells of one body meet only on topology they share.
    ShellsApart,
    /// Every one, whatever its shells: for a caller joining bodies, to know whether one face
    /// runs along an edge of the other (row `PF6547`).
    Any,
}

/// Every crossing of two faces of `body`, and every pair that touches of those `touch`
/// names
/// (see the module doc). Never a false finding, and never an error but the stop.
pub(crate) fn run(
    body: &Brep,
    touch: Touching,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    run_pairs(body, &pairs(body), touch, budget, stop)
}

/// The crossings of the given pairs of faces of `body`, each asked as [`run`] asks it (the
/// lower id first), in the order given; a pair naming a face the body lacks is skipped.
pub(crate) fn run_pairs(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    touch: Touching,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    run_pairs_marched(body, pairs, touch, March::PROVED, budget, stop)
}

/// [`run_pairs`] with the general intersector's march `march` ([`general::March`]): the same
/// answer under [`March::PROVED`]; under a sampled march, each branch the general intersector
/// traces is taken by the pin's span test, so the findings are what those samples read
/// (row `PF3871`, for a caller's sampled arm).
pub(crate) fn run_pairs_marched(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    touch: Touching,
    march: March,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    run_pairs_lifted(body, pairs, touch, march, Lifts::SEARCHED, budget, stop)
}

/// [`run_pairs_marched`] with each band's trims read as `lifts` says
/// ([`gaps::trim_bound_by`](crate::gaps::trim_bound_by)): the same answer under
/// [`Lifts::SEARCHED`]; under [`Lifts::sampled`] a costly use's lift is what the pin's trim
/// samples read, so the bands, and the findings, are what those samples allow (row `PF4905`,
/// for a caller's sampled arm).
pub(crate) fn run_pairs_lifted(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    touch: Touching,
    march: March,
    lifts: Lifts,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    run_pairs_capped(body, pairs, touch, march, lifts, PAIR_WORK, budget, stop)
}

/// [`run_pairs_lifted`] with no pair granted over `cap` units ([`PAIR_WORK`] there).
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_pairs_capped(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    touch: Touching,
    march: March,
    lifts: Lifts,
    cap: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let mut out = Found::default();
    let n = pairs.len();
    // What the crease proofs of all the pairs may spend, settled before the first is asked.
    let mut creases = budget.remaining() / CREASE_SHARE;
    // Each face's surface as the general intersector is asked it ([`as_asked`]), made at its
    // first pair that asks and kept for the rest (row PF3955): the same net in every pair, so
    // `cells` keeps a net's cells for its other pairs as it keeps a face's own surface's.
    let mut asked = AskedNets::new();
    for &(a, b) in pairs {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        asked.extend([a, b].map(|f| (f, OnceCell::new())));
    }
    // Each face's speeds over its box, worked out at its first pair and kept for the rest
    // (`band::AxisSpeeds`): a face is asked as the same surface over the same box in every
    // pair it is in, and its bands read the same surface in every pair (its definition or
    // its net, `pair`), keyed by whether it is the definition.
    let mut speeds = BTreeMap::new();
    // Each NURBS face's plane or cylinder where it is proved on one ([`read_as`]), read at its
    // first pair that asks and kept for the rest.
    let mut flats = BTreeMap::new();
    let bands = cone::Cache::default();
    // Each NURBS face's whole knot spans and its heights as the crease proof reads them
    // ([`band::crease::Kept`]), kept for its other pairs.
    let mut spans = BTreeMap::new();
    // Each face's speeds over a box as the corner holes size it, kept for its other pairs.
    let mut kept_speeds = band::KeptSpeeds::default();
    // Each face's cells over each box it is asked over, and their box tree, as the general
    // intersector reads them ([`general::KeptCells`], row PF3428), kept for its other pairs.
    let mut cells = general::KeptCells::marched(march);
    // Each face's other uses' pcurve boxes as the tubes read them ([`band::KeptBoxes`], row
    // PF3710), kept for its other edges and pairs.
    let mut boxes = band::KeptBoxes::default();
    // Each face's boundary edges and their boxes ([`bounds`]), and the face's own box, read at
    // its first pair and kept for the rest (row PF3955: the edges' enclosures were read again
    // for every pair; row PF4464: the face's box reads every record of its rim).
    let mut edges = BTreeMap::new();
    // Each face's bounds over the narrow ends it tries ([`narrow::ends`]), kept for its other
    // pairs at any room (row PF3955).
    let mut ends = NarrowEnds::default();
    let zone = body.resolution().zone().mm();
    for (i, &(a, b)) in pairs.iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let (a, b) = (a.min(b), a.max(b));
        let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        let grant = Grant::of(budget.remaining() / (n - i) as u64, cap);
        let mut sub = Budget::new(grant.units);
        let (before, found, owing) = (out.undecided.len(), out.list.len(), out.owed.len());
        let crease = (grant.units / CREASE_SHARE).min(creases);
        out.asked = crate::gaps::PairAsked {
            crease,
            ..Default::default()
        };
        let result = pair(
            body,
            fa,
            fb,
            touch,
            &mut speeds,
            &mut flats,
            &bands,
            &mut spans,
            &mut kept_speeds,
            &asked,
            &mut cells,
            &mut boxes,
            lifts,
            &mut edges,
            &mut ends,
            &mut sub,
            stop,
            &mut out,
        );
        // Also settle work done before a cancellation in this pair.
        let (spent, left) = without_the_share(&sub, &out.asked);
        budget.record(spent);
        creases = creases.saturating_sub(crease - out.asked.crease);
        result?;
        // A band ends at a set flag as at a spent grant: no answer is made of it.
        stop.check().map_err(|_| CheckError::Cancelled)?;
        // A charge that fails is recorded, so it leaves more used than the grant holds.
        let mut short = out.asked.short || sub.used() > grant.units;
        let allowed = out.asked.allowed;
        // A finding stands whatever else is open, and a tied fold (`FacesTangent`) was never asked.
        let open = out.list.len() == found
            && (out.undecided.iter().skip(before))
                .any(|u| !matches!(u, Undecided::FacesTangent { .. }));
        if let Some((_, shared)) = out.asked.last.take().filter(|_| open) {
            let mut own = Budget::new(left);
            let from = (before, owing);
            let ended = settled_last(
                [fa, fb],
                &shared,
                zone,
                &mut spans,
                from,
                &mut own,
                stop,
                &mut out,
            );
            budget.record(own.used().min(own.limit()));
            short |= !ended?;
        }
        let lost = short.then_some(grant.limit);
        for u in out.undecided.iter_mut().skip(before) {
            name_the_limit(u, lost, allowed);
        }
    }
    Ok(out)
}

/// A proof within the units set aside for it (`PairAsked::crease`): one that does not come out in
/// them leaves the pair to the search, which has the rest of the grant. Run out, it is a proof
/// lost to the grant (`PairAsked::short`), as a band's is.
fn on_share<T>(
    budget: &mut Budget,
    asked: &mut crate::gaps::PairAsked,
    proof: impl FnOnce(&mut Budget) -> T,
) -> T {
    let share = asked.crease.min(budget.remaining());
    let mut own = Budget::new(share);
    let proved = proof(&mut own);
    asked.short |= own.used() > share;
    let spent = own.used().min(share);
    asked.crease -= spent;
    budget.record(spent);
    proved
}

/// [`band::crease::plane_crease_clean`] [`on_share`].
fn crease_clean<'b>(
    faces: [Face<'b>; 2],
    shared: &[EdgeId],
    zone: f64,
    spans: &mut BTreeMap<FaceId, band::crease::Kept<'b>>,
    most: band::crease::Cells,
    budget: &mut Budget,
    asked: &mut crate::gaps::PairAsked,
) -> bool {
    let allowed = asked.allowed;
    on_share(budget, asked, |own| {
        band::crease::plane_crease_clean(faces, shared, allowed, zone, spans, most, own)
    })
}

/// Asks of a pair the search left undecided whether a plane through its `shared` edges parts the two
/// nets ([`halves_clean`]), on `budget`, what is left of the pair's grant. Where it does, the pair is
/// clean, however its search ended: what `out` holds open of it, from `before` on, goes, and what the
/// search's answer would owe, from `owing` on. Else the pair stays as the search left it. False
/// where the budget ran out here.
///
/// perf: such a pair pays for this on top of its search, up to `halves::WORK` units on each net. A pair
/// the search decides is not asked, and pays for [`keep_for_last`] alone.
///
/// # Errors
///
/// [`CheckError::Cancelled`] where the caller stopped the check.
#[allow(clippy::too_many_arguments)]
fn settled_last<'b>(
    faces: [Face<'b>; 2],
    shared: &[EdgeId],
    zone: f64,
    spans: &mut BTreeMap<FaceId, band::crease::Kept<'b>>,
    (before, owing): (usize, usize),
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<bool, CheckError> {
    let allowed = out.asked.allowed;
    #[cfg(test)]
    let handed = budget.remaining();
    let ended = halves_clean(faces, shared, allowed, zone, spans, budget, stop);
    #[cfg(test)]
    {
        out.asked.settled = Some((handed, ended == Ok(true)));
    }
    match ended {
        Ok(true) => {
            out.undecided.truncate(before);
            out.owed.truncate(owing);
            Ok(true)
        }
        Ok(false) => Ok(true),
        Err(HalvesEnd::Exhausted) => Ok(false),
        Err(HalvesEnd::Cancelled) => Err(CheckError::Cancelled),
    }
}

/// Sets units of a pair's grant aside for [`settled_last`], before the search has them, and notes the
/// pair for it: at most [`halves::SHARE`], a part [`HALVES_SHARE`] of the grant and half of what is left
/// once this has been paid for, so what is set aside is never spent. `budget` is the grant.
///
/// perf: a grant with [`AMPLE`] units left sets them aside unread. Else every such pair, the search
/// decides it or not, pays for [`halves::may_part`]: a unit for every 64 poles of both nets and a few for
/// each shared edge. Where that says no nothing is set aside, and the proof is not asked.
///
/// # Errors
///
/// As [`halves::may_part`]; nothing is set aside then.
fn keep_for_last(
    faces: [Face<'_>; 2],
    shared: &Arc<Vec<EdgeId>>,
    budget: &mut Budget,
    stop: &Stop,
    asked: &mut crate::gaps::PairAsked,
) -> Result<(), HalvesEnd> {
    if budget.remaining() < AMPLE && !halves::may_part(faces, shared, asked.allowed, budget, stop)?
    {
        return Ok(());
    }
    let share = halves::SHARE
        .min(budget.limit() / HALVES_SHARE)
        .min(budget.remaining() / 2);
    budget.charge(share).map_err(|_| HalvesEnd::Exhausted)?;
    asked.last = Some((share, Arc::clone(shared)));
    Ok(())
}

/// What a pair has spent of its grant, less what [`keep_for_last`] set aside of it unspent, and what is
/// left: that and what the search left over.
fn without_the_share(grant: &Budget, asked: &crate::gaps::PairAsked) -> (u64, u64) {
    let aside = asked.last.as_ref().map_or(0, |l| l.0);
    let spent = grant.used().min(grant.limit()).saturating_sub(aside);
    (spent, grant.limit() - spent)
}

/// The part of a pair's grant kept for [`halves_clean`]: at most one in this many, and at most
/// [`halves::SHARE`] units (a choice of method). Under the cap on a
/// pair ([`PAIR_WORK`]) that is less than a hundredth of it.
const HALVES_SHARE: u64 = 4;

/// A grant whose share for [`halves_clean`] is a sixty-fourth of it or less: it is set aside unread.
const AMPLE: u64 = 64 * halves::SHARE;

/// The part of the budget the crease proofs of a check may spend, and of its grant one pair's: at
/// most one in this many, settled before anything is asked, so that the search has as much (a
/// choice of method). It binds under a small budget only: the proof stops at its own count of
/// cells, some thousands of units.
const CREASE_SHARE: u64 = 2;

/// Names whose limit left a pair of faces open. A pair that lost any proof to its grant
/// (`lost`: a charge failed, on the grant or on a part of it, whose limit is
/// [`Grant::limit`]) is open for that limit, whatever its last question said: more work may
/// prove what was lost, a band whose absence refuses the pair among it. With no charge failed,
/// an [`Why::Exhausted`] is a search's own limit, [`Why::Ceiling`], and every other cause stands.
fn name_the_limit(open: &mut Undecided, lost: Option<Why>, allowed: f64) {
    match (&mut *open, lost) {
        (Undecided::FacesCross { why, .. } | Undecided::ShellsTouch { why, .. }, _) => {
            if let Some(limit) = lost {
                *why = limit;
            } else if *why == Why::Exhausted {
                *why = Why::Ceiling;
            }
        }
        (
            &mut (Undecided::SsiRefused { a, b, .. } | Undecided::FacesTangent { a, b, .. }),
            Some(why),
        ) => {
            *open = Undecided::FacesCross {
                a,
                b,
                depth: whole(),
                allowed: Length::from_mm(allowed),
                why,
            };
        }
        _ => {}
    }
}

/// Each face's surface as asked ([`as_asked`]) and its pad, made once for all its pairs.
type AskedNets<'b> = BTreeMap<FaceId, OnceCell<(Cow<'b, Surface>, f64)>>;

/// The surface `f` is asked as, and its pad ([`asked_within`]): the one kept in `asked` for all
/// its pairs, borrowed, so the intersector keeps its cells; made for this pair alone where
/// `asked` has no place for the face.
///
/// # Errors
///
/// As [`asked_within`].
fn kept_net<'n, 'b: 'n>(
    asked: &'n AskedNets<'b>,
    f: Face<'b>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Cow<'n, Surface>, f64), Halt> {
    let Some(kept) = asked.get(&f.id()) else {
        let (net, pad) = asked_within(f.surface(), budget, stop)?;
        return Ok((Cow::Owned(net.into_owned()), pad));
    };
    let (net, pad) = if let Some(made) = kept.get() {
        made
    } else {
        let made = asked_within(f.surface(), budget, stop)?;
        kept.get_or_init(|| made)
    };
    Ok((Cow::Borrowed(&**net), *pad))
}

/// [`as_asked`] with a pad that is a bound: where the net states an estimate its gap is proved
/// ([`scx_surface::Procedural::proved_gap`], row PF7071), and a net with no bound is not asked
/// for the face, which stands as it is. A check proves whatever the mode its body was made in.
///
/// # Errors
///
/// The budget's and the stop's, from that proof.
fn asked_within<'s>(
    s: &'s Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Cow<'s, Surface>, f64), Halt> {
    let (net, pad) = as_asked(s);
    match s {
        Surface::Procedural(p) if p.pad_is_estimate() => {
            let gap = p.proved_gap(budget, stop).map_err(|e| match e {
                SurfaceError::Exhausted(_) => Halt::Exhausted,
                SurfaceError::Stopped => Halt::Cancelled,
                _ => Halt::Enclosure,
            })?;
            Ok(if gap.is_finite() {
                (net, gap)
            } else {
                (Cow::Borrowed(s), 0.0)
            })
        }
        _ => Ok((net, pad)),
    }
}

/// The pairs whose boxes meet, and every pair with a face that has no box, each once, the
/// lower id first, in order.
pub(crate) fn pairs(body: &Brep) -> Vec<(FaceId, FaceId)> {
    // The full query visits every face, so take the grown boxes from
    // the same tree that will be searched. Rebuilding each box here
    // repeats the enclosure of trimmed spline patches. The tree stores
    // the exact face_box values, including unresolved faces separately.
    let tree = body.face_tree();
    let mut pairs = Vec::new();
    if let Some(root) = tree.root() {
        for &(x, bx) in root.faces() {
            for b in body.faces_meeting(bx) {
                let y = b.id();
                if x < y {
                    pairs.push((x, y));
                }
            }
        }
    }
    for &x in tree.unboxed() {
        for y in body.faces().map(Face::id).filter(|&y| x < y) {
            pairs.push((x, y));
        }
    }
    pairs.sort_unstable();
    pairs
}

/// Query only the supplied faces, always against the whole body. Box
/// intersection is symmetric. A face without a box meets every face,
/// even when none of the other faces is in the query.
pub(crate) fn pairs_at<'b>(
    body: &'b Brep,
    faces: impl Iterator<Item = Face<'b>>,
) -> Vec<(FaceId, FaceId)> {
    let free = |_| Ok::<_, Infallible>(());
    let Ok(all) = pairs_at_by(body, faces, free, |_, _| true);
    all
}

/// [`pairs_at`] for a caller that pays, of the pairs `keep` answers for alone. `pay` is told how many
/// faces or boxes are looked at next, before they are: each face of `faces` and its uses, each box its search
/// comes to, and so each pair, kept or not, before it is asked of `keep` and before it is listed. A pair of
/// two faces of `faces` is come to from both. A first building of the body's boxes is not told
/// ([`Brep::read_boxes_by`]).
///
/// # Errors
///
/// The one `pay` gives, which ends the search.
pub(crate) fn pairs_at_by<'b, E>(
    body: &'b Brep,
    faces: impl Iterator<Item = Face<'b>>,
    mut pay: impl FnMut(usize) -> Result<(), E>,
    mut keep: impl FnMut(Face<'_>, Face<'_>) -> bool,
) -> Result<Vec<(FaceId, FaceId)>, E> {
    let mut set = BTreeSet::new();
    let mut live: Option<Vec<Face<'b>>> = None;
    for a in faces {
        pay(1)?;
        for l in a.loops() {
            pay(1 + l.uses().len())?;
        }
        let x = a.id();
        let mut add = |b: Face<'_>| {
            let y = b.id();
            if x != y && keep(a, b) {
                set.insert((x.min(y), x.max(y)));
            }
        };
        if let Some(bx) = a.bounding_box() {
            body.walk_faces_meeting(bx, &mut pay, add)?;
        } else {
            // listed once: a walk of the table steps over the freed slots too
            for b in live.get_or_insert_with(|| body.faces().collect()) {
                pay(1)?;
                add(*b);
            }
        }
    }
    Ok(set.into_iter().collect())
}

/// Each face's bounds over the narrow ends it tries ([`narrow::Reads`]), for the face's
/// other pairs: its net and uv box are the face's own in every pair, and a bound does not
/// depend on the room, so every pair reads the ends a fresh read would at its own room, and
/// is charged the same work (`narrow` module doc, "Bounds kept").
#[derive(Default)]
struct NarrowEnds(BTreeMap<FaceId, narrow::Reads>);

impl NarrowEnds {
    fn ends(
        &mut self,
        face: Face<'_>,
        surface: &Surface,
        uv: Extent2d,
        room: f64,
        budget: &mut Budget,
    ) -> Vec<Extent2d> {
        let reads = self.0.entry(face.id()).or_default();
        narrow::ends_kept(face, surface, uv, room, reads, budget)
    }
}

/// A boundary edge of a face: its curve, interval and certified box, and its pcurve on the
/// face (over the same interval).
#[derive(Clone)]
struct Bound<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    over: Extent1d,
    bx: [Ivl; 3],
    uv: Option<&'a Curve2>,
}

/// A face's [`bounds`], with the boxes of their curves' points at each interval's two ends,
/// in the bounds' order (`Pair::outside` reads them; row PF4464: they were enclosed and
/// gathered again for every pair). Reads as the list of bounds.
struct Bounds<'a> {
    list: Vec<Bound<'a>>,
    /// Only the general search needs boundary-end distances.
    /// A shared face owns at most one immutable index. Construct it
    /// on the first query, from the bounds in their original order.
    endpoints: OnceCell<EndIndex>,
    /// Whether the face fills its window ([`parted::fills`]), kept for its other pairs.
    fills: OnceCell<(Extent2d, bool)>,
    reach: OnceCell<Option<f64>>,
}

impl Bounds<'_> {
    fn endpoints(&self) -> &EndIndex {
        self.endpoints.get_or_init(|| {
            let ends = self
                .list
                .iter()
                .flat_map(|b| {
                    [b.over.min(), b.over.max()].map(|t| boxed(b.curve.point_over(Ivl::new(t, t))))
                })
                .collect();
            EndIndex::new(ends)
        })
    }
}

struct EndIndex {
    ends: Vec<[Ivl; 3]>,
    /// The ends' indices by the low side of their boxes along x ([`Self::nearest_end`]).
    by_x: Vec<(f64, usize)>,
    /// Whether an end's box has no low side along x to sort by (read every end then).
    unsorted: bool,
}

impl EndIndex {
    fn new(ends: Vec<[Ivl; 3]>) -> Self {
        let mut by_x: Vec<(f64, usize)> = ends.iter().map(|e| e[0].lo).zip(0..).collect();
        by_x.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let unsorted = by_x.iter().any(|(x, _)| x.is_nan());
        Self {
            ends,
            by_x,
            unsorted,
        }
    }

    /// The end whose box is least far ([`boxes_far`]) from `p`, within `allowed`, with that
    /// distance; the first in [`Self::ends`]' order among equals. Read from the ends whose
    /// boxes start along x within twice `allowed` of `p`'s high side: `boxes_far` is at least
    /// `|p.x.hi - x.lo|`, so no other is within `allowed` (row PF4464: every end of a face of
    /// thousands of holes was measured for each piece trimmed).
    fn nearest_end(&self, p: &[Ivl; 3], allowed: f64) -> Option<(f64, usize)> {
        let at = p[0].hi;
        let slack = 2.0 * allowed.abs() + 1e-9 * at.abs().max(1.0);
        let (lo, hi) = (at - slack, at + slack);
        // Without a finite window, or with an end unsorted, every end is read.
        let window = if self.unsorted || !(lo.is_finite() && hi.is_finite()) {
            self.by_x.as_slice()
        } else {
            let first = self.by_x.partition_point(|&(x, _)| x < lo);
            let last = self.by_x.partition_point(|&(x, _)| x <= hi);
            self.by_x.get(first..last.max(first)).unwrap_or_default()
        };
        window
            .iter()
            .filter_map(|&(_, i)| Some((boxes_far(p, self.ends.get(i)?), i)))
            .filter(|&(d, _)| d <= allowed)
            .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
    }
}

impl<'a> core::ops::Deref for Bounds<'a> {
    type Target = [Bound<'a>];

    fn deref(&self) -> &[Bound<'a>] {
        &self.list
    }
}

/// Whether `e` is a seam of `face`: used more than once, by this face alone. A sheet's free edge,
/// used once, bounds it. Read from the edge's fins, which name their faces (row PF4464: each use
/// found behind a fin scans its face's loops, thousands of uses on a plate of many holes).
fn seam(e: Edge<'_>, face: Face<'_>) -> bool {
    e.fins().len() > 1 && e.fins().all(|fin| fin.face == face.id())
}

/// Whether every use of `face` is a pcurve of an edge with a curve: then its boundary in uv
/// is pcurves whose images lie near edges' curves: [`bounds`]' (a seam's two pcurves part
/// no side from another), and nothing else (`Pair::outside_trim`, row `PF2744`).
fn pcurves_on_curves(face: Face<'_>) -> bool {
    face.uses().all(|u| {
        matches!(u.geom(), UseGeom::Pcurve { .. })
            && matches!(u.edge().shape(), EdgeShape::Curve { .. })
    })
}

/// How far a trim of `face` may lie from its edge's curve: the largest of its uses' allowances
/// ([`crate::gaps::allowance`]); `None` where a use has no curve to lie near ([`pcurves_on_curves`]).
/// Read once a face and kept in its `bounds`; nothing is kept where the budget or the stop ends it.
// perf: a unit a use, once a face; every piece a pair asked read them all unpaid before
fn trims_reach(
    face: Face<'_>,
    bounds: &Bounds<'_>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Halt> {
    if let Some(&r) = bounds.reach.get() {
        return Ok(r);
    }
    let mut most = Some(0.0_f64);
    for u in face.uses() {
        spend(budget, stop)?;
        if !(matches!(u.geom(), UseGeom::Pcurve { .. })
            && matches!(u.edge().shape(), EdgeShape::Curve { .. }))
        {
            most = None;
            break;
        }
        most = most.map(|m| m.max(crate::gaps::allowance(u, zone)));
    }
    Ok(*bounds.reach.get_or_init(|| most))
}

/// The face's boundary edges: every edge with a curve that is not a [`seam`], each once.
/// `None` when one cannot be enclosed. Shared, so each pair of the face keeps it without a
/// copy (row PF4464).
fn bounds(face: Face<'_>) -> Option<Rc<Bounds<'_>>> {
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut out: Vec<Bound<'_>> = Vec::new();
    for l in face.loops() {
        for u in l.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if seen.contains(&e.id()) || seam(e, face) {
                continue;
            }
            seen.insert(e.id());
            // The edge owns a certified box over its actual interval,
            // including every interior knot, before accuracy growth.
            let bx = if matches!(curve, Curve::Nurbs(_))
                && let Some(b) = e.curve_box()
            {
                let (lo, hi) = (b.min(), b.max());
                [
                    Ivl::new(lo.x, hi.x),
                    Ivl::new(lo.y, hi.y),
                    Ivl::new(lo.z, hi.z),
                ]
            } else {
                let p = curve.enclose_over(interval.min(), interval.max());
                [p.x, p.y, p.z]
            };
            if !bx.iter().all(|c| c.is_finite()) {
                return None;
            }
            let uv = match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some(curve),
                UseGeom::Point(_) => None,
            };
            out.push(Bound {
                edge: e.id(),
                curve,
                over: *interval,
                bx,
                uv,
            });
        }
    }
    Some(Rc::new(Bounds {
        list: out,
        endpoints: OnceCell::new(),
        fills: OnceCell::new(),
        reach: OnceCell::new(),
    }))
}

/// [`analytic::intersect`] for two faces of a body, whose surfaces may go on over seams: a crossing
/// no deeper than the coincidence is read as the touch it is, on whichever side of a seam that lies
/// (row PF8112).
fn over_faces(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Closed<Intersection> {
    analytic::intersect_lens(
        a,
        ae,
        b,
        be,
        acc,
        res,
        analytic::Rims::default(),
        analytic::ThinLens::Touch,
        analytic::Places::Stated,
        analytic::Beyond::untold(),
    )
}

/// Whether a face is asked of `scx_ssi::analytic`'s closed forms: every surface but a NURBS
/// net. A procedural face reaches the closed forms the builder's intersector reads (a spindle
/// part, an extrusion or revolution cut by a plane, a screw wall on a cylinder's axis, ...),
/// each chosen from the two definitions before anything is solved, so the check and the
/// builder share one answer (PF1563); a pair with none answers [`Closed::General`] and goes
/// to the general intersector as before.
const fn analytic(s: &Surface) -> bool {
    !matches!(s, Surface::Nurbs(_))
}

/// Whether a pair is asked of `scx_ssi::analytic`'s closed forms: both faces [`analytic`],
/// or a procedural face against a NURBS net (a revolution's face and a net across the plane
/// of its end meridian, the builder's own answer there, row PF2641).
const fn asks_closed_forms(a: &Surface, b: &Surface) -> bool {
    (analytic(a) && analytic(b))
        || matches!(
            (a, b),
            (Surface::Procedural(_), Surface::Nurbs(_))
                | (Surface::Nurbs(_), Surface::Procedural(_))
        )
}

/// The analytic kind a face is read as at a smooth joint (module doc, "Flat faces as their
/// planes" and "A net on its partner's cylinder").
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Read {
    /// A plane: a plane face, or a NURBS face proved flat.
    Plane,
    /// A cylinder: a cylinder face, or a NURBS face proved on a cylinder.
    Cylinder,
}

impl Read {
    /// What the pair of `a` and `b` is read as: a cylinder where one is a cylinder and the
    /// other a NURBS net (the net read as a cylinder too); a plane otherwise (two nets, or a
    /// plane and a net, as row PF2832 reads them).
    const fn of(a: &Surface, b: &Surface) -> Self {
        match (a, b) {
            (Surface::Cylinder(_), Surface::Nurbs(_))
            | (Surface::Nurbs(_), Surface::Cylinder(_)) => Self::Cylinder,
            _ => Self::Plane,
        }
    }
}

/// `face`'s uv box clipped to its surface's domain: the box is grown by rounding past a
/// NURBS surface's own knots, so it is read inside (as `scx_bodyq`'s face recognition does).
fn inside_box(face: Face<'_>) -> Option<Extent2d> {
    let bx = face.uv_box()?;
    let dom = face.surface().domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => d.up_to_cut(lo, hi),
    };
    let (x0, x1) = clip(bx.x_min(), bx.x_max(), dom.u);
    let (y0, y1) = clip(bx.y_min(), bx.y_max(), dom.v);
    Extent2d::from_bounds(x0, y0, x1, y1)
}

/// A plane with all four points within d would put each of the
/// three chord vectors in a slab of half-width 2d around its parallel
/// vector space. Expanding det(x,y,z) in that normal direction gives
/// |det| <= 2d (|y cross z| + |z cross x| + |x cross y|).
/// A strict violation only rules out plane recognition. No crossing
/// decision is made here, and a failed bound retains the usual test.
fn outside_slab(n: &NurbsSurface<3>, area: Extent2d, d: f64) -> bool {
    let pick = |u: f64, v: f64| {
        Vec3::from_array(n.point_over([Ivl::from(u), Ivl::from(v)], [Approach::Above; 2]))
    };
    let (a, b, m) = (area.min(), area.max(), area.mid());
    let o = pick(a.x, a.y);
    let x = pick(b.x, a.y) - o;
    let y = pick(a.x, b.y) - o;
    let xy = x.cross(y);
    let area = xy.norm();
    let twice = Ivl::from(2.) * Ivl::from(d);
    let rejects = |z: Vec3<Ivl>| {
        let det = xy.dot(z);
        let limit = twice * (area + x.cross(z).norm() + y.cross(z).norm());
        det.lo.is_finite()
            && det.hi.is_finite()
            && det.lo <= det.hi
            && limit.hi.is_finite()
            && limit.hi >= 0.
            && det.mig() > limit.hi
    };
    rejects(pick(m.x, a.y) - o) || rejects(pick(a.x, m.y) - o) || rejects(pick(b.x, b.y) - o)
}

/// The surface of kind `kind` `face` lies on (module doc, "Flat faces as their planes" and "A
/// net on its partner's cylinder"): its own surface where that is of the kind; for a NURBS
/// face, the one `recognize_kinds` proves within the face's recorded accuracy (at least the
/// zone) of every point of its surface over its uv box, with nothing owed; else
/// `None` (none proved: the face is asked as itself, as before). The recognition's work is
/// charged to `budget`.
fn read_as(
    face: Face<'_>,
    kind: Read,
    zone: f64,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<Surface> {
    match (face.surface(), kind) {
        (Surface::Plane(_), Read::Plane) | (Surface::Cylinder(_), Read::Cylinder) => {
            return Some(face.surface().clone());
        }
        // A face with a collapsed edge's use or a point use (a pole chart's) is not read as
        // its plane: its normal vanishes at the pole, so the continuing-boundary proof
        // ([`Pair::beyond_flat`]) has no bound there. A cylinder's reading has no such proof.
        (Surface::Nurbs(_), Read::Plane) if pcurves_on_curves(face) => {}
        (Surface::Nurbs(_), Read::Cylinder) => {}
        _ => return None,
    }
    let over = inside_box(face)?;
    let bound = read_bound(face, zone);
    if let (Surface::Nurbs(n), Read::Plane) = (face.surface(), kind)
        && core::ptr::eq(n.as_ref(), n.formula())
        && budget.charge(6).is_ok()
        && outside_slab(n, over, bound)
    {
        return None;
    }
    let accuracy = Accuracy::new(Length::from_mm(bound))?;
    let kinds = match kind {
        Read::Plane => RecognizeKinds::Plane,
        Read::Cylinder => RecognizeKinds::Cylinder,
    };
    let mut own = Budget::new(budget.remaining());
    let found = recognize_kinds(face.surface(), &over, accuracy, kinds, &mut own, stop);
    // Whole, so a charge that failed on it has failed on the pair's budget too.
    budget.record(own.used());
    // None proved (none within the bound, or the recognition refused): not of the kind.
    match found {
        Ok(Some(r)) if r.owed.is_empty() && r.deviation.mm() <= bound => Some(r.surface),
        _ => None,
    }
}

/// The bound a NURBS face is read within at a smooth joint: the zone, or its recorded accuracy
/// where that is wider (module doc, "Flat faces as their planes"). A record inside the zone does
/// not narrow it: a face with no record is read within the zone, and one that states a gap of its
/// trims far inside the zone (an import's) is no other.
fn read_bound(face: Face<'_>, zone: f64) -> f64 {
    face.accuracy().map_or(zone, |a| a.length().mm().max(zone))
}

/// Whether `face` lies within its [`read_bound`] of `partner`, the surface the other face of a
/// smooth joint is read as (module doc, "On the partner's own surface"; row `PF3001`): true
/// for a face that is no NURBS net (it is read as itself); for a net, whether
/// [`on_analytic`] proves every point of its surface over its uv box clipped to its domain
/// ([`inside_box`]) within that bound of `partner` itself, with nothing owed. A refutation,
/// an undecided certificate, a partner of no analytic kind or a refusal is false: the pair is
/// then asked as before. The certificate's work is charged to `budget`.
fn on_partner(
    face: Face<'_>,
    partner: &Surface,
    zone: f64,
    stop: &Stop,
    budget: &mut Budget,
) -> bool {
    if !matches!(face.surface(), Surface::Nurbs(_)) {
        return true;
    }
    let Some(kind) = Analytic::of(partner) else {
        return false;
    };
    let Some(over) = inside_box(face) else {
        return false;
    };
    let Ok(Surface::Nurbs(net)) = face.surface().restrict(over) else {
        return false;
    };
    let bound = read_bound(face, zone);
    let Some(tol) = Accuracy::new(Length::from_mm(bound)) else {
        return false;
    };
    let mut own = Budget::new(budget.remaining());
    let proof = on_analytic(&net, &kind, tol, &mut own, stop);
    // Whole, so a charge that failed on it has failed on the pair's budget too.
    budget.record(own.used());
    matches!(proof, Ok(Proof::Proved { bound: b }) if b.mm() <= bound)
}

/// The plane `face` lies on, [`read_as`] a plane (module doc, "Flat faces as their planes").
#[cfg(test)]
fn flat(face: Face<'_>, zone: f64, stop: &Stop, budget: &mut Budget) -> Option<Surface> {
    read_as(face, Read::Plane, zone, stop, budget)
}

/// The box enclosing the points of `surface` over `uv` charted on the plane `plane` (their
/// orthogonal projections' coordinates along its frame's axes); `uv` itself where `surface`
/// is that plane. `None` where it cannot be enclosed.
fn plane_box(surface: &Surface, plane: &Surface, uv: Extent2d) -> Option<Extent2d> {
    let Surface::Plane(p) = plane else {
        return None;
    };
    if matches!(surface, Surface::Plane(_)) {
        return Some(uv);
    }
    let frame = p.frame();
    let o = frame.origin();
    let range = |d: Vec3| {
        let r = surface.along(d, uv)?.range;
        let at = Ivl::from(d.x) * Ivl::from(o.x)
            + Ivl::from(d.y) * Ivl::from(o.y)
            + Ivl::from(d.z) * Ivl::from(o.z);
        let r = r - at;
        r.is_finite().then_some(r)
    };
    let (x, y) = (range(frame.x().as_vec())?, range(frame.y().as_vec())?);
    Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)
}

/// The box in the cylinder `on`'s uv holding the points of `face`'s surface over its uv box
/// `uv`: `uv` itself where the face is that cylinder; for a NURBS face, the box holding its
/// net's control points over one period of `uv` ([`scx_surface::Cylinder::box_holding`]: the
/// net's points are in their hull, its weights being positive). `None` where it cannot be
/// enclosed.
fn cylinder_box(face: Face<'_>, on: &Surface, uv: Extent2d) -> Option<Extent2d> {
    let Surface::Cylinder(c) = on else {
        return None;
    };
    let surface = face.surface();
    if matches!(surface, Surface::Cylinder(_)) {
        return Some(uv);
    }
    let over = inside_box(face)?;
    let Surface::Nurbs(net) = surface
        .restrict(scx_surface::one_period(surface, over))
        .ok()?
    else {
        return None;
    };
    let points = net
        .points()
        .points()
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]));
    c.box_holding(points).map(|(bx, _)| bx)
}

/// Two spheres that are one sphere within `reach` (centres and radii together within it) on
/// frames whose axes the closed forms do not take as one (tilted by more than `reach` at the
/// radius): the second as the first's frame placed at its own centre, with its own radius and
/// sense, the same points, and the box holding it there, that sphere's whole domain (module
/// doc, "One sphere on two frames"; row `PF3090`). `None` for any other pair: it is asked as
/// itself, as before.
fn on_one_sphere(a: &Surface, b: &Surface, reach: f64) -> Option<(Surface, Extent2d)> {
    let (Surface::Sphere(sa), Surface::Sphere(sb)) = (a, b) else {
        return None;
    };
    let (fa, fb) = (sa.frame(), sb.frame());
    let (ra, rb) = (sa.radius().mm(), sb.radius().mm());
    let d = (fb.origin() - fa.origin()).length();
    if d + (ra - rb).abs() > reach {
        return None;
    }
    // The tilt the closed forms read (`scx_ssi` coaxial spheres): within `reach`, they chart
    // the pair on one axis themselves.
    let (za, zb) = (fa.z().as_vec(), fb.z().as_vec());
    let dir = zb.dot(za).signum();
    if (zb - za * dir).length() * rb <= reach {
        return None;
    }
    charted_as(sa, sb)
}

/// The sphere `b` on `a`'s axes at its own centre, with its own radius and sense: the same points;
/// and its whole domain.
fn charted_as(a: &scx_surface::Sphere, b: &scx_surface::Sphere) -> Option<(Surface, Extent2d)> {
    let axes = a.frame();
    let frame = Frame::new(b.frame().origin(), axes.z().as_vec(), axes.x().as_vec())?;
    let on = scx_surface::Sphere::new(frame, b.radius(), b.sense()).ok()?;
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0)?;
    Some((Surface::Sphere(on), whole))
}

/// Where a sphere's poles are, or the points a net is drawn to a side at ([`drawn_to_a_point`]).
fn poles(face: Face<'_>) -> Vec<Point3> {
    let surface = face.surface();
    match surface {
        Surface::Sphere(s) => {
            let f = s.frame();
            let up = f.z().as_vec() * s.radius().mm();
            vec![f.origin() + up, f.origin() - up]
        }
        Surface::Nurbs(n) => {
            let d = n.domain();
            [
                (Boundary::UMin, d.min()),
                (Boundary::UMax, d.max()),
                (Boundary::VMin, d.min()),
                (Boundary::VMax, d.max()),
            ]
            .into_iter()
            .filter(|&(side, _)| surface.collapsed_side(side))
            .map(|(_, corner)| surface.point(corner))
            .collect()
        }
        _ => Vec::new(),
    }
}

/// Two faces on one ball, at least one of them a net proved to be it ([`as_proved`]): the closed
/// form's answer that the two are one surface, asked of the two spheres on one frame over the whole
/// ball, with the two and the larger of the nets' distances from them (module doc, "Two nets of one
/// ball"; row `PF8328`). Every point of a face is within `d` of its sphere, so of the other's by
/// `d_a + d_b` and what the centres and radii differ by, together: that is no more than `allowed`, or
/// the pair is asked as before. `None` for any other pair: a net beside a sphere, and two nets of which
/// one is drawn to a point, are read, where no pole of one is a pole of the other ([`poles`]).
// perf: PF8328: one recognition (kinds up to the cylinder) a net beside a sphere, and up to two a
// pair of nets one of which is drawn to a point, in place of the pair's trace where both are one ball.
fn one_ball(
    [a, b]: [Face<'_>; 2],
    allowed: f64,
    res: Resolution,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<(Intersection, [Surface; 2], f64)> {
    // The face read first: the one whose reading refutes the pair sooner.
    let first = match (a.surface(), b.surface()) {
        (Surface::Nurbs(_), Surface::Sphere(_)) => true,
        (Surface::Sphere(_), Surface::Nurbs(_)) => false,
        (Surface::Nurbs(_), Surface::Nurbs(_)) if drawn_to_a_point(a) => true,
        (Surface::Nurbs(_), Surface::Nurbs(_)) if drawn_to_a_point(b) => false,
        _ => return None,
    };
    // Faces that may have a pole in common stay with the reading before this one (two halves of a
    // dome). It says nothing of how their charts are turned about that pole.
    let (at_a, at_b) = (poles(a), poles(b));
    if at_a
        .iter()
        .any(|p| at_b.iter().any(|q| (*q - *p).length() <= allowed))
    {
        return None;
    }
    let mut ball =
        |f: Face<'_>| match as_proved(f, RecognizeKinds::UpToCylinder, allowed, stop, budget)? {
            (Surface::Sphere(s), off) => Some((s, off)),
            _ => None,
        };
    let (one, other) = if first { (a, b) } else { (b, a) };
    let (one, other) = (ball(one)?, ball(other)?);
    let ((sa, da), (sb, db)) = if first { (one, other) } else { (other, one) };
    let centres = (sb.frame().origin() - sa.frame().origin()).length();
    let radii = (sa.radius().mm() - sb.radius().mm()).abs();
    let apart = (Ivl::from(centres) + Ivl::from(radii) + Ivl::from(da) + Ivl::from(db)).hi;
    // a sum that is no number is no proof
    let within = apart <= allowed;
    if !within {
        return None;
    }
    let (on, whole) = charted_as(&sa, &sb)?;
    let (sa, reach) = (
        Surface::Sphere(sa),
        Accuracy::new(Length::from_mm(allowed))?,
    );
    match over_faces(&sa, &whole, &on, &whole, [reach; 2], res) {
        Closed::Solved(x @ Intersection::Coincident(_)) => Some((x, [sa, on], da.max(db))),
        _ => None,
    }
}

/// The closed form of two faces each read as one plane or one cylinder ([`read_as`], of the
/// kind [`Read::of`] the pair), asked of those surfaces over their boxes charted there
/// ([`plane_box`], [`cylinder_box`]), where it is that they are one surface, with the two
/// surfaces it is charted on; `None` for any other pair or answer (module doc, "Flat faces
/// as their planes", "A net on its partner's cylinder"). `flats` keeps each NURBS face's
/// reading of each kind for the pairs after.
#[allow(clippy::too_many_arguments)]
fn flat_coincident(
    [(a, ea), (b, eb)]: [(Face<'_>, Extent2d); 2],
    zone: f64,
    reach: [Accuracy; 2],
    res: Resolution,
    flats: &mut BTreeMap<(FaceId, Read), Option<Surface>>,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<(Intersection, [Surface; 2])> {
    let kind = Read::of(a.surface(), b.surface());
    let mut read = |f: Face<'_>, budget: &mut Budget| match f.surface() {
        Surface::Nurbs(_) => flats
            .entry((f.id(), kind))
            .or_insert_with(|| read_as(f, kind, zone, stop, budget))
            .clone(),
        _ => read_as(f, kind, zone, stop, budget),
    };
    let pa = read(a, budget)?;
    let pb = read(b, budget)?;
    let (ba, bb) = match kind {
        Read::Plane => (
            plane_box(a.surface(), &pa, ea)?,
            plane_box(b.surface(), &pb, eb)?,
        ),
        Read::Cylinder => (cylinder_box(a, &pa, ea)?, cylinder_box(b, &pb, eb)?),
    };
    match over_faces(&pa, &ba, &pb, &bb, reach, res) {
        // Each net proved on the other face's surface itself, not only on its own reading
        // (module doc, "On the partner's own surface"; row PF3001).
        // perf: one certificate per NURBS face of a pair the closed form proves one surface.
        Closed::Solved(x @ Intersection::Coincident(_))
            if on_partner(a, &pb, zone, stop, budget) && on_partner(b, &pa, zone, stop, budget) =>
        {
            Some((x, [pa, pb]))
        }
        _ => None,
    }
}

/// The line two flat faces cross in, each a plane or a net proved flat (nothing owed), asked of the
/// planes over the faces' boxes charted there, with the two planes and how far a net is off its own
/// at most, `d`. `None` for any other pair: it is asked as before (rows PF6386, PF6758).
///
/// A common point of the two faces is off their planes by signed residuals `r_1`, `r_2`, each at
/// most `d`. Across the planes' line at the angle `theta`, the one step that takes both away is
/// `r_1 v_1 + r_2 v_2`, `v_i` in the other plane and `1 / sin(theta)` long, so by the triangle
/// inequality it is at most `2 d / sin(theta)`. The pair is asked so where that is within the share of
/// `allowed` ([`WITHIN`]) a traced branch may be off by too, and its pieces' claims count it: planes
/// at any angle, nets the flatter the smaller it is.
fn crossing_planes(
    faces: [(Face<'_>, Extent2d); 2],
    allowed: f64,
    accs: [Accuracy; 2],
    res: Resolution,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<(Intersection, [Surface; 2], f64)> {
    // Flatter than half the share or no angle does.
    let within = Accuracy::new(Length::from_mm(0.5 * allowed * WITHIN))?;
    let mut off = 0.0_f64;
    let mut read = |f: Face<'_>| match f.surface() {
        s @ Surface::Plane(_) => Some(s.clone()),
        s @ Surface::Nurbs(_) => {
            let mut own = Budget::new(budget.remaining());
            let kinds = RecognizeKinds::Plane;
            let found = recognize_kinds(s, &inside_box(f)?, within, kinds, &mut own, stop);
            // Whole, so a charge that failed on it has failed on the pair's budget too.
            budget.record(own.used());
            let r = found.ok()??;
            off = off.max(r.deviation.mm());
            (r.owed.is_empty() && r.deviation <= within.length()).then_some(r.surface)
        }
        _ => None,
    };
    let [(a, ea), (b, eb)] = faces;
    let (pa, pb) = (read(a)?, read(b)?);
    let (Surface::Plane(x), Surface::Plane(y)) = (&pa, &pb) else {
        return None;
    };
    let normals = [x.frame().z().as_vec(), y.frame().z().as_vec()];
    let step = line_step(normals, off).filter(|&step| step <= allowed * WITHIN)?;
    let (ba, bb) = (
        grown_plane(plane_box(a.surface(), &pa, ea)?, allowed),
        grown_plane(plane_box(b.surface(), &pb, eb)?, allowed),
    );
    let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
    match over_faces(&pa, &ba, &pb, &bb, reach, res) {
        Closed::Solved(Intersection::Pieces { mut curves, points }) => {
            // The computed line's own distance from the planes' true line, and the nets' points'
            // from that: one after the other.
            for c in &mut curves {
                let near = (c.near.mm() + step) * (1.0 + 4.0 * f64::EPSILON);
                c.near = Length::from_mm(near);
            }
            Some((Intersection::Pieces { curves, points }, [pa, pb], off))
        }
        _ => None,
    }
}

/// The circle a plane face and a NURBS face proved a ball meet in, asked of the plane and the
/// sphere, with the two and how far the net is off its sphere at most, `d` (module doc, "A
/// ball's net on a plane"; row `PF7719`). `None` for any other pair, a net with no side drawn to
/// one point among them: it is asked as before.
///
/// The plane face may be a net proved flat (row `PF9540`), `e` off its plane at most: the foot on
/// the plane of a common point is within `d + e` of the sphere, and the point `e` from its foot.
/// So the reading below is taken with `d + e` for `d`, and `e` more.
///
/// Only where the surfaces lie is read, never the sphere's side, so what the reading owes is no
/// bar: each kind of it is a strip, span or piece whose sign is not proved, over which the distance is
/// ([`scx_surface::recognize::Recognized::owed`]). A common point is in the plane, `h` from the centre, and within `d` of the sphere of
/// radius `R`: its distance `r` from the centre's foot has `(R - d)^2 <= r^2 + h^2 <= (R + d)^2`,
/// so it is no further than [`ring`] says from the circle. That is within the share of `allowed`
/// ([`WITHIN`]) a traced branch may be off by too, and the circle's claim counts it. Where the
/// plane only touches the ball, all common points are about the foot: within half of `allowed`
/// of it no two are further apart than the allowance, and there is no curve to judge.
/// A cut so shallow that the closed form takes it for a touch is no answer here: its circle would
/// go unjudged.
// perf: PF7719: one recognition (kinds up to the cylinder) a pair of a plane and a net with a
// side drawn to one point, in place of the pair's trace where the net is a ball. PF9540: of two
// nets one of which is drawn to a point too, and a second reading of the other where that is a ball.
fn ball_section(
    faces: [(Face<'_>, Extent2d); 2],
    allowed: f64,
    accs: [Accuracy; 2],
    res: Resolution,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<(Intersection, [Surface; 2], f64)> {
    let [(a, ea), (b, eb)] = faces;
    let (flat, on_flat, ball, first) = match (a.surface(), b.surface()) {
        (Surface::Plane(_), Surface::Nurbs(_)) => (a, ea, b, true),
        (Surface::Nurbs(_), Surface::Nurbs(_)) if drawn_to_a_point(b) => (a, ea, b, true),
        (Surface::Nurbs(_), Surface::Plane(_) | Surface::Nurbs(_)) => (b, eb, a, false),
        _ => return None,
    };
    let net = ball.surface();
    if !drawn_to_a_point(ball) {
        return None;
    }
    let within = Accuracy::new(Length::from_mm(0.5 * allowed * WITHIN))?;
    let mut own = Budget::new(budget.remaining());
    let kinds = RecognizeKinds::UpToCylinder;
    let found = recognize_kinds(net, &inside_box(ball)?, within, kinds, &mut own, stop);
    // Whole, so a charge that failed on it has failed on the pair's budget too.
    budget.record(own.used());
    let found = found.ok()??;
    let off = found.deviation.mm();
    let Surface::Sphere(sphere) = &found.surface else {
        return None;
    };
    if found.deviation > within.length() {
        return None;
    }
    let (Surface::Plane(plane), lies) =
        as_proved(flat, RecognizeKinds::Plane, allowed, stop, budget)?
    else {
        return None;
    };
    let on_plane = plane_box(flat.surface(), &Surface::Plane(plane), on_flat)?;
    // Both nets' distances: a common point's foot on the plane is within the two of the sphere.
    let off = (Ivl::from(off) + Ivl::from(lies)).hi;
    let answered = |x: Intersection| {
        let flat = Surface::Plane(plane);
        let round = found.surface.clone();
        let on = if first { [flat, round] } else { [round, flat] };
        Some((x, on, off))
    };
    let past = |x: f64| (Ivl::from(x) + Ivl::from(lies)).hi;
    let step = match ring(&plane, sphere, off) {
        Ring::About(outer) if past(outer) <= 0.5 * allowed => {
            return answered(Intersection::Pieces {
                curves: Vec::new(),
                points: Vec::new(),
            });
        }
        Ring::Within(step) if past(step) <= allowed * WITHIN => past(step),
        _ => return None,
    };
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0)?;
    let flat = Surface::Plane(plane);
    let on_plane = grown_plane(on_plane, allowed);
    let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
    let solved = if first {
        over_faces(&flat, &on_plane, &found.surface, &whole, reach, res)
    } else {
        over_faces(&found.surface, &whole, &flat, &on_plane, reach, res)
    };
    match solved {
        Closed::Solved(Intersection::Pieces { mut curves, points })
            if points.is_empty() && curves.iter().all(|c| c.contact == Contact::Transversal) =>
        {
            // The computed circle's own distance from the plane's and sphere's, and the net's
            // points' from that: one after the other.
            for c in &mut curves {
                let near = (c.near.mm() + step) * (1.0 + 4.0 * f64::EPSILON);
                c.near = Length::from_mm(near);
            }
            answered(Intersection::Pieces { curves, points })
        }
        _ => None,
    }
}

/// How near a pole of the sphere's chart the curve may run, as the cosine it makes with the
/// chart's axis, and how flat the surfaces may cross, as its sine, where a ball and a wall are
/// asked as sphere and cylinder ([`ball_on_wall`]): a choice of method, decided before the trace.
/// Past either the pair is asked as before.
const OFF_AXIS: f64 = 0.9;
const STEEP: f64 = 0.5;

/// A cylinder face, or a NURBS face proved one, and a NURBS face proved a ball, asked as cylinder
/// and sphere (module doc, "A ball's net on a wall"; row `PF7719`), with the two surfaces and how
/// far a net is off its own at most. `None` for any other pair: it is asked as before. An error is
/// the trace's own, and the pair's answer: nothing is asked again.
///
/// A point of both faces is within `dc` of the cylinder `C` and `db` of the sphere of radius `R`
/// about `c`; its foot `q` on `C` is within `d = dc + db` of the sphere. With `C` of radius `rho`,
/// its axis `D` from `c` and `z` the height of `q` over `c`, `q`'s normal along `q - c` is
/// `m = (rho^2 - D^2 - z^2 + |q - c|^2) / (2 rho)`, `0 <= z^2 <= |q - c|^2 <= (R + d)^2`. So over all
/// such `q` the two normals' cosine is at most `max |m| / (R - d)`, and the distance to the sphere changes along
/// `C` at least as fast as their sine `s`: the curve is within `d / s` of `q`, and within
/// `dc + d / s` of the point. That is added to the traced curve's claim. Likewise the part of
/// `q - c` along the line from the axis to `c` is within
/// `max(|rho^2 - D^2|, |rho^2 - D^2 - (R + d)^2|) / (2 D)`, so on a sphere charted about that
/// line the curve runs clear of the poles.
///
/// No point of `C` is nearer to `c` across the axis than `|rho - D|`, so
/// `|z| <= H`, `H^2 = (R + d)^2 - (rho - D)^2`. Where `H` is within half the allowance
/// ([`WallMeet::at_most_touch`]) all they share is in a strip no more than `2 H`, so the allowance,
/// from side to side along the axis, and the ball reaches past the wall by `H^2 / (R + d + |rho - D|)`,
/// less than `H`: whatever crosses there is not told from a contact, and is no crossing. A ball and a
/// wall of one radius on one axis, which touch along a circle, are such a pair. It is no proof that a
/// pair is tangent: a ball of radius 1 that reaches `8e-12` past a coaxial wall has `H = 4e-6`.
// perf: PF7719: up to two recognitions a pair of a net with a side drawn to one point and a
// cylinder or another net, and one trace on regular charts, in place of the nets' own.
fn ball_on_wall(
    faces: [(Face<'_>, Extent2d); 2],
    allowed: f64,
    res: Resolution,
    march: March,
    stop: &Stop,
    budget: &mut Budget,
) -> Result<Option<(Intersection, [Surface; 2], f64)>, SsiError> {
    let [(a, ea), (b, eb)] = faces;
    let first = match (a.surface(), b.surface()) {
        (Surface::Cylinder(_), Surface::Nurbs(_)) if drawn_to_a_point(b) => true,
        (Surface::Nurbs(_), Surface::Cylinder(_)) if drawn_to_a_point(a) => false,
        (Surface::Nurbs(_), Surface::Nurbs(_)) => {
            match (drawn_to_a_point(a), drawn_to_a_point(b)) {
                (false, true) => true,
                (true, false) => false,
                _ => return Ok(None),
            }
        }
        _ => return Ok(None),
    };
    let (wall, on_wall, ball) = if first { (a, ea, b) } else { (b, eb, a) };
    let Some((Surface::Sphere(sphere), db)) =
        as_proved(ball, RecognizeKinds::UpToCylinder, allowed, stop, budget)
    else {
        return Ok(None);
    };
    let Some((Surface::Cylinder(cylinder), dc)) =
        as_proved(wall, RecognizeKinds::Cylinder, allowed, stop, budget)
    else {
        return Ok(None);
    };
    let answered = |x, cylinder, sphere| {
        let (c, s) = (Surface::Cylinder(cylinder), Surface::Sphere(sphere));
        let on = if first { [c, s] } else { [s, c] };
        Ok(Some((x, on, dc.max(db))))
    };
    let Some(meet) = WallMeet::of(&cylinder, &sphere, (Ivl::from(dc) + Ivl::from(db)).hi) else {
        return Ok(None);
    };
    if meet.at_most_touch(allowed) {
        return answered(
            Intersection::Pieces {
                curves: Vec::new(),
                points: Vec::new(),
            },
            cylinder,
            sphere,
        );
    }
    let step = (Ivl::from(dc) + Ivl::from(meet.step)).hi;
    if meet.along > OFF_AXIS || meet.sine < STEEP || step > allowed * WITHIN {
        return Ok(None);
    }
    let Some((cylinder, sphere, over)) = off_the_poles(&cylinder, &sphere, wall, on_wall, allowed)
    else {
        return Ok(None);
    };
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0);
    let Some(whole) = whole else {
        return Ok(None);
    };
    let (c, s) = (Surface::Cylinder(cylinder), Surface::Sphere(sphere));
    let traced = general::intersect_marched(
        &c,
        &over,
        &s,
        &whole,
        [Accuracy::default(); 2],
        res,
        Length::from_mm(allowed * WITHIN),
        march,
        budget,
        stop,
    )?;
    // They cross at more than the angle proved, all along: a touch or a shared piece would go against
    // that, so it is no answer, and the pair is left undecided.
    let against = |at| SsiError::Unresolved {
        at,
        size: Length::from_mm(allowed),
    };
    if let Some(t) = traced.touches.first() {
        return Err(against(t.point));
    }
    if !traced.coincident.is_empty() {
        return Err(against(sphere.frame().origin()));
    }
    let mut curves = Vec::with_capacity(traced.branches.len());
    for br in &traced.branches {
        let curve = Curve::Nurbs(br.curve.clone());
        let CurveBound::ToIntersection(d) = br.certificate.curve else {
            return Err(against(curve.point(br.curve.domain().min())));
        };
        let near = (Ivl::from(d.mm()) + Ivl::from(step)).hi;
        let mut c = IntersectionCurve::new(curve, br.curve.domain(), Contact::Transversal);
        c.near = Length::from_mm(near);
        curves.push(c);
    }
    answered(
        Intersection::Pieces {
            curves,
            points: Vec::new(),
        },
        cylinder,
        sphere,
    )
}

/// Whether a side of `face`'s surface is one point.
fn drawn_to_a_point(face: Face<'_>) -> bool {
    [
        Boundary::UMin,
        Boundary::UMax,
        Boundary::VMin,
        Boundary::VMax,
    ]
    .into_iter()
    .any(|side| face.surface().collapsed_side(side))
}

/// `face`'s surface where it is no net, 0 off; else the surface of one of `kinds` its net is proved
/// within half the share of `allowed` a traced branch may be off by ([`WITHIN`]), and that distance.
/// What the reading owes is of the surface's side alone ([`ball_section`]).
fn as_proved(
    face: Face<'_>,
    kinds: RecognizeKinds,
    allowed: f64,
    stop: &Stop,
    budget: &mut Budget,
) -> Option<(Surface, f64)> {
    let net = face.surface();
    if !matches!(net, Surface::Nurbs(_)) {
        return Some((net.clone(), 0.0));
    }
    let within = Accuracy::new(Length::from_mm(0.5 * allowed * WITHIN))?;
    let mut own = Budget::new(budget.remaining());
    let found = recognize_kinds(net, &inside_box(face)?, within, kinds, &mut own, stop);
    // Whole, so a charge that failed on it has failed on the pair's budget too.
    budget.record(own.used());
    let found = found.ok()??;
    (found.deviation <= within.length()).then(|| (found.surface, found.deviation.mm()))
}

/// How the points of a cylinder within a distance of a sphere lie ([`ball_on_wall`]).
#[derive(Clone, Copy, Debug)]
struct WallMeet {
    /// How far along the axis from the sphere's centre, at most.
    high: f64,
    /// The least sine between their normals there.
    sine: f64,
    /// The most cosine of a radius of the sphere there with the line from the axis to its centre.
    along: f64,
    /// How far from the curve they cross in, at most.
    step: f64,
}

impl WallMeet {
    /// Whether all the two share is in a strip along the axis no wider than `allowed`: a contact, as
    /// far as that tells.
    fn at_most_touch(&self, allowed: f64) -> bool {
        self.high <= 0.5 * allowed
    }

    /// Of the points of `cylinder` within `off` of `sphere`, enclosed. `None` where a bound is
    /// not a number.
    fn of(
        cylinder: &scx_surface::Cylinder,
        sphere: &scx_surface::Sphere,
        off: f64,
    ) -> Option<Self> {
        let of = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
        let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let (o, c) = (cylinder.frame().origin(), sphere.frame().origin());
        let axis = of(cylinder.frame().z().as_vec());
        let to = [
            Ivl::from(c.x) - Ivl::from(o.x),
            Ivl::from(c.y) - Ivl::from(o.y),
            Ivl::from(c.z) - Ivl::from(o.z),
        ];
        // The part of `to` across the axis, each component enclosed: its length is the centre's
        // distance from the axis.
        let (h, n) = (dot(to, axis), dot(axis, axis));
        let across = [
            to[0] - axis[0] * h / n,
            to[1] - axis[1] * h / n,
            to[2] - axis[2] * h / n,
        ];
        let d2 = across[0].square() + across[1].square() + across[2].square();
        let (rho, r, d) = (
            Ivl::from(cylinder.radius().mm()),
            Ivl::from(sphere.radius().mm()),
            Ivl::from(off),
        );
        let (most, least) = ((r + d).square(), r - d);
        if !least.is_positive() {
            return None;
        }
        let gap = rho.square() - d2;
        let cosine = (gap.mag().max((gap + most).mag()) / (Ivl::from(2.0) * rho * least).lo)
            * (1.0 + 4.0 * f64::EPSILON);
        let sine = Ivl::from(1.0) - Ivl::from(cosine).square();
        let sine = Ivl::from(sine.lo.max(0.0)).sqrt().lo;
        let from_axis = d2.sqrt();
        let along = if from_axis.is_positive() {
            (gap.mag().max((gap - most).mag()) / (Ivl::from(2.0) * from_axis * least).lo)
                * (1.0 + 4.0 * f64::EPSILON)
        } else {
            f64::INFINITY
        };
        // The least distance of a point of the cylinder from the centre, across the axis.
        let inside = (rho - from_axis).square();
        let high = Ivl::from((most - inside).hi.max(0.0)).sqrt().hi;
        let step = if off == 0.0 {
            0.0
        } else if sine > 0.0 {
            (d / Ivl::from(sine)).hi
        } else {
            f64::INFINITY
        };
        (!(cosine.is_nan() || along.is_nan() || step.is_nan() || high.is_nan())).then_some(Self {
            high,
            sine,
            along,
            step,
        })
    }
}

/// `cylinder` and `sphere` charted where their curve ([`ball_on_wall`]) keeps clear of a cut and
/// of the poles: the cylinder's cut on the side away from the ball, the sphere's axis along the
/// line from the cylinder's to its centre. With the cylinder's box over a whole turn and the
/// heights `wall` (over its box `uv`) and the ball both reach, grown by twice the allowance.
fn off_the_poles(
    cylinder: &scx_surface::Cylinder,
    sphere: &scx_surface::Sphere,
    wall: Face<'_>,
    uv: Extent2d,
    allowed: f64,
) -> Option<(scx_surface::Cylinder, scx_surface::Sphere, Extent2d)> {
    let (f, c) = (cylinder.frame(), sphere.frame().origin());
    let z = f.z().as_vec();
    let h = (c - f.origin()).dot(z);
    let out = Vec3::from((c - (f.origin() + z * h)).normalized()?);
    let frame = Frame::new(f.origin(), z, -out)?;
    let turned = scx_surface::Cylinder::new(frame, cylinder.radius(), cylinder.sense()).ok()?;
    let round = Frame::new(c, out, z)?;
    let ball = scx_surface::Sphere::new(round, sphere.radius(), sphere.sense()).ok()?;
    let range = wall.surface().along(z, uv)?.range;
    let o = f.origin();
    let at = Ivl::from(z.x) * Ivl::from(o.x)
        + Ivl::from(z.y) * Ivl::from(o.y)
        + Ivl::from(z.z) * Ivl::from(o.z);
    let range = range - at;
    let (grow, far) = (2.0 * allowed, sphere.radius().mm() + 4.0 * allowed);
    let turn = turned.domain().u.period()?;
    let over = Extent2d::from_bounds(
        0.0,
        (range.lo - grow).max(h - far),
        turn,
        (range.hi + grow).min(h + far),
    )?;
    Some((turned, ball, over))
}

/// Where the points of a plane within a distance of a sphere lie ([`ring`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Ring {
    /// Within this of the circle the plane cuts from the sphere.
    Within(f64),
    /// Within this of the foot of the sphere's centre: the plane is not proved to cut the sphere.
    About(f64),
}

/// Where the points of `plane` within `off` of `sphere` lie, enclosed: `rho` the circle's radius,
/// they are between `sqrt((R - off)^2 - h^2)` and `sqrt((R + off)^2 - h^2)` from the centre's foot.
fn ring(plane: &scx_surface::Plane, sphere: &scx_surface::Sphere, off: f64) -> Ring {
    let of = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (at, centre) = (plane.frame().origin(), sphere.frame().origin());
    let n = of(plane.frame().z().as_vec());
    let to = [
        Ivl::from(centre.x) - Ivl::from(at.x),
        Ivl::from(centre.y) - Ivl::from(at.y),
        Ivl::from(centre.z) - Ivl::from(at.z),
    ];
    let h2 = dot(n, to).square() / dot(n, n);
    let (r, d) = (Ivl::from(sphere.radius().mm()), Ivl::from(off));
    let outer = ((r + d).square() - h2).hi.max(0.0);
    let outer = Ivl::from(outer).sqrt().hi;
    let inner = (r - d).square() - h2;
    if !(inner.is_positive() && off < sphere.radius().mm()) {
        return Ring::About(outer);
    }
    let (inner, rho) = (inner.sqrt(), (r.square() - h2).sqrt());
    let wide = Ivl::from(outer) - rho;
    Ring::Within(wide.hi.max((rho - inner).hi))
}

/// An upper bound of `2 off / sin(theta)`, `theta` the angle between planes of these normals (not
/// quite unit as stored): how far a point within `off` of each plane is from their line at most
/// ([`crossing_planes`]). Exactly 0 where `off` is, at any angle but none. `None` for parallel planes,
/// and where `off` is positive and the sine is not proved to be. The cross product is enclosed:
/// each of its components is a difference of products near 1, so at a small angle its error is far
/// more than some ulps of the sine.
fn line_step([m, n]: [Vec3; 2], off: f64) -> Option<f64> {
    if off == 0.0 {
        return (m.cross(n).length() > 0.0).then_some(0.0);
    }
    let of = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
    let length = |v: [Ivl; 3]| (v[0].square() + v[1].square() + v[2].square()).sqrt();
    let (m, n) = (of(m), of(n));
    let cross = length([
        m[1] * n[2] - m[2] * n[1],
        m[2] * n[0] - m[0] * n[2],
        m[0] * n[1] - m[1] * n[0],
    ]);
    let step = Ivl::from(2.0 * off) * length(m) * length(n) / cross;
    (cross.is_positive() && step.hi.is_finite()).then_some(step.hi)
}

/// A plane face's box grown past every side by twice the allowance: the closed form cuts the
/// line at the boxes' own sides, and may lose one that passes a corner within the allowance.
fn grown_plane(bx: Extent2d, allowed: f64) -> Extent2d {
    let (lo, hi, by) = (bx.min(), bx.max(), 2.0 * allowed);
    Extent2d::from_bounds(lo.x - by, lo.y - by, hi.x + by, hi.y + by).unwrap_or(bx)
}

/// [`records_near_in`] reading the faces' boxes.
#[cfg(test)]
fn records_near(a: Face<'_>, b: Face<'_>, zone: f64) -> Option<Accuracy> {
    let rims = [Rim::of(a), Rim::of(b)];
    records_near_in(
        [(a, &rims[0]), (b, &rims[1])],
        [a.bounding_box(), b.bounding_box()],
        zone,
    )
}

/// The largest record of the rim edges and vertices of either face that may lie where the
/// two meet (research 98; rulings 12-08 PF2329 S2 pair reach, option (c)). An edge counts
/// where its box, grown by its own record, meets the overlap of the faces' boxes. A vertex
/// where both faces only touch (both use it, no shared edge ends there, [`TouchCorners`])
/// does not count (PF3522, PF3367): its record is held in its own ball, by the touch pass's
/// `kept` and by a crossing piece within it ("Shared corners"); over the whole pair it read a
/// lens's vertex `7e-5` as the allowance along a cylinder's wall standing `1e-5` over a
/// block's top `5` mm from it. Another vertex
/// counts where its grown box meets that overlap and where it
/// may lie within its record and the resolution of the other face's surface
/// ([`within_surface`]): a face's axis box is too loose a test for a point (shell/26766's
/// saddle-end vertex, 8.65e-3, sits inside the box of a slanted face that never comes near
/// it). A record counts where it is: one on a part of a rim the other face does not reach
/// does not loosen the pair, while one beside the overlap does, shared or not (the shared
/// boundary alone is too narrow for `rig_1207`'s round). `None` where none is recorded
/// there; where a face has no box, every rim edge record counts. `boxes` are the faces' boxes
/// and `faces` carry their [`Rim`]s, which the caller keeps per face (row PF4464: a face's
/// box reads every record of its rim).
fn records_near_in(
    faces: [(Face<'_>, &Rim); 2],
    boxes: [Option<Extent3d>; 2],
    zone: f64,
) -> Option<Accuracy> {
    let [(_, ra), (_, rb)] = faces;
    let overlap = match (boxes[0], boxes[1]) {
        // Boxes apart: no point of either rim is near the other face.
        (Some(x), Some(y)) => Some(x.intersect(y)?),
        _ => None,
    };
    let near = |bx: Option<Extent3d>| match (overlap, bx) {
        (Some(o), Some(bx)) => !bx.are_disjoint(&o, 0.0),
        _ => true,
    };
    // Read only where a vertex record could count (row PF4464: the two faces' whole sets,
    // built for every pair, cost more than the pair on a plate of many holes).
    let touching = OnceCell::new();
    let mut vertices = BTreeSet::new();
    let mut worst: Option<Accuracy> = None;
    let mut take = |r: Accuracy| {
        if worst.is_none_or(|w| r > w) {
            worst = Some(r);
        }
    };
    for (_, rim) in faces {
        for record in &rim.records {
            if !near(record.bx) {
                continue;
            }
            if let Some((id, point)) = record.vertex {
                // A vertex where the faces only touch: its record is held there,
                // in its own ball (`kept`, and a crossing piece within it, "Shared corners"),
                // not over the whole pair (PF3522, PF3367).
                if !vertices.insert(id)
                    || touching
                        .get_or_init(|| TouchCorners::of([ra, rb]))
                        .contains(id)
                    || !vertex_near(id, point, faces, record.acc, zone)
                {
                    continue;
                }
            }
            take(record.acc);
        }
    }
    worst
}

/// The vertices where a pair only touches: both faces use each (an end of a boundary edge of
/// each) and no edge the two share ends there. Where a shared edge ends at one, the faces'
/// meeting runs on from it along that edge, and its record counts for the pair as the edge's
/// does: `scx-offset` `offset_tube_flare`'s six thick shell has a tangent corner recorded
/// `2.3e-3` whose traced branch is held undecided `0.016` from it without it, and two
/// defeature replays' fillet corners read crossings. Read once per pair from the two faces'
/// [`Rim`]s (row PF4464: asked vertex by vertex, a face of thousands of uses was scanned again
/// for each of its vertices).
struct TouchCorners(BTreeSet<VertexId>);

impl TouchCorners {
    fn of([ra, rb]: [&Rim; 2]) -> Self {
        let (small, large) = if ra.edges.len() <= rb.edges.len() {
            (ra, rb)
        } else {
            (rb, ra)
        };
        let joined: BTreeSet<VertexId> = small
            .edges
            .iter()
            .filter(|(e, _)| large.edges.contains_key(e))
            .flat_map(|(_, ends)| *ends)
            .collect();
        let mut shared = shared_ends([ra, rb]);
        shared.retain(|v| !joined.contains(v));
        Self(shared)
    }

    fn contains(&self, v: VertexId) -> bool {
        self.0.contains(&v)
    }
}

/// A recorded edge or vertex and its box grown by its accuracy and the
/// resolution. The point of a vertex is needed for the other face's test.
struct RimRecord {
    acc: Accuracy,
    bx: Option<Extent3d>,
    vertex: Option<(VertexId, Point3)>,
}

/// A face's rim as an index: each edge its uses run along, with its two ends, and each end
/// with the edges that end there. Read once per face and kept for its pairs (row PF4464: the
/// pair's shared and touching vertices, read from both faces' uses for every pair, scanned a
/// face of thousands of uses once per pair).
struct Rim {
    /// The face accuracy from its uses and their edges, the same for every pair.
    accuracy: Option<Accuracy>,
    /// Only edges and vertices with records. The test against a pair's
    /// overlap and its two surfaces stays with that pair.
    records: Vec<RimRecord>,
    edges: BTreeMap<EdgeId, [VertexId; 2]>,
    at: BTreeMap<VertexId, Vec<EdgeId>>,
}

impl Rim {
    fn of(face: Face<'_>) -> Self {
        let mut edges = BTreeMap::new();
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        let mut records = Vec::new();
        for u in face.uses() {
            let e = u.edge();
            if edges.insert(e.id(), e.ends()).is_some() {
                continue;
            }
            // perf: a plate's cap meets every bore. Keep each recorded
            // entity and its grown box once across all those pairs.
            if let Some(r) = e.accuracy() {
                records.push(RimRecord {
                    acc: r.acc,
                    bx: e.bounding_box(),
                    vertex: None,
                });
            }
            let mut end = |v: scx_brep::Vertex<'_>| {
                let edges = at.entry(v.id()).or_default();
                if edges.is_empty()
                    && let Some(r) = v.accuracy()
                {
                    records.push(RimRecord {
                        acc: r.acc,
                        bx: v.bounding_box(),
                        vertex: Some((v.id(), v.point())),
                    });
                }
                edges.push(e.id());
            };
            end(e.start());
            let [s, t] = e.ends();
            if t != s {
                end(e.end());
            }
        }
        Self {
            edges,
            at,
            accuracy: face.accuracy(),
            records,
        }
    }

    /// Whether `v` ends an edge of the rim.
    fn has(&self, v: VertexId) -> bool {
        self.at.contains_key(&v)
    }
}

/// Whether the vertex `id` of one face's rim, recorded `acc`, may reach the pair: where it may
/// lie within `acc` and `zone` of the surface of the face whose rim it is not on.
fn vertex_near(
    id: VertexId,
    point: Point3,
    faces: [(Face<'_>, &Rim); 2],
    acc: Accuracy,
    zone: f64,
) -> bool {
    let reach = acc.length().mm() + zone;
    faces
        .into_iter()
        .all(|(f, rim)| rim.has(id) || within_surface(f, point, reach, zone))
}

/// Whether `p` may lie within `reach` of `face`'s surface over the face's uv box: `false`
/// only where certified enclosures of the surface over a cover of that box all lie farther
/// than `reach` (the face lies on its surface inside that box, so this bounds its distance to
/// the face too). A branch and bound on the least distance: the cell whose enclosure is
/// nearest `p` is taken first; once that nearest lower bound is past `reach`, every cell is;
/// a cell whose middle's point is within `reach` decides near; any other is split in half
/// across each uv direction at least half as long in space as the other (row `PF4060`).
/// A cell whose enclosure is within the resolution `zone` of `p`, or that cannot be split,
/// counts as near (so near may be up to the zone past `reach`). Without a uv box or an
/// enclosure, near.
///
/// The lengths are read along the cell's middle lines, each as two chords through the
/// middle (a whole turn of a periodic direction reads twice its diameter, not nothing). A
/// sliver face, `1e-5` across and `5` mm long, split in four every time, was cut across its
/// width as often as along it until its cells were under the zone: millions of cells, each
/// taken by a scan of all (`PF4060`, the Full check of a cube's corner dipped `1.01e-5`
/// under a block's top, ran for minutes).
fn within_surface(face: Face<'_>, p: Point3, reach: f64, zone: f64) -> bool {
    face.uv_box()
        .is_none_or(|uv| near_over(face.surface(), uv, p, reach, zone).0)
}

/// [`within_surface`]'s search over the box `uv` of `surface`, and how many cells it read.
fn near_over(surface: &Surface, uv: Extent2d, p: Point3, reach: f64, zone: f64) -> (bool, usize) {
    let Some(uv) = one_period(surface, uv) else {
        return (true, 0);
    };
    let lower = |c: Extent2d| {
        surface.box_over(c).map(|bx| {
            let iv = [
                Ivl::new(bx.x_min(), bx.x_max()),
                Ivl::new(bx.y_min(), bx.y_max()),
                Ivl::new(bx.z_min(), bx.z_max()),
            ];
            (box_lower(p, &iv), bx.max_length())
        })
    };
    let Some((d, len)) = lower(uv) else {
        return (true, 0);
    };
    let mut cells = vec![(d, len, uv)];
    let mut read = 0;
    loop {
        let Some(k) = cells
            .iter()
            .enumerate()
            .min_by(|x, y| x.1.0.total_cmp(&y.1.0))
            .map(|(k, _)| k)
        else {
            return (false, read);
        };
        let (d, len, c) = cells.swap_remove(k);
        read += 1;
        if d > reach {
            return (false, read);
        }
        let m = c.mid();
        if (surface.point(m) - p).length() <= reach || len <= zone {
            return (true, read);
        }
        let (lo, hi) = (c.min(), c.max());
        let at = |u: f64, v: f64| surface.point(Point2::new(u, v));
        let pm = surface.point(m);
        let long_u = (at(lo.x, m.y) - pm).length() + (at(hi.x, m.y) - pm).length();
        let long_v = (at(m.x, lo.y) - pm).length() + (at(m.x, hi.y) - pm).length();
        // A direction is halved when it is at least half as long as the other: a cell's
        // sides stay within a factor two of each other, as halving both keeps a square
        // cell square, and a sliver is cut along its length only. At least one is always
        // halved (both where a length is not a number), so every cell gets smaller.
        let cut = |a: f64, b: f64| (2.0 * a).partial_cmp(&b) != Some(Ordering::Less);
        let (cut_u, cut_v) = (cut(long_u, long_v), cut(long_v, long_u));
        if (cut_u && !(lo.x < m.x && m.x < hi.x)) || (cut_v && !(lo.y < m.y && m.y < hi.y)) {
            return (true, read);
        }
        let us: &[(f64, f64)] = if cut_u {
            &[(lo.x, m.x), (m.x, hi.x)]
        } else {
            &[(lo.x, hi.x)]
        };
        let vs: &[(f64, f64)] = if cut_v {
            &[(lo.y, m.y), (m.y, hi.y)]
        } else {
            &[(lo.y, hi.y)]
        };
        for &(x0, x1) in us {
            for &(y0, y1) in vs {
                let Some((q, (d, len))) =
                    Extent2d::from_bounds(x0, y0, x1, y1).and_then(|q| lower(q).map(|l| (q, l)))
                else {
                    return (true, read);
                };
                cells.push((d, len, q));
            }
        }
    }
}

/// `uv` cut to one period in each direction of a cylinder, a cone, a sphere or a torus that has one:
/// over more of it the surface only takes the same points again. A face whose trims wind on, a
/// cylinder's under a coil joined to it, has a box of two turns and more (row `PF8806`). [`near_over`]
/// measures a cell by two chords through its middle. Over one turn of a circle both its ends are one
/// point and the middle is the one across from it, so the chords are two diameters. Over two turns the
/// middle is that point too: no width is read, and the cell was cut thinner along the axis without end.
/// A cell of one turn or less, and every part of it, has its middle off its ends. That holds for
/// circular sections only: another closed section may pass its start again within its period.
///
/// Any other surface keeps its whole box: that it states a period does not alone say that each of its
/// evaluators wraps by it. A net given one does; the spline profile of a procedural `DraftWall` runs
/// its last span on past the knots, to points that are not those a period back (row `PF8949`).
fn one_period(surface: &Surface, uv: Extent2d) -> Option<Extent2d> {
    match surface {
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {}
        _ => return Some(uv),
    }
    let end = |d: ParamDomain, lo: f64, hi: f64| {
        d.period().map_or(hi, |p| {
            let slack = 4.0 * f64::EPSILON * (lo.abs() + p);
            hi.min(lo + p + slack)
        })
    };
    let (d, lo, hi) = (surface.domain(), uv.min(), uv.max());
    Extent2d::from_bounds(lo.x, lo.y, end(d.u, lo.x, hi.x), end(d.v, lo.y, hi.y))
}

/// The whole-period moves of `b` along one direction that may meet `a`: `0` alone on an open
/// direction (or where the reach is not finite).
fn whole_moves(period: Option<f64>, a: Extent1d, b: Extent1d) -> Vec<f64> {
    let Some(per) = period.filter(|p| p.is_finite() && *p > 0.0) else {
        return vec![0.0];
    };
    let (k0, k1) = (
        ((a.min() - b.max()) / per).floor(),
        ((a.max() - b.min()) / per).ceil(),
    );
    if !(k0.is_finite() && k1.is_finite()) {
        return vec![0.0];
    }
    (k0 as i64..=k1 as i64).map(|k| k as f64 * per).collect()
}

/// The pieces two faces of one surface in one parameterization share (module doc, "One NURBS
/// surface"): their uv boxes' common box, the same polygon on both up to the lift. In a
/// direction with a period the boxes are met at every lift of `eb` by whole periods that
/// reaches `ea` (a face over the seam has its box past the base window, where its loops start:
/// a wall's face over 270..450 degrees against one over 0..180 meets it at the lift of one
/// period), one piece a lift, `on_b` the piece moved back by that lift; none where no lift
/// meets. The lifts tried are those the two boxes' widths reach, so the work follows the
/// faces' extents, as scx-brep's lifts of a point over a face's hull do.
// perf: one box intersection per lift tried (about two to four on a periodic axis), only on a
// pair of faces of one surface.
fn one_surface_overlap(domain: UvDomain, ea: Extent2d, eb: Extent2d) -> Vec<analytic::Overlap> {
    let du = whole_moves(domain.u.period(), ea.x_interval(), eb.x_interval());
    let dv = whole_moves(domain.v.period(), ea.y_interval(), eb.y_interval());
    let mut out = Vec::new();
    for &mu in &du {
        for &mv in &dv {
            let (Some(bu), Some(bv)) = (
                eb.x_interval().translated(mu),
                eb.y_interval().translated(mv),
            ) else {
                continue;
            };
            let Some(e) = ea.intersect(Extent2d::from_intervals(bu, bv)) else {
                continue;
            };
            let (lo, hi) = (e.min(), e.max());
            let on_a = vec![lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)];
            let on_b = on_a
                .iter()
                .map(|q| Point2::new(q.x - mu, q.y - mv))
                .collect();
            out.push(analytic::Overlap { on_a, on_b });
        }
    }
    out
}

/// What one corner of a pair takes out of its asks (module doc, "Corners decided first").
enum CornerCut {
    /// The cores of two pole charts cusped at the vertex, and the products beside them.
    Cusp(cusp::Taken),
    /// The product of the regions of two faces collapsed to the vertex on opposite sides of it.
    Product([Extent2d; 2]),
    /// Each face's holes.
    Holes([Vec<Extent2d>; 2]),
}

impl CornerCut {
    fn out_of(&self, asked: &mut asks::Asks) {
        let less = |bx: Extent2d, holes: &[Extent2d]| match holes {
            [] => vec![bx],
            [h] => corner::less(bx, *h),
            _ => corner::less_all(bx, holes),
        };
        match self {
            Self::Cusp(taken) => taken.cut(asked),
            Self::Product([ra, rb]) => asked.cut_product(*ra, *rb),
            Self::Holes([ha, hb]) => asked.cut([&|x| less(x, ha), &|y| less(y, hb)]),
        }
    }
}

/// The pair `(a, b)`, `a` the lower id; with `touch`, whether their shells touch too.
/// `speeds` keeps each face's [`band::axis_speeds`] over its box as the pair asks it, by face
/// and by whether it is read on a procedural face's definition (the bands, module doc,
/// "Procedural faces as their nets"), for the pairs after this one; `spans` keeps each NURBS
/// face's whole knot spans and heights as the crease proof reads them ([`band::crease::Kept`]) and `kept_speeds`
/// each face's speeds over a box as the corner holes size it ([`band::KeptSpeeds`]), likewise
/// (row PF3162); `cells` each face's cells over a box as the general intersector reads them
/// ([`general::KeptCells`], row PF3428), on each face's surface as asked, kept in `asked`
/// (row PF3955); `boxes` each face's other uses' pcurve boxes as its bands' tubes read them
/// ([`band::KeptBoxes`], row PF3710).
#[allow(clippy::too_many_arguments)]
fn pair<'n, 'b: 'n>(
    body: &'b Brep,
    a: Face<'b>,
    b: Face<'b>,
    touch: Touching,
    speeds: &mut BTreeMap<(FaceId, bool), Option<band::AxisSpeeds>>,
    flats: &mut BTreeMap<(FaceId, Read), Option<Surface>>,
    bands: &cone::Cache,
    spans: &mut BTreeMap<FaceId, band::crease::Kept<'b>>,
    kept_speeds: &mut band::KeptSpeeds,
    asked: &'n AskedNets<'b>,
    cells: &mut general::KeptCells<'n>,
    boxes: &mut band::KeptBoxes,
    lifts: Lifts,
    edges: &mut BTreeMap<FaceId, KeptFace<'b>>,
    narrows: &mut NarrowEnds,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let (ia, ib) = (a.id(), b.id());
    // The pair's shared vertices, read once (row PF4464: read again at each use, each read
    // scanning both faces' uses).
    let corners_kept: OnceCell<Vec<Corner>> = OnceCell::new();
    let mut kept_face = |f: Face<'b>| {
        edges
            .entry(f.id())
            .or_insert_with(|| (bounds(f), f.bounding_box(), Rc::new(Rim::of(f))))
            .clone()
    };
    let ((bounds_a, box_a, rim_a), (bounds_b, box_b, rim_b)) = (kept_face(a), kept_face(b));
    let rimmed = [(a, &*rim_a), (b, &*rim_b)];
    let corners_of = || corners_kept.get_or_init(|| corners_in(body, rimmed));
    // Each face's accuracy joined with the records of the rim edges and vertices near where
    // the two may meet ([`records_near_in`]): the pair may cross by such an entity's miss.
    let near = records_near_in(rimmed, [box_a, box_b], body.resolution().zone().mm());
    // perf: Face::accuracy reads every use. The face is unchanged
    // across pairs, only the records near this meeting vary.
    let accs = rimmed.map(|(_, rim)| match (rim.accuracy, near) {
        (Some(x), Some(n)) => {
            if n > x {
                n
            } else {
                x
            }
        }
        (x, n) => x.or(n).unwrap_or(Accuracy::ZERO),
    });
    let res = body.resolution();
    // The coincidence reach the boolean reads (PF1179, one rule kernel-wide): the tolerance
    // and the rounding of the copies past it, at the largest coordinate the body reaches, so
    // the check never reads as a crossing what the boolean decided is one place.
    let size = body.bounding_box().map_or(0.0, |e| {
        [e.min(), e.max()]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0, |m: f64, x| m.max(x.abs()))
    });
    let allowed = coincidence_reach_3d(res, accs[0], accs[1], size).mm();
    out.asked.allowed = allowed;
    let open = |why| Undecided::FacesCross {
        a: ia,
        b: ib,
        depth: whole(),
        allowed: Length::from_mm(allowed),
        why,
    };
    let (Some(ea), Some(eb), Some(ba), Some(bb)) = (
        pair_box(a, b, budget, stop)?,
        pair_box(b, a, budget, stop)?,
        bounds_a,
        bounds_b,
    ) else {
        out.undecided.push(open(Why::Enclosure));
        return Ok(());
    };
    // The contact classifier on each edge the pair shares.
    let zone = res.zone().mm();
    let shared: Vec<EdgeId> = ba
        .iter()
        .filter(|x| bb.iter().any(|y| y.edge == x.edge))
        .map(|x| x.edge)
        .collect();
    // One list for the pair and the proof asked last, which reads it after the pair has returned.
    let shared = Arc::new(shared);
    let mut apart = false;
    // A shared edge the faces part from slowly (module doc, rim strips).
    let mut slow = false;
    // The shared edges the faces part from slowly.
    let mut slow_edges: Vec<EdgeId> = Vec::new();
    // The first shared edge whose fold ties (module doc, "Tied folds on one surface").
    let mut tied: Option<EdgeId> = None;
    // Whether a shared edge is a smooth joint (module doc, "Flat faces as their planes").
    let mut smooth_joint = false;
    // The shared edges the faces leave as a crease (module doc, "Corners decided first", a
    // crease's unbanded end).
    let mut creases: Vec<EdgeId> = Vec::new();
    for &e in shared.iter() {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        // An edge of more fins (a sheet standing on a solid's edge) is read on the pair's two
        // fins (row PF1963); where those do not part (a fold whose bends tie, or a leaving
        // not read) it is left to the search as before, not taken as tangent.
        let manifold = edge.fins().len() == 2;
        let read = fold(edge, [ia, ib], zone);
        if !manifold && matches!(read, Some(Fold::Tied) | None) {
            continue;
        }
        match read {
            Some(Fold::Apart { smooth }) => {
                apart = true;
                smooth_joint |= smooth;
                if smooth {
                    slow = true;
                    slow_edges.push(e);
                } else {
                    creases.push(e);
                }
            }
            Some(Fold::Parted) => {
                slow = true;
                slow_edges.push(e);
            }
            // Bends that tie part at a higher order where the net shows it (module doc, "A slow
            // parting at higher order").
            Some(Fold::Tied) if side::leaves_slowly([a, b], [ea, eb], edge, zone) => {
                slow = true;
                slow_edges.push(e);
            }
            Some(Fold::Tied) | None => {
                if ![a, b].iter().any(|f| flank::is_meridian(f.surface(), zone)) {
                    tied = tied.or(Some(e));
                    continue;
                }
                let mut uses = edge.uses().map(|u| match u.geom() {
                    UseGeom::Pcurve { curve, interval } => {
                        Some((curve, *interval, u.face().surface()))
                    }
                    UseGeom::Point(_) => None,
                });
                let transverse = match (uses.next(), uses.next(), uses.next()) {
                    (Some(Some(x)), Some(Some(y)), None) => {
                        flank::transverse_screw_edge([x, y], budget, stop)
                    }
                    _ => Ok(false),
                };
                let transverse = match transverse {
                    Ok(t) => t,
                    Err(h) => return halt(h, open, out),
                };
                if transverse {
                    // Keep the conservative slow-edge search. Transversality does
                    // not say which way the trims leave or exclude another crossing.
                    slow = true;
                    slow_edges.push(e);
                } else {
                    tied = tied.or(Some(e));
                }
            }
        }
    }
    // A tied fold is decided only where the closed forms, or their numbers, prove the faces one
    // surface, with width, at the pair's reach (module doc, "Tied folds on one surface"): then
    // nothing lies on either side of the other near the edge, and the coincident rule reads the pair.
    // That closed form is the pair's own, kept for the asking below.
    let mut proved_one: Option<Intersection> = None;
    if let Some(e) = tied {
        let one = if analytic(a.surface()) && analytic(b.surface()) {
            if budget.charge(1).is_err() {
                out.undecided.push(open(Why::Exhausted));
                return Ok(());
            }
            let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
            match over_faces(a.surface(), &ea, b.surface(), &eb, reach, res) {
                Closed::Solved(Intersection::Coincident(pieces))
                    if pieces.iter().any(|o| o.has_width(a.surface(), allowed)) =>
                {
                    Some(Intersection::Coincident(pieces))
                }
                _ => None,
            }
        } else if a.surface() == b.surface() {
            // One spline or procedural surface, as below: its two faces lie on each other here.
            let pieces = one_surface_overlap(a.surface().domain(), ea, eb);
            pieces
                .iter()
                .any(|o| o.has_width(a.surface(), allowed))
                .then_some(Intersection::Coincident(pieces))
        } else {
            None
        };
        let Some(one) = one else {
            out.undecided.push(Undecided::FacesTangent {
                a: ia,
                b: ib,
                edge: e,
            });
            return Ok(());
        };
        proved_one = Some(one);
    }
    // A plane meeting a NURBS face only next to sides of its domain, from the nets (`side`
    // module doc), or a NURBS face standing on its own rim row's plane with the other face
    // beyond it (`side` module doc, "Beyond a rim's plane", row PF3699): every common point is
    // within the allowance of that face's boundary, so no crossing.
    let accs_mm = accs.map(|acc| acc.length().mm());
    let faces = [a, b];
    let check_contact = shared.is_empty()
        && match touch {
            Touching::Unasked => false,
            Touching::ShellsApart => apart_shells(a, b),
            Touching::Any => true,
        };
    // Faces of shells apart that share no vertex: whether they touch is their distance
    // (module doc, shells touching).
    // Separate trimmed panels may be charts of the very same spline.
    // In that case the ordinary coincident-surface classifier below
    // already intersects the parameter boxes on every periodic lift.
    // Avoid speculative separation tests derived for different nets.
    // Still ask all edge, shell, fold and overlap questions.
    let same_net =
        !check_contact && matches!(a.surface(), Surface::Nurbs(_)) && a.surface() == b.surface();
    if !same_net && !check_contact && !shared.is_empty() && tied.is_none() && apart {
        match ruling::scan(budget, stop, |share| {
            cone::decide(body, a, b, allowed, share, stop, bands)
                .or_else(|| cone::decide(body, b, a, allowed, share, stop, bands))
        }) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(reason) => return halt(reason, open, out),
        }
    }
    if !check_contact
        && tied.is_none()
        && apart
        && let &[id] = shared.as_slice()
        && matches!(
            (a.surface(), b.surface()),
            (Surface::Cone(_), Surface::Nurbs(_)) | (Surface::Nurbs(_), Surface::Cone(_))
        )
    {
        match ruling::scan(budget, stop, |share| {
            ruling::transverse::prove(a, b, id, allowed, share, stop)
        }) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(reason) => return halt(reason, open, out),
        }
    }
    let by_distance = check_contact && corners_of().is_empty();
    match ruling::scan(budget, stop, |share| {
        ruling::near_trim(a, b, &shared, allowed, share, stop)
    }) {
        Ok(true) if by_distance => {
            return near_touch(body, [a, b], (allowed, size), budget, stop, out);
        }
        Ok(true) if check_contact => {
            let (rims, at) = ([&**ba, &**bb], [allowed, size]);
            return rims_touch(body, [a, b], rims, corners_of(), at, budget, stop, out);
        }
        Ok(true) => return Ok(()),
        Ok(false) => {}
        Err(reason) => return halt(reason, open, out),
    }
    if !check_contact
        && apart
        && tied.is_none()
        && let [edge] = shared.as_slice()
        && matches!(
            (a.surface(), b.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
        )
    {
        match ruling::scan(budget, stop, |share| {
            quadratic_joint::separate(a, b, *edge, allowed, share, stop)
        }) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(reason) => return halt(reason, open, out),
        }
    }
    // A procedural face against a plane is read as its net, a pad from it (`side` module doc,
    // "A procedural face's net"; row PF4833).
    let mut read_as_net = |f: Face<'b>, other: Face<'b>| {
        if matches!(
            (other.surface(), f.surface()),
            (Surface::Plane(_), Surface::Procedural(_))
        ) {
            kept_net(asked, f, budget, stop)
        } else {
            Ok((Cow::Borrowed(f.surface()), 0.0))
        }
    };
    let [(side_a, side_pad_a), (side_b, side_pad_b)] = match (read_as_net(a, b), read_as_net(b, a))
    {
        (Ok(x), Ok(y)) => [x, y],
        (Err(h), _) | (_, Err(h)) => return halt(h, open, out),
    };
    let fits = |k: usize, strip, room| {
        let (Some(&face), Some(&acc)) = (faces.get(k), accs_mm.get(k)) else {
            return false;
        };
        side::boundary_within(face, strip, acc, zone, room, budget)
    };
    // A crossing confined to a rim can still be contact between
    // separate shells. Leave those pairs to the touch classifier.
    if !check_contact
        && side::meets_near_sides_only(
            &side_a,
            &side_b,
            [ea, eb],
            [side_pad_a, side_pad_b],
            allowed,
            fits,
        )
    {
        return Ok(());
    }
    // A plane, or a net as flat as one, and a NURBS face meeting along shared edges, decided
    // whole from the net's height over the plane (`band` module doc, "Creases on a plane"; row PF2576): before the
    // strips and bands where a shared edge's pcurve runs across the net's box (no side band
    // is proved there), else at the first ask they leave. Where a cell is left undecided the
    // pair is asked as before, with what the proof left of its grant.
    // perf: SD250 (PF2576): the cells' proof once on each plane x NURBS pair sharing an edge
    // that runs across the box or reaches an ask, in place of the crease's trace where it
    // decides. PF6926: a net x net pair, one of them flat, is tried where the edge runs across
    // the box. At the first ask only where the other is curved (PF7834: the ask the bands of a
    // cone's net and its cap's leave ran to the pair's limit): two flat nets' bands decide them
    // for less (a block's twin took twice its work with both). Reading a net's heights costs a
    // product a control point, once a face.
    let plane = |f: Face<'_>| matches!(f.surface(), Surface::Plane(_));
    if !check_contact
        && tied.is_none()
        && (shared.is_empty() || (apart && shared.len() == 1))
        && matches!(
            (a.surface(), b.surface()),
            (Surface::Cylinder(_), Surface::Nurbs(_)) | (Surface::Nurbs(_), Surface::Cylinder(_))
        )
    {
        match ruling::scan(budget, stop, |share| {
            ruling::linear::prove(a, b, &shared, allowed, share, stop)
        }) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(reason) => return halt(reason, open, out),
        }
    }
    if !check_contact
        && !same_net
        && apart
        && tied.is_none()
        && let &[id] = shared.as_slice()
        && matches!(
            (a.surface(), b.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
        )
    {
        match ruling::scan(budget, stop, |share| {
            ruling::surface_joint::prove(a, b, id, allowed, zone, share, stop)
        }) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(reason) => return halt(reason, open, out),
        }
    }
    // Strict separation of a cylinder from a plane or a spline on a
    // disjoint trim. Keep tangencies and inter-shell contact checks.
    if !check_contact
        && tied.is_none()
        && shared.is_empty()
        && matches!(
            (a.surface(), b.surface()),
            (Surface::Cylinder(_), Surface::Nurbs(_) | Surface::Plane(_))
                | (Surface::Nurbs(_) | Surface::Plane(_), Surface::Cylinder(_))
        )
    {
        match ruling::scan(budget, stop, |share| {
            ruling::far_cylinder(a, b, allowed, share, stop)
        }) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(reason) => return halt(reason, open, out),
        }
    }
    // Two curved faces on shared edges, decided whole from both faces' enclosures (`band::both`,
    // row PF6873): before the bands, whose many pieces and the search they leave are what it
    // spares. The two proofs share one part of the grant, and no pair is tried by both.
    // perf: PF6873: a pair the proof does not decide pays for its cells and is then asked as
    // before: up to 1.3e9 instructions, at the most cells. A shallow joint whose bands were
    // cheap costs more where it is proved too: one curved wall on one curved sheet, leaving it at
    // slope 0.05, 0.07e9 -> 0.58e9 (at 0.1, 0.07e9 -> 0.24e9; upright, 0.046e9 -> 0.011e9).
    if !same_net
        && proved_one.is_none()
        && !shared.is_empty()
        && !band::crease::has_flat(faces, allowed, spans)
        && on_share(budget, &mut out.asked, |own| {
            band::both::joined_clean(faces, &shared, allowed, zone, spans, own, stop)
        })
        .map_err(|_| CheckError::Cancelled)?
    {
        return Ok(());
    }
    let mut aside =
        shared.is_empty() || a.surface().exact_net().is_none() || b.surface().exact_net().is_none();
    let mut creased = !plane(a)
        && !plane(b)
        && (shared.is_empty() || !band::crease::flat_beside_curved(faces, allowed, spans));
    if band::crease::across_the_box([a, b], &shared, allowed, spans) {
        creased = true;
        let most = band::crease::Cells::Most;
        if crease_clean([a, b], &shared, zone, spans, most, budget, &mut out.asked) {
            return Ok(());
        }
    } else if !slow && tied.is_none() && !creases.is_empty() && (plane(a) || plane(b)) {
        // A plane and a net that leave each other at a crease along a side of the net: the
        // heights over the plane decide it in some cells, where the bands beside it cut the
        // edge into pieces and prove every pair of them (row PF7708). Chosen from the faces'
        // kinds and folds, before anything is asked.
        // perf: PF7708: a pair these cells leave undecided (at most `FEW_CELLS` of them) pays
        // for them and is banded and asked as before.
        let few = band::crease::Cells::Few;
        if crease_clean([a, b], &shared, zone, spans, few, budget, &mut out.asked) {
            return Ok(());
        }
    }
    // The closed-form intersection: one unit (already charged and asked for a tied fold).
    if proved_one.is_none() && budget.charge(1).is_err() {
        out.undecided.push(open(Why::Exhausted));
        return Ok(());
    }
    // Two balls' faces with a plane between them, square to the line of the centres (module doc,
    // "Two balls side by side", row PF8798): their boxes may well meet.
    if shared.is_empty() && !check_contact && corners_of().is_empty() {
        match balls::apart([a, b], (allowed, zone, size), budget, stop) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(h) => return halt(h, open, out),
        }
    }
    // Two faces each a plane or a NURBS face proved flat, or a cylinder and a NURBS face
    // proved on a cylinder, meeting at a smooth joint (module doc, "Flat faces as their
    // planes", "A net on its partner's cylinder"): asked of the closed forms as those
    // surfaces, and taken only where that answer is that they are one surface. Decided from
    // the geometry before anything is asked; any other answer leaves the pair to be asked as
    // before.
    // perf: one plane or cylinder recognition per NURBS face in such a pair (kept for its
    // other pairs), and one closed form a pair, in place of the joint's trace where they are
    // one surface.
    // A plane and a net proved a ball are asked as their closed form too, whole, unless their
    // contact is asked ("A ball's net on a plane", row PF7719): decided from the two surfaces
    // before anything is asked.
    let ball = if proved_one.is_none() && !check_contact {
        ball_section([(a, ea), (b, eb)], allowed, accs, res, stop, budget)
    } else {
        None
    };
    // So are a cylinder's wall and a net proved a ball that cross at an angle ("A ball's net on a
    // wall", row PF7719), traced on regular charts of the two: the refusal of that trace is the
    // pair's.
    let ball = if ball.is_none() && proved_one.is_none() && !check_contact {
        let march = cells.march();
        match ball_on_wall([(a, ea), (b, eb)], allowed, res, march, stop, budget) {
            Ok(x) => x,
            Err(SsiError::Stopped) => return Err(CheckError::Cancelled),
            Err(SsiError::Budget(_)) => {
                out.undecided.push(open(Why::Exhausted));
                return Ok(());
            }
            Err(cause) => {
                out.undecided.push(Undecided::SsiRefused {
                    a: ia,
                    b: ib,
                    cause,
                });
                return Ok(());
            }
        }
    } else {
        ball
    };
    // And two faces of one ball, a net among them ("Two nets of one ball", row PF8328).
    let ball = if ball.is_none() && proved_one.is_none() {
        one_ball([a, b], allowed, res, stop, budget)
    } else {
        ball
    };
    let flat_one = if let Some((x, on, off)) = ball {
        Some((x, on, Some(off)))
    } else if proved_one.is_none() && smooth_joint && !asks_closed_forms(a.surface(), b.surface()) {
        let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
        flat_coincident([(a, ea), (b, eb)], zone, reach, res, flats, stop, budget)
            .map(|(x, planes)| (x, planes, None))
    } else if proved_one.is_none()
        && check_contact
        && !by_distance
        && !asks_closed_forms(a.surface(), b.surface())
    {
        // The strips cut round a shared vertex take a contact along a rim with them: two
        // flat faces at an angle are asked as their planes, whole (module doc, "Shells
        // touching").
        // perf: PF6386: a plane recognition of each net of a pair of shells apart that
        // share a vertex, in place of the pair's trace where both are flat.
        crossing_planes([(a, ea), (b, eb)], allowed, accs, res, stop, budget)
            .map(|(x, planes, off)| (x, planes, Some(off)))
    } else {
        None
    };
    // The surfaces the closed form's pieces are charted on: the faces' own, or their planes.
    let charted_on: [&Surface; 2] = match &flat_one {
        Some((_, [pa, pb], _)) => [pa, pb],
        None => [a.surface(), b.surface()],
    };
    let closed = if proved_one.is_some() {
        proved_one
    } else if let Some((x, _, _)) = &flat_one {
        Some(x.clone())
    } else if asks_closed_forms(a.surface(), b.surface()) {
        // The closed forms read the same reach: the intersector's tolerance is the largest
        // of the resolution and the accuracies it is given, so both are given as the reach.
        let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
        // One sphere on two frames (module doc, "One sphere on two frames"; row PF3090): the
        // second face asked as the first's sphere, over that sphere's whole domain. Decided
        // from the two spheres before anything is asked.
        let (sb, eb_on) = match on_one_sphere(a.surface(), b.surface(), allowed) {
            Some((s, bx)) => (Cow::Owned(s), bx),
            None => (Cow::Borrowed(b.surface()), eb),
        };
        // A ball and a cylinder a rounding off touching inside it (`node` module doc, row
        // PF10173): the reading that leaves out what the walls share about the touch, taken only
        // where the faces there are proved to lie side by side. That says nothing of how near two
        // faces come that share a corner alone: a pair scored for that is asked as any other.
        let mut near = None;
        if !check_contact || by_distance {
            near = analytic::near_node(a.surface(), &ea, b.surface(), &eb, reach, res);
        }
        if let Some(n) = &near {
            match node::side_by_side(body, [a, b], n, (allowed, zone), budget, stop) {
                Ok(true) => {}
                Ok(false) => near = None,
                Err(h) => return halt(h, open, out),
            }
        }
        let met = match near {
            Some(n) => Closed::Solved(n.answer),
            None => over_faces(a.surface(), &ea, &sb, &eb_on, reach, res),
        };
        // A thin lens between a ring and a rod read as one touch by five places of it (PF5039).
        // perf: the closed form once more, for a ring torus and a cylinder alone.
        let how = (analytic::ThinLens::Touch, analytic::Places::Stated);
        if matches!(met, Closed::Solved(_))
            && analytic::ring_rod_sides_sampled(a.surface(), &ea, &sb, &eb_on, reach, res, how)
        {
            out.owed
                .extend([ia, ib].map(|f| (Entity::Face(f), Owed::RingRodSide)));
        }
        match met {
            // Partly one surface (an extrusion partly in a plane): the traced answer reads
            // its crossings and its coincidence together.
            Closed::Solved(Intersection::Mixed { .. }) => None,
            Closed::Solved(x) => Some(x),
            _ => None,
        }
    } else if same_net || a.surface() == b.surface() {
        // One surface in one parameterization (module doc, "One NURBS surface"): the faces
        // share every point of both their uv boxes, and nothing else is asked.
        Some(Intersection::Coincident(one_surface_overlap(
            a.surface().domain(),
            ea,
            eb,
        )))
    } else {
        // Two nets that are extrusions along one line (row PF7702), as the builder's
        // intersector reads them: where their profiles touch, the trace of what the strips
        // leave ends on a contact it cannot tell from a crossing.
        // perf: one net's rows compared a pair of nets, the second's where the first is an
        // extrusion, in place of the pair's trace where both are.
        let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
        analytic::one_sweep(a.surface(), &ea, b.surface(), &eb, reach, res)
    };
    // The traced answer, and how far the bands' dropped tube end runs reach from each of
    // [`corners_in`] (0 where none, and where nothing is traced).
    // Where each traced answer's ask lies in space, for a shared piece it finds (module doc,
    // "Coincident surfaces", "A shared piece found by an ask"): the images of the ask's two
    // boxes (`None` where one is not enclosed), and the nets' pads.
    let mut scopes: Vec<([Option<Extent3d>; 2], f64)> = Vec::new();
    // Whether an ask whose surfaces are proved apart in direction is left with a shared piece
    // and no curve known (module doc, "Narrow asks across a crossing").
    let mut unsettled = false;
    let (traced, runs, trims): (Vec<Traced>, Vec<f64>, band::Trims) = if closed.is_some() {
        (Vec::new(), Vec::new(), band::Trims::of(body, &shared))
    } else {
        // Two walls either side of a plane that the rims of both lie on, or of a surface through the rim
        // they share (module doc, "Either side of a plane"): every common point is within the allowance
        // of one of the rims, so no crossing farther from both than that.
        // Whether shells apart touch there is left to the search.
        // perf: the cells of two faces for a pair of analytic walls about to be traced.
        // perf: where the shared rim lies on no plane, its pieces and their pairs too, 1,000 to 7,100
        // units where two tubes were proved and 10,000 at most, proved or not; the pair is then not
        // traced where it is proved (PF11512).
        if !check_contact {
            match scx_bodyq::meet_at_rims_on_a_plane(a, b, allowed, budget, stop) {
                Ok(Some(near)) if near <= allowed => return Ok(()),
                Ok(_) => {}
                Err(e) => return halt(e.into(), open, out),
            }
        }
        let within = Length::from_mm(allowed * WITHIN);
        // The rim strips (module doc): two units, one a face.
        if budget.charge(2).is_err() {
            out.undecided.push(open(Why::Exhausted));
            return Ok(());
        }
        // Each face's surface as the general intersector is asked it: a blend as its exact
        // net (module doc, "Blend faces"), whose speeds and partials the strips and bands
        // read too, so all three are of the same points.
        let kept = (
            kept_net(asked, a, budget, stop),
            kept_net(asked, b, budget, stop),
        );
        let [(net_a, pad_a), (net_b, pad_b)] = match kept {
            (Ok(x), Ok(y)) => [x, y],
            (Err(h), _) | (_, Err(h)) => return halt(h, open, out),
        };
        let nets = [net_a, net_b];
        let pads = [pad_a, pad_b];
        // A procedural face's net is within its bound of the face's surface (module doc,
        // "Procedural faces as their nets"): each face's accuracy as asked carries it. A face whose
        // grown accuracy is no accuracy is refused as its surface would be (PF1632).
        let asked_accs = match grown(accs, [pad_a, pad_b]) {
            Ok(asked) => asked,
            Err(operand) => {
                out.undecided.push(Undecided::SsiRefused {
                    a: ia,
                    b: ib,
                    cause: SsiError::Procedural { operand },
                });
                return Ok(());
            }
        };
        // Each face's strips, narrow ends and bands are read on its net, so every distance
        // they bound ends a pad from the face's points at each end (module doc, "Procedural
        // faces as their nets"): each narrow strip is narrower by twice its face's pad, and
        // each face's accuracy on its net is its own plus twice the pad (0 for a face asked as
        // itself or as its exact net).
        let narrow = pads.map(|pad| net_room(allowed * RIM, pad) / 3.0);
        let on_net = [(accs[0], pad_a), (accs[1], pad_b)]
            .map(|(acc, pad)| net_accuracy(acc.length().mm(), pad));
        // Where the nets' pads alone leave a shared edge no band (`band` module doc,
        // "Procedural definitions"), the bands read each fitted procedural face's definition
        // that encloses its partials over the face's box: its points are the face's, so its
        // bands carry no pad. Elsewhere they read the nets, a pad off (a drafted wall fitted
        // within 1e-6, whose definition's enclosures are wider than its net's). A straight
        // meridian flank whose net would be refused with the rim records included (#742)
        // can also use its definition. This only chooses what to try before an ask.
        // perf: one definition `axis_speeds` per such face (kept for its other pairs), and
        // the band proof's enclosures on the definition's formula in place of the net's, only
        // on pairs whose bands the nets are predicted not to prove (row PF2461).
        // The sharpest crease the pair shares as its edges' midpoint readings see it (`band`
        // module doc, "Sharp creases"); a right angle where none is read. It predicts when the
        // individual through-edge estimate consumes the allowance, to choose the surface the
        // band proof reads: it discards nothing, and the proof still settles every cut.
        let sharpest = shared
            .iter()
            .filter_map(|&e| crate::parting(body.edge(e)?, [ia, ib], zone))
            .fold(FRAC_PI_2, f64::min);
        let by_definition = !shared.is_empty() && band::pads_leave_no_band(pads, allowed, sharpest);
        let mut own_speeds = [None; 2];
        for (own, (f, bx, pad, acc, grown)) in own_speeds.iter_mut().zip([
            (a, ea, pad_a, accs[0], on_net[0]),
            (b, eb, pad_b, accs[1], on_net[1]),
        ]) {
            if pad <= 0.0 {
                continue;
            }
            // perf: such a pair was refused at once; its bands and asks now run (PF10904).
            let wall = !shared.is_empty()
                && grown >= allowed
                && acc.length().mm() < allowed
                && flank::is_meridian(f.surface(), zone);
            let key = (f.id(), true);
            *own = match speeds.get(&key) {
                Some(&kept) if by_definition || wall => kept,
                None if by_definition => *speeds
                    .entry(key)
                    .or_insert_with(|| band::axis_speeds(f.surface(), bx)),
                None if wall => match flank::speeds(f.surface(), bx, budget, stop) {
                    Ok(read) => *speeds.entry(key).or_insert(read),
                    Err(h) => return halt(h, open, out),
                },
                _ => None,
            };
        }
        // A face whose accuracy on its net reaches the allowance leaves no room under it:
        // no strip, band or claim read on the net can settle anything, so the pair is refused
        // as its surface would be, decided from the bounds before anything is asked (a draft
        // wall's fit at half the allowance: module doc, "Procedural faces as their nets").
        // Not where the face is read by its definition at the pair's shared edges and its own
        // accuracy is under the allowance (row PF2580, `band` module doc, "Procedural
        // definitions"): there the bands are proved on the definition, the strips read on
        // the net have no width, and the pair is refused as before unless every shared edge
        // is banded (below).
        // Nor on a pair that shares no edge and no vertex, where the two pads together are
        // within the ask's coincidence (row PF2671: opposite walls of a twisted sweep, 10 mm
        // apart): it has no strip, band or claim under the allowance to settle, only whether
        // the faces meet, and a common point of the faces has points of the two nets within
        // the pads' sum of each other, which the intersector does not drop (it drops a piece
        // pair only when proved apart by more than the coincidence) and so cannot answer
        // empty. It is asked on the nets as any pair is. Decided from the topology and the
        // bounds before anything is asked.
        let pads_within = (Ivl::from(pad_a) + Ivl::from(pad_b)).hi
            <= coincident(res, asked_accs[0], asked_accs[1]).mm();
        let apart = pads_within && shared.is_empty() && corners_of().is_empty();
        let [(held_a, lifted_a), (held_b, lifted_b)] = [
            (pads[0], on_net[0], own_speeds[0], accs[0]),
            (pads[1], on_net[1], own_speeds[1], accs[1]),
        ]
        .map(|(pad, on_net, own, acc)| {
            let held = pad > 0.0 && on_net >= allowed && !apart;
            (held, held && own.is_some() && acc.length().mm() < allowed)
        });
        let lifted = [lifted_a, lifted_b];
        if let Some(operand) = [held_a && !lifted_a, held_b && !lifted_b]
            .iter()
            .position(|&r| r)
        {
            out.undecided.push(Undecided::SsiRefused {
                a: ia,
                b: ib,
                cause: SsiError::Procedural { operand },
            });
            return Ok(());
        }
        // Wide strips only beside a slow parting, where the faces part too slowly for the
        // search to separate them at the narrow strip's rim (module doc).
        let wide = [(on_net[0], narrow[0]), (on_net[1], narrow[1])].map(|(acc, narrow)| {
            if slow {
                (allowed - acc).max(0.0)
            } else {
                narrow
            }
        });
        // Each face's narrow ends (module doc, "Narrow ends"), decided from the geometry
        // before anything is asked: no common point with its parameters there crosses.
        let ends = [(a, &nets[0], ea, on_net[0]), (b, &nets[1], eb, on_net[1])]
            .map(|(f, net, bx, acc)| narrows.ends(f, net, bx, (allowed - acc).max(0.0), budget));
        // Each face's speeds over its box, as asked (the same net and box in every pair).
        let face_speeds = [(a, &nets[0], ea), (b, &nets[1], eb)].map(|(f, net, bx)| {
            *speeds
                .entry((f.id(), false))
                .or_insert_with(|| band::axis_speeds(net, bx))
        });
        // On a pair meeting only at shared vertices, the sides along the curve edges that end
        // there are cut wide (module doc, "Rim strips"; row PF2470), chosen from the topology
        // before anything is asked.
        let at_corners: Vec<VertexId> = if shared.is_empty() {
            corners_of().iter().map(|k| k.vertex).collect()
        } else {
            Vec::new()
        };
        // So are the sides along a shared edge that is known to its faces no nearer than the
        // narrow strips are wide (module doc, "Rim strips"; row PF1992).
        // Between two analytic faces the narrow strips stand: a wider cut only moves the
        // search's cell edges there (two tubes at a bend's end were no longer decided).
        let traced = [a, b].map(|f| matches!(f.surface(), Surface::Procedural(_)));
        let loose: Vec<EdgeId> = (shared.iter().copied())
            .filter(|_| traced.contains(&true))
            .filter(|&e| {
                let known = |f: Face<'_>| {
                    f.uses().filter(|u| u.edge().id() == e).any(|u| {
                        crate::gaps::stated(u.bound(), 0.0)
                            .max(crate::gaps::stated(u.edge().accuracy(), 0.0))
                            > narrow[0].min(narrow[1])
                    })
                };
                known(a) || known(b)
            })
            .collect();
        let corner_wide = on_net.map(|acc| (allowed - acc).max(0.0));
        let [at_a, at_b] = corner_wide.map(|w| (w, at_corners.as_slice(), loose.as_slice()));
        // A rim strip can rule out a crossing, but it contains precisely
        // the edge and corner witnesses needed for shell contact.
        // At an existing point joint, keep the corner strips chosen
        // above. A tangency there belongs to the recorded vertex.
        // Faces proved apart hold no witness of either kind, and are not asked: an ask over a
        // whole rim can end on the rim's own curve, where the branch only touches the ask's
        // side and the intersector refuses it (row PF6567). A witness lies within the
        // allowance of each face, and each face's rim within it of the rim's edges.
        // Not where both faces fill their windows: no part of a window is trimmed away for a
        // branch to lie in, and the cells would only do the intersector's work before it.
        // Chosen from the two trims before either is asked; it clears no pair by itself.
        // perf: each boundary pcurve enclosed once a face, against up to `PAIRS` pairs of cells.
        let filled = || {
            [(&ba, ea), (&bb, eb)].iter().all(|(rim, window)| {
                let &(seen, filled) = rim
                    .fills
                    .get_or_init(|| (*window, parted::fills(rim, *window)));
                if seen == *window {
                    filled
                } else {
                    parted::fills(rim, *window)
                }
            })
        };
        if check_contact && at_corners.is_empty() && !filled() {
            match parted::parted(
                [a, b],
                [ea, eb],
                &[],
                4.0 * allowed,
                parted::PAIRS,
                budget,
                stop,
            ) {
                Ok(true) => return Ok(()),
                Ok(false) => {}
                Err(h) => return halt(h, open, out),
            }
        }
        let (ia_box, ib_box) = if check_contact && at_corners.is_empty() {
            (ea, eb)
        } else {
            let (Some(ia_box), Some(ib_box)) = (
                inner(
                    a,
                    &nets[0],
                    ea,
                    face_speeds[0].as_ref(),
                    narrow[0],
                    wide[0],
                    at_a,
                )
                .and_then(|x| narrow::less(x, &ends[0])),
                inner(
                    b,
                    &nets[1],
                    eb,
                    face_speeds[1].as_ref(),
                    narrow[1],
                    wide[1],
                    at_b,
                )
                .and_then(|x| narrow::less(x, &ends[1])),
            ) else {
                // A face wholly within its strips (or its narrow ends) scores within them
                // everywhere.
                if check_contact {
                    let (rims, at) = ([&**ba, &**bb], [allowed, size]);
                    return rims_touch(body, [a, b], rims, corners_of(), at, budget, stop, out);
                }
                return Ok(());
            };
            (ia_box, ib_box)
        };
        if !shared.is_empty() {
            match ruling::scan(budget, stop, |share| {
                ruling::past_end([(a, corner_wide[0]), (b, corner_wide[1])], share, stop)
            }) {
                Ok(true) => return Ok(()),
                Ok(false) => {}
                Err(h) => return halt(h, open, out),
            }
        }
        // The bands beside shared edges (module doc): each edge's two bands are proved
        // apart, so the first face less all its bands is asked against the other as the
        // strips cut it, and each band of the first against the second less that edge's band.
        // Decided before anything is asked. A pair answered in closed form is asked whole
        // (module doc, "The band").
        // A face whose surface is procedural as asked either way, its net or itself, is
        // refused at the pair's first ask, whatever its bands, and so is the pair (module doc,
        // "Blend faces"); the first face's operand where both would be, and the second's only
        // where the first is asked as no procedural surface either way. Then the bands are
        // proved only where they might leave nothing to ask (`band::banded`, row PF2396).
        let procedural = |s: &Surface| matches!(s, Surface::Procedural(_));
        let refused = procedural(&nets[0]) || (!procedural(a.surface()) && procedural(&nets[1]));
        let band::Banded {
            mut corner_reads,
            bands,
            trims: banded_trims,
            short,
        } = if general::in_closed_form(a.surface(), &ea, b.surface(), &eb, res, within) {
            band::Banded {
                trims: band::Trims::of(body, &shared),
                ..Default::default()
            }
        } else {
            // Each face as its bands read it (`by_definition` above): its definition, no
            // pad, or its net.
            let read = [
                (a, &nets[0], pad_a, face_speeds[0], own_speeds[0]),
                (b, &nets[1], pad_b, face_speeds[1], own_speeds[1]),
            ]
            .map(|(f, net, pad, net_speeds, own)| match own {
                Some(sp) => (f.surface(), 0.0, Some(sp)),
                None => (&**net, pad, net_speeds),
            });
            band::banded(
                body,
                [a, b],
                read.map(|r| r.0),
                [ea, eb],
                [&ends[0], &ends[1]],
                [&ba, &bb],
                &shared,
                read.map(|r| r.2),
                read.map(|r| r.1),
                own_speeds.iter().any(Option::is_some),
                allowed,
                refused.then_some(ia_box),
                boxes,
                lifts,
                budget,
                stop,
            )
        };
        out.asked.short |= short;
        // A face trimmed past its seam has pcurves outside the one turn its box is cut to: its
        // tubes are read where the box holds them (module doc, "The band").
        let domains = [nets[0].domain(), nets[1].domain()];
        let bands: Vec<_> = bands
            .into_iter()
            .map(|(e, [s, t])| {
                let strips = [
                    s.turned_into(domains[0], ia_box),
                    t.turned_into(domains[1], ib_box),
                ];
                (e, strips)
            })
            .collect();
        // Where no band holds the shared edges' ends, a net is asked all round a pole one of them
        // ends at (module doc, "Round a net's pole"; row PF4788).
        // perf: a wider ask of such a pair, whose crossings past the trim are traced too; the
        // general method refused the narrower one. The check costs 10 to 16% more on two bodies
        // measured, both undecided before. None where the pole's end was already cut off the box.
        let (ia_box, ib_box) = if bands.is_empty() {
            let at: Vec<VertexId> = shared
                .iter()
                .filter_map(|&e| body.edge(e))
                .flat_map(Edge::ends)
                .collect();
            (
                corner::round_poles(a, b, &at, ea, ia_box),
                corner::round_poles(b, a, &at, eb, ib_box),
            )
        } else {
            (ia_box, ib_box)
        };
        // A face read on its definition past its net's room (`lifted`, above) leaves the pair
        // to its bands: where a shared edge is not banded the pair is refused as before,
        // decided from the bands before anything is asked (row PF2580).
        // perf: SD297 (row PF2580): such a pair's bands are proved where it was refused at
        // once: the framed quarter-turn sheets' whole Full check goes 0.72e9 -> 5.81e9
        // instructions (twist), 0.64e9 -> 5.13e9 (end scale) and 0.94e9 -> 9.22e9 (upright,
        // proved at 128 pieces; test profile), the images enclosed apart on the definitions
        // (`band::images_apart`); a cancellation through the frame law is the lever.
        if let Some(operand) = lifted.iter().position(|&l| l)
            && shared.iter().any(|e| !bands.iter().any(|(b, _)| b == e))
        {
            out.undecided.push(Undecided::SsiRefused {
                a: ia,
                b: ib,
                cause: SsiError::Procedural { operand },
            });
            return Ok(());
        }
        // A face whose box is longer than a period is asked over one period of it, and each band's
        // part past that lies in it a period over (`band` module doc, "Windows longer than a
        // period", row PF7435): taken out there too, and asked with the band.
        // perf: such a pair's asks run to their end where the first refused before.
        let periods = [&nets[0], &nets[1]].map(|n| {
            let d = n.domain();
            [d.u.period(), d.v.period()]
        });
        let laps: Vec<[Vec<Extent2d>; 2]> = bands
            .iter()
            .map(|(_, [band_a, band_b])| {
                [
                    band_a.laps(ea, ia_box, periods[0]),
                    band_b.laps(eb, ib_box, periods[1]),
                ]
            })
            .collect();
        let rest = band::beyond_all(
            bands
                .iter()
                .zip(&laps)
                .map(|((_, [s, _]), [lap, _])| (s, lap.as_slice())),
            ia_box,
        );
        // How wide a box of the first face is at least along each axis to reach the allowance
        // across (0 where its speeds are not had: no box is narrower).
        // perf: PF8080: a sweep over a band's boxes, and fewer asks where one is joined.
        let least = face_speeds[0]
            .as_ref()
            .and_then(band::speeds_of)
            .map_or([0.0; 2], |m| {
                m.map(|m| if m > 0.0 { allowed / m } else { 0.0 })
            });
        // The box pairs asked: the first face's rest against the second's box, then each
        // band's pieces against the second face's box less that band (`asks`).
        let mut asked = asks::Asks::new(
            core::iter::once((rest, vec![ib_box])).chain(bands.iter().zip(&laps).map(
                |((_, [band_a, band_b]), [lap_a, lap_b])| {
                    let mut within = band::with_slivers_joined(band_a.within(ia_box), least);
                    within.extend_from_slice(lap_a);
                    let other = core::iter::once((band_b, lap_b.as_slice()));
                    (within, band::beyond_all(other, ib_box))
                },
            )),
        );
        // A blend face is asked as its net, whose points it is (module doc, "Blend faces"),
        // except beside a slow parting whose bands are not proved: decided from the pair's
        // shared edges and their bands before anything is asked (PF1501, PF1579).
        // perf: a pair whose unbanded slow edges are all creased at an end was refused at once;
        // now its nets are asked (row PF6383)
        let banded = |e: EdgeId| bands.iter().any(|(b, _)| *b == e);
        let unbanded = shares_unbanded_joint(body, &slow_edges, banded, [ia, ib], zone);
        let (sa, sb) = match Asked::of_pair(unbanded) {
            Asked::BlendAsNet => (&*nets[0], &*nets[1]),
            Asked::AsIs => (a.surface(), b.surface()),
        };
        // The same two surfaces where both are the body's own or kept nets (`asked`, row
        // PF3955), so that the intersector keeps their cells for the faces' other pairs (row
        // PF3428).
        let own = |n: &Cow<'n, Surface>| match n {
            Cow::Borrowed(s) => Some(*s),
            Cow::Owned(_) => None,
        };
        let kept_as = match Asked::of_pair(unbanded) {
            Asked::BlendAsNet => own(&nets[0]).zip(own(&nets[1])),
            Asked::AsIs => Some((a.surface(), b.surface())),
        };
        // The corner holes (module doc, "Corners decided first"): at a vertex the faces
        // share (with no edge, or where a shared edge's tube drops an end run), a ball the
        // geometry proves holds no common point past its inner disc takes a uv box of each
        // face about the vertex out of every ask. Each face is read as its
        // net where that net is exactly its points (a blend's, row `PF1653`), else as itself.
        // Where a shared edge's tube drops an end run at the vertex, the ball reaches at least
        // past the run (`band` module doc, "Tubes").
        let charted = [(a, &nets[0], pad_a), (b, &nets[1], pad_b)]
            .map(|(f, net, pad)| if pad == 0.0 { &**net } else { f.surface() });
        // A procedural surface asked as itself is refused at the first ask, before any work
        // (module doc, "Blend faces"): no hole would save an ask, so no ball is proved.
        let refused_at_once = [sa, sb].iter().any(|s| matches!(s, Surface::Procedural(_)));
        let runs: Vec<f64> = corners_of()
            .iter()
            .map(|k| dropped_at(body, &bands, k.vertex))
            .collect();
        let mut tip = None;
        // The balls proved, each by its centre and radius: an ask with a box inside one is
        // not asked (module doc, "Corners decided first").
        let mut balls: Vec<(Point3, f64)> = Vec::new();
        // What the corners take out of the asks, taken out once every corner is read: the holes
        // of two corners on one side of a face are brought to one width first where they differ
        // by a rounding (`corner::levelled`).
        let mut cuts: Vec<CornerCut> = Vec::new();
        for (k, &least) in corners_of().iter().zip(&runs).filter(|_| !refused_at_once) {
            // With a shared edge, only a vertex a tube drops an end run at is left to the asks
            // near the joint; elsewhere the bands decide it and the ball would save no ask.
            // perf: a ball proved at every shared-edge vertex cost the blend room checks of
            // rig 021 +8% (65.2e9 -> 70.6e9 instructions) with no verdict moved. At the
            // dropped runs' vertices only (row PF1653, SD row asked): rig 021 +3.9% (67.7e9),
            // every-block cylinder crease r1 +1.7%, 1207 r0-5 round and check 60.2e9 ->
            // 67.6e9 (its two refused pairs now asked and decided).
            // So too where a shared edge's side band is cut short of either face's box at
            // the vertex (row PF2392; module doc, "Corners decided first"): the strip past the
            // cut is asked with the rest of the box up to the vertex, where the faces touch
            // along the joint's line run on past the edge.
            // perf: a ball proved at such vertices only, found by one `corner::foot` a face
            // and its bands read at a shared-edge vertex with no dropped run; a private loft
            // body's full check 4,391,286 units with one pair left Exhausted -> 1,434,504, all
            // decided (row PF2392, docs/research/88 "sc-hangs-4 slice 2").
            let short = || {
                [(a, ia_box), (b, ib_box)]
                    .iter()
                    .enumerate()
                    .any(|(j, &(f, bx))| {
                        // Every foot: a face whose seam runs into the vertex has one at each
                        // end of its box across it (row PF2850).
                        corner::feet(f, k.vertex).into_iter().any(|at| {
                            bands.iter().any(|(e, strips)| {
                                body.edge(*e).is_some_and(|e| e.ends().contains(&k.vertex))
                                    && strips.get(j).is_some_and(|s| s.cut_short_at(at, bx))
                            })
                        })
                    })
            };
            // And where both faces are collapsed to the vertex (row `PF2850`, the pf87 dome's
            // halves at their pole): the bands along the shared edges run to within a hair of
            // the pole, and the asks between them meet there, where both faces lie within the
            // allowance of each other all round.
            // perf: one walk of each face's loop per shared-edge vertex, and a ball where both
            // faces are collapsed there.
            let poles = || corner::collapsed_at(a, k.vertex) && corner::collapsed_at(b, k.vertex);
            // And at an end of a crease the bands do not decide (module doc, "Corners decided
            // first", a crease's unbanded end; rows PF3031, PF3032): the pair is asked whole
            // there, and where the crease closes to one tangent plane at its end the faces lie
            // within the allowance of each other beside the vertex. Only a crease: at a smooth
            // joint's end the holes leave a sliver along the joint the asks do not resolve.
            let unbanded_crease = || {
                creases.iter().any(|&e| {
                    !bands.iter().any(|(b, _)| *b == e)
                        && body.edge(e).is_some_and(|e| e.ends().contains(&k.vertex))
                })
            };
            if !shared.is_empty() && least == 0.0 && !short() && !poles() && !unbanded_crease() {
                continue;
            }
            // Where both faces are collapsed to the vertex, a side band's dropped run there
            // too (row `PF2850`, [`pole_runs`]).
            let towards = [(a, ia_box, 0), (b, ib_box, 1)].map(|(f, bx, j)| {
                let mut runs = toward_run(body, &bands, k.vertex, j);
                if poles() {
                    runs.extend(pole_runs(body, &bands, f, bx, k.vertex, j));
                }
                runs
            });
            // Two pole charts cusped at the vertex (row `PF5556`, [`cusp`] module doc): each
            // core decided alone is taken out of its face's asks, and the products proved to
            // meet only along the joint (the cores', the transition's out past the tubes'
            // dropped runs there) out of those products only.
            // The budget's exhaustion or the check's stop there ends the pair as anywhere else.
            if poles() {
                match cusp::taken(
                    [(a, ea, &towards[0]), (b, eb, &towards[1])],
                    k,
                    &shared,
                    accs_mm,
                    allowed,
                    budget,
                    stop,
                ) {
                    Ok(Some(taken)) => cuts.push(CornerCut::Cusp(taken)),
                    Ok(None) | Err(cusp::Open::Unread | cusp::Open::Cells) => {}
                    Err(cusp::Open::Exhausted) => return halt(Halt::Exhausted, open, out),
                    Err(cusp::Open::Cancelled) => return halt(Halt::Cancelled, open, out),
                }
            }
            // Two faces collapsed to the vertex on opposite sides of it (row `PF7206`,
            // [`opposite`] module doc): the product of their regions there, proved to meet
            // only at the vertex, is taken out. A shared edge into the vertex leaves it on one
            // side of any plane, so there is nothing to try with one.
            let joined = |e: &EdgeId| body.edge(*e).is_some_and(|e| e.ends().contains(&k.vertex));
            if poles() && !shared.iter().any(joined) {
                let faces = [(a, ea), (b, eb)];
                match opposite::taken(faces, k.vertex, k.at, accs_mm, allowed, budget, stop) {
                    Ok(Some(regions)) => cuts.push(CornerCut::Product(regions)),
                    Ok(None) | Err(cusp::Open::Unread | cusp::Open::Cells) => {}
                    Err(cusp::Open::Exhausted) => return halt(Halt::Exhausted, open, out),
                    Err(cusp::Open::Cancelled) => return halt(Halt::Cancelled, open, out),
                }
            }
            // The ball's reach is chosen once, from the geometry, before anything is asked:
            // at least the dropped runs' reach, and far enough that the certified image of
            // each face's uv hull of the foot and its dropped runs lies in it, so the hole
            // can take the whole run (row `PF2307`, `corner::reach_toward`). One ball, no
            // second try at another radius.
            // perf: one hull image enclosure per face here, and the ball's charts and holes of
            // the wider reach; touching_flat round and check fell (r14 124.8e9 -> 53.8e9
            // instructions, r16 214.5e9 -> 39.5e9), r3 unchanged (row PF2307).
            let reach = [(a, ea, 0), (b, eb, 1)]
                .iter()
                .filter_map(|&(f, uv, j)| {
                    let at = body.vertex(k.vertex)?.point();
                    corner::reach_toward(f, charted.get(j)?, uv, k.vertex, at, towards.get(j)?)
                })
                .fold(least, f64::max);
            let Local::Ball { at, r, .. } = corner::local(
                &mut corner_reads,
                body,
                [a, b],
                charted,
                [&ba, &bb],
                k.vertex,
                k.gap,
                allowed,
                0.0,
                reach,
                &banded_trims,
                budget,
                stop,
            ) else {
                // A tube ending at a net's pole can leave a run the corner
                // cannot read as a graph. Decide the remaining boxes directly
                // on the two trimmed faces where possible (parted::Joint).
                if least > 0.0
                    && pads == [0.0; 2]
                    && let [id] = shared.as_slice()
                    && let Some(edge) = body.edge(*id)
                    && edge.ends().contains(&k.vertex)
                    && [a, b].iter().any(|&f| {
                        matches!(f.surface(), Surface::Nurbs(_))
                            && corner::collapsed_at(f, k.vertex)
                    })
                {
                    tip = parted::Joint::new(edge, k.vertex);
                }
                continue;
            };
            balls.push((at, r));
            // Each face's hole on its own: a common point with either face's parameters in
            // its hole lies in the ball, so one face's hole is taken out where the other's is
            // not found (row `PF2715`: a short edge of the other face's at the vertex lies in
            // the ball whole, and its passage is not read).
            let found = [
                corner::hole(
                    &mut corner_reads,
                    a,
                    charted[0],
                    ea,
                    k.vertex,
                    at,
                    r,
                    &towards[0],
                    kept_speeds,
                ),
                corner::hole(
                    &mut corner_reads,
                    b,
                    charted[1],
                    eb,
                    k.vertex,
                    at,
                    r,
                    &towards[1],
                    kept_speeds,
                ),
            ];
            if found.iter().all(Option::is_none) {
                continue;
            }
            // perf: where one hole is found and the other not, the found one is grown and cut
            // out where before the asks were left whole: `corner::spent`'s cells for that face,
            // and its asks cut in up to four.
            // Each hole grown, as one box, over the cells beside it whose image lies in the
            // ball (row `PF2331`, `corner::spent`, `corner::grown`), and, where a tube dropped
            // a run at the vertex, the run's own hull beside it (`corner::run_hole`, row
            // PF2458): the square about the foot stops where its far corner across the run
            // leaves the ball, short of the kept tube. A face with the square alone is cut by
            // it as before ([`corner::less`]); a face with none is not cut.
            let [ha, hb] = found;
            let holes = [(a, 0, ea, ha), (b, 1, eb, hb)].map(|(f, j, uv, h)| {
                let Some(h) = h else {
                    return Vec::new();
                };
                let h = charted.get(j).map_or(h, |s| {
                    let sx = corner::seam_box(f, s, k.vertex, uv);
                    corner::grown(h, &corner::spent(f, s, sx, k.vertex, at, r, h), sx)
                });
                let run = towards
                    .get(j)
                    .and_then(|t| corner::run_hole(f, charted.get(j)?, uv, k.vertex, at, r, t));
                let mut hs = vec![h];
                // perf: a seam's copies of the hole, only where a face's seam runs into the
                // vertex (row PF2850).
                if let Some(s) = charted.get(j) {
                    hs.extend(corner::seam_copies(f, s, k.vertex, h));
                    // Only where both faces are collapsed to the vertex (row `PF2850`): beside
                    // a face that is not (11429 call 6's revolved face on its axis against a
                    // plane), the strip changed the asks and two pairs were refused.
                    if poles() {
                        hs.extend(corner::pole_holes(f, s, uv, k.vertex, at, r, kept_speeds));
                    }
                }
                hs.extend(run);
                // Each hole a period over too, where the face is asked over one period of a longer
                // box (row PF7435), as its bands are.
                if let (Some(&asked), Some(&turns)) = ([ia_box, ib_box].get(j), periods.get(j)) {
                    hs.extend(band::laps(&hs, uv, asked, turns));
                }
                hs
            });
            cuts.push(CornerCut::Holes(holes));
        }
        for (j, &bx) in [ia_box, ib_box].iter().enumerate() {
            corner::levelled(
                bx,
                cuts.iter_mut()
                    .filter_map(|c| match c {
                        CornerCut::Holes(holes) => holes.get_mut(j),
                        CornerCut::Cusp(_) | CornerCut::Product(_) => None,
                    })
                    .flatten(),
            );
        }
        for cut in &cuts {
            cut.out_of(&mut asked);
        }
        // Past a slow joint's end (module doc, "Past a joint's end", row PF3438): each face's
        // side band's strip past its stretch toward each end of the edge, where proved outside
        // that face, is taken out of every ask. Decided from the bands and the faces' trims
        // before anything is asked.
        // perf: up to (PAST_HALVINGS + 1) widths of up to 2 * PAST_HALVINGS + 2 cell side
        // tests each along each side band's strip past its stretch, on slow joints only, and
        // the asks cut by the nested boxes taken.
        let outside = [(a, ia_box, 0), (b, ib_box, 1)]
            .map(|(f, bx, k)| past_joint_ends(body, &bands, &slow_edges, f, bx, k));
        if outside.iter().any(|o| !o.is_empty()) {
            let [out_a, out_b] = &outside;
            // Each band's boxes cut the rest across the band's side (`corner::less_along`).
            let less = |bx: Extent2d, out: &[(usize, Vec<Extent2d>)]| {
                out.iter().fold(vec![bx], |parts, (axis, boxes)| {
                    parts
                        .into_iter()
                        .flat_map(|p| corner::less_along(p, boxes, *axis))
                        .collect()
                })
            };
            let (cut_a, cut_b) = (|x| less(x, out_a), |y| less(y, out_b));
            asked.cut([&cut_a, &cut_b]);
        }
        // A face vanishing at a vertex the pair shares, beside one of its supports (module
        // doc of `corner`, "A face vanishing at the vertex", row PF5286): its run from the
        // vertex proved within the allowance of its supports on its own net
        // (`corner::vanishing_run`) is the faces' touch there, recorded, and taken out of
        // every ask on that face, so the intersector does not meet the faces lying one within
        // the allowance there.
        // perf: a few control-point hulls of the net per piece of the run, only for a pair
        // with a face vanishing at a shared vertex.
        if !refused_at_once {
            for (k, (f, g, s)) in [(a, b, sa), (b, a, sb)].into_iter().enumerate() {
                for (vertex, hole) in corner::vanishing_run(body, f, g, s, allowed, budget, stop) {
                    let touch = VanishingTouch {
                        a: ia,
                        b: ib,
                        vertex,
                    };
                    // recorded only where the run takes something out of an ask
                    if !asked.any_on(k, |cut| corner::less(cut, hole) != [cut]) {
                        continue;
                    }
                    if !out.touches.contains(&touch) {
                        out.touches.push(touch);
                    }
                    let whole = |bx: Extent2d| vec![bx];
                    let less = |bx: Extent2d| corner::less(bx, hole);
                    let cut: [&dyn Fn(Extent2d) -> Vec<Extent2d>; 2] = if k == 0 {
                        [&less, &whole]
                    } else {
                        [&whole, &less]
                    };
                    asked.cut(cut);
                }
            }
        }
        // An ask whose two boxes lie apart by more than the coincidence is not asked (module
        // doc, "Asks apart"): decided from the boxes before the intersector is called, and
        // never for a procedural surface asked as itself, which is refused at its first ask,
        // before any work: only that pair is formed.
        let reach = allowed.max(coincident(res, asked_accs[0], asked_accs[1]).mm());
        // The asks are every piece of one face's box against every piece of the other's, so a
        // piece comes up in as many asks as the other face has pieces: each piece's image and
        // whether it is spent (below) are worked out once and kept for the rest, the same
        // answers (row PF4980: the parted pin's ball and ring were asked over 59272 such
        // pairs of pieces, each enclosing both pieces' images again). Only the pairs whose
        // images are not apart are formed, by a sweep (`asks`), in the list's order: the 73
        // to 99% of the list `boxes_apart` dropped are never made.
        let mut images: [BTreeMap<BoxKey, Option<Extent3d>>; 2] = Default::default();
        let surfaces = [sa, sb];
        let formed: Vec<(Extent2d, Extent2d)> = if refused_at_once {
            asked.first().into_iter().collect()
        } else {
            asked.pairs(reach, |k, bx| {
                let (Some(m), Some(s)) = (images.get_mut(k), surfaces.get(k)) else {
                    return None;
                };
                *m.entry(box_key(bx)).or_insert_with(|| s.box_over(bx))
            })
        };
        let mut all = Vec::with_capacity(formed.len());
        let mut spent_kept: [BTreeMap<BoxKey, bool>; 2] = Default::default();
        let mut ranges = BTreeMap::new();
        let mut sides = [a.cell_sides(), b.cell_sides()];
        // Chosen from the topology and the two normals before anything is asked. A common point
        // of the faces within `allowed - gap` of a shared vertex is within the allowance of an
        // edge's end there, on one face or the other, so no crossing.
        let runs_on = !check_contact && !refused_at_once && pads == [0.0; 2] && {
            let span = span_of_box(box_a).min(span_of_box(box_b));
            at_corners
                .iter()
                .any(|&v| corner::runs_on([a, b], charted, v, span, allowed))
        };
        let held: Vec<(Point3, f64)> = if runs_on {
            (corners_of().iter())
                .filter(|k| k.gap < allowed)
                .map(|k| (k.at, allowed - k.gap))
                .collect()
        } else {
            Vec::new()
        };
        // Whether records loosen the pair's allowance past what its surfaces' own places need, and
        // what the surfaces are asked at without them (module doc, "Loose records").
        let tight = coincidence_reach_3d(res, Accuracy::ZERO, Accuracy::ZERO, size).mm();
        let bare = grown([Accuracy::ZERO; 2], pads);
        let loose = allowed > LOOSE * tight && bare.is_ok();
        let own = (
            bare.unwrap_or([Accuracy::ZERO; 2]),
            Length::from_mm(within.mm().min(res.zone().mm())),
        );
        let mut pieces = hulls::Pieces::default();
        for (ea, eb) in formed {
            // A box whose image lies in a proved ball (module doc, "Corners decided first"),
            // or that holds no point of its face (module doc, "Outside the face"), leaves no
            // common point to find.
            // perf: an image enclosure per piece and ball, and a cell's side per piece (row
            // PF2378, docs/research/88 "split-gaps-1 slice 2").
            let mut spent = |k: usize, bx: Extent2d| {
                let (Some(kept), Some(side), Some(&s)) =
                    (spent_kept.get_mut(k), sides.get_mut(k), charted.get(k))
                else {
                    return false;
                };
                *kept.entry(box_key(bx)).or_insert_with(|| {
                    balls.iter().any(|&(at, r)| corner::within(s, bx, at, r))
                        || side.side_of(bx) == Some(UvSide::Outside)
                })
            };
            if !refused_at_once && (spent(0, ea) || spent(1, eb)) {
                continue;
            }
            // Two surfaces that run on into each other at the one vertex their faces share
            // (module doc, "Surfaces that run on past a shared vertex", row PF8567).
            // perf: PF8567: up to `parted::PAIRS` pairs of cells an ask, only on such a pair; an
            // ask they do not part is asked as before.
            if runs_on {
                match parted::parted([a, b], [ea, eb], &held, reach, parted::PAIRS, budget, stop) {
                    Ok(true) => continue,
                    Ok(false) => {}
                    Err(h) => return halt(h, open, out),
                }
            }
            if !bands.is_empty() {
                match apart_along_axis([sa, sb], [ea, eb], reach, &mut ranges, budget, stop) {
                    Ok(true) => continue,
                    Ok(false) => {}
                    Err(h) => return halt(h, open, out),
                }
                // perf: the net's clipped hulls once more for each ask left between a net and
                // a cone (row PF1992)
                match apart_across_meridian([sa, sb], [ea, eb], reach, budget, stop) {
                    Ok(true) => continue,
                    Ok(false) => {}
                    Err(h) => return halt(h, open, out),
                }
            }
            // Two pieces of nets with a plane between them (module doc, "Asks apart").
            // perf: PF7284: each piece's patches once a pair of faces, and up to 64 pairs of them an ask;
            // it takes the place of the intersector's ask where it proves the pair.
            if !refused_at_once {
                match pieces.apart([sa, sb], [ea, eb], reach, budget, stop) {
                    Ok(true) => continue,
                    Ok(false) => {}
                    Err(h) => return halt(h, open, out),
                }
            }
            // The crease proof where it was not tried before the strips (above).
            if !creased {
                creased = true;
                if crease_clean(
                    [a, b],
                    &shared,
                    zone,
                    spans,
                    band::crease::Cells::Most,
                    budget,
                    &mut out.asked,
                ) {
                    return Ok(());
                }
            }
            // perf: charge the cell proof to the pair's existing share for
            // boundary proofs. Anything left open takes the usual ask.
            // perf: PF10001: a pair it does not settle pays for up to `Joint`'s cap of cell pairs
            // and is asked as before. PF10203: of 6,396 pairs of rounded segments whose cells run past
            // the 1,024th pair (radius 0.3 to 0.6), 19 are left so, none of them a torus's; the rest are settled
            // in about a third of the units and half of the time they took with the cells alone.
            if let Some(joint) = &mut tip
                && on_share(budget, &mut out.asked, |own| {
                    joint.clear([a, b], [ea, eb], &mut sides, allowed, own, stop)
                })
                .is_some()
            {
                continue;
            }
            // What two nets that a plane may part keep of the grant for that proof, asked last
            // ([`HALVES_SHARE`]).
            if !aside {
                aside = true;
                match keep_for_last([a, b], &shared, budget, stop, &mut out.asked) {
                    Ok(()) => {}
                    Err(HalvesEnd::Exhausted) => return halt(Halt::Exhausted, open, out),
                    Err(HalvesEnd::Cancelled) => return halt(Halt::Cancelled, open, out),
                }
            }
            let asked = match kept_as {
                Some((ka, kb)) => general::intersect_kept(
                    ka, &ea, kb, &eb, asked_accs, res, within, cells, budget, stop,
                ),
                None => general::intersect_marched(
                    sa,
                    &ea,
                    sb,
                    &eb,
                    asked_accs,
                    res,
                    within,
                    cells.march(),
                    budget,
                    stop,
                ),
            };
            // A shared piece named by an ask too narrow to tell a crossing from one surface at
            // the allowance (module doc, "Narrow asks across a crossing").
            // perf: a second ask, at a finer tolerance, only where the first names a shared piece
            // of two analytic surfaces proved apart in direction; what it does not settle leaves
            // the pair open.
            // perf: likewise a proved ask without the records, only where they loosen the pair, a net
            // is asked and the first names a shared piece (module doc, "Loose records").
            let finer = match &asked {
                Ok(t) if !t.coincident.is_empty() => {
                    crossing_tolerance([sa, sb], [ea, eb], allowed, reach)
                }
                _ => None,
            };
            let asked = match (asked, finer) {
                (Ok(first), Some(t)) => {
                    let (answer, open) = refined(
                        first,
                        general::intersect_marched(
                            sa,
                            &ea,
                            sb,
                            &eb,
                            [Accuracy::default(); 2],
                            t,
                            Length::from_mm(within.mm().min(t.zone().mm())),
                            cells.march(),
                            budget,
                            stop,
                        ),
                    );
                    unsettled |= open;
                    answer
                }
                (Ok(first), None) if loose && names_a_net_shared(&first, [sa, sb]) => {
                    let (accs, within) = own;
                    match general::intersect_marched(
                        sa,
                        &ea,
                        sb,
                        &eb,
                        accs,
                        res,
                        within,
                        March::PROVED,
                        budget,
                        stop,
                    ) {
                        Ok(t) if t.coincident.is_empty() => Ok(t),
                        Err(SsiError::Stopped) => Err(SsiError::Stopped),
                        _ => Ok(first),
                    }
                }
                (asked, _) => asked,
            };
            match asked {
                // A net within a bound of its face widens each branch's distance from the
                // faces' intersection by both bounds (module doc, "Procedural faces as their nets").
                Ok(t) => {
                    // The tangent curves are read as they stand; that the faces may meet beside
                    // them is listed, not passed over (row PF7402).
                    out.owed.extend(beside_owed(&t, [ia, ib]));
                    // perf: two box enclosures per ask that finds a shared piece.
                    let images = if t.coincident.is_empty() {
                        [None, None]
                    } else {
                        [sa.box_over(ea), sb.box_over(eb)]
                    };
                    scopes.push((images, pad_a + pad_b));
                    all.push(widened(t, pad_a + pad_b));
                }
                Err(SsiError::Stopped) => return Err(CheckError::Cancelled),
                Err(SsiError::Budget(_)) => {
                    out.undecided.push(open(Why::Exhausted));
                    return Ok(());
                }
                Err(cause) => {
                    out.undecided.push(Undecided::SsiRefused {
                        a: ia,
                        b: ib,
                        cause,
                    });
                    return Ok(());
                }
            }
        }
        (all, runs, banded_trims)
    };
    // A crossing branch's 3D curve, as the curve kind the scores read, with its distance from
    // the intersection. A contact's bound is of the surfaces alone, and cannot widen a score.
    // Nor can a crossing's whose place is not claimed: it leaves the pair unsettled (module doc,
    // "A crossing with no place").
    unsettled |= traced.iter().flat_map(|t| &t.branches).any(unplaced);
    let fitted: Vec<(Curve, &Branch, Length)> = traced
        .iter()
        .flat_map(|t| &t.branches)
        .filter_map(|b| scored(b).map(|d| (Curve::Nurbs(b.curve.clone()), b, d)))
        .collect();
    // Faces of shells that share neither and meet at a vertex, on no edge: their contacts too
    // (module doc, shells touching).
    let touch = (check_contact && !by_distance).then(|| {
        let mut t = Touch {
            curves: Vec::new(),
            points: Vec::new(),
        };
        if let Some(Intersection::Pieces { curves, points }) = &closed {
            for c in curves.iter().filter(|c| c.contact != Contact::Transversal) {
                t.curves.push((c.curve.clone(), c.near, c.span));
            }
            t.points.extend(points.iter().map(|p| (p.point, 0.0)));
        }
        if let Some(Intersection::Coincident(pieces)) = &closed {
            let [on, _] = charted_on;
            for o in pieces.iter().filter(|o| !o.has_width(on, allowed)) {
                t.points.extend(o.on_a.iter().map(|&q| (on.point(q), 0.0)));
            }
        }
        for tr in &traced {
            for br in &tr.branches {
                if let CurveBound::ToSurfaces(d) = br.certificate.curve
                    && !unplaced(br)
                    && scored(br).is_none()
                {
                    t.curves
                        .push((Curve::Nurbs(br.curve.clone()), d, br.curve.domain()));
                }
            }
            t.points.extend(tr.touches.iter().map(|p| (p.point, 0.0)));
            // A shared piece of no width is a touch (module doc, coincident surfaces).
            for r in &tr.coincident {
                if let SharedRegion::Polygon(o) = r
                    && !o.has_width(a.surface(), allowed)
                {
                    t.points
                        .extend(o.on_a.iter().map(|&q| (a.surface().point(q), 0.0)));
                }
            }
        }
        t
    });
    // A closed form's curve stands off only where it answers a near pair.
    let off = match &closed {
        Some(Intersection::Pieces { curves, .. }) => {
            curves.iter().map(|c| claim_of(c.near)).fold(0.0, f64::max)
        }
        _ => 0.0,
    };
    let claims = fitted.iter().map(|(_, _, c)| claim_of(*c));
    // Each NURBS face read as its plane, with that plane's normal, and each face read as a
    // cylinder, with that cylinder (module doc, "Flat faces as their planes", continuing
    // boundaries; "A net on its partner's cylinder").
    let flat = match &flat_one {
        Some((_, planes, off)) => {
            let mut out = [None, None];
            for ((slot, face), plane) in out.iter_mut().zip([a, b]).zip(planes) {
                match (face.surface(), plane) {
                    (Surface::Nurbs(_), Surface::Plane(p)) => {
                        *slot = Some((Lean::Plane(p.frame().z().as_vec(), *off), OnceCell::new()));
                    }
                    // A wall asked as its cylinder beside a ball ([`ball_on_wall`]).
                    (Surface::Nurbs(_), Surface::Cylinder(_)) if off.is_some() => {
                        *slot = Some((Lean::Ball, OnceCell::new()));
                    }
                    (_, Surface::Cylinder(c)) => {
                        *slot = Some((Lean::Cylinder(*c), OnceCell::new()));
                    }
                    (Surface::Nurbs(_), Surface::Sphere(_)) => {
                        *slot = Some((Lean::Ball, OnceCell::new()));
                    }
                    _ => {}
                }
            }
            out
        }
        None => [None, None],
    };
    let mut corners = corners_of().clone();
    if let Err(h) = crossing_runs(
        body,
        [a.surface(), b.surface()],
        &mut corners,
        body.resolution().zone().mm(),
        &mut || spend(budget, stop),
    ) {
        return halt(h, open, out);
    }
    let pair = Pair {
        body,
        faces: [a, b],
        bounds: [ba, bb],
        caps: [box_a, box_b].map(span_of_box),
        width: (NEAR * allowed * 0.25).max(f64::MIN_POSITIVE),
        allowed,
        settles: settles(allowed, claims.fold(off, f64::max)),
        offset: 0.0,
        kept: Vec::new(),
        corners,
        runs,
        trims,
        claim: fitted
            .iter()
            .map(|(_, _, c)| claim_of(*c))
            .fold(0.0, f64::max),
        locals: OnceCell::new(),
        flat,
    };
    let shared_bounds: Vec<&Bound<'_>> = pair.bounds[0]
        .iter()
        .filter(|x| shared.contains(&x.edge))
        .collect();
    let mut items: Vec<Item<'_>> = Vec::new();
    let mut coincident = false;
    match &closed {
        Some(Intersection::Pieces { curves, .. }) => {
            // Which sides of a ball and its wall hold no crossing (module doc, "A ball and its
            // wall a rounding off"), asked at the first circle left beside a smooth joint.
            let mut sides: Option<Option<beside::Sides>> = None;
            // A shallow but genuine crossing may be tagged tangent by
            // the sweep intersector's angular policy. A further witness
            // may reject the pair, but never declare a pair clean.
            if [a, b]
                .iter()
                .all(|face| matches!(face.surface(), Surface::Nurbs(_)))
            {
                let mut shallow_open = false;
                for c in curves
                    .iter()
                    .filter(|c| c.contact == Contact::Tangent && matches!(c.curve, Curve::Line(_)))
                {
                    let mut pending = vec![c.span];
                    while let Some(span) = pending.pop() {
                        let mid = span.mid();
                        let p = c.curve.point(mid);
                        let radius = shallow::witness([a, b], p, allowed, budget, stop);
                        if stop.check().is_err() {
                            return Err(CheckError::Cancelled);
                        }
                        if budget.used() > budget.limit() {
                            return halt(Halt::Exhausted, open, out);
                        }
                        let Some(shallow::Witness { radius, resolved }) = radius else {
                            continue;
                        };
                        // A shared vertex owns the whole witness ball. If its
                        // record ends along the ruling, try the exposed halves
                        // independently. Convexity holds a straight half with
                        // both ends in the same record. Every new candidate
                        // must still pass the full interior root proof.
                        if let Some(k) = pair.corners.iter().find(|k| k.holds_point(p, radius)) {
                            if span.min() < mid && mid < span.max() {
                                for end in [span.max(), span.min()] {
                                    if !k.holds_point(c.curve.point(end), 0.)
                                        && let Some(part) =
                                            Extent1d::new(end.min(mid), end.max(mid))
                                    {
                                        pending.push(part);
                                    }
                                }
                            }
                            continue;
                        }
                        let mut lo = f64::INFINITY;
                        for k in [0, 1] {
                            match pair.signed(k, p, Some(UvSide::Inside), budget, stop) {
                                Ok((v, ..)) => {
                                    lo = lo.min((Ivl::from(v.lo) - Ivl::from(radius)).lo);
                                }
                                Err(h) => return halt(h, open, out),
                            }
                        }
                        if lo > allowed
                            && let Some(depth) = Bracket::new(lo, f64::INFINITY)
                        {
                            if resolved
                                && pair.corners.iter().all(|k| {
                                    k.holds().is_none_or(|r| {
                                        (p - k.at).length()
                                            > (r + radius) * (1. + 4. * f64::EPSILON)
                                    })
                                })
                            {
                                out.list.push(Finding::FacesCross {
                                    a: ia,
                                    b: ib,
                                    witness: p,
                                    depth,
                                    allowed: Length::from_mm(allowed),
                                });
                                return Ok(());
                            }
                            // A narrow root does not settle the other rulings
                            // or the branches still to be scored below.
                            if !shallow_open {
                                out.undecided.push(open(Why::Enclosure));
                                shallow_open = true;
                            }
                        }
                    }
                }
            }
            for c in curves.iter().filter(|c| c.contact == Contact::Transversal) {
                let claim = claim_of(c.near);
                let spans = unshared(
                    &c.curve,
                    c.span,
                    &shared_bounds,
                    2.0 * allowed + claim,
                    None,
                    None,
                    budget,
                    stop,
                );
                let spans = match spans {
                    Ok(s) => s,
                    Err(h) => return halt(h, open, out),
                };
                if spans.is_empty() {
                    continue;
                }
                if smooth_joint && matches!(c.curve, Curve::Circle(_)) {
                    let known = match sides.take() {
                        Some(known) => known,
                        None => match beside::sides([a, b], (allowed, zone, size), budget, stop) {
                            Ok(read) => read,
                            Err(h) => return halt(h, open, out),
                        },
                    };
                    let clear = known.as_ref().is_some_and(|k| k.clears(&c.curve));
                    sides = Some(known);
                    if clear {
                        continue;
                    }
                }
                for (s0, s1) in spans {
                    items.push(Item {
                        claim,
                        ..Item::on(&c.curve, s0, s1)
                    });
                }
            }
        }
        // Only a piece with width makes the faces one surface, as for the traced answer: a
        // closed form's piece of no width (two extrusions of one circle meeting end to end
        // along a ruling, PF2021) is a touch.
        Some(Intersection::Coincident(pieces)) => {
            coincident = pieces.iter().any(|o| o.has_width(charted_on[0], allowed));
        }
        _ => {}
    }
    for (curve, br, c) in &fitted {
        let claim = claim_of(*c);
        let tol = 2.0 * allowed + claim;
        // A branch follows a shared edge only on the edge's own sheet of each face (module
        // doc, "Followed edges"): the edge's pcurve on each face, and the branch's, at each
        // sample and its foot.
        // perf: two surface points per follow sample of a branch near a shared edge.
        let sheet = |bd: &Bound<'_>, t: f64, s: f64| {
            let edge_uv = [
                bd.uv,
                pair.bounds[1]
                    .iter()
                    .find(|x| x.edge == bd.edge)
                    .and_then(|x| x.uv),
            ];
            let q = bd.curve.point(t);
            // A closed branch's feet are unwrapped past its ends.
            let d = br.curve.domain();
            let s = if (d.min()..=d.max()).contains(&s) {
                s
            } else {
                d.min() + (s - d.min()).rem_euclid(d.max() - d.min())
            };
            [a.surface(), b.surface()]
                .into_iter()
                .zip(edge_uv)
                .zip(&br.pcurves)
                .all(|((surface, on_edge), on_branch)| {
                    on_edge.is_none_or(|e| {
                        let mid = between(surface, e.point(t), on_branch.point(s));
                        (surface.point(mid) - q).length() <= tol
                    })
                })
        };
        let spans = unshared(
            curve,
            br.curve.domain(),
            &shared_bounds,
            tol,
            Some(allowed - claim),
            Some(&sheet),
            budget,
            stop,
        );
        let residual = br.certificate.on_surface.map(|o| match o {
            OnSurface::Exact => 0.0,
            OnSurface::Within(r) => r.mm(),
        });
        for (s0, s1) in match spans {
            Ok(s) => s,
            Err(h) => return halt(h, open, out),
        } {
            items.push(Item {
                claim,
                branch: Some((&br.pcurves, residual)),
                away: br.certificate.away,
                ..Item::on(curve, s0, s1)
            });
        }
    }
    // Only a shared piece with width makes the faces one surface there; one of no width is
    // where the patches only touch within the coincidence (`Overlap::has_width`, as the
    // boolean reads it), and the faces' boundaries are not asked against each other for it.
    let wide = |r: &SharedRegion| match r {
        SharedRegion::Polygon(o) => o.has_width(a.surface(), allowed),
        SharedRegion::InBothFaces(_) => true,
    };
    // A closed form's shared piece (or the one surface a tied fold is proved on) is read over
    // the whole faces; a traced one only where its ask lies (module doc, "A shared piece found
    // by an ask").
    let mut whole = coincident;
    let mut near: Vec<Scope> = Vec::new();
    for (t, (images, pad)) in traced.iter().zip(&scopes) {
        if t.coincident.iter().any(wide) {
            match Scope::of(images, pad + 2.0 * allowed) {
                Some(x) => near.push(x),
                None => whole = true,
            }
        }
    }
    coincident |= traced.iter().any(|t| t.coincident.iter().any(wide));
    let before = items.len();
    if coincident {
        for (k, other) in [(0, 1), (1, 0)] {
            let mine = pair.bounds.get(k).map_or(&[][..], |v| &v[..]);
            for bd in mine.iter().filter(|x| !shared.contains(&x.edge)) {
                let all = (bd.over.min(), bd.over.max());
                let stretches = if whole {
                    vec![all]
                } else {
                    stretches_in(&near, bd.curve, all)
                };
                for (s0, s1) in stretches {
                    items.push(Item {
                        target: Target::Against(other),
                        uv: bd.uv,
                        ..Item::on(bd.curve, s0, s1)
                    });
                }
            }
        }
        if items.len() == before && !apart && !unsettled {
            // One surface, the same edges bounding both: the faces are one region or
            // its complement, and faces that leave a shared edge apart are not one.
            let laid = match pair.laid(budget, stop) {
                Ok(l) => l,
                Err(h) => return halt(h, open, out),
            };
            match laid {
                Some((witness, depth)) => out.list.push(Finding::FacesCross {
                    a: ia,
                    b: ib,
                    witness,
                    depth,
                    allowed: Length::from_mm(allowed),
                }),
                None => out.undecided.push(open(Why::Enclosure)),
            }
            return Ok(());
        }
    }
    let branches = if unsettled { Some(before) } else { None };
    let crossed = pair.crossing(&items, branches, budget, stop)?;
    // A cap found to cross the wall its own wall touches: scored again without the stretch in
    // the lens the two walls touch over (module `necked`, row PF6397). An ask, settled or not,
    // is not read so.
    // perf: only for a pair found to cross.
    let crossed = if matches!(crossed, Outcome::Over { .. }) && traced.is_empty() && !unsettled {
        let less = necked::less_the_lens(
            body,
            [a, b],
            &items,
            corners_of(),
            (allowed, res),
            budget,
            stop,
        );
        match less {
            Err(h) => return halt(h, open, out),
            Ok(None) => crossed,
            Ok(Some(left)) => {
                items = left;
                pair.crossing(&items, None, budget, stop)?
            }
        }
    } else {
        crossed
    };
    match crossed {
        Outcome::Clean => {}
        Outcome::Over { witness, depth } => {
            out.list.push(Finding::FacesCross {
                a: ia,
                b: ib,
                witness,
                depth,
                allowed: Length::from_mm(allowed),
            });
            return Ok(());
        }
        Outcome::Open { depth, why } => {
            out.undecided.push(Undecided::FacesCross {
                a: ia,
                b: ib,
                depth,
                allowed: Length::from_mm(allowed),
                why,
            });
            return Ok(());
        }
    }
    if by_distance {
        return near_touch(body, [a, b], (allowed, size), budget, stop, out);
    }
    let Some(touch) = touch else {
        return Ok(());
    };
    let touch_open = |why| Undecided::ShellsTouch {
        a: ia,
        b: ib,
        allowed: Length::from_mm(allowed),
        why,
    };
    // What the strips cut off before the pair was traced is asked by the rims (module doc); a
    // closed form was asked whole.
    let edges = pair.bounds.clone();
    let asked = if closed.is_some() {
        None
    } else {
        let (rims, at) = (edges.each_ref().map(|b| &***b), [allowed, size]);
        match rims::ask(body, [a, b], rims, corners_of(), at, budget, stop) {
            Ok(r) => Some(r),
            Err(h) => return halt(h, touch_open, out),
        }
    };
    match &asked {
        Some(rims::Rims::Touch(witness)) => {
            out.list.push(Finding::ShellsTouch {
                a: ia,
                b: ib,
                witness: *witness,
                allowed: Length::from_mm(allowed),
            });
            return Ok(());
        }
        // No crossing item holds a contact but a shared vertex's (module `rims`, row PF7315).
        Some(rims::Rims::Clear) => items.clear(),
        Some(rims::Rims::Open(..)) | None => {}
    }
    let left_open = |asked: &Option<rims::Rims<'_>>, out: &mut Found| {
        if let Some(rims::Rims::Open(why, _)) = asked {
            out.undecided.push(touch_open(*why));
        }
        Ok(())
    };
    if items.is_empty() && touch.curves.is_empty() && touch.points.is_empty() {
        return left_open(&asked, out);
    }
    // The faces do not cross: whether their shells touch (module doc). Every item scored for
    // the crossing, and the contacts besides.
    let crossings = items.len();
    for c in &touch.curves {
        items.push(Item {
            claim: claim_of(c.1),
            ..Item::on(&c.0, c.2.min(), c.2.max())
        });
    }
    let pair = Pair {
        offset: 2.0 * allowed,
        kept: kept(corners_of(), allowed),
        ..pair
    };
    let mut touched = pair.touch(&items, &touch.points, budget, stop)?;
    // A closed form's crossing line may stay by both faces for some way past a shared vertex they
    // leave at a small angle: the rims say whether they leave (module doc, "Shells touching").
    // perf: PF6547: the rims' search on a pair whose closed form does not clear it of a touch.
    let asked = if asked.is_none() && !matches!(touched, Outcome::Clean) {
        let (rims, at) = (pair.bounds.each_ref().map(|b| &***b), [allowed, size]);
        match rims::ask(body, [a, b], rims, corners_of(), at, budget, stop) {
            Ok(r) => {
                if matches!(r, rims::Rims::Clear) {
                    items.drain(..crossings);
                    touched = pair.touch(&items, &touch.points, budget, stop)?;
                }
                Some(r)
            }
            Err(h) => return halt(h, touch_open, out),
        }
    } else {
        asked
    };
    let reach = Length::from_mm(allowed);
    match touched {
        Outcome::Clean => return left_open(&asked, out),
        Outcome::Over { witness, .. }
            if asked.as_ref().is_some_and(|r| {
                let (rims, at) = (pair.bounds.each_ref().map(|b| &***b), [allowed, pair.width]);
                r.vertex_owns(witness, rims, at, budget, stop)
            }) =>
        {
            return left_open(&asked, out);
        }
        Outcome::Over { witness, .. } => out.list.push(Finding::ShellsTouch {
            a: ia,
            b: ib,
            witness,
            allowed: reach,
        }),
        Outcome::Open { why, .. } => out.undecided.push(Undecided::ShellsTouch {
            a: ia,
            b: ib,
            allowed: reach,
            why,
        }),
    }
    Ok(())
}

/// How far `b`'s curve is from what is scored, where it is: a crossing from the true one, and a side
/// the surfaces cross along, or a crossing over a net's cut, from each surface, as both faces are
/// that near all along it (module doc, "A crossing with no place").
fn scored(b: &Branch) -> Option<Length> {
    match b.certificate.curve {
        CurveBound::ToIntersection(d) => Some(d),
        CurveBound::ToSurfaces(d) if b.certificate.stretch.is_some() && !unplaced(b) => Some(d),
        CurveBound::ToSurfaces(d) if b.withheld() == Some(Withheld::Cut) => Some(d),
        CurveBound::ToSurfaces(_) => None,
    }
}

/// Whether the stored surfaces cross along `b` at a place it does not claim (module doc, "A
/// crossing with no place").
fn unplaced(b: &Branch) -> bool {
    b.withheld() == Some(Withheld::Displaced)
}

/// The answer an ask is read by once its finer one is in, and whether it leaves the place
/// unsettled (module doc, "Narrow asks across a crossing"): the finer answer, which settles it
/// unless it too names a shared piece; where the finer ask refused, the first answer, unsettled. A
/// stop and a spent budget are the finer ask's own, and go the way of any ask's.
fn refined(first: Traced, finer: Result<Traced, SsiError>) -> (Result<Traced, SsiError>, bool) {
    match finer {
        Ok(t) => {
            let shared = !t.coincident.is_empty();
            (Ok(t), shared)
        }
        Err(e @ (SsiError::Stopped | SsiError::Budget(_))) => (Err(e), false),
        Err(_) => (Ok(first), true),
    }
}

/// The resolution an ask of two analytic surfaces that named a shared piece is asked again at
/// (module doc, "Narrow asks across a crossing"): one at which the strip about a curve they
/// cross in that lies within it of both is a quarter of the allowance across, or of the part of
/// the ask beside the other surface where that is narrower: a face a few microns wide whose edges
/// record a wide accuracy lies whole in the strip at any share of its allowance. `None` where no
/// angle is proved between the surfaces over the ask, where the parts beside each other's images
/// are wider both ways than the allowance's strip at that angle, and where the allowance's own
/// share would be under the rounding of the points. The angle and the width only choose which asks are worth
/// a finer one: they do not prove that the ask lies in the strip, nor that the surfaces cross in it.
// perf: on each ask that names a shared piece of analytic surfaces, the speeds over its boxes, at
// most `CELLS` box enclosures a face, and two normal cones.
fn crossing_tolerance(
    s: [&Surface; 2],
    e: [Extent2d; 2],
    allowed: f64,
    reach: f64,
) -> Option<Resolution> {
    if s.iter()
        .any(|x| matches!(x, Surface::Nurbs(_) | Surface::Procedural(_)))
    {
        return None;
    }
    let [ba, bb] = [s[0].box_over(e[0])?, s[1].box_over(e[1])?];
    let ea = part_beside(s[0], e[0], &bb, reach)?;
    let eb = part_beside(s[1], e[1], &ba, reach)?;
    let ((na, ha), (nb, hb)) = (s[0].normal_cone_over(ea)?, s[1].normal_cone_over(eb)?);
    let between = fmath::atan2(na.cross(nb).length(), na.dot(nb).abs());
    // The angle proved, less a rounding of its reading.
    let sine = fmath::sin(between - ha - hb) - 1e-12;
    if between <= ha + hb || sine <= 0.0 {
        return None;
    }
    let across = |s: &Surface, e: Extent2d| {
        let [du, dv] = speeds(s, e)?;
        Some((du * (e.x_max() - e.x_min())).min(dv * (e.y_max() - e.y_min())))
    };
    let width = across(s[0], ea)?.min(across(s[1], eb)?);
    let size = [ba, bb]
        .iter()
        .flat_map(|x| {
            [
                x.x_min(),
                x.y_min(),
                x.z_min(),
                x.x_max(),
                x.y_max(),
                x.z_max(),
            ]
        })
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let floor = rounding_of_copies(size).mm();
    if width * sine > 2.0 * allowed || allowed * sine / 8.0 <= floor {
        return None;
    }
    // a part narrower still is asked at the rounding: what that does not settle stays open
    Resolution::new(Length::from_mm(
        (allowed.min(width) * sine / 8.0).max(floor),
    ))
}

/// The part of `s` over `e` that may lie within `by` of the box `near`: the hull of the cells
/// whose images do, `e` halved [`CELLS`] times at most; `None` where none does.
fn part_beside(s: &Surface, e: Extent2d, near: &Extent3d, by: f64) -> Option<Extent2d> {
    let meets = |c: Extent2d| {
        s.box_over(c)
            .is_none_or(|x| !boxes_apart(Some(x), Some(*near), by))
    };
    let mut cells = VecDeque::from([e]);
    for _ in 0..CELLS {
        let c = cells.pop_front()?;
        let m = c.mid();
        let (lo, hi) = (c.min(), c.max());
        // the longer side in space
        let [du, dv] = speeds(s, c)?;
        let halves = if du * (hi.x - lo.x) >= dv * (hi.y - lo.y) {
            [
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y),
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y),
            ]
        } else {
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y),
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y),
            ]
        };
        cells.extend(halves.into_iter().flatten().filter(|&c| meets(c)));
    }
    cells.iter().copied().reduce(Extent2d::union)
}

/// The halvings [`part_beside`] makes: a bound on the work, not a tolerance (fewer leave a wider
/// part, whose normals are proved apart less often).
const CELLS: usize = 128;

/// Where a shared piece an ask found may lie (module doc, "A shared piece found by an ask"):
/// in the images of both its boxes, each widened. An image that is not enclosed bounds
/// nothing.
struct Scope(Vec<[Ivl; 3]>, f64);

impl Scope {
    /// Of the ask with these `images`, each widened by `by`; `None` where neither is enclosed.
    fn of(images: &[Option<Extent3d>; 2], by: f64) -> Option<Self> {
        let wide = |lo: f64, hi: f64| Ivl::new(lo - by, hi + by);
        let boxes: Vec<_> = images
            .iter()
            .flatten()
            .map(|x| {
                [
                    wide(x.x_min(), x.x_max()),
                    wide(x.y_min(), x.y_max()),
                    wide(x.z_min(), x.z_max()),
                ]
            })
            .collect();
        (!boxes.is_empty()).then_some(Self(boxes, by))
    }

    /// Whether `bx` meets both images.
    fn meets(&self, bx: &[Ivl; 3]) -> bool {
        self.0
            .iter()
            .all(|x| x.iter().zip(bx).all(|(x, b)| b.lo <= x.hi && b.hi >= x.lo))
    }

    /// Whether `bx` lies in both images, or is no larger than they were widened by.
    fn settles(&self, bx: &[Ivl; 3]) -> bool {
        bx.iter().all(|b| b.hi - b.lo <= self.1)
            || self
                .0
                .iter()
                .all(|x| x.iter().zip(bx).all(|(x, b)| b.lo >= x.lo && b.hi <= x.hi))
    }
}

/// The most times [`stretches_in`] halves one edge: a bound on the work, not a tolerance (an
/// edge past one small ask halves about twenty times to that ask's size, a stretch or two a
/// level). Past it what is left is kept, so scored as part of the whole edge was.
const SCOPE_HALVINGS: usize = 256;

/// The stretches of `curve` over `over` that may hold a point of a shared piece: those whose
/// enclosure meets both images of one of the asks `near` that found one. Every point left out
/// is proved outside each.
// perf: an enclosure per halving, at most two a halving, on each unshared edge of a pair an ask
// finds a shared piece of; the search scores the stretches kept in place of the whole edge.
fn stretches_in(near: &[Scope], curve: &Curve, over: (f64, f64)) -> Vec<(f64, f64)> {
    let mut kept = Vec::new();
    let mut left = VecDeque::from([over]);
    let mut halvings = 0;
    while let Some((lo, hi)) = left.pop_front() {
        let p = curve.enclose_over(lo, hi);
        let bx = [p.x, p.y, p.z];
        let mut met = near.iter().filter(|x| x.meets(&bx)).peekable();
        if met.peek().is_none() {
            continue;
        }
        let mid = 0.5 * (lo + hi);
        if met.any(|x| x.settles(&bx)) || halvings == SCOPE_HALVINGS || !(lo < mid && mid < hi) {
            kept.push((lo, hi));
            continue;
        }
        halvings += 1;
        left.extend([(lo, mid), (mid, hi)]);
    }
    kept.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut out: Vec<(f64, f64)> = Vec::new();
    for (lo, hi) in kept {
        match out.last_mut() {
            Some(last) if last.1 >= lo => last.1 = hi,
            _ => out.push((lo, hi)),
        }
    }
    out
}

/// Whether two faces of shells apart that share the vertices `corners`, and do not cross, touch
/// beside a rim ([`rims`], module doc, shells touching).
#[allow(clippy::too_many_arguments)]
fn rims_touch(
    body: &Brep,
    [a, b]: [Face<'_>; 2],
    bounds: [&[Bound<'_>]; 2],
    corners: &[Corner],
    [allowed, size]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let (ia, ib, reach) = (a.id(), b.id(), Length::from_mm(allowed));
    let open = |why| Undecided::ShellsTouch {
        a: ia,
        b: ib,
        allowed: reach,
        why,
    };
    match rims::ask(body, [a, b], bounds, corners, [allowed, size], budget, stop) {
        Ok(rims::Rims::Clear) => {}
        Ok(rims::Rims::Touch(witness)) => out.list.push(Finding::ShellsTouch {
            a: ia,
            b: ib,
            witness,
            allowed: reach,
        }),
        Ok(rims::Rims::Open(why, _)) => out.undecided.push(open(why)),
        Err(h) => return halt(h, open, out),
    }
    Ok(())
}

/// Whether two faces of shells apart that share no vertex, and do not cross, touch: whether
/// their least distance, as closed trimmed faces, is within `allowed` (module doc, shells
/// touching). The witness is the pair's point on the first face.
// perf: one certified distance search ([`faces_contact`]) on each such pair whose boxes meet,
// in place of the scores of the pair's intersection.
fn near_touch(
    body: &Brep,
    [a, b]: [Face<'_>; 2],
    (allowed, size): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    // The body's largest coordinate, whose rounding floors the bracket's width.
    let aim = Aim::near_at(allowed, size);
    let (ia, ib, reach) = (a.id(), b.id(), Length::from_mm(allowed));
    let open = |why| Undecided::ShellsTouch {
        a: ia,
        b: ib,
        allowed: reach,
        why,
    };
    let (near, why) = match faces_contact(body, &[ia], body, &[ib], aim, budget, stop) {
        Ok(near) => (near, Why::AtAllowance),
        Err(ContactError::Short { reached, why }) => match why {
            Short::Stopped => return Err(CheckError::Cancelled),
            Short::Exhausted(_) => (reached, Why::Exhausted),
            Short::Precision => (reached, Why::Precision),
            _ => (reached, Why::Enclosure),
        },
        Err(ContactError::Query(e)) => return halt(e.into(), open, out),
    };
    match (near.gap.exceeds(allowed), near.witness) {
        (Some(true), _) => {}
        (Some(false), Some(at)) => out.list.push(Finding::ShellsTouch {
            a: ia,
            b: ib,
            witness: at.a.point,
            allowed: reach,
        }),
        _ => out.undecided.push(open(why)),
    }
    Ok(())
}

/// The uv boxes enclosing face `k`'s tubes' dropped end runs at `vertex` (row `PF2307`): the
/// hole about the vertex grows to hold them ([`corner::hole`]). Empty where no tube of the
/// face drops a run there.
fn toward_run(
    body: &Brep,
    bands: &[(EdgeId, [band::Strip; 2])],
    vertex: VertexId,
    k: usize,
) -> Vec<Extent2d> {
    let mut out = Vec::new();
    for (e, strips) in bands {
        let (Some(edge), Some(band::Strip::Tube(_, _, runs))) = (body.edge(*e), strips.get(k))
        else {
            continue;
        };
        let ends = [edge.start().id(), edge.end().id()];
        for (end, run) in ends.iter().zip(runs) {
            if let (true, Some(run)) = (*end == vertex, run) {
                out.push(*run);
            }
        }
    }
    out
}

/// Where both faces are collapsed to `vertex` (row `PF2850`, the pf87 dome's halves at their
/// pole): the uv boxes of face `k`'s side bands' strips past their stretch toward the vertex,
/// on each band that dropped a failing end run there (`band` module doc, "Failing ends").
/// The run is left to the asks with the rest of the box, beside the joint, where the faces lie
/// within the allowance of each other and the intersector sweeps it; taken toward the ball as
/// a tube's run is ([`toward_run`]), the ball is sized to hold it and the hole grows over it.
/// `bx` is the face's box as asked. Sizing only: every box the hole takes is proved in the
/// ball by its own image.
fn pole_runs(
    body: &Brep,
    bands: &[(EdgeId, [band::Strip; 2])],
    f: Face<'_>,
    bx: Extent2d,
    vertex: VertexId,
    k: usize,
) -> Vec<Extent2d> {
    let Some(at) = corner::foot(f, vertex) else {
        return Vec::new();
    };
    bands
        .iter()
        .filter_map(|(e, strips)| {
            let edge = body.edge(*e)?;
            let strip = strips.get(k)?;
            let ends = [edge.start().id(), edge.end().id()];
            ends.iter()
                .zip(strip.dropped())
                .any(|(&v, d)| v == vertex && d > 0.0)
                .then(|| strip.run_toward(bx, at))
                .flatten()
        })
        .collect()
}

/// The uv boxes of face `k` (`f`, its box `bx` as asked) past the slow joints' side bands
/// that are proved outside the face (module doc, "Past a joint's end", row `PF3438`): for each
/// band in `bands` along an edge in `slow`, its strip past its stretch toward each end vertex
/// of the edge, as far as [`band::Strip::outside_past`] proves it outside: its nested boxes,
/// each once, with the coordinate the band runs along. One entry per band that has any.
fn past_joint_ends(
    body: &Brep,
    bands: &[(EdgeId, [band::Strip; 2])],
    slow: &[EdgeId],
    f: Face<'_>,
    bx: Extent2d,
    k: usize,
) -> Vec<(usize, Vec<Extent2d>)> {
    let mut sides = f.cell_sides();
    let mut out = Vec::new();
    for (e, strips) in bands.iter().filter(|(e, _)| slow.contains(e)) {
        let (Some(edge), Some(strip)) = (body.edge(*e), strips.get(k)) else {
            continue;
        };
        let Some(axis) = strip.along_side() else {
            continue;
        };
        let mut boxes: Vec<Extent2d> = Vec::new();
        for v in [edge.start().id(), edge.end().id()] {
            let Some(at) = corner::foot(f, v) else {
                continue;
            };
            // Both ends may name the one strip past the stretch: taken once.
            for o in strip.outside_past(bx, at, &mut sides) {
                if !boxes.contains(&o) {
                    boxes.push(o);
                }
            }
        }
        if !boxes.is_empty() {
            out.push((axis, boxes));
        }
    }
    out
}

/// How far the dropped end runs of the tubes in `bands` reach from `vertex` (`band::Strip::
/// dropped`), the largest over the bands' edges that end there; 0 where none does.
fn dropped_at(body: &Brep, bands: &[(EdgeId, [band::Strip; 2])], vertex: VertexId) -> f64 {
    bands
        .iter()
        .filter_map(|(e, strips)| Some((body.edge(*e)?, strips)))
        .flat_map(|(e, strips)| {
            let [start, end] = [e.start().id(), e.end().id()];
            strips.iter().flat_map(move |s| {
                let [d0, d1] = s.dropped();
                [(start, d0), (end, d1)]
            })
        })
        .filter(|&(v, _)| v == vertex)
        .map(|(_, d)| d)
        .fold(0.0, f64::max)
}

/// A cylinder and a net meeting along a rim may have overlapping boxes
/// even after their common band has been cut out. Try the cylinder's axis
/// as a separating direction. The net's hulls are clipped to this ask:
/// the whole patch may still reach the rim. Only the original domain is
/// covered by these hulls, not extensions or periodic copies.
/// Each clipped patch costs one unit and polls the stop before extraction.
fn apart_along_axis(
    [a, b]: [&Surface; 2],
    [ea, eb]: [Extent2d; 2],
    reach: f64,
    ranges: &mut BTreeMap<BoxKey, Option<Ivl>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (n, c, s, t) = match (a, b) {
        (Surface::Nurbs(n), Surface::Cylinder(c)) => (n, c, ea, eb),
        (Surface::Cylinder(c), Surface::Nurbs(n)) => (n, c, eb, ea),
        _ => return Ok(false),
    };
    let domain = n.domain();
    if !domain.contains_point(s.min(), 0.) || !domain.contains_point(s.max(), 0.) {
        return Ok(false);
    }
    // Either end of a periodic axis can read the other end. Unless both
    // are enclosed, leave a piece touching the seam to the intersector.
    if (n.period(ParamAxis::U).is_some()
        && ((s.x_min() == domain.x_min()) != (s.x_max() == domain.x_max())))
        || (n.period(ParamAxis::V).is_some()
            && ((s.y_min() == domain.y_min()) != (s.y_max() == domain.y_max())))
    {
        return Ok(false);
    }
    let f = c.frame();
    let d = f.z().as_vec();
    let dot = |v: Vec3| {
        Ivl::from(v.x) * Ivl::from(d.x)
            + Ivl::from(v.y) * Ivl::from(d.y)
            + Ivl::from(v.z) * Ivl::from(d.z)
    };
    // Keep the radial terms: the stored axes need not be exactly
    // perpendicular. Each quarter arc coordinate is a sum of two
    // terms bounded by one (scx_curve::Arcs), so 2r encloses each.
    let v = Ivl::new(t.y_min(), t.y_max()) * Ivl::from(c.sense().sign());
    let r = Ivl::new(-2., 2.) * Ivl::from(c.radius().mm());
    let zz = dot(d);
    let wall =
        dot(f.origin().to_vec()) + v * zz + r * dot(f.x().as_vec()) + r * dot(f.y().as_vec());
    let margin = (Ivl::from(reach) * zz.sqrt()).hi;
    if !margin.is_finite() || !wall.is_finite() {
        return Ok(false);
    }
    // perf: project each hull as it is read, keeping only the range for
    // this piece when it meets further pieces of the same wall.
    let key = box_key(s);
    let range = if let Some(&known) = ranges.get(&key) {
        known
    } else {
        let range = axial_range(n, s, d, budget, stop)?;
        ranges.insert(key, range);
        range
    };
    Ok(range.is_some_and(|p| p.is_finite() && (p - wall).lo.max((wall - p).lo) > margin))
}

/// A cone and a net that meet smoothly along a ruling lie either side of the plane through it
/// and the cone's axis: a chamfer's cone beside the piece its section carries on into (row
/// PF1992). With the band between them cut out their boxes still overlap where the ruling runs
/// across the axes, and the net touches the whole cone along the ruling's continuation, which
/// the intersector cannot settle. So each end of the cone's `u` range is tried as a separating
/// plane: over at most half a turn from it the cone lies on one side of the plane through the
/// axis there, and the net is apart where its hulls lie more than `reach` on the other.
/// A cone longer round than that (a hole's chamfer past more than half of its rim, row PF8080) is
/// cut in two at its middle, and the net is apart from it where it is apart from both halves, each
/// by a plane of its own. The hulls are read as [`apart_along_axis`] reads them.
///
/// The cone's `u` may be lifted by whole turns, and the farther it is the coarser it is stored: the
/// middle and the quarter the direction is read in each round by up to half an ulp of it, together
/// at most `EPSILON` of a turn for each turn of the lift. The margin grows with the lift, ten times
/// that, so a plane read that far off still has the cone on its side of the margin. At a lift where
/// a quarter turn is lost it is wider than the cone, and nothing beside the cone is said apart.
fn apart_across_meridian(
    [a, b]: [&Surface; 2],
    [ea, eb]: [Extent2d; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (n, c, s, t) = match (a, b) {
        (Surface::Nurbs(n), Surface::Cone(c)) => (n, c, ea, eb),
        (Surface::Cone(c), Surface::Nurbs(n)) => (n, c, eb, ea),
        _ => return Ok(false),
    };
    let domain = n.domain();
    if !domain.contains_point(s.min(), 0.)
        || !domain.contains_point(s.max(), 0.)
        || n.period(ParamAxis::U).is_some()
        || n.period(ParamAxis::V).is_some()
    {
        return Ok(false);
    }
    // the nappe the frame's circle is on: past the apex the cone is on the other side
    let radii = [t.y_min(), t.y_max()].map(|v| c.radius().mm() + c.slope() * v);
    if !radii.iter().all(|r| r.is_finite() && *r >= 0.) {
        return Ok(false);
    }
    let f = c.frame();
    let (o, x, y) = (f.origin().to_vec(), f.x().as_vec(), f.y().as_vec());
    // the unit radial direction at `u`, read on the wider end's circle, and the one a quarter
    // turn on
    let wide = if radii[0] >= radii[1] {
        t.y_min()
    } else {
        t.y_max()
    };
    let at = |u: f64| {
        let p = c.point(Point2::new(u, wide)) - f.origin();
        let (cs, sn) = (p.dot(x), p.dot(y));
        let l = fmath::hypot(cs, sn);
        (l > 0.).then(|| (x * (cs / l) + y * (sn / l), y * (cs / l) - x * (sn / l)))
    };
    // rounding: a direction and a frame each unit and square to a few ulps, times the
    // coordinates' size
    let size = o.length()
        + radii.iter().fold(0., |m: f64, r| m.max(*r))
        + t.y_min().abs().max(t.y_max().abs());
    let (u0, u1) = (t.x_min(), t.x_max());
    let lift = u0.abs().max(u1.abs()).max(1.);
    let margin = reach + 64. * f64::EPSILON * size * lift;
    if !margin.is_finite() {
        return Ok(false);
    }
    let turns = u1 - u0;
    if turns > 1. || turns.is_nan() {
        return Ok(false);
    }
    let mid = u0 + 0.5 * turns;
    let parts: &[(f64, f64)] = if turns > 0.5 {
        &[(u0, mid), (mid, u1)]
    } else {
        &[(u0, u1)]
    };
    'parts: for &(u0, u1) in parts {
        let (Some((r0, d0)), Some((r1, d1))) = (at(u0), at(u1)) else {
            return Ok(false);
        };
        // at most half a turn: the far end no further round than opposite the near one
        if r1.dot(d0) < 0. || r0.dot(d1) > 0. {
            return Ok(false);
        }
        for (d, away) in [(d0, -1.), (d1, 1.)] {
            let on = Ivl::from(o.x) * Ivl::from(d.x)
                + Ivl::from(o.y) * Ivl::from(d.y)
                + Ivl::from(o.z) * Ivl::from(d.z);
            if let Some(p) = axial_range(n, s, d, budget, stop)? {
                let q = p - on;
                // the cone's side of the first end's plane is `d0`'s, of the last end's `-d1`'s
                let gap = if away < 0. { -q.hi } else { q.lo };
                if q.is_finite() && gap > margin {
                    continue 'parts;
                }
            }
        }
        return Ok(false);
    }
    Ok(true)
}

/// Enclose every clipped patch, or decline the proof if any hull is missing.
fn axial_range(
    n: &NurbsSurface<3>,
    s: Extent2d,
    d: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ivl>, Halt> {
    let mut range: Option<Ivl> = None;
    for u in corner::spans_in(n, ParamAxis::U, s.x_min(), s.x_max()) {
        for v in corner::spans_in(n, ParamAxis::V, s.y_min(), s.y_max()) {
            spend(budget, stop)?;
            let Some(hull) = corner::hull_on(n, u, v) else {
                return Ok(None);
            };
            let next = hull.range_along(d);
            range = Some(range.map_or(next, |p| p.hull(next)));
        }
    }
    Ok(range)
}

/// Whether `a` and `b`, the certified boxes of two surfaces over uv boxes
/// ([`Surface::box_over`]), lie further apart than `reach` along some axis, the gap rounded
/// down: no point of one surface there is within `reach` of a point of the other, so the
/// pair holds no common point and no contact within the coincidence (module doc, "Asks
/// apart"). `false` where a box could not be enclosed.
fn boxes_apart(a: Option<Extent3d>, b: Option<Extent3d>, reach: f64) -> bool {
    let (Some(a), Some(b)) = (a, b) else {
        return false;
    };
    let (lo_a, hi_a, lo_b, hi_b) = (a.min(), a.max(), b.min(), b.max());
    [
        (lo_a.x, hi_a.x, lo_b.x, hi_b.x),
        (lo_a.y, hi_a.y, lo_b.y, hi_b.y),
        (lo_a.z, hi_a.z, lo_b.z, hi_b.z),
    ]
    .iter()
    .any(|&(a0, a1, b0, b1)| {
        let gap = (Ivl::from(b0) - Ivl::from(a1))
            .lo
            .max((Ivl::from(a0) - Ivl::from(b1)).lo);
        gap > reach
    })
}

/// A uv box as a key: its bounds' bits, so two boxes share a key only where they are the same.
type BoxKey = [u64; 4];

/// `bx`'s [`BoxKey`].
fn box_key(bx: Extent2d) -> BoxKey {
    [bx.x_min(), bx.y_min(), bx.x_max(), bx.y_max()].map(f64::to_bits)
}

/// What a pair of faces of shells apart adds to the crossing (module doc, shells touching):
/// its contact curves (each with the bound its points stand off by and its span), its
/// isolated points (each with its claim).
struct Touch {
    curves: Vec<(Curve, Length, Extent1d)>,
    points: Vec<(Point3, f64)>,
}

/// How a pair's surfaces are handed to the general intersector, decided up front from the
/// pair's shared edges and their bands before anything is asked (module doc, "Blend faces";
/// PF1501, PF1579).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Asked {
    /// Each blend face as its exact net, every other surface as it is.
    BlendAsNet,
    /// Every surface as it is (a blend stays procedural and is refused): the pair shares an
    /// edge the faces part from slowly (a smooth joint, or a fold whose bends part) and the
    /// bands along it are not proved, so the asks would run along it; its proof is G-25's
    /// (PF1483, PF1487), not the general intersector's.
    AsIs,
}

impl Asked {
    /// The route for a pair; `unbanded` is whether it shares an edge the faces part from
    /// slowly with no proved bands along it.
    const fn of_pair(unbanded: bool) -> Self {
        if unbanded {
            Self::AsIs
        } else {
            Self::BlendAsNet
        }
    }
}

/// Whether the faces `pair` share an edge in `slow` (one they part from slowly at its middle)
/// that is not `banded` and that no end shows to be anything but a joint all along
/// ([`crate::creased_at_an_end`], row `PF6383`). Each edge answers for itself: one creased at an
/// end does not excuse another. It chooses the route ([`Asked`]) and claims nothing of where
/// the faces meet: an edge creased at an end may be tangent over any part of the rest.
fn shares_unbanded_joint(
    body: &Brep,
    slow: &[EdgeId],
    banded: impl Fn(EdgeId) -> bool,
    pair: [FaceId; 2],
    zone: f64,
) -> bool {
    slow.iter().any(|&e| {
        let creased = |x| crate::creased_at_an_end(x, pair, zone);
        !banded(e) && !body.edge(e).is_some_and(creased)
    })
}

/// The surface the general intersector is asked about for a face on `s`: a procedural
/// surface that is exactly its net (a blend, [`Procedural::exact_net`]) as that net, whose
/// points it is at the same parameters, so the answer is the face's own; every other
/// surface as it is (PF1501). The pad of a net fitted without proof is its estimate: a reader
/// that widens by it asks [`asked_within`].
///
/// [`Procedural::exact_net`]: scx_surface::Procedural::exact_net
fn as_asked(s: &Surface) -> (Cow<'_, Surface>, f64) {
    match s {
        // The asks it lets run cost 1207 after-boss's output check 1.68 s -> 4.82 s (SD47,
        // docs/research/88 "ssi20 slice 1"); "Asks apart" and the intersector's hulls over
        // each ask's boxes alone took most of that back (docs/research/88 "check-cross-perf1
        // slice 1").
        Surface::Procedural(p) => match (p.exact_shared_net(), p.definition()) {
            // The face's own net, shared (AR-6): no copy, and its hulls built once for the
            // face, not once a pair (SD48).
            (Some(net), _) => (Cow::Owned(Surface::Nurbs(on_cover(net))), 0.0),
            // perf: a procedural face's pairs were refused at once; now they are asked (row
            // PF1620: revolutions and extrusions, docs/research/88 "check14 slice 1",
            // "check16 slice 2"; fits and screws, "check-walls-2 slice 1").
            (None, _) if p.bound().is_finite() => (
                Cow::Owned(Surface::Nurbs(on_cover(p.shared_net()))),
                p.bound(),
            ),
            _ => (Cow::Borrowed(s), 0.0),
        },
        Surface::Nurbs(n) => {
            let c = on_cover(n);
            if Arc::ptr_eq(&c, n) {
                (Cow::Borrowed(s), 0.0)
            } else {
                (Cow::Owned(Surface::Nurbs(c)), 0.0)
            }
        }
        _ => (Cow::Borrowed(s), 0.0),
    }
}

/// `n` read on its periodic cover where it closes exactly across one axis and has no period
/// recorded (row `PF2838`): [`NurbsSurface::with_period`] along that axis, whose evaluation
/// past an end is the surface at the other end. Over the domain its points are `n`'s, and
/// as the end rows are one row bit for bit ([`closure::closed_exactly`]) the cover is
/// continuous across the seam, so a face on it is read as one on a periodic analytic surface
/// is (the `band` module's tubes, "Closed surfaces"). `n` itself elsewhere.
///
/// perf: one end-row comparison per asked NURBS face and pair; an exactly closed one is also
/// copied once a pair (its patch tree and hulls shared, not rebuilt).
fn on_cover(n: &Arc<NurbsSurface<3>>) -> Arc<NurbsSurface<3>> {
    if n.period(ParamAxis::U).is_some() || n.period(ParamAxis::V).is_some() {
        return Arc::clone(n);
    }
    match closure::closed_exactly_axis(n)
        .and_then(|(axis, _)| NurbsSurface::clone(n).with_period(axis).ok())
    {
        Some(periodic) => Arc::new(periodic),
        None => Arc::clone(n),
    }
}

/// Each face's accuracy grown by its asked net's bound from its surface (module doc,
/// "Procedural faces as their nets"), or the first operand (0 or 1) whose grown accuracy is not one (the
/// sum is not finite): that face cannot be asked as its net, so the pair is refused as the
/// procedural surface itself is ([`SsiError::Procedural`]), never asked at the ungrown
/// accuracy (row PF1632).
fn grown(accs: [Accuracy; 2], pads: [f64; 2]) -> Result<[Accuracy; 2], usize> {
    let [a, b] = [(accs[0], pads[0]), (accs[1], pads[1])]
        .map(|(acc, pad)| Accuracy::new(Length::from_mm(acc.length().mm() + pad)));
    match (a, b) {
        (Some(a), Some(b)) => Ok([a, b]),
        (None, _) => Err(0),
        (_, None) => Err(1),
    }
}

/// What the pair `faces` owes where its answer `t` leaves open whether they meet beside its tangent
/// curves ([`Traced::beside`], row PF7402), each face once, whatever else the tracing owes.
fn beside_owed(t: &Traced, faces: [FaceId; 2]) -> impl Iterator<Item = (Entity, Owed)> + use<> {
    let owes = t.beside.then_some(faces);
    let owes = owes.into_iter().flatten();
    owes.map(|f| (Entity::Face(f), Owed::BesideTangent))
}

/// `t` with each branch's bound (a crossing branch's distance from the intersection, or a
/// branch's distance from both surfaces where that is all it claims, PF3776), and its
/// pcurves' distance from the surfaces, widened by `pad`: the asked nets' bounds from the
/// faces' surfaces (module doc, "Procedural faces as their nets"): a point within `d` of a net
/// is within `d + pad` of its face. Exact where `pad` is zero.
fn widened(mut t: Traced, pad: f64) -> Traced {
    if pad == 0.0 {
        return t;
    }
    let up = |d: Length| Length::from_mm((d.mm() + pad) * (1.0 + 2.0 * f64::EPSILON));
    for b in &mut t.branches {
        b.certificate.curve = match b.certificate.curve {
            CurveBound::ToIntersection(d) => CurveBound::ToIntersection(up(d)),
            CurveBound::ToSurfaces(d) => CurveBound::ToSurfaces(up(d)),
        };
        b.certificate.away = b.certificate.away.map(|a| a.map(up));
        b.certificate.on_surface = b.certificate.on_surface.map(|o| match o {
            OnSurface::Exact => OnSurface::Within(up(Length::ZERO)),
            OnSurface::Within(r) => OnSurface::Within(up(r)),
        });
    }
    t
}

/// A face's accuracy as its net's strips, narrow ends and bands read it, in mm: its own `acc`
/// plus twice `pad`, its net's bound from its surface (module doc, "Procedural faces as their
/// nets"): a distance read between two points of the net is one between the face's points
/// within a pad of each. Rounded up.
pub(crate) fn net_accuracy(acc: f64, pad: f64) -> f64 {
    if pad == 0.0 {
        return acc;
    }
    (Ivl::from(acc) + Ivl::from(2.0) * Ivl::from(pad)).hi
}

/// `room` less twice `pad` (as [`net_accuracy`]), rounded down, and at least 0.
fn net_room(room: f64, pad: f64) -> f64 {
    if pad == 0.0 {
        return room;
    }
    (Ivl::from(room) - Ivl::from(2.0) * Ivl::from(pad))
        .lo
        .max(0.0)
}

/// Whether no shell of face `a` (on either side) is one of face `b`'s.
fn apart_shells(a: Face<'_>, b: Face<'_>) -> bool {
    let of = |f: Face<'_>| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).id());
    let sb = of(b);
    of(a).iter().all(|s| !sb.contains(s))
}

/// The vertices faces `a` and `b` both use (a point loop's, or a vertex of two regions,
/// BO25), their [`corners_in`], each with its reach (at least the resolution's zone) plus twice
/// `allowed`: a contact within its reach and the allowance of one is the vertex's (module
/// doc).
fn kept(corners: &[Corner], allowed: f64) -> Vec<(Point3, f64)> {
    corners
        .iter()
        .map(|c| (c.at, c.reach + 2.0 * allowed))
        .collect()
}

/// [`corners_in`] reading the faces' [`Rim`]s.
#[cfg(test)]
fn corners(body: &Brep, a: Face<'_>, b: Face<'_>) -> Vec<Corner> {
    corners_in(body, [(a, &Rim::of(a)), (b, &Rim::of(b))])
}

/// The vertices faces `a` and `b` both use, each with its reach (its accuracy, at least the
/// resolution's zone) and its gap: the least distance from its point of the end of a boundary
/// edge of either face that ends there, rounding included. No point lies further inside a
/// face than its distance from such an edge's end, so a point within `d` of the vertex
/// scores at most `d` plus the gap (module doc, "Shared corners"). The gap is as measured,
/// past the reach too: an edge's end may lie its own accuracy past it. It is
/// infinite where no boundary edge of either face ends at the vertex (two apexes, each on
/// its face's seam alone): the vertex bounds no score there (row `PF2775`).
fn corners_in(body: &Brep, faces: [(Face<'_>, &Rim); 2]) -> Vec<Corner> {
    let shared = shared_ends(faces.map(|(_, r)| r));
    if shared.is_empty() {
        return Vec::new();
    }
    // The least distance of each shared vertex from the end of a boundary edge of either face
    // that ends there, read from the edges ending at it (row PF4464: read vertex by vertex
    // from the faces' uses, a face of thousands of uses was scanned again for each shared
    // vertex). A seam's end is no boundary point ([`bounds`] leaves seams out, and scores
    // read the bounds), so only the other edges' ends give the gap (row `PF2744`).
    let mut least: BTreeMap<VertexId, f64> = BTreeMap::new();
    for (f, rim) in faces {
        for &v in &shared {
            let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
                continue;
            };
            for e in rim
                .at
                .get(&v)
                .into_iter()
                .flatten()
                .filter_map(|&e| body.edge(e))
            {
                if seam(e, f) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let (s, t) = (e.start().id(), e.end().id());
                // a closed edge's one vertex is read at the interval's start
                let at_ends = [(s, interval.min()), (t, interval.max())];
                for (k, &(w, at)) in at_ends.iter().enumerate() {
                    if (k == 1 && t == s) || w != v {
                        continue;
                    }
                    let scale = p.x.abs().max(p.y.abs()).max(p.z.abs()).max(1.0);
                    // The end's evaluation is within a few ulps of the scale.
                    let d = (curve.point(at) - p).length() + 64.0 * f64::EPSILON * scale;
                    least.entry(v).and_modify(|x| *x = x.min(d)).or_insert(d);
                }
            }
        }
    }
    shared
        .iter()
        .filter_map(|&v| body.vertex(v))
        .map(|v| {
            let reach = crate::gaps::reach(v.accuracy(), body.resolution());
            // Never cut to the reach: an edge's end may lie its own accuracy past it, and
            // where no boundary edge of either face ends no distance bounds a score (row
            // `PF2775`).
            let gap = least.get(&v.id()).copied().unwrap_or(f64::INFINITY);
            Corner {
                vertex: v.id(),
                at: v.point(),
                reach,
                gap,
                recorded: v.accuracy().map(|r| r.acc.length().mm()),
                run: None,
            }
        })
        .collect()
}

/// Whether each of two cylinder walls stays within `apart` of the other as far as `reach` from `at`,
/// which both only have to pass near: nothing says that they do, or that they are tangent there.
///
/// How far a point is outside a cylinder of radius `r` is its distance `d` from the axis less `r`.
/// At a step `v` from `at` it is `d - r + n v + q`, with `n` the unit way out from the axis and `q`
/// from 0 to `|v|^2 / 2d`. Where it is 0 for one wall, `n v` is known up to the rest, and for the
/// other wall it is then at most
/// `|d_a - r_a| + |d_b - r_b| + |n_a -+ n_b| |v| + |v|^2 (1 / 2 d_a + 1 / 2 d_b)`,
/// the nearer of the two signs, as the walls may look opposite ways. The last term is taken twice.
fn within_run(reach: f64, at: Point3, walls: [&scx_surface::Cylinder; 2], apart: f64) -> bool {
    let [Some(a), Some(b)] = walls.map(|w| Beside::new(w, at)) else {
        return false;
    };
    let lean = (a.out - b.out).length().min((a.out + b.out).length()) + a.turn + b.turn;
    let bend = reach * (1.0 / a.least + 1.0 / b.least);
    reach <= a.least.min(b.least) && round_up_by(a.off + b.off + reach * (lean + bend)) <= apart
}

/// Where a point stands beside a cylinder wall, as rounded.
struct Beside {
    /// No less than its distance from the wall.
    off: f64,
    /// The unit way out from the axis to it, and no less than how far that is off.
    out: Vec3,
    turn: f64,
    /// No more than its distance from the axis.
    least: f64,
}

impl Beside {
    /// `None` on the axis, where there is no way out.
    fn new(wall: &scx_surface::Cylinder, at: Point3) -> Option<Self> {
        let (f, r) = (wall.frame(), wall.radius().mm());
        let from = at - f.origin();
        let axis = f.z().as_vec();
        let out = from - axis * from.dot(axis);
        let d = out.length();
        // The difference is exact to an ulp of itself; the axis is a unit to a few, and so are the
        // dot, the product, the difference and the length after it: under 16 of what they are of.
        let slack = 32.0 * f64::EPSILON * (from.length() + r);
        let least = d - slack;
        (least > 0.0).then(|| Self {
            off: (d - r).abs() + slack,
            out: out / d,
            turn: 4.0 * slack / least,
            least,
        })
    }
}

/// Gives each corner the run noted at its vertex of the crossing of these two walls (#652,
/// [`scx_brep::CrossingRun`]): of a vertex still at that point and of two faces still on those walls,
/// and no longer than the walls are proved to stay within `zone`, the body's resolution, of each
/// other ([`within_run`]). A record can hold a run of walls that only cross there; it is none here.
///
/// A `look` for each run, whether it is of the pair or not.
fn crossing_runs(
    body: &Brep,
    surfaces: [&Surface; 2],
    corners: &mut [Corner],
    zone: f64,
    look: &mut impl FnMut() -> Result<(), Halt>,
) -> Result<(), Halt> {
    let [Surface::Cylinder(a), Surface::Cylinder(b)] = surfaces else {
        return Ok(());
    };
    for k in corners {
        for r in body.vertex(k.vertex).map_or(&[][..], |v| v.crossing_runs()) {
            look()?;
            let reach = r.length().mm();
            if r.is_of(k.at, surfaces) && within_run(reach, k.at, [a, b], zone) {
                k.run = Some(k.run.map_or(reach, |had| had.max(reach)));
            }
        }
    }
    Ok(())
}

/// The vertices both faces use, an end of a boundary edge of each: the smaller [`Rim`]'s ends
/// looked up in the larger (row PF4464: a set of every end of a face of thousands of uses,
/// built for each of its pairs, cost more than the pair).
fn shared_ends([ra, rb]: [&Rim; 2]) -> BTreeSet<VertexId> {
    let (small, large) = if ra.at.len() <= rb.at.len() {
        (ra, rb)
    } else {
        (rb, ra)
    };
    small
        .at
        .keys()
        .filter(|v| large.has(**v))
        .copied()
        .collect()
}

/// A vertex two faces both use ([`corners_in`]).
#[derive(Clone, Copy, Debug)]
struct Corner {
    vertex: VertexId,
    at: Point3,
    /// Its accuracy, at least the resolution's zone.
    reach: f64,
    /// The least distance of an end of a boundary edge of either face from it, which may be
    /// past the reach; infinite where none ends there.
    gap: f64,
    /// Its recorded accuracy, where it has one (no zone floor): a crossing piece wholly
    /// within it of its point is the vertex's (row PF2491).
    recorded: Option<f64>,
    /// How far this pair's own crossing runs beside the vertex ([`crossing_runs`]).
    run: Option<f64>,
}

impl Corner {
    /// The point and its error ball belong to the same shared vertex.
    /// Use the record, never the zone floor on the vertex's reach.
    fn holds_point(&self, p: Point3, radius: f64) -> bool {
        self.holds()
            .is_some_and(|r| ((p - self.at).length() + radius) * (1.0 + 4.0 * f64::EPSILON) <= r)
    }

    /// The radius a crossing piece is the vertex's within: its record or the pair's own run.
    fn holds(&self) -> Option<f64> {
        match (self.recorded, self.run) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        }
    }
}

/// What the points of a branch within `c` of the intersection may be off by in their scores:
/// three times that (module doc), rounded up.
fn claim_of(c: Length) -> f64 {
    3.0 * c.mm() * (1.0 + 4.0 * f64::EPSILON)
}

/// The farthest an edge may lie from a piece and its distance still settle the piece, as
/// clean or as [`Why::AtAllowance`]: the width [`Pair::search`] leaves to that verdict past
/// the allowance, rounded up.
fn settles(allowed: f64, claims: f64) -> f64 {
    (allowed + NEAR * allowed + 2.0 * claims) * (1.0 + 8.0 * f64::EPSILON)
}

/// How a side of a face's box is cut (module doc, rim strips).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Cut {
    /// By the wide strip: no seam or collapsed point comes within it.
    Wide,
    /// By the narrow strip only: a seam runs through it from side to side.
    Narrow,
    /// Not at all.
    Whole,
}

/// `uv` less a strip at each side the face's region may be cut at (module doc): `None`
/// when nothing is left (every point of the face lies in a strip). A side is cut by a strip
/// whose image is at most `wide` wide when no seam's pcurve or collapsed edge's point comes
/// within it, by one at most `narrow` wide when a seam runs through that one from side to
/// side no wider across than the other direction's narrow strip, and else kept whole, as
/// it is on a face with no loop and across a closed direction the box spans a whole period
/// of. A strip's width in uv is its image's over a certified bound on the speed `|S_u|` (or
/// `|S_v|`) over `uv` (`axes`, [`band::axis_speeds`] of `s` over `uv`: [`Surface::along`]
/// on the three axes); `uv` whole when that bound is not finite (`axes` `None`), and every
/// side kept whole where a pcurve's enclosure is not finite (row `PF2652`). A sheet's
/// free edge counts as a seam here, which cuts less. `s` is the face's surface as the pair is
/// asked (a blend's exact net, [`as_asked`]). `corner` is `(w, vertices)`: a side whose
/// strip at `w` holds the whole pcurve of a curve edge ending at one of `vertices` is cut
/// at `w` where it is cut wide (module doc, "Rim strips", row `PF2470`): the same proof as
/// the wide strip, for a pair meeting only at those vertices.
#[allow(clippy::too_many_arguments)]
fn inner(
    face: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    axes: Option<&band::AxisSpeeds>,
    narrow: f64,
    wide: f64,
    corner: (f64, &[VertexId], &[EdgeId]),
) -> Option<Extent2d> {
    let Some(axes) = axes else {
        return Some(uv);
    };
    let mut speed = [0.0f64; 2];
    for [du, dv] in axes {
        speed[0] += du * du;
        speed[1] += dv * dv;
    }
    // Rounded down: a strip's image is never wider than asked.
    let down = 1.0 - 8.0 * f64::EPSILON;
    let width = |w: f64| {
        speed.map(|q| {
            let h = w / q.sqrt() * down;
            if h.is_finite() { h } else { 0.0 }
        })
    };
    let (hn, hw) = (width(narrow), width(wide.max(narrow)));
    let spans = [uv.x_interval(), uv.y_interval()];
    // Each side's wide width: `wide`, or the corner's along a curve edge ending at one of its
    // vertices, or one of its edges, whose pcurve lies wholly in that strip.
    let mut hw = hw.map(|w| [w; 2]);
    // The sides cut wide along a shared edge.
    let mut held = [[false; 2]; 2];
    let (corner_w, at_corners, along_edges) = corner;
    // What a side a seam runs into may be cut at, whatever its strip was chosen by: the seam may
    // lie the narrow strip across of its end there, which `wide` leaves no room for on a slow pair
    // (t2 1257M).
    let beside_seam = width((corner_w - narrow).max(narrow));
    if !(at_corners.is_empty() && along_edges.is_empty()) {
        let hc = width(corner_w.max(wide).max(narrow));
        // a seam that runs into such a side may lie the narrow strip across of its end there
        let hl = width((corner_w - narrow).max(wide).max(narrow));
        for u in face.uses() {
            let e = u.edge();
            let shared = along_edges.contains(&e.id());
            if !shared && !e.ends().iter().any(|v| at_corners.contains(v)) {
                continue;
            }
            let (EdgeShape::Curve { .. }, UseGeom::Pcurve { curve, interval }) =
                (e.shape(), u.geom())
            else {
                continue;
            };
            let en = curve.enclose_over(interval.min(), interval.max());
            let hc = if shared { hl } else { hc };
            for (((w, x), (along, c)), held) in hw
                .iter_mut()
                .zip(&spans)
                .zip([(en.x, hc[0]), (en.y, hc[1])])
                .zip(&mut held)
            {
                if !along.is_finite() {
                    continue;
                }
                let [low, high] = w;
                if along.hi <= x.min() + c {
                    *low = low.max(c);
                    held[0] |= shared;
                }
                if along.lo >= x.max() - c {
                    *high = high.max(c);
                    held[1] |= shared;
                }
            }
        }
    }
    let domain = s.domain();
    // Per direction, how its low and high sides may be cut: never on a face with no loop,
    // nor across a closed direction the box spans a whole period of.
    let start = if face.loops().len() > 0 {
        Cut::Wide
    } else {
        Cut::Whole
    };
    let mut sides = [[start; 2]; 2];
    for (dom, (side, x)) in [domain.u, domain.v]
        .iter()
        .zip(sides.iter_mut().zip(&spans))
    {
        if dom
            .period()
            .is_some_and(|p| x.max() - x.min() >= p * (1.0 - 1e-9))
        {
            *side = [Cut::Whole; 2];
        }
    }
    // The seams' pcurves and the collapsed edges' points narrow the sides whose wide strip
    // they come within, and keep whole those whose narrow strip they come within, but for a
    // seam running into a side of a direction, no wider across it than the other direction's
    // narrow strip and ending at that side: a point of that side's narrow strip reaching
    // the seam first is within `narrow` of it, the seam point within `2 narrow` of the
    // seam's end in that strip, and that end is a vertex of curve edges (module doc).
    // A pcurve whose enclosure is not finite (a chart's turn over a closed run of its curve)
    // places no strip: every side is kept whole, and a closed direction is still cut to one
    // period below (row `PF2652`: a thread's crest wall of two and a half turns, asked whole,
    // left the field path no NURBS form of its box and was refused `Unresolved` of size 0).
    'uses: for l in face.loops() {
        for u in l.uses() {
            let (bx, by, ends) = match u.geom() {
                UseGeom::Point(p) => (Ivl::new(p.x, p.x), Ivl::new(p.y, p.y), None),
                UseGeom::Pcurve { curve, interval } => {
                    if !u.edge().fins().all(|fin| fin.face == face.id()) {
                        continue;
                    }
                    let e = curve.enclose_over(interval.min(), interval.max());
                    let at = |t: f64| curve.point_over(Ivl::new(t, t));
                    (e.x, e.y, Some([at(interval.min()), at(interval.max())]))
                }
            };
            if !(bx.is_finite() && by.is_finite()) {
                sides = [[Cut::Whole; 2]; 2];
                break 'uses;
            }
            let ends = ends.map(|[p, q]| [(p.x, q.x), (p.y, q.y)]);
            let [hn_u, hn_v] = hn;
            let [hw_u, hw_v] = hw;
            let dirs = [(bx, by, hw_u, hn_u, hn_v), (by, bx, hw_v, hn_v, hn_u)];
            for (d, ((side, x), (along, across, w, h, h_across))) in
                sides.iter_mut().zip(&spans).zip(dirs).enumerate()
            {
                let near = |h: f64| [along.lo <= x.min() + h, along.hi >= x.max() - h];
                let wide_near = [along.lo <= x.min() + w[0], along.hi >= x.max() - w[1]];
                let at_low = |i: Ivl| i.hi <= x.min() + h;
                let at_high = |i: Ivl| i.lo >= x.max() - h;
                // Per side, whether the seam runs into it: no wider across than the other
                // direction's narrow strip, with an end at that side. The proof reads the end
                // at the strip's own side alone, so a seam that stops short of the far side
                // (a chamfer closed round a tube and trimmed by its neighbour) is one at the
                // side it starts from (row `PF1992`).
                let thin = across.hi - across.lo <= h_across;
                // On an analytic face the seam must run from side to side: a wall's strip cut
                // narrow where it was kept whole only moves the search's cell edges.
                let traced = matches!(face.surface(), Surface::Procedural(_));
                let runs_in = ends
                    .and_then(|e| e.get(d).copied())
                    .map_or([false; 2], |(p, q)| {
                        let at = [at_low(p) || at_low(q), at_high(p) || at_high(q)];
                        at.map(|side| thin && side && (traced || at == [true; 2]))
                    });
                let held = held.get(d).copied().unwrap_or_default();
                for (i, (((cut, wide_near), held), runs_in)) in
                    (side.iter_mut().zip(wide_near).zip(held).zip(runs_in)).enumerate()
                {
                    if !(wide_near && *cut == Cut::Wide) {
                        continue;
                    }
                    if !(runs_in && held) {
                        *cut = Cut::Narrow;
                    } else if let (Some(most), Some(w)) =
                        (beside_seam.get(d), hw.get_mut(d).and_then(|w| w.get_mut(i)))
                    {
                        *w = w.min(*most);
                    }
                }
                for ((cut, narrow_near), runs_in) in side.iter_mut().zip(near(h)).zip(runs_in) {
                    if narrow_near && !runs_in {
                        *cut = Cut::Whole;
                    }
                }
            }
        }
    }
    let mut out = [(0.0, 0.0); 2];
    for (o, ((x, [low, high]), (w, h))) in out
        .iter_mut()
        .zip(spans.iter().zip(sides).zip(hw.into_iter().zip(hn)))
    {
        let by = |c: Cut, w: f64| match c {
            Cut::Wide => w,
            Cut::Narrow => h,
            Cut::Whole => 0.0,
        };
        let (a, b) = (x.min() + by(low, w[0]), x.max() - by(high, w[1]));
        if a > b {
            return None;
        }
        *o = (a, b);
    }
    // The box encloses the loops outward, so a face of a whole turn has one longer than the
    // period by its rounding, past what the surface's NURBS form takes: one period of it has
    // every point of the surface. Where the face has a seam (a pcurve on one exact line of
    // that parameter), the period is taken between two copies of it, the window covering
    // most of the box (row PF2606): a window edge a rounding off the seam (a box rounded
    // outward past a period) cuts every curve crossing the seam a rounding short of its
    // vertex there, a piece of no length the intersector cannot certify as closely as the
    // rest.
    let seams = seam_lines(face);
    for ((o, dom), seams) in out.iter_mut().zip([domain.u, domain.v]).zip(&seams) {
        if let Some(p) = dom.period() {
            let excess = o.1 - o.0 - p;
            let on_seam = seams
                .iter()
                .flat_map(|&a| [(a - p, a), (a, a + p)])
                .filter(|w| w.0 >= o.0 - excess && w.1 <= o.1 + excess)
                .max_by(|w, x| overlap(w, o).total_cmp(&overlap(x, o)));
            *o = match on_seam {
                Some(w) if excess > 0.0 => w,
                _ => (o.0, o.1.min(o.0 + p)),
            };
        }
    }
    let [(u0, u1), (v0, v1)] = out;
    Extent2d::from_bounds(u0, v0, u1, v1).or(Some(uv))
}

/// How much of `o` the window `w` covers.
fn overlap(w: &(f64, f64), o: &(f64, f64)) -> f64 {
    w.1.min(o.1) - w.0.max(o.0)
}

/// The lines of constant `u` and of constant `v` the face's seams lie on: each pcurve of an
/// edge only this face uses that is a line along `v` (or `u`), exactly, at its origin's
/// `u` (or `v`).
fn seam_lines(face: Face<'_>) -> [Vec<f64>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for l in face.loops() {
        for u in l.uses() {
            let UseGeom::Pcurve {
                curve: Curve2::Line(line),
                ..
            } = u.geom()
            else {
                continue;
            };
            if !u.edge().fins().all(|fin| fin.face == face.id()) {
                continue;
            }
            let (o, d) = (line.origin(), line.direction());
            for (lines, (at, across)) in out.iter_mut().zip([(o.x, d.x), (o.y, d.y)]) {
                if across == 0.0 && at.is_finite() {
                    lines.push(at);
                }
            }
        }
    }
    out
}

/// Ends the pair on a halt outside the search: the stop is the check's, anything else
/// leaves the pair undecided.
fn halt(h: Halt, open: impl Fn(Why) -> Undecided, out: &mut Found) -> Result<(), CheckError> {
    match h {
        Halt::Cancelled => Err(CheckError::Cancelled),
        Halt::Exhausted => {
            out.undecided.push(open(Why::Exhausted));
            Ok(())
        }
        Halt::Enclosure => {
            out.undecided.push(open(Why::Enclosure));
            Ok(())
        }
    }
}

/// `x` rounded up by a few ulps of itself.
fn round_up_by(x: f64) -> f64 {
    x + 8.0 * f64::EPSILON * x.abs()
}

/// `[0, inf)`: nothing known.
fn whole() -> Bracket {
    Bracket::new(0.0, f64::INFINITY).unwrap_or_else(|| unreachable!())
}

/// [`span_of_box`] reading the face's box.
#[cfg(test)]
fn span_of(f: Face<'_>) -> f64 {
    span_of_box(f.bounding_box())
}

/// The largest side of a face's box: the depth credited to a point of a face with no
/// boundary edge (a whole sphere or torus), from which every point is that deep at least.
fn span_of_box(bx: Option<Extent3d>) -> f64 {
    bx.map_or(f64::INFINITY, |b| b.max_dimension())
}

/// A face's [`bounds`], its box and its [`Rim`], kept for its pairs.
type KeptFace<'b> = (Option<Rc<Bounds<'b>>>, Option<Extent3d>, Rc<Rim>);

/// The parts of `span` of the intersection curve `c` that follow none of the `shared` edges:
/// an edge is followed where all of its samples lie within `tol` of `c`, over the span of
/// `c`'s parameter their feet run through ([`followed`]).
///
/// A traced branch may stop short of the edge it follows: a rim strip cuts it, far back along
/// it where the strip's side is tangent to the edge (a round's end on the face it leaves). So
/// on one (`reach`, the allowance less the branch's claim) an edge not followed whole is asked
/// again over the part both cover ([`covered`]), and only the branch's span beside that part is
/// cut away. That span's own samples must also lie within `reach` of the edge: a branch that
/// starts and ends at one point of it is not beside it between.
///
/// Both tests sample, at [`FOLLOW_SAMPLES`] evenly spaced parameters, an eighth of the part
/// apart, and then bound the part between them ([`followed`]): a branch that leaves the edge by
/// more than the allowance and is back on it between two neighbours does not follow it.
#[allow(clippy::too_many_arguments)]
fn unshared(
    c: &Curve,
    span: Extent1d,
    shared: &[&Bound<'_>],
    tol: f64,
    reach: Option<f64>,
    sheet: Option<&OnSheet<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, Halt> {
    let mut left = vec![(span.min(), span.max())];
    let turn = turn(c, tol);
    for bd in shared {
        let whole = (bd.over.min(), bd.over.max());
        // The edge's samples and their feet on `c` must also be on the edge's own sheet of
        // each face, where `sheet` asks it (module doc, "Followed edges").
        let on_sheet = |(span, pairs): Followed| {
            let kept = match (sheet, pairs) {
                (Some(f), Some(p)) => p.iter().all(|&(t, s)| f(bd, t, s)),
                _ => true,
            };
            kept.then_some(span)
        };
        let mut on = followed_at(bd.curve, whole, c, None, tol, budget, stop)?.and_then(on_sheet);
        if on.is_none()
            && let Some(reach) = reach
            && let Some(part) = covered(c, span, bd, tol, reach, budget, stop)?
            && let Some(beside) =
                followed_at(bd.curve, part, c, None, tol, budget, stop)?.and_then(on_sheet)
            && followed(c, beside, bd.curve, Some(&bd.over), reach, budget, stop)?.is_some()
        {
            on = Some(beside);
        }
        let Some((lo, hi)) = on else {
            continue;
        };
        if let Some(turn) = turn {
            let k0 = ((span.min() - hi) / turn).floor() as i64;
            let k1 = ((span.max() - lo) / turn).ceil() as i64;
            for k in k0..=k1 {
                let shift = k as f64 * turn;
                left = cut(&left, lo + shift, hi + shift);
            }
        } else {
            left = cut(&left, lo, hi);
        }
    }
    Ok(left)
}

/// Whether a shared edge's sample `t` and its foot `s` on a branch lie on the edge's own sheet
/// of each face (module doc, "Followed edges").
type OnSheet<'s> = dyn Fn(&Bound<'_>, f64, f64) -> bool + 's;

/// A followed part `(lo, hi)` of a curve, with its samples' `(t, foot)` pairs where they were
/// sampled ([`followed_at`]).
type Followed = ((f64, f64), Option<Vec<(f64, f64)>>);

/// The middle of `p` and `q` in `surface`'s uv, the short way round a closed direction
/// (module doc, "Followed edges").
fn between(surface: &Surface, p: Point2, q: Point2) -> Point2 {
    let domain = surface.domain();
    let half = |a: f64, b: f64, period: Option<f64>| {
        let d = b - a;
        let d = period.map_or(d, |t| d - t * (d / t).round());
        a + 0.5 * d
    };
    Point2::new(
        half(p.x, q.x, domain.u.period()),
        half(p.y, q.y, domain.v.period()),
    )
}

/// The parameter a closed curve comes round in: a circle's or an ellipse's turn, and the domain
/// of a NURBS curve whose ends lie within `tol` of each other. A closed edge and the branch
/// along it start where each was cut, so one's feet on the other pass its ends.
fn turn(c: &Curve, tol: f64) -> Option<f64> {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => Some(core::f64::consts::TAU),
        Curve::Nurbs(n) => {
            let d = n.domain();
            let gap = (c.point(d.max()) - c.point(d.min())).length();
            (gap <= tol).then_some(d.max() - d.min())
        }
        _ => None,
    }
}

/// The parameter the edge `bd` comes round in, where it is closed: the whole of a closed curve
/// ([`turn`]), its ends within `tol` of each other.
fn round(bd: &Bound<'_>, tol: f64) -> Option<f64> {
    let (a, b) = (bd.over.min(), bd.over.max());
    let met = (bd.curve.point(b) - bd.curve.point(a)).length() <= tol;
    turn(bd.curve, tol).filter(|t| met && 2.0 * (b - a) >= *t)
}

/// The span of `on`'s parameter the feet of `c`'s samples over `[t0, t1]` run through
/// (unwrapped by whole turns on a closed curve, [`turn`]); `None` when one lies further than
/// `tol` from `on` (over `within`).
fn followed(
    c: &Curve,
    span: (f64, f64),
    on: &Curve,
    within: Option<&Extent1d>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, Halt> {
    Ok(followed_at(c, span, on, within, tol, budget, stop)?.map(|(s, _)| s))
}

/// [`followed`], with its samples: each `(t, s)`, a sample of `c` and its foot on `on`
/// (`None` where a closed curve runs on past its end).
#[allow(clippy::type_complexity)]
fn followed_at(
    c: &Curve,
    (t0, t1): (f64, f64),
    on: &Curve,
    within: Option<&Extent1d>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Followed>, Halt> {
    let turn = turn(on, tol);
    let mut prev: Option<f64> = None;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    // Each sample's parameter and its foot's (unwrapped); `None` once one runs on past a
    // closed curve's end.
    let mut pairs = Some(Vec::with_capacity(FOLLOW_SAMPLES));
    for i in 0..FOLLOW_SAMPLES {
        let mut t = t0 + (t1 - t0) * i as f64 / (FOLLOW_SAMPLES - 1) as f64;
        // Past the end of a closed curve's domain ([`covered`]) it runs on from its start.
        if let Curve::Nurbs(n) = c
            && t > n.domain().max()
        {
            t = (t - n.domain().max() + n.domain().min()).min(n.domain().max());
            pairs = None;
        }
        let Some(foot) = foot_near(on, within, c.point(t), tol, budget, stop)? else {
            return Ok(None);
        };
        let at = match (prev, turn) {
            (Some(prev), Some(turn)) => {
                prev + (foot - prev + 0.5 * turn).rem_euclid(turn) - 0.5 * turn
            }
            _ => foot,
        };
        prev = Some(at);
        (lo, hi) = (lo.min(at), hi.max(at));
        if let Some(v) = pairs.as_mut() {
            v.push((t, at));
        }
    }
    // Between the samples nothing is bounded: a NURBS curve that leaves the other by more
    // than `tol` and is back on it between two neighbours (PF806) is caught by the certified
    // one-sided distance over the whole part, asked only to decide against `tol`. A straddling
    // or unsettled answer leaves the samples' verdict. Two lines or conics within `tol` at all
    // nine samples (five fix a conic) stay near each other between them, and are not asked.
    let nurbs = |x: &Curve| matches!(x, Curve::Nurbs(_));
    if !(nurbs(c) || nurbs(on)) {
        return Ok(Some(((lo, hi), pairs)));
    }
    let end = match c {
        Curve::Nurbs(n) => t1.min(n.domain().max()),
        _ => t1,
    };
    // A closed `on` is asked over its whole turn: the feet's span is unwrapped past its ends.
    let whole = match (turn, on) {
        (Some(_), Curve::Nurbs(n)) => Some(n.domain()),
        (Some(t), _) => Extent1d::new(0.0, t),
        (None, _) => Extent1d::new(lo, hi),
    };
    // Only where the samples' own correspondence does not bound the distance within `tol`
    // ([`unbounded`]) is the search asked; with no samples to read (a closed curve run on past
    // its end), over the whole part.
    let runs = match &pairs {
        Some(p) => unbounded(c, on, p, turn.is_some(), tol, budget, stop)?,
        None => vec![(t0, end)],
    };
    let Some(near) = within.copied().or(whole) else {
        return Ok(Some(((lo, hi), pairs)));
    };
    for (a, b) in runs {
        let Some(part) = Extent1d::new(a, b.min(end)) else {
            continue;
        };
        let aim = Aim::Decide {
            allowance: tol,
            width: tol / 4.0,
        };
        match curve_curve_gap(c, &part, on, &near, aim, budget, stop) {
            Ok(r) if r.lower() > tol => return Ok(None),
            Err(GapError::Undecided {
                why: Short::Exhausted(_),
                ..
            }) => return Err(Halt::Exhausted),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(Halt::Cancelled),
            _ => {}
        }
    }
    Ok(Some(((lo, hi), pairs)))
}

/// The runs of `c`'s parameter between the samples `pairs` (each `(t, s)`: a sample of `c`
/// and its foot on `on`, within `tol`) where the samples do not bound `c`'s distance from
/// `on` within `tol`.
///
/// Any `s(t)` bounds the distance by `|g(t)|`, `g(t) = c(t) - on(s(t))`. Here `s` is
/// piecewise linear through the samples' feet and, at each knot of `c` between them and at
/// each split, the point of `on` Newton's method reaches from `s`'s value there (any point
/// will do: it is a bound, not a foot). Cut there and at `on`'s knots, `g` is smooth on each
/// piece and `|g| <= max(|g(a)|, |g(b)|) + (b - a)^2 / 8 sup |g''|`, with `g'' = c'' - s'^2
/// on''` from both curves' derivative enclosures over the piece (their centres cancel where
/// the curves run together). A piece left above `tol` is halved, up to [`FOLLOW_SPLITS`]
/// times; one still above it is a run (adjacent ones joined).
///
/// On a closed NURBS `on` (`closed`) the feet are unwrapped past its domain's ends
/// ([`followed_at`]): each interval is cut where its `s` passes an end, and each part moved
/// by whole turns into the domain ([`in_turn`]), so an edge that runs over a closed branch's
/// start is bounded there as anywhere else. It was a run, and the certified one-sided distance
/// was asked over the rest of the edge (row PF4889: 1.4-2.4 s of a ring of three's offset
/// gate, on a pair of faces the offset did not move).
///
/// Each knot node's Newton start and each piece bounded charge one unit of `budget` and poll
/// `stop` (PF1434): a knot-dense pair of curves makes up to [`FOLLOW_SPLITS`] halvings per
/// knot piece, which ran unbudgeted on adopted thread nets.
fn unbounded(
    c: &Curve,
    on: &Curve,
    pairs: &[(f64, f64)],
    closed: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, Halt> {
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for w in pairs.windows(2) {
        let [(ta, sa), (tb, sb)] = *w else {
            continue;
        };
        if ta >= tb || ta.is_nan() || tb.is_nan() {
            continue;
        }
        let parts = if closed {
            in_turn(c, on, (ta, sa), (tb, sb))
        } else {
            Some(vec![((ta, sa), (tb, sb))])
        };
        let Some(parts) = parts else {
            join(&mut runs, ta, tb);
            continue;
        };
        for ((ta, sa), (tb, sb)) in parts {
            if ta >= tb {
                continue;
            }
            let sigma = (sb - sa) / (tb - ta);
            let mut nodes = vec![(ta, sa)];
            for k in knots_in(c, ta, tb) {
                spend(budget, stop)?;
                let guess = sa + sigma * (k - ta);
                nodes.push((k, toward(on, c.point(k), guess)));
            }
            nodes.push((tb, sb));
            let follow = Follow { c, on, tol };
            for n in nodes.windows(2) {
                let [a, b] = *n else {
                    continue;
                };
                follow.pieces(a, b, &mut runs, budget, stop)?;
            }
        }
    }
    Ok(runs)
}

/// An interval of [`unbounded`] from `(ta, sa)` to `(tb, sb)`: `c`'s parameter and `on`'s.
type Part = ((f64, f64), (f64, f64));

/// The interval from `(ta, sa)` to `(tb, sb)` of feet unwrapped along a closed `on`
/// ([`followed_at`]), as parts each within one turn of a NURBS `on`'s domain: cut where `s`
/// passes an end of the domain (at the `t` where `c` comes nearest it), and each
/// part moved by whole turns into the domain. Any `s(t)` bounds the distance, and it need not
/// be continuous at a node ([`unbounded`]): the parts either side of a cut read `on`'s own
/// points at the two ends of its domain, within `tol` of each other ([`turn`]). Any other `on`
/// comes round in its own parameter, and the interval is one part. Neighbouring feet are
/// unwrapped to within half a turn of each other, so an interval passes at most one end.
/// `None` where the domain's turn is not finite and above zero, or an interval passes more
/// than one end: a run, as before.
fn in_turn(c: &Curve, on: &Curve, (ta, sa): (f64, f64), (tb, sb): (f64, f64)) -> Option<Vec<Part>> {
    let Curve::Nurbs(n) = on else {
        return Some(vec![((ta, sa), (tb, sb))]);
    };
    let (lo, hi) = (n.domain().min(), n.domain().max());
    let turn = hi - lo;
    if !(turn.is_finite() && turn > 0.0) {
        return None;
    }
    let k = |s: f64| ((s - lo) / turn).floor();
    let (ka, kb) = (k(sa), k(sb));
    let into = |s: f64, k: f64| (s - k * turn).clamp(lo, hi);
    if ka == kb {
        return Some(vec![((ta, into(sa, ka)), (tb, into(sb, ka)))]);
    }
    if !(ka.is_finite() && kb.is_finite() && (ka - kb).abs() == 1.0) {
        return None;
    }
    // The end of the domain `s` passes: `lo` of the higher turn, `hi` of the lower. The cut is
    // where `c` comes nearest `on`'s point there (Newton's method from the linear guess), as
    // at a knot of `c` ([`toward`]): at the guess `c` may lie further than `tol` from it, and
    // no halving lowers a part's bound below its ends' gaps.
    let s = lo + ka.max(kb) * turn;
    let guess = (ta + (s - sa) * (tb - ta) / (sb - sa)).clamp(ta, tb);
    if !guess.is_finite() {
        return None;
    }
    let t = toward(c, on.jet::<2>(hi, Approach::Below).point, guess).clamp(ta, tb);
    Some(vec![
        ((ta, into(sa, ka)), (t, into(s, ka))),
        ((t, into(s, kb)), (tb, into(sb, kb))),
    ])
}

/// One unit of `budget` charged and `stop` polled: a turn of a loop whose own work (a few jet
/// or enclosure evaluations) charges nothing else.
fn spend(budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(1).map_err(|_| Halt::Exhausted)
}

/// How many times [`unbounded`] halves a piece its bound leaves above the allowance.
const FOLLOW_SPLITS: u32 = 12;

/// `[lo, hi]` added to the runs `runs`, joined to the last where they meet.
fn join(runs: &mut Vec<(f64, f64)>, lo: f64, hi: f64) {
    match runs.last_mut() {
        Some(r) if r.1 >= lo => r.1 = r.1.max(hi),
        _ => runs.push((lo, hi)),
    }
}

/// The first knot of a NURBS `x` strictly inside `(lo, hi)` (the first of [`knots_in`],
/// with nothing collected); none for another kind.
fn first_knot_in(x: &Curve, lo: f64, hi: f64) -> Option<f64> {
    let Curve::Nurbs(n) = x else {
        return None;
    };
    let k = n.knots();
    k.get(k.partition_point(|&v| v <= lo))
        .copied()
        .filter(|&v| v < hi)
}

/// The distinct knots of a NURBS `x` strictly inside `(lo, hi)`; none for another kind.
fn knots_in(x: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let Curve::Nurbs(n) = x else {
        return Vec::new();
    };
    let k = n.knots();
    let a = k.partition_point(|&v| v <= lo);
    let b = k.partition_point(|&v| v < hi).max(a);
    let mut out: Vec<f64> = k.get(a..b).unwrap_or(&[]).to_vec();
    out.dedup();
    out
}

/// A parameter of `on` near `p`: three Newton steps on `(on(s) - p) . on'(s)` from `s`, each
/// kept inside a NURBS curve's domain; `s` itself where a step is not finite.
fn toward(on: &Curve, p: Point3, mut s: f64) -> f64 {
    let clamp = |x: f64| match on {
        Curve::Nurbs(n) => x.clamp(n.domain().min(), n.domain().max()),
        _ => x,
    };
    for _ in 0..3 {
        let j = on.jet::<2>(s, Approach::Above);
        let (Some(&d1), Some(&d2)) = (j.d.first(), j.d.get(1)) else {
            break;
        };
        let r = j.point - p;
        let f = r.dot(d1);
        let df = d1.dot(d1) + r.dot(d2);
        let next = clamp(s - f / df);
        if !next.is_finite() {
            break;
        }
        s = next;
    }
    s
}

/// The curves [`unbounded`] reads and its allowance.
struct Follow<'c> {
    c: &'c Curve,
    on: &'c Curve,
    tol: f64,
}

impl Follow<'_> {
    /// `|c(t) - on(s)|`, rounded up by the points' rounding.
    fn gap(&self, t: f64, s: f64) -> f64 {
        let (p, q) = (self.c.point(t), self.on.point(s));
        let m = |v: Point3| v.x.abs().max(v.y.abs()).max(v.z.abs());
        (p - q).length() + 8.0 * f64::EPSILON * m(p).max(m(q))
    }

    /// The piece from `(ta, sa)` to `(tb, sb)`, `s` linear over it: cut at `on`'s knots,
    /// bounded (also trying a quadratic correspondence), and halved while its bound is above
    /// `tol`; what stays above it is a run.
    ///
    /// The pieces wait on a stack, each with its halving depth, the left one on top, so the
    /// runs are met (and [`join`]ed) in order of `t`. Neither the knot cuts (one per knot of
    /// `on` the piece crosses, with no bound on their number) nor the halvings (up to
    /// [`FOLLOW_SPLITS`]) nest calls, so a knot-dense `on` cannot run out of the thread's
    /// stack (PF1242: a 94-face union's check overflowed the default stack when this
    /// recursed once per knot).
    ///
    /// Each piece popped charges one unit of `budget` and polls `stop` (PF1434).
    fn pieces(
        &self,
        from: (f64, f64),
        to: (f64, f64),
        runs: &mut Vec<(f64, f64)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let mut stack = vec![(from, to, 0)];
        while let Some(((ta, sa), (tb, sb), depth)) = stack.pop() {
            if ta >= tb || ta.is_nan() || tb.is_nan() {
                continue;
            }
            spend(budget, stop)?;
            let sigma = (sb - sa) / (tb - ta);
            if sigma != 0.0
                && let Some(k) = first_knot_in(self.on, sa.min(sb), sa.max(sb))
            {
                // The cut's `t` is where `c` comes nearest `on(k)` (Newton's method from the
                // linear guess), not the guess itself: where `s` runs unevenly along `t`
                // between the samples, the guess's `c(t)` lies further than `tol` from
                // `on(k)`, and no halving lowers a piece's bound below that end's gap
                // (PF2426: every knot piece of a knot-dense traced branch halved to
                // [`FOLLOW_SPLITS`], the check out of budget at any limit).
                let guess = (ta + (k - sa) / sigma).clamp(ta, tb);
                let near = toward(self.c, self.on.point(k), guess);
                // A foot at or past an end of the piece: `on` steps back along `c` there,
                // and the knot is that end's `s` instead of the end's own (any `s(t)`
                // bounds the distance, and it need not be continuous at a node). The piece
                // keeps its `t` and loses the part of its `s` beyond the knot. At the guess
                // inside, the cut's end lay off `c`, and each later knot of `on`, cut from
                // that end, lay further off, every piece halved to [`FOLLOW_SPLITS`]
                // (PF2494: a traced branch crawling into a vertex, its feet back and forth
                // by its own miss, the check out of budget at 179M units).
                if near >= tb {
                    stack.push(((ta, sa), (tb, k), depth));
                    continue;
                }
                if near <= ta {
                    stack.push(((ta, k), (tb, sb), depth));
                    continue;
                }
                if ta < near && near < tb {
                    stack.push(((near, k), (tb, sb), depth));
                    stack.push(((ta, sa), (near, k), depth));
                    continue;
                }
            }
            let ends = self.gap(ta, sa).max(self.gap(tb, sb));
            if ends <= self.tol
                && fitted::bound(self.c, self.on, (ta, sa), (tb, sb)).is_some_and(|u| u <= self.tol)
            {
                continue;
            }
            let bound = ends + self.bend((ta, sa), (tb, sb), sigma);
            if matches!(
                bound.partial_cmp(&self.tol),
                Some(Ordering::Less | Ordering::Equal)
            ) {
                continue;
            }
            let tm = ta + (tb - ta) / 2.0;
            if depth >= FOLLOW_SPLITS || !(ta < tm && tm < tb) {
                join(runs, ta, tb);
                continue;
            }
            let sm = toward(self.on, self.c.point(tm), sa + sigma * (tm - ta));
            stack.push(((tm, sm), (tb, sb), depth + 1));
            stack.push(((ta, sa), (tm, sm), depth + 1));
        }
        Ok(())
    }

    /// `(b - a)^2 / 8 sup |c'' - sigma^2 on''|` over the piece, rounded up; infinite where an
    /// enclosure is missing.
    fn bend(&self, (ta, sa): (f64, f64), (tb, sb): (f64, f64), sigma: f64) -> f64 {
        let c2 = self
            .c
            .enclose_derivs_over::<2>(Ivl::new(ta, tb))
            .d
            .get(1)
            .copied();
        let o2 = self
            .on
            .enclose_derivs_over::<2>(Ivl::new(sa.min(sb), sa.max(sb)))
            .d
            .get(1)
            .copied();
        let (Some(c2), Some(o2)) = (c2, o2) else {
            return f64::INFINITY;
        };
        let ss = Ivl::from(sigma) * Ivl::from(sigma);
        let m = [c2.x - ss * o2.x, c2.y - ss * o2.y, c2.z - ss * o2.z].map(Ivl::mag);
        let norm = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt() * (1.0 + 4.0 * f64::EPSILON);
        let h = Ivl::from(tb) - Ivl::from(ta);
        (h * h * Ivl::from(norm) / Ivl::from(8.0)).hi
    }
}

/// The part of the edge `bd` that the traced branch `c` over `span` reaches along: between the
/// edge's ends that lie within `tol` of the branch and the feet of the branch's ends that lie
/// within `reach` of the edge. A closed edge has no ends to stop at: the part is the way round
/// it the branch runs, and may run past its parameter's end. `None` where these are fewer than
/// two points of the edge.
fn covered(
    c: &Curve,
    span: Extent1d,
    bd: &Bound<'_>,
    tol: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, Halt> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut on = 0;
    for s in [span.min(), span.max()] {
        if let Some(t) = foot_near(bd.curve, Some(&bd.over), c.point(s), reach, budget, stop)? {
            (lo, hi) = (lo.min(t), hi.max(t));
            on += 1;
        }
    }
    // Both ends on a closed edge: the branch runs one way round it or the other, as its
    // middle says, and past the edge's own end where that lies between.
    if on == 2
        && let Some(turn) = round(bd, tol)
    {
        let middle = c.point(span.min().midpoint(span.max()));
        let m = foot_near(bd.curve, Some(&bd.over), middle, reach, budget, stop)?;
        return Ok(m.map(|m| {
            if lo <= m && m <= hi {
                (lo, hi)
            } else {
                (hi, lo + turn)
            }
        }));
    }
    // No end of the branch on the edge: it does not stop short along it.
    if lo > hi {
        return Ok(None);
    }
    for t in [bd.over.min(), bd.over.max()] {
        if foot_near(c, Some(&span), bd.curve.point(t), tol, budget, stop)?.is_some() {
            (lo, hi) = (lo.min(t), hi.max(t));
        }
    }
    Ok((lo < hi).then_some((lo, hi)))
}

/// The parameter of `p`'s foot on `on` when it lies within `tol` of `p`. With `within`, the
/// foot is on that part of `on` alone: where the whole curve's lies past it (an analytic edge's
/// curve runs on), the nearer end of the part, which is no closer than the part is. A NURBS
/// curve's foot is its certified search's ([`Curve::invert_within`]), charged to `budget`; an
/// analytic curve's is a closed form and charges nothing.
fn foot_near(
    on: &Curve,
    within: Option<&Extent1d>,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Halt> {
    match on.invert_within(p, within, budget, stop) {
        Ok(inv) => {
            let foot = inv.foot();
            let (at, distance) = match (inv, within) {
                (Inversion::Outside(_), Some(part)) => {
                    let [lo, hi] =
                        [part.min(), part.max()].map(|t| (t, (on.point(t) - p).length()));
                    if hi.1 < lo.1 { hi } else { lo }
                }
                _ => (foot.at, foot.distance),
            };
            Ok((distance <= tol).then_some(at))
        }
        Err(CurveError::Exhausted(_)) => Err(Halt::Exhausted),
        Err(CurveError::Stopped) => Err(Halt::Cancelled),
        // A refused inversion is no answer to "is there a foot within `tol`": the pair stays
        // open, as a refused gap does in `sd` (PF1227).
        Err(_) => Err(Halt::Enclosure),
    }
}

/// `parts` less `[lo, hi]`.
fn cut(parts: &[(f64, f64)], lo: f64, hi: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(parts.len() + 1);
    for &(a, b) in parts {
        if hi <= a || b <= lo {
            out.push((a, b));
            continue;
        }
        if a < lo {
            out.push((a, lo));
        }
        if hi < b {
            out.push((hi, b));
        }
    }
    out
}

/// A point's score ([`Pair::score`]).
struct Scored {
    /// The score.
    v: Ivl,
    /// The slack its Lipschitz bound needs.
    slack: f64,
    /// Each scored face's boundary edge found nearest.
    near: [Option<usize>; 2],
    /// The upper end of the foot's depth where it is scored ([`Pair::foot_depth`]), whose
    /// Lipschitz bound needs no slack.
    foot: Option<f64>,
    /// Each face's signed distance at the point, for an intersection point (`Target::Both`).
    sd: [Option<Ivl>; 2],
}

/// The most stretches of one edge [`edge_apart`] reads for one piece: a bound on the work,
/// not a tolerance (a stretch beside the piece halves about a dozen times to the piece's
/// length, two or three stretches a level). Past it the edge gives no bound.
const APART_STRETCHES: usize = 64;

/// The most uv cells [`Pair::beyond_flat`] reads for one piece: a bound on the work, not a
/// tolerance (a corner's cells halve toward it about twenty times at a resolution of `1e-5`
/// on a part of size ten, a few cells a level).
const FLAT_CELLS: usize = 400;

/// A face read as its plane or cylinder ([`Pair::beyond_flat`]): how its normals lean, and
/// the face's normal and trim bounds ([`Pair::flat_bounds`]) once found.
type FlatRead = (Lean, OnceCell<Option<(Option<f64>, f64)>>);

/// The direction a face read at a smooth joint leans from ([`Pair::beyond_flat`]).
#[derive(Clone, Copy, Debug)]
enum Lean {
    /// A NURBS face read as its plane: the plane's unit normal, its surface's normals bounded
    /// against it over the whole face, and how far the whole face is proved off that plane
    /// where its pair is asked as two planes at an angle ([`crossing_planes`]).
    Plane(Vec3, Option<f64>),
    /// A face read as a cylinder (row PF2992): the radial direction at the shared corner,
    /// the surface's normals bounded against it cell by cell.
    Cylinder(scx_surface::Cylinder),
    /// A NURBS face asked as its ball ([`ball_section`]), or as the wall a ball crosses
    /// ([`ball_on_wall`]): it leans from no one direction, and is read only for where its net ends.
    Ball,
}

/// What a piece's points are scored against.
#[derive(Clone, Copy)]
enum Target {
    /// `min(sd_a, sd_b)`: a point of the intersection.
    Both,
    /// The `sd` of face `k` (0 for `a`, 1 for `b`): a point of the other face's boundary.
    Against(usize),
}

/// A span of a curve to score, and its pcurve where it is a face's boundary edge.
#[derive(Clone, Copy)]
struct Item<'a> {
    curve: &'a Curve,
    s0: f64,
    s1: f64,
    target: Target,
    uv: Option<&'a Curve2>,
    /// How far the true crossing's score may lie from the curve's: zero for an exact
    /// curve, three times its certificate for a traced branch (module doc).
    claim: f64,
    /// A traced branch's pcurves on the two faces and each one's residual against it.
    branch: Option<(&'a [Curve2; 2], [f64; 2])>,
    /// A traced crossing's tighter bound away from the nodes it ends at (row PF2491,
    /// [`Away`]): a piece whose box is clear of its balls claims three times that bound in
    /// place of `claim` ([`Item::claim_over`]).
    away: Option<Away>,
    /// A shared vertex this item's touch score is held below, with its radius, wider than
    /// [`kept`]'s where the item is tangent there to a face's rim ([`Pair::tangent_hold`]);
    /// none for the crossing. A second one where the item passes two vertices a fan holds
    /// ([`Pair::fan_hold`]).
    hold: [Option<(Point3, f64)>; 2],
}

impl<'a> Item<'a> {
    /// A span of an exact intersection curve, scored against both faces.
    const fn on(curve: &'a Curve, s0: f64, s1: f64) -> Self {
        Self {
            curve,
            s0,
            s1,
            target: Target::Both,
            uv: None,
            claim: 0.0,
            branch: None,
            away: None,
            hold: [None; 2],
        }
    }

    /// What a piece of this item with box `bx` claims (row PF2491): where the item's branch
    /// holds a tighter bound away from its nodes and the box is clear of every ball about
    /// them, three times that bound, for the same reason as the whole bound's three
    /// ([`claim_of`]: the true point within the bound of the piece's point, that point
    /// within it of each surface, so the feet differ by twice it and the scores by three
    /// times it); else the item's own claim.
    fn claim_over(&self, bx: &[Ivl; 3]) -> f64 {
        let [x, y, z] = bx;
        self.away
            .and_then(|a| a.outside(Point3::new(x.lo, y.lo, z.lo), Point3::new(x.hi, y.hi, z.hi)))
            .map_or(self.claim, |w| claim_of(w).min(self.claim))
    }
}

/// Where the short-cut in uv reads a piece of an item in a face's uv.
#[derive(Clone, Copy)]
enum Chart<'a> {
    /// The face is a plane: the feet of the piece's points, its box projected on the
    /// plane's frame.
    Plane(&'a Frame),
    /// Both faces lie on one surface in one parameterization: the piece's pcurve.
    Pcurve(&'a Curve2),
}

impl Chart<'_> {
    /// The uv cell holding the piece `[t0, t1]` of `curve` (of its pcurve on the one
    /// surface); `None` when it cannot be enclosed.
    fn cell(self, curve: &Curve, t0: f64, t1: f64) -> Option<Extent2d> {
        match self {
            Self::Plane(f) => {
                let [x, y, z] = boxed(curve.enclose_over(t0, t1));
                let o = f.origin();
                let d = [x - Ivl::from(o.x), y - Ivl::from(o.y), z - Ivl::from(o.z)];
                let dot = |a: Vec3| {
                    let [dx, dy, dz] = d;
                    dx * Ivl::from(a.x) + dy * Ivl::from(a.y) + dz * Ivl::from(a.z)
                };
                let (u, v) = (dot(f.x().as_vec()), dot(f.y().as_vec()));
                // The inverter's own rounding: a few ulps of the coordinates.
                let grow = 16.0
                    * f64::EPSILON
                    * [u.lo, u.hi, v.lo, v.hi, o.x, o.y, o.z]
                        .iter()
                        .fold(1.0, |m: f64, c| m.max(c.abs()));
                Extent2d::from_bounds(u.lo - grow, v.lo - grow, u.hi + grow, v.hi + grow)
            }
            Self::Pcurve(pc) => {
                let c = pc.enclose_over(t0, t1);
                Extent2d::from_bounds(c.x.lo, c.y.lo, c.x.hi, c.y.hi)
            }
        }
    }
}

/// A scored piece, in the search's heap by its upper bound.
struct Piece {
    upper: f64,
    /// What this piece claims ([`Item::claim_over`]).
    claim: f64,
    /// The lower end read at the piece's middle, its item's claim taken off.
    lower: f64,
    item: usize,
    s0: f64,
    s1: f64,
    /// The farther of the piece's one-sided distances to the boundary edge found nearest on
    /// each face ([`Pair::beside`]), where both were read: no point of the piece lies further
    /// than this from either face's boundary ([`Pair::futile`]).
    edges: Option<f64>,
    /// A branch leaving a recorded node whose signed bound clears the allowance
    /// at the middle with room to spare, but may need a shorter piece (#652).
    split_off_face: bool,
    /// Whether the middle scores as a crossing but is no point of both faces (module doc, "A
    /// witness on both faces"): never cut, it holds the pair open.
    unproved: bool,
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Piece {
    // The largest upper bound first; ties by item and start, the lowest first, so the
    // order is the same on every run.
    fn cmp(&self, other: &Self) -> Ordering {
        self.upper
            .total_cmp(&other.upper)
            .then_with(|| other.item.cmp(&self.item))
            .then_with(|| other.s0.total_cmp(&self.s0))
    }
}

/// How a search ended.
#[derive(Debug)]
enum Outcome {
    Clean,
    Over { witness: Point3, depth: Bracket },
    Open { depth: Bracket, why: Why },
}

/// Why a score could not be had.
#[derive(Clone, Copy, Debug)]
enum Halt {
    Exhausted,
    Cancelled,
    Enclosure,
}

impl From<BodyqError> for Halt {
    fn from(e: BodyqError) -> Self {
        match e {
            BodyqError::Exhausted { .. } => Self::Exhausted,
            BodyqError::Cancelled => Self::Cancelled,
            _ => Self::Enclosure,
        }
    }
}

/// Whether two planes, looking the same way or opposite ways, are proved to stand no further apart
/// anywhere in `over`, the box of the faces on them, than the rounding of its own size.
///
/// With `n` the cross product of a plane's axes and `o` its origin, `n . (x - o)` is `|n|` times
/// `x`'s distance from it. The two of these are compared at the box's middle, and their change from
/// there over the box is the difference of the two `n`: all enclosed, from the planes' numbers as
/// they stand. So neither where an origin is written on its plane, nor how far it or the box lies,
/// counts for the limit, and a turn is paid for from the origin it is about. Planes proved apart
/// throughout the box by less than the limit are not one either.
fn one_plane([a, b]: [&scx_surface::Plane; 2], over: &Extent3d) -> bool {
    let normal = |p: &scx_surface::Plane| {
        let [[ux, uy, uz], [vx, vy, vz]] =
            [*p.frame().x(), *p.frame().y()].map(|v| [v.x, v.y, v.z].map(Ivl::from));
        let minor = |a: Ivl, d: Ivl, b: Ivl, c: Ivl| a.mul_ulp(d).sub_ulp(b.mul_ulp(c));
        [
            minor(uy, vz, uz, vy),
            minor(uz, vx, ux, vz),
            minor(ux, vy, uy, vx),
        ]
    };
    let dot = |[nx, ny, nz]: [Ivl; 3], [x, y, z]: [Ivl; 3]| {
        nx.mul_ulp(x).add_ulp(ny.mul_ulp(y)).add_ulp(nz.mul_ulp(z))
    };
    let spread = |p: Point3, q: Point3| {
        [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(p, q)| Ivl::from(p).sub_ulp(Ivl::from(q)))
    };
    let (na, nb) = (normal(a), normal(b));
    // Either sense gives a true bound; the one they look along each other in gives the small one.
    let same = a.frame().z().as_vec().dot(b.frame().z().as_vec()) >= 0.0;
    let less = |x: Ivl, y: Ivl| if same { x.sub_ulp(y) } else { x.add_ulp(y) };
    let mid = over.mid();
    let [ha, hb] = [(a, na), (b, nb)].map(|(p, n)| dot(n, spread(mid, p.frame().origin())));
    let each = |[a, b, c]: [Ivl; 3], [d, e, f]: [Ivl; 3], g: &dyn Fn(Ivl, Ivl) -> Ivl| {
        [g(a, d), g(b, e), g(c, f)]
    };
    let turn = dot(
        each(na, nb, &less),
        each(spread(over.min(), mid), spread(over.max(), mid), &Ivl::hull),
    );
    let apart = less(ha, hb).add_ulp(turn);
    let long = |n: [Ivl; 3]| dot(n, n).sqrt_ulp().lo;
    // The box's size, from corner to corner: where it lies widens nothing.
    let size = (over.max() - over.min()).max_dimension();
    let limit = rounding_of_copies(size).mm() * long(na).min(long(nb));
    // Zero in the enclosure proves no identity: it is a veto, for planes the enclosure proves apart
    // are two however far the faces run along them.
    let known_apart = apart.lo > 0.0 || apart.hi < 0.0;
    apart.is_finite() && !known_apart && apart.mag() <= limit
}

/// The pair's faces, their boundaries and the inner searches' width.
struct Pair<'a> {
    body: &'a Brep,
    faces: [Face<'a>; 2],
    bounds: [Rc<Bounds<'a>>; 2],
    caps: [f64; 2],
    width: f64,
    allowed: f64,
    /// [`settles`] at the pair's largest claim.
    settles: f64,
    /// What every score is lifted by: zero for the crossing, twice the allowance for the
    /// touch (module doc), whose threshold `-allowed` is then the allowance.
    offset: f64,
    /// The shared vertices a touch's score is held below (with their radii, [`kept`]); none
    /// for the crossing.
    kept: Vec<(Point3, f64)>,
    /// The vertices both faces use ([`corners_in`]): no crossing point scores more than its
    /// distance from one plus its gap.
    corners: Vec<Corner>,
    /// How far the bands' dropped tube end runs reach from each corner (in the order of
    /// `corners`; none where nothing was traced): the least a ball there reaches, in the
    /// search as before the asks (row `PF1983`), so a branch the asks traced in a run is
    /// decided by the ball that sized its hole.
    runs: Vec<f64>,
    /// How far each laid shared edge's two trims lie from it (`band::Banded::trims`), which
    /// [`corner::local`] reads in place of the edge's recorded accuracy where smaller.
    trims: band::Trims,
    /// The largest claim of the pair's traced branches, the one [`corner::local`]'s ball is
    /// sized against.
    claim: f64,
    /// What the geometry at each corner proves ([`corner::local`]), found the first time a
    /// piece near one is not settled.
    locals: OnceCell<Vec<Local>>,
    /// Each NURBS face read as its plane (module doc, "Flat faces as their planes"): that
    /// plane's unit normal, and the face's normal and trim bounds ([`Self::flat_bounds`]),
    /// found the first time a piece asks ([`Self::beyond_flat`]). None for any other face.
    flat: [Option<FlatRead>; 2],
}

impl Pair<'_> {
    /// For two faces of one surface with the same edges round both: a point of the lower face
    /// inside the higher one, and its depth, where that is past the allowance. The two are then
    /// one region, laid on each other (row PF9165); `None` where they are its two sides, or no
    /// such point is proved.
    ///
    /// Only for the very same surface as numbers, or two planes proved no further apart over the
    /// faces than the rounding of the faces' own size ([`one_plane`]). Any other two surfaces within the allowance of
    /// each other may bound a sound body thinner than it, and stay undecided: a box 1e-6 mm high
    /// comes from a file as its floor and its lid, on the same four edges.
    fn laid(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<(Point3, Bracket)>, Halt> {
        let [a, b] = self.faces;
        let one = match (a.surface(), b.surface()) {
            (Surface::Plane(x), Surface::Plane(y)) => {
                let boxes = [a, b].map(Face::bounding_box);
                matches!(boxes, [Some(p), Some(q)] if one_plane([x, y], &p.union(q)))
            }
            (x, y) => x == y,
        };
        let Some(p) = one.then(|| a.inner_point()).flatten() else {
            return Ok(None);
        };
        let (on_a, _, _) = self.sd(0, p, budget, stop)?;
        let (on_b, _, _) = self.sd(1, p, budget, stop)?;
        let (lo, hi) = (on_a.lo.min(on_b.lo), on_a.hi.min(on_b.hi));
        Ok((lo > self.allowed)
            .then(|| Bracket::new(lo, hi))
            .flatten()
            .map(|depth| (p, depth)))
    }

    /// Whether every item is proved to score no more than the allowance in uv (see the
    /// module doc): its ends within the allowance of a boundary end of a face it is scored
    /// against cut off, and the rest in cells that lie outside such a face. `false` sends
    /// the pair to the search in space. One unit per end cut and per cell asked;
    /// [`Halt::Exhausted`] when the budget runs out.
    fn outside(&self, items: &[Item<'_>], budget: &mut Budget) -> Result<bool, Halt> {
        for it in items {
            // The faces whose `sd` bounds the item's score, and their charts.
            let scored: &[usize] = match it.target {
                Target::Both => &[0, 1],
                Target::Against(0) => &[0],
                Target::Against(_) => &[1],
            };
            // The allowance left once the item's claim is taken off it.
            let allowed = self.allowed - it.claim;
            if allowed < 0.0 {
                return Ok(false);
            }
            let mut charts: Vec<(Face<'_>, Chart<'_>)> = Vec::with_capacity(2);
            for &k in scored {
                let Some(&face) = self.faces.get(k) else {
                    return Ok(false);
                };
                let own = it
                    .branch
                    .and_then(|(pcs, r)| Some((pcs.get(k)?, *r.get(k)?)))
                    .filter(|&(_, r)| r <= allowed)
                    .map(|(pc, _)| pc);
                let chart = match (face.surface(), it.uv, own) {
                    (Surface::Plane(p), _, _) => Chart::Plane(p.frame()),
                    (s, Some(pc), _) if self.faces.iter().all(|f| f.surface() == s) => {
                        Chart::Pcurve(pc)
                    }
                    (_, _, Some(pc)) => Chart::Pcurve(pc),
                    _ => continue,
                };
                charts.push((face, chart));
            }
            if charts.is_empty() {
                return Ok(false);
            }
            // Each scored face's boundary ends: points of its boundary, from which no point
            // lies further inside it than from them ([`EndIndex::ends`]).
            let near: Vec<&Bounds<'_>> = scored
                .iter()
                .filter_map(|&k| self.bounds.get(k))
                .map(|bs| &**bs)
                .collect();
            let s0 = match Self::trim(it.curve, (it.s0, it.s1), true, &near, allowed, budget)? {
                Some(t) => t,
                None => it.s0,
            };
            let s1 = match Self::trim(it.curve, (s0, it.s1), false, &near, allowed, budget)? {
                Some(t) => t,
                None => it.s1,
            };
            if s0 >= s1 {
                continue;
            }
            let mut cells = vec![(s0, s1)];
            let mut asked = 0;
            while let Some((t0, t1)) = cells.pop() {
                if asked == UV_CELLS {
                    return Ok(false);
                }
                asked += 1;
                budget.charge(1).map_err(|_| Halt::Exhausted)?;
                let mut inside = true;
                let mut out = false;
                for (face, chart) in &charts {
                    let side = chart
                        .cell(it.curve, t0, t1)
                        .and_then(|cell| face.side_of_cell(cell));
                    match side {
                        Some(UvSide::Outside) => out = true,
                        Some(UvSide::Inside) => {}
                        Some(UvSide::Near) | None => inside = false,
                    }
                }
                if out {
                    continue;
                }
                let m = 0.5 * (t0 + t1);
                if inside || !(t0 < m && m < t1) {
                    return Ok(false);
                }
                cells.push((m, t1));
                cells.push((t0, m));
            }
        }
        Ok(true)
    }

    /// The end of `span` of `curve` at its start (`from_start`) or its end, when that end
    /// lies within the allowance of one of `ends`: the parameter that cuts off the longest
    /// end piece (halving from the whole span) every point of which lies within the
    /// allowance of that end, and so reaches no further into the face it bounds. One unit
    /// when an end is near. `allowed` is the allowance less the item's claim.
    fn trim(
        curve: &Curve,
        (s0, s1): (f64, f64),
        from_start: bool,
        ends: &[&Bounds<'_>],
        allowed: f64,
        budget: &mut Budget,
    ) -> Result<Option<f64>, Halt> {
        let t = if from_start { s0 } else { s1 };
        let p = boxed(curve.point_over(Ivl::new(t, t)));
        // The least far end, the first face's among equals, as one list read in order.
        let mut best: Option<(f64, &[Ivl; 3])> = None;
        for bs in ends {
            let bs = bs.endpoints();
            if let Some((d, i)) = bs.nearest_end(&p, allowed)
                && let Some(x) = bs.ends.get(i)
                && best.is_none_or(|(b, _)| d.total_cmp(&b).is_lt())
            {
                best = Some((d, x));
            }
        }
        let Some((_, x)) = best else {
            return Ok(None);
        };
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let mut h = s1 - s0;
        // A single witness beyond the end ball rejects all larger
        // dyadic trims. The speed at the endpoint merely predicts
        // a witness. Accepting any trim still requires the original
        // enclosure of its entire span, including all knot spans.
        if matches!(curve, Curve::Nurbs(_)) && allowed > 0. && h.is_normal() {
            let side = if from_start {
                Approach::Above
            } else {
                Approach::Below
            };
            let [d] = curve.jet::<1>(t, side).d;
            let ratio = h * d.length() / (4.0 * allowed);
            if ratio.is_finite() && ratio >= 4.0 {
                let skip = fmath::log2(ratio).floor().min(60.0) as i32;
                let step = h * fmath::powi(2., -skip);
                let witness = if from_start { s0 + step } else { s1 - step };
                if step.is_normal()
                    && s0 < witness
                    && witness < s1
                    && boxed(curve.point_over(Ivl::from(witness)))
                        .iter()
                        .zip(x)
                        .any(|(&u, &v)| u.is_finite() && v.is_finite() && (u - v).mig() > allowed)
                {
                    h = 0.5 * step;
                }
            }
        }
        while h > 0.0 {
            let (a, b) = if from_start {
                (s0, s0 + h)
            } else {
                (s1 - h, s1)
            };
            if a.partial_cmp(&b) != Some(Ordering::Less) {
                break;
            }
            if boxes_far(&boxed(curve.enclose_over(a, b)), x) <= allowed {
                return Ok(Some(if from_start { b } else { a }));
            }
            h *= 0.5;
        }
        Ok(None)
    }

    /// The signed distance from `p` to face `k`'s boundary, `p`'s distance from the face's
    /// surface, and the boundary edge found nearest where it may lie near enough to settle
    /// `p`'s piece ([`settles`]).
    fn sd(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>), Halt> {
        self.sd_foot(k, p, budget, stop)
            .map(|(signed, gap, beside, _)| (signed, gap, beside))
    }

    /// [`Self::sd`], and `p`'s foot on face `k`'s surface (in its uv box) with where it lies
    /// against the face.
    fn sd_foot(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>, FaceUv), Halt> {
        let Some(face) = self.faces.get(k) else {
            return Err(Halt::Enclosure);
        };
        let foot = face_uv(self.body, face.id(), p, budget, stop)?;
        let (signed, lo, nearest) = self.signed(k, p, foot.side, budget, stop)?;
        // `p` lies `lo` or more from every edge, so no edge that far settles its piece; with
        // its side decided and its foot this near, cutting does. Otherwise the edge is asked.
        let cut = matches!(foot.side, Some(UvSide::Inside | UvSide::Outside))
            && 2.0 * foot.gap.mm() <= self.allowed;
        let beside = nearest.filter(|_| !cut || lo <= self.settles);
        Ok((signed, foot.gap.mm(), beside, foot))
    }

    /// The distance from `x` to face `k`'s boundary edges, signed by `side` (where `x`'s foot
    /// lies against the face's region), its lower end unsigned, and the edge found nearest.
    fn signed(
        &self,
        k: usize,
        x: Point3,
        side: Option<UvSide>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>), Halt> {
        let p = x;
        let (Some(bounds), Some(&cap)) = (self.bounds.get(k), self.caps.get(k)) else {
            return Err(Halt::Enclosure);
        };
        let mut order: Vec<(f64, usize)> = bounds
            .iter()
            .enumerate()
            .map(|(i, b)| (box_lower(p, &b.bx), i))
            .collect();
        order.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut nearest = None;
        let (mut lo, mut hi) = if bounds.is_empty() {
            (cap, f64::INFINITY)
        } else {
            (f64::INFINITY, f64::INFINITY)
        };
        for (lb, i) in order {
            if lb >= hi {
                // Every edge left is at least `lb` away.
                lo = lo.min(lb);
                break;
            }
            let Some(b) = bounds.get(i) else {
                continue;
            };
            let r = match point_curve_gap(p, b.curve, &b.over, Aim::Width(self.width), budget, stop)
            {
                Ok(r) => r,
                Err(GapError::Undecided {
                    reached,
                    why: Short::Precision,
                }) => reached,
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                Err(_) => return Err(Halt::Enclosure),
            };
            lo = lo.min(r.lower().max(lb));
            if r.upper() < hi {
                hi = r.upper();
                nearest = Some(i);
            }
        }
        let signed = match side {
            // No boundary edge (every edge a seam or collapsed): the face is its whole
            // surface, and a foot on a seam is as deep as any.
            _ if bounds.is_empty() => Ivl::new(lo, hi),
            Some(UvSide::Inside) => Ivl::new(lo, hi),
            Some(UvSide::Outside) => Ivl::new(-hi, -lo),
            Some(UvSide::Near) | None => Ivl::new(-hi, hi),
        };
        Ok((signed, lo, nearest))
    }

    /// The depth of `p`'s foot in plane face `k` (module doc, "Coincident surfaces", row
    /// PF2399): the signed distance from the orthogonal projection `q` of `p` on the plane to
    /// the face's boundary, widened by `q`'s rounding. `None` where face `k` is not a plane.
    /// The projection is 1-Lipschitz, so the depth is as `sd` on the plane: the piece's bound
    /// adds its reach and no slack.
    fn foot_depth(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Ivl>, Halt> {
        let Some(face) = self.faces.get(k) else {
            return Err(Halt::Enclosure);
        };
        let Surface::Plane(plane) = face.surface() else {
            return Ok(None);
        };
        // The projection itself, not the foot clamped to the face's uv box.
        let scx_surface::Closest::One(foot) = plane.closest(p) else {
            return Err(Halt::Enclosure);
        };
        let o = plane.frame().origin();
        // `uv` is two dot products of `p - O`, `q` is `O` plus the frame's axes scaled by
        // them: each rounded by a few ulps of `|p - O| + |O|`.
        let e = 16.0 * f64::EPSILON * ((p - o).length() + o.to_vec().length());
        let (s, _, _) = self.signed(k, foot.point, face.contains_uv(foot.at), budget, stop)?;
        Ok(Some(Ivl::new(s.lo - e, s.hi + e)))
    }

    /// The score of `p` for `target`, the slack its Lipschitz bound needs, each scored
    /// face's boundary edge found nearest, as [`Self::sd`] gives it, and the upper end of
    /// the foot's depth where it is scored ([`Self::foot_depth`]), whose Lipschitz bound
    /// needs no slack.
    fn score(
        &self,
        p: Point3,
        target: Target,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Scored, Halt> {
        let mut foot = None;
        let mut sd = [None; 2];
        let (v, slack, near) = match target {
            Target::Both => {
                let (sa, ga, na) = self.sd(0, p, budget, stop)?;
                let (sb, gb, nb) = self.sd(1, p, budget, stop)?;
                sd = [Some(sa), Some(sb)];
                (
                    Ivl::new(sa.lo.min(sb.lo), sa.hi.min(sb.hi)),
                    2.0 * ga.max(gb),
                    [na, nb],
                )
            }
            Target::Against(k) => {
                let (mut s, g, n, on) = self.sd_foot(k, p, budget, stop)?;
                // Only a point within the allowance of face `k`'s surface is scored (module
                // doc, "Coincident surfaces", PF2399): `g`, the foot's distance, is at least
                // `p`'s from the surface, so within it `p` is proved scored; past it, nothing
                // is known below.
                // On a plane the point is scored by its foot's depth in the face too (module
                // doc, "Coincident surfaces", PF2399 slice 2): the least of the two.
                if self.offset == 0.0
                    && self.kept.is_empty()
                    && g > 0.0
                    && let Some(f) = self.foot_depth(k, p, budget, stop)?
                {
                    s = Ivl::new(s.lo.min(f.lo), s.hi.min(f.hi));
                    foot = Some(f.hi);
                } else if self.offset == 0.0 && self.kept.is_empty() && g > 0.0 {
                    // On a curved face the foot's depth only lowers the score's lower end
                    // (module doc, "Coincident surfaces", PF2547): the foot map is not
                    // 1-Lipschitz there, so the upper end, which the piece's bound grows
                    // from, stays `p`'s own `sd`, which is at least the least of the two.
                    // perf: one more boundary distance per point scored against a curved
                    // face of a coincident pair.
                    let (f, _, _) = self.signed(k, on.point, on.side, budget, stop)?;
                    s = Ivl::new(s.lo.min(f.lo), s.hi);
                }
                if self.offset == 0.0 && round_up_by(g) > self.allowed {
                    s = Ivl::new(f64::NEG_INFINITY, s.hi);
                }
                let mut near = [None; 2];
                if let Some(x) = near.get_mut(k) {
                    *x = n;
                }
                (s, 2.0 * g, near)
            }
        };
        Ok(Scored {
            v: self.lifted(p, v),
            slack,
            near,
            foot,
            sd,
        })
    }

    /// `v`, the score at `p`, held below `p`'s distance from each [`Self::kept`] vertex less
    /// its radius (1-Lipschitz, as the score is) and lifted by [`Self::offset`]: as it is for
    /// the crossing.
    #[inline]
    fn lifted(&self, p: Point3, v: Ivl) -> Ivl {
        if self.kept.is_empty() && self.offset == 0.0 {
            v
        } else {
            self.lifted_touch(p, v)
        }
    }

    /// [`Self::lifted`] for the touch, out of the crossing's way.
    #[cold]
    #[inline(never)]
    fn lifted_touch(&self, p: Point3, v: Ivl) -> Ivl {
        let (mut lo, mut hi) = (v.lo, v.hi);
        for &(q, r) in &self.kept {
            let d = (p - q).length();
            // Rounded both ways by a few ulps of the distance.
            let e = 8.0 * f64::EPSILON * (d + r);
            lo = lo.min(d - r - e);
            hi = hi.min(d - r + e);
        }
        Ivl::new(lo, hi) + Ivl::from(self.offset)
    }

    /// An upper bound on the score over the piece `[s0, s1]` of `curve`: no point of it
    /// lies further from face `k`'s boundary than from its edge `near[k]`, so the one-sided
    /// Hausdorff distance from the piece to that edge bounds `sd_k` over the piece. Where the
    /// piece runs beside an edge (a crossing at the allowance) this is the distance to the
    /// edge, not the piece's length; `INFINITY` where it cannot be had. The distance is asked
    /// against the allowance less `c`, the curve's own bound (a third of the item's claim),
    /// which the caller adds to it (module doc, row `PF3423`), and once where both faces'
    /// nearest is one edge. A distance decided past that allowance is asked against
    /// `claim - allowed` where that is the larger ([`Self::futile`] reads it there).
    #[allow(clippy::too_many_arguments)]
    fn beside(
        &self,
        curve: &Curve,
        (s0, s1): (f64, f64),
        near: [Option<usize>; 2],
        c: f64,
        claim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Option<f64>), Halt> {
        let Some(over) = Extent1d::new(s0, s1) else {
            return Ok((f64::INFINITY, None));
        };
        // Rounded down, so that a distance decided at or under `left`, with `c` added back and
        // rounded up by the caller (`up_sum`), stays within the allowance: `left + c` is at
        // most `allowed (1 - 8 eps)` to its own rounding, the caller's sum and product round
        // it up by at most 5 eps more, and `(1 - 8 eps)(1 + 5 eps) < 1`. Without that margin
        // the sum lands a few ulps past the allowance, at every cut of the piece alike, and
        // the search cuts it to the budget (row `PF3423`). A bound past the allowance settles
        // nothing at any distance.
        let left = (self.allowed * (1.0 - 8.0 * f64::EPSILON) - c) * (1.0 - 4.0 * f64::EPSILON);
        let allowance = if c > 0.0 && left > 0.0 {
            left
        } else {
            self.allowed
        };
        let aim = Aim::Decide {
            allowance,
            width: self.width,
        };
        // A claim past the allowance: the piece is set aside where its distance from the
        // edges is under `claim - allowed` ([`Self::futile`]), so a distance decided past
        // `allowance` is asked against that too.
        let aside = claim - self.allowed;
        let aim_aside = (aside > allowance).then_some(Aim::Decide {
            allowance: aside,
            width: self.width,
        });
        let mut best = f64::INFINITY;
        let mut asked = None;
        // Each face's distance read, for [`Self::futile`]: one edge both faces' nearest is
        // a boundary edge of both, so its distance holds for both.
        let mut each: [Option<f64>; 2] = [None; 2];
        for (k, n) in near.iter().enumerate() {
            let Some(b) = n.and_then(|i| self.bounds.get(k)?.get(i)) else {
                continue;
            };
            if asked.replace(b.edge) == Some(b.edge) {
                let prev = each.first().copied().flatten();
                if let Some(x) = each.get_mut(k) {
                    *x = prev;
                }
                continue;
            }
            // A circle's piece beside a circular edge: the closed-form bound the boolean
            // decides a circle along a circular edge by (`circle_gap`, PF1179), exact but for
            // its rounding, so two coplanar discs overlapping by the coincidence reach are read
            // as touching, as the boolean built them, where the search's bracket would still
            // straddle the allowance at its width. Within the allowance over the whole piece,
            // its angles inside the edge: the gap to the circle where the edge is the whole
            // circle, else the allowance itself. Otherwise the search below decides.
            if let (Curve::Circle(ca), Curve::Circle(cb)) = (curve, b.curve)
                && circle_on_arc(ca, over, cb, b.over, allowance)
            {
                let whole = b.over.max() - b.over.min() >= core::f64::consts::TAU;
                let d = if whole {
                    arc_gap(ca, over, cb)
                } else {
                    allowance
                };
                best = best.min(d);
                if let Some(x) = each.get_mut(k) {
                    *x = Some(d);
                }
                continue;
            }
            let first = curve_curve_gap(curve, &over, b.curve, &b.over, aim, budget, stop);
            let asked = match (first, aim_aside) {
                (Ok(r), Some(next)) if r.lower() > allowance => {
                    curve_curve_gap(curve, &over, b.curve, &b.over, next, budget, stop)
                }
                (first, _) => first,
            };
            match asked {
                Ok(r)
                | Err(GapError::Undecided {
                    reached: r,
                    why: Short::Precision,
                }) => {
                    best = best.min(r.upper());
                    if let Some(x) = each.get_mut(k) {
                        *x = Some(r.upper());
                    }
                }
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                // A refused gap leaves the pair open, as in `sd` (PF1227).
                Err(_) => return Err(Halt::Enclosure),
            }
        }
        let edges = match each {
            [Some(x), Some(y)] => Some(x.max(y)),
            _ => None,
        };
        Ok((best, edges))
    }

    /// Whether no point of the boundary piece `[s0, s1]` of item `it` (scored against face
    /// `k`, a NURBS face read as its plane) has its nearest point of face `k`'s surface inside
    /// the face (module doc, "Flat faces as their planes", continuing boundaries): the piece
    /// then scores nothing. `false` where that is not proved.
    ///
    /// The argument. Let `n` be the plane's unit normal, `S` the face's surface over its uv
    /// box and `t` the most angle between `S`'s normal line and `n` there
    /// (`Surface::normal_angle_over`). The nearest point `x` of `S` to a point `p` of the
    /// piece lies within `R` of it: the least, over the ends of the face's boundary edges, of
    /// the farthest point of the piece's box from the end, plus the largest lift of the
    /// face's trims from their edges (`gaps::trim_bound`; an end's trim point is a point of
    /// `S`). Where `x` lies inside the uv box, `p - x` is along `S`'s normal at `x`, so along
    /// any unit direction `d` across `n` (`|d . n|` carried for the rounding) `|d . (p - x)|`
    /// is at most `R (sin(t) + |d . n|)`. The uv box is cut into cells (at most
    /// [`FLAT_CELLS`]); a cell is cleared where its points are all farther than `R` from the
    /// piece's box, its range along `d` (`Surface::along`, certified) lies farther than that
    /// bound from the piece's (its hull points', `Curve::hull_points`) for `d` the direction
    /// from the shared corner nearest `p` toward `p` or the one across it in the plane, or it
    /// holds no point of the face (`Face::side_of_cell`). Where every cell is cleared, `x` is
    /// on the uv box's rim or outside the face: never inside it. Then `sd_k(p)`, at most the
    /// distance to `x`, is at most `p`'s distance from the surface, and a point scored at all
    /// lies within the allowance of the surface: it scores within the allowance, never a
    /// crossing, and no tie at the allowance is left to cut down to (a boundary that runs on
    /// past a shared corner along the face's own edge). Work: one unit per cell; the first
    /// time for the face, its normal angle (one unit per piece of it) and its uses' lifts
    /// (`gaps::lift`, its own work).
    ///
    /// A face read as a cylinder (row PF2992, [`Lean::Cylinder`]) is proved the same way
    /// with `n` the cylinder's radial direction at the corner and `t` bounded cell by cell
    /// (`Surface::normal_angle_over` over the cell): the bound on `|d . (p - x)|` holds for
    /// any unit `n` and the normals at `x` alone, so a cell's own bound clears it. A cell
    /// whose normals reach across `n` is not cleared by direction. Work: a normal angle per
    /// cell read, in place of the face's one.
    #[allow(clippy::too_many_arguments)]
    fn beyond_flat(
        &self,
        k: usize,
        it: &Item<'_>,
        (s0, s1): (f64, f64),
        p: Point3,
        bx: &[Ivl; 3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let (Some(Some((lean, cell))), Some(face), Some(bounds)) =
            (self.flat.get(k), self.faces.get(k), self.bounds.get(k))
        else {
            return Ok(false);
        };
        let Some(uv) = face.uv_box() else {
            return Ok(false);
        };
        let Some(at) = self
            .corners
            .iter()
            .map(|c| c.at)
            .min_by(|x, y| (p - *x).length().total_cmp(&(p - *y).length()))
        else {
            return Ok(false);
        };
        // A piece that reaches the corner holds points beside it in every direction, and one
        // that comes nearer the corner than its own width holds points whose nearest points
        // lie about as near the corner: its cells would be cut toward the corner to the
        // floats' precision. Such a piece is cut finer first.
        if box_lower(at, bx) <= 2.0 * box_far(p, bx) {
            return Ok(false);
        }
        // The direction the normals are bounded against: the plane's normal, or the
        // cylinder's radial direction at the corner.
        let n = match lean {
            Lean::Plane(n, _) => *n,
            Lean::Cylinder(c) => {
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                let v = at - o;
                let Some(r) = (v - z * v.dot(z)).normalized() else {
                    return Ok(false);
                };
                r.as_vec()
            }
            Lean::Ball => return Ok(false),
        };
        let u = p - at;
        let Some(w) = (u - n * u.dot(n)).normalized() else {
            return Ok(false);
        };
        let w = w.as_vec();
        let Some(w2) = n.cross(w).normalized() else {
            return Ok(false);
        };
        let w2 = w2.as_vec();
        let Some((pts, err)) = it.curve.hull_points(s0, s1) else {
            return Ok(false);
        };
        // The face's normal bound and its trims' lift, found once.
        let found = if let Some(x) = cell.get() {
            *x
        } else {
            let whole = matches!(lean, Lean::Plane(..)).then_some(n);
            let x = self.flat_bounds(*face, whole, uv, budget, stop)?;
            cell.set(x).ok();
            x
        };
        let Some((sin, lift)) = found else {
            return Ok(false);
        };
        let end = bounds
            .iter()
            .flat_map(|b| [(b.curve, b.over.min()), (b.curve, b.over.max())])
            .map(|(c, t)| boxes_far(bx, &boxed(c.point_over(Ivl::new(t, t)))))
            .fold(f64::INFINITY, f64::min);
        let r = (Ivl::from(end) + Ivl::from(lift)).hi;
        let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
        let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        // Each direction's range over the piece, and its lean along `n` (with the rounding):
        // a nearest point inside a cell may lie no farther from the piece along it than `r`
        // times the cell's normals' sine against `n` plus that lean. `sin` is a float's sine,
        // faithfully rounded: the whole face's for a plane, else each cell's own.
        let across = [w, w2].map(|d| {
            let di = iv(d);
            let spread = err * (d.x.abs() + d.y.abs() + d.z.abs());
            let (lo, hi) = pts
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let x = dot(di, iv(q.to_vec()));
                    (lo.min(x.lo - spread), hi.max(x.hi + spread))
                });
            let lean = Ivl::from(4.0 * f64::EPSILON) + Ivl::from(dot(di, iv(n)).mag());
            (d, lo, hi, lean)
        });
        let mut cells = vec![uv];
        let mut asked = 0;
        while let Some(c) = cells.pop() {
            spend(budget, stop)?;
            asked += 1;
            if asked > FLAT_CELLS {
                return Ok(false);
            }
            let Some(cb) = face.surface().box_over(c) else {
                return Ok(false);
            };
            let cbx = [
                Ivl::new(cb.min().x, cb.max().x),
                Ivl::new(cb.min().y, cb.max().y),
                Ivl::new(cb.min().z, cb.max().z),
            ];
            if boxes_lower(bx, &cbx) > r {
                continue;
            }
            // The cell's normals' sine against `n`: the face's, or the cell's own (none where
            // they reach across `n`: the cell is then not cleared by direction).
            let sin_c = match sin {
                Some(s) => Some(s),
                None => match face
                    .surface()
                    .normal_angle_over(c, n, &mut |_| false, budget, stop)
                {
                    Ok(Some([_, hi])) if hi < FRAC_PI_2 => Some(fmath::sin(hi)),
                    Ok(Some([lo, _])) if lo > FRAC_PI_2 => Some(fmath::sin(PI - lo)),
                    Err(SurfaceError::Exhausted(_)) => return Err(Halt::Exhausted),
                    Err(SurfaceError::Stopped) => return Err(Halt::Cancelled),
                    Ok(_) | Err(_) => None,
                },
            };
            let mut apart = false;
            if let Some(sin_c) = sin_c {
                for &(d, lo, hi, lean) in &across {
                    let reach = (Ivl::from(r) * (Ivl::from(sin_c) + lean)).hi;
                    let Some(along) = face.surface().range_along(d, c) else {
                        return Ok(false);
                    };
                    let gap = (Ivl::from(lo) - Ivl::from(along.hi))
                        .lo
                        .max((Ivl::from(along.lo) - Ivl::from(hi)).lo);
                    if gap > reach {
                        apart = true;
                        break;
                    }
                }
            }
            if apart || face.side_of_cell(c) == Some(UvSide::Outside) {
                continue;
            }
            let m = c.mid();
            let halves = |lo: f64, mid: f64, hi: f64| [(lo, mid), (mid, hi)];
            if !(c.x_min() < m.x && m.x < c.x_max() && c.y_min() < m.y && m.y < c.y_max()) {
                return Ok(false);
            }
            for (x0, x1) in halves(c.x_min(), m.x, c.x_max()) {
                for (y0, y1) in halves(c.y_min(), m.y, c.y_max()) {
                    if let Some(q) = Extent2d::from_bounds(x0, y0, x1, y1) {
                        cells.push(q);
                    }
                }
            }
        }
        Ok(true)
    }

    /// For a NURBS face read as its plane of unit normal `n` ([`Self::beyond_flat`]; every use
    /// a pcurve on a curve edge, [`read_as`]): a bound on the sine of the most angle between
    /// its surface's normal line and `n` over `uv`, and the largest certified lift of its
    /// uses' trims from their edges (`gaps::trim_bound`). With no `n` (a face read as a
    /// cylinder, bounded cell by cell), no sine, and the lift alone. `None` where either is
    /// not found: a normal across the plane's or not enclosed, or a lift not bounded.
    fn flat_bounds(
        &self,
        face: Face<'_>,
        n: Option<Vec3>,
        uv: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Option<f64>, f64)>, Halt> {
        let sin = match n.map(|n| {
            face.surface()
                .normal_angle_over(uv, n, &mut |_| false, budget, stop)
        }) {
            None => None,
            Some(Ok(Some([_, hi]))) if hi < FRAC_PI_2 => Some(fmath::sin(hi)),
            Some(Ok(Some([lo, _]))) if lo > FRAC_PI_2 => Some(fmath::sin(PI - lo)),
            Some(Err(SurfaceError::Exhausted(_))) => return Err(Halt::Exhausted),
            Some(Err(SurfaceError::Stopped)) => return Err(Halt::Cancelled),
            // No bound: a normal across the plane's, or none enclosed.
            Some(Ok(_) | Err(_)) => return Ok(None),
        };
        let zone = self.body.resolution().zone().mm();
        let mut lift = 0.0f64;
        for u in face.uses() {
            let Some(b) = crate::gaps::trim_bound(u, core::iter::empty(), zone) else {
                return Ok(None);
            };
            lift = lift.max(b);
        }
        Ok(Some((sin, lift)))
    }

    /// An upper bound on `sd_k` over the piece `[s0, s1]`, from a scored face `k`
    /// it lies wholly outside of (row PF1931, #655): `-L`, `L` a certified lower
    /// bound on the distance from every point of the piece to every boundary edge of the
    /// face. `None` where no scored face gives one.
    ///
    /// An intersection curve lies within `c` (a third of its claim) of both surfaces.
    /// A rim scored against the other face alone has no such certificate. For a circular
    /// rim we enclose its distance to that plane over the entire interval instead. Never
    /// use its own face to clear it. On a cylindrical wall an intersection circle within
    /// `c < radius` avoids the axis, so its radial projection is continuous, including
    /// across the seam. The piece is connected. On a plane the foot is the
    /// orthogonal projection, which moves continuously along the piece, and the face's
    /// boundary in uv is the pcurves, whose images lie within `acc` of the edges: the largest
    /// of the face's uses' allowances, which the gaps prove (`gaps::allowance`, row
    /// `PF2744`). A face with a collapsed edge's use or a point use gives no bound: that
    /// use's image lies near a vertex, not near a curve `L` reads ([`pcurves_on_curves`]).
    /// A foot that met a pcurve would put its point within `c + acc` of an edge;
    /// with `L > c + acc` no foot meets the boundary, so every foot lies on the side of the
    /// region the middle's foot does. Where that side is proved outside (the certified
    /// point-in-face test at the middle; undecided gives no bound), every point of the piece
    /// is outside the face, its `sd_k` is minus its distance from the boundary, at most `-L`.
    ///
    /// `L` per edge: for a line edge, the gap to the finite edge's box where it
    /// suffices. Otherwise the piece's hull points ([`Curve::hull_points`])
    /// projected on a direction `w` across the line, toward the piece's middle, in outward
    /// interval arithmetic. Any `x` lies at least `(w.(x - o) - |w.d| |x - o| / |d|) / |w|`
    /// from the line through `o` along `d` (the part of `w` along the line is at most
    /// `|w.d| / |d|`), the edge is part of that line, and the hull holds the piece, so the
    /// least over the hull points, less each point's rounding along `w`, bounds the piece.
    /// For any other edge, [`piece_apart`].
    ///
    /// A net asked as its plane ([`Lean::Plane`] with its distance `off` from it, row
    /// PF6386) is read the same on that plane, its pcurves' images `off` farther from it.
    fn outside_trim(
        &self,
        it: &Item<'_>,
        (s0, s1): (f64, f64),
        p: Point3,
        bx: &[Ivl; 3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let mut best: Option<f64> = None;
        let hull = OnceCell::new();
        for k in 0..2 {
            let (Some(face), Some(bounds)) = (self.faces.get(k), self.bounds.get(k)) else {
                continue;
            };
            let c = it.claim / 3.0;
            let (c, off) = match (it.target, face.surface(), self.flat.get(k)) {
                (Target::Both, Surface::Plane(_), _) => (c, 0.0),
                (Target::Both, _, Some(Some((Lean::Plane(_, Some(off)), _)))) => (c, *off),
                (Target::Both, Surface::Cylinder(wall), _)
                    if it.branch.is_none()
                        && matches!(it.curve, Curve::Circle(_))
                        && c < wall.radius().mm() =>
                {
                    (c, 0.0)
                }
                (Target::Against(other), Surface::Plane(plane), _)
                    if k == other && matches!(it.curve, Curve::Circle(_)) =>
                {
                    let Some(t) = Extent1d::new(s0, s1) else {
                        continue;
                    };
                    let n = plane.frame().z().as_vec();
                    let Some(range) =
                        scx_curve::circle_gap::conic_range(it.curve, t, plane.frame().origin(), n)
                    else {
                        continue;
                    };
                    // conic_range encloses the scalar product with the stored normal.
                    let [x, y, z] = [n.x, n.y, n.z].map(Ivl::from);
                    let height = range.holds / (x.square() + y.square() + z.square()).sqrt();
                    if !height.is_finite() {
                        continue;
                    }
                    (height.lo.abs().max(height.hi.abs()), 0.0)
                }
                _ => continue,
            };
            if bounds.is_empty() {
                continue;
            }
            // Each pcurve's image lies within its use's reach of its edge (`gaps` proves the
            // lift to it): the zone where no bound is recorded, never 0 (row `PF2744`). The
            // face's accuracy leaves out the uses an edge's record holds, so it is not read.
            // A collapsed edge's use, or a point use, has no curve in `bounds` its image lies
            // near, so such a face gives no bound here.
            let zone = self.body.resolution().zone().mm();
            let Some(acc) = trims_reach(*face, bounds, zone, budget, stop)? else {
                continue;
            };
            // The foot is worked out in the face's own frame, which may stand far off.
            let base = match face.surface() {
                Surface::Plane(s) => s.frame().origin().to_vec().max_dimension(),
                Surface::Cylinder(s) => s.frame().origin().to_vec().max_dimension(),
                _ => 0.0,
            };
            let round = 16.0 * f64::EPSILON * (base + p.to_vec().max_dimension());
            let need = (Ivl::from(c) + Ivl::from(acc) + Ivl::from(off) + Ivl::from(round)).hi;
            let mut least = f64::INFINITY;
            for b in bounds.iter() {
                spend(budget, stop)?;
                let l = piece_apart(it.curve, (s0, s1), b, bx, need, &hull, budget, stop)?;
                least = least.min(l);
                if least <= need {
                    break;
                }
            }
            if least <= need {
                continue;
            }
            let outside = face_uv(self.body, face.id(), p, budget, stop)?.side
                == Some(UvSide::Outside)
                || off > 0.0 && {
                    // Past a net's rim no side is told: farther from the whole net than the
                    // plane lies from both, the middle's foot on the plane is no point of it.
                    let far = (Ivl::from(c) + Ivl::from(off)).hi * (1.0 + 4.0 * f64::EPSILON);
                    let net = face.surface();
                    net.distance_floor(p, face.uv_box().as_ref(), far)
                        .is_some_and(|d| d > far)
                };
            if outside {
                best = Some(best.map_or(-least, |x: f64| x.min(-least)));
            }
        }
        Ok(best)
    }

    /// An upper bound on `sd_k` over the true crossing points near the piece `[s0, s1]` of a
    /// traced branch, from a face `k` its pcurve there lies wholly outside of: `-L + 2 r`,
    /// `L` a certified lower bound on the distance from every point of the piece to every
    /// boundary edge of the face, `r` the pcurve's residual; the caller adds the claim.
    /// `None` where no face gives one.
    ///
    /// The argument ([`Self::outside_trim`]'s, the branch's own pcurve in place of the
    /// plane's feet). The pcurve's image lies within `r` of the piece, and each boundary
    /// pcurve's within `acc` of its edge (the face's uses' largest allowance, which the gaps
    /// prove, row `PF2744`); a seam is no boundary of the face on its surface. With
    /// `L > r + acc` the pcurve's image meets no boundary of the face on its surface, so it
    /// lies on the side its middle does: decided by the middle's certified uv cell, inside
    /// the face's uv box. Where that side is outside, each image point `P` is outside the
    /// face, `sd_k(P) = -|P - edges| <= -(L - r)`, and a true crossing point within `c` of
    /// the piece lies within `r + c` of one, `sd` being 1-Lipschitz carrying the rest
    /// (module doc, "The short-cut in uv"). Only a piece whose middle's foot is decided
    /// outside the face and farther than `r + acc` from its edges asks. A face with a
    /// collapsed edge's use or a point use gives none ([`pcurves_on_curves`]).
    #[allow(clippy::too_many_arguments)]
    fn outside_by_pcurve(
        &self,
        it: &Item<'_>,
        (s0, s1): (f64, f64),
        m: f64,
        bx: &[Ivl; 3],
        sd: [Option<Ivl>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let (Target::Both, Some((pcs, rs))) = (it.target, it.branch) else {
            return Ok(None);
        };
        let zone = self.body.resolution().zone().mm();
        let mut best: Option<f64> = None;
        let hull = OnceCell::new();
        for (k, (pc, &r)) in pcs.iter().zip(rs.iter()).enumerate() {
            let (Some(face), Some(bounds), Some(Some(at))) =
                (self.faces.get(k), self.bounds.get(k), sd.get(k))
            else {
                continue;
            };
            if bounds.is_empty() {
                continue;
            }
            let Some(acc) = trims_reach(*face, bounds, zone, budget, stop)? else {
                continue;
            };
            let need = (Ivl::from(r) + Ivl::from(acc)).hi;
            // The middle's foot outside the face and farther than `need` from its edges:
            // `-at.lo` bounds that distance above, and `L` is at most it.
            if !(at.hi < 0.0 && -at.lo > need) {
                continue;
            }
            // The pcurve's uv cell at the piece's middle.
            let at_mid = pc.enclose_over(m, m);
            let mid = Extent2d::from_bounds(at_mid.x.lo, at_mid.y.lo, at_mid.x.hi, at_mid.y.hi);
            let (Some(uv), Some(mid)) = (face.uv_box(), mid) else {
                continue;
            };
            if !mid.is_contained_by(&uv, 0.0) || face.side_of_cell(mid) != Some(UvSide::Outside) {
                continue;
            }
            let mut least = f64::INFINITY;
            for b in bounds.iter() {
                let l = piece_apart(it.curve, (s0, s1), b, bx, need, &hull, budget, stop)?;
                least = least.min(l);
                if least <= need {
                    break;
                }
            }
            if least <= need {
                continue;
            }
            let off = (Ivl::from(2.0 * r) - Ivl::from(least)).hi;
            best = Some(best.map_or(off, |x: f64| x.min(off)));
        }
        Ok(best)
    }

    /// What the geometry at each shared corner proves (`corner`), found once; the proofs'
    /// work is charged to `budget` the once they run, and a corner whose proof `stop` or
    /// the budget cut short is open (row `PF3380`).
    #[cold]
    fn locals(&self, budget: &mut Budget, stop: &Stop) -> &[Local] {
        self.locals.get_or_init(|| {
            let (Some(ba), Some(bb)) = (self.bounds.first(), self.bounds.get(1)) else {
                return Vec::new();
            };
            self.corners
                .iter()
                .enumerate()
                .map(|(i, k)| {
                    corner::local(
                        &mut corner::KeptCorners::default(),
                        self.body,
                        self.faces,
                        self.faces.map(Face::surface),
                        [ba, bb],
                        k.vertex,
                        k.gap,
                        self.allowed,
                        self.claim,
                        self.runs.get(i).copied().unwrap_or(0.0),
                        &self.trims,
                        budget,
                        stop,
                    )
                })
                .collect()
        })
    }

    /// The corner a piece the search stopped on lies in the ball of, where the faces are
    /// tangent there and not separated (`corner`): the undecided pair's cause.
    fn tangent_corner(&self, items: &[Item<'_>], pc: &Piece) -> Option<VertexId> {
        let it = items.get(pc.item)?;
        let q = it.curve.enclose_over(pc.s0, pc.s1);
        let bx = [q.x, q.y, q.z];
        self.locals.get()?.iter().find_map(|l| match *l {
            Local::Tangent { vertex, at, r } if box_far(at, &bx) + pc.claim / 3.0 <= r => {
                Some(vertex)
            }
            _ => None,
        })
    }

    /// A piece the search would settle at the allowance that cutting may still decide.
    /// A part within a shared vertex's record is the vertex's. One within a ball where
    /// the faces meet only near the corner (`corner`) scores the inner bound.
    fn reaches_ball(&self, items: &[Item<'_>], pc: &Piece) -> bool {
        let Some(it) = items.get(pc.item) else {
            return false;
        };
        let q = it.curve.enclose_over(pc.s0, pc.s1);
        let bx = [q.x, q.y, q.z];
        let c = pc.claim / 3.0;
        // The record may extend past the node ball (#652). Even a piece already
        // claiming Away::within can have a child wholly inside the record. This
        // only chooses work: both children must pass the bounds in piece().
        if self.offset == 0.0
            && matches!(it.target, Target::Both)
            && it.away.is_some()
            && self
                .corners
                .iter()
                .any(|k| k.holds().is_some_and(|r| box_lower(k.at, &bx) + c < r))
        {
            return true;
        }
        self.locals.get().is_some_and(|ls| {
            ls.iter()
                .any(|l| matches!(*l, Local::Ball { at, r, .. } if box_lower(at, &bx) + c < r))
        })
    }

    /// The edge bound can settle the part of a crossing nearest the rim, and the
    /// signed score the part leaving the face. The whole can fail both bounds.
    /// Try one cut only, on the original span, when it is within the allowance
    /// of both boundaries and the curve bound fits but the full claim does not.
    /// The middle must stand a chance of settling by its signed score alone:
    /// `lower` already has the claim subtracted. This only chooses work. Both
    /// halves still need their own proofs and futile pieces are still set aside.
    fn leaves_rim(&self, items: &[Item<'_>], pc: &Piece) -> bool {
        self.offset == 0.0
            && pc.claim > self.allowed
            && pc.claim / 3.0 < self.allowed
            && pc.edges.is_some_and(|d| d <= self.allowed)
            && pc.lower.is_finite()
            && pc.lower + 2.0 * pc.claim < self.allowed
            && items.get(pc.item).is_some_and(|it| {
                matches!(it.target, Target::Both) && pc.s0 == it.s0 && pc.s1 == it.s1
            })
    }

    /// Whether piece `pc` of an item claiming `claim` is held at its own certificate's width
    /// (module doc, "A traced branch is a fitted curve", row PF2446): its curve's own bound
    /// `claim / 3` is past the allowance, its middle reads no depth (its lower end at most
    /// zero), and its upper end lies within the width its two ends, both read on it, leave,
    /// `NEAR allowed + 2 claim`.
    ///
    /// Distances to edges or corners plus `claim / 3` cannot settle such a piece.
    /// The caller checks for a shared corner's ball and for a branch off a face
    /// where the signed distance can still settle a shorter piece (#652). A plane's
    /// [`Self::outside_trim`] takes a distance off the claim too. The
    /// global rule holds it instead to the width the best lower end's piece leaves, which for
    /// a tight piece elsewhere (claim `2e-8` against this piece's `4.3e-3`, shell/26766's
    /// cylinder against the round's offset beside their tangent edge) the piece never meets:
    /// it ran to [`PIECES`], 275 s. The crossing only (no lift, no kept vertices).
    fn held(&self, pc: &Piece, claim: f64) -> bool {
        self.offset == 0.0
            && self.kept.is_empty()
            && claim / 3.0 > self.allowed
            && !self
                .faces
                .iter()
                .any(|f| matches!(f.surface(), Surface::Plane(_)))
            && pc.lower <= 0.0
            && pc.upper <= NEAR * self.allowed + 2.0 * claim
    }

    /// Whether no cut of piece `pc` can score its upper end at or under the allowance, nor
    /// its lower end past it (row PF2747), so cutting it can decide nothing: a crossing piece
    /// whose claim is past the allowance by more than the piece's distance from both faces'
    /// boundaries, away from every shared corner's reach (but for the edge distance's bound,
    /// below). The search sets such a piece aside
    /// uncut ([`Self::search`]); it holds the pair open, as a piece settled at the allowance.
    ///
    /// The argument. Let `H` be `pc`'s [`Piece::edges`]: every point of the piece's curve lies
    /// within `H` of an edge of each face, so its `sd` on either face is at least `-H` (`sd`
    /// is the distance to the face's boundary edges, signed by the side), and at most `H`.
    /// A cut's claim is at least `C`, the item's claim, or its claim away from the nodes
    /// where it has one ([`Item::claim_over`]), whichever is less. Each bound
    /// [`Self::piece`] takes on a cut is then past the allowance where `C - H` is:
    /// - the score's `v.hi + far + slack + claim`, `v.hi >= -H`, `far`, `slack >= 0`;
    /// - [`Self::beside`]'s distance plus `C / 3` (row `PF3423`) is the one bound not held
    ///   past the allowance by `C - H`: a cut lying within the allowance less `C / 3` of an
    ///   edge would settle by it. It is not read here. No lower bound on a cut's distance
    ///   from the edges is had before it is cut (a piece's box against an edge's is zero
    ///   wherever the boxes overlap, as a tilted rim's do), and cutting every such piece ran
    ///   the screws of `scx-boolean` `interference` to the budget. So a set-aside piece is
    ///   held open as before, where cutting it might settle it: a decision not taken, never
    ///   a wrong one;
    /// - [`Self::outside_trim`]'s `-L + claim`, `L` a lower bound on the cut's distance
    ///   from the plane face's boundary, at most `H`;
    /// - [`Self::outside_by_pcurve`]'s `-L + 2 r + claim`, the same `L` for any face, `r >= 0`;
    /// - a shared corner's `box_far + gap + c` (`c` a third of the claim), at least `pc`'s
    ///   box's nearest distance from the corner (the cut's points lie in it) plus `gap` plus
    ///   `C / 3`, checked past the allowance here;
    /// - a corner's recorded accuracy and a corner's ball (`corner`) apply only to a cut
    ///   within them, which no cut is where `pc`'s box's nearest distance plus `C / 3` is past
    ///   them, checked here.
    ///
    /// No other bound applies to a crossing item (`Target::Both`) with no hold, no kept
    /// vertex and no offset (the distance floor is a boundary item's). And a cut's lower end
    /// `v.lo - claim` is past the allowance only where its score is past `C + allowed`, more
    /// than `H`, which no point of the piece scores. So the cut's bracket straddles the
    /// allowance whatever its length: its certificate's width, not the piece's, holds it.
    fn futile(&self, items: &[Item<'_>], pc: &Piece, budget: &mut Budget, stop: &Stop) -> bool {
        let (Some(h), Some(it)) = (pc.edges, items.get(pc.item)) else {
            return false;
        };
        if self.offset != 0.0
            || !self.kept.is_empty()
            || !matches!(it.target, Target::Both)
            || it.hold.iter().any(Option::is_some)
        {
            return false;
        }
        let least = it
            .away
            .map_or(it.claim, |a| claim_of(a.within).min(it.claim));
        let past = |x: f64| x * (1.0 - 4.0 * f64::EPSILON) > self.allowed;
        if !past(least - h) {
            return false;
        }
        let q = it.curve.enclose_over(pc.s0, pc.s1);
        let bx = [q.x, q.y, q.z];
        if !bx.iter().all(|c| c.is_finite()) {
            return false;
        }
        let c = least / 3.0 * (1.0 - 4.0 * f64::EPSILON);
        let corners = self.corners.iter().all(|k| {
            let d = box_lower(k.at, &bx);
            past(d + k.gap + c)
                && k.holds()
                    .is_none_or(|r| (d + c) * (1.0 - 4.0 * f64::EPSILON) > r)
        });
        corners
            && self.locals(budget, stop).iter().all(|l| match *l {
                Local::Ball { at, r, .. } => {
                    (box_lower(at, &bx) + c) * (1.0 - 4.0 * f64::EPSILON) > r
                }
                _ => true,
            })
    }

    /// The claim needed for an upper bound on a crossing (#652). A true point
    /// whose fitted point lies in a node ball is at most the radius plus the
    /// branch's whole bound from its centre. Only the balls intersecting this
    /// piece's box need to be held. A ball about the other end cannot prevent
    /// the use of `Away` on a piece proved clear of it.
    fn crossing_claim(&self, it: &Item<'_>, whole: f64, bx: &[Ivl; 3]) -> f64 {
        let Some(away) = it.away else { return whole };
        let tight = claim_of(away.within);
        if self.offset == 0.0
            && matches!(it.target, Target::Both)
            && tight < whole
            && away.balls.iter().flatten().all(|&(at, radius)| {
                box_lower(at, bx) > radius.mm()
                    || self.corners.iter().any(|k| {
                        k.holds().is_some_and(|r| {
                            round_up_by(k.at.distance(at) + radius.mm() + it.claim / 3.0) <= r
                        })
                    })
            })
        {
            tight
        } else {
            whole
        }
    }

    /// The piece `[s0, s1]` of item `i`: its lower bound and witness, and its upper bound.
    fn piece(
        &self,
        items: &[Item<'_>],
        i: usize,
        s0: f64,
        s1: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Point3, Piece), Halt> {
        let Some(it) = items.get(i) else {
            return Err(Halt::Enclosure);
        };
        // The unit covers the midpoint and the hull box of `[s0, s1]` below: the box reads
        // every span the piece crosses, but the pieces of one halving level cross each span
        // once, so a curve of `n` spans adds about `n` reads a level, `n log n` in all, to the
        // units the pieces charge (PF1434).
        spend(budget, stop)?;
        let m = 0.5 * (s0 + s1);
        let p = it.curve.point(m);
        let Scored {
            v,
            slack,
            near,
            foot,
            sd,
        } = self.score(p, it.target, budget, stop)?;
        let v = it
            .hold
            .iter()
            .flatten()
            .fold(v, |v, &(at, r)| held_below(v, p, at, r, self.offset));
        let q = it.curve.enclose_over(s0, s1);
        let bx = [q.x, q.y, q.z];
        if !bx.iter().all(|c| c.is_finite()) {
            return Err(Halt::Enclosure);
        }
        // A traced branch's claim widens both bounds (module doc); zero on exact curves. A
        // piece clear of the balls about a crossing's nodes claims the branch's bound away
        // from them (row PF2491).
        let witness_claim = it.claim_over(&bx);
        let mut lower = v.lo - witness_claim;
        let claim = self.crossing_claim(it, witness_claim, &bx);
        let far = box_far(p, &bx);
        let mut upper = v.hi + far + slack;
        let mut unproved = false;
        // The foot's depth is 1-Lipschitz on its own (`foot_depth`), and the score is at
        // most it.
        if let Some(f) = foot {
            upper = upper.min(f + far);
        }
        upper += claim;
        // A piece near a vertex both faces use: no true crossing point scores more than its
        // distance from the vertex plus the corner's measured gap, and the true point lies within
        // the curve's own bound `c` (a third of its claim) of the piece's box (module doc,
        // "Shared corners", row PF1213).
        if self.offset == 0.0 {
            let c = claim / 3.0;
            for k in &self.corners {
                let at = (box_far(k.at, &bx) + k.gap + c) * (1.0 + 4.0 * f64::EPSILON);
                upper = upper.min(at);
            }
            // A piece whose true points all lie within a shared vertex's recorded accuracy
            // of its point (its box, grown by the curve's own bound `c`) meets the faces
            // where the vertex is: that is the vertex's, not a crossing, as a touch within a
            // vertex's reach is ([`kept`]; row PF2491: scx-local's replace records the node run
            // of a crossing pair tangent there in its accuracy). The recorded accuracy only,
            // never the zone's floor, which would take the whole allowance. So too within the
            // run a Boolean noted for these two walls, which is no accuracy ([`crossing_runs`]).
            if self
                .corners
                .iter()
                .filter_map(|k| Some((k.at, k.holds()?)))
                .any(|(at, r)| (box_far(at, &bx) + c) * (1.0 + 4.0 * f64::EPSILON) <= r)
            {
                upper = f64::NEG_INFINITY;
                lower = f64::NEG_INFINITY;
            }
            // So too the piece's point alone: within a shared vertex's recorded accuracy of
            // the vertex it is the vertex's and proves no crossing, though the piece is cut on
            // and its parts past the ball are scored as any (PF3367: the pair is no longer
            // read at the vertex's record, [`records_near_in`], so its point is held here).
            if lower > self.allowed
                && self
                    .corners
                    .iter()
                    .any(|k| k.holds_point(p, witness_claim / 3.0))
            {
                lower = f64::NEG_INFINITY;
            }
            // The witness itself (module doc, "A witness on both faces", row PF6943): `slack`
            // is twice its larger distance from the two surfaces.
            if lower > self.allowed
                && matches!(it.target, Target::Both)
                && 0.5 * slack > round_up_by(self.allowed + witness_claim)
            {
                lower = f64::NEG_INFINITY;
                unproved = true;
            }
            // Inside a ball where the faces are proved to meet only near the corner, every
            // true crossing point scores at most the inner disc's bound (`corner`).
            if upper > self.allowed && matches!(it.target, Target::Both) && claim > 0.0 {
                for l in self.locals(budget, stop) {
                    if let Local::Ball { at, r, inner } = *l
                        && box_far(at, &bx) + c <= r
                    {
                        upper = upper.min(inner);
                    }
                }
            }
        }
        // A touch's score is at most its distance from a vertex the faces share less the reach
        // held there, whatever its feet: read without the slack of a foot stopped at a net's
        // rim, which is as long as that distance itself (row PF6386).
        if self.offset != 0.0 {
            for &(at, r) in self.kept.iter().chain(it.hold.iter().flatten()) {
                let reach = (box_far(at, &bx) + claim / 3.0) * (1.0 + 4.0 * f64::EPSILON);
                upper = upper.min((Ivl::from(reach) + Ivl::from(self.offset) - Ivl::from(r)).hi);
            }
        }
        // A piece of the line of two flat faces asked as their planes ([`crossing_planes`], row
        // PF6386), or of the circle of a net asked as its ball ([`ball_section`], row PF7719), runs on past a net's rim, where a point's foot stops and tells no side. Its
        // true points lie within `c` of it: farther from the net than that and its own reach they
        // are none of the face's, and no crossing; by the allowance besides, no touch. Only such
        // a net: a branch traced on the net itself and off it has a false bound and proves
        // nothing (row PF6943).
        // perf: PF6386: a certified floor on each such piece still open whose foot is that far off.
        if upper > self.allowed && lower <= self.allowed && matches!(it.target, Target::Both) {
            let past = if self.offset == 0.0 {
                0.0
            } else {
                self.allowed
            };
            let want = (far + claim / 3.0 + past) * (1.0 + 16.0 * f64::EPSILON);
            let off = 0.5 * slack > want
                && self.faces.iter().zip(&self.flat).any(|(f, flat)| {
                    matches!(flat, Some((Lean::Plane(_, Some(_)) | Lean::Ball, _)))
                        && f.surface()
                            .distance_floor(p, f.uv_box().as_ref(), want)
                            .is_some_and(|d| d >= want)
                });
            if off {
                upper = f64::NEG_INFINITY;
                lower = f64::NEG_INFINITY;
                unproved = false;
            }
        }
        // A boundary piece wholly off face `k`'s surface by more than the allowance is not
        // scored (module doc, "Coincident surfaces", PF2399): its distance is at least the
        // surface's certified distance floor from the piece's middle (over the face's uv box)
        // less the box's reach from it.
        if self.offset == 0.0
            && upper > self.allowed
            && let Target::Against(k) = it.target
            && let Some(face) = self.faces.get(k)
        {
            let reach = box_far(p, &bx);
            let want = self.allowed + reach;
            if let Some(floor) = face
                .surface()
                .distance_floor(p, face.uv_box().as_ref(), want)
            {
                let d = floor - reach - 4.0 * f64::EPSILON * (floor.abs() + reach);
                if d > self.allowed {
                    upper = f64::NEG_INFINITY;
                }
            }
        }
        // A boundary piece beyond a flat face past a corner both faces use, where the face's
        // own boundary runs on (module doc, "Flat faces as their planes", continuing
        // boundaries): no point of it has its nearest point of the surface inside the face,
        // so it scores nothing.
        // perf: up to `FLAT_CELLS` cells (a box, two ranges and a side each) per such piece
        // still over the allowance, and once per face its normal angle and its trims' lifts;
        // for a face read as a cylinder (PF2992), a normal angle per cell read instead.
        if self.offset == 0.0
            && upper > self.allowed
            && let Target::Against(k) = it.target
            && self.beyond_flat(k, it, (s0, s1), p, &bx, budget, stop)?
        {
            upper = f64::NEG_INFINITY;
            lower = f64::NEG_INFINITY;
        }
        // Only a piece that would be cut asks the finer bound, and only below a finding.
        let mut edges = None;
        // The distance bounds the true points' scores within the curve's own bound `c` (a
        // third of the claim, rounded up by `claim_of`), not the claim (module doc, row
        // `PF3423`).
        if self.offset == 0.0 && upper > self.allowed && lower <= self.allowed {
            let c = claim / 3.0;
            let (beside, each) = self.beside(it.curve, (s0, s1), near, c, claim, budget, stop)?;
            upper = upper.min(up_sum(beside, c));
            edges = each;
        }
        // A piece wholly outside a scored face, apart from its boundary (row PF1931, #655).
        if self.offset == 0.0
            && upper > self.allowed
            && lower <= self.allowed
            && let Some(off) = self.outside_trim(it, (s0, s1), p, &bx, budget, stop)?
        {
            upper = upper.min(off + claim);
        }
        // A branch's piece wholly outside a face by its own pcurve, apart from its boundary,
        // where its middle's foot is decided outside that face.
        if self.offset == 0.0
            && upper > self.allowed
            && lower <= self.allowed
            && let Some(off) = self.outside_by_pcurve(it, (s0, s1), m, &bx, sd, budget, stop)?
        {
            upper = upper.min((Ivl::from(off) + Ivl::from(claim)).hi);
        }
        // Past a recorded node a branch can leave one face. Even where c is
        // too wide to settle by an edge, the signed bound above can settle by
        // shrinking far. Require at least the search width to gain, so this
        // cannot keep cutting a middle at the allowance. Only a choice of work.
        let split_off_face = upper > self.allowed
            && self.offset == 0.0
            && matches!(it.target, Target::Both)
            && v.hi + slack + claim + NEAR * self.allowed < self.allowed
            && it.away.is_some_and(|a| {
                a.balls.iter().flatten().any(|&(at, _)| {
                    self.corners
                        .iter()
                        .any(|k| k.holds().is_some_and(|r| k.at.distance(at) <= r))
                })
            });
        Ok((
            lower,
            p,
            Piece {
                split_off_face,
                upper,
                claim,
                lower,
                item: i,
                s0,
                s1,
                edges,
                unproved,
            },
        ))
    }

    /// The crossing's outcome over `items`. `branches` is given where an ask is unsettled
    /// (module doc, "Narrow asks across a crossing"): the first so many items are the curves the
    /// surfaces meet in, the others the boundaries scored for a shared piece. Then the curves
    /// alone are scored: a crossing they prove is found, at their own point and depth, and
    /// anything else leaves the pair open, for the curves' own reason where they are open and with
    /// no upper end, the unsettled place being unread. A boundary counts neither way there: inside the
    /// other face it may be beside a crossing and in none, and none inside says nothing of a
    /// curve the ask did not give.
    fn crossing(
        &self,
        items: &[Item<'_>],
        branches: Option<usize>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        let scored = branches.map_or(items, |n| items.get(..n).unwrap_or_default());
        let found = if scored.is_empty() {
            Outcome::Clean
        } else {
            self.verdict(scored, budget, stop)?
        };
        Ok(match found {
            Outcome::Clean if branches.is_some() => Outcome::Open {
                depth: whole(),
                why: Why::Precision,
            },
            Outcome::Open { depth, why } if branches.is_some() => Outcome::Open {
                depth: Bracket::new(depth.lower(), f64::INFINITY).unwrap_or_else(whole),
                why,
            },
            found => found,
        })
    }

    /// The crossing's verdict over `items`: the short-cut in uv first, the search in space
    /// where it does not settle every item. A halt outside the search leaves the pair open,
    /// `[0, inf)`.
    fn verdict(
        &self,
        items: &[Item<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let open = |why| {
            Ok(Outcome::Open {
                depth: whole(),
                why,
            })
        };
        match self.outside(items, budget) {
            Ok(true) => return Ok(Outcome::Clean),
            Ok(false) => {}
            Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
            Err(Halt::Exhausted) => return open(Why::Exhausted),
            Err(Halt::Enclosure) => return open(Why::Enclosure),
        }
        self.search(items, self.allowed, budget, stop)
    }

    /// Whether the shells touch (module doc): each of `points` scored alone (one unit each),
    /// then the search over `items`, every score lifted by [`Self::offset`]. A point whose
    /// bracket holds the threshold leaves the pair open when nothing else touches.
    /// The hold of a touch item that is a line or an ellipse tangent at a shared vertex to a
    /// circle bounding one plane face (row `PF2062`): the item within the circle's plane, its
    /// foot of the vertex within the vertex's radius `r_v` ([`kept`]), tangent to the circle
    /// there. A slid silhouette wall meets a disc's rim so (a plane wall in a line, a
    /// cylinder slid along its axis in its plane section, an ellipse), and the item stays
    /// within the allowance of the disc for about `sqrt(2 R' a)` from the vertex, past `r_v`,
    /// `R'` the radius of the relative curvature `1 / R - kappa` (`kappa` the item's at the
    /// vertex, towards the circle's centre; zero for a line): the contact is the vertex's,
    /// not a touch. The hold's radius is `r_v + sqrt(b (2R' + b))`, `b = 3 r_v`, plus
    /// `2 allowed` as [`kept`]'s.
    ///
    /// Inside the hold the item's distance from the circle's centre grows away from the
    /// vertex: for a line by its foot's geometry; for an ellipse it is proved
    /// ([`ConicAt::grows_from`]), so no second contact of the item lies within the hold.
    /// Past the hold the search scores the item as any other.
    ///
    /// Row PF3366: likewise an ellipse tangent at the vertex to a circle bounding a
    /// cylinder's wall, the circle the wall's section (a leaning cylinder's end rim resting
    /// on a plane at one point: the plane's section of the wall passes outside the rim by
    /// about `s^2 / (2 R')` along the plane, `1 / R'` the ellipse's curvature's share along
    /// the rim's normal). There the ellipse is proved to stay on the far side of the rim's
    /// plane over the hold ([`ConicAt::rises_from`]), off the wall's face. Row PF3457: and a
    /// conic (an ellipse, a hyperbola's branch or a parabola) beside a cone's wall whose
    /// section the circle is (the cone's radius at the circle's height the circle's): a
    /// frustum's end rim resting on a plane at one point, the plane's section of the wall
    /// leaving the rim's plane away from the face either side.
    ///
    /// Held only where that face, near the vertex, is the disc: every boundary edge of it
    /// ending at the vertex is an arc of that circle, every other one lies past the hold's
    /// radius (its box), and the item's points at that radius either side are outside the
    /// face. Any other item, an isolated point or a curved face's rim keeps [`kept`]'s
    /// radius, so a second touch near the vertex is still found. One unit per face edge
    /// boxed is not charged (the boxes are the bounds'); the side test asks [`Self::sd`].
    fn tangent_hold(
        &self,
        it: &Item<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, f64)>, Halt> {
        if !matches!(it.target, Target::Both) || it.claim > 0.0 {
            return Ok(None);
        }
        let plane = |f: &Face<'_>| matches!(f.surface(), Surface::Plane(_));
        // A line between two planes (PF2062 as first built), or an ellipse beside a plane.
        let line = match it.curve {
            Curve::Line(line) if self.faces.iter().all(plane) => {
                let Some(u) = line.direction().normalized() else {
                    return Ok(None);
                };
                Some((line.origin(), u.as_vec()))
            }
            Curve::Ellipse(_) | Curve::Hyperbola(_) | Curve::Parabola(_)
                if self.faces.iter().any(plane) =>
            {
                None
            }
            _ => return Ok(None),
        };
        for &(q, rv) in &self.kept {
            // The item's foot of the vertex and its unit tangent there; an ellipse's place.
            let (foot, u, bend) = match (line, it.curve) {
                (Some((o, u)), _) => (o + u * (q - o).dot(u), u, None),
                (None, curve) => {
                    let Some(at) = ConicAt::of(curve, q) else {
                        continue;
                    };
                    (at.p, at.u, Some(at))
                }
            };
            if (foot - q).length() > rv {
                continue;
            }
            for (k, bounds) in self.bounds.iter().enumerate() {
                // An ellipse's rim face is a disc, or a cylinder's wall (PF3366); a conic's a
                // cone's wall (PF3457). The wall as its axis (along `v`), its origin, and its
                // radius at `v = 0` and slope along the axis.
                let wall = match self.faces.get(k).map(|f| f.surface()) {
                    Some(Surface::Plane(_)) => None,
                    Some(Surface::Cylinder(w)) if bend.is_some() => Some((
                        w.frame().z().as_vec() * w.sense().sign(),
                        w.frame().origin(),
                        w.radius().mm(),
                        0.0,
                    )),
                    Some(Surface::Cone(w)) if bend.is_some() => Some((
                        w.frame().z().as_vec() * w.sense().sign(),
                        w.frame().origin(),
                        w.radius().mm(),
                        w.slope(),
                    )),
                    _ if bend.is_none() => None,
                    _ => continue,
                };
                let ends_at = |b: &Bound<'_>| {
                    [b.over.min(), b.over.max()]
                        .iter()
                        .any(|&t| (b.curve.point(t) - q).length() <= rv)
                };
                let mut circle = None;
                let mut fits = true;
                for b in bounds.iter().filter(|b| ends_at(b)) {
                    match (b.curve, circle) {
                        (Curve::Circle(c), None) => circle = Some(*c),
                        (Curve::Circle(c), Some(c0)) => {
                            let same = (c.frame().origin() - c0.frame().origin()).length() <= rv
                                && (c.radius().mm() - c0.radius().mm()).abs() <= rv;
                            fits &= same;
                        }
                        _ => fits = false,
                    }
                }
                let (true, Some(c)) = (fits, circle) else {
                    continue;
                };
                let (centre, n, big_r) =
                    (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
                // The relative curvature's radius: an ellipse bending towards the centre less
                // than the circle, or away from it.
                let rel = match (&bend, wall) {
                    (None, _) => big_r,
                    // On the wall the ellipse leaves the rim's plane at the vertex as its
                    // curvature's share along the plane's normal bends it (PF3366).
                    (Some(at), Some(_)) => {
                        let gap = at.kappa * at.normal.dot(n).abs();
                        if gap.is_nan() || gap <= 0.0 {
                            continue;
                        }
                        1.0 / gap
                    }
                    (Some(at), None) => {
                        let k = if at.normal.dot(centre - foot) > 0.0 {
                            at.kappa
                        } else {
                            -at.kappa
                        };
                        let gap = 1.0 / big_r - k;
                        if gap.is_nan() || gap <= 0.0 {
                            continue;
                        }
                        1.0 / gap
                    }
                };
                // In the circle's plane and tangent to it, each within `r_v`.
                let rho = (centre - foot - u * (centre - foot).dot(u)).length();
                let b = 3.0 * rv;
                let r = rv + (b * (2.0 * rel + b)).sqrt();
                if !r.is_finite()
                    || (foot - centre).dot(n).abs() > rv
                    || u.dot(n).abs() * r > rv
                    || (rho - big_r).abs() > rv
                {
                    continue;
                }
                // An ellipse lies in that plane, and its distance from the centre grows away
                // from the vertex over the whole hold. Beside a cylinder's wall whose rim's
                // section the circle is (axis along its normal through its centre, the same
                // radius), the ellipse stays on one side of the rim's plane over the whole
                // hold, the side its ends lie outside the face (below): an ellipse on the wall
                // past the rim's plane is off the face (PF3366).
                let held = match (&bend, wall) {
                    (None, _) => true,
                    (Some(at), None) => {
                        at.in_plane(centre, n, rv)
                            && at.grows_from(centre, rv, r + 2.0 * self.allowed)
                    }
                    (Some(at), Some((wz, wc, w_r, slope))) => {
                        let off = centre - wc;
                        let v_c = off.dot(wz);
                        wz.cross(n).length() * r <= rv
                            && (off - wz * v_c).length() <= rv
                            && (w_r + slope * v_c - big_r).abs() <= rv
                            && at.rises_from(centre, n, rv, r + 2.0 * self.allowed)
                    }
                };
                if !held {
                    continue;
                }
                // Nothing else of the face within the hold.
                if bounds
                    .iter()
                    .any(|e| !ends_at(e) && box_lower(q, &e.bx) <= r)
                {
                    continue;
                }
                // The face is the disc there: the item's points at the radius lie outside it.
                let mut outside = true;
                for side in [-1.0, 1.0] {
                    let p = match &bend {
                        None => foot + u * (side * r),
                        Some(at) => at.along(side * r),
                    };
                    let (sd, _, _) = self.sd(k, p, budget, stop)?;
                    outside &= sd.hi < 0.0;
                }
                if outside {
                    return Ok(Some((q, r + 2.0 * self.allowed)));
                }
            }
        }
        Ok(None)
    }

    fn touch(
        &self,
        items: &[Item<'_>],
        points: &[(Point3, f64)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        let open = |why| Outcome::Open {
            depth: whole(),
            why,
        };
        // Each item's tangent hold, if any (rows PF2062, PF2077 [`wedge`] and PF2206
        // [`fan`]); the points keep [`kept`]'s radii.
        let mut own = Vec::with_capacity(items.len());
        for it in items {
            let hold = match self
                .tangent_hold(it, budget, stop)
                .and_then(|h| match h {
                    Some(h) => Ok(Some(h)),
                    None => self.wedge_hold(it, budget, stop),
                })
                .and_then(|h| match h {
                    Some(h) => Ok([Some(h), None]),
                    None => self.fan_hold(it, budget, stop),
                }) {
                Ok(h) => h,
                Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
                Err(Halt::Exhausted) => return Ok(open(Why::Exhausted)),
                Err(Halt::Enclosure) => [None; 2],
            };
            own.push(Item { hold, ..*it });
        }
        let items = &own[..];
        let mut held = None;
        for &(p, claim) in points {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            if budget.charge(1).is_err() {
                return Ok(open(Why::Exhausted));
            }
            let v = match self.score(p, Target::Both, budget, stop) {
                Ok(s) => s.v,
                Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
                Err(Halt::Exhausted) => return Ok(open(Why::Exhausted)),
                Err(Halt::Enclosure) => {
                    held.get_or_insert(Why::Enclosure);
                    continue;
                }
            };
            if v.lo - claim > self.allowed {
                return Ok(Outcome::Over {
                    witness: p,
                    depth: whole(),
                });
            }
            if v.hi + claim > self.allowed {
                held.get_or_insert(Why::AtAllowance);
            }
        }
        let searched = if items.is_empty() {
            Outcome::Clean
        } else {
            self.search(items, self.allowed, budget, stop)?
        };
        Ok(match (searched, held) {
            (Outcome::Clean, Some(why)) => open(why),
            (o, _) => o,
        })
    }

    /// The largest score over `items`, against `allowed` (see the module doc).
    fn search(
        &self,
        items: &[Item<'_>],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        let mut heap = BinaryHeap::new();
        // The highest lower bound found, and its point.
        let mut best: Option<(f64, Point3)> = None;
        let floor = |b: Option<(f64, Point3)>| b.map_or(f64::NEG_INFINITY, |x| x.0);
        // The claim of the piece the best lower bound was read on.
        let mut best_claim = 0.0_f64;
        // The largest claim of a piece cut once past the width rule ([`Self::leaves_rim`]): its
        // halves settle at the width that held it whole. Without it a half whose certificate is
        // finer, away from the branch's nodes, reads the best lower end, and the other half,
        // meeting neither the allowance nor the narrower width, was cut to [`PIECES`].
        let mut cut_claim = 0.0_f64;
        let claim = |pc: &Piece| pc.claim;
        let bracket = |lo: f64, hi: f64| {
            let lo = lo.max(0.0);
            Bracket::new(lo, hi.max(lo)).unwrap_or_else(whole)
        };
        let halted = |h: Halt, lo: f64, hi: f64| match h {
            Halt::Cancelled => Err(CheckError::Cancelled),
            Halt::Exhausted => Ok(Outcome::Open {
                depth: bracket(lo, hi),
                why: Why::Exhausted,
            }),
            Halt::Enclosure => Ok(Outcome::Open {
                depth: bracket(lo, f64::INFINITY),
                why: Why::Enclosure,
            }),
        };
        for (i, it) in items.iter().enumerate() {
            match self.piece(items, i, it.s0, it.s1, budget, stop) {
                Ok((lo, p, pc)) => {
                    if lo > floor(best) {
                        best = Some((lo, p));
                        best_claim = pc.claim;
                    }
                    heap.push(pc);
                }
                Err(h) => return halted(h, floor(best), f64::INFINITY),
            }
        }
        // The highest piece set aside as [`Self::futile`]: never cut, it holds the pair open.
        let mut aside: Option<Piece> = None;
        loop {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            // The top of the bracket: the highest piece left to cut, or set aside. Only the
            // heap's top feeds the width rule and the hold below (gh-review-1): a piece set
            // aside is never cut, so settling on it while another item's piece above the
            // allowance is still being cut could hide that item's deep crossing (`Over`).
            let head = heap.peek();
            let top = head
                .map_or(f64::NEG_INFINITY, |p| p.upper)
                .max(aside.as_ref().map_or(f64::NEG_INFINITY, |a| a.upper));
            if let Some((lo, witness)) = best
                && lo > allowed
            {
                return Ok(Outcome::Over {
                    witness,
                    depth: bracket(lo, top),
                });
            }
            let lo = floor(best);
            if top <= allowed {
                return Ok(Outcome::Clean);
            }
            // Nothing left to cut is past the allowance, so nothing can raise a lower end past
            // it; a piece set aside holds the pair open ([`Self::futile`]), its upper end in
            // the bracket's top.
            if let Some(a) = aside.as_ref()
                && head.is_none_or(|pc| pc.upper <= allowed)
            {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: if a.unproved {
                        Why::Enclosure
                    } else {
                        self.tangent_corner(items, a)
                            .map_or(Why::AtAllowance, |vertex| Why::TangentCorner { vertex })
                    },
                });
            }
            // A piece held at a tangent corner the geometry there does not separate: the
            // corner is the cause (`corner`).
            let at_corner = |why| {
                head.and_then(|pc| self.tangent_corner(items, pc))
                    .map_or(why, |vertex| Why::TangentCorner { vertex })
            };
            // The width the certificates leave: the claims of the pieces the bracket's two
            // ends were read on (module doc, "A traced branch is a fitted curve"). Read on the
            // heap's top, which is past the allowance here.
            let head_top = head.map_or(f64::NEG_INFINITY, |p| p.upper);
            let near = NEAR * allowed + head.map_or(0.0, claim) + best_claim.max(cut_claim);
            if (head_top - lo.max(0.0) <= near || head.is_some_and(|pc| self.held(pc, claim(pc))))
                && !head.is_some_and(|pc| pc.split_off_face || self.reaches_ball(items, pc))
            {
                let Some(whole) = head.filter(|pc| self.leaves_rim(items, pc)) else {
                    return Ok(Outcome::Open {
                        depth: bracket(lo, top),
                        why: at_corner(Why::AtAllowance),
                    });
                };
                // perf: one cut, two pieces scored, for each item the width rule held whole.
                cut_claim = cut_claim.max(whole.claim);
            }
            if heap.len() >= PIECES {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: at_corner(Why::Exhausted),
                });
            }
            let Some(pc) = heap.pop() else {
                return Ok(Outcome::Clean);
            };
            // perf: a crossing piece whose certificate alone is wider than the allowance
            // past its edges' distance is not cut (row PF2747): its cuts all straddle the
            // allowance, and a tangent contact along a boss's top (`pf2747_a`) cut them with
            // an edge distance each for more than 20 minutes; set aside, the check takes 11 s.
            if pc.unproved || self.futile(items, &pc, budget, stop) {
                if aside.as_ref().is_none_or(|a| pc.upper > a.upper) {
                    aside = Some(pc);
                }
                continue;
            }
            let m = 0.5 * (pc.s0 + pc.s1);
            if !(pc.s0 < m && m < pc.s1) {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::Precision,
                });
            }
            for (s0, s1) in [(pc.s0, m), (m, pc.s1)] {
                match self.piece(items, pc.item, s0, s1, budget, stop) {
                    Ok((v, p, next)) => {
                        if v > floor(best) {
                            best = Some((v, p));
                            best_claim = next.claim;
                        }
                        heap.push(next);
                    }
                    Err(h) => return halted(h, floor(best), top),
                }
            }
        }
    }
}

/// `v` held below `p`'s distance from `at` less `r`, lifted by `offset`, as
/// [`Pair::lifted`] holds a score below a [`kept`] vertex (row `PF2062`).
fn held_below(v: Ivl, p: Point3, at: Point3, r: f64, offset: f64) -> Ivl {
    let d = (p - at).length();
    // Rounded both ways by a few ulps of the distance.
    let e = 8.0 * f64::EPSILON * (d + r);
    Ivl::new(v.lo.min(d - r - e + offset), v.hi.min(d - r + e + offset))
}

/// A point box as three intervals.
pub(crate) fn boxed(p: Point3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

/// An upper bound on the distance between any point of `a` and any point of `b`.
fn boxes_far(a: &[Ivl; 3], b: &[Ivl; 3]) -> f64 {
    let far = |x: Ivl, y: Ivl| (x.hi - y.lo).abs().max((y.hi - x.lo).abs());
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let [fx, fy, fz] = [far(*ax, *bx), far(*ay, *by), far(*az, *bz)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}

/// A lower bound on the distance from `p` to the box `bx`.
pub(crate) fn box_lower(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let gap = |c: f64, i: Ivl| (i.lo - c).max(c - i.hi).max(0.0);
    let [x, y, z] = bx;
    let [gx, gy, gz] = [gap(p.x, *x), gap(p.y, *y), gap(p.z, *z)];
    let d = (gx * gx + gy * gy + gz * gz).sqrt();
    d * (1.0 - 4.0 * f64::EPSILON)
}

/// A lower bound on the distance between any point of box `a` and any point of box `b`,
/// rounded down.
fn boxes_lower(a: &[Ivl; 3], b: &[Ivl; 3]) -> f64 {
    let gap = |x: Ivl, y: Ivl| (x.lo - y.hi).max(y.lo - x.hi).max(0.0);
    let [gx, gy, gz] = [0, 1, 2].map(|i| match (a.get(i), b.get(i)) {
        (Some(&x), Some(&y)) => gap(x, y),
        _ => 0.0,
    });
    let d = (gx * gx + gy * gy + gz * gz).sqrt();
    d * (1.0 - 4.0 * f64::EPSILON)
}

/// A certified lower bound on the distance from every point of the piece `[s0, s1]` of `curve`
/// (its box `bx`; its hull points, found once in `hull`) to the edge `b`, decided against
/// `need`: for a line edge, the box gap or the hull's distance from the line
/// ([`line_apart`]); for a circle's
/// piece against a circular edge, the closed form's least distance from the edge's whole
/// circle where it is the farther bound (row PF2921: a shank's section 1e-5 inside its hole's
/// rim, whose pieces' boxes reach across the rim all along it); else [`edge_apart`].
#[allow(clippy::too_many_arguments)]
fn piece_apart(
    curve: &Curve,
    (s0, s1): (f64, f64),
    b: &Bound<'_>,
    bx: &[Ivl; 3],
    need: f64,
    hull: &OnceCell<Option<(Vec<Point3>, f64)>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Halt> {
    let h = || hull.get_or_init(|| curve.hull_points(s0, s1)).as_ref();
    Ok(match (b.curve, curve) {
        (Curve::Line(line), _) => {
            // perf: the supporting line can run along the intersection
            // past the end of the edge. Test the finite edge's box first.
            let boxed = boxes_lower(bx, &b.bx);
            if boxed > need {
                boxed
            } else {
                h().map_or(0.0, |(pts, err)| line_apart(line, pts, *err))
            }
        }
        (Curve::Circle(cb), Curve::Circle(ca)) => {
            let boxed = boxes_lower(bx, &b.bx);
            match Extent1d::new(s0, s1) {
                Some(over) if boxed <= need => boxed.max(arc_apart(ca, over, cb)),
                _ => boxed,
            }
        }
        _ => edge_apart(b, h(), bx, need, budget, stop)?,
    })
}

/// A certified lower bound on the distance from every point of a piece (its box `bx` and its
/// hull points `hull`, each within its error of its exact point per coordinate) to the edge
/// `b`, decided against `need`: the edge is halved into stretches (at most
/// [`APART_STRETCHES`]); a stretch is bounded by its box's distance from `bx`, else by the
/// gap between the two hulls projected across the piece's chord toward it ([`hulls_apart`];
/// any two points differ by at least that along a unit direction), else halved
/// while it is the thicker of the two along that direction: once the piece is, only cutting
/// the piece narrows the gap. Both hulls flatten quadratically in their lengths, so a piece
/// at `d` from an edge of radius `R` is proved apart in pieces about `sqrt(8 d R)` long. At
/// or under `need` where no bound past it is found. One unit a stretch.
fn edge_apart(
    b: &Bound<'_>,
    hull: Option<&(Vec<Point3>, f64)>,
    bx: &[Ivl; 3],
    need: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Halt> {
    let boxed_gap = boxes_lower(bx, &b.bx);
    if boxed_gap > need {
        return Ok(boxed_gap);
    }
    let Some((pts, err)) = hull.filter(|(p, e)| !p.is_empty() && e.is_finite()) else {
        return Ok(boxed_gap);
    };
    let mut least = f64::INFINITY;
    let mut stretches = vec![(b.over.min(), b.over.max())];
    let mut read = 0;
    while let Some((t0, t1)) = stretches.pop() {
        spend(budget, stop)?;
        read += 1;
        if read > APART_STRETCHES {
            return Ok(0.0);
        }
        let sb = boxed(b.curve.enclose_over(t0, t1));
        let g = boxes_lower(bx, &sb);
        if g > need {
            least = least.min(g);
            continue;
        }
        let Some(Apart { gap, thick }) = b
            .curve
            .hull_points(t0, t1)
            .and_then(|(eh, ee)| hulls_apart(pts, *err, &eh, ee))
        else {
            return Ok(0.0);
        };
        if gap > need {
            least = least.min(gap);
            continue;
        }
        let tm = 0.5 * (t0 + t1);
        if thick[1] <= thick[0] || !(t0 < tm && tm < t1) {
            return Ok(0.0);
        }
        stretches.push((tm, t1));
        stretches.push((t0, tm));
    }
    Ok(least)
}

/// Two hulls along one unit direction ([`hulls_apart`]).
struct Apart {
    /// A certified lower bound on the distance between them; zero where none is proved.
    gap: f64,
    /// Each one's width along the direction.
    thick: [f64; 2],
}

/// The hulls of `a` and `b` (each point within `ea`, `eb` of its exact point per coordinate;
/// a curve's hull, its ends first and last) along the unit direction from `b`'s middle to
/// `a`'s across `a`'s chord: their ranges' gap and widths. Across the piece's own chord, its
/// width is its bulge alone, and a stretch's tilt against it narrows as the stretch is halved.
/// `None` where the direction is not had.
fn hulls_apart(a: &[Point3], ea: f64, b: &[Point3], eb: f64) -> Option<Apart> {
    let (Some(&a0), Some(&a1)) = (a.first(), a.last()) else {
        return None;
    };
    let middle = |ps: &[Point3]| {
        ps.iter().fold(Vec3::ZERO, |acc, q| acc + q.to_vec()) * (1.0 / ps.len() as f64)
    };
    let (m, t) = (middle(a) - middle(b), a1 - a0);
    // Across the chord in floating point: any direction is sound, the bound divides by its
    // length enclosed.
    let tt = t.dot(t);
    let w = if tt > 0.0 { m - t * (m.dot(t) / tt) } else { m };
    let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
    let dot = |x: [Ivl; 3], y: [Ivl; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let wi = iv(w);
    let wlen = dot(wi, wi).sqrt();
    if wlen.lo.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let l1 = w.x.abs() + w.y.abs() + w.z.abs();
    let range = |ps: &[Point3], e: f64| {
        let spread = e * l1;
        ps.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                let x = dot(wi, iv(q.to_vec()));
                (lo.min(x.lo - spread), hi.max(x.hi + spread))
            })
    };
    let ((alo, ahi), (blo, bhi)) = (range(a, ea), range(b, eb));
    let gap = (Ivl::from(alo) - Ivl::from(bhi)) / wlen;
    Some(Apart {
        gap: if gap.lo.is_finite() && gap.lo > 0.0 {
            gap.lo
        } else {
            0.0
        },
        thick: [ahi - alo, bhi - blo],
    })
}

/// A certified lower bound on the distance from every point of the hull of `pts` (each
/// within `err` of its exact point per coordinate) to the line `line` (module doc of
/// [`Pair::outside_trim`]); zero where none is proved.
fn line_apart(line: &scx_curve::Line, pts: &[Point3], err: f64) -> f64 {
    if pts.is_empty() || !err.is_finite() {
        return 0.0;
    }
    let (o, d) = (line.origin(), line.direction());
    let n = pts.len() as f64;
    let m = pts.iter().fold(Vec3::ZERO, |acc, q| acc + (*q - o)) * (1.0 / n);
    // Across the line toward the middle, in floating point; its part along the line is
    // bounded below in interval arithmetic, so `w` need not be exactly across.
    let w = m - d * (m.dot(d) / d.dot(d));
    let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (wi, di) = (iv(w), iv(d));
    let wlen = dot(wi, wi).sqrt();
    let dlen = dot(di, di).sqrt();
    if !(wlen.lo > 0.0 && dlen.lo > 0.0) {
        return 0.0;
    }
    let along = dot(wi, di).mag() / dlen.lo;
    let spread = err * (w.x.abs() + w.y.abs() + w.z.abs());
    let mut least = f64::INFINITY;
    for q in pts {
        let rel = [
            Ivl::from(q.x) - Ivl::from(o.x),
            Ivl::from(q.y) - Ivl::from(o.y),
            Ivl::from(q.z) - Ivl::from(o.z),
        ];
        let far = dot(rel, rel).sqrt().hi + 2.0 * err;
        let across = dot(wi, rel).lo - spread - (Ivl::from(along) * Ivl::from(far)).hi;
        least = least.min((Ivl::from(across) / wlen).lo);
    }
    if least.is_finite() && least > 0.0 {
        least * (1.0 - 4.0 * f64::EPSILON)
    } else {
        0.0
    }
}

/// An upper bound on the distance from `p` to any point of the box `bx`.
fn box_far(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let far = |c: f64, i: Ivl| (c - i.lo).abs().max((i.hi - c).abs());
    let [x, y, z] = bx;
    let [fx, fy, fz] = [far(p.x, *x), far(p.y, *y), far(p.z, *z)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}

/// `d + c` rounded up, for [`Pair::piece`]'s bound beside an edge: `d` itself where `c` is
/// zero (an exact curve), so the distance [`Pair::beside`] decides at the allowance is not
/// lifted past it by a rounding no sum made.
fn up_sum(d: f64, c: f64) -> f64 {
    if c > 0.0 {
        (d + c) * (1.0 + 4.0 * f64::EPSILON)
    } else {
        d
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_num::math::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::{Kind, generate};

    use super::*;

    /// Row PF7719: a ball a little past a coaxial wall meets it in two circles, each `h` from its
    /// centre: a contact at most where they are no more than the allowance apart. A wall and a ball of
    /// one radius on one axis touch.
    #[test]
    fn a_ball_hardly_past_a_wall_is_a_contact_by_the_width_of_what_they_share() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let forward = scx_num::frame::Sense::Forward;
        let ball = scx_surface::Sphere::new(frame, Length::from_mm(1.0), forward).unwrap();
        let allowed = 1e-5;
        for (h, touch) in [(0.0, true), (4.9e-6, true), (5.1e-6, false), (1e-3, false)] {
            let rho = Length::from_mm((1.0_f64 - h * h).sqrt());
            let wall = scx_surface::Cylinder::new(frame, rho, forward).unwrap();
            let meet = WallMeet::of(&wall, &ball, 0.0).unwrap();
            assert!(meet.high >= h * (1.0 - 1e-4) - 1e-7, "{h}: {meet:?}");
            assert!(meet.high <= h * (1.0 + 1e-4) + 1e-7, "{h}: {meet:?}");
            assert_eq!(meet.at_most_touch(allowed), touch, "{h}: {meet:?}");
        }
    }

    /// Row PF7719: every point of a cylinder within `off` of a sphere is within the bounds
    /// [`WallMeet`] states: its height, the cosine of the two normals, the cosine with the line
    /// between axis and centre, and how far the curve of the two is from it.
    #[test]
    fn a_walls_points_near_a_ball_are_within_the_bounds_stated() {
        for (rho, r, d) in [
            (5.0, 2.0, 5.0),
            (5.0, 2.0, 5.3),
            (3.0, 4.0, 2.0),
            (10.0, 1.0, 9.6),
            (2.0, 2.0, 1e-6),
        ] {
            for off in [0.0, 1e-6, 1e-2] {
                let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
                let wall = scx_surface::Cylinder::new(
                    frame,
                    Length::from_mm(rho),
                    scx_num::frame::Sense::Forward,
                )
                .unwrap();
                let c = Point3::new(d, 0.0, 1.5);
                let frame = Frame::new(c, Vec3::Z, Vec3::X).unwrap();
                let ball = scx_surface::Sphere::new(
                    frame,
                    Length::from_mm(r),
                    scx_num::frame::Sense::Forward,
                )
                .unwrap();
                let meet = WallMeet::of(&wall, &ball, off).unwrap();
                let slack = 1e-12;
                let mut met = 0;
                for i in 0..=2000 {
                    let u = core::f64::consts::TAU * f64::from(i) / 2000.0;
                    let normal = Vec3::new(fmath::cos(u), fmath::sin(u), 0.0);
                    let foot = Point3::ORIGIN + normal * rho;
                    let across = Vec3::new(foot.x - c.x, foot.y - c.y, 0.0);
                    // The heights where the wall's line is `r + e` from the centre.
                    let height = |e: f64| {
                        let left = (r + e) * (r + e) - across.dot(across);
                        (left >= 0.0).then(|| left.sqrt())
                    };
                    for e in [-off, -0.5 * off, 0.0, 0.5 * off, off] {
                        let Some(z) = height(e) else { continue };
                        met += 1;
                        let q = (across + Vec3::Z * z) / (r + e);
                        let cosine = q.dot(normal).abs();
                        assert!(z <= meet.high + slack, "{rho} {r} {d} {off}: {z} {meet:?}");
                        let sine = (1.0 - cosine * cosine).max(0.0).sqrt();
                        assert!(
                            sine + slack >= meet.sine,
                            "{rho} {r} {d} {off}: {sine} {meet:?}"
                        );
                        assert!(
                            q.x.abs() <= meet.along + slack,
                            "{rho} {r} {d} {off}: {meet:?}"
                        );
                        if off > 0.0 && e.abs() == off && meet.sine > 0.0 {
                            // The curve near it, by the angle and by the height.
                            let near = (-200..=200).filter_map(|k| {
                                let part = f64::from(k) / 100.0 * meet.step;
                                let turned = u + part / rho;
                                let (x, y) = (rho * fmath::cos(turned), rho * fmath::sin(turned));
                                let left = r * r - (x - d) * (x - d) - y * y;
                                (left >= 0.0).then(|| Point3::new(x, y, c.z + left.sqrt()))
                            });
                            let level = (-200..=200).filter_map(|k| {
                                let z = z + f64::from(k) / 100.0 * meet.step;
                                let x = (rho * rho + d * d + z * z - r * r) / (2.0 * d);
                                let y = rho * rho - x * x;
                                (y >= 0.0)
                                    .then(|| Point3::new(x, y.sqrt().copysign(foot.y), c.z + z))
                            });
                            let at = foot + Vec3::Z * (c.z + z);
                            let least = near
                                .chain(level)
                                .map(|p| (p - at).length())
                                .fold(f64::INFINITY, f64::min);
                            assert!(
                                least <= 1.05 * meet.step,
                                "{rho} {r} {d} {off}: {least} {meet:?}"
                            );
                        }
                    }
                }
                assert!(met > 100, "{rho} {r} {d} {off}: {met}");
            }
        }
    }

    #[test]
    fn lazy_endpoints_are_the_same_enclosures_in_the_same_order() {
        for kind in Kind::ALL {
            let draft = generate(kind, 0, 3).unwrap().draft;
            let (body, _) = draft.finish(&Document::default()).unwrap();
            for f in body.faces() {
                let b = bounds(f).unwrap();
                assert!(b.endpoints.get().is_none());
                let mut expected = Vec::new();
                for bound in b.iter() {
                    for t in [bound.over.min(), bound.over.max()] {
                        expected.push(boxed(bound.curve.point_over(Ivl::new(t, t))));
                    }
                }
                let index = b.endpoints();
                assert!(core::ptr::eq(index, b.endpoints()));
                assert_eq!(index.ends, expected, "{kind:?} {:?}", f.id());
                assert_eq!(index.by_x.len(), expected.len());
            }
        }
    }

    #[test]
    fn local_box_queries_match_filtering_the_whole_set() {
        for kind in [
            Kind::Block,
            Kind::Prism,
            Kind::Cylinder,
            Kind::Cone,
            Kind::Torus,
        ] {
            let draft = generate(kind, 0, 3).map(|g| g.draft);
            let Some((body, _)) = draft.ok().and_then(|d| d.finish(&Document::default()).ok())
            else {
                panic!("a {kind:?} is made")
            };
            let all = pairs(&body);
            for f in body.faces() {
                let one = f.id();
                let expected: Vec<_> = all
                    .iter()
                    .copied()
                    .filter(|&(a, b)| a == one || b == one)
                    .collect();
                assert_eq!(pairs_at(&body, std::iter::once(f)), expected);
            }
            let even = |id: FaceId| id.index().is_multiple_of(2);
            let selected = body.faces().filter(|f| even(f.id()));
            let expected: Vec<_> = all
                .into_iter()
                .filter(|&(a, b)| even(a) || even(b))
                .collect();
            assert_eq!(pairs_at(&body, selected), expected);
        }
    }

    /// Row PF2838: a NURBS face that closes exactly across one axis (a cylinder's whole turn
    /// as a NURBS image, its end rows one row bit for bit) is asked on its periodic cover: the
    /// same points over its domain, and past an end the points at the other end. Half a turn
    /// does not close and is asked as it is.
    #[test]
    fn the_nearest_end_is_read_from_its_window_as_from_every_end() {
        // A grid of point boxes, some repeated, read by `trim` before the index (row PF4464):
        // every end measured, the first least far within the allowance kept.
        let mut seed = 0x2545_f491_u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((seed >> 33) % 64) as f64 * 0.25
        };
        let mut ends: Vec<[Ivl; 3]> = (0..400)
            .map(|_| {
                let (x, y, z) = (next(), next(), next());
                [Ivl::new(x, x), Ivl::new(y, y), Ivl::new(z, z + 0.01)]
            })
            .collect();
        ends.extend(ends.clone().into_iter().take(40));
        let bs = EndIndex::new(ends.clone());
        for _ in 0..300 {
            let (x, y, z) = (next(), next(), next());
            let p = [Ivl::new(x, x + 0.1), Ivl::new(y, y), Ivl::new(z, z)];
            for allowed in [0.0, 0.3, 1.0, 4.0, 40.0, f64::INFINITY] {
                let every = ends
                    .iter()
                    .enumerate()
                    .map(|(i, e)| (boxes_far(&p, e), i))
                    .filter(|&(d, _)| d <= allowed)
                    .min_by(|a, b| a.0.total_cmp(&b.0));
                assert_eq!(bs.nearest_end(&p, allowed), every, "{p:?} {allowed}");
            }
        }
    }

    #[test]
    fn an_exactly_closed_nurbs_face_is_asked_on_its_periodic_cover() {
        use scx_num::frame::Sense;
        let Ok(cylinder) =
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward)
        else {
            panic!("cylinder")
        };
        let cylinder = Surface::Cylinder(cylinder);
        let Some(turn) = cylinder.domain().u.period() else {
            panic!("period")
        };
        let image = |end: f64| {
            let over = Extent2d::from_bounds(0.0, 0.0, end, 3.0).unwrap_or_else(|| panic!("box"));
            Surface::Nurbs(Arc::new(
                cylinder.to_nurbs(&over).unwrap_or_else(|_| panic!("image")),
            ))
        };
        let ring = image(turn);
        let (asked, pad) = as_asked(&ring);
        assert!(matches!(asked, Cow::Owned(_)) && pad == 0.0);
        assert_eq!(asked.domain().u.period(), Some(turn));
        assert_eq!(ring.domain().u.period(), None);
        for i in 0..=8 {
            let u = turn * f64::from(i) / 8.0;
            let uv = Point2::new(u, 1.5);
            assert_eq!(asked.point(uv), ring.point(uv), "u {u}");
        }
        for u in [0.25, 1.0, 2.0] {
            let past = asked.point(Point2::new(turn + u, 1.5));
            let home = ring.point(Point2::new(u, 1.5));
            assert!((past - home).length() < 1e-12, "u {u}");
        }
        let half = image(0.5 * turn);
        assert!(matches!(as_asked(&half).0, Cow::Borrowed(_)));
    }

    /// Ruling 12-08 PF2329 S2 (c): a point inside a slanted face's axis box but away from its
    /// plane is not within reach of it. A unit block turned 45 degrees about z: for each side
    /// face, a corner of its axis box's middle section lies `d` (0.5 here) from its plane, so it is proved
    /// apart at a reach a tenth under `d` and may reach at one a tenth past it.
    #[test]
    fn a_point_in_a_slanted_faces_box_is_not_near_it() {
        let doc = Document::default();
        let Some(frame) = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 1.0, 0.0),
        ) else {
            panic!("frame")
        };
        let Ok(made) = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let zone = made.body.resolution().zone().mm();
        let mut slanted = 0;
        for f in made.body.faces() {
            let pts: Vec<Point3> = f
                .uses()
                .filter_map(|u| {
                    made.body
                        .vertex(u.edge().ends()[0])
                        .map(scx_brep::Vertex::point)
                })
                .collect();
            let (Some(&o), Some(bx)) = (pts.first(), f.bounding_box()) else {
                panic!("face")
            };
            let Some(n) = pts
                .iter()
                .flat_map(|&p| pts.iter().map(move |&q| (p - o).cross(q - o)))
                .max_by(|x, y| x.length().total_cmp(&y.length()))
                .and_then(Vec3::normalized)
            else {
                panic!("normal")
            };
            if n.z.abs() > 0.5 || n.x.abs() > 0.99 || n.y.abs() > 0.99 {
                continue;
            }
            slanted += 1;
            // The corner of the box's middle section farthest from the plane.
            let z = bx.mid().z;
            let Some((c, d)) = [
                (bx.x_min(), bx.y_min()),
                (bx.x_min(), bx.y_max()),
                (bx.x_max(), bx.y_min()),
                (bx.x_max(), bx.y_max()),
            ]
            .map(|(x, y)| {
                let c = Point3::new(x, y, z);
                (c, (c - o).dot(*n).abs())
            })
            .into_iter()
            .max_by(|x, y| x.1.total_cmp(&y.1)) else {
                panic!("corner")
            };
            assert!(d > 0.4, "{}: {d}", f.id());
            assert!(!within_surface(f, c, 0.9 * d, zone), "{}: apart", f.id());
            assert!(within_surface(f, c, 1.1 * d, zone), "{}: near", f.id());
        }
        assert_eq!(slanted, 4, "four slanted sides");
    }

    /// Row PF8806: a point 0.01 off a cylinder and off a torus is near at twice that and apart at half
    /// of it, over a box of any number of turns that holds the place, and not near over one that does not:
    /// just under a turn, a turn, just over it, two (where a cell's ends and its middle are one point)
    /// and more, in either direction of the torus and in both. Each is told in few cells. The bodies'
    /// frames are turned off the axes, as the cylinder's was under the coil.
    #[test]
    fn a_point_beside_a_face_that_winds_on_is_told_in_few_cells() {
        let zone = 1e-5;
        let mm = Length::from_mm;
        let Some(frame) = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(fmath::cos(0.6131), fmath::sin(0.6131), 0.0),
        ) else {
            panic!("frame")
        };
        let (Ok(cylinder), Ok(torus)) = (
            scx_surface::Cylinder::new(frame, mm(19.0), scx_num::frame::Sense::Forward),
            scx_surface::Torus::new(frame, mm(19.0), mm(4.0), scx_num::frame::Sense::Forward),
        ) else {
            panic!("surfaces")
        };
        let turns = [
            0.75,
            1.0 - 1e-9,
            1.0,
            1.0 + 1e-9,
            1.25,
            2.0 - 1e-9,
            2.0,
            2.0 + 1e-9,
            4.0,
            7.7,
        ];
        // the place, a part of a period on from the box's start, and the boxes too short to hold it
        let (place, short) = (0.6, [0.1, 0.5]);
        for (surface, both) in [
            (Surface::Cylinder(cylinder), false),
            (Surface::Torus(torus), true),
        ] {
            let d = surface.domain();
            let Some(pu) = d.u.period() else {
                panic!("no turn")
            };
            let pv = d.v.period();
            assert_eq!(pv.is_some(), both);
            for start in [0.0, -1.3, 2.4] {
                let u0 = start * pu;
                // the cylinder's other direction runs over the coil's 60
                let (v0, high) = pv.map_or((-15.0, 60.0), |p| (start * p, p));
                let at = Point2::new(u0 + place * pu, v0 + place * high);
                let (foot, n) = (surface.point(at), surface.normal(at, [Approach::Above; 2]));
                let Some(n) = n else { panic!("normal") };
                let p = foot + n.as_vec() * 0.01;
                let up: &[f64] = if both { &turns } else { &[1.0] };
                for &tu in &turns {
                    for &tv in up {
                        let Some(uv) = Extent2d::from_bounds(u0, v0, u0 + tu * pu, v0 + tv * high)
                        else {
                            panic!("box")
                        };
                        let (near, a) = near_over(&surface, uv, p, 0.02, zone);
                        let (far, b) = near_over(&surface, uv, p, 0.005, zone);
                        assert!(near && !far, "{start} {tu} {tv}: {near} {far}");
                        assert!(a.max(b) < 2000, "{start} {tu} {tv}: {a} {b}");
                    }
                }
                for tu in short {
                    let Some(uv) = Extent2d::from_bounds(u0, v0, u0 + tu * pu, v0 + high) else {
                        panic!("box")
                    };
                    assert!(!near_over(&surface, uv, p, 0.02, zone).0, "{start} {tu}");
                }
            }
        }
    }

    /// PF4060: a point off the middle of a sliver face (a slab 1e-4 thick, 50 mm wide, turned
    /// off the axes) is decided by cells cut along the sliver only. Cut in four, the cells'
    /// axis boxes stayed near the point until they were under the zone, and the cells across
    /// the width doubled every level: 2.4 s at 5 mm wide, minutes at 50. Three zones off, it
    /// is apart at a reach of one and a half and near at one of four.
    #[test]
    fn a_point_off_a_sliver_face_is_decided_along_it() {
        let doc = Document::default();
        let Some(frame) = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(2.0, -1.0, 0.0),
        ) else {
            panic!("frame")
        };
        let size = [50.0, 1e-4, 50.0].map(Length::from_mm);
        let Ok(made) = scx_testkit::bodies::made::block(&frame, size, &doc) else {
            panic!("block")
        };
        let zone = made.body.resolution().zone().mm();
        let mut slivers = 0;
        for f in made.body.faces() {
            let pts: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
            let [a, b, c, ..] = pts[..] else {
                panic!("corners")
            };
            if (b - a).length().min((c - b).length()) > 1e-3 {
                continue;
            }
            slivers += 1;
            let Some(n) = (b - a).cross(c - b).normalized() else {
                panic!("normal")
            };
            let mid = pts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |m, p| {
                m + Vec3::new(p.x, p.y, p.z) / 4.0
            });
            let p = Point3::new(mid.x, mid.y, mid.z) + *n * (3.0 * zone);
            assert!(!within_surface(f, p, 1.5 * zone, zone), "{}: apart", f.id());
            assert!(within_surface(f, p, 4.0 * zone, zone), "{}: near", f.id());
        }
        assert_eq!(slivers, 4, "four sliver sides");
    }

    /// Ruling 12-08 PF2329 S2 (pair reach): a face pair takes the records of the rim edges and
    /// vertices whose grown boxes meet the overlap of the faces' boxes, not the whole rim and
    /// not only the boundary the two share. On a unit block, the top face's edge opposite the
    /// edge it shares with a side face (and that far edge's vertices) records 2e-3 and 3e-3:
    /// the whole rim reads 3e-3, the pair reads nothing. A record on the top's edge beside the
    /// shared one, which the side face does not use, reaches the pair (it ends on the overlap);
    /// so does one on the shared edge, and on its vertex (a shared edge ends there; a vertex
    /// where the faces only touch is held in its own ball, PF3367: `scx-boolean`
    /// `point_touch`).
    #[test]
    fn a_pair_takes_the_records_near_its_overlap_only() {
        let doc = Document::default();
        let Ok(made) =
            scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let block = made.body;
        let measured = |mm: f64| {
            let Some(acc) = Accuracy::new(Length::from_mm(mm)) else {
                panic!("accuracy")
            };
            Some(Arc::new(scx_num::cert::Recorded {
                acc,
                basis: scx_num::cert::Basis::Measured,
            }))
        };
        let Some(top) = block.faces().next() else {
            panic!("face")
        };
        let ends = |e: EdgeId| {
            let Some(edge) = block.edge(e) else {
                panic!("edge")
            };
            edge.ends()
        };
        let top_edges: Vec<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
        let shared = top_edges[0];
        let Some(side) = block
            .faces()
            .find(|f| f.id() != top.id() && f.uses().any(|u| u.edge().id() == shared))
        else {
            panic!("the face across the shared edge")
        };
        let [s0, s1] = ends(shared);
        let touches = |e: EdgeId| ends(e).iter().any(|v| *v == s0 || *v == s1);
        let (Some(&far), Some(&beside)) = (
            top_edges.iter().find(|&&e| !touches(e)),
            top_edges.iter().find(|&&e| e != shared && touches(e)),
        ) else {
            panic!("a quad's edges")
        };
        assert!(
            !side.uses().any(|u| u.edge().id() == beside),
            "the side face does not use the edge beside"
        );
        let (ia, ib) = (top.id(), side.id());
        let with = |edge: Option<(EdgeId, f64)>, vertex: Option<(VertexId, f64)>| {
            let mut d = block.edit();
            if let Some((e, mm)) = edge {
                let Some(g) = d.edge_mut(e) else {
                    panic!("edge")
                };
                g.accuracy = measured(mm);
            }
            if let Some((v, mm)) = vertex {
                let Some(r) = d.vertex_mut(v) else {
                    panic!("vertex")
                };
                r.accuracy = measured(mm);
            }
            let Ok((b, _)) = d.finish(&doc) else {
                panic!("finish")
            };
            b
        };
        let near = |b: &Brep| {
            let (Some(a), Some(c)) = (b.face(ia), b.face(ib)) else {
                panic!("faces")
            };
            (
                records_near(a, c, b.resolution().zone().mm()).map(|r| r.length().mm()),
                a.rim_accuracy().map(|r| r.length().mm()),
            )
        };
        let close = |got: Option<f64>, want: f64| got.is_some_and(|g| (g - want).abs() <= 1e-12);
        // Far: the whole rim would read it, the pair does not.
        let far_v = ends(far)[0];
        let (got, rim) = near(&with(Some((far, 2e-3)), Some((far_v, 3e-3))));
        assert_eq!(got, None, "the far edge and vertex do not reach the pair");
        assert!(close(rim, 3e-3), "the whole rim reads them: {rim:?}");
        // Beside: not shared, but ending on the overlap.
        let (got, _) = near(&with(Some((beside, 2e-3)), None));
        assert!(
            close(got, 2e-3),
            "the edge beside reaches the pair: {got:?}"
        );
        // Shared edge, and a vertex of it: both reach the pair (the shared edge ends there).
        let (got, _) = near(&with(Some((shared, 2e-3)), Some((s1, 3e-3))));
        assert!(
            close(got, 3e-3),
            "the shared boundary reaches the pair: {got:?}"
        );
        let (got, _) = near(&with(None, Some((s1, 3e-3))));
        assert!(
            close(got, 3e-3),
            "the shared edge's end reaches the pair: {got:?}"
        );
        // A pcurve bound counts for its face even with no edge or vertex
        // records to look up. An edge that holds it takes it off the face.
        for held in [false, true] {
            let mut d = block.edit();
            let Some(f) = d.face_mut(ia) else {
                panic!("face")
            };
            f.loops[0].uses[0].bound = measured(1e-3);
            if held {
                let Some(e) = d.edge_mut(shared) else {
                    panic!("edge")
                };
                e.accuracy = measured(2e-3);
            }
            let Ok((b, _)) = d.finish(&doc) else {
                panic!("finish")
            };
            let Some(f) = b.face(ia) else { panic!("face") };
            let rim = Rim::of(f);
            assert_eq!(rim.records.len(), usize::from(held));
            assert_eq!(rim.accuracy, f.accuracy());
            assert_eq!(rim.accuracy.is_some(), !held);
            assert_eq!(near(&b).0.is_some(), held);
        }
    }

    /// SD47 (module doc, "Asks apart"): two parallel planes `d` apart are apart at any
    /// reach under `d` and not at one past it; boxes that overlap are never apart.
    #[test]
    fn asks_are_apart_only_past_the_reach() {
        let plane = |z: f64| {
            let Some(f) = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ) else {
                panic!("frame")
            };
            Surface::Plane(scx_surface::Plane::new(f))
        };
        let Some(uv) = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0) else {
            panic!("box")
        };
        let (a, b) = (plane(0.0), plane(1e-3));
        let apart = |s: [&Surface; 2], e: [&Extent2d; 2], reach: f64| {
            boxes_apart(s[0].box_over(*e[0]), s[1].box_over(*e[1]), reach)
        };
        assert!(apart([&a, &b], [&uv, &uv], 0.9e-3));
        assert!(!apart([&a, &b], [&uv, &uv], 1.1e-3));
        assert!(!apart([&a, &a], [&uv, &uv], 0.0));
        // Apart sideways: the second box 1.5 past the first along x.
        let Some(side) = Extent2d::from_bounds(2.5, -1.0, 3.0, 1.0) else {
            panic!("box")
        };
        assert!(apart([&a, &a], [&uv, &side], 1.4));
        assert!(!apart([&a, &a], [&uv, &side], 1.6));
    }

    /// Two pieces of a tilted cylinder, one read as a net. Their
    /// axis-aligned boxes overlap. A slice of the net clears the
    /// cylinder along its axis, but the whole net touches it.
    #[test]
    fn only_a_separated_slice_clears_the_cylinder_along_its_axis() {
        use scx_num::frame::Sense;
        let f = Frame::new(
            Point3::new(73., -27., 44.),
            Vec3::new(1., -2., 3.),
            Vec3::new(2., 1., 0.),
        )
        .unwrap_or_else(|| panic!("frame"));
        for sense in [Sense::Forward, Sense::Reversed] {
            let wall = Surface::Cylinder(
                scx_surface::Cylinder::new(f, Length::from_mm(5.), sense)
                    .unwrap_or_else(|_| panic!("cylinder")),
            );
            let turn = wall.domain().u.period().unwrap_or_else(|| panic!("period"));
            let bx =
                |lo, hi| Extent2d::from_bounds(0., lo, turn, hi).unwrap_or_else(|| panic!("box"));
            let whole = bx(0., 2.);
            let end = bx(-2., 0.);
            let slice = bx(0.01, 2.);
            let net = Surface::Nurbs(Arc::new(
                wall.to_nurbs(&whole).unwrap_or_else(|_| panic!("net")),
            ));
            assert!(!boxes_apart(wall.box_over(end), net.box_over(slice), 0.));
            let mut ranges = BTreeMap::new();
            let stop = Stop::new();
            let mut one = Budget::new(1);
            assert!(matches!(
                apart_along_axis(
                    [&net, &wall],
                    [slice, end],
                    0.009,
                    &mut ranges,
                    &mut one,
                    &stop
                ),
                Err(Halt::Exhausted)
            ));
            assert_eq!(one.used(), 2);
            assert!(ranges.is_empty());
            let cancelled = Stop::new();
            cancelled.set();
            let mut budget = Budget::unlimited();
            assert!(matches!(
                apart_along_axis(
                    [&net, &wall],
                    [slice, end],
                    0.009,
                    &mut ranges,
                    &mut budget,
                    &cancelled
                ),
                Err(Halt::Cancelled)
            ));
            assert_eq!(budget.used(), 0);
            assert!(ranges.is_empty());

            let mut apart = |a, b, x, y, reach, budget: &mut Budget| {
                apart_along_axis([a, b], [x, y], reach, &mut ranges, budget, &stop)
                    .unwrap_or_else(|_| panic!("halt"))
            };
            assert!(apart(&net, &wall, slice, end, 0.009, &mut budget));
            let used = budget.used();
            assert!(used > 1);
            assert!(apart(&wall, &net, end, slice, 0.009, &mut budget));
            assert!(!apart(&wall, &net, end, slice, 0.011, &mut budget));
            assert_eq!(budget.used(), used);
            assert!(!apart(&wall, &net, end, whole, 0., &mut budget));
            // #798. Keep the net whole. Only the cylinder has a rim
            // strip taken off. A continuation can consume that gap.
            let cut = bx(-2., -1e-5);
            assert!(apart(&wall, &net, cut, whole, 1e-7, &mut budget));
            assert!(!apart(&wall, &net, cut, whole, 2e-5, &mut budget));
            assert!(!apart(&wall, &net, bx(-2., 1e-5), whole, 0., &mut budget));
            assert!(!apart(&wall, &net, end, bx(0.01, 3.), 0., &mut budget));

            let closed = wall
                .to_nurbs(&whole)
                .unwrap_or_else(|_| panic!("net"))
                .with_period(ParamAxis::U)
                .unwrap_or_else(|_| panic!("period"));
            let periodic = Surface::Nurbs(Arc::new(closed));
            for (lo, hi) in [(0., turn / 2.), (turn / 2., turn)] {
                let piece =
                    Extent2d::from_bounds(lo, 0.01, hi, 2.).unwrap_or_else(|| panic!("piece"));
                assert!(matches!(
                    apart_along_axis(
                        [&periodic, &wall],
                        [piece, end],
                        0.009,
                        &mut BTreeMap::new(),
                        &mut Budget::new(0),
                        &stop
                    ),
                    Ok(false)
                ));
            }
        }
    }

    /// A piece of a cone's net beside another piece of the cone (row PF1992), their boxes
    /// overlapping: apart across the plane through the axis at the cone's near end by more
    /// than the reach and no further, from either side and in either order; not where the net
    /// reaches that plane. More than half a turn of the cone is read in two halves.
    #[test]
    fn a_net_and_a_cone_part_across_a_plane_through_the_axis() {
        use scx_num::frame::Sense;
        let frame = Frame::new(
            Point3::new(3., -2., 1.),
            Vec3::new(1., 2., 2.),
            Vec3::new(2., 1., -2.),
        )
        .unwrap_or_else(|| panic!("frame"));
        let c = scx_surface::Cone::new(frame, Length::from_mm(5.), 0.7, Sense::Forward)
            .unwrap_or_else(|_| panic!("cone"));
        let cone = Surface::Cone(c);
        let bx = |lo, hi| Extent2d::from_bounds(lo, 0., hi, 8.).unwrap_or_else(|| panic!("box"));
        let net = Surface::Nurbs(Arc::new(
            c.to_nurbs(&bx(0., 1.)).unwrap_or_else(|_| panic!("net")),
        ));
        let stop = Stop::new();
        let apart = |a: &Surface, b: &Surface, x, y, reach| {
            apart_across_meridian([a, b], [x, y], reach, &mut Budget::unlimited(), &stop)
                .unwrap_or_else(|_| panic!("halt"))
        };
        // a hundredth of `u` apart: about 0.06 rad round the narrow end's circle of 5
        for (n, k) in [
            (bx(0.05, 0.29), bx(0.3, 0.6)),
            (bx(0.61, 0.8), bx(0.3, 0.6)),
        ] {
            assert!(!boxes_apart(net.box_over(n), cone.box_over(k), 0.));
            assert!(apart(&net, &cone, n, k, 1e-5));
            assert!(apart(&cone, &net, k, n, 0.2));
            assert!(!apart(&net, &cone, n, k, 0.4));
        }
        assert!(!apart(&net, &cone, bx(0.05, 0.3), bx(0.3, 0.6), 0.));
        // more than half a turn of the cone: apart from both its halves (row PF8080), and not
        // where the net lies on the cone's second half, reaches its near end, or its far end
        assert!(apart(&net, &cone, bx(0.05, 0.19), bx(0.2, 0.9), 1e-5));
        assert!(!apart(&net, &cone, bx(0.7, 0.75), bx(0.2, 0.9), 0.));
        assert!(!apart(&net, &cone, bx(0.05, 0.2), bx(0.2, 0.9), 0.));
        assert!(!apart(&net, &cone, bx(0.9, 0.95), bx(0.2, 0.9), 0.));
    }

    /// Row PF8080 (t2 1278U): a cone's box lifted by so many turns that its middle and its quarters
    /// round is no proof. At `2^50` turns the planes stood at 45, 225 and 236 degrees for 0, 135
    /// and 270, and a net on the cone itself was said apart from it. A lift that is read finely
    /// still parts what is apart.
    #[test]
    fn a_cone_lifted_past_its_quarters_is_not_parted_from_its_own_net() {
        use scx_num::frame::Sense;
        let c = scx_surface::Cone::new(Frame::WORLD, Length::from_mm(5.), 0.7, Sense::Forward)
            .unwrap_or_else(|_| panic!("cone"));
        let cone = Surface::Cone(c);
        let bx = |lo, hi| Extent2d::from_bounds(lo, 0., hi, 8.).unwrap_or_else(|| panic!("box"));
        let net = Surface::Nurbs(Arc::new(
            c.to_nurbs(&bx(0., 1.)).unwrap_or_else(|_| panic!("net")),
        ));
        let stop = Stop::new();
        let apart = |n: Extent2d, k: Extent2d| {
            let ask = |s: [&Surface; 2], e| {
                apart_across_meridian(s, e, 1e-5, &mut Budget::unlimited(), &stop)
                    .unwrap_or_else(|_| panic!("halt"))
            };
            let got = ask([&net, &cone], [n, k]);
            assert_eq!(got, ask([&cone, &net], [k, n]), "either order");
            got
        };
        for exp in [0_u64, 20, 30, 40, 48, 49, 50, 51] {
            for sign in [1., -1.] {
                let lift = sign * f64::from_bits((1023 + exp) << 52);
                let k = bx(lift, lift + 0.75);
                assert!(!apart(bx(0.02, 0.04), k), "on the cone, 2^{exp} {sign}");
                assert!(
                    !apart(bx(0.5, 0.6), k),
                    "on its second half, 2^{exp} {sign}"
                );
                let beside = apart(bx(0.8, 0.95), k);
                assert_eq!(beside, exp <= 40, "beside it, 2^{exp} {sign}");
            }
        }
    }

    /// Row PF4980: the asks keep each piece's image and spent reading by its box's bits, so
    /// one box asked again shares its key and a box one bit off any bound does not.
    #[test]
    fn asked_pieces_share_a_key_only_with_the_same_box() {
        let bx =
            |x1: f64| Extent2d::from_bounds(-1.0, -1.0, x1, 1.0).unwrap_or_else(|| unreachable!());
        assert_eq!(box_key(bx(1.0)), box_key(bx(1.0)));
        assert_ne!(
            box_key(bx(1.0)),
            box_key(bx(f64::from_bits(1.0f64.to_bits() + 1)))
        );
        assert_ne!(box_key(bx(1.0)), box_key(bx(0.5)));
    }

    /// PF1620 (module doc, "Procedural faces as their nets"): a face read on its net takes
    /// twice the net's bound on its accuracy, rounded up, and the narrow strip's room loses
    /// as much, rounded down and never below 0; with no bound both are unchanged.
    #[test]
    fn a_net_read_carries_its_bound_at_each_end() {
        assert_eq!(net_accuracy(4e-6, 0.0), 4e-6);
        assert_eq!(net_room(1e-5, 0.0), 1e-5);
        let acc = net_accuracy(4e-6, 2.5e-6);
        assert!(
            (9e-6..=9e-6 * (1.0 + 4.0 * f64::EPSILON)).contains(&acc),
            "{acc}"
        );
        let room = net_room(1e-5, 2.5e-6);
        assert!(
            (5e-6 * (1.0 - 4.0 * f64::EPSILON)..=5e-6).contains(&room),
            "{room}"
        );
        assert_eq!(net_room(1e-5, 6e-6), 0.0);
        // A draft wall's fit at half the allowance leaves no room on its net.
        assert!(net_accuracy(5e-6, 5e-6) >= 1e-5);
    }

    /// PF1632: a face's accuracy grown by its net's bound is either an accuracy or the pair
    /// is refused naming that face; it never falls back to the ungrown accuracy.
    #[test]
    fn a_bound_that_grows_no_accuracy_names_its_face() {
        let Some(acc) = Accuracy::new(Length::from_mm(1e-6)) else {
            panic!("1e-6 mm is an accuracy")
        };
        let mm = |a: Accuracy| a.length().mm();
        let Ok([a, b]) = grown([acc, acc], [0.0, 2e-6]) else {
            panic!("finite bounds grow accuracies")
        };
        assert_eq!((mm(a), mm(b)), (1e-6, 1e-6 + 2e-6));
        // A finite bound whose sum overflows, and bounds that are not lengths at all.
        let Some(big) = Accuracy::new(Length::from_mm(f64::MAX)) else {
            panic!("the largest finite length is an accuracy")
        };
        assert_eq!(grown([acc, big], [0.0, f64::MAX]), Err(1));
        assert_eq!(grown([acc, acc], [f64::NAN, 0.0]), Err(0));
        assert_eq!(grown([acc, acc], [f64::INFINITY, f64::NAN]), Err(0));
        assert_eq!(grown([acc, acc], [-1.0, 0.0]), Err(0));
    }

    /// A full cylinder's box encloses its loops outward, past the period by the rounding: the
    /// box the intersector is asked over is one its NURBS form takes (#24728's shells).
    #[test]
    fn a_whole_turn_is_asked_over_one_period() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let Some(face) = side else {
            panic!("a cylinder has a side")
        };
        let (Some(p), Some(uv)) = (face.surface().domain().u.period(), face.uv_box()) else {
            panic!("a side of a whole turn")
        };
        let long = Extent2d::from_bounds(-1e-14 * p, uv.y_min(), p * (1.0 + 1e-14), uv.y_max());
        let Some(long) = long else {
            panic!("an extent")
        };
        assert!(face.surface().to_nurbs(&long).is_err());
        let axes = band::axis_speeds(face.surface(), long);
        let cut = inner(
            face,
            face.surface(),
            long,
            axes.as_ref(),
            1e-9,
            1e-9,
            (0.0, &[], &[]),
        );
        assert!(cut.is_some_and(|e| face.surface().to_nurbs(&e).is_ok()));
        assert!(cut.is_some_and(|e| e.x_max() - e.x_min() >= p * (1.0 - 4.0 * f64::EPSILON)));
    }

    /// Row PF3955: a face's narrow ends read on its kept bounds ([`NarrowEnds`]) are the
    /// ends read afresh at every room, in any order of the rooms, and charge the same work; a
    /// read cut short by the budget leaves a later read with room the whole ends.
    #[test]
    fn kept_narrow_ends_are_the_ends_read_and_cost_the_same_work() {
        for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus] {
            let draft = generate(kind, 0, 1).map(|g| g.draft);
            let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
            let Some((body, _)) = done else {
                panic!("a {kind:?} is made")
            };
            for face in body.faces() {
                let Some(uv) = face.uv_box() else {
                    panic!("a face has a box")
                };
                let (net, _) = as_asked(face.surface());
                // One store for every room, read in both orders: the rooms differ as pairs' do.
                let rooms = [1e-6, 1e-3, 0.5, 2e-3, 1e-6];
                let mut up = NarrowEnds::default();
                let mut down = NarrowEnds::default();
                for (i, &room) in rooms.iter().enumerate() {
                    let mut fresh = Budget::unlimited();
                    let read = narrow::ends(face, &net, uv, room, &mut fresh);
                    let mut first = Budget::unlimited();
                    assert_eq!(up.ends(face, &net, uv, room, &mut first), read);
                    let back = rooms[rooms.len() - 1 - i];
                    let mut fresh_back = Budget::unlimited();
                    let read_back = narrow::ends(face, &net, uv, back, &mut fresh_back);
                    let mut other = Budget::unlimited();
                    assert_eq!(down.ends(face, &net, uv, back, &mut other), read_back);
                    assert_eq!(other.used(), fresh_back.used());
                    let mut kept = NarrowEnds::default();
                    let mut again = Budget::unlimited();
                    assert_eq!(kept.ends(face, &net, uv, room, &mut again), read);
                    assert_eq!((first.used(), again.used()), (fresh.used(), fresh.used()));
                    if fresh.used() > 1 {
                        let mut short = NarrowEnds::default();
                        let mut cut = Budget::new(fresh.used() - 1);
                        let _ = short.ends(face, &net, uv, room, &mut cut);
                        let mut whole = Budget::unlimited();
                        assert_eq!(short.ends(face, &net, uv, room, &mut whole), read);
                        assert_eq!(whole.used(), fresh.used());
                    }
                }
            }
        }
    }

    /// An edge is scored for an ask's shared piece only where it passes both the ask's images,
    /// and there it is (row PF7236): a rim of radius 5 past a box a few microns wide about one
    /// of its points, and the images of a whole wall it lies on.
    #[test]
    fn an_edge_is_scored_only_where_it_passes_both_images_of_an_ask() {
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let rim = Curve::Circle(
            scx_curve::Circle::new(f, Length::from_mm(5.0), scx_num::frame::Sense::Forward)
                .unwrap(),
        );
        let over = (0.0, 1.5 * PI);
        let boxed = |at: Point3, by: f64| {
            Extent3d::from_corners(
                Point3::new(at.x - by, at.y - by, at.z - by),
                Point3::new(at.x + by, at.y + by, at.z + by),
            )
            .unwrap()
        };
        let all = boxed(Point3::new(0.0, 0.0, 0.0), 6.0);
        let by = 2e-5;
        for t in [0.0, 1.0, 4.0] {
            let at = rim.point(t);
            let scope = |ask| vec![Scope::of(&[Some(boxed(at, 1e-3)), ask], by).unwrap()];
            // the ask's own box beside the whole wall's: the stretch about the point alone
            for ask in [Some(all), None] {
                let got = stretches_in(&scope(ask), &rim, over);
                let [(lo, hi)] = got[..] else {
                    panic!("{t}: {got:?}");
                };
                assert!(lo <= t && t <= hi && hi - lo < 1e-3, "{t}: {lo} {hi}");
                // nothing within the images is left out
                for s in [lo, hi] {
                    let edge = s == over.0 || s == over.1;
                    assert!(edge || rim.point(s).distance(at) > 1e-3, "{t}: {s}");
                }
            }
            // off the other image it is not in the piece, however near the first
            let apart = Some(boxed(Point3::new(0.0, 0.0, 9.0), 1.0));
            assert_eq!(stretches_in(&scope(apart), &rim, over), []);
        }
        // the whole edge in both: scored whole
        let whole = vec![Scope::of(&[Some(all), Some(all)], by).unwrap()];
        assert_eq!(stretches_in(&whole, &rim, over), [over]);
        assert!(Scope::of(&[None, None], by).is_none());
    }

    /// Which asks are asked at their own tolerance (row PF7236): a cone of slope 1/4 and a wall
    /// that crosses it at `atan(1/4)`, where the part of the box beside the other is under the allowance's strip, at an eighth of
    /// the allowance times the angle's sine; not over a wide part, not two walls that are one
    /// surface within the allowance, and not two whose directions agree somewhere in the box.
    #[test]
    fn an_ask_under_the_allowances_strip_is_asked_at_the_crossings_angle() {
        let up = |x: f64, turn: f64| {
            Frame::new(
                Point3::new(x, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
            )
            .unwrap()
        };
        let mm = Length::from_mm;
        let doc = Document::default();
        let made = |b: Brep| {
            let round = |s: &Surface| matches!(s, Surface::Cone(_) | Surface::Cylinder(_));
            b.faces().map(|f| f.surface().clone()).find(round).unwrap()
        };
        // both seams half a turn from where the two meet
        let wall = |x: f64, turn: f64| {
            made(
                scx_testkit::bodies::made::cylinder(&up(x, turn), mm(5.0), mm(2.0), &doc)
                    .unwrap()
                    .body,
            )
        };
        let cone = made(
            scx_testkit::bodies::made::cone(&up(0.0, PI), [mm(5.0), mm(4.5)], mm(2.0), &doc)
                .unwrap()
                .body,
        );
        let allowed = 1e-5;
        let beside = |s: &Surface, at: Point3, by: [f64; 2]| {
            let q = s
                .invert(at, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot()
                .at;
            Extent2d::from_bounds(q.x - by[0], q.y - by[1], q.x + by[0], q.y + by[1]).unwrap()
        };
        let told = |a: &Surface, b: &Surface, by: [f64; 2], reach: f64| {
            let e = [a, b].map(|s| beside(s, Point3::new(5.0, 0.0, 1e-5), by));
            crossing_tolerance([a, b], e, allowed, reach)
        };
        let other = wall(10.0, 0.0);
        let sine = 0.25 / f64::sqrt(1.0 + 0.0625);
        // the second ask is far higher, but no wider beside the other wall
        for high in [2e-5, 5e-4] {
            let t = told(&cone, &other, [1e-5, high], allowed)
                .unwrap()
                .zone()
                .mm();
            let want = allowed * sine / 8.0;
            assert!(t <= want && t > 0.9 * want, "{high:e}: {t:e} for {want:e}");
        }
        // narrower than the allowance: a quarter of its own width
        let t = told(&cone, &other, [1e-5, 1e-6], allowed)
            .unwrap()
            .zone()
            .mm();
        let want = 2e-6 * sine / 8.0;
        assert!(t > 0.9 * want && t < 1.1 * want, "{t:e} for {want:e}");
        // next to no width: the rounding of the points, and still asked
        let t = told(&cone, &other, [1e-5, 1e-12], allowed)
            .unwrap()
            .zone()
            .mm();
        let floor = rounding_of_copies(5.0).mm();
        assert!(t > 0.5 * floor && t < 4.0 * floor, "{t:e} for {floor:e}");
        // wide both ways, and all of it within the reach: wider than the strip, `2 allowed / sin`
        assert!(told(&cone, &other, [5e-4; 2], 1e-3).is_none());
        // one surface to a tenth of the allowance, and a touch along a line
        assert!(told(&wall(0.0, PI), &wall(1e-6, PI), [1e-5, 2e-5], allowed).is_none());
        assert!(told(&wall(0.0, PI), &other, [1e-5, 2e-5], allowed).is_none());
    }

    /// What a finer ask leaves (row PF7236): a curve or nothing settles the place, a shared piece
    /// again does not; a refusal gives the first answer back, unsettled; a stop and a spent budget
    /// stay what they are.
    #[test]
    fn a_finer_ask_that_refuses_or_shares_again_leaves_its_place_unsettled() {
        let shared = |x: f64| {
            let mut t = Traced::default();
            t.coincident
                .push(SharedRegion::InBothFaces(vec![[Point2::new(x, 0.0); 2]]));
            t
        };
        let first = || shared(1.0);
        let (t, open) = refined(first(), Ok(Traced::default()));
        assert!(!open && t == Ok(Traced::default()), "{t:?}");
        let (t, open) = refined(first(), Ok(shared(0.5)));
        assert!(open && t == Ok(shared(0.5)), "{t:?}");
        let stalled = SsiError::Stalled {
            at: Point3::new(0.0, 0.0, 0.0),
            step: Length::from_mm(1e-9),
        };
        let (t, open) = refined(first(), Err(stalled));
        assert!(open && t == Ok(first()), "{t:?}");
        let mut budget = Budget::new(0);
        let spent = SsiError::Budget(budget.charge(1).unwrap_err());
        for e in [SsiError::Stopped, spent] {
            let (t, open) = refined(first(), Err(e));
            assert!(!open && t == Err(e), "{e:?}: {t:?}");
        }
    }

    /// The outcomes of [`Pair::crossing`] on a unit square read against itself (row PF7236).
    struct Square {
        body: Brep,
        /// Lines along x over the middle of the square: off it by 0.1, and 0.01 inside, at its
        /// low side; at its high side 0.001 inside, on the edge, and at the allowance.
        lines: [Curve; 5],
        /// The lines' places in y.
        y: [f64; 5],
    }

    const SQUARE_ALLOWED: f64 = 1e-5;
    const OFF: usize = 0;
    const DEEP: usize = 1;
    const SHALLOW: usize = 2;
    const ON_EDGE: usize = 3;
    const AT_ALLOWANCE: usize = 4;

    impl Square {
        fn new() -> Self {
            let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let one = [Length::from_mm(1.0); 3];
            let body = scx_testkit::bodies::made::block(&frame, one, &Document::default())
                .unwrap()
                .body;
            let corners: Vec<Point3> = bounds(Self::face(&body))
                .unwrap()
                .iter()
                .map(|b| b.curve.point(b.over.min()))
                .collect();
            let least = |f: fn(&Point3) -> f64| corners.iter().map(f).fold(f64::MAX, f64::min);
            let (x, low, z) = (least(|p| p.x), least(|p| p.y), least(|p| p.z));
            let high = low + 1.0;
            let y = [
                low - 0.1,
                low + 0.01,
                high - 0.001,
                high,
                high - SQUARE_ALLOWED,
            ];
            let lines = y.map(|y| {
                let from = Point3::new(x + 0.4, y, z);
                Curve::Line(scx_curve::Line::new(from, Vec3::X).unwrap())
            });
            Self { body, lines, y }
        }

        fn face(body: &Brep) -> Face<'_> {
            let flat = |s: &Surface| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.5);
            body.faces().find(|f| flat(f.surface())).unwrap()
        }

        /// The outcome over `curves`, then `edges`, each by its line; `open` where an ask is unsettled.
        fn judge(
            &self,
            [curves, edges]: [&[usize]; 2],
            open: bool,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<Outcome, CheckError> {
            let face = Self::face(&self.body);
            let bb = bounds(face).unwrap();
            let pair = Pair {
                body: &self.body,
                faces: [face, face],
                bounds: [bb.clone(), bb],
                caps: [face, face].map(span_of),
                width: NEAR * SQUARE_ALLOWED * 0.25,
                allowed: SQUARE_ALLOWED,
                settles: settles(SQUARE_ALLOWED, 0.0),
                offset: 0.0,
                kept: Vec::new(),
                corners: Vec::new(),
                runs: Vec::new(),
                trims: band::Trims::default(),
                claim: 0.0,
                locals: OnceCell::new(),
                flat: [None, None],
            };
            let curve = |&k: &usize| Item::on(&self.lines[k], 0.0, 0.2);
            let edge = |k: &usize| Item {
                target: Target::Against(1),
                ..curve(k)
            };
            let items: Vec<_> = curves
                .iter()
                .map(curve)
                .chain(edges.iter().map(edge))
                .collect();
            pair.crossing(&items, open.then_some(curves.len()), budget, stop)
        }

        /// A crossing found on line `k`, `deep` inside.
        fn found_on(&self, o: &Outcome, k: usize, deep: f64) {
            let Outcome::Over { witness, depth } = o else {
                panic!("{o:?}")
            };
            assert!((witness.y - self.y[k]).abs() < 1e-9, "{o:?}");
            assert!(
                (depth.lower() - deep).abs() < 1e-9 && depth.upper() >= deep,
                "{o:?}"
            );
        }
    }

    /// Without a curve that proves a crossing, a boundary clears nothing at an unsettled ask, and
    /// gives no depth: the pair is open from 0 up. Settled, both boundaries count as ever.
    #[test]
    fn a_boundary_proves_nothing_at_an_unsettled_ask() {
        let (square, stop) = (Square::new(), Stop::new());
        let judge = |items: [&[usize]; 2], open| {
            let o = square.judge(items, open, &mut Budget::unlimited(), &stop);
            o.unwrap()
        };
        for edge in [OFF, DEEP] {
            for curves in [&[][..], &[ON_EDGE]] {
                let o = judge([curves, &[edge]], true);
                assert!(
                    matches!(&o, Outcome::Open { depth, why: Why::Precision }
                        if depth.lower() == 0.0 && depth.upper() == f64::INFINITY),
                    "{edge} {curves:?}: {o:?}"
                );
            }
        }
        assert!(matches!(judge([&[], &[OFF]], false), Outcome::Clean));
        assert!(matches!(judge([&[], &[]], false), Outcome::Clean));
        square.found_on(&judge([&[], &[DEEP]], false), DEEP, 0.01);
    }

    /// A curve's own crossing is found at an unsettled ask at its own point and depth, with a deeper
    /// boundary elsewhere.
    #[test]
    fn a_curves_crossing_at_an_unsettled_ask_is_told_by_its_own_point() {
        let (square, stop) = (Square::new(), Stop::new());
        for edges in [&[][..], &[OFF], &[DEEP]] {
            let o = square.judge([&[SHALLOW], edges], true, &mut Budget::unlimited(), &stop);
            square.found_on(&o.unwrap(), SHALLOW, 0.001);
        }
        // settled, the deeper of the two
        let o = square.judge(
            [&[SHALLOW], &[DEEP]],
            false,
            &mut Budget::unlimited(),
            &stop,
        );
        square.found_on(&o.unwrap(), DEEP, 0.01);
    }

    /// An open curve keeps its own reason at an unsettled ask, whatever the boundary beside it says.
    #[test]
    fn an_open_curve_keeps_its_reason_at_an_unsettled_ask() {
        let (square, stop) = (Square::new(), Stop::new());
        for edge in [OFF, DEEP] {
            let o = square.judge(
                [&[AT_ALLOWANCE], &[edge]],
                true,
                &mut Budget::unlimited(),
                &stop,
            );
            assert!(
                matches!(&o, Ok(Outcome::Open { depth, why: Why::AtAllowance })
                    if depth.lower() <= SQUARE_ALLOWED && depth.upper() == f64::INFINITY),
                "{edge}: {o:?}"
            );
        }
    }

    /// The curves of an unsettled ask take no more budget than one scoring of every item; spent, the
    /// pair is open for that; and a stop is a stop.
    #[test]
    fn a_budget_or_a_stop_at_an_unsettled_ask_is_told_as_that() {
        let (square, stop) = (Square::new(), Stop::new());
        let items: [&[usize]; 2] = [&[SHALLOW], &[DEEP]];
        let mut once = Budget::unlimited();
        square.judge(items, false, &mut once, &stop).unwrap();
        assert!(once.used() > 0);
        let o = square.judge(items, true, &mut Budget::new(once.used()), &stop);
        square.found_on(&o.unwrap(), SHALLOW, 0.001);
        let o = square.judge(items, true, &mut Budget::new(0), &stop);
        assert!(
            matches!(&o, Ok(Outcome::Open { depth, why: Why::Exhausted })
                if depth.lower() == 0.0 && depth.upper() == f64::INFINITY),
            "{o:?}"
        );
        stop.set();
        for open in [false, true] {
            let o = square.judge(items, open, &mut Budget::unlimited(), &stop);
            assert!(matches!(o, Err(CheckError::Cancelled)), "{o:?}");
        }
    }

    /// A point too far from a face's edges for them to settle its piece names none to
    /// measure it against, and a point beside a rim names the rim (#24728's shells, halved
    /// by it).
    #[test]
    fn only_a_point_near_an_edge_names_it() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let (Some(ba), Some(bb), Some(uv)) = (bounds(side), bounds(cap), side.uv_box()) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces: [side, cap],
            bounds: [ba, bb],
            caps: [side, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let near = |v: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let p = side.surface().point(Point2::new(1.0, v));
            pair.sd(0, p, &mut budget, &stop).ok().map(|(_, _, n)| n)
        };
        let (lo, hi) = (uv.y_min(), uv.y_max());
        assert_eq!(near(0.5 * (lo + hi)), Some(None));
        assert_eq!(near(lo + 2.0 * allowed), Some(None));
        assert!(near(lo + 0.5 * allowed).is_some_and(|n| n.is_some()));
        // Just past the allowance an edge still settles its piece, as at the allowance.
        let past = lo + (1.0 + 0.5 * NEAR) * allowed;
        assert!(near(past).is_some_and(|n| n.is_some()));
    }

    /// Row `PF2744`: a plane face's outside bound reads its boundary as pcurves near edges'
    /// curves; a face with a collapsed edge's use (a cone's side, at its apex) is no such
    /// face, a cap is.
    #[test]
    fn a_face_with_a_collapsed_use_has_no_boundary_of_curves_alone() {
        let draft = generate(Kind::Cone, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cone is made")
        };
        let mut seen = [false; 2];
        for f in body.faces() {
            let collapsed = f
                .uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed));
            assert_eq!(pcurves_on_curves(f), !collapsed, "{:?}", f.id());
            seen[usize::from(collapsed)] = true;
        }
        assert_eq!(seen, [true, true]);
    }

    /// Row `PF2744`: an edge or use with no record lies within the zone, not exactly. Its
    /// record reads as the zone ([`crate::gaps::stated`]), never 0, and a proof that needs the
    /// trim's distance measures the lift instead ([`crate::gaps::trim_bound`]): on a made
    /// cylinder, whose records are all absent, each bound is the measured one, far under the
    /// zone. The vertex the side and the cap share takes its gap from no seam end: the scores
    /// read only [`bounds`], which leaves seams out.
    #[test]
    fn an_unrecorded_trim_is_measured_and_a_seam_end_gives_no_corner_gap() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let zone = body.resolution().zone().mm();
        assert_eq!(crate::gaps::stated(None, zone), zone);
        // a record made only to carry a debt states no accuracy either
        let owes = scx_brep::op::owing(
            scx_num::cert::Basis::Decided {
                owed: Owed::PointClass,
            },
            None,
        );
        assert_eq!(crate::gaps::stated(Some(&owes), zone), zone);
        assert_eq!(crate::gaps::reach_mm(None, zone), zone);
        let mut uses = 0;
        for f in body.faces() {
            for u in f.uses() {
                let e = u.edge();
                assert!(e.accuracy().is_none() && u.bound().is_none());
                if !matches!(e.shape(), EdgeShape::Curve { .. }) {
                    continue;
                }
                let Some(b) = crate::gaps::trim_bound(u, [e.accuracy(), u.bound()], zone) else {
                    panic!("a trim of {:?} is bounded", e.id())
                };
                assert!((0.0..zone).contains(&b), "{:?}: {b:e}", e.id());
                uses += 1;
            }
        }
        assert!(uses > 0);
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        assert!(side.uses().any(|u| seam(u.edge(), side)));
        let Some(k) = corners(&body, side, cap).into_iter().next() else {
            panic!("the side and the cap share the seam's vertex")
        };
        // The gap from the boundary edges' ends alone: those [`bounds`] holds.
        let expected = [side, cap]
            .iter()
            .flat_map(|&f| bounds(f).map_or_else(Vec::new, |b| b.to_vec()))
            .filter_map(|b| {
                let e = body.edge(b.edge)?;
                let at = if e.start().id() == k.vertex {
                    b.over.min()
                } else if e.end().id() == k.vertex {
                    b.over.max()
                } else {
                    return None;
                };
                let p = k.at;
                let scale = p.x.abs().max(p.y.abs()).max(p.z.abs()).max(1.0);
                Some((b.curve.point(at) - p).length() + 64.0 * f64::EPSILON * scale)
            })
            .fold(f64::INFINITY, f64::min);
        assert_eq!(k.gap, expected);
    }

    /// Row `PF2775`: the corner gap is never under the distance it states. A block's vertex
    /// moved by `off` zones with nothing recorded leaves every edge end `off` zones from it,
    /// past its reach of one zone from there on; the gap was cut to the reach.
    #[test]
    fn a_corner_gap_past_the_vertex_reach_is_stated_whole() {
        for off in [0.5, 1.5, 1.9] {
            let doc = Document::default();
            let draft = generate(Kind::Block, 0, 1).map(|g| g.draft);
            let Some((block, _)) = draft.ok().and_then(|d| d.finish(&doc).ok()) else {
                panic!("a block is made")
            };
            let zone = block.resolution().zone().mm();
            let Some(v) = block.vertices().next().map(scx_brep::Vertex::id) else {
                panic!("a block has vertices")
            };
            let mut e = block.edit();
            let Some(r) = e.vertex_mut(v) else {
                panic!("the vertex is the block's")
            };
            // a 3-4-5 step
            r.point.x += 0.6 * off * zone;
            r.point.y += 0.8 * off * zone;
            let Ok((body, _)) = e.finish(&doc) else {
                panic!("a move of {off} zones finishes")
            };
            let at: Vec<_> = body
                .faces()
                .filter(|f| f.uses().any(|u| u.edge().ends().contains(&v)))
                .collect();
            assert_eq!(at.len(), 3);
            for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                let k = corners(&body, at[a], at[b])
                    .into_iter()
                    .find(|k| k.vertex == v);
                let Some(k) = k else {
                    panic!("two faces of a block's corner share it")
                };
                assert_eq!(k.reach, zone);
                // The step is stored to the rounding of the coordinates it moved.
                let rounding =
                    256.0 * f64::EPSILON * (k.at - Point3::new(0.0, 0.0, 0.0)).length().max(1.0);
                assert!(
                    (k.gap - off * zone).abs() <= rounding,
                    "off {off}: {:e}",
                    k.gap
                );
            }
        }
    }

    /// Row `PF2775`: a cone's side has no boundary edge at its apex, only its seam and its
    /// collapsed edge, and its points there lie as deep in it as the cone is long. So the apex
    /// bounds no score, where the gap once read as the vertex's reach.
    #[test]
    fn a_vertex_no_boundary_edge_ends_at_gives_no_corner_bound() {
        let draft = generate(Kind::Cone, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cone is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)));
        let Some(side) = side else {
            panic!("a cone has a side")
        };
        let apex = side.uses().find_map(|u| {
            matches!(u.edge().shape(), EdgeShape::Collapsed).then(|| u.edge().start().id())
        });
        let Some(apex) = apex else {
            panic!("the side runs to an apex")
        };
        let ks = corners(&body, side, side);
        assert!(ks.iter().any(|k| k.vertex == apex));
        for k in ks {
            assert_eq!(k.gap == f64::INFINITY, k.vertex == apex, "{k:?}");
        }
    }

    /// A piece that ends at a vertex both faces use scores no more than its distance from the
    /// vertex plus the vertex's reach and the curve's own bound, a third of its claim, however
    /// far past the allowance that claim reaches (PF1213: a traced contact at a smooth corner).
    #[test]
    fn a_piece_at_a_shared_corner_is_bounded_by_its_distance_from_it() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let corners = corners(&body, side, cap);
        let Some(&Corner { at: v, gap, .. }) = corners.first() else {
            panic!("the side and the cap share the seam's vertex")
        };
        let allowed = 1e-5;
        // A traced curve into the corner whose certificate is ten allowances.
        let c = 10.0 * allowed;
        let from = v + (Point3::new(0.0, 0.0, 0.0) - v) * 0.25;
        let made = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).and_then(|k| {
            let points = [from, v].iter().map(|p| [p.x, p.y, p.z]).collect();
            NurbsCurve::new(k, points, None)
        });
        let Ok(made) = made else { panic!("a line") };
        let curve = Curve::Nurbs(made.into());
        let item = Item {
            claim: claim_of(Length::from_mm(c)),
            ..Item::on(&curve, 0.0, 1.0)
        };
        let pair = |corners: Vec<Corner>| {
            let (Some(ba), Some(bb)) = (bounds(side), bounds(cap)) else {
                panic!("both faces have edges")
            };
            Pair {
                body: &body,
                faces: [side, cap],
                bounds: [ba, bb],
                caps: [side, cap].map(span_of),
                width: NEAR * allowed * 0.25,
                allowed,
                settles: settles(allowed, item.claim),
                offset: 0.0,
                kept: Vec::new(),
                corners,
                runs: Vec::new(),
                trims: band::Trims::default(),
                claim: item.claim,
                locals: OnceCell::new(),
                flat: [None, None],
            }
        };
        let upper = |p: &Pair<'_>, s0: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = p.piece(std::slice::from_ref(&item), 0, s0, 1.0, &mut budget, &stop);
            let Ok((_, _, pc)) = got else {
                panic!("the piece is scored")
            };
            pc.upper
        };
        let len = (v - from).length();
        // The last millionth of the line: within its length, the gap and `c` of the corner.
        let s0 = 1.0 - 1e-6;
        assert!(gap < 1e-9, "the edges end at the vertex: {gap:e}");
        let bound = 1e-6 * len + gap + c;
        let with = upper(&pair(corners.clone()), s0);
        assert!(with <= bound * (1.0 + 1e-9), "{with:e} against {bound:e}");
        // Without the corner the edge distance's bound holds it: the distance plus `c` (row
        // PF3423; three times `c` before), past the allowance either way.
        let without = upper(&pair(Vec::new()), s0);
        assert!(without >= c, "{without:e}");
    }

    /// Row PF6943: a branch claimed to `1e-9` but running through the cylinder's inside, off
    /// both faces: each point's feet lie deep inside the side and the cap, so it scores as a
    /// crossing, but it is no point of either. The pair is left open, neither found nor clean.
    #[test]
    fn a_deep_point_off_the_faces_is_no_witness() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let face = |plane: bool| {
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Plane(_)) == plane)
        };
        let (Some(side), Some(cap)) = (face(false), face(true)) else {
            panic!("a cylinder has a side and a cap")
        };
        let corners = corners(&body, side, cap);
        let (Some(&corner), Some(ba), Some(bb)) = (corners.first(), bounds(side), bounds(cap))
        else {
            panic!("the side and the cap share the seam's vertex")
        };
        // Half way out from the cylinder's middle, a quarter turn from the seam, and half way
        // up to the cap.
        let Some(bx) = body.bounding_box() else {
            panic!("a cylinder has a box")
        };
        let middle = bx.min() + (bx.max() - bx.min()) * 0.5;
        let out = corner.at - middle;
        let at = |s: f64| {
            let p = middle + Vec3::new(-out.y * s, out.x * s, 0.5 * out.z);
            [p.x, p.y, p.z]
        };
        let made = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
            .and_then(|k| NurbsCurve::new(k, vec![at(0.4), at(0.6)], None));
        let Ok(made) = made else { panic!("a line") };
        let curve = Curve::Nurbs(made.into());
        let allowed = 1e-5;
        let item = Item {
            claim: claim_of(Length::from_mm(1e-9)),
            ..Item::on(&curve, 0.0, 1.0)
        };
        let pair = Pair {
            body: &body,
            faces: [side, cap],
            bounds: [ba, bb],
            caps: [side, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, item.claim),
            offset: 0.0,
            kept: Vec::new(),
            corners,
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: item.claim,
            locals: OnceCell::from(Vec::new()),
            flat: [None, None],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mid = pair.score(curve.point(0.5), Target::Both, &mut budget, &stop);
        let Ok(mid) = mid else {
            panic!("the middle is scored")
        };
        assert!(mid.v.lo > allowed, "deep inside both: {:?}", mid.v);
        let got = pair.search(std::slice::from_ref(&item), allowed, &mut budget, &stop);
        assert!(matches!(
            got,
            Ok(Outcome::Open {
                why: Why::Enclosure,
                ..
            })
        ));
    }

    /// Row PF2491: a traced crossing whose spans beside its node are loose (`c`, ten
    /// allowances) and tight elsewhere (`Away`, a tenth of the allowance) claims the tight
    /// bound on a piece clear of the ball about the node, and its whole one inside it. A
    /// piece inside a shared vertex's recorded accuracy, grown by its own bound, is the
    /// vertex's and scores nothing; without a record (the zone's floor only) it is scored.
    #[test]
    fn a_crossing_claims_its_bound_away_from_its_node_and_a_vertex_holds_its_node_run() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let corners = corners(&body, side, cap);
        let Some(&corner) = corners.first() else {
            panic!("the side and the cap share the seam's vertex")
        };
        let v = corner.at;
        let allowed = 1e-5;
        let c = 10.0 * allowed;
        let tight = allowed / 10.0;
        let from = v + (Point3::new(0.0, 0.0, 0.0) - v) * 0.25;
        let made = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).and_then(|k| {
            let points = [from, v].iter().map(|p| [p.x, p.y, p.z]).collect();
            NurbsCurve::new(k, points, None)
        });
        let Ok(made) = made else { panic!("a line") };
        let curve = Curve::Nurbs(made.into());
        let len = (v - from).length();
        let ball = 1e-3 * len;
        let item = Item {
            claim: claim_of(Length::from_mm(c)),
            away: Some(Away {
                within: Length::from_mm(tight),
                balls: [Some((v, Length::from_mm(ball))), None],
            }),
            ..Item::on(&curve, 0.0, 1.0)
        };
        let pair = |recorded: Option<f64>| {
            let (Some(ba), Some(bb)) = (bounds(side), bounds(cap)) else {
                panic!("both faces have edges")
            };
            Pair {
                body: &body,
                faces: [side, cap],
                bounds: [ba, bb],
                caps: [side, cap].map(span_of),
                width: NEAR * allowed * 0.25,
                allowed,
                settles: settles(allowed, item.claim),
                offset: 0.0,
                kept: Vec::new(),
                corners: vec![Corner { recorded, ..corner }],
                runs: Vec::new(),
                trims: band::Trims::default(),
                claim: item.claim,
                // no local ball: the seam vertex is a ring's, which proves its own ball (PF2850);
                // this reads what the record alone holds
                locals: OnceCell::from(Vec::new()),
                flat: [None, None],
            }
        };
        let piece = |p: &Pair<'_>, s0: f64, s1: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = p.piece(std::slice::from_ref(&item), 0, s0, s1, &mut budget, &stop);
            let Ok((_, _, pc)) = got else {
                panic!("the piece is scored")
            };
            pc
        };
        let bare = pair(None);
        // Clear of the ball: the tight claim, three times `Away::within`.
        let far = piece(&bare, 0.0, 0.5);
        assert_eq!(far.claim, claim_of(Length::from_mm(tight)));
        // Reaching into the ball: the whole claim.
        let near = piece(&bare, 1.0 - 1e-4, 1.0);
        assert_eq!(near.claim, item.claim);
        assert!(near.upper > allowed, "{:e}", near.upper);
        // A record holding the piece (its box's reach from the vertex plus `c`) holds it.
        let need = 1e-4 * len + c;
        let held = piece(&pair(Some(need * (1.0 + 1e-9))), 1.0 - 1e-4, 1.0);
        assert_eq!(held.upper, f64::NEG_INFINITY);
        // One short of it does not.
        let short = piece(&pair(Some(need * (1.0 - 1e-6))), 1.0 - 1e-4, 1.0);
        assert!(short.upper > allowed, "{:e}", short.upper);
        // A piece straddling the ball is never wholly held, however often it is cut.
        // Only a record covering the ball *and* the true point's displacement lets
        // the search use the tighter upper bound. Its witness still pays the whole.
        let across = |r| piece(&pair(Some(r)), 1.0 - 2e-3, 1.0);
        assert_eq!(across(ball).claim, item.claim);
        let covered = across((ball + c) * (1.0 + 1e-9));
        assert_eq!(covered.claim, claim_of(Length::from_mm(tight)));
        assert!(covered.lower <= across(ball).lower);

        // A short record can justify another cut, never a clean verdict.
        let partial = pair(Some(c + 0.5 * ball));
        let pcs = std::slice::from_ref(&item);
        let straddling = across(c + 0.5 * ball);
        assert!(straddling.upper > allowed);
        assert!(partial.reaches_ball(pcs, &straddling));
        assert!(!bare.reaches_ball(pcs, &straddling));
        assert!(!pair(Some(c)).reaches_ball(pcs, &straddling));
        assert!(!partial.reaches_ball(pcs, &far));

        // The distant end has no record. Only a box clear of that end can
        // still use the tight upper bound at the covered end.
        let both = Item {
            away: Some(Away {
                within: Length::from_mm(tight),
                balls: [v, from].map(|p| Some((p, Length::from_mm(ball)))),
            }),
            ..item
        };
        let held = pair(Some((ball + c) * (1.0 + 1e-9)));
        let at_vertex = [v.x, v.y, v.z].map(Ivl::from);
        let at_other = [from.x, from.y, from.z].map(Ivl::from);
        assert_eq!(
            held.crossing_claim(&both, item.claim, &at_vertex),
            covered.claim
        );
        assert_eq!(
            held.crossing_claim(&both, item.claim, &at_other),
            item.claim
        );
        let whole = boxed(curve.enclose_over(0.0, 1.0));
        assert_eq!(held.crossing_claim(&both, item.claim, &whole), item.claim);
    }

    /// The first rim of a cylinder and its circle's points by the share of a turn from the
    /// rim's start.
    fn with_rim(check: impl Fn(&mut Bound<'_>, &dyn Fn(f64) -> Point3)) {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let rims = body.faces().find_map(bounds);
        let Some(mut rim) = rims.and_then(|r| r.first().cloned()) else {
            panic!("a cylinder has a rim")
        };
        let (curve, over) = (rim.curve, rim.over);
        check(&mut rim, &|x| {
            curve.point(over.min() + x * (over.max() - over.min()))
        });
    }

    /// `n` quarter turns of the rim `at` gives the points of, from the share `from` of a turn on,
    /// as a rational quadratic: exact, and cut where a traced branch would be.
    fn quarters(at: &dyn Fn(f64) -> Point3, from: f64, n: usize) -> Curve {
        let centre = at(0.0).midpoint(at(0.5));
        let mut points = vec![at(from)];
        let mut knots = vec![0.0; 3];
        for i in 0..n {
            let (p, q) = (at(from + 0.25 * i as f64), at(from + 0.25 * (i + 1) as f64));
            points.extend([p + (q - centre), q]);
            knots.extend([(i + 1) as f64; 2]);
        }
        knots.push(n as f64);
        let weights = (0..points.len()).map(|i| if i % 2 == 0 { 1.0 } else { 0.5_f64.sqrt() });
        let made = KnotVector::new(2, knots).and_then(|k| {
            let points = points.iter().map(|p| [p.x, p.y, p.z]).collect();
            NurbsCurve::new(k, points, Some(weights.collect()))
        });
        let Ok(made) = made else { panic!("an arc") };
        Curve::Nurbs(made.into())
    }

    /// The samples' correspondence bounds a branch along its own curve between them, even
    /// from feet a hundredth of the part out of step (Newton moves each node onto it), and
    /// leaves a run only over a bow between two samples (PF806).
    #[test]
    fn a_bow_between_samples_is_the_only_unbounded_run() {
        let cubic = |bow: f64| {
            let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![
                [0.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
                [4.0, 1.0 + bow, 0.0],
                [6.0, 1.0, 0.0],
                [8.0, 0.0, 0.0],
            ];
            Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into())
        };
        let (c, tol) = (cubic(0.0), 1e-5);
        let ts: Vec<f64> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .collect();
        let exact: Vec<(f64, f64)> = ts.iter().map(|&t| (t, t)).collect();
        assert!(free(&c, &c, &exact, tol).is_empty());
        let skewed: Vec<(f64, f64)> = ts
            .iter()
            .map(|&t| {
                (
                    t,
                    toward(
                        &c,
                        c.point(t),
                        (t + 0.1 * t * (1.0 - t) * (1.0 - 2.0 * t)).clamp(0.0, 1.0),
                    ),
                )
            })
            .collect();
        assert!(free(&c, &c, &skewed, tol).is_empty());
        // a bow of 5e-4 on the other curve, its middle at t = 0.5
        let runs = free(&c, &cubic(5e-4), &exact, tol);
        assert!(
            !runs.is_empty() && runs.iter().all(|r| 0.0 < r.0 && r.1 < 1.0),
            "{runs:?}"
        );
        assert!(runs.iter().any(|r| r.0 <= 0.5 && 0.5 <= r.1), "{runs:?}");
    }

    /// A curve followed along one with tens of thousands of knots is cut at each of them
    /// without nesting a call per knot, so it is bounded on a thread with a small stack and
    /// leaves no run (PF1242: the cuts recursed once per knot, and a 94-face union's check
    /// overflowed the default stack).
    #[test]
    fn a_knot_dense_curve_is_followed_on_a_small_stack() {
        const SPANS: usize = 50_000;
        let (c, on) = (dense_line(1), dense_line(SPANS));
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|t| (t, t))
            .collect();
        let runs = std::thread::Builder::new()
            .stack_size(256 << 10)
            .spawn(move || free(&c, &on, &pairs, 1e-7))
            .unwrap()
            .join()
            .unwrap();
        assert!(runs.is_empty(), "{runs:?}");
    }

    /// [`unbounded`] on an open `on`, with no limit and no stop.
    fn free(c: &Curve, on: &Curve, pairs: &[(f64, f64)], tol: f64) -> Vec<(f64, f64)> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        match unbounded(c, on, pairs, false, tol, &mut budget, &stop) {
            Ok(runs) => runs,
            Err(h) => panic!("{h:?}"),
        }
    }

    /// Row PF4889: an edge that runs over a closed branch's start has its feet unwrapped past
    /// the branch's domain; the samples still bound it there, so nothing is left for the
    /// certified distance (it was a run from the first foot past the end on). Off the ring by
    /// more than the allowance, every part is a run.
    #[test]
    fn an_edge_over_a_closed_branchs_start_is_bounded_by_its_samples() {
        with_rim(|_, at| {
            let on = quarters(at, 0.0, 4);
            let feet = |c: &Curve| -> Vec<(f64, f64)> {
                let mut prev: Option<f64> = None;
                (0..FOLLOW_SAMPLES)
                    .map(|i| {
                        let t = 2.0 * i as f64 / (FOLLOW_SAMPLES - 1) as f64;
                        let guess = (2.4 + t).rem_euclid(4.0);
                        let foot = toward(&on, c.point(t), guess);
                        let s = prev.map_or(foot, |p| p + (foot - p + 2.0).rem_euclid(4.0) - 2.0);
                        prev = Some(s);
                        (t, s)
                    })
                    .collect()
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut runs = |c: &Curve, pairs: &[(f64, f64)]| {
                unbounded(c, &on, pairs, true, 1e-7, &mut budget, &stop).unwrap()
            };
            let c = quarters(at, 0.6, 2);
            let pairs = feet(&c);
            assert!(pairs.last().is_some_and(|&(_, s)| s > 4.0), "{pairs:?}");
            assert!(runs(&c, &pairs).is_empty());
            let lifted = |x: f64| at(x) + Vec3::new(0.0, 0.0, 1e-3);
            let off = quarters(&lifted, 0.6, 2);
            let left = runs(&off, &feet(&off));
            assert!(length(&left) > 2.0 - 1e-9, "{left:?}");
        });
    }

    /// A line with `spans` equal knot spans, from the origin 8 along x.
    fn dense_line(spans: usize) -> Curve {
        let mut knots = vec![0.0; 2];
        knots.extend((1..spans).map(|i| i as f64 / spans as f64));
        knots.extend([1.0; 2]);
        let pts = (0..=spans)
            .map(|i| [8.0 * i as f64 / spans as f64, 0.0, 0.0])
            .collect();
        let k = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into())
    }

    /// Following a knot-dense curve charges one unit a piece (PF1434): with no limit it costs
    /// a unit per knot span or more; a limit of `n` below that ends it [`Halt::Exhausted`]
    /// having charged `n + 1`, and a stop already set ends it [`Halt::Cancelled`] before any
    /// piece is bounded.
    #[test]
    fn following_a_knot_dense_curve_charges_and_stops() {
        const SPANS: usize = 4096;
        let (c, on) = (dense_line(1), dense_line(SPANS));
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|t| (t, t))
            .collect();
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let runs = unbounded(&c, &on, &pairs, false, 1e-7, &mut all, &stop);
        assert!(matches!(runs.as_deref(), Ok([])), "{runs:?}");
        assert!(all.used() >= SPANS as u64, "{}", all.used());
        let mut short = Budget::new(100);
        let r = unbounded(&c, &on, &pairs, false, 1e-7, &mut short, &stop);
        assert!(matches!(r, Err(Halt::Exhausted)), "{r:?}");
        assert_eq!(short.used(), 101);
        stop.set();
        let mut fresh = Budget::unlimited();
        let r = unbounded(&c, &on, &pairs, false, 1e-7, &mut fresh, &stop);
        assert!(matches!(r, Err(Halt::Cancelled)), "{r:?}");
        assert_eq!(fresh.used(), 0);
    }

    /// A line followed by a knot-dense copy of it whose parameter runs unevenly (its foot of
    /// `c(t)` is `sqrt(t)`): each knot cut is put where the line comes nearest the knot's
    /// point, so every piece is bounded at once, within two units a knot span, and nothing
    /// is left unbounded. With the cut at the linear guess between the samples its end lay
    /// far off the line, each knot piece was halved [`FOLLOW_SPLITS`] times and left a run,
    /// and the limit ran out (PF2426: unlimited, over 16 minutes in a debug build).
    #[test]
    fn an_unevenly_run_knot_dense_curve_is_bounded_at_its_knots() {
        const SPANS: usize = 512;
        let c = dense_line(1);
        let mut knots = vec![0.0; 2];
        knots.extend((1..SPANS).map(|i| i as f64 / SPANS as f64));
        knots.extend([1.0; 2]);
        let pts = (0..=SPANS)
            .map(|i| i as f64 / SPANS as f64)
            .map(|s| [8.0 * s * s, 0.0, 0.0])
            .collect();
        let k = KnotVector::new(1, knots).unwrap();
        let on = Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into());
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|s| (s * s, s))
            .collect();
        let (mut budget, stop) = (Budget::new(2 * SPANS as u64), Stop::new());
        let runs = unbounded(&c, &on, &pairs, false, 1e-7, &mut budget, &stop);
        assert!(matches!(runs.as_deref(), Ok([])), "{runs:?}");
    }

    /// A line followed by a knot-dense copy of it that steps back along it at every other
    /// knot, by half the allowance: the feet of its knots on the line run back and forth, so
    /// a knot's foot can lie past the piece it cuts. That knot is joined to the piece's end
    /// nearest its foot, within the allowance of the line there, and every piece is bounded
    /// within two units a knot span with nothing left. With the cut at the linear guess
    /// between the samples its end lay a knot span off the line, every later knot piece was
    /// cut from that end and halved [`FOLLOW_SPLITS`] times, and the limit ran out (PF2494: a
    /// traced branch crawling into a vertex, 179M units and 18 minutes, undecided).
    #[test]
    fn a_knot_dense_curve_stepping_back_is_bounded_at_its_knots() {
        const SPANS: usize = 512;
        const TOL: f64 = 1e-7;
        let c = dense_line(1);
        let mut knots = vec![0.0; 2];
        knots.extend((1..SPANS).map(|i| i as f64 / SPANS as f64));
        knots.extend([1.0; 2]);
        let pts = (0..=SPANS)
            .map(|i| {
                let s = (i - i % 2) as f64 / SPANS as f64;
                let back = if i % 2 == 1 { 0.5 * TOL } else { 0.0 };
                [8.0 * s - back, 0.0, 0.0]
            })
            .collect();
        let k = KnotVector::new(1, knots).unwrap();
        let on = Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into());
        let pairs: Vec<(f64, f64)> = (0..FOLLOW_SAMPLES)
            .map(|i| i as f64 / (FOLLOW_SAMPLES - 1) as f64)
            .map(|s| (s, s))
            .collect();
        let (mut budget, stop) = (Budget::new(2 * SPANS as u64), Stop::new());
        let runs = unbounded(&c, &on, &pairs, false, TOL, &mut budget, &stop);
        assert!(matches!(runs.as_deref(), Ok([])), "{runs:?}");
    }

    /// What of `c` follows none of `rim`.
    fn beside(c: &Curve, rim: &Bound<'_>) -> Vec<(f64, f64)> {
        let Curve::Nurbs(n) = c else {
            panic!("a traced curve")
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        unshared(
            c,
            n.domain(),
            &[rim],
            1e-7,
            Some(1e-7),
            None,
            &mut budget,
            &stop,
        )
        .unwrap_or_default()
    }

    /// The length in the parameter of what is left.
    fn length(left: &[(f64, f64)]) -> f64 {
        left.iter().map(|(a, b)| b - a).sum()
    }

    /// A traced curve cut at a seam is shorter than the edge it follows: none of it is left
    /// to score, and where the edge ends first, the part past the edge's end is (#24728).
    #[test]
    fn a_curve_inside_a_shared_edge_follows_it() {
        with_rim(|rim, at| {
            let c = quarters(at, 0.25, 1);
            assert!(length(&beside(&c, rim)) < 1e-9);
            let (t0, len) = (rim.over.min(), rim.over.max() - rim.over.min());
            let Some(part) = Extent1d::new(t0 + 0.25 * len, t0 + 0.375 * len) else {
                panic!("a part")
            };
            rim.over = part;
            let past = beside(&c, rim);
            assert_eq!(past.len(), 1);
            assert!(past.iter().all(|&(a, b)| a > 0.0 && b == 1.0));
        });
    }

    /// A closed edge and the curve along it start at different points: an arc over the edge's
    /// start follows it whole, and so does a closed curve begun anywhere, both where the edge
    /// is a closed NURBS curve too. An edge that runs over a closed curve's start leaves the
    /// rest of that curve to score.
    #[test]
    fn a_curve_over_a_closed_edges_start_follows_it() {
        with_rim(|rim, at| {
            let ring = quarters(at, 0.0, 4);
            let Curve::Nurbs(n) = &ring else {
                panic!("a ring")
            };
            for nurbs in [false, true] {
                let (curve, over) = if nurbs {
                    (&ring, n.domain())
                } else {
                    (rim.curve, rim.over)
                };
                let edge = Bound {
                    curve,
                    over,
                    ..*rim
                };
                for (from, n) in [(-0.1, 1), (0.8, 3), (0.3, 4), (0.0, 4)] {
                    let left = beside(&quarters(at, from, n), &edge);
                    assert!(length(&left) < 1e-6, "{nurbs} {from} {n}: {left:?}");
                }
            }
            let (t0, len) = (rim.over.min(), rim.over.max() - rim.over.min());
            let Some(part) = Extent1d::new(t0 + 0.25 * len, t0 + 0.5 * len) else {
                panic!("a part")
            };
            rim.over = part;
            let left = beside(&quarters(at, 0.375, 4), rim);
            assert!((length(&left) - 3.0).abs() < 1e-6, "{left:?}");
        });
    }

    /// A cubic through `pts` (clamped, one span per three controls past the first).
    fn cubic(pts: Vec<[f64; 3]>) -> Curve {
        let spans = pts.len() - 3;
        let mut knots = vec![0.0; 4];
        knots.extend((1..spans).map(|i| i as f64 / spans as f64));
        knots.extend([1.0; 4]);
        let k = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into())
    }

    /// Row PF1931: a traced branch parallel to a diagonal line edge 3.5e-5 to its side over
    /// 20 mm (the six-thick shell's plane/net pairs) is proved apart from the edge's line by
    /// nearly that distance, where no axis-aligned box of a piece longer than about 1e-4 is.
    #[test]
    fn a_branch_beside_a_diagonal_line_edge_is_proved_apart_by_its_hull() {
        let o = Point3::new(8.0, -80.0, 6.0);
        let d = Vec3::new(-28.0, -70.0, 0.0);
        let line = scx_curve::Line::new(o, d).unwrap();
        let u = d * (1.0 / d.length());
        let side = Vec3::new(u.y, -u.x, 0.0);
        let off = 3.508_660_47e-5;
        let at = |t: f64, h: f64| {
            let q = o + u * t + side * h;
            [q.x, q.y, q.z]
        };
        let branch = cubic((0..8).map(|i| at(-1.0 + 3.0 * f64::from(i), off)).collect());
        let (pts, err) = branch.hull_points(0.0, 1.0).unwrap();
        let l = line_apart(&line, &pts, err);
        assert!(l > 0.999 * off && l <= off, "{l:e}");
        // The whole piece's axis box reaches over the line.
        let q = branch.enclose_over(0.0, 1.0);
        assert!(q.x.lo < 8.0 && q.y.hi > -80.0);
    }

    /// The bound does not fire on a piece that crosses the edge's line (one control on the
    /// far side), nor on one that touches it.
    #[test]
    fn a_branch_crossing_or_touching_a_line_edge_is_not_proved_apart() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let line = scx_curve::Line::new(o, Vec3::new(1.0, 1.0, 0.0)).unwrap();
        let crossing = cubic(vec![
            [0.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 1.5, 0.0],
            [3.0, 2.0, 0.0],
            [4.0, 3.9, 0.0],
            [5.0, 4.5, 0.0],
        ]);
        let (pts, err) = crossing.hull_points(0.0, 1.0).unwrap();
        assert_eq!(line_apart(&line, &pts, err), 0.0);
        let touching = cubic(vec![
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 2.0, 0.0],
            [3.0, 4.0, 0.0],
        ]);
        let (pts, err) = touching.hull_points(0.0, 1.0).unwrap();
        assert_eq!(line_apart(&line, &pts, err), 0.0);
        // The same curve moved off the line by 0.5 across it is apart by at most that.
        let moved = cubic(vec![
            [0.0, 1.5, 0.0],
            [1.0, 1.5, 0.0],
            [2.0, 2.5, 0.0],
            [3.0, 4.5, 0.0],
        ]);
        let (pts, err) = moved.hull_points(0.0, 1.0).unwrap();
        let l = line_apart(&line, &pts, err);
        assert!(l > 0.0 && l <= 0.5 / 2.0_f64.sqrt(), "{l:e}");
    }

    /// An arc `1.1e-5` outside a cylinder's rim is proved apart from the rim by the hulls of
    /// its piece and the rim's stretches once the piece is short, by nearly that distance;
    /// a quarter turn of it is not.
    #[test]
    fn an_arc_beside_a_circular_edge_is_proved_apart_by_the_hulls() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("its side")
        };
        let Some(ba) = bounds(side) else {
            panic!("the side's edges")
        };
        let Some((b, rim)) = ba.iter().find_map(|b| match b.curve {
            Curve::Circle(c) => Some((b, *c)),
            _ => None,
        }) else {
            panic!("a rim")
        };
        let d = 1.1e-5;
        let big = rim.radius().mm();
        let Ok(arc) = scx_curve::Circle::new(*rim.frame(), Length::from_mm(big + d), rim.sense())
        else {
            panic!("the arc outside the rim")
        };
        let arc = Curve::Circle(arc);
        let need = 0.5 * d;
        let t0 = b.over.min() + 0.3 * (b.over.max() - b.over.min());
        let stop = Stop::new();
        for (len, apart) in [((d * big).sqrt(), true), (0.5 * PI * big, false)] {
            let t1 = t0 + len / (big + d);
            let (pts, err) = arc.hull_points(t0, t1).unwrap();
            let bx = boxed(arc.enclose_over(t0, t1));
            let mut budget = Budget::unlimited();
            let got = edge_apart(b, Some(&(pts, err)), &bx, need, &mut budget, &stop);
            let Ok(l) = got else { panic!("{len}: {got:?}") };
            if apart {
                assert!(l > need && l <= d * (1.0 + 1e-9), "{len}: {l:e}");
            } else {
                assert!(l <= need, "{len}: {l:e}");
            }
            assert!(
                budget.used() <= APART_STRETCHES as u64,
                "{len}: {} units",
                budget.used()
            );
        }
    }

    /// Boxes apart along two axes are at least the diagonal of their gaps apart; boxes that
    /// meet are not proved apart.
    #[test]
    fn boxes_lower_is_the_gap_diagonal() {
        let b = |a: f64, b: f64| Ivl::new(a, b);
        let x = [b(0.0, 1.0), b(0.0, 1.0), b(0.0, 1.0)];
        let y = [b(4.0, 5.0), b(5.0, 6.0), b(0.5, 2.0)];
        let l = boxes_lower(&x, &y);
        assert!(l <= 5.0 && l > 5.0 * (1.0 - 1e-15), "{l}");
        assert_eq!(
            boxes_lower(&x, &[b(1.0, 2.0), b(0.0, 1.0), b(0.0, 1.0)]),
            0.0
        );
    }

    /// Two adjacent planes of a block meet along the whole supporting line.
    /// Past the shared edge, the line is clear of both faces.
    #[test]
    fn a_piece_past_a_shared_straight_edge_is_outside_its_faces() {
        let draft = generate(Kind::Block, 0, 1).unwrap().draft;
        let (body, _) = draft.finish(&Document::default()).unwrap();
        let edge = body.edges().next().unwrap();
        let mut fins = edge.fins();
        let faces =
            [fins.next().unwrap(), fins.next().unwrap()].map(|fin| body.face(fin.face).unwrap());
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces,
            bounds: faces.map(|face| bounds(face).unwrap()),
            caps: faces.map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let line = scx_curve::Line::through(edge.start().point(), edge.end().point()).unwrap();
        let curve = Curve::Line(line);
        let bound = |a, b| {
            let item = Item::on(&curve, a, b);
            let q = curve.enclose_over(a, b);
            let m = curve.point(0.5 * (a + b));
            pair.outside_trim(
                &item,
                (a, b),
                m,
                &[q.x, q.y, q.z],
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(bound(1.5, 2.).is_some_and(|v| v < -allowed));
        assert!(bound(-1., -0.5).is_some_and(|v| v < -allowed));
        assert_eq!(bound(1., 2.), None);
        assert_eq!(bound(0.5, 2.), None);
    }

    /// Row PF1931: [`Pair::outside_trim`] on a cylinder's cap. A segment in the cap's plane
    /// clear of the cap's rim, its middle proved outside the disc, scores at most minus its
    /// distance from the rim's box; the same segment through the middle of the disc, proved
    /// inside, gets no bound (only a middle proved outside does).
    #[test]
    fn a_piece_outside_a_plane_face_is_bounded_and_one_inside_is_not() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let (Some(ba), Some(bb)) = (bounds(side), bounds(cap)) else {
            panic!("both faces have edges")
        };
        // The rim's box: flat along the cap's normal, a square across it.
        let Some(rim) = bb.first().map(|b| b.bx) else {
            panic!("the cap has a rim")
        };
        let widths = rim.map(|i| i.hi - i.lo);
        let Some(flat) = (0..3).min_by(|&i, &j| widths[i].total_cmp(&widths[j])) else {
            panic!("three axes")
        };
        let (u, w) = ((flat + 1) % 3, (flat + 2) % 3);
        let mid = rim.map(|i| 0.5 * (i.lo + i.hi));
        let r = 0.5 * widths[u];
        let at = |a: f64, b: f64| {
            let mut q = mid;
            q[u] += a;
            q[w] += b;
            q
        };
        let segment = |from: [f64; 3], to: [f64; 3]| {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(NurbsCurve::new(k, vec![from, to], None).unwrap().into())
        };
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces: [side, cap],
            bounds: [ba, bb],
            caps: [side, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let bound = |c: &Curve| {
            let it = Item::on(c, 0.0, 1.0);
            let q = c.enclose_over(0.0, 1.0);
            let bx = [q.x, q.y, q.z];
            let m = c.point(0.5);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let Ok(got) = pair.outside_trim(&it, (0.0, 1.0), m, &bx, &mut budget, &stop) else {
                panic!("the bound is asked")
            };
            got
        };
        // Half a radius past the rim's box, across a fifth of it.
        let out = segment(at(1.5 * r, -0.1 * r), at(1.5 * r, 0.1 * r));
        let Some(v) = bound(&out) else {
            panic!("a piece outside the cap is bounded")
        };
        assert!(v < -0.49 * r && v >= -0.5 * r, "{v} for radius {r}");
        let inside = segment(at(-0.1 * r, 0.0), at(0.1 * r, 0.0));
        assert_eq!(bound(&inside), None);
    }

    /// #655: [`Pair::outside_trim`] for a rim beside a cap in its plane, and for a round section
    /// past the end of a wall. The bound is under the true distance and close to it, at home,
    /// turned, and far from the origin. Nothing is told of a circle that is inside, that meets the
    /// rim, or whose height over the cap is more than its way round it shows.
    #[test]
    fn a_circle_all_along_a_rim_is_outside_only_where_it_is() {
        use scx_num::frame::Sense;
        let doc = Document::default();
        let mm = Length::from_mm;
        let far = 1_048_576.0;
        let (lean, across) = (Vec3::new(1., 2., 3.), Vec3::new(3., 0., -1.));
        for (o, z, x) in [
            (Point3::ORIGIN, Vec3::Z, Vec3::X),
            (Point3::new(3., -7., 11.), lean, across),
            (Point3::new(1e5, -1e5, 1e5), Vec3::Z, Vec3::X),
            (Point3::new(far, far, -far), lean, across),
        ] {
            let frame = Frame::new(o, z, x).unwrap();
            let made = scx_testkit::bodies::made::cylinder(&frame, mm(10.), mm(10.), &doc);
            let body = made.unwrap().body;
            let wall = body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap();
            // `up` along the axis from the foot, `aside` across it, of radius `r`
            let circle = |up: f64, aside: f64, r: f64, sense| {
                let at = o + frame.z().as_vec() * up + frame.x().as_vec() * aside;
                let f = Frame::new(at, frame.z().as_vec(), frame.y().as_vec()).unwrap();
                Curve::Circle(scx_curve::Circle::new(f, mm(r), sense).unwrap())
            };
            for cap in body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            {
                let allowed = 1e-5;
                // (a section is asked of the wall alone: it lies on no cap)
                let of = |faces: [Face<'_>; 2], c: &Curve, target, claim, (a, b): (f64, f64)| {
                    let pair = Pair {
                        body: &body,
                        faces,
                        bounds: faces.map(|face| bounds(face).unwrap()),
                        caps: faces.map(span_of),
                        width: NEAR * allowed * 0.25,
                        allowed,
                        settles: settles(allowed, 0.0),
                        offset: 0.0,
                        kept: Vec::new(),
                        corners: Vec::new(),
                        runs: Vec::new(),
                        trims: band::Trims::default(),
                        claim: 0.0,
                        locals: OnceCell::new(),
                        flat: [None, None],
                    };
                    let it = Item {
                        target,
                        claim,
                        ..Item::on(c, a, b)
                    };
                    let q = c.enclose_over(a, b);
                    let mut budget = Budget::unlimited();
                    let m = c.point(0.5 * (a + b));
                    pair.outside_trim(&it, (a, b), m, &[q.x, q.y, q.z], &mut budget, &Stop::new())
                        .unwrap()
                };
                let ask = |c: &Curve, span| of([wall, cap], c, Target::Against(1), 0.0, span);
                let cut = |c: &Curve, claim, span| of([wall, wall], c, Target::Both, claim, span);
                let Surface::Plane(plane) = cap.surface() else {
                    unreachable!()
                };
                let level = (plane.frame().origin() - o).dot(frame.z().as_vec());
                let whole = (0.0, core::f64::consts::TAU);
                // (what placing a circle far out rounds)
                let slack = 1e-15 * o.to_vec().max_dimension() * 8.0 + 1e-13;
                for sense in [Sense::Forward, Sense::Reversed] {
                    for span in [whole, (1.0, 1.5), (3.0, 6.2)] {
                        for gap in [1e-2, 1e-3, 1e-4, 5e-5, 2e-5] {
                            let rim = circle(level, 0.0, 10.0 + gap, sense);
                            let told = -ask(&rim, span).unwrap();
                            assert!(told <= gap + slack, "{o:?} {gap}: {told}");
                            assert!(told >= 0.99 * gap - 1e3 * slack, "{o:?} {gap}: {told}");
                            // The section past the wall's end.
                            let past = if level > 5.0 {
                                level + gap
                            } else {
                                level - gap
                            };
                            let section = circle(past, 0.0, 10.0, sense);
                            let told = -cut(&section, 0.0, span).unwrap();
                            assert!(told <= gap + slack, "{o:?} {gap}: {told}");
                            // A certificate as large as the radius says nothing of the wall.
                            assert_eq!(cut(&section, 30.0, span), None);
                            // Inside the cap, by as little.
                            let inner = circle(level, 0.0, 10.0 - gap, sense);
                            assert_eq!(ask(&inner, span), None);
                            // Across the wall, inside its ends.
                            let within = if level > 5.0 {
                                level - gap
                            } else {
                                level + gap
                            };
                            let within = circle(within, 0.0, 10.0, sense);
                            assert_eq!(cut(&within, 0.0, span), None);
                            // Higher over the cap than it is outside.
                            let over = circle(level + 4000.0 * gap, 0.0, 10.0 + gap, sense);
                            assert_eq!(ask(&over, span), None);
                        }
                    }
                    // Pushed aside across the rim, and the rim itself.
                    for (gap, aside) in [(1e-3, 2e-3), (1e-4, 1.1e-4), (2e-5, 2e-5), (0.0, 0.0)] {
                        let rim = circle(level, aside, 10.0 + gap, sense);
                        assert_eq!(ask(&rim, whole), None);
                    }
                }
            }
        }
    }

    /// #655: how far a face's trims lie from their edges is read once, a unit a use, and can be
    /// stopped; a grant that ends on the way leaves nothing kept.
    #[test]
    fn a_split_rim_s_reach_is_paid_for_once() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let made = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(10.), mm(10.), &doc);
        let mut draft = made.unwrap().body.into_draft();
        let rims: Vec<_> = draft
            .edges()
            .filter_map(|e| match e.shape() {
                Some(EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    interval,
                }) => Some((e.id(), *interval)),
                _ => None,
            })
            .collect();
        for (id, over) in rims {
            for k in (1..40).rev() {
                let t = over.min() + over.length() * f64::from(k) / 40.0;
                draft.split_edge(id, t).unwrap();
            }
        }
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let zone = body.resolution().zone().mm();
        for face in body.faces() {
            let held = bounds(face).unwrap();
            let uses = face.uses().count() as u64;
            assert!(uses >= 40, "{uses}");
            for grant in [0, 1, uses - 1] {
                let mut short = Budget::new(grant);
                let got = trims_reach(face, &held, zone, &mut short, &Stop::new());
                assert!(matches!(got, Err(Halt::Exhausted)), "{grant}");
                assert!(held.reach.get().is_none(), "{grant}");
            }
            let stop = Stop::new();
            stop.set();
            let mut whole = Budget::new(uses);
            let got = trims_reach(face, &held, zone, &mut whole, &stop);
            assert!(matches!(got, Err(Halt::Cancelled)));
            assert_eq!(whole.used(), 0);
            for _ in 0..2 {
                let got = trims_reach(face, &held, zone, &mut whole, &Stop::new());
                assert_eq!(got.ok().flatten(), Some(zone));
                assert_eq!(whole.used(), uses);
            }
        }
    }

    /// The plane pair pays for the search of the wall's charted rims: with nothing left it has no
    /// box to ask over, and another pair of the same wall, asked over the loose box, pays nothing.
    #[test]
    fn the_plane_pair_must_fund_the_charted_search() {
        let body = scx_record::read_text(
            include_str!("../tests/data/tilted_chamfer.scx.txt"),
            &Document::default(),
            scx_record::Limits::default(),
        )
        .unwrap();
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let stop = Stop::new();
        let mut none = Budget::new(0);
        assert_eq!(
            asked_box(wall, false, &mut none, &stop).unwrap(),
            wall.uv_box()
        );
        assert_eq!(none.used(), 0);
        assert_eq!(asked_box(wall, true, &mut none, &stop).unwrap(), None);
        assert_eq!(none.used(), 1);
        let mut all = Budget::unlimited();
        let tight = asked_box(wall, true, &mut all, &stop).unwrap();
        assert_eq!(tight, wall.uv_enclosure());
        assert!(all.used() > 1);
        stop.set();
        assert!(matches!(
            asked_box(wall, true, &mut all, &stop),
            Err(CheckError::Cancelled)
        ));
    }

    /// Row PF6377: a pair is granted its share of the caller's budget or the cap, the less, and
    /// the grant keeps which: at the cap itself a larger budget grants no more.
    #[test]
    fn a_grant_keeps_whose_limit_it_is() {
        let grant = |units, limit| Grant { units, limit };
        assert_eq!(Grant::of(99, 100), grant(99, Why::Exhausted));
        assert_eq!(Grant::of(100, 100), grant(100, Why::Ceiling));
        assert_eq!(Grant::of(u64::MAX, 100), grant(100, Why::Ceiling));
    }

    /// Row PF6377: a pair left open names its grant's limit wherever a charge failed on it or a
    /// part of it, a refusal and a tie too; with none failed a search's own limit is named as
    /// that, and every other cause is kept.
    #[test]
    fn a_pair_left_open_names_the_limit_that_left_it() {
        let (a, b) = (FaceId::from_raw(0), FaceId::from_raw(1));
        let allowed = Length::from_mm(1e-5);
        let cross = |why| Undecided::FacesCross {
            a,
            b,
            depth: whole(),
            allowed,
            why,
        };
        let touch = |why| Undecided::ShellsTouch { a, b, allowed, why };
        let refused = Undecided::SsiRefused {
            a,
            b,
            cause: SsiError::Procedural { operand: 1 },
        };
        let tied = Undecided::FacesTangent {
            a,
            b,
            edge: EdgeId::from_raw(0),
        };
        let named = |mut open: Undecided, lost| {
            name_the_limit(&mut open, lost, 1e-5);
            open
        };
        for limit in [Why::Exhausted, Why::Ceiling] {
            for open in [
                cross(Why::Exhausted),
                cross(Why::AtAllowance),
                refused,
                tied,
            ] {
                assert_eq!(named(open, Some(limit)), cross(limit));
            }
            assert_eq!(named(touch(Why::Tangent), Some(limit)), touch(limit));
        }
        assert_eq!(named(cross(Why::Exhausted), None), cross(Why::Ceiling));
        assert_eq!(named(touch(Why::Exhausted), None), touch(Why::Ceiling));
        for open in [cross(Why::AtAllowance), refused, tied] {
            assert_eq!(named(open, None), open);
        }
    }

    /// Row PF2446: a branch whose certificate claims a third of its claim past the allowance
    /// (shell/26766: 4.3e-3 against 1e-5, the cylinder beside the round's offset along their
    /// tangent edge) is held at its own width once its two ends, both read on it, lie within
    /// it, even where the best lower end was read on a tight item. Here a cylinder's side
    /// against itself: a tight arc on it (claim 0) and a loose one (claim 0.01) `1e-4` off it,
    /// each 1e-7 inside the bottom rim. Before, the loose arc's top piece was held to the
    /// tight arc's width, which its distance overshoots for every cut, and cut until
    /// [`PIECES`] pieces were held.
    #[test]
    fn a_loose_branch_beside_a_tight_one_is_held_at_its_own_width() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("a cylinder has a side")
        };
        let Some(ba) = bounds(side) else {
            panic!("the side has edges")
        };
        let rims: Vec<(scx_curve::Circle, Extent1d)> = ba
            .iter()
            .filter_map(|b| match b.curve {
                Curve::Circle(c) => Some((*c, b.over)),
                _ => None,
            })
            .collect();
        let [(rim, over), (other, _)] = rims[..] else {
            panic!("the side has two rims")
        };
        let f = rim.frame();
        let Some(inward) = (other.frame().origin() - f.origin()).normalized() else {
            panic!("the rims are apart")
        };
        // The rim moved `h` towards the other rim, its radius `dr` larger.
        let arc = |h: f64, dr: f64| {
            let frame = Frame::new(
                f.origin() + inward.as_vec() * h,
                f.z().as_vec(),
                f.x().as_vec(),
            );
            let r = Length::from_mm(rim.radius().mm() + dr);
            let c = frame.and_then(|g| scx_curve::Circle::new(g, r, rim.sense()).ok());
            let Some(c) = c else { panic!("an arc") };
            Curve::Circle(c)
        };
        let quarter = 0.25 * (over.max() - over.min());
        let (tight, loose) = (arc(1e-7, 0.0), arc(1e-7, 1e-4));
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces: [side, side],
            bounds: [ba.clone(), ba],
            caps: [side, side].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.01),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.01,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let a = over.min() + quarter;
        let items = [
            Item::on(&tight, a, a + quarter),
            Item {
                claim: 0.01,
                ..Item::on(&loose, a + quarter, a + 2.0 * quarter)
            },
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = pair.search(&items, allowed, &mut budget, &stop);
        assert!(
            matches!(
                got,
                Ok(Outcome::Open {
                    why: Why::AtAllowance,
                    ..
                })
            ),
            "{got:?}"
        );
        assert!(budget.used() < 1000, "{} units", budget.used());
        // The hold's premise: no cut of the loose arc scores at or under the allowance, to
        // a sixty-fourth of its span; the tight arc's pieces do at once.
        let (lo, hi) = (a + quarter, a + 2.0 * quarter);
        for k in 0..64 {
            let w = (hi - lo) / 64.0;
            let (s0, s1) = (lo + w * f64::from(k), lo + w * f64::from(k + 1));
            let Ok((_, _, pc)) = pair.piece(&items, 1, s0, s1, &mut budget, &stop) else {
                panic!("a piece is scored")
            };
            assert!(pc.upper > allowed, "{} at {s0}..{s1}", pc.upper);
            assert!(
                pair.held(&pc, 0.01),
                "{} {} at {s0}..{s1}",
                pc.lower,
                pc.upper
            );
        }
        let Ok((_, _, pc)) = pair.piece(&items, 0, a, a + quarter, &mut budget, &stop) else {
            panic!("a piece is scored")
        };
        assert!(pc.upper <= allowed, "{}", pc.upper);
    }

    /// Row PF2062: a line in a disc's plane tangent to its rim at a vertex the faces share
    /// lies within the allowance of the disc for about `sqrt(2 R a)` from it, past the
    /// vertex's radius: the touch search reports it, and the tangent hold holds it at the
    /// vertex. A second item that truly touches the disc inside the hold's radius (a short
    /// piece within it, well inside the disc) is still reported: the hold is the tangent
    /// item's own.
    #[test]
    fn a_line_tangent_to_a_rim_at_a_shared_vertex_is_held_there_alone() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let Some(cap) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
        else {
            panic!("a cylinder has a cap")
        };
        let Some(bb) = bounds(cap) else {
            panic!("the cap has edges")
        };
        let Some((Curve::Circle(rim), at)) = bb.first().map(|b| (b.curve, b.over.min())) else {
            panic!("the cap's rim is a circle")
        };
        let (centre, n) = (rim.frame().origin(), rim.frame().z().as_vec());
        let v = rim.point(at);
        let Some(u) = n.cross(v - centre).normalized() else {
            panic!("a tangent")
        };
        let (u, big_r) = (u.as_vec(), rim.radius().mm());
        let allowed = 1e-5;
        let rv = body.resolution().zone().mm() + 2.0 * allowed;
        let pair = Pair {
            body: &body,
            faces: [cap, cap],
            bounds: [bb.clone(), bb],
            caps: [cap, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(v, rv)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let reach = (2.0 * big_r * allowed).sqrt();
        let Ok(tangent) = scx_curve::Line::new(v, u) else {
            panic!("a line")
        };
        let tangent = Curve::Line(tangent);
        let item = Item::on(&tangent, -10.0 * reach, 10.0 * reach);
        // Without the hold, the band past the vertex's radius is a touch.
        let bare = pair.search(&[item], allowed, &mut budget, &stop);
        assert!(matches!(bare, Ok(Outcome::Over { .. })), "{bare:?}");
        let hold = pair.tangent_hold(&item, &mut budget, &stop);
        let Ok(Some((q, r))) = hold else {
            panic!("{hold:?}")
        };
        assert_eq!(q, v);
        assert!(r > reach && r < 10.0 * reach, "{r} vs {reach}");
        let held = pair.touch(&[item], &[], &mut budget, &stop);
        assert!(matches!(held, Ok(Outcome::Clean)), "{held:?}");
        // A short piece a third of the hold's radius inside the disc, across the radius
        // there: it is in the disc by far more than the allowance.
        let inward = (centre - v)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec);
        let Some(inward) = inward else {
            panic!("inward")
        };
        let Ok(chord) = scx_curve::Line::new(v + inward * (r / 3.0), u) else {
            panic!("a line")
        };
        let chord = Curve::Line(chord);
        let second = Item::on(&chord, -r / 10.0, r / 10.0);
        let both = pair.touch(&[item, second], &[], &mut budget, &stop);
        assert!(matches!(both, Ok(Outcome::Over { .. })), "{both:?}");
    }

    /// Row PF2062 widened (12-08): an ellipse in a disc's plane tangent to its rim at a vertex
    /// the faces share, outside it (a cylinder slid along its axis meets the disc's plane so,
    /// a sphere's face slid aslant): the ellipse about the rim's centre with semi-axes `R`
    /// towards the vertex and `3 R` along the rim's tangent, whose curvature there is
    /// `R / (3R)^2`, below the rim's. It lies within the allowance of the disc for about
    /// `sqrt(2 R' a)`, `R' = 9 R / 8`, past the vertex's radius: the touch search reports it,
    /// and the hold holds it at the vertex. Still reported: an ellipse bending into the disc
    /// (curvature past the rim's, `3 R` towards the vertex and `R` along the tangent shifted
    /// to pass through it), a held ellipse with a second item truly inside the disc within
    /// the hold, and an ellipse so close to the rim (`R (1 + 1e-9)` along the tangent) that
    /// it touches it again at the far side within the reach its curvature would ask: no hold
    /// is granted there, since its distance from the centre does not grow over that reach.
    #[test]
    fn an_ellipse_tangent_to_a_rim_at_a_shared_vertex_is_held_there_alone() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let Some(cap) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
        else {
            panic!("a cylinder has a cap")
        };
        let Some(bb) = bounds(cap) else {
            panic!("the cap has edges")
        };
        let Some((Curve::Circle(rim), at)) = bb.first().map(|b| (b.curve, b.over.min())) else {
            panic!("the cap's rim is a circle")
        };
        let (centre, n) = (rim.frame().origin(), rim.frame().z().as_vec());
        let v = rim.point(at);
        let big_r = rim.radius().mm();
        let allowed = 1e-5;
        let rv = body.resolution().zone().mm() + 2.0 * allowed;
        let pair = Pair {
            body: &body,
            faces: [cap, cap],
            bounds: [bb.clone(), bb],
            caps: [cap, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(v, rv)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let Some(radial) = (v - centre).normalized() else {
            panic!("a radial")
        };
        let radial = radial.as_vec();
        // The ellipse about `o` with semi-axis `sx` along the radial (its angle 0 at
        // `o + sx radial`) and `sy` along the tangent.
        let ellipse = |o: Point3, sx: f64, sy: f64| {
            let frame = Frame::new(o, n, radial).ok_or(()).and_then(|f| {
                scx_curve::Ellipse::new(
                    f,
                    Length::from_mm(sx),
                    Length::from_mm(sy),
                    scx_num::frame::Sense::Forward,
                )
                .map_err(|_| ())
            });
            let Ok(e) = frame else { panic!("an ellipse") };
            Curve::Ellipse(e)
        };
        let reach = (2.0 * big_r * allowed).sqrt();
        let span = |sy: f64| 10.0 * reach / sy;
        let wide = ellipse(centre, big_r, 3.0 * big_r);
        let item = Item::on(&wide, -span(3.0 * big_r), span(3.0 * big_r));
        let bare = pair.search(&[item], allowed, &mut budget, &stop);
        assert!(matches!(bare, Ok(Outcome::Over { .. })), "{bare:?}");
        let hold = pair.tangent_hold(&item, &mut budget, &stop);
        let Ok(Some((q, r))) = hold else {
            panic!("{hold:?}")
        };
        assert_eq!(q, v);
        assert!(r > reach && r < 10.0 * reach, "{r} vs {reach}");
        let held = pair.touch(&[item], &[], &mut budget, &stop);
        assert!(matches!(held, Ok(Outcome::Clean)), "{held:?}");
        // Bending into the disc: curvature `3 R / R^2` past the rim's.
        let tight = ellipse(v - radial * (3.0 * big_r), 3.0 * big_r, big_r);
        let into = Item::on(&tight, -span(big_r), span(big_r));
        let hold = pair.tangent_hold(&into, &mut budget, &stop);
        assert!(matches!(hold, Ok(None)), "{hold:?}");
        let got = pair.touch(&[into], &[], &mut budget, &stop);
        assert!(matches!(got, Ok(Outcome::Over { .. })), "{got:?}");
        // A second item truly inside the disc within the hold.
        let Some(u) = n.cross(radial).normalized() else {
            panic!("a tangent")
        };
        let Ok(chord) = scx_curve::Line::new(v - radial * (r / 3.0), u.as_vec()) else {
            panic!("a line")
        };
        let chord = Curve::Line(chord);
        let second = Item::on(&chord, -r / 10.0, r / 10.0);
        let both = pair.touch(&[item, second], &[], &mut budget, &stop);
        assert!(matches!(both, Ok(Outcome::Over { .. })), "{both:?}");
        // Nearly the rim: it touches again at the far side, inside the reach its relative
        // curvature asks; no hold, and the touch is reported.
        let near = ellipse(centre, big_r, big_r * (1.0 + 1e-9));
        let whole = Item::on(&near, -PI, PI);
        let hold = pair.tangent_hold(&whole, &mut budget, &stop);
        assert!(matches!(hold, Ok(None)), "{hold:?}");
        let got = pair.touch(&[whole], &[], &mut budget, &stop);
        assert!(!matches!(got, Ok(Outcome::Clean)), "{got:?}");
    }

    /// Row PF2077: a line through a corner of a face, leaving it outside its corner at 20
    /// degrees from one rim, lies within the allowance of the face for about `a / sin 20deg`
    /// from the vertex, past the vertex's radius: the touch search reports it, and the wedge
    /// hold, proved on the face's own distance, holds it at the vertex. A second item truly
    /// inside the face within the hold is still reported (the hold is the line's own), and a
    /// line leaving into the corner gets no hold.
    #[test]
    fn a_line_leaving_a_corner_outside_the_face_is_held_there_alone() {
        let doc = Document::default();
        let Some(frame) = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X) else {
            panic!("frame")
        };
        let Ok(made) = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let body = made.body;
        let Some(face) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
        else {
            panic!("a block has a plane face")
        };
        let Some(bb) = bounds(face) else {
            panic!("the face has edges")
        };
        let Some(q) = bb.first().map(|b| b.curve.point(b.over.min())) else {
            panic!("a corner")
        };
        let allowed = 1e-5;
        let rv = body.resolution().zone().mm() + 2.0 * allowed;
        let pair = Pair {
            body: &body,
            faces: [face, face],
            bounds: [bb.clone(), bb],
            caps: [face, face].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(q, rv)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let Some([t1, t2]) = pair.rims_at(0, q, rv - allowed) else {
            panic!("two rims at the corner")
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let turn = |deg: f64, away: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            t1 * c + t2 * (away * s)
        };
        let Ok(out) = scx_curve::Line::new(q, turn(20.0, -1.0)) else {
            panic!("a line")
        };
        let out = Curve::Line(out);
        let reach = allowed / fmath::sin(20.0_f64.to_radians());
        let item = Item::on(&out, 0.0, 100.0 * reach);
        // Without the hold, the stretch past the vertex's radius is a touch.
        let bare = pair.search(&[item], allowed, &mut budget, &stop);
        assert!(matches!(bare, Ok(Outcome::Over { .. })), "{bare:?}");
        let hold = pair.wedge_hold(&item, &mut budget, &stop);
        let Ok(Some((at, r))) = hold else {
            panic!("{hold:?}")
        };
        assert_eq!(at, q);
        // The face lies on one side of its rim's line and the item leaves by the other, so the
        // whole item is held.
        assert!(r > 100.0 * reach, "{r} vs {reach}");
        let held = pair.touch(&[item], &[], &mut budget, &stop);
        assert!(matches!(held, Ok(Outcome::Clean)), "{held:?}");
        // A short piece across the corner's bisector, inside the other item's hold: in the face by
        // more than the allowance.
        let Ok(chord) = scx_curve::Line::new(q + turn(45.0, 1.0) * (3.0 * rv), t1 - t2) else {
            panic!("a line")
        };
        let chord = Curve::Line(chord);
        let second = Item::on(&chord, -rv / 10.0, rv / 10.0);
        let both = pair.touch(&[item, second], &[], &mut budget, &stop);
        assert!(matches!(both, Ok(Outcome::Over { .. })), "{both:?}");
        // A line leaving into the corner: no hold.
        let Ok(inward) = scx_curve::Line::new(q, turn(30.0, 1.0)) else {
            panic!("a line")
        };
        let inward = Curve::Line(inward);
        let into = Item::on(&inward, 0.0, 100.0 * reach);
        let none = pair.wedge_hold(&into, &mut budget, &stop);
        assert!(matches!(none, Ok(None)), "{none:?}");
    }

    /// Row PF6386: the step from a point near two planes to their line is bounded from above at a small
    /// angle too, where the rounded cross product comes out too long: the sine of these normals is
    /// 1.00000000000002e-6 and comes out 1.00000000003e-6, and the step is 6e-18 over the share.
    #[test]
    fn the_step_to_the_line_of_two_planes_is_bounded_at_a_small_angle() {
        let m = Vec3::new(0.982_004_235_117_270_3, 0.188_858_894_976_500_57, 0.0);
        let n = Vec3::new(0.982_004_046_257_884_3, 0.188_859_876_980_641_27, 0.0);
        let off = 3.125_000_000_086_736_6e-13;
        // From the stored components in 60 digits.
        let truth = 6.250_000_000_061_859e-7;
        let share = 1e-5 * WITHIN;
        for pair in [[m, n], [n, m], [m, n * -1.0]] {
            let rounded = 2.0 * off / pair[0].cross(pair[1]).length() * (1.0 + 16.0 * f64::EPSILON);
            assert!(rounded <= share, "the control: {rounded:e}");
            let Some(step) = line_step(pair, off) else {
                panic!("the planes are at an angle")
            };
            assert!(step >= truth && step > share, "{step:e}");
            assert!(step <= truth * (1.0 + 1e-8), "{step:e}");
            // Exact planes have nothing to step over.
            assert_eq!(line_step(pair, 0.0), Some(0.0));
        }
        // Parallel, and at an angle no enclosure tells from none.
        let near = Vec3::new(m.x, m.y.next_up(), 0.0);
        assert_eq!(line_step([m, m], 0.0), None);
        assert_eq!(line_step([m, m], off), None);
        assert_eq!(line_step([m, near], off), None);
        assert_eq!(line_step([m, near], 0.0), Some(0.0));
    }

    /// Row `PF7719`: every point of a plane within `off` of a sphere is as near the circle, or the
    /// centre's foot, as [`ring`] says: read at the two radii such points end at, worked out as
    /// `(R +- off - h)(R +- off + h)`, whose factors lose nothing where the plane is near the top.
    #[test]
    fn a_planes_points_near_a_sphere_are_within_the_ring() {
        let r = 6.0_f64;
        let ball = scx_surface::Sphere::new(
            Frame::WORLD,
            Length::from_mm(r),
            scx_num::frame::Sense::Forward,
        )
        .unwrap_or_else(|_| panic!("ball"));
        for h in [0.0, 1.5, -4.0, r - 1e-3, r - 1e-9, r, r + 1e-9] {
            let at = Point3::new(3.0, -2.0, h);
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap_or_else(|| panic!("frame"));
            for off in [0.0, 1e-13, 1e-7, 1e-4] {
                let radius = |d: f64| {
                    let up = f64::abs(h);
                    ((r + d - up) * (r + d + up)).max(0.0).sqrt()
                };
                let (inner, rho, outer) = (radius(-off), radius(0.0), radius(off));
                let slack = 1e-9 * off + 1e-13;
                match ring(&scx_surface::Plane::new(frame), &ball, off) {
                    Ring::Within(step) => {
                        assert!(inner > 0.0, "{h} {off}: cut short of the sphere");
                        let far = (outer - rho).max(rho - inner);
                        assert!(step + slack >= far, "{h} {off}: {step} for {far}");
                        assert!(step <= 1.01 * far + 1e-7, "{h} {off}: {step} for {far}");
                    }
                    Ring::About(about) => {
                        assert!(inner < 1e-6, "{h} {off}: the plane cuts the sphere");
                        assert!(about + slack >= outer, "{h} {off}: {about} for {outer}");
                    }
                }
            }
        }
    }

    /// Row PF6386: two flat faces are asked as their planes where twice the nets' distance off them,
    /// over the sine of their angle, is within the share: exact nets at a sine of 0.5 and 0.01, a net
    /// with a corner 1e-7 off (2.5e-8 to 1e-7 off any plane) at 0.5 and not at 0.01, where its points
    /// may be 5e-6 along from the line. The pieces' claims hold that distance.
    #[test]
    fn flat_nets_are_asked_as_planes_where_their_line_is_near_enough() {
        use scx_testkit::bodies::made::Span;
        let doc = Document::default();
        let square = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let ring: Vec<_> = (0..4)
            .filter_map(|i| Some((square.get(i)?, square.get((i + 1) % 4)?)))
            .map(|(a, b)| {
                let at = |q: &[f64; 2]| Point2::new(q[0], q[1]);
                scx_planar::Segment::line(at(a), at(b))
            })
            .collect();
        let Ok(region) = scx_planar::Region::new(ring, vec![], doc.resolution()) else {
            panic!("a region")
        };
        // A plate whose far face passes through the origin, its normal `sin` from z, that face a
        // net with one corner `up` off.
        let plate = |sin: f64, up: f64| {
            let z = Vec3::new(0.0, -sin, (1.0 - sin * sin).sqrt());
            let Some(frame) = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::X) else {
                panic!("a frame")
            };
            let span = Span::new(Length::from_mm(-1.0), Length::from_mm(0.0));
            let made = scx_testkit::bodies::made::extrude(&region, &frame, span, &doc);
            let Ok(made) = made else { panic!("a plate") };
            let far = |f: &Face<'_>| match f.surface() {
                Surface::Plane(p) => {
                    let n = p.frame().z().as_vec();
                    n.cross(z).length() < 1e-9 && (p.frame().origin().to_vec()).dot(z).abs() < 1e-9
                }
                _ => false,
            };
            let Some(face) = made.body.faces().find(far) else {
                panic!("a far face")
            };
            let id = face.id();
            let Some(bx) = face.uv_box() else {
                panic!("a box")
            };
            let (lo, hi) = (bx.min(), bx.max());
            let points = [
                (lo.x, lo.y, up),
                (lo.x, hi.y, 0.0),
                (hi.x, lo.y, 0.0),
                (hi.x, hi.y, 0.0),
            ]
            .map(|(u, v, up)| face.surface().point(Point2::new(u, v)) + z * up)
            .map(|p| [p.x, p.y, p.z]);
            let knots = |lo: f64, hi: f64| KnotVector::new(1, vec![lo, lo, hi, hi]);
            let (Ok(ku), Ok(kv), Ok(net)) = (
                knots(lo.x, hi.x),
                knots(lo.y, hi.y),
                scx_nurbs_surface::Net::new(2, 2, points.to_vec()),
            ) else {
                panic!("a net")
            };
            let Ok(net) = NurbsSurface::new(ku, kv, net, None) else {
                panic!("a surface")
            };
            let mut draft = made.body.into_draft();
            let Some(f) = draft.face_mut(id) else {
                panic!("the face")
            };
            f.surface = Surface::Nurbs(Arc::new(net));
            let Ok((body, _)) = draft.finish(&doc) else {
                panic!("a body")
            };
            (body, id)
        };
        let (flat, flat_id) = plate(0.0, 0.0);
        let allowed = 1e-5;
        for (sin, up, asked) in [
            (0.5, 0.0, true),
            (0.01, 0.0, true),
            (0.5, 1e-7, true),
            (0.01, 1e-7, false),
        ] {
            let (other, id) = plate(sin, up);
            let (Some(a), Some(b)) = (flat.face(flat_id), other.face(id)) else {
                panic!("the faces")
            };
            let (Some(ea), Some(eb)) = (a.uv_box(), b.uv_box()) else {
                panic!("boxes")
            };
            let acc = doc.resolution().zone_accuracy();
            let found = crossing_planes(
                [(a, ea), (b, eb)],
                allowed,
                [acc, acc],
                doc.resolution(),
                &Stop::new(),
                &mut Budget::unlimited(),
            );
            assert_eq!(found.is_some(), asked, "{sin} {up}");
            let Some((Intersection::Pieces { curves, .. }, _, off)) = found else {
                continue;
            };
            assert_eq!(curves.len(), 1, "{sin} {up}");
            assert!(off >= 0.25 * up && off <= up + 1e-12, "{sin} {up} {off}");
            for c in &curves {
                let near = c.near.mm();
                assert!(near >= 2.0 * off / sin, "{sin} {up} {near}");
                assert!(near <= allowed * WITHIN + 1e-9, "{sin} {up} {near}");
            }
        }
    }

    /// How far the touch of a line is held at the corner `(0, 0)` of a flat face, a polygon with
    /// polygons for holes, against an allowance of 0.01: the line `(sqrt(1 - y y), y)`, asked over
    /// `0..0.7` from its foot, which is `past` allowances from the corner toward `(-y, sqrt(1 - y y))`.
    fn corner_hold(outer: &[[f64; 2]], holes: &[&[[f64; 2]]], y: f64, past: f64) -> Option<f64> {
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::Span;
        let doc = Document::default();
        let ring = |p: &[[f64; 2]]| {
            let at = |q: &[f64; 2]| Point2::new(q[0], q[1]);
            let next = p.iter().cycle().skip(1);
            let sides = p.iter().zip(next);
            sides
                .map(|(a, b)| Segment::line(at(a), at(b)))
                .collect::<Vec<_>>()
        };
        let holes = holes.iter().map(|h| ring(h)).collect();
        let Ok(region) = Region::new(ring(outer), holes, doc.resolution()) else {
            panic!("a region")
        };
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let made = scx_testkit::bodies::made::extrude(&region, &Frame::WORLD, span, &doc);
        let Ok(made) = made else { panic!("a plate") };
        let body = made.body;
        let top = body
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 0.5));
        let Some(face) = top else {
            panic!("a top face")
        };
        let Some(bb) = bounds(face) else {
            panic!("the face has edges")
        };
        let (allowed, q) = (0.01, Point3::new(0.0, 0.0, 1.0));
        let pair = Pair {
            body: &body,
            faces: [face, face],
            bounds: [bb.clone(), bb],
            caps: [face, face].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(q, 3.0 * allowed)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let x = (1.0 - y * y).sqrt();
        let foot = q + Vec3::new(-y, x, 0.0) * (past * allowed);
        let Ok(line) = scx_curve::Line::new(foot, Vec3::new(x, y, 0.0)) else {
            panic!("a line")
        };
        let line = Curve::Line(line);
        let hold = pair.wedge_hold(&Item::on(&line, 0.0, 0.7), &mut budget, &stop);
        let Ok(hold) = hold else { panic!("{hold:?}") };
        hold.map(|(_, r)| r)
    }

    /// Row PF6758: a line into the corner of a square, at 0.1 to a rim, that passes over a hole and
    /// comes back over the face. A point of it in the hole is outside the face and yet no way out
    /// of the corner: nothing is held, though both rims' half-planes hold the whole face. A line
    /// out past the same rim is held whole, and so is one that starts out there; one that starts
    /// 0.9 of the allowance inside runs over the face to 8.96 allowances from the corner before it
    /// is out, a touch beside the vertex, and is not held.
    #[test]
    fn a_line_over_a_hole_beside_the_corner_is_not_held() {
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let hole = [[0.34, 0.025], [0.45, 0.025], [0.45, 0.075], [0.34, 0.075]];
        let hold = |y: f64, past: f64| corner_hold(&square, &[&hole], y, past);
        for past in [0.0, 0.9] {
            assert_eq!(hold(0.1, past), None, "{past}");
        }
        for past in [0.0, -0.9] {
            assert!(hold(-0.1, past).is_some_and(|r| r > 0.7), "{past}");
        }
        for past in [0.2, 0.9] {
            assert_eq!(hold(-0.1, past), None, "{past}");
        }
        // Slower than the sampled steps prove, and still out before the rim's end.
        assert!(hold(-0.014, 0.0).is_some_and(|r| r > 0.7));
        assert_eq!(hold(-0.014, 0.9), None);
    }

    /// The same where the face comes back past the corner's half-plane, 0.5 along the rim, and at a
    /// corner of three quarters of a turn: the line is held as far as the corner's two rims stay
    /// nearer than the other edges, where it is out of the face from the vertex on, and not at all
    /// where it first runs over the face.
    #[test]
    fn a_line_leaving_one_corner_of_a_bent_face_is_held_there_alone() {
        let step = [
            [0.0, 0.0],
            [0.5, 0.0],
            [0.5, -0.5],
            [1.0, -0.5],
            [1.0, 1.0],
            [0.0, 1.0],
        ];
        let r = corner_hold(&step, &[], -0.1, 0.0);
        assert!(r.is_some_and(|r| r > 0.4 && r < 0.5), "{r:?}");
        assert_eq!(corner_hold(&step, &[], -0.1, 0.9), None);
        let bent = [
            [0.0, 0.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 0.0],
        ];
        let r = corner_hold(&bent, &[], 0.1, 0.0);
        assert!(r.is_some_and(|r| r > 0.7), "{r:?}");
        assert_eq!(corner_hold(&bent, &[], 0.1, -0.9), None);
        assert_eq!(corner_hold(&bent, &[], -0.1, 0.0), None);
    }

    /// A boundary scored against a face of a surface the pair shares (module doc, "Coincident
    /// surfaces", row PF2399) is no crossing where it lies off that face's surface by more
    /// than the allowance, whatever its distance from the face's edges: a capped cylinder's
    /// bottom cap, as its NURBS image, against a line across the inside at half height, a
    /// radius and more off the wall, scores clean (against the cap and against the wall), and
    /// the same line moved down onto the cap, inside it, still crosses: the cut takes only
    /// what lies off the surface. From an imported pair (`StealthChanger` 26809 under the STEP
    /// Source mode) whose rim 2.4 mm off a plane was found crossing it 2.4 mm deep, and whose
    /// plane's far edges, 40 mm off the NURBS face, never settled.
    #[test]
    fn a_boundary_off_the_other_face_s_surface_is_no_crossing() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        // The caps' middles.
        let middles: Vec<(FaceId, Point3)> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .filter_map(|f| Some((f.id(), f.bounding_box()?)))
            .map(|(id, b)| (id, b.min().midpoint(b.max())))
            .collect();
        let (Some(&(bottom, low)), Some(&(_, top))) = (middles.first(), middles.get(1)) else {
            panic!("two caps")
        };
        let image = body
            .face(bottom)
            .and_then(|f| f.surface().to_nurbs(&f.uv_box()?).ok());
        let Some(image) = image else {
            panic!("the cap's NURBS image")
        };
        let mut d = body.clone().into_draft();
        if let Some(f) = d.face_mut(bottom) {
            f.surface = Surface::Nurbs(Arc::new(image));
        }
        let Ok((body, _)) = d.finish(&Document::default()) else {
            panic!("the cap as NURBS")
        };
        let (Some(cap), Some(wall)) = (
            body.face(bottom),
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_))),
        ) else {
            panic!("a cap and a wall")
        };
        let (Some(bc), Some(bw)) = (bounds(cap), bounds(wall)) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-2;
        let pair = Pair {
            body: &body,
            faces: [cap, wall],
            bounds: [bc, bw],
            caps: [cap, wall].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let Surface::Cylinder(c) = wall.surface() else {
            panic!("a cylinder")
        };
        // Across the axis, half a radius long.
        let along = c.frame().x().as_vec() * (0.5 * c.radius().mm());
        let across = |at: Point3| {
            let Ok(l) = scx_curve::Line::new(at - along * 0.5, along) else {
                panic!("a line")
            };
            Curve::Line(l)
        };
        let verdict = |curve: &Curve, k: usize| {
            let items = [Item {
                target: Target::Against(k),
                ..Item::on(curve, 0.0, 1.0)
            }];
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            pair.search(&items, allowed, &mut budget, &stop)
        };
        let (middle, on) = (across(low.midpoint(top)), across(low));
        for k in [0, 1] {
            let got = verdict(&middle, k);
            assert!(matches!(got, Ok(Outcome::Clean)), "{k} {got:?}");
        }
        let got = verdict(&on, 0);
        assert!(
            matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > allowed),
            "{got:?}"
        );
    }

    /// A boundary scored against a plane face is scored by its foot's depth in the face too
    /// (module doc, "Coincident surfaces", row PF2399 slice 2). On a unit block's top face:
    /// a line rising straight up from just inside the face's edge (its foot a tenth of the
    /// allowance in) to twice the allowance above it is clean, though its distance from the
    /// edge reaches the allowance while it is still within the allowance of the plane (by
    /// `sd` alone it was left open, [0.0051, 0.0100] at the cut's precision); a line across
    /// the face half the allowance above
    /// it still crosses, as deep as its foot. From `StealthChanger` 26809 under the STEP
    /// Source mode, whose NURBS face's rim rises over a plane face's edge so.
    #[test]
    fn a_boundary_rising_over_a_plane_face_s_edge_is_scored_by_its_foot() {
        let doc = Document::default();
        let Some(frame) = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ) else {
            panic!("frame")
        };
        let Ok(made) = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc)
        else {
            panic!("block")
        };
        let body = &made.body;
        let Some(bb) = body.bounding_box() else {
            panic!("the block's box")
        };
        // The plane face whose normal is along `axis` (0 x, 2 z) at the box's far side.
        let far_face = |axis: usize| {
            body.faces().find(|f| {
                let Surface::Plane(pl) = f.surface() else {
                    return false;
                };
                let (o, n) = (pl.frame().origin(), pl.frame().z().as_vec());
                let (oc, nc, mid) = match axis {
                    0 => (o.x, n.x, bb.mid().x),
                    _ => (o.z, n.z, bb.mid().z),
                };
                nc.abs() > 0.99 && oc > mid
            })
        };
        let level = |f: Face<'_>| match f.surface() {
            Surface::Plane(pl) => pl.frame().origin(),
            _ => Point3::ORIGIN,
        };
        let (Some(top), Some(side)) = (far_face(2), far_face(0)) else {
            panic!("the top and a side")
        };
        let (Some(bt), Some(bs)) = (bounds(top), bounds(side)) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-2;
        let pair = Pair {
            body,
            faces: [top, side],
            bounds: [bt, bs],
            caps: [top, side].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let line = |from: Point3, d: Vec3| {
            let Ok(l) = scx_curve::Line::new(from, d) else {
                panic!("a line")
            };
            Curve::Line(l)
        };
        let verdict = |curve: &Curve| {
            let items = [Item {
                target: Target::Against(0),
                ..Item::on(curve, 0.0, 1.0)
            }];
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            pair.search(&items, allowed, &mut budget, &stop)
        };
        let (hi, mid) = (Point3::new(level(side).x, 0.0, level(top).z), bb.mid());
        let rise = line(
            Point3::new(hi.x - 0.1 * allowed, mid.y, hi.z),
            Vec3::new(0.0, 0.0, 2.0 * allowed),
        );
        let got = verdict(&rise);
        assert!(matches!(got, Ok(Outcome::Clean)), "{got:?}");
        let low = bb.min();
        let across = line(
            Point3::new(low.x + 0.2 * (hi.x - low.x), mid.y, hi.z + 0.5 * allowed),
            Vec3::new(0.6 * (hi.x - low.x), 0.0, 0.0),
        );
        let got = verdict(&across);
        assert!(
            matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > 0.2),
            "{got:?}"
        );
    }

    /// A boundary scored against a curved face is scored by its foot's depth in the face
    /// too, at the point (module doc, "Coincident surfaces", row PF2547). Beside a cylinder
    /// wall's rim: a short line 0.95 of the allowance off the wall, its foot 0.4 of it inside
    /// the rim, lies about 1.03 allowances from the rim edge in space, which proved it
    /// crossing; its foot's depth is under the allowance, so it is no longer found so. A line
    /// half the allowance off the wall three allowances inside the rim still crosses. From
    /// pt-d759922e, whose slab wall's hole edge lies 9.129e-3 off the corner's face 6 at the
    /// face's top edge and was found crossing it [9.137e-3, 2.76e-2] deep at 9.134e-3.
    #[test]
    fn a_boundary_beside_a_curved_face_s_edge_is_scored_by_its_foot() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let (Some(cap), Some(wall)) = (
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Plane(_))),
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_))),
        ) else {
            panic!("a cap and a wall")
        };
        let (Some(bc), Some(bw)) = (bounds(cap), bounds(wall)) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-2;
        let pair = Pair {
            body: &body,
            faces: [cap, wall],
            bounds: [bc, bw],
            caps: [cap, wall].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let Some(uv) = wall.uv_box() else {
            panic!("the wall's uv box")
        };
        let s = wall.surface();
        let u = 0.5 * (uv.min().x + uv.max().x);
        // A line along the rim's tangent through the point `off` off the wall, `inside` below
        // the rim along it, `0.2 allowed` long.
        let beside = |off: f64, inside: f64| {
            let at = Point2::new(u, uv.max().y - inside);
            let Some(n) = s.normal(at, [Approach::Above; 2]) else {
                panic!("the wall's normal")
            };
            let h = 1e-6;
            let t = s.point(Point2::new(u + h, at.y)) - s.point(Point2::new(u - h, at.y));
            let t = t * (0.2 * allowed / t.length());
            let from = s.point(at) + n.as_vec() * off - t * 0.5;
            let Ok(l) = scx_curve::Line::new(from, t) else {
                panic!("a line")
            };
            Curve::Line(l)
        };
        let verdict = |curve: &Curve| {
            let items = [Item {
                target: Target::Against(1),
                ..Item::on(curve, 0.0, 1.0)
            }];
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            pair.search(&items, allowed, &mut budget, &stop)
        };
        let got = verdict(&beside(0.95 * allowed, 0.4 * allowed));
        assert!(
            matches!(got, Ok(Outcome::Clean | Outcome::Open { .. })),
            "{got:?}"
        );
        let got = verdict(&beside(0.5 * allowed, 3.0 * allowed));
        assert!(
            matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > allowed),
            "{got:?}"
        );
    }

    /// A piece set aside as futile does not settle the pair while another item's piece past
    /// the allowance is still being cut (row PF2747, review gh-review-1). On a cylinder's side
    /// face, P is an arc `0.7 a` outside the rim claiming `2.5 a` (futile: its cuts all
    /// straddle the allowance), and Q is a line across the rim, `3 a` deep at its inner end,
    /// exact. Q alone is `Over`; with P set aside the search must still cut Q to `Over`, not
    /// stop `Open` at the allowance because P's upper end tops the bracket.
    #[test]
    fn a_piece_set_aside_does_not_hide_a_deep_crossing() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("its side")
        };
        let Some(ba) = bounds(side) else {
            panic!("the side's edges")
        };
        let rims: Vec<(scx_curve::Circle, Extent1d)> = ba
            .iter()
            .filter_map(|b| match b.curve {
                Curve::Circle(c) => Some((*c, b.over)),
                _ => None,
            })
            .collect();
        let [(rim, over), (other, _)] = rims[..] else {
            panic!("two rims")
        };
        let f = rim.frame();
        let Some(inward) = (other.frame().origin() - f.origin()).normalized() else {
            panic!("the axis")
        };
        let a = 1e-5;
        let quarter = 0.25 * (over.max() - over.min());
        let (tq, tp) = (over.min() + 1.5 * quarter, over.min() + 2.5 * quarter);
        let tp1 = tp + 3.0 * a / rim.radius().mm();
        let frame = Frame::new(
            f.origin() + inward.as_vec() * (-0.7 * a),
            f.z().as_vec(),
            f.x().as_vec(),
        );
        let Some(arc) =
            frame.and_then(|g| scx_curve::Circle::new(g, rim.radius(), rim.sense()).ok())
        else {
            panic!("the arc outside the rim")
        };
        let p_arc = Curve::Circle(arc);
        let base = Curve::Circle(rim).point(tq);
        let (from, to) = (
            base + inward.as_vec() * (-5.1 * a),
            base + inward.as_vec() * (3.0 * a),
        );
        let Ok(k) = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]) else {
            panic!("knots")
        };
        let Ok(line) = NurbsCurve::new(k, vec![[from.x, from.y, from.z], [to.x, to.y, to.z]], None)
        else {
            panic!("the line across the rim")
        };
        let q = Curve::Nurbs(line.into());
        let claim = 2.5 * a;
        let pair = Pair {
            body: &body,
            faces: [side, side],
            bounds: [ba.clone(), ba],
            caps: [side, side].map(span_of),
            width: NEAR * a * 0.25,
            allowed: a,
            settles: settles(a, claim),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let items = [
            Item::on(&q, 0.0, 1.0),
            Item {
                claim,
                ..Item::on(&p_arc, tp, tp1)
            },
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let Ok((_, _, pp)) = pair.piece(&items, 1, tp, tp1, &mut budget, &stop) else {
            panic!("P's piece")
        };
        assert!(
            pair.futile(&items, &pp, &mut budget, &stop),
            "P is set aside: upper {}",
            pp.upper
        );
        assert!(pp.upper > a, "P's upper end is past the allowance");
        for n in [1, 2] {
            let mut budget = Budget::unlimited();
            let got = pair.search(&items[..n], a, &mut budget, &stop);
            assert!(
                matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > a),
                "{n} items: {got:?}"
            );
        }
    }

    fn on_cylinder_rim(
        multiple: f64,
        check: impl FnOnce(&mut Pair<'_>, scx_curve::Circle, f64, Vec3),
    ) {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("its side")
        };
        let Some(ba) = bounds(side) else {
            panic!("the side's edges")
        };
        let rims: Vec<(scx_curve::Circle, Extent1d)> = ba
            .iter()
            .filter_map(|b| match b.curve {
                Curve::Circle(c) => Some((*c, b.over)),
                _ => None,
            })
            .collect();
        let [(rim, over), (other, _)] = rims[..] else {
            panic!("two rims")
        };
        let f = rim.frame();
        let Some(inward) = (other.frame().origin() - f.origin()).normalized() else {
            panic!("the axis")
        };
        let a = 1e-5;
        let claim = multiple * a;
        let mut pair = Pair {
            body: &body,
            faces: [side, side],
            bounds: [ba.clone(), ba],
            caps: [side, side].map(span_of),
            width: NEAR * a * 0.25,
            allowed: a,
            settles: settles(a, claim),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let tp = over.min() + 0.625 * (over.max() - over.min());
        check(&mut pair, rim, tp, inward.as_vec());
    }

    // Give the synthetic crossing one record and no other corner proof.
    fn record_at(pair: &mut Pair<'_>, at: Point3, reach: f64, gap: f64) {
        let Some(v) = pair.body.vertices().next() else {
            panic!("a vertex")
        };
        pair.corners.push(Corner {
            vertex: v.id(),
            at,
            reach,
            gap,
            recorded: Some(reach),
            run: None,
        });
        pair.locals = OnceCell::from(Vec::new());
    }

    /// #652. In allowances, the node record covers 1.3, the node ball 0.1
    /// and the whole curve bound 0.5. The tighter claim 1.2 therefore applies
    /// to the upper end already. From 1.1 inside to 0.5 outside, the whole
    /// scores at most 1.1 + 1.2, within the stopping width 2.4. The record
    /// holds the first half. The second lies within 0.5 + 0.4 of the edge.
    #[test]
    fn a_partial_vertex_record_can_decide_a_piece_already_using_the_tight_claim() {
        on_cylinder_rim(1.5, |pair, rim, t, inward| {
            let a = pair.allowed;
            let start = Curve::Circle(rim).point(t) + inward * (1.1 * a);
            record_at(pair, start, 1.3 * a, 1.1 * a);
            let tight = Length::from_mm(0.4 * a);
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            for reach in [-1.6, 6.0] {
                let line = Curve::Line(scx_curve::Line::new(start, inward * (reach * a)).unwrap());
                let items = [Item {
                    claim: pair.claim,
                    away: Some(Away {
                        within: tight,
                        balls: [Some((start, Length::from_mm(0.1 * a))), None],
                    }),
                    ..Item::on(&line, 0.0, 1.0)
                }];
                if reach < 0.0 {
                    let piece = |s0, s1| {
                        let mut b = Budget::unlimited();
                        let Ok((_, _, pc)) = pair.piece(&items, 0, s0, s1, &mut b, &stop) else {
                            panic!("a scored piece")
                        };
                        pc
                    };
                    let whole = piece(0.0, 1.0);
                    assert_eq!(whole.claim, claim_of(tight));
                    assert!(whole.lower <= 0.0 && whole.upper > a);
                    assert!(whole.upper <= 2.0 * whole.claim);
                    assert!(pair.reaches_ball(&items, &whole));
                    assert!(!whole.split_off_face && !pair.leaves_rim(&items, &whole));
                    assert_eq!(piece(0.0, 0.5).upper, f64::NEG_INFINITY);
                    let rest = piece(0.5, 1.0);
                    assert!(rest.upper.is_finite() && rest.upper <= a);
                }
                let got = pair.search(&items, a, &mut budget, &stop);
                if reach < 0.0 {
                    assert!(matches!(got, Ok(Outcome::Clean)), "{got:?}");
                } else {
                    assert!(
                        matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > a),
                        "{got:?}"
                    );
                }
            }
        });
    }

    /// #652. A crossing beside the record is found or cleared as with no record at all: into the
    /// face by 0.9 and by just the allowance it is none, by 1.1, 2 and 10 it is one.
    #[test]
    fn a_record_holds_no_crossing_beside_it() {
        on_cylinder_rim(0.0, |pair, rim, t, inward| {
            let a = pair.allowed;
            let start = Curve::Circle(rim).point(t);
            // The recorded ball ends 5 allowances short of where the crossing enters.
            let aside = Curve::Circle(rim).point(t + 20.0 * a / rim.radius().mm());
            let line = Curve::Line(scx_curve::Line::new(start, inward).unwrap());
            for held in ["none", "record", "run"] {
                if held != "none" {
                    pair.corners.clear();
                    record_at(pair, aside, 15.0 * a, 0.0);
                }
                if held == "run" {
                    for k in &mut pair.corners {
                        k.run = k.recorded.take();
                    }
                }
                for (deep, crosses) in [
                    (0.9, false),
                    (1.0, false),
                    (1.1, true),
                    (2.0, true),
                    (10.0, true),
                ] {
                    let items = [Item::on(&line, 0.0, deep * a * (1.0 - 1e-9))];
                    let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
                    let got = pair.search(&items, a, &mut budget, &stop);
                    assert!(
                        match got {
                            Ok(Outcome::Clean) => !crosses,
                            Ok(Outcome::Over { .. }) => crosses,
                            // At the allowance itself the search may leave it open.
                            Ok(Outcome::Open { .. }) => deep == 1.0,
                            Err(_) => false,
                        },
                        "{deep} deep, held {held}: {got:?}"
                    );
                }
            }
        });
    }

    /// A run counts only where the walls are within the resolution of each other all over it.
    #[test]
    fn a_run_past_where_the_walls_part_is_none() {
        let zone = Resolution::default().zone().mm();
        let [drum, bore, _] = walls_at_a_touch();
        let both = |reach, at| within_run(reach, at, [&drum, &bore], zone);
        assert!(both(1.5e-4, TOUCH));
        // 1 / 15 + 1 / 5 is 4 / 15: the walls part by the zone at 6.12e-3.
        assert!(both(6.1e-3, TOUCH) && !both(6.2e-3, TOUCH));
        // Off the touch: outside both walls by 4e-6 is 8e-6 of the zone, by 6e-6 more than it.
        for (off, held) in [(4e-6, true), (-4e-6, true), (6e-6, false), (-6e-6, false)] {
            let at = Point3::new(0.0, 15.0 + off, 0.0);
            assert_eq!(both(1.5e-4, at), held, "{off}");
        }
        // On the drum beside it, off the bore.
        assert!(!both(1.5e-4, Point3::new(0.0, 15.0, 1.0)));
        // On an axis there is no way out.
        assert!(!both(1.5e-4, Point3::new(3.0, 10.0, 0.0)));
        let big = [
            (0.0, Vec3::Z, Vec3::X, 1500.0),
            (1000.0, Vec3::X, Vec3::Y, 500.0),
        ];
        let [a, b] = big.map(|(y, z, x, r)| wall(Point3::new(0.0, y, 0.0), z, x, r));
        assert!(within_run(
            2.9e-3,
            Point3::new(0.0, 1500.0, 0.0),
            [&a, &b],
            zone
        ));
    }

    /// #652. A record may hold a run beside a point where its walls only cross, or do not pass:
    /// nothing in it says they are tangent. Two walls of 10 through the origin at right angles have
    /// none there, in either order; two that touch at the origin from one side or from both have it.
    /// So too after a move and a scale, on the walls and the point as they are then.
    #[test]
    fn a_run_of_walls_that_only_cross_is_none() {
        let zone = Resolution::default().zone().mm();
        let about = |x: f64, y: f64, z: Vec3, u: Vec3| wall(Point3::new(x, y, 0.0), z, u, 10.0);
        let upright = about(-10.0, 0.0, Vec3::Z, Vec3::X);
        let doc = Document::default();
        // Three times as large, and turned.
        let turned = scx_num::math::Affine::from_axes(
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, 1.0, -2.0),
            Vec3::new(-2.0, 2.0, -1.0),
            Point3::new(1e3, -7e2, 3e2),
        );
        for (other, tangent) in [
            (about(0.0, -10.0, Vec3::X, Vec3::Y), false),
            (about(0.0, 10.0, Vec3::X, Vec3::Y), false),
            (about(-10.0, 0.0, Vec3::Y, Vec3::X), true),
            (about(10.0, 0.0, Vec3::Y, Vec3::X), true),
        ] {
            let (body, k) = noting(Point3::ORIGIN, &[([upright, other], 1e-3)]);
            let mut d = body.clone().into_draft();
            d.transform(&turned, &doc).unwrap();
            let image = d.finish(&doc).unwrap().0;
            for body in [body, image] {
                let v = body.vertex(k.vertex).unwrap();
                let [run] = v.crossing_runs() else {
                    panic!("{:?}", v.crossing_runs());
                };
                let [a, b] = run.walls().map(Surface::Cylinder);
                assert!(run.is_of(v.point(), [&a, &b]));
                for pair in [[&a, &b], [&b, &a]] {
                    let mut ks = [Corner { at: v.point(), ..k }];
                    crossing_runs(&body, pair, &mut ks, zone, &mut || Ok(())).unwrap();
                    assert_eq!(ks[0].run, tangent.then(|| run.length().mm()));
                }
            }
        }
    }

    fn wall(o: Point3, z: Vec3, x: Vec3, r: f64) -> scx_surface::Cylinder {
        let f = Frame::new(o, z, x).unwrap();
        let c = scx_surface::Cylinder::new(f, Length::from_mm(r), scx_num::frame::Sense::Forward);
        c.unwrap()
    }

    const TOUCH: Point3 = Point3::new(0.0, 15.0, 0.0);

    /// Walls that all touch at [`TOUCH`]: a drum of 15 about z, and bores of 5 and of 4 along x.
    fn walls_at_a_touch() -> [scx_surface::Cylinder; 3] {
        [
            wall(Point3::ORIGIN, Vec3::Z, Vec3::X, 15.0),
            wall(Point3::new(0.0, 10.0, 0.0), Vec3::X, Vec3::Y, 5.0),
            wall(Point3::new(0.0, 11.0, 0.0), Vec3::X, Vec3::Y, 4.0),
        ]
    }

    /// A block with a corner `at`, and there `runs`, each as its two walls and length.
    fn noting(at: Point3, runs: &[([scx_surface::Cylinder; 2], f64)]) -> (Brep, Corner) {
        let (f, doc) = (
            Frame::new(at, Vec3::Z, Vec3::X).unwrap(),
            Document::default(),
        );
        let block = scx_testkit::bodies::made::block(&f, [Length::from_mm(10.0); 3], &doc);
        let mut d = block.unwrap().body.into_draft();
        let id = d.vertices().find(|v| v.point() == at).unwrap().id();
        let runs = runs.iter().map(|&(walls, mm)| {
            scx_brep::CrossingRun::new(at, walls, Length::from_mm(mm)).unwrap()
        });
        let rec = d.vertex_mut(id).unwrap();
        rec.set_crossing_runs(runs.collect());
        let corner = Corner {
            vertex: id,
            at,
            reach: 1e-5,
            gap: 0.0,
            recorded: None,
            run: None,
        };
        (d.finish(&doc).unwrap().0, corner)
    }

    /// #652. A run is of the pair it was noted for, in either order of the faces. A third wall that
    /// is tangent to the drum at the same vertex exactly as the bore is has none of it, and has its
    /// own where one is noted. Nor has a wall changed by a rounding, a vertex moved by one, another
    /// kind of face, or a run longer than the walls stay together.
    #[test]
    fn a_run_is_of_the_two_walls_it_was_noted_for() {
        let [drum, bore, third] = walls_at_a_touch();
        let zone = Resolution::default().zone().mm();
        let run = |body: &Brep, k: Corner, a: &Surface, b: &Surface| {
            let mut ks = [k];
            crossing_runs(body, [a, b], &mut ks, zone, &mut || Ok(())).unwrap();
            ks[0].run
        };
        let [d, b, t] = [drum, bore, third].map(Surface::Cylinder);
        let both = |body: &Brep, k: Corner, x: &Surface, y: &Surface| {
            let got = run(body, k, x, y);
            assert_eq!(got, run(body, k, y, x));
            got
        };
        for noted in [[drum, bore], [bore, drum]] {
            let (one, k) = noting(TOUCH, &[(noted, 1.5e-4)]);
            assert_eq!(both(&one, k, &d, &b), Some(1.5e-4));
            assert_eq!(both(&one, k, &d, &t), None);
            assert_eq!(both(&one, k, &b, &t), None);
            let r = Length::from_mm(5.0_f64.next_up());
            let edited = scx_surface::Cylinder::new(*bore.frame(), r, bore.sense());
            let edited = Surface::Cylinder(edited.unwrap());
            assert_eq!(both(&one, k, &d, &edited), None);
            let at = Point3::new(k.at.x.next_up(), k.at.y, k.at.z);
            assert_eq!(both(&one, Corner { at, ..k }, &d, &b), None);
            let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let plane = Surface::Plane(scx_surface::Plane::new(plane));
            assert_eq!(both(&one, k, &d, &plane), None);
            let (long, k) = noting(TOUCH, &[(noted, 6.2e-3)]);
            assert_eq!(both(&long, k, &d, &b), None);
        }
        let (two, k) = noting(TOUCH, &[([drum, bore], 1.5e-4), ([third, drum], 9e-5)]);
        assert_eq!(both(&two, k, &d, &b), Some(1.5e-4));
        assert_eq!(both(&two, k, &d, &t), Some(9e-5));
        assert_eq!(both(&two, k, &b, &t), None);
    }

    /// Each run looked at is paid and polled, the pair's or not: a grant one short of them or a
    /// stop ends the walk, wherever the pair's own stands and where it has none.
    #[test]
    fn the_walk_over_the_runs_is_paid_and_stopped() {
        let [drum, bore, third] = walls_at_a_touch();
        let other = |i: u32| {
            let r = Length::from_mm(4.0 + f64::from(i) / 64.0);
            let wall = scx_surface::Cylinder::new(*third.frame(), r, third.sense());
            ([drum, wall.unwrap()], 1e-4)
        };
        let mut runs: Vec<_> = (0..40).map(other).collect();
        runs.push(([drum, bore], 1.5e-4));
        let (body, k) = noting(TOUCH, &runs);
        let faces = [drum, bore].map(Surface::Cylinder);
        let missing = [drum, drum].map(Surface::Cylinder);
        for (walls, found) in [(&faces, Some(1.5e-4)), (&missing, None)] {
            let [a, b] = walls;
            let ask = |look: &mut dyn FnMut() -> Result<(), Halt>| {
                let mut ks = [k];
                let got = crossing_runs(&body, [a, b], &mut ks, 1e-5, &mut || look());
                (got, ks[0].run)
            };
            let paid = |limit: u64| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                ask(&mut || spend(&mut budget, &stop))
            };
            let (got, run) = paid(41);
            assert!(got.is_ok() && run == found);
            for short in [0, 1, 20, 40] {
                assert!(matches!(paid(short).0, Err(Halt::Exhausted)));
            }
            // A stop set while the walk is at its n-th run ends it there.
            for n in 1..=41 {
                let (mut budget, stop, mut looks) = (Budget::unlimited(), Stop::new(), 0);
                let (got, _) = ask(&mut || {
                    looks += 1;
                    if looks == n {
                        stop.set();
                    }
                    spend(&mut budget, &stop)
                });
                assert!(matches!(got, Err(Halt::Cancelled)));
                assert_eq!(looks, n);
            }
        }
    }

    /// #652. Clear of the record, a piece claiming 5.1 allowances can
    /// settle 5 outside by splitting its reach of 1 in half. At 3.8 outside
    /// even the midpoint cannot settle. Neither piece can use the edge bound.
    #[test]
    fn beyond_the_node_the_signed_distance_must_pay_the_claim() {
        on_cylinder_rim(6.0, |pair, rim, t, inward| {
            let a = pair.allowed;
            let at = Curve::Circle(rim).point(t);
            record_at(pair, at, 3.0 * a, 0.0);
            let f = rim.frame();
            let end = t + 2.0 * a / rim.radius().mm();
            for (off, clean) in [(5.0, true), (3.8, false)] {
                let frame = Frame::new(
                    f.origin() - inward * (off * a),
                    f.z().as_vec(),
                    f.x().as_vec(),
                );
                let Some(arc) =
                    frame.and_then(|g| scx_curve::Circle::new(g, rim.radius(), rim.sense()).ok())
                else {
                    panic!("an arc outside the rim")
                };
                // An ellipse a rounding from the circle: a circle's own trim bound
                // (`Pair::outside_trim`) settles this whole, and no traced branch has it.
                let r = arc.radius().mm();
                let near = scx_curve::Ellipse::new(
                    *arc.frame(),
                    Length::from_mm(r * (1.0 + 1e-13)),
                    Length::from_mm(r),
                    arc.sense(),
                );
                let curve = Curve::Ellipse(near.unwrap());
                let items = [Item {
                    claim: pair.claim,
                    away: Some(Away {
                        within: Length::from_mm(1.7 * a),
                        balls: [Some((at, Length::from_mm(0.5 * a))), None],
                    }),
                    ..Item::on(&curve, t, end)
                }];
                let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
                let Ok((_, _, whole)) = pair.piece(&items, 0, t, end, &mut budget, &stop) else {
                    panic!("a scored piece")
                };
                assert!(whole.upper > a && pair.held(&whole, whole.claim));
                assert!(!pair.reaches_ball(&items, &whole));
                let got = pair.search(&items, a, &mut budget, &stop);
                if clean {
                    assert!(matches!(got, Ok(Outcome::Clean)), "{got:?}");
                } else {
                    assert!(
                        matches!(
                            got,
                            Ok(Outcome::Open {
                                why: Why::AtAllowance,
                                ..
                            })
                        ),
                        "{got:?}"
                    );
                }
            }
        });
    }

    /// A short crossing leaving the rim. In units of the allowance the edge bound
    /// over the whole piece is 0.7 + 0.375, and the signed bound is 1.125.
    /// On the first half the edge bound is 0.35 + 0.375. On the second half the
    /// signed bound is -0.35 + 1.125. Neither proof suffices on its own.
    #[test]
    fn a_crossing_leaving_the_rim_can_settle_by_two_different_bounds() {
        on_cylinder_rim(1.125, |pair, rim, t, inward| {
            let a = pair.allowed;
            let start = Curve::Circle(rim).point(t);
            let stop = Stop::new();
            for reach in [-0.7, 0.7, 6.0] {
                let line = Curve::Line(scx_curve::Line::new(start, inward * (reach * a)).unwrap());
                let items = [Item {
                    claim: pair.claim,
                    ..Item::on(&line, 0.0, 1.0)
                }];
                let mut budget = Budget::unlimited();
                let got = pair.search(&items, a, &mut budget, &stop);
                if reach < 0.0 {
                    assert!(matches!(got, Ok(Outcome::Clean)), "{got:?}");
                    let mut short = Budget::new(budget.used() - 1);
                    assert!(matches!(
                        pair.search(&items, a, &mut short, &stop),
                        Ok(Outcome::Open {
                            why: Why::Exhausted,
                            ..
                        })
                    ));
                    let cancelled = Stop::new();
                    cancelled.set();
                    assert!(matches!(
                        pair.search(&items, a, &mut budget, &cancelled),
                        Err(CheckError::Cancelled)
                    ));
                } else if reach < 1.0 {
                    assert!(
                        matches!(
                            got,
                            Ok(Outcome::Open {
                                why: Why::AtAllowance,
                                ..
                            })
                        ),
                        "{got:?}"
                    );
                } else {
                    assert!(
                        matches!(got, Ok(Outcome::Over { depth, .. }) if depth.lower() > a),
                        "{got:?}"
                    );
                }
            }
        });
    }

    /// The one cut of a crossing leaving the rim does not lower the width its halves settle at.
    /// The curve starts 0.93 allowances inside the face, dips out of it and comes back, its
    /// certificate wide (1.05 allowances) near its start and fine past it. The far half's
    /// middle, 0.11 outside, is the best lower end whatever the near half reads (at most
    /// 0.93 - 1.05), and the near half's top (0.93 + 0.35) is past that half's own width:
    /// settled at the width that held the whole, it takes a few pieces, not [`PIECES`].
    #[test]
    fn a_crossing_cut_at_the_rim_keeps_the_width_of_its_whole() {
        on_cylinder_rim(1.05, |pair, rim, t, inward| {
            let a = pair.allowed;
            let start = Curve::Circle(rim).point(t);
            let points = [0.93, -0.66, 0.15]
                .iter()
                .map(|x| start + inward * (x * a))
                .map(|p| [p.x, p.y, p.z])
                .collect();
            let made = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
                .and_then(|k| NurbsCurve::new(k, points, None));
            let Ok(made) = made else { panic!("a curve") };
            let curve = Curve::Nurbs(made.into());
            let ball = (curve.point(0.0), Length::from_mm(0.75 * a));
            let items = [Item {
                claim: pair.claim,
                away: Some(Away {
                    within: Length::from_mm(1e-4 * a),
                    balls: [Some(ball), None],
                }),
                ..Item::on(&curve, 0.0, 1.0)
            }];
            let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
            let whole = pair.piece(&items, 0, 0.0, 1.0, &mut budget, &stop);
            let Ok((_, _, whole)) = whole else {
                panic!("the whole is scored")
            };
            assert!(pair.leaves_rim(&items, &whole), "the cut is taken");
            let mut budget = Budget::new(1 << 20);
            let got = pair.search(&items, a, &mut budget, &stop);
            assert!(
                matches!(
                    got,
                    Ok(Outcome::Open {
                        why: Why::AtAllowance,
                        ..
                    })
                ),
                "{got:?} in {} units",
                budget.used()
            );
            assert!(budget.used() < 1000, "{} units", budget.used());
        });
    }

    /// Row PF3423: a traced branch's piece beside an edge is bounded by its distance from the
    /// edge plus the curve's own bound `c`, not its claim `3 c` (module doc). On a cylinder's
    /// side face, an arc a tenth of the allowance outside its rim claiming `2.5 a` (so
    /// `c = 0.83 a`): the old bound `0.1 a + 2.5 a` was past the allowance at any cut and the
    /// piece set aside ([`Pair::futile`]), its new one `0.93 a` settles it whole; an arc
    /// `0.7 a` outside is still set aside (`1.53 a`), as in
    /// `a_piece_set_aside_does_not_hide_a_deep_crossing`.
    #[test]
    fn a_piece_beside_an_edge_takes_its_curve_bound_not_its_claim() {
        on_cylinder_rim(2.5, |pair, rim, tp, inward| {
            let (a, claim, f) = (pair.allowed, pair.claim, rim.frame());
            let tp1 = tp + 3.0 * a / rim.radius().mm();
            for (off, settled) in [(0.1, true), (0.7, false)] {
                let frame = Frame::new(
                    f.origin() + inward * (-off * a),
                    f.z().as_vec(),
                    f.x().as_vec(),
                );
                let Some(arc) =
                    frame.and_then(|g| scx_curve::Circle::new(g, rim.radius(), rim.sense()).ok())
                else {
                    panic!("the arc outside the rim")
                };
                let p_arc = Curve::Circle(arc);
                let items = [Item {
                    claim,
                    ..Item::on(&p_arc, tp, tp1)
                }];
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let Ok((_, _, pp)) = pair.piece(&items, 0, tp, tp1, &mut budget, &stop) else {
                    panic!("the arc's piece")
                };
                // Its distance from the rim plus the curve's bound, a hair over for the rounding.
                let bound = (off + claim / (3.0 * a)) * a;
                if settled {
                    assert!(
                        pp.upper <= a && pp.upper <= bound * (1.0 + 1e-6),
                        "{off} a off: upper {} against {bound}",
                        pp.upper
                    );
                    let got = pair.search(&items, a, &mut budget, &stop);
                    assert!(matches!(got, Ok(Outcome::Clean)), "{off} a off: {got:?}");
                } else {
                    assert!(pp.upper > a, "{off} a off: upper {}", pp.upper);
                    assert!(
                        pair.futile(&items, &pp, &mut budget, &stop),
                        "{off} a off: set aside"
                    );
                }
            }
        });
    }

    /// A long branch claiming past the allowance beside an edge is set aside whole, not halved until its edge distance narrows.
    #[test]
    fn a_long_loose_branch_beside_an_edge_is_set_aside_whole() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("its side")
        };
        let Some(ba) = bounds(side) else {
            panic!("the side's edges")
        };
        let rims: Vec<(scx_curve::Circle, Extent1d)> = ba
            .iter()
            .filter_map(|b| match b.curve {
                Curve::Circle(c) => Some((*c, b.over)),
                _ => None,
            })
            .collect();
        let [(rim, over), (other, _)] = rims[..] else {
            panic!("two rims")
        };
        let f = rim.frame();
        let Some(inward) = (other.frame().origin() - f.origin()).normalized() else {
            panic!("the axis")
        };
        let a = 1e-5;
        let claim = 2.5 * a;
        let pair = Pair {
            body: &body,
            faces: [side, side],
            bounds: [ba.clone(), ba],
            caps: [side, side].map(span_of),
            width: NEAR * a * 0.25,
            allowed: a,
            settles: settles(a, claim),
            offset: 0.0,
            kept: Vec::new(),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let tp = over.min() + 0.25 * (over.max() - over.min());
        let tp1 = tp + 0.25 * (over.max() - over.min());
        let frame = Frame::new(
            f.origin() + inward.as_vec() * (-0.7 * a),
            f.z().as_vec(),
            f.x().as_vec(),
        );
        let Some(arc) =
            frame.and_then(|g| scx_curve::Circle::new(g, rim.radius(), rim.sense()).ok())
        else {
            panic!("the arc outside the rim")
        };
        let p_arc = Curve::Circle(arc);
        let items = [Item {
            claim,
            ..Item::on(&p_arc, tp, tp1)
        }];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = pair.search(&items, a, &mut budget, &stop);
        assert!(
            matches!(
                got,
                Ok(Outcome::Open {
                    why: Why::AtAllowance,
                    ..
                })
            ),
            "{got:?}"
        );
        assert!(budget.used() < 1000, "{} units", budget.used());
    }
    /// Two rectangles of the plane `z = 0` side by side, sharing the edge `x = 5` (an open
    /// sheet), each rewritten as the NURBS image of its plane over its box, the same uv.
    fn flat_sheet() -> (Brep, [FaceId; 2]) {
        use scx_brep::{EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexId, VertexRecord};
        use scx_curve::{Curve, Line};
        use scx_num::frame::Sense;
        use scx_surface::Plane;
        let doc = Document::default();
        let mut d = scx_brep::Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let v: Vec<VertexId> = [[0.0, 0.0], [5.0, 0.0], [10.0, 0.0], [10.0, 3.0], [5.0, 3.0]]
            .into_iter()
            .chain([[0.0, 3.0]])
            .map(|[x, y]| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                    .unwrap()
            })
            .collect();
        let mut line = |a: usize, b: usize| {
            let (p, q) = (
                d.vertex(v[a]).unwrap().point(),
                d.vertex(v[b]).unwrap().point(),
            );
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, [v[a], v[b]])).unwrap()
        };
        let (e01, e14, e45, e50) = (line(0, 1), line(1, 4), line(4, 5), line(5, 0));
        let (e12, e23, e34) = (line(1, 2), line(2, 3), line(3, 4));
        let plane = Surface::Plane(Plane::new(
            Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        ));
        let f = Sense::Forward;
        let mut ids = Vec::new();
        for uses in [
            vec![(e01, f), (e14, f), (e45, f), (e50, f)],
            vec![(e12, f), (e23, f), (e34, f), (e14, Sense::Reversed)],
        ] {
            let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
            let rec = FaceRecord::new(plane.clone(), [shell, shell], loops);
            ids.push(d.add_face(rec).unwrap());
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let mut d = body.clone().into_draft();
        for &id in &ids {
            let face = body.face(id).unwrap();
            let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
            d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        (body, [ids[0], ids[1]])
    }

    /// Row PF2832: two flat NURBS faces across a smooth joint are read as their planes, which
    /// the closed forms prove one plane, and the pair is clean by the coincident rule with
    /// nothing undecided. A NURBS face that is no plane (a cylinder's side) is not flat.
    #[test]
    fn flat_nurbs_faces_across_a_smooth_joint_are_one_plane() {
        let (body, [a, b]) = flat_sheet();
        let (fa, fb) = (body.face(a).unwrap(), body.face(b).unwrap());
        let zone = body.resolution().zone().mm();
        let (stop, mut budget) = (Stop::new(), Budget::new(1 << 20));
        assert!(matches!(
            flat(fa, zone, &stop, &mut budget),
            Some(Surface::Plane(_))
        ));
        let reach = [Accuracy::new(Length::from_mm(1e-5)).unwrap(); 2];
        let boxes = [fa.uv_box().unwrap(), fb.uv_box().unwrap()];
        let got = flat_coincident(
            [(fa, boxes[0]), (fb, boxes[1])],
            zone,
            reach,
            body.resolution(),
            &mut BTreeMap::new(),
            &stop,
            &mut budget,
        );
        assert!(
            matches!(got, Some((Intersection::Coincident(_), _))),
            "{got:?}"
        );
        let doc = Document::with_resolution(body.resolution());
        let (settings, mut scratch) = (
            scx_brep::op::Settings::new(),
            scx_brep::op::Scratch::default(),
        );
        let mut cx =
            scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let found = crate::faces_cross(&body, &mut cx).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        // A cylinder's side as its NURBS image: no plane.
        let made = scx_testkit::bodies::made::cylinder(
            &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(1.0),
            Length::from_mm(2.0),
            &doc,
        )
        .unwrap();
        let side = made
            .body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let image = side.surface().to_nurbs(&side.uv_box().unwrap()).unwrap();
        let mut d = made.body.clone().into_draft();
        d.face_mut(side.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let side = body.face(side.id()).unwrap();
        assert!(flat(side, zone, &stop, &mut budget).is_none());
        // Row PF2992: read as a cylinder, it is its cylinder, and the box charted there
        // holds its points.
        let on = read_as(side, Read::Cylinder, zone, &stop, &mut budget).unwrap();
        let Surface::Cylinder(c) = &on else {
            panic!("{on:?}");
        };
        let uv = side.uv_box().unwrap();
        let held = cylinder_box(side, &on, uv).unwrap();
        for i in 0..=8 {
            for j in 0..=4 {
                let q = Point2::new(
                    uv.x_min() + (uv.x_max() - uv.x_min()) * f64::from(i) / 8.0,
                    uv.y_min() + (uv.y_max() - uv.y_min()) * f64::from(j) / 4.0,
                );
                let p = side.surface().point(q);
                let foot = c.invert(p, Some(&held));
                assert!(matches!(foot, Inversion::Inside(_)), "{q:?} {foot:?}");
            }
        }
        assert_eq!(Read::of(side.surface(), &on), Read::Cylinder);
    }

    /// Row PF3001: a net read as its plane is also proved on its partner's reading itself.
    /// Face `a` of the flat sheet against face `b` of the same sheet lifted `lift` off it:
    /// each net's own plane is proved, and at a reach of twice the zone the closed form answers
    /// that the two planes are one at either lift, but a net lifted past its bound (the zone)
    /// off its partner's plane is not read so; within it, it still is. The same for a net on
    /// a cylinder against a coaxial cylinder of a radius off by part of the zone or more.
    #[test]
    fn a_net_past_its_bound_off_its_partners_surface_is_not_read_as_it() {
        let (body, [a, _]) = flat_sheet();
        let zone = body.resolution().zone().mm();
        let doc = Document::with_resolution(body.resolution());
        let reach = [Accuracy::new(Length::from_mm(2.0 * zone)).unwrap(); 2];
        for (lift, read) in [(0.5, true), (1.5, false)] {
            let mut d = body.clone().into_draft();
            d.transform(
                &scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, lift * zone)),
                &doc,
            )
            .unwrap();
            let lifted = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let (fa, fb) = (body.face(a).unwrap(), lifted.face(a).unwrap());
            let (stop, mut budget) = (Stop::new(), Budget::new(1 << 20));
            let got = flat_coincident(
                [(fa, fa.uv_box().unwrap()), (fb, fb.uv_box().unwrap())],
                zone,
                reach,
                body.resolution(),
                &mut BTreeMap::new(),
                &stop,
                &mut budget,
            );
            assert_eq!(got.is_some(), read, "lift {lift}: {got:?}");
            // Each net on its own reading, and the two readings one plane at this reach.
            let (pa, pb) = (
                flat(fa, zone, &stop, &mut budget).unwrap(),
                flat(fb, zone, &stop, &mut budget).unwrap(),
            );
            assert!(on_partner(fa, &pa, zone, &stop, &mut budget));
            assert_eq!(on_partner(fa, &pb, zone, &stop, &mut budget), read);
        }
        // A cylinder's side as its NURBS image (row PF2992's reading), against the side of a
        // coaxial cylinder whose radius is off by half the zone (on it) and by one and a half
        // (not on it); an exact face is read as itself and needs no proof.
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let side_of = |radius: f64| {
            let made = scx_testkit::bodies::made::cylinder(
                &frame,
                Length::from_mm(radius),
                Length::from_mm(2.0),
                &doc,
            )
            .unwrap();
            let id = made
                .body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap()
                .id();
            (made.body, id)
        };
        let (made, id) = side_of(1.0);
        let side = made.face(id).unwrap();
        let image = side.surface().to_nurbs(&side.uv_box().unwrap()).unwrap();
        let mut d = made.clone().into_draft();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let net = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let net_side = net.face(id).unwrap();
        let (stop, mut budget) = (Stop::new(), Budget::new(1 << 20));
        assert!(on_partner(
            side,
            net_side.surface(),
            zone,
            &stop,
            &mut budget
        ));
        for (off, on) in [(0.0, true), (0.5, true), (1.5, false), (-1.5, false)] {
            let (other, oid) = side_of(1.0 + off * zone);
            let partner = other.face(oid).unwrap().surface().clone();
            assert_eq!(
                on_partner(net_side, &partner, zone, &stop, &mut budget),
                on,
                "radius off by {off} zones"
            );
        }
    }

    /// A smooth joint reads a net alike whether its face states no accuracy or one far inside the
    /// zone. The flat sheet's face `b` has its net lifted half the zone off its edges: it is on
    /// `a`'s plane and the pair is one plane, and it is not on a plane one and a half zones off,
    /// but is where its face records two.
    #[test]
    fn a_record_inside_the_zone_does_not_narrow_a_smooth_joints_reading() {
        let (body, [a, b]) = flat_sheet();
        let zone = body.resolution().zone().mm();
        let doc = Document::with_resolution(body.resolution());
        let reach = [Accuracy::new(Length::from_mm(2.0 * zone)).unwrap(); 2];
        let uv = body.face(b).unwrap().uv_box().unwrap();
        let plane_at = |z: f64| {
            let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            Surface::Plane(scx_surface::Plane::new(at))
        };
        let net = plane_at(0.5 * zone).to_nurbs(&uv).unwrap();
        for (record, past) in [(None, false), (Some(1e-9), false), (Some(2.0 * zone), true)] {
            let mut d = body.clone().into_draft();
            let face = d.face_mut(b).unwrap();
            face.surface = Surface::Nurbs(Arc::new(net.clone()));
            // A face's accuracy is its uses' widest.
            face.loops[0].uses[0].bound = record.map(|r| {
                Arc::new(scx_num::cert::Recorded {
                    acc: Accuracy::new(Length::from_mm(r)).unwrap(),
                    basis: scx_num::cert::Basis::Measured,
                })
            });
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let (fa, fb) = (body.face(a).unwrap(), body.face(b).unwrap());
            assert_eq!(fb.accuracy().map(|r| r.length().mm()), record);
            let (stop, mut budget) = (Stop::new(), Budget::new(1 << 20));
            let got = flat_coincident(
                [(fa, fa.uv_box().unwrap()), (fb, fb.uv_box().unwrap())],
                zone,
                reach,
                body.resolution(),
                &mut BTreeMap::new(),
                &stop,
                &mut budget,
            );
            assert!(got.is_some(), "recorded {record:?}");
            for (z, on) in [(0.0, true), (-zone, past)] {
                assert_eq!(
                    on_partner(fb, &plane_at(z), zone, &stop, &mut budget),
                    on,
                    "recorded {record:?}, the plane at {z:e}"
                );
            }
        }
    }

    /// Row PF2832 (continuing boundaries): on the flat sheet, face `a`'s bottom edge runs on
    /// past the shared corner `(5, 0, 0)` along face `b`'s bottom edge. Scored against `b`,
    /// a piece of it just past the allowance from the corner ties there: its `sd` on `b` is
    /// at most its distance from the corner, and it lies that far from `b`'s surface, so
    /// neither bound clears it (the piece is held over the allowance, as two `scx-make`
    /// tests were). With `b` read as its plane its nearest point of `b`'s surface is proved
    /// not inside `b` and the piece scores nothing. A piece over `b` itself, and one that
    /// reaches the corner, are not cleared.
    #[test]
    fn a_boundary_running_on_past_a_shared_corner_is_no_crossing() {
        let (body, [a, b]) = flat_sheet();
        let (fa, fb) = (body.face(a).unwrap(), body.face(b).unwrap());
        let allowed = body.resolution().zone().mm();
        let (ba, bb) = (bounds(fa).unwrap(), bounds(fb).unwrap());
        let bottom = ba
            .iter()
            .find(|x| {
                let (p, q) = (x.curve.point(x.over.min()), x.curve.point(x.over.max()));
                p.y.abs() < 1e-12 && q.y.abs() < 1e-12
            })
            .unwrap();
        let read = |flat: [Option<FlatRead>; 2]| Pair {
            body: &body,
            faces: [fa, fb],
            bounds: [ba.clone(), bb.clone()],
            caps: [fa, fb].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 0.0,
            kept: Vec::new(),
            corners: corners(&body, fa, fb),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat,
        };
        let items = [Item {
            target: Target::Against(1),
            uv: bottom.uv,
            ..Item::on(bottom.curve, bottom.over.min(), bottom.over.max())
        }];
        // The edge's parameter at a distance `d` from the corner along it.
        let corner = Point3::new(5.0, 0.0, 0.0);
        let at = |d: f64| {
            let (t0, t1) = (bottom.over.min(), bottom.over.max());
            let (p0, p1) = (bottom.curve.point(t0), bottom.curve.point(t1));
            let len = (p1 - p0).length();
            if (p1 - corner).length() < (p0 - corner).length() {
                t1 - (t1 - t0) * d / len
            } else {
                t0 + (t1 - t0) * d / len
            }
        };
        let piece = |pair: &Pair<'_>, d0: f64, d1: f64| {
            let (s0, s1) = (at(d0).min(at(d1)), at(d0).max(at(d1)));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            pair.piece(&items, 0, s0, s1, &mut budget, &stop)
                .map(|(_, _, pc)| pc.upper)
                .ok()
        };
        let (d0, d1) = (allowed * (1.0 - 1e-7), allowed * (1.0 + 1e-7));
        let asked = read([None, None]);
        let upper = piece(&asked, d0, d1).unwrap();
        assert!(upper > allowed, "{upper}");
        let flat = read([None, Some((Lean::Plane(Vec3::Z, None), OnceCell::new()))]);
        assert_eq!(piece(&flat, d0, d1), Some(f64::NEG_INFINITY));
        // A piece that reaches the corner is not cleared here (the corner's bound holds it).
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (s0, s1) = (at(d1).min(at(0.0)), at(d1).max(at(0.0)));
        let bx = {
            let q = bottom.curve.enclose_over(s0, s1);
            [q.x, q.y, q.z]
        };
        let p = bottom.curve.point(0.5 * (s0 + s1));
        let got = flat.beyond_flat(1, &items[0], (s0, s1), p, &bx, &mut budget, &stop);
        assert!(matches!(got, Ok(false)), "{got:?}");
        // A segment over face `b`, beside the corner: its nearest points are inside `b`.
        let over = Curve::Line(
            scx_curve::Line::new(Point3::new(5.0 + 2.0 * allowed, 0.5, 0.0), Vec3::Y).unwrap(),
        );
        let inside = [Item {
            target: Target::Against(1),
            ..Item::on(&over, 0.0, 1.0)
        }];
        let q = over.enclose_over(0.0, 1.0);
        let got = flat.beyond_flat(
            1,
            &inside[0],
            (0.0, 1.0),
            over.point(0.5),
            &[q.x, q.y, q.z],
            &mut budget,
            &stop,
        );
        assert!(matches!(got, Ok(false)), "{got:?}");
    }

    /// Row PF3433 (probes of PF3366 / PF3432): an ellipse on a cylinder's wall, about the
    /// vertex on the rim shared with the cap, is held there only where it leaves the rim's
    /// plane away from the wall's face and nowhere crosses back over the face within the
    /// hold. The ellipse is the wall's section by a plane through the rim's tangent at the
    /// vertex, tilted by `tilt` (positive towards the face), its height over the rim's plane
    /// `h = tilt R (1 - cos s) + lift` at the angle `s` from the vertex: tilted away from
    /// the face, it is held; tilted into it, it is not; tilted away but dipping `lift` (on
    /// the face's side) so that it crosses the rim's plane `k` vertex radii from the vertex,
    /// it is held for `k` under 1 and refused for `k` over it, since the dip's points past
    /// the radius lie over the face.
    #[test]
    fn an_ellipse_on_a_wall_is_held_at_a_rim_only_if_it_stays_off_the_face() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let Some(cap) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
        else {
            panic!("a cylinder has a cap")
        };
        let Some(side) = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        else {
            panic!("a cylinder has a wall")
        };
        let (Some(bc), Some(bs)) = (bounds(cap), bounds(side)) else {
            panic!("the faces have edges")
        };
        let Some((Curve::Circle(rim), at)) = bc.first().map(|b| (b.curve, b.over.min())) else {
            panic!("the cap's rim is a circle")
        };
        let (centre, n, big_r) = (
            rim.frame().origin(),
            rim.frame().z().as_vec(),
            rim.radius().mm(),
        );
        let v = rim.point(at);
        // Towards the wall's face: along `n` from the cap's plane, whichever way it lies.
        let Some(mid) = side.bounding_box().map(|b| b.mid()) else {
            panic!("a box")
        };
        let face_way = if (mid - centre).dot(n) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let Some(radial) = (v - centre).normalized() else {
            panic!("a radial")
        };
        let radial = radial.as_vec();
        let allowed = 1e-5;
        let rv = body.resolution().zone().mm() + 2.0 * allowed;
        let pair = Pair {
            body: &body,
            faces: [cap, side],
            bounds: [bc, bs],
            caps: [cap, side].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
            offset: 2.0 * allowed,
            kept: vec![(v, rv)],
            corners: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::default(),
            claim: 0.0,
            locals: OnceCell::new(),
            flat: [None, None],
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        // The wall's section by the plane `z = face_way (tilt (R - x) + lift)` (in the axes
        // radial, tangent, `n`), through the vertex's height `lift`.
        let mut held = |tilt: f64, lift: f64| {
            let t = face_way * tilt;
            let norm = (1.0 + t * t).sqrt();
            let z = (n + radial * t) * (1.0 / norm);
            let x = (radial - n * t) * (1.0 / norm);
            let o = centre + n * (face_way * (tilt * big_r + lift));
            let frame = Frame::new(o, z, x).unwrap_or_else(|| panic!("a frame"));
            let e = scx_curve::Ellipse::new(
                frame,
                Length::from_mm(big_r * norm),
                Length::from_mm(big_r),
                scx_num::frame::Sense::Forward,
            )
            .unwrap_or_else(|_| panic!("an ellipse"));
            let curve = Curve::Ellipse(e);
            let span = 0.25;
            let item = Item::on(&curve, -span, span);
            matches!(pair.tangent_hold(&item, &mut budget, &stop), Ok(Some(_)))
        };
        for a in [0.1, 1e-4] {
            // Tilted away from the face: it leaves the rim's plane to the far side.
            assert!(held(-a, 0.0), "away at {a}");
            // Into the face: its points past the radius lie over it.
            assert!(!held(a, 0.0), "into at {a}");
            // Away, dipping to cross the rim's plane `k` vertex radii out: `h = 0` where
            // `a R s^2 / 2 = lift`, `s = k rv / R`.
            let lift = |k: f64| a * (k * rv) * (k * rv) / (2.0 * big_r);
            for k in [1.5, 3.0, 10.0] {
                assert!(!held(-a, lift(k)), "dip at {k} rv, tilt {a}");
            }
            assert!(held(-a, lift(0.5)), "dip at 0.5 rv, tilt {a}");
        }
    }

    /// Row PF3090 ("One sphere on two frames"): a sphere on a frame tilted from another's is
    /// read on the other's frame, at its own centre, with its own radius and sense, every
    /// point of it within the rounding of the sphere it was; a sphere on the same frame, one
    /// tilted by less than the reach at its radius, or one whose centre lies past the reach,
    /// is left to be asked as itself.
    #[test]
    fn a_sphere_on_a_tilted_frame_is_read_on_its_partners() {
        use scx_num::frame::Sense;
        let sphere = |frame: Frame, sense| {
            let Ok(s) = scx_surface::Sphere::new(frame, Length::from_mm(5.0), sense) else {
                panic!("sphere")
            };
            Surface::Sphere(s)
        };
        let reach = 1e-5;
        let o = Point3::new(1.0, 2.0, 3.0);
        let at = |z: Vec3, x: Vec3| {
            let Some(f) = Frame::new(o, z, x) else {
                panic!("frame")
            };
            f
        };
        let a = sphere(
            at(Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)),
            Sense::Forward,
        );
        let tilted = sphere(
            at(Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
            Sense::Reversed,
        );
        let Some((on, whole)) = on_one_sphere(&a, &tilted, reach) else {
            panic!("tilted: one sphere")
        };
        let (Surface::Sphere(s), Surface::Sphere(t)) = (&on, &tilted) else {
            panic!("a sphere")
        };
        assert_eq!(s.frame().origin(), o);
        assert_eq!(s.frame().z().as_vec(), Vec3::new(0.0, 0.0, 1.0));
        assert_eq!(s.sense(), t.sense());
        assert_eq!(s.radius(), t.radius());
        assert_eq!(Some(whole), Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0));
        for (u, v) in [(0.1, 0.2), (0.5, 0.5), (0.9, 0.95)] {
            let p = on.point(Point2::new(u, v));
            assert!(((p - o).length() - 5.0).abs() < 1e-12, "{u} {v}");
        }
        // The same frame, a tilt under the reach at the radius, a centre past the reach.
        assert!(on_one_sphere(&a, &a, reach).is_none());
        let slight = sphere(
            at(Vec3::new(1e-7, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)),
            Sense::Forward,
        );
        assert!(on_one_sphere(&a, &slight, reach).is_none());
        let Some(moved) = Frame::new(
            o + Vec3::new(2e-5, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ) else {
            panic!("frame")
        };
        assert!(on_one_sphere(&a, &sphere(moved, Sense::Forward), reach).is_none());
    }

    /// Row PF7402: a tracing that owes a proof of its own, before or after this one in the order of
    /// the kinds, does not hide that the faces may meet beside its tangent curves.
    #[test]
    fn a_tracing_that_owes_already_still_leaves_both_faces_unchecked() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        let &[a, b, ..] = ids.as_slice() else {
            panic!("{ids:?}")
        };
        let doc = Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        for own in [
            None,
            Some(Owed::InteriorStart),
            Some(Owed::ScxRetry),
            Some(Owed::BesideTangent),
        ] {
            for beside in [false, true] {
                let mut t = Traced::default();
                (t.owed, t.beside) = (own, beside);
                let unchecked: Vec<_> = beside_owed(&t, [a, b]).collect();
                let want = [a, b].map(|f| (Entity::Face(f), Owed::BesideTangent));
                assert_eq!(unchecked, if beside { &want[..] } else { &[] }, "{own:?}");
                let mut found = crate::faces_cross(&body, &mut cx).unwrap();
                found.unchecked = unchecked;
                assert!(found.is_clean());
                assert_eq!(found.is_proved(), !beside, "{own:?}");
            }
        }
    }

    /// Row PF8328: a ball's net beside the ball, and beside the net of the same ball with its poles
    /// elsewhere, is one surface with it, in both orders; not where a radius or a centre is apart by
    /// more than the allowance, nor beside a cylinder's net.
    #[test]
    fn nets_of_one_ball_with_poles_apart_are_one_surface() {
        use scx_testkit::bodies::made;
        let (doc, mm) = (Document::default(), Length::from_mm);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let level = Vec3::new(0.6, 0.8, 0.0);
        let ball = |z: Vec3, x: f64, r: f64| {
            let Some(f) = Frame::new(Point3::new(x, 0.0, 0.0), z, Vec3::new(-0.8, 0.6, 0.0)) else {
                panic!("frame")
            };
            let Ok(made) = made::sphere(&f, mm(r), &doc) else {
                panic!("ball")
            };
            made.body
        };
        let twin = |b: &Brep| {
            let Ok(t) = scx_bodyq::nurbs_twin(b, &[]) else {
                panic!("twin")
            };
            t.body
        };
        let asked = |a: &Brep, b: &Brep| {
            let (Some(a), Some(b)) = (a.faces().next(), b.faces().next()) else {
                panic!("a face")
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            one_ball([a, b], 1e-5, doc.resolution(), &stop, &mut budget)
        };
        let (own, net) = (ball(up, 0.0, 6.0), twin(&ball(up, 0.0, 6.0)));
        let other = twin(&ball(level, 0.0, 6.0));
        // poles in common: asked as before
        let upside = twin(&ball(up * -1.0, 0.0, 6.0));
        assert!(asked(&own, &net).is_none() && asked(&net, &upside).is_none());
        for (a, b) in [(&own, &other), (&net, &other)] {
            for (a, b) in [(a, b), (b, a)] {
                assert!(matches!(
                    asked(a, b),
                    Some((Intersection::Coincident(_), _, d)) if d < 1e-10
                ));
            }
        }
        let (wide, off) = (ball(level, 0.0, 6.0 + 2e-5), ball(level, 2e-5, 6.0));
        for apart in [twin(&wide), twin(&off)] {
            for from in [&own, &net] {
                assert!(asked(from, &apart).is_none() && asked(&apart, from).is_none());
            }
        }
        let Ok(rod) = made::cylinder(&Frame::WORLD, mm(6.0), mm(2.0), &doc) else {
            panic!("rod")
        };
        assert!(asked(&other, &twin(&rod.body)).is_none());
    }
}
#[test]
fn excluding_a_plane_requires_more_than_a_thin_slab() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    let extent = Extent2d::from_bounds(0., 0., 1., 1.).unwrap();
    let zone = 1e-5;
    for shift in [0., 1e4, 1e6] {
        for sign in [-1., 1.] {
            for axis in [0, 1, 2] {
                for rational in [false, true] {
                    let bowed = |h: f64| {
                        let mut q = Vec::new();
                        for i in 0..3 {
                            for j in 0..3 {
                                let mut p = [
                                    f64::from(i) + shift,
                                    sign * (f64::from(j) - shift),
                                    shift + (if i == 1 { h } else { -h }),
                                ];
                                p.rotate_left(axis);
                                q.push(p);
                            }
                        }
                        let kv = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
                        let w = rational.then(|| {
                            Net::new(3, 3, vec![1., 0.4, 1., 1.4, 2., 1.3, 1., 0.9, 1.]).unwrap()
                        });
                        NurbsSurface::new(kv.clone(), kv, Net::new(3, 3, q).unwrap(), w).unwrap()
                    };
                    assert!(!outside_slab(&bowed(0.), extent, zone));
                    assert!(!outside_slab(&bowed(zone * 0.99), extent, zone));
                    assert!(outside_slab(&bowed(0.1), extent, zone));
                }
            }
        }
    }
}
