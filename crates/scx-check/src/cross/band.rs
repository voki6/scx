// Written for solidcorex. Apache-2.0.
//! The bands beside shared edges (rows `PF945`, `PF1176`; the `cross` module doc, "The band").
//!
//! Two faces that meet at a crease along one shared edge lie within the coincidence of each
//! other over a strip either side of it, about `allowed / sin theta` wide for the crease angle
//! `theta`. The rim strip the general intersector is not asked about is far narrower, so the
//! sides of its pieces beside the edge run along the other surface within its tolerance,
//! where the seed solve has no isolated root and sweeps them to the resolution (seconds to
//! minutes a pair). So the pair is asked in three parts, chosen before any intersection is
//! asked: each face's box less a band of width `w` along the edge, against the other face's
//! box as the rim strips cut it; the band of the first against the second less its band; and
//! the two bands against each other, which this module proves hold no point of both faces
//! deeper than the allowance into either. Faces that share several such edges (two walls
//! between two connectors) get a pair of bands along each: the first face less all its
//! bands is asked against the second, and each of its bands against the second less that
//! edge's band.
//!
//! **The proof.** The edge's pcurve on each face is a line of constant `u` (or `v`) at the
//! side of the face's box (to its enclosure's rounding, `off`, which the slack below carries
//! times the speed across), and the band is the box's strip from that side inward. A point of
//! both surfaces in the bands is `p = S_a(x, c_a + s) = S_b(y, c_b + s')`. By the mean value
//! theorem, coordinate by coordinate, `S_a(x, c_a + s) = S_a(x, c_a) + s alpha` with `alpha`
//! in the enclosure of `S_a`'s partial across the band over the band's piece, and so for
//! `b` with `beta`. `S_a(x, c_a)` is the image of the edge's pcurve at some `t` (or within
//! a piece's slack `d |S_x|` of one, where the pcurve's enclosure overshoots the parameters
//! it is known to reach), so it lies within the face's accuracy on the edge of the edge's
//! point `C(t)`: the larger of the use's recorded bound and the edge's (row `PF1582`: the
//! terms `Face::accuracy` takes for this one use, not its largest over the whole face, which
//! a bound recorded on another edge would set). An end vertex's record is no term (row
//! `PF5806`): it bounds how far what ends there stands from the vertex, not the image's
//! distance from the edge, which the lift measures end to end where not recorded; the
//! vertex's corner reads it (a mitre's vertex where a sphere's seam was carried, recorded at
//! `9e-6`, left both sides of the mitre at it and no band, though measured at `5e-6`);
//! likewise `S_b(y, c_b)` of `C(t')`, and `C(t) - C(t') = (t - t') tau` with `tau` in the
//! enclosure of `C'` over both pieces' parameters. So `(t - t') tau - s alpha + s' beta` is
//! within `e`, the two accuracies, slacks and rounding, of zero, and where the determinant
//! of `[tau alpha beta]` excludes zero, Cramer's rule and Hadamard's bound give
//! `|s| <= |tau| e |beta| / |det|`. Then `p` lies within `|s| |alpha|` of `S_a(x, c_a)`, so
//! within that plus the accuracy and slack of face `a`'s boundary: `sd_a(p)` is no more.
//! A pair of pieces is settled when that bound on either face is within the allowance (an
//! exact edge gives `s = 0`: the faces meet on the edge alone), or when their boxes are
//! apart. The pieces are the edge's parameter cut into 8, 16, ... up to [`MAX_PIECES`]
//! equal parts; a band no count settles is not taken, and the pair is asked whole as
//! before. The choice is made from the geometry before anything is intersected, never
//! after a refusal.
//!
//! **Flat ends** (row `PF1176`). Where the crease closes to a smooth joint at an end of the
//! edge (loft walls meeting at a corner of one section and tangentially at a smooth one), or
//! the whole edge is a smooth joint, `tau`, `alpha` and `beta` lie in one tangent plane and
//! the determinant reaches zero. The bands' sides still decide it: `s` and `s'` are not
//! signed but both run into the bands, so for `w` across the edge's tangent between `alpha`
//! and `-beta` (proved on its sides by interval arithmetic), `s (w . alpha) + s' (-w . beta)`
//! is at most `|w| e` plus `|t - t'|` times `|w . tau|`, and `|t - t'|` is bounded along the
//! tangent by `s`, `s'` and `e` again ([`sided`]). This holds at any angle between the faces
//! but a fold, so smooth joints are banded too, as wide as at the smoothest crease. A pair of
//! pieces takes the smaller of the two bounds each proves.
//!
//! **Both sides at once** (row `PF5267`). A pair of pieces is settled by either face: a
//! common point need only lie within the allowance of one face's boundary. The bands' sides
//! bound `s` and `s'` together, `s (w . alpha) + s' (-w . beta) <= r` (and so the edge's
//! plane below), and the bounds above read each alone, taking the other as zero. A point
//! deeper than the allowance from both boundaries lies at least `(allowed - acc_a) / |alpha|`
//! into the first band and `(allowed - acc_b) / |beta|` into the second at once (each side's
//! slack taken off too), so where those two depths break the tie the pair is settled too
//! ([`Tie::parts`]). At a smooth joint the tie reads `s |alpha| + s' |beta| <= e`, about, so the
//! bound is about `(e + acc_a + acc_b) / 2` where each side alone bounds `e` plus its own
//! accuracy: two sides each fitted within a few millionths of the edge (a corner fill's rib
//! fitted within half the tolerance, `4.4e-6`, and the round beside it, `2.8e-6`, on rig 1207's
//! bar top and boss arc rounded together, whose least bound `2 acc + acc'` is `9.94e-6` at an
//! allowance of `1e-5`) are banded at a smooth joint where no count proved them. The pin's
//! check asks no pair of faces (its tolerance pass reads only each edge against its faces);
//! this reads the same records, and a point deeper than the allowance into both faces is
//! still a crossing. Decided from the pieces before anything is asked.
//!
//! **Planar edges** (row `PF2846`). Where the edge's tangent turns between two pieces and the
//! directions into the bands lie close to it, neither bound settles them: an oblique skin's
//! walls meeting at the section the sweep is cut at (PF2847), a disc leaning 85 degrees,
//! near its top, where the crease between the walls goes through zero and both walls run
//! along the section's plane within a few degrees (the pieces either side of the top a
//! seventh of the circle apart, their bound 2 mm against an allowance of 1e-5). An edge that
//! lies in a plane (proved on its hull, `scx_curve::plane_of`, within the allowance) has a
//! normal `n` across its tangent everywhere: `s (n . alpha) + s' (-n . beta)` is at most
//! `|n| e` plus twice the edge's distance from the plane, whatever `t - t'` (`planar`). So
//! where the two bands run into opposite sides of the plane (each face on its side of the
//! section) each is bounded with no `|t - t'|` term. Read only where no count proves the
//! band without it: the counts are then searched again, the plane used for a pair of pieces
//! neither bound above settles. A band proved before is proved as it was (a split blend's
//! rail at 9 mm, `named_size_round_9`, proved at 8 pieces with the plane, dropped an end run
//! twice as long as at 16 without, whose asks did not decide). Not where the images are
//! linked directly (below), whose link is not through the edge.
//!
//! **Pieces apart** (row `PF2564`). Where a band is wide against a short, bent edge (two
//! blend nets meeting smoothly along a corner patch's edge 1.5 mm long, their bands about
//! 2 mm deep: pt-d9128fea's F15/F32 and F31/F33), the box of a piece near one end meets the
//! box of the other side's piece most of the edge away. Neither bound settles such a pair:
//! the determinant is zero at the smooth joint, and the bands' sides bound `|t - t'|` only by
//! the pieces' spread, so the bound stays a large share of the band at every count. Two
//! pieces whose own stretches of the edge do not meet are then tried apart: the larger box's
//! uv box halved, across or along, whichever leaves the smaller boxes, until every pair of
//! boxes is disjoint ([`apart`], certified boxes, never samples), up to [`APART_READS`] box
//! readings a pair. A pair proved so holds no common point; one not proved fails as before.
//! Pieces whose stretches meet share the edge's points and are never tried. Decided from
//! the geometry before anything is asked, not after a refusal.
//!
//! **Measured edges** (row `PF1483`). A record's stated accuracy can be the allowance itself
//! (rig 1525's blend corners: 6.4e-4 on edges whose pcurve images lie within 1e-13 of the
//! edge), and then neither the bands nor the far end of a short edge have any margin. Where
//! a face's accuracy on the edge is recorded past the zone, the pcurve's image is measured
//! against the edge instead ([`image_gap`]: a certified bound by the mean value theorem over
//! halved pieces of the edge), and the smaller of the two is the side's accuracy. A term with
//! no record (the edge's or the use's) is the zone, never 0: such an entity
//! lies within the body's resolution, not exactly. There the use's lift is measured
//! (`gaps::trim_bound`, row `PF2744`), and the records' own width is kept only where it is at
//! least the certified bound. Both bound
//! the distance the proof reads, `|S_a(p_a(t)) - C(t)|`, so the proof is unchanged. A smooth
//! joint's band is cut to [`WIDEST`] of the box (G-25 P2); a band still not proved is not
//! taken, and the pair is asked whole as before. Where the two sides' accuracies, recorded or
//! so measured, still leave no band (their least bound `2 acc + acc'` at the allowance: a
//! shelled round's corner patch and its walls, each recorded at the zone, which is the
//! allowance; row `PF2436`), both images are measured again, each halved until its bound is
//! under a cap from the room the band leaves ([`fitted`]): its gap sampled at the first
//! pieces' ends plus a third of what the samples leave of the allowance. The band then reads
//! the two bounds, and the corner balls at the edge's ends read their larger in place of the
//! edge's recorded accuracy where smaller (`corner` module doc, "A shared edge decides its
//! own band"). So too where the least bound is a hair under the allowance
//! ([`hair_under`], row `PF2931`), leaving the band too little room for any count to prove
//! (a `seam_at_joint` side face's rail, its mitre net recorded at 8.6e-6 of the 1e-5
//! allowance and its round's image on the edge: certified at 3.3e-6, the band proves at 16
//! pieces). A side already within its cap keeps its record unmeasured.
//! Each side is measured on its own (row `PF9421`, a shelled round's rail fitted 4.95e-6 off
//! the wall and lying on the round to 2e-13): the samples miss the wall's farthest place, so
//! its cap is under its true gap, and it keeps its record. The edge's record, 4.85e-6, is
//! the wall's gap and says nothing of the round, whose own bound is measured all the same: the
//! round's side then holds the images' link, 5.02e-6, and little of its own, whatever share of
//! its allowance the rail's fit used. Read off the record it held 9.86e-6 before any slack, and
//! no count proved the bands. The side that keeps its record is as well bounded as the record is
//! (`gaps::trim_bound_by`), no better. The proofs of a band resting on one measured side spend no
//! more than the edge's share of the pair's budget, so that the pair's asks keep theirs where it
//! does not come out; laying the edge and measuring its sides draw on the pair's budget as before.
//! An image is measured, against the edge or the other image, on its surface unrolled at the cuts
//! it may meet: a closed net steps there by up to the gap its period was shown to
//! ([`unrolled`]).
//!
//! **Stalled sides** (row `PF3223`: a font glyph's walls at its tip, raised on cubics whose
//! handle is collapsed on the tip). Where the band's side is a side of the face's domain
//! along which the partial across vanishes identically ([`Surface::stalls`], read exactly
//! from the net), the first-order step above has `alpha` reaching zero and proves nothing.
//! Taylor's theorem one order further does: with `S_a`'s partial across zero on the side,
//! coordinate by coordinate `S_a(x, c_a + s) = S_a(x, c_a) + (s^2 / 2) alpha` with `alpha`
//! in the enclosure of the second partial across over the piece (the same sign on either
//! side, `s^2 >= 0`). That is the form above with `s^2 / 2 >= 0` in place of `s`, so every
//! rule below reads such a piece's second partial as its `alpha` unchanged, and its bound
//! `k |alpha|` is the point's distance from `S_a(x, c_a)` as before. The form needs the
//! first partial across continuous over the band: a knot across of multiplicity at least the
//! degree strictly between the side and the band's far side (a G1 spline imported as one
//! NURBS, C0 in its parameter) breaks it, and such a band is not read as stalled
//! ([`Surface::stall_reaches`], stall-review-1 F1); its pair is asked whole.
//!
//! **Short edges** (row `PF1503`). A face's box side can run past the shared edge (a wall
//! whose top side is the round's edge and, beyond its end, another edge on the same line).
//! There the band is cut along the side to the edge's stretch, the pcurve's enclosure, where
//! every point of the band's side is an image of the pcurve as above; the box's strip past
//! either end of the stretch is asked with the rest of the box ([`Band::beyond`]). Before,
//! such a band was not taken and the pair was asked whole, the general intersector running
//! along the smooth joint's rim (rig `report-fillet-curvature-three-edges-at-bar-corner`:
//! a wall against a round, 8 to 12 s a pair). Where the pieces' reach is cut short of the
//! box's end ([`proved`], row `PF1629`), the stretch stops at the farthest image of a piece's
//! end, not at the pieces' enclosures, which overshoot the pcurve's end in interval rounding
//! and left the end piece's slack past the allowance at every count (row `PF2420`).
//!
//! **Tubes** (row `PF1603`). At a smooth joint whose pcurve on a face runs through that
//! face's box rather than along a side (a round's foot on a plane), the face's band is a
//! tube of uv boxes along the pcurve, one per piece, each laid across the pcurve in a
//! direction of its own ([`tube`] module doc). Every point of a piece's box is proved to be
//! the pcurve's image at a parameter of a few pieces about it moved along that direction, and
//! every face point of it to lie on the face's side, so the proof below holds for the pieces
//! with no slack. Pieces may drop at the edge's ends, which are asked with the rest of the
//! box. A crease gets a tube as a smooth joint does (row `PF1541`: the tube's proof never
//! reads the angle, and the Cramer bound at a crease is the side band's), its reach the
//! crease's; on a closed surface the tube's claims are proved on the periodic cover (`tube`
//! module doc, "Closed surfaces").
//!
//! **Images measured against each other** (row `PF1541`). The proof links the two faces through
//! the edge, so `e` holds both faces' accuracies on it, and a side's bound is never less than
//! `e` plus its own: `|s| |alpha| >= e` from either rule (`det <= |tau| |alpha| |beta|`, and
//! `w . alpha <= |w| |alpha|`). Where the accuracies are a third of the allowance or more
//! (offset nets fitted within 4e-6 of the edge at an allowance of 1e-5: rig 4567's shelled
//! vase), no count of pieces can settle the bands that way. The two pcurves' images can still
//! lie far closer to each other than to the edge (4567's rims: 2e-14 and 5.6e-6 apart, each
//! 4.1e-6 off the edge). So there, decided from the accuracies before any piece is cut, the
//! images are linked directly: `S_a(p_a(t)) = S_b(p_b(t)) + g(t)` with `|g| <= G`, a certified
//! bound ([`images_apart`]), and `S_b(p_b(t)) - S_b(p_b(t')) = (t - t') tau` with `tau` in the
//! enclosure of the image's tangent `S_u u' + S_v v'` over both pieces (where that does not
//! settle a pair whose stretch crosses a break of side `b`'s surface, the tangent of the
//! slabs between the breaks, an end slab's part added to `e` instead: [`image_tangent_split`],
//! row `PF3424`, a sweep's inner arc edge whose pcurve starts 2 ulps before the line leg's
//! joint). The same equation
//! follows with `G` in place of the two accuracies in `e`; each side's bound still adds its
//! own accuracy, the distance from its image to the edge. Where the images are further apart
//! than the allowance less the smaller accuracy, the band is not taken. Where the least bound
//! through the edge is under the allowance by a hair (row `PF2850`: an offset dome's halves,
//! each side recorded at a third of the allowance less its rounding), the room it leaves is
//! about the rounding, which the slacks overrun at every count; so wherever that bound takes
//! half the allowance or more, the images are measured too, and the closer link taken.
//! Tubes are linked so at a crease too (row `PF2742`, `band_of`'s `tube_link`): two rounds'
//! mitre nets meeting at a ridge, each 3.3e-6 to 4e-6 off the mitre edge.
//!
//! **Slanted sides and narrow ends** (row `PF1811`). A side band's every bound holds its
//! slack, the pcurve's distance `off` from the side times the speed across. Where that plus
//! the accuracy reaches the allowance (a chamfer's rail across a loft face's box, slanted
//! 0.07 of a 0.25 wide box, mm across), no count of pieces proves it. Where either face has
//! a narrow end, the pcurve gets a tube instead, as one running through the box does; so
//! too where either face is procedural, whose pair is refused unbanded before anything is
//! asked (row `PF2404`: a round's rail on a boss cylinder dipping 0.01 mm toward the edge's
//! vertex where the round rolls onto a plate's round, the joint's slack 1e-2 mm against an
//! allowance of 1e-5); so too beside a provable side band or a tube ("Floored sides", rows
//! `PF2564`, `PF2850`); elsewhere the pair is asked whole as before (rig 16806's shelled loft walls, which tubes
//! there left to asks that ran out the offset's budget). A tube may drop end runs; where the
//! edge ends at a vertex the other face narrows to (a chamfer collapsing at a crease's top),
//! the asks would meet the faces along the joint beyond the dropped run. Pieces of either
//! face lying in its narrow end (`narrow` module doc) are settled without a bound, and where
//! a proved band's dropped run reaches past the other face's narrow end there, finer counts
//! up to [`MAX_FINER`] are tried for one that drops less; the first proved band is taken
//! where none does. Sizing chosen from the geometry, not after a refusal.
//!
//! **Floored sides** (row `PF1541`, 15513's thickened loft walls: the offset nets' pcurves
//! 0.018 mm off their boxes' sides, mm across, at an allowance of 1e-5). Where both sides of
//! an edge are slanted so, every pair of pieces fails at every count, and the pair asked whole
//! ran out its budget along the joint. Both pcurves then get tubes, which carry no slack; the
//! images are linked through each other as for side bands where the accuracies need it (a
//! tube's pieces are its pcurve's images moved across, so the link holds for either). The
//! tubes drop a run at each end where another edge comes in, and at a smooth joint the run's
//! asks meet the faces along it; so there finer counts up to [`MAX_FINER`] are tried while a
//! run reaches past the ball its corner sizes where the faces' meeting sizes it
//! (`corner::ball_size`), and the finest proved is taken. At an ordinary crease the faces part
//! at first order and the run's asks find them apart (see "Runs the corner covers"); so too
//! where they part within the rim's least ball (rig 16806's walls, left at their first count).
//! Decided from the sides, not after a refusal. One slanted side beside a provable side
//! band (row `PF2564`: 11429's upright round, its pcurve on the revolved face 0.149 mm off
//! the box's side, the plane's side clean) gets a tube as wide as its own certified offset
//! from the side, no chosen factor, and the provable side keeps its band; rig 16806's walls
//! keep their verdicts. So too one slanted side beside a tube (row `PF2850`, the shell under
//! a G2 corner: the top's pcurve 0.5 mm off its box's side by edge 25's end, beside the fill
//! offset's tube). The pair is not floored, so the two are not linked through their images
//! (`via` none, or no band where the accuracies need that link), and a side band's every
//! piece is then bounded with its slack, past the allowance at every count: the band was
//! never proved, and the pair was asked whole along the joint, where it was refused. The
//! slanted side takes its tube instead. The accuracies are those
//! measured again where they leave no band ("Measured edges", row `PF2436`): where that
//! refit leaves room, `slanted` reads the refit accuracies, and floored tubes are still
//! linked through their images where those lie closer than the two accuracies together;
//! where it leaves none, floored tubes and a crease's tubes are linked so (below) and other
//! tubes are asked whole.
//!
//! **Runs within the ball** (row `PF1983`). A dropped run is left to the asks, and the corner
//! ball's hole takes it out only where the ball reaches past it; beyond it the asks meet the
//! faces along the joint, where they touch (a flared loft's offset side plane against its
//! round's offset net, dropping 9.4 mm at eight pieces where a ball reads to 0.26 mm).
//! At a smooth joint the faces part at second order and stay within the allowance of each
//! other on into the ball. A crease usually parts at first order, but can close to one
//! tangent plane at an end (see "Runs the corner covers"). So
//! at a smooth joint, where a proved band's run reaches past half the farthest a ball at that
//! end can be read (`corner::widest`: the nearest other edge, and the radius past which a face
//! may stop being a graph over the ball's plane; half, row `PF2945`, because the ball is sized
//! to hold the certified image of the run's hull with the foot, about twice the run: a 0.404
//! run on SolidCraft's sliver rim round wanted a 0.82 ball where 0.59 reads), the band is
//! proved once more on a graded cut ([`Cut`]):
//! the same pieces, with the dropped run's pieces alone cut finer toward the end, the finest
//! by the power of two that brings the run's reach within half the ball's (a run of the
//! finest pieces holding up to two of them, as the even cuts drop), so a few pieces are
//! added only where the run was and the proved middle is cut as before. Re-cutting the whole
//! edge finer instead (up to [`MAX_FINER`] pieces, each proved against every other) doubled
//! a round's whole check; cutting the run's pieces evenly finer tripled a notched rim
//! round's; halving them toward the end (pieces as long as their distance from it) left runs
//! of three and four pieces, as long again as the ball.
//! Where the ball is cut short by another edge passing near the vertex
//! (`corner::Widest::capped`, row `PF2931`: a rail ending at a blend's cut 7e-4 mm or less
//! from the seam vertex of the face it runs on), the run is brought within half the ball,
//! so the one hole about the foot holds every run leaving the vertex, up to
//! [`CAPPED_LEVELS`] finer; `corner::widest` reads the near edges' distance as finely as
//! the run's reach needs.
//! Then, at a smooth joint, the ball that holds each run so left is asked for, where it reaches
//! past the widest (row `PF6275`: up to four times the run, where the joint crosses the chart
//! askew). At an end where no ball reaching past the run is proved it is cut a level finer, and the
//! first cut whose runs are all sized so is taken ([`first_held`]); where none is, or the
//! edge's share runs out, the band above stands.
//! The graded band is taken where it brings every such run within its ball; otherwise the
//! band first proved is, as where the ball cannot be read at all. Sizing chosen from the
//! geometry before anything is asked, not after a refusal.
//!
//! **Runs the corner covers** (row `PF5267`). A crease usually parts at first order, and
//! a dropped run's asks find them apart only once they have parted by more than the
//! allowance; a run reaching far past the corner's ball leaves the asks to meet the faces
//! along the joint near the vertex, where the intersector may refuse them (the bottom loop of
//! a two-circle loft rounded at 0.05: its round's tubes against the bevel's wall, proved at 16
//! pieces once both depths are read at once, "Both sides at once", dropped 4.3e-3 at a vertex
//! whose ball is cut to 1.24e-4 by a near edge, and the ask 1.2e-3 from it was refused). So a
//! crease's proved band is taken only where each run lies within half the widest ball its
//! end can read (`corner::widest`, the bar grading brings a smooth joint's run under, row
//! `PF2945`); otherwise finer counts are tried, the search stopping at the first that brings
//! every run within, and the finest proved is taken where none up to [`MAX_PIECES`] does. Those
//! finer counts are charged to the edge's share of the pair's budget (what is left over the
//! edges still to band and the asks after them), capped by what the counts before them left of
//! that budget, and the finest proved is taken once it runs
//! out: a run the bar reaches only far past any count (a shelled disc's flat against its R5
//! round, whose corner ball is cut to 2.7e-3 by a near edge, run 0.46 at 32 pieces and 0.014
//! at 2048), searched to [`MAX_FINER`] with the pair's whole budget, left the asks after it
//! too little (rig 26766, `FacesCross` `Exhausted`). Where the ball cannot be read the band is
//! taken as before. Sizing chosen from the geometry before anything is asked, not after a
//! refusal.
//!
//! Where no count up to [`MAX_PIECES`] brings a crease's run within, the finest proved band's
//! run is graded as a smooth joint's is ("Runs within the ball"), and the graded band is taken
//! where it brings every run within (row `PF5823`). A tube's first piece at an end drops at
//! every count, its `T` unable to grow past the edge's end (`tube` module doc), and the next
//! too where another edge leaves the vertex beside it, so the run is one or two even pieces
//! however finely the edge is cut, and a long edge leaves it long: the coil groove's flank
//! pair, a crease about 74 mm long with its faces' normals 120 degrees apart, dropped 0.29 mm
//! (two of 512 pieces) at a foot corner whose ball a near rib cuts to 0.0172, and the asks
//! beside the run met the faces
//! along the crease there and were refused. Its graded pieces near the end grow as they leave
//! it, and the full-width boxes of the larger ones ran into the rib, which leaves the vertex
//! at a shallow angle; so a graded cut whose full-width tubes are not proved is proved once
//! more with narrow tubes ("Narrow tubes" in the `tube` module doc), a proof search over a
//! stated sizing.
//!
//! Even within half the widest ball, a crease can close to a common tangent plane at one
//! end. Two upright rounds meeting under a rounded lid leave just such a crease between the
//! rim's tori. At that end the meeting can call for a smaller ball (`corner::ball_size`).
//! Grade toward it where the run reaches past half its radius. Where the meeting does not
//! size a ball past the rim minimum, leave the run alone: grading every crease end spent
//! the notched draft rims' budget for nothing.
//!
//! The crease's graded proof is optional, like the finer counts: both its
//! widths together are charged to what is left of the edge's share, capped by what is left of
//! the pair's budget, and the finest band the counts proved is
//! kept where they run out; nothing is tried again after an exhaustion or a refusal. A smooth
//! joint's graded proof ("Runs within the ball") is not optional and spends the pair's budget
//! as before, and its full-width graded tubes, where not proved, are tried narrow too.
//!
//! **Failing ends** (row `PF2297`). Where an edge ends at a point where a face's chart is
//! singular (a round's end ball, a sphere, whose meridian edge runs to its pole, where it
//! touches a cone), the pieces near that end have uv boxes stretched across the whole
//! narrowing chart, and no count of pieces proves their pairs: at every count the pairs
//! within about a twentieth of the edge from the pole fail both bounds. So a pair that
//! fails where one of its pieces lies wholly within a tube's end run ([`tube::END_RUN`] of
//! the even cut at either end) drops that piece and every piece of either side nearer that
//! end: what is kept is proved, pair by pair, and the dropped runs are left to the asks as a
//! tube's are, a side band cut along its side to the kept pieces' stretch ([`Band::beyond`]
//! puts the strip past it in the rest). Their reach from the vertex sizes the corner ball
//! there, whose hole takes them out of the asks where the ball is proved (`corner` module
//! doc, "Spheres": the ball at a pole is read on the sphere turned so the vertex is on its
//! equator). The first count that proves a band so is taken, except at a smooth joint ending
//! at a net's collapsed side with no procedural face, where the finest is (row `PF2606`): its
//! dropped runs are the shortest, so the pole's ball that must reach past them is the least,
//! where grading may not shorten them. Rig 1207's F7/F10 at 128 pieces dropped 0.136 at the
//! pole end, not graded (`corner::widest` is not read at that corner), and the ball sized past
//! it read the faces tangent; at 512 it drops 0.050 and the ball is proved. Every count is tried
//! anyway where none proves a band without drops. A procedural pair keeps the first: its
//! runs are graded where a round vanishes, and the finest cut's asks cost the elbow halves'
//! rounds 2.4x. A band proved so is taken only where no
//! count proves one without such drops,
//! and only where a face is a blend's procedural surface or the edge is a smooth joint ending
//! where a face's net side collapses to the vertex, read there by its pole factor: without
//! the band a procedural pair is refused before anything is asked, and a pair whole along
//! such a joint is asked across the joint up to the pole (row `PF2503`: rig 1207's F7 and
//! F10, whose whole ask the intersector refuses at the joint's pole end; the dropped runs
//! end at corner balls, which read the net by its factor and decide them). So too where
//! both faces collapse to the edge's end vertex, crease or joint (row `PF2624`: two walls of
//! a loft to a tangent tip, whose crease closes to tangency at the apex, so the pieces there
//! fail as at a smooth joint's pole, and the pair asked whole ran the intersector into the
//! tip): the corner ball there reads both faces by their factors (`corner` module doc, "Two
//! faces collapsed to the vertex"). Not at every
//! smooth joint: a round's ball against its neighbour (`touching_flat` at radius 11) is
//! decided whole, and its dropped runs' asks are refused. Elsewhere the
//! pair is asked whole as before (sphere against torus at the same balls: the whole ask
//! decides it, the dropped runs' asks beside the joint do not). Decided at each count from
//! the pieces before anything is asked, never after a refusal.
//!
//! **Resting corners** (row `PF6737`: the hull of two circles). A net that holds a corner's
//! control point again beside it has a zero partial there ([`super::corner::rests_at`], read
//! exactly from the net), and no count may prove the pieces at that corner. Where both faces
//! rest so at an end of the edge, a band that only its end pieces fail is kept with that run
//! dropped, as at a net's collapsed side, the finest count's; the run is left to the asks. The
//! test says nothing of the rest of the edge: two patches `(u^2, v, 0)` and `(0, v, u^2)` rest
//! along the whole of the edge they share. It only lets the failing-end search run, and every
//! pair of the pieces kept is proved as anywhere else. On the oloid, whose panels rest at one
//! corner, every count failed at the piece there alone. Thrown away instead, the pair was asked
//! whole, and the intersector's edge solves swept the joint's whole length box by box at the
//! resolution: work that grows with the joint's length over the resolution, and that ended early
//! only where a box at the corner happened to be refused, which rounding decides (an oloid in
//! place ended in 17 s, the same one scaled by 25.4 or turned not in 30 minutes).
//!
//! **Closed edges.** On a ring the pieces either side of where it starts meet in space at
//! parameters a whole period apart. There `C(t) - C(t')` is taken the short way, across the
//! start: the spread over the two arcs times the hull of `C'` over both, plus the gap between
//! the edge's ends (their rounding).
//!
//! **Windows longer than a period** (row `PF7435`). A face of a closed surface whose two ends
//! lean, one past the other, has a uv box longer than a period (a torus cut by a slit turned off
//! its symmetry: 1.02 turns), and it is asked over one period of it (`super::inner`). What a band
//! takes past that window's end is the same strip of surface at the window's other end, a period
//! over, so the band is taken out there too, and its part asked with the rest of it
//! ([`Strip::laps`]). Before, that end was asked with the joint still in it, along which the
//! intersector refuses the pair. The proof is of the band's points, which are those of its copy:
//! only the boxes the proof kept are moved, by one period each way and no more (a multiple of the
//! period rounds before it is added), and a side whose move rounds is rounded into the box
//! ([`turned_inside`]). A window longer than two periods, or more than [`MOST_TURNED`] boxes, gets
//! no copies: its asks run as they did, with the joint in them.
//!
//! **Narrow bands on a closed edge** (row `PF2986`). A band's reach (`APART` allowances over
//! `sin theta`) does not shrink with the count: every piece of either side is that wide in
//! space, so the pairs whose boxes meet span the same arc of the edge at every count, and
//! the edge's tangent turns over that arc as much at 512 pieces as at 8. Where the edge's
//! curvature is large against the reach, the enclosure of the tangent over a pair (`g / c` in
//! [`sided`]) and the partials across over a tube's hull then stay loose at every count,
//! and no count proves the band (the `pm1_8c` tee's chord round moved in by 7 against its
//! branch moved to radius 1: their rail, a ring 12.7 mm long, against a reach of 0.41 mm;
//! the bound stays 1.29e-5 at an allowance of 1e-5). So on a closed edge whose band no count
//! proves at the full reach, the counts are searched once more with both sides' reach cut
//! to [`RING_NARROW`] of it: a proof search over a stated sizing, as the counts and the
//! narrow tubes' are (the proof holds at any width). Where the full reach proves it is
//! taken, so no band proved before changes; where neither does the pair is asked whole as
//! before.
//!
//! **Long edges** (row `PF8294`). While a piece is longer than the bands reach from the edge, a
//! finer cut has it meet less of the edge; once it is shorter, the pairs whose boxes meet span
//! the same arc at every count ("Narrow bands on a closed edge"). On an edge long enough
//! [`MAX_PIECES`] is reached first: a bevel's rail 65 mm round a torus's turned slit (one edge since
//! the torus keeps its own seams, row `PF7095`) has pieces of 0.128 mm there against a reach of
//! 0.085, and is proved at 1024. So where a face is procedural, an open edge that no search above
//! proves and whose pieces are still longer than the reach is cut finer, until they are not or up
//! to [`MAX_FINER`] ([`finest_long`]), at the full width and through the edge or the link the first
//! search read. Those counts are charged to the edge's share of the pair's budget, as a crease's
//! are ("Runs the corner covers"); where they prove none the pair is left as before. Decided from
//! the edge before anything is asked. A short edge stays at [`MAX_PIECES`]: cut finer whatever its
//! length, a crease 0.36 mm long got a band of thousands of boxes, and the asks around them ran
//! to the pair's cap where the pair asked whole is decided.
//!
//! **Procedural nets** (row `PF1620`). A procedural face other than a blend's is read as its
//! net, within the net's bound (its pad) of the face's points at the same parameters (the
//! `cross` module doc, "Procedural faces as their nets"). Every image the proof reads is the
//! net's: the pcurve's image lies within the face's recorded accuracy plus one pad of the
//! edge (a measured gap, [`image_gap`], is the net's own), and a common point of the faces
//! within one pad of each net's point. So each side's accuracy is taken with a pad more on
//! each count, and two images measured against each other ([`images_apart`]) are a pad of
//! each further apart. Nothing else in the proof changes; with no pad it is as before.
//!
//! **Procedural definitions** (row `PF2461`). Two pads and an accuracy can take the whole
//! allowance on their own: a path sweep's walls fitted within 2.4e-6 and 5e-6 of their
//! definitions (`scx-make` `sweep_open`, the bent chain round the quarter turn) leave no
//! band at any count, and the ask along their crease ends unresolved at its corner. A
//! fitted face whose definition encloses its partials over the face's box (a path sweep, an
//! extrusion or revolution of a NURBS generator, a drafted wall of a line or NURBS
//! generator: `Surface::along` from the definition's formula) is read here as that
//! definition instead, whose points are the face's: no pad, and every enclosure the proof
//! reads (speeds, partials, boxes, images) is the face's own. Its asks still read the net;
//! the band's proof is of the face's points, which is all the asks' cut needs. Read it where
//! the two pads alone are predicted to leave no band ([`pads_leave_no_band`]) or a straight
//! meridian screw flank's net reaches the allowance with rim records at a shared edge
//! (#742). Elsewhere the net's tighter enclosures prove more. A drafted wall's net
//! within 1e-6 proves its smooth joints' bands. The wider partials of its definition
//! proved none, which left the pairs refused. The choice is made before any ask
//! (`cross`, `pair`).
//!
//! **Sharp creases** (row `PF5874`). [`pads_leave_no_band`] predicts, from the pads alone,
//! when the individual estimate through an edge (Cramer's, each side on its own) consumes
//! the allowance; it is an estimate of what the nets can prove, not a bound on it. The
//! least bound above is a right angle's. With the partials across projected square to the
//! edge `theta < pi / 2` apart, `det` is `|tau| |alpha| |beta| sin theta`, so Cramer's rule's
//! estimate of `|s| |alpha|` is at least `e / sin theta`, and the same angle limits how well
//! a separating direction bounds either side on its own; [`least_at`] grows the link's share
//! `acc + acc'` by `1 / sin theta` there, and is [`least_of`] from a right angle up. The
//! angle is the pair's sharpest crease as its midpoint readings see it ([`crate::parting`]
//! of each shared edge, at its middle, as the fold is; a right angle where none is read): a
//! midpoint need not see a varying crease's sharpest point, and the definition's leaving
//! angle need not be the projected angle of the fitted partials about the tangent the proof
//! uses. So the estimate only chooses, up front, which surface the band proof reads (the
//! nets or the definitions, PF2461's route); it never discards a pair, and the proof's own
//! enclosures still settle every cut. The nets can prove where the estimate says they
//! cannot: the tie between the depths (module doc, "Both sides at once") or images measured
//! against each other ([`Images::of`], whose link can be well under the pads' `acc + acc'`)
//! both can (the counterexamples in the tests, review 1218zzIE); and a definition's wider
//! enclosures can lose a proof the net would have found on another pair. Measured: a 6 x 6
//! square tilted 0.5 under two turns up 40 (`scx-paths` `sc_b16_sweep`), its walls fitted
//! within 1.4e-6, meets at corners where the twist carries them forward at 32 degrees; on
//! the nets no count to 512 proved the band (a link of 4.0e-6, a side's 2.6e-6), the pair
//! was asked whole along the joint and refused at the start corner. On the definitions the
//! link is 1.8e-6 and the band proves at 512 pieces.
//!
//! **Framed sweeps** (row `PF2580`). A chain swept by a twist, an end scale or an upright
//! direction (`scx-make` `sweep_open`, the bent chain round the quarter turn) has walls
//! fitted within about 5e-6 of their definitions and edges recorded at the same bound: each
//! face's accuracy on its net, its own and twice the pad, is past the allowance, and the
//! pair was refused before anything was asked (`cross` module doc, "Procedural faces as
//! their nets"). Read on the definitions, each side's accuracy is its own, under the
//! allowance, so the pair is kept for its bands, the strips on the nets having no width; a
//! pair any of whose shared edges is not banded is refused as before. The walls are the one
//! motion of the profile, `S(u, v) = M(u, g(v))` for every frame law (`PathMotion`: the
//! frame's turn, the twist and the scale act on the profile point alike), so the images of
//! the two walls' pcurves along the edge they share are both `M(u, g)` at the chain's corner
//! `g`, within rounding of each other, while each lies its own fit from the edge. The link
//! through the images ("Images measured against each other") is then taken wherever its
//! certified gap is under the two accuracies together, as at floored tubes: an upright
//! sweep's walls, each image 3.3e-6 off the edge, leave the least bound through the edge at
//! 9.997e-6 against an allowance of 1e-5, which no count proves; through the images they
//! prove. Tubes are linked so where floored, and at a crease where the least bound leaves
//! under [`ROOM_SHARE`] of the allowance (row `PF2742`, "Images measured against each other").
//! Decided from the reading before any piece is cut.
//!
//! **Creases on a plane** (row `PF2576`, SD250; [`crease`]). A plane and a NURBS face that
//! share an edge whose pcurve on the net runs across its box (an offset shell's cap plane
//! against its walls' offset nets, a rim plane against a cavity's) get no side band, and
//! were asked whole, the intersector tracing the crease from end to end. The edge lies on
//! the plane, so the net's height over the plane is about zero along the pcurve and leaves
//! it at a certified rate: the net's uv box is cut into cells, each proved to hold no
//! common point (its heights miss the plane's), to lie outside the face, to lie within the
//! allowance of an end of the edge, or to hold common points only within the allowance of
//! the edge (each point the pcurve's point moved a bounded way along a chosen direction,
//! by the mean value theorem on the height: the band's Cramer bound read on the one face).
//! Tried once a pair (`cross`, `pair`): before the strips and bands where a shared edge's
//! pcurve lies too far off its box's sides for a side band ([`crease::across_the_box`]),
//! else at the first ask they leave. Where every cell is decided the pair holds no crossing
//! and nothing is asked; otherwise it is asked as before, with what the proof left of its grant
//! (at least half: `cross`, `CREASE_SHARE`).
//! A flat net, a plane's NURBS twin, is read as the plane is (row `PF6926`). Two curved faces are
//! proved so from pairs of their cells ([`both`], row `PF6873`).
//!
//! **Linked where nothing else proves** (rows `PF3808`, `PF3809`). A smooth joint's tubes are
//! not linked through the images where the edge's own proof can serve ("Images measured against
//! each other": a round's tubes linked at a smooth joint leave a dropped run the asks do not
//! decide, where the pair asked whole did). Where a face is procedural and the joint is slow,
//! the pair with no band is refused before anything is asked (the `cross` module doc, "Blend
//! faces"), so nothing decides it but a band. There the images are linked: up front where the
//! least bound through the edge reaches the allowance, so no count can prove a band through
//! it (F21's two creases of round 128 against the mitre nets of rounds 130 and 132, parting
//! 3.4e-3 rad short of a straight angle, both edges a marched seam recorded at 3.47e-6: the
//! least bound 1.05e-5 at an allowance of 1e-5, the images 5.5e-6 apart); and after every
//! other search where it does not (F21's rail of round 128 on the rib round, its pcurve there
//! bounded at 9.83e-6 and the mitre net's exact: the least bound 9.83e-6, no room at any
//! count; the images 6.7e-6 apart, and through them the band proves). The link is the one
//! [`Images::of`] certifies; no tolerance moves, and where it does not prove the pair is
//! refused as before.

use core::cell::OnceCell;
use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::{Brep, CellSides, Edge, EdgeId, EdgeShape, Face, FaceId, UseGeom, UvSide, VertexId};
use scx_curve::plane_of::{PlaneOf, plane_of};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::UvDomain;
use scx_num::eft;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::Bound;
use crate::gaps::{KeptLifts, Lifts, trim_bound_by};
use unrolled::{Unrolled, may_step, over_cuts, unrolled};

pub(super) mod both;
pub(super) mod crease;
mod tube;
mod unrolled;
pub(super) use tube::KeptBoxes;

/// How many allowances apart, over `sin theta`, the band's far side is put from the other
/// face: far past the coincidence, so the intersector separates the band's sides from the
/// other surface in a few boxes even on bent walls (16 allowances left the turned square's
/// pair at 0.3 s, 256 at 0.09 s, 4096 at 0.02 s). A choice of method, not a tolerance: the
/// band is proved whatever its width, and a band the proof does not settle is not taken.
const APART: f64 = 4096.0;

/// The first count of pieces along the edge.
const FIRST_PIECES: usize = 8;

/// The most pieces along the edge a search tries first: past it only a long edge is cut finer, up
/// to [`MAX_FINER`] (module doc, "Long edges").
const MAX_PIECES: usize = 512;

/// The most pieces along the edge where a band proved at [`MAX_PIECES`] or fewer is cut
/// finer, for a tube's dropped end run to come within the other face's narrow end (row
/// `PF1811`, `band_of`), the finest a graded cut's end pieces are (row `PF1983`, [`Cut`]), and
/// the finest a long edge is cut (row `PF8294`).
/// A choice of method like [`MAX_PIECES`]: the band first proved is taken where no finer
/// cut does it.
const MAX_FINER: usize = 4 * MAX_PIECES;

/// The levels a graded cut may go past [`MAX_FINER`] at an end where a face vanishes (row
/// `PF2295`, `corner` module doc, "A face vanishing at the vertex"): no ball is read there,
/// so the run must come within the radius the blend sizes, about `sqrt(2 rho allowed)`
/// (0.0045 mm for a 1 mm round at the 1e-5 allowance), from about a millimetre. A graded
/// cut adds about two pieces a level, so these add about a dozen pieces at such an end. A
/// choice of method like [`MAX_FINER`].
const VANISH_LEVELS: u32 = 6;

/// The levels a graded cut may go past [`MAX_FINER`] at an end whose ball is cut short by
/// another edge passing near the vertex (row `PF2931`, [`super::corner::Widest::capped`]): a rail
/// ending at a blend's cut a few hundredths of a micron to a micron from the seam vertex of
/// the face it runs on, whose balls are cut to that distance, so the run must come within
/// it from about half a millimetre. A graded cut adds about two pieces a level, so these add
/// at most about thirty pieces at such an end, and only where a run reaches past its ball.
/// A choice of method like [`MAX_FINER`].
const CAPPED_LEVELS: u32 = 16;

/// How many times [`Strip::outside_past`] halves a band's strip past its stretch, along the
/// side and across it (row `PF3438`). A method constant, not a tolerance: every piece taken is
/// proved outside the face by its own cell test, so it widens no bound; it only sets how near
/// the edge's end vertex the boxes taken can reach (the finest piece a 64th of the strip
/// across, and a 128th of it along the side). The rest of the strip is asked as before.
const PAST_HALVINGS: u32 = 6;

/// A cut of the edge's parameter into pieces: `n` equal ones, except that at each end the
/// first `k` of them may be graded (`graded`, `(k, m)` per end; `(0, 0)` keeps the end's
/// pieces as they are): cut at points of the even cut into `n 2^m`, whose pieces `d` long
/// are taken four at the end and then two at each doubled length, `d` four times, `2d`
/// twice, `4d` twice, ..., to the block's inner end ([`graded_at`]). Every piece past the
/// first four is at most half as long as its distance from the end, as an even cut's
/// pieces away from the end are: so the pieces near the end drop as the even cut into
/// `n 2^m` drops them (module doc, "Runs within the ball"), for `2m + 2` pieces or so in
/// place of `k 2^m`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Cut {
    n: usize,
    graded: [(usize, u32); 2],
}

impl Cut {
    /// `n` equal pieces.
    pub(super) const fn even(n: usize) -> Self {
        Self {
            n,
            graded: [(0, 0); 2],
        }
    }

    /// `n` equal pieces with `graded`'s blocks cut finer. An end with no level to add keeps its
    /// equal pieces: a block of six or more would lose points even at level zero ([`graded_at`]).
    fn of(n: usize, graded: &Graded) -> Self {
        let block = |g: Option<(usize, u32, f64)>| match g {
            Some((k, m, _)) if m > 0 => (k, m),
            _ => (0, 0),
        };
        Self {
            n,
            graded: graded.map(block),
        }
    }

    /// The cut's points over `span`, increasing, from its start to its end: the even cut's
    /// `t0 + (t1 - t0) k / n` (`t1` at `k = n`), and in a graded block points of the even
    /// cut into `n 2^m` (the same points where they meet: `k 2^m / (n 2^m)` is `k / n`
    /// exactly).
    pub(super) fn points(self, span: (f64, f64)) -> Vec<f64> {
        let n = self.n.max(1);
        let [(k0, m0), (k1, m1)] = self.graded;
        let (k0, k1) = (k0.min(n / 2), k1.min(n / 2));
        let (n0, n1) = (n << m0, n << m1);
        let (g0, g1) = (graded_at(k0 << m0), graded_at(k1 << m1));
        let mut out = Vec::with_capacity(n + 1 + g0.len() + g1.len());
        out.push(span.0);
        out.extend(g0.iter().map(|&j| even_at(span, n0, j)));
        out.extend((k0.max(1)..=n - k1.max(1)).map(|j| even_at(span, n, j)));
        out.extend(g1.iter().rev().map(|&j| even_at(span, n1, n1 - j)));
        out.push(span.1);
        out
    }

    /// The same grading at both ends, the larger block and the finer cut of the two: for the
    /// face's other boundary pieces, whose ends at the edge's vertices are not told apart
    /// (`tube` module).
    pub(super) fn both_ends(self) -> Self {
        let [(k0, m0), (k1, m1)] = self.graded;
        let g = (k0.max(k1), m0.max(m1));
        Self {
            n: self.n,
            graded: [g, g],
        }
    }

    /// The even cut's points `k` pieces in from each end over `[t0, t1]`: a tube may drop
    /// its pieces only up to these (`tube` module doc).
    pub(super) fn run_ends(self, span: (f64, f64), k: usize) -> (f64, f64) {
        let n = self.n.max(1);
        (even_at(span, n, k), even_at(span, n, n.saturating_sub(k)))
    }

    /// Its count of equal pieces.
    pub(super) const fn n(self) -> usize {
        self.n
    }
}

/// The graded block's inner points ([`Cut`]), in pieces of the finer even cut from the end,
/// increasing, short of the block's length `len` (the block's inner end, an even point): `1,
/// 2, 3, 4`, then each step the largest power of two at most half the distance so far, cut
/// to what is left: `6, 8, 12, 16, 24, ...`.
fn graded_at(len: usize) -> Vec<usize> {
    let mut out = Vec::new();
    let mut at = 1;
    while at < len {
        out.push(at);
        let step = if at < 4 { 1 } else { 1 << (at / 2).ilog2() };
        at += step;
    }
    out
}

/// The `k`-th point of the cut of `[t0, t1]` into `n` equal pieces (`t1` at `k >= n`).
#[allow(clippy::cast_precision_loss)]
fn even_at((t0, t1): (f64, f64), n: usize, k: usize) -> f64 {
    if k >= n {
        t1
    } else {
        t0 + (t1 - t0) * (k as f64 / n as f64)
    }
}

/// The widest band, as a share of the box across it.
const WIDEST: f64 = 0.25;

/// The share of the full reach a closed edge's bands are searched again at, where none
/// proves at the full reach (module doc, "Narrow bands on a closed edge"). A choice of
/// method like [`WIDEST`], not a tolerance: measured on row `PF2986`'s ring, a quarter and a
/// sixteenth both prove (at 128 and 64 pieces), the full reach at no count.
const RING_NARROW: f64 = 0.25;

/// `bx` less one face's bands `strips`, each with its copies a period over ([`Strip::laps`]): the
/// side bands' strips, then the tubes' boxes and the copies in one sweep, so that two edges' tubes
/// cut at one place but for a rounding leave no box that wide between them (`corner::less_all`, row `PF7012`).
pub(super) fn beyond_all<'s>(
    strips: impl Iterator<Item = (&'s Strip, &'s [Extent2d])>,
    bx: Extent2d,
) -> Vec<Extent2d> {
    let mut tubes = Vec::new();
    let mut rest = vec![bx];
    for (strip, laps) in strips {
        tubes.extend_from_slice(laps);
        match strip {
            Strip::Side(b, _) => rest = rest.into_iter().flat_map(|x| b.beyond(x)).collect(),
            Strip::Tube(t, _, _) => tubes.extend_from_slice(t),
        }
    }
    rest.into_iter()
        .flat_map(|x| super::corner::less_all(x, &tubes))
        .collect()
}

/// A face's band along the shared edge: the strip of its uv box from the edge's side inward.
#[derive(Clone, Copy, Debug)]
pub(super) struct Band {
    /// 0 when the edge is a line of constant `u` (the band runs across `u`), 1 for `v`.
    across: usize,
    /// Whether the edge is at the box's high end in that direction.
    high: bool,
    /// The edge's constant coordinate, the box's side.
    side: f64,
    /// The band's width in uv.
    width: f64,
    /// The stretch of the side the edge runs along, when it is not the box's whole side
    /// (`None`): the band is cut to it, and the box's strip past either end of it is left
    /// to the asks with the rest of the box.
    along: Option<(f64, f64)>,
}

impl Band {
    fn across_of(self, bx: Extent2d) -> (f64, f64) {
        if self.across == 0 {
            (bx.x_min(), bx.x_max())
        } else {
            (bx.y_min(), bx.y_max())
        }
    }

    fn with_across(self, bx: Extent2d, lo: f64, hi: f64) -> Option<Extent2d> {
        if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        if self.across == 0 {
            Extent2d::from_bounds(lo, bx.y_min(), hi, bx.y_max())
        } else {
            Extent2d::from_bounds(bx.x_min(), lo, bx.x_max(), hi)
        }
    }

    /// `bx` cut along the side to the edge's stretch; `None` when nothing is left.
    fn on_stretch(self, bx: Extent2d) -> Option<Extent2d> {
        let Some((a, b)) = self.along else {
            return Some(bx);
        };
        if self.across == 0 {
            Extent2d::from_bounds(bx.x_min(), bx.y_min().max(a), bx.x_max(), bx.y_max().min(b))
        } else {
            Extent2d::from_bounds(bx.x_min().max(a), bx.y_min(), bx.x_max().min(b), bx.y_max())
        }
        .filter(|e| e.x_min() < e.x_max() && e.y_min() < e.y_max())
    }

    /// The parts of `bx` past either end of the edge's stretch along the side.
    fn off_stretch(self, bx: Extent2d) -> Vec<Extent2d> {
        let Some((a, b)) = self.along else {
            return Vec::new();
        };
        let (lo, hi) = if self.across == 0 {
            (bx.y_min(), bx.y_max())
        } else {
            (bx.x_min(), bx.x_max())
        };
        [(lo, hi.min(a)), (lo.max(b), hi)]
            .into_iter()
            .filter(|(x, y)| x < y)
            .filter_map(|(x, y)| {
                if self.across == 0 {
                    Extent2d::from_bounds(bx.x_min(), x, bx.x_max(), y)
                } else {
                    Extent2d::from_bounds(x, bx.y_min(), y, bx.y_max())
                }
            })
            .collect()
    }

    /// The band's far side.
    fn far(self) -> f64 {
        if self.high {
            self.side - self.width
        } else {
            self.side + self.width
        }
    }

    /// `bx` less the band: the part past its far side, and the strip past either end of the
    /// edge's stretch; empty when nothing is left.
    pub(super) fn beyond(self, bx: Extent2d) -> Vec<Extent2d> {
        let (lo, hi) = self.across_of(bx);
        let strip = if self.high {
            self.with_across(bx, lo.max(self.far()), hi)
        } else {
            self.with_across(bx, lo, hi.min(self.far()))
        };
        self.past(bx)
            .into_iter()
            .chain(strip.into_iter().flat_map(|x| self.off_stretch(x)))
            .collect()
    }

    /// The part of `bx` past the band's far side, whatever its stretch along the side: part
    /// of [`Band::beyond`] for every stretch the proof may cut it to.
    fn past(self, bx: Extent2d) -> Option<Extent2d> {
        let (lo, hi) = self.across_of(bx);
        if self.high {
            self.with_across(bx, lo, hi.min(self.far()))
        } else {
            self.with_across(bx, lo.max(self.far()), hi)
        }
    }

    /// The band's part of `bx`; `None` when there is none.
    pub(super) fn within(self, bx: Extent2d) -> Option<Extent2d> {
        let (lo, hi) = self.across_of(bx);
        if self.high {
            self.with_across(bx, lo.max(self.far()), hi)
        } else {
            self.with_across(bx, lo, hi.min(self.far()))
        }
        .and_then(|x| self.on_stretch(x))
    }

    /// The whole band of the box `bx`, from the side to the far side.
    fn whole(self, bx: Extent2d) -> Option<Extent2d> {
        let (a, b) = if self.high {
            (self.far(), self.side)
        } else {
            (self.side, self.far())
        };
        self.with_across(bx, a, b).and_then(|x| self.on_stretch(x))
    }
}

/// A face's band along one shared edge, as the asks cut it: a strip at a side of its box,
/// or a tube of boxes along a pcurve that runs through it (module doc, "Tubes").
#[derive(Clone, Debug)]
pub(super) enum Strip {
    /// Along a side of the box, and how far its dropped end runs reach from the edge's
    /// start and end, in mm (module doc, "Failing ends"; 0 where none dropped).
    Side(Band, [f64; 2]),
    /// Along the pcurve: the tube's boxes, disjoint, how far its dropped end runs reach
    /// from the edge's start and end, in mm (0 where none dropped; module doc, "Tubes"), and
    /// the pcurve's enclosure over each dropped run (row `PF2307`; `None` where none dropped).
    Tube(Vec<Extent2d>, [f64; 2], [Option<Extent2d>; 2]),
}

impl Strip {
    /// How far the band's dropped end runs reach from the edge's start and end, in mm (`tube`
    /// module doc; module doc, "Failing ends").
    pub(super) const fn dropped(&self) -> [f64; 2] {
        match self {
            Self::Side(_, d) | Self::Tube(_, d, _) => *d,
        }
    }

    /// Whether a side band is cut along its side short of the box `bx` at its end nearer the
    /// uv point `at` (module doc, "Short edges"): the box's strip past that end of the
    /// stretch is asked with the rest of the box, up to the edge's end there.
    pub(super) fn cut_short_at(&self, at: Point2, bx: Extent2d) -> bool {
        let Self::Side(band, _) = self else {
            return false;
        };
        let Some((lo, hi)) = band.along else {
            return false;
        };
        let (at, a0, a1) = if band.across == 0 {
            (at.y, bx.y_min(), bx.y_max())
        } else {
            (at.x, bx.x_min(), bx.x_max())
        };
        if (at - lo).abs() <= (at - hi).abs() {
            a0 < lo
        } else {
            hi < a1
        }
    }

    /// A side band's whole strip of `bx` past its stretch, on the end nearer the uv point
    /// `at` along the side (`cross`, `pole_runs`, row `PF2850`); `None` for a tube, or where
    /// the band runs the whole side.
    pub(super) fn run_toward(&self, bx: Extent2d, at: Point2) -> Option<Extent2d> {
        let Self::Side(band, _) = self else {
            return None;
        };
        let (lo, hi) = if band.high {
            (band.far(), band.side)
        } else {
            (band.side, band.far())
        };
        let at = if band.across == 0 { at.y } else { at.x };
        let off = |p: &Extent2d| {
            let (a, b) = if band.across == 0 {
                (p.y_min(), p.y_max())
            } else {
                (p.x_min(), p.x_max())
            };
            (a - at).max(at - b).max(0.0)
        };
        band.off_stretch(band.with_across(bx, lo, hi)?)
            .into_iter()
            .min_by(|p, q| off(p).total_cmp(&off(q)))
    }

    /// The coordinate a side band runs along (0 for `u`); `None` for a tube.
    pub(super) fn along_side(&self) -> Option<usize> {
        match self {
            Self::Side(band, _) => Some(1 - band.across),
            Self::Tube(..) => None,
        }
    }

    /// The parts of a side band's strip of `bx` past its stretch toward the uv point `at`
    /// ([`Strip::run_toward`]) that `sides` proves outside its face (`cross` module doc, "Past a
    /// joint's end", row `PF3438`), as boxes from the strip's far end toward `at`, nested and
    /// narrowing toward the side. The strip is taken across its whole width, then at half that
    /// width beside the side, and so on, [`PAST_HALVINGS`] times; at each width it is halved
    /// along the side, at most [`PAST_HALVINGS`] times, and the pieces proved
    /// [`UvSide::Outside`] are taken from where the wider box stopped toward `at`, until the
    /// first that is not. Narrower boxes reach nearer `at`, where the face's other edges come
    /// in toward the side. Empty for a tube or a band along the whole side. Every point of a
    /// box lies in a piece proved to hold no point of the face, so no common point of the pair
    /// has these parameters on it.
    pub(super) fn outside_past(
        &self,
        bx: Extent2d,
        at: Point2,
        sides: &mut CellSides<'_>,
    ) -> Vec<Extent2d> {
        let Self::Side(band, _) = self else {
            return Vec::new();
        };
        let Some(run) = self.run_toward(bx, at) else {
            return Vec::new();
        };
        // The coordinate along the side: `v` where the band runs across `u`.
        let along_v = band.across == 0;
        let (lo, hi, a) = if along_v {
            (run.y_min(), run.y_max(), at.y)
        } else {
            (run.x_min(), run.x_max(), at.x)
        };
        // The strip's extent across, from the side inward.
        let (c_lo, c_hi) = if along_v {
            (run.x_min(), run.x_max())
        } else {
            (run.y_min(), run.y_max())
        };
        let piece = |s: f64, t: f64, w: f64| {
            let (s, t) = (s.min(t), s.max(t));
            let (c0, c1) = if band.high {
                ((c_hi - w).max(c_lo), c_hi)
            } else {
                (c_lo, (c_lo + w).min(c_hi))
            };
            if along_v {
                Extent2d::from_bounds(c0, s, c1, t)
            } else {
                Extent2d::from_bounds(s, c0, t, c1)
            }
        };
        // From the far end toward `at`.
        let (far, near) = if (a - lo).abs() <= (a - hi).abs() {
            (hi, lo)
        } else {
            (lo, hi)
        };
        // No piece along the side is cut shorter than half the first width's finest: each
        // narrower width goes on from where the wider stopped, and halving what is left there
        // anew would creep up on `at` by ever smaller steps where the face's edge runs straight
        // across the strip (the end of a fillet at its cap), leaving the asks slivers between
        // the boxes far under the resolution, which the intersector cannot resolve.
        let finest = (near - far).abs() / f64::from(1_u32 << (PAST_HALVINGS + 1));
        let mut out = Vec::new();
        let mut reached = far;
        let mut width = c_hi - c_lo;
        for _ in 0..=PAST_HALVINGS {
            let from = reached;
            let mut stack = vec![(reached, near, 0_u32)];
            while let Some((f, n, depth)) = stack.pop() {
                let Some(cell) = piece(f, n, width) else {
                    break;
                };
                match sides.side_of(cell) {
                    Some(UvSide::Outside) => reached = n,
                    Some(UvSide::Near) | None
                        if depth < PAST_HALVINGS && 0.5 * (n - f).abs() >= finest =>
                    {
                        let m = 0.5 * (f + n);
                        // the near half after the far one: the stack takes the far half first
                        stack.push((m, n, depth + 1));
                        stack.push((f, m, depth + 1));
                    }
                    _ => break,
                }
            }
            if reached != from
                && let Some(o) = piece(far, reached, width)
            {
                out.push(o);
            }
            width *= 0.5;
        }
        out
    }

    /// The band, a tube's boxes also moved by one period of `domain` each way to where they meet
    /// `bx`: a face's pcurve past its seam, whose box is one turn. Every point of a copy is a
    /// point of the tube one exact period on ([`turned_inside`]), the same point of the
    /// surface, so what is proved of the tube holds there. A strip farther than one turn out
    /// has no copy, nor has one with more than [`MOST_TURNED`] boxes that reach outside `bx`
    /// (those inside it are not counted): the ordinary check has it. A
    /// copy is cut by the boxes before it, so they stay disjoint. A side band is a side of the
    /// face's own box and stays.
    // perf: a few comparisons a box; a copy only where a box reaches out of `bx`.
    pub(super) fn turned_into(self, domain: UvDomain, bx: Extent2d) -> Self {
        let Self::Tube(mut boxes, dropped, runs) = self else {
            return self;
        };
        let inside = |b: &Extent2d| {
            b.x_min() >= bx.x_min()
                && b.x_max() <= bx.x_max()
                && b.y_min() >= bx.y_min()
                && b.y_max() <= bx.y_max()
        };
        let mut past: Vec<Extent2d> = boxes.iter().copied().filter(|b| !inside(b)).collect();
        if past.len() > MOST_TURNED {
            return Self::Tube(boxes, dropped, runs);
        }
        let own = past.len();
        for (axis, period) in [domain.u.period(), domain.v.period()]
            .into_iter()
            .enumerate()
        {
            let Some(period) = period else { continue };
            let from = past.clone();
            for turn in [Turn::Back, Turn::On] {
                past.extend(
                    from.iter()
                        .filter_map(|b| turned_inside(*b, axis, period, turn)),
                );
                past.extend(joints(&from, axis, period, turn));
            }
        }
        let copies = past.iter().skip(own).filter_map(|c| c.intersect(bx));
        for c in copies.filter(|c| c.x_min() < c.x_max() && c.y_min() < c.y_max()) {
            let left = super::corner::less_all(c, &boxes);
            boxes.extend(left);
        }
        Self::Tube(boxes, dropped, runs)
    }

    /// The band's parts of `bx`, disjoint.
    pub(super) fn within(&self, bx: Extent2d) -> Vec<Extent2d> {
        match self {
            Self::Side(b, _) => b.within(bx).into_iter().collect(),
            Self::Tube(t, _, _) => t
                .iter()
                .filter_map(|x| x.intersect(bx))
                .filter(|x| x.x_min() < x.x_max() && x.y_min() < x.y_max())
                .collect(),
        }
    }
}

/// The boxes `parts` of a band as they are asked, each one no wider along an axis than `least`
/// (`allowed` over the face's largest speed along it) asked with the part it touches there, the
/// one that grows the least (row `PF8080`). Two runs of a tube overlap by the slack of their
/// enclosures, and the sweep that lays the tube's boxes disjoint makes a box of that overlap: a
/// millionth of a millimetre wide on a turned slit's bevels, where the two faces' own joint runs
/// through it and the intersector can't take a step inside. The boxes asked cover the parts, so no
/// common point is missed; they may overlap, and what is asked twice is answered twice.
pub(super) fn with_slivers_joined(mut parts: Vec<Extent2d>, least: [f64; 2]) -> Vec<Extent2d> {
    let sides = |b: &Extent2d| [(b.x_min(), b.x_max()), (b.y_min(), b.y_max())];
    let mut i = 0;
    while let Some(&part) = parts.get(i) {
        let near = sides(&part)
            .into_iter()
            .zip(least)
            .enumerate()
            .filter(|(_, ((lo, hi), w))| hi - lo <= *w)
            .flat_map(|(axis, _)| {
                parts
                    .iter()
                    .enumerate()
                    .filter(move |&(j, b)| {
                        let (mine, other) = (sides(&part), sides(b));
                        let meet = |k: usize| {
                            matches!((mine.get(k), other.get(k)), (Some(m), Some(o))
                                if m.0 <= o.1 && o.0 <= m.1)
                        };
                        let beside = matches!((mine.get(axis), other.get(axis)), (Some(m), Some(o))
                            if m.0 == o.1 || o.0 == m.1);
                        j != i && beside && meet(1 - axis)
                    })
                    .map(|(j, b)| (j, b.union(part)))
            })
            .min_by(|(_, a), (_, b)| {
                (a.x_length() * a.y_length()).total_cmp(&(b.x_length() * b.y_length()))
            });
        match near {
            Some((j, joined)) => {
                if let Some(b) = parts.get_mut(j) {
                    *b = joined;
                }
                parts.remove(i);
                // a part before this one that has just grown is no narrower, so none is missed
            }
            None => i += 1,
        }
    }
    parts
}

impl Strip {
    /// The band's copies a period over that lie in `asked`, the part asked of a face whose uv
    /// box is `window` (module doc, "Windows longer than a period"), less the band itself. Empty
    /// where the window is no longer than a period on either axis, or too long ([`laps`]).
    pub(super) fn laps(
        &self,
        window: Extent2d,
        asked: Extent2d,
        periods: [Option<f64>; 2],
    ) -> Vec<Extent2d> {
        let count = match self {
            Self::Side(..) => 1,
            Self::Tube(t, _, _) => t.len(),
        };
        if turned_axes(count, window, periods) == [None; 2] {
            return Vec::new();
        }
        let own = self.within(window);
        laps(&own, window, asked, periods)
            .into_iter()
            .flat_map(|x| super::corner::less_all(x, &own))
            .collect()
    }
}

/// The most boxes [`laps`] and [`Strip::turned_into`] copy: [`joints`] compares each with each. A tube has a box a piece,
/// [`MAX_PIECES`] of them, and more where they are cut to be disjoint.
const MOST_TURNED: usize = 4 * MAX_PIECES;

/// The periods of the axes along which [`laps`] copies `count` boxes of a face whose uv box is
/// `window`: those on which the window is longer than one period and no longer than two, which one
/// turn each way covers. None for more than [`MOST_TURNED`] boxes.
fn turned_axes(count: usize, window: Extent2d, periods: [Option<f64>; 2]) -> [Option<f64>; 2] {
    if count > MOST_TURNED {
        return [None; 2];
    }
    let [u, v] = periods;
    // The box of a face of one whole turn is longer by its rounding alone.
    let long = |p: &f64, span: f64| span > p * (1.0 + 1e-9) && span <= 2.0 * p;
    [
        u.filter(|p| long(p, window.x_length())),
        v.filter(|p| long(p, window.y_length())),
    ]
}

/// The copies of `boxes`, uv boxes of a face's surface, one period over each way (`periods`, `u`
/// then `v`) along each axis on which the face's box `window` is longer than a period, cut to
/// `asked`. The surface repeats over the period, so a copy's points are its box's, and a copy holds
/// no other ([`turned_inside`]). A copy left out only leaves its place to the ordinary asks: none
/// is made on an axis longer than two periods, nor of too many boxes ([`turned_axes`], settled
/// before anything is copied).
pub(super) fn laps(
    boxes: &[Extent2d],
    window: Extent2d,
    asked: Extent2d,
    periods: [Option<f64>; 2],
) -> Vec<Extent2d> {
    let axes = turned_axes(boxes.len(), window, periods);
    if axes == [None; 2] {
        return Vec::new();
    }
    let mut all = boxes.to_vec();
    for (axis, period) in axes.into_iter().enumerate() {
        let Some(period) = period else { continue };
        let from = all.clone();
        for turn in [Turn::Back, Turn::On] {
            all.extend(
                from.iter()
                    .filter_map(|b| turned_inside(*b, axis, period, turn)),
            );
            all.extend(joints(&from, axis, period, turn));
        }
    }
    all.iter()
        .skip(boxes.len())
        .filter_map(|x| x.intersect(asked))
        .filter(|x| x.x_min() < x.x_max() && x.y_min() < x.y_max())
        .collect()
}

/// Which way [`turned_inside`] moves a box.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Turn {
    /// By the period added.
    On,
    /// By the period taken away.
    Back,
}

/// `b` moved by one `period` along `axis` (0 for `u`), a side whose move rounds taken to the next
/// number inside, so that every point of the answer is a point of `b` moved by exactly the period:
/// what is proved of `b` on a surface of that period holds of it. `None` where nothing is left.
///
/// One period and no multiple of it: `n * period` rounds before it is added, which the sum's
/// remainder does not see.
pub(super) fn turned_inside(b: Extent2d, axis: usize, period: f64, turn: Turn) -> Option<Extent2d> {
    let by = match turn {
        Turn::On => period,
        Turn::Back => -period,
    };
    let low = |x: f64| {
        let (s, e) = eft::two_sum(x, by);
        if e > 0.0 { s.next_up() } else { s }
    };
    let high = |x: f64| {
        let (s, e) = eft::two_sum(x, by);
        if e < 0.0 { s.next_down() } else { s }
    };
    let (x0, y0, x1, y1) = (b.x_min(), b.y_min(), b.x_max(), b.y_max());
    if axis == 0 {
        Extent2d::from_bounds(low(x0), y0, high(x1), y1)
    } else {
        Extent2d::from_bounds(x0, low(y0), x1, high(y1))
    }
}

/// What [`turned_inside`] leaves open between two of `boxes` that share a side across axis `k`:
/// where that side's move rounds, the two copies stop a rounding short of each other, and the
/// strip between them, as long as the boxes run beside each other, is in their two bands. Left
/// out, it is an ask a rounding wide across the edge.
fn joints(boxes: &[Extent2d], k: usize, period: f64, turn: Turn) -> Vec<Extent2d> {
    // (from, to) along `k`, then across it
    let sides = |b: &Extent2d| {
        let (x, y) = ((b.x_min(), b.x_max()), (b.y_min(), b.y_max()));
        if k == 0 { (x, y) } else { (y, x) }
    };
    let mut out = Vec::new();
    for l in boxes {
        for r in boxes {
            let ((_, end), across_l) = sides(l);
            let ((start, _), across_r) = sides(r);
            if end != start {
                continue;
            }
            let [Some(a), Some(b)] = [l, r].map(|x| turned_inside(*x, k, period, turn)) else {
                continue;
            };
            let ((_, from), (to, _)) = (sides(&a).0, sides(&b).0);
            let (c0, c1) = (across_l.0.max(across_r.0), across_l.1.min(across_r.1));
            if from < to && c0 < c1 {
                out.extend(if k == 0 {
                    Extent2d::from_bounds(from, c0, to, c1)
                } else {
                    Extent2d::from_bounds(c0, from, c1, to)
                });
            }
        }
    }
    out
}

/// How one face's band is laid.
#[derive(Clone)]
enum Kind<'a> {
    /// At a side of the box.
    Side {
        surface: &'a Surface,
        pcurve: &'a Curve2,
        band: Band,
        /// The band's uv box.
        uv: Extent2d,
        /// How far the pcurve's images may lie from the side's, in mm: its enclosure's
        /// offset from the side times the speed across.
        off: f64,
        /// [`speeds`] over `uv`, worked out at the first count of pieces that reads it and
        /// kept for the finer ones.
        speeds: OnceCell<Option<[f64; 2]>>,
    },
    /// Along the pcurve.
    Tube(tube::Tube<'a>),
}

impl<'a> Side<'a> {
    fn surface(&self) -> &'a Surface {
        match &self.kind {
            Kind::Side { surface, .. } => surface,
            Kind::Tube(t) => t.surface,
        }
    }

    fn pcurve(&self) -> &'a Curve2 {
        match &self.kind {
            Kind::Side { pcurve, .. } => pcurve,
            Kind::Tube(t) => t.pcurve,
        }
    }
}

/// One face's side of the proof.
#[derive(Clone)]
struct Side<'a> {
    /// The face's accuracy on the edge, in mm (module doc), as its net reads it: with twice
    /// `pad` (module doc, "Procedural nets").
    acc: f64,
    /// How far the face's points lie from its net's at the same parameters, in mm (0 where
    /// the net is its surface or exactly its points).
    pad: f64,
    /// The face's narrow ends (`narrow` module doc), with its box: a piece whose part in the
    /// box lies wholly in an end needs no proof.
    ends: (&'a [Extent2d], Extent2d),
    kind: Kind<'a>,
}

/// A piece of a band.
struct Piece {
    /// Its certified box.
    bx: Extent3d,
    /// The enclosure of the partial across the band; `None` where no pair of pieces reads it
    /// ([`proved`]: two side bands whose floors fail every pair).
    across: Option<Vec3<Ivl>>,
    /// The edge parameters every point of its side is the pcurve's image at, or within
    /// `slack` of one.
    t: (f64, f64),
    /// The laps of `t`'s ends on a ring edge's cover, `-1`, `0` or `1` (`tube` module doc,
    /// "Rings"; `[0, 0]` elsewhere): the end is `t` that many times round the edge.
    laps: [i8; 2],
    /// The piece's own stretch of the edge's cut (`t` reaches a neighbour or more past it):
    /// what drops with it at an end (module doc, "Failing ends").
    own: (f64, f64),
    /// How far its side's points may lie from the pcurve's images over `t`, in mm.
    slack: f64,
    /// Its uv box.
    uv: Extent2d,
}

/// [`speeds`] of a face on its own surface over a box, kept by face and box for the face's
/// other pairs (row PF3162): the corner holes size each by the speeds over the face's whole
/// box, a dense net's thousands of knot-span parts, at every corner of every pair. A face
/// read on another surface (its net, a plane it is proved on) is worked out each time.
#[derive(Default)]
pub(super) struct KeptSpeeds(BTreeMap<(FaceId, [u64; 4]), Option<[f64; 2]>>);

impl KeptSpeeds {
    /// [`speeds`] of `s` (as the general intersector is asked it, [`super::as_asked`]) over
    /// `uv`, the same bits; kept where `s` is `f`'s own surface asked as itself.
    pub(super) fn of(&mut self, f: Face<'_>, s: &Surface, uv: Extent2d) -> Option<[f64; 2]> {
        let asked = super::as_asked(s).0;
        let own = core::ptr::eq(s, f.surface()) && matches!(asked, Cow::Borrowed(_));
        if !own {
            return speeds(&asked, uv);
        }
        let key = (
            f.id(),
            [uv.x_min(), uv.y_min(), uv.x_max(), uv.y_max()].map(f64::to_bits),
        );
        *self.0.entry(key).or_insert_with(|| speeds(s, uv))
    }
}

/// Upper bounds of `|S_u|` and `|S_v|` over `uv`: certified, from [`Surface::along`] on the
/// three axes; `None` where one is not finite.
pub(crate) fn speeds(s: &Surface, uv: Extent2d) -> Option<[f64; 2]> {
    speeds_of(&axis_speeds(s, uv)?)
}

/// The largest magnitudes of `d . S_u` and `d . S_v` over a box, `d` each of [`axes`] in
/// turn: what [`speeds`] and the strips' widths (`super::inner`) read. Worked out once per
/// face box by a pair's search and kept for every pair the face is in (a dense net's box is
/// thousands of knot-span parts).
pub(super) type AxisSpeeds = [[f64; 2]; 3];

/// [`AxisSpeeds`] over `uv`: [`Surface::along_form`]'s parts taken once and read along the
/// three axes, the same bits as [`Surface::along`] on each; `None` where `along` is `None`
/// on any of them.
pub(super) fn axis_speeds(s: &Surface, uv: Extent2d) -> Option<AxisSpeeds> {
    let form = s.along_form(uv)?;
    let mut out = [[0.0; 2]; 3];
    for (o, d) in out.iter_mut().zip(axes()) {
        let a = form.along(d)?;
        *o = [a.du.mag(), a.dv.mag()];
    }
    Some(out)
}

/// [`speeds`] from the magnitudes along the axes.
pub(super) fn speeds_of(m: &AxisSpeeds) -> Option<[f64; 2]> {
    let mut sq = [Ivl::from(0.0); 2];
    for [du, dv] in m {
        sq[0] = sq[0] + Ivl::from(*du) * Ivl::from(*du);
        sq[1] = sq[1] + Ivl::from(*dv) * Ivl::from(*dv);
    }
    let out = sq.map(|q| q.sqrt().hi);
    out.iter().all(|x| x.is_finite()).then_some(out)
}

fn axes() -> [Vec3; 3] {
    [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
}

/// The two faces' bands along each edge they share whose pcurves are sides of the faces'
/// boxes and whose bands are proved (module doc), in the order of `shared`; an edge with no
/// band is left to the pair's asks. `boxes` are the faces' uv boxes.
///
/// `refused` is, where the pair is refused at its first ask whatever its bands (a face
/// procedural with no exact net, the `cross` module doc, "Blend faces"), the first face's box
/// as asked. The first ask is that box less all the first face's bands. Where every band laid
/// on the first face is a side of its box, the part of the box past the bands' far sides is
/// in it whatever stretch the proofs cut them to ([`Band::past`]); where that part is not
/// empty the pair is refused as it would be without bands, so none is proved (row `PF2396`).
/// Decided from the bands as laid, before any piece is cut.
pub(super) fn banded(
    body: &Brep,
    faces: [Face<'_>; 2],
    surfaces: [&Surface; 2],
    boxes: [Extent2d; 2],
    ends: [&[Extent2d]; 2],
    bounds: [&[Bound<'_>]; 2],
    shared: &[EdgeId],
    speeds: [Option<AxisSpeeds>; 2],
    pads: [f64; 2],
    defined: bool,
    allowed: f64,
    refused: Option<Extent2d>,
    kept: &mut KeptBoxes,
    lifts: Lifts,
    budget: &mut Budget,
    stop: &Stop,
) -> Banded {
    let mut out = Banded {
        trims: Trims::of(body, shared),
        ..Banded::default()
    };
    let laid: Vec<(EdgeId, Laid<'_>)> = shared
        .iter()
        .filter_map(|&e| {
            laid_along(
                body,
                faces,
                surfaces,
                boxes,
                ends,
                e,
                speeds,
                pads,
                allowed,
                1.0,
                lifts,
                &out.trims.lifts,
                budget,
            )
            .map(|l| (e, Laid { defined, ..l }))
        })
        .collect();
    if let Some(asked) = refused {
        let past = laid
            .iter()
            .try_fold(vec![asked], |rest, (_, l)| match &l.sides[0].kind {
                Kind::Side { band, .. } => {
                    Some(rest.into_iter().filter_map(|x| band.past(x)).collect())
                }
                Kind::Tube(_) => None,
            });
        if past.is_some_and(|rest: Vec<Extent2d>| !rest.is_empty()) {
            return out;
        }
    }
    // Each edge's image link, kept for its narrowed search (below), whose sides read the same
    // images at the same accuracies (row PF4979).
    let mut links = KeptLinks::default();
    let count = laid.len();
    for (i, (e, l)) in laid.into_iter().enumerate() {
        // The units the finer counts a crease's run past its corner's ball asks for may spend
        // at this edge (module doc, "Runs the corner covers"): an even share of what is left
        // over the edges still to band and the asks after them, so no one edge's search
        // spends what the pair's other edges and asks need.
        let share = budget.remaining() / (count - i + 1) as u64;
        // Every laid edge's trims are measured, banded or not: each side's accuracy bounds its
        // pcurve's image's distance from the edge over its whole span whatever the band's
        // proof reads (module doc, "Measured edges"), and a corner ball at the edge's end
        // reads it (`corner` module doc, "A shared edge decides its own band"; row PF2541).
        out.trims.lay(e, [l.sides[0].acc, l.sides[1].acc]);
        let closed = l.edge.ends()[0] == l.edge.ends()[1];
        let mut finer = Finer::of(share);
        // One side alone measured under its cap (`fitted`, row PF9421): its band is proved on the
        // edge's share, so that the pair's asks have theirs where it does not come out in it.
        // perf: up to that share on a band that was not tried before (row PF9421: a tapered
        // thread's body checked in 17.1 s for 10.5 s, a run or two each).
        let mut alone = (l.units == Units::Share).then(|| Finer::of(share));
        let mut prove = |l: Laid<'_>, reads: &mut _, finer: &mut Finer, budget: &mut Budget| {
            let band = |budget: &mut Budget| {
                band_of(
                    reads, body, faces, surfaces, bounds, l, allowed, kept, &mut links, finer,
                    budget, stop,
                )
            };
            match &mut alone {
                Some(own) => own.prove(budget, band),
                None => band(budget),
            }
        };
        let band = prove(l, &mut out.corner_reads, &mut finer, budget);
        out.short |= finer.short;
        if let Some(b) = band {
            out.bands.push((e, b));
            continue;
        }
        // A closed edge no count proves at the full reach: searched again with both sides
        // narrowed (module doc, "Narrow bands on a closed edge"); the same proof, a stated
        // sizing.
        // perf: row PF2986: a closed edge whose band no count proves is laid and searched
        // over every count again, at a quarter of the reach.
        if closed
            && refused.is_none()
            && let Some(l) = laid_along(
                body,
                faces,
                surfaces,
                boxes,
                ends,
                e,
                speeds,
                pads,
                allowed,
                RING_NARROW,
                lifts,
                &out.trims.lifts,
                budget,
            )
        {
            let mut finer = Finer::of(share);
            let band = prove(
                Laid { defined, ..l },
                &mut out.corner_reads,
                &mut finer,
                budget,
            );
            out.short |= finer.short;
            out.bands.extend(band.map(|b| (e, b)));
        }
        out.short |= alone.is_some_and(|own| own.short);
    }
    out
}

/// The bands [`banded`] proves, and how far each laid edge's trims lie from it.
#[derive(Default)]
pub(super) struct Banded {
    pub(super) corner_reads: super::corner::KeptCorners,
    /// Each banded edge's two strips.
    pub(super) bands: Vec<(EdgeId, [Strip; 2])>,
    /// Each laid edge's two trims' distances from it, the faces' in order, whether its band
    /// is proved or not: each side's accuracy, recorded or measured (module doc, "Measured
    /// edges"), a bound on its pcurve's image's distance from the edge over its whole span (row
    /// PF2541). A measured one is certified. A recorded one is what `gaps::trim_bound_by` gives,
    /// and is as good as that: certified with the lifts searched, an estimate that the gate owes
    /// for with the lifts sampled ([`Lifts::sampled`]).
    pub(super) trims: Trims,
    /// An edge's optional finer proof ran out of its share of the pair's budget ([`Finer`]),
    /// so a larger one may prove more. The share is a part of the pair's grant, so what limited
    /// it is what limited the grant (`super::Grant::limit`).
    pub(super) short: bool,
}

/// What an edge's optional finer proofs and their sizing may still spend (module doc, "Runs
/// the corner covers", "Runs within the ball"), and whether one ran out of it.
struct Finer {
    left: u64,
    short: bool,
}

impl Finer {
    const fn of(left: u64) -> Self {
        Self { left, short: false }
    }

    /// `prove` on what is left of these proofs' share, capped by what is left of the pair's
    /// `budget`, which its work is charged to: the proofs before it spend from the pair, not
    /// from the share, and may leave less than it. `None` as `prove` gives it, or where a
    /// charge failed, which is noted.
    fn prove<T>(
        &mut self,
        budget: &mut Budget,
        prove: impl FnOnce(&mut Budget) -> Option<T>,
    ) -> Option<T> {
        let room = self.left.min(budget.remaining());
        let mut sub = Budget::new(room);
        let got = prove(&mut sub);
        // The room is at most what is left, so this charge fits.
        let spent = sub.used().min(room);
        budget.record(spent);
        self.left -= spent;
        self.short |= sub.used() > room;
        got
    }
}

/// Each laid edge's two trims' distances from it, the faces' in order ([`Banded::trims`]).
#[derive(Default)]
pub(super) struct Trims {
    laid: Vec<(EdgeId, [f64; 2])>,
    /// The lifts searched for the pair, laid edges' and others'.
    lifts: KeptLifts,
}

impl Trims {
    /// None laid, with room for the lifts of the pair's `shared` edges.
    pub(super) fn of(body: &Brep, shared: &[EdgeId]) -> Self {
        Self {
            laid: Vec::new(),
            lifts: KeptLifts::of(body, shared),
        }
    }

    /// Adds the edge `e`, its two trims within `sides` of it, in the pair's order of faces.
    pub(super) fn lay(&mut self, e: EdgeId, sides: [f64; 2]) {
        self.laid.push((e, sides));
    }

    /// The two trims' distances from the edge `e`, where it was laid.
    pub(super) fn laid(&self, e: EdgeId) -> Option<[f64; 2]> {
        self.laid.iter().find(|(x, _)| *x == e).map(|&(_, t)| t)
    }

    /// How far use `u`'s trim lies from its edge, for one that was not laid
    /// ([`trim_bound`](crate::gaps::trim_bound) with the edge's own record), its lift searched
    /// once a pair ([`KeptLifts`]).
    pub(super) fn bound(&self, u: scx_brep::Use<'_>, zone: f64) -> Option<f64> {
        let records = [u.edge().accuracy()];
        trim_bound_by(u, records, zone, Lifts::SEARCHED, &self.lifts)
    }
}

/// The two faces' sides along a shared edge, laid before anything is proved: each a side of
/// its face's box or a tube along its pcurve, with the edge's curve, parameters and parting.
struct Laid<'a> {
    edge: Edge<'a>,
    curve: &'a Curve,
    span: (f64, f64),
    theta: f64,
    /// The bands' reach from the edge (mm).
    reach: f64,
    refused_unbanded: bool,
    /// Both sides were floored side bands, tubed instead (row `PF1541`, module doc,
    /// "Floored sides").
    floored: bool,
    /// A side is read on its procedural face's definition (module doc, "Procedural
    /// definitions"): its image is linked to the other's directly where that is closer
    /// (row `PF2580`, `band_of`).
    defined: bool,
    units: Units,
    sides: [Side<'a>; 2],
}

/// What an edge's band is proved on.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Units {
    /// The pair's budget.
    Pair,
    /// The edge's share of it: one side alone was measured under its cap ([`fitted`], row
    /// `PF9421`).
    Share,
}

/// A face's use of a shared edge, its pcurve and the face's accuracy on the edge.
type OnFace<'a> = (scx_brep::Use<'a>, &'a Curve2, f64);

/// The two faces' sides along the shared edge `e` when it is a crease or a smooth joint, each
/// face's a side of its box or a tube along its pcurve ([`band_of`] proves them); `None`
/// otherwise.
/// `surfaces` are the faces' surfaces as the pair is asked (a blend's exact net, whose points
/// the face's are at the same parameters, so the proof is the face's; PF1579), and `speeds`
/// their [`axis_speeds`] over `boxes`.
#[allow(clippy::too_many_arguments)]
fn laid_along<'a>(
    body: &'a Brep,
    faces: [Face<'a>; 2],
    surfaces: [&'a Surface; 2],
    boxes: [Extent2d; 2],
    ends: [&'a [Extent2d]; 2],
    e: EdgeId,
    speeds: [Option<AxisSpeeds>; 2],
    pads: [f64; 2],
    allowed: f64,
    share: f64,
    lifts: Lifts,
    kept: &KeptLifts,
    budget: &mut Budget,
) -> Option<Laid<'a>> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    // At a smooth joint the faces part at second order; the band there is as wide as at the
    // smoothest crease, a choice of method like `APART` (the proof holds at any width).
    let zone = body.resolution().zone().mm();
    let theta = crate::parting(edge, faces.map(Face::id), zone)?;
    // `share` cuts it on a closed edge's second search (module doc, "Narrow bands on a closed
    // edge"); 1 otherwise.
    let reach =
        share * APART * allowed / fmath::sin(theta.min(core::f64::consts::PI - crate::SMOOTH));
    let (t0, t1) = (interval.min(), interval.max());
    // Whether either face has a narrow end: only then is a slanted side tubed (below).
    let narrowed = ends.iter().any(|e| !e.is_empty());
    // Whether either face is procedural, so that the pair without a band along a slow
    // parting is refused before anything is asked (the `cross` module doc, "Blend faces"):
    // then a slanted side is tubed too (below), and a band proved only by dropping failing
    // end pieces is taken ("Failing ends").
    let refused_unbanded = faces
        .iter()
        .any(|f| matches!(f.surface(), Surface::Procedural(_)));
    // Each face's use of the edge, its pcurve and its accuracy on the edge (on its net, for a
    // procedural face: module doc, "Procedural nets").
    let mut used = Vec::with_capacity(2);
    for ((face, surface), pad) in faces.into_iter().zip(surfaces).zip(pads) {
        let mut found = None;
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            if u.edge().id() == e {
                found = Some(u);
            }
        }
        let found = found?;
        // The edge lies within the pcurve's recorded bound of its image: the face's accuracy
        // on this edge (module doc), not over the whole face, with the edge's own record, the
        // term that does not depend on the use. A term not recorded is the zone, not 0, and
        // then the image's lift is measured (`gaps::trim_bound`, row `PF2744`). The end
        // vertices' records are not terms (row PF5806): a vertex's record bounds how far the
        // entities ending there stand from its point, not how far the image lies from the
        // edge along it, which the use's bound, the edge's record or the measured lift bound
        // end to end (the pin's edge check reads the edge's and the face's tolerances for that
        // gap and a vertex's only for the edge's end gap). The vertex's record is read at the
        // vertex, by its corner ([`super::corners_in`]).
        // Under the sampled arm of the gate's decision site `GateLiftSampled` (row PF4905) a
        // costly use's lift is read at the pin's trim samples (`gaps::trim_bound_by`).
        let acc = trim_bound_by(found, [edge.accuracy(), found.bound()], zone, lifts, kept)?;
        let UseGeom::Pcurve {
            curve: pcurve,
            interval: on,
        } = found.geom()
        else {
            return None;
        };
        if on.min() != t0 || on.max() != t1 {
            return None;
        }
        // Where the accuracy is recorded past the zone, the pcurve's image is measured
        // against the edge too (module doc, "Measured edges").
        // perf: added work on every such banded edge, proved before or not (not counted an
        // edge; rig 1525 b17 whole check 54 s -> 1.1 s, docs/research/88 "ssi20 slice 2").
        // On a procedural face's net (module doc, "Procedural nets") the image is the
        // net's: the recorded accuracy holds of it with one pad, a measured gap with none,
        // and the face's points lie a pad further.
        let acc = padded(acc, pad);
        let acc = if acc > zone {
            image_gap(surface, pcurve, curve, (t0, t1), zone, acc, || {
                budget.charge(1).ok()
            })
            .map_or(acc, |g| g.min(acc))
        } else {
            acc
        };
        used.push((found, pcurve, acc));
    }
    let [mut ua, mut ub] = <[_; 2]>::try_from(used).ok()?;
    // The face's points lie a pad past its net's image (module doc, "Procedural nets").
    let [pad_a, pad_b] = pads;
    ua.2 = padded(ua.2, pad_a);
    ub.2 = padded(ub.2, pad_b);
    // Where the two accuracies leave no band (`least` in [`band_of`]), each image is measured
    // again, under a cap taken from the room the band leaves (module doc, "Measured edges").
    // perf: added work only on a banded edge whose accuracies leave no band, which was asked
    // whole before: each image halved until its bound is under its cap. shell_smooth_vertex's
    // Full test 457e9 -> 706e9 instructions (+54%): 48 fits, 778k pieces, most on the corner
    // patches' NURBS enclosures (docs/research/88 "check-undecided-12 slice 2").
    // perf: PF2931, also where the least bound is a hair under the allowance: scx-check's
    // own tests 1237.7e9 -> 1271.1e9 instructions (+2.7%), scx-offset's 14561e9 -> 14606e9
    // (+0.3%), no verdict moved (docs/research/88 "PF2931 as built").
    let recorded = [ua, ub];
    let mut units = Units::Pair;
    if hair_under(least_of(ua.2, ub.2), allowed)
        && let Some(([ga, gb], one)) = fitted(
            surfaces,
            [ua.1, ub.1],
            curve,
            (t0, t1),
            [ua.2, ub.2],
            pads,
            allowed,
            budget,
        )
    {
        ua.2 = ga;
        ub.2 = gb;
        if one {
            units = Units::Share;
        }
    }
    let lay = |used: [OnFace<'a>; 2], pads: [f64; 2]| -> Option<([Side<'a>; 2], bool)> {
        let mut sides = Vec::with_capacity(2);
        // Each side band's tube, kept where its side is floored (`floored` below).
        let mut floored: Vec<Option<tube::Tube<'a>>> = Vec::with_capacity(2);
        for (((((((found, pcurve, acc), face), surface), bx), ends), face_speeds), pad) in used
            .into_iter()
            .zip(faces)
            .zip(surfaces)
            .zip(boxes)
            .zip(ends)
            .zip(speeds)
            .zip(pads)
        {
            // The edge runs along a side of the box: across it the pcurve's enclosure lies within
            // `off` of the side (its rounding), which the pieces' slack carries.
            let p = pcurve.enclose_over(t0, t1);
            let across = usize::from(p.y.hi - p.y.lo < p.x.hi - p.x.lo);
            let (e, lo, hi) = if across == 0 {
                (p.x, bx.x_min(), bx.x_max())
            } else {
                (p.y, bx.y_min(), bx.y_max())
            };
            let gap = |c: f64| (e.hi - c).abs().max((e.lo - c).abs());
            let (high, c, off) = if gap(lo) <= gap(hi) {
                (false, lo, gap(lo))
            } else {
                (true, hi, gap(hi))
            };
            let [su, sv] = speeds_of(&face_speeds?)?;
            let (speed, along_speed) = if across == 0 { (su, sv) } else { (sv, su) };
            let width = reach / speed * (1.0 - 8.0 * f64::EPSILON);
            // The band is cut to the widest share (G-25 P2): the proof holds at any width. At a
            // smooth joint the faces part only at second order; at a crease a face narrower than
            // the crease's reach (a thin wall beside it, rig 23077) is cut so too (row `PF1541`),
            // its band still reaching hundreds of allowances from the other face.
            let width = width.min(WIDEST * (hi - lo));
            if !(width.is_finite() && width > 0.0 && width <= WIDEST * (hi - lo)) {
                return None;
            }
            // perf: a tube turns a pair refused at once (procedural, unbanded) into one asked as
            // nets in many boxes (1207 r0-5#3: 31 to 108 asks a pair, 5 to 55 with the tube's
            // boxes merged; round and check 39.7e9 -> 69.8e9 -> 64.0e9 instructions; PF1603,
            // PF1617, SD81). A crease's tube (PF1541) is laid where the pair was asked whole
            // before: rig 16806's plane x loft creases 0.09 s -> 0.6 s a pair (whole check
            // 202.5e9 -> 229.1e9), 23077 12.2e9 -> 15.9e9 (docs/research/88 check20 slice 1).
            // A pcurve that is not a side of the box gets a tube along it (module doc, "Tubes"),
            // at a crease as at a smooth joint; on a closed surface its claims are proved on the
            // periodic cover.
            // A side band's every bound holds its slack, the pcurve's distance from the side at
            // the speed across, and the face's accuracy (module doc, "Images measured against
            // each other": a side's bound is at least `e` plus its own accuracy, and `e` holds
            // the slack): where those reach the allowance no count of pieces proves it, so the
            // pcurve, slanted across the box's side, gets a tube (row `PF1811`), where either
            // face has a narrow end the asks would otherwise meet, and where either face is
            // procedural, whose pair unbanded is refused before anything is asked (row `PF2404`).
            // Elsewhere such a pair is asked whole as before: rig 16806's shelled loft walls
            // decide so, where tubes leave asks that run out the offset's budget.
            // perf: a pair refused at once is asked as nets in the tube's boxes (PF2404): whole
            // rig +0.17% instructions, rig 12034's round +41% for 8 pairs decided, round-slot
            // r0-9 +18%, stepped_chamfers' past-its-cylinder test +17% (docs/research/88
            // "check-undecided-6 slice 1").
            let off_mm = (Ivl::from(off) * Ivl::from(speed)).hi;
            let slanted = (Ivl::from(off_mm) + Ivl::from(acc)).lo >= allowed;
            let tubed = tube::Tube {
                face,
                surface,
                pcurve,
                own: found.record(),
                sense: if found.sense() == scx_num::frame::Sense::Forward {
                    1.0
                } else {
                    -1.0
                },
                reach,
                bx,
                narrow: false,
            };
            if off > width || ((narrowed || refused_unbanded) && slanted) {
                sides.push(Side {
                    acc,
                    pad,
                    ends: (ends, bx),
                    kind: Kind::Tube(tubed),
                });
                floored.push(None);
                continue;
            }
            // A side whose slack and accuracy reach the allowance on their own (`slanted`, the
            // pcurve's certified offset from the side at the speed across): where both sides are
            // so, every pair of pieces fails at every count (`proved`'s `floored`), so both get
            // tubes instead (row `PF1541`, below).
            floored.push(slanted.then_some(tube::Tube {
                reach: off,
                ..tubed
            }));
            // Past the edge's ends the band's points are no image's, and the pieces' slack would
            // hold that shortfall at any count (a triangle's side in its box). So where the edge
            // stops short of the side's ends by more than the allowance allows, the band is cut
            // to the edge's stretch along the side (module doc, "Short edges").
            let (a, a0, a1) = if across == 0 {
                (p.y, bx.y_min(), bx.y_max())
            } else {
                (p.x, bx.x_min(), bx.x_max())
            };
            let short = (a.lo - a0).max(a1 - a.hi).max(0.0);
            let along = ((Ivl::from(short) * Ivl::from(along_speed)).hi + acc >= allowed)
                .then_some((a.lo, a.hi));
            let band = Band {
                across,
                high,
                side: c,
                width,
                along,
            };
            sides.push(Side {
                acc,
                pad,
                ends: (ends, bx),
                kind: Kind::Side {
                    surface,
                    pcurve,
                    band,
                    uv: band.whole(bx)?,
                    off: off_mm,
                    speeds: OnceCell::new(),
                },
            });
        }
        let [mut a, mut b] = <[Side<'_>; 2]>::try_from(sides).ok()?;
        // Two side bands both floored (row `PF1541`, 15513's thickened loft walls, the offset
        // nets' pcurves 0.018 mm off their boxes' sides at an allowance of 1e-5): no count of
        // pieces proves them, and the pair asked whole ran out its budget along the joint. Each
        // pcurve gets a tube instead, which proves its pieces with no slack (module doc,
        // "Slanted sides and narrow ends"). Decided from the sides before any piece is cut.
        // perf: two tubes where the pair was asked whole, and at a smooth joint finer counts up
        // to MAX_FINER (rig 15513 942.4e9 -> 995.8e9 instructions, undecided 8 -> 4; 16806
        // 159.2e9 -> 158.2e9; docs/research/88 "check-undecided-14 slice 1").
        // A slanted side beside a provable side band (row `PF2564`, 11429's upright round: its
        // pcurve on the revolved face 0.149 mm off the box's side, the plane's side clean) gets a
        // tube as wide as its measured certified offset from the side, `off`, no chosen factor:
        // the provable side keeps its band. Decided from the sides before any piece is cut.
        // perf: row PF2564: a tube where the pair was asked whole.
        // So too beside a tube (row `PF2850`, the G2 corner fill's offset against the shell's top
        // along edge 25, a G2 joint: the top's pcurve leaves its box's side, 0.5 mm off it by the
        // edge's end, while the fill's pcurve already has a tube): the slanted side band's every
        // piece holds that offset as slack, past the allowance at every count (the pair not
        // floored, `via` is none beside a tube, below), so the band was never proved and the pair
        // was asked whole along the joint, where it was refused.
        // perf: row PF2850: a tube where the pair was asked whole and refused.
        let floored = match <[Option<tube::Tube<'_>>; 2]>::try_from(floored).ok()? {
            [Some(ta), Some(tb)] => {
                // Both floored: each keeps the crease's reach (above).
                a.kind = Kind::Tube(tube::Tube { reach, ..ta });
                b.kind = Kind::Tube(tube::Tube { reach, ..tb });
                true
            }
            [Some(ta), None] => {
                a.kind = Kind::Tube(ta);
                false
            }
            [None, Some(tb)] => {
                b.kind = Kind::Tube(tb);
                false
            }
            [None, None] => false,
        };
        Some(([a, b], floored))
    };
    // A band that one measured side made possible goes into its face by the partial across, which
    // counts no step at a net's cut (`unrolled` module doc): what a strip may step by is held as a
    // net's pad is, in the side's accuracy and in the link. Where that has no bound, or takes what
    // the measured side gave, the sides keep the accuracies they had, as if neither had been
    // measured (row PF9421).
    let mut used = [ua, ub];
    let mut pads = pads;
    let mut held = false;
    if units == Units::Share {
        for ((u, pad), (surface, bx)) in used
            .iter_mut()
            .zip(&mut pads)
            .zip(surfaces.into_iter().zip(boxes))
        {
            // asked first: a pcurve on a cone may have no finite enclosure, so no reach either
            if !may_step(surface) {
                continue;
            }
            let step = strip_reach(u.1, (t0, t1), bx)
                .and_then(|uv| over_cuts(surface, uv, || budget.charge(1).ok()));
            let step = step.unwrap_or(f64::INFINITY);
            held |= step != 0.0;
            u.2 = padded(u.2, step);
            *pad = padded(*pad, step);
        }
        let least = |u: [OnFace<'a>; 2]| least_of(u[0].2, u[1].2);
        let closer = least(used) < least(recorded);
        // with no step held the band is the one that was laid, on the edge's share
        if held && !closer {
            (used, pads, units) = (recorded, [pad_a, pad_b], Units::Pair);
        }
    }
    let (sides, floored) = lay(used, pads)?;
    Some(Laid {
        edge,
        curve,
        span: (t0, t1),
        theta,
        reach,
        refused_unbanded,
        floored,
        defined: false,
        units,
        sides,
    })
}

/// A box that holds every point a band of the face box `bx` along the pcurve may read: the box's
/// whole length along the pcurve's side, and into it no more than [`WIDEST`] of the box from the side,
/// itself no further than that from the pcurve; for a tube [`WIDEST`] to either side of the pcurve.
/// Every way read goes from a point of the face to one of the pcurve, so none leaves the hull of the
/// two boxes.
fn strip_reach(pcurve: &Curve2, (t0, t1): (f64, f64), bx: Extent2d) -> Option<Extent2d> {
    let p = pcurve.enclose_over(t0, t1);
    let on = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
    let wide = Vec2::new(bx.x_length(), bx.y_length()) * WIDEST;
    // as `laid_along` tells the side
    let (into, along) = if p.y.hi - p.y.lo < p.x.hi - p.x.lo {
        (
            Vec2::new(0.0, wide.y),
            Extent2d::from_bounds(bx.x_min(), on.y_min(), bx.x_max(), on.y_max())?,
        )
    } else {
        (
            Vec2::new(wide.x, 0.0),
            Extent2d::from_bounds(on.x_min(), bx.y_min(), on.x_max(), bx.y_max())?,
        )
    };
    let up = 1.0 + 8.0 * f64::EPSILON;
    let side = on.union(along).expanded_vec(into * (2.0 * up))?;
    let (all, held) = (side.union(on.expanded_vec(wide * up)?), bx.union(on));
    Extent2d::from_bounds(
        all.x_min().max(held.x_min()),
        all.y_min().max(held.y_min()),
        all.x_max().min(held.x_max()),
        all.y_max().min(held.y_max()),
    )
}

/// The bands of the sides `laid` along a shared edge, proved (module doc); `None` where no
/// count of pieces proves them.
fn band_of(
    corner_reads: &mut super::corner::KeptCorners,
    body: &Brep,
    faces: [Face<'_>; 2],
    surfaces: [&Surface; 2],
    bounds: [&[Bound<'_>]; 2],
    laid: Laid<'_>,
    allowed: f64,
    kept: &mut KeptBoxes,
    links: &mut KeptLinks,
    finer: &mut Finer,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<[Strip; 2]> {
    let Laid {
        edge,
        curve,
        span: (t0, t1),
        theta,
        reach,
        refused_unbanded,
        floored,
        defined,
        units: _,
        sides: [a, b],
    } = laid;
    let closed = edge.ends()[0] == edge.ends()[1];
    // Through the edge a side's bound is at least `2 acc + acc'` (module doc, "Images measured
    // against each other"): where that reaches the allowance the images are linked instead,
    // and where they cannot be, no count of pieces proves the bands.
    let least = least_of(a.acc, b.acc);
    // Tubes are linked so where both sides were floored (module doc, "Floored sides") and at
    // a crease (`tube_link`, below): at a smooth joint a tube's pair is asked whole as before
    // (`split_invariance` `dprism_none_round`: a round's tubes linked there leave a dropped run
    // the asks do not decide).
    let tubed = [&a, &b].iter().any(|s| matches!(s.kind, Kind::Tube(_)));
    // A crease's tubes are linked so too where the least bound through the edge leaves under
    // [`ROOM_SHARE`] of the allowance ([`hair_under`]; row PF2742): two rounds' mitre nets meet
    // at a ridge, each fitted 3.3e-6 to 4e-6 from the mitre edge at an allowance of 1e-5, and
    // the crease closes to a tangent joint where the mitre reaches the support both rounds
    // touch. Asked whole, the intersector stalled there; their images lie far closer to each
    // other than to the edge, and through them the tubes prove. Not at a smooth joint, whose
    // linked tubes leave dropped runs the asks do not decide (above).
    // perf: the pair is decided past the proved band where it stalled before: a ridge's radius
    // 0.5 rounds check in 14.3G instructions where main stalled undecided in 7.8G (radius 1:
    // 24.3G from 27.1G); the pin validates them in 2.6G and 2.3G.
    let tube_link =
        tubed && theta.abs() < core::f64::consts::PI - crate::SMOOTH && hair_under(least, allowed);
    let via = if least >= allowed {
        // A smooth joint's tubes are linked so too where a face is procedural (row PF3808,
        // module doc, "Linked where nothing else proves"): without a band the pair is refused
        // before anything is asked, and no count proves one through the edge.
        // perf: row PF3808 (SD row asked): an image link and a band search where the pair was
        // refused at once, then the banded pair's asks: F21's whole Full check 151.6e9 ->
        // 516.1e9 instructions (test profile, with PF3809), its three pairs decided; nearly all
        // of it the general intersector's asks beside the new bands.
        if tubed && !floored && !tube_link && !refused_unbanded {
            return None;
        }
        Some(Images::kept(
            &a,
            &b,
            (edge.id(), (t0, t1)),
            closed,
            allowed,
            links,
            budget,
        )?)
    } else if floored || (!tubed && (defined || hair_under(least, allowed))) || tube_link {
        // Floored tubes are linked through the images wherever that is the closer link, also
        // where the refit accuracies ("Measured edges") leave the least bound just under the
        // allowance: a tube's bound holds the link and its own accuracy, which the refit
        // alone can leave past the allowance (15513's middle crease: 3.3e-6 and 3.4e-6
        // against images 3.3e-6 apart). So too side bands read on a definition (module doc,
        // "Procedural definitions"; row PF2580): two walls of one sweep are the one motion of
        // the profile, so their images along the edge they share are both the motion of the
        // profile's vertex there and lie within rounding of each other, while each lies its
        // net's fit from the edge (an upright sweep's walls: 3.3e-6 each, the least bound
        // 9.997e-6 at an allowance of 1e-5). So too any side band whose least bound through
        // the edge leaves under [`ROOM_SHARE`] of the allowance ([`hair_under`]; row PF2850,
        // SD335): the pf87 dome's outward offset halves meet smoothly along two meridians,
        // each side recorded at 3.333e-6, the least bound 9.999e-6 at 1.0e-5, and no count
        // proved the bands, so the halves were asked whole, 6e-8 apart along both meridians
        // (one ask of about 80 s); their images lie 3.3e-6 apart, and through them the bands
        // prove at 16 pieces.
        // perf: an image link measured on every side band whose accuracies take half the
        // allowance or more (`images_apart`, which stops once a piece passes its cap).
        Images::kept(
            &a,
            &b,
            (edge.id(), (t0, t1)),
            closed,
            allowed,
            links,
            budget,
        )
        .filter(|v| v.gap < (Ivl::from(a.acc) + Ivl::from(b.acc)).lo)
    } else {
        None
    };
    let sides = [a, b];
    // How far each face's narrow end at each end of the edge reaches from the edge's end
    // (`narrow` module doc), where it holds one: a tube of the other face dropping a longer
    // end run there leaves the asks to meet the faces along the joint beyond the end, so a
    // finer count is taken where it drops less (row `PF1811`). Sizing only, as a tube's
    // dropped reach is (`tube` module doc): point readings serve.
    let ends_reach = sides.each_ref().map(|s| {
        [t0, t1].map(|t| super::narrow::reach(s.surface(), s.pcurve(), t, curve.point(t), s.ends))
    });
    let strip = |s: &Side<'_>, (t, dropped, _, runs): Tubed, st: Option<(f64, f64)>| match s.kind {
        Kind::Side { band, .. } => Strip::Side(
            Band {
                along: st.or(band.along),
                ..band
            },
            dropped,
        ),
        Kind::Tube(_) => Strip::Tube(t, dropped, runs),
    };
    // At a floored crease, the ball each end's corner sizes (module doc, "Floored sides").
    let smooth = theta.abs() >= core::f64::consts::PI - crate::SMOOTH;
    let balls = if floored && smooth {
        [edge.start().id(), edge.end().id()]
            .map(|v| super::corner::ball_size(body, faces, surfaces, bounds, v, allowed))
    } else {
        [None; 2]
    };
    // The search over counts, at the tubes' width as `sides` lays them.
    let mut search =
        |sides: &[Side<'_>; 2],
         plane: Option<&PlaneOf>,
         via: Option<&Images<'_>>,
         counts: Counts,
         budget: &mut Budget|
         -> Option<[Strip; 2]> {
            let mut first = None;
            // A smooth joint ending where a face's net side collapses to the vertex, read there by
            // its pole factor (row `PF2503`), or any joint ending where both faces' do (row
            // `PF2624`), read only where a failing band comes up.
            let pole_end = OnceCell::new();
            let at_pole = || {
                *pole_end.get_or_init(|| {
                    [edge.start().id(), edge.end().id()].into_iter().any(|v| {
                        let mut at = faces
                            .iter()
                            .zip(surfaces)
                            .map(|(f, s)| super::corner::pole_side_at(*f, s, v));
                        let (x, y) = (at.next() == Some(true), at.next() == Some(true));
                        // Both faces collapsed there with no pole factor (a cusp, row
                        // `PF5556`): the run dropped is left to the cusp proof (`cusp`
                        // module doc).
                        let cusp =
                            || smooth && faces.iter().all(|f| super::corner::collapsed_at(*f, v));
                        // Both charts stand still there (row `PF6737`; module doc, "Resting
                        // corners"): the pieces at the corner may fail at every count, and the
                        // pair asked whole can sweep the joint.
                        let rests = || {
                            faces
                                .iter()
                                .zip(surfaces)
                                .all(|(f, s)| super::corner::rests_at(*f, s, v))
                        };
                        (smooth && (x || y)) || (x && y) || cusp() || rests()
                    })
                })
            };
            // The first band proved only by dropping end pieces whose pairs fail (module doc,
            // "Failing ends"), the finest at a net's collapsed side alone (row `PF2606`): taken
            // where no count proves one without, and only where a face is
            // procedural (`refused_unbanded`, above) or the edge is a smooth joint ending at a net's
            // collapsed side (`at_pole`, row `PF2503`);
            // elsewhere the pair is asked whole as before, which its dropped runs' asks may not
            // decide.
            let mut failing = None;
            let mut taken = None;
            // The last proved count was passed over only for a run past its corner's ball
            // (`beyond`, below): the finer counts go no further than [`MAX_PIECES`] and are
            // charged to the edge's share, and the finest proved is kept once it runs out.
            let mut for_ball = false;
            let (mut n, most) = match counts {
                Counts::First => (FIRST_PIECES, MAX_PIECES),
                Counts::Finer(most) => (2 * MAX_PIECES, most),
            };
            while n <= most || (first.is_some() && !for_ball && n <= MAX_FINER) {
                let mut prove = |budget: &mut Budget| {
                    proved(
                        curve,
                        via,
                        (t0, t1),
                        closed,
                        sides,
                        Cut::even(n),
                        allowed,
                        smooth,
                        plane,
                        kept,
                        budget,
                        stop,
                    )
                };
                let v = if for_ball || matches!(counts, Counts::Finer(_)) {
                    match finer.prove(budget, prove) {
                        Some(v) => v,
                        None => break,
                    }
                } else {
                    prove(budget)?
                };
                // perf: a band proved only by dropping failing end pieces still tries every count
                // for one proved without, and the dropped runs leave corner-ball asks; with the balls
                // at sphere poles now proved (`corner` module doc, "Spheres") the full check of
                // `touching_flat` costs up to 2.4 s more at some radii (row PF2297).
                // perf: SD281, a smooth joint ending at a net's collapsed side (`at_pole`) takes the
                // failing band too, and its dropped runs' asks decide what was refused whole: rig
                // 1207's `together` case costs 2.26x main.
                if let Verdict::Failing(tubes, stretches) = v {
                    if refused_unbanded {
                        failing.get_or_insert((n, tubes, stretches));
                    } else if at_pole() {
                        // perf: SD319, the finest failing count's tube is asked piece by piece:
                        // rig 1207's `together` case 171.2e9 -> 287.5e9 instructions (+68%),
                        // decided where the first count's pole ball was not (row PF2606).
                        failing = Some((n, tubes, stretches));
                    }
                } else if let Verdict::Proved(tubes, stretches) = v {
                    let short = tubes.iter().zip(ends_reach.iter().rev()).any(
                        |((_, dropped, _, _), reach)| {
                            dropped
                                .iter()
                                .zip(reach)
                                .any(|(&d, r)| r.is_some_and(|r| d > r))
                        },
                    );
                    // A floored crease's run past its corner's ball (module doc, "Floored sides").
                    let past = tubes.iter().any(|(_, dropped, _, _)| {
                        dropped
                            .iter()
                            .zip(&balls)
                            .any(|(&d, b)| b.is_some_and(|b| d > b))
                    });
                    // A crease's run past what its corner covers (module doc, "Runs the corner
                    // covers", row `PF5267`): half the widest ball readable at its end.
                    // perf: row PF5267: `corner::widest` read at each end a crease's proved band
                    // drops a run at, and finer counts up to MAX_PIECES, charged to the edge's
                    // share, where a run reaches past half of it.
                    let [(_, ra, _, _), (_, rb, _, _)] = &tubes;
                    let beyond = !smooth
                        && [edge.start().id(), edge.end().id()]
                            .into_iter()
                            .zip(ra.iter().zip(rb).map(|(a, b)| a.max(*b)))
                            .any(|(v, d)| {
                                d > 0.0
                                    && super::corner::widest(
                                        body, faces, surfaces, bounds, v, allowed, d,
                                    )
                                    .is_some_and(|w| d > 0.5 * w.r)
                            });
                    if !short && !past && !beyond {
                        taken = Some((n, tubes, stretches));
                        break;
                    }
                    for_ball = !short && !past;
                    if balls.iter().any(Option::is_some) || beyond {
                        first = Some((n, tubes, stretches));
                    } else {
                        first.get_or_insert((n, tubes, stretches));
                    }
                }
                n *= 2;
            }
            let (n, tubes, stretches) = taken.or(first).or(failing)?;
            // A run past the farthest the corner ball at its end can be read (`corner::widest`) is
            // graded (module doc, "Runs within the ball"): its pieces cut finer toward the end, the
            // finest by the power of two from the run's reach over the ball's ([`levels`]). Only
            // where a tube dropped a run. At a crease the counts above bring a run within half the
            // widest ball first ("Runs the corner covers"). Grade where no count did (row
            // `PF5823`), or where the meeting calls for a smaller ball at a crease end.
            // perf: row PF1983: one more proof of the band, on its first proved count plus the
            // graded pieces (about `2m + 2` per end), and `corner::widest` read at an end a run
            // drops at; row PF5823: so too at a crease whose run no count brought within.
            // Per end of the edge, the longer run's reach and the most pieces a run holds.
            let reach_of = |t: &[Tubed; 2]| {
                let [a, b] = [&t[0].1, &t[1].1];
                [a[0].max(b[0]), a[1].max(b[1])]
            };
            let reach = reach_of(&tubes);
            let [ka, kb] = [&tubes[0].2, &tubes[1].2];
            let grade = |d: f64, k: usize, v: VertexId| {
                if d <= 0.0 || k == 0 {
                    return None;
                }
                let widest = super::corner::widest(body, faces, surfaces, bounds, v, allowed, d)?;
                // Where the ball is cut short by a near edge (row `PF2931`), its hole, one box
                // about the foot, must hold every run leaving the vertex, two of them apart in uv
                // at a seam vertex: the runs are brought within half the ball, where any box
                // holding them lies in it.
                let w = if widest.capped {
                    0.5 * widest.r
                } else {
                    widest.r
                };
                // perf: row PF2295: at an end where a round vanishes the run is graded up to
                // [`VANISH_LEVELS`] finer, and the asks left there are tried on: the elbow halves'
                // round tests take about twice as long (299 -> 583 s over four, up to 3.8x for the
                // seams together, 62 -> 236 s).
                let more = more_levels(widest);
                // A run is graded once it reaches past half the widest ball (row `PF2945`), the
                // bar [`levels`] brings it under: the ball is sized to the certified image of the
                // hull of the foot and the run's pcurve (`corner::reach_toward`), which reaches
                // about twice the run (SolidCraft's sliver rim round: a 0.404 run wanted a 0.82
                // ball where 0.59 is the widest that reads, and the round's pair with its wall
                // was left refused at the joint beside the vertex).
                // perf: row PF2945: one more proof of the band, on the graded cut, at an end
                // whose run lies between half the widest ball and the whole of it.
                if d <= 0.5 * widest.r {
                    if smooth {
                        return Some((k, 0, w));
                    }
                    // At a crease closing to a common tangent plane the meeting can call
                    // for a smaller ball than the widest one the faces admit. Grade toward
                    // that ball as on a floored joint, keeping the crease proof and share.
                    // perf: one ball size per dropped crease end within the widest ball.
                    let w = super::corner::ball_size(body, faces, surfaces, bounds, v, allowed)?;
                    return Some((k, levels(d, w, n, k, 0).filter(|&m| m > 0)?, w));
                }
                Some((k, levels(d, w, n, k, more)?, w))
            };
            let graded = [
                grade(reach[0], ka[0].max(kb[0]), edge.start().id()),
                grade(reach[1], ka[1].max(kb[1]), edge.end().id()),
            ];
            let found = |(tubes, stretches): Bands| {
                let [ta, tb] = tubes;
                let [sa, sb] = stretches;
                [strip(&sides[0], ta, sa), strip(&sides[1], tb, sb)]
            };
            // A graded cut whose full-width tubes fail is proved once more with narrow tubes
            // (`tube` module doc, "Narrow tubes"), a proof search over a stated sizing: the graded
            // pieces near the end grow as they leave it, and a full-width box runs into another
            // edge leaving the vertex at a shallow angle (row `PF5823`: the coil groove's rim-1
            // foot corner, its graded pieces 6 to 15 met the rib's pieces there). Decided from
            // the pieces before anything is asked; the band first proved is taken where neither
            // proves.
            // perf: row PF5823: one more proof of the band on the graded cut, narrowed, only where
            // the full-width graded band is not proved; at a smooth joint's graded cut too (rows
            // PF1983, PF2945), where it fired at no joint in scx-check's own tests, the sliver rim
            // round's or the offset tube flare's (their instructions equal within 0.01% without
            // it).
            let narrowed_sides = || {
                let mut n = sides.clone();
                let mut any = false;
                for s in &mut n {
                    if let Kind::Tube(t) = &mut s.kind
                        && !t.narrow
                    {
                        t.narrow = true;
                        any = true;
                    }
                }
                any.then_some(n)
            };
            let mut graded_proof = |graded: &Graded, budget: &mut Budget| -> Option<Verdict> {
                let cut = Cut::of(n, graded);
                let mut prove = |sides: &[Side<'_>; 2], budget: &mut Budget| {
                    proved(
                        curve,
                        via,
                        (t0, t1),
                        closed,
                        sides,
                        cut,
                        allowed,
                        smooth,
                        plane,
                        kept,
                        budget,
                        stop,
                    )
                };
                match prove(sides, budget)? {
                    Verdict::Not => match narrowed_sides() {
                        Some(n) => prove(&n, budget),
                        None => Some(Verdict::Not),
                    },
                    v => Some(v),
                }
            };
            // A graded cut drops for failing pairs only where the band first proved may (above), and
            // is taken where every run it leaves at a graded end is within its ball.
            let taken = |graded: &Graded, v: Verdict| {
                let finer = match v {
                    Verdict::Proved(t, st) => (t, st),
                    Verdict::Failing(t, st) if refused_unbanded || at_pole() => (t, st),
                    Verdict::Failing(..) | Verdict::Not => return None,
                };
                graded
                    .iter()
                    .zip(reach_of(&finer.0))
                    .all(|(g, d)| g.is_none_or(|(_, m, w)| m == 0 || d <= w))
                    .then_some(finer)
            };
            let mut band = (tubes, stretches);
            if graded.iter().flatten().any(|&(_, m, _)| m > 0) {
                // A crease's graded proof is optional (module doc, "Runs the corner covers"): both
                // widths are charged together to what is left of the edge's share, capped by the
                // pair's remaining budget ([`Finer::prove`]), and the band the counts proved is kept
                // where they run out (t2 1218zzGH: a frustum crease at a limit of 2,301 lost its
                // proved band to the graded proof's exhaustion).
                let v = if smooth {
                    graded_proof(&graded, budget)?
                } else {
                    match finer.prove(budget, |b| graded_proof(&graded, b)) {
                        Some(v) => v,
                        None => return Some(found(band)),
                    }
                };
                match taken(&graded, v) {
                    Some(t) => band = t,
                    None => return Some(found(band)),
                }
            }
            if !smooth {
                return Some(found(band));
            }
            // At a smooth joint the corner's ball must hold the run a cut leaves: along the joint
            // beside it the asks do not resolve (module doc, "Runs within the ball"). The ball
            // the corner will ask for there (`corner::reach_toward`, `corner::local`) lies within
            // the widest, or one that reaches as far as the run is proved with this edge's trims
            // alone: `local` cuts a ball short at a near edge, and one cut short of the run does
            // not hold it. One short of what was asked for but past the run stands: that asks for
            // the hull of the foot, the run and the kept tube's first box, and a finer cut only
            // makes the ball smaller (row `PF2563`'s round foot: a run of 0.104, 1.847 asked,
            // 1.668 proved; a level finer left a pair undecided). An end whose ball cannot be
            // sized is not cut on. Sizing only: the corner proves its own.
            // perf: row PF6275: an image hull a dropped run at a smooth joint; where it reaches
            // past the widest ball, a corner's ball; and where that is not proved, one more proof
            // of the band a level, up to [`most_levels`].
            let ends = [edge.start().id(), edge.end().id()];
            let held = |(tubes, _): &Bands, end: usize, budget: &mut Budget| {
                let run = reach_of(tubes).get(end).copied().unwrap_or(0.0);
                let Some((&v, at)) = ends
                    .get(end)
                    .and_then(|v| Some((v, body.vertex(*v)?.point())))
                else {
                    return true;
                };
                let want = (faces.into_iter().zip(surfaces).zip(tubes))
                    .filter_map(|((f, s), (_, _, _, runs))| {
                        let run = (*runs.get(end)?)?;
                        super::corner::reach_toward(f, s, f.uv_box()?, v, at, &[run])
                    })
                    .fold(0.0, f64::max);
                let widest = super::corner::widest(body, faces, surfaces, bounds, v, allowed, want);
                if widest.is_none_or(|w| want <= w.r) {
                    return true;
                }
                let mut trims = Trims::default();
                trims.lay(edge.id(), [sides[0].acc, sides[1].acc]);
                let ball = super::corner::local(
                    corner_reads,
                    body,
                    faces,
                    surfaces,
                    bounds,
                    v,
                    0.0,
                    allowed,
                    0.0,
                    want,
                    &trims,
                    budget,
                    stop,
                );
                matches!(ball, super::corner::Local::Ball { r, .. } if r >= run)
            };
            let most = |end: usize, k: usize| {
                let widest = ends.get(end).zip(reach.get(end)).and_then(|(&v, &d)| {
                    super::corner::widest(body, faces, surfaces, bounds, v, allowed, d)
                });
                most_levels(n, k, widest.map_or(0, more_levels))
            };
            let cut = |graded: &Graded, budget: &mut Budget| {
                graded_proof(graded, budget).and_then(|v| taken(graded, v))
            };
            let finer = first_held(&band, graded, finer, budget, held, most, cut);
            Some(found(finer.unwrap_or(band)))
        };
    // The edge's plane, read once where no count proves the band without it (module doc,
    // "Planar edges"): the counts are searched again with it, so no band proved before
    // changes.
    // perf: row PF2846: an edge no count proves is read for its plane and, where it lies in
    // one, searched over every count again: theta 85 skins' Full checks, S rho 3 240
    // 8.972e9 -> 9.644e9 instructions (+7.5%, decided), the hairpin 2.984e9 -> 3.790e9
    // (+27.0%, still undecided).
    let plane = OnceCell::new();
    let plane = || {
        plane
            .get_or_init(|| plane_of_edge(curve, via.as_ref(), (t0, t1), allowed))
            .as_ref()
    };
    let mut sides = sides;
    if let Some(found) = search(&sides, None, via.as_ref(), Counts::First, budget) {
        return Some(found);
    }
    if let Some(pl) = plane()
        && let Some(found) = search(&sides, Some(pl), via.as_ref(), Counts::First, budget)
    {
        return Some(found);
    }
    // No count proves the band at the tubes' full width: where a face is procedural, whose
    // pair is then refused unbanded before anything is asked (`refused_unbanded`), the search
    // is made once more with narrow tubes (`tube` module doc, "Narrow tubes"), a proof search
    // over a stated sizing as the counts are. Where the full width proves, it is taken, so no
    // band proved before changes; elsewhere the pair is asked whole as before.
    // perf: row PF2563: a pair refused unbanded whose tube proves at no count is searched
    // over every count again, narrowed: the fillets pin tests' progress run 16.294e12 ->
    // 16.447e12 instructions (+0.94%), the fillets corpus 5.132e12 -> 5.153e12 (+0.41%).
    if !refused_unbanded {
        return None;
    }
    let full = sides.clone();
    let mut narrowed = false;
    for s in &mut sides {
        if let Kind::Tube(t) = &mut s.kind {
            t.narrow = true;
            narrowed = true;
        }
    }
    if narrowed {
        if let Some(found) = search(&sides, None, via.as_ref(), Counts::First, budget) {
            return Some(found);
        }
        if let Some(pl) = plane()
            && let Some(found) = search(&sides, Some(pl), via.as_ref(), Counts::First, budget)
        {
            return Some(found);
        }
    }
    // Still none, on a pair refused unbanded: the images are linked where they were not, and
    // the counts searched once more with the sides as the last search left them (module doc,
    // "Linked where nothing else proves", row PF3809). Every band proved before is proved as
    // it was; such a pair is asked nothing here without a band (a crease may still be decided whole).
    // perf: row PF3809 (SD row asked): one image link and one more search over every count,
    // only on a procedural pair whose band no other search proves, then the banded pair's
    // asks (F21's rib round against the mitre net, decided; F21's whole cost at PF3808's site
    // above). The fillets, booleans and their pin tests' census: 2 bodies decided, none worse.
    if via.is_none()
        && let Some(linked) = Images::kept(
            &sides[0],
            &sides[1],
            (edge.id(), (t0, t1)),
            closed,
            allowed,
            links,
            budget,
        )
        && let Some(found) = search(&sides, None, Some(&linked), Counts::First, budget)
    {
        return Some(found);
    }
    // None at any count up to [`MAX_PIECES`]: an open edge whose pieces are still longer than the
    // bands reach is cut finer, at the tubes' full width, on the edge's share (module doc, "Long
    // edges", row PF8294).
    // perf: row PF8294: one or two more proofs of the band for such an edge.
    if closed {
        return None;
    }
    let most = finest_long(curve, (t0, t1), reach);
    if most == MAX_PIECES {
        return None;
    }
    search(&full, None, via.as_ref(), Counts::Finer(most), budget)
}

/// The finest count a long edge is cut to (module doc, "Long edges"): [`MAX_PIECES`], doubled to
/// [`MAX_FINER`] while its pieces are longer than the bands' `reach` (mm). The length is that of
/// 128 chords, which sizes the cut and proves nothing.
fn finest_long(curve: &Curve, (t0, t1): (f64, f64), reach: f64) -> usize {
    let at = |k: usize| curve.point(even_at((t0, t1), 128, k));
    let long: f64 = (0..128).map(|k| at(k).distance(at(k + 1))).sum();
    let mut n = MAX_PIECES;
    while n < MAX_FINER && long > reach * n as f64 {
        n *= 2;
    }
    n
}

/// The counts of pieces one search of [`band_of`] tries, each twice the last.
#[derive(Clone, Copy)]
enum Counts {
    /// From [`FIRST_PIECES`] to [`MAX_PIECES`], on the pair's budget.
    First,
    /// Past [`MAX_PIECES`] to this many, on the edge's share ([`Finer`]; module doc, "Long
    /// edges").
    Finer(usize),
}

/// How much finer (`2^m`) a graded block ([`Cut`]) of `k` of `n` equal pieces is cut at its
/// end for a dropped run reaching `d` over it to come within `w`: the least `m` with
/// `d / 2^m <= w / 2` (a run of the finest pieces holds up to two of them, as the even cuts
/// drop). `None` where that would cut finer than [`MAX_FINER`] equal pieces (a ball that
/// reads nowhere, `w` zero, is never reached): the band first proved is then taken. `more`
/// levels past that at an end where a face vanishes ([`VANISH_LEVELS`]). Sizing only.
fn levels(d: f64, w: f64, n: usize, k: usize, more: u32) -> Option<u32> {
    let most = most_levels(n, k, more);
    let mut r = d;
    let mut m = 0;
    while r > 0.5 * w {
        if m >= most {
            return None;
        }
        r *= 0.5;
        m += 1;
    }
    Some(m)
}

/// The first graded cut, a level finer at a time from `graded` at each end whose run `held`
/// refuses, whose runs `held` takes at both ends: `cut` gives the band at a cut, `most` the
/// levels an end's block of so many pieces may have. `None` where the `band` at `graded` stands:
/// its own runs are held, an end has no level left, a cut gives no band, or the edge's share
/// `finer` runs out (which it notes), so that the pair's other edges and asks keep theirs.
///
/// The first, not the finest: a smaller ball leaves more of the ground beside a tangent node to
/// the asks (row `PF5402`: 0.152 reads, 0.076 is too little). The run is read off each cut, not
/// foreseen: it holds the kept tube's first box, which does not shrink with the pieces. A search
/// over a stated sizing, before anything is asked. `held` sizes, and proves nothing of the pair.
fn first_held<B>(
    band: &B,
    mut graded: Graded,
    finer: &mut Finer,
    budget: &mut Budget,
    mut held: impl FnMut(&B, usize, &mut Budget) -> bool,
    most: impl Fn(usize, usize) -> u32,
    mut cut: impl FnMut(&Graded, &mut Budget) -> Option<B>,
) -> Option<B> {
    let mut best = None;
    loop {
        let now = best.as_ref().unwrap_or(band);
        let mut open = false;
        for (end, g) in graded.iter_mut().enumerate() {
            let Some((k, m, _)) = g else { continue };
            // An answer read past the share is none.
            let holds = finer.prove(budget, |b| {
                let holds = held(now, end, b);
                b.charge(0).ok().map(|()| holds)
            })?;
            if holds {
                continue;
            }
            if *m >= most(end, *k) {
                return None;
            }
            *m += 1;
            open = true;
        }
        if !open {
            return best;
        }
        best = Some(finer.prove(budget, |b| cut(&graded, b))?);
    }
}

/// The most [`levels`] a block of `k` of `n` equal pieces is cut finer: its finest piece no
/// shorter than one of [`MAX_FINER`] equal pieces, or `more` levels past that.
fn most_levels(n: usize, k: usize, more: u32) -> u32 {
    (k * MAX_FINER / n.max(1)).max(1).ilog2() + more
}

/// The [`levels`] past [`MAX_FINER`] an end's run may be cut to come within the ball `widest`.
const fn more_levels(widest: super::corner::Widest) -> u32 {
    if widest.capped {
        CAPPED_LEVELS
    } else if widest.vanishing {
        VANISH_LEVELS
    } else {
        0
    }
}

/// A certified bound, in mm, on how far the image `S(p(t))` of the pcurve `p` on `surface`
/// lies from the edge's point `C(t)` over `[t0, t1]` (module doc, "Measured edges"); `None`
/// when the budget runs out, an enclosure fails, or the bound is not under `cap`.
///
/// Over a piece `[a, b]` with rounded middle `m`,
/// `|g(t)| <= |g(m)| + max(m-a,b-m) sup |g'|` for
/// `g = S o p - C` (the mean value theorem), `g' = S_u u' + S_v v' - C'` enclosed over the
/// piece. A piece is halved until its derivative term is within the larger of the zone and
/// `|g(m)|`: the bound is then within the zone, or twice the measured gap, of the gap. An
/// adaptive subdivision by that stated error bound, not a retry.
pub(super) fn image_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    span: (f64, f64),
    zone: f64,
    cap: f64,
    mut tick: impl FnMut() -> Option<()>,
) -> Option<f64> {
    gap_by(
        surface,
        pcurve,
        curve,
        span,
        cap,
        |_| tick(),
        |at_m, term| term <= zone.max(at_m),
    )
}

/// Try the common polynomial enclosure before the walk where it has a separate share.
/// With a tight grant use it only if the ordinary walk cannot finish.
/// Otherwise use [`image_gap`] with each piece halved until its bound is under `cap` (module doc,
/// "Measured edges"): `None` where the budget runs out, an enclosure fails, or a piece's
/// middle is measured at `cap` or past it.
fn image_gap_under(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    span: (f64, f64),
    cap: f64,
    budget: &mut Budget,
) -> Option<f64> {
    // Keep an ordinary band count for the measurement, also when a
    // single span needs bisections. The count is a reserve, not an
    // upper bound on the adaptive walk. Charge failed trials as well.
    let candidate = matches!(pcurve, Curve2::Nurbs(_))
        && matches!(surface, Surface::Nurbs(_))
        && matches!(curve, Curve::Circle(_) | Curve::Ellipse(_));
    let common = |share: &mut Budget| {
        crate::gaps::compose::conic::upper(surface, pcurve, curve, span, cap, share)
    };
    let left = budget.remaining();
    let spare = left.saturating_sub(MAX_PIECES as u64);
    let grant = spare.min(left / FIRST_PIECES as u64).min(MAX_PIECES as u64);
    if candidate
        && grant > 0
        && let Some(bound) = Finer::of(grant).prove(budget, common)
    {
        return Some(bound);
    }

    // With no spare, the ordinary walk goes first. Every pending
    // interval needs at least one more tick, even a rounded-empty
    // one. Only once the walk cannot finish can we spend its balance
    // on a single proof of the whole span.
    let mut late = candidate && grant == 0;
    let mut bound = None;
    let up = 1.0 + 16.0 * f64::EPSILON;
    let measured = gap_by(
        surface,
        pcurve,
        curve,
        span,
        cap,
        |pending| {
            if late && budget.remaining() < pending as u64 && budget.remaining() > 0 {
                late = false;
                bound = common(budget);
                if bound.is_some() || budget.used() > budget.limit() {
                    return None;
                }
            }
            budget.charge(1).ok()
        },
        |at_m, term| (at_m + term) * up < cap,
    );
    measured.or(bound)
}

/// `x` grown by a bound `pad`, a procedural net's (module doc, "Procedural nets") or a cut's
/// ([`Unrolled::step`]), rounded up;
/// `x` itself with no pad.
fn padded(x: f64, pad: f64) -> f64 {
    if pad == 0.0 {
        x
    } else {
        (Ivl::from(x) + Ivl::from(pad)).hi
    }
}

/// Whether a procedural pair's nets' pads are predicted to leave no band on their own
/// (module doc, "Procedural definitions", "Sharp creases"): each side's accuracy on its net
/// holds twice its pad, and [`least_at`] the two at the pair's sharpest crease `theta` as
/// read (the least [`crate::parting`] of its shared edges at their middles) reaches the
/// allowance, whatever the faces' recorded accuracies. A prediction of when the individual
/// through-edge estimate consumes the allowance, not a bound: it chooses which surface the
/// band proof reads, and the proof settles every cut.
pub(super) fn pads_leave_no_band([pad_a, pad_b]: [f64; 2], allowed: f64, theta: f64) -> bool {
    let twice = |p: f64| (Ivl::from(2.0) * Ivl::from(p)).lo;
    (pad_a > 0.0 || pad_b > 0.0) && least_at(twice(pad_a), twice(pad_b), theta) >= allowed
}

/// [`least_of`] at a crease whose faces leave the edge `theta` apart (module doc, "Sharp
/// creases"): the link's share `acc + acc'` over `sin theta` below a right angle, rounded
/// down; [`least_of`] itself from a right angle up. The individual through-edge estimate,
/// not a least bound: the tie between the depths or a measured link can prove under it.
fn least_at(a: f64, b: f64, theta: f64) -> f64 {
    let sin = fmath::sin(theta.clamp(0.0, core::f64::consts::FRAC_PI_2));
    if sin >= 1.0 {
        return least_of(a, b);
    }
    let up = 1.0 + 16.0 * f64::EPSILON;
    (Ivl::from(a.min(b)) + (Ivl::from(a) + Ivl::from(b)) / Ivl::from(sin * up)).lo
}

/// The least bound a band through an edge holds, `2 acc + acc'` for the sides' accuracies
/// `acc <= acc'` (module doc, "Images measured against each other"), rounded down.
fn least_of(a: f64, b: f64) -> f64 {
    (Ivl::from(a) + Ivl::from(b) + Ivl::from(a.min(b))).lo
}

/// The two images measured again where their accuracies `acc` leave no band (module doc,
/// "Measured edges"), each under a cap from the room the band leaves; `None` where there is no
/// room, or neither is proved under its cap.
///
/// The images' gaps sampled at the first pieces' ends, `g`, size the caps (sizing only: a
/// gap missed by the samples leaves a cap unproved, and the side keeps its accuracy). The
/// band's least bound grows by at most three times a rise of both sides (one term each and
/// the smaller once more), so each cap is its sample plus a third of what the samples leave
/// of the allowance, and two bounds under their caps leave the least bound under it. A side
/// not proved under its cap keeps its accuracy (row PF9421), and is measured no further: the
/// other's bound is still its own, and leaves it the room beside the images' link ([`Images`]).
/// With the bounds, whether one side alone was proved under its cap.
#[allow(clippy::too_many_arguments)]
fn fitted(
    surfaces: [&Surface; 2],
    pcurves: [&Curve2; 2],
    curve: &Curve,
    (t0, t1): (f64, f64),
    acc: [f64; 2],
    pads: [f64; 2],
    allowed: f64,
    budget: &mut Budget,
) -> Option<([f64; 2], bool)> {
    let sampled = |surface: &Surface, pcurve: &Curve2| {
        (0..=FIRST_PIECES).fold(0.0f64, |g, k| {
            let t = t0 + (t1 - t0) * (k as f64 / FIRST_PIECES as f64);
            g.max((surface.point(pcurve.point(t)) - curve.point(t)).length())
        })
    };
    let [sa, sb] = surfaces;
    let [pa, pb] = pcurves;
    let [pad_a, pad_b] = pads;
    let (ga, gb) = (
        padded(sampled(sa, pa), pad_a),
        padded(sampled(sb, pb), pad_b),
    );
    let room = (Ivl::from(allowed) - (Ivl::from(ga) + Ivl::from(gb) + Ivl::from(ga.min(gb))))
        / Ivl::from(3.0);
    if room.lo <= 0.0 || room.lo.is_nan() {
        return None;
    }
    // On a procedural face's net (module doc, "Procedural nets") the caps, the samples and
    // the bounds are the face's, its points a pad past the net's image: the net's image is
    // measured under its cap less the pad, and its bound is the pad more.
    let mut under = |surface, pcurve, g: f64, acc: f64, pad: f64| {
        let cap = (Ivl::from(g) + room).lo.min(acc);
        // A side already within its cap keeps its bound: nothing to measure.
        if acc <= cap {
            return Some(acc);
        }
        let cap = if pad == 0.0 {
            cap
        } else {
            (Ivl::from(cap) - Ivl::from(pad)).lo
        };
        if cap <= 0.0 {
            return None;
        }
        image_gap_under(surface, pcurve, curve, (t0, t1), cap, budget).map(|g| padded(g, pad))
    };
    let [aa, ab] = acc;
    match [under(sa, pa, ga, aa, pad_a), under(sb, pb, gb, ab, pad_b)] {
        [None, None] => None,
        [Some(a), Some(b)] => (least_of(a, b) < allowed).then_some(([a, b], false)),
        [a, b] => Some(([a.unwrap_or(aa), b.unwrap_or(ab)], true)),
    }
}

// Enclose the evaluation itself: translated lines can lose most of
// their significant bits before the final subtraction.
fn image_at(s: &Surface, p: &Curve2, m: f64) -> Option<Vec3<Ivl>> {
    let q = p.point_over(Ivl::from(m));
    let uv = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi)?;
    let form = s.along_form(uv)?;
    let [x, y, z] = axes();
    Some(Vec3::new(
        form.along(x)?.range,
        form.along(y)?.range,
        form.along(z)?.range,
    ))
}

fn upper_norm(v: Vec3<Ivl>) -> Option<f64> {
    if !v.x.is_finite() || !v.y.is_finite() || !v.z.is_finite() {
        return None;
    }
    let upper = v.norm().hi;
    upper.is_finite().then_some(upper)
}

// At a terminal piece the rounded midpoint can be one of the ends.
fn variation(a: f64, m: f64, b: f64, slope: Vec3<Ivl>) -> Option<f64> {
    let reach = (Ivl::from(m) - Ivl::from(a))
        .hi
        .max((Ivl::from(b) - Ivl::from(m)).hi);
    let upper = (Ivl::from(reach) * Ivl::from(upper_norm(slope)?)).hi;
    upper.is_finite().then_some(upper)
}

/// The pieces' bound behind [`image_gap`] and [`image_gap_under`]: a piece is halved until
/// `settled` holds for its measured gap and derivative term. The image is followed on the surface
/// [`unrolled`] at the cuts it may meet, and the gap holds the step there.
fn gap_by(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (t0, t1): (f64, f64),
    cap: f64,
    mut tick: impl FnMut(usize) -> Option<()>,
    settled: impl Fn(f64, f64) -> bool,
) -> Option<f64> {
    if !t0.is_finite() || !t1.is_finite() || t1 <= t0 || !cap.is_finite() {
        return None;
    }
    let on = unrolled(surface, pcurve, (t0, t1), || tick(0))?;
    let surface = &*on.surface;
    let up = 1.0 + 16.0 * f64::EPSILON;
    let mut worst = 0.0f64;
    let mut todo: Vec<(f64, f64)> = (0..FIRST_PIECES)
        .map(|k| {
            let at = |k: usize| {
                if k >= FIRST_PIECES {
                    t1
                } else {
                    t0 + (t1 - t0) * (k as f64 / FIRST_PIECES as f64)
                }
            };
            (at(k), at(k + 1))
        })
        .collect();
    while let Some((a, b)) = todo.pop() {
        tick(todo.len() + 1)?;
        if !a.is_finite() || !b.is_finite() || b < a {
            return None;
        }
        // Adjacent initial cuts can round to the same parameter.
        if a == b {
            continue;
        }
        let m = a.midpoint(b);
        let at_m =
            upper_norm(image_at(surface, pcurve, m)? - curve.point_over(Ivl::from(m)).to_vec())?;
        let at_m = padded(at_m, on.step);
        let di = image_tangent(surface, pcurve, a, b)?;
        let dc = curve.enclose_jet_over(a, b).d[0];
        let term = variation(a, m, b, di - dc)?;
        if settled(at_m, term) || m <= a || m >= b {
            worst = worst.max((at_m + term) * up);
            if worst >= cap {
                return None;
            }
        } else if at_m * up >= cap {
            return None;
        } else {
            todo.push((a, m));
            todo.push((m, b));
        }
    }
    Some(worst)
}

/// The enclosure over `[a, b]` of the tangent `S_u u' + S_v v'` of the image `S(p(t))` of
/// the pcurve `p` on `surface`; `None` where an enclosure fails.
fn image_tangent(surface: &Surface, pcurve: &Curve2, a: f64, b: f64) -> Option<Vec3<Ivl>> {
    let jet = pcurve.enclose_jet_over(a, b);
    let uv = Extent2d::from_bounds(
        jet.point.x.lo,
        jet.point.y.lo,
        jet.point.x.hi,
        jet.point.y.hi,
    )?;
    tangent_over(surface, uv, jet.d[0].x, jet.d[0].y)
}

/// The enclosure of `S_u du + S_v dv` over `uv`, the partials read along the three axes
/// from one [`Surface::along_form`] (the bits of [`Surface::along`] on each; row `PF3710`:
/// the form's evaluations once a piece, not once an axis).
fn tangent_over(surface: &Surface, uv: Extent2d, du: Ivl, dv: Ivl) -> Option<Vec3<Ivl>> {
    let form = surface.along_form(uv)?;
    let mut d = [Ivl::from(0.0); 3];
    for (dk, axis) in d.iter_mut().zip(axes()) {
        let al = form.along(axis)?;
        *dk = al.du * du + al.dv * dv;
    }
    Some(Vec3::new(d[0], d[1], d[2]))
}

/// The image's tangent over `[a, b]` split at the surface's formula breaks (module doc,
/// "Images measured against each other", row `PF3424`): a tangent `tau` and a length `x`, in
/// mm, such that `S(p(t)) - S(p(t'))` lies within `x` of `(t - t') tau` for every
/// `a <= t' <= t <= b`, and whether it was split: [`image_tangent`] with no length where the
/// pcurve does not run monotonely across a break on either axis. `None` where an enclosure
/// fails.
///
/// The argument. Where the pcurve's speed along an axis keeps its sign over `[a, b]`, its
/// coordinate there runs monotonely between its ends' values, so the parameters whose
/// coordinate lies in the slab between two breaks form one interval, no longer than the
/// slab's width over the least speed. Over each slab the image's tangent lies in that slab's
/// own enclosure `H_j`. The integral of the tangent over `[t', t]` is then the sum over the
/// slabs of their parts' lengths times a point of each `H_j`. `tau` is the hull of the slabs
/// kept, and an end slab is left out (the narrower of two, both ends of three or more): its
/// part adds at most its length bound times how far `H_j` reaches out of `tau`. So a
/// pcurve that starts a hair before a joint (2 ulps before a sweep's line leg meets its arc,
/// whose `u` speed differs by two thirds) no longer takes the leg's speed over its whole
/// first piece.
fn image_tangent_split(
    surface: &Surface,
    pcurve: &Curve2,
    a: f64,
    b: f64,
) -> Option<(Vec3<Ivl>, f64, bool)> {
    let jet = pcurve.enclose_jet_over(a, b);
    let (ea, eb) = (pcurve.enclose_over(a, a), pcurve.enclose_over(b, b));
    let up = 1.0 + 16.0 * f64::EPSILON;
    for axis in [ParamAxis::U, ParamAxis::V] {
        let u = axis == ParamAxis::U;
        let (speed, ends, across) = if u {
            (jet.d[0].x, ea.x.hull(eb.x), jet.point.y)
        } else {
            (jet.d[0].y, ea.y.hull(eb.y), jet.point.x)
        };
        let least = speed.mig();
        if least.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
            || !ends.lo.is_finite()
            || !ends.hi.is_finite()
        {
            continue;
        }
        // A formula's breaks, and a procedural definition's kinks (a path sweep's joints),
        // where its partials step.
        let mut breaks = surface.piece_breaks(axis, ends.lo, ends.hi)?;
        if let Surface::Procedural(p) = surface {
            breaks.extend(p.kinks_inside(axis, ends.lo, ends.hi));
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
        }
        if breaks.is_empty() {
            continue;
        }
        let mut at = Vec::with_capacity(breaks.len() + 2);
        at.push(ends.lo);
        at.extend(breaks);
        at.push(ends.hi);
        let mut slabs = Vec::with_capacity(at.len() - 1);
        for w in at.windows(2) {
            let [lo, hi] = [*w.first()?, *w.get(1)?];
            let uv = if u {
                Extent2d::from_bounds(lo, across.lo, hi, across.hi)?
            } else {
                Extent2d::from_bounds(across.lo, lo, across.hi, hi)?
            };
            let h = tangent_over(surface, uv, jet.d[0].x, jet.d[0].y)?;
            let len = ((Ivl::from(hi) - Ivl::from(lo)) / Ivl::from(least)).hi * up;
            slabs.push((h, len.min(b - a)));
        }
        let n = slabs.len();
        // Of two slabs the narrower (the first on a tie), else both end slabs.
        let narrower = match slabs[..] {
            [(_, l0), (_, l1)] => usize::from(l1 < l0),
            _ => 0,
        };
        let left_out = |j: usize| {
            if n == 2 {
                j == narrower
            } else {
                j == 0 || j + 1 == n
            }
        };
        let mut kept = slabs
            .iter()
            .enumerate()
            .filter(|&(j, _)| !left_out(j))
            .map(|(_, s)| s.0);
        let first = kept.next()?;
        let tau = kept.fold(first, Vec3::hull);
        let out = |x: Ivl, t: Ivl| (x.hi - t.hi).max(t.lo - x.lo).max(0.0);
        let mut extra = 0.0f64;
        for (j, (h, len)) in slabs.iter().enumerate() {
            if left_out(j) {
                let e = Vec3::new(out(h.x, tau.x), out(h.y, tau.y), out(h.z, tau.z)).map(Ivl::from);
                extra = (extra + (Ivl::from(*len) * e.norm()).hi) * up;
            }
        }
        if !extra.is_finite() {
            return None;
        }
        return Some((tau, extra, true));
    }
    Some((image_tangent(surface, pcurve, a, b)?, 0.0, false))
}

/// The share of the room a piece leaves, `cap` less its middle's gap, that [`images_apart`]
/// halves its derivative term down to: a choice of method like [`APART`] (the bound is
/// certified at any share; a smaller one is tighter and costs more pieces).
const ROOM_SHARE: f64 = 0.5;

/// Whether the least bound through the edge, `least` ([`least_of`]), leaves under
/// [`ROOM_SHARE`] of the allowance for the rest of a side's bound, so that the images are
/// measured against each other for the closer link (`band_of`, row PF2850). A choice of
/// method, as the share is: both links are certified, and the closer one is taken.
fn hair_under(least: f64, allowed: f64) -> bool {
    least >= (1.0 - ROOM_SHARE) * allowed
}

/// A certified bound, in mm, on how far apart the images `S_a(p_a(t))` and `S_b(p_b(t))` of
/// the edge's two pcurves lie over `[t0, t1]` (module doc, "Images measured against each
/// other"); `None` when the budget runs out, an enclosure fails, or the bound is not under
/// `cap`.
///
/// Over a piece `[a, b]` with rounded middle `m`,
/// `|g(t)| <= |g(m)| + max(m-a,b-m) sup |g'|` for
/// `g = S_a o p_a - S_b o p_b` (the mean value theorem), `g'` enclosed over the piece as the
/// two image tangents' difference. A piece is halved until its derivative term is within
/// [`ROOM_SHARE`] of the room under `cap` its middle leaves, or until it cannot be halved.
///
/// Each image is followed on its surface [`unrolled`] at the cuts it may meet, and the bound holds
/// both steps there: it is of the faces' own images and of the unrolled ones.
// perf: the two images enclosed apart do not cancel, so the derivative term shrinks with the
// square of the piece: about 40 k pieces a rim on rig 4567's shelled vase, whose whole check
// goes 102.0e9 -> 242.5e9 instructions (result) and 10.0e9 -> 77.2e9 (input; PF1541, check18).
fn images_apart(
    [on_a, on_b]: &[Unrolled<'_>; 2],
    [pa, pb]: [&Curve2; 2],
    (t0, t1): (f64, f64),
    cap: f64,
    budget: &mut Budget,
) -> Option<f64> {
    if !t0.is_finite() || !t1.is_finite() || t1 <= t0 || !cap.is_finite() {
        return None;
    }
    let (sa, sb) = (&*on_a.surface, &*on_b.surface);
    let step = padded(on_a.step, on_b.step);
    let up = 1.0 + 16.0 * f64::EPSILON;
    let mut worst = 0.0f64;
    let mut todo: Vec<(f64, f64)> = (0..FIRST_PIECES)
        .map(|k| {
            let at = |k: usize| {
                if k >= FIRST_PIECES {
                    t1
                } else {
                    t0 + (t1 - t0) * (k as f64 / FIRST_PIECES as f64)
                }
            };
            (at(k), at(k + 1))
        })
        .collect();
    while let Some((a, b)) = todo.pop() {
        budget.charge(1).ok()?;
        if !a.is_finite() || !b.is_finite() || b < a {
            return None;
        }
        if a == b {
            continue;
        }
        let m = a.midpoint(b);
        let at_m = upper_norm(image_at(sa, pa, m)? - image_at(sb, pb, m)?)?;
        let at_m = padded(at_m, step);
        if at_m >= cap {
            return None;
        }
        let (da, db) = (image_tangent(sa, pa, a, b)?, image_tangent(sb, pb, a, b)?);
        let term = variation(a, m, b, da - db)?;
        if term <= ROOM_SHARE * (cap - at_m) || m <= a || m >= b {
            worst = worst.max((at_m + term) * up);
            if worst >= cap {
                return None;
            }
        } else {
            todo.push((a, m));
            todo.push((m, b));
        }
    }
    Some(worst)
}

/// The link between the two faces' images along the edge (module doc, "Images measured
/// against each other"): side `b`'s image, which the proof's `tau` follows, and how far
/// side `a`'s lies from it.
struct Images<'a> {
    /// Side `b`'s surface, [`unrolled`] at the cuts its image may meet, so that the tangent the
    /// proof follows carries it over them.
    surface: Cow<'a, Surface>,
    pcurve: &'a Curve2,
    /// The certified bound on the two images' distance, in mm.
    gap: f64,
    /// On a closed edge, how far side `b`'s image at the edge's end lies from its start.
    seam: f64,
}

impl<'a> Images<'a> {
    /// The link for sides `a` and `b`, side bands or tubes (row `PF1541`: a tube's pieces are
    /// its pcurve's images moved across, as a side band's are, so the link through the
    /// images holds for either; taken for tubes at floored sides and at a crease, `band_of`);
    /// `None` where the images are not proved closer than the
    /// allowance less the smaller accuracy (no side's bound can be within the allowance then).
    fn of(
        a: &Side<'a>,
        b: &Side<'a>,
        (t0, t1): (f64, f64),
        closed: bool,
        allowed: f64,
        budget: &mut Budget,
    ) -> Option<Self> {
        let (sa, pa, sb, pb) = (a.surface(), a.pcurve(), b.surface(), b.pcurve());
        // The images are the nets' (module doc, "Procedural nets"): the faces' lie within
        // both pads further apart.
        let pads = Ivl::from(a.pad) + Ivl::from(b.pad);
        let cap = (Ivl::from(allowed) - Ivl::from(a.acc.min(b.acc)) - pads).lo;
        let mut on = |s, p| unrolled(s, p, (t0, t1), || budget.charge(1).ok());
        let on = [on(sa, pa)?, on(sb, pb)?];
        let gap = images_apart(&on, [pa, pb], (t0, t1), cap, budget)?;
        let [_, Unrolled { surface: sb, .. }] = on;
        let gap = if pads.hi == 0.0 {
            gap
        } else {
            (Ivl::from(gap) + pads).hi
        };
        let seam = if closed {
            let (x, y) = (sb.point(pb.point(t1)), sb.point(pb.point(t0)));
            let far = [x.x, x.y, x.z, y.x, y.y, y.z]
                .iter()
                .fold(1.0f64, |f, c| f.max(c.abs()));
            (x - y).length() + 64.0 * f64::EPSILON * far
        } else {
            0.0
        };
        Some(Self {
            surface: sb,
            pcurve: pb,
            gap,
            seam,
        })
    }

    /// [`Images::of`], kept in `links` by the edge and both sides' accuracies and pads: an
    /// edge's narrowed search (module doc, "Narrow bands on a closed edge") lays its sides
    /// along the same pcurves on the same surfaces over the same span, so where their
    /// accuracies and pads are the same so is the link, worked out once (row PF4979: a ring
    /// of three's cylinder and sphere linked twice over 42564 pieces each, about 0.3 s each).
    fn kept(
        a: &Side<'a>,
        b: &Side<'a>,
        (edge, span): (EdgeId, (f64, f64)),
        closed: bool,
        allowed: f64,
        links: &mut KeptLinks,
        budget: &mut Budget,
    ) -> Option<Self> {
        let key = (edge, [a.acc, b.acc, a.pad, b.pad].map(f64::to_bits));
        let link = links.entry(key).or_insert_with(|| {
            Self::of(a, b, span, closed, allowed, budget).map(|i| {
                let over_a_cut = match i.surface {
                    Cow::Owned(s) => Some(s),
                    Cow::Borrowed(_) => None,
                };
                (i.gap, i.seam, over_a_cut)
            })
        });
        link.as_ref().map(|(gap, seam, over_a_cut)| Self {
            surface: over_a_cut
                .clone()
                .map_or(Cow::Borrowed(b.surface()), Cow::Owned),
            pcurve: b.pcurve(),
            gap: *gap,
            seam: *seam,
        })
    }
}

/// Each edge's image link ([`Images::kept`]) by the edge and its sides' accuracies and pads
/// (their bits): the link's gap, its seam and side `b`'s surface where its image may meet a cut
/// ([`unrolled`]); `None` where it was not proved.
type KeptLinks = BTreeMap<(EdgeId, [u64; 4]), Option<(f64, f64, Option<Surface>)>>;

/// A side's tube boxes for the asks, and at each end of the edge how far its dropped run
/// reaches, in mm, and how many pieces of the cut it holds (empty, 0 and 0 for a side band).
type Tubed = (Vec<Extent2d>, [f64; 2], [usize; 2], [Option<Extent2d>; 2]);

/// A graded cut's ends: the pieces a run holds, the levels they are cut finer and the ball the
/// run is brought within; `None` at an end with no run to grade.
type Graded = [Option<(usize, u32, f64)>; 2];

/// Both sides' bands at one cut, and the stretch each covers.
type Bands = ([Tubed; 2], [Option<(f64, f64)>; 2]);

/// The bands' verdict at one cut.
enum Verdict {
    /// Proved, with each side's tube boxes and dropped end runs ([`Tubed`]) and the stretch
    /// each side band is cut to where the pieces' reach falls short of its box's ends (`None`
    /// where it is not cut there: [`proved`], row `PF1629`).
    Proved([Tubed; 2], [Option<(f64, f64)>; 2]),
    /// Proved as [`Verdict::Proved`] once the pieces at an end whose pairs fail have dropped
    /// (module doc, "Failing ends").
    Failing([Tubed; 2], [Option<(f64, f64)>; 2]),
    /// Not proved at this count.
    Not,
}

/// Whether the bands on the edge's `cut` are proved (module doc): with each
/// side's tube boxes (empty for a side band) when they are; `None` when the budget runs out
/// or an enclosure fails.
#[allow(clippy::too_many_arguments)]
fn proved(
    curve: &Curve,
    via: Option<&Images<'_>>,
    (t0, t1): (f64, f64),
    closed: bool,
    sides: &[Side<'_>; 2],
    cuts: Cut,
    allowed: f64,
    smooth: bool,
    plane: Option<&PlaneOf>,
    kept: &mut KeptBoxes,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Verdict> {
    let points = cuts.points((t0, t1));
    let n = points.len() - 1;
    let cut = |k: usize| points.get(k).copied().unwrap_or(t1);
    let mut pieces: [Vec<Piece>; 2] = [Vec::with_capacity(n), Vec::with_capacity(n)];
    let mut far = 0.0f64;
    // Each tube's pieces' boxes with the pcurve's enclosures, merged for the asks once the
    // kept pieces are known (empty for a side band).
    let mut laid: [Vec<(Extent2d, Extent2d)>; 2] = [Vec::new(), Vec::new()];
    let mut stretches: [Option<(f64, f64)>; 2] = [None, None];
    // Two side bands whose every piece's bound is past the allowance before the link is
    // read: a side's bound is `k |alpha| + acc + slack`, `k |alpha| >= 0` and the slack is
    // at least the pcurve's offset from the side (`off`, module doc, "Slanted sides"), so
    // where `acc + off` exceeds the allowance on both sides every pair of pieces whose boxes
    // meet fails, whatever the partials across. Then the partials are not enclosed, and a
    // failing pair goes straight to the drop at the ends (as one with no bound does).
    // Decided from the sides before any piece is cut.
    let floored = sides.iter().all(|s| match &s.kind {
        Kind::Side { off, .. } => (Ivl::from(s.acc) + Ivl::from(*off)).lo > allowed,
        Kind::Tube(_) => false,
    });
    for (((s, out), tube_boxes), stretch) in sides
        .iter()
        .zip(pieces.iter_mut())
        .zip(laid.iter_mut())
        .zip(stretches.iter_mut())
    {
        let (surface, pcurve, band, uv, off, band_speeds) = match &s.kind {
            Kind::Side {
                surface,
                pcurve,
                band,
                uv,
                off,
                speeds: band_speeds,
            } => (*surface, *pcurve, *band, *uv, *off, band_speeds),
            Kind::Tube(t) => {
                match t.pieces((t0, t1), cuts, &mut far, kept, budget).ok()? {
                    Some((p, b)) => {
                        *out = p;
                        *tube_boxes = b;
                    }
                    None => return Some(Verdict::Not),
                }
                continue;
            }
        };
        // A band whose side stalls (module doc, "Stalled sides", row `PF3223`): its pieces
        // read the second partial across in place of the first.
        let axis = if band.across == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        // Only out to a far side with no C0 knot across between (`Surface::stall_reaches`):
        // past one the second-order form does not hold, and the pair is asked whole.
        let stalled = surface.stalls().into_iter().any(|st| {
            st.across == axis
                && st.at == band.side
                && st.above != band.high
                && surface.stall_reaches(st, band.far())
        });
        let along_of = |t0: f64, t1: f64| {
            let p = pcurve.enclose_over(t0, t1);
            if band.across == 0 { p.y } else { p.x }
        };
        // The speed along the side over the whole band: the segment from a point of a piece's
        // side to the nearest one it is known to reach stays in the band.
        let [su, sv] = (*band_speeds.get_or_init(|| speeds(surface, uv)))?;
        let speed = if band.across == 0 { sv } else { su };
        let (a0, a1) = if band.across == 0 {
            (uv.y_min(), uv.y_max())
        } else {
            (uv.x_min(), uv.x_max())
        };
        // Each piece's reach along the side, then the outermost ones taken to the box's ends.
        let mut reach: Vec<(f64, f64)> = (0..n)
            .map(|k| {
                let r = along_of(cut(k), cut(k + 1));
                (r.lo, r.hi)
            })
            .collect();
        let low = reach.iter().map(|r| r.0).fold(f64::INFINITY, f64::min);
        let high = reach.iter().map(|r| r.1).fold(f64::NEG_INFINITY, f64::max);
        // Where the pieces' reach falls short of an end of the box by more than the
        // allowance allows, the band is cut there to the reach and the box's strip past it
        // is asked with the rest, as for a short edge (module doc, "Short edges"): the
        // whole pcurve's enclosure can be far wider than its reach (a quarter turn's chart
        // of a rational arc, whose control box meets the axis), so `band_of` cannot tell
        // (row `PF1629`). Taken out to the box's end, the piece's slack would hold that
        // shortfall at any count. Decided from the enclosures before anything is asked.
        let falls_short =
            |gap: f64| (Ivl::from(gap.max(0.0)) * Ivl::from(speed)).hi + s.acc >= allowed;
        // A short edge's band is already cut, to the enclosure of the whole pcurve: at an end
        // where the box runs on past it, a strip is asked anyway, so where the pieces stop inside
        // it the band ends with them, however little that is. At an end the box itself closes the
        // bar is the one above, so no strip of a rounding's width is asked where none was.
        let (_, bx) = &s.ends;
        let (b0, b1) = if band.across == 0 {
            (bx.y_min(), bx.y_max())
        } else {
            (bx.x_min(), bx.x_max())
        };
        let cut_lo = if b0 < a0 {
            low > a0
        } else {
            falls_short(low - a0)
        };
        let cut_hi = if a1 < b1 {
            high < a1
        } else {
            falls_short(a1 - high)
        };
        // At a cut end the band stops at the farthest image of a cut point, not at the
        // pieces' enclosures, which overshoot the pcurve's own end by about a piece's length
        // in interval rounding (row `PF2420`: rig r36 #9's smooth joints, the overshoot past
        // the start vertex's image 1.9 pieces' worth at every count, so the end piece's slack
        // kept it past the allowance at every count). Every point of the band between the
        // farthest images is reached by the pcurve, which is continuous, so the pieces'
        // reaches, each taken with its own ends' images and then cut to that stretch, still
        // cover it; the strip past it is asked with the rest, as above. Decided from the
        // enclosures before anything is asked.
        let (low, high) = if cut_lo || cut_hi {
            let images: Vec<Ivl> = (0..=n).map(|k| along_of(cut(k), cut(k))).collect();
            for (k, r) in reach.iter_mut().enumerate() {
                for i in [k, k + 1] {
                    if let Some(x) = images.get(i) {
                        if cut_lo {
                            r.0 = r.0.min(x.lo);
                        }
                        if cut_hi {
                            r.1 = r.1.max(x.hi);
                        }
                    }
                }
            }
            let (lo, hi) = images
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                    (a.min(x.lo), b.max(x.hi))
                });
            for r in &mut reach {
                if cut_lo {
                    r.0 = r.0.max(lo);
                }
                if cut_hi {
                    r.1 = r.1.min(hi);
                }
            }
            let (low, high) = (
                if cut_lo { lo } else { low },
                if cut_hi { hi } else { high },
            );
            *stretch = Some((
                if cut_lo { low } else { low.min(a0) },
                if cut_hi { high } else { high.max(a1) },
            ));
            (low, high)
        } else {
            (low, high)
        };
        for r in &mut reach {
            if r.0 == low && !cut_lo {
                r.0 = r.0.min(a0);
            }
            if r.1 == high && !cut_hi {
                r.1 = r.1.max(a1);
            }
        }
        for (k, &(lo, hi)) in reach.iter().enumerate() {
            budget.charge(1).ok()?;
            stop.check().ok()?;
            // The parameters known to be reached: between the pcurve's images at the ends
            // of the piece and its two neighbours.
            let (tl, th) = (cut(k.saturating_sub(1)), cut(k + 2));
            let (el, eh) = (along_of(tl, tl), along_of(th, th));
            let (below, above) = if el.mid() <= eh.mid() {
                (el, eh)
            } else {
                (eh, el)
            };
            let over = if below.hi <= above.lo {
                (below.hi - lo).max(hi - above.lo).max(0.0)
            } else {
                hi - lo
            };
            let (c0, c1) = if band.high {
                (band.far(), band.side)
            } else {
                (band.side, band.far())
            };
            let uv = if band.across == 0 {
                Extent2d::from_bounds(c0, lo, c1, hi)?
            } else {
                Extent2d::from_bounds(lo, c0, hi, c1)?
            };
            let bx = surface.box_over(uv)?;
            // The partial into the band, from its side toward its far side, without a rational
            // net's travel along the side (`Surface::partial_across`, row `PF10743`). Not
            // where no pair reads it (`floored`).
            let across = if floored {
                None
            } else if stalled {
                // perf: one second-partial enclosure a piece, only on a stalled side.
                let j = surface.swept_jet_over(uv)?;
                Some(if band.across == 0 { j.suu } else { j.svv })
            } else {
                let d = surface.partial_across(axis, uv)?;
                Some(if band.high { -d } else { d })
            };
            let slack = (Ivl::from(over) * Ivl::from(speed) + Ivl::from(off)).hi;
            for c in [bx.min(), bx.max()] {
                far = far.max(c.x.abs()).max(c.y.abs()).max(c.z.abs());
            }
            out.push(Piece {
                bx,
                across,
                t: (tl, th),
                laps: [0, 0],
                own: (cut(k), cut(k + 1)),
                slack,
                uv,
            });
        }
    }
    // The rounding of the images and the edge, far past what their evaluation leaves.
    let rounding = 64.0 * f64::EPSILON * (1.0 + far);
    // A closed edge's ends, apart by their rounding.
    let gap = if closed {
        (curve.enclose_over(t1, t1) - curve.enclose_over(t0, t0))
            .norm()
            .hi
    } else {
        0.0
    };
    let up = 1.0 + 16.0 * f64::EPSILON;
    // The pieces that may drop where a pair of them fails (module doc, "Failing ends"): those
    // within a tube's end run of either end, as far as the drops reach so far.
    let mut ends = Ends::new(
        cuts.run_ends((t0, t1), cuts.n().div_ceil(tube::END_RUN)),
        (t0, t1),
    );
    // The edge's plane, where it has one (module doc, "Planar edges"): read only where a pair
    // of pieces is not settled otherwise.
    let [pa, pb] = &pieces;
    for p in pa {
        for q in pb {
            if ends.gone(p.own) || ends.gone(q.own) {
                continue;
            }
            // A common point in a piece wholly in its face's narrow end lies within the
            // allowance of that face's boundary (`narrow` module doc): nothing to prove.
            if p.bx.are_disjoint(&q.bx, 0.0)
                || super::narrow::within(p.uv, sides[0].ends)
                || super::narrow::within(q.uv, sides[1].ends)
            {
                continue;
            }
            budget.charge(1).ok()?;
            // The edge between the two pieces' parameters: on a closed edge across its start
            // where that way is shorter (a ring's pieces either side of where it starts),
            // `C(t) - C(t')` is then the spread times the hull of `C'` over the two arcs,
            // plus the ends' gap. A pair whose stretch runs round the edge more than once
            // fails ([`stretch`]).
            let Some((reach, dt)) = stretch(p, q, (t0, t1), closed) else {
                if ends.drop(p.own, q.own) {
                    continue;
                }
                return Some(Verdict::Not);
            };
            // The tangent the link follows: the edge's, or side `b`'s image's where the
            // images are linked directly (module doc, "Images measured against each other").
            let tangent = |a: f64, b: f64| match via {
                Some(v) => image_tangent(&v.surface, v.pcurve, a, b),
                None => Some(curve.enclose_jet_over(a, b).d[0]),
            };
            let (tau, seam) = match reach {
                Stretch::Within(a, b) => (tangent(a, b)?, 0.0),
                Stretch::Across(a, b) => (
                    tangent(a, t1)?.hull(tangent(t0, b)?),
                    via.map_or(gap, |v| v.seam),
                ),
            };
            let link = via.map_or_else(
                || Ivl::from(sides[0].acc) + Ivl::from(sides[1].acc),
                |v| Ivl::from(v.gap),
            );
            let e = (link
                + Ivl::from(p.slack)
                + Ivl::from(q.slack)
                + Ivl::from(rounding)
                + Ivl::from(seam))
            .hi;
            // Both bounds past the allowance whatever the partials (`floored`).
            let (Some(alpha), Some(beta)) = (p.across, q.across) else {
                if ends.drop(p.own, q.own) {
                    continue;
                }
                return Some(Verdict::Not);
            };
            let (na, nb) = (alpha.norm().hi, beta.norm().hi);
            let grow = |x: Ivl| x.hi * up;
            // Cramer's rule where `[tau alpha beta]` is proved independent (module doc), and
            // the bands' sides, where the faces meet flat (module doc, "Flat ends"): each
            // bound where it holds, the smaller of the two where both do.
            // The bands' sides and the edge's plane also tie the two depths together (module
            // doc, "Both sides at once"): every such tie read for the pair is kept.
            let bound = |tau: Vec3<Ivl>, e: f64| {
                let ta = tau.norm().hi;
                let det = tau.dot(alpha.cross(beta)).mig();
                let cramer =
                    (det.partial_cmp(&0.0) == Some(core::cmp::Ordering::Greater)).then(|| {
                        (
                            grow(Ivl::from(ta) * Ivl::from(e) * Ivl::from(nb) / Ivl::from(det)),
                            grow(Ivl::from(ta) * Ivl::from(e) * Ivl::from(na) / Ivl::from(det)),
                        )
                    });
                let tied = sided(tau, alpha, beta, e, dt).unwrap_or_default();
                let sided = reach_of(&tied).map(|(a, b)| (a * up, b * up));
                let k = match (cramer, sided) {
                    (Some(c), Some(d)) => Some((c.0.min(d.0), c.1.min(d.1))),
                    (Some(k), None) | (None, Some(k)) => Some(k),
                    (None, None) => None,
                };
                (k, tied)
            };
            let depth = |(ka, kb): (f64, f64)| {
                (
                    grow(
                        Ivl::from(ka) * Ivl::from(na)
                            + Ivl::from(sides[0].acc)
                            + Ivl::from(p.slack),
                    ),
                    grow(
                        Ivl::from(kb) * Ivl::from(nb)
                            + Ivl::from(sides[1].acc)
                            + Ivl::from(q.slack),
                    ),
                )
            };
            // How far into band `a` and band `b` at once a point of both must lie to be deeper
            // than the allowance from both faces' boundaries (module doc, "Both sides at
            // once"); `None` where a side's bound reaches no further than its accuracy.
            let need = |acc: f64, slack: f64, n: f64| {
                let room = Ivl::from(allowed / up) - Ivl::from(acc) - Ivl::from(slack);
                if room.lo <= 0.0 {
                    Some(0.0)
                } else if n > 0.0 {
                    Some((room / Ivl::from(n)).lo)
                } else {
                    None
                }
            };
            let needs = need(sides[0].acc, p.slack, na).zip(need(sides[1].acc, q.slack, nb));
            let unsettled = |ks: Option<(f64, f64)>, ties: &[Tie]| {
                ks.is_none_or(|k| {
                    let (da, db) = depth(k);
                    da.min(db) > allowed
                }) && needs.is_none_or(|n| !ties.iter().any(|t| t.parts((n.0 / up, n.1 / up))))
            };
            let (mut ks, mut ties) = bound(tau, e);
            // The image's tangent split at the surface's breaks where neither settles the
            // pair (module doc, "Images measured against each other", row `PF3424`): the
            // slab left out adds its reach out of the kept tangent to `e`.
            // perf: a pcurve point and jet, a tangent per slab and one more bound, only for
            // a linked pair not settled by the whole tangent whose stretch crosses a break.
            if let Some(v) = via
                && unsettled(ks, &ties)
            {
                let split = match reach {
                    Stretch::Within(a, b) => image_tangent_split(&v.surface, v.pcurve, a, b),
                    Stretch::Across(a, b) => image_tangent_split(&v.surface, v.pcurve, a, t1)
                        .zip(image_tangent_split(&v.surface, v.pcurve, t0, b))
                        .map(|((x, ex, sx), (y, ey, sy))| (x.hull(y), (ex + ey) * up, sx || sy)),
                };
                if let Some((tau, extra, _)) = split.filter(|s| s.2) {
                    let (k, tied) = bound(tau, (e + extra) * up);
                    if let Some(k) = k {
                        ks = Some(ks.map_or(k, |c| (c.0.min(k.0), c.1.min(k.1))));
                    }
                    ties.extend(tied);
                }
            }
            // The edge's plane where neither settles the pair, on the second search (module
            // doc, "Planar edges").
            if unsettled(ks, &ties)
                && let Some(tie) = plane.and_then(|pl| planar(pl, alpha, beta, e))
            {
                let k = tie.reach();
                let k = (k.0 * up, k.1 * up);
                ks = Some(ks.map_or(k, |c| (c.0.min(k.0), c.1.min(k.1))));
                ties.push(tie);
            }
            if ks.is_none() {
                if ends.drop(p.own, q.own) {
                    continue;
                }
                return Some(Verdict::Not);
            }
            let settled = !unsettled(ks, &ties);
            // Pieces whose own stretches do not meet, tried apart by their halved boxes
            // where neither bound settles them (module doc, "Pieces apart").
            // perf: row PF2564: up to APART_READS box readings for each such pair, every count.
            let parted = p.own.1 < q.own.0 || q.own.1 < p.own.0;
            if !settled
                && parted
                && apart(sides[0].surface(), p.uv, sides[1].surface(), q.uv, &mut {
                    APART_READS
                })
            {
                continue;
            }
            if !settled && !ends.drop(p.own, q.own) {
                return Some(Verdict::Not);
            }
        }
    }
    // Each side's kept pieces: the tube's boxes merged for the asks, a side band cut to the
    // kept pieces' stretch along its side where an end dropped; and how far the dropped end
    // runs reach and how many of the cut's pieces each holds.
    let mut tubes: [Tubed; 2] = [
        (Vec::new(), [0.0; 2], [0; 2], [None; 2]),
        (Vec::new(), [0.0; 2], [0; 2], [None; 2]),
    ];
    for ((((s, kept), laid), tubed), stretch) in sides
        .iter()
        .zip(&pieces)
        .zip(&laid)
        .zip(tubes.iter_mut())
        .zip(stretches.iter_mut())
    {
        let keep = |p: &Piece| !ends.gone(p.own);
        let (Some(first), Some(last)) = (
            kept.iter().find(|p| keep(p)),
            kept.iter().rev().find(|p| keep(p)),
        ) else {
            return Some(Verdict::Not);
        };
        let (from, to) = (first.own.0, last.own.1);
        // The image's distance from the end's image where the first kept piece begins: it
        // sizes the corner ball there, which proves what it proves at any radius, so a point
        // reading serves (`tube` module doc).
        let image = |t: f64| s.surface().point(s.pcurve().point(t));
        let reach = |end: f64, kept: f64| {
            if kept == end {
                0.0
            } else {
                (image(kept) - image(end)).length()
            }
        };
        let count = [
            points.iter().take_while(|&&t| t < from).count(),
            points.iter().rev().take_while(|&&t| t > to).count(),
        ];
        let boxes = match s.kind {
            Kind::Tube(_) => {
                let at: Vec<(Extent2d, Extent2d)> = kept
                    .iter()
                    .zip(laid)
                    .filter(|(p, _)| keep(p))
                    .map(|(_, l)| *l)
                    .collect();
                tube::merged(&at)
            }
            Kind::Side { band, .. } => {
                if ends.dropped() {
                    let along = |b: Extent2d| {
                        if band.across == 0 {
                            (b.y_min(), b.y_max())
                        } else {
                            (b.x_min(), b.x_max())
                        }
                    };
                    let (lo, hi) = kept
                        .iter()
                        .filter(|p| keep(p))
                        .map(|p| along(p.uv))
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), (c, d)| {
                            (a.min(c), b.max(d))
                        });
                    *stretch = Some(match *stretch {
                        Some((a, b)) => (lo.max(a), hi.min(b)),
                        None => (lo, hi),
                    });
                }
                Vec::new()
            }
        };
        // The dropped runs' pcurve enclosed (row `PF2307`): the hole about the end's vertex
        // grows to hold it (`corner::hole`).
        let run = |a: f64, b: f64| {
            (a < b)
                .then(|| s.pcurve().enclose_over(a, b))
                .and_then(|p| Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi))
        };
        // At a smooth joint the run is taken with the kept tube's first box at its end (row
        // `PF2493`): the faces stay within the allowance of each other across the tube's
        // width there, so the strip beside the run up to the kept tube holds the joint's
        // touch, which the asks do not resolve. With it the corner ball is sized to reach it
        // and its hole takes it out (`corner::reach_toward`, `corner::run_hole`), decided from
        // the geometry before anything is asked. A crease's run keeps its pcurve alone: there
        // the faces part at first order and the strip's asks are apart.
        let wide = smooth && matches!(s.kind, Kind::Tube(_));
        let ends_laid = || {
            kept.iter()
                .zip(laid)
                .filter(|(p, _)| keep(p))
                .map(|(_, l)| l.0)
        };
        let with_end = |r: Option<Extent2d>, end: Option<Extent2d>| run_with_end(r, end, wide);
        *tubed = (
            boxes,
            [reach(t0, from), reach(t1, to)],
            count,
            [
                with_end(run(t0, from), ends_laid().next()),
                with_end(run(to, t1), ends_laid().next_back()),
            ],
        );
    }
    Some(if ends.dropped() {
        Verdict::Failing(tubes, stretches)
    } else {
        Verdict::Proved(tubes, stretches)
    })
}

/// A pair of pieces' stretch of a closed edge ([`stretch`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Stretch {
    /// From `a` to `b` within the edge's span.
    Within(f64, f64),
    /// From `a` to the edge's end, then from its start to `b`, across the ends' joint.
    Across(f64, f64),
}

/// The shortest stretch of the edge over `[t0, t1]` holding both pieces' parameters, with its
/// length: on a closed edge read on its cover, `q` moved by a lap `-1`, `0` or `1` (`0` kept
/// on a tie), each end at its lap (`Piece::laps`). A stretch round the edge more than once
/// is not taken; `None` where none is left (on an open edge, a lap other than `0`). For
/// pieces within one lap this is the direct stretch, or on a closed edge the way across the
/// joint where that is shorter, bit for bit as those two are written.
// perf: up to three candidate stretches a pair on a closed edge where the round rule read
// two, a few comparisons each (row PF2838).
fn stretch(p: &Piece, q: &Piece, (t0, t1): (f64, f64), closed: bool) -> Option<(Stretch, f64)> {
    if !closed && (p.laps != [0, 0] || q.laps != [0, 0]) {
        return None;
    }
    // A point of the cover: its lap, then its parameter.
    let before = |x: (i8, f64), y: (i8, f64)| x.0 < y.0 || (x.0 == y.0 && x.1 <= y.1);
    let mut best: Option<(Stretch, f64)> = None;
    for m in [0_i8, -1, 1] {
        if m != 0 && !closed {
            continue;
        }
        let (pa, pb) = ((p.laps[0], p.t.0), (p.laps[1], p.t.1));
        let (qa, qb) = ((q.laps[0] + m, q.t.0), (q.laps[1] + m, q.t.1));
        let a = if before(pa, qa) { pa } else { qa };
        let b = if before(pb, qb) { qb } else { pb };
        // An end at a lap's end is the next lap's start: read on the lap the other end shares.
        let a = if a.1 == t1 && a.0 < b.0 {
            (a.0 + 1, t0)
        } else {
            a
        };
        let b = if b.1 == t0 && b.0 > a.0 {
            (b.0 - 1, t1)
        } else {
            b
        };
        let found = match i16::from(b.0) - i16::from(a.0) {
            0 => (Stretch::Within(a.1, b.1), b.1 - a.1),
            1 => (Stretch::Across(a.1, b.1), (t1 - a.1) + (b.1 - t0)),
            _ => continue,
        };
        if best.is_none_or(|(_, d)| found.1 < d) {
            best = Some(found);
        }
    }
    best
}

/// The most box readings [`apart`] takes for one pair of pieces (module doc, "Pieces apart"):
/// a choice of method like [`MAX_PIECES`], not a tolerance; a pair not proved apart within
/// them fails as before. The pairs pt-d9128fea decides so take 4 to 16.
const APART_READS: usize = 64;

/// Whether two band pieces' surface images over `a` and `b` are proved apart: their boxes
/// cut in halves, the larger box's uv box along the half that shrinks it most, until every
/// pair of boxes is disjoint; `false` past `left` box readings.
fn apart(sa: &Surface, a: Extent2d, sb: &Surface, b: Extent2d, left: &mut usize) -> bool {
    let (Some(ba), Some(bb)) = (sa.box_over(a), sb.box_over(b)) else {
        return false;
    };
    let mut stack = vec![(a, ba, b, bb)];
    while let Some((a, ba, b, bb)) = stack.pop() {
        if ba.are_disjoint(&bb, 0.0) {
            continue;
        }
        if *left < 4 {
            return false;
        }
        *left -= 4;
        let first = ba.max_length() >= bb.max_length();
        let (s, x) = if first { (sa, a) } else { (sb, b) };
        let (m, n) = (x.mid(), (x.min(), x.max()));
        let cuts = [
            (
                Extent2d::from_bounds(n.0.x, n.0.y, m.x, n.1.y),
                Extent2d::from_bounds(m.x, n.0.y, n.1.x, n.1.y),
            ),
            (
                Extent2d::from_bounds(n.0.x, n.0.y, n.1.x, m.y),
                Extent2d::from_bounds(n.0.x, m.y, n.1.x, n.1.y),
            ),
        ];
        let mut best: Option<(f64, [(Extent2d, Extent3d); 2])> = None;
        for (h0, h1) in cuts {
            let (Some(h0), Some(h1)) = (h0, h1) else {
                continue;
            };
            let (Some(b0), Some(b1)) = (s.box_over(h0), s.box_over(h1)) else {
                return false;
            };
            let w = b0.max_length().max(b1.max_length());
            if best.as_ref().is_none_or(|(bw, _)| w < *bw) {
                best = Some((w, [(h0, b0), (h1, b1)]));
            }
        }
        let Some((_, halves)) = best else {
            return false;
        };
        for (h, hb) in halves {
            stack.push(if first {
                (h, hb, b, bb)
            } else {
                (a, ba, h, hb)
            });
        }
    }
    true
}

/// A tube's dropped end run's box `run` (its pcurve's enclosure over the run) as the asks
/// and the corner ball read it (row `PF2493`): at a smooth joint (`smooth_tube`) the hull of
/// it and the kept tube's box `end` at that end, so the strip beside the run up to the kept
/// tube, where the faces stay within the allowance of each other, is taken with it; the run
/// alone at a crease, or where either is missing.
fn run_with_end(
    run: Option<Extent2d>,
    end: Option<Extent2d>,
    smooth_tube: bool,
) -> Option<Extent2d> {
    match (run, end) {
        (Some(r), Some(e)) if smooth_tube => Some(r.union(e)),
        _ => run,
    }
}

/// The pieces dropped at the edge's ends where a pair of them fails (module doc, "Failing
/// ends"): a piece whose own stretch ends at or before `lo` (begins at or after `hi`) is
/// gone; a failing pair drops where one of its pieces lies wholly within the end run
/// (`run`), the one nearer its end.
struct Ends {
    run: (f64, f64),
    lo: f64,
    hi: f64,
    span: (f64, f64),
}

impl Ends {
    const fn new(run: (f64, f64), span: (f64, f64)) -> Self {
        Self {
            run,
            lo: span.0,
            hi: span.1,
            span,
        }
    }

    fn gone(&self, own: (f64, f64)) -> bool {
        own.1 <= self.lo || own.0 >= self.hi
    }

    /// Whether either end dropped anything for a failing pair.
    fn dropped(&self) -> bool {
        self.lo > self.span.0 || self.hi < self.span.1
    }

    /// Drops the pieces up to the nearer end of `a` or `b` where one lies within an end run;
    /// `false` where neither does (the pair fails).
    fn drop(&mut self, a: (f64, f64), b: (f64, f64)) -> bool {
        let start = [a, b]
            .iter()
            .filter(|o| o.1 <= self.run.0)
            .map(|o| o.1)
            .fold(f64::INFINITY, f64::min);
        if start.is_finite() {
            self.lo = self.lo.max(start);
            return true;
        }
        let end = [a, b]
            .iter()
            .filter(|o| o.0 >= self.run.1)
            .map(|o| o.0)
            .fold(f64::NEG_INFINITY, f64::max);
        if end.is_finite() {
            self.hi = self.hi.min(end);
            return true;
        }
        false
    }
}

/// The plane the edge `curve` over `span` lies in, within `allowed` (`scx_curve::plane_of`,
/// proved on its hull), where the bands are linked through the edge (`via` none: module doc,
/// "Images measured against each other" links them through an image instead).
fn plane_of_edge(
    curve: &Curve,
    via: Option<&Images<'_>>,
    (t0, t1): (f64, f64),
    allowed: f64,
) -> Option<PlaneOf> {
    if via.is_some() {
        return None;
    }
    let span = Extent1d::new(t0, t1)?;
    plane_of(&[(curve, span)], allowed).ok().flatten()
}

/// The bound tying how far into the two bands, in their parameters, a point of both faces
/// lies, from the edge's plane `pl` (module doc, "Planar edges"); `None` where the directions
/// into the bands are not proved on opposite sides of it.
///
/// A point of both is `C(t) + s alpha = C(t') + s' beta + eps` with `s, s' >= 0` and
/// `|eps| <= e`, and `C(t)`, `C(t')` lie within `pl.deviation` of the plane, so for its unit
/// normal `n`, `s (n . alpha) + s' (-n . beta) = n . (C(t') - C(t)) + n . eps`, at most
/// `2 deviation + |n| e`: where both terms on the left are positive each is bounded, whatever
/// `t - t'` and however the edge's tangent turns between them.
fn planar(pl: &PlaneOf, alpha: Vec3<Ivl>, beta: Vec3<Ivl>, e: f64) -> Option<Tie> {
    let n = pl.normal.as_vec().map(Ivl::from);
    let (a, b) = (n.dot(alpha), -n.dot(beta));
    // the side of the plane band `a` runs into
    let (ma, mb) = if a.lo > 0.0 && b.lo > 0.0 {
        (a.lo, b.lo)
    } else if a.hi < 0.0 && b.hi < 0.0 {
        (-a.hi, -b.hi)
    } else {
        return None;
    };
    let r = Ivl::from(n.norm().hi) * Ivl::from(e) + Ivl::from(2.0) * Ivl::from(pl.deviation);
    Tie::new(ma, mb, r.hi)
}

/// Bounds on how far into the two bands, in their parameters, a point of both faces lies,
/// from the bands' sides alone (module doc, "Flat ends"); `None` where the directions into
/// the bands are not proved on opposite sides of a plane through the edge's tangent.
///
/// `alpha` and `beta` enclose the partials into the bands, `tau` the edge's tangent over both
/// pieces' parameters, which differ by at most `dt`, and `e` bounds the rest. A point of both
/// is `C(t) + s alpha = C(t') + s' beta + eps` with `s, s' >= 0` and `|eps| <= e`, so
/// `(t - t') tau = s' beta - s alpha + eps`. For `w` across the edge's tangent at the middle,
/// between `alpha` and `-beta`, `s (w . alpha) + s' (-w . beta) = w . eps - (t - t') (w . tau)`:
/// both terms on the left are nonnegative. `|t - t'|` is at most `dt`, and along the tangent
/// `T` at the middle it is at most `(s |alpha . T| + s' |beta . T| + e) / (tau . T)`; the
/// second keeps the bound first order in `e`, the first holds where the tangent turns.
fn sided(tau: Vec3<Ivl>, alpha: Vec3<Ivl>, beta: Vec3<Ivl>, e: f64, dt: f64) -> Option<Vec<Tie>> {
    let mid = |v: Vec3<Ivl>| Vec3::new(v.x.mid(), v.y.mid(), v.z.mid());
    let t = mid(tau).normalized()?.as_vec();
    let off = |v: Vec3<f64>| {
        (v - t * v.dot(t))
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
    };
    let w = (off(mid(alpha))? - off(mid(beta))?).map(Ivl::from);
    let (ma, mb) = (w.dot(alpha).lo, -w.dot(beta).hi);
    if !(ma > 0.0 && mb > 0.0) {
        return None;
    }
    let (ma, mb) = (Ivl::from(ma), Ivl::from(mb));
    let (e, g, wn) = (
        Ivl::from(e),
        Ivl::from(w.dot(tau).mag()),
        Ivl::from(w.norm().hi),
    );
    // `|t - t'| <= dt`.
    let r = wn * e + Ivl::from(dt) * g;
    let mut ties = vec![Tie::new(ma.lo, mb.lo, r.hi)?];
    // `|t - t'|` along the tangent at the middle.
    let ti = t.map(Ivl::from);
    let c = tau.dot(ti).lo;
    if c > 0.0 {
        let c = Ivl::from(c);
        let (a, b) = (
            Ivl::from(alpha.dot(ti).mag()),
            Ivl::from(beta.dot(ti).mag()),
        );
        let r = e * (wn + g / c);
        let (ca, cb) = ((ma - g * a / c).lo, (mb - g * b / c).lo);
        if ca > 0.0 && cb > 0.0 {
            ties.extend(Tie::new(ca, cb, r.hi));
        }
    }
    Some(ties)
}

/// A bound tying how far a point of both faces lies into the two bands, `s` and `s'` in their
/// parameters: `s ma + s' mb <= r`, with `ma` and `mb` positive lower bounds and `r` an upper
/// bound, so that it holds as written ([`sided`], [`planar`]).
#[derive(Clone, Copy, Debug)]
struct Tie {
    ma: f64,
    mb: f64,
    r: f64,
}

impl Tie {
    /// `None` where either coefficient is not proved positive or `r` is not finite.
    fn new(ma: f64, mb: f64, r: f64) -> Option<Self> {
        (ma > 0.0 && mb > 0.0 && r.is_finite()).then_some(Self { ma, mb, r })
    }

    /// How far into each band alone a point of both may lie: `r / ma` and `r / mb`, each
    /// taking the other depth as zero.
    fn reach(self) -> (f64, f64) {
        let r = Ivl::from(self.r);
        ((r / Ivl::from(self.ma)).hi, (r / Ivl::from(self.mb)).hi)
    }

    /// Whether no point lies at least `need.0` into band `a` and `need.1` into band `b` at
    /// once (module doc, "Both sides at once").
    fn parts(self, (na, nb): (f64, f64)) -> bool {
        (Ivl::from(na) * Ivl::from(self.ma) + Ivl::from(nb) * Ivl::from(self.mb)).lo > self.r
    }
}

/// The least of each depth's reach over `ties` ([`Tie::reach`]); `None` with none.
fn reach_of(ties: &[Tie]) -> Option<(f64, f64)> {
    ties.iter()
        .map(|t| t.reach())
        .reduce(|k, x| (k.0.min(x.0), k.1.min(x.1)))
        .filter(|k| k.0.is_finite() && k.1.is_finite())
}

#[cfg(test)]
mod tests {
    use scx_num::domain::ParamDomain;

    use super::*;

    // The cubic Hermite chart edge of a ruled wall interpolates the
    // circle's position and tangent at both ends, but misses in between.
    #[test]
    fn a_conic_and_a_ruled_wall_keep_their_common_parameter() {
        use scx_num::{
            frame::{Frame, Sense},
            units::Length,
            vector3d::Point3,
        };
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::Net;
        use std::sync::Arc;
        let end = 0.12_f64;
        let frame = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let circle = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(1.), Sense::Forward).unwrap(),
        );
        let knots = |b| KnotVector::new(1, vec![0., 0., b, b]).unwrap();
        let cubic = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let (s, c) = fmath::sin_cos(end);
        let h = end / 3.;
        let poles = [[1., 0.], [1., h], [c + h * s, s - h * c], [c, s]];
        let net = Net::new(
            4,
            2,
            poles
                .into_iter()
                .flat_map(|[x, y]| [[x, y, 0.], [x, y, 1.]])
                .collect(),
        )
        .unwrap();
        let wall = Surface::Nurbs(Arc::new(
            scx_nurbs_surface::NurbsSurface::new(cubic, knots(1.), net, None).unwrap(),
        ));
        let uv = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(knots(end), vec![[0., 0.], [1., 0.]], None).unwrap(),
        ));
        let gap = |cap, b: &mut Budget| image_gap_under(&wall, &uv, &circle, (0., end), cap, b);
        // A generous grant takes the shortcut immediately. A tight
        // one recovers only after the pending work cannot fit.
        let mut normal = Budget::new(MAX_PIECES as u64 * 2);
        let direct = gap(1e-5, &mut normal).unwrap();
        assert_eq!(normal.used(), 1);
        let mut budget = Budget::new(16);
        let certified = gap(1e-5, &mut budget).unwrap();
        assert_eq!(direct, certified);
        assert!(budget.used() > 1 && budget.used() <= budget.limit());
        assert!(certified > 5e-7 && certified < 1e-5);
        assert!(gap(4e-7, &mut Budget::unlimited()).is_none());
        assert!(gap(1e-5, &mut Budget::new(0)).is_none());
    }
    // The chord has one trim span. The wall is the same when divided
    // in the middle, but the control hull then crosses a surface knot.
    #[test]
    fn one_span_keeps_the_ordinary_measurements_bisections() {
        use scx_num::{
            frame::{Frame, Sense},
            units::Length,
            vector3d::Point3,
        };
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        use std::sync::Arc;
        let end = 0.01;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let circle = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(1.), Sense::Forward).unwrap(),
        );
        let k = |to| KnotVector::new(1, vec![0., 0., to, to]).unwrap();
        let uv = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(k(end), vec![[0., 0.], [1., 0.]], None).unwrap(),
        ));
        let span = (0., end);
        let sag = 1. - fmath::cos(end / 2.);
        let at = |t| {
            let a = circle.point(0.);
            let p = a + (circle.point(end) - a) * t;
            [p.to_array(), (p + Vec3::Z).to_array()]
        };
        for divided in [true, false] {
            let (knots, points) = if divided {
                (
                    KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap(),
                    [at(0.), at(0.5), at(1.)].concat(),
                )
            } else {
                (k(1.), [at(0.), at(1.)].concat())
            };
            let net = Net::new(points.len() / 2, 2, points).unwrap();
            let wall = Surface::Nurbs(Arc::new(
                NurbsSurface::new(knots, k(1.), net, None).unwrap(),
            ));
            for scale in [1.001, 1.00001] {
                let cap = sag * scale;
                let mut trial = Budget::unlimited();
                let yes =
                    crate::gaps::compose::conic::upper(&wall, &uv, &circle, span, cap, &mut trial);
                assert!(yes.is_none());
                // With no inner knot the proof gets past the cell
                // test but fails to enclose the gap under the cap.
                if divided {
                    assert_eq!(trial.used(), 1);
                } else {
                    assert!(trial.used() > 1);
                }
                let old = |budget: &mut Budget| {
                    let up = 1. + 16. * f64::EPSILON;
                    gap_by(
                        &wall,
                        &uv,
                        &circle,
                        span,
                        cap,
                        |_| budget.charge(1).ok(),
                        |at_m, term| (at_m + term) * up < cap,
                    )
                };
                let mut full = Budget::unlimited();
                let expected = old(&mut full).unwrap();
                let least = full.used();
                let mut exact = Budget::new(least);
                let actual = image_gap_under(&wall, &uv, &circle, span, cap, &mut exact);
                assert!(least > FIRST_PIECES as u64);
                assert!(old(&mut Budget::new(least - 1)).is_none());
                // The ordinary walk cannot finish below this grant.
                // Its last attempt at a whole-span proof may itself
                // run out. Record that first refused charge only once.
                for left in 0..least {
                    let mut short = Budget::new(left);
                    assert!(image_gap_under(&wall, &uv, &circle, span, cap, &mut short).is_none());
                    assert_eq!(short.used(), left + 1);
                }
                assert_eq!(actual, Some(expected));
                assert_eq!(exact.used(), least);
            }
        }
    }

    /// Three quadratic pieces trace (t,t²/2) on the identity net. Both
    /// knot lines at h and h²/2 are met at a trim knot. Moving the first
    /// line into the last piece defeats just its common-cell proof.
    #[test]
    fn a_late_knot_crossing_preserves_the_tight_grant() {
        use scx_num::{
            frame::{Frame, Sense},
            units::Length,
            vector3d::Point3,
        };
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        use std::sync::Arc;
        let h = 1. / 16.;
        let end = 2. * h;
        let cap = 5e-4;
        let knots = |k| KnotVector::new(1, vec![0., 0., k, 1., 1.]).unwrap();
        let v = h * h / 2.;
        let wall = |u| {
            let poles = [0., u, 1.]
                .into_iter()
                .flat_map(|x| [0., v, 1.].map(|y| [x, y, 0.]))
                .collect();
            let net = Net::new(3, 3, poles).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(knots(u), knots(v), net, None).unwrap(),
            ))
        };
        let frame = Frame::new(Point3::new(0., 1., 0.), Vec3::Z, -Vec3::Y).unwrap();
        let edge = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(1.), Sense::Forward).unwrap(),
        );
        let m = h / 2.;
        let k = KnotVector::new(2, vec![0., 0., 0., m, m, h, h, end, end, end]).unwrap();
        let control = |a: f64, b: f64| [a.midpoint(b), a * b / 2.];
        let uv = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(
                k,
                vec![
                    control(0., 0.),
                    control(0., m),
                    control(m, m),
                    control(m, h),
                    control(h, h),
                    control(h, end),
                    control(end, end),
                ],
                None,
            )
            .unwrap(),
        ));
        let common = |s: &Surface, to, limit, work: &mut Budget| {
            crate::gaps::compose::conic::upper(s, &uv, &edge, (0., to), limit, work)
        };
        let mut work = Budget::unlimited();
        let bound = common(&wall(h), end, cap, &mut work).unwrap();
        assert!(bound >= end - fmath::sin(end));
        assert!(common(&wall(h), end, 3e-4, &mut work).is_none());
        let crossed = wall(1.5 * h);
        assert!(common(&crossed, h, cap, &mut work).is_some());
        let mut trial = Budget::unlimited();
        assert!(common(&crossed, end, cap, &mut trial).is_none());
        assert!(trial.used() >= 3);
        // One cap needs the initial pieces alone. The other needs
        // extra bisections. Find the old minimum from its actual walk.
        for cap in [cap, 3.27e-4] {
            let measure = |b: &mut Budget| {
                let up = 1. + 16. * f64::EPSILON;
                gap_by(
                    &crossed,
                    &uv,
                    &edge,
                    (0., end),
                    cap,
                    |_| b.charge(1).ok(),
                    |at_m, term| (at_m + term) * up < cap,
                )
            };
            let mut old = Budget::unlimited();
            let expected = measure(&mut old).unwrap();
            let least = old.used();
            assert!(measure(&mut Budget::new(least - 1)).is_none());
            let mut exact = Budget::new(least);
            let got = image_gap_under(&crossed, &uv, &edge, (0., end), cap, &mut exact);

            assert_eq!(got, Some(expected));
            assert_eq!(exact.used(), least);
            // A one-unit trial stops on its second charge. An unrestricted
            // trial gets all the way to the last span. Both pay for work
            // done, while the refused charge stays in the trial.
            let mut more = Budget::new(MAX_PIECES as u64 + 1);
            assert_eq!(
                image_gap_under(&crossed, &uv, &edge, (0., end), cap, &mut more),
                Some(expected)
            );
            assert_eq!(more.used(), least + 1);
            let mut full = Budget::unlimited();
            assert_eq!(
                image_gap_under(&crossed, &uv, &edge, (0., end), cap, &mut full),
                Some(expected)
            );
            assert_eq!(full.used(), least + trial.used());
        }
    }

    fn at(t: (f64, f64), laps: [i8; 2]) -> Piece {
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| unreachable!());
        let bx =
            Extent3d::from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0).unwrap_or_else(|| unreachable!());
        Piece {
            bx,
            across: None,
            t,
            laps,
            own: t,
            slack: 0.0,
            uv,
        }
    }

    /// Row PF2838: a pair's stretch on a closed edge's cover. Within one lap it is the direct
    /// stretch, or the way across the joint where that is shorter, as the round rule wrote
    /// them; a ring tube's piece whose `T` crosses the joint (laps `[-1, 0]` or `[0, 1]`) is
    /// read across it, beside a side band's piece at either end; a stretch round the edge
    /// more than once, or a lap on an open edge, is not taken.
    #[test]
    fn a_pairs_stretch_is_taken_on_the_rings_cover() {
        let span = (3.0, 9.0);
        // Within one lap: direct, and across the ends where shorter (tie: direct).
        let (p, q) = (at((4.0, 4.5), [0, 0]), at((5.0, 5.5), [0, 0]));
        assert_eq!(
            stretch(&p, &q, span, true),
            Some((Stretch::Within(4.0, 5.5), 1.5))
        );
        let (p, q) = (at((3.0, 3.5), [0, 0]), at((8.5, 9.0), [0, 0]));
        let round = (9.0 - 8.5) + (3.5 - 3.0);
        assert_eq!(
            stretch(&p, &q, span, true),
            Some((Stretch::Across(8.5, 3.5), round))
        );
        assert_eq!(stretch(&q, &p, span, true), stretch(&p, &q, span, true));
        assert_eq!(
            stretch(&p, &q, span, false),
            Some((Stretch::Within(3.0, 9.0), 6.0))
        );
        // A tube piece across the joint at the edge's start (from the lap before), beside a
        // side piece at the end and one at the start.
        let tube = at((8.75, 3.25), [-1, 0]);
        let end = at((8.5, 9.0), [0, 0]);
        let start = at((3.0, 3.5), [0, 0]);
        assert_eq!(
            stretch(&tube, &end, span, true),
            Some((Stretch::Across(8.5, 3.25), (9.0 - 8.5) + (3.25 - 3.0)))
        );
        assert_eq!(
            stretch(&tube, &start, span, true),
            Some((Stretch::Across(8.75, 3.5), (9.0 - 8.75) + (3.5 - 3.0)))
        );
        // The same piece from the lap after (`[0, 1]`) reads the same.
        let after = at((8.75, 3.25), [0, 1]);
        assert_eq!(
            stretch(&after, &start, span, true),
            stretch(&tube, &start, span, true)
        );
        // A piece ending at the lap's end is the next lap's start.
        let to_end = at((8.0, 9.0), [0, 0]);
        let from_start = at((3.0, 3.25), [1, 1]);
        assert_eq!(
            stretch(&to_end, &from_start, span, true),
            Some((Stretch::Across(8.0, 3.25), (9.0 - 8.0) + (3.25 - 3.0)))
        );
        // Laps on an open edge are not read.
        assert_eq!(stretch(&tube, &start, span, false), None);
    }

    /// Two faces of a cylinder of radius 14 about `y`, below and above `y = 0`, meeting
    /// smoothly along its rim there, uv `(arc length, y)`: side `a` below, side `b` above
    /// (on a cylinder of radius `14 + apart`), each recorded `acc` off the edge.
    fn rim_sides<'a>(surfaces: &'a [Surface; 2], pcurve: &'a Curve2, acc: f64) -> [Side<'a>; 2] {
        let length = 2.0 * core::f64::consts::PI * 14.0;
        let side = |k: usize| {
            let (lo, hi) = if k == 0 { (-1.0, 0.0) } else { (0.0, 1.0) };
            let bx = Extent2d::from_bounds(0.0, lo, length, hi).unwrap_or_else(|| unreachable!());
            let band = Band {
                across: 1,
                high: k == 0,
                side: 0.0,
                width: 0.05,
                along: None,
            };
            Side {
                acc,
                pad: 0.0,
                ends: (&[], bx),
                kind: Kind::Side {
                    surface: &surfaces[k],
                    pcurve,
                    band,
                    uv: band.whole(bx).unwrap_or_else(|| unreachable!()),
                    off: 0.0,
                    speeds: OnceCell::new(),
                },
            }
        };
        [side(0), side(1)]
    }

    /// Bands on two dense rational walls: each strip is one unit and is paid before it is read,
    /// so a short grant ends the proof within a strip of it, a set flag at the first strip, and
    /// a strip that gives no partial is paid like any other.
    #[test]
    fn a_dense_walls_band_ends_with_its_grant_and_its_flag() {
        use scx_num::vector2d::Vec2;
        use scx_num::vector3d::Point3;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        const SPANS: usize = 4096;
        const N: usize = 64;
        // the strip `y` from `low` to `low + 1` of the plane z = 0, `x` from 0 to 1; `far` is the
        // weight on its side away from y = 0
        let wall = |low: f64, far: f64| -> Surface {
            let at = |k: usize| k as f64 / SPANS as f64;
            let mut knots = vec![0.0];
            knots.extend((0..=SPANS).map(at));
            knots.push(1.0);
            let points = (0..=SPANS)
                .flat_map(|k| [[at(k), low, 0.0], [at(k), low + 1.0, 0.0]])
                .collect();
            let ends = if low < 0.0 { [far, 1.0] } else { [1.0, far] };
            let weights = (0..=SPANS).flat_map(|_| ends).collect();
            let net = NurbsSurface::new(
                KnotVector::new(1, knots).unwrap_or_else(|e| panic!("{e}")),
                KnotVector::new(1, vec![low, low, low + 1.0, low + 1.0])
                    .unwrap_or_else(|e| panic!("{e}")),
                Net::new(SPANS + 1, 2, points).unwrap_or_else(|e| panic!("{e}")),
                Some(Net::new(SPANS + 1, 2, weights).unwrap_or_else(|e| panic!("{e}"))),
            );
            std::sync::Arc::new(net.unwrap_or_else(|e| panic!("{e}"))).into()
        };
        let pcurve = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0))
                .unwrap_or_else(|_| unreachable!()),
        );
        let edge = Curve::Line(
            scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap_or_else(|_| unreachable!()),
        );
        let ask = |walls: &[Surface; 2], width: f64, limit: u64, stop: &Stop| {
            let sides = [0, 1].map(|k| {
                let (lo, hi) = if k == 0 { (-1.0, 0.0) } else { (0.0, 1.0) };
                let bx = Extent2d::from_bounds(0.0, lo, 1.0, hi).unwrap_or_else(|| unreachable!());
                let band = Band {
                    across: 1,
                    high: k == 0,
                    side: 0.0,
                    width,
                    along: None,
                };
                Side {
                    acc: 1e-7,
                    pad: 0.0,
                    ends: (&[], bx),
                    kind: Kind::Side {
                        surface: &walls[k],
                        pcurve: &pcurve,
                        band,
                        uv: band.whole(bx).unwrap_or_else(|| unreachable!()),
                        off: 0.0,
                        speeds: OnceCell::from(Some([1.0, 1.0])),
                    },
                }
            });
            let mut budget = Budget::new(limit);
            let found = proved(
                &edge,
                None,
                (0.0, 1.0),
                false,
                &sides,
                Cut::even(N),
                1e-5,
                true,
                None,
                &mut KeptBoxes::default(),
                &mut budget,
                stop,
            );
            (found.is_some(), budget.used())
        };
        let (run, set) = (Stop::new(), Stop::new());
        set.set();
        let sound = [wall(-1.0, 0.5), wall(0.0, 0.5)];
        let (whole, used) = ask(&sound, 0.05, 1 << 40, &run);
        assert!(whole && used > 2 * N as u64, "{used}");
        for limit in [0, 1, N as u64 / 2, 2 * N as u64 - 1] {
            assert_eq!(ask(&sound, 0.05, limit, &run), (false, limit + 1));
        }
        assert_eq!(ask(&sound, 0.05, 1 << 40, &set), (false, 1));
        // a band out to the side whose weight is lost in the rounding of the other's
        let lost = [wall(-1.0, 1e-20), wall(0.0, 1e-20)];
        assert_eq!(ask(&lost, 1.0, 1 << 40, &run), (false, 1));
        assert_eq!(ask(&lost, 1.0, 0, &run), (false, 1));
    }

    /// [`speeds`] from [`axis_speeds`] (one [`Surface::along_form`] read along the three
    /// axes) is bit for bit [`Surface::along`] on each axis, summed as before, on a cylinder
    /// and on its rational NURBS form over a box of several knot spans.
    #[test]
    fn the_axis_speeds_are_along_on_each_axis_bit_for_bit() {
        let ([cylinder, _], _, _) = rim(0.0);
        let uv = Extent2d::from_bounds(0.3, -1.0, 5.0, 2.5).unwrap_or_else(|| unreachable!());
        let Surface::Cylinder(c) = &cylinder else {
            unreachable!()
        };
        let net = Surface::Nurbs(c.to_nurbs(&uv).unwrap_or_else(|_| unreachable!()).into());
        for s in [&cylinder, &net] {
            let mut sq = [Ivl::from(0.0); 2];
            let mut mags = [[0.0; 2]; 3];
            for (m, d) in mags.iter_mut().zip(axes()) {
                let a = s.along(d, uv).unwrap_or_else(|| unreachable!());
                sq[0] = sq[0] + Ivl::from(a.du.mag()) * Ivl::from(a.du.mag());
                sq[1] = sq[1] + Ivl::from(a.dv.mag()) * Ivl::from(a.dv.mag());
                *m = [a.du.mag(), a.dv.mag()];
            }
            let before = sq.map(|q| q.sqrt().hi);
            let got = axis_speeds(s, uv);
            assert_eq!(
                got.map(|m| m.map(|x| x.map(f64::to_bits))),
                Some(mags.map(|x| x.map(f64::to_bits)))
            );
            assert_eq!(
                speeds(s, uv).map(|x| x.map(f64::to_bits)),
                Some(before.map(f64::to_bits))
            );
            // Both partials are at least unit long on a cylinder of radius 14 (round the axis
            // per radian or per mm of arc, and along it).
            assert!(before.iter().all(|&x| x >= 0.99), "{before:?}");
        }
    }

    fn rim(apart: f64) -> ([Surface; 2], Curve2, Curve) {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_num::vector3d::Point3;
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::Z)
            .unwrap_or_else(|| unreachable!());
        let cylinder = |r: f64| {
            Surface::Cylinder(
                scx_surface::Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
                    .unwrap_or_else(|_| unreachable!()),
            )
        };
        // The edge's rim, recorded 4.1e-6 outside the lower face's.
        let edge = Curve::Circle(
            scx_curve::Circle::new(frame, Length::from_mm(14.0 + 4.1e-6), Sense::Forward)
                .unwrap_or_else(|_| unreachable!()),
        );
        let pcurve = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(14.0, 0.0))
                .unwrap_or_else(|_| unreachable!()),
        );
        ([cylinder(14.0), cylinder(14.0 + apart)], pcurve, edge)
    }

    #[test]
    fn rounded_midpoints_and_translated_lines_do_not_hide_a_gap() {
        use scx_num::{
            frame::{Frame, Sense},
            units::Length,
            vector2d::Vec2,
            vector3d::Point3,
        };
        let wall = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(1.), Sense::Forward)
                .unwrap_or_else(|_| unreachable!()),
        );
        let check = |a: f64, b: f64, origin: f64, speed: f64, base: f64, dz: f64, cap: f64| {
            let uv = Curve2::Line(
                scx_curve::Line2::new(Point2::new(0., origin), Vec2::new(0., speed))
                    .unwrap_or_else(|_| unreachable!()),
            );
            let line = Curve::Line(
                scx_curve::Line::new(Point3::new(1., 0., base), Vec3::new(0., 0., dz))
                    .unwrap_or_else(|_| unreachable!()),
            );
            image_gap(&wall, &uv, &line, (a, b), cap, cap, || Some(()))
        };
        // Each piece is one ulp wide. On the last, m rounds to its left
        // endpoint and the actual gap reaches 8 h at the right endpoint.
        let h = fmath::powi(2., -22);
        let a = fmath::powi(2., 30) + h;
        assert!(check(a, a + 8. * h, -a, 1., -2. * a, 2., 7.75 * h).is_none());
        // (1 + 2^-27)(2^27 - 1) rounds to 2^27 before translation.
        // The residual at the first parameter is actually -2^-27.
        let x = fmath::powi(2., 27);
        let start = x - 1.;
        assert!(check(start, start + 8. * h, -x, 1. + 1. / x, -start, 1., 0.5 / x).is_none());
        assert!(check(2., 3., 0., f64::MAX, 0., 1., 1.).is_none());
    }

    #[test]
    fn interrupted_measurement_never_certifies_a_partial_gap() {
        use scx_num::{budget::Stop, frame::Frame, vector2d::Vec2, vector3d::Point3};
        let surface = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let line = Curve::Line(
            scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap_or_else(|_| unreachable!()),
        );
        let uv = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0., 0.), Vec2::new(1., 0.))
                .unwrap_or_else(|_| unreachable!()),
        );
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let gap = image_gap(&surface, &uv, &line, (0., 1.), 1e-5, 1e-5, || {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            if budget.used() == 2 {
                stop.set();
            }
            Some(())
        });
        assert_eq!(budget.used(), 2);
        assert!(gap.is_none());
    }

    /// Two faces recorded at the allowance on their edge (row PF2436): no band at their
    /// recorded accuracies. Two planes 4.1e-6 apart, the edge on the upper one: the lower
    /// image lies 4.1e-6 off the edge and the upper on it, so the samples leave
    /// (1e-5 - 4.1e-6) / 3 of room to each. Both are proved under their caps, the lower no
    /// closer than its true gap, and the least bound is under the allowance. With the edge
    /// 4.1e-6 above the upper (8.2e-6 + 2 x 4.1e-6 past 1e-5) there is no room: not fitted.
    #[test]
    fn images_at_the_allowance_are_fitted_to_the_room_the_band_leaves() {
        use scx_num::frame::Frame;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_num::vector3d::Point3;
        let (allowed, off) = (1e-5, 4.1e-6);
        let span = (0.0, 10.0);
        let plane = |z: f64| {
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X)
                    .unwrap_or_else(|| unreachable!()),
            ))
        };
        let line = |z: f64| {
            Curve::Line(
                scx_curve::Line::new(Point3::new(0.0, 0.0, z), Vec3::X)
                    .unwrap_or_else(|_| unreachable!()),
            )
        };
        let pcurve = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0))
                .unwrap_or_else(|_| unreachable!()),
        );
        let (lower, upper) = (plane(0.0), plane(off));
        let mut budget = Budget::unlimited();
        let fit_padded = |edge: &Curve, pads: [f64; 2], budget: &mut Budget| {
            fitted(
                [&lower, &upper],
                [&pcurve, &pcurve],
                edge,
                span,
                [allowed, allowed],
                pads,
                allowed,
                budget,
            )
            .map(|(out, alone)| {
                assert!(!alone);
                out
            })
        };
        let fit = |edge: &Curve, budget: &mut Budget| fit_padded(edge, [0.0, 0.0], budget);
        let edge = line(off);
        let [ga, gb] = fit(&edge, &mut budget).unwrap_or_else(|| unreachable!());
        let room = (allowed - off) / 3.0;
        assert!((off..off + room).contains(&ga), "{ga:e}");
        assert!(gb < room, "{gb:e}");
        assert!(least_of(ga, gb) < allowed);
        // A cap under the true gap is never proved.
        assert_eq!(
            image_gap_under(&lower, &pcurve, &edge, span, 0.9 * off, &mut budget),
            None
        );
        assert_eq!(fit(&line(2.0 * off), &mut budget), None);
        // PF1620 (module doc, "Procedural nets"): on nets a pad off their faces each bound is
        // the face's, a pad past its image's measured gap, and the caps leave the least bound
        // under the allowance; pads past the room leave nothing to prove.
        let pad = room / 4.0;
        let [pa, pb] = fit_padded(&edge, [pad, pad], &mut budget).unwrap_or_else(|| unreachable!());
        assert!(pa >= off + pad && pb >= pad, "{pa:e} {pb:e}");
        assert!(least_of(pa, pb) < allowed);
        assert_eq!(fit_padded(&edge, [room, room], &mut budget), None);
        // PF2931: a side already within its cap keeps its record, unmeasured; the other is
        // measured as before.
        let ([ka, kb], _) = fitted(
            [&lower, &upper],
            [&pcurve, &pcurve],
            &edge,
            span,
            [allowed, 1e-12],
            [0.0, 0.0],
            allowed,
            &mut budget,
        )
        .unwrap_or_else(|| unreachable!());
        assert!((off..off + room).contains(&ka), "{ka:e}");
        assert_eq!(kb.to_bits(), 1e-12_f64.to_bits());
    }

    /// Row PF9421: the samples stand at the span's eighths, where the edge lies on the lower plane,
    /// and it stands 4.95e-6 off it halfway between (`z` up and down in turn), so the lower side's
    /// cap, a third of the allowance, is under its true gap. The upright plane holds the edge. The
    /// lower side keeps its record, and the upright one is bounded under its cap all the same.
    #[test]
    fn a_side_past_its_cap_leaves_the_other_its_own_bound() {
        use scx_num::frame::Frame;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_num::vector3d::Point3;
        use std::sync::Arc;
        let (allowed, off) = (1e-5, 4.95e-6);
        let plane = |z: Vec3| {
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::X)
                    .unwrap_or_else(|| unreachable!()),
            ))
        };
        // x along the edge, and in the upright plane `Y x X = -Z` across it
        let (flat, upright) = (plane(Vec3::Z), plane(Vec3::Y));
        let weave: Vec<[f64; 2]> = (0..=16)
            .map(|k| {
                let z = if k % 2 == 0 { 0.0 } else { off };
                [f64::from(k) / 16.0, if k % 4 == 1 { z } else { -z }]
            })
            .collect();
        let inner: Vec<f64> = weave.iter().map(|p| p[0]).collect();
        let knots = [vec![0.0], inner, vec![1.0]].concat();
        let knots =
            || scx_nurbs::KnotVector::new(1, knots.clone()).unwrap_or_else(|_| unreachable!());
        let edge = weave.iter().map(|&[x, z]| [x, 0.0, z]).collect();
        let edge = scx_nurbs::NurbsCurve::new(knots(), edge, None);
        let edge = Curve::Nurbs(Arc::new(edge.unwrap_or_else(|_| unreachable!())));
        let up = weave.iter().map(|&[x, z]| [x, -z]).collect();
        let up = scx_nurbs::NurbsCurve::new(knots(), up, None);
        let up = Curve2::Nurbs(Arc::new(up.unwrap_or_else(|_| unreachable!())));
        let along = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0))
                .unwrap_or_else(|_| unreachable!()),
        );
        let fit = |swap: bool| {
            let (mut s, mut p, mut acc) = ([&flat, &upright], [&along, &up], [9.83e-6, 4.85e-6]);
            if swap {
                s.reverse();
                p.reverse();
                acc.reverse();
            }
            let budget = &mut Budget::unlimited();
            let (mut out, alone) = fitted(s, p, &edge, (0.0, 1.0), acc, [0.0; 2], allowed, budget)?;
            assert!(alone);
            if swap {
                out.reverse();
            }
            Some(out)
        };
        for swap in [false, true] {
            let [lower, on] = fit(swap).unwrap_or_else(|| unreachable!());
            assert_eq!(lower.to_bits(), 9.83e-6_f64.to_bits());
            assert!(on < allowed / 3.0, "{on:e}");
        }
    }

    /// Row PF9421: a closed net 1e6 mm out whose end rows stand `gap` apart, `[0, 4]` round and
    /// `[0, 1]` up from there, on the edge `(0, d, H + t)`: its first end `d` off the edge where
    /// `gap` is `d`, its last end on it.
    fn far_ring(gap: f64) -> (Curve, Surface) {
        use scx_num::vector3d::Point3;
        use std::sync::Arc;
        let (h, d) = (1e6, 4.95e-6);
        let edge = scx_curve::Line::new(Point3::new(0.0, d, h), Vec3::Z);
        let round = [(0.0, d - gap), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, d)];
        let rows: Vec<[f64; 3]> = round
            .iter()
            .flat_map(|&(x, y)| [[x, y, h], [x, y, h + 1.0]])
            .collect();
        let knots =
            |k: Vec<f64>| scx_nurbs::KnotVector::new(1, k).unwrap_or_else(|_| unreachable!());
        let net = scx_nurbs_surface::NurbsSurface::new(
            knots(vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]),
            knots(vec![0.0, 0.0, 1.0, 1.0]),
            scx_nurbs_surface::Net::new(5, 2, rows).unwrap_or_else(|_| unreachable!()),
            None,
        )
        .and_then(|n| n.with_period(ParamAxis::U))
        .unwrap_or_else(|e| unreachable!("{e:?}"));
        (
            Curve::Line(edge.unwrap_or_else(|_| unreachable!())),
            Surface::Nurbs(Arc::new(net)),
        )
    }

    /// The degree-one pcurve through `at`, evenly over `[0, 1]`.
    fn through(at: Vec<[f64; 2]>) -> Curve2 {
        let n = at.len() - 1;
        let inner = (0..=n).map(|k| k as f64 / n as f64);
        let knots = core::iter::once(0.0).chain(inner).chain([1.0]).collect();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap_or_else(|_| unreachable!());
        let c = scx_nurbs::NurbsCurve::new(knots, at, None);
        Curve2::Nurbs(std::sync::Arc::new(c.unwrap_or_else(|_| unreachable!())))
    }

    /// Row PF9421: an image that meets the cut of a closed net steps by what its ends stand apart,
    /// which no partial counts. Past the cut in its last hundredth, up to it, along it, and over it
    /// and back between two samples, the bound holds the step; with the end rows equal, none.
    #[test]
    fn an_image_over_a_cut_is_no_nearer_than_its_step() {
        let d = 4.95e-6;
        let e = 1e-8;
        // over, up to, along, and an excursion about 3/32
        let mut out = vec![[4.0 - e, 0.0]];
        for k in 1..=32 {
            let u = if k == 3 { 4.0 + e } else { 4.0 - e };
            out.push([u, f64::from(k) / 32.0]);
        }
        let ways = [
            through(vec![[4.0 - e, 0.0], [4.0 + 0.01 * e, 1.0]]),
            through(vec![[4.0 - e, 0.0], [4.0, 1.0]]),
            through(vec![[4.0, 0.0], [4.0, 1.0]]),
            through(out),
        ];
        let plane = Surface::Plane(scx_surface::Plane::new(
            scx_num::frame::Frame::new(
                scx_num::vector3d::Point3::new(0.0, d, 1e6),
                Vec3::Y,
                Vec3::Z,
            )
            .unwrap_or_else(|| unreachable!()),
        ));
        let up = through(vec![[0.0, 0.0], [1.0, 0.0]]);
        for (k, way) in ways.iter().enumerate() {
            for (gap, least, most) in [(d, d, 1.05 * d), (0.0, 0.0, 0.05 * d)] {
                let (edge, ring) = far_ring(gap);
                let budget = &mut Budget::unlimited();
                let to_edge = image_gap_under(&ring, way, &edge, (0.0, 1.0), 1e-5, budget);
                // against the plane's image, which is the edge
                let span = (0.0, 1.0);
                let on = |s, p| unrolled(s, p, span, || Some(())).unwrap_or_else(|| unreachable!());
                let ab = [on(&ring, way), on(&plane, &up)];
                let ba = [on(&plane, &up), on(&ring, way)];
                let links = [
                    images_apart(&ab, [way, &up], span, 1e-5, budget),
                    images_apart(&ba, [&up, way], span, 1e-5, budget),
                ];
                for got in [to_edge, links[0], links[1]] {
                    let got = got.unwrap_or_else(|| unreachable!("{k} {gap:e}"));
                    // the rounding of a point 1e6 mm out
                    assert!(
                        got >= least - 1e-9 && got <= most,
                        "way {k}, ends {gap:e} apart: {got:e}"
                    );
                }
            }
        }
    }

    /// Row PF9421: the other side past its cap, the ring's bound still holds its step at the cut,
    /// in both orders; with the ring's end rows equal it is measured close, as before.
    #[test]
    fn a_side_past_its_cap_leaves_a_step_at_a_cut_in_the_other() {
        use scx_num::vector3d::Point3;
        let (d, allowed) = (4.95e-6, 1e-5);
        let plane = Surface::Plane(scx_surface::Plane::new(
            scx_num::frame::Frame::new(Point3::new(0.0, d, 1e6), Vec3::Y, Vec3::Z)
                .unwrap_or_else(|| unreachable!()),
        ));
        let weave = through(
            (0..=16)
                .map(|k| [f64::from(k) / 16.0, if k % 2 == 0 { 0.0 } else { d }])
                .collect(),
        );
        let over = through(vec![[4.0 - 1e-8, 0.0], [4.0 + 1e-10, 1.0]]);
        for (gap, swap) in [(d, false), (d, true), (0.0, false), (0.0, true)] {
            let (edge, ring) = far_ring(gap);
            let miss = (ring.point(over.point(1.0)) - edge.point(1.0)).length();
            let (mut s, mut p, mut acc) = ([&plane, &ring], [&weave, &over], [6e-6, 9e-6]);
            if swap {
                s.reverse();
                p.reverse();
                acc.reverse();
            }
            let budget = &mut Budget::unlimited();
            let got = fitted(s, p, &edge, (0.0, 1.0), acc, [0.0; 2], allowed, budget);
            let (mut out, alone) = got.unwrap_or_else(|| unreachable!("{gap:e} {swap}"));
            if swap {
                out.reverse();
            }
            assert!(alone);
            assert_eq!(out[0].to_bits(), 6e-6_f64.to_bits());
            assert!(out[1] >= miss, "{:e} under {miss:e}", out[1]);
            if gap == 0.0 {
                assert!(out[1] < 0.05 * d, "{:e}", out[1]);
            } else {
                assert!(miss > 0.99 * d, "{miss:e}");
            }
        }
    }

    /// Row PF9421: the ring of [`far_ring`] and a side 1e-8 before its cut, its strip going 1e-8
    /// past it. The pcurve meets no cut, and the point moves by `d` across the strip where the two
    /// partials account for nothing: the step is held, once for each run of the way, which takes the
    /// whole allowance. A strip that ends short of the cut holds none, nor does one over the cut of a
    /// net whose ends are one row. The reach a band's strip is asked over holds it.
    #[test]
    fn a_strip_over_a_cut_holds_its_step_though_its_pcurve_meets_none() {
        let (d, e) = (4.95e-6, 1e-8);
        let from = 4.0 - e;
        let way = through(vec![[from, 0.0], [from, 1.0]]);
        let strip = |width: f64| {
            Extent2d::from_bounds(from, 0.0, from + width, 1.0).unwrap_or_else(|| unreachable!())
        };
        for (gap, width) in [(d, 2.0 * e), (d, 0.5 * e), (0.0, 2.0 * e)] {
            let (_, ring) = far_ring(gap);
            let on = unrolled(&ring, &way, (0.0, 1.0), || Some(()));
            assert_eq!(on.map(|o| o.step.to_bits()), Some(0.0_f64.to_bits()));
            let moved =
                ring.point(Point2::new(from + width, 0.5)) - ring.point(Point2::new(from, 0.5));
            let held = over_cuts(&ring, strip(width), || Some(())).unwrap_or(f64::INFINITY);
            // what the partials, one a way each side of the cut, account for
            let [speed, _] = speeds(&ring, strip(width)).unwrap_or_else(|| unreachable!());
            assert!(moved.length() <= held + speed * width + 1e-9, "{held:e}");
            if gap > 0.0 && width > e {
                assert!(moved.length() > 0.9 * d, "{:e}", moved.length());
                assert!((2.0 * d..2.1 * d).contains(&held), "{held:e}");
            } else {
                assert_eq!(held.to_bits(), 0.0_f64.to_bits(), "{held:e}");
            }
            // a face from the side on, a quarter of whose box the strip may take
            let bx = Extent2d::from_bounds(from, 0.0, from + 8.0 * width, 1.0)
                .unwrap_or_else(|| unreachable!());
            let reach = strip_reach(&way, (0.0, 1.0), bx).unwrap_or_else(|| unreachable!());
            let ends = [Point2::new(from, 0.0), Point2::new(from + width, 1.0)];
            assert!(
                ends.iter().all(|&p| reach.contains_point(p, 0.0)),
                "{reach:?}"
            );
        }
    }

    /// Row PF9421: a ring whose end rows cross, `d` apart at both ends of the parameter across, along
    /// either axis. Up to that end, or a rounding past it, the step is what the ends are apart by.
    /// Past it the rows part further, to `3 d` one length on, and both the strip's step and the
    /// image's hold it.
    #[test]
    fn a_cut_past_an_open_end_across_holds_what_its_rows_part_by_there() {
        let (h, d, e) = (1e6, 4.95e-6, 1e-8);
        let knots =
            |k: Vec<f64>| scx_nurbs::KnotVector::new(1, k).unwrap_or_else(|_| unreachable!());
        let round = [
            [(0.0, 0.0); 2],
            [(1.0, 0.0); 2],
            [(1.0, 1.0); 2],
            [(0.0, 1.0); 2],
            [(0.0, -d), (0.0, d)],
        ];
        let rows: Vec<[f64; 3]> = round
            .iter()
            .flat_map(|r| [[r[0].0, r[0].1, h], [r[1].0, r[1].1, h + 1.0]])
            .collect();
        let points = scx_nurbs_surface::Net::new(5, 2, rows).unwrap_or_else(|_| unreachable!());
        let net = scx_nurbs_surface::NurbsSurface::new(
            knots(vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]),
            knots(vec![0.0, 0.0, 1.0, 1.0]),
            points,
            None,
        )
        .unwrap_or_else(|_| unreachable!());
        let net = net
            .with_period(ParamAxis::U)
            .unwrap_or_else(|_| unreachable!());
        for swap in [false, true] {
            let turn = |[u, v]: [f64; 2]| if swap { [v, u] } else { [u, v] };
            let at = |p: [f64; 2]| {
                let [x, y] = turn(p);
                Point2::new(x, y)
            };
            let own = if swap { net.swapped() } else { net.clone() };
            let ring = Surface::Nurbs(std::sync::Arc::new(own));
            for (v, near) in [
                (1.0, true),
                (1.0 + 1e-15, true),
                (0.0, true),
                (2.0, false),
                (-1.0, false),
            ] {
                let (from, to) = (4.0 - e, 4.0 + e);
                let ([x0, y0], [x1, y1]) = (turn([from, v - 0.01 * v]), turn([to, v]));
                let strip = Extent2d::from_bounds(x0.min(x1), y0.min(y1), x0.max(x1), y0.max(y1))
                    .unwrap_or_else(|| unreachable!());
                let held = over_cuts(&ring, strip, || Some(())).unwrap_or(f64::INFINITY);
                let moved = (ring.point(at([to, v])) - ring.point(at([from, v]))).length();
                assert!(
                    moved <= held + 3.0 * e,
                    "{swap} {v}: {moved:e} over {held:e}"
                );
                let way = through(vec![turn([from, v]), turn([to, v])]);
                let on = unrolled(&ring, &way, (0.0, 1.0), || Some(()))
                    .unwrap_or_else(|| unreachable!());
                let miss = (on.surface.point(at([to, v])) - ring.point(at([to, v]))).length();
                assert!(
                    miss <= on.step + 1e-9,
                    "{swap} {v}: {miss:e} over {:e}",
                    on.step
                );
                if near {
                    assert!(
                        miss > 0.9 * d && on.step < 1.1 * d,
                        "{swap} {v}: {:e}",
                        on.step
                    );
                    assert!(held < 2.1 * d, "{swap} {v}: {held:e}");
                } else {
                    assert!(on.step < 3.1 * d && held < 6.2 * d, "{swap} {v}: {held:e}");
                    assert!(
                        miss > 2.9 * d && moved > 2.9 * d,
                        "{swap} {v}: {miss:e} {moved:e}"
                    );
                }
            }
        }
        // with weights, what each side runs on by holds it
        let weights = scx_nurbs_surface::Net::new(5, 2, [1.0, 2.0].repeat(5));
        let heavy = scx_nurbs_surface::NurbsSurface::new(
            net.knot_vector(ParamAxis::U).clone(),
            net.knot_vector(ParamAxis::V).clone(),
            net.points().clone(),
            weights.ok(),
        )
        .and_then(|n| n.with_period(ParamAxis::U))
        .unwrap_or_else(|e| unreachable!("{e:?}"));
        let heavy = Surface::Nurbs(std::sync::Arc::new(heavy));
        let way = through(vec![[4.0 - e, 1.2], [4.0 + e, 1.2]]);
        let on = unrolled(&heavy, &way, (0.0, 1.0), || Some(())).unwrap_or_else(|| unreachable!());
        let end = way.point(1.0);
        let miss = (on.surface.point(end) - heavy.point(end)).length();
        assert!(
            miss > 1.05 * d && miss <= on.step,
            "{miss:e} over {:e}",
            on.step
        );
        // the units asked first: none given, no bound
        let ring = Surface::Nurbs(std::sync::Arc::new(net));
        let strip =
            Extent2d::from_bounds(4.0 - e, 0.0, 4.0 + e, 1.0).unwrap_or_else(|| unreachable!());
        assert!(over_cuts(&ring, strip, || None).is_none());
    }

    /// Faces each recorded 4.13e-6 off their edge at an allowance of 1e-5 (rig 4567's shelled
    /// vase, row PF1541): through the edge each side's own bound is at least `2 acc + acc`,
    /// past the allowance, but the two depths are tied (row PF5267, module doc "Both sides at
    /// once"). By hand: the two faces are one cylinder, `a` below its rim and `b` above, so a
    /// point of both lies `s` into `a`'s band and `s'` into `b`'s with
    /// `s + s' <= |A0 - B0| <= 2 acc = 8.26e-6` (unit partials across, opposite ways, `A0` and
    /// `B0` the boundary points each within `acc` of the edge; the turn of the tangent between
    /// them adds a term of the order of `e` times the pieces' spread, under 1e-7 at 8 pieces
    /// on a radius of 14). A point deeper than the allowance from both boundaries needs
    /// `s, s' >= 1e-5 - 4.13e-6 = 5.87e-6`, a sum of 11.74e-6: none exists, so the bands are
    /// proved through the edge, true (the faces meet on the rim alone). Their images coincide,
    /// so linked directly the bands are proved too. Images 8.2e-6 apart, more than the
    /// allowance less an accuracy, are not linked.
    #[test]
    fn faces_far_off_their_edge_are_banded_through_their_images() {
        let (allowed, acc) = (1e-5, 4.13e-6);
        let span = (0.0, 2.0 * core::f64::consts::PI);
        let (surfaces, pcurve, edge) = rim(0.0);
        let [a, b] = rim_sides(&surfaces, &pcurve, acc);
        let mut budget = Budget::unlimited();
        let sides = [a, b];
        let at = |via: Option<&Images<'_>>, n: usize, budget: &mut Budget| {
            proved(
                &edge,
                via,
                span,
                true,
                &sides,
                Cut::even(n),
                allowed,
                false,
                None,
                &mut KeptBoxes::default(),
                budget,
                &Stop::new(),
            )
            .unwrap_or_else(|| unreachable!())
        };
        let counts = [FIRST_PIECES, 16, 32, 64, 128, 256, MAX_PIECES];
        assert!(
            counts
                .iter()
                .any(|&n| matches!(at(None, n, &mut budget), Verdict::Proved(..)))
        );
        let via = Images::of(&sides[0], &sides[1], span, true, allowed, &mut budget)
            .unwrap_or_else(|| unreachable!());
        // The images coincide; the bound is halved only as far as the proof needs.
        assert!(
            via.gap < allowed - acc && via.seam < 1e-6 * allowed,
            "{} {}",
            via.gap,
            via.seam
        );
        let n = counts
            .into_iter()
            .find(|&n| matches!(at(Some(&via), n, &mut budget), Verdict::Proved(..)));
        assert!(n.is_some());

        let (surfaces, pcurve, _) = rim(8.2e-6);
        let [a, b] = rim_sides(&surfaces, &pcurve, acc);
        assert!(Images::of(&a, &b, span, true, allowed, &mut budget).is_none());
    }

    /// Row PF4979: a link kept for an edge's narrowed search is the link worked out, bit for
    /// bit, and is not worked out again; sides at other accuracies are linked afresh.
    #[test]
    fn an_edges_image_link_is_worked_out_once_for_its_narrowed_search() {
        let (allowed, acc) = (1e-5, 4.13e-6);
        let span = (0.0, 2.0 * core::f64::consts::PI);
        let (surfaces, pcurve, _) = rim(0.0);
        let [a, b] = rim_sides(&surfaces, &pcurve, acc);
        let mut budget = Budget::unlimited();
        let of =
            Images::of(&a, &b, span, true, allowed, &mut budget).unwrap_or_else(|| unreachable!());
        let (e, mut links) = (EdgeId::from_raw(2), KeptLinks::default());
        let mut first = Budget::unlimited();
        let kept = Images::kept(&a, &b, (e, span), true, allowed, &mut links, &mut first)
            .unwrap_or_else(|| unreachable!());
        assert_eq!(
            [kept.gap, kept.seam].map(f64::to_bits),
            [of.gap, of.seam].map(f64::to_bits)
        );
        assert!(first.used() > 0);
        let mut again = Budget::unlimited();
        let kept = Images::kept(&a, &b, (e, span), true, allowed, &mut links, &mut again)
            .unwrap_or_else(|| unreachable!());
        assert_eq!(again.used(), 0);
        assert_eq!(kept.gap.to_bits(), of.gap.to_bits());
        // Sides at another accuracy are other sides: linked again.
        let [c, d] = rim_sides(&surfaces, &pcurve, 2.0 * acc);
        let mut other = Budget::unlimited();
        let _ = Images::kept(&c, &d, (e, span), true, allowed, &mut links, &mut other);
        assert!(other.used() > 0);
        assert_eq!(links.len(), 2);
    }

    /// A sheet of two coplanar unit squares, `a` below `y = 1` and `b` above, sharing the edge
    /// along `y = 1` (a smooth joint), uv `(x, y)`.
    fn coplanar_sheet() -> Brep {
        use scx_brep::op::Proofs;
        use scx_brep::{
            Document, Draft, EdgeGeom, FaceRecord, Given, RegionId, ShellRecord, VertexRecord,
        };
        use scx_num::budget::Stop;
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector2d::Vec2;
        use scx_num::vector3d::Point3;
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap_or_else(|_| unreachable!());
        let ivl = || Extent1d::new(0.0, 1.0).unwrap_or_else(|| unreachable!());
        let xy = [
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [0.0, 2.0],
            [1.0, 2.0],
        ];
        let v = xy.map(|[x, y]| {
            d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                .unwrap_or_else(|_| unreachable!())
        });
        let edge = |d: &mut Draft, from: usize, to: usize| {
            let (p, q) = (xy[from], xy[to]);
            let curve = Curve::Line(
                scx_curve::Line::new(
                    Point3::new(p[0], p[1], 0.0),
                    Vec3::new(q[0] - p[0], q[1] - p[1], 0.0),
                )
                .unwrap_or_else(|_| unreachable!()),
            );
            let shape = EdgeShape::Curve {
                curve,
                interval: ivl(),
            };
            d.add_edge(EdgeGeom::new(shape, [v[from], v[to]]))
                .unwrap_or_else(|_| unreachable!())
        };
        let (bot, right_a, shared, left_a) = (
            edge(&mut d, 0, 1),
            edge(&mut d, 1, 3),
            edge(&mut d, 2, 3),
            edge(&mut d, 0, 2),
        );
        let (right_b, top, left_b) = (edge(&mut d, 3, 5), edge(&mut d, 4, 5), edge(&mut d, 2, 4));
        let l2 = |o: (f64, f64), dir: (f64, f64)| {
            Curve2::Line(
                scx_curve::Line2::new(Point2::new(o.0, o.1), Vec2::new(dir.0, dir.1))
                    .unwrap_or_else(|_| unreachable!()),
            )
        };
        let given = |edge, sense, pcurve| Given {
            edge,
            sense,
            pcurve,
            interval: ivl(),
            bound: None,
        };
        let plane = Surface::Plane(scx_surface::Plane::new(
            Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X)
                .unwrap_or_else(|| unreachable!()),
        ));
        let (fwd, rev) = (Sense::Forward, Sense::Reversed);
        let loops = [
            (
                vec![(bot, fwd), (right_a, fwd), (shared, rev), (left_a, rev)],
                vec![
                    given(bot, fwd, l2((0.0, 0.0), (1.0, 0.0))),
                    given(right_a, fwd, l2((1.0, 0.0), (0.0, 1.0))),
                    given(shared, rev, l2((1.0, 1.0), (-1.0, 0.0))),
                    given(left_a, rev, l2((0.0, 1.0), (0.0, -1.0))),
                ],
            ),
            (
                vec![(shared, fwd), (right_b, fwd), (top, rev), (left_b, rev)],
                vec![
                    given(shared, fwd, l2((0.0, 1.0), (1.0, 0.0))),
                    given(right_b, fwd, l2((1.0, 1.0), (0.0, 1.0))),
                    given(top, rev, l2((1.0, 2.0), (-1.0, 0.0))),
                    given(left_b, rev, l2((0.0, 2.0), (0.0, -1.0))),
                ],
            ),
        ];
        for (uses, gv) in loops {
            let (made, _) = d
                .fitted_loops(
                    &plane,
                    &[uses],
                    &gv,
                    &doc,
                    Proofs::Prove,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|_| unreachable!());
            d.add_face(FaceRecord::new(plane.clone(), [shell, shell], made))
                .unwrap_or_else(|_| unreachable!());
        }
        d.finish(&doc).unwrap_or_else(|_| unreachable!()).0
    }

    /// Row PF3808 (module doc, "Linked where nothing else proves"): the tubes of two procedural
    /// faces meeting smoothly, each recorded 4.13e-6 off their edge at an allowance of 1e-5, so
    /// that the least bound through the edge (`2 acc + acc`) is past the allowance and no count
    /// of pieces proves them: `band_of` links their images up front, where the pair was
    /// refused at once before (`refused_unbanded`). Images 8.2e-6 apart, more than the
    /// allowance less an accuracy, are not linked, and the band is not taken. Two coplanar
    /// squares stand for the faces; `refused_unbanded` is what their procedural surfaces
    /// would set. With the row's `&& !refused_unbanded` taken off the early return, the first
    /// is `None` too (checked by hand).
    #[test]
    fn procedural_tubes_at_a_smooth_joint_are_linked_up_front_where_no_count_proves_them() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector3d::Point3;
        fn tube_side<'a>(
            face: Face<'a>,
            surface: &'a Surface,
            e: EdgeId,
            bx: Extent2d,
            acc: f64,
            reach: f64,
        ) -> Side<'a> {
            let u = face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .find(|u| u.edge().id() == e)
                .unwrap_or_else(|| unreachable!());
            let UseGeom::Pcurve { curve: pcurve, .. } = u.geom() else {
                unreachable!()
            };
            Side {
                acc,
                pad: 0.0,
                ends: (&[], bx),
                kind: Kind::Tube(tube::Tube {
                    face,
                    surface,
                    pcurve,
                    own: u.record(),
                    sense: if u.sense() == Sense::Forward {
                        1.0
                    } else {
                        -1.0
                    },
                    reach,
                    bx,
                    narrow: false,
                }),
            }
        }
        let (allowed, acc) = (1e-5, 4.13e-6);
        let body = coplanar_sheet();
        let e = EdgeId::from_raw(2);
        let edge = body.edge(e).unwrap_or_else(|| unreachable!());
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            unreachable!()
        };
        let faces: [Face<'_>; 2] = body
            .faces()
            .collect::<Vec<_>>()
            .try_into()
            .unwrap_or_else(|_| unreachable!());
        let boxes = [(0.0, 1.0), (1.0, 2.0)].map(|(lo, hi)| {
            Extent2d::from_bounds(0.0, lo, 1.0, hi).unwrap_or_else(|| unreachable!())
        });
        // No count proves the band through the edge, and the joint is smooth: PF3808's route.
        assert!(least_of(acc, acc) >= allowed);
        let reach = (APART * allowed / fmath::sin(crate::SMOOTH)).min(WIDEST);
        let plane = |z: f64| {
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X)
                    .unwrap_or_else(|| unreachable!()),
            ))
        };
        for (apart, banded) in [(0.0, true), (8.2e-6, false)] {
            let surfaces = [plane(0.0), plane(apart)];
            let sides = [
                tube_side(faces[0], &surfaces[0], e, boxes[0], acc, reach),
                tube_side(faces[1], &surfaces[1], e, boxes[1], acc, reach),
            ];
            let mut budget = Budget::unlimited();
            let via = Images::of(
                &sides[0],
                &sides[1],
                (0.0, 1.0),
                false,
                allowed,
                &mut budget,
            );
            assert_eq!(
                via.as_ref().is_some_and(|v| v.gap < allowed - acc),
                banded,
                "{apart:e}"
            );
            let laid = Laid {
                edge,
                curve,
                span: (0.0, 1.0),
                theta: core::f64::consts::PI,
                reach,
                refused_unbanded: true,
                floored: false,
                defined: false,
                units: Units::Pair,
                sides,
            };
            let got = band_of(
                &mut crate::cross::corner::KeptCorners::default(),
                &body,
                faces,
                [&surfaces[0], &surfaces[1]],
                [&[], &[]],
                laid,
                allowed,
                &mut KeptBoxes::default(),
                &mut KeptLinks::default(),
                &mut Finer::of(budget.remaining()),
                &mut budget,
                &Stop::new(),
            );
            assert_eq!(got.is_some(), banded, "{apart:e}");
        }
    }

    /// Faces meeting smoothly, each recorded a hair under a third of the allowance off their
    /// edge (row PF2850, the pf87 dome's outward offset halves: 3.333e-6 at 1.0e-5), their
    /// pcurves 1e-8 off their box sides: each side's own bound through the edge leaves 1e-9
    /// of the allowance, under the slack, but the two depths are tied (row PF5267, module
    /// doc "Both sides at once"). By hand: one cylinder, `a` below its rim and `b` above, so a
    /// point of both lies `s` into `a`'s band and `s'` into `b`'s with
    /// `s + s' <= 2 acc + 2 slack = 6.69e-6` (unit partials, opposite ways; the tangent's turn
    /// between the pieces adds under 1e-7), where a point deeper than the allowance from both
    /// boundaries needs `s, s' >= 1e-5 - 3.333e-6 - 1e-8 = 6.66e-6`, a sum of 13.3e-6: none
    /// exists, and the bands are proved through the edge, true (the faces meet on the rim
    /// alone). [`hair_under`] has the images measured, and linked through them the bands are
    /// proved too. A pair whose least bound leaves half the allowance is not measured.
    #[test]
    fn faces_a_hair_under_a_third_off_their_edge_are_banded_through_their_images() {
        let allowed = 1e-5;
        let acc = allowed / 3.0 * (1.0 - 1e-4);
        let span = (0.0, 2.0 * core::f64::consts::PI);
        let (surfaces, pcurve, edge) = rim(0.0);
        let mut sides = rim_sides(&surfaces, &pcurve, acc);
        for s in &mut sides {
            if let Kind::Side { off, .. } = &mut s.kind {
                *off = 1e-3 * allowed;
            }
        }
        let least = least_of(acc, acc);
        assert!(least < allowed && hair_under(least, allowed), "{least:e}");
        assert!(!hair_under(
            least_of(allowed / 6.0, allowed / 6.0) * 0.999,
            allowed
        ));
        let mut budget = Budget::unlimited();
        let at = |via: Option<&Images<'_>>, n: usize, budget: &mut Budget| {
            proved(
                &edge,
                via,
                span,
                true,
                &sides,
                Cut::even(n),
                allowed,
                true,
                None,
                &mut KeptBoxes::default(),
                budget,
                &Stop::new(),
            )
            .unwrap_or_else(|| unreachable!())
        };
        let counts = [FIRST_PIECES, 16, 32, 64, 128, 256, MAX_PIECES];
        assert!(
            counts
                .iter()
                .any(|&n| matches!(at(None, n, &mut budget), Verdict::Proved(..)))
        );
        let via = Images::of(&sides[0], &sides[1], span, true, allowed, &mut budget)
            .unwrap_or_else(|| unreachable!());
        assert!(via.gap < 2.0 * acc, "{}", via.gap);
        assert!(
            counts
                .iter()
                .any(|&n| matches!(at(Some(&via), n, &mut budget), Verdict::Proved(..)))
        );
    }

    /// Side bands whose pcurves lie further from their box sides than the allowance less
    /// their accuracies (`floored`: a slanted pcurve, rig PF2337's carried fill edges at
    /// 0.5 mm) fail at every count, linked through their images or not, as every bound holds
    /// the offset; the same bands with the pcurves on the sides are proved linked.
    #[test]
    fn side_bands_offset_past_the_allowance_fail_at_every_count() {
        let (allowed, acc) = (1e-5, 1e-6);
        let span = (0.0, 2.0 * core::f64::consts::PI);
        let (surfaces, pcurve, edge) = rim(0.0);
        let at = |sides: &[Side<'_>; 2], via: Option<&Images<'_>>, n: usize| {
            proved(
                &edge,
                via,
                span,
                true,
                sides,
                Cut::even(n),
                allowed,
                false,
                None,
                &mut KeptBoxes::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|| unreachable!())
        };
        let counts = [FIRST_PIECES, 16, 32, 64, 128, 256, MAX_PIECES];
        let on_sides = rim_sides(&surfaces, &pcurve, acc);
        let via = Images::of(
            &on_sides[0],
            &on_sides[1],
            span,
            true,
            allowed,
            &mut Budget::unlimited(),
        )
        .unwrap_or_else(|| unreachable!());
        assert!(
            counts
                .iter()
                .any(|&n| matches!(at(&on_sides, Some(&via), n), Verdict::Proved(..)))
        );
        let mut offset = rim_sides(&surfaces, &pcurve, acc);
        for s in &mut offset {
            if let Kind::Side { off, .. } = &mut s.kind {
                *off = allowed;
            }
        }
        for n in counts {
            assert!(matches!(at(&offset, None, n), Verdict::Not), "{n}");
            assert!(matches!(at(&offset, Some(&via), n), Verdict::Not), "{n}");
        }
    }

    #[test]
    fn pairs_failing_in_an_end_run_drop_to_their_nearer_end_and_others_fail() {
        // Runs of an eighth at each end of [0, 1].
        let mut ends = Ends::new((0.125, 0.875), (0.0, 1.0));
        assert!(!ends.dropped());
        // A piece in the start run fails with one in the middle: the start drops to it.
        assert!(ends.drop((0.0625, 0.125), (0.5, 0.5625)));
        assert!(ends.dropped());
        assert!(ends.gone((0.0, 0.0625)) && ends.gone((0.0625, 0.125)));
        assert!(!ends.gone((0.125, 0.1875)));
        // Both in the start run: the one nearer the end, the least that settles the pair.
        assert!(ends.drop((0.0, 0.0625), (0.0625, 0.125)));
        assert!(ends.gone((0.0625, 0.125)) && !ends.gone((0.125, 0.25)));
        // At the far end, from the piece's start.
        assert!(ends.drop((0.4375, 0.5), (0.9375, 1.0)));
        assert!(ends.gone((0.9375, 1.0)) && !ends.gone((0.875, 0.9375)));
        // Neither piece wholly in a run: the pair fails.
        assert!(!ends.drop((0.0625, 0.1875), (0.5, 0.5625)));
        assert!(!ends.drop((0.8125, 0.9375), (0.25, 0.3125)));
    }

    #[test]
    fn a_graded_cut_cuts_its_end_blocks_finer_toward_the_ends_and_keeps_the_even_points() {
        let span = (2.0, 10.0);
        // The even cut is the plain one.
        assert_eq!(
            Cut::even(8).points(span),
            [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
        );
        // One piece at the start graded at sixteen times finer: pieces of 1/16 four times
        // from the end, then two of 1/8 and two of 1/4 (points of the even cut into 128);
        // two at the end twice finer: four of 1/2 (the even cut into 16).
        let cut = Cut {
            n: 8,
            graded: [(1, 4), (2, 1)],
        };
        assert_eq!(
            cut.points(span),
            [
                2.0, 2.0625, 2.125, 2.1875, 2.25, 2.375, 2.5, 2.75, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0,
                8.5, 9.0, 9.5, 10.0
            ]
        );
        assert_eq!(graded_at(16), [1, 2, 3, 4, 6, 8, 12]);
        assert_eq!(
            graded_at(128),
            [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96]
        );
        // A block of three pieces: the last step is cut to the block's end.
        assert_eq!(graded_at(24), [1, 2, 3, 4, 6, 8, 12, 16]);
        assert!(graded_at(1).is_empty());
        assert_eq!(cut.run_ends(span, 1), (3.0, 9.0));
        assert_eq!(cut.both_ends().graded, [(2, 4), (2, 4)]);
    }

    /// An end asked no level finer keeps the even cut's points beside a graded one (row
    /// `PF6275`): a block of six pieces at level zero left out its fifth point.
    #[test]
    fn an_end_at_level_zero_keeps_the_even_points() {
        let span = (0.0, 64.0);
        let even = Cut::even(64).points(span);
        let at = |a: u32, b: u32| Cut::of(64, &[Some((6, a, 1.0)), Some((6, b, 1.0))]).points(span);
        assert_eq!(at(0, 0), even);
        let (last, first) = (at(0, 2), at(2, 0));
        assert_eq!(last[..=58], even[..=58]);
        assert!(
            last.len() > even.len() - 5 && last.contains(&63.75),
            "{last:?}"
        );
        assert_eq!(first[first.len() - 59..], even[6..]);
        assert!(first.contains(&0.25), "{first:?}");
    }

    /// Row PF8294: an edge is cut past the first ceiling only while its pieces are longer than the
    /// bands reach: 65.33 mm against 0.0846 (the slit's rail, 772 reaches long) to 1024, 4.71 mm
    /// against 0.041 (115 reaches) not at all, and no edge past the last ceiling.
    #[test]
    fn only_an_edge_long_against_its_bands_is_cut_finer() {
        for (long, reach, want) in [
            (65.33, 0.0846, 1024),
            (4.71, 0.041, MAX_PIECES),
            (0.36, 0.107, MAX_PIECES),
            (512.0, 1.0, MAX_PIECES),
            (513.0, 1.0, 1024),
            (1025.0, 1.0, MAX_FINER),
            (1e6, 1.0, MAX_FINER),
        ] {
            let line = scx_curve::Line::new(scx_num::vector3d::Point3::ORIGIN, Vec3::X);
            let line = Curve::Line(line.unwrap_or_else(|_| unreachable!()));
            assert_eq!(
                finest_long(&line, (0.0, long), reach),
                want,
                "{long} {reach}"
            );
        }
    }

    /// The search for a cut whose runs are held (row `PF6275`), each cut's band its levels at
    /// the two ends, the sizing 10 units and a cut 20. It stops at the first cut held at both
    /// ends, and spends the edge's share only: where that runs out in the sizing or in a cut, the
    /// band it began from stands, the shortage is told and the pair keeps the rest.
    #[test]
    fn the_first_held_cut_is_taken_on_the_edges_share() {
        let go = |share: u64, want: [u32; 2]| {
            let (mut finer, mut budget) = (Finer::of(share), Budget::new(1_000));
            let got = first_held(
                &[0, 1],
                [Some((6, 0, 1.0)), Some((6, 1, 1.0))],
                &mut finer,
                &mut budget,
                |band: &[u32; 2], end, b| {
                    let _ = b.charge(10);
                    band[end] >= want[end]
                },
                |_, _| 4,
                |g, b| {
                    b.charge(20).ok()?;
                    Some(g.map(|g| g.map_or(0, |(_, m, _)| m)))
                },
            );
            (got, finer.short, budget.used())
        };
        // Held as it is, one end two finer, both, and past the most levels.
        assert_eq!(go(500, [0, 1]), (None, false, 20));
        assert_eq!(go(500, [2, 1]), (Some([2, 1]), false, 100));
        assert_eq!(go(500, [1, 2]), (Some([1, 2]), false, 60));
        assert_eq!(go(500, [5, 1]), (None, false, 170));
        // The share spent in the first sizing, in the second end's, in the first cut and in the
        // sizing after it; at just what the search asks for, it is enough.
        for share in [0, 5, 15, 35, 45] {
            assert_eq!(go(share, [1, 2]), (None, true, share), "{share}");
        }
        assert_eq!(go(60, [1, 2]), (Some([1, 2]), false, 60));
    }

    #[test]
    fn a_run_is_graded_only_as_far_as_the_finest_even_count_reaches() {
        // 9.4 mm at one of eight pieces into a 0.26 mm ball (the six-thick shell's flare):
        // cut finer until within half the ball, 9.4 / 64 = 0.147 > 0.13, 9.4 / 128 = 0.073.
        assert_eq!(MAX_FINER, 2048);
        assert_eq!(levels(9.4, 0.26, 8, 1, 0), Some(7));
        // Within half the ball already: no finer cut.
        assert_eq!(levels(0.1, 0.26, 8, 1, 0), Some(0));
        // One of 1024 pieces may be cut in two at most (2048 even pieces).
        assert_eq!(levels(0.156, 0.143, 1024, 1, 0), None);
        assert_eq!(levels(0.07, 0.143, 1024, 1, 0), Some(0));
        // A ball reading nowhere is never reached.
        assert_eq!(levels(0.018, 0.0, 8, 1, 0), None);
        // An elbow round vanishing at its tangent point (row PF2295): a 1.04 mm run of three
        // of 128 pieces into the 1 mm round's sqrt(2e-5) = 0.0045 mm: 1.04 / 512 = 0.0020
        // is within half, past the five levels three of 128 may take (48 of 2048), within
        // the vanishing end's six more.
        let w = (2.0e-5_f64).sqrt();
        assert_eq!(levels(1.044, w, 128, 3, 0), None);
        assert_eq!(levels(1.044, w, 128, 3, VANISH_LEVELS), Some(9));
        // A rail ending 7.4e-5 from the seam vertex of the face it runs on (row PF2931): its
        // ball cut to that, the run brought within half of it, 3.7e-5, from 0.49 mm at one of
        // 16 pieces: 0.49 / 2^15 = 1.5e-5 is within half of that, past the seven levels one
        // of 16 may take and the vanishing end's six more, within the capped end's sixteen.
        let w = 0.5 * 7.41e-5;
        assert_eq!(levels(0.4918, w, 16, 1, VANISH_LEVELS), None);
        assert_eq!(levels(0.4918, w, 16, 1, CAPPED_LEVELS), Some(15));
    }

    /// A ball cut by a plane (testkit `cut_sphere`): the crease along the cut runs through the
    /// sphere's uv box, on a surface closed in `u`, and through the disc's. Each face gets a
    /// tube along it, the sphere's proved on its periodic cover (row PF1541; before, a crease
    /// and a closed surface had no tube, and the pair was asked whole).
    #[test]
    fn a_crease_on_a_closed_surface_is_banded_by_tubes() {
        use scx_testkit::bodies::made;
        let doc = scx_brep::Document::default();
        let frame = scx_num::frame::Frame::new(
            scx_num::vector3d::Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| unreachable!());
        let made = made::cut_sphere(
            &frame,
            scx_num::units::Length::from_mm(10.0),
            scx_num::units::Length::from_mm(6.0),
            &doc,
        )
        .unwrap_or_else(|_| unreachable!());
        let body = &made.body;
        let faces = [made.faces.sphere, made.faces.disc]
            .map(|f| body.face(f).unwrap_or_else(|| unreachable!()));
        let surfaces = faces.map(Face::surface);
        let boxes = faces.map(|f| f.uv_box().unwrap_or_else(|| unreachable!()));
        assert!(surfaces[0].domain().u.period().is_some());
        let shared: Vec<EdgeId> = faces[0]
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| u.edge().id())
            .filter(|&e| {
                faces[1]
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .any(|u| u.edge().id() == e)
            })
            .collect();
        let [e] = shared[..] else { unreachable!() };
        let bounds = faces.map(|f| super::super::bounds(f).unwrap_or_else(|| unreachable!()));
        let mut budget = Budget::unlimited();
        let strips = banded(
            body,
            faces,
            surfaces,
            boxes,
            [&[], &[]],
            [&bounds[0], &bounds[1]],
            &[e],
            [0, 1].map(|k| axis_speeds(surfaces[k], boxes[k])),
            [0.0, 0.0],
            false,
            1e-5,
            None,
            &mut KeptBoxes::default(),
            Lifts::SEARCHED,
            &mut budget,
            &Stop::new(),
        )
        .bands;
        assert!(
            matches!(strips[..], [(_, [Strip::Tube(..), Strip::Tube(..)])]),
            "{strips:?}"
        );
    }

    /// Row PF5267 (module doc, "Runs the corner covers"): a frustum from radius 10 at its base
    /// to `10 - h` at height `h` (its wall 45 degrees off the base). The crease is the base
    /// rim, between the wall and the bottom cap, whose tube on the cap drops a run at each end
    /// where the seam ruling comes in at the rim's vertex; the top rim, about `h` away, cuts
    /// the corner's ball to about `h`.
    fn frustum_crease(h: f64, budget: &mut Budget) -> (Option<[Strip; 2]>, f64, bool) {
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let doc = scx_brep::Document::default();
        let made = made::cone(
            &scx_num::frame::Frame::WORLD,
            [Length::from_mm(10.0), Length::from_mm(10.0 - h)],
            Length::from_mm(h),
            &doc,
        )
        .unwrap_or_else(|_| unreachable!());
        let body = &made.body;
        let faces = [
            made.faces.wall,
            made.faces.bottom.unwrap_or_else(|| unreachable!()),
        ]
        .map(|f| body.face(f).unwrap_or_else(|| unreachable!()));
        let surfaces = faces.map(Face::surface);
        let boxes = faces.map(|f| f.uv_box().unwrap_or_else(|| unreachable!()));
        let shared: Vec<EdgeId> = faces[0]
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| u.edge().id())
            .filter(|&e| {
                faces[1]
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .any(|u| u.edge().id() == e)
            })
            .collect();
        let [e] = shared[..] else { unreachable!() };
        let bounds = faces.map(|f| super::super::bounds(f).unwrap_or_else(|| unreachable!()));
        let allowed = 1e-5;
        let Banded { bands, short, .. } = banded(
            body,
            faces,
            surfaces,
            boxes,
            [&[], &[]],
            [&bounds[0], &bounds[1]],
            &[e],
            [0, 1].map(|k| axis_speeds(surfaces[k], boxes[k])),
            [0.0, 0.0],
            false,
            allowed,
            None,
            &mut KeptBoxes::default(),
            Lifts::SEARCHED,
            budget,
            &Stop::new(),
        );
        let band = bands.into_iter().next().map(|(_, b)| b);
        // The farthest a run may reach at the edge's ends: half the widest ball there.
        let edge = body.edge(e).unwrap_or_else(|| unreachable!());
        let bar = [edge.start().id(), edge.end().id()]
            .map(|v| {
                super::super::corner::widest(
                    body,
                    faces,
                    surfaces,
                    [&bounds[0], &bounds[1]],
                    v,
                    allowed,
                    1.0,
                )
                .map_or(f64::INFINITY, |w| 0.5 * w.r)
            })
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        (band, bar, short)
    }

    /// The longest run a band drops at either end of its edge.
    fn longest_run(band: &[Strip; 2]) -> f64 {
        band.iter().flat_map(Strip::dropped).fold(0.0, f64::max)
    }

    /// Row PF5267: a crease's tubes whose corner balls reach far are taken at the first count
    /// that brings every dropped run within half the ball (a frustum 5 mm high, the ball
    /// about as wide); where the top rim cuts the ball to about 0.01 mm, no count up to
    /// `MAX_PIECES` brings the runs within, and the finer counts searched for one spend only
    /// the edge's share: with three quarters of what the whole search spends, the band is
    /// still proved, at a coarser count, and the budget does not run out. Row PF5823: the
    /// finest count's runs are then graded toward the rim, which brings them within (0.0019
    /// against a bar of 0.0071). The graded proof is charged to the same share (t2 1218zzGH),
    /// and either way the share runs out the band the counts proved is kept, with the reserve
    /// for the asks after it: at a limit of 2,301 the counts run out at 128 pieces (run 0.49,
    /// 1,422 spent), at 13,000 they reach 512 and the graded proof runs out (run 0.12, 6,772
    /// spent); a run cut short of the finest is strictly longer.
    #[test]
    fn a_creases_runs_are_brought_within_its_corner_ball_on_the_edges_share() {
        let mut wide = Budget::unlimited();
        let (band, bar, _) = frustum_crease(5.0, &mut wide);
        let band = band.unwrap_or_else(|| panic!("the 5 mm frustum's rim is banded"));
        assert!(
            band.iter().any(|s| matches!(s, Strip::Tube(..))),
            "{band:?}"
        );
        assert!(bar.is_finite() && bar > 0.5, "{bar}");
        assert!(
            longest_run(&band) <= bar,
            "{} past {bar}",
            longest_run(&band)
        );

        let mut whole = Budget::unlimited();
        let (band, bar, _) = frustum_crease(0.01, &mut whole);
        let band = band.unwrap_or_else(|| panic!("the 0.01 mm frustum's rim is banded"));
        let finest = longest_run(&band);
        assert!(bar < 0.05 && finest <= bar, "{finest} past {bar}");
        let mut runs = Vec::new();
        for limit in [2_301, 13_000, whole.used() * 3 / 4] {
            let mut part = Budget::new(limit);
            let (coarse, ..) = frustum_crease(0.01, &mut part);
            let coarse = coarse.unwrap_or_else(|| panic!("banded on the edge's share at {limit}"));
            // The reserve: at least a third of the limit is left for the asks after the band.
            assert!(
                part.remaining() >= limit / 3,
                "{} of {limit} spent",
                part.used()
            );
            let run = longest_run(&coarse);
            assert!(run > finest, "{run} at {limit}, {finest} unlimited");
            runs.push(run);
        }
        // The counts' exit (128 pieces) leaves a longer run than the graded proof's (512).
        assert!(runs[0] > runs[1], "{runs:?}");
    }

    /// Row PF6377: the finer counts at a frustum's rim spend no more than the first count left
    /// of the pair's budget, though the edge's share is more than that: from the least limit
    /// that proves the first band to twice it, where the share (half the limit) is more than
    /// what is left, the band stands, the budget is not run past, and the finer proof lost to
    /// it is told. With budget to spare the counts end at their own ceiling, which is not told
    /// as a shortage.
    #[test]
    fn the_finer_counts_spend_no_more_than_the_first_left() {
        let at = |limit| {
            let mut budget = Budget::new(limit);
            let (band, _, short) = frustum_crease(0.01, &mut budget);
            (band.is_some(), short, budget.used())
        };
        // The least limit at which the first count proves its band.
        let (mut low, mut first) = (0, 2_301);
        assert!(!at(low).0 && at(first).0);
        while first - low > 1 {
            let mid = low.midpoint(first);
            if at(mid).0 {
                first = mid;
            } else {
                low = mid;
            }
        }
        // The first count itself run out: no band, and a charge failed on the pair's budget.
        let (banded, _, used) = at(first - 1);
        assert!(!banded && used > first - 1, "{used} of {}", first - 1);
        for k in 0..8 {
            let limit = first + k * first / 8;
            let left = limit - first;
            assert!(left < limit / 2);
            let (banded, short, used) = at(limit);
            assert!(banded && short, "{limit}: {banded} {short}");
            assert!(used <= limit, "{used} of {limit}");
        }
        let (banded, short, used) = at(1 << 40);
        assert!(banded && !short && used < 1 << 40, "{banded} {short}");
    }

    /// Row PF2396: a pair refused at its first ask whatever its bands (a procedural face
    /// with no exact net) proves none where the first face's box as asked runs past the
    /// far side of its side band: that part is asked whatever stretch the proof cuts the band
    /// to, so the pair is refused as it would be without bands. Two faces of a 10 mm block at
    /// their crease: the bands are proved when the pair is not refused, none is proved (and
    /// less budget spent) when it is, and they are proved as before where the box as asked
    /// lies within the band and the proof might leave nothing to ask.
    #[test]
    fn a_pair_refused_whatever_its_bands_proves_none_past_its_side_bands() {
        use scx_num::units::Length;
        use scx_testkit::bodies::made;
        let doc = scx_brep::Document::default();
        let frame = scx_num::frame::Frame::new(
            scx_num::vector3d::Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| unreachable!());
        let made = made::block(&frame, [Length::from_mm(10.0); 3], &doc)
            .unwrap_or_else(|_| unreachable!());
        let body = &made.body;
        let faces = [made.faces.bottom, made.faces.sides[0]]
            .map(|f| body.face(f).unwrap_or_else(|| unreachable!()));
        let surfaces = faces.map(Face::surface);
        let boxes = faces.map(|f| f.uv_box().unwrap_or_else(|| unreachable!()));
        let shared: Vec<EdgeId> = faces[0]
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| u.edge().id())
            .filter(|&e| {
                faces[1]
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .any(|u| u.edge().id() == e)
            })
            .collect();
        assert_eq!(shared.len(), 1);
        let bounds = faces.map(|f| super::super::bounds(f).unwrap_or_else(|| unreachable!()));
        let bands = |refused: Option<Extent2d>| {
            let mut budget = Budget::unlimited();
            let found = banded(
                body,
                faces,
                surfaces,
                boxes,
                [&[], &[]],
                [&bounds[0], &bounds[1]],
                &shared,
                [0, 1].map(|k| axis_speeds(surfaces[k], boxes[k])),
                [0.0, 0.0],
                false,
                1e-5,
                refused,
                &mut KeptBoxes::default(),
                Lifts::SEARCHED,
                &mut budget,
                &Stop::new(),
            )
            .bands;
            (found, budget.used())
        };
        let (proved, spent) = bands(None);
        let [(_, [Strip::Side(band, _), Strip::Side(..)])] = proved[..] else {
            panic!("{proved:?}")
        };
        let (none, less) = bands(Some(boxes[0]));
        assert!(none.is_empty(), "{none:?}");
        assert!(less < spent, "{less} {spent}");
        // The box as asked within the band: its past part is empty, so the bands are proved.
        let inside = band.within(boxes[0]).unwrap_or_else(|| unreachable!());
        assert!(band.past(inside).is_none());
        let (again, same) = bands(Some(inside));
        assert_eq!(format!("{again:?}"), format!("{proved:?}"));
        assert_eq!(same, spent);
    }

    /// The bands' sides bound a smooth joint and a crease to the slack `e` (a smooth joint to
    /// `e` itself, the determinant there being zero), and give nothing at a fold.
    #[test]
    fn the_bands_sides_bound_a_smooth_joint_and_not_a_fold() {
        let v = |x: f64, y: f64, z: f64| Vec3::new(Ivl::from(x), Ivl::from(y), Ivl::from(z));
        let tau = v(0.0, 2.0, 0.0);
        let e = 1e-7;
        let (x, minus_x, z) = (v(1.0, 0.0, 0.0), v(-1.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
        assert_eq!(tau.dot(x.cross(minus_x)).mig(), 0.0);
        let sides = |tau, alpha, beta| {
            sided(tau, alpha, beta, e, 0.5)
                .and_then(|t| reach_of(&t))
                .unwrap_or_else(|| unreachable!())
        };
        let (a, b) = sides(tau, x, minus_x);
        assert!(a <= e * (1.0 + 1e-12) && b <= e * (1.0 + 1e-12), "{a} {b}");
        let (a, b) = sides(tau, x, z);
        let root2 = 2f64.sqrt() * (1.0 + 1e-12);
        assert!(a <= root2 * e && b <= root2 * e, "{a} {b}");
        assert!(sided(tau, x, x, e, 0.5).is_none());
        // Along the edge the tangent turns: the spread in `t` no longer bounds alone.
        let turned = Vec3::new(
            Ivl::from(-0.1).hull(Ivl::from(0.1)),
            Ivl::from(2.0),
            Ivl::from(0.0),
        );
        let (a, _) = sides(turned, x, minus_x);
        assert!(a < 1e-6, "{a}");
    }

    /// At a smooth joint the bands' sides bound the two depths together (module doc, "Both
    /// sides at once"): `s + s' <= e` for unit partials, so no point lies more than `e / 2`
    /// into both bands at once, though either alone may reach `e`.
    #[test]
    fn a_smooth_joint_s_sides_tie_the_two_depths_together() {
        let v = |x: f64, y: f64, z: f64| Vec3::new(Ivl::from(x), Ivl::from(y), Ivl::from(z));
        let (tau, x, minus_x) = (v(0.0, 2.0, 0.0), v(1.0, 0.0, 0.0), v(-1.0, 0.0, 0.0));
        let e = 1e-7;
        let ties = sided(tau, x, minus_x, e, 0.5).unwrap_or_else(|| unreachable!());
        let (a, b) = reach_of(&ties).unwrap_or_else(|| unreachable!());
        assert!(a >= 0.999 * e && b >= 0.999 * e, "{a} {b}");
        assert!(ties.iter().any(|t| t.parts((0.51 * e, 0.51 * e))));
        assert!(ties.iter().all(|t| !t.parts((0.49 * e, 0.49 * e))));
        assert!(ties.iter().all(|t| !t.parts((0.98 * e, 0.0))));
    }

    /// The edge's plane bounds two bands running into its two sides to the slack and the
    /// plane's deviation however far the edge's tangent turns between the pieces (the bands'
    /// sides give a bound of the spread in `t` there), and gives nothing where a band's
    /// direction is not proved off the plane or both run into one side.
    #[test]
    fn the_edge_s_plane_bounds_bands_either_side_of_it() {
        let span = |a: f64, b: f64| Ivl::from(a).hull(Ivl::from(b));
        let one = |x: f64| Ivl::from(x);
        let pl = PlaneOf {
            origin: scx_num::vector3d::Point3::ORIGIN,
            normal: Vec3::new(0.0, 0.0, 1.0)
                .normalized()
                .unwrap_or_else(|| unreachable!()),
            deviation: 1e-13,
        };
        let e = 1e-7;
        // a half turn of the edge's tangent between the pieces, the bands within about six
        // degrees of the plane
        let tau = Vec3::new(span(-1.0, 1.0), span(0.0, 1.0), one(0.0));
        let alpha = Vec3::new(span(0.9, 1.1), span(-0.1, 0.1), one(0.1));
        let beta = Vec3::new(span(-1.1, -0.9), span(-0.1, 0.1), one(-0.1));
        let (a, b) = sided(tau, alpha, beta, e, 0.5)
            .and_then(|t| reach_of(&t))
            .unwrap_or_else(|| unreachable!());
        assert!(a.min(b) > 0.1, "{a} {b}");
        let (a, b) = planar(&pl, alpha, beta, e)
            .unwrap_or_else(|| unreachable!())
            .reach();
        let want = (e + 2e-13) / 0.1 * (1.0 + 1e-12);
        assert!(a <= want && b <= want, "{a} {b} {want}");
        // the other way round: both read off the plane's other side
        let (a, b) = planar(&pl, beta, alpha, e)
            .unwrap_or_else(|| unreachable!())
            .reach();
        assert!(a <= want && b <= want, "{a} {b} {want}");
        let across = Vec3::new(span(0.9, 1.1), one(0.0), span(-0.1, 0.1));
        assert!(planar(&pl, across, beta, e).is_none());
        assert!(planar(&pl, alpha, alpha, e).is_none());
    }

    /// The band and the rest of a box meet at the band's far side, to the bit, on either side.
    #[test]
    fn a_band_and_the_rest_meet_at_its_far_side() {
        let bx = Extent2d::from_bounds(0.0, 1.0, 2.0, 3.0).unwrap_or_else(|| unreachable!());
        for (across, high, side) in [
            (0, false, 0.0),
            (0, true, 2.0),
            (1, false, 1.0),
            (1, true, 3.0),
        ] {
            let band = Band {
                across,
                high,
                side,
                width: 0.1,
                along: None,
            };
            let beyond = band.beyond(bx);
            let ([a], Some(b), Some(w)) = (beyond.as_slice(), band.within(bx), band.whole(bx))
            else {
                panic!("{across} {high}");
            };
            let span = |e: Extent2d| band.across_of(e);
            let (rest, near, all) = (span(*a), span(b), span(w));
            assert_eq!(all, near);
            if high {
                assert_eq!((rest.1, near.0, near.1), (near.0, band.far(), side));
            } else {
                assert_eq!((rest.0, near.1, near.0), (near.1, band.far(), side));
            }
            let whole = span(bx);
            assert_eq!((rest.0.min(near.0), rest.1.max(near.1)), whole);
        }
    }

    /// A tube's boxes (row PF1603), overlapping as laid, are asked disjoint: the band's
    /// parts and the rest of the box tile the box, with no area twice.
    /// A dropped run's box at a smooth joint takes the kept tube's box at its end (row
    /// PF2493: `named_size_round_4_5`'s strip between the corner hole and the kept tube); at
    /// a crease, or with either missing, it is the run's pcurve alone.
    #[test]
    fn a_smooth_joints_dropped_run_holds_the_tubes_width_at_its_end() {
        let b = |x0: f64, y0: f64, x1: f64, y1: f64| Extent2d::from_bounds(x0, y0, x1, y1);
        let run = b(0.0437, 0.25, 0.0451, 0.267);
        let end = b(0.0396, 0.267, 0.0492, 0.27);
        assert_eq!(run_with_end(run, end, true), b(0.0396, 0.25, 0.0492, 0.27));
        assert_eq!(run_with_end(run, end, false), run);
        assert_eq!(run_with_end(run, None, true), run);
        assert_eq!(run_with_end(None, end, true), None);
    }

    #[test]
    fn a_tube_and_the_rest_tile_the_box() {
        let b = |x0, y0, x1, y1| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
        };
        let area = |e: &Extent2d| e.x_length() * e.y_length();
        let bx = b(0.0, 0.0, 4.0, 4.0);
        // Two boxes along a diagonal, overlapping, the second partly outside `bx`.
        let laid = [b(1.0, 1.0, 2.0, 2.0), b(1.5, 1.5, 4.5, 3.0)];
        let disjoint = laid.iter().fold(Vec::<Extent2d>::new(), |done, &x| {
            let fresh = done.iter().fold(vec![x], |left, &d| {
                left.into_iter()
                    .flat_map(|y| super::super::corner::less(y, d))
                    .collect()
            });
            done.into_iter().chain(fresh).collect()
        });
        let tube = Strip::Tube(disjoint, [0.0; 2], [None; 2]);
        let (inside, rest) = (
            tube.within(bx),
            beyond_all(core::iter::once((&tube, [].as_slice())), bx),
        );
        let total: f64 = inside.iter().chain(&rest).map(area).sum();
        assert!((total - area(&bx)).abs() < 1e-12, "{total}");
        let all: Vec<_> = inside.iter().chain(&rest).collect();
        for (i, x) in all.iter().enumerate() {
            for y in &all[i + 1..] {
                assert!(
                    x.intersect(**y).is_none_or(|z| area(&z) == 0.0),
                    "{x:?} {y:?}"
                );
            }
        }
    }

    /// A tube whose pcurve runs on past the seam (row PF6147) covers the strip where the one
    /// turn asked holds it: below the turn, above it, and across either end; on an open
    /// direction it stays. What is inside and what is left tile the box.
    #[test]
    fn a_tube_past_the_seam_is_read_in_the_turn_asked() {
        let b = |x0, y0, x1, y1| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
        };
        let area = |e: &Extent2d| e.x_length() * e.y_length();
        let turn = |p: f64| ParamDomain::periodic(p, 0.0).unwrap_or_else(|| unreachable!());
        let open = ParamDomain::Bounded(Extent1d::new(0.0, 5.0).unwrap_or_else(|| unreachable!()));
        let (round, flat) = (UvDomain::new(turn(8.0), open), UvDomain::new(open, open));
        let bx = b(0.0, 0.0, 8.0, 5.0);
        for (laid, want) in [
            (b(-2.0, 1.0, -1.0, 3.0), vec![b(6.0, 1.0, 7.0, 3.0)]),
            (b(9.0, 1.0, 10.0, 3.0), vec![b(1.0, 1.0, 2.0, 3.0)]),
            (
                b(-1.0, 1.0, 2.0, 3.0),
                vec![b(0.0, 1.0, 2.0, 3.0), b(7.0, 1.0, 8.0, 3.0)],
            ),
            (b(3.0, 1.0, 4.0, 3.0), vec![b(3.0, 1.0, 4.0, 3.0)]),
        ] {
            let tube = || Strip::Tube(vec![laid], [0.0; 2], [None; 2]);
            let moved = tube().turned_into(round, bx);
            let inside = moved.within(bx);
            assert_eq!(inside, want, "{laid:?}");
            let rest = beyond_all(core::iter::once((&moved, [].as_slice())), bx);
            let total: f64 = inside.iter().chain(&rest).map(area).sum();
            assert!((total - area(&bx)).abs() < 1e-12, "{laid:?}: {total}");
            let stays = tube().turned_into(flat, bx).within(bx);
            assert_eq!(stays, tube().within(bx), "{laid:?}");
        }
    }

    /// Row PF6147: a copy holds only points of the tube moved by the exact period. The lower side
    /// `-1/4 + 2^-55` one turn on is no double and rounds to 3/4, a place the tube does not
    /// reach; so do sides on either axis, up and down. Two boxes that share such a side leave
    /// no strip between their copies, and a tube two turns out has none.
    #[test]
    fn a_tube_moved_a_turn_holds_only_what_was_proved() {
        let b = |x0, y0, x1, y1| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
        };
        let turn = ParamDomain::periodic(1.0, 0.0).unwrap_or_else(|| unreachable!());
        let round = UvDomain::new(turn, turn);
        let bx = b(0.0, 0.0, 1.0, 1.0);
        let copies = |own: &[Extent2d]| {
            let tube = Strip::Tube(own.to_vec(), [0.0; 2], [None; 2]);
            tube.turned_into(round, bx).within(bx)
        };
        // whether `x` less the exact period is in `lo..hi`: the sum's remainder decides a tie
        let held = |x: f64, lo: f64, hi: f64| {
            [-1.0, 0.0, 1.0].into_iter().any(|by| {
                let (s, e) = eft::two_sum(x, by);
                (s > lo || (s == lo && e >= 0.0)) && (s < hi || (s == hi && e <= 0.0))
            })
        };
        let tiny = 0.125 * f64::EPSILON;
        for shift in [tiny, -tiny, 3.0 * tiny] {
            for (lo, hi) in [(-0.25 + shift, -0.125 + shift), (-0.125 + shift, 0.25)] {
                for along_v in [false, true] {
                    let own = if along_v {
                        b(0.25, lo, 0.5, hi)
                    } else {
                        b(lo, 0.25, hi, 0.5)
                    };
                    let got = copies(&[own]);
                    assert!(!got.is_empty(), "{own:?}");
                    for c in got {
                        let sides = if along_v {
                            [c.y_min(), c.y_max()]
                        } else {
                            [c.x_min(), c.x_max()]
                        };
                        assert!(sides.iter().all(|x| held(*x, lo, hi)), "{own:?}: {c:?}");
                    }
                }
            }
        }
        assert_eq!(
            copies(&[b(-0.25 + tiny, 0.25, -0.125, 0.5)]),
            [b(0.75_f64.next_up(), 0.25, 0.875, 0.5)]
        );
        let shared = -0.25 + tiny;
        let two = copies(&[b(-0.5, 0.25, shared, 0.5), b(shared, 0.25, -0.125, 0.5)]);
        let left = super::super::corner::less_all(b(0.5, 0.25, 0.875, 0.5), &two);
        assert!(left.is_empty(), "{left:?}");
        assert!(copies(&[b(-1.75, 0.25, -1.5, 0.5)]).is_empty());
    }

    /// Row PF7435: on a window of 1.25 turns asked over its first turn, a band past that turn's end
    /// comes back a turn over, and one within it does not; nor does any on a window of one turn.
    /// A side whose move rounds is taken inside. On a window from -0.51 turns about half of the
    /// sides do.
    #[test]
    fn a_band_past_the_turn_asked_is_taken_a_turn_over() {
        let b = |x0, y0, x1, y1| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
        };
        let tube = |x| Strip::Tube(vec![x], [0.0; 2], [None; 2]);
        let (window, asked) = (b(0.5, 0.0, 1.75, 1.0), b(0.5, 0.0, 1.5, 1.0));
        let turn = [Some(1.0), Some(1.0)];
        let past = tube(b(1.375, 0.25, 1.625, 0.5));
        assert_eq!(past.laps(window, asked, turn), [b(0.5, 0.25, 0.625, 0.5)]);
        assert!(past.laps(window, asked, [None, Some(1.0)]).is_empty());
        assert!(past.laps(asked, asked, turn).is_empty());
        let within = tube(b(0.875, 0.25, 1.125, 0.5));
        assert!(within.laps(window, asked, turn).is_empty());
        // no copy holds a point its box does not, though many of these sides round
        let (window, asked) = (b(-0.51, 0.0, 0.51, 1.0), b(-0.51, 0.0, 0.49, 1.0));
        let mut rounded = 0;
        for i in 0..64 {
            let x = 0.4901 + 1e-4 * f64::from(i);
            let own = b(x, 0.25, x + 1e-3, 0.5);
            let got = tube(own).laps(window, asked, turn);
            let [copy] = got.as_slice() else {
                panic!("{got:?}")
            };
            let (low, off_low) = eft::two_sum(own.x_min(), -1.0);
            let (high, off_high) = eft::two_sum(own.x_max(), -1.0);
            rounded += usize::from(off_low != 0.0) + usize::from(off_high != 0.0);
            // (each side against the exact sum: its double and what that leaves out)
            assert!(copy.x_min() - low >= off_low && copy.x_max() - high <= off_high);
            assert!(copy.x_min() - low <= 2.0 * f64::EPSILON);
            assert!(high - copy.x_max() <= 2.0 * f64::EPSILON);
            assert_eq!((copy.y_min(), copy.y_max()), (0.25, 0.5));

            // two pieces of one tube that share a side: no strip is left open between their
            // copies, and what is left of the window is two boxes, one beside each
            let next = b(x + 1e-3, 0.3, x + 2e-3, 0.6);
            let pieces = Strip::Tube(vec![own, next], [0.0; 2], [None; 2]);
            let copies = pieces.laps(window, asked, turn);
            let across = b(-0.510_37, 0.35, -0.499_97, 0.45);
            let open = super::super::corner::less_all(across, &copies);
            assert!(
                open.iter().all(|o| o.x_length() > 1e-6),
                "{open:?} beside {copies:?}"
            );
        }
        assert!(rounded > 32, "{rounded}");
    }

    /// Row PF7435: one period is moved exactly or inward, and no multiple of it is moved at all.
    /// For `p = 1 + e`, `e = 2^-52`, three periods are `3 + 3e`, which rounds to `3 + 4e`: a side
    /// there lies at `e` three turns back, and the rounded product would put it at 0, a place the
    /// box does not reach, with nothing left over in the sum to show it.
    #[test]
    fn a_band_is_taken_over_by_one_exact_period_only() {
        let b = |x0, y0, x1, y1| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
        };
        let e = f64::EPSILON;
        let p = 1.0 + e;
        let turn = [Some(p), None];
        let side = 3.0 * p;
        assert_eq!(
            (side - 3.0, eft::two_sum(side, -side)),
            (4.0 * e, (0.0, 0.0))
        );
        let far = b(side, 0.25, 3.25, 0.5);
        let asked = b(0.0, 0.0, p, 1.0);
        assert!(laps(&[far], b(0.0, 0.0, 3.5, 1.0), asked, turn).is_empty());
        // one turn: 1 + e + 2^-54 is no double, so a lower side there goes up and an upper side down
        let quarter = 0.25 * e;
        assert_eq!(
            turned_inside(b(quarter, 0.0, 0.5, 1.0), 0, p, Turn::On),
            Some(b(1.0 + 2.0 * e, 0.0, 1.5 + e, 1.0))
        );
        assert_eq!(
            turned_inside(b(-0.5, 0.0, quarter, 1.0), 0, p, Turn::On),
            Some(b(0.5 + e, 0.0, p, 1.0))
        );
        assert_eq!(
            turned_inside(b(0.0, side, 1.0, 3.25), 1, p, Turn::Back),
            Some(b(0.0, 2.0 + 4.0 * e, 1.0, 2.25 - 2.0 * e))
        );
        // a side with nothing inside it
        assert_eq!(
            turned_inside(b(quarter, 0.0, quarter, 1.0), 0, p, Turn::On),
            None
        );
    }

    /// Row PF7435: a window longer than two periods gets no copies, however long it is, and too
    /// many boxes get none; two periods and [`MOST_TURNED`] boxes still do.
    #[test]
    fn an_oversized_window_gets_no_copies() {
        let b = |x0, y0, x1, y1| {
            Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
        };
        let asked = b(0.0, 0.0, 1.0, 1.0);
        let own = b(1.25, 0.25, 1.5, 0.5);
        let turn = [Some(1.0), None];
        let copies = |n: usize, length: f64| {
            laps(&vec![own; n], b(0.0, 0.0, length, 1.0), asked, turn).len()
        };
        assert_eq!(copies(1, 2.0), 1);
        for length in [2.0_f64.next_up(), 1e6, 1e16, 1e300] {
            assert_eq!(copies(1, length), 0, "{length}");
            let tube = Strip::Tube(vec![own], [0.0; 2], [None; 2]);
            assert!(tube.laps(b(0.0, 0.0, length, 1.0), asked, turn).is_empty());
        }
        assert_eq!(copies(MOST_TURNED, 2.0), MOST_TURNED);
        assert_eq!(copies(MOST_TURNED + 1, 2.0), 0);
    }

    /// A band cut to the edge's stretch (row PF1503): the band, the rest past its far side and
    /// the box's strip past the stretch's end tile the box.
    #[test]
    fn a_band_cut_to_the_edges_stretch_and_the_rest_tile_the_box() {
        let bx = Extent2d::from_bounds(0.0, 0.0, 2.0, 9.0).unwrap_or_else(|| unreachable!());
        let band = Band {
            across: 0,
            high: true,
            side: 2.0,
            width: 0.5,
            along: Some((1.0, 9.0)),
        };
        let sides = |e: &Extent2d| (e.x_min(), e.y_min(), e.x_max(), e.y_max());
        let w = band.whole(bx).unwrap_or_else(|| unreachable!());
        assert_eq!(sides(&w), (1.5, 1.0, 2.0, 9.0));
        assert_eq!(band.within(bx).map(|e| sides(&e)), Some(sides(&w)));
        let rest: Vec<_> = band.beyond(bx).iter().map(sides).collect();
        assert_eq!(rest, [(0.0, 0.0, 1.5, 9.0), (1.5, 0.0, 2.0, 1.0)]);
    }

    /// Side bands along an arc of a cylinder's rim that stops short of both ends of the faces'
    /// boxes (row PF2420, rig r36 #9's smooth joints): the band is cut to the edge's stretch,
    /// and the stretch ends at the arc's end images, not at the pieces' enclosures, which
    /// overshoot an end. The cylinder's frame is turned off the coordinate axes (PF2606), so
    /// the circle's box over a piece, its `cos` and `sin` terms taken apart in each
    /// coordinate, holds points off the arc and its chart image runs past the end by more
    /// than a piece's length (the chart's own turn over a box is narrowed to its corners).
    /// The end pieces then carry no slack past the end, so the bands are proved with nothing
    /// dropped; cut at the enclosures, the end pieces' slack kept them past the allowance at
    /// every count. So too where the band comes cut to the whole arc's enclosure, as a short
    /// edge's does: proved at the same count, the same stretch.
    #[test]
    fn a_band_cut_short_of_its_box_stops_at_the_edges_end_images() {
        use scx_curve::{Circle, OnChart};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let allowed = 1e-5;
        let frame = Frame::new(
            scx_num::vector3d::Point3::new(0.0, 0.0, 0.0),
            Vec3::Y,
            Vec3::new(1.0, 0.0, 1.0),
        )
        .unwrap_or_else(|| unreachable!());
        let cylinder = scx_surface::Cylinder::new(frame, Length::from_mm(14.0), Sense::Forward)
            .unwrap_or_else(|_| unreachable!());
        let arcs = cylinder.arcs();
        let surface = Surface::Cylinder(cylinder);
        let surfaces = [surface.clone(), surface];
        let edge = Curve::Circle(
            Circle::new(frame, Length::from_mm(14.0), Sense::Forward)
                .unwrap_or_else(|_| unreachable!()),
        );
        // The edge's pcurve through the cylinder's chart, as the r36 joints' are: its
        // enclosures are the chart's inverse of the circle's, wider than the arc's own.
        let chart = surfaces[0].chart().unwrap_or_else(|| unreachable!());
        let over = Extent1d::new(0.0, 2.5).unwrap_or_else(|| unreachable!());
        let ends = [
            chart.inverse(edge.point(0.0)),
            chart.inverse(edge.point(2.5)),
        ];
        let pcurve = Curve2::OnChart(std::sync::Arc::new(
            OnChart::new(edge.clone(), chart, over, ends).unwrap_or_else(|_| unreachable!()),
        ));
        let span = (0.5, 2.0);
        let (u0, u1) = (arcs.parameter(span.0), arcs.parameter(span.1));
        // The faces' boxes run on past both ends of the arc, by a millimetre or so.
        let (b0, b1) = (arcs.parameter(0.4), arcs.parameter(2.1));
        let whole = pcurve.enclose_over(span.0, span.1).x;
        let side = |k: usize, along: Option<(f64, f64)>| {
            let (lo, hi) = if k == 0 { (-1.0, 0.0) } else { (0.0, 1.0) };
            let bx = Extent2d::from_bounds(b0, lo, b1, hi).unwrap_or_else(|| unreachable!());
            let band = Band {
                across: 1,
                high: k == 0,
                side: 0.0,
                width: 0.05,
                along,
            };
            Side {
                acc: 0.0,
                pad: 0.0,
                ends: (&[], bx),
                kind: Kind::Side {
                    surface: &surfaces[k],
                    pcurve: &pcurve,
                    band,
                    uv: band.whole(bx).unwrap_or_else(|| unreachable!()),
                    off: 0.0,
                    speeds: OnceCell::new(),
                },
            }
        };
        let counts = [FIRST_PIECES, 16, 32, 64, 128, 256, MAX_PIECES];
        // The end piece's enclosure overshoots the end's image by more than the allowance
        // over the speed along, at the finest count too.
        let h = (span.1 - span.0) / f64::from(u32::try_from(MAX_PIECES).unwrap_or(u32::MAX));
        let first = pcurve.enclose_over(span.0, span.0 + h);
        assert!(u0 - first.x.lo > allowed, "{} {u0}", first.x.lo);
        assert!(
            whole.lo < u0 - allowed || whole.hi > u1 + allowed,
            "{whole:?}"
        );
        let mut at = Vec::new();
        for along in [None, Some((whole.lo, whole.hi))] {
            let sides = [side(0, along), side(1, along)];
            let proved_at = counts.into_iter().find_map(|n| {
                match proved(
                    &edge,
                    None,
                    span,
                    false,
                    &sides,
                    Cut::even(n),
                    allowed,
                    false,
                    None,
                    &mut KeptBoxes::default(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                ) {
                    Some(Verdict::Proved(tubes, stretches)) => Some((n, tubes, stretches)),
                    _ => None,
                }
            });
            assert!(proved_at.is_some(), "not proved at any count");
            let (n, tubes, stretches) = proved_at.unwrap_or_else(|| unreachable!());
            assert!(tubes.iter().all(|t| t.1 == [0.0; 2]), "dropped");
            for st in stretches {
                let (lo, hi) = st.unwrap_or_else(|| unreachable!());
                assert!(
                    (lo - u0).abs() < 1e-9 && (hi - u1).abs() < 1e-9,
                    "{lo} {hi} {u0} {u1}"
                );
            }
            at.push(n);
        }
        assert_eq!(at[0], at[1]);
    }

    /// A band cut to a short edge's enclosure ends with the edge where the box runs on past it,
    /// and stays at the box's own side where the edge stops a hair inside that (row PF9284): cut
    /// there too, a strip a hair wide would be asked where the band had covered it.
    #[test]
    fn a_short_edges_band_leaves_no_hair_beside_the_boxs_own_side() {
        use scx_curve::{Circle, Line2};
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_num::vector3d::Point3;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap_or_else(|| unreachable!());
        let r = Length::from_mm(14.0);
        let wall =
            scx_surface::Cylinder::new(frame, r, Sense::Forward).unwrap_or_else(|_| unreachable!());
        let surfaces = [Surface::Cylinder(wall), Surface::Cylinder(wall)];
        let edge =
            Curve::Circle(Circle::new(frame, r, Sense::Forward).unwrap_or_else(|_| unreachable!()));
        let pcurve = Curve2::Line(
            Line2::new(Point2::new(0.0, 0.0), Vec2::new(14.0, 0.0))
                .unwrap_or_else(|_| unreachable!()),
        );
        // The arc from 7 to 28 along the rim; the enclosure a hair wider at both ends, the box a
        // millimetre longer at the low end and closed by the enclosure at the high one.
        let hair = 1e-9;
        let (span, along) = ((0.5, 2.0), (7.0 - hair, 28.0 + hair));
        let mut sides = rim_sides(&surfaces, &pcurve, 0.0);
        for s in &mut sides {
            let bx = Extent2d::from_bounds(6.0, s.ends.1.y_min(), along.1, s.ends.1.y_max())
                .unwrap_or_else(|| unreachable!());
            s.ends.1 = bx;
            if let Kind::Side { band, uv, .. } = &mut s.kind {
                band.along = Some(along);
                *uv = band.whole(bx).unwrap_or_else(|| unreachable!());
            }
        }
        let found = proved(
            &edge,
            None,
            span,
            false,
            &sides,
            Cut::even(64),
            1e-5,
            true,
            None,
            &mut KeptBoxes::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let Some(Verdict::Proved(_, stretches)) = found else {
            panic!("not proved");
        };
        for st in stretches {
            let (lo, hi) = st.unwrap_or_else(|| unreachable!());
            assert!((lo - 7.0).abs() < 1e-3 * hair, "{lo}");
            assert_eq!(hi.to_bits(), along.1.to_bits(), "{hi}");
        }
    }

    /// Two band pieces whose boxes meet but whose images do not (row PF2564): two parallel
    /// planes slanted at 45 degrees, 0.9 mm apart, over the same uv square, their boxes
    /// overlapping at a corner. Cut in halves they are proved apart within a few readings;
    /// planes that cross are never proved apart, and no more readings are taken than allowed.
    #[test]
    fn pieces_whose_boxes_meet_but_whose_images_do_not_are_apart() {
        use scx_num::frame::Frame;
        use scx_num::vector3d::Point3;
        let plane = |at: f64, normal: Vec3| {
            let n = normal
                .normalized()
                .unwrap_or_else(|| unreachable!())
                .as_vec();
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(Point3::new(0.0, 0.0, 0.0) + n * at, n, Vec3::Y)
                    .unwrap_or_else(|| unreachable!()),
            ))
        };
        let slant = Vec3::new(-1.0, 0.0, 1.0);
        let (a, b) = (plane(0.0, slant), plane(0.9, slant));
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| unreachable!());
        let (ba, bb) = (
            a.box_over(uv).unwrap_or_else(|| unreachable!()),
            b.box_over(uv).unwrap_or_else(|| unreachable!()),
        );
        assert!(!ba.are_disjoint(&bb, 0.0), "{ba:?} {bb:?}");
        let mut left = APART_READS;
        assert!(apart(&a, uv, &b, uv, &mut left));
        assert!(left < APART_READS);
        // Crossing planes: no cut separates them, and the readings stop at the limit.
        let c = plane(0.0, Vec3::new(1.0, 0.0, 1.0));
        let mut left = APART_READS;
        assert!(!apart(&a, uv, &c, uv, &mut left));
        assert!(left < 4);
    }

    /// Row PF3424: a pcurve starting 2 ulps before a surface's kink takes the far leg's
    /// tangent once split there. A net of degree 1 in `u` with its knot at `u = 1`, `S_u` 5
    /// before it and 3 after (a sweep's line leg meeting its arc), and a pcurve from 2 ulps
    /// before the knot to 2 further on: the whole tangent hulls both legs' speeds (6 to 10
    /// along `x`), the split one the far leg's alone, the 2 ulps' part within a few ulps of
    /// the kept tangent.
    #[test]
    fn a_pcurve_a_hair_before_a_kink_takes_the_far_legs_tangent_once_split() {
        use scx_num::vector2d::{Point2, Vec2};
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use std::sync::Arc;
        let mut pts = Vec::new();
        for x in [0.0, 5.0, 11.0] {
            for y in [0.0, 1.0] {
                pts.push([x, y, 0.0]);
            }
        }
        let (Ok(ku), Ok(kv)) = (
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 3.0, 3.0]),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]),
        ) else {
            panic!("knots")
        };
        let Ok(net) = Net::new(3, 2, pts) else {
            panic!("the net")
        };
        let Ok(n) = NurbsSurface::new(ku, kv, net, None) else {
            panic!("the surface")
        };
        let s = Surface::Nurbs(Arc::new(n));
        let start = 1.0 - 2.0 * f64::EPSILON;
        let Ok(l) = scx_curve::Line2::new(Point2::new(start, 0.5), Vec2::new(2.0, 0.0)) else {
            panic!("the pcurve")
        };
        let p = Curve2::Line(l);
        let Some(whole) = image_tangent(&s, &p, 0.0, 1.0) else {
            panic!("the whole tangent")
        };
        assert!(whole.x.lo <= 6.0 && whole.x.hi >= 10.0, "{whole:?}");
        let Some((tau, extra, split)) = image_tangent_split(&s, &p, 0.0, 1.0) else {
            panic!("the split tangent")
        };
        assert!(split, "split at the knot");
        assert!(tau.x.lo <= 6.0 && tau.x.hi < 6.0 + 1e-9, "{tau:?}");
        assert!(extra < 1e-14, "{extra}");
        // `S(p(t)) - S(p(t'))` within `extra` (and the points' rounding) of `(t - t') tau`.
        let at = |t: f64| s.point(p.point(t));
        for (t0, t1) in [(0.0, 1e-16), (0.0, 0.5), (0.0, 1.0), (0.25, 1.0)] {
            let d = at(t1) - at(t0);
            let off = (d.x - 6.0 * (t1 - t0)).abs().max(d.y.abs()).max(d.z.abs());
            assert!(
                off <= extra + 64.0 * f64::EPSILON * 11.0,
                "{t0}..{t1}: {off}"
            );
        }
        // No break inside: the whole tangent, not split.
        let Some((_, none, split)) = image_tangent_split(&s, &p, 0.25, 0.75) else {
            panic!("past the knot")
        };
        assert!(!split && none == 0.0);
    }

    /// PF5874 (module doc, "Sharp creases"): the pads' estimate is a right angle's from a
    /// right angle up, and grows by `1 / sin theta` in the link below it. The tilted square's
    /// walls under two turns, padded 1.443e-6 and 1.427e-6, are predicted to leave a band at
    /// their right-angled corners (82 degrees) and none at the 32-degree ones, where the
    /// bands read the definitions.
    #[test]
    fn a_sharp_crease_leaves_the_pads_less_room() {
        let (a, b) = (2.0e-6, 3.0e-6);
        for theta in [core::f64::consts::FRAC_PI_2, 2.0, core::f64::consts::PI] {
            assert_eq!(least_at(a, b, theta), least_of(a, b));
        }
        let at = least_at(a, b, core::f64::consts::FRAC_PI_6);
        assert!((at - (a + 2.0 * (a + b))).abs() <= 1e-18, "{at:e}");
        assert!(least_at(a, b, 1.0) > least_of(a, b));
        let pads = [1.443e-6, 1.427e-6];
        assert!(!pads_leave_no_band(pads, 1e-5, 1.4367));
        assert!(pads_leave_no_band(pads, 1e-5, 0.5635));
        assert!(!pads_leave_no_band([0.0, 0.0], 1e-5, 0.1));
    }

    /// PF5874's estimate is not a bound the nets cannot prove under (review 1218zzIE): two
    /// planar nets along `x` over `[0, 28 pi]`, `a` below `v = 0` (normal `+z`) and `b` above
    /// it (normal `(0, -sin theta, -cos theta)`), leaving the edge `theta` apart, each side's
    /// accuracy twice its pad, eight even pieces, allowance 1e-5. Both pads' [`least_at`] pass
    /// the allowance, so [`pads_leave_no_band`] has the bands read the definitions; yet at 60
    /// degrees the tie between the depths (module doc, "Both sides at once") proves the band
    /// through the edge, and at the walls' 0.5635 the images measured against each other
    /// ([`Images::of`], a link of about 2.87e-6, not the 5.74e-6 assumed) prove it.
    #[test]
    fn a_sharp_creases_pads_estimate_is_not_a_bound_on_the_nets() {
        use scx_num::frame::Frame;
        use scx_num::vector2d::Vec2;
        use scx_num::vector3d::Point3;
        let allowed = 1e-5;
        let length = 28.0 * core::f64::consts::PI;
        let span = (0.0, length);
        let edge = Curve::Line(
            scx_curve::Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X)
                .unwrap_or_else(|_| unreachable!()),
        );
        let pcurve = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0))
                .unwrap_or_else(|_| unreachable!()),
        );
        let boxes = [(-1.0, 0.0), (0.0, 1.0)].map(|(lo, hi)| {
            Extent2d::from_bounds(0.0, lo, length, hi).unwrap_or_else(|| unreachable!())
        });
        let net = |normal: Vec3, bx: &Extent2d| {
            let plane = scx_surface::Plane::new(
                Frame::new(Point3::new(0.0, 0.0, 0.0), normal, Vec3::X)
                    .unwrap_or_else(|| unreachable!()),
            );
            Surface::Nurbs(plane.to_nurbs(bx).unwrap_or_else(|_| unreachable!()).into())
        };
        for (theta, pads, by_edge) in [
            (core::f64::consts::FRAC_PI_3, [1.55e-6, 1.55e-6], true),
            (0.5635, [1.443e-6, 1.427e-6], false),
        ] {
            assert!(pads_leave_no_band(pads, allowed, theta), "{theta}");
            let (s, c) = (fmath::sin(theta), fmath::cos(theta));
            let surfaces = [
                net(Vec3::Z, &boxes[0]),
                net(Vec3::new(0.0, -s, -c), &boxes[1]),
            ];
            let side = |k: usize| {
                let band = Band {
                    across: 1,
                    high: k == 0,
                    side: 0.0,
                    width: 0.05,
                    along: None,
                };
                Side {
                    acc: 2.0 * pads[k],
                    pad: pads[k],
                    ends: (&[], boxes[k]),
                    kind: Kind::Side {
                        surface: &surfaces[k],
                        pcurve: &pcurve,
                        band,
                        uv: band.whole(boxes[k]).unwrap_or_else(|| unreachable!()),
                        off: 0.0,
                        speeds: OnceCell::new(),
                    },
                }
            };
            let sides = [side(0), side(1)];
            let at = |via: Option<&Images<'_>>, budget: &mut Budget| {
                proved(
                    &edge,
                    via,
                    span,
                    false,
                    &sides,
                    Cut::even(8),
                    allowed,
                    false,
                    None,
                    &mut KeptBoxes::default(),
                    budget,
                    &Stop::new(),
                )
                .unwrap_or_else(|| unreachable!())
            };
            let mut budget = Budget::unlimited();
            assert_eq!(
                matches!(at(None, &mut budget), Verdict::Proved(..)),
                by_edge,
                "{theta}"
            );
            let via = Images::of(&sides[0], &sides[1], span, false, allowed, &mut budget)
                .unwrap_or_else(|| unreachable!());
            assert!(
                matches!(at(Some(&via), &mut budget), Verdict::Proved(..)),
                "{theta} {:e}",
                via.gap
            );
        }
    }

    /// Row `PF8080`: a box narrower than asked is joined to the neighbour it touches that grows
    /// the least, along either axis; the boxes still cover every part, and a narrow box that
    /// touches none, or boxes wide enough, stay as they are.
    #[test]
    fn a_sliver_between_two_boxes_is_asked_with_one_of_them() {
        let bx = |x0: f64, y0: f64, x1: f64, y1: f64, turned: bool| {
            if turned {
                Extent2d::from_bounds(y0, x0, y1, x1)
            } else {
                Extent2d::from_bounds(x0, y0, x1, y1)
            }
            .unwrap_or_else(|| unreachable!())
        };
        for turned in [false, true] {
            let parts = vec![
                bx(0.0, 0.0, 1.0, 0.5, turned),
                bx(1.0, 0.0, 1.000_001, 0.9, turned),
                bx(1.000_001, 0.4, 2.0, 0.9, turned),
            ];
            let least = if turned { [0.0, 1e-5] } else { [1e-5, 0.0] };
            let joined = with_slivers_joined(parts.clone(), least);
            assert_eq!(joined.len(), 2, "{joined:?}");
            for p in &parts {
                assert!(joined.iter().any(|j| j.union(*p) == *j), "{p:?} {joined:?}");
            }
            assert!(joined.contains(&parts[0]) || joined.contains(&parts[2]));
            assert_eq!(with_slivers_joined(parts.clone(), [1e-7; 2]), parts);
            let alone = vec![parts[0], bx(1.5, 0.0, 1.500_001, 0.9, turned)];
            assert_eq!(with_slivers_joined(alone.clone(), least), alone);
        }
    }
}
