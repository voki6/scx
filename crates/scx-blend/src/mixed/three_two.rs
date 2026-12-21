// Written for solidcorex. Apache-2.0.
//! The 3x2 mixed-convexity corner (row `PT11e`): two rounds of opposite convexity and one
//! unblended edge `Eu` at a vertex `V` ([`CornerRoute::ThreeTwo`](crate::corner::CornerRoute::ThreeTwo)),
//! the pin's `blend::fillet_corner::topology::mixed_3x2::make_3x2_mixed_corner_topology`.
//!
//! **The roles.** The two rounds share a face `T` (the common face) and each has a side
//! face: the faces `Eu` lies between. One round, the *cross* round, has its side rail meet
//! `Eu` itself (at `fv0`); the other, the *extended* round, has its side rail meet `Eu`'s
//! line past `V` (at `fv2`), on `Eu`'s extension. The pin picks the cross round by `Eu`'s
//! convexity (`cross_uses_convex_fillet`, WR-524: the round of the other convexity, so the
//! concave round in an L-shaped box, where `Eu` is convex); here the roles are read from where the rails meet `Eu`'s line, and where
//! `Eu` is sharp the pin's rule must agree or the corner is refused
//! ([`ThreeTwoStep::Roles`]). Where `Eu`'s faces are tangent at `V` the pin breaks the tie
//! by the convex round's face turn (`check_face_complimentary_corner_concavity`, WR-597);
//! here the rails' meeting with the line decides it, the same question asked of the
//! geometry the face turn stands for.
//!
//! **The boundary.** The rounds' rails on `T` cross at `fv1`. The corner's sides are the
//! cross round's rib from `fv1` to `fv0` (rib slot 0), the extended round's from `fv1` to
//! `fv2` (rib slot 1), and the line `fv2`-`fv0` along `Eu`'s line on the extended round's
//! side face (a contact). The cross round's rails are trimmed to `fv0` (side) and `fv1`
//! (`T`), the extended round's to `fv2` and `fv1`; `Eu` re-ends at `fv0`, and `V` goes. The
//! pin also extends the face between `Eu` and the cross round past `Eu`
//! (`find_surface_extension_dist_at_corner`) to intersect its patch; these sides need no
//! extension, since the line lies on `Eu`'s.
//!
//! **The ribs.** The pin's (`make_3x2_mixed_corner_topology`'s cross-section ribs): on a
//! cylinder or torus round, the image of the straight line between the rib's two ends on
//! the round's rational Bezier patch ([`super::round`]'s `round_patch`), exactly (on a
//! cylinder a rational cubic whose coordinate along the axis is linear in its parameter: the
//! pin's rib on the `PF3866` pocket corners, row `PF5127`), but on a cylinder whose rib's
//! ends lie apart along it by more than 1% of its run the pin's plane section instead
//! (`create_uv_curve`'s not-an-iso-curve test; the section arc's control points carried along
//! the axis, the pin's ellipse on the stair: [`rib_on_patch`]). These meet at `fv1` and
//! `fv2` at an angle. A round on any other surface keeps its section by the pin's plane
//! for a cross-section rib (`create_uv_curve`'s plane branch, `rib_plane`): through the
//! rib's two ends, square to the round's own section plane at the side end as near as the
//! chord between the ends lets it (row `PF1683`), closed form where the analytic section
//! has one, else marched between its two end feet ([`Owed::ThreeTwoRib`]); its pieces are
//! their exact rational Bezier forms.
//!
//! **The face (`PF1104`).** The pin's three-sided patch (`create_corner_patch_3x2`, then
//! `create_corner_patch_default` with a degenerate vertex: `corner_blend_4`'s Coons patch of
//! the pin's tangent fields), chosen for every 3x2 corner: the extended round's rib
//! (`v = 0`), the point `fv0` (`v = 1`, the pin's degenerate curve there), the cross round's
//! rib (`u = 0`) and the line (`u = 1`), each real side's cross tangent the field of
//! [`super::concave_nxn`]'s `pin_fill` on its round or on the side face, the point side's
//! the cubic between its neighbours' end tangents; the point side is a collapsed edge at
//! `fv0`. The patch meets the rounds tangent only to the fields' fit and their corners'
//! twists, so the ribs are Sampled ([`Owed::MixedCorner`]; a marched rib keeps
//! [`Owed::ThreeTwoRib`]): on the stair the bare patch's seams turn by up to 15 degrees
//! against the convex round, 11 against the concave one and 35 against the wall, where the
//! plane through `Eu`'s line and `fv1` creased by 90 to 135. As the pin's WR-547 (`make_coons_patch_tangent_to_sides`,
//! `PF1119`) the patch is then refined and its side rows projected into the sides' tangent
//! planes ([`super::tangent_sides`]), to under 0.1 degrees on the stair. No exact fill is
//! possible here yet: scx-make's `n_sided_tangent` is not
//! tangent at the corners (180 and 89 degrees on the stair, unproven), and the exact Coons
//! of [`super::concave_nxn`] has no twists that agree at the point side
//! (`TwistsIncompatible`, with the pin's ribs too) (`PF1111`).
//!
//! **Exactness.** On a straight `Eu` and a plane `T` the vertices are closed-form crossings
//! of lines and circles (`fv0`, `fv2` with `Eu`'s line, `fv1` in `T`).
//!
//! **A curved `Eu` or `T` (`PF1683`).** `Eu` may be a conic between two analytic faces: their
//! meeting continued past `V` is the conic itself, the pin's `calc_edge_on_extended_edge`
//! (the intersection of the faces' extended surfaces) in closed form, so the side `fv2`-`fv0`
//! is the conic's exact piece through `V` (the pin's `OnExtendEdge` and `OnEdge` joined, as
//! `create_corner_patch_3x2` joins them). `fv0` and `fv2` are each side rail's hit on the
//! other side face's surface (the pin's `calc_rail_int_edgeuse` and
//! `calc_rail_int_extended_edgeuse`, the latter's tangent extension unneeded on an analytic
//! surface), read along `Eu` by its turn nearest `V`; `fv1` on a curved `T` is the rails'
//! crossing by their own feet (`calc_rail_int_rail`). A marched rib keeps its march's pcurve
//! on the round, and a traced rail is trimmed along itself. The route is chosen up front from
//! `Eu`'s and `T`'s geometry, not after a failure. The rib's plane is the pin's: an earlier
//! port cut every rib by the one plane through `fv2`, `fv0` and `fv1`, which leans across
//! the cross round, so the pin's field (the extended rib's end tangent, projected) turned
//! against the round halfway down that rib and the patch folded; on the pin's plane it
//! does not (pt-72731fcb, pt-7985d500, the pin's own bodies checked the same way). Where the
//! patch still folds (the normal turns against a side's support along it,
//! [`ThreeTwoStep::Folded`]) the corner is refused by name.
//!
//! **A free-form `Eu` (`PF2004`).** A NURBS `Eu` (a traced meeting, such as a Bezier wall's
//! with a floor) ends at `V`, so it is not its own continuation. As the pin's
//! `calc_edge_on_extended_edge_with_surfaces`, the faces' surfaces' meeting is traced again
//! through `V` ([`scx_ssi::general::intersect`], over each surface's uv ball about `V` holding
//! both side rails' crossings, widened by its size and held to a bounded surface's own
//! domain), and the one branch through `V` is the curve from then on: `fv0` and `fv2` are read
//! along it, the side `fv2`-`fv0` is its piece and the side's pcurve on the side face its own
//! (within the trace's certificate). Where no one branch passes through `V`, or the trace owes
//! a retry, the corner is refused `mixed_3x2_unblended_not_line`; the pin's surface extension
//! past a bounded domain (`extended_sides`) is not reached by any case here. Any other shape
//! (rails that are not lines or circles on a plane `T`, a section with no exact Bezier form)
//! is refused by name.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::fit::{Ended, FitAim, FitError, fit_within};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{
    Closed, CurveSurfaceHit, Plane, Surface, SurfaceError, intersect_curve, pcurve_of,
};

use super::algebra::{self, Crv, MixedStep};
use super::concave_nxn::{FIELD_PIECES, FieldFit, FillBlend, pin_fill};
use super::round::{patch_of, round_patch, to_curve, u_of, u_on};
use super::tangent_sides::tangent_to_sides;
use super::{
    Flat, MixedError, Solved, crossings, flat, inside, lift, run_faces, surface, trim_to,
    trim_traced,
};
use crate::corner::{At, Contact, CornerError, CornerFace, SidesFrom, ends_at, face_at};
use crate::plan::{Bend, Character};
use crate::rib_march::Miss;
use crate::{FaceEnd, Plan, Rib};

/// One of the 3x2 corner's vertices, as the module docs name them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ThreeTwoPoint {
    /// A round's side rail across `Eu`'s line.
    OnLine,
    /// The rounds' rails crossing on `T` (`fv1`).
    Crossing,
}

/// The step of the 3x2 corner that refuses ([`MixedError::ThreeTwo`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ThreeTwoStep {
    /// The plan has no corner of two blended edges and one other at the vertex.
    NotThreeTwo {
        /// The vertex.
        vertex: VertexId,
    },
    /// The unblended edge is neither a line nor a conic between two analytic faces, nor a
    /// NURBS curve whose faces' meeting traced through the vertex continues it (row `PF2004`).
    UnblendedNotLine {
        /// The unblended edge.
        edge: EdgeId,
    },
    /// The rounds share no face, or their side faces are not the unblended edge's.
    Faces,
    /// A rail is not a line or a circle, or a crossing is missing or not unique.
    Crossing {
        /// Which.
        point: ThreeTwoPoint,
        /// How many were found.
        found: usize,
    },
    /// The side rails do not meet `Eu`'s line one on the edge and one past the vertex.
    Sides,
    /// The pin's role rule (`cross_uses_convex_fillet`) names the other round than the
    /// rails' meeting with `Eu`'s line.
    Roles,
    /// The corner's points coincide, so the plane or a rib has no room.
    NoRoom,
    /// A round's section by the corner's plane has no piece through both its ends, or the
    /// march between them declines, or the section has no exact Bezier form.
    Section {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The corner's patch is not made ([`MixedStep`]).
    Fill {
        /// The algebra's step.
        step: MixedStep,
    },
    /// Over a curved `Eu` or `T`, the patch's normal turns against a side's support along
    /// the side (`side`: 0 the extended round's rib, 2 the cross round's, 3 the contact):
    /// the pin's tangent field crosses the side's own direction, so the patch folds. No
    /// traced case reaches it since the ribs take the pin's plane (row `PF1683`).
    Folded {
        /// The patch side.
        side: usize,
    },
    /// The corner's two rounds fall in different passes of the mixed blend (row `BL11`):
    /// another corner of the body sends it through the concave rounds' pass and then the
    /// convex ones', so the concave round would be built alone first, cut by the convex
    /// round's side face, and the convex round capped at the smooth vertex it then meets,
    /// leaving the edge asked to be rounded sharp there (an arc of the concave round) where
    /// the pin's one 3x2 corner rounds it to `Eu`'s extension. Refused before either pass
    /// is drawn, until a second-pass 3x2 that re-trims the finished round is built (row
    /// `PF2005`).
    SplitAcrossPasses {
        /// The two blended edges, as the plan lists them.
        edges: [EdgeId; 2],
    },
    /// The extended round's side rail meets `Eu`'s line (`fv2`) past the cross round's side
    /// face as the pin extends it (row `PF2366`): the pin's corner extends that face's
    /// surface all round its box by [`SIDE_EXTENSION_RADII`] times the extended round's
    /// radius (`make_3x2_mixed_corner_topology`, `find_surface_extension_dist_at_corner`),
    /// and refuses where the extended round's cut of it ends off the round's side face
    /// (`calc_rail_int_extended_edgeuse`, `IntersectionEndsOffFace`). Past that reach the
    /// corner's patch spans a long run of the extended round where its sides meet at a
    /// shallow angle, and folds (the shallow crease of the blend-track stand-in
    /// `20516` r1.5).
    PastSideExtension {
        /// The extended round's edge.
        edge: EdgeId,
        /// How far `fv2` lies past the side face's box, in mm.
        past: f64,
        /// The pin's reach, in mm.
        reach: f64,
    },
}

impl ThreeTwoStep {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotThreeTwo { .. } => "mixed_3x2_not_three_two",
            Self::UnblendedNotLine { .. } => "mixed_3x2_unblended_not_line",
            Self::Faces => "mixed_3x2_faces",
            Self::Crossing { .. } => "mixed_3x2_crossing",
            Self::Sides => "mixed_3x2_sides",
            Self::Roles => "mixed_3x2_roles",
            Self::NoRoom => "mixed_3x2_no_room",
            Self::Section { .. } => "mixed_3x2_section",
            Self::Fill { .. } => "mixed_3x2_fill",
            Self::Folded { .. } => "mixed_3x2_folded",
            Self::SplitAcrossPasses { .. } => "mixed_3x2_split_across_passes",
            Self::PastSideExtension { .. } => "mixed_3x2_past_side_extension",
        }
    }
}

/// The pin's reach of a 3x2 corner's side-face extension, in radii of the extended round
/// (`find_surface_extension_dist_at_corner`'s `rad_factor`, 7.5: the pin's note says a larger
/// extension creased a surface in one of its tests).
pub(crate) const SIDE_EXTENSION_RADII: f64 = 7.5;

/// Refuses the corner where `fv2` lies past the cross round's side face `side` as the pin
/// extends it ([`ThreeTwoStep::PastSideExtension`]): the face's region in its plane's frame,
/// grown on every side by [`SIDE_EXTENSION_RADII`] times the extended round `re`'s radius
/// (the pin's extended surface: the face's plane over its box, `extended_sides` on all four
/// box sides by that distance). A plane side face only: the pin extends any other surface
/// in its own parameters, not ported (its cases are not reached; the corner keeps its other
/// checks there). A round whose size is not a ball's radius takes no limit here (the pin
/// reads a variable radius at the vertex; 3x2 corners take constant rounds today).
fn within_side_extension(
    body: &Brep,
    plan: &Plan,
    asks: &[crate::BlendAsk],
    side: FaceId,
    re: &Round,
    fv2: Point3,
    tol: f64,
) -> Result<(), CornerError> {
    let Some(r) = crate::corner::size_of(plan, asks, re.edge) else {
        return Ok(());
    };
    let Some(Surface::Plane(plane)) = surface(body, side) else {
        return Ok(());
    };
    let Some(region) = body.face(side).and_then(scx_brep::Face::uv_extent) else {
        return Ok(());
    };
    let frame = plane.frame();
    let d = fv2 - frame.origin();
    let uv = Point2::new(d.dot(*frame.x()), d.dot(*frame.y()));
    let past = [
        region.x_min() - uv.x,
        uv.x - region.x_max(),
        region.y_min() - uv.y,
        uv.y - region.y_max(),
    ]
    .into_iter()
    .fold(0.0_f64, f64::max);
    let reach = SIDE_EXTENSION_RADII * r.mm();
    // the pin finds the cut's end on the side face within ten times its tolerance
    if past > reach + 10.0 * tol {
        return Err(refuse(ThreeTwoStep::PastSideExtension {
            edge: re.edge,
            past,
            reach,
        }));
    }
    Ok(())
}

const fn refuse(step: ThreeTwoStep) -> CornerError {
    CornerError::Mixed(MixedError::ThreeTwo { step })
}

/// One round at the corner, read off its blend face.
struct Round {
    edge: EdgeId,
    at: At,
    side: FaceId,
    surface: Surface,
    /// The rail on the side face, then on `T`.
    rails: [(Curve, Extent1d, Curve2); 2],
    /// The rail on `T`, whole.
    on_top: crate::FaceRail,
}

/// A rib's section: its curve, run and record.
struct Made {
    curve: Curve,
    over: Extent1d,
    sampled: Option<Arc<Recorded>>,
    /// A marched section's pcurve on the round, over `over` (a procedural round has no
    /// closed-form pcurve to find again).
    on_round: Option<Curve2>,
}

/// Solves the 3x2 corner at `v` of the rounds on `edges` (module docs).
///
/// Work: per round its two rails read; three closed-form crossings; per round one rib (a
/// rational Bezier patch of the round and one composition, or a section by the plane or a
/// march between its ends); four rail trims and their closed-form pcurves; three tangent
/// fields fitted in four Hermite pieces each and one Coons patch; the ribs' pcurves on their
/// rounds and the contact's on its face.
///
/// # Errors
///
/// [`CornerError::Mixed`] with [`MixedError::ThreeTwo`] naming the step (the patch's
/// [`MixedStep`] in [`ThreeTwoStep::Fill`]), or a round's patch refused;
/// [`CornerError::Faces`] where the rounds' face ends are not the corner's two;
/// [`CornerError::Trim`] where a rail does not reach its new end;
/// [`CornerError::Pcurve`] for a pcurve on an analytic face;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    asks: &[crate::BlendAsk],
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    edges: [EdgeId; 2],
    tolerance: Length,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let c = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == v)
        .ok_or_else(|| refuse(ThreeTwoStep::NotThreeTwo { vertex: v }))?;
    let &[eu] = c.others() else {
        return Err(refuse(ThreeTwoStep::NotThreeTwo { vertex: v }));
    };
    let vp = body
        .vertex(v)
        .ok_or_else(|| refuse(ThreeTwoStep::NotThreeTwo { vertex: v }))?
        .point();
    let mut un = unblended(body, eu, vp, tol)?;
    let eu_faces = un.faces;

    // the common plane face and each round's side face
    let faces = [
        run_faces(plan, edges[0]).map_err(CornerError::Mixed)?,
        run_faces(plan, edges[1]).map_err(CornerError::Mixed)?,
    ];
    let top = faces[0]
        .iter()
        .copied()
        .find(|f| faces[1].contains(f))
        .ok_or_else(|| refuse(ThreeTwoStep::Faces))?;
    // a plane T reads the rails' crossing in closed form, any other by the rails themselves
    let frame = match surface(body, top) {
        Some(Surface::Plane(top_plane)) => Some(*top_plane.frame()),
        Some(_) => None,
        None => return Err(refuse(ThreeTwoStep::Faces)),
    };
    let sides = faces.map(|f| f.into_iter().find(|&x| x != top));
    let [Some(s0), Some(s1)] = sides else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    if !(eu_faces.contains(&s0) && eu_faces.contains(&s1) && s0 != s1) {
        return Err(refuse(ThreeTwoStep::Faces));
    }

    // each round's face end at the corner and its rails there
    let at = ends_at(all, v);
    let mut found = [None, None];
    for &x in &at {
        let edge = face_at(all, x)?.edge;
        if let Some(k) = edges.iter().position(|&e| e == edge)
            && let Some(slot) = found.get_mut(k)
        {
            if slot.is_some() {
                return Err(CornerError::Faces);
            }
            *slot = Some(x);
        }
    }
    let ([Some(x0), Some(x1)], 2) = (found, at.len()) else {
        return Err(CornerError::Faces);
    };
    let mut read = |x: At, edge: EdgeId, side: FaceId| -> Result<Round, CornerError> {
        let f = face_at(all, x)?;
        let rail = |face: FaceId| {
            f.rails
                .iter()
                .find(|r| r.face == face)
                .map(|r| (r.curve.clone(), r.over, r.on_blend.clone()))
                .ok_or(CornerError::Faces)
        };
        let on_top = f
            .rails
            .iter()
            .find(|r| r.face == top)
            .cloned()
            .ok_or(CornerError::Faces)?;
        Ok(Round {
            edge,
            at: x,
            side,
            surface: f.surface.clone(),
            rails: [rail(side)?, rail(top)?],
            on_top,
        })
    };
    let rounds = [read(x0, edges[0], s0)?, read(x1, edges[1], s1)?];

    // each side rail across Eu (its line, or its curve continued): one on the edge (the
    // cross round), one past V; each with its signed distance from V along Eu (into the edge
    // positive) and whether it lies on the edge
    let missed = || {
        refuse(ThreeTwoStep::Crossing {
            point: ThreeTwoPoint::OnLine,
            found: 0,
        })
    };
    let hits: [(Point3, f64, bool); 2] = if let Some((d, length)) = un.line() {
        {
            let hit = |r: &Round| -> Result<(Point3, f64, bool), CornerError> {
                let hits = on_line(&r.rails[0].0, vp, d, tol);
                let best = hits
                    .into_iter()
                    .map(|p| (p, (p - vp).dot(d)))
                    .min_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
                best.map(|(p, s)| (p, s, s > tol && s < length - tol))
                    .ok_or_else(missed)
            };
            [hit(&rounds[0])?, hit(&rounds[1])?]
        }
    } else {
        {
            let mut ps = [vp; 2];
            for (slot, (r, other)) in ps.iter_mut().zip(rounds.iter().zip([s1, s0])) {
                *slot = across_side(body, r, other, vp, res, budget, stop)?.ok_or_else(missed)?;
            }
            if un.free {
                un = un.continued(body, eu, vp, ps, tol, res, budget, stop)?;
            }
            let mut out = [(vp, 0.0, false); 2];
            for (slot, p) in out.iter_mut().zip(ps) {
                *slot = un.along(p, vp, tol, budget, stop).ok_or_else(missed)?;
            }
            out
        }
    };
    let [h0, h1] = hits;
    let cross = match (h0.2, h1.2) {
        (true, false) if h1.1 < -tol => 0,
        (false, true) if h0.1 < -tol => 1,
        _ => return Err(refuse(ThreeTwoStep::Sides)),
    };
    let [rc, re] = if cross == 0 {
        let [a, b] = rounds;
        [a, b]
    } else {
        let [a, b] = rounds;
        [b, a]
    };
    let (fv0, fv2) = if cross == 0 {
        (h0.0, h1.0)
    } else {
        (h1.0, h0.0)
    };
    roles(body, plan, eu, rc.edge, (fv0 - vp).length(), budget, stop)?;
    within_side_extension(body, plan, asks, rc.side, &re, fv2, tol)?;

    // the rails' crossing on T nearest V, inside both runs: in closed form where T is a plane
    // and the rails lines or circles in it, else by the rails themselves (the pin's
    // `calc_rail_int_rail`)
    let no_fv1 = || {
        refuse(ThreeTwoStep::Crossing {
            point: ThreeTwoPoint::Crossing,
            found: 0,
        })
    };
    let flats = frame.and_then(|frame| {
        let fc = flat(&rc.rails[1].0, &frame, tol)?;
        let fe = flat(&re.rails[1].0, &frame, tol)?;
        Some((frame, fc, fe))
    });
    let fv1 = if let Some((frame, fc, fe)) = flats {
        let mut fv1s: Vec<Point3> = crossings(fc, fe)
            .into_iter()
            .filter_map(|p| lift(&rc.rails[1].0, fc, &frame, p))
            .filter(|&p| {
                inside(&(rc.rails[1].0.clone(), rc.rails[1].1), p, tol)
                    && inside(&(re.rails[1].0.clone(), re.rails[1].1), p, tol)
            })
            .collect();
        fv1s.sort_by(|a, b| (*a - vp).length().total_cmp(&(*b - vp).length()));
        *fv1s.first().ok_or_else(no_fv1)?
    } else {
        let (p, gap) = crate::turn::crossing(&rc.on_top, &re.on_top, vp, budget, stop)?;
        // the feet are on each rail within its run, so a closed gap is a crossing inside both
        if gap.is_nan() || gap > tol {
            return Err(no_fv1());
        }
        p
    };

    // the plane through Eu's line and fv1; for a curved Eu, through fv2, fv0 and fv1 (on a
    // straight Eu the same plane)
    let (o, d) = if let Some((d, _)) = un.line() {
        (vp, d)
    } else {
        let chord = fv0 - fv2;
        let len = chord.length();
        if len.is_nan() || len <= tol {
            return Err(refuse(ThreeTwoStep::NoRoom));
        }
        (fv2, chord * (1.0 / len))
    };
    let off = fv1 - o;
    let away = off - d * off.dot(d);
    if away.length() <= tol || (fv0 - vp).length() <= tol || (fv2 - vp).length() <= tol {
        return Err(refuse(ThreeTwoStep::NoRoom));
    }

    // the ribs, each from fv1: the cross round's to fv0, the extended one's to fv2; the pin's
    // on a cylinder or torus round, else the round's section by the pin's plane through the
    // rib's ends (module docs)
    let (side_c, rec_c, on_c) = rib_from(plan, &rc, fv0, fv1, tol, res, budget, stop)?;
    let (side_e, rec_e, on_e) = rib_from(plan, &re, fv2, fv1, tol, res, budget, stop)?;

    // the face: the pin's three-sided patch with its point side at fv0 (module docs), its
    // sides rib e fv1 to fv2 (v = 0), the point fv0 (v = 1), rib c fv1 to fv0 (u = 0) and
    // Eu's line fv2 to fv0 (u = 1)
    let side_l = match un.line() {
        Some(_) => Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![algebra::point(fv2, 1.0), algebra::point(fv0, 1.0)]],
        },
        None => un
            .piece(fv2, fv0, tol, budget, stop)
            .ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?,
    };
    let side_p = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(fv0, 1.0), algebra::point(fv0, 1.0)]],
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?;
    let fill = |step: MixedStep| refuse(ThreeTwoStep::Fill { step });
    let as_curve = |c: &Crv| -> Result<Curve, CornerError> {
        Ok(Curve::Nurbs(Arc::new(
            to_curve(c).map_err(CornerError::Mixed)?,
        )))
    };
    let (curve_e, curve_c) = (as_curve(&side_e)?, as_curve(&side_c)?);
    let curve_l = match un.line() {
        Some(_) => {
            Curve::Line(Line::new(fv2, fv0 - fv2).map_err(|_| refuse(ThreeTwoStep::NoRoom))?)
        }
        None => as_curve(&side_l)?,
    };
    let support = body
        .face(re.side)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    // the contact's pcurve on the side face: a traced continuation's own (row PF2004), else
    // found in closed form
    let on_support = if un.on.is_some() {
        un.pcurve_on(re.side, fv2, fv0, tol, budget, stop)
            .ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?
    } else {
        pcurve_of(&curve_l, &support, unit, res).map_err(CornerError::Pcurve)?
    };
    let on = [
        Some((
            Arc::new(re.surface.clone()),
            on_round(&curve_e, &re.surface, on_e.clone(), unit, res)?,
        )),
        None,
        Some((
            Arc::new(rc.surface.clone()),
            on_round(&curve_c, &rc.surface, on_c.clone(), unit, res)?,
        )),
        Some((Arc::new(support.clone()), on_support.clone())),
    ];
    // the pin's fill: every side non-rational, blended in Euclidean space (row PF5127)
    let [ne, np, nc, nl] = non_rational([&side_e, &side_p, &side_c, &side_l], tol, budget, stop)?;
    let srf = pin_fill(
        [&ne, &np, &nc, &nl],
        on.clone(),
        FieldFit::PinKnots,
        FillBlend::Euclidean,
    )
    .map_err(fill)?;
    // refined and its side rows projected into the sides' tangent planes, as the pin's
    // WR-547 (`PF1119`)
    let face = Surface::Nurbs(Arc::new(tangent_to_sides(&srf, &on).map_err(fill)?));
    // perf: the new route over a curved Eu or T reads the patch's normal against each side's
    // support at 7 points a side, where a straight Eu on a plane T keeps its old work
    if frame.is_none() || un.line().is_none() {
        folded(&face, &on)?;
    }
    // tangent to the rounds only to the fields' fit: the ribs are Sampled
    // ([`Owed::MixedCorner`]); a marched rib keeps its own record ([`Owed::ThreeTwoRib`])
    let acc = Accuracy::new(tolerance).ok_or(CornerError::Patch)?;
    let fitted = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let iso = |a: [f64; 2], b: [f64; 2]| -> Result<Curve2, CornerError> {
        Line2::new(Point2::new(a[0], a[1]), Vec2::new(b[0] - a[0], b[1] - a[1]))
            .map(Curve2::Line)
            .map_err(|_| refuse(ThreeTwoStep::NoRoom))
    };

    // the rails trimmed: on T to fv1, on the side faces to fv0 and fv2
    for (r, to) in [(&rc, fv0), (&re, fv2)] {
        let f = face_at(all, r.at)?;
        let (s, edge) = (f.surface.clone(), f.edge);
        for rail in &mut f.rails {
            let p = if rail.face == top {
                fv1
            } else if rail.face == r.side {
                to
            } else {
                return Err(CornerError::Faces);
            };
            // a traced rail keeps its pcurves; a line's or a conic's are found again
            if let Curve::Nurbs(_) = rail.curve {
                trim_traced(rail, r.at.2, p, tol, edge, budget, stop)?;
            } else {
                trim_to(body, &s, rail, r.at.2, p, res, tol, edge)?;
            }
        }
    }
    let mut on_corner = Vec::with_capacity(2);
    for (slot, (r, rec, curve, on, uv)) in [
        (&rc, rec_c, curve_c, on_c, iso([0.0, 0.0], [0.0, 1.0])?),
        (&re, rec_e, curve_e, on_e, iso([0.0, 0.0], [1.0, 0.0])?),
    ]
    .into_iter()
    .enumerate()
    {
        let f = face_at(all, r.at)?;
        let on_blend = on_round(&curve, &f.surface, on, unit, res)?;
        if let Some(end) = f.ends.get_mut(r.at.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve,
                    over: unit,
                    on_blend,
                    on_face: None,
                    sampled: Some(rec.unwrap_or_else(|| fitted.clone())),
                    grown: None,
                    stands: None,
                    standoff: None,
                    corner: None,
                },
            };
        }
        on_corner.push((slot, uv));
    }
    // the contact fv2 to fv0 on the extended round's side face, along Eu's line
    let contact = Contact {
        face: re.side,
        on_corner: iso([1.0, 0.0], [1.0, 1.0])?,
        on_face: on_support,
        curve: curve_l,
        over: unit,
    };
    Ok(Solved {
        faces: vec![CornerFace {
            vertex: v,
            surface: face,
            ribs: on_corner,
            like: rc.at,
            sides: SidesFrom::Rib,
            contacts: vec![contact],
            seams: Vec::new(),
            pole: true,
        }],
        points: vec![
            (fv0, vec![rc.side, re.side]),
            (fv2, vec![re.side]),
            (fv1, vec![top]),
        ],
    })
}

/// [`ThreeTwoStep::Folded`] where the patch's normal does not keep one sense against a
/// real side's support along that side, read at the field pieces' ends and middles inside
/// the side ([`FIELD_PIECES`] even pieces); a point without a normal (near the point side)
/// is skipped. Sampled, as the patch's tangency is ([`Owed::MixedCorner`]): a fold between
/// the points goes unseen here, and the body's side check after the pass still holds.
fn folded(face: &Surface, on: &super::tangent_sides::On) -> Result<(), CornerError> {
    let n = 2 * FIELD_PIECES;
    for (side, uv) in [
        (0, (|t| (t, 0.0)) as fn(f64) -> (f64, f64)),
        (2, |t| (0.0, t)),
        (3, |t| (1.0, t)),
    ] {
        let Some((support, pc)) = on.get(side).and_then(Option::as_ref) else {
            continue;
        };
        let mut sense = None;
        for i in 1..n {
            let t = i as f64 / n as f64;
            let (u, v) = uv(t);
            let (Some(a), Some(b)) = (
                face.normal(Point2::new(u, v), [Approach::Above; 2]),
                support.normal(pc.point(t), [Approach::Above; 2]),
            ) else {
                continue;
            };
            let here = Vec3::from(a).dot(Vec3::from(b)) >= 0.0;
            if *sense.get_or_insert(here) != here {
                return Err(refuse(ThreeTwoStep::Folded { side }));
            }
        }
    }
    Ok(())
}

/// The arc of `c` over `over` as exact rational Bezier pieces on `[0, 1]`, end weights 1: a
/// line's segment; a conic's arcs of at most a quarter turn each, each the rational quadratic
/// through its ends whose middle point is where its end tangents meet, its weight read off
/// the arc's middle point (`w^2 = beta^2 / (4 alpha gamma)` in that point's barycentric
/// coordinates in the control triangle); a NURBS curve's own pieces. `None` where a piece
/// has no such form (tangents that do not meet in front of both ends).
fn exact_crv(c: &Curve, over: Extent1d) -> Option<Crv> {
    let (a, b) = (over.min(), over.max());
    match c {
        Curve::Line(_) => Some(Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                algebra::point(c.point(a), 1.0),
                algebra::point(c.point(b), 1.0),
            ]],
        }),
        Curve::Circle(_) | Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_) => {
            let turn = match c {
                Curve::Circle(_) | Curve::Ellipse(_) => (b - a) / core::f64::consts::FRAC_PI_2,
                _ => 1.0,
            };
            let n = (turn.ceil().max(1.0) as usize).min(8);
            let mut out = Crv::default();
            for i in 0..n {
                let (t0, t1) = (
                    a + (b - a) * i as f64 / n as f64,
                    a + (b - a) * (i + 1) as f64 / n as f64,
                );
                out.brk.push(i as f64 / n as f64);
                out.seg.push(conic_piece(c, t0, t1)?);
            }
            out.brk.push(1.0);
            Some(out)
        }
        Curve::Nurbs(n) => nurbs_pieces(n, over),
        _ => None,
    }
}

/// The rational quadratic Bezier of the conic `c` from `t0` to `t1` ([`exact_crv`]).
fn conic_piece(c: &Curve, t0: f64, t1: f64) -> Option<Vec<algebra::V4>> {
    let ja = c.jet::<1>(t0, Approach::Above);
    let jb = c.jet::<1>(t1, Approach::Below);
    let (pa, [da]) = (ja.point, ja.d);
    let (pb, [db]) = (jb.point, jb.d);
    // where the end tangents meet: pa + s da = pb - u db, s and u positive
    let n = da.cross(db);
    let nn = n.dot(n);
    if nn.is_nan() || nn <= 1e-24 * da.dot(da) * db.dot(db) {
        return None;
    }
    let w = pb - pa;
    let s = w.cross(db).dot(n) / nn;
    let u = -w.cross(da).dot(n) / nn;
    if s.is_nan() || u.is_nan() || s <= 0.0 || u <= 0.0 {
        return None;
    }
    let m = pa + da * s;
    // the middle point's barycentric coordinates in (pa, m, pb)
    let q = c.point(0.5 * (t0 + t1));
    let (e, f, g) = (pa - m, pb - m, q - m);
    let (ee, ef, ff) = (e.dot(e), e.dot(f), f.dot(f));
    let det = ee * ff - ef * ef;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (ge, gf) = (g.dot(e), g.dot(f));
    let alpha = (ge * ff - gf * ef) / det;
    let gamma = (gf * ee - ge * ef) / det;
    let beta = 1.0 - alpha - gamma;
    if !(alpha > 0.0 && gamma > 0.0 && beta > 0.0) {
        return None;
    }
    let weight = beta / (2.0 * (alpha * gamma).sqrt());
    Some(vec![
        algebra::point(pa, 1.0),
        algebra::point(m, weight),
        algebra::point(pb, 1.0),
    ])
}

/// A NURBS curve over `over` as its Bezier pieces on `[0, 1]`, end weights 1 ([`exact_crv`]).
fn nurbs_pieces(c: &scx_nurbs::NurbsCurve<3>, over: Extent1d) -> Option<Crv> {
    let (a, b) = (over.min(), over.max());
    let dom = c.domain();
    let mut part = c.clone();
    if a > dom.min() {
        part = part.split(a).ok()?.1;
    }
    if b < part.domain().max() {
        part = part.split(b).ok()?.0;
    }
    let p = part.degree();
    let knots = part.knots().to_vec();
    let inner: Vec<f64> = {
        let mut v: Vec<f64> = knots.iter().copied().filter(|&k| k > a && k < b).collect();
        v.dedup();
        v
    };
    for &k in &inner {
        let have = part.knots().iter().filter(|&&x| x == k).count();
        if have < p {
            part = part.insert_knot(k, p - have).ok()?;
        }
    }
    let pts = part.points();
    let ws = part.weights();
    let homo = |i: usize| -> Option<algebra::V4> {
        let q = pts.get(i)?;
        let w = ws.map_or(Some(1.0), |w| w.get(i).copied())?;
        Some([q[0] * w, q[1] * w, q[2] * w, w])
    };
    let len = b - a;
    let mut out = Crv::default();
    out.brk.push(0.0);
    for s in 0..=inner.len() {
        let seg: Option<Vec<algebra::V4>> = (s * p..=s * p + p).map(homo).collect();
        out.seg.push(seg?);
        out.brk.push(inner.get(s).map_or(1.0, |&k| (k - a) / len));
    }
    // end weights 1: the curve's rational linear reparametrization is left to the
    // algebra's callers; here the ends' weights are divided out where they are not 1
    let (w0, w1) = (out.seg.first()?.first()?[3], out.seg.last()?.last()?[3]);
    if w0 != 1.0 || w1 != 1.0 {
        return None;
    }
    Some(out)
}

/// `c` running from `from` (within rounding of one of its ends): reversed where it ends
/// there.
pub(super) fn oriented(c: Option<Crv>, from: Point3) -> Option<Crv> {
    let c = c?;
    let first = algebra::project(*c.seg.first()?.first()?);
    let last = algebra::project(*c.seg.last()?.last()?);
    if first.distance(from) <= last.distance(from) {
        return Some(c);
    }
    Some(Crv {
        brk: c.brk.iter().rev().map(|&t| 1.0 - t).collect(),
        seg: c
            .seg
            .iter()
            .rev()
            .map(|s| s.iter().rev().copied().collect())
            .collect(),
    })
}

/// `Eu` at `V`: its curve, its parameter at `V` and at its far end, and its two faces.
struct Unblended {
    curve: Curve,
    at_v: f64,
    far: f64,
    faces: [FaceId; 2],
    /// Row `PF2004`: `curve` is `Eu`'s own (a traced or free-form curve), which ends at `V`;
    /// its continuation past `V` is the faces' meeting traced there ([`Unblended::continued`]).
    free: bool,
    /// The continued curve's pcurves on `faces`, in their order, where it was traced (the
    /// branch's own, within its certificate); `None` for a line or a conic, whose pcurves are
    /// found in closed form.
    on: Option<[Curve2; 2]>,
}

impl Unblended {
    /// A straight `Eu`'s unit direction from `V` into it and its length.
    fn line(&self) -> Option<(Vec3, f64)> {
        let Curve::Line(_) = self.curve else {
            return None;
        };
        let (near, far) = (self.curve.point(self.at_v), self.curve.point(self.far));
        let along = far - near;
        let len = along.length();
        Some((along * (1.0 / len), len))
    }

    /// Row `PF2004`: a free-form `Eu` continued past `V`, the pin's
    /// `calc_edge_on_extended_edge` (the intersection of its faces' surfaces, recomputed by the
    /// SSI): the branch of [`scx_ssi::general::intersect`] of the two faces' surfaces through
    /// `V`, over each surface's uv box of the ball about `V` of twice the farther side rail's
    /// crossing `ps` ([`scx_ssi::general::ball_box`]), held to a
    /// bounded surface's own domain. The branch is the curve from then on; `at_v` is `V` on
    /// it, and `far` its end on `Eu`'s side (the way `Eu`'s own tangent at `V` points into the
    /// edge), or `Eu`'s far end where that comes first. Refused
    /// [`ThreeTwoStep::UnblendedNotLine`] where no one branch passes through `V`, where the
    /// branch is square to `Eu` there, or where the trace owes a retry (nothing here carries
    /// it to the operation).
    #[allow(clippy::too_many_arguments)]
    fn continued(
        self,
        body: &Brep,
        eu: EdgeId,
        vp: Point3,
        ps: [Point3; 2],
        tol: f64,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, CornerError> {
        let bad = || refuse(ThreeTwoStep::UnblendedNotLine { edge: eu });
        let surf = |e: SurfaceError| match e {
            SurfaceError::Exhausted(x) => CornerError::Exhausted(x),
            SurfaceError::Stopped => CornerError::Stopped,
            _ => bad(),
        };
        let [fa, fb] = self.faces;
        let (sa, sb) = (
            surface(body, fa).ok_or(CornerError::Faces)?,
            surface(body, fb).ok_or(CornerError::Faces)?,
        );
        // the ball about V holding both crossings, widened by its own size
        let reach = 2.0 * ps.iter().map(|p| (*p - vp).length()).fold(0.0, f64::max);
        let window = |s: &Surface, budget: &mut Budget| -> Result<Extent2d, CornerError> {
            let uv = s
                .invert(vp, None, None, budget, stop)
                .map_err(surf)?
                .into_foot()
                .at;
            let ball = scx_ssi::general::ball_box(s, uv, reach).ok_or_else(bad)?;
            let (mut lo, mut hi) = (ball.min(), ball.max());
            // held to a bounded surface's own domain: the pin extends the surface past it
            // (`extended_sides`), which nothing here does yet, so a branch cut short there
            // misses a crossing and is refused by it
            let d = s.domain();
            for (k, dir) in [d.u, d.v].into_iter().enumerate() {
                if let scx_num::domain::ParamDomain::Bounded(e) = dir {
                    let (l, h) = if k == 0 {
                        (&mut lo.x, &mut hi.x)
                    } else {
                        (&mut lo.y, &mut hi.y)
                    };
                    *l = l.max(e.min());
                    *h = h.min(e.max());
                }
            }
            Extent2d::from_corners(lo, hi).ok_or_else(bad)
        };
        let (wa, wb) = (window(sa, budget)?, window(sb, budget)?);
        let traced = scx_ssi::general::intersect(
            sa,
            &wa,
            sb,
            &wb,
            [Accuracy::ZERO; 2],
            res,
            res.approx(),
            budget,
            stop,
        )
        .map_err(|e| match e {
            scx_ssi::SsiError::Budget(x) => CornerError::Exhausted(x),
            scx_ssi::SsiError::Stopped => CornerError::Stopped,
            _ => bad(),
        })?;
        if traced.owed.is_some() {
            return Err(bad());
        }
        // the one branch through V
        let mut on = |c: &Curve, p: Point3| -> Option<f64> {
            let foot = *c.invert_within(p, None, budget, stop).ok()?.foot();
            (foot.distance <= tol).then_some(foot.at)
        };
        let mut through = Vec::new();
        for b in &traced.branches {
            if let Some(t) = on(&Curve::Nurbs(Arc::clone(&b.curve)), vp) {
                through.push((b, t));
            }
        }
        let [(branch, at_v)] = through[..] else {
            return Err(bad());
        };
        let dom = branch.curve.domain();
        let bc = Curve::Nurbs(Arc::clone(&branch.curve));
        // the branch's end on Eu's side: the way it leaves V along Eu's own tangent into the
        // edge there
        let approach = if self.far >= self.at_v {
            Approach::Above
        } else {
            Approach::Below
        };
        let into = self.curve.jet::<1>(self.at_v, approach).d[0] * (self.far - self.at_v).signum();
        let along = bc.jet::<1>(at_v, Approach::Above).d[0];
        let end = match into.dot(along) {
            d if d > 0.0 => dom.max(),
            d if d < 0.0 => dom.min(),
            _ => return Err(bad()),
        };
        // Eu's own far end where it comes first
        let far = on(&bc, self.curve.point(self.far))
            .filter(|t| (t - at_v) * (end - at_v) > 0.0)
            .unwrap_or(end);
        Ok(Self {
            curve: bc,
            at_v,
            far,
            faces: self.faces,
            free: false,
            on: Some(branch.pcurves.clone()),
        })
    }

    /// The traced continuation's pcurve on `face` (one of `faces`) over its piece from `from`
    /// to `to` ([`Unblended::piece`]), on that piece's `[0, 1]` from `from` ([`unit_from`]);
    /// `None` where it was not traced, `face` is not one of `Eu`'s, or an end is off the curve.
    fn pcurve_on(
        &self,
        face: FaceId,
        from: Point3,
        to: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Curve2> {
        let k = self.faces.iter().position(|&f| f == face)?;
        let pc = self.on.as_ref()?.get(k)?;
        let mut at = |p: Point3| -> Option<f64> {
            let foot = *self.curve.invert_within(p, None, budget, stop).ok()?.foot();
            (foot.distance <= tol).then_some(foot.at)
        };
        let (a, b) = (at(from)?, at(to)?);
        unit_from(pc, &self.curve, Extent1d::new(a.min(b), a.max(b))?, from)
    }

    /// `t` on a closed conic taken to the turn nearest `V`'s parameter.
    fn unwrapped(&self, t: f64) -> f64 {
        match self.curve {
            Curve::Circle(_) | Curve::Ellipse(_) => {
                let tau = core::f64::consts::TAU;
                t - tau * ((t - self.at_v) / tau).round()
            }
            _ => t,
        }
    }

    /// `p` on `Eu`'s curve (within `tol`): `p`, its signed distance from `vp` along `Eu`
    /// (into the edge positive) and whether it lies on the edge, off both its ends.
    fn along(
        &self,
        p: Point3,
        vp: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<(Point3, f64, bool)> {
        let foot = *self.curve.invert_within(p, None, budget, stop).ok()?.foot();
        if foot.distance.is_nan() || foot.distance > tol {
            return None;
        }
        let t = self.unwrapped(foot.at);
        let (run, into) = (self.far - self.at_v, t - self.at_v);
        let s = (p - vp).length().copysign(into * run);
        let on = into * run > 0.0
            && into.abs() < run.abs()
            && s > tol
            && (p - self.curve.point(self.far)).length() > tol;
        Some((p, s, on))
    }

    /// The exact pieces of `Eu`'s curve continued from `from` to `to` (each on it), ends
    /// `from` and `to` to the bit.
    fn piece(
        &self,
        from: Point3,
        to: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Crv> {
        let mut at = |p: Point3| -> Option<f64> {
            let foot = *self.curve.invert_within(p, None, budget, stop).ok()?.foot();
            (foot.distance <= tol).then(|| self.unwrapped(foot.at))
        };
        let (a, b) = (at(from)?, at(to)?);
        let mut c = oriented(
            exact_crv(&self.curve, Extent1d::new(a.min(b), a.max(b))?),
            from,
        )?;
        // the ends are the corner's points, on the curve to its inversion's rounding
        let first = c.seg.first_mut()?.first_mut()?;
        *first = algebra::point(from, 1.0);
        let last = c.seg.last_mut()?.last_mut()?;
        *last = algebra::point(to, 1.0);
        Some(c)
    }
}

/// `Eu` at `vp`: a line through `V`, or a conic between two analytic faces, which their
/// meeting continues past `V` as itself (the pin's `calc_edge_on_extended_edge`, the
/// intersection of the faces' extended surfaces).
fn unblended(body: &Brep, eu: EdgeId, vp: Point3, tol: f64) -> Result<Unblended, CornerError> {
    let bad = refuse(ThreeTwoStep::UnblendedNotLine { edge: eu });
    let e = body.edge(eu).ok_or(bad)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(bad);
    };
    let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let [a, b] = fins[..] else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    let analytic = |f: FaceId| {
        matches!(
            surface(body, f),
            Some(
                Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
            )
        )
    };
    // a line or a conic between analytic faces is its own continuation; any other curve is
    // continued by the faces' meeting past `V` (row `PF2004`), on faces with surfaces
    let free = match curve {
        Curve::Line(_) => false,
        Curve::Circle(_) | Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_)
            if analytic(a) && analytic(b) =>
        {
            false
        }
        Curve::Nurbs(_) if surface(body, a).is_some() && surface(body, b).is_some() => true,
        _ => return Err(bad),
    };
    let (t0, t1) = (interval.min(), interval.max());
    let (p0, p1) = (curve.point(t0), curve.point(t1));
    let ((near, at_v), (far, t_far)) = if (p0 - vp).length() <= (p1 - vp).length() {
        ((p0, t0), (p1, t1))
    } else {
        ((p1, t1), (p0, t0))
    };
    let len = (far - near).length();
    if (near - vp).length() > tol || len.is_nan() || len <= tol {
        return Err(bad);
    }
    Ok(Unblended {
        curve: curve.clone(),
        at_v,
        far: t_far,
        faces: [a, b],
        free,
        on: None,
    })
}

/// Where round `r`'s side rail crosses face `other`'s surface, nearest `vp`: on the edge `Eu`
/// for the cross round (the pin's `calc_rail_int_edgeuse`), past `V` on `other`'s surface
/// continued for the extended one (`calc_rail_int_extended_edgeuse`, whose extended side
/// surface is an analytic face's own surface). The search window on `other` is the hull of
/// its face's box and the feet of the rail's ends and middle, widened by its own size each
/// side; the crossing found is exact.
fn across_side(
    body: &Brep,
    r: &Round,
    other: FaceId,
    vp: Point3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let s = surface(body, other).ok_or(CornerError::Faces)?;
    let (c, over) = (&r.rails[0].0, r.rails[0].1);
    let surf = |e: SurfaceError| match e {
        SurfaceError::Exhausted(x) => CornerError::Exhausted(x),
        SurfaceError::Stopped => CornerError::Stopped,
        _ => refuse(ThreeTwoStep::Crossing {
            point: ThreeTwoPoint::OnLine,
            found: 0,
        }),
    };
    let mut hull = body.face(other).and_then(scx_brep::Face::uv_box);
    for t in [over.min(), 0.5 * (over.min() + over.max()), over.max()] {
        let uv = s
            .invert(c.point(t), None, None, budget, stop)
            .map_err(surf)?
            .into_foot()
            .at;
        let at = Extent2d::from_corners(uv, uv);
        hull = match (hull, at) {
            (Some(h), Some(a)) => Some(h.union(a)),
            (h, a) => h.or(a),
        };
    }
    let hull = hull.ok_or(CornerError::Faces)?;
    let (lo, hi) = (hull.min(), hull.max());
    let pad = hi - lo;
    let se = Extent2d::from_corners(lo - pad, hi + pad).ok_or(CornerError::Faces)?;
    let hits = intersect_curve(c, &over, s, &se, res, budget, stop).map_err(surf)?;
    Ok(hits
        .into_iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Point { point, .. } => Some(point),
            CurveSurfaceHit::Overlap { .. } => None,
        })
        .min_by(|a, b| (*a - vp).length().total_cmp(&(*b - vp).length())))
}

/// `c` over `over` on the round surface `s`: the marched section's pcurve `on` where there is
/// one, else its exact pcurve.
fn on_round(
    c: &Curve,
    s: &Surface,
    on: Option<Curve2>,
    over: Extent1d,
    res: Resolution,
) -> Result<Curve2, CornerError> {
    match on {
        Some(pc) => Ok(pc),
        None => pcurve_of(c, s, over, res).map_err(CornerError::Pcurve),
    }
}

/// `pc`, the pcurve of `c` over `over`, on the parameter `[0, 1]` that [`exact_crv`] and
/// [`oriented`] give `c` from `from`: `(t - a) / (b - a)` from its start, `(b - t) / (b - a)`
/// from its end.
fn unit_from(pc: &Curve2, c: &Curve, over: Extent1d, from: Point3) -> Option<Curve2> {
    let (a, b) = (over.min(), over.max());
    let len = b - a;
    if c.point(a).distance(from) <= c.point(b).distance(from) {
        pc.reparametrized(scx_curve::ParamShift::try_affine(-a, len)?)
    } else {
        pc.reversed()
            .reparametrized(scx_curve::ParamShift::try_affine(b, len)?)
    }
}

/// The pin's role rule (`cross_uses_convex_fillet`) against the rails: where `Eu` is sharp,
/// the cross round is the one of the other convexity (the convex round where `Eu` is
/// concave; the pin's `IsConvexRadialSector` holds for a concave edge, as its swap of the
/// rounds reads it). `size` is the ball's scale the edge's convexity is read at.
fn roles(
    body: &Brep,
    plan: &Plan,
    eu: EdgeId,
    cross: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let bend = plan
        .chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == cross))
        .map(crate::plan::Planned::bend)
        .ok_or_else(|| refuse(ThreeTwoStep::Roles))?;
    match crate::plan::character(body, eu, size, budget, stop) {
        Ok(Character::Sharp(b)) if b != bend => Ok(()),
        // tangent faces at V (WR-597): the rails decide (module docs)
        Ok(Character::Smooth) => Ok(()),
        Err(crate::PlanError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(CornerError::Stopped),
        Ok(Character::Sharp(Bend::Convex | Bend::Concave)) | Err(_) => {
            Err(refuse(ThreeTwoStep::Roles))
        }
    }
}

/// The points of a line or circle `c` on the line through `o` along unit `d`, within `tol`.
pub(super) fn on_line(c: &Curve, o: Point3, d: Vec3, tol: f64) -> Vec<Point3> {
    match c {
        Curve::Line(l) => {
            let (q, w) = (l.origin(), l.direction());
            let n = d.cross(w);
            let nn = n.dot(n);
            if nn <= 1e-24 * w.dot(w) {
                return vec![];
            }
            // the closest points: o + s d and q + t w
            let r = q - o;
            let s = r.cross(w).dot(n) / nn;
            let t = r.cross(d).dot(n) / nn;
            let (a, b) = (o + d * s, q + w * t);
            if (a - b).length() <= tol {
                vec![a]
            } else {
                vec![]
            }
        }
        Curve::Circle(k) => {
            let (centre, z, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
            let dz = d.dot(z);
            if dz.abs() > 1e-9 {
                let p = o + d * ((centre - o).dot(z) / dz);
                if ((p - centre).length() - r).abs() <= tol {
                    vec![p]
                } else {
                    vec![]
                }
            } else if (o - centre).dot(z).abs() <= tol {
                // the line in the circle's plane: a line-circle crossing there
                let x = k.frame().x().as_vec();
                let y = k.frame().y().as_vec();
                let to2 = |p: Point3| {
                    let q = p - centre;
                    Point2::new(q.dot(x), q.dot(y))
                };
                let line = Flat::Line {
                    o: to2(o),
                    d: Vec2::new(d.dot(x), d.dot(y)),
                };
                let circle = Flat::Circle {
                    c: Point2::new(0.0, 0.0),
                    r,
                };
                crossings(line, circle)
                    .into_iter()
                    .map(|p| centre + x * p.x + y * p.y)
                    .collect()
            } else {
                vec![]
            }
        }
        _ => vec![],
    }
}

/// The fill's sides as the pin's `create_corner_blend_in` hands them to `corner_blend_4`
/// (`create_non_rational_curve_with_context`, row `PF5127`): a rational side becomes its
/// cubic non-rational fit within half the tolerance at the same parameter
/// (`approximate_rational_curve`: `approx_nurbs_with_non_rat_crv`, inherited parameters, end
/// tangents kept; certified here, [`fit_within`]); its arc-length reparametrisation
/// (`reparametrize_with_arc_length`) moves only knots of multiplicity at least the degree,
/// which the fit has none of, so it is the fit itself. A non-rational side (weights all one
/// weight: a line, the point side, a polynomial piece) is the side itself, as the pin copies
/// it. The pcurves the fields read stay the exact sides' own: at each parameter the fit is
/// within half the tolerance of the exact side, where the pin drops the fit again.
fn non_rational(
    sides: [&Crv; 4],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Crv; 4], CornerError> {
    let fill = |step: MixedStep| refuse(ThreeTwoStep::Fill { step });
    let mut out: [Crv; 4] = Default::default();
    for (slot, side) in out.iter_mut().zip(sides) {
        let w0 = side
            .seg
            .first()
            .and_then(|s| s.first())
            .map_or(1.0, |q| q[3]);
        let rational = side
            .seg
            .iter()
            .flatten()
            .any(|q| (q[3] - w0).abs() > 4.0 * f64::EPSILON * w0.abs());
        if !rational {
            *slot = side.clone();
            continue;
        }
        let exact = algebra::crv_to_nurbs(side).map_err(fill)?;
        let tangent = |t: f64, at: Approach| {
            exact
                .derivs::<2>(t, at)
                .ok()
                .and_then(|[_, d]| d.iter().all(|x| x.is_finite()).then_some(d))
                .ok_or_else(|| fill(MixedStep::Table))
        };
        let dom = exact.domain();
        let aim = FitAim {
            within: 0.5 * tol,
            degree: 3,
            start: Some(tangent(dom.min(), Approach::Above)?),
            end: Some(tangent(dom.max(), Approach::Below)?),
        };
        let fitted = fit_within(&exact, &aim, budget, stop).map_err(|e| match e {
            FitError::Exhausted(x) => CornerError::Exhausted(x),
            FitError::Stopped(_) => CornerError::Stopped,
            _ => fill(MixedStep::Table),
        })?;
        if fitted.ended != Ended::Within || fitted.bound.is_nan() || fitted.bound > aim.within {
            return Err(fill(MixedStep::Table));
        }
        *slot = nurbs_pieces(&fitted.curve, dom).ok_or_else(|| fill(MixedStep::Table))?;
    }
    Ok(out)
}

/// The pin's rib on the round `r` from `ends[0]` (on its side rail) to `ends[1]` (on `T`),
/// the image of the straight line between their parameters on the round's rational Bezier
/// patch ([`round_patch`]), exactly ([`rib_on_patch`]), on a cylinder and on a torus. `None`
/// for a round that is neither.
fn pin_rib(plan: &Plan, r: &Round, ends: [Point3; 2]) -> Result<Option<Crv>, CornerError> {
    if !matches!(r.surface, Surface::Cylinder(_) | Surface::Torus(_)) {
        return Ok(None);
    }
    let [from, to] = ends;
    let srf = round_patch(plan, r.edge, from, to).map_err(CornerError::Mixed)?;
    let u = |p: Point3| u_of(plan, r.edge, &srf, p).map_err(CornerError::Mixed);
    let (u0, u1) = (u(from)?, u(to)?);
    let (rail, over, _) = &r.rails[0];
    let run = (u(rail.point(over.max()))? - u(rail.point(over.min()))?).abs();
    rib_on_patch(&srf, [u0, u1], run, r.edge).map(Some)
}

/// [`pin_rib`] on a round an earlier pass built (row `PF2005`), read off its face's
/// `surface` (a cylinder or a torus) for the round of `edge`, whose face has its corners at
/// `rim` (the round's run along its straight direction, [`rib_on_patch`]).
fn pin_rib_on(
    surface: &Surface,
    edge: EdgeId,
    ends: [Point3; 2],
    rim: &[Point3],
) -> Result<Crv, CornerError> {
    let [from, to] = ends;
    let srf = patch_of(surface, edge, from, to).map_err(CornerError::Mixed)?;
    let u = |p: Point3| u_on(surface, edge, &srf, p).map_err(CornerError::Mixed);
    let (u0, u1) = (u(from)?, u(to)?);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &p in rim {
        let x = u(p)?;
        (lo, hi) = (lo.min(x), hi.max(x));
    }
    rib_on_patch(&srf, [u0, u1], (hi - lo).max(0.0), edge)
}

/// The pin's rib from `u0` (`v = 0`) to `u1` (`v = 1`) on the round's rational Bezier patch
/// `srf` ([`pin_rib`]), the round running `run` along the patch's `u`: as the pin's
/// `create_uv_curve`, a rib whose ends lie apart along the round by more than 1% of its run
/// is the round's section by the plane through its ends (`fillet_geom::p4`'s plane branch,
/// not an iso-curve); on a cylinder that is the section arc's control points each carried
/// along the axis to its share of the line, the middle one to the ends' mean (an affine
/// image of the arc, in the plane through the ends square to the round as near as the chord
/// lets it: the pin's ellipse on the stair). A rib nearer an iso-curve is the line's exact
/// image (the pin's lifted uv line; `PF3866`'s pocket corners, row `PF5127`). A polynomial
/// section (every weight equal, a chamfer's) is carried either way: there the carried
/// points are the line's exact image too.
///
/// The pin's round holds an arc of 91 degrees or more as two arcs (`conic_data`'s count for
/// a quadratic, the knot `0.5` double), so its rib runs half its parameter over each half
/// arc; here such a rib is the same split: the carried section at its middle (the halves at
/// equal angles), the line's image on each half of the patch (row `PF5207`).
pub(super) fn rib_on_patch(
    srf: &algebra::Srf,
    [u0, u1]: [f64; 2],
    run: f64,
    edge: EdgeId,
) -> Result<Crv, CornerError> {
    let bad = || refuse(ThreeTwoStep::Section { edge });
    let (Some(&h0), Some(&h1), Some(pts)) = (srf.ub.first(), srf.ub.last(), srf.p.first()) else {
        return Err(bad());
    };
    // the pin's `create_uv_curve` test for a uv line that is not an iso-curve: its ends apart
    // by more than 0.01 of the domain in both directions (the section's `v` runs its whole
    // domain here)
    let polynomial = pts.iter().all(|q| Some(q[3]) == pts.first().map(|f| f[3]));
    let crosses = (u1 - u0).abs() > 0.01 * run;
    let carried = srf.du == 1 && h1 > h0 && (polynomial || crosses);
    let Some(rho) = two_arcs(srf) else {
        return rib_piece(srf, [u0, u1], carried, edge);
    };
    let join = |a: Crv, b: Crv| Crv {
        brk: vec![0.0, 0.5, 1.0],
        seg: a.seg.into_iter().chain(b.seg).collect(),
    };
    if carried {
        let whole = rib_piece(srf, [u0, u1], true, edge)?;
        let [a, b] = whole
            .seg
            .first()
            .and_then(|q| halve(q, rho))
            .ok_or_else(bad)?;
        return Ok(join(
            Crv {
                brk: vec![0.0, 1.0],
                seg: vec![a],
            },
            Crv {
                brk: vec![0.0, 1.0],
                seg: vec![b],
            },
        ));
    }
    let n = srf.dv + 1;
    let (mut lo, mut hi) = (Vec::with_capacity(pts.len()), Vec::with_capacity(pts.len()));
    for row in pts.chunks(n) {
        let [a, b] = halve(row, rho).ok_or_else(bad)?;
        lo.extend(a);
        hi.extend(b);
    }
    let half = |p: Vec<algebra::V4>| algebra::Srf {
        du: srf.du,
        dv: srf.dv,
        ub: srf.ub.clone(),
        vb: vec![0.0, 1.0],
        p: vec![p],
    };
    let um = 0.5 * (u0 + u1);
    Ok(join(
        rib_piece(&half(lo), [u0, um], false, edge)?,
        rib_piece(&half(hi), [um, u1], false, edge)?,
    ))
}

/// The weight factor `rho` that brings each half of `srf`'s `v` arcs to its standard form
/// ([`halve`]) where the arcs sweep 91 degrees or more (the pin's two arcs, [`rib_on_patch`]),
/// else `None`: a single rational Bezier patch quadratic in `v`, its middle weight against
/// its end weight `cos(sweep / 2)`.
fn two_arcs(srf: &algebra::Srf) -> Option<f64> {
    let pts = srf.p.first()?;
    let (w0, w1) = (pts.first()?[3], pts.get(1)?[3]);
    let cos = w1 / w0;
    let limit = scx_num::fmath::cos(45.5 * core::f64::consts::PI / 180.0);
    (srf.dv == 2 && srf.p.len() == 1 && cos.is_finite() && cos > 0.0 && cos <= limit)
        .then(|| (2.0 / (1.0 + cos)).sqrt())
}

/// The quadratic rational Bezier `q` (homogeneous, its end weights equal) split at its
/// middle, each half's middle weight scaled by `rho` and its end by `rho^2` so its end
/// weights are equal again (the same curve; the pin's arc halves).
fn halve(q: &[algebra::V4], rho: f64) -> Option<[Vec<algebra::V4>; 2]> {
    let [a, b, c] = [q.first()?, q.get(1)?, q.get(2)?];
    let mix = |x: &algebra::V4, y: &algebra::V4| -> algebra::V4 {
        let [x0, x1, x2, x3] = *x;
        let [y0, y1, y2, y3] = *y;
        [
            0.5 * (x0 + y0),
            0.5 * (x1 + y1),
            0.5 * (x2 + y2),
            0.5 * (x3 + y3),
        ]
    };
    let (ab, bc) = (mix(a, b), mix(b, c));
    let m = mix(&ab, &bc);
    let sc = |x: &algebra::V4, f: f64| -> algebra::V4 { x.map(|v| v * f) };
    let r2 = rho * rho;
    Some([
        vec![*a, sc(&ab, rho), sc(&m, r2)],
        vec![sc(&m, r2), sc(&bc, rho), *c],
    ])
}

/// [`rib_on_patch`] on one rational Bezier patch: the carried section where `carried`, else
/// the line's image.
fn rib_piece(
    srf: &algebra::Srf,
    [u0, u1]: [f64; 2],
    carried: bool,
    edge: EdgeId,
) -> Result<Crv, CornerError> {
    let bad = || refuse(ThreeTwoStep::Section { edge });
    let (Some(&h0), Some(&h1), Some(pts)) = (srf.ub.first(), srf.ub.last(), srf.p.first()) else {
        return Err(bad());
    };
    if carried {
        let n = srf.dv + 1;
        let mut seg = Vec::with_capacity(n);
        for j in 0..n {
            let s = (u0 + (u1 - u0) * j as f64 / srf.dv as f64 - h0) / (h1 - h0);
            let (Some(a), Some(b)) = (pts.get(j), pts.get(n + j)) else {
                return Err(bad());
            };
            seg.push(core::array::from_fn(|k| {
                a.get(k).copied().unwrap_or(0.0) * (1.0 - s) + b.get(k).copied().unwrap_or(0.0) * s
            }));
        }
        return Ok(Crv {
            brk: vec![0.0, 1.0],
            seg: vec![seg],
        });
    }
    let line = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![[u0, 0.0, 0.0, 1.0], [u1, 1.0, 0.0, 1.0]]],
    };
    let fill = |step: MixedStep| refuse(ThreeTwoStep::Fill { step });
    let c = algebra::compose(srf, &line).map_err(fill)?;
    algebra::unit_weights(&c).map_err(fill)
}

/// The plane of a round's cross-section rib between `ends`, the pin's
/// (`fillet_geom::p4::create_uv_curve`'s plane branch, for a rib whose ends are not on one
/// parameter line of the round): through the ends, its normal `(z x d) x d` for the chord's
/// direction `d` and the round's direction `z` at the side end `side` (its uv on the round),
/// so the plane holds the chord and stands as near square to the round as the chord lets
/// it. `z` is a cone's axis (the pin's), else the normal of the round's own section through
/// `side` (the pin's spine tangent there: the plane of the round's `u` parameter line, read
/// through three of its points). Where the ends lie on one section the plane is that
/// section's. `None` for ends closer than `tol`, a section with no plane (three points on a
/// line, as a chamfer's) or a `v` direction not bounded.
fn rib_plane(round: &Surface, ends: [Point3; 2], side: Point2, tol: f64) -> Option<Plane> {
    let chord = ends[1] - ends[0];
    let len = chord.length();
    if len.is_nan() || len <= tol {
        return None;
    }
    let d = chord * (1.0 / len);
    let z = if let Surface::Cone(c) = round {
        c.frame().z().as_vec()
    } else {
        let scx_num::domain::ParamDomain::Bounded(v) = round.domain().v else {
            return None;
        };
        let at = |t: f64| round.point(Point2::new(side.x, t));
        let (a, m, b) = (at(v.min()), at(0.5 * (v.min() + v.max())), at(v.max()));
        (a - m).cross(b - m)
    };
    let normal = z.cross(d).cross(d);
    Frame::new(ends[1], normal, d).map(Plane::new)
}

/// Spans a marched rib is refitted with ([`coarse`]), fewest first.
const RIB_SPANS: [usize; 5] = [8, 16, 32, 64, 128];

/// The marched rib `curve` and its pcurve `pc` on `round`, both over `over`, refitted as the
/// cubics through `n + 1` evenly spaced points of each, for the fewest `n` of [`RIB_SPANS`]
/// whose fit stays within `within` of the march at each span's quarter points (the curve, and
/// the round at the pcurve), with that largest distance; else the march as it is and `0`.
/// The march places a point wherever its polyline leaves the surfaces by its tolerance, so a
/// patch with it for a side takes every one of its points for a knot each way (row `PF1683`:
/// hundreds of spans each way where the pin's patch has tens); the refit keeps the section
/// to its tolerance on a few even spans, as the pin's fitted section (`calc_cross_section`).
fn coarse(
    curve: &Curve,
    pc: &Curve2,
    over: Extent1d,
    round: &Surface,
    within: f64,
) -> (Curve, Curve2, f64) {
    for n in RIB_SPANS {
        let ts: Vec<f64> = (0..=n)
            .map(|k| over.min() + over.length() * (k as f64 / n as f64))
            .collect();
        let p3: Vec<[f64; 3]> = ts
            .iter()
            .map(|&t| {
                let p = curve.point(t);
                [p.x, p.y, p.z]
            })
            .collect();
        let p2: Vec<[f64; 2]> = ts
            .iter()
            .map(|&t| {
                let q = pc.point(t);
                [q.x, q.y]
            })
            .collect();
        let (Some(c3), Some(c2)) = (
            crate::rib_march::cubic(&p3, &ts),
            crate::rib_march::cubic(&p2, &ts),
        ) else {
            continue;
        };
        let (c3, c2) = (Curve::Nurbs(Arc::new(c3)), Curve2::Nurbs(Arc::new(c2)));
        let mut worst = 0.0_f64;
        for w in ts.windows(2) {
            let &[a, b] = w else { continue };
            for f in [0.25, 0.5, 0.75] {
                let t = a + f * (b - a);
                let m = curve.point(t);
                worst = worst
                    .max(c3.point(t).distance(m))
                    .max(round.point(c2.point(t)).distance(m));
            }
        }
        if worst <= within {
            return (c3, c2, worst);
        }
    }
    (curve.clone(), pc.clone(), 0.0)
}

/// The round `r`'s section between `ends` (on its side rail, then on `T`) by the pin's plane
/// ([`rib_plane`]): the closed form where the analytic section has one, else the march
/// between the ends, Sampled ([`Owed::ThreeTwoRib`]).
fn rib(
    r: &Round,
    ends: [Point3; 2],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made, CornerError> {
    let bad = refuse(ThreeTwoStep::Section { edge: r.edge });
    // each end on the round, by its rail's pcurve at the rail's parameter there
    let mut uv_b = [Point2::new(0.0, 0.0); 2];
    for ((slot, (curve, over, pc)), p) in uv_b.iter_mut().zip(&r.rails).zip(ends) {
        // a traced rail is searched over its run; a line or a conic's foot is closed form
        let foot = if let Curve::Nurbs(_) = curve {
            match curve.invert_within(p, Some(over), budget, stop) {
                Ok(i) => curve.foot_within(over, p, i),
                Err(scx_curve::CurveError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(scx_curve::CurveError::Stopped) => return Err(CornerError::Stopped),
                Err(_) => return Err(bad),
            }
        } else {
            *curve.invert(p, None).map_err(|_| bad)?.foot()
        };
        if foot.distance.is_nan() || foot.distance > tol {
            return Err(bad);
        }
        let mut t = foot.at;
        if let Some(period) = curve.domain().period() {
            let mid = 0.5 * (over.min() + over.max());
            t += period * ((mid - t) / period).round();
        }
        *slot = pc.point(t);
    }
    let plane = &rib_plane(&r.surface, ends, uv_b[0], tol).ok_or(bad)?;
    let ps = &Surface::Plane(*plane);
    let mut uv_p = [Point2::new(0.0, 0.0); 2];
    for (slot, p) in uv_p.iter_mut().zip(ends) {
        let foot = ps
            .invert(p, None, None, budget, stop)
            .map_err(|_| bad)?
            .into_foot();
        *slot = foot.at;
    }
    let boxed = |[a, b]: [Point2; 2], grow: f64| {
        let (lo, hi) = (
            Point2::new(a.x.min(b.x), a.y.min(b.y)),
            Point2::new(a.x.max(b.x), a.y.max(b.y)),
        );
        let pad = Vec2::new(grow * (hi.x - lo.x) + 1e-9, grow * (hi.y - lo.y) + 1e-9);
        Extent2d::from_corners(lo - pad, hi + pad)
    };
    let be = boxed(uv_b, 0.25).ok_or(bad)?;
    let pe = boxed(uv_p, 1.0).ok_or(bad)?;
    let reach = 4.0 * tol;
    match analytic::section_by_plane(&r.surface, &be, plane, &pe, res) {
        Closed::Solved(Intersection::Pieces { curves, .. }) => {
            for piece in curves {
                // A near pair's curve is no section to the zone.
                if piece.near > Length::ZERO {
                    continue;
                }
                let curve = piece.curve;
                let mut feet = [0.0; 2];
                let mut near = true;
                for (slot, p) in feet.iter_mut().zip(ends) {
                    match curve.invert(p, None) {
                        Ok(i) if i.foot().distance <= reach => *slot = i.foot().at,
                        _ => near = false,
                    }
                }
                if !near {
                    continue;
                }
                let [ta, mut tb] = feet;
                if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                    let tau = core::f64::consts::TAU;
                    while tb - ta > 0.5 * tau {
                        tb -= tau;
                    }
                    while ta - tb > 0.5 * tau {
                        tb += tau;
                    }
                }
                let Some(over) = Extent1d::new(ta.min(tb), ta.max(tb)).filter(|x| x.length() > 0.0)
                else {
                    continue;
                };
                return Ok(Made {
                    curve,
                    over,
                    sampled: None,
                    on_round: None,
                });
            }
            Err(bad)
        }
        Closed::Solved(_) => Err(bad),
        _ => {
            // The curve and its image on the round are fitted separately.
            // On a procedural blend their mismatch also consumes the
            // allowance for following the trimmed surface back to the rib.
            // Leave room for both fits and the transverse speed ratio.
            let fit_tol = if matches!(&r.surface, Surface::Procedural(p) if p.exact_shared_net().is_some())
            {
                res.approx().mm().min(res.zone().mm() / 32.)
            } else {
                res.approx().mm()
            };
            let march = crate::rib_march::between(
                &r.surface,
                ps,
                [None, None],
                [(ends[0], [uv_b[0], uv_p[0]]), (ends[1], [uv_b[1], uv_p[1]])],
                fit_tol,
                reach,
                None,
                budget,
                stop,
            );
            let m = match march {
                Ok(m) => m,
                Err(Miss::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(Miss::Stopped) => return Err(CornerError::Stopped),
                Err(Miss::Declined) => return Err(bad),
            };
            let [on_round, _] = m.on;
            let (curve, on_round, fit) = coarse(&m.curve, &on_round, m.over, &r.surface, fit_tol);
            let acc = Accuracy::new(Length::from_mm((m.gap + fit).max(f64::EPSILON))).ok_or(bad)?;
            Ok(Made {
                curve,
                over: m.over,
                on_round: Some(on_round),
                sampled: Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled {
                        owed: m.owed.unwrap_or(Owed::ThreeTwoRib),
                    },
                })),
            })
        }
    }
}

/// Whether the 3x2 corner at `v` of the rounds on `edges`, split across the mixed blend's
/// passes (row `BL11`), is the one the second pass builds on the first pass's round (row
/// `PF2005`, [`after`]): `Eu` a sharp convex edge, so the concave round (the first pass's) is
/// the cross round (the pin's `cross_uses_convex_fillet`), and one [`after`] continues past
/// `V` ([`unblended`]: a line, a conic between analytic faces, or a free-form meeting traced
/// on); the concave round a cylinder along a line or a torus along an arc; the common face
/// a plane, or a cylinder along a cylinder concave round or about a torus one's axis. Decided from the asked plan
/// before either pass is drawn; any other split corner keeps
/// [`ThreeTwoStep::SplitAcrossPasses`].
pub(crate) fn splits_buildable(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    edges: [EdgeId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    let Some(c) = plan.corners().iter().find(|c| c.vertex() == v) else {
        return Ok(false);
    };
    let &[eu] = c.others() else {
        return Ok(false);
    };
    let Some(vp) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    let size = body.resolution().approx().mm();
    if unblended(body, eu, vp, size).is_err() {
        return Ok(false);
    }
    let bend = |x: EdgeId| {
        plan.chains()
            .iter()
            .find(|c| c.chain().links().iter().any(|l| l.edge() == x))
            .map(crate::plan::Planned::bend)
    };
    let concave = match (bend(edges[0]), bend(edges[1])) {
        (Some(Bend::Concave), Some(Bend::Convex)) => edges[0],
        (Some(Bend::Convex), Some(Bend::Concave)) => edges[1],
        _ => return Ok(false),
    };
    // the concave round a cylinder or a torus: its axis, through its origin
    let Some((torus, axis, origin)) = crate::runout::run_of(plan, concave)
        .and_then(|(r, _)| r.exact())
        .and_then(|s| match s.surface() {
            Surface::Cylinder(c) => Some((false, c.frame().z(), c.frame().origin())),
            Surface::Torus(t) => Some((true, t.frame().z(), t.frame().origin())),
            _ => None,
        })
    else {
        return Ok(false);
    };
    let (Ok(f0), Ok(f1)) = (run_faces(plan, edges[0]), run_faces(plan, edges[1])) else {
        return Ok(false);
    };
    let Some(top) = f0.iter().copied().find(|f| f1.contains(f)) else {
        return Ok(false);
    };
    // T a plane, or a cylinder along a cylinder finished round (its rail on T a ruling,
    // which `after` crosses in the plane through the ruling and T's axis), or about a torus
    // finished round's axis (its rail on T a circle about the axis, which `after` crosses
    // with the convex round's ruling in closed form)
    match surface(body, top) {
        Some(Surface::Plane(_)) => {}
        Some(Surface::Cylinder(t)) => {
            let a = t.frame().z().as_vec();
            let along = a.cross(axis.as_vec()).length() <= size;
            let off = origin - t.frame().origin();
            let on_axis = (off - a * off.dot(a)).length() <= size;
            if !(along && (!torus || on_axis)) {
                return Ok(false);
            }
        }
        _ => return Ok(false),
    }
    // Eu sharp and convex: the pin's cross round is then the concave one
    match crate::plan::character(body, eu, size.max(1e-3), budget, stop) {
        Ok(Character::Sharp(Bend::Convex)) => Ok(true),
        Err(crate::PlanError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(CornerError::Stopped),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// The second pass's 3x2 corner (row `PF2005`): the convex round on `edge` ends at `w` on
/// the face `round`, the concave round the first pass built, whose cut by the convex round's
/// side face (the arc `w`-`fv0`) left `edge` sharp there. As the pin's one-pass
/// `make_3x2_mixed_corner_topology` builds it: the finished round is the cross round, its
/// rails as the first pass left them (on `T` through `w`, on its side face to `fv0` on `Eu`);
/// `fv1` is the convex round's rail on `T` across the finished round's, `fv2` its side rail
/// across `Eu`'s line past `V`, or on a curved `Eu` across the other face's surface, read
/// along `Eu`'s continuation past `fv0` (as [`corner`]'s: the curve itself, or a free-form
/// meeting traced on, row `PF2004`); the convex round runs on to the rib `fv1`-`fv2` (a
/// traced round's rails already run past `w`, their run's own continuation), the finished
/// round is cut along its rib `fv1`-`fv0` (a contact on it), the side face takes `Eu`'s
/// continuation `fv2`-`fv0`, and the pin's three-sided patch fills between, as [`corner`]
/// builds it. The arc collapses onto `fv0` and goes; the finished round's rail on `T`
/// re-ends at `fv1`. Only the shape [`splits_buildable`] passes reaches here: a cylinder or a
/// torus for the finished round, `T` a plane, or a cylinder along a cylinder round (its rail
/// on `T` a ruling, the convex round's rail crossed in the plane through the ruling and
/// `T`'s axis) or about a torus round's axis (its rail on `T` a circle about the axis, the
/// convex round's ruling crossed with the circle's plane).
///
/// # Errors
///
/// As [`corner`]'s: [`ThreeTwoStep::Faces`] where the faces at `w` are not the corner's,
/// [`ThreeTwoStep::Crossing`] where a crossing is missing, [`ThreeTwoStep::Section`] or
/// [`ThreeTwoStep::Fill`] where a rib or the patch is not made, [`CornerError::Trim`] and
/// [`CornerError::Pcurve`].
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn after(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<crate::BlendFace>],
    w: VertexId,
    round: FaceId,
    tolerance: Length,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let faces_bad = || refuse(ThreeTwoStep::Faces);
    let c = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == w)
        .ok_or_else(|| refuse(ThreeTwoStep::NotThreeTwo { vertex: w }))?;
    let (&[edge], others) = (c.blended(), c.others()) else {
        return Err(refuse(ThreeTwoStep::NotThreeTwo { vertex: w }));
    };
    let fins = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let line_of = |e: EdgeId| -> Option<(Curve, Extent1d)> {
        match body.edge(e)?.shape() {
            EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
            EdgeShape::Collapsed => None,
        }
    };
    // the round's faces: T, shared with the finished round along its rail, and the side
    let run = run_faces(plan, edge).map_err(CornerError::Mixed)?;
    let at_round: Vec<EdgeId> = others
        .iter()
        .copied()
        .filter(|&x| fins(x).contains(&round))
        .collect();
    let [x0, x1] = at_round[..] else {
        return Err(faces_bad());
    };
    let (rail_t, arc, top, side) = {
        let t_of = |x: EdgeId| run.iter().copied().find(|f| fins(x).contains(f));
        match (t_of(x0), t_of(x1)) {
            (Some(a), Some(b)) if a != b => (x0, x1, a, b),
            _ => return Err(faces_bad()),
        }
    };
    let (rail_t, arc, top, side) = if Some(side) == run.iter().copied().find(|&f| f != top) {
        (rail_t, arc, top, side)
    } else {
        (arc, rail_t, side, top)
    };
    // T a plane, or a cylinder ([`splits_buildable`]): for a cylinder no plane of T, its
    // rails crossed in the plane through the finished round's ruling and T's axis
    let frame = match surface(body, top) {
        Some(Surface::Plane(top_plane)) => Some(*top_plane.frame()),
        Some(Surface::Cylinder(_)) => None,
        _ => return Err(faces_bad()),
    };
    // fv0: the arc's end away from w, where the finished round's side rail meets Eu
    let fv0_id = body
        .edge(arc)
        .and_then(|a| a.ends().into_iter().find(|&x| x != w))
        .ok_or_else(faces_bad)?;
    let fv0 = body.vertex(fv0_id).ok_or_else(faces_bad)?.point();
    // Eu: the edge at fv0 on the side face that is not the arc, a line
    let eu = body
        .vertex(fv0_id)
        .ok_or_else(faces_bad)?
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&x| x != arc && fins(x).contains(&side) && !fins(x).contains(&round))
        .ok_or_else(faces_bad)?;
    let Some((t_curve, t_over)) = line_of(rail_t) else {
        return Err(faces_bad());
    };
    // Eu at fv0, where the first pass re-ended it: a line, a conic between analytic faces, or
    // a free-form curve continued past fv0 by its faces' meeting (row PF2004's route)
    let mut un = unblended(body, eu, fv0, tol)?;
    let floor = un
        .faces
        .iter()
        .copied()
        .find(|&f| f != side)
        .ok_or_else(faces_bad)?;

    // the convex round's face end at w and its rails
    let at = ends_at(all, w);
    let [x] = at[..] else {
        return Err(CornerError::Faces);
    };
    let f = face_at(all, x)?;
    if f.edge != edge {
        return Err(CornerError::Faces);
    }
    let rail = |face: FaceId| {
        f.rails
            .iter()
            .find(|r| r.face == face)
            .map(|r| (r.curve.clone(), r.over, r.on_blend.clone()))
            .ok_or(CornerError::Faces)
    };
    let on_top = f
        .rails
        .iter()
        .find(|r| r.face == top)
        .cloned()
        .ok_or(CornerError::Faces)?;
    let re = Round {
        edge,
        at: x,
        side,
        surface: f.surface.clone(),
        rails: [rail(side)?, rail(top)?],
        on_top,
    };
    let round_face = body.face(round).ok_or_else(faces_bad)?;
    let round_surface = round_face.surface().clone();
    let round_rim: Vec<Point3> = round_face
        .uses()
        .flat_map(|u| u.edge().ends())
        .filter_map(|v| body.vertex(v).map(scx_brep::Vertex::point))
        .collect();

    // fv1: the rails' crossing on T, the convex round's and the finished round's; in closed
    // form where both are lines or circles in T, else the convex round's traced rail across
    // the finished round's line
    let no_fv1 = || {
        refuse(ThreeTwoStep::Crossing {
            point: ThreeTwoPoint::Crossing,
            found: 0,
        })
    };
    let wp = body.vertex(w).ok_or_else(faces_bad)?.point();
    let flats = frame.and_then(|frame| {
        let fc = flat(&t_curve, &frame, tol)?;
        let fe = flat(&re.rails[1].0, &frame, tol)?;
        Some((frame, fc, fe))
    });
    if frame.is_some_and(|frame| flat(&t_curve, &frame, tol).is_none()) {
        return Err(no_fv1());
    }
    // on a cylinder T about a torus finished round's axis: the finished round's rail on T a
    // circle about the axis, the convex round's a ruling, crossing where the ruling meets
    // the circle's plane
    let about_axis = match (frame, &t_curve, &re.on_top.curve) {
        (None, Curve::Circle(k), Curve::Line(r)) => Some((*k, *r)),
        _ => None,
    };
    let fv1 = if let Some((frame, fc, fe)) = flats {
        let mut fv1s: Vec<Point3> = crossings(fc, fe)
            .into_iter()
            .filter_map(|p| lift(&t_curve, fc, &frame, p))
            .filter(|&p| inside(&(t_curve.clone(), t_over), p, tol))
            .collect();
        fv1s.sort_by(|a, b| (*a - wp).length().total_cmp(&(*b - wp).length()));
        *fv1s.first().ok_or_else(no_fv1)?
    } else if let Some((k, r)) = about_axis {
        let (c, n) = (k.frame().origin(), k.frame().z().as_vec());
        let den = r.direction().dot(n);
        if !den.is_finite() || den == 0.0 {
            return Err(no_fv1());
        }
        let p = r.origin() + r.direction() * ((c - r.origin()).dot(n) / den);
        if ((p - c).length() - k.radius().mm()).abs() > tol
            || !inside(&(t_curve.clone(), t_over), p, tol)
        {
            return Err(no_fv1());
        }
        p
    } else {
        let Curve::Line(line) = &t_curve else {
            return Err(no_fv1());
        };
        // the plane the rail is crossed in: T's own, or on a cylinder T the plane through
        // the ruling and the axis, whose normal there is T's along the whole ruling
        let frame = match (frame, surface(body, top)) {
            (Some(frame), _) => frame,
            (None, Some(Surface::Cylinder(t))) => {
                let (c, a) = (t.frame().origin(), t.frame().z().as_vec());
                let r = line.origin() - c;
                Frame::new(line.origin(), r - a * r.dot(a), line.direction()).ok_or_else(no_fv1)?
            }
            _ => return Err(no_fv1()),
        };
        let p = across_line(&re.on_top, line, &frame, wp, tol, budget, stop)?.ok_or_else(no_fv1)?;
        if !inside(&(t_curve.clone(), t_over), p, tol) {
            return Err(no_fv1());
        }
        p
    };
    // fv2: the convex round's side rail across Eu's line, or across the other face's surface
    // past fv0 (the pin's `calc_rail_int_extended_edgeuse`), behind fv0 along Eu
    let no_fv2 = || {
        refuse(ThreeTwoStep::Crossing {
            point: ThreeTwoPoint::OnLine,
            found: 0,
        })
    };
    let fv2 = if let Some((d, _)) = un.line() {
        on_line(&re.rails[0].0, fv0, d, tol)
            .into_iter()
            .filter(|p| (*p - fv0).dot(d) < -tol)
            .min_by(|a, b| (*a - fv0).length().total_cmp(&(*b - fv0).length()))
            .ok_or_else(no_fv2)?
    } else {
        let p = across_side(body, &re, floor, fv0, res, budget, stop)?.ok_or_else(no_fv2)?;
        if un.free {
            un = un.continued(body, eu, fv0, [fv0, p], tol, res, budget, stop)?;
        }
        match un.along(p, fv0, tol, budget, stop) {
            Some((p, s, _)) if s < -tol => p,
            _ => return Err(no_fv2()),
        }
    };
    if (fv1 - fv0).length() <= tol || (fv1 - fv2).length() <= tol {
        return Err(refuse(ThreeTwoStep::NoRoom));
    }

    // the ribs from fv1: on the convex round to fv2 (the pin's on a cylinder or torus, else
    // its section by the pin's plane), on the finished round to fv0
    let section = |e: EdgeId| refuse(ThreeTwoStep::Section { edge: e });
    let (side_e, rec_e, on_e) = rib_from(plan, &re, fv2, fv1, tol, res, budget, stop)?;
    let side_c = oriented(
        Some(pin_rib_on(&round_surface, edge, [fv0, fv1], &round_rim)?),
        fv1,
    )
    .ok_or_else(|| section(edge))?;
    let side_l = match un.line() {
        Some(_) => Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![algebra::point(fv2, 1.0), algebra::point(fv0, 1.0)]],
        },
        None => un
            .piece(fv2, fv0, tol, budget, stop)
            .ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?,
    };
    let side_p = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(fv0, 1.0), algebra::point(fv0, 1.0)]],
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?;
    let fill = |step: MixedStep| refuse(ThreeTwoStep::Fill { step });
    let as_curve = |c: &Crv| -> Result<Curve, CornerError> {
        Ok(Curve::Nurbs(Arc::new(
            to_curve(c).map_err(CornerError::Mixed)?,
        )))
    };
    let (curve_e, curve_c) = (as_curve(&side_e)?, as_curve(&side_c)?);
    let curve_l = match un.line() {
        Some(_) => {
            Curve::Line(Line::new(fv2, fv0 - fv2).map_err(|_| refuse(ThreeTwoStep::NoRoom))?)
        }
        None => as_curve(&side_l)?,
    };
    let support = body.face(side).ok_or(CornerError::Faces)?.surface().clone();
    // the contact's pcurve on the side face: a traced continuation's own (row PF2004), else
    // found in closed form
    let on_support = if un.on.is_some() {
        un.pcurve_on(side, fv2, fv0, tol, budget, stop)
            .ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?
    } else {
        pcurve_of(&curve_l, &support, unit, res).map_err(CornerError::Pcurve)?
    };
    let on_c = pcurve_of(&curve_c, &round_surface, unit, res).map_err(CornerError::Pcurve)?;
    let on = [
        Some((
            Arc::new(re.surface.clone()),
            on_round(&curve_e, &re.surface, on_e.clone(), unit, res)?,
        )),
        None,
        Some((Arc::new(round_surface.clone()), on_c.clone())),
        Some((Arc::new(support.clone()), on_support.clone())),
    ];
    // the pin's fill: every side non-rational, blended in Euclidean space (row PF5127)
    let [ne, np, nc, nl] = non_rational([&side_e, &side_p, &side_c, &side_l], tol, budget, stop)?;
    let srf = pin_fill(
        [&ne, &np, &nc, &nl],
        on.clone(),
        FieldFit::PinKnots,
        FillBlend::Euclidean,
    )
    .map_err(fill)?;
    // refined and its side rows projected into the sides' tangent planes (WR-547, PF1119)
    let face = Surface::Nurbs(Arc::new(tangent_to_sides(&srf, &on).map_err(fill)?));
    // perf: as [`corner`]'s, a curved Eu or a traced convex round reads the patch's normal
    // against each side's support at 7 points a side; the plane wall keeps its old work
    let straight = un.line().is_some() && !matches!(re.rails[1].0, Curve::Nurbs(_));
    if !straight {
        folded(&face, &on)?;
    }
    // tangent to the rounds only to the fields' fit: Sampled, as [`corner`]'s; a marched rib
    // keeps its own record ([`Owed::ThreeTwoRib`])
    let acc = Accuracy::new(tolerance).ok_or(CornerError::Patch)?;
    let fitted = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let iso = |a: [f64; 2], b: [f64; 2]| -> Result<Curve2, CornerError> {
        Line2::new(Point2::new(a[0], a[1]), Vec2::new(b[0] - a[0], b[1] - a[1]))
            .map(Curve2::Line)
            .map_err(|_| refuse(ThreeTwoStep::NoRoom))
    };

    // the convex round's rails: on T to fv1, on the side face on to fv2; a traced rail runs
    // past w (its run's own continuation) and keeps its pcurves
    let f = face_at(all, re.at)?;
    let s = f.surface.clone();
    for rail in &mut f.rails {
        let p = if rail.face == top {
            fv1
        } else if rail.face == side {
            fv2
        } else {
            return Err(CornerError::Faces);
        };
        if let Curve::Nurbs(_) = rail.curve {
            trim_traced(rail, re.at.2, p, tol, edge, budget, stop)?;
        } else {
            trim_to(body, &s, rail, re.at.2, p, res, tol, edge)?;
        }
    }
    let on_blend = on_round(&curve_e, &f.surface, on_e, unit, res)?;
    if let Some(end) = f.ends.get_mut(re.at.2) {
        *end = FaceEnd::Rounded {
            vertex: w,
            slot: 1,
            rib: Rib {
                curve: curve_e,
                over: unit,
                on_blend,
                on_face: None,
                sampled: Some(rec_e.unwrap_or(fitted)),
                grown: None,
                stands: None,
                standoff: None,
                corner: None,
            },
        };
    }
    // the finished round cut along its rib fv1 to fv0, and the side fv2 to fv0 on the side
    let cut = Contact {
        face: round,
        on_corner: iso([0.0, 0.0], [0.0, 1.0])?,
        on_face: on_c,
        curve: curve_c,
        over: unit,
    };
    let contact = Contact {
        face: side,
        on_corner: iso([1.0, 0.0], [1.0, 1.0])?,
        on_face: on_support,
        curve: curve_l,
        over: unit,
    };
    Ok(Solved {
        faces: vec![CornerFace {
            vertex: w,
            surface: face,
            ribs: vec![(1, iso([0.0, 0.0], [1.0, 0.0])?)],
            like: re.at,
            sides: SidesFrom::Rib,
            contacts: vec![cut, contact],
            seams: Vec::new(),
            pole: true,
        }],
        points: vec![
            (fv0, vec![round, side]),
            (fv2, vec![side]),
            (fv1, vec![top, round]),
        ],
    })
}

/// A rib from `fv1` ([`rib_from`]): its pieces, a marched section's record, and its pcurve
/// on the round where it was marched.
type RibFrom = (Crv, Option<Arc<Recorded>>, Option<Curve2>);

/// Round `r`'s rib from `fv1` to `end`: the pin's on a cylinder or torus round, else the
/// round's section by the pin's plane through the rib's ends ([`rib`]), with a marched
/// section's record and its pcurve on the round moved onto the rib's `[0, 1]` from `fv1`.
#[allow(clippy::too_many_arguments)]
fn rib_from(
    plan: &Plan,
    r: &Round,
    end: Point3,
    fv1: Point3,
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RibFrom, CornerError> {
    let section = || refuse(ThreeTwoStep::Section { edge: r.edge });
    let (c, rec, on) = if let Some(c) = pin_rib(plan, r, [end, fv1])? {
        (Some(c), None, None)
    } else {
        let m = rib(r, [end, fv1], tol, res, budget, stop)?;
        let on = match m.on_round {
            Some(pc) => Some(unit_from(&pc, &m.curve, m.over, fv1).ok_or_else(section)?),
            None => None,
        };
        (exact_crv(&m.curve, m.over), m.sampled, on)
    };
    let c = oriented(c, fv1).ok_or_else(section)?;
    Ok((c, rec, on))
}

/// Where the traced rail `rail`, in the plane of `frame`, crosses `line` (in the same
/// plane), from `near`: Newton on the rail's signed distance from the line within the
/// plane, started at the rail's foot of `near` and kept to its run; `None` where it does not
/// close to `tol` (the rail runs along the line, or leaves its run).
fn across_line(
    rail: &crate::FaceRail,
    line: &Line,
    frame: &Frame,
    near: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let d = line.direction();
    let m = frame.z().as_vec().cross(d);
    let mm = m.length();
    if mm.is_nan() || mm <= 0.0 {
        return Ok(None);
    }
    let m = m * (1.0 / mm);
    let (mut t, _) = crate::turn::rail_foot(rail, near, budget, stop)?;
    let (lo, hi) = (rail.over.min(), rail.over.max());
    for _ in 0..32 {
        let j = rail.curve.jet::<1>(t, Approach::Above);
        let g = (j.point - line.origin()).dot(m);
        if g.abs() <= 0.5 * tol {
            return Ok(Some(j.point));
        }
        let dg = j.d[0].dot(m);
        if dg.is_nan() || dg == 0.0 {
            return Ok(None);
        }
        t -= g / dg;
        if !(lo..=hi).contains(&t) {
            return Ok(None);
        }
    }
    Ok(None)
}

impl scx_brep::Located for ThreeTwoStep {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotThreeTwo { vertex } => vertex.loci(),
            Self::UnblendedNotLine { edge }
            | Self::Section { edge }
            | Self::PastSideExtension { edge, .. } => edge.loci(),
            Self::SplitAcrossPasses { edges } => edges.loci(),
            Self::Faces
            | Self::Crossing { .. }
            | Self::Sides
            | Self::Roles
            | Self::NoRoom
            | Self::Fill { .. }
            | Self::Folded { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    /// A marched rib refits on the fewest even spans that keep to the march (row
    /// `PF1683`): a straight section on a plane takes the first count, its fit within
    /// rounding of the march and of the plane; a tolerance nothing meets keeps the march.
    #[test]
    fn a_marched_rib_refits_on_few_even_spans() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .expect("a frame");
        let plane = Surface::Plane(Plane::new(frame));
        let a = Point3::new(0.3, -0.2, 0.0);
        let b = Point3::new(2.0, 1.5, 0.0);
        let curve = Curve::Line(Line::new(a, b - a).expect("a line"));
        let (ua, ub) = (Point2::new(a.x, a.y), Point2::new(b.x, b.y));
        let pc = Curve2::Line(Line2::new(ua, ub - ua).expect("a line"));
        let over = Extent1d::new(0.0, 1.0).expect("a range");
        let (c, p, fit) = coarse(&curve, &pc, over, &plane, 1e-9);
        assert!(matches!(c, Curve::Nurbs(_)) && matches!(p, Curve2::Nurbs(_)));
        assert!(fit <= 1e-12, "{fit}");
        if let Curve::Nurbs(n) = &c {
            // the cubic through 9 even points: 4 + 5 + 4 knots
            assert_eq!(n.knots().len(), 13);
        }
        let (c, _, fit) = coarse(&curve, &pc, over, &plane, -1.0);
        assert!(matches!(c, Curve::Line(_)) && fit == 0.0);
    }

    use super::*;
    use scx_curve::Circle;
    use scx_num::frame::Sense;

    /// A circle `Eu` of radius 2 whose edge runs from `V` at angle -3 to -2: a point at
    /// angle 3 (the principal turn of -3.28) is past `V` on the extension, one at -2.5 on
    /// the edge, and the piece between them crosses the circle's seam.
    #[test]
    fn a_circle_eu_reads_points_past_v_across_its_seam() {
        let circle =
            Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).expect("circle");
        let curve = Curve::Circle(circle);
        let un = Unblended {
            curve: curve.clone(),
            at_v: -3.0,
            far: -2.0,
            faces: [FaceId::from_raw(0), FaceId::from_raw(1)],
            free: false,
            on: None,
        };
        let tol = 1e-9;
        let vp = curve.point(-3.0);
        let past = curve.point(3.0);
        let on = curve.point(-2.5);
        let (_, s, inside) = un
            .along(past, vp, tol, &mut Budget::unlimited(), &Stop::new())
            .expect("past");
        assert!(!inside && s < 0.0, "{s}");
        let (_, s, inside) = un
            .along(on, vp, tol, &mut Budget::unlimited(), &Stop::new())
            .expect("on");
        assert!(inside && s > 0.0, "{s}");
        assert!(un.line().is_none());
        let piece = un
            .piece(past, on, tol, &mut Budget::unlimited(), &Stop::new())
            .expect("piece");
        let ends = [0.0, 1.0].map(|t| algebra::project(algebra::eval(&piece, t).expect("end")));
        assert_eq!(ends, [past, on]);
        // the piece runs through V, not the long way round
        let mid = algebra::project(algebra::eval(&piece, 0.5).expect("mid"));
        assert!((mid - curve.point(-2.8916)).length() < 0.05, "{mid:?}");
    }
}
