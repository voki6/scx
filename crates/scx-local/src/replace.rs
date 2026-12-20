// Written for solidcorex. Apache-2.0.
//! Faces given new surfaces with the body closed around them (research 78 LO3, R11, R12):
//! [`replace_faces`] for analytic and NURBS faces among analytic and NURBS neighbours,
//! tangent meets included (`LO3n`).
//!
//! The faces, edges, vertices and loops stay (but for a vertex split or cap, below); only
//! geometry moves. With `G` the replaced
//! faces and `S'(f)` each face's surface after the replacement (the new one on `G`, the old
//! one elsewhere):
//!
//! 1. Each new surface is oriented by the old face: a sphere or torus keeps the old one's
//!    sense (its side is its own, away from its centre or its tube's); any other is reversed
//!    where its normal at the face's first vertex points against the old surface's (the pin's
//!    WR-777 took the old face's middle; a vertex is on both closed forms here).
//! 2. Every edge with a fin on `G` gets its curve from the closed-form intersection of its
//!    two faces' new surfaces over a work box (the body's box grown by its diagonal and by how
//!    far the faces move; an offset's faces each over their own box grown by their margin, as
//!    the pin meets them, row `PF4379`): closed form ([`scx_ssi::analytic::intersect`]) for two analytic
//!    surfaces where one holds, else traced ([`scx_ssi::general::intersect`]) and held to
//!    the boolean's bar, every branch certified within the resolution's approximation
//!    tolerance. A seam becomes the new surface's iso line at its `u` start (or where the old
//!    seam stood on the old surface, if that had the same axis and zero angle): a cylinder's
//!    or cone's ruling, a sphere's meridian, a ring torus's meridian or, for the seam that
//!    runs along `u`, its parallel. A pole (a collapsed edge) stays collapsed at its vertex.
//! 3. Every vertex of an edge so changed is put where one of its edges' curves meets a
//!    surface of one of its faces that the curve is not on ([`intersect_curve`]): an
//!    unchanged edge first, then a seam, then a new edge; the hit nearest the old point. It
//!    must then lie on every one of its faces' surfaces. A crossing hit beats a tangent one
//!    (a fillet's end meets its side tangentially along the old edge's curve, which crosses
//!    the other face cleanly); a NURBS-on-NURBS or undecided hit is passed over. A vertex whose every edge is a seam
//!    or pole of one replaced face is that face's own point: a sphere's pole on the old
//!    one's side, a cone's apex, the crossing of a ring torus's seams.
//!
//! **Rigid carry (LO3s).** [`move_faces`](crate::move_faces) passes its rigid map with the
//! faces it moves: an edge between two of them is the old edge under the map, and a vertex
//! all of whose faces it moves is the old point under the map, with no intersection. A body
//! moved whole is the moved body to the bit, and a blend moved with its tangent sides keeps
//! its tangent edges without meeting them again.
//!
//! **Given edges (row `PF81`).** [`replace_faces_given`] takes the new curves of some changed
//! edges from its caller, who has put each on both its faces' new surfaces (an offset's smooth
//! edge: the edge moved along the normal its two faces share, as the pin's tangent sectors
//! are extended, not met). Such an edge is not met again, and its curve is a vertex's
//! candidate as a carried one is. Two surfaces tangent along an edge have no transverse
//! section there, and a trace of them never closes.
//! 4. Every edge of a moved vertex gets its interval between its new ends, its curve turned
//!    to run as the old one did (where the turn is square to the old direction, as along a
//!    tangent meet, by the arc nearer the old edge's middle); a closed edge takes a full turn.
//! 5. The touched faces get pcurves: exact ones ([`Draft::write_pcurves`]) among analytic
//!    geometry, fitted ones ([`Draft::write_pcurves_fitting`]) on a NURBS face or along a
//!    traced edge. The edges touched are healed across ([`Draft::heal`], every other edge
//!    protected), and the draft finishes.
//!
//! **Vertex cap (row `PT16c`).** Where step 3 finds no point on every face of a vertex
//! (a cone on a ledge beside a plane tangent to a cylinder, offset), a work that takes
//! Sampled results caps the gap as the pin does: the vertex becomes the corners of a plane
//! face whose sides close each face's loop between its edges' new ends ([`cap`]). It and the
//! split below are the changes here that add faces, edges and vertices; its sides are
//! recorded Sampled.
//!
//! **Vertex split (row `LO15`).** Before the cap: where four plane faces met at the vertex
//! and their new planes do not, the vertex becomes two joined by a new edge on two opposite
//! faces' planes, the one pair whose corners bound the cone the old edges spanned, as the
//! pin's extended offset rebuilds a pyramid's apex ([`split`]). It is exact. A kept face on
//! a net that lies on a plane, with a pole at a vertex of a replaced face, moves as that
//! plane first ([`continued`], the pin's `continued_planes`): the net cannot be continued
//! across its pole to a split's new vertex.
//!
//! Analytic extension is the identity. A bounded NURBS surface on a replaced face or around
//! a touched edge is extended by its width on each side ([`scx_surface::extend`], the same
//! surface on its own domain) so that sections and hits may leave the old patch; a face
//! whose pcurves stay inside its own domain keeps its own surface. Procedural surfaces stay
//! refused ([`ReplaceUnsupported::Procedural`]). Each
//! stage checks its own result and says a [`LocalDefect`] when it fails; the result contract
//! is not run (research 78 R11). The input is read only, so a refusal leaves it as it was.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NotHonoured, Report, Warning, WarningKind};
use scx_brep::seam::seam_frame;
use scx_brep::{Absent, Brep, EdgeGeom, EdgeId, EdgeShape, Entity, Face, FaceId, VertexId};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line, Part};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, BoundSite, Cert, Claim, Mark, Method, Owed, Proofs, Reads, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::tol::within_coincidence_tol;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_planar::{LoopId, PlanarError, Region};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, GivenPcurve, Intersection, IntersectionCurve};
use scx_ssi::general::{self, End, Ends, NodeKind, OnSurface};
use scx_surface::{
    Aim, Closed, ContinueAs, CurveSurfaceHit, GapError, PcurveError, Procedural, Short, Surface,
    SurfaceError, curve_surface_gap, intersect_curve, pcurve_standing, standing_rounding,
};

use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};

mod cap;
impl scx_brep::Located for ReplaceRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Repeated { face }
            | Self::ConePastApex { face }
            | Self::SeamOpens { face }
            | Self::LoopsCross { face }
            | Self::LoopCrossesItself { face }
            | Self::LoopsUnchecked { face } => face.loci(),
            Self::ClosesBand { faces } | Self::GapDoesNotClose { faces } => faces.loci(),
            Self::SeamPassed { vertex } => vertex.loci(),
            Self::EndsPassed { edge } => edge.loci(),
        }
    }
}

impl scx_brep::Located for ReplaceUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Procedural { face } | Self::Seam { face } | Self::Orientation { face } => {
                face.loci()
            }
            Self::Section { edge, cause } => [edge.loci(), cause.at().loci()].concat(),
            Self::Undecided { vertex } | Self::NodeRunPastLimit { vertex } => vertex.loci(),
            Self::ClosedTraced { edge }
            | Self::KeptEdgeUnproved { edge }
            | Self::Collapsed { edge }
            | Self::NonManifold { edge } => edge.loci(),
        }
    }
}

#[cfg(test)]
mod closure_tests;
mod continued;
mod flip;
mod kept;
mod nodes;
mod reach;
mod saddle_end;
mod split;
mod step;
mod touch;
use crate::feet::Feet;
use crate::loops::{
    BoxVerdict, Lobes, loops_apart, plane_held_loops, plane_loops, uv_boxes_apart, uv_loops,
};

/// Nothing is skipped by a replacement: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Replaced {}

impl scx_brep::op::NoSkips for Replaced {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// Why a replacement is refused: the input asks for a body that cannot be closed.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReplaceRefusal {
    /// A face is named twice.
    Repeated {
        /// The face.
        face: FaceId,
    },
    /// A vertex of the face would lie at or past its new cone's apex (the pin's #21188).
    ConePastApex {
        /// The face on the cone.
        face: FaceId,
    },
    /// The face has a seam and its new surface does not close around it.
    SeamOpens {
        /// The face.
        face: FaceId,
    },
    /// A closed edge between these faces would shrink to a point (the pin's #19904).
    ClosesBand {
        /// The edge's faces.
        faces: Vec<FaceId>,
    },
    /// The new surfaces do not meet these faces' neighbours where the edges and vertices
    /// can follow: no curve or point through the new ends, an edge whose ends cross, or a
    /// vertex off one of its surfaces.
    GapDoesNotClose {
        /// The faces around the gap.
        faces: Vec<FaceId>,
    },
    /// Two loops of a face, each met again on its own, cross or touch in the result (in the
    /// plane's coordinates, or a curved face's uv): two holes widened until they overlap,
    /// say (tasks `CO29`, `CO29b`). The faces' walls would need trimming against each
    /// other, which a replacement does not do. Refused by [`replace_faces`], the face move
    /// and draft where the crossing is not rebuilt
    /// ([`resolve_crossing_loops`](crate::resolve_crossing_loops)); the offset's replacements
    /// leave such loops for their caller to judge.
    LoopsCross {
        /// The face.
        face: FaceId,
    },
    /// One loop of a face crosses or touches itself in the result: a slot's floor moved
    /// out through the far wall, say, so the cap's loop runs across itself (task `CO32d`).
    /// The body would need cutting in two, which a replacement does not do. Refused where
    /// [`LoopsCross`](Self::LoopsCross) is.
    LoopCrossesItself {
        /// The face.
        face: FaceId,
    },
    /// A plane face whose loops touch at a vertex could not be judged there, or a curved
    /// face's loops could not be told apart in its uv within the check's budget:
    /// the enclosures of its pcurves still meet after
    /// it has cut them into as many pieces as it holds, while no two pieces are yet as
    /// small as the zone (task `CO29d`). Refused where
    /// [`LoopsCross`](Self::LoopsCross) is, since an unchecked face may hide a crossing.
    LoopsUnchecked {
        /// The face.
        face: FaceId,
    },
    /// The end of a seam on a rim of several arcs was passed by the rim's next vertex: a
    /// notch beside the seam grew over it. The rim itself still stands (the two arcs that
    /// meet at the seam's end are together longer than what it lost), so the same
    /// replacement may close with the seam elsewhere on the rim
    /// ([`Region::Features`](scx_brep::seam::Region::Features)).
    SeamPassed {
        /// The seam's end.
        vertex: VertexId,
    },
    /// The new ends of an arc passed each other: the stretch of its rim between them is
    /// consumed, as where two notches grow into each other (PF1747, the pin's `Winds`). The
    /// rim would need cutting where they meet, a change of the body's topology, which a
    /// replacement does not make.
    EndsPassed {
        /// The arc.
        edge: EdgeId,
    },
}

/// What a replacement does not do yet.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum ReplaceUnsupported {
    /// A replaced face's new surface or a neighbour is procedural (a revolution or an
    /// extrusion): no surface intersection reads its net yet (research 75 §13.27).
    Procedural {
        /// The face.
        face: FaceId,
    },
    /// The general surface intersection of a pair with a NURBS side, or of an analytic
    /// pair with no closed form here, could not answer:
    /// its own cause, or `Uncertified` for a branch whose certificate is looser than half
    /// the zone.
    Section {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: SsiError,
    },
    /// No curve at the vertex was found to meet a surface there, and a curve-surface
    /// intersection that could have was not decided (a NURBS curve on a NURBS surface, or a
    /// root not certified at the resolution).
    Undecided {
        /// The vertex.
        vertex: VertexId,
    },
    /// A vertex at a crossing node of a traced section, where two surfaces are tangent, whose
    /// accuracy would have to cover the node run of the crossings there past
    /// [`MAX_ACCURACY_RATIO`](scx_num::consts::MAX_ACCURACY_RATIO) times the resolution's
    /// zone ([`NodeRun`], row PF2491).
    NodeRunPastLimit {
        /// The vertex.
        vertex: VertexId,
    },
    /// A closed edge whose new curve is a traced section with no period that does not close
    /// on the edge's vertex (a seam cut it short).
    ClosedTraced {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge kept on its own curve (none of its faces replaced) with a recorded accuracy,
    /// whose new run is not proved within
    /// [`MAX_ACCURACY_RATIO`](scx_num::consts::MAX_ACCURACY_RATIO) times the resolution's zone
    /// of each of its faces' surfaces (row PF3009).
    KeptEdgeUnproved {
        /// The edge.
        edge: EdgeId,
    },
    /// A collapsed edge (a pole) at a vertex that must be met by a curve: one whose faces
    /// are not all the pole's own face, nor all carried by one map.
    Collapsed {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge with other than one or two fins.
    NonManifold {
        /// The edge.
        edge: EdgeId,
    },
    /// A seam or lone vertex on a new surface with no iso-line rule for it: a horn torus,
    /// or a kind other than the old one's.
    Seam {
        /// The face.
        face: FaceId,
    },
    /// The new surface stands square to the old one at the face's vertices, so neither
    /// sense follows the face.
    Orientation {
        /// The face.
        face: FaceId,
    },
}

/// `with` with each face's repeats left out (`None` where no face repeats): a face asked
/// again with the same surface is one pick (07 §12 rule 5, row `PF3132`).
///
/// # Errors
///
/// [`ReplaceRefusal::Repeated`] for a face asked with two surfaces.
fn once_each(with: &[(FaceId, Surface)]) -> Result<Option<Vec<(FaceId, Surface)>>, LocalError> {
    let mut first: BTreeMap<FaceId, &Surface> = BTreeMap::new();
    let mut repeats = false;
    for (f, s) in with {
        match first.get(f) {
            None => {
                first.insert(*f, s);
            }
            Some(&t) if t == s => repeats = true,
            Some(_) => return Err(ReplaceRefusal::Repeated { face: *f }.into()),
        }
    }
    if !repeats {
        return Ok(None);
    }
    let mut seen = BTreeSet::new();
    Ok(Some(
        with.iter()
            .filter(|(f, _)| seen.insert(*f))
            .cloned()
            .collect(),
    ))
}

/// `body` with each `(face, surface)` of `with` on its new surface and the body closed
/// around them (module docs). A pair whose surface is the face's own is no change; with no
/// change the body comes back as it was. Each such pair's face is named by a
/// [`WarningKind::PickNotHonoured`] warning, [`NotHonoured::SurfaceUnchanged`] (07 §12 rule 4,
/// row `PF3129`).
///
/// The loops of every face met again are judged on the result, as the pin's local operation
/// does (`resolve_crossing_loops`, PF1981): a plane face whose loops cross is rebuilt from
/// the stretches that bound it where [`resolve_crossing_loops`](crate::resolve_crossing_loops)
/// builds it, and any face whose loops still cross, plane or curved (in its uv), is refused
/// ([`loops_hold`]): a boss whose wall's foot, carried up a tilted top, rises past its own
/// top rim would otherwise come back with that wall's loops crossing.
///
/// The work in the report is the surface intersections (closed-form or traced) plus the
/// curve-surface intersections made; fitted pcurves that raised a degree are reported.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s, [`LocalRefusal::NoFace`] for a face the body does not hold, and
/// [`LocalRefusal::Replace`] for an input that cannot be closed ([`ReplaceRefusal`]), a face
/// asked with two surfaces among them ([`ReplaceRefusal::Repeated`]; asked twice with one
/// surface it is one pick);
/// [`LocalCause::Replace`](crate::LocalCause::Replace) for surfaces, edges or contacts not
/// built yet ([`ReplaceUnsupported`]); a [`LocalDefect`] when a stage's own postcondition
/// failed; [`LocalError::Stopped`] when the stop flag was set.
pub fn replace_faces(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    // a face asked twice with one surface is one pick (07 §12 rule 5, row `PF3132`); with two
    // surfaces it is refused
    let once = once_each(with)?;
    let with = once.as_deref().unwrap_or(with);
    let (done, touched) = replace_judged(
        body,
        with,
        (BTreeMap::new(), BTreeMap::new()),
        (BTreeMap::new(), BTreeMap::new(), Vec::new()),
        Finish::Oriented,
        (BTreeSet::new(), false, Pinches::Part, BTreeMap::new()),
        cx,
    )?;
    // The asked faces are the ones the pin's local operation moves.
    let moved: BTreeSet<FaceId> = with.iter().map(|(f, _)| *f).collect();
    let done = match crate::crossing::resolve_crossing_loops(&done.body, &touched, &moved, cx)? {
        Some(r) => {
            // the replacement's report stands with the resolution's (row `PF3482`)
            done.then(r.kind())
        }
        None => done,
    };
    // perf: a face found crossing itself pays the meetings of each pair of its edges and one
    // section; the uv loops read here are taken by loops_hold where nothing was rebuilt.
    let (mut done, found) = themselves_resolved(done, &touched, cx)?;
    loops_hold_read(&done.body, &touched, &found.read)?;
    // a face asked to take the surface it has changes nothing: named (07 §12 rule 4, row
    // `PF3129`), decided from the asks as the replacement reads them
    let unchanged = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|x| x.surface() == s));
    let named = unchanged.map(|(f, _)| Warning {
        entity: Entity::Face(*f),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::SurfaceUnchanged,
        },
    });
    let warnings = &mut done.report.warnings;
    let before = warnings.len();
    warnings.extend(named);
    if warnings.len() > before {
        warnings.sort();
    }
    Ok(done)
}

/// `done` with each curved face of one loop among `touched` whose loop crosses itself (a
/// boss's wall whose foot rises past its own top rim, PF1998) rebuilt with the lens cut off by
/// its walls' meet ([`crate::crossing::resolve_loops_crossing_themselves`]), and the faces so
/// found but of a kind not rebuilt, left as they were. The pin's local operation resolves a
/// face of one loop crossing itself whatever moved its faces (a face replaced, drafted or
/// offset: `resolve_crossing_loops_of_face`'s one-loop arm).
pub(crate) fn themselves_resolved(
    done: Done<Replaced>,
    touched: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, crate::crossing::Itself), LocalError> {
    let (made, found) =
        crate::crossing::resolve_loops_crossing_themselves(&done.body, touched, cx)?;
    let done = match made {
        Some(r) => {
            // the replacement's report stands with the resolution's (row `PF3482`)
            done.then(r.kind())
        }
        None => done,
    };
    Ok((done, found))
}

/// [`replace_faces`] (with `given` edges, [`replace_faces_given`]) for an offset, whose result
/// may be the pin's offset temporary: a plane face whose loops cross leaves the body finished
/// without its orientation checked, and the caller resolves the crossing loops
/// ([`resolve_crossing_loops`](crate::resolve_crossing_loops)) or refuses them by its check
/// of the loops. Any other body is finished oriented, as by [`replace_faces`].
///
/// `images` are new points the offset gives for smooth vertices (row `PF6`, the pin's
/// `smooth_vertex`): each such vertex goes there, checked on every new surface around it,
/// instead of at a crossing of its edges' curves with its faces' surfaces, which meet there
/// at next to no angle.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_crossing(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    images: BTreeMap<VertexId, Point3>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    replace_judged(
        body,
        with,
        (given, images),
        (BTreeMap::new(), BTreeMap::new(), Vec::new()),
        Finish::Crossing,
        (BTreeSet::new(), false, Pinches::Part, BTreeMap::new()),
        cx,
    )
    .map(|(done, _)| done)
}

/// Which of the pin's offset operations an offset's replacement ([`replace_faces_opened`])
/// stands for. The pin splits a moved face's touches up front (`split_moved_face_pinches`,
/// solidcraft#18301) only in its local operation (`OffsetOperation::LocalOperation`, in
/// `do_extended_offset`); its shell and solid offset move every face and split none.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Offsetting<'a> {
    /// Faces of a body offset, the rest kept (the pin's local operation): a moved face's
    /// touch whose walls part there is parted before the replacement.
    Faces,
    /// A body offset whole (the pin's shell or solid offset): a shell's cavity, whose faces
    /// not replaced are `open` (the shell's open faces), or every face of a body. No touch is
    /// parted up front.
    Body {
        /// The shell's open faces.
        open: &'a BTreeSet<FaceId>,
        /// Whether the faces move inward (the pin's `inset`): with faces open, an edge
        /// whose new ends come in the other order runs the other way ([`Work::inverts`]).
        inset: bool,
    },
}

/// A new surface's distance from the surface it stands in for (a fitted net's from the exact
/// offset), as an offset hands it to [`replace_faces_opened`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fit {
    /// Proved: the surface lies within the accuracy of what it stands in for.
    Proved(Accuracy),
    /// The construction's own estimate, its proof deferred as `basis` says (an offset net
    /// fitted by the pin's sampled rule, `Owed::OffsetFit`; a revolution's meridian fit,
    /// `Owed::FitWithin`). Read only where the proofs accept its bound site's deferred bound
    /// as stated ([`Proofs::accepts`]: under `Proofs::Defer` and `Proofs::Sample`, research 105
    /// §2.2), so a saddle end reads the deferred net's allowance there as the pin's shell ends
    /// its trace on the junction of its sampled sheets (`end_on_previous_tangent`, row
    /// `PF4296`); under `Proofs::Prove` it is not read (row `PF2873`).
    Deferred {
        /// The estimate.
        acc: Accuracy,
        /// Its basis, `Basis::Deferred` with the proof it owes.
        basis: Basis,
    },
}

impl Fit {
    /// The accuracies `proofs` may read of `fits`: every proved one, and each deferred one
    /// whose bound site's deferred bound `proofs` accepts as stated (an acceptance point of
    /// `BoundSite::OffsetFit` and `BoundSite::FitWithin`); a deferred estimate of any other
    /// kind is never read.
    pub(super) fn read(fits: BTreeMap<FaceId, Self>, proofs: Proofs) -> BTreeMap<FaceId, Accuracy> {
        fits.into_iter()
            .filter_map(|(face, fit)| match fit {
                Self::Proved(acc) => Some((face, acc)),
                Self::Deferred { acc, basis } => {
                    let read = match basis.deferred() {
                        Some(Owed::OffsetFit) => proofs.accepts(BoundSite::OffsetFit, &basis),
                        Some(Owed::FitWithin) => proofs.accepts(BoundSite::FitWithin, &basis),
                        _ => false,
                    };
                    read.then_some((face, acc))
                }
            })
            .collect()
    }
}

/// [`replace_faces_crossing`] for an offset (`offsetting`); for a shell's cavity, its faces
/// not replaced include `open`, the shell's open faces (the pin's shell faces). A wall
/// tangent to a flat open face and
/// apart from it once moved is stepped to it, whether its round grows or shrinks: the pin
/// bridges such an edge (`edgeuse_offset`'s `shell_tangent_gap`), as no wall's offset run
/// straight on meets a flat open face (`reach::opening_crossing`).
///
/// `records` are the records of given edges whose curves the caller took by a sampled
/// method (an offset's tangent-ended crease met at stations, row `PF1511`): each such edge is
/// written with its record, and its pcurves are fitted within it.
///
/// `fits` are the fit accuracies of the new surfaces that are fitted nets (an offset's net,
/// within its bound of the exact offset): where a traced section misses a known vertex at a
/// saddle junction of two surfaces, at least one such, it may end there (`saddle_end`, row
/// `PF2256`). A [`Fit::Deferred`] estimate is read only where the caller's proofs accept its
/// bound site's deferred bound as stated ([`Proofs::accepts`], row `PF4296`).
///
/// `definitions` are the definitions some new surfaces of `with` are the nets of
/// ([`Procedural::shared_net`]: an offset thread flank's screw on its sweep's net). A section
/// of such a net with a cylinder is asked of the definition's closed form first, as the pin
/// asks a thread wall's kept sweep (`thread_cylinder_section`, row `PF4280`); where that has
/// no answer the net is traced as any other.
///
/// `reaches` are the faces' extension margins (an offset's, the pin's `record_extension_reach`):
/// the section of two faces' new surfaces at an edge of theirs is sought over each face's box
/// grown by its margin, as the pin meets each pair over its faces' surfaces extended by
/// theirs (`mate_edges` on `get_create_extended_surface`, row `PF4379`). A face with none is
/// sought over the work box.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_opened(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (given, records): (BTreeMap<EdgeId, Curve>, BTreeMap<EdgeId, Arc<Recorded>>),
    (fits, definitions, reaches): NewSurfaces,
    images: BTreeMap<VertexId, Point3>,
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let fits = Fit::read(fits, cx.settings.proofs);
    let opening = match offsetting {
        Offsetting::Faces => (BTreeSet::new(), false, Pinches::Part, reaches),
        Offsetting::Body { open, inset } => (
            open.clone(),
            inset && !open.is_empty(),
            Pinches::Kept,
            reaches,
        ),
    };
    let (done, touched) = replace_judged(
        body,
        with,
        (given, images),
        (records, fits, definitions),
        Finish::Crossing,
        opening,
        cx,
    )?;
    if !matches!(offsetting, Offsetting::Faces) {
        return Ok(done);
    }
    // The pin's local operation: a curved face of one loop whose loop crosses itself at an
    // even number of crossings (let through by `replace_core`) is rebuilt as by `replace_faces`; one of a
    // kind not rebuilt is refused as before, now after the finish.
    // perf: the uv loops of each curved face of one loop met again are read (PF1998's read
    // on replace_faces' route), and a face found crossing itself pays the meetings of each
    // pair of its edges and one section.
    let (done, found) = themselves_resolved(done, &touched, cx)?;
    match found.left.first() {
        Some(&face) => Err(ReplaceRefusal::LoopCrossesItself { face }.into()),
        None => Ok(done),
    }
}

/// A replacement's opening ([`replace_judged`]): the shell's open faces, whether an edge whose
/// new ends come in the other order runs the other way ([`Work::inverts`]), how touches are
/// parted, and the faces' margins.
type Opening = (BTreeSet<FaceId>, bool, Pinches, BTreeMap<FaceId, f64>);

/// The public replacements, with the faces whose loops were met again: no loop check here,
/// as a caller such as offset meets faces through crossing loops and judges the result
/// itself; [`replace_faces`] and the edit stages check ([`replace_carrying`], draft). A lone
/// sheet face is carried where no edge is given.
fn replace_judged(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (given, images): (BTreeMap<EdgeId, Curve>, BTreeMap<VertexId, Point3>),
    (records, fits, definitions): Carried,
    finish: Finish,
    (open, inverts, pinches, reaches): Opening,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let carry = if given.is_empty() {
        // Preserve the parameter interval of a moved seam. Rebuilding
        // a unit ruling would lose the ends of the old trimmed line.
        lone_sheet_carry(body, with).or_else(|| {
            if matches!(finish, Finish::Oriented) && images.is_empty() {
                translated_seam(body, with)
            } else {
                None
            }
        })
    } else {
        None
    };
    let known = Known {
        carry,
        given,
        records,
        fits,
        images,
        finish,
        open,
        inverts,
        reaches,
        pinches,
        definitions,
    };
    replace_open(body, with, known, cx)
}

/// A rigid image of a single cylindrical wall, including the two
/// uses of its seam. Leave a change of radius or chart to replacement.
fn translated_seam(body: &Brep, with: &[(FaceId, Surface)]) -> Option<Carry> {
    let [(id, Surface::Cylinder(new))] = with else {
        return None;
    };
    let f = body.face(*id)?;
    let Surface::Cylinder(old) = f.surface() else {
        return None;
    };
    let delta = new.frame().origin() - old.frame().origin();
    if old.radius() != new.radius()
        || old.sense() != new.sense()
        || old.frame().x() != new.frame().x()
        || old.frame().z() != new.frame().z()
        || delta.cross(old.frame().z().as_vec()).length() <= body.resolution().zone().mm()
        || !f
            .uses()
            .any(|u| u.edge().fins().filter(|v| v.face == *id).count() == 2)
    {
        return None;
    }
    Some(Carry {
        map: Affine::translation(delta),
        faces: BTreeSet::from([*id]),
    })
}

/// The carry of a lone sheet face given a plane parallel to its own, the same way round:
/// the translation along the normal onto it (the pin's `a_lone_lamina_face` with
/// `moved_surface_on_own_frame` and `net_moved_translation`). Every edge of such a face is
/// its alone, so none is met again from a neighbour's surface; the face moves whole onto the
/// given plane (the pin's keeps its own parameterisation, plane or net, moved along the
/// normal). Parallel means within the resolution over the face's extent ([`lone_lift`]): a
/// plane tilted by rounding carries. `None` for anything else: one pair, a face on a plane
/// or a net, and a face no other face meets at an edge or a vertex.
fn lone_sheet_carry(body: &Brep, with: &[(FaceId, Surface)]) -> Option<Carry> {
    let [(g, Surface::Plane(new))] = with else {
        return None;
    };
    let face = body.face(*g)?;
    for u in face.uses() {
        let edge = u.edge();
        for v in edge.ends() {
            let vx = body.vertex(v)?;
            if !vx.edges().all(|e| e.fins().all(|f| f.face == *g)) {
                return None;
            }
        }
        if !edge.fins().all(|f| f.face == *g) {
            return None;
        }
    }
    let z = new.frame().z().as_vec();
    let t = lone_lift(face, z, new.frame().origin(), body.resolution().zone().mm())?;
    Some(Carry {
        map: Affine::translation(z * t),
        faces: BTreeSet::from([*g]),
    })
}

/// How far along `z` a face on a plane or a net is carried onto the plane through `at`
/// normal to `z`: `t` such that every point of the face, moved by `t z`, is proved within
/// `zone` of that plane. Its points' heights along `z` are enclosed in rounded interval
/// arithmetic: a plane face's as its surface's axes' tilts over the face's uv box (the tilt
/// times the face's size), a net's as its control points' (the surface is a convex blend of
/// them). `None` where the enclosed spread with the carry's rounding is past `zone`, or the
/// face's normal (a plane's axis, a net's at the middle of its domain) is not proved within
/// a right angle of `z`.
fn lone_lift(face: Face<'_>, z: Vec3, at: Point3, zone: f64) -> Option<f64> {
    let iv = Ivl::from;
    let dot = |a: [Ivl; 3]| {
        a[0].mul_ulp(iv(z.x))
            .add_ulp(a[1].mul_ulp(iv(z.y)))
            .add_ulp(a[2].mul_ulp(iv(z.z)))
    };
    let exact = |v: Vec3| [iv(v.x), iv(v.y), iv(v.z)];
    let diff = |p: Point3, q: Point3| {
        [
            iv(p.x).sub_ulp(iv(q.x)),
            iv(p.y).sub_ulp(iv(q.y)),
            iv(p.z).sub_ulp(iv(q.z)),
        ]
    };
    // The heights over `from` of the face's points, along `z`.
    let (from, rise) = match face.surface() {
        Surface::Plane(old) => {
            let f = old.frame();
            if !dot(exact(f.z().as_vec())).is_positive() {
                return None;
            }
            let uv = face.uv_box()?;
            let u = Ivl::new(uv.x_min(), uv.x_max());
            let v = Ivl::new(uv.y_min(), uv.y_max());
            let rise = u
                .mul_ulp(dot(exact(f.x().as_vec())))
                .add_ulp(v.mul_ulp(dot(exact(f.y().as_vec()))));
            (f.origin(), rise)
        }
        s @ Surface::Nurbs(net) => {
            let up = s.normal(net.domain().mid(), [Approach::Above; 2])?;
            if !dot(exact(up.as_vec())).is_positive() {
                return None;
            }
            let mut points = net
                .points()
                .points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z));
            let first = points.next()?;
            let rise = points.fold(iv(0.0), |r, p| r.hull(dot(diff(p, first))));
            (first, rise)
        }
        _ => return None,
    };
    let gap = dot(diff(at, from));
    let zz = dot(exact(z));
    if !zz.is_positive() {
        return None;
    }
    let t = (gap.mid() - rise.mid()) / zz.mid();
    // Each carried point's height over the plane through `at`, along `z`: its distance
    // times |z|.
    let off = rise.add_ulp(iv(t).mul_ulp(zz)).sub_ulp(gap);
    (t.is_finite() && off.mag() <= zone * zz.sqrt().lo).then_some(t)
}

/// [`replace_faces`], with the new curve of each edge of `given` taken as it is instead of
/// met again (module docs, row `PF81`). Each curve must run as its old edge did and lie on
/// both its faces' new surfaces; an edge the replacement does not change ignores its entry.
///
/// # Errors
///
/// As [`replace_faces`].
pub fn replace_faces_given(
    body: &Brep,
    with: &[(FaceId, Surface)],
    given: BTreeMap<EdgeId, Curve>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let known = Known {
        carry: None,
        given,
        records: BTreeMap::new(),
        fits: BTreeMap::new(),
        images: BTreeMap::new(),
        finish: Finish::Oriented,
        open: BTreeSet::new(),
        inverts: false,
        reaches: BTreeMap::new(),
        pinches: Pinches::Part,
        definitions: Vec::new(),
    };
    replace_open(body, with, known, cx).map(|(done, _)| done)
}

/// What the caller knows of the new geometry: the rigid carry ([`Carry`]) and the given
/// edges ([`replace_faces_given`]).
#[derive(Default)]
pub(crate) struct Known {
    pub(crate) carry: Option<Carry>,
    pub(crate) given: BTreeMap<EdgeId, Curve>,
    /// The records of given edges whose curves the caller took by a sampled method
    /// ([`replace_faces_opened`]): each such edge is written with its record, so its pcurves
    /// are fitted within it.
    pub(crate) records: BTreeMap<EdgeId, Arc<Recorded>>,
    /// The certified fit accuracies of new surfaces that are fitted nets
    /// ([`replace_faces_opened`]).
    pub(crate) fits: BTreeMap<FaceId, Accuracy>,
    /// Smooth vertices' images ([`replace_faces_crossing`]).
    pub(crate) images: BTreeMap<VertexId, Point3>,
    /// How the result is finished, as the caller decides.
    pub(crate) finish: Finish,
    /// A shell's open faces ([`replace_faces_opened`]).
    pub(crate) open: BTreeSet<FaceId>,
    /// Whether an edge whose new ends come in the other order runs the other way
    /// ([`Work::inverts`]).
    pub(crate) inverts: bool,
    /// The margins the caller sizes its faces' sections by ([`replace_faces_opened`]).
    pub(crate) reaches: BTreeMap<FaceId, f64>,
    /// Whether a replaced face's touches are parted up front ([`Offsetting`]).
    pub(crate) pinches: Pinches,
    /// The definitions some new surfaces' nets follow ([`replace_faces_opened`]).
    pub(crate) definitions: Vec<Arc<Procedural>>,
}

/// Whether a replacement parts a replaced face's touches before it moves anything
/// ([`touches_parting`]): the pin does in its local operation, not in a shell or solid offset
/// ([`Offsetting`]).
#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(crate) enum Pinches {
    /// Parted where their walls part (the pin's `split_moved_face_pinches`).
    #[default]
    Part,
    /// Kept: the replacement places each vertex as it is, and parts a touch only where it is
    /// refused at it ([`crate::part`]).
    Kept,
}

/// How a replacement's result is finished.
#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum Finish {
    /// Its closed shells' orientation checked ([`replace_faces`], the edit stages, draft).
    #[default]
    Oriented,
    /// The offset's ([`replace_faces_crossing`]): where a plane face's loops cross, the
    /// body is the pin's offset temporary, finished without the orientation check.
    Crossing,
}

/// Faces of a body that one rigid map moves together (research 78 LO3s): every edge between
/// two of them, and every vertex all of whose faces are among them, is carried by the map
/// instead of being met again. Built by [`move_faces`](crate::move_faces), which knows the
/// map; each face's new surface must be its old one's image under it (or the old one, where
/// the map leaves it in place).
pub(crate) struct Carry {
    /// The rigid map.
    pub(crate) map: Affine,
    /// The faces it moves.
    pub(crate) faces: BTreeSet<FaceId>,
}

/// [`replace_faces`], with the faces of `carry` moved by its map, and each touched plane
/// face's loops checked ([`loops_hold`]): the face move's own replacement.
pub(crate) fn replace_carrying(
    body: &Brep,
    with: &[(FaceId, Surface)],
    carry: Option<Carry>,
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let known = Known {
        carry,
        given: BTreeMap::new(),
        records: BTreeMap::new(),
        fits: BTreeMap::new(),
        images: BTreeMap::new(),
        finish: Finish::Oriented,
        open: BTreeSet::new(),
        inverts: false,
        reaches: BTreeMap::new(),
        pinches: Pinches::Part,
        definitions: Vec::new(),
    };
    let (done, touched) = replace_open(body, with, known, cx)?;
    // The pin's local operation resolves the crossing loops of the faces it met again
    // (`resolve_crossing_loops`, #32203: a bore's wall moved through a side), as
    // [`replace_faces`] does; the asked faces are the ones it moves.
    let moved: BTreeSet<FaceId> = with.iter().map(|(f, _)| *f).collect();
    let done = match crate::crossing::resolve_crossing_loops(&done.body, &touched, &moved, cx)? {
        Some(r) => done.then(r.kind()),
        None => done,
    };
    loops_hold(&done.body, &touched)?;
    Ok(done)
}

/// [`replace_carrying`] before the plane faces' loops are checked ([`loops_hold`]), with
/// the faces whose loops were met again: for a caller with its own, more precise check of
/// the same faces to run first. The wrapping neighbours of the replaced faces have their
/// seams turned clear of their loops first and turned back after (research 80 `SE1d`).
pub(crate) fn replace_open(
    body: &Brep,
    with: &[(FaceId, Surface)],
    mut known: Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let replaced: BTreeSet<FaceId> = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|g| g.surface() != s))
        .map(|(f, _)| *f)
        .collect();
    if replaced.is_empty() || body.resolution() != cx.doc.resolution() {
        return replace_core(body, with, &mut known, cx);
    }
    // A union's closed crevice that the replacement parts is opened into its touch first
    // (PF3101, [`crate::crevice`]), decided from the geometry; the opening is kept.
    // perf: one look at each replaced cylinder face's line edges; an opened crevice is one
    // draft more.
    let opened = crate::crevice::reopen(body, with, &replaced, cx);
    let body = opened.as_ref().map_or(body, |(b, _)| b);
    let (done, touched) = replace_placed(body, with, &replaced, &mut known, cx)?;
    let Some((_, first)) = opened else {
        return Ok((done, touched));
    };
    let changes = first.then(done.changes, &done.body, |o| o);
    Ok((Done::new(done.body, changes, done.report), touched))
}

/// [`replace_open`] past its crevice step.
fn replace_placed(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    // A sphere cap whose pole a moved plane leaves is placed about its rim's axis first
    // (the pin's `clear_sphere_poles`); the placement is kept.
    let placed = crate::seams::poles::clear(body, with, replaced, cx);
    let body = placed.as_ref().map_or(body, |(b, _)| b);
    let first = match crate::seams::clear(body, with, replaced, cx) {
        None => replace_parting(body, with, known, cx),
        Some(cleared) => replace_parting(&cleared.body, with, known, cx)
            .map(|(done, touched)| (crate::seams::back(cleared, done, cx), touched)),
    };
    let (done, touched) = match first {
        Err(refused @ (LocalError::Refused(_) | LocalError::Unsupported(_))) => {
            seams_turned_clear(body, with, replaced, known, cx)?.ok_or(refused)?
        }
        other => other?,
    };
    let Some((_, first)) = placed else {
        return Ok((done, touched));
    };
    let changes = first.then(done.changes, &done.body, |o| o);
    Ok((Done::new(done.body, changes, done.report), touched))
}

/// A replacement made and the faces whose loops were met again ([`replace_parting`]).
type Parted = (Done<Replaced>, BTreeSet<FaceId>);

/// The pin's own retry of a refused replacement (`local_operation_for_thread`, its
/// `Attempt::SeamsTurnedClear` after `Attempt::AsGiven`; row PF4886, retry RD99): the replaced
/// cylinders and cones turned clear of their loops' features, their new surfaces with them
/// ([`crate::seams::clear_moving`]), and the replacement run again on that body. A closed
/// section that a moved face's seam cuts in two (a pin whose seam a ball moves across) is then
/// found whole. `None` where no replaced face turns or the second try is refused too (the
/// first refusal stands); a result it builds owes [`Owed::PinRetry`]. A stop is passed on.
/// The pin's torus arms (`clear_torus_gap_seams` round the axis, `clear_torus_rim_seams`) and
/// its open-band cone arm are not needed (PF4897): [`crate::seams::clear`] turns every wrapping
/// neighbour clear of its loops before the first try, and a section that closes on a point is
/// read across its closure, so each of the pin's cases builds on the first try.
/// perf: a refused replacement whose replaced cylinders or cones turn pays one more seam
/// placement per such face and a second replacement.
fn seams_turned_clear(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<Option<Parted>, LocalError> {
    let Some((cleared, aligned)) = crate::seams::clear_moving(body, with, replaced, cx) else {
        return Ok(None);
    };
    let (done, touched) = match replace_parting(&cleared.body, &aligned, known, cx) {
        Ok(made) => made,
        Err(LocalError::Stopped) => return Err(LocalError::Stopped),
        Err(_) => return Ok(None),
    };
    cx.scratch.owe(Owed::PinRetry, None);
    Ok(Some((crate::seams::back(cleared, done, cx), touched)))
}

/// [`replace_open`] past its seam step. A touch of a replaced face whose walls do not meet
/// again on its new surface ([`pinch_at`]) is parted before the replacement, as the pin's
/// `split_moved_face_pinches` splits it before it moves anything (#24992); where the
/// replacement is then refused at walls that touch along an edge, it runs again with the touch
/// parted ([`crate::part`]).
fn replace_parting(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let new: BTreeMap<FaceId, Surface> = with
        .iter()
        .filter(|(f, s)| body.face(*f).is_some_and(|g| g.surface() != s))
        .cloned()
        .collect();
    let parting = match known.pinches {
        Pinches::Part => touches_parting(body, &new, cx)?,
        Pinches::Kept => BTreeSet::new(),
    };
    if !parting.is_empty()
        && let Some(parted) = crate::part::part(body, &new, Some(&parting), cx)
    {
        return replace_parted(body, parted, with, known, cx);
    }
    let refused = match replace_core(body, with, known, cx) {
        Err(
            e @ (LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold {
                ..
            }))
            | LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
                ..
            }))),
        ) => e,
        other => return other,
    };
    // Owed::ScxRetry (PF1652): scx's own fallback, not the pin's. The replacement refused at
    // walls that touch along an edge (`NonManifold`, four fins at an edge) or a gap that does
    // not close runs again with every touch parted ([`crate::part`]); the pin decides its
    // parting up front (`split_moved_face_pinches` / `split_kept_face_pinches`, ported in
    // [`touches_parting`]). Owed where the parted rerun's result is taken; removing it means
    // deciding the edge touches up front too (PF1652).
    let Some(parted) = crate::part::part(body, &new, None, cx) else {
        return Err(refused);
    };
    match replace_parted(body, parted, with, known, cx) {
        Err(e @ (LocalError::Refused(_) | LocalError::Stopped)) => Err(e),
        Err(_) => Err(refused),
        held => {
            cx.scratch.owe(Owed::ScxRetry, None);
            held
        }
    }
}

/// The replacement on `parted`, every face that held a parted vertex proved to bound a region
/// and every touched plane face's loops checked ([`judge_loops`]). For the offset
/// ([`Finish::Crossing`]) a plane face whose loops cross one another is left to the caller,
/// which meets its faces through crossing loops (the pin's `resolve_crossing_loops`), as on a
/// body with no touch.
fn replace_parted(
    body: &Brep,
    parted: crate::part::Parted,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    // A curve given for a touch is none of its pieces'.
    known
        .given
        .retain(|&e, _| body.edge(e).is_some_and(|e| e.fins().len() <= 2));
    let crossings = if known.finish == Finish::Crossing {
        Crossings::Left
    } else {
        Crossings::Refused
    };
    let (done, touched) = replace_core(&parted.body, with, known, cx)?;
    judge_loops(&done.body, &parted.shared, Judge::Proved, crossings)?;
    judge_loops(&done.body, &touched, Judge::Seen, crossings)?;
    let changes = parted.changes.then(done.changes, &done.body, |o| o);
    Ok((Done::new(done.body, changes, done.report), touched))
}

/// The vertices where a face of `new` touches itself and whose walls do not meet again on
/// its new surface ([`Pinch::Parts`]): those the replacement parts first.
fn touches_parting(
    body: &Brep,
    new: &BTreeMap<FaceId, Surface>,
    cx: &Cx<'_>,
) -> Result<BTreeSet<VertexId>, LocalError> {
    let mut at: BTreeSet<VertexId> = BTreeSet::new();
    for &f in new.keys() {
        if let Some(face) = body.face(f) {
            at.extend(face.uses().map(|u| u.start().id()));
        }
    }
    let mut parting = BTreeSet::new();
    if at.is_empty() {
        return Ok(parting);
    }
    let mut budget = cx.budget();
    let surface = |f: FaceId| {
        new.get(&f)
            .or_else(|| body.face(f).map(Face::surface))
            .cloned()
    };
    let res = body.resolution();
    for v in at {
        if pinch_at(
            body,
            v,
            &|f| new.contains_key(&f),
            &surface,
            res,
            &mut budget,
            cx.stop,
        )? == Pinch::Parts
            || kept_touch_parts(body, v, new, res, &mut budget, cx.stop)?
        {
            parting.insert(v);
        }
    }
    Ok(parting)
}

/// Whether a face the replacement keeps touches itself at `v` (a loop passes `v` twice, not at
/// a seam's end, or two loops pass it: [`touch::touches`]) where the replacement moves one
/// side's corner off the vertex and leaves the other's on it: a replaced face across exactly one
/// side moves off `v` past the coincidence reach of the vertex's accuracy (the pin's
/// `split_kept_face_pinches` with its local operation's `parts`, the pin's
/// `moves(..) > tolerance` read as `within_coincidence_tol`, PF1179). A side of the touch runs
/// from one pass through `v` to the next; the faces across it are those across its first and
/// last use ([`touch::across`]). A vertex passed three times or more is read as the pin reads
/// it, by its first touches ([`touch`]). A boss's wall moved in beside a notch's corner (a plate's underside
/// whose outline touches itself there): the boss's corner leaves the notch's, and one vertex on
/// the notch's walls, which stay, cannot stand for both.
fn kept_touch_parts(
    body: &Brep,
    v: VertexId,
    new: &BTreeMap<FaceId, Surface>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let acc = vx.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
    let old = vx.point();
    let size = old.x.abs().max(old.y.abs()).max(old.z.abs());
    // A face passing `v` twice uses its edges there four times (counting a closed edge's two
    // ends): only those faces' loops are walked.
    let mut fins_at: BTreeMap<FaceId, usize> = BTreeMap::new();
    for e in vx.edges() {
        // A closed edge at `v` is used leaving and arriving there.
        let ends = if e.ends() == [v, v] { 2 } else { 1 };
        for f in e.fins() {
            *fins_at.entry(f.face).or_default() += ends;
        }
    }
    for (&g, _) in fins_at
        .iter()
        .filter(|&(g, &n)| n >= 4 && !new.contains_key(g))
    {
        let Some(face) = body.face(g) else {
            continue;
        };
        // Each touch the pin reads at `v` ([`touch::touches`]): a loop through it twice (not at
        // a seam's end) gives its first two passes, two loops their first passes.
        for sides in touch::touches(face, v) {
            let mut moves = [false; 2];
            for (side, moving) in sides.iter().zip(&mut moves) {
                for h in touch::across(body, face, side)? {
                    let Some(s) = new.get(&h) else {
                        continue;
                    };
                    if *moving {
                        continue;
                    }
                    let d = s.invert(old, None, None, budget, stop)?.foot().distance;
                    *moving = !within_coincidence_tol(res, d, acc, Accuracy::ZERO, size);
                }
            }
            if moves[0] != moves[1] {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// How a replaced face's loops stand at a vertex ([`pinch_at`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Pinch {
    /// No replaced face's loops pass it more than once (a seam's end is passed twice by one
    /// loop round its seam, and is no touch).
    No,
    /// A touch whose walls all pass within the vertex's reach of the point of the face's new
    /// surface nearest it: that point, the touch kept whole (the pin's `walls_meet`).
    Kept(Point3),
    /// A touch whose sides' walls have, at the vertex, the same outward normals as each other
    /// (walls tangent through it, a boss inside a block's side): their offsets by the move do
    /// not part, so the pin keeps the vertex (`split_moved_face_pinches` where
    /// `sides_offset_apart` is false), and it is placed as any other, where the walls meet the
    /// new surface on their common tangent line, not at the foot (PF1978).
    Together,
    /// A touch some wall leaves and whose sides' offsets part: the walls part there (the pin's
    /// `split_moved_face_pinches`).
    Parts,
}

/// Where vertex `v` is a touch of a replaced face (its loops pass `v` more than once, as
/// below two pins whose sides touch), whether every other face there passes within the
/// vertex's reach of the point of that face's new surface nearest `v` (the pin's
/// `walls_meet` in `split_moved_face_pinches`, #24992): the coincidence reach of the vertex's
/// recorded accuracy (`within_coincidence_tol`, the pin's `within_contact_tol` at the vertex's
/// tolerance, PF1179). The walls touch at the vertex only within it, so the exact meet of all of them,
/// where a seam of the boolean that made the touch left them a lens apart, would part the
/// touch into two crossings of its loops; the foot stands where the touch stood, on the
/// face's new surface. A wall the replacement moves too is read on its new surface (the
/// pin's #25285 review). Each surface is read whole (an analytic one, or a NURBS one past
/// its face), as the pin extends each wall to reach the foot. A touch whose sides' offsets by
/// the move do not part ([`touch::sides_offset_apart`]) is neither kept at the foot nor parted:
/// its walls are tangent through the vertex, which is placed as any other
/// ([`Pinch::Together`]).
/// `replaced` names the replaced faces and `surface` gives each face's surface as the
/// replacement reads it.
fn pinch_at(
    body: &Brep,
    v: VertexId,
    replaced: &dyn Fn(FaceId) -> bool,
    surface: &dyn Fn(FaceId) -> Option<Surface>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pinch, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for e in vx.edges() {
        if e.fins().len() == 0 {
            return Err(ReplaceUnsupported::NonManifold { edge: e.id() }.into());
        }
        faces.extend(e.fins().map(|f| f.face));
    }
    // A pass of the face's loops through `v`: a use that starts there.
    let touch = |x: Face<'_>| {
        let at: Vec<EdgeId> = x
            .uses()
            .filter(|u| u.start().id() == v || u.end().id() == v)
            .map(|u| u.record().edge)
            .collect();
        let seam = at
            .iter()
            .enumerate()
            .any(|(i, e)| at.iter().skip(i + 1).any(|g| g == e));
        !seam && x.uses().filter(|u| u.start().id() == v).count() > 1
    };
    let Some(f) = faces
        .iter()
        .copied()
        .find(|&f| replaced(f) && body.face(f).is_some_and(touch))
    else {
        return Ok(Pinch::No);
    };
    let acc = vx.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
    let old = vx.point();
    let s = surface(f).ok_or_else(|| absent(f.into()))?;
    let foot = s.point(s.invert(old, None, None, budget, stop)?.foot().at);
    let size = foot.x.abs().max(foot.y.abs()).max(foot.z.abs());
    // The pin keeps a touch whose sides' offsets by the move do not part
    // (`sides_offset_apart`, the move the distance from the vertex to the new surface): the
    // walls are tangent through the vertex, which is placed as any other where they all meet
    // the new surface, not at the foot ([`Pinch::Together`]).
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let reach = (foot - old).length();
    let touches = touch::touches(face, v);
    let mut apart = touches.is_empty();
    for sides in &touches {
        if !apart {
            apart = touch::sides_offset_apart(body, face, v, sides, reach, budget, stop)?;
        }
    }
    if !apart {
        return Ok(Pinch::Together);
    }
    for &g in faces.iter().filter(|&&g| g != f) {
        let wall = surface(g).ok_or_else(|| absent(g.into()))?;
        let d = wall.invert(foot, None, None, budget, stop)?.foot().distance;
        if !within_coincidence_tol(res, d, acc, Accuracy::ZERO, size) {
            return Ok(Pinch::Parts);
        }
    }
    Ok(Pinch::Kept(foot))
}

/// One run of [`replace_open`] on the body as it is.
fn replace_core(
    body: &Brep,
    with: &[(FaceId, Surface)],
    known: &mut Known,
    cx: &mut Cx<'_>,
) -> Result<(Done<Replaced>, BTreeSet<FaceId>), LocalError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut budget = cx.budget();
    let mut work = Work {
        body,
        new: BTreeMap::new(),
        res,
        tol: res.xsect().mm(),
        budget: &mut budget,
        stop: cx.stop,
        calls: 0,
        carry: known.carry.take(),
        given: std::mem::take(&mut known.given),
        images: std::mem::take(&mut known.images),
        // kept for another run (the seams' second try, `seams_turned_clear`)
        open: known.open.clone(),
        inverts: known.inverts,
        cut: BTreeSet::new(),
        distances: crate::delete::Distances::Automatic,
        wide: BTreeMap::new(),
        no_wide: false,
        owed: Vec::new(),
        feet: Feet::default(),
        sampled: Some(Sampled::under(cx.settings.proofs)),
        fits: std::mem::take(&mut known.fits),
        definitions: std::mem::take(&mut known.definitions),
        reaches: known.reaches.clone(),
        proposed: None,
        noded: Vec::new(),
        node_runs: Vec::new(),
        held: crate::delete::Held::WORLD,
    };
    for (face, surface) in with {
        let old = body.face(*face).ok_or(LocalRefusal::NoFace(*face))?;
        if work.new.contains_key(face) {
            return Err(ReplaceRefusal::Repeated { face: *face }.into());
        }
        if surface != old.surface() {
            work.new.insert(*face, surface.clone());
        }
    }
    if work.new.is_empty() {
        let (same, changes) = body
            .edit()
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        return Ok((Done::new(same, changes, Report::empty(0)), BTreeSet::new()));
    }
    let planned = match work.plan() {
        // A continued surface far from its patch can be too loose to certify a trace there (a
        // fitted net's polynomial continuation, say): the sections are cut over the surfaces'
        // own domains instead, and a hit past them is the gap refusal.
        Err(LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
            cause: SsiError::Uncertified { .. },
            ..
        }))) if !work.wide.is_empty() => {
            work.wide.clear();
            work.owed.clear();
            work.no_wide = true;
            work.sampled = Some(Sampled::under(cx.settings.proofs));
            work.plan()
        }
        other => other,
    };
    // Given back for another run.
    known.carry = work.carry.take();
    known.given = std::mem::take(&mut work.given);
    known.images = std::mem::take(&mut work.images);
    known.fits = std::mem::take(&mut work.fits);
    known.definitions = std::mem::take(&mut work.definitions);
    let plan = planned?;
    let calls = work.calls;
    let new = std::mem::take(&mut work.new);
    let Sampled {
        edges: sampled,
        caps,
        saddle,
        unbuilt,
        ..
    } = work.sampled.take().unwrap_or_default();
    for m in unbuilt {
        cx.settle_mark(m, None);
    }
    let mut dropped_from: Vec<FaceId> = Vec::new();
    for &e in &plan.dropped {
        dropped_from.extend(
            body.edge(e)
                .ok_or_else(|| absent(e.into()))?
                .fins()
                .map(|f| f.face),
        );
    }
    let wide = std::mem::take(&mut work.wide);
    for owed in std::mem::take(&mut work.owed) {
        cx.scratch.owe(owed, None);
    }
    let mut draft = body.edit();
    for (face, surface) in new.iter().chain(&wide) {
        let rec = draft
            .face_mut(*face)
            .ok_or_else(|| absent((*face).into()))?;
        rec.surface = wide.get(face).unwrap_or(surface).clone();
    }
    for (v, p) in &plan.vertices {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        // A touch kept whole stands within its accuracy of every wall, as it stood.
        if !plan.kept.contains(v) {
            scx_brep::op::rewrite(&mut rec.accuracy, None);
        }
    }
    for &f in &dropped_from {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        for lp in &mut rec.loops {
            lp.uses.retain(|u| !plan.dropped.contains(&u.edge));
        }
    }
    for &e in &plan.dropped {
        draft.remove_edge(e).ok_or_else(|| absent(e.into()))?;
    }
    for (e, (curve, interval)) in &plan.edges {
        let geom: &mut EdgeGeom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        // a traced branch taken by its sampled test, or a given curve with its caller's record
        scx_brep::op::rewrite(
            &mut geom.accuracy,
            match sampled.get(e) {
                Some(&taken) => Some(taken.record()),
                None => known.records.get(e).cloned(),
            },
        );
    }
    // An edge ended on a vertex at a saddle junction: the miss is the vertex's, owed its
    // reach's proof, never the edge's (research 98: an end miss is no distance from the
    // surfaces, so it must not loosen the edge's pcurves or its faces).
    for (v, miss) in saddle.values() {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        let mut r = saddle_end::record(*miss);
        if let Some(old) = rec.accuracy.as_deref() {
            r.acc = if old.acc > r.acc { old.acc } else { r.acc };
            r.basis = r.basis.join(old.basis);
        }
        rec.accuracy = Some(Arc::new(r));
    }
    // A vertex inside the ball about a crossing node of a traced section: its accuracy
    // covers the node run there ([`NodeRun`], row PF2491).
    let limit = res.zone().mm() * MAX_ACCURACY_RATIO;
    for (v, p) in &plan.vertices {
        let Some(acc) = work
            .node_runs
            .iter()
            .filter_map(|n| n.reach(*p))
            .reduce(f64::max)
        else {
            continue;
        };
        if !acc.is_finite() {
            return Err(ReplaceUnsupported::NodeRunPastLimit { vertex: *v }.into());
        }
        // Owed::NodeRunSampled (row PF3905, ruled 12-15): the pin's sampled traces carry no
        // limit on a node run's reach, its trace ending on the junction and the vertex taking
        // the tolerance its edges need. So under Defer and Sample a vertex whose run reaches
        // past the ratio limit takes the measured gap of its edges' ends as its accuracy, the
        // bound deferred; under Prove it is refused (the proved arm is row PF4367).
        let (acc, basis) = if acc > limit {
            let est = cx
                .fork_bound(
                    BoundSite::NodeRunSampled,
                    (),
                    |_, ()| Ok::<_, core::convert::Infallible>(None),
                    |_, lic, ()| sampled::node_run_end_gap(lic, body, &plan, *v, *p),
                )
                .unwrap_or_else(|never| match never {});
            let (gap, stamp) = cx.settle_bound(est, Some((*v).into()));
            let Some(gap) = gap else {
                return Err(ReplaceUnsupported::NodeRunPastLimit { vertex: *v }.into());
            };
            (gap, stamp.join(Basis::Measured))
        } else {
            (acc, Basis::Measured)
        };
        let Some(acc) = Accuracy::new(Length::from_mm(acc)) else {
            return Err(ReplaceUnsupported::NodeRunPastLimit { vertex: *v }.into());
        };
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        let mut r = Recorded { acc, basis };
        if let Some(old) = rec.accuracy.as_deref() {
            r.acc = if old.acc > r.acc { old.acc } else { r.acc };
            r.basis = r.basis.join(old.basis);
        }
        rec.accuracy = Some(Arc::new(r));
    }
    // A recorded edge kept on its own curve over a new run, or carried by the rigid map: its
    // run proved off its walls afresh (PF3009; a union's closed crevice's mouth line moved
    // with both its faces, PF2995).
    // perf: one certified curve-surface gap per face of each such edge (a touch's line).
    let carried = known.carry.as_ref().map(|c| &c.faces);
    // The kept edges with no record before that are recorded now (PF3021): their faces'
    // pcurves are fitted, as a recorded edge's are.
    let mut fresh = BTreeSet::new();
    for (e, (curve, interval)) in &plan.edges {
        if sampled.contains_key(e) || known.records.contains_key(e) {
            continue;
        }
        if let Some(r) = kept_record(
            body,
            *e,
            (&new, &wide, carried),
            (curve, *interval),
            limit,
            &mut budget,
            cx.stop,
        )? {
            if body.edge(*e).is_some_and(|edge| edge.accuracy().is_none()) {
                fresh.insert(*e);
            }
            scx_brep::op::rewrite(
                &mut draft
                    .edge_mut(*e)
                    .ok_or_else(|| absent((*e).into()))?
                    .accuracy,
                Some(r),
            );
        }
    }
    let mut faces = plan.faces;
    let mut capping = Vec::new();
    for c in &caps {
        capping.push(cap::build(&mut draft, c)?);
    }
    for s in &plan.splits {
        split::build(&mut draft, s)?;
    }
    flip::build(&mut draft, &plan.reshape)?;
    capping.extend(step::build(&mut draft, &plan.steps)?);
    // A curved face whose one loop crosses itself (a band the move turns over, #25013)
    // bounds no region of its surface, whichever way the body is finished: the move changes
    // the topology there, which the offset's caller builds another way (a shell's regions,
    // `scx_offset::shell`). Decided here, on the draft's edge curves, before the finish reads
    // the loop's turning and before the face's pcurves are written (the pin's
    // `crossing_loops::loop_crosses_itself`, asked of the offset temporary's faces of one
    // loop): a loop that crosses itself has no pcurves on its surface (PF1907, a notch wall's
    // traced rim run on round its cylinder past the wall's moved floor, winds a whole turn).
    // perf: the meetings of each pair of edges of each replaced curved face of one loop, per
    // offset (PF1888).
    // The pin's local operation (an offset of faces, `Pinches::Part`) goes on with a loop
    // crossing itself at an even number of crossings, two a lens, the kind `crossing::itself`
    // rebuilds after the finish (`replace_faces_opened`), as `replace_faces` does.
    // perf: a loop crossing itself at four or more crossings that `crossing::itself` does not
    // rebuild is refused after the finish, no longer here (ledger-offset-43 slice 1).
    if known.finish == Finish::Crossing {
        let local = known.pinches == Pinches::Part;
        for &f in faces.iter().chain(&capping) {
            let Some(face) = draft.face(f) else {
                continue;
            };
            if face.loops().len() != 1 {
                continue;
            }
            let crosses = if local {
                crate::crossing::draft_loop_crossings(face, res, &mut budget, cx.stop)? % 2 == 1
            } else {
                crate::crossing::draft_loop_crosses_itself(face, res, &mut budget, cx.stop)?
            };
            if crosses {
                return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into());
            }
        }
    }
    // A face on a NURBS surface, or with a traced edge, has pcurves with no closed form:
    // they are fitted (FT6). Every other face's are exact, as before.
    let mut raised = Vec::new();
    for f in &faces {
        if needs_fit(body, *f, (&plan.edges, &fresh), &wide) {
            let fitted = draft
                .write_pcurves_fitting(*f, cx.doc, cx.settings.proofs, &mut budget, cx.stop)
                .map_err(|e| match cx.stop.check() {
                    Err(_) => LocalError::Stopped,
                    Ok(()) => LocalDefect::Pcurves(e).into(),
                })?;
            raised.extend(fitted.into_iter().filter_map(|u| u.raise));
        } else {
            draft
                .write_pcurves(*f, cx.doc)
                .map_err(LocalDefect::Pcurves)?;
        }
    }
    for &f in &capping {
        draft
            .write_pcurves(f, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    faces.extend(capping);
    // A face whose uses stay on its own surface's domain keeps that surface: the wide one is
    // the same there, bit for bit, so the pcurves hold on it.
    for f in wide.keys() {
        let own = match new.get(f) {
            Some(s) => s.clone(),
            None => body
                .face(*f)
                .ok_or_else(|| absent((*f).into()))?
                .surface()
                .clone(),
        };
        let rec = draft.face_mut(*f).ok_or_else(|| absent((*f).into()))?;
        if uses_within(&rec.loops, &own) {
            rec.surface = own;
        }
    }
    // The body's own splits stay too (`PF1686`): two faces on one surface before the move are
    // two faces after it, as the pin keeps every edge but the joins it made
    // (`offset_faces`' `keep_edges`). Faces the move brings onto one surface still merge.
    let protected: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !plan.edges.contains_key(e) && !plan.dropped.contains(e))
        .chain(
            body.splits()
                .into_iter()
                .filter(|e| draft.edge(*e).is_some()),
        )
        .collect();
    draft
        .heal(&protected, cx.doc)
        .map_err(LocalDefect::Absent)?;
    // For an offset ([`replace_faces_crossing`]), a plane face whose loops cross (an inner
    // loop's wall moved past the outer loop's) makes the body the pin's offset temporary: it
    // passes through itself, so the side its shells enclose is not defined, and the caller
    // resolves its crossing loops (`crate::resolve_crossing_loops`, whose edit is finished
    // whole and oriented) or refuses them by its check of the loops. Its orientation is not
    // checked here (solidcraft#18278: three holes' offsets round an island, covering the
    // face's outer loop, wind the temporary's volume negative).
    let crossing = known.finish == Finish::Crossing
        && faces.iter().any(|&f| {
            draft
                .face(f)
                .is_some_and(|face| crate::crossing::draft_loops_cross(face, res))
        });
    let finished = if crossing {
        draft.finish_unoriented(cx.doc)
    } else {
        draft.finish(cx.doc)
    };
    let (made, changes) = finished.map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok((
        Done::new(
            made,
            changes,
            Report::new(Vec::new(), Vec::new(), raised, calls),
        ),
        faces,
    ))
}

/// [`ReplaceRefusal::SeamPassed`], where every arc whose ends passed each other (a negative
/// length in `lengths`, [`Work::passed_ends`]) ends at a seam's end and is outweighed by the
/// arc beyond it. An arc whose ends passed elsewhere, or a rim's whole stretch lost with the
/// seam on it, has no place in the result wherever the seam is: `None`.
fn passed_seam(
    body: &Brep,
    lengths: &BTreeMap<EdgeId, (f64, Circle)>,
    res: Resolution,
) -> Option<ReplaceRefusal> {
    let is_seam = |e: scx_brep::Edge<'_>| {
        let mut on = e.fins().map(|f| f.face);
        matches!((on.next(), on.next(), on.next()), (Some(f), Some(g), None) if f == g)
    };
    let mut passed = None;
    for (&e, (lost, c)) in lengths {
        if *lost >= 0.0 {
            continue;
        }
        let vertex = body.edge(e)?.ends().into_iter().find(|&v| {
            let round = || body.edges().filter(move |x| x.ends().contains(&v));
            round().any(is_seam)
                && round().any(|x| {
                    x.id() != e
                        && lengths.get(&x.id()).is_some_and(|(length, d)| {
                            (c.frame().origin() - d.frame().origin()).length() <= res.xsect().mm()
                                && length + lost > res.xsect().mm()
                        })
                })
        })?;
        passed = passed.or(Some(ReplaceRefusal::SeamPassed { vertex }));
    }
    passed
}

/// The resolutions by which [`loops_hold`] grows loop boxes before it lets them clear a face.
const LOOP_BOX_PAD: f64 = 8.0;

/// Each face among `faces` still bounds a region in `made`: no segment of its loops crosses
/// or touches another, in its own loop or another, and on a plane face no hole lies outside
/// the outer loop or inside another hole. A plane face is read in its plane's coordinates
/// ([`plane_loops`]), a curved one in its uv ([`uv_loops`], tasks `CO29b`). A curved face
/// [`uv_loops`] does not read (an exact pcurve through a chart, a dense traced one) has its
/// loops told apart by enclosures of their pcurves instead ([`uv_boxes_apart`], task
/// `CO29d`, `CO29e`): loops within the zone are refused as crossing, one loop coming back
/// within the zone of itself as crossing itself, and loops it cannot tell apart within its
/// budget are refused by name. Where no seam edge cuts a periodic direction, or a loop wraps
/// round it, loops are also told apart a whole period on. A plane face with an edge its
/// reader does not take, or one whose region the planar check leaves undecided, is not
/// checked here. Faces whose loops' boxes and joints stand apart
/// ([`loops_apart`]) are cleared without the exact check. A plane face whose loops pass a
/// vertex more than once is judged with those corners cut ([`touches_hold`]).
pub(crate) fn loops_hold(made: &Brep, faces: &BTreeSet<FaceId>) -> Result<(), LocalError> {
    judged(
        made,
        faces,
        Judge::Seen,
        Crossings::Refused,
        &BTreeMap::new(),
    )
}

/// [`loops_hold`], with the [`Verdict`]s already read off `made` ([`themselves_resolved`])
/// taken as they are instead of read again (SD192).
pub(crate) fn loops_hold_read(
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    read: &BTreeMap<FaceId, Verdict>,
) -> Result<(), LocalError> {
    judged(made, faces, Judge::Seen, Crossings::Refused, read)
}

/// What [`judge_loops`] makes of a plane face whose loops cross one another.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Crossings {
    /// [`ReplaceRefusal::LoopsCross`].
    Refused,
    /// Left to the caller, which meets its faces through crossing loops ([`Finish::Crossing`]).
    Left,
}

/// What [`judge_loops`] takes for a region where it cannot tell.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Judge {
    /// A face not seen to fail: the replacement kept its loops' order, so they are apart
    /// unless something says otherwise.
    Seen,
    /// Only a face proved to be one, for loops that stood on each other before
    /// ([`crate::part`]); any other is [`ReplaceRefusal::LoopsUnchecked`].
    Proved,
}

/// [`loops_hold`], with what is taken of a face it cannot read or decide.
pub(crate) fn judge_loops(
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    bar: Judge,
    crossings: Crossings,
) -> Result<(), LocalError> {
    judged(made, faces, bar, crossings, &BTreeMap::new())
}

/// [`judge_loops`], with a face of `read` taken by its [`Verdict`] there, read off `made`.
fn judged(
    made: &Brep,
    faces: &BTreeSet<FaceId>,
    bar: Judge,
    crossings: Crossings,
    read: &BTreeMap<FaceId, Verdict>,
) -> Result<(), LocalError> {
    let unsure = |f: FaceId| match bar {
        Judge::Seen => Ok(()),
        Judge::Proved => Err(LocalError::from(ReplaceRefusal::LoopsUnchecked { face: f })),
    };
    let zone = made.resolution().zone().mm();
    for &f in faces {
        let Some(face) = made.face(f) else {
            continue;
        };
        if !matches!(face.surface(), Surface::Plane(_)) {
            let verdict = read
                .get(&f)
                .cloned()
                .unwrap_or_else(|| curved_verdict(face, made.resolution()));
            match verdict {
                Verdict::Holds => {}
                Verdict::Unsure => unsure(f)?,
                Verdict::Refused(r) => return Err(r.into()),
            }
            continue;
        }
        let Some(mut loops) = plane_held_loops(face) else {
            unsure(f)?;
            continue;
        };
        if loops.is_empty() || loops_apart(&loops, LOOP_BOX_PAD * zone) {
            continue;
        }
        if let Some(lobes) = Lobes::of(face, &loops) {
            touches_hold(f, &lobes, made.resolution())?;
            continue;
        }
        let outer = loops.remove(0);
        match Region::new(outer, loops, made.resolution()) {
            Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
                if a.in_loop == b.in_loop =>
            {
                return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into());
            }
            Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. })
                if crossings == Crossings::Left => {}
            Err(
                PlanarError::Crossing { .. }
                | PlanarError::Touching { .. }
                | PlanarError::HoleOutside { .. }
                | PlanarError::HoleInHole { .. },
            ) if crossings == Crossings::Refused => {
                return Err(ReplaceRefusal::LoopsCross { face: f }.into());
            }
            Ok(_) | Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) => {}
            Err(_) => unsure(f)?,
        }
    }
    Ok(())
}

/// [`judge_loops`]' finding on a face not on a plane, read from its uv loops alone (so the
/// same whatever [`Judge`] and [`Crossings`] it is judged with).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Verdict {
    /// Its loops are apart and none crosses itself.
    Holds,
    /// Read but not decided: taken as [`Judge`] says.
    Unsure,
    /// Found crossing: the refusal.
    Refused(ReplaceRefusal),
}

/// [`Verdict`] of `face`, not on a plane: its uv loops read, or where they cannot be, their
/// boxes ([`uv_boxes_apart`]). Which uv loop is outer is the record's order, not the
/// surface's, so only a crossing is judged.
pub(crate) fn curved_verdict(face: Face<'_>, res: Resolution) -> Verdict {
    let f = face.id();
    let zone = res.zone().mm();
    let Some(mut loops) = uv_loops(face, zone) else {
        return match uv_boxes_apart(face, zone) {
            BoxVerdict::Apart => Verdict::Holds,
            BoxVerdict::Near => Verdict::Refused(ReplaceRefusal::LoopsCross { face: f }),
            BoxVerdict::NearItself => {
                Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f })
            }
            BoxVerdict::Unchecked => Verdict::Refused(ReplaceRefusal::LoopsUnchecked { face: f }),
        };
    };
    if loops.is_empty() || loops_apart(&loops, LOOP_BOX_PAD * zone) {
        return Verdict::Holds;
    }
    let outer = loops.remove(0);
    match Region::new(outer, loops, res) {
        Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
            if a.in_loop == b.in_loop =>
        {
            Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f })
        }
        Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. }) => {
            Verdict::Refused(ReplaceRefusal::LoopsCross { face: f })
        }
        Ok(_) | Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) => {
            Verdict::Holds
        }
        Err(_) => Verdict::Unsure,
    }
}

/// [`curved_verdict`] of `f` where it is a face of one loop not on a plane, the faces
/// [`crate::crossing::itself`] reads for a loop crossing itself; `None` for any other face.
pub(crate) fn one_loop_verdict(made: &Brep, f: FaceId) -> Option<Verdict> {
    let face = made.face(f)?;
    if matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return None;
    }
    Some(curved_verdict(face, made.resolution()))
}

/// Whether plane face `f` still bounds a region where its loops pass a vertex more than once,
/// as where walls standing on it touch along an edge: no segment crosses another away from
/// those vertices, and no hole lies outside the outer loop or in another. `None` for a face
/// not on a plane, one with an edge other than a line, an arc or a circle, and one whose
/// loops pass every vertex once, which its region judges as it is.
#[must_use]
pub fn touching_loops_hold(body: &Brep, f: FaceId) -> Option<bool> {
    let face = body.face(f)?;
    let loops = plane_loops(face)?;
    let lobes = Lobes::of(face, &loops)?;
    Some(touches_hold(f, &lobes, body.resolution()).is_ok())
}

/// How far apart, in zones, the cut corners at a touch may come to stand before the touch is
/// taken for a crossing ([`touches_hold`]).
const TOUCH_SPREAD: f64 = 4.0;

/// Plane face `f`, whose loops pass a vertex more than once, still bounds a region: with each
/// corner there cut off by a short chord ([`Lobes::cut`]), no segment crosses or touches
/// another and no hole lies outside the outer loop or in another. The walls at such a vertex
/// meet within the tolerance of it, so their sections run within the zone of each other there
/// (an arc's length of it, for walls tangent along an edge) and may cross inside it. The cut
/// grows until they stand clear; corners still not clear where they are [`TOUCH_SPREAD`]
/// zones apart cross. A crossing the cut would hide, a lens past the zone a few zones deep,
/// is found first on the edges' own curves ([`Lobes::legs_cross`]).
pub(crate) fn touches_hold(f: FaceId, lobes: &Lobes, res: Resolution) -> Result<(), LocalError> {
    let zone = res.zone().mm();
    match lobes.legs_cross(zone, TOUCH_SPREAD * zone) {
        Some(true) => return Err(ReplaceRefusal::LoopCrossesItself { face: f }.into()),
        Some(false) => return Err(ReplaceRefusal::LoopsCross { face: f }.into()),
        None => {}
    }
    let mut s = LOOP_BOX_PAD * zone;
    let mut why = ReplaceRefusal::LoopsUnchecked { face: f };
    while let Some((mut segs, apart)) = lobes.cut(s) {
        let outer = segs.remove(0);
        let one_loop = |a: LoopId, b: LoopId| {
            let from = |l: LoopId| match l {
                LoopId::Outer => lobes.from.first(),
                LoopId::Hole(i) => lobes.from.get(i + 1),
            };
            from(a) == from(b)
        };
        why = match Region::new(outer, segs, res) {
            Ok(_) => return Ok(()),
            Err(PlanarError::Crossing { a, b } | PlanarError::Touching { a, b })
                if one_loop(a.in_loop, b.in_loop) =>
            {
                ReplaceRefusal::LoopCrossesItself { face: f }
            }
            Err(
                PlanarError::Crossing { .. }
                | PlanarError::Touching { .. }
                | PlanarError::HoleOutside { .. }
                | PlanarError::HoleInHole { .. },
            ) => ReplaceRefusal::LoopsCross { face: f },
            Err(_) => ReplaceRefusal::LoopsUnchecked { face: f },
        };
        if apart > TOUCH_SPREAD * zone {
            break;
        }
        s *= 2.0;
    }
    Err(why.into())
}

/// The replaced faces' new surfaces, the widened ones, and the faces the rigid map carries
/// ([`kept_record`]).
type Walls<'a> = (
    &'a BTreeMap<FaceId, Surface>,
    &'a BTreeMap<FaceId, Surface>,
    Option<&'a BTreeSet<FaceId>>,
);

/// The record of edge `e` of `body` kept on its own curve, none of its faces replaced, where it
/// has one: a touch the boolean read within the coincidence reach stands off its walls by up
/// to it (PF1179; a pin the resolution off a rib's flat side leaves its four-fin line on the
/// pin and the resolution off the rib, row PF3009). The old record bounds the old run only,
/// and a moved end lengthens or shortens it, so the new run `interval` of `curve` is proved
/// afresh: [`Claim::CurveOnSurfaces`], the largest certified gap from each of its faces'
/// surfaces as the replacement reads them (`surfaces`: the replaced faces' new ones, then the
/// widened ones). The pcurve writer reads it as the edge's reach; without it the edge's
/// exact miss past the zone was a defect. The same for an edge whose faces the rigid map
/// moves together (`carried`, [`Carry`]): its curve is the old one's image, which stands off
/// the new walls as the old did up to the map's rounding, so it is proved afresh against the
/// new surfaces (a union's closed crevice's mouth line moved with both pins, PF2995). A touch's
/// line with no record is recorded so only where the exact pcurve writer would not lift it
/// onto an analytic wall (PF3021). `None` for an edge with no record that it lifts (or of two
/// fins, or on a spline), or one a replaced face holds where the map does not carry every
/// face of it (its curve is a section met anew, recorded by its own route).
///
/// # Errors
///
/// [`ReplaceUnsupported::KeptEdgeUnproved`] where a gap is not proved within `limit` (the
/// ratio limit of the zone); [`LocalError::Stopped`] when stopped; the budget running out.
fn kept_record(
    body: &Brep,
    e: EdgeId,
    (new, wide, carried): Walls<'_>,
    (curve, interval): (&Curve, Extent1d),
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<Recorded>>, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    // A replaced face's edge is kept here only where the map carries every face of it (as
    // `carries_edge`): an edge between a carried face and an unmoved one is a section met
    // anew, recorded by its own route.
    let met = edge.fins().any(|f| new.contains_key(&f.face))
        && !edge
            .fins()
            .all(|f| carried.is_some_and(|c| c.contains(&f.face)));
    if met {
        return Ok(None);
    }
    let wall = |face: FaceId| -> Result<&Surface, LocalError> {
        match wide.get(&face).or_else(|| new.get(&face)) {
            Some(s) => Ok(s),
            None => Ok(body
                .face(face)
                .ok_or_else(|| absent(face.into()))?
                .surface()),
        }
    };
    // An edge with no record (PF3021): a touch the boolean read within the zone records
    // nothing, yet its line may stand off a wall by up to it (a pin half the resolution off a
    // rib's flat side), or, its run grown, past it (a cone's generator along a leaning rib).
    // The pin keeps such an edge at its source tolerance and grows it to cover the gap it
    // measures after the offset (`keep_source_tolerances`, then
    // `validate_and_update_tolerances`). Here each analytic wall is asked up front the exact
    // pcurve writer's own question ([`pcurve_standing`], its samples against the
    // approximation tolerance): where it lifts the line onto every wall the writer does as
    // before (no record); where it would not (a line standing the tolerance itself off,
    // where the samples' rounding decides, as the certified gap cannot), the edge is
    // recorded as a recorded one is, so its faces' pcurves go to the fitting writer
    // ([`needs_fit`]). A spline curve or wall is left to its own route, as before, and so is
    // an edge of two fins.
    if edge.accuracy().is_none() {
        // Only a touch's line (more than two fins) is asked: an edge of two faces with no
        // record is their section, which the writer lifts onto both (main's route, unasked).
        if matches!(curve, Curve::Nurbs(_)) || edge.fins().len() <= 2 {
            return Ok(None);
        }
        let mut lifts = true;
        for fin in edge.fins() {
            let s = wall(fin.face)?;
            if !is_analytic(s) {
                return Ok(None);
            }
            // perf: the exact writer's sampled lifting test, once more per wall of each kept
            // touch line with no record (a closed form and its samples; PF3021 cylinder cases
            // +1.6-2.2% of the op).
            match pcurve_standing(curve, s, interval, body.resolution()) {
                Ok(_) => {}
                Err(
                    PcurveError::NotOnSurface { .. }
                    | PcurveError::Inexact { .. }
                    | PcurveError::NoClosedForm { .. },
                ) => lifts = false,
                // Any other cause is the writer's to state, as before.
                Err(_) => return Ok(None),
            }
        }
        if lifts {
            return Ok(None);
        }
    }
    let mut most = 0.0_f64;
    for fin in edge.fins() {
        let s = wall(fin.face)?;
        let aim = record_aim(body.resolution().zone().mm());
        match curve_surface_gap(curve, &interval, s, aim, budget, stop) {
            // A record made here for an edge with none states the gap as the writers read it
            // at their samples: a line standing the zone itself off reads past its certified
            // bound by their rounding (PF3021, the cone one resolution off), and the fitting
            // writer reads such a use past its reach as off the surface.
            Ok(gap) if gap.exceeds(limit) == Some(false) => {
                let read = if edge.accuracy().is_none() {
                    standing_rounding(curve, s, interval)
                } else {
                    0.0
                };
                most = most.max(gap.upper() + read);
            }
            Err(GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            }) => return Err(CurveError::Exhausted(x).into()),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(LocalError::Stopped),
            _ => return Err(ReplaceUnsupported::KeptEdgeUnproved { edge: e }.into()),
        }
    }
    let bound = Length::from_mm(most);
    let Some(acc) = Accuracy::new(bound) else {
        return Err(ReplaceUnsupported::KeptEdgeUnproved { edge: e }.into());
    };
    Ok(Some(Arc::new(Recorded {
        acc,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })))
}

/// The aim a kept or run-on edge's record is proved to: a width of 1/64 of the zone `zone`
/// (as the boolean's lens records, scx-boolean `build::lens`), so the record states the
/// edge's own gap to within that, not the first bound under the refusal limit (zone times
/// [`MAX_ACCURACY_RATIO`]), which later ops would read as the edge's reach.
pub(crate) fn record_aim(zone: f64) -> Aim {
    Aim::Width(zone / 64.0)
}

/// Whether face `f`'s pcurves need the fitting writer: its surface is not analytic, or one
/// of its edges' curves (new or kept) is a traced NURBS curve.
fn needs_fit(
    body: &Brep,
    f: FaceId,
    (edges, fresh): (&BTreeMap<EdgeId, (Curve, Extent1d)>, &BTreeSet<EdgeId>),
    wide: &BTreeMap<FaceId, Surface>,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    if wide.contains_key(&f) || !is_analytic(face.surface()) {
        return true;
    }
    face.uses().any(|u| {
        let e = u.record().edge;
        // An edge with a recorded accuracy stands off its faces by up to it (a touch read at
        // the coincidence reach, PF1179), carried or cut: it has no exact pcurve.
        // So too one recorded by the replacement ([`kept_record`], PF3021).
        if fresh.contains(&e) || body.edge(e).is_some_and(|edge| edge.accuracy().is_some()) {
            return true;
        }
        match edges.get(&e) {
            Some((c, _)) => matches!(c, Curve::Nurbs(_)),
            None => body.edge(e).is_some_and(|edge| {
                matches!(
                    &edge.geometry().shape,
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                )
            }),
        }
    })
}

/// Whether every use of `loops` lies in `s`'s domain: each pcurve's enclosure over eighths of
/// its interval inside the domain grown by a billionth of its width (the rounding of a
/// pcurve that ends on the domain's side).
pub(crate) fn uses_within(loops: &[scx_brep::LoopRecord], s: &Surface) -> bool {
    let d = s.domain();
    let inside = |p: ParamDomain, lo: f64, hi: f64| match p {
        ParamDomain::Bounded(e) => {
            let slack = 1.0e-9 * e.length();
            lo >= e.min() - slack && hi <= e.max() + slack
        }
        _ => true,
    };
    loops.iter().flat_map(|l| &l.uses).all(|u| match &u.geom {
        scx_brep::UseGeom::Pcurve { curve, interval } => (0..8).all(|i| {
            let (a, b) = (
                interval.evaluate(f64::from(i) / 8.0),
                interval.evaluate(f64::from(i + 1) / 8.0),
            );
            let bx = curve.enclose_over(a, b);
            inside(d.u, bx.x.lo, bx.x.hi) && inside(d.v, bx.y.lo, bx.y.hi)
        }),
        scx_brep::UseGeom::Point(p) => inside(d.u, p.x, p.x) && inside(d.v, p.y, p.y),
    })
}

/// What the replacement reads while it plans.
pub(crate) struct Work<'a, 'b> {
    pub(crate) body: &'a Brep,
    /// The replaced faces' new surfaces, oriented once planned.
    pub(crate) new: BTreeMap<FaceId, Surface>,
    pub(crate) res: Resolution,
    /// How far a computed point may stand from each surface it lies on.
    pub(crate) tol: f64,
    pub(crate) budget: &'b mut Budget,
    pub(crate) stop: &'b Stop,
    /// The intersections made.
    pub(crate) calls: u64,
    /// The faces moved by one rigid map, if any.
    pub(crate) carry: Option<Carry>,
    /// The new curves the caller gives ([`replace_faces_given`]).
    pub(crate) given: BTreeMap<EdgeId, Curve>,
    /// The new points of smooth vertices the caller gives ([`replace_faces_crossing`]).
    pub(crate) images: BTreeMap<VertexId, Point3>,
    /// The NURBS surfaces of the faces round the change continued past their domains
    /// (LO1's [`extend`]): the same surface on the old domain, so the new edges and vertices
    /// can lie past it.
    pub(crate) wide: BTreeMap<FaceId, Surface>,
    /// Set on the second plan: no surface is continued.
    pub(crate) no_wide: bool,
    /// What the continuations in [`Work::wide`] owe ([`Work::widen`]), for the operation to
    /// note.
    pub(crate) owed: Vec<Owed>,
    /// The feet found on NURBS curves so far ([`Feet`]).
    pub(crate) feet: Feet,
    /// Where a loose traced branch may be taken by the pin's sampled span test (the face
    /// replacement's own sections, `PT16b`), what was so taken; `None` refuses it
    /// `Uncertified` as before.
    pub(crate) sampled: Option<Sampled>,
    /// The sections joined through a crossing node ([`nodes::through`]).
    pub(crate) noded: Vec<Arc<NurbsCurve<3>>>,
    /// The certified runs of traced crossings beside their crossing nodes ([`NodeRun`]).
    pub(crate) node_runs: Vec<NodeRun>,
    /// The frame the heal's reach is held in ([`crate::delete::Held`], PF808).
    pub(crate) held: crate::delete::Held,
    /// A shell's open faces, which stay ([`replace_faces_opened`]).
    pub(crate) open: BTreeSet<FaceId>,
    /// An inward shell that opens faces ([`Offsetting::Body`] with `inset`): an edge, not
    /// closed on itself, between two plane faces, whose ends both stand where neighbours' new
    /// surfaces cut its section ([`Work::edge`]), the cut at its end vertex coming first along
    /// the old run, runs the other way, from its start vertex's place to its end vertex's
    /// (the pin's inverted edge, `TrimmedEdge::inverted`, solidcraft#16983): the faces' new
    /// surfaces beside it have crossed over it (a lip thinner than the wall), and the faces
    /// that turn inside out with it are rebuilt after
    /// (`crate::resolve_plane_loops_crossing_themselves`). Elsewhere such an edge does not
    /// close the gap, as before.
    pub(crate) inverts: bool,
    /// The vertices placed where neighbours' new surfaces cut an edge's section (the pin's
    /// trim points that are cuts), not carried, capped, split or kept ([`Work::inverts`]).
    pub(crate) cut: BTreeSet<VertexId>,
    /// The extension distances a deletion's extended closure tries
    /// ([`crate::delete::Distances`]).
    pub(crate) distances: crate::delete::Distances,
    /// The certified fit accuracies of the new surfaces that are fitted nets ([`Known`]).
    pub(crate) fits: BTreeMap<FaceId, Accuracy>,
    /// The definitions some new surfaces' nets follow ([`Known`]), asked first for a
    /// section of their net ([`Self::defined_section`]).
    pub(crate) definitions: Vec<Arc<Procedural>>,
    /// The margins the caller sizes its faces' sections by ([`Known::reaches`]).
    pub(crate) reaches: BTreeMap<FaceId, f64>,
    /// Where a deletion's collapse candidates would move the gap's junctions, each as found
    /// and before its spokes are checked ([`crate::emptied_rounds`], PF4915); `None` records
    /// nothing.
    pub(crate) proposed: Option<Vec<BTreeMap<VertexId, Point3>>>,
}

/// The traced branches a replacement took by the pin's sampled span test
/// ([`general::refit`], `Owed::TracedSpan`), or traced under [`Proofs::Sample`] with the
/// march's spans taken by that test (`DecisionSite::MarchCert`, row PF3762), and the edges
/// built on them: each such edge is recorded with the branch's [`Taken`] record.
#[derive(Default)]
pub(crate) struct Sampled {
    /// The caller's proofs: under [`Proofs::Sample`] the sections are traced through the
    /// march's decision fork ([`general::intersect_crossing_under`]).
    proofs: Proofs,
    /// Whether a loose branch is refit by the pin's sampled span test (the face
    /// replacement's own sections); else only the march's fork decides ([`Sampled::marching`]).
    refit: bool,
    /// Each refit or decided branch and its record: an accuracy by construction (a branch
    /// whose deviation is NaN or infinite is refused, never recorded exact, PF1570).
    curves: Vec<(Arc<NurbsCurve<3>>, Taken)>,
    /// The edges whose new curve is one of `curves` (or joined from them), with its record.
    edges: BTreeMap<EdgeId, Taken>,
    /// The marks of decided sections with no branch: what they decided (that the surfaces
    /// do not cross there) is on no edge, so the operation's result records it.
    unbuilt: Vec<Mark>,
    /// The vertices capped ([`cap`], row `PT16c`).
    caps: Vec<cap::Cap>,
    /// Where each edge at a capped vertex now ends there.
    ends: BTreeMap<(EdgeId, VertexId), Point3>,
    /// The edges ended on a vertex their section misses at a saddle junction of fitted
    /// surfaces ([`saddle_end`], row `PF2256`), with the vertex missed and the miss.
    saddle: BTreeMap<EdgeId, (VertexId, Accuracy)>,
    /// Each certified branch that proves the crossing (`CurveBound::ToIntersection`), with its
    /// certificate as a record: written only on an edge ended at a saddle junction, whose
    /// curve turns there as tightly as the hyperbola its fitted surfaces part the junction
    /// into, so the body check can read that turn as the crossing's own knee
    /// (`scx_check::knee`, row `PF4296`); a decided branch records its bound already.
    proved: Vec<(Arc<NurbsCurve<3>>, Taken)>,
}

/// The sampled arms of the replacement's bound sites (research 105, site lint L8).
mod sampled {
    use scx_brep::{Brep, EdgeShape, VertexId};
    use scx_num::cert::{Licence, Unproved};
    use scx_num::vector3d::Point3;

    /// The Sample arm of `NodeRunSampled`: the accuracy of vertex `v`, placed at `p`, whose
    /// node run's reach is past the ratio limit: the largest distance from `p` of an end at
    /// `v` of its edges' curves as the plan builds them (the pin's trace ends on the
    /// junction, and the vertex takes the tolerance its edges' ends need), rounded up. `None`
    /// (refused) where no curve ends there or a gap is not finite.
    // the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
    #[allow(clippy::unnecessary_wraps)]
    pub(super) fn node_run_end_gap(
        lic: &Licence<'_>,
        body: &Brep,
        plan: &super::Plan,
        v: VertexId,
        p: Point3,
    ) -> Result<Unproved<Option<f64>>, core::convert::Infallible> {
        let gap = (|| {
            let mut gap: Option<f64> = None;
            for e in body.vertex(v)?.edges() {
                if plan.dropped.contains(&e.id()) {
                    continue;
                }
                let (curve, interval) = match plan.edges.get(&e.id()) {
                    Some((c, i)) => (c, *i),
                    None => match e.shape() {
                        EdgeShape::Curve { curve, interval } => (curve, *interval),
                        EdgeShape::Collapsed => continue,
                    },
                };
                for (end, t) in e.ends().into_iter().zip([interval.min(), interval.max()]) {
                    if end == v {
                        let d = (curve.point(t) - p).length();
                        if !d.is_finite() {
                            return None;
                        }
                        gap = Some(gap.map_or(d, |g| g.max(d)));
                    }
                }
            }
            gap.map(|g| g * (1.0 + 4.0 * f64::EPSILON))
        })();
        Ok(lic.unproved(gap))
    }
}

/// A traced crossing's run beside a crossing node (row PF2491): where two surfaces are
/// tangent, the spans of a crossing touching its node are bounded only by their reach from
/// the node plus the node's error, so the crossing holds its tight bound only outside a
/// ball about the node ([`general::Away`]). A vertex the section's edge ends at inside that
/// ball records the run in its accuracy, as the pin grows a vertex's tolerance there: the
/// crossing's true points beside the node lie within the ball's radius of the node, plus the
/// branch's whole bound (that of its node-side spans), so within that plus the vertex's
/// distance from the node of the vertex.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NodeRun {
    /// The node.
    at: Point3,
    /// The ball about it holding the crossing's node-side spans.
    radius: f64,
    /// The crossing's whole bound, its node-side spans' (`Certificate::curve`).
    bound: f64,
}

impl NodeRun {
    /// The accuracy a vertex at `p` takes from this run: `|p - node| + radius + bound`,
    /// rounded up; `None` where `p` lies outside the ball.
    fn reach(&self, p: Point3) -> Option<f64> {
        let d = (p - self.at).length();
        (d <= self.radius).then_some((d + self.radius + self.bound) * (1.0 + 4.0 * f64::EPSILON))
    }
}

impl Sampled {
    /// No branch taken yet, the sections traced under `proofs`.
    pub(crate) fn under(proofs: Proofs) -> Self {
        Self {
            proofs,
            refit: true,
            ..Self::default()
        }
    }

    /// No branch taken yet, the sections traced under `proofs` through the march's fork
    /// alone: a loose branch is refused as before, never refit (the face deletion's ring,
    /// row PF1146, whose Prove and Defer results stay as they were).
    pub(crate) fn marching(proofs: Proofs) -> Self {
        Self {
            proofs,
            refit: false,
            ..Self::default()
        }
    }

    /// The branches taken, each with its record, and the marks of the decided sections with
    /// no branch: what a caller that traced its own sections so (the face deletion's ring,
    /// row PF1146) records on the edges it builds from them, and on the body.
    pub(crate) fn into_taken(self) -> (Vec<(Arc<NurbsCurve<3>>, Taken)>, Vec<Mark>) {
        (self.curves, self.unbuilt)
    }
}

/// How a branch in [`Sampled::curves`] was taken, and so the record of an edge built on it:
/// refit by the pin's sampled span test (`Basis::Sampled` owing `Owed::TracedSpan`, with the
/// refit's sampled deviation), or traced with its spans decided by that test
/// (`Basis::Decided` owing `Owed::MarchCert`, with the bound its samples read).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Taken {
    acc: Accuracy,
    basis: Basis,
}

impl Taken {
    /// A branch refit by the sampled span test with deviation `dev`.
    const fn refit(dev: Accuracy) -> Self {
        Self {
            acc: dev,
            basis: Basis::Sampled {
                owed: Owed::TracedSpan,
            },
        }
    }

    /// The record of a curve joined from branches taken as `self` and `other`: the larger
    /// accuracy, the bases joined ([`Basis::join`]).
    pub(crate) fn join(self, other: Self) -> Self {
        Self {
            acc: if self.acc >= other.acc {
                self.acc
            } else {
                other.acc
            },
            basis: self.basis.join(other.basis),
        }
    }

    /// The record of an edge on such a branch.
    pub(crate) fn record(self) -> Arc<Recorded> {
        Arc::new(Recorded {
            acc: self.acc,
            basis: self.basis,
        })
    }
}

/// The geometry the draft is given.
struct Plan {
    vertices: BTreeMap<VertexId, Point3>,
    /// The touches kept whole ([`Work::kept_pinch`]): each keeps its recorded accuracy.
    kept: BTreeSet<VertexId>,
    edges: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// Every face with a fin on a changed edge, and the replaced faces.
    faces: BTreeSet<FaceId>,
    /// The collapsed edges (poles) the new surfaces leave off the body (research 80 `OF16`):
    /// removed with their uses.
    dropped: BTreeSet<EdgeId>,
    /// The vertices split ([`split`], row `LO15`).
    splits: Vec<split::Split>,
    /// The edges squeezed out or flipped ([`flip`]).
    reshape: flip::Reshape,
    /// The step walls ([`step`]).
    steps: Vec<step::Step>,
}

/// How a moved vertex is placed.
enum Placing {
    /// By the carry's map: every face round it moves with it.
    Carried,
    /// At a pole or seam crossing of its one face.
    Lone(FaceId),
    /// Where one of its edges' curves meets a surface of one of its faces.
    Hit,
    /// A pole of its face that the new surfaces leave off the body: on the section of its
    /// two faces nearest the new pole ([`Work::pole_leaves`]).
    Leaves(FaceId),
}

/// What a traced section does with a branch that is not certified to the bar and that the
/// sampled span test does not take ([`Work::trace_with`]).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Loose {
    /// The section is refused, [`SsiError::Uncertified`].
    Refuse,
    /// The branch is kept among the pieces, and the section is [`NewCurve::Kept`]: the
    /// caller picks its pieces itself, through [`kept::Picks`], which refuses a loose one.
    Keep,
}

/// A branch [`Loose::Keep`] kept, with the point its trace named.
type Held = (Arc<NurbsCurve<3>>, Point3);

/// What a caller carries into [`replace_judged`] from how it made the faces: the given edges'
/// records, the fitted faces' accuracies, and the procedural definitions their nets follow.
/// What an offset knows of its new surfaces ([`replace_faces_opened`]): the nets' fits, the
/// definitions some nets follow, and the faces' margins.
type NewSurfaces = (
    BTreeMap<FaceId, Fit>,
    Vec<Arc<Procedural>>,
    BTreeMap<FaceId, f64>,
);

type Carried = (
    BTreeMap<EdgeId, Arc<Recorded>>,
    BTreeMap<FaceId, Accuracy>,
    Vec<Arc<Procedural>>,
);

/// A blend's surface as its placed net, which its points are exactly
/// ([`Procedural::exact_net`]); `None` for any other surface.
fn net_of_blend(s: &Surface) -> Option<Surface> {
    match s {
        Surface::Procedural(p) if matches!(p.definition(), scx_surface::Definition::Blend(_)) => {
            p.exact_net().map(|n| Surface::Nurbs(Arc::new(n.clone())))
        }
        _ => None,
    }
}

/// A certified traced section ([`Work::trace`]).
pub(crate) enum Trace {
    /// The surfaces are one where they meet, and no branch leaves the overlap.
    Coincident,
    /// The branches, each certified or recorded Sampled ([`Work::sampled`]), and the isolated
    /// points where the surfaces touch.
    Pieces {
        pieces: Vec<IntersectionCurve>,
        touches: Vec<Point3>,
    },
}

/// A curve's crossing with a surface: its parameter on the curve, its point, how they meet.
type Crossing = (f64, Point3, HitContact);

/// An edge's curve after the replacement, before its piece is chosen.
#[derive(Clone)]
pub(crate) enum NewCurve {
    /// The pieces of its faces' new surfaces' intersection, and whether it gave points only.
    Pieces(Vec<IntersectionCurve>, bool),
    /// The pieces of the replacement's own section of an edge's two new surfaces, some not
    /// certified to the bar ([`Work::edge_section`], row PF2487): reached only through
    /// [`Self::picks`].
    Kept(kept::Kept),
    /// A seam's new iso line: a cylinder's or cone's ruling, a sphere's meridian, a torus's
    /// meridian or parallel.
    Seam(Curve),
    /// The old curve under the carry's map, and its interval moved onto the image.
    Carried(Curve, Extent1d),
    /// The caller's curve ([`replace_faces_given`]), running as the old one did.
    Given(Curve),
    /// The surfaces are one.
    Coincident,
}

impl NewCurve {
    /// The pieces of a section, to pick an edge's or a vertex's curve from; `None` for any
    /// other curve. A pick of a loose branch is refused ([`kept::Picks::pick`]).
    pub(crate) fn picks(&self) -> Option<kept::Picks<'_>> {
        match self {
            Self::Pieces(ps, _) => Some(kept::Picks::sure(ps)),
            Self::Kept(k) => Some(k.picks()),
            _ => None,
        }
    }
}

pub(crate) const fn is_analytic(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

const SIDES: [Approach; 2] = [Approach::Above, Approach::Above];

/// Maximum distance for Cartesian plane frames. Along the normal the farthest
/// point is at one end of the moved vertices' range. Off the normal the
/// projection can still leave a rounding residual. Use the ends only if those
/// residuals cannot change the maximum squared distance, in either sum order.
fn axial_far<'a>(new: impl Iterator<Item = &'a Surface>, points: Extent3d) -> Option<f64> {
    let axial = |a: Vec3| {
        let v = a.map(f64::abs);
        v == Vec3::X || v == Vec3::Y || v == Vec3::Z
    };
    let (lo, hi) = (points.min(), points.max());
    let mut scale = lo.max_dimension().max(hi.max_dimension()).max(1.0);
    let mut far = 0.0_f64;
    for s in new {
        let Surface::Plane(plane) = s else {
            return None;
        };
        let frame = plane.frame();
        let (x, y, o) = (*frame.x(), *frame.y(), frame.origin());
        if !axial(x) || !axial(y) {
            return None;
        }
        let (a, b, c) = if x.x == 0.0 && y.x == 0.0 {
            (lo.x, hi.x, o.x)
        } else if x.y == 0.0 && y.y == 0.0 {
            (lo.y, hi.y, o.y)
        } else {
            (lo.z, hi.z, o.z)
        };
        scale = scale.max(o.max_dimension());
        far = far.max((a - c).abs()).max((b - c).abs());
    }
    // Each tangential residual is p - (o + (p - o)). All three
    // operations are on magnitudes below 4 * scale. The floor of 1
    // covers subnormals. An overflowing square keeps the usual scan.
    let e = 16.0 * f64::EPSILON * scale;
    let d = far * far;
    (d.is_finite() && d + (e * e + e * e) == d).then(|| Vec3::new(far, 0.0, 0.0).length())
}

/// A cylinder's nearest point is on one turn, at the vertex's projected
/// height. Bound all these feet at once, including height rounding. A
/// cylinder or vertex can be skipped if even the farthest corner cannot
/// raise the maximum. Use the same coordinate differences, squares and
/// square root as in the actual distance.
fn cylinder_far<'a>(new: impl Iterator<Item = &'a Surface>, points: &[Point3]) -> Option<f64> {
    let b = Extent3d::hull(points.iter().copied())?;
    let mut far = 0.0_f64;
    for s in new {
        let Surface::Cylinder(c) = s else { return None };
        let h = c.foot_height_over(&b, 0.0);
        let uv = Extent2d::from_bounds(0.0, h.lo, c.arcs().length(), h.hi)?;
        let feet = s.box_over_whole_arcs(uv)?;
        let (a, z) = (b.max() - feet.min(), feet.max() - b.min());
        if Vec3::new(a.x.max(z.x), a.y.max(z.y), a.z.max(z.z)).length() <= far {
            continue;
        }
        for &p in points {
            if feet.max_distance_to_point(p) > far {
                far = far.max(c.invert(p, None).foot().distance);
            }
        }
    }
    Some(far)
}

impl Work<'_, '_> {
    /// Whether the carry moves face `f`.
    fn carries_face(&self, f: FaceId) -> bool {
        self.carry.as_ref().is_some_and(|c| c.faces.contains(&f))
    }

    /// Whether the carry moves both faces of edge `e`.
    fn carries_edge(&self, e: EdgeId) -> Result<bool, LocalError> {
        if self.carry.is_none() {
            return Ok(false);
        }
        Ok(self.around(e)?.iter().all(|&f| self.carries_face(f)))
    }

    /// Whether the carry moves every face round vertex `v`.
    fn carries_vertex(&self, v: VertexId) -> Result<bool, LocalError> {
        if self.carry.is_none() {
            return Ok(false);
        }
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        for e in vx.edges() {
            if !self.around(e.id())?.iter().all(|&f| self.carries_face(f)) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The old geometry of edge `e` under the carry's map.
    fn carried(&self, e: EdgeId) -> Result<Option<NewCurve>, LocalError> {
        let Some(carry) = &self.carry else {
            return Ok(None);
        };
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        let (image, shift) = curve.transformed(&carry.map)?;
        let ivl = shift
            .extent(*interval)
            .ok_or(LocalDefect::Curve(CurveError::NotFinite(Part::Map)))?;
        Ok(Some(NewCurve::Carried(image, ivl)))
    }

    /// The face's surface after the replacement.
    fn surface(&self, f: FaceId) -> Option<&Surface> {
        self.wide.get(&f).or_else(|| self.own(f))
    }

    /// The face's surface after the replacement, before any extension.
    fn own(&self, f: FaceId) -> Option<&Surface> {
        self.new
            .get(&f)
            .or_else(|| self.body.face(f).map(Face::surface))
    }

    pub(crate) fn surface_of(&self, f: FaceId) -> Result<&Surface, LocalError> {
        self.surface(f).ok_or_else(|| absent(f.into()))
    }

    pub(crate) fn foot(&mut self, s: &Surface, p: Point3) -> Result<(Point2, f64), LocalError> {
        let inv = s.invert(p, None, None, self.budget, self.stop)?;
        let f = inv.foot();
        Ok((f.at, f.distance))
    }

    /// Two full planar sections of a fixed cylinder run the same way
    /// round it if their oriented normals point the same way along its
    /// axis. A tilt can move the rim so far along that axis that the
    /// nearest point to the old start is across the cylinder. Comparing
    /// tangents there can reverse just one end of the wall.
    fn runs_round_cylinder(&self, faces: &[FaceId], old: &Curve, new: &Curve) -> Option<bool> {
        let &[a, b] = faces else { return None };
        let (cap, wall) = if self.new.contains_key(&a) {
            (a, b)
        } else {
            (b, a)
        };
        if self.new.contains_key(&wall)
            || !matches!(self.new.get(&cap)?, Surface::Plane(_))
            || !matches!(self.body.face(cap)?.surface(), Surface::Plane(_))
        {
            return None;
        }
        let Surface::Cylinder(cylinder) = self.body.face(wall)?.surface() else {
            return None;
        };
        let axis = cylinder.frame().z().as_vec();
        let winding = |c: &Curve| {
            let (frame, sense) = match c {
                Curve::Circle(c) => (c.frame(), c.sense()),
                Curve::Ellipse(e) => (e.frame(), e.sense()),
                _ => return None,
            };
            let slope = frame.z().as_vec().dot(axis) * sense.sign();
            (slope.abs() > SQUARE).then_some(slope > 0.0)
        };
        Some(winding(old)? == winding(new)?)
    }

    /// Whether a new edge's run `new` at its start agrees with the old edge's run `old` at its
    /// start, read against the edge's two faces: each run's sign against the cross of the faces'
    /// normals there (the old surfaces at the old point, the new at the new; the new surfaces are
    /// oriented as the old, [`Self::orient`]). `None` where the faces are not two distinct ones,
    /// a normal is not read, the normals are within [`SQUARE`] of parallel (the faces touch
    /// there), or either run is within [`SQUARE`] of square to the cross: the runs are then
    /// compared alone.
    fn run_against_faces(
        &mut self,
        faces: &[FaceId],
        (old_p, old_dir): (Point3, Vec3),
        (new_p, new_dir): (Point3, Vec3),
    ) -> Result<Option<bool>, LocalError> {
        let &[a, b] = faces else {
            return Ok(None);
        };
        if a == b {
            return Ok(None);
        }
        let olds = [a, b].map(|f| self.body.face(f).map(|x| x.surface().clone()));
        let [Some(oa), Some(ob)] = olds else {
            return Ok(None);
        };
        let (na, nb) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
        let mut normals = |s: &Surface, p: Point3| -> Result<Option<Vec3>, LocalError> {
            let (uv, _) = self.foot(s, p)?;
            Ok(s.normal(uv, SIDES).map(scx_num::math::UnitVec3::as_vec))
        };
        let (Some(oa), Some(ob), Some(na), Some(nb)) = (
            normals(&oa, old_p)?,
            normals(&ob, old_p)?,
            normals(&na, new_p)?,
            normals(&nb, new_p)?,
        ) else {
            return Ok(None);
        };
        // The cross's own length is the sine between the (unit) normals: within `SQUARE` of
        // parallel the faces touch there and the cross gives no direction.
        let along = |run: Vec3, x: Vec3, y: Vec3| {
            let c = x.cross(y);
            if c.length() <= SQUARE * x.length() * y.length() {
                return 0.0;
            }
            run.dot(c) / (run.length() * c.length())
        };
        let (o, n) = (along(old_dir, oa, ob), along(new_dir, na, nb));
        if !(o.abs() > SQUARE && n.abs() > SQUARE) {
            return Ok(None);
        }
        Ok(Some((o > 0.0) == (n > 0.0)))
    }

    /// The edge's two faces, the same face twice for a seam.
    pub(crate) fn fins(&self, e: EdgeId) -> Result<[FaceId; 2], LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let mut fins = edge.fins().map(|f| f.face);
        match (fins.next(), fins.next(), fins.next()) {
            (Some(a), Some(b), None) => Ok([a, b]),
            _ => Err(ReplaceUnsupported::NonManifold { edge: e }.into()),
        }
    }

    /// The faces of the edge's fins: one for a collapsed edge (a pole), two, or four and more
    /// where walls touch along the edge.
    fn around(&self, e: EdgeId) -> Result<Vec<FaceId>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if fins.is_empty() {
            return Err(ReplaceUnsupported::NonManifold { edge: e }.into());
        }
        Ok(fins)
    }

    fn plan(&mut self) -> Result<Plan, LocalError> {
        let body = self.body;
        // The replaced faces' edges, the neighbours and the supported kinds.
        let mut changed: BTreeSet<EdgeId> = BTreeSet::new();
        let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
        // A kept net on a plane with a pole at a moved vertex moves as that plane.
        self.continue_planes()?;
        let replaced: Vec<FaceId> = self.new.keys().copied().collect();
        for &g in &replaced {
            let face = body.face(g).ok_or_else(|| absent(g.into()))?;
            if self.new.get(&g).is_some_and(is_procedural) {
                return Err(ReplaceUnsupported::Procedural { face: g }.into());
            }
            for u in face.uses() {
                changed.insert(u.record().edge);
            }
        }
        for &e in &changed {
            // A carried edge is not met again: its faces need not be two (a sheet's open
            // edge, carried with its one face).
            if is_collapsed(body, e)? || self.carries_edge(e)? {
                continue;
            }
            let [a, b] = self.fins(e)?;
            for f in [a, b] {
                if self.surface(f).is_none_or(is_procedural) {
                    return Err(ReplaceUnsupported::Procedural { face: f }.into());
                }
            }
            if a == b && !self.carries_face(a) {
                seams.insert(e);
                if !is_analytic(self.surface_of(a)?) {
                    // Refused here, before any section is made, where the net has none.
                    self.net_seam(a, e)?;
                    continue;
                }
                if self.surface_of(a)?.domain().u.period().is_none() {
                    return Err(ReplaceRefusal::SeamOpens { face: a }.into());
                }
            }
        }
        // A carried face keeps its side: the map is a proper rigid motion.
        for &g in &replaced {
            if !self.carries_face(g) {
                self.orient(g)?;
            }
        }
        // The vertices that move and every edge they end.
        let mut moved: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            moved.extend(edge.ends());
        }
        let mut touched: BTreeSet<EdgeId> = changed.clone();
        for &v in &moved {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            touched.extend(vx.edges().map(scx_brep::Edge::id));
        }
        // The kept NURBS surfaces round the change, continued past their domains. A new
        // surface is taken over the domain it is given: its caller states where it holds (an
        // offset's net is certified only there, research 80 `OF3n`), and a continuation
        // guessed past it only lengthens the traces over geometry no face keeps.
        let mut near: BTreeSet<FaceId> = BTreeSet::new();
        for &e in &touched {
            near.extend(self.around(e)?);
        }
        for f in near {
            if !self.new.contains_key(&f) {
                self.widen(f)?;
            }
        }
        // How each moved vertex is placed: by the map, at a pole or seam crossing of its one
        // face, or by a curve meeting a surface.
        // Edges between faces of one plane moved apart along it: a wall each ([`step`]),
        // whose ends the step places.
        let steps = self.steps(&changed)?;
        let fixed: BTreeSet<VertexId> = steps.iter().flat_map(step::Step::vertices).collect();
        let mut placing: BTreeMap<VertexId, Placing> = BTreeMap::new();
        for &v in &moved {
            if fixed.contains(&v) {
                continue;
            }
            let how = if self.carries_vertex(v)? {
                Placing::Carried
            } else if let Some(g) = self.lone_face(v)? {
                Placing::Lone(g)
            } else if let Some(g) = self.pole_on_faces(v, &touched)? {
                Placing::Lone(g)
            } else {
                Placing::Hit
            };
            placing.insert(v, how);
        }
        let mut collapsed: BTreeSet<EdgeId> = BTreeSet::new();
        let mut dropped: BTreeSet<EdgeId> = BTreeSet::new();
        for &e in &touched {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if matches!(edge.geometry().shape, EdgeShape::Collapsed) {
                let at = edge.geometry().ends[0];
                // A pole a step's end places (a mitre of meridian steps) stays a pole there.
                if !fixed.contains(&at) && matches!(placing.get(&at), Some(Placing::Hit) | None) {
                    // A pole whose faces all take planes is no pole of theirs: its edge goes
                    // and the vertex is met as any other (PF2813).
                    if self.pole_flattens(e)?
                        || self
                            .no_pole(e, body.vertex(at).ok_or_else(|| absent(at.into()))?.point())?
                    {
                        dropped.insert(e);
                        collapsed.insert(e);
                        continue;
                    }
                    let Some(g) = self.pole_leaves(at, e)? else {
                        return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
                    };
                    placing.insert(at, Placing::Leaves(g));
                    dropped.insert(e);
                }
                collapsed.insert(e);
            }
        }
        // The new curves: carried by the map, a seam's iso line, or a section.
        let mut curves: BTreeMap<EdgeId, NewCurve> = BTreeMap::new();
        for &e in &touched {
            if collapsed.contains(&e) || !self.carries_edge(e)? {
                continue;
            }
            if let Some(c) = self.carried(e)? {
                curves.insert(e, c);
            }
        }
        for &e in &changed {
            if let Some(c) = self.given.get(&e)
                && !curves.contains_key(&e)
                && !seams.contains(&e)
                && !collapsed.contains(&e)
            {
                curves.insert(e, NewCurve::Given(c.clone()));
            }
        }
        for s in &steps {
            curves.insert(s.edge, NewCurve::Given(s.curve()?));
        }
        let needs_box = changed
            .iter()
            .any(|e| !curves.contains_key(e) && !seams.contains(e) && !collapsed.contains(e))
            || placing.values().any(|p| matches!(p, Placing::Hit));
        let corners = if needs_box {
            Some(self.work_box(&moved)?)
        } else {
            None
        };
        let boxed = |c: &Option<[Point3; 8]>| c.ok_or(LocalError::from(LocalDefect::NoBox));
        // The traced sections, by pair of faces.
        let mut traced: BTreeMap<[FaceId; 2], NewCurve> = BTreeMap::new();
        for &e in &changed {
            if curves.contains_key(&e) || collapsed.contains(&e) {
                continue;
            }
            let [a, b] = self.fins(e)?;
            let pair = [a.min(b), a.max(b)];
            let c = if seams.contains(&e) {
                NewCurve::Seam(if is_analytic(self.surface_of(a)?) {
                    self.seam(a, e)?
                } else {
                    self.net_seam(a, e)?
                })
            } else if let Some(c) = traced.get(&pair) {
                // The same two surfaces over the same box: one section, so the pair's edges
                // lie on one curve and may be joined.
                c.clone()
            } else {
                match self.edge_section(e, a, b, &boxed(&corners)?)? {
                    NewCurve::Coincident => self.ruling(e, a, b)?,
                    c => c,
                }
            };
            let section = match &c {
                NewCurve::Pieces(_, false) => c.picks(),
                NewCurve::Kept(k) if !k.only_points() => c.picks(),
                _ => None,
            };
            if section.is_some_and(kept::Picks::any_nurbs) {
                traced.entry(pair).or_insert_with(|| c.clone());
            }
            curves.insert(e, c);
        }
        // The vertices.
        let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
        let mut kept: BTreeSet<VertexId> = BTreeSet::new();
        let mut splits: Vec<split::Split> = Vec::new();
        let mut at_apex: Vec<FaceId> = Vec::new();
        for (&v, how) in &placing {
            let p = match how {
                Placing::Carried => {
                    let old = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                    self.carry.as_ref().map_or(old, |c| c.map.apply(old))
                }
                Placing::Lone(g) => self.lone_point(v, *g)?,
                Placing::Leaves(g) => self.leaving_point(v, *g, &curves)?,
                Placing::Hit if let Some(p) = self.kept_pinch(v)? => {
                    kept.insert(v);
                    p
                }
                Placing::Hit => match self.net_corner(v, &curves)?.map_or_else(
                    || self.vertex(v, &changed, &curves, &boxed(&corners)?),
                    |p| Ok((p, Vec::new())),
                ) {
                    Ok((p, apex)) => {
                        at_apex.extend(apex);
                        self.cut.insert(v);
                        // A given edge whose curve misses the faces' meet is linked to it
                        // there (row `PF2667`, [`split`]).
                        if let Some(c) = &corners
                            && let Some(s) = self.given_split(v, p, &curves, c)?
                        {
                            splits.push(s);
                        }
                        p
                    }
                    // Faces whose new surfaces leave a gap at the vertex: four planes split it
                    // (row `LO15`), else it is capped where the pin caps it (row `PT16c`).
                    Err(LocalError::Refused(LocalRefusal::Replace(
                        ReplaceRefusal::GapDoesNotClose { faces },
                    ))) => match self.split(v, &curves, &boxed(&corners)?)? {
                        Some(s) => {
                            let p = s.a;
                            splits.push(s);
                            p
                        }
                        None => match self.cap(v, &curves)? {
                            Some(p) => p,
                            None => return Err(gap(faces).into()),
                        },
                    },
                    Err(e) => return Err(e),
                },
            };
            vertices.insert(v, p);
        }
        // Edges between planes whose new ends meet or cross (the pin's #1126, [`flip`]).
        vertices.extend(steps.iter().flat_map(step::Step::places));
        // A vertex a split or a step places is decided there: no edge it ends is squeezed
        // or flipped.
        let mut decided = fixed.clone();
        decided.extend(splits.iter().map(|s| s.v));
        let reshape = self.reshape(&changed, &mut vertices, &decided)?;
        let gone: BTreeSet<EdgeId> = reshape.gone().collect();
        // A kept edge between two kept faces, its curve a traced section that stops short of
        // a moved end (the old cut ended it on the moved face's old surface), is met again
        // over the work box, as a changed edge is: the pin extends both faces and mates the
        // edge on the section of their extended surfaces (`mate_edges`, its extended edge;
        // #31092, a half torus's flat face moved out past a notch across its rim: the torus
        // and the notch's wall meet below the old face). A curve that reaches both ends
        // keeps its run, as before.
        let mut corners = corners;
        for &e in &touched {
            if changed.contains(&e)
                || curves.contains_key(&e)
                || collapsed.contains(&e)
                || gone.contains(&e)
                || !self.falls_short(e, &vertices)?
            {
                continue;
            }
            let [a, b] = self.fins(e)?;
            if a == b {
                continue;
            }
            if corners.is_none() {
                corners = Some(self.work_box(&moved)?);
            }
            // perf: one section of the two kept surfaces per such edge; the test above is one
            // foot per moved end of a kept NURBS edge, the one `Self::edge` reads again
            // (kept in `Feet`).
            // Two faces on one surface (an imprint across a plane) have no section to meet
            // on: the edge keeps its run, as before.
            match self.edge_section(e, a, b, &boxed(&corners)?)? {
                NewCurve::Coincident => {}
                c => {
                    curves.insert(e, c);
                }
            }
        }
        // The edges.
        let mut edges: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        let mut faces: BTreeSet<FaceId> = self.new.keys().copied().collect();
        for &e in &touched {
            faces.extend(self.around(e)?);
            if collapsed.contains(&e) || gone.contains(&e) {
                continue;
            }
            let old = body
                .edge(e)
                .ok_or_else(|| absent(e.into()))?
                .geometry()
                .ends;
            let now = reshape.ends(e, old);
            // An edge that now ends at a split's new vertex is met there.
            let moved_end: Vec<&split::Split> =
                splits.iter().filter(|s| s.far.contains(&e)).collect();
            // A step's second face's edge at an end ends at the new vertex there.
            let lowered: Vec<(VertexId, Point3)> =
                steps.iter().flat_map(|s| s.lowered(e)).collect();
            let new = if moved_end.is_empty() && lowered.is_empty() && now == old {
                self.edge(e, curves.get(&e), &vertices)?
            } else {
                // An edge rewired to another vertex is met at that vertex's place.
                let mut at = vertices.clone();
                for s in moved_end {
                    at.insert(s.v, s.b);
                }
                at.extend(lowered);
                for (o, n) in old.iter().zip(now) {
                    if *o != n
                        && let Some(&p) = vertices.get(&n)
                    {
                        at.insert(*o, p);
                    }
                }
                self.edge(e, curves.get(&e), &at)?
            };
            edges.insert(e, new);
        }
        dropped.extend(gone);
        if let Some(&face) = at_apex.first() {
            return Err(ReplaceRefusal::ConePastApex { face }.into());
        }
        // An arc whose new ends passed each other (PF1747, the pin's `Winds`): decided here,
        // from the ends' places, before anything is built.
        if let Some(refusal) = self.passed_ends(&edges)? {
            return Err(refusal.into());
        }
        Ok(Plan {
            vertices,
            kept,
            edges,
            faces,
            dropped,
            splits,
            reshape,
            steps,
        })
    }

    /// Continues the kept NURBS surface of `f` past its face's box by its local extension
    /// margin (row `PT80c`, [`reach`]), into [`Work::wide`]; a new surface is never widened
    /// (research 80 `OF3n`). An extension refused, a face with no neighbour, or one that
    /// nothing moved beside (no margin, [`reach::LocalReach::margin`]) leaves the surface as
    /// it is: the sections are then cut over its own domain.
    ///
    /// **Ruled, as the pin (row PF2416).** The pin's local operation runs through its offset
    /// executive, which continues every face's surface by one construction
    /// (`get_create_extended_surface` -> `reach::extended_by_margin`:
    /// `extended_sides_keeping_parameters(ALL, Continuity::Ruled, margin)`, asked again by
    /// `margin^2 / shortest`), so a kept net runs on along its rows' end tangents
    /// ([`scx_surface::extend_ruled_by_margin`]), not by its end span's own polynomial. A net
    /// [`scx_surface::recognize`] proves a plane, cylinder, cone, sphere or torus over its
    /// box continues as itself (row PF1512, [`scx_surface::continuation_for`], the pin's
    /// `analytic_extended_sides`), decided before anything is extended. What the Ruled growth
    /// owes (the closure test, `Owed::SurfaceClosure`) is noted on the operation
    /// ([`Work::owed`]). How it is continued that cannot be decided (the recognition's budget
    /// or stop) is the error.
    fn widen(&mut self, f: FaceId) -> Result<(), LocalError> {
        if self.no_wide {
            return Ok(());
        }
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let s = face.surface();
        if !matches!(s, Surface::Nurbs(_)) {
            return Ok(());
        }
        let Some(fb) = face.uv_box() else {
            return Ok(());
        };
        let Some(found) = self.local_reach(f)? else {
            return Ok(());
        };
        let Some(margin) = found.margin(self.tol) else {
            return Ok(());
        };
        let how = scx_surface::continuation_for(
            s,
            fb,
            ContinueAs::Ruled,
            self.res.zone_accuracy(),
            self.budget,
            self.stop,
        )?;
        let (x, to) = match how {
            ContinueAs::Ruled => {
                let (x, to, owed) =
                    scx_surface::extend_ruled_by_margin(s, fb, margin, self.budget, self.stop);
                if to != fb {
                    self.owed.extend(owed);
                }
                (x, to)
            }
            _ => scx_surface::extend_by_margin(s, fb, margin),
        };
        if to != fb {
            self.wide.insert(f, x);
        }
        Ok(())
    }

    /// The one face round `v` when every edge there is a seam or a pole of it and it is
    /// replaced: a sphere's or cone's pole, or the crossing of a torus's two seams.
    fn lone_face(&self, v: VertexId) -> Result<Option<FaceId>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut one: Option<FaceId> = None;
        for e in vx.edges() {
            for f in self.around(e.id())? {
                match one {
                    None => one = Some(f),
                    Some(g) if g == f => {}
                    Some(_) => return Ok(None),
                }
            }
        }
        Ok(one.filter(|g| self.new.contains_key(g)))
    }

    /// The face whose pole `v` is, when `v` ends a collapsed edge of a replaced sphere, cone or
    /// NURBS face `g` (a pole on the face's boundary, as where a half ball's flat runs through
    /// both poles), and the new surface's pole lies on every other face's surface round `v`
    /// (within the resolution's approximation): the vertex is then placed there, as a lone
    /// pole is (research 80 `OF11`). Where several faces have their pole at `v` (the halves of a
    /// dome), `g` is the first and the others' new poles are at its own. `None` otherwise, and
    /// the vertex is placed by a hit.
    fn pole_on_faces(
        &mut self,
        v: VertexId,
        touched: &BTreeSet<EdgeId>,
    ) -> Result<Option<FaceId>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let at = vx.point();
        let edges: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        let mut poles: BTreeSet<FaceId> = BTreeSet::new();
        let mut round: BTreeSet<FaceId> = BTreeSet::new();
        for e in edges {
            let faces = self.around(e)?;
            if touched.contains(&e) && is_collapsed(self.body, e)? {
                poles.extend(&faces);
            }
            round.extend(faces);
        }
        for &f in &poles {
            let old = self.body.face(f).map(Face::surface);
            let has_pole = match (old, self.new.get(&f)) {
                (Some(Surface::Sphere(_)), Some(Surface::Sphere(_)))
                | (Some(Surface::Cone(_)), Some(Surface::Cone(_))) => true,
                (Some(old), Some(new)) => net_pole(old, new, at, self.tol).is_some(),
                _ => false,
            };
            if !has_pole {
                return Ok(None);
            }
        }
        let Some(&g) = poles.first() else {
            return Ok(None);
        };
        let p = self.lone_point(v, g)?;
        let within = self.res.approx().mm();
        for f in round {
            if f == g {
                continue;
            }
            let off = if poles.contains(&f) {
                self.lone_point(v, f)?.distance(p)
            } else {
                let s = self.surface_of(f)?.clone();
                self.foot(&s, p)?.1
            };
            if off > within {
                return Ok(None);
            }
        }
        Ok(Some(g))
    }

    /// Whether every face of collapsed edge `pole` takes a plane among the new surfaces: a
    /// net's pole on a kept face that continues as its plane ([`continued`], the pin's
    /// `continued_planes`, whose nets record no pole edge), or a replaced face given a plane.
    /// A plane has no pole, so the edge goes with the net (PF2813: a net's pole is a
    /// collapsed edge in scx, as a loop is closed in uv).
    pub(super) fn pole_flattens(&mut self, pole: EdgeId) -> Result<bool, LocalError> {
        let faces = self.around(pole)?;
        Ok(!faces.is_empty()
            && faces
                .iter()
                .all(|f| matches!(self.new.get(f), Some(Surface::Plane(_)))))
    }

    /// Whether collapsed edge `e` at `p` is a pole of none of its faces' surfaces (row PF3905):
    /// a trim edge shorter than the resolution that the body records as collapsed, not an iso
    /// line its surface collapses (26766's cabin block: the R40 round's two trims reach its
    /// net's corner 1.7e-6 apart along a side that does not collapse, joined by such an edge).
    /// It is no pole, so it goes, and its vertex is met as any other. A face whose surface may
    /// have a pole there (a NURBS net with a collapsed side, a pole within the tolerance, a
    /// procedural surface whose poles are not listed) keeps the pole's handling.
    fn no_pole(&self, e: EdgeId, p: Point3) -> Result<bool, LocalError> {
        let faces = self.around(e)?;
        if faces.is_empty() {
            return Ok(false);
        }
        for f in faces {
            let s = self.body.face(f).ok_or_else(|| absent(f.into()))?.surface();
            let pole_lines = s.pole_lines();
            let maybe_pole = match s {
                Surface::Nurbs(n) => Boundary::ALL
                    .into_iter()
                    .any(|side| n.boundary_collapsed(side, self.tol).unwrap_or(true)),
                Surface::Procedural(_) if pole_lines.iter().all(Option::is_none) => true,
                _ => pole_lines
                    .iter()
                    .flatten()
                    .any(|pl| pl.point.distance(p) <= self.tol),
            };
            if maybe_pole {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The cone face whose pole `v` is (the end of collapsed edge `pole`), when the new
    /// surfaces leave that pole off the body (research 80 `OF16`): `v`'s other two edges both
    /// run between the cone and one plane face, and the new apex lies past that plane, on its
    /// air side, by more than the intersection tolerance. The pole is then no point of the
    /// body: its edge goes, and `v` stays on the section of the two faces, where the old
    /// edges become one curve. A half cone cut through its axis, shelled or with its cut moved
    /// in, is such a body. `None` otherwise (an apex on the plane is the lone pole's case, one
    /// on the material side would make the pole a point inside the face).
    fn pole_leaves(&mut self, v: VertexId, pole: EdgeId) -> Result<Option<FaceId>, LocalError> {
        let body = self.body;
        let [g] = self.around(pole)?[..] else {
            return Ok(None);
        };
        let kinds = (body.face(g).map(Face::surface), self.surface(g));
        if !matches!(kinds, (Some(Surface::Cone(_)), Some(Surface::Cone(_)))) {
            return Ok(None);
        }
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut plane: Option<FaceId> = None;
        let mut count = 0_usize;
        for e in vx.edges() {
            if e.id() == pole {
                continue;
            }
            if matches!(e.geometry().shape, EdgeShape::Collapsed) {
                return Ok(None);
            }
            let h = match self.fins(e.id())? {
                [a, b] if a == g && b != g => b,
                [a, b] if b == g && a != g => a,
                _ => return Ok(None),
            };
            if plane.is_some_and(|p| p != h) {
                return Ok(None);
            }
            plane = Some(h);
            count += 1;
        }
        let (Some(h), 2) = (plane, count) else {
            return Ok(None);
        };
        let Surface::Plane(pl) = self.surface_of(h)?.clone() else {
            return Ok(None);
        };
        let face = body.face(h).ok_or_else(|| absent(h.into()))?;
        let (front, back) = (
            face.shell(scx_brep::FaceSide::Front).region().is_solid(),
            face.shell(scx_brep::FaceSide::Back).region().is_solid(),
        );
        if front == back {
            return Ok(None);
        }
        let n = pl.normal(Point2::new(0.0, 0.0)).as_vec();
        let out = if front { -n } else { n };
        let apex = self.lone_point(v, g)?;
        let off = (apex - pl.frame().origin()).dot(out);
        Ok((off > self.tol).then_some(g))
    }

    /// Where vertex `v`, the pole of cone face `g` that leaves the body, goes: the foot of the
    /// new apex on the section its other edges lie on (one curve through the place, so any
    /// point of it between their far ends would do; the foot is the one fixed by the faces).
    fn leaving_point(
        &mut self,
        v: VertexId,
        g: FaceId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Point3, LocalError> {
        let apex = self.lone_point(v, g)?;
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let edges: Vec<EdgeId> = vx
            .edges()
            .filter(|e| !matches!(e.geometry().shape, EdgeShape::Collapsed))
            .map(scx_brep::Edge::id)
            .collect();
        let Some(&e) = edges.first() else {
            return Err(LocalDefect::Boundary.into());
        };
        let Some(ps) = curves.get(&e).and_then(NewCurve::picks) else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let Some(c) = ps
            .pick(e, |ps| {
                nearest_piece(ps, apex, &mut self.feet, self.budget, self.stop)
            })?
            .map(|pc| pc.curve.clone())
        else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let at = self
            .feet
            .invert(&c, apex, None, self.budget, self.stop)?
            .foot()
            .at;
        Ok(c.point(at))
    }

    /// Where the lone vertex `v` of face `g` goes on its new surface: the sphere's pole on
    /// the old one's side (south at `v = 0`, north at `v = 1`), the cone's apex, or the ring
    /// torus's point where [`Self::seam_start`] puts its seams.
    fn lone_point(&mut self, v: VertexId, g: FaceId) -> Result<Point3, LocalError> {
        let old_p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
        let old = self
            .body
            .face(g)
            .ok_or_else(|| absent(g.into()))?
            .surface()
            .clone();
        let new = self.surface_of(g)?.clone();
        let p = match (&old, &new) {
            (Surface::Sphere(_), Surface::Sphere(s)) => {
                let (uv, _) = self.foot(&old, old_p)?;
                let [south, north] = s.poles();
                if uv.y < 0.5 { south.point } else { north.point }
            }
            (Surface::Cone(_), Surface::Cone(c)) => c.pole().point,
            (Surface::Nurbs(_), Surface::Nurbs(_)) => {
                net_pole(&old, &new, old_p, self.tol).ok_or(ReplaceUnsupported::Seam { face: g })?
            }
            (Surface::Torus(_), Surface::Torus(t)) if t.pole().is_none() => {
                new.point(self.seam_start(g, old_p)?)
            }
            // Where a seam's ruling turns onto a parallel (row `PF2721`, [`Self::seam`]): on
            // the new ruling, at the old point's height along the axis, which the new
            // parallel keeps. A vertex of another seam has no rule.
            (Surface::Cylinder(_), Surface::Cylinder(c)) if self.lone_turns(v, g)? => {
                let z = c.frame().z().as_vec();
                let on = new.point(Point2::new(self.seam_start(g, old_p)?.x, 0.0));
                on + z * (old_p - on).dot(z)
            }
            _ => return Err(ReplaceUnsupported::Seam { face: g }.into()),
        };
        let (_, d) = self.foot(&new, p)?;
        if d > self.tol {
            return Err(gap(vec![g]).into());
        }
        Ok(p)
    }

    /// Turns the new surface of `g` to face the way the old one does ([`faces_alike`]).
    fn orient(&mut self, g: FaceId) -> Result<(), LocalError> {
        let face = self.body.face(g).ok_or_else(|| absent(g.into()))?;
        let Some(new) = self.new.get(&g).cloned() else {
            return Ok(());
        };
        match faces_alike(
            face.surface(),
            &new,
            side_points(face),
            self.budget,
            self.stop,
        )? {
            Some(true) => Ok(()),
            Some(false) => {
                let (r, _) = new.reversed(ParamAxis::U);
                self.new.insert(g, r);
                Ok(())
            }
            None => Err(ReplaceUnsupported::Orientation { face: g }.into()),
        }
    }

    /// Farthest of the moving vertices from any new surface. Plane and
    /// cylinder inversions are closed forms, with no search budget.
    fn group_far(&self, moved: &BTreeSet<VertexId>) -> Option<f64> {
        if self.new.len() < 2 || moved.len() < 2 {
            return None;
        }
        let points = moved
            .iter()
            .map(|&v| self.body.vertex(v).map(scx_brep::Vertex::point));
        match self.new.values().next()? {
            Surface::Plane(_) => {
                let b = points
                    .collect::<Option<scx_num::extent3d::Hull3d>>()?
                    .finish()?;
                axial_far(self.new.values(), b)
            }
            // Amortize an interval evaluation of four arcs over many feet.
            Surface::Cylinder(_)
                if moved.len() >= 64
                    && self.new.values().all(|s| matches!(s, Surface::Cylinder(_))) =>
            {
                cylinder_far(self.new.values(), &points.collect::<Option<Vec<_>>>()?)
            }
            _ => None,
        }
    }

    /// The work box's extension beyond the body diagonal uses all
    /// pairs unless the same maximum follows from the group's bounds.
    fn farthest(&mut self, moved: &BTreeSet<VertexId>) -> Result<f64, LocalError> {
        if let Some(far) = self.group_far(moved) {
            return Ok(far);
        }
        let mut far = 0.0_f64;
        let news: Vec<(FaceId, Surface)> = self.new.iter().map(|(f, s)| (*f, s.clone())).collect();
        for &v in moved {
            let p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            for (_, s) in &news {
                let (_, d) = self.foot(s, p)?;
                far = far.max(d);
            }
        }
        Ok(far)
    }

    /// Eight corners of the work box: the body's box grown by its diagonal and twice the
    /// farthest a moving vertex stands from a new surface of its faces. Where the body has
    /// no box (a face whose loop crosses itself, its pcurves not written, is not enclosed),
    /// its edges' boxes stand for it: the growth by the diagonal covers the faces between.
    pub(crate) fn work_box(
        &mut self,
        moved: &BTreeSet<VertexId>,
    ) -> Result<[Point3; 8], LocalError> {
        let b = if let Some(b) = self.body.bounding_box() {
            b
        } else {
            let mut cover: Option<Extent3d> = None;
            for e in self.body.edges() {
                let b = e.bounding_box().ok_or(LocalDefect::NoBox)?;
                cover = Some(cover.map_or(b, |c| c.union(b)));
            }
            cover.ok_or(LocalDefect::NoBox)?
        };
        let (lo, hi) = (b.min(), b.max());
        let far = self.farthest(moved)?;
        let m = lo.distance(hi) + 2.0 * far + 1.0;
        let (lo, hi) = (
            Point3::new(lo.x - m, lo.y - m, lo.z - m),
            Point3::new(hi.x + m, hi.y + m, hi.z + m),
        );
        let mut out = [lo; 8];
        for (i, c) in out.iter_mut().enumerate() {
            *c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
        }
        Ok(out)
    }

    /// The part of `s`'s uv over the work box: a closed direction's whole turn, a bounded
    /// direction's range, and otherwise the corners' feet grown by the box's size, clipped
    /// to the domain (a cone's to its nappe).
    pub(crate) fn extent(
        &mut self,
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<Extent2d, LocalError> {
        self.extent_over(s, corners, corners[0].distance(corners[7]))
    }

    /// [`Self::extent`] over the box `corners`, an open direction's feet grown by `m`.
    fn extent_over(
        &mut self,
        s: &Surface,
        corners: &[Point3; 8],
        m: f64,
    ) -> Result<Extent2d, LocalError> {
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        let d = s.domain();
        let ends =
            |p: ParamDomain| matches!(p, ParamDomain::Bounded(_) | ParamDomain::Periodic { .. });
        // Both directions ended: the range ignores the feet, so none is taken (a NURBS
        // surface's inversion is a search).
        let feet = if ends(d.u) && ends(d.v) {
            &[][..]
        } else {
            &corners[..]
        };
        for &c in feet {
            let (uv, _) = self.foot(s, c)?;
            lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
            hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
        }
        let u = range(d.u, lo.x, hi.x, m);
        let v = range(d.v, lo.y, hi.y, m);
        match (u, v) {
            (Some(u), Some(v)) => Ok(Extent2d::from_intervals(u, v)),
            _ => Err(LocalDefect::NoBox.into()),
        }
    }

    /// The new curve of `e` between two faces of one surface that still are after the
    /// replacement (a wall in pieces, as between two others that touch it): a straight edge's
    /// line through the feet of its ends, where the old middle's foot is on it too. Any other
    /// is [`NewCurve::Coincident`], which closes no gap.
    fn ruling(&mut self, e: EdgeId, a: FaceId, b: FaceId) -> Result<NewCurve, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } = &edge.geometry().shape
        else {
            return Ok(NewCurve::Coincident);
        };
        let s = self.surface_of(a)?.clone();
        if s != *self.surface_of(b)? || matches!(s, Surface::Plane(_)) || !is_analytic(&s) {
            return Ok(NewCurve::Coincident);
        }
        let mut feet = [Point3::ORIGIN; 3];
        for (foot, t) in feet
            .iter_mut()
            .zip([interval.min(), interval.mid(), interval.max()])
        {
            *foot = s.point(self.foot(&s, curve.point(t))?.0);
        }
        let [from, mid, to] = feet;
        let Ok(line) = Line::through(from, to) else {
            return Ok(NewCurve::Coincident);
        };
        let line = Curve::from(line);
        let off = self
            .feet
            .invert(&line, mid, None, self.budget, self.stop)?
            .foot()
            .distance;
        Ok(if off <= self.tol {
            NewCurve::Given(line)
        } else {
            NewCurve::Coincident
        })
    }

    /// Where the new surfaces of `a` and `b` meet over the work box.
    pub(crate) fn section(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
        self.section_of(e, &sa, &sb, corners)
    }

    /// [`Self::section`] for the replacement's own edges, whose pieces it picks itself: a
    /// branch not certified to the bar is kept ([`NewCurve::Kept`]), and refused only where
    /// an edge or a vertex picks it (row PF2487). The other branches of the pair cross
    /// the work box away from the edge (a lens of the extended offsets beyond a tangent end).
    fn edge_section(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
        // Two moved faces only: a kept face's surface is not offset, and a moved face running
        // on tangent past its edge meets it beyond the margin (a capsule's cavity wall meets
        // its open dome 3 mm past the edge, its margin 1 mm: a tangent edge adds no reach).
        let (ea, eb) = if self.new.contains_key(&a) && self.new.contains_key(&b) {
            (
                self.face_extent(a, &sa, corners)?,
                self.face_extent(b, &sb, corners)?,
            )
        } else {
            (self.extent(&sa, corners)?, self.extent(&sb, corners)?)
        };
        self.section_over(e, (&sa, &ea), (&sb, &eb), Loose::Keep)
    }

    /// The part of `s`, face `f`'s new surface, that [`Self::edge_section`] seeks a section
    /// of two moved faces over: where the caller gives `f` a margin ([`Work::reaches`]), the feet of the face's
    /// box grown by it, as the pin meets two faces over their surfaces each extended by its
    /// margin past the face (`mate_edges` on `get_create_extended_surface`: a record's
    /// analytic surface is made over its face's box, `surface_from_parameters`, and continued
    /// Ruled by `record_extension_reach`'s margin, row `PF4379`); else, and where the face has
    /// no box or the feet no range, the work box's ([`Self::extent`]).
    fn face_extent(
        &mut self,
        f: FaceId,
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<Extent2d, LocalError> {
        let grown = self.reaches.get(&f).and_then(|&m| {
            let b = self.body.face(f)?.bounding_box()?;
            let (lo, hi) = (b.min(), b.max());
            let (lo, hi) = (
                Point3::new(lo.x - m, lo.y - m, lo.z - m),
                Point3::new(hi.x + m, hi.y + m, hi.z + m),
            );
            Some(core::array::from_fn::<_, 8, _>(|i| {
                Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                )
            }))
        });
        match grown.map(|g| self.extent_over(s, &g, 0.0)) {
            Some(Ok(e)) => Ok(e),
            None | Some(Err(LocalError::Defect(LocalDefect::NoBox))) => self.extent(s, corners),
            Some(Err(e)) => Err(e),
        }
    }

    /// Where `sa` and `sb` meet over the work box: [`Self::section`] of two surfaces.
    pub(crate) fn section_of(
        &mut self,
        e: EdgeId,
        sa: &Surface,
        sb: &Surface,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        self.section_with(e, sa, sb, corners, Loose::Refuse)
    }

    /// [`Self::section_of`], a loose traced branch taken as `loose` says.
    fn section_with(
        &mut self,
        e: EdgeId,
        sa: &Surface,
        sb: &Surface,
        corners: &[Point3; 8],
        loose: Loose,
    ) -> Result<NewCurve, LocalError> {
        let (ea, eb) = (self.extent(sa, corners)?, self.extent(sb, corners)?);
        self.section_over(e, (sa, &ea), (sb, &eb), loose)
    }

    /// [`Self::section_with`] over the extents `ea` and `eb`.
    fn section_over(
        &mut self,
        e: EdgeId,
        (sa, ea): (&Surface, &Extent2d),
        (sb, eb): (&Surface, &Extent2d),
        loose: Loose,
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb, ea, eb) = (sa.clone(), sb.clone(), *ea, *eb);
        self.calls += 1;
        if !is_analytic(&sa) || !is_analytic(&sb) {
            if let Some(found) = self.defined_section((&sa, &ea), (&sb, &eb)) {
                return Ok(found);
            }
            return self.traced(e, (&sa, &ea), (&sb, &eb), loose);
        }
        // An analytic pair with no closed form here (a spiric section, say) is traced too
        // (research 80 OF3n), held to the same bar.
        match analytic::intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], self.res) {
            // Partly one surface (an extrusion partly in a plane) is coincident here too.
            Closed::Solved(Intersection::Coincident(_) | Intersection::Mixed { .. }) => {
                Ok(NewCurve::Coincident)
            }
            // A near pair's curve is no section to the zone: its edge would have to record how
            // far it stands off, and the new edges here record only what is traced.
            Closed::Solved(Intersection::Pieces { curves, points })
                if curves.iter().all(|c| c.near == Length::ZERO) =>
            {
                let only_points = curves.is_empty() && !points.is_empty();
                Ok(NewCurve::Pieces(curves, only_points))
            }
            Closed::Solved(Intersection::Empty) => Ok(NewCurve::Pieces(Vec::new(), false)),
            _ => self.traced(e, (&sa, &ea), (&sb, &eb), loose),
        }
    }

    /// Where a new net that follows a definition of [`Self::definitions`] meets a cylinder on
    /// the definition's screw axis, along the net's rows: the pin's `thread_cylinder_section`
    /// (row `PF4280`), which cuts an offset thread flank's net with a cylinder on its axis by
    /// the net's own rows (`offset_screw_cylinder_section`); here
    /// [`analytic::screw_cylinder_under`], whose sampled arm finds the profile's crossings of
    /// the radius under [`Proofs::Sample`] (`DecisionSite::ScrewCylinderSampled`): its curves
    /// are recorded as the decided branches of a trace are ([`Sampled::curves`], the bound the
    /// form checked them to, the trace's bar), and a pair it parts as a decided trace with no
    /// branch is ([`Sampled::unbuilt`]). The definition's parameters are its net's, so the
    /// rows' pcurves it gives are on the net, within the definition's bound of it. Chosen up
    /// front from the pair's kinds and the net's identity: `None` for any other pair, or where
    /// the form has no answer, and the net is traced as any other ([`Self::traced`]), as the
    /// pin's general intersection runs where its section gives `None`.
    fn defined_section(
        &mut self,
        (sa, ea): (&Surface, &Extent2d),
        (sb, eb): (&Surface, &Extent2d),
    ) -> Option<NewCurve> {
        let definition = |s: &Surface| match s {
            Surface::Nurbs(n) => self
                .definitions
                .iter()
                .find(|p| Arc::ptr_eq(p.shared_net(), n))
                .cloned(),
            _ => None,
        };
        let (wall, we, (c, ce), wall_first) = match (sa, sb) {
            (Surface::Nurbs(_), Surface::Cylinder(_)) => (definition(sa)?, ea, (sb, eb), true),
            (Surface::Cylinder(_), Surface::Nurbs(_)) => (definition(sb)?, eb, (sa, ea), false),
            _ => return None,
        };
        let proofs = self.sampled.as_ref().map_or(Proofs::Prove, |s| s.proofs);
        // The trace's bar ([`Self::trace_with`]).
        let within = self.res.approx();
        let mut mark = None;
        let found =
            analytic::screw_cylinder_under(proofs, (&wall, we), (c, ce), within, wall_first)
                .settle_with(|m| mark = Some(m));
        let curves = match found? {
            Intersection::Pieces { curves, points } if points.is_empty() => curves,
            Intersection::Empty => Vec::new(),
            _ => return None,
        };
        if let (Some(m), Some(sampled)) = (mark, self.sampled.as_mut()) {
            if curves.is_empty() {
                sampled.unbuilt.push(m);
            }
            let acc = Accuracy::new(within)?;
            for c in &curves {
                if let Curve::Nurbs(n) = &c.curve {
                    sampled.curves.push((
                        Arc::clone(n),
                        Taken {
                            acc,
                            basis: m.site().basis(),
                        },
                    ));
                }
            }
        }
        Some(NewCurve::Pieces(curves, false))
    }

    /// Where a pair with a NURBS side, or an analytic pair with no closed form, meets, by the
    /// general method (research 73 SM6, SM7):
    /// its branches as pieces, each certified within half the zone, as the boolean's are.
    fn traced(
        &mut self,
        e: EdgeId,
        a: (&Surface, &Extent2d),
        b: (&Surface, &Extent2d),
        loose: Loose,
    ) -> Result<NewCurve, LocalError> {
        match self.trace_with(a, b, loose) {
            Ok((Trace::Coincident, _)) => Ok(NewCurve::Coincident),
            Ok((Trace::Pieces { pieces, touches }, kept)) => {
                let only_points = pieces.is_empty() && !touches.is_empty();
                let (sure, held): (Vec<_>, Vec<_>) = pieces
                    .into_iter()
                    .map(|pc| {
                        let at = match &pc.curve {
                            Curve::Nurbs(n) => kept
                                .iter()
                                .find(|(c, _)| Arc::ptr_eq(c, n))
                                .map(|&(_, at)| at),
                            _ => None,
                        };
                        (pc, at)
                    })
                    .partition(|(_, at)| at.is_none());
                let sure: Vec<_> = sure.into_iter().map(|(pc, _)| pc).collect();
                let held: Vec<_> = held
                    .into_iter()
                    .filter_map(|(pc, at)| Some((pc, at?)))
                    .collect();
                Ok(if held.is_empty() {
                    NewCurve::Pieces(sure, only_points)
                } else {
                    NewCurve::Kept(kept::Kept::new(sure, held, only_points))
                })
            }
            Err(SsiError::Stopped) => Err(LocalError::Stopped),
            Err(cause) => Err(ReplaceUnsupported::Section { edge: e, cause }.into()),
        }
    }

    /// The general method's section of `sa` and `sb` over their extents, asked for
    /// [`TRACE_ASK`] of the approximation tolerance, every branch held to the whole of it (the
    /// boolean's bar): a looser branch is [`SsiError::Uncertified`], unless this work takes
    /// [`Sampled`] branches and no surface is continued: then it is refit and taken where the
    /// pin's sampled span test passes ([`general::refit`]), and recorded in [`Work::sampled`].
    pub(crate) fn trace(
        &mut self,
        a: (&Surface, &Extent2d),
        b: (&Surface, &Extent2d),
    ) -> Result<Trace, SsiError> {
        Ok(self.trace_with(a, b, Loose::Refuse)?.0)
    }

    /// [`Self::trace`], a loose branch the sampled span test does not take refused
    /// ([`Loose::Refuse`]) or kept ([`Loose::Keep`]): returned beside the trace with the point
    /// it names.
    fn trace_with(
        &mut self,
        (sa, ea): (&Surface, &Extent2d),
        (sb, eb): (&Surface, &Extent2d),
        keep: Loose,
    ) -> Result<(Trace, Vec<Held>), SsiError> {
        let within = self.res.approx();
        // The decision site MarchCert's fork (rows PF3302, PF3762): under `Proofs::Sample` the
        // march takes its spans by the pin's span test (`SurfaceIntersector::trace_curve`
        // proves no span), and every branch is recorded `Basis::Decided` owing
        // `Owed::MarchCert` on the edges built on it; under Prove and Defer the same answer as
        // `general::intersect`, bit for bit (no gaps, no rim crossings, not sampled). Only the
        // replacement's own sections, which record what they take (`Work::sampled`).
        let proofs = self.sampled.as_ref().map_or(Proofs::Prove, |s| s.proofs);
        // A blend's points are its placed net's exactly, on the same parameters
        // ([`Procedural::exact_net`]): the general method, which reads no procedural surface,
        // traces the net (a band's blend side grown to its cap, row PF2414).
        let (na, nb) = (net_of_blend(sa), net_of_blend(sb));
        let (sa, sb) = (na.as_ref().unwrap_or(sa), nb.as_ref().unwrap_or(sb));
        let mut mark = None;
        let (t, _) = general::intersect_crossing_under(
            sa,
            ea,
            sb,
            eb,
            [Accuracy::ZERO; 2],
            [Length::ZERO; 2],
            &[],
            self.res,
            within * TRACE_ASK,
            false,
            proofs,
            self.budget,
            self.stop,
        )
        .map_err(|r| r.error)?
        .settle_with(|m| mark = Some(m));
        let decided = mark.map(|m| m.site().basis());
        if let (Some(m), Some(sampled)) = (mark, self.sampled.as_mut())
            && t.branches.is_empty()
        {
            sampled.unbuilt.push(m);
        }
        if t.branches.is_empty() && !t.coincident.is_empty() {
            return Ok((Trace::Coincident, Vec::new()));
        }
        let mut pieces = Vec::with_capacity(t.branches.len());
        let mut kept = Vec::new();
        for b in t.branches {
            let contact = b.contact();
            let c = &b.certificate;
            if let Some(away) = c.away {
                let bound = c.curve.to_surfaces().mm();
                self.node_runs
                    .extend(away.balls.iter().flatten().map(|&(at, r)| NodeRun {
                        at,
                        radius: r.mm(),
                        bound,
                    }));
            }
            // Beside a crossing node the surfaces nearly touch, and the bound of the curve is
            // its distance to the node, far more than it is off either surface. What an edge
            // needs is proved by each side's residual.
            let noded = matches!(b.ends, Ends::Open { start, end } if [start, end].iter().any(
                |e| matches!(e, End::Node(n) if t.nodes.get(*n).is_some_and(|n| n.kind == NodeKind::Crossing)),
            ));
            let loose = (c.curve.to_surfaces() > within && !noded)
                || c.on_surface
                    .iter()
                    .any(|o| matches!(o, OnSurface::Within(w) if *w > within));
            let span = b.curve.domain();
            if loose {
                // The replacement's own section, with no surface continued: the pin takes
                // the branch by its sampled span test, as the Boolean does (`BO40`). A branch
                // where the surfaces touch (`Owed::TangentContact`, PT13f) stays refused here:
                // no replacement case meets one.
                if let Some(sampled) = self
                    .sampled
                    .as_mut()
                    .filter(|s| s.refit && self.wide.is_empty())
                    && let Some((fit, _, general::Taken { dev, .. })) = general::refit(
                        &b.curve,
                        &b.pcurves,
                        b.contact(),
                        [sa, sb],
                        within.mm(),
                        self.budget,
                        self.stop,
                    )?
                    .filter(|(_, _, t)| t.owed == Owed::TracedSpan)
                    // A deviation that is no accuracy (NaN, infinite) is a branch the
                    // samples did not pass: refused below, never recorded exact (PF1570).
                    && let Some(dev) = Accuracy::new(Length::from_mm(dev))
                {
                    let fit = Arc::new(fit);
                    sampled.curves.push((Arc::clone(&fit), Taken::refit(dev)));
                    let span = fit.domain();
                    let piece = IntersectionCurve::new(Curve::Nurbs(fit), span, contact);
                    pieces.push((piece, b.ends));
                    continue;
                }
                let at = b
                    .curve
                    .point(span.min(), Approach::Above)
                    .map_or(Point3::ORIGIN, |[x, y, z]| Point3::new(x, y, z));
                if keep == Loose::Refuse {
                    return Err(SsiError::Uncertified { at });
                }
                let curve = b.curve;
                kept.push((Arc::clone(&curve), at));
                let piece = IntersectionCurve::new(Curve::Nurbs(curve), span, contact);
                pieces.push((piece, b.ends));
                continue;
            }
            // A certified crossing's certificate, kept for a saddle end (`Sampled::proved`).
            if decided.is_none()
                && let (general::CurveBound::ToIntersection(_), Some(sampled)) =
                    (c.curve, self.sampled.as_mut())
            {
                let cert = c.curve.cert(Reads::NONE);
                if let Some(acc) = Accuracy::new(cert.bound) {
                    sampled.proved.push((
                        Arc::clone(&b.curve),
                        Taken {
                            acc,
                            basis: Basis::Certified(cert),
                        },
                    ));
                }
            }
            // A decided branch: the edge built on it records the bound its samples read, the
            // larger of its distance from the intersection and from each surface.
            if let (Some(basis), Some(sampled)) = (decided, self.sampled.as_mut()) {
                let read = c
                    .on_surface
                    .iter()
                    .fold(c.curve.to_surfaces(), |m, o| match o {
                        OnSurface::Within(w) if *w > m => *w,
                        _ => m,
                    });
                if let Some(acc) = Accuracy::new(read) {
                    sampled
                        .curves
                        .push((Arc::clone(&b.curve), Taken { acc, basis }));
                }
            }
            let mut piece = IntersectionCurve::new(Curve::Nurbs(b.curve), span, contact);
            // The traced pcurves on the surfaces traced, each with its residual: a caller
            // writing an edge on this curve on those surfaces may take them as they are.
            for ((g, pc), on) in piece.pcurves.iter_mut().zip(b.pcurves).zip(&c.on_surface) {
                if let (Curve2::Nurbs(n), OnSurface::Within(w)) = (pc, on) {
                    *g = Some(GivenPcurve {
                        curve: Arc::unwrap_or_clone(n),
                        gap: *w,
                    });
                }
            }
            pieces.push((piece, b.ends));
        }
        let (pieces, joined) = nodes::through(pieces, &t.nodes, &mut kept);
        self.noded.extend(joined);
        let touches = t.touches.iter().map(|x| x.point).collect();
        Ok((Trace::Pieces { pieces, touches }, kept))
    }

    /// The parameters of face `f`'s new surface that its seams through the old point `p` take:
    /// the periods' starts, or `p`'s own on the old surface where `p` is not at a start of it
    /// and the new surface has the old one's axis and zero angle. A blend's torus keeps the
    /// frame it was made in, and its seam stands where its rail's does: moved to the start, it
    /// would leave the seam of the face beyond the rim behind.
    fn seam_start(&mut self, f: FaceId, p: Point3) -> Result<Point2, LocalError> {
        let start = |d: ParamDomain| match d {
            ParamDomain::Periodic { base, .. } => base,
            _ => 0.0,
        };
        let new = self.surface_of(f)?.clone();
        let d = new.domain();
        let at = Point2::new(start(d.u), start(d.v));
        let old = self
            .body
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .surface()
            .clone();
        let same = std::mem::discriminant(&old) == std::mem::discriminant(&new)
            && match (seam_frame(&old, f), seam_frame(&new, f)) {
                (Ok(a), Ok(b)) => a.x() == b.x() && a.z() == b.z(),
                _ => false,
            };
        if !same {
            return Ok(at);
        }
        let (uv, _) = self.foot(&old, p)?;
        let off = |q: Point2| (old.point(q) - p).length() > self.tol;
        Ok(Point2::new(
            if off(Point2::new(at.x, uv.y)) {
                uv.x
            } else {
                at.x
            },
            if d.v.period().is_some() && off(Point2::new(uv.x, at.y)) {
                uv.y
            } else {
                at.y
            },
        ))
    }

    /// The new iso line of seam `e` of face `f`, where [`Self::seam_start`] puts it: a
    /// cylinder's or cone's ruling, a sphere's meridian, and a torus's meridian or parallel,
    /// as the old seam ran along `v` or `u`.
    fn seam(&mut self, f: FaceId, e: EdgeId) -> Result<Curve, LocalError> {
        let s = self.surface_of(f)?.clone();
        let d = s.domain();
        if d.u.period().is_none() {
            return Err(ReplaceRefusal::SeamOpens { face: f }.into());
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let mid = curve.point(interval.mid());
        let Point2 { x: u0, y: v0 } = self.seam_start(f, mid)?;
        let circle = |origin: Point3, z: Vec3, x: Vec3, r: f64| -> Result<Curve, LocalError> {
            let frame = Frame::new(origin, z, x)
                .ok_or(LocalDefect::Curve(CurveError::NotFinite(Part::Origin)))?;
            Ok(Circle::new(frame, Length::from_mm(r), Sense::Forward)?.into())
        };
        match &s {
            Surface::Cylinder(_) if self.runs_along_v(e, f)? => Ok(Line::through(
                s.point(Point2::new(u0, 0.0)),
                s.point(Point2::new(u0, 1.0)),
            )?
            .into()),
            Surface::Cylinder(cy) => {
                // An old seam along `u`: a parallel, where a face merged from two coaxial
                // bores carries its seam up one ruling, round part of a parallel and up
                // another (row `PF2721`). The new parallel is the new cylinder's section by
                // the old one's plane, defined only where the axis keeps its direction.
                if !self.cylinder_parallel(f, e)? {
                    return Err(ReplaceUnsupported::Seam { face: f }.into());
                }
                let (o, z) = (cy.frame().origin(), cy.frame().z().as_vec());
                let h = (mid - o).dot(z);
                circle(o + z * h, z, cy.frame().x().as_vec(), cy.radius().mm())
            }
            Surface::Cone(c) => {
                let apex = c.pole();
                let along = match d.v {
                    ParamDomain::AtLeast { from, .. } => from + 1.0,
                    ParamDomain::AtMost { to, .. } => to - 1.0,
                    _ => apex.v + 1.0,
                };
                Ok(Line::through(apex.point, s.point(Point2::new(u0, along)))?.into())
            }
            Surface::Sphere(sp) => {
                let o = sp.frame().origin();
                let z = sp.frame().z().as_vec();
                let x = s.point(Point2::new(u0, 0.5)) - o;
                circle(o, x.cross(z), x, sp.radius().mm())
            }
            Surface::Torus(t) if t.pole().is_none() => {
                let o = t.frame().origin();
                let z = t.frame().z().as_vec();
                let (big, small) = (t.major().mm(), t.minor().mm());
                if self.runs_along_v(e, f)? {
                    // The meridian: the tube's circle about its centre at `u0`.
                    let out = s.point(Point2::new(u0, 0.0)) - o;
                    let radial = out - z * out.dot(z);
                    let c = o + radial * (big / radial.length());
                    circle(c, radial.cross(z), radial, small)
                } else {
                    // The parallel at `v0`, about the axis.
                    let at = s.point(Point2::new(u0, v0)) - o;
                    let h = at.dot(z);
                    let radial = at - z * h;
                    circle(o + z * h, z, radial, radial.length())
                }
            }
            _ => Err(ReplaceUnsupported::Seam { face: f }.into()),
        }
    }

    /// The new seam `e` of a face on a net `f`: the net's line at the start of the direction
    /// it repeats in or closes across (its end lines proved one curve,
    /// `NurbsSurface::with_period`, `NurbsSurface::closes`), `u` or `v`.
    /// A net that repeats in neither, one that repeats in both (its face has a second seam),
    /// and an old seam that does not run along the other direction have no rule.
    fn net_seam(&mut self, f: FaceId, e: EdgeId) -> Result<Curve, LocalError> {
        let refused = || LocalError::from(ReplaceUnsupported::Seam { face: f });
        let Surface::Nurbs(n) = self.surface_of(f)? else {
            return Err(refused());
        };
        // A net closed across its ends without a recorded period (a sweep's net read over its
        // face's box, a whole turn: `scx_offset`'s read nets) closes there as `with_period`
        // proves it (PF4402): its seam is its line at the start as well.
        let repeats = |axis| n.param_domain(axis).period().is_some() || n.closes(axis);
        let across = match (repeats(ParamAxis::U), repeats(ParamAxis::V)) {
            (true, false) => ParamAxis::U,
            (false, true) => ParamAxis::V,
            _ => return Err(refused()),
        };
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let along = face.uses().filter(|u| u.record().edge == e).all(|u| {
            let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
                return false;
            };
            let [a, m, b] =
                [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
            // (the coordinate held, the coordinate run)
            let [a, m, b] = [a, m, b].map(|p| match across {
                ParamAxis::U => (p.x, p.y),
                ParamAxis::V => (p.y, p.x),
            });
            let slack = 1.0e-6 * (b.1 - a.1).abs();
            (a.0 - m.0).abs() <= slack && (b.0 - m.0).abs() <= slack
        });
        if !along {
            return Err(refused());
        }
        let start = match across {
            ParamAxis::U => n.domain().min().x,
            ParamAxis::V => n.domain().min().y,
        };
        let line = n.iso(across, start).map_err(|_| refused())?;
        Ok(Curve::Nurbs(Arc::new(line)))
    }

    /// Where the new seam of a face on a net ends on a given curve that bounds the same face
    /// ([`Work::given`]): the end of the seam's line, which is a corner of the net. A crossing
    /// of the line with the neighbour's surface can miss it, since the line stops there.
    /// `None` where `v` is no such corner, or the end is off a face round `v`.
    fn net_corner(
        &mut self,
        v: VertexId,
        curves: &BTreeMap<EdgeId, NewCurve>,
    ) -> Result<Option<Point3>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let (mut seam, mut given) = (None, Vec::new());
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        for e in vx.edges() {
            let around = self.around(e.id())?;
            match curves.get(&e.id()) {
                Some(NewCurve::Seam(Curve::Nurbs(c))) => {
                    seam = around.first().map(|&f| (Arc::clone(c), f));
                }
                Some(NewCurve::Given(c)) => given.push((c.clone(), around.clone())),
                _ => {}
            }
            faces.extend(around);
        }
        let Some((line, f)) = seam else {
            return Ok(None);
        };
        given.retain(|(_, around)| around.contains(&f));
        if given.is_empty() {
            return Ok(None);
        }
        let line = Curve::Nurbs(line);
        let ParamDomain::Bounded(d) = line.domain() else {
            return Ok(None);
        };
        'ends: for t in [d.min(), d.max()] {
            let p = line.point(t);
            for (c, _) in &given {
                let inv = self.feet.invert(c, p, None, self.budget, self.stop)?;
                if inv.foot().distance > self.tol {
                    continue 'ends;
                }
            }
            for &g in &faces {
                let s = self.surface_of(g)?.clone();
                if self.foot(&s, p)?.1 > self.tol {
                    continue 'ends;
                }
            }
            return Ok(Some(p));
        }
        Ok(None)
    }

    /// Whether seam `e` of cylinder face `f` is a parallel the new cylinder has one for: the
    /// old surface is a cylinder whose axis has the new one's direction, and the edge's ends
    /// and middle stand at one height along it (within the resolution).
    fn cylinder_parallel(&mut self, f: FaceId, e: EdgeId) -> Result<bool, LocalError> {
        let (Surface::Cylinder(old), Surface::Cylinder(new)) = (
            self.body
                .face(f)
                .ok_or_else(|| absent(f.into()))?
                .surface()
                .clone(),
            self.surface_of(f)?.clone(),
        ) else {
            return Ok(false);
        };
        let z = old.frame().z();
        if z != new.frame().z() {
            return Ok(false);
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(false);
        };
        let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        let z = z.as_vec();
        Ok([a, b].iter().all(|&p| (p - m).dot(z).abs() <= self.tol))
    }

    /// Whether lone vertex `v` of cylinder face `g` is where a seam's ruling turns onto a
    /// parallel: its edges are rulings ([`Self::runs_along_v`]) and parallels
    /// ([`Self::cylinder_parallel`]) of `g`, at least one of each.
    fn lone_turns(&mut self, v: VertexId, g: FaceId) -> Result<bool, LocalError> {
        let edges: Vec<EdgeId> = self
            .body
            .vertex(v)
            .ok_or_else(|| absent(v.into()))?
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        let (mut rulings, mut parallels) = (0_usize, 0_usize);
        for e in edges {
            if self.runs_along_v(e, g)? {
                rulings += 1;
            } else if self.cylinder_parallel(g, e)? {
                parallels += 1;
            } else {
                return Ok(false);
            }
        }
        Ok(rulings > 0 && parallels > 0)
    }

    /// Whether old edge `e` runs along `v` on face `f`'s old surface (its `u` the same at its
    /// start and middle, within a millionth of the period): a meridian of a torus, a
    /// ruling of a cylinder.
    fn runs_along_v(&mut self, e: EdgeId, f: FaceId) -> Result<bool, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let (a, m) = (curve.point(interval.min()), curve.point(interval.mid()));
        let old = self
            .body
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .surface()
            .clone();
        let Some(period) = old.domain().u.period() else {
            return Ok(false);
        };
        let ((ua, _), (um, _)) = (self.foot(&old, a)?, self.foot(&old, m)?);
        let du = (ua.x - um.x).rem_euclid(period);
        Ok(du.min(period - du) <= 1.0e-6 * period)
    }

    /// The new place of `v`, and the cone faces whose apex it lands on.
    fn vertex(
        &mut self,
        v: VertexId,
        changed: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<(Point3, Vec<FaceId>), LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        for e in vx.edges() {
            faces.extend(self.around(e.id())?);
        }
        // Two hits as far from the old point as each other (a line cutting a circle either
        // side of its old tangent point) go to the round's side: the one nearer the vertices
        // of the curved faces around the vertex. Those may lie evenly about the point (a half
        // cylinder's four corners, #25032): then the middles of their edges tell. So too two
        // sections of an edge as near the old point as each other (row PF4827: a wall moved
        // in across a half cylinder it was tangent to meets it in two rulings, one either side
        // of the old edge), whichever of the vertex's edges is read first.
        let prefer: Vec<Point3> = [false, true]
            .into_iter()
            .filter_map(|middles| self.centroid(&faces, middles))
            .collect();
        // Candidates in order: unchanged edges, carried or given edges, seams, new sections.
        // Each with the run of an unchanged edge of a curved face that stays, whose hits on it
        // come first.
        let mut cands: Vec<(u8, Curve, Vec<FaceId>, Option<Extent1d>)> = Vec::new();
        for e in vx.edges() {
            let id = e.id();
            let fins = self.around(id)?;
            if let Some(NewCurve::Carried(c, _) | NewCurve::Given(c)) = curves.get(&id) {
                cands.push((1, c.clone(), fins, None));
                continue;
            }
            if !changed.contains(&id) {
                if let EdgeShape::Curve { curve, interval } = &e.geometry().shape {
                    // The arc of a curved face that stays: a surface crossing it cuts the face
                    // back along it (PF1430).
                    let kept_curved = fins.iter().any(|f| {
                        !self.new.contains_key(f)
                            && body
                                .face(*f)
                                .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
                    });
                    let run = kept_curved.then_some(*interval);
                    // A straight edge stored as a NURBS line is its line (same parameter),
                    // which runs on past its knots to a face moved past its end (#14412's
                    // cone seam, a recorded body's).
                    let curve = curve.as_line().map_or_else(|| curve.clone(), Curve::Line);
                    cands.push((0, curve, fins, run));
                }
                continue;
            }
            match curves.get(&id) {
                Some(NewCurve::Seam(c)) => cands.push((2, c.clone(), fins, None)),
                Some(c) => {
                    // A loose branch is refused where it is picked (row PF2487).
                    let picked = c.picks().map(|ps| {
                        ps.pick(id, |ps| {
                            let near = nearest_piece_toward(
                                ps,
                                old,
                                (&prefer, self.tol),
                                &mut self.feet,
                                self.budget,
                                self.stop,
                            )?;
                            Some(self.along(e, v, ps).unwrap_or(near))
                        })
                    });
                    if let Some(pc) = picked.transpose()?.flatten() {
                        cands.push((3, pc.curve.clone(), fins, None));
                    }
                }
                None => {}
            }
        }
        // (solidcore#3480) Beside a sphere on its axis line a kept cylinder runs on along its
        // rulings past its edge, as a plane does beside a curved face: its edge's run gives
        // no hit precedence, and the tie goes to the sphere's side ([`Work::centroid`]).
        if sphere_beside_cylinder(body, &faces, self.tol).is_some() {
            for (_, _, _, run) in &mut cands {
                *run = None;
            }
        }
        // A smooth vertex the caller gives the image of (an offset moving every face there by
        // one distance, the pin's `smooth_vertex`): every new surface passes through it, and
        // any crossing found there is a grazing one, only as near as the square root of the
        // zone along the curve.
        if let Some(&p) = self.images.get(&v) {
            let all: Vec<FaceId> = faces.iter().copied().collect();
            return self.placed(p, &all);
        }
        // A vertex inside one section (two edges between the same two faces, such as a seam's
        // end once the seam has left it) has no third face to place it: it goes to its foot on
        // the section (#24728; the pin takes a smooth vertex's image). So too inside one curve
        // the caller gives (two edges of one closed rim moved along a net's normal, an open
        // lens's column loop on a NURBS column, #24625).
        if let [(r, c, around, _), (q, d, other, _)] = cands.as_slice()
            && r == q
            && [1, 3].contains(r)
            && faces.len() == 2
            && [around, other].map(Vec::len) == [2, 2]
            && faces
                .iter()
                .all(|f| around.contains(f) && other.contains(f))
            && c == d
        {
            let inv = self.feet.invert(c, old, None, self.budget, self.stop)?;
            return Ok((c.point(inv.foot().at), Vec::new()));
        }
        // Of the sections, one through a crossing node first: the surfaces nearly touch there,
        // and any other section of one of them meets the other at next to no angle.
        cands.sort_by_key(|(rank, c, _, _)| (*rank, !self.noded.iter().any(|n| nodes::is(c, n))));
        // Two moved faces tangent at the vertex (a touch end of their meet): hits there are
        // told apart first by how far each lies past the faces' own domains (row PF2571).
        let touching = self.touching_at(&faces, old)?;
        let mut targets: Vec<FaceId> = faces.iter().copied().collect();
        targets.sort_by_key(|f| !self.new.contains_key(f));
        // The first crossing places the vertex; a touch (a curve tangent to the surface, as a
        // tangent meet's are) only when no candidate crosses, since its root is as wide as
        // the square root of the zone along the curve.
        let mut found: Option<Point3> = None;
        let mut touch: Option<Point3> = None;
        let mut undecided = false;
        'cands: for (_, c, fins, run) in &cands {
            for &t in &targets {
                if fins.contains(&t) {
                    continue;
                }
                let s = self.surface_of(t)?.clone();
                match self.hit_contact(c, &s, (old, run.as_ref()), (&prefer, &touching), corners) {
                    Ok(Some((p, HitContact::Crossing))) => {
                        found = Some(p);
                        break 'cands;
                    }
                    Ok(Some((p, HitContact::Tangent))) => {
                        touch.get_or_insert(p);
                    }
                    Ok(None) => {}
                    Err(LocalError::Defect(LocalDefect::Surface(
                        SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. },
                    ))) => undecided = true,
                    Err(e) => return Err(e),
                }
            }
        }
        let all: Vec<FaceId> = faces.iter().copied().collect();
        let p = match found.or(touch) {
            Some(p) => p,
            None if undecided => return Err(ReplaceUnsupported::Undecided { vertex: v }.into()),
            // A vertex partway along one section, with no curve to cross it: its nearest
            // point there. The lone vertex of a closed edge, on a traced section that closes
            // on itself with no period, goes to where the section closes: the edge is the
            // whole section, end to end (the pin's `whole_standalone_closed_edge`,
            // solidcraft#32528: a closed edge whose one vertex meets no other edge has no
            // neighbour to pin its vertex, and keeps any closed candidate whole over its
            // natural interval; row PF4886, a section a surface's seam starts away from the
            // old vertex).
            None => match (all.as_slice(), cands.first()) {
                ([_, _], Some((3, c, _, _))) => {
                    if let Some(shut) = self.lone_closed_start(vx, c) {
                        return self.placed(shut, &all);
                    }
                    let t = self
                        .feet
                        .invert(c, old, None, self.budget, self.stop)?
                        .foot()
                        .at;
                    c.point(t)
                }
                _ => return Err(gap(all).into()),
            },
        };
        self.placed(p, &all)
    }

    /// Where traced section `c` closes on itself, for vertex `vx` whose one edge is closed
    /// on it: the start of `c`'s domain, where `c` has no period and its two ends are one
    /// place within the tolerance ([`closure`]); `None` for any other vertex or curve. The
    /// pin's `whole_standalone_closed_edge` (`offset_geometry_creation.rs`, solidcraft#32528)
    /// also asks that the curve run round the same side of each face's uv as the edge did
    /// (`runs_round_same_side`, a rim moved past a pole; row PF4928): [`Self::edge`]'s pcurves are
    /// written on the faces' new surfaces after it, and the draft's check refuses a loop that
    /// does not close on its face.
    fn lone_closed_start(
        &self,
        vx: scx_brep::Vertex<'_, scx_brep::Finished>,
        c: &Curve,
    ) -> Option<Point3> {
        let mut edges = vx.edges();
        let (Some(e), None) = (edges.next(), edges.next()) else {
            return None;
        };
        let [v0, v1] = e.ends();
        if v0 != v1 || c.domain().period().is_some() {
            return None;
        }
        closure(c, self.tol).map(|d| c.point(d.min()))
    }

    /// The point a touch of a replaced face at vertex `v` is kept at, where its walls meet
    /// again on the face's new surface ([`pinch_at`]); `None` otherwise, where the vertex is
    /// placed as any other.
    fn kept_pinch(&mut self, v: VertexId) -> Result<Option<Point3>, LocalError> {
        let (body, new, wide) = (self.body, &self.new, &self.wide);
        let surface = |f: FaceId| {
            wide.get(&f)
                .or_else(|| new.get(&f))
                .or_else(|| body.face(f).map(Face::surface))
                .cloned()
        };
        Ok(
            match pinch_at(
                body,
                v,
                &|f| new.contains_key(&f),
                &surface,
                self.res,
                self.budget,
                self.stop,
            )? {
                Pinch::Kept(p) => Some(p),
                Pinch::No | Pinch::Together | Pinch::Parts => None,
            },
        )
    }

    /// `p` as a vertex's new place among the faces `all`, and the cone faces whose apex it
    /// lands on; refused where it is past a cone's apex or off one of the new surfaces.
    fn placed(&mut self, p: Point3, all: &[FaceId]) -> Result<(Point3, Vec<FaceId>), LocalError> {
        let mut apex = Vec::new();
        // A cone's other nappe first: a point there is off the cone's surface, but the
        // cause is the apex.
        for &f in all {
            let s = self.surface_of(f)?.clone();
            if let Surface::Cone(c) = &s {
                let h = (p - c.frame().origin()).dot(c.frame().z().as_vec());
                let past = match s.domain().v {
                    ParamDomain::AtLeast { from, .. } => from - h,
                    ParamDomain::AtMost { to, .. } => h - to,
                    _ => f64::NEG_INFINITY,
                };
                if past > self.tol {
                    return Err(ReplaceRefusal::ConePastApex { face: f }.into());
                }
                if past > -self.tol {
                    apex.push(f);
                }
            }
        }
        for &f in all {
            let s = self.surface_of(f)?.clone();
            let (_, d) = self.foot(&s, p)?;
            if d > self.tol {
                return Err(gap(all.to_vec()).into());
            }
        }
        Ok((p, apex))
    }

    /// Of two or more sections `ps` joined through a crossing node, which pass about as near the
    /// old vertex `v`, the one that runs along the old edge `e` there.
    fn along(
        &mut self,
        e: scx_brep::Edge<'_>,
        v: VertexId,
        ps: &[IntersectionCurve],
    ) -> Option<Curve> {
        let noded: Vec<&Curve> = ps
            .iter()
            .map(|p| &p.curve)
            .filter(|c| self.noded.iter().any(|n| nodes::is(c, n)))
            .collect();
        if noded.len() < 2 {
            return None;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let t = if e.start().id() == v {
            interval.min()
        } else {
            interval.max()
        };
        let (p, way) = (curve.point(t), curve.jet::<1>(t, Approach::Above).d[0]);
        noded
            .into_iter()
            .filter_map(|c| {
                let at = self
                    .feet
                    .invert(c, p, None, self.budget, self.stop)
                    .ok()?
                    .foot()
                    .at;
                let d = c.jet::<1>(at, Approach::Above).d[0];
                Some((d.dot(way).abs() / d.length(), c))
            })
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, c)| c.clone())
    }

    /// Where a tie between hits is broken toward: the mean of the old corners of the curved
    /// analytic faces among `faces` that keep their surface, else of all the curved ones (a
    /// round's side of a tangent point), else of the replaced ones.
    /// With `middles`, the mean of the middles of those faces' edges instead.
    fn centroid(&self, faces: &BTreeSet<FaceId>, middles: bool) -> Option<Point3> {
        let mean = |keep: &dyn Fn(&FaceId) -> bool| -> Option<Point3> {
            let (mut sum, mut n) = (Vec3::ZERO, 0.0_f64);
            for f in faces.iter().filter(|f| keep(f)) {
                for u in self.body.face(*f)?.uses() {
                    let at = match u.edge().shape() {
                        EdgeShape::Curve { curve, interval } if middles => {
                            curve.point(interval.mid())
                        }
                        _ => u.start().point(),
                    };
                    sum += at.to_vec();
                    n += 1.0;
                }
            }
            (n > 0.0).then(|| (sum / n).to_point())
        };
        let curved = |f: &FaceId| {
            self.body.face(*f).is_some_and(|face| {
                is_analytic(face.surface()) && !matches!(face.surface(), Surface::Plane(_))
            })
        };
        // (solidcore#3480) A sphere and a cylinder on one axis line meet on two circles, one
        // each side of their old tangent one: the cut is on the sphere's side, where the
        // cylinder runs on along its rulings past its edge as a plane does beside a curved
        // face, whichever of the two moved (the pin's `sphere_beside_cylinder`): a dome moved
        // out over a pin kept where it is meets the pin's side above their old edge.
        if let Some(sphere) = sphere_beside_cylinder(self.body, faces, self.tol) {
            return mean(&|f| *f == sphere);
        }
        // Curved faces that keep their surface first: the moved ones run on to meet them (a
        // cylinder moved in under a tangent dome left where it is meets the dome above their
        // old edge, not below it).
        mean(&|f| curved(f) && !self.new.contains_key(f))
            .or_else(|| mean(&curved))
            .or_else(|| mean(&|f| self.new.contains_key(f)))
    }

    /// Where `c` crosses `s` nearest `old`, over the work box.
    /// The foot of `p` on `c`: a NURBS curve's by its search (kept for the plan, [`Feet`]),
    /// any other's in closed form.
    pub(crate) fn foot_on(
        &mut self,
        c: &Curve,
        p: Point3,
    ) -> Result<scx_num::invert::Inversion, LocalError> {
        self.foot_within(c, p, None)
    }

    /// [`foot_on`](Self::foot_on), the foot kept within `ivl` when given.
    pub(crate) fn foot_within(
        &mut self,
        c: &Curve,
        p: Point3,
        ivl: Option<&Extent1d>,
    ) -> Result<scx_num::invert::Inversion, LocalError> {
        Ok(self.feet.invert(c, p, ivl, self.budget, self.stop)?)
    }

    pub(crate) fn hit(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        self.hit_toward(c, s, old, None, corners)
    }

    /// [`hit`](Self::hit), with hits as near `old` as the nearest one (within the tolerance)
    /// told apart by their distance to `prefer`, when given.
    pub(crate) fn hit_toward(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        prefer: Option<Point3>,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        Ok(self
            .hit_contact(c, s, (old, None), (prefer.as_slice(), &[]), corners)?
            .map(|(p, _)| p))
    }

    /// [`hit_toward`](Self::hit_toward), with how the curve meets the surface there. Hits as
    /// near the first of `prefer` as each other too are told apart by the next. With `run`,
    /// the interval of an unchanged edge of a curved face that stays, hits on the run come
    /// first: a surface that crosses the face's arc cuts the face back there (a plane turned
    /// into a round it was tangent to cuts the round's arc, not the circle past it, PF1430).
    /// With `touching`, two moved faces tangent at the vertex ([`Self::touching_at`]), a hit
    /// whose lead in nearness is less than how much farther it lies past those faces' own
    /// domains gives way first (row PF2571).
    fn hit_contact(
        &mut self,
        c: &Curve,
        s: &Surface,
        (old, run): (Point3, Option<&Extent1d>),
        (prefer, touching): (&[Point3], &[FaceId]),
        corners: &[Point3; 8],
    ) -> Result<Option<(Point3, HitContact)>, LocalError> {
        let Some(mut hits) = self.crossings(c, s, old, corners)? else {
            return Ok(None);
        };
        // Where two moved faces touch at the vertex their offsets' meet is near tangent, and
        // the faces' continuations past their sides can meet it again beside it (a second
        // strand joined to the meet's in a V at the continuations' joint, the slot loft's
        // corner rulings at the open bottom, PF2571): both strands cross the vertex's third
        // surface close together, and nearness to the old point cannot tell them apart. The
        // rule, in mm: a hit gives way to another that lies less far past the two faces' own
        // domains (the larger of the two faces' overruns, `Self::past_own`) by more than the
        // resolution, when its lead in nearness to the old point is less than that extra
        // overrun. A hit far nearer than it overruns stays (a vertex the move carries past
        // its faces' old domains, the tee's round, PF2571), and hits that overrun alike all
        // stay: the order below decides among the rest as before (on the run, nearest the
        // old point, `prefer`).
        if !touching.is_empty() && hits.len() > 1 {
            let mut past = Vec::with_capacity(hits.len());
            for (_, p, _) in &hits {
                let mut worst = 0.0_f64;
                for &f in touching {
                    worst = worst.max(self.past_own(f, *p)?);
                }
                past.push((worst, p.distance(old)));
            }
            let tol = self.tol;
            let gives_way = |&(over, near): &(f64, f64)| {
                past.iter()
                    .any(|&(o, n)| over - o > tol && n - near < over - o)
            };
            let mut keep = past
                .iter()
                .map(|x| !gives_way(x))
                .collect::<Vec<_>>()
                .into_iter();
            hits.retain(|_| keep.next().unwrap_or(true));
        }
        let mut on_run = Vec::new();
        let points: Vec<(Point3, HitContact)> = hits
            .into_iter()
            .map(|(t, point, contact)| {
                on_run.push(run.is_some_and(|r| self.on_run(c, r, t)));
                (point, contact)
            })
            .collect();
        // The hits on the run, if any; of those the nearest `old`, then of those the nearest
        // to each of `prefer` in turn.
        let mut tied = if on_run.contains(&true) {
            points
                .into_iter()
                .zip(on_run)
                .filter_map(|(p, on)| on.then_some(p))
                .collect()
        } else {
            points
        };
        let nearest = |tied: &[(Point3, HitContact)], q: Point3| {
            tied.iter()
                .min_by(|a, b| a.0.distance(q).total_cmp(&b.0.distance(q)))
                .copied()
        };
        let mut best = nearest(&tied, old);
        let mut by = old;
        for &q in prefer {
            let Some((b, _)) = best else {
                break;
            };
            let near = b.distance(by);
            tied.retain(|(p, _)| p.distance(by) <= near + self.tol);
            best = nearest(&tied, q);
            by = q;
        }
        Ok(best)
    }

    /// The two moved faces of `faces` (those given new surfaces) where they are exactly two
    /// and their old surfaces are tangent at the old vertex `old` (the sine between their
    /// normals within [`SQUARE`], as [`Self::run_against_faces`] reads a touch); else none.
    fn touching_at(
        &mut self,
        faces: &BTreeSet<FaceId>,
        old: Point3,
    ) -> Result<Vec<FaceId>, LocalError> {
        let moved: Vec<FaceId> = faces
            .iter()
            .copied()
            .filter(|f| self.new.contains_key(f))
            .collect();
        let &[a, b] = moved.as_slice() else {
            return Ok(Vec::new());
        };
        let mut normal = |f: FaceId| -> Result<Option<Vec3>, LocalError> {
            let Some(s) = self.body.face(f).map(|x| x.surface().clone()) else {
                return Ok(None);
            };
            let (uv, _) = self.foot(&s, old)?;
            Ok(s.normal(uv, SIDES).map(scx_num::math::UnitVec3::as_vec))
        };
        let (Some(na), Some(nb)) = (normal(a)?, normal(b)?) else {
            return Ok(Vec::new());
        };
        Ok(if na.cross(nb).length() <= SQUARE {
            moved
        } else {
            Vec::new()
        })
    }

    /// How far `p` lies past face `f`'s own domain on its new surface, in mm: its foot's
    /// overrun of the face's uv box along each parameter, times the surface's speed there.
    fn past_own(&mut self, f: FaceId, p: Point3) -> Result<f64, LocalError> {
        let Some(bx) = self.body.face(f).and_then(Face::uv_box) else {
            return Ok(0.0);
        };
        let s = self.surface_of(f)?.clone();
        let (uv, _) = self.foot(&s, p)?;
        let j = s.jet::<1>(uv, SIDES);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            return Ok(0.0);
        };
        let d = s.domain();
        let du = overrun(uv.x, (bx.x_min(), bx.x_max()), d.u.period());
        let dv = overrun(uv.y, (bx.y_min(), bx.y_max()), d.v.period());
        Ok(du * su.length() + dv * sv.length())
    }

    /// Every point where `c` crosses `s` over the work box, nearest `old` first (overlaps
    /// left out); empty when they do not cross there.
    pub(crate) fn hits(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Vec<Point3>, LocalError> {
        let mut points: Vec<Point3> = self
            .crossings(c, s, old, corners)?
            .unwrap_or_default()
            .into_iter()
            .map(|(_, p, _)| p)
            .collect();
        points.sort_by(|a, b| a.distance(old).total_cmp(&b.distance(old)));
        Ok(points)
    }

    /// The points where `c` crosses `s` over the work box (a bounded curve's run about `old`
    /// as far as the box's diagonal), with their parameters on `c` and how they meet; `None`
    /// when the curve has no run there.
    fn crossings(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Vec<Crossing>>, LocalError> {
        let se = self.extent(s, corners)?;
        let Some(ce) = self.run_about(c, old, corners)? else {
            return Ok(None);
        };
        self.calls += 1;
        let hits = intersect_curve(c, &ce, s, &se, self.res, self.budget, self.stop)?;
        Ok(Some(
            hits.iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point {
                        t, point, contact, ..
                    } => Some((*t, *point, *contact)),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .collect(),
        ))
    }

    /// The run of `c` that [`Work::crossings`] asks about: a periodic curve's one turn, a
    /// bounded curve's run about `old` as far as the work box's diagonal (`corners`), clipped
    /// to its domain; `None` when the curve has no run there.
    pub(crate) fn run_about(
        &mut self,
        c: &Curve,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Extent1d>, LocalError> {
        Ok(match c.domain() {
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            d => {
                let t = self
                    .feet
                    .invert(c, old, None, self.budget, self.stop)?
                    .foot()
                    .at;
                let speed = c.jet::<1>(t, Approach::Above).d[0].length();
                let m = corners[0].distance(corners[7]) / speed.max(f64::MIN_POSITIVE);
                // A traced curve ends: its run, clipped.
                match d {
                    ParamDomain::Bounded(b) => {
                        Extent1d::new((t - m).max(b.min()), (t + m).min(b.max()))
                    }
                    _ => Extent1d::new(t - m, t + m),
                }
            }
        })
    }

    /// Whether `c`'s parameter `t` lies on `run` (a periodic curve's taken round its period),
    /// within the tolerance along the curve.
    fn on_run(&self, c: &Curve, run: &Extent1d, t: f64) -> bool {
        let speed = c.jet::<1>(t, Approach::Above).d[0].length();
        let slack = self.tol / speed.max(f64::MIN_POSITIVE);
        let on = |t: f64| t >= run.min() - slack && t <= run.max() + slack;
        match c.domain() {
            ParamDomain::Periodic { period, .. } if period > 0.0 => {
                let t = run.min() + (t - run.min()).rem_euclid(period);
                on(t) || on(t - period)
            }
            _ => on(t),
        }
    }

    /// A piece through one of `ends` within the tolerance that misses the other by `d`, taken
    /// as edge `e`'s curve ended on that vertex where the vertex is a saddle junction of the
    /// edge's two fitted surfaces and `d` is within the reach their fit accuracies give it
    /// ([`saddle_end::reach`], row `PF2256`, the pin's `end_on_previous_tangent`), with the
    /// miss and which of `ends` it misses (0 or 1). Only where the work records sampled
    /// edges. Retire after AR-1.
    fn saddle_ended<'p>(
        &mut self,
        e: EdgeId,
        pieces: &'p [IntersectionCurve],
        ends: [Point3; 2],
    ) -> Result<Option<(&'p IntersectionCurve, usize, Accuracy, Point3)>, LocalError> {
        if self.sampled.is_none() || self.fits.is_empty() {
            return Ok(None);
        }
        let faces = self.fins(e)?;
        if !faces.iter().any(|f| self.fits.contains_key(f)) {
            return Ok(None);
        }
        // The reach about each end, read once and only where a piece misses that end.
        let mut reach: BTreeMap<usize, Option<f64>> = BTreeMap::new();
        for pc in pieces {
            let mut d = [f64::INFINITY; 2];
            let mut on = [f64::NAN; 2];
            for ((dk, tk), &p) in d.iter_mut().zip(&mut on).zip(&ends) {
                if let Ok(i) = self.feet.invert(&pc.curve, p, None, self.budget, self.stop) {
                    *dk = i.foot().distance;
                    *tk = i.foot().at;
                }
            }
            let [d0, d1] = d;
            let [p0, p1] = ends;
            let [t0, t1] = on;
            for (k, held, miss, at, tip, from) in [(0, d1, d0, p0, t0, t1), (1, d0, d1, p1, t1, t0)]
            {
                if !(held <= self.tol && miss > self.tol) {
                    continue;
                }
                let r = if let Some(&r) = reach.get(&k) {
                    r
                } else {
                    let r = saddle_end::reach(self, faces, at)?;
                    reach.insert(k, r);
                    r
                };
                // The miss becomes the vertex's accuracy: never past the validity limit,
                // where the second-order reach no longer describes the surfaces (PF2726: a
                // near-flat saddle's reach of metres let a piece of another branch, 2.6 off
                // the vertex, end on it).
                // The end is taken where the section leaves its knee about the junction, as
                // the pin's last span runs straight onto it (`saddle_end::past_knee`); where
                // that end misses past the limits, at the tip, as before (its knee then read
                // by the edge's record, `Sampled::proved`).
                let Some(r) = r else {
                    continue;
                };
                let past = saddle_end::past_knee(&pc.curve, tip, from, at);
                for (end, miss) in past.into_iter().chain([(at, miss)]) {
                    if miss <= r
                        && miss <= self.res.zone().mm() * MAX_ACCURACY_RATIO
                        && let Some(acc) = Accuracy::new(Length::from_mm(miss))
                    {
                        return Ok(Some((pc, k, acc, end)));
                    }
                }
            }
        }
        Ok(None)
    }

    /// Traced pieces of a section joined end to end, in a run from the piece holding the
    /// edge's first end `ends[0]` to the one holding its second, where no one piece holds both:
    /// across the point the trace split a closed loop at (a cylinder and a cone with parallel
    /// axes, a lens of the cone cut off the cylinder's rim: the section is split at its lowest
    /// point, which the edge runs through), or across the seams of a periodic surface the
    /// section winds round more than once (a helix on a cylinder, a thread's flank moved
    /// against its root, row PF3146: one piece per turn, the edge running over several). Each
    /// joint is C0 at the shared point; the joined curve's deviation is the largest of its
    /// pieces' where they were sampled. `None` where no such run holds both ends.
    fn across_joint(
        &mut self,
        pieces: &[IntersectionCurve],
        ends: [Point3; 2],
    ) -> Option<(Curve, Option<Taken>)> {
        let tol = self.tol;
        // A clamped NURBS piece whose span is its whole domain.
        let whole = |pc: &IntersectionCurve| -> Option<Arc<NurbsCurve<3>>> {
            let Curve::Nurbs(n) = &pc.curve else {
                return None;
            };
            let d = n.domain();
            ((d.min() - pc.span.min()).abs() <= f64::EPSILON * (1.0 + d.min().abs())
                && (d.max() - pc.span.max()).abs() <= f64::EPSILON * (1.0 + d.max().abs()))
            .then(|| Arc::clone(n))
        };
        let holds = |w: &mut Self, c: &Curve, p: Point3| -> bool {
            w.feet
                .invert(c, p, None, w.budget, w.stop)
                .is_ok_and(|i| i.foot().distance <= tol)
        };
        // Whether piece `x`'s end runs into piece `y`'s start.
        let runs_into = |x: &IntersectionCurve, y: &IntersectionCurve| {
            x.curve
                .point(x.span.max())
                .distance(y.curve.point(y.span.min()))
                <= tol
        };
        // The run of whole pieces from `i` to `j`, each running into the next, no piece twice.
        let run = |i: usize, j: usize| -> Option<Vec<usize>> {
            let mut chain = vec![i];
            let mut cur = i;
            while cur != j {
                let a = pieces.get(cur)?;
                let next = (0..pieces.len()).find(|&k| {
                    !chain.contains(&k)
                        && pieces
                            .get(k)
                            .is_some_and(|b| whole(b).is_some() && runs_into(a, b))
                })?;
                chain.push(next);
                cur = next;
            }
            Some(chain)
        };
        // The whole pieces holding each end, each foot taken once.
        let mut at: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for (k, pc) in pieces.iter().enumerate() {
            if whole(pc).is_none() {
                continue;
            }
            for (end, held) in ends.iter().zip(&mut at) {
                if holds(self, &pc.curve, *end) {
                    held.push(k);
                }
            }
        }
        // The whole loop from piece `i` round the others back into `i`, each piece once.
        let round = |i: usize| -> Option<Vec<usize>> {
            let first = pieces.get(i)?;
            let mut chain = vec![i];
            let mut cur = i;
            loop {
                let a = pieces.get(cur)?;
                if chain.len() >= 2 && runs_into(a, first) {
                    return Some(chain);
                }
                let next = (0..pieces.len()).find(|&k| {
                    !chain.contains(&k)
                        && pieces
                            .get(k)
                            .is_some_and(|b| whole(b).is_some() && runs_into(a, b))
                })?;
                chain.push(next);
                cur = next;
            }
        };
        let [at0, at1] = at;
        for &i in &at0 {
            for &j in &at1 {
                // Both ends on one piece whose run between them is the other arc (the pick
                // passed it over, row PF4887): the loop the trace split, joined whole and
                // closed on a point, which the edge's run then reads across its closure
                // (`restarted`, the pin's `restarted_curves`, #31092: the torus and the
                // notch's wall below a half torus's flat face moved out, a loop the torus's
                // seam splits in two, the edge running over the whole upper piece).
                let chain = if i == j {
                    round(i)
                } else {
                    // The run from a to b, or from b to a.
                    run(i, j).or_else(|| run(j, i))
                };
                let Some(chain) = chain else {
                    continue;
                };
                let nets: Vec<Arc<NurbsCurve<3>>> = chain
                    .iter()
                    .filter_map(|&k| pieces.get(k).and_then(whole))
                    .collect();
                let Some((first, rest)) = nets.split_first() else {
                    continue;
                };
                let one = rest
                    .iter()
                    .try_fold(NurbsCurve::clone(first), |acc, n| acc.joined(n, tol));
                let Ok(one) = one else { continue };
                let joint = Curve::Nurbs(Arc::new(one));
                if !(holds(self, &joint, ends[0]) && holds(self, &joint, ends[1])) {
                    continue;
                }
                let dev = self.sampled.as_ref().and_then(|s| {
                    nets.iter()
                        .filter_map(|n| {
                            s.curves
                                .iter()
                                .find(|(c, _)| Arc::ptr_eq(c, n))
                                .map(|&(_, d)| d)
                        })
                        .reduce(Taken::join)
                });
                return Some((joint, dev));
            }
        }
        None
    }

    /// The run across the cuts of `pieces` ([`Self::across_joint`]) from `ends[0]` to
    /// `ends[1]`, where it and the open piece `through`, both through the ends, are the two
    /// arcs between them of one loop (the joint closes on a point) and its middle is nearer
    /// `mid`, the old edge's middle, than the middle of `through`'s run: the arc the edge
    /// takes, as the pin chooses between the two arcs of a closed section (`trim_extended_edge`,
    /// WR-463), whose section is one curve where scx's is cut at the surfaces' seams.
    fn other_arc_nearer(
        &mut self,
        pieces: &[IntersectionCurve],
        through: &Curve,
        ends: [Point3; 2],
        mid: Point3,
    ) -> Result<Option<(Curve, Option<Taken>)>, LocalError> {
        if !matches!(through, Curve::Nurbs(_)) || closure(through, self.tol).is_some() {
            return Ok(None);
        }
        let Some((joint, dev)) = self.across_joint(pieces, ends) else {
            return Ok(None);
        };
        let Some(whole) = closure(&joint, self.tol) else {
            return Ok(None);
        };
        let at = |w: &mut Self, c: &Curve, p: Point3| -> Result<f64, LocalError> {
            Ok(w.feet.invert(c, p, None, w.budget, w.stop)?.foot().at)
        };
        let (a, b) = (at(self, through, ends[0])?, at(self, through, ends[1])?);
        let in_mid = through.point(0.5 * (a + b));
        // the ends and the through arc's middle on the loop; the other arc is the one of the
        // two between the ends that does not hold that middle
        let len = whole.length();
        let on = |t: f64| (t - whole.min()).rem_euclid(len);
        let (s0, s1, s) = (
            on(at(self, &joint, ends[0])?),
            on(at(self, &joint, ends[1])?),
            on(at(self, &joint, in_mid)?),
        );
        let (lo, hi) = (s0.min(s1), s0.max(s1));
        let out = if lo <= s && s <= hi {
            hi + 0.5 * (len - (hi - lo))
        } else {
            0.5 * (lo + hi)
        };
        let out_mid = joint.point(whole.min() + out.rem_euclid(len));
        let arc = ends.iter().all(|&p| out_mid.distance(p) > self.tol);
        Ok((arc && out_mid.distance(mid) < in_mid.distance(mid)).then_some((joint, dev)))
    }

    /// [`ReplaceRefusal::SeamPassed`] or [`ReplaceRefusal::EndsPassed`] where an arc of the
    /// new `edges` had its ends pass each other, else `None`.
    ///
    /// [`Self::edge`] runs a periodic curve on from the new start to the next turn of its
    /// end, so an arc whose ends passed is given the rest of the turn there. Each end's
    /// move is read here on the new curve, from the foot of its old place, as less than
    /// half a turn either way: the arc's signed new run is its old run plus the end's move
    /// less the start's, and an arc whose signed run is negative had its ends pass. A circle
    /// arc's signed length (its run times the radius) decides whether a passed seam explains
    /// it ([`passed_seam`]).
    // perf: two feet per open periodic edge of a replacement (closed form on a circle or
    // ellipse), on every replacement; PF1747.
    pub(crate) fn passed_ends(
        &mut self,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Option<ReplaceRefusal>, LocalError> {
        let body = self.body;
        let half = |d: f64, per: f64| {
            let d = d.rem_euclid(per);
            if d > 0.5 * per { d - per } else { d }
        };
        let mut lengths: BTreeMap<EdgeId, (f64, Circle)> = BTreeMap::new();
        let mut passed = None;
        for (&e, (curve, ivl)) in edges {
            let Some(per) = curve.domain().period() else {
                continue;
            };
            let [v0, v1] = body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
            if v0 == v1 {
                continue;
            }
            let mut foot = |v: VertexId| -> Result<f64, LocalError> {
                let p = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                Ok(self
                    .feet
                    .invert(curve, p, None, self.budget, self.stop)?
                    .foot()
                    .at)
            };
            let s0 = foot(v0)?;
            let s1 = s0 + (foot(v1)? - s0).rem_euclid(per);
            let run = (s1 - s0) + half(ivl.max() - s1, per) - half(ivl.min() - s0, per);
            if run < 0.0 {
                passed = passed.or(Some(e));
            }
            if let Curve::Circle(c) = curve {
                lengths.insert(e, (run * c.radius().mm(), *c));
            }
        }
        Ok(passed.map(|edge| {
            passed_seam(body, &lengths, self.res).unwrap_or(ReplaceRefusal::EndsPassed { edge })
        }))
    }

    /// Whether an edge of faces `faces` and ends `ends` may run the other way when its new
    /// ends come in the other order ([`Work::inverts`]): in an inward shell that opens faces,
    /// an edge between two plane faces, one of them beside an open face, not closed on
    /// itself, both of whose ends are cuts.
    /// Plane faces only: the faces turned inside out with it are rebuilt on planes alone
    /// (`crate::resolve_plane_loops_crossing_themselves`); on a curved face the gap is
    /// refused as before, for the routes after it.
    fn inverted(&self, faces: &[FaceId], [v0, v1]: [VertexId; 2]) -> bool {
        self.inverts
            && v0 != v1
            && matches!(faces, &[a, b] if a != b)
            && self.cut.contains(&v0)
            && self.cut.contains(&v1)
            && faces
                .iter()
                .all(|&f| matches!(self.surface(f), Some(Surface::Plane(_))))
            && faces.iter().any(|&f| self.bounds_open(f))
    }

    /// Whether face `f` shares an edge with an open face of the shell: the faces turned
    /// inside out beside a turned edge are rebuilt only as the cavity's floor under an
    /// opening (`crate::resolve_plane_loops_crossing_themselves`, the pin's
    /// `under_an_opening`); a turned edge with no opening beside it (a plate thinner than two
    /// walls under a post) is refused as before, for the routes after its gap.
    fn bounds_open(&self, f: FaceId) -> bool {
        self.body.face(f).is_some_and(|face| {
            face.loops().any(|l| {
                l.uses().any(|u| {
                    u.edge()
                        .fins()
                        .any(|fin| fin.face != f && self.open.contains(&fin.face))
                })
            })
        })
    }

    /// Whether kept edge `e`'s curve, a NURBS curve over a bounded domain (a traced
    /// section), lies farther than the section tolerance from one of its ends' new places in
    /// `vertices`: the edge runs past where its curve stops. A line runs on as its line and
    /// an analytic curve on its closed form ([`Self::edge`]); an end not moved stays on it.
    fn falls_short(
        &mut self,
        e: EdgeId,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<bool, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve { curve, .. } = &geom.shape else {
            return Ok(false);
        };
        if !matches!(curve, Curve::Nurbs(_)) || curve.as_line().is_some() {
            return Ok(false);
        }
        for v in geom.ends {
            let Some(&p) = vertices.get(&v) else {
                continue;
            };
            let found = self.feet.invert(curve, p, None, self.budget, self.stop)?;
            if found.foot().distance > self.tol {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The new curve and interval of edge `e`.
    pub(crate) fn edge(
        &mut self,
        e: EdgeId,
        new: Option<&NewCurve>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve {
            curve: old,
            interval: old_ivl,
        } = &geom.shape
        else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let [v0, v1] = geom.ends;
        let capped = self.sampled.as_ref().map(|s| &s.ends);
        let place = |v: VertexId| -> Result<Point3, LocalError> {
            if let Some(&p) = capped.and_then(|c| c.get(&(e, v))) {
                return Ok(p);
            }
            match vertices.get(&v) {
                Some(p) => Ok(*p),
                None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
            }
        };
        let (mut p0, mut p1) = (place(v0)?, place(v1)?);
        // A saddle-ended edge's end, where its section leaves the knee (`saddle_ended`).
        let mut cut = None;
        let faces = self.around(e)?;
        let closed = v0 == v1;
        let (mut curve, mut may_turn) = match new {
            // A NURBS line runs on as its line, by the same parameter (a face moved past its
            // end, as in [`Self::vertex`]).
            None => (
                old.as_line().map_or_else(|| old.clone(), Curve::Line),
                false,
            ),
            Some(NewCurve::Seam(c)) => (c.clone(), true),
            // Both ends carried: the image as it is. Otherwise its run is kept (the map's
            // shift is increasing) and its interval met at the new ends.
            Some(NewCurve::Carried(c, ivl)) => {
                let by_map = |w: &Self, v: VertexId| -> Result<bool, LocalError> {
                    Ok(vertices.contains_key(&v) && w.carries_vertex(v)?)
                };
                if by_map(self, v0)? && by_map(self, v1)? {
                    return Ok((c.clone(), *ivl));
                }
                (c.clone(), false)
            }
            Some(NewCurve::Given(c)) => (c.clone(), false),
            Some(NewCurve::Coincident) => return Err(gap(faces).into()),
            Some(c @ (NewCurve::Pieces(..) | NewCurve::Kept(_))) => {
                let (ps, only_points) = match c {
                    NewCurve::Pieces(_, o) => (c.picks(), *o),
                    NewCurve::Kept(k) => (c.picks(), k.only_points()),
                    _ => (None, false),
                };
                let ps = ps.ok_or_else(|| LocalError::from(gap(faces.clone())))?;
                // The first piece through both ends, a certified one before a loose one; a
                // loose one is refused there, never passed over for another (row PF2487). A
                // joint or a saddle's end is made of certified pieces alone.
                // A piece through both ends that runs the other arc between them, and goes on
                // in other pieces at both its ends, is no candidate (row PF4887, the pin's
                // `goes_on_at_both_ends` and `runs_the_other_arc`, #33543): a closed section
                // cut by a surface's seam, whose edge's own arc crosses the seam and lies on
                // no one piece.
                let through = ps.pick(e, |all| {
                    all.iter()
                        .find(|pc| {
                            let mut foot = |p: Point3| {
                                self.feet
                                    .invert(&pc.curve, p, None, self.budget, self.stop)
                                    .ok()
                                    .and_then(|i| {
                                        let f = i.foot();
                                        (f.distance <= self.tol).then_some(f.at)
                                    })
                            };
                            let (Some(a), Some(b)) = (foot(p0), foot(p1)) else {
                                return false;
                            };
                            let feet = [a, b];
                            !(goes_on_at_both_ends(all, &pc.curve, OTHER_PIECE_END * self.tol)
                                && runs_the_other_arc(&pc.curve, feet, old, old_ivl))
                        })
                        .map(|pc| pc.curve.clone())
                })?;
                let sure = ps.certified();
                // A section the surfaces' seams cut into pieces that close into one loop (two
                // rings crossing in a plate, row PF4927): the piece through both ends is one
                // of the loop's two arcs between them, the run across the cuts the other.
                let other = match through {
                    Some(pc) if !closed && sure.len() > 1 => {
                        self.other_arc_nearer(sure, &pc.curve, [p0, p1], old.point(old_ivl.mid()))?
                    }
                    _ => None,
                };
                let found = if let Some((joint, dev)) = other {
                    if let (Some(sampled), Some(dev)) = (self.sampled.as_mut(), dev) {
                        sampled.edges.insert(e, dev);
                    }
                    Some(joint)
                } else if let Some(pc) = through {
                    if let (Some(sampled), Curve::Nurbs(n)) = (self.sampled.as_mut(), &pc.curve)
                        && let Some(&(_, dev)) =
                            sampled.curves.iter().find(|(c, _)| Arc::ptr_eq(c, n))
                    {
                        sampled.edges.insert(e, dev);
                    }
                    Some(pc.curve.clone())
                } else if let Some((joint, dev)) = self.across_joint(sure, [p0, p1]) {
                    if let (Some(sampled), Some(dev)) = (self.sampled.as_mut(), dev) {
                        sampled.edges.insert(e, dev);
                    }
                    Some(joint)
                } else if let Some((pc, k, miss, end)) = self.saddle_ended(e, sure, [p0, p1])? {
                    cut = Some((k, end));
                    // The miss is the end's, recorded on the vertex it misses (the pin raises
                    // a vertex for a vertex-edge gap); the curve, a traced section on both
                    // surfaces, keeps its own trace's record (research 98, ruling (i)).
                    let v = if k == 0 { v0 } else { v1 };
                    if let Some(sampled) = self.sampled.as_mut() {
                        // its trace's record: the sampled or decided one, else the certified
                        // crossing's certificate (`Sampled::proved`, row PF4296)
                        if let Curve::Nurbs(n) = &pc.curve
                            && let Some(&(_, dev)) = sampled
                                .curves
                                .iter()
                                .chain(&sampled.proved)
                                .find(|(c, _)| Arc::ptr_eq(c, n))
                        {
                            sampled.edges.insert(e, dev);
                        }
                        sampled.saddle.insert(e, (v, miss));
                    }
                    Some(pc.curve.clone())
                } else {
                    None
                };
                let Some(curve) = found else {
                    if closed && only_points {
                        return Err(ReplaceRefusal::ClosesBand { faces }.into());
                    }
                    if let Some(refused) = ps.loose(e) {
                        return Err(refused);
                    }
                    return Err(gap(faces).into());
                };
                // A tangent meet's piece is its edge's curve as a crossing's is: its vertices
                // were placed by a crossing where one was found (`vertex`).
                (curve, true)
            }
        };
        match cut {
            Some((0, end)) => p0 = end,
            Some((_, end)) => p1 = end,
            None => {}
        }
        // Decide before inversion so a reversed section is inverted only once.
        if closed
            && may_turn
            && let Some(same) = self.runs_round_cylinder(&faces, old, &curve)
        {
            if !same {
                curve = curve.reversed();
            }
            may_turn = false;
        }
        let mut t0 = self
            .feet
            .invert(&curve, p0, None, self.budget, self.stop)?
            .foot()
            .at;
        if may_turn {
            let old_dir = old.jet::<1>(old_ivl.min(), Approach::Above).d[0];
            let mut dir = curve.jet::<1>(t0, Approach::Above).d[0];
            let mut cos = dir.dot(old_dir) / (dir.length() * old_dir.length());
            // A closed circle or ellipse runs the same way round as the old one where it turns
            // the same way about its centre, read at each one's own start: wherever its start
            // now lies round it, and however far it moved (#32203: a bore's wall moved past
            // its radius puts the old start's foot on the far side of the new rim, where its
            // run is the other way).
            let round = if closed {
                circulation(old, old_ivl.min(), &curve, t0)
            } else {
                None
            };
            // A closed edge of another curve may start at another place round its curve than
            // it did (its face's seam put back at the period's start): its runs are compared
            // where the old one started.
            if round.is_none() && closed && cos < STARTS_ALIKE {
                let t = self
                    .feet
                    .invert(
                        &curve,
                        old.point(old_ivl.min()),
                        None,
                        self.budget,
                        self.stop,
                    )?
                    .foot()
                    .at;
                dir = curve.jet::<1>(t, Approach::Above).d[0];
                cos = dir.dot(old_dir) / (dir.length() * old_dir.length());
            }
            // An open edge between two faces that cross there keeps its side of them: its run
            // against `nA × nB` (the faces' new normals, oriented as the old ones) is the old
            // run's against the old normals' cross. This holds however far the edge turns as
            // its faces move (a lens's edge near its event turns past square to its old start,
            // PF2011), where comparing the runs alone does not.
            let by_faces = if closed {
                None
            } else {
                self.run_against_faces(&faces, (old.point(old_ivl.min()), old_dir), (p0, dir))?
            };
            let turn = if let Some(same) = by_faces.or(round) {
                !same
            } else if closed || cos.abs() > SQUARE || !cos.is_finite() {
                dir.dot(old_dir) < 0.0
            } else {
                // Square to the old run (a tangent meet's circle leaves its vertex across
                // where the old edge ran): the run that keeps the old edge's side.
                let mid = old.point(old_ivl.mid());
                let reversed = curve.reversed();
                match curve.domain().period() {
                    Some(per) => {
                        let fwd = arc_mid(
                            &curve,
                            (p0, p1),
                            per,
                            &mut self.feet,
                            self.budget,
                            self.stop,
                        )?;
                        let back = arc_mid(
                            &reversed,
                            (p0, p1),
                            per,
                            &mut self.feet,
                            self.budget,
                            self.stop,
                        )?;
                        back.distance(mid) < fwd.distance(mid)
                    }
                    None => {
                        self.feet
                            .invert(&curve, p1, None, self.budget, self.stop)?
                            .foot()
                            .at
                            < t0
                    }
                }
            };
            if turn {
                curve = curve.reversed();
                t0 = self
                    .feet
                    .invert(&curve, p0, None, self.budget, self.stop)?
                    .foot()
                    .at;
            }
        }
        let period = curve.domain().period();
        if closed && period.is_none() {
            // A traced section that closes on the vertex, both its ends there, is one turn
            // as it is: its whole interval. A section the surfaces' seams cut short is not
            // (the shell's seam step turns them clear first, research 80 `SE1b`).
            return match curve.domain() {
                ParamDomain::Bounded(whole)
                    if [whole.min(), whole.max()]
                        .iter()
                        .all(|&t| curve.point(t).distance(p0) <= self.tol) =>
                {
                    Ok((curve, whole))
                }
                _ => Err(ReplaceUnsupported::ClosedTraced { edge: e }.into()),
            };
        }
        let t1 = match period {
            Some(per) if closed => t0 + per,
            Some(per) => {
                let mut t1 = self
                    .feet
                    .invert(&curve, p1, None, self.budget, self.stop)?
                    .foot()
                    .at;
                while t1 <= t0 {
                    t1 += per;
                }
                while t1 > t0 + per {
                    t1 -= per;
                }
                t1
            }
            None => {
                let t1 = self
                    .feet
                    .invert(&curve, p1, None, self.budget, self.stop)?
                    .foot()
                    .at;
                // A curve closed on a point with no period (a spoke run on round a continued
                // neighbour, `delete::run_on`, which set its direction; a traced section, its
                // direction decided above): an end at the closure is read at either end of the
                // domain (PF1236; scx-offset `a_half_torus_keeps_a_periodic_seam...`).
                let (start, mut end) = across_closure(&curve, t0, t1, self.tol);
                t0 = start;
                // An edge whose faces' new surfaces crossed over it, its end vertex's cut
                // before its start vertex's along the run kept: it runs the other way
                // ([`Work::inverts`], the pin's `trim_points_inverted` and
                // `replace_edge_curves_oriented` with `inverted`). Read only where the gap
                // would not close otherwise.
                if end < t0
                    && may_turn
                    && closure(&curve, self.tol).is_none()
                    && self.inverted(&faces, [v0, v1])
                {
                    curve = curve.reversed();
                    t0 = self
                        .feet
                        .invert(&curve, p0, None, self.budget, self.stop)?
                        .foot()
                        .at;
                    end = self
                        .feet
                        .invert(&curve, p1, None, self.budget, self.stop)?
                        .foot()
                        .at;
                }
                // An open edge whose run goes on round a traced section's closure point, its
                // own arc across where the section starts (a pin's side moved in across a
                // ball, the section of the two closing on itself, row PF4887): no interval
                // of this curve gives it, only of the curve started again inside the other
                // arc (the pin's `trim_extended_edge_ends` `across_seam` and
                // `restarted_curves`, #29694). Where it cannot be started again, the gap
                // stands as before.
                if end < t0
                    && !closed
                    && let Some(d) = closure(&curve, self.tol)
                    && let Some(again) = restarted(&curve, 0.5 * (end + t0), self.tol)
                {
                    curve = again;
                    end += d.length();
                }
                end
            }
        };
        // An edge whose ends meet or cross has flipped: the gap does not close. Its ends
        // meet where they are one place, within the zone (the distance within which two
        // places are one; the Full check's vertex coincidence, `VerticesWithinCoincidence`),
        // not the section tolerance: an edge from one to two zones long has two ends, and
        // refusing it dropped an open shell's cavity column that wide (row PF3361). A straight
        // edge's span is the distance of its ends, so it is compared exactly (row PF3449), by
        // the predicate scx-check's `DegenerateEdge` uses: an edge the zone long to the last bit
        // is built where the check finds it a real edge and refused where it finds it
        // degenerate. Another curve's ends are compared as places: an arc's span is not where
        // its ends meet (an arc of most of a turn has ends one place apart and a span of its
        // diameter, `t_offset_inputs::lenses_on_a_torus_rim_shell_as_the_pin`).
        let zone = self.res.zone().mm();
        let ivl = match Extent1d::new(t0, t1) {
            Some(ivl) if t1 > t0 => ivl,
            _ => return Err(gap(faces).into()),
        };
        let met = match curve.as_line().and_then(|_| curve.exact_span(&ivl)) {
            Some(span) => span.within(zone),
            None => p0.distance(p1) <= zone,
        };
        if !closed && met {
            return Err(gap(faces).into());
        }
        Ok((curve, ivl))
    }
}

/// The domain ends of `c` when they meet within `tol` and the domain is no period: a curve
/// closed on a point (a NURBS circle traced whole), where that point has two parameters.
pub(crate) fn closure(c: &Curve, tol: f64) -> Option<Extent1d> {
    match c.domain() {
        ParamDomain::Bounded(d) if c.point(d.min()).distance(c.point(d.max())) <= tol => Some(d),
        _ => None,
    }
}

/// How many section tolerances apart the end of one piece of a section and an end of another
/// may be and still be one place (the pin's `10.0 * this_approx_tol_3d` in
/// `goes_on_at_both_ends`).
const OTHER_PIECE_END: f64 = 10.0;

/// Whether each end of `curve`, one of the pieces `all` a section was found in, is an end of
/// another of them too, within `near` (the pin's `goes_on_at_both_ends`,
/// `offset_geometry_creation.rs`, #33543). A curve with no ends (a period) or a section of one
/// piece does not.
fn goes_on_at_both_ends(all: &[IntersectionCurve], curve: &Curve, near: f64) -> bool {
    let ends = |c: &Curve| match c.domain() {
        ParamDomain::Bounded(d) => Some([c.point(d.min()), c.point(d.max())]),
        _ => None,
    };
    let Some(mine) = ends(curve) else {
        return false;
    };
    all.len() >= 2
        && mine.iter().all(|&p| {
            all.iter()
                .filter(|pc| pc.curve != *curve)
                .filter_map(|pc| ends(&pc.curve))
                .any(|q| q.iter().any(|&q| q.distance(p) <= near))
        })
}

/// Whether the piece of `curve` between `feet`, the feet of an open edge's start and end
/// vertices, is the other of the two arcs they bound: going from the first to the second it
/// leaves the one and reaches the other against the old edge `old` over `old_ivl`, unless it
/// runs against the old edge in its middle too (trim points that passed one another, the
/// pin's `trim_points_inverted`, which is not meant here). The pin's `runs_the_other_arc`
/// (`offset_geometry_creation.rs`, #33543), on scx's edge, which runs along its own curve.
fn runs_the_other_arc(curve: &Curve, feet: [f64; 2], old: &Curve, old_ivl: &Extent1d) -> bool {
    let forward = feet[0] < feet[1];
    for (i, t) in feet.into_iter().enumerate() {
        let (at, side) = if i == 0 {
            (old_ivl.min(), Approach::Above)
        } else {
            (old_ivl.max(), Approach::Below)
        };
        let base = old.jet::<1>(at, side).d[0];
        let from_left = (i == 0) != forward;
        let tangent = curve
            .jet::<1>(
                t,
                if from_left {
                    Approach::Below
                } else {
                    Approach::Above
                },
            )
            .d[0];
        if (tangent.dot(base) >= 0.0) == forward {
            return false;
        }
    }
    // the pin's `trim_points_inverted`: the run against the old edge at their middles
    if feet[0] == feet[1] {
        return true;
    }
    let base = old.jet::<1>(old_ivl.mid(), Approach::Above).d[0];
    let mid = curve.jet::<1>(0.5 * (feet[0] + feet[1]), Approach::Above).d[0];
    (feet[1] - feet[0]) * mid.dot(base) >= 0.0
}

/// NURBS curve `c`, closed on a point ([`closure`] within `gap`), started again at `start`
/// inside its domain: its piece from `start` to the domain's end, then its piece from the
/// domain's start to `start`, joined where the curve closes, on the domain `[start, start +
/// L]` (`L` the domain's length), so a parameter after `start` stays and one before it is
/// `L` on. The pin's `restarted_curves` (`offset_geometry_creation.rs`, #29694), which
/// joins the trimmed pieces the same way and takes no curve whose joined interval is not
/// that one. `None` for another curve, a `start` not strictly inside the domain, or a
/// piece that does not trim or join.
pub(crate) fn restarted(c: &Curve, start: f64, gap: f64) -> Option<Curve> {
    let (Curve::Nurbs(n), ParamDomain::Bounded(d)) = (c, c.domain()) else {
        return None;
    };
    if !(d.min() < start && start < d.max()) {
        return None;
    }
    let after = n.trimmed(Extent1d::new(start, d.max())?).ok()?;
    let before = n.trimmed(Extent1d::new(d.min(), start)?).ok()?;
    let joined = after.joined(&before, gap).ok()?;
    let got = joined.domain();
    // the pin's `EFF_ZERO * (1 + max_dimension)` of the curve's interval
    let same = scx_num::math::EFF_ZERO * (1.0 + d.max_dimension());
    ((got.min() - start).abs() <= same && (got.max() - (start + d.length())).abs() <= same)
        .then(|| Curve::Nurbs(Arc::new(joined)))
}

/// The run of `c` from `t0` on to `t1`, read across [`closure`]: where `t1` does not come after
/// `t0` and the curve closes on a point, a start at that point is taken at the domain's low end
/// and an end there at its high end, so a foot that landed on the other end does not turn the
/// run into the rest of the curve or into none. Otherwise the parameters as given.
pub(crate) fn across_closure(c: &Curve, t0: f64, t1: f64, tol: f64) -> (f64, f64) {
    let Some(d) = closure(c, tol).filter(|_| t1 <= t0) else {
        return (t0, t1);
    };
    let shut = c.point(d.min());
    let at = |t: f64| c.point(t).distance(shut) <= tol;
    (
        if at(t0) { d.min() } else { t0 },
        if at(t1) { d.max() } else { t1 },
    )
}

/// The run of `c` between `a` and `b`, the feet of a run's two ends, that holds `m`, the foot
/// of a point inside it, read across [`closure`]: where `m` is not between them and the curve
/// closes on a point, the end at that point is taken at the domain's other end; where the
/// curve is periodic (a circle, an ellipse), the run on from the higher to the lower a period
/// on, which holds `m` (a foot that lands at the period's start, 0 for 2 pi, otherwise turns
/// the run into the rest of the turn). Otherwise the run from the lower to the higher.
pub(crate) fn run_holding(c: &Curve, a: f64, b: f64, m: f64, tol: f64) -> (f64, f64) {
    let (lo, hi) = (a.min(b), a.max(b));
    if let Some(per) = c.domain().period()
        && (m < lo || m > hi)
    {
        return if m > hi {
            (hi, lo + per)
        } else {
            (hi - per, lo)
        };
    }
    let Some(d) = closure(c, tol).filter(|_| m < lo || m > hi) else {
        return (lo, hi);
    };
    let shut = c.point(d.min());
    let at = |t: f64| c.point(t).distance(shut) <= tol;
    if m > hi && at(lo) {
        (hi, d.max())
    } else if m < lo && at(hi) {
        (d.min(), lo)
    } else {
        (lo, hi)
    }
}

/// The share of the approximation tolerance a traced section is asked for. The field path
/// places its chords' sag within half of what it is asked, and its bound on the NURBS side
/// is a few times the sag (a Bezier top's came to 2x the ask): asked the whole tolerance it
/// certified 1e-5 against a bar of 5e-6, asked a quarter it is within the bar.
const TRACE_ASK: f64 = 0.25;

/// The points a face's side is read at ([`faces_alike`]): its vertices, then its edges'
/// middles. A vertex at a collapsed edge is a pole of the face's surface, and of the surface
/// that replaces it: a normal read there is `S_u x S_v` with one partial at rounding size, so
/// its direction is noise and may point either way (shell-review-1 F1: a revolved nose whose
/// offset pole stands a cut's gap off the axis). Such a vertex is skipped. A face whose every
/// vertex is a pole (one face revolved from the axis back to it, row PF3015) is decided at
/// its edges' middles. A middle is made only where no point before it decided.
pub(crate) fn side_points(face: Face<'_>) -> impl Iterator<Item = Point3> + '_ {
    let collapsed = |e: &EdgeShape| matches!(e, EdgeShape::Collapsed);
    let corners = face
        .uses()
        .filter(move |u| {
            !collapsed(&u.edge().geometry().shape) && !collapsed(&u.prev().edge().geometry().shape)
        })
        .map(|u| u.start().point());
    let middles = face
        .uses()
        .filter_map(|u| match &u.edge().geometry().shape {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        });
    corners.chain(middles)
}

/// Below this cosine the old and new normals, or an edge's old and new runs, are taken as
/// square to each other.
/// Whether surface `new`, a face's new surface, faces the way its old surface `old` does:
/// `Some(true)` the same way, `Some(false)` against, `None` where neither sense follows the
/// face. A sphere's or torus's side is its own: its normal points away from its centre or its
/// tube's for one sense and toward it for the other, wherever the new one stands, so the
/// senses are compared (sampling a vertex would not do: one far from a moved ring foots on its
/// inner side). Any other pair is read at the first of the face's points `points` (its
/// vertices, then any others the caller adds) where both have a normal: alike or against by
/// more than [`SQUARE`], else `None` (the new surface stands square to the old one there, or
/// no point has both normals). The replacement turns the new surface by it
/// (`Work::orient`), and the seam step reads the new surface's material side by it
/// ([`crate::seams`]).
pub(crate) fn faces_alike(
    old: &Surface,
    new: &Surface,
    points: impl IntoIterator<Item = Point3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, LocalError> {
    match (old, new) {
        (Surface::Sphere(a), Surface::Sphere(b)) => return Ok(Some(a.sense() == b.sense())),
        (Surface::Torus(a), Surface::Torus(b)) => return Ok(Some(a.sense() == b.sense())),
        _ => {}
    }
    for p in points {
        let (io, inew) = (
            old.invert(p, None, None, budget, stop)?,
            new.invert(p, None, None, budget, stop)?,
        );
        let (fo, fn_) = (io.foot(), inew.foot());
        let (uo, un) = (fo.at, fn_.at);
        let (Some(no), Some(nn)) = (old.normal(uo, SIDES), new.normal(un, SIDES)) else {
            continue;
        };
        // a foot on an end of a surface's domain that the point stands off, not along the
        // normal there, is no foot along its normal: the normal says nothing of the side `p`
        // stands on (row PF4403: SolidCraft's 4d2be973f976, a barrel shelled inward, its
        // offset's margins running on past the rims and turning back, nearer the old rim's
        // vertex than the offset itself). A vertex on a patch's corner is on the surface
        if [(old, fo, no), (new, fn_, nn)]
            .iter()
            .any(|(s, f, n)| on_end(s, f.at) && off_normal(p, f.point, *n))
        {
            continue;
        }
        let d = no.as_vec().dot(nn.as_vec());
        if d > SQUARE {
            return Ok(Some(true));
        }
        if d < -SQUARE {
            return Ok(Some(false));
        }
        break;
    }
    Ok(None)
}

pub(crate) const SQUARE: f64 = 1.0e-3;

/// Whether `p` stands off `foot` other than along the unit normal `n` there.
fn off_normal(p: Point3, foot: Point3, n: scx_num::math::UnitVec3) -> bool {
    let off = p - foot;
    let d = off.length();
    d > 0.0 && n.as_vec().dot(off).abs() < (1.0 - SQUARE) * d
}

/// Whether `uv` lies on an end of `s`'s domain, in either direction that has one.
fn on_end(s: &Surface, uv: Point2) -> bool {
    let d = s.domain();
    let at = |p: ParamDomain, x: f64| match p {
        ParamDomain::Bounded(e) => x <= e.min() || x >= e.max(),
        ParamDomain::AtLeast { from, .. } => x <= from,
        ParamDomain::AtMost { to, .. } => x >= to,
        _ => false,
    };
    at(d.u, uv.x) || at(d.v, uv.y)
}

/// Above this cosine a closed edge's old and new runs at their starts are the same way round.
const STARTS_ALIKE: f64 = 0.9;

/// Whether the closed circle or ellipse `new` turns about its centre the way `old` does,
/// each read at its parameter `at_old` / `at_new`: the cross of the radius and the run,
/// which every point of a circle or an ellipse gives alike. `None` for another curve, or
/// where either cross vanishes or the two are near square.
fn circulation(old: &Curve, at_old: f64, new: &Curve, at_new: f64) -> Option<bool> {
    let centre = |c: &Curve| match c {
        Curve::Circle(x) => Some(x.frame().origin()),
        Curve::Ellipse(x) => Some(x.frame().origin()),
        _ => None,
    };
    let turn =
        |c: &Curve, t: f64, o: Point3| (c.point(t) - o).cross(c.jet::<1>(t, Approach::Above).d[0]);
    let (a, b) = (
        turn(old, at_old, centre(old)?),
        turn(new, at_new, centre(new)?),
    );
    // Planes near square to each other say nothing of the way round.
    let cos = a.dot(b) / (a.length() * b.length());
    (cos.is_finite() && cos.abs() > SQUARE).then_some(cos > 0.0)
}

/// How a curve meets a surface at a hit.
type HitContact = scx_surface::Contact;

const fn is_procedural(s: &Surface) -> bool {
    matches!(s, Surface::Procedural(_))
}

/// The middle of the run of periodic `c` from `p0` on to `p1`, within one period.
fn arc_mid(
    c: &Curve,
    (p0, p1): (Point3, Point3),
    per: f64,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, LocalError> {
    let t0 = feet.invert(c, p0, None, budget, stop)?.foot().at;
    let mut t1 = feet.invert(c, p1, None, budget, stop)?.foot().at;
    while t1 <= t0 {
        t1 += per;
    }
    while t1 > t0 + per {
        t1 -= per;
    }
    Ok(c.point(0.5 * (t0 + t1)))
}

/// The pole of net `new` on the side that is the pole at `p` (within `tol`) of net `old`:
/// `None` where either side is no point, or where two sides of `old` are at `p`.
fn net_pole(old: &Surface, new: &Surface, p: Point3, tol: f64) -> Option<Point3> {
    let at = |s: &Surface, side: Boundary| {
        let Surface::Nurbs(n) = s else { return None };
        let d = n.domain();
        s.collapsed_side(side).then(|| {
            s.point(match side {
                Boundary::UMin | Boundary::VMin => d.min(),
                Boundary::UMax => Point2::new(d.x_max(), d.y_min()),
                Boundary::VMax => Point2::new(d.x_min(), d.y_max()),
            })
        })
    };
    let mut sides = Boundary::ALL
        .into_iter()
        .filter(|&side| at(old, side).is_some_and(|q| q.distance(p) <= tol));
    let side = sides.next()?;
    sides.next().is_none().then(|| at(new, side))?
}

pub(crate) fn absent(entity: Entity) -> LocalError {
    LocalDefect::Absent(Absent { entity }).into()
}

fn gap(faces: Vec<FaceId>) -> ReplaceRefusal {
    ReplaceRefusal::GapDoesNotClose { faces }
}

/// The sphere face among `faces` where they are one sphere and one cylinder whose axis line
/// holds the sphere's centre within `tol` (the pin's `sphere_beside_cylinder`, solidcore#3480,
/// which asks it exactly of the new supports; an offset keeps both the centre and the axis
/// line, so the old ones answer alike); `None` for any other set.
fn sphere_beside_cylinder(body: &Brep, faces: &BTreeSet<FaceId>, tol: f64) -> Option<FaceId> {
    let (mut sphere, mut axis, mut more) = (None, None, false);
    for &f in faces {
        match body.face(f)?.surface() {
            Surface::Sphere(s) => {
                more |= sphere.is_some();
                sphere = Some((f, s.frame().origin()));
            }
            Surface::Cylinder(c) => {
                more |= axis.is_some();
                axis = Some(*c.frame());
            }
            _ => {}
        }
    }
    let ((face, centre), axis) = (sphere?, axis?);
    let off = centre - axis.origin();
    (!more && off.cross(axis.z().as_vec()).length() <= tol).then_some(face)
}

/// The piece whose curve passes nearest `p`.
fn nearest_piece(
    ps: &[IntersectionCurve],
    p: Point3,
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Curve> {
    nearest_piece_toward(ps, p, (&[], 0.0), feet, budget, stop)
}

/// The piece whose curve passes nearest `p`; pieces as near `p` as each other (within `tol`)
/// told apart by their nearness to each of `prefer` in turn, as [`Work::hit_contact`] tells
/// hits apart (row PF4827), so the pick never rests on the pieces' order.
fn nearest_piece_toward(
    ps: &[IntersectionCurve],
    p: Point3,
    (prefer, tol): (&[Point3], f64),
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Curve> {
    fn nearest<'a>(tied: &[(f64, &'a Curve)]) -> Option<(f64, &'a Curve)> {
        tied.iter().copied().min_by(|a, b| a.0.total_cmp(&b.0))
    }
    let mut dist = |c: &Curve, q: Point3| {
        feet.invert(c, q, None, budget, stop)
            .ok()
            .map(|i| i.foot().distance)
    };
    let mut tied: Vec<(f64, &Curve)> = ps
        .iter()
        .filter_map(|pc| Some((dist(&pc.curve, p)?, &pc.curve)))
        .collect();
    let mut best = nearest(&tied)?;
    for &q in prefer {
        if tied.len() < 2 {
            break;
        }
        let near = best.0;
        tied.retain(|&(d, _)| d <= near + tol);
        tied = tied
            .into_iter()
            .filter_map(|(_, c)| Some((dist(c, q)?, c)))
            .collect();
        best = nearest(&tied)?;
    }
    Some(best.1.clone())
}

/// A direction's working range over feet from `lo` to `hi`, grown by `m`.
pub(crate) fn range(d: ParamDomain, lo: f64, hi: f64, m: f64) -> Option<Extent1d> {
    match d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(from, (hi + m).max(from + m)),
        ParamDomain::AtMost { to, .. } => Extent1d::new((lo - m).min(to - m), to),
        ParamDomain::Unbounded => Extent1d::new(lo - m, hi + m),
    }
}

/// How far `t` lies outside `[lo, hi]`, taken round `period` where the parameter repeats (the
/// nearest turn of `t` to the interval).
fn overrun(t: f64, (lo, hi): (f64, f64), period: Option<f64>) -> f64 {
    let past = |t: f64| (lo - t).max(t - hi).max(0.0);
    match period {
        Some(p) if p > 0.0 => {
            let t = lo + (t - lo).rem_euclid(p);
            past(t).min(past(t - p))
        }
        _ => past(t),
    }
}

/// Whether edge `e` of `body` is collapsed to a point (a pole).
fn is_collapsed(body: &Brep, e: EdgeId) -> Result<bool, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    Ok(matches!(edge.geometry().shape, EdgeShape::Collapsed))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod piece_tie_tests {
    use super::*;

    fn ruling(x: f64) -> IntersectionCurve {
        let line = Line::new(Point3::new(x, 4.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        IntersectionCurve::new(
            Curve::Line(line),
            Extent1d::new(0.0, 10.0).unwrap(),
            analytic::Contact::Transversal,
        )
    }

    fn picked(ps: &[IntersectionCurve], prefer: &[Point3]) -> f64 {
        let got = nearest_piece_toward(
            ps,
            Point3::new(20.0, 5.0, 0.0),
            (prefer, 2.0e-5),
            &mut Feet::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        got.point(0.0).x
    }

    /// Row PF4827: the wall `y = 5` moved in to `y = 4` across the half cylinder r 5 about
    /// `x = 20` it was tangent to meets the cylinder in the rulings `x = 17` and `x = 23`, as
    /// near the old edge as each other; the piece on the round's side (`prefer`, the round's
    /// corners' mean) is picked, whichever order the pieces come in. With nothing to prefer
    /// the nearest is the first, as before.
    #[test]
    fn two_pieces_as_near_the_old_point_go_to_the_rounds_side_in_either_order() {
        let round = [Point3::new(22.5, 0.0, 5.0)];
        for ps in [[ruling(17.0), ruling(23.0)], [ruling(23.0), ruling(17.0)]] {
            assert_eq!(picked(&ps, &round), 23.0);
        }
        assert_eq!(picked(&[ruling(17.0), ruling(23.0)], &[]), 17.0);
        // a piece nearer the old point wins outright, wherever the round lies
        assert_eq!(picked(&[ruling(19.0), ruling(23.0)], &round), 19.0);
    }
}

#[cfg(test)]
mod node_run_tests {
    use super::*;

    /// Row PF2491: a vertex inside the ball about a crossing node takes its distance from the
    /// node plus the ball's radius and the crossing's whole bound; one outside takes nothing.
    #[test]
    fn a_vertex_inside_a_node_ball_covers_the_node_run() {
        let run = NodeRun {
            at: Point3::new(1.0, 2.0, 3.0),
            radius: 2.2e-5,
            bound: 3.2e-5,
        };
        let Some(r) = run.reach(Point3::new(1.0 + 4.5e-7, 2.0, 3.0)) else {
            panic!("inside the ball")
        };
        let want = 4.5e-7 + 2.2e-5 + 3.2e-5;
        assert!((r - want).abs() <= 1e-15, "{r:e}");
        assert_eq!(run.reach(Point3::new(1.0 + 3e-5, 2.0, 3.0)), None);
    }
}

#[cfg(test)]
mod reach_extent_tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;

    /// Cartesian planes can face either way and their origins need not lie
    /// inside the point box. Compare to the individual feet bit for bit.
    #[test]
    fn the_cartesian_work_margin_keeps_the_farthest_foot() {
        let points = [
            Point3::new(-3.1, 0.1, 11.6),
            Point3::new(4.2, 12.9, -3.2),
            Point3::new(-0.2, 9.0, 0.25),
        ];
        let bounds = Extent3d::hull(points).unwrap();
        let plane = |z, x| {
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(Point3::new(7.7, -1.6, 8.3), z, x).unwrap(),
            ))
        };
        let planes = [
            plane(Vec3::X, -Vec3::Z),
            plane(-Vec3::Y, Vec3::X),
            plane(Vec3::Z, Vec3::Y),
        ];
        let mut budget = Budget::new(0);
        let mut want = 0.0_f64;
        for (i, s) in planes.iter().enumerate() {
            for p in points {
                let inv = s.invert(p, None, None, &mut budget, &Stop::new()).unwrap();
                want = want.max(inv.foot().distance);
            }
            assert_eq!(axial_far(planes.iter().take(i + 1), bounds), Some(want));
        }
        let tilted = plane(Vec3::Z, Vec3::new(1.0, 1.0, 0.0));
        assert_eq!(axial_far([&tilted].into_iter(), bounds), None);
        // With the origin far away the in-plane residual can dominate.
        let far = Surface::Plane(scx_surface::Plane::new(
            Frame::new(Point3::new(1e17, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        ));
        assert_eq!(axial_far([&far].into_iter(), bounds), None);
    }

    /// A farthest foot on a group of cylinders, including points on the
    /// axes and a tilted cylinder. Reversing the visit order changes which
    /// bounds can prune a foot, never the answer.
    #[test]
    fn the_cylinders_keep_the_same_farthest_foot_in_either_order() {
        let mut points = Vec::new();
        let mut walls = Vec::new();
        for i in 0..50 {
            let at = Point3::new(f64::from(i % 10), f64::from(i / 10), -1.0);
            let z = if i == 17 {
                Vec3::new(0.2, 0.3, 1.0)
            } else {
                Vec3::Z
            };
            let f = Frame::new(at, z, Vec3::X).unwrap();
            let c = scx_surface::Cylinder::new(f, Length::from_mm(0.3), Sense::Reversed).unwrap();
            walls.push(Surface::Cylinder(c));
            points.extend([at, at + Vec3::new(-0.2, 0.1, 2.0)]);
        }
        let mut want = 0.0_f64;
        let mut budget = Budget::new(0);
        for &p in &points {
            for s in &walls {
                let f = s.invert(p, None, None, &mut budget, &Stop::new()).unwrap();
                want = want.max(f.foot().distance);
            }
        }
        assert_eq!(cylinder_far(walls.iter(), &points), Some(want));
        assert_eq!(cylinder_far(walls.iter().rev(), &points), Some(want));
    }

    /// Row PF4379: a face the caller gives a margin has its section sought over its box grown
    /// by that margin (the pin's surfaces meet over their faces' domains extended by their
    /// margins), not over the work box (the body's box grown by its diagonal, and grown again
    /// by the work box's diagonal); a face given none keeps the work box's.
    #[test]
    fn a_face_given_a_margin_is_met_over_its_box_grown_by_it() {
        let doc = Document::default();
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let side = Length::from_mm(10.0);
        let body = scx_make::block(&frame, [side; 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let res = doc.resolution();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (f, s) = body
            .faces()
            .find_map(|f| {
                matches!(f.surface(), Surface::Plane(_)).then(|| (f.id(), f.surface().clone()))
            })
            .unwrap();
        let m = 2.0;
        let mut work = Work {
            body: &body,
            new: BTreeMap::new(),
            res,
            tol: res.xsect().mm(),
            budget: &mut budget,
            stop: &stop,
            calls: 0,
            carry: None,
            given: BTreeMap::new(),
            images: BTreeMap::new(),
            wide: BTreeMap::new(),
            no_wide: false,
            owed: Vec::new(),
            feet: Feet::default(),
            sampled: None,
            fits: BTreeMap::new(),
            definitions: Vec::new(),
            reaches: BTreeMap::from([(f, m)]),
            proposed: None,
            noded: Vec::new(),
            node_runs: Vec::new(),
            held: crate::delete::Held::WORLD,
            open: BTreeSet::new(),
            inverts: false,
            cut: BTreeSet::new(),
            distances: crate::delete::Distances::Automatic,
        };
        let corners = work.work_box(&BTreeSet::new()).unwrap();
        let grown = work.face_extent(f, &s, &corners).unwrap();
        // the face's 10 mm sides, its box's resolution and the margin on each side
        for w in [grown.x_interval().length(), grown.y_interval().length()] {
            assert!(w >= 10.0 + 2.0 * m && w <= 10.0 + 2.0 * m + 1e-3, "{w}");
        }
        work.reaches.clear();
        let whole = work.face_extent(f, &s, &corners).unwrap();
        assert_eq!(whole, work.extent(&s, &corners).unwrap());
        assert!(whole.x_interval().length() > 50.0, "{whole:?}");
    }
}
