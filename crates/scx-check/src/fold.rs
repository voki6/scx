// Written for solidcorex. Apache-2.0.
//! A NURBS face that folds over itself (rows `PF3003`, `PF6936`, `PF7027`, `PF7199`): [`run`] lists each
//! face whose surface lies over itself inside its trims as [`Finding::FaceFolds`].
//!
//! The pin has no counterpart: it accepts a planar spline face that folds (its plane edit
//! builds one, the dart of row `PF2987`'s review), and no test of `AssertValid` sees it. A
//! face's region must be one sheet; a fold covers part of it twice.
//!
//! **The faces asked.** Every face on a [`Surface::Nurbs`], or on a surface whose points are a
//! net's exactly (a blend's, `PF7199`), with clamped knots and positive weights, whatever its
//! trims: a net may fold outside its face (`PF2850`), and the part cut away does not count. Of an
//! edit, the faces it changed alone ([`crate::check_edit`]); a blend's face it left as it was is
//! listed as owed, unasked, as one whose search is left open is.
//!
//! **The test**, for a net within a slab thinner than the body's zone, is
//! [`NurbsSurface::planar_fold`]. On a nonplanar net, [`separated`] first tries
//! sufficient bounds for ruling out the same local fold. Otherwise ask
//! [`NurbsSurface::curved_fold`] for one disc wider
//! than the zone proved covered by two sheets of opposite orientation, joined inside the trims.
//! A curved face is clean where the search of its folds ended with none: that is no proof of
//! none, and two parts of a face that cross each other are not looked for. A fold that turns back by less is no fold here, as
//! points closer than the zone are one point. A face on a stored net the search cannot settle is
//! [`Undecided::FaceFolds`].
//!
//! **A blend's face left open** is owed, not undecided, in every proof mode
//! ([`Owed::BlendFaceFold`], listed in `Findings::unchecked`): a round cut along a crease keeps a
//! face whose net turns back just past its trim, and the search ends at its limit there. A
//! proved fold of it is a finding as any other's.
//!
//! The work charged is each net's size, and the search's own as it goes: one that would pass the
//! check's budget ends there.
//!
//! [`NurbsSurface::curved_fold`]: scx_nurbs_surface::NurbsSurface::curved_fold
//! [`NurbsSurface::planar_fold`]: scx_nurbs_surface::NurbsSurface::planar_fold

mod patches;
mod sweep;
pub(crate) use patches::boundary as boundary_normals;

use scx_brep::{Brep, Entity, Face, FaceId, UvSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Owed;
use scx_nurbs_surface::{CurvedFold, NurbsSurfaceError, PlanarFold, TrimSide};
use scx_surface::Surface;

use crate::error::CheckError;
use crate::findings::{Finding, Undecided};

/// The faces proved to fold, those not settled, and the blends' faces not settled.
#[derive(Default)]
pub(crate) struct Folds {
    pub(crate) list: Vec<Finding>,
    pub(crate) undecided: Vec<Undecided>,
    pub(crate) unchecked: Vec<(Entity, Owed)>,
}

/// The faces of `body` that fold over themselves, of those in `only` (in id order) or, for
/// `None`, of all. A blend's face outside `only` is not searched and owes its answer
/// ([`Owed::BlendFaceFold`]): the base's check may have left it open, and nothing in the body
/// says so.
pub(crate) fn run(
    body: &Brep,
    only: Option<&[FaceId]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Folds, CheckError> {
    let zone = body.resolution().zone().mm();
    let exhausted = |e: Exhausted| CheckError::Exhausted { limit: e.limit };
    let mut out = Folds::default();
    let asked = |f: &Face<'_>| only.is_none_or(|o| o.binary_search(&f.id()).is_ok());
    for face in body.faces() {
        let (net, blend) = match face.surface() {
            Surface::Nurbs(net) => (net.as_ref(), false),
            Surface::Procedural(p) => match p.exact_net() {
                Some(net) => (net, true),
                None => continue,
            },
            _ => continue,
        };
        if !asked(&face) {
            if blend {
                out.unchecked
                    .push((Entity::Face(face.id()), Owed::BlendFaceFold));
            }
            continue;
        }
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(net.points().points().len() as u64)
            .map_err(exhausted)?;
        let mut cells = face.cell_sides();
        let mut side = |cell| match cells.side_of(cell) {
            Some(UvSide::Inside) => TrimSide::Inside,
            Some(UvSide::Outside) => TrimSide::Outside,
            Some(UvSide::Near) | None => TrimSide::Near,
        };

        let found = match net.planar_fold(zone, &mut side, stop, budget) {
            Ok(PlanarFold::NotPlanar) => {
                if separated(face, net, zone, budget, stop)? {
                    Ok(CurvedFold::NotFound)
                } else {
                    net.curved_fold(zone, &mut side, stop, budget)
                }
            }
            Ok(PlanarFold::Unfolded) => Ok(CurvedFold::NotFound),
            Ok(PlanarFold::Folds(at)) => Ok(CurvedFold::Folds(at)),
            Ok(PlanarFold::Undecided) => Ok(CurvedFold::Undecided),
            Err(e) => Err(e),
        };
        let face = face.id();
        match found {
            Ok(CurvedFold::NotAsked | CurvedFold::NotFound) => {}
            Ok(CurvedFold::Folds(at)) => out.list.push(Finding::FaceFolds { face, at }),
            Err(NurbsSurfaceError::Exhausted(e)) => return Err(exhausted(e)),
            Err(NurbsSurfaceError::Stopped(_)) => return Err(CheckError::Cancelled),
            // sampled: a blend's face the search leaves open passes, owed
            Ok(CurvedFold::Undecided) | Err(_) if blend => {
                out.unchecked
                    .push((Entity::Face(face), Owed::BlendFaceFold));
            }
            Ok(CurvedFold::Undecided) | Err(_) => {
                out.undecided.push(Undecided::FaceFolds { face });
            }
        }
    }
    Ok(out)
}

/// A sufficient normal bound on the current trim or the whole support.
/// Keep the established trimmed search for any inconclusive probe. Use
/// a private allowance to leave room for that search even when an
/// attempted batch would overdraw the proof's allowance.
fn separated(
    face: Face<'_>,
    net: &scx_nurbs_surface::NurbsSurface<3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    const WORK: u64 = 1 << 16;
    if budget.remaining() < 2 * WORK {
        return Ok(false);
    }
    let mut probe = Budget::new(WORK);
    let pass = patches::candidate(face)
        .and_then(|c| c.certified(zone, &mut probe, stop))
        .or_else(|| patches::narrow(net, zone, &mut probe, stop))
        .or_else(|| sweep::prove(net, &mut probe, stop))
        .or_else(|| sweep::refine(net, &mut probe, stop, zone));
    budget.record(probe.used().min(WORK));
    stop.check().map_err(|_| CheckError::Cancelled)?;
    Ok(pass.is_some() && probe.used() <= WORK)
}
