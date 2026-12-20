// Written for solidcorex. Apache-2.0.
//! `sweep` (research 75 MK7b): a profile carried along a [`Path`] by its laws, the twist,
//! end scale and orientation of a [`Shape`] or one or two guide [`Rails`], in closed form
//! (SolidCraft's `SweepControl` and `controlled_stations`, the pin's `sweep::stations`).
//!
//! **A placement** is the affine map that carries a point `q` of the profile, drawn at the
//! path's start, to `at + m (q - from)` at a station ([`Placement::place`]), `from` the
//! path's start and `m` a linear map by its columns. Without rails, `at` is the station's
//! point of the path; with rails, it is where the map takes the path's start.
//!
//! **The shape laws**, `u` the fraction of the path's arc length run and `n` the profile's
//! normal turned to point the way the path leaves it:
//! - `twist` turns the profile about `n` by `twist u`, right-handed;
//! - `end_scale` scales it about the path by `1 + (end_scale - 1) u`, square to `n` only:
//!   a point's part along `n` is kept (the pin's `controlled_stations`; a profile square to
//!   the path has none). A profile tilted from the start under a twist or an end scale
//!   ([`tilted_by_laws`], PF3565, PF5849) is turned and sized about the start's tangent
//!   `t0` in place of `n`, keeping its lean;
//! - then the orientation turns it: [`Orientation::Perpendicular`] by the path's
//!   rotation-minimising frame ([`frames`]); [`Orientation::Parallel`] not at all (the
//!   profile only moves), the path crossing its plane by more than the least angle asked;
//!   [`Orientation::Direction`] by the frame `[t, r, t x r]`, `r` the unit part of the
//!   direction square to the tangent `t`, carried from the start's;
//! - at a [`Stop::Corner`] the map is the mitre's: the frame's half turn, stretched by
//!   [`Corner::stretch`](crate::Corner::stretch) along `to - from` (not for a parallel
//!   profile, which is not turned).
//!
//! **Rails.** The station's plane, square to the path, is met by each rail, walked on from
//! the station before's crossing ([`RailGuide::place`], the pin's walk). One rail: the profile turns about the path to follow the line from
//! the path to the rail, and is sized by that line's length against the start's. Two: it
//! moves with the first rail, turns with the line between them and is sized by their
//! distance. [`RailFit::Scale`] sizes it evenly, [`RailFit::Stretch`] only across. Rails set
//! the orientation, twist and scale themselves, so [`PathFrame`] holds a [`Shape`] or rails,
//! never both, and at most two rails by type.
//!
//! **The skin's stations.** [`fractions`] is SolidCraft's convention for the skin through
//! the stations, carried over and not derived: a station per degree of the tangent's turn
//! plus the twist (corners included), at least a rail's control points less one, between
//! [`MIN_SKIN_STATIONS`] and [`MAX_SKIN_STATIONS`], evenly in arc length, with every joint
//! of the path included exactly; a helix whose stations so lie further apart than
//! [`helix_step`] of its own turn has its stations made again evenly over it
//! ([`cover_helices`], PF5848: a coil whose tangent barely turns still turns about its
//! axis). Nothing bounds a skin's distance from the law surface
//! between them; the walls on step 5's procedural sweep kind replace the count with one the
//! kind's own bound sets.
//!
//! **The walls.** [`sweep`] builds the plain sweep ([`Shape::PLAIN`]) along lines and arcs
//! by kind, mitred at corners ([`walls`]). A profile by shape laws (any orientation, a
//! twist, an end scale) along a smooth open path of lines and arcs has its walls on the
//! procedural path sweep (`along`): one face per profile segment over the whole path, its
//! net within the resolution's tolerance of the law, two planar caps; the orientation's
//! limits (the least crossing, the least sine) are read over every piece in closed form,
//! not only at the stations (PF1044). Rails, or a helix piece, along a smooth open path take
//! the skin ([`skin`], PF1044, the pin's `sweep_controlled`): the loft through the profile
//! placed at every station, Sampled (`Owed::PathSkin`), after the same placement, limit and
//! centre-of-curvature checks. Any other frame (shape laws or rails through a corner or round
//! a closed path) it checks and places at every station the skin would use, then answers
//! [`Unsupported::NeedsKind`] with [`Needed::ProceduralSweep`] (those are built by
//! `scx_paths::sweep_point_path`'s skin, chosen up front by [`has_walls`], as SolidCraft's
//! `cornered_controlled` composes them). A profile kept upright ([`Orientation::Direction`])
//! along a path lying square to its direction (lines across it, arcs about it) is the
//! perpendicular sweep, and takes its routes (`upright_square`, the pin's
//! `segments_square_to`). A helix piece in a path with a corner or a closed path, or under an
//! oblique plain profile, is refused by name ([`Unsupported::HelixPiece`]).

mod along;
mod bent;
mod bridges;
mod clear;
mod cornered;
mod merged;
pub(crate) use cornered::stitched_face;
mod gap;
mod in_plane;
mod placed;
mod started;
pub use placed::{
    Beside, carry_back, collapsed_wall, facing_on, facing_on_chain, re_origin, re_origin_chain,
    square_chain,
};
mod ends;
pub(crate) mod rail;
pub mod skin;
mod walls;

pub use bridges::{sweep_path, sweep_path_reaching};
pub use clear::{Sections, Spread, Stretches};
pub use rail::{Rail, RailFault};
pub use walls::{CornerFaces, SweepFaces};

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use core::fmt;
use scx_brep::op::Cx;

use scx_brep::Document;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region};

use crate::Made;
use crate::error::{JoinedRoute, MakeError, Refusal, Unsupported};
use crate::frames::{Corner, MAX_TURNS, Path, Piece, Rotation, Station, Stop, frames, one_turn};
use crate::revolve::Wall;
use scx_brep::FaceId;

/// The fewest stations [`fractions`] gives (SolidCraft's).
pub const MIN_SKIN_STATIONS: usize = 16;
/// The most stations [`fractions`] gives (SolidCraft's).
pub const MAX_SKIN_STATIONS: usize = 2048;

/// How the profile turns as it follows the path.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Orientation {
    /// Square to the path, carried by its rotation-minimising frame.
    Perpendicular,
    /// As drawn: the profile only moves along the path.
    Parallel {
        /// The least angle (radians, in `[0, pi / 2)`) the path's tangent must make with the
        /// profile's plane at every station, the caller's limit (SolidCraft's is 5 degrees).
        /// At 0, only a path that does not cross the plane is refused.
        least_crossing: f64,
    },
    /// Square to the path, its turn about the path fixed by `along`'s part square to the
    /// tangent.
    Direction {
        /// The direction.
        along: UnitVec3,
        /// The least sine (in `[0, 1)`) of the angle between the tangent and `along` at
        /// every station, the caller's limit (SolidCraft's is `1e-3`). At 0, only a path
        /// running along the direction is refused.
        least_sine: f64,
    },
}

/// The shape laws of a sweep without rails.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shape {
    /// How the profile turns.
    pub orientation: Orientation,
    /// The twist over the path (radians, finite, at most [`MAX_TURNS`] turns either way).
    pub twist: f64,
    /// The profile's scale at the path's end (finite, positive).
    pub end_scale: f64,
}

impl Shape {
    /// The plain sweep: perpendicular, no twist, scale 1.
    pub const PLAIN: Self = Self {
        orientation: Orientation::Perpendicular,
        twist: 0.0,
        end_scale: 1.0,
    };
}

/// One or two guide rails.
#[derive(Debug, Clone, PartialEq)]
pub enum Rails {
    /// One rail: the profile follows the line from the path to it.
    One(Rail),
    /// Two rails: the profile spans them, moving with the first.
    Two(Rail, Rail),
}

impl Rails {
    fn iter(&self) -> impl Iterator<Item = &Rail> {
        let (a, b) = match self {
            Self::One(a) => (a, None),
            Self::Two(a, b) => (a, Some(b)),
        };
        core::iter::once(a).chain(b)
    }
}

/// How guide rails size the profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RailFit {
    /// Evenly, by the distance across.
    Scale,
    /// Only across to the rail (between the rails).
    Stretch,
}

/// How a sweep places its profile along the path: by shape laws or by rails.
#[derive(Debug, Clone, PartialEq)]
pub enum PathFrame {
    /// Orientation, twist and end scale.
    Shaped(Shape),
    /// Guide rails, which set the orientation, twist and scale themselves.
    Railed {
        /// The rails.
        rails: Rails,
        /// How they size the profile.
        fit: RailFit,
    },
}

impl PathFrame {
    /// Whether the frame varies the profile along the path or turns it to a direction: rails,
    /// a twist, an end scale other than 1, or [`Orientation::Direction`] (SolidCraft's
    /// `controlled` in `sweep_sheet_with`). An open sweep by such a frame runs along one smooth
    /// run only ([`sweep_open`], [`Unsupported::OpenFrameAtCorner`]).
    #[must_use]
    pub fn controlled(&self) -> bool {
        match self {
            Self::Railed { .. } => true,
            Self::Shaped(shape) => {
                shape.twist != 0.0
                    || shape.end_scale != 1.0
                    || matches!(shape.orientation, Orientation::Direction { .. })
            }
        }
    }
}

/// Where a station places the profile (module docs): `q` goes to `at + m (q - from)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placement {
    /// The path's start, where the profile is drawn.
    pub from: Point3,
    /// Where `from` goes.
    pub at: Point3,
    /// The linear map, by its columns (the images of the axes).
    pub m: [Vec3; 3],
}

impl Placement {
    /// `m v`.
    #[must_use]
    pub fn apply(&self, v: Vec3) -> Vec3 {
        apply(&self.m, v)
    }

    /// Where the profile's point `q` goes.
    #[must_use]
    pub fn place(&self, q: Point3) -> Point3 {
        self.at + self.apply(q - self.from)
    }
}

/// A surface kind a construction needs that this build does not have.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Needed {
    /// Step 5's procedural sweep surface: a profile curve carried by placements.
    ProceduralSweep,
}

impl Needed {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::ProceduralSweep => "procedural_sweep",
        }
    }
}

/// Why a sweep's laws do not place the profile.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LawFault {
    /// A twist not finite or past [`MAX_TURNS`] turns (radians).
    Twist(f64),
    /// An end scale not finite and positive.
    EndScale(f64),
    /// A parallel profile's least crossing angle outside `[0, pi / 2)`.
    LeastCrossing(f64),
    /// A direction orientation's least sine outside `[0, 1)`.
    LeastSine(f64),
    /// The path crosses a parallel profile's plane at no more than the least angle asked.
    Crossing {
        /// Where.
        stop: Stop,
    },
    /// The path runs along the orientation's direction, within the least sine asked.
    AlongDirection {
        /// Where.
        stop: Stop,
    },
    /// A rail does not guide a station.
    Rail {
        /// The rail: 0 or 1.
        rail: usize,
        /// Where.
        stop: Stop,
        /// What is wrong.
        fault: RailFault,
    },
    /// A rail on the path, or two rails at one point, across a station (within the
    /// resolution): the profile would shrink to nothing.
    RailsMeet {
        /// Where.
        stop: Stop,
    },
    /// The plain sweep's path runs in the profile's own plane all the way (within the
    /// zone), the profile off the path: carried along it, the profile stays in that plane
    /// and sweeps no volume (PF5046, the pin adapter's `in_path_plane_check`, #29057). A
    /// profile the path starts in is [`LawFault::Crossing`], as the pin's `turning_check`
    /// answers it first.
    InPathPlane,
}

impl LawFault {
    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Twist(_) => "twist",
            Self::EndScale(_) => "end_scale",
            Self::LeastCrossing(_) => "least_crossing",
            Self::LeastSine(_) => "least_sine",
            Self::Crossing { .. } => "crossing",
            Self::AlongDirection { .. } => "along_direction",
            Self::Rail { .. } => "rail",
            Self::RailsMeet { .. } => "rails_meet",
            Self::InPathPlane => "in_path_plane",
        }
    }
}

impl fmt::Display for LawFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Twist(t) => write!(
                f,
                "the twist {t} rad is not finite and at most {MAX_TURNS} turns"
            ),
            Self::EndScale(s) => write!(f, "the end scale {s} is not finite and positive"),
            Self::LeastCrossing(a) => {
                write!(f, "the least crossing angle {a} rad is outside [0, pi / 2)")
            }
            Self::LeastSine(s) => write!(f, "the least sine {s} is outside [0, 1)"),
            Self::Crossing { stop } => write!(
                f,
                "the path crosses the parallel profile's plane by no more than the least angle at {stop}"
            ),
            Self::AlongDirection { stop } => {
                write!(
                    f,
                    "the path runs along the orientation's direction at {stop}"
                )
            }
            Self::Rail { rail, stop, fault } => {
                write!(f, "rail {rail} {} at {stop}", fault.says())
            }
            Self::RailsMeet { stop } => write!(
                f,
                "a rail meets the path, or the two rails meet, at {stop}: the profile shrinks to nothing"
            ),
            Self::InPathPlane => write!(
                f,
                "the path runs in the profile's own plane, the profile off the path: carried along it, the profile stays in that plane and sweeps no volume"
            ),
        }
    }
}

fn refused(fault: LawFault) -> MakeError {
    MakeError::Refused(Refusal::Law(fault))
}

/// `m v` for a map by its columns.
pub(crate) fn apply(m: &[Vec3; 3], v: Vec3) -> Vec3 {
    let [a, b, c] = *m;
    a * v.x + b * v.y + c * v.z
}

const AXES: [Vec3; 3] = [Vec3::X, Vec3::Y, Vec3::Z];

/// Checks the values of `frame` that no station is needed for, `tiny` the resolution.
fn check(frame: &PathFrame, tiny: f64) -> Result<(), MakeError> {
    match frame {
        PathFrame::Shaped(shape) => {
            let twist = shape.twist;
            if !(twist.is_finite() && twist.abs() <= MAX_TURNS * TAU) {
                return Err(refused(LawFault::Twist(twist)));
            }
            let scale = shape.end_scale;
            if !(scale.is_finite() && scale > 0.0) {
                return Err(refused(LawFault::EndScale(scale)));
            }
            match shape.orientation {
                Orientation::Perpendicular => {}
                Orientation::Parallel { least_crossing } => {
                    if !(0.0..FRAC_PI_2).contains(&least_crossing) {
                        return Err(refused(LawFault::LeastCrossing(least_crossing)));
                    }
                }
                Orientation::Direction { least_sine, .. } => {
                    if !(0.0..1.0).contains(&least_sine) {
                        return Err(refused(LawFault::LeastSine(least_sine)));
                    }
                }
            }
        }
        PathFrame::Railed { rails, .. } => check_rails(rails, tiny)?,
    }
    Ok(())
}

/// Checks each rail's shape, `tiny` the resolution.
fn check_rails(rails: &Rails, tiny: f64) -> Result<(), MakeError> {
    for (rail, r) in rails.iter().enumerate() {
        r.check(tiny).map_err(|fault| {
            refused(LawFault::Rail {
                rail,
                stop: Stop::At(0.0),
                fault,
            })
        })?;
    }
    Ok(())
}

/// The placements of a profile whose plane's normal is `normal`, swept along `path` by
/// `frame`, at `stops` in order (module docs).
///
/// # Errors
///
/// - [`Refusal::Path`] for a fraction outside `[0, 1]` or a corner the path does not have.
/// - [`Refusal::Law`] for a twist, end scale or least angle or sine out of range, a parallel
///   profile the path does not cross by the least angle, a path along the orientation's
///   direction, a rail not a finite line, arc or clamped NURBS curve, a rail not crossing a
///   station's plane exactly once (short of it, touching it, crossing it twice, lying in it,
///   too near to tell), or rails meeting each other or the path.
/// - [`Unsupported::RailsAtCorner`] for rails along a path with a corner.
pub fn placements(
    path: &Path,
    normal: UnitVec3,
    frame: &PathFrame,
    stops: &[Stop],
    doc: &Document,
) -> Result<Vec<Placement>, MakeError> {
    let tiny = doc.resolution().zone().mm();
    check(frame, tiny)?;
    let [first] = *frames(path, &[Stop::At(0.0)])?.as_slice() else {
        return Err(MakeError::Refused(Refusal::Path(
            crate::frames::FrameError::Pieces(0),
        )));
    };
    match frame {
        PathFrame::Shaped(shape) => stops
            .iter()
            .map(|&stop| shaped(path, normal, shape, first.at, first.tangent, stop))
            .collect(),
        PathFrame::Railed { rails, fit } => railed(path, rails, *fit, first.at, stops, tiny),
    }
}

/// One station's placement by the shape laws.
fn shaped(
    path: &Path,
    normal: UnitVec3,
    shape: &Shape,
    s0: Point3,
    t0: UnitVec3,
    stop: Stop,
) -> Result<Placement, MakeError> {
    let station = frames(path, &[stop])?;
    let Some(st) = station.first() else {
        return Err(MakeError::Refused(Refusal::Path(
            crate::frames::FrameError::Pieces(0),
        )));
    };
    let corner = match stop {
        Stop::Corner(j) => path.corners().nth(j).copied(),
        _ => None,
    };
    let u = match (stop, corner) {
        (_, Some(c)) => c.fraction,
        (Stop::At(u), None) => u,
        _ => 0.0,
    };
    law(st, corner, normal, shape, (s0, t0), (stop, u))
}

/// The placement of a profile whose plane's normal is `normal` at `station`, a fraction `u`
/// of the path's arc length from its start `start` (its point and unit tangent), by `shape`
/// (module docs): for a path whose stations are not [`frames`]' closed forms (a free-form
/// path, its rotation-minimising frame integrated by the caller). No corner.
///
/// # Errors
///
/// [`Refusal::Law`] for a twist, end scale or least angle or sine out of range, a parallel
/// profile the path does not cross by the least angle, or a path along the orientation's
/// direction (named at [`Stop::At`] `u`).
pub fn placement_at(
    station: &Station,
    normal: UnitVec3,
    shape: &Shape,
    start: (Point3, UnitVec3),
    u: f64,
) -> Result<Placement, MakeError> {
    check(&PathFrame::Shaped(*shape), 0.0)?;
    law(station, None, normal, shape, start, (Stop::At(u), u))
}

/// The placement of a profile whose plane's normal is `normal` at the mitre of `corner`, a
/// fraction `u` of the path's arc length from its start `start` (its point and unit tangent),
/// by `shape`: [`placement_at`] for the corner's station (its tangent the bisector, its
/// turn the arriving frame's turned half the corner, as [`frames`] gives at a
/// [`Stop::Corner`]), the section stretched onto the mitre plane by [`Corner::stretch`] as the
/// exact sweep's is (for a parallel profile, which does not turn, the section placed there).
///
/// # Errors
///
/// As [`placement_at`].
pub fn placement_at_corner(
    station: &Station,
    corner: &Corner,
    normal: UnitVec3,
    shape: &Shape,
    start: (Point3, UnitVec3),
    u: f64,
) -> Result<Placement, MakeError> {
    check(&PathFrame::Shaped(*shape), 0.0)?;
    law(
        station,
        Some(*corner),
        normal,
        shape,
        start,
        (Stop::At(u), u),
    )
}

/// The farthest a point of `profile`'s outer loop is from its plane's origin: the reach a
/// sweep's joints are read smooth for ([`is_smooth_joint`](crate::is_smooth_joint)).
#[must_use]
pub fn profile_reach(profile: &Region) -> f64 {
    walls::farthest(profile.outer().segments())
}

/// The farthest a point of the chain `chain` is from its plane's origin: [`profile_reach`]
/// for an open sweep's chain ([`sweep_open`]).
#[must_use]
pub fn chain_reach(chain: &Polycurve) -> f64 {
    walls::farthest(chain.segments())
}

/// The least and the most `d . q` over the points `q` of `profile`'s outer loop (rounded
/// outward), `d` a direction in its plane, in its own coordinates (PF4865): its extent along
/// `d`, as [`profile_reach`] is its reach about the origin.
#[must_use]
pub fn profile_extent_along(profile: &Region, d: Vec2) -> (f64, f64) {
    walls::extent_along(profile.outer().segments(), d)
}

/// [`profile_extent_along`] for an open sweep's chain ([`chain_reach`]).
#[must_use]
pub fn chain_extent_along(chain: &Polycurve, d: Vec2) -> (f64, f64) {
    walls::extent_along(chain.segments(), d)
}

/// The shape laws at a station (module docs), `corner` the path's corner there if any.
fn law(
    st: &Station,
    corner: Option<Corner>,
    normal: UnitVec3,
    shape: &Shape,
    (s0, t0): (Point3, UnitVec3),
    (stop, u): (Stop, f64),
) -> Result<Placement, MakeError> {
    let facing = if normal.dot(*t0) < 0.0 {
        -normal
    } else {
        normal
    };
    // The twist and the scale act about the path where it leaves the profile, its start
    // tangent, whatever plane the profile was drawn in (PF3565, SolidCraft's
    // `controlled_stations`, solidcraft#12337): for a profile square to the start (within the
    // tangents' tolerance) that is its normal, read as before, as it is with no twist or
    // scale to act; a parallel profile keeps its plane, so it turns about its normal.
    let parallel = matches!(shape.orientation, Orientation::Parallel { .. });
    let acts = shape.twist != 0.0 || shape.end_scale != 1.0;
    let tilted = (facing.as_vec() - t0.as_vec()).length() > crate::frames::G1_TANGENTS;
    let axis = if !parallel && acts && tilted {
        t0
    } else {
        facing
    };
    let t = st.tangent;
    let turn: [Vec3; 3] = match shape.orientation {
        Orientation::Perpendicular => st.turn.0,
        Orientation::Parallel { least_crossing } => {
            // the angle between the tangent and the plane is asin(t . axis)
            if t.dot(*axis) <= fmath::sin(least_crossing) {
                return Err(refused(LawFault::Crossing { stop }));
            }
            Rotation::IDENTITY.0
        }
        Orientation::Direction { along, least_sine } => {
            let frame_at = |t: UnitVec3| -> Option<[Vec3; 3]> {
                let across = along.as_vec() - t.as_vec() * t.dot(*along);
                if across.length() <= least_sine {
                    return None;
                }
                let r = across.normalized()?;
                Some([t.as_vec(), r.as_vec(), t.cross(*r)])
            };
            let along_fault = || refused(LawFault::AlongDirection { stop });
            let f0 = frame_at(t0).ok_or_else(along_fault)?;
            let fi = frame_at(t).ok_or_else(along_fault)?;
            // fi f0^T
            AXES.map(|e| apply(&fi, Vec3::new(f0[0].dot(e), f0[1].dot(e), f0[2].dot(e))))
        }
    };
    let (sin, cos) = fmath::sin_cos(shape.twist * u);
    let scale = 1.0 + (shape.end_scale - 1.0) * u;
    let n = axis.as_vec();
    let shape_of = |v: Vec3| {
        let along = n * v.dot(n);
        let r = (v - along) * scale;
        along + r * cos + n.cross(r) * sin
    };
    let mut m = AXES.map(|e| apply(&turn, shape_of(e)));
    if let (Some(c), false) = (corner, parallel)
        && let Some(b) = (c.to.as_vec() - c.from.as_vec()).normalized()
    {
        let b = b.as_vec();
        for col in &mut m {
            *col += b * ((c.stretch - 1.0) * col.dot(b));
        }
    }
    Ok(Placement {
        from: s0,
        at: st.at,
        m,
    })
}

/// Whether the laws of `shape` carry a profile drawn in the plane of unit normal `normal`
/// tilted from the path's start tangent `t0` (unit), keeping its lean (PF3565, PF5849; the
/// pin's `controlled_stations`, solidcraft#12337): the plane past [`G1_TANGENTS`] from
/// square to the start, facing either way, yet crossing the path (`|n . t0|` past its
/// rounding, `gamma(8)`; a plane holding the tangent sweeps nothing and stays
/// `Refusal::Placement`), turned or sized by a finite twist or a positive end scale, and
/// not parallel (a parallel profile keeps its plane whatever its tilt). The twist turns
/// and the scale sizes it about `t0`, as at the stations ([`placement_at`]).
///
/// [`G1_TANGENTS`]: crate::frames::G1_TANGENTS
#[must_use]
pub fn tilted_by_laws(normal: Vec3, t0: Vec3, shape: &Shape) -> bool {
    let c = normal.dot(t0);
    let facing = if c < 0.0 { -normal } else { normal };
    let (twist, end) = (shape.twist, shape.end_scale);
    (facing - t0).length() > crate::frames::G1_TANGENTS
        && c.abs() > scx_num::certified::gamma(8)
        && (twist != 0.0 || end != 1.0)
        && twist.is_finite()
        && end.is_finite()
        && end > 0.0
        && !matches!(shape.orientation, Orientation::Parallel { .. })
}

/// A bound on how fast a frame kept upright to a direction spins about the path's tangent
/// past the rotation-minimising frame, `|r' . b| = |a . T| |T' . b| / beta <= most kappa /
/// sqrt(1 - most^2)` ([`law_lean`]): `most` a bound on `|a . T|` over the path (the cosine
/// of the least angle between the tangent and the direction), `kappa` one on its curvature.
/// Zero where the path does not bend; infinite (refused by [`law_lean`]) where the bound
/// does not keep the tangent off the direction or is not a number.
#[must_use]
pub fn frame_spin(most: f64, kappa: f64) -> f64 {
    if kappa == 0.0 {
        return 0.0;
    }
    let beta2 = 1.0 - most * most;
    if !(beta2 > 0.0 && kappa.is_finite() && most.is_finite()) {
        return f64::INFINITY;
    }
    most.abs() * kappa / beta2.sqrt()
}

/// How far a profile tilted from the path's start leans under a twist or an end scale
/// ([`tilted_by_laws`]; PF3565, PF5849), decided from the laws before any wall: the factor
/// by which its reach `r` from the path's start counts against the path's bend. `normal`
/// is its plane's unit normal, `t0` the start's unit tangent, `length` the path's length.
///
/// The laws carry the profile's point `p` (taken from the path's start, at most `r` from
/// it) to `C(s) + F(s) M(s) p`: `F` the rotation-minimising frame from the start's, `M = R
/// S` the twist `R`, a turn by `theta(s)` about `t0`, after the scale `S`, by `k(s)` square
/// to `t0` and none along it. Both laws are linear in arc length, so `theta' = twist / L`,
/// `k' = (end_scale - 1) / L` and `k` lies between 1 and the end scale. The walls fold
/// where the Jacobian of that map in `(s, p)` changes sign. With `c = |n . t0|`, `sigma =
/// |n x t0|`, `n_perp` the part of `n` square to `t0` and `w = k^2 c t0 + k n_perp` (`M
/// e_u x M e_v = det(M) M^-T n = R w`), the Jacobian is
///
/// `k^2 c` + `(M' p) . R w` + `(Omega x M p) . R w`,
///
/// the first term the tangent's own (`R` keeps `t0`); the second the twist's `theta' k (t0
/// x S p) . n_perp` plus the scale's `k' k p_perp . n_perp`, at most `sigma r (k^2
/// |theta'| + k |k'|)` in size; the third the frame's turn (`Omega` its rate in the start's
/// axes, `|Omega| = kappa`), at most `kappa max(k, 1) r |w|`. Divided by `k^2`, the walls
/// cross every section one way wherever
///
/// `kappa r W(k) < m(k)`, `m(k) = c - sigma r (|theta'| + |k'| / k)`, `W(k) = max(k, 1)
/// sqrt(k^2 c^2 + sigma^2) / k`.
///
/// `m` is least at the least `k` and `W` greatest at an end of `k`'s range, so the walls
/// do not fold where `m` at the least scale is positive, and the bend rule holds for the
/// reach times `W`'s greatest over `m`'s least: the lean. For a square profile that is the
/// end scale, as the square sweep reads it. On a straight path (`kappa = 0`) the bound is
/// the law's own, so a twisted bar leaning 30 degrees folds within a few turns over a few
/// times its width: the bound is sufficient, not necessary (`r` bounds `|p_perp|` and the
/// twist's and scale's terms at once), so it refuses a little early. The pin's
/// `controlled_stations` carries such a profile without a test and folds the walls.
///
/// A frame kept upright to a direction `a` (`Orientation::Direction`) is not the
/// rotation-minimising one: it spins about the tangent `T` at `r' . b = -(a . T)(T' . b) /
/// beta` (`beta = |T x a|`, `r` the upright, `b = T x r`) past it, even along a plane arc
/// (t2 zzHE). That spin turns the profile about the tangent as a twist does, so it is
/// charged with the twist's rate: `spin`, a bound on `|a . T| kappa / beta` over the path
/// ([`frame_spin`]), adds to `|theta'|` in `m`. Zero for the other frames.
///
/// # Errors
///
/// [`Refusal::Law`] [`LawFault::Crossing`] where `m` at the least scale is not positive,
/// at the first fraction of the path where `m(k)` is not.
pub fn law_lean(
    normal: Vec3,
    t0: Vec3,
    shape: &Shape,
    r: f64,
    length: f64,
    spin: f64,
) -> Result<f64, MakeError> {
    let c = normal.dot(t0).abs();
    let sigma = normal.cross(t0).length();
    let (twist, end) = (shape.twist, shape.end_scale);
    let (turn, grow) = (twist.abs() / length + spin, (end - 1.0).abs() / length);
    let (least, most) = (end.min(1.0), end.max(1.0));
    let margin = |k: f64| c - sigma * r * (turn + grow / k);
    let low = margin(least);
    if low.is_nan() || low <= 0.0 {
        // the first fraction where `m(k)` is not positive: at the start when the twist's
        // term alone is not, else where `k` falls to `sigma r |k'| / (c - sigma r theta')`
        let spare = c - sigma * r * turn;
        let at = if spare > 0.0 && end < 1.0 {
            ((1.0 - sigma * r * grow / spare) / (1.0 - end)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        return Err(MakeError::Refused(Refusal::Law(LawFault::Crossing {
            stop: Stop::At(at),
        })));
    }
    let wide = fmath::hypot(most * c, sigma).max(fmath::hypot(c, sigma / least));
    Ok(wide / low)
}

/// The map that turns `along` (unit) onto `along_to`, `across` (unit, square to `along`) onto
/// `across_to` sized by `k`, and the third way to follow, sized by `k` or kept (SolidCraft's
/// `rail_frame`).
pub(crate) fn rail_map(
    along: Vec3,
    across: Vec3,
    along_to: Vec3,
    across_to: Vec3,
    k: f64,
    fit: RailFit,
) -> [Vec3; 3] {
    let k_other = match fit {
        RailFit::Scale => k,
        RailFit::Stretch => 1.0,
    };
    let (w0, w1) = (along.cross(across), along_to.cross(across_to));
    AXES.map(|v| {
        along_to * v.dot(along) + across_to * (k * v.dot(across)) + w1 * (k_other * v.dot(w0))
    })
}

/// The placements by guide rails (module docs).
fn railed(
    path: &Path,
    rails: &Rails,
    fit: RailFit,
    s0: Point3,
    stops: &[Stop],
    tiny: f64,
) -> Result<Vec<Placement>, MakeError> {
    if path.corners().next().is_some() {
        return Err(MakeError::Unsupported(Unsupported::RailsAtCorner));
    }
    let station = |stop: Stop| -> Result<Station, MakeError> {
        frames(path, &[stop])?
            .first()
            .copied()
            .ok_or(MakeError::Refused(Refusal::Path(
                crate::frames::FrameError::Pieces(0),
            )))
    };
    let first = station(Stop::At(0.0))?;
    let guide = RailGuide::new(rails, fit, (s0, first.tangent), tiny)?;
    // the stops in order along the path, each rail walked on from the stop before's crossing
    let mut from = guide.start();
    stops
        .iter()
        .map(|&stop| {
            let st = station(stop)?;
            let (placed, next) = guide.place((st.at, st.tangent), stop, from)?;
            from = next;
            Ok(placed)
        })
        .collect()
}

/// Where each guide rail was crossed at a station, in the rail's own parameter: a walk along
/// the path finds each station's crossing at or after the station before's
/// ([`RailGuide::place`]; the pin's walk).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailsAt([Option<rail::Walked>; 2]);

/// Guide rails read from a path's start (module docs): where they place the profile at a
/// station square to the path, for a path whose stations are not [`frames`]' closed forms
/// (a free-form path, its points and tangents the caller's) as for one that is.
#[derive(Debug, Clone, Copy)]
pub struct RailGuide<'a> {
    rails: &'a Rails,
    fit: RailFit,
    tiny: f64,
    /// The path's start, where the profile is drawn.
    s0: Point3,
    /// The start's tangent.
    t0: UnitVec3,
    /// The anchor at the start.
    a0: Point3,
    /// The line across at the start, and its direction.
    d0: Vec3,
    u0: UnitVec3,
    /// The rails' crossings at the start.
    at0: RailsAt,
}

impl<'a> RailGuide<'a> {
    /// The rails' guide from the path's `start` (its point and unit tangent), `tiny` the
    /// resolution.
    ///
    /// # Errors
    ///
    /// [`Refusal::Law`]: a rail of no shape, a rail not crossing the start's plane exactly
    /// once, or rails meeting each other or the path there.
    pub fn new(
        rails: &'a Rails,
        fit: RailFit,
        start: (Point3, UnitVec3),
        tiny: f64,
    ) -> Result<Self, MakeError> {
        check_rails(rails, tiny)?;
        let stop = Stop::At(0.0);
        let (a0, d0, at0) = across(rails, start, tiny, stop, RailsAt([None; 2]))?;
        let u0 = match d0.normalized() {
            Some(u) if d0.length() > tiny => u,
            _ => return Err(refused(LawFault::RailsMeet { stop })),
        };
        Ok(Self {
            rails,
            fit,
            tiny,
            s0: start.0,
            t0: start.1,
            a0,
            d0,
            u0,
            at0,
        })
    }

    /// The rails' crossings at the path's start: where a walk along the path starts
    /// ([`place`](Self::place)).
    #[must_use]
    pub const fn start(&self) -> RailsAt {
        self.at0
    }

    /// How the rails size the profile.
    #[must_use]
    pub const fn fit(&self) -> RailFit {
        self.fit
    }

    /// The most control points of any of the rails (a skin through the stations has at
    /// least one station fewer, [`fractions`]).
    #[must_use]
    pub fn control_points(&self) -> usize {
        self.rails
            .iter()
            .map(Rail::control_points)
            .max()
            .unwrap_or(0)
    }

    /// The placement at the station at `at` (its point and unit tangent), `stop` naming it in
    /// a refusal, walking on from the crossings `from` at the station before (or
    /// [`start`](Self::start)), and the rails' crossings here for the station after. Stations
    /// are walked in order along the path, close enough that no rail crosses a station's plane
    /// twice between one and the next (`rail::crossing_after`).
    ///
    /// # Errors
    ///
    /// [`Refusal::Law`]: a rail not crossing the station's plane on from `from`, or rails
    /// meeting each other or the path there.
    pub fn place(
        &self,
        at: (Point3, UnitVec3),
        stop: Stop,
        from: RailsAt,
    ) -> Result<(Placement, RailsAt), MakeError> {
        let (anchor, d, here) = across(self.rails, at, self.tiny, stop, from)?;
        let ud = match d.normalized() {
            Some(u) if d.length() > self.tiny => u,
            _ => return Err(refused(LawFault::RailsMeet { stop })),
        };
        let k = d.length() / self.d0.length();
        let m = rail_map(
            self.t0.as_vec(),
            self.u0.as_vec(),
            at.1.as_vec(),
            ud.as_vec(),
            k,
            self.fit,
        );
        // the anchor's start lands on the anchor
        let placed = Placement {
            from: self.s0,
            at: anchor - apply(&m, self.a0 - self.s0),
            m,
        };
        Ok((placed, here))
    }
}

/// The anchor at the station through `at` (its point and unit tangent), and the line across
/// from it square to the tangent: to the one rail from the path, or from the first rail to the
/// second; each rail's crossing walked on from `from` (from the start, where the walk takes its
/// way, for none), and the crossings found.
fn across(
    rails: &Rails,
    (at, tangent): (Point3, UnitVec3),
    tiny: f64,
    stop: Stop,
    from: RailsAt,
) -> Result<(Point3, Vec3, RailsAt), MakeError> {
    let mut hits = Vec::with_capacity(2);
    let mut here = [None; 2];
    for (((rail, r), x), from) in rails.iter().enumerate().zip(&mut here).zip(from.0) {
        let (walked, hit) = match from {
            None => rail::crossing_start(r, at, tangent, tiny),
            Some(w) => rail::crossing_on(r, at, tangent, tiny, w),
        }
        .map_err(|fault| refused(LawFault::Rail { rail, stop, fault }))?;
        *x = Some(walked);
        hits.push(hit);
    }
    let (anchor, v) = match *hits.as_slice() {
        [r] => (at, r - at),
        [a, b, ..] => (a, b - a),
        [] => (at, Vec3::ZERO),
    };
    let t = tangent.as_vec();
    Ok((anchor, v - t * v.dot(t), RailsAt(here)))
}

/// Where a skin through the sweep's stations puts them, as fractions of the path's arc
/// length in increasing order (module docs; SolidCraft's convention).
///
/// # Errors
///
/// [`Refusal::Law`] for a twist or end scale out of range or a rail of no shape, as
/// [`placements`]; [`Refusal::HelixStations`] or [`Refusal::HelixPrecision`] for a helix its stations cannot cover
/// ([`cover_helices`]).
pub fn fractions(path: &Path, frame: &PathFrame, doc: &Document) -> Result<Vec<f64>, MakeError> {
    check(frame, doc.resolution().zone().mm())?;
    let twist = match frame {
        PathFrame::Shaped(s) => s.twist.abs(),
        PathFrame::Railed { .. } => 0.0,
    };
    let turn = twist + path.tangent_turn() + path.corners().map(|c| c.angle).sum::<f64>();
    let rail_points = match frame {
        PathFrame::Shaped(_) => 0,
        PathFrame::Railed { rails, .. } => {
            rails.iter().map(Rail::control_points).max().unwrap_or(0)
        }
    };
    let by_turn = (turn / (PI / 180.0)).ceil();
    let by_turn = if by_turn.is_finite() && by_turn >= 0.0 {
        by_turn as usize
    } else {
        MAX_SKIN_STATIONS
    };
    let n = by_turn
        .max(rail_points.saturating_sub(1))
        .clamp(MIN_SKIN_STATIONS, MAX_SKIN_STATIONS);
    let mut out: Vec<f64> = (0..=n).map(|j| j as f64 / n as f64).collect();
    out.extend(path.joints().skip(1).map(|(_, at, _)| at));
    out.sort_by(f64::total_cmp);
    out.dedup();
    // each helix covered by its own turns (PF5848), as `scx_paths`' skin covers its own
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, at, _)| (*p, at)).collect();
    let mut helices = Vec::new();
    for (i, &(piece, a)) in joints.iter().enumerate() {
        let Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } = piece
        else {
            continue;
        };
        let b = joints.get(i + 1).map_or(1.0, |&(_, b)| b);
        let d = start - centre;
        let radius = (d - axis.as_vec() * axis.as_vec().dot(d)).length();
        helices.push(HelixSpan {
            piece: i,
            at: [a, b],
            radius,
            angle,
        });
    }
    cover_helices(out, &helices, doc.resolution().zone().mm()).map_err(MakeError::Refused)
}

/// The step, in radians of its own turn, a skin through stations takes along a helix of
/// radius `radius` at the zone `zone` (PF5848): no more than an eighth of a turn, so every quarter turn's extreme lies between stations at
/// most `pi / 4` apart, and no more than the turn over which the cubic through the stations
/// leaves the circle the helix projects to by the zone, `(384 zone / (5 r))^(1/4)`: the
/// cubic spline interpolation bound `5 h^4 max |f''''| / 384` with `h = r step` and
/// `|f''''| = 1 / r^3` on that circle. Sampled, as the skin is (`Owed::PathSkin`): nothing
/// bounds the skin between its stations.
#[must_use]
pub fn helix_step(radius: f64, zone: f64) -> f64 {
    let chord = (384.0 * zone / (5.0 * radius)).sqrt().sqrt();
    if chord.is_finite() && chord > 0.0 {
        chord.min(FRAC_PI_4)
    } else {
        FRAC_PI_4
    }
}

/// The intervals a skin needs over a helix of radius `radius` turning `angle` at the zone
/// `zone`: its turn over [`helix_step`], at least one.
#[must_use]
pub fn helix_steps(radius: f64, angle: f64, zone: f64) -> usize {
    let n = (angle.abs() / helix_step(radius, zone)).ceil();
    if n.is_finite() && n >= 1.0 {
        // a count past the most skin stations is refused by the caller
        n.min(1e9) as usize
    } else {
        1
    }
}

/// A helix piece of a path, for [`cover_helices`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixSpan {
    /// The piece (a point path's segment).
    pub piece: usize,
    /// The fractions of the path where it starts and ends.
    pub at: [f64; 2],
    /// Its radius (mm).
    pub radius: f64,
    /// Its turn (radians, either sign).
    pub angle: f64,
}

/// The station fractions `at` (increasing, each helix's ends among them) with every helix of
/// `helices` covered by its own turns (PF5848): where two stations on a helix (or a station
/// and the helix's end) are more than [`helix_step`] of its turn apart, the stations inside
/// it are made again evenly, [`helix_steps`] intervals and never fewer than it had;
/// elsewhere, and on a helix already covered, they stay as they are (the neighbouring spans
/// keep theirs). Decided by the geometry alone, the same on `scx_make`'s and `scx_paths`'
/// skins.
///
/// The budget is the whole skin's, not each helix's: once covered it takes at most
/// [`MAX_HELIX_SKIN_STATIONS`] intervals (or the intervals `at` already had, joints
/// included, where those are more), counted before any is made. The step is met or the
/// skin refused; brep-bench's forty turns of radius 10 ask 2685.
///
/// # Errors
///
/// [`Refusal::HelixStations`] where the covered skin would take more intervals than that
/// (`piece` the first helix asking most); [`Refusal::HelixPrecision`] for a helix whose stations
/// cannot be told apart in the path's fractions (a helix too small a part of a long path),
/// or that are not within its step once made.
pub fn cover_helices(
    mut at: Vec<f64>,
    helices: &[HelixSpan],
    zone: f64,
) -> Result<Vec<f64>, Refusal> {
    let inside = |u: f64, h: &HelixSpan| u > h.at[0] && u < h.at[1];
    let mut plan = Vec::new();
    for h in helices {
        let [a, b] = h.at;
        if b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater) {
            return Err(Refusal::HelixPrecision { piece: h.piece });
        }
        if !helix_covered(&at, h, zone) {
            // its steps, never fewer intervals than it had: the count charged and made
            let had = at.iter().filter(|&&u| inside(u, h)).count() + 1;
            plan.push((h, helix_steps(h.radius, h.angle, zone).max(had)));
        }
    }
    // the first of those asking most
    if let Some(&(big, _)) = plan.iter().rev().max_by_key(|&&(_, n)| n) {
        let kept = at
            .iter()
            .filter(|&&u| !plan.iter().any(|&(h, _)| inside(u, h)))
            .count();
        let needed = plan
            .iter()
            .fold(kept.saturating_sub(1), |s, &(_, n)| s.saturating_add(n - 1));
        if needed > MAX_HELIX_SKIN_STATIONS.max(at.len().saturating_sub(1)) {
            return Err(Refusal::HelixStations {
                piece: big.piece,
                needed,
            });
        }
        for &(h, n) in &plan {
            let [a, b] = h.at;
            at.retain(|&u| !inside(u, h));
            at.extend((1..n).map(|k| a + (b - a) * (k as f64 / n as f64)));
        }
        at.sort_by(f64::total_cmp);
    }
    // what is representable: every interval on a helix a real one, within its step
    match helices.iter().find(|h| !helix_covered(&at, h, zone)) {
        Some(h) => Err(Refusal::HelixPrecision { piece: h.piece }),
        None => Ok(at),
    }
}

/// The most intervals [`cover_helices`] lets a skin with a helix take: twice
/// [`MAX_SKIN_STATIONS`], the general skin's, as a helix's turns need a station each
/// [`helix_step`] of its own turn however little its tangent turns (forty turns of radius 10
/// take 2685; past about 61 turns of radius 10 or 101 of radius 1 a skin is refused).
pub const MAX_HELIX_SKIN_STATIONS: usize = 2 * MAX_SKIN_STATIONS;

/// Whether the stations `at` on `h` (and its ends) are each a real interval apart and within
/// [`helix_step`] of its turn.
fn helix_covered(at: &[f64], h: &HelixSpan, zone: f64) -> bool {
    let [a, b] = h.at;
    let step = helix_step(h.radius, zone) * (1.0 + 1e-9);
    let per = h.angle.abs() / (b - a);
    let mut last = a;
    at.iter()
        .filter(|&&u| u > a && u < b)
        .chain(core::iter::once(&b))
        .all(|&u| {
            let gap = u - last;
            last = u;
            gap > 0.0 && gap * per <= step
        })
}

/// The sine of the angle within which a path's lines lie square to an upright sweep's
/// direction and its arcs' axes along it ([`upright_square`]): the pin's `DRAFT.parallel`
/// (solidcore-ops `sweep.rs`), the tolerance it reads a path as square to `up` with
/// (`segments_square_to`).
const SQUARE_SINE: f64 = 1e-9;

/// Whether every piece of `path` lies square to the unit `up`, to [`SQUARE_SINE`]: each
/// line's direction across it, each arc's axis along it either way (the pin's
/// `segments_square_to`, #23824). A helix is never square.
fn square_to(path: &Path, up: UnitVec3) -> bool {
    path.joints().all(|(piece, ..)| match *piece {
        Piece::Line { from, to } => (to - from)
            .normalized()
            .is_some_and(|d| d.dot(*up).abs() <= SQUARE_SINE),
        Piece::Arc { axis, .. } => axis.cross(*up).length() <= SQUARE_SINE,
        Piece::Helix { .. } => false,
    })
}

/// `frame` as the perpendicular frame it is, for a profile kept upright
/// ([`Orientation::Direction`]) along a path lying square to its direction ([`square_to`]);
/// `None` for any other frame or path.
///
/// Along such a path every tangent is square to the direction, so the upright frame
/// `[t, r, t x r]` has `r` the direction itself, and from one station to the next it turns
/// about the direction by the angle the tangent turns. The rotation-minimising frame does
/// the same: round an arc it turns about the arc's axis, the direction; at a corner between
/// two tangents square to the direction it turns about their cross product, the direction
/// again; along a line not at all. So the two frames place the profile alike, mitres
/// included, and the sweep is the perpendicular one with the same twist and end scale. The
/// pin sweeps it with its curve sweep and refuses a section passing an arc's centre as the
/// perpendicular sweep does (`past_corner_upright`, solidcraft#23824); here the
/// perpendicular routes build it exactly.
/// Whether `path` has no corner and does not close: the paths shape laws have walls along.
fn smooth_open(path: &Path, res: Resolution) -> bool {
    path.corners().next().is_none() && !path.is_closed(res)
}

/// A profile kept parallel with no twist or scale along an open path with corners and no
/// helix: the pin's translate sweep round corners (`along::build_runs`, PF1961).
/// Whether `frame` keeps the profile parallel with no twist or scale: the pin's translated
/// sweep, which joins runs (`sweep_whole_sides`).
fn lawless_parallel(frame: &PathFrame) -> bool {
    matches!(
        frame,
        PathFrame::Shaped(Shape {
            orientation: Orientation::Parallel { .. },
            twist,
            end_scale,
        }) if *twist == 0.0 && *end_scale == 1.0
    )
}

fn translated(frame: &PathFrame, path: &Path, res: Resolution) -> bool {
    matches!(
        frame,
        PathFrame::Shaped(Shape {
            orientation: Orientation::Parallel { .. },
            twist,
            end_scale,
        }) if *twist == 0.0 && *end_scale == 1.0
    ) && path.corners().next().is_some()
        && !path.is_closed(res)
        && !helical(path)
}

/// Whether `path` has a helix piece.
fn helical(path: &Path) -> bool {
    path.joints()
        .any(|(piece, ..)| matches!(piece, Piece::Helix { .. }))
}

/// The skinned route's checks, then its skin (module `skin`): the profile at the path's
/// start (square to it but for a parallel profile, which only starts on it); a shape's
/// orientation limits over every piece in closed form and, for a profile square to the path,
/// every arc's and helix's centre of curvature beyond its reach at its largest, and every
/// piece moving the profile farther than the resolution (`along`'s rules); every arc under a
/// whole turn.
fn skin_route(
    profile: walls::Profile<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    (at, placed): (&[f64], &[Placement]),
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let [first] = *frames(path, &[Stop::At(0.0)])
        .map_err(|e| MakeError::Defect(crate::error::Defect::Station(e)))?
        .as_slice()
    else {
        return Err(MakeError::Defect(crate::error::Defect::Interval));
    };
    let parallel = matches!(
        frame,
        PathFrame::Shaped(Shape {
            orientation: Orientation::Parallel { .. },
            ..
        })
    );
    let offset = plane.origin().distance(first.at);
    let tilt = if parallel {
        0.0
    } else {
        (*plane.z() - first.tangent.as_vec()).length()
    };
    if offset > zone || tilt > crate::frames::G1_TANGENTS {
        return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
    }
    // a piece shorter than the resolution is refused by name, as on the exact route
    let (x, y) = (*plane.x(), *plane.y());
    let lift = |q: Point2| plane.origin() + (x * q.x + y * q.y);
    along::short_pieces(profile, &lift, path, (at, placed), zone)?;
    let stretch = match frame {
        PathFrame::Shaped(shape) => {
            along::carry(path, plane, &first, shape, res)?;
            let reach = along::Reach::of(shape, profile.outer(), &lift, (at, placed), zone);
            along::clear_of_axes(path, &reach, !parallel, zone)?;
            false
        }
        // a rail sizes the profile as it goes: only the arcs' turns are read up front
        PathFrame::Railed { fit, .. } => {
            let reach = along::Reach::Every(walls::farthest(profile.outer()));
            along::clear_of_axes(path, &reach, false, zone)?;
            *fit == RailFit::Stretch
        }
    };
    skin::build(profile, joins, plane, placed, stretch, cx)
}

/// Whether [`sweep`] builds the walls of a profile carried along `path` by `frame` (once its
/// checks pass): the plain sweep's along any path of lines and arcs (a profile kept upright
/// along a path square to its direction reads as perpendicular), and shape laws' and rails'
/// along a smooth open one (rails on the skin, module `skin`). Any other frame it answers
/// [`Unsupported::NeedsKind`] for, decided by this up front; `scx_paths::sweep_point_path`
/// skins those (corners and closed paths by shape laws or rails), as SolidCraft's
/// `cornered_controlled` skins its runs.
#[must_use]
pub fn has_walls(path: &Path, frame: &PathFrame, res: Resolution) -> bool {
    let frame = upright_square(frame, path).unwrap_or_else(|| frame.clone());
    match frame {
        PathFrame::Shaped(shape) => shape == Shape::PLAIN || smooth_open(path, res),
        PathFrame::Railed { .. } => smooth_open(path, res),
    }
}

/// Whether the plain sweep's frame (`frame`, after a profile kept upright along a path square
/// to its direction is read as perpendicular, as [`has_walls`] reads it), carried round the
/// closed `path`, comes back turned: a profile in `plane` reaching `reach` from the path
/// would end more than the zone off where it starts, which the exact walls refuse
/// ([`Refusal::ClosedTurned`]). PF4922, the pin's `frame_comes_back` (solidcore-sweep
/// `sweep/segments.rs`, a6b0e4fa843): the pin then sweeps the loop by its curve sweep, which
/// spreads the closing turn evenly along the path (#18117); `scx_paths::sweep_point_path`
/// takes such a path on its skin (`spread_closing`), decided up front by this. The turn is
/// read as the walls read it (the same stations and closing corner, against the zone, not the
/// pin's 1e-8 per axis), so a loop the exact walls close stays on them. False for an open
/// path, any other frame, or a path whose frame the walls refuse by name.
#[must_use]
pub fn comes_back_turned(
    path: &Path,
    frame: &PathFrame,
    plane: &Frame,
    reach: f64,
    res: Resolution,
) -> bool {
    let frame = upright_square(frame, path).unwrap_or_else(|| frame.clone());
    if frame != PathFrame::Shaped(Shape::PLAIN) || !path.is_closed(res) {
        return false;
    }
    let Ok(stations) = frames(path, &[Stop::At(0.0), Stop::At(1.0)]) else {
        return false;
    };
    let ([first, last], zone) = (stations.as_slice(), res.zone().mm()) else {
        return false;
    };
    match walls::closing_turn(first, last) {
        Ok((back, _)) => {
            let off = walls::closing_off(&back, reach, (*plane.x(), *plane.y()));
            off.is_nan() || off > zone
        }
        Err(_) => false,
    }
}

/// Whether [`sweep`] builds the walls of a region carried along `path` by `frame`:
/// [`has_walls`]'s, and a region translated round corners, run by run on the exact walls
/// (`along::build_runs`: PF1961 for a pinched region, which the skin cannot hold, since it
/// lofts each loop's tube alone; PF1973 for any other, the pin's translate `sweep_placed`).
#[must_use]
pub fn has_region_walls(path: &Path, frame: &PathFrame, res: Resolution) -> bool {
    has_walls(path, frame, res) || translated(frame, path, res)
}

/// Whether `frame` carries the profile by shape laws, square to the path (PF1804).
fn square_laws(frame: &PathFrame) -> bool {
    matches!(
        frame,
        PathFrame::Shaped(Shape {
            orientation: Orientation::Perpendicular,
            ..
        })
    )
}

fn upright_square(frame: &PathFrame, path: &Path) -> Option<PathFrame> {
    let PathFrame::Shaped(shape) = frame else {
        return None;
    };
    let Orientation::Direction { along, .. } = shape.orientation else {
        return None;
    };
    square_to(path, along).then_some(PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        ..*shape
    }))
}

/// Sweeps `profile`, placed in `plane`'s `x, y` plane, along `path` by `frame`.
///
/// The open (uncapped) plain sweep of the chain `profile`, placed in `plane`'s `x, y` plane,
/// along `path`: its walls alone, as one sheet, with no caps (SolidCraft's `sweep_sheet`, an
/// open profile along a path with corners: kernel-crate audit KC-18). The walls are
/// [`sweep`]'s with [`Shape::PLAIN`] (module `walls`): each segment's wall by kind along each
/// piece, and at a corner between two lines the walls meet on the mitre in closed form, the
/// profile in the bisecting plane stretched along the turn. An open chain's two ends each sweep
/// an edge along every piece, the sheet's free boundary with the profile at the path's two
/// ends; a closed chain sweeps a tube open at both ends (or round a closed path, a ring).
/// [`SweepFaces::start`] and [`SweepFaces::end`] are empty; [`SweepFaces::walls`] has the one
/// loop, each segment at its index as given.
///
/// SolidCraft sweeps each smooth run of the path on its own, extended past each corner, cuts
/// each back at the corner's bisector plane and stitches the runs; here the mitre between
/// lines is built exactly in one draft, as the solid sweep's is. A corner next to an arc
/// piece takes SolidCraft's runs (module `cornered`, "Sheets"): each run's sheet cut back to
/// the mitre plane and the runs stitched, where the two runs meet on one curve of it.
///
/// A chain drawn part way along the path, its plane crossing it, is carried back to the start
/// as [`sweep`]'s plain profile is (KC-2); one still not square at the start is carried
/// rigidly from where it lies (KC-18 item 2), as SolidCraft sweeps it where it lies, on the
/// walls by kind (module `walls`) along smooth paths too, not the procedural walls (SD55).
/// Along a path of lines a chain tilted at the start (its plane through the start, not
/// holding the tangent) is swept where it lies: each line's walls the section moved along it, cut
/// exactly on each mitre plane, where the runs meet whatever the tilt (module `walls`,
/// kc-make6); an arc in the chain sweeps an elliptic cylinder, ruled between its exact
/// forms. An arc piece of such a path, or of a closed one, turns the carried section about
/// its axis, each wall the exact revolution of the segment's form (kc-make7).
///
/// By any `frame` but the plain one (SolidCraft's `sweep_sheet_with` with a `SweepControl`,
/// KC-18 item 4) the chain is swept along a smooth open path as [`sweep`] sweeps a region's
/// walls: shape laws on the procedural walls (exact), rails or a helix piece on the skin
/// (Sampled, [`Owed::PathSkin`](scx_num::cert::Owed::PathSkin)). Through a corner a
/// controlled frame ([`PathFrame::controlled`]) is refused, as SolidCraft refuses it.
///
/// # Errors
///
/// - [`Refusal::Resolution`] when the chain was built at a resolution other than `doc`'s.
/// - The plain sweep's along lines and arcs ([`sweep`]): [`Refusal::Placement`] when `plane`
///   is not at the path's start along its tangent along a path with a corner or a closed one
///   (and is not carried back there, nor tilted at the start with its plane not holding the
///   tangent), [`Refusal::Law`] crossing for a chain carried from where it lies, or tilted,
///   that a piece carries along its own plane or across it both ways, [`Refusal::TightArc`] (also where an arc
///   piece's axis comes within the chain's corner band: a chain does not turn in place on the
///   axis), [`Refusal::MitresMeet`], [`Refusal::ArcTurn`], [`Refusal::ClosedTurned`],
///   [`Refusal::ShortPiece`], [`Refusal::Path`], [`Unsupported::HelixPiece`],
///   [`Unsupported::CornerOnArc`] (a corner next to an arc piece whose gap between the runs'
///   cuts is not filled: module `gap`),
///   [`Unsupported::Segment`] and [`Unsupported::SpindleTorus`] (as the plain sweep); a
///   [`Defect`](crate::Defect) when the body does not finish, or [`MakeError::Full`].
/// - By a frame other than the plain one: the frame's faults ([`Refusal::Law`], as [`sweep`]),
///   [`Unsupported::OpenFrameAtCorner`] for a controlled frame along a path with a corner,
///   [`Unsupported::NeedsKind`] for any other frame there or round a closed path, and
///   [`sweep`]'s for shape laws or rails along a smooth open path.
/// - Through a corner next to an arc piece: [`Unsupported::CornerJoin`] for a cut not made,
///   [`Unsupported::CornerSew`] for a stitch refused, [`Unsupported::CornerSeamOpen`] for a
///   mitre edge the stitch could not join, [`Unsupported::CornerWallLost`].
pub fn sweep_open(
    profile: &Polycurve,
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    sweep_open_joined(profile, &[], plane, path, frame, cx)
}

/// [`sweep_open`] with the runs of the chain's segments `joins` asks for joined into one wall
/// each (PF2611, the pin's `sweep_sheet_whole_curves`): `joins[i]` true where segment `i`
/// goes on the curve of segment `i - 1` (`joins[0]` is ignored; a missing entry is `false`),
/// as [`sweep_joined`] reads a loop's.
///
/// # Errors
///
/// [`sweep_open`]'s, and as [`sweep_joined`]: [`MakeError::Loft`] for a run whose pieces are
/// not one B-spline; [`Unsupported::JoinedRun`] for a run a route does not join yet.
pub fn sweep_open_joined(
    profile: &Polycurve,
    joins: &[bool],
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let joins = [joins.to_vec()];
    let joins: &[Vec<bool>] = if joins.iter().flatten().any(|&j| j) {
        &joins
    } else {
        &[]
    };
    let doc = cx.doc;
    cx.stop.check()?;
    let res = doc.resolution();
    let zone = res.zone().mm();
    check(frame, zone)?;
    let square;
    let frame = match upright_square(frame, path) {
        Some(f) => {
            square = f;
            &square
        }
        None => frame,
    };
    // A chain of lines on the line where its plane, holding the path's direction at the
    // start, meets the plane square to it: the same points drawn square (kc-make8). So too
    // by shape laws that turn the profile with the path (PF3091: a twisted strip drawn in
    // the path's plane), whose twist and scale act about the start's tangent whatever plane
    // the profile was drawn on, as the pin's `controlled_stations` places them; a profile
    // kept parallel keeps its own plane, and rails are read from the plane as drawn.
    let squarable = matches!(frame, PathFrame::Shaped(shape)
        if !matches!(shape.orientation, Orientation::Parallel { .. }));
    let squared = if squarable {
        placed::squared(profile, plane, path, zone)?
    } else {
        None
    };
    let (profile, plane) = match &squared {
        Some((chain, square)) => (chain, square),
        None => (profile, plane),
    };
    if *frame != PathFrame::Shaped(Shape::PLAIN) {
        // kept parallel with no twist or scale, the pin's translated sweep joins; shape laws
        // and rails read no joins (`sweep_controlled`)
        let joins = if lawless_parallel(frame) { joins } else { &[] };
        return framed_open(profile, joins, plane, path, frame, cx);
    }
    // A chain drawn part way along the path, its plane crossing it, is carried back to the
    // start as a region's is (KC-2). One still off the start, or tilted from the path there,
    // is swept from where it lies, as SolidCraft's `sweep_sheet` sweeps it: along a path of
    // lines and arcs the walls by kind (module `walls`, kc-make7), each arc's wall the exact
    // revolution of the segment's form, as the pin builds them (SD55: the procedural walls'
    // certified fit cost 72x the app's round a quarter bend; a helix piece is refused there
    // as on the procedural walls).
    let carried = if along::starts_on(plane, path, zone)? {
        None
    } else {
        match placed::carried_back(
            walls::Profile::Chain(profile),
            plane,
            path,
            zone,
            Beside::Stays,
        )? {
            Some(m) => Some((placed::moved_chain(profile, m.by)?, m.plane)),
            None => None,
        }
    };
    let (profile, plane) = match &carried {
        Some((moved, start)) => (moved, start),
        None => (profile, plane),
    };
    // a chain squared is lines only, which join nothing; one carried keeps its order
    if cornered::takes(path, res) {
        return cornered::open(profile, joins, plane, path, cx);
    }
    walls::build_open(profile, joins, plane, path, *doc)
}

/// [`sweep_open`] by any frame but the plain one (KC-18 item 4): along a smooth open path,
/// shape laws on the procedural walls (module `along`, exact) and rails, or a helix piece, on
/// the skin (module `skin`, Sampled), as [`sweep`] builds a region's walls; no caps. Along a
/// path with a corner a controlled frame ([`PathFrame::controlled`]) is
/// [`Unsupported::OpenFrameAtCorner`], as SolidCraft refuses it; any other frame there, or
/// round a closed path, [`Unsupported::NeedsKind`] (`scx_paths::sweep_point_path_open` skins
/// those).
fn framed_open(
    profile: &Polycurve,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let doc = cx.doc;
    let res = doc.resolution();
    // a closed path is one run to SolidCraft whatever its closing join: the skin's
    if path.is_closed(res) {
        return Err(MakeError::Unsupported(Unsupported::NeedsKind {
            kind: Needed::ProceduralSweep,
        }));
    }
    if path.corners().next().is_some() {
        return Err(MakeError::Unsupported(if frame.controlled() {
            Unsupported::OpenFrameAtCorner
        } else {
            Unsupported::NeedsKind {
                kind: Needed::ProceduralSweep,
            }
        }));
    }
    if profile.resolution() != res {
        return Err(MakeError::Refused(Refusal::Resolution {
            region: profile.resolution(),
            document: res,
        }));
    }
    let at = fractions(path, frame, doc)?;
    let stops: Vec<Stop> = at.iter().copied().map(Stop::At).collect();
    let placed = placements(path, plane.z(), frame, &stops, doc)?;
    let chain = walls::Profile::Chain(profile);
    match frame {
        // perf: a twist's procedural walls cost their certified net fit: a line 2 long
        // twisted a quarter turn up 10 costs 125.7M instructions against the app's 24.9M
        // station skin (5.1x; an end scale 0.93M against 4.9M, rails on the skin 0.65M
        // against 5.1M); SD59 (KC-18 item 4), as SD25 for regions.
        PathFrame::Shaped(shape) if !helical(path) => {
            along::build(chain, joins, plane, path, shape, (&at, &placed), *doc)
        }
        _ if chain.has_run(joins) => Err(MakeError::Unsupported(Unsupported::JoinedRun {
            route: JoinedRoute::Skin,
        })),
        _ => skin_route(chain, &[], plane, path, frame, (&at, &placed), cx),
    }
}

/// A straight twisted sweep as the screw it is (`PF1756`): one line piece, a profile square to
/// it at its start, a twist and no end scale, perpendicular or parallel (along a line the same
/// placement). The twist turns the profile about the line through the path's start, linearly
/// in the length run: a screw motion about that line, `|twist| / 2 pi` turns rising the line's
/// length. Its walls are the profile's own forms carried exactly, an arc about the line a
/// cylinder, with no fitted net (`screw`). Taken only where the screw reads every check in
/// closed form ([`crate::screw::twists_exactly`]), decided up front; `None` otherwise, for the
/// procedural path sweep (module `along`).
fn screwed(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Option<Made<SweepFaces>>, MakeError> {
    let PathFrame::Shaped(shape) = frame else {
        return Ok(None);
    };
    let turned = matches!(
        shape.orientation,
        Orientation::Perpendicular | Orientation::Parallel { .. }
    );
    if shape.twist == 0.0 || shape.end_scale != 1.0 || !turned {
        return Ok(None);
    }
    let mut joints = path.joints();
    let (Some((&Piece::Line { from, to }, ..)), None) = (joints.next(), joints.next()) else {
        return Ok(None);
    };
    let zone = cx.doc.resolution().zone().mm();
    let length = (to - from).length();
    let Some(d) = (to - from).normalized() else {
        return Ok(None);
    };
    let turns = shape.twist.abs() / TAU;
    if plane.origin().distance(from) > zone || turns > crate::Screw::MAX_TURNS {
        return Ok(None);
    }
    let sign = shape.twist.signum();
    let axis = crate::ScrewAxis {
        origin: from,
        direction: d.as_vec() * sign,
    };
    if !crate::screw::twists_exactly(profile, plane, axis) {
        return Ok(None);
    }
    let motion = crate::Screw {
        pitch: sign * length / turns,
        turns,
        law: Vec::new(),
    };
    let made = crate::screw(profile, plane, axis, &motion, cx)?;
    let one = |f: &Vec<FaceId>| match f.as_slice() {
        [f] => Ok(Wall::Face(*f)),
        _ => Err(MakeError::Defect(crate::Defect::Interval)),
    };
    let walls = made
        .faces
        .walls
        .iter()
        .map(|lp| lp.iter().map(one).collect::<Result<Vec<_>, _>>())
        .collect::<Result<Vec<_>, _>>()?;
    let (&[start], &[end]) = (made.faces.start.as_slice(), made.faces.end.as_slice()) else {
        return Err(MakeError::Defect(crate::Defect::Interval));
    };
    Ok(Some(Made {
        body: made.body,
        faces: SweepFaces {
            start: vec![start],
            end: vec![end],
            walls: vec![walls],
            corners: Vec::new(),
            basis: made.faces.basis,
            warnings: Vec::new(),
        },
    }))
}

/// The plain sweep ([`Shape::PLAIN`]: perpendicular, no twist, scale 1) builds its walls by
/// kind (module [`walls`]): `plane`'s origin is the path's start and its z axis the start's
/// tangent. A profile kept upright along a path lying square to its direction is the
/// perpendicular sweep with the same twist and end scale (module docs). Any other frame (a twist, an end scale, another orientation, rails) is checked in
/// full and every station [`fractions`] gives is placed, so a refusal comes before the answer
/// that its walls are not built yet: they are faces on step 5's procedural sweep kind.
///
/// # Errors
///
/// - [`Unsupported::Profile`] ([`scx_planar::PlanarError::Pinched`]) for a region with a pinch
///   (`Region::with_pinches`) unless the path is one straight line and the frame perpendicular
///   or parallel with no twist or scale, `plane` at the path's start square to it (the pin's
///   linear sweep, the region's extrusion), or the frame is by shape laws along a smooth open
///   path with no helix (the procedural walls, module `along`).
/// - [`Refusal::Resolution`] when the profile was built at a resolution other than `doc`'s.
/// - The plain sweep's: [`Refusal::Placement`] when `plane` is not at the path's start along
///   its tangent and its plane neither crosses the path (a plane that does carries the profile
///   back to the start, KC-2) nor, along a smooth open path, holds the start (a profile tilted
///   there is carried from where it lies, refused [`Refusal::Law`] crossing where a piece
///   carries it along its own plane or across it both ways, PF1046, and
///   [`LawFault::InPathPlane`] where the whole path runs in the plane of a profile it does not
///   start in, PF5046); [`Refusal::TightArc`], [`Refusal::MitresMeet`], [`Refusal::ArcTurn`] and
///   [`Refusal::ClosedTurned`] when the swept profile would meet itself or its ends not
///   meet, at the first piece that does; [`Refusal::ShortPiece`] for a piece whose edge
///   along the path is not provably longer than the resolution; [`Refusal::Path`] for a
///   closed path that doubles back where it closes; [`Unsupported::HelixPiece`], [`Unsupported::CornerOnArc`],
///   [`Unsupported::Segment`] for a profile segment of a kind with no exact NURBS form, and
///   [`Unsupported::SpindleTorus`] for a profile arc whose circle crosses an arc piece's
///   axis outside it and that ends on the axis; a [`Defect`](crate::Defect) when the body does not finish, or
///   [`MakeError::Full`].
/// - Rails or a helix piece along a smooth open path: those of [`placements`] at every
///   station, [`Refusal::Placement`], a shape's [`Refusal::Law`] between the stations,
///   [`Refusal::TightArc`] (an arc's axis or a helix's centre of curvature within the
///   profile's reach, for a profile square to the path), [`Refusal::ArcTurn`], and the
///   skin's ([`skin`]: [`Unsupported::Segment`], the loft's, [`Unsupported::SkinHole`]).
/// - Any other frame's: those of [`placements`] at every station of [`fractions`]. Then,
///   for shape laws along a smooth open path, [`Unsupported::HelixPiece`],
///   [`Refusal::Placement`] (a parallel profile only off the path's start), a
///   [`Refusal::Law`] crossing or along-direction fault between the stations,
///   [`Refusal::TightArc`] when a profile square to the path at its largest reaches an arc
///   piece's axis, [`Refusal::ArcTurn`], [`Unsupported::Segment`], or a
///   [`Defect`](crate::Defect) when a wall's surface or the body does not finish; for any
///   other, [`Unsupported::NeedsKind`] with [`Needed::ProceduralSweep`].
pub fn sweep(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    sweep_joined(profile, &[], plane, path, frame, cx)
}

/// [`sweep`] with runs of the profile's segments joined into one wall each (PF2611, the pin's
/// `sweep_whole_sides`): `joins[l][i]` true where segment `i` of loop `l` (the outer loop
/// first, then the holes, each segment as given to `Region::new`) goes on the curve of the
/// segment before it, as [`extrude_joined`](crate::extrude_joined) reads them. As in the
/// pin, a joint joins only between free-form segments of one degree (a conic or an ellipse
/// arc, a cubic, a Bezier); a line or an arc keeps its own plane, cylinder or torus. A run's
/// wall is one exact surface (a ruled net along a line piece, a revolution round an arc piece,
/// a mitre at a corner, the procedural sweep of the run's B-spline on the procedural walls),
/// named by each of its segments in [`SweepFaces`]. Empty `joins` is [`sweep`]. A plain
/// profile reaching past an arc piece's axis joins its runs on each side of the cut; one kept
/// parallel with no twist or scale, or carried from where it lies, joins them on the
/// procedural walls (PF2617).
///
/// The routes by shape laws (a twist, an end scale) and by rails sweep a wall per segment,
/// as the pin's controlled sweep does. On the routes that join, lines the joins join that
/// carry on one another in a straight line are swept as the one line they are, one plane or
/// one ruled wall named by each of them (PF2632, the pin's `merged_lines(continues_straight)`,
/// as [`extrude_joined`](crate::extrude_joined) merges them).
///
/// # Errors
///
/// [`sweep`]'s; [`MakeError::Loft`] for a run whose pieces are not one B-spline; and
/// [`Unsupported::JoinedRun`] ([`JoinedRoute::Pinched`]) for a run of a pinched region on
/// the procedural walls, which does not join one yet.
pub fn sweep_joined(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let reads = |f: &PathFrame| lawless_parallel(f) || *f == PathFrame::Shaped(Shape::PLAIN);
    let made = if (reads(frame) || upright_square(frame, path).is_some_and(|f| reads(&f)))
        && let Some(m) = merged::merged(profile, joins)?
    {
        joined_region(&m.region, &m.joins, plane, path, frame, cx).map(|made| Made {
            body: made.body,
            faces: merged::named(made.faces, &m.from),
        })
    } else {
        joined_region(profile, joins, plane, path, frame, cx)
    };
    // the plain sweep's crossing refusal of a path in the profile's own plane, named (PF5046)
    if *frame == PathFrame::Shaped(Shape::PLAIN) {
        let zone = cx.doc.resolution().zone().mm();
        return made.map_err(|e| in_plane::named(e, profile, plane, path, zone));
    }
    made
}

/// The gap a sweep path's pieces are read as arcs about one axis within: the pin's
/// `ops::sweep::PATH.gap` (ends, and a round path's points from its circle, within 1e-9),
/// which `sweep_placed` reads `path_as_arc` with. Not the zone: read as one arc, arcs whose
/// axes differ by half a zone put the far corners of a profile reaching past the path's
/// axis 2.75 zones off the path (test
/// `a_half_turn_off_the_first_arc_s_axis_by_most_of_the_zone_keeps_its_end_cap_on_the_path`);
/// those stay a run of arcs (`walls::one_axis_run`), each turning about its own axis.
const ARC_PATH_GAP: f64 = 1e-9;

/// `path` read as the one arc its pieces make ([`one_turn`], to the pin's [`ARC_PATH_GAP`])
/// for a plain sweep (`frame` [`Shape::PLAIN`]: the pin's arc route is for its `Follow` frame
/// with no twist or scale, which `sweep_placed` sweeps by its own route) along two or more
/// arcs end to end about one axis; `None` for any other frame or path.
fn plain_turn(path: &Path, frame: &PathFrame, doc: Document) -> Result<Option<Path>, MakeError> {
    if *frame != PathFrame::Shaped(Shape::PLAIN) || path.joints().nth(1).is_none() {
        return Ok(None);
    }
    let pieces: Vec<Piece> = path.joints().map(|(p, _, _)| *p).collect();
    match one_turn(&pieces, ARC_PATH_GAP) {
        Some(arc) => Ok(Some(path.alike(&[arc], doc.resolution())?)),
        None => Ok(None),
    }
}

/// `joins` as given for `profile` ([`sweep_joined`]) in the stored order of each loop
/// ([`Region::outer`], [`Region::holes`]): the joins of a region built from those loops as
/// stored, as [`re_origin`] and [`carry_back`] build the moved region.
#[must_use]
pub fn stored_joins(profile: &Region, joins: &[Vec<bool>]) -> Vec<Vec<bool>> {
    walls::Profile::Region(profile).stored_joins(joins)
}

/// `profile` with each run of lines that `joins` joins and that carry on in one straight
/// line made the one line it is, and its joins as given to it (PF2632, the pin's
/// `merged_lines(continues_straight)`, as [`sweep_joined`] sweeps it); `None` where no such
/// run is asked. `scx_paths`' sweep along a free-form path merges them so (PF2618).
///
/// # Errors
///
/// The merged region's refusal ([`MakeError::Refused`]).
pub fn merged_straight(
    profile: &Region,
    joins: &[Vec<bool>],
) -> Result<Option<Straightened>, MakeError> {
    Ok(merged::merged(profile, joins)?.map(|m| Straightened {
        region: m.region,
        joins: m.joins,
    }))
}

/// A profile with its asked straight runs merged ([`merged_straight`]).
#[derive(Clone, Debug)]
pub struct Straightened {
    /// The merged profile.
    pub region: Region,
    /// Its joins, by loop: each merged line's as its run's first segment's.
    pub joins: Vec<Vec<bool>>,
}

/// [`sweep_joined`] of a profile whose straight runs are merged (module `merged`).
///
/// The pin's arc route (`ops::sweep::sweep_placed` reads the path with `path_as_arc` before
/// it sweeps piece by piece): a plain sweep along arcs end to end about one axis is its
/// rotational sweep, one wall a profile segment however many arcs the path has (four quarter
/// arcs of one circle make a ring of 4 faces, not a column of walls per arc, 16). Here, the
/// plain sweep along the one arc they make ([`plain_turn`]), the same point set, its walls
/// named by every piece of the path (as a run of collinear lines names its one wall).
fn joined_region(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    check(frame, doc.resolution().zone().mm())?;
    let Some(arc) = plain_turn(path, frame, *doc)? else {
        return joined_along(profile, joins, plane, path, frame, cx);
    };
    let mut made = joined_along(profile, joins, plane, &arc, frame, cx)?;
    if let [one] = &made.faces.walls[..] {
        made.faces.walls = vec![one.clone(); path.joints().count()];
    }
    Ok(made)
}

/// [`joined_region`] along `path` as given.
fn joined_along(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let doc = cx.doc;
    // A pinch (`Region::with_pinches`, PF1656) along one straight line, square to it at its
    // start, is the pin's linear sweep (`ops::sweep::sweep_placed` takes any path
    // `path_as_line` reads as a line to `create_linear_sweep`), the plain sweep's
    // (`walls::build`); a profile kept parallel with no twist or scale is that sweep there
    // too. Shape laws along a smooth open path hold it on the procedural walls (module
    // `along`, PF1946); a plain profile along any other path is refused it by its walls
    // (`walls::build`). Rails and helices refuse it by name.
    // An unpinched profile kept parallel with no twist or scale along one straight line,
    // starting on it, is that linear sweep too (PF4240): the line carries it rigidly, as the
    // plain sweep carries a profile from where it lies, so it is the plain sweep, on the plain
    // walls below (a plane for each line, `walls::build`), not the procedural walls. The line
    // crosses its plane at one angle, read against the least crossing as `along::carry` reads
    // it over a path.
    let zone = doc.resolution().zone().mm();
    // Any profile (PF4644): a line sweeps a plane, a curve the oblique extrusion of its exact
    // form (`walls::oblique_wall`; a whole circle's from its seam), as the pin's
    // `create_linear_sweep` extrudes the profile's own NURB.
    let on_line = walls::straight(path, *doc).filter(|_| profile.pinches().is_empty());
    let translated_line;
    let mut linear_translate = false;
    let frame = match (frame, on_line) {
        (
            PathFrame::Shaped(Shape {
                orientation: Orientation::Parallel { least_crossing },
                twist,
                end_scale,
            }),
            Some([from, to]),
        ) if *twist == 0.0 && *end_scale == 1.0 && plane.origin().distance(from) <= zone => {
            let crossing = (to - from)
                .normalized()
                .map_or(f64::NAN, |d| plane.z().as_vec().dot(d.as_vec()).abs());
            if crossing.is_nan() || crossing <= fmath::sin(*least_crossing) {
                return Err(MakeError::Refused(Refusal::Law(LawFault::Crossing {
                    stop: Stop::At(0.0),
                })));
            }
            translated_line = PathFrame::Shaped(Shape::PLAIN);
            linear_translate = true;
            &translated_line
        }
        _ => frame,
    };
    let linear;
    let frame = if profile.pinches().is_empty() {
        frame
    } else {
        let lawless = matches!(
            frame,
            PathFrame::Shaped(Shape {
                orientation: Orientation::Perpendicular | Orientation::Parallel { .. },
                twist,
                end_scale,
            }) if *twist == 0.0 && *end_scale == 1.0
        );
        if lawless && walls::straight(path, *doc).is_some() && along::starts_on(plane, path, zone)?
        {
            linear = PathFrame::Shaped(Shape::PLAIN);
            &linear
        } else {
            if !((matches!(frame, PathFrame::Shaped(_))
                && smooth_open(path, doc.resolution())
                && !helical(path))
                || translated(frame, path, doc.resolution()))
            {
                profile.unpinched()?;
            }
            frame
        }
    };
    let square;
    let frame = match upright_square(frame, path) {
        Some(f) => {
            square = f;
            &square
        }
        None => frame,
    };
    let plain = *frame == PathFrame::Shaped(Shape::PLAIN);
    let smooth = smooth_open(path, doc.resolution());
    // A plain profile drawn part way along the path, its plane crossing it, is carried back
    // to the start by the sweep's own motion and sweeps the whole path (KC-2, SolidCraft's
    // `at_path_start`), decided up front; along a smooth open path too, where the pin carries
    // it from where it lies (PF1046, the pin's `sweep_along_segments`; the 12-06 ruling takes
    // SolidCraft's body).
    // So too a profile by shape laws square to the path (PF1804): the profile as drawn is the
    // start's section, as the pin carries it.
    let carried = if (plain || square_laws(frame)) && !along::starts_on(plane, path, zone)? {
        // from beside the path only where the walls can take it off the start (PF3443)
        let beside = if plain && smooth {
            Beside::Carried
        } else {
            Beside::Stays
        };
        carry_back(profile, plane, path, zone, beside)?
    } else {
        None
    };
    // the moved region is built from the loops as stored: the joins go with them
    let stored;
    let joins = if carried.is_some() {
        stored = walls::Profile::Region(profile).stored_joins(joins);
        &stored
    } else {
        joins
    };
    let (profile, plane) = match &carried {
        Some((moved, start)) => (moved, start),
        None => (profile, plane),
    };
    let on_start = along::starts_on(plane, path, zone)?;
    // A plain profile not square at the path's start (and not carried there) is carried from
    // where it lies along a smooth open path (PF1046), on the procedural walls; one kept
    // parallel along one straight line from its start is on the plain walls, the pin's
    // linear sweep (PF4240).
    let oblique = plain && smooth && !on_start && !linear_translate;
    // Rails, or a helix piece, along a smooth open path: the skin through the stations
    // (module `skin`, the pin's `sweep_controlled`), decided up front.
    let skinned =
        smooth && !oblique && (matches!(frame, PathFrame::Railed { .. }) || helical(path));
    if plain && !oblique && !skinned {
        return ends::plain(profile, joins, plane, path, cx);
    }
    if profile.resolution() != doc.resolution() {
        return Err(MakeError::Refused(Refusal::Resolution {
            region: profile.resolution(),
            document: doc.resolution(),
        }));
    }
    // a plain profile off the plain walls (carried from where it lies) and one kept parallel
    // join their runs, as the pin's sweep does (PF2617); shape laws and rails sweep a wall
    // per segment: the pin's controlled sweep reads no joins (`sweep_controlled`)
    let joins = if lawless_parallel(frame) || plain {
        joins
    } else {
        &[]
    };
    if let Some(made) = screwed(profile, plane, path, frame, cx)? {
        return Ok(made);
    }
    let at = fractions(path, frame, doc)?;
    let stops: Vec<Stop> = at.iter().copied().map(Stop::At).collect();
    let placed = placements(path, plane.z(), frame, &stops, doc)?;
    if skinned {
        return skin_route(
            walls::Profile::Region(profile),
            joins,
            plane,
            path,
            frame,
            (&at, &placed),
            cx,
        );
    }
    // A profile by shape laws along a smooth open path: its walls on the procedural path
    // sweep, which carries the orientation, the twist and the end scale exactly (module
    // `along`).
    if let PathFrame::Shaped(shape) = frame
        && smooth_open(path, doc.resolution())
    {
        return along::build(
            walls::Profile::Region(profile),
            joins,
            plane,
            path,
            shape,
            (&at, &placed),
            *doc,
        );
    }
    // A region translated round corners: run by run on the procedural walls, each run
    // sharing its start with the run before's end (`along::build_runs`; PF1961 pinched,
    // PF1973 any region).
    if let PathFrame::Shaped(shape) = frame
        && translated(frame, path, doc.resolution())
    {
        return along::build_runs(profile, joins, plane, path, shape, *doc);
    }
    // Any other frame (rails, a corner, a closed path): one wall per
    // profile segment on the procedural sweep surface of that segment carried by `placed`,
    // joined along the profile's vertices' curves, mitred at corners.
    Err(MakeError::Unsupported(Unsupported::NeedsKind {
        kind: Needed::ProceduralSweep,
    }))
}
