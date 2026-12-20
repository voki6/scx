// Written for solidcorex. Apache-2.0.
//! Whether a path of segments is one straight line or arcs about one axis: the pin's
//! `curve::path::{path_as_line, path_as_arc}`, which its ops `sweep_placed` reads a path with
//! before any other route, so a sweep along a straight path is the linear sweep and one along
//! arcs of one circle (square to the path) the rotational sweep. Each comparison is to the
//! caller's `gap`, the distance two points are one within (the pin's path gap); a path that
//! fails one is not that shape.

use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::frames::{Piece, one_turn};

use crate::space_path::PathSeg;

/// A straight path: where it starts, its unit direction and its length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinePath {
    /// The path's start.
    pub start: Point3,
    /// The unit direction from the path's start to its end.
    pub direction: UnitVec3,
    /// The distance from the path's start to its end.
    pub length: f64,
}

/// A path of arcs about one axis: the first's centre, its unit axis (the way the path turns,
/// right-handed) and the total turn.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcPath {
    /// The first arc's centre.
    pub centre: Point3,
    /// The unit axis the path turns about, right-handed.
    pub axis: UnitVec3,
    /// The sum of the arcs' turns (radians, positive), a whole turn at most.
    pub angle: f64,
}

/// The distance of `p` from the line through `a` along the unit `u`.
fn off_line(p: Point3, a: Point3, u: Vec3) -> f64 {
    (p - a).cross(u).length()
}

/// Whether `segs` are lines end to end along one line (the pin's `path_as_line`): consecutive
/// ends within `gap`, each line longer than `gap` and running forward along the chord from the
/// path's start to its end, and every line's ends within `gap` of the chord's line. Then the
/// chord's start, direction and length, so a sweep along them ends where the path does.
#[must_use]
pub fn path_as_line(segs: &[PathSeg], gap: f64) -> Option<LinePath> {
    let mut ends: Vec<(Point3, Point3)> = Vec::with_capacity(segs.len());
    for s in segs {
        let &PathSeg::Line { a, b } = s else {
            return None;
        };
        if let Some(&(_, prev)) = ends.last()
            && (a - prev).length() > gap
        {
            return None;
        }
        if (b - a).length() <= gap {
            return None;
        }
        ends.push((a, b));
    }
    let (&(a0, _), &(_, b1)) = (ends.first()?, ends.last()?);
    let length = (b1 - a0).length();
    if length <= gap {
        return None;
    }
    let u = (b1 - a0).normalized()?;
    let along = ends.iter().all(|&(a, b)| {
        (b - a).dot(u.as_vec()) > 0.0
            && off_line(a, a0, u.as_vec()) <= gap
            && off_line(b, a0, u.as_vec()) <= gap
    });
    along.then_some(LinePath {
        start: a0,
        direction: u,
        length,
    })
}

/// Whether `segs` are arcs end to end about one axis (the pin's `path_as_arc`):
/// [`scx_surface::frames::one_turn`] of the arcs, each turning right-handed about its axis
/// as given the way its angle's sign says. Then the first's centre, the axis the path turns
/// about and the total turn; `None` for a line, a free-form span or arcs of no one axis.
#[must_use]
pub fn path_as_arc(segs: &[PathSeg], gap: f64) -> Option<ArcPath> {
    let pieces = segs
        .iter()
        .map(|s| match *s {
            PathSeg::Arc {
                a,
                centre,
                axis,
                angle,
            } => Some(Piece::Arc {
                centre,
                axis: (axis * angle.signum()).normalized()?,
                start: a,
                angle: angle.abs(),
            }),
            // a helix is no arc (one that does not rise is read as the helix it was given as)
            PathSeg::Line { .. } | PathSeg::Helix { .. } | PathSeg::Bezier(_) => None,
        })
        .collect::<Option<Vec<_>>>()?;
    match one_turn(&pieces, gap)? {
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => Some(ArcPath {
            centre,
            axis,
            angle,
        }),
        Piece::Line { .. } | Piece::Helix { .. } => None,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;
    use core::f64::consts::FRAC_PI_2;

    const GAP: f64 = 1e-6;

    fn line(a: [f64; 3], b: [f64; 3]) -> PathSeg {
        PathSeg::Line {
            a: Point3::new(a[0], a[1], a[2]),
            b: Point3::new(b[0], b[1], b[2]),
        }
    }

    fn arc(a: [f64; 3], axis: Vec3, angle: f64) -> PathSeg {
        PathSeg::Arc {
            a: Point3::new(a[0], a[1], a[2]),
            centre: Point3::ORIGIN,
            axis,
            angle,
        }
    }

    /// Two collinear lines read as one, from the first's start; a bend or a gap is no line.
    #[test]
    fn collinear_lines_are_one_line() {
        let p = path_as_line(
            &[
                line([0.0; 3], [0.0, 0.0, 5.0]),
                line([0.0, 0.0, 5.0], [0.0, 0.0, 20.0]),
            ],
            GAP,
        )
        .unwrap();
        assert_eq!(p.start, Point3::ORIGIN);
        assert_eq!(p.direction.as_vec(), Vec3::Z);
        assert_eq!(p.length, 20.0);
        let bent = [
            line([0.0; 3], [0.0, 0.0, 5.0]),
            line([0.0, 0.0, 5.0], [1.0, 0.0, 9.0]),
        ];
        assert!(path_as_line(&bent, GAP).is_none());
        let back = [
            line([0.0; 3], [0.0, 0.0, 5.0]),
            line([0.0, 0.0, 5.0], [0.0, 0.0, 2.0]),
        ];
        assert!(path_as_line(&back, GAP).is_none());
        let apart = [
            line([0.0; 3], [0.0, 0.0, 5.0]),
            line([0.0, 0.0, 6.0], [0.0, 0.0, 9.0]),
        ];
        assert!(path_as_line(&apart, GAP).is_none());
    }

    /// Two quarter arcs of one circle about +z read as a half turn; turned the other way about
    /// -z they are the same; an arc about another axis is not.
    #[test]
    fn arcs_of_one_circle_are_one_turn() {
        let quarter = [
            arc([20.0, 0.0, 0.0], Vec3::Z, FRAC_PI_2),
            arc([0.0, 20.0, 0.0], Vec3::Z, FRAC_PI_2),
        ];
        let p = path_as_arc(&quarter, GAP).unwrap();
        assert_eq!(p.axis.as_vec(), Vec3::Z);
        assert!((p.angle - 2.0 * FRAC_PI_2).abs() < 1e-15);
        let flipped = [arc([20.0, 0.0, 0.0], -Vec3::Z, -FRAC_PI_2)];
        assert_eq!(path_as_arc(&flipped, GAP).unwrap().axis.as_vec(), Vec3::Z);
        let other = [
            arc([20.0, 0.0, 0.0], Vec3::Z, FRAC_PI_2),
            arc([0.0, 20.0, 0.0], Vec3::X, FRAC_PI_2),
        ];
        assert!(path_as_arc(&other, GAP).is_none());
        assert!(path_as_arc(&[line([0.0; 3], [1.0, 0.0, 0.0])], GAP).is_none());
    }
}
