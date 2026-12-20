// Written for solidcorex. Apache-2.0.
//! What a case script declares: its parameters, the recipe of shapes it builds, what it
//! expects of them, and its sweeps and gate points. A script run builds only this
//! description; [`crate::run`] evaluates it, so declaring a case costs no kernel work.

use std::collections::{BTreeMap, BTreeSet};

/// A parameter's value at a point.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// A number.
    Num(f64),
    /// One of a choice's options.
    Text(String),
}

impl Value {
    /// The value as a point's key writes it: a number in its shortest round-trip form.
    #[must_use]
    pub fn text(&self) -> String {
        match self {
            Self::Num(x) => format!("{x:?}"),
            Self::Text(s) => s.clone(),
        }
    }
}

/// A point of a case: a value for some of its parameters (the rest take their defaults).
pub type Point = BTreeMap<String, Value>;

/// What a parameter may take.
#[derive(Debug, Clone, PartialEq)]
pub enum Range {
    /// A number in `[min, max]`, in `unit`.
    Number {
        /// The least value.
        min: f64,
        /// The greatest value.
        max: f64,
        /// The unit, as text ("mm", "deg").
        unit: String,
    },
    /// One of these options.
    Choice(Vec<String>),
}

/// A parameter a script declares with `param` or `choice`.
#[derive(Debug, Clone, PartialEq)]
pub struct Param {
    /// Its name.
    pub name: String,
    /// Its value when a point does not give one.
    pub default: Value,
    /// What it may take.
    pub range: Range,
}

impl Param {
    /// Whether `v` is a value this parameter may take.
    #[must_use]
    pub fn admits(&self, v: &Value) -> bool {
        match (&self.range, v) {
            (Range::Number { min, max, .. }, Value::Num(x)) => (*min..=*max).contains(x),
            (Range::Choice(options), Value::Text(s)) => options.contains(s),
            _ => false,
        }
    }
}

/// A placement: the origin, the z axis and a hint for the x axis (the frame's x is the hint
/// made square to z).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    /// The origin.
    pub origin: [f64; 3],
    /// The z axis.
    pub z: [f64; 3],
    /// The x axis hint.
    pub x: [f64; 3],
}

/// A Boolean.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// What is in either.
    Union,
    /// What is in the first and not the second.
    Subtract,
    /// What is in both.
    Intersect,
}

/// A blend's section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendKind {
    /// A round of the given radius.
    Round,
    /// An equal-distance chamfer.
    Chamfer,
}

/// One shape of the recipe. Operands are earlier nodes, by index.
#[derive(Debug, Clone, PartialEq)]
pub enum Node {
    /// A cylinder of `radius` about the place's z axis from `z = 0` to `z = height`.
    Cylinder {
        /// Its placement.
        at: Place,
        /// Its radius.
        radius: f64,
        /// Its height.
        height: f64,
    },
    /// A sphere of `radius` about the place's origin: its poles on the place's z axis, its
    /// seam the meridian through its x axis.
    Sphere {
        /// Its placement.
        at: Place,
        /// Its radius.
        radius: f64,
    },
    /// The box `[0, size]` in the place's coordinates.
    Block {
        /// Its placement.
        at: Place,
        /// Its sizes along x, y and z.
        size: [f64; 3],
    },
    /// A Boolean of two earlier shapes.
    Boolean {
        /// Which.
        op: Op,
        /// The body edited.
        a: usize,
        /// The tool.
        b: usize,
    },
    /// A blend of `body`'s edges chosen by origin ([`Edges`]).
    Blend {
        /// The body blended.
        body: usize,
        /// Which of its edges are blended.
        from: Edges,
        /// Round or chamfer.
        kind: BlendKind,
        /// The radius or chamfer distance.
        size: f64,
    },
}

/// Which edges of its body a blend takes, chosen by the faces they bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Edges {
    /// `between(a, b)`: those between a face descended from a primitive of `a` and a face
    /// descended from a primitive of `b`.
    Between(usize, usize),
    /// `in_plane(of, point, normal)` (PF5895): every edge of a planar face descended from a
    /// primitive of `of` that lies in the plane through `point` square to `normal` (either
    /// side): a box's top face's edges, say. Only plane faces are matched; a face whose plane
    /// was rewritten as a NURBS surface is not.
    InPlane {
        /// The shape whose descendants' faces are matched.
        of: usize,
        /// A point of the plane.
        point: [f64; 3],
        /// The plane's normal (any length but zero).
        normal: [f64; 3],
    },
}

impl Edges {
    /// The shapes the selection names.
    #[must_use]
    pub fn shapes(&self) -> Vec<usize> {
        match *self {
            Self::Between(a, b) => vec![a, b],
            Self::InPlane { of, .. } => vec![of],
        }
    }
}

/// The relative distance within which a face's plane is the plane an [`Edges::InPlane`] names:
/// the angle between their normals (radians) and the plane's distance from the point, over
/// the larger of 1 mm and the point's distance from the origin. Both kernels place a box's face
/// from the frame the script gives within a few roundings (1e-15 relative); a face of another
/// plane is a script's own choice of a different plane, so any gap far above the roundings and
/// far below a modelled offset does: 1e-9.
pub const IN_PLANE: f64 = 1e-9;

/// Whether the plane through `origin` with normal `n` is the plane through `point` with normal
/// `normal` ([`IN_PLANE`]), either side. Shared by the lab's scx and pin builds, so both pick
/// alike.
#[must_use]
pub fn same_plane(origin: [f64; 3], n: [f64; 3], point: [f64; 3], normal: [f64; 3]) -> bool {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (ln, lm) = (dot(n, n).sqrt(), dot(normal, normal).sqrt());
    if !(ln > 0.0 && lm > 0.0) {
        return false;
    }
    // the sine of the angle between the normals, from their cross product
    let c = [
        n[1] * normal[2] - n[2] * normal[1],
        n[2] * normal[0] - n[0] * normal[2],
        n[0] * normal[1] - n[1] * normal[0],
    ];
    let sin = dot(c, c).sqrt() / (ln * lm);
    let gap = [
        origin[0] - point[0],
        origin[1] - point[1],
        origin[2] - point[2],
    ];
    let scale = dot(point, point).sqrt().max(1.0);
    sin <= IN_PLANE && (dot(gap, normal) / lm).abs() <= IN_PLANE * scale
}

/// The standard parameter every case has (PF5895): `nurbs` = `on` converts every input body
/// of the case's final operation (the shown shape's) to its exact NURBS form just before it,
/// on both kernels, so the operation runs on the NURBS route. Declared by the lab after the
/// script, last, as a choice of `off` (the default) and `on`.
pub const NURBS: &str = "nurbs";

/// What a script expects of one shape.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Expect {
    /// The shape.
    pub node: usize,
    /// Whether the full check must find nothing and leave nothing undecided.
    pub clean: bool,
    /// The face count.
    pub faces: Option<usize>,
    /// The edge count.
    pub edges: Option<usize>,
    /// The vertex count.
    pub vertices: Option<usize>,
}

/// A grid sweep: every combination of each axis' values.
#[derive(Debug, Clone, PartialEq)]
pub struct Sweep {
    /// Its name.
    pub name: String,
    /// The values of each parameter swept.
    pub axes: BTreeMap<String, Vec<Value>>,
}

impl Sweep {
    /// The number of points, when it fits a `usize`.
    #[must_use]
    pub fn size(&self) -> Option<usize> {
        self.axes
            .values()
            .try_fold(1_usize, |n, v| n.checked_mul(v.len()))
    }

    /// The points of the grid, one at a time, the last axis (by name) varying fastest.
    /// Nothing is collected: a caller takes as many as it has work for.
    pub fn points(&self) -> impl Iterator<Item = Point> + '_ {
        let axes: Vec<(&String, &Vec<Value>)> = self.axes.iter().collect();
        // the index into each axis; `None` once every point is given (or an axis is empty)
        let mut at: Option<Vec<usize>> = axes
            .iter()
            .all(|(_, v)| !v.is_empty())
            .then(|| vec![0; axes.len()]);
        std::iter::from_fn(move || {
            let idx = at.as_mut()?;
            let point: Point = axes
                .iter()
                .zip(idx.iter())
                .filter_map(|((k, v), &i)| Some(((*k).clone(), v.get(i)?.clone())))
                .collect();
            // the next index: the last axis fastest
            let mut carried = true;
            for (i, (_, v)) in idx.iter_mut().zip(axes.iter()).rev() {
                *i += 1;
                if *i < v.len() {
                    carried = false;
                    break;
                }
                *i = 0;
            }
            if carried {
                at = None;
            }
            Some(point)
        })
    }
}

/// A case as one run of its script declared it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Case {
    /// Its name.
    pub name: String,
    /// What it builds.
    pub about: String,
    /// Its parameters, in the order declared.
    pub params: Vec<Param>,
    /// The values the run used, every parameter's.
    pub point: Point,
    /// The recipe.
    pub nodes: Vec<Node>,
    /// The expectations.
    pub expects: Vec<Expect>,
    /// The shape shown (the last `show`), else the last shape.
    pub show: Option<usize>,
    /// The sweeps.
    pub sweeps: Vec<Sweep>,
    /// The gate points.
    pub gates: Vec<Point>,
}

impl Case {
    /// The primitives (cylinders, spheres and boxes) in `node`'s tree.
    #[must_use]
    pub fn primitives(&self, node: usize) -> BTreeSet<usize> {
        let mut out = BTreeSet::new();
        // a node shared by several operands is walked once
        let mut seen = BTreeSet::new();
        let mut todo = vec![node];
        while let Some(n) = todo.pop() {
            if !seen.insert(n) {
                continue;
            }
            match self.nodes.get(n) {
                Some(Node::Cylinder { .. } | Node::Sphere { .. } | Node::Block { .. }) => {
                    out.insert(n);
                }
                Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
                Some(Node::Blend { body, .. }) => todo.push(*body),
                None => {}
            }
        }
        out
    }

    /// The shape a report describes: the one shown, else the last.
    #[must_use]
    pub fn shown(&self) -> Option<usize> {
        self.show.or_else(|| self.nodes.len().checked_sub(1))
    }

    /// Whether the case runs with the NURBS switch on ([`NURBS`]).
    #[must_use]
    pub fn nurbs(&self) -> bool {
        matches!(self.point.get(NURBS), Some(Value::Text(t)) if t == "on")
    }

    /// The node whose inputs the NURBS switch converts and those inputs, once each in order:
    /// the shown shape and its operands (a Boolean's two, a blend's body). `None` for a
    /// primitive shown, or no shape: there is no final operation to run on NURBS inputs.
    #[must_use]
    pub fn final_operation(&self) -> Option<(usize, Vec<usize>)> {
        let n = self.shown()?;
        let inputs = match self.nodes.get(n)? {
            Node::Boolean { a, b, .. } if a == b => vec![*a],
            Node::Boolean { a, b, .. } => vec![*a, *b],
            Node::Blend { body, .. } => vec![*body],
            Node::Cylinder { .. } | Node::Sphere { .. } | Node::Block { .. } => return None,
        };
        Some((n, inputs))
    }
}

#[cfg(test)]
mod tests {
    use super::{Sweep, Value};
    use std::collections::BTreeMap;

    #[test]
    fn a_grid_is_every_combination() {
        let mut axes = BTreeMap::new();
        axes.insert("a".to_string(), vec![Value::Num(1.0), Value::Num(2.0)]);
        axes.insert(
            "b".to_string(),
            vec![
                Value::Text("x".into()),
                Value::Text("y".into()),
                Value::Text("z".into()),
            ],
        );
        let s = Sweep {
            name: "g".into(),
            axes,
        };
        let p: Vec<_> = s.points().collect();
        assert_eq!(s.size(), Some(6));
        assert_eq!(p.len(), 6);
        assert_eq!(
            p.get(1).and_then(|q| q.get("b")),
            Some(&Value::Text("y".into()))
        );
        assert_eq!(p.get(5).and_then(|q| q.get("a")), Some(&Value::Num(2.0)));
    }

    #[test]
    fn a_grid_too_big_to_count_is_not_expanded() {
        // 2^16 values on each of four axes: 2^64 points, past usize; the first is
        // given at once, nothing is collected.
        let values: Vec<Value> = (0..1 << 16).map(|i| Value::Num(f64::from(i))).collect();
        let axes: BTreeMap<String, Vec<Value>> = ["a", "b", "c", "d"]
            .iter()
            .map(|k| ((*k).to_string(), values.clone()))
            .collect();
        let s = Sweep {
            name: "g".into(),
            axes,
        };
        assert_eq!(s.size(), None);
        assert_eq!(s.points().take(3).count(), 3);
        // an empty axis: no points
        let mut axes = BTreeMap::new();
        axes.insert("a".to_string(), Vec::new());
        let s = Sweep {
            name: "e".into(),
            axes,
        };
        assert_eq!((s.size(), s.points().count()), (Some(0), 0));
    }
}
