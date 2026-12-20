// Written for solidcorex. Apache-2.0.
//! The Rhai host: the functions a case script may call, and [`load`], which runs a script at
//! a point and returns the [`Case`] it declared.
//!
//! A script reaches nothing but what is registered here: no file modules, no clock, no
//! platform maths. The trigonometry is `scx_num::fmath`'s, so a script gives the same numbers
//! on every platform, the browser included. The engine's operation, depth and size limits
//! stop a runaway script with an error, not a hang.
//!
//! The functions (lengths in mm, angles in degrees where the name says `deg`):
//! - `describe(name, about)` (`case` is a word Rhai keeps);
//! - `param(name, default, #{min, max, unit})` gives a number, `choice(name, default,
//!   [options])` a string: the point's value, else the default;
//! - `frame(origin, z)` and `frame(origin, z, x)`, each an array of three numbers;
//! - `cylinder(frame, radius, height)`, `sphere(frame, radius)` (poles on the frame's z, seam
//!   through its x), `box(frame, sx, sy, sz)`;
//! - `union(a, b)`, `subtract(a, b)`, `intersect(a, b)`;
//! - `between(a, b)`: the edges between faces descended from `a` and faces descended from
//!   `b`, chosen by origin when the blend runs, never by index;
//! - `in_plane(a, point, normal)`: the edges of the plane faces descended from `a` that lie
//!   in the plane through `point` square to `normal` (PF5895: a box's top edges);
//! - `round(body, edges, radius)`, `chamfer(body, edges, distance)`, the edges `between`
//!   or `in_plane`;
//! - `expect(shape, #{check: "clean", faces, edges, vertices})`, `show(shape)`;
//! - `sweep(name, #{param: [values]})`, `steps(lo, hi, n)`, `gate(#{param: value})`;
//! - `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sqrt`, `hypot`, `sin_deg`,
//!   `cos_deg`, `pi()`.
//!
//! Every case also has the standard parameter `nurbs` ([`crate::case::NURBS`]), declared by
//! the lab after the script runs: a script never declares or reads it.

use std::collections::BTreeMap;
use std::fmt;
use std::rc::Rc;
use std::sync::{Mutex, PoisonError};

use rhai::packages::{
    BasicArrayPackage, BasicMapPackage, CorePackage, LogicPackage, MoreStringPackage, Package,
};
use rhai::{Array, Dynamic, Engine, EvalAltResult, ImmutableString, Map, Position};
use scx_num::fmath;

use crate::case::{
    BlendKind, Case, Edges, Expect, NURBS, Node, Op, Param, Place, Point, Range, Sweep, Value,
};

/// The most operations one script run may take.
const MAX_OPERATIONS: u64 = 5_000_000;

/// The most points a sweep may hold: a host limit on the work a script can ask of the
/// runner, checked from the axes' lengths before any point is made.
pub const MAX_SWEEP_POINTS: usize = 1 << 16;

/// A shape of the recipe, as a script holds it.
#[derive(Debug, Clone, Copy)]
struct Shape(usize);

/// The edges a blend takes, as a script holds them (`between`, `in_plane`).
#[derive(Debug, Clone, Copy)]
struct Joint(Edges);

/// Why a script did not declare a case.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScriptError {
    /// What went wrong.
    pub message: String,
    /// The line, from 1, when known.
    pub line: Option<usize>,
    /// The column, from 1, when known.
    pub column: Option<usize>,
}

impl fmt::Display for ScriptError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.line, self.column) {
            (Some(l), Some(c)) => write!(f, "{l}:{c}: {}", self.message),
            (Some(l), None) => write!(f, "{l}: {}", self.message),
            _ => f.write_str(&self.message),
        }
    }
}

impl std::error::Error for ScriptError {}

impl ScriptError {
    fn at(message: String, pos: Position) -> Self {
        Self {
            message,
            line: pos.line(),
            column: pos.position(),
        }
    }

    fn plain(message: String) -> Self {
        Self {
            message,
            line: None,
            column: None,
        }
    }
}

type Fallible<T> = Result<T, Box<EvalAltResult>>;

fn fail<T>(message: String) -> Fallible<T> {
    Err(message.into())
}

/// A number from a script value: a float, or an integer taken as one.
fn num(d: &Dynamic, what: &str) -> Fallible<f64> {
    if let Ok(x) = d.as_float() {
        Ok(x)
    } else if let Ok(i) = d.as_int() {
        Ok(i as f64)
    } else {
        fail(format!("{what}: not a number ({})", d.type_name()))
    }
}

fn finite(x: f64, what: &str) -> Fallible<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        fail(format!("{what}: not finite"))
    }
}

fn vec3(a: &Array, what: &str) -> Fallible<[f64; 3]> {
    match a.as_slice() {
        [x, y, z] => Ok([
            finite(num(x, what)?, what)?,
            finite(num(y, what)?, what)?,
            finite(num(z, what)?, what)?,
        ]),
        _ => fail(format!("{what}: not three numbers")),
    }
}

/// A point's value from a script value.
fn value(d: &Dynamic, what: &str) -> Fallible<Value> {
    if d.is_string() {
        Ok(Value::Text(d.to_string()))
    } else {
        Ok(Value::Num(finite(num(d, what)?, what)?))
    }
}

/// A frame's x hint when the script gives none: the world x axis, or y where z is near x.
fn hint(z: [f64; 3]) -> [f64; 3] {
    let len = fmath::hypot(fmath::hypot(z[0], z[1]), z[2]);
    if len > 0.0 && (z[0] / len).abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    }
}

/// What a script run builds up.
#[derive(Default)]
struct State {
    case: Case,
    /// The point asked for.
    asked: Point,
}

impl State {
    fn push(&mut self, node: Node) -> Shape {
        self.case.nodes.push(node);
        Shape(self.case.nodes.len() - 1)
    }

    fn known(&self, s: Shape) -> Fallible<usize> {
        if s.0 < self.case.nodes.len() {
            Ok(s.0)
        } else {
            fail(format!("shape {} is not of this case", s.0))
        }
    }

    fn declare(&mut self, p: Param) -> Fallible<Value> {
        if self.case.params.iter().any(|q| q.name == p.name) {
            return fail(format!("param {}: declared twice", p.name));
        }
        if !p.admits(&p.default) {
            return fail(format!(
                "param {}: default {} outside its range",
                p.name,
                p.default.text()
            ));
        }
        let v = self
            .asked
            .get(&p.name)
            .cloned()
            .unwrap_or_else(|| p.default.clone());
        if !p.admits(&v) {
            return fail(format!(
                "param {} = {}: outside its range",
                p.name,
                v.text()
            ));
        }
        self.case.point.insert(p.name.clone(), v.clone());
        self.case.params.push(p);
        Ok(v)
    }
}

fn expect_of(node: usize, m: &Map) -> Fallible<Expect> {
    let mut e = Expect {
        node,
        ..Expect::default()
    };
    for (k, v) in m {
        match k.as_str() {
            "check" => match v.to_string().as_str() {
                "clean" => e.clean = true,
                other => return fail(format!("expect check: {other} is not \"clean\"")),
            },
            "faces" | "edges" | "vertices" => {
                let n = v
                    .as_int()
                    .ok()
                    .and_then(|i| usize::try_from(i).ok())
                    .ok_or_else(|| format!("expect {k}: not a count"))?;
                match k.as_str() {
                    "faces" => e.faces = Some(n),
                    "edges" => e.edges = Some(n),
                    _ => e.vertices = Some(n),
                }
            }
            other => return fail(format!("expect: no key {other}")),
        }
    }
    Ok(e)
}

fn values(d: &Dynamic, what: &str) -> Fallible<Vec<Value>> {
    let Some(a) = d.read_lock::<Array>() else {
        return fail(format!("{what}: not a list"));
    };
    a.iter().map(|v| value(v, what)).collect()
}

fn point_of(m: &Map) -> Fallible<Point> {
    m.iter()
        .map(|(k, v)| Ok((k.to_string(), value(v, k)?)))
        .collect()
}

#[allow(clippy::too_many_lines)]
fn engine(state: &Rc<Mutex<State>>) -> Engine {
    let mut e = Engine::new_raw();
    for module in [
        CorePackage::new().as_shared_module(),
        LogicPackage::new().as_shared_module(),
        BasicArrayPackage::new().as_shared_module(),
        BasicMapPackage::new().as_shared_module(),
        MoreStringPackage::new().as_shared_module(),
    ] {
        e.register_global_module(module);
    }
    e.set_max_operations(MAX_OPERATIONS)
        .set_max_call_levels(64)
        .set_max_expr_depths(64, 32)
        .set_max_string_size(1 << 16)
        .set_max_array_size(1 << 16)
        .set_max_map_size(1 << 12);
    e.on_print(|_| {});
    e.on_debug(|_, _, _| {});
    e.register_type_with_name::<Shape>("Shape")
        .register_type_with_name::<Joint>("Joint")
        .register_type_with_name::<Place>("Frame");

    // Maths: scx's own, the same bits on every platform.
    e.register_fn("sin", fmath::sin)
        .register_fn("cos", fmath::cos)
        .register_fn("tan", fmath::tan)
        .register_fn("asin", fmath::asin)
        .register_fn("acos", fmath::acos)
        .register_fn("atan", fmath::atan)
        .register_fn("atan2", fmath::atan2)
        .register_fn("hypot", fmath::hypot)
        .register_fn("sqrt", f64::sqrt)
        .register_fn("sin_deg", |d: f64| fmath::sin(d.to_radians()))
        .register_fn("cos_deg", |d: f64| fmath::cos(d.to_radians()))
        .register_fn("pi", || core::f64::consts::PI)
        .register_fn("steps", |lo: f64, hi: f64, n: i64| -> Fallible<Array> {
            match n {
                1 => Ok(vec![Dynamic::from_float(lo)]),
                2..=10_000 => {
                    let k = (n - 1) as f64;
                    Ok((0..n)
                        .map(|i| Dynamic::from_float(lo + (hi - lo) * (i as f64) / k))
                        .collect())
                }
                _ => fail(format!("steps: {n} steps")),
            }
        });

    let s = Rc::clone(state);
    e.register_fn(
        "describe",
        move |name: ImmutableString, about: ImmutableString| {
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            st.case.name = name.to_string();
            st.case.about = about.to_string();
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "param",
        move |name: ImmutableString, default: Dynamic, opts: Map| -> Fallible<f64> {
            let get = |k: &str| opts.get(k).map(|d| num(d, k)).transpose();
            let (Some(min), Some(max)) = (get("min")?, get("max")?) else {
                return fail(format!("param {name}: needs min and max"));
            };
            let unit = opts
                .get("unit")
                .map_or_else(String::new, ToString::to_string);
            let p = Param {
                name: name.to_string(),
                default: Value::Num(num(&default, &name)?),
                range: Range::Number { min, max, unit },
            };
            match s
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .declare(p)?
            {
                Value::Num(x) => Ok(x),
                Value::Text(t) => fail(format!("param {name}: {t} is not a number")),
            }
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "choice",
        move |name: ImmutableString,
              default: ImmutableString,
              options: Array|
              -> Fallible<ImmutableString> {
            let options: Vec<String> = options.iter().map(ToString::to_string).collect();
            let p = Param {
                name: name.to_string(),
                default: Value::Text(default.to_string()),
                range: Range::Choice(options),
            };
            match s
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .declare(p)?
            {
                Value::Text(t) => Ok(t.into()),
                Value::Num(x) => fail(format!("choice {name}: {x} is not an option")),
            }
        },
    );

    e.register_fn("frame", |o: Array, z: Array| -> Fallible<Place> {
        let z = vec3(&z, "frame z")?;
        Ok(Place {
            origin: vec3(&o, "frame origin")?,
            z,
            x: hint(z),
        })
    });
    e.register_fn("frame", |o: Array, z: Array, x: Array| -> Fallible<Place> {
        Ok(Place {
            origin: vec3(&o, "frame origin")?,
            z: vec3(&z, "frame z")?,
            x: vec3(&x, "frame x")?,
        })
    });

    let s = Rc::clone(state);
    e.register_fn(
        "cylinder",
        move |at: Place, radius: Dynamic, height: Dynamic| -> Fallible<Shape> {
            let node = Node::Cylinder {
                at,
                radius: finite(num(&radius, "radius")?, "radius")?,
                height: finite(num(&height, "height")?, "height")?,
            };
            Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "sphere",
        move |at: Place, radius: Dynamic| -> Fallible<Shape> {
            let node = Node::Sphere {
                at,
                radius: finite(num(&radius, "radius")?, "radius")?,
            };
            Ok(s.lock().unwrap_or_else(PoisonError::into_inner).push(node))
        },
    );
    let s = Rc::clone(state);
    e.register_fn(
        "box",
        move |at: Place, x: Dynamic, y: Dynamic, z: Dynamic| -> Fallible<Shape> {
            let size = [
                finite(num(&x, "box x")?, "box x")?,
                finite(num(&y, "box y")?, "box y")?,
                finite(num(&z, "box z")?, "box z")?,
            ];
            Ok(s.lock()
                .unwrap_or_else(PoisonError::into_inner)
                .push(Node::Block { at, size }))
        },
    );
    for (name, op) in [
        ("union", Op::Union),
        ("subtract", Op::Subtract),
        ("intersect", Op::Intersect),
    ] {
        let s = Rc::clone(state);
        e.register_fn(name, move |a: Shape, b: Shape| -> Fallible<Shape> {
            let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
            let (a, b) = (st.known(a)?, st.known(b)?);
            Ok(st.push(Node::Boolean { op, a, b }))
        });
    }
    e.register_fn("between", |a: Shape, b: Shape| {
        Joint(Edges::Between(a.0, b.0))
    });
    e.register_fn(
        "in_plane",
        |of: Shape, point: Array, normal: Array| -> Fallible<Joint> {
            let point = vec3(&point, "in_plane point")?;
            let normal = vec3(&normal, "in_plane normal")?;
            if normal.iter().all(|c| *c == 0.0) {
                return fail("in_plane: the normal is zero".to_string());
            }
            Ok(Joint(Edges::InPlane {
                of: of.0,
                point,
                normal,
            }))
        },
    );
    for (name, kind) in [("round", BlendKind::Round), ("chamfer", BlendKind::Chamfer)] {
        let s = Rc::clone(state);
        e.register_fn(
            name,
            move |body: Shape, joint: Joint, size: Dynamic| -> Fallible<Shape> {
                let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
                let body = st.known(body)?;
                for n in joint.0.shapes() {
                    st.known(Shape(n))?;
                }
                let from = joint.0;
                let size = finite(num(&size, "blend size")?, "blend size")?;
                Ok(st.push(Node::Blend {
                    body,
                    from,
                    kind,
                    size,
                }))
            },
        );
    }

    let s = Rc::clone(state);
    e.register_fn("expect", move |shape: Shape, m: Map| -> Fallible<()> {
        let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
        let node = st.known(shape)?;
        let ex = expect_of(node, &m)?;
        st.case.expects.push(ex);
        Ok(())
    });
    let s = Rc::clone(state);
    e.register_fn("show", move |shape: Shape| -> Fallible<()> {
        let mut st = s.lock().unwrap_or_else(PoisonError::into_inner);
        st.case.show = Some(st.known(shape)?);
        Ok(())
    });
    let s = Rc::clone(state);
    e.register_fn(
        "sweep",
        move |name: ImmutableString, m: Map| -> Fallible<()> {
            let axes = m
                .iter()
                .map(|(k, v)| Ok((k.to_string(), values(v, k)?)))
                .collect::<Fallible<BTreeMap<_, _>>>()?;
            s.lock()
                .unwrap_or_else(PoisonError::into_inner)
                .case
                .sweeps
                .push(Sweep {
                    name: name.to_string(),
                    axes,
                });
            Ok(())
        },
    );
    let s = Rc::clone(state);
    e.register_fn("gate", move |m: Map| -> Fallible<()> {
        let p = point_of(&m)?;
        s.lock()
            .unwrap_or_else(PoisonError::into_inner)
            .case
            .gates
            .push(p);
        Ok(())
    });
    e
}

/// Runs `source` at `point` and returns the case it declares: its parameters (with the values
/// used), recipe, expectations, sweeps and gates. No kernel work is done.
///
/// # Errors
///
/// A [`ScriptError`] for a script that does not parse, fails or runs past its limits, a
/// value outside a parameter's range, or a point naming a parameter the script does not
/// declare. Sweep and gate points are checked the same way.
pub fn load(source: &str, point: &Point) -> Result<Case, ScriptError> {
    let state = Rc::new(Mutex::new(State {
        asked: point.clone(),
        ..State::default()
    }));
    let engine = engine(&state);
    let ast = engine
        .compile(source)
        .map_err(|e| ScriptError::at(e.err_type().to_string(), e.position()))?;
    engine
        .run_ast(&ast)
        .map_err(|e| ScriptError::at(e.unwrap_inner().to_string(), e.position()))?;
    drop(engine);
    // the standard parameter, last (a script that declares it itself is refused: twice)
    state
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .declare(Param {
            name: NURBS.to_string(),
            default: Value::Text("off".to_string()),
            range: Range::Choice(vec!["off".to_string(), "on".to_string()]),
        })
        .map_err(|e| ScriptError::plain(e.to_string()))?;
    let case = Rc::try_unwrap(state)
        .map_err(|_| ScriptError::plain("the script's state is still held".to_string()))?
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner)
        .case;
    let unknown = |p: &Point| {
        p.keys()
            .find(|k| !case.params.iter().any(|q| &q.name == *k))
            .cloned()
    };
    if let Some(k) = unknown(point) {
        return Err(ScriptError::plain(format!("no parameter {k}")));
    }
    // Gate points one by one; a sweep axis by axis, its values checked where they are
    // declared, and its size (the product of its axes' lengths) checked before any point
    // is made: a sweep is streamed later, never expanded here.
    let check = |k: &str, v: &Value| -> Result<(), ScriptError> {
        match case.params.iter().find(|q| q.name == k) {
            None => Err(ScriptError::plain(format!(
                "a sweep or gate names no parameter {k}"
            ))),
            Some(p) if !p.admits(v) => Err(ScriptError::plain(format!(
                "a sweep or gate point {k} = {}: outside its range",
                v.text()
            ))),
            Some(_) => Ok(()),
        }
    };
    for g in &case.gates {
        for (k, v) in g {
            check(k, v)?;
        }
    }
    // Each key is checked before its values (an undeclared name with no values would
    // otherwise pass unseen), and a sweep with no axes or an empty axis is refused: it
    // would run no point, or only the base point, and read as a pass (t2 1218zzDJ).
    for s in &case.sweeps {
        if s.axes.is_empty() {
            return Err(ScriptError::plain(format!("sweep {}: no axes", s.name)));
        }
        for (k, values) in &s.axes {
            if !case.params.iter().any(|q| &q.name == k) {
                return Err(ScriptError::plain(format!(
                    "a sweep or gate names no parameter {k}"
                )));
            }
            if values.is_empty() {
                return Err(ScriptError::plain(format!(
                    "sweep {}: axis {k} has no values",
                    s.name
                )));
            }
            for v in values {
                check(k, v)?;
            }
        }
        if s.size().is_none_or(|n| n > MAX_SWEEP_POINTS) {
            return Err(ScriptError::plain(format!(
                "sweep {}: more than {MAX_SWEEP_POINTS} points",
                s.name
            )));
        }
    }
    if case.name.is_empty() {
        return Err(ScriptError::plain("no describe(name, about)".to_string()));
    }
    Ok(case)
}
