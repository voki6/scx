// Written for solidcorex. Apache-2.0.
//! The NURBS switch's report (PF5895): with the standard parameter `nurbs` on
//! ([`crate::case::NURBS`]), every input body of the case's final operation is converted to its
//! NURBS form just before it, and the run says what each conversion did, face by face, so no
//! surface is approximated, or left as it was, without the report saying so.
//!
//! Each kernel converts with its own existing conversion; the lab adds none:
//! - scx: [`scx_bodyq::nurbs_twin`], each analytic or procedural face's surface rewritten as
//!   its exact NURBS image over the face's uv box, ids kept. It rewrites surfaces only: the
//!   edge curves stay in their own form (lines, circles), counted in
//!   [`Converted::curves_left`]. A face it keeps (a sweep with no exact net, no bounded uv
//!   box, a box past one turn) is listed in [`Converted::inexact`] with why.
//! - the pin: `SmApiTurnToNurbs` (`solidcore::topology::api_files::turn_to_nurbs`), surfaces
//!   and edge curves. Analytic surfaces and lines and conics become their exact NURBS forms;
//!   a procedural blend or ball patch takes its fitted net, an offset surface and a curve
//!   with no B-spline form (an intersection curve) an approximation: each such face is listed
//!   in [`Converted::inexact`], and such curves counted in [`Converted::curves_left`]
//!   (scx-lab-pin).
//!
//! The same JSON on both sides: `nurbs: {node, exact, error, inputs: [...]}`.

use crate::json::Json;

/// What the conversion did to one input body.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Converted {
    /// The input's node.
    pub node: usize,
    /// Its faces.
    pub faces: usize,
    /// Faces whose surface is now its exact NURBS form.
    pub exact: usize,
    /// Faces whose surface was NURBS already (each is its own form).
    pub already: usize,
    /// Faces not converted exactly, each by id (the kernel's own) with why: left in their
    /// own form, or (the pin) given an approximate NURBS.
    pub inexact: Vec<(String, String)>,
    /// Its edges.
    pub edges: usize,
    /// Edges whose curve is not an exact NURBS form of the curve after the conversion: left
    /// in its own form (scx) or approximated (the pin).
    pub curves_left: usize,
}

impl Converted {
    /// The input's report as JSON.
    #[must_use]
    pub fn json(&self) -> Json {
        let inexact: Vec<Json> = self
            .inexact
            .iter()
            .map(|(f, why)| {
                Json::obj()
                    .with("face", f.as_str())
                    .with("why", why.as_str())
            })
            .collect();
        Json::obj()
            .with("node", self.node)
            .with("faces", self.faces)
            .with("exact", self.exact)
            .with("already", self.already)
            .with("inexact", inexact)
            .with("edges", self.edges)
            .with("curves_left", self.curves_left)
    }
}

/// What the switch did before the final operation.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Conversion {
    /// The final operation's node.
    pub node: usize,
    /// Each input converted, in the operation's order.
    pub inputs: Vec<Converted>,
    /// Why the conversion failed, where it did (the final operation is then not made).
    pub error: Option<String>,
}

impl Conversion {
    /// Whether every face of every input now carries the exact NURBS form of its surface:
    /// no error and no face left or approximated. Edge curves are reported apart
    /// ([`Converted::curves_left`]).
    #[must_use]
    pub fn exact(&self) -> bool {
        self.error.is_none() && self.inputs.iter().all(|c| c.inexact.is_empty())
    }

    /// The report as JSON (module docs).
    #[must_use]
    pub fn json(&self) -> Json {
        let inputs: Vec<Json> = self.inputs.iter().map(Converted::json).collect();
        Json::obj()
            .with("node", self.node)
            .with("exact", self.exact())
            .with("error", self.error.clone())
            .with("inputs", inputs)
    }
}
