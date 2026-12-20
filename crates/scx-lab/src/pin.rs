// Written for solidcorex. Apache-2.0.
//! Pinned cases: a case at chosen parameters whose body a person approved in the viewer,
//! recorded, and the comparison of a rebuild with it (Brett, 12-19: "select specific cases,
//! run them with the viewer to allow a user to human-verify it, then record that output body
//! ... if any of the edges exceed the toleranced comparison, it fails").
//!
//! **The file.** Header lines `key: value` (the case, its script's path from the crate, each
//! parameter, the mode, the kernel's sha, the resolution the body was built at, any extra
//! allowance and who approved it), then `body:` and the body as scx-record's text record
//! ([`scx_record::write_text`]), which keeps every bit and reads back to the same body. Each
//! field is given once (a parameter once by name); an unknown or repeated one is refused.
//!
//! **The header is authoritative.** The body is read at the header's resolution: the record
//! stores no second value to check it against, so an edited `resolution:` line gives a body
//! at the edited resolution. The approved file is trusted as written; it is reviewed as a
//! whole when it is committed.
//!
//! **An edge's tolerance** (Brett, 12-19) is the resolution its body was built at: scx builds
//! every edge to agree within it. Whether a rebuilt edge does stay within it is the kernel's
//! validity check and its unit tests' to prove, not the lab's; the lab fails only when the
//! geometry has really changed.
//!
//! **The comparison** ([`compare`]). The face, edge and vertex counts and the faces' surface
//! kinds must be the same. The reach is the recorded body's resolution plus the rebuilt
//! body's (twice the resolution when both were built at the same) plus the approved
//! [`Allowance`] (finite, 0 or more; 0 unless given), and must be finite. Two edges match
//! when they are proved within the reach of each other ([`crate::gap`]: every span covered by
//! a bound, never sampled). The edges are then paired one to one (a maximum matching), so
//! one rebuilt edge never stands for two recorded ones. The rebuild **holds** when every
//! edge is paired by proved matches; it **fails** when no pairing covers every edge even
//! counting the pairs not yet decided (the counts or kinds differ, or an edge is proved
//! apart from every candidate); else it is **inconclusive** (the work budget ran out first),
//! which the gate counts as not holding. The report names each unpaired edge by id with its
//! nearest edge of the other body and their sampled distance (a diagnostic), and the proof
//! of distance where there is one. Ids are not compared: the kernel may number a rebuilt
//! body otherwise.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_record::Limits;

use crate::case::{Point, Value};
use crate::gap::{Gap, Track, WORK, Witness, gap};
use crate::json::Json;
use crate::run::{Mode, counts, surfaces};

/// The header's fields other than `param`, each given exactly once.
const FIELDS: [&str; 7] = [
    "case",
    "script",
    "mode",
    "sha",
    "resolution",
    "allowance",
    "approved",
];

/// An extra allowance over the two bodies' resolutions, in mm: finite and 0 or more.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default)]
pub struct Allowance(f64);

impl Allowance {
    /// None.
    pub const NONE: Self = Self(0.0);

    /// `mm`, when it is finite and 0 or more.
    #[must_use]
    pub fn new(mm: f64) -> Option<Self> {
        // + 0.0 writes -0 as 0
        (mm.is_finite() && mm >= 0.0).then_some(Self(mm + 0.0))
    }

    /// The allowance read from text (a number of mm), when it is one [`Allowance::new`] takes.
    #[must_use]
    pub fn parse(text: &str) -> Option<Self> {
        text.trim().parse().ok().and_then(Self::new)
    }

    /// In mm.
    #[must_use]
    pub const fn mm(self) -> f64 {
        self.0
    }
}

/// A pinned case.
#[derive(Debug, Clone)]
pub struct Pin {
    /// The case's name.
    pub case: String,
    /// Its script, from the lab crate's directory (`cases/<name>.rhai`).
    pub script: String,
    /// The parameters it was approved at, every one.
    pub point: Point,
    /// The mode it was built under.
    pub mode: Mode,
    /// The kernel's commit it was built by.
    pub sha: String,
    /// An allowance added to every edge's reach (0 unless given).
    pub allowance: Allowance,
    /// Who approved it, and when.
    pub approved: String,
    /// The body approved.
    pub body: Brep,
}

/// Why a pin file does not read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PinError(pub String);

impl core::fmt::Display for PinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for PinError {}

/// A body's resolution in mm.
#[must_use]
pub fn resolution(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

impl Pin {
    /// The pin as its file's text.
    ///
    /// # Errors
    ///
    /// The record's, for a body it cannot write.
    pub fn to_text(&self) -> Result<String, PinError> {
        let body = scx_record::write_text(&self.body).map_err(|e| PinError(format!("{e:?}")))?;
        let mut out =
            String::from("# scx-lab pinned case: a body a person approved in the viewer\n");
        let _ = writeln!(out, "case: {}\nscript: {}", self.case, self.script);
        for (k, v) in &self.point {
            let _ = match v {
                Value::Num(x) => writeln!(out, "param: {k} num {x:?}"),
                Value::Text(s) => writeln!(out, "param: {k} text {s}"),
            };
        }
        let _ = write!(
            out,
            "mode: {}\nsha: {}\nresolution: {:?}\nallowance: {:?}\napproved: {}\nbody:\n{body}",
            self.mode.name(),
            self.sha,
            resolution(&self.body),
            self.allowance.mm(),
            self.approved
        );
        Ok(out)
    }

    /// The pin a file's text holds.
    ///
    /// # Errors
    ///
    /// A missing, repeated, unknown or malformed header line (a parameter named twice
    /// included), an allowance that is not finite and 0 or more, or a body record that does
    /// not read at the header's resolution.
    pub fn parse(text: &str) -> Result<Self, PinError> {
        let bad = |what: &str| PinError(format!("pin: {what}"));
        let (head, body) = text.split_once("\nbody:\n").ok_or_else(|| bad("no body"))?;
        let mut fields: BTreeMap<&str, &str> = BTreeMap::new();
        let mut point = Point::new();
        for line in head.lines().filter(|l| !l.starts_with('#')) {
            let (k, v) = line.split_once(": ").ok_or_else(|| bad(line))?;
            if k == "param" {
                let mut w = v.splitn(3, ' ');
                let (name, kind, value) = (w.next(), w.next(), w.next());
                let value = match (kind, value) {
                    (Some("num"), Some(x)) => Value::Num(x.parse().map_err(|_| bad(line))?),
                    (Some("text"), Some(s)) => Value::Text(s.to_string()),
                    _ => return Err(bad(line)),
                };
                let name = name.filter(|n| !n.is_empty()).ok_or_else(|| bad(line))?;
                if point.insert(name.to_string(), value).is_some() {
                    return Err(bad(&format!("param {name} given twice")));
                }
            } else if !FIELDS.contains(&k) {
                return Err(bad(&format!("no field {k}")));
            } else if fields.insert(k, v).is_some() {
                return Err(bad(&format!("{k} given twice")));
            }
        }
        let get = |k: &str| {
            fields
                .get(k)
                .copied()
                .ok_or_else(|| bad(&format!("no {k}")))
        };
        let res: f64 = get("resolution")?.parse().map_err(|_| bad("resolution"))?;
        let res = Resolution::new(Length::from_mm(res)).ok_or_else(|| bad("resolution"))?;
        let doc = Document::with_resolution(res);
        let body = scx_record::read_text(body, &doc, Limits::DEFAULT)
            .map_err(|e| PinError(format!("pin body: {e:?}")))?;
        Ok(Self {
            case: get("case")?.to_string(),
            script: get("script")?.to_string(),
            point,
            mode: Mode::named(get("mode")?).ok_or_else(|| bad("mode"))?,
            sha: get("sha")?.to_string(),
            allowance: Allowance::parse(get("allowance")?)
                .ok_or_else(|| bad("allowance: not a finite length, 0 or more"))?,
            approved: get("approved")?.to_string(),
            body,
        })
    }
}

/// What a comparison found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// Every edge paired with one proved within reach, counts and kinds the same.
    Holds,
    /// No pairing covers every edge, or the counts or kinds differ.
    Fails,
    /// Not decided before the work budget ran out.
    Inconclusive,
}

impl Verdict {
    /// Its name in reports.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Holds => "holds",
            Self::Fails => "fails",
            Self::Inconclusive => "inconclusive",
        }
    }
}

/// An edge left unpaired, or paired only by a match not yet proved.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeDiff {
    /// The edge's id in its own body (the recorded one, or the rebuilt one for an extra
    /// edge).
    pub edge: u32,
    /// The nearest edge of the other body by sampled distance, if it has any.
    pub nearest: Option<u32>,
    /// Their sampled two-sided distance, in mm (a diagnostic; infinite with none).
    pub distance: f64,
    /// A point proved past the reach from that nearest edge, where one was found.
    pub apart: Option<Witness>,
}

/// A rebuild compared with its pin.
#[derive(Debug, Clone, PartialEq)]
pub struct Comparison {
    /// What it found.
    pub verdict: Verdict,
    /// The recorded body's resolution, then the rebuilt one's, in mm.
    pub resolutions: [f64; 2],
    /// The allowance added.
    pub allowance: Allowance,
    /// The reach: an edge matches one within it (the two resolutions and the allowance).
    pub reach: f64,
    /// The recorded body's face, edge and vertex counts, then the rebuilt one's.
    pub counts: [[usize; 3]; 2],
    /// The recorded body's faces by surface kind, then the rebuilt one's.
    pub surfaces: [BTreeMap<String, usize>; 2],
    /// The recorded edges no pairing covers, by id.
    pub moved: Vec<EdgeDiff>,
    /// The rebuilt edges no pairing covers, by id.
    pub extra: Vec<EdgeDiff>,
    /// The recorded edges paired only through matches not yet proved (inconclusive).
    pub unresolved: Vec<EdgeDiff>,
    /// The pairs in the largest one-to-one pairing of edges by proved matches only, whatever
    /// the verdict: the moved, extra and unresolved lists follow the verdict (a count or kind
    /// difference fails first, and moved and extra come from the pairing that counts the
    /// matches not yet decided too), so only this says what was proved.
    pub proved: usize,
    /// The largest sampled distance between paired edges (a diagnostic).
    pub worst: f64,
    /// The work charged.
    pub work: u64,
}

impl Comparison {
    /// Whether the rebuild holds.
    #[must_use]
    pub fn holds(&self) -> bool {
        self.verdict == Verdict::Holds
    }

    /// Whether proved matches alone pair every edge of each body with one of the other's, one
    /// to one ([`Self::proved`] is both bodies' edge count), whatever the verdict: the edges
    /// agree though the counts of faces or vertices, or the faces' kinds, may not.
    #[must_use]
    pub fn proved_covers_both(&self) -> bool {
        self.proved == self.counts[0][1] && self.proved == self.counts[1][1]
    }

    /// The comparison as a JSON object.
    #[must_use]
    pub fn json(&self) -> Json {
        let diffs = |list: &[EdgeDiff]| {
            list.iter()
                .map(|d| {
                    let mut j = Json::obj()
                        .with("edge", u64::from(d.edge))
                        .with("nearest", d.nearest.map(u64::from))
                        .with("sampled_distance", d.distance);
                    if let Some(w) = d.apart {
                        j = j.with(
                            "apart",
                            Json::obj()
                                .with("on", if w.side == 0 { "edge" } else { "nearest" })
                                .with("t", w.t)
                                .with("point", w.point.to_vec())
                                .with("radius", w.radius)
                                .with("at_least", w.at_least),
                        );
                    }
                    j
                })
                .collect::<Vec<_>>()
        };
        let kinds = |m: &BTreeMap<String, usize>| {
            Json::Obj(m.iter().map(|(k, v)| (k.clone(), Json::from(*v))).collect())
        };
        Json::obj()
            .with("verdict", self.verdict.name())
            .with("holds", self.holds())
            .with("resolutions", self.resolutions.to_vec())
            .with("allowance", self.allowance.mm())
            .with("reach", self.reach)
            .with(
                "counts",
                vec![self.counts[0].to_vec(), self.counts[1].to_vec()]
                    .into_iter()
                    .map(Json::from)
                    .collect::<Vec<_>>(),
            )
            .with(
                "surfaces",
                vec![kinds(&self.surfaces[0]), kinds(&self.surfaces[1])],
            )
            .with("moved", diffs(&self.moved))
            .with("extra", diffs(&self.extra))
            .with("unresolved", diffs(&self.unresolved))
            .with("proved_pairs", self.proved)
            .with("proved_covers_both", self.proved_covers_both())
            .with("worst_sampled", self.worst)
            .with("work", self.work)
    }
}

/// A maximum matching of `n` left items to right items over `adj` (each left item's
/// candidates), by augmenting paths: the right item each left one is paired with.
pub(crate) fn matching(adj: &[Vec<usize>], right: usize) -> Vec<Option<usize>> {
    fn augment(
        u: usize,
        adj: &[Vec<usize>],
        seen: &mut [bool],
        owner: &mut [Option<usize>],
    ) -> bool {
        for &v in adj.get(u).map_or(&[][..], Vec::as_slice) {
            if seen.get(v).copied().unwrap_or(true) {
                continue;
            }
            if let Some(s) = seen.get_mut(v) {
                *s = true;
            }
            let free = match owner.get(v).copied().flatten() {
                None => true,
                Some(w) => augment(w, adj, seen, owner),
            };
            if free {
                if let Some(o) = owner.get_mut(v) {
                    *o = Some(u);
                }
                return true;
            }
        }
        false
    }
    let mut owner: Vec<Option<usize>> = vec![None; right];
    for u in 0..adj.len() {
        let mut seen = vec![false; right];
        augment(u, adj, &mut seen, &mut owner);
    }
    let mut of = vec![None; adj.len()];
    for (v, u) in owner.iter().enumerate() {
        if let Some(slot) = u.and_then(|u| of.get_mut(u)) {
            *slot = Some(v);
        }
    }
    of
}

/// The most edges a body compared may have: the pair matrix, the matching and the
/// diagnostic searches are not charged to the work budget, so their size is capped here.
pub const MAX_EDGES: usize = 1 << 11;

/// `current` compared with `recorded`, with the default work budget ([`WORK`]).
///
/// # Errors
///
/// Those of [`compare_within`].
pub fn compare(
    recorded: &Brep,
    current: &Brep,
    allowance: Allowance,
) -> Result<Comparison, PinError> {
    compare_within(recorded, current, allowance, &mut Budget::new(WORK))
}

/// `current` compared with `recorded`: each edge paired with one within the two bodies'
/// resolutions summed plus `allowance`, charging `budget` (module docs).
///
/// # Errors
///
/// A reach that is not finite (a body's resolution so), or a body with more than
/// [`MAX_EDGES`] edges.
pub fn compare_within(
    recorded: &Brep,
    current: &Brep,
    allowance: Allowance,
    budget: &mut Budget,
) -> Result<Comparison, PinError> {
    let resolutions = [resolution(recorded), resolution(current)];
    let reach = resolutions[0] + resolutions[1] + allowance.mm();
    if !reach.is_finite() {
        return Err(PinError(format!("pin: the reach {reach} is not finite")));
    }
    // a host limit apart from the work budget, which charges the proofs only: the pair
    // matrix, the matching and the diagnostic searches grow with the edges' product
    for (which, body) in [("recorded", recorded), ("current", current)] {
        let n = body.edges().count();
        if n > MAX_EDGES {
            return Err(PinError(format!(
                "pin: the {which} body has {n} edges, more than {MAX_EDGES} compared"
            )));
        }
    }
    let start = budget.used();
    let stop = Stop::new();
    let r: Vec<Track<'_>> = recorded.edges().map(Track::of).collect();
    let c: Vec<Track<'_>> = current.edges().map(Track::of).collect();
    let gaps: Vec<Vec<Gap>> = r
        .iter()
        .map(|a| c.iter().map(|b| gap(a, b, reach, budget, &stop)).collect())
        .collect();
    let adj = |keep: fn(Gap) -> bool| -> Vec<Vec<usize>> {
        gaps.iter()
            .map(|row| {
                row.iter()
                    .enumerate()
                    .filter(|(_, g)| keep(**g))
                    .map(|(j, _)| j)
                    .collect()
            })
            .collect()
    };
    let proved = matching(&adj(|g| g == Gap::Within), c.len());
    let possible = matching(&adj(Gap::possible), c.len());
    let counts = [counts(recorded), counts(current)];
    let surfaces = [surfaces(recorded), surfaces(current)];
    let all = |m: &[Option<usize>]| m.iter().all(Option::is_some) && r.len() == c.len();
    let verdict = if counts[0] != counts[1] || surfaces[0] != surfaces[1] || !all(&possible) {
        Verdict::Fails
    } else if all(&proved) {
        Verdict::Holds
    } else {
        Verdict::Inconclusive
    };
    // the report: each unpaired edge's nearest by sampled distance (diagnostic)
    let diff = |i: usize, from: &[Track<'_>], to: &[Track<'_>], recorded_side: bool| {
        let edge = from.get(i);
        let best = to
            .iter()
            .enumerate()
            .map(|(j, t)| (j, edge.map_or(f64::INFINITY, |e| e.sampled_gap(t))))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        let apart = best.and_then(|(j, _)| {
            let g = if recorded_side {
                gaps.get(i).and_then(|row| row.get(j))
            } else {
                gaps.get(j).and_then(|row| row.get(i))
            };
            match g {
                Some(Gap::Apart(w)) => {
                    let mut w = *w;
                    // `side` 0 is the edge reported, 1 its nearest
                    if !recorded_side {
                        w.side = 1 - w.side;
                    }
                    Some(w)
                }
                _ => None,
            }
        });
        EdgeDiff {
            edge: edge.map_or(0, |e| e.id),
            nearest: best.and_then(|(j, _)| to.get(j)).map(|t| t.id),
            distance: best.map_or(f64::INFINITY, |b| b.1),
            apart,
        }
    };
    let moved = (0..r.len())
        .filter(|&i| possible.get(i).copied().flatten().is_none())
        .map(|i| diff(i, &r, &c, true))
        .collect();
    let mut taken = vec![false; c.len()];
    for j in possible.iter().flatten() {
        if let Some(t) = taken.get_mut(*j) {
            *t = true;
        }
    }
    let extra = (0..c.len())
        .filter(|&j| !taken.get(j).copied().unwrap_or(false))
        .map(|j| diff(j, &c, &r, false))
        .collect();
    let unresolved = if verdict == Verdict::Inconclusive {
        (0..r.len())
            .filter(|&i| proved.get(i).copied().flatten().is_none())
            .map(|i| diff(i, &r, &c, true))
            .collect()
    } else {
        Vec::new()
    };
    let worst = possible
        .iter()
        .enumerate()
        .filter_map(|(i, j)| Some(r.get(i)?.sampled_gap(c.get((*j)?)?)))
        .fold(0.0, f64::max);
    Ok(Comparison {
        verdict,
        resolutions,
        allowance,
        reach,
        counts,
        surfaces,
        moved,
        extra,
        unresolved,
        proved: proved.iter().flatten().count(),
        worst,
        work: budget.used() - start,
    })
}

#[cfg(test)]
mod tests {
    use super::matching;

    #[test]
    fn one_edge_never_stands_for_two() {
        // Two recorded edges both near rebuilt edge 0 only: one is left unpaired, where two
        // independent nearest lists would have paired both with it.
        assert_eq!(matching(&[vec![0], vec![0]], 2), vec![Some(0), None]);
        // An augmenting path: 0 may take 0 or 1, 1 only 0.
        assert_eq!(matching(&[vec![0, 1], vec![0]], 2), vec![Some(1), Some(0)]);
    }
}
