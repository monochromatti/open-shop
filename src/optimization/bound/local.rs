//! Laws of the energy account over the ranges of one node of the search tree.
//!
//! The planes of energy.rs and cuts.rs cover all reachable flows and heads. A
//! node allows fewer, and closer planes hold there:
//!
//! ```text
//!   product   y ≤ q h  (or ≥)    corner planes over the node's flows and heads
//!   unit      P ≤ α x + a q + c  over the node's flows and heads
//!   friction  h_a − h_b = R q|q| between two lines over the node's flows
//!   level     h = level(v)       between two lines over the node's volumes
//! ```
//!
//! They meet the law where the ranges shrink to a point, so dividing the range
//! of a flow, volume or head again and again closes the distance to the physics.

use super::cuts::Cut;
use super::energy::level_lines;
use super::relaxation::{storage_residual_bounds, tunnel_residual_bounds};
use crate::{Bounds, StorageCurve};
use oximo::expr::{LinearTerms, VarId};
use std::sync::Arc;

/// `Σ a x + constant`.
#[derive(Clone, Debug, Default)]
pub(super) struct Affine {
    pub terms: Vec<(VarId, f64)>,
    pub constant: f64,
}

impl From<LinearTerms<'_>> for Affine {
    fn from(linear: LinearTerms<'_>) -> Self {
        Self {
            constant: linear.constant,
            terms: linear.coeffs.to_vec(),
        }
    }
}

impl Affine {
    /// `Σ factor · form`, with one term for each column.
    fn combine<const N: usize>(parts: [(&Affine, f64); N]) -> Self {
        let mut sum = Self::default();
        for (form, factor) in parts {
            sum.constant += factor * form.constant;
            for &(v, a) in &form.terms {
                match sum.terms.iter_mut().find(|t| t.0 == v) {
                    Some(term) => term.1 += factor * a,
                    None => sum.terms.push((v, factor * a)),
                }
            }
        }
        sum
    }

    pub fn at(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.terms.iter().map(|&(v, a)| a * x(v)).sum::<f64>() + self.constant
    }

    /// Range over a box of columns. `None` if a column has no known range.
    pub fn range(&self, column: &impl Fn(VarId) -> Option<Bounds>) -> Option<Bounds> {
        let mut sum = Bounds::new(self.constant, self.constant);
        for &(v, a) in &self.terms {
            sum = sum.add_scaled(a, column(v)?);
        }
        Some(sum)
    }

    /// The column whose range contributes most to that of the sum.
    fn widest(&self, column: &impl Fn(VarId) -> Option<Bounds>) -> Option<(VarId, Bounds)> {
        let width = |v: VarId, a: f64| Some((column(v)?.max - column(v)?.min) * a.abs());
        self.terms
            .iter()
            .filter_map(|&(v, a)| Some((width(v, a)?, v)))
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .and_then(|(_, v)| Some((v, column(v)?)))
    }
}

fn meet(a: Bounds, b: Bounds) -> Bounds {
    let min = a.min.max(b.min);
    Bounds::new(min, a.max.min(b.max).max(min))
}

/// A head above the datum with linear estimates in the columns.
#[derive(Clone, Debug)]
pub(super) struct HeadTerms {
    pub above: Affine,
    pub below: Affine,
    pub range: Bounds,
    /// The level of a lake, if it is not a straight line in the volume, and
    /// what is added to it.
    pub level: Option<(Arc<Level>, f64)>,
}

/// Mean level of a lake over a path of volumes.
#[derive(Clone, Debug)]
pub(super) struct Level {
    pub curve: StorageCurve,
    /// Volumes at the corners of the path, between which it is straight.
    pub path: Vec<Affine>,
    pub mean: Affine,
    pub range: Bounds,
    pub datum: f64,
}

impl Level {
    /// Lines above and below the mean level on the node's volumes.
    fn lines(
        &self,
        offset: f64,
        x: &impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
    ) -> Option<(Affine, Affine, Bounds)> {
        let mut hull: Option<Bounds> = None;
        for corner in &self.path {
            let r = corner.range(column)?;
            hull = Some(hull.map_or(r, |h| Bounds::new(h.min.min(r.min), h.max.max(r.max))));
        }
        let range = meet(self.range, hull?);
        let shift = offset - self.datum;
        let line = |v: f64, h: f64, slope: f64| Affine {
            terms: self
                .mean
                .terms
                .iter()
                .map(|&(c, a)| (c, a * slope))
                .collect(),
            constant: (self.mean.constant - v) * slope + h + shift,
        };
        let at = self.mean.at(x);
        let above = level_lines(&self.curve, range)
            .into_iter()
            .min_by(|a, b| {
                let value = |l: &(f64, f64, f64)| (at - l.0) * l.2 + l.1;
                value(a).total_cmp(&value(b))
            })
            .map(|(v, h, slope)| line(v, h, slope))?;
        let (lo, hi) = (
            self.curve.trial_level(range.min),
            self.curve.trial_level(range.max),
        );
        let slope = if range.max > range.min {
            (hi - lo) / (range.max - range.min)
        } else {
            0.
        };
        let error = storage_residual_bounds(&self.curve, range, range.min, lo, slope);
        let below = line(range.min, lo + error.min, slope);
        Some((above, below, Bounds::new(lo + shift, hi + shift)))
    }
}

impl HeadTerms {
    /// The head at a point: its least and greatest estimate, or the level at
    /// the mean volume.
    pub fn at(&self, x: &impl Fn(VarId) -> f64) -> (f64, f64) {
        match &self.level {
            Some((level, offset)) => {
                let h = level.curve.trial_level(level.mean.at(x)) - level.datum + offset;
                (h, h)
            }
            None => (self.below.at(x), self.above.at(x)),
        }
    }

    /// Lines above and below the head, and its range, at a node.
    pub fn estimates(
        &self,
        x: &impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
    ) -> Option<(Affine, Affine, Bounds)> {
        let range = self.local(column)?;
        if let Some((level, offset)) = &self.level {
            let (above, below, own) = level.lines(*offset, x, column)?;
            return Some((above, below, meet(range, own)));
        }
        Some((self.above.clone(), self.below.clone(), range))
    }

    /// The estimate with the widest range at a node. A level above a curve may
    /// have a column of its own, whose range says nothing about the volumes.
    fn loosest(&self, column: &impl Fn(VarId) -> Option<Bounds>) -> &Affine {
        if let Some((level, _)) = &self.level {
            return &level.mean;
        }
        let width = |form: &Affine| form.range(column).map_or(0., |b| b.max - b.min);
        if width(&self.above) > width(&self.below) {
            &self.above
        } else {
            &self.below
        }
    }

    pub fn local(&self, column: &impl Fn(VarId) -> Option<Bounds>) -> Option<Bounds> {
        let (low, high) = (self.below.range(column)?, self.above.range(column)?);
        Some(meet(self.range, Bounds::new(low.min, high.max)))
    }
}

/// Which side of `q h` a flux `y` is held on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Side {
    /// `y ≤ q h`
    Below,
    /// `y ≥ q h`
    Above,
}

/// One product of a flow and a head, m³/s · m.
#[derive(Clone, Debug)]
pub(super) struct Product {
    /// Hydraulic step.
    pub t: usize,
    pub flux: Affine,
    pub flow: Affine,
    pub head: Arc<HeadTerms>,
    pub reach: Bounds,
    pub side: Side,
}

/// Where to divide a range.
#[derive(Clone, Copy, Debug)]
pub(super) struct Division {
    pub column: VarId,
    pub range: Bounds,
}

impl Product {
    /// Flux beyond the law at a point.
    pub fn excess(&self, x: &impl Fn(VarId) -> f64) -> f64 {
        let (y, q) = (self.flux.at(x), self.flow.at(x));
        let (below, above) = self.head.at(x);
        match (self.side, q >= 0.) {
            (Side::Below, true) => y - q * above,
            (Side::Below, false) => y - q * below,
            (Side::Above, true) => q * below - y,
            (Side::Above, false) => q * above - y,
        }
    }

    /// The corner plane over the node's ranges that a point violates most.
    pub fn plane(
        &self,
        x: &impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
        scale: f64,
    ) -> Option<Cut> {
        let flow = meet(self.reach, self.flow.range(column)?);
        let (above, below, head) = self.head.estimates(x, column)?;
        // `y ≤ q c + (h − c) l` at opposite corners, `y ≥` at equal ones.
        let (sign, corners) = match self.side {
            Side::Below => (1., [(head.min, flow.max), (head.max, flow.min)]),
            Side::Above => (-1., [(head.min, flow.min), (head.max, flow.max)]),
        };
        corners
            .into_iter()
            .map(|(corner, limit)| {
                let estimate = if (limit >= 0.) == (self.side == Side::Below) {
                    &above
                } else {
                    &below
                };
                // `q c + (h − c) l − y`, at least zero below the law and at
                // most zero above it.
                let room =
                    Affine::combine([(&self.flow, corner), (estimate, limit), (&self.flux, -1.)]);
                let constant = room.constant - corner * limit;
                let size = constant.abs() + flow.max.abs().max(flow.min.abs());
                let factor = -sign / scale;
                Cut {
                    terms: room
                        .terms
                        .into_iter()
                        .map(|(v, a)| (v, a * factor))
                        .collect(),
                    upper: (sign * constant + 1e-12 * size) / scale,
                }
            })
            .max_by(|a, b| a.excess(x).total_cmp(&b.excess(x)))
    }

    /// The range to divide so that the corner planes come closer.
    pub fn division(
        &self,
        x: &impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
    ) -> Option<Division> {
        divide(&self.flow, self.reach, &self.head, x, column)
    }
}

/// Divide the flow or the head: whichever lies closer to the middle of its
/// range at the node, relative to the width that the case allows.
pub(super) fn divide(
    flow: &Affine,
    reach: Bounds,
    head: &HeadTerms,
    x: &impl Fn(VarId) -> f64,
    column: &impl Fn(VarId) -> Option<Bounds>,
) -> Option<Division> {
    let share = |form: &Affine| {
        let (v, range) = form.widest(column)?;
        let width = range.max - range.min;
        (width > 1e-7).then(|| {
            let inner = (x(v) - range.min).min(range.max - x(v)).max(0.);
            (inner / width + 0.05, v, range)
        })
    };
    let relative =
        |local: Bounds, whole: Bounds| (local.max - local.min) / (whole.max - whole.min).max(1e-9);
    let by_flow = share(flow).map(|(s, v, r)| {
        let width = flow
            .range(column)
            .map_or(1., |b| relative(meet(reach, b), reach));
        (s * width, v, r)
    });
    let by_head = share(head.loosest(column)).map(|(s, v, r)| {
        let width = head.local(column).map_or(1., |b| relative(b, head.range));
        (s * width, v, r)
    });
    by_flow
        .into_iter()
        .chain(by_head)
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, column, range)| Division { column, range })
}

/// Friction `h_a − h_b = R q|q|` between the ends of a tunnel, with `R` in a
/// range where a gate is adjustable.
#[derive(Clone, Debug)]
pub(super) struct Drop {
    pub t: usize,
    pub flow: Affine,
    pub source: Arc<HeadTerms>,
    pub target: Arc<HeadTerms>,
    pub resistance: Bounds,
    pub range: Bounds,
    pub chosen: Option<VarId>,
}

impl Drop {
    /// Whether the position carries the flow, for certain at a point.
    fn active(&self, x: &impl Fn(VarId) -> f64) -> bool {
        self.chosen.is_none_or(|w| x(w) > 1. - 1e-6)
    }

    /// Flow that turns a head into energy, m³/s: not less than a small share
    /// of the greatest one, so that an error at rest still counts.
    pub fn flux(&self, x: &impl Fn(VarId) -> f64) -> f64 {
        let greatest = self.range.max.abs().max(self.range.min.abs());
        self.flow.at(x).abs().max(0.05 * greatest)
    }

    /// Head difference beyond the law times the flow, m³/s · m.
    pub fn excess(&self, x: &impl Fn(VarId) -> f64) -> f64 {
        if !self.active(x) {
            return 0.;
        }
        let q = self.flow.at(x);
        let law = [self.resistance.min, self.resistance.max].map(|r| r * q * q.abs());
        let ((from_low, from_high), (to_low, to_high)) = (self.source.at(x), self.target.at(x));
        let (most, least) = (from_high - to_low, from_low - to_high);
        let miss = (law[0].min(law[1]) - most).max(least - law[0].max(law[1]));
        miss.max(0.) * self.flux(x)
    }

    /// The line around the law over the node's flows that a point violates
    /// most. It applies where the position is certain at the node.
    pub fn line(
        &self,
        x: &impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
        scale: f64,
    ) -> Option<Cut> {
        if let Some(w) = self.chosen
            && column(w)?.min < 1. - 1e-9
        {
            return None;
        }
        let range = meet(self.range, self.flow.range(column)?);
        let q = self.flow.at(x).clamp(range.min, range.max);
        let r = self.resistance;
        let law = |q: f64, r: f64| r * q * q.abs();
        let source = self.source.estimates(x, column)?;
        let target = self.target.estimates(x, column)?;
        let ends = [&source, &target];
        let mut lines = Vec::new();
        for r0 in [r.min, r.max] {
            let secant = if range.max > range.min {
                (law(range.max, r0) - law(range.min, r0)) / (range.max - range.min)
            } else {
                0.
            };
            // Tangents, also at the point where one passes the far end.
            let touch = (1. - 2_f64.sqrt()) * range.min;
            let other = (1. - 2_f64.sqrt()) * range.max;
            for slope in [
                secant,
                2. * r0 * q.abs(),
                2. * r0 * touch.abs(),
                2. * r0 * other.abs(),
            ] {
                let low = tunnel_residual_bounds(range, r.min, slope);
                let high = tunnel_residual_bounds(range, r.max, slope);
                let residual = Bounds::new(low.min.min(high.min), low.max.max(high.max));
                lines.push(self.row(ends, slope, residual.min, false, scale));
                lines.push(self.row(ends, slope, residual.max, true, scale));
            }
        }
        lines
            .into_iter()
            .max_by(|a, b| a.excess(x).total_cmp(&b.excess(x)))
    }

    /// `h_a − h_b − slope q ≤ limit`, or `≥`.
    fn row(
        &self,
        [source, target]: [&(Affine, Affine, Bounds); 2],
        slope: f64,
        limit: f64,
        above: bool,
        scale: f64,
    ) -> Cut {
        let sign = if above { 1. } else { -1. };
        let (from, to) = if above {
            (&source.1, &target.0)
        } else {
            (&source.0, &target.1)
        };
        let fall = Affine::combine([(from, 1.), (to, -1.), (&self.flow, -slope)]);
        let constant = fall.constant;
        let pad = 1e-11 * (limit.abs() + constant.abs() + scale);
        Cut {
            terms: fall
                .terms
                .into_iter()
                .map(|(v, a)| (v, sign * a / scale))
                .collect(),
            upper: (sign * (limit - constant) + pad) / scale,
        }
    }

    pub fn division(&self, column: &impl Fn(VarId) -> Option<Bounds>) -> Option<Division> {
        let (column, range) = self.flow.widest(column)?;
        (range.max - range.min > 1e-7).then_some(Division { column, range })
    }
}
