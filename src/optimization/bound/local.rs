//! Curved laws of the energy account over the ranges of one node of the search
//! tree.
//!
//! The planes of energy.rs and cuts.rs cover all reachable flows and heads. A
//! node allows fewer, and closer planes hold there:
//!
//! ```text
//!   store      E = Ψ(V)            below the chord over the node's volumes
//!   product    y ≤ q h  (or ≥)     corner planes over the node's flows and heads,
//!                                  where the head of a lake lies between two
//!                                  lines around level(V) over its volumes
//!   friction   h_a − h_b = R q|q|  between two lines over the node's flows
//! ```
//!
//! They meet the law where the ranges shrink to a point, so dividing the range
//! of a flow, volume or head again and again closes the distance to the physics.

use super::cuts::{Cut, Store};
use super::energy::level_lines;
use super::relaxation::{storage_residual_bounds, tunnel_residual_bounds};
use super::scip::{LocalCut, Node};
use crate::numerics::{
    VariableForm,
    accuracy::{LINEAR, PHYSICAL, ROUNDING},
};
use crate::{Bounds, StorageCurve};
use oximo::expr::VarId;
use std::{collections::BTreeSet, sync::Arc};

/// Share of the greatest flow, or of a range, that counts where the true one is
/// smaller. An error at rest and a point at the end of its range still matter.
const LEAST_SHARE: f64 = 0.05;

/// The ranges of all columns in one part of the tree, and a point there.
#[derive(Clone)]
pub(super) struct Region {
    pub point: Vec<f64>,
    pub ranges: Vec<Bounds>,
}

impl Region {
    fn width(&self, column: VarId) -> f64 {
        let range = self.ranges[column.index()];
        range.max - range.min
    }
}

/// One curved law.
pub(super) enum Law {
    Store(Store),
    Product(Product),
    Friction(Friction),
}

impl Law {
    /// How far a point lies beyond the law, in units of its rows. Not positive if
    /// the point obeys it.
    pub fn excess(&self, point: &[f64]) -> f64 {
        match self {
            Self::Store(store) => {
                point[store.energy.index()] - store.law(point[store.volume.index()])
            }
            Self::Product(product) => product.excess(point) / product.scale,
            Self::Friction(friction) => friction.excess(point) / friction.scale,
        }
    }

    /// Most income from one unit of this excess, in currency.
    pub fn income(&self, point: &[f64]) -> f64 {
        match self {
            Self::Store(store) => store.gain,
            Self::Product(product) => product.scale * product.gain,
            Self::Friction(friction) => {
                friction.scale * friction.weighing_flow(point) * friction.gain
            }
        }
    }

    /// The row around the law over the ranges of a node that its solution
    /// violates most. It holds below this node only.
    pub fn closer(&self, node: &Node) -> Option<LocalCut> {
        let row = match self {
            Self::Store(store) => store.closer(&node.region),
            Self::Product(product) => product.closer(&node.region),
            Self::Friction(friction) => friction.closer(&node.region),
        };
        row.map(|row| node.confine(row))
    }

    /// The column whose range to divide so that these rows come closer.
    pub fn division(&self, node: &Region) -> Option<VarId> {
        let column = match self {
            Self::Store(store) => store.volume,
            Self::Product(product) => product.division(node)?,
            Self::Friction(friction) => widest(&friction.flow, node)?,
        };
        (node.width(column) > PHYSICAL).then_some(column)
    }
}

/// The columns whose ranges set how close the rows around these laws are.
pub(super) fn ranged(laws: &[Law]) -> Vec<VarId> {
    let mut columns = BTreeSet::new();
    for law in laws {
        match law {
            Law::Store(store) => {
                columns.insert(store.volume.index());
            }
            Law::Product(Product { flow, head, .. }) => {
                for form in [flow, &head.lines.above, &head.lines.below] {
                    columns.extend(form.coefficients.keys());
                }
            }
            // The flow of a tunnel also occurs in products.
            Law::Friction(_) => {}
        }
    }
    columns.into_iter().map(column).collect()
}

fn column(index: usize) -> VarId {
    VarId(u32::try_from(index).expect("a model has fewer columns"))
}

/// `form ≤ limit`, in units of `scale`.
fn at_most(form: VariableForm, limit: f64, scale: f64) -> Cut {
    let size = limit.abs() + form.constant.abs() + scale;
    let terms = form.coefficients.iter();
    Cut {
        terms: terms.map(|(&i, &a)| (column(i), a / scale)).collect(),
        upper: (limit - form.constant + ROUNDING * size) / scale,
    }
}

fn sum<const N: usize>(parts: [(&VariableForm, f64); N]) -> VariableForm {
    let mut sum = VariableForm::constant(0.);
    for (form, factor) in parts {
        sum.add_scaled(form, factor);
    }
    sum
}

/// The column whose range contributes most to that of a form.
fn widest(form: &VariableForm, node: &Region) -> Option<VarId> {
    let columns = form.coefficients.iter();
    let widths = columns.map(|(&i, &a)| (column(i), node.width(column(i)) * a.abs()));
    let widest = widths.max_by(|a, b| a.1.total_cmp(&b.1))?;
    Some(widest.0)
}

/// The part of `a` in `b`. Ranges that miss each other, by rounding or in a node
/// about to be cut off, give a point.
fn meet(a: Bounds, b: Bounds) -> Bounds {
    let min = a.min.max(b.min);
    Bounds::new(min, a.max.min(b.max).max(min))
}

impl Store {
    /// `E ≤` chord of `Ψ` over the volumes of a node.
    fn closer(&self, node: &Region) -> Option<Cut> {
        let Bounds {
            min: low,
            max: high,
        } = node.ranges[self.volume.index()];
        if high - low <= PHYSICAL {
            return None;
        }
        let (a, b) = (self.law(low), self.law(high));
        let slope = (b - a) / (high - low);
        let pad = LINEAR * a.abs().max(b.abs()).max(1.);
        Some(Cut {
            terms: vec![(self.energy, 1.), (self.volume, -slope)],
            upper: a - slope * low + pad,
        })
    }
}

/// Lines `(volume, level, slope)` around a level curve on a range of volumes.
pub(super) struct LevelLines {
    pub above: Vec<(f64, f64, f64)>,
    pub below: (f64, f64, f64),
    /// Levels at the ends of the range.
    pub levels: Bounds,
}

impl LevelLines {
    pub fn new(curve: &StorageCurve, range: Bounds) -> Self {
        let levels = Bounds::new(curve.trial_level(range.min), curve.trial_level(range.max));
        let slope = if range.max > range.min {
            (levels.max - levels.min) / (range.max - range.min)
        } else {
            0.
        };
        let error = storage_residual_bounds(curve, range, range.min, levels.min, slope);
        Self {
            above: level_lines(curve, range),
            below: (range.min, levels.min + error.min, slope),
            levels,
        }
    }
}

/// Linear estimates of a head above the datum, and its range.
#[derive(Clone, Debug)]
pub(super) struct HeadLines {
    pub above: VariableForm,
    pub below: VariableForm,
    pub range: Bounds,
}

/// A head as a function of the columns.
#[derive(Clone, Debug)]
pub(super) struct HeadTerms {
    /// Estimates over all that the case allows.
    pub lines: HeadLines,
    /// The level that the head is, if it is not a straight line in the volume.
    pub level: Option<Arc<Level>>,
}

/// Mean level of a lake over a path of volumes, above the elevation `zero`.
#[derive(Clone, Debug)]
pub(super) struct Level {
    pub curve: StorageCurve,
    /// Volumes at the corners of the path, between which it is straight.
    pub path: Vec<VariableForm>,
    pub mean: VariableForm,
    pub range: Bounds,
    pub zero: f64,
}

impl Level {
    /// The estimates over the volumes of a node, the upper one lowest there.
    fn lines(&self, node: &Region) -> HeadLines {
        let Self {
            curve,
            path,
            mean,
            range,
            zero,
        } = self;
        let corners = path.iter().map(|corner| corner.bounds(&node.ranges));
        let hull = corners.reduce(|a, b| Bounds::new(a.min.min(b.min), a.max.max(b.max)));
        let lines = LevelLines::new(curve, hull.map_or(*range, |hull| meet(*range, hull)));
        let at = mean.value(&node.point);
        let height = |&(v, h, slope): &(f64, f64, f64)| h + slope * (at - v);
        let lowest = lines.above.iter();
        let lowest = lowest.min_by(|a, b| height(a).total_cmp(&height(b)));
        let form = |&(v, h, slope): &(f64, f64, f64)| {
            let mut form = mean.clone().scaled(slope);
            form.constant += h - slope * v - zero;
            form
        };
        HeadLines {
            above: form(lowest.expect("a curve has a line above it")),
            below: form(&lines.below),
            range: Bounds::new(lines.levels.min - zero, lines.levels.max - zero),
        }
    }
}

impl HeadTerms {
    /// The least and greatest head that a point allows.
    fn at(&self, point: &[f64]) -> Bounds {
        if let Some(level) = &self.level {
            let head = level.curve.trial_level(level.mean.value(point)) - level.zero;
            return Bounds::new(head, head);
        }
        Bounds::new(self.lines.below.value(point), self.lines.above.value(point))
    }

    /// Range of the head at a node.
    fn range(&self, node: &Region) -> Bounds {
        let HeadLines {
            above,
            below,
            range,
        } = &self.lines;
        let (low, high) = (below.bounds(&node.ranges), above.bounds(&node.ranges));
        meet(*range, Bounds::new(low.min, high.max))
    }

    fn lines(&self, node: &Region) -> HeadLines {
        let range = self.range(node);
        let mut lines = match &self.level {
            Some(level) => level.lines(node),
            None => self.lines.clone(),
        };
        lines.range = meet(range, lines.range);
        lines
    }

    /// The estimate with the widest range at a node. A level above a curve may
    /// have a column of its own, whose range says nothing about the volumes.
    fn widest_estimate(&self, node: &Region) -> &VariableForm {
        if let Some(level) = &self.level {
            return &level.mean;
        }
        let width = |form: &VariableForm| {
            let range = form.bounds(&node.ranges);
            range.max - range.min
        };
        let HeadLines { above, below, .. } = &self.lines;
        if width(above) > width(below) {
            above
        } else {
            below
        }
    }
}

/// Which side of a law a quantity is held on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Side {
    Below,
    Above,
}

/// One product `y` of a flow and a head, m³/s · m: `y ≤ q h` if it is held below
/// the law, else `y ≥ q h`.
#[derive(Clone, Debug)]
pub(super) struct Product {
    pub flux: VariableForm,
    pub flow: VariableForm,
    pub head: HeadTerms,
    /// Flows that the case allows.
    pub range: Bounds,
    pub side: Side,
    /// Unit of the rows.
    pub scale: f64,
    /// Income from one m³/s · m over the step, in currency.
    pub gain: f64,
}

impl Product {
    /// Flux beyond the law at a point.
    fn excess(&self, point: &[f64]) -> f64 {
        let (y, q) = (self.flux.value(point), self.flow.value(point));
        let head = self.head.at(point);
        let (low, high) = (q * head.min, q * head.max);
        match self.side {
            Side::Below => y - low.max(high),
            Side::Above => low.min(high) - y,
        }
    }

    /// The planes through the corners of a range of flows and heads,
    ///
    /// ```text
    ///   y ≤ q c + (h − c) l     (c, l) = (h_min, q_max), (h_max, q_min)
    ///   y ≥ q c + (h − c) l     (c, l) = (h_min, q_min), (h_max, q_max)
    /// ```
    ///
    /// The sign of `l` decides which estimate of `h` is safe.
    pub fn corners(&self, flow: Bounds, head: &HeadLines) -> [Cut; 2] {
        let below = self.side == Side::Below;
        let limits = if below {
            [flow.max, flow.min]
        } else {
            [flow.min, flow.max]
        };
        [(head.range.min, limits[0]), (head.range.max, limits[1])].map(|(corner, limit)| {
            let estimate = if (limit >= 0.) == below {
                &head.above
            } else {
                &head.below
            };
            let sign = if below { 1. } else { -1. };
            let beyond = sum([
                (&self.flux, sign),
                (&self.flow, -sign * corner),
                (estimate, -sign * limit),
            ]);
            at_most(beyond, -sign * corner * limit, self.scale)
        })
    }

    fn closer(&self, node: &Region) -> Option<Cut> {
        let flow = meet(self.range, self.flow.bounds(&node.ranges));
        let planes = self.corners(flow, &self.head.lines(node));
        most_violated(planes, &node.point)
    }

    /// Divide the flow or the head: whichever lies closer to the middle of its
    /// range at the node, relative to the width that the case allows.
    fn division(&self, node: &Region) -> Option<VarId> {
        let flow = meet(self.range, self.flow.bounds(&node.ranges));
        let head = self.head.range(node);
        let candidates = [
            (&self.flow, flow, self.range),
            (self.head.widest_estimate(node), head, self.head.lines.range),
        ];
        let candidates = candidates.into_iter().filter_map(|(form, here, case)| {
            let column = widest(form, node)?;
            let (range, width) = (node.ranges[column.index()], node.width(column));
            let x = node.point[column.index()];
            let inner = (x - range.min).min(range.max - x).max(0.);
            let left = (here.max - here.min) / (case.max - case.min).max(PHYSICAL);
            (width > PHYSICAL).then(|| ((inner / width + LEAST_SHARE) * left, column))
        });
        let best = candidates.max_by(|a, b| a.0.total_cmp(&b.0));
        best.map(|(_, column)| column)
    }
}

fn most_violated(rows: impl IntoIterator<Item = Cut>, point: &[f64]) -> Option<Cut> {
    let excess = |row: &Cut| row.excess(|v| point[v.index()]);
    rows.into_iter()
        .max_by(|a, b| excess(a).total_cmp(&excess(b)))
}

/// Friction `h_a − h_b = R q|q|` between the ends of a tunnel, with `R` in a
/// range where a gate is adjustable.
#[derive(Clone, Debug)]
pub(super) struct Friction {
    pub flow: VariableForm,
    pub source: HeadTerms,
    pub target: HeadTerms,
    pub resistance: Bounds,
    /// Flows that the case allows.
    pub range: Bounds,
    /// Column that is one if the gate has this position.
    pub chosen: Option<VarId>,
    /// Unit of the rows, m.
    pub scale: f64,
    /// Income from one m³/s · m over the step, in currency.
    pub gain: f64,
}

impl Friction {
    /// Flow that turns an error in head into energy, m³/s.
    fn weighing_flow(&self, point: &[f64]) -> f64 {
        let greatest = self.range.max.abs().max(self.range.min.abs());
        self.flow.value(point).abs().max(LEAST_SHARE * greatest)
    }

    /// Head difference beyond the law at a point, m.
    fn excess(&self, point: &[f64]) -> f64 {
        let chosen = |v: VarId| point[v.index()] > 1. - PHYSICAL;
        if !self.chosen.is_none_or(chosen) {
            return 0.;
        }
        let q = self.flow.value(point);
        let (from, to) = (self.source.at(point), self.target.at(point));
        let lowest = self.resistance.min * q * q.abs();
        let highest = self.resistance.max * q * q.abs();
        (lowest.min(highest) - (from.max - to.min)).max(from.min - to.max - lowest.max(highest))
    }

    /// Lines `slope · q + c` on both sides of the law. They hold where the gate
    /// certainly has this position.
    fn closer(&self, node: &Region) -> Option<Cut> {
        let chosen = |v: VarId| node.ranges[v.index()].min > 1. - PHYSICAL;
        if !self.chosen.is_none_or(chosen) {
            return None;
        }
        let flow = meet(self.range, self.flow.bounds(&node.ranges));
        let (source, target) = (self.source.lines(node), self.target.lines(node));
        let rows = self.slopes(flow, node).flat_map(|slope| {
            let residual = tunnel_residual_bounds(flow, self.resistance, slope);
            let [(high, low), (least, most)] = [
                (&source.above, &target.below),
                (&source.below, &target.above),
            ];
            // `h_a − h_b − slope q` lies between the ends of the residual.
            [
                at_most(
                    sum([(high, -1.), (low, 1.), (&self.flow, slope)]),
                    -residual.min,
                    self.scale,
                ),
                at_most(
                    sum([(least, 1.), (most, -1.), (&self.flow, -slope)]),
                    residual.max,
                    self.scale,
                ),
            ]
        });
        most_violated(rows, &node.point)
    }

    /// Slopes of the secant, and of tangents at the solution and where a tangent
    /// passes through the curve at the far end `q` of the range: at `(1 − √2) q`.
    fn slopes(&self, flow: Bounds, node: &Region) -> impl Iterator<Item = f64> + use<> {
        let q = self.flow.value(&node.point).clamp(flow.min, flow.max);
        let far = 1. - 2_f64.sqrt();
        let tangents = [q, far * flow.min, far * flow.max].map(|q| 2. * q.abs());
        let secant = if flow.max > flow.min {
            (flow.max * flow.max.abs() - flow.min * flow.min.abs()) / (flow.max - flow.min)
        } else {
            0.
        };
        let slopes = tangents.into_iter().chain([secant]);
        let resistance = self.resistance;
        slopes.flat_map(move |s| [resistance.min * s, resistance.max * s])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Evenly spread numbers in `[0, 1)`.
    fn spread(seed: usize) -> impl FnMut() -> f64 {
        let mut k = seed as f64;
        move || {
            k += 1.;
            (k * 0.618_033_988_749_895).fract()
        }
    }

    fn within(range: Bounds, share: f64) -> f64 {
        range.min + share * (range.max - range.min)
    }

    fn part(range: Bounds, width: f64, share: f64) -> Bounds {
        let min = within(range, share * (1. - width));
        Bounds::new(min, min + width * (range.max - range.min))
    }

    /// Columns: flow, volumes of two lakes, a flux.
    const FLOW: usize = 0;
    const FLUX: usize = 3;

    fn lake(column: usize, volumes: Bounds) -> HeadTerms {
        let (v, h) = (vec![0., 30., 60., 100.], vec![50., 70., 80., 85.]);
        let curve = StorageCurve::Table(crate::TableCurve::new(v, h).unwrap());
        let volume = VariableForm::variable(column, 1.);
        let lines = LevelLines::new(&curve, volumes);
        let level = |h: f64| VariableForm::constant(h);
        HeadTerms {
            lines: HeadLines {
                above: level(lines.levels.max),
                below: level(lines.levels.min),
                range: lines.levels,
            },
            level: Some(Arc::new(Level {
                curve,
                path: vec![volume.clone()],
                mean: volume,
                range: volumes,
                zero: 0.,
            })),
        }
    }

    /// Rows on the ranges of a node hold wherever the law holds there, and come
    /// close to it once the ranges are narrow.
    #[test]
    fn closer_rows_enclose_the_laws_and_meet_them_in_narrow_ranges() {
        let case = [
            Bounds::new(-8., 12.),
            Bounds::new(0., 100.),
            Bounds::new(0., 100.),
            Bounds::new(-2000., 2000.),
        ];
        let flow = VariableForm::variable(FLOW, 1.);
        let resistance = Bounds::new(0.02, 0.05);
        let friction = Friction {
            flow: flow.clone(),
            source: lake(1, case[1]),
            target: lake(2, case[2]),
            resistance,
            range: case[FLOW],
            chosen: None,
            scale: 1.,
            gain: 1.,
        };
        let product = |side| Product {
            flux: VariableForm::variable(FLUX, 1.),
            flow: flow.clone(),
            head: lake(1, case[1]),
            range: case[FLOW],
            side,
            scale: 1.,
            gain: 1.,
        };
        let products = [product(Side::Below), product(Side::Above)];
        let mut next = spread(1);
        for width in [1., 0.3, 1e-4] {
            for _ in 0..200 {
                let mut ranges = case.map(|range| part(range, width, next()));
                ranges[FLUX] = case[FLUX];
                let mut draw = || ranges.map(|range| within(range, next()));
                let (solution, other) = (draw(), draw());
                let node = Region {
                    point: solution.to_vec(),
                    ranges: ranges.to_vec(),
                };
                let excess = |row: &Cut, x: &[f64]| row.excess(|v| x[v.index()]);

                let error = 40. * width;
                for law in &products {
                    let row = law.closer(&node).unwrap();
                    let height = |x: &[f64]| law.head.at(x).min;
                    let mut x = other;
                    x[FLUX] = x[FLOW] * height(&x);
                    assert!(excess(&row, &x) <= 1e-9, "{law:?} cuts off {x:?}");
                    let beyond = law.excess(&solution);
                    let left = beyond - excess(&row, &solution);
                    assert!(left < 30. * error, "{left} left of {law:?} at {width}");
                }

                let row = friction.closer(&node).unwrap();
                // At the levels drawn, some flow may obey the law.
                let fall = friction.source.at(&other).min - friction.target.at(&other).min;
                for r in [resistance.min, 0.03, resistance.max] {
                    let mut x = other;
                    x[FLOW] = fall.signum() * (fall.abs() / r).sqrt();
                    if ranges[FLOW].contains(x[FLOW]) {
                        assert!(excess(&row, &x) <= 1e-9, "friction cuts off {x:?}");
                    }
                }
                let left = friction.excess(&solution).max(0.) - excess(&row, &solution);
                assert!(left < error, "{left} left of friction at {width}");
            }
        }
    }
}
