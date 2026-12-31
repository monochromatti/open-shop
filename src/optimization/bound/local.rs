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

use super::curves::upper_envelope;
use super::cuts::{Cut, EnergyRows, Store};
use super::relaxation::{storage_residual_bounds, tunnel_residual_bounds};
use super::scip::{LocalCut, Node};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::{
    VariableForm,
    accuracy::{LINEAR, PHYSICAL, ROUNDING},
};
use crate::{Bounds, StorageCurve};
use oximo::expr::VarId;
use std::sync::Arc;

/// Share of the greatest flow, or of a range, that counts where the true one is
/// smaller. An error at rest and a point at the end of its range still matter.
const LEAST_SHARE: f64 = 0.05;

/// The ranges of all columns in one part of the tree, and a point there.
pub(super) struct Region<'a> {
    pub point: &'a [f64],
    pub ranges: &'a [Bounds],
}

/// The curved laws, each kind with its own list in `EnergyRows`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum Kind {
    Store,
    Product,
    Friction,
}

impl Kind {
    /// The search knows no other law than those listed here.
    const ALL: [Self; 3] = [Self::Store, Self::Product, Self::Friction];

    fn name(self) -> &'static str {
        match self {
            Self::Store => "store",
            Self::Product => "product",
            Self::Friction => "friction",
        }
    }
}

/// One curved law, by its place in the list of its kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) struct Law {
    pub kind: Kind,
    pub i: usize,
}

impl Law {
    /// Name of the row `k` around this law. SCIP may replace a row by another
    /// object while it solves, but keeps the name, by which the row's multiplier
    /// finds the law again.
    pub fn row_name(self, k: usize) -> String {
        format!("{}_{}_{k}", self.kind.name(), self.i)
    }

    pub fn of_row(name: &str) -> Option<Self> {
        let mut parts = name.split('_');
        let (name, i) = (parts.next()?, parts.next()?.parse().ok()?);
        let kind = Kind::ALL.into_iter().find(|kind| kind.name() == name)?;
        Some(Self { kind, i })
    }
}

/// Where to divide a range.
#[derive(Clone, Copy, Debug)]
pub(super) struct Division {
    pub column: VarId,
    pub range: Bounds,
}

impl EnergyRows {
    pub fn laws(&self) -> impl Iterator<Item = Law> {
        Kind::ALL.into_iter().flat_map(|kind| {
            let count = match kind {
                Kind::Store => self.stores.len(),
                Kind::Product => self.products.len(),
                Kind::Friction => self.frictions.len(),
            };
            (0..count).map(move |i| Law { kind, i })
        })
    }

    /// How far a point lies beyond a law, in units of its rows. Not positive if
    /// the point obeys it.
    pub fn excess(&self, Law { kind, i }: Law, point: &[f64]) -> f64 {
        match kind {
            Kind::Store => {
                let store = &self.stores[i];
                point[store.energy.index()] - store.law(point[store.volume.index()])
            }
            Kind::Product => self.products[i].excess(point) / self.energy_scale,
            Kind::Friction => self.frictions[i].excess(point) / self.head_scale(),
        }
    }

    /// Most income from one unit of this excess, in currency.
    pub fn income(&self, Law { kind, i }: Law, point: &[f64]) -> f64 {
        let energy = |t: usize| self.prices[t] * self.hours[t] * WATER_WEIGHT;
        match kind {
            Kind::Store => self.stores[i].gain,
            Kind::Product => self.energy_scale * energy(self.products[i].t),
            Kind::Friction => {
                let friction = &self.frictions[i];
                self.head_scale() * friction.weighing_flow(point) * energy(friction.t)
            }
        }
    }

    /// The row around the law over the ranges of a node that its solution
    /// violates most. It holds below this node only.
    pub fn closer(&self, law: Law, node: &Node) -> Option<LocalCut> {
        let (i, region) = (law.i, &node.region());
        let row = match law.kind {
            Kind::Store => self.stores[i].closer(region),
            Kind::Product => self.products[i].closer(region, self.energy_scale),
            Kind::Friction => self.frictions[i].closer(region, self.head_scale()),
        };
        row.map(|row| node.confine(row, law.row_name(2)))
    }

    /// The closer rows around the energy that is stored in a volume.
    pub fn chords(&self, volume: VarId, node: &Node) -> impl Iterator<Item = LocalCut> {
        let stores = self.stores.iter().enumerate();
        let its = stores.filter(move |(_, store)| store.volume == volume);
        its.filter_map(|(i, _)| {
            let kind = Kind::Store;
            self.closer(Law { kind, i }, node)
        })
    }

    /// The range to divide so that these rows come closer.
    pub fn division(&self, Law { kind, i }: Law, node: &Node) -> Option<Division> {
        let node = &node.region();
        let (column, range) = match kind {
            Kind::Store => {
                let column = self.stores[i].volume;
                (column, node.ranges[column.index()])
            }
            Kind::Product => self.products[i].division(node)?,
            Kind::Friction => widest(&self.frictions[i].flow, node)?,
        };
        (range.max - range.min > PHYSICAL).then_some(Division { column, range })
    }

    /// The columns whose ranges set how close the rows are.
    pub fn ranged(&self) -> Vec<VarId> {
        let products = self.products.iter().flat_map(|p| {
            [&p.flow, &p.head.lines.above, &p.head.lines.below]
                .into_iter()
                .flat_map(|form| form.coefficients.keys().map(|&i| column(i)))
        });
        let mut all: Vec<VarId> = products
            .chain(self.stores.iter().map(|s| s.volume))
            .collect();
        all.sort_unstable_by_key(|v| v.index());
        all.dedup();
        all
    }

    /// Unit of heads, m. One m³/s is worth the energy of such a head.
    fn head_scale(&self) -> f64 {
        self.energy_scale / self.flow_scale
    }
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
fn widest(form: &VariableForm, node: &Region<'_>) -> Option<(VarId, Bounds)> {
    let width = |(&i, &a): (&usize, &f64)| {
        let range = node.ranges[i];
        (range.max - range.min) * a.abs()
    };
    let (&i, _) = (form.coefficients.iter()).max_by(|&a, &b| width(a).total_cmp(&width(b)))?;
    Some((column(i), node.ranges[i]))
}

/// The part of `a` in `b`. Ranges that miss each other, by rounding or in a node
/// about to be cut off, give a point.
fn meet(a: Bounds, b: Bounds) -> Bounds {
    let min = a.min.max(b.min);
    Bounds::new(min, a.max.min(b.max).max(min))
}

impl Store {
    /// `E ≤` chord of `Ψ` over the volumes of a node.
    fn closer(&self, node: &Region<'_>) -> Option<Cut> {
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

/// Lines around a level curve on a range of volumes.
pub(super) struct LevelLines {
    /// `(volume, level, slope)` above the curve: the upper hull of a table,
    /// tangents to a concave parabola, else the chord.
    pub above: Vec<(f64, f64, f64)>,
    pub below: (f64, f64, f64),
    /// Levels at the ends of the range.
    pub levels: Bounds,
}

impl LevelLines {
    pub fn new(curve: &StorageCurve, range: Bounds) -> Self {
        let level = |v: f64| curve.trial_level(v);
        let levels = Bounds::new(level(range.min), level(range.max));
        if range.max <= range.min {
            let point = (range.min, levels.min, 0.);
            return Self {
                above: vec![point],
                below: point,
                levels,
            };
        }
        let slope = (levels.max - levels.min) / (range.max - range.min);
        let error = storage_residual_bounds(curve, range, range.min, levels.min, slope);
        Self {
            above: lines_above(curve, range),
            below: (range.min, levels.min + error.min, slope),
            levels,
        }
    }
}

/// Lines `(volume, level, slope)` above a level curve.
fn lines_above(curve: &StorageCurve, range: Bounds) -> Vec<(f64, f64, f64)> {
    let level = |v: f64| curve.trial_level(v);
    if let StorageCurve::Polynomial {
        reference_volume,
        slope,
        curvature,
        ..
    } = curve
        && *curvature < 0.
    {
        return [0., 0.5, 1.]
            .map(|f| {
                let v = range.min + f * (range.max - range.min);
                (v, level(v), slope + 2. * curvature * (v - reference_volume))
            })
            .to_vec();
    }
    let knots = match curve {
        StorageCurve::Table(table) => table.coordinates(),
        StorageCurve::Polynomial { .. } => &[],
    };
    let inner = knots.iter().filter(|&&v| range.min < v && v < range.max);
    let volumes = [range.min].into_iter().chain(inner.copied());
    upper_envelope(volumes.chain([range.max]).map(|v| (v, level(v))))
        .windows(2)
        .map(|w| (w[0].0, w[0].1, (w[1].1 - w[0].1) / (w[1].0 - w[0].0)))
        .collect()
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
    pub level: Option<LakeLevel>,
}

/// Mean level of a lake over a path of volumes.
#[derive(Clone, Debug)]
pub(super) struct Level {
    pub curve: StorageCurve,
    /// Volumes at the corners of the path, between which it is straight.
    pub path: Vec<VariableForm>,
    pub mean: VariableForm,
    pub range: Bounds,
}

/// A level and the elevation from which its head counts.
#[derive(Clone, Debug)]
pub(super) struct LakeLevel {
    pub law: Arc<Level>,
    pub zero: f64,
}

impl LakeLevel {
    /// The estimates over the volumes of a node, the upper one lowest there.
    fn lines(&self, node: &Region<'_>) -> HeadLines {
        let Level {
            curve,
            path,
            mean,
            range,
        } = &*self.law;
        let corners = path.iter().map(|corner| corner.bounds(node.ranges));
        let hull = corners.reduce(|a, b| Bounds::new(a.min.min(b.min), a.max.max(b.max)));
        let lines = LevelLines::new(curve, hull.map_or(*range, |hull| meet(*range, hull)));
        let at = mean.value(node.point);
        let height = |&(v, h, slope): &(f64, f64, f64)| h + slope * (at - v);
        let lowest = lines.above.iter();
        let lowest = lowest.min_by(|a, b| height(a).total_cmp(&height(b)));
        let form = |&(v, h, slope): &(f64, f64, f64)| {
            let mut form = mean.clone().scaled(slope);
            form.constant += h - slope * v - self.zero;
            form
        };
        HeadLines {
            above: form(lowest.expect("a curve has a line above it")),
            below: form(&lines.below),
            range: Bounds::new(lines.levels.min - self.zero, lines.levels.max - self.zero),
        }
    }
}

impl HeadTerms {
    /// The least and greatest head that a point allows.
    fn at(&self, point: &[f64]) -> Bounds {
        if let Some(LakeLevel { law, zero }) = &self.level {
            let head = law.curve.trial_level(law.mean.value(point)) - zero;
            return Bounds::new(head, head);
        }
        Bounds::new(self.lines.below.value(point), self.lines.above.value(point))
    }

    /// Range of the head at a node.
    fn range(&self, node: &Region<'_>) -> Bounds {
        let HeadLines {
            above,
            below,
            range,
        } = &self.lines;
        let (low, high) = (below.bounds(node.ranges), above.bounds(node.ranges));
        meet(*range, Bounds::new(low.min, high.max))
    }

    fn lines(&self, node: &Region<'_>) -> HeadLines {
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
    fn widest_estimate(&self, node: &Region<'_>) -> &VariableForm {
        if let Some(level) = &self.level {
            return &level.law.mean;
        }
        let width = |form: &VariableForm| {
            let range = form.bounds(node.ranges);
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
    /// Hydraulic step.
    pub t: usize,
    pub flux: VariableForm,
    pub flow: VariableForm,
    pub head: HeadTerms,
    /// Flows that the case allows.
    pub range: Bounds,
    pub side: Side,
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
    pub fn corners(&self, flow: Bounds, head: &HeadLines, scale: f64) -> [Cut; 2] {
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
            at_most(beyond, -sign * corner * limit, scale)
        })
    }

    fn closer(&self, node: &Region<'_>, scale: f64) -> Option<Cut> {
        let flow = meet(self.range, self.flow.bounds(node.ranges));
        let planes = self.corners(flow, &self.head.lines(node), scale);
        most_violated(planes, node.point)
    }

    /// Divide the flow or the head: whichever lies closer to the middle of its
    /// range at the node, relative to the width that the case allows.
    fn division(&self, node: &Region<'_>) -> Option<(VarId, Bounds)> {
        let flow = meet(self.range, self.flow.bounds(node.ranges));
        let head = self.head.range(node);
        let candidates = [
            (&self.flow, flow, self.range),
            (self.head.widest_estimate(node), head, self.head.lines.range),
        ];
        let candidates = candidates.into_iter().filter_map(|(form, here, case)| {
            let (column, range) = widest(form, node)?;
            let width = range.max - range.min;
            let x = node.point[column.index()];
            let inner = (x - range.min).min(range.max - x).max(0.);
            let left = (here.max - here.min) / (case.max - case.min).max(PHYSICAL);
            (width > PHYSICAL).then(|| ((inner / width + LEAST_SHARE) * left, (column, range)))
        });
        let best = candidates.max_by(|a, b| a.0.total_cmp(&b.0));
        best.map(|(_, division)| division)
    }
}

fn most_violated(rows: impl IntoIterator<Item = Cut>, point: &[f64]) -> Option<Cut> {
    let excess = |row: &Cut| row.excess(|v| point[v.index()]);
    rows.into_iter()
        .max_by(|a, b| excess(a).total_cmp(&excess(b)))
}

/// Range of `R q|q| − slope · q` over ranges of flows and resistances.
pub(super) fn friction_residual(flow: Bounds, resistance: Bounds, slope: f64) -> Bounds {
    // Linear in `R`, so the extremes are at its ends.
    let low = tunnel_residual_bounds(flow, resistance.min, slope);
    let high = tunnel_residual_bounds(flow, resistance.max, slope);
    Bounds::new(low.min.min(high.min), low.max.max(high.max))
}

/// Friction `h_a − h_b = R q|q|` between the ends of a tunnel, with `R` in a
/// range where a gate is adjustable.
#[derive(Clone, Debug)]
pub(super) struct Friction {
    /// Hydraulic step.
    pub t: usize,
    pub flow: VariableForm,
    pub source: HeadTerms,
    pub target: HeadTerms,
    pub resistance: Bounds,
    /// Flows that the case allows.
    pub range: Bounds,
    /// Column that is one if the gate has this position.
    pub chosen: Option<VarId>,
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
    fn closer(&self, node: &Region<'_>, scale: f64) -> Option<Cut> {
        let chosen = |v: VarId| node.ranges[v.index()].min > 1. - PHYSICAL;
        if !self.chosen.is_none_or(chosen) {
            return None;
        }
        let flow = meet(self.range, self.flow.bounds(node.ranges));
        let (source, target) = (self.source.lines(node), self.target.lines(node));
        let rows = self.slopes(flow, node).flat_map(|slope| {
            let residual = friction_residual(flow, self.resistance, slope);
            let [(high, low), (least, most)] = [
                (&source.above, &target.below),
                (&source.below, &target.above),
            ];
            // `h_a − h_b − slope q` lies between the ends of the residual.
            [
                at_most(
                    sum([(high, -1.), (low, 1.), (&self.flow, slope)]),
                    -residual.min,
                    scale,
                ),
                at_most(
                    sum([(least, 1.), (most, -1.), (&self.flow, -slope)]),
                    residual.max,
                    scale,
                ),
            ]
        });
        most_violated(rows, node.point)
    }

    /// Slopes of the secant, and of tangents at the solution and where a tangent
    /// passes through the curve at the far end `q` of the range: at `(1 − √2) q`.
    fn slopes(&self, flow: Bounds, node: &Region<'_>) -> impl Iterator<Item = f64> + use<> {
        let q = self.flow.value(node.point).clamp(flow.min, flow.max);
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
            level: Some(LakeLevel {
                law: Arc::new(Level {
                    curve,
                    path: vec![volume.clone()],
                    mean: volume,
                    range: volumes,
                }),
                zero: 0.,
            }),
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
            t: 0,
            flow: flow.clone(),
            source: lake(1, case[1]),
            target: lake(2, case[2]),
            resistance,
            range: case[FLOW],
            chosen: None,
        };
        let product = |side| Product {
            t: 0,
            flux: VariableForm::variable(FLUX, 1.),
            flow: flow.clone(),
            head: lake(1, case[1]),
            range: case[FLOW],
            side,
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
                    point: &solution,
                    ranges: &ranges,
                };
                let excess = |row: &Cut, x: &[f64]| row.excess(|v| x[v.index()]);

                let error = 40. * width;
                for law in &products {
                    let row = law.closer(&node, 1.).unwrap();
                    let height = |x: &[f64]| law.head.at(x).min;
                    let mut x = other;
                    x[FLUX] = x[FLOW] * height(&x);
                    assert!(excess(&row, &x) <= 1e-9, "{law:?} cuts off {x:?}");
                    let beyond = law.excess(&solution);
                    let left = beyond - excess(&row, &solution);
                    assert!(left < 30. * error, "{left} left of {law:?} at {width}");
                }

                let row = friction.closer(&node, 1.).unwrap();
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
