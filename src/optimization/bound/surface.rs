//! Planes above and below the power of a unit.
//!
//! **Above**, in the coordinates of the energy balance.
//!
//! A unit draws discharge `q` from a node whose head, measured above the
//! lowest outlet head, is `z`. Its net head is `n = z − k q²`, where `k q²`
//! is the loss in its own waterway, and it removes energy flux `x = q z`:
//!
//! ```text
//!   P(q, n) ≤ α x + a q + c    for every operating point of the unit
//!   c = max over (q, n) of  P(q, n) − α q (n + k q²) − a q
//! ```
//!
//! On a cell between table knots the shaft power and both products are
//! polynomials in `(q, n)`. The largest Bernstein coefficient of a
//! polynomial bounds it from above on the whole cell, so `c` is a bound and
//! not a sample. A generator curve enters through a line above it on the cell.
//! Multiplying `c` by the on/off variable gives a row of the commitment model
//! that also holds when the unit is off.
//!
//! The cells are cut to the discharges and heads for which a plane is drawn. Over
//! narrow ranges they become those ranges, where the power is nearly a plane, so the
//! planes meet the power as the ranges shrink.
//!
//! **Below**, in `(q, z)`, where `z` is the head between both sides of the machine and
//! `n = z ∓ k q²` for a turbine or pump. The least Bernstein coefficient of
//! `P − a q − b z` bounds it from below in the same way. The shaft power `ρg q n / η` of a
//! pump is no polynomial, but `1/η` is convex, so that around the efficiency `η₀` in the
//! middle of a cell
//!
//! ```text
//!   1/η ≥ 2/η₀ − η/η₀²
//! ```
//!
//! and, for efficiencies between `m` and `M` on the cell, from above
//!
//! ```text
//!   1/η ≤ 1/m + 1/M − η/(m M)
//! ```
//!
//! Any slopes give a valid plane. Above, those that matter make it lowest at a point of the
//! commitment model, where it then touches the concave envelope of the power at the
//! corners of the cells.

use super::{
    curves,
    cuts::Inequality,
    local::{Argument, Law, Side},
    machine::{self, Surface},
};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::{
    accuracy::{LINEAR, PHYSICAL, ROUNDING},
    enclose,
};
use crate::{Bounds, Efficiency, ElectricalEfficiency, Unit, UnitMode};
use oximo::expr::VarId;
use std::{borrow::Cow, sync::Arc};

/// Rows: powers of the discharge coordinate. Columns: powers of the head
/// coordinate. Both coordinates run over [0, 1] on a cell.
type Polynomial = [[f64; 4]; 5];

const FLOW_CELLS: usize = 40;
const HEAD_CELLS: usize = 32;

/// `BINOMIAL[i][k] = C(i, k)`
const BINOMIAL: [[f64; 5]; 5] = [
    [1., 0., 0., 0., 0.],
    [1., 1., 0., 0., 0.],
    [1., 2., 1., 0., 0.],
    [1., 3., 3., 1., 0.],
    [1., 4., 6., 4., 1.],
];

/// Coefficient `i` of the degree-`n` Bernstein form of `Σ m_k s^k`.
fn bernstein(n: usize, i: usize, monomial: impl Fn(usize) -> f64) -> f64 {
    (0..=i)
        .map(|k| monomial(k) * BINOMIAL[i][k] / BINOMIAL[n][k])
        .sum()
}

/// Corners of cells: rising discharges, each with pairs of energy flux `q z` and power.
struct Corners(Vec<(f64, Vec<(f64, f64)>)>);

/// The lowest plane with slope `energy` above all corners at some `(q, x)`, where its
/// value would change by `rise` per unit of slope.
struct Touching {
    energy: f64,
    flow: f64,
    value: f64,
    rise: f64,
}

impl Corners {
    /// For a fixed `α` the highest `P − α x` of each discharge counts. The plane holds an
    /// edge of their concave hull over `q`.
    fn touching(&self, energy: f64, [q, x]: [f64; 2]) -> Touching {
        let slope = |a: &[f64; 3], b: &[f64; 3]| (b[1] - a[1]) / (b[0] - a[0]);
        let mut hull: Vec<[f64; 3]> = Vec::with_capacity(self.0.len());
        for (q, points) in &self.0 {
            let points = points.iter().map(|&(x, p)| [*q, p - energy * x, x]);
            let top = points.max_by(|a, b| a[1].total_cmp(&b[1])).unwrap();
            while let [.., a, b] = &hull[..]
                && slope(a, b) <= slope(b, &top)
            {
                hull.pop();
            }
            hull.push(top);
        }
        let end = hull
            .partition_point(|a| a[0] < q)
            .max(1)
            .min(hull.len() - 1);
        let (a, b) = (hull[end.saturating_sub(1)], hull[end]);
        let (flow, rate) = if end > 0 {
            (slope(&a, &b), (b[2] - a[2]) / (b[0] - a[0]))
        } else {
            (0., 0.)
        };
        let (height, drawn) = (a[1] + flow * (q - a[0]), a[2] + rate * (q - a[0]));
        Touching {
            energy,
            flow,
            value: energy * x + height,
            rise: x - drawn,
        }
    }

    /// The `α` beyond which every discharge has its highest `P − α x` at the lowest head.
    fn steepest(&self) -> f64 {
        let slopes = self.0.iter().flat_map(|(_, points)| {
            let lowest = points.iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
            points
                .iter()
                .map(move |b| (b.1 - lowest.1) / (b.0 - lowest.0))
        });
        slopes.filter(|a| a.is_finite()).fold(0., f64::max)
    }
}

#[derive(Clone)]
struct Cell {
    flow: Bounds,
    head: Bounds,
    /// Bernstein coefficients of a bound on power.
    power: Polynomial,
}

/// Power of one unit over its discharge and net-head range, held on one side.
pub(super) struct PowerSurface {
    unit: Unit,
    side: Side,
    cells: Vec<Cell>,
    /// `k` in the net head `n = z − k q²`. Negative for a pump, which lifts water by the
    /// loss as well.
    loss: f64,
}

/// The heads `z` a unit can meet, as a function of its own discharge. The
/// supply tunnels carry at least that, which lowers the upper end.
#[derive(Clone, Copy, Debug)]
pub(super) struct Reach {
    pub flow: Bounds,
    /// Heads at the intake.
    pub head: Bounds,
    /// Highest head at the supply, and the resistance from there to the intake.
    pub supply: f64,
    pub resistance: f64,
}

impl Reach {
    /// Highest head at discharge `q`; nonincreasing in `q`.
    pub fn top(&self, q: f64) -> f64 {
        self.head.max.min(self.supply - self.resistance * q * q)
    }
}

/// `α`, `a` and `c` of one plane, with power in MW.
#[derive(Clone, Copy, Debug)]
pub(super) struct Plane {
    pub energy: f64,
    pub flow: f64,
    pub on: f64,
}

impl PowerSurface {
    /// `head` must cover every net head the unit can run at.
    pub fn new(unit: &Unit, flow: Bounds, head: Bounds, side: Side) -> Self {
        let head = Bounds::new(head.min.max(0.), head.max.max(1e-6));
        let subdivide = |mut knots: Vec<f64>, range: Bounds, count: usize| {
            for i in 0..=count {
                knots.push(range.min + (range.max - range.min) * i as f64 / count as f64);
            }
            knots.sort_unstable_by(f64::total_cmp);
            let merge = LINEAR * (range.max - range.min);
            knots.dedup_by(|b, a| *b - *a <= merge);
            // A single head or discharge is a cell too.
            if let [only] = knots[..] {
                knots.push(only);
            }
            knots
        };
        let (flows, heads) = match (&unit.pump_characteristic, &unit.efficiency) {
            (Some(pump), _) => {
                let heads = pump.heads().iter().copied();
                let inner = heads.filter(|h| head.min < *h && *h < head.max);
                (vec![], inner.collect())
            }
            (None, Efficiency::Table(table)) => curves::knots(table, flow, head),
            (None, Efficiency::Quadratic { .. }) => (vec![], vec![]),
        };
        let flows = subdivide(flows, flow, FLOW_CELLS);
        let heads = subdivide(heads, head, HEAD_CELLS);
        let mut cells = Vec::with_capacity(flows.len() * heads.len());
        for q in flows.windows(2) {
            for n in heads.windows(2) {
                let (flow, head) = (Bounds::new(q[0], q[1]), Bounds::new(n[0], n[1]));
                cells.push(Cell {
                    flow,
                    head,
                    power: power(unit, flow, head, side),
                });
            }
        }
        Self {
            unit: unit.clone(),
            side,
            cells,
            loss: unit.loss_factor * unit.mode.power_sign(),
        }
    }

    /// Power at discharge `q` and head `z` between both sides, up to `limit`.
    pub fn power(&self, q: f64, z: f64, limit: f64) -> f64 {
        let head = (z - self.loss * q * q).max(1e-3);
        self.unit.trial_power(q, head).min(limit)
    }

    /// Most power that counts while the power is held below the surface.
    fn limit(&self) -> f64 {
        match self.side {
            Side::Above => f64::INFINITY,
            Side::Below => self.unit.power.max,
        }
    }

    /// The parts of the cells within `reach`.
    fn within(&self, reach: &Reach) -> Vec<Cow<'_, Cell>> {
        let cells = self.cells.iter().filter_map(|cell| {
            let flow = Bounds::new(
                cell.flow.min.max(reach.flow.min),
                cell.flow.max.min(reach.flow.max),
            );
            let [a, b] = [flow.min, flow.max].map(|q| self.loss * q * q);
            let head = Bounds::new(
                cell.head.min.max(reach.head.min - a.max(b)),
                cell.head.max.min(reach.top(flow.min) - a.min(b)),
            );
            if flow.min > flow.max || head.min > head.max {
                return None;
            }
            if (flow, head) == (cell.flow, cell.head) {
                return Some(Cow::Borrowed(cell));
            }
            let power = power(&self.unit, flow, head, self.side);
            Some(Cow::Owned(Cell { flow, head, power }))
        });
        cells.collect()
    }

    fn corners(&self, cells: &[Cow<'_, Cell>], limit: f64) -> Corners {
        let mut corners: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
        for cell in cells {
            for (q, i) in [(cell.flow.min, 0), (cell.flow.max, 4)] {
                let at = corners.iter().rposition(|c| c.0 == q);
                let at = at.unwrap_or_else(|| {
                    corners.push((q, vec![]));
                    corners.len() - 1
                });
                for (n, j) in [(cell.head.min, 0), (cell.head.max, 3)] {
                    let x = q * (n + self.loss * q * q);
                    corners[at].1.push((x, cell.power[i][j].min(limit)));
                }
            }
        }
        Corners(corners)
    }

    /// The plane that is lowest at a point `(q, z)`, to within `tolerance`, of all those
    /// above the corners of the cells. `None` when the unit cannot run. Its value there,
    ///
    /// ```text
    ///   G(α) = α q z + [concave envelope over q of max over z (P − α q z)],   α ≥ 0
    /// ```
    ///
    /// is convex and piecewise linear in `α`. Two lines that touch `G` on either side
    /// of its least value cross no higher than that. At the crossing `G` meets them, or
    /// gives a closer line. More head never lowers the plane, which keeps it valid when
    /// tailrace losses exceed the least one counted in `z`.
    pub fn touching(
        &self,
        reach: &Reach,
        limit: f64,
        [q, z]: [f64; 2],
        tolerance: f64,
    ) -> Option<Plane> {
        let cells = self.within(reach);
        let corners = self.corners(&cells, limit);
        if corners.0.is_empty() {
            return None;
        }
        let at = |energy: f64| corners.touching(energy, [q, q * z]);
        let (mut low, mut high) = (at(0.), at(corners.steepest()));
        while low.rise <= 0. && high.rise > low.rise {
            let level = |line: &Touching| line.value - line.rise * line.energy;
            let crossing = (level(&low) - level(&high)) / (high.rise - low.rise);
            let new = at(crossing.clamp(low.energy, high.energy));
            if new.value <= low.value + low.rise * (new.energy - low.energy) + tolerance {
                return self.plane(&cells, limit, [new.energy, new.flow]);
            }
            if new.rise <= 0. {
                low = new;
            } else {
                high = new;
            }
        }
        self.plane(&cells, limit, [low.energy, low.flow])
    }

    /// The plane with the given slopes, or `None` when the unit cannot run.
    fn plane(
        &self,
        cells: &[Cow<'_, Cell>],
        limit: f64,
        [energy, slope]: [f64; 2],
    ) -> Option<Plane> {
        // The largest `min(P, limit) − α q z − a q` on the cells.
        let mut on = f64::NEG_INFINITY;
        for cell in cells {
            let (q0, q1) = (cell.flow.min, cell.flow.max);
            // α q (n + k q²) + a q in the cell coordinates (s, r).
            let (w, n0, d) = (q1 - q0, cell.head.min, cell.head.max - cell.head.min);
            let k = self.loss;
            let constant = [
                q0 * (energy * (n0 + k * q0 * q0) + slope),
                w * (energy * (n0 + 3. * k * q0 * q0) + slope),
                3. * energy * k * q0 * w * w,
                energy * k * w * w * w,
                0.,
            ];
            let linear = [energy * q0 * d, energy * w * d];
            let mut above = f64::NEG_INFINITY;
            let mut least = f64::INFINITY;
            for i in 0..5 {
                let base = bernstein(4, i, |k| constant[k]);
                let tilt = linear[0] + linear[1] * i as f64 / 4.;
                for j in 0..4 {
                    let plane = base + tilt * j as f64 / 3.;
                    above = above.max(cell.power[i][j] - plane);
                    least = least.min(plane);
                }
            }
            on = on.max(above.min(limit - least));
        }
        on.is_finite().then(|| Plane {
            energy,
            flow: slope,
            on: on + LINEAR * limit.max(1.),
        })
    }

    /// The greatest `c` with `P ≥ a q + b z + c` that the cells show, or `None` when the
    /// unit cannot run.
    pub fn below(&self, reach: &Reach, [a, b]: [f64; 2]) -> Option<f64> {
        let mut least = f64::INFINITY;
        let mut size: f64 = 0.;
        for cell in self.within(reach) {
            let (q, w) = (cell.flow.min, cell.flow.max - cell.flow.min);
            let (n, d) = (cell.head.min, cell.head.max - cell.head.min);
            // a q + b (n + k q²) in the cell coordinates.
            let k = b * self.loss;
            let plane = [(a + k * q) * q + b * n, (a + 2. * k * q) * w, k * w * w];
            for (i, row) in cell.power.iter().enumerate() {
                let base = bernstein(4, i, |m| plane.get(m).copied().unwrap_or(0.));
                for (j, &power) in row.iter().enumerate() {
                    let plane = base + b * d * j as f64 / 3.;
                    least = least.min(power - plane);
                    size = size.max(power.abs() + plane.abs());
                }
            }
        }
        least.is_finite().then_some(least - ROUNDING * size)
    }
}

/// For a product `q z` the closest planes below are parallel to the edges that meet at its
/// least and at its greatest corner (McCormick). Here we take the same two pairs of edges.
/// From above, the product in the lowest `P ≤ α q z + a q + c` at the point, with `α ≥ 0`,
/// lies below the planes through the edges that meet at the two other corners `(q₀, z₀)`:
///
/// ```text
///   q z ≤ z₀ q + q₀ z − q₀ z₀
/// ```
impl Surface for PowerSurface {
    fn side(&self) -> Side {
        self.side
    }

    fn value(&self, flow: f64, head: f64) -> f64 {
        self.power(flow, head, self.limit())
    }

    fn planes(&self, [q, z]: [Bounds; 2], point: [f64; 2], tolerance: f64) -> Vec<machine::Plane> {
        let reach = Reach {
            flow: q,
            head: z,
            supply: z.max,
            resistance: 0.,
        };
        if self.side == Side::Below {
            let touching = self.touching(&reach, self.limit(), point, tolerance);
            let planes = touching.into_iter().flat_map(|plane| {
                [(q.min, z.max), (q.max, z.min)].map(|(q, z)| {
                    let per_head = plane.energy * q;
                    [
                        plane.flow + plane.energy * z,
                        per_head,
                        plane.on - per_head * z,
                    ]
                })
            });
            return planes.collect();
        }
        let slope = |range: Bounds, at: &dyn Fn(f64) -> f64| {
            let width = range.max - range.min;
            let slope = (at(range.max) - at(range.min)) / width;
            if slope.is_finite() { slope } else { 0. }
        };
        let corners = [(q.min, z.min), (q.max, z.max)].into_iter();
        let planes = corners.filter_map(|(flow, head)| {
            let per_flow = slope(q, &|q| self.value(q, head));
            let per_head = slope(z, &|z| self.value(flow, z));
            let on = self.below(&reach, [per_flow, per_head])?;
            Some([per_flow, per_head, on])
        });
        planes.collect()
    }
}

/// Generated power of one unit in one step: `P ≤ P(q, n)` while it runs, else zero.
pub(super) struct Power {
    pub surface: Arc<PowerSurface>,
    pub power: VarId,
    pub flow: VarId,
    pub on: VarId,
    /// Energy flux above the lowest outlet head.
    pub energy: VarId,
    /// Head at the intake, above the datum.
    pub source: Argument,
    /// Elevation behind the machines.
    pub behind: Argument,
    /// The datum, as an elevation.
    pub datum: f64,
    /// Discharges of the unit while it runs.
    pub range: Bounds,
    /// Highest head at the supply, and the resistance from there to the intake.
    pub supply: f64,
    pub resistance: f64,
    /// Most power, MW.
    pub limit: f64,
    /// Units of the columns.
    pub power_scale: f64,
    pub flow_scale: f64,
    pub energy_scale: f64,
    pub hours: f64,
    /// Greatest price, currency per MWh.
    pub price: f64,
}

impl Power {
    /// The lowest outlet head above the datum. The energy of the unit counts from it.
    fn lowest(&self) -> f64 {
        self.behind.range.min - self.datum
    }

    /// Discharges, and heads above the lowest outlet.
    fn reach(&self, node: Option<&[Bounds]>) -> Reach {
        let (source, behind) = (self.source.within(node), self.behind.within(node));
        let [low, high] = [behind.max, behind.min].map(|level| level - self.datum);
        let here = node.map_or(self.range, |ranges| {
            let column = ranges[self.flow.index()];
            let scaled = Bounds::new(column.min * self.flow_scale, column.max * self.flow_scale);
            let min = self.range.min.max(scaled.min);
            Bounds::new(min, self.range.max.min(scaled.max).max(min))
        });
        Reach {
            flow: here,
            head: Bounds::new(source.min - low, source.max - high),
            supply: self.supply - high,
            resistance: self.resistance,
        }
    }

    /// Share of the step in which the unit runs, and its discharge, head and energy flux
    /// above the lowest outlet then. `None` if it does not.
    fn running(&self, point: &[f64]) -> Option<(f64, [f64; 2])> {
        let on = point[self.on.index()];
        if on < PHYSICAL {
            return None;
        }
        let reach = self.reach(None);
        let flow = point[self.flow.index()] * self.flow_scale;
        let energy = point[self.energy.index()] * self.energy_scale - self.lowest() * flow;
        let q = (flow / on).clamp(reach.flow.min, reach.flow.max);
        let top = reach.top(q).max(reach.head.min);
        let z = (energy / flow.max(LINEAR)).clamp(reach.head.min, top);
        Some((on, [q, z]))
    }

    /// `P ≤ α (x − outlet q) + a q + c · on`.
    fn row(&self, plane: Plane) -> Inequality {
        let s = self.power_scale;
        let slope = plane.flow - plane.energy * self.lowest();
        Inequality {
            terms: vec![
                (self.power, 1.),
                (self.energy, -plane.energy * self.energy_scale / s),
                (self.flow, -slope * self.flow_scale / s),
                (self.on, -plane.on / s),
            ],
            upper: 0.,
        }
    }
}

impl Law for Power {
    fn excess(&self, point: &[f64]) -> f64 {
        self.running(point).map_or(0., |(on, [q, z])| {
            let most = on * self.surface.power(q, z, self.limit);
            point[self.power.index()] - most / self.power_scale
        })
    }

    fn worth_at(&self, _: &[f64]) -> f64 {
        self.price * self.hours * self.power_scale
    }

    fn initial(&self, energy: f64) -> Vec<Inequality> {
        let reach = self.reach(None);
        let tolerance = (energy / self.hours).max(PHYSICAL * self.power_scale);
        let head = |q: f64| reach.top(q).max(reach.head.min);
        let touch = |q: f64| {
            let at = [q, head(q)];
            self.surface.touching(&reach, self.limit, at, tolerance)
        };
        let height = |p: &Plane, q: f64| (p.energy * head(q) + p.flow) * q + p.on;
        let planes = enclose(reach.flow, tolerance, touch, height);
        planes.into_iter().map(|plane| self.row(plane)).collect()
    }

    fn rows(&self, point: &[f64], node: Option<&[Bounds]>, tolerance: f64) -> Vec<Inequality> {
        let plane = self.running(point).and_then(|(_, at)| {
            let (reach, tolerance) = (self.reach(node), tolerance.max(PHYSICAL) * self.power_scale);
            self.surface.touching(&reach, self.limit, at, tolerance)
        });
        plane.map(|plane| self.row(plane)).into_iter().collect()
    }

    fn columns(&self) -> Vec<usize> {
        let heads = [&self.source, &self.behind].into_iter();
        let heads = heads.flat_map(|x| x.form.coefficients.keys().copied());
        heads.chain([self.flow.index()]).collect()
    }
}

/// Bernstein coefficients of a polynomial on the given side of the power on a cell: the
/// shaft power, and a line on that side of the curve of the generator or motor.
fn power(unit: &Unit, flow: Bounds, head: Bounds, side: Side) -> Polynomial {
    let (q0, w) = (flow.min, flow.max - flow.min);
    let (n0, d) = (head.min, head.max - head.min);
    // Turbine efficiency: cubic in discharge and at most quadratic in head.
    let mut efficiency = [[0.; 3]; 4];
    match (&unit.pump_characteristic, &unit.efficiency) {
        (Some(pump), _) => {
            let [low, high] = [head.min, head.max].map(|h| pump.trial_efficiency(h));
            efficiency[0] = [low, high - low, 0.];
        }
        (None, Efficiency::Table(table)) => {
            let low = curves::coefficients(table, q0, w, head.min);
            let high = curves::coefficients(table, q0, w, head.max);
            for k in 0..4 {
                efficiency[k][0] = low[k];
                efficiency[k][1] = high[k] - low[k];
            }
        }
        (
            None,
            Efficiency::Quadratic {
                peak,
                best_flow,
                flow_curvature,
                best_head,
                head_curvature,
            },
        ) => {
            let (u, v) = (q0 - best_flow, n0 - best_head);
            efficiency[0][0] = peak - flow_curvature * u * u - head_curvature * v * v;
            efficiency[1][0] = -2. * flow_curvature * u * w;
            efficiency[2][0] = -flow_curvature * w * w;
            efficiency[0][1] = -2. * head_curvature * v * d;
            efficiency[0][2] = -head_curvature * d * d;
        }
    }
    // Shaft power of a pump, from its efficiencies on the cell.
    let mut pumped = None;
    if unit.mode == UnitMode::Pump {
        let corners =
            |i: usize, j: usize| bernstein(3, i, |a| bernstein(2, j, |b| efficiency[a][b]));
        let values = (0..4).flat_map(|i| (0..3).map(move |j| corners(i, j)));
        let (least, most) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
            (a.min(v), b.max(v))
        });
        let middle = [1., 0.5, 0.25, 0.125];
        let rows = efficiency.iter().zip(middle);
        let at = rows.map(|(row, s)| s * (row[0] + row[1] / 2. + row[2] / 4.));
        let middle: f64 = at.sum();
        // The line `sum − η / product` on the given side of `1/η`.
        let (sum, product) = match side {
            Side::Below if least > 0. => ((1. / least + 1. / most), least * most),
            Side::Below => return [[f64::INFINITY; 4]; 5],
            Side::Above => {
                let middle = if middle > 0. { middle } else { 1. };
                (2. / middle, middle * middle)
            }
        };
        for value in efficiency.iter_mut().flatten() {
            *value /= -product;
        }
        efficiency[0][0] += sum;
        let lifted = |q: f64, n: f64| WATER_WEIGHT * q * n;
        let greatest = if least > 0. {
            lifted(flow.max, head.max) / least
        } else {
            f64::INFINITY
        };
        pumped = Some(Bounds::new(lifted(flow.min, head.min) / most, greatest));
    }
    let mut monomial = [[0.; 4]; 5];
    for (i, row) in efficiency.iter().enumerate() {
        for (j, &e) in row.iter().enumerate() {
            let e = WATER_WEIGHT * e;
            monomial[i][j] += q0 * n0 * e;
            monomial[i + 1][j] += w * n0 * e;
            monomial[i][j + 1] += q0 * d * e;
            monomial[i + 1][j + 1] += w * d * e;
        }
    }
    let mut result = [[0.; 4]; 5];
    let mut shaft = Bounds::new(f64::INFINITY, 0.);
    for (i, row) in result.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = bernstein(4, i, |a| bernstein(3, j, |b| monomial[a][b]));
            shaft.min = shaft.min.min(*value);
            shaft.max = shaft.max.max(*value);
        }
    }
    if unit.electrical_efficiency != ElectricalEfficiency::Constant(1.) {
        let (slope, offset) = electrical_line(unit, pumped.unwrap_or(shaft), side);
        for value in result.iter_mut().flatten() {
            *value = offset + slope * *value;
        }
    }
    result
}

/// A line `P = σ T + c` on the given side of the electrical power `P` for shaft power `T`
/// in `shaft`, with the slope of the secant. On a segment `η = a + b P` of the curve,
///
/// ```text
///   generator   P = T η(P)     P' = a / (1 − b T)²
///   motor       T = P η(P)     P' = 1 / (a + 2 b P)
/// ```
///
/// so the distance to the line is greatest at an end of the segment or where `P' = σ`.
fn electrical_line(unit: &Unit, shaft: Bounds, side: Side) -> (f64, f64) {
    let (efficiency, rating) = (&unit.electrical_efficiency, unit.power);
    let curve = match (efficiency, unit.mode) {
        (ElectricalEfficiency::Constant(value), UnitMode::Generate) => return (*value, 0.),
        (ElectricalEfficiency::Constant(value), UnitMode::Pump) => return (1. / value, 0.),
        (ElectricalEfficiency::Curve(curve), _) => curve,
    };
    // Shaft power at an electrical power.
    let at = |p: f64| match unit.mode {
        UnitMode::Generate => p / efficiency.at(p),
        UnitMode::Pump => p * efficiency.at(p),
    };
    let lo = shaft.min.max(0.);
    let hi = match unit.mode {
        UnitMode::Generate => shaft.max.max(0.),
        // While it runs, a pump takes at most its rated power.
        UnitMode::Pump => shaft.max.min(at(rating.max)).max(lo),
    };
    let power = |t: f64| {
        let power = match unit.mode {
            UnitMode::Generate => efficiency.generator_output(rating, t),
            UnitMode::Pump => efficiency.motor_input(rating, t),
        };
        // A machine gives at most what it takes.
        power.unwrap_or(match (unit.mode, side) {
            (UnitMode::Generate, Side::Above) => 0.,
            (UnitMode::Pump, Side::Below) => rating.max,
            _ => t,
        })
    };
    let slope = if hi > lo {
        ((power(hi) - power(lo)) / (hi - lo)).max(0.)
    } else {
        0.
    };
    let (x, y) = (curve.coordinates(), curve.values());
    let mut points = vec![lo, hi];
    for (p, e) in x.windows(2).zip(y.windows(2)) {
        points.extend([at(p[0]), at(p[1])]);
        let b = (e[1] - e[0]) / (p[1] - p[0]);
        let a = e[0] - b * p[0];
        if b != 0. && slope > 0. && a > 0. {
            points.push(match unit.mode {
                UnitMode::Generate => (1. - (a / slope).sqrt()) / b,
                UnitMode::Pump => {
                    let p = (1. / slope - a) / (2. * b);
                    p * (a + b * p)
                }
            });
        }
    }
    let offsets = points
        .into_iter()
        .filter(|t| (lo..=hi).contains(t))
        .map(|t| power(t) - slope * t);
    let offset = match side {
        Side::Below => offsets.fold(f64::NEG_INFINITY, f64::max) + LINEAR * hi.max(1.),
        Side::Above => offsets.fold(f64::INFINITY, f64::min) - LINEAR * hi.max(1.),
    };
    (slope, offset)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{TableCurve, TurbineTable};

    fn table_unit(generator: bool) -> Unit {
        let curve = |y: [f64; 4]| TableCurve::new(vec![8., 14., 22., 30.], y.to_vec()).unwrap();
        let mut unit: Unit = serde_json::from_value(serde_json::json!({
            "name": "G", "plant": "P", "flow": {"min": 8., "max": 30.},
            "power": {"min": 0., "max": 25.}, "head": {"min": 60., "max": 130.},
            "loss_factor": 0.004,
            "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": 20.,
                "flow_curvature": 0.0006, "best_head": 95., "head_curvature": 0.00002}
        }))
        .unwrap();
        if generator {
            unit.efficiency = Efficiency::Table(
                TurbineTable::new(
                    vec![70., 100., 120.],
                    vec![
                        curve([0.74, 0.86, 0.90, 0.85]),
                        curve([0.78, 0.89, 0.93, 0.88]),
                        curve([0.77, 0.90, 0.92, 0.89]),
                    ],
                    vec![Bounds::new(8., 30.); 3],
                    Default::default(),
                )
                .unwrap(),
            );
            unit.electrical_efficiency =
                TableCurve::new(vec![0., 10., 40.], vec![0.93, 0.975, 0.985])
                    .unwrap()
                    .into();
        }
        unit
    }

    #[test]
    fn a_unit_at_a_fixed_head_and_discharge_has_a_plane_through_its_power() {
        let unit = table_unit(false);
        let (flow, head) = (Bounds::new(20., 20.), Bounds::new(100., 100.));
        let surface = PowerSurface::new(&unit, flow, head, Side::Below);
        let gross = 100. + unit.loss_factor * 400.;
        let reach = Reach {
            flow,
            head: Bounds::new(gross, gross),
            supply: gross,
            resistance: 0.,
        };
        let power = surface.power(20., gross, unit.power.max);
        let plane = surface
            .plane(&surface.within(&reach), unit.power.max, [0., 0.])
            .unwrap();
        assert!(
            (0. ..1e-6).contains(&(plane.on - power)),
            "{} {power}",
            plane.on
        );
    }

    /// The plane made for a point is the lowest there, also of those made for others
    /// and where power is not concave, and it lies above the power.
    #[test]
    fn a_touching_plane_is_the_lowest_at_its_point() {
        let unit = table_unit(true);
        let surface = PowerSurface::new(&unit, unit.flow, Bounds::new(60., 130.), Side::Below);
        // More than the unit yields: a cell across its limit has a looser bound.
        let (limit, tolerance) = (40., 1e-6);
        let reach = Reach {
            flow: unit.flow,
            head: Bounds::new(70., 128.),
            supply: 128.,
            resistance: 0.002,
        };
        let points = (0..=6).flat_map(|i| (0..=4).map(move |k| (i, k)));
        let points = points.map(|(i, k)| {
            let q = 8. + 22. * f64::from(i) / 6.;
            [q, 70. + (reach.top(q) - 70.) * f64::from(k) / 4.]
        });
        let planes = points.map(|at| (at, surface.touching(&reach, limit, at, tolerance).unwrap()));
        let planes: Vec<_> = planes.collect();
        // The corners leave out what the power rises above them within a cell.
        let within_cells = 1e-3 * limit;
        for ([q, z], own) in &planes {
            let value = |p: &Plane| (p.energy * z + p.flow) * q + p.on;
            assert!(value(own) >= surface.power(*q, *z, limit));
            for (_, other) in &planes {
                let (own, other) = (value(own), value(other));
                assert!(own <= other + within_cells, "{q} {z}: {own} {other}");
            }
        }
    }

    /// Every operating point lies below every plane, and planes with the
    /// surface's own slopes are nearly tight at the point of contact.
    #[test]
    fn planes_cover_the_surface_and_touch_it() {
        for generator in [false, true] {
            let unit = table_unit(generator);
            let flow = unit.flow;
            let surface = PowerSurface::new(&unit, flow, Bounds::new(60., 130.), Side::Below);
            let reach = Reach {
                flow,
                head: Bounds::new(70., 128.),
                supply: 128.,
                resistance: 0.002,
            };
            let power = |q: f64, z: f64| {
                unit.trial_power(q, z - unit.loss_factor * q * q)
                    .min(unit.power.max)
            };
            for (qc, zc) in [(12., 90.), (19., 110.), (24., 100.)] {
                let e = 1e-4;
                let energy = (power(qc, zc + e) - power(qc, zc - e)) / (2. * e) / qc;
                let slope = (power(qc + e, zc) - power(qc - e, zc)) / (2. * e) - energy * zc;
                let plane = surface
                    .plane(&surface.within(&reach), unit.power.max, [energy, slope])
                    .unwrap();
                let mut nearest = f64::INFINITY;
                for i in 0..=110 {
                    let q = 8. + 0.2 * f64::from(i);
                    for j in 0..=116 {
                        let z = 70. + 0.5 * f64::from(j);
                        if z > reach.top(q) {
                            continue;
                        }
                        let gap = plane.energy * q * z + plane.flow * q + plane.on - power(q, z);
                        assert!(gap >= 0., "{q} {z} {gap}");
                        nearest = nearest.min(gap);
                    }
                }
                assert!(nearest < 0.003 * unit.power.max, "{nearest} MW above");
            }
        }
    }

    /// Around any operating point the lowest plane approaches the power as the
    /// discharges and heads for which it is drawn shrink.
    #[test]
    fn planes_meet_the_power_in_narrow_ranges() {
        for generator in [false, true] {
            let unit = table_unit(generator);
            let surface = PowerSurface::new(&unit, unit.flow, Bounds::new(60., 130.), Side::Below);
            let limit = 40.;
            for (q, z) in [(9.3, 75.), (15.1, 101.7), (22., 100.), (28.4, 118.)] {
                let mut last = f64::INFINITY;
                for width in [1., 1e-1, 1e-2, 1e-3] {
                    let reach = Reach {
                        flow: Bounds::new(q - width, q + width),
                        head: Bounds::new(z - width, z + width),
                        supply: z + width,
                        resistance: 0.,
                    };
                    let plane = surface.touching(&reach, limit, [q, z], 1e-9).unwrap();
                    let above = (plane.energy * z + plane.flow) * q + plane.on;
                    let gap = above - surface.power(q, z, limit);
                    assert!(gap >= 0. && gap <= last, "{q} {z} {width}: {gap} {last}");
                    last = gap;
                }
                assert!(last < 1e-4, "{q} {z}: {last} MW");
            }
        }
    }

    /// In narrow ranges the planes below the power of a turbine or pump approach it at
    /// least in proportion to their width, as at a kink of the efficiency table. No
    /// operating point lies below them.
    #[test]
    fn planes_below_meet_the_power_in_narrow_ranges() {
        for (electrical, mode) in [false, true].into_iter().flat_map(|e| {
            let modes = [UnitMode::Generate, UnitMode::Pump].into_iter();
            modes.map(move |mode| (e, mode))
        }) {
            let mut unit = table_unit(electrical);
            (unit.mode, unit.power.max) = (mode, 40.);
            let surface = PowerSurface::new(&unit, unit.flow, Bounds::new(60., 130.), Side::Above);
            for (q, z) in [(9.3, 85.), (15.1, 101.7), (22., 100.), (28.4, 110.)] {
                let mut gaps = vec![];
                for width in [2., 0.2, 0.02] {
                    let (flow, head) = (
                        Bounds::new(q - width, q + width),
                        Bounds::new(z - width, z + width),
                    );
                    let reach = Reach {
                        flow,
                        head,
                        supply: head.max,
                        resistance: 0.,
                    };
                    let power = |q: f64, z: f64| surface.power(q, z, f64::INFINITY);
                    let a = (power(flow.max, z) - power(flow.min, z)) / (2. * width);
                    let b = (power(q, head.max) - power(q, head.min)) / (2. * width);
                    let on = surface.below(&reach, [a, b]).unwrap();
                    for i in 0..=10 {
                        for j in 0..=10 {
                            let at = |x: f64, k: i32| x + width * (f64::from(k) / 5. - 1.);
                            let (q, z) = (at(q, i), at(z, j));
                            let plane = a * q + b * z + on;
                            let runs = unit.flow.contains(q) && power(q, z) <= unit.power.max;
                            assert!(!runs || plane <= power(q, z), "{mode:?} {q} {z} {width}");
                        }
                    }
                    gaps.push(power(q, z) - a * q - b * z - on);
                }
                assert!(
                    gaps[2] < gaps[0] / 50.,
                    "{mode:?} {electrical} {q} {z}: {gaps:?}"
                );
            }
        }
    }
}
