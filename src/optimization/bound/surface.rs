//! Upper planes for generated power in the coordinates of the energy balance.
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
//! not a sample. A generator curve enters through a line above it on the cell. Multiplying `c` by the on/off variable gives a row of the
//! commitment model that also holds when the unit is off.

use super::curves;
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::accuracy::LINEAR;
use crate::{Bounds, Efficiency, ElectricalEfficiency, Unit};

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

#[derive(Clone)]
struct Cell {
    flow: Bounds,
    head: Bounds,
    /// Bernstein coefficients of an upper bound on power.
    power: Polynomial,
}

/// Generated power of one unit over its discharge and net-head range.
#[derive(Clone)]
pub(super) struct PowerSurface {
    unit: Unit,
    cells: Vec<Cell>,
    loss: f64,
}

/// The heads `z` a unit can meet, as a function of its own discharge. The
/// supply tunnels carry at least `q + others`, which lowers the upper end.
#[derive(Clone, Copy, Debug)]
pub(super) struct Reach {
    pub flow: Bounds,
    pub head: Bounds,
    pub resistance: f64,
    pub others: f64,
    /// Highest head at any discharge.
    pub cap: f64,
}

impl Reach {
    /// Highest head at discharge `q`; nonincreasing in `q`.
    pub fn top(&self, q: f64) -> f64 {
        (self.head.max - self.resistance * (q + self.others).powi(2)).min(self.cap)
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
    pub fn new(unit: &Unit, flow: Bounds, head: Bounds) -> Self {
        Self::divided(unit, flow, head, FLOW_CELLS, HEAD_CELLS)
    }

    /// The same power over a part of the ranges.
    pub fn part(&self, flow: Bounds, head: Bounds) -> Self {
        Self::divided(&self.unit, flow, head, 8, 4)
    }

    /// Loss in the unit's own waterway at discharge `q`, m.
    pub fn drop(&self, q: f64) -> f64 {
        self.loss * q * q
    }

    fn divided(unit: &Unit, flow: Bounds, head: Bounds, across: usize, up: usize) -> Self {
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
        let (flows, heads) = match &unit.efficiency {
            Efficiency::Table(table) => curves::knots(table, flow, head),
            Efficiency::Quadratic { .. } => (vec![], vec![]),
        };
        let flows = subdivide(flows, flow, across);
        let heads = subdivide(heads, head, up);
        let mut cells = Vec::with_capacity(flows.len() * heads.len());
        for q in flows.windows(2) {
            for n in heads.windows(2) {
                let (flow, head) = (Bounds::new(q[0], q[1]), Bounds::new(n[0], n[1]));
                cells.push(Cell {
                    flow,
                    head,
                    power: power(unit, flow, head),
                });
            }
        }
        Self {
            unit: unit.clone(),
            cells,
            loss: unit.loss_factor,
        }
    }

    /// Power at discharge `q` and head `z` above the outlet, up to `limit`.
    pub fn power(&self, q: f64, z: f64, limit: f64) -> f64 {
        let head = (z - self.loss * q * q).max(1e-3);
        self.unit.trial_power(q, head).min(limit)
    }

    /// `(α, a)` of the tangent plane at `(q, z)`, by central differences.
    pub fn slopes(&self, q: f64, z: f64, limit: f64) -> (f64, f64) {
        let e = 1e-3 * q.max(1e-3);
        let d = 1e-3 * z.abs().max(1.);
        let by_head = (self.power(q, z + d, limit) - self.power(q, z - d, limit)) / (2. * d);
        let by_flow = (self.power(q + e, z, limit) - self.power(q - e, z, limit)) / (2. * e);
        // More head never lowers the ceiling, which keeps the plane valid
        // when tailrace losses exceed the least one counted in `z`.
        let energy = (by_head / q.max(1e-9)).max(0.);
        (energy, by_flow - energy * z)
    }

    /// Bound `min(P, limit) − α q z − a q` on every cell that meets `reach`
    /// and pass it on with the range of `z` on that cell.
    pub fn excess(
        &self,
        reach: &Reach,
        limit: f64,
        energy: f64,
        slope: f64,
        mut visit: impl FnMut(Bounds, f64),
    ) {
        for cell in &self.cells {
            let (q0, q1) = (cell.flow.min, cell.flow.max);
            let z = Bounds::new(
                cell.head.min + self.loss * q0 * q0,
                cell.head.max + self.loss * q1 * q1,
            );
            if q1 < reach.flow.min
                || q0 > reach.flow.max
                || z.max < reach.head.min
                || z.min > reach.top(q0)
            {
                continue;
            }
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
            visit(z, above.min(limit - least));
        }
    }

    /// The plane with the given slopes, or `None` when the unit cannot run.
    pub fn plane(&self, reach: &Reach, limit: f64, energy: f64, slope: f64) -> Option<Plane> {
        let mut on = f64::NEG_INFINITY;
        self.excess(reach, limit, energy, slope, |_, value| on = on.max(value));
        on.is_finite().then(|| Plane {
            energy,
            flow: slope,
            on: on + LINEAR * limit.max(1.),
        })
    }
}

/// Bernstein coefficients of `0.00981 q n η(q, n)` times the largest
/// generator efficiency on the cell.
fn power(unit: &Unit, flow: Bounds, head: Bounds) -> Polynomial {
    let (q0, w) = (flow.min, flow.max - flow.min);
    let (n0, d) = (head.min, head.max - head.min);
    // Turbine efficiency: cubic in discharge and at most quadratic in head.
    let mut efficiency = [[0.; 3]; 4];
    match &unit.efficiency {
        Efficiency::Table(table) => {
            let low = curves::coefficients(table, q0, w, head.min);
            let high = curves::coefficients(table, q0, w, head.max);
            for k in 0..4 {
                efficiency[k][0] = low[k];
                efficiency[k][1] = high[k] - low[k];
            }
        }
        Efficiency::Quadratic {
            peak,
            best_flow,
            flow_curvature,
            best_head,
            head_curvature,
        } => {
            let (u, v) = (q0 - best_flow, n0 - best_head);
            efficiency[0][0] = peak - flow_curvature * u * u - head_curvature * v * v;
            efficiency[1][0] = -2. * flow_curvature * u * w;
            efficiency[2][0] = -flow_curvature * w * w;
            efficiency[0][1] = -2. * head_curvature * v * d;
            efficiency[0][2] = -head_curvature * d * d;
        }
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
        let (slope, offset) = generator_line(&unit.electrical_efficiency, unit.power, shaft);
        for value in result.iter_mut().flatten() {
            *value = offset + slope * *value;
        }
    }
    result
}

/// A line above the electrical output `P = T η(P)` for shaft power `T` in
/// `shaft`, with the slope of the secant. On a segment `η = a + b P` the
/// output is `P = a T / (1 − b T)`, so its distance to a line of slope `σ`
/// peaks at an end of the segment or where `P' = a / (1 − b T)² = σ`.
fn generator_line(efficiency: &ElectricalEfficiency, rating: Bounds, shaft: Bounds) -> (f64, f64) {
    let (lo, hi) = (shaft.min.max(0.), shaft.max.max(0.));
    let curve = match efficiency {
        ElectricalEfficiency::Constant(value) => return (*value, 0.),
        ElectricalEfficiency::Curve(curve) => curve,
    };
    let output = |t: f64| efficiency.generator_output(rating, t).unwrap_or(t);
    let slope = if hi > lo {
        ((output(hi) - output(lo)) / (hi - lo)).max(0.)
    } else {
        0.
    };
    let (x, y) = (curve.coordinates(), curve.values());
    let mut points = vec![lo, hi];
    for (p, e) in x.windows(2).zip(y.windows(2)) {
        points.push(p[0] / e[0]);
        points.push(p[1] / e[1]);
        let b = (e[1] - e[0]) / (p[1] - p[0]);
        let a = e[0] - b * p[0];
        if b != 0. && slope > 0. && a > 0. {
            points.push((1. - (a / slope).sqrt()) / b);
        }
    }
    let offset = points
        .into_iter()
        .filter(|t| (lo..=hi).contains(t))
        .map(|t| output(t) - slope * t)
        .fold(f64::NEG_INFINITY, f64::max);
    (slope, offset + LINEAR * hi.max(1.))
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
        let surface = PowerSurface::new(&unit, flow, head);
        let gross = 100. + unit.loss_factor * 400.;
        let reach = Reach {
            flow,
            head: Bounds::new(gross, gross),
            resistance: 0.,
            others: 0.,
            cap: f64::INFINITY,
        };
        let power = surface.power(20., gross, unit.power.max);
        let plane = surface.plane(&reach, unit.power.max, 0., 0.).unwrap();
        assert!(
            (0. ..1e-6).contains(&(plane.on - power)),
            "{} {power}",
            plane.on
        );
    }

    /// Every operating point lies below every plane, and planes with the
    /// surface's own slopes are nearly tight at the point of contact.
    #[test]
    fn planes_cover_the_surface_and_touch_it() {
        for generator in [false, true] {
            let unit = table_unit(generator);
            let flow = unit.flow;
            let surface = PowerSurface::new(&unit, flow, Bounds::new(60., 130.));
            let reach = Reach {
                flow,
                head: Bounds::new(70., 128.),
                resistance: 0.002,
                others: 3.,
                cap: f64::INFINITY,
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
                    .plane(&reach, unit.power.max, energy, slope)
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
                // Cells at the edge of the reachable heads extend past it.
                assert!(nearest < 0.003 * unit.power.max, "{nearest} MW above");
            }
        }
    }
}
