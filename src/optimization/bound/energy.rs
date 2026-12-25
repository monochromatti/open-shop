//! Energy conserved through each pressure network, as rows of the linear master.
//!
//! Tunnels join reservoirs and junctions into pressure networks. Measure
//! heads above one datum `D` per network. A flow `Q` at head `h` carries the
//! energy flux `Q h` (m³/s · m). For a hydraulic step of duration `T`:
//!
//! ```text
//!   reservoir   Ψ(V) = ∫ (level(v) − D) dv   gives   dΨ/dt = h (inflow − outflow), so
//!               Σ leaving energy ≤ (Ψ(V[t]) − Ψ(V[t+1])) / T + arriving energy
//!   tunnel      delivered = entering − loss,   loss ≥ R |Q|³
//!   junction    Σ drawn by units and leaving tunnels ≤ Σ delivered
//!   unit        x + y = q h_source,   y ≥ q (h_outlet − lowest outlet head)
//!               P ≤ α x + a q + c · on                              (surface.rs)
//! ```
//!
//! The generated power of all units on a network is thus limited by one
//! account of stored energy, inflow and friction, instead of by separate
//! head ranges in every step. The level increases with volume, so `Ψ` is
//! convex: tangents bound it below, and a chord over the reachable volumes
//! bounds it above. Products of a flow and a head use the planes through
//! the corners of their ranges (McCormick). Every row holds for all
//! feasible schedules.
//!
//! The tangents to the loss and the unit planes are added where a solution
//! of the master violates the physical law (`violated`).

use super::{
    gates::{Branch, Gates},
    hydraulics::Network,
    relaxation::storage_residual_bounds,
    relaxation::tunnel_residual_bounds,
    surface::{Plane, PowerSurface, Reach},
};
use crate::numerics::accuracy::{EQUATION, LINEAR, PHYSICAL};
use crate::{
    Bounds, Error, PreparedProblem, StorageCurve, UnitMode,
    numerics::LinearForm,
    optimization::{
        master::Master,
        nlp::{
            linear_expression,
            piqp::{CscMatrix, PiqpSolver},
        },
    },
};
use oximo::prelude::*;

/// Energy flux in m³/s · m, about 0.05 MW, below which a tunnel's loss
/// waits for separation.
const INITIAL_LOSS: f64 = 5.;

/// `Σ terms ≤ upper`, found by separation from a point.
pub(super) struct Row {
    pub terms: Vec<(VarId, f64)>,
    pub upper: f64,
}

impl Row {
    /// `Σ terms − upper` at a point.
    pub fn excess(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.terms.iter().map(|&(v, a)| a * x(v)).sum::<f64>() - self.upper
    }
}

/// A head above the datum: linear upper and lower estimates and its range.
#[derive(Clone, Copy)]
struct Head<'m> {
    above: Expr<'m>,
    below: Expr<'m>,
    range: Bounds,
}

struct UnitStep {
    power: VarId,
    flow: VarId,
    on: VarId,
    energy: VarId,
    reach: Reach,
    limit: f64,
}

struct UnitRows {
    surface: PowerSurface,
    power_scale: f64,
    /// Lowest outlet head, tailrace loss included, less the datum.
    outlet: Vec<f64>,
    steps: Vec<Option<UnitStep>>,
}

/// Friction `loss · w² ≥ R|q|³` of the discharge through one gate position,
/// with `w = 1` where the gate has no choice.
struct TunnelStep {
    /// Hydraulic step.
    t: usize,
    flow: VarId,
    loss: VarId,
    chosen: Option<VarId>,
    resistance: f64,
    range: Bounds,
}

/// The law `E = Ψ(V)` of stored energy at one hydraulic vertex. The linear
/// rows hold `E` below the chord of the convex `Ψ` over a range of volumes,
/// which is exact only at the ends of that range.
pub(super) struct Store {
    pub volume: VarId,
    pub energy: VarId,
    curve: StorageCurve,
    storage: Bounds,
    start: f64,
    datum: f64,
    unit: f64,
    /// Highest price of one unit of the energy column.
    pub price: f64,
}

impl Store {
    /// `Ψ` at a storage fraction, in units of the energy column.
    pub fn law(&self, fraction: f64) -> f64 {
        let v = self.storage.min + fraction * (self.storage.max - self.storage.min);
        (v - self.start) * (self.curve.trial_mean_level(self.start, v) - self.datum) / self.unit
    }

    /// `E ≤` chord of `Ψ` between two storage fractions.
    pub fn chord(&self, low: f64, high: f64) -> Row {
        let (a, b) = (self.law(low), self.law(high));
        let slope = (b - a) / (high - low);
        let pad = LINEAR * a.abs().max(b.abs()).max(1.);
        Row {
            terms: vec![(self.energy, 1.), (self.volume, -slope)],
            upper: a - slope * low + pad,
        }
    }
}

/// Columns needed to separate the nonlinear laws.
pub(super) struct EnergyRows {
    units: Vec<Option<UnitRows>>,
    /// Units of one plant, which share its head.
    stations: Vec<Vec<usize>>,
    tunnels: Vec<TunnelStep>,
    pub stores: Vec<Store>,
    hours: Vec<f64>,
    /// Highest price, currency per MWh.
    price: f64,
    flow_scale: f64,
    pub energy_scale: f64,
}

/// Power of one m³/s · m of energy flux, MW.
const GRAVITY: f64 = 0.00981;

fn highest_price(problem: &PreparedProblem<'_>) -> f64 {
    problem.case().prices.iter().copied().fold(0., f64::max)
}

fn id(x: Expr<'_>) -> VarId {
    x.var_id().unwrap()
}

/// One more column, for a quantity that only some steps need.
pub(super) fn column<'m>(model: &'m Model, range: Bounds) -> Result<Expr<'m>, Error> {
    let next = model.num_variables();
    variable!(model, auxiliary[k in next..=next]);
    model.set_bounds(auxiliary[[next]], range.min, range.max)?;
    Ok(auxiliary[[next]].into())
}

/// Lines around `h_a − h_b = R Q |Q|` for one gate position. A position not
/// chosen carries no water and leaves the head difference free.
fn head_law<'m>(
    model: &'m Model,
    branch: &Branch<'m>,
    source: Head<'m>,
    target: Head<'m>,
    zero: Expr<'m>,
    scale: f64,
) {
    let chosen = branch
        .chosen
        .map_or(zero + 1., |w| model.variable_handle(w).into());
    let drop = Bounds::new(
        source.range.min - target.range.max,
        source.range.max - target.range.min,
    );
    let largest = branch.range.min.abs().max(branch.range.max.abs());
    for fraction in [0., 0.5, 1.] {
        let slope = 2. * branch.resistance_max * largest * fraction;
        let low = tunnel_residual_bounds(branch.range, branch.resistance, slope);
        let high = tunnel_residual_bounds(branch.range, branch.resistance_max, slope);
        let residual = Bounds::new(low.min.min(high.min), low.max.max(high.max));
        let line = branch.flow * (branch.flow_scale * slope);
        let bound = |law: f64, free: f64| chosen * (law - free) + free;
        let (most, least) = (source.above - target.below, source.below - target.above);
        constraint!(
            model,
            (most - line) / scale >= bound(residual.min, drop.min) / scale - EQUATION
        );
        constraint!(
            model,
            (least - line) / scale <= bound(residual.max, drop.max) / scale + EQUATION
        );
    }
}

/// Corner planes above `y ≤ q h`.
fn product_ceiling<'m>(
    model: &'m Model,
    y: impl Into<Expr<'m>>,
    q: Expr<'m>,
    flow: Bounds,
    h: Head<'m>,
    s: f64,
) {
    let y = y.into();
    for (corner, limit) in [(h.range.min, flow.max), (h.range.max, flow.min)] {
        let head = if limit >= 0. { h.above } else { h.below };
        constraint!(model, y / s <= (q * corner + (head - corner) * limit) / s);
    }
}

/// Corner planes below `y ≥ q h`.
fn product_floor<'m>(
    model: &'m Model,
    y: impl Into<Expr<'m>>,
    q: Expr<'m>,
    flow: Bounds,
    h: Head<'m>,
    s: f64,
) {
    let y = y.into();
    for (corner, limit) in [(h.range.min, flow.min), (h.range.max, flow.max)] {
        let head = if limit >= 0. { h.below } else { h.above };
        constraint!(model, y / s >= (q * corner + (head - corner) * limit) / s);
    }
}

/// Lines `(volume, level, slope)` above the level curve on a volume range:
/// the upper hull of a table, tangents to a concave parabola, else the chord.
fn level_lines(curve: &StorageCurve, range: Bounds) -> Vec<(f64, f64, f64)> {
    let level = |v: f64| curve.trial_level(v);
    if range.max <= range.min {
        return vec![(range.min, level(range.min), 0.)];
    }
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
    let mut hull: Vec<(f64, f64)> = Vec::new();
    let knots = match curve {
        StorageCurve::Table(table) => table.coordinates(),
        StorageCurve::Polynomial { .. } => &[],
    };
    for v in std::iter::once(range.min)
        .chain(
            knots
                .iter()
                .copied()
                .filter(|&v| range.min < v && v < range.max),
        )
        .chain([range.max])
    {
        let h = level(v);
        while let [.., a, b] = hull.as_slice()
            && (b.1 - a.1) * (v - b.0) <= (h - b.1) * (b.0 - a.0)
        {
            hull.pop();
        }
        hull.push((v, h));
    }
    hull.windows(2)
        .map(|w| (w[0].0, w[0].1, (w[1].1 - w[0].1) / (w[1].0 - w[0].0)))
        .collect()
}

/// Largest slope of the level curve on a volume range.
fn steepest(curve: &StorageCurve, range: Bounds) -> f64 {
    match curve {
        StorageCurve::Polynomial {
            reference_volume,
            slope,
            curvature,
            ..
        } => [range.min, range.max]
            .map(|v| (slope + 2. * curvature * (v - reference_volume)).abs())
            .into_iter()
            .fold(0., f64::max),
        StorageCurve::Table(table) => table
            .coordinates()
            .windows(2)
            .zip(table.values().windows(2))
            .map(|(v, h)| ((h[1] - h[0]) / (v[1] - v[0])).abs())
            .fold(0., f64::max),
    }
}

impl<'m> Network<'_, 'm> {
    /// Group nodes joined by ordinary tunnels. A free outfall or an exposed
    /// mouth breaks the head relation, so such a tunnel joins nothing.
    fn pressure_networks(&self, problem: &PreparedProblem<'_>) -> Vec<usize> {
        let system = &problem.case().system;
        let topology = &problem.data.topology;
        let count = system.reservoirs.len() + system.junctions.len() + system.boundaries.len();
        let mut group: Vec<usize> = (0..count).collect();
        for (e, &(a, b)) in topology.tunnel_nodes.iter().enumerate() {
            if joined(problem, e) {
                let (keep, drop) = (group[a].min(group[b]), group[a].max(group[b]));
                for g in &mut group {
                    if *g == drop {
                        *g = keep;
                    }
                }
            }
        }
        group
    }

    /// Mean volume of reservoir `r` over step `t`, by the rule that also
    /// averages its level.
    pub(super) fn mean_volume(
        &self,
        problem: &PreparedProblem<'_>,
        r: usize,
        t: usize,
    ) -> Expr<'m> {
        let v = problem.case().system.reservoirs[r].storage;
        let path = &problem.routing.storage_shape[r][t];
        problem.routing.head_rules[r][t].terms(path).fold(
            self.zero + v.min,
            |sum, (left, right, weight)| {
                let f = (path[left].0 + path[right].0) / 2.;
                let a = linear_expression(&path[left].1, self.columns, self.zero);
                let b = linear_expression(&path[right].1, self.columns, self.zero);
                sum + ((self.storage[r][t] * (1. - f) + self.storage[r][t + 1] * f)
                    * (v.max - v.min)
                    + (a + b) / 2.)
                    * weight
            },
        )
    }

    /// Mean head of reservoir `r` over part of a step: the average of the
    /// level over a straight volume path lies below any line above a curve.
    fn lake_head(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        r: usize,
        t: usize,
        mean_volume: Expr<'m>,
        datum: f64,
    ) -> Result<Head<'m>, Error> {
        let lake = &problem.case().system.reservoirs[r];
        let range = self.storage_domain[r][t];
        let lines = level_lines(&lake.level, range);
        let expression = |&(v, h, slope): &(f64, f64, f64)| (mean_volume - v) * slope + (h - datum);
        let above = if let [line] = lines.as_slice() {
            expression(line)
        } else {
            let level = |v| (lake.level.trial_level(v) - datum) / self.head_unit;
            let ceiling = column(model, Bounds::new(level(range.min), level(range.max)))?;
            for line in &lines {
                constraint!(model, ceiling <= expression(line) / self.head_unit);
            }
            ceiling * self.head_unit
        };
        let (lo, hi) = (
            lake.level.trial_level(range.min),
            lake.level.trial_level(range.max),
        );
        let slope = if range.max > range.min {
            (hi - lo) / (range.max - range.min)
        } else {
            0.
        };
        let error = storage_residual_bounds(&lake.level, range, range.min, lo, slope);
        Ok(Head {
            above,
            below: (mean_volume - range.min) * slope + (lo + error.min - datum),
            range: Bounds::new(lo - datum, hi - datum),
        })
    }

    /// Rows of the module equations, and the columns to separate from.
    pub(super) fn conserve_energy(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        gates: &mut Gates<'m>,
        domains: &[Vec<Bounds>],
    ) -> Result<EnergyRows, Error> {
        let system = &problem.case().system;
        let topology = &problem.data.topology;
        let mesh = &problem.mesh;
        let (nr, nu, nt) = (system.reservoirs.len(), system.units.len(), mesh.dt.len());
        let ne = system.tunnels.len();
        let group = self.pressure_networks(problem);
        let nodes = group.len();
        // The datum is the lowest head of a node with its own supply.
        let mut datum = vec![f64::INFINITY; nodes];
        for n in (0..nr).chain(nr + system.junctions.len()..nodes) {
            for row in domains {
                datum[group[n]] = datum[group[n]].min(row[n].min);
            }
        }
        for n in 0..nodes {
            if !datum[n].is_finite() {
                datum[n] = domains.iter().map(|row| row[n].min).fold(0., f64::min);
            }
        }
        let datum: Vec<f64> = (0..nodes).map(|n| datum[group[n]]).collect();
        let s = master.flow_scale * self.head_unit;

        variable!(model, unit_energy[g in 0..nu, t in 0..nt]);
        variable!(model, outlet_energy[g in 0..nu, t in 0..nt] >= 0.);
        variable!(model, tunnel_energy[e in 0..ne, t in 0..nt]);
        variable!(model, tunnel_loss[e in 0..ne, t in 0..nt] >= 0.);
        let (stored, stores) = self.stored_energy(problem, model, master, &datum, s)?;

        let mut unit_rows: Vec<Option<UnitRows>> = (0..nu).map(|_| None).collect();
        for (g, unit) in system.units.iter().enumerate() {
            if unit.mode == UnitMode::Generate {
                let (a, b) = topology.unit_nodes[g];
                let mut head = Bounds::new(f64::INFINITY, 0.);
                let mut flow = Bounds::new(f64::INFINITY, 0.);
                for (t, &j) in mesh.interval.iter().enumerate() {
                    let n = problem.unit_head_from_nodes(g, j, domains[t][a], domains[t][b]);
                    head = Bounds::new(head.min.min(n.min), head.max.max(n.max));
                    let q = problem.unit_discharge_bounds(g, j);
                    if q.min <= q.max && q.max > 0. {
                        flow = Bounds::new(flow.min.min(q.min), flow.max.max(q.max));
                    }
                }
                if flow.min < flow.max || flow.max > 0. {
                    unit_rows[g] = Some(UnitRows {
                        surface: PowerSurface::new(unit, flow, head),
                        power_scale: unit.power.max.max(1.),
                        outlet: Vec::with_capacity(nt),
                        steps: Vec::with_capacity(nt),
                    });
                }
            }
        }
        let mut tunnels = Vec::new();
        for (t, &j) in mesh.interval.iter().enumerate() {
            let head: Vec<Head<'m>> = (0..nodes)
                .map(|n| {
                    if n < nr {
                        self.lake_head(
                            problem,
                            model,
                            n,
                            t,
                            self.mean_volume(problem, n, t),
                            datum[n],
                        )
                    } else {
                        let range =
                            Bounds::new(domains[t][n].min - datum[n], domains[t][n].max - datum[n]);
                        Ok(Head {
                            above: self.zero + range.max,
                            below: self.zero + range.min,
                            range,
                        })
                    }
                })
                .collect::<Result<_, Error>>()?;
            // Energy leaving each node less energy arriving through tunnels.
            let mut leaving = vec![self.zero; nodes];
            for g in 0..nu {
                let (source, target) = topology.unit_nodes[g];
                let limits = &problem.data.operating.units[g][j];
                let flow = Bounds::new(0., limits.flow.max.max(0.));
                let q = self.flow[g][t];
                let x = unit_energy[[g, t]] * s;
                let from = head[source];
                let Some(rows) = &mut unit_rows[g] else {
                    model.fix(outlet_energy[[g, t]], 0.)?;
                    product_floor(model, x, q, flow, from, s);
                    let top = flow.max * from.range.max.max(0.) / s;
                    let low = (flow.max * from.range.min / s).min(0.);
                    model.set_bounds(unit_energy[[g, t]], low, top)?;
                    leaving[source] = leaving[source] + x;
                    continue;
                };
                // Heads are received above the outlet floor. The least
                // tailrace loss is part of the outlet head.
                let plant = &system.plants[topology.unit_plants[g]];
                let floor = plant.outlet_head_floor.unwrap_or(f64::NEG_INFINITY);
                let lowest = domains[t][target].min.max(floor);
                let rise = (domains[t][target].max - lowest).max(0.);
                let tail = topology.tailwater[topology.unit_plants[g]].as_ref().map_or(
                    Bounds::new(0., 0.),
                    |curve| {
                        let total: f64 = topology.plant_units[topology.unit_plants[g]]
                            .iter()
                            .map(|&g| problem.data.operating.units[g][j].flow.max)
                            .sum();
                        curve.range(0., total)
                    },
                );
                let y = outlet_energy[[g, t]] * s;
                model.set_bounds(outlet_energy[[g, t]], 0., flow.max * rise / s)?;
                if rise > 0. {
                    let shift = datum[target] - lowest;
                    constraint!(
                        model,
                        y / s >= (q * rise + (head[target].below + (shift - rise)) * flow.max) / s
                    );
                }
                let low = from.range.min - rise;
                model.set_bounds(
                    unit_energy[[g, t]],
                    (flow.max * low / s).min(0.),
                    (flow.max * from.range.max / s).max(0.),
                )?;
                constraint!(model, x / s <= q * (from.range.max / s));
                constraint!(model, x / s >= q * (low / s));
                if source < nr {
                    product_ceiling(model, x + y, q, flow, from, s);
                    product_floor(model, x + y, q, flow, from, s);
                } else if let Some(r) = self.sole_supply(problem, &group, source)
                    && head[r].range.min >= from.range.min
                {
                    // Without other supplies no head exceeds the lake level.
                    let low = from.range.min;
                    constraint!(
                        model,
                        (x + y) / s <= (q * low + (head[r].above - low) * flow.max) / s
                    );
                }
                leaving[source] = leaving[source] + x + y;
                let discharge = problem.unit_discharge_bounds(g, j);
                let runs = discharge.max > 0. && discharge.min <= discharge.max;
                rows.outlet.push(lowest + tail.min - datum[source]);
                rows.steps.push(runs.then(|| {
                    let (resistance, root) = supply_resistance(problem, source, j);
                    UnitStep {
                        power: id(master.power[[g, t]].into()),
                        flow: id(master.flow[[g, t]].into()),
                        on: id(master.on[[g, j]].into()),
                        energy: id(unit_energy[[g, t]].into()),
                        reach: Reach {
                            flow: discharge,
                            head: Bounds::new(
                                low - (tail.max - tail.min),
                                domains[t][root].max - datum[source],
                            ),
                            resistance,
                            others: 0.,
                        },
                        limit: limits.power.max,
                    }
                }));
            }
            for (e, &(a, b)) in topology.tunnel_nodes.iter().enumerate() {
                let q = self.tunnel[e][t];
                let flow = master.tunnel_bounds(problem, e, t);
                let x = tunnel_energy[[e, t]] * s;
                let loss = tunnel_loss[[e, t]] * s;
                let most = flow.min.abs().max(flow.max.abs());
                let reach = |h: Bounds| most * h.min.abs().max(h.max.abs()) / s;
                let span = reach(head[a].range);
                model.set_bounds(tunnel_energy[[e, t]], -span, span)?;
                product_floor(model, x, q, flow, head[a], s);
                if !joined(problem, e) {
                    // The far end does not share the datum. Value its
                    // arrivals separately, at that node's own head.
                    model.fix(tunnel_loss[[e, t]], 0.)?;
                    leaving[a] = leaving[a] + x;
                    if topology.tunnel_outfalls[e].is_none() {
                        let span = reach(head[b].range);
                        let arriving = column(model, Bounds::new(-span, span))?;
                        product_ceiling(model, arriving * s, q, flow, head[b], s);
                        leaving[b] = leaving[b] - arriving * s;
                    }
                    continue;
                }
                product_ceiling(model, x, q, flow, head[a], s);
                product_ceiling(model, x - loss, q, flow, head[b], s);
                product_floor(model, x - loss, q, flow, head[b], s);
                let open = || {
                    problem.data.operating.tunnels[e][j]
                        .positions
                        .iter()
                        .filter(|p| p.opening > 0.)
                };
                let largest = open().map(|p| p.resistance_max).fold(0., f64::max);
                let cube = |q: f64| largest * q.abs().powi(3);
                model.set_bounds(tunnel_loss[[e, t]], 0., cube(most) / s)?;
                if flow.max > flow.min {
                    let slope = (cube(flow.max) - cube(flow.min)) / (flow.max - flow.min);
                    let offset = cube(flow.min) - slope * flow.min;
                    constraint!(model, loss / s <= (q * slope + offset) / s);
                }
                let branches = &mut gates.branches[e][t];
                let several = branches.len() > 1;
                let mut sum = self.zero;
                let lakes = |n: usize| !(nr..nr + system.junctions.len()).contains(&n);
                for branch in branches {
                    // At levels known from storage, discharge and level
                    // difference determine each other at a given position.
                    if branch.chosen.is_some() || (lakes(a) && lakes(b)) {
                        head_law(model, branch, head[a], head[b], self.zero, self.head_unit);
                    }
                    let share = if several {
                        column(model, Bounds::new(0., cube(most) / s))?
                    } else {
                        tunnel_loss[[e, t]].into()
                    };
                    sum = sum + share;
                    branch.loss = Some(id(share));
                    if branch.resistance > 0. {
                        tunnels.push(TunnelStep {
                            t,
                            flow: id(branch.flow),
                            loss: id(share),
                            chosen: branch.chosen,
                            resistance: branch.resistance,
                            range: flow,
                        });
                    }
                }
                if several {
                    constraint!(model, sum == tunnel_loss[[e, t]]);
                }
                leaving[a] = leaving[a] + x;
                leaving[b] = leaving[b] - x + loss;
            }
            // Water a unit delivers to another node arrives with its head.
            for g in 0..nu {
                let target = topology.unit_nodes[g].1;
                let arrives = topology
                    .incidence
                    .get(target)
                    .is_some_and(|row| row.iter().any(|&(unit, sign)| unit == g && sign > 0.));
                if arrives && (nr..nr + system.junctions.len()).contains(&target) {
                    let highest = head[target].range.max.max(0.);
                    leaving[target] = leaving[target] - self.flow[g][t] * highest;
                }
            }
            for &junction in &leaving[nr..nr + system.junctions.len()] {
                constraint!(model, junction / s <= 0.);
            }
            for r in 0..nr {
                let arriving = self.arriving_energy(problem, model, master, r, t, datum[r], s)?;
                let change = stored[r][t] - stored[r][t + 1];
                constraint!(
                    model,
                    leaving[r] / s <= change / (3600. * mesh.dt[t]) + arriving / s
                );
            }
        }
        let mut stations: Vec<Vec<usize>> = topology.plant_units.clone();
        for units in &mut stations {
            units.retain(|&g| unit_rows[g].is_some());
        }
        stations.retain(|units| (2..=6).contains(&units.len()));
        Ok(EnergyRows {
            units: unit_rows,
            stations,
            tunnels,
            stores,
            hours: mesh.dt.clone(),
            price: highest_price(problem),
            flow_scale: master.flow_scale,
            energy_scale: s,
        })
    }

    /// `Ψ(V[t]) / s` for each reservoir and hydraulic vertex, enclosed by its
    /// chord and tangents over the reachable volumes.
    fn stored_energy(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        datum: &[f64],
        s: f64,
    ) -> Result<(Vec<Vec<Expr<'m>>>, Vec<Store>), Error> {
        let system = &problem.case().system;
        let nt = problem.mesh.dt.len();
        let price = highest_price(problem);
        let mut stores = Vec::new();
        variable!(model, energy_content[r in 0..system.reservoirs.len(), t in 0..=nt]);
        for (r, lake) in system.reservoirs.iter().enumerate() {
            let volume = lake.storage;
            let start = lake.initial_storage;
            let content = |v: f64| (v - start) * (lake.level.trial_mean_level(start, v) - datum[r]);
            // One unit of the scaled row is one scaled energy flux for an hour.
            let unit = 3600. * s;
            for t in 0..=nt {
                let range = self.vertex_domain[r][t];
                let e = energy_content[[r, t]];
                let pad = LINEAR
                    * content(range.max)
                        .abs()
                        .max(content(range.min).abs())
                        .max(unit);
                model.set_bounds(
                    e,
                    (content(range.min) - pad) / unit,
                    (content(range.max) + pad) / unit,
                )?;
                if range.max <= range.min {
                    continue;
                }
                stores.push(Store {
                    volume: id(master.storage[[r, t]].into()),
                    energy: id(e.into()),
                    curve: lake.level.clone(),
                    storage: volume,
                    start,
                    datum: datum[r],
                    unit,
                    // One m³ falling one metre yields 0.00981 / 3600 MWh.
                    price: price * GRAVITY * s,
                });
                let v = self.storage[r][t] * (volume.max - volume.min) + volume.min;
                let chord = (content(range.max) - content(range.min)) / (range.max - range.min);
                constraint!(
                    model,
                    e <= ((v - range.min) * chord + (content(range.min) + pad)) / unit
                );
                for k in 0..=6 {
                    let at = range.min + (range.max - range.min) * f64::from(k) / 6.;
                    let slope = lake.level.trial_level(at) - datum[r];
                    constraint!(model, e >= ((v - at) * slope + (content(at) - pad)) / unit);
                }
            }
        }
        let stored = (0..system.reservoirs.len())
            .map(|r| {
                (0..=nt)
                    .map(|t| (energy_content[[r, t]] * 3600.).into())
                    .collect()
            })
            .collect();
        Ok((stored, stores))
    }

    /// Mean of `arrival × head` over a step, above the datum. Withdrawals
    /// count as negative arrivals. The volume path is straight between
    /// arrival events, so each piece has a constant rate and its own head.
    #[allow(clippy::too_many_arguments)]
    fn arriving_energy(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        r: usize,
        t: usize,
        datum: f64,
        s: f64,
    ) -> Result<Expr<'m>, Error> {
        let routing = &problem.routing;
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        let topology = &problem.data.topology;
        let lake = &problem.case().system.reservoirs[r];
        let span = lake.storage.max - lake.storage.min;
        let nu = problem.case().system.units.len();
        let outlets = (nu + topology.tunnel_nodes.len()) * nt..routing.primary_columns;
        let inflow = problem.data.operating.reservoirs[r].inflow[mesh.interval[t]];
        let (mut arrivals, mut withdrawals) = (LinearForm::default(), LinearForm::default());
        arrivals.constant = inflow + routing.reservoir_net[r][t].constant;
        for (&k, &a) in &routing.reservoir_net[r][t].coefficients {
            let form = if outlets.contains(&k) {
                &mut withdrawals
            } else {
                &mut arrivals
            };
            form.add_scaled(&LinearForm::variable(k, a), 1.);
        }
        for &(g, sign) in &topology.incidence[r] {
            if sign > 0. {
                arrivals.add_scaled(&LinearForm::variable(g * nt + t, sign), 1.);
            }
        }
        let path = &routing.storage_shape[r][t];
        let seconds = 3600. * mesh.dt[t];
        let rule = &routing.head_rules[r][t];
        let mean_volume = |terms: &[(usize, usize, f64)]| {
            let whole: f64 = terms.iter().map(|&(_, _, w)| w).sum();
            terms
                .iter()
                .fold(self.zero + lake.storage.min, |sum, &(left, right, w)| {
                    let f = (path[left].0 + path[right].0) / 2.;
                    let correction = linear_expression(&path[left].1, self.columns, self.zero)
                        + linear_expression(&path[right].1, self.columns, self.zero);
                    sum + ((self.storage[r][t] * (1. - f) + self.storage[r][t + 1] * f) * span
                        + correction / 2.)
                        * (w / whole)
                })
        };
        let terms: Vec<_> = rule.terms(path).collect();
        // Rate, its range at every instant, mean head and share of the step.
        let mut pieces: Vec<(LinearForm, Bounds, Head<'m>, f64)> = Vec::new();
        let mut total = self.zero;
        if matches!(rule, crate::river::HeadRule::Chords) {
            for term in &terms {
                let &(left, right, weight) = term;
                let head = self.lake_head(problem, model, r, t, mean_volume(&[*term]), datum)?;
                let mut rate = arrivals.clone();
                let width = path[right].0 - path[left].0;
                rate.add_scaled(&path[right].1, 1. / (seconds * width));
                rate.add_scaled(&path[left].1, -1. / (seconds * width));
                let bounds = rate.bounds(&master.column_bounds);
                pieces.push((rate, bounds, head, weight));
            }
        } else {
            // The arrival varies within the step, and the unit head is a
            // quadrature of the level rather than its exact mean. The two
            // differ by at most the level change during the step.
            let j = mesh.interval[t];
            let system = &problem.case().system;
            let units = &problem.data.operating.units;
            let mut rate = Bounds::new(inflow, inflow);
            for (i, river) in system.rivers.iter().enumerate() {
                if river.target == lake.name {
                    let c = problem.data.operating.river_capacity[i][j];
                    let low = if river.law.is_delta() { -c } else { 0. };
                    rate = rate.add_scaled(1., Bounds::new(low, c));
                }
            }
            let mut pressurized = 0.;
            for &(g, sign) in &topology.incidence[r] {
                let q = units[g][j].flow.max.max(0.);
                if sign > 0. {
                    rate.max += q;
                } else {
                    pressurized += q;
                }
            }
            for &(e, _) in &topology.tunnel_incidence[r] {
                let b = master.tunnel_bounds(problem, e, t);
                pressurized += b.min.abs().max(b.max.abs());
            }
            let released = withdrawals.bounds(&master.column_bounds);
            let domain = self.storage_domain[r][t];
            let swing = (pressurized
                + rate.min.abs().max(rate.max.abs())
                + released.min.abs().max(released.max.abs()))
                * seconds;
            let error = steepest(&lake.level, domain) * swing.min(domain.max - domain.min);
            let mut head = self.lake_head(problem, model, r, t, mean_volume(&terms), datum)?;
            head.above = head.above + error;
            head.below = head.below - error;
            total = total + pressurized * error;
            pieces.push((arrivals, rate, head, 1.));
        }
        let released = withdrawals.bounds(&master.column_bounds);
        for (form, bounds, head, weight) in
            pieces.into_iter().flat_map(|(rate, bounds, head, weight)| {
                [
                    (rate, bounds, head, weight),
                    (withdrawals.clone(), released, head, weight),
                ]
            })
        {
            if form.coefficients.is_empty() {
                let h = if form.constant >= 0. {
                    head.above
                } else {
                    head.below
                };
                total = total + h * (form.constant * weight);
                continue;
            }
            let most = bounds.min.abs().max(bounds.max.abs());
            let pad = LINEAR * most.max(1.);
            let bounds = Bounds::new(bounds.min - pad, bounds.max + pad);
            let q = linear_expression(&form, self.columns, self.zero);
            let high = head.range.min.abs().max(head.range.max.abs());
            let span = (most + pad) * high / s;
            let arriving = column(model, Bounds::new(-span, span))?;
            product_ceiling(model, arriving * s, q, bounds, head, s);
            total = total + arriving * (s * weight);
        }
        Ok(total)
    }

    /// The only reservoir or boundary of a junction's network, when no unit
    /// or separated tunnel delivers into the network's junctions.
    fn sole_supply(
        &self,
        problem: &PreparedProblem<'_>,
        group: &[usize],
        node: usize,
    ) -> Option<usize> {
        let system = &problem.case().system;
        let topology = &problem.data.topology;
        let junctions = system.reservoirs.len()..system.reservoirs.len() + system.junctions.len();
        let mut supply = None;
        for n in (0..group.len()).filter(|&n| group[n] == group[node]) {
            if junctions.contains(&n) {
                if topology.incidence[n].iter().any(|&(_, sign)| sign > 0.)
                    || topology.tunnel_incidence[n]
                        .iter()
                        .any(|&(e, _)| !joined(problem, e))
                {
                    return None;
                }
            } else if supply.replace(n).is_some() {
                return None;
            }
        }
        supply
    }
}

/// Whether the friction law links the heads at both ends of a tunnel.
fn joined(problem: &PreparedProblem<'_>, e: usize) -> bool {
    let tunnel = &problem.case().system.tunnels[e];
    problem.data.topology.tunnel_outfalls[e].is_none()
        && tunnel.source_mouth.is_none()
        && tunnel.target_mouth.is_none()
}

/// Resistance met by all water drawn at `node`, and the node it leads to.
/// Pipes between the same two nodes share the flow at least loss when
/// `R_eq = (Σ 1/√R)⁻²`; the walk stops where supplies meet.
fn supply_resistance(problem: &PreparedProblem<'_>, node: usize, j: usize) -> (f64, usize) {
    let system = &problem.case().system;
    let topology = &problem.data.topology;
    let nr = system.reservoirs.len();
    let junction = |n: usize| (nr..nr + system.junctions.len()).contains(&n);
    let other = |e: usize, n: usize| {
        let (a, b) = topology.tunnel_nodes[e];
        if a == n { b } else { a }
    };
    // Whether water can come from the far side of tunnel `e`.
    let supplies = |e: usize, n: usize| {
        let mut seen = vec![n];
        let mut pending = vec![other(e, n)];
        while let Some(v) = pending.pop() {
            if !junction(v) || topology.incidence[v].iter().any(|&(_, s)| s > 0.) {
                return true;
            }
            seen.push(v);
            for &(k, _) in &topology.tunnel_incidence[v] {
                if !joined(problem, k) {
                    return true;
                }
                let w = other(k, v);
                if k != e && !seen.contains(&w) {
                    pending.push(w);
                } else if k != e && w == n {
                    // A loop back to this node.
                    return true;
                }
            }
        }
        false
    };
    let mut total = 0.;
    let mut at = node;
    let mut visited = vec![node];
    while junction(at) {
        if topology.incidence[at].iter().any(|&(_, s)| s > 0.)
            || topology.tunnel_incidence[at]
                .iter()
                .any(|&(e, _)| !joined(problem, e))
        {
            break;
        }
        let feeds: Vec<usize> = topology.tunnel_incidence[at]
            .iter()
            .map(|&(e, _)| e)
            .filter(|&e| supplies(e, at) && !(visited.len() > 1 && visited.contains(&other(e, at))))
            .collect();
        let Some(&first) = feeds.first() else { break };
        let next = other(first, at);
        if feeds.iter().any(|&e| other(e, at) != next) || visited.contains(&next) {
            break;
        }
        let conductance: f64 = feeds
            .iter()
            .map(|&e| {
                problem.data.operating.tunnels[e][j]
                    .positions
                    .iter()
                    .filter(|p| p.opening > 0.)
                    .map(|p| p.resistance)
                    .fold(f64::INFINITY, f64::min)
                    .sqrt()
                    .recip()
            })
            .sum();
        if conductance > 0. && conductance.is_finite() {
            total += conductance.powi(-2);
        }
        visited.push(next);
        at = next;
    }
    (total, at)
}

impl EnergyRows {
    /// Tangents and unit planes violated by a point of the master.
    ///
    /// The laws may together overstate income by `budget`. With equal parts,
    /// one law may be exceeded by the power that is worth its part at the
    /// highest price.
    pub(super) fn violated(&self, x: impl Fn(VarId) -> f64, budget: f64) -> Vec<Row> {
        let mut rows = Vec::new();
        let steps = self.hours.len();
        let units = self.units.iter().flatten().count() + self.stations.len();
        let part = budget / (self.tunnels.len() + units * steps).max(1) as f64;
        let excess = |t: usize| {
            (part / (self.hours[t] * self.price)).max(EQUATION * self.energy_scale * GRAVITY)
        };
        for step in &self.tunnels {
            let share = step.chosen.map_or(1., &x);
            if share < PHYSICAL {
                continue;
            }
            let q = x(step.flow) * self.flow_scale / share;
            let loss = x(step.loss) * self.energy_scale;
            let law = share * step.resistance * q.abs().powi(3);
            if loss < law - excess(step.t) / GRAVITY {
                rows.push(self.loss_tangent(step, q));
            }
        }
        for unit in self.units.iter().flatten() {
            for (t, step) in unit.steps.iter().enumerate() {
                if let Some(step) = step {
                    rows.extend(self.violated_plane(unit, step, unit.outlet[t], &x, excess(t)));
                }
            }
        }
        for units in &self.stations {
            for t in 0..self.units[units[0]].as_ref().unwrap().steps.len() {
                rows.extend(self.violated_station_plane(units, t, &x, excess(t)));
            }
        }
        rows
    }

    /// Tangents at the capacity and part loads, and planes at three loads of
    /// each unit, before any solution is known.
    pub(super) fn initial(&self) -> Vec<Row> {
        let mut rows = Vec::new();
        for step in &self.tunnels {
            // The tangent at Q meets zero loss at 2Q/3, where the next one
            // is most useful.
            for end in [step.range.min, step.range.max] {
                let mut q = end;
                for _ in 0..3 {
                    if step.resistance * q.abs().powi(3) > INITIAL_LOSS {
                        rows.push(self.loss_tangent(step, q));
                    }
                    q *= 2. / 3.;
                }
            }
        }
        let planes = |unit: &UnitRows| {
            let mut rows = Vec::new();
            for (t, step) in unit.steps.iter().enumerate() {
                let Some(step) = step else { continue };
                let reach = step.above(unit.outlet[t]);
                for load in [0.55, 0.8, 0.98] {
                    let q =
                        step.reach.flow.min + load * (step.reach.flow.max - step.reach.flow.min);
                    let z = reach.top(q).max(reach.head.min);
                    let (energy, slope) = unit.surface.slopes(q, z, f64::INFINITY);
                    let plane = unit.surface.plane(&reach, step.limit, energy, slope);
                    rows.extend(plane.map(|p| self.plane_row(unit, step, unit.outlet[t], p)));
                }
            }
            rows
        };
        std::thread::scope(|scope| {
            let units: Vec<_> = self
                .units
                .iter()
                .flatten()
                .map(|unit| scope.spawn(|| planes(unit)))
                .collect();
            for unit in units {
                rows.extend(unit.join().expect("power planes"));
            }
        });
        rows
    }

    /// `P ≤ α (x − outlet q) + a q + c · on`, with heads above the outlet.
    fn plane_row(&self, unit: &UnitRows, step: &UnitStep, outlet: f64, plane: Plane) -> Row {
        let s = unit.power_scale;
        let slope = plane.flow - plane.energy * outlet;
        Row {
            terms: vec![
                (step.power, 1.),
                (step.energy, -plane.energy * self.energy_scale / s),
                (step.flow, -slope * self.flow_scale / s),
                (step.on, -plane.on / s),
            ],
            upper: 0.,
        }
    }

    /// The plane through the concave envelope of power near the solution's
    /// own flow and head. Its slopes come from samples of the surface and
    /// may be inexact; its constant is a bound over the whole surface.
    fn violated_plane(
        &self,
        unit: &UnitRows,
        step: &UnitStep,
        outlet: f64,
        x: impl Fn(VarId) -> f64,
        tolerance: f64,
    ) -> Option<Row> {
        const FLOWS: usize = 40;
        const HEADS: usize = 12;
        let on = x(step.on);
        if on < PHYSICAL {
            return None;
        }
        let power = x(step.power) * unit.power_scale;
        let flow = x(step.flow) * self.flow_scale;
        let energy = x(step.energy) * self.energy_scale - outlet * flow;
        let reach = step.above(outlet);
        let (q_min, q_max) = (reach.flow.min, reach.flow.max);
        let q = (flow / on).clamp(q_min, q_max);
        let z = (energy / flow.max(LINEAR)).clamp(reach.head.min, reach.top(q).max(reach.head.min));
        if power <= on * unit.surface.power(q, z, step.limit) + tolerance {
            return None;
        }
        // For a fixed α, maximize over head and take the upper envelope in
        // discharge at `q`: the highest chord between points on either side.
        let sample = |i: usize| q_min + (q_max - q_min) * i as f64 / FLOWS as f64;
        let grid: Vec<Vec<(f64, f64)>> = (0..=FLOWS)
            .map(|i| {
                let q = sample(i);
                let top = reach.top(q).max(reach.head.min);
                (0..=HEADS)
                    .map(|k| {
                        let z = reach.head.min + (top - reach.head.min) * k as f64 / HEADS as f64;
                        (z, unit.surface.power(q, z, step.limit))
                    })
                    .collect()
            })
            .collect();
        let below = (((q - q_min) / (q_max - q_min).max(1e-12)) * FLOWS as f64) as usize;
        let below = below.min(FLOWS - 1);
        let mut best: Option<(f64, f64, f64)> = None;
        let candidates = (0..=6).map(|k| k * FLOWS / 6).chain([below]);
        for i in candidates {
            let (low, high) = (grid[i][0], grid[i][HEADS]);
            let rise = high.0 - low.0;
            if rise <= LINEAR || sample(i) <= 0. {
                continue;
            }
            let alpha = ((high.1 - low.1) / rise / sample(i)).max(0.);
            let top: Vec<f64> = grid
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    row.iter()
                        .map(|&(z, p)| p - alpha * sample(i) * z)
                        .fold(f64::NEG_INFINITY, f64::max)
                })
                .collect();
            let mut chord = (f64::NEG_INFINITY, 0.);
            for a in 0..=below {
                for b in below + 1..=FLOWS {
                    let slope = (top[b] - top[a]) / (sample(b) - sample(a));
                    let value = top[a] + slope * (q - sample(a));
                    if value > chord.0 {
                        chord = (value, slope);
                    }
                }
            }
            let value = alpha * energy + on * chord.0;
            if best.is_none_or(|(v, _, _)| value < v) {
                best = Some((value, alpha, chord.1));
            }
        }
        let (alpha, slope) = match best {
            Some((_, alpha, slope)) => (alpha, slope),
            None => unit.surface.slopes(q, z, step.limit),
        };
        let plane = unit.surface.plane(&reach, step.limit, alpha, slope)?;
        (power > plane.energy * energy + plane.flow * flow + plane.on * on + tolerance)
            .then(|| self.plane_row(unit, step, outlet, plane))
    }

    /// One plane for all units of a plant, which share the head `z`:
    ///
    /// ```text
    ///   Σ P ≤ α Σ x + Σ a_g q_g + Σ c_g on_g + c₀,   Σ_{g ∈ S} c_g + c₀ ≥ C(S)
    ///   C(S) = max over z of Σ_{g ∈ S} max over q of (P_g − α q z − a_g q)
    /// ```
    ///
    /// for every set `S` of running units. Running units also share the
    /// tunnel flow, so more units reach less head.
    fn violated_station_plane(
        &self,
        units: &[usize],
        t: usize,
        x: impl Fn(VarId) -> f64,
        tolerance: f64,
    ) -> Option<Row> {
        const BINS: usize = 48;
        let members: Vec<_> = units
            .iter()
            .filter_map(|&g| {
                let unit = self.units[g].as_ref()?;
                Some((unit, unit.steps[t].as_ref()?))
            })
            .collect();
        let n = members.len();
        if n < 2 {
            return None;
        }
        let outlet = members[0].0.outlet[t];
        let on: Vec<f64> = members.iter().map(|(_, s)| x(s.on)).collect();
        if on.iter().all(|&v| v < PHYSICAL) {
            return None;
        }
        let flow: Vec<f64> = members
            .iter()
            .map(|(_, s)| x(s.flow) * self.flow_scale)
            .collect();
        let total: f64 = flow.iter().sum();
        let energy = members
            .iter()
            .map(|(_, s)| x(s.energy) * self.energy_scale)
            .sum::<f64>()
            - outlet * total;
        let power: f64 = members
            .iter()
            .map(|(u, s)| x(s.power) * u.power_scale)
            .sum();
        let reach = members[0].1.above(outlet);
        let head = Bounds::new(reach.head.min, reach.top(0.).max(reach.head.min + 1e-6));
        let z = (energy / total.max(LINEAR)).clamp(head.min, head.max);
        // Slopes of the plant's output at the shared head.
        let (mut by_head, mut drawn, mut actual) = (0., 0., 0.);
        let mut by_flow = Vec::with_capacity(n);
        for ((unit, step), (&on, &flow)) in members.iter().zip(on.iter().zip(&flow)) {
            let limits = step.reach.flow;
            let load = if on > PHYSICAL {
                flow / on
            } else {
                limits.min + 0.8 * (limits.max - limits.min)
            };
            let margin = 1e-3 * (limits.max - limits.min);
            let q = load.clamp(limits.min + margin, limits.max - margin);
            let (alpha, slope) = unit.surface.slopes(q, z, step.limit);
            by_head += on * alpha * q;
            drawn += on * q;
            actual += on * unit.surface.power(q, z, step.limit);
            by_flow.push(slope + alpha * z);
        }
        if power <= actual + tolerance {
            return None;
        }
        let alpha = by_head / drawn.max(LINEAR);
        let slopes: Vec<f64> = by_flow.iter().map(|d| d - alpha * z).collect();
        let width = (head.max - head.min) / BINS as f64;
        let bin = |z: f64| (((z - head.min) / width).max(0.) as usize).min(BINS - 1);
        let mut cover = Vec::with_capacity((1 << n) - 1);
        for running in 1_usize..1 << n {
            let least: f64 = (0..n)
                .filter(|i| running >> i & 1 == 1)
                .map(|i| members[i].1.reach.flow.min)
                .sum();
            let mut sum = vec![0.; BINS];
            for i in (0..n).filter(|i| running >> i & 1 == 1) {
                let (unit, step) = members[i];
                let reach = Reach {
                    others: least - step.reach.flow.min,
                    ..step.above(outlet)
                };
                let mut most = [f64::NEG_INFINITY; BINS];
                unit.surface
                    .excess(&reach, step.limit, alpha, slopes[i], |z, value| {
                        for m in &mut most[bin(z.min)..=bin(z.max)] {
                            *m = m.max(value);
                        }
                    });
                for (s, m) in sum.iter_mut().zip(most) {
                    *s += m;
                }
            }
            let value = sum.into_iter().fold(f64::NEG_INFINITY, f64::max);
            // No shared head allows these units together: any value covers it.
            cover.push((running, value));
        }
        let (each, common) = covering_line(&on, &cover);
        let margin = LINEAR * power.abs().max(1.);
        let ceiling = alpha * energy
            + slopes.iter().zip(&flow).map(|(a, q)| a * q).sum::<f64>()
            + each.iter().zip(&on).map(|(c, z)| c * z).sum::<f64>()
            + common;
        if power <= ceiling + tolerance {
            return None;
        }
        let scale: f64 = members
            .iter()
            .map(|(u, _)| u.power_scale)
            .fold(1., f64::max);
        let mut terms = Vec::with_capacity(4 * n);
        for (i, (unit, step)) in members.iter().enumerate() {
            terms.extend([
                (step.power, unit.power_scale / scale),
                (step.energy, -alpha * self.energy_scale / scale),
                (
                    step.flow,
                    -(slopes[i] - alpha * outlet) * self.flow_scale / scale,
                ),
                (step.on, -each[i] / scale),
            ]);
        }
        Some(Row {
            terms,
            upper: (common + margin) / scale,
        })
    }

    fn loss_tangent(&self, step: &TunnelStep, q: f64) -> Row {
        // R|Q|³ ≥ 3 R q|q| Q − 2 R |q|³, with equality at Q = q. A gate
        // position not chosen carries no water, which scales the constant.
        let r = step.resistance / self.energy_scale;
        let constant = 2. * r * q.abs().powi(3);
        let mut terms = vec![
            (step.flow, 3. * r * q * q.abs() * self.flow_scale),
            (step.loss, -1.),
        ];
        let upper = match step.chosen {
            Some(w) => {
                terms.push((w, -constant));
                0.
            }
            None => constant,
        };
        Row { terms, upper }
    }
}

impl UnitStep {
    /// The reachable heads measured above the outlet.
    fn above(&self, outlet: f64) -> Reach {
        Reach {
            head: Bounds::new(self.reach.head.min - outlet, self.reach.head.max - outlet),
            ..self.reach
        }
    }
}

/// `min Σ c_g on_g + c₀` with `Σ_{g ∈ S} c_g + c₀ ≥ C(S)` for every listed
/// set and `c₀ ≥ 0`. A solution that misses a set by a rounding error is
/// raised by the largest miss, so the result always covers.
fn covering_line(on: &[f64], cover: &[(usize, f64)]) -> (Vec<f64>, f64) {
    let n = on.len();
    let cover: Vec<_> = cover.iter().filter(|(_, v)| v.is_finite()).collect();
    let size = cover.iter().map(|(_, v)| v.abs()).fold(1., f64::max);
    let mut columns = vec![Vec::new(); n + 1];
    for (row, (running, _)) in cover.iter().enumerate() {
        for (i, column) in columns.iter_mut().enumerate() {
            if i == n || running >> i & 1 == 1 {
                column.push((row, 1.));
            }
        }
    }
    let mut cost = on.to_vec();
    cost.push(1.);
    let limit = 4. * n as f64;
    let mut low = vec![-limit; n + 1];
    low[n] = 0.;
    let target: Vec<f64> = cover.iter().map(|(_, v)| v / size).collect();
    let mut line = PiqpSolver::new()
        .solve_qp(
            &CscMatrix::zeros(n + 1, n + 1),
            &cost,
            &CscMatrix::zeros(0, n + 1),
            &[],
            &CscMatrix::from_columns(target.len(), columns),
            &target,
            &vec![f64::INFINITY; target.len()],
            &low,
            &vec![limit; n + 1],
            Default::default(),
        )
        .ok()
        .map(|s| s.x)
        .filter(|x| x.iter().all(|v| v.is_finite()))
        .unwrap_or_else(|| vec![0.; n + 1]);
    for v in &mut line {
        *v *= size;
    }
    let mut common = line.pop().unwrap().max(0.);
    let miss = cover
        .iter()
        .map(|&&(running, value)| {
            let sum: f64 = (0..n)
                .filter(|i| running >> i & 1 == 1)
                .map(|i| line[i])
                .sum();
            value - sum - common
        })
        .fold(0., f64::max);
    common += miss;
    (line, common)
}
