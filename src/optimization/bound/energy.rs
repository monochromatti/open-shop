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
//! of the master violates the physical law (cuts.rs).

use super::{
    curves::upper_envelope,
    cuts::{EnergyRows, GRAVITY, Store, TunnelStep, UnitRows, UnitStep},
    gates::{Branch, Gates},
    hydraulics::Network,
    mouths::{Return, acting_head, friction_lines, weir_flow},
    relaxation::{storage_residual_bounds, tunnel_residual_bounds},
    surface::{PowerSurface, Reach},
};
use crate::numerics::accuracy::{EQUATION, LINEAR};
use crate::{
    Bounds, Error, PreparedProblem, StorageCurve, UnitMode,
    numerics::LinearForm,
    optimization::{master::Master, nlp::linear_expression},
};
use oximo::prelude::*;

/// A head above the datum: linear upper and lower estimates and its range.
#[derive(Clone, Copy)]
struct Head<'m> {
    above: Expr<'m>,
    below: Expr<'m>,
    range: Bounds,
}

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

/// Group nodes joined by ordinary tunnels. A free outfall or an exposed
/// mouth breaks the head relation, so such a tunnel joins nothing.
fn pressure_networks(problem: &PreparedProblem<'_>) -> Vec<usize> {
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

impl<'m> Network<'_, 'm> {
    /// Mean volume of reservoir `r` over step `t`, by the rule that also
    /// averages its level.
    pub(super) fn mean_volume(
        &self,
        problem: &PreparedProblem<'_>,
        r: usize,
        t: usize,
    ) -> Expr<'m> {
        let path = &problem.routing.storage_shape[r][t];
        let terms: Vec<_> = problem.routing.head_rules[r][t].terms(path).collect();
        self.path_mean(problem, r, t, &terms)
    }

    /// Mean volume over the parts of the volume path in `terms`, each with
    /// its end points and weight.
    fn path_mean(
        &self,
        problem: &PreparedProblem<'_>,
        r: usize,
        t: usize,
        terms: &[(usize, usize, f64)],
    ) -> Expr<'m> {
        let storage = problem.case().system.reservoirs[r].storage;
        let path = &problem.routing.storage_shape[r][t];
        let correction = |k: usize| linear_expression(&path[k].1, self.columns, self.zero);
        let whole: f64 = terms.iter().map(|&(_, _, weight)| weight).sum();
        terms
            .iter()
            .fold(self.zero + storage.min, |sum, &(left, right, weight)| {
                let f = (path[left].0 + path[right].0) / 2.;
                let straight = self.storage[r][t] * (1. - f) + self.storage[r][t + 1] * f;
                let curved = (correction(left) + correction(right)) / 2.;
                sum + (straight * (storage.max - storage.min) + curved) * (weight / whole)
            })
    }

    /// Add the rows of the module and return the laws to separate from.
    pub(super) fn conserve_energy(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        gates: &mut Gates<'m>,
        domains: &[Vec<Bounds>],
    ) -> Result<EnergyRows, Error> {
        let account = Account::new(self, problem, model, master, domains);
        let system = &problem.case().system;
        let topology = &problem.data.topology;
        let mesh = &problem.mesh;
        let (nr, nu, nt) = (system.reservoirs.len(), system.units.len(), mesh.dt.len());
        let ne = system.tunnels.len();
        let junctions = nr..nr + system.junctions.len();

        variable!(model, unit_energy[g in 0..nu, t in 0..nt]);
        variable!(model, outlet_energy[g in 0..nu, t in 0..nt] >= 0.);
        variable!(model, tunnel_energy[e in 0..ne, t in 0..nt]);
        variable!(model, tunnel_loss[e in 0..ne, t in 0..nt] >= 0.);
        let (stored, stores) = account.stored_energy()?;
        let mut units: Vec<_> = (0..nu).map(|g| account.power_law(g)).collect();
        let mut tunnels = Vec::new();
        for (t, &j) in mesh.interval.iter().enumerate() {
            let mut step = account.step(t, j)?;
            for (g, rows) in units.iter_mut().enumerate() {
                let (x, y) = (unit_energy[[g, t]], outlet_energy[[g, t]]);
                account.draw(&mut step, g, x.into(), y.into(), rows)?;
            }
            for e in 0..ne {
                let (x, loss) = (tunnel_energy[[e, t]], tunnel_loss[[e, t]]);
                let branches = &mut gates.branches[e][t];
                tunnels.extend(account.convey(&mut step, e, x.into(), loss.into(), branches)?);
            }
            for g in 0..nu {
                account.deliver(&mut step, g);
            }
            for &junction in &step.leaving[junctions.clone()] {
                constraint!(model, junction / account.s <= 0.);
            }
            for (r, stored) in stored.iter().enumerate() {
                let arriving = account.arriving_energy(r, t)?;
                let released = (stored[t] - stored[t + 1]) / (3600. * mesh.dt[t]);
                constraint!(
                    model,
                    step.leaving[r] / account.s <= released + arriving / account.s
                );
            }
        }
        let mut stations: Vec<Vec<usize>> = topology.plant_units.clone();
        for members in &mut stations {
            members.retain(|&g| units[g].is_some());
        }
        stations.retain(|members| (2..=6).contains(&members.len()));
        Ok(EnergyRows {
            units,
            stations,
            tunnels,
            stores,
            hours: mesh.dt.clone(),
            price: highest_price(problem),
            flow_scale: master.flow_scale,
            energy_scale: account.s,
        })
    }
}

/// The energy account of every pressure network. Energy columns are fluxes in
/// units of `s`.
struct Account<'a, 'm> {
    network: &'a Network<'a, 'm>,
    problem: &'a PreparedProblem<'a>,
    model: &'m Model,
    master: &'a Master<'m>,
    /// Reachable heads by hydraulic step and node.
    domains: &'a [Vec<Bounds>],
    /// Pressure network of each node.
    group: Vec<usize>,
    /// Datum of each node's network.
    datum: Vec<f64>,
    s: f64,
}

/// The account of one hydraulic step.
struct Step<'m> {
    t: usize,
    /// Operating interval.
    j: usize,
    /// Head of each node.
    head: Vec<Head<'m>>,
    /// Energy leaving each node less energy arriving through tunnels.
    leaving: Vec<Expr<'m>>,
}

impl<'a, 'm> Account<'a, 'm> {
    fn new(
        network: &'a Network<'a, 'm>,
        problem: &'a PreparedProblem<'a>,
        model: &'m Model,
        master: &'a Master<'m>,
        domains: &'a [Vec<Bounds>],
    ) -> Self {
        let system = &problem.case().system;
        let group = pressure_networks(problem);
        let nodes = group.len();
        let nr = system.reservoirs.len();
        let lowest = |n: usize| domains.iter().map(move |row| row[n].min);
        // The datum is the lowest head of a node with its own supply.
        let mut datum = vec![f64::INFINITY; nodes];
        for n in (0..nr).chain(nr + system.junctions.len()..nodes) {
            datum[group[n]] = lowest(n).fold(datum[group[n]], f64::min);
        }
        for (n, datum) in datum.iter_mut().enumerate() {
            if !datum.is_finite() {
                *datum = lowest(n).fold(0., f64::min);
            }
        }
        Self {
            network,
            problem,
            model,
            master,
            domains,
            datum: group.iter().map(|&k| datum[k]).collect(),
            group,
            s: master.flow_scale * network.head_unit,
        }
    }

    fn is_junction(&self, node: usize) -> bool {
        let system = &self.problem.case().system;
        let first = system.reservoirs.len();
        (first..first + system.junctions.len()).contains(&node)
    }

    fn step(&self, t: usize, j: usize) -> Result<Step<'m>, Error> {
        let nr = self.problem.case().system.reservoirs.len();
        let zero = self.network.zero;
        let head = |n: usize| {
            if n < nr {
                return self.lake_head(n, t, self.network.mean_volume(self.problem, n, t));
            }
            let (reach, datum) = (self.domains[t][n], self.datum[n]);
            let range = Bounds::new(reach.min - datum, reach.max - datum);
            Ok(Head {
                above: zero + range.max,
                below: zero + range.min,
                range,
            })
        };
        Ok(Step {
            t,
            j,
            head: (0..self.group.len()).map(head).collect::<Result<_, _>>()?,
            leaving: vec![zero; self.group.len()],
        })
    }

    /// The power law of a generating unit over all heads and discharges it
    /// can reach.
    fn power_law(&self, g: usize) -> Option<UnitRows> {
        let problem = self.problem;
        let unit = &problem.case().system.units[g];
        if unit.mode != UnitMode::Generate {
            return None;
        }
        let (a, b) = problem.data.topology.unit_nodes[g];
        let mut head = Bounds::new(f64::INFINITY, 0.);
        let mut flow = Bounds::new(f64::INFINITY, 0.);
        for (reach, &j) in self.domains.iter().zip(&problem.mesh.interval) {
            let n = problem.unit_head_from_nodes(g, j, reach[a], reach[b]);
            head = Bounds::new(head.min.min(n.min), head.max.max(n.max));
            let q = problem.unit_discharge_bounds(g, j);
            if q.min <= q.max && q.max > 0. {
                flow = Bounds::new(flow.min.min(q.min), flow.max.max(q.max));
            }
        }
        (flow.max > 0.).then(|| UnitRows {
            surface: PowerSurface::new(unit, flow, head),
            power_scale: unit.power.max.max(1.),
            outlet: Vec::with_capacity(problem.mesh.dt.len()),
            steps: Vec::with_capacity(problem.mesh.dt.len()),
        })
    }

    /// Energy drawn by unit `g`: `x` above its lowest outlet and `y` below.
    /// Without a power law, `x` is the whole flux at the source.
    fn draw(
        &self,
        step: &mut Step<'m>,
        g: usize,
        drawn: Expr<'m>,
        outlet: Expr<'m>,
        rows: &mut Option<UnitRows>,
    ) -> Result<(), Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let (t, j) = (step.t, step.j);
        let topology = &problem.data.topology;
        let (source, target) = topology.unit_nodes[g];
        let limits = &problem.data.operating.units[g][j];
        let flow = Bounds::new(0., limits.flow.max.max(0.));
        let q = self.network.flow[g][t];
        let (x, y) = (drawn * s, outlet * s);
        let from = step.head[source];
        let Some(rows) = rows else {
            model.fix(outlet, 0.)?;
            product_floor(model, x, q, flow, from, s);
            let top = flow.max * from.range.max.max(0.) / s;
            let low = (flow.max * from.range.min / s).min(0.);
            model.set_bounds(drawn, low, top)?;
            step.leaving[source] = step.leaving[source] + x;
            return Ok(());
        };
        // Heads are received above the outlet floor. The least tailrace loss
        // is part of the outlet head.
        let p = topology.unit_plants[g];
        let floor = problem.case().system.plants[p].outlet_head_floor;
        let lowest = self.domains[t][target]
            .min
            .max(floor.unwrap_or(f64::NEG_INFINITY));
        let rise = (self.domains[t][target].max - lowest).max(0.);
        let tail = topology.tailwater[p]
            .as_ref()
            .map_or(Bounds::new(0., 0.), |curve| {
                let units = &problem.data.operating.units;
                let most = |&g: &usize| units[g][j].flow.max;
                curve.range(0., topology.plant_units[p].iter().map(most).sum())
            });
        model.set_bounds(outlet, 0., flow.max * rise / s)?;
        if rise > 0. {
            let shift = self.datum[target] - lowest;
            constraint!(
                model,
                y / s >= (q * rise + (step.head[target].below + (shift - rise)) * flow.max) / s
            );
        }
        let low = from.range.min - rise;
        model.set_bounds(
            drawn,
            (flow.max * low / s).min(0.),
            (flow.max * from.range.max / s).max(0.),
        )?;
        constraint!(model, x / s <= q * (from.range.max / s));
        constraint!(model, x / s >= q * (low / s));
        if source < problem.case().system.reservoirs.len() {
            product_ceiling(model, x + y, q, flow, from, s);
            product_floor(model, x + y, q, flow, from, s);
        } else if let Some(r) = self.sole_supply(source)
            && step.head[r].range.min >= from.range.min
        {
            // Without other supplies no head exceeds the lake level.
            let low = from.range.min;
            constraint!(
                model,
                (x + y) / s <= (q * low + (step.head[r].above - low) * flow.max) / s
            );
        }
        step.leaving[source] = step.leaving[source] + x + y;

        let discharge = problem.unit_discharge_bounds(g, j);
        let runs = discharge.max > 0. && discharge.min <= discharge.max;
        rows.outlet.push(lowest + tail.min - self.datum[source]);
        rows.steps.push(runs.then(|| {
            let (resistance, root) = supply_resistance(problem, source, j);
            let highest = self.domains[t][root].max - self.datum[source];
            UnitStep {
                power: id(self.master.power[[g, t]].into()),
                flow: id(self.master.flow[[g, t]].into()),
                on: id(self.master.on[[g, j]].into()),
                energy: id(drawn),
                reach: Reach {
                    flow: discharge,
                    head: Bounds::new(low - (tail.max - tail.min), highest),
                    resistance,
                    others: 0.,
                },
                limit: limits.power.max,
            }
        }));
        Ok(())
    }

    /// Energy entering tunnel `e` at its source and lost to friction in it.
    /// Returns the friction law of each open gate position.
    fn convey(
        &self,
        step: &mut Step<'m>,
        e: usize,
        entering: Expr<'m>,
        lost: Expr<'m>,
        branches: &mut [Branch<'m>],
    ) -> Result<Vec<TunnelStep>, Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let (t, zero) = (step.t, self.network.zero);
        let topology = &problem.data.topology;
        let (a, b) = topology.tunnel_nodes[e];
        let (from, to) = (step.head[a], step.head[b]);
        let q = self.network.tunnel[e][t];
        let flow = self.master.tunnel_bounds(problem, e, t);
        let (x, loss) = (entering * s, lost * s);
        let most = flow.min.abs().max(flow.max.abs());
        let reach = |h: Bounds| most * h.min.abs().max(h.max.abs()) / s;
        let span = reach(from.range);
        model.set_bounds(entering, -span, span)?;
        product_floor(model, x, q, flow, from, s);
        if !joined(problem, e) {
            // The far end does not share the datum. Value its arrivals
            // separately, at that node's own head.
            model.fix(lost, 0.)?;
            step.leaving[a] = step.leaving[a] + x;
            if topology.tunnel_outfalls[e].is_none() {
                let span = reach(to.range);
                let arriving = column(model, Bounds::new(-span, span))?;
                product_ceiling(model, arriving * s, q, flow, to, s);
                step.leaving[b] = step.leaving[b] - arriving * s;
                let positions = &problem.data.operating.tunnels[e][step.j].positions;
                // A closed gate resists every flow.
                let any = positions
                    .iter()
                    .fold(Bounds::new(f64::INFINITY, 0.), |range, p| {
                        let (least, greatest) = if p.opening > 0. {
                            (p.resistance, p.resistance_max)
                        } else {
                            (f64::INFINITY, f64::INFINITY)
                        };
                        Bounds::new(range.min.min(least), range.max.max(greatest))
                    });
                self.limit_mouth_flow(step, e, q, any, zero + 1.);
                for branch in branches.iter() {
                    if let Some(chosen) = branch.chosen {
                        let resistance = Bounds::new(branch.resistance, branch.resistance_max);
                        let flow = branch.flow * branch.flow_scale;
                        let chosen = model.variable_handle(chosen).into();
                        self.limit_mouth_flow(step, e, flow, resistance, chosen);
                    }
                }
            }
            return Ok(Vec::new());
        }
        product_ceiling(model, x, q, flow, from, s);
        product_ceiling(model, x - loss, q, flow, to, s);
        product_floor(model, x - loss, q, flow, to, s);
        step.leaving[a] = step.leaving[a] + x;
        step.leaving[b] = step.leaving[b] - x + loss;

        // R|q|³ is convex: no loss exceeds its chord at the largest R.
        let positions = &problem.data.operating.tunnels[e][step.j].positions;
        let open = positions.iter().filter(|p| p.opening > 0.);
        let largest = open.map(|p| p.resistance_max).fold(0., f64::max);
        let cube = |q: f64| largest * q.abs().powi(3);
        model.set_bounds(lost, 0., cube(most) / s)?;
        if flow.max > flow.min {
            let slope = (cube(flow.max) - cube(flow.min)) / (flow.max - flow.min);
            let offset = cube(flow.min) - slope * flow.min;
            constraint!(model, loss / s <= (q * slope + offset) / s);
        }
        let several = branches.len() > 1;
        let mut sum = zero;
        let mut laws = Vec::new();
        for branch in branches {
            // At levels known from storage, discharge and level difference
            // determine each other at a given position.
            if branch.chosen.is_some() || !(self.is_junction(a) || self.is_junction(b)) {
                head_law(model, branch, from, to, zero, self.network.head_unit);
            }
            let share = if several {
                column(model, Bounds::new(0., cube(most) / s))?
            } else {
                lost
            };
            sum = sum + share;
            branch.loss = Some(id(share));
            if branch.resistance > 0. {
                laws.push(TunnelStep {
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
            constraint!(model, sum == lost);
        }
        Ok(laws)
    }

    /// The greatest flow `q` each way through a tunnel with mouths (mouths.rs)
    /// at gate positions with these resistances. `chosen` is one if the gate
    /// has such a position, and otherwise zero as is `q`.
    fn limit_mouth_flow(
        &self,
        step: &Step<'m>,
        e: usize,
        q: Expr<'m>,
        resistance: Bounds,
        chosen: Expr<'m>,
    ) {
        if !resistance.min.is_finite() {
            return;
        }
        let problem = self.problem;
        let tunnel = &problem.case().system.tunnels[e];
        let (a, b) = problem.data.topology.tunnel_nodes[e];
        let ends = [(a, tunnel.source_mouth), (b, tunnel.target_mouth)];
        let scale = tunnel.capacity.max(1.);
        for (sign, [(from, inlet), (to, outlet)]) in [(1., ends), (-1., [ends[1], ends[0]])] {
            let (source, target) = (step.head[from], step.head[to]);
            let depth = source.above - source.range.min;
            let absolute = |n: usize, range: Bounds| {
                Bounds::new(range.min + self.datum[n], range.max + self.datum[n])
            };
            let heads = absolute(from, source.range);
            let most = |limit: Expr<'m>| {
                constraint!(self.model, q * sign / scale <= limit / scale + EQUATION);
            };
            let acting = acting_head(heads, inlet);
            let highest = acting.value + acting.slope * (heads.max - heads.min);
            let back = outlet.map_or(Return::Free, |m| Return::Weir {
                depth: acting.value - m.elevation,
                coefficient: m.weir_coefficient,
            });
            let level = target.below + self.datum[to];
            let mut lower_ends = vec![(level, absolute(to, target.range), back)];
            if let Some(m) = outlet {
                let z = m.elevation;
                lower_ends.push((self.network.zero + z, Bounds::new(z, z), Return::Dry));
            }
            for (low, range, back) in lower_ends {
                let drop = Bounds::new(acting.value - range.max, highest - range.min);
                if drop.max <= 0. {
                    most(self.network.zero);
                } else if resistance.min > 0. {
                    let head = depth * acting.slope + acting.value - low;
                    for line in friction_lines(drop, resistance, back) {
                        // Without this position the line may not force a flow.
                        let least = (line.slope * (drop.min - line.root)).min(0.);
                        most((head - line.root) * line.slope - (-chosen + 1.) * least);
                    }
                }
            }
            if let Some(mouth) = inlet {
                let weir = weir_flow(heads, mouth);
                most(depth * weir.slope + weir.value);
            }
        }
    }

    /// Water that unit `g` delivers to a junction arrives with its head.
    fn deliver(&self, step: &mut Step<'m>, g: usize) {
        let topology = &self.problem.data.topology;
        let target = topology.unit_nodes[g].1;
        if self.is_junction(target) && topology.incidence[target].contains(&(g, 1.)) {
            let highest = step.head[target].range.max.max(0.);
            step.leaving[target] = step.leaving[target] - self.network.flow[g][step.t] * highest;
        }
    }

    /// Mean head of reservoir `r` over part of a step: the average of the
    /// level over a straight volume path lies below any line above a curve.
    fn lake_head(&self, r: usize, t: usize, mean_volume: Expr<'m>) -> Result<Head<'m>, Error> {
        let (network, datum) = (self.network, self.datum[r]);
        let lake = &self.problem.case().system.reservoirs[r];
        let range = network.storage_domain[r][t];
        let lines = level_lines(&lake.level, range);
        let expression = |&(v, h, slope): &(f64, f64, f64)| (mean_volume - v) * slope + (h - datum);
        let above = if let [line] = lines.as_slice() {
            expression(line)
        } else {
            let level = |v| (lake.level.trial_level(v) - datum) / network.head_unit;
            let ceiling = column(self.model, Bounds::new(level(range.min), level(range.max)))?;
            for line in &lines {
                constraint!(self.model, ceiling <= expression(line) / network.head_unit);
            }
            ceiling * network.head_unit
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

    /// `Ψ(V[t]) / s` for each reservoir and hydraulic vertex, enclosed by its
    /// chord and tangents over the reachable volumes.
    fn stored_energy(&self) -> Result<(Vec<Vec<Expr<'m>>>, Vec<Store>), Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let system = &problem.case().system;
        let nt = problem.mesh.dt.len();
        let price = highest_price(problem);
        let mut stores = Vec::new();
        variable!(model, energy_content[r in 0..system.reservoirs.len(), t in 0..=nt]);
        for (r, lake) in system.reservoirs.iter().enumerate() {
            let volume = lake.storage;
            let start = lake.initial_storage;
            let content =
                |v: f64| (v - start) * (lake.level.trial_mean_level(start, v) - self.datum[r]);
            // One unit of the scaled row is one scaled energy flux for an hour.
            let unit = 3600. * s;
            for t in 0..=nt {
                let range = self.network.vertex_domain[r][t];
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
                    volume: id(self.master.storage[[r, t]].into()),
                    energy: id(e.into()),
                    curve: lake.level.clone(),
                    storage: volume,
                    start,
                    datum: self.datum[r],
                    unit,
                    // One m³ falling one metre yields 0.00981 / 3600 MWh.
                    price: price * GRAVITY * s,
                });
                let v = self.network.storage[r][t] * (volume.max - volume.min) + volume.min;
                let chord = (content(range.max) - content(range.min)) / (range.max - range.min);
                constraint!(
                    model,
                    e <= ((v - range.min) * chord + (content(range.min) + pad)) / unit
                );
                for k in 0..=6 {
                    let at = range.min + (range.max - range.min) * f64::from(k) / 6.;
                    let slope = lake.level.trial_level(at) - self.datum[r];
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
    fn arriving_energy(&self, r: usize, t: usize) -> Result<Expr<'m>, Error> {
        let (network, problem, s) = (self.network, self.problem, self.s);
        let ranges = &self.master.column_bounds;
        let routing = &problem.routing;
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        let topology = &problem.data.topology;
        let lake = &problem.case().system.reservoirs[r];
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
        let terms: Vec<_> = rule.terms(path).collect();
        // Rate, its range at every instant, mean head and share of the step.
        let mut pieces: Vec<(LinearForm, Bounds, Head<'m>, f64)> = Vec::new();
        let mut total = network.zero;
        if matches!(rule, crate::river::HeadRule::Chords) {
            for term in &terms {
                let &(left, right, weight) = term;
                let head = self.lake_head(r, t, network.path_mean(problem, r, t, &[*term]))?;
                let mut rate = arrivals.clone();
                let width = path[right].0 - path[left].0;
                rate.add_scaled(&path[right].1, 1. / (seconds * width));
                rate.add_scaled(&path[left].1, -1. / (seconds * width));
                let bounds = rate.bounds(ranges);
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
                let b = self.master.tunnel_bounds(problem, e, t);
                pressurized += b.min.abs().max(b.max.abs());
            }
            let released = withdrawals.bounds(ranges);
            let domain = network.storage_domain[r][t];
            let swing = (pressurized
                + rate.min.abs().max(rate.max.abs())
                + released.min.abs().max(released.max.abs()))
                * seconds;
            let error = steepest(&lake.level, domain) * swing.min(domain.max - domain.min);
            let mut head = self.lake_head(r, t, network.path_mean(problem, r, t, &terms))?;
            head.above = head.above + error;
            head.below = head.below - error;
            total = total + pressurized * error;
            pieces.push((arrivals, rate, head, 1.));
        }
        let released = withdrawals.bounds(ranges);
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
            let q = linear_expression(&form, network.columns, network.zero);
            let high = head.range.min.abs().max(head.range.max.abs());
            let span = (most + pad) * high / s;
            let arriving = column(self.model, Bounds::new(-span, span))?;
            product_ceiling(self.model, arriving * s, q, bounds, head, s);
            total = total + arriving * (s * weight);
        }
        Ok(total)
    }

    /// The only reservoir or boundary of a junction's network, when no unit
    /// or separated tunnel delivers into the network's junctions.
    fn sole_supply(&self, node: usize) -> Option<usize> {
        let (problem, group) = (self.problem, &self.group);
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
