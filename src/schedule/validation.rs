//! Independent check of a reconstructed schedule against the physical laws and
//! operating limits. The caller adds the errors of reserves and of the limits
//! on means over windows (`LimitEquations::assess`).
//!
//! ```text
//! Water balance (m³/s)
//!   river        ΔS / (3600 Δt) = release − arrival
//!   withdrawal   nonnegative and constant over each operating interval
//!   reservoir    ΔV / (3600 Δt) = inflow + river net + Σ q + Σ Q
//!   junction     Σ q + Σ Q = 0
//!   free fall    Q = D(h, b)
//! Pressure (m)
//!   tunnel       Δh = r Q |Q|, or the law of its passage
//! Operating limits (excess divided by the scale of the quantity)
//!   initial storage, storage, junction heads, river and tunnel flows
//!   gate positions, machines, unit and plant output, head differences
//!   states, exclusions, interlocks, level windows and moment limits
//! ```
//!
//! Each law is one method, which records its largest error in [`Validation`].

use super::trajectory::{OperatingValues, any_running};
use crate::{
    Bounds, PreparedProblem, Schedule, ScheduleCase, Validation,
    hydraulics::{machine::machine_excess, passage::TunnelLaw},
    model::Topology,
    numerics::accuracy::HEAD,
    operation::{
        data::{OperatingData, Output},
        limits::{Part, State},
    },
};

struct Checks<'a> {
    problem: &'a PreparedProblem<'a>,
    case: &'a ScheduleCase,
    topology: &'a Topology,
    operating: &'a OperatingData,
    schedule: &'a Schedule,
    /// Means over the operating intervals, and values at their ends.
    values: &'a OperatingValues,
    /// Unit, tunnel and river flows in the order of the routing equations, m³/s.
    columns: Vec<f64>,
    errors: Validation,
}

pub(super) fn validate(
    problem: &PreparedProblem<'_>,
    schedule: &Schedule,
    values: &OperatingValues,
    tolerance: f64,
) -> Validation {
    let mut checks = Checks {
        problem,
        case: problem.case(),
        topology: &problem.data.topology,
        operating: &problem.data.operating,
        schedule,
        values,
        columns: problem.routing.physical_columns(schedule),
        errors: Validation::default(),
    };
    checks.rivers();
    checks.withdrawals();
    checks.reservoirs();
    checks.junctions();
    checks.tunnels();
    checks.outputs();
    checks.machines();
    checks.head_differences();
    checks.river_states();
    checks.exclusions();
    checks.operating_rules();
    let mut result = checks.errors;
    result.feasible = is_finite(schedule)
        && result.water_balance <= tolerance
        && result.pressure_balance <= HEAD * tolerance
        && result.operating_limits <= tolerance;
    result
}

fn is_finite(schedule: &Schedule) -> bool {
    schedule.objective.is_finite()
        && schedule
            .storage
            .iter()
            .chain(&schedule.unit_flow)
            .chain(&schedule.unit_power)
            .chain(&schedule.unit_head)
            .chain(&schedule.head)
            .chain(&schedule.tunnel_flow)
            .chain(&schedule.tunnel_opening)
            .chain(&schedule.river_storage)
            .chain(&schedule.river_withdrawal)
            .chain(&schedule.river_arrival_volume)
            .chain(&schedule.river_release)
            .all(|row| row.iter().all(|v| v.is_finite()))
}

impl Checks<'_> {
    /// River capacity at every knot of the release, and
    /// `ΔS / (3600 Δt) = release − arrival`.
    fn rivers(&mut self) {
        let (case, schedule) = (self.case, self.schedule);
        for (r, series) in self.problem.routing.releases.iter().enumerate() {
            for (rate, time) in series.rates.iter().zip(&series.grid) {
                let period = case
                    .grid
                    .partition_point(|t| t <= time)
                    .saturating_sub(1)
                    .min(case.intervals() - 1);
                self.errors.limit(
                    Bounds::new(0., self.operating.river_capacity[r][period]).excess(
                        rate.value(&self.columns),
                        case.system.rivers[r].capacity.max(1.),
                    ),
                );
            }
            let storage = &schedule.river_storage[r];
            for (t, dt) in self.problem.layout.river_arrival(r).dt.iter().enumerate() {
                let seconds = 3600. * dt;
                self.errors.balance(
                    (storage[t + 1] - storage[t]) / seconds - schedule.river_release[r][t]
                        + schedule.river_arrival_volume[r][t] / seconds,
                );
            }
        }
    }

    /// A commanded withdrawal is nonnegative and held over its operating interval.
    fn withdrawals(&mut self) {
        for &e in &self.problem.routing.outlets {
            let mesh = self.problem.layout.outlet(e).unwrap();
            let withdrawal = &self.schedule.river_withdrawal[e];
            for (t, &interval) in mesh.interval.iter().enumerate() {
                let command = withdrawal[mesh.cells[interval].start].max(0.);
                self.errors.balance(withdrawal[t] - command);
            }
        }
    }

    /// Flows into a node from its units and from its tunnels during step `t` of
    /// its mesh, m³/s.
    fn incident_flows(&self, node: usize, t: usize) -> [f64; 2] {
        let layout = &self.problem.layout;
        let time = layout.node(node).grid[t];
        let units = self.topology.incidence[node]
            .iter()
            .map(|&(u, sign)| sign * self.schedule.unit_flow[u][layout.unit_flow(u).cell_at(time)]);
        let tunnels = self.topology.tunnel_incidence[node].iter();
        let tunnels = tunnels.map(|&(e, sign)| sign * self.schedule.tunnel_flow[e][t]);
        [units.sum(), tunnels.sum()]
    }

    /// The initial storage, its limits at every knot of the storage path, and
    /// `ΔV / (3600 Δt) = inflow + river net + Σ q + Σ Q`.
    fn reservoirs(&mut self) {
        let routing = &self.problem.routing;
        for (r, reservoir) in self.case.system.reservoirs.iter().enumerate() {
            let mesh = self.problem.layout.node(r);
            let data = &self.operating.reservoirs[r];
            let storage = &self.schedule.storage[r];
            let scale = (reservoir.storage.max - reservoir.storage.min).max(1.);
            self.errors
                .limit((storage[0] - reservoir.initial_storage).abs() / scale);
            for (t, &volume) in storage.iter().enumerate() {
                let bounds = match mesh.vertices.binary_search(&t) {
                    Ok(j) => data.storage[j],
                    Err(_) => data.interval_storage[mesh.interval[t]],
                };
                self.errors.limit(bounds.excess(volume, scale));
            }
            for (t, &j) in mesh.interval.iter().enumerate() {
                for (f, correction) in &routing.storage_shape[r][t] {
                    let volume = (1. - f) * storage[t]
                        + f * storage[t + 1]
                        + correction.value(&self.columns);
                    self.errors
                        .limit(data.interval_storage[j].excess(volume, scale));
                }
                let [units, tunnels] = self.incident_flows(r, t);
                let river = routing.reservoir_net[r][t].value(&self.columns);
                let net = data.inflow[j] + river + units + tunnels;
                let rate = (storage[t + 1] - storage[t]) / (3600. * mesh.dt[t]);
                self.errors.balance(rate - net);
            }
        }
    }

    /// `Σ q + Σ Q = 0` and the limits on the head.
    fn junctions(&mut self) {
        let nr = self.case.system.reservoirs.len();
        for (i, ranges) in self.operating.junctions.iter().enumerate() {
            let node = nr + i;
            for (t, &j) in self.problem.layout.node(node).interval.iter().enumerate() {
                let [units, tunnels] = self.incident_flows(node, t);
                self.errors.balance(units + tunnels);
                let head = self.schedule.head[node][t];
                self.errors
                    .limit(ranges[j].excess(head, ranges[j].max.abs().max(1.)));
            }
        }
    }

    /// The law of each tunnel at its gate opening, and the limits on its flow.
    fn tunnels(&mut self) {
        let layout = &self.problem.layout;
        for (e, tunnel) in self.case.system.tunnels.iter().enumerate() {
            let mesh = layout.tunnel(e);
            let nodes = self.topology.tunnel_nodes[e];
            for (t, &j) in mesh.interval.iter().enumerate() {
                let interval = &self.operating.tunnels[e][j];
                let opening = self.schedule.tunnel_opening[e][t];
                let Some(position) = interval.position_of(opening) else {
                    self.errors.limit(f64::INFINITY);
                    continue;
                };
                let q = self.schedule.tunnel_flow[e][t];
                let head = |n: usize| self.schedule.head[n][layout.node(n).cell_at(mesh.grid[t])];
                let law = TunnelLaw::new(self.problem, e, opening);
                let error = law
                    .as_ref()
                    .map_or(0., |law| law.residual(head(nodes.0), head(nodes.1), q));
                if let Some(TunnelLaw::Fall(..)) = law {
                    self.errors.balance(error);
                } else {
                    self.errors.pressure(error);
                }
                // No water passes a closed gate.
                let range = match law {
                    Some(_) => interval.flow(&interval.positions[position]),
                    None => Bounds::new(0., 0.),
                };
                self.errors.limit(range.excess(q, tunnel.capacity.max(1.)));
            }
        }
    }

    /// Mean flow and power of units and plants: their states, ranges, fixed
    /// values and changes between operating intervals.
    fn outputs(&mut self) {
        let on = &self.values.controls.commitment;
        for output in self.operating.outputs(self.topology) {
            let running = any_running(on, &output.members);
            let [flow_scale, power_scale] = output.scales(&self.case.system.units);
            self.errors.limit(output.states.residual(&running));
            for (t, limits) in output.intervals.iter().enumerate() {
                if limits.forced.is_some_and(|state| state != running[t]) {
                    self.errors.limit(f64::INFINITY);
                }
                let ranges = [
                    (
                        &self.values.unit_flow,
                        limits.flow,
                        limits.fixed_flow,
                        limits.flow_change,
                        output.previous.flow,
                        [0.; 2],
                        flow_scale,
                    ),
                    (
                        &self.values.unit_power,
                        limits.power,
                        limits.fixed_power,
                        limits.power_change,
                        output.previous.power,
                        self.power_jumps(&output, t),
                        power_scale,
                    ),
                ];
                for (rows, range, fixed, change, previous, [rise, fall], scale) in ranges {
                    let total =
                        |t: usize| -> f64 { output.members.iter().map(|&g| rows[g][t]).sum() };
                    let value = total(t);
                    let least = if running[t] { range.min } else { 0. };
                    self.errors
                        .limit(Bounds::new(least, range.max).excess(value, scale));
                    if let Some(fixed) = fixed {
                        self.errors.limit((value - fixed).abs() / scale);
                    }
                    let prior = match t {
                        0 => previous.map(|p| p.mean),
                        _ => Some(total(t - 1)),
                    };
                    if let Some(prior) = prior {
                        let change = Bounds::new(
                            change.down.map_or(f64::NEG_INFINITY, |x| -x - fall),
                            change.up.map_or(f64::INFINITY, |x| x + rise),
                        );
                        self.errors.limit(change.excess(value - prior, scale));
                    }
                }
            }
        }
    }

    /// Power may also rise by the least power of the units that start, and fall
    /// by that of the units that stop, MW.
    fn power_jumps(&self, output: &Output<'_>, t: usize) -> [f64; 2] {
        let mut jumps = [0.; 2];
        for &g in output.members.iter() {
            let on = &self.values.controls.commitment[g];
            let (start, stop) = self.operating.unit_states[g].transitions(on, t);
            let unit = &self.operating.units[g][t];
            jumps[0] += if start { unit.power.min } else { 0. };
            jumps[1] += if stop { unit.stopping_power_min } else { 0. };
        }
        jumps
    }

    /// Flow, power, efficiency and net head of each unit at every step.
    fn machines(&mut self) {
        let layout = &self.problem.layout;
        for (g, u) in self.case.system.units.iter().enumerate() {
            let mesh = layout.plant(self.topology.unit_plants[g]);
            for (t, &j) in mesh.interval.iter().enumerate() {
                let on = self.values.controls.commitment[g][j];
                let q = self.schedule.unit_flow[g][layout.unit_flow(g).cell_at(mesh.grid[t])];
                let p = self.schedule.unit_power[g][t];
                let h = self.schedule.unit_head[g][t];
                let limits = &self.operating.units[g][j];
                self.errors.limit(machine_excess(u, limits, on, q, p, h));
                if on {
                    self.errors.limit(u.head.excess(h, u.head.max.max(1.)));
                }
            }
        }
    }

    /// Differences between two water levels: of interval means, always or while
    /// units run, or of the levels at the start of the interval in which a unit
    /// starts.
    fn head_differences(&mut self) {
        let on = &self.values.controls.commitment;
        let starting_level = |node: usize, j: usize| match self.case.system.reservoirs.get(node) {
            Some(r) => r.level.trial_level(self.values.storage[node][j]),
            None => self.values.head[node][j],
        };
        for limit in &self.operating.heads {
            for (j, bounds) in limit.bounds.iter().enumerate() {
                let applies = match limit.when {
                    Some(State::Starting(g)) => {
                        self.operating.unit_states[g].transitions(&on[g], j).0
                    }
                    Some(State::Running(Part::Unit(g))) => on[g][j],
                    Some(State::Running(Part::Plant(p))) => {
                        self.topology.plant_units[p].iter().any(|&g| on[g][j])
                    }
                    _ => true,
                };
                if !applies {
                    continue;
                }
                let level = |node: usize| match limit.when {
                    Some(State::Starting(_)) => starting_level(node, j),
                    _ => self.values.head[node][j],
                };
                self.errors
                    .limit(bounds.excess(level(limit.from) - level(limit.to), HEAD));
            }
        }
    }

    /// Forced states of rivers that run or stand still, and their durations.
    fn river_states(&mut self) {
        let rivers = self.operating.river_states.iter();
        for (river, release) in rivers.zip(&self.values.river_release) {
            let Some(river) = river else { continue };
            let on = river.on(release);
            let mut forced = river.forced.iter().zip(&on);
            if forced.any(|(forced, on)| forced.is_some_and(|f| f != *on)) {
                self.errors.limit(f64::INFINITY);
            }
            self.errors.limit(river.states.residual(&on));
        }
    }

    /// At most one group of units of each exclusion runs at a time.
    fn exclusions(&mut self) {
        let on = &self.values.controls.commitment;
        for groups in &self.topology.exclusions {
            let running = |t: usize| {
                let groups = groups.iter();
                groups
                    .filter(|group| group.iter().any(|&g| on[g][t]))
                    .count()
            };
            if (0..self.case.intervals()).any(|t| running(t) > 1) {
                self.errors.limit(f64::INFINITY);
            }
        }
    }

    /// Rules that evaluate their own residuals.
    fn operating_rules(&mut self) {
        let (problem, case, columns) = (self.problem, self.case, &self.columns);
        let controls = &self.values.controls;
        let routing = &problem.routing;
        let paths = &routing.paths;
        for residual in [
            problem.limits.residual_between(case, routing, columns),
            (problem.data.interlocks).residual(&controls.commitment, &controls.tunnel_opening),
            (problem.level_windows).residual(case, &self.schedule.storage, columns),
            paths.operating_residual(case, self.operating, columns),
        ] {
            self.errors.limit(residual);
        }
    }
}
