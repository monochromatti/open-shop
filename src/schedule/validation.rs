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
//! Each law is one method, which records its largest error in [`Validation`] and
//! what lies outside in [`Breaches`].

use super::{
    solution::magnitude,
    trajectory::{OperatingValues, any_running},
};
use crate::model::PreparedTunnel;
use crate::{
    Bounds, Measure, PreparedProblem, Schedule, ScheduleCase, Validation,
    hydraulics::machine::machine_excess,
    model::Topology,
    numerics::accuracy::HEAD,
    operation::{
        States,
        breaches::{Breaches, Subject},
        data::{OperatingData, Output, output_range},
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
    seen: &'a mut Breaches,
}

pub(super) fn validate(
    problem: &PreparedProblem<'_>,
    schedule: &Schedule,
    values: &OperatingValues,
    tolerance: f64,
    seen: &mut Breaches,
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
        seen,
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

fn is_finite(s: &Schedule) -> bool {
    let nodes = [&s.storage, &s.head];
    let units = [&s.unit_flow, &s.unit_power, &s.unit_head];
    let tunnels = [&s.tunnel_flow, &s.tunnel_opening];
    let rivers = [
        &s.river_storage,
        &s.river_withdrawal,
        &s.river_arrival_volume,
        &s.river_release,
    ];
    let mut values = (nodes.iter().chain(&units).chain(&tunnels).chain(&rivers))
        .flat_map(|rows| rows.iter().flatten());
    s.objective.is_finite() && values.all(|v| v.is_finite())
}

impl Checks<'_> {
    /// Record how far `value` lies outside `range`, relative to `scale`.
    fn limit(&mut self, subject: Subject, time: f64, value: f64, range: Bounds, scale: f64) {
        let excess = self.seen.outside(subject, time, value, range, scale);
        self.errors.limit(excess);
    }
    /// Record whether a schedule keeps a rule, which wants `wanted`.
    fn require(&mut self, subject: Subject, time: f64, value: f64, wanted: f64) {
        self.errors.require(value == wanted);
        if value != wanted {
            self.seen.broken(subject, time, value, wanted);
        }
    }
    /// Record whether a machine or river is in its prescribed state.
    fn require_state(&mut self, subject: Subject, time: f64, on: bool, forced: Option<bool>) {
        let wanted = f64::from(forced.unwrap_or(on));
        self.require(subject, time, f64::from(on), wanted);
    }
    /// Record whether states are kept for their least times.
    fn least_times(&mut self, subject: Subject, states: &States, on: &[bool]) {
        let late = states.residual(on);
        self.errors.limit(late);
        if late > 0. {
            let first = self.time(states.first_broken(on));
            self.seen.broken(subject, first, late, 0.);
        }
    }
    /// Record an error of a water balance, m³/s.
    fn balance(&mut self, subject: Subject, time: f64, error: f64) {
        self.errors.balance(error);
        self.seen.note(subject, time, error, magnitude(error));
    }

    /// Beginning of an operating interval, hours.
    fn time(&self, interval: usize) -> f64 {
        self.case.grid[interval]
    }

    /// River capacity at every knot of the release, and
    /// `ΔS / (3600 Δt) = release − arrival`.
    fn rivers(&mut self) {
        let (case, schedule) = (self.case, self.schedule);
        for (r, series) in self.problem.routing.releases.iter().enumerate() {
            for (rate, time) in series.rates.iter().zip(&series.grid) {
                let j = self.problem.layout.operating.cell_at(*time);
                let capacity = Bounds::new(0., self.operating.river_capacity[r][j]);
                let scale = case.system.rivers[r].capacity.max(1.);
                let flow = rate.value(&self.columns);
                self.limit(Subject::Flow(Part::River(r)), *time, flow, capacity, scale);
            }
            let storage = &schedule.river_storage[r];
            let mesh = self.problem.layout.river_arrival(r);
            for (t, dt) in mesh.dt.iter().enumerate() {
                let seconds = 3600. * dt;
                self.balance(
                    Subject::RiverBalance(r),
                    mesh.grid[t],
                    (storage[t + 1] - storage[t]) / seconds - schedule.river_release[r][t]
                        + schedule.river_arrival_volume[r][t] / seconds,
                );
            }
        }
    }

    /// A commanded withdrawal is nonnegative and held over its operating interval.
    fn withdrawals(&mut self) {
        for (r, withdrawal) in self.schedule.river_withdrawal.iter().enumerate() {
            let Some(mesh) = self.problem.layout.withdrawal(r) else {
                continue;
            };
            for (t, &interval) in mesh.interval.iter().enumerate() {
                let command = withdrawal[mesh.cells[interval].start].max(0.);
                let subject = Subject::Withdrawal(r);
                self.balance(subject, mesh.grid[t], withdrawal[t] - command);
            }
        }
    }

    /// Flows into a node from its units and from its tunnels during step `t` of
    /// its mesh, m³/s.
    fn incident_flows(&self, node: usize, t: usize) -> [f64; 2] {
        let layout = &self.problem.layout;
        let time = layout.node(node).grid[t];
        let units = self.topology.unit_incidence[node]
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
            let subject = Subject::Volume(r);
            let initial = Bounds::new(reservoir.initial_storage, reservoir.initial_storage);
            self.limit(subject, mesh.grid[0], storage[0], initial, scale);
            for (t, &volume) in storage.iter().enumerate() {
                let bounds = data.storage_at(mesh, t);
                self.limit(subject, mesh.grid[t], volume, bounds, scale);
            }
            for (t, &j) in mesh.interval.iter().enumerate() {
                for (f, correction) in &routing.storage_shape[r][t] {
                    let volume = (1. - f) * storage[t]
                        + f * storage[t + 1]
                        + correction.value(&self.columns);
                    let time = mesh.grid[t] + f * mesh.dt[t];
                    self.limit(subject, time, volume, data.interval_storage[j], scale);
                }
                let [units, tunnels] = self.incident_flows(r, t);
                let river = routing.reservoir_net[r][t].value(&self.columns);
                let net = data.inflow[j] + river + units + tunnels;
                let rate = (storage[t + 1] - storage[t]) / (3600. * mesh.dt[t]);
                self.balance(Subject::NodeBalance(r), mesh.grid[t], rate - net);
            }
        }
    }

    /// `Σ q + Σ Q = 0` and the limits on the head.
    fn junctions(&mut self) {
        let nodes = self.topology.nodes.junctions();
        for (node, ranges) in nodes.zip(&self.operating.junctions) {
            let mesh = self.problem.layout.node(node);
            for (t, &j) in mesh.interval.iter().enumerate() {
                let time = mesh.grid[t];
                let [units, tunnels] = self.incident_flows(node, t);
                self.balance(Subject::NodeBalance(node), time, units + tunnels);
                let head = self.schedule.head[node][t];
                let scale = ranges[j].max.abs().max(1.);
                self.limit(Subject::Level(node), time, head, ranges[j], scale);
            }
        }
    }

    /// The law of each tunnel at its gate opening, and the limits on its flow.
    fn tunnels(&mut self) {
        let layout = &self.problem.layout;
        for (e, tunnel) in self.case.system.tunnels.iter().enumerate() {
            let mesh = layout.tunnel(e);
            let prepared = &self.topology.tunnels[e];
            for (t, &j) in mesh.interval.iter().enumerate() {
                let interval = &self.operating.tunnels[e][j];
                let opening = self.schedule.tunnel_opening[e][t];
                let position = interval.position_of(opening);
                let time = mesh.grid[t];
                let nearest = interval.nearest_opening(opening).unwrap_or(f64::NAN);
                self.require(Subject::Opening(e), time, opening, nearest);
                let Some(position) = position else { continue };
                let q = self.schedule.tunnel_flow[e][t];
                let head = |n: usize| self.schedule.head[n][layout.node(n).cell_at(mesh.grid[t])];
                let law = prepared.law(opening);
                let error = law.as_ref().map_or(0., |law| law.residual(head, q));
                match prepared {
                    PreparedTunnel::Fall(_) => self.balance(Subject::TunnelFall(e), time, error),
                    PreparedTunnel::Link(_) => {
                        self.errors.pressure(error);
                        let relative = magnitude(error) / HEAD;
                        self.seen
                            .note(Subject::TunnelLoss(e), time, error, relative);
                    }
                }
                // No water passes a closed gate.
                let range = match law {
                    Some(_) => interval.flow(&interval.positions[position]),
                    None => Bounds::new(0., 0.),
                };
                let scale = tunnel.capacity.max(1.);
                self.limit(Subject::Flow(Part::Tunnel(e)), time, q, range, scale);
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
            let machine = output.machine;
            self.least_times(Subject::Switching(machine), output.states, &running);
            for (t, limits) in output.intervals.iter().enumerate() {
                let time = self.time(t);
                self.require_state(Subject::Running(machine), time, running[t], limits.forced);
                let ranges = [
                    (
                        Subject::Flow(Part::Machine(machine)),
                        &self.values.unit_flow,
                        limits.flow,
                        limits.fixed_flow,
                        limits.flow_change,
                        output.previous.flow,
                        [0.; 2],
                        flow_scale,
                    ),
                    (
                        Subject::Power(machine),
                        &self.values.unit_power,
                        limits.power,
                        limits.fixed_power,
                        limits.power_change,
                        output.previous.power,
                        self.power_jumps(&output, t),
                        power_scale,
                    ),
                ];
                for (subject, rows, range, fixed, change, previous, [rise, fall], scale) in ranges {
                    let total =
                        |t: usize| -> f64 { output.members.iter().map(|&g| rows[g][t]).sum() };
                    let value = total(t);
                    let range = output_range(range, running[t]);
                    self.limit(subject, time, value, range, scale);
                    if let Some(fixed) = fixed {
                        self.errors
                            .limit(Bounds::new(fixed, fixed).excess(value, scale));
                    }
                    // The change from the middle of the previous interval.
                    let prior = match t {
                        0 => previous.map(|p| (p.mean, time - p.hours / 2.)),
                        _ => Some((total(t - 1), (self.time(t - 1) + time) / 2.)),
                    };
                    let jumps = Bounds::new(-fall, rise);
                    if let Some((prior, _)) = prior {
                        let change = Bounds::new(
                            change.down.map_or(f64::NEG_INFINITY, |x| -x - fall),
                            change.up.map_or(f64::INFINITY, |x| x + rise),
                        );
                        self.errors.limit(change.excess(value - prior, scale));
                    }
                    if !self.seen.wanted() {
                        continue;
                    }
                    // The limits that these ranges, states and changes combine.
                    for (i, limit) in self.operating.limits.iter().enumerate() {
                        if limit.narrows() != Some(subject) {
                            continue;
                        }
                        let named = Subject::Limit(i);
                        match (limit.input.measure, prior) {
                            (Measure::Rate, Some((prior, from))) => {
                                let to = (time + self.time(t + 1)) / 2.;
                                let allowed = limit.change(from, to);
                                let allowed =
                                    Bounds::new(allowed.min + jumps.min, allowed.max + jumps.max);
                                let change = value - prior;
                                let amount = allowed.distance(change) / (to - from);
                                let excess = allowed.excess(change, scale);
                                self.seen.note(named, time, amount, excess);
                            }
                            (Measure::Value, _) if limit.when.is_none() || running[t] => {
                                self.seen
                                    .outside(named, time, value, limit.bounds(time), scale);
                            }
                            _ => {}
                        }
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
                let time = mesh.grid[t];
                let point = [q, p, h];
                let excess = machine_excess(u, limits, on, point, (g, time), self.seen);
                self.errors.limit(excess);
                if on {
                    let scale = u.head.max.max(1.);
                    self.limit(Subject::NetHead(g), time, h, u.head, scale);
                }
            }
        }
    }

    /// Differences between two water levels: of interval means, always or while
    /// units run, or of the levels at the start of the interval in which a unit
    /// starts.
    fn head_differences(&mut self) {
        let on = &self.values.controls.commitment;
        for limit in &self.operating.head_differences {
            for (j, bounds) in limit.bounds.iter().enumerate() {
                let mean = |node: usize| self.values.head[node][j];
                let initial = |node: usize| match self.case.system.reservoirs.get(node) {
                    Some(r) => r.level.trial_level(self.values.storage[node][j]),
                    None => mean(node),
                };
                let (applies, level): (bool, &dyn Fn(usize) -> f64) = match limit.when {
                    Some(State::Starting(g)) => {
                        let (start, _) = self.operating.unit_states[g].transitions(&on[g], j);
                        (start, &initial)
                    }
                    Some(State::Running(machine)) => {
                        let units = machine.units(&self.topology.plants);
                        (units.iter().any(|&g| on[g][j]), &mean)
                    }
                    None => (true, &mean),
                };
                if !applies {
                    continue;
                }
                let difference = level(limit.from) - level(limit.to);
                let subject = Subject::Limit(limit.limit);
                self.limit(subject, self.time(j), difference, *bounds, HEAD);
            }
        }
    }

    /// Forced states of rivers that run or stand still, and their durations.
    fn river_states(&mut self) {
        let rivers = self.operating.river_states.iter();
        for (r, (river, release)) in rivers.zip(&self.values.river_release).enumerate() {
            let Some(river) = river else { continue };
            let on = river.on(release);
            for (t, (&forced, &on)) in river.forced.iter().zip(&on).enumerate() {
                self.require_state(Subject::Flowing(r), self.time(t), on, forced);
            }
            self.least_times(Subject::RiverSwitching(r), &river.states, &on);
        }
    }

    /// At most one group of units of each exclusion runs at a time.
    fn exclusions(&mut self) {
        let on = &self.values.controls.commitment;
        for (k, groups) in self.topology.exclusions.iter().enumerate() {
            let runs = |group: &Vec<usize>, t: usize| group.iter().any(|&g| on[g][t]);
            let running = |t: usize| groups.iter().filter(|group| runs(group, t)).count();
            for t in 0..self.case.intervals() {
                let (subject, count) = (Subject::Exclusion(k), running(t));
                self.require(subject, self.time(t), count as f64, count.min(1) as f64);
            }
        }
    }

    /// Rules that evaluate their own residuals.
    fn operating_rules(&mut self) {
        let (problem, case, columns) = (self.problem, self.case, &self.columns);
        let seen = &mut *self.seen;
        let controls = &self.values.controls;
        let routing = &problem.routing;
        let paths = &routing.paths;
        for residual in [
            problem
                .limits
                .residual_between(case, routing, columns, seen),
            (problem.data.interlocks).residual(
                &case.grid,
                &controls.commitment,
                &controls.tunnel_opening,
                seen,
            ),
            (problem.level_windows).residual(case, &self.schedule.storage, columns, seen),
            paths.operating_residual(case, self.operating, columns, seen),
        ] {
            self.errors.limit(residual);
        }
    }
}
