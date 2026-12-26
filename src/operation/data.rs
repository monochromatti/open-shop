//! Resolve limits and other named input into immutable interval and vertex data.
//! Name lookup and input interpretation stop at this preparation boundary.

use super::{
    history::{Previous, previous_sum},
    limits::{
        ChangeLimit, FREE, Measure, Measured, Narrowing, Part, Place, ResolvedLimit, State,
        intersect, possible, resolve,
    },
};
use crate::{Bounds, Error, ScheduleCase, model::Topology, operation::points::OperatingRanges};
use std::sync::Arc;

#[derive(Clone, PartialEq)]
pub(crate) struct MachineInterval {
    pub flow: Bounds,
    pub power: Bounds,
    pub forced: Option<bool>,
    pub fixed_power: Option<f64>,
    pub fixed_flow: Option<f64>,
    pub startup_cost: f64,
    pub shutdown_cost: f64,
    pub stopping_power_min: f64,
    pub flow_change: ChangeLimit,
    pub power_change: ChangeLimit,
    /// Power in MW that activation must reach beyond the reserve, upward and
    /// downward. Zero, but for a solve on coarser steps than its check.
    pub reserve_margin: [f64; 2],
}
#[derive(Clone, PartialEq)]
pub(crate) struct PlantInterval {
    pub flow: Bounds,
    pub power: Bounds,
    pub forced: Option<bool>,
    pub fixed_power: Option<f64>,
    pub fixed_flow: Option<f64>,
    pub flow_change: ChangeLimit,
    pub power_change: ChangeLimit,
}
#[derive(Clone)]
pub(crate) struct ReservoirData {
    pub storage: Vec<Bounds>,
    pub interval_storage: Vec<Bounds>,
    pub inflow: Vec<f64>,
}
/// Limit on the difference between two water levels, m.
#[derive(Clone)]
pub(crate) struct HeadLimit {
    pub from: usize,
    pub to: usize,
    pub when: Option<State>,
    /// Range in each operating interval.
    pub bounds: Vec<Bounds>,
    /// Differences that the storage ranges permit.
    pub possible: Bounds,
}
/// One selectable gate state. A fixed position has `range = [opening,
/// opening]`. A continuous open range has `opening = range.max` as reference
/// and `resistance` is the least resistance over the range.
#[derive(Clone, Copy)]
pub(crate) struct TunnelPosition {
    pub opening: f64,
    pub resistance: f64,
    pub range: Bounds,
    /// Largest resistance over `range`. Infinite for a passage.
    pub resistance_max: f64,
}
impl TunnelPosition {
    pub fn continuous(&self) -> bool {
        self.range.min < self.range.max
    }
    pub fn contains(&self, opening: f64) -> bool {
        self.range.min <= opening && opening <= self.range.max
    }
    /// Discharge range of this open state over bounded end heads: the union
    /// over its resistance extremes, since flow decreases with resistance.
    pub fn discharge_bounds(&self, source: Bounds, target: Bounds, capacity: Bounds) -> Bounds {
        let [a, b] = [self.resistance, self.resistance_max].map(|r| {
            crate::hydraulics::physics::tunnel_discharge_bounds(source, target, r, capacity)
        });
        Bounds::new(a.min.min(b.min), a.max.max(b.max))
    }
}

/// The highest head that either of two nodes may have.
fn highest_head(case: &ScheduleCase, (a, b): (usize, usize)) -> f64 {
    let system = &case.system;
    let lakes = system.reservoirs.iter();
    let highest: Vec<f64> = lakes
        .map(|r| r.level.trial_level(r.storage.max))
        .chain(system.junctions.iter().map(|j| j.head.max))
        .chain(
            system
                .boundaries
                .iter()
                .map(|b| case.over_horizon(&b.head).max),
        )
        .collect();
    highest[a].max(highest[b])
}

/// The loss law of an adjustable gate, to find its opening.
#[derive(Clone)]
pub(crate) struct GateLaw {
    /// Without a passage the loss is `loss_factor / b · Q|Q|`.
    pub loss_factor: f64,
    pub passage: Option<std::sync::Arc<crate::hydraulics::passage::PreparedPassage>>,
}
impl GateLaw {
    pub fn new(problem: &crate::PreparedProblem<'_>, e: usize) -> Self {
        Self {
            loss_factor: problem.case().system.tunnels[e].loss_factor,
            passage: problem.data.topology.passages[e].clone(),
        }
    }
    /// The opening in `range` that passes `flow` between two heads, or else the
    /// one that comes nearest.
    pub fn opening(&self, range: Bounds, source: f64, target: f64, flow: f64) -> f64 {
        if let Some(passage) = &self.passage {
            return passage.opening_for(range, range.max, &[[source, target, flow]]);
        }
        let drop = source - target;
        if flow * drop > 0. {
            (self.loss_factor * flow * flow.abs() / drop).clamp(range.min, range.max)
        } else {
            // Only the least flow comes near a flow against the drop.
            range.min
        }
    }
}

impl TunnelInterval {
    /// The selectable position that admits `opening`, if any.
    pub fn position_of(&self, opening: f64) -> Option<usize> {
        self.positions.iter().position(|p| p.contains(opening))
    }
}
#[derive(Clone)]
pub(crate) struct TunnelInterval {
    pub capacity: f64,
    pub positions: Vec<TunnelPosition>,
}
#[derive(Clone, Copy)]
pub(crate) struct PreviousOutput {
    pub flow: Option<Previous>,
    pub power: Option<Previous>,
}
impl PreviousOutput {
    fn new<'a>(
        members: impl Iterator<Item = &'a crate::UnitHistory> + Clone,
        hours: f64,
    ) -> Result<Self, Error> {
        Ok(Self {
            flow: previous_sum(members.clone().map(|h| &h.flow), hours)?,
            power: previous_sum(members.map(|h| &h.power), hours)?,
        })
    }
}
/// Time from the middle of the previous interval to `time`, hours.
fn half(previous: Option<Previous>) -> f64 {
    previous.map_or(0., |p| p.hours / 2.)
}
#[derive(Clone)]
pub(crate) struct OperatingData {
    /// The input limits, with names resolved.
    pub limits: Arc<[ResolvedLimit]>,
    /// Price of electricity in each interval, currency/MWh.
    pub prices: Vec<f64>,
    /// Water level of each boundary in each interval, m.
    pub boundaries: Vec<Vec<f64>>,
    pub heads: Vec<HeadLimit>,
    pub units: Vec<Vec<MachineInterval>>,
    pub machine_domains: Vec<crate::hydraulics::head_limits::MachineDomain>,
    pub plants: Vec<Vec<PlantInterval>>,
    /// Means over the operating interval before the start, where known.
    pub unit_previous: Vec<PreviousOutput>,
    pub plant_previous: Vec<PreviousOutput>,
    pub river_previous: Vec<Option<Previous>>,
    pub reservoirs: Vec<ReservoirData>,
    pub tunnels: Vec<Vec<TunnelInterval>>,
    pub river_capacity: Vec<Vec<f64>>,
    pub river_inflow: Vec<Vec<f64>>,
    /// Smallest flow of a river that is not dry, where one is given.
    pub river_minimum_on: Vec<Option<f64>>,
    pub river_startup_cost: Vec<Vec<f64>>,
    pub river_shutdown_cost: Vec<Vec<f64>>,
    pub river_gate: Vec<Vec<Bounds>>,
}

/// Limits on power computed with coarser time steps, so that power on finer
/// steps obeys `physical`. With `P_fine = P_coarse + δ`, a plan with
/// `P_coarse = P_max` exceeds the limit by `δ`; impose `P_coarse ≤ P_max − δ`.
/// A limit never crosses the opposite one, so prescribed power stays put.
fn move_inward(limits: &mut Bounds, physical: Bounds, coarse: Bounds, fine: Bounds) {
    if fine.max > physical.max {
        let limit = physical.max - (fine.max - coarse.max);
        limits.max = limits.max.min(limit).max(limits.min);
    }
    if fine.min < physical.min {
        let limit = physical.min - (fine.min - coarse.min);
        limits.min = limits.min.max(limit).min(limits.max);
    }
}

/// Reject prescribed on and off states that contradict each other, so that the
/// error names the unit or plant. The search decides the states left free.
fn check_prescribed_states(
    case: &ScheduleCase,
    topology: &Topology,
    units: &[Vec<MachineInterval>],
    plants: &[Vec<PlantInterval>],
) -> Result<(), Error> {
    let system = &case.system;
    let nt = case.intervals();
    let conflict = |name: &str, rule: &str| {
        Err(Error::Input(format!(
            "{name}: prescribed states violate {rule}"
        )))
    };
    // A group runs while any member runs, and stands still if all do.
    let state = |group: &[usize], t: usize| {
        let mut states = group.iter().map(|&g| units[g][t].forced);
        if states.clone().any(|on| on == Some(true)) {
            Some(true)
        } else {
            states.all(|on| on == Some(false)).then_some(false)
        }
    };
    let row = |group: &[usize]| -> Option<Vec<bool>> { (0..nt).map(|t| state(group, t)).collect() };
    let broken = |on: Option<Vec<bool>>, rules: &[super::CommitmentInequality]| {
        on.is_some_and(|on| rules.iter().any(|rule| rule.residual(&on) > 0.))
    };
    for (g, unit) in system.units.iter().enumerate() {
        if broken(row(&[g]), &topology.unit_commitment[g]) {
            return conflict(&unit.name, "minimum operating times");
        }
    }
    for (p, plant) in system.plants.iter().enumerate() {
        let members = &topology.plant_units[p];
        if broken(row(members), &topology.plant_commitment[p]) {
            return conflict(&plant.name, "minimum operating times");
        }
        let opposite = |t: usize| {
            let states = state(members, t).zip(plants[p][t].forced);
            states.is_some_and(|(units, plant)| units != plant)
        };
        if (0..nt).any(opposite) {
            return conflict(&plant.name, "the limits of the plant");
        }
    }
    for (rule, groups) in system
        .commitment_exclusions
        .iter()
        .zip(&topology.exclusions)
    {
        let running = |t: usize| {
            let states = groups.iter().map(|group| state(group, t));
            states.filter(|on| *on == Some(true)).count()
        };
        if (0..nt).any(|t| running(t) > 1) {
            return conflict(&rule.name, "mode exclusion");
        }
    }
    Ok(())
}

impl OperatingData {
    /// Limits for a new solve on coarser time steps, after the plan of the last
    /// one exceeded the `physical` limits on `fine` steps. Discharge and gate
    /// openings are held over each operating interval, but head depends on the
    /// time steps, and with it tunnel flow, stored volume, power, the discharges that the efficiency tables admit and the
    /// power that activated reserves reach. `None` if no limit moves.
    pub fn restricted(
        &self,
        physical: &Self,
        coarse: &OperatingRanges,
        fine: &OperatingRanges,
    ) -> Option<Self> {
        let mut out = self.clone();
        let mut moved = false;
        for (g, row) in out.units.iter_mut().enumerate() {
            for (t, limits) in row.iter_mut().enumerate() {
                let before = (limits.power, limits.flow, limits.reserve_margin);
                let power = physical.units[g][t].power;
                let (coarse_power, fine_power) = (coarse.unit_power[g][t], fine.unit_power[g][t]);
                move_inward(&mut limits.power, power, coarse_power, fine_power);
                let (flow, admitted) = (&mut limits.flow, fine.unit_flow[g][t]);
                flow.min = flow.min.max(admitted.min).min(flow.max);
                flow.max = flow.max.min(admitted.max).max(flow.min);
                for (margin, missing) in limits
                    .reserve_margin
                    .iter_mut()
                    .zip(fine.reserve_shortfall[g][t])
                {
                    *margin += missing;
                }
                moved |= before != (limits.power, limits.flow, limits.reserve_margin);
            }
        }
        for (i, row) in out.plants.iter_mut().enumerate() {
            for (t, limits) in row.iter_mut().enumerate() {
                let before = limits.power;
                let power = physical.plants[i][t].power;
                let (coarse_power, fine_power) = (coarse.plant_power[i][t], fine.plant_power[i][t]);
                move_inward(&mut limits.power, power, coarse_power, fine_power);
                moved |= before != limits.power;
            }
        }
        for (e, row) in out.tunnels.iter_mut().enumerate() {
            for (t, limits) in row.iter_mut().enumerate() {
                let mut flow = Bounds::new(0., limits.capacity);
                let capacity = Bounds::new(0., physical.tunnels[e][t].capacity);
                let (coarse, fine) = (coarse.tunnel_flow[e][t], fine.tunnel_flow[e][t]);
                move_inward(&mut flow, capacity, coarse, fine);
                moved |= flow.max != limits.capacity;
                limits.capacity = flow.max;
            }
        }
        for (r, limits) in out.reservoirs.iter_mut().enumerate() {
            let physical = &physical.reservoirs[r];
            for t in 0..limits.interval_storage.len() {
                let (coarse, fine) = (coarse.storage[r][t], fine.storage[r][t]);
                for (limit, physical, k) in [
                    (
                        &mut limits.interval_storage[t],
                        physical.interval_storage[t],
                        0,
                    ),
                    (&mut limits.storage[t + 1], physical.storage[t + 1], 1),
                ] {
                    let before = *limit;
                    move_inward(limit, physical, coarse[k], fine[k]);
                    moved |= before != *limit;
                }
            }
        }
        moved.then_some(out)
    }
}
/// Flow and power of a unit or plant in one operating interval, as the limits
/// on it leave them.
struct Output {
    flow: Bounds,
    power: Bounds,
    fixed_flow: Option<f64>,
    fixed_power: Option<f64>,
    forced: Option<bool>,
}

/// The limits on one unit or plant, by kind.
struct OutputLimits<'a> {
    name: &'a str,
    flow: Narrowing<'a>,
    power: Narrowing<'a>,
    flow_rate: Narrowing<'a>,
    power_rate: Narrowing<'a>,
    running: Narrowing<'a>,
}

impl<'a> OutputLimits<'a> {
    fn new(limits: &'a [ResolvedLimit], part: Part, name: &'a str) -> Self {
        let running = |m: &Measured| matches!(m, Measured::Running(p) if *p == part);
        Self {
            name,
            flow: Narrowing::flow(limits, part, Measure::Value),
            power: Narrowing::power(limits, part, Measure::Value),
            flow_rate: Narrowing::flow(limits, part, Measure::Rate),
            power_rate: Narrowing::power(limits, part, Measure::Rate),
            running: Narrowing::new(limits, Measure::Value, running),
        }
    }

    /// Ranges while running, within those of the machines. A limit that also
    /// binds a stopped machine decides whether it runs: a positive minimum
    /// needs it running, and a maximum below the least output stops it.
    fn at(&self, time: f64, flow: Bounds, power: Bounds) -> Result<Output, Error> {
        let invalid = |message: &str| Error::Input(format!("{}: {message}", self.name));
        let running = intersect(self.running.range(time), Bounds::new(0., 1.));
        let (mut on, mut off) = (running.min > 0., running.max < 1.);
        if let Some(state) = self.running.prescribed(time)? {
            (on, off) = (on || state > 0., off || state < 1.);
        }
        let mut narrow = |limits: &Narrowing<'_>, range: Bounds| {
            let limited = limits.range(time);
            on |= limits.unconditional_minimum(time) > 0.;
            let fixed = limits.prescribed(time)?;
            if let Some(value) = fixed {
                if value > 0. {
                    on = true;
                    if !range.contains(value) || !limited.contains(value) {
                        return Err(invalid("prescribed output outside the operating range"));
                    }
                }
                if value < 0. {
                    return Err(invalid("prescribed output is negative"));
                }
            }
            let mut within = intersect(range, limited);
            if within.max < range.min {
                off = true;
                within = range;
            }
            if within.min > within.max {
                return Err(invalid("limits leave no output while running"));
            }
            Ok((within, fixed))
        };
        let (flow, fixed_flow) = narrow(&self.flow, flow)?;
        let (power, fixed_power) = narrow(&self.power, power)?;
        if on && off {
            return Err(invalid("limits require it both to run and to stand still"));
        }
        Ok(Output {
            flow,
            power,
            fixed_flow,
            fixed_power,
            forced: (on || off).then_some(on),
        })
    }

    /// Permitted changes of flow and power to the interval `t`. A change is
    /// measured between the middles of the intervals.
    fn changes(&self, grid: &[f64], t: usize, previous: PreviousOutput) -> [ChangeLimit; 2] {
        let end = grid[t] + (grid[t + 1] - grid[t]) / 2.;
        let start = |previous: Option<Previous>| {
            if t > 0 {
                (grid[t - 1] + grid[t]) / 2.
            } else {
                grid[0] - half(previous)
            }
        };
        [
            self.flow_rate.change(start(previous.flow), end),
            self.power_rate.change(start(previous.power), end),
        ]
    }
}

impl OperatingData {
    /// Water level of every boundary in one interval.
    pub fn boundary_heads(&self, interval: usize) -> impl Iterator<Item = f64> + '_ {
        self.boundaries.iter().map(move |heads| heads[interval])
    }

    pub fn new(case: &ScheduleCase, topology: &Topology) -> Result<Self, Error> {
        let system = &case.system;
        let grid = &case.grid;
        let nt = case.intervals();
        let hours = case.previous_hours();
        let limits: Arc<[ResolvedLimit]> = resolve(case)?.into();
        let nonnegative = |v: f64| v >= 0.;
        let prices = case.prices.intervals("prices", grid, |_| true)?;
        let boundaries = (system.boundaries.iter())
            .map(|b| b.head.intervals(&b.name, grid, |_| true))
            .collect::<Result<_, _>>()?;

        let mut units = Vec::new();
        let mut unit_previous = Vec::new();
        for (g, u) in system.units.iter().enumerate() {
            let own = OutputLimits::new(&limits, Part::Unit(g), &u.name);
            let previous = PreviousOutput::new([&u.operation.history].into_iter(), hours)?;
            unit_previous.push(previous);
            let cost = |series: &crate::Series| series.intervals(&u.name, grid, nonnegative);
            let startup_cost = cost(&u.operation.startup_cost)?;
            let shutdown_cost = cost(&u.operation.shutdown_cost)?;
            let mut intervals: Vec<MachineInterval> = Vec::new();
            for t in 0..nt {
                let output = own.at(grid[t], u.flow, u.power)?;
                let stopping_power_min = if t == 0 {
                    own.power.range_before(grid[0]).min.max(u.power.min)
                } else {
                    intervals[t - 1].power.min
                };
                let [flow_change, power_change] = own.changes(grid, t, previous);
                intervals.push(MachineInterval {
                    flow: output.flow,
                    power: output.power,
                    forced: output.forced,
                    fixed_power: output.fixed_power,
                    fixed_flow: output.fixed_flow,
                    startup_cost: startup_cost[t],
                    shutdown_cost: shutdown_cost[t],
                    stopping_power_min,
                    flow_change,
                    power_change,
                    reserve_margin: [0.; 2],
                });
            }
            units.push(intervals);
        }

        let mut plants = Vec::new();
        let mut plant_previous = Vec::new();
        for (i, p) in system.plants.iter().enumerate() {
            let own = OutputLimits::new(&limits, Part::Plant(i), &p.name);
            let members = &topology.plant_units[i];
            let total = |value: fn(&crate::Unit) -> f64| {
                Bounds::new(0., members.iter().map(|&g| value(&system.units[g])).sum())
            };
            let (flow, power) = (total(|u| u.flow.max), total(|u| u.power.max));
            let histories = members.iter().map(|&g| &system.units[g].operation.history);
            let previous = PreviousOutput::new(histories, hours)?;
            plant_previous.push(previous);
            let mut intervals = Vec::new();
            for t in 0..nt {
                let output = own.at(grid[t], flow, power)?;
                let [flow_change, power_change] = own.changes(grid, t, previous);
                intervals.push(PlantInterval {
                    flow: output.flow,
                    power: output.power,
                    forced: output.forced,
                    fixed_power: output.fixed_power,
                    fixed_flow: output.fixed_flow,
                    flow_change,
                    power_change,
                });
            }
            plants.push(intervals);
        }

        check_prescribed_states(case, topology, &units, &plants)?;

        let mut reservoirs = Vec::new();
        for (r, reservoir) in system.reservoirs.iter().enumerate() {
            let volumes = Narrowing::new(
                &limits,
                Measure::Value,
                |m| matches!(m, Measured::Storage(i) if *i == r),
            );
            let levels = Narrowing::new(
                &limits,
                Measure::Value,
                |m| matches!(m, Measured::Level(i) if *i == r),
            );
            let physical = reservoir.storage;
            // The level rises with the volume, so its range is one of volumes.
            let range = |time: f64| -> Result<Bounds, Error> {
                let level = levels.range(time);
                let curve = |v| reservoir.level.trial_level(v);
                let at = |h| reservoir.level.volume_at(h, physical);
                let mut range = intersect(physical, volumes.range(time));
                if let Some(volume) = volumes.prescribed(time)? {
                    range = intersect(range, Bounds::new(volume, volume));
                }
                if level.min > curve(physical.max) || level.max < curve(physical.min) {
                    range = Bounds::new(1., 0.);
                }
                if level.min > curve(physical.min) {
                    range.min = range.min.max(at(level.min));
                }
                if level.max < curve(physical.max) {
                    range.max = range.max.min(at(level.max));
                }
                if range.min > range.max {
                    return Err(Error::Input(format!(
                        "{}: limits leave no permitted storage",
                        reservoir.name
                    )));
                }
                Ok(range)
            };
            // At a boundary the limits on both sides apply.
            let mut storage = vec![range(grid[0])?];
            for &time in &grid[1..] {
                let bounds = intersect(range(time.next_down())?, range(time)?);
                if bounds.min > bounds.max {
                    return Err(Error::Input(format!(
                        "{}: storage limits exclude each other at hour {time}",
                        reservoir.name
                    )));
                }
                storage.push(bounds);
            }
            if !storage[0].contains(reservoir.initial_storage) {
                return Err(Error::Input(format!(
                    "{}: initial storage outside its limits",
                    reservoir.name
                )));
            }
            reservoirs.push(ReservoirData {
                storage,
                interval_storage: grid[..nt]
                    .iter()
                    .map(|&t| range(t))
                    .collect::<Result<_, _>>()?,
                inflow: reservoir
                    .inflow
                    .intervals(&reservoir.name, grid, nonnegative)?,
            });
        }

        let heads = limits
            .iter()
            .filter_map(|l| match l.measured {
                Measured::Head(from, to) => Some(HeadLimit {
                    from,
                    to,
                    when: l.when,
                    bounds: grid[..nt].iter().map(|&t| l.bounds(t)).collect(),
                    possible: possible(case, l),
                }),
                _ => None,
            })
            .collect();
        let gate = |part: Part| {
            Narrowing::new(
                &limits,
                Measure::Value,
                move |m| matches!(m, Measured::Opening(p) if *p == part),
            )
        };
        // Range at every moment of the flow in one tunnel or into one river.
        let flow_at_all_times = |part: Part, time: f64| {
            limits
                .iter()
                .filter(|l| {
                    l.place == Place::Moments
                        && matches!(&l.measured, Measured::Flow { through, .. } if through[..] == [part])
                })
                .fold(FREE, |range, l| intersect(range, l.bounds(time)))
        };

        let mut tunnels = Vec::new();
        for (e, tunnel) in system.tunnels.iter().enumerate() {
            let gate = gate(Part::Tunnel(e));
            let adjustable =
                !tunnel.gate_positions.is_empty() || tunnel.continuous_opening.is_some();
            let invalid = |message: &str| Error::Input(format!("{}: {message}", tunnel.name));
            let given = tunnel
                .opening
                .intervals(&tunnel.name, grid, |b| (0. ..=1.).contains(&b))?;
            let mut intervals = Vec::new();
            for (t, &time) in grid[..nt].iter().enumerate() {
                let flow = flow_at_all_times(Part::Tunnel(e), time);
                let mut admitted = gate.range(time);
                if let Some(opening) = gate.prescribed(time)? {
                    admitted = intersect(admitted, Bounds::new(opening, opening));
                }
                let permitted = if adjustable {
                    tunnel.gate_positions.clone()
                } else {
                    vec![given[t]]
                };
                let mut positions = Vec::new();
                for opening in permitted {
                    if !admitted.contains(opening) {
                        continue;
                    }
                    let resistance = if opening == 0. {
                        tunnel.loss_factor
                    } else {
                        tunnel.loss_factor / opening
                    };
                    if !resistance.is_finite() {
                        return Err(invalid("nonfinite tunnel resistance"));
                    }
                    positions.push(TunnelPosition {
                        opening,
                        resistance,
                        range: Bounds::new(opening, opening),
                        resistance_max: resistance,
                    });
                }
                if let Some(range) = tunnel.continuous_opening.map(|r| intersect(r, admitted))
                    && range.min <= range.max
                {
                    positions.push(TunnelPosition {
                        opening: range.max,
                        resistance: tunnel.loss_factor / range.max,
                        range,
                        resistance_max: tunnel.loss_factor / range.min,
                    });
                }
                if positions.is_empty() {
                    return Err(invalid("limits leave no permitted opening"));
                }
                if let Some(passage) = &tunnel.passage {
                    for position in &positions {
                        passage
                            .validate_openings(position.range)
                            .map_err(|e| Error::Input(format!("{}: {e}", tunnel.name)))?;
                    }
                    // A passage has no resistance of its own. State the least
                    // over all levels; near its sill it has no greatest.
                    let law = topology.passages[e].as_ref().expect("a prepared passage");
                    let highest = highest_head(case, topology.tunnel_nodes[e]);
                    for position in positions.iter_mut().filter(|p| p.opening > 0.) {
                        position.resistance = law.law(position.range.max).least_loss(highest);
                        position.resistance_max = f64::INFINITY;
                    }
                }
                intervals.push(TunnelInterval {
                    capacity: tunnel.capacity.min(flow.min.abs().max(flow.max.abs())),
                    positions,
                });
            }
            tunnels.push(intervals);
        }

        let mut river_minimum_on = vec![None; system.rivers.len()];
        for limit in limits.iter() {
            if let Place::RiverState(r) = limit.place {
                let minimum = limit.input.min.as_ref().unwrap().value.values()[0];
                if river_minimum_on[r].replace(minimum).is_some() {
                    return Err(Error::Input(format!(
                        "{}: another limit already states the smallest flow",
                        limit.input.name
                    )));
                }
            }
        }
        let mut river_previous = Vec::new();
        let mut river_gate = Vec::new();
        let mut river_capacity = Vec::new();
        let mut river_inflow = Vec::new();
        let mut river_startup_cost = Vec::new();
        let mut river_shutdown_cost = Vec::new();
        for (r, river) in system.rivers.iter().enumerate() {
            let gate = gate(Part::River(r));
            let invalid = |message: &str| Error::Input(format!("{}: {message}", river.name));
            let prior = river.history.previous(hours)?.map(|p| Previous {
                mean: p.mean.max(0.),
                ..p
            });
            river_previous.push(prior);
            let cost = |series: &crate::Series| series.intervals(&river.name, grid, nonnegative);
            let startup = cost(&river.operation.startup_cost)?;
            let shutdown = cost(&river.operation.shutdown_cost)?;
            match river_minimum_on[r] {
                Some(minimum)
                    if minimum > river.capacity
                        || prior.is_none_or(|p| p.mean != 0. && p.mean < minimum) =>
                {
                    return Err(invalid(
                        "a smallest flow must lie within the capacity and agree with a known flow before the start",
                    ));
                }
                None if startup.iter().chain(&shutdown).any(|&c| c > 0.) => {
                    return Err(invalid(
                        "costs of starting and stopping need a smallest flow while the river runs",
                    ));
                }
                _ => {}
            }
            if !gate.is_empty() && system.reservoirs.iter().all(|x| x.name != river.source) {
                return Err(invalid("only an outlet of a reservoir has a gate"));
            }
            let always_open = river.passage.as_ref().is_some_and(|p| !p.has_gate());
            let inflow = river.inflow.intervals(&river.name, grid, nonnegative)?;
            let (mut capacity, mut gates) = (Vec::new(), Vec::new());
            for (t, &time) in grid[..nt].iter().enumerate() {
                let limited = flow_at_all_times(Part::River(r), time);
                let greatest = river.capacity.min(limited.max);
                if inflow[t] > greatest || limited.min > greatest {
                    return Err(invalid(
                        "the capacity must admit its inflow and its least flow",
                    ));
                }
                let mut opening = intersect(river.gate, gate.range(time));
                if let Some(value) = gate.prescribed(time)? {
                    opening = intersect(opening, Bounds::new(value, value));
                }
                if opening.min > opening.max || (always_open && opening.max < 1.) {
                    return Err(invalid("limits leave no permitted opening"));
                }
                capacity.push(greatest);
                gates.push(if always_open {
                    Bounds::new(1., 1.)
                } else {
                    opening
                });
            }
            river_gate.push(gates);
            river_capacity.push(capacity);
            river_inflow.push(inflow);
            river_startup_cost.push(startup);
            river_shutdown_cost.push(shutdown);
        }
        Ok(Self {
            machine_domains: system
                .units
                .iter()
                .map(crate::hydraulics::head_limits::required_constraints)
                .collect(),
            limits,
            prices,
            boundaries,
            heads,
            units,
            plants,
            unit_previous,
            plant_previous,
            river_previous,
            reservoirs,
            tunnels,
            river_capacity,
            river_inflow,
            river_minimum_on,
            river_startup_cost,
            river_shutdown_cost,
            river_gate,
        })
    }

    /// Whether a river with a smallest flow carries water. Validation
    /// separately rejects flows between zero and that minimum.
    pub fn river_on(&self, river: usize, flow: f64) -> bool {
        self.river_minimum_on[river].is_some_and(|q| flow >= q / 2.)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plan_at_the_moved_power_limit_obeys_the_physical_limit_on_finer_steps() {
        let physical = Bounds::new(3., 17.);
        // Finer steps change power by δ, whether or not the plan was at a limit.
        for (coarse, delta) in [(17., 2e-5), (16.9, 0.3), (3., -4e-5), (3.1, -0.2)] {
            let mut limits = physical;
            let range = |power| Bounds::new(power, power);
            move_inward(&mut limits, physical, range(coarse), range(coarse + delta));
            let plan = coarse.clamp(limits.min, limits.max);
            let fine = plan + delta;
            assert!(physical.min - 1e-12 <= fine && fine <= physical.max + 1e-12);
            assert!(physical.min <= limits.min && limits.max <= physical.max);
        }
        // Prescribed power cannot move.
        let fixed = Bounds::new(10., 10.);
        let mut limits = fixed;
        move_inward(&mut limits, fixed, fixed, Bounds::new(10.1, 10.1));
        assert_eq!((limits.min, limits.max), (10., 10.));
    }

    #[test]
    fn the_opening_inverts_the_loss_and_stops_at_the_range() {
        let range = Bounds::new(0.1, 1.);
        let gate = GateLaw {
            loss_factor: 0.02,
            passage: None,
        };
        for opening in [0.1, 0.17, 0.3, 0.62, 1.] {
            for flow in [-8., 8f64] {
                let drop = 0.02 / opening * flow * flow.abs();
                let found = gate.opening(range, 50. + drop, 50., flow);
                assert!((found - opening).abs() < 1e-12, "{found} {opening}");
            }
        }
        assert_eq!(gate.opening(range, 50.01, 50., 8.), range.max);
        assert_eq!(gate.opening(range, 90., 50., 0.1), range.min);
        assert_eq!(gate.opening(range, 40., 50., 8.), range.min);
    }
}
