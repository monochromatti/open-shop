//! Resolve limits and other named input into immutable interval and vertex data.
//! Name lookup and input interpretation stop at this preparation boundary.

use super::{
    States,
    history::{InitialState, UnitHistory},
    history::{Previous, previous_sum},
    limits::{
        ChangeLimit, FREE, Measure, Measured, Narrowing, Part, Place, ResolvedLimit, State,
        intersect, possible, resolve,
    },
};
use crate::{
    Bounds, Error, ScheduleCase,
    model::{Topology, junctions::head_ranges},
    operation::points::OperatingRanges,
};
use std::{borrow::Cow, sync::Arc};

/// Flow and power of a unit or plant in one operating interval, as the limits
/// on it leave them. The ranges hold while it runs.
#[derive(Clone, PartialEq)]
pub(crate) struct OutputInterval {
    pub flow: Bounds,
    pub power: Bounds,
    pub forced: Option<bool>,
    pub fixed_flow: Option<f64>,
    pub fixed_power: Option<f64>,
    pub flow_change: ChangeLimit,
    pub power_change: ChangeLimit,
    /// Least power in the interval before, from which a stop falls to zero.
    pub stopping_power_min: f64,
    /// Power in MW that activation must reach beyond the reserve of a unit,
    /// upward and downward. Zero, but for a solve on coarser steps than its
    /// check.
    pub reserve_margin: [f64; 2],
}
/// The machines that a unit or plant consists of, and what the limits and the
/// history say of their total output.
pub(crate) struct Output<'a> {
    pub part: Part,
    pub members: Cow<'a, [usize]>,
    pub intervals: &'a [OutputInterval],
    pub previous: &'a PreviousOutput,
    pub states: &'a States,
}
impl Output<'_> {
    /// Largest total flow and power, at least 1, by which residuals are scaled.
    pub fn scales(&self, units: &[crate::Unit]) -> [f64; 2] {
        output_scales(units, &self.members)
    }
}

/// The output range of units that do or do not run. Without them the least is zero.
pub(crate) fn output_range(range: Bounds, on: bool) -> Bounds {
    Bounds::new(if on { range.min } else { 0. }, range.max)
}

/// Largest total flow and power of some units, at least 1.
pub(crate) fn output_scales(units: &[crate::Unit], members: &[usize]) -> [f64; 2] {
    let total = |value: fn(&crate::Unit) -> f64| {
        let values = members.iter().map(|&g| value(&units[g]));
        values.sum::<f64>().max(1.)
    };
    [total(|u| u.flow.max), total(|u| u.power.max)]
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
    /// Whether water can pass.
    pub open: bool,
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

/// The loss law of an adjustable gate, to find its opening.
#[derive(Clone)]
pub(crate) struct GateLaw {
    /// Without `passage` the loss is `loss_factor / b · Q|Q|`.
    pub loss_factor: f64,
    pub passage: Option<std::sync::Arc<crate::hydraulics::passage::PreparedPassage>>,
}
impl GateLaw {
    pub fn new(problem: &crate::PreparedProblem<'_>, e: usize) -> Self {
        Self {
            loss_factor: problem.data.topology.loss_factors[e],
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
    /// Range of the flow at one position.
    pub fn flow(&self, position: &TunnelPosition) -> Bounds {
        let capacity = if position.open { self.capacity } else { 0. };
        Bounds::new(if self.one_way { 0. } else { -capacity }, capacity)
    }
    /// Range of the flow at every position.
    pub fn flows(&self) -> Bounds {
        Bounds::new(
            if self.one_way { 0. } else { -self.capacity },
            self.capacity,
        )
    }
    /// The selectable position that admits `opening`, if any.
    pub fn position_of(&self, opening: f64) -> Option<usize> {
        self.positions.iter().position(|p| p.contains(opening))
    }
    /// `opening` if an allowed position admits it, otherwise the closest
    /// opening in any allowed position.
    pub fn nearest_opening(&self, opening: f64) -> Option<f64> {
        if !opening.is_finite() {
            return None;
        }
        if self.position_of(opening).is_some() {
            return Some(opening);
        }
        self.positions
            .iter()
            .map(|p| opening.clamp(p.range.min, p.range.max))
            .min_by(|a, b| (a - opening).abs().total_cmp(&(b - opening).abs()))
    }
}
#[derive(Clone)]
pub(crate) struct TunnelInterval {
    pub capacity: f64,
    /// Whether water enters a river, from which it does not return.
    pub one_way: bool,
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
    /// Head that each junction may have at every moment of each interval, m.
    pub junctions: Vec<Vec<Bounds>>,
    pub heads: Vec<HeadLimit>,
    pub units: Vec<Vec<OutputInterval>>,
    pub machine_domains: Vec<crate::hydraulics::head_limits::MachineDomain>,
    pub plants: Vec<Vec<OutputInterval>>,
    /// Means over the operating interval before the start, where known.
    pub unit_previous: Vec<PreviousOutput>,
    pub plant_previous: Vec<PreviousOutput>,
    pub unit_states: Vec<States>,
    pub plant_states: Vec<States>,
    pub reservoirs: Vec<ReservoirData>,
    pub tunnels: Vec<Vec<TunnelInterval>>,
    pub river_capacity: Vec<Vec<f64>>,
    pub river_inflow: Vec<Vec<f64>>,
    /// States of the rivers that have a smallest flow.
    pub river_states: Vec<Option<RiverStates>>,
}

impl OperatingData {
    /// The most that can be withdrawn from a reservoir into river `r` in
    /// interval `t`, m³/s: the capacity left by natural inflow.
    pub fn greatest_withdrawal(&self, r: usize, t: usize) -> f64 {
        self.river_capacity[r][t] - self.river_inflow[r][t]
    }

    /// Whether each river with two states runs in each interval, from the mean
    /// flows of all rivers. The row of any other river is empty.
    pub fn rivers_on(&self, flow: &[Vec<f64>]) -> Vec<Vec<bool>> {
        let on = |(states, flow): (&Option<RiverStates>, &Vec<f64>)| {
            states.as_ref().map_or(vec![], |states| states.on(flow))
        };
        self.river_states.iter().zip(flow).map(on).collect()
    }
}

/// Limits on a quantity computed with coarser time steps, so that it obeys
/// `physical` on finer steps. With `x_fine = x_coarse + δ`, a plan with
/// `x_coarse = x_max` exceeds the limit by `δ`; impose `x_coarse ≤ x_max − δ`.
/// A limit never crosses the opposite one, so prescribed values stay put.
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

/// The two states of a river with a smallest flow: dry, or running.
#[derive(Clone)]
pub(crate) struct RiverStates {
    /// Smallest flow while the river runs, m³/s.
    pub minimum: f64,
    pub states: States,
    /// State prescribed by limits in each interval.
    pub forced: Vec<Option<bool>>,
}

impl RiverStates {
    fn new(
        river: &crate::River,
        previous: Option<Previous>,
        limits: &[ResolvedLimit],
        index: usize,
        grid: &[f64],
    ) -> Result<Option<Self>, Error> {
        let invalid = |message: &str| Error::Input(format!("{}: {message}", river.name));
        let state = |m: &Measured| matches!(m, Measured::Running(p) if *p == Part::River(index));
        let running = Narrowing::new(limits, Measure::Value, state);
        let minimum = river.minimum_flow;
        if minimum == 0. {
            if !river.switching.is_free() || !running.is_empty() {
                return Err(invalid(
                    "a river has states only with a positive smallest flow",
                ));
            }
            return Ok(None);
        }
        let before = previous.map_or(0., |p| p.mean);
        if !(minimum > 0. && minimum <= river.capacity) || (before != 0. && before < minimum) {
            return Err(invalid(
                "the smallest flow must lie within the capacity and agree with the flow before the start",
            ));
        }
        let on = before >= minimum;
        let history = &river.history;
        let mut since = grid[0];
        for w in history.times.windows(2).rev() {
            let mean = history.integral(w[0], w[1])? / (w[1] - w[0]);
            if (mean >= minimum / 2.) != on {
                break;
            }
            since = w[0];
        }
        let initial = InitialState {
            on,
            hours: grid[0] - since,
        };
        let forced = grid[..grid.len() - 1]
            .iter()
            .map(|&time| match forced_states(&running, time)? {
                (true, true) => Err(invalid("limits require the river to run and to be dry")),
                (on, off) => Ok((on || off).then_some(on)),
            })
            .collect::<Result<_, _>>()?;
        Ok(Some(Self {
            minimum,
            states: States::new(&river.name, &river.switching, initial, grid)?,
            forced,
        }))
    }

    /// State in each interval, from the mean flow. Validation separately
    /// rejects flows between zero and the minimum.
    pub fn on(&self, flow: &[f64]) -> Vec<bool> {
        flow.iter().map(|&q| q >= self.minimum / 2.).collect()
    }
}

/// Whether limits on a state need it on, and whether they need it off.
fn forced_states(running: &Narrowing<'_>, time: f64) -> Result<(bool, bool), Error> {
    let range = intersect(running.range(time), Bounds::new(0., 1.));
    let (on, off) = (range.min > 0., range.max < 1.);
    Ok(match running.prescribed(time)? {
        Some(state) => (on || state > 0., off || state < 1.),
        None => (on, off),
    })
}

/// Reject prescribed on and off states that contradict each other, so that the
/// error names the unit or plant. The search decides the states left free.
fn check_prescribed_states(
    case: &ScheduleCase,
    topology: &Topology,
    [unit_states, plant_states]: [&[States]; 2],
    units: &[Vec<OutputInterval>],
    plants: &[Vec<OutputInterval>],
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
    let broken =
        |on: Option<Vec<bool>>, states: &States| on.is_some_and(|on| states.residual(&on) > 0.);
    for (g, unit) in system.units.iter().enumerate() {
        if broken(row(&[g]), &unit_states[g]) {
            return conflict(&unit.name, "minimum operating times");
        }
    }
    for (p, plant) in system.plants.iter().enumerate() {
        let members = &topology.plant_units[p];
        if broken(row(members), &plant_states[p]) {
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
    /// one exceeded the `physical` limits on `fine` steps. Discharge is held
    /// over each operating interval, but storage, tunnel flow and head depend
    /// on the time steps, and with them power, the discharges that the efficiency
    /// tables admit and the power that activated reserves reach. `None` if no
    /// limit moves.
    pub fn restricted(
        &self,
        physical: &Self,
        coarse: &OperatingRanges,
        fine: &OperatingRanges,
    ) -> Option<Self> {
        let mut out = self.clone();
        let mut moved = false;
        let mut inward = |limits: &mut Bounds, physical, coarse, fine| {
            let before = *limits;
            move_inward(limits, physical, coarse, fine);
            moved |= before != *limits;
        };
        for (r, lake) in out.reservoirs.iter_mut().enumerate() {
            let physical = &physical.reservoirs[r];
            let at = |ranges: &OperatingRanges, j: usize| {
                let volume = ranges.storage[r][j];
                Bounds::new(volume, volume)
            };
            for (j, limits) in lake.storage.iter_mut().enumerate() {
                inward(limits, physical.storage[j], at(coarse, j), at(fine, j));
            }
            for (t, limits) in lake.interval_storage.iter_mut().enumerate() {
                let (coarse, fine) = (coarse.interval_storage[r][t], fine.interval_storage[r][t]);
                inward(limits, physical.interval_storage[t], coarse, fine);
            }
        }
        for (j, row) in out.junctions.iter_mut().enumerate() {
            for (t, limits) in row.iter_mut().enumerate() {
                let (coarse, fine) = (coarse.junction_head[j][t], fine.junction_head[j][t]);
                inward(limits, physical.junctions[j][t], coarse, fine);
            }
        }
        for (e, row) in out.tunnels.iter_mut().enumerate() {
            for (t, interval) in row.iter_mut().enumerate() {
                let either_way = |capacity: f64| Bounds::new(-capacity, capacity);
                let mut limits = either_way(interval.capacity);
                let physical = either_way(physical.tunnels[e][t].capacity);
                let (coarse, fine) = (coarse.tunnel_flow[e][t], fine.tunnel_flow[e][t]);
                inward(&mut limits, physical, coarse, fine);
                interval.capacity = limits.max.min(-limits.min);
            }
        }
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
        moved.then_some(out)
    }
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

    /// Flow and power in the interval `t`, within the ranges of the machines. A
    /// limit that also binds a stopped machine decides whether it runs: a
    /// positive minimum needs it running, and a maximum below the least output
    /// stops it.
    fn at(
        &self,
        grid: &[f64],
        t: usize,
        [flow, power]: [Bounds; 2],
        previous: PreviousOutput,
    ) -> Result<OutputInterval, Error> {
        let time = grid[t];
        let invalid = |message: &str| Error::Input(format!("{}: {message}", self.name));
        let (mut on, mut off) = forced_states(&self.running, time)?;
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
        let least_power = power.min;
        let (flow, fixed_flow) = narrow(&self.flow, flow)?;
        let (power, fixed_power) = narrow(&self.power, power)?;
        if on && off {
            return Err(invalid("limits require it both to run and to stand still"));
        }
        let [flow_change, power_change] = self.changes(grid, t, previous);
        Ok(OutputInterval {
            flow,
            power,
            forced: (on || off).then_some(on),
            fixed_flow,
            fixed_power,
            flow_change,
            power_change,
            stopping_power_min: self.power.range_before(grid[0]).min.max(least_power),
            reserve_margin: [0.; 2],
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

    /// The output of every unit, then of every plant.
    pub fn outputs<'a>(&'a self, topology: &'a Topology) -> impl Iterator<Item = Output<'a>> {
        let units = (0..self.units.len()).map(|g| Output {
            part: Part::Unit(g),
            members: Cow::Owned(vec![g]),
            intervals: &self.units[g],
            previous: &self.unit_previous[g],
            states: &self.unit_states[g],
        });
        units.chain((0..self.plants.len()).map(|p| Output {
            part: Part::Plant(p),
            members: Cow::Borrowed(&topology.plant_units[p]),
            intervals: &self.plants[p],
            previous: &self.plant_previous[p],
            states: &self.plant_states[p],
        }))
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

        // A unit is a group of one machine.
        let output = |part, name, switching, members: &[usize], ranges| {
            let own = OutputLimits::new(&limits, part, name);
            let histories = members.iter().map(|&g| &system.units[g].history);
            let initial = UnitHistory::state(&histories.clone().collect::<Vec<_>>());
            let previous = PreviousOutput::new(histories, hours)?;
            let mut intervals: Vec<OutputInterval> = Vec::new();
            for t in 0..nt {
                let mut interval = own.at(grid, t, ranges, previous)?;
                if let Some(before) = intervals.last() {
                    interval.stopping_power_min = before.power.min;
                }
                intervals.push(interval);
            }
            let states = States::new(name, switching, initial, grid)?;
            Ok::<_, Error>((intervals, (previous, states)))
        };
        let (units, (unit_previous, unit_states)): (Vec<_>, (Vec<_>, Vec<_>)) = (system.units)
            .iter()
            .enumerate()
            .map(|(g, u)| {
                output(
                    Part::Unit(g),
                    &u.name,
                    &u.switching,
                    &[g],
                    [u.flow, u.power],
                )
            })
            .collect::<Result<_, _>>()?;
        let (plants, (plant_previous, plant_states)): (Vec<_>, (Vec<_>, Vec<_>)) = (system.plants)
            .iter()
            .enumerate()
            .map(|(p, plant)| {
                let members = &topology.plant_units[p];
                let total = |value: fn(&crate::Unit) -> f64| {
                    Bounds::new(0., members.iter().map(|&g| value(&system.units[g])).sum())
                };
                let ranges = [total(|u| u.flow.max), total(|u| u.power.max)];
                output(
                    Part::Plant(p),
                    &plant.name,
                    &plant.switching,
                    members,
                    ranges,
                )
            })
            .collect::<Result<_, _>>()?;

        check_prescribed_states(
            case,
            topology,
            [&unit_states, &plant_states],
            &units,
            &plants,
        )?;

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

        // Heads by interval, then by node.
        let head = (grid[..nt].iter())
            .map(|&time| {
                head_ranges(case, topology, |node| {
                    let level = |m: &Measured| matches!(m, Measured::Level(n) if *n == node);
                    Narrowing::new(&limits, Measure::Value, level).range(time)
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let junctions = (0..topology.junctions.len())
            .map(|j| {
                head.iter()
                    .map(|h| h[system.reservoirs.len() + j])
                    .collect()
            })
            .collect();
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
            let opening = |m: &Measured| matches!(m, Measured::Opening(tunnel) if *tunnel == e);
            let gate = Narrowing::new(&limits, Measure::Value, opening);
            let invalid = |message: &str| Error::Input(format!("{}: {message}", tunnel.name));
            let (source, target) = topology.tunnel_nodes[e];
            if tunnel.gate.is_none() && !gate.is_empty() {
                return Err(invalid("a limit on the opening needs a gate"));
            }
            let openings = match &tunnel.gate {
                Some(gate) => gate.openings.iter().map(|o| o.range()).collect(),
                None => vec![Bounds::new(1., 1.)],
            };
            let mut intervals = Vec::new();
            for (&time, head) in grid.iter().zip(&head) {
                let flow = flow_at_all_times(Part::Tunnel(e), time);
                let mut admitted = gate.range(time);
                if let Some(opening) = gate.prescribed(time)? {
                    admitted = intersect(admitted, Bounds::new(opening, opening));
                }
                let mut positions = Vec::new();
                for &range in &openings {
                    let range = intersect(range, admitted);
                    if range.min > range.max {
                        continue;
                    }
                    let factor = topology.loss_factors[e];
                    let resistance = |opening: f64| match opening {
                        0. => factor,
                        opening => factor / opening,
                    };
                    let resistance_max = resistance(range.min);
                    if !resistance_max.is_finite() {
                        return Err(invalid("nonfinite tunnel resistance"));
                    }
                    positions.push(TunnelPosition {
                        opening: range.max,
                        open: range.max > 0.,
                        resistance: resistance(range.max),
                        range,
                        resistance_max,
                    });
                }
                if positions.is_empty() {
                    return Err(invalid("limits leave no permitted opening"));
                }
                for position in &positions {
                    (tunnel.passage.validate_openings(position.range)).map_err(invalid)?;
                }
                if let Some(law) = &topology.passages[e] {
                    // A passage has no resistance of its own. State the least
                    // over all levels; near its sill it has no greatest.
                    let highest = head[source].max.max(head[target].max);
                    if let Some(rated) = tunnel.passage.rated_levels().filter(|_| law.falls())
                        && !(rated.contains(head[source].min) && rated.contains(highest))
                    {
                        return Err(invalid("every rating must cover the levels of the source"));
                    }
                    for position in &mut positions {
                        position.open = law.conducts(position.opening);
                        if position.open {
                            position.resistance_max = f64::INFINITY;
                        }
                        // The levels at the two ends of a free fall are not linked.
                        if position.open && !law.falls() {
                            position.resistance = law.law(position.opening).least_loss(highest);
                        }
                    }
                }
                intervals.push(TunnelInterval {
                    capacity: tunnel.capacity.min(flow.min.abs().max(flow.max.abs())),
                    one_way: topology.tunnel_outfalls[e].is_some(),
                    positions,
                });
            }
            tunnels.push(intervals);
        }

        let mut river_capacity = Vec::new();
        let mut river_inflow = Vec::new();
        let mut river_states = Vec::new();
        for (r, river) in system.rivers.iter().enumerate() {
            let invalid = |message: &str| Error::Input(format!("{}: {message}", river.name));
            let prior = river.history.previous(hours)?.map(|p| Previous {
                mean: p.mean.max(0.),
                ..p
            });
            river_states.push(RiverStates::new(river, prior, &limits, r, grid)?);
            let inflow = river.inflow.intervals(&river.name, grid, nonnegative)?;
            let mut capacity = Vec::new();
            for (t, &time) in grid[..nt].iter().enumerate() {
                let limited = flow_at_all_times(Part::River(r), time);
                let greatest = river.capacity.min(limited.max);
                if inflow[t] > greatest || limited.min > greatest {
                    return Err(invalid(
                        "the capacity must admit its inflow and its least flow",
                    ));
                }
                capacity.push(greatest);
            }
            river_capacity.push(capacity);
            river_inflow.push(inflow);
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
            junctions,
            heads,
            units,
            plants,
            unit_previous,
            plant_previous,
            unit_states,
            plant_states,
            reservoirs,
            tunnels,
            river_capacity,
            river_inflow,
            river_states,
        })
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
