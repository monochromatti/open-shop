//! Linear equations of limits on flows, power, storage and level over windows,
//! and the unit and aggregate operating equations of commitment and dispatch.
//!
//! A mean over a window follows from water and energy that pass within it:
//!
//! ```text
//!   mean(x; a, b) = ( ∫ₐ^start x_past dt + ∫_start^b x dt ) / (b − a)
//! ```
//!
//! Discharges and gate openings are held, and river flow is a known polynomial
//! in time with coefficients that are linear in the releases. The integrals
//! are therefore exact and linear. Power is known by its mean over each
//! operating interval.
//!
//! The deviations `s⁻ = max(0, min − m)` and `s⁺ = max(0, m − max)` cost their
//! price times the hours or seconds of the window. Prices are positive, so the
//! least `s ≥ 0` that satisfies `m + s⁻ ≥ min` and `m − s⁺ ≤ max` is optimal.
use super::{
    States,
    breaches::{Breaches, Subject},
    data::{OperatingData, OutputInterval},
    history::{Previous, previous_sum},
    limits::{
        FlowOrPower, Limit, Machine, Measure, Measured, Part, Place, ResolvedLimit, State, Stored,
        Stream, Window,
    },
};
use crate::numerics::accuracy::{FLOW, HEAD, PHYSICAL};
use crate::{
    Bounds, Error, History, RiverWave, ScheduleCase, TimeSide,
    model::{PreparedPlant, Topology, time_layout::HydraulicLayout},
    numerics::{LinearForm, time_grid::TimeDiscretization},
    optimization::nlp::linear_expression,
    river::Routing,
};
use oximo::prelude::*;
use serde::{Deserialize, Serialize};
use std::ops::{Add, Mul};

/// What a plan makes of one limit. The windows follow each other in time.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct LimitOutcome {
    pub name: String,
    /// Beginning and end of each window, hours.
    pub windows: Vec<[f64; 2]>,
    /// Measure of the quantity in each window, per hour for a rate.
    pub values: Vec<f64>,
    /// Distance outside the limit, negative below the minimum, in the unit of
    /// the values.
    pub deviations: Vec<f64>,
    /// Cost of the deviations, already subtracted from the objective.
    pub cost: f64,
}

/// One side of a limit in one window. `cost` is the price of one unit of
/// deviation over the whole window; without a price it is zero.
#[derive(Clone, Copy)]
struct Side {
    bound: f64,
    /// Bound that every value meets. It applies while the condition does not.
    idle: f64,
    cost: f64,
    allowance: f64,
}

/// Linear combination of the state of the model.
#[derive(Clone, Default)]
struct Sum {
    /// Over the columns of discharges, tunnel flows and releases.
    flow: LinearForm,
    /// Mean power (unit, interval), MW.
    power: Vec<(usize, usize, f64)>,
    /// Stored volume and level (reservoir, operating boundary).
    storage: Vec<(usize, usize, f64)>,
    level: Vec<(usize, usize, f64)>,
}
impl Sum {
    fn add(&mut self, other: &Self, factor: f64) {
        self.flow.add_scaled(&other.flow, factor);
        for (into, from) in [
            (&mut self.power, &other.power),
            (&mut self.storage, &other.storage),
            (&mut self.level, &other.level),
        ] {
            into.extend(from.iter().map(|&(i, t, w)| (i, t, w * factor)));
        }
    }
    fn value<D: Copy + Add<Output = D> + Mul<f64, Output = D>>(
        &self,
        flow: D,
        power: &[Vec<D>],
        storage: &[Vec<D>],
        level: &[Vec<D>],
    ) -> D {
        [
            (&self.power, power),
            (&self.storage, storage),
            (&self.level, level),
        ]
        .into_iter()
        .flat_map(|(terms, values)| terms.iter().map(move |&(i, t, w)| values[i][t] * w))
        .fold(flow, |sum, term| sum + term)
    }
}

/// A mean, a state or a difference of two, with the values that it can take.
struct Term {
    sum: Sum,
    possible: Bounds,
}
impl Term {
    fn minus(mut self, before: &Self) -> Self {
        self.sum.add(&before.sum, -1.);
        self.possible = Bounds::new(
            self.possible.min - before.possible.max,
            self.possible.max - before.possible.min,
        );
        self
    }
}

struct Observation {
    limit: usize,
    window: [f64; 2],
    /// Hour of a breach: the start of an operating interval, but the end of a
    /// longer window, because only then is the window known to break the limit.
    reported: f64,
    /// Hours over which a rate accumulates the change `sum`, otherwise 1.
    hours: f64,
    sum: Sum,
    /// Minimum and maximum.
    sides: [Option<Side>; 2],
    /// The machine that must run, and the interval.
    when: Option<(Machine, usize)>,
    scale: f64,
    /// Values that the measure can take, given the past.
    possible: Bounds,
    /// False if a narrower range of the object already imposes the limit.
    imposed: bool,
}

impl Observation {
    /// Slope of the cost if no possible value lies within the limit. The
    /// deviation is then `±(x − bound)`.
    fn linear_cost(&self, k: usize) -> Option<f64> {
        let side = self.sides[k]?;
        let always_outside = [
            side.bound >= self.possible.max,
            side.bound <= self.possible.min,
        ][k];
        (always_outside && side.cost > 0. && side.allowance.is_infinite() && self.when.is_none())
            .then(|| [-1., 1.][k] * side.cost)
    }
    /// Whether the condition of the limit holds.
    fn applies(&self, commitment: &[Vec<bool>], plants: &[PreparedPlant]) -> bool {
        self.when.is_none_or(|(machine, t)| {
            let mut units = machine.units(plants).iter();
            units.any(|&g| commitment[g][t])
        })
    }
    /// Distance below the minimum and above the maximum.
    fn distances(&self, value: f64, applies: bool) -> [f64; 2] {
        let bound = |side: Side| if applies { side.bound } else { side.idle };
        let [min, max] = self.sides;
        [
            min.map_or(0., |s| (bound(s) - value).max(0.)),
            max.map_or(0., |s| (value - bound(s)).max(0.)),
        ]
    }
    /// Both deviations together are `|x − bound|`.
    fn absolute(&self) -> Option<Side> {
        let (a, b) = (self.sides[0]?, self.sides[1]?);
        (a.bound == b.bound
            && a.cost == b.cost
            && a.cost > 0.
            && a.allowance.is_infinite()
            && b.allowance.is_infinite()
            && self.when.is_none())
        .then_some(a)
    }
}

/// Flow of a river at one of its ends, at every moment.
struct Moments {
    /// Index of the limit in the case.
    limit: usize,
    river: usize,
    arriving: bool,
    bounds: Vec<Bounds>,
}

/// Mean release of a river with two states in each interval, between its
/// smallest flow and its capacity while it runs.
pub(crate) struct RiverRows {
    pub river: usize,
    pub minimum: f64,
    rates: Vec<LinearForm>,
    capacity: Vec<f64>,
}

/// Flow at one moment within a limit.
struct Row {
    /// Index of the limit in the case.
    limit: usize,
    time: f64,
    expression: LinearForm,
    bounds: Bounds,
}

#[derive(Default)]
pub(crate) struct LimitEquations {
    names: Vec<String>,
    observations: Vec<Observation>,
    moments: Vec<Moments>,
    rows: Vec<Row>,
    pub rivers: Vec<RiverRows>,
    /// Mean flow in pieces of the horizon, for limits whose past flow the
    /// histories of their objects do not give.
    pub recorded: Vec<Option<Vec<Piece>>>,
}

/// State of a model.
pub(crate) struct LimitVariables<'v, 'm> {
    pub columns: &'v [Expr<'m>],
    pub power: &'v [Vec<Expr<'m>>],
    pub storage: &'v [Vec<Expr<'m>>],
    pub level: &'v [Vec<Expr<'m>>],
    pub on: &'v [Vec<Expr<'m>>],
    pub plant_on: &'v [Vec<Expr<'m>>],
    pub zero: Expr<'m>,
    /// Whether each deviation gets its greatest possible value as limit.
    pub bounded: bool,
}

/// State of a plan by operating interval or boundary.
pub(crate) struct LimitValues<'v> {
    pub columns: &'v [f64],
    pub power: &'v [Vec<f64>],
    pub storage: &'v [Vec<f64>],
    pub commitment: &'v [Vec<bool>],
}

/// What the integrals over a window need.
struct Integrals<'a> {
    case: &'a ScheduleCase,
    routing: &'a Routing,
    layout: &'a HydraulicLayout,
    topology: &'a crate::model::Topology,
    operating: &'a OperatingData,
}

impl<'a> Integrals<'a> {
    fn start(&self) -> f64 {
        self.case.grid[0]
    }
    fn end(&self) -> f64 {
        *self.case.grid.last().unwrap()
    }
    fn units<'b>(&'b self, machine: &'b Machine) -> &'b [usize] {
        machine.units(&self.topology.plants)
    }

    /// Past courses whose sum is the past of the quantity, if they are known.
    fn past(&self, limit: &'a Limit, quantity: &FlowOrPower) -> Option<Vec<&'a History>> {
        past(self.case, &self.topology.plants, limit, quantity)
    }

    /// Mean flow or power from `a` to `b`. The past is known, and the rest of
    /// the window can take any physical value:
    ///
    /// ```text
    ///   mean ∈ ( ∫ₐ^start x_past dt + (b − start) [x_min, x_max] ) / (b − a)
    /// ```
    fn mean(
        &self,
        limit: &'a Limit,
        quantity: &FlowOrPower,
        a: f64,
        b: f64,
    ) -> Result<Term, Error> {
        let (case, layout, start) = (self.case, self.layout, self.start());
        let (from, to) = (a.max(start), b.min(self.end()));
        let mut sum = Sum::default();
        let held = |mesh: &TimeDiscretization, columns: &std::ops::Range<usize>| {
            let mut volume = LinearForm::default();
            let k = mesh.grid.partition_point(|&t| t <= from).saturating_sub(1);
            for (k, w) in mesh.grid.windows(2).enumerate().skip(k) {
                if w[0] >= to {
                    break;
                }
                let hours = w[1].min(to) - w[0].max(from);
                volume.add_scaled(&LinearForm::variable(columns.start + k, 1.), hours);
            }
            volume
        };
        if to > from {
            match quantity {
                FlowOrPower::Flow {
                    through, arriving, ..
                } => {
                    for part in through {
                        match part {
                            Part::Tunnel(e) => sum.flow.add_scaled(
                                &held(layout.tunnel(*e), &self.routing.discharges.tunnels[*e]),
                                1.,
                            ),
                            Part::River(r) => sum
                                .flow
                                .add_scaled(&self.routing.releases[*r].integral(from, to), 1.),
                            Part::Machine(machine) => {
                                for &g in self.units(machine) {
                                    let columns = &self.routing.discharges.units[g];
                                    sum.flow.add_scaled(&held(layout.unit_flow(g), columns), 1.);
                                }
                            }
                        }
                    }
                    for &r in arriving {
                        sum.flow
                            .add_scaled(&self.routing.paths.arrival(r).integral(from, to), 1.);
                    }
                }
                FlowOrPower::Power(machines) => {
                    for &g in machines.iter().flat_map(|m| self.units(m)) {
                        for (t, w) in case.grid.windows(2).enumerate() {
                            let hours = w[1].min(to) - w[0].max(from);
                            if hours > 0. {
                                sum.power.push((g, t, hours));
                            }
                        }
                    }
                }
            }
        }
        // Amount that passed before the start.
        let mut past = 0.;
        if a < start {
            let courses = self
                .past(limit, quantity)
                .filter(|past| past.iter().all(|h| h.reaches(a)))
                .ok_or_else(|| {
                    Error::Input(format!(
                        "{}: a window that begins before the start needs the earlier values",
                        limit.name
                    ))
                })?;
            for history in courses {
                past += history.integral(a, b.min(start))?;
            }
        }
        if let FlowOrPower::Flow { inflow, .. } = quantity {
            let added = |a: f64, b: f64| {
                if b <= a {
                    return Ok(0.);
                }
                inflow.integral(a, b).ok_or_else(|| {
                    Error::Input(format!(
                        "{}: the added inflow needs a value throughout each window",
                        limit.name
                    ))
                })
            };
            if limit.history.is_empty() {
                past += added(a, b.min(start))?;
            }
            sum.flow.constant += added(a.max(start), b)?;
        }
        sum.flow.constant += past;
        let mut mean = Sum::default();
        mean.add(&sum, 1. / (b - a));
        let mut range = quantity.possible(&case.system, self.topology);
        if a < start {
            let past = past / (b - a);
            let share = (to - from).max(0.) / (b - a);
            range = if share > 0. {
                Bounds::new(past + share * range.min, past + share * range.max)
            } else {
                Bounds::new(past, past)
            };
        }
        Ok(Term {
            sum: mean,
            possible: range,
        })
    }

    /// Operating boundaries, and the other times when the flow changes.
    fn knots(&self, quantity: &FlowOrPower) -> Vec<f64> {
        let mut knots = self.case.grid.clone();
        let mut add = |times: &[f64]| {
            let inside = times
                .iter()
                .filter(|t| self.start() < **t && **t < self.end());
            knots.extend(inside);
        };
        if let FlowOrPower::Flow {
            through, arriving, ..
        } = quantity
        {
            for part in through {
                match part {
                    Part::Tunnel(e) => add(&self.layout.tunnel(*e).grid),
                    Part::River(r) => add(self.routing.paths.entering(*r).knots()),
                    Part::Machine(machine) => {
                        for &g in self.units(machine) {
                            add(&self.layout.unit_flow(g).grid);
                        }
                    }
                }
            }
            for &r in arriving {
                add(self.routing.paths.arrival(r).knots());
            }
        }
        crate::river::order_times(&mut knots);
        knots
    }

    /// Storage or level at an operating boundary.
    fn state(&self, limit: &Limit, stored: Stored, time: f64) -> Result<Term, Error> {
        let k = self
            .case
            .grid
            .iter()
            .position(|&t| t == time)
            .ok_or_else(|| {
                Error::Input(format!(
                    "{}: the control grid must include the time {time} at which the state is observed",
                    limit.name
                ))
            })?;
        let mut sum = Sum::default();
        match stored {
            Stored::Volume(r) => sum.storage.push((r, k, 1.)),
            Stored::Level(r) => sum.level.push((r, k, 1.)),
        }
        Ok(Term {
            sum,
            possible: stored.possible(&self.case.system),
        })
    }
}

/// Past courses whose sum is the past of a limited quantity: the history of the
/// limit, or else those of the objects, if they are known.
fn past<'a>(
    case: &'a ScheduleCase,
    plants: &[PreparedPlant],
    limit: &'a Limit,
    quantity: &FlowOrPower,
) -> Option<Vec<&'a History>> {
    if !limit.history.is_empty() {
        return Some(vec![&limit.history]);
    }
    object_histories(case, plants, quantity)
}

/// Mean of a limited quantity over the operating interval before the start,
/// where known.
pub(crate) fn previous_mean(
    case: &ScheduleCase,
    plants: &[PreparedPlant],
    limit: &Limit,
    quantity: &FlowOrPower,
) -> Result<Option<Previous>, Error> {
    let Some(past) = past(case, plants, limit, quantity) else {
        return Ok(None);
    };
    let previous = previous_sum(past.into_iter(), case.previous_hours())?;
    // Without a value of the added flow before the start, the first change is unknown.
    Ok(previous.and_then(|mut p| {
        if limit.history.is_empty()
            && let FlowOrPower::Flow { inflow, .. } = quantity
        {
            p.mean += inflow.before(case.grid[0])?;
        }
        Some(p)
    }))
}

/// Histories of the objects whose flow or power is the quantity, if all of
/// them are known. Tunnels and arrivals have none.
fn object_histories<'a>(
    case: &'a ScheduleCase,
    plants: &[PreparedPlant],
    quantity: &FlowOrPower,
) -> Option<Vec<&'a History>> {
    let s = &case.system;
    let mut known: Vec<&History> = Vec::new();
    match quantity {
        FlowOrPower::Flow {
            through, arriving, ..
        } if arriving.is_empty() => {
            for part in through {
                match part {
                    Part::Machine(machine) => {
                        let units = machine.units(plants).iter();
                        known.extend(units.map(|&g| &s.units[g].history.flow));
                    }
                    Part::River(r) => known.push(&s.rivers[*r].history),
                    Part::Tunnel(_) => return None,
                }
            }
        }
        FlowOrPower::Flow { .. } => return None,
        FlowOrPower::Power(machines) => {
            let units = machines.iter().flat_map(|m| m.units(plants));
            known.extend(units.map(|&g| &s.units[g].history.power));
        }
    }
    known.iter().all(|h| !h.is_empty()).then_some(known)
}

/// A window with its measure.
struct Assessed {
    window: [f64; 2],
    term: Term,
    /// Times between which a change accumulates, to divide it by for a rate.
    span: Option<[f64; 2]>,
}

/// Every window of a limit on a storage or level, within the horizon.
fn stored_windows(
    integrals: &Integrals<'_>,
    limit: &Limit,
    stored: Stored,
) -> Result<Vec<Assessed>, Error> {
    let grid = &integrals.case.grid;
    let (start, end) = (integrals.start(), integrals.end());
    let invalid = |message: &str| Error::Input(format!("{}: {message}", limit.name));
    let state = |time: f64| integrals.state(limit, stored, time);
    let mut found = Vec::new();
    match limit.observed() {
        Window::At(time) => {
            if start <= *time && *time <= end {
                found.push(Assessed {
                    window: [*time; 2],
                    term: state(*time)?,
                    span: None,
                });
            }
        }
        Window::Intervals => {
            for w in grid.windows(2) {
                found.push(Assessed {
                    window: [w[0], w[1]],
                    term: state(w[1])?.minus(&state(w[0])?),
                    span: Some([w[0], w[1]]),
                });
            }
        }
        Window::Periods(times) => {
            for w in times.windows(2).filter(|w| w[1] > start) {
                if w[1] > end {
                    return Err(invalid("a period must finish within the horizon"));
                }
                if w[0] < start {
                    return Err(invalid("a change of state must begin within the horizon"));
                }
                found.push(Assessed {
                    window: [w[0], w[1]],
                    term: state(w[1])?.minus(&state(w[0])?),
                    span: None,
                });
            }
        }
        // The storage range states a limit at every moment.
        Window::Always | Window::Rolling(_) => {}
    }
    Ok(found)
}

/// Every window of a limit on a flow or power that ends after the start.
fn mean_windows<'a>(
    integrals: &Integrals<'a>,
    limit: &'a Limit,
    quantity: &FlowOrPower,
) -> Result<Vec<Assessed>, Error> {
    let grid = &integrals.case.grid;
    let (start, end) = (integrals.start(), integrals.end());
    let invalid = |message: &str| Error::Input(format!("{}: {message}", limit.name));
    let measure = limit.measure;
    let mean = |a: f64, b: f64| integrals.mean(limit, quantity, a, b);
    let mut found = Vec::new();
    let mut push = |window, term, span| found.push(Assessed { window, term, span });
    match limit.observed() {
        Window::Intervals if measure == Measure::Value => {
            for w in grid.windows(2) {
                push([w[0], w[1]], mean(w[0], w[1])?, None);
            }
        }
        Window::Intervals => {
            let (case, plants) = (integrals.case, &integrals.topology.plants);
            let mut before = previous_mean(case, plants, limit, quantity)?.map(|p| {
                let mut sum = Sum::default();
                sum.flow.constant = p.mean;
                let possible = Bounds::new(p.mean, p.mean);
                (Term { sum, possible }, start - p.hours / 2.)
            });
            for w in grid.windows(2) {
                let middle = w[0] + (w[1] - w[0]) / 2.;
                if let Some((before, from)) = &before {
                    let change = mean(w[0], w[1])?.minus(before);
                    push([w[0], w[1]], change, Some([*from, middle]));
                }
                before = Some((mean(w[0], w[1])?, middle));
            }
        }
        Window::Periods(times) => {
            for (k, w) in times.windows(2).enumerate() {
                let (a, b) = (w[0], w[1]);
                // A change is one from the period before.
                let first = match measure {
                    Measure::Change if k == 0 => continue,
                    Measure::Change => times[k - 1],
                    _ => a,
                };
                if b <= start {
                    continue;
                }
                if b > end {
                    return Err(invalid("a period must finish within the horizon"));
                }
                if matches!(quantity, FlowOrPower::Power(_))
                    && [first, a, b]
                        .iter()
                        .any(|t| *t > start && *t < end && !grid.contains(t))
                {
                    return Err(invalid(
                        "the control grid must include the periods of power",
                    ));
                }
                let term = match measure {
                    Measure::Value => mean(a, b)?,
                    _ => mean(a, b)?.minus(&mean(first, a)?),
                };
                push([a, b], term, None);
            }
        }
        // The mean over the last hours is piecewise linear in time while the
        // quantity is held. It bends where either edge of the window passes a
        // change. A dispersed wave is observed at the ends of its pieces.
        Window::Rolling(hours) => {
            let past = integrals.past(limit, quantity).unwrap_or_default();
            let changes = integrals.knots(quantity);
            let mut knots = changes.clone();
            knots.extend(
                past.iter()
                    .flat_map(|h| &h.times)
                    .chain(&changes)
                    .map(|t| t + hours)
                    .filter(|t| start < *t && *t < end),
            );
            crate::river::order_times(&mut knots);
            for time in knots {
                if measure == Measure::Value {
                    if time > start {
                        push([time - hours, time], mean(time - hours, time)?, None);
                    }
                    continue;
                }
                let average = mean(time - hours, time)?;
                // Compare with the interval on each side of the moment.
                let next = grid.partition_point(|t| *t <= time);
                let mut intervals = vec![next.clamp(1, grid.len() - 1)];
                if time > start && time < end && grid[next - 1] == time {
                    intervals.push(next - 1);
                }
                for k in intervals {
                    let change = mean(grid[k - 1], grid[k])?.minus(&average);
                    push([time - hours, time], change, None);
                }
            }
        }
        // The range of the object states a limit at every moment.
        Window::Always | Window::At(_) => {}
    }
    Ok(found)
}

impl LimitEquations {
    pub fn new(
        case: &ScheduleCase,
        routing: &Routing,
        topology: &crate::model::Topology,
        operating: &OperatingData,
        layout: &HydraulicLayout,
    ) -> Result<Self, Error> {
        let integrals = Integrals {
            case,
            routing,
            layout,
            topology,
            operating,
        };
        let limits = &operating.limits;
        let mut data = Self {
            names: limits.iter().map(|l| l.input.name.clone()).collect(),
            ..Default::default()
        };
        for (i, limit) in limits.iter().enumerate() {
            let input = &limit.input;
            let mut recorded = None;
            match (&limit.measured, limit.place) {
                (Measured::FlowOrPower(quantity), place) => {
                    recorded = record(&integrals, input, quantity)?;
                    if let Place::Moments(stream) = place {
                        data.observe_moments(&integrals, i, limit, stream);
                    } else {
                        let windows = mean_windows(&integrals, input, quantity)?;
                        data.observe(case, i, limit, windows)?;
                    }
                }
                (Measured::Stored(stored), Place::Windows) => {
                    let windows = stored_windows(&integrals, input, *stored)?;
                    data.observe(case, i, limit, windows)?;
                }
                (_, Place::Windows | Place::Moments(_)) => {
                    unreachable!("only a flow, power, storage or level has windows")
                }
                // Ranges and equations of the objects impose the others.
                (_, Place::Narrowing | Place::LevelRange(_) | Place::Head | Place::OpenGates) => {}
            }
            data.recorded.push(recorded);
        }
        for (r, river) in operating.river_states.iter().enumerate() {
            let Some(river) = river else { continue };
            let intervals = case.grid.windows(2);
            data.rivers.push(RiverRows {
                river: r,
                rates: intervals
                    .map(|w| {
                        let volume = routing.releases[r].integral(w[0], w[1]);
                        volume.scaled(1. / (w[1] - w[0]))
                    })
                    .collect(),
                capacity: operating.river_capacity[r].clone(),
                minimum: river.minimum,
            });
        }
        let finite = |f: &LinearForm| {
            f.constant.is_finite() && f.coefficients.values().all(|c| c.is_finite())
        };
        for o in &data.observations {
            let costs =
                o.sides.iter().flatten().all(|s| {
                    (s.cost * o.scale).is_finite() && (s.bound.is_finite() || s.cost == 0.)
                });
            if !finite(&o.sum.flow) || !costs {
                return Err(Error::Input(format!(
                    "{}: the mean or its cost exceeds finite arithmetic",
                    data.names[o.limit]
                )));
            }
        }
        Ok(data)
    }

    fn observe(
        &mut self,
        case: &ScheduleCase,
        index: usize,
        limit: &ResolvedLimit,
        windows: Vec<Assessed>,
    ) -> Result<(), Error> {
        let imposed = limit.place == Place::Windows;
        let invalid = |message: &str| Error::Input(format!("{}: {message}", limit.input.name));
        let is_rate = limit.input.measure == Measure::Rate;
        let scale = match limit.measured {
            Measured::Stored(Stored::Volume(r)) => {
                let range = case.system.reservoirs[r].storage;
                (range.max - range.min).max(1.)
            }
            Measured::Stored(Stored::Level(_)) => HEAD,
            _ => FLOW,
        };
        for assessed in windows {
            let [a, b] = assessed.window;
            let span = assessed.span.filter(|_| is_rate);
            let Term { sum, possible } = assessed.term;
            // A price applies to m³, MWh or a change.
            let amount = match (&limit.measured, limit.input.measure) {
                (Measured::FlowOrPower(FlowOrPower::Flow { .. }), Measure::Value) => {
                    3600. * (b - a)
                }
                (Measured::FlowOrPower(FlowOrPower::Power(_)), Measure::Value) => b - a,
                _ => 1.,
            };
            let mean = |series: &crate::Series| {
                if a == b {
                    series.at(a)
                } else {
                    series.integral(a, b).map(|v| v / (b - a))
                }
            };
            let mut sides = [None, None];
            for (k, side) in limit.input.sides().into_iter().enumerate() {
                // The rate of power has an allowance for starts and stops.
                let power = matches!(limit.measured, Measured::FlowOrPower(FlowOrPower::Power(_)));
                let reported = imposed || !(is_rate && power);
                let Some(side) = side.filter(|_| reported) else {
                    continue;
                };
                let bound = match span {
                    Some([from, to]) => side.value.integral(from, to),
                    None => mean(&side.value),
                };
                let Some(bound) = bound.filter(|v| v.is_finite()) else {
                    continue;
                };
                let price = match &side.price {
                    Some(price) => mean(price)
                        .ok_or_else(|| invalid("a price needs a value throughout each window"))?,
                    None => 0.,
                };
                let idle = [possible.min, possible.max][k];
                let beyond = [bound - possible.max, possible.min - bound][k] > PHYSICAL * scale;
                if imposed
                    && beyond
                    && price == 0.
                    && limit.input.measure == Measure::Value
                    && limit.when.is_none()
                {
                    return Err(invalid("no possible value meets the limit"));
                }
                if limit.when.is_some() && !idle.is_finite() {
                    return Err(invalid("the quantity has no greatest value while stopped"));
                }
                sides[k] = Some(Side {
                    bound,
                    idle: [idle.min(bound), idle.max(bound)][k],
                    cost: price * amount,
                    allowance: if price > 0. {
                        side.allowance.unwrap_or(f64::INFINITY)
                    } else {
                        0.
                    },
                });
            }
            let when = match limit.when {
                Some(State::Running(machine)) => Some((
                    machine,
                    case.grid.iter().position(|&t| t == a).expect("an interval"),
                )),
                _ => None,
            };
            let hours = span.map_or(1., |[from, to]| to - from);
            self.observations.push(Observation {
                limit: index,
                window: assessed.window,
                reported: match limit.input.observed() {
                    Window::Intervals => a,
                    _ => b,
                },
                hours,
                sum,
                sides,
                when,
                scale,
                possible,
                imposed,
            });
        }
        Ok(())
    }

    /// A tunnel has one flow in each hydraulic step. River flow is observed at
    /// its knots, from both sides of a jump. [`Self::residual_between`] also
    /// finds extrema between the knots.
    fn observe_moments(
        &mut self,
        integrals: &Integrals<'_>,
        index: usize,
        limit: &ResolvedLimit,
        stream: Stream,
    ) {
        let case = integrals.case;
        let nt = case.intervals();
        let bounds: Vec<_> = case.grid[..nt].iter().map(|&t| limit.bounds(t)).collect();
        let (river, arriving) = match stream {
            Stream::Tunnel(e) => {
                let mesh = integrals.layout.tunnel(e);
                let columns = &integrals.routing.discharges;
                let intervals = &integrals.operating.tunnels[e];
                self.rows.extend((0..mesh.dt.len()).filter_map(|k| {
                    let bounds = bounds[mesh.interval[k]];
                    let capacity = intervals[mesh.interval[k]].capacity;
                    // The capacity may already state the limit.
                    (bounds.min > -capacity || bounds.max < capacity).then(|| Row {
                        limit: index,
                        time: mesh.grid[k],
                        expression: LinearForm::variable(columns.tunnel(e, k), 1.),
                        bounds,
                    })
                }));
                return;
            }
            Stream::Entering(r) => (r, false),
            Stream::Arriving(r) => (r, true),
        };
        let paths = &integrals.routing.paths;
        let wave = if arriving {
            paths.arrival(river)
        } else {
            paths.entering(river)
        };
        // The capacity already bounds the release from above.
        let limited = |b: Bounds| b.min > 0. || (arriving && b.max.is_finite());
        if bounds.iter().any(|&b| limited(b)) {
            self.rows
                .extend(wave_rows(case, index, wave, &bounds).filter(|r| limited(r.bounds)));
        }
        self.moments.push(Moments {
            limit: index,
            river,
            arriving,
            bounds,
        });
    }

    pub fn needs_level(&self, reservoir: usize) -> bool {
        self.observations
            .iter()
            .filter(|o| o.imposed)
            .any(|o| o.sum.level.iter().any(|&(r, ..)| r == reservoir))
    }

    /// Impose the limits and return the cost of deviations. `reference` holds
    /// the columns of a starting point.
    pub fn constrain<'m>(
        &self,
        model: &'m oximo::Model,
        variables: &LimitVariables<'_, 'm>,
        reference: Option<&[f64]>,
    ) -> Result<Expr<'m>, crate::Error> {
        use oximo::prelude::*;
        let LimitVariables {
            columns,
            power,
            storage,
            level,
            on,
            plant_on,
            zero,
            bounded,
        } = *variables;
        for row in &self.rows {
            let value = linear_expression(&row.expression, columns, zero) / FLOW;
            if row.bounds.min.is_finite() {
                constraint!(model, value >= row.bounds.min / FLOW);
            }
            if row.bounds.max.is_finite() {
                constraint!(model, value <= row.bounds.max / FLOW);
            }
        }
        let imposed: Vec<&Observation> = self.observations.iter().filter(|o| o.imposed).collect();
        // One deviation for each priced side, or for both together.
        let priced: usize = imposed
            .iter()
            .map(|o| {
                if o.absolute().is_some() {
                    return 1;
                }
                let buys = |k: &usize| {
                    o.sides[*k].is_some_and(|s| s.cost > 0.) && o.linear_cost(*k).is_none()
                };
                (0..2).filter(buys).count()
            })
            .sum();
        variable!(model, deviation[k in 0..priced] >= 0.);
        let mut next = 0;
        let mut cost = zero;
        for o in imposed {
            let flow = linear_expression(&o.sum.flow, columns, zero);
            let value = o.sum.value(flow, power, storage, level) / o.scale;
            let known = reference
                .filter(|_| {
                    o.sum.power.is_empty() && o.sum.storage.is_empty() && o.sum.level.is_empty()
                })
                .map(|columns| o.sum.flow.value(columns));
            let below = |bound: f64| (bound - o.possible.min).max(0.);
            let above = |bound: f64| (o.possible.max - bound).max(0.);
            let mut buy = |distance: Option<f64>, allowance: f64, most: f64| {
                let slack = deviation[[next]];
                next += 1;
                let limit = if bounded {
                    allowance.min(most)
                } else {
                    allowance
                };
                if limit.is_finite() {
                    model.set_bounds(slack, 0., limit / o.scale)?;
                }
                if let Some(distance) = distance {
                    model.set_initial(slack, distance.clamp(0., allowance) / o.scale)?;
                }
                Ok::<_, crate::Error>(slack)
            };
            if let Some(side) = o.absolute() {
                let most = below(side.bound).max(above(side.bound));
                let slack = buy(known.map(|x| (x - side.bound).abs()), side.allowance, most)?;
                constraint!(model, slack >= value - side.bound / o.scale);
                constraint!(model, slack >= side.bound / o.scale - value);
                cost = cost + slack * (o.scale * side.cost);
                continue;
            }
            if let [Some(a), Some(b)] = o.sides
                && a.bound == b.bound
                && a.cost == 0.
                && b.cost == 0.
                && o.when.is_none()
            {
                constraint!(model, value == a.bound / o.scale);
                continue;
            }
            let state = o.when.map(|(machine, t)| match machine {
                Machine::Unit(g) => on[g][t],
                Machine::Plant(p) => plant_on[p][t],
            });
            for (k, side) in o.sides.iter().enumerate() {
                let Some(side) = side else { continue };
                let sign = [1., -1.][k];
                if let Some(slope) = o.linear_cost(k) {
                    cost = cost + (value * o.scale - side.bound) * slope;
                    continue;
                }
                let slack = if side.cost > 0. {
                    let distance = known.map(|x| sign * (side.bound - x));
                    let most = [below(side.bound), above(side.bound)][k];
                    let slack = buy(distance, side.allowance, most)?;
                    cost = cost + slack * (o.scale * side.cost);
                    zero + slack
                } else {
                    zero
                };
                let bound = match state {
                    Some(on) => on * ((side.bound - side.idle) / o.scale) + side.idle / o.scale,
                    None => zero + side.bound / o.scale,
                };
                constraint!(model, (value - bound) * sign + slack >= 0.);
            }
        }
        Ok(cost)
    }

    /// Outcome of every limit, their total cost, and the greatest scaled
    /// violation beyond what may be bought.
    pub fn assess(
        &self,
        case: &ScheduleCase,
        values: &LimitValues<'_>,
        plants: &[PreparedPlant],
        seen: &mut Breaches,
    ) -> (Vec<LimitOutcome>, f64) {
        let levels: Vec<Vec<f64>> = case
            .system
            .reservoirs
            .iter()
            .zip(values.storage)
            .map(|(r, row)| row.iter().map(|&v| r.level.trial_level(v)).collect())
            .collect();
        let measured: Vec<f64> = self
            .observations
            .iter()
            .map(|o| {
                let flow = o.sum.flow.value(values.columns);
                o.sum.value(flow, values.power, values.storage, &levels)
            })
            .collect();
        let (outcomes, mut excess) = self.outcomes(&measured, values.commitment, plants, seen);
        for row in &self.rows {
            let value = row.expression.value(values.columns);
            let subject = Subject::Limit(row.limit);
            excess = excess.max(seen.outside(subject, row.time, value, row.bounds, FLOW));
        }
        for river in &self.rivers {
            for (rate, &time) in river.rates.iter().zip(&case.grid) {
                let q = rate.value(values.columns);
                let relative = if q.is_finite() {
                    q.abs().min((river.minimum - q).max(0.)) / river.minimum.max(1.)
                } else {
                    f64::INFINITY
                };
                let subject = Subject::Flow(Part::River(river.river));
                excess =
                    excess.max(seen.found(subject, time, Some(q), q - river.minimum, relative));
            }
        }
        (outcomes, excess)
    }

    /// Outcomes for given values of the observations.
    fn outcomes(
        &self,
        measured: &[f64],
        commitment: &[Vec<bool>],
        plants: &[PreparedPlant],
        seen: &mut Breaches,
    ) -> (Vec<LimitOutcome>, f64) {
        let mut outcomes: Vec<LimitOutcome> = self
            .names
            .iter()
            .map(|name| LimitOutcome {
                name: name.clone(),
                ..Default::default()
            })
            .collect();
        let mut excess = 0_f64;
        for (o, &value) in self.observations.iter().zip(measured) {
            let distances = o.distances(value, o.applies(commitment, plants));
            let outcome = &mut outcomes[o.limit];
            let (subject, time) = (Subject::Limit(o.limit), o.reported);
            for ((side, distance), sign) in o.sides.iter().zip(distances).zip([-1., 1.]) {
                let Some(side) = side else { continue };
                outcome.cost += side.cost * distance;
                if o.imposed {
                    let beyond = (distance - side.allowance).max(0.);
                    let amount = sign * beyond / o.hours;
                    excess = excess.max(seen.note(subject, time, amount, beyond / o.scale));
                }
            }
            if !value.is_finite() {
                excess = seen.note(subject, time, value, f64::INFINITY);
            }
            outcome.windows.push(o.window);
            outcome.values.push(value / o.hours);
            outcome
                .deviations
                .push((distances[1] - distances[0]) / o.hours);
        }
        (outcomes, excess)
    }

    /// Cost of a plan on another partition of time, from the values that it
    /// reports. The windows of priced limits do not depend on the partition.
    pub fn reported_cost(
        &self,
        reported: &[LimitOutcome],
        commitment: &[Vec<bool>],
        plants: &[PreparedPlant],
    ) -> Result<f64, Error> {
        let mut next = vec![0; self.names.len()];
        let mut cost = 0.;
        for o in &self.observations {
            let k = next[o.limit];
            next[o.limit] += 1;
            if o.sides.iter().flatten().all(|s| s.cost == 0.) {
                continue;
            }
            let value = reported
                .get(o.limit)
                .filter(|r| r.windows.get(k) == Some(&o.window))
                .and_then(|r| r.values.get(k))
                .map(|v| v * o.hours)
                .filter(|v| v.is_finite())
                .ok_or_else(|| {
                    Error::Input(format!(
                        "{}: the schedule does not report this limit of the case",
                        self.names[o.limit]
                    ))
                })?;
            let on = o.applies(commitment, plants);
            let distances = o.distances(value, on);
            cost += (o.sides.iter().zip(distances))
                .map(|(side, distance)| side.map_or(0., |s| s.cost * distance))
                .sum::<f64>();
        }
        Ok(cost)
    }

    /// Greatest violation by river flow at any moment.
    pub fn residual_between(
        &self,
        case: &ScheduleCase,
        routing: &Routing,
        columns: &[f64],
        seen: &mut Breaches,
    ) -> f64 {
        let mut residual = 0_f64;
        for moments in &self.moments {
            for (w, &bounds) in case.grid.windows(2).zip(&moments.bounds) {
                residual = residual.max(routing.paths.flow_residual(
                    (moments.river, moments.arriving),
                    [w[0], w[1]],
                    (bounds, FLOW),
                    columns,
                    Subject::Limit(moments.limit),
                    seen,
                ));
            }
        }
        residual
    }

    /// On-state flow bounds and exact linear transition equations. The same
    /// rows accept binary states or prescribed nonlinear states.
    pub fn constrain_states<'a>(
        &self,
        model: &oximo::Model,
        operating: &OperatingData,
        columns: &[Expr<'a>],
        on: &[Vec<Expr<'a>>],
        starts: &[Vec<Expr<'a>>],
        zero: Expr<'a>,
    ) -> Expr<'a> {
        use oximo::prelude::*;
        let mut cost = zero;
        for river in &self.rivers {
            let k = river.river;
            let data = operating.river_states[river.river].as_ref().unwrap();
            let states = &data.states;
            hold_states(model, states, &on[k], zero);
            for t in 0..river.rates.len() {
                let scale = river.capacity[t].max(river.minimum).max(1.);
                let q = linear_expression(&river.rates[t], columns, zero) / scale;
                let state = on[k][t];
                let start = starts[k][t];
                let prior = if t == 0 {
                    zero + f64::from(states.initial.on)
                } else {
                    on[k][t - 1]
                };
                if let Some(fixed) = data.forced[t] {
                    constraint!(model, state == f64::from(fixed));
                }
                constraint!(model, q >= state * (river.minimum / scale));
                constraint!(model, q <= state * (river.capacity[t] / scale));
                constraint!(model, start >= state - prior);
                constraint!(model, start <= state);
                constraint!(model, start <= 1. - prior);
                let stop = start - state + prior;
                cost = cost + start * states.startup_cost[t] + stop * states.shutdown_cost[t];
            }
        }
        cost
    }
}

/// Flow of the wave at its knots, from each side.
fn wave_rows<'a>(
    case: &'a ScheduleCase,
    limit: usize,
    wave: &'a RiverWave,
    bounds: &'a [Bounds],
) -> impl Iterator<Item = Row> + 'a {
    let (start, end) = (case.grid[0], *case.grid.last().unwrap());
    let mut knots = case.grid.clone();
    knots.extend(wave.knots().iter().filter(|t| start < **t && **t < end));
    crate::river::order_times(&mut knots);
    knots.into_iter().flat_map(move |time| {
        [TimeSide::Left, TimeSide::Right]
            .into_iter()
            .filter(move |side| match side {
                TimeSide::Left => time > start,
                TimeSide::Right => time < end,
            })
            .map(move |side| {
                let t = case.grid.partition_point(|v| match side {
                    TimeSide::Left => *v < time,
                    TimeSide::Right => *v <= time,
                });
                Row {
                    limit,
                    time,
                    expression: wave.form_at(time, side),
                    bounds: bounds[t - 1],
                }
            })
    })
}

/// Mean flow in consecutive pieces of the horizon, if a continued case needs
/// it. The pieces end where the flow bends and where windows begin or end, so
/// that their means give the same integrals over every window as the flow.
fn record<'a>(
    integrals: &Integrals<'a>,
    limit: &'a Limit,
    quantity: &FlowOrPower,
) -> Result<Option<Vec<Piece>>, Error> {
    let FlowOrPower::Flow {
        through, arriving, ..
    } = quantity
    else {
        return Ok(None);
    };
    let derived = arriving.is_empty() && !through.iter().any(|p| matches!(p, Part::Tunnel(_)));
    let mut times = match limit.observed() {
        Window::Periods(times) => times.clone(),
        Window::Rolling(hours) => {
            let knots = integrals.knots(quantity);
            knots
                .iter()
                .map(|t| t - hours)
                .chain(knots.clone())
                .collect()
        }
        // The given past must reach the new start, whether it is used or not.
        _ if limit.measure != Measure::Value || !limit.history.is_empty() => {
            vec![]
        }
        _ => return Ok(None),
    };
    if derived && limit.history.is_empty() {
        return Ok(None);
    }
    let (start, end) = (integrals.start(), integrals.end());
    times.retain(|t| start < *t && *t < end);
    times.extend(&integrals.case.grid);
    crate::river::order_times(&mut times);
    times
        .windows(2)
        .map(|w| {
            Ok(Piece {
                window: [w[0], w[1]],
                mean: integrals.mean(limit, quantity, w[0], w[1])?.sum.flow,
            })
        })
        .collect::<Result<_, _>>()
        .map(Some)
}

/// Mean flow over some hours.
pub(crate) struct Piece {
    pub window: [f64; 2],
    pub mean: LinearForm,
}

// Unit and aggregate operating equations shared by commitment and dispatch.

pub(crate) struct OperatingExpressions<'a> {
    /// Electrical power in MW. The commitment model supplies a power variable
    /// enclosed by physical limits. Dispatch supplies power from the exact law.
    pub power: Vec<Vec<Expr<'a>>>,
    pub flow: Vec<Vec<Expr<'a>>>,
    pub on: Vec<Vec<Expr<'a>>>,
    pub starts: Vec<Vec<Expr<'a>>>,
    pub stops: Vec<Vec<Expr<'a>>>,
    pub plant_on: Vec<Vec<Expr<'a>>>,
}

/// Hold every state for its least time.
pub(crate) fn hold_states<'a>(m: &Model, states: &States, on: &[Expr<'a>], zero: Expr<'a>) {
    for row in &states.least_times {
        let terms = row.coefficients.iter();
        let lhs = terms.fold(zero, |sum, &(t, a)| sum + on[t] * a);
        constraint!(m, lhs >= row.rhs);
    }
}

pub(crate) fn constrain(
    m: &Model,
    case: &ScheduleCase,
    topology: &Topology,
    operating: &OperatingData,
    variables: &OperatingExpressions<'_>,
) {
    let OperatingExpressions {
        power,
        flow,
        on,
        starts,
        stops,
        plant_on,
    } = variables;
    for output in operating.outputs(topology) {
        let members = &output.members;
        let zero = power[members[0]][0] * 0.;
        let total =
            |rows: &[Vec<_>], t: usize| members.iter().fold(zero, |sum, &g| sum + rows[g][t]);
        let [scale_q, scale_p] = output.scales(&case.system.units);
        let running = match output.machine {
            Machine::Unit(g) => &on[g],
            Machine::Plant(p) => &plant_on[p],
        };
        hold_states(m, output.states, running, zero);
        for (t, limits) in output.intervals.iter().enumerate() {
            let (q, p) = (total(flow, t), total(power, t));
            if let Some(fixed) = limits.forced {
                constraint!(m, running[t] == if fixed { 1. } else { 0. });
            }
            if let Some(fixed) = limits.fixed_power {
                constraint!(m, p / scale_p == fixed / scale_p);
            }
            if let Some(fixed) = limits.fixed_flow {
                constraint!(m, q / scale_q == fixed / scale_q);
            }
            // The machine equations keep a unit in its range at every step.
            if let Machine::Plant(_) = output.machine {
                constraint!(m, q / scale_q >= running[t] * (limits.flow.min / scale_q));
                constraint!(m, p / scale_p >= running[t] * (limits.power.min / scale_p));
                constraint!(m, q / scale_q <= limits.flow.max / scale_q);
                constraint!(m, p / scale_p <= limits.power.max / scale_p);
            }

            let before = |rows: &[Vec<_>], previous: Option<Previous>| match t {
                0 => previous.map(|value| zero + value.mean),
                _ => Some(total(rows, t - 1)),
            };
            if let Some(prior) = before(flow, output.previous.flow) {
                let change = (q - prior) / scale_q;
                if let Some(up) = limits.flow_change.up {
                    constraint!(m, change <= up / scale_q);
                }
                if let Some(down) = limits.flow_change.down {
                    constraint!(m, -change <= down / scale_q);
                }
            }
            // Nonnegative power and the two interval upper bounds already
            // imply any looser ramp, even before the nonnegative allowance
            // for starting or stopping units.
            if let Some(prior) = before(power, output.previous.power) {
                let previous_max = match t {
                    0 => output.previous.power.unwrap().mean,
                    _ => output.intervals[t - 1].power.max,
                };
                let change = (p - prior) / scale_p;
                let jump = |moves: &[Vec<_>], least: fn(&OutputInterval) -> f64| {
                    members.iter().fold(zero, |sum, &g| {
                        sum + moves[g][t] * least(&operating.units[g][t])
                    })
                };
                if let Some(up) = limits.power_change.up.filter(|&v| v < limits.power.max) {
                    let allowance = jump(starts, |unit| unit.power.min);
                    constraint!(m, change <= (up + allowance) / scale_p);
                }
                if let Some(down) = limits.power_change.down.filter(|&v| v < previous_max) {
                    let allowance = jump(stops, |unit| unit.stopping_power_min);
                    constraint!(m, -change <= (down + allowance) / scale_p);
                }
            }
        }
    }
    // Each group's maximum on-state plus every competing group's maximum is <=1.
    // Pairwise rows avoid adding an integer variable for a derived mode indicator.
    for rule in &topology.exclusions {
        for (i, a) in rule.iter().enumerate() {
            for b in &rule[..i] {
                for &g in a {
                    for &h in b {
                        for (&a, &b) in on[g].iter().zip(&on[h]) {
                            constraint!(m, a + b <= 1.);
                        }
                    }
                }
            }
        }
    }
}
