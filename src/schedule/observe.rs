//! What a limit without bounds reports of a schedule, in any window.
//!
//! Each object's course comes from the schedule on its own time steps: flow
//! and power held in each step, storage and level at the step edges joined by
//! straight lines. The measures are those of the limits:
//!
//! ```text
//!   value   mean ∫ₐᵇ x dt / (b − a) of flow, power and head; x(a) of a state
//!   change  x(b) − x(a), or the mean less that of the window before it
//!   rate    the change per hour, between interval middles for a mean
//!   range   max x − min x on [a, b], at the step edges
//! ```

use crate::model::Node;
use crate::operation::history::previous_sum;
use crate::operation::limit_equations::object_histories;
use crate::operation::limits::{
    FlowOrPower, Machine, Measured, Part, Stored, measured, validate_values,
};
use crate::{Error, Limit, LimitOutcome, Measure, Quantity, Schedule, ScheduleCase, Window};

/// Values held between edges, hours, or at the edges when there are as many.
struct Course {
    edges: Vec<f64>,
    values: Vec<f64>,
}

impl Course {
    fn new(edges: &[f64], values: &[f64]) -> Self {
        let (edges, values) = (edges.to_vec(), values.to_vec());
        Self { edges, values }
    }
    fn pointwise(&self) -> bool {
        self.edges.len() == self.values.len()
    }
    /// The value at `t`, held from `t` on, or held until `t` if `before`.
    fn at(&self, t: f64, before: bool) -> f64 {
        let (e, v) = (&self.edges, &self.values);
        let k = e.partition_point(|&x| x < t || (!before && x == t));
        let k = k.clamp(1, e.len() - 1) - 1;
        if !self.pointwise() {
            return v[k];
        }
        // Exact at both ends of a step.
        let share = ((t - e[k]) / (e[k + 1] - e[k])).clamp(0., 1.);
        (1. - share) * v[k] + share * v[k + 1]
    }
    /// `∫ₐᵇ x dt`, exact for held steps and straight lines.
    fn integral(&self, a: f64, b: f64) -> f64 {
        let steps = self.edges.windows(2).zip(0..);
        steps
            .map(|(w, k)| match (w[0].max(a), w[1].min(b)) {
                (from, to) if to <= from => 0.,
                (from, to) if self.pointwise() => {
                    (to - from) * (self.at(from, false) + self.at(to, false)) / 2.
                }
                (from, to) => (to - from) * self.values[k],
            })
            .sum()
    }
}

/// `Σ factor · course`. Each term keeps its own steps, and so its jumps.
struct Sum(Vec<(f64, Course)>);

impl Sum {
    fn at(&self, t: f64, before: bool) -> f64 {
        self.0.iter().map(|(f, c)| f * c.at(t, before)).sum()
    }
    fn mean(&self, a: f64, b: f64) -> f64 {
        let integral: f64 = self.0.iter().map(|(f, c)| f * c.integral(a, b)).sum();
        if a == b {
            self.at(a, false)
        } else {
            integral / (b - a)
        }
    }
    fn edges(&self) -> Vec<f64> {
        let mut edges: Vec<f64> = self.0.iter().flat_map(|(_, c)| c.edges.clone()).collect();
        edges.sort_by(f64::total_cmp);
        edges.dedup();
        edges
    }
    fn pointwise(&self) -> bool {
        self.0.iter().any(|(_, c)| c.pointwise())
    }
    /// Greatest less least value on `[a, b]`: from `a`, on both sides of the
    /// edges within, and until `b`. NaN if any value is.
    fn range(&self, a: f64, b: f64) -> f64 {
        let inside = self.edges().into_iter().filter(|t| a < *t && *t < b);
        let sides = inside.flat_map(|t| [self.at(t, true), self.at(t, false)]);
        let values: Vec<f64> = sides.chain([self.at(a, false), self.at(b, true)]).collect();
        let (low, high) = values
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| {
                (l.min(v), h.max(v))
            });
        if values.iter().any(|v| v.is_nan()) {
            f64::NAN
        } else {
            high - low
        }
    }
}

/// The course of a quantity on the schedule.
fn course(
    case: &ScheduleCase,
    plant_units: &[Vec<usize>],
    s: &Schedule,
    limit: &Limit,
    measured: &Measured,
) -> Result<Sum, Error> {
    let (system, time, grid) = (&case.system, &s.time, &case.grid);
    let intervals = grid.len() - 1;
    let running = |units: &[usize]| -> Result<Course, Error> {
        let on = s.controls()?.commitment;
        let any = |t| f64::from(units.iter().any(|&g| on[g][t]));
        Ok(Course::new(
            grid,
            &(0..intervals).map(any).collect::<Vec<_>>(),
        ))
    };
    let level = |n: usize| match system.nodes().node(n) {
        Node::Reservoir(r) => {
            let curve = &system.reservoirs[r].level;
            let levels: Vec<f64> = s.storage[r].iter().map(|&v| curve.trial_level(v)).collect();
            Course::new(time.node(n), &levels)
        }
        Node::Junction(_) => Course::new(time.node(n), &s.head[n]),
        Node::Boundary(b) => {
            let head = &system.boundaries[b].head;
            let held: Vec<f64> = grid
                .windows(2)
                .map(|w| head.at(w[0]).unwrap_or(f64::NAN))
                .collect();
            Course::new(grid, &held)
        }
    };
    let flow = |part: Part| match part {
        Part::Machine(Machine::Unit(g)) => Course::new(time.unit_flow(g), &s.unit_flow[g]),
        Part::Machine(Machine::Plant(p)) => Course::new(time.plant(p), &s.plant_flow[p]),
        Part::Tunnel(e) => Course::new(time.tunnel(e), &s.tunnel_flow[e]),
        Part::River(r) => Course::new(time.river_arrival(r), &s.river_release[r]),
    };
    let power = |machine: Machine| match machine {
        Machine::Unit(g) => Course::new(time.unit_power(g), &s.unit_power[g]),
        Machine::Plant(p) => Course::new(time.plant(p), &s.plant_power[p]),
    };
    let one = |course| Ok(vec![(1., course)]);
    let terms: Result<Vec<(f64, Course)>, Error> = match measured {
        Measured::FlowOrPower(FlowOrPower::Flow {
            through,
            arriving,
            inflow,
        }) => {
            let mut terms: Vec<_> = through.iter().map(|&p| (1., flow(p))).collect();
            for &r in arriving {
                let edges = time.river_arrival(r);
                let volumes = s.river_arrival_volume[r].iter().zip(edges.windows(2));
                let rates: Vec<f64> = volumes.map(|(v, t)| v / (3600. * (t[1] - t[0]))).collect();
                terms.push((1., Course::new(edges, &rates)));
            }
            let mean = |w: &[f64]| Some(inflow.integral(w[0], w[1])? / (w[1] - w[0]));
            let means: Option<Vec<f64>> = grid.windows(2).map(mean).collect();
            let message = "the added inflow needs a value throughout the horizon";
            let means = means.ok_or_else(|| Error::Input(format!("{}: {message}", limit.name)))?;
            terms.push((1., Course::new(grid, &means)));
            Ok(terms)
        }
        Measured::FlowOrPower(FlowOrPower::Power(machines)) => {
            Ok(machines.iter().map(|&m| (1., power(m))).collect())
        }
        Measured::Stored(Stored::Volume(r)) => one(Course::new(time.node(*r), &s.storage[*r])),
        Measured::Stored(Stored::Level(n)) | Measured::NodeHead(n) => one(level(*n)),
        Measured::Head(from, to) => Ok(vec![(1., level(*from)), (-1., level(*to))]),
        Measured::Opening(e) => one(Course::new(grid, &s.controls()?.tunnel_opening[*e])),
        Measured::OpenGates(tunnels) => {
            let opening = s.controls()?.tunnel_opening;
            let open = |t| tunnels.iter().filter(|&&e| opening[e][t] > 0.).count() as f64;
            one(Course::new(
                grid,
                &(0..intervals).map(open).collect::<Vec<_>>(),
            ))
        }
        Measured::Running(machine) => one(running(machine.units(plant_units))?),
        Measured::Flowing(r) => {
            let flow = flow(Part::River(*r));
            let on: Vec<f64> = flow.values.iter().map(|&q| f64::from(q > 0.)).collect();
            one(Course::new(&flow.edges, &on))
        }
    };
    Ok(Sum(terms?))
}

/// What a limit without bounds reports of a schedule of the case, in any
/// window within the horizon. A boundary has a level too.
pub(crate) fn observe(
    case: &ScheduleCase,
    plant_units: &[Vec<usize>],
    schedule: &Schedule,
    limit: &Limit,
) -> Result<LimitOutcome, Error> {
    let invalid = |message: String| Error::Input(format!("{}: {message}", limit.name));
    let s = &case.system;
    let found = measured(case, &limit.quantity).or_else(|message| match &limit.quantity {
        Quantity::Level(name) => (s.boundaries.iter().position(|b| b.name == *name))
            .map(|i| Measured::NodeHead(s.nodes().boundary(i)))
            .ok_or(message),
        _ => Err(message),
    });
    let found = found.map_err(invalid)?;
    validate_values(case, limit).map_err(invalid)?;
    let x = course(case, plant_units, schedule, limit, &found)?;
    let (grid, window, rate) = (&case.grid, limit.observed(), limit.measure == Measure::Rate);
    let (start, end) = (grid[0], grid[grid.len() - 1]);
    let pairs =
        |times: &[f64]| -> Vec<[f64; 2]> { times.windows(2).map(|w| [w[0], w[1]]).collect() };
    let mut windows = match window {
        Window::Always if x.pointwise() => x.edges().iter().map(|&t| [t, t]).collect(),
        Window::Always => pairs(&x.edges()),
        Window::Intervals => pairs(grid),
        Window::Periods(times) => pairs(times),
        Window::At(t) => vec![[*t, *t]],
        Window::Rolling(_) => return Err(invalid("a rolling window is not read".into())),
    };
    if windows.iter().any(|&[a, b]| a < start || b > end) {
        return Err(invalid("a window lies outside the schedule".into()));
    }
    if *window == Window::Always && limit.measure != Measure::Value {
        return Err(invalid("a course is read by its value".into()));
    }
    // A held state changes from one window to the next, as a mean does.
    let measured_rate = match &found {
        Measured::FlowOrPower(rate) => Some(rate),
        _ => None,
    };
    let means = measured_rate.is_some();
    let held = means || (!x.pointwise() && limit.measure != Measure::Value);
    let values = match limit.measure {
        Measure::Value if *window == Window::Always => {
            windows.iter().map(|w| x.at(w[0], false)).collect()
        }
        Measure::Value if means || matches!(found, Measured::Head(..)) => {
            windows.iter().map(|&[a, b]| x.mean(a, b)).collect()
        }
        Measure::Value => windows.iter().map(|w| x.at(w[0], false)).collect(),
        Measure::Range => windows.iter().map(|&[a, b]| x.range(a, b)).collect(),
        _ if !held => {
            let change =
                |[a, b]: [f64; 2]| (x.at(b, true) - x.at(a, false)) / if rate { b - a } else { 1. };
            windows.iter().copied().map(change).collect()
        }
        _ => {
            if rate && *window != Window::Intervals {
                return Err(invalid("the rate of a mean is read in intervals".into()));
            }
            // The mean and middle of the interval before the start, if known.
            let own = !limit.history.is_empty();
            let past = own.then(|| vec![&limit.history]);
            let past = past.or_else(|| object_histories(case, plant_units, measured_rate?));
            let previous = match (past, window) {
                (Some(past), Window::Intervals) => {
                    previous_sum(past.into_iter(), case.previous_hours())?
                }
                _ => None,
            };
            // Without a value of the added flow before the start, the first change is unknown.
            let mut before = previous.and_then(|p| {
                let inflow = match measured_rate {
                    Some(FlowOrPower::Flow { inflow, .. }) if !own => inflow.before(start)?,
                    _ => 0.,
                };
                Some((p.mean + inflow, start - p.hours / 2.))
            });
            let mut values = Vec::new();
            windows.retain(|&[a, b]| {
                let (mean, middle) = (x.mean(a, b), (a + b) / 2.);
                let first = before.replace((mean, middle));
                let change = first.map(|(previous, from)| {
                    (mean - previous) / if rate { middle - from } else { 1. }
                });
                values.extend(change);
                change.is_some()
            });
            values
        }
    };
    let deviations = vec![0.; windows.len()];
    let name = limit.name.clone();
    Ok(LimitOutcome {
        name,
        windows,
        values,
        deviations,
        cost: 0.,
    })
}
