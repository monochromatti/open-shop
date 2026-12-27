//! Measures of a quantity on a schedule, in the windows of a reading.
//!
//! Each object's course comes from the schedule on the object's own time steps.
//! Flow and power are held in each step. Storage and reservoir level are
//! values at the step edges with straight lines in between. A sum takes the
//! union of the edges of its terms. The measures are those of the limits:
//!
//! ```text
//!   value   mean ∫ₐᵇ x dt / (b − a) of flow, power and head; x(a) of a state
//!   change  x(b) − x(a), or the mean less that of the window before it
//!   rate    the change per hour, between interval middles for a mean
//!   range   max x − min x on [a, b], at the step edges
//! ```
//!
//! A flow or power before the start comes from the histories of the objects,
//! so the first change counts where they are known.

use crate::operation::history::previous_sum;
use crate::operation::limit_equations::object_histories;
use crate::operation::limits::{Measured, Part, measured, validate_window};
use crate::{Error, Measure, Quantity, Reading, Schedule, ScheduleCase, Window};

/// The values of a reading, in the units that its limit would use.
#[derive(Clone, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Observed {
    /// Beginning and end of each window, hours. A moment has both equal.
    pub windows: Vec<[f64; 2]>,
    /// Measure in each window: m³/s, MW, m³ or m, a change of them, or a
    /// change per hour.
    pub values: Vec<f64>,
}

/// Values held between edges, hours, or at the edges when there are as many.
#[derive(Clone, Debug)]
struct Course {
    edges: Vec<f64>,
    values: Vec<f64>,
}

impl Course {
    fn new(edges: &[f64], values: Vec<f64>) -> Self {
        Self {
            edges: edges.to_vec(),
            values,
        }
    }
    fn pointwise(&self) -> bool {
        self.edges.len() == self.values.len()
    }
    /// Index of the step that holds `t`, the last one at the end.
    fn step(&self, t: f64) -> usize {
        let k = self.edges.partition_point(|&e| e <= t);
        k.saturating_sub(1).min(self.edges.len() - 2)
    }
    fn at(&self, t: f64) -> f64 {
        let k = self.step(t);
        if !self.pointwise() {
            return self.values[k];
        }
        let (a, b) = (self.edges[k], self.edges[k + 1]);
        let share = ((t - a) / (b - a)).clamp(0., 1.);
        (1. - share) * self.values[k] + share * self.values[k + 1]
    }
    /// `∫ₐᵇ x dt`, exact for held steps and straight lines.
    fn integral(&self, a: f64, b: f64) -> f64 {
        let mut sum = 0.;
        for (k, w) in self.edges.windows(2).enumerate() {
            let (from, to) = (w[0].max(a), w[1].min(b));
            if to > from {
                sum += if self.pointwise() {
                    (to - from) * (self.at(from) + self.at(to)) / 2.
                } else {
                    (to - from) * self.values[k]
                };
            }
        }
        sum
    }
    /// Greatest less least value on `[a, b]`.
    fn range(&self, a: f64, b: f64) -> f64 {
        let inside: Vec<f64> = if self.pointwise() {
            let edges = self.edges.iter().zip(&self.values);
            edges
                .filter(|(t, _)| a < **t && **t < b)
                .map(|(_, v)| *v)
                .collect()
        } else {
            let steps = self.edges.windows(2).zip(&self.values);
            steps
                .filter(|(w, _)| w[0] < b && w[1] > a)
                .map(|(_, v)| *v)
                .collect()
        };
        let all = inside.into_iter().chain([self.at(a), self.at(b)]);
        let (low, high) = all.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
            (l.min(v), h.max(v))
        });
        high - low
    }
    /// Windows and values of the course itself.
    fn itself(self) -> Observed {
        let windows = if self.pointwise() {
            self.edges.iter().map(|&t| [t, t]).collect()
        } else {
            self.edges.windows(2).map(|w| [w[0], w[1]]).collect()
        };
        Observed {
            windows,
            values: self.values,
        }
    }
}

/// `Σ factor · course`. Each term keeps its own steps, so that a held term
/// keeps its jumps in the integral.
struct Sum(Vec<(f64, Course)>);

impl Sum {
    fn at(&self, t: f64) -> f64 {
        self.0.iter().map(|(f, c)| f * c.at(t)).sum()
    }
    fn integral(&self, a: f64, b: f64) -> f64 {
        self.0.iter().map(|(f, c)| f * c.integral(a, b)).sum()
    }
    fn mean(&self, a: f64, b: f64) -> f64 {
        if a == b {
            self.at(a)
        } else {
            self.integral(a, b) / (b - a)
        }
    }
    fn edges(&self) -> Vec<f64> {
        let mut edges: Vec<f64> = self.0.iter().flat_map(|(_, c)| c.edges.clone()).collect();
        edges.sort_by(f64::total_cmp);
        edges.dedup();
        edges
    }
    /// One course on the union of the edges, with the value from each edge on.
    fn joined(&self) -> Course {
        if let [(factor, course)] = &self.0[..]
            && *factor == 1.
        {
            return course.clone();
        }
        let edges = self.edges();
        let pointwise = self.0.iter().any(|(_, c)| c.pointwise());
        let at = &edges[..edges.len() - usize::from(!pointwise)];
        let values = at.iter().map(|&t| self.at(t)).collect();
        Course { edges, values }
    }
}

/// The course of a quantity on the schedule.
fn course(
    case: &ScheduleCase,
    plant_units: &[Vec<usize>],
    schedule: &Schedule,
    quantity: &Quantity,
    measured: &Measured,
) -> Result<Sum, Error> {
    let (s, time, grid) = (&case.system, &schedule.time, &case.grid);
    let controls = || schedule.controls();
    let running = |members: &[usize]| -> Result<Vec<f64>, Error> {
        let on = controls()?.commitment;
        Ok((0..grid.len() - 1)
            .map(|t| f64::from(members.iter().any(|&g| on[g][t])))
            .collect())
    };
    let release = |r: usize| Course::new(time.river_arrival(r), schedule.river_release[r].clone());
    let level = |n: usize| {
        let (reservoirs, junctions) = (s.reservoirs.len(), s.junctions().len());
        if n < reservoirs {
            let curve = &s.reservoirs[n].level;
            let values = schedule.storage[n].iter().map(|&v| curve.trial_level(v));
            Course::new(time.node(n), values.collect())
        } else if n < reservoirs + junctions {
            Course::new(time.node(n), schedule.head[n].clone())
        } else {
            let head = &s.boundaries[n - reservoirs - junctions].head;
            let values = grid.windows(2).map(|w| head.at(w[0]).unwrap_or(f64::NAN));
            Course::new(grid, values.collect())
        }
    };
    let terms: Vec<(f64, Course)> = match measured {
        Measured::Flow { through, arriving } => {
            let mut terms: Vec<_> = through
                .iter()
                .map(|&part| match part {
                    Part::Unit(g) => Course::new(time.unit_flow(g), schedule.unit_flow[g].clone()),
                    Part::Plant(p) => Course::new(time.plant(p), schedule.plant_flow[p].clone()),
                    Part::Tunnel(e) => Course::new(time.tunnel(e), schedule.tunnel_flow[e].clone()),
                    Part::River(r) => release(r),
                })
                .chain(arriving.iter().map(|&r| {
                    let edges = time.river_arrival(r);
                    let volumes = schedule.river_arrival_volume[r]
                        .iter()
                        .zip(edges.windows(2));
                    let rates = volumes.map(|(v, t)| v / (3600. * (t[1] - t[0])));
                    Course::new(edges, rates.collect())
                }))
                .map(|c| (1., c))
                .collect();
            if let Quantity::Flow { inflow, .. } = quantity
                && inflow.values().iter().any(|q| *q != 0.)
            {
                let mean = |w: &[f64]| inflow.integral(w[0], w[1]).unwrap_or(0.) / (w[1] - w[0]);
                terms.push((1., Course::new(grid, grid.windows(2).map(mean).collect())));
            }
            terms
        }
        Measured::Power(parts) => parts
            .iter()
            .map(|&part| match part {
                Part::Unit(g) => Course::new(time.unit_power(g), schedule.unit_power[g].clone()),
                Part::Plant(p) => Course::new(time.plant(p), schedule.plant_power[p].clone()),
                _ => unreachable!("power belongs to units and plants"),
            })
            .map(|c| (1., c))
            .collect(),
        Measured::Storage(r) => {
            vec![(1., Course::new(time.node(*r), schedule.storage[*r].clone()))]
        }
        Measured::Level(n) => vec![(1., level(*n))],
        Measured::Head(from, to) => vec![(1., level(*from)), (-1., level(*to))],
        Measured::Opening(e) => {
            let opening = controls()?.tunnel_opening.swap_remove(*e);
            vec![(1., Course::new(grid, opening))]
        }
        Measured::OpenGates(tunnels) => {
            let opening = controls()?.tunnel_opening;
            let open = (0..grid.len() - 1).map(|t| {
                let open = tunnels.iter().filter(|&&e| opening[e][t] > 0.);
                open.count() as f64
            });
            vec![(1., Course::new(grid, open.collect()))]
        }
        Measured::Running(part) => {
            let course = match *part {
                Part::Unit(g) => Course::new(grid, running(&[g])?),
                Part::Plant(p) => Course::new(grid, running(&plant_units[p])?),
                Part::River(r) => {
                    let flow = release(r);
                    let on = flow.values.iter().map(|&q| f64::from(q > 0.)).collect();
                    Course::new(&flow.edges, on)
                }
                Part::Tunnel(_) => unreachable!("a tunnel neither starts nor stops"),
            };
            vec![(1., course)]
        }
    };
    Ok(Sum(terms))
}

/// Measure a reading on a schedule of the case.
pub(crate) fn observe(
    case: &ScheduleCase,
    plant_units: &[Vec<usize>],
    schedule: &Schedule,
    reading: &Reading,
) -> Result<Observed, Error> {
    let invalid = |message: &str| Error::Input(format!("{message}: {reading:?}"));
    let s = &case.system;
    // A boundary has a level too, though it is never limited.
    let boundary = |name: &String| {
        let i = s.boundaries.iter().position(|b| b.name == *name)?;
        Some(Measured::Level(
            s.reservoirs.len() + s.junctions().len() + i,
        ))
    };
    let found = measured(case, &reading.quantity).or_else(|message| match &reading.quantity {
        Quantity::Level(name) => boundary(name).ok_or(message),
        _ => Err(message),
    });
    let found = found.map_err(|m| invalid(&m))?;
    validate_window(case, reading).map_err(|m| invalid(&m))?;
    let x = course(case, plant_units, schedule, &reading.quantity, &found)?;
    let grid = &case.grid;
    let (start, end) = (grid[0], grid[grid.len() - 1]);
    let means = matches!(found, Measured::Flow { .. } | Measured::Power(_));
    // Flow or power before the start, from the histories of the objects.
    let past = object_histories(case, plant_units, &found);
    let added = |a: f64, b: f64| match &reading.quantity {
        Quantity::Flow { inflow, .. } if b > a => inflow.integral(a, b).unwrap_or(0.),
        _ => 0.,
    };
    let mean = |a: f64, b: f64| -> Result<f64, Error> {
        if a >= start || a == b {
            return Ok(x.mean(a, b));
        }
        let courses = past
            .as_ref()
            .filter(|p| p.iter().all(|h| h.reaches(a)))
            .ok_or_else(|| {
                invalid("a window that begins before the start needs the earlier values")
            })?;
        let mut amount = x.integral(start, b) + added(a, start);
        for history in courses {
            amount += history.integral(a, start)?;
        }
        Ok(amount / (b - a))
    };
    let windows: Vec<[f64; 2]> = match reading.observed() {
        Window::Always => {
            if reading.measure != Measure::Value {
                return Err(invalid("a measure is taken in windows of time"));
            }
            return Ok(x.joined().itself());
        }
        Window::Intervals => grid.windows(2).map(|w| [w[0], w[1]]).collect(),
        Window::Periods(times) => times.windows(2).map(|w| [w[0], w[1]]).collect(),
        Window::At(t) => vec![[*t, *t]],
        Window::Rolling(hours) => {
            if reading.measure != Measure::Value {
                return Err(invalid("a rolling window is read by its mean"));
            }
            let mut ends: Vec<f64> = x.edges().iter().flat_map(|&t| [t, t + hours]).collect();
            ends.retain(|&t| start < t && t <= end);
            ends.sort_by(f64::total_cmp);
            ends.dedup();
            ends.into_iter().map(|t| [t - hours, t]).collect()
        }
    };
    if windows
        .iter()
        .any(|&[a, b]| b > end || (!means && a < start))
    {
        return Err(invalid("a window lies outside the schedule"));
    }
    let mut observed = Observed::default();
    match (reading.measure, means) {
        (Measure::Value, true) => {
            for [a, b] in windows {
                observed.windows.push([a, b]);
                observed.values.push(mean(a, b)?);
            }
        }
        (Measure::Value, false) => {
            let head = matches!(found, Measured::Head(..));
            for [a, b] in windows {
                observed.windows.push([a, b]);
                observed
                    .values
                    .push(if head { x.mean(a, b) } else { x.at(a) });
            }
        }
        (Measure::Range, _) => {
            for [a, b] in windows {
                observed.windows.push([a, b]);
                observed.values.push(x.joined().range(a, b));
            }
        }
        (Measure::Change | Measure::Rate, false) => {
            for [a, b] in windows {
                let change = x.at(b) - x.at(a);
                observed.windows.push([a, b]);
                observed.values.push(if reading.measure == Measure::Rate {
                    change / (b - a)
                } else {
                    change
                });
            }
        }
        (Measure::Change | Measure::Rate, true) => {
            if reading.measure == Measure::Rate && reading.observed() != &Window::Intervals {
                return Err(invalid("the rate of a mean is read in operating intervals"));
            }
            // The mean and middle of the window before the first, if known.
            let mut before = match (reading.observed(), &past) {
                (Window::Intervals, Some(courses)) => {
                    previous_sum(courses.iter().copied(), case.previous_hours())?.map(|p| {
                        let inflow = match &reading.quantity {
                            Quantity::Flow { inflow, .. } => inflow.before(start).unwrap_or(0.),
                            _ => 0.,
                        };
                        (p.mean + inflow, start - p.hours / 2.)
                    })
                }
                _ => None,
            };
            for [a, b] in windows {
                let (now, middle) = (mean(a, b)?, (a + b) / 2.);
                if let Some((value, from)) = before {
                    let change = now - value;
                    observed.windows.push([a, b]);
                    observed.values.push(if reading.measure == Measure::Rate {
                        change / (middle - from)
                    } else {
                        change
                    });
                }
                before = Some((now, middle));
            }
        }
    }
    Ok(observed)
}
