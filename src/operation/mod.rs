//! Unit commitment and interval-average flow and power restrictions in physical time.

pub(crate) mod breaches;
pub(crate) mod data;
pub(crate) mod gate_interlocks;
pub(crate) mod history;
pub(crate) mod level_windows;
pub(crate) mod limit_equations;
pub(crate) mod limits;
pub(crate) mod points;
pub(crate) mod series;

use crate::Error;
use serde::{Deserialize, Serialize};

/// How a unit, a plant or a river changes between running and standing still.
/// A plant runs while any of its units runs, and a river while it carries at
/// least its smallest flow.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Switching {
    /// Least time from a start to the next stop, hours.
    pub minimum_up_time: f64,
    /// Least time from a stop to the next start, hours.
    pub minimum_down_time: f64,
    /// Cost of each start and each stop, in the currency of the case.
    pub startup_cost: crate::Series,
    pub shutdown_cost: crate::Series,
}

impl Switching {
    pub(crate) fn is_free(&self) -> bool {
        let costs = self.startup_cost.values().iter();
        self.minimum_up_time == 0.
            && self.minimum_down_time == 0.
            && costs.chain(self.shutdown_cost.values()).all(|c| *c == 0.)
    }
}

/// The states xₜ ∈ {0, 1} of one object over the operating intervals:
///
/// ```text
///   xₜ − xₜ₋₁ = yₜ − zₜ         start yₜ and stop zₜ, never both
///   cost = Σₜ (aₜ yₜ + bₜ zₜ)
/// ```
///
/// and linear inequalities on x that hold each state for its least time.
#[derive(Clone)]
pub(crate) struct States {
    pub initial: history::InitialState,
    pub least_times: Vec<CommitmentInequality>,
    pub startup_cost: Vec<f64>,
    pub shutdown_cost: Vec<f64>,
}

impl States {
    pub fn new(
        name: &str,
        switching: &Switching,
        initial: history::InitialState,
        grid: &[f64],
    ) -> Result<Self, Error> {
        let (up, down) = (switching.minimum_up_time, switching.minimum_down_time);
        if ![up, down].iter().all(|v| v.is_finite() && *v >= 0.) {
            return Err(Error::Input(format!(
                "{name}: least operating times must be finite and nonnegative"
            )));
        }
        let cost = |series: &crate::Series| series.intervals(name, grid, |v| v >= 0.);
        Ok(Self {
            initial,
            least_times: commitment_inequalities(initial, up, down, grid),
            startup_cost: cost(&switching.startup_cost)?,
            shutdown_cost: cost(&switching.shutdown_cost)?,
        })
    }

    /// Whether the object starts, and whether it stops, at the beginning of
    /// interval `t`.
    pub fn transitions(&self, on: &[bool], t: usize) -> (bool, bool) {
        let previous = if t == 0 { self.initial.on } else { on[t - 1] };
        (on[t] && !previous, previous && !on[t])
    }

    /// Costs of all starts and of all stops.
    pub fn costs(&self, on: &[bool]) -> [f64; 2] {
        let mut costs = [0.; 2];
        for t in 0..on.len() {
            let (start, stop) = self.transitions(on, t);
            costs[0] += if start { self.startup_cost[t] } else { 0. };
            costs[1] += if stop { self.shutdown_cost[t] } else { 0. };
        }
        costs
    }

    /// Whether any change of state costs something.
    pub fn priced(&self) -> bool {
        let costs = self.startup_cost.iter().chain(&self.shutdown_cost);
        costs.into_iter().any(|c| *c > 0.)
    }

    /// Greatest violation of the least times, 0 if they are kept.
    pub fn residual(&self, on: &[bool]) -> f64 {
        let rows = self.least_times.iter();
        rows.map(|row| row.residual(on)).fold(0., f64::max)
    }

    /// Interval of the change of state that breaks a least time, or 0.
    pub fn first_broken(&self, on: &[bool]) -> usize {
        let broken = self.least_times.iter().find(|row| row.residual(on) > 0.);
        let intervals = broken.into_iter().flat_map(|row| &row.coefficients);
        intervals.map(|&(t, _)| t).max().unwrap_or(0)
    }
}

/// Sum of the indexed on/off states times their coefficients must be >= rhs.
#[derive(Clone)]
pub(crate) struct CommitmentInequality {
    pub coefficients: Vec<(usize, f64)>,
    pub rhs: f64,
}
impl CommitmentInequality {
    pub fn residual(&self, on: &[bool]) -> f64 {
        self.rhs
            - self
                .coefficients
                .iter()
                .map(|&(t, a)| a * if on[t] { 1. } else { 0. })
                .sum::<f64>()
    }
}
/// Inequalities on the on/off states that hold a state for its minimum time,
/// including the time still to run from before the start.
fn commitment_inequalities(
    initial: history::InitialState,
    minimum_up_time: f64,
    minimum_down_time: f64,
    grid: &[f64],
) -> Vec<CommitmentInequality> {
    let nt = grid.len() - 1;
    let mut rows = Vec::new();
    let minimum = if initial.on {
        minimum_up_time
    } else {
        minimum_down_time
    };
    for t in 0..nt {
        if grid[t] - grid[0] + initial.hours < minimum {
            rows.push(CommitmentInequality {
                coefficients: vec![(t, if initial.on { 1. } else { -1. })],
                rhs: if initial.on { 1. } else { 0. },
            });
        }
        for k in t + 1..nt {
            if grid[k] - grid[t] >= minimum_up_time.max(minimum_down_time) {
                break;
            }
            if grid[k] - grid[t] < minimum_up_time {
                let mut coefficients = vec![(k, 1.), (t, -1.)];
                let rhs = if t == 0 {
                    if initial.on { -1. } else { 0. }
                } else {
                    coefficients.push((t - 1, 1.));
                    0.
                };
                rows.push(CommitmentInequality { coefficients, rhs });
            }
            if grid[k] - grid[t] < minimum_down_time {
                let mut coefficients = vec![(k, -1.), (t, 1.)];
                let rhs = if t == 0 {
                    if initial.on { 0. } else { -1. }
                } else {
                    coefficients.push((t - 1, -1.));
                    -1.
                };
                rows.push(CommitmentInequality { coefficients, rhs });
            }
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn minimum_time_inequalities_match_elapsed_time_for_every_schedule() {
        let grid = [0., 0.25, 0.75, 1.5, 2.5, 4., 5.];
        for initial_on in [false, true] {
            for initial_duration in [0., 0.5, 3.] {
                let (up, down) = (1.5, 1.);
                let initial = history::InitialState {
                    on: initial_on,
                    hours: initial_duration,
                };
                let rows = commitment_inequalities(initial, up, down, &grid);
                for bits in 0..64 {
                    let on: Vec<_> = (0..6).map(|t| bits & (1 << t) != 0).collect();
                    let mut state = initial_on;
                    let mut changed = -initial_duration;
                    let mut physically_allowed = true;
                    for t in 0..6 {
                        if state != on[t] {
                            let required = if state { up } else { down };
                            physically_allowed &= grid[t] - changed >= required;
                            state = on[t];
                            changed = grid[t];
                        }
                    }
                    assert_eq!(
                        rows.iter().all(|r| r.residual(&on) <= 0.),
                        physically_allowed,
                        "{initial_on} {initial_duration} {on:?}"
                    );
                }
            }
        }
    }
}
