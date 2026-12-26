//! Unit commitment and interval-average flow and power restrictions in physical time.

pub(crate) mod data;
pub(crate) mod equations;
pub(crate) mod gate_interlocks;
pub(crate) mod history;
pub(crate) mod level_windows;
pub(crate) mod limit_equations;
pub(crate) mod limits;
pub(crate) mod points;
pub(crate) mod series;

use crate::Error;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct UnitOperation {
    /// What is known about the unit before the start.
    pub history: crate::UnitHistory,
    pub minimum_up_time: f64,
    pub minimum_down_time: f64,
    /// Cost of each start and stop.
    pub startup_cost: crate::Series,
    pub shutdown_cost: crate::Series,
}

/// Least times in one state for a plant. It runs while any of its units runs.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PlantOperation {
    pub minimum_up_time: f64,
    pub minimum_down_time: f64,
}
impl PlantOperation {
    pub(crate) fn validate(&self, name: &str) -> Result<(), Error> {
        if ![self.minimum_up_time, self.minimum_down_time]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.)
        {
            return Err(Error::Input(format!(
                "{name}: invalid plant operating restrictions"
            )));
        }
        Ok(())
    }
}

/// Sum of the indexed on/off states times their coefficients must be >= rhs.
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
pub(crate) fn commitment_inequalities(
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

impl UnitOperation {
    pub(crate) fn validate(&self, name: &str, start: f64) -> Result<(), Error> {
        self.history.validate(name, start)?;
        if ![self.minimum_up_time, self.minimum_down_time]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.)
        {
            return Err(Error::Input(format!(
                "{name}: invalid unit operating restrictions"
            )));
        }
        Ok(())
    }
    pub(crate) fn transitions(&self, on: &[bool], t: usize) -> (bool, bool) {
        let previous = if t == 0 {
            self.history.was_on()
        } else {
            on[t - 1]
        };
        (on[t] && !previous, previous && !on[t])
    }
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
