//! Unit commitment and interval-average flow and power restrictions in physical time.

pub(crate) mod data;
pub(crate) mod equations;
pub(crate) mod flow_requirements;
pub(crate) mod gate_interlocks;
pub(crate) mod history;
pub(crate) mod level_windows;
pub(crate) mod points;
pub(crate) mod soft_constraints;

use crate::Error;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RampRates {
    /// Rate increase per hour; None leaves that direction unrestricted.
    pub up: Option<f64>,
    pub down: Option<f64>,
}

impl RampRates {
    fn rates(&self) -> impl Iterator<Item = f64> {
        self.up.into_iter().chain(self.down)
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct UnitOperation {
    /// What is known about the unit before the start.
    pub history: crate::UnitHistory,
    pub minimum_up_time: f64,
    pub minimum_down_time: f64,
    pub startup_cost: f64,
    pub shutdown_cost: f64,
    /// Restrictions on changes between interval-average discharges, (m³/s)/hour.
    pub flow_ramp: RampRates,
    /// MW/hour, with minimum-power startup/shutdown allowances.
    pub power_ramp: RampRates,
}
impl Default for UnitOperation {
    fn default() -> Self {
        Self {
            history: crate::UnitHistory::default(),
            minimum_up_time: 0.,
            minimum_down_time: 0.,
            startup_cost: 0.,
            shutdown_cost: 0.,
            flow_ramp: RampRates::default(),
            power_ramp: RampRates::default(),
        }
    }
}

/// Restrictions on a plant. It runs while any of its units runs, and its past
/// flow and power are the sums over its units.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PlantOperation {
    pub minimum_up_time: f64,
    pub minimum_down_time: f64,
    pub flow_ramp: RampRates,
    pub power_ramp: RampRates,
}
impl PlantOperation {
    pub(crate) fn validate(&self, name: &str) -> Result<(), Error> {
        if ![self.minimum_up_time, self.minimum_down_time]
            .into_iter()
            .chain(self.flow_ramp.rates())
            .chain(self.power_ramp.rates())
            .all(|v| v.is_finite() && v >= 0.)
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
        if ![
            self.minimum_up_time,
            self.minimum_down_time,
            self.startup_cost,
            self.shutdown_cost,
        ]
        .into_iter()
        .chain(self.flow_ramp.rates())
        .chain(self.power_ramp.rates())
        .all(|v| v.is_finite() && v >= 0.)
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
